"""
Cost of tracing a polyline through a *flat* grid with the XYZ cell locator must not blow up with the grid size.

Reproduces a performance bug of vmtXYZCellLocator::findCellAlongLine. For a flat mesh the projection centre is put
100*diam away from the mesh along its mean normal (vmtXYZCellLocator::setProjectionCentre), and findCellAlongLine sizes
its bucket search box as 1e-3 * r, with r the distance of the line from the projection centre. For a flat mesh that
box is ~0.14*diam wide whatever the cell size, so every point of the polyline gets ~O(N^2) candidate cells
(vtkIdList::InsertUniqueId, quadratic in the list length, dominates) and the cost per point grows like ~N^3
instead of staying constant. For a mesh on a sphere around the origin, r ~ 1 and the box is tiny: no problem there.

Measured per point (python-mint 1.37.1, 3000-point polyline), flat grid in the plane z = 0:
    N =  16     0.006 ms
    N =  32     0.017 ms
    N =  64     0.094 ms
    N = 128     0.833 ms         (x8.8 per doubling of N)
and for the same polyline on a patch of a sphere: 0.002 - 0.004 ms for all N.
In validate_error.py of the line_integral_error paper this makes one path integral at N = 256 take about an hour.

The test compares the cost per point on a coarse and a fine grid, which is a ratio and therefore independent of the
machine; a locator whose search box scales with the cell size gives a ratio of about 1 to 3.
"""
import time

import numpy
import pytest

from mint import Grid, PolylineIntegral, CELL_BY_CELL_DATA

NUM_POINTS = 3000
N_COARSE, N_FINE = 24, 96          # the fine grid has 16 times more cells
MAX_RATIO = 8.0                    # allowed growth of the cost per point; observed ~30 for a flat grid, ~1.6 for a sphere


def potential(p):
    x, y, z = p
    return x + 2.*y - 3.*z


def flat_corner(u, v):
    return numpy.array([u, v, 0.0])


def sphere_corner(u, v):
    """equiangular-like patch of the unit sphere, away from the poles"""
    x, y = numpy.tan((u - 0.5)*0.8), numpy.tan((v - 0.5)*0.8)
    n = numpy.sqrt(1. + x*x + y*y)
    return numpy.array([x/n, y/n, 1./n])


CORNERS = {'flat': flat_corner, 'sphere': sphere_corner}


def build(n, corner):
    """n x n cells and the edge integrals of the gradient of potential()"""
    points = numpy.zeros((n*n, 4, 3))
    data = numpy.zeros((n*n, 4))
    k = 0
    for j in range(n):
        for i in range(n):
            for q, (a, b) in enumerate(((0, 0), (1, 0), (1, 1), (0, 1))):
                points[k, q] = corner((i + a)/n, (j + b)/n)
            phi = [potential(points[k, q]) for q in range(4)]
            data[k] = phi[1] - phi[0], phi[2] - phi[1], phi[2] - phi[3], phi[3] - phi[0]
            k += 1
    grid = Grid()
    grid.setFlags(fixLonAcrossDateline=0, averageLonAtPole=0, degrees=False)
    grid.setPoints(points)
    pli = PolylineIntegral()
    pli.setGrid(grid)
    pli.buildLocator(numCellsPerBucket=4, useXYZLocator=True)
    return pli, data


def polyline(corner, m=NUM_POINTS):
    t = numpy.linspace(0., 1., m + 1)
    u = 0.1 + 0.8*t
    v = 0.15 + 0.7*t + 0.1*numpy.sin(6.*t)
    return numpy.array([corner(a, b) for a, b in zip(u, v)])


def seconds_per_point(n, kind):
    corner = CORNERS[kind]
    pli, data = build(n, corner)
    xyz = polyline(corner)
    best = numpy.inf
    for _ in range(2):                          # best of two: filters out a busy machine
        t0 = time.perf_counter()
        pli.computeWeights(xyz, counterclock=False)
        best = min(best, time.perf_counter() - t0)
    if kind == 'flat':
        # the traced segments must cover the polyline: on a flat grid the integral of a gradient of a linear potential
        # is reproduced exactly, phi(end) - phi(start) (on the sphere patch it is only approximate)
        integral = pli.getIntegral(data, CELL_BY_CELL_DATA)
        assert abs(integral - (potential(xyz[-1]) - potential(xyz[0]))) < 1.e-9
    return best/len(xyz)


@pytest.mark.parametrize("kind", ["sphere", "flat"])
def test_cost_per_point_does_not_grow_with_the_grid(kind):
    """'sphere' is the control (passes); 'flat' fails with the current locator."""
    coarse = seconds_per_point(N_COARSE, kind)
    fine = seconds_per_point(N_FINE, kind)
    ratio = fine/coarse
    print(f"\n{kind}: {1e3*coarse:.4f} ms/point at N={N_COARSE}, {1e3*fine:.4f} ms/point at N={N_FINE}, ratio {ratio:.1f}")
    assert ratio < MAX_RATIO, (
        f"cost per point grew by a factor {ratio:.1f} between N={N_COARSE} and N={N_FINE} on a {kind} grid "
        f"(allowed {MAX_RATIO}): the cell search box of vmtXYZCellLocator::findCellAlongLine is not "
        f"proportional to the cell size")
