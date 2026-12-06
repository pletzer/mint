"""
Line integrals through the collapsed vertex of a polar (pole) mesh with PolylineIntegral.

The cells of the innermost ring of a polar mesh have a collapsed edge: the whole reference edge xi = 0
maps to the pole, where the Jacobian vanishes and the cell map cannot be inverted. A path starting at,
ending at or going through the pole used to return NaN. The parametric coordinates of such an end point
are now taken just inside the sub-segment (MNT_COLLAPSED_SHIFT), i.e. their limit along the path.

With the edge data of a gradient (differences of a potential phi between the cell corners) the integral
along any path between two mesh vertices is phi(end) - phi(start) to round-off, whatever happens in
between. This fails if the parametric coordinates of a segment end at the pole are wrong, as the discrete
potential would then jump there.
"""
from mint import Grid, PolylineIntegral, CELL_BY_CELL_DATA
import numpy
import pytest

NR, NPHI, R = 3, 8, 1.0


def polar_vertex(i, j):
    """node (ring i, ray j) in the z=0 plane, i = 0 is the pole"""
    r = R*i/NR
    phi = 2.*numpy.pi*(j % NPHI)/NPHI
    return numpy.array([r*numpy.cos(phi), r*numpy.sin(phi), 0.])


def potential(p):
    x, y = p[:2]
    return numpy.sin(1.3*x + 0.4) + x*y - 0.7*y**2


def build():
    points = numpy.zeros((NR*NPHI, 4, 3))
    data = numpy.zeros((NR*NPHI, 4))
    k = 0
    for j in range(NPHI):
        for i in range(NR):
            # 3-->--2      xi is radial, eta is azimuthal; the cells of the ring i = 0 have
            # |     |      v0 == v3 (the pole)
            # 0-->--1
            v = [polar_vertex(i, j), polar_vertex(i + 1, j),
                 polar_vertex(i + 1, j + 1), polar_vertex(i, j + 1)]
            points[k] = v
            phi = [potential(p) for p in v]
            data[k] = phi[1] - phi[0], phi[2] - phi[1], phi[2] - phi[3], phi[3] - phi[0]
            k += 1
    return points, data


def integral(xyz):
    points, data = build()
    grid = Grid()
    grid.setFlags(fixLonAcrossDateline=0, averageLonAtPole=0, degrees=False)
    grid.setPoints(points)
    pli = PolylineIntegral()
    pli.setGrid(grid)
    pli.buildLocator(numCellsPerBucket=4, useXYZLocator=True)
    pli.computeWeights(numpy.array(xyz), counterclock=False)
    return pli.getIntegral(data=data, placement=CELL_BY_CELL_DATA)


POLE = polar_vertex(0, 0)

PATHS = {
    # start at the pole, radial segment along a cell edge
    'pole_to_vertex_radial': [POLE, polar_vertex(NR, 2)],
    # start at the pole, then wander through several cells
    'pole_dogleg': [POLE, numpy.array([0.31, 0.12, 0.]), numpy.array([-0.2, 0.55, 0.]), polar_vertex(2, 5)],
    # end at the pole
    'vertex_dogleg_to_pole': [polar_vertex(NR, 6), numpy.array([0.4, -0.5, 0.]), numpy.array([0.12, -0.07, 0.]), POLE],
    # straight through the pole between two opposite vertices (splits at the pole)
    'through_pole_radial': [polar_vertex(NR, 1), polar_vertex(NR, 5)],
    # through the pole along a line that is not along a cell edge, between two vertices
    'through_pole_off_ray': [numpy.array([0.7, 0.3, 0.]), POLE, numpy.array([-0.7, -0.3, 0.])],
    # closed path through the pole
    'closed_through_pole': [POLE, numpy.array([0.5, 0.2, 0.]), numpy.array([0.1, 0.6, 0.]), POLE],
}


def discrete_potential(p):
    """The potential of the lowest order element at point p: the bilinear interpolant, in each cell, of
    the potential at the cell corners (the integral along any path of the interpolated gradient is the
    difference of this function between the end points)"""
    points, _ = build()
    for v in points:
        xi, eta = 0.5, 0.5
        for _ in range(50):
            x = (1 - xi)*(1 - eta)*v[0] + xi*(1 - eta)*v[1] + xi*eta*v[2] + (1 - xi)*eta*v[3]
            dx = (1 - eta)*(v[1] - v[0]) + eta*(v[2] - v[3])      # d/dxi
            dy = (1 - xi)*(v[3] - v[0]) + xi*(v[2] - v[1])        # d/deta
            jac = dx[0]*dy[1] - dx[1]*dy[0]
            if abs(jac) < 1.e-14:
                break            # collapsed corner
            r = x - p
            dxi = (dy[1]*r[0] - dy[0]*r[1])/jac
            deta = (-dx[1]*r[0] + dx[0]*r[1])/jac
            xi, eta = xi - dxi, eta - deta
            if abs(dxi) + abs(deta) < 1.e-15:
                break
        if -1.e-9 <= xi <= 1 + 1.e-9 and -1.e-9 <= eta <= 1 + 1.e-9 and numpy.linalg.norm(x - p) < 1.e-12:
            phi = [potential(q) for q in v]
            return ((1 - xi)*(1 - eta)*phi[0] + xi*(1 - eta)*phi[1] + xi*eta*phi[2] + (1 - xi)*eta*phi[3])
    raise RuntimeError(f'point {p} not found in any cell')


# the shift of the target into the cell, MNT_COLLAPSED_SHIFT = 1.e-8 in relative terms, limits the accuracy
TOL = 1.e-7


@pytest.mark.parametrize("name", list(PATHS))
def test_gradient_through_collapsed_vertex(name):
    xyz = PATHS[name]
    flux = integral(xyz)
    assert numpy.isfinite(flux), f'{name}: integral is {flux}'
    exact = discrete_potential(xyz[-1]) - discrete_potential(xyz[0])
    print(f'{name}: flux = {flux} exact = {exact} error = {flux - exact}')
    assert abs(flux - exact) < TOL


def test_vertex_end_points_recover_the_potential():
    """for end points that are mesh vertices the discrete potential is the potential itself"""
    for name in ('pole_to_vertex_radial', 'pole_dogleg', 'vertex_dogleg_to_pole', 'through_pole_radial'):
        xyz = PATHS[name]
        assert abs(integral(xyz) - (potential(xyz[-1]) - potential(xyz[0]))) < TOL
