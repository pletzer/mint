"""
Pointwise accuracy of mint.VectorInterp on cubed-sphere grids, at random points
inside the cells (not just at cell centres).

The covariant components of the field are reconstructed with the Jacobian of the
bilinear cell map evaluated at the target point, which keeps the dual basis
consistent with the tangent vectors. With the cell-average Jacobian instead,
the error on these (non-parallelogram) cells does not improve with the element
order.

The edge data are the exact edge integrals of the gradient of a smooth
potential, and the reference is the gradient in the grid's own (lon, lat)
coordinate basis. Reconstructing a vector pointwise is one order less accurate
than the potential itself: O(h) for the order 1 element and O(h^2) for the
order 2 element, with the latter markedly more accurate on the same grid.
"""
from pathlib import Path

import numpy
import pytest

from mint import Grid, VectorInterp, UNIQUE_EDGE_DATA

DATA_DIR = Path(__file__).absolute().parent.parent.parent / Path('data')

# local vertex pairs of the cell edges, pointing in the positive xi/eta direction
EDGE_VERTS = [(0, 1), (1, 2), (3, 2), (0, 3)]


def potential(lon, lat):
    """smooth potential on the sphere, lon and lat in degrees"""
    lam, the = numpy.radians(lon), numpy.radians(lat)
    x, y, z = numpy.cos(the)*numpy.cos(lam), numpy.cos(the)*numpy.sin(lam), numpy.sin(the)
    return x*y + 0.5*z*z - 0.3*x*z + 0.7*y + 0.2*numpy.sin(2*x + z)


def exactGradient(lon, lat, eps=1.e-5):
    """gradient in the (lon, lat) degree basis, by centred differences"""
    dlon = (potential(lon + eps, lat) - potential(lon - eps, lat))/(2*eps)
    dlat = (potential(lon, lat + eps) - potential(lon, lat - eps))/(2*eps)
    return numpy.stack([dlon, dlat, numpy.zeros_like(dlon)], axis=-1)


def loadGrid(name):
    grid = Grid()
    grid.setFlags(1, 1)
    grid.loadFromUgrid2DFile(str(DATA_DIR / name))
    return grid


def gradientEdgeData(grid):
    """exact unique edge integrals of the gradient of the potential"""
    pts = grid.getPoints()
    data = numpy.zeros(grid.getNumberOfEdges(), numpy.float64)
    for icell in range(grid.getNumberOfCells()):
        for ie, (i0, i1) in enumerate(EDGE_VERTS):
            edgeId, edgeSign = grid.getEdgeId(icell, ie)
            p0, p1 = pts[icell, i0, :], pts[icell, i1, :]
            data[edgeId] = edgeSign*(potential(p1[0], p1[1]) - potential(p0[0], p0[1]))
    return data


def targetPoints(n=2000, seed=1):
    """random targets away from the poles, where (lon, lat) is singular"""
    rng = numpy.random.default_rng(seed)
    targets = numpy.zeros((n, 3))
    targets[:, 0] = rng.uniform(-150., 150., n)
    targets[:, 1] = rng.uniform(-50., 50., n)
    return targets


def rmsError(gridName, order, targets):
    grid = loadGrid(gridName)
    data = gradientEdgeData(grid)
    vi = VectorInterp()
    vi.setGrid(grid)
    vi.setOrder(order)
    vi.buildLocator(numCellsPerBucket=100, periodX=360., enableFolding=False)
    numBad = vi.findPoints(targets, tol2=1.e-10)
    assert numBad == 0, f'{numBad} targets fell outside the grid'
    vectors = vi.getEdgeVectors(data, placement=UNIQUE_EDGE_DATA)
    assert numpy.all(numpy.isfinite(vectors))
    err = numpy.linalg.norm(vectors - exactGradient(targets[:, 0], targets[:, 1]), axis=-1)
    return numpy.sqrt(numpy.mean(err**2))


@pytest.fixture(scope='module')
def errors():
    targets = targetPoints()
    res = {}
    for name in ('cs_16.nc$physics', 'cs_64.nc$physics'):
        for order in (1, 2):
            res[name, order] = rmsError(name, order, targets)
            print(f'{name} order {order}: RMS error {res[name, order]:.3e}')
    return res


def test_order1_converges(errors):
    # 4x refinement: O(h) gives a factor 4
    ratio = errors['cs_16.nc$physics', 1]/errors['cs_64.nc$physics', 1]
    assert ratio > 3.0, f'order 1 error ratio {ratio:.2f}, expected ~4 (first order)'


def test_order2_converges(errors):
    # 4x refinement: O(h^2) gives a factor 16
    ratio = errors['cs_16.nc$physics', 2]/errors['cs_64.nc$physics', 2]
    assert ratio > 12.0, f'order 2 error ratio {ratio:.2f}, expected ~16 (second order)'


@pytest.mark.parametrize('name', ['cs_16.nc$physics', 'cs_64.nc$physics'])
def test_order2_more_accurate(errors, name):
    assert errors[name, 2] < 0.2*errors[name, 1]
