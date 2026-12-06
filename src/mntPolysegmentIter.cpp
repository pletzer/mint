#include "mntLogger.h"
#include <mntPolysegmentIter.h>
#include <mntGlobal.h>
#include <vtkCell.h>
#include <vtkPoints.h>
#include <cmath>
#include <vtkIdList.h>
#include <vtkGenericCell.h>
#include <limits>
#include <map>
#include <vector>
#include <algorithm>

struct TCmpFunctor {
    TCmpFunctor(const std::vector<double>& ts) {
        this->tVals = ts;
    }
    bool operator()(std::size_t i, std::size_t j) {
        return (this->tVals[i] < this->tVals[j]);
    }
    std::vector<double> tVals;
};


namespace {

Vec3 crossProd(const Vec3& a, const Vec3& b) {
    Vec3 r;
    r[0] = a[1]*b[2] - a[2]*b[1];
    r[1] = a[2]*b[0] - a[0]*b[2];
    r[2] = a[0]*b[1] - a[1]*b[0];
    return r;
}

}

/**
 * Whether a point of a cell with parametric coordinates xi is at a vanishing Jacobian, e.g. the
 * collapsed vertex of a pole cell of a lon-lat grid in x, y, z. There the cell map cannot be
 * inverted (a whole reference edge maps to the point) and the parametric coordinates are 0/0, in
 * practice NaN. Same test as in VectorInterp: the pointwise Jacobian is below
 * MNT_COLLAPSED_JAC_TOL times the cell-average Jacobian.
 */
bool
PolysegmentIter::__isCollapsed(vtkIdType cellId, const Vec3& xi) const {

    if (!std::isfinite(xi[0]) || !std::isfinite(xi[1])) {
        return true;
    }

    vtkCell* cell = this->grid->GetCell(cellId);
    Vec3 v0, v1, v2, v3;
    cell->GetPoints()->GetPoint(0, &v0[0]);
    cell->GetPoints()->GetPoint(1, &v1[0]);
    cell->GetPoints()->GetPoint(2, &v2[0]);
    cell->GetPoints()->GetPoint(3, &v3[0]);

    Vec3 a = v1 - v0;
    Vec3 b = v2 - v1;
    Vec3 c = v2 - v3;
    Vec3 d = v3 - v0;

    // reference normal from the diagonals, as in VectorInterp (zHat for a degenerate quad)
    Vec3 normal = crossProd(v2 - v0, v3 - v1);
    double normalNorm = std::sqrt(dot(normal, normal));
    if (normalNorm > 0) {
        normal = normal / normalNorm;
    }
    else {
        normal[0] = 0.; normal[1] = 0.; normal[2] = 1.;
    }

    double a013 = dot(normal, crossProd(a, d));
    double a120 = dot(normal, crossProd(a, b));
    double a231 = dot(normal, crossProd(c, b));
    double a302 = dot(normal, crossProd(c, d));
    double jacAvg = 0.25*(a013 + a120 + a231 + a302);
    if (jacAvg <= 0) {
        // bad cell, nothing sensible to compare with
        return false;
    }

    Vec3 drdXsi = (1.0 - xi[1])*a + xi[1]*c;
    Vec3 drdEta = (1.0 - xi[0])*d + xi[0]*b;
    double jac = dot(normal, crossProd(drdXsi, drdEta));
    return jac <= MNT_COLLAPSED_JAC_TOL*jacAvg;
}

/**
 * Cell parametric coordinates of the end point p of a sub-segment, whose other end is pOther.
 * If p is at a vanishing Jacobian (collapsed cell vertex) its parametric coordinates are
 * undefined, so p is moved inward, along the sub-segment, by the relative amount
 * MNT_COLLAPSED_SHIFT. This is the limit of the coordinates as the sub-segment approaches p,
 * which is what the integral of the basis functions along the sub-segment needs.
 */
void
PolysegmentIter::__getParametricCoords(vtkIdType cellId, const Vec3& p, const Vec3& pOther,
                                       Vec3& xi) const {
    this->locator->getParametricCoords(this->grid, cellId, p, xi);
    if (this->__isCollapsed(cellId, xi)) {
        Vec3 q = p + MNT_COLLAPSED_SHIFT*(pOther - p);
        this->locator->getParametricCoords(this->grid, cellId, q, xi);
    }
}


PolysegmentIter::PolysegmentIter(vtkUnstructuredGrid* grid,
                                 vmtCellLocator* locator,
                                 const double p0In[], const double p1In[]) {

    // small tolerances
    this->eps = 10 * std::numeric_limits<double>::epsilon();
    this->eps100 = 100. * this->eps;

    // set the grid and the grid locator
    this->grid = grid;
    this->locator = locator;

    Vec3 p0(p0In);
    Vec3 p1(p1In);
    // shift both end points by the same period so a segment crossing the
    // domain boundary is not turned into one going the long way around
    double lonBeg = p0[0];
    this->__makePeriodic(p0);
    p1[0] += p0[0] - lonBeg;

    Vec3 dp = p1 - p0;

    std::vector< std::pair<vtkIdType, Vec4> >
      cellIdLambdasPeriodFold = this->locator->findIntersectionsWithLine(p0, p1);

    // the line folded across the north (fold == 1) and south (fold == -1) poles, along
    // which the lambdas of the intersections with fold != 0 are measured
    Vec3 p0FoldedN = p0, p1FoldedN = p1;
    this->locator->foldLine(p0FoldedN, p1FoldedN, 1);
    Vec3 dpFoldedN = p1FoldedN - p0FoldedN;
    Vec3 p0FoldedS = p0, p1FoldedS = p1;
    this->locator->foldLine(p0FoldedS, p1FoldedS, -1);
    Vec3 dpFoldedS = p1FoldedS - p0FoldedS;

    // arrays of cell Ids, start/end "t" values, start/end "xi" param coords, and 
    // duplicity coefficients for each subsegment
    this->segCellIds.resize(0);
    this->segTas.resize(0);
    this->segTbs.resize(0);
    this->segXias.resize(0);
    this->segXibs.resize(0);
    this->segCoeffs.resize(0);

    Vec3 xia, xib;
    for (const auto& cIdLamPF : cellIdLambdasPeriodFold) {

        vtkIdType cId = cIdLamPF.first;

        double ta = cIdLamPF.second[0];
        double tb = cIdLamPF.second[1];
        double periodOffset = cIdLamPF.second[2];
        double fold = cIdLamPF.second[3];

        Vec3 pa = p0 + dp*ta;
        Vec3 pb = p0 + dp*tb;
        if (fold > 0) {
            pa = p0FoldedN + dpFoldedN*ta;
            pb = p0FoldedN + dpFoldedN*tb;
        }
        else if (fold < 0) {
            pa = p0FoldedS + dpFoldedS*ta;
            pb = p0FoldedS + dpFoldedS*tb;
        }
        pa[0] += periodOffset;
        pb[0] += periodOffset;

        // compute the cell parametric coords, consistently with how the
        // locator found the entry/exit points
        this->__getParametricCoords(cId, pa, pb, xia);
        this->__getParametricCoords(cId, pb, pa, xib);

        // fill in
        this->segCellIds.push_back(cId);
        this->segTas.push_back(ta);
        this->segTbs.push_back(tb);
        this->segXias.push_back(xia);
        this->segXibs.push_back(xib);
        this->segCoeffs.push_back(1.0);
    }

    // assign coefficients that account for duplicity, ie segments 
    // that are shared between two cells. Output is this->segCoeffs
    this->__assignCoefficientsToSegments();

    this->numSegs = this->segCellIds.size();

    // compute the total, integrated linear param coord
    // should amount to 1 if the target is entirely
    // contained within the source grid
    this->totalT = 0.0;
    for (std::size_t i = 0; i < this->numSegs; ++i) {
        double ta = this->segTas[i];
        double tb = this->segTbs[i];
        double coeff = this->segCoeffs[i];
        this->totalT += (tb - ta) * coeff;
    }

    // reset the iterator
    this->reset();
}


double
PolysegmentIter::getIntegratedParamCoord() const {
    return this->totalT;
}


void
PolysegmentIter::reset() {
    this->index = 0;
}


bool
PolysegmentIter::next() {
    if (this->index < this->numSegs - 1) {
        this->index++;
        return true;
    }
    return false;
}


vtkIdType
PolysegmentIter::getCellId() const {
    return this->segCellIds[this->index];
}

const Vec3& 
PolysegmentIter::getBegCellParamCoord() const {
    return this->segXias[this->index];
}


const Vec3& 
PolysegmentIter::getEndCellParamCoord() const {
    return this->segXibs[this->index];
}
 

double
PolysegmentIter::getBegLineParamCoord() const {
    return this->segTas[this->index];
}
        

double
PolysegmentIter::getEndLineParamCoord() const {
    return this->segTbs[this->index];
}
     

double
PolysegmentIter::getCoefficient() const {
    return this->segCoeffs[this->index];
}
 
std::size_t
PolysegmentIter::getNumberOfSegments() const {
    return this->numSegs;
}


///////////////////////////////////////////////////////////////////////////////
// private methods

void
PolysegmentIter::__assignCoefficientsToSegments() {

    std::size_t n = this->segCellIds.size();

    // copy
    std::vector<vtkIdType> sCellIds = this->segCellIds;
    std::vector<double> sTas = this->segTas;
    std::vector<double> sTbs = this->segTbs;
    std::vector<Vec3> sXias = this->segXias;
    std::vector<Vec3> sXibs = this->segXibs;
    std::vector<double> sCoeffs = this->segCoeffs;

    this->segCellIds.resize(0);
    this->segTas.resize(0);
    this->segTbs.resize(0);
    this->segXias.resize(0);
    this->segXibs.resize(0);
    this->segCoeffs.resize(0);
    for (std::size_t i = 0; i < n; ++i) {
        double ta = sTas[i];
        double tb = sTbs[i];
        if (std::abs(tb - ta) > this->eps100) {
            this->segCellIds.push_back(sCellIds[i]);
            this->segTas.push_back(sTas[i]);
            this->segTbs.push_back(sTbs[i]);
            this->segXias.push_back(sXias[i]);
            this->segXibs.push_back(sXibs[i]);
            this->segCoeffs.push_back(sCoeffs[i]);
        }
    }

    // reduce contribution for the overlapping segments. If two 
    // segments overlap then the coefficient of the first segment
    // is set to 1.0 - overlap/(tb - ta). Assumes the overlap 
    // can only happen for pairs of segment
    n = this->segCellIds.size(); // changed after removing zero length sub-segments
    // iterate over sub-segment pairs
    for (int i0 = 0; i0 < (int) n - 1; ++i0) {
        std::size_t i1 = i0 + 1;
        double ta0 = this->segTas[i0];
        double tb0 = this->segTbs[i0];
        double ta1 = this->segTas[i1];
        double tb1 = this->segTbs[i1];
        double overlap = std::max(0., std::min(tb0, tb1) - std::max(ta1, ta0));
        this->segCoeffs[i0] = 1.0 - overlap/(tb0 - ta0);
    }

}

void
PolysegmentIter::__makePeriodic(Vec3& v) {

    std::string msg;

    double periodX = this->locator->getPeriodicityLengthX();

    // fix start/end points if they fall outside the domain and the domain is periodic
    if (periodX > 0.) {
        double xmin = this->grid->GetBounds()[0];
        double xmax = this->grid->GetBounds()[1];
        if (v[0] < xmin) {
            v[0] += periodX;
        }
        else if (v[0] > xmax) {
            v[0] -= periodX;
        }
    }

}

