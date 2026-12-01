#include "mntLIBRARY_API.h"
#include <mntGlobal.h>
#include <vmtCellLocator.h>
#include <mntGrid.h>
#include <mntVecN.h>
#include <mntWhitneyElement.h>
#include <sstream> // std::stringstream
#include "mntLogger.h"

#ifndef MNT_VECTOR_INTERP
#define MNT_VECTOR_INTERP


struct VectorInterp_t {

    // grid
    Grid_t* grid;

    // found cell Ids, one for each target point
    std::vector<vtkIdType> cellIds;

    // parametric coordinates for the quad, one per
    // target point
    std::vector<Vec3> pcoords;

    // cell locator, either a borrowed pointer or
    // or owned by the class
    vmtCellLocator* locator;

    bool ownsLocator;
    bool calledFindPoints;

    // edge element used to evaluate the basis functions (owned)
    WhitneyElement* element;
};

/**
 * Constructor
 * @param self instance of VectorInterp_t
 * @return error code (0 = OK)
 */
LIBRARY_API 
int mnt_vectorinterp_new(VectorInterp_t** self);

/**
 * Destructor
 * @param self instance of VectorInterp_t
 * @return error code (0 = OK)
 */
LIBRARY_API
int mnt_vectorinterp_del(VectorInterp_t** self);

/**
 * Set the grid
 * @param self instance of VectorInterp_t
 * @param grid grid (borrowed reference)
 * @return error code (0 = OK)
 */
LIBRARY_API
int mnt_vectorinterp_setGrid(VectorInterp_t** self, Grid_t* grid);

/**
 * Set the order of the edge element
 * @param self instance of VectorInterp_t
 * @param order 1 (lowest order Whitney element, the default) or 2 (second order
 *              element on 2x2 blocks of grid cells, using the same edge data)
 * @return error code (0 = OK), the order is unchanged on error
 * @note call after mnt_vectorinterp_setGrid, order 2 requires a grid with UGRID
 *       connectivity that can be tiled into 2x2 blocks of cells. Setting a new
 *       grid rebuilds the order 2 element (falling back to order 1 on failure)
 */
LIBRARY_API
int mnt_vectorinterp_setOrder(VectorInterp_t** self, int order);

/**
 * Get the order of the edge element
 * @param self instance of VectorInterp_t
 * @param order 1 or 2 (output)
 * @return error code (0 = OK)
 */
LIBRARY_API
int mnt_vectorinterp_getOrder(VectorInterp_t** self, int* order);

/**
 * Set the grid cell locator
 * @param self instance of VectorInterp_t
 * @param locator locator (borrowed reference)
 * @return error code (0 = OK)
 * @note replaces the previous locator, which is deleted if it was built by mnt_vectorinterp_buildLocator
 */
LIBRARY_API
int mnt_vectorinterp_setLocator(VectorInterp_t** self, vmtCellLocator* locator);

/**
 * Build the grid cell locator
 * @param self instance of VectorInterp_t
 * @param numCellsPerBucket number of cells per bucket. The smaller the faster the cell search. However,
 *                          small values may casue problems, we recommend about 100 or more
 * @param periodX period length, use 0 if non-periodic in the first coordinate (ignored if useXYZLocator != 0)
 * @param enableFolding whether (1) or not (0) |latitude| > 90 deg values should be folded back into the domain
 *                      (ignored if useXYZLocator != 0)
 * @param useXYZLocator 0 (default) builds a vmtLonLatCellLocator, exactly as before -- for a (lon, lat[, elev=0])
 *                      grid, periodic or not. Set to 1 for a genuinely 3D-embedded (x, y, z) surface mesh with no
 *                      periodic seam: builds a vmtXYZCellLocator instead, which indexes on all 3 coordinates
 *                      (periodX/enableFolding make no sense for such a mesh and are ignored) -- see
 *                      vmtCellLocator.h and test_cell_locator_xyz.py for why a (lon,lat)-style locator can
 *                      silently miss points on a genuinely 3D surface.
 * @return error code (0 = OK)
 */
LIBRARY_API
int mnt_vectorinterp_buildLocator(VectorInterp_t** self, int numCellsPerBucket, double periodX, int enableFolding,
                                   int useXYZLocator);

/**
 * Find target points
 * @param self instance of VectorInterp_t
 * @param numPoints number of points
 * @param targetPoints array of target points, size numPoints*3
 * @param tol2 tolerance
 * @return error code (0 = OK)
 * @note the error code is the number of points for which the parametric coordinates could 
 *       not be found
 */
LIBRARY_API
int mnt_vectorinterp_findPoints(VectorInterp_t** self, std::size_t numPoints, 
                                const double targetPoints[], double tol2);

/**
 * Get the edge vectors at given target points from cell by cell data
 * @param self instance of VectorInterp_t
 * @param data edge data, array of size numCells*MNT_NUM_EDGES_PER_QUAD. The units must be consistent
 *             with the coordinates.
 * @param vectors array of output vectors, size numPoints*3
 * @return error code (0 = OK)
 * @note call this after mnt_vectorinterp_findPoints. The returned vectors
 *       will not be touched if the point falls out of the domain.
 */
LIBRARY_API
int mnt_vectorinterp__getEdgeVectorsFromCellByCellData(VectorInterp_t** self,
                                                      const double data[],
                                                      double vectors[]);

/**
 * Get the face vectors at given target points from cell by cell data
 * @param self instance of VectorInterp_t
 * @param data edge data, array of size numCells*MNT_NUM_EDGES_PER_QUAD. The units must be consistent
 *             with the coordinates.
 * @param vectors array of output vectors, size numPoints*3
 * @return error code (0 = OK)
 * @note call this after mnt_vectorinterp_findPoints. The returned vectors
 *       will not be touched if the point falls out of the domain.
 */
LIBRARY_API
int mnt_vectorinterp__getFaceVectorsFromCellByCellData(VectorInterp_t** self,
                                                      const double data[],
                                                      double vectors[]);
/**
 * Get the edge vectors at given target points from unique edge Id data
 * @param self instance of VectorInterp_t
 * @param data edge data, array of size number of edges. The units must be
 *             consistent with the coordinates.
 * @param vectors array of output vectors, size numPoints*3
 * @return error code (0 = OK)
 * @note call this after mnt_vectorinterp_findPoints. The returned vectors
 *       will not be touched if the point falls out of the domain.
 */
LIBRARY_API
int mnt_vectorinterp__getEdgeVectorsFromUniqueEdgeData(VectorInterp_t** self,
                                                      const double data[],
                                                      double vectors[]);

/**
 * Get the face vectors at given target points from unique edge Id data
 * @param self instance of VectorInterp_t
 * @param data edge data, array of size number of edges. The units must be
 *             consistent with the coordinates.
 * @param vectors array of output vectors, size numPoints*3
 * @return error code (0 = OK)
 * @note call this after mnt_vectorinterp_findPoints. The returned vectors
 *       will not be touched if the point falls out of the domain.
 */
LIBRARY_API
int mnt_vectorinterp__getFaceVectorsFromUniqueEdgeData(VectorInterp_t** self,
                                                      const double data[],
                                                      double vectors[]);

/**
 * Get the edge vectors at given target points
 * @param self instance of VectorInterp_t
 * @param data edge integrated (extensive) data
 * @param placement MNT_CELL_BY_CELL_DATA if data are cell by cell 
 *                  (size of array is numCells * MNT_NUM_EDGES_PER_QUAD),
 *                  otherwise data are assumed to be on unique edges 
 *                  (size is numEdges)
 * @param vectors array of output vectors, size numPoints*3
 * @return error code (0 = OK)
 * @note call this after mnt_vectorinterp_findPoints. The returned vectors
 *       will not be touched if the point falls out of the domain.
 */
LIBRARY_API
int mnt_vectorinterp_getEdgeVectors(VectorInterp_t** self,
                                    const double data[], int placement,
                                    double vectors[]);

/**
 * Get the Face vectors at given target points
 * @param self instance of VectorInterp_t
 * @param data edge integrated (extensive) data
 * @param placement MNT_CELL_BY_CELL_DATA if data are cell by cell
 *                  (size numCells * MNT_NUM_EDGES_PER_QUAD),
 *                  otherwise data are assumed to be on unique edges 
 *                  (size is numEdges)
 * @param vectors array of output vectors, size numPoints*3
 * @return error code (0 = OK)
 * @note call this after mnt_vectorinterp_findPoints. The returned vectors
 *       will not be touched if the point falls out of the domain.
 */
LIBRARY_API
int mnt_vectorinterp_getFaceVectors(VectorInterp_t** self,
                                    const double data[], int placement,
                                    double vectors[]);

/**
 * Get the vectors at the mid edge locations from the extensive field in Cartesian coordinates
 * @param self instance of VectorInterp_t
 * @param data edge integrated (extensive) data, size depends on placement (see below)
 * @param placement either MNT_CELL_BY_CELL_DATA or MNT_UNIQUE_EDGE_DATA. 
 *                  If placement == MNT_CELL_BY_CELL_DATA then data size is 
 *                  num cells * num edges per cell, if MNT_UNIQUE_EDGE_DATA then
 *                  data size should be num edges.
 * @param u x-component of the output vectors, size numEdges
 * @param v y-component of the output vectors, size numEdges
 * @param fs function space, either MNT_FUNC_SPACE_W1 or MNT_FUNC_SPACE_W2
 * @return error code (0 = OK)
 */
LIBRARY_API
int mnt_vectorinterp_getVectorsOnEdges(VectorInterp_t** self,
                                        const double data[],
                                        int placement,
                                        double u[], double v[],
                                        int fs);


/**
 * Get the vectors at the mid edge locations from the extensive field in spherical coordinates
 * @param self instance of VectorInterp_t
 * @param data edge integrated (extensive) data, size depends on placement (see below)
 * @param placement either MNT_CELL_BY_CELL_DATA or MNT_UNIQUE_EDGE_DATA. 
 *                  If placement == MNT_CELL_BY_CELL_DATA then data size is 
 *                  num cells * num edges per cell, if MNT_UNIQUE_EDGE_DATA then
 *                  data size should be num edges.
 * @param u x-component of the output vectors, size numEdges
 * @param v y-component of the output vectors, size numEdges
 * @param fs function space, either MNT_FUNC_SPACE_W1 or MNT_FUNC_SPACE_W2
 * @return error code (0 = OK)
 */
LIBRARY_API
int mnt_vectorinterp_getVectorsOnEdgesSpherical(VectorInterp_t** self,
                                            const double data[],
                                            int placement,
                                            double u[], double v[],
                                            int fs);

/* private */

inline Vec3 cross(const Vec3& a, const Vec3& b) {
    Vec3 res;
    res[0] = a[1]*b[2] - a[2]*b[1];
    res[1] = a[2]*b[0] - a[0]*b[2];
    res[2] = a[0]*b[1] - a[1]*b[0];
    return res;
}

inline double crossDotZHat(const Vec3& a, const Vec3& b) {
    return a[0]*b[1] - a[1]*b[0];
}

inline double crossDot(const Vec3& a, const Vec3& b, const Vec3& c) {
    return c[0]*(a[1]*b[2] - a[2]*b[1]) + 
           c[1]*(a[2]*b[0] - a[0]*b[2]) + 
           c[2]*(a[0]*b[1] - a[1]*b[0]);
}

inline Vec3 cartesianFromRadians(const Vec3& p) {
    Vec3 res;
    double lam = p[LON_INDEX];
    double the = p[LAT_INDEX];
    res[0] = cos(the) * cos(lam);
    res[1] = cos(the) * sin(lam);
    res[2] = sin(the);
    return res;
}

/**
 * Get the tangent vectors, cell normal and Jacobian at a target point
 * @param self instance of VectorInterp_t
 * @param iTargetId target point index
 * @param xsi parametric coordinate (output). Normally the target's own; moved slightly
 *            towards the cell centre if the Jacobian vanishes at the target (collapsed edge)
 * @param eta parametric coordinate (output), see xsi
 * @param drdXsi tangent vector d r/d xsi at (xsi, eta) (output)
 * @param drdEta tangent vector d r/d eta at (xsi, eta) (output)
 * @param normal unit cell normal (output)
 * @param jac Jacobian normal . (drdXsi x drdEta) at (xsi, eta) (output)
 * @return 0 if successful
 * @note use the returned (xsi, eta), not the stored parametric coordinates, to evaluate
 *       the covariant components, so that they are consistent with the tangent vectors
 */
inline int mnt_vectorinterp__getTangentVectors(VectorInterp_t** self, std::size_t iTargetId,
                                                double& xsi, double& eta,
                                                Vec3& drdXsi, Vec3& drdEta, Vec3& normal, double& jac) {

        Vec3 v0, v1, v2, v3;
        vtkIdType cellId = (*self)->cellIds[iTargetId];
        int ier = 0;

        // parametric coordinates of the target point
        xsi = (*self)->pcoords[iTargetId][0];
        eta = (*self)->pcoords[iTargetId][1];

        // get the cell vertices, this should never fail
        mnt_grid_getPoints(&(*self)->grid, cellId, 0, &v0[0], &v1[0]);
        mnt_grid_getPoints(&(*self)->grid, cellId, 2, &v3[0], &v2[0]);

        Vec3 a = v1 - v0;
        Vec3 b = v2 - v1;
        Vec3 c = v2 - v3;
        Vec3 d = v3 - v0;

        // Reference normal for this cell, computed from the actual 3D embedded
        // corner points (cross of the two diagonals) rather than assumed to be
        // zHat -- this is what lets a cell be genuinely non-planar (e.g. a
        // curved surface mesh in real x,y,z) without the Jacobian/dual-basis
        // silently discarding whichever coordinate isn't x or y. For a flat,
        // z=0 quad this reduces exactly to (0,0,1), the previous implicit
        // assumption, so behaviour on such meshes is unchanged.
        normal = cross(v2 - v0, v3 - v1);
        double normalNorm = sqrt(dot(normal, normal));
        if (normalNorm > 0) {
            normal = normal / normalNorm;
        }
        else {
            // degenerate (zero-area) quad -- fall back to the old assumption
            // rather than dividing by zero
            normal[0] = 0.; normal[1] = 0.; normal[2] = 1.;
        }

        // Jacobians attached to each vertex (can be zero if points are degenerate).
        // crossDot(x, y, normal) is normal . (x cross y); this used to be
        // crossDotZHat(x, y) (= zHat . (x cross y), i.e. just x[0]*y[1]-x[1]*y[0]),
        // which silently assumed the cell lies flat in the z=0 plane.
        double a013 = crossDot(a, d, normal);
        double a120 = crossDot(a, b, normal);
        double a231 = crossDot(c, b, normal);
        double a302 = crossDot(c, d, normal);

        // Cell-average Jacobian, should be a strictly positive quantity if nodes are
        // ordered correctly
        double jacAvg = 0.25*(a013 + a120 + a231 + a302);
        if (jacAvg <= 0) {
            std::stringstream msg;
            msg << "bad cell " << cellId << " vertices: " <<
                            v0 << ";" << v1 << ";" << v2  << ";" << v3;
            mntlog::warn(__FILE__, __func__, __LINE__, msg.str());
            ier = 1;
        }

        // cotangent vectors obtained by finite differencing and linearly interpolating
        // in the other direction
        drdXsi = (1.0 - eta)*a + eta*c;
        drdEta = (1.0 - xsi)*d + xsi*b;

        // Jacobian at the target point, consistent with drdXsi and drdEta. The dual
        // basis cross(drdEta, normal)/jac, cross(normal, drdXsi)/jac (and the face
        // vectors) are exact only with this pointwise value; the cell average differs
        // from it by O(h) on non-parallelogram cells, which limits higher order
        // elements to first order.
        jac = crossDot(drdXsi, drdEta, normal);

        // In a cell with a collapsed edge (e.g. a pole cell of a lon-lat grid in x, y, z
        // coordinates) the Jacobian vanishes at the collapsed vertex and the vector
        // there is a 0/0 limit. Evaluate it just inside the cell instead, moving the
        // point a distance of at most 0.5*MNT_COLLAPSED_SHIFT towards the cell centre.
        const double MNT_COLLAPSED_JAC_TOL = 1.e-10;
        const double MNT_COLLAPSED_SHIFT = 1.e-8;
        if (jacAvg > 0 && jac <= MNT_COLLAPSED_JAC_TOL*jacAvg) {
            xsi = 0.5 + (1.0 - MNT_COLLAPSED_SHIFT)*(xsi - 0.5);
            eta = 0.5 + (1.0 - MNT_COLLAPSED_SHIFT)*(eta - 0.5);
            drdXsi = (1.0 - eta)*a + eta*c;
            drdEta = (1.0 - xsi)*d + xsi*b;
            jac = crossDot(drdXsi, drdEta, normal);
        }

        if (jac <= 0) {
            std::stringstream msg;
            msg << "non-positive Jacobian " << jac << " in cell " << cellId <<
                            " at parametric coordinates " << xsi << ", " << eta;
            mntlog::warn(__FILE__, __func__, __LINE__, msg.str());
            ier = 1;
        }

        return ier;
}
#endif // MNT_VECTOR_INTERP
