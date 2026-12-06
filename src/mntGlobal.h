#ifndef MNT_GLOBAL
#define MNT_GLOBAL

#define MNT_CELL_BY_CELL_DATA 0
#define MNT_UNIQUE_EDGE_DATA 1
#define MNT_NUM_EDGES_PER_QUAD 4
#define MNT_NUM_VERTS_PER_QUAD 4
#define MNT_NUM_VERTS_PER_EDGE 2
#define MNT_FUNC_SPACE_W1 1
#define MNT_FUNC_SPACE_W2 2

// Collapsed cells (e.g. pole cells of a lon-lat grid in x, y, z): the pointwise Jacobian
// is treated as vanishing when it is below MNT_COLLAPSED_JAC_TOL times the cell-average
// Jacobian, in which case the target is moved inward, in parametric coordinates, by a
// relative amount MNT_COLLAPSED_SHIFT towards the cell centre (VectorInterp). PolylineIntegral
// (PolysegmentIter) cannot do that, as the parametric coordinates of a segment end at a collapsed
// vertex are 0/0 (NaN): it moves the end point inward along the segment by the same relative amount.
#define MNT_COLLAPSED_JAC_TOL 1.e-10
#define MNT_COLLAPSED_SHIFT 1.e-8

#endif // MNT_GLOBAL
