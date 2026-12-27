/* Sparse direct linear solver with SuperLU (the sequential one), for the C interface of daskr.
 * It is in the separate library `daskr_superlu`: link with -ldaskr_superlu -ldaskr -lsuperlu.
 *
 * If memory runs out, SuperLU can stop the program: it calls exit(). The other solvers of
 * daskr return a status instead. */
#ifndef DASKR_SUPERLU_H
#define DASKR_SUPERLU_H

#include <daskr/daskr.h>

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief daskr_user_sparse_solver() with the factorization of SuperLU (experimental: the interface
 *        can still change).
 *
 * The order of the elimination depends on the pattern and on the pivots: that of a nearly
 * symmetric matrix, or COLAMD.
 *
 * @param neq     Problem size.
 * @param colptr  The pattern, by columns; see daskr_user_sparse_solver().
 * @param rowind  Row of each element.
 * @param jac     Evaluates the elements; NULL: finite differences.
 * @return The linear solver, or NULL if memory runs out; release it with
 *         daskr_linear_solver_destroy().
 */
daskr_linear_solver *daskr_superlu_solver(int neq, const int *colptr, const int *rowind,
                                          daskr_sparse_jac_fn jac);

#ifdef __cplusplus
}
#endif

#endif /* DASKR_SUPERLU_H */
