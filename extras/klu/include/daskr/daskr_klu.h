/* Sparse direct linear solver with KLU, of SuiteSparse, for the C interface of daskr. It is in
 * the separate library `daskr_klu`: link with -ldaskr_klu -ldaskr -lklu. KLU has the license
 * LGPL 2.1 or later. */
#ifndef DASKR_KLU_H
#define DASKR_KLU_H

#include <daskr/daskr.h>

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief daskr_user_sparse_solver() with the factorization of KLU (experimental: the interface can
 *        still change).
 *
 * @param neq     Problem size.
 * @param colptr  The pattern, by columns; see daskr_user_sparse_solver().
 * @param rowind  Row of each element.
 * @param jac     Evaluates the elements; NULL: finite differences.
 * @return The linear solver, or NULL if memory runs out; release it with
 *         daskr_linear_solver_destroy().
 */
daskr_linear_solver *daskr_klu_solver(int neq, const int *colptr, const int *rowind,
                                      daskr_sparse_jac_fn jac);

#ifdef __cplusplus
}
#endif

#endif /* DASKR_KLU_H */
