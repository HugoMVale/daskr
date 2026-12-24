/* Dense and banded linear solvers with the LU factorization of LAPACK, for the C interface of
 * daskr. They are in the separate library `daskr_lapack`: link with -ldaskr_lapack -ldaskr and
 * a LAPACK, such as -lopenblas. */
#ifndef DASKR_LAPACK_H
#define DASKR_LAPACK_H

#include <daskr/daskr.h>

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief daskr_dense_solver() with `dgetrf` and `dgetrs` of LAPACK (experimental: the
 *        interface can still change).
 *
 * @param jac  Evaluates the matrix; NULL: finite differences.
 * @return The linear solver, or NULL if memory runs out; release it with
 *         daskr_linear_solver_destroy().
 */
daskr_linear_solver *daskr_lapack_dense_solver(daskr_jac_fn jac);

/**
 * @brief daskr_banded_solver() with `dgbtrf` and `dgbtrs` of LAPACK (experimental, as above).
 *
 * @param ml   Lower half-bandwidth, `0 <= ml < neq`.
 * @param mu   Upper half-bandwidth, `0 <= mu < neq`.
 * @param jac  Evaluates the matrix; NULL: finite differences.
 * @return As daskr_lapack_dense_solver().
 */
daskr_linear_solver *daskr_lapack_banded_solver(int ml, int mu, daskr_jac_fn jac);

#ifdef __cplusplus
}
#endif

#endif /* DASKR_LAPACK_H */
