/* Helpers shared by the backends and the runner. */
#ifndef BENCH_UTIL_H
#define BENCH_UTIL_H

#include "bench_solver.h"

#ifdef __cplusplus
extern "C" {
#endif

/* Canonical compact band (bench_problem.h: ld = ml + mu + 1, element (i, j) at
   (i - j + mu) + j*ld) to dense column-major storage (ld = neq). `dense` must be zero on
   entry. O(neq*(ml+mu+1)) plus the zeroing of the dense matrix, which the solver does. */
void bench_band_to_dense(int neq, int ml, int mu, const double *band, double *dense);

/* Canonical compact band to the LINPACK band storage of DASKR (ldpd = 2*ml + mu + 1,
   element (i, j) at (i - j + ml + mu) + j*ldpd). `pd` must be zero on entry. */
void bench_band_to_linpack(int neq, int ml, int mu, const double *band, double *pd);

/* Deterministic perturbation of the values that an initial-condition calculation
 * computes:
   ic = ALGEBRAIC: y_i for algebraic i, ydot_i for differential i (alg may not be NULL);
   ic = Y: all y_i. Each value v becomes v + s_i * eps * (|v| + 1), with s_i = +1 for even
   i and -1 for odd i. The same function is used by all backends. */
void bench_perturb_ic(int neq, bench_ic ic, const int *alg, double eps, double *y,
                      double *ydot);

#ifdef __cplusplus
}
#endif

#endif /* BENCH_UTIL_H */
