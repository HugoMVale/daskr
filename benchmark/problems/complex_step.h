/* Jacobians by the complex-step method: df_i/dy_j = Im f_i(y + i h e_j) / h with a tiny
 * h, exact to rounding (no cancellation). A right-hand side is written once, in a file
 * <name>_rhs.inc in terms of SCALAR, and included twice, for double and double complex;
 * <tgmath.h> selects the elementary functions. */
#ifndef COMPLEX_STEP_H
#define COMPLEX_STEP_H

#include <complex.h>
#include <tgmath.h>

#define CS_H 1.0e-30

/* y -> z + i h e_j */
static inline void cs_perturb(int n, const double *y, int j, double complex *z)
{
   for (int i = 0; i < n; i++) z[i] = y[i];
   z[j] += CS_H * I;
}

/* J(:, j) += sign * df/dy_j, from f evaluated at the perturbed point. */
static inline void cs_column(int n, const double complex *f, double sign, double *Jj)
{
   for (int i = 0; i < n; i++) Jj[i] += sign * (cimag(f[i]) / CS_H);
}

#endif /* COMPLEX_STEP_H */
