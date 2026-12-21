/* "linear": a small linear DAE of index 1 with a closed-form solution, used to validate
 * the backends (the integrators, the Jacobian storage conversions, the root finding).
 *
 *    y1' = -y1
 *    y2' = -2 y2 + y1
 *     0  = y3 - (y1 + y2)
 *
 * y(0) = (1, 0, 1), exact solution
 *    y1 = exp(-t),  y2 = exp(-t) - exp(-2t),  y3 = 2 exp(-t) - exp(-2t).
 *
 * Root functions (both decreasing, each crossing zero once):
 *    g1 = y1 - 0.5,  zero at t = ln 2          = 0.6931471805599453094
 *    g2 = y3 - 0.6,  zero at t = -ln(1 - sqrt(0.4)) = 1.0009109663803995317
 *       (exp(-t) = 1 - sqrt(0.4), from 2u - u^2 = 0.6; computed with 40-digit decimals)
 *
 * The iteration matrix is lower triangular: it is declared as a band, ml = 2, mu = 0.
 */
#include "bench_problem.h"

#include <math.h>
#include <stddef.h>

#define LIN_NEQ 3

static int lin_res(void *ctx, double t, const double *y, const double *ydot, double *r)
{
   (void)ctx; (void)t;
   r[0] = ydot[0] + y[0];
   r[1] = ydot[1] + 2.0 * y[1] - y[0];
   r[2] = y[2] - (y[0] + y[1]);
   return 0;
}

/* J = dG/dy + cj dG/dydot in the canonical band storage (ml = 2, mu = 0, ld = 3):
   element (i, j) is J[(i - j) + 3 j]. A backend that solves with a dense matrix expands
   this band to dense storage. J is zero on entry. */
static int lin_jac(void *ctx, double t, const double *y, const double *ydot, double cj,
                   double *J)
{
   (void)ctx; (void)t; (void)y; (void)ydot;
   J[0 + 3 * 0] = 1.0 + cj;                           /* (0, 0) */
   J[1 + 3 * 0] = -1.0;                               /* (1, 0) */
   J[0 + 3 * 1] = 2.0 + cj;                           /* (1, 1) */
   J[2 + 3 * 0] = -1.0;                               /* (2, 0) */
   J[1 + 3 * 1] = -1.0;                               /* (2, 1) */
   J[0 + 3 * 2] = 1.0;                                /* (2, 2) */
   return 0;
}

static void lin_initial(void *ctx, double *y0, double *ydot0)
{
   (void)ctx;
   y0[0] = 1.0; y0[1] = 0.0; y0[2] = 1.0;
   ydot0[0] = -1.0; ydot0[1] = 1.0; ydot0[2] = 0.0;
}

static void lin_algebraic(void *ctx, int *alg)
{
   (void)ctx;
   alg[0] = 0; alg[1] = 0; alg[2] = 1;
}

static void lin_roots(void *ctx, double t, const double *y, const double *ydot, double *g)
{
   (void)ctx; (void)t; (void)ydot;
   g[0] = y[0] - 0.5;
   g[1] = y[2] - 0.6;
}

static void lin_nonnegative(void *ctx, int *nonneg)
{
   (void)ctx;
   nonneg[0] = 1; nonneg[1] = 1; nonneg[2] = 1;
}

static int lin_reference(void *ctx, double *yref)
{
   const double e1 = exp(-10.0), e2 = exp(-20.0);
   (void)ctx;
   yref[0] = e1;
   yref[1] = e1 - e2;
   yref[2] = 2.0 * e1 - e2;
   return 0;
}

static int lin_reference_at(void *ctx, double t, double *y)
{
   const double e1 = exp(-t), e2 = exp(-2.0 * t);
   (void)ctx;
   y[0] = e1;
   y[1] = e1 - e2;
   y[2] = 2.0 * e1 - e2;
   return 0;
}

static double lin_output(void *ctx, int k)
{
   (void)ctx;
   return (double)(k + 1);   /* 1, 2, ..., 10 */
}

const bench_problem bench_problem_linear = {
   .name = "linear",
   .description = "linear index-1 DAE with closed-form solution (validation)",
   .neq = LIN_NEQ,
   .default_n = 0,
   .index = 1,
   .t0 = 0.0,
   .tend = 10.0,
   .initial = lin_initial,
   .algebraic = lin_algebraic,
   .exclude_algebraic = 0,
   .res = lin_res,
   .jac = lin_jac,
   .ml = 2,
   .mu = 0,
   .nroots = 2,
   .roots = lin_roots,
   .nonnegative = lin_nonnegative,
   .reference = lin_reference,
   .reference_at = lin_reference_at,
   .nout = 10,
   .output = lin_output,
};
