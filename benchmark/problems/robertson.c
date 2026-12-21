/* Robertson chemical kinetics as an index-1 DAE.
 *
 * Source: Test Set for IVP Solvers (INdAM-Bari), problem ROBER,
 *   https://archimede.uniba.it/~testset/problems/rober.php
 *   https://archimede.uniba.it/~testset/src/problems/rober.f   (equations, reference)
 * The Test Set formulates it as an ODE with t in [0, 1e11]; the third equation is
 * replaced here by the conservation law, which gives the equivalent index-1 DAE
 *
 *    y1' = -0.04 y1 + 1e4 y2 y3
 *    y2' =  0.04 y1 - 1e4 y2 y3 - 3e7 y2^2
 *     0  =  y1 + y2 + y3 - 1
 *
 * The residual is G = (y1' - f1, y2' - f2, y1 + y2 + y3 - 1).
 * Reference at t = 1e11: the Test Set solut() values, computed with double precision
 * RADAU (rtol = atol = h0 = 1.1e-18). They solve the ODE form; the conservation law
 * holds to
 * rounding.
 * Test Set tolerances: the Test Set driver chooses rtol = atol on a grid of values; the
 * problem file itself prescribes none.
 */
#include "bench_problem.h"

#include <math.h>
#include <stddef.h>

static const double k1 = 0.04, k2 = 1.0e4, k3 = 3.0e7;

static int rob_res(void *ctx, double t, const double *y, const double *ydot, double *r)
{
   (void)ctx; (void)t;
   r[0] = ydot[0] + k1 * y[0] - k2 * y[1] * y[2];
   r[1] = ydot[1] - k1 * y[0] + k2 * y[1] * y[2] + k3 * y[1] * y[1];
   r[2] = y[0] + y[1] + y[2] - 1.0;
   return 0;
}

/* J = dG/dy + cj dG/dydot, dense column-major (J is zero on entry). */
static int rob_jac(void *ctx, double t, const double *y, const double *ydot, double cj,
                   double *J)
{
   (void)ctx; (void)t; (void)ydot;
   J[0 + 0 * 3] = k1 + cj;
   J[1 + 0 * 3] = -k1;
   J[2 + 0 * 3] = 1.0;
   J[0 + 1 * 3] = -k2 * y[2];
   J[1 + 1 * 3] = k2 * y[2] + 2.0 * k3 * y[1] + cj;
   J[2 + 1 * 3] = 1.0;
   J[0 + 2 * 3] = -k2 * y[1];
   J[1 + 2 * 3] = k2 * y[1];
   J[2 + 2 * 3] = 1.0;
   return 0;
}

static void rob_initial(void *ctx, double *y0, double *ydot0)
{
   (void)ctx;
   y0[0] = 1.0; y0[1] = 0.0; y0[2] = 0.0;
   ydot0[0] = -k1; ydot0[1] = k1; ydot0[2] = 0.0;
}

static void rob_algebraic(void *ctx, int *alg)
{
   (void)ctx;
   alg[0] = 0; alg[1] = 0; alg[2] = 1;
}

/* y2 is tiny (<= 4e-5): give it a smaller absolute tolerance. */
static void rob_atol_scale(void *ctx, double *s)
{
   (void)ctx;
   s[0] = 1.0; s[1] = 1.0e-4; s[2] = 1.0;
}

/* g1 = y1 - 1e-4, g2 = y2 - 1e-5 */
static void rob_roots(void *ctx, double t, const double *y, const double *ydot, double *g)
{
   (void)ctx; (void)t; (void)ydot;
   g[0] = y[0] - 1.0e-4;
   g[1] = y[1] - 1.0e-5;
}

static void rob_nonnegative(void *ctx, int *nn)
{
   (void)ctx;
   nn[0] = nn[1] = nn[2] = 1;
}

static int rob_reference(void *ctx, double *yref)
{
   (void)ctx;
   yref[0] = 0.2083340149701255e-07;
   yref[1] = 0.8333360770334713e-13;
   yref[2] = 0.9999999791665050e+00;
   return 0;
}

/* 12 output points: 0.4 * 10^k, k = 0..10, then tend = 1e11 (a log grid). */
static double rob_output(void *ctx, int k)
{
   (void)ctx;
   if (k >= 11) return 1.0e11;
   return 0.4 * pow(10.0, (double)k);
}

const bench_problem bench_problem_robertson = {
   "robertson",
   "Robertson kinetics, index-1 DAE, stiff, 2 roots (Test Set ROBER)",
   3, NULL, NULL, NULL, 0,
   1,
   0.0, 1.0e11,
   rob_initial,
   rob_algebraic, 0,
   rob_atol_scale,
   rob_res, rob_jac, -1, -1,
   NULL, NULL,
   2, rob_roots,
   rob_nonnegative,
   rob_reference,
   12, rob_output,
   NULL, /* bandwidth: fixed (ml, mu above) */
   NULL  /* reference_at */
};
