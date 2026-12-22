/* Oregonator (Belousov-Zhabotinskii reaction), stiff ODE of dimension 3.
 *
 * Source: Test Set for IVP Solvers (INdAM-Bari), problem OREGO,
 *   https://archimede.uniba.it/~testset/report/orego.pdf
 *   https://archimede.uniba.it/~testset/src/problems/orego.f  (equations, reference)
 * The Test Set form is y' = f(y); here G = y' - f(y). t in [0, 360].
 * Reference at t = 360: Test Set solut(), RADAU in double precision
 * (rtol = h0 = 1.1e-18, atol = 1.1e-40).
 */
#include "bench_problem.h"

#include <stddef.h>

static const double S = 77.27, Q = 8.375e-6, W = 0.161;

static void orego_f(const double *y, double *f)
{
   f[0] = S * (y[1] + y[0] * (1.0 - Q * y[0] - y[1]));
   f[1] = (y[2] - (1.0 + y[0]) * y[1]) / S;
   f[2] = W * (y[0] - y[2]);
}

static int orego_res(void *ctx, double t, const double *y, const double *ydot, double *r)
{
   double f[3];
   (void)ctx; (void)t;
   orego_f(y, f);
   for (int i = 0; i < 3; i++) r[i] = ydot[i] - f[i];
   return 0;
}

/* J = -df/dy + cj I, dense column-major. */
static int orego_jac(void *ctx, double t, const double *y, const double *ydot, double cj,
                     double *J)
{
   (void)ctx; (void)t; (void)ydot;
   J[0 + 0 * 3] = cj - S * (1.0 - 2.0 * Q * y[0] - y[1]);
   J[1 + 0 * 3] = y[1] / S;
   J[2 + 0 * 3] = -W;
   J[0 + 1 * 3] = -S * (1.0 - y[0]);
   J[1 + 1 * 3] = cj + (1.0 + y[0]) / S;
   J[1 + 2 * 3] = -1.0 / S;
   J[2 + 2 * 3] = cj + W;
   return 0;
}

static void orego_initial(void *ctx, double *y0, double *ydot0)
{
   (void)ctx;
   y0[0] = 1.0; y0[1] = 2.0; y0[2] = 3.0;
   orego_f(y0, ydot0);
}

static int orego_reference(void *ctx, double *yref)
{
   (void)ctx;
   yref[0] = 0.1000814870318523e+1;
   yref[1] = 0.1228178521549917e+4;
   yref[2] = 0.1320554942846706e+3;
   return 0;
}

const bench_problem bench_problem_orego = {
   .name = "orego",
   .description = "Oregonator, stiff ODE, 3 equations (Test Set OREGO)",
   .neq = 3,
   .index = 0,
   .t0 = 0.0,
   .tend = 360.0,
   .initial = orego_initial,
   .res = orego_res,
   .jac = orego_jac,
   .ml = -1,
   .mu = -1,
   .reference = orego_reference,
};
