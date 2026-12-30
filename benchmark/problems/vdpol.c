/* Van der Pol oscillator, stiff ODE of dimension 2.
 *
 * Source: Test Set for IVP Solvers (INdAM-Bari), problem VDPOL,
 *   https://archimede.uniba.it/~testset/report/vdpol.pdf
 *   https://archimede.uniba.it/~testset/src/problems/vdpol.f
 * The Test Set gives two scalings; this is the "epsilon" one,
 *    y1' = y2,   eps y2' = (1 - y1^2) y2 - y1,   eps = 1e-6,   t in [0, 2].
 * The second equation is divided by eps, as in the Test Set: G = y' - f(y).
 * Reference at t = 2: Test Set (report, section on the reference solution).
 */
#include "bench_problem.h"

#include <stddef.h>

static const double EPS = 1.0e-6;

static int vdpol_res(void *ctx, double t, const double *y, const double *ydot, double *r)
{
   (void)ctx; (void)t;
   r[0] = ydot[0] - y[1];
   r[1] = ydot[1] - ((1.0 - y[0] * y[0]) * y[1] - y[0]) / EPS;
   return 0;
}

/* J = -df/dy + cj I, dense column-major. */
static int vdpol_jac(void *ctx, double t, const double *y, const double *ydot, double cj,
                     double *J)
{
   (void)ctx; (void)t; (void)ydot;
   J[0] = cj;
   J[1] = (2.0 * y[0] * y[1] + 1.0) / EPS;
   J[2] = -1.0;
   J[3] = cj - (1.0 - y[0] * y[0]) / EPS;
   return 0;
}

static void vdpol_initial(void *ctx, double *y0, double *ydot0)
{
   (void)ctx;
   y0[0] = 2.0;
   y0[1] = 0.0;
   ydot0[0] = 0.0;
   ydot0[1] = -2.0 / EPS;
}

static int vdpol_reference(void *ctx, double *yref)
{
   (void)ctx;
   yref[0] = 0.1706167732170483e+1;
   yref[1] = -0.8928097010247975e+0;
   return 0;
}

const bench_problem bench_problem_vdpol = {
   .name = "vdpol",
   .description = "Van der Pol oscillator, eps = 1e-6, stiff ODE (Test Set VDPOL)",
   .neq = 2,
   .index = 0,
   .t0 = 0.0,
   .tend = 2.0,
   .initial = vdpol_initial,
   .res = vdpol_res,
   .jac = vdpol_jac,
   .ml = -1,
   .mu = -1,
   .reference = vdpol_reference,
};
