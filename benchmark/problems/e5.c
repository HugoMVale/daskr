/* E5: chemical pyrolysis, very stiff and badly scaled ODE of dimension 4.
 *
 * Source: Test Set for IVP Solvers (INdAM-Bari), problem E5,
 *   https://archimede.uniba.it/~testset/report/e5.pdf
 *   https://archimede.uniba.it/~testset/src/problems/e5.f  (equations, reference)
 * The Test Set form is y' = f(y); here G = y' - f(y). t in [0, 1e13].
 *    y1' = -A y1 - B y1 y3            y4' = B y1 y3 - C y4
 *    y2' =  A y1 - C M y2 y3          y3' = y2' - y4'
 * y3' is evaluated as the difference y2' - y4', as the Test Set does: y2 - y3 - y4 is an
 * invariant, and the sum of the four terms suffers from cancellation.
 *
 * Tolerances: y2, y3, y4 stay below 2e-9, so that a scalar atol = rtol would switch off
 * their error control (and the solution then becomes negative and unstable). atol is
 * scaled by 1e-18 for all components, which gives atol = 1e-24 at the middle of the
 * tolerance range; the Test Set recommends atol = 1.7e-24.
 *
 * Output points: 1e-5, 1e-4, .., 1e13. They are needed by DASKR, whose smallest step is
 * 4 eps max(|t|, |tout|): with the single output point 1e13 it would be 9e-3, which is
 * too large for the initial phase.
 * Reference at tend: Test Set solut(), RADAU in double precision. |yref| <= 1e-22 is far
 * below atol/rtol = 1e-18, so mescd measures the absolute error in units of 1e-18.
 */
#include "bench_problem.h"

#include <math.h>
#include <stddef.h>

static const double A = 7.89e-10, B = 1.1e7, C = 1.13e3, M = 1.0e6;

static void e5_f(const double *y, double *f)
{
   const double p1 = A * y[0], p2 = B * y[0] * y[2], p3 = C * M * y[1] * y[2],
                p4 = C * y[3];
   f[0] = -p1 - p2;
   f[1] = p1 - p3;
   f[3] = p2 - p4;
   f[2] = f[1] - f[3];
}

static int e5_res(void *ctx, double t, const double *y, const double *ydot, double *r)
{
   double f[4];
   (void)ctx; (void)t;
   e5_f(y, f);
   for (int i = 0; i < 4; i++) r[i] = ydot[i] - f[i];
   return 0;
}

/* J = -df/dy + cj I, dense column-major. */
static int e5_jac(void *ctx, double t, const double *y, const double *ydot, double cj,
                  double *J)
{
   const double b1 = B * y[0], b3 = B * y[2], c2 = C * M * y[1], c3 = C * M * y[2];
   (void)ctx; (void)t; (void)ydot;
#define G(i, j) J[(i) + (j) * 4]
   G(0, 0) = cj + A + b3;  G(0, 2) = b1;
   G(1, 0) = -A;           G(1, 1) = cj + c3;  G(1, 2) = c2;
   G(2, 0) = -A + b3;      G(2, 1) = c3;       G(2, 2) = cj + c2 + b1;  G(2, 3) = -C;
   G(3, 0) = -b3;          G(3, 2) = -b1;      G(3, 3) = cj + C;
#undef G
   return 0;
}

static void e5_initial(void *ctx, double *y0, double *ydot0)
{
   (void)ctx;
   y0[0] = 1.76e-3; y0[1] = 0.0; y0[2] = 0.0; y0[3] = 0.0;
   e5_f(y0, ydot0);
}

static void e5_atol_scale(void *ctx, double *s)
{
   (void)ctx;
   for (int i = 0; i < 4; i++) s[i] = 1.0e-18;
}

static int e5_reference(void *ctx, double *yref)
{
   (void)ctx;
   yref[0] = 0.1152903278711829e-290;
   yref[1] = 0.8867655517642120e-22;
   yref[2] = 0.8854814626268838e-22;
   yref[3] = 0.0;
   return 0;
}

/* 19 output points: 10^k, k = -5..13. */
static double e5_output(void *ctx, int k)
{
   (void)ctx;
   return k >= 18 ? 1.0e13 : pow(10.0, (double)(k - 5));
}

const bench_problem bench_problem_e5 = {
   .name = "e5",
   .description = "E5 chemical pyrolysis, very stiff ODE, 4 equations (Test Set E5)",
   .neq = 4,
   .index = 0,
   .t0 = 0.0,
   .tend = 1.0e13,
   .initial = e5_initial,
   .atol_scale = e5_atol_scale,
   .res = e5_res,
   .jac = e5_jac,
   .ml = -1,
   .mu = -1,
   .reference = e5_reference,
   .nout = 19,
   .output = e5_output,
};
