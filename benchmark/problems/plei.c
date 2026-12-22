/* Pleiades: seven stars in a plane, nonstiff ODE of dimension 28.
 *
 * Source: Test Set for IVP Solvers (INdAM-Bari), problem PLEI,
 *   https://archimede.uniba.it/~testset/report/plei.pdf
 *   https://archimede.uniba.it/~testset/src/problems/plei.f  (equations, reference)
 * z'' = f(z), written as a first-order system: y = (x1..x7, y1..y7, x', y'), the mass of
 * star j is j. Here G = y' - f(y). t in [0, 3].
 * Reference at t = 3: Test Set solut(), PSIDE on a Cray C90 (rtol = atol = 1e-16).
 */
#include "bench_problem.h"

#include <math.h>
#include <stddef.h>

#define NS 7            /* stars */
#define NEQ (4 * NS)

/* Accelerations a[0..6] (x) and a[7..13] (y). */
static void plei_accel(const double *y, double *a)
{
   for (int i = 0; i < 2 * NS; i++) a[i] = 0.0;
   for (int i = 0; i < NS; i++)
      for (int j = 0; j < i; j++) {
         const double dx = y[j] - y[i], dy = y[j + NS] - y[i + NS];
         const double r2 = dx * dx + dy * dy, w = 1.0 / (r2 * sqrt(r2));
         a[i] += (j + 1) * dx * w;
         a[i + NS] += (j + 1) * dy * w;
         a[j] -= (i + 1) * dx * w;
         a[j + NS] -= (i + 1) * dy * w;
      }
}

static int plei_res(void *ctx, double t, const double *y, const double *ydot, double *r)
{
   double a[2 * NS];
   (void)ctx; (void)t;
   plei_accel(y, a);
   for (int i = 0; i < 2 * NS; i++) {
      r[i] = ydot[i] - y[i + 2 * NS];
      r[i + 2 * NS] = ydot[i + 2 * NS] - a[i];
   }
   return 0;
}

/* J = -df/dy + cj I, dense column-major. */
static int plei_jac(void *ctx, double t, const double *y, const double *ydot, double cj,
                    double *J)
{
   const int v = 2 * NS;   /* offset of the velocities */
   (void)ctx; (void)t; (void)ydot;
#define G(i, j) J[(i) + (j) * NEQ]
   for (int i = 0; i < NS; i++)
      for (int j = 0; j < NS; j++) {
         double dx, dy, r2, w, h[2][2];
         if (j == i) continue;
         dx = y[j] - y[i];
         dy = y[j + NS] - y[i + NS];
         r2 = dx * dx + dy * dy;
         w = (j + 1) / (r2 * sqrt(r2));
         h[0][0] = w * (1.0 - 3.0 * dx * dx / r2);
         h[0][1] = h[1][0] = -3.0 * w * dx * dy / r2;
         h[1][1] = w * (1.0 - 3.0 * dy * dy / r2);
         for (int p = 0; p < 2; p++)
            for (int q = 0; q < 2; q++) {
               G(v + i + p * NS, j + q * NS) = -h[p][q];
               G(v + i + p * NS, i + q * NS) += h[p][q];
            }
      }
   for (int i = 0; i < v; i++) G(i, i + v) = -1.0;
   for (int i = 0; i < NEQ; i++) G(i, i) += cj;
#undef G
   return 0;
}

static void plei_initial(void *ctx, double *y0, double *ydot0)
{
   static const double init[NEQ] = {
      3.0, 3.0, -1.0, -3.0, 2.0, -2.0, 2.0,       /* x */
      3.0, -3.0, 2.0, 0.0, 0.0, -4.0, 4.0,        /* y */
      0.0, 0.0, 0.0, 0.0, 0.0, 1.75, -1.5,        /* x' */
      0.0, 0.0, 0.0, -1.25, 1.0, 0.0, 0.0};       /* y' */
   (void)ctx;
   for (int i = 0; i < NEQ; i++) y0[i] = init[i];
   for (int i = 0; i < 2 * NS; i++) ydot0[i] = y0[i + 2 * NS];
   plei_accel(y0, ydot0 + 2 * NS);
}

static int plei_reference(void *ctx, double *yref)
{
   static const double ref[NEQ] = {
      0.3706139143970502e+000, 0.3237284092057233e+001, -0.3222559032418324e+001,
      0.6597091455775310e+000, 0.3425581707156584e+000, 0.1562172101400631e+001,
      -0.7003092922212495e+000, -0.3943437585517392e+001, -0.3271380973972550e+001,
      0.5225081843456543e+001, -0.2590612434977470e+001, 0.1198213693392275e+001,
      -0.2429682344935824e+000, 0.1091449240428980e+001, 0.3417003806314313e+001,
      0.1354584501625501e+001, -0.2590065597810775e+001, 0.2025053734714242e+001,
      -0.1155815100160448e+001, -0.8072988170223021e+000, 0.5952396354208710e+000,
      -0.3741244961234010e+001, 0.3773459685750630e+000, 0.9386858869551073e+000,
      0.3667922227200571e+000, -0.3474046353808490e+000, 0.2344915448180937e+001,
      -0.1947020434263292e+001};
   (void)ctx;
   for (int i = 0; i < NEQ; i++) yref[i] = ref[i];
   return 0;
}

const bench_problem bench_problem_plei = {
   .name = "plei",
   .description = "Pleiades, celestial mechanics, 28 equations (Test Set PLEI)",
   .neq = NEQ,
   .index = 0,
   .t0 = 0.0,
   .tend = 3.0,
   .initial = plei_initial,
   .res = plei_res,
   .jac = plei_jac,
   .ml = -1,
   .mu = -1,
   .reference = plei_reference,
};
