/* NAND gate: three MOSFETs, implicit differential equation of dimension 14 (index 0).
 *
 * Source: Test Set for IVP Solvers (INdAM-Bari), problem NAND,
 *   https://archimede.uniba.it/~testset/report/nand.pdf
 *   https://archimede.uniba.it/~testset/src/problems/nand.f  (equations, reference)
 * The Test Set form is C(y) y' = f(t, y): node potentials y and a voltage-dependent
 * capacitance matrix C. Here G = C(y) y' - f(t, y). t in [0, 80] ns. The circuit is a
 * list of transistors (mosfet.h): a depletion load between the supply and the output node
 * 5, and two enhancement transistors in series from node 5 through node 10 to ground.
 *
 * The input signals are trapezoidal pulses; f is discontinuous (their derivatives jump)
 * at multiples of 5 ns. The Test Set driver restarts the integration there; this
 * benchmark integrates across.
 *
 * Initial values: those of the Test Set, y'(0) = 0.
 * The gain of the enhancement transistors for reversed polarity is 1.748e-4 in the Test
 * Set source, a tenth of the value for normal polarity (1.748e-3, the only one in the
 * report). It is kept, since the reference solution was computed with that source.
 * Reference at t = 80: Test Set solut(), PSIDE on a Cray C90 (rtol = atol = 1e-16).
 */
#include "bench_problem.h"

#include <stddef.h>

#include "mosfet.h"

#define NEQ 14

static const double C9 = 0.5e-4;   /* capacitance of the nodes 5 and 10 to ground */

static const mos_type types[2] = {
   {-2.43, 0.2, 1.28, 5.35e-4, 5.35e-4},       /* depletion */
   {0.2, 0.035, 1.01, 1.748e-3, 1.748e-4}};    /* enhancement */

static const mos_params par = {4.0, 4.0, 10.0, 10.0, 0.6e-4, 0.6e-4, 2.4e-5,
                               0.02, 1.0e-14, 25.85, 5.0, -2.5, types};

#define ND 3
static const mos_device dev[ND] = {{1, 5, SUPPLY, 5, 0},
                                   {6, 10, 5, INPUT(0), 1},
                                   {11, GROUND, 10, INPUT(1), 1}};

/* Trapezoidal pulse between 0 and 5 V: rises at `delay` for 5 ns, falls at `down`. */
static void pulse(double t, double delay, double down, double period, double *v,
                  double *vd)
{
   const double tau = fmod(t, period);
   *v = *vd = 0.0;
   if (tau > down + 5.0) return;
   if (tau > down) { *v = down + 5.0 - tau; *vd = -1.0; return; }
   if (tau > delay + 5.0) { *v = 5.0; return; }
   if (tau > delay) { *v = tau - delay; *vd = 1.0; }
}

static void inputs(double t, double *v, double *vd)
{
   pulse(t, 5.0, 15.0, 20.0, &v[0], &vd[0]);
   pulse(t, 15.0, 35.0, 40.0, &v[1], &vd[1]);
}

/* r += C(y) x; if A is not NULL, A += cj C(y) + d(C(y) x)/dy. */
static void capacitances(const double *y, const double *x, double *r, double *A,
                         double cj)
{
   for (int k = 0; k < ND; k++)
      for (int e = 0; e < 4; e++) {
         /* e = 0, 1: gate capacitances; e = 2, 3: source and drain junctions */
         const int n = dev[k].n + e;
         const int m = e < 2 ? dev[k].gate : (e == 2 ? dev[k].source : dev[k].drain);
         const double dx = x[n - 1] - (m >= 1 ? x[m - 1] : 0.0);
         double c = e == 0 ? par.cgs : par.cgd, dc = 0.0;
         if (e >= 2) {
            const double um = m >= 1 ? y[m - 1] : (m == SUPPLY ? par.vdd : 0.0);
            c = mos_capacitance(&par, y[n - 1] - um, &dc);
         }
         if (r) {
            r[n - 1] += c * dx;
            if (m >= 1) r[m - 1] -= c * dx;
         }
         if (A) {
            const double a = cj * c + dc * dx;
            mos_add(A, NEQ, n, n, a);
            mos_add(A, NEQ, n, m, -a);
            mos_add(A, NEQ, m, n, -a);
            mos_add(A, NEQ, m, m, a);
         }
      }
   if (r) { r[4] += C9 * x[4]; r[9] += C9 * x[9]; }
   if (A) { mos_add(A, NEQ, 5, 5, cj * C9); mos_add(A, NEQ, 10, 10, cj * C9); }
}

static int nand_res(void *ctx, double t, const double *y, const double *ydot, double *r)
{
   double v[2], vd[2], f[NEQ] = {0.0};
   (void)ctx;
   inputs(t, v, vd);
   if (mos_currents(&par, dev, ND, y, v, vd, f, NULL, 0, 0.0) != 0) return 1;
   for (int i = 0; i < NEQ; i++) r[i] = -f[i];
   capacitances(y, ydot, r, NULL, 0.0);
   return 0;
}

/* J = dG/dy + cj C(y), dense column-major. */
static int nand_jac(void *ctx, double t, const double *y, const double *ydot, double cj,
                    double *J)
{
   double v[2], vd[2];
   (void)ctx;
   inputs(t, v, vd);
   if (mos_currents(&par, dev, ND, y, v, vd, NULL, J, NEQ, -1.0) != 0) return 1;
   capacitances(y, ydot, NULL, J, cj);
   return 0;
}

static void nand_initial(void *ctx, double *y0, double *ydot0)
{
   static const double init[NEQ] = {5.0, 5.0, -2.5, -2.5, 5.0, 3.62385, 5.0,
                                    -2.5, -2.5, 3.62385, 0.0, 3.62385, -2.5, -2.5};
   (void)ctx;
   for (int i = 0; i < NEQ; i++) {
      y0[i] = init[i];
      ydot0[i] = 0.0;
   }
}

static int nand_reference(void *ctx, double *yref)
{
   static const double ref[NEQ] = {
      0.4971088699385777e+1, 0.4999752103929311e+1, -0.2499998781491227e+1,
      -0.2499999999999975e+1, 0.4970837023296724e+1, -0.2091214032073855e+0,
      0.4970593243278363e+1, -0.2500077409198803e+1, -0.2499998781491227e+1,
      -0.2090289583878100e+0, -0.2399999999966269e-3, -0.2091214032073855e+0,
      -0.2499999999999991e+1, -0.2500077409198803e+1};
   (void)ctx;
   for (int i = 0; i < NEQ; i++) yref[i] = ref[i];
   return 0;
}

const bench_problem bench_problem_nand = {
   .name = "nand",
   .description = "NAND gate, implicit ODE C(y) y' = f, 14 equations (Test Set NAND)",
   .neq = NEQ,
   .index = 0,
   .t0 = 0.0,
   .tend = 80.0,
   .initial = nand_initial,
   .res = nand_res,
   .jac = nand_jac,
   .ml = -1,
   .mu = -1,
   .reference = nand_reference,
};
