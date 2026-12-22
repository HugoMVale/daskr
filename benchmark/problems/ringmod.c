/* Ring modulator, stiff and highly oscillatory ODE of dimension 15.
 *
 * Source: Test Set for IVP Solvers (INdAM-Bari), problem RINGMOD,
 *   https://archimede.uniba.it/~testset/report/ringmod.pdf
 *   https://archimede.uniba.it/~testset/src/problems/ringmod.f  (equations, reference)
 * The Test Set form is y' = f(t, y); here G = y' - f(t, y). t in [0, 1e-3]. This is the
 * ODE case, Cs = 2e-12 (Cs = 0 would give an index-2 DAE).
 * y1..y7 are voltages, y8..y15 currents.
 * Reference at t = 1e-3: Test Set solut(), RADAU with rtol = atol = 1e-12.
 */
#include "bench_problem.h"

#include <math.h>
#include <stddef.h>

#define NEQ 15

static const double C = 1.6e-8, CS = 2.0e-12, CP = 1.0e-8, R = 25.0e3, RP = 50.0,
                    LH = 4.45, LS1 = 2.0e-3, LS2 = 5.0e-4, LS3 = 5.0e-4, RG1 = 36.3,
                    RG2 = 17.3, RG3 = 17.3, RI = 50.0, RC = 600.0,
                    GAMMA = 40.67286402e-9, DELTA = 17.7493332;
static const double PI = 3.141592653589793238462643383;

/* Voltages of the four diodes; returns 1 (recoverable) if a diode voltage is so
   large that exp comes close to overflow, as the Test Set does. */
static int diodes(double t, const double *y, double *u)
{
   const double u2 = 2.0 * sin(2.0e4 * PI * t);
   u[0] = y[2] - y[4] - y[6] - u2;
   u[1] = -y[3] + y[5] - y[6] - u2;
   u[2] = y[3] + y[4] + y[6] + u2;
   u[3] = -y[2] - y[5] + y[6] + u2;
   for (int i = 0; i < 4; i++) if (DELTA * u[i] > 300.0) return 1;
   return 0;
}

static int ringmod_f(double t, const double *y, double *f)
{
   const double u1 = 0.5 * sin(2.0e3 * PI * t);
   double u[4], q[4];
   if (diodes(t, y, u) != 0) return 1;
   for (int i = 0; i < 4; i++) q[i] = GAMMA * (exp(DELTA * u[i]) - 1.0);
   f[0] = (y[7] - 0.5 * y[9] + 0.5 * y[10] + y[13] - y[0] / R) / C;
   f[1] = (y[8] - 0.5 * y[11] + 0.5 * y[12] + y[14] - y[1] / R) / C;
   f[2] = (y[9] - q[0] + q[3]) / CS;
   f[3] = (-y[10] + q[1] - q[2]) / CS;
   f[4] = (y[11] + q[0] - q[2]) / CS;
   f[5] = (-y[12] - q[1] + q[3]) / CS;
   f[6] = (-y[6] / RP + q[0] + q[1] - q[2] - q[3]) / CP;
   f[7] = -y[0] / LH;
   f[8] = -y[1] / LH;
   f[9] = (0.5 * y[0] - y[2] - RG2 * y[9]) / LS2;
   f[10] = (-0.5 * y[0] + y[3] - RG3 * y[10]) / LS3;
   f[11] = (0.5 * y[1] - y[4] - RG2 * y[11]) / LS2;
   f[12] = (-0.5 * y[1] + y[5] - RG3 * y[12]) / LS3;
   f[13] = (-y[0] + u1 - (RI + RG1) * y[13]) / LS1;
   f[14] = (-y[1] - (RC + RG1) * y[14]) / LS1;
   return 0;
}

static int ringmod_res(void *ctx, double t, const double *y, const double *ydot,
                       double *r)
{
   double f[NEQ];
   (void)ctx;
   if (ringmod_f(t, y, f) != 0) return 1;
   for (int i = 0; i < NEQ; i++) r[i] = ydot[i] - f[i];
   return 0;
}

/* J = -df/dy + cj I, dense column-major. */
static int ringmod_jac(void *ctx, double t, const double *y, const double *ydot,
                       double cj, double *J)
{
   /* du[k][j]: derivative of diode voltage k with respect to y[2 + j], j = 0..4 */
   static const double du[4][5] = {{1, 0, -1, 0, -1}, {0, -1, 0, 1, -1},
                                   {0, 1, 1, 0, 1}, {-1, 0, 0, -1, 1}};
   /* dq[i][k]: coefficient of diode current k in equation 2 + i */
   static const double dq[5][4] = {{-1, 0, 0, 1}, {0, 1, -1, 0}, {1, 0, -1, 0},
                                   {0, -1, 0, 1}, {1, 1, -1, -1}};
   double u[4], g[4];
   (void)ctx; (void)ydot;
   if (diodes(t, y, u) != 0) return 1;
   for (int k = 0; k < 4; k++) g[k] = GAMMA * DELTA * exp(DELTA * u[k]);
#define G(i, j) J[(i) + (j) * NEQ]
   for (int i = 0; i < 5; i++)
      for (int j = 0; j < 5; j++) {
         double s = 0.0;
         for (int k = 0; k < 4; k++) s += dq[i][k] * g[k] * du[k][j];
         G(2 + i, 2 + j) = -s / (i == 4 ? CP : CS);
      }
   G(6, 6) += 1.0 / (RP * CP);
   G(0, 0) = 1.0 / (R * C);    G(1, 1) = 1.0 / (R * C);
   G(0, 7) = -1.0 / C;         G(1, 8) = -1.0 / C;
   G(0, 9) = 0.5 / C;          G(1, 11) = 0.5 / C;
   G(0, 10) = -0.5 / C;        G(1, 12) = -0.5 / C;
   G(0, 13) = -1.0 / C;        G(1, 14) = -1.0 / C;
   G(2, 9) = -1.0 / CS;        G(3, 10) = 1.0 / CS;
   G(4, 11) = -1.0 / CS;       G(5, 12) = 1.0 / CS;
   G(7, 0) = 1.0 / LH;         G(8, 1) = 1.0 / LH;
   G(9, 0) = -0.5 / LS2;       G(11, 1) = -0.5 / LS2;
   G(9, 2) = 1.0 / LS2;        G(11, 4) = 1.0 / LS2;
   G(9, 9) = RG2 / LS2;        G(11, 11) = RG2 / LS2;
   G(10, 0) = 0.5 / LS3;       G(12, 1) = 0.5 / LS3;
   G(10, 3) = -1.0 / LS3;      G(12, 5) = -1.0 / LS3;
   G(10, 10) = RG3 / LS3;      G(12, 12) = RG3 / LS3;
   G(13, 0) = 1.0 / LS1;       G(14, 1) = 1.0 / LS1;
   G(13, 13) = (RI + RG1) / LS1;
   G(14, 14) = (RC + RG1) / LS1;
   for (int i = 0; i < NEQ; i++) G(i, i) += cj;
#undef G
   return 0;
}

static void ringmod_initial(void *ctx, double *y0, double *ydot0)
{
   (void)ctx;
   for (int i = 0; i < NEQ; i++) y0[i] = 0.0;
   (void)ringmod_f(0.0, y0, ydot0);
}

static int ringmod_reference(void *ctx, double *yref)
{
   static const double ref[NEQ] = {
      -0.2339057358486745e-001, -0.7367485485540825e-002, 0.2582956709291169e+000,
      -0.4064465721283450e+000, -0.4039455665149794e+000, 0.2607966765422943e+000,
      0.1106761861269975e+000, 0.2939904342435596e-006, -0.2840029933642329e-007,
      0.7267198267264553e-003, 0.7929487196960840e-003, -0.7255283495698965e-003,
      -0.7941401968526521e-003, 0.7088495416976114e-004, 0.2390059075236570e-004};
   (void)ctx;
   for (int i = 0; i < NEQ; i++) yref[i] = ref[i];
   return 0;
}

const bench_problem bench_problem_ringmod = {
   .name = "ringmod",
   .description = "ring modulator, oscillatory ODE, 15 equations (Test Set RINGMOD)",
   .neq = NEQ,
   .index = 0,
   .t0 = 0.0,
   .tend = 1.0e-3,
   .initial = ringmod_initial,
   .res = ringmod_res,
   .jac = ringmod_jac,
   .ml = -1,
   .mu = -1,
   .reference = ringmod_reference,
};
