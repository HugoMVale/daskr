/* Charge pump: a MOS transistor with two capacitors, index-2 DAE of dimension 9.
 *
 * Source: Test Set for IVP Solvers (INdAM-Bari), problem PUMP,
 *   https://archimede.uniba.it/~testset/report/pump.pdf
 *   https://archimede.uniba.it/~testset/src/problems/pump.f  (equations, reference)
 * Unknowns: charges y1..y5 = (QG, QCS, QS, QCD, QD), voltages y6..y8 = (U1, U2, U3) and
 * the current y9 = I. The Test Set form is M y' = f(t, y):
 *    y1' = -y9,   y2' + y3' = 0,   y4' + y5' = 0,   0 = -y6 + Vin(t),
 *    0 = y1 - QG(v),  0 = y2 - CS y7,  0 = y3 - QS(v),  0 = y4 - CD y8,  0 = y5 - QD(v),
 * with v = (y6, y6 - y7, y6 - y8). Here G = M y' - f. t in [0, 1.2e-6] s.
 *
 * Vin is a train of ten trapezoidal pulses of 20 V; its derivative jumps at t = 50, 60,
 * 110 and 120 ns (modulo 120 ns). The Test Set driver restarts the integration at these
 * 39 points; this benchmark integrates across them.
 *
 * Variable indices of the Test Set: 1 for y1..y8, 2 for y9, which is flagged algebraic
 * and left out of the error test (exclude_algebraic = 1).
 *
 * Tolerances (atol_scale), as in the Test Set: 1e-6 for the charges; for y9, 1e9, which
 * gives atol = 1000 for rtol = atol = 1e-6 (the Test Set uses rtol = atol = 1000 for y9
 * with DASSL). Excluding y9 from the error test does not exclude it from the Newton
 * convergence test: with scale 1 all codes fail for rtol = atol <= 1e-6 at t = 50.1 ns,
 * where the transistor switches on.
 * mescd therefore measures y1..y8 only, whose reference values are 0 or tiny: it is about
 * 10 at any tolerance and does not show the accuracy of a run. y9 = -y1' stays 3 percent
 * off the reference (max_abs_err 4e-6), because the charges at the end of the interval,
 * about 1e-13, are far below their atol; with 1e-12 instead of 1e-6 it converges.
 * Reference at tend: Test Set solut(), GAMD in quadruple precision (rtol = atol = 1e-18).
 * y9 is the limit from the left (during the last ramp).
 */
#include "bench_problem.h"

#include <math.h>
#include <stddef.h>

#define NEQ 9

static const double VT0 = 0.20, GAMMA = 0.035, PHI = 1.01, COX = 4.0e-12, CD = 0.4e-12,
                    CS = 1.6e-12, VHIGH = 20.0;

/* Input voltage. Beyond tend = 10 periods the last ramp is continued, so that a step
   across tend does not see the kink there. */
static double vin(double t)
{
   const double ns = t * 1.0e9;
   const double tau = ns >= 1190.0 ? ns - 1080.0 : fmod(ns, 120.0);
   if (tau < 50.0) return 0.0;
   if (tau < 60.0) return 0.1 * (tau - 50.0) * VHIGH;
   if (tau < 110.0) return VHIGH;
   return 0.1 * (120.0 - tau) * VHIGH;
}

/* Gate charge qg and source (= drain) charge qs at v = (Ugb, Ugs, Ugd), and their
   gradients with respect to v if dg, ds are not NULL. Returns 1 (recoverable) if the
   square root of the bulk term is not defined. */
static int charges(const double v[3], double *qg, double *qs, double dg[3], double ds[3])
{
   const double vfb = VT0 - GAMMA * sqrt(PHI) - PHI;
   const int is = v[1] > v[2] ? 1 : 2, id = 3 - is;   /* larger and smaller of Ugs, Ugd */
   const double ugb = v[0], ugs = v[is], ugd = v[id];
   double root, vte, a, b, sum, w, wa, wb, ra, rs;

   *qs = 0.0;
   if (dg) for (int i = 0; i < 3; i++) dg[i] = ds[i] = 0.0;
   if (ugb <= vfb) {                                   /* accumulation */
      *qg = COX * (ugb - vfb);
      if (dg) dg[0] = COX;
      return 0;
   }
   if (PHI - (ugs - ugb) < 0.0) return 1;
   root = sqrt(PHI - (ugs - ugb));
   vte = VT0 + GAMMA * (root - sqrt(PHI));
   if (ugs <= vte) {                                   /* depletion */
      const double sq = sqrt(0.25 * GAMMA * GAMMA + ugb - vfb);
      *qg = COX * GAMMA * (sq - 0.5 * GAMMA);
      if (dg) dg[0] = 0.5 * COX * GAMMA / sq;
      return 0;
   }
   a = ugs - vte;                                      /* inversion */
   b = ugd > vte ? ugd - vte : 0.0;
   sum = a + b;
   w = sum - a * b / sum;
   *qg = COX * (2.0 / 3.0 * w + GAMMA * root);
   *qs = -COX / 3.0 * w;
   if (dg) {
      if (root == 0.0) return 1;
      ra = 0.5 / root;      /* d root/d ugb = -d root/d ugs */
      rs = -ra;
      wa = 1.0 - b * b / (sum * sum);
      wb = ugd > vte ? 1.0 - a * a / (sum * sum) : 0.0;
      /* dvte = GAMMA droot */
      {
         const double w0 = -(wa + wb) * GAMMA * ra;
         const double w1 = wa - (wa + wb) * GAMMA * rs;
         dg[0] = COX * (2.0 / 3.0 * w0 + GAMMA * ra);
         dg[is] = COX * (2.0 / 3.0 * w1 + GAMMA * rs);
         dg[id] = COX * 2.0 / 3.0 * wb;
         ds[0] = -COX / 3.0 * w0;
         ds[is] = -COX / 3.0 * w1;
         ds[id] = -COX / 3.0 * wb;
      }
   }
   return 0;
}

static int pump_res(void *ctx, double t, const double *y, const double *ydot, double *r)
{
   const double v[3] = {y[5], y[5] - y[6], y[5] - y[7]};
   double qg, qs;
   (void)ctx;
   if (charges(v, &qg, &qs, NULL, NULL) != 0) return 1;
   r[0] = ydot[0] + y[8];
   r[1] = ydot[1] + ydot[2];
   r[2] = ydot[3] + ydot[4];
   r[3] = y[5] - vin(t);
   r[4] = -(y[0] - qg);
   r[5] = -(y[1] - CS * y[6]);
   r[6] = -(y[2] - qs);
   r[7] = -(y[3] - CD * y[7]);
   r[8] = -(y[4] - qs);
   return 0;
}

/* J = -df/dy + cj M, dense column-major. */
static int pump_jac(void *ctx, double t, const double *y, const double *ydot, double cj,
                    double *J)
{
   const double v[3] = {y[5], y[5] - y[6], y[5] - y[7]};
   double qg, qs, dg[3], ds[3];
   (void)ctx; (void)t; (void)ydot;
   if (charges(v, &qg, &qs, dg, ds) != 0) return 1;
#define G(i, j) J[(i) + (j) * NEQ]
   G(0, 0) = cj;    G(0, 8) = 1.0;
   G(1, 1) = cj;    G(1, 2) = cj;
   G(2, 3) = cj;    G(2, 4) = cj;
   G(3, 5) = 1.0;
   G(4, 0) = -1.0;  G(5, 1) = -1.0;  G(6, 2) = -1.0;  G(7, 3) = -1.0;  G(8, 4) = -1.0;
   G(5, 6) = CS;
   G(7, 7) = CD;
   G(4, 5) = dg[0] + dg[1] + dg[2];  G(4, 6) = -dg[1];  G(4, 7) = -dg[2];
   G(6, 5) = ds[0] + ds[1] + ds[2];  G(6, 6) = -ds[1];  G(6, 7) = -ds[2];
   G(8, 5) = G(6, 5);                G(8, 6) = G(6, 6); G(8, 7) = G(6, 7);
#undef G
   return 0;
}

static void pump_initial(void *ctx, double *y0, double *ydot0)
{
   const double v[3] = {0.0, 0.0, 0.0};
   double qs;
   (void)ctx;
   for (int i = 0; i < NEQ; i++) y0[i] = ydot0[i] = 0.0;
   (void)charges(v, &y0[0], &qs, NULL, NULL);
}

static void pump_algebraic(void *ctx, int *alg)
{
   (void)ctx;
   for (int i = 0; i < NEQ; i++) alg[i] = i == 8;
}

static void pump_atol_scale(void *ctx, double *s)
{
   (void)ctx;
   for (int i = 0; i < NEQ; i++) s[i] = i < 5 ? 1.0e-6 : (i < 8 ? 1.0 : 1.0e9);
}

static int pump_reference(void *ctx, double *yref)
{
   (void)ctx;
   for (int i = 0; i < NEQ; i++) yref[i] = 0.0;
   yref[0] = 0.126280042987675933170893e-12;
   yref[8] = 0.152255686815577679043511e-3;
   return 0;
}

const bench_problem bench_problem_pump = {
   .name = "pump",
   .description = "charge pump, index-2 DAE, 9 equations (Test Set PUMP)",
   .neq = NEQ,
   .index = 2,
   .t0 = 0.0,
   .tend = 1200.0e-9,
   .initial = pump_initial,
   .algebraic = pump_algebraic,
   .exclude_algebraic = 1,
   .atol_scale = pump_atol_scale,
   .res = pump_res,
   .jac = pump_jac,
   .ml = -1,
   .mu = -1,
   .reference = pump_reference,
};
