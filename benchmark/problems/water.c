/* Water tube system: turbulent and laminar flow through 18 tubes with 13 nodes, index-2
 * DAE of dimension 49.
 *
 * Source: Test Set for IVP Solvers (INdAM-Bari), problem WATER,
 *   https://archimede.uniba.it/~testset/report/water.pdf
 *   https://archimede.uniba.it/~testset/src/problems/water.f  (equations, reference)
 * Unknowns: mass flows phi (18), resistance coefficients lambda (18) of the tubes, and
 * the pressures p (13) of the nodes, the first two in the nodes 5 and 8, which have a
 * storage capacity. The Test Set form is M y' = f(t, y) with M = diag(v (18), 0 (18),
 * c, c, 0 (11)):
 *    v phi_ij'  = p_i - p_j - friction(phi_ij, lambda_ij)
 *        0      = 1/sqrt(lambda) - 1.74 + 2 log10(2 k/d + 18.7/(R sqrt(lambda)))
 *    c p_n'     = net flow into node n    (c = 0 except for the nodes 5 and 8)
 * R is the Reynolds number, replaced by Rcrit in laminar flow. Here G = M y' - f.
 * t in [0, 17 * 3600] s.
 *
 * Variable indices of the Test Set: 1 for phi, lambda and the pressures of the nodes 5
 * and 8; 2 for the other 11 pressures, which are flagged algebraic and left out of the
 * error test (exclude_algebraic = 1). The Test Set scales atol by 1e6 for the pressures
 * (about 1e5), as here (atol_scale).
 * Reference at tend: Test Set solut().
 */
#include "bench_problem.h"

#include <math.h>
#include <stddef.h>

#define NT 18                /* tubes */
#define NN 13                /* nodes */
#define NEQ (2 * NT + NN)

static const double NU = 1.31e-6, GRAV = 9.8, RHO = 1.0e3, RCRIT = 2.3e3, LEN = 1.0e3,
                    KR = 2.0e-4, D = 1.0, B = 2.0e2;
static const double PI = 3.141592653589793238462643383;

/* Tubes: flow from node `from` to node `to` (numbers of the Test Set). */
static const struct { int from, to; } tube[NT] = {
   {1, 2}, {2, 3}, {2, 6}, {3, 4}, {3, 5}, {4, 5}, {5, 10}, {6, 5}, {7, 4},
   {7, 8}, {8, 5}, {8, 10}, {9, 8}, {11, 9}, {11, 12}, {12, 7}, {12, 8}, {13, 11}};

/* Component of y (and equation) of the pressure of node n = 1..13. */
static const int pos[NN + 1] = {-1, 38, 39, 40, 41, 36, 42, 43, 37, 44, 45, 46, 47, 48};

static int water_res(void *ctx, double t, const double *y, const double *ydot, double *r)
{
   const double area = 0.25 * PI * D * D, v = RHO * LEN / area, c = B / (RHO * GRAV);
   const double h = t / 3600.0, h2 = h * h, s = 1.0 - cos(exp(-h) - 1.0);
   (void)ctx;
   for (int i = 2 * NT; i < NEQ; i++) r[i] = 0.0;
   for (int k = 0; k < NT; k++) {
      const double phi = y[k], lam = y[NT + k];
      const int from = pos[tube[k].from], to = pos[tube[k].to];
      double re, drop, sq;
      if (lam <= 0.0) return 1;
      sq = sqrt(lam);
      re = fabs(phi) * D / (NU * area);
      if (re > RCRIT) {
         drop = lam * RHO * LEN * phi * phi / (area * area * D);
      } else {
         re = RCRIT;
         drop = 32.0 * NU * RHO * LEN * phi / (area * D * D);
      }
      r[k] = v * ydot[k] - (y[from] - y[to] - drop);
      r[NT + k] = -(1.0 / sq - 1.74 + 2.0 * log10(2.0 * KR / D + 18.7 / (re * sq)));
      r[from] += phi;
      r[to] -= phi;
   }
   r[pos[5]] += c * ydot[pos[5]];
   r[pos[8]] += c * ydot[pos[8]];
   r[pos[1]] -= s / 200.0;                                           /* inflow */
   r[pos[13]] -= s / 80.0;                                           /* inflow */
   r[pos[10]] += h2 * (3.0 * h2 - 92.0 * h + 720.0) / 1.0e6;         /* outflow */
   return 0;
}

/* J = dG/dy + cj M, dense column-major. */
static int water_jac(void *ctx, double t, const double *y, const double *ydot, double cj,
                     double *J)
{
   const double area = 0.25 * PI * D * D, v = RHO * LEN / area, c = B / (RHO * GRAV);
   (void)ctx; (void)t; (void)ydot;
#define G(i, j) J[(i) + (j) * NEQ]
   for (int k = 0; k < NT; k++) {
      const double phi = y[k], lam = y[NT + k];
      const int l = NT + k, from = pos[tube[k].from], to = pos[tube[k].to];
      double re, sq, arg, dlog;
      if (lam <= 0.0) return 1;
      sq = sqrt(lam);
      re = fabs(phi) * D / (NU * area);
      G(k, k) = v * cj;
      if (re > RCRIT) {
         const double w = RHO * LEN / (area * area * D);
         G(k, k) += 2.0 * lam * w * phi;
         G(k, l) = w * phi * phi;
         arg = 2.0 * KR / D + 18.7 / (re * sq);
         dlog = 2.0 / (log(10.0) * arg);
         G(l, k) = dlog * 18.7 / (re * sq * phi);   /* d(1/re)/dphi = -1/(re phi) */
      } else {
         G(k, k) += 32.0 * NU * RHO * LEN / (area * D * D);
         re = RCRIT;
         arg = 2.0 * KR / D + 18.7 / (re * sq);
         dlog = 2.0 / (log(10.0) * arg);
      }
      G(l, l) = 0.5 / (lam * sq) * (1.0 + dlog * 18.7 / re);
      G(k, from) = -1.0;
      G(k, to) = 1.0;
      G(from, k) = 1.0;
      G(to, k) = -1.0;
   }
   G(pos[5], pos[5]) = c * cj;
   G(pos[8], pos[8]) = c * cj;
#undef G
   return 0;
}

static void water_initial(void *ctx, double *y0, double *ydot0)
{
   (void)ctx;
   for (int i = 0; i < NEQ; i++) {
      y0[i] = i < NT ? 0.0 : (i < 2 * NT ? 0.47519404529185289807e-1 : 109800.0);
      ydot0[i] = 0.0;
   }
}

static void water_algebraic(void *ctx, int *alg)
{
   (void)ctx;
   for (int i = 0; i < NEQ; i++) alg[i] = i >= 2 * NT + 2;   /* index-2 pressures */
}

static void water_atol_scale(void *ctx, double *s)
{
   (void)ctx;
   for (int i = 0; i < NEQ; i++) s[i] = i < 2 * NT ? 1.0 : 1.0e6;
}

static int water_reference(void *ctx, double *yref)
{
   static const double ref[NEQ] = {
      0.2298488296477430e-02, 0.1188984650746585e-02, 0.1109503645730845e-02,
      0.1589620100314825e-03, 0.1030022640715102e-02, 0.8710606306836165e-03,
      0.3243571480903489e-02, 0.1109503645730845e-02, 0.7120986206521341e-03,
      0.6414613963833099e-03, 0.9416978549524347e-03, 0.3403428519096511e-02,
      0.2397639310739395e-02, 0.2397639310739395e-02, 0.3348581430454180e-02,
      0.1353560017035444e-02, 0.1995021413418736e-02, 0.5746220741193575e-02,
      0.4751940452918529e-01, 0.4751940452918529e-01, 0.4751940452918529e-01,
      0.4751940452918529e-01, 0.4751940452918529e-01, 0.4751940452918529e-01,
      0.4311196778792902e-01, 0.4751940452918529e-01, 0.4751940452918529e-01,
      0.4751940452918529e-01, 0.4751940452918529e-01, 0.4249217433601160e-01,
      0.4732336439609648e-01, 0.4732336439609648e-01, 0.4270002118868241e-01,
      0.4751940452918529e-01, 0.4751940452918529e-01, 0.3651427026675656e-01,
      0.1111268591478108e+06, 0.1111270045592387e+06, 0.1111271078730254e+06,
      0.1111269851929858e+06, 0.1111269255355337e+06, 0.1111269322658045e+06,
      0.1111269221703983e+06, 0.1111270121140691e+06, 0.1111274419515807e+06,
      0.1111255158881087e+06, 0.1111278793439227e+06, 0.1111270995171642e+06,
      0.1111298338971779e+06};
   (void)ctx;
   for (int i = 0; i < NEQ; i++) yref[i] = ref[i];
   return 0;
}

const bench_problem bench_problem_water = {
   .name = "water",
   .description = "water tube system, index-2 DAE, 49 equations (Test Set WATER)",
   .neq = NEQ,
   .index = 2,
   .t0 = 0.0,
   .tend = 17.0 * 3600.0,
   .initial = water_initial,
   .algebraic = water_algebraic,
   .exclude_algebraic = 1,
   .atol_scale = water_atol_scale,
   .res = water_res,
   .jac = water_jac,
   .ml = -1,
   .mu = -1,
   .reference = water_reference,
};
