/* Slider crank mechanism with an elastic connecting rod, index-2 DAE of dimension 24.
 *
 * Source: Test Set for IVP Solvers (INdAM-Bari), problem CRANK,
 *   https://archimede.uniba.it/~testset/report/crank.pdf
 *   https://archimede.uniba.it/~testset/src/problems/crank.f  (equations, reference)
 *   B. Simeon, Math. Modelling of Systems 2 (1996) 1-18.
 * Unknowns: x = (phi1, phi2, x3, q1..q4) (crank angle, rod angle, position of the slider,
 * deformation of the rod), velocities v, accelerations w, multipliers lambda. The Test
 * Set form is M y' = f(y) with M = diag(1 (14 times), 0 (10 times)) (crank_rhs.inc):
 *    x' = v,   v' = w,   0 = -(M(x) w - force(x, v) + G(x)^T lambda),   0 = -G(x) v + ...
 * Here G = M y' - f(y). t in [0, 0.1]. Test Set default options: linear stiffness, no
 * damping; the gravity terms are omitted, since the Test Set has g = 0.
 * Jacobian: complex-step method (complex_step.h).
 *
 * Variable indices of the Test Set: x, v index 1; w, lambda index 2, which are flagged
 * algebraic and left out of the error test (exclude_algebraic = 1). The components differ
 * by 10 orders of magnitude; the deformations are about 1e-5..1e-4. atol is scaled
 * per component (atol_scale): 1 for the angles, positions and deformations, and the size
 * of the values for v, w and lambda, as in the problem andrews.
 * For rtol = atol <= 3e-9 the three codes fail at t = 0: the rounding noise of the
 * index-2 components, about 1/h, prevents the convergence of the Newton iteration (see
 * andrews.c). A larger atol for these components only shifts the limit.
 * Initial values and reference at t = 0.1: Test Set init() and solut() (MEBDFI,
 * rtol = atol = 1e-14).
 */
#include "bench_problem.h"

#include <stddef.h>

#include "complex_step.h"

#define NQ 4                 /* deformation variables */
#define NX (3 + NQ)
#define NEQ (3 * NX + 3)

static const double M2 = 0.151104, M3 = 0.075552, L1 = 0.15, L2 = 0.30, J1 = 0.002727,
                    J2 = 0.0045339259, EE = 0.20e12, BB = 0.0080, HH = 0.0080,
                    RHO = 7870.0, OMEGA = 150.0;
static const double PI = 3.1415927;   /* as in the Test Set */

#define NAME(x) x
#define SCALAR double
#include "crank_rhs.inc"
#undef NAME
#undef SCALAR
#define NAME(x) x##_c
#define SCALAR double complex
#include "crank_rhs.inc"
#undef NAME
#undef SCALAR

static int crank_res(void *ctx, double t, const double *y, const double *ydot, double *r)
{
   double f[NEQ];
   (void)ctx; (void)t;
   crank_f(y, f);
   for (int i = 0; i < NEQ; i++) r[i] = (i < 2 * NX ? ydot[i] : 0.0) - f[i];
   return 0;
}

/* J = -df/dy + cj M, dense column-major. */
static int crank_jac(void *ctx, double t, const double *y, const double *ydot, double cj,
                     double *J)
{
   double complex z[NEQ], f[NEQ];
   (void)ctx; (void)t; (void)ydot;
   for (int j = 0; j < NEQ; j++) {
      cs_perturb(NEQ, y, j, z);
      crank_f_c(z, f);
      cs_column(NEQ, f, -1.0, J + j * NEQ);
      if (j < 2 * NX) J[j + j * NEQ] += cj;
   }
   return 0;
}

static void crank_initial(void *ctx, double *y0, double *ydot0)
{
   static const double init[NEQ] = {
      0.0, 0.0, 0.450016933, 0.0, 0.0, 0.103339863e-4, 0.169327969e-4,
      150.0, -74.99576703969453, -0.268938671997904e-5, 0.4448961125815990,
      0.4634339319238670e-2, -0.1785910760000550e-5, -0.2689386719979040e-5,
      0.0, -1.344541576709835e-3, -5062.194924490193, -6.829725665986310e-5,
      1.813207639590617e-20, -4.268463266810281, 0.2098339029337557,
      -6.552727150584648e-8, 382.4589509350831, -4.635908708561371e-9};
   (void)ctx;
   for (int i = 0; i < NEQ; i++) y0[i] = init[i];
   for (int i = 0; i < NEQ; i++) ydot0[i] = i < 2 * NX ? y0[NX + i] : 0.0;
}

static void crank_algebraic(void *ctx, int *alg)
{
   (void)ctx;
   for (int i = 0; i < NEQ; i++) alg[i] = i >= 2 * NX;
}

static void crank_atol_scale(void *ctx, double *s)
{
   (void)ctx;
   for (int i = 0; i < NEQ; i++)
      s[i] = i < NX ? 1.0 : (i < 2 * NX ? 1.0e2 : (i < 3 * NX ? 1.0e4 : 1.0e3));
}

static int crank_reference(void *ctx, double *yref)
{
   static const double ref[NEQ] = {
      0.1500000000000104e+02, -0.3311734988256260e+00, 0.1697373328427860e+00,
      0.1893192899613509e-03, 0.2375751249879174e-04, -0.5323896770569702e-05,
      -0.8363313279112129e-05, 0.1500000000000000e+03, 0.6025346755138369e+02,
      -0.8753116326670527e+01, -0.3005541400289738e-01, -0.5500431812571696e-02,
      0.4974111734266989e-03, 0.1105560003626645e-02, 0.0,
      0.6488737541276957e+04, 0.2167938629509884e+04, 0.3391137060286523e+02,
      0.1715134772216488e+00, -0.1422449408912512e+01, 0.1003946428124810e+01,
      -0.6232935833287916e+02, -0.1637920993367306e+03, 0.2529857947066878e+02};
   (void)ctx;
   for (int i = 0; i < NEQ; i++) yref[i] = ref[i];
   return 0;
}

const bench_problem bench_problem_crank = {
   .name = "crank",
   .description = "slider crank, elastic rod, index-2 DAE, 24 equations (Test Set CRANK)",
   .neq = NEQ,
   .index = 2,
   .t0 = 0.0,
   .tend = 0.1,
   .initial = crank_initial,
   .algebraic = crank_algebraic,
   .exclude_algebraic = 1,
   .atol_scale = crank_atol_scale,
   .res = crank_res,
   .jac = crank_jac,
   .ml = -1,
   .mu = -1,
   .reference = crank_reference,
};
