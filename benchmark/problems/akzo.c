/* Chemical Akzo Nobel problem, index-1 DAE of dimension 6.
 *
 * Source: Test Set for IVP Solvers (INdAM-Bari), problem CHEMAKZO,
 *   https://archimede.uniba.it/~testset/problems/chemakzo.php
 *   https://archimede.uniba.it/~testset/src/problems/chemakzo.f  (equations, reference)
 * The Test Set form is M y' = f(y) with M = diag(1,1,1,1,1,0): five ODEs and the
 * algebraic relation 0 = Ks y1 y4 - y6. Here G = M y' - f(y). t in [0, 180].
 * Reference at t = 180: Test Set solut(), computed with PSIDE in Cray double precision
 * (rtol = atol = 1e-19).
 * Test Set tolerances: the Test Set driver chooses rtol = atol on a grid of values; the
 * problem file itself prescribes none.
 */
#include "bench_problem.h"

#include <math.h>
#include <stddef.h>

static const double K1 = 18.7, K2 = 0.58, K3 = 0.09, K4 = 0.42, KBIG = 34.4, KLA = 3.3,
                    KS = 115.83, PO2 = 0.9, HEN = 737.0;

/* f(y); returns 1 (recoverable) if y2 < 0, since sqrt(y2) is needed. */
static int akzo_f(const double *y, double *f)
{
   double r1, r2, r3, r4, r5, fin;
   if (y[1] < 0.0) return 1;
   r1 = K1 * y[0] * y[0] * y[0] * y[0] * sqrt(y[1]);
   r2 = K2 * y[2] * y[3];
   r3 = K2 / KBIG * y[0] * y[4];
   r4 = K3 * y[0] * y[3] * y[3];
   r5 = K4 * y[5] * y[5] * sqrt(y[1]);
   fin = KLA * (PO2 / HEN - y[1]);
   f[0] = -2.0 * r1 + r2 - r3 - r4;
   f[1] = -0.5 * r1 - r4 - 0.5 * r5 + fin;
   f[2] = r1 - r2 + r3;
   f[3] = -r2 + r3 - 2.0 * r4;
   f[4] = r2 - r3 + r5;
   f[5] = KS * y[0] * y[3] - y[5];
   return 0;
}

static int akzo_res(void *ctx, double t, const double *y, const double *ydot, double *r)
{
   double f[6];
   int i, ierr = akzo_f(y, f);
   (void)ctx; (void)t;
   if (ierr != 0) return ierr;
   for (i = 0; i < 5; i++) r[i] = ydot[i] - f[i];
   r[5] = -f[5];   /* M has a zero last row */
   return 0;
}

/* J = -df/dy + cj M, dense column-major. */
static int akzo_jac(void *ctx, double t, const double *y, const double *ydot, double cj,
                    double *J)
{
   const int n = 6;
   double r11, r12, r23, r24, r31, r35, r41, r44, r52, r56, fin2, s;
   (void)ctx; (void)t; (void)ydot;
   if (y[1] < 0.0) return 1;
   s = sqrt(y[1]);
   /* derivatives of the rates r1..r5 (as in the Test Set jeval) */
   r11 = 4.0 * K1 * y[0] * y[0] * y[0] * s;
   r12 = 0.5 * K1 * y[0] * y[0] * y[0] * y[0] / s;
   r23 = K2 * y[3];
   r24 = K2 * y[2];
   r31 = (K2 / KBIG) * y[4];
   r35 = (K2 / KBIG) * y[0];
   r41 = K3 * y[3] * y[3];
   r44 = 2.0 * K3 * y[0] * y[3];
   r52 = 0.5 * K4 * y[5] * y[5] / s;
   r56 = 2.0 * K4 * y[5] * s;
   fin2 = -KLA;
   /* J(i,j) = J[i + j*n] = -dfdy(i,j) (+ cj on the diagonal of rows 0..4) */
#define F(i, j) J[(i) + (j) * n]
   F(0, 0) = 2.0 * r11 + r31 + r41 + cj;
   F(0, 1) = 2.0 * r12;
   F(0, 2) = -r23;
   F(0, 3) = -(r24 - r44);
   F(0, 4) = r35;
   F(1, 0) = 0.5 * r11 + r41;
   F(1, 1) = 0.5 * r12 + 0.5 * r52 - fin2 + cj;
   F(1, 3) = r44;
   F(1, 5) = 0.5 * r56;
   F(2, 0) = -(r11 + r31);
   F(2, 1) = -r12;
   F(2, 2) = r23 + cj;
   F(2, 3) = r24;
   F(2, 4) = -r35;
   F(3, 0) = -(r31 - 2.0 * r41);
   F(3, 2) = r23;
   F(3, 3) = r24 + 2.0 * r44 + cj;
   F(3, 4) = -r35;
   F(4, 0) = r31;
   F(4, 1) = -r52;
   F(4, 2) = -r23;
   F(4, 3) = -r24;
   F(4, 4) = r35 + cj;
   F(4, 5) = -r56;
   F(5, 0) = -KS * y[3];
   F(5, 3) = -KS * y[0];
   F(5, 5) = 1.0;
#undef F
   return 0;
}

static void akzo_initial(void *ctx, double *y0, double *ydot0)
{
   double f[6];
   int i;
   (void)ctx;
   y0[0] = 0.444; y0[1] = 0.00123; y0[2] = 0.0; y0[3] = 0.007; y0[4] = 0.0;
   y0[5] = KS * y0[0] * y0[3];
   (void)akzo_f(y0, f);
   for (i = 0; i < 5; i++) ydot0[i] = f[i];
   ydot0[5] = 0.0;   /* irrelevant (zero column of M); f6 = 0 at these values */
}

static void akzo_algebraic(void *ctx, int *alg)
{
   int i;
   (void)ctx;
   for (i = 0; i < 5; i++) alg[i] = 0;
   alg[5] = 1;
}

static int akzo_reference(void *ctx, double *yref)
{
   (void)ctx;
   yref[0] = 0.1150794920661702e+0;
   yref[1] = 0.1203831471567715e-2;
   yref[2] = 0.1611562887407974e+0;
   yref[3] = 0.3656156421249283e-3;
   yref[4] = 0.1708010885264404e-1;
   yref[5] = 0.4873531310307455e-2;
   return 0;
}

const bench_problem bench_problem_akzo = {
   "akzo",
   "Chemical Akzo Nobel, index-1 DAE, 6 equations (Test Set CHEMAKZO)",
   6, NULL, NULL, NULL, 0,
   1,
   0.0, 180.0,
   akzo_initial,
   akzo_algebraic, 0,
   NULL,
   akzo_res, akzo_jac, -1, -1,
   NULL, NULL,
   0, NULL,
   NULL,
   akzo_reference,
   0, NULL,
   NULL, /* bandwidth: fixed (ml, mu above) */
   NULL  /* reference_at */
};
