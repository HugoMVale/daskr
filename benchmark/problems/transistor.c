/* Transistor amplifier, index-1 DAE of dimension 8, M y' = f(t, y).
 *
 * Source: Test Set for IVP Solvers (INdAM-Bari), problem TRANSAMP,
 *   https://archimede.uniba.it/~testset/problems/transamp.php
 *   https://archimede.uniba.it/~testset/src/problems/transamp.f  (equations, reference)
 * The residual is G = M y' - f(t, y), t in [0, 0.2].
 *
 * M is constant, banded (ml = mu = 1) and singular. Written out, with C1..C5 = 1,..,5 uF:
 *    block {1,2}: [-C1 C1; C1 -C1]   block {3}: -C2   block {4,5}: [-C3 C3; C3 -C3]
 *    block {6}:   -C4                block {7,8}: [-C5 C5; C5 -C5]
 * Rows 1+2, 4+5 and 7+8 of M y' sum to zero, so f1+f2 = 0, f4+f5 = 0, f7+f8 = 0 are
 * algebraic constraints. Because the constraints involve combinations of components, a
 * component is not "algebraic" or "differential" by itself: `algebraic` is NULL.
 *
 * The Jacobian df/dy has ml = 2, mu = 1 and M has ml = mu = 1: the iteration matrix
 * -df/dy + cj M is banded with ml = 2, mu = 1 (canonical band storage, ld = 4).
 *
 * Consistent initial values: the Test Set gives y0 and y3', y6' exactly, and the other
 * derivatives as 8-digit numbers "determined numerically". Here ydot0 is computed to
 * machine precision: rows 1, 3, 4, 6, 7 of M y' = f are kept, and rows 2, 5, 8 are
 * replaced by the time derivative of the algebraic constraints, d/dt (f1+f2) = 0 etc.
 *
 * Reference at t = 0.2: Test Set solut(), PSIDE on a Cray C90 in double precision
 * (rtol = atol = 1e-14).
 * Test Set tolerances: the Test Set driver chooses rtol = atol on a grid of values; the
 * problem file itself prescribes none.
 */
#include "bench_problem.h"

#include <math.h>
#include <stddef.h>

static const double UB = 6.0, UF = 0.026, ALPHA = 0.99, BETA = 1.0e-6;
static const double R0 = 1000.0, RK = 9000.0;   /* R1..R9 all equal RK */
static const double C1 = 1.0e-6, C2 = 2.0e-6, C3 = 3.0e-6, C4 = 4.0e-6, C5 = 5.0e-6;
static const double PI = 3.1415926535897931086244;

/* Exponent beyond which the Test Set declares overflow (e^300 ~ 2e130). */
static int overflow(const double *y)
{
   return (y[1] - y[2]) / UF > 300.0 || (y[4] - y[5]) / UF > 300.0;
}

static int tr_f(double t, const double *y, double *f)
{
   double uet, fac1, fac2;
   if (overflow(y)) return 1;
   uet = 0.1 * sin(200.0 * PI * t);
   fac1 = BETA * (exp((y[1] - y[2]) / UF) - 1.0);
   fac2 = BETA * (exp((y[4] - y[5]) / UF) - 1.0);
   f[0] = (y[0] - uet) / R0;
   f[1] = y[1] / RK + (y[1] - UB) / RK + (1.0 - ALPHA) * fac1;
   f[2] = y[2] / RK - fac1;
   f[3] = (y[3] - UB) / RK + ALPHA * fac1;
   f[4] = y[4] / RK + (y[4] - UB) / RK + (1.0 - ALPHA) * fac2;
   f[5] = y[5] / RK - fac2;
   f[6] = (y[6] - UB) / RK + ALPHA * fac2;
   f[7] = y[7] / RK;
   return 0;
}

/* Dense df/dy, fy[i + 8*j] (all zero on entry). */
static void tr_fy(const double *y, double *fy)
{
   const double p1 = BETA * exp((y[1] - y[2]) / UF) / UF;
   const double p2 = BETA * exp((y[4] - y[5]) / UF) / UF;
#define F(i, j) fy[(i) + 8 * (j)]
   F(0, 0) = 1.0 / R0;
   F(1, 1) = 2.0 / RK + (1.0 - ALPHA) * p1;
   F(1, 2) = -(1.0 - ALPHA) * p1;
   F(2, 1) = -p1;
   F(2, 2) = 1.0 / RK + p1;
   F(3, 1) = ALPHA * p1;
   F(3, 2) = -ALPHA * p1;
   F(3, 3) = 1.0 / RK;
   F(4, 4) = 2.0 / RK + (1.0 - ALPHA) * p2;
   F(4, 5) = -(1.0 - ALPHA) * p2;
   F(5, 4) = -p2;
   F(5, 5) = 1.0 / RK + p2;
   F(6, 4) = ALPHA * p2;
   F(6, 5) = -ALPHA * p2;
   F(6, 6) = 1.0 / RK;
   F(7, 7) = 1.0 / RK;
#undef F
}

/* Nonzero entries of M: (row, col, value), 0-based. */
static const int mrow[16] = {0, 0, 1, 1, 2, 3, 3, 4, 4, 5, 6, 6, 7, 7, 0, 0};
static const int mcol[16] = {0, 1, 0, 1, 2, 3, 4, 3, 4, 5, 6, 7, 6, 7, 0, 0};

static double mval(int k)
{
   switch (k) {
      case 0: return -C1;  case 1: return C1;  case 2: return C1;  case 3: return -C1;
      case 4: return -C2;
      case 5: return -C3;  case 6: return C3;  case 7: return C3;  case 8: return -C3;
      case 9: return -C4;
      case 10: return -C5; case 11: return C5; case 12: return C5; case 13: return -C5;
      default: return 0.0;
   }
}
#define NM 14

static int tr_res(void *ctx, double t, const double *y, const double *ydot, double *r)
{
   double f[8];
   int k, ierr = tr_f(t, y, f);
   (void)ctx;
   if (ierr != 0) return ierr;
   for (k = 0; k < 8; k++) r[k] = -f[k];
   for (k = 0; k < NM; k++) r[mrow[k]] += mval(k) * ydot[mcol[k]];
   return 0;
}

/* J = -df/dy + cj M in band storage: ml = 2, mu = 1, ld = 4, J(i,j) = J[(i-j+1)+4j]. */
static int tr_jac(void *ctx, double t, const double *y, const double *ydot, double cj,
                  double *J)
{
   double fy[64];
   int i, j, k;
   (void)ctx; (void)t; (void)ydot;
   if (overflow(y)) return 1;
   for (k = 0; k < 64; k++) fy[k] = 0.0;
   tr_fy(y, fy);
   for (j = 0; j < 8; j++) {
      for (i = j - 1; i <= j + 2; i++) {
         if (i >= 0 && i < 8) J[(i - j + 1) + 4 * j] = -fy[i + 8 * j];
      }
   }
   for (k = 0; k < NM; k++) J[(mrow[k] - mcol[k] + 1) + 4 * mcol[k]] += cj * mval(k);
   return 0;
}

/* Solves A x = b (n = 8), Gaussian elimination with partial pivoting; overwrites A. */
static void solve8(double A[8][8], double *b)
{
   int i, j, k, p;
   for (k = 0; k < 8; k++) {
      double tmp;
      p = k;
      for (i = k + 1; i < 8; i++) if (fabs(A[i][k]) > fabs(A[p][k])) p = i;
      for (j = 0; j < 8; j++) { tmp = A[k][j]; A[k][j] = A[p][j]; A[p][j] = tmp; }
      tmp = b[k]; b[k] = b[p]; b[p] = tmp;
      for (i = k + 1; i < 8; i++) {
         const double m = A[i][k] / A[k][k];
         for (j = k; j < 8; j++) A[i][j] -= m * A[k][j];
         b[i] -= m * b[k];
      }
   }
   for (k = 7; k >= 0; k--) {
      for (j = k + 1; j < 8; j++) b[k] -= A[k][j] * b[j];
      b[k] /= A[k][k];
   }
}

static void tr_initial(void *ctx, double *y0, double *ydot0)
{
   double fy[64], A[8][8], b[8];
   int i, j, k;
   (void)ctx;
   y0[0] = 0.0;
   y0[1] = UB / (RK / RK + 1.0);
   y0[2] = y0[1];
   y0[3] = UB;
   y0[4] = UB / (RK / RK + 1.0);
   y0[5] = y0[4];
   y0[6] = y0[3];
   y0[7] = 0.0;

   /* rows 0, 2, 3, 5, 6: the equations M y' = f (f evaluated at t = 0) */
   {
      double f[8];
      (void)tr_f(0.0, y0, f);
      for (i = 0; i < 8; i++) { for (j = 0; j < 8; j++) A[i][j] = 0.0; b[i] = f[i]; }
      for (k = 0; k < NM; k++) A[mrow[k]][mcol[k]] += mval(k);
   }
   /* rows 1, 4, 7: d/dt (f1+f2) = 0 etc., i.e. (fy_a + fy_b) y' + ft_a + ft_b = 0.
      Only f1 depends on t: df1/dt = -uet'/R0, uet'(0) = 0.1 * 200 pi. */
   for (i = 0; i < 64; i++) fy[i] = 0.0;
   tr_fy(y0, fy);
   {
      static const int ra[3] = {1, 4, 7};   /* rows to replace */
      static const int rb[3] = {0, 3, 6};   /* partner constraint rows (f_b + f_a) */
      for (k = 0; k < 3; k++) {
         for (j = 0; j < 8; j++) A[ra[k]][j] = fy[ra[k] + 8 * j] + fy[rb[k] + 8 * j];
         b[ra[k]] = 0.0;
      }
      b[1] = 0.1 * 200.0 * PI / R0;   /* -(ft_1 + ft_2) = +uet'/R0 */
   }
   solve8(A, b);
   for (i = 0; i < 8; i++) ydot0[i] = b[i];
}

static int tr_reference(void *ctx, double *yref)
{
   (void)ctx;
   yref[0] = -0.5562145012262709e-2;
   yref[1] = 0.3006522471903042e+1;
   yref[2] = 0.2849958788608128e+1;
   yref[3] = 0.2926422536206241e+1;
   yref[4] = 0.2704617865010554e+1;
   yref[5] = 0.2761837778393145e+1;
   yref[6] = 0.4770927631616772e+1;
   yref[7] = 0.1236995868091548e+1;
   return 0;
}

const bench_problem bench_problem_transistor = {
   "transistor",
   "Transistor amplifier, index-1 DAE, singular banded mass matrix (Test Set TRANSAMP)",
   8, NULL, NULL, NULL, 0,
   1,
   0.0, 0.2,
   tr_initial,
   NULL, 0,
   NULL,
   tr_res, tr_jac, 2, 1,
   NULL, NULL,
   0, NULL,
   NULL,
   tr_reference,
   0, NULL,
   NULL, /* bandwidth: fixed (ml, mu above) */
   NULL  /* reference_at */
};
