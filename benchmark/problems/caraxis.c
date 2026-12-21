/* Car axis problem, index-3 formulation (10 equations), t in [0, 3].
 *
 * Source: Test Set for IVP solvers (Bari), http://www.dm.uniba.it/~testset/ ,
 *   https://archimede.uniba.it/~testset/problems/caraxis.php ,
 *   https://archimede.uniba.it/~testset/src/problems/caraxis.f   (Fortran 77, rev 1.2).
 * Formulas, initial values and the reference solution below are copied from that file.
 *
 * Unknowns: y = (xl, yl, xr, yr, xl', yl', xr', yr', lambda1, lambda2); the Test Set
 *   writes
 *   M y' = f(t, y),  M = diag(1, 1, 1, 1, Me, Me, Me, Me, 0, 0),  Me = M eps^2 / 2
 * (mass M = 10, eps = 1e-2, L = 1, L0 = 0.5, road y_b = r sin(w t), r = 0.1, w = 10,
 * x_b = sqrt(L^2 - y_b^2), g = 1). We use G = M y' - f, hence the iteration matrix is
 * J = -df/dy + cj M.
 *
 * Test Set variable indices: positions 1, velocities 2, multipliers 3. Components of
 * index >= 2 (velocities and multipliers) are flagged algebraic and left out of the error
 * test (exclude_algebraic = 1), as recommended for BDF codes on index-3 problems by
 *   Brenan,
 * Campbell & Petzold; the Test Set itself does not prescribe an error-test treatment (it
 * uses solvers, RADAU5/PSIDE/..., that test all components). Note that the velocities
 *   have
 * a nonzero mass-matrix entry, i.e. they are differential in the sense of
 *   initial-condition
 * calculation. The multipliers have lambda' = 0 in the initial ydot.
 *
 * The initial values are consistent (position and velocity constraints hold). The
 *   reference
 * solution at t = 3 was computed by the Test Set with quadruple-precision GAMD,
 * rtol = atol = h0 = 1e-24. */
#include "bench_problem.h"

#include <math.h>
#include <stddef.h>

#define NEQ 10

static const double MM = 10.0, EPS = 1e-2, LL = 1.0, L0 = 0.5, RR = 0.1, WW = 10.0,
                    GG = 1.0;

/* f(t, y). */
static void fcn(double t, const double *y, double *f)
{
   double me = MM * EPS * EPS / 2.0;
   double yb = RR * sin(WW * t);
   double xb = sqrt(LL * LL - yb * yb);
   double xl = y[0], yl = y[1], xr = y[2], yr = y[3];
   double lam1 = y[8], lam2 = y[9];
   double ll = sqrt(xl * xl + yl * yl);
   double lr = sqrt((xr - xb) * (xr - xb) + (yr - yb) * (yr - yb));

   for (int i = 0; i < 4; i++) f[i] = y[i + 4];
   f[4] = (L0 - ll) * xl / ll + lam1 * xb + 2.0 * lam2 * (xl - xr);
   f[5] = (L0 - ll) * yl / ll + lam1 * yb + 2.0 * lam2 * (yl - yr) - me * GG;
   f[6] = (L0 - lr) * (xr - xb) / lr - 2.0 * lam2 * (xl - xr);
   f[7] = (L0 - lr) * (yr - yb) / lr - 2.0 * lam2 * (yl - yr) - me * GG;
   f[8] = xb * xl + yb * yl;
   f[9] = (xl - xr) * (xl - xr) + (yl - yr) * (yl - yr) - LL * LL;
}

static void caraxis_initial(void *ctx, double *y0, double *yd0)
{
   double f[NEQ], me = MM * EPS * EPS / 2.0;
   (void)ctx;
   y0[0] = 0.0;        /* xl */
   y0[1] = L0;         /* yl */
   y0[2] = LL;         /* xr */
   y0[3] = L0;         /* yr */
   y0[4] = -L0 / LL;   /* xl' */
   y0[5] = 0.0;        /* yl' */
   y0[6] = -L0 / LL;   /* xr' (Test Set: xla = xra = -L0/L) */
   y0[7] = 0.0;        /* yr' */
   y0[8] = 0.0;        /* lambda1 */
   y0[9] = 0.0;        /* lambda2 */
   fcn(0.0, y0, f);
   for (int i = 0; i < 4; i++) {
      yd0[i] = y0[i + 4];
      yd0[i + 4] = f[i + 4] / me;
   }
   yd0[8] = yd0[9] = 0.0;
}

static void caraxis_algebraic(void *ctx, int *alg)
{
   (void)ctx;
   for (int i = 0; i < NEQ; i++) alg[i] = i >= 4; /* velocities (index 2), lambdas (3) */
}

static int caraxis_res(void *ctx, double t, const double *y, const double *yd, double *r)
{
   double f[NEQ], me = MM * EPS * EPS / 2.0;
   (void)ctx;
   fcn(t, y, f);
   for (int i = 0; i < 4; i++) {
      r[i] = yd[i] - f[i];
      r[i + 4] = me * yd[i + 4] - f[i + 4];
   }
   r[8] = -f[8];
   r[9] = -f[9];
   return 0;
}

/* J = -df/dy + cj M (dense, column-major). */
static int caraxis_jac(void *ctx, double t, const double *y, const double *yd, double cj,
                       double *J)
{
   double me = MM * EPS * EPS / 2.0;
   double yb = RR * sin(WW * t);
   double xb = sqrt(LL * LL - yb * yb);
   double xl = y[0], yl = y[1], xr = y[2], yr = y[3], lam1 = y[8], lam2 = y[9];
   double dx = xr - xb, dy = yr - yb;
   double ll = sqrt(xl * xl + yl * yl), lr = sqrt(dx * dx + dy * dy);
   double al = L0 / ll - 1.0, bl = L0 / (ll * ll * ll);   /* spring factors, left */
   double ar = L0 / lr - 1.0, br = L0 / (lr * lr * lr);   /* right */
   double df[NEQ][NEQ] = {{0.0}};                           /* df[i][j] = df_i/dy_j */
   (void)ctx; (void)yd; (void)lam1;

   for (int i = 0; i < 4; i++) df[i][i + 4] = 1.0;
   df[4][0] = al - bl * xl * xl + 2.0 * lam2;
   df[4][1] = -bl * xl * yl;
   df[4][2] = -2.0 * lam2;
   df[4][8] = xb;
   df[4][9] = 2.0 * (xl - xr);
   df[5][0] = -bl * xl * yl;
   df[5][1] = al - bl * yl * yl + 2.0 * lam2;
   df[5][3] = -2.0 * lam2;
   df[5][8] = yb;
   df[5][9] = 2.0 * (yl - yr);
   df[6][0] = -2.0 * lam2;
   df[6][2] = ar - br * dx * dx + 2.0 * lam2;
   df[6][3] = -br * dx * dy;
   df[6][9] = -2.0 * (xl - xr);
   df[7][1] = -2.0 * lam2;
   df[7][2] = -br * dx * dy;
   df[7][3] = ar - br * dy * dy + 2.0 * lam2;
   df[7][9] = -2.0 * (yl - yr);
   df[8][0] = xb;
   df[8][1] = yb;
   df[9][0] = 2.0 * (xl - xr);
   df[9][1] = 2.0 * (yl - yr);
   df[9][2] = -2.0 * (xl - xr);
   df[9][3] = -2.0 * (yl - yr);

   for (int j = 0; j < NEQ; j++)
      for (int i = 0; i < NEQ; i++) J[i + (size_t)j * NEQ] = -df[i][j];
   for (int i = 0; i < 4; i++) {
      J[i + (size_t)i * NEQ] += cj;
      J[(i + 4) + (size_t)(i + 4) * NEQ] += cj * me;
   }
   return 0;
}

/* Reference solution at t = 3 (Test Set, quadruple-precision GAMD). */
static int caraxis_reference(void *ctx, double *yref)
{
   static const double ref[NEQ] = {
      0.493455784275402809122e-1, 0.496989460230171153861e0, 0.104174252488542151681e1,
      0.373911027265361256927e0, -0.770583684040972357970e-1, 0.744686658723778553466e-2,
      0.175568157537232222276e-1, 0.770341043779251976443e0, -0.473688659084893324729e-2,
      -0.110468033125734368808e-2};
   (void)ctx;
   for (int i = 0; i < NEQ; i++) yref[i] = ref[i];
   return 0;
}

const bench_problem bench_problem_caraxis = {
   .name = "caraxis",
   .description = "car axis (Test Set), index-3 DAE, 10 equations, stiff",
   .neq = NEQ,
   .index = 3,
   .t0 = 0.0,
   .tend = 3.0,
   .initial = caraxis_initial,
   .algebraic = caraxis_algebraic,
   .exclude_algebraic = 1,
   .res = caraxis_res,
   .jac = caraxis_jac,
   .ml = -1,
   .mu = -1,
   .reference = caraxis_reference,
   .nout = 0,
};
