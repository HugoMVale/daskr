/* Andrews' squeezing mechanism, index-3 formulation (27 equations), t in [0, 0.03].
 *
 * Objects in this file: andrews (index 3, atol weighted per component, works),
 * andrews_raw (index 3, scalar atol: FAILS at t = 0 for daskr, ddaskr and IDA),
 * andrews_i2 (velocity-level constraints gp(q) v = 0 instead of g(q) = 0: index 2, same
 * solution).
 *
 * WHY andrews_raw FAILS (benchmark finding, not a bug of the problem or of a solver):
 * residual and Jacobian were checked against the Test Set Fortran (feval: identical to
 * rounding; jeval: approximate, see below) and the initial values are consistent (|G| <
 * 3e-15); the failure is the same with a finite-difference Jacobian, with any choice of
 * excluded components, for h0 = 1e-9..1e-4 and rtol = atol = 1e-4..1e-9, and with the
 * three solvers (IDID -7 / IDA_CONV_FAIL at t = 0, h shrinks to 1e-10). Cause: rounding
 * noise in the Newton iteration. The residual of rows 15..21 contains terms of size |gp^T
 * lambda| ~ 1e4 -> noise ~ 1e-11; the increments of w (index 3) are noise / h^2 (v: / h),
 * i.e. 1e2..1e6 weighted units at h = 1e-6..1e-8, while the weights are rtol |w| + atol
 * with atol = 1e-6 (w ~ 1e4..1e5, v ~ 1e2..1e3, lambda ~ 1e1..1e2): the convergence test
 * (which uses all components, also the ones excluded from the error test) sees a
 * diverging iteration, cuts h, and the noise grows. A plain-Newton script confirms it:
 * the weighted increment of w stays at 1e2..1e3 at h = 1e-6. Remedy (used by andrews and
 * andrews_i2): atol_i = atol * (1 for q, 1e3 for v, 1e5 for w, 30 for lambda), i.e.
 * vector tolerances by the size of the components (the same as scaling the unknowns).
 * Then daskr, ddaskr and IDA integrate to tend with rtol = atol = 1e-4..1e-8 with
 * practically the same counts (e.g. 1e-6: nst 263, nre 970, all three). The index-3 form
 * fails again for rtol = atol >= ... <= 1e-9 (noise floor, eps/h^2); the index-2 form
 * still works at 1e-9. Excluding only w and lambda from the error test is not enough: v,
 * w and lambda (components 8..27) must be excluded for the index-3 form (15..27 for the
 * index-2 form, where v is index 1).
 *
 * Source: Test Set for IVP solvers (Bari), http://www.dm.uniba.it/~testset/ ,
 *   https://archimede.uniba.it/~testset/problems/andrews.php ,
 *   https://archimede.uniba.it/~testset/src/problems/andrews.f   (Fortran 77).
 * Equations, constants, consistent initial values and reference solution are copied from
 * that file (routines feval, init, solut).
 *
 * Seven rigid bodies with frictionless joints (Schiehlen; Hairer & Wanner, vol. II, p.
 *   530).
 * Unknowns y = (q, v, w, lambda): q (7 angles), v = q', w = v' (accelerations, 7), and 6
 * Lagrange multipliers; 27 in all. The Test Set writes  M y' = ff(y)  with
 *   M = diag(1 (14 times), 0 (13 times)),
 *   ff(1..7) = v, ff(8..14) = w,
 *   ff(15..21) = M(q) w - f(q, v) + gp(q)^T lambda,   ff(22..27) = g(q).
 * We use G = M y' - ff, i.e. G_i = y_i' - ff_i (i = 1..14) and G_i = -ff_i (i = 15..27),
 * and the iteration matrix J = -dff/dy + cj M.
 *
 * Jacobian: the one of the Test Set (jeval) is an approximation (it drops the
 *   q-derivatives
 * of M, f, gp), which is not suitable for a benchmark of Newton convergence. Here it is
 *   exact
 * to rounding: the entries linear in (w, lambda) and in q (constraint rows) are analytic
 * (M, gp), the derivatives of rows 15..21 with respect to q and v are computed with the
 * complex-step method (Im f(y + i h e_j) / h, h = 1e-30; no cancellation error),
 *   through a
 * complex copy of the right-hand-side kernel. It costs 14 evaluations of that kernel.
 *
 * Variable indices of the Test Set: q index 1, v index 2, w and lambda index 3.
 *   Components of
 * index >= 2 (v, w, lambda: components 8..27) are flagged algebraic and are left out of
 *   the
 * error test (exclude_algebraic = 1), as recommended for BDF codes on higher-index
 *   problems
 * (Brenan, Campbell & Petzold). The Test Set page does not prescribe any error-test
 *   treatment
 * (its solvers test all components); the v are differential in the mass-matrix sense
 *   (v' = w).
 * The initial ydot is (v, w, 0, 0).
 *
 * Reference at tend = 0.03: PSIDE on a Cray C90, rtol = atol = 1e-14 (about 16 digits).
 *   */
#include "bench_problem.h"

#include <complex.h>
#include <math.h>
#include <stddef.h>

#define NEQ 27

/* Constants of the model (Test Set names; inertias i1..i7 renamed j1..j7). */
static const double m1 = .04325, m2 = .00365, m3 = .02373, m4 = .00706, m5 = .07050,
                    m6 = .00706, m7 = .05498;
static const double xa = -.06934, ya = -.00227, xb = -0.03635, yb = .03273, xc = .014,
                    yc = .072, c0 = 4530.0;
static const double j1 = 2.194e-6, j2 = 4.410e-7, j3 = 5.255e-6, j4 = 5.667e-7,
                    j5 = 1.169e-5, j6 = 5.667e-7, j7 = 1.912e-5;
static const double d = 28e-3, da = 115e-4, e = 2e-2, ea = 1421e-5, rr = 7e-3, ra = 92e-5,
                    l0 = 7785e-5;
static const double ss = 35e-3, sa = 1874e-5, sb = 1043e-5, sc = 18e-3, sd = 2e-2;
static const double ta = 2308e-5, tb = 916e-5, u = 4e-2, ua = 1228e-5, ub = 449e-5;
static const double zf = 2e-2, zt = 4e-2, fa = 1421e-5, mom = 33e-3;

/* Mass matrix M(q) (7 x 7, symmetric, 0-based) and constraint Jacobian gp(q) (6 x 7). */
static void mass_gp(const double *y, double m[7][7], double gp[6][7])
{
   double sibe = sin(y[0]), siga = sin(y[2]), siph = sin(y[3]), side = sin(y[4]);
   double siom = sin(y[5]), siep = sin(y[6]);
   double cobe = cos(y[0]), coth = cos(y[1]), coga = cos(y[2]), code = cos(y[4]);
   double coep = cos(y[6]);
   double sibeth = sin(y[0] + y[1]), siphde = sin(y[3] + y[4]), siomep = sin(y[5] + y[6]);
   double cobeth = cos(y[0] + y[1]), cophde = cos(y[3] + y[4]), coomep = cos(y[5] + y[6]);

   for (int j = 0; j < 7; j++)
      for (int i = 0; i < 7; i++) m[i][j] = 0.0;
   m[0][0] = m1 * ra * ra + m2 * (rr * rr - 2 * da * rr * coth + da * da) + j1 + j2;
   m[1][0] = m2 * (da * da - da * rr * coth) + j2;
   m[1][1] = m2 * da * da + j2;
   m[2][2] = m3 * (sa * sa + sb * sb) + j3;
   m[3][3] = m4 * (e - ea) * (e - ea) + j4;
   m[4][3] = m4 * ((e - ea) * (e - ea) + zt * (e - ea) * siph) + j4;
   m[4][4] = m4 * (zt * zt + 2 * zt * (e - ea) * siph + (e - ea) * (e - ea))
             + m5 * (ta * ta + tb * tb) + j4 + j5;
   m[5][5] = m6 * (zf - fa) * (zf - fa) + j6;
   m[6][5] = m6 * ((zf - fa) * (zf - fa) - u * (zf - fa) * siom) + j6;
   m[6][6] = m6 * ((zf - fa) * (zf - fa) - 2 * u * (zf - fa) * siom + u * u)
             + m7 * (ua * ua + ub * ub) + j6 + j7;
   for (int j = 1; j < 7; j++)
      for (int i = 0; i < j; i++) m[i][j] = m[j][i];

   for (int j = 0; j < 7; j++)
      for (int i = 0; i < 6; i++) gp[i][j] = 0.0;
   gp[0][0] = -rr * sibe + d * sibeth;
   gp[0][1] = d * sibeth;
   gp[0][2] = -ss * coga;
   gp[1][0] = rr * cobe - d * cobeth;
   gp[1][1] = -d * cobeth;
   gp[1][2] = -ss * siga;
   gp[2][0] = -rr * sibe + d * sibeth;
   gp[2][1] = d * sibeth;
   gp[2][3] = -e * cophde;
   gp[2][4] = -e * cophde + zt * side;
   gp[3][0] = rr * cobe - d * cobeth;
   gp[3][1] = -d * cobeth;
   gp[3][3] = -e * siphde;
   gp[3][4] = -e * siphde - zt * code;
   gp[4][0] = -rr * sibe + d * sibeth;
   gp[4][1] = d * sibeth;
   gp[4][5] = zf * siomep;
   gp[4][6] = zf * siomep - u * coep;
   gp[5][0] = rr * cobe - d * cobeth;
   gp[5][1] = -d * cobeth;
   gp[5][5] = -zf * coomep;
   gp[5][6] = -zf * coomep - u * siep;
}

/* Position constraints g(q) (6). */
static void constraints(const double *y, double *g)
{
   double sibe = sin(y[0]), siga = sin(y[2]), side = sin(y[4]);
   double cobe = cos(y[0]), coga = cos(y[2]), code = cos(y[4]), coep = cos(y[6]);
   double siep = sin(y[6]);
   double sibeth = sin(y[0] + y[1]), siphde = sin(y[3] + y[4]), siomep = sin(y[5] + y[6]);
   double cobeth = cos(y[0] + y[1]), cophde = cos(y[3] + y[4]), coomep = cos(y[5] + y[6]);
   g[0] = rr * cobe - d * cobeth - ss * siga - xb;
   g[1] = rr * sibe - d * sibeth + ss * coga - yb;
   g[2] = rr * cobe - d * cobeth - e * siphde - zt * code - xa;
   g[3] = rr * sibe - d * sibeth + e * cophde - zt * side - ya;
   g[4] = rr * cobe - d * cobeth - zf * coomep - u * siep - xa;
   g[5] = rr * sibe - d * sibeth - zf * siomep + u * coep - ya;
}

/* Generalized forces f(q, v) (7). */
static void forces(const double *y, double *f)
{
   double sith = sin(y[1]), coga = cos(y[2]), siga = sin(y[2]), coph = cos(y[3]);
   double coom = cos(y[5]);
   double bep = y[7], thp = y[8], php = y[10], dep = y[11], omp = y[12], epp = y[13];
   double xd = sd * coga + sc * siga + xb;
   double yd = sd * siga - sc * coga + yb;
   double lang = sqrt((xd - xc) * (xd - xc) + (yd - yc) * (yd - yc));
   double force = -c0 * (lang - l0) / lang;
   double fx = force * (xd - xc), fy = force * (yd - yc);
   f[0] = mom - m2 * da * rr * thp * (thp + 2 * bep) * sith;
   f[1] = m2 * da * rr * bep * bep * sith;
   f[2] = fx * (sc * coga - sd * siga) + fy * (sd * coga + sc * siga);
   f[3] = m4 * zt * (e - ea) * dep * dep * coph;
   f[4] = -m4 * zt * (e - ea) * php * (php + 2 * dep) * coph;
   f[5] = -m6 * u * (zf - fa) * epp * epp * coom;
   f[6] = m6 * u * (zf - fa) * omp * (omp + 2 * epp) * coom;
}

/* ff(y), the Test Set right-hand side (feval). */
static void feval(const double *y, double *ff)
{
   double m[7][7], gp[6][7], f[7], g[6];
   mass_gp(y, m, gp);
   forces(y, f);
   constraints(y, g);
   for (int i = 0; i < 14; i++) ff[i] = y[i + 7];
   for (int i = 0; i < 7; i++) {
      double s = -f[i];
      for (int j = 0; j < 7; j++) s += m[i][j] * y[j + 14];
      for (int j = 0; j < 6; j++) s += gp[j][i] * y[j + 21];
      ff[i + 14] = s;
   }
   for (int i = 0; i < 6; i++) ff[i + 21] = g[i];
}

/* Complex copy of rows 15..21 of ff, for the complex-step Jacobian: out[i] = (M(q) w -
   f(q, v) + gp(q)^T lambda)_i. Same formulas as mass_gp and forces. */
static void rows_c(const double complex *y, double complex *out)
{
   double complex sibe = csin(y[0]), sith = csin(y[1]), siga = csin(y[2]);
   double complex siph = csin(y[3]), side = csin(y[4]), siom = csin(y[5]);
   double complex siep = csin(y[6]);
   double complex cobe = ccos(y[0]), coth = ccos(y[1]), coga = ccos(y[2]);
   double complex coph = ccos(y[3]), code = ccos(y[4]), coom = ccos(y[5]);
   double complex coep = ccos(y[6]);
   double complex sibeth = csin(y[0] + y[1]), siphde = csin(y[3] + y[4]);
   double complex siomep = csin(y[5] + y[6]);
   double complex cobeth = ccos(y[0] + y[1]), cophde = ccos(y[3] + y[4]);
   double complex coomep = ccos(y[5] + y[6]);
   double complex bep = y[7], thp = y[8], php = y[10], dep = y[11], omp = y[12];
   double complex epp = y[13];
   double complex m[7][7], gp[6][7], f[7];

   for (int j = 0; j < 7; j++) {
      for (int i = 0; i < 7; i++) m[i][j] = 0.0;
      for (int i = 0; i < 6; i++) gp[i][j] = 0.0;
   }
   m[0][0] = m1 * ra * ra + m2 * (rr * rr - 2 * da * rr * coth + da * da) + j1 + j2;
   m[1][0] = m2 * (da * da - da * rr * coth) + j2;
   m[1][1] = m2 * da * da + j2;
   m[2][2] = m3 * (sa * sa + sb * sb) + j3;
   m[3][3] = m4 * (e - ea) * (e - ea) + j4;
   m[4][3] = m4 * ((e - ea) * (e - ea) + zt * (e - ea) * siph) + j4;
   m[4][4] = m4 * (zt * zt + 2 * zt * (e - ea) * siph + (e - ea) * (e - ea))
             + m5 * (ta * ta + tb * tb) + j4 + j5;
   m[5][5] = m6 * (zf - fa) * (zf - fa) + j6;
   m[6][5] = m6 * ((zf - fa) * (zf - fa) - u * (zf - fa) * siom) + j6;
   m[6][6] = m6 * ((zf - fa) * (zf - fa) - 2 * u * (zf - fa) * siom + u * u)
             + m7 * (ua * ua + ub * ub) + j6 + j7;
   for (int j = 1; j < 7; j++)
      for (int i = 0; i < j; i++) m[i][j] = m[j][i];

   gp[0][0] = -rr * sibe + d * sibeth;
   gp[0][1] = d * sibeth;
   gp[0][2] = -ss * coga;
   gp[1][0] = rr * cobe - d * cobeth;
   gp[1][1] = -d * cobeth;
   gp[1][2] = -ss * siga;
   gp[2][0] = -rr * sibe + d * sibeth;
   gp[2][1] = d * sibeth;
   gp[2][3] = -e * cophde;
   gp[2][4] = -e * cophde + zt * side;
   gp[3][0] = rr * cobe - d * cobeth;
   gp[3][1] = -d * cobeth;
   gp[3][3] = -e * siphde;
   gp[3][4] = -e * siphde - zt * code;
   gp[4][0] = -rr * sibe + d * sibeth;
   gp[4][1] = d * sibeth;
   gp[4][5] = zf * siomep;
   gp[4][6] = zf * siomep - u * coep;
   gp[5][0] = rr * cobe - d * cobeth;
   gp[5][1] = -d * cobeth;
   gp[5][5] = -zf * coomep;
   gp[5][6] = -zf * coomep - u * siep;

   {
      double complex xd = sd * coga + sc * siga + xb;
      double complex yd = sd * siga - sc * coga + yb;
      double complex lang = csqrt((xd - xc) * (xd - xc) + (yd - yc) * (yd - yc));
      double complex force = -c0 * (lang - l0) / lang;
      double complex fx = force * (xd - xc), fy = force * (yd - yc);
      f[0] = mom - m2 * da * rr * thp * (thp + 2 * bep) * sith;
      f[1] = m2 * da * rr * bep * bep * sith;
      f[2] = fx * (sc * coga - sd * siga) + fy * (sd * coga + sc * siga);
      f[3] = m4 * zt * (e - ea) * dep * dep * coph;
      f[4] = -m4 * zt * (e - ea) * php * (php + 2 * dep) * coph;
      f[5] = -m6 * u * (zf - fa) * epp * epp * coom;
      f[6] = m6 * u * (zf - fa) * omp * (omp + 2 * epp) * coom;
   }
   for (int i = 0; i < 7; i++) {
      double complex s = -f[i];
      for (int j = 0; j < 7; j++) s += m[i][j] * y[j + 14];
      for (int j = 0; j < 6; j++) s += gp[j][i] * y[j + 21];
      out[i] = s;
   }
   for (int i = 0; i < 6; i++) { /* velocity-level constraints gp v (index-2 variant) */
      double complex s = 0.0;
      for (int j = 0; j < 7; j++) s += gp[i][j] * y[j + 7];
      out[7 + i] = s;
   }
}

static int andrews_res(void *ctx, double t, const double *y, const double *yd, double *r)
{
   double ff[NEQ];
   (void)ctx; (void)t;
   feval(y, ff);
   for (int i = 0; i < 14; i++) r[i] = yd[i] - ff[i];
   for (int i = 14; i < NEQ; i++) r[i] = -ff[i];
   return 0;
}

static int andrews_jac(void *ctx, double t, const double *y, const double *yd, double cj,
                       double *J)
{
   double m[7][7], gp[6][7];
   double complex yc_[NEQ], out[13];
   const double h = 1e-30;
   (void)ctx; (void)t; (void)yd;
   mass_gp(y, m, gp);

   for (int i = 0; i < 14; i++) {
      J[i + (size_t)i * NEQ] += cj;
      J[i + (size_t)(i + 7) * NEQ] += -1.0;
   }
   /* -dff/dw = -M, -dff/dlambda = -gp^T (rows 15..21), -dff/dq = -gp (rows 22..27) */
   for (int j = 0; j < 7; j++)
      for (int i = 0; i < 7; i++) J[(i + 14) + (size_t)(j + 14) * NEQ] += -m[i][j];
   for (int j = 0; j < 6; j++)
      for (int i = 0; i < 7; i++) {
         J[(i + 14) + (size_t)(j + 21) * NEQ] += -gp[j][i];
         J[(j + 21) + (size_t)i * NEQ] += -gp[j][i];
      }
   /* -dff/dq and -dff/dv of rows 15..21 by complex step */
   for (int i = 0; i < NEQ; i++) yc_[i] = y[i];
   for (int j = 0; j < 14; j++) {
      yc_[j] = y[j] + I * h;
      rows_c(yc_, out);
      for (int i = 0; i < 7; i++) J[(i + 14) + (size_t)j * NEQ] += -cimag(out[i]) / h;
      yc_[j] = y[j];
   }
   return 0;
}

/* Index-2 variant: the position constraints g(q) = 0 are replaced by their derivative,
   gp(q) v = 0 (rows 22..27); the solution is the same, as the initial values satisfy
   g(q0) = 0. */
static int andrews_i2_res(void *ctx, double t, const double *y, const double *yd,
                          double *r)
{
   double m[7][7], gp[6][7];
   andrews_res(ctx, t, y, yd, r);
   mass_gp(y, m, gp);
   for (int i = 0; i < 6; i++) {
      double s = 0.0;
      for (int j = 0; j < 7; j++) s += gp[i][j] * y[j + 7];
      r[21 + i] = -s;
   }
   return 0;
}

static int andrews_i2_jac(void *ctx, double t, const double *y, const double *yd,
                          double cj, double *J)
{
   double m[7][7], gp[6][7];
   double complex yc_[NEQ], out[13];
   const double h = 1e-30;
   andrews_jac(ctx, t, y, yd, cj, J);
   mass_gp(y, m, gp);
   /* undo the entries -gp (dg/dq) of rows 22..27; add -d(gp v)/dq (complex step) and -gp
      (d/dv) */
   for (int j = 0; j < 7; j++)
      for (int i = 0; i < 6; i++) {
         J[(i + 21) + (size_t)j * NEQ] += gp[i][j];
         J[(i + 21) + (size_t)(j + 7) * NEQ] += -gp[i][j];
      }
   for (int i = 0; i < NEQ; i++) yc_[i] = y[i];
   for (int j = 0; j < 7; j++) {
      yc_[j] = y[j] + I * h;
      rows_c(yc_, out);
      for (int i = 0; i < 6; i++) J[(i + 21) + (size_t)j * NEQ] += -cimag(out[7 + i]) / h;
      yc_[j] = y[j];
   }
   return 0;
}

static void andrews_initial(void *ctx, double *y0, double *yd0)
{
   static const double q0[7] = {
      -0.0617138900142764496358948458001, 0.0, 0.455279819163070380255912382449,
      0.222668390165885884674473185609, 0.487364979543842550225598953530,
      -0.222668390165885884674473185609, 1.23054744454982119249735015568};
   (void)ctx;
   for (int i = 0; i < NEQ; i++) y0[i] = yd0[i] = 0.0;
   for (int i = 0; i < 7; i++) y0[i] = q0[i];
   y0[14] = 14222.4439199541138705911625887;
   y0[15] = -10666.8329399655854029433719415;
   y0[21] = 98.5668703962410896057654982170;
   y0[22] = -6.12268834425566265503114393122;
   for (int i = 0; i < 14; i++) yd0[i] = y0[i + 7];
}

static void andrews_algebraic(void *ctx, int *alg)
{
   (void)ctx;
   /* v (index 2), w and lambda (index 3) */
   for (int i = 0; i < NEQ; i++) alg[i] = i >= 7;
}

static void andrews_algebraic_i2(void *ctx, int *alg)
{
   (void)ctx;
   /* v is index 1 now; w and lambda are index 2 */
   for (int i = 0; i < NEQ; i++) alg[i] = i >= 14;
}

/* Absolute-tolerance weights by the magnitude of the components (v ~ 1e3, w ~ 1e5,
   lambda ~ 30), see the top of the file. */
static void andrews_atol_scale(void *ctx, double *scale)
{
   (void)ctx;
   for (int i = 0; i < NEQ; i++)
      scale[i] = i < 7 ? 1.0 : i < 14 ? 1e3 : i < 21 ? 1e5 : 30.0;
}

/* Reference solution at t = 0.03 (Test Set, PSIDE, rtol = atol = 1e-14). */
static int andrews_reference(void *ctx, double *yref)
{
   static const double ref[NEQ] = {
      0.1581077119629904e+2, -0.1575637105984298e+2, 0.4082224013073101e-1,
      -0.5347301163226948e+0, 0.5244099658805304e+0, 0.5347301163226948e+0,
      0.1048080741042263e+1, 0.1139920302151208e+4, -0.1424379294994111e+4,
      0.1103291221937134e+2, 0.1929337464421385e+2, 0.5735699284790808e+0,
      -0.1929337464421385e+2, 0.3231791658026955e+0, -0.2463176316945196e+5,
      0.5185037701610329e+5, 0.3241025686413781e+6, 0.5667493645176213e+6,
      0.1674362929479361e+5, -0.5667493645176222e+6, 0.9826520791458422e+4,
      0.1991753333731910e+3, -0.2975531228015052e+2, 0.2306654119098399e+2,
      0.3145271365475927e+2, 0.2264249232082739e+2, 0.1161740700019673e+2};
   (void)ctx;
   for (int i = 0; i < NEQ; i++) yref[i] = ref[i];
   return 0;
}

/* The problem as in the Test Set, with scalar tolerances: fails at t = 0 (see above). */
const bench_problem bench_problem_andrews_raw = {
   .name = "andrews_raw",
   .description = "Andrews' squeezing mechanism, index 3, scalar atol (fails at t = 0)",
   .neq = NEQ,
   .index = 3,
   .t0 = 0.0,
   .tend = 0.03,
   .initial = andrews_initial,
   .algebraic = andrews_algebraic,
   .exclude_algebraic = 1,
   .res = andrews_res,
   .jac = andrews_jac,
   .ml = -1,
   .mu = -1,
   .reference = andrews_reference,
   .nout = 0,
};

const bench_problem bench_problem_andrews_i2 = {
   .name = "andrews_i2",
   .description = "Andrews' squeezing mechanism, index-2 (velocity constraints), 27 eq.",
   .neq = NEQ,
   .index = 2,
   .t0 = 0.0,
   .tend = 0.03,
   .initial = andrews_initial,
   .algebraic = andrews_algebraic_i2,
   .exclude_algebraic = 1,
   .atol_scale = andrews_atol_scale,
   .res = andrews_i2_res,
   .jac = andrews_i2_jac,
   .ml = -1,
   .mu = -1,
   .reference = andrews_reference,
   .nout = 0,
};

const bench_problem bench_problem_andrews = {
   .name = "andrews",
   .description = "Andrews' squeezing mechanism (Test Set), index-3 DAE, 27 eq., "
                  "atol scaled",
   .neq = NEQ,
   .index = 3,
   .t0 = 0.0,
   .tend = 0.03,
   .initial = andrews_initial,
   .algebraic = andrews_algebraic,
   .exclude_algebraic = 1,
   .atol_scale = andrews_atol_scale,
   .res = andrews_res,
   .jac = andrews_jac,
   .ml = -1,
   .mu = -1,
   .reference = andrews_reference,
   .nout = 0,
};
