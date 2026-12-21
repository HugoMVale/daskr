/* Planar pendulum in four DAE formulations (index 3, 2, GGL-stabilized 2, and 1).
 *
 * Unit mass, length L = 1, gravity g = 9.81, position (x, y) with y pointing up.
 * Released horizontally at rest: x = 1, y = 0, u = x' = 0, v = y' = 0, at t0 = 0;
 *   integrated
 * to tend = 10 (about 4.2 swings; period of the large oscillation is 2.368).
 * The constraint gradient is taken as 2 (x, y), i.e. of g(q) = x^2 + y^2 - L^2, so the
 * Lagrange multiplier lambda satisfies  u' = -2 lambda x,  v' = -2 lambda y - g
 * and, on the solution,  lambda = (u^2 + v^2 - g y) / 2.
 *
 * Formulations (G = 0), unknowns (x, y, u, v, lambda [, mu]):
 *   i3   x' = u, y' = v, u' = -2 lambda x, v' = -2 lambda y - g, x^2 + y^2 - 1 = 0
 *   i2   as i3, but the constraint is differentiated once:  x u + y v = 0
 *   ggl  Gear-Gupta-Leimkuhler: x' = u - 2 mu x, y' = v - 2 mu y, u', v' as above, with
 *   both
 *        constraints  x^2 + y^2 - 1 = 0  and  x u + y v = 0  (extra multiplier mu, = 0
 *   exactly)
 *   i1   as i3, but the constraint is differentiated twice (acceleration level), after
 *        substituting u', v':  u^2 + v^2 - 2 lambda (x^2 + y^2) - g y = 0
 *        (the position/velocity constraints are not enforced: the solution drifts off the
 *        manifold, which is the known drawback of this formulation).
 *
 * Algebraic flags (initial-condition calculation and error-test exclusion): the
 *   components
 * of index >= 2 are flagged, following Brenan, Campbell & Petzold, "Numerical solution of
 * initial-value problems in differential-algebraic equations", sec. 5.2-5.3: for the
 * index-3 formulation both the velocities (index 2) and lambda (index 3) are left out of
 * the error test; for index 2 only the multipliers (lambda, and mu for ggl); for the
 *   index-1
 * formulation lambda is flagged algebraic but exclude_algebraic = 0 (not needed).
 * Note that in i3 the flagged velocities do appear differentiated (u', v') in G.
 *
 * Reference at tend (exact solution of th'' = -g sin th, th(0) = pi/2, th'(0) = 0, with
 * x = sin th, y = -cos th): see benchmark/scripts/pendulum_reference.py. Computed with a
 * 50-digit Taylor-series integrator (steps 0.05 and 0.025 agree to 1e-48) and
 *   cross-checked
 * with the closed form sin(th/2) = k cd(sqrt(g) t, k), k = sin(pi/4) (Jacobi elliptic
 * functions through the AGM), which agrees to 6e-15 in th and 4e-15 in th'.
 * th(10) = 0.278680673569982948..., th'(10) = -4.34316069286468305... */
#include "bench_problem.h"

#include <math.h>
#include <stddef.h>

#define GRAV 9.81

/* Reference solution at tend = 10 (rounded to double). */
static const double ref_x = 0.27508746257611688;
static const double ref_y = -0.96141920509912504;
static const double ref_u = -4.1755981009517287;
static const double ref_v = -1.1947490545604753;
static const double ref_lam = 14.147283603033625;

#define NOUT 20

static double pend_output(void *ctx, int k)
{
   (void)ctx;
   return 0.5 * (k + 1); /* 0.5, 1.0, ..., 10.0 */
}

/* Entry (i, j) of a dense neq x neq matrix stored by columns. */
static void put(double *J, int n, int i, int j, double val)
{
   J[i + (size_t)j * n] += val;
}

/* Common part of G and of the Jacobian: rows 2, 3 (momentum equations) and, for ggl, rows
   0, 1 (modified position equations). */
static void common_rows(const double *y, const double *yd, int ggl, double *r)
{
   double mu = ggl ? y[5] : 0.0;
   r[0] = yd[0] - y[2] + 2.0 * mu * y[0];
   r[1] = yd[1] - y[3] + 2.0 * mu * y[1];
   r[2] = yd[2] + 2.0 * y[4] * y[0];
   r[3] = yd[3] + 2.0 * y[4] * y[1] + GRAV;
}

static void common_jac(const double *y, double cj, int ggl, double *J, int n)
{
   double mu = ggl ? y[5] : 0.0;
   put(J, n, 0, 0, cj + 2.0 * mu);
   put(J, n, 0, 2, -1.0);
   put(J, n, 1, 1, cj + 2.0 * mu);
   put(J, n, 1, 3, -1.0);
   put(J, n, 2, 0, 2.0 * y[4]);
   put(J, n, 2, 2, cj);
   put(J, n, 2, 4, 2.0 * y[0]);
   put(J, n, 3, 1, 2.0 * y[4]);
   put(J, n, 3, 3, cj);
   put(J, n, 3, 4, 2.0 * y[1]);
   if (ggl) {
      put(J, n, 0, 5, 2.0 * y[0]);
      put(J, n, 1, 5, 2.0 * y[1]);
   }
}

/* Consistent initial values: x = 1, y = 0, u = v = 0; lambda = 0, mu = 0;
   x' = y' = u' = 0, v' = -g, lambda' = mu' = 0. */
static void init_n(int n, double *y0, double *yd0)
{
   for (int i = 0; i < n; i++) y0[i] = yd0[i] = 0.0;
   y0[0] = 1.0;
   yd0[3] = -GRAV;
}

static void pend_initial(void *ctx, double *y0, double *yd0)
{
   (void)ctx;
   init_n(5, y0, yd0);
}

static void ggl_initial(void *ctx, double *y0, double *yd0)
{
   (void)ctx;
   init_n(6, y0, yd0);
}

/* ---- index 3 ---- */
static int i3_res(void *ctx, double t, const double *y, const double *yd, double *r)
{
   (void)ctx; (void)t;
   common_rows(y, yd, 0, r);
   r[4] = y[0] * y[0] + y[1] * y[1] - 1.0;
   return 0;
}

static int i3_jac(void *ctx, double t, const double *y, const double *yd, double cj,
                  double *J)
{
   (void)ctx; (void)t; (void)yd;
   common_jac(y, cj, 0, J, 5);
   put(J, 5, 4, 0, 2.0 * y[0]);
   put(J, 5, 4, 1, 2.0 * y[1]);
   return 0;
}

static void i3_algebraic(void *ctx, int *alg)
{
   (void)ctx;
   alg[0] = alg[1] = 0;
   alg[2] = alg[3] = alg[4] = 1; /* u, v (index 2), lambda (index 3) */
}

static int ref5(void *ctx, double *yref)
{
   (void)ctx;
   yref[0] = ref_x;
   yref[1] = ref_y;
   yref[2] = ref_u;
   yref[3] = ref_v;
   yref[4] = ref_lam;
   return 0;
}

/* Jacobi elliptic functions sn, cn, dn of argument u and parameter m = k^2 (0 <= m < 1),
   by the AGM / descending Landen scheme (Abramowitz & Stegun 16.4). */
static void ell_agm(double u, double m, double *sn, double *cn, double *dn)
{
   double a[40], c[40], b = sqrt(1.0 - m);
   const double pi = 4.0 * atan(1.0);
   int n = 0;
   a[0] = 1.0;
   c[0] = sqrt(m);
   while (fabs(c[n]) > 1e-17 && n < 30) {
      const double an = 0.5 * (a[n] + b);
      c[n + 1] = 0.5 * (a[n] - b);
      b = sqrt(a[n] * b);
      a[n + 1] = an;
      n++;
   }
   const double K = pi / (2.0 * a[n]);
   double phi;
   u = fmod(u, 4.0 * K); /* sn, cn have period 4K */
   phi = ldexp(a[n], n) * u;
   for (int i = n; i >= 1; i--) phi = 0.5 * (phi + asin(c[i] / a[i] * sin(phi)));
   *sn = sin(phi);
   *cn = cos(phi);
   *dn = sqrt(1.0 - m * (*sn) * (*sn));
}

/* Exact state of the pendulum released from rest at theta0 = pi/2 (x = sin th,
   y = -cos th): sin(th/2) = k cd(w t, k), k = sin(pi/4), w = sqrt(g). Fills x, y, u, v,
   lambda (and mu = 0 if neq = 6). th' = -2 k w (1 - k^2) sn / (dn^2 cos(th/2)). */
static int pend_reference_at(void *ctx, double t, double *yr)
{
   const double k = sin(atan(1.0)), w = sqrt(GRAV);
   double sn, cn, dn, th, thp, s, c;
   (void)ctx;
   ell_agm(w * t, k * k, &sn, &cn, &dn);
   th = 2.0 * asin(k * cn / dn);
   thp = -2.0 * k * w * (1.0 - k * k) * sn / (dn * dn * cos(0.5 * th));
   s = sin(th);
   c = cos(th);
   yr[0] = s;
   yr[1] = -c;
   yr[2] = c * thp;
   yr[3] = s * thp;
   yr[4] = 0.5 * (thp * thp + GRAV * c);
   return 0;
}

static int pend_reference_at6(void *ctx, double t, double *yr)
{
   pend_reference_at(ctx, t, yr);
   yr[5] = 0.0;
   return 0;
}

/* Non-static for the scratch test. */
int bench_pendulum_reference_at(double t, double *yr)
{
   return pend_reference_at(NULL, t, yr);
}

/* ---- index 2 ---- */
static int i2_res(void *ctx, double t, const double *y, const double *yd, double *r)
{
   (void)ctx; (void)t;
   common_rows(y, yd, 0, r);
   r[4] = y[0] * y[2] + y[1] * y[3];
   return 0;
}

static int i2_jac(void *ctx, double t, const double *y, const double *yd, double cj,
                  double *J)
{
   (void)ctx; (void)t; (void)yd;
   common_jac(y, cj, 0, J, 5);
   put(J, 5, 4, 0, y[2]);
   put(J, 5, 4, 1, y[3]);
   put(J, 5, 4, 2, y[0]);
   put(J, 5, 4, 3, y[1]);
   return 0;
}

static void i2_algebraic(void *ctx, int *alg)
{
   (void)ctx;
   alg[0] = alg[1] = alg[2] = alg[3] = 0;
   alg[4] = 1; /* lambda (index 2) */
}

/* ---- GGL ---- */
static int ggl_res(void *ctx, double t, const double *y, const double *yd, double *r)
{
   (void)ctx; (void)t;
   common_rows(y, yd, 1, r);
   r[4] = y[0] * y[0] + y[1] * y[1] - 1.0;
   r[5] = y[0] * y[2] + y[1] * y[3];
   return 0;
}

static int ggl_jac(void *ctx, double t, const double *y, const double *yd, double cj,
                   double *J)
{
   (void)ctx; (void)t; (void)yd;
   common_jac(y, cj, 1, J, 6);
   put(J, 6, 4, 0, 2.0 * y[0]);
   put(J, 6, 4, 1, 2.0 * y[1]);
   put(J, 6, 5, 0, y[2]);
   put(J, 6, 5, 1, y[3]);
   put(J, 6, 5, 2, y[0]);
   put(J, 6, 5, 3, y[1]);
   return 0;
}

static void ggl_algebraic(void *ctx, int *alg)
{
   (void)ctx;
   alg[0] = alg[1] = alg[2] = alg[3] = 0;
   alg[4] = alg[5] = 1; /* lambda, mu */
}

static int ggl_reference(void *ctx, double *yref)
{
   ref5(ctx, yref);
   yref[5] = 0.0; /* mu vanishes on the exact solution */
   return 0;
}

/* ---- index 1 ---- */
static int i1_res(void *ctx, double t, const double *y, const double *yd, double *r)
{
   (void)ctx; (void)t;
   common_rows(y, yd, 0, r);
   r[4] = y[2] * y[2] + y[3] * y[3] - 2.0 * y[4] * (y[0] * y[0] + y[1] * y[1])
          - GRAV * y[1];
   return 0;
}

static int i1_jac(void *ctx, double t, const double *y, const double *yd, double cj,
                  double *J)
{
   (void)ctx; (void)t; (void)yd;
   common_jac(y, cj, 0, J, 5);
   put(J, 5, 4, 0, -4.0 * y[4] * y[0]);
   put(J, 5, 4, 1, -4.0 * y[4] * y[1] - GRAV);
   put(J, 5, 4, 2, 2.0 * y[2]);
   put(J, 5, 4, 3, 2.0 * y[3]);
   put(J, 5, 4, 4, -2.0 * (y[0] * y[0] + y[1] * y[1]));
   return 0;
}

static void i1_algebraic(void *ctx, int *alg)
{
   (void)ctx;
   alg[0] = alg[1] = alg[2] = alg[3] = 0;
   alg[4] = 1; /* lambda */
}

const bench_problem bench_problem_pendulum_i3 = {
   .name = "pendulum_i3",
   .description = "planar pendulum, index-3 formulation (position constraint)",
   .neq = 5,
   .index = 3,
   .t0 = 0.0,
   .tend = 10.0,
   .initial = pend_initial,
   .algebraic = i3_algebraic,
   .exclude_algebraic = 1,
   .res = i3_res,
   .jac = i3_jac,
   .ml = -1,
   .mu = -1,
   .reference = ref5,
   .reference_at = pend_reference_at,
   .nout = NOUT,
   .output = pend_output,
};

const bench_problem bench_problem_pendulum_i2 = {
   .name = "pendulum_i2",
   .description = "planar pendulum, index-2 formulation (velocity constraint)",
   .neq = 5,
   .index = 2,
   .t0 = 0.0,
   .tend = 10.0,
   .initial = pend_initial,
   .algebraic = i2_algebraic,
   .exclude_algebraic = 1,
   .res = i2_res,
   .jac = i2_jac,
   .ml = -1,
   .mu = -1,
   .reference = ref5,
   .reference_at = pend_reference_at,
   .nout = NOUT,
   .output = pend_output,
};

const bench_problem bench_problem_pendulum_ggl = {
   .name = "pendulum_ggl",
   .description = "planar pendulum, Gear-Gupta-Leimkuhler stabilized index 2",
   .neq = 6,
   .index = 2,
   .t0 = 0.0,
   .tend = 10.0,
   .initial = ggl_initial,
   .algebraic = ggl_algebraic,
   .exclude_algebraic = 1,
   .res = ggl_res,
   .jac = ggl_jac,
   .ml = -1,
   .mu = -1,
   .reference = ggl_reference,
   .reference_at = pend_reference_at6,
   .nout = NOUT,
   .output = pend_output,
};

const bench_problem bench_problem_pendulum_i1 = {
   .name = "pendulum_i1",
   .description = "planar pendulum, index-1 formulation (acceleration constraint)",
   .neq = 5,
   .index = 1,
   .t0 = 0.0,
   .tend = 10.0,
   .initial = pend_initial,
   .algebraic = i1_algebraic,
   .exclude_algebraic = 0,
   .res = i1_res,
   .jac = i1_jac,
   .ml = -1,
   .mu = -1,
   .reference = ref5,
   .reference_at = pend_reference_at,
   .nout = NOUT,
   .output = pend_output,
};
