/* Wheelset: a wheelset of a railway vehicle on a straight track, implicit index-2 DAE of
 * dimension 17.
 *
 * Source: Test Set for IVP Solvers (INdAM-Bari), problem WHEEL,
 *   https://archimede.uniba.it/~testset/report/wheel.pdf
 *   https://archimede.uniba.it/~testset/src/problems/wheel.f  (equations, reference)
 *   B. Simeon, C. Fuehrer, P. Rentrop, Surv. Math. Ind. 1 (1991) 1-37.
 * Unknowns: p = (x, y, z, theta, phi), v = p' (y6..y10), beta (y11, deviation of the
 * angular velocity), the contact variables (psi_R, xi_R, psi_L, xi_L) (y12..y15), and the
 * multipliers divided by 1e4 (y16, y17: left, right). The residual G (wheel_rhs.inc) is
 * that of the Test Set, a mass matrix M(p) times y' minus the forces, for the default
 * data: straight track (curvature and inclination 0), no propulsion, mass of the car
 * body 0. The contact constraint is imposed at velocity level (index 2). t in [0, 10] s.
 * Jacobian: complex-step method (complex_step.h).
 *
 * Variable indices of the Test Set: 1 for y1..y15; 2 for the multipliers y16, y17, which
 * are flagged algebraic and left out of the error test (exclude_algebraic = 1).
 * Initial values: those of the Test Set.
 * Reference at t = 10: Test Set solut(), DASSL with rtol = atol = 1e-9 (multipliers
 * excluded from the error test).
 */
#include "bench_problem.h"

#include <stddef.h>

#include "complex_step.h"

#define NEQ 17

/* masses, inertia, suspension, track (Test Set names) */
static const double MR = 16.08, GRAV = 9.81, V = 30.0, RN0 = 0.1, LI1 = 0.0605,
                    LI2 = 0.366, MU = 0.12, XL = 0.19, CX = 6400.0, CZ = 6400.0;
/* creep forces; G_ELL is `G` of the Test Set routine CREEP */
static const double E = 1.3537956, G_ELL = 0.7115218, SIGMA = 0.28, GM = 7.92e10,
                    C11 = 4.72772197, C22 = 4.27526987, C23 = 1.97203505,
                    PI_CREEP = 3.1415926;
/* profiles of wheel and rail */
static const double DELTA0 = 0.0262, AR = 0.1506, RS = 0.06, EPS = 1.0e-5, B1 = 0.0,
                    B2 = 4.0;

#define NAME(x) x
#define SCALAR double
#include "wheel_rhs.inc"
#undef NAME
#undef SCALAR
#define NAME(x) x##_c
#define SCALAR double complex
#include "wheel_rhs.inc"
#undef NAME
#undef SCALAR

static int wheel_res(void *ctx, double t, const double *y, const double *ydot, double *r)
{
   (void)ctx; (void)t;
   return wheel_g(y, ydot, r);
}

/* J = dG/dy + cj M(p), dense column-major. */
static int wheel_jac(void *ctx, double t, const double *y, const double *ydot, double cj,
                     double *J)
{
   double complex z[NEQ], g[NEQ];
   (void)ctx; (void)t;
   for (int j = 0; j < NEQ; j++) {
      cs_perturb(NEQ, y, j, z);
      if (wheel_g_c(z, ydot, g) != 0) return 1;
      cs_column(NEQ, g, 1.0, J + j * NEQ);
   }
   for (int i = 0; i < 8; i++) J[i + i * NEQ] += cj * (i < 5 ? 1.0 : MR);
   J[8 + 8 * NEQ] += cj * LI2 * cos(y[4]);
   J[9 + 9 * NEQ] += cj * LI2;
   J[10 + 8 * NEQ] += cj * LI1 * sin(y[4]);
   J[10 + 10 * NEQ] += cj * LI1;
   return 0;
}

static void wheel_initial(void *ctx, double *y0, double *ydot0)
{
   static const double init[NEQ] = {
      0.14941e-2, 0.40089e-6, 0.11241e-5, -0.28573e-3, 0.26459e-3,
      0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
      -7.4122380357667139e-6, -0.1521364296121248, 7.5634406395172940e-6,
      0.1490635714733819, -8.3593e-3, -7.4144e-3};
   static const double acc[6] = {
      -1.975258894011285, -1.0898297102811276e-3, 7.8855083626142589e-2,
      -5.533362821731549, -0.3487021489546511, -2.132968724380927};
   (void)ctx;
   for (int i = 0; i < NEQ; i++) {
      y0[i] = init[i];
      ydot0[i] = i >= 5 && i < 11 ? acc[i - 5] : 0.0;
   }
}

static void wheel_algebraic(void *ctx, int *alg)
{
   (void)ctx;
   for (int i = 0; i < NEQ; i++) alg[i] = i >= 15;
}

static int wheel_reference(void *ctx, double *yref)
{
   static const double ref[NEQ] = {
      0.86355386965811e-2, 0.13038281022727e-4, -0.93635784016818e-4,
      -0.13642299804033e-1, 0.15292895005422e-2, -0.76985374142666e-1,
      -0.25151106429207e-3, 0.20541188079539e-2, -0.23904837703692e+0,
      -0.13633468454173e-1, -0.24421377661131e+0, -0.33666751972196e-3,
      -0.15949425684022e+0, 0.37839614386969e-3, 0.14173214964613e+0,
      -0.10124044903201e-1, -0.56285630573753e-2};
   (void)ctx;
   for (int i = 0; i < NEQ; i++) yref[i] = ref[i];
   return 0;
}

const bench_problem bench_problem_wheel = {
   .name = "wheel",
   .description = "wheelset, implicit index-2 DAE, 17 equations (Test Set WHEEL)",
   .neq = NEQ,
   .index = 2,
   .t0 = 0.0,
   .tend = 10.0,
   .initial = wheel_initial,
   .algebraic = wheel_algebraic,
   .exclude_algebraic = 1,
   .res = wheel_res,
   .jac = wheel_jac,
   .ml = -1,
   .mu = -1,
   .reference = wheel_reference,
};
