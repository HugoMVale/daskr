/* Pollution problem: chemistry of an air pollution model, stiff ODE of dimension 20.
 *
 * Source: Test Set for IVP Solvers (INdAM-Bari), problem POLLU,
 *   https://archimede.uniba.it/~testset/report/pollu.pdf
 *   https://archimede.uniba.it/~testset/src/problems/pollu.f  (equations, reference)
 * The Test Set form is y' = f(y); here G = y' - f(y). t in [0, 60]. The 25 reactions are
 * written as a table (mass_action.h); k[i] and the species have the Test Set numbers.
 * Reference at t = 60: Test Set solut(), RADAU5 on a Cray C90 in double precision
 * (rtol = atol = h0 = 1.1e-18).
 */
#include "bench_problem.h"
#include "mass_action.h"

#include <stddef.h>

#define NEQ 20
#define NR 25

static const double k[NR + 1] = {0.0,   /* k[0] is not used */
      0.35, 0.266e2, 0.123e5, 0.86e-3, 0.82e-3, 0.15e5, 0.13e-3,
      0.24e5, 0.165e5, 0.9e4, 0.22e-1, 0.12e5, 0.188e1, 0.163e5,
      0.48e7, 0.35e-3, 0.175e-1, 0.1e9, 0.444e12, 0.124e4, 0.21e1,
      0.578e1, 0.474e-1, 0.178e4, 0.312e1};

static const ma_reaction reactions[NR] = {
   {1, 1, 0, {{1, -1}, {2, 1}, {3, 1}}},
   {2, 2, 4, {{1, 1}, {2, -1}, {4, -1}}},
   {3, 2, 5, {{1, 1}, {2, -1}, {5, -1}, {6, 1}}},
   {4, 7, 0, {{5, 2}, {7, -1}, {8, 1}}},
   {5, 7, 0, {{7, -1}, {8, 1}}},
   {6, 6, 7, {{5, 1}, {6, -1}, {7, -1}, {8, 1}}},
   {7, 9, 0, {{5, 1}, {8, 1}, {9, -1}, {10, 1}}},
   {8, 6, 9, {{6, -1}, {9, -1}, {11, 1}}},
   {9, 2, 11, {{1, 1}, {2, -1}, {10, 1}, {11, -1}, {12, 1}}},
   {10, 1, 11, {{1, -1}, {11, -1}, {13, 1}}},
   {11, 13, 0, {{1, 1}, {11, 1}, {13, -1}}},
   {12, 2, 10, {{1, 1}, {2, -1}, {10, -1}, {14, 1}}},
   {13, 14, 0, {{5, 1}, {7, 1}, {14, -1}}},
   {14, 1, 6, {{1, -1}, {6, -1}, {15, 1}}},
   {15, 3, 0, {{3, -1}, {4, 1}}},
   {16, 4, 0, {{4, -1}, {16, 1}}},
   {17, 4, 0, {{3, 1}, {4, -1}}},
   {18, 16, 0, {{6, 2}, {16, -1}}},
   {19, 16, 0, {{3, 1}, {16, -1}}},
   {20, 6, 17, {{5, 1}, {6, -1}, {17, -1}, {18, 1}}},
   {21, 19, 0, {{2, 1}, {19, -1}}},
   {22, 19, 0, {{1, 1}, {3, 1}, {19, -1}}},
   {23, 1, 4, {{1, -1}, {4, -1}, {19, 1}}},
   {24, 1, 19, {{1, -1}, {19, -1}, {20, 1}}},
   {25, 20, 0, {{1, 1}, {19, 1}, {20, -1}}},
};

static void pollu_f(const double *y, double *f)
{
   for (int i = 0; i < NEQ; i++) f[i] = 0.0;
   ma_rhs(reactions, NR, k, y, f);
}

static int pollu_res(void *ctx, double t, const double *y, const double *ydot, double *r)
{
   double f[NEQ];
   (void)ctx; (void)t;
   pollu_f(y, f);
   for (int i = 0; i < NEQ; i++) r[i] = ydot[i] - f[i];
   return 0;
}

/* J = -df/dy + cj I, dense column-major. */
static int pollu_jac(void *ctx, double t, const double *y, const double *ydot, double cj,
                     double *J)
{
   (void)ctx; (void)t; (void)ydot;
   ma_sub_jac(reactions, NR, k, y, NEQ, J);
   for (int i = 0; i < NEQ; i++) J[i + i * NEQ] += cj;
   return 0;
}

static void pollu_initial(void *ctx, double *y0, double *ydot0)
{
   (void)ctx;
   for (int i = 0; i < NEQ; i++) y0[i] = 0.0;
   y0[1] = 0.2;     /* NO */
   y0[3] = 0.04;    /* O3 */
   y0[6] = 0.1;     /* HCHO */
   y0[7] = 0.3;     /* CO */
   y0[8] = 0.01;    /* ALD */
   y0[16] = 0.007;  /* SO2 */
   pollu_f(y0, ydot0);
}

static int pollu_reference(void *ctx, double *yref)
{
   static const double ref[NEQ] = {
      0.5646255480022769e-01, 0.1342484130422339e+00, 0.4139734331099427e-08,
      0.5523140207484359e-02, 0.2018977262302196e-06, 0.1464541863493966e-06,
      0.7784249118997964e-01, 0.3245075353396018e+00, 0.7494013383880406e-02,
      0.1622293157301561e-07, 0.1135863833257075e-07, 0.2230505975721359e-02,
      0.2087162882798630e-03, 0.1396921016840158e-04, 0.8964884856898295e-02,
      0.4352846369330103e-17, 0.6899219696263405e-02, 0.1007803037365946e-03,
      0.1772146513969984e-05, 0.5682943292316392e-04};
   (void)ctx;
   for (int i = 0; i < NEQ; i++) yref[i] = ref[i];
   return 0;
}

const bench_problem bench_problem_pollu = {
   .name = "pollu",
   .description = "air pollution chemistry, stiff ODE, 20 equations (Test Set POLLU)",
   .neq = NEQ,
   .index = 0,
   .t0 = 0.0,
   .tend = 60.0,
   .initial = pollu_initial,
   .res = pollu_res,
   .jac = pollu_jac,
   .ml = -1,
   .mu = -1,
   .reference = pollu_reference,
};
