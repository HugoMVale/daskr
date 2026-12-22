/* Fekete problem: elliptic Fekete points on the unit sphere, index-2 DAE of dimension
 * 160.
 *
 * Source: Test Set for IVP Solvers (INdAM-Bari), problem FEKETE,
 *   https://archimede.uniba.it/~testset/report/fekete.pdf
 *   https://archimede.uniba.it/~testset/src/problems/fekete.f  (equations, reference)
 * 20 unit charges with logarithmic repulsion and friction move on the sphere to an
 * equilibrium. Stabilized index-2 form M y' = f(y), y = (p, q, lambda, mu), with
 * positions p_i and velocities q_i in R^3 (60 + 60 components) and 20 + 20 multipliers:
 *    p_i' = q_i + 2 mu_i p_i
 *    q_i' = -alpha q_i + 2 lambda_i p_i + sum_(j /= i) (p_i - p_j)/|p_i - p_j|^2
 *     0   = |p_i|^2 - 1,        0 = 2 p_i . q_i
 * Here G = M y' - f(y). t in [0, 1000].
 *
 * Variable indices of the Test Set: p, q index 1; lambda, mu index 2. The multipliers are
 * flagged algebraic and left out of the error test (exclude_algebraic = 1), as in the
 * other higher-index problems of this benchmark.
 * For rtol = atol <= 3e-9 the three codes fail at t = 0: the rounding noise of the
 * index-2 components, about 1/h, prevents the convergence of the Newton iteration (see
 * andrews.c). A larger atol for these components only shifts the limit.
 * Reference at t = 1000: Test Set solut(), RADAU5 with rtol = atol = 1e-12. The
 * velocities and mu are 0 in the equilibrium (1e-15 and less in the reference), hence scd
 * is meaningless for this problem; mescd is not affected.
 */
#include "bench_problem.h"

#include <math.h>
#include <stddef.h>

#define NP 20             /* particles */
#define NEQ (8 * NP)
#define IQ (3 * NP)       /* offset of the velocities */
#define IL (6 * NP)       /* offset of lambda */
#define IM (7 * NP)       /* offset of mu */

static const double ALPHA = 0.5;
static const double PI = 3.141592653589793238462643383;

static void fekete_f(const double *y, double *f)
{
   for (int i = 0; i < NP; i++) {
      const double *p = y + 3 * i, *q = y + IQ + 3 * i;
      double *fp = f + 3 * i, *fq = f + IQ + 3 * i;
      f[IL + i] = p[0] * p[0] + p[1] * p[1] + p[2] * p[2] - 1.0;
      f[IM + i] = 2.0 * (p[0] * q[0] + p[1] * q[1] + p[2] * q[2]);
      for (int c = 0; c < 3; c++) {
         fp[c] = q[c] + 2.0 * y[IM + i] * p[c];
         fq[c] = -ALPHA * q[c] + 2.0 * y[IL + i] * p[c];
      }
   }
   for (int i = 0; i < NP; i++)
      for (int j = 0; j < i; j++) {
         double d[3], r2 = 0.0;
         for (int c = 0; c < 3; c++) {
            d[c] = y[3 * i + c] - y[3 * j + c];
            r2 += d[c] * d[c];
         }
         for (int c = 0; c < 3; c++) {
            f[IQ + 3 * i + c] += d[c] / r2;
            f[IQ + 3 * j + c] -= d[c] / r2;
         }
      }
}

static int fekete_res(void *ctx, double t, const double *y, const double *ydot, double *r)
{
   double f[NEQ];
   (void)ctx; (void)t;
   fekete_f(y, f);
   for (int i = 0; i < NEQ; i++) r[i] = (i < IL ? ydot[i] : 0.0) - f[i];
   return 0;
}

/* J = -df/dy + cj M, dense column-major. */
static int fekete_jac(void *ctx, double t, const double *y, const double *ydot, double cj,
                      double *J)
{
   (void)ctx; (void)t; (void)ydot;
#define G(i, j) J[(i) + (j) * NEQ]
   for (int i = 0; i < NP; i++) {
      for (int c = 0; c < 3; c++) {
         const int ip = 3 * i + c, iq = IQ + ip;
         G(ip, ip) = cj - 2.0 * y[IM + i];
         G(ip, iq) = -1.0;
         G(ip, IM + i) = -2.0 * y[ip];
         G(iq, iq) = cj + ALPHA;
         G(iq, ip) = -2.0 * y[IL + i];
         G(iq, IL + i) = -2.0 * y[ip];
         G(IL + i, ip) = -2.0 * y[ip];
         G(IM + i, ip) = -2.0 * y[iq];
         G(IM + i, iq) = -2.0 * y[ip];
      }
   }
   /* interaction forces d/|d|^2, d = p_i - p_j */
   for (int i = 0; i < NP; i++)
      for (int j = 0; j < i; j++) {
         double d[3], r2 = 0.0;
         for (int c = 0; c < 3; c++) {
            d[c] = y[3 * i + c] - y[3 * j + c];
            r2 += d[c] * d[c];
         }
         for (int a = 0; a < 3; a++)
            for (int b = 0; b < 3; b++) {
               const double h = ((a == b) - 2.0 * d[a] * d[b] / r2) / r2;
               G(IQ + 3 * i + a, 3 * i + b) -= h;
               G(IQ + 3 * i + a, 3 * j + b) += h;
               G(IQ + 3 * j + a, 3 * j + b) -= h;
               G(IQ + 3 * j + a, 3 * i + b) += h;
            }
      }
#undef G
   return 0;
}

/* Four rings of particles at rest; lambda from the acceleration constraint (Test Set). */
static void fekete_initial(void *ctx, double *y0, double *ydot0)
{
   static const struct { int n; double shift, beta; } ring[4] = {
      {3, 1.0 / 13.0, 3.0 / 8.0}, {7, 1.0 / 29.0, 1.0 / 8.0},
      {6, 1.0 / 7.0, -2.0 / 15.0}, {4, 1.0 / 17.0, -3.0 / 10.0}};
   int i = 0;
   (void)ctx;
   for (int k = 0; k < NEQ; k++) y0[k] = 0.0;
   for (int m = 0; m < 4; m++)
      for (int k = 1; k <= ring[m].n; k++, i++) {
         const int kk = m == 3 ? k - 1 : k;   /* the last ring starts at 0 */
         const double a = 2.0 * PI * kk / ring[m].n + PI * ring[m].shift;
         const double b = PI * ring[m].beta;
         y0[3 * i] = cos(a) * cos(b);
         y0[3 * i + 1] = sin(a) * cos(b);
         y0[3 * i + 2] = sin(b);
      }
   fekete_f(y0, ydot0);
   for (i = 0; i < NP; i++) {
      double s = 0.0;
      for (int c = 0; c < 3; c++) s += y0[3 * i + c] * ydot0[IQ + 3 * i + c];
      y0[IL + i] = -0.5 * s;
   }
   fekete_f(y0, ydot0);
   for (i = IL; i < NEQ; i++) ydot0[i] = 0.0;
}

static void fekete_algebraic(void *ctx, int *alg)
{
   (void)ctx;
   for (int i = 0; i < NEQ; i++) alg[i] = i >= IL;
}

static int fekete_reference(void *ctx, double *yref)
{
   static const double ref[NEQ] = {
      -0.4070263380333202e+00, 0.3463758772791802e+00, 0.8451942450030429e+00,
      0.7752934752521549e-01, -0.2628662719972299e+00, 0.9617122871829146e+00,
      0.7100577833343567e+00, 0.1212948055586120e+00, 0.6936177005172217e+00,
      0.2348267744557627e+00, 0.7449277976923311e+00, 0.6244509285956391e+00,
      -0.4341114738782885e+00, 0.8785430442262876e+00, 0.1992720444237660e+00,
      -0.9515059600312596e+00, 0.2203508762787005e+00, 0.2146669498274008e+00,
      -0.6385191643609878e+00, -0.4310833259390688e+00, 0.6375425027722121e+00,
      -0.1464175087914336e+00, -0.9380871635228862e+00, 0.3139337298744690e+00,
      0.5666974065069942e+00, -0.6739221885076542e+00, 0.4740073135462156e+00,
      0.9843259538440293e+00, -0.1696995357819996e+00, -0.4800504290609090e-01,
      0.1464175087914331e+00, 0.9380871635228875e+00, -0.3139337298744656e+00,
      -0.7092757549979014e+00, 0.5264062637139616e+00, -0.4688542938854929e+00,
      -0.8665731819284478e+00, -0.4813878059756024e+00, -0.1315929352982178e+00,
      -0.2347897778700538e+00, -0.8594340408013130e+00, -0.4541441287957579e+00,
      0.5530976940074118e+00, -0.7674370265615124e+00, -0.3242273140037833e+00,
      0.7711050969896927e+00, 0.6357041816577034e+00, 0.3573685519777001e-01,
      0.7103951209379591e+00, 0.2403570431280519e+00, -0.6614886725910596e+00,
      -0.3038208738735660e-01, 0.4501923293640461e+00, -0.8924145871442046e+00,
      -0.5772996158107093e+00, -0.1766763414971813e+00, -0.7971892020969544e+00,
      0.2414481766969039e+00, -0.3416456818373135e+00, -0.9082846503446250e+00,
      0.2409619682166627e-15, -0.1139818460497816e-15, 0.1627536276556335e-15,
      0.1745651819597609e-15, -0.1914278710633076e-15, -0.6639600671806291e-16,
      0.1708576733899083e-15, -0.2277602521390053e-15, -0.1350782790950654e-15,
      0.2411941341109454e-15, -0.1438238671800488e-15, 0.8087033550666644e-16,
      0.1618239105233347e-15, 0.1837556152070701e-16, 0.2715177369929503e-15,
      0.7930078658689191e-16, 0.7482020588342764e-16, 0.2746974939098084e-15,
      0.8849338913035911e-16, -0.5940734725324115e-16, 0.4845984056889910e-16,
      -0.3728835248155620e-16, -0.4600332954062859e-16, -0.1548568884846698e-15,
      0.2507541692375411e-16, -0.1560155223230823e-15, -0.2517946296860555e-15,
      -0.3739779361502470e-16, -0.1381663620885020e-15, -0.2784051540342329e-15,
      0.6624397102887671e-16, 0.4226207488883120e-16, 0.1571821772296610e-15,
      -0.4112243677286995e-16, 0.1939960344265876e-15, 0.2800184977692136e-15,
      -0.9189023375328813e-16, 0.1392943179389155e-15, 0.9556003995587458e-16,
      -0.2234188557495892e-15, 0.1276804778190781e-15, -0.1261196211463950e-15,
      -0.1887754149742397e-15, -0.2140788698695373e-16, -0.2713591291421657e-15,
      0.1107887633060814e-15, -0.1318443715631340e-15, -0.4521275683078691e-16,
      -0.1277688851278605e-15, 0.4850914012115388e-16, -0.1195891666741192e-15,
      -0.1569641653843750e-15, 0.1856239009452638e-15, 0.9898466095646496e-16,
      -0.2068030800303723e-15, 0.2451470336752085e-15, 0.9542986459336358e-16,
      -0.2456074075580993e-15, 0.1532475480661800e-15, -0.1229326332276474e-15,
      -0.4750000000000000e+01, -0.4750000000000001e+01, -0.4750000000000000e+01,
      -0.4750000000000000e+01, -0.4750000000000000e+01, -0.4750000000000000e+01,
      -0.4750000000000000e+01, -0.4750000000000000e+01, -0.4750000000000000e+01,
      -0.4750000000000000e+01, -0.4750000000000001e+01, -0.4750000000000001e+01,
      -0.4750000000000000e+01, -0.4750000000000000e+01, -0.4750000000000000e+01,
      -0.4750000000000000e+01, -0.4749999999999999e+01, -0.4750000000000000e+01,
      -0.4750000000000000e+01, -0.4750000000000000e+01, -0.3537526598492654e-19,
      0.2338193888161182e-18, -0.3267771993164953e-18, 0.2915679914072042e-18,
      0.1965183195887647e-18, -0.6224992924096233e-19, -0.1715878416756298e-18,
      -0.2704741705248803e-18, 0.3008700893194513e-18, -0.2703121624910402e-18,
      0.4243755291982164e-18, 0.2862063003949612e-18, 0.1222125408406218e-19,
      -0.4958862706817728e-18, -0.7070673036251212e-18, -0.4454983024194383e-18,
      -0.1125384872521777e-18, 0.1512898724592511e-18, -0.6163704221424137e-19,
      0.6255426995473074e-19};
   (void)ctx;
   for (int i = 0; i < NEQ; i++) yref[i] = ref[i];
   return 0;
}

const bench_problem bench_problem_fekete = {
   .name = "fekete",
   .description = "elliptic Fekete points, index-2 DAE, 160 equations (Test Set FEKETE)",
   .neq = NEQ,
   .index = 2,
   .t0 = 0.0,
   .tend = 1000.0,
   .initial = fekete_initial,
   .algebraic = fekete_algebraic,
   .exclude_algebraic = 1,
   .res = fekete_res,
   .jac = fekete_jac,
   .ml = -1,
   .mu = -1,
   .reference = fekete_reference,
};
