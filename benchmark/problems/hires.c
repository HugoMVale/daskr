/* HIRES: high irradiance responses of photomorphogenesis, stiff ODE of dimension 8.
 *
 * Source: Test Set for IVP Solvers (INdAM-Bari), problem HIRES,
 *   https://archimede.uniba.it/~testset/report/hires.pdf
 *   https://archimede.uniba.it/~testset/src/problems/hires.f  (equations, reference)
 * The Test Set form is y' = f(y); here G = y' - f(y). t in [0, 321.8122].
 * Reference at tend: Test Set solut(), RADAU5 on a Cray C90 in double precision
 * (rtol = atol = h0 = 1.1e-18).
 */
#include "bench_problem.h"

#include <stddef.h>

#define NEQ 8

static const double K1 = 1.71, K2 = 0.43, K3 = 8.32, K4 = 0.69, K5 = 0.035, K6 = 8.32,
                    K7 = 280.0, K8 = 0.69, K9 = 0.69, OKS = 0.0007;

static void hires_f(const double *y, double *f)
{
   const double bind = K7 * y[5] * y[7];
   f[0] = -K1 * y[0] + K2 * y[1] + K6 * y[2] + OKS;
   f[1] = K1 * y[0] - (K2 + K3) * y[1];
   f[2] = -(K1 + K6) * y[2] + K2 * y[3] + K5 * y[4];
   f[3] = K3 * y[1] + K1 * y[2] - (K2 + K4) * y[3];
   f[4] = -(K1 + K5) * y[4] + K2 * (y[5] + y[6]);
   f[5] = -bind + K8 * y[3] + K1 * y[4] - K2 * y[5] + K8 * y[6];
   f[6] = bind - (K2 + K8 + K9) * y[6];
   f[7] = -f[6];
}

static int hires_res(void *ctx, double t, const double *y, const double *ydot, double *r)
{
   double f[NEQ];
   (void)ctx; (void)t;
   hires_f(y, f);
   for (int i = 0; i < NEQ; i++) r[i] = ydot[i] - f[i];
   return 0;
}

/* J = -df/dy + cj I, dense column-major. */
static int hires_jac(void *ctx, double t, const double *y, const double *ydot, double cj,
                     double *J)
{
   (void)ctx; (void)t; (void)ydot;
#define G(i, j) J[(i) + (j) * NEQ]
   G(0, 0) = K1;          G(0, 1) = -K2;        G(0, 2) = -K6;
   G(1, 0) = -K1;         G(1, 1) = K2 + K3;
   G(2, 2) = K1 + K6;     G(2, 3) = -K2;        G(2, 4) = -K5;
   G(3, 1) = -K3;         G(3, 2) = -K1;        G(3, 3) = K2 + K4;
   G(4, 4) = K1 + K5;     G(4, 5) = -K2;        G(4, 6) = -K2;
   G(5, 3) = -K8;         G(5, 4) = -K1;        G(5, 5) = K7 * y[7] + K2;
   G(5, 6) = -K8;         G(5, 7) = K7 * y[5];
   G(6, 5) = -K7 * y[7];  G(6, 6) = K2 + K8 + K9;  G(6, 7) = -K7 * y[5];
   G(7, 5) = K7 * y[7];   G(7, 6) = -(K2 + K8 + K9);  G(7, 7) = K7 * y[5];
   for (int i = 0; i < NEQ; i++) G(i, i) += cj;
#undef G
   return 0;
}

static void hires_initial(void *ctx, double *y0, double *ydot0)
{
   (void)ctx;
   for (int i = 0; i < NEQ; i++) y0[i] = 0.0;
   y0[0] = 1.0;
   y0[7] = 0.0057;
   hires_f(y0, ydot0);
}

static int hires_reference(void *ctx, double *yref)
{
   static const double ref[NEQ] = {
      0.7371312573325668e-3, 0.1442485726316185e-3, 0.5888729740967575e-4,
      0.1175651343283149e-2, 0.2386356198831331e-2, 0.6238968252742796e-2,
      0.2849998395185769e-2, 0.2850001604814231e-2};
   (void)ctx;
   for (int i = 0; i < NEQ; i++) yref[i] = ref[i];
   return 0;
}

const bench_problem bench_problem_hires = {
   .name = "hires",
   .description = "HIRES photomorphogenesis, stiff ODE, 8 equations (Test Set HIRES)",
   .neq = NEQ,
   .index = 0,
   .t0 = 0.0,
   .tend = 321.8122,
   .initial = hires_initial,
   .res = hires_res,
   .jac = hires_jac,
   .ml = -1,
   .mu = -1,
   .reference = hires_reference,
};
