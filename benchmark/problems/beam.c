/* Beam: motion of an inextensible elastic beam clamped at one end, ODE of dimension 80
 * with eigenvalues of large imaginary part.
 *
 * Source: Test Set for IVP Solvers (INdAM-Bari), problem BEAM,
 *   https://archimede.uniba.it/~testset/report/beam.pdf
 *   https://archimede.uniba.it/~testset/src/problems/beam.f  (equations, reference)
 * y = (theta, theta') with the angles theta_1..theta_40 of the segments. The Test Set
 * form is y' = f(t, y) (beam_rhs.inc); here G = y' - f(t, y). t in [0, 5]. The load at
 * the free end acts for t <= pi, where f is continuous.
 * Jacobian: complex-step method (complex_step.h).
 * Reference at t = 5: Test Set solut(), RADAU (rtol = atol = h0 = 1.1e-18).
 */
#include "bench_problem.h"

#include <stddef.h>

#include "complex_step.h"

#define N 40            /* segments */
#define NEQ (2 * N)

static const double PI = 3.14159265358979324;

#define NAME(x) x
#define SCALAR double
#include "beam_rhs.inc"
#undef NAME
#undef SCALAR
#define NAME(x) x##_c
#define SCALAR double complex
#include "beam_rhs.inc"
#undef NAME
#undef SCALAR

static int beam_res(void *ctx, double t, const double *y, const double *ydot, double *r)
{
   double f[NEQ];
   (void)ctx;
   beam_f(t, y, f);
   for (int i = 0; i < NEQ; i++) r[i] = ydot[i] - f[i];
   return 0;
}

/* J = -df/dy + cj I, dense column-major. */
static int beam_jac(void *ctx, double t, const double *y, const double *ydot, double cj,
                    double *J)
{
   double complex z[NEQ], f[NEQ];
   (void)ctx; (void)ydot;
   for (int j = 0; j < NEQ; j++) {
      cs_perturb(NEQ, y, j, z);
      beam_f_c(t, z, f);
      cs_column(NEQ, f, -1.0, J + j * NEQ);
      J[j + j * NEQ] += cj;
   }
   return 0;
}

static void beam_initial(void *ctx, double *y0, double *ydot0)
{
   (void)ctx;
   for (int i = 0; i < NEQ; i++) y0[i] = 0.0;
   beam_f(0.0, y0, ydot0);
}

static int beam_reference(void *ctx, double *yref)
{
   static const double ref[NEQ] = {
      -0.5792366591285007e-02, -0.1695298550721735e-01, -0.2769103312973094e-01,
      -0.3800815655879158e-01, -0.4790616859743763e-01, -0.5738710435274594e-01,
      -0.6645327313454617e-01, -0.7510730581979037e-01, -0.8335219765414992e-01,
      -0.9119134654647947e-01, -0.9862858700132091e-01, -0.1056682200378002e+00,
      -0.1123150395409595e+00, -0.1185743552727245e+00, -0.1244520128755561e+00,
      -0.1299544113264161e+00, -0.1350885180610398e+00, -0.1398618819194422e+00,
      -0.1442826441015242e+00, -0.1483595472463012e+00, -0.1521019429001447e+00,
      -0.1555197978061129e+00, -0.1586236993420229e+00, -0.1614248603702127e+00,
      -0.1639351238193223e+00, -0.1661669673440852e+00, -0.1681335081778558e+00,
      -0.1698485080602243e+00, -0.1713263782440888e+00, -0.1725821847462537e+00,
      -0.1736316537975654e+00, -0.1744911773840049e+00, -0.1751778187863392e+00,
      -0.1757093178712902e+00, -0.1761040960228576e+00, -0.1763812607175549e+00,
      -0.1765606097564671e+00, -0.1766626352260565e+00, -0.1767085270807460e+00,
      -0.1767201761075488e+00, 0.3747362681329794e-01, 0.1099117880217593e+00,
      0.1798360474312799e+00, 0.2472427305442391e+00, 0.3121293820596567e+00,
      0.3744947377019500e+00, 0.4343386073492798e+00, 0.4916620354601748e+00,
      0.5464677854586807e+00, 0.5987609702624270e+00, 0.6485493611110740e+00,
      0.6958435169132503e+00, 0.7406572668520808e+00, 0.7830081747813241e+00,
      0.8229176659201515e+00, 0.8604110305190560e+00, 0.8955175502377805e+00,
      0.9282708263127953e+00, 0.9587089334522034e+00, 0.9868747821728363e+00,
      0.1012816579961883e+01, 0.1036587736679858e+01, 0.1058246826481355e+01,
      0.1077857811433353e+01, 0.1095490222005369e+01, 0.1111219164294898e+01,
      0.1125125269286501e+01, 0.1137294526609229e+01, 0.1147818025153607e+01,
      0.1156792132004482e+01, 0.1164318845130183e+01, 0.1170505992596124e+01,
      0.1175467424299550e+01, 0.1179323003228859e+01, 0.1182198586299667e+01,
      0.1184226111223146e+01, 0.1185543909805575e+01, 0.1186297084203716e+01,
      0.1186637618908127e+01, 0.1186724615113034e+01};
   (void)ctx;
   for (int i = 0; i < NEQ; i++) yref[i] = ref[i];
   return 0;
}

const bench_problem bench_problem_beam = {
   .name = "beam",
   .description = "elastic beam, oscillatory ODE, 80 equations (Test Set BEAM)",
   .neq = NEQ,
   .index = 0,
   .t0 = 0.0,
   .tend = 5.0,
   .initial = beam_initial,
   .res = beam_res,
   .jac = beam_jac,
   .ml = -1,
   .mu = -1,
   .reference = beam_reference,
};
