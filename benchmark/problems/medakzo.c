/* Medical Akzo Nobel problem: penetration of radio-labeled antibodies into a tissue, a
 * reaction-diffusion problem in one space dimension; stiff ODE of dimension 400 = 2 N.
 *
 * Source: Test Set for IVP Solvers (INdAM-Bari), problem MEDAKZO,
 *   https://archimede.uniba.it/~testset/report/medakzo.pdf
 *   https://archimede.uniba.it/~testset/src/problems/medakzo.f  (equations, reference)
 * Method of lines on zeta_j = j/N, j = 1..N, with u = y[2 (j-1)], v = y[2 (j-1) + 1]:
 *    u_j' = beta_j (u_(j-1) - 2 u_j + u_(j+1)) N^2 + alpha_j (u_(j+1) - u_(j-1)) N/2
 *           - k u_j v_j,          v_j' = -k u_j v_j,
 *    alpha = 2 (zeta-1)^3/c^2,    beta = (zeta-1)^4/c^2,
 * u_0 = phi(t), and no transport at j = N, where alpha = beta = 0. t in [0, 20].
 * Here G = y' - f(t, y); its iteration matrix is banded with ml = mu = 2.
 *
 * phi = 2 for t <= 5 and 0 afterwards. The Test Set driver restarts the integration at
 * the discontinuity t = 5; this benchmark integrates across it.
 *
 * Reference at t = 20: Test Set solut() (rtol = atol = 1e-10). Its values below 1e-20 are
 * replaced by 0: they are rounding noise at that tolerance.
 */
#include "bench_problem.h"

#include <stddef.h>

#define N 200           /* grid points */
#define NEQ (2 * N)

static const double K = 100.0, C = 4.0;

/* Coefficients of u_(j-1), u_j, u_(j+1) in the transport terms at grid point j = 1..N. */
static void stencil(int j, double *lo, double *di, double *up)
{
   const double z = (double)j / N - 1.0;
   const double alpha = 2.0 * z * z * z / (C * C), beta = z * z * z * z / (C * C);
   const double diff = beta * N * N, conv = 0.5 * alpha * N;
   *lo = diff - conv;
   *di = -2.0 * diff;
   *up = diff + conv;
}

static void medakzo_f(double t, const double *y, double *f)
{
   for (int j = 1; j <= N; j++) {
      const int i = 2 * (j - 1);
      const double left = j > 1 ? y[i - 2] : (t <= 5.0 ? 2.0 : 0.0);
      const double right = j < N ? y[i + 2] : 0.0;
      const double react = K * y[i] * y[i + 1];
      double lo, di, up;
      stencil(j, &lo, &di, &up);
      f[i] = lo * left + di * y[i] + up * right - react;
      f[i + 1] = -react;
   }
}

static int medakzo_res(void *ctx, double t, const double *y, const double *ydot,
                       double *r)
{
   double f[NEQ];
   (void)ctx;
   medakzo_f(t, y, f);
   for (int i = 0; i < NEQ; i++) r[i] = ydot[i] - f[i];
   return 0;
}

/* J = -df/dy + cj I in band storage: ml = mu = 2, ld = 5, J(i,j) = J[(i-j+2) + 5j]. */
static int medakzo_jac(void *ctx, double t, const double *y, const double *ydot,
                       double cj, double *J)
{
   (void)ctx; (void)t; (void)ydot;
#define G(i, j) J[((i) - (j) + 2) + 5 * (j)]
   for (int j = 1; j <= N; j++) {
      const int i = 2 * (j - 1);
      double lo, di, up;
      stencil(j, &lo, &di, &up);
      if (j > 1) G(i, i - 2) = -lo;
      if (j < N) G(i, i + 2) = -up;
      G(i, i) = cj - di + K * y[i + 1];
      G(i, i + 1) = K * y[i];
      G(i + 1, i) = K * y[i + 1];
      G(i + 1, i + 1) = cj + K * y[i];
   }
#undef G
   return 0;
}

static void medakzo_initial(void *ctx, double *y0, double *ydot0)
{
   (void)ctx;
   for (int i = 0; i < NEQ; i++) y0[i] = i % 2;   /* u = 0, v = 1 */
   medakzo_f(0.0, y0, ydot0);
}

static int medakzo_reference(void *ctx, double *yref)
{
   /* u_1 .. u_134; the rest is 0 */
   static const double uref[] = {
      0.5113983840919909e-5, 0.1027858770570419e-4, 0.1549349862635799e-4,
      0.2075835344757462e-4, 0.2607273610116854e-4, 0.3143617475695002e-4,
      0.3684813884509626e-4, 0.4230803594492533e-4, 0.4781520853483223e-4,
      0.5336893059800053e-4, 0.5896840407836044e-4, 0.6461275518112516e-4,
      0.7030103051210320e-4, 0.7603219304985662e-4, 0.8180511794465543e-4,
      0.8761858813806752e-4, 0.9347128979692480e-4, 0.9936180755532036e-4,
      0.1052886195582220e-3, 0.1112500923002360e-3, 0.1172444752530255e-3,
      0.1232698952748828e-3, 0.1293243507959787e-3, 0.1354057057728661e-3,
      0.1415116834059119e-3, 0.1476398596134615e-3, 0.1537876562567258e-3,
      0.1599523341096154e-3, 0.1661309855680449e-3, 0.1723205270935920e-3,
      0.1785176913868402e-3, 0.1847190192862588e-3, 0.1909208513890961e-3,
      0.1971193193914910e-3, 0.2033103371458565e-3, 0.2094895914345677e-3,
      0.2156525324601176e-3, 0.2217943640531935e-3, 0.2279100336016016e-3,
      0.2339942217046434e-3, 0.2400413315594459e-3, 0.2460454780878912e-3,
      0.2520004768152150e-3, 0.2578998325140575e-3, 0.2637367276308081e-3,
      0.2695040105145025e-3, 0.2751941834723564e-3, 0.2807993906802854e-3,
      0.2863114059815211e-3, 0.2917216206117258e-3, 0.2970210308948898e-3,
      0.3022002259608294e-3, 0.3072493755423352e-3, 0.3121582179180383e-3,
      0.3169160480759169e-3, 0.3215117061821543e-3, 0.3259335664508512e-3,
      0.3301695265219917e-3, 0.3342069974681551e-3, 0.3380328945648600e-3,
      0.3416336289752354e-3, 0.3449951005170561e-3, 0.3481026916991771e-3,
      0.3509412632351946e-3, 0.3534951512648823e-3, 0.3557481665387581e-3,
      0.3576835958481664e-3, 0.3592842060126915e-3, 0.3605322507686931e-3,
      0.3614094809374544e-3, 0.3618971582890092e-3, 0.3619760735583436e-3,
      0.3616265691144918e-3, 0.3608285668302233e-3, 0.3595616017506735e-3,
      0.3578048622135169e-3, 0.3555372371311931e-3, 0.3527373712073181e-3,
      0.3493837289247301e-3, 0.3454546682115489e-3, 0.3409285247640208e-3,
      0.3357837080804970e-3, 0.3299988103392750e-3, 0.3235527293336597e-3,
      0.3164248067597393e-3, 0.3085949832350532e-3, 0.3000439715082906e-3,
      0.2907534493998412e-3, 0.2807062740884081e-3, 0.2698867194275612e-3,
      0.2582807380350103e-3, 0.2458762499428408e-3, 0.2326634596245027e-3,
      0.2186352032185982e-3, 0.2037873277440060e-3, 0.1881191040379240e-3,
      0.1716336750388461e-3, 0.1543385408702044e-3, 0.1362460820444338e-3,
      0.1173741304462833e-3, 0.9774701310627047e-4, 0.7740788649977313e-4,
      0.5657119003189305e-4, 0.3643334879766658e-4, 0.2003152841880950e-4,
      0.9608297851720770e-5, 0.4215537698495267e-5, 0.1753504402754791e-5,
      0.7048158429518009e-6, 0.2760943506466737e-6, 0.1057554501281432e-6,
      0.3965142250779033e-7, 0.1455273204279008e-7, 0.5226348147846279e-8,
      0.1835610545325733e-8, 0.6301078589385454e-9, 0.2112538351365564e-9,
      0.6912550453447044e-10, 0.2205932132514696e-10, 0.6860095639285670e-11,
      0.2077324462852526e-11, 0.6120038908594393e-12, 0.1752695518797070e-12,
      0.4875001992978682e-13, 0.1315706848908981e-13, 0.3442274192104633e-14,
      0.8721783456154470e-15, 0.2137938962858872e-15, 0.5064735930780995e-16,
      0.1158284928109727e-16, 0.2554350586347124e-17, 0.5425563935887811e-18,
      0.1108623976460997e-18, 0.2176490922739810e-19};
   /* v_94 .. v_135; 0 before, 1 after */
   static const double vref[] = {
      0.1268462422099779e-18, 0.7425015664001834e-16, 0.2886826929895103e-13,
      0.7252477041900172e-11, 0.1143390654212691e-8, 0.1096625145716966e-6,
      0.6190822732534586e-5, 0.1986273404756002e-3, 0.3489773624098464e-2,
      0.3234526094359604e-1, 0.1548747348410801, 0.4026980529594953,
      0.6649744834198490, 0.8409284546320647, 0.9314946676956936,
      0.9720896201631835, 0.9890204872799944, 0.9957930123519514,
      0.9984246531478463, 0.9994229325942358, 0.9997932125999319,
      0.9999275409325039, 0.9999751869380269, 0.9999917015131560,
      0.9999972914302640, 0.9999991378543379, 0.9999997325855174,
      0.9999999192384585, 0.9999999762710279, 0.9999999932230490,
      0.9999999981203191, 0.9999999994941428, 0.9999999998680372,
      0.9999999999666630, 0.9999999999918528, 0.9999999999980759,
      0.9999999999995613, 0.9999999999999036, 0.9999999999999796,
      0.9999999999999958, 0.9999999999999992, 0.9999999999999998};
   const int nu = sizeof uref / sizeof uref[0], nv = sizeof vref / sizeof vref[0];
   (void)ctx;
   for (int j = 0; j < N; j++) {
      yref[2 * j] = j < nu ? uref[j] : 0.0;
      yref[2 * j + 1] = j < 93 ? 0.0 : (j < 93 + nv ? vref[j - 93] : 1.0);
   }
   return 0;
}

const bench_problem bench_problem_medakzo = {
   .name = "medakzo",
   .description = "medical Akzo Nobel, 1D PDE, 400 equations (Test Set MEDAKZO)",
   .neq = NEQ,
   .index = 0,
   .t0 = 0.0,
   .tend = 20.0,
   .initial = medakzo_initial,
   .res = medakzo_res,
   .jac = medakzo_jac,
   .ml = 2,
   .mu = 2,
   .reference = medakzo_reference,
};
