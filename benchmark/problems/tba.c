/* Two-bit adding unit: a circuit of 39 MOSFETs, index-1 DAE of dimension 350.
 *
 * Source: Test Set for IVP Solvers (INdAM-Bari), problem TBA,
 *   https://archimede.uniba.it/~testset/report/tba.pdf
 *   https://archimede.uniba.it/~testset/src/problems/tba.f  (equations, reference)
 * The circuit adds two two-bit numbers and a carry bit. Charge-oriented form, with the
 * 175 charges q = y[0..174] and the 175 node potentials x = y[175..349]:
 *    q' = f(t, x),   0 = q - g(x);   here G = (q' - f(t, x), g(x) - q).
 * t in [0, 320].
 * f and g are assembled from the list of transistors below (mosfet.h). Output signals:
 * x49 (sum, bit 0), x130 (sum, bit 1), x148 (carry, inverted), i.e. y224, y305, y323.
 *
 * The five input signals are trapezoidal pulses; f is discontinuous (their derivatives
 * jump) at multiples of 5. The Test Set driver restarts the integration there; this
 * benchmark integrates across.
 *
 * Objects in this file: tba (corrected charge function, works at all tolerances) and
 * tba_raw (charge function of the Test Set source, literally).
 *
 * WHY tba_raw FAILS below rtol = atol = 1e-5 (with daskr, ddaskr and IDA): in the Test
 * Set routine DNOR the charge of node n+12 of a NOR gate with first node n is
 *    C(x[n+12] - x[n+4]) (x[n+12] - x[n+14]),
 * where C is the capacitance of the drain junction, whose other side is node n+4 (as in
 * the gates of the other types, and as in the term that this junction adds to node n+4).
 * Node n+14 belongs to the next gate. With this index dq/dx of the node is not of one
 * sign: C (1 + (x[n+12] - x[n+14])/(2 (0.87 - x[n+12] + x[n+4]))) is -0.024 cbd for
 * x[n+12] = -2.5, x[n+4] = 0.2, x[n+14] = 4.99. The DAE is singular where it vanishes,
 * and x93 (third NOR gate) then oscillates with amplitudes of 30 V and steps of 1e-7.
 * With large tolerances the solvers step across. tba uses x[n+4] in both places.
 * The error affects the charges of these three nodes; the output signals of tba and of
 * the Test Set reference agree to 6 digits, which is the accuracy of the reference.
 *
 * Kept as in the Test Set in both: the charge of a junction to the supply is C(x - vdd) x
 * instead of C(x - vdd) (x - vdd).
 *
 * Initial values: potentials x0 of the Test Set, q0 = g(x0). The Test Set sets y'(0) = 0;
 * here q'(0) = f(0, x0), which is 0 up to the rounding of x0.
 * Reference at t = 320: Test Set solut(), computed with RADAU5 at rtol = atol = 1e-5
 * only, so that mescd cannot exceed about 5. Values of 1e-61 are replaced by 0. For tba
 * the charges of the three nodes above are recomputed from the reference potentials.
 */
#include "bench_problem.h"

#include <stddef.h>

#include "mosfet.h"

#define NX 175
#define NEQ (2 * NX)

/* The time axis is scaled by 1e4 and the pulses by a stiffness factor 5 (Test Set). */
#define CTIME 1.0e4
#define STIFF 5.0
#define BETA(b) ((b) * CTIME * STIFF), ((b) * CTIME * STIFF)

static const double COUT = 2.0e-4 * CTIME;   /* load of the three output nodes */

static const mos_type types[4] = {
   {-2.43, 0.2, 1.28, BETA(53.5e-6)},        /* depletion */
   {0.2, 0.035, 1.01, BETA(4 * 43.7e-6)},    /* enhancement */
   {0.2, 0.035, 1.01, BETA(8 * 43.7e-6)},    /* enhancement, two in series */
   {0.2, 0.035, 1.01, BETA(12 * 43.7e-6)}};  /* enhancement, three in series */

static const mos_params par = {
   40.0 / (CTIME * STIFF), 40.0 / (CTIME * STIFF), 100.0 / (CTIME * STIFF),
   100.0 / (CTIME * STIFF), 0.6e-4 * CTIME, 0.6e-4 * CTIME, 2.4e-5 * CTIME,
   0.02, 1.0e-15 * CTIME * STIFF, 25.85, 5.0, -2.5, types};

/* Input signals: complements of the bits a0, b0, a1, b1, and the carry. */
enum { A0 = INPUT(0), B0 = INPUT(1), A1 = INPUT(2), B1 = INPUT(3), CIN = INPUT(4) };
#define NIN 5

/* Gates with first node n; the output is node n + 4. */
#define LOAD(n) {(n), (n) + 4, SUPPLY, (n) + 4, 0}
/* not (u1 or u2) */
#define NOR(n, u1, u2) LOAD(n), \
   {(n) + 5, GROUND, (n) + 4, u1, 1}, {(n) + 9, GROUND, (n) + 4, u2, 1}
/* not (u1 or (u2 and u3)) */
#define ANDOI(n, u1, u2, u3) LOAD(n), {(n) + 5, GROUND, (n) + 4, u1, 1}, \
   {(n) + 9, (n) + 13, (n) + 4, u2, 2}, {(n) + 14, GROUND, (n) + 13, u3, 2}
/* not (u1 and u2) */
#define NAND(n, u1, u2) LOAD(n), \
   {(n) + 5, (n) + 9, (n) + 4, u1, 2}, {(n) + 10, GROUND, (n) + 9, u2, 2}
/* not (u1 and (u2 or u3)) */
#define ORANI(n, u1, u2, u3) NAND(n, u1, u2), {(n) + 14, GROUND, (n) + 9, u3, 2}

static const mos_device dev[] = {
   NOR(1, A0, B0),
   ANDOI(14, 5, B0, A0),
   NOR(32, 18, CIN),
   ANDOI(45, 36, CIN, 18),       /* output 49: sum, bit 0 */
   ANDOI(63, 5, CIN, 18),
   NOR(81, A1, B1),
   ANDOI(94, 85, B1, A1),
   NAND(112, 67, 98),
   ORANI(126, 116, 67, 98),      /* output 130: sum, bit 1 */
   ANDOI(144, 85, 5, 98),        /* output 148: carry (inverted), with three more */
   {162, 166, 148, 98, 3},       /* transistors in series to ground */
   {167, 171, 166, 18, 3},
   {172, GROUND, 171, CIN, 3}};
#define ND ((int)(sizeof dev / sizeof dev[0]))

/* Pulse between 0 and 5 V: low for `half` - 5, high for `half`, slopes of length 5;
   `delay` is the start of the rise. */
static void pulse(double t, double delay, double half, double *v, double *vd)
{
   const double tau = fmod(t, 2.0 * (half + 5.0));
   const double down = delay + 5.0 + half;
   *v = *vd = 0.0;
   if (tau > down + 5.0) return;
   if (tau > down) { *v = down + 5.0 - tau; *vd = -1.0; return; }
   if (tau > delay + 5.0) { *v = 5.0; return; }
   if (tau > delay) { *v = tau - delay; *vd = 1.0; }
}

static void inputs(double t, double *v, double *vd)
{
   pulse(t, 0.0, 5.0, &v[0], &vd[0]);
   pulse(t, 10.0, 15.0, &v[1], &vd[1]);
   pulse(t, 30.0, 35.0, &v[2], &vd[2]);
   pulse(t, 70.0, 75.0, &v[3], &vd[3]);
   pulse(t, 150.0, 155.0, &v[4], &vd[4]);
}

/* Nodes with the wrong index in the Test Set (see above): n + 12 for the NOR gates. */
static const int nor_node[3] = {13, 44, 93};

/* Charges: g = g(x) if g is not NULL; A += dg/dx if A is not NULL. raw: charge function
 * of
   the Test Set. */
static void charge(int raw, const double *x, double *g, double *A, int ld)
{
   static const int out[3] = {49, 130, 148};
   if (g) for (int i = 0; i < NX; i++) g[i] = 0.0;
   for (int k = 0; k < ND; k++)
      for (int e = 0; e < 4; e++) {
         /* e = 0, 1: gate capacitances; e = 2, 3: source and drain junctions */
         const int n = dev[k].n + e;
         const int m = e < 2 ? dev[k].gate : (e == 2 ? dev[k].source : dev[k].drain);
         const double xm = m >= 1 ? x[m - 1] : 0.0, dx = x[n - 1] - xm;
         double c = e == 0 ? par.cgs : par.cgd, dc = 0.0;
         if (e >= 2) c = mos_capacitance(&par, m == SUPPLY ? dx - par.vdd : dx, &dc);
         if (g) {
            g[n - 1] += c * dx;
            if (m >= 1) g[m - 1] -= c * dx;
         }
         if (A) {
            const double a = c + dc * dx;
            mos_add(A, ld, n, n, a);
            mos_add(A, ld, n, m, -a);
            mos_add(A, ld, m, n, -a);
            mos_add(A, ld, m, m, a);
         }
      }
   for (int k = 0; k < 3; k++) {
      if (g) g[out[k] - 1] += COUT * x[out[k] - 1];
      if (A) mos_add(A, ld, out[k], out[k], COUT);
   }
   /* x[n+14] in place of x[n+4] */
   for (int k = 0; raw && k < 3; k++) {
      const int n = nor_node[k], m = n - 8, w = n + 2;
      double dc;
      const double c = mos_capacitance(&par, x[n - 1] - x[m - 1], &dc);
      const double dx = x[m - 1] - x[w - 1];
      if (g) g[n - 1] += c * dx;
      if (A) {
         mos_add(A, ld, n, n, dc * dx);
         mos_add(A, ld, n, m, c - dc * dx);
         mos_add(A, ld, n, w, -c);
      }
   }
}

static int tba_f(double t, const double *x, double *f)
{
   double v[NIN], vd[NIN];
   inputs(t, v, vd);
   for (int i = 0; i < NX; i++) f[i] = 0.0;
   return mos_currents(&par, dev, ND, x, v, vd, f, NULL, 0, 0.0);
}

static int residual(int raw, double t, const double *y, const double *ydot, double *r)
{
   const double *x = y + NX;
   double f[NX], g[NX];
   if (tba_f(t, x, f) != 0) return 1;
   charge(raw, x, g, NULL, 0);
   for (int i = 0; i < NX; i++) {
      r[i] = ydot[i] - f[i];
      r[i + NX] = g[i] - y[i];
   }
   return 0;
}

/* J = [cj I, -df/dx; -I, dg/dx], dense column-major. */
static int jacobian(int raw, double t, const double *y, double cj, double *J)
{
   const double *x = y + NX;
   double *right = J + (size_t)NX * NEQ;   /* columns of x */
   double v[NIN], vd[NIN];
   inputs(t, v, vd);
   if (mos_currents(&par, dev, ND, x, v, vd, NULL, right, NEQ, -1.0) != 0) return 1;
   charge(raw, x, NULL, right + NX, NEQ);
   for (int i = 0; i < NX; i++) {
      J[i + (size_t)i * NEQ] = cj;
      J[i + NX + (size_t)i * NEQ] = -1.0;
   }
   return 0;
}

static int tba_res(void *ctx, double t, const double *y, const double *ydot, double *r)
{
   (void)ctx;
   return residual(0, t, y, ydot, r);
}

static int tba_raw_res(void *ctx, double t, const double *y, const double *ydot,
                       double *r)
{
   (void)ctx;
   return residual(1, t, y, ydot, r);
}

static int tba_jac(void *ctx, double t, const double *y, const double *ydot, double cj,
                   double *J)
{
   (void)ctx; (void)ydot;
   return jacobian(0, t, y, cj, J);
}

static int tba_raw_jac(void *ctx, double t, const double *y, const double *ydot,
                       double cj, double *J)
{
   (void)ctx; (void)ydot;
   return jacobian(1, t, y, cj, J);
}

static void initial(int raw, double *y0, double *ydot0)
{
   static const double x0[NX] = {
      4.999999999996544, 4.99999999999997, -2.499999999999975, -2.499999999999975,
      4.999999999996514, 0.0, 4.999999999996514, -2.499999999999991,
      -2.499999999999975, 0.0, 4.999999999996514, -2.499999999999991,
      -2.499999999999975, 0.215858486765796, 4.988182208251953, -2.49999999999999,
      -2.499999999999975, 0.204040695017748, 0.011817791748026, 0.192222903269723,
      -2.499999999999991, -2.49999999999999, -0.228160951881239, 0.204040695017748,
      -2.499999999999992, -2.49999999999999, -0.228160951881241, 0.0,
      -0.228160951881239, -2.499999999999991, -2.499999999999992, 4.999999999996547,
      4.99999999999997, -2.499999999999975, -2.499999999999975, 4.999999999996517,
      0.0, 4.999999999996517, -2.499999999999991, -2.499999999999975,
      0.0, 4.999999999996517, -2.499999999999991, -2.499999999999975,
      0.215858484247529, 4.988182208251953, -2.49999999999999, -2.499999999999975,
      0.204040692499482, 0.011817791748035, 0.192222900751447, -2.499999999999991,
      -2.49999999999999, -0.026041071738432, 0.204040692499482, -2.499999999999992,
      -2.49999999999999, -0.026041071738434, 0.0, -0.026041071738432,
      -2.499999999999991, -2.499999999999992, 0.215858484880918, 4.988182208251953,
      -2.49999999999999, -2.499999999999975, 0.20404069313287, 0.011817791748026,
      0.192222901384845, -2.499999999999991, -2.49999999999999, -0.026041071737961,
      0.20404069313287, -2.499999999999992, -2.49999999999999, -0.026041071737963,
      0.0, -0.026041071737961, -2.499999999999991, -2.499999999999992,
      4.999999999996546, 4.99999999999997, -2.499999999999975, -2.499999999999975,
      4.999999999996516, 0.0, 4.999999999996516, -2.499999999999991,
      -2.499999999999975, 0.0, 4.999999999996516, -2.499999999999991,
      -2.499999999999975, 0.215858481060569, 4.988182208251953, -2.49999999999999,
      -2.499999999999975, 0.204040689312522, 0.011817791748023, 0.192222897564498,
      -2.499999999999991, -2.49999999999999, 4.734672533390068, 0.204040689312522,
      -2.499999999999977, -2.49999999999999, 4.734672533390062, 0.0,
      4.734672533390068, -2.499999999999991, -2.499999999999977, 4.99999999999687,
      4.999999999999972, -2.499999999999975, -2.499999999999975, 4.999999999996843,
      -0.025968303070038, 4.999999999996843, -2.499999999999992, -2.499999999999975,
      -0.02596830307004, 0.0, -0.025968303070038, -2.499999999999991,
      -2.499999999999992, 4.999999999997699, 4.99999999999998, -2.499999999999975,
      -2.499999999999975, 4.999999999997678, 4.744923533081106, 4.999999999997678,
      -2.499999999999977, -2.499999999999975, 4.744923533081098, 0.0,
      4.744923533081106, -2.499999999999991, -2.499999999999977, 0.0,
      4.744923533081106, -2.499999999999991, -2.499999999999977, 0.215858484844162,
      4.988182208251953, -2.49999999999999, -2.499999999999975, 0.204040693096114,
      0.011817791748023, 0.192222901348091, -2.499999999999991, -2.49999999999999,
      0.204040693096045, 0.204040693096107, -2.49999999999999, -2.49999999999999,
      0.204040693096037, 0.0, 0.204040693096037, -2.499999999999991,
      -2.49999999999999, -0.026017361873565, 0.204040693096114, -2.499999999999992,
      -2.49999999999999, -0.026017361873568, -0.026017590106916, -0.026017361873565,
      -2.499999999999992, -2.499999999999992, -0.026017590106918, 0.0,
      -0.026017590106916, -2.499999999999991, -2.499999999999992};
   for (int i = 0; i < NX; i++) y0[i + NX] = x0[i];
   charge(raw, x0, y0, NULL, 0);
   (void)tba_f(0.0, x0, ydot0);
   for (int i = NX; i < NEQ; i++) ydot0[i] = 0.0;
}

static void tba_initial(void *ctx, double *y0, double *ydot0)
{
   (void)ctx;
   initial(0, y0, ydot0);
}

static void tba_raw_initial(void *ctx, double *y0, double *ydot0)
{
   (void)ctx;
   initial(1, y0, ydot0);
}

static void tba_algebraic(void *ctx, int *alg)
{
   (void)ctx;
   for (int i = 0; i < NEQ; i++) alg[i] = i >= NX;
}

static int tba_raw_reference(void *ctx, double *yref)
{
   static const double ref[NEQ] = {
      0.5329676348348893e-05, 0.6083199215822746e-03, -0.5802788414936773e+00,
      -0.1934408303298687e+00, 0.1924683208304517e+02, 0.0,
      0.2999386350402069e+01, -0.3048568278060051e+00, -0.5802788414936773e+00,
      0.0, 0.2999386350402069e+01, -0.3048568278060051e+00,
      -0.5794434527225972e+00, 0.7090602915275927e-02, 0.2870386839346849e+01,
      -0.3201995162025645e+00, -0.1934408303298687e+00, -0.3831797456449475e+01,
      -0.2992291455828521e+01, -0.2883958687237743e+01, -0.3048568278060051e+00,
      -0.3201995162025645e+00, -0.1408045046739925e+00, 0.1225221993879181e+00,
      -0.2863915327854759e+00, -0.3201995162025645e+00, 0.5727830655709517e+00,
      -0.3568994249538271e-06, -0.1408045061245250e+00, -0.3048568278060051e+00,
      -0.2863915327854759e+00, 0.1046493633015554e-06, 0.1194233059399546e-04,
      -0.5803216340894781e+00, -0.1934408303298687e+00, 0.7618503612049611e+01,
      -0.1225225577378757e+00, 0.2877465395282166e+01, -0.3048568278060051e+00,
      -0.5803216340894781e+00, 0.0, 0.2999987953020043e+01,
      -0.3048568278060051e+00, -0.5794087680278276e+00, 0.7090674536833933e-02,
      0.2870484175935613e+01, -0.3201875688249403e+00, -0.1934408303298687e+00,
      -0.1508928314544720e+01, -0.2992897263001197e+01, -0.2884653493511335e+01,
      -0.3048568278060051e+00, -0.3201875688249403e+00, -0.2207815941707912e-01,
      0.1224251495275525e+00, -0.3020231631441768e+00, -0.3201875688249403e+00,
      0.6040463262883536e+00, -0.1225235639587947e+00, -0.1445997109340358e+00,
      -0.3048568278060051e+00, -0.3020231631441768e+00, 0.7090617704627438e-02,
      0.2870406940405611e+01, -0.3201970487035549e+00, -0.1934408303298687e+00,
      -0.7839517558869167e+01, -0.2992292602180288e+01, -0.2883977656734086e+01,
      -0.3048568278060051e+00, -0.3201970487035549e+00, -0.2207815941706669e-01,
      0.1225024418897568e+00, -0.3020231631441784e+00, -0.3201970487035548e+00,
      0.6040463262883567e+00, -0.1225235639587947e+00, -0.1445997109340232e+00,
      -0.3048568278060051e+00, -0.3020231631441784e+00, 0.2827557455215537e-06,
      0.3226083665770413e-04, -0.5803201765692529e+00, -0.1934408303298687e+00,
      0.1349596894124011e+02, 0.0, 0.2999967456407596e+01,
      -0.3048568278060051e+00, -0.5803201765692529e+00, 0.0,
      0.2999967456407596e+01, -0.3048568278060051e+00, -0.5794099530682210e+00,
      0.7090627069218701e-02, 0.2870419659132725e+01, -0.3201954889813194e+00,
      -0.1934408303298687e+00, -0.4564991969572258e+01, -0.2992873132356891e+01,
      -0.2884572066660236e+01, -0.3048568278060051e+00, -0.3201954889813193e+00,
      -0.1408098389641259e+00, 0.1224893544588554e+00, -0.2863908148025885e+00,
      -0.3201954889813194e+00, 0.5727816296051769e+00, -0.3578850567906977e-06,
      -0.1408098404182732e+00, -0.3048568278060051e+00, -0.2863908148025885e+00,
      -0.5030971301117276e-05, -0.5741341370739308e-03, -0.5803636949068757e+00,
      -0.1934408303298687e+00, 0.1342161027531811e+01, 0.4675775943965132e+00,
      0.2878076723218615e+01, -0.3737359865057522e+00, -0.5803636949068773e+00,
      0.7474719730115046e+00, -0.1224897137980597e+00, 0.4675903224882113e+00,
      -0.3048568278060051e+00, -0.3737359865057511e+00, 0.1438859667693932e-04,
      0.1643466830238340e-02, -0.5802045234551009e+00, -0.1934408303298687e+00,
      0.1115322810290722e+02, -0.1786085072486350e+00, -0.2245965361045817e-02,
      -0.5675131482652329e+00, -0.5802045234550925e+00, 0.1702539444795697e+01,
      -0.1225024418897565e+00, 0.2699459271144151e+01, -0.3048568278060051e+00,
      -0.5675131482652329e+00, -0.1224897137980597e+00, 0.2699471999235856e+01,
      -0.3048568278060051e+00, -0.5675131482652517e+00, 0.7090737749608171e-02,
      0.2870570104712901e+01, -0.3201770176390597e+00, -0.1934408303298687e+00,
      -0.1189155590887148e+01, -0.2992881712346612e+01, -0.2884714042931089e+01,
      -0.3048568278060051e+00, -0.3201770176390597e+00, -0.2877042169326476e+01,
      -0.2877046623845863e+01, -0.3201777033645129e+00, -0.3201770176390597e+00,
      0.6403554067290257e+00, -0.1224897137980597e+00, -0.1449637037525297e-03,
      -0.3048568278060051e+00, -0.3201777033645128e+00, -0.1512233366530073e+00,
      -0.1567296590745326e-03, -0.3011638803836413e+00, -0.3201770176390597e+00,
      0.6023277607672893e+00, -0.1545119766856435e+00, -0.1512657482779617e+00,
      -0.3007435275083740e+00, -0.3011638803836447e+00, 0.6014870550167479e+00,
      0.0, -0.3199281323439955e-01, -0.3048568278060051e+00,
      -0.3007435275083740e+00, 0.4998987079433206e+01, 0.4999992063175263e+01,
      -0.2499999831773528e+01, -0.2499999999999975e+01, 0.4998978196639293e+01,
      0.0, 0.4998977250670116e+01, -0.2499999999999991e+01,
      -0.2499999831773528e+01, 0.0, 0.4998977250670116e+01,
      -0.2499999999999991e+01, -0.2500000136347459e+01, 0.2160218554281297e+00,
      0.4988182249480750e+01, -0.2500000024216612e+01, -0.2499999999999975e+01,
      0.2042041839026698e+00, 0.1182577025842485e-01, 0.1923803845763885e+00,
      -0.2499999999999991e+01, -0.2500000024216612e+01, -0.2346741744566541e+00,
      0.2042036656465303e+00, -0.2499999823257662e+01, -0.2500000024216613e+01,
      -0.2346742463623664e+00, -0.5948323749230453e-06, -0.2346741768742084e+00,
      -0.2499999999999991e+01, -0.2499999823257662e+01, 0.4999980114197910e+01,
      0.4999999843666627e+01, -0.2499999996784775e+01, -0.2499999999999975e+01,
      0.4999979939782303e+01, -0.7899378970256425e-07, 0.4999979842706281e+01,
      -0.2499999999999991e+01, -0.2499999996784775e+01, 0.0,
      0.4999979921700072e+01, -0.2499999999999991e+01, -0.2500000002605499e+01,
      0.2158597056211766e+00, 0.4988182207952476e+01, -0.2500000000353345e+01,
      -0.2499999999999975e+01, 0.2040419147264534e+00, 0.1181783478030806e-01,
      0.1922241172634104e+00, -0.2499999999999991e+01, -0.2500000000353345e+01,
      -0.3679693236179853e-01, 0.2040419158792541e+00, -0.2499999772012851e+01,
      -0.2500000000353345e+01, -0.3679622453612054e-01, -0.1756028654736632e-05,
      -0.3679533432072315e-01, -0.2499999999999991e+01, -0.2499999772012851e+01,
      0.2159883644910842e+00, 0.4988182235659396e+01, -0.2500000020901020e+01,
      -0.2499999999999975e+01, 0.2041706683167043e+00, 0.1182385967214655e-01,
      0.1923487687491322e+00, -0.2499999999999991e+01, -0.2500000020901020e+01,
      -0.3679693236177788e-01, 0.2041707364829278e+00, -0.2499999772012851e+01,
      -0.2500000020901019e+01, -0.3679622453609997e-01, -0.1756028654731466e-05,
      -0.3679533432070254e-01, -0.2499999999999991e+01, -0.2499999772012850e+01,
      0.4999946292289309e+01, 0.4999999589090829e+01, -0.2499999989270124e+01,
      -0.2499999999999975e+01, 0.4999945821029733e+01, 0.0,
      0.4999945760679328e+01, -0.2499999999999991e+01, -0.2499999989270124e+01,
      0.0, 0.4999945760679329e+01, -0.2499999999999991e+01,
      -0.2500000008700431e+01, 0.2159672042326096e+00, 0.4988182257671780e+01,
      -0.2500000009368004e+01, -0.2499999999999975e+01, 0.2041494924505785e+00,
      0.1182393376824584e-01, 0.1923257099293294e+00, -0.2499999999999991e+01,
      -0.2500000009368003e+01, -0.2346830649402098e+00, 0.2041489240980933e+00,
      -0.2499999822769364e+01, -0.2500000009368002e+01, -0.2346831370442538e+00,
      -0.5964750946511629e-06, -0.2346830673637887e+00, -0.2499999999999991e+01,
      -0.2499999822769363e+01, 0.5000956289101704e+01, 0.5000007783825420e+01,
      -0.2500000106879903e+01, -0.2499999999999975e+01, 0.5000964674053872e+01,
      0.9834666589775638e+00, 0.5000965207014408e+01, -0.2500000011950726e+01,
      -0.2500000106879903e+01, 0.9834666825678713e+00, -0.3054618845645094e-07,
      0.9834666965975977e+00, -0.2499999999999991e+01, -0.2500000011950726e+01,
      0.4997262436706446e+01, 0.4999977567095746e+01, -0.2499999724698131e+01,
      -0.2499999999999975e+01, 0.4997238455712048e+01, 0.4703283828639512e+01,
      0.4997221398452132e+01, -0.2499999197373328e+01, -0.2499999724698136e+01,
      0.4703273936740555e+01, -0.6816622292221013e-07, 0.4703269453557049e+01,
      -0.2499999999999991e+01, -0.2499999197373328e+01, -0.3054618845625812e-07,
      0.4703269491177070e+01, -0.2499999999999991e+01, -0.2499999197373338e+01,
      0.2157164867589083e+00, 0.4988182098364394e+01, -0.2500000001646564e+01,
      -0.2499999999999975e+01, 0.2038985905095614e+00, 0.1180963378537931e-01,
      0.1920890828112512e+00, -0.2499999999999991e+01, -0.2500000001646564e+01,
      0.2039079144284985e+00, 0.2039004902295213e+00, -0.2500000004493590e+01,
      -0.2500000001646564e+01, 0.2039079021505135e+00, -0.3054618845623932e-07,
      0.2039078862776569e+00, -0.2499999999999991e+01, -0.2500000004493590e+01,
      -0.4788940197110148e-01, 0.2038882763521206e+00, -0.2499999353490320e+01,
      -0.2500000001646564e+01, -0.4789765786972171e-01, -0.5331577724007001e-01,
      -0.4790539656059958e-01, -0.2499999201728321e+01, -0.2499999353490320e+01,
      -0.5331888562403928e-01, 0.0, -0.5332135539066590e-01,
      -0.2499999999999991e+01, -0.2499999201728321e+01};
   (void)ctx;
   for (int i = 0; i < NEQ; i++) yref[i] = ref[i];
   return 0;
}

static int tba_reference(void *ctx, double *yref)
{
   double g[NX];
   (void)tba_raw_reference(ctx, yref);
   charge(0, yref + NX, g, NULL, 0);
   for (int k = 0; k < 3; k++) yref[nor_node[k] - 1] = g[nor_node[k] - 1];
   return 0;
}

const bench_problem bench_problem_tba = {
   .name = "tba",
   .description = "two-bit adding unit, index-1 DAE, 350 equations (Test Set TBA)",
   .neq = NEQ,
   .index = 1,
   .t0 = 0.0,
   .tend = 320.0,
   .initial = tba_initial,
   .algebraic = tba_algebraic,
   .res = tba_res,
   .jac = tba_jac,
   .ml = -1,
   .mu = -1,
   .reference = tba_reference,
};

const bench_problem bench_problem_tba_raw = {
   .name = "tba_raw",
   .description = "two-bit adder with the original charge function: fails for tol < 1e-5",
   .neq = NEQ,
   .index = 1,
   .t0 = 0.0,
   .tend = 320.0,
   .initial = tba_raw_initial,
   .algebraic = tba_algebraic,
   .res = tba_raw_res,
   .jac = tba_raw_jac,
   .ml = -1,
   .mu = -1,
   .reference = tba_raw_reference,
};
