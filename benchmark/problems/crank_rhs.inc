/* Right-hand side of the problem crank: included by crank.c for SCALAR = double and
 * double complex (complex-step Jacobian), with NAME(x) the function name.
 * Components: x = (phi1, phi2, x3, q1..q4) at 0, velocities at NX, accelerations at 2 NX,
 * multipliers at 3 NX. */
static void NAME(crank_f)(const SCALAR *y, SCALAR *f)
{
   const SCALAR *q = y + 3, *v = y + NX, *qd = y + NX + 3, *w = y + 2 * NX,
                *lam = y + 3 * NX;
   const double area = BB * HH, fm = RHO * area * L2, fk = EE * area / L2,
                fb = area * L2, hl = (HH / L2) * (HH / L2);
   const double pi2 = PI * PI, pi3 = pi2 * PI, pi4 = pi2 * pi2;
   /* finite-element matrices and vectors of the elastic rod (mass Mq, stiffness Kq,
      coupling Bq = -Bq^T, and c1, c2, c12, c21) */
   const double Mq[NQ][NQ] = {{0.5 * fm, 0, 0, 0}, {0, 0.5 * fm, 0, 0},
                              {0, 0, 8.0 * fm, fm}, {0, 0, fm, 2.0 * fm}};
   const double Kq[NQ][NQ] = {{fk * pi4 / 24.0 * hl, 0, 0, 0},
                              {0, fk * pi4 * 2.0 / 3.0 * hl, 0, 0},
                              {0, 0, fk * 16.0 / 3.0, -fk * 8.0 / 3.0},
                              {0, 0, -fk * 8.0 / 3.0, fk * 7.0 / 3.0}};
   const double b13 = -fb * 16.0 / pi3, b14 = fb * (8.0 / pi3 - 1.0 / PI),
                b24 = 0.5 * fb / PI;
   const double Bq[NQ][NQ] = {{0, 0, b13, b14}, {0, 0, 0, b24}, {-b13, 0, 0, 0},
                              {-b14, -b24, 0, 0}};
   const double c1[NQ] = {0, 0, fb * 2.0 / 3.0, fb / 6.0};
   const double c2[NQ] = {fb * 2.0 / PI, 0, 0, 0};
   const double c12[NQ] = {0, 0, L2 * fb / 3.0, L2 * fb / 6.0};
   const double c21[NQ] = {L2 * fb / PI, -0.5 * L2 * fb / PI, 0, 0};
   const SCALAR s1 = sin(y[0]), co1 = cos(y[0]), s2 = sin(y[1]), co2 = cos(y[1]),
                s12 = sin(y[0] - y[1]), co12 = cos(y[0] - y[1]);
   const SCALAR len = L2 + q[3];   /* length of the rod with its elastic extension */
   SCALAR c1q = 0, c1v = 0, c2q = 0, c2v = 0, c12q = 0, c12v = 0;
   SCALAR qmq = 0, vmq = 0, vbv = 0;
   SCALAR mq[NQ], bv[NQ], qb[NQ], kq[NQ];
   SCALAR a12, a22, g[2][2];

   for (int i = 0; i < NQ; i++) {
      mq[i] = bv[i] = qb[i] = kq[i] = 0.0;
      for (int j = 0; j < NQ; j++) {
         mq[i] += Mq[i][j] * q[j];
         kq[i] += Kq[i][j] * q[j];
         bv[i] += Bq[i][j] * qd[j];
         qb[i] += q[j] * Bq[j][i];
      }
      c1q += c1[i] * q[i];     c1v += c1[i] * qd[i];
      c2q += c2[i] * q[i];     c2v += c2[i] * qd[i];
      c12q += c12[i] * q[i];   c12v += c12[i] * qd[i];
      qmq += q[i] * mq[i];
      vmq += qd[i] * mq[i];
      vbv += qd[i] * bv[i];
   }

   /* kinematics */
   for (int i = 0; i < NX; i++) {
      f[i] = v[i];
      f[NX + i] = w[i];
   }

   /* f[2 NX + i] = -(M(x) w - force + G^T lambda)_i; G = constraint Jacobian */
   g[0][0] = L1 * co1;   g[0][1] = len * co2;
   g[1][0] = L1 * s1;    g[1][1] = len * s2;
   a12 = 0.5 * L1 * L2 * M2 * co12 + RHO * L1 * (s12 * c2q + co12 * c1q);
   a22 = J2 + qmq + 2.0 * RHO * c12q;
   {
      SCALAR *r = f + 2 * NX;
      r[0] = (J1 + M2 * L1 * L1) * w[0] + a12 * w[1]
             + g[0][0] * lam[0] + g[1][0] * lam[1] + lam[2]
             + 0.5 * L1 * L2 * M2 * v[1] * v[1] * s12
             - RHO * L1 * v[1] * v[1] * (-s12 * c1q + co12 * c2q)
             + 2.0 * RHO * L1 * v[1] * (co12 * c1v + s12 * c2v);
      r[1] = a12 * w[0] + a22 * w[1] + g[0][1] * lam[0] + g[1][1] * lam[1]
             - 0.5 * L1 * L2 * M2 * v[0] * v[0] * s12
             - RHO * L1 * v[0] * v[0] * (s12 * c1q - co12 * c2q)
             + 2.0 * RHO * v[1] * c12v + 2.0 * v[1] * vmq + RHO * vbv;
      r[2] = M3 * w[2] + lam[1];
      for (int i = 0; i < NQ; i++) {
         const SCALAR a1 = RHO * L1 * (-s12 * c1[i] + co12 * c2[i]);
         const SCALAR a2 = RHO * (c21[i] + qb[i]);
         r[0] += a1 * w[3 + i];
         r[1] += a2 * w[3 + i];
         r[3 + i] = a1 * w[0] + a2 * w[1] + kq[i] - v[1] * v[1] * mq[i]
                    - RHO * (v[1] * v[1] * c12[i]
                             + L1 * v[0] * v[0] * (co12 * c1[i] + s12 * c2[i])
                             + 2.0 * v[1] * bv[i]);
         for (int j = 0; j < NQ; j++) r[3 + i] += Mq[i][j] * w[3 + j];
      }
      r[3 + 3] += s2 * lam[0] - co2 * lam[1];
      for (int i = 0; i < NX; i++) r[i] = -r[i];
   }

   /* velocity constraints */
   f[3 * NX] = -(g[0][0] * v[0] + g[0][1] * v[1] + s2 * qd[3]);
   f[3 * NX + 1] = -(g[1][0] * v[0] + g[1][1] * v[1] + v[2] - co2 * qd[3]);
   f[3 * NX + 2] = -(v[0] - OMEGA);
}
