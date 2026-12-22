/* Residual of the problem wheel: included by wheel.c for SCALAR = double and double
 * complex (complex-step Jacobian), with NAME(x) the function name. Only y is perturbed
 * for the Jacobian: ydot is always real. Returns 1 (recoverable) outside the wheel or
 * rail profile (derailment). */
static int NAME(wheel_g)(const SCALAR *y, const double *ydot, SCALAR *r)
{
   const SCALAR x = y[0], z = y[2], th = y[3], phi = y[4];
   const SCALAR xp = y[5], yp = y[6], zp = y[7], thp = y[8], php = y[9], bep = y[10];
   const SCALAR st = sin(th), ct = cos(th), sp = sin(phi), cp = cos(phi);
   const double omega = V / RN0, ta = tan(DELTA0), sir = sin(DELTA0) * RS;
   SCALAR rx[2], drx[2], dgx[2], d2gx[2], q[2][5], sd[2], cd[2], spsi[2], cpsi[2], xi[2],
      fn[2], lam[2], tf[2][3], w1, w2, det;
   SCALAR sum[3] = {0, 0, 0}, mom[3] = {0, 0, 0};   /* creep forces and their moments */

   /* side 0: left (xi > 0), side 1: right (xi < 0) */
   for (int k = 0; k < 2; k++) {
      const SCALAR psi = k == 0 ? y[13] : y[11];
      SCALAR ax, xg, axg, root;
      double sg;
      xi[k] = k == 0 ? y[14] : y[12];
      lam[k] = 1.0e4 * y[15 + k];
      spsi[k] = sin(psi);
      cpsi[k] = cos(psi);

      /* wheel profile: cone */
      sg = creal(xi[k]) < 0.0 ? -1.0 : 1.0;
      ax = sg * xi[k];
      if (creal(ax) <= B1 || creal(ax) >= B2) return 1;
      rx[k] = RN0 + ta * (AR - ax);
      drx[k] = -sg * ta;

      /* rail profile: circle of radius RS */
      xg = x + xi[k] * ct * cp + rx[k] * (ct * sp * cpsi[k] - st * spsi[k]);
      sg = creal(xg) < 0.0 ? -1.0 : 1.0;
      axg = sg * xg;
      if (fabs(creal(axg) - AR - sir) >= RS - EPS) return 1;
      root = sqrt(RS * RS - (axg - AR - sir) * (axg - AR - sir));
      dgx[k] = sg * (AR + sir - axg) / root;
      d2gx[k] = -RS * RS / (root * root * root);

      /* constraint Jacobian with respect to (x, y, z, theta, phi) */
      q[k][0] = dgx[k];
      q[k][1] = -1.0;
      q[k][2] = 0.0;
      q[k][3] = dgx[k] * (rx[k] * (-ct * spsi[k] - cpsi[k] * sp * st) - cp * st * xi[k]);
      q[k][4] = -cpsi[k] * rx[k] * sp - cp * xi[k]
                + dgx[k] * (cp * cpsi[k] * ct * rx[k] - ct * sp * xi[k]);

      /* angle of the contact plane */
      w1 = (drx[k] * cp - sp * cpsi[k]) * ct + spsi[k] * st;
      w2 = drx[k] * sp + cpsi[k] * cp;
      if (k == 0) w2 = -w2;
      sd[k] = sin(atan(w1 / w2));
      cd[k] = cos(atan(w1 / w2));
   }

   /* normal forces */
   det = -sd[0] * cd[1] - sd[1] * cd[0];
   if (fabs(creal(det)) < 1.0e-8) return 1;
   w1 = q[0][0] * lam[0] + q[1][0] * lam[1];
   w2 = q[0][1] * lam[0] + q[1][1] * lam[1];
   fn[0] = (cd[1] * w1 - sd[1] * w2) / det;
   fn[1] = (-cd[0] * w1 - sd[0] * w2) / det;

   /* creep forces: saturated Kalker theory with tanh (Jaschinski) */
   for (int k = 0; k < 2; k++) {
      const double side = k == 0 ? 1.0 : -1.0;
      const SCALAR s = sin(th / cd[k]), c = cos(th / cd[k]);
      const SCALAR R = rx[k], X = xi[k], sk = spsi[k], ck = cpsi[k];
      const SCALAR hor = c * sp * ck - s * sk, lat = s * sp * ck + c * sk;
      /* contact ellipse; the wheel (cone) has no curvature in this direction */
      const SCALAR a = 0.5 / (R * sqrt(1.0 + drx[k] * drx[k]));
      const SCALAR slope2 = 1.0 + dgx[k] * dgx[k];
      const SCALAR b = -0.5 * d2gx[k] / (slope2 * sqrt(slope2));
      const SCALAR load = creal(fn[k]) < 0.0 ? -3.0 * fn[k] : 3.0 * fn[k];
      const SCALAR el = pow(load * (1.0 - SIGMA) * E
                            / (2.0 * PI_CREEP * (a + b) * GM * sqrt(G_ELL)), 1.0 / 3.0);
      /* relative and rolling velocity */
      const SCALAR v1 = -(omega + bep) * R * (s * ck + c * sp * sk) + xp
                        - thp * (R * lat + X * s * cp) - php * c * (X * sp - R * cp * ck);
      const SCALAR v2 = (omega + bep) * R * cp * sk + yp + php * (X * cp + R * sp * ck);
      const SCALAR v3 = -(omega + bep) * R * (c * ck - s * sp * sk) + V + zp
                        - thp * (X * c * cp + R * hor) + php * s * (X * sp - R * cp * ck);
      const SCALAR u1 = v1 - 2.0 * xp, u2 = v2 - 2.0 * yp, u3 = v3 - 2.0 * zp - 2.0 * V;
      const SCALAR roll = 0.5 * sqrt(u1 * u1 + u2 * u2 + u3 * u3);
      const SCALAR nux = (s * v1 + c * v3) / roll;
      const SCALAR nuy = (c * cd[k] * v1 + side * sd[k] * v2 - s * cd[k] * v3) / roll;
      const SCALAR spin = (-side * sd[k] * (omega + bep) + cd[k] * thp) / roll;
      const SCALAR lim = MU * fn[k], ge = GM * el * el;
      SCALAR tx = -lim * tanh(ge * C11 * nux / lim);
      SCALAR ty = -lim * tanh((ge * C22 * nuy + ge * el * C23 * spin) / lim);
      const SCALAR t2 = tx * tx + ty * ty;
      if (creal(t2) > creal(lim) * creal(lim)) {
         const SCALAR scale = (creal(lim) < 0.0 ? -lim : lim) / sqrt(t2);
         tx *= scale;
         ty *= scale;
      }
      tf[k][0] = s * tx + c * cd[k] * ty;
      tf[k][1] = side * sd[k] * ty;
      tf[k][2] = c * tx - s * cd[k] * ty;
      for (int i = 0; i < 3; i++) sum[i] += tf[k][i];

      /* moments about the axes of theta, phi, beta */
      mom[0] += -(X * st + R * sk * ct * cp) * tf[k][0] - R * sk * sp * tf[k][1]
                + (-X * ct + R * sk * st * cp) * tf[k][2];
      mom[1] += -(X * ct * sp - R * ck * ct * cp) * tf[k][0]
                + (X * cp + R * ck * sp) * tf[k][1]
                + (X * st * sp - R * ck * st * cp) * tf[k][2];
      mom[2] += -R * (ck * st + sk * ct * sp) * tf[k][0] + R * sk * cp * tf[k][1]
                - R * (ck * ct - sk * st * sp) * tf[k][2];
   }

   /* kinematics */
   for (int i = 0; i < 5; i++) r[i] = ydot[i] - y[5 + i];

   /* Newton and Euler equations; suspension forces -2 c x and moment lm */
   {
      const SCALAR lm = -2.0 * XL * XL * CZ * th;
      SCALAR con[5];
      for (int i = 0; i < 5; i++) con[i] = q[0][i] * lam[0] + q[1][i] * lam[1];
      r[5] = MR * ydot[5] - (sum[0] + con[0] - 2.0 * CX * x);
      r[6] = MR * ydot[6] - (sum[1] + con[1] - MR * GRAV);
      r[7] = MR * ydot[7] - (sum[2] + con[2] - 2.0 * CZ * z);
      r[8] = LI2 * cp * ydot[8]
             - (LI2 * thp * php * sp - LI1 * (omega + bep) * php
                - (LI1 - LI2) * thp * sp * php + mom[0] + cp * lm + con[3]);
      r[9] = LI2 * ydot[9]
             - (LI1 * (omega + bep) * thp * cp + (LI1 - LI2) * thp * thp * sp * cp
                + mom[1] + con[4]);
      r[10] = LI1 * (sp * ydot[8] + ydot[10])
              - (-LI1 * thp * php * cp + mom[2] + sp * lm);
   }

   /* contact: velocity constraint, and conditions on the contact points (right, left) */
   for (int k = 0; k < 2; k++) {
      const int e = 13 + 2 * k;
      r[11 + k] = 0.0;
      for (int i = 0; i < 5; i++) r[11 + k] -= q[k][i] * y[5 + i];
      r[e] = -(dgx[k] * (drx[k] * sp + cp * cpsi[k]) + drx[k] * ct * cp
               - ct * sp * cpsi[k] + st * spsi[k]);
      r[e + 1] = -(drx[k] * st * cp - st * sp * cpsi[k] - ct * spsi[k]);
   }
   return 0;
}
