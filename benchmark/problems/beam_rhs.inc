/* Right-hand side of the problem beam: included by beam.c for SCALAR = double and
 * double complex (complex-step Jacobian), with NAME(x) the function name.
 *
 * With C + i D = the tridiagonal matrix of exp(i (theta_l - theta_k)) factors of the Test
 * Set report: w = D v + theta'^2, solve C u = w, theta'' = C v + D u. */
static void NAME(beam_f)(double t, const SCALAR *y, SCALAR *f)
{
   const double n2 = (double)N * N, n4 = n2 * n2;
   const double load = t <= PI ? 1.5 * sin(t) * sin(t) : 0.0;   /* Fy = -Fx */
   SCALAR s[N + 1], c[N + 1], v[N], w[N];
   double sd[N];        /* diagonal of C: 1, 2, ..., 2, 3 */
   SCALAR diag[N];

   /* s[l], c[l]: sine and cosine of theta_l - theta_(l-1), l = 1..N-1 */
   s[0] = c[0] = s[N] = c[N] = 0.0;
   for (int l = 1; l < N; l++) {
      s[l] = sin(y[l] - y[l - 1]);
      c[l] = cos(y[l] - y[l - 1]);
   }
   for (int l = 0; l < N; l++) {
      const SCALAR below = l > 0 ? y[l - 1] : -y[0];         /* clamped end */
      const SCALAR above = l < N - 1 ? y[l + 1] : y[N - 1];  /* free end */
      sd[l] = l == 0 ? 1.0 : (l == N - 1 ? 3.0 : 2.0);
      v[l] = n4 * (below - 2.0 * y[l] + above) + n2 * load * (cos(y[l]) + sin(y[l]));
   }
   for (int l = 0; l < N; l++) {
      w[l] = y[N + l] * y[N + l];
      if (l > 0) w[l] -= s[l] * v[l - 1];
      if (l < N - 1) w[l] += s[l + 1] * v[l + 1];
   }
   /* solve C u = w (off-diagonal elements -c[l]), from the last row upwards */
   diag[N - 1] = sd[N - 1];
   for (int l = N - 2; l >= 0; l--) {
      const SCALAR q = -c[l + 1] / diag[l + 1];
      diag[l] = sd[l] + c[l + 1] * q;
      w[l] -= q * w[l + 1];
   }
   w[0] /= diag[0];
   for (int l = 1; l < N; l++) w[l] = (w[l] + c[l] * w[l - 1]) / diag[l];

   for (int l = 0; l < N; l++) {
      f[l] = y[N + l];
      f[N + l] = sd[l] * v[l];
      if (l > 0) f[N + l] -= c[l] * v[l - 1] + s[l] * w[l - 1];
      if (l < N - 1) f[N + l] += s[l + 1] * w[l + 1] - c[l + 1] * v[l + 1];
   }
}
