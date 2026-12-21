/* Consistency checks of a bench_problem, independent of any solver:
 *  - the initial values are consistent: |G(t0, y0, ydot0)| is small;
 *  - the analytic iteration matrix agrees with finite differences of G, for some cj;
 *  - a band Jacobian has no nonzero outside its band (checked on the FD matrix);
 *  - the preconditioner, if any, runs and returns finite values;
 *  - the reference solution, if any, is finite.
 * It prints one line per check and returns the number of failures. */
#include "bench_problem.h"
#include "check_problem.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>

static double maxabs(int n, const double *v)
{
   double m = 0.0;
   for (int i = 0; i < n; i++) if (fabs(v[i]) > m) m = fabs(v[i]);
   return m;
}

int bench_check_problem(const bench_problem *p, int n, double ic_tol, double jac_tol)
{
   int fails = 0;
   void *ctx = p->create ? p->create(n > 0 ? n : p->default_n) : NULL;
   int neq = p->get_neq ? p->get_neq(ctx) : p->neq;
   double *y = calloc(neq, sizeof *y), *yp = calloc(neq, sizeof *yp);
   double *r0 = calloc(neq, sizeof *r0), *r1 = calloc(neq, sizeof *r1);
   double *yy = calloc(neq, sizeof *yy), *ypp = calloc(neq, sizeof *ypp);
   double *J = NULL, *Jfd = calloc((size_t)neq * neq, sizeof *Jfd);
   double scale;
   int ires, ml, mu;

   bench_bandwidth(p, ctx, &ml, &mu);

   printf("[%s] neq = %d, index = %d\n", p->name, neq, p->index);
   p->initial(ctx, y, yp);
   ires = p->res(ctx, p->t0, y, yp, r0);
   scale = 1.0 + maxabs(neq, y) + maxabs(neq, yp);
   if (ires != 0 || !(maxabs(neq, r0) <= ic_tol * scale)) {
      printf("  FAIL initial values: ires = %d, max|G| = %.3e (tol %.1e)\n", ires,
             maxabs(neq, r0), ic_tol * scale);
      fails++;
   } else {
      printf("  ok   initial values: max|G| = %.3e\n", maxabs(neq, r0));
   }

   /* Finite-difference iteration matrix at a perturbed point, for cj = 7.3. */
   {
      const double cj = 7.3;
      for (int i = 0; i < neq; i++) {
         yy[i] = y[i] * (1.0 + 1e-3 * sin(1.0 + i)) + 1e-4 * cos(2.0 + i);
         ypp[i] = yp[i] * (1.0 + 1e-3 * cos(1.0 + i)) + 1e-4 * sin(3.0 + i);
      }
      p->res(ctx, p->t0, yy, ypp, r0);
      for (int j = 0; j < neq; j++) {
         double ysave = yy[j], ypsave = ypp[j];
         double h = 1e-7 * (1.0 + fabs(ysave));
         yy[j] += h;
         ypp[j] += cj * h;
         p->res(ctx, p->t0, yy, ypp, r1);
         for (int i = 0; i < neq; i++) Jfd[i + (size_t)j * neq] = (r1[i] - r0[i]) / h;
         yy[j] = ysave;
         ypp[j] = ypsave;
      }
      if (ml >= 0) {
         double out = 0.0;
         for (int j = 0; j < neq; j++)
            for (int i = 0; i < neq; i++)
               if (i - j > ml || j - i > mu)
                  if (fabs(Jfd[i + (size_t)j * neq]) > out)
                     out = fabs(Jfd[i + (size_t)j * neq]);
         if (out > 0.0) {
            printf("  FAIL band: max |J| outside band (ml=%d, mu=%d) = %.3e\n", ml, mu,
                   out);
            fails++;
         } else {
            printf("  ok   band ml=%d mu=%d\n", ml, mu);
         }
      }
      if (p->jac) {
         int ld = ml >= 0 ? ml + mu + 1 : neq;
         double err = 0.0, jmax = maxabs(neq * neq, Jfd);
         J = calloc((size_t)ld * neq, sizeof *J);
         p->jac(ctx, p->t0, yy, ypp, cj, J);
         for (int j = 0; j < neq; j++)
            for (int i = 0; i < neq; i++) {
               double a;
               if (ml < 0) a = J[i + (size_t)j * neq];
               else if (i - j <= ml && j - i <= mu) a = J[(i - j + mu) + (size_t)j * ld];
               else a = 0.0;
               double d = fabs(a - Jfd[i + (size_t)j * neq]);
               if (d > err) err = d;
            }
         if (!(err <= jac_tol * (1.0 + jmax))) {
            printf("  FAIL jacobian: max diff to FD = %.3e (max|J| = %.3e)\n", err, jmax);
            fails++;
         } else {
            printf("  ok   jacobian: max diff to FD = %.3e (max|J| = %.3e)\n", err, jmax);
         }
      }
      if (p->psolve) {
         int ok = 1;
         for (int i = 0; i < neq; i++) r1[i] = sin(0.5 + i);
         if (p->psetup && p->psetup(ctx, p->t0, yy, ypp, r0, cj) != 0) ok = 0;
         if (ok && p->psolve(ctx, p->t0, yy, ypp, r0, cj, r1) != 0) ok = 0;
         if (ok && !isfinite(maxabs(neq, r1))) ok = 0;
         printf("  %s preconditioner\n", ok ? "ok  " : "FAIL");
         fails += !ok;
      }
   }

   if (p->reference) {
      if (p->reference(ctx, r1) == 0) {
         int ok = isfinite(maxabs(neq, r1));
         printf("  %s reference at tend = %g\n", ok ? "ok  " : "FAIL", p->tend);
         fails += !ok;
      } else {
         printf("  --   no reference\n");
      }
   }

   free(y); free(yp); free(r0); free(r1); free(yy); free(ypp); free(J); free(Jfd);
   if (p->destroy) p->destroy(ctx);
   return fails;
}
