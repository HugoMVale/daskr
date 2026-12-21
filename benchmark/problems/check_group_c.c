/* Checks of the problems "heat" and "foodweb" (group C): the generic checks of
 * check_problem.c at two sizes, plus tests of the exact solution of heat. The
 * half-bandwidth of both problems depends on n, whereas bench_problem has fixed ml/mu:
 * for a size other than the default the copy of the problem gets ml = mu = n (heat) or
 * 2 n (foodweb). */
#include "bench_problem.h"
#include "check_problem.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>

extern const bench_problem bench_problem_heat, bench_problem_foodweb;
int bench_heat_exact(void *ctx, double t, double *y);

static int check_sized(const bench_problem *p, int n, int bw)
{
   bench_problem q = *p;
   q.ml = q.mu = bw;
   return bench_check_problem(&q, n, 1e-10, 1e-5);
}

/* Exact solution of the heat problem: value at t0 and residual at t. */
static int check_heat_exact(int n)
{
   const bench_problem *p = &bench_problem_heat;
   void *ctx = p->create(n);
   const int neq = p->get_neq(ctx);
   double *y = calloc(neq, sizeof *y), *y0 = calloc(neq, sizeof *y0);
   double *yp = calloc(neq, sizeof *yp), *ym = calloc(neq, sizeof *ym);
   double *yd = calloc(neq, sizeof *yd), *yr = calloc(neq, sizeof *yr);
   double *r = calloc(neq, sizeof *r);
   int fails = 0;
   double err = 0.0, rmax = 0.0, ydmax = 0.0, ref_err = 0.0;
   const double t = 0.3, h = 1e-4;

   printf("[heat exact] n = %d\n", n);
   p->initial(ctx, y0, yd);
   bench_heat_exact(ctx, 0.0, y);
   for (int j = 1; j < n - 1; j++)
      for (int i = 1; i < n - 1; i++)
         err = fmax(err, fabs(y[i + n * j] - y0[i + n * j]));
   printf("  %s exact(t0) = u0 at interior points: max diff = %.3e\n",
         err < 1e-13 ? "ok  " : "FAIL", err);
   fails += !(err < 1e-13);

   bench_heat_exact(ctx, t, y);
   bench_heat_exact(ctx, t + h, yp);
   bench_heat_exact(ctx, t - h, ym);
   for (int k = 0; k < neq; k++) yd[k] = (yp[k] - ym[k]) / (2.0 * h);
   p->res(ctx, t, y, yd, r);
   for (int k = 0; k < neq; k++) {
      rmax = fmax(rmax, fabs(r[k]));
      ydmax = fmax(ydmax, fabs(yd[k]));
   }
   printf("  %s residual of exact(t = %g): max|G| = %.3e (max|u'| = %.3e)\n",
          rmax < 1e-6 * ydmax ? "ok  " : "FAIL", t, rmax, ydmax);
   fails += !(rmax < 1e-6 * ydmax);

   p->reference(ctx, yr);
   bench_heat_exact(ctx, p->tend, y);
   for (int k = 0; k < neq; k++) ref_err = fmax(ref_err, fabs(yr[k] - y[k]));
   printf("  %s reference == exact(tend): max diff = %.3e\n",
          ref_err == 0.0 ? "ok  " : "FAIL", ref_err);
   fails += ref_err != 0.0;

   free(y); free(y0); free(yp); free(ym); free(yd); free(yr); free(r);
   p->destroy(ctx);
   return fails;
}

int main(void)
{
   int fails = 0;
   fails += bench_check_problem(&bench_problem_heat, 0, 1e-10, 1e-5);
   fails += check_sized(&bench_problem_heat, 20, 20);
   fails += bench_check_problem(&bench_problem_foodweb, 0, 1e-10, 1e-5);
   fails += check_sized(&bench_problem_foodweb, 10, 20);
   fails += check_heat_exact(10);
   fails += check_heat_exact(21);
   printf("%d failed check(s)\n", fails);
   return fails != 0;
}
