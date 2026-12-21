/* Validates the daskr and IDA backends on "linear": dense, band, Krylov, with and without
 * analytic Jacobian, IC calculations, roots. Checks status, mescd >= 4 and the roots. */
#include "bench_solver.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>

extern const bench_problem bench_problem_linear;

static const double root_exact[2] = {0.6931471805599453094, 1.0009109663803995317};

static int check(const bench_backend *be, bench_linsol ls, int jac, bench_ic ic,
                 double pert, int roots, int tstop, int constraints)
{
   const bench_problem *p = &bench_problem_linear;
   bench_options o = {0};
   bench_result r = {0};
   double y[3], y0[3], yp0[3], ref[3], mm = 0.0;
   int fails = 0, i;
   o.rtol = o.atol = 1e-6; o.linsol = ls; o.analytic_jac = jac; o.ic = ic;
   o.ic_perturb = pert; o.roots = roots; o.tstop = tstop; o.constraints = constraints;
   r.y_end = y; r.y0_ic = y0; r.yp0_ic = yp0;
   be->run(p, NULL, 3, &o, &r);
   p->reference(NULL, ref);
   for (i = 0; i < 3; i++) {
      const double m = fabs(y[i] - ref[i]) / (1.0 + fabs(ref[i]));
      if (m > mm) mm = m;
   }
   if (r.status != 0 || !(mm <= 1e-4)) fails++;
   if (roots) {
      if (r.nroots_found != 2) fails++;
      else for (i = 0; i < 2; i++)
         if (r.root_index[i] != i || r.root_dir[i] != -1 ||
             fabs(r.root_t[i] - root_exact[r.root_index[i]]) > 1e-5) fails++;
   }
   printf("%s ls=%d jac=%d ic=%d pert=%g roots=%d tstop=%d cons=%d: status=%d mescd=%.2f "
          "nst=%ld nroots=%d %s\n", be->name, ls, jac, ic, pert, roots, tstop,
          constraints, r.status, -log10(mm > 1e-20 ? mm : 1e-20), r.nst, r.nroots_found,
          fails ? "FAIL" : "ok");
   if (r.status) printf("   %s\n", r.message);
   return fails;
}

int main(void)
{
   const bench_backend *bes[2] = {&bench_backend_daskr, &bench_backend_ida};
   int fails = 0;
   for (int b = 0; b < 2; b++) {
      for (int ls = 0; ls < 3; ls++)
         for (int jac = 0; jac < 2; jac++) {
            if (ls == BENCH_KRYLOV && jac) continue;
            fails += check(bes[b], (bench_linsol)ls, jac, BENCH_IC_NONE, 0, 1, 0, 0);
         }
      fails += check(bes[b], BENCH_DENSE, 1, BENCH_IC_ALGEBRAIC, 0.1, 1, 1, 1);
      fails += check(bes[b], BENCH_BAND, 1, BENCH_IC_ALGEBRAIC, 0.1, 0, 0, 0);
      fails += check(bes[b], BENCH_KRYLOV, 0, BENCH_IC_ALGEBRAIC, 0.1, 1, 0, 0);
      fails += check(bes[b], BENCH_DENSE, 1, BENCH_IC_Y, 0.1, 0, 0, 0);
   }
   printf("%s (%d failures)\n", fails ? "FAILED" : "all ok", fails);
   return fails ? 1 : 0;
}
