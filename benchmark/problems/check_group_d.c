/* Consistency checks of the remaining problems of the Test Set for IVP solvers. */
#include "bench_problem.h"
#include "check_problem.h"

/* wheel: the creepages of its forces are differences of nearly equal velocities, so that
   the forward-difference error of the checker is 5e-4 relative to max|J|. Central
   differences converge to the analytic Jacobian (1e-9 relative to max|J| for a step of
   1e-8). */
#define PROBLEMS(X) \
   X(hires, 1e-10, 1e-5) \
   X(pollu, 1e-10, 1e-5) \
   X(ringmod, 1e-10, 1e-5) \
   X(medakzo, 1e-10, 1e-5) \
   X(emep, 1e-10, 1e-5) \
   X(plei, 1e-10, 1e-5) \
   X(beam, 1e-10, 1e-5) \
   X(vdpol, 1e-10, 1e-5) \
   X(orego, 1e-10, 1e-5) \
   X(e5, 1e-10, 1e-5) \
   X(pump, 1e-10, 1e-5) \
   X(tba, 1e-10, 1e-5) \
   X(tba_raw, 1e-10, 1e-5) \
   X(fekete, 1e-10, 1e-5) \
   X(crank, 1e-10, 1e-5) \
   X(water, 1e-10, 1e-5) \
   X(nand, 1e-10, 1e-5) \
   X(wheel, 1e-10, 1e-3)

#define X(name, ic_tol, jac_tol) extern const bench_problem bench_problem_##name;
PROBLEMS(X)
#undef X

int main(void)
{
   int fails = 0;
#define X(name, ic_tol, jac_tol) \
   fails += bench_check_problem(&bench_problem_##name, 0, ic_tol, jac_tol);
   PROBLEMS(X)
#undef X
   return fails != 0;
}
