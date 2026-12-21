/* Consistency checks of the mechanical problems (pendulum, andrews, caraxis). */
#include "bench_problem.h"
#include "check_problem.h"

extern const bench_problem bench_problem_pendulum_i3, bench_problem_pendulum_i2,
   bench_problem_pendulum_ggl, bench_problem_pendulum_i1, bench_problem_andrews,
   bench_problem_andrews_raw, bench_problem_andrews_i2,
   bench_problem_caraxis;

int main(void)
{
   const bench_problem *p[] = {&bench_problem_pendulum_i3, &bench_problem_pendulum_i2,
                               &bench_problem_pendulum_ggl, &bench_problem_pendulum_i1,
                               &bench_problem_andrews, &bench_problem_andrews_raw,
                               &bench_problem_andrews_i2, &bench_problem_caraxis};
   int fails = 0;
   for (unsigned i = 0; i < sizeof p / sizeof *p; i++)
      fails += bench_check_problem(p[i], 0, 1e-10, 1e-5);
   return fails != 0;
}
