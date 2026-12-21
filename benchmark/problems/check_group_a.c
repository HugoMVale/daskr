/* Runs the solver-independent checker on the problems robertson, akzo and transistor. */
#include "bench_problem.h"
#include "check_problem.h"

extern const bench_problem bench_problem_robertson;
extern const bench_problem bench_problem_akzo;
extern const bench_problem bench_problem_transistor;

int main(void)
{
   int fails = 0;
   /* The FD step of the checker is h = 1e-7 (1 + |y|): the forward-difference error of
      the term 3e7 y2^2 is 3e7 h = 3, i.e. 5e-4 relative to max|J|, so the tolerance of
      1e-5 cannot be met even by an exact Jacobian. */
   fails += bench_check_problem(&bench_problem_robertson, 0, 1e-10, 1e-3);
   fails += bench_check_problem(&bench_problem_akzo, 0, 1e-10, 1e-5);
   fails += bench_check_problem(&bench_problem_transistor, 0, 1e-10, 1e-5);
   return fails != 0;
}
