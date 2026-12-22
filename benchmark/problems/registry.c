/* Registry of the benchmark problems. To add a problem: write benchmark/problems/<name>.c
 * defining `const bench_problem bench_problem_<name>`, add it to the list of files in
 * benchmark/meson.build and one line X(<name>) to BENCH_PROBLEMS below.
 */
#include "bench_problem.h"

#include <stddef.h>
#include <string.h>

#define BENCH_PROBLEMS(X) \
   X(linear) \
   X(robertson) \
   X(akzo) \
   X(transistor) \
   X(pendulum_i1) \
   X(pendulum_i2) \
   X(pendulum_ggl) \
   X(pendulum_i3) \
   X(andrews) \
   X(andrews_raw) \
   X(andrews_i2) \
   X(caraxis) \
   X(heat) \
   X(foodweb) \
   X(hires) \
   X(pollu) \
   X(ringmod) \
   X(medakzo) \
   X(emep) \
   X(plei) \
   X(beam) \
   X(vdpol) \
   X(orego) \
   X(e5) \
   X(pump) \
   X(tba) \
   X(tba_raw) \
   X(fekete) \
   X(crank) \
   X(water) \
   X(nand) \
   X(wheel)

#define X(name) extern const bench_problem bench_problem_##name;
BENCH_PROBLEMS(X)
#undef X

static const bench_problem *const registry[] = {
#define X(name) &bench_problem_##name,
   BENCH_PROBLEMS(X)
#undef X
};

int bench_problem_count(void)
{
   return (int)(sizeof registry / sizeof registry[0]);
}

const bench_problem *bench_problem_get(int i)
{
   return (i >= 0 && i < bench_problem_count()) ? registry[i] : NULL;
}

const bench_problem *bench_problem_find(const char *name)
{
   for (int i = 0; i < bench_problem_count(); i++)
      if (strcmp(registry[i]->name, name) == 0) return registry[i];
   return NULL;
}
