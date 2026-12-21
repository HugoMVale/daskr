#include "bench_util.h"

#include <math.h>
#include <stddef.h>

void bench_band_to_dense(int neq, int ml, int mu, const double *band, double *dense)
{
   const int ld = ml + mu + 1;
   for (int j = 0; j < neq; j++) {
      const int i0 = j - mu > 0 ? j - mu : 0;
      const int i1 = j + ml < neq - 1 ? j + ml : neq - 1;
      for (int i = i0; i <= i1; i++)
         dense[i + (long)j * neq] = band[(i - j + mu) + (long)j * ld];
   }
}

void bench_band_to_linpack(int neq, int ml, int mu, const double *band, double *pd)
{
   const int ld = ml + mu + 1, ldpd = 2 * ml + mu + 1;
   for (int j = 0; j < neq; j++) {
      const int i0 = j - mu > 0 ? j - mu : 0;
      const int i1 = j + ml < neq - 1 ? j + ml : neq - 1;
      for (int i = i0; i <= i1; i++)
         pd[(i - j + ml + mu) + (long)j * ldpd] = band[(i - j + mu) + (long)j * ld];
   }
}

void bench_perturb_ic(int neq, bench_ic ic, const int *alg, double eps, double *y,
                      double *ydot)
{
   if (ic == BENCH_IC_NONE || eps == 0.0) return;
   for (int i = 0; i < neq; i++) {
      const double s = (i % 2 == 0) ? 1.0 : -1.0;
      if (ic == BENCH_IC_Y) {
         y[i] += s * eps * (fabs(y[i]) + 1.0);
      } else if (alg != NULL && alg[i]) {
         y[i] += s * eps * (fabs(y[i]) + 1.0);
      } else {
         ydot[i] += s * eps * (fabs(ydot[i]) + 1.0);
      }
   }
}
