/* KLU for the Fortran module daskr_klu. In C, because the layout of the structure
 * klu_common depends on the version of SuiteSparse. */
#include <klu.h>
#include <stdlib.h>

typedef struct {
   klu_common common;
   klu_symbolic *symbolic;
   klu_numeric *numeric;
   int n;
   int *ap, *ai; /* pattern, from 0 */
} daskr_klu;

void daskr_klu_free(void *handle)
{
   daskr_klu *k = handle;
   if (k == NULL) return;
   klu_free_numeric(&k->numeric, &k->common);
   klu_free_symbolic(&k->symbolic, &k->common);
   free(k->ap);
   free(k->ai);
   free(k);
}

/* colptr and rowind count from 1. NULL if memory runs out or the matrix is structurally
 * singular for KLU. */
void *daskr_klu_create(int n, const int *colptr, const int *rowind)
{
   const int nnz = colptr[n] - 1;
   daskr_klu *k = calloc(1, sizeof *k);
   if (k == NULL) return NULL;
   klu_defaults(&k->common);
   k->n = n;
   k->ap = malloc(((size_t)n + 1) * sizeof *k->ap);
   k->ai = malloc(((size_t)nnz + 1) * sizeof *k->ai);
   if (k->ap != NULL && k->ai != NULL) {
      for (int j = 0; j <= n; j++) k->ap[j] = colptr[j] - 1;
      for (int i = 0; i < nnz; i++) k->ai[i] = rowind[i] - 1;
      k->symbolic = klu_analyze(n, k->ap, k->ai, &k->common);
   }
   if (k->symbolic == NULL) {
      daskr_klu_free(k);
      return NULL;
   }
   return k;
}

/* 0: success; 1: singular matrix or out of memory. Keeps the pivots of the last
 * factorization while they are good enough. */
int daskr_klu_factorize(void *handle, double *values)
{
   daskr_klu *k = handle;
   const double rcond_min = 1e-12;
   if (k->numeric != NULL) {
      if (klu_refactor(k->ap, k->ai, values, k->symbolic, k->numeric, &k->common) &&
          klu_rcond(k->symbolic, k->numeric, &k->common) && k->common.rcond > rcond_min)
         return 0;
      klu_free_numeric(&k->numeric, &k->common);
   }
   k->numeric = klu_factor(k->ap, k->ai, values, k->symbolic, &k->common);
   return k->numeric == NULL;
}

int daskr_klu_solve(void *handle, double *b)
{
   daskr_klu *k = handle;
   return !klu_solve(k->symbolic, k->numeric, k->n, 1, b, &k->common);
}
