/* KLU, for the Fortran module daskr_klu and for daskr_klu_solver() of the C interface. In C,
 * because the layout of the structure klu_common depends on the version of SuiteSparse. */
#include "daskr/daskr_klu.h"

#ifdef DASKR_SUITESPARSE_DIR
#include <suitesparse/klu.h>
#else
#include <klu.h>
#endif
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

/* colptr and rowind count from `base`. If the result is NULL, `*ierr` is 1 if memory runs
 * out, and -1 if KLU rejects the pattern. */
void *daskr_klu_create(int n, const int *colptr, const int *rowind, int base, int *ierr)
{
   const int nnz = colptr[n] - base;
   daskr_klu *k = calloc(1, sizeof *k);
   *ierr = 1;
   if (k == NULL) return NULL;
   klu_defaults(&k->common);
   k->n = n;
   k->ap = malloc(((size_t)n + 1) * sizeof *k->ap);
   k->ai = malloc(((size_t)nnz + 1) * sizeof *k->ai);
   if (k->ap != NULL && k->ai != NULL) {
      for (int j = 0; j <= n; j++) k->ap[j] = colptr[j] - base;
      for (int i = 0; i < nnz; i++) k->ai[i] = rowind[i] - base;
      k->symbolic = klu_analyze(n, k->ap, k->ai, &k->common);
      if (k->common.status == KLU_INVALID) *ierr = -1;
   }
   if (k->symbolic == NULL) {
      daskr_klu_free(k);
      return NULL;
   }
   *ierr = 0;
   return k;
}

/* 0: success; 1: singular matrix or out of memory. Keeps the pivots of the last
 * factorization while they are good enough. */
int daskr_klu_factorize(void *handle, const double *elements)
{
   daskr_klu *k = handle;
   double *values = (double *)elements; /* KLU does not change them */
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

/* ---- C interface -------------------------------------------------------------------------- */

static int c_initialize(const daskr_sparse_matrix *matrix, void *data, void **memory)
{
   int ierr;
   (void)data;
   *memory = daskr_klu_create(matrix->neq, matrix->colptr, matrix->rowind, 0, &ierr);
   return ierr;
}

static int c_factorize(const daskr_sparse_matrix *matrix, void *memory)
{
   return daskr_klu_factorize(memory, matrix->values);
}

static int c_solve(const daskr_sparse_matrix *matrix, double *b, void *memory)
{
   (void)matrix;
   return daskr_klu_solve(memory, b);
}

daskr_linear_solver *daskr_klu_solver(int neq, const int *colptr, const int *rowind,
                                      daskr_sparse_jac_fn jac)
{
   daskr_sparse_solver_functions f = {0};
   f.initialize = c_initialize;
   f.factorize = c_factorize;
   f.solve = c_solve;
   f.destroy = daskr_klu_free;
   return daskr_sparse_solver(neq, colptr, rowind, jac, &f, NULL);
}
