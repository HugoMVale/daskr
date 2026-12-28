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
} klu_memory;

static void destroy(void *memory)
{
   klu_memory *k = memory;
   if (k == NULL) return;
   klu_free_numeric(&k->numeric, &k->common);
   klu_free_symbolic(&k->symbolic, &k->common);
   free(k);
}

/* 0: success; 1: out of memory; -1: KLU rejects the pattern. (KLU does not change the arrays of
 * the matrix, although its arguments are not const.) */
static int initialize(const daskr_sparse_matrix *matrix, void *data, void **memory)
{
   int ierr;
   klu_memory *k = calloc(1, sizeof *k);
   (void)data;
   if (k == NULL) return 1;
   klu_defaults(&k->common);
   k->symbolic = klu_analyze(matrix->neq, (int *)matrix->colptr, (int *)matrix->rowind,
                             &k->common);
   if (k->symbolic == NULL) {
      ierr = k->common.status == KLU_INVALID ? -1 : 1;
      destroy(k);
      return ierr;
   }
   *memory = k;
   return 0;
}

/* 0: success; 1: singular matrix or out of memory. Keeps the pivots of the last
 * factorization while they are good enough. */
static int factorize(const daskr_sparse_matrix *matrix, void *memory)
{
   klu_memory *k = memory;
   int *colptr = (int *)matrix->colptr, *rowind = (int *)matrix->rowind;
   double *values = (double *)matrix->values;
   const double rcond_min = 1e-12;
   if (k->numeric != NULL) {
      if (klu_refactor(colptr, rowind, values, k->symbolic, k->numeric, &k->common) &&
          klu_rcond(k->symbolic, k->numeric, &k->common) && k->common.rcond > rcond_min)
         return 0;
      klu_free_numeric(&k->numeric, &k->common);
   }
   k->numeric = klu_factor(colptr, rowind, values, k->symbolic, &k->common);
   return k->numeric == NULL;
}

static int solve(const daskr_sparse_matrix *matrix, double *b, void *memory)
{
   klu_memory *k = memory;
   return !klu_solve(k->symbolic, k->numeric, matrix->neq, 1, b, &k->common);
}

/* For the Fortran module */
void daskr_klu_functions(daskr_user_sparse_functions *functions)
{
   functions->size = sizeof *functions;
   functions->initialize = initialize;
   functions->factorize = factorize;
   functions->solve = solve;
   functions->destroy = destroy;
}

daskr_linear_solver *daskr_klu_solver(int neq, const int *colptr, const int *rowind,
                                      daskr_sparse_jac_fn jac)
{
   daskr_user_sparse_functions functions;
   daskr_klu_functions(&functions);
   return daskr_user_sparse_solver(neq, colptr, rowind, jac, &functions, NULL);
}
