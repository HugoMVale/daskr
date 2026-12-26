/* SuperLU, for the Fortran module daskr_superlu and for daskr_superlu_solver() of the C
 * interface. In C, because the layout of its structures depends on the version of SuperLU, and
 * on the size of its indices (int_t). Works with the sequential SuperLU, 5.3 or later. */
#include "daskr/daskr_superlu.h"

#ifdef DASKR_SUPERLU_DIR
#include <superlu/slu_ddefs.h>
#else
#include <slu_ddefs.h>
#endif
#include <float.h>
#include <math.h>
#include <stdlib.h>

typedef struct {
   int n;
   int_t *ap, *ai;                 /* pattern, from 0 */
   double *values, *scale;         /* the scaled matrix; largest element of each row */
   int *perm_c, *perm_r, *etree;
   superlu_options_t options;
   SuperMatrix a, ac, l, u;        /* matrix, matrix with permuted columns, factors */
   GlobalLU_t glu;
   SuperLUStat_t stat;
   int factorized;                 /* `l` and `u` exist */
   int reorder;                    /* use COLAMD for the next factorization */
} daskr_superlu;

static void free_factors(daskr_superlu *s)
{
   if (!s->factorized) return;
   Destroy_SuperNode_Matrix(&s->l);
   Destroy_CompCol_Matrix(&s->u);
   s->factorized = 0;
}

void daskr_superlu_free(void *handle)
{
   daskr_superlu *s = handle;
   if (s == NULL) return;
   free_factors(s);
   if (s->ac.Store != NULL) Destroy_CompCol_Permuted(&s->ac);
   if (s->a.Store != NULL) Destroy_SuperMatrix_Store(&s->a);
   if (s->stat.ops != NULL) StatFree(&s->stat);
   free(s->ap);
   free(s->ai);
   free(s->values);
   free(s->scale);
   free(s->perm_c);
   free(s->perm_r);
   free(s->etree);
   free(s);
}

/* Is the diagonal complete, and do at least half of the other elements (i, j) have their
 * counterpart (j, i)? `next` is a work array. */
static int nearly_symmetric(int n, const int_t *ap, const int_t *ai, int_t *next)
{
   int_t pairs = 0;
   for (int j = 0; j < n; j++) next[j] = ap[j];
   for (int j = 0; j < n; j++) {
      int diagonal = 0;
      for (int_t k = ap[j]; k < ap[j + 1]; k++) {
         const int_t i = ai[k];
         if (i == j) diagonal = 1;
         /* The rows `j` increase, so that each column `i` is searched only once */
         while (next[i] < ap[i + 1] && ai[next[i]] < j) next[i]++;
         if (i != j && next[i] < ap[i + 1] && ai[next[i]] == j) pairs++;
      }
      if (!diagonal) return 0;
   }
   return 2 * pairs >= ap[n] - n;
}

/* Orders the columns. `symmetric`: for the pattern of A + A', with the pivots on the diagonal
 * unless they are very small. It gives far fewer nonzeros in the factors of a grid or a
 * network, but far more if many pivots are not on the diagonal. Otherwise: COLAMD, with
 * partial pivoting. */
static void order(daskr_superlu *s, int symmetric)
{
   if (s->ac.Store != NULL) Destroy_CompCol_Permuted(&s->ac);
   s->ac.Store = NULL;
   set_default_options(&s->options);
   s->options.PrintStat = NO;
   if (symmetric) {
      s->options.SymmetricMode = YES;
      s->options.ColPerm = MMD_AT_PLUS_A;
      s->options.DiagPivotThresh = 0.001; /* as KLU */
   }
   get_perm_c(s->options.ColPerm, &s->a, s->perm_c);
   sp_preorder(&s->options, &s->a, s->perm_c, s->etree, &s->ac);
}

/* colptr and rowind count from `base`. If the result is NULL, memory ran out, and `*ierr` is
 * 1. (But if it runs out in SuperLU, that can stop the program.) */
void *daskr_superlu_create(int n, const int *colptr, const int *rowind, int base, int *ierr)
{
   const size_t size = (size_t)n + 1, nnz = (size_t)(colptr[n] - base);
   int_t *work = malloc(size * sizeof *work);
   daskr_superlu *s = calloc(1, sizeof *s);
   *ierr = 1;
   if (s != NULL) {
      s->n = n;
      s->ap = malloc(size * sizeof *s->ap);
      s->ai = malloc((nnz + 1) * sizeof *s->ai);
      s->values = calloc(nnz + 1, sizeof *s->values);
      s->scale = malloc(size * sizeof *s->scale);
      s->perm_c = malloc(size * sizeof *s->perm_c);
      s->perm_r = malloc(size * sizeof *s->perm_r);
      s->etree = malloc(size * sizeof *s->etree);
   }
   if (work == NULL || s == NULL || s->ap == NULL || s->ai == NULL || s->values == NULL ||
       s->scale == NULL || s->perm_c == NULL || s->perm_r == NULL || s->etree == NULL) {
      free(work);
      daskr_superlu_free(s);
      return NULL;
   }
   for (int j = 0; j <= n; j++) s->ap[j] = colptr[j] - base;
   for (size_t k = 0; k < nnz; k++) s->ai[k] = rowind[k] - base;
   StatInit(&s->stat);
   dCreate_CompCol_Matrix(&s->a, n, n, s->ap[n], s->values, s->ai, s->ap, SLU_NC, SLU_D,
                          SLU_GE);
   order(s, nearly_symmetric(n, s->ap, s->ai, work));
   free(work);
   *ierr = 0;
   return s;
}

/* Divides each row by its largest element: the algebraic equations often have another scale
 * than the differential ones, and the choice of the pivots depends on it. Returns 1 if a row
 * is zero, or an element is not finite. */
static int scale_rows(daskr_superlu *s, const double *elements)
{
   const int_t nnz = s->ap[s->n];
   for (int i = 0; i < s->n; i++) s->scale[i] = 0.0;
   for (int_t k = 0; k < nnz; k++) {
      const double size = fabs(elements[k]);
      if (!(size <= DBL_MAX)) return 1;
      if (size > s->scale[s->ai[k]]) s->scale[s->ai[k]] = size;
   }
   for (int i = 0; i < s->n; i++)
      if (s->scale[i] == 0.0) return 1;
   for (int_t k = 0; k < nnz; k++) s->values[k] = elements[k] / s->scale[s->ai[k]];
   return 0;
}

/* 0: success; 1: singular matrix or out of memory (which can also stop the program). The
 * pivots of the last factorization are not reused: with SuperLU that saves no time. */
int daskr_superlu_factorize(void *handle, const double *elements)
{
   daskr_superlu *s = handle;
   int_t info;
   int moved = 0;
   free_factors(s);
   if (scale_rows(s, elements)) return 1;
   if (s->reorder) order(s, 0);
   s->reorder = 0;
   dgstrf(&s->options, &s->ac, sp_ienv(2), sp_ienv(1), s->etree, NULL, 0, s->perm_c, s->perm_r,
          &s->l, &s->u, &s->glu, &s->stat, &info);
   s->factorized = info >= 0 && info <= s->n; /* else, memory ran out */
   if (info != 0) {
      free_factors(s);
      return 1;
   }
   /* With more than 5 % of the pivots not on the diagonal, COLAMD is better from now on */
   if (s->options.SymmetricMode == YES) {
      for (int i = 0; i < s->n; i++) moved += s->perm_r[i] != s->perm_c[i];
      s->reorder = moved > s->n / 20;
   }
   return 0;
}

int daskr_superlu_solve(void *handle, double *b)
{
   daskr_superlu *s = handle;
   DNformat store = {s->n, b};
   SuperMatrix x = {SLU_DN, SLU_D, SLU_GE, s->n, 1, &store};
   int info;
   for (int i = 0; i < s->n; i++) b[i] /= s->scale[i];
   dgstrs(NOTRANS, &s->l, &s->u, s->perm_c, s->perm_r, &x, &s->stat, &info);
   return info != 0;
}

/* ---- C interface -------------------------------------------------------------------------- */

static int c_initialize(const daskr_sparse_matrix *matrix, void *data, void **memory)
{
   int ierr;
   (void)data;
   *memory = daskr_superlu_create(matrix->neq, matrix->colptr, matrix->rowind, 0, &ierr);
   return ierr;
}

static int c_factorize(const daskr_sparse_matrix *matrix, void *memory)
{
   return daskr_superlu_factorize(memory, matrix->values);
}

static int c_solve(const daskr_sparse_matrix *matrix, double *b, void *memory)
{
   (void)matrix;
   return daskr_superlu_solve(memory, b);
}

daskr_linear_solver *daskr_superlu_solver(int neq, const int *colptr, const int *rowind,
                                          daskr_sparse_jac_fn jac)
{
   daskr_sparse_solver_functions f = {0};
   f.initialize = c_initialize;
   f.factorize = c_factorize;
   f.solve = c_solve;
   f.destroy = daskr_superlu_free;
   return daskr_sparse_solver(neq, colptr, rowind, jac, &f, NULL);
}
