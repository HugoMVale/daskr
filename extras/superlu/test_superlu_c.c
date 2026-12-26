/* daskr_superlu_solver() against the banded solver, on the heat equation and the food web; and
 * the factorization alone, with matrices that are difficult for it. */

#include "sparse_problems.h"

#include <daskr/daskr_superlu.h>

static void test_problem(int web, int n, int use_jac)
{
    const double tol = 1.0e-6;
    grid g = {0};
    daskr_linear_solver *banded, *superlu;
    daskr_statistics st1 = {0}, st2 = {0};
    double *y1, *y2;
    int *colptr, *rowind, neq;

    g.web = web;
    g.n = n;
    neq = grid_neq(&g);
    y1 = malloc((size_t)neq * sizeof(double));
    y2 = malloc((size_t)neq * sizeof(double));
    banded = daskr_banded_solver(grid_bandwidth(&g), grid_bandwidth(&g), NULL);
    CHECK(grid_integrate(&g, banded, tol, y1, &st1) == DASKR_TOUT_REACHED);
    grid_pattern(&g, &colptr, &rowind);
    superlu = daskr_superlu_solver(neq, colptr, rowind, use_jac ? heat_sparse_jac : NULL);
    CHECK(superlu != NULL);
    g.colptr = colptr;
    g.rowind = rowind;
    CHECK(grid_integrate(&g, superlu, tol, y2, &st2) == DASKR_TOUT_REACHED);
    CHECK(difference(neq, y1, y2) < 20.0 * tol);
    printf("%s, %d equations: difference %.1e, steps %ld and %ld\n", web ? "food web" : "heat",
           neq, difference(neq, y1, y2), (long)st1.nst,
           (long)st2.nst);
    daskr_linear_solver_destroy(banded);
    daskr_linear_solver_destroy(superlu);
    free(colptr);
    free(rowind);
    free(y1);
    free(y2);
}

/* The factorization, as daskr_superlu.f90 calls it */
void *daskr_superlu_create(int n, const int *colptr, const int *rowind, int base, int *ierr);
int daskr_superlu_factorize(void *handle, const double *elements);
int daskr_superlu_solve(void *handle, double *b);
void daskr_superlu_free(void *handle);

enum { N = 120, NNZ_MAX = 6 * N };

typedef struct {
    int colptr[N + 1], rowind[NNZ_MAX];
    double values[NNZ_MAX];
} matrix;

/* Factorizes and solves; returns 1 if the solution is right. */
static int solves(void *handle, const matrix *a)
{
    double x[N], b[N] = {0.0}, error = 0.0;
    int j, k;

    for (j = 0; j < N; j++) x[j] = 1.0 + j % 7;
    for (j = 0; j < N; j++)
        for (k = a->colptr[j]; k < a->colptr[j + 1]; k++) b[a->rowind[k]] += a->values[k] * x[j];
    if (daskr_superlu_factorize(handle, a->values) != 0) return 0;
    if (daskr_superlu_solve(handle, b) != 0) return 0;
    for (j = 0; j < N; j++) error = fmax(error, fabs(b[j] - x[j]));
    return error < 1.0e-9;
}

static void add(matrix *a, int *nnz, int row, double value)
{
    a->rowind[*nnz] = row;
    a->values[(*nnz)++] = value;
}

/* Tridiagonal, with the rows multiplied by very different numbers */
static void badly_scaled(matrix *a)
{
    int j, row, nnz = 0;

    for (j = 0; j < N; j++) {
        a->colptr[j] = nnz;
        for (row = j - 1; row <= j + 1; row++)
            if (row >= 0 && row < N)
                add(a, &nnz, row, (row == j ? 3.0 : -1.0) * pow(10.0, row % 17 - 8));
    }
    a->colptr[N] = nnz;
}

/* | T  C |   T: tridiagonal; C: each constraint contains two of the unknowns. As in problems
   | C' 0 |   of index 2, the diagonal has zeros: in the pattern (`stored`), or outside of it */
static void constrained(matrix *a, int stored)
{
    const int m = 2 * N / 3;
    int j, row, nnz = 0;

    for (j = 0; j < N; j++) {
        a->colptr[j] = nnz;
        if (j < m) {
            for (row = j - 1; row <= j + 1; row++)
                if (row >= 0 && row < m) add(a, &nnz, row, row == j ? 3.0 : -1.0);
            add(a, &nnz, m + j / 2, 1.0 + j % 2);
        } else {
            add(a, &nnz, 2 * (j - m), 1.0);
            add(a, &nnz, 2 * (j - m) + 1, 2.0);
            if (stored) add(a, &nnz, j, 0.0);
        }
    }
    a->colptr[N] = nnz;
}

static void test_factorization(void)
{
    static matrix a;
    void *handle;
    double saved;
    int ierr, k, stored;

    badly_scaled(&a);
    handle = daskr_superlu_create(N, a.colptr, a.rowind, 0, &ierr);
    CHECK(ierr == 0);
    CHECK(solves(handle, &a));

    /* Errors, and the same object afterwards */
    saved = a.values[10];
    a.values[10] = NAN;
    CHECK(daskr_superlu_factorize(handle, a.values) == 1);
    a.values[10] = INFINITY;
    CHECK(daskr_superlu_factorize(handle, a.values) == 1);
    a.values[10] = saved;
    CHECK(solves(handle, &a));
    for (k = 0; k < a.colptr[N]; k++)
        if (a.rowind[k] == 5) a.values[k] = 0.0; /* a row of zeros */
    CHECK(daskr_superlu_factorize(handle, a.values) == 1);
    badly_scaled(&a);
    for (k = a.colptr[7]; k < a.colptr[8]; k++) a.values[k] = 0.0; /* a column of zeros */
    CHECK(daskr_superlu_factorize(handle, a.values) == 1);
    badly_scaled(&a);
    CHECK(solves(handle, &a));
    daskr_superlu_free(handle);

    /* With `stored`, the second factorization changes the order of the columns */
    for (stored = 0; stored <= 1; stored++) {
        constrained(&a, stored);
        handle = daskr_superlu_create(N, a.colptr, a.rowind, 0, &ierr);
        CHECK(ierr == 0);
        for (k = 0; k < 3; k++) CHECK(solves(handle, &a));
        daskr_superlu_free(handle);
    }
}

int main(void)
{
    test_factorization();
    test_problem(0, 20, 0);
    test_problem(0, 20, 1);
    test_problem(1, 12, 0);

    if (nfail != 0) {
        printf("test_superlu_c: %d FAILED\n", nfail);
        return 1;
    }
    printf("test_superlu_c: all passed\n");
    return 0;
}
