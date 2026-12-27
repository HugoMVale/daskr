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

/* The factorization, as daskr_superlu.f90 gets it */
void daskr_superlu_functions(daskr_sparse_solver_functions *functions);

static daskr_sparse_solver_functions f;

enum { N = 120, NNZ_MAX = 6 * N };

typedef struct {
    int colptr[N + 1], rowind[NNZ_MAX];
    double values[NNZ_MAX];
} matrix;

/* The structure of the C interface */
static daskr_sparse_matrix view(const matrix *a)
{
    daskr_sparse_matrix m = {0};
    m.neq = N;
    m.nnz = a->colptr[N];
    m.colptr = a->colptr;
    m.rowind = a->rowind;
    m.values = a->values;
    return m;
}

static int initialize(const matrix *a, void **memory)
{
    const daskr_sparse_matrix m = view(a);
    return f.initialize(&m, NULL, memory);
}

static int factorize(void *memory, const matrix *a)
{
    const daskr_sparse_matrix m = view(a);
    return f.factorize(&m, memory);
}

/* Factorizes and solves; returns 1 if the solution is right. */
static int solves(void *memory, const matrix *a)
{
    const daskr_sparse_matrix m = view(a);
    double x[N], b[N] = {0.0}, error = 0.0;
    int j, k;

    for (j = 0; j < N; j++) x[j] = 1.0 + j % 7;
    for (j = 0; j < N; j++)
        for (k = a->colptr[j]; k < a->colptr[j + 1]; k++) b[a->rowind[k]] += a->values[k] * x[j];
    if (factorize(memory, a) != 0) return 0;
    if (f.solve(&m, b, memory) != 0) return 0;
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
    void *memory = NULL;
    double saved;
    int k, stored;

    daskr_superlu_functions(&f);
    badly_scaled(&a);
    CHECK(initialize(&a, &memory) == 0);
    CHECK(solves(memory, &a));

    /* Errors, and the same object afterwards */
    saved = a.values[10];
    a.values[10] = NAN;
    CHECK(factorize(memory, &a) == 1);
    a.values[10] = INFINITY;
    CHECK(factorize(memory, &a) == 1);
    a.values[10] = saved;
    CHECK(solves(memory, &a));
    for (k = 0; k < a.colptr[N]; k++)
        if (a.rowind[k] == 5) a.values[k] = 0.0; /* a row of zeros */
    CHECK(factorize(memory, &a) == 1);
    badly_scaled(&a);
    for (k = a.colptr[7]; k < a.colptr[8]; k++) a.values[k] = 0.0; /* a column of zeros */
    CHECK(factorize(memory, &a) == 1);
    badly_scaled(&a);
    CHECK(solves(memory, &a));
    f.destroy(memory);

    /* With `stored`, the second factorization changes the order of the columns */
    for (stored = 0; stored <= 1; stored++) {
        constrained(&a, stored);
        CHECK(initialize(&a, &memory) == 0);
        for (k = 0; k < 3; k++) CHECK(solves(memory, &a));
        f.destroy(memory);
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
