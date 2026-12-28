/* daskr_user_sparse_solver() against the banded solver, with a small dense LU as "library". */

#include "sparse_problems.h"

/* ---- The factorization --------------------------------------------------------------------- */

typedef struct {
    int ninitialize, ndestroy, nfactorize, nsolve;
    int fail_initialize, fail_factorize, fail_code;
} control;

typedef struct {
    control *c;
    const int *colptr, *rowind;
    const double *values;
    double *a;
    int *pivots;
} lu;

static void lu_destroy(void *memory)
{
    lu *m = memory;

    m->c->ndestroy++;
    CHECK(m->colptr[0] == 0); /* the pattern still exists */
    free(m->a);
    free(m->pivots);
    free(m);
}

static int lu_initialize(const daskr_sparse_matrix *matrix, void *data, void **memory)
{
    const size_t n = (size_t)matrix->neq;
    control *c = data;
    lu *m;

    if (c->fail_initialize != 0) return c->fail_initialize;
    c->ninitialize++;
    CHECK(matrix->colptr[0] == 0 && matrix->colptr[n] == matrix->nnz);
    m = calloc(1, sizeof *m);
    if (m == NULL) return 1;
    m->c = c;
    m->colptr = matrix->colptr;
    m->rowind = matrix->rowind;
    m->values = matrix->values;
    m->a = malloc(n * n * sizeof(double));
    m->pivots = malloc(n * sizeof(int));
    *memory = m;
    return 0;
}

static int lu_factorize(const daskr_sparse_matrix *matrix, void *memory)
{
    lu *m = memory;
    const int n = matrix->neq;
    double *a = m->a;
    int i, j, k;

    /* The arrays do not move */
    CHECK(m->colptr == matrix->colptr && m->rowind == matrix->rowind);
    CHECK(m->values == matrix->values);
    m->c->nfactorize++;
    if (m->c->nfactorize == m->c->fail_factorize) return m->c->fail_code;
    for (i = 0; i < n * n; i++) a[i] = 0.0;
    for (j = 0; j < n; j++)
        for (k = matrix->colptr[j]; k < matrix->colptr[j + 1]; k++)
            a[matrix->rowind[k] + j * n] = matrix->values[k];
    for (k = 0; k < n; k++) {
        int l = k;
        for (i = k + 1; i < n; i++)
            if (fabs(a[i + k * n]) > fabs(a[l + k * n])) l = i;
        m->pivots[k] = l;
        if (a[l + k * n] == 0.0) return 1;
        for (j = 0; j < n; j++) {
            const double t = a[l + j * n];
            a[l + j * n] = a[k + j * n];
            a[k + j * n] = t;
        }
        for (i = k + 1; i < n; i++) a[i + k * n] /= a[k + k * n];
        for (j = k + 1; j < n; j++)
            for (i = k + 1; i < n; i++) a[i + j * n] -= a[i + k * n] * a[k + j * n];
    }
    return 0;
}

static int lu_solve(const daskr_sparse_matrix *matrix, double *b, void *memory)
{
    lu *m = memory;
    const int n = matrix->neq;
    int i, k;

    m->c->nsolve++;
    for (k = 0; k < n; k++) {
        const double t = b[m->pivots[k]];
        b[m->pivots[k]] = b[k];
        b[k] = t;
    }
    for (k = 0; k < n; k++)
        for (i = k + 1; i < n; i++) b[i] -= b[k] * m->a[i + k * n];
    for (k = n - 1; k >= 0; k--) {
        b[k] /= m->a[k + k * n];
        for (i = 0; i < k; i++) b[i] -= b[k] * m->a[i + k * n];
    }
    return 0;
}

static daskr_user_sparse_functions lu_functions(void)
{
    daskr_user_sparse_functions f = {0};

    f.size = sizeof f;
    f.initialize = lu_initialize;
    f.factorize = lu_factorize;
    f.solve = lu_solve;
    f.destroy = lu_destroy;
    return f;
}

/* ---- Tests --------------------------------------------------------------------------------- */

static void test_problem(int web, int n, int use_jac)
{
    const double tol = 1.0e-6;
    const daskr_user_sparse_functions f = lu_functions();
    control c = {0};
    grid g = {0};
    daskr_linear_solver *banded, *sparse;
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
    sparse = daskr_user_sparse_solver(neq, colptr, rowind, use_jac ? heat_sparse_jac : NULL,
                                      &f, &c);
    CHECK(sparse != NULL);
    g.colptr = colptr;
    g.rowind = rowind;
    CHECK(grid_integrate(&g, sparse, tol, y2, &st2) == DASKR_TOUT_REACHED);
    CHECK(difference(neq, y1, y2) < 20.0 * tol);
    CHECK(c.ninitialize == c.ndestroy && c.ninitialize == 2);
    CHECK(c.nfactorize >= st2.nje && c.nsolve >= st2.nni);
    CHECK((g.njac > 0) == use_jac);
    /* Groups of columns: a few residuals for each matrix, not `neq` */
    CHECK(st2.nre - st2.nni <= (use_jac ? 2 : 2 + 14 * st2.nje));
    CHECK(st2.nre < st1.nre);
    daskr_linear_solver_destroy(banded);
    daskr_linear_solver_destroy(sparse);
    free(colptr);
    free(rowind);
    free(y1);
    free(y2);
}

/* The code of an integration of the heat equation (n = 5) with a pattern or table that is
   changed; -1000 - reason for an illegal input */
static int attempt(int neq, const int *colptr, const int *rowind,
                   const daskr_user_sparse_functions *f, control *c)
{
    grid g = {0};
    double y[25];
    daskr_statistics st;
    daskr_linear_solver *ls = daskr_user_sparse_solver(neq, colptr, rowind, NULL, f, c);
    int code;

    CHECK(ls != NULL);
    g.n = 5;
    code = grid_integrate(&g, ls, 1.0e-6, y, &st);
    daskr_linear_solver_destroy(ls);
    CHECK(c->ninitialize == c->ndestroy);
    return code;
}

static void test_failures(void)
{
    const int illegal_pattern = -1000 - DASKR_ILLEGAL_LINEAR_SOLVER;
    const int illegal_table = -1000 - DASKR_ILLEGAL_CALLBACK;
    daskr_user_sparse_functions f = lu_functions();
    control c = {0};
    grid g = {0};
    int *colptr, *rowind, k;

    g.n = 5;
    grid_pattern(&g, &colptr, &rowind);
    CHECK(attempt(25, colptr, rowind, &f, &c) == DASKR_TOUT_REACHED);

    /* The pattern */
    CHECK(attempt(24, colptr, rowind, &f, &c) == illegal_pattern);
    CHECK(attempt(0, colptr, rowind, &f, &c) == illegal_pattern);
    CHECK(attempt(-3, colptr, rowind, &f, &c) == illegal_pattern);
    CHECK(attempt(25, NULL, rowind, &f, &c) == illegal_pattern);
    CHECK(attempt(25, colptr, NULL, &f, &c) == illegal_pattern);
    colptr[0] = 1;
    CHECK(attempt(25, colptr, rowind, &f, &c) == illegal_pattern);
    colptr[0] = 0;
    k = colptr[25];
    colptr[25] = -5;
    CHECK(attempt(25, colptr, rowind, &f, &c) == illegal_pattern);
    colptr[25] = k;
    k = rowind[7];
    rowind[7] = 25;
    CHECK(attempt(25, colptr, rowind, &f, &c) == illegal_pattern);
    rowind[7] = -1;
    CHECK(attempt(25, colptr, rowind, &f, &c) == illegal_pattern);
    rowind[7] = k;

    /* The table */
    CHECK(attempt(25, colptr, rowind, NULL, &c) == illegal_table);
    f.factorize = NULL;
    CHECK(attempt(25, colptr, rowind, &f, &c) == illegal_table);
    f = lu_functions();
    f.solve = NULL;
    CHECK(attempt(25, colptr, rowind, &f, &c) == illegal_table);
    f = lu_functions();
    f.initialize = NULL;
    CHECK(attempt(25, colptr, rowind, &f, &c) == illegal_table);

    /* The functions */
    f = lu_functions();
    c.fail_initialize = 4;
    CHECK(attempt(25, colptr, rowind, &f, &c) == DASKR_OUT_OF_MEMORY);
    c.fail_initialize = -4;
    CHECK(attempt(25, colptr, rowind, &f, &c) == illegal_pattern);
    c.fail_initialize = 0;
    c.nfactorize = 0;
    c.fail_factorize = 3;
    c.fail_code = 4;
    CHECK(attempt(25, colptr, rowind, &f, &c) == DASKR_TOUT_REACHED);
    c.nfactorize = 0;
    c.fail_code = -4;
    CHECK(attempt(25, colptr, rowind, &f, &c) == DASKR_CALLBACK_STOP);
    CHECK(c.nfactorize == 3);
    free(colptr);
    free(rowind);
}

int main(void)
{
    test_problem(0, 9, 0);
    test_problem(0, 9, 1);
    test_problem(1, 6, 0);
    test_failures();

    if (nfail != 0) {
        printf("test_sparse: %d FAILED\n", nfail);
        return 1;
    }
    printf("test_sparse: all passed\n");
    return 0;
}
