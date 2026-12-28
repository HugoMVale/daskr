/* Linear solvers written in C (daskr_user_solver()):

   - a dense LU factorization, the algorithm of LINPACK, with the matrix of `jac` or by finite
     differences with daskr_eval_residual(): the same integration as with
     daskr_dense_solver(), which reproduces the original DASKR. With DASKR_STRICT=1 the
     results are compared bit by bit;
   - an iterative method, against the dense one;
   - the matrix of the library with a factorization written in C
     (daskr_user_dense_solver(), daskr_user_banded_solver());
   - a preconditioner written in C (daskr_user_preconditioner()), with the same functions;
   - the memory: each `initialize` has its `destroy`;
   - failures of each function, and illegal tables. */

#include "check.h"

#include <float.h>
#include <stdlib.h>

/* ---- Counters and faults, given to the solvers as their data ----------------------------- */

typedef struct {
    int finite_differences;
    int fail_initialize;          /* return value of `initialize` */
    int fail_setup, fail_solve;   /* number of the call that fails; 0: none */
    int fail_code;
    int ninitialize, ndestroy, nsetup, nsolve, nprecondition;
} control;

/* ---- Dense LU ---------------------------------------------------------------------------- */

typedef struct {
    control *c;
    int n;
    double *a, *y, *ydot, *r;
    int *pivots;
} dense;

static void dense_destroy(void *memory)
{
    dense *d = memory;

    d->c->ndestroy++;
    free(d->a);
    free(d->y);
    free(d->ydot);
    free(d->r);
    free(d->pivots);
    free(d);
}

static int dense_initialize(int neq, void *data, void **memory)
{
    control *c = data;
    size_t n = (size_t)neq;
    dense *d;

    CHECK(*memory == NULL);
    if (c->fail_initialize != 0) return c->fail_initialize;
    c->ninitialize++;
    d = calloc(1, sizeof *d);
    if (d == NULL) return 1;
    d->c = c;
    d->n = neq;
    d->a = malloc(n * n * sizeof(double));
    d->y = malloc(n * sizeof(double));
    d->ydot = malloc(n * sizeof(double));
    d->r = malloc(n * sizeof(double));
    d->pivots = malloc(n * sizeof(int));
    if (!d->a || !d->y || !d->ydot || !d->r || !d->pivots) {
        dense_destroy(d);
        return 1;
    }
    *memory = d;
    return 0;
}

/* The increment of the library */
static double increment(double y, double ydot, double h, double weight)
{
    double del = fmax(sqrt(DBL_EPSILON) * fmax(fabs(y), fabs(h * ydot)), 1.0 / weight);
    volatile double sum;

    del = copysign(del, h * ydot);
    sum = y + del;
    return sum - y;
}

static int dense_matrix(daskr_newton_system *s, dense *d)
{
    const int n = d->n;
    int i, j, ierr;

    if (!d->c->finite_differences) {
        for (i = 0; i < n * n; i++) d->a[i] = 0.0;
        return robertson_jac(n, s->t, s->y, s->ydot, s->cj, n, d->a, s->data);
    }
    memcpy(d->y, s->y, (size_t)n * sizeof(double));
    memcpy(d->ydot, s->ydot, (size_t)n * sizeof(double));
    for (j = 0; j < n; j++) {
        const double del = increment(s->y[j], s->ydot[j], s->h, s->weights[j]);
        const double delinv = 1.0 / del;

        d->y[j] = s->y[j] + del;
        d->ydot[j] = s->ydot[j] + s->cj * del;
        ierr = daskr_eval_residual(s, d->y, d->ydot, d->r);
        if (ierr != 0) return ierr;
        for (i = 0; i < n; i++) d->a[i + j * n] = (d->r[i] - s->residual[i]) * delinv;
        d->y[j] = s->y[j];
        d->ydot[j] = s->ydot[j];
    }
    return 0;
}

/* LU factorization of LINPACK */
static int lu_factorize(double *a, int n, int *pivots)
{
    int i, j, k, l;

    for (k = 0; k < n; k++) {
        double t;

        l = k;
        for (i = k + 1; i < n; i++)
            if (fabs(a[i + k * n]) > fabs(a[l + k * n])) l = i;
        pivots[k] = l;
        if (a[l + k * n] == 0.0) return 1;
        t = a[l + k * n];
        a[l + k * n] = a[k + k * n];
        a[k + k * n] = t;
        t = -1.0 / t;
        for (i = k + 1; i < n; i++) a[i + k * n] *= t;
        for (j = k + 1; j < n; j++) {
            t = a[l + j * n];
            a[l + j * n] = a[k + j * n];
            a[k + j * n] = t;
            for (i = k + 1; i < n; i++) a[i + j * n] += t * a[i + k * n];
        }
    }
    return 0;
}

static void lu_backsolve(const double *a, int n, const int *pivots, double *b)
{
    int i, k;

    for (k = 0; k < n; k++) {
        const int l = pivots[k];
        const double t = b[l];
        b[l] = b[k];
        b[k] = t;
        for (i = k + 1; i < n; i++) b[i] += t * a[i + k * n];
    }
    for (k = n - 1; k >= 0; k--) {
        b[k] /= a[k + k * n];
        for (i = 0; i < k; i++) b[i] += -b[k] * a[i + k * n];
    }
}

static int dense_setup(daskr_newton_system *s, void *memory)
{
    dense *d = memory;
    int ierr;

    CHECK(s->neq == d->n && s->residual != NULL && s->tolerance == 0.0 && s->h != 0.0);
    d->c->nsetup++;
    if (d->c->nsetup == d->c->fail_setup) return d->c->fail_code;
    ierr = dense_matrix(s, d);
    if (ierr != 0) return ierr;
    return lu_factorize(d->a, d->n, d->pivots);
}

static void dense_backsolve(const dense *d, double *b)
{
    lu_backsolve(d->a, d->n, d->pivots, b);
}

static int dense_solve(daskr_newton_system *s, double *b, void *memory)
{
    dense *d = memory;

    CHECK(s->neq == d->n && s->residual == NULL && s->h == 0.0);
    d->c->nsolve++;
    if (d->c->nsolve == d->c->fail_solve) return d->c->fail_code;
    dense_backsolve(d, b);
    return 0;
}

static int dense_precondition(daskr_newton_system *s, double *b, void *memory)
{
    dense *d = memory;

    (void)s;
    d->c->nprecondition++;
    dense_backsolve(d, b);
    return 0;
}

static daskr_user_solver_functions dense_functions(void)
{
    daskr_user_solver_functions f = {0};

    f.size = sizeof f;
    f.initialize = dense_initialize;
    f.setup = dense_setup;
    f.solve = dense_solve;
    f.destroy = dense_destroy;
    return f;
}

/* ---- Integration of Robertson's problem -------------------------------------------------- */

typedef struct {
    int code, detail;
    double y[3], ydot[3];
    daskr_statistics st;
} outcome;

static void set_config(daskr_config *config)
{
    static const double rtol[3] = {1.0e-6, 1.0e-6, 1.0e-6};
    static const double atol[3] = {1.0e-8, 1.0e-10, 1.0e-8};

    daskr_config_defaults(config, sizeof *config);
    config->ntol = 3;
    config->rtol = rtol;
    config->atol = atol;
}

static outcome robertson(const daskr_linear_solver *ls, int correct)
{
    static const int algebraic[3] = {0, 0, 1};
    outcome o = {0};
    daskr_solver *s = daskr_create();
    daskr_config config;
    double t, tout;
    int nres = 0;

    set_config(&config);
    if (correct) {
        config.initial_conditions = DASKR_IC_ALGEBRAIC;
        config.algebraic = algebraic;
    }
    o.y[0] = 1.0;
    o.y[2] = correct ? 0.1 : 0.0;
    o.ydot[0] = -0.04;
    o.ydot[1] = 0.04;
    o.code = daskr_initialize(s, robertson_res, 3, &config, NULL, 0, ls, &nres);
    if (o.code == 0) o.code = daskr_start(s, 0.0, o.y, o.ydot);
    if (o.code == 0 && correct) {
        o.code = daskr_correct_initial(s, 0.4, NULL, o.y, o.ydot);
        CHECK(fabs(o.y[2]) < 1.0e-6);
    }
    for (tout = 0.4; o.code >= 0 && tout < 5.0e5; tout *= 10.0) {
        do {
            o.code = daskr_solve(s, tout, NULL, &t, o.y, o.ydot, NULL);
        } while (o.code == DASKR_TOO_MANY_STEPS);
    }
    o.detail = daskr_status_detail(s);
    if (o.detail == 0 && o.code != DASKR_OUT_OF_MEMORY) {
        CHECK(daskr_get_statistics(s, &o.st, sizeof o.st) == DASKR_SUCCESS);
        /* Also those of daskr_eval_residual(). (The counters begin again after the
           calculation of the initial values.) */
        if (!correct) CHECK(nres == o.st.nre + o.st.nre_precond);
    }
    daskr_destroy(s);
    return o;
}

/* The integration with the functions `f`; every `initialize` must have its `destroy`. */
static outcome with_functions(const daskr_user_solver_functions *f, control *c, int correct)
{
    daskr_linear_solver *ls = daskr_user_solver(f, c);
    outcome o;

    CHECK(ls != NULL);
    CHECK(c->ninitialize == 0);
    o = robertson(ls, correct);
    CHECK(c->ninitialize == c->ndestroy);
    daskr_linear_solver_destroy(ls);
    CHECK(c->ninitialize == c->ndestroy);
    return o;
}

static void check_same(const outcome *a, const outcome *b)
{
    const char *strict = getenv("DASKR_STRICT");
    int i;

    CHECK(a->code == DASKR_TOUT_REACHED && b->code == DASKR_TOUT_REACHED);
    for (i = 0; i < 3; i++) CHECK(fabs(a->y[i] - b->y[i]) < 1.0e-5 * fabs(b->y[i]) + 1.0e-9);
    if (strict == NULL || strcmp(strict, "1") != 0) return;
    CHECK(memcmp(a->y, b->y, sizeof a->y) == 0);
    CHECK(memcmp(a->ydot, b->ydot, sizeof a->ydot) == 0);
    CHECK(a->st.nst == b->st.nst && a->st.nre == b->st.nre && a->st.nje == b->st.nje);
    CHECK(a->st.nni == b->st.nni && a->st.netf == b->st.netf && a->st.ncfn == b->st.ncfn);
}

static void test_dense(void)
{
    daskr_user_solver_functions f = dense_functions();
    int fd, correct;

    for (fd = 0; fd < 2; fd++) {
        daskr_linear_solver *ls = daskr_dense_solver(fd ? NULL : robertson_jac);

        for (correct = 0; correct < 2; correct++) {
            control c = {0};
            outcome mine, library;

            c.finite_differences = fd;
            library = robertson(ls, correct);
            f.precondition = correct && fd ? dense_precondition : NULL;
            mine = with_functions(&f, &c, correct);
            check_same(&mine, &library);
            CHECK(c.ninitialize == 2); /* daskr_initialize() and daskr_start() */
            if (!correct) CHECK(c.nsetup == mine.st.nje);
            CHECK((c.nprecondition > 0) == (f.precondition != NULL));
            CHECK(mine.st.nli == 0 && mine.st.nps == 0);
        }
        daskr_linear_solver_destroy(ls);
    }
}

/* ---- The matrix of the library, with the LU above ---------------------------------------- */

/* In `values` and `pivots`, without memory. The banded matrix of Robertson's problem has
   ml = mu = 2: it is copied to a dense one, which needs memory. */
static int custom_factorize(const daskr_matrix *m, void *memory)
{
    control *c = memory;

    CHECK(m->neq == 3 && m->ml == 2 && m->mu == 2 && m->ld == 3);
    c->nsetup++;
    if (c->nsetup == c->fail_setup) return c->fail_code;
    return lu_factorize(m->values, m->neq, m->pivots);
}

static int custom_solve(const daskr_matrix *m, double *b, void *memory)
{
    ((control *)memory)->nsolve++;
    lu_backsolve(m->values, m->neq, m->pivots, b);
    return 0;
}

static int band_initialize(const daskr_matrix *m, void *data, void **memory)
{
    CHECK(m->ml == 2 && m->mu == 2 && m->ld == 7 && m->values != NULL && m->pivots != NULL);
    return dense_initialize(m->neq, data, memory);
}

static int band_factorize(const daskr_matrix *m, void *memory)
{
    dense *d = memory;
    int i, j;

    d->c->nsetup++;
    for (j = 0; j < 3; j++)
        for (i = 0; i < 3; i++) d->a[i + 3 * j] = m->values[(i - j + m->ml + m->mu) + j * m->ld];
    return lu_factorize(d->a, 3, d->pivots);
}

static int band_solve(const daskr_matrix *m, double *b, void *memory)
{
    dense *d = memory;

    CHECK(m->neq == 3);
    d->c->nsolve++;
    dense_backsolve(d, b);
    return 0;
}

static int band_jac(int neq, double t, const double *y, const double *ydot, double cj,
                    int ldpd, double *pd, void *data)
{
    double a[9] = {0.0};
    int i, j;

    robertson_jac(neq, t, y, ydot, cj, 3, a, data);
    for (j = 0; j < 3; j++)
        for (i = 0; i < 3; i++) pd[(i - j + 4) + j * ldpd] = a[i + 3 * j];
    return 0;
}

static void test_custom(void)
{
    daskr_user_matrix_functions f = {0}, g = {0};
    int fd, k;

    f.size = g.size = sizeof f;
    f.factorize = custom_factorize;
    f.solve = custom_solve;
    g.initialize = band_initialize;
    g.factorize = band_factorize;
    g.solve = band_solve;
    g.destroy = dense_destroy;
    for (fd = 0; fd < 2; fd++) {
        daskr_linear_solver *ls = daskr_dense_solver(fd ? NULL : robertson_jac);
        outcome library = robertson(ls, 0), mine;
        control c = {0}, b = {0};

        daskr_linear_solver_destroy(ls);
        ls = daskr_user_dense_solver(fd ? NULL : robertson_jac, &f, &c);
        mine = robertson(ls, 0);
        check_same(&mine, &library);
        CHECK(c.nsetup == mine.st.nje && c.nsolve == mine.st.nni);
        daskr_linear_solver_destroy(ls);

        ls = daskr_user_banded_solver(2, 2, fd ? NULL : band_jac, &g, &b);
        mine = robertson(ls, 0);
        check_same(&mine, &library);
        CHECK(b.nsetup == mine.st.nje && b.nsolve == mine.st.nni);
        CHECK(b.ninitialize == 2 && b.ndestroy == 2);
        daskr_linear_solver_destroy(ls);
    }
    { /* Failures */
        control c = {0};
        outcome o;
        daskr_linear_solver *ls = daskr_user_dense_solver(NULL, &f, &c);

        c.fail_setup = 5;
        c.fail_code = 3;
        o = robertson(ls, 0);
        CHECK(o.code == DASKR_TOUT_REACHED && o.st.ncfn > 0);
        c.nsetup = 0;
        c.fail_code = -3;
        CHECK(robertson(ls, 0).code == DASKR_CALLBACK_STOP);
        daskr_linear_solver_destroy(ls);

        ls = daskr_user_banded_solver(2, 3, NULL, &g, &c);
        CHECK(robertson(ls, 0).detail == DASKR_ILLEGAL_MU);
        daskr_linear_solver_destroy(ls);
        ls = daskr_user_banded_solver(2, 2, NULL, &g, &c);
        c.fail_initialize = 1;
        CHECK(robertson(ls, 0).code == DASKR_OUT_OF_MEMORY);
        c.fail_initialize = -1;
        CHECK(robertson(ls, 0).detail == DASKR_ILLEGAL_LINEAR_SOLVER);
        daskr_linear_solver_destroy(ls);

        for (k = 0; k < 4; k++) { /* incomplete tables */
            daskr_user_matrix_functions h = g;
            if (k == 1) h.factorize = NULL;
            if (k == 2) h.solve = NULL;
            if (k == 3) h.initialize = NULL;
            ls = daskr_user_dense_solver(NULL, k == 0 ? NULL : &h, &c);
            CHECK(robertson(ls, 0).detail == DASKR_ILLEGAL_CALLBACK);
            daskr_linear_solver_destroy(ls);
            ls = daskr_user_banded_solver(2, 2, NULL, k == 0 ? NULL : &h, &c);
            CHECK(robertson(ls, 0).detail == DASKR_ILLEGAL_CALLBACK);
            daskr_linear_solver_destroy(ls);
        }
    }
}

/* ---- Iterative method: Gauss-Seidel for a chain, without `initialize` --------------------- */

#define N 20

static int chain_res(int neq, double t, const double *y, const double *ydot, double cj,
                     double *delta, void *data)
{
    int i;

    (void)t;
    (void)cj;
    (void)data;
    for (i = 0; i < neq; i++) {
        const double left = i > 0 ? y[i - 1] : 0.0, right = i < neq - 1 ? y[i + 1] : 0.0;
        delta[i] = ydot[i] - 50.0 * (left - 2.0 * y[i] + right) + y[i] * y[i];
    }
    return 0;
}

typedef struct {
    double diag[N];
    int nsetup, iterations, fail_code;
} sweeps;

static int sweeps_setup(daskr_newton_system *s, void *memory)
{
    sweeps *w = memory;
    int i;

    w->nsetup++;
    for (i = 0; i < s->neq; i++) w->diag[i] = s->cj + 100.0 + 2.0 * s->y[i];
    return 0;
}

static int sweeps_solve(daskr_newton_system *s, double *b, void *memory)
{
    sweeps *w = memory;
    const int n = s->neq;
    double x[N] = {0.0};
    int i, k;

    CHECK(s->tolerance > 0.0 && s->residual != NULL);
    CHECK(s->iterations == 0 && s->preconditioner_solves == 0);
    if (w->fail_code != 0) return w->fail_code;
    for (k = 0; k < 2000; k++) {
        double norm = 0.0;

        for (i = 0; i < n; i++) {
            const double left = i > 0 ? x[i - 1] : 0.0, right = i < n - 1 ? x[i + 1] : 0.0;
            const double new = (b[i] + 50.0 * (left + right)) / w->diag[i];
            norm += pow(s->weights[i] * (new - x[i]), 2);
            x[i] = new;
        }
        s->iterations++;
        s->preconditioner_solves += 2;
        w->iterations++;
        /* The error is larger than the change */
        if (sqrt(norm / n) < 0.05 * s->tolerance) break;
    }
    memcpy(b, x, (size_t)n * sizeof(double));
    return k < 2000 ? 0 : 1;
}

static int chain(const daskr_linear_solver *ls, double *y, daskr_statistics *st)
{
    const double rtol = 1.0e-6, atol = 1.0e-8;
    daskr_solver *s = daskr_create();
    daskr_config config;
    double ydot[N], zero[N] = {0.0}, t;
    int code, i;

    for (i = 0; i < N; i++) y[i] = sin(3.0 * (i + 1) / (N + 1));
    chain_res(N, 0.0, y, zero, 0.0, ydot, NULL);
    for (i = 0; i < N; i++) ydot[i] = -ydot[i];
    daskr_config_defaults(&config, sizeof config);
    config.ntol = 1;
    config.rtol = &rtol;
    config.atol = &atol;
    code = daskr_initialize(s, chain_res, N, &config, NULL, 0, ls, NULL);
    if (code == 0) code = daskr_start(s, 0.0, y, ydot);
    if (code == 0) code = daskr_solve(s, 0.2, NULL, &t, y, ydot, NULL);
    if (daskr_status_detail(s) == 0) CHECK(daskr_get_statistics(s, st, sizeof *st) == DASKR_SUCCESS);
    CHECK(code != DASKR_ILLEGAL_INPUT || daskr_status_detail(s) ==
          DASKR_ILLEGAL_KRYLOV_TOLERANCE);
    daskr_destroy(s);
    return code;
}

static void test_iterative(void)
{
    daskr_user_solver_functions f = {0};
    sweeps w = {0};
    daskr_linear_solver *ls;
    daskr_statistics st = {0};
    double y[N], reference[N];
    int i;

    CHECK(chain(NULL, reference, &st) == DASKR_TOUT_REACHED);
    f.size = sizeof f;
    f.iterative = -1; /* a boolean: any value but 0 */
    f.setup = sweeps_setup;
    f.solve = sweeps_solve;
    ls = daskr_user_solver(&f, &w); /* the functions receive &w */
    CHECK(chain(ls, y, &st) == DASKR_TOUT_REACHED);
    for (i = 0; i < N; i++) CHECK(fabs(y[i] - reference[i]) < 1.0e-5);
    CHECK(st.nli == w.iterations && st.nli > 0 && st.nps == 2 * st.nli);
    CHECK(st.nje == w.nsetup && st.nre < 5 * st.nst);
    w.fail_code = -3;
    CHECK(chain(ls, y, &st) == DASKR_PSOLVE_FAILED);
    w.fail_code = 3;
    CHECK(chain(ls, y, &st) == DASKR_KRYLOV_FAILED);
    daskr_linear_solver_destroy(ls);

    w.fail_code = 0;
    f.tolerance = 1.5;
    ls = daskr_user_solver(&f, &w);
    CHECK(chain(ls, y, &st) == DASKR_ILLEGAL_INPUT);
    daskr_linear_solver_destroy(ls);
}

/* ---- Failures ---------------------------------------------------------------------------- */

static void test_failures(void)
{
    daskr_user_solver_functions f = dense_functions();
    outcome o;

    { /* A positive value: a smaller step */
        control c = {0};
        c.fail_setup = 5;
        c.fail_code = 7;
        o = with_functions(&f, &c, 0);
        CHECK(o.code == DASKR_TOUT_REACHED && o.st.ncfn > 0);
    }
    {
        control c = {0};
        c.fail_solve = 9;
        c.fail_code = 7;
        o = with_functions(&f, &c, 0);
        CHECK(o.code == DASKR_TOUT_REACHED);
        CHECK(c.nsolve > 9);
    }
    { /* A negative value: stop */
        control c = {0};
        c.fail_setup = 5;
        c.fail_code = -7;
        o = with_functions(&f, &c, 0);
        CHECK(o.code == DASKR_CALLBACK_STOP && c.nsetup == 5);
    }
    {
        control c = {0};
        c.fail_solve = 9;
        c.fail_code = -7;
        o = with_functions(&f, &c, 0);
        CHECK(o.code == DASKR_CALLBACK_STOP && c.nsolve == 9);
    }
    { /* initialize: out of memory, or not possible. No `destroy`. */
        control c = {0};
        c.fail_initialize = 9;
        o = with_functions(&f, &c, 0);
        CHECK(o.code == DASKR_OUT_OF_MEMORY && c.ndestroy == 0);
        c.fail_initialize = -30;
        o = with_functions(&f, &c, 0);
        CHECK(o.code == DASKR_ILLEGAL_INPUT && o.detail == DASKR_ILLEGAL_LINEAR_SOLVER);
        CHECK(c.ndestroy == 0);
    }
    { /* The table: `solve` is required, and `destroy` needs `initialize` */
        control c = {0};
        daskr_linear_solver *ls = daskr_user_solver(NULL, NULL);
        o = robertson(ls, 0);
        CHECK(o.code == DASKR_ILLEGAL_INPUT && o.detail == DASKR_ILLEGAL_CALLBACK);
        daskr_linear_solver_destroy(ls);
        f.solve = NULL;
        o = with_functions(&f, &c, 0);
        CHECK(o.code == DASKR_ILLEGAL_INPUT && o.detail == DASKR_ILLEGAL_CALLBACK);
        f = dense_functions();
        f.initialize = NULL;
        o = with_functions(&f, &c, 0);
        CHECK(o.code == DASKR_ILLEGAL_INPUT && o.detail == DASKR_ILLEGAL_CALLBACK);
    }
}

/* ---- Preconditioner: the dense LU, with which GMRES converges at once -------------------- */

static int precond_solve(daskr_newton_system *s, double *b, void *memory)
{
    dense *d = memory;

    CHECK(s->neq == d->n && s->residual != NULL && s->tolerance > 0.0 && s->h == 0.0);
    s->iterations += 1000; /* no effect: the counts are those of the linear solver */
    d->c->nsolve++;
    if (d->c->nsolve == d->c->fail_solve) return d->c->fail_code;
    dense_backsolve(d, b);
    return 0;
}

static outcome preconditioned(const daskr_user_preconditioner_functions *f, control *c)
{
    daskr_preconditioner *p = daskr_user_preconditioner(f, c);
    daskr_linear_solver *ls = daskr_krylov_solver(p, NULL);
    outcome o;

    CHECK(p != NULL && ls != NULL);
    daskr_preconditioner_destroy(p);
    o = robertson(ls, 0);
    daskr_linear_solver_destroy(ls);
    CHECK(c->ninitialize == c->ndestroy);
    return o;
}

static void test_preconditioner(void)
{
    daskr_user_preconditioner_functions f = {0};
    daskr_linear_solver *ls = daskr_dense_solver(robertson_jac);
    outcome reference = robertson(ls, 0), o;
    int fd, i;

    daskr_linear_solver_destroy(ls);
    f.size = sizeof f;
    f.initialize = dense_initialize;
    f.setup = dense_setup;
    f.solve = precond_solve;
    f.destroy = dense_destroy;
    for (fd = 0; fd < 2; fd++) {
        control c = {0};
        c.finite_differences = fd;
        o = preconditioned(&f, &c);
        CHECK(o.code == DASKR_TOUT_REACHED);
        for (i = 0; i < 3; i++)
            CHECK(fabs(o.y[i] - reference.y[i]) < 1.0e-3 * fabs(reference.y[i]) + 1.0e-7);
        CHECK(c.ninitialize == 2 && c.nsetup == o.st.nje && c.nsolve == o.st.nps);
        CHECK(o.st.nli > 0 && o.st.nli < 3 * o.st.nni);
        CHECK(o.st.nre_precond == (fd ? 3 * o.st.nje : 0)); /* daskr_eval_residual() */
    }
    {
        control c = {0};
        c.fail_setup = 5;
        c.fail_code = 7;
        o = preconditioned(&f, &c);
        CHECK(o.code == DASKR_TOUT_REACHED && o.st.ncfn > 0);
    }
    {
        control c = {0};
        c.fail_solve = 9;
        c.fail_code = -7;
        o = preconditioned(&f, &c);
        CHECK(o.code == DASKR_PSOLVE_FAILED && c.nsolve == 9);
    }
    {
        control c = {0};
        c.fail_initialize = 9;
        o = preconditioned(&f, &c);
        CHECK(o.code == DASKR_OUT_OF_MEMORY && c.ndestroy == 0);
        c.fail_initialize = -1;
        o = preconditioned(&f, &c);
        CHECK(o.code == DASKR_ILLEGAL_INPUT && o.detail == DASKR_ILLEGAL_PRECONDITIONER);
    }
    {
        control c = {0};
        f.solve = NULL;
        o = preconditioned(&f, &c);
        CHECK(o.code == DASKR_ILLEGAL_INPUT && o.detail == DASKR_ILLEGAL_CALLBACK);
        o = preconditioned(NULL, &c);
        CHECK(o.code == DASKR_ILLEGAL_INPUT && o.detail == DASKR_ILLEGAL_CALLBACK);
        f.solve = precond_solve;
        f.initialize = NULL;
        o = preconditioned(&f, &c);
        CHECK(o.code == DASKR_ILLEGAL_INPUT && o.detail == DASKR_ILLEGAL_CALLBACK);
    }
}

/* One object for two handles and several integrations: each one has its own memory. */
static void test_copies(void)
{
    daskr_user_solver_functions f = dense_functions();
    control c = {0};
    daskr_linear_solver *ls = daskr_user_solver(&f, &c);
    daskr_solver *s[2];
    daskr_config config;
    double y[2][3], t;
    int i, k;

    set_config(&config);
    for (k = 0; k < 2; k++) {
        s[k] = daskr_create();
        CHECK(daskr_initialize(s[k], robertson_res, 3, &config, NULL, 0, ls, NULL) == 0);
    }
    daskr_linear_solver_destroy(ls);
    CHECK(c.ninitialize == 2 && c.ndestroy == 0);
    for (i = 1; i <= 3; i++) {
        for (k = 0; k < 2; k++) {
            double y0[3] = {1.0, 0.0, 0.0}, yd0[3] = {-0.04, 0.04, 0.0};
            CHECK(daskr_start(s[k], 0.0, y0, yd0) == 0);
        }
        CHECK(c.ninitialize - c.ndestroy == 2);
        for (k = 0; k < 2; k++) {
            double ydot[3];
            CHECK(daskr_solve(s[k], 4.0 * i, NULL, &t, y[k], ydot, NULL) ==
                  DASKR_TOUT_REACHED);
        }
        CHECK(memcmp(y[0], y[1], sizeof y[0]) == 0);
    }
    daskr_destroy(s[0]);
    CHECK(c.ninitialize - c.ndestroy == 1);
    daskr_destroy(s[1]);
    CHECK(c.ninitialize == c.ndestroy);
}

int main(void)
{
    test_dense();
    test_custom();
    test_iterative();
    test_failures();
    test_preconditioner();
    test_copies();

    if (nfail != 0) {
        printf("test_user_solver: %d FAILED\n", nfail);
        return 1;
    }
    printf("test_user_solver: all passed\n");
    return 0;
}
