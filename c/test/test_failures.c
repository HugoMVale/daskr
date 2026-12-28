/* What happens after failures: calls after a fatal status, calls of the API from the functions
   of a linear solver, failures of a user-written solver in the calculation of the initial
   values, wrong return values, and sizes at the limits. */

#include "check.h"

#include <limits.h>
#include <stddef.h>
#include <stdlib.h>

/* y1' = -y1 + y2 - 4, 0 = y2 - 4 - y1: consistent with y1 = 1: y2 = 5, y1' = 0 */
typedef struct {
    int ncalls, fail_at, code;
} control;

static int res(int neq, double t, const double *y, const double *ydot, double cj, double *delta,
               void *data)
{
    control *c = data;
    int i;

    (void)t;
    (void)cj;
    if (c != NULL && ++c->ncalls == c->fail_at) return c->code;
    if (neq == 1) {
        delta[0] = ydot[0] + y[0];
        return 0;
    }
    delta[0] = ydot[0] + y[0] - y[1] + 4.0;
    delta[1] = y[1] - 4.0 - y[0];
    for (i = 2; i < neq; i++)
        delta[i] = ydot[i] + y[i] - 0.1 * y[i - 1] - (i > 3 ? 0.05 * y[i - 2] : 0.0);
    return 0;
}

static void set_config(daskr_config *config)
{
    static const double tol = 1.0e-6;

    daskr_config_defaults(config, sizeof *config);
    config->ntol = 1;
    config->rtol = &tol;
    config->atol = &tol;
}

/* A fatal status: the next calls are refused until daskr_start(). (They solved with a matrix
   that was never factorized, and wrote outside of the arrays.) */
static void test_after_failure(void)
{
    int kind, code;

    for (kind = 0; kind < 4; kind++) {
        control c = {0, 2, 0};
        daskr_solver *s = daskr_create();
        daskr_preconditioner *p = daskr_banded_preconditioner(1, 1);
        daskr_linear_solver *ls = kind == 0   ? NULL
                                  : kind == 1 ? daskr_banded_solver(1, 1, NULL)
                                              : daskr_krylov_solver(kind == 2 ? NULL : p, NULL);
        daskr_config config;
        daskr_statistics st;
        double y[2] = {1.0, 5.0}, ydot[2] = {0.0, 0.0}, t = -1.0;
        int k;

        c.code = -3;
        set_config(&config);
        CHECK(daskr_initialize(s, res, 2, &config, NULL, 0, ls, &c) == 0);
        CHECK(daskr_start(s, 0.0, y, ydot) == 0);
        code = daskr_solve(s, 1.0, NULL, &t, y, ydot, NULL);
        CHECK(code == DASKR_CALLBACK_STOP);
        for (k = 0; k < 3; k++) {
            t = -1.0;
            code = k == 0   ? daskr_solve(s, 1.0, NULL, &t, y, ydot, NULL)
                   : k == 1 ? daskr_step(s, 1.0, NULL, &t, y, ydot, NULL)
                            : daskr_set_max_step(s, 1.0);
            CHECK(code == DASKR_ILLEGAL_INPUT && t == -1.0);
            CHECK(daskr_status_detail(s) == DASKR_ILLEGAL_AFTER_FAILURE);
        }
        CHECK(strstr(daskr_message(s), "call start") != NULL);
        CHECK(daskr_get_statistics(s, &st, sizeof st) == 0 && st.nst < 2);
        y[0] = 1.0;
        y[1] = 5.0;
        ydot[0] = ydot[1] = 0.0;
        CHECK(daskr_start(s, 0.0, y, ydot) == 0);
        CHECK(daskr_solve(s, 1.0, NULL, &t, y, ydot, NULL) == DASKR_TOUT_REACHED);
        CHECK(fabs(y[1] - 5.0) < 1.0e-5);
        daskr_linear_solver_destroy(ls);
        daskr_preconditioner_destroy(p);
        daskr_destroy(s);
    }
}

/* ---- A user-written solver -------------------------------------------------------------- */

typedef struct {
    daskr_solver *s; /* the handle for the reentrant calls, or NULL */
    int ncalls, ninitialize, ndestroy;
    int initialize_code, at; /* `at`: number of the call of `initialize` that returns it */
    int solve_code, precondition_code;
    double cj, tolerance;
} diagonal;

/* Every function must be refused */
static void call_everything(diagonal *d)
{
    double y[2] = {1.0, 5.0}, ydot[2] = {0.0, 0.0}, t;
    daskr_config config;
    daskr_statistics st;

    if (d->s == NULL) return;
    set_config(&config);
    d->ncalls++;
    CHECK(daskr_initialize(d->s, res, 2, &config, NULL, 0, NULL, NULL) == DASKR_ILLEGAL_INPUT);
    CHECK(daskr_status_detail(d->s) == DASKR_ILLEGAL_REENTRANT_CALL);
    CHECK(daskr_start(d->s, 0.0, y, ydot) == DASKR_ILLEGAL_INPUT);
    CHECK(daskr_correct_initial(d->s, 1.0, NULL, y, ydot) == DASKR_ILLEGAL_INPUT);
    CHECK(daskr_solve(d->s, 1.0, NULL, &t, y, ydot, NULL) == DASKR_ILLEGAL_INPUT);
    CHECK(daskr_step(d->s, 1.0, NULL, &t, y, ydot, NULL) == DASKR_ILLEGAL_INPUT);
    CHECK(daskr_get_statistics(d->s, &st, sizeof st) == DASKR_ILLEGAL_INPUT);
    CHECK(daskr_status_detail(d->s) == DASKR_ILLEGAL_REENTRANT_CALL);
    daskr_destroy(d->s); /* ignored */
}

static int diagonal_initialize(int neq, void *data, void **memory)
{
    diagonal *d = data;

    (void)neq;
    d->ninitialize++;
    call_everything(d);
    *memory = d;
    return d->ninitialize == d->at ? d->initialize_code : 0;
}

static void diagonal_destroy(void *memory)
{
    diagonal *d = memory;

    d->ndestroy++;
    call_everything(d);
}

static int diagonal_setup(daskr_newton_system *system, void *memory)
{
    ((diagonal *)memory)->cj = system->cj;
    return 0;
}

/* The matrix is (cj + 1, -1; -1, 1) */
static int diagonal_solve(daskr_newton_system *system, double *b, void *memory)
{
    const diagonal *d = memory;
    double r[8];

    if (d->solve_code != 0) {
        b[0] = b[1] = 0.0; /* must not be taken for a solution */
        return d->solve_code;
    }
    CHECK(daskr_eval_residual(system, system->y, system->ydot, r) == 0);
    b[0] = (b[0] + b[1]) / d->cj;
    b[1] += b[0];
    return 0;
}

static int diagonal_precondition(daskr_newton_system *system, double *b, void *memory)
{
    diagonal *d = memory;

    if (d->precondition_code != 0) return d->precondition_code;
    return diagonal_solve(system, b, memory);
}

static daskr_linear_solver *make(diagonal *d, int iterative)
{
    daskr_user_solver_functions f = {0};

    f.size = sizeof f;
    f.iterative = iterative;
    f.tolerance = d->tolerance;
    f.initialize = diagonal_initialize;
    f.setup = diagonal_setup;
    f.solve = diagonal_solve;
    f.precondition = diagonal_precondition;
    f.destroy = diagonal_destroy;
    return daskr_user_solver(&f, d);
}

/* `initialize` and `destroy` run in daskr_initialize(), daskr_start() and daskr_destroy() */
static void test_reentrant(void)
{
    diagonal d = {0};
    daskr_linear_solver *ls = make(&d, 0);
    daskr_solver *s = daskr_create();
    daskr_config config;
    double y[2] = {1.0, 5.0}, ydot[2] = {0.0, 0.0}, t;
    int k;

    d.s = s;
    set_config(&config);
    for (k = 0; k < 2; k++) {
        CHECK(daskr_initialize(s, res, 2, &config, NULL, 0, ls, NULL) == 0);
        CHECK(daskr_start(s, 0.0, y, ydot) == 0);
        CHECK(daskr_solve(s, 1.0, NULL, &t, y, ydot, NULL) == DASKR_TOUT_REACHED);
    }
    daskr_destroy(s);
    daskr_linear_solver_destroy(ls);
    CHECK(d.ninitialize == 4 && d.ndestroy == 4 && d.ncalls == 8);
}

/* Return values of `initialize` */
static void test_initialize_codes(void)
{
    static const int codes[4] = {INT_MIN, -2, 1, INT_MAX};
    int k, at;

    for (k = 0; k < 4; k++) {
        for (at = 1; at <= 2; at++) { /* in daskr_initialize(), in daskr_start() */
            diagonal d = {0};
            daskr_linear_solver *ls = make(&d, 0);
            daskr_solver *s = daskr_create();
            daskr_config config;
            double y[2] = {1.0, 5.0}, ydot[2] = {0.0, 0.0};
            int code;

            d.initialize_code = codes[k];
            d.at = at;
            set_config(&config);
            code = daskr_initialize(s, res, 2, &config, NULL, 0, ls, NULL);
            if (at == 2) {
                CHECK(code == 0);
                code = daskr_start(s, 0.0, y, ydot);
            }
            if (codes[k] > 0) {
                CHECK(code == DASKR_OUT_OF_MEMORY);
            } else {
                CHECK(code == DASKR_ILLEGAL_INPUT);
                CHECK(daskr_status_detail(s) == DASKR_ILLEGAL_LINEAR_SOLVER);
            }
            daskr_destroy(s);
            daskr_linear_solver_destroy(ls);
        }
    }
}

/* Failures in the calculation of the initial values: never a success with wrong values */
static void test_initial_values(void)
{
    static const int algebraic[2] = {0, 1};
    int iterative, k;

    for (iterative = 0; iterative < 2; iterative++) {
        for (k = 0; k < 5; k++) {
            diagonal d = {0};
            control c = {0, 0, 0};
            daskr_linear_solver *ls = make(&d, iterative);
            daskr_solver *s = daskr_create();
            daskr_config config;
            daskr_statistics st;
            double y[2] = {1.0, 0.0}, ydot[2] = {0.0, 0.0};
            int code;

            if (k == 1) d.solve_code = -1;
            if (k == 2) d.solve_code = 1;
            if (k == 3) d.precondition_code = -1;
            if (k == 4) d.precondition_code = 1;
            set_config(&config);
            config.initial_conditions = DASKR_IC_ALGEBRAIC;
            config.algebraic = algebraic;
            CHECK(daskr_initialize(s, res, 2, &config, NULL, 0, ls, &c) == 0);
            CHECK(daskr_start(s, 0.0, y, ydot) == 0);
            code = daskr_correct_initial(s, 1.0, NULL, y, ydot);
            if (k == 0) {
                CHECK(code == DASKR_INITIAL_CONDITIONS);
                CHECK(fabs(y[1] - 5.0) < 1.0e-4 && fabs(ydot[0]) < 1.0e-4);
                /* Every residual is counted, also those of daskr_eval_residual() */
                CHECK(daskr_get_statistics(s, &st, sizeof st) == 0);
                CHECK(st.nre == c.ncalls);
            } else {
                CHECK(code == DASKR_INITIAL_CONDITIONS_FAILED);
            }
            daskr_destroy(s);
            daskr_linear_solver_destroy(ls);
        }
    }
}

/* ---- Limits ----------------------------------------------------------------------------- */

static int precond_initialize(int neq, void *data, void **memory)
{
    int *n = data;
    (void)neq;
    *memory = data;
    return ++*n == 2 ? -1 : 0;
}

static int precond_solve(daskr_newton_system *system, double *b, void *memory)
{
    (void)system;
    (void)b;
    (void)memory;
    return 0;
}

static void test_limits(void)
{
    daskr_solver *s = daskr_create();
    daskr_config config;
    daskr_ilu_options ilu;
    daskr_preconditioner *p;
    daskr_linear_solver *ls;
    double y[4] = {1.0, 5.0, 0.0, 0.0}, ydot[4] = {0.0}, t;
    int n = 0, k;
    const int rowind[4] = {0, 1, 2, 3};
    const int big[5] = {0, 1, 2, 3, 100000000}, falling[5] = {0, 3, 1, 3, 4};
    const int large[5] = {INT_MAX, INT_MIN, 0, 0, 4};

    set_config(&config);

    /* The largest integer */
    CHECK(daskr_initialize(s, res, INT_MAX, &config, NULL, 0, NULL, NULL) ==
          DASKR_OUT_OF_MEMORY);

    /* A preconditioner that fails in daskr_start(): the reason of the C interface */
    {
        daskr_user_preconditioner_functions f = {0};
        f.size = sizeof f;
        f.initialize = precond_initialize;
        f.solve = precond_solve;
        p = daskr_user_preconditioner(&f, &n);
        ls = daskr_krylov_solver(p, NULL);
        CHECK(daskr_initialize(s, res, 2, &config, NULL, 0, ls, NULL) == 0);
        CHECK(daskr_start(s, 0.0, y, ydot) == DASKR_ILLEGAL_INPUT);
        CHECK(daskr_status_detail(s) == DASKR_ILLEGAL_PRECONDITIONER);
        daskr_linear_solver_destroy(ls);
        daskr_preconditioner_destroy(p);
    }

    /* ILU: large half-bandwidths mean the full width; too little space has its own status */
    for (k = 0; k < 4; k++) {
        const int width = k == 0 ? 4 : INT_MAX - (k - 1);
        daskr_ilu_options_defaults(&ilu, sizeof ilu);
        ilu.ml = width;
        ilu.mu = k == 1 ? 1 : width;
        ilu.lenpfac = 4;
        ilu.lenplufac = 4;
        ilu.lfil = 4;
        p = daskr_ilu_preconditioner(&ilu);
        ls = daskr_krylov_solver(p, NULL);
        y[0] = 1.0;
        y[1] = 5.0;
        y[2] = y[3] = ydot[0] = ydot[1] = ydot[3] = 0.0;
        ydot[2] = 0.5;
        CHECK(daskr_initialize(s, res, 4, &config, NULL, 0, ls, NULL) == 0);
        CHECK(daskr_start(s, 0.0, y, ydot) == 0);
        CHECK(daskr_solve(s, 1.0, NULL, &t, y, ydot, NULL) == DASKR_TOUT_REACHED);
        daskr_linear_solver_destroy(ls);
        daskr_preconditioner_destroy(p);
    }
    {
        enum { N = 30 };
        double u[N], udot[N];

        daskr_ilu_options_defaults(&ilu, sizeof ilu);
        ilu.ml = ilu.mu = 2;
        ilu.lenpfac = 2; /* there are almost 3 elements in each row */
        ilu.lenplufac = 2;
        ilu.lfil = 5;
        p = daskr_ilu_preconditioner(&ilu);
        ls = daskr_krylov_solver(p, NULL);
        for (k = 0; k < N; k++) {
            u[k] = 1.0;
            udot[k] = k > 3 ? -0.85 : -0.9;
        }
        u[1] = 5.0;
        udot[0] = udot[1] = 0.0;
        udot[2] = -0.5;
        CHECK(daskr_initialize(s, res, N, &config, NULL, 0, ls, NULL) == 0);
        CHECK(daskr_start(s, 0.0, u, udot) == 0);
        k = daskr_solve(s, 1.0, NULL, &t, u, udot, NULL);
        CHECK(k == DASKR_PRECONDITIONER_SPACE);
        CHECK(strstr(daskr_message(s), "lenpfac") != NULL);
        CHECK(strcmp(daskr_status_string(DASKR_PRECONDITIONER_SPACE),
                     "DASKR_PRECONDITIONER_SPACE") == 0);
        /* Also in the calculation of the initial values */
        config.initial_conditions = DASKR_IC_Y;
        CHECK(daskr_initialize(s, res, N, &config, NULL, 0, ls, NULL) == 0);
        CHECK(daskr_start(s, 0.0, u, udot) == 0);
        CHECK(daskr_correct_initial(s, 1.0, NULL, NULL, NULL) == DASKR_PRECONDITIONER_SPACE);
        daskr_linear_solver_destroy(ls);
        daskr_preconditioner_destroy(p);
    }

    /* Column pointers that would read outside of `rowind` */
    for (k = 0; k < 3; k++) {
        daskr_user_sparse_functions f = {0};
        f.size = sizeof f;
        f.factorize = (int (*)(const daskr_sparse_matrix *, void *))NULL;
        ls = daskr_user_sparse_solver(4, k == 0 ? big : k == 1 ? falling : large, rowind, NULL, &f,
                                 NULL);
        CHECK(ls != NULL);
        daskr_linear_solver_destroy(ls);
    }
    daskr_destroy(s);
}

static int nan_root(int neq, double t, const double *y, const double *ydot, int nroots,
                    double *rval, void *data)
{
    (void)neq;
    (void)t;
    (void)ydot;
    (void)nroots;
    (void)data;
    rval[0] = y[0] > 0.9 ? 1.0 : (double)NAN;
    return 0;
}

/* NaN: never a success (see also test/test_nan_and_roots.f90). */
static void test_nan(void)
{
    diagonal d = {0};
    daskr_solver *s = daskr_create();
    daskr_linear_solver *ls;
    daskr_config config;
    double y = 1.0, ydot = -1.0, t, bad = (double)NAN;

    set_config(&config);
    config.rtol = &bad;
    CHECK(daskr_initialize(s, res, 1, &config, NULL, 0, NULL, NULL) == DASKR_ILLEGAL_INPUT);
    CHECK(daskr_status_detail(s) == DASKR_ILLEGAL_RTOL);

    set_config(&config);
    CHECK(daskr_initialize(s, res, 1, &config, nan_root, 1, NULL, NULL) == 0);
    CHECK(daskr_start(s, 0.0, &bad, &ydot) == DASKR_ILLEGAL_INPUT);
    CHECK(daskr_status_detail(s) == DASKR_ILLEGAL_NOT_FINITE);
    CHECK(daskr_start(s, 0.0, &y, &ydot) == 0);
    CHECK(daskr_solve(s, 1.0, NULL, &t, &y, &ydot, NULL) == DASKR_ROOTS_FAILED);
    CHECK(strcmp(daskr_status_string(DASKR_ROOTS_FAILED), "DASKR_ROOTS_FAILED") == 0);
    CHECK(fabs(y - exp(-t)) < 1.0e-4);

    d.tolerance = bad;
    ls = make(&d, 1);
    CHECK(daskr_initialize(s, res, 1, &config, NULL, 0, ls, NULL) == DASKR_ILLEGAL_INPUT);
    CHECK(daskr_status_detail(s) == DASKR_ILLEGAL_KRYLOV_TOLERANCE);
    daskr_linear_solver_destroy(ls);
    daskr_destroy(s);
}

static int code_root(int neq, double t, const double *y, const double *ydot, int nroots,
                     double *rval, void *data)
{
    (void)neq;
    (void)t;
    (void)ydot;
    (void)nroots;
    rval[0] = 1.0;
    return y[0] > 0.9 ? 0 : *(const int *)data;
}

static int decay(int neq, double t, const double *y, const double *ydot, double cj, double *delta,
                 void *data)
{
    (void)neq;
    (void)t;
    (void)cj;
    (void)data;
    delta[0] = ydot[0] + y[0];
    return 0;
}

/* The return value of the root functions */
static void test_root_codes(void)
{
    static const int codes[] = {1, 7, -1, -7, 0};
    int i;

    for (i = 0; i < 5; i++) {
        daskr_solver *s = daskr_create();
        daskr_config config;
        int value = codes[i], code;
        double y = 1.0, ydot = -1.0, t;

        set_config(&config);
        CHECK(daskr_initialize(s, decay, 1, &config, code_root, 1, NULL, &value) == 0);
        CHECK(daskr_start(s, 0.0, &y, &ydot) == 0);
        code = daskr_solve(s, 1.0, NULL, &t, &y, &ydot, NULL);
        CHECK(code == (value > 0   ? DASKR_ROOTS_FAILED
                       : value < 0 ? DASKR_CALLBACK_STOP
                                   : DASKR_TOUT_REACHED));
        CHECK(value == 0 || (t < 0.9 && fabs(y - exp(-t)) < 1.0e-4));
        daskr_destroy(s);
    }
}

/* daskr_initialize() with a Krylov solver with these options */
static int initialize_krylov(daskr_solver *s, const daskr_krylov_options *krylov,
                             const daskr_ilu_options *ilu)
{
    daskr_config config;
    daskr_preconditioner *p = ilu == NULL ? NULL : daskr_ilu_preconditioner(ilu);
    daskr_linear_solver *ls = daskr_krylov_solver(p, krylov);
    int code;

    CHECK(ls != NULL && (ilu == NULL || p != NULL));
    set_config(&config);
    code = daskr_initialize(s, decay, 1, &config, NULL, 0, ls, NULL);
    daskr_linear_solver_destroy(ls);
    daskr_preconditioner_destroy(p);
    return code;
}

static void refused_size(daskr_solver *s, int code)
{
    CHECK(code == DASKR_ILLEGAL_INPUT);
    CHECK(daskr_status_detail(s) == DASKR_ILLEGAL_SIZE);
    CHECK(strstr(daskr_message(s), "size of the options") != NULL);
}

static void test_option_sizes(daskr_solver *s)
{
    struct {
        daskr_krylov_options options;
        double new_option;
    } krylov;
    struct {
        daskr_ilu_options options;
        double new_option;
    } ilu;

    /* Newer programs: accepted if what this version does not know is not used */
    krylov.new_option = ilu.new_option = 1.0;
    daskr_krylov_options_defaults(&krylov.options, sizeof krylov);
    daskr_ilu_options_defaults(&ilu.options, sizeof ilu);
    CHECK(krylov.options.size == sizeof krylov && krylov.options.max_restarts == 5);
    CHECK(ilu.options.size == sizeof ilu && ilu.options.method == DASKR_ILU_ILUT);
    CHECK(krylov.new_option == 0.0 && ilu.new_option == 0.0);
    ilu.options.ml = ilu.options.mu = 1;
    ilu.options.lenpfac = ilu.options.lenplufac = 5;
    CHECK(initialize_krylov(s, &krylov.options, &ilu.options) == 0);
    krylov.new_option = 1.0;
    refused_size(s, initialize_krylov(s, &krylov.options, &ilu.options));
    krylov.new_option = 0.0;
    ilu.new_option = 1.0;
    refused_size(s, initialize_krylov(s, &krylov.options, &ilu.options));
    refused_size(s, initialize_krylov(s, NULL, &ilu.options));
    ilu.new_option = 0.0;

    /* Older programs: the last members are not read (this value would be illegal) */
    ilu.options.method = DASKR_ILU_ILUTP;
    ilu.options.permtol = -1.0;
    CHECK(initialize_krylov(s, NULL, &ilu.options) == DASKR_ILLEGAL_INPUT);
    CHECK(daskr_status_detail(s) == DASKR_ILLEGAL_PRECONDITIONER);
    ilu.options.size = offsetof(daskr_ilu_options, permtol);
    CHECK(initialize_krylov(s, NULL, &ilu.options) == 0);

    /* The functions that set the default values were not called */
    memset(&krylov, 0, sizeof krylov);
    memset(&ilu, 0, sizeof ilu);
    refused_size(s, initialize_krylov(s, &krylov.options, NULL));
    refused_size(s, initialize_krylov(s, NULL, &ilu.options));
}

/* Tables of functions with another size; `size` is their first member */
enum { SOLVER, PRECONDITIONER, DENSE, BANDED, SPARSE };

static int initialize_table(daskr_solver *s, int which, const void *table)
{
    static const int colptr[] = {0, 1}, rowind[] = {0};
    daskr_preconditioner *p = NULL;
    daskr_linear_solver *ls;
    daskr_config config;
    int code;

    switch (which) {
    case SOLVER: ls = daskr_user_solver(table, NULL); break;
    case DENSE: ls = daskr_user_dense_solver(NULL, table, NULL); break;
    case BANDED: ls = daskr_user_banded_solver(0, 0, NULL, table, NULL); break;
    case SPARSE:
        ls = daskr_user_sparse_solver(1, colptr, rowind, NULL, table, NULL);
        break;
    default:
        p = daskr_user_preconditioner(table, NULL);
        ls = daskr_krylov_solver(p, NULL);
    }
    CHECK(ls != NULL);
    set_config(&config);
    code = daskr_initialize(s, decay, 1, &config, NULL, 0, ls, NULL);
    daskr_linear_solver_destroy(ls);
    daskr_preconditioner_destroy(p);
    return code;
}

static int no_solve(daskr_newton_system *system, double *b, void *memory)
{
    (void)system, (void)b, (void)memory;
    return 0;
}

static int no_factorize(const daskr_matrix *matrix, void *memory)
{
    (void)matrix, (void)memory;
    return 0;
}

static int no_backsolve(const daskr_matrix *matrix, double *b, void *memory)
{
    (void)matrix, (void)b, (void)memory;
    return 0;
}

static int no_sparse_factorize(const daskr_sparse_matrix *matrix, void *memory)
{
    (void)matrix, (void)memory;
    return 0;
}

static int no_sparse_solve(const daskr_sparse_matrix *matrix, double *b, void *memory)
{
    (void)matrix, (void)b, (void)memory;
    return 0;
}

static void no_destroy(void *memory) { (void)memory; }

#define TEST_TABLE(which, table, older)                                                  \
    do {                                                                                 \
        /* `size` was not set */                                                         \
        table.functions.size = 0;                                                        \
        refused_size(s, initialize_table(s, which, &table));                             \
        /* Newer program: accepted if what this version does not know is not used */     \
        table.functions.size = sizeof table;                                             \
        table.new_function = NULL;                                                       \
        CHECK(initialize_table(s, which, &table) == 0);                                  \
        table.new_function = no_destroy;                                                 \
        refused_size(s, initialize_table(s, which, &table));                             \
        /* Older program: `destroy` is not read (without `initialize`, it is illegal) */ \
        table.functions.destroy = no_destroy;                                            \
        table.functions.size = sizeof table.functions;                                   \
        CHECK(initialize_table(s, which, &table) == DASKR_ILLEGAL_INPUT);                \
        CHECK(daskr_status_detail(s) == DASKR_ILLEGAL_CALLBACK);                         \
        table.functions.size = older;                                                    \
        CHECK(initialize_table(s, which, &table) == 0);                                  \
    } while (0)

static void test_table_sizes(daskr_solver *s)
{
    struct {
        daskr_user_solver_functions functions;
        void (*new_function)(void *);
    } solver = {{0}, NULL};
    struct {
        daskr_user_preconditioner_functions functions;
        void (*new_function)(void *);
    } preconditioner = {{0}, NULL};
    struct {
        daskr_user_matrix_functions functions;
        void (*new_function)(void *);
    } matrix = {{0}, NULL};
    struct {
        daskr_user_sparse_functions functions;
        void (*new_function)(void *);
    } sparse = {{0}, NULL};

    solver.functions.solve = no_solve;
    TEST_TABLE(SOLVER, solver, offsetof(daskr_user_solver_functions, destroy));
    preconditioner.functions.solve = no_solve;
    TEST_TABLE(PRECONDITIONER, preconditioner,
               offsetof(daskr_user_preconditioner_functions, destroy));
    matrix.functions.factorize = no_factorize;
    matrix.functions.solve = no_backsolve;
    TEST_TABLE(DENSE, matrix, offsetof(daskr_user_matrix_functions, destroy));
    matrix.functions.destroy = NULL;
    TEST_TABLE(BANDED, matrix, offsetof(daskr_user_matrix_functions, destroy));
    sparse.functions.factorize = no_sparse_factorize;
    sparse.functions.solve = no_sparse_solve;
    TEST_TABLE(SPARSE, sparse, offsetof(daskr_user_sparse_functions, destroy));
}

/* Programs compiled with another version of the header, with fewer or more members */
static void test_sizes(void)
{
    struct {
        daskr_config config;
        double new_option;
    } newer;
    struct {
        daskr_statistics stats;
        double new_result;
    } st;
    daskr_config config;
    daskr_solver *s = daskr_create();
    double y = 1.0, ydot = -1.0, t;

    /* Older: the last members are not read (these values would be illegal) */
    set_config(&config);
    config.size = offsetof(daskr_config, initial_newton_factor);
    config.initial_conditions = DASKR_IC_Y;
    config.initial_newton_factor = -1.0;
    config.initial_step_tolerance = -1.0;
    CHECK(daskr_initialize(s, decay, 1, &config, NULL, 0, NULL, NULL) == 0);
    config.size = sizeof config;
    CHECK(daskr_initialize(s, decay, 1, &config, NULL, 0, NULL, NULL) == DASKR_ILLEGAL_INPUT);

    /* Newer: accepted if what this version does not know is not used */
    newer.new_option = 1.0;
    daskr_config_defaults(&newer.config, sizeof newer);
    CHECK(newer.config.size == sizeof newer && newer.config.max_order == 5);
    CHECK(newer.new_option == 0.0);
    newer.config.ntol = 1;
    newer.config.rtol = newer.config.atol = &y;
    CHECK(daskr_initialize(s, decay, 1, &newer.config, NULL, 0, NULL, NULL) == 0);
    newer.new_option = 1.0;
    CHECK(daskr_initialize(s, decay, 1, &newer.config, NULL, 0, NULL, NULL) ==
          DASKR_ILLEGAL_INPUT);
    CHECK(daskr_status_detail(s) == DASKR_ILLEGAL_SIZE);

    /* daskr_config_defaults() was not called */
    memset(&config, 0, sizeof config);
    CHECK(daskr_initialize(s, decay, 1, &config, NULL, 0, NULL, NULL) == DASKR_ILLEGAL_INPUT);
    CHECK(daskr_status_detail(s) == DASKR_ILLEGAL_SIZE);
    CHECK(strstr(daskr_message(s), "daskr_config_defaults") != NULL);

    /* The options of the linear solver and of the preconditioner have a size, too */
    test_option_sizes(s);
    test_table_sizes(s);

    /* Statistics */
    set_config(&config);
    CHECK(daskr_initialize(s, decay, 1, &config, NULL, 0, NULL, NULL) == 0);
    CHECK(daskr_start(s, 0.0, &y, &ydot) == 0);
    CHECK(daskr_solve(s, 1.0, NULL, &t, &y, &ydot, NULL) == DASKR_TOUT_REACHED);
    st.new_result = 7.0;
    CHECK(daskr_get_statistics(s, &st.stats, sizeof st) == 0);
    CHECK(st.stats.nst > 0 && st.stats.order_next > 0 && st.new_result == 0.0);
    st.stats.nre = -5;
    CHECK(daskr_get_statistics(s, &st.stats, offsetof(daskr_statistics, nre)) == 0);
    CHECK(st.stats.nst > 0 && st.stats.nre == -5);
    daskr_destroy(s);
}

int main(void)
{
    test_after_failure();
    test_reentrant();
    test_initialize_codes();
    test_initial_values();
    test_limits();
    test_nan();
    test_root_codes();
    test_sizes();

    if (nfail != 0) {
        printf("test_failures: %d FAILED\n", nfail);
        return 1;
    }
    printf("test_failures: all passed\n");
    return 0;
}
