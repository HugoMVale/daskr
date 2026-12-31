/* Errors of the C API: NULL handle and pointers, illegal options, calls in the wrong order,
   the texts and the codes. */

#if defined(__linux__)
#define _DEFAULT_SOURCE
#define _POSIX_C_SOURCE 200809L
#include <sys/mman.h>
#define HAVE_GUARD_PAGE 1
#endif

#include "check.h"

static daskr_solver *g_handle;
/* Without root functions and user data */
#define INITIALIZE(s, neq, nroots, ls, config) \
    daskr_initialize(s, robertson_res, neq, config, NULL, nroots, ls, NULL)

static int g_calls, g_reentrant_codes[4], g_reentrant_detail;

/* A residual that calls the API on its own handle. */
static int reentrant_res(int neq, double t, const double *y, const double *ydot, double cj,
                         double *delta, void *data)
{
    double tt, yy[3], yd[3];
    daskr_config cfg;

    if (g_calls++ == 2) {
        daskr_config_defaults(&cfg, sizeof cfg);
        g_reentrant_codes[0] = daskr_solve(g_handle, 1.0, NULL, &tt, yy, yd, NULL);
        g_reentrant_codes[1] = daskr_start(g_handle, 0.0, yy, yd);
        g_reentrant_codes[2] = 
            daskr_initialize(g_handle, robertson_res, 3, &cfg, NULL, 0, NULL, NULL);
        g_reentrant_codes[3] = daskr_set_max_step(g_handle, 1.0);
        g_reentrant_detail = daskr_status_detail(g_handle);
        daskr_destroy(g_handle); /* ignored while busy */
    }
    return robertson_res(neq, t, y, ydot, cj, delta, data);
}

/* Initializes with the preconditioner `p`, and releases it before and the linear solver
   after the call: both were copied. `text` is a part of the message; NULL: it is legal. */
static void check_precond(daskr_solver *s, const daskr_config *config,
                          daskr_preconditioner *p, const char *text)
{
    daskr_linear_solver *ls = daskr_krylov_solver(p, NULL);

    CHECK(p != NULL && ls != NULL);
    daskr_preconditioner_destroy(p);
    if (text != NULL) {
        CHECK_STATUS(s, DASKR_ILLEGAL_INPUT, INITIALIZE(s, 3, 0, ls, config),
                     DASKR_ILLEGAL_PRECONDITIONER, text);
    } else {
        CHECK(INITIALIZE(s, 3, 0, ls, config) == DASKR_SUCCESS);
    }
    daskr_linear_solver_destroy(ls);
}

#ifdef HAVE_GUARD_PAGE
/* `ntol` must be 1 or `neq`, and it is checked before the arrays are read: tolerance
   arrays of one element, at the end of a page that is followed by a page without access, so that
   a read of more than one element is a crash, with or without valgrind. */
static void check_ntol_before_reading(void)
{
    long page = 4096;
    char *mem = mmap(NULL, 2 * page, PROT_READ | PROT_WRITE, MAP_PRIVATE | MAP_ANONYMOUS,
                     -1, 0);
    daskr_solver *s = daskr_create();
    daskr_config config;
    double *rtol, *atol;
    int ntol;

    CHECK(mem != MAP_FAILED && s != NULL);
    if (mem == MAP_FAILED) return;
    CHECK(mprotect(mem + page, (size_t)page, PROT_NONE) == 0);
    rtol = (double *)(mem + page) - 1;
    atol = (double *)(mem + page) - 2;
    *rtol = 1.0e-6;
    *atol = 1.0e-9;
    daskr_config_defaults(&config, sizeof config);
    config.rtol = rtol;
    config.atol = atol;
    for (ntol = -3; ntol <= 40; ntol++) {
        if (ntol == 1 || ntol == 3) continue; /* legal: neq = 3 */
        config.ntol = ntol;
        CHECK_STATUS(s, DASKR_ILLEGAL_INPUT,
                     INITIALIZE(s, 3, 0, NULL, &config), DASKR_ILLEGAL_SIZE,
                     "illegal input");
    }
    config.ntol = 1;
    CHECK(INITIALIZE(s, 3, 0, NULL, &config) == DASKR_SUCCESS);
    daskr_destroy(s);
    munmap(mem, 2 * (size_t)page);
}
#endif

/* daskr_correct_initial(): each output, and tstop, can be NULL. */
static void check_correct_initial_outputs(void)
{
    const double rtol = 1e-6, atol = 1e-8, tstop = 2.0;
    const double y0[3] = {1.0, 0.0, 1e-3}, ydot0[3] = {0.0, 0.0, 0.0};
    const int algebraic[3] = {0, 0, 1};
    double y[3], ydot[3], y1[3], ydot1[3];
    int i, k;
    daskr_config config;
    daskr_solver *s = daskr_create();

    CHECK(s != NULL);
    daskr_config_defaults(&config, sizeof config);
    config.ntol = 1;
    config.rtol = &rtol;
    config.atol = &atol;
    config.initial_conditions = DASKR_IC_ALGEBRAIC;
    config.algebraic = algebraic;
    CHECK(INITIALIZE(s, 3, 0, NULL, &config) == DASKR_SUCCESS);
    for (k = 0; k < 2; k++) {
        const double *ts = k == 0 ? NULL : &tstop;
        CHECK(daskr_start(s, 0.0, y0, ydot0) == DASKR_SUCCESS);
        CHECK(daskr_correct_initial(s, 1.0, ts, y, ydot) == DASKR_INITIAL_CONDITIONS);
        CHECK(fabs(y[2]) < 1e-6 && fabs(ydot[0] + 0.04) < 1e-6);
        CHECK(daskr_start(s, 0.0, y0, ydot0) == DASKR_SUCCESS);
        CHECK(daskr_correct_initial(s, 1.0, ts, y1, NULL) == DASKR_INITIAL_CONDITIONS);
        CHECK(daskr_start(s, 0.0, y0, ydot0) == DASKR_SUCCESS);
        CHECK(daskr_correct_initial(s, 1.0, ts, NULL, ydot1) == DASKR_INITIAL_CONDITIONS);
        for (i = 0; i < 3; i++)
            CHECK(y1[i] == y[i] && ydot1[i] == ydot[i]);
    }
    daskr_destroy(s);
}

int main(void)
{
    static const int codes[] = {0, 1, 2, 3, 4, 5, -1, -2, -3, -5, -6, -7, -8, -9, -10, -11,
                                -12, -13, -14, -33};
    static const char *const names[] = {
        "DASKR_SUCCESS", "DASKR_STEP_TAKEN", "DASKR_TSTOP_REACHED", "DASKR_TOUT_REACHED",
        "DASKR_INITIAL_CONDITIONS", "DASKR_ROOT_FOUND", "DASKR_TOO_MANY_STEPS",
        "DASKR_TOO_MUCH_ACCURACY", "DASKR_ZERO_WEIGHT", "DASKR_PRECONDITIONER_FAILED",
        "DASKR_ERROR_TEST_FAILED", "DASKR_CONVERGENCE_FAILED", "DASKR_SINGULAR_MATRIX",
        "DASKR_CONVERGENCE_AND_ERROR_TEST_FAILED", "DASKR_CALLBACK_RECOVERABLE",
        "DASKR_CALLBACK_STOP", "DASKR_INITIAL_CONDITIONS_FAILED", "DASKR_PSOLVE_FAILED",
        "DASKR_KRYLOV_FAILED", "DASKR_ILLEGAL_INPUT"};
    daskr_solver *s = daskr_create();
    daskr_config config;
    daskr_statistics st;
    daskr_linear_solver *ls;
    daskr_preconditioner *p;
    daskr_krylov_options krylov;
    daskr_ilu_options ilu;
    double rtol = 1.0e-6, atol = 1.0e-9;
    double y[3] = {1.0, 0.0, 0.0}, ydot[3] = {-0.04, 0.04, 0.0}, t, tol[3];
    int algebraic[3] = {0, 0, 1};
    size_t i;
    int n = 0;

    CHECK(s != NULL);
    CHECK(daskr_abi_version() == DASKR_ABI_VERSION);
    CHECK(strcmp(daskr_version(), DASKR_VERSION) == 0);

    /* Texts of the codes */
    for (i = 0; i < sizeof codes / sizeof codes[0]; i++)
        CHECK(strcmp(daskr_status_string(codes[i]), names[i]) == 0);
    CHECK(strcmp(daskr_status_string(7), "unknown") == 0);
    CHECK(strcmp(daskr_status_string(-4), "unknown") == 0);
    CHECK(strcmp(daskr_status_string(-1000), "unknown") == 0);
    CHECK(DASKR_MESSAGE_LEN == 160);

    /* NULL handle */
    daskr_config_defaults(&config, sizeof config);
    config.ntol = 1;
    config.rtol = &rtol;
    config.atol = &atol;
    CHECK(daskr_status_detail(NULL) == DASKR_ILLEGAL_NULL_HANDLE);
    CHECK(strstr(daskr_message(NULL), "NULL") != NULL);
    CHECK(INITIALIZE(NULL, 3, 0, NULL, &config) == DASKR_ILLEGAL_INPUT);
    CHECK(daskr_start(NULL, 0.0, y, ydot) == DASKR_ILLEGAL_INPUT);
    CHECK(daskr_correct_initial(NULL, 1.0, NULL, NULL, NULL) == DASKR_ILLEGAL_INPUT);
    CHECK(daskr_solve(NULL, 1.0, NULL, &t, y, ydot, NULL) == DASKR_ILLEGAL_INPUT);
    CHECK(daskr_step(NULL, 1.0, NULL, &t, y, ydot, NULL) == DASKR_ILLEGAL_INPUT);
    CHECK(daskr_set_max_step(NULL, 1.0) == DASKR_ILLEGAL_INPUT);
    CHECK(daskr_set_max_order(NULL, 3) == DASKR_ILLEGAL_INPUT);
    CHECK(daskr_get_statistics(NULL, &st, sizeof st) == DASKR_ILLEGAL_INPUT);
    CHECK(daskr_get_tolerances(NULL, tol, tol) == DASKR_ILLEGAL_INPUT);
    daskr_destroy(NULL);
    daskr_config_defaults(NULL, sizeof(daskr_config));

    /* Calls in the wrong order */
    CHECK_STATUS(s, DASKR_ILLEGAL_INPUT, daskr_start(s, 0.0, y, ydot),
                 DASKR_ILLEGAL_NOT_INITIALIZED, "not initialized");
    CHECK_STATUS(s, DASKR_ILLEGAL_INPUT, daskr_solve(s, 1.0, NULL, &t, y, ydot, NULL),
                 DASKR_ILLEGAL_NOT_INITIALIZED, "not initialized");
    CHECK_STATUS(s, DASKR_ILLEGAL_INPUT, daskr_get_statistics(s, &st, sizeof st),
                 DASKR_ILLEGAL_NOT_INITIALIZED, "not initialized");
    CHECK(INITIALIZE(s, 3, 0, NULL, &config) == DASKR_SUCCESS);
    CHECK_STATUS(s, DASKR_ILLEGAL_INPUT, daskr_solve(s, 1.0, NULL, &t, y, ydot, NULL),
                 DASKR_ILLEGAL_NOT_STARTED, "no integration");
    CHECK_STATUS(s, DASKR_ILLEGAL_INPUT, daskr_correct_initial(s, 1.0, NULL, NULL, NULL),
                 DASKR_ILLEGAL_NOT_STARTED, "no integration");

    /* NULL pointers */
    CHECK_STATUS(s, DASKR_ILLEGAL_INPUT, daskr_start(s, 0.0, NULL, ydot),
                 DASKR_ILLEGAL_NULL_POINTER, "y0");
    CHECK_STATUS(s, DASKR_ILLEGAL_INPUT, daskr_start(s, 0.0, y, NULL),
                 DASKR_ILLEGAL_NULL_POINTER, "ydot0");
    CHECK(daskr_start(s, 0.0, y, ydot) == DASKR_SUCCESS);
    CHECK_STATUS(s, DASKR_ILLEGAL_INPUT, daskr_solve(s, 1.0, NULL, NULL, y, ydot, NULL),
                 DASKR_ILLEGAL_NULL_POINTER, "argument t");
    CHECK_STATUS(s, DASKR_ILLEGAL_INPUT, daskr_solve(s, 1.0, NULL, &t, NULL, ydot, NULL),
                 DASKR_ILLEGAL_NULL_POINTER, "argument y");
    CHECK_STATUS(s, DASKR_ILLEGAL_INPUT, daskr_step(s, 1.0, NULL, &t, y, NULL, NULL),
                 DASKR_ILLEGAL_NULL_POINTER, "ydot");
    CHECK_STATUS(s, DASKR_ILLEGAL_INPUT, daskr_get_statistics(s, NULL, sizeof(daskr_statistics)),
                 DASKR_ILLEGAL_NULL_POINTER, "stats");
    CHECK_STATUS(s, DASKR_ILLEGAL_INPUT, daskr_get_tolerances(s, NULL, tol),
                 DASKR_ILLEGAL_NULL_POINTER, "rtol");
    CHECK_STATUS(s, DASKR_ILLEGAL_INPUT, daskr_get_tolerances(s, tol, NULL),
                 DASKR_ILLEGAL_NULL_POINTER, "atol");

    /* Initialization */
    CHECK_STATUS(s, DASKR_ILLEGAL_INPUT, INITIALIZE(s, 3, 0, NULL, NULL),
                 DASKR_ILLEGAL_NULL_POINTER, "config");
    config.rtol = NULL;
    CHECK_STATUS(s, DASKR_ILLEGAL_INPUT, INITIALIZE(s, 3, 0, NULL, &config),
                 DASKR_ILLEGAL_NULL_POINTER, "rtol");
    config.rtol = &rtol;
    config.atol = NULL;
    CHECK_STATUS(s, DASKR_ILLEGAL_INPUT, INITIALIZE(s, 3, 0, NULL, &config),
                 DASKR_ILLEGAL_NULL_POINTER, "atol");
    config.atol = &atol;
    CHECK_STATUS(s, DASKR_ILLEGAL_INPUT,
                 daskr_initialize(s, NULL, 3, &config, NULL, 0, NULL, NULL),
                 DASKR_ILLEGAL_CALLBACK, "callback");
    CHECK_STATUS(s, DASKR_ILLEGAL_INPUT, INITIALIZE(s, 3, 1, NULL, &config),
                 DASKR_ILLEGAL_CALLBACK, "callback");
    CHECK_STATUS(s, DASKR_ILLEGAL_INPUT, INITIALIZE(s, 0, 0, NULL, &config),
                 DASKR_ILLEGAL_NEQ, "neq");
    CHECK_STATUS(s, DASKR_ILLEGAL_INPUT, INITIALIZE(s, 3, -1, NULL, &config),
                 30, "root");
    config.ntol = 2;
    CHECK_STATUS(s, DASKR_ILLEGAL_INPUT, INITIALIZE(s, 3, 0, NULL, &config),
                 DASKR_ILLEGAL_SIZE, "size");
    config.ntol = 1;
    config.max_order = 6;
    CHECK_STATUS(s, DASKR_ILLEGAL_INPUT, INITIALIZE(s, 3, 0, NULL, &config),
                 DASKR_ILLEGAL_MAX_ORDER, "order");
    config.max_order = 2;
    CHECK(INITIALIZE(s, 3, 0, NULL, &config) == DASKR_SUCCESS);
    CHECK(daskr_start(s, 0.0, y, ydot) == DASKR_SUCCESS);
    CHECK_STATUS(s, DASKR_ILLEGAL_INPUT, daskr_set_max_order(s, 3),
                 DASKR_ILLEGAL_ORDER_CHANGE, "order");
    config.max_order = 5;
    config.initial_conditions = DASKR_IC_ALGEBRAIC;
    CHECK_STATUS(s, DASKR_ILLEGAL_INPUT, INITIALIZE(s, 3, 0, NULL, &config),
                 DASKR_ILLEGAL_ALGEBRAIC, "algebraic");
    config.algebraic = algebraic;
    CHECK(INITIALIZE(s, 3, 0, NULL, &config) == DASKR_SUCCESS);
    CHECK(daskr_start(s, 0.0, y, ydot) == DASKR_SUCCESS);
    CHECK_STATUS(s, DASKR_ILLEGAL_INPUT, daskr_solve(s, 0.0, NULL, &t, y, ydot, NULL),
                 DASKR_ILLEGAL_TOUT_EQUAL_T, "tout");
    config.initial_conditions = DASKR_IC_NONE;
    config.algebraic = NULL;

    /* Linear solvers: the options are checked by daskr_initialize() */
    ls = daskr_banded_solver(3, 0, NULL);
    CHECK_STATUS(s, DASKR_ILLEGAL_INPUT, INITIALIZE(s, 3, 0, ls, &config), DASKR_ILLEGAL_ML,
                 "ml");
    daskr_linear_solver_destroy(ls);
    ls = daskr_banded_solver(0, -1, NULL);
    CHECK_STATUS(s, DASKR_ILLEGAL_INPUT, INITIALIZE(s, 3, 0, ls, &config), DASKR_ILLEGAL_MU,
                 "mu");
    daskr_linear_solver_destroy(ls);
    daskr_krylov_options_defaults(&krylov, sizeof krylov);
    krylov.max_dimension = 4;
    ls = daskr_krylov_solver(NULL, &krylov);
    CHECK_STATUS(s, DASKR_ILLEGAL_INPUT, INITIALIZE(s, 3, 0, ls, &config),
                 DASKR_ILLEGAL_KRYLOV_MAX_DIMENSION, "dimension");
    daskr_linear_solver_destroy(ls);

    /* Preconditioners */
    check_precond(s, &config, daskr_banded_preconditioner(5, 1), "illegal ml of the");
    check_precond(s, &config, daskr_banded_preconditioner(1, -1), "illegal mu of the");
    check_precond(s, &config, daskr_banded_preconditioner(1, 1), NULL);
    check_precond(s, &config, daskr_ilu_preconditioner(NULL), "illegal ml of the");
    daskr_ilu_options_defaults(&ilu, sizeof ilu);
    ilu.ml = 1;
    ilu.mu = 1;
    check_precond(s, &config, daskr_ilu_preconditioner(&ilu), "illegal lenpfac of the");
    ilu.lenpfac = 3;
    ilu.lenplufac = 3;
    ilu.lfil = -1;
    check_precond(s, &config, daskr_ilu_preconditioner(&ilu), "illegal lfil of the");
    ilu.lfil = 2;
    ilu.method = 9;
    check_precond(s, &config, daskr_ilu_preconditioner(&ilu), "illegal method of the");
    ilu.method = DASKR_ILU_ILUT;
    ilu.ml = 2; /* the whole matrix */
    ilu.mu = 2;
    p = daskr_user_preconditioner(NULL, NULL);
    ls = daskr_krylov_solver(p, NULL);
    CHECK_STATUS(s, DASKR_ILLEGAL_INPUT, INITIALIZE(s, 3, 0, ls, &config),
                 DASKR_ILLEGAL_CALLBACK, "callback");
    daskr_linear_solver_destroy(ls);
    daskr_preconditioner_destroy(p);
    daskr_linear_solver_destroy(NULL);
    daskr_preconditioner_destroy(NULL);
    check_precond(s, &config, daskr_ilu_preconditioner(&ilu), NULL);
    CHECK(daskr_start(s, 0.0, y, ydot) == DASKR_SUCCESS);
    n = daskr_solve(s, 0.4, NULL, &t, y, ydot, NULL);
    CHECK(n == DASKR_TOUT_REACHED);
    CHECK(daskr_get_statistics(s, &st, sizeof st) == DASKR_SUCCESS);
    CHECK(st.nre_precond > 0 && st.nli > 0);
    daskr_destroy(s);

    /* A callback that calls the API on its own handle */
    g_handle = s = daskr_create();
    CHECK(daskr_initialize(s, reentrant_res, 3, &config, NULL, 0, NULL, &n) ==
          DASKR_SUCCESS);
    CHECK(daskr_start(s, 0.0, y, ydot) == DASKR_SUCCESS);
    CHECK(daskr_solve(s, 0.4, NULL, &t, y, ydot, NULL) == DASKR_TOUT_REACHED);
    CHECK(g_calls > 2);
    for (i = 0; i < 4; i++) CHECK(g_reentrant_codes[i] == DASKR_ILLEGAL_INPUT);
    CHECK(g_reentrant_detail == DASKR_ILLEGAL_REENTRANT_CALL);
    CHECK(daskr_status_detail(s) == 0);
    CHECK(strcmp(daskr_message(s), "tout was reached") == 0);
    CHECK(daskr_set_max_step(s, 1.0) == DASKR_SUCCESS);
    daskr_destroy(s);

#ifdef HAVE_GUARD_PAGE
    check_ntol_before_reading();
#endif
    check_correct_initial_outputs();

    if (nfail != 0) {
        printf("test_errors: %d FAILED\n", nfail);
        return 1;
    }
    printf("test_errors: all passed\n");
    return 0;
}
