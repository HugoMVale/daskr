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
static int g_calls, g_reentrant_codes[4], g_reentrant_detail;

/* A residual that calls the API on its own handle. */
static int reentrant_res(int neq, double t, const double *y, const double *ydot, double cj,
                         double *delta, void *data)
{
    double tt, yy[3], yd[3];
    daskr_config cfg;
    daskr_callbacks cb = {robertson_res, NULL, NULL, NULL, NULL};

    if (g_calls++ == 2) {
        daskr_config_defaults(&cfg);
        g_reentrant_codes[0] = daskr_solve(g_handle, 1.0, NULL, &tt, yy, yd, NULL);
        g_reentrant_codes[1] = daskr_start(g_handle, 0.0, yy, yd);
        g_reentrant_codes[2] = daskr_initialize(g_handle, 3, 0, &cb, NULL, &cfg);
        g_reentrant_codes[3] = daskr_set_max_step(g_handle, 1.0);
        g_reentrant_detail = daskr_status_detail(g_handle);
        daskr_destroy(g_handle); /* ignored while busy */
    }
    return robertson_res(neq, t, y, ydot, cj, delta, data);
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
    daskr_callbacks cb = {robertson_res, NULL, NULL, NULL, NULL};
    double *rtol, *atol;
    int ntol;

    CHECK(mem != MAP_FAILED && s != NULL);
    if (mem == MAP_FAILED) return;
    CHECK(mprotect(mem + page, (size_t)page, PROT_NONE) == 0);
    rtol = (double *)(mem + page) - 1;
    atol = (double *)(mem + page) - 2;
    *rtol = 1.0e-6;
    *atol = 1.0e-9;
    daskr_config_defaults(&config);
    config.rtol = rtol;
    config.atol = atol;
    for (ntol = -3; ntol <= 40; ntol++) {
        if (ntol == 1 || ntol == 3) continue; /* legal: neq = 3 */
        config.ntol = ntol;
        CHECK_STATUS(s, DASKR_ILLEGAL_INPUT,
                     daskr_initialize(s, 3, 0, &cb, NULL, &config), DASKR_ILLEGAL_SIZE,
                     "illegal input");
    }
    config.ntol = 1;
    CHECK(daskr_initialize(s, 3, 0, &cb, NULL, &config) == DASKR_SUCCESS);
    daskr_destroy(s);
    munmap(mem, 2 * (size_t)page);
}
#endif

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
    daskr_callbacks cb = {robertson_res, NULL, NULL, NULL, NULL};
    daskr_statistics st;
    double rtol = 1.0e-6, atol = 1.0e-9;
    double y[3] = {1.0, 0.0, 0.0}, ydot[3] = {-0.04, 0.04, 0.0}, t, tol[3];
    int algebraic[3] = {0, 0, 1};
    size_t i;
    int n = 0;

    CHECK(s != NULL);
    CHECK(daskr_abi_version() == DASKR_ABI_VERSION);

    /* Texts of the codes */
    for (i = 0; i < sizeof codes / sizeof codes[0]; i++)
        CHECK(strcmp(daskr_status_string(codes[i]), names[i]) == 0);
    CHECK(strcmp(daskr_status_string(7), "unknown") == 0);
    CHECK(strcmp(daskr_status_string(-4), "unknown") == 0);
    CHECK(strcmp(daskr_status_string(-1000), "unknown") == 0);
    CHECK(DASKR_MESSAGE_LEN == 160);

    /* NULL handle */
    daskr_config_defaults(&config);
    config.ntol = 1;
    config.rtol = &rtol;
    config.atol = &atol;
    CHECK(daskr_status_detail(NULL) == DASKR_ILLEGAL_NULL_HANDLE);
    CHECK(strstr(daskr_message(NULL), "NULL") != NULL);
    CHECK(daskr_initialize(NULL, 3, 0, &cb, NULL, &config) == DASKR_ILLEGAL_INPUT);
    CHECK(daskr_start(NULL, 0.0, y, ydot) == DASKR_ILLEGAL_INPUT);
    CHECK(daskr_correct_initial(NULL, 1.0, NULL, NULL, NULL) == DASKR_ILLEGAL_INPUT);
    CHECK(daskr_solve(NULL, 1.0, NULL, &t, y, ydot, NULL) == DASKR_ILLEGAL_INPUT);
    CHECK(daskr_step(NULL, 1.0, NULL, &t, y, ydot, NULL) == DASKR_ILLEGAL_INPUT);
    CHECK(daskr_set_max_step(NULL, 1.0) == DASKR_ILLEGAL_INPUT);
    CHECK(daskr_set_max_order(NULL, 3) == DASKR_ILLEGAL_INPUT);
    CHECK(daskr_get_statistics(NULL, &st) == DASKR_ILLEGAL_INPUT);
    CHECK(daskr_get_tolerances(NULL, tol, tol) == DASKR_ILLEGAL_INPUT);
    daskr_destroy(NULL);
    daskr_config_defaults(NULL);

    /* Calls in the wrong order */
    CHECK_STATUS(s, DASKR_ILLEGAL_INPUT, daskr_start(s, 0.0, y, ydot),
                 DASKR_ILLEGAL_NOT_INITIALIZED, "not initialized");
    CHECK_STATUS(s, DASKR_ILLEGAL_INPUT, daskr_solve(s, 1.0, NULL, &t, y, ydot, NULL),
                 DASKR_ILLEGAL_NOT_INITIALIZED, "not initialized");
    CHECK_STATUS(s, DASKR_ILLEGAL_INPUT, daskr_get_statistics(s, &st),
                 DASKR_ILLEGAL_NOT_INITIALIZED, "not initialized");
    CHECK(daskr_initialize(s, 3, 0, &cb, NULL, &config) == DASKR_SUCCESS);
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
    CHECK_STATUS(s, DASKR_ILLEGAL_INPUT, daskr_get_statistics(s, NULL),
                 DASKR_ILLEGAL_NULL_POINTER, "stats");
    CHECK_STATUS(s, DASKR_ILLEGAL_INPUT, daskr_get_tolerances(s, NULL, tol),
                 DASKR_ILLEGAL_NULL_POINTER, "rtol");
    CHECK_STATUS(s, DASKR_ILLEGAL_INPUT, daskr_get_tolerances(s, tol, NULL),
                 DASKR_ILLEGAL_NULL_POINTER, "atol");

    /* Initialization */
    CHECK_STATUS(s, DASKR_ILLEGAL_INPUT, daskr_initialize(s, 3, 0, NULL, NULL, &config),
                 DASKR_ILLEGAL_NULL_POINTER, "cb");
    CHECK_STATUS(s, DASKR_ILLEGAL_INPUT, daskr_initialize(s, 3, 0, &cb, NULL, NULL),
                 DASKR_ILLEGAL_NULL_POINTER, "config");
    config.rtol = NULL;
    CHECK_STATUS(s, DASKR_ILLEGAL_INPUT, daskr_initialize(s, 3, 0, &cb, NULL, &config),
                 DASKR_ILLEGAL_NULL_POINTER, "rtol");
    config.rtol = &rtol;
    config.atol = NULL;
    CHECK_STATUS(s, DASKR_ILLEGAL_INPUT, daskr_initialize(s, 3, 0, &cb, NULL, &config),
                 DASKR_ILLEGAL_NULL_POINTER, "atol");
    config.atol = &atol;
    cb.res = NULL;
    CHECK_STATUS(s, DASKR_ILLEGAL_INPUT, daskr_initialize(s, 3, 0, &cb, NULL, &config),
                 DASKR_ILLEGAL_CALLBACK, "callback");
    cb.res = robertson_res;
    CHECK_STATUS(s, DASKR_ILLEGAL_INPUT, daskr_initialize(s, 3, 1, &cb, NULL, &config),
                 DASKR_ILLEGAL_CALLBACK, "callback");
    CHECK_STATUS(s, DASKR_ILLEGAL_INPUT, daskr_initialize(s, 0, 0, &cb, NULL, &config),
                 DASKR_ILLEGAL_NEQ, "neq");
    CHECK_STATUS(s, DASKR_ILLEGAL_INPUT, daskr_initialize(s, 3, -1, &cb, NULL, &config),
                 30, "root");
    config.ntol = 2;
    CHECK_STATUS(s, DASKR_ILLEGAL_INPUT, daskr_initialize(s, 3, 0, &cb, NULL, &config),
                 DASKR_ILLEGAL_SIZE, "size");
    config.ntol = 1;
    config.max_order = 6;
    CHECK_STATUS(s, DASKR_ILLEGAL_INPUT, daskr_initialize(s, 3, 0, &cb, NULL, &config),
                 DASKR_ILLEGAL_MAX_ORDER, "order");
    config.max_order = 5;
    config.initial_conditions = DASKR_IC_ALGEBRAIC;
    CHECK_STATUS(s, DASKR_ILLEGAL_INPUT, daskr_initialize(s, 3, 0, &cb, NULL, &config),
                 DASKR_ILLEGAL_ALGEBRAIC, "algebraic");
    config.algebraic = algebraic;
    CHECK(daskr_initialize(s, 3, 0, &cb, NULL, &config) == DASKR_SUCCESS);
    CHECK(daskr_start(s, 0.0, y, ydot) == DASKR_SUCCESS);
    CHECK_STATUS(s, DASKR_ILLEGAL_INPUT, daskr_solve(s, 0.0, NULL, &t, y, ydot, NULL),
                 DASKR_ILLEGAL_TOUT_EQUAL_T, "tout");
    config.initial_conditions = DASKR_IC_NONE;
    config.algebraic = NULL;

    /* Preconditioners */
    config.linear_solver = DASKR_KRYLOV;
    config.preconditioner = 3;
    CHECK_STATUS(s, DASKR_ILLEGAL_INPUT, daskr_initialize(s, 3, 0, &cb, NULL, &config),
                 DASKR_ILLEGAL_OPTION, "option");
    config.preconditioner = DASKR_PRECOND_BANDED;
    config.linear_solver = DASKR_DENSE;
    CHECK_STATUS(s, DASKR_ILLEGAL_INPUT, daskr_initialize(s, 3, 0, &cb, NULL, &config),
                 DASKR_ILLEGAL_OPTION, "option");
    config.linear_solver = DASKR_KRYLOV;
    config.precond_ml = 5;
    CHECK_STATUS(s, DASKR_ILLEGAL_INPUT, daskr_initialize(s, 3, 0, &cb, NULL, &config),
                 DASKR_ILLEGAL_PRECONDITIONER, "illegal precond_ml");
    config.precond_ml = 1;
    config.precond_mu = -1;
    CHECK_STATUS(s, DASKR_ILLEGAL_INPUT, daskr_initialize(s, 3, 0, &cb, NULL, &config),
                 DASKR_ILLEGAL_PRECONDITIONER, "illegal precond_mu");
    config.precond_mu = 1;
    CHECK(daskr_initialize(s, 3, 0, &cb, NULL, &config) == DASKR_SUCCESS);
    config.preconditioner = DASKR_PRECOND_ILU;
    CHECK_STATUS(s, DASKR_ILLEGAL_INPUT, daskr_initialize(s, 3, 0, &cb, NULL, &config),
                 DASKR_ILLEGAL_PRECONDITIONER, "illegal ilu_lenpfac");
    config.ilu_lenpfac = 3;
    config.ilu_lenplufac = 3;
    config.ilu_lfil = -1;
    CHECK_STATUS(s, DASKR_ILLEGAL_INPUT, daskr_initialize(s, 3, 0, &cb, NULL, &config),
                 DASKR_ILLEGAL_PRECONDITIONER, "illegal ilu_lfil");
    config.ilu_lfil = 2;
    config.ilu_method = 9;
    CHECK_STATUS(s, DASKR_ILLEGAL_INPUT, daskr_initialize(s, 3, 0, &cb, NULL, &config),
                 DASKR_ILLEGAL_PRECONDITIONER, "illegal ilu_method");
    config.ilu_method = DASKR_ILU_ILUT;
    config.precond_ml = 2; /* the whole matrix */
    config.precond_mu = 2;
    CHECK(daskr_initialize(s, 3, 0, &cb, NULL, &config) == DASKR_SUCCESS);
    CHECK(daskr_start(s, 0.0, y, ydot) == DASKR_SUCCESS);
    n = daskr_solve(s, 0.4, NULL, &t, y, ydot, NULL);
    CHECK(n == DASKR_TOUT_REACHED);
    CHECK(daskr_get_statistics(s, &st) == DASKR_SUCCESS);
    CHECK(st.nre_precond > 0 && st.nli > 0);
    daskr_destroy(s);

    /* A callback that calls the API on its own handle */
    g_handle = s = daskr_create();
    config.linear_solver = DASKR_DENSE;
    config.preconditioner = DASKR_PRECOND_USER;
    cb.res = reentrant_res;
    CHECK(daskr_initialize(s, 3, 0, &cb, &n, &config) == DASKR_SUCCESS);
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

    if (nfail != 0) {
        printf("test_errors: %d FAILED\n", nfail);
        return 1;
    }
    printf("test_errors: all passed\n");
    return 0;
}
