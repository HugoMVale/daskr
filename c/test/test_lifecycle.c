/* Life cycle of a handle of the C API: create, configure, initialize, start, solve,
   statistics, re-initialize, destroy. */

#include "check.h"

#if defined(__GLIBC__) && (__GLIBC__ > 2 || (__GLIBC__ == 2 && __GLIBC_MINOR__ >= 33))
#include <malloc.h>
#include <stdlib.h>
#define HAVE_MALLINFO2 1
#endif

/* Bytes in use on the heap of the C library, or -1 if it cannot be known (not glibc, or
   under valgrind, which replaces malloc and looks for the leaks itself). */
static long heap_in_use(void)
{
#ifdef HAVE_MALLINFO2
    struct mallinfo2 mi;
    const char *preload = getenv("LD_PRELOAD");

    if (preload != NULL && strstr(preload, "vgpreload") != NULL) return -1;
    mi = mallinfo2();
    return (long)mi.uordblks;
#else
    return -1;
#endif
}

#define INITIALIZE(s, ls, config) \
    daskr_initialize(s, robertson_res, 3, config, NULL, 0, ls, NULL)

static void solve_robertson(daskr_solver *s, const daskr_config *config, int use_jac,
                            int nroots)
{
    daskr_linear_solver *ls = use_jac ? daskr_dense_solver(robertson_jac) : NULL;
    double y[3] = {1.0, 0.0, 0.0}, ydot[3] = {-0.04, 0.04, 0.0};
    double t = -1.0, tol[3], atol[3];
    int roots[2] = {-9, -9}, nres = 0, code, nfound = 0;
    daskr_statistics st;
    double tout;

    code = daskr_initialize(s, robertson_res, 3, config,
                            nroots > 0 ? robertson_roots : NULL, nroots, ls, &nres);
    CHECK(code == DASKR_SUCCESS);
    daskr_linear_solver_destroy(ls); /* copied */
    CHECK(daskr_status_detail(s) == 0);
    CHECK(strcmp(daskr_message(s), "success") == 0);
    CHECK(daskr_start(s, 0.0, y, ydot) == DASKR_SUCCESS);

    for (tout = 0.4; tout < 5.0e10; tout *= 10.0) {
        do {
            code = daskr_solve(s, tout, NULL, &t, y, ydot, nroots > 0 ? roots : NULL);
            if (code == DASKR_ROOT_FOUND) {
                nfound++;
                /* y3 = 1e-3 is crossed first, going up (t = 0.026); then y1 = 0.98,
                   going down (t = 0.554) */
                CHECK(nfound <= 2);
                if (nfound == 1) CHECK(roots[0] == 0 && roots[1] == 1);
                if (nfound == 2) CHECK(roots[0] == -1 && roots[1] == 0);
            } else if (nroots > 0) {
                /* No root: all the elements are written, with 0 */
                CHECK(roots[0] == 0 && roots[1] == 0);
            }
        } while (code == DASKR_ROOT_FOUND || code == DASKR_TOO_MANY_STEPS);
        CHECK(code == DASKR_TOUT_REACHED);
        CHECK(fabs(t - tout) < 1.0e-12 * tout);
        CHECK(strcmp(daskr_message(s), "tout was reached") == 0);
    }
    CHECK(fabs(y[0] + y[1] + y[2] - 1.0) < 1.0e-6);
    CHECK(y[0] >= -1.0e-6 && y[0] < 1.0e-3);
    if (nroots > 0) CHECK(nfound == 2);
    else CHECK(nfound == 0);

    CHECK(daskr_get_statistics(s, &st, sizeof st) == DASKR_SUCCESS);
    CHECK(st.nst > 100 && st.nre > st.nst && st.nni >= st.nst);
    CHECK(st.nre_precond == 0 && st.nli == 0);
    CHECK(st.order_last >= 1 && st.order_last <= 5);
    CHECK(st.h_last > 0.0 && st.tn >= t);
    CHECK(nres >= st.nre);
    if (use_jac) CHECK(st.nje > 0);

    CHECK(daskr_get_tolerances(s, tol, atol) == DASKR_SUCCESS);
    CHECK(tol[0] == config->rtol[0] && atol[0] == config->atol[0]);
}

int main(void)
{
    daskr_solver *s = daskr_create();
    daskr_config config;
    double rtol = 1.0e-6, atol = 1.0e-9;
    double rtol3[3] = {1.0e-6, 1.0e-6, 1.0e-6}, atol3[3] = {1.0e-8, 1.0e-12, 1.0e-8};
    double y[3] = {1.0, 0.0, 0.0}, ydot[3] = {-0.04, 0.04, 0.0};
    double t, tstop = 1.0;
    int code;

    CHECK(s != NULL);
    CHECK(daskr_abi_version() == DASKR_ABI_VERSION);
    CHECK(daskr_status_detail(s) == 0);
    CHECK(strlen(daskr_message(s)) == 0);

    /* Defaults, then the required tolerances */
    daskr_config_defaults(&config, sizeof config);
    CHECK(config.ntol == 0 && config.rtol == NULL && config.atol == NULL);
    CHECK(config.h0 == 0.0 && config.max_order == 5);
    CHECK(config.max_steps == 500 && config.initial_line_search == 1);
    {
        daskr_krylov_options krylov;
        daskr_ilu_options ilu;

        daskr_krylov_options_defaults(&krylov, sizeof krylov);
        CHECK(krylov.max_restarts == 5 && krylov.tolerance == 0.05);
        daskr_ilu_options_defaults(&ilu, sizeof ilu);
        CHECK(ilu.method == DASKR_ILU_ILUT && ilu.lenpfac == 0);
        daskr_krylov_options_defaults(NULL, sizeof(daskr_krylov_options));
        daskr_ilu_options_defaults(NULL, sizeof(daskr_ilu_options));
    }

    /* Scalar tolerances, without and with the Jacobian, and with roots */
    config.ntol = 1;
    config.rtol = &rtol;
    config.atol = &atol;
    solve_robertson(s, &config, 0, 0);
    solve_robertson(s, &config, 1, 0);
    solve_robertson(s, &config, 1, 2);

    /* Vector tolerances, in another handle at the same time */
    {
        daskr_solver *s2 = daskr_create();
        daskr_config config2;
        double rt[3], at[3], y2[3] = {1.0, 0.0, 0.0}, yd2[3] = {-0.04, 0.04, 0.0};

        CHECK(s2 != NULL && s2 != s);
        daskr_config_defaults(&config2, sizeof config2);
        config2.ntol = 3;
        config2.rtol = rtol3;
        config2.atol = atol3;
        CHECK(INITIALIZE(s2, NULL, &config2) == DASKR_SUCCESS);
        CHECK(daskr_start(s2, 0.0, y2, yd2) == DASKR_SUCCESS);
        CHECK(daskr_solve(s2, 0.4, NULL, &t, y2, yd2, NULL) == DASKR_TOUT_REACHED);
        /* The configuration was copied */
        rtol3[0] = 5.0;
        CHECK(daskr_get_tolerances(s2, rt, at) == DASKR_SUCCESS);
        CHECK(rt[0] == 1.0e-6 && rt[1] == 1.0e-6 && at[1] == 1.0e-12 && at[2] == 1.0e-8);
        /* tstop and step mode */
        CHECK(daskr_start(s2, 0.0, y, ydot) == DASKR_SUCCESS);
        code = daskr_step(s2, 1.0, &tstop, &t, y, ydot, NULL);
        CHECK(code == DASKR_STEP_TAKEN);
        CHECK(strcmp(daskr_message(s2), "a step was taken") == 0);
        while (code == DASKR_STEP_TAKEN) code = daskr_step(s2, 1.0, &tstop, &t, y, ydot, NULL);
        CHECK(code == DASKR_TOUT_REACHED || code == DASKR_TSTOP_REACHED);
        CHECK(fabs(t - 1.0) < 1.0e-12);
        CHECK(daskr_set_max_step(s2, 0.1) == DASKR_SUCCESS);
        /* The order cannot be lowered below the order of the next step: 3 is legal after
           a step of order 3 or less, else it is the reason DASKR_ILLEGAL_ORDER_CHANGE */
        {
            daskr_statistics st;
            CHECK(daskr_get_statistics(s2, &st, sizeof st) == DASKR_SUCCESS);
            if (st.order_next <= 3) {
                CHECK_STATUS(s2, DASKR_SUCCESS, daskr_set_max_order(s2, 3), 0, "success");
            } else {
                CHECK_STATUS(s2, DASKR_ILLEGAL_INPUT, daskr_set_max_order(s2, 3),
                             DASKR_ILLEGAL_ORDER_CHANGE, "illegal input");
            }
            CHECK_STATUS(s2, DASKR_ILLEGAL_INPUT, daskr_set_max_order(s2, 6),
                         DASKR_ILLEGAL_MAX_ORDER, "illegal input");
            CHECK_STATUS(s2, DASKR_ILLEGAL_INPUT, daskr_set_max_order(s2, 0),
                         DASKR_ILLEGAL_MAX_ORDER, "illegal input");
            CHECK_STATUS(s2, DASKR_SUCCESS, daskr_set_max_order(s2, 5), 0, "success");
        }
        daskr_destroy(s2);
    }

    /* One linear solver for two handles, released before they are used */
    {
        daskr_linear_solver *ls = daskr_dense_solver(robertson_jac);
        daskr_solver *two[2];
        double yt[2][3], ydt[2][3];
        int k;

        CHECK(ls != NULL);
        for (k = 0; k < 2; k++) {
            two[k] = daskr_create();
            CHECK(two[k] != NULL && INITIALIZE(two[k], ls, &config) == DASKR_SUCCESS);
        }
        daskr_linear_solver_destroy(ls);
        for (k = 0; k < 2; k++) {
            yt[k][0] = 1.0;
            yt[k][1] = yt[k][2] = 0.0;
            ydt[k][0] = -0.04;
            ydt[k][1] = 0.04;
            ydt[k][2] = 0.0;
            CHECK(daskr_start(two[k], 0.0, yt[k], ydt[k]) == DASKR_SUCCESS);
        }
        for (k = 0; k < 2; k++) {
            code = daskr_solve(two[k], 4.0, NULL, &t, yt[k], ydt[k], NULL);
            CHECK(code == DASKR_TOUT_REACHED);
        }
        CHECK(memcmp(yt[0], yt[1], sizeof yt[0]) == 0);
        daskr_destroy(two[0]);
        daskr_destroy(two[1]);
    }

    /* A handle is released after use, and NULL is ignored */
    daskr_destroy(s);
    daskr_destroy(NULL);

    /* Many cycles: the memory goes back (checked by valgrind) */
    for (code = 0; code < 20; code++) {
        s = daskr_create();
        CHECK(s != NULL);
        config.ntol = 1;
        CHECK(INITIALIZE(s, NULL, &config) == DASKR_SUCCESS);
        CHECK(INITIALIZE(s, NULL, &config) == DASKR_SUCCESS);
        daskr_destroy(s);
    }

    /* The memory goes back: the heap does not grow with the cycles (a leak of the handle
       would add its size 200 times) */
    {
        long before, after;
        int cycle;
        daskr_preconditioner *p;
        daskr_linear_solver *ls;

        config.ntol = 1;
        for (cycle = 0; cycle < 220; cycle++) {
            if (cycle == 20) before = heap_in_use(); /* after the first allocations */
            s = daskr_create();
            CHECK(s != NULL);
            p = daskr_banded_preconditioner(1, 1);
            ls = daskr_krylov_solver(p, NULL);
            CHECK(p != NULL && ls != NULL);
            CHECK(INITIALIZE(s, ls, &config) == DASKR_SUCCESS);
            daskr_preconditioner_destroy(p);
            daskr_linear_solver_destroy(ls);
            CHECK(daskr_start(s, 0.0, y, ydot) == DASKR_SUCCESS);
            daskr_destroy(s);
        }
        after = heap_in_use();
        if (before >= 0) CHECK(after - before < 4096);
    }

    if (nfail != 0) {
        printf("test_lifecycle: %d FAILED\n", nfail);
        return 1;
    }
    printf("test_lifecycle: all passed\n");
    return 0;
}
