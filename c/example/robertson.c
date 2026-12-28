/* Robertson's chemical kinetics problem, a DAE of index 1:
 *
 *    y1' = -0.04 y1 + 1e4 y2 y3
 *    y2' =  0.04 y1 - 1e4 y2 y3 - 3e7 y2^2
 *     0  =  y1 + y2 + y3 - 1
 *
 * with y(0) = (1, 0, 0). It shows: the direct dense method with an analytic Jacobian,
 * vector tolerances, the calculation of consistent initial values (DASKR_IC_ALGEBRAIC),
 * root finding with continuation after DASKR_ROOT_FOUND, and the final statistics.
 *
 * The program returns 0 if the solution is right, and 1 otherwise. */

#include <daskr/daskr.h>

#include <math.h>
#include <stdio.h>

#define NEQ 3
#define NROOTS 2

/* Residual: delta = G(t, y, ydot). */
static int res(int neq, double t, const double *y, const double *ydot, double cj,
               double *delta, void *data)
{
    (void)neq; (void)t; (void)cj; (void)data;
    delta[0] = ydot[0] + 0.04 * y[0] - 1.0e4 * y[1] * y[2];
    delta[1] = ydot[1] - 0.04 * y[0] + 1.0e4 * y[1] * y[2] + 3.0e7 * y[1] * y[1];
    delta[2] = y[0] + y[1] + y[2] - 1.0;
    return 0;
}

/* Iteration matrix dG/dy + cj dG/dydot, stored by columns: element (i, j) is
   pd[i + j * ldpd]. The solver sets pd to zero before the call. */
static int jac(int neq, double t, const double *y, const double *ydot, double cj,
               int ldpd, double *pd, void *data)
{
    (void)neq; (void)t; (void)ydot; (void)data;
    pd[0 + 0 * ldpd] = 0.04 + cj;
    pd[0 + 1 * ldpd] = -1.0e4 * y[2];
    pd[0 + 2 * ldpd] = -1.0e4 * y[1];
    pd[1 + 0 * ldpd] = -0.04;
    pd[1 + 1 * ldpd] = 1.0e4 * y[2] + 6.0e7 * y[1] + cj;
    pd[1 + 2 * ldpd] = 1.0e4 * y[1];
    pd[2 + 0 * ldpd] = 1.0;
    pd[2 + 1 * ldpd] = 1.0;
    pd[2 + 2 * ldpd] = 1.0;
    return 0;
}

/* Root functions: y1 = 0.5 and y2 = 2e-5 (y2 goes up, and then down again). */
static int roots(int neq, double t, const double *y, const double *ydot, int nroots,
                 double *rval, void *data)
{
    (void)neq; (void)t; (void)ydot; (void)nroots; (void)data;
    rval[0] = y[0] - 0.5;
    rval[1] = y[1] - 2.0e-5;
    return 0;
}

int main(void)
{
    const double rtol[NEQ] = {1.0e-4, 1.0e-4, 1.0e-4};
    const double atol[NEQ] = {1.0e-6, 1.0e-10, 1.0e-6};
    const int algebraic[NEQ] = {0, 0, 1};

    daskr_solver *solver = daskr_create();
    daskr_config config;
    daskr_linear_solver *linear_solver = daskr_dense_solver(jac);
    daskr_statistics stats;
    double y[NEQ] = {1.0, 0.0, 0.0};
    double ydot[NEQ] = {0.0, 0.0, 0.0}; /* wrong on purpose: they are computed below */
    double t, tout, y_04 = 0.0;
    int jroot[NROOTS];
    int code, k, nroots_found = 0, ok = 0;

    if (solver == NULL || linear_solver == NULL) {
        fprintf(stderr, "out of memory\n");
        return 1;
    }

    /* Options: start from the defaults, then set what differs. The arrays are copied. */
    daskr_config_defaults(&config, sizeof config);
    config.ntol = NEQ; /* vector tolerances */
    config.rtol = rtol;
    config.atol = atol;
    config.initial_conditions = DASKR_IC_ALGEBRAIC;
    config.algebraic = algebraic; /* 1 for algebraic components, 0 for differential ones */

    code = daskr_initialize(solver, res, NEQ, &config, roots, NROOTS, linear_solver, NULL);
    daskr_linear_solver_destroy(linear_solver); /* the solver has its own copy */
    if (code < 0) goto fail;
    code = daskr_start(solver, 0.0, y, ydot);
    if (code < 0) goto fail;

    /* Consistent initial values: y3 from the algebraic equation, and ydot. */
    code = daskr_correct_initial(solver, 0.4, NULL, y, ydot);
    if (code < 0) goto fail;
    printf("Initial values: y = (%.4f, %.4f, %.4f), ydot = (%.4f, %.4f, %.4f)\n\n",
           y[0], y[1], y[2], ydot[0], ydot[1], ydot[2]);

    printf("%-11s %-12s %-12s %-12s\n", "t", "y1", "y2", "y3");
    tout = 0.4;
    for (k = 0; k <= 10; k++, tout *= 10.0) {
        do {
            code = daskr_solve(solver, tout, NULL, &t, y, ydot, jroot);
            if (code < 0) goto fail;
            printf("%-11.4e %-12.6e %-12.4e %-12.6e", t, y[0], y[1], y[2]);
            if (code == DASKR_ROOT_FOUND) {
                /* Not yet at tout: report the root, and call again for the same tout. */
                printf("  root: jroot = (%d, %d)", jroot[0], jroot[1]);
                nroots_found++;
            }
            printf("\n");
        } while (code == DASKR_ROOT_FOUND);
        if (k == 0) y_04 = y[0];
    }

    code = daskr_get_statistics(solver, &stats, sizeof stats);
    if (code < 0) goto fail;
    printf("\nFinal statistics:\n");
    printf("  steps ................ %5ld\n", (long)stats.nst);
    printf("  residual evaluations . %5ld\n", (long)stats.nre);
    printf("  Jacobian evaluations . %5ld\n", (long)stats.nje);
    printf("  root evaluations ..... %5ld\n", (long)stats.nrte);
    printf("  Newton iterations .... %5ld\n", (long)stats.nni);
    printf("  error test failures .. %5ld\n", (long)stats.netf);
    printf("  convergence failures . %5ld\n", (long)stats.ncfn);
    printf("  roots found .......... %5d\n", nroots_found);

    /* Check the result: the reference value y1(0.4) = 0.98517, the conservation of mass, and
       the three roots (y2 up, y2 down, y1 down). */
    ok = fabs(y_04 - 0.98517) < 1.0e-4 && fabs(y[0] + y[1] + y[2] - 1.0) < 1.0e-6 &&
         nroots_found == 3;
    printf("\n%s\n", ok ? "Result OK" : "Result WRONG");

    daskr_destroy(solver);
    return ok ? 0 : 1;

fail:
    fprintf(stderr, "error: status %s (%d), reason %d: %s\n", daskr_status_string(code),
            code, daskr_status_detail(solver), daskr_message(solver));
    daskr_destroy(solver);
    return 1;
}
