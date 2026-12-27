/* The heat equation on the unit square, u_t = u_xx + u_yy, with u = 0 on the boundary and
 * u(x, y, 0) = 16 x (1 - x) y (1 - y). The (M+2) x (M+2) mesh gives a DAE system of size
 * NEQ = (M+2)^2: an ODE at each interior point, and the equation u = 0 at each boundary
 * point. It is the problem of example/example_heat_ilu.f90, solved on 0 <= t <= 10.24.
 *
 * It shows the Krylov method with the sparse preconditioner of the library: an incomplete
 * LU factorization (ILUT) of a sparse approximation of the iteration matrix, with
 * half-bandwidths 1 (it ignores the coupling in the y direction). Its options choose the
 * storage, the method, the reordering and the scaling. The rest is as in heat.c. The
 * program returns 0 if the integration was successful, and 1 otherwise. */

#include <daskr/daskr.h>

#include <math.h>
#include <stdio.h>

#define M 10
#define NEQ ((M + 2) * (M + 2))
#define NROOTS 2

/* The problem constants, given to the callbacks through the user data pointer. */
typedef struct {
    int m;
    double coeff; /* 1/dx^2, with the mesh spacing dx = 1/(M+1) */
} problem;

/* Residual: delta = u' - (u_xx + u_yy) at the interior points, and delta = u on the
   boundary. The points are numbered by rows: i = j + (M+2) k. */
static int res(int neq, double t, const double *u, const double *udot, double cj,
               double *delta, void *data)
{
    const problem *p = data;
    const int m2 = p->m + 2;
    int j, k;
    (void)t; (void)cj;

    for (j = 0; j < neq; j++) delta[j] = u[j];
    for (k = 1; k <= p->m; k++) {
        for (j = 1; j <= p->m; j++) {
            const int i = j + m2 * k;
            const double temx = u[i - 1] + u[i + 1];
            const double temy = u[i - m2] + u[i + m2];
            delta[i] = udot[i] - (temx + temy - 4.0 * u[i]) * p->coeff;
        }
    }
    return 0;
}

/* Root functions: max(u) - 0.1 and max(u) - 0.01. */
static int roots(int neq, double t, const double *u, const double *udot, int nroots,
                 double *rval, void *data)
{
    double umax = u[0];
    int i;
    (void)t; (void)udot; (void)nroots; (void)data;

    for (i = 1; i < neq; i++)
        if (u[i] > umax) umax = u[i];
    rval[0] = umax - 0.1;
    rval[1] = umax - 0.01;
    return 0;
}

int main(void)
{
    const double rtol = 0.0, atol = 1.0e-5;
    problem p;
    daskr_solver *solver = daskr_create();
    daskr_config config;
    daskr_preconditioner *preconditioner;
    daskr_linear_solver *linear_solver;
    daskr_ilu_options ilu;
    daskr_statistics stats;
    double u[NEQ], udot[NEQ], dx, t, tout, umax = 1.0, avdim;
    int jroot[NROOTS];
    int code, i, j, k, iout;

    if (solver == NULL) {
        fprintf(stderr, "out of memory\n");
        return 1;
    }
    p.m = M;
    dx = 1.0 / (M + 1);
    p.coeff = 1.0 / (dx * dx);

    /* Initial values: u from the polynomial, udot = 0 (the solver corrects the algebraic
       relations during the first steps). */
    for (k = 0; k <= M + 1; k++) {
        for (j = 0; j <= M + 1; j++) {
            const double x = j * dx, y = k * dx;
            u[j + (M + 2) * k] = 16.0 * x * (1.0 - x) * y * (1.0 - y);
        }
    }
    for (i = 0; i < NEQ; i++) udot[i] = 0.0;

    /* Options of the solver */
    daskr_config_defaults(&config, sizeof config);
    config.ntol = 1; /* scalar tolerances */
    config.rtol = &rtol;
    config.atol = &atol;

    /* Krylov method, preconditioned by the incomplete LU factorization of a sparse
       approximation of the iteration matrix, with half-bandwidths 1 (at least 1 is
       required). daskr_krylov_solver() copies the preconditioner. */
    daskr_ilu_options_defaults(&ilu, sizeof ilu);
    ilu.ml = 1;
    ilu.mu = 1;
    ilu.lenpfac = 5;     /* average number of nonzeros per row of the approximation */
    ilu.lenplufac = 5;   /* average fill-in per row of the factors */
    ilu.method = DASKR_ILU_ILUT;
    ilu.lfil = 5;        /* fill-in parameter of ILUT */
    ilu.tolilut = 0.001; /* drop tolerance */
    ilu.permtol = 0.01;  /* only used by DASKR_ILU_ILUTP */
    ilu.reorder = 1;     /* reverse Cuthill-McKee reordering */
    ilu.row_norm = 1;    /* scale the rows by their norms ... */
    ilu.norm_type = 2;   /* ... the 2-norm */
    ilu.scale_columns = 1;
    preconditioner = daskr_ilu_preconditioner(&ilu);
    linear_solver = daskr_krylov_solver(preconditioner, NULL);
    if (preconditioner == NULL || linear_solver == NULL) {
        fprintf(stderr, "out of memory\n");
        daskr_destroy(solver);
        return 1;
    }
    daskr_preconditioner_destroy(preconditioner);

    printf("HEATILU: Heat Equation Example Program for DASKR (C API)\n\n");
    printf("M+2 by M+2 mesh, M = %3d,  System size NEQ = %4d\n", M, NEQ);
    printf("Root functions are: R1 = max(u) - 0.1 and R2 = max(u) - 0.01\n");
    printf("Linear solver method: Krylov, with ILU preconditioner, ML = %d  MU = %d\n",
           ilu.ml, ilu.mu);
    printf("Incomplete factorization option = %d (1 = ILUT, 2 = ILUTP)\n",
           ilu.method);
    printf("Tolerances are RTOL = %9.1e  ATOL = %9.1e\n\n", rtol, atol);

    code = daskr_initialize(solver, res, NEQ, &config, roots, NROOTS, linear_solver, &p);
    daskr_linear_solver_destroy(linear_solver); /* the solver has its own copy */
    if (code < 0) goto fail;
    code = daskr_start(solver, 0.0, u, udot);
    if (code < 0) goto fail;

    printf("%-11s %-11s %-3s %-12s %-6s %-6s %-6s\n", "t", "UMAX", "NQ", "H", "STEPS",
           "NNI", "NLI");
    tout = 0.01;
    for (iout = 0; iout <= 10; iout++, tout *= 2.0) {
        int solved;
        do {
            solved = daskr_solve(solver, tout, NULL, &t, u, udot, jroot);
            if (solved < 0) {
                code = solved;
                goto fail;
            }
            umax = 0.0;
            for (i = 0; i < NEQ; i++)
                if (fabs(u[i]) > umax) umax = fabs(u[i]);
            code = daskr_get_statistics(solver, &stats, sizeof stats);
            if (code < 0) goto fail;
            printf("%-11.5e %-11.4e %3d %-12.3e %6ld %6ld %6ld\n", t, umax, stats.order_last,
                   stats.h_last, (long)stats.nst, (long)stats.nni, (long)stats.nli);
            if (solved == DASKR_ROOT_FOUND) {
                /* A root was found before tout: report it and call again. */
                printf("%14s*****   Root found, JROOT = %2d %2d\n", "", jroot[0], jroot[1]);
            }
        } while (solved == DASKR_ROOT_FOUND);
    }

    /* The residual evaluations include those of the preconditioner setup. The ratio
       NLI/NNI is the average dimension of the Krylov subspace. */
    avdim = stats.nni != 0 ? (double)stats.nli / (double)stats.nni : 0.0;
    printf("\nFinal statistics for this run:\n");
    printf("Number of time steps ................ = %5ld\n", (long)stats.nst);
    printf("Number of residual evaluations ...... = %5ld\n", (long)(stats.nre + stats.nre_precond));
    printf("Number of root function evaluations . = %5ld\n", (long)stats.nrte);
    printf("Number of preconditioner evaluations   = %5ld\n", (long)stats.nje);
    printf("Number of preconditioner solves ..... = %5ld\n", (long)stats.nps);
    printf("Number of nonlinear iterations ...... = %5ld\n", (long)stats.nni);
    printf("Number of linear iterations ......... = %5ld\n", (long)stats.nli);
    printf("Average Krylov subspace dimension ... = %8.4f\n", avdim);
    printf(" %5ld nonlinear conv. failures, %5ld linear conv. failures\n", (long)stats.ncfn,
           (long)stats.ncfl);

    daskr_destroy(solver);
    /* The solution decays exponentially: at t = 10.24 it is below the lowest root level. */
    return umax < 0.01 ? 0 : 1;

fail:
    fprintf(stderr, "error: status %s (%d), reason %d: %s\n", daskr_status_string(code),
            code, daskr_status_detail(solver), daskr_message(solver));
    daskr_destroy(solver);
    return 1;
}
