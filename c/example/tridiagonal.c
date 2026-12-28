/* The heat equation in one dimension, u_t = u_xx on 0 < x < 1, with u = 0 at both ends and
 * u(x, 0) = sin(pi x), solved with a linear solver written in C.
 *
 * The iteration matrix is tridiagonal, so that the Thomas algorithm (Gaussian elimination
 * without pivoting) solves the linear systems with 3 vectors. The library's banded solver
 * does the same with pivoting; the example shows how to write a solver:
 *
 *  - `initialize` allocates its memory, and `destroy` releases it;
 *  - `setup` evaluates and factorizes the matrix dG/du + cj*dG/dudot;
 *  - `solve` replaces the right-hand side by the solution.
 *
 * The program compares the result with the exact solution of the semi-discrete problem, and
 * returns 0 if it is right, and 1 otherwise. */

#include <daskr/daskr.h>

#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#define NEQ 101
#define PI 3.14159265358979323846

/* ---- The problem ------------------------------------------------------------------------ */

/* User data of the problem */
typedef struct {
    double coeff; /* 1/dx^2 */
} problem;

/* delta = u' - u_xx at the interior points, and delta = u at the ends */
static int res(int neq, double t, const double *u, const double *udot, double cj,
               double *delta, void *data)
{
    const problem *p = data;
    int i;

    (void)t;
    (void)cj;
    delta[0] = u[0];
    for (i = 1; i < neq - 1; i++)
        delta[i] = udot[i] - p->coeff * (u[i - 1] - 2.0 * u[i] + u[i + 1]);
    delta[neq - 1] = u[neq - 1];
    return 0;
}

/* ---- The linear solver ------------------------------------------------------------------ */

/* Its memory: the factors of the matrix. The row i of the matrix is
   (lower[i], diag[i], upper[i]). */
typedef struct {
    double *lower, *diag, *upper;
} factors;

static void tridiagonal_destroy(void *memory)
{
    factors *f = memory;

    free(f->lower);
    free(f->diag);
    free(f->upper);
    free(f);
}

static int tridiagonal_initialize(int neq, void *data, void **memory)
{
    factors *f = calloc(1, sizeof *f);

    (void)data;
    if (f == NULL) return 1; /* out of memory */
    f->lower = malloc((size_t)neq * sizeof(double));
    f->diag = malloc((size_t)neq * sizeof(double));
    f->upper = malloc((size_t)neq * sizeof(double));
    if (f->lower == NULL || f->diag == NULL || f->upper == NULL) {
        tridiagonal_destroy(f);
        return 1;
    }
    *memory = f;
    return 0;
}

static int tridiagonal_setup(daskr_newton_system *system, void *memory)
{
    const problem *p = system->data;
    factors *f = memory;
    const int n = system->neq;
    int i;

    for (i = 0; i < n; i++) {
        const int inside = i > 0 && i < n - 1;
        f->lower[i] = inside ? -p->coeff : 0.0;
        f->diag[i] = inside ? 2.0 * p->coeff + system->cj : 1.0;
        f->upper[i] = f->lower[i];
    }
    for (i = 1; i < n; i++) {
        if (f->diag[i - 1] == 0.0) return 1; /* singular: try a smaller step */
        f->lower[i] /= f->diag[i - 1];
        f->diag[i] -= f->lower[i] * f->upper[i - 1];
    }
    return f->diag[n - 1] == 0.0;
}

static int tridiagonal_solve(daskr_newton_system *system, double *b, void *memory)
{
    const factors *f = memory;
    const int n = system->neq;
    int i;

    for (i = 1; i < n; i++) b[i] -= f->lower[i] * b[i - 1];
    b[n - 1] /= f->diag[n - 1];
    for (i = n - 2; i >= 0; i--) b[i] = (b[i] - f->upper[i] * b[i + 1]) / f->diag[i];
    return 0;
}

/* ---- The integration -------------------------------------------------------------------- */

int main(void)
{
    const double rtol = 0.0, atol = 1.0e-7;
    const double dx = 1.0 / (NEQ - 1);
    problem p;
    daskr_user_solver_functions functions = {0}; /* the unused members are 0 or NULL */
    daskr_linear_solver *linear_solver;
    daskr_solver *solver = daskr_create();
    daskr_config config;
    daskr_statistics stats;
    double u[NEQ], udot[NEQ], t, lambda, error, max_error = 0.0;
    int code, i, k, ok;

    functions.size = sizeof functions;
    functions.initialize = tridiagonal_initialize;
    functions.setup = tridiagonal_setup;
    functions.solve = tridiagonal_solve;
    functions.destroy = tridiagonal_destroy;
    linear_solver = daskr_user_solver(&functions, NULL);
    if (solver == NULL || linear_solver == NULL) {
        fprintf(stderr, "out of memory\n");
        return 1;
    }

    /* Consistent initial values: u is an eigenvector of the discrete operator, so that
       u' = -lambda*u */
    p.coeff = 1.0 / (dx * dx);
    lambda = 4.0 * p.coeff * pow(sin(0.5 * PI * dx), 2);
    for (i = 0; i < NEQ; i++) {
        u[i] = i == 0 || i == NEQ - 1 ? 0.0 : sin(PI * i * dx);
        udot[i] = -lambda * u[i];
    }

    daskr_config_defaults(&config, sizeof config);
    config.ntol = 1;
    config.rtol = &rtol;
    config.atol = &atol;

    code = daskr_initialize(solver, res, NEQ, &config, NULL, 0, linear_solver, &p);
    daskr_linear_solver_destroy(linear_solver); /* the solver has its own copy */
    if (code < 0) goto fail;
    code = daskr_start(solver, 0.0, u, udot);
    if (code < 0) goto fail;

    printf("%-8s %-14s %-10s\n", "t", "u(0.5, t)", "error");
    for (k = 1; k <= 5; k++) {
        code = daskr_solve(solver, 0.1 * k, NULL, &t, u, udot, NULL);
        if (code < 0) goto fail;
        error = fabs(u[NEQ / 2] - exp(-lambda * t));
        if (error > max_error) max_error = error;
        printf("%-8.2f %-14.8f %-10.1e\n", t, u[NEQ / 2], error);
    }

    code = daskr_get_statistics(solver, &stats, sizeof stats);
    if (code < 0) goto fail;
    printf("\nsteps %ld, residuals %ld, matrices %ld\n", (long)stats.nst, (long)stats.nre,
           (long)stats.nje);

    ok = max_error < 100.0 * atol;
    printf("%s\n", ok ? "Result OK" : "Result WRONG");
    daskr_destroy(solver);
    return ok ? 0 : 1;

fail:
    fprintf(stderr, "error: %s: %s\n", daskr_status_string(code), daskr_message(solver));
    daskr_destroy(solver);
    return 1;
}
