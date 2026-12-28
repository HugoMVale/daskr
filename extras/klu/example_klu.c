/* The heat equation on the unit square, u_t = u_xx + u_yy, with u = 0 on the boundary and
 * u(x, y, 0) = sin(pi x) sin(pi y), solved with the sparse solver of KLU.
 *
 * It is the problem of c/example/heat.c on a finer mesh, M x M points. The program gives the
 * pattern of the iteration matrix, by columns, and daskr evaluates the elements by finite
 * differences: 5 or a few more residuals for each matrix, whatever the size. The program
 * compares the result with the exact solution of the semi-discrete problem, and returns 0 if
 * it is right, and 1 otherwise. */

#include <daskr/daskr_klu.h>

#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#define M 41
#define NEQ (M * M)
#define PI 3.14159265358979323846

static int inside(int k)
{
    const int i = k % M, j = k / M;
    return i > 0 && i < M - 1 && j > 0 && j < M - 1;
}

/* delta = u' - (u_xx + u_yy) at the interior points, and delta = u on the boundary. The
   points are numbered by rows: k = i + M*j. */
static int res(int neq, double t, const double *u, const double *udot, double cj,
               double *delta, void *data)
{
    const double coeff = (double)(M - 1) * (M - 1); /* 1/dx^2 */
    int k;

    (void)t;
    (void)cj;
    (void)data;
    for (k = 0; k < neq; k++) {
        if (inside(k)) {
            delta[k] = udot[k] - coeff * (u[k - 1] + u[k + 1] + u[k - M] + u[k + M] -
                                          4.0 * u[k]);
        } else {
            delta[k] = u[k];
        }
    }
    return 0;
}

/* The pattern: the column k has the rows of the equations that contain u[k]. */
static void pattern(int *colptr, int *rowind)
{
    static const int offsets[5] = {-M, -1, 0, 1, M};
    int k, l, nnz = 0;

    for (k = 0; k < NEQ; k++) {
        colptr[k] = nnz;
        for (l = 0; l < 5; l++) {
            const int row = k + offsets[l];
            if (row == k || (row >= 0 && row < NEQ && inside(row))) rowind[nnz++] = row;
        }
    }
    colptr[NEQ] = nnz;
}

int main(void)
{
    const double rtol = 0.0, atol = 1.0e-6;
    static int colptr[NEQ + 1], rowind[5 * NEQ];
    static double u[NEQ], udot[NEQ];
    daskr_solver *solver = daskr_create();
    daskr_linear_solver *klu;
    daskr_config config;
    daskr_statistics stats;
    double t, lambda, error, max_error = 0.0;
    int code, k, n, ok;

    pattern(colptr, rowind);
    klu = daskr_klu_solver(NEQ, colptr, rowind, NULL);
    if (solver == NULL || klu == NULL) {
        fprintf(stderr, "out of memory\n");
        return 1;
    }

    /* u is an eigenvector of the discrete operator, so that u' = -lambda*u */
    lambda = 8.0 * (M - 1) * (M - 1) * pow(sin(0.5 * PI / (M - 1)), 2);
    for (k = 0; k < NEQ; k++) {
        u[k] = inside(k) ? sin(PI * (k % M) / (M - 1)) * sin(PI * (k / M) / (M - 1)) : 0.0;
        udot[k] = -lambda * u[k];
    }

    daskr_config_defaults(&config, sizeof config);
    config.ntol = 1;
    config.rtol = &rtol;
    config.atol = &atol;

    code = daskr_initialize(solver, res, NEQ, &config, NULL, 0, klu, NULL);
    daskr_linear_solver_destroy(klu); /* the solver has its own copy */
    if (code < 0) goto fail;
    code = daskr_start(solver, 0.0, u, udot);
    if (code < 0) goto fail;

    printf("%d equations, %d elements in the matrix\n\n", NEQ, colptr[NEQ]);
    printf("%-8s %-14s %-10s\n", "t", "max(u)", "error");
    for (n = 1; n <= 5; n++) {
        code = daskr_solve(solver, 0.05 * n, NULL, &t, u, udot, NULL);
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
