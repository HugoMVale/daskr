/* Two problems on a grid of n*n points, for the tests of the sparse solvers:

   - heat: u_t = u_xx + u_yy, with u = 0 on the boundary (as in example/example_heat.f90);
   - food web: a prey and a predator with diffusion (as in example/example_web.f90). The
     predators are algebraic.

   Each one with its pattern, by columns, and with the half-bandwidth of the matrix. */
#ifndef DASKR_TEST_SPARSE_PROBLEMS_H
#define DASKR_TEST_SPARSE_PROBLEMS_H

#include "check.h"

#include <stdlib.h>

typedef struct {
    int web; /* food web, else heat */
    int n;   /* points in each direction */
    const int *colptr, *rowind; /* for heat_sparse_jac() */
    int nres, njac;
} grid;

static int grid_neq(const grid *g) { return (g->web ? 2 : 1) * g->n * g->n; }

static int grid_bandwidth(const grid *g) { return (g->web ? 2 : 1) * g->n; }

static int inside(int n, int i, int j) { return i > 0 && i < n - 1 && j > 0 && j < n - 1; }

static void heat_f(const grid *g, const double *u, double *f)
{
    const int n = g->n;
    const double c = (double)(n - 1) * (n - 1);
    int i, j;

    for (j = 0; j < n; j++) {
        for (i = 0; i < n; i++) {
            const int k = i + n * j;
            f[k] = inside(n, i, j)
                       ? c * (u[k - 1] + u[k + 1] + u[k - n] + u[k + n] - 4.0 * u[k])
                       : -u[k];
        }
    }
}

/* The neighbor of a point in one direction, mirrored at the boundary */
static int neighbor(int n, int i, int step)
{
    const int k = i + step;
    return k < 0 || k > n - 1 ? i - step : k;
}

static void web_f(const grid *g, const double *c, double *f)
{
    const int n = g->n;
    const double dx = 1.0 / (n - 1), fourpi = 16.0 * atan(1.0);
    const double diffusion[2] = {1.0 / (dx * dx), 0.05 / (dx * dx)};
    int i, j, s;

    for (j = 0; j < n; j++) {
        for (i = 0; i < n; i++) {
            const double *here = c + 2 * (i + n * j);
            const double growth = 1.0 + 50.0 * (i * dx) * (j * dx) +
                                  300.0 * sin(fourpi * i * dx) * sin(fourpi * j * dx);
            double rate[2];
            rate[0] = here[0] * (growth - here[0] - 0.5e-6 * here[1]);
            rate[1] = here[1] * (-growth + 1.0e4 * here[0] - here[1]);
            for (s = 0; s < 2; s++) {
                f[2 * (i + n * j) + s] =
                    rate[s] + diffusion[s] * (c[2 * (neighbor(n, i, -1) + n * j) + s] +
                                              c[2 * (neighbor(n, i, 1) + n * j) + s] +
                                              c[2 * (i + n * neighbor(n, j, -1)) + s] +
                                              c[2 * (i + n * neighbor(n, j, 1)) + s] -
                                              4.0 * here[s]);
            }
        }
    }
}

static int grid_algebraic(const grid *g, int k)
{
    return g->web ? k % 2 : !inside(g->n, k % g->n, k / g->n);
}

static int grid_res(int neq, double t, const double *y, const double *ydot, double cj,
                    double *delta, void *data)
{
    grid *g = data;
    int k;

    (void)t;
    (void)cj;
    g->nres++;
    if (g->web) {
        web_f(g, y, delta);
    } else {
        heat_f(g, y, delta);
    }
    for (k = 0; k < neq; k++) delta[k] = (grid_algebraic(g, k) ? 0.0 : ydot[k]) - delta[k];
    return 0;
}

static void grid_initial(const grid *g, double *y, double *ydot)
{
    const int n = g->n, neq = grid_neq(g);
    int i, j, k;

    for (j = 0; j < n; j++) {
        for (i = 0; i < n; i++) {
            const double x = (double)i / (n - 1), z = (double)j / (n - 1);
            const double hump = 16.0 * x * (1.0 - x) * z * (1.0 - z);
            if (g->web) {
                y[2 * (i + n * j)] = 10.0 + hump * hump;
                y[2 * (i + n * j) + 1] = 1.0e5; /* corrected by the solver */
            } else {
                y[i + n * j] = inside(n, i, j) ? hump : 0.0;
            }
        }
    }
    if (g->web) {
        web_f(g, y, ydot);
    } else {
        heat_f(g, y, ydot);
    }
    for (k = 0; k < neq; k++)
        if (grid_algebraic(g, k)) ydot[k] = 0.0;
}

/* Element (row, col) of the pattern? */
static int grid_element(const grid *g, int row, int col)
{
    const int n = g->n, m = g->web ? 2 : 1;
    const int di = abs(row / m % n - col / m % n), dj = abs(row / m / n - col / m / n);

    if (di + dj == 0) return 1;
    if (di + dj > 1 || row % m != col % m) return 0;
    return g->web || inside(n, row % n, row / n);
}

/* The pattern; both arrays are allocated here. */
static void grid_pattern(const grid *g, int **colptr, int **rowind)
{
    const int neq = grid_neq(g), band = grid_bandwidth(g);
    int col, row, nnz = 0;

    *colptr = malloc(((size_t)neq + 1) * sizeof(int));
    *rowind = malloc((size_t)neq * 6 * sizeof(int));
    for (col = 0; col < neq; col++) {
        (*colptr)[col] = nnz;
        for (row = col < band ? 0 : col - band; row <= col + band && row < neq; row++)
            if (grid_element(g, row, col)) (*rowind)[nnz++] = row;
    }
    (*colptr)[neq] = nnz;
}

/* The elements of the matrix of the heat equation */
static int heat_sparse_jac(int neq, double t, const double *y, const double *ydot, double cj,
                           int nnz, double *values, void *data)
{
    grid *g = data;
    const int n = g->n;
    const double c = (double)(n - 1) * (n - 1);
    int col, k;

    (void)t;
    (void)y;
    (void)ydot;
    g->njac++;
    CHECK(nnz == g->colptr[neq]);
    for (col = 0; col < neq; col++) {
        for (k = g->colptr[col]; k < g->colptr[col + 1]; k++) {
            if (values[k] != 0.0) nfail++;
            if (g->rowind[k] != col) {
                values[k] = -c;
            } else {
                values[k] = inside(n, col % n, col / n) ? cj + 4.0 * c : 1.0;
            }
        }
    }
    return 0;
}

/* Integrates with `ls`. `y`: the solution (neq elements). Returns the last code. */
static int grid_integrate(grid *g, const daskr_linear_solver *ls, double tol, double *y,
                          daskr_statistics *st)
{
    const int neq = grid_neq(g);
    const double tend = g->web ? 0.1 : 0.2, rtol = tol, atol = tol;
    daskr_solver *s = daskr_create();
    daskr_config config;
    double *ydot = malloc((size_t)neq * sizeof(double)), t;
    int *algebraic = malloc((size_t)neq * sizeof(int));
    int code, k;

    grid_initial(g, y, ydot);
    for (k = 0; k < neq; k++) algebraic[k] = grid_algebraic(g, k);
    daskr_config_defaults(&config, sizeof config);
    config.ntol = 1;
    config.rtol = &rtol;
    config.atol = &atol;
    config.max_steps = 100000;
    if (g->web) {
        config.initial_conditions = DASKR_IC_ALGEBRAIC;
        config.algebraic = algebraic;
    }
    g->nres = g->njac = 0;
    code = daskr_initialize(s, grid_res, neq, &config, NULL, 0, ls, g);
    if (code == 0) code = daskr_start(s, 0.0, y, ydot);
    if (code == 0) code = daskr_solve(s, tend, NULL, &t, y, ydot, NULL);
    if (code > 0) CHECK(daskr_get_statistics(s, st, sizeof *st) == DASKR_SUCCESS);
    if (code == DASKR_ILLEGAL_INPUT) code = -1000 - daskr_status_detail(s);
    daskr_destroy(s);
    free(ydot);
    free(algebraic);
    return code;
}

/* Largest relative difference */
static double difference(int n, const double *a, const double *b)
{
    double d = 0.0;
    int k;

    for (k = 0; k < n; k++) d = fmax(d, fabs(a[k] - b[k]) / (1.0 + fabs(b[k])));
    return d;
}

#endif /* DASKR_TEST_SPARSE_PROBLEMS_H */
