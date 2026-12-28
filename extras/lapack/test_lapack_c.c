/* The C constructors of the LAPACK solvers against the solvers of the library. */

#include "sparse_problems.h"

#include <daskr/daskr_lapack.h>

static void compare(grid *g, daskr_linear_solver *library, daskr_linear_solver *lapack)
{
    const double tol = 1.0e-6;
    const int neq = grid_neq(g);
    daskr_statistics st1 = {0}, st2 = {0};
    double *y1 = malloc((size_t)neq * sizeof(double));
    double *y2 = malloc((size_t)neq * sizeof(double));

    CHECK(library != NULL && lapack != NULL);
    CHECK(grid_integrate(g, library, tol, y1, &st1) == DASKR_TOUT_REACHED);
    CHECK(grid_integrate(g, lapack, tol, y2, &st2) == DASKR_TOUT_REACHED);
    CHECK(difference(neq, y1, y2) < 20.0 * tol);
    printf("%s, %d equations: difference %.1e, steps %ld and %ld\n",
           g->web ? "food web" : "heat", neq, difference(neq, y1, y2), (long)st1.nst,
           (long)st2.nst);
    daskr_linear_solver_destroy(library);
    daskr_linear_solver_destroy(lapack);
    free(y1);
    free(y2);
}

/* The Jacobian of Robertson's problem, with the small dense solvers */
static void robertson(void)
{
    const double rtol = 1.0e-6, atol = 1.0e-9;
    daskr_linear_solver *ls[2];
    double y[2][3];
    int k;

    ls[0] = daskr_dense_solver(robertson_jac);
    ls[1] = daskr_lapack_dense_solver(robertson_jac);
    for (k = 0; k < 2; k++) {
        daskr_solver *s = daskr_create();
        daskr_config config;
        double ydot[3] = {-0.04, 0.04, 0.0}, t;

        y[k][0] = 1.0;
        y[k][1] = y[k][2] = 0.0;
        daskr_config_defaults(&config, sizeof config);
        config.ntol = 1;
        config.rtol = &rtol;
        config.atol = &atol;
        CHECK(daskr_initialize(s, robertson_res, 3, &config, NULL, 0, ls[k], NULL) == 0);
        CHECK(daskr_start(s, 0.0, y[k], ydot) == 0);
        CHECK(daskr_solve(s, 40.0, NULL, &t, y[k], ydot, NULL) == DASKR_TOUT_REACHED);
        daskr_linear_solver_destroy(ls[k]);
        daskr_destroy(s);
    }
    CHECK(difference(3, y[0], y[1]) < 1.0e-5);
}

int main(void)
{
    grid heat = {0}, web = {0};
    int band;

    heat.n = 9;
    web.web = 1;
    web.n = 7;
    compare(&heat, daskr_dense_solver(NULL), daskr_lapack_dense_solver(NULL));
    compare(&web, daskr_dense_solver(NULL), daskr_lapack_dense_solver(NULL));
    band = grid_bandwidth(&heat);
    compare(&heat, daskr_banded_solver(band, band, NULL),
            daskr_lapack_banded_solver(band, band, NULL));
    band = grid_bandwidth(&web);
    compare(&web, daskr_banded_solver(band, band, NULL),
            daskr_lapack_banded_solver(band, band, NULL));
    robertson();

    if (nfail != 0) {
        printf("test_lapack_c: %d FAILED\n", nfail);
        return 1;
    }
    printf("test_lapack_c: all passed\n");
    return 0;
}
