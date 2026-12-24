/* daskr_klu_solver() against the banded solver, on the heat equation and the food web. */

#include "sparse_problems.h"

#include <daskr/daskr_klu.h>

static void test_problem(int web, int n, int use_jac)
{
    const double tol = 1.0e-6;
    grid g = {0};
    daskr_linear_solver *banded, *klu;
    daskr_statistics st1 = {0}, st2 = {0};
    double *y1, *y2;
    int *colptr, *rowind, neq;

    g.web = web;
    g.n = n;
    neq = grid_neq(&g);
    y1 = malloc((size_t)neq * sizeof(double));
    y2 = malloc((size_t)neq * sizeof(double));
    banded = daskr_banded_solver(grid_bandwidth(&g), grid_bandwidth(&g), NULL);
    CHECK(grid_integrate(&g, banded, tol, y1, &st1) == DASKR_TOUT_REACHED);
    grid_pattern(&g, &colptr, &rowind);
    klu = daskr_klu_solver(neq, colptr, rowind, use_jac ? heat_sparse_jac : NULL);
    CHECK(klu != NULL);
    g.colptr = colptr;
    g.rowind = rowind;
    CHECK(grid_integrate(&g, klu, tol, y2, &st2) == DASKR_TOUT_REACHED);
    CHECK(difference(neq, y1, y2) < 20.0 * tol);
    printf("%s, %d equations: difference %.1e, steps %ld and %ld\n", web ? "food web" : "heat",
           neq, difference(neq, y1, y2), (long)st1.nst,
           (long)st2.nst);
    daskr_linear_solver_destroy(banded);
    daskr_linear_solver_destroy(klu);
    free(colptr);
    free(rowind);
    free(y1);
    free(y2);
}

int main(void)
{
    test_problem(0, 20, 0);
    test_problem(0, 20, 1);
    test_problem(1, 12, 0);

    if (nfail != 0) {
        printf("test_klu_c: %d FAILED\n", nfail);
        return 1;
    }
    printf("test_klu_c: all passed\n");
    return 0;
}
