/* Layout of the structures of the header against that of the `bind(C)` types of
   `daskr_capi` (test/capi_layout.f90): the offset of each member, and the size, as the C
   compiler sees them (offsetof, sizeof) and as the Fortran compiler does. The library
   writes and reads the structures through the Fortran types, so any difference (two
   members swapped, a missing one, another type) breaks the ABI. */

#include "check.h"

#include <stddef.h>

/* The members of the structures, in the order of the header */
#define CONFIG_MEMBERS(X) \
    X(size) \
    X(ntol) \
    X(rtol) \
    X(atol) \
    X(hmax) \
    X(h0) \
    X(max_order) \
    X(max_steps) \
    X(nonnegative) \
    X(constraints) \
    X(initial_conditions) \
    X(algebraic) \
    X(exclude_algebraic) \
    X(initial_max_iterations) \
    X(initial_max_jacobians) \
    X(initial_max_h) \
    X(initial_line_search) \
    X(initial_newton_factor) \
    X(initial_step_tolerance)

#define STATISTICS_MEMBERS(X) \
    X(nst) \
    X(nre) \
    X(nje) \
    X(netf) \
    X(ncfn) \
    X(ncfl) \
    X(nni) \
    X(nli) \
    X(nps) \
    X(nrte) \
    X(nre_precond) \
    X(h_last) \
    X(h_next) \
    X(tn) \
    X(order_last) \
    X(order_next)

#define KRYLOV_MEMBERS(X) \
    X(max_dimension) \
    X(orthogonalization) \
    X(max_restarts) \
    X(tolerance)

#define ILU_MEMBERS(X) \
    X(ml) \
    X(mu) \
    X(lenpfac) \
    X(lenplufac) \
    X(method) \
    X(lfil) \
    X(reorder) \
    X(row_norm) \
    X(norm_type) \
    X(scale_columns) \
    X(tolilut) \
    X(permtol)

#define SYSTEM_MEMBERS(X) \
    X(neq) \
    X(t) \
    X(cj) \
    X(h) \
    X(tolerance) \
    X(y) \
    X(ydot) \
    X(residual) \
    X(weights) \
    X(data) \
    X(iterations) \
    X(preconditioner_solves) \
    X(internal)

#define FUNCTIONS_MEMBERS(X) \
    X(iterative) \
    X(tolerance) \
    X(initialize) \
    X(setup) \
    X(solve) \
    X(precondition) \
    X(destroy)

#define PRECOND_MEMBERS(X) \
    X(initialize) \
    X(setup) \
    X(solve) \
    X(destroy)

#define MATRIX_MEMBERS(X) \
    X(neq) \
    X(nnz) \
    X(colptr) \
    X(rowind) \
    X(values)

#define SPARSE_MEMBERS(X) \
    X(initialize) \
    X(factorize) \
    X(solve) \
    X(destroy)

#define DENSE_MEMBERS(X) \
    X(neq) \
    X(ml) \
    X(mu) \
    X(ld) \
    X(values) \
    X(pivots)

#define FACTOR_MEMBERS SPARSE_MEMBERS

/* enum daskr_illegal_reason, with the constants that Fortran has, too */
#define ILLEGAL_REASONS(X) \
    X(DASKR_ILLEGAL_NONE) \
    X(DASKR_ILLEGAL_NEQ) \
    X(DASKR_ILLEGAL_MAX_ORDER) \
    X(DASKR_ILLEGAL_RTOL) \
    X(DASKR_ILLEGAL_ATOL) \
    X(DASKR_ILLEGAL_TOL_ZERO) \
    X(DASKR_ILLEGAL_TSTOP_BEHIND_TOUT) \
    X(DASKR_ILLEGAL_HMAX) \
    X(DASKR_ILLEGAL_TOUT_BEHIND_T) \
    X(DASKR_ILLEGAL_H0) \
    X(DASKR_ILLEGAL_WEIGHT) \
    X(DASKR_ILLEGAL_TOUT_TOO_CLOSE) \
    X(DASKR_ILLEGAL_TSTOP_BEHIND_T) \
    X(DASKR_ILLEGAL_ML) \
    X(DASKR_ILLEGAL_MU) \
    X(DASKR_ILLEGAL_TOUT_EQUAL_T) \
    X(DASKR_ILLEGAL_KRYLOV_MAX_DIMENSION) \
    X(DASKR_ILLEGAL_KRYLOV_ORTHOGONALIZATION) \
    X(DASKR_ILLEGAL_KRYLOV_MAX_RESTARTS) \
    X(DASKR_ILLEGAL_KRYLOV_TOLERANCE) \
    X(DASKR_ILLEGAL_ALGEBRAIC) \
    X(DASKR_ILLEGAL_IC_CONTROLS) \
    X(DASKR_ILLEGAL_CONSTRAINTS) \
    X(DASKR_ILLEGAL_Y_CONSTRAINTS) \
    X(DASKR_ILLEGAL_NROOTS) \
    X(DASKR_ILLEGAL_ROOTS_TOO_CLOSE) \
    X(DASKR_ILLEGAL_NOT_INITIALIZED) \
    X(DASKR_ILLEGAL_NOT_STARTED) \
    X(DASKR_ILLEGAL_CALLBACK) \
    X(DASKR_ILLEGAL_SIZE) \
    X(DASKR_ILLEGAL_OPTION) \
    X(DASKR_ILLEGAL_IC_AFTER_STEP) \
    X(DASKR_ILLEGAL_LINEAR_SOLVER) \
    X(DASKR_ILLEGAL_PRECONDITIONER) \
    X(DASKR_ILLEGAL_AFTER_FAILURE) \
    X(DASKR_ILLEGAL_NOT_FINITE) \
    X(DASKR_ILLEGAL_REENTRANT_CALL) \
    X(DASKR_ILLEGAL_ORDER_CHANGE)

/* From test/capi_layout.f90: the offsets of the members, then the size; the count */
extern int daskr_test_layout_config(int *offsets, int cap);
extern int daskr_test_layout_statistics(int *offsets, int cap);
extern int daskr_test_layout_krylov_options(int *offsets, int cap);
extern int daskr_test_layout_ilu_options(int *offsets, int cap);
extern int daskr_test_layout_newton_system(int *offsets, int cap);
extern int daskr_test_layout_solver_functions(int *offsets, int cap);
extern int daskr_test_layout_preconditioner_functions(int *offsets, int cap);
extern int daskr_test_layout_sparse_matrix(int *offsets, int cap);
extern int daskr_test_layout_sparse_functions(int *offsets, int cap);
extern int daskr_test_layout_matrix(int *offsets, int cap);
extern int daskr_test_layout_matrix_functions(int *offsets, int cap);

extern int daskr_test_illegal_reasons(int *values, int cap);

#define NAME(m) #m,
#define VALUE(m) m,
#define OFFSET_CONFIG(m) (int)offsetof(daskr_config, m),
#define OFFSET_STATISTICS(m) (int)offsetof(daskr_statistics, m),
#define OFFSET_KRYLOV(m) (int)offsetof(daskr_krylov_options, m),
#define OFFSET_ILU(m) (int)offsetof(daskr_ilu_options, m),
#define OFFSET_SYSTEM(m) (int)offsetof(daskr_newton_system, m),
#define OFFSET_PRECOND(m) (int)offsetof(daskr_user_preconditioner_functions, m),
#define OFFSET_MATRIX(m) (int)offsetof(daskr_sparse_matrix, m),
#define OFFSET_SPARSE(m) (int)offsetof(daskr_sparse_solver_functions, m),
#define OFFSET_DENSE(m) (int)offsetof(daskr_matrix, m),
#define OFFSET_FACTOR(m) (int)offsetof(daskr_matrix_functions, m),
#define OFFSET_FUNCTIONS(m) (int)offsetof(daskr_user_solver_functions, m),

#define COMPARE(NAMEU, namel, type)                                                      \
    do {                                                                                 \
        static const char *const names[] = {NAMEU##_MEMBERS(NAME) "sizeof"};             \
        static const int c_offsets[] = {NAMEU##_MEMBERS(OFFSET_##NAMEU)                  \
                                        (int)sizeof(type)};                              \
        int n = (int)(sizeof c_offsets / sizeof c_offsets[0]), i;                        \
        int f_offsets[64] = {0};                                                         \
        int nf = daskr_test_layout_##namel(f_offsets, 64);                               \
        CHECK(nf == n);                                                                  \
        for (i = 0; i < n && i < nf; i++) {                                              \
            if (c_offsets[i] != f_offsets[i])                                            \
                printf(#type ": %s is at %d in C and at %d in Fortran\n", names[i],     \
                       c_offsets[i], f_offsets[i]);                                      \
            CHECK(c_offsets[i] == f_offsets[i]);                                         \
        }                                                                                \
    } while (0)

static void compare_illegal_reasons(void)
{
    static const char *const names[] = {ILLEGAL_REASONS(NAME)};
    static const int c_values[] = {ILLEGAL_REASONS(VALUE)};
    const int n = (int)(sizeof c_values / sizeof c_values[0]);
    int f_values[64] = {0}, i;

    CHECK(daskr_test_illegal_reasons(f_values, 64) == n);
    for (i = 0; i < n; i++) {
        /* The only difference, until the next version of the ABI */
        const int expected = c_values[i] == DASKR_ILLEGAL_PRECONDITIONER ? 47 : c_values[i];
        if (f_values[i] != expected)
            printf("%s is %d in C and %d in Fortran\n", names[i], c_values[i], f_values[i]);
        CHECK(f_values[i] == expected);
    }
}

int main(void)
{
    COMPARE(CONFIG, config, daskr_config);
    COMPARE(STATISTICS, statistics, daskr_statistics);
    COMPARE(KRYLOV, krylov_options, daskr_krylov_options);
    COMPARE(ILU, ilu_options, daskr_ilu_options);
    COMPARE(SYSTEM, newton_system, daskr_newton_system);
    COMPARE(FUNCTIONS, solver_functions, daskr_user_solver_functions);
    COMPARE(PRECOND, preconditioner_functions, daskr_user_preconditioner_functions);
    COMPARE(MATRIX, sparse_matrix, daskr_sparse_matrix);
    COMPARE(SPARSE, sparse_functions, daskr_sparse_solver_functions);
    COMPARE(DENSE, matrix, daskr_matrix);
    COMPARE(FACTOR, matrix_functions, daskr_matrix_functions);
    compare_illegal_reasons();

    if (nfail != 0) {
        printf("test_layout: %d FAILED\n", nfail);
        return 1;
    }
    printf("test_layout: all passed\n");
    return 0;
}
