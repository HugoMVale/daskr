/* Layout of the structures of the header against that of the `bind(C)` types of
   `daskr_capi` (test/capi_layout.f90): the offset of each member, and the size, as the C
   compiler sees them (offsetof, sizeof) and as the Fortran compiler does. The library
   writes and reads the structures through the Fortran types, so any difference (two
   members swapped, a missing one, another type) breaks the ABI. */

#include "check.h"

#include <stddef.h>

/* The members of the structures, in the order of the header */
#define CONFIG_MEMBERS(X) \
    X(ntol) \
    X(rtol) \
    X(atol) \
    X(linear_solver) \
    X(ml) \
    X(mu) \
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
    X(initial_step_tolerance) \
    X(krylov_max_dimension) \
    X(krylov_orthogonalization) \
    X(krylov_max_restarts) \
    X(krylov_tolerance) \
    X(preconditioner) \
    X(precond_ml) \
    X(precond_mu) \
    X(ilu_method) \
    X(ilu_lenpfac) \
    X(ilu_lenplufac) \
    X(ilu_lfil) \
    X(ilu_reorder) \
    X(ilu_row_norm) \
    X(ilu_norm_type) \
    X(ilu_scale_columns) \
    X(ilu_tolilut) \
    X(ilu_permtol)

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

#define CALLBACKS_MEMBERS(X) \
    X(res) \
    X(jac) \
    X(psetup) \
    X(psolve) \
    X(roots)

/* From test/capi_layout.f90: the offsets of the members, then the size; the count */
extern int daskr_test_layout_config(int *offsets, int cap);
extern int daskr_test_layout_statistics(int *offsets, int cap);
extern int daskr_test_layout_callbacks(int *offsets, int cap);

#define NAME(m) #m,
#define OFFSET_CONFIG(m) (int)offsetof(daskr_config, m),
#define OFFSET_STATISTICS(m) (int)offsetof(daskr_statistics, m),
#define OFFSET_CALLBACKS(m) (int)offsetof(daskr_callbacks, m),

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

int main(void)
{
    COMPARE(CONFIG, config, daskr_config);
    COMPARE(STATISTICS, statistics, daskr_statistics);
    COMPARE(CALLBACKS, callbacks, daskr_callbacks);

    if (nfail != 0) {
        printf("test_layout: %d FAILED\n", nfail);
        return 1;
    }
    printf("test_layout: all passed\n");
    return 0;
}
