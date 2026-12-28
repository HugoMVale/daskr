/* Out of memory is a status (DASKR_OUT_OF_MEMORY), not the end of the program.

   1. Sizes that cannot be allocated, because an array would have more than INT_MAX
      elements: the same status as a failed allocation, reproducible on any platform.
   2. Allocations that fail, with a limit of the address space (setrlimit(RLIMIT_AS)): only
      on Linux with glibc, and not under valgrind, which does not accept the limit. The
      limit is lowered in steps, so that the failure falls on each of the allocations of
      daskr_initialize() and daskr_start() in turn.

   After each failure: the handle is not initialized (initialize) or not started (start),
   a correct sequence of calls gives, on the same handle, the result of a new handle bit
   by bit, and a handle destroyed after failures leaves no memory behind. */

#if defined(__linux__)
#define _GNU_SOURCE
#endif
#include <limits.h> /* defines __GLIBC__ */
#include <stdlib.h>
#if defined(__linux__) && defined(__GLIBC__) && \
    (__GLIBC__ > 2 || (__GLIBC__ == 2 && __GLIBC_MINOR__ >= 33))
#include <malloc.h>
#include <sys/resource.h>
#include <unistd.h>
#define HAVE_RLIMIT 1
#endif

#include "check.h"

/* The data of a successful integration of Robertson's problem. */
typedef struct {
    int code;
    double t, y[3], ydot[3];
} run_t;

/* Initialize (3 equations, dense), start, solve up to t = 4, on the handle `s`. */
static run_t robertson(daskr_solver *s)
{
    daskr_linear_solver *ls = daskr_dense_solver(robertson_jac);
    daskr_config config;
    double rtol = 1.0e-6, atol = 1.0e-9;
    double y0[3] = {1.0, 0.0, 0.0}, yd0[3] = {-0.04, 0.04, 0.0};
    run_t r = {0, 0.0, {0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}};

    daskr_config_defaults(&config, sizeof config);
    config.ntol = 1;
    config.rtol = &rtol;
    config.atol = &atol;
    r.code = DASKR_OUT_OF_MEMORY;
    if (ls == NULL) return r;
    r.code = daskr_initialize(s, robertson_res, 3, &config, NULL, 0, ls, NULL);
    daskr_linear_solver_destroy(ls);
    if (r.code != DASKR_SUCCESS) return r;
    r.code = daskr_start(s, 0.0, y0, yd0);
    if (r.code != DASKR_SUCCESS) return r;
    r.code = daskr_solve(s, 4.0, NULL, &r.t, r.y, r.ydot, NULL);
    return r;
}

static int same_run(const run_t *a, const run_t *b)
{
    return a->code == DASKR_TOUT_REACHED && a->code == b->code && a->t == b->t &&
           memcmp(a->y, b->y, sizeof a->y) == 0 && memcmp(a->ydot, b->ydot, sizeof a->ydot) == 0;
}

/* The handle is valid after a failure: the next sequence is correct and gives `ref`. */
static void check_recovers(daskr_solver *s, const run_t *ref)
{
    run_t r = robertson(s);

    CHECK(same_run(&r, ref));
}

static void check_oom(daskr_solver *s, int code, const char *what)
{
    if (code != DASKR_OUT_OF_MEMORY) printf("  (%s: code %d)\n", what, code);
    CHECK(code == DASKR_OUT_OF_MEMORY);
    CHECK(daskr_status_detail(s) == 0);
    CHECK(strstr(daskr_message(s), "out of memory") != NULL);
    CHECK(strcmp(daskr_status_string(code), "DASKR_OUT_OF_MEMORY") == 0);
}

/* After a failure of daskr_initialize(): nothing can be done with the handle but start
   over. */
static void check_not_initialized(daskr_solver *s, int neq)
{
    double y[3] = {1.0, 0.0, 0.0}, yd[3] = {-0.04, 0.04, 0.0}, t;
    daskr_statistics st;

    (void)neq;
    CHECK_STATUS(s, DASKR_ILLEGAL_INPUT, daskr_start(s, 0.0, y, yd),
                 DASKR_ILLEGAL_NOT_INITIALIZED, "not initialized");
    CHECK_STATUS(s, DASKR_ILLEGAL_INPUT, daskr_solve(s, 1.0, NULL, &t, y, yd, NULL),
                 DASKR_ILLEGAL_NOT_INITIALIZED, "not initialized");
    CHECK_STATUS(s, DASKR_ILLEGAL_INPUT, daskr_step(s, 1.0, NULL, &t, y, yd, NULL),
                 DASKR_ILLEGAL_NOT_INITIALIZED, "not initialized");
    CHECK_STATUS(s, DASKR_ILLEGAL_INPUT, daskr_get_statistics(s, &st, sizeof st),
                 DASKR_ILLEGAL_NOT_INITIALIZED, "not initialized");
}

/* Initializes, and releases the objects. `ls` may be NULL (dense), and `p` too. */
static int initialize(daskr_solver *s, int neq, daskr_linear_solver *ls,
                      daskr_preconditioner *p, const daskr_config *config)
{
    int code = daskr_initialize(s, robertson_res, neq, config, NULL, 0, ls, NULL);

    daskr_linear_solver_destroy(ls);
    daskr_preconditioner_destroy(p);
    return code;
}

/* Sizes beyond INT_MAX elements: reproducible, with small arrays allocated before. */
static void check_overflows(const run_t *ref)
{
    daskr_solver *s = daskr_create();
    daskr_config config;
    double rtol = 1.0e-6, atol = 1.0e-9;
    daskr_krylov_options krylov;
    daskr_ilu_options ilu;
    daskr_preconditioner *p;
    int code;

    CHECK(s != NULL);
    if (s == NULL) return;
    daskr_config_defaults(&config, sizeof config);
    config.ntol = 1;
    config.rtol = &rtol;
    config.atol = &atol;

    /* Dense matrix: neq*neq > INT_MAX */
    code = initialize(s, 46341, NULL, NULL, &config);
    check_oom(s, code, "dense");
    check_not_initialized(s, 46341);
    check_recovers(s, ref);

    /* Banded matrix: (2*ml + mu + 1)*neq > INT_MAX */
    code = initialize(s, 40000, daskr_banded_solver(39999, 39999, NULL), NULL, &config);
    check_oom(s, code, "banded");
    check_not_initialized(s, 40000);
    check_recovers(s, ref);

    /* Krylov subspace: neq*(maxl + 1) > INT_MAX */
    daskr_krylov_options_defaults(&krylov, sizeof krylov);
    krylov.max_dimension = 50000;
    code = initialize(s, 50000, daskr_krylov_solver(NULL, &krylov), NULL, &config);
    check_oom(s, code, "krylov");
    check_not_initialized(s, 50000);
    check_recovers(s, ref);

    /* Banded preconditioner */
    p = daskr_banded_preconditioner(39999, 39999);
    code = initialize(s, 40000, daskr_krylov_solver(p, NULL), p, &config);
    check_oom(s, code, "banded preconditioner");
    check_not_initialized(s, 40000);
    check_recovers(s, ref);

    /* ILU preconditioner */
    daskr_ilu_options_defaults(&ilu, sizeof ilu);
    ilu.ml = ilu.mu = 1;
    ilu.lenpfac = 715827883; /* 3 equations: 3*lenpfac > INT_MAX */
    ilu.lenplufac = 2;
    p = daskr_ilu_preconditioner(&ilu);
    code = initialize(s, 3, daskr_krylov_solver(p, NULL), p, &config);
    check_oom(s, code, "ilu preconditioner");
    check_not_initialized(s, 3);
    check_recovers(s, ref);

    /* An illegal option of the ILU preconditioner is still an illegal input */
    ilu.lenpfac = 1;
    p = daskr_ilu_preconditioner(&ilu);
    code = initialize(s, 3, daskr_krylov_solver(p, NULL), p, &config);
    CHECK_STATUS(s, DASKR_ILLEGAL_INPUT, code, DASKR_ILLEGAL_PRECONDITIONER, "lenpfac");

    /* The names and values of the code */
    CHECK(DASKR_OUT_OF_MEMORY == -20);
    CHECK(DASKR_ABI_VERSION == 3 && daskr_abi_version() == 3);

    daskr_destroy(s);
}

#ifdef HAVE_RLIMIT

static struct rlimit g_orig;

/* Bytes of address space of the process (VmSize). */
static long long vm_size(void)
{
    long long pages = 0;
    FILE *f = fopen("/proc/self/statm", "r");

    if (f == NULL) return -1;
    if (fscanf(f, "%lld", &pages) != 1) pages = -1;
    fclose(f);
    return pages < 0 ? -1 : pages * (long long)sysconf(_SC_PAGESIZE);
}

static void set_limit(long long bytes)
{
    struct rlimit rl = g_orig;

    if (g_orig.rlim_max != RLIM_INFINITY && (rlim_t)bytes > g_orig.rlim_max)
        rl.rlim_cur = g_orig.rlim_max;
    else
        rl.rlim_cur = (rlim_t)bytes;
    setrlimit(RLIMIT_AS, &rl);
}

static void restore_limit(void)
{
    setrlimit(RLIMIT_AS, &g_orig);
}

/* Heap in use, with the blocks that are mapped. */
static long long heap_in_use(void)
{
    struct mallinfo2 mi = mallinfo2();

    return (long long)mi.uordblks + (long long)mi.hblkhd;
}

#define BIG 400000 /* equations: about 75 MB of arrays, all of at least 1 MB */
#define STEP (4LL << 20)

static void big_config(daskr_config *config, double *rtol, double *atol)
{
    daskr_config_defaults(config, sizeof *config);
    config->ntol = 1;
    config->rtol = rtol;
    config->atol = atol;
}

/* daskr_initialize() with a limit of the address space that grows: the failure falls on
   each allocation in turn. */
static void check_limited_initialize(const run_t *ref)
{
    daskr_solver *s = daskr_create();
    daskr_linear_solver *ls = daskr_banded_solver(1, 1, NULL);
    daskr_config config;
    double rtol = 1.0e-6, atol = 1.0e-9;
    double *y = calloc(BIG, sizeof(double)), *yd = calloc(BIG, sizeof(double));
    int k, code, nfailed = 0, done = 0;
    long long base;

    CHECK(s != NULL && y != NULL && yd != NULL);
    if (s == NULL || y == NULL || yd == NULL) return;
    big_config(&config, &rtol, &atol);
    for (k = 1; k <= 60 && !done; k++) {
        base = vm_size();
        set_limit(base + k * STEP);
        code = daskr_initialize(s, robertson_res, BIG, &config, NULL, 0, ls, NULL);
        restore_limit();
        if (code == DASKR_SUCCESS) {
            done = 1;
        } else {
            nfailed++;
            check_oom(s, code, "limited initialize");
            check_not_initialized(s, BIG);
        }
    }
    CHECK(done);
    CHECK(nfailed >= 8); /* the failure fell on many allocations */
    printf("test_memory: %d failures of daskr_initialize\n", nfailed);
    if (done) {
        /* The handle works with this size too */
        CHECK(daskr_start(s, 0.0, y, yd) == DASKR_SUCCESS);
    }
    /* and with a normal size, on the same handle */
    check_recovers(s, ref);
    daskr_destroy(s);
    free(y);
    free(yd);
    daskr_linear_solver_destroy(ls);
}

/* daskr_start() with a limit below the memory of the handle: the state is allocated again,
   and the failure falls on each of its allocations in turn. */
static void check_limited_start(const run_t *ref)
{
    daskr_solver *s = daskr_create();
    daskr_linear_solver *ls = daskr_banded_solver(1, 1, NULL);
    daskr_config config;
    double rtol = 1.0e-6, atol = 1.0e-9, t;
    double *y = calloc(BIG, sizeof(double)), *yd = calloc(BIG, sizeof(double));
    int k, code, nfailed = 0;
    long long vm;

    CHECK(s != NULL && y != NULL && yd != NULL);
    if (s == NULL || y == NULL || yd == NULL) return;
    big_config(&config, &rtol, &atol);
    code = daskr_initialize(s, robertson_res, BIG, &config, NULL, 0, ls, NULL);
    CHECK(code == DASKR_SUCCESS);
    CHECK(daskr_start(s, 0.0, y, yd) == DASKR_SUCCESS);
    vm = vm_size();
    for (k = 1; k <= 20; k++) {
        set_limit(vm - k * STEP);
        code = daskr_start(s, 0.0, y, yd);
        restore_limit();
        check_oom(s, code, "limited start");
        if (code == DASKR_OUT_OF_MEMORY) nfailed++;
        /* not started: the next solve needs a new start; the handle is still initialized */
        CHECK_STATUS(s, DASKR_ILLEGAL_INPUT, daskr_solve(s, 1.0, NULL, &t, y, yd, NULL),
                     DASKR_ILLEGAL_NOT_STARTED, "no integration");
        CHECK_STATUS(s, DASKR_ILLEGAL_INPUT, daskr_step(s, 1.0, NULL, &t, y, yd, NULL),
                     DASKR_ILLEGAL_NOT_STARTED, "no integration");
        CHECK_STATUS(s, DASKR_ILLEGAL_INPUT, daskr_set_max_order(s, 3),
                     DASKR_ILLEGAL_NOT_STARTED, "no integration");
    }
    CHECK(nfailed == 20);
    printf("test_memory: %d failures of daskr_start\n", nfailed);
    /* A new start, with the memory back, works */
    CHECK(daskr_start(s, 0.0, y, yd) == DASKR_SUCCESS);
    CHECK(daskr_set_max_order(s, 3) == DASKR_SUCCESS);
    /* and so does a new initialization with a normal size */
    check_recovers(s, ref);
    daskr_destroy(s);
    free(y);
    free(yd);
    daskr_linear_solver_destroy(ls);
}

/* `y' = -y`, with a pattern of two diagonals. The factorization uses the main one. */
static int decay(int neq, double t, const double *y, const double *ydot, double cj,
                 double *delta, void *data)
{
    int i;

    (void)t;
    (void)cj;
    (void)data;
    for (i = 0; i < neq; i++) delta[i] = ydot[i] + y[i];
    return 0;
}

static int keep_matrix(const daskr_sparse_matrix *matrix, void *data, void **memory)
{
    (void)data;
    *memory = (void *)(size_t)matrix;
    return 0;
}

static int no_factors(const daskr_sparse_matrix *matrix, void *memory)
{
    (void)matrix;
    (void)memory;
    return 0;
}

static int solve_diagonal(const daskr_sparse_matrix *matrix, double *b, void *memory)
{
    int j;

    (void)memory;
    for (j = 0; j < matrix->neq; j++) b[j] /= matrix->values[matrix->colptr[j]];
    return 0;
}

/* A sparse solver: the constructor, daskr_initialize() and daskr_start() copy the pattern. The
   copies stopped the program if there was no memory for them. */
static void check_limited_sparse(void)
{
    daskr_user_sparse_functions f = {0};
    daskr_config config;
    double rtol = 1.0e-4, atol = 1.0e-4, t;
    int *colptr = malloc((BIG + 1) * sizeof(int)), *rowind = malloc(2 * BIG * sizeof(int));
    double *y = malloc(BIG * sizeof(double)), *yd = malloc(BIG * sizeof(double));
    int j, k, code, nnz = 0, nnull = 0, ninitialize = 0, nstart = 0, done = 0;

    CHECK(colptr != NULL && rowind != NULL && y != NULL && yd != NULL);
    if (colptr == NULL || rowind == NULL || y == NULL || yd == NULL) return;
    f.size = sizeof f;
    for (j = 0; j < BIG; j++) {
        colptr[j] = nnz;
        rowind[nnz++] = j;
        if (j + 1 < BIG) rowind[nnz++] = j + 1;
        y[j] = 1.0;
        yd[j] = -1.0;
    }
    colptr[BIG] = nnz;
    f.initialize = keep_matrix;
    f.factorize = no_factors;
    f.solve = solve_diagonal;
    big_config(&config, &rtol, &atol);
    for (k = 0; k <= 200 && !done; k++) {
        daskr_solver *s = daskr_create();
        daskr_linear_solver *ls;

        set_limit(vm_size() + k * (1LL << 20));
        ls = daskr_user_sparse_solver(BIG, colptr, rowind, NULL, &f, NULL);
        code = ls == NULL ? DASKR_OUT_OF_MEMORY
                          : daskr_initialize(s, decay, BIG, &config, NULL, 0, ls, NULL);
        if (ls == NULL) {
            nnull++;
        } else if (code != DASKR_SUCCESS) {
            ninitialize++;
            CHECK(code == DASKR_OUT_OF_MEMORY);
        } else {
            code = daskr_start(s, 0.0, y, yd);
            if (code == DASKR_SUCCESS) {
                restore_limit(); /* without optimization, flang needs temporary arrays */
                CHECK(daskr_step(s, 1.0, NULL, &t, y, yd, NULL) == DASKR_STEP_TAKEN);
                done = 1;
            } else {
                nstart++;
                CHECK(code == DASKR_OUT_OF_MEMORY);
            }
        }
        restore_limit();
        daskr_linear_solver_destroy(ls);
        daskr_destroy(s);
    }
    CHECK(done && nnull + ninitialize + nstart > 20);
    printf("test_memory: sparse: %d failures of the constructor, %d of daskr_initialize, %d of "
           "daskr_start\n",
           nnull, ninitialize, nstart);
    free(colptr);
    free(rowind);
    free(y);
    free(yd);
}

/* A handle destroyed after failures leaves nothing behind. */
static void check_no_leak(void)
{
    daskr_linear_solver *ls = daskr_banded_solver(1, 1, NULL);
    daskr_config config;
    double rtol = 1.0e-6, atol = 1.0e-9;
    double *y = calloc(BIG, sizeof(double)), *yd = calloc(BIG, sizeof(double));
    long long before = 0, after = 0;
    int cycle, code, nfailed = 0;

    CHECK(y != NULL && yd != NULL);
    if (y == NULL || yd == NULL) return;
    big_config(&config, &rtol, &atol);
    for (cycle = 0; cycle < 60; cycle++) {
        daskr_solver *s = daskr_create();
        long long vm;

        if (cycle == 10) before = heap_in_use();
        /* a failed initialize, in different allocations */
        set_limit(vm_size() + (4 + cycle % 12) * STEP);
        code = daskr_initialize(s, robertson_res, BIG, &config, NULL, 0, ls, NULL);
        restore_limit();
        if (code == DASKR_OUT_OF_MEMORY) nfailed++;
        /* a failed start */
        code = daskr_initialize(s, robertson_res, BIG, &config, NULL, 0, ls, NULL);
        if (code == DASKR_SUCCESS) {
            vm = vm_size();
            set_limit(vm - (1 + cycle % 12) * STEP);
            code = daskr_start(s, 0.0, y, yd);
            restore_limit();
            if (code == DASKR_OUT_OF_MEMORY) nfailed++;
        }
        daskr_destroy(s);
    }
    after = heap_in_use();
    CHECK(nfailed >= 100);
    printf("test_memory: %d failures in the leak test\n", nfailed);
    CHECK(after - before < 4096);
    free(y);
    free(yd);
    daskr_linear_solver_destroy(ls);
}

static int under_valgrind(void)
{
    const char *preload = getenv("LD_PRELOAD");

    return preload != NULL && strstr(preload, "vgpreload") != NULL;
}

static void check_limits(const run_t *ref)
{
    if (under_valgrind() || getrlimit(RLIMIT_AS, &g_orig) != 0 || vm_size() < 0) {
        printf("test_memory: the limits of the address space are skipped\n");
        return;
    }
    /* Every block of 1 MB or more is mapped, so that it goes back to the system when it is
       released: the address space is then the memory that the handle holds. */
    mallopt(M_MMAP_THRESHOLD, 1 << 20);
    check_limited_initialize(ref);
    check_limited_start(ref);
    check_limited_sparse();
    check_no_leak();
}
#endif /* HAVE_RLIMIT */

int main(void)
{
    daskr_solver *s = daskr_create();
    run_t ref;

    CHECK(s != NULL);
    if (s == NULL) return 1;
    ref = robertson(s);
    CHECK(ref.code == DASKR_TOUT_REACHED);
    daskr_destroy(s);

    check_overflows(&ref);
#ifdef HAVE_RLIMIT
    check_limits(&ref);
#endif

    if (nfail != 0) {
        printf("test_memory: %d FAILED\n", nfail);
        return 1;
    }
    printf("test_memory: all passed\n");
    return 0;
}
