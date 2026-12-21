/* Common description of a benchmark problem G(t, y, ydot) = 0.
 *
 * Every solver backend (daskr, original DASKR, IDA) receives the same bench_problem and
 * calls the same callbacks: only the solver differs. A backend adapts these callbacks to
 * the signatures of its solver; the adaptation must not do work that depends on the
 * solver (beyond copying a Jacobian from the canonical storage below to the solver's
 * storage, which is O(nnz) for every backend).
 *
 * Conventions
 *  - All arrays are 0-based, column-major.
 *  - Return value of a callback: 0 success, > 0 recoverable error (the solver should
 *    retry
 *    with a smaller step), < 0 unrecoverable error.
 *  - `ctx` is the problem instance created by `create` (NULL if `create` is NULL).
 */
#ifndef BENCH_PROBLEM_H
#define BENCH_PROBLEM_H

#ifdef __cplusplus
extern "C" {
#endif

typedef struct bench_problem bench_problem;

/* r = G(t, y, ydot). */
typedef int (*bench_res_fn)(void *ctx, double t, const double *y, const double *ydot,
                            double *r);

/* Iteration matrix J = dG/dy + cj dG/dydot. `J` is zero on entry.
 *  Dense (ml < 0): element (i, j) is J[i + j*neq].
 *  Band (ml >= 0): canonical compact band storage, ld = ml + mu + 1; element (i, j), with
 *        -mu <= i - j <= ml, is J[(i - j + mu) + j*ld]. */
typedef int (*bench_jac_fn)(void *ctx, double t, const double *y, const double *ydot,
                            double cj, double *J);

/* Preconditioner of the Krylov methods: setup with the current iteration matrix
 * parameters, then solve P x = b in place (b on entry, x on return). `r` is G(t, y,
 * ydot). */
typedef int (*bench_psetup_fn)(void *ctx, double t, const double *y, const double *ydot,
                               const double *r, double cj);
typedef int (*bench_psolve_fn)(void *ctx, double t, const double *y, const double *ydot,
                               const double *r, double cj, double *b);

/* Root functions g (nroots elements). */
typedef void (*bench_roots_fn)(void *ctx, double t, const double *y, const double *ydot,
                               double *g);

struct bench_problem {
   const char *name;        /* short identifier, e.g. "robertson", "heat" */
   const char *description; /* one line */

   /* Size. For scalable problems, `create(n)` sets the size; `neq` is then filled
      from `get_neq(ctx)`. Fixed-size problems set `neq` and leave create/destroy/
      get_neq NULL. */
   int neq;
   void *(*create)(int n);
   void (*destroy)(void *ctx);
   int (*get_neq)(const void *ctx);
   int default_n;            /* default size parameter for create */

   int index;                /* differentiation index of this formulation (0..3) */
   double t0, tend;

   /* Consistent initial values at t0 (y0, ydot0: neq elements). */
   void (*initial)(void *ctx, double *y0, double *ydot0);

   /* Component types: algebraic[i] = 1 for an algebraic component, 0 for a
      differential one. May be NULL (all differential). Needed for initial-condition
      calculation and for excluding algebraic (index >= 2) variables from the error
      test. */
   void (*algebraic)(void *ctx, int *alg);
   int exclude_algebraic;    /* 1: exclude algebraic components from the error test */

   /* Tolerance weighting: atol_i = atol_scale[i] * atol, if atol_scale is not NULL. */
   void (*atol_scale)(void *ctx, double *scale);

   /* Callbacks. res is required, the others are optional (NULL). */
   bench_res_fn res;
   bench_jac_fn jac;
   int ml, mu;               /* ml < 0: dense Jacobian; else half-bandwidths */
   bench_psetup_fn psetup;
   bench_psolve_fn psolve;

   int nroots;
   bench_roots_fn roots;

   /* Non-negativity constraints: nonneg[i] = 1 if y_i must stay >= 0. May be NULL. */
   void (*nonnegative)(void *ctx, int *nonneg);

   /* Reference solution at tend (neq elements); returns 0 if available, else nonzero. */
   int (*reference)(void *ctx, double *yref);

   /* Output points: if nout > 0, the integration reports at tout[k] = output(ctx, k),
      k = 0..nout-1, the last one being tend. If nout == 0, only tend. */
   int nout;
   double (*output)(void *ctx, int k);

   /* Half-bandwidths of a scalable problem, which depend on its size: if not NULL, it
      overrides ml and mu above (use bench_bandwidth to read them). */
   void (*bandwidth)(const void *ctx, int *ml, int *mu);

   /* Reference solution at any t in [t0, tend] (neq elements), if known (e.g. a closed
      form): returns 0 if available. Used to measure the error at all output points. */
   int (*reference_at)(void *ctx, double t, double *y);
};

/* Half-bandwidths of problem p with instance ctx (ml < 0: dense). */
static inline void bench_bandwidth(const bench_problem *p, const void *ctx, int *ml,
                                   int *mu)
{
   *ml = p->ml;
   *mu = p->mu;
   if (p->bandwidth) p->bandwidth(ctx, ml, mu);
}

/* Registry of all problems (benchmark/problems/registry.c). */
int bench_problem_count(void);
const bench_problem *bench_problem_get(int i);
const bench_problem *bench_problem_find(const char *name);

#ifdef __cplusplus
}
#endif

#endif /* BENCH_PROBLEM_H */
