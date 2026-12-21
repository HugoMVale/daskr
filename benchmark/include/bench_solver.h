/* Interface of the solver backends of the benchmark: daskr (C API of the modern library),
 * ddaskr (the original FORTRAN 77 DASKR, original/solver/ddaskr.f) and ida (SUNDIALS
 * IDA).
 *
 * A backend integrates one bench_problem from t0 to tend with the given options, and
 * fills a bench_result. It measures nothing itself: the runner times the call of `run`,
 * which includes the creation and the release of the solver (the same work for every
 * backend).
 *
 * Fairness rules for the backends:
 *  - Use the problem's callbacks; adapting the storage of a Jacobian is allowed (O(nnz)).
 *  - Same tolerances: scalar rtol, vector atol_i = atol * atol_scale[i] (or atol).
 *  - "defaults" mode (matched = 0): only the options listed here are set; everything else
 *    keeps the solver's default. "matched" mode (matched = 1): additionally align the
 *    options both solvers have, to the values of DASKR's defaults (max order 5, at most 4
 *    Newton iterations, Krylov: maxl = 5, eplin = 0.05, at most 5 GMRES restarts; no
 *    limit of the step size; the same initial step if h0 > 0), and document in the
 *    backend each option that cannot be aligned.
 *  - Algebraic components are excluded from the error test iff
 *    problem->exclude_algebraic.
 *  - Initial values are consistent unless `ic` asks for a calculation.
 *  - The integration goes to each output point with the solver's "normal" mode (no
 *    tstop),
 *    and interpolates there, as a user would. tstop = tend only if `tstop` is set.
 */
#ifndef BENCH_SOLVER_H
#define BENCH_SOLVER_H

#include "bench_problem.h"

#ifdef __cplusplus
extern "C" {
#endif

typedef enum { BENCH_DENSE = 0, BENCH_BAND = 1, BENCH_KRYLOV = 2 } bench_linsol;

typedef enum {
   BENCH_IC_NONE = 0,      /* initial values are consistent; no calculation */
   BENCH_IC_ALGEBRAIC = 1, /* compute algebraic y and differential ydot, given the
                              differential y (DASKR_IC_ALGEBRAIC, IDA_YA_YDP_INIT) */
   BENCH_IC_Y = 2          /* compute y, given ydot (daskr icopt = 2, IDA_Y_INIT) */
} bench_ic;

#define BENCH_MAX_ROOTS 64

typedef struct {
   double rtol, atol;
   bench_linsol linsol;
   int analytic_jac;   /* 1: problem->jac; 0: the solver's finite differences */
   int precond;        /* Krylov: 1 use problem->psetup/psolve, 0 no preconditioner */
   int matched;        /* 0: defaults mode, 1: matched mode (see above) */
   int max_steps;      /* 0: a large value (1e8): we never want this limit to trigger */
   double h0;          /* 0: solver default */
   bench_ic ic;        /* initial-condition calculation */
   double ic_perturb;  /* with ic != NONE: relative perturbation of the values the
                          calculation computes, before calling it (0: none) */
   int roots;          /* 1: use problem->roots, and record the roots found */
   int constraints;    /* 1: use problem->nonnegative as constraints y_i >= 0 */
   int tstop;          /* 1: tstop = tend */
   int record_outputs; /* 1: store y at every output point in result->y_out */
   int verbose;
} bench_options;

typedef struct {
   int status;          /* 0 success; else failure (solver's code in solver_code) */
   int solver_code;
   char message[256];
   double t_reached;
   /* Counters; -1 where a solver has no such counter. */
   long nst;            /* steps */
   long nre;            /* residual calls of the integrator (incl. finite-difference
                           Jacobian/Jv calls for daskr/ddaskr; for IDA nre + nreLS) */
   long nre_ls;         /* of these, residual calls for the FD Jacobian or Jv (if
                           known) */
   long nje;            /* Jacobian evaluations / preconditioner setups */
   long nsetups;        /* linear solver setups (IDA); -1 for daskr */
   long netf;           /* error test failures */
   long ncfn;           /* nonlinear convergence failures */
   long nni;            /* nonlinear iterations */
   long nli;            /* linear (Krylov) iterations */
   long ncfl;           /* linear convergence failures */
   long nps;            /* preconditioner solves */
   long nrte;           /* root-function evaluations */
   int last_order;
   double last_h;
   int nroots_found;
   double root_t[BENCH_MAX_ROOTS];
   int root_index[BENCH_MAX_ROOTS];   /* which root function */
   int root_dir[BENCH_MAX_ROOTS];     /* +1 increasing, -1 decreasing, 0 unknown */
   double *y_end;       /* neq, allocated by the caller */
   double *y0_ic;       /* neq, allocated by the caller: y after the IC calculation */
   double *yp0_ic;      /* neq: ydot after the IC calculation */
   double *y_out;       /* neq * nout, allocated by the caller if record_outputs */
} bench_result;

typedef struct {
   const char *name;
   /* Integrates problem p (instance ctx, size neq). Returns r->status. */
   int (*run)(const bench_problem *p, void *ctx, int neq, const bench_options *o,
              bench_result *r);
   /* 1 if the backend is thread-safe (several runs at once in different threads). */
   int thread_safe;
} bench_backend;

extern const bench_backend bench_backend_daskr;
extern const bench_backend bench_backend_ddaskr;
extern const bench_backend bench_backend_ida;

#ifdef __cplusplus
}
#endif

#endif /* BENCH_SOLVER_H */
