/**
 * @file daskr.h
 * @brief C API of daskr: a solver of differential-algebraic equations G(t, y, y') = 0,
 *        with variable-order BDF methods, direct or Krylov linear solvers, and root finding.
 *
 * Usage: create a handle with daskr_create(), fill a daskr_config (start from
 * daskr_config_defaults()) and a daskr_callbacks, then call, in this order,
 * daskr_initialize(), daskr_start(), optionally daskr_correct_initial(), and daskr_solve()
 * or daskr_step() as often as needed. Release the handle with daskr_destroy().
 *
 * Conventions:
 * - All functions that take a handle return a status code (enum daskr_status_code): success
 *   if it is not negative. The library never stops the program: when memory runs out, the
 *   function returns DASKR_OUT_OF_MEMORY (daskr_create(): NULL).
 * - Arrays: indices start at 0; matrices are stored by columns (column-major).
 * - Booleans are `int`: 0 is false, any other value is true.
 * - The solver copies every array that it receives (configuration, initial values), so that
 *   the caller can release them after the call.
 * - The arrays passed to a callback are valid only during that call.
 * - Thread safety: the library has no global state. Different handles can be used at the
 *   same time from different threads; one handle must not be used by two threads at the same
 *   time. A callback must not call a function of this header on its own handle (the call
 *   returns DASKR_ILLEGAL_INPUT with the reason DASKR_ILLEGAL_REENTRANT_CALL).
 * - The numbers are those of the Fortran API (daskr_solver), and of the original DASKR for
 *   the same options, bit by bit.
 */
#ifndef DASKR_H
#define DASKR_H

#ifdef __cplusplus
#define DASKR_EXTERN extern "C"
#else
#define DASKR_EXTERN extern
#endif

/**
 * @brief Version of the C ABI declared in this header.
 *
 * It changes whenever a function is added, or a function signature, a struct layout or an
 * enumeration value changes. Bindings that mirror the declarations (for example, Python's
 * `ctypes`) should compare it with daskr_abi_version() before calling anything else.
 */
#define DASKR_ABI_VERSION 1

/** @brief Length of the text of daskr_message(), without the terminating null character. */
#define DASKR_MESSAGE_LEN 160

/**
 * @brief Status codes. They are the values of `idid` of the original DASKR: success if the
 *        code is not negative.
 */
enum daskr_status_code {
    /** daskr_initialize(), daskr_start(), daskr_set_*(), daskr_get_*(): success. */
    DASKR_SUCCESS = 0,
    /** daskr_step(): a step was taken, and `tout` was not reached yet. */
    DASKR_STEP_TAKEN = 1,
    /** The integration reached `tstop`. */
    DASKR_TSTOP_REACHED = 2,
    /** The integration reached `tout`. */
    DASKR_TOUT_REACHED = 3,
    /** daskr_correct_initial(): the initial conditions were computed. */
    DASKR_INITIAL_CONDITIONS = 4,
    /** One or more roots were found; see the `roots` argument of daskr_solve(). */
    DASKR_ROOT_FOUND = 5,
    /** `max_steps` steps were taken in this call before `tout` was reached; the integration
     *  can be continued. */
    DASKR_TOO_MANY_STEPS = -1,
    /** The tolerances are too small for the machine precision; the solver increased them
     *  (see daskr_get_tolerances()), and the integration can be continued. */
    DASKR_TOO_MUCH_ACCURACY = -2,
    /** An error weight became zero (a zero `atol` and a zero solution component). */
    DASKR_ZERO_WEIGHT = -3,
    /** Repeated failures of the preconditioner setup. */
    DASKR_PRECONDITIONER_FAILED = -5,
    /** Repeated failures of the error test. */
    DASKR_ERROR_TEST_FAILED = -6,
    /** Repeated failures of the convergence of the Newton iteration. */
    DASKR_CONVERGENCE_FAILED = -7,
    /** The iteration matrix is singular. */
    DASKR_SINGULAR_MATRIX = -8,
    /** Failures of the convergence of the Newton iteration, after failures of the error
     *  test. */
    DASKR_CONVERGENCE_AND_ERROR_TEST_FAILED = -9,
    /** The Newton iteration failed, because a callback returned a positive value
     *  repeatedly. */
    DASKR_CALLBACK_RECOVERABLE = -10,
    /** A callback returned a negative value. */
    DASKR_CALLBACK_STOP = -11,
    /** The calculation of the initial conditions failed. */
    DASKR_INITIAL_CONDITIONS_FAILED = -12,
    /** The `psolve` callback, or the built-in preconditioner, failed (negative value). */
    DASKR_PSOLVE_FAILED = -13,
    /** The Krylov iteration did not converge. */
    DASKR_KRYLOV_FAILED = -14,
    /** Illegal input; daskr_status_detail() gives the reason (enum daskr_illegal_reason)
     *  and daskr_message() describes it. */
    DASKR_ILLEGAL_INPUT = -33,
    /** An allocation failed (or an array would have more than INT_MAX elements). It is
     *  returned by daskr_initialize(), after which the handle is not initialized, by
     *  daskr_start(), after which no integration is started, and by the functions that
     *  allocate a temporary array. The handle is still valid: a correct call sequence
     *  (daskr_initialize(), daskr_start(), ...) works again, and daskr_destroy() releases
     *  everything. It is not a value of `idid` of the original DASKR. */
    DASKR_OUT_OF_MEMORY = -20
};

/**
 * @brief Reasons of DASKR_ILLEGAL_INPUT, given by daskr_status_detail().
 *
 * The values 1 to 31 are the message numbers of the original DASKR (those that concern only
 * its calling sequence cannot occur), 40 to 49 those of the Fortran API, 50 and above those
 * of the C API.
 */
enum daskr_illegal_reason {
    /** No illegal input. */
    DASKR_ILLEGAL_NONE = 0,
    /** `neq <= 0`. */
    DASKR_ILLEGAL_NEQ = 2,
    /** `max_order` is not in 1..5. */
    DASKR_ILLEGAL_MAX_ORDER = 3,
    /** Some element of `rtol` is negative. */
    DASKR_ILLEGAL_RTOL = 6,
    /** Some element of `atol` is negative. */
    DASKR_ILLEGAL_ATOL = 7,
    /** All elements of `rtol` and `atol` are zero. */
    DASKR_ILLEGAL_TOL_ZERO = 8,
    /** `tstop` is behind `tout`. */
    DASKR_ILLEGAL_TSTOP_BEHIND_TOUT = 9,
    /** `hmax < 0`. */
    DASKR_ILLEGAL_HMAX = 10,
    /** `tout` is behind `t`, or `h0` has the wrong sign. */
    DASKR_ILLEGAL_TOUT_BEHIND_T = 11,
    /** Some error weight is not positive at the start of the problem. */
    DASKR_ILLEGAL_WEIGHT = 13,
    /** `tout` is too close to `t` to start the integration. */
    DASKR_ILLEGAL_TOUT_TOO_CLOSE = 14,
    /** `tstop` is behind `t`. */
    DASKR_ILLEGAL_TSTOP_BEHIND_T = 15,
    /** `ml` is negative or not smaller than `neq`. */
    DASKR_ILLEGAL_ML = 17,
    /** `mu` is negative or not smaller than `neq`. */
    DASKR_ILLEGAL_MU = 18,
    /** `tout = t` on the first call. */
    DASKR_ILLEGAL_TOUT_EQUAL_T = 19,
    /** `krylov_max_dimension` is not in 1..neq. */
    DASKR_ILLEGAL_KRYLOV_MAX_DIMENSION = 20,
    /** `krylov_orthogonalization` is not in 1..krylov_max_dimension. */
    DASKR_ILLEGAL_KRYLOV_ORTHOGONALIZATION = 21,
    /** `krylov_max_restarts` is negative. */
    DASKR_ILLEGAL_KRYLOV_MAX_RESTARTS = 22,
    /** `krylov_tolerance` is not in the open interval (0, 1). */
    DASKR_ILLEGAL_KRYLOV_TOLERANCE = 23,
    /** `algebraic` is NULL, but `initial_conditions` is DASKR_IC_ALGEBRAIC or
     *  `exclude_algebraic` is set. */
    DASKR_ILLEGAL_ALGEBRAIC = 24,
    /** A control of the initial conditions (`initial_*`) is illegal. */
    DASKR_ILLEGAL_IC_CONTROLS = 25,
    /** An element of `constraints` is not in -2..2. */
    DASKR_ILLEGAL_CONSTRAINTS = 26,
    /** The initial `y` violates the constraints. */
    DASKR_ILLEGAL_Y_CONSTRAINTS = 27,
    /** `nroots < 0`. */
    DASKR_ILLEGAL_NROOTS = 30,
    /** The root functions have zeros at two very close values of `t`. */
    DASKR_ILLEGAL_ROOTS_TOO_CLOSE = 31,
    /** The handle was not initialized, or its initialization failed. */
    DASKR_ILLEGAL_NOT_INITIALIZED = 40,
    /** No integration was started (daskr_start()). */
    DASKR_ILLEGAL_NOT_STARTED = 41,
    /** A required callback is NULL, or a callback is given that the configuration does not
     *  allow. */
    DASKR_ILLEGAL_CALLBACK = 42,
    /** An array has a wrong size (`ntol` is not 1 or `neq`). */
    DASKR_ILLEGAL_SIZE = 43,
    /** A member of the configuration has an illegal value. */
    DASKR_ILLEGAL_OPTION = 44,
    /** The initial conditions can only be corrected before the first step. */
    DASKR_ILLEGAL_IC_AFTER_STEP = 45,
    /** The handle is NULL. */
    DASKR_ILLEGAL_NULL_HANDLE = 50,
    /** A required pointer argument, or a required pointer of the configuration, is NULL. */
    DASKR_ILLEGAL_NULL_POINTER = 51,
    /** A callback called a function of this header on its own handle. */
    DASKR_ILLEGAL_REENTRANT_CALL = 52,
    /** An option of the built-in preconditioner (`precond_*`, `ilu_*`) is illegal; the
     *  message names it. */
    DASKR_ILLEGAL_PRECONDITIONER = 53
};

/** @brief Methods for the linear systems of the Newton iteration. */
enum daskr_linear_solver {
    /** Direct method with a dense iteration matrix. */
    DASKR_DENSE = 0,
    /** Direct method with a banded iteration matrix (`ml`, `mu`). */
    DASKR_BANDED = 1,
    /** Krylov method (preconditioned GMRES). */
    DASKR_KRYLOV = 2
};

/** @brief Calculation of consistent initial values. */
enum daskr_initial_conditions {
    /** The initial values are consistent. */
    DASKR_IC_NONE = 0,
    /** Compute the algebraic components of `y` and the differential ones of `ydot`; needs
     *  `algebraic`. */
    DASKR_IC_ALGEBRAIC = 1,
    /** Compute `y` from `ydot`. The Newton iteration solves G(t, y, ydot) = 0 for `y`: it
     *  needs a nonsingular dG/dy, which semi-explicit systems with algebraic constraints
     *  often do not have (then it fails). For these, use DASKR_IC_ALGEBRAIC. */
    DASKR_IC_Y = 2
};

/** @brief Preconditioners of the Krylov method. */
enum daskr_preconditioner {
    /** The callbacks `psetup` and `psolve`; none if `psolve` is NULL. */
    DASKR_PRECOND_USER = 0,
    /** Built-in banded approximation of the iteration matrix, by finite differences, with
     *  half-bandwidths `precond_ml` and `precond_mu`. */
    DASKR_PRECOND_BANDED = 1,
    /** Built-in incomplete LU factorization (SPARSKIT) of a sparse approximation of the
     *  iteration matrix, by finite differences (`precond_ml`, `precond_mu`, `ilu_*`). */
    DASKR_PRECOND_ILU = 2
};

/** @brief Methods of the incomplete factorization of DASKR_PRECOND_ILU. */
enum daskr_ilu_method {
    /** ILUT: dual threshold (`ilu_tolilut`, `ilu_lfil`). */
    DASKR_ILU_ILUT = 1,
    /** ILUTP: ILUT with column pivoting (`ilu_permtol`). */
    DASKR_ILU_ILUTP = 2
};

/** @brief Solver handle (opaque). */
typedef struct daskr_solver daskr_solver;

/*
 * Callbacks. The arrays have `neq` elements unless stated otherwise. `data` is the pointer
 * given to daskr_initialize(). The callbacks that return an int return 0 on success, a
 * positive value if the input is illegal or the evaluation failed and a smaller step may
 * help (for example, `y` out of the domain), and a negative value to stop the integration
 * (status DASKR_CALLBACK_STOP; for `psolve`, DASKR_PSOLVE_FAILED).
 */

/**
 * @brief Residual: `delta = G(t, y, ydot)`. Required.
 *
 * `cj` is the scalar of the iteration matrix (see daskr_jac_fn); most residuals ignore it.
 */
typedef int (*daskr_res_fn)(int neq, double t, const double *y, const double *ydot,
                            double cj, double *delta, void *data);

/**
 * @brief Iteration matrix `dG/dy + cj*dG/dydot` of the direct methods. Optional: if it is
 *        NULL, the solver approximates the matrix by finite differences.
 *
 * `pd` is zero on entry. DASKR_DENSE: `ldpd = neq`, and the element (i, j) is
 * `pd[i + j*ldpd]`. DASKR_BANDED, with half-bandwidths `ml` and `mu`: `ldpd = 2*ml + mu + 1`,
 * and the element (i, j) of the band (`-mu <= i - j <= ml`) is
 * `pd[(i - j + ml + mu) + j*ldpd]`: the band storage of LINPACK, whose first `ml` rows are
 * work space.
 */
typedef int (*daskr_jac_fn)(int neq, double t, const double *y, const double *ydot,
                            double cj, int ldpd, double *pd, void *data);

/**
 * @brief Setup of the preconditioner of the Krylov method (DASKR_PRECOND_USER): evaluate and
 *        factorize an approximation of the iteration matrix. Optional.
 *
 * `savr` is the residual at (t, y, ydot), `rwt` the reciprocal error weights, `h` the step
 * size, `cj` the scalar of the iteration matrix.
 */
typedef int (*daskr_psetup_fn)(int neq, double t, const double *y, const double *ydot,
                               const double *savr, const double *rwt, double h, double cj,
                               void *data);

/**
 * @brief Solution of the preconditioner system `P x = b` of the Krylov method
 *        (DASKR_PRECOND_USER). Optional: without it, the Krylov method is not
 *        preconditioned.
 *
 * `b` is the right-hand side on entry and the solution on return. `epslin` is a tolerance,
 * if the system is solved by an iteration. A positive return value means that a new setup
 * could help.
 */
typedef int (*daskr_psolve_fn)(int neq, double t, const double *y, const double *ydot,
                               const double *savr, const double *rwt, double cj,
                               double epslin, double *b, void *data);

/**
 * @brief Root functions: `rval` (`nroots` elements) = R(t, y, ydot), whose zeros the solver
 *        locates. Required if `nroots > 0`.
 *
 * It cannot stop the integration: to stop, set a flag in `data` and return a negative value
 * from the next call of `res`.
 */
typedef void (*daskr_roots_fn)(int neq, double t, const double *y, const double *ydot,
                               int nroots, double *rval, void *data);

/** @brief The callbacks of the problem. Set the unused ones to NULL. */
typedef struct {
    daskr_res_fn res;       /**< Residual; required. */
    daskr_jac_fn jac;       /**< Iteration matrix of the direct methods, or NULL. */
    daskr_psetup_fn psetup; /**< Preconditioner setup (DASKR_PRECOND_USER), or NULL. */
    daskr_psolve_fn psolve; /**< Preconditioner solve (DASKR_PRECOND_USER), or NULL. */
    daskr_roots_fn roots;   /**< Root functions; required if `nroots > 0`. */
} daskr_callbacks;

/**
 * @brief Options of the solver. daskr_config_defaults() sets all of them; only the
 *        tolerances are required. daskr_initialize() copies the configuration and the arrays
 *        that it points to.
 *
 * The numerical controls have 0 as default value ("let the solver choose").
 */
typedef struct {
    /** Number of elements of `rtol` and `atol`: 1 (scalar tolerances) or `neq`. */
    int ntol;
    /** Relative tolerances, `ntol` elements, not negative; required. */
    const double *rtol;
    /** Absolute tolerances, `ntol` elements, not negative; required. */
    const double *atol;

    /** enum daskr_linear_solver; default DASKR_DENSE. */
    int linear_solver;
    /** Lower half-bandwidth of the iteration matrix, `0 <= ml < neq`, for DASKR_BANDED. */
    int ml;
    /** Upper half-bandwidth of the iteration matrix, `0 <= mu < neq`, for DASKR_BANDED. */
    int mu;

    /** Maximum absolute step size; 0 (default): none. */
    double hmax;
    /** Initial step size, with the sign of the direction of integration; 0 (default):
     *  automatic. */
    double h0;
    /** Maximum order of the method, 1..5; default 5. */
    int max_order;
    /** Maximum number of steps in one call of daskr_solve() or daskr_step(); default 500. */
    int max_steps;

    /** Boolean: all components of the solution must be non-negative, during the
     *  integration; default 0. After each converged corrector iteration, negative
     *  components are set to zero if the change is small in the error norm; otherwise the
     *  step is retried with a smaller step size. It applies to all components. */
    int nonnegative;
    /** NULL (default), or `neq` sign constraints: 0 none, 1 `y >= 0`, 2 `y > 0`, -1
     *  `y <= 0`, -2 `y < 0`. They act only on the calculation of the initial values and
     *  on the check of the initial `y`, not during the integration (see
     *  `nonnegative`). */
    const int *constraints;

    /** enum daskr_initial_conditions; default DASKR_IC_NONE. */
    int initial_conditions;
    /** NULL (default), or `neq` booleans: 1 for an algebraic component, 0 for a differential
     *  one. Required if `initial_conditions` is DASKR_IC_ALGEBRAIC or `exclude_algebraic`
     *  is set. */
    const int *algebraic;
    /** Boolean: exclude the algebraic components from the error test; default 0. Needed
     *  for systems of index 2 or 3, whose index-2 and index-3 variables (in mechanics:
     *  velocities, accelerations, multipliers) are flagged in `algebraic`. They stay in
     *  the convergence test of the Newton iteration: if they are large or badly scaled,
     *  give them their own absolute tolerances (vector `atol`), or the iteration may fail
     *  to converge, already at the first step. */
    int exclude_algebraic;

    /** Initial conditions: maximum Newton iterations per Jacobian; 0: 5, or 15 for the
     *  Krylov method. */
    int initial_max_iterations;
    /** Initial conditions: maximum Jacobian evaluations; 0: 6, or 2 for the Krylov
     *  method. */
    int initial_max_jacobians;
    /** Initial conditions: maximum values of the artificial step size; 0: 5. */
    int initial_max_h;
    /** Initial conditions, boolean: use the line search; default 1. */
    int initial_line_search;
    /** Initial conditions: factor of the convergence test; 0: 0.01. */
    double initial_newton_factor;
    /** Initial conditions: tolerance of the step; 0: the unit roundoff to the power
     *  2/3. */
    double initial_step_tolerance;

    /** Krylov: maximum dimension of the subspace; 0: `min(5, neq)`. */
    int krylov_max_dimension;
    /** Krylov: number of vectors of the orthogonalization; 0: `krylov_max_dimension`. */
    int krylov_orthogonalization;
    /** Krylov: maximum number of restarts, not negative; default 5. */
    int krylov_max_restarts;
    /** Krylov: constant of the convergence test, in (0, 1); default 0.05. With a weak
     *  preconditioner (many iterations per Newton step, or many error test failures), a
     *  smaller value (0.01 to 0.02) or a larger `krylov_max_dimension` (10 to 20) can
     *  save many steps. */
    double krylov_tolerance;

    /** Krylov: enum daskr_preconditioner; default DASKR_PRECOND_USER. A built-in
     *  preconditioner needs DASKR_KRYLOV, and `psetup` and `psolve` NULL. */
    int preconditioner;
    /** Built-in preconditioners: lower half-bandwidth of the approximation: `0 <= ml < neq`
     *  for the banded one; `ml >= 1` for ILU (a value `>= neq` means the full width). */
    int precond_ml;
    /** Built-in preconditioners: upper half-bandwidth of the approximation, as
     *  `precond_ml`. */
    int precond_mu;

    /** ILU: enum daskr_ilu_method; default DASKR_ILU_ILUT. */
    int ilu_method;
    /** ILU: average number of nonzeros per row of the approximation, `>= 2`; required (the
     *  default 0 is illegal). */
    int ilu_lenpfac;
    /** ILU: average fill-in per row of the factors, `>= 2`; required (the default 0 is
     *  illegal). */
    int ilu_lenplufac;
    /** ILU: fill-in parameter, `>= 0`: the largest `ilu_lfil` elements per row of the
     *  factors are kept, besides the original nonzeros. */
    int ilu_lfil;
    /** ILU, boolean: reverse Cuthill-McKee reordering before the factorization. */
    int ilu_reorder;
    /** ILU, boolean: scale the rows of the system by their norms. */
    int ilu_row_norm;
    /** ILU: norm of `ilu_row_norm`: 0 max-norm, 1 1-norm, 2 2-norm. */
    int ilu_norm_type;
    /** ILU, boolean: scale the columns by the inverses of the error weights. */
    int ilu_scale_columns;
    /** ILU: drop tolerance, `>= 0`; good values are 0.001 to 0.01. */
    double ilu_tolilut;
    /** ILU: tolerance ratio of the pivoting of DASKR_ILU_ILUTP, `>= 0`; good values are 0.01
     *  to 0.1. Used and checked only with DASKR_ILU_ILUTP. */
    double ilu_permtol;
} daskr_config;

/** @brief Counters, step sizes and orders of the integration since daskr_start(). */
typedef struct {
    int nst;          /**< Steps taken. */
    int nre;          /**< Calls of `res` by the solver. */
    int nje;          /**< Evaluations of the iteration matrix, or preconditioner setups. */
    int netf;         /**< Error test failures. */
    int ncfn;         /**< Convergence failures of the Newton iteration. */
    int ncfl;         /**< Convergence failures of the Krylov iteration. */
    int nni;          /**< Newton iterations. */
    int nli;          /**< Krylov iterations. */
    int nps;          /**< Preconditioner solves. */
    int nrte;         /**< Evaluations of the root functions. */
    int nre_precond;  /**< Calls of `res` by the built-in preconditioner; else 0. */
    double h_last;    /**< Step size of the last successful step. */
    double h_next;    /**< Step size of the next step. */
    double tn;        /**< Point reached internally (beyond `t` after an interpolation). */
    int order_last;   /**< Order of the last successful step. */
    int order_next;   /**< Order of the next step. */
} daskr_statistics;

/** @brief Version of the ABI of the library; compare it with DASKR_ABI_VERSION. */
DASKR_EXTERN int daskr_abi_version(void);

/** @brief Creates a handle; NULL if memory runs out. */
DASKR_EXTERN daskr_solver *daskr_create(void);

/** @brief Releases a handle and all its memory. NULL is ignored, and so is a handle whose
 *         daskr_solve(), daskr_step() or daskr_correct_initial() is running (a callback
 *         cannot destroy its own handle). */
DASKR_EXTERN void daskr_destroy(daskr_solver *s);

/** @brief Fills a configuration with the default values; pointers are NULL, `ntol` is 0. */
DASKR_EXTERN void daskr_config_defaults(daskr_config *config);

/**
 * @brief Checks the configuration, allocates, and prepares the solver. Calling it again
 *        re-initializes the handle.
 *
 * @param s       Handle.
 * @param neq     Problem size, `> 0`.
 * @param nroots  Number of root functions, `>= 0`.
 * @param cb      Callbacks (copied).
 * @param data    User data, passed to all the callbacks; may be NULL.
 * @param config  Options (copied, with their arrays).
 * @return DASKR_SUCCESS, DASKR_ILLEGAL_INPUT or DASKR_OUT_OF_MEMORY. After a failure the
 *         handle is not initialized. The built-in preconditioners count their calls of `res` from
 *         initialization (daskr_start() resets the counter).
 */
DASKR_EXTERN int daskr_initialize(daskr_solver *s, int neq, int nroots,
                                  const daskr_callbacks *cb, void *data,
                                  const daskr_config *config);

/**
 * @brief Begins an integration at `t0` with the values `y0` and `ydot0` (`neq` elements,
 *        copied). It resets the counters, the tolerances, and the options that
 *        daskr_set_max_step() and daskr_set_max_order() changed.
 * @return DASKR_SUCCESS, DASKR_ILLEGAL_INPUT or DASKR_OUT_OF_MEMORY; after the latter, no
 *         integration is started: daskr_solve() and daskr_step() are illegal until a
 *         daskr_start() succeeds.
 */
DASKR_EXTERN int daskr_start(daskr_solver *s, double t0, const double *y0,
                             const double *ydot0);

/**
 * @brief Computes consistent initial values (needs `initial_conditions` not DASKR_IC_NONE,
 *        and no step taken). The next daskr_solve() or daskr_step() does not compute them
 *        again; calling this function again does.
 *
 * @param tout   Point towards which the integration will go: it gives the direction.
 * @param tstop  NULL, or a point that the integration must not pass (it bounds the first
 *               step size, which the calculation uses).
 * @param y      NULL, or `neq` elements: the computed `y`.
 * @param ydot   NULL, or `neq` elements: the computed `ydot`.
 * @return DASKR_INITIAL_CONDITIONS on success, or a negative code (DASKR_OUT_OF_MEMORY if
 *         a temporary array cannot be allocated: nothing was done).
 */
DASKR_EXTERN int daskr_correct_initial(daskr_solver *s, double tout, const double *tstop,
                                       double *y, double *ydot);

/**
 * @brief Integrates towards `tout`, and returns at `tout`, at `tstop`, or when a root is
 *        found.
 *
 * @param tout   Point where the solution is wanted.
 * @param tstop  NULL, or a point that the integration must not pass.
 * @param t      Point reached; required.
 * @param y      Solution at `t`, `neq` elements; required.
 * @param ydot   Derivative at `t`, `neq` elements; required.
 * @param roots  NULL, or `nroots` elements: after DASKR_ROOT_FOUND, `roots[i]` is 1 if
 *               root function `i` has a zero and increases, -1 if it decreases, 0 if it has
 *               no zero; else all 0.
 * @return DASKR_TOUT_REACHED, DASKR_TSTOP_REACHED, DASKR_ROOT_FOUND, or a negative code.
 *         On DASKR_ILLEGAL_INPUT, `t`, `y`, `ydot` and `roots` are unchanged.
 */
DASKR_EXTERN int daskr_solve(daskr_solver *s, double tout, const double *tstop, double *t,
                             double *y, double *ydot, int *roots);

/**
 * @brief As daskr_solve(), but returns after each step with DASKR_STEP_TAKEN, unless `tout`,
 *        `tstop` or a root is reached.
 */
DASKR_EXTERN int daskr_step(daskr_solver *s, double tout, const double *tstop, double *t,
                            double *y, double *ydot, int *roots);

/** @brief Changes the maximum step size between calls; 0: no limit, negative is illegal. */
DASKR_EXTERN int daskr_set_max_step(daskr_solver *s, double hmax);

/**
 * @brief Changes the maximum order between calls, 1..5. It cannot exceed the value given to
 *        daskr_initialize() (3 is always possible for the direct methods), nor be lower than
 *        the order of the next step.
 */
DASKR_EXTERN int daskr_set_max_order(daskr_solver *s, int max_order);

/** @brief Counters, step sizes and orders of the integration. */
DASKR_EXTERN int daskr_get_statistics(const daskr_solver *s, daskr_statistics *stats);
/* The getters store the status only if they fail: after a success, daskr_message() and
   daskr_status_detail() still describe the last call that changed the handle. */

/**
 * @brief Current tolerances (`ntol` elements each): those of the configuration, increased if
 *        the solver returned DASKR_TOO_MUCH_ACCURACY.
 */
DASKR_EXTERN int daskr_get_tolerances(const daskr_solver *s, double *rtol, double *atol);

/**
 * @brief Reason (enum daskr_illegal_reason) of the last DASKR_ILLEGAL_INPUT of the handle,
 *        or 0 if the last status was not an illegal input. DASKR_ILLEGAL_NULL_HANDLE if `s`
 *        is NULL.
 */
DASKR_EXTERN int daskr_status_detail(const daskr_solver *s);
/* While a call of the solver is running, a refused call on the same handle (a callback)
   stores DASKR_ILLEGAL_REENTRANT_CALL; the running call replaces it when it returns. */

/**
 * @brief Text of the last status of the handle, null-terminated, at most DASKR_MESSAGE_LEN
 *        characters; valid until the next call with the handle. If `s` is NULL, a static
 *        text about the null handle.
 */
DASKR_EXTERN const char *daskr_message(const daskr_solver *s);

/** @brief Name of a status code ("DASKR_TOUT_REACHED", ...), static; "unknown" for a value
 *         that is not a code. */
DASKR_EXTERN const char *daskr_status_string(int code);

#endif /* DASKR_H */
