/**
 * @file daskr.h
 * @brief C API of daskr: a solver of differential-algebraic equations G(t, y, y') = 0,
 *        with variable-order BDF methods, direct or Krylov linear solvers, and root finding.
 *
 * Usage: create a handle with daskr_create(), fill a daskr_config (start from
 * daskr_config_defaults()), create a linear solver (daskr_banded_solver(),
 * daskr_krylov_solver(), ...) unless the default is wanted, then call, in this order,
 * daskr_initialize(), daskr_start(), optionally daskr_correct_initial(), and daskr_solve()
 * or daskr_step() as often as needed. Release the handle with daskr_destroy().
 *
 * Conventions:
 * - All functions that take a handle return a status code (enum daskr_status_code): success
 *   if it is not negative. When memory runs out, the function returns DASKR_OUT_OF_MEMORY
 *   (daskr_create() and the constructors: NULL). All arrays whose size depends on the
 *   problem are checked. The compiler itself allocates some blocks of a few bytes (flang
 *   without optimization also temporary arrays in each step); if even these fail, the
 *   program can stop.
 * - Arrays: indices start at 0; matrices are stored by columns (column-major).
 * - Booleans are `int`: 0 is false, any other value is true.
 * - The solver copies everything that it receives (configuration, linear solver, initial
 *   values), so that the caller can release it after the call.
 * - The arrays passed to a callback are valid only during that call.
 * - Thread safety: the library has no global state. Different handles can be used at the
 *   same time from different threads; one handle must not be used by two threads at the same
 *   time. A callback must not call a function of this header on its own handle (the call
 *   returns DASKR_ILLEGAL_INPUT with the reason DASKR_ILLEGAL_REENTRANT_CALL).
 * - The numbers are those of the Fortran API (daskr_solver). With the direct methods they are
 *   those of the original DASKR, too; with the Krylov method, up to rounding errors.
 */
#ifndef DASKR_H
#define DASKR_H

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
#define DASKR_EXTERN extern "C"
#else
#define DASKR_EXTERN extern
#endif

/** @brief Version of this header, that of the package. daskr_version() is that of the library. */
#define DASKR_VERSION "0.4.0"

/**
 * @brief Version of the C ABI declared in this header.
 *
 * It changes when a program or a binding made for the old version would not work any more: for
 * example, if a signature or a member of a structure changes. New functions, new codes, and new
 * members at the end of daskr_config, daskr_krylov_options, daskr_ilu_options and
 * daskr_statistics, whose size the library receives, do not change it. The shared
 * library has this number in its name. Bindings that mirror the declarations (for example,
 * Python's `ctypes`) should compare it with daskr_abi_version() before calling anything else.
 */
#define DASKR_ABI_VERSION 3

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
    /** An error weight became zero (a zero `atol` and a zero solution component), also after
     *  the calculation of the initial values. */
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
    /** A callback, or `setup` of a linear solver or preconditioner, returned a negative
     *  value. In the calculation of the initial values, the status is
     *  DASKR_INITIAL_CONDITIONS_FAILED. */
    DASKR_CALLBACK_STOP = -11,
    /** The calculation of the initial conditions failed. */
    DASKR_INITIAL_CONDITIONS_FAILED = -12,
    /** `solve` of the preconditioner, or of an iterative user-written linear solver, returned
     *  a negative value. */
    DASKR_PSOLVE_FAILED = -13,
    /** The Krylov iteration did not converge, or `solve` of a user-written linear solver
     *  returned a positive value repeatedly. */
    DASKR_KRYLOV_FAILED = -14,
    /** The ILU preconditioner needs more space: increase `lenpfac` or `lenplufac`. */
    DASKR_PRECONDITIONER_SPACE = -16,
    /** A root function is a NaN, or returned a positive value. */
    DASKR_ROOTS_FAILED = -17,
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
 * its calling sequence cannot occur), 40 and above those of this library.
 */
enum daskr_illegal_reason {
    /** No illegal input. */
    DASKR_ILLEGAL_NONE = 0,
    /** `neq <= 0`. */
    DASKR_ILLEGAL_NEQ = 2,
    /** `max_order` is not in 1..5. */
    DASKR_ILLEGAL_MAX_ORDER = 3,
    /** Some element of `rtol` is negative, infinite or a NaN. */
    DASKR_ILLEGAL_RTOL = 6,
    /** Some element of `atol` is negative, infinite or a NaN. */
    DASKR_ILLEGAL_ATOL = 7,
    /** All elements of `rtol` and `atol` are zero. */
    DASKR_ILLEGAL_TOL_ZERO = 8,
    /** `tstop` is behind `tout`. */
    DASKR_ILLEGAL_TSTOP_BEHIND_TOUT = 9,
    /** `hmax` is negative or a NaN. */
    DASKR_ILLEGAL_HMAX = 10,
    /** `tout` is behind `t`, or `h0` has the wrong sign. */
    DASKR_ILLEGAL_TOUT_BEHIND_T = 11,
    /** `h0` is infinite or a NaN. */
    DASKR_ILLEGAL_H0 = 12,
    /** Some error weight is not positive at the start of the problem. */
    DASKR_ILLEGAL_WEIGHT = 13,
    /** `tout` is too close to `t` to start the integration. */
    DASKR_ILLEGAL_TOUT_TOO_CLOSE = 14,
    /** `tstop` is behind the point that the solver has reached internally (`tn` of the
     *  statistics), which can be after `t`. */
    DASKR_ILLEGAL_TSTOP_BEHIND_T = 15,
    /** `ml` is negative or not smaller than `neq`. */
    DASKR_ILLEGAL_ML = 17,
    /** `mu` is negative or not smaller than `neq`. */
    DASKR_ILLEGAL_MU = 18,
    /** `tout = t` (allowed only after a root exactly at `tout`). */
    DASKR_ILLEGAL_TOUT_EQUAL_T = 19,
    /** `max_dimension` of the Krylov method is not in 1..neq. */
    DASKR_ILLEGAL_KRYLOV_MAX_DIMENSION = 20,
    /** `orthogonalization` of the Krylov method is not in 1..max_dimension. */
    DASKR_ILLEGAL_KRYLOV_ORTHOGONALIZATION = 21,
    /** `max_restarts` of the Krylov method is negative. */
    DASKR_ILLEGAL_KRYLOV_MAX_RESTARTS = 22,
    /** `tolerance` of the Krylov method, or of an iterative daskr_user_solver(), is not in the
     *  open interval (0, 1). */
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
    /** A root function is zero at the start of the integration, and also just after it. */
    DASKR_ILLEGAL_ROOTS_TOO_CLOSE = 31,
    /** The handle was not initialized, or its initialization failed. */
    DASKR_ILLEGAL_NOT_INITIALIZED = 40,
    /** No integration was started (daskr_start()). */
    DASKR_ILLEGAL_NOT_STARTED = 41,
    /** A required callback is NULL (`res`, `roots` if `nroots > 0`, or of a
     *  table of functions: daskr_user_solver_functions, daskr_user_matrix_functions, ...), or a
     *  table has `destroy` without `initialize`. */
    DASKR_ILLEGAL_CALLBACK = 42,
    /** An array has a wrong size (`ntol` is not 1 or `neq`), or `size` of the configuration, or
     *  of the options or the table of functions of the linear solver or preconditioner, is
     *  wrong: the function that sets the default values was not called, `size` of the table is
     *  not its `sizeof`, or the program uses a member that this version of the library does
     *  not have. */
    DASKR_ILLEGAL_SIZE = 43,
    /** A member of the configuration has an illegal value. */
    DASKR_ILLEGAL_OPTION = 44,
    /** The initial conditions can only be corrected before the first step. */
    DASKR_ILLEGAL_IC_AFTER_STEP = 45,
    /** The pattern of daskr_user_sparse_solver() is illegal, or `initialize` of the linear solver
     *  returned a negative value. */
    DASKR_ILLEGAL_LINEAR_SOLVER = 46,
    /** An option of the preconditioner is illegal (the message names it), or the preconditioner
     *  does not fit the problem. */
    DASKR_ILLEGAL_PRECONDITIONER = 47,
    /** The last call failed, and the integration cannot go on: call daskr_start(). */
    DASKR_ILLEGAL_AFTER_FAILURE = 48,
    /** `t0`, `y0`, `ydot0`, `tout` or `tstop` is a NaN (or infinite, except `tstop`). */
    DASKR_ILLEGAL_NOT_FINITE = 49,
    /** The handle is NULL. */
    DASKR_ILLEGAL_NULL_HANDLE = 50,
    /** A required pointer argument, or a required pointer of the configuration, is NULL. */
    DASKR_ILLEGAL_NULL_POINTER = 51,
    /** A callback called a function of this header on its own handle. */
    DASKR_ILLEGAL_REENTRANT_CALL = 52,
    /** daskr_set_max_order(): the order is below that of the next step, or above the value given
     *  to daskr_initialize(). */
    DASKR_ILLEGAL_ORDER_CHANGE = 54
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

/** @brief Methods of the incomplete factorization of daskr_ilu_preconditioner(). */
enum daskr_ilu_method {
    /** ILUT: dual threshold (`tolilut`, `lfil`). */
    DASKR_ILU_ILUT = 1,
    /** ILUTP: ILUT with column pivoting (`permtol`). */
    DASKR_ILU_ILUTP = 2
};

/** @brief Solver handle (opaque). */
typedef struct daskr_solver daskr_solver;

/** @brief Method for the linear systems of the Newton iteration (opaque). */
typedef struct daskr_linear_solver daskr_linear_solver;

/** @brief Preconditioner of the Krylov method (opaque). */
typedef struct daskr_preconditioner daskr_preconditioner;

/*
 * Callbacks. The arrays have `neq` elements unless stated otherwise. `data` is the pointer
 * given to daskr_initialize(). The callbacks that return an int return 0 on success, a
 * positive value if the input is illegal or the evaluation failed and a smaller step may
 * help (for example, `y` out of the domain), and a negative value to stop the integration
 * (status DASKR_CALLBACK_STOP).
 */

/**
 * @brief Residual: `delta = G(t, y, ydot)`. Required.
 *
 * `cj` is the scalar of the iteration matrix (see daskr_jac_fn), about `1/h`. Most residuals
 * ignore it. It serves to rescale the constraints of a problem of index 2: `cj*g(y)` instead
 * of `g(y)`. Then `jac` has the same factor. While the values of DASKR_IC_Y are calculated, `cj`
 * is 0: use the factor 1.
 */
typedef int (*daskr_res_fn)(int neq, double t, const double *y, const double *ydot,
                            double cj, double *delta, void *data);

/**
 * @brief Iteration matrix `dG/dy + cj*dG/dydot`, for daskr_dense_solver() and
 *        daskr_banded_solver().
 *
 * `pd` is zero on entry. Dense matrix: `ldpd = neq`, and the element (i, j) is
 * `pd[i + j*ldpd]`. Banded matrix, with half-bandwidths `ml` and `mu`: `ldpd = 2*ml + mu + 1`,
 * and the element (i, j) of the band (`-mu <= i - j <= ml`) is
 * `pd[(i - j + ml + mu) + j*ldpd]`: the band storage of LINPACK, whose first `ml` rows are
 * work space.
 */
typedef int (*daskr_jac_fn)(int neq, double t, const double *y, const double *ydot,
                            double cj, int ldpd, double *pd, void *data);

/**
 * @brief Iteration matrix `dG/dy + cj*dG/dydot`, for daskr_user_sparse_solver(): the `nnz` elements
 *        of the pattern, in its order. `values` is zero on entry.
 */
typedef int (*daskr_sparse_jac_fn)(int neq, double t, const double *y, const double *ydot,
                                   double cj, int nnz, double *values, void *data);

/**
 * @brief Root functions: `rval` (`nroots` elements) = R(t, y, ydot), whose zeros the solver
 *        locates. Required if `nroots > 0`.
 *
 * @return 0 on success. The step is already accepted, so the solver cannot try a smaller one:
 *         any other value stops the integration. A negative one ends in the status
 *         DASKR_CALLBACK_STOP, a positive one (the functions cannot be evaluated) in
 *         DASKR_ROOTS_FAILED, as a NaN in `rval`.
 */
typedef int (*daskr_roots_fn)(int neq, double t, const double *y, const double *ydot,
                              int nroots, double *rval, void *data);

/**
 * @brief Options of the solver. daskr_config_defaults() sets all of them; only the
 *        tolerances are required. daskr_initialize() copies the configuration and the arrays
 *        that it points to.
 *
 * The numerical controls have 0 as default value ("let the solver choose").
 *
 * `size` tells the library which members the program knows. So the library can get new
 * options, at the end of the structure, without breaking programs compiled before.
 */
typedef struct {
    /** Size of the structure in bytes, set by daskr_config_defaults(). */
    size_t size;
    /** Number of elements of `rtol` and `atol`: 1 (scalar tolerances) or `neq`. */
    int ntol;
    /** Relative tolerances, `ntol` elements, not negative; required. */
    const double *rtol;
    /** Absolute tolerances, `ntol` elements, not negative; required. */
    const double *atol;

    /** Maximum absolute step size; 0 (default): none. */
    double hmax;
    /** Initial step size, with the sign of the direction of integration; 0 (default):
     *  automatic. The first step is at least the distance from `t0` to the next number. */
    double h0;
    /** Maximum order of the method, 1..5; default 5. */
    int max_order;
    /** Maximum number of steps in one call of daskr_solve() or daskr_step(); default 500. */
    int max_steps;

    /** Boolean: all components of the solution must be non-negative, during the
     *  integration; default 0. After each converged corrector iteration, negative
     *  components are set to zero if the change is small in the error norm; otherwise the
     *  step is retried with a smaller step size. It applies to all components. The solutions
     *  between two steps, which are interpolated, are limited in the same way. (`ydot` is
     *  not.) */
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
     *  0.6667. */
    double initial_step_tolerance;
} daskr_config;

/** @brief Options of daskr_krylov_solver(); daskr_krylov_options_defaults() sets all of them. */
typedef struct {
    /** Size of the structure in bytes, as in daskr_config; set by
     *  daskr_krylov_options_defaults(). */
    size_t size;
    /** Maximum dimension of the Krylov subspace; default 0: `min(5, neq)`. */
    int max_dimension;
    /** Number of vectors of the orthogonalization; default 0: `max_dimension`. */
    int orthogonalization;
    /** Maximum number of restarts, not negative; default 5. */
    int max_restarts;
    /** Constant of the convergence test, in (0, 1); default 0.05. With a weak preconditioner
     *  (many iterations per Newton step, or many error test failures), a smaller value (0.01
     *  to 0.02) or a larger `max_dimension` (10 to 20) can save many steps. */
    double tolerance;
} daskr_krylov_options;

/**
 * @brief Options of daskr_ilu_preconditioner(). daskr_ilu_options_defaults() sets all of them;
 *        `ml`, `mu`, `lenpfac` and `lenplufac` are required (their default 0 is illegal).
 */
typedef struct {
    /** Size of the structure in bytes, as in daskr_config; set by
     *  daskr_ilu_options_defaults(). */
    size_t size;
    /** Lower half-bandwidth of the approximation, `>= 1`; a value `>= neq` means the full
     *  width. */
    int ml;
    /** Upper half-bandwidth of the approximation, as `ml`. */
    int mu;
    /** Space for the approximation: average number of nonzeros per row, `>= 2`. If the space
     *  (or that of `lenplufac`) is too small, the status is DASKR_PRECONDITIONER_SPACE. */
    int lenpfac;
    /** Space for the factors: average fill-in per row, `>= 2`. */
    int lenplufac;
    /** enum daskr_ilu_method; default DASKR_ILU_ILUT. */
    int method;
    /** Fill-in parameter, `>= 0`: only the largest elements of each row of the factors are
     *  kept, `lfil` in L and `lfil - 1` in U, and the diagonal. All the elements count, also
     *  those that the matrix has in the same place. 0 (default):
     *  `(lenpfac + lenplufac)/2`, the largest value for which the space of the factors is
     *  always enough. */
    int lfil;
    /** Boolean: reverse Cuthill-McKee reordering before the factorization. */
    int reorder;
    /** Boolean, default 1: scale the rows of the system by their norms. Without it, `tolilut`
     *  can drop elements that matter: in a DAE, the rows of the differential equations are
     *  often much larger than those of the algebraic ones. */
    int row_norm;
    /** Norm of `row_norm`: 0 max-norm, 1 1-norm, 2 2-norm. */
    int norm_type;
    /** Boolean: scale the columns by the inverses of the error weights. */
    int scale_columns;
    /** Drop tolerance, `>= 0`; default 0.001; good values are 0.001 to 0.01. 0: no element
     *  is dropped because it is small. */
    double tolilut;
    /** Tolerance ratio of the pivoting of DASKR_ILU_ILUTP, `>= 0`; good values are 0.01 to
     *  0.1. Used and checked only with DASKR_ILU_ILUTP. */
    double permtol;
} daskr_ilu_options;

/**
 * @brief The linear system of a Newton iteration, as the functions of daskr_user_solver()
 *        and daskr_user_preconditioner() see it. The matrix is `J = dG/dy + cj*dG/dydot`. The
 *        arrays have `neq` elements, and are valid only during the call.
 */
typedef struct {
    /** Problem size. */
    int neq;
    /** Independent variable. */
    double t;
    /** Factor of `dG/dydot` in the matrix. */
    double cj;
    /** Step size, in `setup`; else 0. */
    double h;
    /** For an iterative method, in `solve`: bound of the norm of the error, which is
     *  `sqrt(sum((weights*error)^2)/neq)`. Else 0. */
    double tolerance;
    /** Solution. */
    const double *y;
    /** Derivative of the solution. */
    const double *ydot;
    /** Residual at (t, y, ydot); NULL in `solve` of a method that is not iterative. */
    const double *residual;
    /** Reciprocal error weights: `1/(rtol*|y| + atol)`, with `y` at the start of the step. In
     *  `solve` of a preconditioner, they are divided by `sqrt(neq)`: the norm is
     *  `sqrt(sum((weights*error)^2))`. */
    const double *weights;
    /** User data of daskr_initialize(). */
    void *data;
    /** For an iterative linear solver: `solve` adds its iterations (`nli` of the
     *  statistics). */
    int iterations;
    /** For an iterative linear solver: `solve` adds the solutions with its preconditioner
     *  (`nps` of the statistics). */
    int preconditioner_solves;
    /** For the library. */
    void *internal;
} daskr_newton_system;

/**
 * @brief The functions of a linear solver of the user, for daskr_user_solver(). Set `size`,
 *        and the unused members to 0 or NULL. Only `solve` is required.
 *
 * @code
 * daskr_user_solver_functions f = {0};
 * f.size = sizeof f;
 * f.solve = my_solve;
 * @endcode
 *
 * `setup` and `solve` return 0 on success, a positive value if they failed and a smaller step
 * may help (for example, the matrix is singular), and a negative value to stop the
 * integration (status DASKR_CALLBACK_STOP; for `solve` of an iterative method,
 * DASKR_PSOLVE_FAILED).
 *
 * The solver works with copies of the linear solver, and makes a new one in daskr_start().
 * `initialize` and `destroy` give each copy its own memory. `memory` is what `initialize`
 * stored in `*memory`; without `initialize`, it is the `data` of daskr_user_solver(), which
 * all the copies share.
 */
typedef struct {
    /** `sizeof` of this structure: tells the library which members the program knows. */
    size_t size;
    /** Boolean: `solve` is an iterative method, which stops at `system->tolerance`. The
     *  Newton iteration then uses the convergence test and the defaults of the Krylov
     *  method. */
    int iterative;
    /** Only if `iterative`: tolerance of the linear systems relative to that of the Newton
     *  iteration, in (0, 1); 0: the default, 0.05. */
    double tolerance;
    /** Allocates the memory of a copy, for a problem of size `neq`. `data` is that of
     *  daskr_user_solver(). Returns 0 on success, a positive value if memory runs out, and a
     *  negative value if the linear solver does not fit the problem (daskr_initialize() then
     *  returns DASKR_ILLEGAL_INPUT). After a failure, `destroy` is not called. */
    int (*initialize)(int neq, void *data, void **memory);
    /** Updates the solver for the matrix at the point of `system`: usually, evaluates and
     *  factorizes the matrix. NULL if the solver needs no update. */
    int (*setup)(daskr_newton_system *system, void *memory);
    /** Solves `J x = b` with the matrix of the last `setup`; `x` replaces `b` (`neq`
     *  elements). The point of `system` can be later than that of the last `setup`. */
    int (*solve)(daskr_newton_system *system, double *b, void *memory);
    /** Applies an approximate inverse of the matrix to `b`, for the norm of the residual in
     *  the calculation of the initial values. NULL: `solve`. */
    int (*precondition)(daskr_newton_system *system, double *b, void *memory);
    /** Releases `memory`. NULL if there is nothing to release. */
    void (*destroy)(void *memory);
} daskr_user_solver_functions;

/**
 * @brief A dense or banded matrix, as the functions of daskr_user_dense_solver() and
 *        daskr_user_banded_solver() see it. The arrays stay valid, at the same address,
 *        until `destroy`.
 */
typedef struct {
    /** Problem size. */
    int neq;
    /** Lower half-bandwidth; `neq - 1` for a dense matrix. */
    int ml;
    /** Upper half-bandwidth; `neq - 1` for a dense matrix. */
    int mu;
    /** Distance of two elements of a row in `values`. */
    int ld;
    /** The elements, stored as in daskr_jac_fn, which is the storage of LAPACK. `factorize` can
     *  overwrite all the `ld*neq` values, for instance with the factors: they are evaluated
     *  again before the next call. */
    double *values;
    /** Space for `neq` integers, for the use of `factorize` and `solve`. */
    int *pivots;
} daskr_matrix;

/**
 * @brief The factorization of daskr_user_dense_solver() and daskr_user_banded_solver().
 *        `size`, `factorize` and `solve` are required.
 *
 * The `size`, the return values of `factorize` and `solve`, and the `memory`, are as in
 * daskr_user_solver_functions. A solver that works in `values` and `pivots` needs no memory.
 */
typedef struct {
    /** `sizeof` of this structure: tells the library which members the program knows. */
    size_t size;
    /** Allocates the memory of a copy. `data` is that of the constructor. Returns as
     *  `initialize` of daskr_user_solver_functions. */
    int (*initialize)(const daskr_matrix *matrix, void *data, void **memory);
    /** Factorizes the matrix. */
    int (*factorize)(const daskr_matrix *matrix, void *memory);
    /** Solves with the factors of the last `factorize`; the solution replaces `b` (`neq`
     *  elements). */
    int (*solve)(const daskr_matrix *matrix, double *b, void *memory);
    /** Releases `memory`. NULL if there is nothing to release. */
    void (*destroy)(void *memory);
} daskr_user_matrix_functions;

/**
 * @brief A sparse matrix, by columns, as the functions of daskr_user_sparse_solver() see it. All
 *        indices start at 0. The arrays stay valid, at the same address, until `destroy`.
 */
typedef struct {
    /** Problem size. */
    int neq;
    /** Number of elements. */
    int nnz;
    /** The elements of the column `j` are those from `colptr[j]` to `colptr[j+1] - 1`;
     *  `neq + 1` values. */
    const int *colptr;
    /** Row of each element, in increasing order in each column. */
    const int *rowind;
    /** The elements. Not set in `initialize`. */
    const double *values;
} daskr_sparse_matrix;

/**
 * @brief The factorization of daskr_user_sparse_solver(). `size`, `factorize` and `solve` are
 *        required.
 *
 * The `size`, the return values of `factorize` and `solve`, and the `memory`, are as in
 * daskr_user_solver_functions.
 */
typedef struct {
    /** `sizeof` of this structure: tells the library which members the program knows. */
    size_t size;
    /** Allocates the memory of a copy, and prepares the library for the pattern of `matrix`
     *  (symbolic analysis). `data` is that of daskr_user_sparse_solver(). Returns as
     *  `initialize` of daskr_user_solver_functions. */
    int (*initialize)(const daskr_sparse_matrix *matrix, void *data, void **memory);
    /** Factorizes the matrix. The pattern is always the same. */
    int (*factorize)(const daskr_sparse_matrix *matrix, void *memory);
    /** Solves with the factors of the last `factorize`; the solution replaces `b` (`neq`
     *  elements). */
    int (*solve)(const daskr_sparse_matrix *matrix, double *b, void *memory);
    /** Releases `memory`. NULL if there is nothing to release. */
    void (*destroy)(void *memory);
} daskr_user_sparse_functions;

/**
 * @brief The functions of a preconditioner of the user, for daskr_user_preconditioner(). Set
 *        `size`, and the unused members to NULL. Only `solve` is required.
 *
 * A preconditioner is a matrix `P`, an approximation of the iteration matrix, with which
 * linear systems are cheap to solve. The `size`, the return values of `setup` and `solve`, and
 * the `memory`, are as in daskr_user_solver_functions. A negative value from `solve` ends in the
 * status DASKR_PSOLVE_FAILED. After a positive one, the solver tries again with a new `setup`
 * or a smaller step.
 */
typedef struct {
    /** `sizeof` of this structure: tells the library which members the program knows. */
    size_t size;
    /** Allocates the memory of a copy, as in daskr_user_solver_functions. After a negative
     *  value, the reason is DASKR_ILLEGAL_PRECONDITIONER. */
    int (*initialize)(int neq, void *data, void **memory);
    /** Updates `P` for the point of `system`: usually, evaluates and factorizes it. NULL if
     *  `P` does not depend on the point. */
    int (*setup)(daskr_newton_system *system, void *memory);
    /** Solves `P x = b`; `x` replaces `b` (`neq` elements). `system->tolerance` is a tolerance
     *  for an iteration. */
    int (*solve)(daskr_newton_system *system, double *b, void *memory);
    /** Releases `memory`. NULL if there is nothing to release. */
    void (*destroy)(void *memory);
} daskr_user_preconditioner_functions;

/** @brief Counters, step sizes and orders of the integration since daskr_start(). The
 *         counters begin again after the calculation of the initial values. */
typedef struct {
    int64_t nst;      /**< Steps taken. */
    int64_t nre;      /**< Calls of `res` by the solver. */
    int64_t nje;      /**< Evaluations of the iteration matrix, or preconditioner setups. */
    int64_t netf;     /**< Error test failures. */
    int64_t ncfn;     /**< Convergence failures of the Newton iteration. */
    int64_t ncfl;     /**< Convergence failures of the Krylov iteration. */
    int64_t nni;      /**< Newton iterations. */
    int64_t nli;      /**< Krylov iterations. */
    int64_t nps;      /**< Preconditioner solves. */
    int64_t nrte;     /**< Evaluations of the root functions. */
    int64_t nre_precond; /**< Calls of `res` by the preconditioner (not in `nre`). */
    double h_last;    /**< Step size of the last successful step. */
    double h_next;    /**< Step size of the next step. */
    double tn;        /**< Point reached internally (beyond `t` after an interpolation). */
    int order_last;   /**< Order of the last successful step. */
    int order_next;   /**< Order of the next step. */
} daskr_statistics;

/** @brief Version of the ABI of the library; compare it with DASKR_ABI_VERSION. */
DASKR_EXTERN int daskr_abi_version(void);

/** @brief Version of the library, such as "0.4.0". The text is static: do not release it. A
 *         program works with every version of the library that has the same ABI version. */
DASKR_EXTERN const char *daskr_version(void);

/** @brief Creates a handle; NULL if memory runs out. */
DASKR_EXTERN daskr_solver *daskr_create(void);

/** @brief Releases a handle and all its memory. NULL is ignored, and so is a handle that is
 *         in use: a callback cannot destroy its own handle. */
DASKR_EXTERN void daskr_destroy(daskr_solver *s);

/**
 * @brief Fills a configuration with the default values; pointers are NULL, `ntol` is 0.
 *
 * @param config  Configuration.
 * @param size    `sizeof(daskr_config)`.
 */
DASKR_EXTERN void daskr_config_defaults(daskr_config *config, size_t size);

/*
 * Linear solvers and preconditioners. A constructor returns a new object, or NULL if memory
 * runs out. It checks nothing: daskr_initialize() checks the options, because most of them
 * depend on the size of the problem. The functions that receive an object copy it. So an
 * object can be used for several solvers, and must be released by the caller, already after
 * the call that received it if it is not needed any more.
 *
 * Check the result of a constructor: NULL is a legal argument with another meaning (no
 * preconditioner, the default linear solver).
 */

/**
 * @brief Direct method with a dense iteration matrix.
 *
 * @param jac  Evaluates the matrix; NULL: finite differences.
 */
DASKR_EXTERN daskr_linear_solver *daskr_dense_solver(daskr_jac_fn jac);

/**
 * @brief Direct method with a banded iteration matrix.
 *
 * @param ml   Lower half-bandwidth, `0 <= ml < neq`.
 * @param mu   Upper half-bandwidth, `0 <= mu < neq`.
 * @param jac  Evaluates the matrix; NULL: finite differences.
 */
DASKR_EXTERN daskr_linear_solver *daskr_banded_solver(int ml, int mu, daskr_jac_fn jac);

/**
 * @brief Krylov method (preconditioned GMRES).
 *
 * @param preconditioner  Preconditioner (copied); NULL: none.
 * @param options         Options (copied); NULL: the default values.
 */
DASKR_EXTERN daskr_linear_solver *daskr_krylov_solver(
    const daskr_preconditioner *preconditioner, const daskr_krylov_options *options);

/**
 * @brief daskr_dense_solver() with the factorization of another library.
 *        daskr_lapack_dense_solver(), of the separate library `daskr_lapack`, is one ready to
 *        use.
 *
 * @param jac        Evaluates the matrix; NULL: finite differences.
 * @param functions  The factorization (copied); required (daskr_initialize() reports NULL as
 *                   illegal).
 * @param data       As in daskr_user_solver().
 */
DASKR_EXTERN daskr_linear_solver *daskr_user_dense_solver(
    daskr_jac_fn jac, const daskr_user_matrix_functions *functions, void *data);

/**
 * @brief daskr_banded_solver() with the factorization of another library; see
 *        daskr_user_dense_solver().
 */
DASKR_EXTERN daskr_linear_solver *daskr_user_banded_solver(
    int ml, int mu, daskr_jac_fn jac, const daskr_user_matrix_functions *functions, void *data);

/**
 * @brief Direct method with a sparse iteration matrix. daskr evaluates the matrix, and
 *        `functions` factorizes it, with another library. daskr_klu_solver(), of the separate
 *        library `daskr_klu`, is one ready to use.
 *
 * @param neq        Problem size.
 * @param colptr     The pattern, by columns, as in daskr_sparse_matrix (copied): the elements
 *                   that can be nonzero in `dG/dy` or `dG/dydot`.
 * @param rowind     Row of each element, from 0, in increasing order in each column (copied).
 * @param jac        Evaluates the elements; NULL: finite differences, with one residual for
 *                   each group of columns that have no row in common.
 * @param functions  The factorization (copied); required (daskr_initialize() reports NULL as
 *                   illegal).
 * @param data       As in daskr_user_solver().
 */
DASKR_EXTERN daskr_linear_solver *daskr_user_sparse_solver(
    int neq, const int *colptr, const int *rowind, daskr_sparse_jac_fn jac,
    const daskr_user_sparse_functions *functions, void *data);

/**
 * @brief Linear solver of the user.
 *
 * @param functions  Its functions (copied); required (daskr_initialize() reports NULL as
 *                   illegal).
 * @param data       Passed to `initialize`, or to the other functions if there is no
 *                   `initialize`; may be NULL. It must stay valid as long as a solver uses
 *                   it.
 */
DASKR_EXTERN daskr_linear_solver *daskr_user_solver(
    const daskr_user_solver_functions *functions, void *data);

/**
 * @brief Residual `r = G(t, y, ydot)` at the `t` of `system`, for finite differences or
 *        products with the matrix. Only for the functions of
 *        daskr_user_solver() and daskr_user_preconditioner(), during the call. The solver
 *        counts it, in `nre`, or for a preconditioner in `nre_precond`.
 *
 * @param system  The argument of the function.
 * @param y       Solution (`neq` elements).
 * @param ydot    Derivative (`neq` elements).
 * @param r       The residual (`neq` elements); it must not overlap the other arrays.
 * @return 0 on success. Else `res` failed: return this value from the function.
 */
DASKR_EXTERN int daskr_eval_residual(daskr_newton_system *system, const double *y,
                                     const double *ydot, double *r);

/** @brief Releases a linear solver. NULL is ignored. */
DASKR_EXTERN void daskr_linear_solver_destroy(daskr_linear_solver *linear_solver);

/**
 * @brief Fills the options of the Krylov method with the default values.
 *
 * @param options  Options.
 * @param size     `sizeof(daskr_krylov_options)`.
 */
DASKR_EXTERN void daskr_krylov_options_defaults(daskr_krylov_options *options, size_t size);

/**
 * @brief Preconditioner of the user.
 *
 * @param functions  Its functions (copied); required (daskr_initialize() reports NULL as
 *                   illegal).
 * @param data       As in daskr_user_solver().
 */
DASKR_EXTERN daskr_preconditioner *daskr_user_preconditioner(
    const daskr_user_preconditioner_functions *functions, void *data);

/**
 * @brief Banded approximation of the iteration matrix, by finite differences.
 *
 * @param ml  Lower half-bandwidth of the approximation, `0 <= ml < neq`.
 * @param mu  Upper half-bandwidth of the approximation, `0 <= mu < neq`.
 */
DASKR_EXTERN daskr_preconditioner *daskr_banded_preconditioner(int ml, int mu);

/**
 * @brief Incomplete LU factorization (SPARSKIT) of a sparse approximation of the iteration
 *        matrix, by finite differences.
 *
 * @param options  Options (copied); required (daskr_initialize() reports NULL as illegal).
 */
DASKR_EXTERN daskr_preconditioner *daskr_ilu_preconditioner(
    const daskr_ilu_options *options);

/** @brief Releases a preconditioner. NULL is ignored. */
DASKR_EXTERN void daskr_preconditioner_destroy(daskr_preconditioner *preconditioner);

/**
 * @brief Fills the options of the ILU preconditioner with the default values.
 *
 * @param options  Options.
 * @param size     `sizeof(daskr_ilu_options)`.
 */
DASKR_EXTERN void daskr_ilu_options_defaults(daskr_ilu_options *options, size_t size);

/**
 * @brief Checks the configuration, allocates, and prepares the solver. Calling it again
 *        re-initializes the handle.
 *
 * @param s       Handle.
 * @param res     Residual; required.
 * @param neq     Number of equations, `> 0`.
 * @param config  Options (copied, with their arrays).
 * @param roots   Root functions; required if `nroots > 0`, else NULL.
 * @param nroots  Number of root functions, `>= 0`.
 * @param linear_solver  Linear solver (copied); NULL: daskr_dense_solver() with finite
 *                differences.
 * @param data    User data, passed to all the callbacks; may be NULL.
 * @return DASKR_SUCCESS, DASKR_ILLEGAL_INPUT or DASKR_OUT_OF_MEMORY. After a failure the
 *         handle is not initialized.
 */
DASKR_EXTERN int daskr_initialize(daskr_solver *s, daskr_res_fn res, int neq,
                                  const daskr_config *config, daskr_roots_fn roots,
                                  int nroots, const daskr_linear_solver *linear_solver,
                                  void *data);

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
 * @return DASKR_INITIAL_CONDITIONS on success, or a negative code.
 */
DASKR_EXTERN int daskr_correct_initial(daskr_solver *s, double tout, const double *tstop,
                                       double *y, double *ydot);

/**
 * @brief Integrates to `tout`, and returns there, or when a root is found.
 *
 * @param tout   Point where the solution is wanted.
 * @param tstop  NULL, or a point that the solver must not pass, not even internally. Give it
 *               from the first call on: without it, the solver goes beyond `tout`, and can be
 *               after `tstop` already (DASKR_ILLEGAL_TSTOP_BEHIND_T). It must not be before
 *               `tout`. If `tout = tstop`, the function returns
 *               DASKR_TSTOP_REACHED; to go on, give a later `tstop`, or NULL.
 * @param t      Point reached; required.
 * @param y      Solution at `t`, `neq` elements; required.
 * @param ydot   Derivative at `t`, `neq` elements; required.
 * @param roots  NULL, or `nroots` elements: after DASKR_ROOT_FOUND, `roots[i]` is 1 if
 *               root function `i` has a zero and increases in the direction of integration,
 *               -1 if it decreases, 0 if it has no zero; else all 0.
 * @return DASKR_TOUT_REACHED, DASKR_TSTOP_REACHED, DASKR_ROOT_FOUND, or a negative code.
 *         On DASKR_ILLEGAL_INPUT, `t`, `y`, `ydot` and `roots` are unchanged.
 *
 * To go on, call it again, also after DASKR_TOO_MANY_STEPS and DASKR_TOO_MUCH_ACCURACY.
 * After any other failure of the integration, the calls return DASKR_ILLEGAL_INPUT, with the
 * reason DASKR_ILLEGAL_AFTER_FAILURE, until daskr_start().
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
 *        daskr_initialize(), nor be lower than the order of the next step
 *        (DASKR_ILLEGAL_ORDER_CHANGE).
 */
DASKR_EXTERN int daskr_set_max_order(daskr_solver *s, int max_order);

/**
 * @brief Counters, step sizes and orders of the integration.
 *
 * @param stats  Result; required.
 * @param size   `sizeof(daskr_statistics)`: new members can be added at the end, without
 *               breaking programs compiled before.
 */
DASKR_EXTERN int daskr_get_statistics(const daskr_solver *s, daskr_statistics *stats,
                                      size_t size);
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
