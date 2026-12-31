# Changelog

All notable changes to this project are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and this
project adheres to [Semantic Versioning](https://semver.org/). Before 1.0.0 the APIs may still
change.

## [Unreleased]

## [0.4.0] - 2026-12-28

### Added

- `benchmark/`: the 17 missing problems of the Test Set for IVP Solvers (release 2.4), so that
  all 22 are included; table in `benchmark/README.md`.
- Optional library `daskr_superlu`, a sparse solver with SuperLU, for Fortran and C. For large grids
  it is faster than KLU.
- The reasons of `DASKR_ILLEGAL_INPUT` have names in Fortran, too: the constants `DASKR_ILLEGAL_*`, for
  `detail` of `daskr_status`.
- The version of the library: `DASKR_VERSION` in Fortran and in C, and the C function `daskr_version`.

### Changed

- **Breaking, Fortran API**: a `daskr_solver` cannot be copied. After `b = a`, also if `a` is the result
  of a function, the calls of `b` return the new reason `DASKR_ILLEGAL_COPY`, until `initialize`.
  [Migration](https://hugomvale.github.io/daskr/page/migration.html) says what to do instead.
- **Breaking, C API**: `DASKR_ABI_VERSION` is 3. `daskr_krylov_options` and `daskr_ilu_options` have a
  member `size`, and `daskr_krylov_options_defaults` and `daskr_ilu_options_defaults` receive it. So
  new options will not break programs that are already compiled.
- **Breaking, C API**: the tables of functions `daskr_user_*_functions` begin with a member `size`. Set it
  to the `sizeof` of the table: `f.size = sizeof f`. Without it, `daskr_initialize` returns the reason
  `DASKR_ILLEGAL_SIZE`.
- **Breaking, C API**: `DASKR_ILLEGAL_PRECONDITIONER` is 47, as in Fortran, instead of 53.
- **Breaking, C API**: the solvers with your own factorization have names with `user`, as
  `daskr_user_solver`: `daskr_user_dense_solver`, `daskr_user_banded_solver`, `daskr_user_sparse_solver`,
  `daskr_user_matrix_functions` and `daskr_user_sparse_functions`.
  [Migration](https://hugomvale.github.io/daskr/page/migration.html) has the old names.
- **Breaking, Fortran**: the routine `rblock` of `rbd_preconditioner` and `rbg_preconditioner` has the
  arguments `rblock(ns, t, jx, jy, uxy, rxy, ierr, data)`. With `ierr`, it can report a failure, as the
  other procedures of the problem: a positive value to try a smaller step, a negative one to stop.
- The weighted norm of the error tests is calculated in one pass, which compilers can vectorize, and
  divides only if the squares could overflow or vanish. The integration takes up to 20 % less time if the
  matrix is cheap (gfortran, x86-64). The last digits of the results change, also for the direct methods,
  and the counters can change a little.
- The oldest version of gfortran that is tested is 13, instead of 12.
- `set_max_order` (in C, `daskr_set_max_order`) never accepts an order above the `max_order` of
  `initialize`. With a direct solver, it accepted 3 even if `max_order` was 1 or 2.
- `ilu_preconditioner`: with `lfil = 0`, the default value, the solver chooses it:
  `(lenpfac + lenplufac)/2`, with which the factors always fit in their space. It left only the diagonal,
  a weak preconditioner. The default value of `tolilut` is 0.001, instead of 0, which drops no small
  element, and is slower; that of `row_norm` is true. Without this scaling, `tolilut` can drop elements
  that matter in a DAE.
- The documentation of the option `lfil` of `ilu_preconditioner` was wrong. It is the largest number of
  elements in each row of the factors, not the number of those kept in addition to the elements of the
  matrix; in U, it is one less. The code has not changed.
- `meson test --setup=valgrind` runs the tests under Valgrind. It replaces the option `valgrind_tests`.

### Fixed

- `solve` and `step` (Fortran) set `t` to 0 on illegal input. A loop on `t` could then begin again from 0.
  Now `t` is unchanged, as `y` and `ydot`, and as in C. `correct_initial` does not change `y` and
  `ydot` either; they were undefined.
- `klu_solver`: a copy of a solver already in use, such as that of `get_linear_solver`, shared its
  memory of KLU, which was released twice.
- `klu_solver` and `superlu_solver`: if a function returned an initialized `daskr_solver`, the memory of
  the C library was released twice. So it was after `b = a`.
- `set_max_order`: after it raised the maximum order, the solver could choose the order of the next
  step with an error estimate from values that no step had computed. The number of steps after such
  a call can change. Inherited from DASKR.
- `nonnegative`: the solution that `step` returned, that between two steps, and that of the root
  functions could have negative components, smaller than the tolerances. The steps do not change.
  Inherited from DASKR.
- `ilu_preconditioner` with `scale_columns`: the square root of the number of equations was computed
  in single precision. Unless it is an integer, the solution of the preconditioner had a relative error
  of up to 6e-8. The last digits of the results can change, and the counters a little. Inherited from DASKR.
- `banded_preconditioner` and `ilu_preconditioner`: with a small `atol`, the increment of the finite
  differences was lost by rounding for a component that is zero, with a zero derivative. The elements of
  the matrix were zero, and the integration could fail at the start with `DASKR_PRECONDITIONER_FAILED`.
  Now the increment is that of the direct solvers. The numbers of steps and iterations change. Inherited
  from DASKR.

## [0.3.0] - 2026-12-24

The linear solvers and preconditioners are now objects, with new solvers for LAPACK, for sparse
matrices (KLU), and for your own. The library needs no BLAS. An independent review found errors,
many of them inherited from DASKR, which are corrected here. The interfaces have changed:
[Migration](https://hugomvale.github.io/daskr/page/migration.html) says how to adapt a program.

### Added

- Linear solvers as objects: `dense_solver`, `banded_solver`, `krylov_solver`, and the same in C.
- Optional libraries `daskr_lapack` (dense and banded solvers with LAPACK) and `daskr_klu` (sparse
  solver with KLU), for Fortran and C.
- Your own linear solvers. In Fortran, extend `base_linear_solver`, `dense_solver`,
  `banded_solver` or `sparse_solver`. In C, give a table of functions to `daskr_user_solver`,
  `daskr_custom_dense_solver`, `daskr_custom_banded_solver` or `daskr_sparse_solver`.
  Experimental: this interface can still change.
- `get_linear_solver` gives access to the solver object in use (Fortran).
- Status codes `DASKR_PRECONDITIONER_SPACE` (-16: the ILU preconditioner needs more space) and
  `DASKR_ROOTS_FAILED` (-17: a root function failed, or returned a NaN).
- Reasons of illegal input 12 (`h0`), 46 (linear solver), 48 (call after a failure), 49 (a value
  that is not finite) and 54 (`set_max_order`: the order is below the one in use, or above that of
  `initialize`; it was reason 3).
- `nre_precond` in the Fortran `daskr_statistics`: residual evaluations of the preconditioner.
- Files for `pkg-config`, and meson dependencies with the same names, for projects that use the
  library as a subproject.
- Guides: choosing a linear solver, with a benchmark that runs with one command; migration from
  0.2.0 and from the original DASKR. The guide for Fortran is much more complete.

### Removed

- The dependency on BLAS, the option `blas_option` of meson, and the OpenBLAS link in
  `fpm.toml`. The few vector operations needed are now part of the library.
- `daskr_callbacks`, and the options of the linear solvers and preconditioners in
  `daskr_config`.

### Changed

- **Breaking**: `initialize` receives the procedures of the problem and the linear solver as
  arguments, in Fortran and in C.
- **Breaking**: the preconditioners are objects too, an argument of `krylov_solver`. The program
  does not call their procedures any more, unless they are a part of its own preconditioner. In
  Fortran, `init` became `initialize`, the reaction-based ones have `factorize` for a reaction
  vector that is already known, and their routine `rblock` receives the user `data` as its last
  argument.
- **Breaking**: the root functions report failures, as the other procedures of the problem: in
  Fortran, they have the argument `ierr` before `data`; in C, they return an `int`, 0 for success.
- **Breaking**: the counters of `daskr_statistics` have 64 bits.
- **Breaking**: after a failure of the integration, all the calls are refused until `start`,
  except after `DASKR_TOO_MANY_STEPS` and `DASKR_TOO_MUCH_ACCURACY`.
- **Breaking, C API**: `DASKR_ABI_VERSION` is 2. The functions of a preconditioner receive a
  `daskr_newton_system`, and can have their own memory and evaluate residuals.
- **Breaking, C API**: `daskr_config_defaults` and `daskr_get_statistics` receive the size of the
  structure. So new options and results will not break programs that are already compiled.
- The name of the shared library contains the ABI version (`libdaskr.so.2`), not the version of the
  package. A shared build no longer installs the Fortran module files, which cannot be used with it.
- The Krylov method adds its dot products in eight partial sums, which compilers can
  vectorize: a GMRES iteration takes 3-18 % less time (gfortran, x86-64). The results
  change by rounding errors, and the counts of steps and iterations can change. The direct
  methods do not change.
- The LINPACK routines `dgefa`, `dgesl`, `dgbfa` and `dgbsl` are ported directly from the
  original LINPACK, instead of John Burkardt's Fortran 90 versions (LGPL). The dense ones skip
  zero multipliers again, which makes the dense solver much faster for matrices with many
  zeros.

### Fixed

After a failure:

- `solve` after a failure of the first matrix evaluation could write outside of the arrays.
- `y` could be that of the last output, not that of `t`.
- A residual that called a method of its own solver spoiled the integration, in Fortran. The call is
  now refused, as in C.
- Running out of memory could still stop the program in some places.

NaN and infinite numbers:

- `solve` could return success with a solution of NaN. Now a NaN or an overflow in a step is a
  recoverable failure: the solver tries a smaller step.
- They were accepted in the options, the initial values and `tout`. Now they are illegal input.
  `tstop` and `hmax` can be infinite (no limit).
- A root function that returned a NaN was taken for a root.

Root functions:

- If one is zero at the start, and the first step is much smaller than planned, `solve` could
  return a root that does not exist, far after the point reached, or never return.
- A root could be missed if a root function was infinite at one end of a step, or if another
  function was zero at the start and the root came soon after it.
- A call refused because a root function stays zero at the start changed the initial values: a
  second call could succeed with a wrong result.
- After a root, the next call could return illegal input (reason 31), although the function had only
  one simple root. A root of another function very close to it could be lost.
- After a root exactly at `tout`, a new call with the same `tout` was illegal input (reason 19). Now
  it returns `DASKR_TOUT_REACHED` or `DASKR_TSTOP_REACHED`.
- `roots` could be nonzero if no root was found.

Other:

- With `tstop` after `tout`, `solve` could pass `tout` and return at `tstop`; the next call could go
  backwards.
- `tstop` equal to the initial `t` gave NaN; it is illegal input.
- With a large `t0`, such as seconds since 1970, `step` could return the same `t` several times at the
  start, with different `y`.
- The message of reason 15 said that `tstop` is behind `t`; it is compared with the point that the
  solver has reached internally.
- A first step that `tstop` shortens in a continuation was tried about 20 times.
- Half-bandwidths of the ILU preconditioner far above `neq` overflowed.
- Not all the residuals in the calculation of the initial values were counted.

### License

- The routines of SPARSKIT, which the incomplete LU preconditioner uses (`src/daskr_sparskit.f90`),
  are under the LGPL, version 2.1 or later, and now say so. Version 0.2.0 has the same routines, but did not
  mention this license. The rest of the library stays under the MIT license, and the parts of
  DASKR under its own. `NOTICE.md` lists the parts, and what to do if you distribute a
  program with `daskr`. The license files are installed with the library.

### Differences from DASKR

These are intended. All of them concern failures or special cases; otherwise the results are those
of DASKR (with the Krylov method, up to rounding errors).

- The norm of a vector of NaN is NaN, not zero. DASKR accepts a step whose correction is NaN in
  all the components.
- If a root function is zero at the start, the search of the roots begins a tenth of the first
  step later. DASKR chooses this point with the size of the first attempt, and searches
  backwards if the step taken ends before it. The library chooses it again. Some roots near the
  start, which DASKR does not see, are found; the counter `nrte` is larger by 1.
- `solve` never passes `tout`: if a step ends at `tstop`, but passed a `tout` before it, the solution
  is returned at `tout`. DASKR returns at `tstop`.
- If `tout` and `tstop` are the same, the status is always `DASKR_TSTOP_REACHED`. DASKR returns
  "tout reached" if the last step of a previous call was already there.
- After a root, DASKR looks at the root functions a small increment later, and ends with the error
  "zeros at two very close values of t" if one is still zero there. This happens for one simple
  root, if the change of the solution is lost by rounding, as after a root at a small `t`. The library
  takes the sign after the root from points farther away, and goes on. A function that stays zero
  has no more roots until it is nonzero again. The counter `nrte` can be larger. Reason 31 is only
  returned for a function that is zero at the start.
- The first step is at least the distance from `t0` to the next number, also if `h0` is smaller. In
  DASKR, `t + h` can be `t`, for example with `t0 = 1.7e9` (seconds since 1970): then `step`
  returns the same `t` several times, with different `y`. If the tolerances need a smaller first
  step, the integration now ends with `DASKR_ERROR_TEST_FAILED`; DASKR goes on, with errors far
  above the tolerances. Nothing changes if `t0` is zero.
- After a root exactly at `tout`, a new call with the same `tout` returns "tout reached" (or "tstop
  reached"). In DASKR this is illegal input.
- After an error, `t`, `y` and `ydot` belong together.
- An error weight that is not positive after the calculation of the initial values is a failure
  (`DASKR_ZERO_WEIGHT`), not illegal input, because `y` has changed.
- An error weight that is subnormal, infinite or NaN is refused like a weight of zero.
- After a failure of the integration, a new call needs `start`; DASKR leaves this to the caller.
- The status codes -16 and -17 are new.

## [0.2.0] - 2026-12-21

First release of the modernized library. `daskr` is now a Fortran 2018 library with a Fortran
API, a C API, and no global state. The numerical algorithms are those of the original
DASKR, whose results the tests reproduce.

### Added

- **Fortran API.** One public module, `daskr`, with reals of kind `real64` (`iso_fortran_env`). A `daskr_solver` object, configured with a
  `daskr_config` and given the procedures of the problem in a `daskr_callbacks`
  (`res`, and optionally `jac`, `psetup`, `psolve`, `roots`, with user data). Its methods:
  `initialize`, `start`, `correct_initial`, `solve`, `step`, `set_max_step`,
  `set_max_order`, `statistics` (a `daskr_statistics`) and `tolerances`. Linear solvers:
  `DASKR_DENSE`, `DASKR_BANDED`, `DASKR_KRYLOV`. It replaces the work arrays `rwork` and
  `iwork` and the integer array `info` of DASKR by named options.
- **C API.** The header `daskr/daskr.h` (installed with the library) declares an opaque handle
  `daskr_solver *`, `daskr_create`, `daskr_initialize`, `daskr_start`,
  `daskr_correct_initial`, `daskr_solve`, `daskr_step`, `daskr_get_statistics`,
  `daskr_get_tolerances`, `daskr_set_max_step`, `daskr_set_max_order`, `daskr_destroy`, and
  the functions for messages, status strings and the ABI version (`DASKR_ABI_VERSION = 1`).
  Documented in `c/README.md`, with three examples in `c/example/` and C tests.
- **Shared library** (`-Dbuild_shared=true`): the C ABI only. It exports exactly the functions
  of the header, through a version script (Linux), an exported symbols list (macOS) or a
  module definition file (Windows); the vendored BLAS and the Fortran module procedures stay
  hidden. Fortran programs use the static library.
- **Thread safety.** No `save` variables, no module variables that change, no `common`: any
  number of independent solvers can be used at the same time from different threads. One
  solver is not to be used by two threads at the same time.
- **Status codes** instead of messages printed to the terminal: `daskr_status` (code,
  detail, `ok()`, `message()`) in Fortran, `int` codes with `daskr_message`,
  `daskr_status_string` and `daskr_status_detail` in C. They keep the values of `idid` of
  DASKR; illegal input (`DASKR_ILLEGAL_INPUT`) has a reason code and a text. The library
  never stops the program and does no I/O.
- **Out of memory is a status**, `DASKR_OUT_OF_MEMORY = -20`: every allocation of the
  library is checked, and `initialize` and `start` (in C also `daskr_correct_initial` and
  `daskr_get_tolerances`) return it; `daskr_create` returns `NULL`. Array sizes that overflow
  the default integer are reported the same way.
- **Preconditioners as types that own their data**, for the Krylov method: banded
  (`banded_preconditioner`), incomplete LU (`ilu_preconditioner` with `ilu_options`;
  ILUT and ILUTP) and reaction-based, without and with block-grouping
  (`rbd_preconditioner`, `rbg_preconditioner`). Several of them can exist at the same time
  (before, the reaction-based ones kept their data in module variables). In the C API, the
  banded and the incomplete LU preconditioners are built in (`DASKR_PRECOND_BANDED`,
  `DASKR_PRECOND_ILU`); a user preconditioner is still possible.
- **Build options** of meson: `blas_option` (`auto`, `openblas`, `refblas`), `build_shared`,
  `build_tests`, `build_examples`, `valgrind_tests`. `meson install` installs the library,
  the C header, the Fortran module files and the licenses. The reference BLAS routines
  that the library uses are vendored (`external/`), so that no BLAS library is needed with
  `-Dblas_option=refblas`.
- **Tests.** Reference cases whose data were generated with the original DASKR code
  (`original/`), compared with the counters of steps and evaluations too
  (`DASKR_STRICT=1`); unit tests of the linear solvers, the preconditioners and SPARSKIT;
  tests of the Fortran and the C API, including the layout of the C structures, concurrent use,
  the export lists and allocation failures. Valgrind runs on CI.
- **Documentation**: API documentation generated with FORD, a rewritten `README.md`, and
  `c/README.md`.
- **Continuous integration** on Linux, macOS and Windows with gfortran (12 and 14), also
  with the shared library; flang; Valgrind; coverage.
- `benchmark/`: comparison with SUNDIALS IDA and the original DASKR (optional, meson
  option `build_benchmark`); results in `benchmark/REPORT.md`.

### Changed

- The code is Fortran 2018, free form, lower case, in modules named `daskr` or `daskr_*`;
  no `goto`, labels, `data` statements or messages (`xerrwd`) remain. The solver is
  divided into procedures with descriptive names (`bdf_step`, `ic_solve`, `gmres`, ...); the
  documentation of each says which routine of DASKR it is.
- Examples were ported to the new API (`example_heat`, `example_heat_ilu`, `example_web`,
  `example_web_ilu`), plus C examples. The output of the examples is that of the original
  programs.
- The results of the solver are those of DASKR for the same options: in the strict
  comparison of the reference cases (gfortran, reference BLAS), the counters of steps and
  evaluations are equal and the solution agrees to about 1e-10; with another BLAS, compiler
  or flags, the last bits can differ, and the tests compare within a multiple of the
  tolerances.
- Direct solvers keep using LINPACK (not LAPACK), so that the results stay identical to
  those of DASKR.
- Documentation of the options, from the findings of the benchmark: `constraints` act
  only on the initial values, `nonnegative` during the integration; `DASKR_IC_Y` needs
  a nonsingular dG/dy; `exclude_algebraic` for index 2 and 3 needs suitable absolute
  tolerances for the Newton iteration; `krylov_tolerance` with weak preconditioners.

### Removed

- The legacy interface: the `ddaskr` driver with `info`, `rwork`, `iwork`, `rpar`, `ipar`, the
  `iwloc_*` positions in the work arrays, and the legacy procedures of the
  preconditioners. Use `daskr_solver` (Fortran) or the C API.
- The module variables of the reaction-based preconditioners.

### Fixed

Errors of the first translation of the code, found by the new tests and corrected before
the release: a converged step with non-negativity constraints (`info(10) = 2, 3`) ended in
the failure exit; the array that identifies the algebraic variables of the reaction-based
preconditioner with block-grouping (`rbgpre`) was wrong; the banded LINPACK routines `dgbfa`
and `dgbsl` accessed an array out of bounds for `ml = 0`; a second setup of the
block-grouping preconditioner failed; arguments declared `intent(out)` were read; a call of
`solve` after a failure of the calculation of the initial values continued from steps that
were never set up (it now begins again, as DASKR does). None of these is in DASKR itself.

### Differences from DASKR

- The numerical controls of `daskr_config` use `0` for "let the solver choose": the values
  that DASKR documents as defaults are the same, but an explicit value of `0` cannot be
  expressed (for example `h0`, the Krylov dimension and the initial-condition controls).
- A recoverable failure of `res` inside the setup of a built-in preconditioner is reported
  as a failure of the preconditioner (`DASKR_PRECONDITIONER_FAILED`, -5), where DASKR gives
  -10.
- A maximum order lowered on a continuation below the current order is refused
  (`set_max_order`); in DASKR (`iwork(3)`) the order could then grow beyond the columns of
  the history array, out of bounds.
- The code -20 (out of memory) is new; DASKR has no such status.
- The checks of the input are in a different order, so that for input with several errors
  the reported reason can differ.

[Unreleased]: https://github.com/HugoMVale/daskr/compare/v0.4.0...HEAD
[0.4.0]: https://github.com/HugoMVale/daskr/releases/tag/v0.4.0
[0.3.0]: https://github.com/HugoMVale/daskr/releases/tag/v0.3.0
[0.2.0]: https://github.com/HugoMVale/daskr/releases/tag/v0.2.0
