# Modernization plan

Goal: a Fortran 2018 library with a modular structure, a clean Fortran API, a clean C API
(the base of future Python bindings, which are out of scope), and no shared state, so that
different solver objects can be used from different threads.

To resume the work, read [Status](#status), then the section of the current wave.

## Status

| Wave | Content                                   | Status      |
|:----:|-------------------------------------------|-------------|
|  0   | Safety net: reference tests, known errors | done        |
|  1   | Complete the translation to free form     | done        |
|  2   | Remove `goto` and messages                | done        |
|  3   | State types instead of `rwork`/`iwork`    | done        |
|  4   | Fortran API                               | done        |
|  5   | C API                                     | done        |
|  6   | Removal of legacy code, docs, release     | in progress |

### Log

Newest first. One entry per finished task, with what the next session needs to know.

- 2026-12-21: review of wave 6 (task 6.6). No bug in the library. Fuzz identical to the state
  before the wave; valgrind clean (gfortran and flang); gfortran 12: 155 ok; FORD 0 warnings.
  Mutations of the solvers: 24, 18 killed by the unit tests (23 by the suite); the stale-matrix
  test of 6.1 had lost the check that `setup` zeroes the matrix (fixed: it now fails without
  the zeroing, dense and banded). Fixed too: `ddwnrm` renamed `weighted_rms_norm`; the license
  of DASKR installed (`LICENSE-DASKR`); docs (reason 53, "holds no memory", lib/lib64).
  Accepted: overlapping work sections of `bfs` and `ysave`/`ydsave` in `daskr_ilupre`, as in
  the old layout. During the wave, at the user's request: tests and examples define their own
  kinds, `use iso_c_binding` without `intrinsic`, the module `daskr` no longer exports `dp`,
  named end statements in AGENTS.md. Not verified: macOS and Windows CI. Wave 6 done.
- 2026-12-21: task 6.5 done: README rewritten for users (meson and fpm, Fortran and C
  examples compiled and run, thread safety, status codes); `CHANGELOG.md` for 0.2.0; version
  0.2.0 in `fpm.toml` and meson; FORD without warnings (links to private entities are
  backticks; `page_dir` removed). CI: `--print-errorlogs`, examples in the shared build, a
  test of the installed package (Linux), and a meson job with flang on Linux
  (`continue-on-error`, unverified). Not verified here: the Windows and macOS shared builds
  and C tests on CI. Also: `check_exports.py` ignores the GCC runtime symbols of macOS
  dylibs (macOS CI), and AGENTS.md asks for named end statements (all comply).
- 2026-12-21: task 6.4 done: every `allocate` in `src/` takes `stat=`; out of memory gives
  `DASKR_OUT_OF_MEMORY = -20` from `initialize` and `start` (and C `correct_initial`,
  `get_tolerances`; Fortran `tolerances` has an optional `status`), and the flags banpre 4,
  ilupre 41, rbdpre 5, rbgpre 7. Sizes are computed in `i8` (new in `daskr_kinds`); one
  over `huge(0)` is out of memory too (before, `neq**2` wrapped from `neq = 46341`). The
  intrinsic assignment of `solver_options` reallocated its arrays: `copy_options` (keep it
  in step if a component is added). Internal `init` routines have an `ierr`. Tests:
  `test_out_of_memory` in test_api, c/test/test_memory.c (`RLIMIT_AS`, Linux and glibc
  only, skipped under valgrind). Left: gfortran's copy-in temporaries for non-contiguous
  actual arguments allocate without a status. Fuzz identical.
- 2026-12-21: task 6.3 done: descriptive names, each with "In DASKR: `NAME`." in its docs:
  `bdf_step`, `bdf_interpolate`; `ic_solve`, `ic_iterate`, `ic_newton`, `ic_line_search`,
  `ic_residual_norm`, `ic_update` (and `call_ic_solve` in daskr_state); `gmres`,
  `gmres_solution` (in-line in `DSPIGM`), `precond_matvec`, `orthogonalize`,
  `hessenberg_qr`, `hessenberg_solve`, now private; `error_weights`, `invert_weights`,
  `check_constraints`, `check_initial_constraints`; `root_check`, `root_locate`;
  `ilu_factorize`, `ilu_reorder`. Fuzz identical.
- 2026-12-21: task 6.1 done: `dmatd`, `dslvd`, `dslvk` and `iwloc_*` removed; the unit
  tests of the direct solver compare with LINPACK called on an independently built matrix,
  those of the Krylov solver with values recorded from `dslvk` at 0ff0059 (bit by bit with
  `DASKR_STRICT=1`). `intermediate_at_start` and `tstop_at_start` removed; the components
  of `direct_solver` are private. `ilu_preconditioner` has separate arrays instead of
  `rwp`/`iwp`; the overlaps of the old layout are kept (saved `y`/`ydot` in `jac`, the
  coordinate format in `plu`/`jlu`/`ju`, the work of `bfs` in `jlu(nnzmx+1:)`). Fuzz
  identical. Not done: `dspigm`, `datv`, `dorth`, `dheqr`, `dhels` are public in
  `daskr_krylov` but used only there (for 6.3).
- 2026-12-21: task 6.2 done: the procedure pointers of `procs_t` (`test/reference_cases.f90`)
  have explicit interfaces that fit the original routines and the adapter; `jac` of DASKR has
  two forms, so there are two solver pointers, `solver` (dense `jac`) and `solver_kry`
  (preconditioner setup), both `ddaskr` in `scripts/make_reference.f90`. `implicit-external
  = false` in `fpm.toml`. The reference data regenerated with the original code: identical.
- 2026-12-21: review of wave 5 (task 5.3). No bug in the C layer. Struct layouts equal in C,
  gfortran and flang; valgrind (gfortran, flang), ASan/UBSan and TSan clean; shared builds
  export exactly the 16 functions; gfortran 12 builds. Fixed: the docs of the ILU
  half-bandwidths (no upper bound, as in `dilupre.f`) and of `ilu_permtol` (checked only
  with ILUTP); the text of reason 24 (no `id` in the APIs); the dead `last_code`; `y`,
  `ydot`, `roots` of `solve`/`step` are `intent(inout)` and unchanged on illegal input
  (documented); the flang configuration of `check.sh` builds the examples. 197 mutations
  of `daskr_capi.f90`: 164 killed, 7 equivalent, 1 only by valgrind, 25 gaps; all gaps
  closed since (layout test `c_layout`, the arguments of the callbacks, `t0 /= 0`, `tstop`
  of `correct_initial`, booleans other than 0/1, ...) and verified killed; the export lists
  of macOS and Windows are checked as text (`export_lists`). Not tested here: the macOS
  and Windows links. Accepted: the C getters store a status only on failure; the shared
  library is the C ABI only (decision of the user), Fortran programs use the static one.
  Also in the wave: explicit `pure`/`impure` everywhere (AGENTS.md), the examples renamed
  `heat_ilu`, `web_ilu` and rewritten without the legacy structure (same output; the old
  `example_web` gave other numbers at `-O3`), user docs without `info`/`iwork`/`rwork`.
- 2026-12-21: review of wave 4 (task 4.6). No difference from the original found beyond
  the accepted ones. Fixed: a call after a failure of the initial condition calculation
  continued from steps that were never set up and returned `tout` reached without a step
  (now it is a first call again, as DASKR with `info(1) = 0`; change of behavior, none in
  the API fuzz); `solve` of the preconditioner types without a successful `setup` read
  outside of the arrays (now `-99`); the names of the bindings of `callback_problem`;
  stale links; the text of `illegal_hmax` (the API refuses only a negative `hmax`).
  Accepted: the order of the checks of `daskr_config` differs from DASKR (`illegal_id`
  before `ml`, `mu`; `hmax` and the tolerances checked in `initialize`), no observable
  effect; after illegal input, `t`, `y`, `ydot` of `solve` are not defined. Valgrind with
  both compilers: no error, no leak. 159 mutations: 98 killed, 7 equivalent, 54 gaps;
  closed since: the leading dimension of the banded Jacobian, a negative `ierr` of
  `psetup`. Open gaps (tests to add): the boundaries of the checks of `daskr_config`
  (`atol` missing, sizes of `constraints`/`algebraic`, negative `linear_solver`,
  `initial_conditions`, `h0`, `kmp`, IC controls), the codes 1, 2, 4, 6, 9, 22 of
  `ilu_check` and the storage lengths with `reorder` and ILUTP, the flags of
  `ilu_preconditioner%setup` (sign of the ILU flags, `-3`, positive `ierr` of `res`,
  the limit `nnzmx`), the `-99` size checks of the four types, `nre` of the banded type,
  the reset of `jroot` and `ic_done` by `start`, a second `correct_initial`, the texts of
  `message()` and the values of a few codes.
- 2026-12-21: task 4.5 done: removed `ddaskr` (`daskr_driver`), `daskr_workspace`,
  `daskr_legacy` (`legacy_problem`), the interfaces `ddaskr_*_t`, the legacy procedures of
  the preconditioners and the module variables of `rbdpre`/`rbgpre`, and
  `test_illegal_input` (its reasons that the API can produce are in `test_api`, with new
  checks for 13, 15 and 31). `ilu_preconditioner%init` checks the options itself
  (`ilu_check`, same codes and lengths as `setup_ilupre`). `test_api` and
  `test_preconditioners` compare with the results that the legacy code wrote just before
  (commit 31546c9, `test/api_expected.txt`, `test/preconditioners_expected.txt`): bit by
  bit with `DASKR_STRICT=1`, otherwise within tolerances (the gfortran release build
  differs in the last bits); the files cannot be written by the current code, so those
  cases must not change. The ILU check of `test_sparskit` uses the type (it no longer sees
  the permutation arrays). The API fuzz (40 000 random cases) gives identical results
  before and after. Left for 6.1: `dmatd`, `dslvd`, `dslvk` and their positions
  `iwloc_*` (only the unit tests use them); `intermediate_at_start` and `tstop_at_start`
  of `solver_options`, which now always equal `intermediate_output` and `use_tstop`; the
  public components of `direct_solver`; the shared layout of `rwp`/`iwp` inside
  `ilu_preconditioner` (not split).
- 2026-12-21: API against the legacy driver with the fuzz harness (40000 random call
  sequences, 34894 run; outside the repository): `correct_initial` gets an optional `tstop`,
  which DASKR checks and uses to bound the step of the IC calculation (`info(4) = 1` with
  `info(14) = 1`); `test_api` compares it. After that, all cases are identical except
  for inputs that the API cannot express (0 means the default: `h0`, `maxl`, `kmp`, the IC
  controls; `id` other than ±1) and three side effects of the legacy workspace, accepted:
  after `idid = 4` with `info(8) = 1` the next first call reads the step of the IC
  calculation back from `rwork(3)` as `h0` (the API keeps `h0`, as the one-call path does);
  `jroot` keeps old values when `idid /= 5`; `rwork(7)` and `iwork(8)` keep the values of the
  previous integration when the IC calculation of a new first call fails.
- 2026-12-21: task 4.3a done: `test_reference` runs the reference cases through the new API
  (`test/reference_adapter.f90`: the calling sequences of `procs_t`, implemented with
  `daskr_solver` and the preconditioner types; no legacy code). All cases pass at the strict
  level, with the same data, except 13 cases that test `lrw`/`liw` one below the minimum
  (no work arrays in the API; listed in the test). Not compared: `iwork(17:18)`,
  `iwork(32:35)`, `rwork(14:15)`. 5 new cases close the gaps of the mutation tests of 3.6
  (`fd_del_dense`, `fd_del_band`, `nl_ires2_old`, `nl_psol_old`, `expo_tstop_dist_inter`),
  and `test_direct_solver` checks a Jacobian that writes only its nonzero entries; the
  orchestrator regenerated all the data with the original code: identical. Still not
  killed: `h*ydot` dropped in the second loop of the banded finite differences. Difference
  of the API: a recoverable failure of `res` inside `psetup` can only be reported as a
  failure of the preconditioner (`DASKR_PRECONDITIONER_FAILED`, -5), where DASKR gives -10.
- 2026-12-21: task 4.4 done: `example_webilu`, the food web with the ILU preconditioner
  (`dwebilu.f` of the original), with the new API. Its solution file is identical byte by
  byte to that of the original program, and so are the numbers of its report.
- 2026-12-21: task 4.3b done: examples `heat`, `heatilu`, `web` and the tests `krdem1`,
  `krdem2`, `interleaved`, `continue_before_step` use the new API; same numbers. Found by it
  and fixed: after `correct_initial`, the next `solve` computed the initial values again
  (DASKR documents `info(11) = 0` after `idid = 4`; `test_api` now does so on the legacy
  side); `banded_preconditioner` counts its calls of `res` (`nre`), as the ILU one does.
  Noted for later: `correct_initial` does not return `t`; scalar tolerances need
  one-element arrays; `ilu_preconditioner%solve` needs `rwt`, the others do not.
- 2026-12-21: task 4.1b done: `daskr_solver` and `daskr_config` (module `daskr_api`, file
  `src/daskr_api.f90`: a module cannot have the name of a type it contains); the statistics
  are `daskr_statistics` (module `daskr_stats`). `solver_state%configure` sets up the linear
  solvers and `maxord` from `solver_options`, for both APIs, so those fields are no longer
  dead; `phi_columns`, `krylov_defaults`, `ic_defaults`, `default_stptol` are shared with the
  driver. `test_api` compares the new API with the legacy driver bit by bit for all the
  options. Choices: `ok()` is `code >= 0`, with `DASKR_SUCCESS = 0` for `initialize`, `start`
  and `set_*`; `correct_initial(tout, y, ydot)` returns the corrected values; after it, the
  next call is a first call again (as DASKR, which keeps `info(1) = 0` after `idid = 4`);
  `start` resets the tolerances and the changes of `set_*`; `set_max_order` refuses an
  order below the order of the next step (see the known errors). Legacy results identical
  bit by bit (reference cases, 40 000 random cases, failure paths).
- 2026-12-21: task 4.2 done: `banded_preconditioner`, `ilu_preconditioner` (options
  `ilu_options`), `rbd_preconditioner`, `rbg_preconditioner` (reaction routine `rblock_t`),
  with `init`, `setup`, `solve`; no module variables. The kernels are private procedures
  shared with the legacy procedures. Error flags of `setup`: the `ierr` of `res` unchanged;
  `> 0` singular or recoverable ILU failure; `< 0` storage overflow of ILU (stop); `-99`
  not initialized or wrong size. `ilu_preconditioner` keeps the overlapping layout of
  `rwp`/`iwp` of the legacy code (to split in 4.5).
- 2026-12-21: task 4.1a done: callbacks (`res_t`, ..., `daskr_callbacks`, `callback_problem`),
  `daskr_status` and the codes `DASKR_*`. Renamed: the legacy interfaces `ddaskr_*_t`, the
  interfaces of `dae_problem` `dae_*_t`, the internal options `solver_options`. The Jacobian
  binding has `ires`, set only by the new API.
- 2026-12-21: review of wave 3 (task 3.6): no difference from the original found, other than
  the documented ones. Fixed: a continuation that starts the steps anew before the first step
  (change of 2026-12-21 below) now rescales `phi(:, 2)` if `h` changed since the first call
  (`hmax`, `tstop`): change of behavior, in 4 of 40 000 random cases, all after a call that
  computed only the initial conditions; `test_continue_before_step` checks it, and that the
  result does not depend on `iwork(7)` before the first call. Accepted: the fields `banded`,
  `analytic_jacobian`, `ml`, `mu`, `max_order`, `maxl`, `kmp`, `nrmax`, `has_psetup` of
  `solver_options` are filled but not read (the solvers are set up from `iwork`; task 4.1b
  sets them up from the options); `iwork(30)` is set only on the first call (the original
  sets it on every call from `SAVE` variables; it matters only if the caller overwrites
  it); the copies of the state cost up to `neq**2` per call until 4.5. 124 mutations: 95
  killed, 23 equivalent, 6 gaps; the gaps `dr_k_init` is closed, the others (zeroing before
  a user Jacobian, `h*ydot` in the finite-difference increment, the retry after an
  unrecoverable failure, the roundoff test of `tstop` in a continuation) get tests in 4.3.
- 2026-12-21: task 3.5 done, in one commit: `daskr_config` and `solver_state`
  (`daskr_state`) own the state of an integration; `solver_state%run` holds the logic that was
  in the driver. The driver now only translates: `load_state` from `info`/`rwork`/`iwork`,
  `state%run`, `store_state` back, then `reject_input`. `config%tolerance_kind` keeps the
  value of `info(2)`, because the weights use vectors if it is not 0 but the accuracy test
  only if it is 1 (an illegal `info(2)` on a continuation). `intermediate_at_start` and
  `tstop_at_start` keep the tests of `info(3) == 1` and `info(4) == 1` that the original mixes
  with `/= 0`. Kernel interfaces: `ddasic`, `ddasin` and `dnsin` take `mxnit`, `mxnj`, `mxnh`
  and `lsoff` instead of `iwm`; `vt` of `ddstp` is optional; the direct initial condition
  works on `phi(:, 3:4)`. Results identical bit by bit (reference cases, 40 000 random cases,
  failure paths); valgrind clean with both compilers.
- 2026-12-21: task 3.4 done: `bdf_state` (`daskr_bdf`), `newton_state` (`daskr_nonlinear`) and
  `root_state` (`daskr_roots`). `ddstp`, `nonlinear_solve`, `newton_iterate`, `drchek` and
  `droots` take them instead of pieces of `rwork`/`iwork`. `rwork`/`iwork` still own the state:
  the driver copies the types in and out around each `ddstp` and `drchek` (`load_*`/`store_*`);
  task 3.5 moves the copies to the start and end of a call. `nonlinear_solve` takes `phi`,
  `gamma` and `cj` as arrays, because `daskr_bdf` uses `daskr_nonlinear`. The state of `droots`
  (`alpha`, `x2`, `imax`, `last`) is reset on each call of `drchek`, as before. Results identical
  to the previous commit bit by bit (reference cases, 40 000 random cases, failure paths).
- 2026-12-21: change of behavior, found in task 3.4: a continuation (`info(1) = 1`) before
  the first step, with the order still `k = 0`, now starts the steps as on the first call
  (`jstart = 0` in `take_step`), and a first call sets `iwork(7) = 0`. DASKR documents this
  continuation after `idid = -2` on the first call, but then integrates with `k = 0`, reading
  `sigma(0)`, `phi(:, 0)`, ... outside of the arrays of the step (inside `rwork`, so without a
  crash); with the separate arrays of `bdf_state` it would corrupt memory. Also reached after
  `idid = 4` or a failure before the first step, if the caller continues against the
  documentation. Test: `test_continue_before_step`. In the random programs, 5050 of 40 000 cases
  change, all at or after a call with this condition; the reference cases do not change.
- 2026-12-21: tasks 3.3a and 3.3b done, in one commit: one Newton iteration
  (`nonlinear_solve`, `newton_iterate`) and one initial condition calculation (`ddasin`, `dnsin`,
  `dlinsin`, `dfnrmin`), on `solver%setup`, `solve` and `precondition`; the direct/Krylov
  differences of the original are kept, decided by `solver%iterative` or `solver%has_setup`
  (listed in the comments). The driver builds the solver on each call and copies the matrix, the
  pivots and `cjold` (`cj_setup`) from and to `rwork`/`iwork`. One commit because each half alone
  differs from the original: after a call that only computes the initial conditions, a caller
  may continue with `info(1) = 1`, and the first step then reuses the matrix of that calculation.
  `dmatd`, `dslvd` and `dslvk` are only used by the unit tests now (to 6.1). The unreachable check
  of `ntype` (`idid = -15`) is gone. The fuzz program had two errors of its own (its Jacobian did
  not follow random changes of `info(6)` and `iwork(1:2)`), and its hash now leaves out the
  scratch arrays of the linear solver in `rwork`; see `keep/fuzz-driver/CHANGES.txt`. Results:
  reference cases bit by bit, 40 000 random cases identical (with the matrix), failure paths
  identical, valgrind and AddressSanitizer clean.
- 2026-12-21: tasks 3.2a and 3.2b done: the abstract `linear_solver` and the types
  `direct_solver` (`daskr_linear_solver`) and `krylov_solver` (`daskr_krylov`), not used yet.
  `setup` counts `nje` itself; the callers set `cj_setup`. The unit tests compare them bit by bit
  with `dmatd`/`dslvd` and `dslvk`. The work array of `dslvk` has two overlaps that the separate
  arrays remove: `datv` writes column `maxl + 1` of `v` (in `rwm`, the start of `r`), and `dspigm`
  uses `wk` also if `kmp = maxl` (in `rwm`, length 0, followed by `dl`). So `v(neq, maxl + 1)`
  and `wk(neq)`. The function for the Newton tolerance is left to 3.3a.
- 2026-12-20: task 3.1 done. All internal procedures take `problem` (`class(dae_problem)`) and
  `stats` (`daskr_statistics`) instead of the callbacks, `rpar`, `ipar`, `rwp`, `iwp` and the
  counters in `iwork`. Abstract interfaces `nls_t` and `nlsic_t` in `daskr_nonlinear`. The driver
  builds a `legacy_problem` in `run_call` (its work arrays have `target`; `ddaskr` cannot, because
  the tests call it through an implicit interface), and copies the counters from and to `iwork`
  around each call. Results identical bit by bit: 131 reference cases, 40 000 random cases;
  valgrind clean with gfortran and flang.
- 2026-12-20: design of wave 3 approved by the maintainer, with the name `solver_state` (module
  `daskr_state`) instead of `integrator`. The legacy driver goes at the end of wave 4 (4.5), not 6.
- 2026-12-20: independent review of wave 2: no errors in the new control flow. Corrected: writes
  beyond the end of work arrays with `lrw < 60` or `liw < 40`; four expressions that differed from
  the original in the last bit. The 131 reference cases are now equal to the original bit by bit
  (gfortran -O0, reference BLAS); keep this in wave 3, as far as possible. The tests detect all 35
  relevant errors, of 169 inserted, that they did not detect before. Known difference: if `t`, `tout`
  or `h` is NaN, the stop tests of the driver take the other branch than the original. For wave 3,
  formal aliasing that the state types must remove: `wt`/`vt` in `ddstp` if `info(16) = 0`; `r` and
  `dl` with `v` and `wk` in `dspigm`; `yic`, `ypic`, `pwk` with `wm` in the Krylov `ddasic`.
- 2026-12-20: tasks 2.1 to 2.4 done: no `goto`, message or `error stop` is left in `src/`. Results
  identical bit by bit to those before the wave: all reference cases, and two programs with random
  problems, options, failures and illegal input (40 000 and 10 000 cases), except the code in
  `iwork(31)`. `test_illegal_input` triggers all codes. Still open for wave 3: the argument lists of
  `nls`/`nlsic`, with their dummy and unused arguments, and `jstart`. For wave 4: programs need the
  codes of `daskr_status_codes` from the module `daskr`. Behavior of the original that remains: to
  continue with `info(1) = 1` after a failure in the first call, or after `idid = 4`, uses
  uninitialized state (`k = 0`); the new API must make this impossible.
- 2026-12-20: independent review of wave 1: one difference from the original, corrected. `ncphi`
  (number of columns of `phi`) was recomputed on continuation calls, so that lowering `iwork(3)`
  between calls moved the data in `rwork`. It is now kept in `iwork(39)`; `lenid` follows from
  `iwork(30)`. Two new cases (111 in total) detect the error. For wave 4: the maximum order must
  be fixed by `start`, because a value below the current order violates array bounds, also in
  the original. For wave 3: compute the array lengths without integer overflow (`neq**2` for
  `neq > 46340`), and check `lrw` before the first write to `rwork`; both as in the original.
  For wave 6: the shared library exports the symbols of the vendored BLAS (`link_whole`). Not
  tested: Windows, macOS, and the gfortran versions of the CI other than 15.
- 2026-12-20: tasks 1.3 and 1.5 done: all procedures are in modules, and the code is compiled with
  `-std=f2018`. The explicit interfaces revealed no mismatched arguments in the solver. The
  statements are unchanged (compared automatically). `implicit-external` stays true in `fpm.toml`
  until wave 3 (`nls`, `nlsic`). Run the tests also with valgrind before each merge: it found an
  error in `test_sparskit` that `scripts/check.sh` did not.
- 2026-12-20: task 0.5 done: 109 reference cases. They detect all the errors inserted before,
  except those that are equivalent to the original code (`hmax` on continuation, type 2 constraints,
  `kdiff == 1`), or that only matter at thresholds that no reasonable case reaches (`dorth`
  reorthogonalization, `rate > 0.9` in `dnsk`, `slpi` in `dlinsd`, `rho < rnorm` in `dspigm`):
  be careful when changing those lines.
- 2026-12-20: tasks 1.1 and 1.2 done: no `save` is left in the solver. `lid`, `lenid` and `nonneg`
  are in `iwork(38:40)` (later changed, see the review of wave 1). `test_interleaved` fails with the old driver. The driver has local copies
  of the index constants, and `external` arguments, because it cannot use a module with its own
  name; task 1.3 removes them. `d1mach` is no longer used.
- 2026-12-20: task 1.4 done: `daskr_sparskit` replaces `dsparskit.f`; bitwise identical to the old
  code on 20000 random matrices. Scaling is now done in place. The only I/O is `prtmt`, for
  `jacout = 1` (to decide in 2.3). Open: `example_heatilu` with `jacout = 1` writes to `fort.N`
  instead of `Heat_Test_Matrix.dat`, because `ipar(29)` is not the unit that it opens.
- 2026-12-20: independent review of wave 0: corrections confirmed. Of 36 errors inserted on purpose,
  the tests missed 16: in `hmax`, constraint types other than 1, GMRES with `kmp < maxl`,
  non-negativity with Krylov, `tstop` near the start, and the line search. Cases for them are
  added in parallel with wave 1 (task 0.5).
- 2026-12-20: reference tests done (63 cases; `scripts/check.sh` takes less than a minute), and all
  known errors corrected, except those assigned to later waves. To add a case: edit
  `test/reference_cases.f90`, then run `scripts/make_reference.sh`. Strict comparison also passes
  with flang and the reference BLAS, but not with OpenBLAS. Not reproducible, so not tested:
  continuation after `idid = -2`. All checks pass, also valgrind and fpm.
- 2026-12-20: plan approved by the maintainer, including the draft of the API and the removal of
  the legacy interface at the end. Still open: LAPACK instead of LINPACK (6.2).
- 2026-12-20: audit of the Krylov path done; no errors in the logic. For wave 3: in `ddasic` with
  Krylov methods, `yic`, `ypic` and `pwk` overlap the Krylov basis in `rwm`, and in `dslvk`, `wk`
  and `dl` overlap if `kmp = maxl`; both are safe only because of the order of use.
- 2026-12-20: audit of the direct path done; no errors in the logic other than that of `dnedd`.
  `daskr.f` and `daux.f` are identical to the original, except for the name of the driver. For
  wave 1: the driver passes the same storage twice (`savr`/`delta` for direct methods, `vt`/`wt`
  if `info(16) = 0`, `ypic`/`pwk` in `ddasic`); unused so far, but not valid with `intent(out)`.
- 2026-12-20: audit of the preconditioners and LINPACK done; see the known errors. Not an error:
  `heatilu` prints 423 residual evaluations and the original example 351, because the latter uses
  the variable `MBAND` without setting it. For task 1.4: of `dsparskit.f`, `daskr_ilupre` needs
  only `amudia`, `roscal`, `rnrms`, `diamua`, `dvperm`, `lusol`, `coocsr`, `ilut`, `ilutp`,
  `qsplit`, `atob`, `bfs`, `add_lvst`, `rversp`, `dperm`, `rperm`, `cperm`, and `prtmt` (which
  does I/O; only for `jacout = 1`).
- 2026-12-20: plan written. Baseline: the direct path (`krdem1`, `krdem2`) and the Krylov path
  (`heat`, `heatilu`) reproduce the original step and evaluation counts.

### Known errors in the current code

| Where | Error | Status |
|-------|-------|--------|
| `dnedd` (`src/daskr_new.f90`) | With non-negativity constraints (`info(10)=2, 3`), a converged step falls through to the failure exit; the original has `GO TO 390`. The integration fails at the first step. | fixed |
| `dnsid`, `dlinsd`, `ddasid`, `ddasik` | `icnstr` is input, but declared `intent(out)`. | fixed |
| `ddstp`, `dnedd`, `dnsd`, `dmatd` | Arguments that keep their value between calls, or on some paths, are declared `intent(out)`: `alpha`, `beta`, `gama`, `sigma`, `cjold`, `hold`, `s`, `jcalc` (`ddstp`); `idid`, `cjold`, `s`, `jcalc` (`dnedd`); `ires` (`dnsd`, `dmatd`). It works with gfortran, but is undefined behavior. | fixed |
| `dnedk`, `dnsk`, `dlinsk`, `dnsik`, `dspigm`, `dheqr` | As above: `idid`, `cjold`, `s`, `jcalc` (`dnedk`); `s` (`dnsk`); `icnstr` (`dnsik`, `dlinsk`); `savr`, `ires` (`dlinsk`); `ires`, `q` (`dspigm`); `q` (`dheqr`). | fixed |
| `dspigm` | `r` is declared `r(neq)`, but `neq + 1` elements are used if `maxl = neq`. The space exists; visible only with bounds checking. | fixed |
| `rwloc_cj`, `rwloc_cjold` | Values 1 and 2 instead of 5 and 6. Not used yet. | fixed |
| `setup_rbgpre` (`src/daskr_rbgpre.f90`) | `i0 = i0 + mp` is inside the loop over the algebraic variables, instead of after it: the ID array (`lid > 0`) is wrong, unless `ns - nsd = 1`. | fixed |
| `setup_rbgpre` | A second call fails, because the module arrays are already allocated. | fixed |
| `psol_ilupre`, `jreord` (`src/daskr_ilupre.f90`) | Arguments that are written are declared `intent(in)`: `wk`; `jac`, `ja`, `ia`. | fixed |
| `dgbfa`, `dgbsl` (`src/linpack.f90`) | Subscript out of bounds (zero-length access) if `ml = 0`; visible only with bounds checking. | fixed |
| `daskr_rbdpre`, `daskr_rbgpre` | Module variables hold the mesh: one configuration at a time, not thread-safe. | fixed in the types (4.2); the legacy procedures removed (4.5) |
| `ddaskr` (and the original) | A maximum order (`iwork(3)`) lowered on a continuation below the current order `k`: `k` can grow beyond the columns of `phi` (out of bounds). The new API refuses such a value. | removed with the legacy driver (4.5) |
| `daskr`, `droots` | `save` variables carry state between calls: two interleaved integrations corrupt each other. | fixed |
| `example_web` | Output paths are relative to the root of the repository; it fails elsewhere. | fixed |

## Starting point

The code as it was before wave 0:

| File | Content | State |
|------|---------|-------|
| `daskr.f` | Driver, root finding (`drchek`, `droots`), `ddasic`, `dyypnw` | fixed form, 200 `goto` |
| `daskr_new.f90` | Step, nonlinear and linear solvers, initial conditions | free form, external procedures, 73 `goto` |
| `daux.f` | Machine constant, messages (`xerrwd`) | fixed form, global state, I/O |
| `linpack.f90` | `dgefa`, `dgesl`, `dgbfa`, `dgbsl` | good |
| `dsparskit.f` | Subset of SPARSKIT, partly unused | fixed form |
| `daskr_{banpre,ilupre,rbdpre,rbgpre}.f90` | Preconditioners | good, but use `rpar`/`ipar`/`rwp`/`iwp` |

## Target design

### Modules

```
daskr                     public interface: the only module that programs use
daskr_solver              solver object, configuration, result, statistics, stop tests
daskr_problem             abstract interfaces of the callbacks, and the type that holds them
daskr_status_codes        status codes, descriptions, status object
daskr_bdf                 BDF step, error control, interpolation        ddstp ddatrp
daskr_nonlinear           Newton iteration of a step                    dnedd dnsd dnedk dnsk
daskr_initial             consistent initial conditions, line search    ddasic ddasid dnsid dlinsd ...
daskr_roots               root finding                                  drchek droots
daskr_linear_solver       abstract linear solver; dense and banded      dmatd dslvd
daskr_krylov              preconditioned GMRES                          dslvk dspigm datv dorth dheqr dhels
daskr_norms               weights, norm, constraints                    ddawts dinvwt ddwnrm dcnstr dcnst0
daskr_preconditioner      abstract preconditioner
daskr_{banpre,ilupre,rbdpre,rbgpre}   preconditioners
daskr_sparskit, daskr_linpack, daskr_blas_interfaces, daskr_kinds
daskr_capi                C API
```

The key abstraction is the linear solver: `setup` (evaluate and factorize the iteration matrix,
or the preconditioner) and `solve`. With it, the pairs of nearly equal routines for direct and
Krylov methods (`dnedd`/`dnedk`, `dnsd`/`dnsk`, `ddasid`/`ddasik`, `dnsid`/`dnsik`,
`dlinsd`/`dlinsk`) become one each, and the arguments called `dum*` disappear.

### Fortran API (draft)

```fortran
use daskr, only: dp, daskr_solver, daskr_callbacks, daskr_config, daskr_result, &
                 daskr_status, DASKR_ROOT_FOUND

callbacks%res => my_res                       ! required
callbacks%roots => my_roots                   ! optional
config%rtol = [1e-6_dp]                       ! one value, or neq values
config%atol = [1e-8_dp]
status = solver%initialize(callbacks, neq, config=config, nroots=2)

status = solver%start(t0, y0, ydot0)          ! begin a new integration
status = solver%correct_initial(tout1, ...)   ! optional: consistent initial conditions
result = solver%solve(tout)                   ! integrate to tout, a root, or tstop
result = solver%step(tout)                    ! one internal step towards tout
```

All callbacks receive `neq` and a `type(c_ptr), value :: data` instead of `rpar` and `ipar`, and
return `ierr`: `0` success, `> 0` recoverable (the step is retried), `< 0` stop. This keeps the
distinction between `IRES = -1` and `-2` of DASKR.

Each option of DASKR has a place in the new API:

| `INFO` | Meaning | New API |
|:------:|---------|---------|
| 1 | first or continuation call | `start`, then `solve` |
| 2 | scalar or vector tolerances | size of `config%rtol`, `config%atol` |
| 3 | intermediate output | `step` |
| 4 | `tstop` | optional argument `tstop` |
| 5, 15 | Jacobian or preconditioner supplied | `associated(callbacks%jac)`, `associated(callbacks%psetup)` |
| 6, 12 | dense, banded, Krylov | `config%linear_solver`, `config%ml`, `config%mu` |
| 7, 8, 9 | `hmax`, `h0`, maximum order | `config%hmax`, `config%h0`, `config%max_order` |
| 10 | constraints, non-negativity | `config%constraints`, `config%nonnegative` |
| 11, 14, 17 | initial conditions | `correct_initial`, `config%initial_*` |
| 13 | Krylov parameters | `config%krylov_*` |
| 16 | exclude algebraic variables from the error test | `config%exclude_algebraic` |
| 18 | printing | removed: the library does no I/O |

`IDID` becomes a status code: reached `tout`, reached `tstop`, step taken, root found, and one
code per failure. The limit of 500 steps per call becomes `config%max_steps`. The warnings about
poor Krylov performance become statistics in the result.

### C API

As in hompack: opaque handles (`daskr_create`, `daskr_destroy`), a plain configuration structure
with a function that sets the defaults, callbacks with `void *data`, integer status codes,
`daskr_message`, `daskr_abi_version`, and a shared library that exports nothing else.

## Waves

Each wave ends with the library, the tests and the examples working, with gfortran and flang.
Waves are sequential; tasks within a wave with different files can run in parallel.

### Wave 0 — Safety net

The two existing tests did not detect that non-negativity constraints were broken, so no other
work starts before this wave is complete.

- **0.1 Reference tests.** Cases that cover the options of DASKR (table in the next section), run
  through the same code with the original solver, which generates `test/reference/*.txt`, and with
  the library, which must reproduce them. The data does not depend on the API, so it remains
  valid until the end.
- **0.2 Audit.** Compare the already translated routines with `original/`, line by line.
- **0.3 Corrections** of what 0.1 and 0.2 find, each with a case that fails without it.
- **0.4** `scripts/check.sh`: one command that runs all builds and tests, at the same time.

### Wave 1 — Complete the translation

No change of design: the legacy calling sequence remains.

- **1.1** `drchek`, `droots` to `daskr_roots.f90`; the `save` variables of `droots` become
  arguments.
- **1.2** `ddasic`, `dyypnw`, and the driver to free form; its `save` variables go to free
  positions of `iwork`, or are recomputed. `d1mach(4)` becomes `epsilon`.
- **1.3** The external procedures of `daskr_new.f90` become module procedures, split among the
  modules of the target design. The compiler then checks all calls.
- **1.4** Reduce `dsparskit.f` to what `daskr_ilupre` uses, and translate it.
- **1.5** Build without `-std=legacy`, with `implicit-typing = false`.

**Modules at the end of wave 1.** Besides those of the target design: `daskr_workspace` (the
`iwloc_*` and `rwloc_*` constants), `daskr_messages` (`xerrwd`), and `daskr_driver`, which contains
the legacy driver. They disappear in waves 2 to 4. The driver is called `ddaskr`, because a module
and a procedure cannot both be called `daskr`. `jac` and `nls` have two possible interfaces, so
they remain `external` dummy arguments until wave 3.

**Order.** 1.1 with 1.2 (files of external procedures), and 1.4, in parallel; then 1.3 and 1.5.

### Wave 2 — Structured control flow

- **2.1** Remove `goto` from the driver: argument checks, first call, continuation, stop tests.
- **2.2** Remove `goto` from `ddstp` and the nonlinear and Krylov solvers.
- **2.3** Remove the messages (`xerrwd`, `xsetf`, `xsetun`, `ixsav`) and `error stop`.
- **2.4** Small items: integer flags to `logical`, `@todo` notes, unused arguments.

**Decisions.**

- *Illegal input.* The message numbers of the original (1 to 31) become named constants in
  `daskr_status_codes`. `ddaskr` returns `idid = -33` as before, and the code in `iwork(31)`, whose
  former content (`info(18)`, printing) disappears. Without the messages, this is the only way to
  know the cause; wave 4 moves it to the status object.
- *Warnings* about poor Krylov performance are removed; the counters in `iwork` contain the same
  information.
- *`jacout`* (`daskr_ilupre`): writing the Jacobian to a file is removed, with `prtmt`. A nonzero
  `ipar(10)` is an illegal value.
- `info(18)` is ignored (but still checked).
- The argument lists of `nls` and `nlsic` (`dnedd`, `dnedk`, `ddasid`, `ddasik`) do not change in
  this wave: wave 3 replaces them. This includes their unused arguments and `jstart`.

**Work in parallel**, one task per group of files: driver; `ddstp`; the nonlinear, linear, Krylov
and initial condition modules; `daskr_ilupre` with `daskr_sparskit`. `daskr_messages` is deleted
after the merge.

### Wave 3 — State types

Goal: the solver works on derived types. `rwork`, `iwork`, `info`, `rpar` and `ipar` remain only in
the legacy driver. The results stay equal to those of the original bit by bit.

#### Types

```fortran
! daskr_problem: what the solver needs from the user, whatever the form of the callbacks
type, abstract :: dae_problem
   integer :: neq = 0, nroots = 0
contains
   procedure(...), deferred :: residual    ! (t, y, ydot, cj, delta, ires)
   procedure(...), deferred :: jacobian    ! (t, y, ydot, cj, npd, pd)
   procedure(...), deferred :: psetup      ! (t, y, ydot, wt, savr, wk, h, cj, ires, ierr)
   procedure(...), deferred :: psolve      ! (t, y, ydot, savr, wk, cj, wt, b, epslin, ierr)
   procedure(...), deferred :: roots       ! (t, y, ydot, rval)
end type

! daskr_config: options of an integration (INFO and the inputs in RWORK, IWORK)
type :: daskr_config                       ! max_order, hmax, h0, max_steps, constraints(:), ...

! daskr_statistics: the counters
type :: daskr_statistics                   ! nst, nre, nje, netf, ncfn, ncfl, nni, nli, nps, nrte

! daskr_linear_solver
type, abstract :: linear_solver
   logical :: iterative, has_setup         ! Krylov; matrix or preconditioner to set up
   real(dp) :: cj_setup                    ! cj of the last setup (cjold)
contains
   procedure(...), deferred :: setup        ! evaluate and factorize; preconditioner setup
   procedure(...), deferred :: solve        ! Newton step from a residual
   procedure(...), deferred :: precondition ! residual -> scaled residual, for the line search
   procedure(...), deferred :: newton_tolerance
end type
type, extends(linear_solver) :: direct_solver   ! dense or banded: matrix(:), pivots(:), ml, mu
type, extends(linear_solver) :: krylov_solver   ! daskr_krylov: v, hes, q, r, dl, z, maxl, kmp, ...

! daskr_nonlinear
type :: newton_state                       ! s, jcalc, savr(:), delta(:), e(:), tolerances

! daskr_bdf
type :: bdf_state                          ! phi(:,:), psi, alpha, beta, gamma, sigma, cj, h, hold,
                                           ! tn, k, kold, ns, iphase, first_step
! daskr_roots
type :: root_state                         ! r0(:), r1(:), rx(:), t0, tlast, irfnd, jroot(:)

! daskr_state: everything above, the weights, and the logic that is now in the driver
type :: solver_state
   type(daskr_config) :: config
   type(daskr_statistics) :: stats
   type(bdf_state) :: bdf
   type(newton_state) :: newton
   type(root_state) :: roots
   type(direct_solver) :: direct
   type(krylov_solver) :: krylov
   real(dp), allocatable :: wt(:), vt(:)
end type
```

#### Decisions

- **The callbacks are behind `dae_problem`.** `legacy_problem`, in the legacy driver, calls procedures
  with the interfaces of DASKR, and holds pointers to `rpar`, `ipar`, and to the `wp` and `iwp` parts
  of the work arrays. In wave 4, another extension calls the new callbacks, with `c_ptr` data; the
  solver does not change.
- **No polymorphic components.** flang 22 does not free the memory of a `class(...), allocatable`
  component when the object goes out of scope (tested; gfortran does). `solver_state` holds one
  component of each solver, and passes one of them to procedures with a `class(linear_solver)`
  argument. The same rule applies to the public types.
- **Arguments of type-bound procedures** have explicit shape, with their length as argument: gfortran
  rejects an assumed-size array as actual argument of a procedure pointer component.
- **One Newton iteration, one initial condition calculation.** `dnedd`/`dnedk`, `dnsd`/`dnsk`,
  `ddasid`/`ddasik`, `dnsid`/`dnsik`, `dlinsd`/`dlinsk` and `dfnrmd`/`dfnrmk` become one each. Where
  the original treats direct and Krylov methods differently, the difference stays, in the solver type
  if possible, otherwise with a test of `iterative`:
  - factor `2/(1 + cj/cjold)` of the Newton step: direct only;
  - tolerance of the first Newton iteration: `100*uround*norm(y)` (direct), `epli*epscon` (Krylov);
  - `jcalc = 0` and no reset of `s` if there is no preconditioner setup;
  - failure codes: -8 (direct); -5, -13, -14 (Krylov);
  - initial conditions: the direct method evaluates the residual again before a new Jacobian, and
    uses the scaled residual as next Newton step, also its norm including `tscale`; the Krylov
    method has an additional criterion for slow convergence (`fnorm <= 0.1*fnorm0`), treats a failed
    linear solution after two good iterations as recoverable, and can skip the first setup.
- **Aliasing** (see the review of wave 2) disappears: all arrays are separate components. If no
  variable is excluded from the error test, the weights `wt` are passed where `vt` is expected,
  instead of a copy, because the scaling in the Krylov solver changes the last bits of `wt`.
- **The legacy driver** translates `info`, copies the state from `rwork` and `iwork` at the start of a
  call and back at the end, and calls the procedures of `daskr_state`. The documented elements keep their meaning; the
  lengths required do not change. The copies cost up to `neq**2` operations per call with a dense
  matrix. This is acceptable for a temporary layer.
- **Names.** Types have no suffix; `_t` stays for abstract interfaces.

#### Tasks

Each step ends with a library that works; steps 3.1, 3.4 and 3.5 change many files, so they are not
done in parallel with others.

| Task | Content | By | After |
|------|---------|----|-------|
| 3.1 | `dae_problem`, `legacy_problem`, `daskr_statistics`; they replace `res`, `jac`, `psol`, `rt`, `rpar`, `ipar`, `rwp`, `iwp` and the counters in all internal argument lists | orchestrator (interfaces), worker (the rest) | |
| 3.2a | `linear_solver`, `direct_solver`, with unit tests | worker | 3.1 |
| 3.2b | `krylov_solver`, with unit tests | worker, in parallel with 3.2a | 3.1 |
| 3.3a | One Newton iteration (`daskr_nonlinear`) | orchestrator | 3.2 |
| 3.3b | One initial condition calculation (`daskr_initial`) | worker, in parallel with 3.3a | 3.2 |
| 3.4 | `bdf_state`, `root_state` | worker | 3.3 |
| 3.5 | `daskr_config`, `solver_state`; the legacy driver becomes a translation | orchestrator (design), worker | 3.4 |
| 3.6 | Independent review, mutation tests, memory check with both compilers | reviewer | 3.5 |

Checks for each task: `scripts/check.sh`, valgrind, the reference data bit by bit, and the programs
with random problems of wave 2, compared with the code before the wave.

### Wave 4 — Fortran API

Goal: programs use `daskr_solver`; the legacy driver `ddaskr` disappears at the end of the wave.
The results of the new API are equal bit by bit to those of the legacy driver for the same
options. This design refines the draft above; the differences are marked *(changed)*.

#### Types and procedures

```fortran
use daskr, only: dp, daskr_solver, daskr_callbacks, daskr_config, daskr_status, &
                 daskr_statistics, DASKR_DENSE, DASKR_ROOT_FOUND, ...

type(daskr_callbacks) :: cb
cb%res => my_res                ! required
cb%jac => my_jac                ! optional, direct methods
cb%psetup => my_psetup          ! optional, Krylov method
cb%psolve => my_psolve          ! Krylov method: optional, no preconditioning if absent
cb%roots => my_roots            ! required if nroots > 0
cb%data = c_loc(my_data)

config%rtol = [1e-6_dp]         ! required: one value or neq values
config%atol = [1e-8_dp]
config%linear_solver = DASKR_BANDED; config%ml = 2; config%mu = 2

status = solver%initialize(cb, neq, config, nroots=2)   ! checks, allocates
status = solver%start(t0, y0, ydot0)                    ! begin an integration
status = solver%correct_initial(tout1)                  ! optional: initial conditions only
status = solver%solve(tout, t, y, ydot [, tstop] [, roots])  ! to tout, tstop or a root
status = solver%step(tout, t, y, ydot [, tstop] [, roots])   ! one step towards tout
status = solver%set_max_step(hmax); status = solver%set_max_order(maxord)   ! between calls
stats = solver%statistics()     ! counters, step sizes, orders, tn
call solver%tolerances(rtol, atol)   ! current values (DASKR raises them: TOO_MUCH_ACCURACY)
if (.not. status%ok()) print *, trim(status%message())
```

- **Callbacks** *(as the draft, details added)*: `nopass` procedure pointers and `type(c_ptr) :: data`,
  as in hompack. `ierr` is `0` on entry; `> 0` recoverable (the step is retried with a smaller
  size: `ires = -1`, or `ier /= 0` of a preconditioner), `< 0` stop (`ires = -2`).
  ```fortran
  res_t(neq, t, y, ydot, cj, delta, ierr, data)
  jac_t(neq, t, y, ydot, cj, ldpd, pd, ierr, data)   ! pd(ldpd, neq): dense, or the band
                                                     ! storage of LINPACK, ldpd = 2*ml + mu + 1
  psetup_t(neq, t, y, ydot, savr, rwt, h, cj, ierr, data)   ! rwt: reciprocal weights
  psolve_t(neq, t, y, ydot, savr, rwt, cj, epslin, b, ierr, data)   ! b: rhs in, solution out
  roots_t(neq, t, y, ydot, nroots, rval, data)
  ```
  *(changed)* `jac` gets `ierr`, which DASKR does not have; with the legacy driver it stays `0`, so
  nothing changes there. `roots` has none, as in DASKR. No work array `wk` and no `rwp`/`iwp`: the
  data of a preconditioner are in `data`. `y`, `ydot` are `intent(in)` everywhere.
- **The solver owns `y` and `ydot`** *(changed)*: `start` copies them, `solve` and `step` copy the
  result to the arguments. The draft returned a result object; with many output points that is an
  allocation per call, and the arrays would be copied anyway. The roots found (`jroot`) are the
  optional argument `roots(nroots)`.
- **Status** *(as the draft)*: `daskr_status` (`code`, `detail`, `ok()` for `code >= 0`, `message()`
  with a result of fixed length); `DASKR_SUCCESS = 0` for `initialize`, `start` and `set_*`. The codes keep the values of `idid` (`DASKR_STEP_TAKEN = 1` ...
  `DASKR_KRYLOV_FAILED = -14`); illegal input is `DASKR_ILLEGAL_INPUT = -33`, with the reason
  (the codes `illegal_*` of today) in `detail`. New reasons: not initialized, not started, a
  missing callback, a wrong size of an array.
- **Configuration**: the table of the draft; `0` means "default" for the numerical controls, so that
  a configuration with the defaults behaves as DASKR with `info(17) = 0`. `config%id` *(changed)*
  is `logical, allocatable :: algebraic(:)`; `config%constraints(:)` keeps the values `-2..2` of
  `iwork(41:)`; `config%initial_conditions` is `DASKR_IC_NONE`, `DASKR_IC_ALGEBRAIC`
  (`info(11) = 1`) or `DASKR_IC_Y` (`info(11) = 2`). `correct_initial` is a first call with
  `info(14) = 1`; a `solve` after `start` with `initial_conditions /= DASKR_IC_NONE` is a first call
  with `info(14) = 0`. The internal type of wave 3 becomes `solver_options`.
- **Statistics**: `daskr_statistics` (the type of wave 3, public), plus `h_last`, `h_next`, `tn`,
  `order_last`, `order_next` (`rwork(7)`, `rwork(3)`, `rwork(4)`, `iwork(8)`, `iwork(7)`).
- **Preconditioners** *(changed)*: concrete types that own their data (`banded_preconditioner`,
  `ilu_preconditioner`, `rbd_preconditioner`, `rbg_preconditioner`), with `init`, `setup`, `solve`.
  The program calls them from its `psetup` and `psolve`; `setup` takes the `res` and `data` that
  the finite differences need. No abstract type: the solver does not hold them (no polymorphic
  components), so the abstract type would serve nobody.
- **One code for both APIs.** `daskr_solver` holds a `solver_state` and a `callback_problem`
  (extends `dae_problem`); the checks of `config` reuse the codes and the logic of the driver.
  Until 4.5, the two APIs coexist; the legacy interfaces `res_t`, ... are renamed
  `ddaskr_res_t`, ... to free the names.

#### Tasks

| Task | Content | By | After |
|------|---------|----|-------|
| 4.1a | Public interfaces: callbacks, `daskr_status`, `daskr_config`, the skeleton of `daskr_solver`; `callback_problem`; renames; `ierr` of `jac` | orchestrator | |
| 4.1b | `daskr_solver`: checks, life cycle, `solve`/`step`; tests of the life cycle and of the checks | worker | 4.1a |
| 4.2 | Preconditioner types, with unit tests equal bit by bit to the legacy procedures; the module variables of `rbdpre`/`rbgpre` disappear | worker, in parallel with 4.1b | 4.1a |
| 4.3a | `test_reference` through the new API (the same data): a translation of `info`, `iwork` and `rwork` to `daskr_config` in the test; the tests for the gaps of the mutations of 3.6 (see the log) | worker | 4.1b, 4.2 |
| 4.3b | The examples, `krdem1`, `krdem2`, `interleaved` with the new API | worker, in parallel with 4.3a | 4.1b, 4.2 |
| 4.4 | Port the example `webilu`, which was never translated | worker | 4.3b |
| 4.5 | Remove `ddaskr`, `daskr_driver`, `daskr_workspace`, `legacy_problem`, the legacy preconditioner procedures | orchestrator | 4.3, 4.4 |
| 4.6 | Independent review, mutation tests, memory check with both compilers | reviewer | 4.5 |

Checks: as in wave 3. Until 4.5, the programs with random problems call both APIs and compare
them; after 4.5 they compare the new API with the build of 4.4. Fields that the new API does not
have (`lenrw`, `leniw`, the controls of the initial condition calculation that DASKR writes back
to `iwork`/`rwork`) are not compared in 4.3a; the test says so.

### Wave 5 — C API

Goal: C programs, and later the Python bindings (through `ctypes` or `cffi`), use the solver
through a stable C ABI: one header, `c/include/daskr/daskr.h`, and a shared library that exports
only its functions. The C API is a thin layer over `daskr_solver`: same options, same status
codes, same numbers bit by bit.

#### Header

```c
typedef struct daskr_solver daskr_solver;          /* opaque */

/* Callbacks: arrays of length neq unless stated, valid only during the call. Return 0,
   > 0 recoverable (the solver retries with a smaller step), < 0 stop. */
typedef int (*daskr_res_fn)(int neq, double t, const double *y, const double *ydot,
                            double cj, double *delta, void *data);
typedef int (*daskr_jac_fn)(int neq, double t, const double *y, const double *ydot,
                            double cj, int ldpd, double *pd, void *data);
typedef int (*daskr_psetup_fn)(int neq, double t, const double *y, const double *ydot,
                               const double *savr, const double *rwt, double h, double cj,
                               void *data);
typedef int (*daskr_psolve_fn)(int neq, double t, const double *y, const double *ydot,
                               const double *savr, const double *rwt, double cj,
                               double epslin, double *b, void *data);
typedef void (*daskr_roots_fn)(int neq, double t, const double *y, const double *ydot,
                               int nroots, double *rval, void *data);

typedef struct { daskr_res_fn res; daskr_jac_fn jac; daskr_psetup_fn psetup;
                 daskr_psolve_fn psolve; daskr_roots_fn roots; } daskr_callbacks;

typedef struct {                  /* daskr_config_defaults fills it; the solver copies it */
    int ntol; const double *rtol; const double *atol;   /* ntol = 1 or neq; required */
    int linear_solver; int ml, mu;                       /* DASKR_DENSE, _BANDED, _KRYLOV */
    double hmax, h0; int max_order, max_steps;
    int nonnegative; const int *constraints;             /* NULL, or neq values -2..2 */
    int initial_conditions; const int *algebraic;        /* NULL, or neq values 0/1 */
    int exclude_algebraic;
    int initial_max_iterations, initial_max_jacobians, initial_max_h, initial_line_search;
    double initial_newton_factor, initial_step_tolerance;
    int krylov_max_dimension, krylov_orthogonalization, krylov_max_restarts;
    double krylov_tolerance;
    int preconditioner;               /* DASKR_PRECOND_USER, _BANDED, _ILU (Krylov only) */
    int precond_ml, precond_mu;                          /* banded and ILU */
    int ilu_method, ilu_lenpfac, ilu_lenplufac, ilu_lfil, ilu_reorder, ilu_row_norm,
        ilu_norm_type, ilu_scale_columns; double ilu_tolilut, ilu_permtol;
} daskr_config;

typedef struct { int nst, nre, nje, netf, ncfn, ncfl, nni, nli, nps, nrte, nre_precond;
                 double h_last, h_next, tn; int order_last, order_next; } daskr_statistics;

int  daskr_abi_version(void);
daskr_solver *daskr_create(void);                  /* NULL if out of memory */
void daskr_destroy(daskr_solver *s);               /* NULL is ignored */
void daskr_config_defaults(daskr_config *config);
int  daskr_initialize(daskr_solver *s, int neq, int nroots, const daskr_callbacks *cb,
                      void *data, const daskr_config *config);
int  daskr_start(daskr_solver *s, double t0, const double *y0, const double *ydot0);
int  daskr_correct_initial(daskr_solver *s, double tout, const double *tstop,
                           double *y, double *ydot);        /* tstop, y, ydot may be NULL */
int  daskr_solve(daskr_solver *s, double tout, const double *tstop, double *t, double *y,
                 double *ydot, int *roots);                 /* roots: NULL if nroots = 0 */
int  daskr_step(...same as daskr_solve...);
int  daskr_set_max_step(daskr_solver *s, double hmax);
int  daskr_set_max_order(daskr_solver *s, int max_order);
int  daskr_get_statistics(const daskr_solver *s, daskr_statistics *stats);
int  daskr_get_tolerances(const daskr_solver *s, double *rtol, double *atol);  /* ntol */
int  daskr_status_detail(const daskr_solver *s);   /* reason of the last DASKR_ILLEGAL_INPUT */
const char *daskr_message(const daskr_solver *s);  /* text of the last status; static if NULL */
const char *daskr_status_string(int code);         /* short name of a code, static */
```

#### Decisions

- **Same codes as Fortran.** The enumeration `daskr_status_code` has the values of `DASKR_*`
  (the values of `idid`); `daskr_status_detail` gives the reason `illegal_*` of an illegal input,
  as `enum daskr_illegal_reason`. C adds reasons from 50: a null handle (50), a null required
  pointer (51: `rtol`, `y0`, ...), a call of the solver from one of its own callbacks (52), an
  illegal option of the built-in preconditioner (53; the message names it). A null
  `algebraic` where it is needed is reason 24, as in Fortran.
- **Arrays.** Indices from 0, matrices column-major: dense `pd[i + j*ldpd]`, banded
  `pd[(i - j + ml + mu) + j*ldpd]` (LINPACK band storage, the first `ml` rows are work space).
  Booleans are `int` (0 or 1). Pointer members of the configuration are copied by
  `daskr_initialize`; the caller can release them afterwards.
- **Built-in preconditioners.** The C program cannot hold a Fortran preconditioner type, so the
  configuration can choose one: `DASKR_PRECOND_BANDED` or `DASKR_PRECOND_ILU`; the handle owns
  the object and connects it to the Krylov method itself (then `psetup` and `psolve` must be
  NULL). `DASKR_PRECOND_USER` uses the callbacks, if any. The reaction-based preconditioners
  (`rbd`, `rbg`) are not offered: they need a Fortran routine for the blocks.
- **No new numerics.** The handle holds a `daskr_solver` and a `callback_problem` whose Fortran
  callbacks call the C pointers; `data` of the Fortran callbacks points to the handle. No module
  variables: two handles can be used at the same time from different threads. The callbacks must
  not call `daskr_*` on the same handle (detected: status `DASKR_ILLEGAL_INPUT`).
- **Roots without status.** `roots_t` has no `ierr` (wave 4); to stop from a root function, a
  binding sets a flag and returns `< 0` from the next `res`.
- **ABI.** `DASKR_ABI_VERSION` in the header and `daskr_abi_version()` change whenever a function,
  a structure or a value changes. The shared library exports only the `daskr_*` functions of
  this header (version script on Linux, export list on macOS, `.def` on Windows), so that the
  vendored BLAS does not clash with another one. Decided after 5.2: the shared library is the C
  ABI only; Fortran programs use the static library (the tests and examples of a shared
  build link the objects of the library).
- **Memory.** Allocation failures in `daskr_create` return NULL; elsewhere the Fortran code
  allocated without `stat` (as the Fortran API) until wave 6; since task 6.4, out of memory
  is the status `DASKR_OUT_OF_MEMORY`.

#### Tasks

| Task | Content | By | After |
|------|---------|----|-------|
| 5.0 ✅ | Tests for the open gaps of the review of wave 4 (see the log) | worker | |
| 5.1a ✅ | `c/include/daskr/daskr.h`, documented; the `bind(C)` interfaces of the callbacks and the `bind(C)` types in `src/daskr_capi.f90` | orchestrator | |
| 5.1b ✅ | `daskr_capi.f90` complete; meson (C, shared library); `test_capi.f90` (the C functions called from Fortran, compared bit by bit with `daskr_solver`); C tests of the life cycle and of the errors | worker | 5.1a |
| 5.1c ✅ | C examples (Robertson dense with a root, heat with Krylov and the banded preconditioner, a problem with ILU), `c/README.md` | worker | 5.1b |
| 5.2 ✅ | Export lists and their check; `c/test/test_threads.c` (several handles in several threads, results equal to one thread), under ThreadSanitizer (`-Db_sanitize=thread`) with gfortran | worker | 5.1b |
| 5.3 ✅ | Independent review, mutation tests of the C layer, valgrind with both compilers | reviewer | 5.1c, 5.2 |

Checks: as in wave 4, plus the C tests in `scripts/check.sh` (they run in the three
configurations), the export check with `build_shared=true`, and the thread test under TSan.

### Wave 6 — Finish

Goal: no legacy structure left in `src/`, the library never stops the program, and a
documented release 0.2.0.

#### Decisions (2026-12-21)

- **LINPACK stays.** LAPACK would change the order of the operations, so the results would no
  longer be identical to the original; the strict reference comparison is the main safety net.
  Typical DAE problems are small or banded. LAPACK can come later as a build option.
- **Out of memory is a status.** Every allocation of the library takes `stat=`. A failure gives
  the new code `DASKR_OUT_OF_MEMORY = -20` (outside the values of `idid`; -15 was an internal
  error of DASKR) from `initialize`, `start`, `correct_initial`, `solve`, `step`, and the
  `init` of the preconditioner types report it with their own error flag. After it, the solver
  is not initialized (from `initialize`) or not started (from the others). The C API returns
  it too. `DASKR_ABI_VERSION` stays 1: no release has been made, so version 1 is the ABI of
  the first release.
- **Descriptive names for the solver internals.** `ddstp`, `ddasic`, `ddasin`, `dnsin`,
  `dlinsin`, `dfnrmin`, `drchek`, `dspigm`, `datv`, ... get names that say what they do; each
  keeps its DASKR name in its documentation, for the comparison with `ddaskr.f`. The vendored
  algorithms keep their names (LINPACK, SPARSKIT, BLAS).
- **Version 0.2.0**, not 1.0.0: the APIs may still change, for example with the Python
  bindings.

#### Tasks

| Task | Content | By | After |
|------|---------|----|-------|
| 6.1 ✅ | Remove unused code: `dmatd`, `dslvd`, `dslvk` and the `iwloc_*` positions (the unit tests use the types instead); `intermediate_at_start` and `tstop_at_start` of `solver_options`; private components of `direct_solver`; separate arrays instead of the shared `rwp`/`iwp` of `ilu_preconditioner` | worker | |
| 6.2 ✅ | Explicit interfaces for the procedure pointers of the reference tests (`procs_t`), so that `implicit-external = false` in `fpm.toml`; the reference data must still be generated by the original code (`scripts/make_reference.sh`) | worker | |
| 6.3 ✅ | Descriptive names for the solver internals (see the decisions) | worker | 6.1 |
| 6.4 ✅ | Out of memory as a status (see the decisions), Fortran and C API, tests (allocation failures forced, for example with a huge `neq` or `krylov_max_dimension`) | worker | 6.3 |
| 6.5 ✅ | Documentation and release: README (Fortran and C use, building), FORD without warnings, `CHANGELOG.md`, version 0.2.0 (`fpm.toml`, meson), CI like that of hompack (C tests and the shared library on Linux, macOS, Windows; flang; valgrind) | worker | 6.4 |
| 6.6 ✅ | Independent review of the wave; API fuzz against the state before the wave | reviewer | 6.5 |

Checks: as in wave 5. 6.1, 6.3 and 6.4 must not change any number: the reference cases bit by
bit, the recorded API results, and the API fuzz identical before and after.

## Reference tests

Each case records, at each return of the solver: `idid`, `t`, `y`, `ydot`, `jroot`, and the
counters of steps, residuals, Jacobians, error test failures, convergence failures, nonlinear and
linear iterations, preconditioner solves and root function evaluations.

Two levels of comparison:

- **default**, for any compiler and BLAS: the solution within a multiple of the tolerances, and
  the same `idid` and roots;
- **strict** (`DASKR_STRICT=1`; gfortran, debug, reference BLAS, like the generator): also equal
  counters, and the solution to about 1e-10. Waves 1 to 3 must keep this level.

## How the work is organized

**Orchestrator** (the main session, Opus): plans, writes the task briefs, reviews each diff, runs
the checks, commits, and updates this file. It makes the decisions on design and numerics.

**Workers** (subagents), by type of task:

| Task | Model |
|------|-------|
| Mechanical: renames, operators, splitting files, build files, CI | Haiku |
| Translation, `goto` removal, tests, audits, C API, documentation | Sonnet |
| Design of types, `ddstp`, merge of the nonlinear solvers, review of numerics | orchestrator |

**Rules**

1. Each task has a brief: goal, files it may change, files to read, checks to run, and what to
   report. Workers know nothing else, so the brief refers to this file and to `AGENTS.md`.
2. At most one worker per file, and one build directory per worker.
3. Workers do not commit. The orchestrator accepts a task only after it has read the diff and run
   the checks itself.
4. One commit per task. A correction of numerics never shares a commit with a refactoring.
5. A task that fails twice returns to the orchestrator, instead of a third attempt.
6. After each task, update the status and the log. A session must be able to stop after any task.
7. At the end of each wave: all checks, and a review of the full diff by an agent that did not
   write it. Then the maintainer decides on the next wave.
