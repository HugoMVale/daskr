---
title: Status codes
---

The Fortran methods return a `daskr_status` (`status%code`, `status%detail`,
`status%ok()`, `status%message()`), the C functions an `int` (`daskr_message(s)`,
`daskr_status_string(code)`). The codes are the same, and they are those of `idid` of DASKR:
**a negative code is an error, zero or positive is success.**

| Code (Fortran and C)                 | Value | Meaning |
|--------------------------------------|:-----:|---------|
| `DASKR_SUCCESS`                      |   0   | `initialize`, `start`, `set_*`: done |
| `DASKR_STEP_TAKEN`                   |   1   | `step`: a step was taken, `tout` not reached |
| `DASKR_TSTOP_REACHED`                |   2   | `tstop` was reached |
| `DASKR_TOUT_REACHED`                 |   3   | `tout` was reached |
| `DASKR_INITIAL_CONDITIONS`           |   4   | `correct_initial`: the initial values were computed |
| `DASKR_ROOT_FOUND`                   |   5   | a root was found; call again to go on |
| `DASKR_TOO_MANY_STEPS`               |  -1   | `max_steps` steps taken before `tout`; can be continued |
| `DASKR_TOO_MUCH_ACCURACY`            |  -2   | the tolerances were increased; can be continued |
| `DASKR_ZERO_WEIGHT`                  |  -3   | an error weight became zero |
| `DASKR_PRECONDITIONER_FAILED`        |  -5   | repeated failures of the preconditioner setup |
| `DASKR_ERROR_TEST_FAILED`            |  -6   | repeated failures of the error test |
| `DASKR_CONVERGENCE_FAILED`           |  -7   | repeated failures of the Newton iteration |
| `DASKR_SINGULAR_MATRIX`              |  -8   | the iteration matrix is singular |
| `DASKR_CONVERGENCE_AND_ERROR_TEST_FAILED` | -9 | Newton failures after error test failures |
| `DASKR_CALLBACK_RECOVERABLE`         |  -10  | a callback returned a positive error flag repeatedly |
| `DASKR_CALLBACK_STOP`                |  -11  | a callback, or `setup` of a linear solver or preconditioner, returned a negative error flag |
| `DASKR_INITIAL_CONDITIONS_FAILED`    |  -12  | the calculation of the initial values failed |
| `DASKR_PSOLVE_FAILED`                |  -13  | the iterative linear solver, or its preconditioner (`solve`), returned a negative error flag |
| `DASKR_KRYLOV_FAILED`                |  -14  | the Krylov iteration did not converge, or `solve` of a user-written linear solver returned a positive error flag repeatedly |
| `DASKR_PRECONDITIONER_SPACE`         |  -16  | the ILU preconditioner needs more space: increase `lenpfac` or `lenplufac` (not a value of DASKR) |
| `DASKR_ROOTS_FAILED`                 |  -17  | a root function is a NaN, or returned a positive error flag (not a value of DASKR) |
| `DASKR_OUT_OF_MEMORY`                |  -20  | an allocation failed (see below) |
| `DASKR_ILLEGAL_INPUT`                |  -33  | an argument or option is wrong; `detail` says which |

**After a failure.** After `DASKR_TOO_MANY_STEPS` and `DASKR_TOO_MUCH_ACCURACY`, call `solve` or
`step` again to go on. After any other failure of the integration, the solver refuses the next
calls (`DASKR_ILLEGAL_INPUT`, reason 48) until `start`, with the values from which the
integration should begin again. `statistics` still works. Illegal input changes nothing: correct
the argument and call again. (Only `initialize` is different: after any failure of it, the solver
is not initialized.) In the calculation of the initial values, almost every
failure gives `DASKR_INITIAL_CONDITIONS_FAILED`, also one of a callback. The exceptions are
`DASKR_PRECONDITIONER_SPACE` and `DASKR_ZERO_WEIGHT`.

Running out of memory is a status, not a stop: `initialize` and `start` return
`DASKR_OUT_OF_MEMORY`, and then the solver is not initialized, or not started, but it stays
valid (in C, `daskr_create` returns `NULL`). A size that needs an array of more than
`huge(0)` elements gives the same status. This covers all the arrays whose size depends on the
problem. The compiler itself allocates some blocks of a few bytes (flang without optimization
also temporary arrays in each step); if even these fail, the program can stop.

## Reasons of illegal input

`status%message()` (in C, `daskr_message`) says in words what is wrong. The numbers, for programs
that test them, are in `status%detail` (in C, `daskr_status_detail`; the names are in
[`daskr.h`](https://github.com/HugoMVale/daskr/blob/main/c/include/daskr/daskr.h)):

| Value | Meaning |
|------:|---------|
| 2 | `neq <= 0` |
| 3 | `max_order` is not in 1..5 |
| 6 | some element of `rtol` is negative, infinite or a NaN |
| 7 | some element of `atol` is negative, infinite or a NaN |
| 8 | all elements of `rtol` and `atol` are zero |
| 9 | `tstop` is behind `tout` |
| 10 | `hmax` is negative or a NaN |
| 11 | `tout` is behind `t`, or `h0` has the wrong sign |
| 12 | `h0` is infinite or a NaN |
| 13 | some error weight is not positive at the start of the problem |
| 14 | `tout` is too close to `t` to start the integration |
| 15 | `tstop` is behind the point that the solver has reached internally (`tn` of the statistics), which can be after `t`: give `tstop` from the first call on |
| 17 | `ml` is negative or not smaller than `neq` |
| 18 | `mu` is negative or not smaller than `neq` |
| 19 | `tout = t` (allowed only after a root exactly at `tout`) |
| 20 | `max_dimension` of the Krylov method is not in 1..neq |
| 21 | `orthogonalization` of the Krylov method is not in 1..max_dimension |
| 22 | `max_restarts` of the Krylov method is negative |
| 23 | `tolerance` of the Krylov method, or of an iterative user-written solver, is not in the open interval (0, 1) |
| 24 | `algebraic` is not given, but `initial_conditions` is DASKR_IC_ALGEBRAIC or `exclude_algebraic` is set |
| 25 | a control of the initial conditions (`initial_*`) is illegal |
| 26 | an element of `constraints` is not in -2..2 |
| 27 | the initial `y` violates the constraints |
| 30 | `nroots < 0` |
| 31 | a root function is zero at the start of the integration, and also just after it |
| 40 | the solver was not initialized, or its initialization failed |
| 41 | no integration was started (`start`) |
| 42 | a required procedure is not given |
| 43 | an array has a wrong size (in C: `ntol` is not 1 or `neq`, or `daskr_config_defaults` was not called) |
| 44 | a member of the configuration has an illegal value |
| 45 | the initial conditions can only be corrected before the first step |
| 46 | the linear solver has an illegal option or pattern, or does not fit the problem |
| 47 | the preconditioner has an illegal option, or does not fit the problem (in C: 53) |
| 48 | the last call failed, and the integration cannot go on: call `start` |
| 49 | `t0`, `y0`, `ydot0`, `tout` or `tstop` is a NaN (or infinite, except `tstop`) |
| 50 | the handle is NULL (C) |
| 51 | a required pointer argument, or a required pointer of the configuration, is NULL (C) |
| 52 | a procedure of the problem called the solver that was calling it |
| 53 | an option of the preconditioner is illegal; the message names it (C) |
| 54 | `set_max_order`: the order is below that of the next step, or above the value given to `initialize` |
