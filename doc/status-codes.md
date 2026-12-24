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
| `DASKR_ROOTS_FAILED`                 |  -17  | a root function is a NaN (not a value of DASKR) |
| `DASKR_OUT_OF_MEMORY`                |  -20  | an allocation failed (see below) |
| `DASKR_ILLEGAL_INPUT`                |  -33  | an argument or option is wrong; `detail` says which |

**After a failure.** After `DASKR_TOO_MANY_STEPS` and `DASKR_TOO_MUCH_ACCURACY`, call `solve` or
`step` again to go on. After any other failure of the integration, the solver refuses the next
calls (`DASKR_ILLEGAL_INPUT`, reason 48) until `start`, with the values from which the
integration should begin again. `statistics` still works. Illegal input changes nothing: correct
the argument and call again. In the calculation of the initial values, every failure gives
`DASKR_INITIAL_CONDITIONS_FAILED`, also one of a callback.

Running out of memory is a status, not a stop: `initialize` and `start` return
`DASKR_OUT_OF_MEMORY`, and then the solver is not initialized, or not started, but it stays
valid (in C, `daskr_create` returns `NULL`). A size that needs an array of more than
`huge(0)` elements gives the same status. This covers all the arrays whose size depends on the
problem. The compiler itself allocates some blocks of a few bytes (flang without optimization
also temporary arrays in each step); if even these fail, the program can stop.
