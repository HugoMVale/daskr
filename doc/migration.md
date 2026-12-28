---
title: Migration
---

How to change a program that uses an older version, or the original DASKR (Fortran 77).

## Behavior that has changed since 0.3.0

- With `nonnegative`, `solve` and `step` return zero instead of small negative components.
- `set_max_order` (in C, `daskr_set_max_order`) never accepts an order above the `max_order` given to
  `initialize`. With a direct solver, it accepted 3 even if `max_order` was 1 or 2. To raise the
  order later, give the highest one to `initialize`, and lower it with `set_max_order` after `start`.
- `banded_preconditioner` and `ilu_preconditioner` calculate the matrix with other increments of the
  finite differences. The numbers of steps and iterations change, and the solution within the tolerances.
- `ilu_preconditioner` has other default values: `lfil = 0` means `(lenpfac + lenplufac)/2`, `tolilut` is
  0.001 and `row_norm` is true. They were 0 (only the diagonal), 0 and false.
- Fortran: the arguments of `rblock`, for `rbd_preconditioner` and `rbg_preconditioner`, are
  `rblock(ns, t, jx, jy, uxy, rxy, ierr, data)`. `ns` and `ierr` are new; leave `ierr` for success.
- Fortran: a `daskr_solver` cannot be copied. After `b = a`, the calls of `b` return the reason
  `DASKR_ILLEGAL_COPY`, until `initialize`. Replace a function that returns a solver,
  `solver = new_solver()`, by a subroutine with an `intent(inout)` argument, `call new_solver(solver)`.

## From 0.3.0, in C

`DASKR_ABI_VERSION` is 3: compile the program again.

| 0.3.0 | Now |
| ----- | --- |
| `daskr_krylov_options_defaults(&options)` | `daskr_krylov_options_defaults(&options, sizeof options)` |
| `daskr_ilu_options_defaults(&options)` | `daskr_ilu_options_defaults(&options, sizeof options)` |
| `DASKR_ILLEGAL_PRECONDITIONER = 53` | `DASKR_ILLEGAL_PRECONDITIONER = 47`, as in Fortran |
| `daskr_custom_dense_solver` | `daskr_user_dense_solver` |
| `daskr_custom_banded_solver` | `daskr_user_banded_solver` |
| `daskr_sparse_solver` | `daskr_user_sparse_solver` |
| `daskr_matrix_functions` | `daskr_user_matrix_functions` |
| `daskr_sparse_solver_functions` | `daskr_user_sparse_functions` |
| `daskr_user_solver_functions f = {0};`, and the other tables of functions | the same, and `f.size = sizeof f;` |

`daskr_krylov_options` and `daskr_ilu_options` have the new first member `size`, as `daskr_config`. A
program that sets their members without calling the function for the default values is refused, with
the reason `DASKR_ILLEGAL_SIZE`. So is a table of functions without its `size`.

## Behavior that has changed since 0.2.0

- After a failure of the integration, `solve` and `step` are refused until the next `start`. The
  exceptions are `DASKR_TOO_MANY_STEPS` and `DASKR_TOO_MUCH_ACCURACY`: call again.
- A NaN or an infinite number in the options, the initial values or `tout` is illegal input.
- With the Krylov method, results change by rounding errors, and the numbers of steps and
  iterations can differ. With the direct methods, nothing changes.

The [changelog](https://github.com/HugoMVale/daskr/blob/main/CHANGELOG.md) has the complete list.

## From 0.2.0, in Fortran

The procedures of the problem and the linear solver are now arguments of `initialize`. The
linear solver and its preconditioner are objects, with their own options.

```fortran
! 0.2.0
callbacks%res => my_res
callbacks%jac => my_jac
callbacks%data = c_loc(parameters)
config%linear_solver = DASKR_BANDED
config%ml = 1
config%mu = 1
status = solver%initialize(callbacks, neq, config)

! Now
status = solver%initialize(my_res, neq, config, &
                           linear_solver=banded_solver(1, 1, my_jac), &
                           data=c_loc(parameters))
```

| 0.2.0 | Now |
| ----- | --- |
| type `daskr_callbacks` | arguments of `initialize` |
| `callbacks%res` | first argument |
| `callbacks%roots` | `roots=`, with `nroots=` |
| `callbacks%data` | `data=` |
| `callbacks%jac` | `dense_solver(jac)` or `banded_solver(ml, mu, jac)` |
| `callbacks%psetup`, `callbacks%psolve` | a type that extends `base_preconditioner`, see below |
| `config%linear_solver = DASKR_DENSE` | `linear_solver=dense_solver()`, the default |
| `config%linear_solver = DASKR_BANDED`, `config%ml`, `config%mu` | `linear_solver=banded_solver(ml, mu)` |
| `config%linear_solver = DASKR_KRYLOV` | `linear_solver=krylov_solver(...)` |
| `config%krylov_max_dimension` | `krylov_solver(max_dimension=)` |
| `config%krylov_orthogonalization` | `krylov_solver(orthogonalization=)` |
| `config%krylov_max_restarts` | `krylov_solver(max_restarts=)` |
| `roots(neq, t, y, ydot, nroots, rval, data)` | `roots(neq, t, y, ydot, nroots, rval, ierr, data)` |
| counters of `statistics()`, `integer` | `integer(int64)` |
| `config%krylov_tolerance` | `krylov_solver(tolerance=)` |
| interfaces `psetup_t`, `psolve_t` | the procedures of `base_preconditioner` |

### Preconditioners of the library

They are arguments of `krylov_solver`. The procedures `psetup` and `psolve` that called them are
not needed any more.

| 0.2.0 | Now |
| ----- | --- |
| `banded_preconditioner`: `init(neq, ml, mu, ierr)` | `krylov_solver(banded_preconditioner(ml, mu))` |
| `ilu_preconditioner`: `init(neq, options, ierr)` | `krylov_solver(ilu_preconditioner(options))` |
| `rbd_preconditioner`: `init(mx, my, ns, nsd, ierr)` | `krylov_solver(rbd_preconditioner(mx, my, ns, nsd, rblock))` |
| `rbg_preconditioner`: `init(mx, my, ns, nsd, nxg, nyg, ierr)` | `krylov_solver(rbg_preconditioner(mx, my, ns, nsd, nxg, nyg, rblock))` |
| `rblock(t, jx, jy, uxy, rxy)` | `rblock(ns, t, jx, jy, uxy, rxy, ierr, data)`, with the error flag and the user data |
| component `nre` | `nre_precond` of `solver%statistics()` |

### Your own preconditioner

`psetup` and `psolve` become the procedures `setup` and `solve` of a type that extends
`base_preconditioner`: see [Use from Fortran](fortran.html). Their arguments are now
components of `system`:

| Argument in 0.2.0 | Now |
| ----------------- | --- |
| `neq`, `t`, `y`, `ydot`, `h`, `cj`, `data` | `system%neq`, `system%t`, ... |
| `savr` | `system%residual` |
| `rwt` | `system%weights` |
| `epslin` | `system%tolerance` |

`ierr` was `0` on entry; now the procedure must always set it.

If your preconditioner uses one of the library, make it a component, and call its procedures with the
same `system`: `call self%rbd%setup(system, ierr)`, instead of the long list of arguments of 0.2.0.
For the reaction-based ones, `factorize` replaces `setup` if you have the reaction terms already:
[[example_web]] shows it.

## From 0.2.0, in C

The changes are the same. Compile the program again.

```c
/* 0.2.0 */
daskr_callbacks cb = {res, jac, NULL, NULL, roots};
config.linear_solver = DASKR_BANDED;
config.ml = 1;
config.mu = 1;
code = daskr_initialize(s, neq, nroots, &cb, data, &config);

/* Now */
daskr_linear_solver *ls = daskr_banded_solver(1, 1, jac);
code = daskr_initialize(s, res, neq, &config, roots, nroots, ls, data);
daskr_linear_solver_destroy(ls);
```

| 0.2.0 | Now |
| ----- | --- |
| `daskr_callbacks` | arguments of `daskr_initialize` |
| `daskr_config_defaults(&config)` | `daskr_config_defaults(&config, sizeof config)` |
| `daskr_get_statistics(s, &stats)` | `daskr_get_statistics(s, &stats, sizeof stats)` |
| `int` counters in `daskr_statistics` | `int64_t` |
| `void roots(...)` | `int roots(...)`: return 0 for success |
| `cb.jac` | `daskr_dense_solver(jac)` or `daskr_banded_solver(ml, mu, jac)` |
| `cb.psetup`, `cb.psolve` | `daskr_user_preconditioner(&functions, data)`, with a `daskr_user_preconditioner_functions` (set its `size`) |
| `config.linear_solver = DASKR_DENSE` | `daskr_dense_solver(NULL)`, or `NULL` |
| `config.linear_solver = DASKR_BANDED`, `config.ml`, `config.mu` | `daskr_banded_solver(ml, mu, NULL)` |
| `config.linear_solver = DASKR_KRYLOV` | `daskr_krylov_solver(preconditioner, &options)`, after `daskr_krylov_options_defaults(&options, sizeof options)` |
| `config.krylov_*` | members of `daskr_krylov_options`, without the prefix |
| `config.preconditioner = DASKR_PRECOND_USER` | `daskr_user_preconditioner(&functions, data)`, or `NULL` for none |
| `config.preconditioner = DASKR_PRECOND_BANDED`, `config.precond_ml`, `config.precond_mu` | `daskr_banded_preconditioner(ml, mu)` |
| `config.preconditioner = DASKR_PRECOND_ILU` | `daskr_ilu_preconditioner(&options)`, after `daskr_ilu_options_defaults(&options, sizeof options)` |
| `config.precond_ml`, `config.precond_mu`, `config.ilu_*` | members of `daskr_ilu_options`, without the prefix |

The types `daskr_psetup_fn` and `daskr_psolve_fn` are removed. `daskr_linear_solver` and
`daskr_preconditioner` were enumerations; now they are the types of the objects.

The functions of a preconditioner receive a `daskr_newton_system`, with the members that the
table for Fortran lists: see
[Use from C](c.html#writing-a-preconditioner).

## From 0.2.0, building

The library needs no BLAS. The option `blas_option` of meson is removed, and the programs do
not link a BLAS any more.

## From the original DASKR

The methods are those of DASKR, and the results too (with a Krylov method, up to rounding
errors), but the interface is another one. The arrays
`INFO`, `RWORK` and `IWORK` are replaced by a `daskr_config`, the linear solver, and the
arguments of the methods. The names below are those of Fortran; those of C are the same, with
`daskr_` before the functions.

| DASKR | daskr |
| ----- | ----- |
| `INFO(1) = 0`, first call | `start(t0, y0, ydot0)` |
| `INFO(1) = 1`, continuation | nothing to set: call `solve` or `step` again |
| `INFO(2)`, scalar or vector tolerances | the size of `rtol` and `atol` in `daskr_config` (in C: `ntol`) |
| `INFO(3) = 0`, solution at `TOUT` | `solve` |
| `INFO(3) = 1`, solution after each step | `step` |
| `INFO(4)`, `RWORK(1) = TSTOP` | argument `tstop` of `solve`, `step` and `correct_initial` |
| `INFO(5)`, routine `JAC` | argument `jac` of `dense_solver` or `banded_solver` |
| `INFO(6)`, `IWORK(1) = ML`, `IWORK(2) = MU` | `banded_solver(ml, mu)` |
| `INFO(7)`, `RWORK(2) = HMAX` | `hmax` |
| `INFO(8)`, `RWORK(3) = H0` | `h0` |
| `INFO(9)`, `IWORK(3) = MAXORD` | `max_order` |
| `INFO(10) = 1` or `3`, constraints in `IWORK` | `constraints` |
| `INFO(10) = 2` or `3` | `nonnegative` |
| `INFO(11) = 1`, `ID` in `IWORK` | `initial_conditions = DASKR_IC_ALGEBRAIC`, `algebraic`: `.true.` for `ID = -1`, `.false.` for `ID = 1` |
| `INFO(11) = 2` | `initial_conditions = DASKR_IC_Y` |
| `INFO(12) = 1` | `krylov_solver(...)` |
| `INFO(13)`, `MAXL`, `KMP`, `NRMAX`, `EPLI` | `max_dimension`, `orthogonalization`, `max_restarts`, `tolerance` of `krylov_solver` |
| `INFO(14) = 1` | `correct_initial` |
| `INFO(15)`, routines `JAC` and `PSOL` | a type that extends `base_preconditioner`: `setup` and `solve` |
| `DBANJA`, `DBANPS` | `krylov_solver(banded_preconditioner(ml, mu))` |
| `DSPSETUP`, `DJACILU`, `DPSOLILU` | `krylov_solver(ilu_preconditioner(options))` |
| `DMSET2`, `DRBDJA`, `DRBDPS` | `krylov_solver(rbd_preconditioner(mx, my, ns, nsd, rblock))` |
| `DGSET2`, `DRBGJA`, `DRBGPS` | `krylov_solver(rbg_preconditioner(mx, my, ns, nsd, nxg, nyg, rblock))` |
| `INFO(16)` | `exclude_algebraic`, `algebraic` |
| `INFO(17)`, `MXNIT`, `MXNJ`, `MXNH` | `initial_max_iterations`, `initial_max_jacobians`, `initial_max_h` |
| `INFO(17)`, `LSOFF`, `EPINIT`, `STPTOL` | `initial_line_search` (the opposite), `initial_newton_factor`, `initial_step_tolerance` |
| `INFO(18)`, printing | none: the library prints nothing |
| `RPAR`, `IPAR` | `data` |
| `NRT`, `RT`, `JROOT` | `nroots` and `roots` of `initialize`; `roots` of `solve` and `step` |
| `IDID` | `code` of `daskr_status`, with the same values: see [Status codes](status-codes.html) |
| `IWORK(11)` to `IWORK(16)`, `IWORK(19)` to `IWORK(21)`, `IWORK(36)` | `nst`, `nre`, `nje`, `netf`, `ncfn`, `ncfl`, `nni`, `nli`, `nps`, `nrte` of `statistics()` |
| `RWORK(3)`, `RWORK(4)`, `RWORK(7)` | `h_next`, `tn`, `h_last` of `statistics()` |
| `IWORK(7)`, `IWORK(8)` | `order_next`, `order_last` of `statistics()` |
| `IWORK(17)`, `IWORK(18)`, `LRW`, `LIW`, `IWORK(27)`, `IWORK(28)` | none: the solver allocates its memory |
| `RTOL`, `ATOL` changed between calls | none: call `initialize` with the new values, and `start` |
| your own `DDAWTS` (error weights) | none |

The arguments of the routines, too, are different: `neq` is first and the user data last.

| DASKR | daskr |
| ----- | ----- |
| `RES(T, Y, YPRIME, CJ, DELTA, IRES, RPAR, IPAR)` | `res(neq, t, y, ydot, cj, delta, ierr, data)` |
| `JAC(T, Y, YPRIME, PD, CJ, RPAR, IPAR)` | `jac(neq, t, y, ydot, cj, ldpd, pd, ierr, data)` |
| `RT(NEQ, T, Y, YP, NRT, RVAL, RPAR, IPAR)` | `roots(neq, t, y, ydot, nroots, rval, ierr, data)` |
| `JAC(RES, IRES, NEQ, T, Y, YPRIME, ..., IER, RPAR, IPAR)` of a preconditioner | `setup(self, system, ierr)` |
| `PSOL(NEQ, T, Y, YPRIME, SAVR, ..., B, EPLIN, IER, RPAR, IPAR)` | `solve(self, system, b, ierr)` |

**The error flag of the residual has other signs.** `IRES = -1` (try a smaller step) is now a
positive `ierr`, and `IRES = -2` (stop) a negative one, as in all the procedures of the user.

**So has that of the setup of a preconditioner.** In DASKR, any nonzero `IER` of `JAC` meant: try a
smaller step. Now only a positive `ierr` of `setup` does, and a negative one stops the
integration. `IER` of `PSOL` has kept its signs.

**`TSTOP` after `TOUT`.** If a step reaches `TSTOP` and passes `TOUT`, DASKR returned at `TSTOP`; now
`solve` returns at `tout`, and reaches `tstop` in the next call.

**After a failure, call `start`.** DASKR allowed to go on after some of them.
