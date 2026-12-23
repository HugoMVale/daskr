---
title: Migration
---

How to change a program that uses version 0.2.0, or the original DASKR (Fortran 77). What a
table does not list has not changed.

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
| `config%krylov_tolerance` | `krylov_solver(tolerance=)` |

### Preconditioners of the library

They are arguments of `krylov_solver`. The procedures `psetup` and `psolve` that called them are
not needed any more.

| 0.2.0 | Now |
| ----- | --- |
| `banded_preconditioner`: `init(neq, ml, mu, ierr)` | `krylov_solver(banded_preconditioner(ml, mu))` |
| `ilu_preconditioner`: `init(neq, options, ierr)` | `krylov_solver(ilu_preconditioner(options))` |
| `rbd_preconditioner`: `init(mx, my, ns, nsd, ierr)` | `krylov_solver(rbd_preconditioner(mx, my, ns, nsd, rblock))` |
| `rbg_preconditioner`: `init(mx, my, ns, nsd, nxg, nyg, ierr)` | `krylov_solver(rbg_preconditioner(mx, my, ns, nsd, nxg, nyg, rblock))` |
| `rblock(t, jx, jy, uxy, rxy)` | `rblock(t, jx, jy, uxy, rxy, data)`, with the user data |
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

## From 0.2.0, in C

The changes are the same. `DASKR_ABI_VERSION` is 2: compile the program again.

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
| `cb.jac` | `daskr_dense_solver(jac)` or `daskr_banded_solver(ml, mu, jac)` |
| `cb.psetup`, `cb.psolve` | `daskr_user_preconditioner(&functions, data)`, with a `daskr_user_preconditioner_functions` |
| `config.linear_solver = DASKR_DENSE` | `daskr_dense_solver(NULL)`, or `NULL` |
| `config.linear_solver = DASKR_BANDED`, `config.ml`, `config.mu` | `daskr_banded_solver(ml, mu, NULL)` |
| `config.linear_solver = DASKR_KRYLOV` | `daskr_krylov_solver(preconditioner, &options)` |
| `config.krylov_*` | members of `daskr_krylov_options`, without the prefix |
| `config.preconditioner = DASKR_PRECOND_USER` | `daskr_user_preconditioner(&functions, data)`, or `NULL` for none |
| `config.preconditioner = DASKR_PRECOND_BANDED`, `config.precond_ml`, `config.precond_mu` | `daskr_banded_preconditioner(ml, mu)` |
| `config.preconditioner = DASKR_PRECOND_ILU` | `daskr_ilu_preconditioner(&options)` |
| `config.precond_ml`, `config.precond_mu`, `config.ilu_*` | members of `daskr_ilu_options`, without the prefix |

The functions of a preconditioner receive a `daskr_newton_system`, with the members that the
table for Fortran lists: see
[c/README.md](https://github.com/HugoMVale/daskr/blob/main/c/README.md#writing-a-preconditioner).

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
| `INFO(11) = 1`, `ID` in `IWORK` | `initial_conditions = DASKR_IC_ALGEBRAIC`, `algebraic` |
| `INFO(11) = 2` | `initial_conditions = DASKR_IC_Y` |
| `INFO(12) = 1` | `krylov_solver(...)` |
| `INFO(13)`, `MAXL`, `KMP`, `NRMAX`, `EPLI` | `max_dimension`, `orthogonalization`, `max_restarts`, `tolerance` of `krylov_solver` |
| `INFO(14) = 1` | `correct_initial` |
| `INFO(15)`, routines `JAC` and `PSOL` | a type that extends `base_preconditioner`: `setup` and `solve` |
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

**The error flag of the residual has other signs.** `IRES = -1` (try a smaller step) is now a
positive `ierr`, and `IRES = -2` (stop) a negative one, as in all the procedures of the user.
