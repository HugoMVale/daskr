---
title: Use from Fortran
---

A program uses the module `daskr`. It sets the options in a `daskr_config` (only the
tolerances are required), then calls the methods of a `daskr_solver`: `initialize` (gives the
residual `res` of the problem, checks the options, allocates), `start` (the initial point),
`solve` (or `step`) as often as needed, and, optionally, `correct_initial`. Each of them
returns a `daskr_status`. All reals are double precision, `real(real64)` with
`real64` from `iso_fortran_env`; the module `daskr` exports no kind parameter.

```fortran
module decay_problem
   use iso_c_binding, only: c_ptr
   use iso_fortran_env, only: real64
   implicit none
   integer, parameter :: dp = real64
contains
   ! G(t, y, y') = y' + y = 0
   subroutine res(neq, t, y, ydot, cj, delta, ierr, data)
      integer, intent(in) :: neq
      real(dp), intent(in) :: t, y(neq), ydot(neq), cj
      real(dp), intent(out) :: delta(neq)
      integer, intent(inout) :: ierr
      type(c_ptr), value :: data
      delta = ydot + y
   end subroutine res
end module decay_problem

program decay
   use iso_fortran_env, only: real64
   use daskr, only: daskr_config, daskr_solver, daskr_status
   use decay_problem, only: res
   implicit none
   integer, parameter :: dp = real64

   type(daskr_config) :: config
   type(daskr_solver) :: solver
   type(daskr_status) :: status
   real(dp) :: y(1), ydot(1), t

   config%rtol = [1.0e-8_dp]
   config%atol = [1.0e-10_dp]

   status = solver%initialize(res, neq=1, config=config)
   if (.not. status%ok()) error stop trim(status%message())

   y = [1.0_dp]
   ydot = [-1.0_dp]
   status = solver%start(0.0_dp, y, ydot)
   if (.not. status%ok()) error stop trim(status%message())

   status = solver%solve(1.0_dp, t, y, ydot)
   if (.not. status%ok()) error stop trim(status%message())

   print '(a, f4.1, a, f10.6)', 'y(', t, ') = ', y(1)
end program decay
```

The program prints `y( 1.0) =   0.367879`. To compile it with an installed library
([Building and installing](building.html) says how to set the path of `pkg-config`):

```sh
gfortran decay.f90 $(pkg-config --cflags --libs daskr) -o decay
```

More, in the examples: the heat equation with the Krylov method and the banded
preconditioner ([[example_heat]]) or the incomplete LU one ([[example_heat_ilu]]), and the food
web problem with the reaction-based preconditioners ([[example_web]]) or the incomplete LU one
([[example_web_ilu]]). The heat examples also find roots. The tests in
[`test/`](https://github.com/HugoMVale/daskr/tree/main/test) exercise the options. Every type and procedure is documented in these pages: start with [[daskr]].

## Life cycle

1. `initialize(res, neq, config)` gives the problem and the options to the solver, and
   allocates the memory. Calling it again starts over with another problem or other options.
2. `start(t0, y0, ydot0)` begins an integration. The initial values must be consistent:
   `G(t0, y0, ydot0) = 0`. If they are not, see [below](#initial-values). Call it again for
   another integration with the same options.
3. `solve(tout, t, y, ydot)` integrates to `tout`. `step` has the same arguments, but returns
   after each step of the solver (`DASKR_STEP_TAKEN`). To go on, call it again, with a new `tout`
   after `DASKR_TOUT_REACHED`.
4. `statistics()` returns the counters, and `tolerances(rtol, atol)` the tolerances in use.
   `set_max_step(hmax)` and `set_max_order(max_order)` change these two options between calls.

There is nothing to release: the memory goes with the variable.

A solver cannot be copied. After `b = a`, the calls of `b` return `DASKR_ILLEGAL_INPUT` with the
reason `DASKR_ILLEGAL_COPY`, until `initialize`; `a` can go on. So:

- To create a solver in a procedure of your own, use a subroutine with an `intent(inout)` argument,
  not a function that returns the solver.
- To go back to an earlier point, save `t`, `y` and `ydot`, and call `start` with them. The method
  begins again with order 1.
- Do not use `allocate (b, source=a)`. It is not an assignment: there is no error, but both solvers
  share the memory of a C library such as KLU.

**Large `t0`.** Prefer a time that begins near zero. Numbers near `t = 1.7e9` (seconds since 1970) are
2.4e-7 apart: the solver cannot take smaller steps, and the solution cannot be more accurate than its
change in that time. If the tolerances ask for more, the integration ends with
`DASKR_ERROR_TEST_FAILED`.

**`tstop`.** `solve`, `step` and `correct_initial` have the optional argument `tstop`: a point
that the solver must not pass, not even internally. (Without it, the solver usually steps beyond
`tout`, and interpolates.) Use it if the equations change there, or do not exist beyond. `tstop`
must not be before `tout`. Give it from the first call on: without it, the solver can already be
after `tstop` when a later call brings it (illegal input, reason 15). If both are the same, `solve` returns `DASKR_TSTOP_REACHED`; to go on, give
a later `tstop`, or none.

```fortran
status = solver%solve(1.0_dp, t, y, ydot, tstop=1.0_dp)   ! the equations change at t = 1
```

## Errors

Every call returns a `daskr_status`. `status%ok()` is false if the call failed, `status%code`
is one of the constants `DASKR_*` ([list](status-codes.html)), and `status%message()` is a text,
with the reason if an argument or an option is wrong.

After `DASKR_TOO_MANY_STEPS` (more than `max_steps` steps in one call) and
`DASKR_TOO_MUCH_ACCURACY` (the solver has increased the tolerances), call `solve` again to go on:

```fortran
do
   status = solver%solve(tout, t, y, ydot)
   if (status%code /= DASKR_TOO_MANY_STEPS) exit
end do
if (.not. status%ok()) error stop trim(status%message())
```

After any other failure, the solver refuses to go on until the next `start`.

## Procedures of the problem

All of them receive `neq` first and the user data last. The arrays are valid only during the call.

```fortran
subroutine res(neq, t, y, ydot, cj, delta, ierr, data)        ! res_t: delta = G(t, y, ydot)
   integer, intent(in) :: neq
   real(dp), intent(in) :: t, y(neq), ydot(neq), cj
   real(dp), intent(out) :: delta(neq)
   integer, intent(inout) :: ierr
   type(c_ptr), value :: data

subroutine jac(neq, t, y, ydot, cj, ldpd, pd, ierr, data)     ! jac_t: dense or banded matrix
   integer, intent(in) :: neq, ldpd
   real(dp), intent(in) :: t, y(neq), ydot(neq), cj
   real(dp), intent(inout) :: pd(ldpd, neq)
   integer, intent(inout) :: ierr
   type(c_ptr), value :: data

subroutine sparse_jac(neq, t, y, ydot, cj, nnz, values, ierr, data)   ! sparse_jac_t
   integer, intent(in) :: neq, nnz
   real(dp), intent(in) :: t, y(neq), ydot(neq), cj
   real(dp), intent(out) :: values(nnz)
   integer, intent(inout) :: ierr
   type(c_ptr), value :: data

subroutine roots(neq, t, y, ydot, nroots, rval, ierr, data)   ! roots_t: root functions
   integer, intent(in) :: neq, nroots
   real(dp), intent(in) :: t, y(neq), ydot(neq)
   real(dp), intent(out) :: rval(nroots)
   integer, intent(inout) :: ierr
   type(c_ptr), value :: data
```

- **`ierr`** is 0 on entry: leave it for success. Set it to a **positive** value if the
  procedure cannot be evaluated here, for example the logarithm of a negative `y`: the solver
  tries a smaller step. Set it to a **negative** value to stop the integration. In `roots`, a
  positive value stops, too (`DASKR_ROOTS_FAILED`): the step is already accepted.
- **The matrix** is `dG/dy + cj*dG/dydot`. The solver gives `cj`, which is about `1/h`.
- **`cj` in `res`**: most residuals ignore it. It serves to rescale the constraints of a problem of index 2, whose
  matrix is badly conditioned if the steps are small: return `cj*g(y)` instead of `g(y)`. This can save
  some steps. The rows of `jac` then have the same factor, a constant. While the values of
  `DASKR_IC_Y` are calculated, `cj` is 0, and the constraint would vanish: use the factor 1.
- **Dense:** `pd(i, j)` is the derivative of equation `i` with respect to unknown `j`. **Banded**, with
  half-bandwidths `ml` and `mu`: it goes to `pd(i - j + ml + mu + 1, j)`. `pd` is zero on entry: set only
  the nonzero elements. **Sparse:** `values(k)` is the element `k` of the pattern.
- They must not call the solver that is calling them: it returns illegal input.

## Options

The components of `daskr_config`. Only `rtol` and `atol` are required.

| Component | Default | Meaning |
| --------- | ------- | ------- |
| `rtol`, `atol` | | relative and absolute tolerance: arrays of 1 or `neq` elements |
| `hmax`, `h0` | automatic | maximum step size; first step size, with the sign of the direction (at least the distance from `t0` to the next number) |
| `max_order` | 5 | maximum order of the method, 1 to 5 |
| `max_steps` | 500 | maximum number of steps in one call |
| `nonnegative` | `.false.` | no component of the solution may be negative |
| `algebraic` | | `neq` logicals: `.true.` if the derivative of the component does not appear in `G` |
| `exclude_algebraic` | `.false.` | leave them out of the error test (for index 2 and 3) |
| `initial_conditions` | `DASKR_IC_NONE` | calculation of the initial values, see below |
| `constraints` | | signs of the components in that calculation |
| `initial_*` | | controls of that calculation: see [[daskr_config]] |

## Initial values

If only a part of the initial values is known, the solver can compute the others:

- `initial_conditions = DASKR_IC_ALGEBRAIC`: `y` of the algebraic components, and `ydot` of the
  others. It needs `algebraic`.
- `initial_conditions = DASKR_IC_Y`: `y`, from `ydot`. It needs a nonsingular `dG/dy`.

The values given to `start` are then the first guess. The calculation is a part of the first call of
`solve` or `step`. To see its result before, call `correct_initial` first:

```fortran
config%initial_conditions = DASKR_IC_ALGEBRAIC
config%algebraic = [.false., .false., .true.]
! ... initialize, start
status = solver%correct_initial(tout, y, ydot)   ! tout: only the direction
```

## Root functions

The solver can stop where a function of the solution is zero. This one is zero where `y(1) = 0.5`:

```fortran
subroutine half(neq, t, y, ydot, nroots, rval, ierr, data)
   ! ... declarations as above
   rval(1) = y(1) - 0.5_dp
end subroutine half
```

```fortran
integer :: found(1)

status = solver%initialize(res, neq, config, roots=half, nroots=1)
! ... start
status = solver%solve(tout, t, y, ydot, roots=found)
if (status%code == DASKR_ROOT_FOUND) then
   ! t, y and ydot are at the root
```

`found(i)` is 1 if function `i` has a zero here and increases in the direction of integration, -1
if it decreases, and 0 if it has no zero. To go on, call `solve` again with the same `tout`.
If the root is exactly at `tout`, this call returns `DASKR_TOUT_REACHED` (or `DASKR_TSTOP_REACHED`)
with the same `t`; so a loop needs no special case.

What the search finds:

- Only changes of sign, or a function that is exactly zero where a step or the search ends. If a
  function has two roots in one step, both can be missed; `hmax` limits the steps.
- A function that is zero at the start is not reported there. If it is still zero a tenth of the
  first step later, the call is illegal input (reason 31).
- A root is reported once. After it, a function that stays zero has no more roots, until it is
  nonzero and changes its sign again.
- Two functions with roots closer than about 100 rounding errors of `t` are reported in one return
  (both elements of `roots` are nonzero), or in two returns one after the other.

## Statistics

`solver%statistics()` returns a `daskr_statistics`. The most useful counters: `nst` steps, `nre`
residuals (and `nre_precond` by the preconditioner), `nje` matrices, `netf` failures of the error
test, `ncfn` failures of the Newton iteration, `nni` Newton iterations, `nli` iterations of the
Krylov method. A high `netf` or `ncfn`, compared with `nst`, is a sign of a difficulty. All of them
are in [[daskr_statistics]]. They are 64-bit integers, `integer(int64)`.

## Optional arguments of `initialize`

```fortran
status = solver%initialize(res, neq, config, roots=my_roots, nroots=2, &
                           linear_solver=banded_solver(ml, mu, jac=my_jac), &
                           data=c_loc(parameters))
```

- `roots` and `nroots`: the root functions, and their number.
- `linear_solver`: see below.
- `data`: a C pointer to the data of the program. The solver passes it to all the procedures of
  the program, which convert it back with `c_f_pointer`. An internal procedure does not need
  it, because it sees the variables of its host; but it exists only until its host returns.

## Linear solvers

At each step, the solver needs the solution of linear systems with the iteration matrix
`dG/dy + cj*dG/dydot`. The argument `linear_solver` is an object that provides it:

| Object | Matrix |
| ------ | ------ |
| `dense_solver()`, the default | dense |
| `banded_solver(ml, mu)` | banded, with half-bandwidths `ml` and `mu` |
| `krylov_solver(preconditioner)` | none: preconditioned GMRES, for large systems |
| `lapack_dense_solver()`, `lapack_banded_solver(ml, mu)` | as above, with LAPACK (`daskr_lapack`) |
| `klu_solver(colptr, rowind)` | sparse, with KLU (`daskr_klu`) |
| `superlu_solver(colptr, rowind)` | sparse, with SuperLU (`daskr_superlu`) |

[Choosing a linear solver](linear-solvers.html) says which one suits which problem. The last
ones are in separate libraries: see [Building and installing](building.html). The
solvers with a matrix approximate it by finite differences, unless they receive a routine:
`dense_solver(my_jac)`, `banded_solver(ml, mu, my_jac)`, with the interface `jac_t`, and
`klu_solver(colptr, rowind, my_jac)` or `superlu_solver(colptr, rowind, my_jac)`, with
`sparse_jac_t`.

**The pattern of a sparse matrix.** `colptr` and `rowind` have indices from 1 (in C, from 0). The rows of
the elements of column `j` are `rowind(colptr(j) : colptr(j + 1) - 1)`, in increasing order;
`colptr` has `neq + 1` elements. Include every element that can be nonzero in `dG/dy` or
`dG/dydot`: the solver cannot see that one is missing.

```fortran
use daskr_klu, only: klu_solver

! | x x . |
! | x x x |
! | . x x |
integer, parameter :: colptr(4) = [1, 3, 6, 8]
integer, parameter :: rowind(7) = [1, 2, 1, 2, 3, 2, 3]

status = solver%initialize(res, 3, config, linear_solver=klu_solver(colptr, rowind))
```

`krylov_solver` has the optional arguments `max_dimension`, `orthogonalization`,
`max_restarts` and `tolerance`, and a preconditioner:

| Object | Approximation of the matrix |
| ------ | ------ |
| none | the identity: only for problems that are not stiff |
| `banded_preconditioner(ml, mu)` | banded |
| `ilu_preconditioner(options)` | sparse, incomplete LU factorization |
| `rbd_preconditioner(...)`, `rbg_preconditioner(...)` | reaction terms of a reaction-transport system |

```fortran
status = solver%initialize(res, neq, config, &
                           linear_solver=krylov_solver(banded_preconditioner(1, 1)))
```

The incomplete LU preconditioner needs some options. [Choosing a linear
solver](linear-solvers.html#options-of-the-incomplete-lu-preconditioner) says how to choose them.

```fortran
type(ilu_options) :: options

options%ml = mx                ! half-bandwidths: here, a 2D grid with mx points in a row
options%mu = mx
options%lenpfac = 6            ! space for the matrix, elements per row
options%lenplufac = 12         ! space for the factors
status = solver%initialize(res, neq, config, &
                           linear_solver=krylov_solver(ilu_preconditioner(options)))
```

To choose the solver at run time, call `initialize` in each branch, or use
`allocate (solver_object, source=...)` with a variable of `class(base_linear_solver)`.

### Reading data from the solver

`initialize` keeps a copy of the object. To read data from it after an integration, such as
counts that the solver keeps:

```fortran
type(daskr_solver), target :: solver
class(base_linear_solver), pointer :: current

current => solver%get_linear_solver()
select type (current)
type is (diagonal_solver)
   print *, current%d
end select
```

The pointer is valid until the next `initialize` or `start`, which make a new copy.

## Writing a preconditioner

A preconditioner is a type that extends `base_preconditioner`. Its procedure `solve` is
required; `setup` is needed if the preconditioner depends on the solution. This one is the
diagonal of the matrix, for `G = ydot + y**2`:

```fortran
use daskr, only: base_preconditioner, newton_system, SOLVER_SUCCESS

type, extends(base_preconditioner) :: diagonal
   real(dp), allocatable :: d(:)
contains
   procedure :: setup
   procedure :: solve
end type

subroutine setup(self, system, ierr)       ! at the current point
   class(diagonal), intent(inout) :: self
   type(newton_system), intent(inout) :: system
   integer, intent(out) :: ierr
   self%d = 2*system%y + system%cj
   ierr = SOLVER_SUCCESS
end subroutine

subroutine solve(self, system, b, ierr)    ! b becomes the solution
   class(diagonal), intent(inout) :: self
   type(newton_system), intent(inout) :: system
   real(dp), intent(inout) :: b(system%neq)
   integer, intent(out) :: ierr
   b = b/self%d
   ierr = SOLVER_SUCCESS
end subroutine
```

The `system` holds the current point (`t`, `y`, `ydot`, `cj`, `h`), the residual, the error
weights and the user `data`, and it evaluates the residual at other points
(`system%eval_residual`). `ierr` is `SOLVER_SUCCESS`, `SOLVER_RECOVERABLE` to try again with a
smaller step, or `SOLVER_STOP` to stop. A preconditioner can have others as components, and call their
`initialize`, `setup` and `solve`: [[example_web]] combines a preconditioner of the library
with its own.

## Writing a linear solver

A linear solver is a type that extends `base_linear_solver`. It has the same two procedures,
with the same arguments; both are required.

- To use another library for a dense, banded or sparse matrix, extend `dense_solver`,
  `banded_solver` or `sparse_solver` instead, and override only `factorize` and `backsolve`.
  `extras/lapack` is an example. (`extras/klu` and `extras/superlu` are examples for C: their
  Fortran types use the same functions.)
- An iterative method sets the component `iterative` to `.true.` in its procedure
  `initialize`. Then `solve` has to reach only `system%tolerance`, and the Newton iteration
  uses the convergence test of the Krylov method.
- If the type has large arrays that are set before `initialize`, override `clone`, too, so that a
  lack of memory is reported.
- Resources that must not be copied, such as pointers to the memory of a C library, are
  created in `initialize` or later, not in a constructor, and released in a final procedure.
  With such a solver, never write a function that returns an initialized `daskr_solver`: gfortran
  copies the result, and releases the resources twice, before the error of the copy.
