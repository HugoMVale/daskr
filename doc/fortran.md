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

The program prints `y( 1.0) =   0.367879`. Use `-I<prefix>/include/daskr` to compile and
`-L<prefix>/lib -ldaskr` to link (with the installation of the static library).

More, in the examples: the heat equation with the Krylov method and the banded
preconditioner ([[example_heat]]) or the incomplete LU one ([[example_heat_ilu]]), and the food
web problem with the reaction-based preconditioners ([[example_web]]) or the incomplete LU one
([[example_web_ilu]]). The heat examples also find roots. The tests in
[`test/`](https://github.com/HugoMVale/daskr/tree/main/test) exercise the options. Every type and procedure is documented in these pages: start with [[daskr]].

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

[Choosing a linear solver](linear-solvers.html) says which one suits which problem. The last
ones are in separate libraries: see [Building and installing](building.html). The
solvers with a matrix approximate it by finite differences, unless they receive a routine:
`dense_solver(my_jac)`, `banded_solver(ml, mu, my_jac)`, with the interface `jac_t`, and
`klu_solver(colptr, rowind, my_jac)`, with `sparse_jac_t`.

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

To choose the solver at run time, call `initialize` in each branch, or use
`allocate (solver_object, source=...)` with a variable of `class(base_linear_solver)`. Do not
assign to such a variable twice: gfortran 12 then corrupts the memory.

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
(`system%eval_residual`). A preconditioner can have others as components, and call their
`initialize`, `setup` and `solve`: [[example_web]] combines a preconditioner of the library
with its own.

## Writing a linear solver (experimental)

A linear solver is a type that extends `base_linear_solver`. It has the same two procedures,
with the same arguments; both are required. The interface can still change.

- To use another library for a dense, banded or sparse matrix, extend `dense_solver`,
  `banded_solver` or `sparse_solver` instead, and override only `factorize` and `backsolve`.
  The solvers of `extras/lapack` and `extras/klu` are examples.
- An iterative method sets the component `iterative` to `.true.` in its procedure
  `initialize`. Then `solve` has to reach only `system%tolerance`, and the Newton iteration
  uses the convergence test of the Krylov method.
- Resources that must not be copied, such as pointers to the memory of a C library, are
  created in `initialize` or later, not in a constructor, and released in a final procedure.
