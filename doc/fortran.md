---
title: Use from Fortran
---

A program uses the module `daskr`. It describes the problem in a `daskr_callbacks`
(the residual `res`, and optionally `jac`, `psetup`, `psolve` and `roots`), and the options in
a `daskr_config` (only the tolerances are required), then calls the methods of a
`daskr_solver`: `initialize` (checks the options, allocates), `start` (the initial point),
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
   use daskr, only: daskr_callbacks, daskr_config, daskr_solver, daskr_status
   use decay_problem, only: res
   implicit none
   integer, parameter :: dp = real64

   type(daskr_callbacks) :: callbacks
   type(daskr_config) :: config
   type(daskr_solver) :: solver
   type(daskr_status) :: status
   real(dp) :: y(1), ydot(1), t

   callbacks%res => res
   config%rtol = [1.0e-8_dp]
   config%atol = [1.0e-10_dp]

   status = solver%initialize(callbacks, neq=1, config=config)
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
