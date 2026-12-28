module nonnegative_m
!! Three decays, `y(i) = exp(-rates(i)*t)`, for [[test_nonnegative]].

   use iso_c_binding, only: c_ptr
   use iso_fortran_env, only: real64
   implicit none
   integer, parameter :: dp = real64
   private

   public :: decays, level

   real(dp), parameter, public :: rates(3) = [1.0_dp, 100.0_dp, 10.0_dp]
   real(dp), public :: smallest = 0
      !! Smallest component of `y` that `level` received.

contains

   pure subroutine decays(neq, t, y, ydot, cj, delta, ierr, data)
      integer, intent(in) :: neq
      real(dp), intent(in) :: t, y(neq), ydot(neq), cj
      real(dp), intent(out) :: delta(neq)
      integer, intent(inout) :: ierr
      type(c_ptr), value :: data

      delta = ydot + rates*y
   end subroutine decays

   impure subroutine level(neq, t, y, ydot, nroots, rval, ierr, data)
   !! Root at `y(1) = 0.5`.
      integer, intent(in) :: neq
      real(dp), intent(in) :: t, y(neq), ydot(neq)
      integer, intent(in) :: nroots
      real(dp), intent(out) :: rval(nroots)
      integer, intent(inout) :: ierr
      type(c_ptr), value :: data

      rval = y(1) - 0.5_dp
      smallest = min(smallest, minval(y))
   end subroutine level

end module nonnegative_m

program test_nonnegative
!! With the option `nonnegative`, no solution that the user sees has a negative component:
!! after a step, interpolated, and in the root functions. Without it, some have.

   use nonnegative_m, only: decays, level, rates, smallest
   use daskr, only: base_linear_solver, daskr_config, daskr_solver, daskr_status, &
      dense_solver, krylov_solver, DASKR_ROOT_FOUND, DASKR_TOUT_REACHED
   use iso_fortran_env, only: real64
   use test_utils, only: check, finish
   implicit none
   integer, parameter :: dp = real64

   integer :: k
   real(dp) :: tol

   do k = 2, 6, 2
      tol = 10.0_dp**(-k)
      call run('dense', tol, dense_solver())
      call run('krylov', tol, krylov_solver())
   end do
   call finish('test_nonnegative')

contains

   impure subroutine run(name, tol, linear_solver)
      character(len=*), intent(in) :: name
      real(dp), intent(in) :: tol
      class(base_linear_solver), intent(in) :: linear_solver

      real(dp) :: lowest(2)

      ! The case is only useful if there are negative components without the option
      call integrate(.false., tol, linear_solver, name, lowest)
      call check(all(lowest < 0), name//': negative without the option')
      call integrate(.true., tol, linear_solver, name, lowest)
      call check(lowest(1) >= 0, name//', step: nonnegative')
      call check(lowest(2) >= 0, name//', solve: nonnegative')
      call check(smallest >= 0, name//', root functions: nonnegative')
   end subroutine run

   impure subroutine integrate(nonnegative, tol, linear_solver, name, lowest)
      logical, intent(in) :: nonnegative
      real(dp), intent(in) :: tol
      class(base_linear_solver), intent(in) :: linear_solver
      character(len=*), intent(in) :: name
      real(dp), intent(out) :: lowest(2)
         !! Smallest component that `step` and `solve` returned.

      type(daskr_config) :: config
      type(daskr_solver) :: solver
      type(daskr_status) :: status
      real(dp) :: t, y(3), ydot(3)
      integer :: i, nfound

      config%rtol = [tol]
      config%atol = [tol]
      config%nonnegative = nonnegative
      status = solver%initialize(decays, 3, config, roots=level, nroots=1, &
                                 linear_solver=linear_solver)
      call check(status%ok(), name//': initialize')
      smallest = 0
      lowest = 0

      status = solver%start(0.0_dp, [1.0_dp, 1.0_dp, 1.0_dp], -rates)
      nfound = 0
      do
         status = solver%step(10.0_dp, t, y, ydot)
         call check(status%ok(), name//', step: status')
         if (.not. status%ok()) exit
         lowest(1) = min(lowest(1), minval(y))
         call check(all(abs(y - exp(-rates*t)) < 20*tol), name//', step: solution')
         if (status%code == DASKR_ROOT_FOUND) nfound = nfound + 1
         if (status%code == DASKR_TOUT_REACHED) exit
      end do
      call check(nfound == 1, name//', step: root')

      status = solver%start(0.0_dp, [1.0_dp, 1.0_dp, 1.0_dp], -rates)
      do i = 1, 200
         do
            status = solver%solve(0.05_dp*i, t, y, ydot)
            call check(status%ok(), name//', solve: status')
            lowest(2) = min(lowest(2), minval(y))
            if (status%code /= DASKR_ROOT_FOUND) exit
         end do
         call check(all(abs(y - exp(-rates*t)) < 20*tol), name//', solve: solution')
      end do
   end subroutine integrate

end program test_nonnegative
