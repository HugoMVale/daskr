!-----------------------------------------------------------------------------------------
! Adapted from original Fortran code in `original/examples/dkrdem.f`
!-----------------------------------------------------------------------------------------

module krdem1_m
!! Procedures for [[test_krdem1]].

   use, intrinsic :: iso_c_binding, only: c_ptr
   use daskr_kinds, only: dp, zero, one
   implicit none
   private

   integer, parameter :: neq = 1, nrt = 2

   public :: neq, nrt
   public :: res, root

contains

   subroutine res(neq, t, y, ydot, cj, delta, ierr, data)
   !! Residuals routine.

      integer, intent(in) :: neq
      real(dp), intent(in) :: t
      real(dp), intent(in) :: y(neq)
      real(dp), intent(in) :: ydot(neq)
      real(dp), intent(in) :: cj
      real(dp), intent(out) :: delta(neq)
      integer, intent(inout) :: ierr
      type(c_ptr), value :: data

      ! Check Y to make sure that it is valid input.
      ! If Y is less than or equal to zero, this is invalid input: the error is
      ! recoverable (ierr > 0), the solver tries a smaller step.
      if (y(1) <= zero) then
         ierr = 1
      else
         call f(t, y(1:neq), delta(1:neq))
         delta(1:neq) = ydot(1:neq) - delta(1:neq)
      end if

   end subroutine res

   pure subroutine f(t, y, ydot)
   !! dy1/dt routine.

      real(dp), intent(in) :: t
      real(dp), intent(in) :: y(:)
      real(dp), intent(out) :: ydot(:)

      ydot(1) = ((2*log(y(1)) + 8.0_dp)/t - 5.0_dp)*y(1)

   end subroutine f

   subroutine root(neq, t, y, ydot, nroots, rval, data)
     !! Roots routine.
      integer, intent(in) :: neq
      real(dp), intent(in) :: t
      real(dp), intent(in) :: y(neq)
      real(dp), intent(in) :: ydot(neq)
      integer, intent(in) :: nroots
      real(dp), intent(out) :: rval(nroots)
      type(c_ptr), value :: data

      rval(1) = ydot(1)
      rval(2) = log(y(1)) - 2.2491_dp

   end subroutine root

end module krdem1_m

program test_krdem1
!! Test program for [[daskr]]: nonstiff problem.
!!
!! The initial value problem is:
!!
!! $$\begin{aligned}
!!  \dot{y}(t) &= \left(\frac{2 \ln(y) + 8}{t} - 5\right)y \\
!!  y(1)       &= 1, \quad 1 \le t \le 6
!! \end{aligned}$$
!!
!! The solution is:
!!
!! $$ y(t) = \exp(-t^2 + 5t - 4), \quad \dot{y}(1) = 3 $$
!!
!! The two root functions are:
!!
!! $$\begin{aligned}
!! r_1(t,y,\dot{y}) &= \dot{y}         \quad &&(\text{with root at v} t = 2.5), \\
!! r_2(t,y,\dot{y}) &= \ln(y) - 2.2491 \quad &&(\text{with roots at } t = 2.47 \text{ and } 2.53)
!! \end{aligned}$$
!!
!! If the errors are too large, or other difficulty occurs, a warning message is printed.
!! To run the demonstration problem with full printing, set `iprint = 3`.

   use iso_fortran_env, only: stdout => output_unit
   use daskr_kinds, only: dp, zero, one, two
   use daskr, only: daskr_callbacks, daskr_config, daskr_solver, daskr_statistics, &
                    daskr_status, DASKR_ROOT_FOUND
   use krdem1_m, only: res, root, neq, nrt
   implicit none

   integer :: iout, jtype, iprint, lout, nerr, nre, nrea, nrte, nje, nst
   integer :: jroot(nrt)
   real(dp) :: er, ero, errt, t, tout, yt
   real(dp) :: y(neq), ydot(neq)
   type(daskr_callbacks) :: callbacks
   type(daskr_config) :: config
   type(daskr_solver) :: solver
   type(daskr_status) :: status
   type(daskr_statistics) :: stats

   ! Set report options
   lout = stdout
   iprint = 3

   ! Initialize variables and set tolerance parameters.
   nerr = 0
   config%rtol = [zero]
   config%atol = [1e-6_dp]

   ! No initial condition calculation (the default): the correct initial YDOT is supplied.
   y(1) = one
   ydot(1) = 3.0_dp

   ! Note: JTYPE indicates the Jacobian type:
   ! JTYPE = 1 ==> Jacobian is dense and user-supplied
   ! JTYPE = 2 ==> Jacobian is dense and computed internally (no `jac` callback)
   jtype = 2
   if (iprint >= 2) then
      write (lout, '(/, a, /)') 'DKRDEM-1: Test Program for DASKR'
      write (lout, '(a)') 'Problem is  dy/dt = ((2*ln(y)+8)/t - 5)*y,  y(1) = 1'
      write (lout, '(a)') 'Solution is  y(t) = exp(-t**2 + 5*t - 4)'
      write (lout, '(a)') 'Root functions are:'
      write (lout, '(a)') 'r1 = dy/dt  (root at t = 2.5)'
      write (lout, '(a)') 'r2 = ln(y) - 2.2491  (roots at t = 2.47 and t = 2.53)'
      write (lout, '(a, e10.1, a, e10.1, a, i3, /)') &
         'RTOL =', config%rtol(1), ' ATOL =', config%atol(1), ' JTYPE =', jtype
   end if

   callbacks%res => res
   callbacks%roots => root
   status = solver%initialize(callbacks, neq, config, nroots=nrt)
   if (.not. status%ok()) error stop trim(status%message())
   t = one
   status = solver%start(t, y, ydot)
   if (.not. status%ok()) error stop trim(status%message())

   ! Call the solver in loop over TOUT values = 2, 3, 4, 5, 6.
   tout = two
   ero = zero
   do iout = 1, 5
      do
         status = solver%solve(tout, t, y, ydot, roots=jroot)

         ! Print Y and error in Y, and print warning if error too large.
         yt = exp(-t**2 + 5*t - 4.0_dp)
         er = y(1) - yt

         if (iprint > 2) then
            write (lout, '(a, e15.7, 5x, a, e15.7, 5x, a, e12.4)') &
               'At t =', t, ' y =', y(1), ' error =', er
         end if

         if (.not. status%ok()) exit

         er = abs(er)/config%atol(1)
         ero = max(ero, er)
         if (er >= 1e3_dp) then
            nerr = nerr + 1
            if (iprint >= 2) then
               write (lout, '(/, a, /)') 'WARNING: Error exceeds 1e3*tolerance'
            end if
         end if

         ! If no root found, increment TOUT and loop back.
         ! If a root was found, write results and check root location.
         ! Then return to DASKR to continue the integration.
         if (status%code /= DASKR_ROOT_FOUND) then
            tout = tout + one
            exit
         else
            if (iprint > 2) then
               write (lout, '(/, 4x, a, e15.7, 5x, a, 2i5)') &
                  'Root found at t =', t, ' JROOT =', jroot(1:2)
            end if

            if (jroot(1) /= 0) errt = t - 2.5_dp
            if (jroot(2) /= 0 .and. t <= 2.5_dp) errt = t - 2.47_dp
            if (jroot(2) /= 0 .and. t > 2.5_dp) errt = t - 2.53_dp
            if (iprint > 2) then
               write (lout, '(4x, a, e12.4, /)') 'Error in t location of root is', errt
            end if

            if (abs(errt) >= 1e-3_dp) then
               nerr = nerr + 1
               if (iprint >= 2) then
                  write (lout, '(/, a, /)') 'WARNING: Root error exceeds 1e-3'
               end if
            end if

         end if

      end do

      if (.not. status%ok()) exit

   end do

   ! Problem complete. Print final statistics.
   if (.not. status%ok()) nerr = nerr + 1
   stats = solver%statistics()
   nst = stats%nst
   nre = stats%nre
   nje = stats%nje
   nrte = stats%nrte
   nrea = nre
   if (jtype == 2) nre = nre + neq*nje

   if (iprint >= 2) then
      write (lout, '(/, a)') 'Final statistics for this run:'
      write (lout, '(a, i5)') 'number of steps =', nst
      write (lout, '(a, i5)') 'number of Gs    =', nre
      write (lout, '(a, i5)') '(excluding Js)  =', nrea
      write (lout, '(a, i5)') 'number of Js    =', nje
      write (lout, '(a, i5)') 'number of Rs    =', nrte
      write (lout, '(a, e10.2)') 'error overrun   =', ero
   end if

   if (iprint >= 1) then
      write (lout, '(/, a, i3)') 'Number of errors encountered =', nerr
   end if

   if (nerr == 0) then
      stop '>>> Test passed. <<<'
   else
      error stop '>>> Test failed. <<<'
   end if

end program test_krdem1
