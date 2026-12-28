module failures_m
!! Procedures for [[test_failures]]: `y' = -y`, with a root at `y = 1/2`.

   use iso_c_binding, only: c_ptr
   use iso_fortran_env, only: real64
   use daskr, only: daskr_config, daskr_solver, daskr_status
   implicit none
   integer, parameter :: dp = real64
   private

   public :: res, roots, solver, ncalls, reenter_at, stop_at, inner

   type(daskr_solver) :: solver
   integer :: ncalls = 0
      !! Calls of `res`.
   integer :: reenter_at = 0
      !! In this call, `res` calls the methods of `solver`.
   integer :: stop_at = 0
      !! This call returns `ierr = -1`.
   type(daskr_status) :: inner(6)
      !! Status of the inner calls.

contains

   recursive subroutine res(neq, t, y, ydot, cj, delta, ierr, data)
      integer, intent(in) :: neq
      real(dp), intent(in) :: t
      real(dp), intent(in) :: y(neq)
      real(dp), intent(in) :: ydot(neq)
      real(dp), intent(in) :: cj
      real(dp), intent(out) :: delta(neq)
      integer, intent(inout) :: ierr
      type(c_ptr), value :: data
      real(dp) :: ty, yy(1), yd(1)
      type(daskr_config) :: config

      ncalls = ncalls + 1
      if (ncalls == reenter_at) then
         yy = 0
         yd = 0
         inner(1) = solver%solve(5.0_dp, ty, yy, yd)
         inner(2) = solver%step(5.0_dp, ty, yy, yd)
         inner(3) = solver%start(0.0_dp, yy, yd)
         inner(4) = solver%set_max_step(1.0_dp)
         inner(5) = solver%correct_initial(1.0_dp)
         config%rtol = [1.0e-3_dp]
         config%atol = [1.0e-3_dp]
         inner(6) = solver%initialize(res, 1, config)
      end if
      if (ncalls == stop_at) ierr = -1
      delta = ydot + y
   end subroutine res

   pure subroutine roots(neq, t, y, ydot, nroots, rval, ierr, data)
      integer, intent(in) :: neq
      real(dp), intent(in) :: t
      real(dp), intent(in) :: y(neq)
      real(dp), intent(in) :: ydot(neq)
      integer, intent(in) :: nroots
      real(dp), intent(out) :: rval(nroots)
      integer, intent(inout) :: ierr
      type(c_ptr), value :: data

      rval(1) = y(1) - 0.5_dp
      rval(2) = y(1) + 1
   end subroutine roots

end module failures_m

program test_failures
!! Calls after a failure, and calls of the methods from a procedure of the problem: both are
!! refused, and change no argument. And `roots` is zero if no root was found. (See also `c/test/test_failures.c`.)

   use daskr, only: DASKR_CALLBACK_STOP, DASKR_IC_Y, DASKR_ILLEGAL_INPUT, DASKR_ROOT_FOUND, &
      DASKR_TOUT_REACHED, daskr_config, daskr_status
   use daskr_status_codes, only: DASKR_ILLEGAL_AFTER_FAILURE, DASKR_ILLEGAL_REENTRANT_CALL
   use iso_fortran_env, only: real64
   use failures_m, only: inner, ncalls, reenter_at, res, roots, solver, stop_at
   use test_utils, only: check, finish
   implicit none
   integer, parameter :: dp = real64

   call test_reentrant()
   call test_after_failure()
   call test_illegal_arguments()
   call test_roots()
   call finish('test_failures')

contains

   impure subroutine begin()
      type(daskr_config) :: config
      type(daskr_status) :: status

      config%rtol = [1.0e-6_dp]
      config%atol = [1.0e-8_dp]
      ncalls = 0
      status = solver%initialize(res, 1, config, roots=roots, nroots=2)
      call check(status%ok(), 'initialize')
      status = solver%start(0.0_dp, [1.0_dp], [-1.0_dp])
      call check(status%ok(), 'start')
   end subroutine begin

   impure subroutine test_reentrant()
      real(dp) :: t, y(1), ydot(1)
      type(daskr_status) :: status

      reenter_at = 10
      call begin()
      status = solver%solve(0.5_dp, t, y, ydot)
      call check(status%code == DASKR_TOUT_REACHED, 'reentrant: outer call')
      call check(abs(y(1) - exp(-0.5_dp)) < 1.0e-5_dp, 'reentrant: solution')
      call check(all(inner%code == DASKR_ILLEGAL_INPUT) &
                 .and. all(inner%detail == DASKR_ILLEGAL_REENTRANT_CALL), &
                 'reentrant: inner calls')
      reenter_at = 0
   end subroutine test_reentrant

   impure subroutine test_after_failure()
      real(dp) :: t, y(1), ydot(1)
      type(daskr_status) :: status

      stop_at = 2
      call begin()
      status = solver%solve(0.5_dp, t, y, ydot)
      call check(status%code == DASKR_CALLBACK_STOP, 'after failure: first call')
      status = solver%solve(0.5_dp, t, y, ydot)
      call check(status%code == DASKR_ILLEGAL_INPUT &
                 .and. status%detail == DASKR_ILLEGAL_AFTER_FAILURE, &
                 'after failure: refused')
      call unchanged('after failure')
      stop_at = 0
      status = solver%start(0.0_dp, [1.0_dp], [-1.0_dp])
      call check(status%ok(), 'after failure: start')
      status = solver%solve(0.5_dp, t, y, ydot)
      call check(status%code == DASKR_TOUT_REACHED, 'after failure: works again')
   end subroutine test_after_failure

   impure subroutine test_illegal_arguments()
   !! Illegal input that is found before the state is prepared, and after it.
      type(daskr_config) :: config
      type(daskr_status) :: status
      real(dp) :: y(1), ydot(1)

      call begin()
      call unchanged('tout = t', tout=0.0_dp)
      call unchanged('tstop before tout', tstop=0.5_dp)

      config%rtol = [1.0e-6_dp]
      config%atol = [1.0e-8_dp]
      config%initial_conditions = DASKR_IC_Y
      status = solver%initialize(res, 1, config, roots=roots, nroots=2)
      call check(status%ok(), 'initialize')
      y = 7
      ydot = 8
      status = solver%correct_initial(1.0_dp, y, ydot)
      call check(status%code == DASKR_ILLEGAL_INPUT, 'correct_initial: not started')
      call check(all(abs([y - 7, ydot - 8]) <= 0), 'correct_initial: not started, unchanged')
      status = solver%start(0.0_dp, [1.0_dp], [-1.0_dp])
      status = solver%correct_initial(0.0_dp, y, ydot)
      call check(status%code == DASKR_ILLEGAL_INPUT, 'correct_initial: tout = t')
      call check(all(abs([y - 7, ydot - 8]) <= 0), 'correct_initial: tout = t, unchanged')
   end subroutine test_illegal_arguments

   impure subroutine unchanged(name, tout, tstop)
   !! `solve` and `step` return illegal input and do not change their arguments.
      character(len=*), intent(in) :: name
      real(dp), intent(in), optional :: tout, tstop

      integer :: i, found(2)
      real(dp) :: t, t_end, y(1), ydot(1)
      type(daskr_status) :: status

      t_end = 1
      if (present(tout)) t_end = tout
      do i = 1, 2
         t = 6
         y = 7
         ydot = 8
         found = 9
         if (i == 1) then
            status = solver%solve(t_end, t, y, ydot, tstop=tstop, roots=found)
         else
            status = solver%step(t_end, t, y, ydot, tstop=tstop, roots=found)
         end if
         call check(status%code == DASKR_ILLEGAL_INPUT, name//': illegal input')
         call check(abs(t - 6) <= 0, name//': t is unchanged')
         call check(all(abs([y - 7, ydot - 8]) <= 0) .and. all(found == 9), &
                    name//': the other arguments are unchanged')
      end do
   end subroutine unchanged

   impure subroutine test_roots()
      integer :: found(2), n
      real(dp) :: t, tout, y(1), ydot(1)
      type(daskr_status) :: status

      call begin()
      n = 0
      tout = 0.01_dp
      do while (tout < 1)
         found = 7
         status = solver%solve(tout, t, y, ydot, roots=found)
         if (status%code == DASKR_ROOT_FOUND) then
            n = n + 1
            call check(all(found == [-1, 0]), 'roots: the root')
         else
            call check(status%code == DASKR_TOUT_REACHED, 'roots: status')
            call check(all(found == 0), 'roots: zero without a root')
            tout = tout + 0.001_dp
         end if
      end do
      call check(n == 1, 'roots: one root')
   end subroutine test_roots

end program test_failures
