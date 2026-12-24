module continue_before_step_m
!! Procedures for [[test_continue_before_step]]: `y' = -y`.

   use iso_c_binding, only: c_ptr
   use iso_fortran_env, only: int64, real64
   implicit none
   integer, parameter :: dp = real64
   private

   public :: res

contains

   pure subroutine res(neq, t, y, ydot, cj, delta, ierr, data)
      integer, intent(in) :: neq
      real(dp), intent(in) :: t
      real(dp), intent(in) :: y(neq)
      real(dp), intent(in) :: ydot(neq)
      real(dp), intent(in) :: cj
      real(dp), intent(out) :: delta(neq)
      integer, intent(inout) :: ierr
      type(c_ptr), value :: data
      delta(1) = ydot(1) + y(1)
   end subroutine res

end module continue_before_step_m

program test_continue_before_step
!! A first call that returns with `DASKR_TOO_MUCH_ACCURACY` (tolerances too small) before
!! the first step, and the continuation that DASKR documents for it. The continuation
!! must start the steps as on a first call (DASKR used order `k = 0`, and accessed the
!! arrays of the step out of bounds):
!!
!! * the results must not depend on the integration that a solver did before `start`
!!   (with the legacy driver, on an order left in `iwork(7)` by an earlier problem; the
!!   solver of the Fortran API has no such work array, and `start` resets its state);
!! * with a smaller `hmax` in the continuation, the first step must not fail the error
!!   test because `phi(:, 2)` still holds `h*ydot` of the first call; the same if `tstop`
!!   makes the first step smaller.

   use iso_fortran_env, only: int64, real64
   use daskr, only: daskr_config, daskr_solver, daskr_statistics, &
                   daskr_status, DASKR_STEP_TAKEN, DASKR_TOO_MUCH_ACCURACY, &
                   DASKR_TOUT_REACHED
   use continue_before_step_m, only: res
   implicit none
   integer, parameter :: dp = real64

   integer, parameter :: neq = 1
   integer(int64) :: nst_a, nst_b, netf
   real(dp) :: y_a, y_b
   type(daskr_config) :: config
   type(daskr_solver) :: fresh, reused
   type(daskr_status) :: status

   ! A solver that was never used, and a solver that integrated a smooth problem to the
   ! order 5 (small `y`: the tolerances are reachable) before it is started again with
   ! values that need too much accuracy.
   config%rtol = [0.0_dp]
   config%atol = [1.0e-14_dp]
   call init(fresh, config)
   call init(reused, config)
   status = reused%start(0.0_dp, [1.0e-3_dp], [-1.0e-3_dp])
   call need(status, 'start (earlier integration)')
   call integrate_before(reused)

   call run(fresh, 0.0_dp, nst_a, netf, y_a)
   call run(reused, 0.0_dp, nst_b, netf, y_b)
   if (nst_a /= nst_b .or. y_a /= y_b) then
      print '(a)', 'the results depend on the integration before start'
      error stop 1
   end if
   print '(a, i0, a)', 'continuation after TOO_MUCH_ACCURACY: ok, ', nst_a, ' steps'

   ! The tolerances of the original test, which are not reachable for any y.
   config%rtol = [1.0e-30_dp]
   config%atol = [1.0e-30_dp]
   call init(fresh, config)
   call run(fresh, 0.0_dp, nst_a, netf, y_a)
   print '(a, i0, a)', 'continuation with the tolerances 1e-30: ok, ', nst_a, ' steps'

   ! With `hmax`, and `h0 = 10*hmax` in the first call
   config%h0 = 10*1.0e-8_dp
   call init(fresh, config)
   call run(fresh, 1.0e-8_dp, nst_a, netf, y_a)
   print '(a, i0)', 'with hmax: error test failures of the first step: ', netf
   if (netf /= 0) then
      print '(a)', 'with hmax: the first step failed the error test'
      error stop 1
   end if

   ! With a `tstop` that is nearer than `h0`
   call init(fresh, config)
   call run(fresh, 0.0_dp, nst_a, netf, y_a, tstop=1.0e-8_dp)
   print '(a, i0)', 'with tstop: error test failures of the first step: ', netf
   if (netf /= 0) then
      print '(a)', 'with tstop: the first step failed the error test'
      error stop 1
   end if

contains

   impure subroutine need(status, what)
   !! Stops the program if `status` is an error.
      type(daskr_status), intent(in) :: status
      character(len=*), intent(in) :: what

      if (.not. status%ok()) then
         print '(a, a, a)', what, ': ', trim(status%message())
         error stop 1
      end if
   end subroutine need

   impure subroutine init(solver, config)
      type(daskr_solver), intent(inout) :: solver
      type(daskr_config), intent(in) :: config

      call need(solver%initialize(res, neq, config), 'initialize')
   end subroutine init

   impure subroutine integrate_before(solver)
   !! An integration that reaches order 5 and many steps, before `start` is called again.
      type(daskr_solver), intent(inout) :: solver

      real(dp) :: t, y(neq), ydot(neq)
      type(daskr_status) :: status

      status = solver%solve(1.0_dp, t, y, ydot)
      if (status%code /= DASKR_TOUT_REACHED) then
         print '(a, a)', 'earlier integration: ', trim(status%message())
         error stop 1
      end if
   end subroutine integrate_before

   impure subroutine run(solver, hmax, nst, netf, y_end, tstop)
   !! First call with too small tolerances, then the continuation, with `hmax` if it is
   !! positive (the first call has then `h0 = 10*hmax`, set in the configuration of the
   !! solver). The solver is started here, after whatever it did before.
      type(daskr_solver), intent(inout) :: solver
      real(dp), intent(in) :: hmax
      integer(int64), intent(out) :: nst, netf
      real(dp), intent(out) :: y_end
      real(dp), intent(in), optional :: tstop
         !! For the continuation, with one step.

      real(dp) :: t, tout, y(neq), ydot(neq)
      type(daskr_status) :: status
      type(daskr_statistics) :: stats

      tout = 1
      call need(solver%start(0.0_dp, [1.0_dp], [-1.0_dp]), 'start')

      status = solver%solve(tout, t, y, ydot)
      if (status%code /= DASKR_TOO_MUCH_ACCURACY) then
         print '(a, i0)', 'first call: expected TOO_MUCH_ACCURACY, got ', status%code
         error stop 1
      end if
      stats = solver%statistics()
      if (stats%nst /= 0) then
         print '(a, i0)', 'first call: expected no step, got nst = ', stats%nst
         error stop 1
      end if

      if (hmax > 0) then
         ! One step only (`step`): the error test failures of the first step
         call need(solver%set_max_step(hmax), 'set_max_step')
         status = solver%step(tout, t, y, ydot)
         if (status%code /= DASKR_STEP_TAKEN) then
            print '(a, i0)', 'with hmax: expected DASKR_STEP_TAKEN, got ', status%code
            error stop 1
         end if
         stats = solver%statistics()
         nst = stats%nst
         netf = stats%netf
         y_end = y(1)
         return
      end if
      if (present(tstop)) then
         status = solver%step(tstop, t, y, ydot, tstop=tstop)
         call need(status, 'step with tstop')
         stats = solver%statistics()
         nst = stats%nst
         netf = stats%netf
         y_end = y(1)
         return
      end if
      status = solver%solve(tout, t, y, ydot)
      if (status%code /= DASKR_TOUT_REACHED .or. abs(t - tout) > 0 &
          .or. abs(y(1) - exp(-1.0_dp)) > 1.0e-6_dp) then
         print '(a, i0, a, es12.4, a, es12.4)', 'continuation: status = ', status%code, &
            ', t = ', t, ', y = ', y(1)
         error stop 1
      end if
      stats = solver%statistics()
      nst = stats%nst
      netf = stats%netf
      y_end = y(1)
   end subroutine run

end program test_continue_before_step
