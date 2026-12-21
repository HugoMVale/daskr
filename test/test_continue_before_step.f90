module continue_before_step_m
!! Procedures for [[test_continue_before_step]]: `y' = -y`.

   use daskr_kinds, only: dp
   implicit none
   private

   public :: res, jdum, psdum, rtdum

contains

   subroutine res(t, y, ydot, cj, delta, ires, rpar, ipar)
      real(dp), intent(in) :: t
      real(dp), intent(in) :: y(*)
      real(dp), intent(in) :: ydot(*)
      real(dp), intent(in) :: cj
      real(dp), intent(out) :: delta(*)
      integer, intent(inout) :: ires
      real(dp), intent(inout) :: rpar(*)
      integer, intent(inout) :: ipar(*)
      delta(1) = ydot(1) + y(1)
   end subroutine res

   subroutine jdum(t, y, ydot, pd, cj, rpar, ipar)
   !! Dummy Jacobian routine, never called: the Jacobian is computed internally.
      real(dp), intent(in) :: t
      real(dp), intent(in) :: y(*)
      real(dp), intent(in) :: ydot(*)
      real(dp), intent(inout) :: pd(*)
      real(dp), intent(in) :: cj
      real(dp), intent(inout) :: rpar(*)
      integer, intent(inout) :: ipar(*)
   end subroutine jdum

   subroutine psdum(neq, t, y, ydot, savr, wk, cj, wght, rwp, iwp, b, epslin, ierr, &
                    rpar, ipar)
   !! Dummy preconditioner routine, never called: no Krylov method is used.
      integer, intent(in) :: neq
      real(dp), intent(in) :: t
      real(dp), intent(in) :: y(*)
      real(dp), intent(in) :: ydot(*)
      real(dp), intent(in) :: savr(*)
      real(dp), intent(inout) :: wk(*)
      real(dp), intent(in) :: cj
      real(dp), intent(in) :: wght(*)
      real(dp), intent(inout) :: rwp(*)
      integer, intent(inout) :: iwp(*)
      real(dp), intent(inout) :: b(*)
      real(dp), intent(in) :: epslin
      integer, intent(inout) :: ierr
      real(dp), intent(inout) :: rpar(*)
      integer, intent(inout) :: ipar(*)
   end subroutine psdum

   subroutine rtdum(neq, t, y, ydot, nrt, rval, rpar, ipar)
   !! Dummy root function, never called: `nrt = 0`.
      integer, intent(in) :: neq
      real(dp), intent(in) :: t
      real(dp), intent(in) :: y(*)
      real(dp), intent(in) :: ydot(*)
      integer, intent(in) :: nrt
      real(dp), intent(out) :: rval(*)
      real(dp), intent(inout) :: rpar(*)
      integer, intent(inout) :: ipar(*)
   end subroutine rtdum

end module continue_before_step_m

program test_continue_before_step
!! A first call that returns with `idid = -2` (tolerances too small) before the first
!! step, and the continuation with `info(1) = 1` that DASKR documents for it. The
!! continuation must start the steps as on a first call (DASKR used order `k = 0`, and
!! accessed the arrays of the step out of bounds).

   use daskr_kinds, only: dp
   use daskr, only: ddaskr
   use continue_before_step_m, only: res, jdum, psdum, rtdum
   implicit none

   integer, parameter :: neq = 1, lrw = 100, liw = 60
   integer :: idid, info(20), iwork(liw), ipar(1), jroot(1)
   real(dp) :: t, tout, y(neq), ydot(neq), rtol(1), atol(1), rwork(lrw), rpar(1)

   info = 0
   iwork = 0
   iwork(7) = 3        ! an order left from an earlier problem: must be reset
   rwork = 0
   t = 0
   tout = 1
   y = 1
   ydot = -1
   rtol = 1.0e-30_dp
   atol = 1.0e-30_dp

   call ddaskr(res, neq, t, y, ydot, tout, info, rtol, atol, idid, rwork, lrw, iwork, &
               liw, rpar, ipar, jdum, psdum, rtdum, 0, jroot)
   if (idid /= -2) then
      print '(a, i0)', 'first call: expected idid = -2, got ', idid
      error stop 1
   end if
   if (iwork(11) /= 0) then
      print '(a, i0)', 'first call: expected no step, got nst = ', iwork(11)
      error stop 1
   end if

   info(1) = 1
   call ddaskr(res, neq, t, y, ydot, tout, info, rtol, atol, idid, rwork, lrw, iwork, &
               liw, rpar, ipar, jdum, psdum, rtdum, 0, jroot)
   if (idid /= 3 .or. abs(t - tout) > 0 .or. abs(y(1) - exp(-1.0_dp)) > 1.0e-6_dp) then
      print '(a, i0, a, es12.4, a, es12.4)', 'continuation: idid = ', idid, ', t = ', t, &
         ', y = ', y(1)
      error stop 1
   end if
   print '(a, i0, a)', 'continuation after idid = -2: ok, ', iwork(11), ' steps'

end program test_continue_before_step
