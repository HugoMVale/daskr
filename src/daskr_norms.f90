!-----------------------------------------------------------------------------------------
! Adapted from original Fortran code in `original/solver/ddaskr.f`
!-----------------------------------------------------------------------------------------

module daskr_norms
!! Error weights, weighted norm and constraint checks.

   use daskr_kinds, only: dp, zero
   implicit none
   private

   public :: ddawts, dinvwt, ddwnrm, dcnstr, dcnst0

contains

   pure subroutine ddawts(neq, iwt, rtol, atol, y, wt, rpar, ipar)
   !! This subroutine sets the error weight vector, `wt`, according to:
   !!```
   !!     wt(i) = rtol(i) * abs(y(i)) + atol(i)
   !!```
   !! where `rtol` and `atol` are scalars if `iwt = 0`, and vectors if `iwt = 1`.


      integer, intent(in) :: neq
         !! Problem size.
      integer, intent(in) :: iwt
         !! Flag indicating whether `rtol` and `atol` are scalars or vectors.
         !! If `iwt = 0`, then `rtol` and `atol` are scalars.
         !! If `iwt = 1`, then `rtol` and `atol` are vectors.
      real(dp), intent(in) :: rtol(*)
         !! Relative error tolerance.
      real(dp), intent(in) :: atol(*)
         !! Absolute error tolerance.
      real(dp), intent(in) :: y(neq)
         !! Solution vector.
      real(dp), intent(out) :: wt(neq)
         !! Error weight vector.
      real(dp), intent(in) :: rpar(*)
         !! User real workspace.
      integer, intent(in) :: ipar(*)
         !! User integer workspace.

      if (iwt == 0) then
         wt = rtol(1)*abs(y) + atol(1)
      else
         wt = rtol(1:neq)*abs(y) + atol(1:neq)
      end if

   end subroutine ddawts

   pure subroutine dinvwt(neq, wt, ierr)
   !! This subroutine checks the error weight vector `wt` for components that are less
   !! or equal to 0, and if none are found, it inverts `wt` in place. This replaces
   !! division operations with multiplications in all norm evaluations.


      integer, intent(in) :: neq
         !! Problem size.
      real(dp), intent(inout) :: wt(neq)
         !! Weights for error control.
      integer, intent(out) :: ierr
         !! Completion flag.
         !! `0`: all elements were found positive.
         !! `i > 0`: `w(i)` is the first non positive weight.

      integer :: i

      do i = 1, neq
         if (wt(i) .le. zero) then
            ierr = i
            return
         end if
      end do

      wt = 1/wt
      ierr = 0

   end subroutine dinvwt

   real(dp) pure function ddwnrm(neq, v, rwt, rpar, ipar)
   !! This function computes the weighted root-mean-square norm of the vector `v` with
   !! reciprocal weights `rwt`:
   !!
   !! $$ \sqrt{ \frac{1}{N} \sum_{i=1}^N \left( v_i \cdot w_i \right)^2 } $$


      integer, intent(in) :: neq
         !! Vector length.
      real(dp), intent(in) :: v(neq)
         !! Vector.
      real(dp), intent(in) :: rwt(neq)
         !! Reciprocal weights.
      real(dp), intent(in) :: rpar(*)
         !! User real workspace.
      integer, intent(in) :: ipar(*)
         !! User integer workspace.

      integer :: i
      real(dp) :: accum, vmax

      ddwnrm = zero
      vmax = zero
      do i = 1, neq
         if (abs(v(i)*rwt(i)) .gt. vmax) then
            vmax = abs(v(i)*rwt(i))
         end if
      end do

      if (vmax .le. zero) return

      accum = zero
      do i = 1, neq
         accum = accum + ((v(i)*rwt(i))/vmax)**2
      end do

      ddwnrm = vmax*sqrt(accum/neq)

   end function ddwnrm

   subroutine dcnstr(neq, y, ynew, icnstr, tau, rlx, iret, ivar)
   !! This subroutine checks for constraint violations in the proposed new approximate
   !! solution `ynew`. If a constraint violation occurs, then a new step length, `tau`, is
   !! calculated, and this value is given to the linesearch routine to calculate a new
   !! approximate solution `ynew`.


      integer, intent(in) :: neq
         !! Problem size.
      real(dp), intent(in) :: y(neq)
         !! Current approximate solution vector.
      real(dp), intent(in) :: ynew(neq)
         !! New approximate solution vector.
      integer, intent(in) :: icnstr(neq)
         !! Flags for checking constraints. See [[dcnst0]] for details.
      real(dp), intent(in) :: rlx
         !! Factor for restricting the update size for `icnstr = 2` or `icnstr = -2`.
      real(dp), intent(inout) :: tau
         !! On entry, the current step length for the linesearch. On return, the
         !! adjusted step length if a constraint violation occurred.
      integer, intent(out) :: iret
         !! Output flag.
         !! `0`: `ynew` satisfied all constraints.
         !! `1`: `ynew` did not satisfy all the constraints, requiring a new linesearch.
      integer, intent(out) :: ivar
         !! Index of variable causing the constraint to be violated.

      real(dp), parameter :: fac = 0.6_dp, fac2 = 0.9_dp

      real(dp) :: rdy, rdymx
      integer :: i

      ! Check constraints for proposed new step YNEW.  If a constraint has been violated,
      ! then calculate a new step length, TAU, to be used in the linesearch routine.
      iret = 0
      rdymx = zero
      ivar = 0

      do i = 1, neq

         if (icnstr(i) .eq. 2) then
            rdy = abs((ynew(i) - y(i))/y(i))
            if (rdy .gt. rdymx) then
               rdymx = rdy
               ivar = i
            end if
            if (ynew(i) .le. zero) then
               tau = fac*tau
               ivar = i
               iret = 1
               return
            end if

         elseif (icnstr(i) .eq. 1) then
            if (ynew(i) .lt. zero) then
               tau = fac*tau
               ivar = i
               iret = 1
               return
            end if

         elseif (icnstr(i) .eq. -1) then
            if (ynew(i) .gt. zero) then
               tau = fac*tau
               ivar = i
               iret = 1
               return
            end if

         elseif (icnstr(i) .eq. -2) then
            rdy = abs((ynew(i) - y(i))/y(i))
            if (rdy .gt. rdymx) then
               rdymx = rdy
               ivar = i
            end if
            if (ynew(i) .ge. zero) then
               tau = fac*tau
               ivar = i
               iret = 1
               return
            end if

         end if
      end do

      if (rdymx .ge. rlx) then
         tau = fac2*tau*rlx/rdymx
         iret = 1
      end if

   end subroutine dcnstr

   subroutine dcnst0(neq, y, icnstr, iret)
   !! This routine checks for constraint violations in the initial approximate solution
   !! `y`.


      integer, intent(in) :: neq
         !! Problem size.
      real(dp), intent(in) :: y(neq)
         !! Initial approximate solution.
      integer, intent(in) :: icnstr(neq)
         !! Array indicating which variables are constrained and how. For any element of
         !! `icnstr`, the meaning is as follows.
         !!  `2`: `y(i) > 0`.
         !!  `1`: `y(i) >= 0`.
         !! `-1`: `y(i) <= 0`.
         !! `-2`: `y(i) < 0`.
         !!  `0`: `y(i)` is unconstrained.
      integer, intent(out) :: iret
         !! Output flag.
         !!     `0`: All constraints satisfied.
         !! `i > 0`: Constraint `i` violated.

      integer :: i

      iret = 0
      do i = 1, neq
         if (icnstr(i) .eq. 2) then
            if (y(i) .le. zero) then
               iret = i
               exit
            end if
         elseif (icnstr(i) .eq. 1) then
            if (y(i) .lt. zero) then
               iret = i
               exit
            end if
         elseif (icnstr(i) .eq. -1) then
            if (y(i) .gt. zero) then
               iret = i
               exit
            end if
         elseif (icnstr(i) .eq. -2) then
            if (y(i) .ge. zero) then
               iret = i
               exit
            end if
         end if
      end do

   end subroutine dcnst0

end module daskr_norms
