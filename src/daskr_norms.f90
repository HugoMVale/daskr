module daskr_norms
!! Error weights, weighted norm and constraint checks.

   use daskr_kinds, only: dp, zero
   implicit none
   private

   public :: error_weights, invert_weights, weighted_rms_norm, check_constraints
   public :: check_initial_constraints

contains

   pure subroutine error_weights(neq, iwt, rtol, atol, y, wt)
   !! This subroutine sets the error weight vector, `wt`, according to:
   !!```
   !!     wt(i) = rtol(i) * abs(y(i)) + atol(i)
   !!```
   !! where `rtol` and `atol` are scalars if `iwt = 0`, and vectors if `iwt = 1`.
   !!
   !! In DASKR: `DDAWTS`.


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

      if (iwt == 0) then
         wt = rtol(1)*abs(y) + atol(1)
      else
         wt = rtol(1:neq)*abs(y) + atol(1:neq)
      end if

   end subroutine error_weights

   pure subroutine invert_weights(neq, wt, ierr)
   !! This subroutine checks the error weight vector `wt` for components that are less
   !! or equal to 0 (or subnormal, infinite or NaN: the inverse would not be a useful
   !! number), and if none are found, it inverts `wt` in place. This replaces
   !! division operations with multiplications in all norm evaluations.
   !!
   !! In DASKR: `DINVWT`.


      integer, intent(in) :: neq
         !! Problem size.
      real(dp), intent(inout) :: wt(neq)
         !! Weights for error control.
      integer, intent(out) :: ierr
         !! Completion flag.
         !! `0`: all elements were found positive.
         !! `i > 0`: `w(i)` is the first weight that is not positive.

      integer :: i

      do i = 1, neq
         ! (Written so that it is true for a NaN. 1/wt must not overflow or vanish.)
         if (.not. (wt(i) >= tiny(zero) .and. wt(i) <= huge(zero))) then
            ierr = i
            return
         end if
      end do

      wt = 1/wt
      ierr = 0

   end subroutine invert_weights

   pure real(dp) function weighted_rms_norm(neq, v, rwt)
   !! This function computes the weighted root-mean-square norm of the vector `v` with
   !! reciprocal weights `rwt`:
   !!
   !! $$ \sqrt{ \frac{1}{N} \sum_{i=1}^N \left( v_i \cdot w_i \right)^2 } $$
   !!
   !! It is a NaN if an element is a NaN or infinite: then no test of the form
   !! `norm <= limit` is true. (In DASKR, the norm of a vector of NaN is zero, and such a
   !! step passes all the tests.)
   !!
   !! In DASKR: `DDWNRM`.

      integer, intent(in) :: neq
         !! Vector length.
      real(dp), intent(in) :: v(neq)
         !! Vector.
      real(dp), intent(in) :: rwt(neq)
         !! Reciprocal weights.

      integer :: i
      real(dp) :: accum, vmax

      vmax = zero
      do i = 1, neq
         if (abs(v(i)*rwt(i)) .gt. vmax) then
            vmax = abs(v(i)*rwt(i))
         end if
      end do

      if (vmax .le. zero) then
         ! All the products are zero or NaN (which is not `> vmax`): return 0 or NaN.
         weighted_rms_norm = zero
         do i = 1, neq
            weighted_rms_norm = weighted_rms_norm + abs(v(i)*rwt(i))
         end do
         return
      end if

      accum = zero
      do i = 1, neq
         accum = accum + ((v(i)*rwt(i))/vmax)**2
      end do

      weighted_rms_norm = vmax*sqrt(accum/neq)

   end function weighted_rms_norm

   pure subroutine check_constraints(neq, y, ynew, icnstr, tau, rlx, iret, ivar)
   !! This subroutine checks for constraint violations in the proposed new approximate
   !! solution `ynew`. If a constraint violation occurs, then a new step length, `tau`, is
   !! calculated, and this value is given to the linesearch routine to calculate a new
   !! approximate solution `ynew`.
   !!
   !! In DASKR: `DCNSTR`.


      integer, intent(in) :: neq
         !! Problem size.
      real(dp), intent(in) :: y(neq)
         !! Current approximate solution vector.
      real(dp), intent(in) :: ynew(neq)
         !! New approximate solution vector.
      integer, intent(in) :: icnstr(neq)
         !! Flags for checking constraints. See [[check_initial_constraints]] for details.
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

   end subroutine check_constraints

   pure subroutine check_initial_constraints(neq, y, icnstr, iret)
   !! This routine checks for constraint violations in the initial approximate solution
   !! `y`.
   !!
   !! In DASKR: `DCNST0`.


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

   end subroutine check_initial_constraints

end module daskr_norms
