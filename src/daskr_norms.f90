module daskr_norms
!! Error weights, weighted norm and constraint checks.

   use daskr_kinds, only: dp, zero
   implicit none
   private

   public :: error_weights, invert_weights, weighted_rms_norm, check_constraints
   public :: check_initial_constraints

contains

   pure subroutine error_weights(neq, vector_tolerances, rtol, atol, y, wt)
   !! This subroutine sets the error weight vector, `wt`, according to:
   !!```
   !!     wt(i) = rtol(i) * abs(y(i)) + atol(i)
   !!```
   !! where `rtol` and `atol` are vectors if `vector_tolerances`, and scalars otherwise.
   !!
   !! In DASKR: `DDAWTS`.


      integer, intent(in) :: neq
         !! Problem size.
      logical, intent(in) :: vector_tolerances
         !! `rtol` and `atol` are vectors; else, only their first element is used.
      real(dp), intent(in) :: rtol(*)
         !! Relative error tolerance.
      real(dp), intent(in) :: atol(*)
         !! Absolute error tolerance.
      real(dp), intent(in) :: y(neq)
         !! Solution vector.
      real(dp), intent(out) :: wt(neq)
         !! Error weight vector.

      if (vector_tolerances) then
         wt = rtol(1:neq)*abs(y) + atol(1:neq)
      else
         wt = rtol(1)*abs(y) + atol(1)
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
   !! In DASKR: `DDWNRM`, which always divides by the largest element. Here, only if the
   !! sum of the squares overflows, or is so small that it can have lost elements.

      integer, intent(in) :: neq
         !! Vector length.
      real(dp), intent(in) :: v(neq)
         !! Vector.
      real(dp), intent(in) :: rwt(neq)
         !! Reciprocal weights.

      real(dp), parameter :: smin = 1.0e-280_dp, smax = 1.0e300_dp
      integer :: i
      real(dp) :: accum, vmax

      accum = weighted_sum_of_squares(neq, v, rwt)
      if (accum > smin .and. accum < smax) then
         weighted_rms_norm = sqrt(accum/neq)
         return
      end if

      ! Zero, not finite, or out of the safe range.
      vmax = zero
      do i = 1, neq
         if (abs(v(i)*rwt(i)) > vmax) then
            vmax = abs(v(i)*rwt(i))
         end if
      end do

      if (vmax <= zero) then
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

   pure function weighted_sum_of_squares(neq, v, rwt) result(s)
   !! Sum of `(v(i)*rwt(i))**2`. Adds the squares in the order of `dot` of
   !! [[daskr_vector]], which compilers can vectorize.
      integer, intent(in) :: neq
      real(dp), intent(in) :: v(neq)
      real(dp), intent(in) :: rwt(neq)
      real(dp) :: s

      integer, parameter :: nsum = 8
      integer :: i, k, m
      real(dp) :: p(nsum)

      p = zero
      m = neq - mod(neq, nsum)
      do i = 0, m - 1, nsum
         do k = 1, nsum
            p(k) = p(k) + (v(i + k)*rwt(i + k))**2
         end do
      end do
      s = ((p(1) + p(5)) + (p(3) + p(7))) + ((p(2) + p(6)) + (p(4) + p(8)))
      do i = m + 1, neq
         s = s + (v(i)*rwt(i))**2
      end do
   end function weighted_sum_of_squares

   pure subroutine check_constraints(neq, y, ynew, icnstr, tau, rlx, violated)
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
      logical, intent(out) :: violated
         !! `ynew` does not satisfy all the constraints, or changes too much: a new
         !! linesearch is needed.

      real(dp), parameter :: fac = 0.6_dp, fac2 = 0.9_dp

      real(dp) :: rdy, rdymx
      integer :: i

      ! Check constraints for proposed new step YNEW.  If a constraint has been violated,
      ! then calculate a new step length, TAU, to be used in the linesearch routine.
      violated = .false.
      rdymx = zero

      do i = 1, neq

         if (icnstr(i) == 2) then
            rdy = abs((ynew(i) - y(i))/y(i))
            if (rdy > rdymx) rdymx = rdy
            if (ynew(i) <= zero) then
               tau = fac*tau
               violated = .true.
               return
            end if

         else if (icnstr(i) == 1) then
            if (ynew(i) < zero) then
               tau = fac*tau
               violated = .true.
               return
            end if

         else if (icnstr(i) == -1) then
            if (ynew(i) > zero) then
               tau = fac*tau
               violated = .true.
               return
            end if

         else if (icnstr(i) == -2) then
            rdy = abs((ynew(i) - y(i))/y(i))
            if (rdy > rdymx) rdymx = rdy
            if (ynew(i) >= zero) then
               tau = fac*tau
               violated = .true.
               return
            end if

         end if
      end do

      if (rdymx >= rlx) then
         tau = fac2*tau*rlx/rdymx
         violated = .true.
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
         if (icnstr(i) == 2) then
            if (y(i) <= zero) then
               iret = i
               exit
            end if
         else if (icnstr(i) == 1) then
            if (y(i) < zero) then
               iret = i
               exit
            end if
         else if (icnstr(i) == -1) then
            if (y(i) > zero) then
               iret = i
               exit
            end if
         else if (icnstr(i) == -2) then
            if (y(i) >= zero) then
               iret = i
               exit
            end if
         end if
      end do

   end subroutine check_initial_constraints

end module daskr_norms
