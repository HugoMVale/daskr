module daskr_increment
!! Increments of the finite differences with which the linear solvers, and
!! [[banded_preconditioner]] and [[ilu_preconditioner]], approximate the iteration matrix.

   use daskr_kinds, only: dp, one
   implicit none
   private

   public :: difference_increment, perturb_components, restore_components

contains

   pure real(dp) function difference_increment(y, ydot, h, weight) result(del)
   !! Increment of the component `y`, with the derivative `ydot` and the error weight
   !! `weight`. It has the sign of `h*ydot`, and `y + del` is exact.
   !!
   !! It is at least `1/weight`, so that the change of the residual is not lost by
   !! rounding if `y` and `ydot` are zero. In DASKR, this is so in the direct methods; the
   !! preconditioners multiply `1/weight` by the square root of the unit roundoff.
      real(dp), intent(in) :: y
      real(dp), intent(in) :: ydot
      real(dp), intent(in) :: h
         !! Step size.
      real(dp), intent(in) :: weight

      real(dp), parameter :: sqrt_uround = sqrt(epsilon(one))

      del = max(sqrt_uround*max(abs(y), abs(h*ydot)), 1/weight)
      del = sign(del, h*ydot)
      del = (y + del) - y
   end function difference_increment

   pure subroutine perturb_components(j, neq, mband, h, cj, rewt, y, ydot, ysave, ydsave)
   !! Saves and perturbs the components `j, j + mband, ...` of `y` and `ydot`. The saved
   !! values are together: component `n` is in `(n - j)/mband + 1`.
      integer, intent(in) :: j
      integer, intent(in) :: neq
      integer, intent(in) :: mband
      real(dp), intent(in) :: h
      real(dp), intent(in) :: cj
      real(dp), intent(in) :: rewt(*)
      real(dp), intent(inout) :: y(*)
      real(dp), intent(inout) :: ydot(*)
      real(dp), intent(inout) :: ysave(*)
      real(dp), intent(inout) :: ydsave(*)

      real(dp) :: del
      integer :: k, n

      k = 0
      do n = j, neq, mband
         k = k + 1
         ysave(k) = y(n)
         ydsave(k) = ydot(n)
         del = difference_increment(y(n), ydot(n), h, rewt(n))
         y(n) = y(n) + del
         ydot(n) = ydot(n) + cj*del
      end do
   end subroutine perturb_components

   pure subroutine restore_components(j, neq, mband, h, rewt, y, ydot, ysave, ydsave)
   !! Restores the components of `y` and `ydot` that [[perturb_components]] changed. On
   !! return, `ysave` has the inverses of the increments, in the same order.
      integer, intent(in) :: j
      integer, intent(in) :: neq
      integer, intent(in) :: mband
      real(dp), intent(in) :: h
      real(dp), intent(in) :: rewt(*)
      real(dp), intent(inout) :: y(*)
      real(dp), intent(inout) :: ydot(*)
      real(dp), intent(inout) :: ysave(*)
      real(dp), intent(in) :: ydsave(*)

      integer :: k, n

      k = 0
      do n = j, neq, mband
         k = k + 1
         y(n) = ysave(k)
         ydot(n) = ydsave(k)
         ysave(k) = 1/difference_increment(y(n), ydot(n), h, rewt(n))
      end do
   end subroutine restore_components

end module daskr_increment
