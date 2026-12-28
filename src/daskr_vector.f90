module daskr_vector
!! Vector operations of the solvers, in plain Fortran. `axpy` and `iamax` give the same
!! bits as the reference BLAS routines that DASKR uses (`daxpy`, `idamax`). `dot` and
!! `norm`, used only by the Krylov method, add the products in another order, which
!! compilers can vectorize: they differ from `ddot` and `dnrm2` by rounding errors.

   use daskr_kinds, only: dp, zero
   implicit none
   private

   public :: axpy, dot, iamax, norm

contains

   pure subroutine axpy(n, a, x, y)
   !! `y = y + a*x`; returns at once if `a == 0`.
      integer, intent(in) :: n
      real(dp), intent(in) :: a
      real(dp), intent(in) :: x(n)
      real(dp), intent(inout) :: y(n)

      integer :: i

      if (a == zero) return
      do i = 1, n
         y(i) = y(i) + a*x(i)
      end do
   end subroutine axpy

   pure function dot(n, x, y) result(s)
   !! Dot product. Adds the products in `nsum` interleaved partial sums, and these in
   !! pairs. The order is fixed in the code, so that the result does not depend on the
   !! length of the vector registers. The last bits can still differ between machines, if
   !! the compiler uses fused multiply-add (FMA), which is faster and rounds only once.
      integer, intent(in) :: n
      real(dp), intent(in) :: x(n)
      real(dp), intent(in) :: y(n)
      real(dp) :: s

      integer, parameter :: nsum = 8
      integer :: i, k, m
      real(dp) :: p(nsum)

      p = zero
      m = n - mod(n, nsum)
      do i = 0, m - 1, nsum
         do k = 1, nsum
            p(k) = p(k) + x(i + k)*y(i + k)
         end do
      end do
      s = ((p(1) + p(5)) + (p(3) + p(7))) + ((p(2) + p(6)) + (p(4) + p(8)))
      do i = m + 1, n
         s = s + x(i)*y(i)
      end do
   end function dot

   pure function iamax(n, x) result(imax)
   !! Index of the first element with the largest absolute value.
      integer, intent(in) :: n
      real(dp), intent(in) :: x(n)
      integer :: imax

      integer :: i
      real(dp) :: xmax

      imax = 1
      xmax = abs(x(1))
      do i = 2, n
         if (abs(x(i)) > xmax) then
            imax = i
            xmax = abs(x(i))
         end if
      end do
   end function iamax

   pure function norm(n, x) result(s)
   !! Euclidean norm, without overflow or harmful underflow.
      integer, intent(in) :: n
      real(dp), intent(in) :: x(n)
      real(dp) :: s

      real(dp), parameter :: smin = 1.0e-280_dp, smax = 1.0e300_dp
      real(dp) :: xmax

      s = dot(n, x, x)
      if (s > smin .and. s < smax) then
         s = sqrt(s)
      else if (s == s) then
         xmax = max(zero, maxval(abs(x)))   ! `maxval` is negative if `n == 0`
         if (xmax > zero .and. xmax <= huge(xmax)) then
            s = xmax*sqrt(sum((x/xmax)**2))
         else
            s = xmax
         end if
      end if
   end function norm

end module daskr_vector
