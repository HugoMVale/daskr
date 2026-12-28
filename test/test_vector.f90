program test_vector
!! The vector operations of `daskr_vector`: zero length, first maximum, dot products of
!! all lengths around the number of partial sums, and norms that would overflow or underflow without scaling.
   use daskr_vector, only: axpy, dot, iamax, norm
   use iso_fortran_env, only: real64
   use test_utils, only: check, finish
   implicit none

   integer, parameter :: dp = real64
   real(dp), parameter :: small = 1.0e-200_dp, large = 1.0e200_dp
   real(dp) :: x(3), y(3)
   integer :: i, n

   x = [3.0_dp, -4.0_dp, 4.0_dp]
   y = 1
   call axpy(3, 2.0_dp, x, y)
   call check(all(abs(y - [7.0_dp, -7.0_dp, 9.0_dp]) < 1.0e-14_dp), 'axpy')
   call check(iamax(3, x) == 2, 'iamax: first of two')
   call check(abs(dot(2, x, x) - 25) < 1.0e-13_dp, 'dot')
   call check(abs(dot(0, x, x)) <= 0, 'dot: zero length')
   do n = 1, 40
      ! 1*1 + 2*2 + ... + n*n: exact in floating point
      associate (v => [(real(i, dp), i=1, n)])
         call check(abs(dot(n, v, v) - n*(n + 1)*(2*n + 1)/6) <= 0, 'dot: length')
      end associate
   end do
   call check(abs(norm(2, x) - 5) < 1.0e-14_dp, 'norm')
   call check(abs(norm(0, x)) <= 0, 'norm: zero length')
   call check(abs(norm(2, small*x)/(5*small) - 1) < 1.0e-14_dp, 'norm: small')
   call check(abs(norm(2, large*x)/(5*large) - 1) < 1.0e-14_dp, 'norm: large')
   x = 0
   call check(abs(norm(3, x)) <= 0, 'norm: zero vector')
   call finish('test_vector')

end program test_vector
