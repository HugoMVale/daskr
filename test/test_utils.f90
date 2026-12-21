module test_utils
!! Helpers shared by the tests: failure counting and the small test problems.
   use iso_fortran_env, only: int64, real64
   implicit none
   private

   integer, parameter :: dp = real64

   public :: nfail, check, fail, finish, same_bits, same_array
   public :: neq_of, core_res, core_jac, core_roots

   integer :: nfail = 0
      !! Number of failed checks so far.

contains

   impure subroutine fail(msg)
   !! Records a failure and prints `msg`.
      character(len=*), intent(in) :: msg
      nfail = nfail + 1
      print '(2a)', 'FAIL: ', msg
   end subroutine fail

   impure subroutine check(ok, msg)
   !! Records a failure, and prints `msg`, if `ok` is false.
      logical, intent(in) :: ok
      character(len=*), intent(in) :: msg
      if (.not. ok) call fail(msg)
   end subroutine check

   impure subroutine finish(name)
   !! Stops the program with an error if a check failed.
      character(len=*), intent(in) :: name
      if (nfail > 0) then
         print '(a,": ",i0," check(s) failed")', name, nfail
         error stop 1
      end if
   end subroutine finish

   pure elemental logical function same_bits(a, b)
   !! `a` and `b` are equal bit by bit.
      real(dp), intent(in) :: a, b
      same_bits = transfer(a, 0_int64) == transfer(b, 0_int64)
   end function same_bits

   pure function same_array(a, b) result(ok)
   !! The arrays have the same size and are equal bit by bit.
      real(dp), intent(in) :: a(:), b(:)
      logical :: ok
      ok = size(a) == size(b)
      if (.not. ok) return
      ok = all(same_bits(a, b))
   end function same_array

   ! ---------------------------------------------------------------------------------
   ! Test problems `G(t, y, ydot) = 0`, selected by `id`:
   !   1  Robertson (3 equations, DAE)
   !   2  Van der Pol, stiff (2)
   !   3  Heat equation, 10 points (10)
   !   4  Linear DAE (2)
   !   5  No consistent initial value (2)
   ! ---------------------------------------------------------------------------------

   pure integer function neq_of(id)
   !! Number of equations of problem `id`.
      integer, intent(in) :: id
      select case (id)
      case (1)
         neq_of = 3
      case (3)
         neq_of = 10
      case default
         neq_of = 2
      end select
   end function neq_of

   pure subroutine core_res(id, t, y, ydot, delta)
   !! Residual of problem `id`.
      integer, intent(in) :: id
      real(dp), intent(in) :: t, y(*), ydot(*)
      real(dp), intent(out) :: delta(*)
      integer :: i
      real(dp) :: l, r
      select case (id)
      case (1)
         delta(1) = ydot(1) + 0.04_dp*y(1) - 1.0e4_dp*y(2)*y(3)
         delta(2) = ydot(2) - 0.04_dp*y(1) + 1.0e4_dp*y(2)*y(3) + 3.0e7_dp*y(2)**2
         delta(3) = y(1) + y(2) + y(3) - 1.0_dp
      case (2)
         delta(1) = ydot(1) - y(2)
         delta(2) = 0.01_dp*ydot(2) - ((1.0_dp - y(1)**2)*y(2) - y(1))
      case (3)
         do i = 1, 10
            l = 0.0_dp
            r = 0.0_dp
            if (i > 1) l = y(i - 1)
            if (i < 10) r = y(i + 1)
            delta(i) = ydot(i) - 10.0_dp*(l - 2.0_dp*y(i) + r) - 0.0_dp*t
         end do
      case (5)
         delta(1) = ydot(1) + y(1)
         delta(2) = y(2)**2 + 1.0_dp
      case default
         delta(1) = ydot(1) + y(1) - y(2)
         delta(2) = y(2) - 2.0_dp*y(1)
      end select
   end subroutine core_res

   pure subroutine core_jac(id, y, cj, pd)
   !! Dense iteration matrix `dG/dy + cj dG/dydot` of problem `id`.
      integer, intent(in) :: id
      real(dp), intent(in) :: y(*), cj
      real(dp), intent(out) :: pd(:, :)
      integer :: i
      pd = 0.0_dp
      select case (id)
      case (1)
         pd(1, :) = [0.04_dp + cj, -1.0e4_dp*y(3), -1.0e4_dp*y(2)]
         pd(2, :) = [-0.04_dp, 1.0e4_dp*y(3) + 6.0e7_dp*y(2) + cj, 1.0e4_dp*y(2)]
         pd(3, :) = 1.0_dp
      case (2)
         pd(1, :) = [cj, -1.0_dp]
         pd(2, :) = [2.0_dp*y(1)*y(2) + 1.0_dp, 0.01_dp*cj - (1.0_dp - y(1)**2)]
      case (3)
         do i = 1, 10
            pd(i, i) = cj + 20.0_dp
            if (i > 1) pd(i, i - 1) = -10.0_dp
            if (i < 10) pd(i, i + 1) = -10.0_dp
         end do
      case default
         pd(1, :) = [1.0_dp + cj, -1.0_dp]
         pd(2, :) = [-2.0_dp, 1.0_dp]
      end select
   end subroutine core_jac

   pure subroutine core_roots(id, y, nr, rval)
   !! Root functions of problem `id`; `nr` of them are used (at most 2).
      integer, intent(in) :: id, nr
      real(dp), intent(in) :: y(*)
      real(dp), intent(out) :: rval(*)
      select case (id)
      case (1)
         rval(1) = y(1) - 0.98_dp
         if (nr > 1) rval(2) = y(3) - 1.0e-3_dp
      case (2)
         rval(1) = y(1)
         if (nr > 1) rval(2) = y(2) + 0.3_dp
      case (3)
         rval(1) = y(5) - 0.2_dp
         if (nr > 1) rval(2) = y(1) - 0.3_dp
      case default
         rval(1) = y(1) - 5.0_dp
      end select
   end subroutine core_roots

end module test_utils
