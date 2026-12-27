module preconditioner_expected
!! The results of the original preconditioners for the calls of [[test_preconditioners]],
!! from `test/preconditioners_expected.txt`. `scripts/make_reference.sh` writes this file:
!! it compiles the test with another version of this module,
!! `scripts/original_preconditioners.f90`, which calls the original code and records what
!! it returns.

   use iso_fortran_env, only: int64, real64
   use daskr, only: ilu_options
   implicit none
   integer, parameter :: dp = real64
   private

   public :: banded_expected, ilu_expected, rb_expected

   character(len=*), parameter :: expected_file = 'test/preconditioners_expected.txt'
   integer :: unit = 0
   logical :: opened = .false.

contains

   impure subroutine banded_expected(neq, ml, mu, x, ierr, sol)
   !! Solutions for the right-hand sides `x`.
      integer, intent(in) :: neq, ml, mu
      real(dp), intent(in) :: x(:, :)
      integer, intent(out) :: ierr
      real(dp), intent(out) :: sol(:, :)
      integer :: nre
      call read_expected('banded', ierr, nre, sol)
   end subroutine banded_expected

   impure subroutine ilu_expected(neq, mx, o, x, ierr, sol, nre)
   !! Solutions for the right-hand sides `x`, and the number of residuals of the setup.
      integer, intent(in) :: neq, mx
      type(ilu_options), intent(in) :: o
      real(dp), intent(in) :: x(:, :)
      integer, intent(out) :: ierr, nre
      real(dp), intent(out) :: sol(:, :)
      call read_expected('ilu', ierr, nre, sol)
   end subroutine ilu_expected

   impure subroutine rb_expected(grouped, mx, my, ns, nsd, nxg, nyg, x, ierr, sol)
   !! Solutions for the right-hand sides `x`, with block-grouping or without.
      logical, intent(in) :: grouped
      integer, intent(in) :: mx, my, ns, nsd, nxg, nyg
      real(dp), intent(in) :: x(:, :)
      integer, intent(out) :: ierr
      real(dp), intent(out) :: sol(:, :)
      integer :: nre
      call read_expected(merge('rbg', 'rbd', grouped), ierr, nre, sol)
   end subroutine rb_expected

   impure subroutine read_expected(tag, ierr, nre, sol)
   !! The next result; its tag and size must match.
      character(len=*), intent(in) :: tag
      integer, intent(out) :: ierr, nre
      real(dp), intent(out) :: sol(:, :)
      character(len=8) :: tag_read
      integer :: n1, n2, ios
      integer(int64) :: r(size(sol))
      if (.not. opened) then
         open (newunit=unit, file=expected_file, status='old', action='read', iostat=ios)
         if (ios /= 0) then
            print '(a)', 'test_preconditioners: cannot open '//expected_file// &
               ' (run from the root of the repository)'
            error stop 1
         end if
         opened = .true.
      end if
      read (unit, *, iostat=ios) tag_read, ierr, nre, n1, n2
      if (ios /= 0 .or. tag_read /= tag .or. n1 /= size(sol, 1) &
          .or. n2 /= size(sol, 2)) then
         print '(a)', 'test_preconditioners: the record of '//expected_file// &
            ' is not "'//tag//'": the cases changed (run scripts/make_reference.sh)'
         error stop 1
      end if
      read (unit, '(*(z16,1x))') r
      sol = reshape(transfer(r, 0.0_dp, size(sol)), shape(sol))
   end subroutine read_expected

end module preconditioner_expected
