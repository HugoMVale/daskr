module krylov_expected
!! The results of the original DSLVK for the linear systems of [[test_krylov_solver]],
!! from `test/krylov_expected.txt`. `scripts/make_reference.sh` writes this file: it
!! compiles the test with another version of this module, `scripts/original_krylov.f90`,
!! which calls the original code and records what it returns.

   use iso_fortran_env, only: int64, real64
   use krylov_problem, only: neq
   implicit none
   integer, parameter :: dp = real64
   private

   public :: solve_expected

   character(len=*), parameter :: expected_file = 'test/krylov_expected.txt'
   integer :: unit = 0
   logical :: opened = .false.

contains

   impure subroutine solve_expected(name, maxl, kmp, nrmax, epslin, a, res_fail_at, &
                                    ps_fail_at, ps_fail_code, flags, x)
   !! The next result. The name of its record must be `name`.
      character(len=*), intent(in) :: name
      integer, intent(in) :: maxl, kmp, nrmax
      real(dp), intent(in) :: epslin, a
      integer, intent(in) :: res_fail_at, ps_fail_at, ps_fail_code
      integer, intent(out) :: flags(6)
         !! `ires`, `ierr`, `nli`, `nps`, `ncfl`, `nre`
      real(dp), intent(out) :: x(neq)

      character(len=80) :: line
      integer(int64) :: r(neq)
      integer :: ios

      if (.not. opened) then
         open (newunit=unit, file=expected_file, status='old', action='read', iostat=ios)
         if (ios /= 0) then
            print '(a)', 'test_krylov_solver: cannot open '//expected_file// &
               ' (run from the root of the repository)'
            error stop 1
         end if
         opened = .true.
      end if
      read (unit, '(a)', iostat=ios) line
      if (ios /= 0 .or. trim(line) /= name) then
         print '(a)', 'test_krylov_solver: the record of '//expected_file// &
            ' is not "'//name//'": the cases changed (run scripts/make_reference.sh)'
         error stop 1
      end if
      read (unit, *) flags
      read (unit, '(*(z16,1x))') r
      x = transfer(r, 0.0_dp, neq)
   end subroutine solve_expected

end module krylov_expected
