module api_expected
!! The results of the original DASKR for the calls of [[test_api]], from
!! `test/api_expected.txt`. `scripts/make_reference.sh` writes this file: it compiles the
!! test with another version of this module, `scripts/original_api.f90`, which calls the
!! original code and records what it returns.

   use iso_fortran_env, only: int64, real64
   use api_problems, only: case_t, expected_t
   implicit none
   integer, parameter :: dp = real64
   private

   public :: original_t

   type :: original_t
   !! The original solver of one case. Here, only its results.
   contains
      procedure :: setup
      procedure :: call_solver
      procedure :: set_max_step
      procedure :: set_max_order
   end type original_t

   character(len=*), parameter :: expected_file = 'test/api_expected.txt'
   integer :: unit = 0
   logical :: opened = .false.

contains

   impure subroutine setup(self, c)
   !! Begins the case `c`, with its initial values.
      class(original_t), intent(inout) :: self
      type(case_t), intent(in) :: c
   end subroutine setup

   impure subroutine set_max_step(self, hmax)
      class(original_t), intent(inout) :: self
      real(dp), intent(in) :: hmax
   end subroutine set_max_step

   impure subroutine set_max_order(self, max_order)
      class(original_t), intent(inout) :: self
      integer, intent(in) :: max_order
   end subroutine set_max_order

   impure subroutine call_solver(self, name, tout, step, ic_only, tstop, e)
   !! The result of the next call. The name of its record must be `name`.
      class(original_t), intent(inout) :: self
      character(len=*), intent(in) :: name
      real(dp), intent(in) :: tout
      logical, intent(in) :: step
         !! Return after each step.
      logical, intent(in) :: ic_only
         !! Only compute the initial conditions.
      real(dp), intent(in), optional :: tstop
      type(expected_t), intent(out) :: e

      character(len=256) :: line
      integer :: ints(18), nrtol, natol, neq, nrt, ios, n
      integer(int64), allocatable :: r(:)
      real(dp), allocatable :: x(:)

      if (.not. opened) then
         open (newunit=unit, file=expected_file, status='old', action='read', iostat=ios)
         if (ios /= 0) then
            print '(a)', 'test_api: cannot open '//expected_file// &
               ' (run from the root of the repository)'
            error stop 1
         end if
         opened = .true.
      end if
      read (unit, '(a)', iostat=ios) line
      if (ios /= 0 .or. trim(line) /= name) then
         print '(a)', 'test_api: the record of '//expected_file//' is not "'//name// &
            '": the cases changed (run scripts/make_reference.sh)'
         error stop 1
      end if
      read (unit, '(a)') line
      read (line, *) ints
      nrtol = ints(15)
      natol = ints(16)
      neq = ints(17)
      nrt = ints(18)
      e%idid = ints(1)
      e%detail = ints(2)
      e%counters = ints(3:12)
      e%k = ints(13)
      e%kold = ints(14)
      allocate (e%jroot(nrt))
      if (nrt > 0) read (line, *) ints, e%jroot
      n = 5 + nrtol + natol + 2*neq
      allocate (r(n))
      read (unit, '(*(z16,1x))') r
      x = transfer(r, 0.0_dp, n)
      e%h = x(1)
      e%tn = x(2)
      e%hold = x(3)
      e%t = x(4)
      e%rtol = x(6:5 + nrtol)
      e%atol = x(6 + nrtol:5 + nrtol + natol)
      e%y = x(6 + nrtol + natol:5 + nrtol + natol + neq)
      e%ydot = x(6 + nrtol + natol + neq:n)
   end subroutine call_solver

end module api_expected
