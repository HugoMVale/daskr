module interleaved_m
!! Procedures for [[test_interleaved]]: two problems with different options, integrated
!! with [[daskr]] one after the other, and then call by call in alternation.

   use daskr_kinds, only: dp, zero, one
   use daskr, only: ddaskr
   implicit none
   private

   integer, parameter :: maxcalls = 5000

   type :: problem_t
      integer :: id = 0
         !! 1 = Robertson, with roots, constraints and ID array; 2 = banded chain.
      integer :: neq = 0
      integer :: nrt = 0
      integer :: lrw = 0
      integer :: liw = 0
      integer :: idid = 0
      integer :: ncalls = 0
      integer :: nroots = 0
      integer :: info(20) = 0
      real(dp) :: t = zero
      real(dp) :: tout = zero
      real(dp) :: tend = zero
      real(dp) :: dtout = zero
      logical :: multiply = .false.
      logical :: finished = .false.
      real(dp), allocatable :: y(:), ydot(:), rtol(:), atol(:), rwork(:), rpar(:)
      integer, allocatable :: iwork(:), ipar(:), jroot(:)
      real(dp), allocatable :: log(:, :)
   end type problem_t

   public :: problem_t, setup, advance, same_log

contains

   subroutine res1(t, y, ydot, cj, delta, ires, rpar, ipar)
   !! Robertson's problem.
      real(dp), intent(in) :: t
      real(dp), intent(in) :: y(*)
      real(dp), intent(in) :: ydot(*)
      real(dp), intent(in) :: cj
      real(dp), intent(out) :: delta(*)
      integer, intent(inout) :: ires
      real(dp), intent(inout) :: rpar(*)
      integer, intent(inout) :: ipar(*)
      delta(1) = -0.04_dp*y(1) + 1.0e4_dp*y(2)*y(3) - ydot(1)
      delta(2) = 0.04_dp*y(1) - 1.0e4_dp*y(2)*y(3) - 3.0e7_dp*y(2)**2 - ydot(2)
      delta(3) = y(1) + y(2) + y(3) - one
   end subroutine res1

   subroutine rt1(neq, t, y, ydot, nrt, rval, rpar, ipar)
      integer, intent(in) :: neq
      real(dp), intent(in) :: t
      real(dp), intent(in) :: y(*)
      real(dp), intent(in) :: ydot(*)
      integer, intent(in) :: nrt
      real(dp), intent(out) :: rval(*)
      real(dp), intent(inout) :: rpar(*)
      integer, intent(inout) :: ipar(*)
      rval(1) = y(1) - 1.0e-4_dp
      rval(2) = y(3) - 1.0e-2_dp
   end subroutine rt1

   subroutine res2(t, y, ydot, cj, delta, ires, rpar, ipar)
   !! Diffusion in a chain with zero boundary values, rate `rpar(1)`.
      real(dp), intent(in) :: t
      real(dp), intent(in) :: y(*)
      real(dp), intent(in) :: ydot(*)
      real(dp), intent(in) :: cj
      real(dp), intent(out) :: delta(*)
      integer, intent(inout) :: ires
      real(dp), intent(inout) :: rpar(*)
      integer, intent(inout) :: ipar(*)
      integer :: i, n
      n = ipar(1)
      do i = 1, n
         delta(i) = -2*y(i) - ydot(i)/rpar(1)
         if (i > 1) delta(i) = delta(i) + y(i - 1)
         if (i < n) delta(i) = delta(i) + y(i + 1)
      end do
   end subroutine res2

   subroutine rt2(neq, t, y, ydot, nrt, rval, rpar, ipar)
      integer, intent(in) :: neq
      real(dp), intent(in) :: t
      real(dp), intent(in) :: y(*)
      real(dp), intent(in) :: ydot(*)
      integer, intent(in) :: nrt
      real(dp), intent(out) :: rval(*)
      real(dp), intent(inout) :: rpar(*)
      integer, intent(inout) :: ipar(*)
      rval(1) = y(1) - 0.5_dp
   end subroutine rt2

   subroutine jdum(t, y, ydot, pd, cj, rpar, ipar)
   !! Dummy Jacobian routine, never called: the Jacobian is computed internally.

      real(dp), intent(in) :: t
      real(dp), intent(in) :: y(*)
      real(dp), intent(in) :: ydot(*)
      real(dp), intent(inout) :: pd(*)
      real(dp), intent(in) :: cj
      real(dp), intent(inout) :: rpar(*)
      integer, intent(inout) :: ipar(*)

   end subroutine jdum

   subroutine psdum(neq, t, y, ydot, savr, wk, cj, wght, rwp, iwp, b, epslin, ierr, &
                         rpar, ipar)
   !! Dummy preconditioner routine, never called: no Krylov method is used.

      integer, intent(in) :: neq
      real(dp), intent(in) :: t
      real(dp), intent(in) :: y(*)
      real(dp), intent(in) :: ydot(*)
      real(dp), intent(in) :: savr(*)
      real(dp), intent(inout) :: wk(*)
      real(dp), intent(in) :: cj
      real(dp), intent(in) :: wght(*)
      real(dp), intent(inout) :: rwp(*)
      integer, intent(inout) :: iwp(*)
      real(dp), intent(inout) :: b(*)
      real(dp), intent(in) :: epslin
      integer, intent(inout) :: ierr
      real(dp), intent(inout) :: rpar(*)
      integer, intent(inout) :: ipar(*)

   end subroutine psdum

   subroutine setup(p, id)
   !! Initial state of problem `id`.
      type(problem_t), intent(out) :: p
      integer, intent(in) :: id

      integer :: i, n

      p%id = id
      select case (id)
      case (1)
         ! Robertson. Consistent initialization with ID array (info(11) = 1),
         ! non-negativity (info(10) = 2), algebraic variables excluded from the error test
         ! (info(16) = 1), dense matrix by differences, vector tolerances, interval
         ! output, two roots.
         p%neq = 3
         p%nrt = 2
         n = p%neq
         p%lrw = 2000
         p%liw = 200
         allocate (p%y(n), p%ydot(n), p%rtol(n), p%atol(n), p%rpar(1), p%ipar(1))
         p%y = [one, zero, zero]
         p%ydot = [zero, zero, zero]
         p%rtol = 1.0e-6_dp
         p%atol = [1.0e-8_dp, 1.0e-14_dp, 1.0e-6_dp]
         p%info(2) = 1
         p%info(10) = 2
         p%info(11) = 1
         p%info(16) = 1
         p%t = zero
         p%tout = 0.4_dp
         p%tend = 4.0e10_dp
         p%multiply = .true.
         p%dtout = 10.0_dp
         allocate (p%iwork(p%liw), p%rwork(p%lrw), p%jroot(p%nrt))
         p%iwork = 0
         p%rwork = zero
         p%iwork(41:43) = [1, 1, -1]
      case default
         ! Banded chain. Constraint checking in the initial condition (info(10) = 1),
         ! algebraic variables excluded from the error test (info(16) = 1, all differential),
         ! maximum order 3, band matrix by differences, tstop, intermediate output, hmax,
         ! one root.
         n = 6
         p%neq = n
         p%nrt = 1
         p%lrw = 2000
         p%liw = 200
         allocate (p%y(n), p%ydot(n), p%rtol(1), p%atol(1), p%rpar(1), p%ipar(1))
         p%rpar(1) = 5.0_dp
         p%ipar(1) = n
         p%y = one
         p%ydot = zero
         p%ydot(1) = -p%rpar(1)
         p%ydot(n) = -p%rpar(1)
         p%ydot(2:n - 1) = zero
         p%rtol = 1.0e-7_dp
         p%atol = 1.0e-9_dp
         p%info(3) = 1
         p%info(4) = 1
         p%info(6) = 1
         p%info(7) = 1
         p%info(9) = 1
         p%info(10) = 1
         p%info(16) = 1
         p%t = zero
         p%tout = 0.3_dp
         p%tend = 1.2_dp
         p%dtout = 0.3_dp
         allocate (p%iwork(p%liw), p%rwork(p%lrw), p%jroot(p%nrt))
         p%iwork = 0
         p%rwork = zero
         p%rwork(1) = p%tend
         p%rwork(2) = 0.2_dp
         p%iwork(1) = 1
         p%iwork(2) = 1
         p%iwork(3) = 3
         ! lid = 41 + neq: constraints in iwork(41:46), ID array in iwork(47:52)
         p%iwork(41:40 + n) = 1
         do i = 1, n
            p%iwork(40 + n + i) = 1
         end do
      end select
      allocate (p%log(2 + 2*p%neq + p%nrt + 13, maxcalls))
      p%log = zero

   end subroutine setup

   subroutine advance(p)
   !! One call to `daskr` with problem `p`, and log of the result.
      type(problem_t), intent(inout) :: p

      integer :: k, nlog

      if (p%finished) return

      select case (p%id)
      case (1)
         call ddaskr(res1, p%neq, p%t, p%y, p%ydot, p%tout, p%info, p%rtol, p%atol, &
                    p%idid, p%rwork, p%lrw, p%iwork, p%liw, p%rpar, p%ipar, jdum, psdum, &
                    rt1, p%nrt, p%jroot)
      case default
         call ddaskr(res2, p%neq, p%t, p%y, p%ydot, p%tout, p%info, p%rtol, p%atol, &
                    p%idid, p%rwork, p%lrw, p%iwork, p%liw, p%rpar, p%ipar, jdum, psdum, &
                    rt2, p%nrt, p%jroot)
      end select

      p%ncalls = p%ncalls + 1
      if (p%ncalls > maxcalls) error stop 'too many calls'
      nlog = size(p%log, 1)
      k = 0
      p%log(k + 1, p%ncalls) = p%idid
      p%log(k + 2, p%ncalls) = p%t
      k = 2
      p%log(k + 1:k + p%neq, p%ncalls) = p%y
      k = k + p%neq
      p%log(k + 1:k + p%neq, p%ncalls) = p%ydot
      k = k + p%neq
      p%log(k + 1:k + p%nrt, p%ncalls) = p%jroot
      k = k + p%nrt
      p%log(k + 1, p%ncalls) = p%rwork(3)
      p%log(k + 2, p%ncalls) = p%rwork(4)
      p%log(k + 3, p%ncalls) = p%rwork(7)
      p%log(k + 4:k + 13, p%ncalls) = real(p%iwork([7, 8, 11, 12, 13, 14, 15, 16, 19, 36]), dp)
      if (k + 13 /= nlog) error stop 'log size'

      if (p%idid < 0) then
         print '(a, i0, a, i0)', 'problem ', p%id, ': idid = ', p%idid
         error stop 'integration failed'
      end if

      ! After the first call, this is a continuation.
      p%info(1) = 1
      ! The initial condition calculation is done only once.
      p%info(11) = 0

      select case (p%idid)
      case (5)
         p%nroots = p%nroots + 1
      case (2, 3)
         if (p%t >= p%tend) then
            p%finished = .true.
         else if (p%multiply) then
            p%tout = min(p%tout*p%dtout, p%tend)
         else
            p%tout = min(p%tout + p%dtout, p%tend)
         end if
      end select

   end subroutine advance

   logical function same_log(a, b)
   !! Bitwise comparison of the logs of two runs of the same problem.
      type(problem_t), intent(in) :: a, b

      integer :: i, j

      same_log = .false.
      if (a%ncalls /= b%ncalls .or. a%nroots /= b%nroots) return
      do j = 1, a%ncalls
         do i = 1, size(a%log, 1)
            if (transfer(a%log(i, j), 0_8) /= transfer(b%log(i, j), 0_8)) then
               print '(a, i0, a, i0, a, i0)', 'problem ', a%id, &
                  ': first difference at call ', j, ' entry ', i
               print '(es24.16, 1x, es24.16)', a%log(i, j), b%log(i, j)
               return
            end if
         end do
      end do
      same_log = .true.

   end function same_log

end module interleaved_m

program test_interleaved
!! The state of [[daskr]] between calls must not be shared among integrations: two
!! integrations with different options, run one after the other or call by call in
!! alternation, must give bitwise identical results.

   use interleaved_m, only: problem_t, setup, advance, same_log
   implicit none

   type(problem_t) :: a1, b1, a2, b2
   logical :: ok

   ! One after the other
   call setup(a1, 1)
   do while (.not. a1%finished)
      call advance(a1)
   end do
   call setup(b1, 2)
   do while (.not. b1%finished)
      call advance(b1)
   end do

   ! Interleaved, call by call
   call setup(a2, 1)
   call setup(b2, 2)
   do while (.not. (a2%finished .and. b2%finished))
      call advance(a2)
      call advance(b2)
   end do

   print '(a, i0, a, i0, a)', 'problem 1: ', a1%ncalls, ' calls, ', a1%nroots, ' roots'
   print '(a, i0, a, i0, a)', 'problem 2: ', b1%ncalls, ' calls, ', b1%nroots, ' roots'

   ok = .true.
   if (a1%nroots == 0 .or. b1%nroots == 0) then
      print '(a)', 'FAIL: the problems must find roots'
      ok = .false.
   end if
   if (.not. same_log(a1, a2)) then
      print '(a)', 'FAIL: problem 1 differs when interleaved'
      ok = .false.
   end if
   if (.not. same_log(b1, b2)) then
      print '(a)', 'FAIL: problem 2 differs when interleaved'
      ok = .false.
   end if

   if (.not. ok) error stop 1
   print '(a)', 'OK'

end program test_interleaved
