module interleaved_m
!! Procedures for [[test_interleaved]]: two problems with different options, integrated
!! with [[daskr_solver]] one after the other, and then call by call in alternation.

   use iso_c_binding, only: c_f_pointer, c_loc, c_ptr
   use iso_fortran_env, only: int64, real64
   use daskr, only: banded_solver, daskr_config, daskr_solver, daskr_statistics, &
                    daskr_status, DASKR_IC_ALGEBRAIC, DASKR_ROOT_FOUND, &
                    DASKR_TOUT_REACHED, DASKR_TSTOP_REACHED
   implicit none
   integer, parameter :: dp = real64
   real(dp), parameter :: zero = 0.0_dp
   real(dp), parameter :: one = 1.0_dp
   private

   integer, parameter :: maxcalls = 5000

   type :: chain_t
   !! User data of the banded chain.
      integer :: n = 0
         !! Number of equations.
      real(dp) :: rate = zero
         !! Diffusion rate.
   end type chain_t

   type :: problem_t
      integer :: id = 0
         !! 1 = Robertson, with roots, constraints and ID array; 2 = banded chain.
      integer :: neq = 0
      integer :: nrt = 0
      integer :: ncalls = 0
      integer :: nroots = 0
      type(daskr_status) :: status
         !! Status of the last call.
      type(daskr_solver) :: solver
      type(chain_t), allocatable :: chain
         !! User data of problem 2.
      real(dp) :: t = zero
      real(dp) :: tout = zero
      real(dp) :: tend = zero
      real(dp) :: dtout = zero
      logical :: multiply = .false.
      logical :: finished = .false.
      real(dp), allocatable :: y(:), ydot(:)
      integer, allocatable :: jroot(:)
      real(dp), allocatable :: log(:, :)
   end type problem_t

   public :: problem_t, setup, advance, same_log

contains

   pure subroutine res1(neq, t, y, ydot, cj, delta, ierr, data)
   !! Robertson's problem.
      integer, intent(in) :: neq
      real(dp), intent(in) :: t
      real(dp), intent(in) :: y(neq)
      real(dp), intent(in) :: ydot(neq)
      real(dp), intent(in) :: cj
      real(dp), intent(out) :: delta(neq)
      integer, intent(inout) :: ierr
      type(c_ptr), value :: data
      delta(1) = -0.04_dp*y(1) + 1.0e4_dp*y(2)*y(3) - ydot(1)
      delta(2) = 0.04_dp*y(1) - 1.0e4_dp*y(2)*y(3) - 3.0e7_dp*y(2)**2 - ydot(2)
      delta(3) = y(1) + y(2) + y(3) - one
   end subroutine res1

   pure subroutine rt1(neq, t, y, ydot, nroots, rval, ierr, data)
      integer, intent(in) :: neq
      real(dp), intent(in) :: t
      real(dp), intent(in) :: y(neq)
      real(dp), intent(in) :: ydot(neq)
      integer, intent(in) :: nroots
      real(dp), intent(out) :: rval(nroots)
      integer, intent(inout) :: ierr
      type(c_ptr), value :: data
      rval(1) = y(1) - 1.0e-4_dp
      rval(2) = y(3) - 1.0e-2_dp
   end subroutine rt1

   impure subroutine res2(neq, t, y, ydot, cj, delta, ierr, data)
   !! Diffusion in a chain with zero boundary values, with the rate of the user data.
      integer, intent(in) :: neq
      real(dp), intent(in) :: t
      real(dp), intent(in) :: y(neq)
      real(dp), intent(in) :: ydot(neq)
      real(dp), intent(in) :: cj
      real(dp), intent(out) :: delta(neq)
      integer, intent(inout) :: ierr
      type(c_ptr), value :: data
      type(chain_t), pointer :: d
      integer :: i, n
      call c_f_pointer(data, d)
      n = d%n
      do i = 1, n
         delta(i) = -2*y(i) - ydot(i)/d%rate
         if (i > 1) delta(i) = delta(i) + y(i - 1)
         if (i < n) delta(i) = delta(i) + y(i + 1)
      end do
   end subroutine res2

   pure subroutine rt2(neq, t, y, ydot, nroots, rval, ierr, data)
      integer, intent(in) :: neq
      real(dp), intent(in) :: t
      real(dp), intent(in) :: y(neq)
      real(dp), intent(in) :: ydot(neq)
      integer, intent(in) :: nroots
      real(dp), intent(out) :: rval(nroots)
      integer, intent(inout) :: ierr
      type(c_ptr), value :: data
      rval(1) = y(1) - 0.5_dp
   end subroutine rt2

   impure subroutine setup(p, id)
   !! Initial state of problem `id`, and the solver, initialized and started.
      type(problem_t), intent(out), target :: p
      integer, intent(in) :: id

      integer :: n
      type(daskr_config) :: config

      p%id = id
      select case (id)
      case (1)
         ! Robertson. Consistent initialization with the algebraic components
         ! (`DASKR_IC_ALGEBRAIC`), non-negativity, algebraic variables excluded from the
         ! error test, dense matrix by differences, vector tolerances, interval output,
         ! two roots.
         p%neq = 3
         p%nrt = 2
         n = p%neq
         allocate (p%y(n), p%ydot(n), p%jroot(p%nrt))
         p%y = [one, zero, zero]
         p%ydot = [zero, zero, zero]
         config%rtol = spread(1.0e-6_dp, 1, n)
         config%atol = [1.0e-8_dp, 1.0e-14_dp, 1.0e-6_dp]
         config%nonnegative = .true.
         config%initial_conditions = DASKR_IC_ALGEBRAIC
         config%algebraic = [.false., .false., .true.]
         config%exclude_algebraic = .true.
         p%t = zero
         p%tout = 0.4_dp
         p%tend = 4.0e10_dp
         p%multiply = .true.
         p%dtout = 10.0_dp
         p%status = p%solver%initialize(res1, p%neq, config, roots=rt1, nroots=p%nrt)
      case default
         ! Banded chain. Constraint checking in the initial values (`constraints`),
         ! algebraic variables excluded from the error test (all differential), maximum
         ! order 3, band matrix by differences, tstop, intermediate output, hmax, one
         ! root.
         n = 6
         p%neq = n
         p%nrt = 1
         allocate (p%y(n), p%ydot(n), p%jroot(p%nrt))
         allocate (p%chain)
         p%chain%rate = 5.0_dp
         p%chain%n = n
         p%y = one
         p%ydot = zero
         p%ydot(1) = -p%chain%rate
         p%ydot(n) = -p%chain%rate
         p%ydot(2:n - 1) = zero
         config%rtol = [1.0e-7_dp]
         config%atol = [1.0e-9_dp]
         config%hmax = 0.2_dp
         config%max_order = 3
         allocate (config%constraints(n), config%algebraic(n))
         config%constraints = 1
         config%algebraic = .false.
         config%exclude_algebraic = .true.
         p%t = zero
         p%tout = 0.3_dp
         p%tend = 1.2_dp
         p%dtout = 0.3_dp
         p%status = p%solver%initialize(res2, p%neq, config, roots=rt2, nroots=p%nrt, &
                                        linear_solver=banded_solver(1, 1), &
                                        data=c_loc(p%chain))
      end select
      if (.not. p%status%ok()) error stop trim(p%status%message())
      p%status = p%solver%start(p%t, p%y, p%ydot)
      if (.not. p%status%ok()) error stop trim(p%status%message())
      allocate (p%log(2 + 2*p%neq + p%nrt + 13, maxcalls))
      p%log = zero

   end subroutine setup

   impure subroutine advance(p)
   !! One call to `daskr` with problem `p`, and log of the result.
      type(problem_t), intent(inout) :: p

      integer :: k, nlog
      type(daskr_statistics) :: stats

      if (p%finished) return

      ! Problem 1: to `tout`. Problem 2: one step towards `tout`, not beyond `tstop`.
      select case (p%id)
      case (1)
         p%status = p%solver%solve(p%tout, p%t, p%y, p%ydot, roots=p%jroot)
      case default
         p%status = p%solver%step(p%tout, p%t, p%y, p%ydot, tstop=p%tend, roots=p%jroot)
      end select

      p%ncalls = p%ncalls + 1
      if (p%ncalls > maxcalls) error stop 'too many calls'
      nlog = size(p%log, 1)
      k = 0
      stats = p%solver%statistics()
      p%log(k + 1, p%ncalls) = p%status%code
      p%log(k + 2, p%ncalls) = p%t
      k = 2
      p%log(k + 1:k + p%neq, p%ncalls) = p%y
      k = k + p%neq
      p%log(k + 1:k + p%neq, p%ncalls) = p%ydot
      k = k + p%neq
      p%log(k + 1:k + p%nrt, p%ncalls) = p%jroot
      k = k + p%nrt
      p%log(k + 1, p%ncalls) = stats%h_next
      p%log(k + 2, p%ncalls) = stats%tn
      p%log(k + 3, p%ncalls) = stats%h_last
      p%log(k + 4:k + 13, p%ncalls) = real([int(stats%order_next, int64), &
                                            int(stats%order_last, int64), stats%nst, &
                                            stats%nre, stats%nje, stats%netf, &
                                            stats%ncfn, stats%ncfl, stats%nni, &
                                            stats%nrte], dp)
      if (k + 13 /= nlog) error stop 'log size'

      if (.not. p%status%ok()) then
         print '(a, i0, a, i0, a, a)', 'problem ', p%id, ': status = ', p%status%code, &
            ' ', trim(p%status%message())
         error stop 'integration failed'
      end if

      select case (p%status%code)
      case (DASKR_ROOT_FOUND)
         p%nroots = p%nroots + 1
      case (DASKR_TOUT_REACHED, DASKR_TSTOP_REACHED)
         if (p%t >= p%tend) then
            p%finished = .true.
         else if (p%multiply) then
            p%tout = min(p%tout*p%dtout, p%tend)
         else
            p%tout = min(p%tout + p%dtout, p%tend)
         end if
      end select

   end subroutine advance

   impure logical function same_log(a, b)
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

   type(problem_t), target :: a1, b1, a2, b2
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
