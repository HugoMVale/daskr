module after_root_m
!! Problems for [[test_after_root]].

   use iso_c_binding, only: c_ptr
   use iso_fortran_env, only: real64
   implicit none
   integer, parameter :: dp = real64
   private

   public :: problem, functions, kinds, levels

   integer :: kinds(2) = 1
      !! Root functions, see [[functions]].
   real(dp) :: levels(2) = 0

contains

   pure subroutine problem(neq, t, y, ydot, cj, delta, ierr, data)
   !! `y(1) = exp(-2*t)`, `y(2) = cos(t)`, `y(3) = sin(t)`
      integer, intent(in) :: neq
      real(dp), intent(in) :: t, y(neq), ydot(neq), cj
      real(dp), intent(out) :: delta(neq)
      integer, intent(inout) :: ierr
      type(c_ptr), value :: data

      delta(1) = ydot(1) + 2*y(1)
      delta(2) = ydot(2) + y(3)
      delta(3) = ydot(3) - y(2)
   end subroutine problem

   pure subroutine functions(neq, t, y, ydot, nroots, rval, ierr, data)
      integer, intent(in) :: neq
      real(dp), intent(in) :: t, y(neq), ydot(neq)
      integer, intent(in) :: nroots
      real(dp), intent(out) :: rval(nroots)
      integer, intent(inout) :: ierr
      type(c_ptr), value :: data

      integer :: i

      do i = 1, nroots
         select case (kinds(i))
         case (1)
            rval(i) = y(1) - levels(i)
         case (2)
            rval(i) = y(2) - levels(i)
         case (3)
            rval(i) = t - levels(i)
         case (4) ! stays zero
            rval(i) = max(0.0_dp, levels(i) - t)
         case (5) ! touches zero, and has a root at 1.5*level
            rval(i) = (t - levels(i))**2*(1.5_dp*levels(i) - t)
         case (6) ! zero in an interval, then a change of sign
            rval(i) = min(0.0_dp, t - levels(i)) + max(0.0_dp, t - 1.5_dp*levels(i))
         case default
            rval(i) = 1
         end select
      end do
   end subroutine functions

end module after_root_m

program test_after_root
!! The search after a root: each root is reported once, also if the root function is still
!! zero just after it, because the change of the solution is lost by rounding. DASKR ends
!! with an error there.

   use after_root_m, only: functions, kinds, levels, problem
   use daskr, only: DASKR_ROOT_FOUND, DASKR_STEP_TAKEN, DASKR_TOUT_REACHED, &
      DASKR_ILLEGAL_INPUT, DASKR_TSTOP_REACHED, daskr_config, daskr_solver, daskr_status
   use iso_fortran_env, only: real64
   use test_utils, only: check, finish
   implicit none
   integer, parameter :: dp = real64

   type :: event_t
   !! A return with `DASKR_ROOT_FOUND`.
      real(dp) :: t
      integer :: found(2)
   end type event_t

   real(dp), parameter :: pi = acos(-1.0_dp)
   type(event_t) :: events(20)
   integer :: nevents
   logical :: by_steps
   integer :: k

   do k = 0, 1
      by_steps = k == 1
      call test_small_t()
      call test_next_root()
      call test_stays_zero()
      call test_close_roots()
      call test_touch()
   end do
   call test_at_tout()
   call finish('test_after_root')

contains

   impure subroutine integrate(tend, name)
   !! Integrates from 0 to `tend`, and collects the roots in `events`.
      real(dp), intent(in) :: tend
      character(len=*), intent(in) :: name

      type(daskr_solver) :: s
      type(daskr_config) :: config
      type(daskr_status) :: status
      real(dp) :: t, y(3), ydot(3)
      integer :: calls, found(2)

      nevents = 0
      config%rtol = [1.0e-10_dp]
      config%atol = [1.0e-12_dp]
      config%max_steps = 100000
      status = s%initialize(problem, 3, config, functions, 2)
      status = s%start(0.0_dp, [1.0_dp, 1.0_dp, 0.0_dp], [-2.0_dp, 0.0_dp, 1.0_dp])
      do calls = 1, 10000
         if (by_steps) then
            status = s%step(tend, t, y, ydot, roots=found)
         else
            status = s%solve(tend, t, y, ydot, roots=found)
         end if
         if (status%code == DASKR_ROOT_FOUND .and. nevents < size(events)) then
            nevents = nevents + 1
            events(nevents) = event_t(t, found)
            call check(any(found /= 0), name//': no root')
         else if (status%code /= DASKR_STEP_TAKEN) then
            exit
         end if
      end do
      call check(status%code == DASKR_TOUT_REACHED, name//': end')
   end subroutine integrate

   impure subroutine expect(number, name)
      integer, intent(in) :: number
      character(len=*), intent(in) :: name

      call check(nevents == number, name//': number of roots')
      if (nevents < number) events(nevents + 1:number) = event_t(0.0_dp, [9, 9])
   end subroutine expect

   impure subroutine test_small_t()
   !! One simple root of each function, between 5e-8 and 5e-2, forward and backward.
      real(dp) :: ta, tb, sgn
      integer :: i, j

      kinds = [1, 1]
      do i = 0, 300
         do j = -1, 1, 2
            sgn = j
            ta = sgn*5.0e-8_dp*10**(0.02_dp*i)
            tb = 1.3_dp*ta
            levels = exp(-2*[ta, tb])
            call integrate(sgn, 'small t')
            call expect(2, 'small t')
            call check(all(events(1)%found == [-j, 0]), 'small t: first')
            call check(all(events(2)%found == [0, -j]), 'small t: second')
            call check(abs(events(1)%t - ta) < 1.0e-8_dp, 'small t: t')
         end do
      end do
   end subroutine test_small_t

   impure subroutine test_next_root()
   !! `cos(t)` is almost constant at the first root. The next ones must be found, with the
   !! right direction.
      real(dp) :: ta, exact(5)
      integer :: i, j, n

      kinds = [2, 0]
      do i = 0, 30
         ta = 1.0e-6_dp*10**(0.1_dp*i)
         levels(1) = cos(ta)
         ta = acos(levels(1))
         exact = [ta, 2*pi - ta, 2*pi + ta, 4*pi - ta, 4*pi + ta]
         do j = -1, 1, 2
            call integrate(j*13.5_dp, 'next root')
            ! (Two roots nearer than a step can be missed, but only both)
            n = 1
            call check(events(1)%found(1) == -1, 'next root: first')
            call check(mod(nevents, 2) == 1, 'next root: number')
            do n = 2, nevents
               call check(events(n)%found(1) == -events(n - 1)%found(1), &
                          'next root: direction')
            end do
            if (ta > 0.5_dp) then
               call expect(5, 'next root')
               call check(all(abs(events(1:5)%t - j*exact) < 1.0e-7_dp), 'next root: t')
            end if
         end do
      end do
      ! A larger distance of the second root
      levels(1) = cos(0.7_dp)
      call integrate(6.2_dp, 'next root 2')
      call expect(2, 'next root 2')
      call check(events(2)%found(1) == 1 .and. &
                 abs(events(2)%t - 2*pi + 0.7_dp) < 1.0e-7_dp, 'next root 2: t')
   end subroutine test_next_root

   impure subroutine test_stays_zero()
   !! A function that stays zero has one root, and those of the other one are found.
      kinds = [4, 3]
      levels = [0.3_dp, 0.8_dp]
      call integrate(2.0_dp, 'stays zero')
      call expect(2, 'stays zero')
      call check(all(events(1)%found == [-1, 0]) .and. events(1)%t >= 0.3_dp, &
                 'stays zero: first')
      call check(all(events(2)%found == [0, 1]), 'stays zero: second')
      call check(abs(events(2)%t - 0.8_dp) < 1.0e-13_dp, 'stays zero: t')

      ! Zero, then positive again: this is not a second root
      kinds = [6, 0]
      levels(1) = 1
      call integrate(4.0_dp, 'zero interval')
      call expect(1, 'zero interval')
      call check(events(1)%found(1) == 1, 'zero interval: direction')
   end subroutine test_stays_zero

   impure subroutine test_close_roots()
   !! Two functions with roots at a distance of a few rounding errors: each one is
   !! reported once.
      integer :: i, n(2)

      kinds = [3, 3]
      do i = 0, 400, 5
         levels = 0.7_dp*[1.0_dp, 1 + i*epsilon(1.0_dp)]
         call integrate(1.0_dp, 'close roots')
         call check(nevents == 1 .or. nevents == 2, 'close roots: returns')
         n = [sum(events(1:nevents)%found(1)), sum(events(1:nevents)%found(2))]
         call check(all(n == 1), 'close roots: number')
         call check(all(abs(events(1:nevents)%t - 0.7_dp) < 1.0e-12_dp), 'close roots: t')
      end do
   end subroutine test_close_roots

   impure subroutine test_touch()
   !! Zero without a change of sign at the end of a call; the next root is found.
      type(daskr_solver) :: s
      type(daskr_config) :: config
      type(daskr_status) :: status
      real(dp) :: t, y(3), ydot(3)
      integer :: found(2)

      kinds = [5, 0]
      levels(1) = 0.5_dp
      config%rtol = [1.0e-10_dp]
      config%atol = [1.0e-12_dp]
      config%max_steps = 100000
      status = s%initialize(problem, 3, config, functions, 2)
      status = s%start(0.0_dp, [1.0_dp, 1.0_dp, 0.0_dp], [-2.0_dp, 0.0_dp, 1.0_dp])
      status = s%solve(0.5_dp, t, y, ydot, roots=found)
      call check(status%code == DASKR_ROOT_FOUND .and. abs(t - 0.5_dp) <= 0, &
                 'touch: status')
      status = s%solve(1.0_dp, t, y, ydot, roots=found)
      call check(status%code == DASKR_ROOT_FOUND .and. found(1) == -1, 'touch: next')
      call check(abs(t - 0.75_dp) < 1.0e-13_dp, 'touch: t')
      status = s%solve(1.0_dp, t, y, ydot, roots=found)
      call check(status%code == DASKR_TOUT_REACHED, 'touch: end')
   end subroutine test_touch

   impure subroutine test_at_tout()
   !! A root exactly at `tout`: the next call with the same `tout` says that it is
   !! reached, and only a third one is illegal. A root of the other function just after
   !! `tout` is found later. With `tstop` later than `tout`, equal to it, and just after
   !! it.
      type(daskr_solver) :: s
      type(daskr_config) :: config
      type(daskr_status) :: status
      real(dp) :: t, y(3), ydot(3)
      real(dp), parameter :: tstop(3) = [10.0_dp, 1.0_dp, 1.0_dp + 1.0e-13_dp]
      integer :: found(2), i, j, code

      kinds = [3, 3]
      levels = [1.0_dp, 1.0_dp + 1.0e-15_dp]
      config%rtol = [1.0e-10_dp]
      config%atol = [1.0e-12_dp]
      do i = 1, size(tstop)
         code = merge(DASKR_TSTOP_REACHED, DASKR_TOUT_REACHED, i == 2)
         do j = 0, 1
            by_steps = j == 1
            status = s%initialize(problem, 3, config, functions, 2)
            status = s%start(0.0_dp, [1.0_dp, 1.0_dp, 0.0_dp], [-2.0_dp, 0.0_dp, 1.0_dp])
            call advance(s, status, t, y, ydot, found, 1.0_dp, tstop(i))
            call check(status%code == DASKR_ROOT_FOUND .and. abs(t - 1) <= 0 &
                       .and. all(found == [1, 0]), 'at tout: root')
            ! Illegal input in between changes nothing
            status = s%solve(1.0_dp, t, y, ydot, tstop=0.5_dp)
            call check(status%code == DASKR_ILLEGAL_INPUT, 'at tout: tstop')
            call advance(s, status, t, y, ydot, found, 1.0_dp, tstop(i))
            call check(status%code == code .and. abs(t - 1) <= 0 .and. all(found == 0), &
                       'at tout: again')
            call check(abs(y(1) - exp(-2.0_dp)) < 1.0e-8_dp .and. &
                       abs(ydot(1) + 2*exp(-2.0_dp)) < 1.0e-6_dp, 'at tout: y')
            call advance(s, status, t, y, ydot, found, 1.0_dp, tstop(i))
            call check(status%code == DASKR_ILLEGAL_INPUT .and. status%detail == 19, &
                       'at tout: third call')
            call advance(s, status, t, y, ydot, found, 1.5_dp, 10.0_dp)
            call check(status%code == DASKR_ROOT_FOUND .and. all(found == [0, 1]) &
                       .and. abs(t - 1) < 1.0e-12_dp, 'at tout: other root')
            call advance(s, status, t, y, ydot, found, 1.5_dp, 10.0_dp)
            call check(status%code == DASKR_TOUT_REACHED, 'at tout: end')
         end do
      end do
   end subroutine test_at_tout

   impure subroutine advance(s, status, t, y, ydot, found, tout, tstop)
   !! `solve`, or `step` until it returns something else than a step.
      type(daskr_solver), intent(inout) :: s
      type(daskr_status), intent(out) :: status
      real(dp), intent(out) :: t
      real(dp), intent(inout) :: y(:), ydot(:)
      integer, intent(inout) :: found(:)
      real(dp), intent(in) :: tout, tstop

      do
         if (by_steps) then
            status = s%step(tout, t, y, ydot, tstop=tstop, roots=found)
         else
            status = s%solve(tout, t, y, ydot, tstop=tstop, roots=found)
         end if
         if (status%code /= DASKR_STEP_TAKEN) exit
      end do
   end subroutine advance

end program test_after_root
