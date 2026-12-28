module nan_and_roots_m
!! Problems for [[test_nan_and_roots]].

   use iso_c_binding, only: c_ptr
   use iso_fortran_env, only: real64
   implicit none
   integer, parameter :: dp = real64
   private

   public :: decay, constant, fast_decay, roots_zero, roots_early, roots_domain, roots_time, &
      roots_half_infinite
   public :: square_root, sine, roots_sine, roots_level, roots_bad, roots_log, &
      level, nroot_calls, root_code

   real(dp) :: level = 0
   integer :: nroot_calls = 0
   integer :: root_code = 0

contains

   pure subroutine decay(neq, t, y, ydot, cj, delta, ierr, data)
   !! `y' = -y`
      integer, intent(in) :: neq
      real(dp), intent(in) :: t, y(neq), ydot(neq), cj
      real(dp), intent(out) :: delta(neq)
      integer, intent(inout) :: ierr
      type(c_ptr), value :: data

      delta = ydot + y
   end subroutine decay

   pure subroutine square_root(neq, t, y, ydot, cj, delta, ierr, data)
   !! `y' = -sqrt(y)`, `y = (1 - t/2)**2`: not a number if `y < 0`.
      integer, intent(in) :: neq
      real(dp), intent(in) :: t, y(neq), ydot(neq), cj
      real(dp), intent(out) :: delta(neq)
      integer, intent(inout) :: ierr
      type(c_ptr), value :: data

      delta = ydot + sqrt(y)
   end subroutine square_root

   pure subroutine sine(neq, t, y, ydot, cj, delta, ierr, data)
   !! `y' = 1e6*(sin(1e4*t) - y)`: `y` is about `sin(1e4*t - 0.01)`.
      integer, intent(in) :: neq
      real(dp), intent(in) :: t, y(neq), ydot(neq), cj
      real(dp), intent(out) :: delta(neq)
      integer, intent(inout) :: ierr
      type(c_ptr), value :: data

      delta = ydot - 1.0e6_dp*(sin(1.0e4_dp*t) - y)
   end subroutine sine

   impure subroutine roots_sine(neq, t, y, ydot, nroots, rval, ierr, data)
   !! `t`, which is zero at the start, and `y - 1e-12`.
      integer, intent(in) :: neq
      real(dp), intent(in) :: t, y(neq), ydot(neq)
      integer, intent(in) :: nroots
      real(dp), intent(out) :: rval(nroots)
      integer, intent(inout) :: ierr
      type(c_ptr), value :: data

      nroot_calls = nroot_calls + 1
      if (nroot_calls > 100000) error stop 'test_nan_and_roots: endless root search'
      rval(1) = t
      rval(2) = y(1) - 1.0e-12_dp
   end subroutine roots_sine

   pure subroutine roots_level(neq, t, y, ydot, nroots, rval, ierr, data)
   !! `y - 1`, which is zero at the start, and `y - level`.
      integer, intent(in) :: neq
      real(dp), intent(in) :: t, y(neq), ydot(neq)
      integer, intent(in) :: nroots
      real(dp), intent(out) :: rval(nroots)
      integer, intent(inout) :: ierr
      type(c_ptr), value :: data

      rval(1) = y(1) - 1
      rval(2) = y(1) - level
   end subroutine roots_level

   pure subroutine roots_bad(neq, t, y, ydot, nroots, rval, ierr, data)
   !! Not a number for `t >= level`, or a failure if `root_code` is set.
      integer, intent(in) :: neq
      real(dp), intent(in) :: t, y(neq), ydot(neq)
      integer, intent(in) :: nroots
      real(dp), intent(out) :: rval(nroots)
      integer, intent(inout) :: ierr
      type(c_ptr), value :: data

      rval(1) = 1
      if (t >= level) then
         rval(1) = sqrt(-y(1))
         if (root_code /= 0) then
            rval(1) = 1
            ierr = root_code
         end if
      end if
      rval(2) = 1
   end subroutine roots_bad

   pure subroutine roots_log(neq, t, y, ydot, nroots, rval, ierr, data)
   !! Infinite values, with a change of sign at `t = level`.
      integer, intent(in) :: neq
      real(dp), intent(in) :: t, y(neq), ydot(neq)
      integer, intent(in) :: nroots
      real(dp), intent(out) :: rval(nroots)
      integer, intent(inout) :: ierr
      type(c_ptr), value :: data
      real(dp) :: big

      big = huge(big)
      rval(1) = sign(big, t - level)*10
      rval(2) = 1
   end subroutine roots_log

   pure subroutine constant(neq, t, y, ydot, cj, delta, ierr, data)
   !! `y' = 0`
      integer, intent(in) :: neq
      real(dp), intent(in) :: t, y(neq), ydot(neq), cj
      real(dp), intent(out) :: delta(neq)
      integer, intent(inout) :: ierr
      type(c_ptr), value :: data

      delta = ydot
   end subroutine constant

   pure subroutine fast_decay(neq, t, y, ydot, cj, delta, ierr, data)
   !! `y' = -1000*y`
      integer, intent(in) :: neq
      real(dp), intent(in) :: t, y(neq), ydot(neq), cj
      real(dp), intent(out) :: delta(neq)
      integer, intent(inout) :: ierr
      type(c_ptr), value :: data

      delta = ydot + 1000*y
   end subroutine fast_decay

   pure subroutine roots_zero(neq, t, y, ydot, nroots, rval, ierr, data)
   !! Zero if `level = 1`.
      integer, intent(in) :: neq
      real(dp), intent(in) :: t, y(neq), ydot(neq)
      integer, intent(in) :: nroots
      real(dp), intent(out) :: rval(nroots)
      integer, intent(inout) :: ierr
      type(c_ptr), value :: data

      rval(1) = 1 - level
      rval(2) = 1
   end subroutine roots_zero

   pure subroutine roots_early(neq, t, y, ydot, nroots, rval, ierr, data)
   !! `t`, and a root at `t = 0.05`.
      integer, intent(in) :: neq
      real(dp), intent(in) :: t, y(neq), ydot(neq)
      integer, intent(in) :: nroots
      real(dp), intent(out) :: rval(nroots)
      integer, intent(inout) :: ierr
      type(c_ptr), value :: data

      rval(1) = t
      rval(2) = t - 0.05_dp
   end subroutine roots_early

   pure subroutine roots_domain(neq, t, y, ydot, nroots, rval, ierr, data)
   !! `t`, and a function that does not exist for `y < -0.1`.
      integer, intent(in) :: neq
      real(dp), intent(in) :: t, y(neq), ydot(neq)
      integer, intent(in) :: nroots
      real(dp), intent(out) :: rval(nroots)
      integer, intent(inout) :: ierr
      type(c_ptr), value :: data

      rval(1) = t
      rval(2) = sqrt(y(1) + 0.1_dp) + 1
   end subroutine roots_domain

   pure subroutine roots_time(neq, t, y, ydot, nroots, rval, ierr, data)
   !! A root at `t = level`.
      integer, intent(in) :: neq
      real(dp), intent(in) :: t, y(neq), ydot(neq)
      integer, intent(in) :: nroots
      real(dp), intent(out) :: rval(nroots)
      integer, intent(inout) :: ierr
      type(c_ptr), value :: data

      rval(1) = t - level
      rval(2) = 1
   end subroutine roots_time

   pure subroutine roots_half_infinite(neq, t, y, ydot, nroots, rval, ierr, data)
   !! Minus infinity until `t = 0.5`, then a root at `t = 0.8`.
      integer, intent(in) :: neq
      real(dp), intent(in) :: t, y(neq), ydot(neq)
      integer, intent(in) :: nroots
      real(dp), intent(out) :: rval(nroots)
      integer, intent(inout) :: ierr
      type(c_ptr), value :: data

      rval(1) = log(max(0.0_dp, (t - 0.5_dp)/0.3_dp))
      rval(2) = 1
   end subroutine roots_half_infinite

end module nan_and_roots_m

program test_nan_and_roots
!! NaN and infinite numbers are never a result or a success, and the search of the roots is
!! right if a root function is zero at the start. In both cases the library differs from
!! DASKR.

   use daskr, only: DASKR_CALLBACK_STOP, DASKR_IC_ALGEBRAIC, DASKR_ILLEGAL_INPUT, &
      DASKR_ROOT_FOUND, DASKR_ROOTS_FAILED, DASKR_STEP_TAKEN, DASKR_TOO_MANY_STEPS, &
      DASKR_TOO_MUCH_ACCURACY, DASKR_TOUT_REACHED, DASKR_TSTOP_REACHED, daskr_config, &
      daskr_solver, daskr_statistics, daskr_status, krylov_solver
   use daskr_norms, only: weighted_rms_norm
   use daskr_problem, only: res_t, roots_t
   use daskr_status_codes, only: DASKR_ILLEGAL_ATOL, DASKR_ILLEGAL_KRYLOV_TOLERANCE, &
      DASKR_ILLEGAL_H0, DASKR_ILLEGAL_HMAX, DASKR_ILLEGAL_IC_CONTROLS, &
      DASKR_ILLEGAL_NOT_FINITE, DASKR_ILLEGAL_RTOL
   use ieee_arithmetic, only: ieee_is_finite, ieee_positive_inf, ieee_quiet_nan, &
      ieee_value
   use iso_fortran_env, only: real64
   use nan_and_roots_m
   use test_utils, only: check, finish
   implicit none
   integer, parameter :: dp = real64
   real(dp) :: nan, inf

   nan = ieee_value(nan, ieee_quiet_nan)
   inf = ieee_value(inf, ieee_positive_inf)

   call test_norm()
   call test_solution()
   call test_illegal_input()
   call test_first_step()
   call test_start_at_root()
   call test_before_first_step()
   call test_returned_point()
   call test_large_start()
   call test_root_values()
   call finish('test_nan_and_roots')

contains

   impure subroutine begin(s, res, y0, ydot0, roots, h0, krylov)
      type(daskr_solver), intent(inout) :: s
      procedure(res_t) :: res
      real(dp), intent(in) :: y0, ydot0
      procedure(roots_t), optional :: roots
      real(dp), intent(in), optional :: h0
      logical, intent(in), optional :: krylov
      type(daskr_config) :: config
      type(daskr_status) :: status

      config%rtol = [1.0e-6_dp]
      config%atol = [1.0e-8_dp]
      if (present(h0)) config%h0 = h0
      nroot_calls = 0
      if (present(roots)) then
         status = s%initialize(res, 1, config, roots, 2)
      else if (present(krylov)) then
         status = s%initialize(res, 1, config, linear_solver=krylov_solver())
      else
         status = s%initialize(res, 1, config)
      end if
      call check(status%ok(), 'initialize')
      status = s%start(0.0_dp, [y0], [ydot0])
      call check(status%ok(), 'start')
   end subroutine begin

   impure subroutine test_norm()
      real(dp) :: expected, one(3), x
      integer :: i, n

      one = 1
      call check(.not. (weighted_rms_norm(3, [nan, nan, nan], one) <= huge(nan)), 'norm 1')
      call check(.not. (weighted_rms_norm(3, [nan, 0.0_dp, 0.0_dp], one) <= huge(nan)), &
                 'norm 2')
      call check(.not. (weighted_rms_norm(3, [1.0_dp, nan, 2.0_dp], one) <= huge(nan)), &
                 'norm 3')
      call check(.not. (weighted_rms_norm(3, [1.0_dp, inf, 2.0_dp], one) <= huge(nan)), &
                 'norm 4')
      call check(abs(weighted_rms_norm(3, one, one) - 1) < 1.0e-15_dp, 'norm 5')
      call check(abs(weighted_rms_norm(3, 0*one, one)) <= 0, 'norm 6')
      do n = 1, 40
         ! All the lengths around the number of partial sums: 1 + 2**2 + ... + n**2
         associate (v => [(real(i, dp), i=1, n)], w => [(2.0_dp, i=1, n)])
            expected = sqrt((n + 1)*(2*n + 1)/1.5_dp)
            call check(abs(weighted_rms_norm(n, v, w)/expected - 1) < 1.0e-14_dp, &
                       'norm: length')
            ! The squares overflow, or vanish
            x = weighted_rms_norm(n, 1.0e200_dp*v, w)
            call check(abs(x/expected/1.0e200_dp - 1) < 1.0e-14_dp, 'norm: large')
            x = weighted_rms_norm(n, 1.0e-200_dp*v, w)
            call check(abs(x/expected*1.0e200_dp - 1) < 1.0e-14_dp, 'norm: small')
         end associate
      end do
   end subroutine test_norm

   impure subroutine test_solution()
   !! The solution ends at `t = 2`. DASKR returned "tout reached" with `y = NaN`.
      type(daskr_solver) :: s
      type(daskr_status) :: status
      real(dp) :: t, y(1), ydot(1)
      integer :: k

      do k = 1, 2
         if (k == 1) call begin(s, square_root, 1.0_dp, -1.0_dp)
         if (k == 2) call begin(s, square_root, 1.0_dp, -1.0_dp, krylov=.true.)
         status = s%solve(1.0_dp, t, y, ydot)
         call check(status%code == DASKR_TOUT_REACHED, 'sqrt: first part')
         status = s%solve(3.0_dp, t, y, ydot)
         call check(.not. status%ok(), 'sqrt: failure')
         call check(ieee_is_finite(y(1)) .and. ieee_is_finite(ydot(1)), 'sqrt: finite')
         call check(t > 1.9_dp .and. t < 2.1_dp, 'sqrt: t')
      end do
   end subroutine test_solution

   impure subroutine test_illegal_input()
      type(daskr_solver) :: s
      type(daskr_config) :: good, c
      type(daskr_status) :: status
      real(dp) :: t, y(1), ydot(1), bad(2)
      integer :: k

      good%rtol = [1.0e-6_dp]
      good%atol = [1.0e-8_dp]
      bad = [nan, inf]
      do k = 1, 2
         c = good
         c%rtol = bad(k)
         call refused(s%initialize(decay, 1, c), DASKR_ILLEGAL_RTOL, 'rtol')
         c = good
         c%atol = bad(k)
         call refused(s%initialize(decay, 1, c), DASKR_ILLEGAL_ATOL, 'atol')
         c = good
         c%h0 = bad(k)
         call refused(s%initialize(decay, 1, c), DASKR_ILLEGAL_H0, 'h0')
         c = good
         c%initial_conditions = DASKR_IC_ALGEBRAIC
         c%algebraic = [.false.]
         c%initial_newton_factor = bad(k)
         call refused(s%initialize(decay, 1, c), DASKR_ILLEGAL_IC_CONTROLS, &
                      'newton factor')
         c%initial_newton_factor = 0
         c%initial_step_tolerance = bad(k)
         call refused(s%initialize(decay, 1, c), DASKR_ILLEGAL_IC_CONTROLS, &
                      'step tolerance')
      end do
      c = good
      c%hmax = nan
      call refused(s%initialize(decay, 1, c), DASKR_ILLEGAL_HMAX, 'hmax')
      call refused(s%initialize(decay, 1, good, &
                                linear_solver=krylov_solver(tolerance=nan)), &
                   DASKR_ILLEGAL_KRYLOV_TOLERANCE, 'krylov tolerance')

      status = s%initialize(decay, 1, good)
      call check(status%ok(), 'good')
      call refused(s%start(nan, [1.0_dp], [-1.0_dp]), DASKR_ILLEGAL_NOT_FINITE, 't0')
      call refused(s%start(0.0_dp, [nan], [-1.0_dp]), DASKR_ILLEGAL_NOT_FINITE, 'y0')
      call refused(s%start(0.0_dp, [1.0_dp], [inf]), DASKR_ILLEGAL_NOT_FINITE, 'ydot0')
      status = s%start(0.0_dp, [1.0_dp], [-1.0_dp])
      call refused(s%solve(nan, t, y, ydot), DASKR_ILLEGAL_NOT_FINITE, 'tout')
      call refused(s%solve(inf, t, y, ydot), DASKR_ILLEGAL_NOT_FINITE, 'infinite tout')
      call refused(s%step(1.0_dp, t, y, ydot, tstop=nan), DASKR_ILLEGAL_NOT_FINITE, &
                   'tstop')
      call refused(s%set_max_step(nan), DASKR_ILLEGAL_HMAX, 'set_max_step')
      ! These are not limits
      status = s%set_max_step(inf)
      call check(status%ok(), 'infinite hmax')
      status = s%solve(1.0_dp, t, y, ydot, tstop=inf)
      call check(status%code == DASKR_TOUT_REACHED, 'infinite tstop')
      call check(abs(y(1) - exp(-1.0_dp)) < 1.0e-5_dp, 'infinite tstop: y')
   end subroutine test_illegal_input

   impure subroutine refused(status, reason, name)
      type(daskr_status), intent(in) :: status
      integer, intent(in) :: reason
      character(len=*), intent(in) :: name

      call check(status%code == DASKR_ILLEGAL_INPUT .and. status%detail == reason, name)
   end subroutine refused

   impure subroutine test_first_step()
   !! A root function is zero at the start, and the first step is much smaller than planned.
   !! DASKR returns a root at `t = 1`, or does not return, depending on `tout`.
      type(daskr_solver) :: s
      type(daskr_status) :: status
      type(daskr_statistics) :: st
      real(dp) :: t, t_before, y(1), ydot(1)
      integer :: found(2), i, k

      do k = 0, 4, 2
         call begin(s, sine, 0.0_dp, 0.0_dp, roots_sine)
         ! `y` starts at 0, and crosses 1e-12 at once
         status = s%solve(10.0_dp**k, t, y, ydot, roots=found)
         call check(status%code == DASKR_ROOT_FOUND .and. all(found == [0, 1]) &
                    .and. t > 0 .and. t < 1.0e-9_dp, 'first step: first root')
         t_before = t
         do i = 1, 3
            status = s%solve(10.0_dp**k, t, y, ydot, roots=found)
            st = s%statistics()
            call check(status%code == DASKR_ROOT_FOUND, 'first step: status')
            call check(all(found == [0, merge(1, -1, mod(i, 2) == 0)]), &
                       'first step: roots')
            call check(t > t_before .and. t <= st%tn, 'first step: t')
            ! Zeros of sin(1e4*t - 0.01), except the first one
            call check(abs(1.0e4_dp*t - 0.01_dp - i*acos(-1.0_dp)) < 1.0e-3_dp, &
                       'first step: zero')
            t_before = t
         end do
      end do
   end subroutine test_first_step

   impure subroutine test_start_at_root()
   !! The first step is so small that `y - 1` stays zero: no root is reported for it, and
   !! those of the other function are found.
      type(daskr_solver) :: s
      type(daskr_status) :: status
      real(dp) :: t, y(1), ydot(1)
      integer :: found(2), k
      real(dp), parameter :: h0(3) = [1.0e-3_dp, 1.0e-15_dp, 1.0e-17_dp]

      level = 0.5_dp
      do k = 1, size(h0)
         call begin(s, decay, 1.0_dp, -1.0_dp, roots_level, h0=h0(k))
         status = s%solve(2.0_dp, t, y, ydot, roots=found)
         if (k == 3) then
            ! `y - 1` is zero also a tenth of the first step later: illegal, as in DASKR
            call check(status%code == DASKR_ILLEGAL_INPUT, 'start at a root: zero')
            cycle
         end if
         call check(status%code == DASKR_ROOT_FOUND, 'start at a root: status')
         call check(all(found == [0, -1]), 'start at a root: roots')
         call check(abs(t - log(2.0_dp)) < 1.0e-5_dp, 'start at a root: t')
         status = s%solve(2.0_dp, t, y, ydot, roots=found)
         call check(status%code == DASKR_TOUT_REACHED, 'start at a root: end')
      end do
   end subroutine test_start_at_root

   impure subroutine test_before_first_step()
   !! Points of the search that begins before the first step.
      type(daskr_solver) :: s
      type(daskr_status) :: status
      type(daskr_config) :: config
      type(daskr_statistics) :: st
      real(dp) :: t, y(1), ydot(1)
      integer :: found(2), k

      ! A refused call does not change the initial values (y - 1 = 0 for the whole step h0)
      do k = 0, 3
         call begin(s, decay, 1.0_dp, -1.0_dp, roots_zero, h0=0.1_dp)
         level = 1
         if (k > 0) status = s%solve(1.0_dp, t, y, ydot)
         if (k > 1) status = s%solve(1.0_dp, t, y, ydot)
         if (k > 0) call check(status%code == DASKR_ILLEGAL_INPUT, 'refused')
         level = 0
         status = s%solve(1.0_dp, t, y, ydot)
         call check(status%code == DASKR_TOUT_REACHED, 'after refused: status')
         call check(abs(y(1) - exp(-1.0_dp)) < 1.0e-5_dp, 'after refused: y')
      end do

      ! One function is zero at the start, the other one before a tenth of the first step
      call begin(s, constant, 1.0_dp, 0.0_dp, roots_early)
      status = s%solve(1000.0_dp, t, y, ydot, roots=found)
      call check(status%code == DASKR_ROOT_FOUND .and. all(found == [0, 1]), 'early root')
      call check(abs(t - 0.05_dp) < 1.0e-10_dp, 'early root: t')
      status = s%solve(1000.0_dp, t, y, ydot, roots=found)
      call check(status%code == DASKR_TOUT_REACHED, 'early root: end')

      ! The point is outside of the domain of the root function, the solution is not
      call begin(s, fast_decay, 1.0_dp, -1000.0_dp, roots_domain, h0=0.1_dp)
      status = s%solve(1.0_dp, t, y, ydot, roots=found)
      call check(status%code == DASKR_TOUT_REACHED, 'domain')

      ! `tstop` at the start
      call begin(s, decay, 1.0_dp, -1.0_dp)
      call check_code(s%solve(1.0_dp, t, y, ydot, tstop=0.0_dp), DASKR_ILLEGAL_INPUT, &
                      'tstop')
      status = s%solve(1.0_dp, t, y, ydot)
      call check(status%code == DASKR_TOUT_REACHED, 'after tstop')

      ! The step size changes between two calls that return before the first step
      config%rtol = [1.0e-15_dp]
      config%atol = [0.0_dp]
      status = s%initialize(decay, 1, config)
      status = s%start(0.0_dp, [1.0_dp], [-1.0_dp])
      call check_code(s%step(1.0_dp, t, y, ydot), DASKR_TOO_MUCH_ACCURACY, 'accuracy')
      status = s%set_max_step(1.0e-9_dp)
      do k = 1, 3
         status = s%step(1.0_dp, t, y, ydot)
         if (status%code /= DASKR_TOO_MUCH_ACCURACY) exit
      end do
      st = s%statistics()
      call check(status%ok() .and. st%netf == 0, 'accuracy: first step')
   end subroutine test_before_first_step

   impure subroutine test_returned_point()
   !! `t`, `y` and `ydot` belong together, and `t` does not go back.
      type(daskr_solver) :: s
      type(daskr_status) :: status
      type(daskr_config) :: config
      real(dp) :: t, t_before, tout, y(1), ydot(1)
      integer :: found(2), k

      ! A step that passes `tout` and ends at `tstop`
      call begin(s, decay, 1.0_dp, -1.0_dp, roots_time)
      level = 0.105_dp
      status = s%solve(0.1_dp, t, y, ydot, tstop=0.11_dp, roots=found)
      call check(status%code == DASKR_TOUT_REACHED .and. abs(t - 0.1_dp) <= 0, 'tstop: tout')
      status = s%solve(0.11_dp, t, y, ydot, tstop=0.11_dp, roots=found)
      call check(status%code == DASKR_ROOT_FOUND .and. abs(t - level) < 1.0e-12_dp, &
                 'tstop: root')
      status = s%solve(0.11_dp, t, y, ydot, tstop=0.11_dp, roots=found)
      call check(status%code == DASKR_TSTOP_REACHED .and. abs(t - 0.11_dp) <= 0, 'tstop: end')

      ! Returns with an error after an output between two steps
      config%rtol = [1.0e-10_dp]
      config%atol = [0.0_dp]
      config%max_steps = 1
      status = s%initialize(decay, 1, config)
      status = s%start(0.0_dp, [1.0_dp], [-1.0_dp])
      tout = 0.01_dp
      t_before = 0
      do k = 1, 400
         status = s%solve(tout, t, y, ydot)
         call check(status%code == DASKR_TOO_MANY_STEPS .or. status%ok(), 'point: status')
         call check(t >= t_before .and. abs(y(1) - exp(-t)) < 1.0e-7_dp, 'point: y')
         t_before = t
         if (status%ok()) tout = tout + 0.0037_dp
      end do
   end subroutine test_returned_point

   impure subroutine test_large_start()
   !! `t0` is so large that `t0 + h` can be `t0`, but every step must change `t`. In
   !! DASKR, the first steps do not, with the automatic first step size.
      type(daskr_solver) :: s
      type(daskr_status) :: status
      type(daskr_config) :: config
      real(dp) :: t, t_before, y(1), ydot(1)
      real(dp), parameter :: starts(4) = [1.7e9_dp, -2.0_dp**30, 2.0_dp**30, 1.0e6_dp]
      real(dp), parameter :: h0(4) = [0.0_dp, 1.0e-12_dp, 1.0e-7_dp, 1.0e-3_dp]
      integer :: i, j, k

      do i = 1, size(starts)
         do k = 1, size(h0)
            do j = -1, 1, 2 ! backward, forward
               config%rtol = [1.0e-8_dp]
               config%atol = [1.0e-8_dp]
               config%h0 = j*h0(k)
               status = s%initialize(fast_decay, 1, config)
               call check(status%ok(), 'large t0: initialize')
               ! (`y' = -1000*y`, so that backward it grows, until t0 - 0.01)
               status = s%start(starts(i), [1.0_dp], [-1000.0_dp])
               t_before = starts(i)
               do
                  status = s%step(starts(i) + 0.01_dp*j, t, y, ydot)
                  if (status%code < 0) exit
                  call check((t - t_before)*j > 0, 'large t0: t')
                  t_before = t
                  if (status%code /= DASKR_STEP_TAKEN) exit
               end do
               ! With 1.7e9, y' times the distance of two numbers is 2.4e-4
               if (i == 4) then
                  call check(status%code == DASKR_TOUT_REACHED, 'large t0: status')
                  call check(abs(y(1)*exp(10.0_dp*j) - 1) < 1.0e-3_dp, 'large t0: y')
               end if
            end do
         end do
      end do
   end subroutine test_large_start

   impure subroutine check_code(status, code, name)
      type(daskr_status), intent(in) :: status
      integer, intent(in) :: code
      character(len=*), intent(in) :: name

      call check(status%code == code, name)
   end subroutine check_code

   impure subroutine test_root_values()
      type(daskr_solver) :: s
      type(daskr_status) :: status
      real(dp) :: t, y(1), ydot(1)
      integer :: found(2), k

      ! NaN at the start, or later
      do k = 0, 1
         level = 0.5_dp*k
         call begin(s, decay, 1.0_dp, -1.0_dp, roots_bad)
         found = 7
         status = s%solve(2.0_dp, t, y, ydot, roots=found)
         call check(status%code == DASKR_ROOTS_FAILED, 'NaN root: status')
         call check(all(found == 0), 'NaN root: roots')
         call check(t >= level .and. t < level + 0.2_dp, 'NaN root: t')
         call check(abs(y(1) - exp(-t)) < 1.0e-5_dp, 'NaN root: y')
         call check(abs(ydot(1) + exp(-t)) < 1.0e-3_dp, 'NaN root: ydot')
      end do

      ! A failure
      level = 0.5_dp
      do k = -1, 1, 2
         root_code = k
         call begin(s, decay, 1.0_dp, -1.0_dp, roots_bad)
         status = s%solve(2.0_dp, t, y, ydot, roots=found)
         call check(status%code == merge(DASKR_CALLBACK_STOP, DASKR_ROOTS_FAILED, k < 0), &
                    'failed root: status')
         call check(t >= level .and. abs(y(1) - exp(-t)) < 1.0e-5_dp, 'failed root: y')
      end do
      root_code = 0

      ! Infinite values: only the sign matters
      level = 0.5_dp
      call begin(s, decay, 1.0_dp, -1.0_dp, roots_log)
      status = s%solve(2.0_dp, t, y, ydot, roots=found)
      call check(status%code == DASKR_ROOT_FOUND, 'infinite root: status')
      call check(all(found == [1, 0]), 'infinite root: roots')
      call check(abs(t - level) < 1.0e-12_dp, 'infinite root: t')

      ! Infinite on one side only: log(max(0, (t - 0.5)/0.3)) is zero at t = 0.8
      call begin(s, decay, 1.0_dp, -1.0_dp, roots_half_infinite)
      status = s%solve(3.0_dp, t, y, ydot, roots=found)
      call check(status%code == DASKR_ROOT_FOUND .and. all(found == [1, 0]), 'half infinite')
      call check(abs(t - 0.8_dp) < 1.0e-12_dp, 'half infinite: t')
   end subroutine test_root_values

end program test_nan_and_roots
