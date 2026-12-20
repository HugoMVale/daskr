module illegal_input_m
!! Procedures for [[test_illegal_input]]: calls of [[ddaskr]] with illegal input, one for
!! each code of `daskr_status_codes`, on a first call or on a continuation call. After
!! each, `idid = -33`, `info(1) = -1` and the code is in `iwork(31)`; a call with
!! `info(1) = -1` returns at once, and changes nothing.

   use daskr_kinds, only: dp, zero, one
   use daskr, only: ddaskr
   use daskr_status_codes
   implicit none
   private

   integer, parameter :: nrw = 400, niw = 200
   integer, parameter :: ncases = 48

   type :: state_t
      integer :: neq = 3
      integer :: nrt = 0
      integer :: lrw = nrw
      integer :: liw = niw
      integer :: idid = 0
      integer :: info(20) = 0
      real(dp) :: t = zero
      real(dp) :: tout = zero
      real(dp) :: y(3) = one
      real(dp) :: ydot(3) = zero
      real(dp) :: rtol(3) = 1.0e-6_dp
      real(dp) :: atol(3) = 1.0e-6_dp
      real(dp) :: rwork(nrw) = zero
      integer :: iwork(niw) = 0
      real(dp) :: rpar(1) = zero
      integer :: ipar(1) = 0
      integer :: jroot(2) = 0
   end type state_t

   public :: ncases, run_case, run_others

contains

   subroutine res(t, y, ydot, cj, delta, ires, rpar, ipar)
   !! Three decoupled equations `y_i' = -i*y_i`.
      real(dp), intent(in) :: t
      real(dp), intent(in) :: y(*)
      real(dp), intent(in) :: ydot(*)
      real(dp), intent(in) :: cj
      real(dp), intent(out) :: delta(*)
      integer, intent(inout) :: ires
      real(dp), intent(inout) :: rpar(*)
      integer, intent(inout) :: ipar(*)
      integer :: i
      do i = 1, 3
         delta(i) = -i*y(i) - ydot(i)
      end do
   end subroutine res

   subroutine rt(neq, t, y, ydot, nrt, rval, rpar, ipar)
   !! Root of the first function at `y(1) = 0.5`. The second function is 1, but 0 if
   !! `rpar(1) > 0.5`: it has then a zero at every `t`.
      integer, intent(in) :: neq
      real(dp), intent(in) :: t
      real(dp), intent(in) :: y(*)
      real(dp), intent(in) :: ydot(*)
      integer, intent(in) :: nrt
      real(dp), intent(out) :: rval(*)
      real(dp), intent(inout) :: rpar(*)
      integer, intent(inout) :: ipar(*)
      rval(1) = y(1) - 0.5_dp
      rval(2) = one
      if (rpar(1) > 0.5_dp) rval(2) = zero
   end subroutine rt

   subroutine jdum(t, y, ydot, pd, cj, rpar, ipar)
   !! Dummy Jacobian routine, never called.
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
   !! Dummy preconditioner routine, never called.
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

   subroutine solve(s)
   !! One call of `ddaskr` with the state `s`.
      type(state_t), intent(inout) :: s
      call ddaskr(res, s%neq, s%t, s%y, s%ydot, s%tout, s%info, s%rtol, s%atol, s%idid, &
                  s%rwork, s%lrw, s%iwork, s%liw, s%rpar, s%ipar, jdum, psdum, rt, &
                  s%nrt, s%jroot)
   end subroutine solve

   subroutine fresh(s)
   !! State for a valid first call, from `t = 0` to `tout = 0.5`.
      type(state_t), intent(out) :: s
      s%ydot = [-1.0_dp, -2.0_dp, -3.0_dp]
      s%tout = 0.5_dp
      s%iwork(31) = 99
   end subroutine fresh

   subroutine fresh_continuation(s)
   !! State for a continuation call: a first call has reached `tout = 0.5`; the next one
   !! goes to `tout = 1`, with `info(1) = 1`.
      type(state_t), intent(out) :: s
      call fresh(s)
      call solve(s)
      if (s%idid < 1 .or. s%info(1) /= 1) error stop 'first call failed'
      s%tout = one
      s%info(1) = 1
   end subroutine fresh_continuation

   subroutine ic_controls(s)
   !! Valid input of the calculation of the initial conditions, with its own controls
   !! (`info(17) = 1`): `y1` and `y2` are given, `y3` is computed.
      type(state_t), intent(inout) :: s
      s%info(11) = 1
      s%info(17) = 1
      s%iwork(41:43) = [1, 1, -1]
      s%iwork(32:35) = [5, 6, 5, 0]
      s%rwork(14:15) = [1.0e-10_dp, 0.01_dp]
   end subroutine ic_controls

   subroutine run_case(k, label, code, ok)
   !! Runs case `k`: returns its description, the expected code, and whether it passes.
      integer, intent(in) :: k
      character(len=*), intent(out) :: label
      integer, intent(out) :: code
      logical, intent(out) :: ok

      type(state_t) :: s, s0

      code = 0
      label = ''
      select case (k)

      ! First call
      case (1)
         label = 'first: info(2) = 2'
         code = illegal_info
         call fresh(s)
         s%info(2) = 2
      case (2)
         label = 'first: neq = 0'
         code = illegal_neq
         call fresh(s)
         s%neq = 0
      case (3)
         label = 'first: maxord = 6'
         code = illegal_maxord
         call fresh(s)
         s%info(9) = 1
         s%iwork(3) = 6
      case (4)
         label = 'first: lrw too small'
         code = illegal_lrw
         call fresh(s)
         s%lrw = 50
      case (5)
         label = 'first: liw too small'
         code = illegal_liw
         call fresh(s)
         s%liw = 42
      case (6)
         label = 'first: rtol < 0'
         code = illegal_rtol
         call fresh(s)
         s%rtol(1) = -one
      case (7)
         label = 'first: atol < 0'
         code = illegal_atol
         call fresh(s)
         s%atol(1) = -one
      case (8)
         label = 'first: rtol = atol = 0'
         code = illegal_tol_zero
         call fresh(s)
         s%rtol = zero
         s%atol = zero
      case (9)
         label = 'first: tstop behind tout'
         code = illegal_tstop_behind_tout
         call fresh(s)
         s%info(4) = 1
         s%rwork(1) = 0.25_dp
      case (10)
         label = 'first: hmax = 0'
         code = illegal_hmax
         call fresh(s)
         s%info(7) = 1
         s%rwork(2) = zero
      case (11)
         label = 'first: h0 with the wrong sign'
         code = illegal_tout_behind_t
         call fresh(s)
         s%info(8) = 1
         s%rwork(3) = -0.1_dp
      case (12)
         label = 'first: h0 = 0'
         code = illegal_h0
         call fresh(s)
         s%info(8) = 1
         s%rwork(3) = zero
      case (13)
         label = 'first: zero weight'
         code = illegal_weight
         call fresh(s)
         s%atol = zero
         s%y(1) = zero
         s%ydot(1) = zero
      case (14)
         label = 'first: tout too close to t'
         code = illegal_tout_too_close
         call fresh(s)
         s%t = one
         s%tout = one + 2*epsilon(one)
      case (15)
         label = 'first: tstop behind t'
         code = illegal_tstop_behind_t
         call fresh(s)
         s%info(4) = 1
         s%rwork(1) = -one
      case (16)
         label = 'first: ml = -1'
         code = illegal_ml
         call fresh(s)
         s%info(6) = 1
         s%iwork(1) = -1
      case (17)
         label = 'first: mu = neq'
         code = illegal_mu
         call fresh(s)
         s%info(6) = 1
         s%iwork(1) = 1
         s%iwork(2) = 3
      case (18)
         label = 'first: tout = t'
         code = illegal_tout_equal_t
         call fresh(s)
         s%tout = s%t
      case (19)
         label = 'first: maxl = 0'
         code = illegal_maxl
         call fresh(s)
         s%info(12) = 1
         s%info(13) = 1
         s%iwork(24) = 0
         s%iwork(25) = 1
         s%iwork(26) = 1
         s%rwork(10) = 0.05_dp
      case (20)
         label = 'first: kmp > maxl'
         code = illegal_kmp
         call fresh(s)
         s%info(12) = 1
         s%info(13) = 1
         s%iwork(24) = 2
         s%iwork(25) = 3
         s%iwork(26) = 1
         s%rwork(10) = 0.05_dp
      case (21)
         label = 'first: nrmax < 0'
         code = illegal_nrmax
         call fresh(s)
         s%info(12) = 1
         s%info(13) = 1
         s%iwork(24) = 2
         s%iwork(25) = 2
         s%iwork(26) = -1
         s%rwork(10) = 0.05_dp
      case (22)
         label = 'first: epli = 1'
         code = illegal_epli
         call fresh(s)
         s%info(12) = 1
         s%info(13) = 1
         s%iwork(24) = 2
         s%iwork(25) = 2
         s%iwork(26) = 1
         s%rwork(10) = one
      case (23)
         label = 'first: id = 5'
         code = illegal_id
         call fresh(s)
         s%info(11) = 1
         s%iwork(41:43) = [1, 1, 5]
      case (24)
         label = 'first: mxnit = 0'
         code = illegal_ic_controls
         call fresh(s)
         s%info(11) = 1
         s%info(17) = 1
         s%iwork(41:43) = [1, 1, -1]
         s%iwork(32:35) = [0, 6, 5, 0]
         s%rwork(14:15) = [1.0e-10_dp, 0.01_dp]
      case (25)
         label = 'first: constraint type 3'
         code = illegal_icnstr
         call fresh(s)
         s%info(10) = 1
         s%iwork(41:43) = [1, 3, 0]
      case (26)
         label = 'first: y violates constraints'
         code = illegal_y_constraints
         call fresh(s)
         s%info(10) = 1
         s%iwork(41:43) = [1, 1, 1]
         s%y(2) = -one
      case (27)
         label = 'first: nrt < 0'
         code = illegal_nrt
         call fresh(s)
         s%nrt = -1
      case (28)
         label = 'first: zeros of r at t0 and t0+'
         code = illegal_roots_too_close
         call fresh(s)
         s%nrt = 2
         s%rpar(1) = one

      ! Further limits of the options (first call)
      case (37)
         label = 'first: stptol = 0'
         code = illegal_ic_controls
         call fresh(s)
         call ic_controls(s)
         s%rwork(14) = zero
      case (38)
         label = 'first: epinit = 0'
         code = illegal_ic_controls
         call fresh(s)
         call ic_controls(s)
         s%rwork(15) = zero
      case (39)
         label = 'first: lsoff = 2'
         code = illegal_ic_controls
         call fresh(s)
         call ic_controls(s)
         s%iwork(35) = 2
      case (40)
         label = 'first: kmp = 0'
         code = illegal_kmp
         call fresh(s)
         s%info(12) = 1
         s%info(13) = 1
         s%iwork(24) = 2
         s%iwork(25) = 0
         s%iwork(26) = 1
         s%rwork(10) = 0.05_dp
      case (41)
         label = 'first: maxl = neq + 1'
         code = illegal_maxl
         call fresh(s)
         s%info(12) = 1
         s%info(13) = 1
         s%iwork(24) = 4
         s%iwork(25) = 2
         s%iwork(26) = 1
         s%rwork(10) = 0.05_dp
      case (42)
         label = 'first: ml = neq'
         code = illegal_ml
         call fresh(s)
         s%info(6) = 1
         s%iwork(1) = 3
         s%iwork(2) = 0
      case (43)
         label = 'first: mu = -1'
         code = illegal_mu
         call fresh(s)
         s%info(6) = 1
         s%iwork(1) = 1
         s%iwork(2) = -1
      case (44)
         label = 'first: info(10) = 4'
         code = illegal_info
         call fresh(s)
         s%info(10) = 4
      case (45)
         label = 'first: info(11) = 3'
         code = illegal_info
         call fresh(s)
         s%info(11) = 3
         s%iwork(41:43) = [1, 1, -1]
      case (46)
         label = 'first: info(17) = 2'
         code = illegal_info
         call fresh(s)
         s%info(17) = 2
      case (47)
         label = 'first: info(12) = 2'
         code = illegal_info
         call fresh(s)
         s%info(12) = 2
      case (48)
         label = 'first: info(18) = 3'
         code = illegal_info
         call fresh(s)
         s%info(18) = 3

      ! Continuation
      case (29)
         label = 'continuation: info(1) = 2'
         code = illegal_info
         call fresh_continuation(s)
         s%info(1) = 2
      case (30)
         label = 'continuation: rtol < 0'
         code = illegal_rtol
         call fresh_continuation(s)
         s%rtol(1) = -one
      case (31)
         label = 'continuation: rtol = atol = 0'
         code = illegal_tol_zero
         call fresh_continuation(s)
         s%rtol = zero
         s%atol = zero
      case (32)
         label = 'continuation: tout = t'
         code = illegal_tout_equal_t
         call fresh_continuation(s)
         s%tout = s%t
      case (33)
         label = 'continuation: tout behind t'
         code = illegal_tout_behind_t
         call fresh_continuation(s)
         s%tout = -one
      case (34)
         label = 'continuation: tstop behind t'
         code = illegal_tstop_behind_t
         call fresh_continuation(s)
         s%info(4) = 1
         s%rwork(1) = 0.25_dp
      case (35)
         label = 'continuation: tstop behind tout'
         code = illegal_tstop_behind_tout
         call fresh_continuation(s)
         s%info(4) = 1
         s%rwork(1) = 0.75_dp
      case (36)
         label = 'continuation: zeros at t0 and t0+'
         code = illegal_roots_too_close
         call fresh(s)
         s%nrt = 2
         s%tout = 2.0_dp
         call solve(s)
         if (s%idid /= idid_root_found) error stop 'no root found'
         s%info(1) = 1
         s%rpar(1) = one
      case default
         error stop 'case'
      end select

      call solve(s)
      ok = s%idid == idid_illegal_input .and. s%info(1) == -1 .and. s%iwork(31) == code
      if (.not. ok) return

      ! Second call, with `info(1) = -1`: nothing changes.
      s0 = s
      call solve(s)
      ok = s%idid == s0%idid .and. s%info(1) == -1 .and. s%t == s0%t &
           .and. all(s%y == s0%y) .and. all(s%ydot == s0%ydot) &
           .and. all(s%rtol == s0%rtol) .and. all(s%atol == s0%atol) &
           .and. all(s%rwork == s0%rwork) .and. all(s%iwork == s0%iwork) &
           .and. all(s%info == s0%info) .and. all(s%jroot == s0%jroot)
      if (.not. ok) then
         label = trim(label)//' (the second call, with info(1) = -1, changed something)'
      end if
   end subroutine run_case

   subroutine run_others(ok)
   !! `iwork(31) = 0` after a successful call and after a failure that is not illegal
   !! input, and `info(1) = -1` followed by no change.
      logical, intent(inout) :: ok

      type(state_t) :: s, s0

      call fresh(s)
      call solve(s)
      if (s%idid /= idid_tout_reached .or. s%iwork(31) /= 0 .or. s%info(1) /= 1) then
         print '(a)', 'FAIL: successful call'
         ok = .false.
      end if

      ! Too much accuracy requested: `idid = -2`, `info(1) = -1`
      call fresh(s)
      s%rtol = 1.0e-18_dp
      s%atol = 1.0e-18_dp
      call solve(s)
      if (s%idid /= idid_too_much_accuracy .or. s%iwork(31) /= 0 &
          .or. s%info(1) /= -1) then
         print '(a)', 'FAIL: too much accuracy'
         ok = .false.
      end if
      s0 = s
      call solve(s)
      if (s%idid /= s0%idid .or. s%info(1) /= -1 .or. s%t /= s0%t &
          .or. any(s%rwork /= s0%rwork) .or. any(s%iwork /= s0%iwork) &
          .or. any(s%rtol /= s0%rtol) .or. any(s%atol /= s0%atol)) then
         print '(a)', 'FAIL: second call after -2 changed something'
         ok = .false.
      end if

      call legal_banded(1, 0, ok)
      call legal_banded(0, 0, ok)
      call legal_banded(0, 1, ok)
      call legal_banded(2, 2, ok)
      call short_arrays(ok)
   end subroutine run_others

   subroutine legal_banded(ml, mu, ok)
   !! A banded problem with these half bandwidths (`0 <= ml, mu < neq`) is legal.
      integer, intent(in) :: ml, mu
      logical, intent(inout) :: ok
      type(state_t) :: s
      call fresh(s)
      s%info(6) = 1
      s%iwork(1) = ml
      s%iwork(2) = mu
      call solve(s)
      if (s%idid /= idid_tout_reached .or. s%iwork(31) /= 0) then
         print '(a, 2i3, a, i0)', 'FAIL: banded problem, ml, mu =', ml, mu, &
            ', idid = ', s%idid
         ok = .false.
      end if
   end subroutine legal_banded

   subroutine short_arrays(ok)
   !! Work arrays that are really shorter than the minimum of `ddaskr` (60 and 40): the
   !! call is rejected, and `iwork(31)` is stored only if `liw >= 31`.
      logical, intent(inout) :: ok

      real(dp) :: rw(59), rw60(60)
      integer :: iw(39), iw30(30), iw40(40), idid, info(20), jroot(1)
      real(dp) :: t, y(3), ydot(3), rtol(1), atol(1), rpar(1)
      integer :: ipar(1)

      ! lrw = 59: illegal, with a long enough iwork
      call start()
      iw = 99
      call ddaskr(res, 3, t, y, ydot, 0.5_dp, info, rtol, atol, idid, rw, 59, iw40, 40, &
                  rpar, ipar, jdum, psdum, rt, 0, jroot)
      call check('lrw = 59', illegal_lrw, iw40(31))

      ! liw = 39
      call start()
      iw = 99
      rw60 = zero
      call ddaskr(res, 3, t, y, ydot, 0.5_dp, info, rtol, atol, idid, rw60, 60, iw, 39, &
                  rpar, ipar, jdum, psdum, rt, 0, jroot)
      call check('liw = 39', illegal_liw, iw(31))

      ! liw = 30: nothing can be stored in iwork(31)
      call start()
      iw30 = 99
      call ddaskr(res, 3, t, y, ydot, 0.5_dp, info, rtol, atol, idid, rw60, 60, iw30, &
                  30, rpar, ipar, jdum, psdum, rt, 0, jroot)
      call check('liw = 30', -1, -1)
      if (any(iw30 /= 99)) then
         print '(a)', 'FAIL: liw = 30, iwork changed'
         ok = .false.
      end if

      ! lrw = 59 and liw = 30
      call start()
      iw30 = 99
      call ddaskr(res, 3, t, y, ydot, 0.5_dp, info, rtol, atol, idid, rw, 59, iw30, 30, &
                  rpar, ipar, jdum, psdum, rt, 0, jroot)
      call check('lrw = 59, liw = 30', -1, -1)

   contains

      subroutine start()
         t = zero
         y = one
         ydot = [-1.0_dp, -2.0_dp, -3.0_dp]
         rtol = 1.0e-6_dp
         atol = 1.0e-6_dp
         rpar = zero
         ipar = 0
         jroot = 0
         info = 0
         idid = 0
         rw = zero
         iw40 = 99
      end subroutine start

      subroutine check(label, code, found)
         character(len=*), intent(in) :: label
         integer, intent(in) :: code, found
         if (idid /= idid_illegal_input .or. info(1) /= -1 .or. found /= code) then
            print '(2a, 3(a, i0))', 'FAIL: ', label, ': idid = ', idid, ', info(1) = ', &
               info(1), ', iwork(31) = ', found
            ok = .false.
         end if
      end subroutine check

   end subroutine short_arrays

end module illegal_input_m

program test_illegal_input
!! Illegal input of [[ddaskr]]: `idid = -33`, `info(1) = -1` and the code in `iwork(31)`.

   use illegal_input_m, only: ncases, run_case, run_others
   implicit none

   integer :: code, k
   logical :: all_ok, ok
   character(len=60) :: label

   all_ok = .true.
   do k = 1, ncases
      call run_case(k, label, code, ok)
      if (.not. ok) then
         print '(a, i0, 3a, i0, a)', 'FAIL: case ', k, ': ', trim(label), &
            ' (expected code ', code, ')'
         all_ok = .false.
      end if
   end do
   call run_others(all_ok)

   if (.not. all_ok) error stop 1
   print '(a, i0, a)', 'OK: ', ncases, ' cases'

end program test_illegal_input
