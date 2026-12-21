module api_problems
!! Four small problems for [[test_api]], with the callbacks of both APIs written once
!! (`core_*`): 1 Robertson (index-1 DAE, 3 equations), 2 Van der Pol (2 equations, stiff),
!! 3 heat-like chain (10 equations, tridiagonal), 4 index-1 DAE (2 equations).
!! Legacy style: `id`, `ml`, `mu` are in `ipar(1:3)`. New style: in [[ctx_t]], which also
!! keeps the diagonal of the preconditioner (the legacy driver keeps it in `rwp`).

   use, intrinsic :: iso_c_binding, only: c_f_pointer, c_ptr
   use daskr_kinds, only: dp
   implicit none
   private

   public :: ctx_t, neq_of, core_res, core_jac, core_roots
   public :: new_res, new_jac, new_psetup, new_psolve, new_roots
   public :: leg_res, leg_jac, leg_psetup, leg_psol, leg_psol_null, leg_rt

   type :: ctx_t
      integer :: id = 1
      integer :: ml = 0
      integer :: mu = 0
      real(dp), allocatable :: diag(:)
   end type ctx_t

contains

   pure integer function neq_of(id)
      integer, intent(in) :: id
      select case (id)
      case (1)
         neq_of = 3
      case (2, 4)
         neq_of = 2
      case default
         neq_of = 10
      end select
   end function neq_of

   subroutine core_res(id, t, y, ydot, delta)
      integer, intent(in) :: id
      real(dp), intent(in) :: t, y(*), ydot(*)
      real(dp), intent(out) :: delta(*)
      integer :: i, n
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
         n = 10
         do i = 1, n
            l = 0.0_dp
            r = 0.0_dp
            if (i > 1) l = y(i - 1)
            if (i < n) r = y(i + 1)
            delta(i) = ydot(i) - 10.0_dp*(l - 2.0_dp*y(i) + r) - 0.0_dp*t
         end do
      case default
         delta(1) = ydot(1) + y(1) - y(2)
         delta(2) = y(2) - 2.0_dp*y(1)
      end select
   end subroutine core_res

   subroutine core_jac(id, y, cj, pd)
   !! Dense iteration matrix `dG/dy + cj dG/dydot`.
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

   subroutine core_roots(id, y, nr, rval)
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
      case default
         rval(1) = y(1) - 5.0_dp
      end select
   end subroutine core_roots

   subroutine store_band(n, ml, mu, a, pd)
   !! Copies `a` to `pd`: dense if `ml < 0`, else the band storage of LINPACK.
      integer, intent(in) :: n, ml, mu
      real(dp), intent(in) :: a(n, n)
      real(dp), intent(inout) :: pd(*)
      integer :: i, j, ld
      if (ml < 0) then
         do j = 1, n
            do i = 1, n
               pd(i + (j - 1)*n) = a(i, j)
            end do
         end do
      else
         ld = 2*ml + mu + 1
         do j = 1, n
            do i = max(1, j - mu), min(n, j + ml)
               pd(i - j + ml + mu + 1 + (j - 1)*ld) = a(i, j)
            end do
         end do
      end if
   end subroutine store_band

   ! ---- New API

   subroutine new_res(neq, t, y, ydot, cj, delta, ierr, data)
      integer, intent(in) :: neq
      real(dp), intent(in) :: t, y(neq), ydot(neq), cj
      real(dp), intent(out) :: delta(neq)
      integer, intent(inout) :: ierr
      type(c_ptr), value :: data
      type(ctx_t), pointer :: c
      call c_f_pointer(data, c)
      call core_res(c%id, t, y, ydot, delta)
   end subroutine new_res

   subroutine new_jac(neq, t, y, ydot, cj, ldpd, pd, ierr, data)
      integer, intent(in) :: neq
      real(dp), intent(in) :: t, y(neq), ydot(neq), cj
      integer, intent(in) :: ldpd
      real(dp), intent(inout) :: pd(ldpd, neq)
      integer, intent(inout) :: ierr
      type(c_ptr), value :: data
      type(ctx_t), pointer :: c
      real(dp) :: a(neq, neq)
      call c_f_pointer(data, c)
      call core_jac(c%id, y, cj, a)
      call store_band(neq, c%ml, c%mu, a, pd)
   end subroutine new_jac

   subroutine new_psetup(neq, t, y, ydot, savr, rwt, h, cj, ierr, data)
      integer, intent(in) :: neq
      real(dp), intent(in) :: t, y(neq), ydot(neq), savr(neq), rwt(neq), h, cj
      integer, intent(inout) :: ierr
      type(c_ptr), value :: data
      type(ctx_t), pointer :: c
      real(dp) :: a(neq, neq)
      integer :: i
      call c_f_pointer(data, c)
      call core_jac(c%id, y, cj, a)
      if (.not. allocated(c%diag)) allocate (c%diag(neq))
      do i = 1, neq
         c%diag(i) = 1.0_dp/a(i, i)
      end do
   end subroutine new_psetup

   subroutine new_psolve(neq, t, y, ydot, savr, rwt, cj, epslin, b, ierr, data)
      integer, intent(in) :: neq
      real(dp), intent(in) :: t, y(neq), ydot(neq), savr(neq), rwt(neq), cj, epslin
      real(dp), intent(inout) :: b(neq)
      integer, intent(inout) :: ierr
      type(c_ptr), value :: data
      type(ctx_t), pointer :: c
      call c_f_pointer(data, c)
      b = b*c%diag
   end subroutine new_psolve

   subroutine new_roots(neq, t, y, ydot, nroots, rval, data)
      integer, intent(in) :: neq, nroots
      real(dp), intent(in) :: t, y(neq), ydot(neq)
      real(dp), intent(out) :: rval(nroots)
      type(c_ptr), value :: data
      type(ctx_t), pointer :: c
      call c_f_pointer(data, c)
      call core_roots(c%id, y, nroots, rval)
   end subroutine new_roots

   ! ---- Legacy style

   subroutine leg_res(t, y, ydot, cj, delta, ires, rpar, ipar)
      real(dp), intent(in) :: t, y(*), ydot(*), cj
      real(dp), intent(out) :: delta(*)
      integer, intent(inout) :: ires
      real(dp), intent(inout) :: rpar(*)
      integer, intent(inout) :: ipar(*)
      call core_res(ipar(3), t, y, ydot, delta)
   end subroutine leg_res

   subroutine leg_jac(t, y, ydot, pd, cj, rpar, ipar)
      real(dp), intent(in) :: t, y(*), ydot(*), cj
      real(dp), intent(inout) :: pd(*)
      real(dp), intent(inout) :: rpar(*)
      integer, intent(inout) :: ipar(*)
      real(dp) :: a(neq_of(ipar(3)), neq_of(ipar(3)))
      call core_jac(ipar(3), y, cj, a)
      call store_band(neq_of(ipar(3)), ipar(1), ipar(2), a, pd)
   end subroutine leg_jac

   subroutine leg_psetup(res, ires, neq, t, y, ydot, rewt, savr, wk, h, cj, rwp, iwp, &
                         ierr, rpar, ipar)
      external :: res
      integer, intent(inout) :: ires
      integer, intent(in) :: neq
      real(dp), intent(in) :: t, rewt(*), h, cj
      real(dp), intent(inout) :: y(*), ydot(*), savr(*), wk(*), rwp(*)
      integer, intent(inout) :: iwp(*)
      integer, intent(inout) :: ierr
      real(dp), intent(inout) :: rpar(*)
      integer, intent(inout) :: ipar(*)
      real(dp) :: a(neq, neq)
      integer :: i
      call core_jac(ipar(3), y, cj, a)
      do i = 1, neq
         rwp(i) = 1.0_dp/a(i, i)
      end do
   end subroutine leg_psetup

   subroutine leg_psol(neq, t, y, ydot, savr, wk, cj, wght, rwp, iwp, b, epslin, ierr, &
                       rpar, ipar)
      integer, intent(in) :: neq
      real(dp), intent(in) :: t, y(*), ydot(*), savr(*), cj, wght(*), epslin
      real(dp), intent(inout) :: wk(*), rwp(*), b(*), rpar(*)
      integer, intent(inout) :: iwp(*), ierr, ipar(*)
      b(1:neq) = b(1:neq)*rwp(1:neq)
   end subroutine leg_psol

   subroutine leg_psol_null(neq, t, y, ydot, savr, wk, cj, wght, rwp, iwp, b, epslin, &
                            ierr, rpar, ipar)
      integer, intent(in) :: neq
      real(dp), intent(in) :: t, y(*), ydot(*), savr(*), cj, wght(*), epslin
      real(dp), intent(inout) :: wk(*), rwp(*), b(*), rpar(*)
      integer, intent(inout) :: iwp(*), ierr, ipar(*)
   end subroutine leg_psol_null

   subroutine leg_rt(neq, t, y, ydot, nrt, rval, rpar, ipar)
      integer, intent(in) :: neq, nrt
      real(dp), intent(in) :: t, y(*), ydot(*)
      real(dp), intent(out) :: rval(*)
      real(dp), intent(inout) :: rpar(*)
      integer, intent(inout) :: ipar(*)
      call core_roots(ipar(3), y, nrt, rval)
   end subroutine leg_rt

end module api_problems

module api_pair
!! A case run with the legacy driver and with the new API in parallel; every call
!! compares everything that both have.

   use, intrinsic :: iso_c_binding, only: c_loc
   use, intrinsic :: iso_fortran_env, only: int64
   use daskr_kinds, only: dp
   use daskr, only: ddaskr, daskr_solver, daskr_config, daskr_callbacks, daskr_status, &
      daskr_statistics, DASKR_DENSE, DASKR_BANDED, DASKR_KRYLOV, &
      DASKR_INITIAL_CONDITIONS, DASKR_ILLEGAL_INPUT, DASKR_SUCCESS
   use daskr_state, only: default_stptol
   use daskr_workspace, only: iwloc_ierr, iwloc_k, iwloc_kold, iwloc_nst, iwloc_nre, &
      iwloc_nje, iwloc_netf, iwloc_ncfn, iwloc_ncfl, iwloc_nni, iwloc_nli, iwloc_nps, &
      iwloc_nrtfn, rwloc_h, rwloc_tn, rwloc_hold
   use api_problems
   implicit none
   private

   public :: case_t, pair_t, nfail, setup_pair, solve_pair, step_pair, ic_pair, &
      max_step_pair, max_order_pair, fail

   integer, parameter :: lrw = 6000, liw = 600

   type :: case_t
      integer :: id = 1
      integer :: linear = DASKR_DENSE
      integer :: ml = 0, mu = 0, nrt = 0
      logical :: use_jac = .false., use_psetup = .false.
      real(dp), allocatable :: rtol(:), atol(:)
      real(dp) :: hmax = 0, h0 = 0
      integer :: max_order = 5
      logical :: nonneg = .false., excl = .false.
      integer, allocatable :: constraints(:)
      integer :: ic = 0
      logical, allocatable :: algebraic(:)
      integer :: mxnit = 0, mxnj = 0, mxnh = 0
      logical :: line_search = .true.
      real(dp) :: epin = 0, stptol = 0
      integer :: maxl = 0, kmp = 0, nrmax = 5
      real(dp) :: epli = 0.05_dp
      real(dp) :: t0 = 0
      real(dp), allocatable :: y0(:), yd0(:)
   end type case_t

   type :: pair_t
      type(case_t) :: c
      type(ctx_t) :: ctx
      type(daskr_solver) :: s
      ! legacy
      integer :: neq = 0
      integer :: info(20) = 0
      integer :: iwork(liw) = 0
      real(dp) :: rwork(lrw) = 0
      real(dp) :: rpar(1) = 0
      integer :: ipar(3) = 0
      real(dp) :: t = 0
      real(dp), allocatable :: y(:), yp(:), rtol(:), atol(:)
      integer, allocatable :: jroot(:)
      logical :: first = .true.
   end type pair_t

   integer :: nfail = 0

contains

   subroutine fail(msg)
      character(len=*), intent(in) :: msg
      nfail = nfail + 1
      print '(a,a)', 'FAIL: ', msg
   end subroutine fail

   subroutine setup_pair(p, name, status)
   !! Sets up both. `status` is the status of `initialize` and `start`.
      type(pair_t), target, intent(inout) :: p
      character(len=*), intent(in) :: name
      type(daskr_status), intent(out) :: status

      type(daskr_config) :: cfg
      type(daskr_callbacks) :: cb
      integer :: n, lid, i
      real(dp) :: delta(10)
      associate (c => p%c)
         n = neq_of(c%id)
         p%neq = n
         if (.not. allocated(c%y0)) then
            select case (c%id)
            case (1)
               c%y0 = [1.0_dp, 0.0_dp, 0.0_dp]
               c%yd0 = [-0.04_dp, 0.04_dp, 0.0_dp]
            case (2)
               c%y0 = [2.0_dp, 0.0_dp]
               c%yd0 = [0.0_dp, -200.0_dp]
            case (3)
               c%y0 = [(sin(3.14159265_dp*real(i, dp)/11.0_dp), i=1, 10)]
               c%yd0 = spread(0.0_dp, 1, 10)
               call core_res(3, 0.0_dp, c%y0, c%yd0, delta)
               c%yd0 = -delta
            case default
               c%y0 = [1.0_dp, 2.0_dp]
               c%yd0 = [1.0_dp, 0.0_dp]
            end select
         end if
         p%ctx%id = c%id
         p%ctx%ml = -1
         p%ctx%mu = -1
         if (c%linear == DASKR_BANDED) then
            p%ctx%ml = c%ml
            p%ctx%mu = c%mu
         end if

         ! New API
         cfg%rtol = c%rtol
         cfg%atol = c%atol
         cfg%linear_solver = c%linear
         cfg%ml = c%ml
         cfg%mu = c%mu
         cfg%hmax = c%hmax
         cfg%h0 = c%h0
         cfg%max_order = c%max_order
         cfg%nonnegative = c%nonneg
         if (allocated(c%constraints)) cfg%constraints = c%constraints
         cfg%initial_conditions = c%ic
         if (allocated(c%algebraic)) cfg%algebraic = c%algebraic
         cfg%exclude_algebraic = c%excl
         cfg%initial_max_iterations = c%mxnit
         cfg%initial_max_jacobians = c%mxnj
         cfg%initial_max_h = c%mxnh
         cfg%initial_line_search = c%line_search
         cfg%initial_newton_factor = c%epin
         cfg%initial_step_tolerance = c%stptol
         cfg%krylov_max_dimension = c%maxl
         cfg%krylov_orthogonalization = c%kmp
         cfg%krylov_max_restarts = c%nrmax
         cfg%krylov_tolerance = c%epli
         cb%res => new_res
         if (c%use_jac) cb%jac => new_jac
         if (c%use_psetup) then
            cb%psetup => new_psetup
            cb%psolve => new_psolve
         end if
         if (c%nrt > 0) cb%roots => new_roots
         cb%data = c_loc(p%ctx)
         status = p%s%initialize(cb, n, cfg, nroots=c%nrt)
         if (status%code /= 0) return
         if (.not. status%ok()) call fail(name//': initialize is not ok()')
         status = p%s%start(c%t0, c%y0, c%yd0)
         if (status%code /= DASKR_SUCCESS .or. .not. status%ok()) &
            call fail(name//': start failed')

         ! Legacy
         p%info = 0
         p%iwork = 0
         p%rwork = 0
         p%ipar = [max(c%ml, -1), max(c%mu, -1), c%id]
         if (c%linear /= DASKR_BANDED) p%ipar(1:2) = -1
         p%t = c%t0
         p%y = c%y0
         p%yp = c%yd0
         allocate (p%jroot(max(c%nrt, 1)))
         p%jroot = 0
         p%first = .true.
         if (size(c%rtol) > 1 .or. size(c%atol) > 1) then
            p%info(2) = 1
            p%rtol = [(c%rtol(min(i, size(c%rtol))), i=1, n)]
            p%atol = [(c%atol(min(i, size(c%atol))), i=1, n)]
         else
            p%rtol = c%rtol
            p%atol = c%atol
         end if
         if (c%linear == DASKR_DENSE .and. c%use_jac) p%info(5) = 1
         if (c%linear == DASKR_BANDED) then
            p%info(6) = 1
            p%iwork(1) = c%ml
            p%iwork(2) = c%mu
            if (c%use_jac) p%info(5) = 1
         end if
         if (c%linear == DASKR_KRYLOV) then
            p%info(12) = 1
            if (c%use_psetup) then
               p%info(15) = 1
               p%iwork(27) = n
            end if
            if (c%maxl /= 0 .or. c%kmp /= 0 .or. c%nrmax /= 5 .or. c%epli /= 0.05_dp) then
               p%info(13) = 1
               p%iwork(24) = c%maxl
               if (c%maxl == 0) p%iwork(24) = min(5, n)
               p%iwork(25) = c%kmp
               if (c%kmp == 0) p%iwork(25) = p%iwork(24)
               p%iwork(26) = c%nrmax
               p%rwork(10) = c%epli
            end if
         end if
         if (c%hmax > 0) then
            p%info(7) = 1
            p%rwork(2) = c%hmax
         end if
         if (c%h0 /= 0) then
            p%info(8) = 1
            p%rwork(3) = c%h0
         end if
         if (c%max_order /= 5) then
            p%info(9) = 1
            p%iwork(3) = c%max_order
         end if
         p%info(10) = 0
         if (allocated(c%constraints)) p%info(10) = 1
         if (c%nonneg) p%info(10) = p%info(10) + 2
         lid = 41
         if (allocated(c%constraints)) then
            p%iwork(41:40 + n) = c%constraints
            lid = 41 + n
         end if
         p%info(11) = c%ic
         if (c%excl) p%info(16) = 1
         if (allocated(c%algebraic) .and. (c%ic == 1 .or. c%excl)) then
            p%iwork(lid:lid + n - 1) = merge(-1, 1, c%algebraic)
         end if
         if (c%ic /= 0 .and. (c%mxnit /= 0 .or. c%mxnj /= 0 .or. c%mxnh /= 0 &
                              .or. .not. c%line_search .or. c%epin /= 0 &
                              .or. c%stptol /= 0)) then
            p%info(17) = 1
            p%iwork(32) = c%mxnit
            if (c%mxnit == 0) p%iwork(32) = merge(15, 5, c%linear == DASKR_KRYLOV)
            p%iwork(33) = c%mxnj
            if (c%mxnj == 0) p%iwork(33) = merge(2, 6, c%linear == DASKR_KRYLOV)
            p%iwork(34) = c%mxnh
            if (c%mxnh == 0) p%iwork(34) = 5
            p%iwork(35) = merge(0, 1, c%line_search)
            p%rwork(15) = c%epin
            if (c%epin == 0) p%rwork(15) = 0.01_dp
            p%rwork(14) = c%stptol
            if (c%stptol == 0) p%rwork(14) = default_stptol()
         end if
      end associate
   end subroutine setup_pair

   subroutine call_legacy(p, tout, step, use_tstop, tstop, ic_only, idid)
      type(pair_t), intent(inout) :: p
      real(dp), intent(in) :: tout, tstop
      logical, intent(in) :: step, use_tstop, ic_only
      integer, intent(out) :: idid

      associate (c => p%c)
         p%info(1) = merge(0, 1, p%first)
         p%info(3) = merge(1, 0, step)
         p%info(4) = merge(1, 0, use_tstop)
         p%rwork(1) = tstop
         p%info(14) = merge(1, 0, ic_only)
         ! `correct_initial` computes the initial values again, if called again
         if (ic_only) p%info(11) = c%ic
         idid = 0
         if (c%linear == DASKR_KRYLOV) then
            if (c%use_psetup) then
               call ddaskr(leg_res, p%neq, p%t, p%y, p%yp, tout, p%info, p%rtol, &
                           p%atol, idid, p%rwork, lrw, p%iwork, liw, p%rpar, p%ipar, &
                           leg_psetup, leg_psol, leg_rt, c%nrt, p%jroot)
            else
               call ddaskr(leg_res, p%neq, p%t, p%y, p%yp, tout, p%info, p%rtol, &
                           p%atol, idid, p%rwork, lrw, p%iwork, liw, p%rpar, p%ipar, &
                           leg_psetup, leg_psol_null, leg_rt, c%nrt, p%jroot)
            end if
         else
            call ddaskr(leg_res, p%neq, p%t, p%y, p%yp, tout, p%info, p%rtol, p%atol, &
                        idid, p%rwork, lrw, p%iwork, liw, p%rpar, p%ipar, leg_jac, &
                        leg_psol_null, leg_rt, c%nrt, p%jroot)
         end if
         if (idid /= DASKR_ILLEGAL_INPUT) p%first = idid == DASKR_INITIAL_CONDITIONS
         ! As DASKR documents: after `idid = 4`, reset `info(11) = 0` and call again
         if (idid == DASKR_INITIAL_CONDITIONS) p%info(11) = 0
      end associate
   end subroutine call_legacy

   subroutine compare(p, name, status, idid)
      type(pair_t), intent(in) :: p
      character(len=*), intent(in) :: name
      type(daskr_status), intent(in) :: status
      integer, intent(in) :: idid

      type(daskr_statistics) :: st
      real(dp), allocatable :: rtol(:), atol(:)

      call record(p, name, idid)
      if (status%code /= idid) then
         call fail(name//': status differs from idid')
         return
      end if
      if (idid == DASKR_ILLEGAL_INPUT) then
         if (status%detail /= p%iwork(iwloc_ierr)) call fail(name//': reason differs')
         return
      end if
      st = p%s%statistics()
      if (st%nst /= p%iwork(iwloc_nst) .or. st%nre /= p%iwork(iwloc_nre) &
          .or. st%nje /= p%iwork(iwloc_nje) .or. st%netf /= p%iwork(iwloc_netf) &
          .or. st%ncfn /= p%iwork(iwloc_ncfn) .or. st%ncfl /= p%iwork(iwloc_ncfl) &
          .or. st%nni /= p%iwork(iwloc_nni) .or. st%nli /= p%iwork(iwloc_nli) &
          .or. st%nps /= p%iwork(iwloc_nps) .or. st%nrte /= p%iwork(iwloc_nrtfn)) then
         call fail(name//': counters differ')
      end if
      if (st%h_next /= p%rwork(rwloc_h) .or. st%tn /= p%rwork(rwloc_tn) &
          .or. st%h_last /= p%rwork(rwloc_hold) &
          .or. st%order_next /= p%iwork(iwloc_k) &
          .or. st%order_last /= p%iwork(iwloc_kold)) then
         call fail(name//': h, tn or orders differ')
      end if
      call p%s%tolerances(rtol, atol)
      if (size(rtol) /= size(p%rtol)) then
         call fail(name//': size of tolerances')
      else if (any(rtol /= p%rtol) .or. any(atol /= p%atol)) then
         call fail(name//': tolerances differ')
      end if
   end subroutine compare

   subroutine record(p, name, idid)
   !! Writes what the legacy driver returned, if `DASKR_API_RECORD` names a file.
      type(pair_t), intent(in) :: p
      character(len=*), intent(in) :: name
      integer, intent(in) :: idid
      character(len=256) :: fname
      integer :: flen
      integer, save :: unit = 0
      logical, save :: opened = .false.
      integer(int64) :: r(5 + size(p%rtol) + size(p%atol) + 2*p%neq)
      call get_environment_variable('DASKR_API_RECORD', fname, flen)
      if (flen == 0) return
      if (.not. opened) open (newunit=unit, file=fname(1:flen), status='replace', &
                              action='write')
      opened = .true.
      write (unit, '(a)') name
      write (unit, '(*(i0,1x))') idid, p%iwork(iwloc_ierr), p%iwork(iwloc_nst), &
         p%iwork(iwloc_nre), p%iwork(iwloc_nje), p%iwork(iwloc_netf), p%iwork(iwloc_ncfn), &
         p%iwork(iwloc_ncfl), p%iwork(iwloc_nni), p%iwork(iwloc_nli), p%iwork(iwloc_nps), &
         p%iwork(iwloc_nrtfn), p%iwork(iwloc_k), p%iwork(iwloc_kold), size(p%rtol), &
         size(p%atol), p%neq, p%c%nrt, p%jroot(1:p%c%nrt)
      r(1:5) = transfer([p%rwork(rwloc_h), p%rwork(rwloc_tn), p%rwork(rwloc_hold), p%t, &
                         0.0_dp], 0_int64, 5)
      r(6:) = transfer([p%rtol, p%atol, p%y(1:p%neq), p%yp(1:p%neq)], 0_int64, size(r) - 5)
      write (unit, '(*(z16.16,1x))') r
      flush (unit)
   end subroutine record

   subroutine finish(p, name, status, idid, t, y, ydot, roots)
      type(pair_t), intent(in) :: p
      character(len=*), intent(in) :: name
      type(daskr_status), intent(in) :: status
      integer, intent(in) :: idid
      real(dp), intent(in) :: t, y(:), ydot(:)
      integer, intent(in) :: roots(:)

      call compare(p, name, status, idid)
      if (idid == DASKR_ILLEGAL_INPUT) return
      if (t /= p%t) call fail(name//': t differs')
      if (any(y /= p%y(1:p%neq))) call fail(name//': y differs')
      if (any(ydot /= p%yp(1:p%neq))) call fail(name//': ydot differs')
      if (p%c%nrt > 0) then
         if (any(roots /= p%jroot(1:p%c%nrt))) call fail(name//': jroot differs')
      end if
   end subroutine finish

   function solve_pair(p, name, tout, tstop) result(status)
      type(pair_t), intent(inout) :: p
      character(len=*), intent(in) :: name
      real(dp), intent(in) :: tout
      real(dp), intent(in), optional :: tstop
      type(daskr_status) :: status
      real(dp) :: t, y(p%neq), ydot(p%neq), ts
      integer :: roots(max(p%c%nrt, 1)), idid
      ts = 0
      if (present(tstop)) ts = tstop
      roots = 0
      call call_legacy(p, tout, .false., present(tstop), ts, .false., idid)
      if (present(tstop) .and. p%c%nrt > 0) then
         status = p%s%solve(tout, t, y, ydot, tstop=tstop, roots=roots(1:p%c%nrt))
      else if (present(tstop)) then
         status = p%s%solve(tout, t, y, ydot, tstop=tstop)
      else if (p%c%nrt > 0) then
         status = p%s%solve(tout, t, y, ydot, roots=roots(1:p%c%nrt))
      else
         status = p%s%solve(tout, t, y, ydot)
      end if
      call finish(p, name, status, idid, t, y, ydot, roots)
   end function solve_pair

   function step_pair(p, name, tout, tstop) result(status)
      type(pair_t), intent(inout) :: p
      character(len=*), intent(in) :: name
      real(dp), intent(in) :: tout
      real(dp), intent(in), optional :: tstop
      type(daskr_status) :: status
      real(dp) :: t, y(p%neq), ydot(p%neq), ts
      integer :: roots(max(p%c%nrt, 1)), idid
      ts = 0
      if (present(tstop)) ts = tstop
      roots = 0
      call call_legacy(p, tout, .true., present(tstop), ts, .false., idid)
      if (present(tstop)) then
         status = p%s%step(tout, t, y, ydot, tstop=tstop, roots=roots(1:p%c%nrt))
      else
         status = p%s%step(tout, t, y, ydot, roots=roots(1:p%c%nrt))
      end if
      call finish(p, name, status, idid, t, y, ydot, roots)
   end function step_pair

   function ic_pair(p, name, tout, tstop) result(status)
      type(pair_t), intent(inout) :: p
      character(len=*), intent(in) :: name
      real(dp), intent(in) :: tout
      real(dp), intent(in), optional :: tstop
      type(daskr_status) :: status
      real(dp) :: y(p%neq), ydot(p%neq), ts
      integer :: idid
      ts = 0
      if (present(tstop)) ts = tstop
      call call_legacy(p, tout, .false., present(tstop), ts, .true., idid)
      if (present(tstop)) then
         status = p%s%correct_initial(tout, y, ydot, tstop=tstop)
      else
         status = p%s%correct_initial(tout, y, ydot)
      end if
      call compare(p, name, status, idid)
      if (status%code /= DASKR_ILLEGAL_INPUT) then
         if (any(y /= p%y(1:p%neq)) .or. any(ydot /= p%yp(1:p%neq))) &
            call fail(name//': corrected y or ydot differ')
      end if
   end function ic_pair

   function max_step_pair(p, hmax) result(status)
      type(pair_t), intent(inout) :: p
      real(dp), intent(in) :: hmax
      type(daskr_status) :: status
      p%info(7) = merge(1, 0, hmax > 0)
      p%rwork(2) = hmax
      status = p%s%set_max_step(hmax)
   end function max_step_pair

   function max_order_pair(p, m) result(status)
      type(pair_t), intent(inout) :: p
      integer, intent(in) :: m
      type(daskr_status) :: status
      p%info(9) = 1
      p%iwork(3) = m
      status = p%s%set_max_order(m)
   end function max_order_pair

end module api_pair

program test_api
!! The Fortran API: life cycle and checks, equality with the legacy driver bit by bit,
!! and two solvers interleaved.

   use, intrinsic :: iso_c_binding, only: c_loc
   use daskr_kinds, only: dp
   use daskr, only: daskr_solver, daskr_config, daskr_callbacks, daskr_status, &
      daskr_statistics, DASKR_DENSE, DASKR_BANDED, DASKR_KRYLOV, DASKR_IC_NONE, &
      DASKR_IC_ALGEBRAIC, DASKR_IC_Y, DASKR_ILLEGAL_INPUT, DASKR_INITIAL_CONDITIONS, &
      DASKR_TOO_MUCH_ACCURACY, DASKR_TOO_MANY_STEPS, DASKR_ROOT_FOUND, &
      DASKR_TSTOP_REACHED, DASKR_STEP_TAKEN, DASKR_TOUT_REACHED
   use daskr_status_codes, only: illegal_atol, illegal_callback, illegal_epli, &
      illegal_h0, illegal_hmax, illegal_ic_after_step, illegal_ic_controls, &
      illegal_icnstr, &
      illegal_id, illegal_kmp, illegal_maxl, illegal_maxord, illegal_ml, illegal_mu, &
      illegal_neq, illegal_not_initialized, illegal_not_started, illegal_nrmax, &
      illegal_nrt, illegal_option, illegal_rtol, illegal_size, illegal_tol_zero, &
      illegal_tout_behind_t, illegal_tout_equal_t, illegal_tout_too_close, &
      illegal_tstop_behind_tout, illegal_y_constraints
   use api_problems
   use api_pair
   implicit none

   call test_checks()
   call test_direct()
   call test_krylov()
   call test_roots_tstop_step()
   call test_initial_conditions()
   call test_options()
   call test_between_calls()
   call test_failures()
   call test_interleaved()

   if (nfail > 0) then
      print '(a,i0,a)', 'test_api: ', nfail, ' failures'
      error stop 1
   end if
   print '(a)', 'test_api: all passed'

contains

   function base_case(id, rtol, atol) result(c)
      integer, intent(in) :: id
      real(dp), intent(in) :: rtol, atol
      type(case_t) :: c
      c%id = id
      c%rtol = [rtol]
      c%atol = [atol]
   end function base_case

   subroutine expect(status, code, detail, name)
      type(daskr_status), intent(in) :: status
      integer, intent(in) :: code, detail
      character(len=*), intent(in) :: name
      if (status%code /= code .or. status%detail /= detail) then
         call fail(name//': status')
         print '(a,2i5,a,2i5)', '   got', status%code, status%detail, ' expected', &
            code, detail
      end if
   end subroutine expect

   subroutine need_ok(status, name)
      type(daskr_status), intent(in) :: status
      character(len=*), intent(in) :: name
      if (status%code <= 0 .or. .not. status%ok()) then
         call fail(name//': not a success')
         print '(a,2i5)', '   got', status%code, status%detail
      end if
   end subroutine need_ok

   subroutine ill(status, reason, name)
      type(daskr_status), intent(in) :: status
      integer, intent(in) :: reason
      character(len=*), intent(in) :: name
      call expect(status, DASKR_ILLEGAL_INPUT, reason, name)
   end subroutine ill

   ! ---------------------------------------------------------------------------------
   ! Life cycle and checks
   ! ---------------------------------------------------------------------------------

   subroutine test_checks()
      type(daskr_solver) :: s
      type(daskr_config) :: cfg
      type(daskr_callbacks) :: cb
      type(ctx_t), target :: ctx
      type(daskr_status) :: st
      real(dp) :: t, y(3), yd(3)
      integer :: roots(1)

      ctx%id = 1
      cb%res => new_res
      cb%data = c_loc(ctx)
      cfg%rtol = [1.0e-6_dp]
      cfg%atol = [1.0e-8_dp]

      ! Not initialized
      call ill(s%start(0.0_dp, y, yd), illegal_not_initialized, 'start before init')
      call ill(s%solve(1.0_dp, t, y, yd), illegal_not_initialized, 'solve before init')
      call ill(s%step(1.0_dp, t, y, yd), illegal_not_initialized, 'step before init')
      call ill(s%correct_initial(1.0_dp), illegal_not_initialized, 'ic before init')
      call ill(s%set_max_step(1.0_dp), illegal_not_initialized, 'max_step before init')
      call ill(s%set_max_order(2), illegal_not_initialized, 'max_order before init')

      ! initialize
      call ill(s%initialize(cb, 0, cfg), illegal_neq, 'neq = 0')
      call ill(s%initialize(cb, 3, cfg, nroots=-1), illegal_nrt, 'nroots < 0')
      call ill(s%initialize(daskr_callbacks(), 3, cfg), illegal_callback, 'no res')
      call ill(s%initialize(cb, 3, cfg, nroots=1), illegal_callback, 'no roots')
      call check_cfg('no rtol', illegal_size, cfg, cb)
      call check_cfg('size rtol', illegal_size, cfg, cb)
      call check_cfg('size atol', illegal_size, cfg, cb)
      call check_cfg('size constraints', illegal_size, cfg, cb)
      call check_cfg('size algebraic', illegal_size, cfg, cb)
      call check_cfg('rtol < 0', illegal_rtol, cfg, cb)
      call check_cfg('atol < 0', illegal_atol, cfg, cb)
      call check_cfg('tol 0', illegal_tol_zero, cfg, cb)
      call check_cfg('maxord 0', illegal_maxord, cfg, cb)
      call check_cfg('maxord 6', illegal_maxord, cfg, cb)
      call check_cfg('ml', illegal_ml, cfg, cb)
      call check_cfg('ml big', illegal_ml, cfg, cb)
      call check_cfg('mu', illegal_mu, cfg, cb)
      call check_cfg('maxl', illegal_maxl, cfg, cb)
      call check_cfg('maxl neg', illegal_maxl, cfg, cb)
      call check_cfg('kmp', illegal_kmp, cfg, cb)
      call check_cfg('nrmax', illegal_nrmax, cfg, cb)
      call check_cfg('epli 0', illegal_epli, cfg, cb)
      call check_cfg('epli 1', illegal_epli, cfg, cb)
      call check_cfg('icnstr', illegal_icnstr, cfg, cb)
      call check_cfg('ic mxnit', illegal_ic_controls, cfg, cb)
      call check_cfg('ic epin', illegal_ic_controls, cfg, cb)
      call check_cfg('ic stptol', illegal_ic_controls, cfg, cb)
      call check_cfg('hmax', illegal_hmax, cfg, cb)
      call check_cfg('linear', illegal_option, cfg, cb)
      call check_cfg('ic option', illegal_option, cfg, cb)
      call check_cfg('max_steps', illegal_option, cfg, cb)
      call check_cfg('no algebraic', illegal_id, cfg, cb)
      call check_cfg('no algebraic excl', illegal_id, cfg, cb)

      ! Not started
      st = s%initialize(cb, 3, cfg)
      call expect(st, 0, 0, 'initialize')
      call ill(s%solve(1.0_dp, t, y, yd), illegal_not_started, 'solve before start')
      call ill(s%step(1.0_dp, t, y, yd), illegal_not_started, 'step before start')
      call ill(s%correct_initial(1.0_dp), illegal_not_started, 'ic before start')
      call ill(s%set_max_step(1.0_dp), illegal_not_started, 'max_step before start')
      call ill(s%set_max_order(2), illegal_not_started, 'max_order before start')
      call ill(s%start(0.0_dp, [1.0_dp, 0.0_dp], yd), illegal_size, 'size y0')
      call ill(s%start(0.0_dp, y, [1.0_dp]), illegal_size, 'size ydot0')

      ! start, solve
      y = [1.0_dp, 0.0_dp, 0.0_dp]
      yd = [-0.04_dp, 0.04_dp, 0.0_dp]
      call expect(s%start(0.0_dp, y, yd), 0, 0, 'start')
      call ill(s%solve(1.0_dp, t, y(1:2), yd), illegal_size, 'size y')
      call ill(s%solve(1.0_dp, t, y, yd(1:2)), illegal_size, 'size ydot')
      call ill(s%solve(1.0_dp, t, y, yd, roots=roots), illegal_size, 'roots, nroots = 0')
      call ill(s%solve(0.0_dp, t, y, yd), illegal_tout_equal_t, 'tout = t')
      call expect(s%start(1.0_dp, [1.0_dp, 0.0_dp, 0.0_dp], yd), 0, 0, 'start 1')
      call ill(s%solve(1.0_dp + 4.0e-16_dp, t, y, yd), illegal_tout_too_close, &
               'too close')
      call expect(s%start(0.0_dp, [1.0_dp, 0.0_dp, 0.0_dp], yd), 0, 0, 'start 0')
      call ill(s%solve(1.0_dp, t, y, yd, tstop=0.5_dp), illegal_tstop_behind_tout, &
               'tstop')
      call ill(s%correct_initial(1.0_dp), illegal_option, 'ic without option')
      ! The illegal calls left the first call as it was
      call need_ok(s%solve(1.0_dp, t, y, yd), 'solve after illegal input')
      call ill(s%solve(1.0_dp, t, y, yd), illegal_tout_equal_t, 'tout = t (continuation)')
      call need_ok(s%solve(2.0_dp, t, y, yd), 'continue after illegal input')
      call ill(s%set_max_step(-1.0_dp), illegal_hmax, 'set_max_step < 0')
      call ill(s%set_max_order(0), illegal_maxord, 'set_max_order 0')
      call ill(s%set_max_order(6), illegal_maxord, 'set_max_order 6')
      ! set_max_order cannot exceed the maximum order of initialize
      cfg%max_order = 1
      call expect(s%initialize(cb, 3, cfg), 0, 0, 're-initialize')
      call expect(s%start(0.0_dp, [1.0_dp, 0.0_dp, 0.0_dp], yd), 0, 0, 'start 2')
      call expect(s%set_max_order(3), 0, 0, 'set_max_order 3 (direct)')
      call ill(s%set_max_order(4), illegal_maxord, 'set_max_order > initial')

      ! constraints of y
      cfg%max_order = 5
      cfg%constraints = [1, 1, 1]
      call expect(s%initialize(cb, 3, cfg), 0, 0, 'initialize constraints')
      call expect(s%start(0.0_dp, [-1.0_dp, 0.0_dp, 0.0_dp], yd), 0, 0, 'start 3')
      call ill(s%solve(1.0_dp, t, y, yd), illegal_y_constraints, 'constraints of y')
      ! ic after a step, h0 with the wrong sign
      deallocate (cfg%constraints)
      cfg%initial_conditions = DASKR_IC_Y
      cfg%h0 = 1.0e-3_dp
      call expect(s%initialize(cb, 3, cfg), 0, 0, 'initialize ic')
      call expect(s%start(0.0_dp, [1.0_dp, 0.0_dp, 0.0_dp], yd), 0, 0, 'start 4')
      call ill(s%solve(-1.0_dp, t, y, yd), illegal_tout_behind_t, 'h0 vs tout')
      cfg%h0 = 0.0_dp
      call expect(s%initialize(cb, 3, cfg), 0, 0, 'initialize ic 2')
      call expect(s%start(0.0_dp, [1.0_dp, 0.0_dp, 0.0_dp], &
                          [-0.04_dp, 0.04_dp, 0.0_dp]), 0, 0, 'start 5')
      call need_ok(s%correct_initial(1.0_dp), 'correct_initial')
      call need_ok(s%solve(1.0_dp, t, y, yd), 'solve after correct_initial')
      call ill(s%correct_initial(2.0_dp), illegal_ic_after_step, 'ic after step')
      ! start again begins again
      call expect(s%start(0.0_dp, [1.0_dp, 0.0_dp, 0.0_dp], &
                          [-0.04_dp, 0.04_dp, 0.0_dp]), 0, 0, 'restart')
      call need_ok(s%correct_initial(1.0_dp), 'correct_initial after restart')
      call need_ok(s%correct_initial(1.0_dp), 'correct_initial twice')

   end subroutine test_checks

      subroutine check_cfg(what, reason, cfg, cb)
      !! Modifies a copy of the good configuration, as `what` says, and checks.
         character(len=*), intent(in) :: what
         integer, intent(in) :: reason
         type(daskr_config), intent(in) :: cfg
         type(daskr_callbacks), intent(in) :: cb
         type(daskr_config) :: c
         type(daskr_solver) :: s2
         real(dp) :: y(3), yd(3)
         c = cfg
         select case (what)
         case ('no rtol')
            deallocate (c%rtol)
         case ('size rtol')
            c%rtol = [1.0e-6_dp, 1.0e-6_dp]
         case ('size atol')
            c%atol = [1.0e-6_dp, 1.0e-6_dp]
         case ('size constraints')
            c%constraints = [1, 1]
         case ('size algebraic')
            c%algebraic = [.true.]
         case ('rtol < 0')
            c%rtol = [-1.0_dp]
         case ('atol < 0')
            c%atol = [-1.0_dp]
         case ('tol 0')
            c%rtol = [0.0_dp]
            c%atol = [0.0_dp]
         case ('maxord 0')
            c%max_order = 0
         case ('maxord 6')
            c%max_order = 6
         case ('ml')
            c%linear_solver = DASKR_BANDED
            c%ml = -1
         case ('ml big')
            c%linear_solver = DASKR_BANDED
            c%ml = 3
         case ('mu')
            c%linear_solver = DASKR_BANDED
            c%mu = 3
         case ('maxl')
            c%linear_solver = DASKR_KRYLOV
            c%krylov_max_dimension = 4
         case ('maxl neg')
            c%linear_solver = DASKR_KRYLOV
            c%krylov_max_dimension = -1
         case ('kmp')
            c%linear_solver = DASKR_KRYLOV
            c%krylov_max_dimension = 2
            c%krylov_orthogonalization = 3
         case ('nrmax')
            c%linear_solver = DASKR_KRYLOV
            c%krylov_max_restarts = -1
         case ('epli 0')
            c%linear_solver = DASKR_KRYLOV
            c%krylov_tolerance = 0.0_dp
         case ('epli 1')
            c%linear_solver = DASKR_KRYLOV
            c%krylov_tolerance = 1.0_dp
         case ('icnstr')
            c%constraints = [1, 3, 1]
         case ('ic mxnit')
            c%initial_conditions = DASKR_IC_Y
            c%initial_max_iterations = -1
         case ('ic epin')
            c%initial_conditions = DASKR_IC_Y
            c%initial_newton_factor = -1.0_dp
         case ('ic stptol')
            c%initial_conditions = DASKR_IC_Y
            c%initial_step_tolerance = -1.0_dp
         case ('hmax')
            c%hmax = -1.0_dp
         case ('linear')
            c%linear_solver = 3
         case ('ic option')
            c%initial_conditions = 3
         case ('max_steps')
            c%max_steps = 0
         case ('no algebraic')
            c%initial_conditions = DASKR_IC_ALGEBRAIC
         case ('no algebraic excl')
            c%exclude_algebraic = .true.
         end select
         call ill(s2%initialize(cb, 3, c), reason, what)
         y = 0.0_dp
         yd = 0.0_dp
         ! A failed initialize leaves the solver not initialized
         call ill(s2%start(0.0_dp, y, yd), illegal_not_initialized, what//': start')
      end subroutine check_cfg

   ! ---------------------------------------------------------------------------------
   ! Equality with the legacy driver
   ! ---------------------------------------------------------------------------------

   subroutine run_solves(c, name, touts, allow_failure)
   !! Runs a case with the touts; every call is compared with the legacy driver.
      type(case_t), intent(in) :: c
      character(len=*), intent(in) :: name
      real(dp), intent(in) :: touts(:)
      logical, intent(in), optional :: allow_failure
      type(pair_t), allocatable, target :: p
      type(daskr_status) :: st
      integer :: i

      allocate (p)
      p%c = c
      call setup_pair(p, name, st)
      if (st%code /= 0) then
         call fail(name//': setup')
         return
      end if
      do i = 1, size(touts)
         st = solve_pair(p, name, touts(i))
         if (st%code < 0) then
            if (present(allow_failure)) then
               if (allow_failure) cycle
            end if
            call fail(name//': unexpected failure')
            print '(a,2i5)', '   ', st%code, st%detail
            return
         end if
      end do
   end subroutine run_solves

   subroutine test_direct()
      type(case_t) :: c

      c = base_case(1, 1.0e-6_dp, 1.0e-9_dp)
      call run_solves(c, 'dense', [0.4_dp, 4.0_dp, 40.0_dp, 400.0_dp])
      c%use_jac = .true.
      call run_solves(c, 'dense jac', [0.4_dp, 4.0_dp, 40.0_dp, 400.0_dp])
      c%linear = DASKR_BANDED
      c%ml = 2
      c%mu = 1
      call run_solves(c, 'banded robertson jac', [0.4_dp, 4.0_dp, 40.0_dp])
      c%use_jac = .false.
      call run_solves(c, 'banded robertson', [0.4_dp, 4.0_dp, 40.0_dp])

      c = base_case(3, 1.0e-6_dp, 1.0e-8_dp)
      c%linear = DASKR_BANDED
      c%ml = 1
      c%mu = 1
      call run_solves(c, 'heat banded', [0.01_dp, 0.05_dp, 0.2_dp, 1.0_dp])
      c%use_jac = .true.
      call run_solves(c, 'heat banded jac', [0.01_dp, 0.05_dp, 0.2_dp, 1.0_dp])
      c%linear = DASKR_DENSE
      call run_solves(c, 'heat dense jac', [0.01_dp, 0.05_dp, 0.2_dp, 1.0_dp])

      c = base_case(2, 1.0e-6_dp, 1.0e-8_dp)
      c%use_jac = .true.
      call run_solves(c, 'vdp', [0.5_dp, 1.0_dp, 2.0_dp, 3.0_dp])
      c%rtol = [1.0e-6_dp, 1.0e-8_dp]
      c%atol = [1.0e-8_dp, 1.0e-6_dp]
      call run_solves(c, 'vdp vector tolerances', [0.5_dp, 1.0_dp, 2.0_dp, 3.0_dp])
      c%rtol = [1.0e-6_dp]
      call run_solves(c, 'vdp vector atol', [0.5_dp, 1.0_dp, 2.0_dp, 3.0_dp])
      c%atol = [1.0e-8_dp]
      c%rtol = [1.0e-6_dp, 1.0e-8_dp]
      call run_solves(c, 'vdp vector rtol', [0.5_dp, 1.0_dp, 2.0_dp, 3.0_dp], .true.)
   end subroutine test_direct

   subroutine test_krylov()
      type(case_t) :: c

      c = base_case(1, 1.0e-6_dp, 1.0e-9_dp)
      c%linear = DASKR_KRYLOV
      call run_solves(c, 'krylov robertson', [0.4_dp, 4.0_dp, 40.0_dp])
      c%use_psetup = .true.
      call run_solves(c, 'krylov robertson psetup', [0.4_dp, 4.0_dp, 40.0_dp, 400.0_dp])
      c = base_case(3, 1.0e-6_dp, 1.0e-8_dp)
      c%linear = DASKR_KRYLOV
      c%use_psetup = .true.
      call run_solves(c, 'krylov heat psetup', [0.01_dp, 0.05_dp, 0.2_dp, 1.0_dp])
      c%use_psetup = .false.
      call run_solves(c, 'krylov heat', [0.01_dp, 0.05_dp, 0.2_dp, 1.0_dp])
      c%maxl = 7
      c%kmp = 4
      c%nrmax = 2
      c%epli = 0.1_dp
      c%use_psetup = .true.
      call run_solves(c, 'krylov heat controls', [0.01_dp, 0.05_dp, 0.2_dp, 1.0_dp])
      c%kmp = 0
      c%nrmax = 0
      call run_solves(c, 'krylov heat nrmax 0', [0.01_dp, 0.05_dp, 0.2_dp, 1.0_dp])
   end subroutine test_krylov

   subroutine test_roots_tstop_step()
      type(case_t) :: c
      type(pair_t), allocatable, target :: p
      type(daskr_status) :: st
      integer :: i

      c = base_case(2, 1.0e-6_dp, 1.0e-8_dp)
      c%use_jac = .true.
      c%nrt = 2
      allocate (p)
      p%c = c
      call setup_pair(p, 'vdp roots', st)
      do i = 1, 12
         st = solve_pair(p, 'vdp roots', 20.0_dp)
         if (st%code < 0) call fail('vdp roots: failure')
         if (st%code /= DASKR_ROOT_FOUND) exit
      end do
      if (i < 3) call fail('vdp roots: found too few roots')
      deallocate (p)

      c = base_case(1, 1.0e-6_dp, 1.0e-9_dp)
      c%nrt = 2
      allocate (p)
      p%c = c
      call setup_pair(p, 'robertson roots tstop', st)
      st = solve_pair(p, 'roots tstop 1', 0.25_dp, tstop=0.3_dp)
      if (st%code < 0) call fail('tstop 0.3 failed')
      st = solve_pair(p, 'roots tstop 2', 2.0_dp, tstop=5.0_dp)
      st = solve_pair(p, 'roots tstop 3', 5.0_dp, tstop=5.0_dp)
      st = solve_pair(p, 'roots tstop 4', 1.0e3_dp, tstop=1.0e3_dp)
      st = solve_pair(p, 'roots tstop 5', 1.0e4_dp)
      deallocate (p)

      ! tstop in the first call
      c = base_case(3, 1.0e-6_dp, 1.0e-8_dp)
      c%nrt = 1
      allocate (p)
      p%c = c
      call setup_pair(p, 'heat tstop first', st)
      st = solve_pair(p, 'heat tstop first 1', 0.05_dp, tstop=0.1_dp)
      if (st%code < 0) call fail('heat: tstop failed')
      st = solve_pair(p, 'heat tstop first 2', 1.0_dp)
      deallocate (p)

      ! step mode
      c = base_case(1, 1.0e-6_dp, 1.0e-9_dp)
      c%use_jac = .true.
      c%nrt = 1
      allocate (p)
      p%c = c
      call setup_pair(p, 'step', st)
      do i = 1, 25
         st = step_pair(p, 'step', 100.0_dp)
         if (st%code /= DASKR_STEP_TAKEN .and. st%code /= DASKR_ROOT_FOUND) &
            call fail('step: unexpected status')
      end do
      st = solve_pair(p, 'step then solve', 10.0_dp)
      st = step_pair(p, 'step with tstop', 15.0_dp, tstop=20.0_dp)
      st = step_pair(p, 'step with tstop 2', 100.0_dp, tstop=20.0_dp)
      deallocate (p)
   end subroutine test_roots_tstop_step

   subroutine test_initial_conditions()
      type(case_t) :: c
      real(dp) :: delta(10)
      integer :: i
      type(pair_t), allocatable, target :: p
      type(daskr_status) :: st

      ! Index-1 DAE, inconsistent y(2); algebraic computed
      c = base_case(4, 1.0e-6_dp, 1.0e-8_dp)
      c%ic = DASKR_IC_ALGEBRAIC
      c%algebraic = [.false., .true.]
      c%y0 = [1.0_dp, 0.5_dp]
      c%yd0 = [0.0_dp, 0.0_dp]
      allocate (p)
      p%c = c
      call setup_pair(p, 'ic algebraic', st)
      st = ic_pair(p, 'ic algebraic: correct_initial', 1.0_dp)
      if (st%code /= DASKR_INITIAL_CONDITIONS) call fail('ic algebraic: not computed')
      st = solve_pair(p, 'ic algebraic: solve', 1.0_dp)
      st = solve_pair(p, 'ic algebraic: solve 2', 2.0_dp)
      deallocate (p)

      ! Same, with a `tstop` that bounds the first step size, and one behind `tout`
      allocate (p)
      p%c = c
      call setup_pair(p, 'ic tstop', st)
      st = ic_pair(p, 'ic tstop: correct_initial', 1.0_dp, tstop=1.0e-6_dp)
      st = ic_pair(p, 'ic tstop: behind tout', 1.0_dp, tstop=-1.0_dp)
      st = solve_pair(p, 'ic tstop: solve', 1.0_dp)
      deallocate (p)

      ! Same, computed by the first solve
      allocate (p)
      p%c = c
      call setup_pair(p, 'ic by solve', st)
      st = solve_pair(p, 'ic by solve 1', 1.0_dp)
      st = solve_pair(p, 'ic by solve 2', 2.0_dp)
      deallocate (p)

      ! Robertson, y from ydot (mode 2), and with the controls
      c = base_case(1, 1.0e-6_dp, 1.0e-9_dp)
      c%ic = DASKR_IC_Y
      c%y0 = [0.99_dp, 0.004_dp, 0.006_dp]
      c%yd0 = [-0.04_dp, 0.04_dp, 0.0_dp]
      allocate (p)
      p%c = c
      call setup_pair(p, 'ic y', st)
      st = ic_pair(p, 'ic y: correct_initial', 1.0_dp)
      st = solve_pair(p, 'ic y: solve', 1.0_dp)
      st = solve_pair(p, 'ic y: solve 2', 10.0_dp)
      deallocate (p)

      c%mxnit = 8
      c%mxnj = 3
      c%mxnh = 4
      c%line_search = .false.
      c%epin = 0.02_dp
      c%stptol = 1.0e-8_dp
      call run_ic_case(c, 'ic y controls', .false.)
      c%linear = DASKR_KRYLOV
      c%use_psetup = .true.
      call run_ic_case(c, 'ic y krylov controls', .false.)
      c = base_case(1, 1.0e-6_dp, 1.0e-9_dp)
      c%ic = DASKR_IC_Y
      c%linear = DASKR_KRYLOV
      c%y0 = [0.99_dp, 0.004_dp, 0.006_dp]
      c%yd0 = [-0.04_dp, 0.04_dp, 0.0_dp]
      call run_ic_case(c, 'ic y krylov', .false.)

      ! Heat: y from ydot, a linear problem
      c = base_case(3, 1.0e-6_dp, 1.0e-8_dp)
      c%ic = DASKR_IC_Y
      c%y0 = [(sin(3.14159265_dp*real(i, dp)/11.0_dp), i=1, 10)]
      c%yd0 = spread(0.0_dp, 1, 10)
      call core_res(3, 0.0_dp, c%y0, c%yd0, delta)
      c%yd0 = -delta
      c%y0 = 0.9_dp*c%y0
      call run_ic_case(c, 'ic y heat', .true.)
      c%linear = DASKR_KRYLOV
      c%use_psetup = .true.
      call run_ic_case(c, 'ic y heat krylov', .true.)
      c%mxnit = 12
      c%mxnj = 4
      c%line_search = .false.
      call run_ic_case(c, 'ic y heat krylov controls', .true.)

      ! Algebraic with the exclusion from the error test, and the constraints
      c = base_case(1, 1.0e-6_dp, 1.0e-9_dp)
      c%ic = DASKR_IC_ALGEBRAIC
      c%algebraic = [.false., .false., .true.]
      c%excl = .true.
      c%constraints = [1, 1, 1]
      c%y0 = [1.0_dp, 0.0_dp, 0.3_dp]
      c%yd0 = [-0.04_dp, 0.04_dp, 0.0_dp]
      call run_ic_case(c, 'ic algebraic excl constraints', .true.)
      c%linear = DASKR_KRYLOV
      call run_ic_case(c, 'ic algebraic excl constraints krylov', .false.)
      c%ic = DASKR_IC_NONE
      c%y0 = [1.0_dp, 0.0_dp, 0.0_dp]
      c%nonneg = .true.
      call run_solves(c, 'excl, constraints, nonneg', [0.4_dp, 4.0_dp, 40.0_dp])
      c%linear = DASKR_DENSE
      c%algebraic = [.false., .false., .false.]
      call run_solves(c, 'excl, all differential', [0.4_dp, 4.0_dp])
   end subroutine test_initial_conditions

   subroutine run_ic_case(c, name, must_work)
   !! correct_initial, then solve; and solve alone (the first solve does the calculation).
      type(case_t), intent(in) :: c
      character(len=*), intent(in) :: name
      logical, intent(in) :: must_work
      type(pair_t), allocatable, target :: p
      type(daskr_status) :: st

      allocate (p)
      p%c = c
      call setup_pair(p, name, st)
      st = ic_pair(p, name//': ic', 1.0_dp)
      if (must_work .and. st%code /= DASKR_INITIAL_CONDITIONS) &
         call fail(name//': ic did not work')
      st = solve_pair(p, name//': solve', 1.0_dp)
      st = solve_pair(p, name//': solve 2', 5.0_dp)
      deallocate (p)
      allocate (p)
      p%c = c
      call setup_pair(p, name, st)
      st = solve_pair(p, name//': first solve', 1.0_dp)
      st = solve_pair(p, name//': first solve 2', 5.0_dp)
   end subroutine run_ic_case

   subroutine test_options()
      type(case_t) :: c

      c = base_case(1, 1.0e-6_dp, 1.0e-9_dp)
      c%h0 = 1.0e-5_dp
      call run_solves(c, 'h0', [0.4_dp, 4.0_dp])
      c%h0 = 0
      c%hmax = 0.05_dp
      call run_solves(c, 'hmax', [0.4_dp, 4.0_dp])
      c%hmax = 0
      c%max_order = 3
      call run_solves(c, 'max_order 3', [0.4_dp, 4.0_dp, 40.0_dp])
      c%max_order = 1
      call run_solves(c, 'max_order 1', [0.4_dp, 1.0_dp], allow_failure=.true.)
      c%max_order = 2
      c%h0 = 1.0e-4_dp
      c%hmax = 1.0_dp
      c%linear = DASKR_KRYLOV
      call run_solves(c, 'krylov h0 hmax max_order 2', [0.4_dp, 4.0_dp])
      c = base_case(1, 1.0e-6_dp, 1.0e-9_dp)
      c%nonneg = .true.
      call run_solves(c, 'nonneg', [0.4_dp, 4.0_dp, 40.0_dp])
      c%constraints = [1, 1, 1]
      call run_solves(c, 'nonneg and constraints', [0.4_dp, 4.0_dp, 40.0_dp])
      c%nonneg = .false.
      call run_solves(c, 'constraints', [0.4_dp, 4.0_dp, 40.0_dp])
   end subroutine test_options

   subroutine test_between_calls()
      type(case_t) :: c
      type(pair_t), allocatable, target :: p
      type(daskr_status) :: st
      integer :: k
      type(daskr_statistics) :: sx

      c = base_case(1, 1.0e-6_dp, 1.0e-9_dp)
      allocate (p)
      p%c = c
      call setup_pair(p, 'between', st)
      st = solve_pair(p, 'between 1', 0.4_dp)
      st = max_step_pair(p, 0.02_dp)
      call need_ok_code(st, 'set_max_step')
      st = solve_pair(p, 'between 2', 0.8_dp)
      sx = p%s%statistics()
      k = sx%order_next
      st = max_order_pair(p, k)
      call need_ok_code(st, 'set_max_order')
      if (k > 1) call ill(p%s%set_max_order(k - 1), illegal_maxord, 'order below')
      st = solve_pair(p, 'between 3', 4.0_dp)
      st = max_step_pair(p, 0.0_dp)
      sx = p%s%statistics()
      k = sx%order_next
      st = max_order_pair(p, min(5, k + 1))
      st = solve_pair(p, 'between 4', 40.0_dp)
      deallocate (p)

      ! Krylov: the order can only be lowered
      c%linear = DASKR_KRYLOV
      c%use_psetup = .true.
      allocate (p)
      p%c = c
      call setup_pair(p, 'between krylov', st)
      st = solve_pair(p, 'between krylov 1', 0.4_dp)
      st = max_order_pair(p, 5)
      st = max_step_pair(p, 0.05_dp)
      st = solve_pair(p, 'between krylov 2', 4.0_dp)
   end subroutine test_between_calls

   subroutine test_failures()
      type(case_t) :: c
      type(pair_t), allocatable, target :: p
      type(daskr_status) :: st
      real(dp), allocatable :: rtol(:), atol(:)

      ! Too much accuracy: the tolerances are increased; a continuation works
      c = base_case(1, 1.0e-18_dp, 1.0e-20_dp)
      allocate (p)
      p%c = c
      call setup_pair(p, 'accuracy', st)
      st = solve_pair(p, 'accuracy 1', 1.0_dp)
      if (st%code /= DASKR_TOO_MUCH_ACCURACY) call fail('accuracy: expected -2')
      call p%s%tolerances(rtol, atol)
      if (rtol(1) <= 1.0e-18_dp) call fail('accuracy: rtol not increased')
      st = solve_pair(p, 'accuracy 2', 1.0_dp)
      st = solve_pair(p, 'accuracy 3', 10.0_dp)
      ! start restores the tolerances
      st = p%s%start(0.0_dp, p%c%y0, p%c%yd0)
      call p%s%tolerances(rtol, atol)
      if (rtol(1) /= 1.0e-18_dp) call fail('start: tolerances not restored')
      deallocate (p)

      ! Too many steps (500 in each call)
      c = base_case(2, 1.0e-8_dp, 1.0e-10_dp)
      c%use_jac = .true.
      allocate (p)
      p%c = c
      call setup_pair(p, 'many steps', st)
      st = solve_pair(p, 'many steps 1', 100.0_dp)
      if (st%code /= DASKR_TOO_MANY_STEPS) call fail('many steps: expected -1')
      st = solve_pair(p, 'many steps 2', 100.0_dp)
      st = solve_pair(p, 'many steps 3', 100.0_dp)
      deallocate (p)

      ! Too many steps, then the first call (initial conditions) of a Krylov method
      c%linear = DASKR_KRYLOV
      c%use_psetup = .true.
      allocate (p)
      p%c = c
      call setup_pair(p, 'many steps krylov', st)
      st = solve_pair(p, 'many steps krylov 1', 100.0_dp)
      st = solve_pair(p, 'many steps krylov 2', 100.0_dp)
   end subroutine test_failures

   ! ---------------------------------------------------------------------------------
   ! Two solvers, interleaved
   ! ---------------------------------------------------------------------------------

   subroutine test_interleaved()
      type(daskr_solver) :: sa, sb, ra, rb
      type(daskr_config) :: ca, cb2
      type(daskr_callbacks) :: cba, cbb
      type(ctx_t), target :: xa, xb, ya, yb
      type(daskr_status) :: st
      real(dp) :: ta, tb, ya1(3), yda(3), yb1(2), ydb(2), tout
      real(dp) :: ra_t(6), rb_t(6), ra_y(3, 6), rb_y(2, 6), ra_yd(3, 6), rb_yd(2, 6)
      real(dp) :: ta2, tb2, y2a(3), y2b(2), yd2a(3), yd2b(2)
      type(daskr_statistics) :: s1, s2, s3
      integer :: i, rootsb(2)
      real(dp), parameter :: toa(6) = [0.4_dp, 4.0_dp, 40.0_dp, 400.0_dp, 4000.0_dp, &
                                       4.0e4_dp]
      real(dp), parameter :: tob(6) = [0.5_dp, 1.0_dp, 2.0_dp, 4.0_dp, 8.0_dp, 16.0_dp]

      xa%id = 1
      xb%id = 2
      ya%id = 1
      yb%id = 2
      ca%rtol = [1.0e-6_dp]
      ca%atol = [1.0e-9_dp]
      cb2%rtol = [1.0e-6_dp]
      cb2%atol = [1.0e-8_dp]
      cb2%linear_solver = DASKR_KRYLOV
      cba%res => new_res
      cba%data = c_loc(xa)
      cbb%res => new_res
      cbb%roots => new_roots
      cbb%data = c_loc(xb)

      ! Interleaved: solver a (Robertson, dense) and b (Van der Pol, Krylov, roots)
      call need_ok_code(sa%initialize(cba, 3, ca), 'a')
      call need_ok_code(sb%initialize(cbb, 2, cb2, nroots=2), 'b')
      call need_ok_code(sa%start(0.0_dp, [1.0_dp, 0.0_dp, 0.0_dp], &
                                 [-0.04_dp, 0.04_dp, 0.0_dp]), 'a start')
      call need_ok_code(sb%start(0.0_dp, [2.0_dp, 0.0_dp], [0.0_dp, -200.0_dp]), &
                        'b start')
      do i = 1, 6
         st = sa%solve(toa(i), ta, ya1, yda)
         call need_ok(st, 'interleaved a')
         ra_t(i) = ta
         ra_y(:, i) = ya1
         ra_yd(:, i) = yda
         st = sb%solve(tob(i), tb, yb1, ydb, roots=rootsb)
         call need_ok(st, 'interleaved b')
         rb_t(i) = tb
         rb_y(:, i) = yb1
         rb_yd(:, i) = ydb
      end do
      s1 = sa%statistics()
      s2 = sb%statistics()

      ! Alone
      call need_ok_code(ra%initialize(cba, 3, ca), 'ra')
      call need_ok_code(ra%start(0.0_dp, [1.0_dp, 0.0_dp, 0.0_dp], &
                                 [-0.04_dp, 0.04_dp, 0.0_dp]), 'ra start')
      do i = 1, 6
         st = ra%solve(toa(i), ta2, y2a, yd2a)
         if (ta2 /= ra_t(i) .or. any(y2a /= ra_y(:, i)) .or. any(yd2a /= ra_yd(:, i))) &
            call fail('interleaved: a differs from a alone')
      end do
      s3 = ra%statistics()
      if (s3%nst /= s1%nst .or. s3%nre /= s1%nre) &
         call fail('interleaved: counters of a')
      call need_ok_code(rb%initialize(cbb, 2, cb2, nroots=2), 'rb')
      call need_ok_code(rb%start(0.0_dp, [2.0_dp, 0.0_dp], [0.0_dp, -200.0_dp]), &
                        'rb start')
      do i = 1, 6
         tout = tob(i)
         st = rb%solve(tout, tb2, y2b, yd2b, roots=rootsb)
         if (tb2 /= rb_t(i) .or. any(y2b /= rb_y(:, i)) .or. any(yd2b /= rb_yd(:, i))) &
            call fail('interleaved: b differs from b alone')
      end do
      s3 = rb%statistics()
      if (s3%nst /= s2%nst .or. s3%nre /= s2%nre &
          .or. s3%nrte /= s2%nrte) call fail('interleaved: counters of b')
   end subroutine test_interleaved

   subroutine need_ok_code(status, name)
   !! `initialize` and `start` return the code 0.
      type(daskr_status), intent(in) :: status
      character(len=*), intent(in) :: name
      if (status%code /= 0) call fail(name//': status /= 0')
   end subroutine need_ok_code

end program test_api
