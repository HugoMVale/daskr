module preconditioners_m
!! Procedures for [[test_preconditioners]]: the preconditioner types against the legacy
!! procedures, bit by bit.

   use, intrinsic :: iso_c_binding, only: c_ptr, c_loc, c_f_pointer
   use daskr, only: dp, banded_preconditioner, ilu_options, ilu_preconditioner, &
                    rbd_preconditioner, rbg_preconditioner, ILU_METHOD_ILUT, &
                    ILU_METHOD_ILUTP
   implicit none
   private

   public :: nfail, check, residual_core, res_new, make_state, rates, &
             reaction_vector, rhs_vector, problem_t

   integer :: nfail = 0

   type :: problem_t
      !! Grid `mx` by `neq/mx` and the diffusion coefficient.
      integer :: neq = 0
      integer :: mx = 0
      real(dp) :: kappa = 1.0_dp
      integer :: fail = 0
         !! `ierr` returned by `res_new`.
      integer :: ncalls = 0
   end type problem_t

contains

   subroutine check(ok, msg)
      logical, intent(in) :: ok
      character(len=*), intent(in) :: msg
      if (.not. ok) then
         nfail = nfail + 1
         print '(2a)', 'FAILED: ', msg
      end if
   end subroutine check

   pure subroutine residual_core(neq, mx, kappa, t, y, ydot, delta)
   !! Diffusion on a grid `mx` by `neq/mx`, with a nonlinear reaction.
      integer, intent(in) :: neq, mx
      real(dp), intent(in) :: kappa, t, y(neq), ydot(neq)
      real(dp), intent(out) :: delta(neq)
      integer :: i, ix, iy, my
      real(dp) :: lap
      my = neq/mx
      do i = 1, neq
         ix = mod(i - 1, mx) + 1
         iy = (i - 1)/mx + 1
         lap = 0
         if (ix > 1) lap = lap + (y(i - 1) - y(i))
         if (ix < mx) lap = lap + (y(i + 1) - y(i))
         if (iy > 1) lap = lap + (y(i - mx) - y(i))
         if (iy < my) lap = lap + (y(i + mx) - y(i))
         delta(i) = ydot(i) - kappa*lap + 0.1_dp*y(i)**2 + t*y(i)
      end do
   end subroutine residual_core

   subroutine res_new(neq, t, y, ydot, cj, delta, ierr, data)
      integer, intent(in) :: neq
      real(dp), intent(in) :: t, y(neq), ydot(neq), cj
      real(dp), intent(out) :: delta(neq)
      integer, intent(inout) :: ierr
      type(c_ptr), value :: data
      type(problem_t), pointer :: p
      call c_f_pointer(data, p)
      p%ncalls = p%ncalls + 1
      call residual_core(neq, p%mx, p%kappa, t, y, ydot, delta)
      if (p%fail /= 0) ierr = p%fail
   end subroutine res_new

   subroutine make_state(neq, y, ydot, rewt)
      integer, intent(in) :: neq
      real(dp), intent(out) :: y(neq), ydot(neq), rewt(neq)
      integer :: i
      do i = 1, neq
         y(i) = 1.0_dp + 0.1_dp*i + 0.3_dp*sin(1.7_dp*i)
         ydot(i) = 0.2_dp*cos(0.9_dp*i)
         rewt(i) = 1.0_dp/(1e-3_dp*abs(y(i)) + 1e-5_dp)
      end do
   end subroutine make_state

   pure subroutine rhs_vector(neq, k, b)
   !! `k = 1..neq`: unit vector; `k > neq`: a deterministic vector.
      integer, intent(in) :: neq, k
      real(dp), intent(out) :: b(neq)
      integer :: i
      if (k <= neq) then
         b = 0
         b(k) = 1
      else
         do i = 1, neq
            b(i) = sin(0.37_dp*i*(k - neq)) + 0.5_dp
         end do
      end if
   end subroutine rhs_vector

   pure subroutine rates(t, jx, jy, uxy, rxy)
   !! Reaction of a food-web-like system with 3 variables per point, the last algebraic.
      real(dp), intent(in) :: t
      integer, intent(in) :: jx, jy
      real(dp), intent(in) :: uxy(*)
      real(dp), intent(out) :: rxy(*)
      rxy(1) = uxy(1)*(1.0_dp - 0.5_dp*uxy(2) - 0.1_dp*uxy(3)) + 0.01_dp*jx
      rxy(2) = uxy(2)*(0.3_dp*uxy(1) - 0.7_dp) + 0.01_dp*jy + 0.001_dp*t
      rxy(3) = uxy(1) + uxy(2)*uxy(2) - (1.0_dp + 0.1_dp*jx)*uxy(3)
   end subroutine rates

   pure subroutine reaction_vector(mx, my, ns, t, u, r)
      integer, intent(in) :: mx, my, ns
      real(dp), intent(in) :: t, u(*)
      real(dp), intent(out) :: r(*)
      integer :: jx, jy, j0
      j0 = 0
      do jy = 1, my
         do jx = 1, mx
            call rates(t, jx, jy, u(j0 + 1), r(j0 + 1))
            j0 = j0 + ns
         end do
      end do
   end subroutine reaction_vector

end module preconditioners_m

program test_preconditioners
!! The types banded_preconditioner, ilu_preconditioner, rbd_preconditioner and
!! rbg_preconditioner against the legacy procedures (same inputs; setup and solve results
!! equal bit by bit), the error flags, and two objects of the same type used alternately.
!!
!! The results of the legacy procedures (`pjac_banpre`, `psol_banpre`, ...) are in
!! `test/preconditioners_expected.txt`, in the order of the calls: the procedures wrote
!! them before they were removed: `DASKR_PRE_RECORD=file` with the test of commit
!! 31546c9. The current code cannot write it, so these cases must not change. The test
!! runs from the root of the repository. The solutions are compared bit by bit with
!! `DASKR_STRICT=1` (debug, reference BLAS, like the recording), otherwise to a relative
!! 1e-8.

   use, intrinsic :: iso_c_binding, only: c_loc
   use, intrinsic :: iso_fortran_env, only: int64
   use preconditioners_m
   use daskr, only: dp, banded_preconditioner, ilu_options, ilu_preconditioner, &
                    rbd_preconditioner, rbg_preconditioner, ILU_METHOD_ILUT, &
                    ILU_METHOD_ILUTP
   implicit none

   character(len=*), parameter :: expected_file = 'test/preconditioners_expected.txt'

   call test_banded()
   call test_ilu()
   call test_rbd()
   call test_rbg()
   call alternate_rb()
   call alternate_banded()
   call alternate_ilu()
   call solve_without_setup()

   if (nfail > 0) then
      print '(a,i0,a)', 'test_preconditioners: ', nfail, ' failure(s)'
      stop 1
   end if
   print '(a)', 'test_preconditioners: all passed'

contains

   subroutine banded_new(neq, ml, mu, x, ierr, sol, pre, fail)
      integer, intent(in) :: neq, ml, mu
      real(dp), intent(in) :: x(:, :)
      integer, intent(out) :: ierr
      real(dp), intent(out) :: sol(:, :)
      type(banded_preconditioner), intent(inout) :: pre
      integer, intent(in), optional :: fail
      real(dp) :: y(neq), ydot(neq), rewt(neq), savr(neq), b(neq)
      type(problem_t), target :: prob
      integer :: k, ierr_init
      prob = problem_t(neq, neq, 0.7_dp, 0, 0)
      if (present(fail)) prob%fail = fail
      call pre%init(neq, ml, mu, ierr_init)
      call check(ierr_init == 0, 'banded init')
      call make_state(neq, y, ydot, rewt)
      call residual_core(neq, neq, 0.7_dp, 0.3_dp, y, ydot, savr)
      call pre%setup(res_new, c_loc(prob), neq, 0.3_dp, y, ydot, savr, rewt, 0.01_dp, &
                     5.0_dp, ierr)
      sol = 0
      if (ierr /= 0) return
      do k = 1, size(x, 2)
         b = x(:, k)
         call pre%solve(b, ierr_init)
         sol(:, k) = b
      end do
   end subroutine banded_new

   subroutine fill_rhs(neq, x)
      integer, intent(in) :: neq
      real(dp), intent(out) :: x(neq, neq + 3)
      integer :: k
      do k = 1, neq + 3
         call rhs_vector(neq, k, x(:, k))
      end do
   end subroutine fill_rhs

   subroutine test_banded()
      integer, parameter :: neq = 12
      real(dp) :: x(neq, neq + 3), s1(neq, neq + 3), s2(neq, neq + 3)
      type(banded_preconditioner) :: pre
      integer :: ie1, ie2, ierr
      type(problem_t), target :: prob

      call fill_rhs(neq, x)
      call banded_legacy(neq, 1, 1, x, ie1, s1)
      call banded_new(neq, 1, 1, x, ie2, s2, pre)
      call check(ie1 == 0 .and. ie2 == 0, 'banded: ierr')
      call check(same(s1, s2), 'banded: solutions differ from the legacy ones')
      call check(any(s2 /= x), 'banded: the solution is trivial')
      ! wider band than needed, and band covering the matrix
      call banded_legacy(neq, 3, 2, x, ie1, s1)
      call banded_new(neq, 3, 2, x, ie2, s2, pre)
      call check(same(s1, s2) .and. ie1 == ie2, 'banded: ml=3, mu=2')
      ! errors of init
      call pre%init(neq, neq, 0, ierr)
      call check(ierr == 2, 'banded: init ml')
      call pre%init(neq, 0, -1, ierr)
      call check(ierr == 3, 'banded: init mu')
      call pre%init(0, 0, 0, ierr)
      call check(ierr == 1, 'banded: init neq')
      ! setup without init
      call pre%setup(res_new, c_loc(prob), neq, 0.0_dp, x(:, 1), x(:, 1), x(:, 1), &
                     x(:, 1), 1.0_dp, 1.0_dp, ierr)
      call check(ierr == -99, 'banded: setup after a failed init')
      ! errors of res: positive and negative pass through
      call banded_new(neq, 1, 1, x, ie2, s2, pre, fail=1)
      call check(ie2 == 1, 'banded: res ierr > 0')
      call banded_new(neq, 1, 1, x, ie2, s2, pre, fail=-2)
      call check(ie2 == -2, 'banded: res ierr < 0')
   end subroutine test_banded

   subroutine ilu_new(neq, mx, o, x, ierr, sol, pre, nre)
      integer, intent(in) :: neq, mx
      type(ilu_options), intent(in) :: o
      real(dp), intent(in) :: x(:, :)
      integer, intent(out) :: ierr, nre
      real(dp), intent(out) :: sol(:, :)
      type(ilu_preconditioner), intent(inout) :: pre
      real(dp) :: y(neq), ydot(neq), rewt(neq), savr(neq), b(neq)
      type(problem_t), target :: prob
      integer :: k, ie
      prob = problem_t(neq, mx, 0.7_dp, 0, 0)
      call pre%init(neq, o, ie)
      call check(ie == 0, 'ilu init')
      call make_state(neq, y, ydot, rewt)
      call residual_core(neq, mx, 0.7_dp, 0.3_dp, y, ydot, savr)
      call pre%setup(res_new, c_loc(prob), neq, 0.3_dp, y, ydot, savr, rewt, 0.01_dp, &
                     5.0_dp, ierr)
      nre = pre%nre
      sol = 0
      if (ierr /= 0) return
      do k = 1, size(x, 2)
         b = x(:, k)
         call pre%solve(b, rewt, ie)
         sol(:, k) = b
      end do
   end subroutine ilu_new

   subroutine test_ilu()
      integer, parameter :: mx = 5, neq = mx*mx
      real(dp) :: x(neq, neq + 3), s1(neq, neq + 3), s2(neq, neq + 3)
      type(ilu_preconditioner) :: pre
      type(ilu_options) :: o
      integer :: ie1, ie2, n1, n2, ierr

      call fill_rhs(neq, x)
      o = ilu_options(ml=mx, mu=mx, lenpfac=5, lenplufac=10, method=ILU_METHOD_ILUT, &
                      lfil=4, tolilut=1e-3_dp)
      call ilu_legacy(neq, mx, o, x, ie1, s1, n1)
      call ilu_new(neq, mx, o, x, ie2, s2, pre, n2)
      call check(ie1 == 0 .and. ie2 == 0, 'ilu: ierr')
      call check(same(s1, s2), 'ilu: solutions differ from the legacy ones')
      call check(any(s2 /= x), 'ilu: the solution is trivial')
      call check(n1 == n2 .and. n1 > 0, 'ilu: number of calls of res')

      o = ilu_options(ml=mx, mu=mx, lenpfac=5, lenplufac=10, method=ILU_METHOD_ILUTP, &
                      lfil=6, reorder=.true., row_norm=.true., norm_type=2, &
                      scale_columns=.true., tolilut=1e-4_dp, permtol=0.1_dp)
      call ilu_legacy(neq, mx, o, x, ie1, s1, n1)
      call ilu_new(neq, mx, o, x, ie2, s2, pre, n2)
      call check(ie1 == 0 .and. ie2 == 0, 'ilu (ilutp, reorder, scalings): ierr')
      call check(same(s1, s2), 'ilu (ilutp, reorder, scalings): solutions differ')
      call check(n1 == n2, 'ilu (ilutp, reorder, scalings): calls of res')

      o = ilu_options(ml=mx, mu=mx, lenpfac=5, lenplufac=10, method=ILU_METHOD_ILUT, &
                      lfil=3, reorder=.true., row_norm=.true., norm_type=1, &
                      tolilut=1e-2_dp)
      call ilu_legacy(neq, mx, o, x, ie1, s1, n1)
      call ilu_new(neq, mx, o, x, ie2, s2, pre, n2)
      call check(same(s1, s2), 'ilu (ilut, reorder, row norm): solutions differ')

      ! errors
      o%lenpfac = 1
      call pre%init(neq, o, ierr)
      call check(ierr == 3, 'ilu: init lenpfac')
      o%lenpfac = 5
      o%tolilut = -1
      call pre%init(neq, o, ierr)
      call check(ierr == 21, 'ilu: init tolilut')
      o%tolilut = 0
      call pre%init(0, o, ierr)
      call check(ierr == 40, 'ilu: init neq')
      ! too few nonzeros allowed: lenpfac = 2 is below the 5 of the 2D Laplacian
      o = ilu_options(ml=mx, mu=mx, lenpfac=2, lenplufac=10, lfil=4, tolilut=1e-3_dp)
      call ilu_legacy(neq, mx, o, x, ie1, s1, n1)
      call ilu_new(neq, mx, o, x, ie2, s2, pre, n2)
      call check(ie1 /= 0 .and. ie2 == -1, 'ilu: storage of J exceeded')
   end subroutine test_ilu

   subroutine banded_legacy(neq, ml, mu, x, ierr, sol)
      integer, intent(in) :: neq, ml, mu
      real(dp), intent(in) :: x(:, :)
      integer, intent(out) :: ierr
      real(dp), intent(out) :: sol(:, :)
      integer :: nre
      call legacy_result('banded', ierr, nre, sol)
   end subroutine banded_legacy

   subroutine ilu_legacy(neq, mx, o, x, ierr, sol, nre)
      integer, intent(in) :: neq, mx
      type(ilu_options), intent(in) :: o
      real(dp), intent(in) :: x(:, :)
      integer, intent(out) :: ierr, nre
      real(dp), intent(out) :: sol(:, :)
      call legacy_result('ilu', ierr, nre, sol)
   end subroutine ilu_legacy

   subroutine rb_legacy(grouped, mx, my, ns, nsd, nxg, nyg, x, ierr, sol)
      logical, intent(in) :: grouped
      integer, intent(in) :: mx, my, ns, nsd, nxg, nyg
      real(dp), intent(in) :: x(:, :)
      integer, intent(out) :: ierr
      real(dp), intent(out) :: sol(:, :)
      integer :: nre
      call legacy_result(merge('rbg', 'rbd', grouped), ierr, nre, sol)
   end subroutine rb_legacy

   logical function same(a, b)
   !! `a` equals `b` bit by bit, with `DASKR_STRICT=1`; otherwise to a relative 1e-8.
      real(dp), intent(in) :: a(:, :), b(:, :)
      character(len=8) :: env
      call get_environment_variable('DASKR_STRICT', env)
      if (trim(env) == '1') then
         same = all(a == b)
      else
         same = maxval(abs(a - b)) <= 1e-8_dp*maxval(abs(b))
      end if
   end function same

   subroutine legacy_result(tag, ierr, nre, sol)
   !! The next result of the legacy procedures in `expected_file`; its tag and size must
   !! match.
      character(len=*), intent(in) :: tag
      integer, intent(out) :: ierr, nre
      real(dp), intent(out) :: sol(:, :)
      character(len=8) :: tag_read
      integer :: n1, n2, ios
      integer(int64) :: r(size(sol))
      integer, save :: unit = 0
      logical, save :: opened = .false.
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
            ' is not "'//tag//'": the cases changed'
         error stop 1
      end if
      read (unit, '(*(z16,1x))') r
      sol = reshape(transfer(r, 0.0_dp, size(sol)), shape(sol))
   end subroutine legacy_result


   subroutine rbd_new(mx, my, ns, nsd, x, ierr, sol, pre)
      integer, intent(in) :: mx, my, ns, nsd
      real(dp), intent(in) :: x(:, :)
      integer, intent(out) :: ierr
      real(dp), intent(out) :: sol(:, :)
      type(rbd_preconditioner), intent(inout) :: pre
      integer :: neq, k, ie
      real(dp), allocatable :: u(:), r0(:), rewt(:), ydot(:), b(:)
      neq = ns*mx*my
      allocate (u(neq), r0(neq), rewt(neq), ydot(neq), b(neq))
      call pre%init(mx, my, ns, nsd, ie)
      call check(ie == 0, 'rbd init')
      call make_state(neq, u, ydot, rewt)
      call reaction_vector(mx, my, ns, 0.3_dp, u, r0)
      call pre%setup(rates, 0.3_dp, u, r0, rewt, 5.0_dp, ierr)
      do k = 1, size(x, 2)
         b = x(:, k)
         call pre%solve(b, ie)
         sol(:, k) = b
      end do
   end subroutine rbd_new

   subroutine rbg_new(mx, my, ns, nsd, nxg, nyg, x, ierr, sol, pre)
      integer, intent(in) :: mx, my, ns, nsd, nxg, nyg
      real(dp), intent(in) :: x(:, :)
      integer, intent(out) :: ierr
      real(dp), intent(out) :: sol(:, :)
      type(rbg_preconditioner), intent(inout) :: pre
      integer :: neq, k, ie
      real(dp), allocatable :: u(:), r0(:), rewt(:), ydot(:), b(:)
      neq = ns*mx*my
      allocate (u(neq), r0(neq), rewt(neq), ydot(neq), b(neq))
      call pre%init(mx, my, ns, nsd, nxg, nyg, ie)
      call check(ie == 0, 'rbg init')
      call make_state(neq, u, ydot, rewt)
      call reaction_vector(mx, my, ns, 0.3_dp, u, r0)
      call pre%setup(rates, 0.3_dp, u, r0, rewt, 5.0_dp, ierr)
      do k = 1, size(x, 2)
         b = x(:, k)
         call pre%solve(b, ie)
         sol(:, k) = b
      end do
   end subroutine rbg_new

   subroutine test_rbd()
      integer, parameter :: mx = 4, my = 4, ns = 3, nsd = 2, neq = ns*mx*my
      real(dp) :: x(neq, neq + 3), s1(neq, neq + 3), s2(neq, neq + 3)
      type(rbd_preconditioner) :: pre
      integer :: ie1, ie2, ierr
      call fill_rhs(neq, x)
      call rb_legacy(.false., mx, my, ns, nsd, 1, 1, x, ie1, s1)
      call rbd_new(mx, my, ns, nsd, x, ie2, s2, pre)
      call check(ie1 == 0 .and. ie2 == 0, 'rbd: ierr')
      call check(same(s1, s2), 'rbd: solutions differ from the legacy ones')
      call check(any(s2 /= x), 'rbd: the solution is trivial')
      call pre%init(0, my, ns, nsd, ierr)
      call check(ierr == 1, 'rbd: init mx')
      call pre%init(mx, my, ns, ns + 1, ierr)
      call check(ierr == 4, 'rbd: init nsd')
      call pre%solve(x(:, 1), ierr)
      call check(ierr == -99, 'rbd: solve after a failed init')
   end subroutine test_rbd

   subroutine test_rbg()
      integer, parameter :: mx = 4, my = 4, ns = 3, nsd = 2, neq = ns*mx*my
      real(dp) :: x(neq, neq + 3), s1(neq, neq + 3), s2(neq, neq + 3)
      type(rbg_preconditioner) :: pre
      real(dp) :: x5(60, 63), s5(60, 63), t5(60, 63)
      integer :: ie1, ie2, ierr
      call fill_rhs(neq, x)
      call rb_legacy(.true., mx, my, ns, nsd, 2, 2, x, ie1, s1)
      call rbg_new(mx, my, ns, nsd, 2, 2, x, ie2, s2, pre)
      call check(ie1 == 0 .and. ie2 == 0, 'rbg: ierr')
      call check(same(s1, s2), 'rbg: solutions differ from the legacy ones')
      call check(any(s2 /= x), 'rbg: the solution is trivial')
      ! groups of unequal size
      call fill_rhs(60, x5)
      call rb_legacy(.true., 5, 4, ns, nsd, 2, 3, x5, ie1, s5)
      call rbg_new(5, 4, ns, nsd, 2, 3, x5, ie2, t5, pre)
      call check(same(s5, t5) .and. ie1 == 0 .and. ie2 == 0, 'rbg: 5x4 mesh, 2x3 groups')
      call pre%init(mx, my, ns, nsd, 5, 1, ierr)
      call check(ierr == 5, 'rbg: init nxg')
      call pre%init(mx, my, ns, nsd, 1, 0, ierr)
      call check(ierr == 6, 'rbg: init nyg')
   end subroutine test_rbg

   subroutine alternate_rb()
   !! Two objects of the same type and different sizes, used alternately, give the results
   !! of each alone.
      type(rbd_preconditioner) :: d1, d2, d3, d4
      type(rbg_preconditioner) :: g1, g2, g3, g4
      integer, parameter :: nc = 48, nd = 18
      real(dp) :: xc(nc, nc + 3), xd(nd, nd + 3)
      real(dp) :: sc(nc, nc + 3), sd(nd, nd + 3), tc(nc, nc + 3), td(nd, nd + 3)
      real(dp) :: uc(nc), ud(nd), yc(nc), yd(nd), wc(nc), wd(nd), r0c(nc), r0d(nd)
      real(dp) :: bc(nc), bd(nd)
      integer :: ierr, kk
      call fill_rhs(nc, xc)
      call fill_rhs(nd, xd)
      ! each alone
      call rbd_new(4, 4, 3, 2, xc, ierr, sc, d1)
      call rbd_new(2, 3, 3, 2, xd, ierr, sd, d2)
      ! alternating, with fresh objects
      call make_state(nc, uc, yc, wc)
      call make_state(nd, ud, yd, wd)
      call reaction_vector(4, 4, 3, 0.3_dp, uc, r0c)
      call reaction_vector(2, 3, 3, 0.3_dp, ud, r0d)
      call d3%init(4, 4, 3, 2, ierr)
      call d4%init(2, 3, 3, 2, ierr)
      call d3%setup(rates, 0.3_dp, uc, r0c, wc, 5.0_dp, ierr)
      call d4%setup(rates, 0.3_dp, ud, r0d, wd, 5.0_dp, ierr)
      do kk = 1, nc + 3
         bc = xc(:, kk)
         call d3%solve(bc, ierr)
         tc(:, kk) = bc
         if (kk <= nd + 3) then
            bd = xd(:, kk)
            call d4%solve(bd, ierr)
            td(:, kk) = bd
         end if
      end do
      call check(all(tc == sc), 'alternate rbd: object c')
      call check(all(td(:, 1:nd + 3) == sd), 'alternate rbd: object d')

      call rbg_new(4, 4, 3, 2, 2, 2, xc, ierr, sc, g1)
      call rbg_new(2, 3, 3, 2, 1, 3, xd, ierr, sd, g2)
      call g3%init(4, 4, 3, 2, 2, 2, ierr)
      call g4%init(2, 3, 3, 2, 1, 3, ierr)
      call g3%setup(rates, 0.3_dp, uc, r0c, wc, 5.0_dp, ierr)
      call g4%setup(rates, 0.3_dp, ud, r0d, wd, 5.0_dp, ierr)
      do kk = 1, nc + 3
         bc = xc(:, kk)
         call g3%solve(bc, ierr)
         tc(:, kk) = bc
         if (kk <= nd + 3) then
            bd = xd(:, kk)
            call g4%solve(bd, ierr)
            td(:, kk) = bd
         end if
      end do
      call check(all(tc == sc), 'alternate rbg: object c')
      call check(all(td(:, 1:nd + 3) == sd), 'alternate rbg: object d')
   end subroutine alternate_rb

   subroutine alternate_banded()
      type(banded_preconditioner) :: b1, b2, b3, b4
      integer, parameter :: nc = 12, nd = 7
      real(dp) :: xc(nc, nc + 3), xd(nd, nd + 3)
      real(dp) :: sc(nc, nc + 3), sd(nd, nd + 3)
      real(dp) :: yc(nc), ydc(nc), wc(nc), sc_(nc), yd(nd), ydd(nd), wd(nd), sd_(nd)
      real(dp) :: bc(nc), bd(nd), tc(nc, nc + 3), td(nd, nd + 3)
      type(problem_t), target :: pc, pd
      integer :: ierr, kk
      call fill_rhs(nc, xc)
      call fill_rhs(nd, xd)
      call banded_new(nc, 1, 1, xc, ierr, sc, b1)
      call banded_new(nd, 2, 1, xd, ierr, sd, b2)
      pc = problem_t(nc, nc, 0.7_dp, 0, 0)
      pd = problem_t(nd, nd, 0.7_dp, 0, 0)
      call make_state(nc, yc, ydc, wc)
      call make_state(nd, yd, ydd, wd)
      call residual_core(nc, nc, 0.7_dp, 0.3_dp, yc, ydc, sc_)
      call residual_core(nd, nd, 0.7_dp, 0.3_dp, yd, ydd, sd_)
      call b3%init(nc, 1, 1, ierr)
      call b4%init(nd, 2, 1, ierr)
      call b3%setup(res_new, c_loc(pc), nc, 0.3_dp, yc, ydc, sc_, wc, 0.01_dp, 5.0_dp, &
                    ierr)
      call b4%setup(res_new, c_loc(pd), nd, 0.3_dp, yd, ydd, sd_, wd, 0.01_dp, 5.0_dp, &
                    ierr)
      do kk = 1, nc + 3
         bc = xc(:, kk)
         call b3%solve(bc, ierr)
         tc(:, kk) = bc
         bd = xd(:, min(kk, nd + 3))
         call b4%solve(bd, ierr)
         if (kk <= nd + 3) td(:, kk) = bd
      end do
      call check(all(tc == sc), 'alternate banded: object c')
      call check(all(td == sd), 'alternate banded: object d')
   end subroutine alternate_banded

   subroutine solve_without_setup()
   !! `solve` without a successful `setup` since `init` returns `-99`, and leaves `b`.
      integer, parameter :: neq = 12
      type(banded_preconditioner) :: pb
      type(ilu_preconditioner) :: pi
      type(rbd_preconditioner) :: pr
      type(rbg_preconditioner) :: pg
      real(dp) :: b(neq), b18(18), b32(32), x(neq, neq + 3), sol(neq, neq + 3), w(neq)
      integer :: ierr
      b = 1
      call pb%init(neq, 1, 1, ierr)
      call pb%solve(b, ierr)
      call check(ierr == -99 .and. all(b == 1), 'banded: solve before setup')
      call fill_rhs(neq, x)
      call banded_new(neq, 1, 1, x, ierr, sol, pb, fail=1)
      call pb%solve(b, ierr)
      call check(ierr == -99 .and. all(b == 1), 'banded: solve after a failed setup')
      call pi%init(neq, ilu_options(ml=1, mu=1, lenpfac=5, lenplufac=5, lfil=3), ierr)
      w = 1
      call pi%solve(b, w, ierr)
      call check(ierr == -99 .and. all(b == 1), 'ilu: solve before setup')
      b18 = 1
      call pr%init(3, 3, 2, 1, ierr)
      call pr%solve(b18, ierr)
      call check(ierr == -99 .and. all(b18 == 1), 'rbd: solve before setup')
      b32 = 1
      call pg%init(4, 4, 2, 1, 2, 2, ierr)
      call pg%solve(b32, ierr)
      call check(ierr == -99 .and. all(b32 == 1), 'rbg: solve before setup')
   end subroutine solve_without_setup

   subroutine alternate_ilu()
      type(ilu_preconditioner) :: i1, i2, i3, i4
      integer, parameter :: mc = 5, nc = mc*mc, md = 4, nd = md*3
      real(dp) :: xc(nc, nc + 3), xd(nd, nd + 3)
      real(dp) :: sc(nc, nc + 3), sd(nd, nd + 3), tc(nc, nc + 3), td(nd, nd + 3)
      real(dp) :: yc(nc), ydc(nc), wc(nc), svc(nc), yd(nd), ydd(nd), wd(nd), svd(nd)
      real(dp) :: bc(nc), bd(nd)
      type(problem_t), target :: pc, pd
      type(ilu_options) :: oc, od
      integer :: ierr, kk, n
      call fill_rhs(nc, xc)
      call fill_rhs(nd, xd)
      oc = ilu_options(ml=mc, mu=mc, lenpfac=5, lenplufac=10, lfil=4, tolilut=1e-3_dp, &
                       reorder=.true.)
      od = ilu_options(ml=md, mu=md, lenpfac=5, lenplufac=10, lfil=3, tolilut=1e-3_dp, &
                       method=ILU_METHOD_ILUTP, permtol=0.1_dp, row_norm=.true.)
      call ilu_new(nc, mc, oc, xc, ierr, sc, i1, n)
      call ilu_new(nd, md, od, xd, ierr, sd, i2, n)
      pc = problem_t(nc, mc, 0.7_dp, 0, 0)
      pd = problem_t(nd, md, 0.7_dp, 0, 0)
      call make_state(nc, yc, ydc, wc)
      call make_state(nd, yd, ydd, wd)
      call residual_core(nc, mc, 0.7_dp, 0.3_dp, yc, ydc, svc)
      call residual_core(nd, md, 0.7_dp, 0.3_dp, yd, ydd, svd)
      call i3%init(nc, oc, ierr)
      call i4%init(nd, od, ierr)
      call i3%setup(res_new, c_loc(pc), nc, 0.3_dp, yc, ydc, svc, wc, 0.01_dp, 5.0_dp, &
                    ierr)
      call i4%setup(res_new, c_loc(pd), nd, 0.3_dp, yd, ydd, svd, wd, 0.01_dp, 5.0_dp, &
                    ierr)
      do kk = 1, nc + 3
         bc = xc(:, kk)
         call i3%solve(bc, wc, ierr)
         tc(:, kk) = bc
         if (kk <= nd + 3) then
            bd = xd(:, kk)
            call i4%solve(bd, wd, ierr)
            td(:, kk) = bd
         end if
      end do
      call check(all(tc == sc), 'alternate ilu: object c')
      call check(all(td(:, 1:nd + 3) == sd), 'alternate ilu: object d')
   end subroutine alternate_ilu

end program test_preconditioners
