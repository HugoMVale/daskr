program test_preconditioners
!! The types banded_preconditioner, ilu_preconditioner, rbd_preconditioner and
!! rbg_preconditioner against the procedures of the original DASKR (same inputs; see
!! [[preconditioner_expected]]), the error flags, and two objects of the same type used
!! alternately. The test runs from the root of the repository. The solutions are compared
!! bit by bit with `DASKR_STRICT=1` (debug, like the original code), otherwise to a relative
!! 1e-8.

   use iso_c_binding, only: c_loc, c_null_ptr, c_ptr
   use iso_fortran_env, only: real64
   use preconditioner_calls, only: factorize, init, nre_counted => nre, setup, solve
   use preconditioner_expected, only: banded_expected, ilu_expected, rb_expected
   use preconditioner_problems
   use test_utils, only: check, finish
   use daskr, only: banded_preconditioner, base_linear_solver, daskr_config, &
                    daskr_solver, daskr_status, ilu_options, ilu_preconditioner, &
                    krylov_solver, rbd_preconditioner, rbg_preconditioner, &
                    ILU_METHOD_ILUT, ILU_METHOD_ILUTP
   implicit none
   integer, parameter :: dp = real64

   call test_banded()
   call test_ilu()
   call test_rbd()
   call test_rbg()
   call alternate_rb()
   call alternate_banded()
   call alternate_ilu()
   call solve_without_setup()
   call test_ilu_boundaries()
   call test_ilu_default_lfil()
   call test_ilu_flags()
   call test_ilu_storage()
   call test_ilu_column_scaling()
   call test_banded_sizes()
   call test_rb_sizes()
   call test_rb_setup()
   call test_rb_failures()
   call test_zero_component()

   call finish('test_preconditioners')
   print '(a)', 'test_preconditioners: all passed'

contains

   impure subroutine banded_new(neq, ml, mu, x, ierr, sol, pre, fail)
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
      call init(pre, neq, ml, mu, ierr_init)
      call check(ierr_init == 0, 'banded init')
      call make_state(neq, y, ydot, rewt)
      call residual_core(neq, neq, 0.7_dp, 0.3_dp, y, ydot, savr)
      call setup(pre, res_new, c_loc(prob), neq, 0.3_dp, y, ydot, savr, rewt, 0.01_dp, &
                     5.0_dp, ierr)
      sol = 0
      if (ierr /= 0) return
      do k = 1, size(x, 2)
         b = x(:, k)
         call solve(pre, b, ierr_init)
         sol(:, k) = b
      end do
   end subroutine banded_new

   pure subroutine fill_rhs(neq, x)
      integer, intent(in) :: neq
      real(dp), intent(out) :: x(neq, neq + 3)
      integer :: k
      do k = 1, neq + 3
         call rhs_vector(neq, k, x(:, k))
      end do
   end subroutine fill_rhs

   impure subroutine test_banded()
      integer, parameter :: neq = 12
      real(dp) :: x(neq, neq + 3), s1(neq, neq + 3), s2(neq, neq + 3)
      type(banded_preconditioner) :: pre
      integer :: ie1, ie2, ierr
      type(problem_t), target :: prob

      call fill_rhs(neq, x)
      call banded_expected(neq, 1, 1, x, ie1, s1)
      call banded_new(neq, 1, 1, x, ie2, s2, pre)
      call check(ie1 == 0 .and. ie2 == 0, 'banded: ierr')
      call check(same(s1, s2), 'banded: solutions differ from the expected ones')
      call check(any(s2 /= x), 'banded: the solution is trivial')
      ! wider band than needed, and band covering the matrix
      call banded_expected(neq, 3, 2, x, ie1, s1)
      call banded_new(neq, 3, 2, x, ie2, s2, pre)
      call check(same(s1, s2) .and. ie1 == ie2, 'banded: ml=3, mu=2')
      ! errors of init
      call init(pre, neq, neq, 0, ierr)
      call check(ierr == 2, 'banded: init ml')
      call init(pre, neq, 0, -1, ierr)
      call check(ierr == 3, 'banded: init mu')
      call init(pre, 0, 0, 0, ierr)
      call check(ierr == 1, 'banded: init neq')
      ! setup without init
      call setup(pre, res_new, c_loc(prob), neq, 0.0_dp, x(:, 1), x(:, 1), x(:, 1), &
                     x(:, 1), 1.0_dp, 1.0_dp, ierr)
      call check(ierr == -99, 'banded: setup after a failed init')
      ! errors of res: recoverable and stop
      call banded_new(neq, 1, 1, x, ie2, s2, pre, fail=1)
      call check(ie2 == 1, 'banded: res ierr > 0')
      call banded_new(neq, 1, 1, x, ie2, s2, pre, fail=-2)
      call check(ie2 == -1, 'banded: res ierr < 0')
   end subroutine test_banded

   impure subroutine ilu_new(neq, mx, o, x, ierr, sol, pre, nre)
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
      call init(pre, neq, o, ie)
      call check(ie == 0, 'ilu init')
      call make_state(neq, y, ydot, rewt)
      call residual_core(neq, mx, 0.7_dp, 0.3_dp, y, ydot, savr)
      call setup(pre, res_new, c_loc(prob), neq, 0.3_dp, y, ydot, savr, rewt, 0.01_dp, &
                     5.0_dp, ierr)
      nre = nre_counted
      sol = 0
      if (ierr /= 0) return
      do k = 1, size(x, 2)
         b = x(:, k)
         call solve(pre, b, ie, rewt)
         sol(:, k) = b
      end do
   end subroutine ilu_new

   impure subroutine test_ilu()
      integer, parameter :: mx = 5, neq = mx*mx
      real(dp) :: x(neq, neq + 3), s1(neq, neq + 3), s2(neq, neq + 3)
      type(ilu_preconditioner) :: pre
      type(ilu_options) :: o
      integer :: ie1, ie2, n1, n2, ierr

      call fill_rhs(neq, x)
      o = ilu_options(ml=mx, mu=mx, lenpfac=5, lenplufac=10, method=ILU_METHOD_ILUT, &
                      lfil=4, row_norm=.false., tolilut=1e-3_dp)
      call ilu_expected(neq, mx, o, x, ie1, s1, n1)
      call ilu_new(neq, mx, o, x, ie2, s2, pre, n2)
      call check(ie1 == 0 .and. ie2 == 0, 'ilu: ierr')
      call check(same(s1, s2), 'ilu: solutions differ from the expected ones')
      call check(any(s2 /= x), 'ilu: the solution is trivial')
      call check(n1 == n2 .and. n1 > 0, 'ilu: number of calls of res')

      o = ilu_options(ml=mx, mu=mx, lenpfac=5, lenplufac=10, method=ILU_METHOD_ILUTP, &
                      lfil=6, reorder=.true., row_norm=.true., norm_type=2, &
                      scale_columns=.true., tolilut=1e-4_dp, permtol=0.1_dp)
      call ilu_expected(neq, mx, o, x, ie1, s1, n1)
      call ilu_new(neq, mx, o, x, ie2, s2, pre, n2)
      call check(ie1 == 0 .and. ie2 == 0, 'ilu (ilutp, reorder, scalings): ierr')
      call check(same(s1, s2), 'ilu (ilutp, reorder, scalings): solutions differ')
      call check(n1 == n2, 'ilu (ilutp, reorder, scalings): calls of res')

      o = ilu_options(ml=mx, mu=mx, lenpfac=5, lenplufac=10, method=ILU_METHOD_ILUT, &
                      lfil=3, reorder=.true., row_norm=.true., norm_type=1, &
                      tolilut=1e-2_dp)
      call ilu_expected(neq, mx, o, x, ie1, s1, n1)
      call ilu_new(neq, mx, o, x, ie2, s2, pre, n2)
      call check(same(s1, s2), 'ilu (ilut, reorder, row norm): solutions differ')

      ! errors
      o%lenpfac = 1
      call init(pre, neq, o, ierr)
      call check(ierr == 3, 'ilu: init lenpfac')
      o%lenpfac = 5
      o%tolilut = -1
      call init(pre, neq, o, ierr)
      call check(ierr == 21, 'ilu: init tolilut')
      o%tolilut = 0
      call init(pre, 0, o, ierr)
      call check(ierr == 40, 'ilu: init neq')
      ! too few nonzeros allowed: lenpfac = 2 is below the 5 of the 2D Laplacian
      o = ilu_options(ml=mx, mu=mx, lenpfac=2, lenplufac=10, lfil=4, &
                      row_norm=.false., tolilut=1e-3_dp)
      call ilu_expected(neq, mx, o, x, ie1, s1, n1)
      call ilu_new(neq, mx, o, x, ie2, s2, pre, n2)
      call check(ie1 /= 0 .and. ie2 == -1, 'ilu: storage of J exceeded')
   end subroutine test_ilu

   impure logical function same(a, b)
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

   impure subroutine rbd_new(mx, my, ns, nsd, x, ierr, sol, pre)
      integer, intent(in) :: mx, my, ns, nsd
      real(dp), intent(in) :: x(:, :)
      integer, intent(out) :: ierr
      real(dp), intent(out) :: sol(:, :)
      type(rbd_preconditioner), intent(inout) :: pre
      integer :: neq, k, ie
      real(dp), allocatable :: u(:), r0(:), rewt(:), ydot(:), b(:)
      neq = ns*mx*my
      allocate (u(neq), r0(neq), rewt(neq), ydot(neq), b(neq))
      call init(pre, mx, my, ns, nsd, rates, ie)
      call check(ie == 0, 'rbd init')
      call make_state(neq, u, ydot, rewt)
      call reaction_vector(mx, my, ns, 0.3_dp, u, r0)
      call factorize(pre, 0.3_dp, u, r0, rewt, 5.0_dp, ierr)
      do k = 1, size(x, 2)
         b = x(:, k)
         call solve(pre, b, ie)
         sol(:, k) = b
      end do
   end subroutine rbd_new

   impure subroutine rbg_new(mx, my, ns, nsd, nxg, nyg, x, ierr, sol, pre)
      integer, intent(in) :: mx, my, ns, nsd, nxg, nyg
      real(dp), intent(in) :: x(:, :)
      integer, intent(out) :: ierr
      real(dp), intent(out) :: sol(:, :)
      type(rbg_preconditioner), intent(inout) :: pre
      integer :: neq, k, ie
      real(dp), allocatable :: u(:), r0(:), rewt(:), ydot(:), b(:)
      neq = ns*mx*my
      allocate (u(neq), r0(neq), rewt(neq), ydot(neq), b(neq))
      call init(pre, mx, my, ns, nsd, nxg, nyg, rates, ie)
      call check(ie == 0, 'rbg init')
      call make_state(neq, u, ydot, rewt)
      call reaction_vector(mx, my, ns, 0.3_dp, u, r0)
      call factorize(pre, 0.3_dp, u, r0, rewt, 5.0_dp, ierr)
      do k = 1, size(x, 2)
         b = x(:, k)
         call solve(pre, b, ie)
         sol(:, k) = b
      end do
   end subroutine rbg_new

   impure subroutine test_rbd()
      integer, parameter :: mx = 4, my = 4, ns = 3, nsd = 2, neq = ns*mx*my
      real(dp) :: x(neq, neq + 3), s1(neq, neq + 3), s2(neq, neq + 3)
      type(rbd_preconditioner) :: pre
      integer :: ie1, ie2, ierr
      call fill_rhs(neq, x)
      call rb_expected(.false., mx, my, ns, nsd, 1, 1, x, ie1, s1)
      call rbd_new(mx, my, ns, nsd, x, ie2, s2, pre)
      call check(ie1 == 0 .and. ie2 == 0, 'rbd: ierr')
      call check(same(s1, s2), 'rbd: solutions differ from the expected ones')
      call check(any(s2 /= x), 'rbd: the solution is trivial')
      call init(pre, 0, my, ns, nsd, rates, ierr)
      call check(ierr == 1, 'rbd: init mx')
      call init(pre, mx, my, ns, ns + 1, rates, ierr)
      call check(ierr == 4, 'rbd: init nsd')
      call solve(pre, x(:, 1), ierr)
      call check(ierr == -99, 'rbd: solve after a failed init')
      call init(pre, mx, 0, ns, nsd, rates, ierr)
      call check(ierr == 2, 'rbd: init my')
      call init(pre, mx, my, 0, 0, rates, ierr)
      call check(ierr == 3, 'rbd: init ns')
      call init(pre, mx, my, ns, nsd, rates, ierr)
      call check(ierr == 0 .and. pre%check(neq + 1) == 5, 'rbd: neq')
      call check_one_group_per_point()
   end subroutine test_rbd

   impure subroutine check_one_group_per_point()
   !! rbd gives the results of rbg with one group per point, on meshes of 1 to 5 points in
   !! each direction.
      type(rbd_preconditioner) :: d
      type(rbg_preconditioner) :: g
      real(dp), allocatable :: x(:, :), sd(:, :), sg(:, :)
      integer :: mx, my, neq, ie1, ie2
      logical :: equal
      equal = .true.
      do my = 1, 5
         do mx = 1, 5
            neq = 3*mx*my
            allocate (x(neq, neq + 3), sd(neq, neq + 3), sg(neq, neq + 3))
            call fill_rhs(neq, x)
            call rbd_new(mx, my, 3, 2, x, ie1, sd, d)
            call rbg_new(mx, my, 3, 2, mx, my, x, ie2, sg, g)
            equal = equal .and. same(sd, sg) .and. ie1 == 0 .and. ie2 == 0
            deallocate (x, sd, sg)
         end do
      end do
      call check(equal, 'rbd: rbg with one group per point')
   end subroutine check_one_group_per_point

   impure subroutine test_rbg()
      integer, parameter :: mx = 4, my = 4, ns = 3, nsd = 2, neq = ns*mx*my
      real(dp) :: x(neq, neq + 3), s1(neq, neq + 3), s2(neq, neq + 3)
      type(rbg_preconditioner) :: pre
      real(dp) :: x5(60, 63), s5(60, 63), t5(60, 63)
      integer :: ie1, ie2, ierr
      call fill_rhs(neq, x)
      call rb_expected(.true., mx, my, ns, nsd, 2, 2, x, ie1, s1)
      call rbg_new(mx, my, ns, nsd, 2, 2, x, ie2, s2, pre)
      call check(ie1 == 0 .and. ie2 == 0, 'rbg: ierr')
      call check(same(s1, s2), 'rbg: solutions differ from the expected ones')
      call check(any(s2 /= x), 'rbg: the solution is trivial')
      ! groups of unequal size
      call fill_rhs(60, x5)
      call rb_expected(.true., 5, 4, ns, nsd, 2, 3, x5, ie1, s5)
      call rbg_new(5, 4, ns, nsd, 2, 3, x5, ie2, t5, pre)
      call check(same(s5, t5) .and. ie1 == 0 .and. ie2 == 0, 'rbg: 5x4 mesh, 2x3 groups')
      call init(pre, mx, my, ns, nsd, 5, 1, rates, ierr)
      call check(ierr == 5, 'rbg: init nxg')
      call init(pre, mx, my, ns, nsd, 1, 0, rates, ierr)
      call check(ierr == 6, 'rbg: init nyg')
   end subroutine test_rbg

   impure subroutine alternate_rb()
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
      call init(d3, 4, 4, 3, 2, rates, ierr)
      call init(d4, 2, 3, 3, 2, rates, ierr)
      call factorize(d3, 0.3_dp, uc, r0c, wc, 5.0_dp, ierr)
      call factorize(d4, 0.3_dp, ud, r0d, wd, 5.0_dp, ierr)
      do kk = 1, nc + 3
         bc = xc(:, kk)
         call solve(d3, bc, ierr)
         tc(:, kk) = bc
         if (kk <= nd + 3) then
            bd = xd(:, kk)
            call solve(d4, bd, ierr)
            td(:, kk) = bd
         end if
      end do
      call check(all(tc == sc), 'alternate rbd: object c')
      call check(all(td(:, 1:nd + 3) == sd), 'alternate rbd: object d')

      call rbg_new(4, 4, 3, 2, 2, 2, xc, ierr, sc, g1)
      call rbg_new(2, 3, 3, 2, 1, 3, xd, ierr, sd, g2)
      call init(g3, 4, 4, 3, 2, 2, 2, rates, ierr)
      call init(g4, 2, 3, 3, 2, 1, 3, rates, ierr)
      call factorize(g3, 0.3_dp, uc, r0c, wc, 5.0_dp, ierr)
      call factorize(g4, 0.3_dp, ud, r0d, wd, 5.0_dp, ierr)
      do kk = 1, nc + 3
         bc = xc(:, kk)
         call solve(g3, bc, ierr)
         tc(:, kk) = bc
         if (kk <= nd + 3) then
            bd = xd(:, kk)
            call solve(g4, bd, ierr)
            td(:, kk) = bd
         end if
      end do
      call check(all(tc == sc), 'alternate rbg: object c')
      call check(all(td(:, 1:nd + 3) == sd), 'alternate rbg: object d')
   end subroutine alternate_rb

   impure subroutine alternate_banded()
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
      call init(b3, nc, 1, 1, ierr)
      call init(b4, nd, 2, 1, ierr)
      call setup(b3, res_new, c_loc(pc), nc, 0.3_dp, yc, ydc, sc_, wc, 0.01_dp, 5.0_dp, &
                    ierr)
      call setup(b4, res_new, c_loc(pd), nd, 0.3_dp, yd, ydd, sd_, wd, 0.01_dp, 5.0_dp, &
                    ierr)
      do kk = 1, nc + 3
         bc = xc(:, kk)
         call solve(b3, bc, ierr)
         tc(:, kk) = bc
         bd = xd(:, min(kk, nd + 3))
         call solve(b4, bd, ierr)
         if (kk <= nd + 3) td(:, kk) = bd
      end do
      call check(all(tc == sc), 'alternate banded: object c')
      call check(all(td == sd), 'alternate banded: object d')
   end subroutine alternate_banded

   impure subroutine solve_without_setup()
   !! `solve` without a successful `setup` since `init` returns `-99`, and leaves `b`.
      integer, parameter :: neq = 12
      type(banded_preconditioner) :: pb
      type(ilu_preconditioner) :: pi
      type(rbd_preconditioner) :: pr
      type(rbg_preconditioner) :: pg
      real(dp) :: b(neq), b18(18), b32(32), x(neq, neq + 3), sol(neq, neq + 3), w(neq)
      integer :: ierr
      b = 1
      call init(pb, neq, 1, 1, ierr)
      call solve(pb, b, ierr)
      call check(ierr == -99 .and. all(b == 1), 'banded: solve before setup')
      call fill_rhs(neq, x)
      call banded_new(neq, 1, 1, x, ierr, sol, pb, fail=1)
      call solve(pb, b, ierr)
      call check(ierr == -99 .and. all(b == 1), 'banded: solve after a failed setup')
      call init(pi, neq, ilu_options(ml=1, mu=1, lenpfac=5, lenplufac=5, lfil=3), ierr)
      w = 1
      call solve(pi, b, ierr, w)
      call check(ierr == -99 .and. all(b == 1), 'ilu: solve before setup')
      b18 = 1
      call init(pr, 3, 3, 2, 1, rates, ierr)
      call solve(pr, b18, ierr)
      call check(ierr == -99 .and. all(b18 == 1), 'rbd: solve before setup')
      b32 = 1
      call init(pg, 4, 4, 2, 1, 2, 2, rates, ierr)
      call solve(pg, b32, ierr)
      call check(ierr == -99 .and. all(b32 == 1), 'rbg: solve before setup')
   end subroutine solve_without_setup

   impure subroutine alternate_ilu()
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
      call init(i3, nc, oc, ierr)
      call init(i4, nd, od, ierr)
      call setup(i3, res_new, c_loc(pc), nc, 0.3_dp, yc, ydc, svc, wc, 0.01_dp, 5.0_dp, &
                    ierr)
      call setup(i4, res_new, c_loc(pd), nd, 0.3_dp, yd, ydd, svd, wd, 0.01_dp, 5.0_dp, &
                    ierr)
      do kk = 1, nc + 3
         bc = xc(:, kk)
         call solve(i3, bc, ierr, wc)
         tc(:, kk) = bc
         if (kk <= nd + 3) then
            bd = xd(:, kk)
            call solve(i4, bd, ierr, wd)
            td(:, kk) = bd
         end if
      end do
      call check(all(tc == sc), 'alternate ilu: object c')
      call check(all(td(:, 1:nd + 3) == sd), 'alternate ilu: object d')
   end subroutine alternate_ilu

   ! ---------------------------------------------------------------------------------
   ! Boundaries of the checks, flags of `setup`, sizes
   ! ---------------------------------------------------------------------------------

   impure subroutine ilu_try(neq, o, expected, name)
   !! `init` with `o` returns `expected`; and the object is unusable after an error.
      integer, intent(in) :: neq, expected
      type(ilu_options), intent(in) :: o
      character(len=*), intent(in) :: name
      type(ilu_preconditioner) :: pre
      real(dp) :: b(max(neq, 1)), w(max(neq, 1))
      integer :: ierr

      ierr = -1000
      call init(pre, neq, o, ierr)
      call check(ierr == expected, 'ilu init: '//name)
      if (ierr /= expected) print '(a,2i6)', '   got, expected', ierr, expected
      if (expected /= 0) then
         b = 1
         w = 1
         call solve(pre, b, ierr, w)
         call check(ierr == -99, 'ilu init: solve after '//name)
      end if
   end subroutine ilu_try

   impure subroutine ilu_setup_flag(neq, mx, o, prob, ierr, pre, nre)
   !! `init` and `setup` of the grid problem; `ierr` of `setup`.
      integer, intent(in) :: neq, mx
      type(ilu_options), intent(in) :: o
      type(problem_t), intent(inout), target :: prob
      integer, intent(out) :: ierr
      type(ilu_preconditioner), intent(inout) :: pre
      integer, intent(out), optional :: nre
      real(dp) :: y(neq), ydot(neq), rewt(neq), savr(neq)
      integer :: ie

      prob%neq = neq
      prob%mx = mx
      call init(pre, neq, o, ie)
      call check(ie == 0, 'ilu flag: init')
      call make_state(neq, y, ydot, rewt)
      call residual_core(neq, mx, prob%kappa, 0.3_dp, y, ydot, savr)
      if (prob%zero_row /= 0) savr(prob%zero_row) = 1.0_dp
      call setup(pre, res_new, c_loc(prob), neq, 0.3_dp, y, ydot, savr, rewt, 0.01_dp, &
                     5.0_dp, ierr)
      if (present(nre)) nre = nre_counted
   end subroutine ilu_setup_flag

   impure subroutine test_ilu_default_lfil()
   !! `lfil = 0` is `(lenpfac + lenplufac)/2`. With it, the factors always fit, and with a
   !! larger `lfil` not: here for a matrix whose rows fill up, without a drop tolerance.
      type(ilu_options) :: o
      type(ilu_preconditioner) :: automatic, explicit
      integer, parameter :: n = 400
      real(dp) :: y(n), ydot(n), r0(n), rewt(n), b1(n), b2(n)
      integer :: extra, ierr, method

      call make_state(n, y, ydot, rewt)
      ierr = 0
      call res_mesh(n, 0.0_dp, y, ydot, 1.0_dp, r0, ierr, c_null_ptr)
      do method = ILU_METHOD_ILUT, ILU_METHOD_ILUTP
         do extra = 2, 15
            o = ilu_options(ml=20, mu=20, lenpfac=5, lenplufac=extra, method=method, &
                            tolilut=0.0_dp)
            call init(automatic, n, o, ierr)
            call setup(automatic, res_mesh, c_null_ptr, n, 0.0_dp, y, ydot, r0, rewt, &
                       0.1_dp, 5.0_dp, ierr)
            call check(ierr == 0, 'ilu default lfil: the factors fit')
            o%lfil = (5 + extra)/2
            call init(explicit, n, o, ierr)
            call setup(explicit, res_mesh, c_null_ptr, n, 0.0_dp, y, ydot, r0, rewt, &
                       0.1_dp, 5.0_dp, ierr)
            b1 = 1
            b2 = 1
            call solve(automatic, b1, ierr, rewt)
            call solve(explicit, b2, ierr, rewt)
            call check(all(abs(b1 - b2) <= 0), 'ilu default lfil: the documented value')
            o%lfil = o%lfil + 1
            call init(explicit, n, o, ierr)
            call setup(explicit, res_mesh, c_null_ptr, n, 0.0_dp, y, ydot, r0, rewt, &
                       0.1_dp, 5.0_dp, ierr)
            call check(ierr == -2 .or. ierr == -3, 'ilu default lfil: the largest')
         end do
      end do
   end subroutine test_ilu_default_lfil

   impure subroutine res_mesh(neq, t, y, ydot, cj, delta, ierr, data)
   !! `ydot + A y`; each component is coupled with those at the distances 1 and 20.
      integer, intent(in) :: neq
      real(dp), intent(in) :: t, y(neq), ydot(neq), cj
      real(dp), intent(out) :: delta(neq)
      integer, intent(inout) :: ierr
      type(c_ptr), value :: data
      integer, parameter :: distance(4) = [-20, -1, 1, 20]
      integer :: i, j, k
      do i = 1, neq
         delta(i) = ydot(i) + 4*y(i)
         do k = 1, size(distance)
            j = i + distance(k)
            if (j < 1 .or. j > neq) cycle
            delta(i) = delta(i) - (1 + 0.1_dp*sin(1.0_dp*i*k))*y(j)
         end do
      end do
   end subroutine res_mesh

   impure subroutine test_ilu_boundaries()
   !! Codes 1, 2, 3, 4, 5, 6, 9, 21, 22, 40 of `init`, at both sides of each limit.
      type(ilu_options) :: g, o

      g = ilu_options(ml=1, mu=1, lenpfac=2, lenplufac=2, method=ILU_METHOD_ILUT, &
                      lfil=0, tolilut=0.0_dp)
      call ilu_try(5, g, 0, 'good')
      o = g
      o%ml = 0
      call ilu_try(5, o, 1, 'ml = 0')
      o%ml = -3
      call ilu_try(5, o, 1, 'ml < 0')
      o%ml = 1
      call ilu_try(5, o, 0, 'ml = 1')
      o = g
      o%mu = 0
      call ilu_try(5, o, 2, 'mu = 0')
      o%mu = -3
      call ilu_try(5, o, 2, 'mu < 0')
      o%mu = 1
      call ilu_try(5, o, 0, 'mu = 1')
      o = g
      o%lenpfac = 1
      call ilu_try(5, o, 3, 'lenpfac = 1')
      o%lenpfac = 2
      call ilu_try(5, o, 0, 'lenpfac = 2')
      o = g
      o%lenplufac = 1
      call ilu_try(5, o, 4, 'lenplufac = 1')
      o%lenplufac = 0
      call ilu_try(5, o, 4, 'lenplufac = 0')
      o%lenplufac = 2
      call ilu_try(5, o, 0, 'lenplufac = 2')
      o = g
      o%method = 0
      call ilu_try(5, o, 5, 'method = 0')
      o%method = 3
      call ilu_try(5, o, 5, 'method = 3')
      o%method = ILU_METHOD_ILUTP
      call ilu_try(5, o, 0, 'method = ILUTP')
      o = g
      o%lfil = -1
      call ilu_try(5, o, 6, 'lfil = -1')
      o%lfil = 0
      call ilu_try(5, o, 0, 'lfil = 0')
      o%lfil = 5
      call ilu_try(5, o, 0, 'lfil = 5')
      o = g
      o%norm_type = -1
      call ilu_try(5, o, 9, 'norm_type = -1')
      o%norm_type = 3
      call ilu_try(5, o, 9, 'norm_type = 3')
      o%norm_type = 0
      call ilu_try(5, o, 0, 'norm_type = 0')
      o%norm_type = 1
      call ilu_try(5, o, 0, 'norm_type = 1')
      o%norm_type = 2
      call ilu_try(5, o, 0, 'norm_type = 2')
      o = g
      o%tolilut = -1.0e-12_dp
      call ilu_try(5, o, 21, 'tolilut < 0')
      o%tolilut = 1.0e-12_dp
      call ilu_try(5, o, 0, 'tolilut > 0')
      ! permtol: negative is illegal only for ILUTP
      o = g
      o%permtol = -0.1_dp
      call ilu_try(5, o, 0, 'permtol < 0 with ILUT')
      o%method = ILU_METHOD_ILUTP
      call ilu_try(5, o, 22, 'permtol < 0 with ILUTP')
      o%permtol = 0.0_dp
      call ilu_try(5, o, 0, 'permtol = 0 with ILUTP')
      o%permtol = 0.1_dp
      call ilu_try(5, o, 0, 'permtol > 0 with ILUTP')
      ! order of the checks
      o = g
      o%ml = 0
      o%mu = 0
      o%lenpfac = 0
      call ilu_try(5, o, 1, 'ml before mu')
      o%ml = 1
      call ilu_try(5, o, 2, 'mu before lenpfac')
      o%mu = 1
      call ilu_try(5, o, 3, 'lenpfac before lenplufac')
      o = g
      o%tolilut = -1.0_dp
      o%method = ILU_METHOD_ILUTP
      o%permtol = -1.0_dp
      call ilu_try(5, o, 21, 'tolilut before permtol')
      ! neq
      call ilu_try(0, g, 40, 'neq = 0')
      call ilu_try(-1, g, 40, 'neq < 0')
      call ilu_try(1, g, 0, 'neq = 1')
   end subroutine test_ilu_boundaries

   impure subroutine test_ilu_flags()
   !! Flags of `setup`: sizes, `res`, `lenpfac`, zero rows, storage of the factors; and
   !! the number of calls of `res`.
      type(ilu_preconditioner) :: pre, fresh
      type(ilu_options) :: o, g
      type(problem_t), target :: prob
      integer, parameter :: fails(4) = [1, 3, -1, -2]
      real(dp) :: y(25), ydot(25), rewt(25), savr(25), b(25), w(25), b24(24), w24(24)
      real(dp) :: b26(26)
      integer :: ierr, nre, k, ie

      g = ilu_options(ml=5, mu=5, lenpfac=5, lenplufac=10, lfil=4, tolilut=1.0e-3_dp)
      prob = problem_t(25, 5, 0.7_dp, 0, 0, 0)

      ! A wrong `neq`, or an object that is not initialized
      call make_state(25, y, ydot, rewt)
      call residual_core(25, 5, 0.7_dp, 0.3_dp, y, ydot, savr)
      call setup(pre, res_new, c_loc(prob), 25, 0.3_dp, y, ydot, savr, rewt, 0.01_dp, &
                     5.0_dp, ierr)
      call check(ierr == -99, 'ilu setup: not initialized')
      call setup(fresh, res_new, c_loc(prob), 0, 0.3_dp, y(1:0), ydot(1:0), savr(1:0), &
                       rewt(1:0), 0.01_dp, 5.0_dp, ierr)
      call check(ierr == -99 .and. prob%ncalls == 0, 'ilu setup: neq = 0, no init')
      call ilu_setup_flag(25, 5, g, prob, ierr, pre)
      call check(ierr == 0, 'ilu setup: good')
      call setup(pre, res_new, c_loc(prob), 24, 0.3_dp, y(1:24), ydot(1:24), savr(1:24), &
                     rewt(1:24), 0.01_dp, 5.0_dp, ierr)
      call check(ierr == -99, 'ilu setup: neq smaller')
      ncalls_unchanged: block
         integer :: before
         before = prob%ncalls
         call setup(pre, res_new, c_loc(prob), 24, 0.3_dp, y(1:24), ydot(1:24), &
                        savr(1:24), rewt(1:24), 0.01_dp, 5.0_dp, ierr)
         call check(prob%ncalls == before, 'ilu setup: res called with a wrong neq')
      end block ncalls_unchanged
      b = 1
      w = 1
      call solve(pre, b, ierr, w)
      call check(ierr == -99 .and. all(b == 1), 'ilu setup: failed setup, then solve')
      call ilu_setup_flag(25, 5, g, prob, ierr, pre)
      call check(ierr == 0, 'ilu setup: good again')
      call setup(pre, res_new, c_loc(prob), 26, 0.3_dp, [y, 1.0_dp], [ydot, 1.0_dp], &
                     [savr, 1.0_dp], [rewt, 1.0_dp], 0.01_dp, 5.0_dp, ierr)
      call check(ierr == -99, 'ilu setup: neq larger')
      ! size of `b` of `solve`
      call ilu_setup_flag(25, 5, g, prob, ierr, pre)
      b24 = 1
      w24 = 1
      b26 = 1
      b = 1
      w = 1
      call solve(pre, b24, ierr, w24)
      call check(ierr == -99, 'ilu solve: b smaller, rwt')
      call solve(pre, b24, ierr, w)
      call check(ierr == -99 .and. all(b24 == 1), 'ilu solve: b smaller')
      call solve(pre, b26, ierr, w)
      call check(ierr == -99 .and. all(b26 == 1), 'ilu solve: b larger')
      call solve(pre, b, ierr, w)
      call check(ierr == 0 .and. any(b /= 1), 'ilu solve: right sizes')

      ! The `ierr` of `res` is returned with its sign
      do k = 1, 4
         prob = problem_t(25, 5, 0.7_dp, 0, 0, 0)
         prob%fail = fails(k)
         call ilu_setup_flag(25, 5, g, prob, ierr, pre)
         call check(ierr == sign(1, prob%fail), 'ilu setup: ierr of res')
         b = 1
         call solve(pre, b, ie, w)
         call check(ie == -99 .and. all(b == 1), 'ilu setup: solve after ierr of res')
      end do

      ! `nre`: min(ml + mu + 1, neq) calls of `res`, accumulated, reset by `init`
      prob = problem_t(25, 5, 0.7_dp, 0, 0, 0)
      call ilu_setup_flag(25, 5, g, prob, ierr, pre, nre)
      call check(ierr == 0 .and. nre == 11 .and. prob%ncalls == 11, 'ilu nre: 11')
      call setup(pre, res_new, c_loc(prob), 25, 0.3_dp, y, ydot, savr, rewt, 0.01_dp, &
                     5.0_dp, ierr)
      call check(nre_counted == 22, 'ilu nre: accumulated')
      call init(pre, 25, g, ierr)
      call check(nre_counted == 0, 'ilu nre: reset by init')
      o = g
      o%ml = 20
      o%mu = 20
      call ilu_setup_flag(25, 5, o, prob, ierr, pre, nre)
      call check(nre == 25, 'ilu nre: min(ml + mu + 1, neq) = neq')
      o%ml = 12
      o%mu = 12
      call ilu_setup_flag(25, 5, o, prob, ierr, pre, nre)
      call check(nre == 25, 'ilu nre: ml + mu + 1 = neq')
      o%ml = 12
      o%mu = 11
      call ilu_setup_flag(25, 5, o, prob, ierr, pre, nre)
      call check(nre == 24, 'ilu nre: ml + mu + 1 = neq - 1')

      ! More than `lenpfac*neq` nonzeros: 5*neq - 2*(mx + my) in a grid mx by my
      o = ilu_options(ml=4, mu=4, lenpfac=4, lenplufac=10, lfil=4, tolilut=1.0e-3_dp)
      prob = problem_t(16, 4, 0.7_dp, 0, 0, 0)
      call ilu_setup_flag(16, 4, o, prob, ierr, pre)
      call check(ierr == 0, 'ilu setup: nonzeros = lenpfac*neq (grid 4 by 4)')
      o = ilu_options(ml=3, mu=3, lenpfac=4, lenplufac=10, lfil=4, tolilut=1.0e-3_dp)
      prob = problem_t(21, 3, 0.7_dp, 0, 0, 0)
      call ilu_setup_flag(21, 3, o, prob, ierr, pre)
      call check(ierr == -1, 'ilu setup: nonzeros = lenpfac*neq + 1 (grid 3 by 7)')
      b(1:21) = 1
      call solve(pre, b(1:21), ie, rewt(1:21))
      call check(ie == -99, 'ilu setup: solve after -1')
      o%lenpfac = 3
      call ilu_setup_flag(21, 3, o, prob, ierr, pre)
      call check(ierr == -1, 'ilu setup: nonzeros > lenpfac*neq')
      o%lenpfac = 5
      call ilu_setup_flag(21, 3, o, prob, ierr, pre)
      call check(ierr == 0, 'ilu setup: lenpfac = 5, grid 3 by 7')

      ! Zero row of J: the flag of ILUT is `5` (positive); with `row_norm`, the row
      do k = 1, 2
         o = ilu_options(ml=5, mu=5, lenpfac=5, lenplufac=10, lfil=4, tolilut=1.0e-3_dp, &
                         method=k, permtol=0.1_dp, row_norm=.false.)
         prob = problem_t(25, 5, 0.7_dp, 0, 0, 7)
         call ilu_setup_flag(25, 5, o, prob, ierr, pre)
         call check(ierr == 5, 'ilu setup: zero row, no row_norm')
         b = 1
         call solve(pre, b, ie, w)
         call check(ie == -99 .and. all(b == 1), 'ilu setup: solve after a zero row')
         o%row_norm = .true.
         call ilu_setup_flag(25, 5, o, prob, ierr, pre)
         call check(ierr == 7, 'ilu setup: zero row 7, row_norm')
         prob%zero_row = 1
         call ilu_setup_flag(25, 5, o, prob, ierr, pre)
         call check(ierr == 1, 'ilu setup: zero row 1, row_norm')
         prob%zero_row = 25
         call ilu_setup_flag(25, 5, o, prob, ierr, pre)
         call check(ierr == 25, 'ilu setup: zero row 25, row_norm')
         o%reorder = .true.
         call ilu_setup_flag(25, 5, o, prob, ierr, pre)
         call check(ierr == 25, 'ilu setup: zero row 25, row_norm, reorder')
      end do

      ! Storage of the factors exceeded: negative flags `-3` and `-2`
      do k = 1, 2
         o = ilu_options(ml=5, mu=5, lenpfac=5, lenplufac=2, lfil=25, tolilut=0.0_dp, &
                         method=k, permtol=0.1_dp)
         prob = problem_t(25, 5, 0.7_dp, 0, 0, 0)
         call ilu_setup_flag(25, 5, o, prob, ierr, pre)
         call check(ierr == -3, 'ilu setup: storage of U exceeded')
         b = 1
         call solve(pre, b, ie, w)
         call check(ie == -99 .and. all(b == 1), 'ilu setup: solve after -3')
         o%lenplufac = 4
         call ilu_setup_flag(25, 5, o, prob, ierr, pre)
         call check(ierr == -2, 'ilu setup: storage of L exceeded')
         o%reorder = .true.
         o%lenplufac = 2
         call ilu_setup_flag(25, 5, o, prob, ierr, pre)
         call check(ierr == -3 .or. ierr == -2, 'ilu setup: storage exceeded, reorder')
         o%lenplufac = 10
         call ilu_setup_flag(25, 5, o, prob, ierr, pre)
         call check(ierr == 0, 'ilu setup: enough storage, reorder')
      end do
   end subroutine test_ilu_flags

   impure subroutine test_ilu_storage()
   !! Storage lengths: `reorder`, ILUTP, row norms use all of the storage that `init`
   !! allocates (an overflow corrupts the neighbors of the arrays; the debug build and
   !! the tools of memory check it, this test makes the cases that use the most).
      type(ilu_preconditioner) :: pre
      type(ilu_options) :: o
      real(dp) :: x(25, 28), s(25, 28)
      integer :: ierr, nre, i, k

      call fill_rhs(25, x)
      do k = 1, 2
         do i = 1, 4
            o = ilu_options(ml=5, mu=5, lenpfac=5, lenplufac=4, lfil=25, &
                            tolilut=0.0_dp, method=k, permtol=0.5_dp, &
                            reorder=(i >= 2), row_norm=(i == 3), norm_type=2, &
                            scale_columns=(i == 4))
            call ilu_new(25, 5, o, x, ierr, s, pre, nre)
            call check(ierr == 0 .or. ierr == -2 .or. ierr == -3, 'ilu storage: flag')
            if (ierr == 0) call check(any(s /= x), 'ilu storage: trivial solution')
         end do
      end do
   end subroutine test_ilu_storage

   impure subroutine test_ilu_column_scaling()
   !! With a complete factorization, the scaling of the columns cancels out: the solution
   !! is that without scaling. `setup` scales with `rewt/sqrt(neq)`, and `solve` with the
   !! weights that it receives. `neq` is not a square: DASKR has the root in single
   !! precision, which is exact for squares, and otherwise wrong in the 8th digit.
      integer, parameter :: mx = 5, neq = 20
      type(ilu_preconditioner) :: pre
      type(problem_t), target :: prob
      real(dp) :: y(neq), ydot(neq), rewt(neq), savr(neq), x(neq, 2)
      integer :: i, ierr

      call make_state(neq, y, ydot, rewt)
      call residual_core(neq, mx, 0.7_dp, 0.3_dp, y, ydot, savr)
      do i = 1, 2
         call init(pre, neq, ilu_options(ml=mx, mu=mx, lenpfac=5, lenplufac=20, &
                                         lfil=neq, tolilut=0.0_dp, &
                                         scale_columns=(i == 2)), ierr)
         call check(ierr == 0, 'ilu column scaling: init')
         prob = problem_t(neq, mx, 0.7_dp, 0, 0, 0)
         call setup(pre, res_new, c_loc(prob), neq, 0.3_dp, y, ydot, savr, rewt, &
                    0.01_dp, 5.0_dp, ierr)
         call check(ierr == 0, 'ilu column scaling: setup')
         call rhs_vector(neq, 1, x(:, i))
         call solve(pre, x(:, i), ierr, rewt/sqrt(real(neq, dp)))
         call check(ierr == 0, 'ilu column scaling: solve')
      end do
      call check(maxval(abs(x(:, 1))) > 0, 'ilu column scaling: trivial solution')
      call check(maxval(abs(x(:, 2) - x(:, 1))) <= 1e-12_dp*maxval(abs(x(:, 1))), &
                 'ilu column scaling: solutions differ')
   end subroutine test_ilu_column_scaling

   impure subroutine test_banded_sizes()
   !! `-99` for wrong sizes, `nre`.
      integer, parameter :: neq = 12
      type(banded_preconditioner) :: pre, fresh
      type(problem_t), target :: prob
      real(dp) :: y(neq), ydot(neq), rewt(neq), savr(neq), b(neq), b11(11), b13(13)
      integer :: ierr, nre0

      call make_state(neq, y, ydot, rewt)
      call residual_core(neq, neq, 0.7_dp, 0.3_dp, y, ydot, savr)
      prob = problem_t(neq, neq, 0.7_dp, 0, 0, 0)
      call init(pre, neq, 1, 1, ierr)
      call check(ierr == 0 .and. nre_counted == 0, 'banded sizes: init')
      call setup(pre, res_new, c_loc(prob), neq - 1, 0.3_dp, y(1:neq - 1), &
                     ydot(1:neq - 1), savr(1:neq - 1), rewt(1:neq - 1), 0.01_dp, 5.0_dp, &
                     ierr)
      call check(ierr == -99, 'banded setup: neq smaller')
      call check(prob%ncalls == 0 .and. nre_counted == 0, 'banded setup: res with wrong neq')
      call setup(pre, res_new, c_loc(prob), neq + 1, 0.3_dp, [y, 1.0_dp], [ydot, 1.0_dp], &
                     [savr, 1.0_dp], [rewt, 1.0_dp], 0.01_dp, 5.0_dp, ierr)
      call check(ierr == -99, 'banded setup: neq larger')
      call setup(fresh, res_new, c_loc(prob), 0, 0.3_dp, y(1:0), ydot(1:0), savr(1:0), &
                       rewt(1:0), 0.01_dp, 5.0_dp, ierr)
      call check(ierr == -99 .and. prob%ncalls == 0, 'banded setup: neq = 0, not init.')
      ! `nre`: `min(ml + mu + 1, neq)` per setup, accumulated, reset by `init`
      call setup(pre, res_new, c_loc(prob), neq, 0.3_dp, y, ydot, savr, rewt, 0.01_dp, &
                     5.0_dp, ierr)
      call check(ierr == 0 .and. nre_counted == 3 .and. prob%ncalls == 3, 'banded nre: 3')
      nre0 = nre_counted
      call setup(pre, res_new, c_loc(prob), neq, 0.3_dp, y, ydot, savr, rewt, 0.01_dp, &
                     5.0_dp, ierr)
      call check(nre_counted == 2*nre0, 'banded nre: accumulated')
      ! sizes of `b`
      b = 1
      b11 = 1
      b13 = 1
      call solve(pre, b11, ierr)
      call check(ierr == -99 .and. all(b11 == 1), 'banded solve: b smaller')
      call solve(pre, b13, ierr)
      call check(ierr == -99 .and. all(b13 == 1), 'banded solve: b larger')
      call solve(pre, b, ierr)
      call check(ierr == 0 .and. any(b /= 1), 'banded solve: right size')
      call init(pre, neq, 1, 1, ierr)
      call check(nre_counted == 0, 'banded nre: reset by init')
      call init(pre, neq, 3, 2, ierr)
      call setup(pre, res_new, c_loc(prob), neq, 0.3_dp, y, ydot, savr, rewt, 0.01_dp, &
                     5.0_dp, ierr)
      call check(nre_counted == 6, 'banded nre: ml = 3, mu = 2')
      call init(pre, 4, 3, 3, ierr)
      prob = problem_t(4, 4, 0.7_dp, 0, 0, 0)
      call setup(pre, res_new, c_loc(prob), 4, 0.3_dp, y(1:4), ydot(1:4), savr(1:4), &
                     rewt(1:4), 0.01_dp, 5.0_dp, ierr)
      call check(nre_counted == 4 .and. prob%ncalls == 4, 'banded nre: min(ml + mu + 1, neq)')
      call init(pre, 4, 1, 2, ierr)
      call setup(pre, res_new, c_loc(prob), 4, 0.3_dp, y(1:4), ydot(1:4), savr(1:4), &
                     rewt(1:4), 0.01_dp, 5.0_dp, ierr)
      call check(nre_counted == 4, 'banded nre: ml + mu + 1 = neq')
      call init(pre, 4, 1, 1, ierr)
      call setup(pre, res_new, c_loc(prob), 4, 0.3_dp, y(1:4), ydot(1:4), savr(1:4), &
                     rewt(1:4), 0.01_dp, 5.0_dp, ierr)
      call check(nre_counted == 3, 'banded nre: ml + mu + 1 = neq - 1')
      ! boundaries of init
      call init(pre, neq, neq - 1, neq - 1, ierr)
      call check(ierr == 0, 'banded init: ml = mu = neq - 1')
      call init(pre, neq, neq, 0, ierr)
      call check(ierr == 2, 'banded init: ml = neq')
      call init(pre, neq, -1, 0, ierr)
      call check(ierr == 2, 'banded init: ml = -1')
      call init(pre, neq, 0, neq, ierr)
      call check(ierr == 3, 'banded init: mu = neq')
      call init(pre, neq, 0, 0, ierr)
      call check(ierr == 0, 'banded init: ml = mu = 0')
      call init(pre, 1, 0, 0, ierr)
      call check(ierr == 0, 'banded init: neq = 1')
      call init(pre, neq, neq, neq, ierr)
      call check(ierr == 2, 'banded init: ml before mu')
      call init(pre, -1, 0, 0, ierr)
      call check(ierr == 1, 'banded init: neq < 0')
   end subroutine test_banded_sizes

   impure subroutine test_rb_sizes()
   !! Boundaries of `init` and sizes of `setup` and `solve` of the block types.
      type(rbd_preconditioner) :: d, d0
      type(rbg_preconditioner) :: g, g0
      integer, parameter :: mx = 3, my = 2, ns = 3, n = mx*my*ns
      real(dp) :: u(n), r0(n), ydot(n), rewt(n), b(n), w(n + 1), w2(n - 1), one_(n + 1)
      integer :: ierr

      ! rbd: init
      call init(d, mx, my, ns, 0, rates, ierr)
      call check(ierr == 0, 'rbd init: nsd = 0')
      call init(d, mx, my, ns, ns, rates, ierr)
      call check(ierr == 0, 'rbd init: nsd = ns')
      call init(d, mx, my, ns, ns + 1, rates, ierr)
      call check(ierr == 4, 'rbd init: nsd = ns + 1')
      call init(d, mx, my, ns, -1, rates, ierr)
      call check(ierr == 4, 'rbd init: nsd = -1')
      call init(d, mx, my, 0, 0, rates, ierr)
      call check(ierr == 3, 'rbd init: ns = 0')
      call init(d, mx, 0, ns, 1, rates, ierr)
      call check(ierr == 2, 'rbd init: my = 0')
      call init(d, 0, my, ns, 1, rates, ierr)
      call check(ierr == 1, 'rbd init: mx = 0')
      call init(d, 1, 1, 1, 1, rates, ierr)
      call check(ierr == 0, 'rbd init: 1, 1, 1, 1')
      call init(d, 0, 0, 0, -1, rates, ierr)
      call check(ierr == 1, 'rbd init: mx before my')
      call init(d, 1, 0, 0, -1, rates, ierr)
      call check(ierr == 2, 'rbd init: my before ns')
      call init(d, 1, 1, 0, -1, rates, ierr)
      call check(ierr == 3, 'rbd init: ns before nsd')
      ! rbg: init
      call init(g, mx, my, ns, 0, 1, 1, rates, ierr)
      call check(ierr == 0, 'rbg init: nsd = 0')
      call init(g, mx, my, ns, ns, mx, my, rates, ierr)
      call check(ierr == 0, 'rbg init: nsd = ns, nxg = mx, nyg = my')
      call init(g, mx, my, ns, ns + 1, 1, 1, rates, ierr)
      call check(ierr == 4, 'rbg init: nsd = ns + 1')
      call init(g, mx, my, ns, -1, 1, 1, rates, ierr)
      call check(ierr == 4, 'rbg init: nsd = -1')
      call init(g, mx, my, ns, 1, 0, 1, rates, ierr)
      call check(ierr == 5, 'rbg init: nxg = 0')
      call init(g, mx, my, ns, 1, mx + 1, 1, rates, ierr)
      call check(ierr == 5, 'rbg init: nxg = mx + 1')
      call init(g, mx, my, ns, 1, 1, 0, rates, ierr)
      call check(ierr == 6, 'rbg init: nyg = 0')
      call init(g, mx, my, ns, 1, 1, my + 1, rates, ierr)
      call check(ierr == 6, 'rbg init: nyg = my + 1')
      call init(g, mx, my, 0, 1, 1, 1, rates, ierr)
      call check(ierr == 3, 'rbg init: ns = 0')
      call init(g, mx, 0, ns, 1, 1, 1, rates, ierr)
      call check(ierr == 2, 'rbg init: my = 0')
      call init(g, 0, my, ns, 1, 1, 1, rates, ierr)
      call check(ierr == 1, 'rbg init: mx = 0')
      call init(g, mx, my, ns, -1, 0, 0, rates, ierr)
      call check(ierr == 4, 'rbg init: nsd before nxg')
      call init(g, mx, my, ns, 1, 0, 0, rates, ierr)
      call check(ierr == 5, 'rbg init: nxg before nyg')
      call init(g, 1, 1, 1, 1, 1, 1, rates, ierr)
      call check(ierr == 0, 'rbg init: all 1')

      ! objects that were never initialized: even empty arrays are refused
      call factorize(d0, 0.3_dp, u(1:0), r0(1:0), rewt(1:0), 5.0_dp, ierr)
      call check(ierr == -99, 'rbd setup: never initialized, empty arrays')
      call factorize(g0, 0.3_dp, u(1:0), r0(1:0), rewt(1:0), 5.0_dp, ierr)
      call check(ierr == -99, 'rbg setup: never initialized, empty arrays')

      ! setup and solve of a good object, with wrong sizes
      call make_state(n, u, ydot, rewt)
      call reaction_vector(mx, my, ns, 0.3_dp, u, r0)
      b = 1
      w = 1
      w2 = 1
      one_ = 1

      call init(d, mx, my, ns, 2, rates, ierr)
      call factorize(d, 0.3_dp, u, r0, rewt, 5.0_dp, ierr)
      call check(ierr == 0, 'rbd sizes: good setup')
      call solve(d, w, ierr)
      call check(ierr == -99 .and. all(w == 1), 'rbd solve: b larger')
      call solve(d, w2, ierr)
      call check(ierr == -99 .and. all(w2 == 1), 'rbd solve: b smaller')
      call solve(d, b, ierr)
      call check(ierr == 0 .and. any(b /= 1), 'rbd solve: right size')
      call factorize(d, 0.3_dp, [u, 1.0_dp], r0, rewt, 5.0_dp, ierr)
      call check(ierr == -99, 'rbd setup: u larger')
      call factorize(d, 0.3_dp, [u, 1.0_dp], [r0, 1.0_dp], [rewt, 1.0_dp], 5.0_dp, ierr)
      call check(ierr == -99, 'rbd setup: u, r0, rwt larger')
      call factorize(d, 0.3_dp, u(1:n - 1), r0(1:n - 1), rewt(1:n - 1), 5.0_dp, ierr)
      call check(ierr == -99, 'rbd setup: u, r0, rwt smaller')
      call factorize(d, 0.3_dp, u(1:n - 1), r0, rewt, 5.0_dp, ierr)
      call check(ierr == -99, 'rbd setup: u smaller')
      call factorize(d, 0.3_dp, u, [r0, 1.0_dp], rewt, 5.0_dp, ierr)
      call check(ierr == -99, 'rbd setup: r0 larger')
      call factorize(d, 0.3_dp, u, r0(1:n - 1), rewt, 5.0_dp, ierr)
      call check(ierr == -99, 'rbd setup: r0 smaller')
      b = 1
      call solve(d, b, ierr)
      call check(ierr == -99 .and. all(b == 1), 'rbd: solve after a failed setup')
      call factorize(d, 0.3_dp, u, r0, rewt, 5.0_dp, ierr)
      call check(ierr == 0, 'rbd sizes: good setup again')
      ! not initialized
      call init(d, 0, 1, 1, 1, rates, ierr)
      call factorize(d, 0.3_dp, u, r0, rewt, 5.0_dp, ierr)
      call check(ierr == -99, 'rbd setup: after a failed init')

      call init(g, mx, my, ns, 2, mx, 1, rates, ierr)
      call factorize(g, 0.3_dp, u, r0, rewt, 5.0_dp, ierr)
      call check(ierr == 0, 'rbg sizes: good setup')
      call solve(g, w, ierr)
      call check(ierr == -99 .and. all(w == 1), 'rbg solve: b larger')
      call solve(g, w2, ierr)
      call check(ierr == -99 .and. all(w2 == 1), 'rbg solve: b smaller')
      call solve(g, b, ierr)
      call check(ierr == 0 .and. any(b /= 1), 'rbg solve: right size')
      call factorize(g, 0.3_dp, [u, 1.0_dp], r0, rewt, 5.0_dp, ierr)
      call check(ierr == -99, 'rbg setup: u larger')
      call factorize(g, 0.3_dp, [u, 1.0_dp], [r0, 1.0_dp], [rewt, 1.0_dp], 5.0_dp, ierr)
      call check(ierr == -99, 'rbg setup: u, r0, rwt larger')
      call factorize(g, 0.3_dp, u(1:n - 1), r0(1:n - 1), rewt(1:n - 1), 5.0_dp, ierr)
      call check(ierr == -99, 'rbg setup: u, r0, rwt smaller')
      call factorize(g, 0.3_dp, u(1:n - 1), r0, rewt, 5.0_dp, ierr)
      call check(ierr == -99, 'rbg setup: u smaller')
      call factorize(g, 0.3_dp, u, [r0, 1.0_dp], rewt, 5.0_dp, ierr)
      call check(ierr == -99, 'rbg setup: r0 larger')
      call factorize(g, 0.3_dp, u, r0(1:n - 1), rewt, 5.0_dp, ierr)
      call check(ierr == -99, 'rbg setup: r0 smaller')
      b = 1
      call solve(g, b, ierr)
      call check(ierr == -99 .and. all(b == 1), 'rbg: solve after a failed setup')
      call init(g, 0, 1, 1, 1, 1, 1, rates, ierr)
      call factorize(g, 0.3_dp, u, r0, rewt, 5.0_dp, ierr)
      call check(ierr == -99, 'rbg setup: after a failed init')
   end subroutine test_rb_sizes

   impure subroutine test_rb_setup()
   !! `setup` computes the reaction vector itself, and passes the user data to `rblock`:
   !! with the factor 1, as `factorize` with `rates`; with another factor, not.
      integer, parameter :: n = 18
      type(rbd_preconditioner) :: d1, d2
      type(rbg_preconditioner) :: g1, g2
      real(dp) :: u(n), ydot(n), rewt(n), r0(n), b1(n), b2(n)
      real(dp), target :: factor
      integer :: i, ierr
      call make_state(n, u, ydot, rewt)
      call reaction_vector(2, 3, 3, 0.3_dp, u, r0)
      call init(d1, 2, 3, 3, 2, rates, ierr)
      call init(d2, 2, 3, 3, 2, scaled_rates, ierr)
      call init(g1, 2, 3, 3, 2, 1, 3, rates, ierr)
      call init(g2, 2, 3, 3, 2, 1, 3, scaled_rates, ierr)
      call factorize(d1, 0.3_dp, u, r0, rewt, 5.0_dp, ierr)
      call factorize(g1, 0.3_dp, u, r0, rewt, 5.0_dp, ierr)
      do i = 1, 2
         factor = i
         call setup(d2, res_new, c_loc(factor), n, 0.3_dp, u, ydot, r0, rewt, 0.1_dp, &
                    5.0_dp, ierr)
         call check(ierr == 0, 'rbd setup with data')
         b1 = 1
         b2 = 1
         call solve(d1, b1, ierr)
         call solve(d2, b2, ierr)
         call check(all(b1 == b2) .eqv. i == 1, 'rbd setup: rblock receives the data')
         call setup(g2, res_new, c_loc(factor), n, 0.3_dp, u, ydot, r0, rewt, 0.1_dp, &
                    5.0_dp, ierr)
         call check(ierr == 0, 'rbg setup with data')
         b1 = 1
         b2 = 1
         call solve(g1, b1, ierr)
         call solve(g2, b2, ierr)
         call check(all(b1 == b2) .eqv. i == 1, 'rbg setup: rblock receives the data')
      end do
   end subroutine test_rb_setup

   impure subroutine test_rb_failures()
   !! `setup` returns the `ierr` of `rblock`, from the calls for the reaction vector (6)
   !! and from those for the blocks (3 for each group), and `solve` is then refused.
      integer, parameter :: n = 18
      type(rbd_preconditioner) :: d
      type(rbg_preconditioner) :: g
      real(dp) :: u(n), ydot(n), rewt(n), r0(n), b(n)
      integer, target :: fail(2)
      integer :: i, ierr, k
      integer, parameter :: calls(4) = [1, 6, 7, 15], flags(2) = [2, -3]
      call make_state(n, u, ydot, rewt)
      call reaction_vector(2, 3, 3, 0.3_dp, u, r0)
      call init(d, 2, 3, 3, 2, failing_rates, ierr)
      call init(g, 2, 3, 3, 2, 1, 3, failing_rates, ierr)
      do i = 1, size(flags)
         do k = 1, size(calls)
            fail = 0
            call setup(d, res_new, c_loc(fail), n, 0.3_dp, u, ydot, r0, rewt, 0.1_dp, &
                       5.0_dp, ierr)
            call check(ierr == 0 .and. fail(2) == -24, 'rbd: 6 + 18 calls of rblock')
            fail = [flags(i), calls(k)]
            call setup(d, res_new, c_loc(fail), n, 0.3_dp, u, ydot, r0, rewt, 0.1_dp, &
                       5.0_dp, ierr)
            call check(ierr == flags(i) .and. fail(2) == 0, 'rbd: rblock fails')
            b = 1
            call solve(d, b, ierr)
            call check(ierr == -99 .and. all(b == 1), 'rbd: solve after rblock failed')
            fail = 0
            call setup(g, res_new, c_loc(fail), n, 0.3_dp, u, ydot, r0, rewt, 0.1_dp, &
                       5.0_dp, ierr)
            call check(ierr == 0 .and. fail(2) == -15, 'rbg: 6 + 9 calls of rblock')
            fail = [flags(i), calls(k)]
            call setup(g, res_new, c_loc(fail), n, 0.3_dp, u, ydot, r0, rewt, 0.1_dp, &
                       5.0_dp, ierr)
            call check(ierr == flags(i) .and. fail(2) == 0, 'rbg: rblock fails')
            b = 1
            call solve(g, b, ierr)
            call check(ierr == -99 .and. all(b == 1), 'rbg: solve after rblock failed')
         end do
      end do
   end subroutine test_rb_failures

   impure subroutine test_zero_component()
   !! An algebraic variable that is zero, with a zero derivative: the increment of the
   !! finite differences must not be lost by rounding. (That of DASKR is, with a small
   !! absolute tolerance. Then the banded matrix is singular.) And the default options of
   !! the incomplete LU must not drop the couplings of the algebraic equation.
      call zero_component('banded', krylov_solver(banded_preconditioner(1, 1)))
      call zero_component('ilu', krylov_solver(ilu_preconditioner( &
         ilu_options(ml=1, mu=1, lenpfac=5, lenplufac=5))))
   end subroutine test_zero_component

   impure subroutine zero_component(name, linear_solver)
      character(len=*), intent(in) :: name
      class(base_linear_solver), intent(in) :: linear_solver
      type(daskr_config) :: config
      type(daskr_solver) :: solver
      type(daskr_status) :: status
      real(dp) :: t, y(3), ydot(3)
      config%rtol = [1.0e-6_dp]
      config%atol = [1.0e-10_dp]
      y = [1.0_dp, 0.0_dp, 1.0_dp]
      ydot = [-1.0_dp, 0.0_dp, -1.0_dp]
      status = solver%initialize(res_zero, 3, config, linear_solver=linear_solver)
      if (status%ok()) status = solver%start(0.0_dp, y, ydot)
      if (status%ok()) status = solver%solve(1.0_dp, t, y, ydot)
      call check(status%ok(), name//', zero component: '//trim(status%message()))
      call check(all(abs(y - exp(-1.0_dp)*[1, 0, 1]) < 1.0e-5_dp), &
                 name//', zero component: solution')
   end subroutine zero_component

end program test_preconditioners
