module krylov_solver_m
!! Procedures for [[test_krylov_solver]]: the type [[krylov_solver]] against recorded
!! results.

   use iso_fortran_env, only: real64
   use daskr_krylov, only: krylov_solver
   use daskr_problem, only: dae_problem
   use daskr_stats, only: daskr_statistics
   use test_utils, only: fail
   implicit none
   integer, parameter :: dp = real64
   real(dp), parameter :: zero = 0.0_dp
   private

   public :: test_problem, run_case, check_setup, check_precondition

   integer, parameter :: neq = 9

   type, extends(dae_problem) :: test_problem
      real(dp) :: a = 1.0_dp
         !! Coupling of the chain.
      real(dp) :: d(neq) = 1.0_dp
         !! Preconditioner: diagonal of the iteration matrix.
      integer :: res_fail_at = 0
         !! Call of the residual that returns `ires = -1` (0: never).
      integer :: ps_fail_at = 0
         !! Call of `psolve` that fails (0: never).
      integer :: ps_fail_code = 0
         !! Error code of the failing `psolve`.
      integer :: nres = 0
      integer :: nps = 0
   contains
      procedure :: residual => tp_residual
      procedure :: jacobian => tp_jacobian
      procedure :: psetup => tp_psetup
      procedure :: psolve => tp_psolve
      procedure :: roots => tp_roots
   end type test_problem

contains

   pure subroutine tp_residual(self, t, y, ydot, cj, delta, ires)
      class(test_problem), intent(inout) :: self
      real(dp), intent(in) :: t
      real(dp), intent(in) :: y(self%neq)
      real(dp), intent(in) :: ydot(self%neq)
      real(dp), intent(in) :: cj
      real(dp), intent(out) :: delta(self%neq)
      integer, intent(inout) :: ires
      integer :: i
      real(dp) :: left, right
      self%nres = self%nres + 1
      if (self%nres == self%res_fail_at) ires = -1
      do i = 1, self%neq
         left = zero
         right = zero
         if (i > 1) left = y(i - 1)
         if (i < self%neq) right = y(i + 1)
         delta(i) = ydot(i) + self%a*(2*y(i) - left - right) + 0.1_dp*y(i)**2 &
                    + t*y(i)
      end do
   end subroutine tp_residual

   pure subroutine tp_jacobian(self, t, y, ydot, cj, npd, pd, ires)
      class(test_problem), intent(inout) :: self
      real(dp), intent(in) :: t
      real(dp), intent(in) :: y(self%neq)
      real(dp), intent(in) :: ydot(self%neq)
      real(dp), intent(in) :: cj
      integer, intent(in) :: npd
      real(dp), intent(inout) :: pd(npd)
      integer, intent(inout) :: ires
      continue
   end subroutine tp_jacobian

   pure subroutine tp_psetup(self, t, y, ydot, wt, savr, wk, h, cj, ires, ierr)
      class(test_problem), intent(inout) :: self
      real(dp), intent(in) :: t
      real(dp), intent(inout) :: y(self%neq)
      real(dp), intent(inout) :: ydot(self%neq)
      real(dp), intent(in) :: wt(self%neq)
      real(dp), intent(inout) :: savr(self%neq)
      real(dp), intent(inout) :: wk(self%neq)
      real(dp), intent(in) :: h
      real(dp), intent(in) :: cj
      integer, intent(inout) :: ires
      integer, intent(inout) :: ierr
      self%d = cj + 2*self%a + 0.2_dp*y + t + 0.01_dp*wt
      wk = y
      ierr = 0
   end subroutine tp_psetup

   pure subroutine tp_psolve(self, t, y, ydot, savr, wk, cj, wt, b, epslin, ierr)
      class(test_problem), intent(inout) :: self
      real(dp), intent(in) :: t
      real(dp), intent(in) :: y(self%neq)
      real(dp), intent(in) :: ydot(self%neq)
      real(dp), intent(in) :: savr(self%neq)
      real(dp), intent(inout) :: wk(self%neq)
      real(dp), intent(in) :: cj
      real(dp), intent(in) :: wt(self%neq)
      real(dp), intent(inout) :: b(self%neq)
      real(dp), intent(in) :: epslin
      integer, intent(inout) :: ierr
      self%nps = self%nps + 1
      b = b/self%d*(1.0_dp + 1.0e-3_dp*wt)
      if (self%nps == self%ps_fail_at) ierr = self%ps_fail_code
   end subroutine tp_psolve

   pure subroutine tp_roots(self, t, y, ydot, rval)
      class(test_problem), intent(inout) :: self
      real(dp), intent(in) :: t
      real(dp), intent(in) :: y(self%neq)
      real(dp), intent(in) :: ydot(self%neq)
      real(dp), intent(out) :: rval(self%nrt)
      continue
   end subroutine tp_roots

   pure subroutine make_inputs(y, ydot, wt, x)
      real(dp), intent(out) :: y(neq), ydot(neq), wt(neq), x(neq)
      integer :: i
      do i = 1, neq
         y(i) = 1.0_dp + 0.3_dp*sin(real(i, dp))
         ydot(i) = -0.5_dp*cos(real(2*i, dp))
         wt(i) = 10.0_dp**(1 + mod(i, 3))*(1.0_dp + 0.1_dp*i)
         x(i) = sin(1.7_dp*i) + 0.2_dp
      end do
   end subroutine make_inputs

   impure subroutine run_case(name, maxl, kmp, nrmax, epslin, a, res_fail_at, &
                              ps_fail_at, ps_fail_code, expect, xref)
   !! Solves with the type and compares with the results recorded from the procedure
   !! `dslvk` of commit 0ff0059, which was tested bit by bit against the original DASKR,
   !! with the `dot` and `norm` of the library instead of `ddot` and `dnrm2` (commit 31546c9
   !! has the procedure and a test that calls it):
   !! the solution `xref`, the flags and the counters
   !! (`expect = [ires, ierr, nli, nps, ncfl, nre]`). The solution is compared bit by bit
   !! with `DASKR_STRICT=1` (gfortran, debug, like the recording),
   !! otherwise to a relative tolerance. The weights `wt` must be restored to within
   !! roundoff, as the solver scales them and scales them back. If the solver converged,
   !! the residual of the solution, with the exact Jacobian of the test problem, must be
   !! less than a thousandth of that of the zero vector (the finite differences of the
   !! solver limit it to about 1e-4).
      character(len=*), intent(in) :: name
      integer, intent(in) :: maxl, kmp, nrmax
      real(dp), intent(in) :: epslin, a
      integer, intent(in) :: res_fail_at, ps_fail_at, ps_fail_code, expect(6)
      real(dp), intent(in) :: xref(neq)

      type(test_problem) :: p
      type(daskr_statistics) :: s
      type(krylov_solver) :: ks
      real(dp), parameter :: t = 0.3_dp, cj = 7.0_dp, h = 0.1_dp
      real(dp) :: y(neq), ydot(neq), wt(neq), wt0(neq), x(neq), b(neq), savr(neq)
      real(dp) :: wk(neq), tol, rnorm, r0
      integer :: ires, ierr, ires0, ierr0
      integer :: ierr_init

      call make_inputs(y, ydot, wt, x)
      wt0 = wt
      b = x
      p%neq = neq
      p%a = a
      p%res_fail_at = res_fail_at
      p%ps_fail_at = ps_fail_at
      p%ps_fail_code = ps_fail_code
      ires0 = 0
      ierr0 = 0
      wk = zero
      call p%residual(t, y, ydot, cj, savr, ires0)
      p%nres = 0
      call p%psetup(t, y, ydot, wt, savr, wk, h, cj, ires0, ierr0)

      call ks%init(neq, maxl, kmp, nrmax, .true., ierr_init)
      if (ierr_init /= 0) call fail('init'//': '//'init failed')
      call ks%solve(p, s, t, y, ydot, savr, x, wt, cj, epslin, ires, ierr)

      if (ires /= expect(1)) call fail(name//': '//"ires")
      if (ierr /= expect(2)) call fail(name//': '//"ierr")
      if (s%nli /= expect(3)) call fail(name//': '//"nli")
      if (s%nps /= expect(4)) call fail(name//': '//"nps")
      if (s%ncfl /= expect(5)) call fail(name//': '//"ncfl")
      if (s%nre /= expect(6)) call fail(name//': '//"nre")
      if (p%nres /= expect(6) .or. p%nps /= expect(4)) call fail(name//': '//"calls")
      if (s%nje /= 0 .or. s%nni /= 0 .or. s%nst /= 0) call fail(name//': other counters')
      tol = merge(zero, 1.0e-10_dp*maxval(abs(xref)), strict())
      if (any(abs(x - xref) > tol)) call fail(name//': '//"x")
      if (any(abs(wt - wt0) > 1.0e-14_dp*wt0)) call fail(name//': '//"wt")
      if (ires == 0 .and. ierr == 0) then
         r0 = residual_norm(p, t, y, ydot, savr, cj, wt, b, zero*x)
         rnorm = residual_norm(p, t, y, ydot, savr, cj, wt, b, x)
         if (rnorm > 1.0e-3_dp*r0) call fail(name//': '//"residual of the solution")
      end if
      print '(a,": ok  ires=",i0," ierr=",i0," nli=",i0," nps=",i0," ncfl=",i0)', &
         name, ires, ierr, s%nli, s%nps, s%ncfl
   end subroutine run_case

   impure logical function strict()
   !! `DASKR_STRICT=1`: compare bit by bit.
      character(len=8) :: env
      integer :: n

      call get_environment_variable('DASKR_STRICT', env, n)
      strict = n > 0 .and. env(1:1) == '1'
   end function strict

   impure function residual_norm(p, t, y, ydot, savr, cj, wt, b, x) result(rnorm)
   !! Weighted norm of `P^-1 (b - J x)`, with the exact Jacobian `J` of the test problem
   !! and the preconditioner `P` of `psolve` (the weights are scaled as in the solver).
      type(test_problem), intent(inout) :: p
      real(dp), intent(in) :: t, y(neq), ydot(neq), savr(neq), cj, wt(neq), b(neq)
      real(dp), intent(in) :: x(neq)
      real(dp) :: rnorm

      real(dp) :: r(neq), w(neq), wk(neq)
      integer :: i, ierr

      do i = 1, neq
         r(i) = b(i) - (cj + 2*p%a + 0.2_dp*y(i) + t)*x(i)
         if (i > 1) r(i) = r(i) + p%a*x(i - 1)
         if (i < neq) r(i) = r(i) + p%a*x(i + 1)
      end do
      w = wt/sqrt(real(neq, dp))
      wk = zero
      ierr = 0
      call p%psolve(t, y, ydot, savr, wk, cj, w, r, 0.0_dp, ierr)
      rnorm = sqrt(sum((w*r)**2))
   end function residual_norm

   impure subroutine check_setup()
      type(test_problem) :: p1, p2
      type(daskr_statistics) :: s
      type(krylov_solver) :: ks
      real(dp) :: y1(neq), y2(neq), ydot1(neq), ydot2(neq), wt(neq), x(neq)
      real(dp) :: delta1(neq), delta2(neq), wk1(neq), wk2(neq)
      integer :: ires1, ires2, ierr1, ierr2
      integer :: ierr_init
      p1%neq = neq
      call make_inputs(y1, ydot1, wt, x)
      y2 = y1
      ydot2 = ydot1
      delta1 = x
      delta2 = x
      wk1 = zero
      wk2 = zero
      ires1 = 0
      ires2 = 0
      ierr2 = 5
      p2 = p1
      call ks%init(neq, 4, 4, 2, .true., ierr_init)
      if (ierr_init /= 0) call fail('init'//': '//'init failed')
      call p1%psetup(0.2_dp, y1, ydot1, wt, delta1, wk1, 0.05_dp, 3.0_dp, ires1, ierr1)
      call ks%setup(p2, s, 0.2_dp, y2, ydot2, delta2, wt, wk2, 3.0_dp, 0.05_dp, &
                    1.0e-16_dp, ires2, ierr2)
      if (any(p1%d /= p2%d) .or. any(wk1 /= wk2) .or. ires1 /= ires2 &
          .or. ierr1 /= ierr2) call fail("setup"//': '//"result")
      if (s%nje /= 1) call fail("setup"//': '//"nje")
      if (s%nre /= 0 .or. s%nps /= 0) call fail("setup"//': '//"other counters")
      print '(a)', "setup: ok"
   end subroutine check_setup

   impure subroutine check_precondition()
      type(test_problem) :: p1, p2
      type(krylov_solver) :: ks
      real(dp) :: y(neq), ydot(neq), wt1(neq), wt2(neq), x(neq), savr(neq)
      real(dp) :: wk1(neq), wk2(neq), r1(neq), r2(neq), sqrtn, rsqrtn
      integer :: ierr1, ierr2, code
      integer :: ierr_init
      sqrtn = sqrt(real(neq, dp))
      rsqrtn = 1.0_dp/sqrtn
      do code = 0, 2
         p1%neq = neq
         p1%ps_fail_at = 1
         p1%ps_fail_code = code
         call make_inputs(y, ydot, wt1, x)
         wt2 = wt1
         savr = x
         wk1 = zero
         wk2 = zero
         call p1%psetup(0.2_dp, y, ydot, wt1, savr, wk1, 0.05_dp, 3.0_dp, ierr1, ierr1)
         p1%nps = 0
         p2 = p1
         r1 = savr
         r2 = savr
         ierr1 = 0
         ierr2 = 0
         wt1(1:neq) = rsqrtn*wt1(1:neq)
         call p1%psolve(0.2_dp, y, ydot, savr, wk1, 3.0_dp, wt1, r1, 1.0e-3_dp, ierr1)
         wt1(1:neq) = sqrtn*wt1(1:neq)
         call ks%init(neq, 4, 2, 2, .false., ierr_init)
         if (ierr_init /= 0) call fail('init'//': '//'init failed')
         call ks%precondition(p2, 0.2_dp, y, ydot, savr, wk2, 3.0_dp, wt2, r2, &
                              1.0e-3_dp, ierr2)
         if (any(r1 /= r2) .or. any(wt1 /= wt2) .or. ierr1 /= ierr2 &
             .or. ierr1 /= code) call fail("precondition"//': '//"result")
      end do
      print '(a)', "precondition: ok"
   end subroutine check_precondition

end module krylov_solver_m

program test_krylov_solver
!! The type [[krylov_solver]] gives the results recorded from `dslvk`, the procedure that
!! it replaces (see [[run_case]]).

   use krylov_solver_m, only: run_case, check_setup, check_precondition
   use test_utils, only: finish
   use iso_fortran_env, only: real64
   implicit none
   integer, parameter :: dp = real64

   ! name, maxl, kmp, nrmax, epslin, a, res_fail_at, ps_fail_at, ps_fail_code,
   ! [ires, ierr, nli, nps, ncfl, nre], x
   call run_case("full, maxl=neq", 9, 9, 2, 1.0e-8_dp, 1.0_dp, 0, 0, 0, &
                 [0, 0, 9, 10, 0, 9], &
                 [real(dp) :: &
                  1.24798417021950561e-001_dp, 1.17556462950036065e-004_dp, &
                  -6.81346350198473311e-002_dp, 7.77621697219643970e-002_dp, &
                  1.09208017327788176e-001_dp, -4.50423782709797674e-002_dp, &
                  -3.65201395720160110e-002_dp, 1.14791447686058104e-001_dp, &
                  7.47053891663231606e-002_dp])
   call run_case("full, maxl<neq", 5, 5, 2, 1.0e-3_dp, 0.5_dp, 0, 0, 0, &
                 [0, 0, 5, 6, 0, 5], &
                 [real(dp) :: &
                  1.39203425066598219e-001_dp, -3.06278155688280993e-003_dp, &
                  -8.05176226967041914e-002_dp, 8.44436380371159229e-002_dp, &
                  1.20042317012494362e-001_dp, -5.44809500527054930e-002_dp, &
                  -4.47972674510708629e-002_dp, 1.25643544099182769e-001_dp, &
                  7.73615844559824989e-002_dp])
   call run_case("incomplete, maxl=neq", 9, 3, 2, 1.0e-8_dp, 1.0_dp, 0, 0, 0, &
                 [0, 0, 15, 16, 0, 15], &
                 [real(dp) :: &
                  1.24798431786386624e-001_dp, 1.17558567553842602e-004_dp, &
                  -6.81346320112299203e-002_dp, 7.77621681906283668e-002_dp, &
                  1.09208020019987695e-001_dp, -4.50423560456967020e-002_dp, &
                  -3.65200814431485138e-002_dp, 1.14791452462708193e-001_dp, &
                  7.47053771479328776e-002_dp])
   call run_case("incomplete, maxl<neq", 5, 2, 2, 1.0e-3_dp, 0.5_dp, 0, 0, 0, &
                 [0, 0, 6, 7, 0, 6], &
                 [real(dp) :: &
                  1.39211233989656041e-001_dp, -3.06235765713756001e-003_dp, &
                  -8.05190084321862481e-002_dp, 8.44445904794087071e-002_dp, &
                  1.20040894600624892e-001_dp, -5.44905707828617289e-002_dp, &
                  -4.47982576580219991e-002_dp, 1.25643032408543937e-001_dp, &
                  7.73855670277265456e-002_dp])
   call run_case("kmp=1", 6, 1, 3, 1.0e-4_dp, 0.5_dp, 0, 0, 0, &
                 [0, 0, 10, 11, 0, 10], &
                 [real(dp) :: &
                  1.39205605641831820e-001_dp, -3.06215667666533825e-003_dp, &
                  -8.05108691080204386e-002_dp, 8.44407270378674107e-002_dp, &
                  1.20042033800115869e-001_dp, -5.44841598894504481e-002_dp, &
                  -4.47981035270046055e-002_dp, 1.25644058905904910e-001_dp, &
                  7.73746648438250334e-002_dp])
   call run_case("restarts", 3, 3, 20, 1.0e-10_dp, 5.0_dp, 0, 0, 0, &
                 [0, 0, 28, 29, 0, 28], &
                 [real(dp) :: &
                  7.08510038694490640e-002_dp, 1.03610320679079475e-002_dp, &
                  -2.33667588212164989e-002_dp, 5.29740995050463834e-002_dp, &
                  6.94747506403429610e-002_dp, -1.03076199057744785e-002_dp, &
                  -5.54414435185674598e-003_dp, 7.44870555106688093e-002_dp, &
                  5.53026891651794486e-002_dp])
   call run_case("restarts, incomplete", 3, 2, 20, 1.0e-10_dp, 5.0_dp, 0, 0, 0, &
                 [0, 0, 28, 29, 0, 28], &
                 [real(dp) :: &
                  7.08509576135442493e-002_dp, 1.03610173381245008e-002_dp, &
                  -2.33667528580244338e-002_dp, 5.29740836764767895e-002_dp, &
                  6.94747275804913633e-002_dp, -1.03076676215691204e-002_dp, &
                  -5.54418301160173894e-003_dp, 7.44870558787660980e-002_dp, &
                  5.53027272425373542e-002_dp])
   call run_case("no convergence", 2, 2, 1, 1.0e-12_dp, 20.0_dp, 0, 0, 0, &
                 [0, 1, 4, 5, 1, 4], &
                 [real(dp) :: &
                  2.74684981758399477e-002_dp, 6.68224388970225201e-003_dp, &
                  -4.98152908041366548e-003_dp, 2.23729443699570360e-002_dp, &
                  2.92777451215835982e-002_dp, -3.63165763934910485e-004_dp, &
                  1.89338792366804554e-003_dp, 3.34437679444254538e-002_dp, &
                  2.39066639884590211e-002_dp])
   call run_case("no restarts allowed", 2, 2, 0, 1.0e-12_dp, 20.0_dp, 0, 0, 0, &
                 [0, 1, 2, 3, 1, 2], &
                 [real(dp) :: &
                  2.70425522481294173e-002_dp, 8.98072959325856793e-004_dp, &
                  -1.38406836874178669e-002_dp, 1.77215740570570712e-002_dp, &
                  2.53414049363878957e-002_dp, -8.41025929855849889e-003_dp, &
                  -6.52207124381251179e-003_dp, 2.68297313071242799e-002_dp, &
                  1.87409184092744083e-002_dp])
   call run_case("psolve error > 0", 5, 5, 2, 1.0e-6_dp, 1.0_dp, 0, 3, 1, &
                 [0, 1, 2, 3, 1, 2], &
                 [real(dp) :: &
                  3.27434897054653673e-001_dp, 3.19060351858248381e-001_dp, &
                  -5.87676295244280555e-001_dp, 1.41574051117120292e-001_dp, &
                  4.21544928804798325e-001_dp, -4.89653336917227899e-001_dp, &
                  -1.07397274220851685e-001_dp, 4.75702790148633703e-001_dp, &
                  -2.74751411392012868e-001_dp])
   call run_case("psolve error < 0", 5, 5, 2, 1.0e-6_dp, 1.0_dp, 0, 3, -1, &
                 [0, -1, 2, 3, 1, 2], &
                 [real(dp) :: &
                  3.27434897054653673e-001_dp, 3.19060351858248381e-001_dp, &
                  -5.87676295244280555e-001_dp, 1.41574051117120292e-001_dp, &
                  4.21544928804798325e-001_dp, -4.89653336917227899e-001_dp, &
                  -1.07397274220851685e-001_dp, 4.75702790148633703e-001_dp, &
                  -2.74751411392012868e-001_dp])
   call run_case("psolve error in 1st", 5, 4, 2, 1.0e-6_dp, 1.0_dp, 0, 1, 1, &
                 [0, 1, 0, 1, 1, 0], &
                 [real(dp) :: &
                  0.00000000000000000e+000_dp, 0.00000000000000000e+000_dp, &
                  0.00000000000000000e+000_dp, 0.00000000000000000e+000_dp, &
                  0.00000000000000000e+000_dp, 0.00000000000000000e+000_dp, &
                  0.00000000000000000e+000_dp, 0.00000000000000000e+000_dp, &
                  0.00000000000000000e+000_dp])
   call run_case("residual ires < 0", 5, 5, 2, 1.0e-6_dp, 1.0_dp, 2, 0, 0, &
                 [-1, 0, 2, 2, 1, 2], &
                 [real(dp) :: &
                  3.27434897054653673e-001_dp, 3.19060351858248381e-001_dp, &
                  -5.87676295244280555e-001_dp, 1.41574051117120292e-001_dp, &
                  4.21544928804798325e-001_dp, -4.89653336917227899e-001_dp, &
                  -1.07397274220851685e-001_dp, 4.75702790148633703e-001_dp, &
                  -2.74751411392012868e-001_dp])
   call check_setup()
   call check_precondition()
   call finish('test_krylov_solver')
   print '(a)', "test_krylov_solver: all passed"

end program test_krylov_solver
