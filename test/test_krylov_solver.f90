module krylov_solver_m
!! Procedures for [[test_krylov_solver]]: the type [[krylov_solver]] against the
!! original DSLVK.

   use iso_fortran_env, only: real64
   use daskr_krylov, only: krylov_solver
   use daskr_linear_solver, only: linear_solver
   use daskr_problem, only: dae_problem
   use daskr_solver_types, only: base_preconditioner, newton_system
   use daskr_stats, only: daskr_statistics
   use krylov_expected, only: solve_expected
   use krylov_problem, only: chain_diagonal, chain_residual, cj, make_inputs, neq, &
      precondition, t
   use test_utils, only: fail
   implicit none
   integer, parameter :: dp = real64
   real(dp), parameter :: zero = 0.0_dp
   private

   public :: test_problem, run_case, check_setup, check_precondition

   type, extends(dae_problem) :: test_problem
      real(dp) :: a = 1.0_dp
         !! Coupling of the chain.
      integer :: res_fail_at = 0
         !! Call of the residual that returns `ires = -1` (0: never).
      integer :: nres = 0
   contains
      procedure :: residual => tp_residual
      procedure :: roots => tp_roots
   end type test_problem

   type, extends(base_preconditioner) :: test_preconditioner
      real(dp) :: a = 1.0_dp
         !! `a` of the problem.
      real(dp) :: d(neq) = 1.0_dp
         !! Diagonal of the iteration matrix.
      integer :: fail_at = 0
         !! Call of `solve` that fails (0: never).
      integer :: fail_code = 0
         !! Error code of the failing `solve`.
      integer :: nps = 0
   contains
      procedure :: setup => tp_setup
      procedure :: solve => tp_solve
      procedure :: evaluate => tp_evaluate
      procedure :: apply => tp_apply
   end type test_preconditioner

contains

   pure subroutine tp_residual(self, t, y, ydot, cj, delta, ires)
      class(test_problem), intent(inout) :: self
      real(dp), intent(in) :: t
      real(dp), intent(in) :: y(self%neq)
      real(dp), intent(in) :: ydot(self%neq)
      real(dp), intent(in) :: cj
      real(dp), intent(out) :: delta(self%neq)
      integer, intent(inout) :: ires
      self%nres = self%nres + 1
      if (self%nres == self%res_fail_at) ires = -1
      call chain_residual(self%a, t, y, ydot, delta)
   end subroutine tp_residual

   pure subroutine tp_evaluate(self, t, y, wt, cj)
      class(test_preconditioner), intent(inout) :: self
      real(dp), intent(in) :: t, y(neq), wt(neq), cj
      self%d = chain_diagonal(self%a, t, y, wt, cj)
   end subroutine tp_evaluate

   pure subroutine tp_apply(self, wt, b, ierr)
      class(test_preconditioner), intent(inout) :: self
      real(dp), intent(in) :: wt(neq)
      real(dp), intent(inout) :: b(neq)
      integer, intent(out) :: ierr
      self%nps = self%nps + 1
      call precondition(self%d, wt, b)
      ierr = 0
      if (self%nps == self%fail_at) ierr = self%fail_code
   end subroutine tp_apply

   impure subroutine tp_setup(self, system, ierr)
      class(test_preconditioner), intent(inout) :: self
      type(newton_system), intent(inout) :: system
      integer, intent(out) :: ierr
      call self%evaluate(system%t, system%y, system%weights, system%cj)
      ierr = 0
   end subroutine tp_setup

   impure subroutine tp_solve(self, system, b, ierr)
      class(test_preconditioner), intent(inout) :: self
      type(newton_system), intent(inout) :: system
      real(dp), intent(inout) :: b(system%neq)
      integer, intent(out) :: ierr
      call self%apply(system%weights, b, ierr)
   end subroutine tp_solve

   pure function in_use(solver) result(preconditioner)
   !! The preconditioner that the solver holds.
      type(linear_solver), intent(in) :: solver
      type(test_preconditioner) :: preconditioner
      select type (k => solver%solver)
      type is (krylov_solver)
         select type (p => k%preconditioner)
         type is (test_preconditioner)
            preconditioner = p
         end select
      end select
   end function in_use

   pure subroutine tp_roots(self, t, y, ydot, rval, ierr)
      class(test_problem), intent(inout) :: self
      real(dp), intent(in) :: t
      real(dp), intent(in) :: y(self%neq)
      real(dp), intent(in) :: ydot(self%neq)
      real(dp), intent(out) :: rval(self%nrt)
      integer, intent(inout) :: ierr
      continue
   end subroutine tp_roots

   impure subroutine run_case(name, maxl, kmp, nrmax, epslin, a, res_fail_at, &
                              ps_fail_at, ps_fail_code)
   !! Solves with the type and compares with the original DSLVK (see [[krylov_expected]]):
   !! the solution, the flags and the counters. The solution is compared bit by bit
   !! with `DASKR_STRICT=1` (debug, like the original code),
   !! otherwise to a relative tolerance. The weights `wt` must be restored to within
   !! roundoff, as the solver scales them and scales them back. If the solver converged,
   !! the residual of the solution, with the exact Jacobian of the test problem, must be
   !! less than a thousandth of that of the zero vector (the finite differences of the
   !! solver limit it to about 1e-4).
      character(len=*), intent(in) :: name
      integer, intent(in) :: maxl, kmp, nrmax
      real(dp), intent(in) :: epslin, a
      integer, intent(in) :: res_fail_at, ps_fail_at, ps_fail_code

      type(test_problem) :: p
      type(test_preconditioner) :: pre
      type(daskr_statistics) :: s
      type(linear_solver) :: ks
      real(dp) :: xref(neq)
      real(dp) :: y(neq), ydot(neq), wt(neq), wt0(neq), x(neq), b(neq), savr(neq)
      real(dp) :: tol, rnorm, r0
      integer :: ires, ierr, ires0
      integer :: ierr_init
      integer :: expect(6)
         !! `ires`, `ierr`, `nli`, `nps`, `ncfl`, `nre`

      call solve_expected(name, maxl, kmp, nrmax, epslin, a, res_fail_at, ps_fail_at, &
                          ps_fail_code, expect, xref)
      call make_inputs(y, ydot, wt, x)
      wt0 = wt
      b = x
      p%neq = neq
      p%a = a
      p%res_fail_at = res_fail_at
      pre%a = a
      pre%fail_at = ps_fail_at
      pre%fail_code = ps_fail_code
      ires0 = 0
      call p%residual(t, y, ydot, cj, savr, ires0)
      p%nres = 0
      call pre%evaluate(t, y, wt, cj)

      call ks%init(neq, krylov_solver(pre, maxl, kmp, nrmax), ierr_init)
      if (ierr_init /= 0) call fail('init'//': '//'init failed')
      call ks%solve(p, s, t, y, ydot, savr, x, wt, cj, epslin, ires, ierr)

      if (ires /= expect(1)) call fail(name//': '//"ires")
      if (ierr /= expect(2)) call fail(name//': '//"ierr")
      if (s%nli /= expect(3)) call fail(name//': '//"nli")
      if (s%nps /= expect(4)) call fail(name//': '//"nps")
      if (s%ncfl /= expect(5)) call fail(name//': '//"ncfl")
      if (s%nre /= expect(6)) call fail(name//': '//"nre")
      pre = in_use(ks)
      if (p%nres /= expect(6) .or. pre%nps /= expect(4)) call fail(name//': '//"calls")
      if (s%nje /= 0 .or. s%nni /= 0 .or. s%nst /= 0) call fail(name//': other counters')
      tol = merge(zero, 1.0e-10_dp*maxval(abs(xref)), strict())
      if (any(abs(x - xref) > tol)) call fail(name//': '//"x")
      if (any(abs(wt - wt0) > 1.0e-14_dp*wt0)) call fail(name//': '//"wt")
      if (ires == 0 .and. ierr == 0) then
         r0 = residual_norm(pre, t, y, cj, wt, b, zero*x)
         rnorm = residual_norm(pre, t, y, cj, wt, b, x)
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

   impure function residual_norm(p, t, y, cj, wt, b, x) result(rnorm)
   !! Weighted norm of `P^-1 (b - J x)`, with the exact Jacobian `J` of the test problem
   !! and the preconditioner `P` (the weights are scaled as in the solver).
      type(test_preconditioner), intent(inout) :: p
      real(dp), intent(in) :: t, y(neq), cj, wt(neq), b(neq)
      real(dp), intent(in) :: x(neq)
      real(dp) :: rnorm

      real(dp) :: r(neq), w(neq)
      integer :: i, ierr

      do i = 1, neq
         r(i) = b(i) - (cj + 2*p%a + 0.2_dp*y(i) + t)*x(i)
         if (i > 1) r(i) = r(i) + p%a*x(i - 1)
         if (i < neq) r(i) = r(i) + p%a*x(i + 1)
      end do
      w = wt/sqrt(real(neq, dp))
      call p%apply(w, r, ierr)
      rnorm = sqrt(sum((w*r)**2))
   end function residual_norm

   impure subroutine check_setup()
      type(test_problem) :: p
      type(test_preconditioner) :: p1, p2
      type(daskr_statistics) :: s
      type(linear_solver) :: ks
      real(dp) :: y(neq), ydot(neq), wt(neq), x(neq)
      integer :: ires, ierr
      p%neq = neq
      call make_inputs(y, ydot, wt, x)
      ires = 0
      call p1%evaluate(0.2_dp, y, wt, 3.0_dp)
      call ks%init(neq, krylov_solver(p2, 4, 4, 2), ierr)
      if (ierr /= 0) call fail('init'//': '//'init failed')
      call ks%setup(p, s, 0.2_dp, y, ydot, x, wt, 3.0_dp, 0.05_dp, ires, ierr)
      p2 = in_use(ks)
      if (any(p1%d /= p2%d) .or. ires /= 0 .or. ierr /= 0) call fail("setup: result")
      if (s%nje /= 1) call fail("setup"//': '//"nje")
      if (s%nre /= 0 .or. s%nps /= 0) call fail("setup"//': '//"other counters")
      print '(a)', "setup: ok"
   end subroutine check_setup

   impure subroutine check_precondition()
      type(test_problem) :: p
      type(test_preconditioner) :: p1
      type(linear_solver) :: ks
      real(dp) :: y(neq), ydot(neq), wt1(neq), wt2(neq), savr(neq)
      real(dp) :: r1(neq), r2(neq), sqrtn, rsqrtn
      integer :: ierr1, ierr2, ires2, code
      type(daskr_statistics) :: stats
      sqrtn = sqrt(real(neq, dp))
      rsqrtn = 1.0_dp/sqrtn
      p%neq = neq
      do code = 0, 2
         p1%fail_at = 1
         p1%fail_code = code
         p1%nps = 0
         call make_inputs(y, ydot, wt1, savr)
         wt2 = wt1
         call p1%evaluate(0.2_dp, y, wt1, 3.0_dp)
         call ks%init(neq, krylov_solver(p1, 4, 2, 2), ierr2)
         if (ierr2 /= 0) call fail('init'//': '//'init failed')
         r1 = savr
         r2 = savr
         wt1(1:neq) = rsqrtn*wt1(1:neq)
         call p1%apply(wt1, r1, ierr1)
         wt1(1:neq) = sqrtn*wt1(1:neq)
         ires2 = 0
         call ks%precondition(p, stats, 0.2_dp, y, ydot, savr, 3.0_dp, wt2, r2, &
                               1.0e-3_dp, ires2, ierr2)
         if (any(r1 /= r2) .or. any(wt1 /= wt2) .or. ierr1 /= code &
             .or. ierr2 /= min(code, 1) .or. ires2 /= 0) call fail("precondition"//': '//"result")
      end do
      print '(a)', "precondition: ok"
   end subroutine check_precondition

end module krylov_solver_m

program test_krylov_solver
!! The type [[krylov_solver]] gives the results of DSLVK, the procedure of DASKR that it
!! replaces (see [[run_case]]). The test runs from the root of the repository.

   use krylov_solver_m, only: run_case, check_setup, check_precondition
   use test_utils, only: finish
   use iso_fortran_env, only: real64
   implicit none
   integer, parameter :: dp = real64

   ! name, maxl, kmp, nrmax, epslin, a, res_fail_at, ps_fail_at, ps_fail_code
   call run_case("full, maxl=neq", 9, 9, 2, 1.0e-8_dp, 1.0_dp, 0, 0, 0)
   call run_case("full, maxl<neq", 5, 5, 2, 1.0e-3_dp, 0.5_dp, 0, 0, 0)
   call run_case("incomplete, maxl=neq", 9, 3, 2, 1.0e-8_dp, 1.0_dp, 0, 0, 0)
   call run_case("incomplete, maxl<neq", 5, 2, 2, 1.0e-3_dp, 0.5_dp, 0, 0, 0)
   call run_case("kmp=1", 6, 1, 3, 1.0e-4_dp, 0.5_dp, 0, 0, 0)
   call run_case("restarts", 3, 3, 20, 1.0e-10_dp, 5.0_dp, 0, 0, 0)
   call run_case("restarts, incomplete", 3, 2, 20, 1.0e-10_dp, 5.0_dp, 0, 0, 0)
   call run_case("no convergence", 2, 2, 1, 1.0e-12_dp, 20.0_dp, 0, 0, 0)
   call run_case("no restarts allowed", 2, 2, 0, 1.0e-12_dp, 20.0_dp, 0, 0, 0)
   call run_case("psolve error > 0", 5, 5, 2, 1.0e-6_dp, 1.0_dp, 0, 3, 1)
   call run_case("psolve error < 0", 5, 5, 2, 1.0e-6_dp, 1.0_dp, 0, 3, -1)
   call run_case("psolve error in 1st", 5, 4, 2, 1.0e-6_dp, 1.0_dp, 0, 1, 1)
   call run_case("residual ires < 0", 5, 5, 2, 1.0e-6_dp, 1.0_dp, 2, 0, 0)
   call check_setup()
   call check_precondition()
   call finish('test_krylov_solver')
   print '(a)', "test_krylov_solver: all passed"

end program test_krylov_solver
