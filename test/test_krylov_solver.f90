module krylov_solver_m
!! Procedures for [[test_krylov_solver]]: the type [[krylov_solver]] against [[dslvk]].

   use daskr_kinds, only: dp, zero
   use daskr_krylov, only: dslvk, krylov_solver
   use daskr_problem, only: dae_problem
   use daskr_stats, only: daskr_statistics
   use daskr_krylov, only: iwloc_kmp, iwloc_maxl, iwloc_miter, iwloc_nrmax
   use daskr_blas_interfaces, only: dscal
   implicit none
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

   impure subroutine fail(name, what)
      character(len=*), intent(in) :: name, what
      print '(a,": FAILED (",a,")")', name, what
      error stop 1
   end subroutine fail

   pure logical function same_stats(a, b)
      type(daskr_statistics), intent(in) :: a, b
      same_stats = a%nre == b%nre .and. a%nje == b%nje .and. a%ncfl == b%ncfl .and. &
                   a%nli == b%nli .and. a%nps == b%nps .and. a%nni == b%nni .and. &
                   a%nst == b%nst .and. a%netf == b%netf .and. a%ncfn == b%ncfn
   end function same_stats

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
                              ps_fail_at, ps_fail_code, expect_ierr)
      character(len=*), intent(in) :: name
      integer, intent(in) :: maxl, kmp, nrmax
      real(dp), intent(in) :: epslin, a
      integer, intent(in) :: res_fail_at, ps_fail_at, ps_fail_code, expect_ierr

      type(test_problem) :: p1, p2
      type(daskr_statistics) :: s1, s2
      type(krylov_solver) :: ks
      real(dp), parameter :: t = 0.3_dp, cj = 7.0_dp, h = 0.1_dp
      real(dp) :: y(neq), ydot(neq), wt1(neq), wt2(neq), x1(neq), x2(neq), savr(neq)
      real(dp) :: wk(neq), sqrtn, rsqrtn
      real(dp), allocatable :: rwm(:)
      integer :: iwm(30), ires1, ires2, ierr1, ierr2, ires0, ierr0, i

      call make_inputs(y, ydot, wt1, x1)
      wt2 = wt1
      p1%neq = neq
      p1%a = a
      p1%res_fail_at = res_fail_at
      p1%ps_fail_at = ps_fail_at
      p1%ps_fail_code = ps_fail_code
      ires0 = 0
      ierr0 = 0
      wk = zero
      call p1%residual(t, y, ydot, cj, savr, ires0)
      p1%nres = 0
      call p1%psetup(t, y, ydot, wt1, savr, wk, h, cj, ires0, ierr0)
      p2 = p1
      x2 = x1

      sqrtn = sqrt(real(neq, dp))
      rsqrtn = 1.0_dp/sqrtn

      ! Old code.
      iwm = 0
      iwm(iwloc_maxl) = maxl
      iwm(iwloc_kmp) = kmp
      iwm(iwloc_nrmax) = nrmax
      iwm(iwloc_miter) = 1
      allocate (rwm(neq*maxl + neq + 1 + maxl*(maxl + 1) + 2*maxl &
                    + min(1, maxl - kmp)*neq + 2*neq), source=zero)
      call dslvk(neq, y, t, ydot, savr, x1, wt1, rwm, iwm, p1, s1, ires1, ierr1, cj, &
                 epslin, sqrtn, rsqrtn, wk(1))

      ! New code.
      call ks%init(neq, maxl, kmp, nrmax, .true.)
      call ks%solve(p2, s2, t, y, ydot, savr, x2, wt2, cj, epslin, ires2, ierr2)

      if (ierr1 /= expect_ierr) call fail(name, "unexpected ierr of the case")
      if (ires1 /= ires2) call fail(name, "ires")
      if (ierr1 /= ierr2) call fail(name, "ierr")
      do i = 1, neq
         if (x1(i) /= x2(i)) call fail(name, "x")
         if (wt1(i) /= wt2(i)) call fail(name, "wt")
      end do
      if (.not. same_stats(s1, s2)) call fail(name, "stats")
      if (p1%nres /= p2%nres .or. p1%nps /= p2%nps) call fail(name, "calls")
      print '(a,": ok  ires=",i0," ierr=",i0," nli=",i0," nps=",i0," ncfl=",i0)', &
         name, ires2, ierr2, s2%nli, s2%nps, s2%ncfl
   end subroutine run_case

   impure subroutine check_setup()
      type(test_problem) :: p1, p2
      type(daskr_statistics) :: s
      type(krylov_solver) :: ks
      real(dp) :: y1(neq), y2(neq), ydot1(neq), ydot2(neq), wt(neq), x(neq)
      real(dp) :: delta1(neq), delta2(neq), wk1(neq), wk2(neq)
      integer :: ires1, ires2, ierr1, ierr2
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
      call ks%init(neq, 4, 4, 2, .true.)
      call p1%psetup(0.2_dp, y1, ydot1, wt, delta1, wk1, 0.05_dp, 3.0_dp, ires1, ierr1)
      call ks%setup(p2, s, 0.2_dp, y2, ydot2, delta2, wt, wk2, 3.0_dp, 0.05_dp, &
                    1.0e-16_dp, ires2, ierr2)
      if (any(p1%d /= p2%d) .or. any(wk1 /= wk2) .or. ires1 /= ires2 &
          .or. ierr1 /= ierr2) call fail("setup", "result")
      if (s%nje /= 1) call fail("setup", "nje")
      if (s%nre /= 0 .or. s%nps /= 0) call fail("setup", "other counters")
      print '(a)', "setup: ok"
   end subroutine check_setup

   impure subroutine check_precondition()
      type(test_problem) :: p1, p2
      type(krylov_solver) :: ks
      real(dp) :: y(neq), ydot(neq), wt1(neq), wt2(neq), x(neq), savr(neq)
      real(dp) :: wk1(neq), wk2(neq), r1(neq), r2(neq), sqrtn, rsqrtn
      integer :: ierr1, ierr2, code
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
         call dscal(neq, rsqrtn, wt1, 1)
         call p1%psolve(0.2_dp, y, ydot, savr, wk1, 3.0_dp, wt1, r1, 1.0e-3_dp, ierr1)
         call dscal(neq, sqrtn, wt1, 1)
         call ks%init(neq, 4, 2, 2, .false.)
         call ks%precondition(p2, 0.2_dp, y, ydot, savr, wk2, 3.0_dp, wt2, r2, &
                              1.0e-3_dp, ierr2)
         if (any(r1 /= r2) .or. any(wt1 /= wt2) .or. ierr1 /= ierr2 &
             .or. ierr1 /= code) call fail("precondition", "result")
      end do
      print '(a)', "precondition: ok"
   end subroutine check_precondition

end module krylov_solver_m

program test_krylov_solver
!! The type [[krylov_solver]] gives the same results as [[dslvk]], bit by bit.

   use krylov_solver_m, only: run_case, check_setup, check_precondition
   use daskr_kinds, only: dp
   implicit none

   ! name, maxl, kmp, nrmax, epslin, a, res_fail_at, ps_fail_at, ps_fail_code, ierr
   call run_case("full, maxl=neq",        9, 9, 2, 1.0e-8_dp, 1.0_dp, 0, 0, 0, 0)
   call run_case("full, maxl<neq",        5, 5, 2, 1.0e-3_dp, 0.5_dp, 0, 0, 0, 0)
   call run_case("incomplete, maxl=neq",  9, 3, 2, 1.0e-8_dp, 1.0_dp, 0, 0, 0, 0)
   call run_case("incomplete, maxl<neq",  5, 2, 2, 1.0e-3_dp, 0.5_dp, 0, 0, 0, 0)
   call run_case("kmp=1",                 6, 1, 3, 1.0e-4_dp, 0.5_dp, 0, 0, 0, 0)
   call run_case("restarts",              3, 3, 20, 1.0e-10_dp, 5.0_dp, 0, 0, 0, 0)
   call run_case("restarts, incomplete",  3, 2, 20, 1.0e-10_dp, 5.0_dp, 0, 0, 0, 0)
   call run_case("no convergence",        2, 2, 1, 1.0e-12_dp, 20.0_dp, 0, 0, 0, 1)
   call run_case("no restarts allowed",   2, 2, 0, 1.0e-12_dp, 20.0_dp, 0, 0, 0, 1)
   call run_case("psolve error > 0",      5, 5, 2, 1.0e-6_dp, 1.0_dp, 0, 3, 1, 1)
   call run_case("psolve error < 0",      5, 5, 2, 1.0e-6_dp, 1.0_dp, 0, 3, -1, -1)
   call run_case("psolve error in 1st",   5, 4, 2, 1.0e-6_dp, 1.0_dp, 0, 1, 1, 1)
   call run_case("residual ires < 0",     5, 5, 2, 1.0e-6_dp, 1.0_dp, 2, 0, 0, 0)
   call check_setup()
   call check_precondition()
   print '(a)', "test_krylov_solver: all passed"

end program test_krylov_solver
