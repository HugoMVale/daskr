module rare_failures_m
!! Procedures for [[test_rare_failures]]: `y1' = -y1` and `y2 = target`.

   use iso_c_binding, only: c_ptr
   use iso_fortran_env, only: real64
   use daskr, only: base_preconditioner, krylov_solver, newton_system
   implicit none
   integer, parameter :: dp = real64
   private

   public :: res, jac, no_equation, flow, roots_failing, roots_at_first_point
   public :: failing_preconditioner, passive_preconditioner, my_krylov
   public :: target, later_target, change_at, ncalls, jac_code, roots_code, first_point

   real(dp) :: target = 0
   real(dp) :: later_target = 0
      !! `target` from the call `change_at` of `res`.
   integer :: change_at = huge(0)
   integer :: ncalls = 0
      !! Calls of `res`.
   integer :: jac_code = 0
      !! `ierr` of `jac`.
   integer :: roots_code = 0
      !! `ierr` of `roots_failing`.
   real(dp) :: first_point = 0
      !! Root of the second function of `roots_at_first_point`.

   type, extends(base_preconditioner) :: failing_preconditioner
   !! The identity. Returns `code` from the call `fail_at` of `solve` on.
      integer :: fail_at = 1
      integer :: code = 1
      integer :: nsolve = 0
   contains
      procedure :: solve => failing_preconditioner_solve
   end type failing_preconditioner

   type, extends(base_preconditioner) :: passive_preconditioner
   !! The identity, with the default `initialize` and `setup`.
   contains
      procedure :: solve => passive_preconditioner_solve
   end type passive_preconditioner

   type, extends(krylov_solver) :: my_krylov
   !! An extension with a component of its own.
      real(dp), allocatable :: extra(:)
   end type my_krylov

contains

   impure subroutine res(neq, t, y, ydot, cj, delta, ierr, data)
      integer, intent(in) :: neq
      real(dp), intent(in) :: t, y(neq), ydot(neq), cj
      real(dp), intent(out) :: delta(neq)
      integer, intent(inout) :: ierr
      type(c_ptr), value :: data

      ncalls = ncalls + 1
      delta(1) = ydot(1) + y(1)
      delta(2) = y(2) - merge(later_target, target, ncalls >= change_at)
   end subroutine res

   impure subroutine jac(neq, t, y, ydot, cj, ldpd, pd, ierr, data)
      integer, intent(in) :: neq
      real(dp), intent(in) :: t, y(neq), ydot(neq), cj
      integer, intent(in) :: ldpd
      real(dp), intent(inout) :: pd(ldpd, neq)
      integer, intent(inout) :: ierr
      type(c_ptr), value :: data

      pd(1, 1) = 1 + cj
      pd(2, 2) = 1
      ierr = jac_code
   end subroutine jac

   pure subroutine no_equation(neq, t, y, ydot, cj, delta, ierr, data)
   !! The iteration matrix is zero.
      integer, intent(in) :: neq
      real(dp), intent(in) :: t, y(neq), ydot(neq), cj
      real(dp), intent(out) :: delta(neq)
      integer, intent(inout) :: ierr
      type(c_ptr), value :: data

      delta = 1
   end subroutine no_equation

   pure subroutine flow(neq, t, y, ydot, cj, delta, ierr, data)
   !! `y' = 1`
      integer, intent(in) :: neq
      real(dp), intent(in) :: t, y(neq), ydot(neq), cj
      real(dp), intent(out) :: delta(neq)
      integer, intent(inout) :: ierr
      type(c_ptr), value :: data

      delta = ydot - 1
   end subroutine flow

   impure subroutine roots_failing(neq, t, y, ydot, nroots, rval, ierr, data)
   !! A root at `y1 = 1/2`
      integer, intent(in) :: neq
      real(dp), intent(in) :: t, y(neq), ydot(neq)
      integer, intent(in) :: nroots
      real(dp), intent(out) :: rval(nroots)
      integer, intent(inout) :: ierr
      type(c_ptr), value :: data

      rval = y(1) - 0.5_dp
      ierr = roots_code
   end subroutine roots_failing

   impure subroutine roots_at_first_point(neq, t, y, ydot, nroots, rval, ierr, data)
   !! The first function is zero at the start, the second at `first_point`.
      integer, intent(in) :: neq
      real(dp), intent(in) :: t, y(neq), ydot(neq)
      integer, intent(in) :: nroots
      real(dp), intent(out) :: rval(nroots)
      integer, intent(inout) :: ierr
      type(c_ptr), value :: data

      rval(1) = t
      rval(2) = t - first_point
   end subroutine roots_at_first_point

   impure subroutine failing_preconditioner_solve(self, system, b, ierr)
      class(failing_preconditioner), intent(inout) :: self
      type(newton_system), intent(inout) :: system
      real(dp), intent(inout) :: b(system%neq)
      integer, intent(out) :: ierr

      self%nsolve = self%nsolve + 1
      ierr = 0
      if (self%nsolve >= self%fail_at) ierr = self%code
   end subroutine failing_preconditioner_solve

   impure subroutine passive_preconditioner_solve(self, system, b, ierr)
      class(passive_preconditioner), intent(inout) :: self
      type(newton_system), intent(inout) :: system
      real(dp), intent(inout) :: b(system%neq)
      integer, intent(out) :: ierr

      ierr = 0
   end subroutine passive_preconditioner_solve

end module rare_failures_m

program test_rare_failures
!! Failures that happen in few programs: in the calculation of the initial conditions, of
!! a root function at the start of a call, and of the Krylov method. And some properties
!! of the types that a user extends.

   use daskr, only: base_linear_solver, daskr_config, daskr_solver, daskr_statistics, &
      daskr_status, dense_solver, krylov_solver, DASKR_CALLBACK_STOP, &
      DASKR_IC_ALGEBRAIC, DASKR_ILLEGAL_INPUT, DASKR_ILLEGAL_TOUT_BEHIND_T, &
      DASKR_INITIAL_CONDITIONS_FAILED, &
      DASKR_KRYLOV_FAILED, DASKR_ROOT_FOUND, DASKR_ROOTS_FAILED, DASKR_TOUT_REACHED, &
      DASKR_ZERO_WEIGHT
   use iso_fortran_env, only: real64
   use rare_failures_m
   use test_utils, only: check, finish
   implicit none
   integer, parameter :: dp = real64

   call test_zero_weight()
   call test_initial_setup_and_solve()
   call test_initial_constraint()
   call test_krylov_breakdown()
   call test_roots_at_continuation()
   call test_root_at_first_point()
   call test_continuation()
   call test_extensions()
   call finish('test_rare_failures')

contains

   pure function initial_config() result(config)
   !! `y2` is computed from its equation.
      type(daskr_config) :: config

      config%rtol = [1.0e-6_dp]
      config%atol = [1.0e-8_dp]
      config%initial_conditions = DASKR_IC_ALGEBRAIC
      config%algebraic = [.false., .true.]
   end function initial_config

   impure subroutine integrate(config, linear_solver, status, stats, y)
   !! To `t = 1`, from `y2 = 1`, which is not consistent.
      type(daskr_config), intent(in) :: config
      class(base_linear_solver), intent(in) :: linear_solver
      type(daskr_status), intent(out) :: status
      type(daskr_statistics), intent(out) :: stats
      real(dp), intent(out) :: y(2)

      type(daskr_solver) :: solver
      real(dp) :: t, ydot(2)

      ncalls = 0
      status = solver%initialize(res, 2, config, linear_solver=linear_solver)
      call check(status%ok(), 'integrate: initialize')
      status = solver%start(0.0_dp, [1.0_dp, 1.0_dp], [-1.0_dp, 0.0_dp])
      call check(status%ok(), 'integrate: start')
      status = solver%solve(1.0_dp, t, y, ydot)
      stats = solver%statistics()
   end subroutine integrate

   impure subroutine test_zero_weight()
   !! The initial conditions make `y2 = 0`, whose absolute tolerance is zero.
      type(daskr_config) :: config
      type(daskr_status) :: status
      type(daskr_statistics) :: stats
      real(dp) :: y(2)

      config = initial_config()
      config%rtol = [1.0e-6_dp, 1.0e-6_dp]
      config%atol = [1.0e-8_dp, 0.0_dp]
      target = 0
      call integrate(config, dense_solver(jac), status, stats, y)
      call check(status%code == DASKR_ZERO_WEIGHT, 'zero weight: first pass')
      call check(stats%nst == 0 .and. stats%nje == 1, 'zero weight: first pass, counters')

      ! Only in the second pass of the calculation, which begins with the third residual
      target = 0.5_dp
      later_target = 0
      change_at = 3
      call integrate(config, dense_solver(jac), status, stats, y)
      call check(status%code == DASKR_ZERO_WEIGHT, 'zero weight: second pass')
      call check(stats%nst == 0 .and. stats%nje == 2, 'zero weight: second, counters')
      change_at = huge(0)
   end subroutine test_zero_weight

   impure subroutine test_initial_setup_and_solve()
   !! A failure of the matrix or of the preconditioner: a positive `ierr` tries again with
   !! the 5 values of the step size, a negative one stops at once.
      type(daskr_status) :: status
      type(daskr_statistics) :: stats
      real(dp) :: y(2)
      integer :: fail_at

      target = 0.5_dp
      jac_code = 1
      call integrate(initial_config(), dense_solver(jac), status, stats, y)
      call check(status%code == DASKR_INITIAL_CONDITIONS_FAILED, 'jac > 0: status')
      call check(stats%nje == 5 .and. stats%nst == 0, 'jac > 0: tries')
      jac_code = -1
      call integrate(initial_config(), dense_solver(jac), status, stats, y)
      call check(status%code == DASKR_INITIAL_CONDITIONS_FAILED, 'jac < 0: status')
      call check(stats%nje == 1 .and. stats%nst == 0, 'jac < 0: tries')
      jac_code = 0

      ! Call 1: norm of the first residual. 2 and 3: Krylov method. 4: line search
      do fail_at = 1, 4
         call integrate(initial_config(), &
                        krylov_solver(failing_preconditioner(fail_at=fail_at, code=1)), &
                        status, stats, y)
         call check(status%code == DASKR_INITIAL_CONDITIONS_FAILED, 'solve > 0: status')
         call check(stats%nje == 5 .and. stats%nst == 0, 'solve > 0: tries')
         call integrate(initial_config(), &
                        krylov_solver(failing_preconditioner(fail_at=fail_at, code=-1)), &
                        status, stats, y)
         call check(status%code == DASKR_INITIAL_CONDITIONS_FAILED, 'solve < 0: status')
         call check(stats%nje == 1 .and. stats%nst == 0, 'solve < 0: tries')
      end do
   end subroutine test_initial_setup_and_solve

   impure subroutine test_initial_constraint()
   !! The equation needs `y2 = -1`, but the constraint `y2 > 0`. `y2` never violates it.
      type(daskr_config) :: config
      type(daskr_status) :: status
      type(daskr_statistics) :: stats
      real(dp) :: y(2)

      target = -1
      config = initial_config()
      config%constraints = [0, 2]
      call integrate(config, dense_solver(jac), status, stats, y)
      call check(status%code == DASKR_INITIAL_CONDITIONS_FAILED, 'constraint: status')
      call check(y(2) > 0 .and. y(2) < 1, 'constraint: y2')
      ! The step that the constraint allows is smaller than the tolerance of the step
      config%initial_step_tolerance = 1.0e6_dp
      call integrate(config, dense_solver(jac), status, stats, y)
      call check(status%code == DASKR_INITIAL_CONDITIONS_FAILED, 'small step: status')
      call check(y(2) >= 1 .and. y(2) <= 1, 'small step: y2')
   end subroutine test_initial_constraint

   impure subroutine begin(solver, problem)
   !! 1: `res`, with a root; 2: `flow`, with two root functions; 3: `no_equation`.
      type(daskr_solver), intent(inout) :: solver
      integer, intent(in) :: problem

      type(daskr_config) :: config
      type(daskr_status) :: status

      config%rtol = [1.0e-6_dp]
      config%atol = [1.0e-8_dp]
      target = 0.5_dp
      select case (problem)
      case (1)
         status = solver%initialize(res, 2, config, roots=roots_failing, nroots=1)
         call check(status%ok(), 'begin: initialize')
         status = solver%start(0.0_dp, [1.0_dp, 0.5_dp], [-1.0_dp, 0.0_dp])
      case (2)
         config%h0 = 1.0e-3_dp
         status = solver%initialize(flow, 1, config, roots=roots_at_first_point, nroots=2)
         call check(status%ok(), 'begin: initialize')
         status = solver%start(0.0_dp, [0.0_dp], [1.0_dp])
      case default
         status = solver%initialize(no_equation, 1, config, linear_solver=krylov_solver())
         call check(status%ok(), 'begin: initialize')
         status = solver%start(0.0_dp, [1.0_dp], [0.0_dp])
      end select
      call check(status%ok(), 'begin: start')
   end subroutine begin

   impure subroutine test_krylov_breakdown()
   !! The Krylov method finds a singular matrix.
      type(daskr_solver) :: solver
      type(daskr_status) :: status
      type(daskr_statistics) :: stats
      real(dp) :: t, y(1), ydot(1)

      call begin(solver, 3)
      status = solver%solve(1.0_dp, t, y, ydot)
      stats = solver%statistics()
      call check(status%code == DASKR_KRYLOV_FAILED, 'breakdown: status')
      call check(stats%nst == 0 .and. stats%ncfl == stats%ncfn, 'breakdown: counters')
   end subroutine test_krylov_breakdown

   impure subroutine test_roots_at_continuation()
   !! The first call after a root evaluates the root functions again, and they fail.
      type(daskr_solver) :: solver
      type(daskr_status) :: status
      real(dp) :: t, y(2), ydot(2)
      integer :: i
      integer, parameter :: codes(2) = [1, -1]
      integer, parameter :: expected(2) = [DASKR_ROOTS_FAILED, DASKR_CALLBACK_STOP]

      do i = 1, 2
         call begin(solver, 1)
         status = solver%solve(2.0_dp, t, y, ydot)
         call check(status%code == DASKR_ROOT_FOUND, 'continuation: root')
         roots_code = codes(i)
         status = solver%solve(2.0_dp, t, y, ydot)
         call check(status%code == expected(i), 'continuation: failure')
         call check(abs(y(1) - exp(-t)) < 1.0e-5_dp, 'continuation: y at t')
         roots_code = 0
      end do
   end subroutine test_roots_at_continuation

   impure subroutine test_root_at_first_point()
   !! If a function is zero at the start, the search begins after a tenth of the first
   !! step. Another function has a root exactly there.
      type(daskr_solver) :: solver
      type(daskr_status) :: status
      real(dp) :: t, y(1), ydot(1)
      integer :: found(2)

      first_point = 0.1_dp*1.0e-3_dp
      call begin(solver, 2)
      status = solver%solve(1.0_dp, t, y, ydot, roots=found)
      call check(status%code == DASKR_ROOT_FOUND, 'first point: status')
      call check(all(found == [0, 1]), 'first point: function')
      call check(abs(t - first_point) < 1.0e-12_dp, 'first point: t')
      status = solver%solve(1.0_dp, t, y, ydot, roots=found)
      call check(status%code == DASKR_TOUT_REACHED, 'first point: only once')
   end subroutine test_root_at_first_point

   impure subroutine test_continuation()
   !! A `tout` between the last one and the point that the solver has reached.
      type(daskr_solver) :: solver
      type(daskr_status) :: status
      type(daskr_statistics) :: stats
      real(dp) :: t, tout, y(2), ydot(2)

      call begin(solver, 1)
      status = solver%solve(0.1_dp, t, y, ydot)
      call check(status%code == DASKR_TOUT_REACHED, 'tout: first')
      status = solver%solve(0.05_dp, t, y, ydot)
      call check(status%code == DASKR_ILLEGAL_INPUT &
                 .and. status%detail == DASKR_ILLEGAL_TOUT_BEHIND_T, 'tout: behind t')
      stats = solver%statistics()
      call check(stats%tn > 0.1_dp, 'tout: tn')
      tout = 0.5_dp*(0.1_dp + stats%tn)
      status = solver%step(tout, t, y, ydot)
      call check(status%code == DASKR_TOUT_REACHED, 'tout: step before tn')
      call check(t >= tout .and. t <= tout, 'tout: t')
      call check(abs(y(1) - exp(-t)) < 1.0e-5_dp, 'tout: y')
   end subroutine test_continuation

   impure subroutine test_extensions()
   !! A preconditioner without `initialize` and `setup`; the copy of an extension of
   !! `krylov_solver` has all the components.
      type(my_krylov) :: solver
      class(base_linear_solver), allocatable :: copy
      type(daskr_status) :: status
      type(daskr_statistics) :: stats
      real(dp) :: y(2)
      integer :: ierr

      solver%extra = [1.0_dp, 2.0_dp]
      solver%max_restarts = 3
      allocate (solver%preconditioner, source=passive_preconditioner())
      call solver%clone(copy, ierr)
      call check(ierr == 0 .and. allocated(copy), 'extension: clone')
      if (.not. allocated(copy)) return
      select type (copy)
      type is (my_krylov)
         call check(copy%max_restarts == 3, 'extension: inherited component')
         call check(allocated(copy%preconditioner), 'extension: preconditioner')
         call check(size(copy%extra) == 2, 'extension: its component')
      class default
         call check(.false., 'extension: type of the copy')
      end select
      target = 0.5_dp
      call integrate(initial_config(), copy, status, stats, y)
      call check(status%code == DASKR_TOUT_REACHED, 'extension: status')
      call check(abs(y(1) - exp(-1.0_dp)) < 1.0e-5_dp &
                 .and. abs(y(2) - 0.5_dp) < 1.0e-6_dp, 'extension: solution')
      call check(stats%nps > 0, 'extension: the preconditioner is used')
   end subroutine test_extensions

end program test_rare_failures
