module daskr_external_solver
!! Adapter: the integrator uses a [[base_linear_solver]] through the internal type
!! `linear_solver`. It disappears when the solvers of the library are of the public types.

   use daskr_kinds, only: dp, zero
   use daskr_linear_solver, only: linear_solver
   use daskr_problem, only: dae_problem
   use daskr_solver_types, only: base_linear_solver, close_system, newton_system, &
      open_system
   use daskr_stats, only: daskr_statistics
   implicit none
   private

   public :: external_solver

   type, extends(linear_solver) :: external_solver
   !! Direct linear solver that calls a [[base_linear_solver]].
      logical :: has_jacobian = .false.
         !! The user supplied the routine `jac`.
      class(base_linear_solver), allocatable :: solver
         !! The solver in use.
   contains
      procedure :: init => external_solver_init
      procedure :: setup => external_solver_setup
      procedure :: solve => external_solver_solve
      procedure :: precondition => external_solver_precondition
   end type external_solver

contains

   impure subroutine external_solver_init(self, neq, has_jacobian, solver, ierr)
   !! Copy `solver` and initialize the copy.
      class(external_solver), intent(inout) :: self
      integer, intent(in) :: neq
      logical, intent(in) :: has_jacobian
      class(base_linear_solver), intent(in) :: solver
      integer, intent(out) :: ierr
         !! `0`: success; positive: out of memory; negative: illegal solver. After an error
         !! there is no copy.

      if (allocated(self%solver)) deallocate (self%solver)
      self%neq = neq
      self%iterative = .false.
      self%has_setup = .true.
      self%cj_setup = zero
      self%has_jacobian = has_jacobian
      allocate (self%solver, source=solver, stat=ierr)
      if (ierr /= 0) then
         ierr = 1
         return
      end if
      call self%solver%initialize(neq, ierr)
      if (ierr /= 0) deallocate (self%solver)
   end subroutine external_solver_init

   impure subroutine external_solver_setup(self, problem, stats, t, y, ydot, delta, wt, &
                                           wk, cj, h, uround, ires, ierr)
      class(external_solver), intent(inout) :: self
      class(dae_problem), intent(inout) :: problem
      type(daskr_statistics), intent(inout) :: stats
      real(dp), intent(in) :: t
      real(dp), intent(inout) :: y(self%neq)
      real(dp), intent(inout) :: ydot(self%neq)
      real(dp), intent(inout) :: delta(self%neq)
      real(dp), intent(inout) :: wt(self%neq)
      real(dp), intent(inout) :: wk(self%neq)
      real(dp), intent(in) :: cj
      real(dp), intent(in) :: h
      real(dp), intent(in) :: uround
      integer, intent(inout) :: ires
      integer, intent(out) :: ierr

      integer :: nre

      stats%nje = stats%nje + 1
      call run_setup(self%neq, self%has_jacobian, self%solver, problem, t, y, ydot, &
                     delta, wt, cj, h, nre, ires, ierr)
      stats%nre = stats%nre + nre
   end subroutine external_solver_setup

   impure subroutine external_solver_solve(self, problem, stats, t, y, ydot, savr, x, &
                                           wt, cj, epslin, ires, ierr)
      class(external_solver), intent(inout) :: self
      class(dae_problem), intent(inout) :: problem
      type(daskr_statistics), intent(inout) :: stats
      real(dp), intent(in) :: t
      real(dp), intent(in) :: y(self%neq)
      real(dp), intent(in) :: ydot(self%neq)
      real(dp), intent(in) :: savr(self%neq)
      real(dp), intent(inout) :: x(self%neq)
      real(dp), intent(inout) :: wt(self%neq)
      real(dp), intent(in) :: cj
      real(dp), intent(in) :: epslin
      integer, intent(out) :: ires
      integer, intent(out) :: ierr

      integer :: nre

      call run_solve(self%neq, self%has_jacobian, self%solver, problem, t, y, ydot, x, &
                     wt, cj, nre, ires, ierr)
      stats%nre = stats%nre + nre
   end subroutine external_solver_solve

   impure subroutine external_solver_precondition(self, problem, t, y, ydot, savr, wk, &
                                                  cj, wt, r, epslin, ierr)
      class(external_solver), intent(inout) :: self
      class(dae_problem), intent(inout) :: problem
      real(dp), intent(in) :: t
      real(dp), intent(in) :: y(self%neq)
      real(dp), intent(in) :: ydot(self%neq)
      real(dp), intent(in) :: savr(self%neq)
      real(dp), intent(inout) :: wk(self%neq)
      real(dp), intent(in) :: cj
      real(dp), intent(inout) :: wt(self%neq)
      real(dp), intent(inout) :: r(self%neq)
      real(dp), intent(in) :: epslin
      integer, intent(out) :: ierr

      integer :: ires, nre

      call run_solve(self%neq, self%has_jacobian, self%solver, problem, t, y, ydot, r, &
                     wt, cj, nre, ires, ierr)
      if (ires /= 0) ierr = 1
   end subroutine external_solver_precondition

   impure subroutine run_setup(neq, has_jacobian, solver, problem, t, y, ydot, delta, &
                               wt, cj, h, nre, ires, ierr)
   !! Call `setup` of the solver. The arrays have the attribute `target` for the pointers
   !! of the [[newton_system]].
      integer, intent(in) :: neq
      logical, intent(in) :: has_jacobian
      class(base_linear_solver), intent(inout) :: solver
      class(dae_problem), intent(inout), target :: problem
      real(dp), intent(in) :: t
      real(dp), intent(in), target :: y(neq)
      real(dp), intent(in), target :: ydot(neq)
      real(dp), intent(in), target :: delta(neq)
      real(dp), intent(in), target :: wt(neq)
      real(dp), intent(in) :: cj
      real(dp), intent(in) :: h
      integer, intent(out) :: nre
      integer, intent(inout) :: ires
      integer, intent(out) :: ierr

      type(newton_system) :: system
      integer :: ires_user

      call open_system(system, problem, t, y, ydot, cj, wt)
      system%has_jacobian = has_jacobian
      system%h = h
      system%residual => delta
      call solver%setup(system, ierr)
      call close_system(system, nre, ires_user)
      call translate(ires_user, ires, ierr)
   end subroutine run_setup

   impure subroutine run_solve(neq, has_jacobian, solver, problem, t, y, ydot, b, wt, &
                               cj, nre, ires, ierr)
   !! Call `solve` of the solver (see [[run_setup]]).
      integer, intent(in) :: neq
      logical, intent(in) :: has_jacobian
      class(base_linear_solver), intent(inout) :: solver
      class(dae_problem), intent(inout), target :: problem
      real(dp), intent(in) :: t
      real(dp), intent(in), target :: y(neq)
      real(dp), intent(in), target :: ydot(neq)
      real(dp), intent(inout) :: b(neq)
      real(dp), intent(in), target :: wt(neq)
      real(dp), intent(in) :: cj
      integer, intent(out) :: nre
      integer, intent(out) :: ires
      integer, intent(out) :: ierr

      type(newton_system) :: system
      integer :: ires_user

      call open_system(system, problem, t, y, ydot, cj, wt)
      system%has_jacobian = has_jacobian
      call solver%solve(system, b, ierr)
      call close_system(system, nre, ires_user)
      ires = 0
      call translate(ires_user, ires, ierr)
   end subroutine run_solve

   pure subroutine translate(ires_user, ires, ierr)
   !! Error flags of DASKR for the `ierr` of a [[base_linear_solver]]: `ires` if a routine
   !! of the user failed or the integration must stop, `ierr` if the solver failed.
      integer, intent(in) :: ires_user
      integer, intent(inout) :: ires
      integer, intent(inout) :: ierr

      if (ierr == 0) return
      if (ires_user < 0) then
         ires = ires_user
         ierr = 0
      else if (ierr < 0) then
         ires = -2
         ierr = 0
      else
         ierr = 1
      end if
   end subroutine translate

end module daskr_external_solver
