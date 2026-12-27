module daskr_linear_solver
!! What the Newton iterations call to solve their linear systems: [[linear_solver]], which
!! holds the [[base_linear_solver]] in use, presents the current point to it as a
!! [[newton_system]], translates its error flags to those of DASKR, and counts.

   use daskr_kinds, only: dp, one, zero
   use daskr_krylov, only: release_linear_solver
   use daskr_problem, only: dae_problem
   use daskr_solver_types, only: base_linear_solver, close_system, newton_system, &
      open_system
   use daskr_stats, only: daskr_statistics
   use daskr_status_codes, only: DASKR_ILLEGAL_KRYLOV_TOLERANCE
   implicit none
   private

   public :: linear_solver

   type :: linear_solver
      !! Linear solver of the Newton iterations, for the systems with the iteration
      !! matrix `dG/dy + cj*dG/dydot`.
      integer :: neq = 0
         !! Size of the problem.
      logical :: iterative = .false.
         !! `.true.` for an iterative method, such as a Krylov method.
      logical :: has_setup = .true.
         !! `.true.` if `setup` must be called before `solve`: not for a Krylov method
         !! whose preconditioner has no setup (`info(15) = 0`).
      real(dp) :: cj_setup = zero
         !! Value of `cj` at the last call of `setup` (`cjold` in DASKR). Set by the
         !! caller.
      class(base_linear_solver), allocatable :: solver
         !! The solver in use.
   contains
      procedure :: init => linear_solver_init
      procedure :: setup => linear_solver_setup
      procedure :: solve => linear_solver_solve
      procedure :: precondition => linear_solver_precondition
      final :: linear_solver_final
   end type linear_solver

contains

   impure subroutine linear_solver_init(self, neq, solver, ierr)
   !! Copy `solver` and initialize the copy.
      class(linear_solver), intent(inout) :: self
      integer, intent(in) :: neq
      class(base_linear_solver), intent(in) :: solver
      integer, intent(out) :: ierr
         !! `0`: success; positive: out of memory; negative: illegal solver. After an error
         !! there is no copy.

      call release_linear_solver(self%solver)
      self%neq = neq
      self%cj_setup = zero
      call solver%clone(self%solver, ierr)
      if (ierr /= 0) then
         ierr = 1
         return
      end if
      call self%solver%initialize(neq, ierr)
      self%iterative = self%solver%iterative
      self%has_setup = self%solver%has_setup
      if (ierr == 0 .and. self%iterative) then
         if (.not. (self%solver%tolerance > zero .and. self%solver%tolerance < one)) then
            ierr = -DASKR_ILLEGAL_KRYLOV_TOLERANCE
         end if
      end if
      if (ierr /= 0) call release_linear_solver(self%solver)
   end subroutine linear_solver_init

   impure subroutine linear_solver_final(self)
   !! Release the solver (see [[release_linear_solver]]).
      type(linear_solver), intent(inout) :: self

      call release_linear_solver(self%solver)
   end subroutine linear_solver_final

   impure subroutine linear_solver_setup(self, problem, stats, t, y, ydot, delta, wt, cj, &
                                         h, ires, ierr)
   !! Update the solver for the iteration matrix at `(t, y, ydot)`. Counts one evaluation of
   !! the matrix (`stats%nje`), and the residuals that the solver evaluates.
      class(linear_solver), intent(inout) :: self
      class(dae_problem), intent(inout), target :: problem
      type(daskr_statistics), intent(inout) :: stats
      real(dp), intent(in) :: t
      real(dp), intent(in), target :: y(self%neq)
      real(dp), intent(in), target :: ydot(self%neq)
      real(dp), intent(in), target :: delta(self%neq)
         !! Residual at `(t, y, ydot)`.
      real(dp), intent(in), target :: wt(self%neq)
         !! Error weights.
      real(dp), intent(in) :: cj
      real(dp), intent(in) :: h
      integer, intent(inout) :: ires
         !! Error flag of the procedures of the user: negative if one failed, or if the
         !! integration must stop.
      integer, intent(out) :: ierr
         !! `0`: success; `1`: the matrix is singular, or the setup failed.

      type(newton_system) :: system
      integer :: ires_user, nre, nre_precond

      call open_system(system, problem, self%neq, t, y, ydot, cj, wt)
      system%h = h
      system%residual => delta
      call self%solver%setup(system, ierr)
      call close_system(system, nre, nre_precond, ires_user)
      stats%nje = stats%nje + 1
      stats%nre = stats%nre + nre
      stats%nre_precond = stats%nre_precond + nre_precond
      call translate(ires_user, ires, ierr)
      if (ierr < 0) then
         ires = -2
         ierr = 0
      end if
   end subroutine linear_solver_setup

   impure subroutine linear_solver_solve(self, problem, stats, t, y, ydot, savr, x, wt, &
                                         cj, epslin, ires, ierr)
   !! Solve the linear system of a Newton iteration. Counts the linear iterations, the calls
   !! of the preconditioner, the failures of an iterative method, and the residuals that the
   !! solver evaluates.
      class(linear_solver), intent(inout) :: self
      class(dae_problem), intent(inout), target :: problem
      type(daskr_statistics), intent(inout) :: stats
      real(dp), intent(in) :: t
      real(dp), intent(in), target :: y(self%neq)
      real(dp), intent(in), target :: ydot(self%neq)
      real(dp), intent(in), target :: savr(self%neq)
         !! Residual at `(t, y, ydot)`; only for an iterative method.
      real(dp), intent(inout) :: x(self%neq)
         !! On entry, the residual; on exit, the Newton step.
      real(dp), intent(inout), target :: wt(self%neq)
         !! Error weights. The Krylov method scales them during the call.
      real(dp), intent(in) :: cj
      real(dp), intent(in) :: epslin
         !! Tolerance of an iterative method.
      integer, intent(out) :: ires
         !! Error flag of the procedures of the user: negative if one failed, or if a direct
         !! method stops the integration.
      integer, intent(out) :: ierr
         !! `0`: success; `1`: recoverable failure; `-1`: an iterative method stops the
         !! integration.

      type(newton_system) :: system
      integer :: ires_user, nre, nre_precond

      call open_system(system, problem, self%neq, t, y, ydot, cj, wt)
      if (self%iterative) then
         system%residual => savr
         system%tolerance = epslin
      end if
      call self%solver%solve(system, x, ierr)
      call close_system(system, nre, nre_precond, ires_user)
      stats%nre = stats%nre + nre
      stats%nre_precond = stats%nre_precond + nre_precond
      stats%nli = stats%nli + system%iterations
      stats%nps = stats%nps + system%preconditioner_solves
      if (self%iterative .and. ierr /= 0) stats%ncfl = stats%ncfl + 1
      ires = 0
      call translate(ires_user, ires, ierr)
      if (ierr < 0 .and. .not. self%iterative) then
         ires = -2
         ierr = 0
      end if
   end subroutine linear_solver_solve

   impure subroutine linear_solver_precondition(self, problem, stats, t, y, ydot, savr, &
                                                cj, wt, r, epslin, ires, ierr)
   !! Apply the inverse of the iteration matrix (direct method) or of the left
   !! preconditioner (Krylov method) to `r`. Used by the line search of the initial
   !! condition calculation. Counts the residuals and the iterations of the linear solver;
   !! the caller counts the call of the preconditioner (`stats%nps`).
      class(linear_solver), intent(inout) :: self
      class(dae_problem), intent(inout), target :: problem
      type(daskr_statistics), intent(inout) :: stats
      real(dp), intent(in) :: t
      real(dp), intent(in), target :: y(self%neq)
      real(dp), intent(in), target :: ydot(self%neq)
      real(dp), intent(in), target :: savr(self%neq)
         !! Residual at `(t, y, ydot)`; only for an iterative method.
      real(dp), intent(in) :: cj
      real(dp), intent(inout), target :: wt(self%neq)
         !! Error weights. The Krylov method scales them during the call.
      real(dp), intent(inout) :: r(self%neq)
         !! On entry, the vector; on exit, the result.
      real(dp), intent(in) :: epslin
      integer, intent(inout) :: ires
         !! Error flag of the procedures of the user: negative if one failed.
      integer, intent(out) :: ierr
         !! `0`: success; `1`: recoverable failure; `-1`: stop the integration.

      type(newton_system) :: system
      integer :: ires_user, nre, nre_precond

      call open_system(system, problem, self%neq, t, y, ydot, cj, wt)
      if (self%iterative) then
         system%residual => savr
         system%tolerance = epslin
      end if
      call self%solver%precondition(system, r, ierr)
      call close_system(system, nre, nre_precond, ires_user)
      stats%nre = stats%nre + nre
      stats%nre_precond = stats%nre_precond + nre_precond
      stats%nli = stats%nli + system%iterations
      call translate(ires_user, ires, ierr)
   end subroutine linear_solver_precondition

   pure subroutine translate(ires_user, ires, ierr)
   !! Error flags of DASKR for the `ierr` of a [[base_linear_solver]]: `ires` if a routine
   !! of the user failed, else `ierr`, which becomes `1` or `-1`.
      integer, intent(in) :: ires_user
      integer, intent(inout) :: ires
      integer, intent(inout) :: ierr

      if (ierr == 0) return
      if (ires_user < 0) then
         ires = ires_user
         ierr = 0
      else
         ierr = sign(1, ierr)
      end if
   end subroutine translate

end module daskr_linear_solver
