!-----------------------------------------------------------------------------------------
! Adapted from original Fortran code in `original/solver/ddaskr.f`
!-----------------------------------------------------------------------------------------

module daskr_problem
!! Abstract interfaces of the procedures that the user supplies to the solver.
!!
!! They have the calling sequences of the original DASKR: `rpar` and `ipar` are the
!! user parameter arrays, which the solver passes on without touching them.

   use daskr_kinds, only: dp
   implicit none
   private

   public :: res_t, jac_t, jack_t, psol_t, rt_t
   public :: dae_problem
   public :: residual_t, jacobian_t, psetup_t, psolve_t, roots_t

   abstract interface

      subroutine res_t(t, y, ydot, cj, delta, ires, rpar, ipar)
      !! Residual function \(G(t, y, \dot{y})\) of the system.
         import :: dp
         real(dp), intent(in) :: t
            !! Independent variable.
         real(dp), intent(in) :: y(*)
            !! Solution vector.
         real(dp), intent(in) :: ydot(*)
            !! Derivative of the solution vector.
         real(dp), intent(in) :: cj
            !! Scalar in the iteration matrix.
         real(dp), intent(out) :: delta(*)
            !! Residual `G(t, y, ydot)`.
         integer, intent(inout) :: ires
            !! Error flag: `0` on input; `-1` if `y` is illegal; `-2` to stop.
         real(dp), intent(inout) :: rpar(*)
            !! User real parameters.
         integer, intent(inout) :: ipar(*)
            !! User integer parameters.
      end subroutine res_t

      subroutine jac_t(t, y, ydot, pd, cj, rpar, ipar)
      !! Jacobian \(\partial G/\partial y + c_j \partial G/\partial \dot{y}\) of the
      !! system, for the direct methods (dense or banded).
         import :: dp
         real(dp), intent(in) :: t
            !! Independent variable.
         real(dp), intent(in) :: y(*)
            !! Solution vector.
         real(dp), intent(in) :: ydot(*)
            !! Derivative of the solution vector.
         real(dp), intent(inout) :: pd(*)
            !! Iteration matrix, in dense or banded storage.
         real(dp), intent(in) :: cj
            !! Scalar in the iteration matrix.
         real(dp), intent(inout) :: rpar(*)
            !! User real parameters.
         integer, intent(inout) :: ipar(*)
            !! User integer parameters.
      end subroutine jac_t

      subroutine jack_t(res, ires, neq, t, y, ydot, rewt, savr, wk, h, cj, rwp, iwp, &
                        ierr, rpar, ipar)
      !! Preconditioner setup, for the Krylov methods.
         import :: dp, res_t
         procedure(res_t) :: res
            !! Residual function.
         integer, intent(inout) :: ires
            !! Error flag of `res`.
         integer, intent(in) :: neq
            !! Problem size.
         real(dp), intent(in) :: t
            !! Independent variable.
         real(dp), intent(inout) :: y(*)
            !! Solution vector.
         real(dp), intent(inout) :: ydot(*)
            !! Derivative of the solution vector.
         real(dp), intent(in) :: rewt(*)
            !! Reciprocal error weights.
         real(dp), intent(inout) :: savr(*)
            !! Current residual `G(t, y, ydot)`.
         real(dp), intent(inout) :: wk(*) !(neq)
            !! Work array of length `neq`.
         real(dp), intent(in) :: h
            !! Current step size.
         real(dp), intent(in) :: cj
            !! Scalar in the iteration matrix.
         real(dp), intent(inout) :: rwp(*)
            !! Real workspace of the preconditioner.
         integer, intent(inout) :: iwp(*)
            !! Integer workspace of the preconditioner.
         integer, intent(inout) :: ierr
            !! Error flag: `0` on success.
         real(dp), intent(inout) :: rpar(*)
            !! User real parameters.
         integer, intent(inout) :: ipar(*)
            !! User integer parameters.
      end subroutine jack_t

      subroutine psol_t(neq, t, y, ydot, savr, wk, cj, wght, rwp, iwp, b, epslin, ierr, &
                        rpar, ipar)
      !! Solution of the preconditioned linear system, for the Krylov methods.
         import :: dp
         integer, intent(in) :: neq
            !! Problem size.
         real(dp), intent(in) :: t
            !! Independent variable.
         real(dp), intent(in) :: y(*)
            !! Solution vector.
         real(dp), intent(in) :: ydot(*)
            !! Derivative of the solution vector.
         real(dp), intent(in) :: savr(*)
            !! Current residual `G(t, y, ydot)`.
         real(dp), intent(inout) :: wk(*)
            !! Work array of length `neq`.
         real(dp), intent(in) :: cj
            !! Scalar in the iteration matrix.
         real(dp), intent(in) :: wght(*)
            !! Error weights.
         real(dp), intent(inout) :: rwp(*)
            !! Real workspace of the preconditioner.
         integer, intent(inout) :: iwp(*)
            !! Integer workspace of the preconditioner.
         real(dp), intent(inout) :: b(*)
            !! Right-hand side on input, solution on output.
         real(dp), intent(in) :: epslin
            !! Tolerance for an iterative solution of the preconditioner system.
         integer, intent(inout) :: ierr
            !! Error flag: `0` on success.
         real(dp), intent(inout) :: rpar(*)
            !! User real parameters.
         integer, intent(inout) :: ipar(*)
            !! User integer parameters.
      end subroutine psol_t

      subroutine rt_t(neq, t, y, ydot, nrt, rval, rpar, ipar)
      !! Vector of root functions \(R(t, y, \dot{y})\), whose zeros are located during the
      !! integration.
         import :: dp
         integer, intent(in) :: neq
            !! Problem size.
         real(dp), intent(in) :: t
            !! Independent variable.
         real(dp), intent(in) :: y(*)
            !! Solution vector.
         real(dp), intent(in) :: ydot(*)
            !! Derivative of the solution vector.
         integer, intent(in) :: nrt
            !! Number of root functions.
         real(dp), intent(out) :: rval(*)
            !! Values of the root functions, `rval(1:nrt)`.
         real(dp), intent(inout) :: rpar(*)
            !! User real parameters.
         integer, intent(inout) :: ipar(*)
            !! User integer parameters.
      end subroutine rt_t

   end interface

   type, abstract :: dae_problem
   !! What the solver needs from the user's problem, whatever the form of the callbacks:
   !! the legacy driver and the Fortran API extend this type. All arrays have the length
   !! `neq`, except where stated otherwise.
      integer :: neq = 0
         !! Problem size.
      integer :: nrt = 0
         !! Number of root functions.
   contains
      procedure(residual_t), deferred :: residual
      procedure(jacobian_t), deferred :: jacobian
      procedure(psetup_t), deferred :: psetup
      procedure(psolve_t), deferred :: psolve
      procedure(roots_t), deferred :: roots
   end type dae_problem

   abstract interface

      subroutine residual_t(self, t, y, ydot, cj, delta, ires)
      !! Residual \(G(t, y, \dot{y})\), as `res` of [[res_t]].
         import :: dae_problem, dp
         class(dae_problem), intent(inout) :: self
         real(dp), intent(in) :: t
         real(dp), intent(in) :: y(self%neq)
         real(dp), intent(in) :: ydot(self%neq)
         real(dp), intent(in) :: cj
         real(dp), intent(out) :: delta(self%neq)
         integer, intent(inout) :: ires
      end subroutine residual_t

      subroutine jacobian_t(self, t, y, ydot, cj, npd, pd)
      !! Iteration matrix of the direct methods, as `jac` of [[jac_t]]; `npd` is the
      !! length of `pd`.
         import :: dae_problem, dp
         class(dae_problem), intent(inout) :: self
         real(dp), intent(in) :: t
         real(dp), intent(in) :: y(self%neq)
         real(dp), intent(in) :: ydot(self%neq)
         real(dp), intent(in) :: cj
         integer, intent(in) :: npd
         real(dp), intent(inout) :: pd(npd)
      end subroutine jacobian_t

      subroutine psetup_t(self, t, y, ydot, wt, savr, wk, h, cj, ires, ierr)
      !! Preconditioner setup of the Krylov method, as `jac` of [[jack_t]]. The data of
      !! the preconditioner belong to the problem.
         import :: dae_problem, dp
         class(dae_problem), intent(inout) :: self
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
      end subroutine psetup_t

      subroutine psolve_t(self, t, y, ydot, savr, wk, cj, wt, b, epslin, ierr)
      !! Preconditioner solve of the Krylov method, as `psol` of [[psol_t]].
         import :: dae_problem, dp
         class(dae_problem), intent(inout) :: self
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
      end subroutine psolve_t

      subroutine roots_t(self, t, y, ydot, rval)
      !! Root functions, as `rt` of [[rt_t]]; `rval` has the length `nrt`.
         import :: dae_problem, dp
         class(dae_problem), intent(inout) :: self
         real(dp), intent(in) :: t
         real(dp), intent(in) :: y(self%neq)
         real(dp), intent(in) :: ydot(self%neq)
         real(dp), intent(out) :: rval(self%nrt)
      end subroutine roots_t

   end interface

end module daskr_problem
