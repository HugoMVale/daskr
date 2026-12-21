!-----------------------------------------------------------------------------------------
! Adapted from original Fortran code in `original/solver/ddaskr.f`
!-----------------------------------------------------------------------------------------

module daskr_problem
!! The procedures that the user supplies to the solver, and what the solver needs from
!! them.
!!
!! * The callbacks of the Fortran API: the abstract interfaces [[res_t]], [[jac_t]],
!!   [[psetup_t]], [[psolve_t]] and [[roots_t]], and the type [[daskr_callbacks]] that
!!   holds them. They receive `neq` and the user data as a `type(c_ptr)`, and report
!!   errors with `ierr`.
!! * The interfaces of the legacy driver [[ddaskr]] (`ddaskr_res_t`, ...), with the
!!   calling sequences of the original DASKR: `rpar` and `ipar` are the user parameter
!!   arrays, which the solver passes on without touching them. They disappear with the
!!   legacy driver.
!! * [[dae_problem]], the abstract type through which the solver calls the procedures of
!!   either API, and `callback_problem`, its extension for the Fortran API.

   use, intrinsic :: iso_c_binding, only: c_null_ptr, c_ptr
   use daskr_kinds, only: dp
   implicit none
   private

   public :: res_t, jac_t, psetup_t, psolve_t, roots_t, daskr_callbacks
   public :: ddaskr_res_t, ddaskr_jac_t, ddaskr_jack_t, ddaskr_psol_t, ddaskr_rt_t
   public :: dae_problem, callback_problem
   public :: dae_residual_t, dae_jacobian_t, dae_psetup_t, dae_psolve_t, dae_roots_t

   abstract interface

      subroutine res_t(neq, t, y, ydot, cj, delta, ierr, data)
      !! Residual \(G(t, y, \dot{y})\) of the system.
         import :: c_ptr, dp
         integer, intent(in) :: neq
            !! Problem size.
         real(dp), intent(in) :: t
            !! Independent variable.
         real(dp), intent(in) :: y(neq)
            !! Solution.
         real(dp), intent(in) :: ydot(neq)
            !! Derivative of the solution.
         real(dp), intent(in) :: cj
            !! Scalar of the iteration matrix (see [[jac_t]]); most residuals ignore it.
         real(dp), intent(out) :: delta(neq)
            !! Residual \(G(t, y, \dot{y})\).
         integer, intent(inout) :: ierr
            !! `0` on entry. Set it to a positive value if `y` is illegal: the solver
            !! tries a smaller step; to a negative value to stop the integration.
         type(c_ptr), value :: data
            !! User data ([[daskr_callbacks]]).
      end subroutine res_t

      subroutine jac_t(neq, t, y, ydot, cj, ldpd, pd, ierr, data)
      !! Iteration matrix
      !! \(\partial G/\partial y + c_j \partial G/\partial \dot{y}\) of the direct
      !! methods. Dense: `pd(i, j)` is the element \((i, j)\), and `ldpd = neq`.
      !! Banded, with half-bandwidths `ml` and `mu`: the element \((i, j)\) is
      !! `pd(i - j + ml + mu + 1, j)`, and `ldpd = 2*ml + mu + 1` (the band storage of
      !! LINPACK; the first `ml` rows are work space).
         import :: c_ptr, dp
         integer, intent(in) :: neq
            !! Problem size.
         real(dp), intent(in) :: t
            !! Independent variable.
         real(dp), intent(in) :: y(neq)
            !! Solution.
         real(dp), intent(in) :: ydot(neq)
            !! Derivative of the solution.
         real(dp), intent(in) :: cj
            !! Scalar of the iteration matrix.
         integer, intent(in) :: ldpd
            !! Leading dimension of `pd`.
         real(dp), intent(inout) :: pd(ldpd, neq)
            !! Iteration matrix; zero on entry.
         integer, intent(inout) :: ierr
            !! `0` on entry; as `ierr` of [[res_t]].
         type(c_ptr), value :: data
            !! User data ([[daskr_callbacks]]).
      end subroutine jac_t

      subroutine psetup_t(neq, t, y, ydot, savr, rwt, h, cj, ierr, data)
      !! Setup of the preconditioner of the Krylov method: evaluate and factorize an
      !! approximation of the iteration matrix (see [[jac_t]]).
         import :: c_ptr, dp
         integer, intent(in) :: neq
            !! Problem size.
         real(dp), intent(in) :: t
            !! Independent variable.
         real(dp), intent(in) :: y(neq)
            !! Solution.
         real(dp), intent(in) :: ydot(neq)
            !! Derivative of the solution.
         real(dp), intent(in) :: savr(neq)
            !! Residual \(G(t, y, \dot{y})\).
         real(dp), intent(in) :: rwt(neq)
            !! Reciprocal error weights.
         real(dp), intent(in) :: h
            !! Step size.
         real(dp), intent(in) :: cj
            !! Scalar of the iteration matrix.
         integer, intent(inout) :: ierr
            !! `0` on entry. Positive if the setup failed: the solver tries a smaller
            !! step; negative to stop the integration.
         type(c_ptr), value :: data
            !! User data ([[daskr_callbacks]]).
      end subroutine psetup_t

      subroutine psolve_t(neq, t, y, ydot, savr, rwt, cj, epslin, b, ierr, data)
      !! Solution of the preconditioner system \(P x = b\) of the Krylov method.
         import :: c_ptr, dp
         integer, intent(in) :: neq
            !! Problem size.
         real(dp), intent(in) :: t
            !! Independent variable.
         real(dp), intent(in) :: y(neq)
            !! Solution.
         real(dp), intent(in) :: ydot(neq)
            !! Derivative of the solution.
         real(dp), intent(in) :: savr(neq)
            !! Residual \(G(t, y, \dot{y})\).
         real(dp), intent(in) :: rwt(neq)
            !! Reciprocal error weights.
         real(dp), intent(in) :: cj
            !! Scalar of the iteration matrix.
         real(dp), intent(in) :: epslin
            !! Tolerance, if the system is solved by an iteration.
         real(dp), intent(inout) :: b(neq)
            !! Right-hand side \(b\) on entry, solution \(x\) on return.
         integer, intent(inout) :: ierr
            !! `0` on entry. Positive if the solution failed and a new setup could help;
            !! negative to stop the integration.
         type(c_ptr), value :: data
            !! User data ([[daskr_callbacks]]).
      end subroutine psolve_t

      subroutine roots_t(neq, t, y, ydot, nroots, rval, data)
      !! Root functions \(R(t, y, \dot{y})\), whose zeros the solver locates.
         import :: c_ptr, dp
         integer, intent(in) :: neq
            !! Problem size.
         real(dp), intent(in) :: t
            !! Independent variable.
         real(dp), intent(in) :: y(neq)
            !! Solution.
         real(dp), intent(in) :: ydot(neq)
            !! Derivative of the solution.
         integer, intent(in) :: nroots
            !! Number of root functions.
         real(dp), intent(out) :: rval(nroots)
            !! Values of the root functions.
         type(c_ptr), value :: data
            !! User data ([[daskr_callbacks]]).
      end subroutine roots_t

   end interface

   type :: daskr_callbacks
   !! The procedures of the problem, and the data that the solver passes to them.
      procedure(res_t), pointer, nopass :: res => null()
         !! Residual; required.
      procedure(jac_t), pointer, nopass :: jac => null()
         !! Iteration matrix of the direct methods; optional: if it is not associated,
         !! the solver approximates the matrix by finite differences.
      procedure(psetup_t), pointer, nopass :: psetup => null()
         !! Setup of the preconditioner of the Krylov method; optional: not needed if
         !! `psolve` needs no setup.
      procedure(psolve_t), pointer, nopass :: psolve => null()
         !! Preconditioner solve of the Krylov method; optional: without it, the Krylov
         !! method is not preconditioned.
      procedure(roots_t), pointer, nopass :: roots => null()
         !! Root functions; required if there are any.
      type(c_ptr) :: data = c_null_ptr
         !! User data, passed to all the procedures.
   end type daskr_callbacks

   abstract interface

      subroutine ddaskr_res_t(t, y, ydot, cj, delta, ires, rpar, ipar)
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
      end subroutine ddaskr_res_t

      subroutine ddaskr_jac_t(t, y, ydot, pd, cj, rpar, ipar)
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
      end subroutine ddaskr_jac_t

      subroutine ddaskr_jack_t(res, ires, neq, t, y, ydot, rewt, savr, wk, h, cj, rwp, &
                               iwp, ierr, rpar, ipar)
      !! Preconditioner setup, for the Krylov methods.
         import :: dp, ddaskr_res_t
         procedure(ddaskr_res_t) :: res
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
      end subroutine ddaskr_jack_t

      subroutine ddaskr_psol_t(neq, t, y, ydot, savr, wk, cj, wght, rwp, iwp, b, epslin, &
                               ierr, rpar, ipar)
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
      end subroutine ddaskr_psol_t

      subroutine ddaskr_rt_t(neq, t, y, ydot, nrt, rval, rpar, ipar)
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
      end subroutine ddaskr_rt_t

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
      procedure(dae_residual_t), deferred :: residual
      procedure(dae_jacobian_t), deferred :: jacobian
      procedure(dae_psetup_t), deferred :: psetup
      procedure(dae_psolve_t), deferred :: psolve
      procedure(dae_roots_t), deferred :: roots
   end type dae_problem

   type, extends(dae_problem) :: callback_problem
   !! [[dae_problem]] with the callbacks of the Fortran API. The values of `ierr` of the
   !! callbacks become the error flags of DASKR: positive is `ires = -1` (residual,
   !! Jacobian) or `ierr > 0` (preconditioner setup); negative is `ires = -2`.
      type(daskr_callbacks) :: callbacks
         !! The callbacks.
      integer :: ldpd = 0
         !! Leading dimension of the matrix of `jac`: `neq` (dense) or `2*ml + mu + 1`
         !! (banded).
   contains
      procedure :: residual => callback_residual
      procedure :: jacobian => callback_jacobian
      procedure :: psetup => callback_psetup
      procedure :: psolve => callback_psolve
      procedure :: roots => callback_roots
   end type callback_problem

   abstract interface

      subroutine dae_residual_t(self, t, y, ydot, cj, delta, ires)
      !! Residual \(G(t, y, \dot{y})\), as `res` of [[ddaskr_res_t]].
         import :: dae_problem, dp
         class(dae_problem), intent(inout) :: self
         real(dp), intent(in) :: t
         real(dp), intent(in) :: y(self%neq)
         real(dp), intent(in) :: ydot(self%neq)
         real(dp), intent(in) :: cj
         real(dp), intent(out) :: delta(self%neq)
         integer, intent(inout) :: ires
      end subroutine dae_residual_t

      subroutine dae_jacobian_t(self, t, y, ydot, cj, npd, pd, ires)
      !! Iteration matrix of the direct methods, as `jac` of [[ddaskr_jac_t]]; `npd` is
      !! the length of `pd`. `ires` is `0` on entry; as for the residual, `-1` if `y` is
      !! illegal and `-2` to stop (the legacy driver leaves it at `0`).
         import :: dae_problem, dp
         class(dae_problem), intent(inout) :: self
         real(dp), intent(in) :: t
         real(dp), intent(in) :: y(self%neq)
         real(dp), intent(in) :: ydot(self%neq)
         real(dp), intent(in) :: cj
         integer, intent(in) :: npd
         real(dp), intent(inout) :: pd(npd)
         integer, intent(inout) :: ires
      end subroutine dae_jacobian_t

      subroutine dae_psetup_t(self, t, y, ydot, wt, savr, wk, h, cj, ires, ierr)
      !! Preconditioner setup of the Krylov method, as `jac` of [[ddaskr_jack_t]]. The data
      !! of the preconditioner belong to the problem.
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
      end subroutine dae_psetup_t

      subroutine dae_psolve_t(self, t, y, ydot, savr, wk, cj, wt, b, epslin, ierr)
      !! Preconditioner solve of the Krylov method, as `psol` of [[ddaskr_psol_t]].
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
      end subroutine dae_psolve_t

      subroutine dae_roots_t(self, t, y, ydot, rval)
      !! Root functions, as `rt` of [[ddaskr_rt_t]]; `rval` has the length `nrt`.
         import :: dae_problem, dp
         class(dae_problem), intent(inout) :: self
         real(dp), intent(in) :: t
         real(dp), intent(in) :: y(self%neq)
         real(dp), intent(in) :: ydot(self%neq)
         real(dp), intent(out) :: rval(self%nrt)
      end subroutine dae_roots_t

   end interface

contains

   subroutine callback_residual(self, t, y, ydot, cj, delta, ires)
      class(callback_problem), intent(inout) :: self
      real(dp), intent(in) :: t
      real(dp), intent(in) :: y(self%neq)
      real(dp), intent(in) :: ydot(self%neq)
      real(dp), intent(in) :: cj
      real(dp), intent(out) :: delta(self%neq)
      integer, intent(inout) :: ires

      integer :: ierr

      ierr = 0
      call self%callbacks%res(self%neq, t, y, ydot, cj, delta, ierr, self%callbacks%data)
      call set_ires(ierr, ires)
   end subroutine callback_residual

   subroutine callback_jacobian(self, t, y, ydot, cj, npd, pd, ires)
      class(callback_problem), intent(inout) :: self
      real(dp), intent(in) :: t
      real(dp), intent(in) :: y(self%neq)
      real(dp), intent(in) :: ydot(self%neq)
      real(dp), intent(in) :: cj
      integer, intent(in) :: npd
      real(dp), intent(inout) :: pd(npd)
      integer, intent(inout) :: ires

      integer :: ierr

      ierr = 0
      call self%callbacks%jac(self%neq, t, y, ydot, cj, self%ldpd, pd, ierr, &
                              self%callbacks%data)
      call set_ires(ierr, ires)
   end subroutine callback_jacobian

   subroutine callback_psetup(self, t, y, ydot, wt, savr, wk, h, cj, ires, ierr)
      class(callback_problem), intent(inout) :: self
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

      integer :: ierr_user

      if (.not. associated(self%callbacks%psetup)) return
      ierr_user = 0
      call self%callbacks%psetup(self%neq, t, y, ydot, savr, wt, h, cj, ierr_user, &
                                 self%callbacks%data)
      if (ierr_user > 0) then
         ierr = ierr_user
      else if (ierr_user < 0) then
         ires = -2
      end if
   end subroutine callback_psetup

   subroutine callback_psolve(self, t, y, ydot, savr, wk, cj, wt, b, epslin, ierr)
      class(callback_problem), intent(inout) :: self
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

      if (.not. associated(self%callbacks%psolve)) return
      call self%callbacks%psolve(self%neq, t, y, ydot, savr, wt, cj, epslin, b, ierr, &
                                 self%callbacks%data)
   end subroutine callback_psolve

   subroutine callback_roots(self, t, y, ydot, rval)
      class(callback_problem), intent(inout) :: self
      real(dp), intent(in) :: t
      real(dp), intent(in) :: y(self%neq)
      real(dp), intent(in) :: ydot(self%neq)
      real(dp), intent(out) :: rval(self%nrt)
      call self%callbacks%roots(self%neq, t, y, ydot, self%nrt, rval, self%callbacks%data)
   end subroutine callback_roots

   pure subroutine set_ires(ierr, ires)
   !! The error flag of DASKR for the `ierr` of a callback; unchanged if `ierr = 0`.
      integer, intent(in) :: ierr
      integer, intent(inout) :: ires
      if (ierr > 0) then
         ires = -1
      else if (ierr < 0) then
         ires = -2
      end if
   end subroutine set_ires

end module daskr_problem
