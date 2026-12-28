module daskr_problem
!! The procedures that the user supplies to the solver, and what the solver needs from
!! them.
!!
!! * The abstract interfaces of the procedures: [[res_t]] and [[roots_t]], which define the
!!   problem, and [[jac_t]], which the linear solvers for dense and banded matrices call.
!!   They receive `neq` and the user data as a `type(c_ptr)`, and report errors with `ierr`.
!! * [[dae_problem]], the abstract type through which the solver calls the procedures of
!!   the problem, with the error flags of DASKR, and `callback_problem`, its extension
!!   for the procedures of the Fortran API.

   use iso_c_binding, only: c_null_ptr, c_ptr
   use daskr_kinds, only: dp
   implicit none
   private

   public :: res_t, jac_t, roots_t
   public :: dae_problem, callback_problem
   public :: dae_residual_t, dae_roots_t

   abstract interface

      impure subroutine res_t(neq, t, y, ydot, cj, delta, ierr, data)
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
            !! Scalar of the iteration matrix (see [[jac_t]]), about `1/h`. Most residuals
            !! ignore it. It serves to rescale the constraints of a problem of index 2:
            !! `cj*g(y)` instead of `g(y)`. Then `jac` has the same factor. While the values
            !! of `DASKR_IC_Y` are calculated, `cj` is 0: use the factor 1.
         real(dp), intent(out) :: delta(neq)
            !! Residual \(G(t, y, \dot{y})\).
         integer, intent(inout) :: ierr
            !! `0` on entry. Set it to a positive value if `y` is illegal: the solver
            !! tries a smaller step; to a negative value to stop the integration.
         type(c_ptr), value :: data
            !! User data.
      end subroutine res_t

      impure subroutine jac_t(neq, t, y, ydot, cj, ldpd, pd, ierr, data)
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
            !! User data.
      end subroutine jac_t

      impure subroutine roots_t(neq, t, y, ydot, nroots, rval, ierr, data)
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
         integer, intent(inout) :: ierr
            !! `0` on entry. The step is already accepted, so the solver cannot try a
            !! smaller one: any other value stops the integration, a negative one with the
            !! status `DASKR_CALLBACK_STOP`, a positive one (the functions cannot be
            !! evaluated) with `DASKR_ROOTS_FAILED`, as a NaN in `rval`.
         type(c_ptr), value :: data
            !! User data.
      end subroutine roots_t

   end interface

   type, abstract :: dae_problem
   !! What the solver needs from the user's problem, whatever the form of the callbacks
   !! (`callback_problem` for the Fortran API; the tests have others). All arrays have
   !! the length `neq`, except where stated otherwise.
      integer :: neq = 0
         !! Problem size.
      integer :: nrt = 0
         !! Number of root functions.
      type(c_ptr) :: data = c_null_ptr
         !! User data, passed to all the procedures of the user.
   contains
      procedure(dae_residual_t), deferred :: residual
      procedure(dae_roots_t), deferred :: roots
   end type dae_problem

   type, extends(dae_problem) :: callback_problem
   !! [[dae_problem]] with the procedures of the Fortran API. The values of `ierr` of `res`
   !! become the error flags of DASKR: positive is `ires = -1`, negative is `ires = -2`.
      procedure(res_t), pointer, nopass :: res => null()
         !! Residual.
      procedure(roots_t), pointer, nopass :: root_functions => null()
         !! Root functions, if there are any.
   contains
      procedure :: residual => callback_problem_residual
      procedure :: roots => callback_problem_roots
   end type callback_problem

   abstract interface

      impure subroutine dae_residual_t(self, t, y, ydot, cj, delta, ires)
      !! Residual \(G(t, y, \dot{y})\). `ires` is `0` on entry; `-1` if `y` is illegal
      !! (the solver tries a smaller step), `-2` to stop the integration.
         import :: dae_problem, dp
         class(dae_problem), intent(inout) :: self
         real(dp), intent(in) :: t
         real(dp), intent(in) :: y(self%neq)
         real(dp), intent(in) :: ydot(self%neq)
         real(dp), intent(in) :: cj
         real(dp), intent(out) :: delta(self%neq)
         integer, intent(inout) :: ires
      end subroutine dae_residual_t

      impure subroutine dae_roots_t(self, t, y, ydot, rval, ierr)
      !! Root functions; `rval` has the length `nrt`. `ierr` as in [[roots_t]].
         import :: dae_problem, dp
         class(dae_problem), intent(inout) :: self
         real(dp), intent(in) :: t
         real(dp), intent(in) :: y(self%neq)
         real(dp), intent(in) :: ydot(self%neq)
         real(dp), intent(out) :: rval(self%nrt)
         integer, intent(inout) :: ierr
      end subroutine dae_roots_t

   end interface

contains

   impure subroutine callback_problem_residual(self, t, y, ydot, cj, delta, ires)
      class(callback_problem), intent(inout) :: self
      real(dp), intent(in) :: t
      real(dp), intent(in) :: y(self%neq)
      real(dp), intent(in) :: ydot(self%neq)
      real(dp), intent(in) :: cj
      real(dp), intent(out) :: delta(self%neq)
      integer, intent(inout) :: ires

      integer :: ierr

      ierr = 0
      call self%res(self%neq, t, y, ydot, cj, delta, ierr, self%data)
      if (ierr > 0) then
         ires = -1
      else if (ierr < 0) then
         ires = -2
      end if
   end subroutine callback_problem_residual

   impure subroutine callback_problem_roots(self, t, y, ydot, rval, ierr)
      class(callback_problem), intent(inout) :: self
      real(dp), intent(in) :: t
      real(dp), intent(in) :: y(self%neq)
      real(dp), intent(in) :: ydot(self%neq)
      real(dp), intent(out) :: rval(self%nrt)
      integer, intent(inout) :: ierr
      call self%root_functions(self%neq, t, y, ydot, self%nrt, rval, ierr, self%data)
   end subroutine callback_problem_roots

end module daskr_problem
