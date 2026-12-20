!-----------------------------------------------------------------------------------------
! Adapted from original Fortran code in `original/solver/ddaskr.f`
!-----------------------------------------------------------------------------------------

subroutine ddasic( &
   x, y, ydot, neq, icopt, id, res, jac, psol, h, tscale, wt, nic, idid, rpar, ipar, &
   phi, savr, delta, e, yic, ypic, pwk, wm, iwm, uround, epli, sqrtn, rsqrtn, &
   epconi, stptol, jflg, icnflg, icnstr, nlsic)
!! This is a driver routine to compute consistent initial values for `y` and `ydot`. There
!! are two different options. Denoting the differential variables in `y` by \(y_d\), and
!! the
!! algebraic variables by \(y_a\), the problem solved is either:
!!
!! 1. Given \(y_d\), calculate \(y_a\) and \(\dot{y}_d\), or
!! 2. Given \(\dot{y}\), calculate \(y\).
!!
!! In either case, initial values for the given components are input, and initial guesses
!! for the unknown components must also be provided as input.
!!
!! The external routine `nlsic` solves the resulting nonlinear system.

   use daskr_kinds, only: dp, zero, one
   use daskr_blas_interfaces, only: dcopy
   use daskr, only: res_t, psol_t
   implicit none

   real(dp), intent(inout) :: x
      !! Independent variable.
   real(dp), intent(inout) :: y(*)
      !! Solution vector at `x`.
   real(dp), intent(inout) :: ydot(*)
      !! Derivative of the solution vector.
   integer, intent(in) :: neq
      !! Number of equations to be integrated.
   integer, intent(in) :: icopt
      !! Flag indicating the initial condition option chosen: `1` for option 1 above, `2`
      !! for option 2.
   integer, intent(in) :: id(*)
      !! Array of dimension `neq`, which must be initialized if option 1 is chosen:
      !! `id(i) = +1` if \(y_i\) is a differential variable, and `id(i) = -1` if \(y_i\)
      !! is
      !! an algebraic variable.
   procedure(res_t) :: res
      !! User-defined residuals routine.
   external :: jac
      !! User-defined routine to update Jacobian or preconditioner information in the
      !! nonlinear solver (optional).
   procedure(psol_t) :: psol
      !! User-defined routine to solve a linear system using preconditioning.
   real(dp), intent(inout) :: h
      !! Scaling factor in the iteration matrix. It may be reduced to achieve convergence.
   real(dp), intent(in) :: tscale
      !! Scale factor in `t`, used for stopping tests if nonzero.
   real(dp), intent(in) :: wt(*)
      !! Vector of weights for the error criterion.
   integer, intent(in) :: nic
      !! Input number of initial condition calculation call (`1` or `2`).
   integer, intent(out) :: idid
      !! Completion code.
   real(dp), intent(inout) :: rpar(*)
      !! User real workspace.
   integer, intent(inout) :: ipar(*)
      !! User integer workspace.
   real(dp), intent(inout) :: phi(neq, *)
      !! Work space of length at least `2*neq`.
   real(dp), intent(inout) :: savr(*)
      !! Work vector of length `neq`.
   real(dp), intent(inout) :: delta(*)
      !! Work vector of length `neq`.
   real(dp), intent(inout) :: e(*)
      !! Work vector of length `neq`.
   real(dp), intent(inout) :: yic(*)
      !! Work vector of length `neq`.
   real(dp), intent(inout) :: ypic(*)
      !! Work vector of length `neq`.
   real(dp), intent(inout) :: pwk(*)
      !! Work vector of length `neq`.
   real(dp), intent(inout) :: wm(*)
      !! Real array storing information required by the linear solver.
   integer, intent(inout) :: iwm(*)
      !! Integer array storing information required by the linear solver.
   real(dp), intent(in) :: uround
      !! Unit roundoff.
   real(dp), intent(in) :: epli
      !! Convergence test constant for the iterative solution of linear systems.
   real(dp), intent(in) :: sqrtn
      !! Square root of `neq`.
   real(dp), intent(in) :: rsqrtn
      !! Reciprocal of the square root of `neq`.
   real(dp), intent(in) :: epconi
      !! Test constant for the convergence of the Newton iteration.
   real(dp), intent(in) :: stptol
      !! Minimum scaled step in the linesearch algorithm.
   integer, intent(in) :: jflg
      !! Flag indicating whether a `jac` routine is supplied by the user.
   integer, intent(in) :: icnflg
      !! Flag showing whether constraints on `y` are to apply.
   integer, intent(in) :: icnstr(*)
      !! Integer array of length `neq` with constraint types.
   external :: nlsic
      !! Nonlinear solver of the initial condition problem.

   ! Factor by which H is reduced on retry of Newton solve.
   real(dp), parameter :: rhcut = 0.1_dp
   ! Maximum convergence rate for which Newton iteration is considered converging.
   real(dp), parameter :: ratemx = 0.8_dp

   integer, parameter :: lcfn = 15
   integer, parameter :: lmxnh = 34

   integer :: iernls, jskip, mxnh, nh
   real(dp) :: cj

   ! BLOCK 1.
   ! Initializations.
   ! JSKIP is a flag set to 1 when NIC = 2 and NH = 1, to signal that the initial call to
   ! the JAC routine is to be skipped then.
   ! Save Y and YDOT in PHI. Initialize IDID, NH, and CJ.

   mxnh = iwm(lmxnh)
   idid = 1
   nh = 1
   jskip = 0
   if (nic == 2) jskip = 1
   call dcopy(neq, y, 1, phi(1, 1), 1)
   call dcopy(neq, ydot, 1, phi(1, 2), 1)

   if (icopt == 2) then
      cj = zero
   else
      cj = one/h
   end if

   ! BLOCK 2
   ! Call the nonlinear system solver to obtain consistent initial values for Y and YDOT.
   do

      call nlsic(x, y, ydot, neq, icopt, id, res, jac, psol, h, tscale, wt, &
                 jskip, rpar, ipar, savr, delta, e, yic, ypic, pwk, wm, iwm, cj, uround, &
                 epli, sqrtn, rsqrtn, epconi, ratemx, stptol, jflg, icnflg, icnstr, &
                 iernls)

      if (iernls == 0) return

      ! BLOCK 3
      ! The nonlinear solver was unsuccessful. Increment NCFN.
      ! Return with IDID = -12 if either
      !   IERNLS = -1: error is considered unrecoverable,
      !   ICOPT = 2: we are doing initialization problem type 2, or
      !   NH = MXNH: the maximum number of H values has been tried.
      ! Otherwise (problem 1 with IERNLS >= 1), reduce H and try again.
      ! If IERNLS > 1, restore Y and YDOT to their original values.

      iwm(lcfn) = iwm(lcfn) + 1
      jskip = 0

      if (iernls == -1 .or. icopt == 2 .or. nh == mxnh) then
         idid = -12
         return
      end if

      nh = nh + 1
      h = h*rhcut
      cj = one/h

      if (iernls /= 1) then
         call dcopy(neq, phi(1, 1), 1, y, 1)
         call dcopy(neq, phi(1, 2), 1, ydot, 1)
      end if

   end do

end subroutine ddasic

pure subroutine dyypnw(neq, y, ydot, cj, rl, p, icopt, id, ynew, ydotnew)
!! This routine calculates the new `(y, ydot)` pair needed in the linesearch algorithm
!! based on the current lambda value. It is called by [[dlinsk]] and [[dlinsd]]. Based on
!! the `icopt` and `id` values, the corresponding entry in `y` or `ydot` is updated.

   use daskr_kinds, only: dp
   implicit none

   integer, intent(in) :: neq
      !! Problem size.
   real(dp), intent(in) :: y(neq)
      !! Current solution vector.
   real(dp), intent(in) :: ydot(neq)
      !! Current derivative vector.
   real(dp), intent(in) :: cj
      !! Scalar used in forming the system Jacobian.
   real(dp), intent(in) :: rl
      !! Current lambda value.
   real(dp), intent(in) :: p(neq)
      !! Current approximate Newton step.
   integer, intent(in) :: icopt
      !! Initial condition option chosen (`1` or `2`).
   integer, intent(in) :: id(neq)
      !! Array of differential (`+1`) and algebraic (`-1`) variables, used if `icopt = 1`.
   real(dp), intent(out) :: ynew(neq)
      !! Updated `y` vector.
   real(dp), intent(out) :: ydotnew(neq)
      !! Updated `ydot` vector.

   integer :: i

   if (icopt == 1) then
      do i = 1, neq
         if (id(i) < 0) then
            ynew(i) = y(i) - rl*p(i)
            ydotnew(i) = ydot(i)
         else
            ynew(i) = y(i)
            ydotnew(i) = ydot(i) - rl*cj*p(i)
         end if
      end do
   else
      do i = 1, neq
         ynew(i) = y(i) - rl*p(i)
         ydotnew(i) = ydot(i)
      end do
   end if

end subroutine dyypnw
