!-----------------------------------------------------------------------------------------
! Adapted from original Fortran code in `original/solver/ddaskr.f`
!-----------------------------------------------------------------------------------------

module daskr_initial
!! Calculation of consistent initial conditions.

   use daskr_kinds, only: dp, zero, one
   use daskr_blas_interfaces, only: dcopy, dscal
   use daskr_problem, only: jac_t, jack_t, psol_t, res_t
   use daskr_workspace, only: iwloc_kprint, iwloc_liwp, iwloc_lrwp, iwloc_lsoff, &
          iwloc_mxnh, iwloc_mxnit, iwloc_mxnj, iwloc_ncfn, iwloc_nje, iwloc_nni, &
          iwloc_nps, iwloc_nre
   use daskr_norms, only: dcnstr, ddwnrm
   use daskr_linear_solver, only: dmatd, dslvd
   use daskr_krylov, only: dslvk
   use daskr_messages, only: xerrwd
   implicit none
   private

   public :: ddasic, dyypnw, ddasid, dnsid, dlinsd, dfnrmd, ddasik, dnsik, dlinsk, dfnrmk

contains

   subroutine ddasic( &
      x, y, ydot, neq, icopt, id, res, jac, psol, h, tscale, wt, nic, idid, rpar, ipar, &
      phi, savr, delta, e, yic, ypic, pwk, wm, iwm, uround, epli, sqrtn, rsqrtn, &
      epconi, stptol, jflg, icnflg, icnstr, nlsic)
   !! This is a driver routine to compute consistent initial values for `y` and `ydot`.
   !! There are two different options. Denoting the differential variables in `y` by
   !! \(y_d\), and the
   !! algebraic variables by \(y_a\), the problem solved is either:
   !!
   !! 1. Given \(y_d\), calculate \(y_a\) and \(\dot{y}_d\), or
   !! 2. Given \(\dot{y}\), calculate \(y\).
   !!
   !! In either case, initial values for the given components are input, and initial
   !! guesses for the unknown components must also be provided as input.
   !!
   !! The external routine `nlsic` solves the resulting nonlinear system.


      real(dp), intent(inout) :: x
         !! Independent variable.
      real(dp), intent(inout) :: y(*)
         !! Solution vector at `x`.
      real(dp), intent(inout) :: ydot(*)
         !! Derivative of the solution vector.
      integer, intent(in) :: neq
         !! Number of equations to be integrated.
      integer, intent(in) :: icopt
         !! Flag indicating the initial condition option chosen: `1` for option 1 above,
         !! `2` for option 2.
      integer, intent(in) :: id(*)
         !! Array of dimension `neq`, which must be initialized if option 1 is chosen:
         !! `id(i) = +1` if \(y_i\) is a differential variable, and `id(i) = -1` if
         !! \(y_i\) is an algebraic variable.
      procedure(res_t) :: res
         !! User-defined residuals routine.
      ! `jac` has two possible interfaces, depending on the method: [[jac_t]] (direct) or
      ! [[jack_t]] (Krylov). It remains an `external` dummy argument until wave 3.
      external :: jac
         !! User-defined routine to update Jacobian or preconditioner information in the
         !! nonlinear solver (optional).
      procedure(psol_t) :: psol
         !! User-defined routine to solve a linear system using preconditioning.
      real(dp), intent(inout) :: h
         !! Scaling factor in the iteration matrix. It may be reduced to achieve
         !! convergence.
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
      ! `nlsic` has two possible interfaces, those of [[ddasid]] (direct methods) and
      ! [[ddasik]] (Krylov methods). It remains an `external` dummy argument until wave 3.
      external :: nlsic
         !! Nonlinear solver of the initial condition problem: [[ddasid]] or [[ddasik]].

      ! Factor by which H is reduced on retry of Newton solve.
      real(dp), parameter :: rhcut = 0.1_dp
      ! Maximum convergence rate for which Newton iteration is considered converging.
      real(dp), parameter :: ratemx = 0.8_dp


      integer :: iernls, jskip, mxnh, nh
      real(dp) :: cj

      ! BLOCK 1.
      ! Initializations.
      ! JSKIP is a flag set to 1 when NIC = 2 and NH = 1, to signal that the initial call
      ! to the JAC routine is to be skipped then.
      ! Save Y and YDOT in PHI. Initialize IDID, NH, and CJ.

      mxnh = iwm(iwloc_mxnh)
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
      ! Call the nonlinear system solver to obtain consistent initial values for Y and
      ! YDOT.
      do

         call nlsic(x, y, ydot, neq, icopt, id, res, jac, psol, h, tscale, wt, &
                    jskip, rpar, ipar, savr, delta, e, yic, ypic, pwk, wm, iwm, cj, &
                    uround, &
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

         iwm(iwloc_ncfn) = iwm(iwloc_ncfn) + 1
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
   !! based on the current lambda value. It is called by [[dlinsk]] and [[dlinsd]]. Based
   !! on the `icopt` and `id` values, the corresponding entry in `y` or `ydot` is updated.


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
         !! Array of differential (`+1`) and algebraic (`-1`) variables, used if `icopt =
         !! 1`.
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

   subroutine ddasid( &
      t, y, ydot, neq, icopt, idy, res, jac, dum1, h, tscale, &
      wt, dum2, rpar, ipar, dum3, delta, r, y0, ydot0, dum4, rwm, iwm, cj, uround, &
      dum5, dum6, dum7, epscon, ratemax, stptol, dum8, icnflg, icnstr, iernls)
   !! This routine solves a nonlinear system of algebraic equations of the form:
   !!
   !!  $$ G(t, y, \dot{y}) = 0 $$
   !!
   !! for the unknown parts of \(y\) and \(\dot{y}\) in the initial conditions. The method
   !! used is a modified Newton scheme.
   !!
   !! All arguments with "dum" in their names are dummy arguments which are not used in
   !! this routine.


      real(dp), intent(in) :: t
         !! Independent variable.
      integer, intent(in) :: neq
         !! Problem size.
      real(dp), intent(inout) :: ydot(neq)
         !! Derivative of solution vector.
      real(dp), intent(inout) :: y(neq)
         !! Solution vector.
      integer, intent(in) :: icopt
         !! Initial condition flag.
      integer, intent(in) :: idy(neq)
         !! Array indicating which variables are differential and which are algebraic.
      procedure(res_t) :: res
         !! User-defined residuals routine.
      procedure(jac_t) :: jac
         !! User-defined Jacobian routine.
      procedure(psol_t) :: dum1
         !! Dummy argument.
      real(dp), intent(in) :: h
         !! Scaling factor for this initial condition calculation.
      real(dp), intent(in) :: tscale ! @todo: what is "t"?
         !! Scale factor in `t`; used for stopping tests if nonzero.
      real(dp), intent(inout) :: wt(neq)
         !! Weights for error criterion.
      integer, intent(inout) :: dum2
         !! Dummy argument.
      real(dp), intent(inout) :: rpar(*)
         !! User real workspace.
      integer, intent(inout) :: ipar(*)
         !! User integer workspace.
      real(dp), intent(inout) :: dum3(neq)
         !! Dummy argument.
      real(dp), intent(inout) :: delta(neq)
         !! Real work array.
      real(dp), intent(out) :: r(neq)
         !! Real work array.
      real(dp), intent(out) :: y0(neq)
         !! Real work array.
      real(dp), intent(out) :: ydot0(neq)
         !! Real work array.
      real(dp), intent(inout) :: dum4(neq)
         !! Dummy argument.
      real(dp), intent(inout) :: rwm(*)
         !! Real workspace for the linear system solver.
      integer, intent(inout) :: iwm(*)
         !! Integer workspace for the linear system solver.
      real(dp), intent(in) :: cj
         !! Scalar used in forming the system Jacobian.
      real(dp), intent(in) :: uround ! @todo: used?
         !! Unit roundoff.
      real(dp), intent(in) :: dum5
         !! Dummy argument.
      real(dp), intent(in) :: dum6
         !! Dummy argument.
      real(dp), intent(in) :: dum7
         !! Dummy argument.
      real(dp), intent(in) :: epscon
         !! Tolerance for convergence of the Newton iteration.
      real(dp), intent(in) :: ratemax
         !! Maximum convergence rate for which Newton iteration is considered converging.
      real(dp), intent(in) :: stptol
         !! Tolerance used in calculating the minimum lambda (`rl`) value allowed.
      integer, intent(in) :: dum8
         !! Dummy argument.
      integer, intent(in) :: icnflg
         !! Constraint flag. If nonzero, then constraint violations in the proposed new
         !! approximate solution will be checked for, and the maximum step length will be
         !! adjusted accordingly.
      integer, intent(in) :: icnstr(neq)
         !! Flags for checking constraints.
      integer, intent(out) :: iernls
         !! Error flag for nonlinear solver.
         !! `0`: nonlinear solver converged.
         !! `1`, `2`: recoverable error inside nonlinear solver.
         !! `1`: retry with current (y,y').
         !! `2`: retry with original (y,y').
         !! `-1`: unrecoverable error in nonlinear solver.

      integer :: ierj, iernew, ires, mxnit, mxnj, nj
      logical :: failed

      ! Perform initializations.
      mxnit = iwm(iwloc_mxnit)
      mxnj = iwm(iwloc_mxnj)
      iernls = 0
      nj = 0
      failed = .false.

      ! Call RES to initialize DELTA.
      ires = 0
      call res(t, y, ydot, cj, delta, ires, rpar, ipar)
      iwm(iwloc_nre) = iwm(iwloc_nre) + 1

      if (ires .lt. 0) then
         failed = .true.
      end if

      ! Looping point for updating the Jacobian.
      if (.not. failed) then
         do

            ! Set all error flags to zero.
            ierj = 0
            ires = 0
            iernew = 0

            ! Reevaluate the iteration matrix, J = dG/dY + CJ*dG/dYDOT.
            call dmatd(neq, t, y, ydot, delta, cj, h, ierj, wt, r, rwm, iwm, res, ires, &
                       uround, jac, rpar, ipar)
            nj = nj + 1
            iwm(iwloc_nje) = iwm(iwloc_nje) + 1

            if ((ires .lt. 0) .or. (ierj .ne. 0)) then
               failed = .true.
               exit
            end if

            ! Call the nonlinear Newton solver.
            call dnsid(t, y, ydot, neq, icopt, idy, res, wt, rpar, ipar, delta, r, &
                       y0, ydot0, rwm, iwm, cj, tscale, epscon, ratemax, mxnit, stptol, &
                       icnflg, icnstr, iernew)

            if ((iernew .eq. 1) .and. (nj .lt. mxnj)) then
               ! MXNIT iterations were done, the convergence rate is < 1,
               ! and the number of Jacobian evaluations is less than MXNJ.
               ! Call RES, reevaluate the Jacobian, and try again.
               ires = 0
               call res(t, y, ydot, cj, delta, ires, rpar, ipar)
               iwm(iwloc_nre) = iwm(iwloc_nre) + 1
               if (ires .lt. 0) then
                  failed = .true.
                  exit
               end if
               cycle
            else
               exit ! Either success or convergence failure
            end if

         end do
      end if

      ! Unsuccessful exits from nonlinear solver.
      ! Compute IERNLS accordingly.
      if (failed) then
         iernls = 2
         if (ires .le. -2) iernls = -1
         return
      end if

      if (iernew .ne. 0) then
         iernls = min(iernew, 2)
      end if

   end subroutine ddasid

   subroutine dnsid( &
      t, y, ydot, neq, icopt, idy, res, wt, rpar, ipar, &
      delta, r, y0, ydot0, rwm, iwm, cj, tscale, &
      epscon, ratemax, maxit, stptol, icnflg, icnstr, iernew)
   !! This routine solves a nonlinear system of algebraic equations of the form:
   !!
   !! $$ G(t, y, \dot{y}) = 0 $$
   !!
   !! for the unknown parts of \(y\) and \(\dot{y}\) in the initial conditions. The method
   !! used is a modified Newton scheme.


      real(dp), intent(in) :: t
         !! Independent variable.
      integer, intent(in) :: neq
         !! Problem size.
      real(dp), intent(inout) :: ydot(neq)
         !! Derivative of solution vector.
      real(dp), intent(inout) :: y(neq)
         !! Solution vector.
      integer, intent(in) :: icopt
         !! Initial condition flag.
      integer, intent(in) :: idy(neq)
         !! Array indicating which variables are differential and which are algebraic.
      procedure(res_t) :: res
         !! User-defined residuals routine.
      real(dp), intent(inout) :: wt(neq)
         !! Weights for error criterion.
      real(dp), intent(inout) :: rpar(*)
         !! User real workspace.
      integer, intent(inout) :: ipar(*)
         !! User integer workspace.
      real(dp), intent(inout) :: delta(neq)
         !! Residual vector on entry, and real workspace.
      real(dp), intent(out) :: r(neq)
         !! Real work array.
      real(dp), intent(out) :: y0(neq)
         !! Real work array.
      real(dp), intent(out) :: ydot0(neq)
         !! Real work array.
      real(dp), intent(inout) :: rwm(*)
         !! Real workspace for the linear system solver.
      integer, intent(inout) :: iwm(*)
         !! Integer workspace for the linear system solver.
      real(dp), intent(in) :: cj
         !! Scalar used in forming the system Jacobian.
      real(dp), intent(in) :: tscale ! @todo: what is "t"?
         !! Scale factor in `t`; used for stopping tests if nonzero.
      real(dp), intent(in) :: epscon
         !! Tolerance for convergence of the Newton iteration.
      real(dp), intent(in) :: ratemax
         !! Maximum convergence rate for which Newton iteration is considered converging.
      integer, intent(in) :: maxit
         !! Maximum number of Newton iterations allowed.
      real(dp), intent(in) :: stptol
         !! Tolerance used in calculating the minimum lambda (`rl`) value allowed.
      integer, intent(in) :: icnflg
         !! Constraint flag. If nonzero, then constraint violations in the proposed new
         !! approximate solution will be checked for, and the maximum step length will be
         !! adjusted accordingly.
      integer, intent(in) :: icnstr(neq)
         !! Flags for checking constraints.
      integer, intent(out) :: iernew
         !! Error flag for the Newton iteration.
         !!  `0`: the Newton iteration converged.
         !!  `1`: failed to converge, but `rate < ratemax`.
         !!  `2`: failed to converge, but `rate > ratemax`.
         !!  `3`: other recoverable error (`ires = -1` or linesearch failed).
         !! `-1`: unrecoverable error inside Newton iteration.

      integer :: ires, iret, lsoff, m
      real(dp) :: deltanorm, fnorm, oldfnorm, rate, rlx

      ! Initializations.
      lsoff = iwm(iwloc_lsoff)
      rate = one
      rlx = 0.4_dp
      iernew = 0
      ires = 0

      ! Compute a new step vector DELTA by back-substitution.
      call dslvd(neq, delta, rwm, iwm)

      ! Get norm of DELTA. Return now if norm(DELTA) .le. EPCON.
      deltanorm = ddwnrm(neq, delta, wt, rpar, ipar)
      fnorm = deltanorm
      if (tscale .gt. zero) fnorm = fnorm*tscale*abs(cj)
      if (fnorm .le. epscon) return

      ! Newton iteration loop.
      m = 0
      do

         iwm(iwloc_nni) = iwm(iwloc_nni) + 1

         ! Call linesearch routine for global strategy and set RATE
         oldfnorm = fnorm
         call dlinsd(neq, y, t, ydot, cj, tscale, delta, deltanorm, wt, &
                     lsoff, stptol, iret, res, ires, rwm, iwm, fnorm, icopt, &
                     idy, r, y0, ydot0, icnflg, icnstr, rlx, rpar, ipar)
         rate = fnorm/oldfnorm

         ! Check for error condition from linesearch.
         if (iret .ne. 0) goto 390

         ! Test for convergence of the iteration, and return or loop.
         if (fnorm .le. epscon) return

         ! The iteration has not yet converged. Update M.
         ! Test whether the maximum number of iterations have been tried.
         m = m + 1
         if (m .ge. maxit) goto 380

         ! Copy the residual to DELTA and its norm to DELNRM, and loop for another
         ! iteration.
         delta = r
         deltanorm = fnorm

      end do

      ! The maximum number of iterations was done. Set IERNEW and return.
   380 continue
      if (rate .le. ratemax) then
         iernew = 1
      else
         iernew = 2
      end if
      return

      ! Errors
   390 continue
      if (ires .le. -2) then
         iernew = -1
      else
         iernew = 3
      end if

   end subroutine dnsid

   subroutine dlinsd( &
      neq, y, t, ydot, cj, tscale, p, pnorm, wt, &
      lsoff, stptol, iret, res, ires, rwm, iwm, &
      fnorm, icopt, idy, r, ynew, ydotnew, icnflg, &
      icnstr, rlx, rpar, ipar)
   !! This routine uses a linesearch algorithm to calculate a new \( (y,\dot{y}) \) pair,
   !! denoted \( (y_{new},\dot{y}_{new}) \), such that:
   !!
   !!   $$ f(y_{new},\dot{y}_{new}) \leq (1 - 2 \alpha \lambda) f(y,\dot{y})$$
   !!
   !! where \(0 < \lambda \le 1\), and \( f(y,\dot{y}) \) is defined as:
   !!
   !! $$ f(y,\dot{y}) = (1/2) \| (J^{-1} G(t,y,\dot{y}) \|^2 $$
   !!
   !! where the norm is the weighted root mean square vector norm, \(G\) is the DAE system
   !! residual function, and \(J\) is the system iteration matrix (Jacobian).


      integer, intent(in) :: neq
         !! Problem size.
      real(dp), intent(inout) :: y(neq)
         !! On entry, the current solution vector. On return, the new solution vector.
      real(dp), intent(in) :: t
         !! Independent variable.
      real(dp), intent(inout) :: ydot(neq)
         !! On entry, the current derivative vector. On return, the new derivative vector.
      real(dp), intent(in) :: cj
         !! Scalar used in forming the system Jacobian.
      real(dp), intent(in) :: tscale ! @todo: what is "t"?
         !! Scale factor in `t`; used for stopping tests if nonzero.
      real(dp), intent(inout) :: p(neq)
         !! Approximate Newton step used in backtracking.
      real(dp), intent(inout) :: pnorm
         !! Weighted root mean square norm of `p`.
      real(dp), intent(inout) :: wt(neq)
         !! Scaling factors.
      integer, intent(in) :: lsoff ! @todo: convert to logical
         !! Flag showing whether the linesearch algorithm is to be invoked.
         !! `0`: do the linesearch.
         !! `1`: turn off linesearch.
      real(dp), intent(in) :: stptol
         !! Tolerance used in calculating the minimum lambda (`rl`) value allowed.
      integer, intent(out) :: iret
         !! Return flag.
         !! `0`: a satisfactory (y,y') was found.
         !! `1`: the routine failed to find a new (y,y') pair that was sufficiently
         !! distinct from the current one.
         !! `2`: a failure in `res`.
      procedure(res_t) :: res
         !! User-defined residuals routine.
      integer, intent(inout) :: ires
         !! Error flag from `res`.
      real(dp), intent(inout) :: rwm(*)
         !! Real workspace for the linear system solver.
      integer, intent(inout) :: iwm(*)
         !! Integer workspace for the linear system solver.
      real(dp), intent(inout) :: fnorm
         !! Value of \( \sqrt{2f} \) for the current \( (y,\dot{y}) \) on input and
         !! output.
      integer, intent(in) :: icopt
         !! Initial condition flag.
      integer, intent(in) :: idy(neq)
         !! Array indicating which variables are differential and which are algebraic.
      real(dp), intent(out) :: r(neq)
         !! Scaled residual vector \(J^{-1} G(t,y,\dot{y})\).
      real(dp), intent(out) :: ynew(neq)
         !! New solution vector.
      real(dp), intent(out) :: ydotnew(neq)
         !! New derivative of solution vector.
      integer, intent(in) :: icnflg
         !! Constraint flag. If nonzero, then constraint violations in the proposed new
         !! approximate solution will be checked for, and the maximum step length will be
         !! adjusted accordingly.
      integer, intent(in) :: icnstr(neq)
         !! Flags for checking constraints.
      real(dp), intent(in) :: rlx
         !! Factor for restricting update size in [[dcnstr]].
      real(dp), intent(inout) :: rpar(*)
         !! User real workspace.
      integer, intent(inout) :: ipar(*)
         !! User integer workspace.

      real(dp), parameter :: alpha = 1e-4_dp
      integer :: ivar, kprint
      real(dp) :: f1norm, f1normp, fnormp, ratio, ratio1, rl, rlmin, slpi, tau
      character(len=80) :: msg

      kprint = iwm(iwloc_kprint)
      f1norm = (fnorm**2)/2
      ratio = one

      if (kprint .ge. 2) then
         msg = '------ IN ROUTINE DLINSD-- PNRM = (R1)'
         call xerrwd(msg, 38, 901, 0, 0, 0, 0, 1, pnorm, zero)
      end if
      tau = pnorm
      rl = one

      ! Check for violations of the constraints, if any are imposed.
      ! If any violations are found, the step vector P is rescaled, and the
      ! constraint check is repeated, until no violations are found.
      if (icnflg .ne. 0) then
         do
            call dyypnw(neq, y, ydot, cj, rl, p, icopt, idy, ynew, ydotnew)
            call dcnstr(neq, y, ynew, icnstr, tau, rlx, iret, ivar)
            if (iret /= 1) exit
            ratio1 = tau/pnorm
            ratio = ratio*ratio1
            p = p*ratio1
            pnorm = tau
            if (kprint .ge. 2) then
               msg = '------ CONSTRAINT VIOL., PNRM = (R1), INDEX = (I1)'
               call xerrwd(msg, 50, 902, 0, 1, ivar, 0, 1, pnorm, zero)
            end if
            if (pnorm .le. stptol) then
               iret = 1
               return
            end if
         end do
      end if

      slpi = -2*f1norm*ratio
      rlmin = stptol/pnorm
      if ((lsoff .eq. 0) .and. (kprint .ge. 2)) then
         msg = '------ MIN. LAMBDA = (R1)'
         call xerrwd(msg, 25, 903, 0, 0, 0, 0, 1, rlmin, zero)
      end if

      ! Begin iteration to find RL value satisfying alpha-condition.
      ! If RL becomes less than RLMIN, then terminate with IRET = 1.
      do
         call dyypnw(neq, y, ydot, cj, rl, p, icopt, idy, ynew, ydotnew)
         call dfnrmd(neq, ynew, t, ydotnew, r, cj, tscale, wt, res, ires, &
                     fnormp, rwm, iwm, rpar, ipar)
         iwm(iwloc_nre) = iwm(iwloc_nre) + 1
         if (ires .ne. 0) then
            iret = 2
            return
         end if

         if (lsoff .eq. 1) goto 150

         f1normp = (fnormp**2)/2
         if (kprint .ge. 2) then
            msg = '------ LAMBDA = (R1)'
            call xerrwd(msg, 20, 904, 0, 0, 0, 0, 1, rl, zero)
            msg = '------ NORM(F1) = (R1),  NORM(F1NEW) = (R2)'
            call xerrwd(msg, 43, 905, 0, 0, 0, 0, 2, f1norm, f1normp)
         end if

         if (f1normp .gt. f1norm + alpha*slpi*rl) goto 200

         ! Alpha-condition is satisfied, or linesearch is turned off.
         ! Copy YNEW,YDOTNEW to Y,YDOT and return.
   150   continue
         iret = 0
         y = ynew
         ydot = ydotnew
         fnorm = fnormp
         if (kprint .ge. 1) then
            msg = '------ LEAVING ROUTINE DLINSD, FNRM = (R1)'
            call xerrwd(msg, 42, 906, 0, 0, 0, 0, 1, fnorm, zero)
         end if
         return

         ! Alpha-condition not satisfied. Perform backtrack to compute new RL
         ! value. If no satisfactory YNEW,YDOTNEW can be found sufficiently
         ! distinct from Y,YDOT, then return IRET = 1.
   200   continue
         if (rl .lt. rlmin) then
            iret = 1
            return
         end if

         rl = rl/2

      end do

   end subroutine dlinsd

   subroutine dfnrmd( &
      neq, y, t, ydot, r, cj, tscale, wt, &
      res, ires, rnorm, rwm, iwm, rpar, ipar)
   !! This routine calculates the scaled preconditioned norm of the nonlinear function
   !! used in the nonlinear iteration for obtaining consistent initial conditions.
   !! Specifically, it calculates the weighted root-mean-square norm of the vector:
   !!
   !! $$  r = J^{-1} G(t,y,\dot{y}) $$
   !!
   !! where \(J\) is the Jacobian matrix and \(G\) is the DAE equation vector.


      integer, intent(in) :: neq
         !! Problem size.
      real(dp), intent(in) :: y(neq)
         !! Solution vector.
      real(dp), intent(in) :: t
         !! Independent variable.
      real(dp), intent(in) :: ydot(neq)
         !! Derivative of solution vector.
      real(dp), intent(out) :: r(neq)
         !! Result vector.
      real(dp), intent(in) :: cj
         !! Scalar used in forming the system Jacobian.
      real(dp), intent(in) :: tscale ! @todo: what is "t?
         !! Scale factor in `t`; used for stopping tests if nonzero.
      real(dp), intent(inout) :: wt(neq)
         !! Scaling factors.
      procedure(res_t) :: res
         !! User-defined residuals routine.
      integer, intent(out) :: ires
         !! Error flag from `res`.
      real(dp), intent(out) :: rnorm
         !! Weighted root-mean-square norm of `r`.
      real(dp), intent(inout) :: rwm(*)
         !! Real workspace for the linear system solver.
      integer, intent(inout) :: iwm(*)
         !! Integer workspace for the linear system solver.
      real(dp), intent(inout) :: rpar(*)
         !! User real workspace.
      integer, intent(inout) :: ipar(*)
         !! User integer workspace.


      ! Call RES routine.
      ires = 0
      call res(t, y, ydot, cj, r, ires, rpar, ipar)
      if (ires .lt. 0) return

      ! Apply inverse of Jacobian to vector R.
      call dslvd(neq, r, rwm, iwm)

      ! Calculate norm of R.
      rnorm = ddwnrm(neq, r, wt, rpar, ipar)
      if (tscale .gt. zero) rnorm = rnorm*tscale*abs(cj)

   end subroutine dfnrmd

   subroutine ddasik( &
      t, y, ydot, neq, icopt, idy, res, jack, psol, h, tscale, &
      wt, jskip, rpar, ipar, savr, delta, r, y0, ydot0, pwk, rwm, iwm, cj, uround, &
      epli, sqrtn, rsqrtn, epscon, ratemax, stptol, jflg, icnflg, icnstr, iernls)
   !! This routine solves a nonlinear system of algebraic equations of the form:
   !!
   !!  $$ G(t, y, \dot{y}) = 0 $$
   !!
   !! for the unknown parts of \(y\) and \(\dot{y}\) in the initial conditions. An initial
   !! value for \(y\) and initial guess for \(\dot{y}\) are input. The method used is a
   !! Newton scheme with Krylov iteration and a linesearch algorithm.


      real(dp), intent(in) :: t
         !! Independent variable.
      integer, intent(in) :: neq
         !! Problem size.
      real(dp), intent(inout) :: ydot(neq)
         !! Derivative of solution vector.
      real(dp), intent(inout) :: y(neq)
         !! Solution vector.
      integer, intent(in) :: icopt
         !! Initial condition flag.
      integer, intent(in) :: idy(neq)
         !! Array indicating which variables are differential and which are algebraic.
      procedure(res_t) :: res
         !! User-defined residuals routine.
      procedure(jack_t) :: jack
         !! User-supplied routine to update the preconditioner.
      procedure(psol_t) :: psol
         !! User-defined preconditioner routine.
      real(dp), intent(in) :: h
         !! Scaling factor for this initial condition calculation.
      real(dp), intent(in) :: tscale ! @todo: what is "t"?
         !! Scale factor in `t`; used for stopping tests if nonzero.
      real(dp), intent(inout) :: wt(neq)
         !! Weights for error criterion.
      integer, intent(inout) :: jskip
         !! Flag to signal if initial `jack` call is to be skipped.
         !! `1`: skip the call,
         !! `0`: do not skip call.
      real(dp), intent(inout) :: rpar(*)
         !! User real workspace.
      integer, intent(inout) :: ipar(*)
         !! User integer workspace.
      real(dp), intent(out) :: savr(neq)
         !! Real work array.
      real(dp), intent(inout) :: delta(neq)
         !! Real work array.
      real(dp), intent(out) :: r(neq)
         !! Real work array.
      real(dp), intent(out) :: y0(neq)
         !! Real work array.
      real(dp), intent(out) :: ydot0(neq)
         !! Real work array.
      real(dp), intent(inout) :: pwk(neq)
         !! Real work array.
      real(dp), intent(inout) :: rwm(*)
         !! Real workspace for the linear system solver.
      integer, intent(inout) :: iwm(*)
         !! Integer workspace for the linear system solver.
      real(dp), intent(in) :: cj
         !! Scalar used in forming the system Jacobian.
      real(dp), intent(in) :: uround
         !! Unit roundoff (not used).
      real(dp), intent(in) :: epli ! @note: not the same as 'epslin'!
         !! Convergence test constant for the iterative solution of linear systems. See
         !! [[ddaskr]] for details.
      real(dp), intent(in) :: sqrtn
         !! Square root of `neq`.
      real(dp), intent(in) :: rsqrtn
         !! Reciprocal of square root of `neq`.
      real(dp), intent(in) :: epscon
         !! Tolerance for convergence of the Newton iteration.
      real(dp), intent(in) :: ratemax
         !! Maximum convergence rate for which Newton iteration is considered converging.
      real(dp), intent(in) :: stptol
         !! Tolerance used in calculating the minimum lambda (`rl`) value allowed.
      integer, intent(in) :: jflg
         !! Flag indicating whether a `jac` routine is supplied by the user.
      integer, intent(in) :: icnflg
         !! Constraint flag. If nonzero, then constraint violations in the proposed new
         !! approximate solution will be checked for, and the maximum step length will be
         !! adjusted accordingly.
      integer, intent(in) :: icnstr(neq)
         !! Flags for checking constraints.
      integer, intent(out) :: iernls
         !! Error flag for nonlinear solver.
         !! `0`: nonlinear solver converged.
         !! `1`, `2`: recoverable error inside nonlinear solver.
         !! `1`: retry with current (y,y').
         !! `2`: retry with original (y,y').
         !! `-1`: unrecoverable error in nonlinear solver.

      integer :: iernew, ierpj, ires, liwp, lrwp, maxnit, maxnj, nj
      real(dp) :: epslin
      logical :: failed

      ! Perform initializations.
      lrwp = iwm(iwloc_lrwp)
      liwp = iwm(iwloc_liwp)
      maxnit = iwm(iwloc_mxnit)
      maxnj = iwm(iwloc_mxnj)
      nj = 0
      epslin = epli*epscon
      failed = .false.

      ! Call RES to initialize DELTA.
      ires = 0
      call res(t, y, ydot, cj, delta, ires, rpar, ipar)
      iwm(iwloc_nre) = iwm(iwloc_nre) + 1
      if (ires .lt. 0) failed = .true.

      ! Preconditioner update loop
      if (.not. failed) then
         do

            ! Set all error flags to zero.
            iernls = 0
            ierpj = 0
            ires = 0
            iernew = 0

            ! If a Jacobian routine was supplied, call it.
            if ((jflg .eq. 1) .and. (jskip .eq. 0)) then
               nj = nj + 1
               iwm(iwloc_nje) = iwm(iwloc_nje) + 1
               call jack(res, ires, neq, t, y, ydot, wt, delta, r, h, cj, &
                         rwm(lrwp), iwm(liwp), ierpj, rpar, ipar)

               if ((ires .lt. 0) .or. (ierpj .ne. 0)) then
                  failed = .true.
                  exit
               end if
            end if

            jskip = 0

            ! Call the nonlinear Newton solver.
            call dnsik(t, y, ydot, neq, icopt, idy, res, psol, wt, rpar, ipar, &
                       savr, delta, r, y0, ydot0, pwk, rwm, iwm, cj, tscale, sqrtn, &
                       rsqrtn, &
                       epslin, epscon, ratemax, maxnit, stptol, icnflg, icnstr, iernew)

            if ((iernew .eq. 1) .and. (nj .lt. maxnj) .and. (jflg .eq. 1)) then
               ! Up to MXNIT iterations were done, the convergence rate is < 1,
               ! a Jacobian routine is supplied, and the number of JACK calls is less than
               ! MXNJ. Copy the residual SAVR to DELTA, call JACK, and try again.
               delta = savr
               cycle
            else
               exit ! Either success or convergence failure
            end if

         end do
      end if

      if (failed) then
         iernls = 2
         if (ires .le. -2) iernls = -1
         return
      end if

      if (iernew .ne. 0) then
         iernls = min(iernew, 2)
      end if

   end subroutine ddasik

   subroutine dnsik( &
      t, y, ydot, neq, icopt, idy, res, psol, wt, rpar, ipar, &
      savr, delta, r, yic, ydotic, pwk, rwm, iwm, cj, tscale, sqrtn, rsqrtn, epslin, &
      epscon, ratemax, maxit, stptol, icnflg, icnstr, iernew)
   !! This routine solves a nonlinear system of algebraic equations of the form:
   !!
   !!  $$ G(t, y, \dot{y}) = 0 $$
   !!
   !! for the unknown parts of \(y\) and \(\dot{y}\) in the initial conditions. The method
   !! used is a Newton scheme combined with a linesearch algorithm, using Krylov iterative
   !! linear system methods.


      real(dp), intent(in) :: t
         !! Independent variable.
      integer, intent(in) :: neq
         !! Problem size.
      real(dp), intent(inout) :: ydot(neq)
         !! Derivative of solution vector.
      real(dp), intent(inout) :: y(neq)
         !! Solution vector.
      integer, intent(in) :: icopt
         !! Initial condition flag.
      integer, intent(in) :: idy(neq)
         !! Array indicating which variables are differential and which are algebraic.
      procedure(res_t) :: res
         !! User-defined residuals routine.
      procedure(psol_t) :: psol
         !! User-defined preconditioner routine.
      real(dp), intent(inout) :: wt(neq)
         !! Weights for error criterion.
      real(dp), intent(inout) :: rpar(*)
         !! User real workspace.
      integer, intent(inout) :: ipar(*)
         !! User integer workspace.
      real(dp), intent(out) :: savr(neq)
         !! Real work array.
      real(dp), intent(inout) :: delta(neq)
         !! Residual vector on entry, and real workspace.
      real(dp), intent(out) :: r(neq)
         !! Real work array.
      real(dp), intent(out) :: yic(neq)
         !! Real work array.
      real(dp), intent(out) :: ydotic(neq)
         !! Real work array.
      real(dp), intent(inout) :: pwk(neq)
         !! Real work array.
      real(dp), intent(inout) :: rwm(*)
         !! Real workspace for the linear system solver.
      integer, intent(inout) :: iwm(*)
         !! Integer workspace for the linear system solver.
      real(dp), intent(in) :: cj
         !! Scalar used in forming the system Jacobian.
      real(dp), intent(in) :: tscale ! @todo: what is "t"?
         !! Scale factor in `t`; used for stopping tests if nonzero.
      real(dp), intent(in) :: sqrtn
         !! Square root of `neq`.
      real(dp), intent(in) :: rsqrtn
         !! Reciprocal of square root of `neq`
      real(dp), intent(in) :: epslin
         !! Tolerance for linear system.
      real(dp), intent(in) :: epscon
         !! Tolerance for convergence of the Newton iteration.
      real(dp), intent(in) :: ratemax
         !! Maximum convergence rate for which Newton iteration is considered converging.
      integer, intent(in) :: maxit
         !! Maximum number of Newton iterations allowed.
      real(dp), intent(in) :: stptol
         !! Tolerance used in calculating the minimum lambda (`rl`) value allowed.
      integer, intent(in) :: icnflg
         !! Constraint flag. If nonzero, then constraint violations in the proposed new
         !! approximate solution will be checked for, and the maximum step length will be
         !! adjusted accordingly.
      integer, intent(in) :: icnstr(neq)
         !! Flags for checking constraints.
      integer, intent(out) :: iernew
         !! Error flag for the Newton iteration.
         !!  `0`: the Newton iteration converged.
         !!  `1`: failed to converge, but `rate < 1`, or the residual norm was reduced by
         !!  a factor of 0.1. `2`: failed to converge, but `rate > ratemx`.
         !!  `3`: other recoverable error.
         !! `-1`: unrecoverable error inside Newton iteration.

      integer :: ierr, iersl, ires, iret, liwp, lsoff, lrwp, m
      real(dp) :: deltanorm, fnorm, fnorm0, oldfnorm, rate, rhok, rlx
      logical :: iserror, ismaxit

      ! Initializations.
      lsoff = iwm(iwloc_lsoff)
      lrwp = iwm(iwloc_lrwp)
      liwp = iwm(iwloc_liwp)
      rate = one
      rlx = 0.4_dp
      iernew = 0

      ! Save residual in SAVR.
      savr = delta

      ! Compute norm of (P-inverse)*(residual).
      call dfnrmk(neq, y, t, ydot, savr, r, cj, tscale, wt, &
                  sqrtn, rsqrtn, res, ires, psol, 1, ierr, fnorm, epslin, &
                  rwm(lrwp), iwm(liwp), pwk, rpar, ipar)
      iwm(iwloc_nps) = iwm(iwloc_nps) + 1
      if (ierr .ne. 0) then
         iernew = 3
         return
      end if

      ! Return now if residual norm is .le. EPSCON.
      if (fnorm .le. epscon) return

      ! Newton iteration loop. M is the Newton iteration counter.
      fnorm0 = fnorm
      iserror = .false.
      ismaxit = .false.
      m = 0
      do

         iwm(iwloc_nni) = iwm(iwloc_nni) + 1

         ! Compute a new step vector DELTA.
         call dslvk(neq, y, t, ydot, savr, delta, wt, rwm, iwm, &
                    res, ires, psol, iersl, cj, epslin, sqrtn, rsqrtn, rhok, &
                    rpar, ipar)
         if ((ires .ne. 0) .or. (iersl .ne. 0)) then
            iserror = .true.
            exit
         end if

         ! Get norm of DELTA. Return now if DELTA is zero.
         deltanorm = ddwnrm(neq, delta, wt, rpar, ipar)
         if (deltanorm .eq. zero) exit

         ! Call linesearch routine for global strategy and set RATE.
         oldfnorm = fnorm
         call dlinsk(neq, y, t, ydot, savr, cj, tscale, delta, deltanorm, &
                     wt, sqrtn, rsqrtn, lsoff, stptol, iret, res, ires, psol, &
                     rwm, iwm, rhok, fnorm, icopt, idy, rwm(lrwp), iwm(liwp), r, epslin, &
                     yic, ydotic, pwk, icnflg, icnstr, rlx, rpar, ipar)
         rate = fnorm/oldfnorm

         ! Check for error condition from linesearch.
         if (iret .ne. 0) then
            iserror = .true.
            exit
         end if

         ! Test for convergence of the iteration, and return or loop.
         if (fnorm .le. epscon) exit

         ! The iteration has not yet converged. Update M.
         ! Test whether the maximum number of iterations have been tried.
         m = m + 1
         if (m .ge. maxit) then
            ismaxit = .true.
            exit
         end if

         ! Copy the residual SAVR to DELTA and loop for another iteration.
         delta = savr

      end do

      ! The maximum number of iterations was done. Set IERNEW and return.
      if (ismaxit) then
         if ((rate .le. ratemax) .or. (fnorm .le. fnorm0/10)) then
            iernew = 1
         else
            iernew = 2
         end if
      end if

      ! Errors
      if (iserror) then
         if ((ires .le. -2) .or. (iersl .lt. 0)) then
            iernew = -1
         else
            iernew = 3
            if ((ires .eq. 0) .and. (iersl .eq. 1) .and. (m .ge. 2) .and. &
                (rate .lt. one)) then
               iernew = 1
            end if
         end if
      end if

   end subroutine dnsik

   subroutine dlinsk( &
      neq, y, t, ydot, savr, cj, tscale, p, pnorm, wght, &
      sqrtn, rsqrtn, lsoff, stptol, iret, res, ires, psol, &
      rwm, iwm, rhok, fnorm, icopt, idy, rwp, iwp, r, epslin, ynew, ydotnew, &
      pwk, icnflg, icnstr, rlx, rpar, ipar)
   !! This routine uses a linesearch algorithm to calculate a new \( (y,\dot{y}) \) pair,
   !! denoted \( (y_{new},\dot{y}_{new}) \), such that:
   !!
   !!   $$ f(y_{new},\dot{y}_{new}) \leq (1 - 2 \alpha \lambda) f(y,\dot{y})$$
   !!
   !! where \(0 < \lambda \le 1\), and \( f(y,\dot{y}) \) is defined as:
   !!
   !! $$ f(y,\dot{y}) = (1/2) \| (P^{-1} G(t,y,\dot{y}) \|^2 $$
   !!
   !! where the norm is the weighted root mean square vector norm, \(G\) is the DAE system
   !! residual function, and \(P\) is the preconditioner used in the Krylov iteration.


      integer, intent(in) :: neq
         !! Problem size.
      real(dp), intent(inout) :: y(neq)
         !! On entry, the current solution vector. On return, the new solution vector.
      real(dp), intent(in) :: t
         !! Independent variable.
      real(dp), intent(inout) :: ydot(neq)
         !! On entry, the current derivative vector. On return, the new derivative vector.
      real(dp), intent(inout) :: savr(neq)
         !! New residual vector.
      real(dp), intent(in) :: cj
         !! Scalar used in forming the system Jacobian.
      real(dp), intent(in) :: tscale ! @todo: what is "t"?
         !! Scale factor in `t`; used for stopping tests if nonzero.
      real(dp), intent(inout) :: p(neq)
         !! Approximate Newton step used in backtracking.
      real(dp), intent(inout) :: pnorm
         !! Weighted root mean square norm of `p`.
      real(dp), intent(inout) :: wght(neq)
         !! Scaling factors.
      real(dp), intent(in) :: sqrtn
         !! Square root of `neq`.
      real(dp), intent(in) :: rsqrtn
         !! Reciprocal of square root of `neq`.
      integer, intent(in) :: lsoff ! @todo: convert to logical
         !! Flag showing whether the linesearch algorithm is to be invoked.
         !! `0`: do the linesearch.
         !! `1`: turn off linesearch.
      real(dp), intent(in) :: stptol
         !! Tolerance used in calculating the minimum lambda (`rl`) value allowed.
      integer, intent(out) :: iret
         !! Return flag.
         !! `0`: a satisfactory (y,y') was found.
         !! `1`: the routine failed to find a new (y,y') pair that was sufficiently
         !! distinct from the current one.
         !! `2`: a failure in `res` or `psol`.
      procedure(res_t) :: res
         !! User-defined residuals routine.
      integer, intent(inout) :: ires
         !! Error flag from `res`.
      procedure(psol_t) :: psol
         !! User-defined preconditioner routine.
      real(dp), intent(inout) :: rwm(*)
         !! Real workspace for the linear system solver.
      integer, intent(inout) :: iwm(*)
         !! Integer workspace for the linear system solver.
      real(dp), intent(in) :: rhok
         !! Weighted norm of preconditioned Krylov residual (not used).
      real(dp), intent(inout) :: fnorm
         !! Value of \( \sqrt{2f} \) for the current \( (y,\dot{y}) \) on input and
         !! output.
      integer, intent(in) :: icopt
         !! Initial condition flag.
      integer, intent(in) :: idy(neq)
         !! Array indicating which variables are differential and which are algebraic.
      real(dp), intent(inout) :: rwp(*)
         !! Real workspace for the linear system solver.
      integer, intent(inout) :: iwp(*)
         !! Integer workspace for the linear system solver.
      real(dp), intent(out) :: r(neq)
         !! Scaled residual vector \(P^{-1} G(t,y,\dot{y})\).
      real(dp), intent(in) :: epslin
         !! Tolerance for linear system.
      real(dp), intent(out) :: ynew(neq)
         !! New solution vector.
      real(dp), intent(out) :: ydotnew(neq)
         !! New derivative of solution vector.
      real(dp), intent(inout) :: pwk(*)
         !! Real work array used by `psol`.
      integer, intent(in) :: icnflg
         !! Constraint flag. If nonzero, then constraint violations in the proposed new
         !! approximate solution will be checked for, and the maximum step length will be
         !! adjusted accordingly.
      integer, intent(in) :: icnstr(neq)
         !! Flags for checking constraints.
      real(dp), intent(in) :: rlx
         !! Factor for restricting update size in [[dcnstr]].
      real(dp), intent(inout) :: rpar(*)
         !! User real workspace.
      integer, intent(inout) :: ipar(*)
         !! User integer workspace.

      real(dp), parameter :: alpha = 1e-4_dp
      integer :: ierr, ivar, kprint
      real(dp) :: f1norm, f1normp, fnormp, ratio, ratio1, rl, rlmin, slpi, tau
      character(len=80) :: msg

      kprint = iwm(iwloc_kprint)
      f1norm = (fnorm**2)/2
      ratio = one

      if (kprint >= 2) then
         msg = '------ IN ROUTINE DLINSK-- PNRM = (R1)'
         call xerrwd(msg, 38, 921, 0, 0, 0, 0, 1, pnorm, zero)
      end if
      tau = pnorm
      rl = one

      ! Check for violations of the constraints, if any are imposed.
      ! If any violations are found, the step vector P is rescaled, and the
      ! constraint check is repeated, until no violations are found.
      if (icnflg /= 0) then
         do
            call dyypnw(neq, y, ydot, cj, rl, p, icopt, idy, ynew, ydotnew)
            call dcnstr(neq, y, ynew, icnstr, tau, rlx, iret, ivar)
            if (iret /= 1) exit
            ratio1 = tau/pnorm
            ratio = ratio*ratio1
            p = p*ratio1
            pnorm = tau
            if (kprint >= 2) then
               msg = '------ CONSTRAINT VIOL., PNRM = (R1), INDEX = (I1)'
               call xerrwd(msg, 50, 922, 0, 1, ivar, 0, 1, pnorm, zero)
            end if
            if (pnorm <= stptol) then
               iret = 1
               return
            end if
         end do
      end if

      slpi = -2*f1norm*ratio
      rlmin = stptol/pnorm
      if ((lsoff == 0) .and. (kprint >= 2)) then
         msg = '------ MIN. LAMBDA = (R1)'
         call xerrwd(msg, 25, 923, 0, 0, 0, 0, 1, rlmin, zero)
      end if

      ! Begin iteration to find RL value satisfying alpha-condition.
      ! Update YNEW and YDOTNEW, then compute norm of new scaled residual and
      ! perform alpha condition test.
      do
         call dyypnw(neq, y, ydot, cj, rl, p, icopt, idy, ynew, ydotnew)
         call dfnrmk(neq, ynew, t, ydotnew, savr, r, cj, tscale, wght, &
                     sqrtn, rsqrtn, res, ires, psol, 0, ierr, fnormp, epslin, &
                     rwp, iwp, pwk, rpar, ipar)
         iwm(iwloc_nre) = iwm(iwloc_nre) + 1
         if (ires >= 0) iwm(iwloc_nps) = iwm(iwloc_nps) + 1
         if (ires /= 0 .or. ierr /= 0) then
            iret = 2
            return
         end if

         if (lsoff == 1) goto 150

         f1normp = (fnormp**2)/2
         if (kprint >= 2) then
            msg = '------ LAMBDA = (R1)'
            call xerrwd(msg, 20, 924, 0, 0, 0, 0, 1, rl, zero)
            msg = '------ NORM(F1) = (R1),  NORM(F1NEW) = (R2)'
            call xerrwd(msg, 43, 925, 0, 0, 0, 0, 2, f1norm, f1normp)
         end if

         if (f1normp > f1norm + alpha*slpi*rl) goto 200

         ! Alpha-condition is satisfied, or linesearch is turned off.
         ! Copy YNEW,YDOTNEW to Y,YPRIME and return.
   150   continue
         iret = 0
         y = ynew
         ydot = ydotnew
         fnorm = fnormp
         if (kprint >= 1) then
            msg = '------ LEAVING ROUTINE DLINSK, FNRM = (R1)'
            call xerrwd(msg, 42, 926, 0, 0, 0, 0, 1, fnorm, zero)
         end if
         return

         ! Alpha-condition not satisfied. Perform backtrack to compute new RL
         ! value. If RL is less than RLMIN, i.e. no satisfactory YNEW,YDOTNEW can
         ! be found sufficiently distinct from Y,YDOT, then return IRET = 1.
   200   continue
         if (rl < rlmin) then
            iret = 1
            return
         end if

         rl = rl/2
      end do

   end subroutine dlinsk

   subroutine dfnrmk( &
      neq, y, t, ydot, savr, r, cj, tscale, wght, &
      sqrtn, rsqrtn, res, ires, psol, irin, ierr, &
      rnorm, epslin, rwp, iwp, wk, rpar, ipar)
   !! This routine calculates the scaled preconditioned norm of the nonlinear function
   !! used in the nonlinear iteration for obtaining consistent initial conditions.
   !! Specifically, it calculates the weighted root-mean-square norm of the vector:
   !!
   !! $$  r = P^{-1} G(t,y,\dot{y}) $$
   !!
   !! where \(P\) is the preconditioner matrix and \(G\) is the DAE equation vector.


      integer, intent(in) :: neq
         !! Problem size.
      real(dp), intent(in) :: y(neq)
         !! Solution vector.
      real(dp), intent(in) :: t
         !! Independent variable.
      real(dp), intent(in) :: ydot(neq)
         !! Derivative of solution vector after successful step.
      real(dp), intent(inout) :: savr(neq)
         !! Saved residual vector.
      real(dp), intent(out) :: r(neq)
         !! Result vector.
      real(dp), intent(in) :: cj
         !! Scalar used in forming the system Jacobian.
      real(dp), intent(in) :: tscale ! @todo: what is "t?
         !! Scale factor in `t`; used for stopping tests if nonzero.
      real(dp), intent(inout) :: wght(neq)
         !! Scaling factors.
      real(dp), intent(in) :: sqrtn
         !! Square root of `neq`.
      real(dp), intent(in) :: rsqrtn
         !! Reciprocal of square root of `neq`.
      procedure(res_t) :: res
         !! User-defined residuals routine.
      integer, intent(inout) :: ires
         !! Error flag from `res`.
      procedure(psol_t) :: psol
         !! User-defined preconditioner routine.
      integer, intent(in) :: irin
         !! Flag indicating whether the current residual vector is input in `savr`.
         !! `0`: it is not.
         !! `1`: it is.
      integer, intent(out) :: ierr
         !! Error flag from `psol`.
      real(dp), intent(out) :: rnorm
         !! Weighted root-mean-square norm of `r`.
      real(dp), intent(in) :: epslin
         !! Tolerance for linear system.
      real(dp), intent(inout) :: rwp(*)
         !! Real work array used by preconditioner `psol`.
      integer, intent(inout) :: iwp(*)
         !! Integer work array used by preconditioner `psol`.
      real(dp), intent(inout) :: wk(neq)
         !! Real work array used by `psol`.
      real(dp), intent(inout) :: rpar(*)
         !! User real workspace.
      integer, intent(inout) :: ipar(*)
         !! User integer workspace.


      ! Call RES routine if IRIN = 0.
      if (irin == 0) then
         ires = 0
         call res(t, y, ydot, cj, savr, ires, rpar, ipar)
         ! @todo: count missing here, or is it counted in the caller?
         if (ires < 0) return
      end if

      ! Apply inverse of left preconditioner to vector R.
      ! First scale WT array by 1/sqrt(N), and undo scaling afterward.
      call dcopy(neq, savr, 1, r, 1)
      call dscal(neq, rsqrtn, wght, 1)
      ierr = 0
      call psol(neq, t, y, ydot, savr, wk, cj, wght, rwp, iwp, r, epslin, ierr, &
                rpar, ipar)
      ! @todo: count missing here, or is it counted in the caller?
      call dscal(neq, sqrtn, wght, 1)
      if (ierr /= 0) return

      ! Calculate norm of R.
      rnorm = ddwnrm(neq, r, wght, rpar, ipar)
      if (tscale > zero) rnorm = rnorm*tscale*abs(cj)

   end subroutine dfnrmk

end module daskr_initial
