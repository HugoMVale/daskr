!-----------------------------------------------------------------------------------------
! Adapted from original Fortran code in `original/solver/ddaskr.f`
!-----------------------------------------------------------------------------------------

module daskr_nonlinear
!! Newton iteration of one step, for the direct and the Krylov methods.

   use daskr_kinds, only: dp, zero, one
   use daskr_problem, only: dae_problem
   use daskr_statistics, only: solver_statistics
   use daskr_norms, only: ddwnrm
   use daskr_linear_solver, only: linear_solver, dmatd, dslvd
   use daskr_krylov, only: dslvk
   implicit none
   private

   public :: dnedd, dnsd, dnedk, dnsk
   public :: nls_t

   abstract interface

      subroutine nls_t( &
         t, y, ydot, neq, problem, stats, solver, &
         h, wt, jstart, idid, phi, gama, savr, delta, e, &
         rwm, iwm, cj, cjold, cjlast, s, uround, epli, sqrtn, rsqrtn, &
         epscon, jcalc, jflag, kp1, nonneg, ntype, iernls)
      !! Nonlinear solver of one step: the interface of [[dnedd]] and [[dnedk]]. Task 3.3
      !! merges them.
         import :: dp, dae_problem, solver_statistics, linear_solver
         real(dp), intent(in) :: t
         integer, intent(in) :: neq
         real(dp), intent(inout) :: ydot(neq)
         real(dp), intent(inout) :: y(neq)
         class(dae_problem), intent(inout) :: problem
         type(solver_statistics), intent(inout) :: stats
         class(linear_solver), intent(inout) :: solver
            !! Linear solver of the Newton iterations.
         real(dp), intent(in) :: h
         real(dp), intent(inout) :: wt(neq)
         integer, intent(in) :: jstart
         integer, intent(inout) :: idid
         real(dp), intent(out) :: savr(neq)
         real(dp), intent(inout) :: delta(neq)
         real(dp), intent(out) :: e(neq)
         real(dp), intent(inout) :: rwm(*)
         integer, intent(inout) :: iwm(*)
         real(dp), intent(in) :: cj
         real(dp), intent(inout) :: cjold
         real(dp), intent(in) :: cjlast
         real(dp), intent(inout) :: s
         real(dp), intent(in) :: uround
         real(dp), intent(in) :: epli
         real(dp), intent(in) :: sqrtn
         real(dp), intent(in) :: rsqrtn
         real(dp), intent(in) :: epscon
         integer, intent(inout) :: jcalc
         integer, intent(in) :: jflag
         integer, intent(in) :: kp1
         real(dp), intent(in) :: gama(kp1)
         real(dp), intent(in) :: phi(neq, kp1)
         integer, intent(in) :: nonneg
         integer, intent(in) :: ntype
         integer, intent(out) :: iernls
      end subroutine nls_t

   end interface

contains

   subroutine dnedd( &
      t, y, ydot, neq, problem, stats, solver, &
      h, wt, jstart, idid, phi, gama, dum2, delta, e, &
      rwm, iwm, cj, cjold, cjlast, s, uround, dum3, dum4, dum5, &
      epscon, jcalc, dum6, kp1, nonneg, ntype, iernls)
   !! This routine solves a nonlinear system of algebraic equations of the form:
   !!
   !!  $$ G(t, y, \dot{y}) = 0 $$
   !!
   !! for the unknown \(y\). The method used is a modified Newton scheme.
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
      class(dae_problem), intent(inout) :: problem
         !! The problem: residual and Jacobian routines.
      type(solver_statistics), intent(inout) :: stats
         !! Counters.
      class(linear_solver), intent(inout) :: solver
         !! Linear solver of the Newton iterations.
      real(dp), intent(in) :: h
         !! Step size.
      real(dp), intent(inout) :: wt(neq)
         !! Weights for error control (`ewt` in the driver, `wght` in Krylov routines).
      integer, intent(in) :: jstart ! @todo: ? convert to logical
         !! Flag indicating whether this is the first call to this routine.
         !! If `jstart = 0`, then this is the first call, otherwise it is not.
      integer, intent(inout) :: idid
         !! Completion flag.
      real(dp), intent(out) :: dum2(neq)
         !! Dummy argument (`savr` of [[dnedk]]).
      real(dp), intent(inout) :: delta(neq)
         !! Real workspace.
      real(dp), intent(out) :: e(neq)
         !! Error accumulation vector.
      real(dp), intent(inout) :: rwm(*)
         !! Real workspace for the linear system solver.
      integer, intent(inout) :: iwm(*)
         !! Integer workspace for the linear system solver.
      real(dp), intent(in) :: cj
         !! Scalar used in forming the system Jacobian.
      real(dp), intent(inout) :: cjold
         !! Value of `cj` as of the last call to [[dmatd]]. Accounts for changes in `cj`
         !! needed to decide whether to call [[dmatd]].
      real(dp), intent(in) :: cjlast
         !! Previous value of `cj`.
      real(dp), intent(inout) :: s
         !! Convergence factor for the Newton iteration. See [[dnsd]] and [[dnsk]] for
         !! details. On the first Newton iteration with an updated preconditioner, `s =
         !! 100`. The value of `s` is preserved from call to call so that the rate
         !! estimate from a previous step can be applied to the current step.
      real(dp), intent(in) :: uround
         !! Unit roundoff.
      real(dp), intent(in) :: dum3
         !! Dummy argument.
      real(dp), intent(in) :: dum4
         !! Dummy argument.
      real(dp), intent(in) :: dum5
         !! Dummy argument.
      real(dp), intent(in) :: epscon
         !! Tolerance for convergence of the Newton iteration.
      integer, intent(inout) :: jcalc
         !! Flag indicating whether the Jacobian matrix needs to be updated.
         !! `-1`: call [[dmatd]] to update the Jacobian matrix.
         !!  `0`: Jacobian matrix is up-to-date.
         !!  `1`: Jacobian matrix is outdated, but [[dmatd]] will not be called unless
         !!  `jcalc` is set to `-1`.
      integer, intent(in) :: dum6
         !! Dummy argument.
      integer, intent(in) :: kp1
         !! The current order + 1. Updated across calls.
      real(dp), intent(in) :: gama(kp1)
         !! Array used to predict `y` and `ydot`.
      real(dp), intent(in) :: phi(neq, kp1)
         !! Array of divided differences used by the Newton iteration.
      integer, intent(in) :: nonneg
         !! Flag indicating whether nonnegativity constraints are imposed on the solution.
         !! `0`: no nonnegativity constraints.
         !! `1`: nonnegativity constraints are imposed.
      integer, intent(in) :: ntype
         !! Type of the nonlinear solver.
         !! `0`: modified Newton with direct solver.
         !! `1`: modified Newton with iterative linear solver.
         !! `2`: modified Newton with user-supplied linear solver.
      integer, intent(out) :: iernls
         !! Error flag for the nonlinear solver.
         !!  `0`: nonlinear solver converged.
         !!  `1`: recoverable error inside non-linear solver.
         !! `-1`: unrecoverable error inside non-linear solver.

      logical, parameter :: muldel = .true.
      integer, parameter :: maxit = 4
      real(dp), parameter :: xrate = 0.25_dp
      integer :: ierj, iernew, ires, j
      real(dp) :: delnorm, pnorm, temp1, temp2, tolnew

      ! Verify that this is the correct subroutine.
      if (ntype /= 0) then
         iernls = -1
         idid = -15
         jcalc = 1
         return
      end if

      ! If this is the first step, perform initializations.
      if (jstart == 0) then
         cjold = cj
         jcalc = -1
      end if

      ! Perform all other initializations.
      iernls = 0

      ! Decide whether new Jacobian is needed.
      temp1 = (one - xrate)/(one + xrate)
      temp2 = 1/temp1
      if ((cj/cjold < temp1) .or. (cj/cjold > temp2)) jcalc = -1
      if (cj /= cjlast) s = 1e2_dp

      ! Loop for updating the Jacobian with the current stepsize.
      do

         ! Initialize all error flags to zero.
         ierj = 0
         ires = 0
         iernew = 0

         ! Predict the solution and derivative and compute the tolerance for the Newton
         ! iteration.
         y = phi(:, 1)
         ydot = zero
         do j = 2, kp1
            y = y + phi(:, j)
            ydot = ydot + gama(j)*phi(:, j)
         end do

         pnorm = ddwnrm(neq, y, wt)
         tolnew = 100*uround*pnorm

         ! Call RES to initialize DELTA.
         call problem%residual(t, y, ydot, cj, delta, ires)
         stats%nre = stats%nre + 1
         if (ires < 0) then
            call dnedd_failure(ires, ierj, idid, iernls, jcalc)
            return
         end if

         ! If indicated, reevaluate the iteration matrix
         ! J = dG/dY + CJ*dG/dYPRIME (where G(X,Y,YPRIME)=0).
         ! Set JCALC to 0 as an indicator that this has been done.
         if (jcalc == -1) then
            stats%nje = stats%nje + 1
            jcalc = 0
            call dmatd(neq, t, y, ydot, delta, cj, h, ierj, wt, e, rwm, iwm, problem, &
                       stats, ires, uround)
            cjold = cj
            s = 1e2_dp
            if (ires < 0 .or. ierj /= 0) then
               call dnedd_failure(ires, ierj, idid, iernls, jcalc)
               return
            end if
         end if

         ! Call the nonlinear Newton solver.
         temp1 = 2/(one + cj/cjold)
         call dnsd(t, y, ydot, neq, problem, stats, wt, delta, e, rwm, iwm, cj, &
                   epscon, s, temp1, tolnew, muldel, maxit, ires, iernew)

         if (.not. (iernew > 0 .and. jcalc /= 0)) exit

         ! The Newton iteration had a recoverable failure with an old
         ! iteration matrix. Retry the step with a new iteration matrix.
         jcalc = -1

      end do

      if (iernew /= 0) then
         call dnedd_failure(ires, ierj, idid, iernls, jcalc)
         return
      end if

      ! The Newton iteration has converged. If nonnegativity of
      ! solution is required, set the solution nonnegative, if the
      ! perturbation to do it is small enough. If the change is too
      ! large, then consider the corrector iteration to have failed.
      if (nonneg /= 0) then
         delta = min(y, zero)
         delnorm = ddwnrm(neq, delta, wt)
         if (delnorm > epscon) then
            call dnedd_failure(ires, ierj, idid, iernls, jcalc)
            return
         end if
         e = e - delta
      end if

      jcalc = 1

   end subroutine dnedd

   pure subroutine dnedd_failure(ires, ierj, idid, iernls, jcalc)
   !! Exit of [[dnedd]] without convergence, or with a singular iteration matrix: sets
   !! `iernls` and `idid` accordingly, and marks the Jacobian as outdated.

      integer, intent(in) :: ires
         !! Error flag from `res`.
      integer, intent(in) :: ierj
         !! Error flag from the matrix factorization.
      integer, intent(inout) :: idid
         !! Completion flag.
      integer, intent(out) :: iernls
         !! Error flag for the nonlinear solver.
      integer, intent(out) :: jcalc
         !! Flag set to `1` (Jacobian outdated).

      if (ires <= -2) then
         iernls = -1
         idid = -11
      else
         iernls = 1
         if (ires < 0) idid = -10
         if (ierj /= 0) idid = -8
      end if
      jcalc = 1

   end subroutine dnedd_failure

   subroutine dnsd( &
      t, y, ydot, neq, problem, stats, wt, &
      delta, e, rwm, iwm, cj, epscon, &
      s, confac, tolnew, muldel, maxit, ires, iernew)
   !! This routine solves a nonlinear system of algebraic equations of the form:
   !!
   !!  $$ G(t, y, \dot{y}) = 0 $$
   !!
   !! for the unknown \(y\). The method used is a modified Newton scheme.


      real(dp), intent(in) :: t
         !! Independent variable.
      integer, intent(in) :: neq
         !! Problem size.
      real(dp), intent(inout) :: ydot(neq)
         !! Derivative of solution vector.
      real(dp), intent(inout) :: y(neq)
         !! Solution vector.
      class(dae_problem), intent(inout) :: problem
         !! The problem: residual routine.
      type(solver_statistics), intent(inout) :: stats
         !! Counters; `nni` and `nre` are updated.
      real(dp), intent(inout) :: wt(neq)
         !! Weights for error criterion.
      real(dp), intent(inout) :: delta(neq)
         !! Real work array.
      real(dp), intent(out) :: e(neq)
         !! Error accumulation vector.
      real(dp), intent(inout) :: rwm(*)
         !! Real workspace for the linear system solver.
      integer, intent(inout) :: iwm(*)
         !! Integer workspace for the linear system solver.
      real(dp), intent(in) :: cj
         !! Scalar used in forming the system Jacobian.
      real(dp), intent(in) :: epscon
         !! Tolerance for convergence of the Newton iteration.
      real(dp), intent(inout) :: s
         !! Convergence factor for the Newton iteration. `s=rate/(1 - rate)`, where
         !! `rate` is the estimated rate of convergence of the Newton iteration.
      real(dp), intent(in) :: confac
         !! Residual scale factor to improve convergence.
      real(dp), intent(in) :: tolnew
         !! Tolerance on the norm of the Newton correction in the alternative Newton
         !! convergence test.
      logical, intent(in) :: muldel
         !! Whether or not to multiply `delta` by `confac`.
      integer, intent(in) :: maxit
         !! Maximum number of Newton iterations allowed.
      integer, intent(inout) :: ires
         !! Error flag from `res`.
         !! If `ires == -1`, then `iernew = 1`.
         !! If `ires < -1`, then `iernew = -1`.
      integer, intent(out) :: iernew
         !! Error flag for the Newton iteration.
         !!  `0`: the Newton iteration converged.
         !!  `1`: recoverable error inside Newton iteration.
         !! `-1`: unrecoverable error inside Newton iteration.

      integer :: m
      real(dp) :: deltanorm, oldnorm, rate
      logical :: converged

      ! Initialize Newton counter M and accumulation vector E.
      m = 0
      e = zero

      ! Corrector loop.
      converged = .false.
      do

         stats%nni = stats%nni + 1

         ! If necessary, multiply residual by convergence factor.
         if (muldel) delta = delta*confac

         ! Compute a new iterate (back-substitution).
         ! Store the correction in DELTA.
         call dslvd(neq, delta, rwm, iwm)

         ! Update Y, E, and YDOT.
         y = y - delta
         e = e - delta
         ydot = ydot - cj*delta

         ! Test for convergence of the iteration.
         deltanorm = ddwnrm(neq, delta, wt)
         if (m == 0) then
            oldnorm = deltanorm
            if (deltanorm <= tolnew) then
               converged = .true.
               exit
            end if
         else
            rate = (deltanorm/oldnorm)**(one/m)
            if (rate > 0.9_dp) exit
            s = rate/(1 - rate)
         end if
         if (s*deltanorm <= epscon) then
            converged = .true.
            exit
         end if

         ! The corrector has not yet converged.
         ! Update M and test whether the maximum number of iterations have been tried.
         m = m + 1
         if (m >= maxit) exit

         ! Evaluate the residual, and go back to do another iteration.
         ires = 0
         call problem%residual(t, y, ydot, cj, delta, ires)
         stats%nre = stats%nre + 1
         if (ires < 0) exit

      end do

      if (converged) then
         iernew = 0
      else
         if (ires <= -2) then
            iernew = -1
         else
            iernew = 1
         end if
      end if

   end subroutine dnsd

   subroutine dnedk( &
      t, y, ydot, neq, problem, stats, solver, &
      h, wt, jstart, idid, phi, gama, savr, delta, e, &
      rwm, iwm, cj, cjold, cjlast, s, uround, epli, sqrtn, rsqrtn, &
      epscon, jcalc, jflag, kp1, nonneg, ntype, iernls)
   !! This routine solves a nonlinear system of algebraic equations of the form:
   !!
   !!  $$ G(t, y, \dot{y}) = 0 $$
   !!
   !! for the unknown \(y\). The method used is a matrix-free Newton scheme.


      real(dp), intent(in) :: t
         !! Independent variable.
      integer, intent(in) :: neq
         !! Problem size.
      real(dp), intent(inout) :: ydot(neq)
         !! Derivative of solution vector after successful step.
      real(dp), intent(inout) :: y(neq)
         !! Solution vector.
      class(dae_problem), intent(inout) :: problem
         !! The problem: residual, preconditioner setup and solve routines.
      type(solver_statistics), intent(inout) :: stats
         !! Counters.
      class(linear_solver), intent(inout) :: solver
         !! Linear solver of the Newton iterations.
      real(dp), intent(in) :: h
         !! Step size.
      real(dp), intent(inout) :: wt(neq)
         !! Weights for error control.
      integer, intent(in) :: jstart ! @todo: ? convert to logical
         !! Flag indicating whether this is the first call to this routine.
         !! If `jstart = 0`, then this is the first call, otherwise it is not.
      integer, intent(inout) :: idid
         !! Completion flag.
      real(dp), intent(out) :: savr(neq)
         !! Saved residual vector.
      real(dp), intent(inout) :: delta(neq)
         !! Real workspace.
      real(dp), intent(out) :: e(neq)
         !! Error accumulation vector.
      real(dp), intent(inout) :: rwm(*)
         !! Real workspace for the linear system solver.
      integer, intent(inout) :: iwm(*)
         !! Integer workspace for the linear system solver.
      real(dp), intent(in) :: cj
         !! Scalar used in forming the system Jacobian.
      real(dp), intent(inout) :: cjold
         !! Value of `cj` as of the last call to [[dmatd]]. Accounts for changes in `cj`
         !! needed to decide whether to call [[dmatd]].
      real(dp), intent(in) :: cjlast
         !! Previous value of `cj`.
      real(dp), intent(inout) :: s
         !! Convergence factor for the Newton iteration. See [[dnsk]] for details. On the
         !! first Newton iteration with an updated preconditioner, `s = 100`. The value of
         !! `s` is preserved from call to call so that the rate estimate from a previous
         !! step can be applied to the current step.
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
      integer, intent(inout) :: jcalc
         !! Flag indicating whether the Jacobian matrix needs to be updated.
         !! `-1`: call [[dmatd]] to update the Jacobian matrix.
         !!  `0`: Jacobian matrix is up-to-date.
         !!  `1`: Jacobian matrix is outdated, but [[dmatd]] will not be called unless
         !!  `jcalc` is set to `-1`.
      integer, intent(in) :: jflag
         !! Flag indicating whether a `jac` routine is supplied by the user.
      integer, intent(in) :: kp1
         !! The current order + 1. Updated across calls.
      real(dp), intent(in) :: gama(kp1)
         !! Array used to predict `y` and `ydot`.
      real(dp), intent(in) :: phi(neq, kp1)
         !! Array of divided differences used by the Newton iteration.
      integer, intent(in) :: nonneg
         !! Flag indicating whether nonnegativity constraints are imposed on the solution.
         !! `0`: no nonnegativity constraints.
         !! `1`: nonnegativity constraints are imposed.
      integer, intent(in) :: ntype
         !! Type of the nonlinear solver.
         !! `1`: modified Newton with iterative linear solver.
         !! `2`: modified Newton with user-supplied linear solver.
      integer, intent(out) :: iernls
         !! Error flag for the nonlinear solver.
         !!  `0`: nonlinear solver converged.
         !!  `1`: recoverable error inside non-linear solver.
         !! `-1`: unrecoverable error inside non-linear solver.

      logical, parameter :: muldel = .false.
      integer, parameter :: maxit = 4
      real(dp), parameter :: xrate = 0.25_dp
      integer :: iernew, ierpj, iersl, ires, j
      real(dp) :: deltanorm, epslin, temp1, temp2, tolnew

      ! Verify that this is the correct subroutine.
      if (ntype /= 1) then
         iernls = -1
         idid = -15
         jcalc = 1
         return
      end if

      ! If this is the first step, perform initializations.
      if (jstart == 0) then
         cjold = cj
         jcalc = -1
         s = 1e2_dp
      end if

      ! Perform all other initializations.
      iernls = 0

      ! Decide whether to update the preconditioner.
      if (jflag /= 0) then
         temp1 = (one - xrate)/(one + xrate)
         temp2 = 1/temp1
         if ((cj/cjold < temp1) .or. (cj/cjold > temp2)) jcalc = -1
         if (cj /= cjlast) s = 1e2_dp
      else
         jcalc = 0
      end if

      ! Loop for updating the preconditioner with the current stepsize.
      do

         ! Initialize all error flags to zero.
         ierpj = 0
         ires = 0
         iersl = 0
         iernew = 0

         ! Predict the solution and derivative and compute the tolerance for the Newton
         ! iteration.
         y = phi(:, 1)
         ydot = zero
         do j = 2, kp1
            y = y + phi(:, j)
            ydot = ydot + gama(j)*phi(:, j)
         end do

         epslin = epli*epscon
         tolnew = epslin

         ! Call RES to initialize DELTA.
         call problem%residual(t, y, ydot, cj, delta, ires)
         stats%nre = stats%nre + 1
         if (ires < 0) then
            call dnedk_failure(ires, ierpj, iersl, idid, iernls, jcalc)
            return
         end if

         ! If indicated, update the preconditioner.
         ! Set JCALC to 0 as an indicator that this has been done.
         if (jcalc == -1) then
            jcalc = 0
            call problem%psetup(t, y, ydot, wt, delta, e, h, cj, ires, ierpj)
            stats%nje = stats%nje + 1
            cjold = cj
            s = 1e2_dp
            if (ires < 0 .or. ierpj /= 0) then
               call dnedk_failure(ires, ierpj, iersl, idid, iernls, jcalc)
               return
            end if
         end if

         ! Call the nonlinear Newton solver.
         call dnsk(t, y, ydot, neq, problem, stats, wt, savr, &
                   delta, e, rwm, iwm, cj, sqrtn, rsqrtn, epslin, epscon, &
                   s, one, tolnew, muldel, maxit, ires, iersl, iernew)

         if (.not. (iernew > 0 .and. jcalc /= 0)) exit

         ! The Newton iteration had a recoverable failure with an old
         ! preconditioner. Retry the step with a new preconditioner.
         jcalc = -1

      end do

      if (iernew /= 0) then
         call dnedk_failure(ires, ierpj, iersl, idid, iernls, jcalc)
         return
      end if

      ! The Newton iteration has converged. If nonnegativity of solution is required, set
      ! the solution nonnegative, if the perturbation to do it is small enough. If the
      ! change is too large, then consider the corrector iteration to have failed.
      if (nonneg /= 0) then
         delta = min(y, zero)
         deltanorm = ddwnrm(neq, delta, wt)
         if (deltanorm > epscon) then
            call dnedk_failure(ires, ierpj, iersl, idid, iernls, jcalc)
            return
         end if
         e = e - delta
      end if

      jcalc = 1

   end subroutine dnedk

   pure subroutine dnedk_failure(ires, ierpj, iersl, idid, iernls, jcalc)
   !! Exit of [[dnedk]] without convergence, or with a failure of the preconditioner:
   !! sets `iernls` and `idid` accordingly, and marks the preconditioner as outdated.

      integer, intent(in) :: ires
         !! Error flag from `res`.
      integer, intent(in) :: ierpj
         !! Error flag from the preconditioner setup.
      integer, intent(in) :: iersl
         !! Error flag from the linear solver.
      integer, intent(inout) :: idid
         !! Completion flag.
      integer, intent(out) :: iernls
         !! Error flag for the nonlinear solver.
      integer, intent(out) :: jcalc
         !! Flag set to `1` (preconditioner outdated).

      if ((ires <= -2) .or. (iersl < 0)) then
         iernls = -1
         if (ires <= -2) idid = -11
         if (iersl < 0) idid = -13
      else
         iernls = 1
         if (ires == -1) idid = -10
         if (ierpj /= 0) idid = -5
         if (iersl > 0) idid = -14
      end if
      jcalc = 1

   end subroutine dnedk_failure

   subroutine dnsk( &
      t, y, ydot, neq, problem, stats, wt, &
      savr, delta, e, rwm, iwm, cj, sqrtn, rsqrtn, epslin, epscon, &
      s, confac, tolnew, muldel, maxit, ires, iersl, iernew)
   !! This routines solves a nonlinear system of algebraic equations of the form:
   !!
   !!  $$ G(t, y, \dot{y}) = 0 $$
   !!
   !! for the unknown \(y\). The method used is a modified Newton scheme.


      real(dp), intent(in) :: t
         !! Independent variable.
      integer, intent(in) :: neq
         !! Problem size.
      real(dp), intent(inout) :: ydot(neq)
         !! Derivative of solution vector.
      real(dp), intent(inout) :: y(neq)
         !! Solution vector.
      class(dae_problem), intent(inout) :: problem
         !! The problem: residual and preconditioner solve routines.
      type(solver_statistics), intent(inout) :: stats
         !! Counters.
      real(dp), intent(inout) :: wt(neq)
         !! Weights for error control (`ewt` in the driver, `wght` in Krylov routines).
      real(dp), intent(out) :: savr(neq)
         !! Saved residual vector.
      real(dp), intent(inout) :: delta(neq)
         !! Real workspace.
      real(dp), intent(out) :: e(neq)
         !! Error accumulation vector.
      real(dp), intent(inout) :: rwm(*)
         !! Real workspace for the linear system solver.
      integer, intent(inout) :: iwm(*)
         !! Integer workspace for the linear system solver.
      real(dp), intent(in) :: cj
         !! Scalar used in forming the system Jacobian.
      real(dp), intent(in) :: sqrtn
         !! Square root of `neq`.
      real(dp), intent(in) :: rsqrtn
         !! Reciprocal of square root of `neq`.
      real(dp), intent(in) :: epslin
         !! Tolerance for linear system solver.
      real(dp), intent(in) :: epscon
         !! Tolerance for convergence of the Newton iteration.
      real(dp), intent(inout) :: s
         !! Convergence factor for the Newton iteration. `s=rate/(1 - rate)`, where
         !! `rate` is the estimated rate of convergence of the Newton iteration.
         !! The closer `rate` is to 0, the faster the Newton iteration is converging.
         !! the closer `rate` is to 1, the slower the Newton iteration is converging.
      real(dp), intent(in) :: confac
         !! Residual scale factor to improve convergence.
      real(dp), intent(in) :: tolnew
         !! Tolerance on the norm of the Newton correction in the alternative Newton
         !! convergence test.
      logical, intent(in) :: muldel
         !! Whether or not to multiply `delta` by `confac`.
      integer, intent(in) :: maxit
         !! Maximum number of Newton iterations allowed.
      integer, intent(inout) :: ires
         !! Error flag from `res`. If `ires < -1`, then `iernew = -1`.
      integer, intent(out) :: iersl
         !! Error flag from the linear system solver. See [[dslvk]] for details.
         !! If `iersl < 0`, then `iernew = -1`.
         !! If `iersl == 1`, then `iernew = 1`.
      integer, intent(out) :: iernew
         !! Error flag for the Newton iteration.
         !!  `0`: the Newton iteration converged.
         !!  `1`: recoverable error inside Newton iteration.
         !! `-1`: unrecoverable error inside Newton iteration.

      integer :: m
      real(dp) :: deltanorm, oldnorm, rate, rhok
      logical :: converged

      ! Initialize Newton counter M and accumulation vector E.
      m = 0
      e = zero

      ! Corrector loop.
      converged = .false.
      do
         stats%nni = stats%nni + 1

         ! If necessary, multiply residual by convergence factor.
         if (muldel) delta = delta*confac

         ! Save residual in SAVR.
         savr = delta

         ! Compute a new iterate. Store the correction in DELTA.
         call dslvk(neq, y, t, ydot, savr, delta, wt, rwm, iwm, problem, stats, &
                    ires, iersl, cj, epslin, sqrtn, rsqrtn, rhok)
         if ((ires /= 0) .or. (iersl /= 0)) exit

         ! Update Y, E, and YDOT.
         y = y - delta
         e = e - delta
         ydot = ydot - cj*delta

         ! Test for convergence of the iteration.
         deltanorm = ddwnrm(neq, delta, wt)
         if (m == 0) then
            oldnorm = deltanorm
            if (deltanorm <= tolnew) then
               converged = .true.
               exit
            end if
         else
            rate = (deltanorm/oldnorm)**(one/m)
            if (rate > 0.9_dp) exit
            s = rate/(one - rate)
         end if

         if (s*deltanorm <= epscon) then
            converged = .true.
            exit
         end if

         ! The corrector has not yet converged. Update M and test whether
         ! the maximum number of iterations have been tried.
         m = m + 1
         if (m >= maxit) exit

         ! Evaluate the residual, and go back to do another iteration.
         ires = 0
         call problem%residual(t, y, ydot, cj, delta, ires)
         stats%nre = stats%nre + 1
         if (ires < 0) exit

      end do

      if (converged) then
         iernew = 0
      else
         if ((ires <= -2) .or. (iersl < 0)) then
            iernew = -1
         else
            iernew = 1
         end if
      end if

   end subroutine dnsk

end module daskr_nonlinear
