!-----------------------------------------------------------------------------------------
! Adapted from original Fortran code in `original/solver/ddaskr.f`
!-----------------------------------------------------------------------------------------

module daskr_nonlinear
!! The corrector of the integration step: a modified Newton iteration, with a direct or a
!! Krylov linear solver (DNEDD/DNSD and DNEDK/DNSK in DASKR).

   use daskr_kinds, only: dp, zero, one
   use daskr_problem, only: dae_problem
   use daskr_statistics, only: solver_statistics
   use daskr_norms, only: ddwnrm
   use daskr_linear_solver, only: linear_solver
   implicit none
   private

   public :: nonlinear_solve

contains

   subroutine nonlinear_solve( &
      t, y, ydot, neq, problem, stats, solver, h, wt, jstart, idid, phi, gama, savr, &
      delta, e, cj, cjlast, s, uround, epli, epscon, jcalc, kp1, nonneg, iernls)
   !! This routine solves a nonlinear system of algebraic equations of the form:
   !!
   !!  $$ G(t, y, \dot{y}) = 0 $$
   !!
   !! for the unknown \(y\). The method used is a modified Newton scheme. The iteration
   !! matrix (direct method) or the preconditioner (Krylov method) is set up again if
   !! `cj` changed too much since the last setup, or if the iteration failed with an old
   !! one.
   !!
   !! The direct and the Krylov methods differ in these points, as in DASKR:
   !!
   !! * the tolerance of the first iteration: `100*uround*norm(y)` (direct) or
   !!   `epli*epscon` (Krylov);
   !! * on the first step, the Krylov method also sets `s = 100`;
   !! * the Newton step of the direct method is multiplied by `2/(1 + cj/cjold)`, to
   !!   account for the change of `cj` since the matrix was evaluated;
   !! * the Krylov method saves the residual in `savr` (for the direct method, `savr`
   !!   is the same array as `delta` in the work array of DASKR);
   !! * the failure code of a setup: `-8` (singular matrix) or `-5` (preconditioner).

      real(dp), intent(in) :: t
         !! Independent variable.
      integer, intent(in) :: neq
         !! Problem size.
      real(dp), intent(inout) :: y(neq)
         !! Solution vector.
      real(dp), intent(inout) :: ydot(neq)
         !! Derivative of solution vector.
      class(dae_problem), intent(inout) :: problem
         !! The problem: residual, Jacobian or preconditioner routines.
      type(solver_statistics), intent(inout) :: stats
         !! Counters.
      class(linear_solver), intent(inout) :: solver
         !! Linear solver of the Newton iterations. Its `cj_setup` is the value of `cj`
         !! at the last setup (`cjold` in DASKR).
      real(dp), intent(in) :: h
         !! Step size.
      real(dp), intent(inout) :: wt(neq)
         !! Weights for error control.
      integer, intent(in) :: jstart
         !! Flag indicating whether this is the first call to this routine.
         !! If `jstart = 0`, then this is the first call, otherwise it is not.
      integer, intent(inout) :: idid
         !! Completion flag.
      integer, intent(in) :: kp1
         !! The current order + 1. Updated across calls.
      real(dp), intent(in) :: phi(neq, kp1)
         !! Array of divided differences used by the predictor.
      real(dp), intent(in) :: gama(kp1)
         !! Array used to predict `y` and `ydot`.
      real(dp), intent(inout) :: savr(neq)
         !! Saved residual vector (Krylov method).
      real(dp), intent(inout) :: delta(neq)
         !! Real workspace.
      real(dp), intent(out) :: e(neq)
         !! Error accumulation vector.
      real(dp), intent(in) :: cj
         !! Scalar used in forming the system Jacobian.
      real(dp), intent(in) :: cjlast
         !! Previous value of `cj`.
      real(dp), intent(inout) :: s
         !! Convergence factor for the Newton iteration. See [[newton_iterate]]. On the
         !! first Newton iteration with an updated matrix or preconditioner, `s = 100`.
         !! The value of `s` is preserved from call to call so that the rate estimate
         !! from a previous step can be applied to the current step.
      real(dp), intent(in) :: uround
         !! Unit roundoff.
      real(dp), intent(in) :: epli
         !! Convergence test constant for the Krylov iterations (not the same as
         !! `epslin`, the tolerance of the linear solver).
      real(dp), intent(in) :: epscon
         !! Tolerance for convergence of the Newton iteration.
      integer, intent(inout) :: jcalc
         !! Flag used to determine when to update the matrix or the preconditioner.
         !! `jcalc = -1`: call `solver%setup` to update it.
         !! `jcalc = 0`: it was updated for the current step.
         !! `jcalc = 1`: it is from a previous step.
      integer, intent(in) :: nonneg
         !! Flag indicating whether nonnegativity constraints are imposed on the
         !! solution. `0`: no constraints; `1`: constraints are imposed.
      integer, intent(out) :: iernls
         !! Error flag for the nonlinear solver.
         !! `0`: nonlinear solver converged.
         !! `1`: recoverable error inside the nonlinear solver.
         !! `-1`: unrecoverable error inside the nonlinear solver.

      integer, parameter :: maxit = 4
      real(dp), parameter :: xrate = 0.25_dp
      integer :: ierj, iernew, iersl, ires, j
      real(dp) :: confac, deltanorm, epslin, pnorm, temp1, temp2, tolnew

      ! If this is the first step, perform initializations.
      if (jstart == 0) then
         solver%cj_setup = cj
         jcalc = -1
         if (solver%iterative) s = 1e2_dp
      end if

      ! Perform all other initializations.
      iernls = 0

      ! Decide whether a new iteration matrix or preconditioner is needed. Without a
      ! preconditioner setup (Krylov method with `info(15) = 0`), never.
      if (solver%has_setup) then
         temp1 = (one - xrate)/(one + xrate)
         temp2 = 1/temp1
         if ((cj/solver%cj_setup < temp1) .or. (cj/solver%cj_setup > temp2)) jcalc = -1
         if (cj /= cjlast) s = 1e2_dp
      else
         jcalc = 0
      end if

      ! Loop for updating the matrix or the preconditioner with the current stepsize.
      do

         ! Initialize all error flags to zero.
         ierj = 0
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

         ! (`epli` is not set for the direct method.)
         if (solver%iterative) then
            epslin = epli*epscon
            tolnew = epslin
         else
            epslin = zero
            pnorm = ddwnrm(neq, y, wt)
            tolnew = 100*uround*pnorm
         end if

         ! Call RES to initialize DELTA.
         call problem%residual(t, y, ydot, cj, delta, ires)
         stats%nre = stats%nre + 1
         if (ires < 0) then
            call nonlinear_failure(solver%iterative, ires, ierj, iersl, idid, iernls, &
                                   jcalc)
            return
         end if

         ! If indicated, reevaluate the iteration matrix J = dG/dY + CJ*dG/dYPRIME
         ! (where G(X,Y,YPRIME)=0), or update the preconditioner. Set JCALC to 0 as an
         ! indicator that this has been done.
         if (jcalc == -1) then
            jcalc = 0
            call solver%setup(problem, stats, t, y, ydot, delta, wt, e, cj, h, uround, &
                              ires, ierj)
            solver%cj_setup = cj
            s = 1e2_dp
            if (ires < 0 .or. ierj /= 0) then
               call nonlinear_failure(solver%iterative, ires, ierj, iersl, idid, &
                                      iernls, jcalc)
               return
            end if
         end if

         ! Call the nonlinear Newton solver.
         confac = one
         if (.not. solver%iterative) confac = 2/(one + cj/solver%cj_setup)
         call newton_iterate(t, y, ydot, neq, problem, stats, solver, wt, savr, delta, &
                             e, cj, epslin, epscon, s, confac, tolnew, maxit, ires, &
                             iersl, iernew)

         if (.not. (iernew > 0 .and. jcalc /= 0)) exit

         ! The Newton iteration had a recoverable failure with an old iteration matrix
         ! or preconditioner. Retry the step with a new one.
         jcalc = -1

      end do

      if (iernew /= 0) then
         call nonlinear_failure(solver%iterative, ires, ierj, iersl, idid, iernls, jcalc)
         return
      end if

      ! The Newton iteration has converged. If nonnegativity of solution is required, set
      ! the solution nonnegative, if the perturbation to do it is small enough. If the
      ! change is too large, then consider the corrector iteration to have failed.
      if (nonneg /= 0) then
         delta = min(y, zero)
         deltanorm = ddwnrm(neq, delta, wt)
         if (deltanorm > epscon) then
            call nonlinear_failure(solver%iterative, ires, ierj, iersl, idid, iernls, &
                                   jcalc)
            return
         end if
         e = e - delta
      end if

      jcalc = 1

   end subroutine nonlinear_solve

   pure subroutine nonlinear_failure(iterative, ires, ierj, iersl, idid, iernls, jcalc)
   !! Sets the error flags after a failure of the nonlinear solver.

      logical, intent(in) :: iterative
         !! `.true.` for a Krylov method.
      integer, intent(in) :: ires
         !! Error flag of the residual.
      integer, intent(in) :: ierj
         !! Error flag of the setup: singular matrix (direct method) or failed
         !! preconditioner setup (Krylov method).
      integer, intent(in) :: iersl
         !! Error flag of the linear solver (Krylov method; always `0` for the direct
         !! method).
      integer, intent(inout) :: idid
         !! Completion flag.
      integer, intent(out) :: iernls
         !! Error flag for the nonlinear solver: `1` recoverable, `-1` unrecoverable.
      integer, intent(out) :: jcalc
         !! Flag used to determine when to update the matrix or the preconditioner.

      if ((ires <= -2) .or. (iersl < 0)) then
         iernls = -1
         if (ires <= -2) idid = -11
         if (iersl < 0) idid = -13
      else
         iernls = 1
         if (ires == -1) idid = -10
         if (ierj /= 0) then
            if (iterative) then
               idid = -5
            else
               idid = -8
            end if
         end if
         if (iersl > 0) idid = -14
      end if
      jcalc = 1

   end subroutine nonlinear_failure

   subroutine newton_iterate( &
      t, y, ydot, neq, problem, stats, solver, wt, savr, delta, e, cj, epslin, epscon, &
      s, confac, tolnew, maxit, ires, iersl, iernew)
   !! This routine solves a nonlinear system of algebraic equations of the form:
   !!
   !!  $$ G(t, y, \dot{y}) = 0 $$
   !!
   !! for the unknown \(y\). The method used is a modified Newton scheme.

      real(dp), intent(in) :: t
         !! Independent variable.
      integer, intent(in) :: neq
         !! Problem size.
      real(dp), intent(inout) :: y(neq)
         !! Solution vector.
      real(dp), intent(inout) :: ydot(neq)
         !! Derivative of solution vector.
      class(dae_problem), intent(inout) :: problem
         !! The problem: residual and preconditioner routines.
      type(solver_statistics), intent(inout) :: stats
         !! Counters; `nni`, `nre` and those of the linear solver are updated.
      class(linear_solver), intent(inout) :: solver
         !! Linear solver of the Newton iterations.
      real(dp), intent(inout) :: wt(neq)
         !! Weights for error criterion.
      real(dp), intent(inout) :: savr(neq)
         !! Saved residual vector (Krylov method).
      real(dp), intent(inout) :: delta(neq)
         !! Real workspace.
      real(dp), intent(out) :: e(neq)
         !! Error accumulation vector.
      real(dp), intent(in) :: cj
         !! Scalar used in forming the system Jacobian.
      real(dp), intent(in) :: epslin
         !! Tolerance for linear system solver (Krylov method).
      real(dp), intent(in) :: epscon
         !! Tolerance for convergence of the Newton iteration.
      real(dp), intent(inout) :: s
         !! Convergence factor for the Newton iteration. `s = rate/(1 - rate)`, where
         !! `rate` is the estimated rate of convergence of the Newton iteration.
         !! The closer `rate` is to 0, the faster the Newton iteration is converging;
         !! the closer `rate` is to 1, the slower the Newton iteration is converging.
      real(dp), intent(in) :: confac
         !! Residual scale factor to improve convergence (direct method).
      real(dp), intent(in) :: tolnew
         !! Tolerance on the norm of the Newton correction in the first iteration.
      integer, intent(in) :: maxit
         !! Maximum number of Newton iterations allowed.
      integer, intent(inout) :: ires
         !! Error flag from the residual.
      integer, intent(out) :: iersl
         !! Error flag from the linear solver.
      integer, intent(out) :: iernew
         !! Error flag for the Newton iteration.
         !! `0`: the Newton iteration converged.
         !! `1`: recoverable error inside the Newton iteration.
         !! `-1`: unrecoverable error inside the Newton iteration.

      integer :: m
      real(dp) :: deltanorm, oldnorm, rate
      logical :: converged

      ! Initialize Newton counter M and accumulation vector E.
      m = 0
      e = zero
      iersl = 0

      ! Corrector loop.
      converged = .false.
      do
         stats%nni = stats%nni + 1

         if (solver%iterative) then
            ! Save residual in SAVR.
            savr = delta
         else
            ! Multiply residual by convergence factor.
            delta = delta*confac
         end if

         ! Compute a new iterate. Store the correction in DELTA.
         call solver%solve(problem, stats, t, y, ydot, savr, delta, wt, cj, epslin, &
                           ires, iersl)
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

   end subroutine newton_iterate

end module daskr_nonlinear
