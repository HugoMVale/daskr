module daskr_nonlinear
!! The corrector of the integration step: a modified Newton iteration, with a direct or a
!! Krylov linear solver (DNEDD/DNSD and DNEDK/DNSK in DASKR).

   use daskr_kinds, only: dp, zero, one
   use daskr_problem, only: dae_problem
   use daskr_stats, only: daskr_statistics
   use daskr_norms, only: weighted_rms_norm
   use daskr_linear_solver, only: linear_solver
   use daskr_status_codes, only: DASKR_CALLBACK_RECOVERABLE, DASKR_CALLBACK_STOP, &
      DASKR_KRYLOV_FAILED, DASKR_PRECONDITIONER_FAILED, DASKR_PRECONDITIONER_SPACE, &
      DASKR_PSOLVE_FAILED, DASKR_SINGULAR_MATRIX
   implicit none
   private

   public :: newton_state, newton_init, nonlinear_solve

   type :: newton_state
   !! State of the Newton iteration that is kept between the steps.
      real(dp) :: s = zero
         !! Convergence factor for the Newton iteration. See `newton_iterate`. The value
         !! is preserved from step to step, so that the rate estimate from a previous step
         !! can be applied to the current step.
      integer :: jcalc = 0
         !! Flag used to determine when to update the matrix or the preconditioner.
         !! `-1`: call `solver%setup` to update it; `0`: it was updated for the current
         !! step; `1`: it is from a previous step.
      real(dp), allocatable :: savr(:)
         !! Saved residual vector (Krylov method).
      real(dp), allocatable :: delta(:)
         !! Residual and Newton correction; also a work array of the step.
      real(dp), allocatable :: e(:)
         !! Error accumulation vector.
   end type newton_state

contains

   pure subroutine newton_init(newton, neq, ierr)
   !! Allocates the arrays of `newton` for a problem of size `neq`, and sets all values to
   !! zero.
      type(newton_state), intent(out) :: newton
         !! State of the Newton iteration.
      integer, intent(in) :: neq
         !! Problem size.
      integer, intent(out) :: ierr
         !! `0` success; `1` out of memory. After an error the arrays are not allocated.

      allocate (newton%savr(neq), newton%delta(neq), newton%e(neq), stat=ierr)
      if (ierr /= 0) then
         ierr = 1
         if (allocated(newton%savr)) deallocate (newton%savr)
         if (allocated(newton%delta)) deallocate (newton%delta)
         if (allocated(newton%e)) deallocate (newton%e)
         return
      end if
      newton%savr = zero
      newton%delta = zero
      newton%e = zero
   end subroutine newton_init

   impure subroutine nonlinear_solve(t, y, ydot, neq, problem, stats, solver, h, wt, &
                                     first_step, idid, phi, gama, newton, cj, cjlast, &
                                     uround, epli, epscon, kp1, nonneg, iernls)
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
      type(daskr_statistics), intent(inout) :: stats
         !! Counters.
      type(linear_solver), intent(inout) :: solver
         !! Linear solver of the Newton iterations. Its `cj_setup` is the value of `cj`
         !! at the last setup (`cjold` in DASKR).
      real(dp), intent(in) :: h
         !! Step size.
      real(dp), intent(inout) :: wt(neq)
         !! Weights for error control.
      logical, intent(in) :: first_step
         !! This is the first step (`jstart = 0` in DASKR).
      integer, intent(inout) :: idid
         !! Completion flag.
      integer, intent(in) :: kp1
         !! The current order + 1. Updated across calls.
      real(dp), intent(in) :: phi(neq, kp1)
         !! Array of divided differences used by the predictor.
      real(dp), intent(in) :: gama(kp1)
         !! Array used to predict `y` and `ydot`.
      type(newton_state), intent(inout) :: newton
         !! State of the Newton iteration: `s` (on the first Newton iteration with an
         !! updated matrix or preconditioner, `s = 100`), `jcalc` (flag used to determine
         !! when to update the matrix or the preconditioner), `savr`, `delta` and `e`.
      real(dp), intent(in) :: cj
         !! Scalar used in forming the system Jacobian.
      real(dp), intent(in) :: cjlast
         !! Previous value of `cj`.
      real(dp), intent(in) :: uround
         !! Unit roundoff.
      real(dp), intent(in) :: epli
         !! Convergence test constant for the Krylov iterations (not the same as
         !! `epslin`, the tolerance of the linear solver).
      real(dp), intent(in) :: epscon
         !! Tolerance for convergence of the Newton iteration.
      logical, intent(in) :: nonneg
         !! Impose nonnegativity constraints on the solution.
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
      if (first_step) then
         solver%cj_setup = cj
         newton%jcalc = -1
         if (solver%iterative) newton%s = 1e2_dp
      end if

      ! Perform all other initializations.
      iernls = 0

      ! Decide whether a new iteration matrix or preconditioner is needed. Without a
      ! preconditioner setup (Krylov method with `info(15) = 0`), never.
      if (solver%has_setup) then
         temp1 = (one - xrate)/(one + xrate)
         temp2 = 1/temp1
         if ((cj/solver%cj_setup < temp1) .or. (cj/solver%cj_setup > temp2)) then
            newton%jcalc = -1
         end if
         if (cj /= cjlast) newton%s = 1e2_dp
      else
         newton%jcalc = 0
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
            pnorm = weighted_rms_norm(neq, y, wt)
            tolnew = 100*uround*pnorm
         end if

         ! Call RES to initialize DELTA.
         call problem%residual(t, y, ydot, cj, newton%delta, ires)
         stats%nre = stats%nre + 1
         if (ires < 0) then
            call nonlinear_failure(solver%iterative, ires, ierj, iersl, idid, iernls, &
                                   newton%jcalc)
            return
         end if

         ! If indicated, reevaluate the iteration matrix J = dG/dY + CJ*dG/dYPRIME
         ! (where G(X,Y,YPRIME)=0), or update the preconditioner. Set JCALC to 0 as an
         ! indicator that this has been done.
         if (newton%jcalc == -1) then
            newton%jcalc = 0
            call solver%setup(problem, stats, t, y, ydot, newton%delta, wt, cj, h, ires, &
                              ierj)
            solver%cj_setup = cj
            newton%s = 1e2_dp
            if (ires < 0 .or. ierj /= 0) then
               call nonlinear_failure(solver%iterative, ires, ierj, iersl, idid, &
                                      iernls, newton%jcalc)
               return
            end if
         end if

         ! Call the nonlinear Newton solver.
         confac = one
         if (.not. solver%iterative) confac = 2/(one + cj/solver%cj_setup)
         call newton_iterate(t, y, ydot, neq, problem, stats, solver, wt, newton, cj, &
                             epslin, epscon, confac, tolnew, maxit, ires, iersl, &
                             iernew)

         if (.not. (iernew > 0 .and. newton%jcalc /= 0)) exit

         ! The Newton iteration had a recoverable failure with an old iteration matrix
         ! or preconditioner. Retry the step with a new one.
         newton%jcalc = -1

      end do

      if (iernew /= 0) then
         call nonlinear_failure(solver%iterative, ires, ierj, iersl, idid, iernls, &
                                newton%jcalc)
         return
      end if

      ! The Newton iteration has converged. If nonnegativity of solution is required, set
      ! the solution nonnegative, if the perturbation to do it is small enough. If the
      ! change is too large, then consider the corrector iteration to have failed.
      if (nonneg) then
         newton%delta = min(y, zero)
         deltanorm = weighted_rms_norm(neq, newton%delta, wt)
         if (deltanorm > epscon) then
            call nonlinear_failure(solver%iterative, ires, ierj, iersl, idid, iernls, &
                                   newton%jcalc)
            return
         end if
         newton%e = newton%e - newton%delta
      end if

      newton%jcalc = 1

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
         if (ires <= -2) idid = DASKR_CALLBACK_STOP
         if (ires == -3) idid = DASKR_PRECONDITIONER_SPACE
         if (iersl < 0) idid = DASKR_PSOLVE_FAILED
      else
         iernls = 1
         if (ires == -1) idid = DASKR_CALLBACK_RECOVERABLE
         if (ierj /= 0) then
            if (iterative) then
               idid = DASKR_PRECONDITIONER_FAILED
            else
               idid = DASKR_SINGULAR_MATRIX
            end if
         end if
         if (iersl > 0) idid = DASKR_KRYLOV_FAILED
      end if
      jcalc = 1

   end subroutine nonlinear_failure

   impure subroutine newton_iterate(t, y, ydot, neq, problem, stats, solver, wt, newton, &
                                    cj, epslin, epscon, confac, tolnew, maxit, ires, &
                                    iersl, iernew)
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
      type(daskr_statistics), intent(inout) :: stats
         !! Counters; `nni`, `nre` and those of the linear solver are updated.
      type(linear_solver), intent(inout) :: solver
         !! Linear solver of the Newton iterations.
      real(dp), intent(inout) :: wt(neq)
         !! Weights for error criterion.
      type(newton_state), intent(inout) :: newton
         !! State of the Newton iteration: `s`, `savr`, `delta` and `e`. On entry, `delta`
         !! is the residual; on return, `e` is the accumulated correction. `s` is
         !! `rate/(1 - rate)`, where `rate` is the estimated rate of convergence of the
         !! Newton iteration. The closer `rate` is to 0, the faster the Newton iteration
         !! is converging; the closer `rate` is to 1, the slower it is converging.
      real(dp), intent(in) :: cj
         !! Scalar used in forming the system Jacobian.
      real(dp), intent(in) :: epslin
         !! Tolerance for linear system solver (Krylov method).
      real(dp), intent(in) :: epscon
         !! Tolerance for convergence of the Newton iteration.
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

      integer :: i, m
      real(dp) :: deltanorm, oldnorm, rate
      logical :: converged

      ! Initialize Newton counter M and accumulation vector E.
      m = 0
      newton%e = zero
      iersl = 0

      ! Corrector loop.
      converged = .false.
      do
         stats%nni = stats%nni + 1

         if (solver%iterative) then
            ! Save residual in SAVR.
            newton%savr = newton%delta
         else
            ! Multiply residual by convergence factor.
            do i = 1, neq
               newton%delta(i) = newton%delta(i)*confac
            end do
         end if

         ! Compute a new iterate. Store the correction in DELTA.
         call solver%solve(problem, stats, t, y, ydot, newton%savr, newton%delta, wt, &
                           cj, epslin, ires, iersl)
         if ((ires /= 0) .or. (iersl /= 0)) exit

         ! Update Y, E, and YDOT.
         do i = 1, neq
            y(i) = y(i) - newton%delta(i)
            newton%e(i) = newton%e(i) - newton%delta(i)
            ydot(i) = ydot(i) - cj*newton%delta(i)
         end do

         ! Test for convergence of the iteration.
         deltanorm = weighted_rms_norm(neq, newton%delta, wt)
         if (.not. (deltanorm <= huge(one))) exit ! NaN: a recoverable failure
         if (m == 0) then
            oldnorm = deltanorm
            if (deltanorm <= tolnew) then
               converged = .true.
               exit
            end if
         else
            rate = (deltanorm/oldnorm)**(one/m)
            if (rate > 0.9_dp) exit
            newton%s = rate/(one - rate)
         end if

         if (newton%s*deltanorm <= epscon) then
            converged = .true.
            exit
         end if

         ! The corrector has not yet converged. Update M and test whether
         ! the maximum number of iterations have been tried.
         m = m + 1
         if (m >= maxit) exit

         ! Evaluate the residual, and go back to do another iteration.
         ires = 0
         call problem%residual(t, y, ydot, cj, newton%delta, ires)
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
