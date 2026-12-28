module daskr_initial
!! Calculation of consistent initial conditions.

   use daskr_kinds, only: dp, zero, one
   use daskr_status_codes, only: DASKR_INITIAL_CONDITIONS_FAILED, &
      DASKR_PRECONDITIONER_SPACE, DASKR_STEP_TAKEN
   use daskr_problem, only: dae_problem
   use daskr_stats, only: daskr_statistics
   use daskr_norms, only: check_constraints, weighted_rms_norm
   use daskr_linear_solver, only: linear_solver
   use daskr_nonlinear, only: epcon, newton_state
   implicit none
   private

   public :: ic_options, ic_attempt
   public :: ic_solve, ic_update, ic_iterate, ic_newton, ic_line_search, ic_residual_norm

   type :: ic_options
   !! Options of the calculation. No procedure of this module changes them.
      integer :: mode = 0
         !! What is computed: `0` nothing, `1` `y` of the algebraic variables and `ydot`
         !! of the differential ones, `2` `y` (`info(11)`).
      integer :: mxnit = 5
         !! Maximum number of Newton iterations per Jacobian (or preconditioner)
         !! evaluation (`iwork(32)`).
      integer :: mxnj = 6
         !! Maximum number of Jacobian (or preconditioner) evaluations (`iwork(33)`).
      integer :: mxnh = 5
         !! Maximum number of values of the artificial step size `h` (`iwork(34)`).
      logical :: lsoff = .false.
         !! Turn off the line search (`iwork(35)`).
      real(dp) :: epin = 0.01_dp
         !! Convergence test factor of the Newton iteration: its tolerance is `epin*epcon`
         !! (`rwork(15)`).
      real(dp) :: stptol = zero
         !! Minimum scaled step of the line search (`rwork(14)`).
      logical :: constrained = .false.
         !! Check the constraints of `icnstr` (`info(10) = 1` or `3`).
      integer, allocatable :: icnstr(:)
         !! Types of the constraints of the variables, if `constrained` (`iwork(41:)`).
   end type ic_options

   type :: ic_attempt
   !! Values that are constant during one attempt of `ic_solve`, that is, one call of
   !! `ic_iterate`.
      real(dp) :: t = zero
         !! Independent variable.
      real(dp) :: h = zero
         !! Artificial step size: scaling factor in the iteration matrix.
      real(dp) :: cj = zero
         !! Scalar used in forming the system Jacobian: `1/h`, or `0` if `mode = 2`.
      real(dp) :: tscale = zero
         !! Scale factor in `t`, used in the stopping tests if positive: the distance
         !! `abs(tout - t)` from the initial to the first output point if all variables
         !! are differential (index 0), and `0` otherwise. If positive, the weighted
         !! norms are multiplied by `tscale*abs(cj)`.
      real(dp) :: epscon = zero
         !! Tolerance for convergence of the Newton iteration.
      real(dp) :: epslin = zero
         !! Tolerance of the Krylov linear solver; `0` for a direct method.
   end type ic_attempt

contains

   impure subroutine ic_solve(t, y, ydot, problem, stats, solver, options, id, epli, &
                              tscale, wt, skip_setup, h, phi, newton, ynew, ydotnew, &
                              idid)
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
   !! [[ic_iterate]] solves the resulting nonlinear system, with a direct or a Krylov
   !! linear solver (`solver%iterative`).
   !!
   !! In DASKR: `DDASIC`.

      real(dp), intent(in) :: t
         !! Independent variable.
      class(dae_problem), intent(inout) :: problem
         !! The problem: residual, Jacobian or preconditioner routines.
      real(dp), intent(inout) :: y(problem%neq)
         !! Solution vector.
      real(dp), intent(inout) :: ydot(problem%neq)
         !! Derivative of solution vector.
      type(daskr_statistics), intent(inout) :: stats
         !! Counters.
      type(linear_solver), intent(inout) :: solver
         !! Linear solver of the Newton iterations.
      type(ic_options), intent(in) :: options
         !! Options of the calculation.
      integer, intent(in) :: id(problem%neq)
         !! Array of differential (`+1`) and algebraic (`-1`) variables, used if
         !! `options%mode = 1`.
      real(dp), intent(in) :: epli
         !! Convergence test constant for the iterative solution of linear systems.
      real(dp), intent(in) :: tscale
         !! Scale factor in `t`, used for stopping tests if nonzero (see `ic_attempt`).
      real(dp), intent(inout) :: wt(problem%neq)
         !! Weights for error criterion. The Krylov solver scales them, and undoes the
         !! scaling.
      logical, intent(in) :: skip_setup
         !! A Krylov method begins with the preconditioner of the previous call.
      real(dp), intent(inout) :: h
         !! Scaling factor in the iteration matrix. It may be reduced to achieve
         !! convergence.
      real(dp), intent(inout) :: phi(problem%neq, 2)
         !! Work array: the given `y` and `ydot`, for another attempt.
      type(newton_state), intent(inout) :: newton
         !! Its arrays `savr`, `delta` and `e` are work arrays.
      real(dp), intent(out) :: ynew(problem%neq)
         !! Work array: `y` at the points of the line search.
      real(dp), intent(out) :: ydotnew(problem%neq)
         !! Work array: `ydot` at these points.
      integer, intent(out) :: idid
         !! Completion code.

      ! Factor by which H is reduced on retry of Newton solve.
      real(dp), parameter :: rhcut = 0.1_dp

      integer :: iernls, neq, nh
      logical :: skip
      type(ic_attempt) :: attempt

      ! BLOCK 1.
      ! Initializations.
      ! Save Y and YDOT in PHI. Initialize IDID, NH, and ATTEMPT.

      idid = DASKR_STEP_TAKEN
      nh = 1
      neq = problem%neq
      skip = skip_setup .and. solver%iterative
      phi(1:neq, 1) = y(1:neq)
      phi(1:neq, 2) = ydot(1:neq)

      attempt%t = t
      attempt%h = h
      attempt%cj = zero
      if (options%mode == 1) attempt%cj = one/h
      attempt%tscale = tscale
      attempt%epscon = options%epin*epcon
      if (solver%iterative) attempt%epslin = epli*attempt%epscon

      ! BLOCK 2
      ! Call the nonlinear system solver to obtain consistent initial values for Y and
      ! YDOT.
      do

         call ic_iterate(attempt, y, ydot, problem, stats, solver, options, id, wt, &
                         skip, newton, ynew, ydotnew, iernls)

         if (iernls == 0) return

         ! BLOCK 3
         ! The nonlinear solver was unsuccessful. Increment NCFN.
         ! Return with IDID = -12 if either
         !   IERNLS = -1: error is considered unrecoverable,
         !   MODE = 2: we are doing initialization problem type 2, or
         !   NH = MXNH: the maximum number of H values has been tried.
         ! Otherwise (problem 1 with IERNLS >= 1), reduce H and try again.
         ! If IERNLS > 1, restore Y and YDOT to their original values.

         stats%ncfn = stats%ncfn + 1
         skip = .false.

         if (iernls < 0 .or. options%mode == 2 .or. nh == options%mxnh) then
            idid = DASKR_INITIAL_CONDITIONS_FAILED
            if (iernls == -3) idid = DASKR_PRECONDITIONER_SPACE
            return
         end if

         nh = nh + 1
         h = h*rhcut
         attempt%h = h
         attempt%cj = one/h

         if (iernls /= 1) then
            y(1:neq) = phi(1:neq, 1)
            ydot(1:neq) = phi(1:neq, 2)
         end if

      end do

   end subroutine ic_solve

   pure subroutine ic_update(neq, y, ydot, cj, rl, p, icopt, id, ynew, ydotnew)
   !! This routine calculates the new `(y, ydot)` pair needed in the linesearch algorithm
   !! based on the current lambda value. It is called by [[ic_line_search]]. Based
   !! on the `icopt` and `id` values, the corresponding entry in `y` or `ydot` is updated.
   !!
   !! In DASKR: `DYYPNW`.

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

   end subroutine ic_update

   impure subroutine ic_iterate(attempt, y, ydot, problem, stats, solver, options, id, &
                                wt, skip_setup, newton, ynew, ydotnew, iernls)
   !! This routine solves a nonlinear system of algebraic equations of the form:
   !!
   !!  $$ G(t, y, \dot{y}) = 0 $$
   !!
   !! for the unknown parts of \(y\) and \(\dot{y}\) in the initial conditions. The method
   !! used is a modified Newton scheme. It serves the direct and the Krylov linear
   !! solvers; `solver%iterative` selects what differs between them:
   !!
   !! - a direct method sets up the iteration matrix in every pass of the loop
   !!   (`skip_setup` is not used), and evaluates the residual again before a new matrix;
   !!   a Krylov method calls the preconditioner setup only if `solver%has_setup` and not
   !!   `skip_setup`, and reuses the residual that [[ic_newton]] saved in `savr`;
   !! - the tolerance `attempt%epslin` of the linear solver is used by a Krylov method
   !!   only.
   !!
   !! In DASKR: `DDASID` and `DDASIK`.

      type(ic_attempt), intent(in) :: attempt
         !! Constants of this attempt: `t`, `h`, `cj`, `tscale`, `epscon` and `epslin`.
      class(dae_problem), intent(inout) :: problem
         !! The problem: residual, Jacobian or preconditioner routines.
      real(dp), intent(inout) :: y(problem%neq)
         !! Solution vector.
      real(dp), intent(inout) :: ydot(problem%neq)
         !! Derivative of solution vector.
      type(daskr_statistics), intent(inout) :: stats
         !! Counters.
      type(linear_solver), intent(inout) :: solver
         !! Linear solver of the Newton iterations.
      type(ic_options), intent(in) :: options
         !! Options of the calculation.
      integer, intent(in) :: id(problem%neq)
         !! Array of differential (`+1`) and algebraic (`-1`) variables, used if
         !! `options%mode = 1`.
      real(dp), intent(inout) :: wt(problem%neq)
         !! Weights for error criterion. The Krylov solver scales them, and undoes the
         !! scaling.
      logical, intent(inout) :: skip_setup
         !! Skip the first setup of a Krylov method; reset to `.false.`.
      type(newton_state), intent(inout) :: newton
         !! Its arrays are work arrays: `savr` (Krylov) and `delta` are the residual, and
         !! `e` is used by `ic_newton`.
      real(dp), intent(out) :: ynew(problem%neq)
         !! Work array: `y` at the points of the line search.
      real(dp), intent(out) :: ydotnew(problem%neq)
         !! Work array: `ydot` at these points.
      integer, intent(out) :: iernls
         !! Error flag for nonlinear solver.
         !! `0`: nonlinear solver converged.
         !! `1`, `2`: recoverable error inside nonlinear solver.
         !! `1`: retry with current (y,y').
         !! `2`: retry with original (y,y').
         !! `-1`: unrecoverable error in nonlinear solver.
         !! `-3`: the arrays of the preconditioner are too small.

      integer :: ierj, iernew, ires, nj
      logical :: failed

      ! Perform initializations.
      iernls = 0
      nj = 0
      iernew = 0
      failed = .false.

      ! Call RES to initialize DELTA.
      ires = 0
      call problem%residual(attempt%t, y, ydot, attempt%cj, newton%delta, ires)
      stats%nre = stats%nre + 1
      if (ires < 0) failed = .true.

      ! Looping point for updating the Jacobian or the preconditioner.
      if (.not. failed) then
         do

            ! Set all error flags to zero.
            iernls = 0
            ierj = 0
            ires = 0
            iernew = 0

            ! Reevaluate the iteration matrix, J = dG/dY + CJ*dG/dYDOT, or set up the
            ! preconditioner. A Krylov method without preconditioner setup (and with
            ! `skip_setup`, the first time) does not call it. `setup` counts `nje`.
            if (solver%has_setup .and. .not. skip_setup) then
               nj = nj + 1
               call solver%setup(problem, stats, attempt%t, y, ydot, newton%delta, wt, &
                                 attempt%cj, attempt%h, ires, ierj)

               if ((ires < 0) .or. (ierj /= 0)) then
                  failed = .true.
                  exit
               end if
            end if

            skip_setup = .false.

            ! Call the nonlinear Newton solver.
            call ic_newton(attempt, y, ydot, problem, stats, solver, options, id, wt, &
                           newton, ynew, ydotnew, iernew)

            if ((iernew == 1) .and. (nj < options%mxnj) .and. solver%has_setup) then
               ! MXNIT iterations were done, the convergence rate is < 1, and the number
               ! of setups is less than MXNJ.
               if (solver%iterative) then
                  ! Copy the residual SAVR to DELTA, set up the preconditioner, and try
                  ! again.
                  newton%delta = newton%savr
               else
                  ! Call RES, reevaluate the Jacobian, and try again.
                  ires = 0
                  call problem%residual(attempt%t, y, ydot, attempt%cj, newton%delta, &
                                        ires)
                  stats%nre = stats%nre + 1
                  if (ires < 0) then
                     failed = .true.
                     exit
                  end if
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
         if (ires <= -2) iernls = -1
         if (ires == -3) iernls = -3
         return
      end if

      if (iernew /= 0) then
         iernls = min(iernew, 2)
      end if

   end subroutine ic_iterate

   impure subroutine ic_newton(attempt, y, ydot, problem, stats, solver, options, id, &
                               wt, newton, ynew, ydotnew, iernew)
   !! This routine solves a nonlinear system of algebraic equations of the form:
   !!
   !! $$ G(t, y, \dot{y}) = 0 $$
   !!
   !! for the unknown parts of \(y\) and \(\dot{y}\) in the initial conditions. The method
   !! used is a modified Newton scheme. It serves the direct and the Krylov linear
   !! solvers. The differences, decided by `solver%iterative`:
   !!
   !! - A direct method overwrites `delta` with the Newton step before the loop, and the
   !!   line search leaves the next step in `e`. A Krylov method saves the residual in
   !!   `savr`, uses the preconditioned residual only for its norm, and solves for the
   !!   step in every iteration (it counts `nps` for the preconditioner solve of the
   !!   norm).
   !! - A Krylov method stops with success if the step is zero, treats a failed linear
   !!   solution after two good iterations as recoverable (`iernew = 1`), and accepts
   !!   `fnorm <= 0.1*fnorm0` as convergence for `iernew = 1` if the maximum number of
   !!   iterations is reached.
   !!
   !! In DASKR: `DNSID` and `DNSIK`.

      type(ic_attempt), intent(in) :: attempt
         !! Constants of this attempt: `t`, `h`, `cj`, `tscale`, `epscon` and `epslin`.
      class(dae_problem), intent(inout) :: problem
         !! The problem: residual, Jacobian or preconditioner routines.
      real(dp), intent(inout) :: y(problem%neq)
         !! Solution vector.
      real(dp), intent(inout) :: ydot(problem%neq)
         !! Derivative of solution vector.
      type(daskr_statistics), intent(inout) :: stats
         !! Counters.
      type(linear_solver), intent(inout) :: solver
         !! Linear solver of the Newton iterations.
      type(ic_options), intent(in) :: options
         !! Options of the calculation.
      integer, intent(in) :: id(problem%neq)
         !! Array of differential (`+1`) and algebraic (`-1`) variables, used if
         !! `options%mode = 1`.
      real(dp), intent(inout) :: wt(problem%neq)
         !! Weights for error criterion. The Krylov solver scales them, and undoes the
         !! scaling.
      type(newton_state), intent(inout) :: newton
         !! Its arrays are work arrays. On entry, `delta` is the residual; then, it is the
         !! Newton step. `savr` is the residual (Krylov). `e` is the preconditioned
         !! residual.
      real(dp), intent(out) :: ynew(problem%neq)
         !! Work array: `y` at the points of the line search.
      real(dp), intent(out) :: ydotnew(problem%neq)
         !! Work array: `ydot` at these points.
      integer, intent(out) :: iernew
         !! Error flag for the Newton iteration.
         !! `0`: the iteration converged.
         !! `1`: recoverable error, retry with current `(y, ydot)`.
         !! `2`: recoverable error, retry with the original `(y, ydot)`.
         !! `3`: failure of the line search or of the preconditioner; as `2`.
         !! `-1`: unrecoverable error.

      ! Maximum convergence rate for which Newton iteration is considered converging.
      real(dp), parameter :: ratemax = 0.8_dp

      integer :: ierr, iersl, ires, iret, m
      real(dp) :: deltanorm, fnorm, fnorm0, oldfnorm, rate
      logical :: iserror, ismaxit

      ! Initializations.
      rate = one
      iernew = 0
      ires = 0
      iersl = 0
      deltanorm = zero

      if (solver%iterative) then
         ! Save residual in SAVR. Compute norm of (P-inverse)*(residual).
         newton%savr = newton%delta
         call ic_residual_norm(attempt, y, ydot, problem, stats, solver, wt, &
                               newton%savr, .true., newton%e, fnorm, ires, ierr)
         stats%nps = stats%nps + 1
         if (ires /= 0 .or. ierr /= 0) then
            iernew = 3
            if (ires <= -2 .or. ierr < 0) iernew = -1
            return
         end if
      else
         ! Compute a new step vector DELTA by back-substitution. Get norm of DELTA.
         call solver%solve(problem, stats, attempt%t, y, ydot, newton%savr, &
                           newton%delta, wt, attempt%cj, attempt%epslin, ires, iersl)
         if (ires /= 0 .or. iersl /= 0) then
            ! (LINPACK does not fail here; a solver of the user can.)
            iernew = 3
            if (ires <= -2 .or. iersl < 0) iernew = -1
            return
         end if
         deltanorm = weighted_rms_norm(problem%neq, newton%delta, wt)
         fnorm = deltanorm
         if (attempt%tscale > zero) then
            fnorm = fnorm*attempt%tscale*abs(attempt%cj)
         end if
      end if

      ! Return now if residual norm is <= EPSCON.
      if (fnorm <= attempt%epscon) return
      if (.not. (fnorm <= huge(one))) then ! NaN
         iernew = 3
         return
      end if

      ! Newton iteration loop. M is the Newton iteration counter.
      fnorm0 = fnorm
      iserror = .false.
      ismaxit = .false.
      m = 0
      do

         stats%nni = stats%nni + 1

         if (solver%iterative) then
            ! Compute a new step vector DELTA.
            call solver%solve(problem, stats, attempt%t, y, ydot, newton%savr, &
                              newton%delta, wt, attempt%cj, attempt%epslin, ires, iersl)
            if ((ires /= 0) .or. (iersl /= 0)) then
               iserror = .true.
               exit
            end if

            ! Get norm of DELTA. Return now if DELTA is zero.
            deltanorm = weighted_rms_norm(problem%neq, newton%delta, wt)
            if (deltanorm == zero) exit
            if (.not. (deltanorm <= huge(one))) then ! NaN
               iserror = .true.
               exit
            end if
         end if

         ! Call linesearch routine for global strategy and set RATE.
         oldfnorm = fnorm
         call ic_line_search(attempt, y, ydot, problem, stats, solver, options, id, wt, &
                             newton, ynew, ydotnew, deltanorm, fnorm, ires, iret)
         rate = fnorm/oldfnorm

         ! Check for error condition from linesearch, and for a NaN.
         if (iret /= 0 .or. .not. (fnorm <= huge(one))) then
            iserror = .true.
            exit
         end if

         ! Test for convergence of the iteration, and return or loop.
         if (fnorm <= attempt%epscon) exit

         ! The iteration has not yet converged. Update M.
         ! Test whether the maximum number of iterations have been tried.
         m = m + 1
         if (m >= options%mxnit) then
            ismaxit = .true.
            exit
         end if

         ! Prepare the next iteration: the residual of the line search is the next step
         ! (direct), or the step is computed again from the residual SAVR (Krylov).
         if (solver%iterative) then
            newton%delta = newton%savr
         else
            newton%delta = newton%e
            deltanorm = fnorm
         end if

      end do

      ! The maximum number of iterations was done. Set IERNEW and return.
      if (ismaxit) then
         if (rate <= ratemax) then
            iernew = 1
         else if (solver%iterative .and. (fnorm <= 0.1_dp*fnorm0)) then
            ! Slow convergence criterion of the Krylov method.
            iernew = 1
         else
            iernew = 2
         end if
      end if

      ! Errors. IERSL is nonzero only in the Krylov method.
      if (iserror) then
         if ((ires <= -2) .or. (iersl < 0)) then
            iernew = -1
         else
            iernew = 3
            if ((ires == 0) .and. (iersl == 1) .and. (m >= 2) .and. &
                (rate < one)) then
               iernew = 1
            end if
         end if
      end if

   end subroutine ic_newton

   impure subroutine ic_line_search(attempt, y, ydot, problem, stats, solver, options, &
                                    id, wt, newton, ynew, ydotnew, pnorm, fnorm, ires, &
                                    iret)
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
   !! residual function, and \(J\) is the system iteration matrix (Jacobian) or the
   !! preconditioner. It serves the direct and the Krylov linear solvers. The Krylov
   !! method counts the preconditioner solves (`nps`), and only this method uses
   !! `newton%savr`.
   !!
   !! In DASKR: `DLINSD` and `DLINSK`.

      type(ic_attempt), intent(in) :: attempt
         !! Constants of this attempt: `t`, `h`, `cj`, `tscale`, `epscon` and `epslin`.
      class(dae_problem), intent(inout) :: problem
         !! The problem: residual, Jacobian or preconditioner routines.
      real(dp), intent(inout) :: y(problem%neq)
         !! On entry, the current solution vector. On return, the new solution vector.
      real(dp), intent(inout) :: ydot(problem%neq)
         !! On entry, the current derivative vector. On return, the new derivative vector.
      type(daskr_statistics), intent(inout) :: stats
         !! Counters.
      type(linear_solver), intent(inout) :: solver
         !! Linear solver of the Newton iterations.
      type(ic_options), intent(in) :: options
         !! Options of the calculation.
      integer, intent(in) :: id(problem%neq)
         !! Array of differential (`+1`) and algebraic (`-1`) variables, used if
         !! `options%mode = 1`.
      real(dp), intent(inout) :: wt(problem%neq)
         !! Weights for error criterion. The Krylov solver scales them, and undoes the
         !! scaling.
      type(newton_state), intent(inout) :: newton
         !! `delta` is the Newton step \(p\); it is reduced if it violates a constraint.
         !! On return, `e` is the preconditioned residual at the new point, and `savr` the
         !! residual (Krylov).
      real(dp), intent(out) :: ynew(problem%neq)
         !! Work array: `y` at the points of the line search.
      real(dp), intent(out) :: ydotnew(problem%neq)
         !! Work array: `ydot` at these points.
      real(dp), intent(inout) :: pnorm
         !! Weighted root mean square norm of the Newton step.
      real(dp), intent(inout) :: fnorm
         !! On entry, the norm of the preconditioned residual at the current point. On
         !! return, the norm at the new point.
      integer, intent(inout) :: ires
         !! Error flag of the residual.
      integer, intent(out) :: iret
         !! Return flag.
         !! `0`: a satisfactory (y,y') was found.
         !! `1`: the routine failed to find a new (y,y') pair that was sufficiently
         !! distinct from the current one.
         !! `2`: a failure in `res` or in the preconditioner.

      real(dp), parameter :: alpha = 1e-4_dp
      ! Relaxation factor for the constraint check.
      real(dp), parameter :: rlx = 0.4_dp

      integer :: ierr, neq
      logical :: violated
      real(dp) :: f1norm, f1normp, fnormp, ratio, ratio1, rl, rlmin, slpi, tau

      neq = problem%neq
      f1norm = (fnorm**2)/2
      ratio = one
      tau = pnorm
      rl = one

      ! Check for violations of the constraints, if any are imposed.
      ! If any violations are found, the step vector P is rescaled, and the
      ! constraint check is repeated, until no violations are found.
      if (options%constrained) then
         do
            call ic_update(neq, y, ydot, attempt%cj, rl, newton%delta, options%mode, &
                           id, ynew, ydotnew)
            call check_constraints(neq, y, ynew, options%icnstr, tau, rlx, violated)
            if (.not. violated) exit
            ratio1 = tau/pnorm
            ratio = ratio*ratio1
            newton%delta = newton%delta*ratio1
            pnorm = tau
            if (pnorm <= options%stptol) then
               iret = 1
               return
            end if
         end do
      end if

      slpi = -2*f1norm*ratio
      rlmin = options%stptol/pnorm

      ! Begin iteration to find RL value satisfying alpha-condition.
      ! Update YNEW and YDOTNEW, then compute norm of new scaled residual and
      ! perform alpha condition test. If RL becomes less than RLMIN, i.e. no satisfactory
      ! YNEW,YDOTNEW can be found sufficiently distinct from Y,YDOT, then terminate
      ! with IRET = 1.
      do
         call ic_update(neq, y, ydot, attempt%cj, rl, newton%delta, options%mode, id, &
                        ynew, ydotnew)
         call ic_residual_norm(attempt, ynew, ydotnew, problem, stats, solver, wt, &
                               newton%savr, .false., newton%e, fnormp, ires, ierr)
         stats%nre = stats%nre + 1
         ! Krylov: the preconditioner solve was done if the residual succeeded.
         if (solver%iterative .and. ires >= 0) stats%nps = stats%nps + 1
         if (ires /= 0 .or. ierr /= 0) then
            iret = 2
            if (ierr < 0) ires = -2
            return
         end if

         if (.not. options%lsoff) then
            f1normp = (fnormp**2)/2
            if (f1normp > f1norm + alpha*slpi*rl .or. .not. (fnormp <= huge(one))) then
               ! Alpha-condition not satisfied (or a NaN). Perform backtrack to compute new RL
               ! value.
               if (rl < rlmin) then
                  iret = 1
                  return
               end if
               rl = rl/2
               cycle
            end if
         end if

         ! Alpha-condition is satisfied, or linesearch is turned off.
         ! Copy YNEW,YDOTNEW to Y,YDOT and return.
         iret = 0
         y = ynew
         ydot = ydotnew
         fnorm = fnormp
         return

      end do

   end subroutine ic_line_search

   impure subroutine ic_residual_norm(attempt, y, ydot, problem, stats, solver, wt, &
                                      savr, savr_is_set, r, rnorm, ires, ierr)
   !! This routine calculates the scaled preconditioned norm of the residual
   !! \(G(t,y,\dot{y})\), for the line search of the initial condition calculation. It
   !! serves the direct and the Krylov linear solvers. A direct method evaluates the
   !! residual into `r`, and applies the inverse of the iteration matrix to it; a Krylov
   !! method evaluates the residual into `savr` (unless `savr_is_set`), copies it to `r`,
   !! and applies the inverse of the left preconditioner.
   !!
   !! In DASKR: `DFNRMD` and `DFNRMK`.

      type(ic_attempt), intent(in) :: attempt
         !! Constants of this attempt: `t`, `h`, `cj`, `tscale`, `epscon` and `epslin`.
      class(dae_problem), intent(inout) :: problem
         !! The problem: residual, Jacobian or preconditioner routines.
      real(dp), intent(in) :: y(problem%neq)
         !! Current solution vector.
      real(dp), intent(in) :: ydot(problem%neq)
         !! Current derivative vector.
      type(daskr_statistics), intent(inout) :: stats
         !! Counters.
      type(linear_solver), intent(inout) :: solver
         !! Linear solver of the Newton iterations.
      real(dp), intent(inout) :: wt(problem%neq)
         !! Weights for error criterion. The Krylov solver scales them, and undoes the
         !! scaling.
      real(dp), intent(inout) :: savr(problem%neq)
         !! Residual, for the Krylov method: input if `savr_is_set`, output otherwise.
      logical, intent(in) :: savr_is_set
         !! Krylov method: `savr` holds the residual on entry; else, evaluate it. A direct
         !! method always evaluates it.
      real(dp), intent(inout) :: r(problem%neq)
         !! The preconditioned residual.
      real(dp), intent(out) :: rnorm
         !! Weighted root mean square norm of the preconditioned residual.
      integer, intent(inout) :: ires
         !! Error flag of the procedures of the user: negative if one failed.
      integer, intent(out) :: ierr
         !! Error flag of the linear solver or preconditioner: `1` recoverable, `-1` not.

      ierr = 0

      if (solver%iterative) then
         if (.not. savr_is_set) then
            ires = 0
            call problem%residual(attempt%t, y, ydot, attempt%cj, savr, ires)
            ! The call to `res` is counted by the caller ([[ic_line_search]]).
            if (ires < 0) return
         end if
         r = savr
      else
         ! Call RES routine.
         ires = 0
         call problem%residual(attempt%t, y, ydot, attempt%cj, r, ires)
         if (ires < 0) return
      end if

      ! Apply inverse of the Jacobian (direct) or of the left preconditioner (Krylov) to
      ! vector R. The calls of the preconditioner are counted by the callers.
      call solver%precondition(problem, stats, attempt%t, y, ydot, savr, attempt%cj, wt, &
                               r, attempt%epslin, ires, ierr)
      if (ires /= 0 .or. ierr /= 0) return

      ! Calculate norm of R.
      rnorm = weighted_rms_norm(problem%neq, r, wt)
      if (attempt%tscale > zero) rnorm = rnorm*attempt%tscale*abs(attempt%cj)

   end subroutine ic_residual_norm

end module daskr_initial
