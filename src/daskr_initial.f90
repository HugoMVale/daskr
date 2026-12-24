module daskr_initial
!! Calculation of consistent initial conditions.

   use daskr_kinds, only: dp, zero, one
   use daskr_status_codes, only: idid_preconditioner_space
   use daskr_problem, only: dae_problem
   use daskr_stats, only: daskr_statistics
   use daskr_norms, only: check_constraints, weighted_rms_norm
   use daskr_linear_solver, only: linear_solver
   implicit none
   private

   public :: ic_solve, ic_update, ic_iterate, ic_newton, ic_line_search, ic_residual_norm

contains

   impure subroutine ic_solve(x, y, ydot, neq, icopt, id, problem, stats, solver, h, &
                              tscale, wt, nic, idid, phi, savr, delta, e, yic, ypic, &
                              mxnit, mxnj, mxnh, lsoff, epli, epconi, &
                              stptol, icnflg, icnstr)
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
      class(dae_problem), intent(inout) :: problem
         !! The problem: residual, Jacobian or preconditioner routines.
      type(daskr_statistics), intent(inout) :: stats
         !! Counters.
      type(linear_solver), intent(inout) :: solver
         !! Linear solver of the Newton iterations.
      real(dp), intent(inout) :: h
         !! Scaling factor in the iteration matrix. It may be reduced to achieve
         !! convergence.
      real(dp), intent(in) :: tscale
         !! Scale factor in `t`, used for stopping tests if nonzero.
      real(dp), intent(inout) :: wt(*)
         !! Vector of weights for the error criterion. The Krylov solver scales it, and
         !! undoes the scaling.
      integer, intent(in) :: nic
         !! Input number of initial condition calculation call (`1` or `2`).
      integer, intent(out) :: idid
         !! Completion code.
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
      integer, intent(in) :: mxnit
         !! Maximum number of Newton iterations per Jacobian (or preconditioner)
         !! evaluation.
      integer, intent(in) :: mxnj
         !! Maximum number of Jacobian (or preconditioner) evaluations.
      integer, intent(in) :: mxnh
         !! Maximum number of values of the artificial step size parameter `h`.
      logical, intent(in) :: lsoff
         !! `.true.` turns off the line search.
      real(dp), intent(in) :: epli
         !! Convergence test constant for the iterative solution of linear systems.
      real(dp), intent(in) :: epconi
         !! Test constant for the convergence of the Newton iteration.
      real(dp), intent(in) :: stptol
         !! Minimum scaled step in the linesearch algorithm.
      integer, intent(in) :: icnflg
         !! Flag showing whether constraints on `y` are to apply.
      integer, intent(in) :: icnstr(*)
         !! Integer array of length `neq` with constraint types.

      ! Factor by which H is reduced on retry of Newton solve.
      real(dp), parameter :: rhcut = 0.1_dp
      ! Maximum convergence rate for which Newton iteration is considered converging.
      real(dp), parameter :: ratemx = 0.8_dp


      integer :: iernls, jskip, nh
      real(dp) :: cj

      ! BLOCK 1.
      ! Initializations.
      ! JSKIP is a flag set to 1 when NIC = 2 and NH = 1, to signal that the initial call
      ! to the JAC routine is to be skipped then.
      ! Save Y and YDOT in PHI. Initialize IDID, NH, and CJ.

      idid = 1
      nh = 1
      jskip = 0
      ! The Krylov method skips the first preconditioner setup if NIC = 2.
      if (nic == 2 .and. solver%iterative) jskip = 1
      phi(1:neq, 1) = y(1:neq)
      phi(1:neq, 2) = ydot(1:neq)

      if (icopt == 2) then
         cj = zero
      else
         cj = one/h
      end if

      ! BLOCK 2
      ! Call the nonlinear system solver to obtain consistent initial values for Y and
      ! YDOT.
      do

         call ic_iterate(x, y, ydot, neq, icopt, id, problem, stats, solver, h, tscale, &
                         wt, jskip, savr, delta, e, yic, ypic, mxnit, mxnj, lsoff, &
                         cj, epli, epconi, ratemx, stptol, icnflg, icnstr, iernls)

         if (iernls == 0) return

         ! BLOCK 3
         ! The nonlinear solver was unsuccessful. Increment NCFN.
         ! Return with IDID = -12 if either
         !   IERNLS = -1: error is considered unrecoverable,
         !   ICOPT = 2: we are doing initialization problem type 2, or
         !   NH = MXNH: the maximum number of H values has been tried.
         ! Otherwise (problem 1 with IERNLS >= 1), reduce H and try again.
         ! If IERNLS > 1, restore Y and YDOT to their original values.

         stats%ncfn = stats%ncfn + 1
         jskip = 0

         if (iernls < 0 .or. icopt == 2 .or. nh == mxnh) then
            idid = -12
            if (iernls == -3) idid = idid_preconditioner_space
            return
         end if

         nh = nh + 1
         h = h*rhcut
         cj = one/h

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

   impure subroutine ic_iterate(t, y, ydot, neq, icopt, idy, problem, stats, solver, h, &
                                tscale, wt, jskip, savr, delta, r, y0, ydot0, &
                                mxnit, mxnj, lsoff, cj, epli, epscon, ratemax, &
                                stptol, icnflg, icnstr, iernls)
   !! This routine solves a nonlinear system of algebraic equations of the form:
   !!
   !!  $$ G(t, y, \dot{y}) = 0 $$
   !!
   !! for the unknown parts of \(y\) and \(\dot{y}\) in the initial conditions. The method
   !! used is a modified Newton scheme. It is the one routine for the direct and the
   !! Krylov linear solvers (formerly `ddasid` and `ddasik`); `solver%iterative`
   !! selects what differs between them:
   !!
   !! - a direct method sets up the iteration matrix in every pass of the loop (`jskip` is
   !!   not used), and evaluates the residual again before a new matrix; a Krylov method
   !!   calls the preconditioner setup only if `solver%has_setup` is `.true.` and `jskip`
   !!   is `0`, and reuses the residual that [[ic_newton]] saved in `savr`;
   !! - the tolerance `epli*epscon` of the linear solver is used by a Krylov method only.
   !!
   !! The work array `savr` is used by a Krylov method only.
   !!
   !! In DASKR: `DDASIN`.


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
      class(dae_problem), intent(inout) :: problem
         !! The problem: residual, Jacobian or preconditioner routines.
      type(daskr_statistics), intent(inout) :: stats
         !! Counters.
      type(linear_solver), intent(inout) :: solver
         !! Linear solver of the Newton iterations.
      real(dp), intent(in) :: h
         !! Scaling factor for this initial condition calculation.
      real(dp), intent(in) :: tscale
         !! Scale factor in `t`, used in the stopping tests if positive: the distance
         !! `abs(tout - t)` from the initial to the first output point if all
         !! variables are differential (index 0), and `0` otherwise. If positive, the
         !! weighted norms are multiplied by `tscale*abs(cj)`.
      real(dp), intent(inout) :: wt(neq)
         !! Weights for error criterion.
      integer, intent(inout) :: jskip
         !! Flag set to `1` to skip the first setup of a Krylov method; reset to `0`.
      real(dp), intent(inout) :: savr(neq)
         !! Real work array (Krylov): the residual.
      real(dp), intent(inout) :: delta(neq)
         !! Real work array.
      real(dp), intent(inout) :: r(neq)
         !! Real work array.
      real(dp), intent(out) :: y0(neq)
         !! Real work array.
      real(dp), intent(out) :: ydot0(neq)
         !! Real work array.
      integer, intent(in) :: mxnit
         !! Maximum number of Newton iterations per Jacobian (or preconditioner)
         !! evaluation.
      integer, intent(in) :: mxnj
         !! Maximum number of Jacobian (or preconditioner) evaluations.
      logical, intent(in) :: lsoff
         !! `.true.` turns off the line search.
      real(dp), intent(in) :: cj
         !! Scalar used in forming the system Jacobian.
      real(dp), intent(in) :: epli
         !! Convergence test constant for the iterative solution of linear systems
         !! (Krylov). Not the same as `epslin`.
      real(dp), intent(in) :: epscon
         !! Tolerance for convergence of the Newton iteration.
      real(dp), intent(in) :: ratemax
         !! Maximum convergence rate for which Newton iteration is considered converging.
      real(dp), intent(in) :: stptol
         !! Tolerance used in calculating the minimum lambda (`rl`) value allowed.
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
         !! `-3`: the arrays of the preconditioner are too small.

      integer :: ierj, iernew, ires, nj
      real(dp) :: epslin
      logical :: failed

      ! Perform initializations.
      iernls = 0
      nj = 0
      iernew = 0
      epslin = zero
      if (solver%iterative) epslin = epli*epscon
      failed = .false.

      ! Call RES to initialize DELTA.
      ires = 0
      call problem%residual(t, y, ydot, cj, delta, ires)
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
            ! JSKIP = 1, the first time) does not call it. `setup` counts `nje`.
            if (solver%has_setup .and. jskip == 0) then
               nj = nj + 1
               call solver%setup(problem, stats, t, y, ydot, delta, wt, cj, h, ires, ierj)

               if ((ires < 0) .or. (ierj /= 0)) then
                  failed = .true.
                  exit
               end if
            end if

            jskip = 0

            ! Call the nonlinear Newton solver.
            call ic_newton(t, y, ydot, neq, icopt, idy, problem, stats, solver, wt, &
                           savr, delta, r, y0, ydot0, lsoff, cj, tscale, epslin, &
                           epscon, ratemax, mxnit, stptol, icnflg, icnstr, iernew)

            if ((iernew == 1) .and. (nj < mxnj) .and. solver%has_setup) then
               ! MXNIT iterations were done, the convergence rate is < 1, and the number
               ! of setups is less than MXNJ.
               if (solver%iterative) then
                  ! Copy the residual SAVR to DELTA, set up the preconditioner, and try
                  ! again.
                  delta = savr
               else
                  ! Call RES, reevaluate the Jacobian, and try again.
                  ires = 0
                  call problem%residual(t, y, ydot, cj, delta, ires)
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

   impure subroutine ic_newton(t, y, ydot, neq, icopt, idy, problem, stats, solver, wt, &
                               savr, delta, r, yic, ydotic, lsoff, cj, tscale, &
                               epslin, epscon, ratemax, maxit, stptol, icnflg, icnstr, &
                               iernew)
   !! This routine solves a nonlinear system of algebraic equations of the form:
   !!
   !! $$ G(t, y, \dot{y}) = 0 $$
   !!
   !! for the unknown parts of \(y\) and \(\dot{y}\) in the initial conditions. The method
   !! used is a modified Newton scheme. It is the one routine for the direct and the
   !! Krylov linear solvers (formerly `dnsid` and `dnsik`). The differences, decided by
   !! `solver%iterative`:
   !!
   !! - A direct method overwrites `delta` with the Newton step before the loop, and the
   !!   line search leaves the next step in `r`. A Krylov method saves the residual in
   !!   `savr`, uses the preconditioned residual only for its norm, and solves for the
   !!   step in every iteration (it counts `nps` for the preconditioner solve of the
   !!   norm).
   !! - A Krylov method stops with success if the step is zero, treats a failed linear
   !!   solution after two good iterations as recoverable (`iernew = 1`), and accepts
   !!   `fnorm <= 0.1*fnorm0` as convergence for `iernew = 1` if the maximum number of
   !!   iterations is reached.
   !!
   !! In DASKR: `DNSIN`.


      real(dp), intent(in) :: t
         !! Independent variable.
      integer, intent(in) :: neq
         !! Problem size.
      real(dp), intent(inout) :: ydot(neq)
         !! Derivative of solution vector.
      real(dp), intent(inout) :: y(neq)
         !! Solution vector.
      integer, intent(in) :: icopt
         !! Initial condition option (`1` or `2`).
      integer, intent(in) :: idy(neq)
         !! Array indicating which variables are differential and which are algebraic.
      class(dae_problem), intent(inout) :: problem
         !! The problem: residual and preconditioner routines.
      type(daskr_statistics), intent(inout) :: stats
         !! Counters.
      type(linear_solver), intent(inout) :: solver
         !! Linear solver of the Newton iterations.
      real(dp), intent(inout) :: wt(neq)
         !! Scaling factors.
      real(dp), intent(inout) :: savr(neq)
         !! Work array (Krylov): the residual.
      real(dp), intent(inout) :: delta(neq)
         !! On entry, the residual. Newton step.
      real(dp), intent(inout) :: r(neq)
         !! Work array.
      real(dp), intent(out) :: yic(neq)
         !! Work array.
      real(dp), intent(out) :: ydotic(neq)
         !! Work array.
      logical, intent(in) :: lsoff
         !! `.true.` turns off the line search.
      real(dp), intent(in) :: cj
         !! Scalar used in forming the system Jacobian.
      real(dp), intent(in) :: tscale
         !! Scale factor in `t`, used in the stopping tests if positive. If positive, the
         !! weighted norms are multiplied by `tscale*abs(cj)`.
      real(dp), intent(in) :: epslin
         !! Tolerance of the Krylov linear solver. Not used by a direct method.
      real(dp), intent(in) :: epscon
         !! Tolerance for convergence of the Newton iteration.
      real(dp), intent(in) :: ratemax
         !! Maximum convergence rate for which Newton iteration is considered converging.
      integer, intent(in) :: maxit
         !! Maximum allowed number of Newton iterations.
      real(dp), intent(in) :: stptol
         !! Tolerance used in calculating the minimum lambda (`rl`) value allowed.
      integer, intent(in) :: icnflg
         !! Constraint flag.
      integer, intent(in) :: icnstr(neq)
         !! Flags for checking constraints.
      integer, intent(out) :: iernew
         !! Error flag for the Newton iteration.
         !! `0`: the iteration converged.
         !! `1`: recoverable error, retry with current `(y, ydot)`.
         !! `2`: recoverable error, retry with the original `(y, ydot)`.
         !! `3`: failure of the line search or of the preconditioner; as `2`.
         !! `-1`: unrecoverable error.

      integer :: ierr, iersl, ires, iret, m
      real(dp) :: deltanorm, fnorm, fnorm0, oldfnorm, rate, rlx
      logical :: iserror, ismaxit

      ! Initializations.
      rate = one
      rlx = 0.4_dp
      iernew = 0
      ires = 0
      iersl = 0
      deltanorm = zero

      if (solver%iterative) then
         ! Save residual in SAVR. Compute norm of (P-inverse)*(residual).
         savr = delta
         call ic_residual_norm(neq, y, t, ydot, savr, r, cj, tscale, wt, solver, &
                               problem, stats, ires, 1, ierr, fnorm, epslin)
         stats%nps = stats%nps + 1
         if (ires /= 0 .or. ierr /= 0) then
            iernew = 3
            if (ires <= -2 .or. ierr < 0) iernew = -1
            return
         end if
      else
         ! Compute a new step vector DELTA by back-substitution. Get norm of DELTA.
         call solver%solve(problem, stats, t, y, ydot, savr, delta, wt, cj, epslin, &
                           ires, iersl)
         if (ires /= 0 .or. iersl /= 0) then
            ! (LINPACK does not fail here; a solver of the user can.)
            iernew = 3
            if (ires <= -2 .or. iersl < 0) iernew = -1
            return
         end if
         deltanorm = weighted_rms_norm(neq, delta, wt)
         fnorm = deltanorm
         if (tscale > zero) fnorm = fnorm*tscale*abs(cj)
      end if

      ! Return now if residual norm is <= EPSCON.
      if (fnorm <= epscon) return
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
            call solver%solve(problem, stats, t, y, ydot, savr, delta, wt, cj, epslin, &
                              ires, iersl)
            if ((ires /= 0) .or. (iersl /= 0)) then
               iserror = .true.
               exit
            end if

            ! Get norm of DELTA. Return now if DELTA is zero.
            deltanorm = weighted_rms_norm(neq, delta, wt)
            if (deltanorm == zero) exit
            if (.not. (deltanorm <= huge(one))) then ! NaN
               iserror = .true.
               exit
            end if
         end if

         ! Call linesearch routine for global strategy and set RATE.
         oldfnorm = fnorm
         call ic_line_search(neq, y, t, ydot, savr, cj, tscale, delta, deltanorm, wt, &
                             solver, lsoff, stptol, iret, problem, stats, ires, fnorm, &
                             icopt, idy, r, epslin, yic, ydotic, icnflg, icnstr, rlx)
         rate = fnorm/oldfnorm

         ! Check for error condition from linesearch, and for a NaN.
         if (iret /= 0 .or. .not. (fnorm <= huge(one))) then
            iserror = .true.
            exit
         end if

         ! Test for convergence of the iteration, and return or loop.
         if (fnorm <= epscon) exit

         ! The iteration has not yet converged. Update M.
         ! Test whether the maximum number of iterations have been tried.
         m = m + 1
         if (m >= maxit) then
            ismaxit = .true.
            exit
         end if

         ! Prepare the next iteration: the residual of the line search is the next step
         ! (direct), or the step is computed again from the residual SAVR (Krylov).
         if (solver%iterative) then
            delta = savr
         else
            delta = r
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

   impure subroutine ic_line_search(neq, y, t, ydot, savr, cj, tscale, p, pnorm, wt, &
                                    solver, lsoff, stptol, iret, problem, stats, ires, &
                                    fnorm, icopt, idy, r, epslin, ynew, ydotnew, &
                                    icnflg, icnstr, rlx)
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
   !! preconditioner. It is the one routine for the direct and the Krylov linear solvers
   !! (formerly `dlinsd` and `dlinsk`). The Krylov method counts the preconditioner
   !! solves (`nps`), and `savr` is used by it only.
   !!
   !! In DASKR: `DLINSIN`.


      integer, intent(in) :: neq
         !! Problem size.
      real(dp), intent(inout) :: y(neq)
         !! On entry, the current solution vector. On return, the new solution vector.
      real(dp), intent(in) :: t
         !! Independent variable.
      real(dp), intent(inout) :: ydot(neq)
         !! On entry, the current derivative vector. On return, the new derivative vector.
      real(dp), intent(inout) :: savr(neq)
         !! Residual (Krylov).
      real(dp), intent(in) :: cj
         !! Scalar used in forming the system Jacobian.
      real(dp), intent(in) :: tscale
         !! Scale factor in `t`, used in the stopping tests if positive. If positive, the
         !! weighted norms are multiplied by `tscale*abs(cj)`.
      real(dp), intent(inout) :: p(neq)
         !! Approximate Newton step used in backtracking.
      real(dp), intent(inout) :: pnorm
         !! Weighted root mean square norm of `p`.
      real(dp), intent(inout) :: wt(neq)
         !! Scaling factors.
      type(linear_solver), intent(inout) :: solver
         !! Linear solver of the Newton iterations.
      logical, intent(in) :: lsoff
         !! Flag showing whether the linesearch algorithm is turned off.
      real(dp), intent(in) :: stptol
         !! Tolerance used in calculating the minimum lambda (`rl`) value allowed.
      integer, intent(out) :: iret
         !! Return flag.
         !! `0`: a satisfactory (y,y') was found.
         !! `1`: the routine failed to find a new (y,y') pair that was sufficiently
         !! distinct from the current one.
         !! `2`: a failure in `res` or in the preconditioner.
      class(dae_problem), intent(inout) :: problem
         !! The problem: residual and preconditioner routines.
      type(daskr_statistics), intent(inout) :: stats
         !! Counters.
      integer, intent(inout) :: ires
         !! Error flag of the residual.
      real(dp), intent(inout) :: fnorm
         !! On entry, the norm of the preconditioned residual at the current point. On
         !! return, the norm at the new point.
      integer, intent(in) :: icopt
         !! Initial condition option (`1` or `2`).
      integer, intent(in) :: idy(neq)
         !! Array indicating which variables are differential and which are algebraic.
      real(dp), intent(inout) :: r(neq)
         !! Work array: the preconditioned residual at the new point.
      real(dp), intent(in) :: epslin
         !! Tolerance of the Krylov linear solver.
      real(dp), intent(out) :: ynew(neq)
         !! Work array.
      real(dp), intent(out) :: ydotnew(neq)
         !! Work array.
      integer, intent(in) :: icnflg
         !! Constraint flag.
      integer, intent(in) :: icnstr(neq)
         !! Flags for checking constraints.
      real(dp), intent(in) :: rlx
         !! Relaxation factor for the constraint check.

      real(dp), parameter :: alpha = 1e-4_dp
      integer :: ierr, ivar
      real(dp) :: f1norm, f1normp, fnormp, ratio, ratio1, rl, rlmin, slpi, tau

      f1norm = (fnorm**2)/2
      ratio = one
      tau = pnorm
      rl = one

      ! Check for violations of the constraints, if any are imposed.
      ! If any violations are found, the step vector P is rescaled, and the
      ! constraint check is repeated, until no violations are found.
      if (icnflg /= 0) then
         do
            call ic_update(neq, y, ydot, cj, rl, p, icopt, idy, ynew, ydotnew)
            call check_constraints(neq, y, ynew, icnstr, tau, rlx, iret, ivar)
            if (iret /= 1) exit
            ratio1 = tau/pnorm
            ratio = ratio*ratio1
            p = p*ratio1
            pnorm = tau
            if (pnorm <= stptol) then
               iret = 1
               return
            end if
         end do
      end if

      slpi = -2*f1norm*ratio
      rlmin = stptol/pnorm

      ! Begin iteration to find RL value satisfying alpha-condition.
      ! Update YNEW and YDOTNEW, then compute norm of new scaled residual and
      ! perform alpha condition test. If RL becomes less than RLMIN, i.e. no satisfactory
      ! YNEW,YDOTNEW can be found sufficiently distinct from Y,YDOT, then terminate
      ! with IRET = 1.
      do
         call ic_update(neq, y, ydot, cj, rl, p, icopt, idy, ynew, ydotnew)
         call ic_residual_norm(neq, ynew, t, ydotnew, savr, r, cj, tscale, wt, solver, &
                               problem, stats, ires, 0, ierr, fnormp, epslin)
         stats%nre = stats%nre + 1
         ! Krylov: the preconditioner solve was done if the residual succeeded.
         if (solver%iterative .and. ires >= 0) stats%nps = stats%nps + 1
         if (ires /= 0 .or. ierr /= 0) then
            iret = 2
            if (ierr < 0) ires = -2
            return
         end if

         if (.not. lsoff) then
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

   impure subroutine ic_residual_norm(neq, y, t, ydot, savr, r, cj, tscale, wt, solver, &
                                      problem, stats, ires, irin, ierr, rnorm, epslin)
   !! This routine calculates the scaled preconditioned norm of the residual
   !! \(G(t,y,\dot{y})\), for the line search of the initial condition calculation. It is
   !! the one routine for the direct and the Krylov linear solvers (formerly `dfnrmd` and
   !! `dfnrmk`). A direct method evaluates the residual into `r`, and applies the inverse
   !! of the iteration matrix to it; a Krylov method evaluates the residual into `savr`
   !! (unless `irin = 1`, where `savr` is the residual already), copies it to `r`, and
   !! applies the inverse of the left preconditioner.
   !!
   !! In DASKR: `DFNRMIN`.


      integer, intent(in) :: neq
         !! Problem size.
      real(dp), intent(in) :: y(neq)
         !! Current solution vector.
      real(dp), intent(in) :: t
         !! Independent variable.
      real(dp), intent(in) :: ydot(neq)
         !! Current derivative vector.
      real(dp), intent(inout) :: savr(neq)
         !! Residual, for the Krylov method: input if `irin = 1`, output otherwise.
      real(dp), intent(inout) :: r(neq)
         !! Work array: the preconditioned residual.
      real(dp), intent(in) :: cj
         !! Scalar used in forming the system Jacobian.
      real(dp), intent(in) :: tscale
         !! Scale factor in `t`, used in the stopping tests if positive. If positive, the
         !! norm is multiplied by `tscale*abs(cj)`.
      real(dp), intent(inout) :: wt(neq)
         !! Scaling factors.
      type(linear_solver), intent(inout) :: solver
         !! Linear solver of the Newton iterations.
      class(dae_problem), intent(inout) :: problem
         !! The problem: residual and preconditioner routines.
      type(daskr_statistics), intent(inout) :: stats
         !! Counters.
      integer, intent(inout) :: ires
         !! Error flag of the procedures of the user: negative if one failed.
      integer, intent(in) :: irin
         !! Krylov method: `1` if `savr` holds the residual on entry, `0` to evaluate it.
         !! A direct method always evaluates it.
      integer, intent(out) :: ierr
         !! Error flag of the linear solver or preconditioner: `1` recoverable, `-1` not.
      real(dp), intent(out) :: rnorm
         !! Weighted root mean square norm of the preconditioned residual.
      real(dp), intent(in) :: epslin
         !! Tolerance of the Krylov preconditioner solve.

      ierr = 0

      if (solver%iterative) then
         ! Call RES routine if IRIN = 0.
         if (irin == 0) then
            ires = 0
            call problem%residual(t, y, ydot, cj, savr, ires)
            ! The call to `res` is counted by the caller ([[ic_line_search]]).
            if (ires < 0) return
         end if
         r(1:neq) = savr(1:neq)
      else
         ! Call RES routine.
         ires = 0
         call problem%residual(t, y, ydot, cj, r, ires)
         if (ires < 0) return
      end if

      ! Apply inverse of the Jacobian (direct) or of the left preconditioner (Krylov) to
      ! vector R. The calls of the preconditioner are counted by the callers.
      call solver%precondition(problem, stats, t, y, ydot, savr, cj, wt, r, epslin, ires, &
                               ierr)
      if (ires /= 0 .or. ierr /= 0) return

      ! Calculate norm of R.
      rnorm = weighted_rms_norm(neq, r, wt)
      if (tscale > zero) rnorm = rnorm*tscale*abs(cj)

   end subroutine ic_residual_norm

end module daskr_initial
