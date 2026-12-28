module daskr_bdf
!! One step of the variable-order BDF method, and interpolation of the solution.

   use daskr_kinds, only: dp, i8, zero, one, two
   use daskr_problem, only: dae_problem
   use daskr_stats, only: daskr_statistics
   use daskr_linear_solver, only: linear_solver
   use daskr_norms, only: weighted_rms_norm
   use daskr_nonlinear, only: newton_state, nonlinear_solve
   use daskr_status_codes, only: DASKR_CONVERGENCE_AND_ERROR_TEST_FAILED, &
      DASKR_CONVERGENCE_FAILED, DASKR_ERROR_TEST_FAILED, DASKR_STEP_TAKEN
   implicit none
   private

   public :: bdf_state, bdf_init, bdf_step, bdf_solution, limit_to_nonnegative

   type :: bdf_state
   !! State of the BDF method that is kept between the steps. The step size `h`, the
   !! independent variable `tn` and the flag `first_step` are arguments of [[bdf_step]].
      integer :: maxord = 5
         !! Maximum order of the method (at most 5).
      logical :: nonneg = .false.
         !! Impose nonnegativity constraints on the solution.
      real(dp), allocatable :: phi(:, :)
         !! Divided differences, `neq` by `maxord + 1`.
      real(dp) :: alpha(6) = zero
         !! Ratios of `h` to the sums of the last step sizes: `h/psi(i)` (6 elements).
      real(dp) :: beta(6) = zero
         !! Factors that change `phi` to the differences for the current step size (6
         !! elements).
      real(dp) :: gamma(6) = zero
         !! Coefficients of the predictor of `ydot` (6 elements).
      real(dp) :: psi(6) = zero
         !! Sums of the last step sizes: `psi(i)` is the distance from the new `t` to the
         !! `i`-th point before it (6 elements).
      real(dp) :: sigma(6) = zero
         !! Coefficients of the error estimates (6 elements).
      real(dp) :: cj = zero
         !! Scalar used in forming the system Jacobian.
      real(dp) :: hold = zero
         !! Step size of the last successful step.
      integer :: k = 0
         !! Order of the method for the current step; on return of [[bdf_step]], for the
         !! next step.
      integer :: kold = 0
         !! Order of the last successful step.
      integer :: ns = 0
         !! Number of steps taken with the current step size and order.
      integer :: iphase = 0
         !! `0` in the initial phase, where the order is raised and the step size doubled
         !! at every step; `1` afterwards.
   end type bdf_state

contains

   pure subroutine bdf_init(bdf, neq, ncphi, ierr)
   !! Allocates the arrays of `bdf` for a problem of size `neq`, and sets all values to
   !! zero (the maximum order to 5).
      type(bdf_state), intent(out) :: bdf
         !! State of the BDF method.
      integer, intent(in) :: neq
         !! Problem size.
      integer, intent(in) :: ncphi
         !! Number of columns of `phi`: the maximum order + 1.
      integer, intent(out) :: ierr
         !! `0` success; `1` out of memory (or `phi` has more elements than `huge(0)`).
         !! After an error, the caller frees the arrays.

      ierr = 0
      if (int(neq, i8)*ncphi > huge(0)) then
         ierr = 1
         return
      end if
      allocate (bdf%phi(neq, ncphi), stat=ierr)
      if (ierr /= 0) then
         ierr = 1
         return
      end if
      bdf%phi = zero
   end subroutine bdf_init

   impure subroutine bdf_step(t, y, ydot, neq, problem, stats, solver, h, wt, vt, &
                              first_step, idid, bdf, newton, hmin, epli)

   !! This routine solves a system of differential/algebraic equations of the form:
   !!
   !! $$ G(t,y,\dot{y}) = 0 $$
   !!
   !! for one step (normally from \(t\) to \(t+h\)). The methods used are modified divided
   !! difference, fixed leading coefficient forms of backward differentiation formulas.
   !! The code adjusts the stepsize and order to control the local error per step.
   !!
   !! In DASKR: `DDSTP`.


      real(dp), intent(inout) :: t
         !! Independent variable.
      integer, intent(in) :: neq
         !! Problem size.
      real(dp), intent(inout) :: ydot(neq)
         !! Derivative of solution vector after successful step.
      real(dp), intent(inout) :: y(neq)
         !! Solution vector.
      class(dae_problem), intent(inout) :: problem
         !! The problem: residual, Jacobian or preconditioner routines.
      type(daskr_statistics), intent(inout) :: stats
         !! Counters; `nst`, `netf`, `ncfn` and those of the nonlinear solver are updated.
      type(linear_solver), intent(inout) :: solver
         !! Linear solver of the Newton iterations.
      real(dp), intent(inout) :: h
         !! Step size.
      real(dp), intent(inout) :: wt(neq)
         !! Weights for error control.
      real(dp), intent(in), optional :: vt(neq)
         !! Masked weights for error control (the algebraic variables have no weight).
         !! If absent, `wt` is used: this is not a copy, because the Krylov solver
         !! scales `wt` and the last bits change.
      logical, intent(inout) :: first_step
         !! This is the first step (`jstart = 0` in DASKR). `.false.` on return.
      integer, intent(inout) :: idid
         !! Completion flag.
      type(bdf_state), intent(inout) :: bdf
         !! State of the BDF method: `phi`, `alpha`, `beta`, `gamma`, `psi`, `sigma`,
         !! `cj`, `hold`, `k`, `kold`, `ns`, `iphase` and the maximum order `maxord`.
      type(newton_state), intent(inout) :: newton
         !! State of the Newton iteration: `s`, `jcalc`, `savr`, `delta` and `e`. `delta`
         !! is also a work array of the step; `e` is the error accumulation vector.
      real(dp), intent(in) :: hmin
         !! Minimum step size.
      real(dp), intent(in) :: epli ! @note: not the same as 'epslin'!
         !! Convergence test constant for the iterative solution of linear systems
         !! ([[daskr_config]]: `krylov_tolerance`).

      integer :: i, iernls, j, kdiff, km1, knew, kp1, kp2, ncf, nef, nsp1
      real(dp) :: alpha0, alphas, cjlast, ck, enorm, erk, erkm1, erkm2, erkp1, err, est, &
                  r, temp1, temp2, terk, terkm1, terkm2, terkp1, told
      logical :: lower, retry

      told = t
      ncf = 0
      nef = 0

      ! On the first step, set the order to 1 and initialize other variables.
      if (first_step) then
         bdf%k = 1
         bdf%kold = 0
         bdf%hold = zero
         bdf%psi(1) = h
         bdf%cj = 1/h
         bdf%iphase = 0
         bdf%ns = 0
      end if

      ! Set before any use (`est`, `knew` after a converged corrector iteration, `erkm1`,
      ! `terkm1` if k > 1); the assignments only silence -Wmaybe-uninitialized.
      est = zero
      knew = bdf%k
      erkm1 = zero
      terkm1 = zero

      ! Try the step, until it is successful or there have been too many failures.
      do

         !--------------------------------------------------------------------------------
         ! Compute the coefficients of the formulas for this step.
         !--------------------------------------------------------------------------------

         kp1 = bdf%k + 1
         kp2 = bdf%k + 2
         km1 = bdf%k - 1
         if ((h /= bdf%hold) .or. (bdf%k /= bdf%kold)) bdf%ns = 0
         bdf%ns = min(bdf%ns + 1, bdf%kold + 2)
         nsp1 = bdf%ns + 1

         if (kp1 >= bdf%ns) then
            bdf%beta(1) = one
            bdf%alpha(1) = one
            temp1 = h
            bdf%gamma(1) = zero
            bdf%sigma(1) = one
            do i = 2, kp1
               temp2 = bdf%psi(i - 1)
               bdf%psi(i - 1) = temp1
               bdf%beta(i) = bdf%beta(i - 1)*bdf%psi(i - 1)/temp2
               temp1 = temp2 + h
               bdf%alpha(i) = h/temp1
               bdf%sigma(i) = (i - 1)*bdf%sigma(i - 1)*bdf%alpha(i)
               bdf%gamma(i) = bdf%gamma(i - 1) + bdf%alpha(i - 1)/h
            end do
            bdf%psi(kp1) = temp1
         end if

         alphas = zero
         alpha0 = zero
         do i = 1, bdf%k
            alphas = alphas - one/i
            alpha0 = alpha0 - bdf%alpha(i)
         end do

         ! Leading coefficient
         cjlast = bdf%cj
         bdf%cj = -alphas/h

         ! Error coefficient for variable step size
         ck = abs(bdf%alpha(kp1) + alphas - alpha0)
         ck = max(ck, bdf%alpha(kp1))

         ! Change PHI to PHI STAR
         do j = nsp1, kp1
            bdf%phi(:, j) = bdf%beta(j)*bdf%phi(:, j)
         end do

         t = t + h
         idid = DASKR_STEP_TAKEN

         !--------------------------------------------------------------------------------
         ! Solve the nonlinear system to obtain the solution and its derivative.
         !--------------------------------------------------------------------------------

         call nonlinear_solve(t, y, ydot, neq, problem, stats, solver, h, wt, &
                              first_step, idid, bdf%phi, bdf%gamma, newton, bdf%cj, &
                              cjlast, epli, kp1, bdf%nonneg, iernls)

         if (iernls == 0) then

            !-----------------------------------------------------------------------------
            ! Estimate the errors at orders `k`, `k-1` and `k-2`, as if a constant step
            ! size was used, and decide whether to lower the order.
            !-----------------------------------------------------------------------------

            enorm = vnorm(newton%e)
            erk = bdf%sigma(bdf%k + 1)*enorm
            terk = (bdf%k + 1)*erk
            est = erk
            knew = bdf%k

            if (bdf%k /= 1) then
               ! (Loops, here and below: an array expression can need a temporary array)
               do i = 1, neq
                  newton%delta(i) = bdf%phi(i, kp1) + newton%e(i)
               end do
               erkm1 = bdf%sigma(bdf%k)*vnorm(newton%delta)
               terkm1 = bdf%k*erkm1
               if (bdf%k > 2) then
                  do i = 1, neq
                     newton%delta(i) = newton%delta(i) + bdf%phi(i, bdf%k)
                  end do
                  erkm2 = bdf%sigma(bdf%k - 1)*vnorm(newton%delta)
                  terkm2 = (bdf%k - 1)*erkm2
                  lower = .not. (max(terkm1, terkm2) > terk)
               else
                  lower = terkm1 <= terk/2
               end if
               if (lower) then
                  knew = km1
                  est = erkm1
               end if
            end if

            ! Error test with the local error of this step
            err = ck*enorm
            if (err <= one) exit ! (not if it is a NaN)

         end if

         !--------------------------------------------------------------------------------
         ! The step is unsuccessful. Restore `t`, `phi` and `psi`. Reduce the step
         ! size and try again, or return with an error flag.
         !--------------------------------------------------------------------------------

         bdf%iphase = 1
         t = told
         do j = nsp1, kp1
            temp1 = 1/bdf%beta(j)
            bdf%phi(:, j) = temp1*bdf%phi(:, j)
         end do
         bdf%psi(1:kp1 - 1) = bdf%psi(2:kp1) - h

         if (iernls < 0) then

            ! The nonlinear solver failed, and cannot recover.
            stats%ncfn = stats%ncfn + 1
            retry = .false.

         else if (iernls > 0) then

            ! The nonlinear solver failed to converge.
            stats%ncfn = stats%ncfn + 1
            ncf = ncf + 1
            r = 0.25_dp
            h = h*r
            retry = ncf < 10 .and. abs(h) >= hmin
            if (.not. retry) then
               if (idid == DASKR_STEP_TAKEN) idid = DASKR_CONVERGENCE_FAILED
               if (nef >= 3) idid = DASKR_CONVERGENCE_AND_ERROR_TEST_FAILED
            end if

         else

            ! The error test failed. The first time, the new step size depends on the
            ! error estimate; from the third time on, the order is set to 1.
            nef = nef + 1
            stats%netf = stats%netf + 1
            if (nef == 1) then
               bdf%k = knew
               temp2 = real(bdf%k + 1, dp)
               r = 0.9_dp*(2*est + 1e-4_dp)**(-1/temp2)
               r = max(0.25_dp, min(0.9_dp, r))
               if (.not. (est <= huge(one))) r = 0.25_dp
            else if (nef == 2) then
               bdf%k = knew
               r = 0.25_dp
            else
               bdf%k = 1
               r = 0.25_dp
            end if
            h = h*r
            retry = abs(h) >= hmin
            if (.not. retry) idid = DASKR_ERROR_TEST_FAILED

         end if

         if (.not. retry) then
            ! Restore `y` to its last value, and interpolate to find `ydot`. The callbacks
            ! could have changed `idid` to a nonnegative value.
            call bdf_interpolate(t, t, y, ydot, neq, bdf%k, bdf%phi, bdf%psi)
            call limit_to_nonnegative(bdf, y)
            first_step = .false.
            if (idid >= 0) idid = DASKR_CONVERGENCE_FAILED
            return
         end if

         if (bdf%kold == 0) then
            ! First step
            bdf%psi(1) = h
            bdf%phi(:, 2) = r*bdf%phi(:, 2)
         end if

      end do

      !-----------------------------------------------------------------------------------
      ! The step is successful. Determine the best order and step size for the next step.
      !-----------------------------------------------------------------------------------

      idid = DASKR_STEP_TAKEN
      stats%nst = stats%nst + 1
      kdiff = bdf%k - bdf%kold
      bdf%kold = bdf%k
      bdf%hold = h

      if (knew == km1 .or. bdf%k == bdf%maxord) bdf%iphase = 1

      if (bdf%iphase == 0) then

         ! Initial phase: raise the order and double the step size.
         bdf%k = kp1
         h = 2*h

      else

         if (knew == km1) then

            bdf%k = km1
            est = erkm1

         else if (.not. (bdf%k == bdf%maxord .or. kp1 >= bdf%ns .or. kdiff == 1)) then

            ! Estimate the error at order `k+1`, unless the order is already the maximum,
            ! the step size was not constant, or the previous step raised the order.
            do i = 1, neq
               newton%delta(i) = newton%e(i) - bdf%phi(i, kp2)
            end do
            erkp1 = (one/(bdf%k + 2))*vnorm(newton%delta)
            terkp1 = (bdf%k + 2)*erkp1
            if (bdf%k > 1) then
               if (terkm1 <= min(terk, terkp1)) then
                  bdf%k = km1
                  est = erkm1
               else if (.not. (terkp1 >= terk)) then
                  bdf%k = kp1
                  est = erkp1
               end if
            else if (.not. (terkp1 >= terk/2)) then
               bdf%k = kp1
               est = erkp1
            end if

         end if

         temp2 = real(bdf%k + 1, dp)
         r = (2*est + 1e-4_dp)**(-1/temp2)
         if (.not. (r < two)) then
            h = 2*h
         else if (.not. (r > one)) then
            r = max(0.5_dp, min(0.9_dp, r))
            h = h*r
         end if

      end if

      ! Update the differences for the next step. The column `kp2` is needed to estimate
      ! the error at order `k+1`. DASKR does not save it at the maximum order, but this
      ! can be raised before the next step: save it whenever the column exists.
      if (kp2 <= size(bdf%phi, 2)) bdf%phi(:, kp2) = newton%e
      bdf%phi(:, kp1) = bdf%phi(:, kp1) + newton%e
      do j = kp1 - 1, 1, -1
         bdf%phi(:, j) = bdf%phi(:, j) + bdf%phi(:, j + 1)
      end do
      first_step = .false.


   contains

      pure real(dp) function vnorm(v)
      !! Weighted norm with `vt`, or with `wt` if `vt` is absent.
         real(dp), intent(in) :: v(neq)

         if (present(vt)) then
            vnorm = weighted_rms_norm(neq, v, vt)
         else
            vnorm = weighted_rms_norm(neq, v, wt)
         end if
      end function vnorm

   end subroutine bdf_step

   pure subroutine bdf_solution(bdf, tn, t, y, ydot)
   !! Solution and derivative at `t`, a point of the last step, which ended at `tn`.
      type(bdf_state), intent(in) :: bdf
         !! State of the BDF method.
      real(dp), intent(in) :: tn
         !! Current value of the independent variable.
      real(dp), intent(in) :: t
         !! Value of the independent variable at which the solution is desired.
      real(dp), intent(out) :: y(size(bdf%phi, 1))
         !! Solution at `t`.
      real(dp), intent(out) :: ydot(size(bdf%phi, 1))
         !! Derivative at `t`.

      call bdf_interpolate(tn, t, y, ydot, size(bdf%phi, 1), bdf%kold, bdf%phi, bdf%psi)
      call limit_to_nonnegative(bdf, y)
   end subroutine bdf_solution

   pure subroutine limit_to_nonnegative(bdf, y)
   !! If the solution must be nonnegative, sets its negative components to zero. That of a
   !! step has none, but the polynomial between two steps can have. (DASKR returns it as
   !! it is.)
      type(bdf_state), intent(in) :: bdf
         !! State of the BDF method.
      real(dp), intent(inout) :: y(:)
         !! Solution.

      integer :: i

      if (.not. bdf%nonneg) return
      do i = 1, size(y)
         if (y(i) < zero) y(i) = zero
      end do
   end subroutine limit_to_nonnegative

   pure subroutine bdf_interpolate(t, tout, yout, ydotout, neq, kold, phi, psi)
   !! The methods in subroutine [[bdf_step]] use polynomials to approximate the solution.
   !! This routine approximates the solution and its derivative at `tout` by evaluating
   !! one of these polynomials, and its derivative, there. Information defining the
   !! polynomial is passed from the caller.
   !!
   !! In DASKR: `DDATRP`.


      real(dp), intent(in) :: t
         !! Current value of the independent variable.
      real(dp), intent(in) :: tout
         !! Value of the independent variable at which the solution is desired.
      integer, intent(in) :: neq
         !! Problem size.
      real(dp), intent(out) :: ydotout(neq)
         !! Interpolated approximation to `ydot` at `tout`.
      real(dp), intent(out) :: yout(neq)
         !! Interpolated approximation to `y` at `tout`.
      integer, intent(in) :: kold
         !! Order used on last successful step.
      real(dp), intent(in) :: phi(neq, kold + 1)
         !! Array of scaled divided differences of `y`.
      real(dp), intent(in) :: psi(kold + 1)
         !! Array of past stepsize history.

      integer :: j
      real(dp) :: c, d, gama, dt

      dt = tout - t
      yout = phi(:, 1)
      ydotout = zero
      c = one
      d = zero
      gama = dt/psi(1)

      do j = 2, kold + 1
         d = d*gama + c/psi(j - 1)
         c = c*gama
         gama = (dt + psi(j - 1))/psi(j)
         yout = yout + c*phi(:, j)
         ydotout = ydotout + d*phi(:, j)
      end do

   end subroutine bdf_interpolate

end module daskr_bdf
