!-----------------------------------------------------------------------------------------
! Adapted from original Fortran code in `original/solver/ddaskr.f`
!-----------------------------------------------------------------------------------------

module daskr_bdf
!! One step of the variable-order BDF method, and interpolation of the solution.

   use daskr_kinds, only: dp, zero, one, two
   use daskr_problem, only: jack_t, psol_t, res_t
   use daskr_workspace, only: iwloc_mxord, iwloc_ncfn, iwloc_netf, iwloc_nst
   use daskr_norms, only: ddwnrm
   implicit none
   private

   public :: ddstp, ddatrp

contains

   subroutine ddstp( &
      t, y, ydot, neq, res, jac, psol, h, wt, vt, &
      jstart, idid, rpar, ipar, phi, savr, delta, e, rwm, iwm, &
      alpha, beta, gama, psi, sigma, cj, cjold, hold, s, hmin, uround, &
      epli, sqrtn, rsqrtn, epscon, iphase, jcalc, jflg, k, kold, ns, nonneg, ntype, nls)

   !! This routine solves a system of differential/algebraic equations of the form:
   !!
   !! $$ G(t,y,\dot{y}) = 0 $$
   !!
   !! for one step (normally from \(t\) to \(t+h\)). The methods used are modified divided
   !! difference, fixed leading coefficient forms of backward differentiation formulas.
   !! The code adjusts the stepsize and order to control the local error per step.


      real(dp), intent(inout) :: t
         !! Independent variable.
      integer, intent(in) :: neq
         !! Problem size.
      real(dp), intent(inout) :: ydot(neq)
         !! Derivative of solution vector after successful step.
      real(dp), intent(inout) :: y(neq)
         !! Solution vector.
      procedure(res_t) :: res
         !! User-defined residuals routine.
      ! `jac` has two possible interfaces, depending on the method: [[jac_t]] (direct) or
      ! [[jack_t]] (Krylov). It remains an `external` dummy argument until wave 3.
      external :: jac
         !! User-defined Jacobian or preconditioner setup routine.
      procedure(psol_t) :: psol
         !! User-defined preconditioner routine.
      real(dp), intent(inout) :: h
         !! Step size.
      real(dp), intent(inout) :: wt(neq)
         !! Weights for error control.
      real(dp), intent(inout) :: vt(neq)
         !! Masked weights for error control.
      integer, intent(inout) :: jstart
         !! Flag indicating whether this is the first call to this routine.
         !! If `jstart = 0`, then this is the first call, otherwise it is not.
      integer, intent(inout) :: idid
         !! Completion flag.
      real(dp), intent(inout) :: rpar(*)
         !! User real workspace.
      integer, intent(inout) :: ipar(*)
         !! User integer workspace.
      real(dp), intent(inout) :: phi(neq, *)
         !! Array of divided differences used by the Newton iteration.
      real(dp), intent(inout) :: savr(neq)
         !! Real work array.
      real(dp), intent(inout) :: delta(neq)
         !! Real work array.
      real(dp), intent(out) :: e(neq)
         !! Error accumulation vector.
      real(dp), intent(inout) :: rwm(*)
         !! Real workspace for the linear system solver.
      integer, intent(inout) :: iwm(*)
         !! Integer workspace for the linear system solver.
      real(dp), intent(inout) :: alpha(*)
         !! Ratios of `h` to the sums of the last step sizes: `h/psi(i)`.
      real(dp), intent(inout) :: beta(*)
         !! Factors that change `phi` to the differences for the current step size.
      real(dp), intent(inout) :: gama(*)
         !! Coefficients of the predictor of `ydot`.
      real(dp), intent(inout) :: psi(*)
         !! Sums of the last step sizes: `psi(i)` is the distance from the new `t` to the
         !! `i`-th point before it.
      real(dp), intent(inout) :: sigma(*)
         !! Coefficients of the error estimates.
      real(dp), intent(inout) :: cj
         !! Scalar used in forming the system Jacobian.
      real(dp), intent(inout) :: cjold
         !! Value of `cj` as of the last call to [[dmatd]]. Accounts for changes in `cj`
         !! needed to decide whether to call [[dmatd]].
      real(dp), intent(inout) :: hold
         !! Step size of the last successful step.
      real(dp), intent(inout) :: s
         !! Convergence factor for the Newton iteration.
      real(dp), intent(in) :: hmin
         !! Minimum step size.
      real(dp), intent(in) :: uround
         !! Unit roundoff.
      real(dp), intent(in) :: epli ! @note: not the same as 'epslin'!
         !! Convergence test constant for the iterative solution of linear systems. See
         !! [[ddaskr]] for details.
      real(dp), intent(in) :: sqrtn
         !! Square root of `neq`.
      real(dp), intent(in) :: rsqrtn
         !! Reciprocal of square root of `neq`.
      real(dp), intent(in) :: epscon
         !! Tolerance for convergence of the Newton iteration.
      integer, intent(inout) :: iphase
         !! `0` in the initial phase, where the order is raised and the step size doubled
         !! at every step; `1` afterwards.
      integer, intent(inout) :: jcalc
         !! Flag indicating whether the Jacobian matrix needs to be updated.
      integer, intent(in) :: jflg
         !! Flag indicating whether a `jac` routine is supplied by the user.
      integer, intent(inout) :: k
         !! Order of the method for the current step; on return, for the next step.
      integer, intent(inout) :: kold
         !! Order of the last successful step.
      integer, intent(inout) :: ns
         !! Number of steps taken with the current step size and order.
      integer, intent(in) :: nonneg
         !! Flag indicating whether nonnegativity constraints are imposed on the solution.
      integer, intent(in) :: ntype
         !! Type of the nonlinear solver.
      ! `nls` has two possible interfaces, those of [[dnedd]] (direct methods) and
      ! [[dnedk]] (Krylov methods). It remains an `external` dummy argument until wave 3.
      external :: nls
         !! Nonlinear solver of one step: [[dnedd]] or [[dnedk]].

      integer :: i, iernls, j, kdiff, km1, knew, kp1, kp2, ncf, nef, nsp1
      real(dp) :: alpha0, alphas, cjlast, ck, enorm, erk, erkm1, erkm2, erkp1, err, est, &
                  r, temp1, temp2, terk, terkm1, terkm2, terkp1, told
      logical :: lower, retry

      told = t
      ncf = 0
      nef = 0

      ! On the first step, set the order to 1 and initialize other variables.
      if (jstart == 0) then
         k = 1
         kold = 0
         hold = zero
         psi(1) = h
         cj = 1/h
         iphase = 0
         ns = 0
      end if

      ! Try the step, until it is successful or there have been too many failures.
      do

         !--------------------------------------------------------------------------------
         ! Compute the coefficients of the formulas for this step.
         !--------------------------------------------------------------------------------

         kp1 = k + 1
         kp2 = k + 2
         km1 = k - 1
         if ((h /= hold) .or. (k /= kold)) ns = 0
         ns = min(ns + 1, kold + 2)
         nsp1 = ns + 1

         if (kp1 >= ns) then
            beta(1) = one
            alpha(1) = one
            temp1 = h
            gama(1) = zero
            sigma(1) = one
            do i = 2, kp1
               temp2 = psi(i - 1)
               psi(i - 1) = temp1
               beta(i) = beta(i - 1)*psi(i - 1)/temp2
               temp1 = temp2 + h
               alpha(i) = h/temp1
               sigma(i) = (i - 1)*sigma(i - 1)*alpha(i)
               gama(i) = gama(i - 1) + alpha(i - 1)/h
            end do
            psi(kp1) = temp1
         end if

         alphas = zero
         alpha0 = zero
         do i = 1, k
            alphas = alphas - one/i
            alpha0 = alpha0 - alpha(i)
         end do

         ! Leading coefficient
         cjlast = cj
         cj = -alphas/h

         ! Error coefficient for variable step size
         ck = abs(alpha(kp1) + alphas - alpha0)
         ck = max(ck, alpha(kp1))

         ! Change PHI to PHI STAR
         do j = nsp1, kp1
            phi(:, j) = beta(j)*phi(:, j)
         end do

         t = t + h
         idid = 1

         !--------------------------------------------------------------------------------
         ! Solve the nonlinear system to obtain the solution and its derivative.
         !--------------------------------------------------------------------------------

         call nls(t, y, ydot, neq, &
                  res, jac, psol, h, wt, jstart, idid, rpar, ipar, phi, gama, &
                  savr, delta, e, rwm, iwm, cj, cjold, cjlast, s, &
                  uround, epli, sqrtn, rsqrtn, epscon, jcalc, jflg, kp1, &
                  nonneg, ntype, iernls)

         if (iernls == 0) then

            !-----------------------------------------------------------------------------
            ! Estimate the errors at orders `k`, `k-1` and `k-2`, as if a constant step
            ! size was used, and decide whether to lower the order.
            !-----------------------------------------------------------------------------

            enorm = ddwnrm(neq, e, vt, rpar, ipar)
            erk = sigma(k + 1)*enorm
            terk = (k + 1)*erk
            est = erk
            knew = k

            if (k /= 1) then
               delta = phi(:, kp1) + e
               erkm1 = sigma(k)*ddwnrm(neq, delta, vt, rpar, ipar)
               terkm1 = k*erkm1
               if (k > 2) then
                  delta = delta + phi(:, k)
                  erkm2 = sigma(k - 1)*ddwnrm(neq, delta, vt, rpar, ipar)
                  terkm2 = (k - 1)*erkm2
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
            if (.not. (err > one)) exit

         end if

         !--------------------------------------------------------------------------------
         ! The step is unsuccessful. Restore `t`, `phi` and `psi`. Reduce the step
         ! size and try again, or return with an error flag.
         !--------------------------------------------------------------------------------

         iphase = 1
         t = told
         do j = nsp1, kp1
            temp1 = 1/beta(j)
            phi(:, j) = temp1*phi(:, j)
         end do
         psi(1:kp1 - 1) = psi(2:kp1) - h

         if (iernls < 0) then

            ! The nonlinear solver failed, and cannot recover.
            iwm(iwloc_ncfn) = iwm(iwloc_ncfn) + 1
            retry = .false.

         else if (iernls > 0) then

            ! The nonlinear solver failed to converge.
            iwm(iwloc_ncfn) = iwm(iwloc_ncfn) + 1
            ncf = ncf + 1
            r = 0.25_dp
            h = h*r
            retry = ncf < 10 .and. abs(h) >= hmin
            if (.not. retry) then
               if (idid == 1) idid = -7
               if (nef >= 3) idid = -9
            end if

         else

            ! The error test failed. The first time, the new step size depends on the
            ! error estimate; from the third time on, the order is set to 1.
            nef = nef + 1
            iwm(iwloc_netf) = iwm(iwloc_netf) + 1
            if (nef == 1) then
               k = knew
               temp2 = real(k + 1, dp)
               r = 0.9_dp*(2*est + 1e-4_dp)**(-1/temp2)
               r = max(0.25_dp, min(0.9_dp, r))
            else if (nef == 2) then
               k = knew
               r = 0.25_dp
            else
               k = 1
               r = 0.25_dp
            end if
            h = h*r
            retry = abs(h) >= hmin
            if (.not. retry) idid = -6

         end if

         if (.not. retry) then
            ! Restore `y` to its last value, and interpolate to find `ydot`. The callbacks
            ! could have changed `idid` to a nonnegative value.
            call ddatrp(t, t, y, ydot, neq, k, phi, psi)
            jstart = 1
            if (idid >= 0) idid = -7
            return
         end if

         if (kold == 0) then
            ! First step
            psi(1) = h
            phi(:, 2) = r*phi(:, 2)
         end if

      end do

      !-----------------------------------------------------------------------------------
      ! The step is successful. Determine the best order and step size for the next step.
      !-----------------------------------------------------------------------------------

      idid = 1
      iwm(iwloc_nst) = iwm(iwloc_nst) + 1
      kdiff = k - kold
      kold = k
      hold = h

      if (knew == km1 .or. k == iwm(iwloc_mxord)) iphase = 1

      if (iphase == 0) then

         ! Initial phase: raise the order and double the step size.
         k = kp1
         h = 2*h

      else

         if (knew == km1) then

            k = km1
            est = erkm1

         else if (.not. (k == iwm(iwloc_mxord) .or. kp1 >= ns .or. kdiff == 1)) then

            ! Estimate the error at order `k+1`, unless the order is already the maximum,
            ! the step size was not constant, or the previous step raised the order.
            delta = e - phi(:, kp2)
            erkp1 = (one/(k + 2))*ddwnrm(neq, delta, vt, rpar, ipar)
            terkp1 = (k + 2)*erkp1
            if (k > 1) then
               if (terkm1 <= min(terk, terkp1)) then
                  k = km1
                  est = erkm1
               else if (.not. (terkp1 >= terk)) then
                  k = kp1
                  est = erkp1
               end if
            else if (.not. (terkp1 >= terk/2)) then
               k = kp1
               est = erkp1
            end if

         end if

         temp2 = real(k + 1, dp)
         r = (2*est + 1e-4_dp)**(-1/temp2)
         if (.not. (r < two)) then
            h = 2*h
         else if (.not. (r > one)) then
            r = max(0.5_dp, min(0.9_dp, r))
            h = h*r
         end if

      end if

      ! Update the differences for the next step.
      if (kold /= iwm(iwloc_mxord)) phi(:, kp2) = e
      phi(:, kp1) = phi(:, kp1) + e
      do j = kp1 - 1, 1, -1
         phi(:, j) = phi(:, j) + phi(:, j + 1)
      end do
      jstart = 1

   end subroutine ddstp

   pure subroutine ddatrp(t, tout, yout, ydotout, neq, kold, phi, psi)
   !! The methods in subroutine [[ddstp]] use polynomials to approximate the solution.
   !! This routine approximates the solution and its derivative at `tout` by evaluating
   !! one of these polynomials, and its derivative, there. Information defining the
   !! polynomial is passed from the caller.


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

   end subroutine ddatrp

end module daskr_bdf
