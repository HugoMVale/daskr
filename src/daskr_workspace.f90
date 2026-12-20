!-----------------------------------------------------------------------------------------
! Adapted from original Fortran code in `original/solver/ddaskr.f`
!-----------------------------------------------------------------------------------------

module daskr_workspace
!! Positions of the quantities that the legacy driver keeps between calls in `iwork` and
!! `rwork`. They disappear when the state is moved to derived types.

   implicit none
   private

   public :: iwloc_ml, iwloc_mu, iwloc_mxord, iwloc_mtype, iwloc_jcalc, iwloc_phase, &
             iwloc_k, iwloc_kold, iwloc_ns, iwloc_nstl, iwloc_nst, iwloc_nre, &
             iwloc_nje, iwloc_netf, iwloc_ncfn, iwloc_ncfl, iwloc_leniw, iwloc_lenrw, &
             iwloc_nni, iwloc_nli, iwloc_nps, iwloc_npd, iwloc_miter, iwloc_maxl, &
             iwloc_kmp, iwloc_nrmax, iwloc_lenwp, iwloc_leniwp, iwloc_lrwp, iwloc_liwp, &
             iwloc_ierr, iwloc_mxnit, iwloc_mxnj, iwloc_mxnh, iwloc_lsoff, &
             iwloc_nrtfn, iwloc_irfnd, iwloc_lid, iwloc_ncphi, iwloc_nonneg, &
             iwloc_icns, rwloc_tstop, rwloc_hmax, rwloc_h, rwloc_tn, rwloc_cj, &
             rwloc_cjold, rwloc_hold, rwloc_s, rwloc_round, rwloc_epli, rwloc_sqrn, &
             rwloc_rsqrn, rwloc_epcon, rwloc_stol, rwloc_epin, rwloc_alpha, rwloc_beta, &
             rwloc_gamma, rwloc_psi, rwloc_sigma, rwloc_t0, rwloc_tlast, rwloc_delta

   ! `iwork` indices
   integer, parameter :: iwloc_ml = 1
      !! lower bandwidth (banded direct method)
   integer, parameter :: iwloc_mu = 2
      !! upper bandwidth (banded direct method)
   integer, parameter :: iwloc_mxord = 3
      !! maximum order of the method
   integer, parameter :: iwloc_mtype = 4
      !! type of the iteration matrix and of the linear solver: `1` dense with `jac`, `2`
      !! dense with difference quotients, `4` banded with `jac`, `5` banded with
      !! difference quotients
   integer, parameter :: iwloc_jcalc = 5
      !! flag that tells whether the Jacobian (or preconditioner) data are current
   integer, parameter :: iwloc_phase = 6
      !! `iphase`: `0` while the order is still being raised at the start of the
      !! integration, `1` afterwards
   integer, parameter :: iwloc_k = 7
      !! order of the method for the next step
   integer, parameter :: iwloc_kold = 8
      !! order used on the last step
   integer, parameter :: iwloc_ns = 9
      !! number of steps taken with constant step size and order
   integer, parameter :: iwloc_nstl = 10
      !! value of `nst` at the start of the current call
   integer, parameter :: iwloc_nst = 11
      !! number of steps taken
   integer, parameter :: iwloc_nre = 12
      !! number of `res` calls
   integer, parameter :: iwloc_nje = 13
      !! number of `jac` calls
   integer, parameter :: iwloc_netf = 14
      !! number of error test failures
   integer, parameter :: iwloc_ncfn = 15
      !! number of nonlinear convergence failures
   integer, parameter :: iwloc_ncfl = 16
      !! number of linear iteration convergence failures
   integer, parameter :: iwloc_leniw = 17
      !! actual `iwork` length used
   integer, parameter :: iwloc_lenrw = 18
      !! actual `rwork` length used
   integer, parameter :: iwloc_nni = 19
      !! number of nonlinear iterations
   integer, parameter :: iwloc_nli = 20
      !! number of linear (Krylov) iterations
   integer, parameter :: iwloc_nps = 21
      !! number of `psol` calls
   integer, parameter :: iwloc_npd = 22
      !! length of the partial derivatives vector (iteration matrix and `wp` workspace) in
      !! `rwork`
   integer, parameter :: iwloc_miter = 23
      !! iteration method: `0` direct, `1` Krylov (`info(12)`)
   integer, parameter :: iwloc_maxl = 24
      !! maximum dimension of the Krylov subspace
   integer, parameter :: iwloc_kmp = 25
      !! number of vectors against which the new Krylov vector is orthogonalized
   integer, parameter :: iwloc_nrmax = 26
      !! maximum number of restarts of the Krylov iteration
   integer, parameter :: iwloc_lenwp = 27
      !! length of the real workspace `wp` of the preconditioner
   integer, parameter :: iwloc_leniwp = 28
      !! length of the integer workspace `iwp` of the preconditioner
   integer, parameter :: iwloc_lrwp = 29
      !! location of the start of `rwp` in `rwork`
   integer, parameter :: iwloc_liwp = 30
      !! location of the start of `iwp` in `iwork`
   integer, parameter :: iwloc_ierr = 31
      !! code of the illegal input, when `ddaskr` returns `idid = -33`, otherwise 0
   integer, parameter :: iwloc_mxnit = 32
      !! maximum number of Newton iterations per Jacobian (or preconditioner) evaluation
      !! in the initial condition calculation
   integer, parameter :: iwloc_mxnj = 33
      !! maximum number of Jacobian (or preconditioner) evaluations in the initial
      !! condition calculation
   integer, parameter :: iwloc_mxnh = 34
      !! maximum number of values of the artificial step size parameter `h` in the initial
      !! condition calculation
   integer, parameter :: iwloc_lsoff = 35
      !! flag to turn off the line search in the initial condition calculation
   integer, parameter :: iwloc_nrtfn = 36
      !! `nrte`: number of `rt` calls
   integer, parameter :: iwloc_irfnd = 37
      !! flag that tells whether a root was found at the last return (root finding)
   integer, parameter :: iwloc_lid = 38
      !! position of the `id` array in `iwork` (kept between calls)
   integer, parameter :: iwloc_ncphi = 39
      !! number of columns of `phi` in `rwork` (kept between calls)
   integer, parameter :: iwloc_nonneg = 40
      !! non-negativity flag (kept between calls)
   integer, parameter :: iwloc_icns = 41
      !! start of the `icnstr` array (constraint types) in `iwork`

   ! `rwork` indices
   integer, parameter :: rwloc_tstop = 1
      !! `tstop`: value of the independent variable that the integration must not pass
   integer, parameter :: rwloc_hmax = 2
      !! `hmax`: maximum absolute step size
   integer, parameter :: rwloc_h = 3
      !! `h`: step size for the next step
   integer, parameter :: rwloc_tn = 4
      !! `tn`: current independent variable value
   integer, parameter :: rwloc_cj = 5
      !! `cj`: scalar used in forming the system Jacobian
   integer, parameter :: rwloc_cjold = 6
      !! `cjold`: value of `cj` when the Jacobian was last formed
   integer, parameter :: rwloc_hold = 7
      !! `hold`: step size used on the last step
   integer, parameter :: rwloc_s = 8
      !! `s`: convergence rate of the Newton iteration
   integer, parameter :: rwloc_round = 9
      !! `uround`: unit roundoff
   integer, parameter :: rwloc_epli = 10
      !! `epli`: convergence test constant of the Krylov iteration
   integer, parameter :: rwloc_sqrn = 11
      !! square root of `neq`
   integer, parameter :: rwloc_rsqrn = 12
      !! reciprocal of the square root of `neq`
   integer, parameter :: rwloc_epcon = 13
      !! convergence test constant of the Newton iteration
   integer, parameter :: rwloc_stol = 14
      !! `stptol`: tolerance for the step in the initial condition calculation
   integer, parameter :: rwloc_epin = 15
      !! `epinit`: Newton convergence test factor in the initial condition calculation
   integer, parameter :: rwloc_alpha = 21
      !! start of `alpha(1:6)`, coefficients of the BDF method
   integer, parameter :: rwloc_beta = 27
      !! start of `beta(1:6)`, coefficients of the BDF method
   integer, parameter :: rwloc_gamma = 33
      !! start of `gamma(1:6)`, coefficients of the BDF method
   integer, parameter :: rwloc_psi = 39
      !! start of `psi(1:6)`, step size history of the BDF method
   integer, parameter :: rwloc_sigma = 45
      !! start of `sigma(1:6)`, coefficients of the BDF method
   integer, parameter :: rwloc_t0 = 51
      !! value of the independent variable at which the root functions were last evaluated
   integer, parameter :: rwloc_tlast = 52
      !! last point that the root finding has reached
   integer, parameter :: rwloc_delta = 61
      !! start of the work arrays `delta`, `savr`, `e`, `wt`, ... in `rwork`
end module daskr_workspace
