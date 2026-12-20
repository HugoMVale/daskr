!-----------------------------------------------------------------------------------------
! Adapted from original Fortran code in `original/solver/ddaskr.f`
!-----------------------------------------------------------------------------------------

module daskr_status_codes
!! Named constants for the values of `idid` that [[ddaskr]] returns, and for the codes of
!! illegal input, which are the message numbers of the original DASKR (the numbers 16, 28
!! and 29 do not exist). After a return with `idid = idid_illegal_input`, the code is in
!! `iwork(31)`.

   implicit none
   private

   ! Values of `idid`
   integer, parameter, public :: idid_step_taken = 1
      !! a step was taken in the intermediate-output mode, and `tout` was not reached yet
   integer, parameter, public :: idid_tstop_reached = 2
      !! the integration reached `tstop` by stepping exactly to it
   integer, parameter, public :: idid_tout_reached = 3
      !! the integration reached `tout` by stepping past it and interpolating
   integer, parameter, public :: idid_initial_conditions = 4
      !! the initial condition calculation was successful and `info(14) = 1`
   integer, parameter, public :: idid_root_found = 5
      !! one or more roots were found
   integer, parameter, public :: idid_too_many_steps = -1
      !! about 500 steps were taken on this call
   integer, parameter, public :: idid_too_much_accuracy = -2
      !! the error tolerances are too stringent for the precision of the machine
   integer, parameter, public :: idid_zero_weight = -3
      !! some error weight is zero (a zero `atol` and a zero solution component)
   integer, parameter, public :: idid_preconditioner_failed = -5
      !! repeated failures of the preconditioner evaluation (`jac`)
   integer, parameter, public :: idid_error_test_failed = -6
      !! repeated failures of the error test
   integer, parameter, public :: idid_convergence_failed = -7
      !! the nonlinear solver could not converge
   integer, parameter, public :: idid_singular_matrix = -8
      !! the iteration matrix is singular
   integer, parameter, public :: idid_convergence_and_error_test_failed = -9
      !! the nonlinear solver could not converge, after repeated error test failures
   integer, parameter, public :: idid_res_ierr_recoverable = -10
      !! the nonlinear solver could not converge because `res` returned `ires = -1`
   integer, parameter, public :: idid_res_ierr_fatal = -11
      !! `res` returned `ires = -2`
   integer, parameter, public :: idid_initial_conditions_failed = -12
      !! the initial condition calculation failed
   integer, parameter, public :: idid_psol_failed = -13
      !! `psol` returned a negative error flag
   integer, parameter, public :: idid_krylov_failed = -14
      !! the Krylov solver could not converge
   integer, parameter, public :: idid_illegal_input = -33
      !! illegal input, or other unrecoverable trouble; the code is in `iwork(31)`

   ! Codes of illegal input
   integer, parameter, public :: illegal_info = 1
      !! an element of `info` is out of range, or `info(1)` is not 0, 1 or -1
   integer, parameter, public :: illegal_neq = 2
      !! `neq <= 0`
   integer, parameter, public :: illegal_maxord = 3
      !! `iwork(3)` (maximum order) is not in `1:5`
   integer, parameter, public :: illegal_lrw = 4
      !! `lrw` is smaller than the length of `rwork` that is needed
   integer, parameter, public :: illegal_liw = 5
      !! `liw` is smaller than the length of `iwork` that is needed
   integer, parameter, public :: illegal_rtol = 6
      !! some element of `rtol` is negative
   integer, parameter, public :: illegal_atol = 7
      !! some element of `atol` is negative
   integer, parameter, public :: illegal_tol_zero = 8
      !! all elements of `rtol` and `atol` are zero
   integer, parameter, public :: illegal_tstop_behind_tout = 9
      !! `info(4) = 1` and `tstop` is behind `tout`
   integer, parameter, public :: illegal_hmax = 10
      !! `info(7) = 1` and `rwork(2) <= 0`
   integer, parameter, public :: illegal_tout_behind_t = 11
      !! `tout` is behind `t` (in the direction of integration), or `h0` has the wrong
      !! sign
   integer, parameter, public :: illegal_h0 = 12
      !! `info(8) = 1` and `rwork(3) = 0`
   integer, parameter, public :: illegal_weight = 13
      !! some error weight is not positive at the start of the problem
   integer, parameter, public :: illegal_tout_too_close = 14
      !! `tout` is too close to `t` to start the integration
   integer, parameter, public :: illegal_tstop_behind_t = 15
      !! `info(4) = 1` and `tstop` is behind `t`
   integer, parameter, public :: illegal_ml = 17
      !! lower half-bandwidth `iwork(1)` is negative or not smaller than `neq`
   integer, parameter, public :: illegal_mu = 18
      !! upper half-bandwidth `iwork(2)` is negative or not smaller than `neq`
   integer, parameter, public :: illegal_tout_equal_t = 19
      !! `tout = t`
   integer, parameter, public :: illegal_maxl = 20
      !! `iwork(24)` (`maxl`) is not in `1:neq`
   integer, parameter, public :: illegal_kmp = 21
      !! `iwork(25)` (`kmp`) is not in `1:maxl`
   integer, parameter, public :: illegal_nrmax = 22
      !! `iwork(26)` (`nrmax`) is negative
   integer, parameter, public :: illegal_epli = 23
      !! `rwork(10)` (`epli`) is not in the open interval `(0, 1)`
   integer, parameter, public :: illegal_id = 24
      !! an element of the `id` array is neither +1 nor -1
   integer, parameter, public :: illegal_ic_controls = 25
      !! an input for `info(17) = 1` is illegal (`iwork(32:35)`, `rwork(14:15)`)
   integer, parameter, public :: illegal_icnstr = 26
      !! an element of the constraint array `iwork(41:)` is not in `-2:2`
   integer, parameter, public :: illegal_y_constraints = 27
      !! the initial `y` violates the constraints of `iwork(41:)`
   integer, parameter, public :: illegal_nrt = 30
      !! `nrt < 0`
   integer, parameter, public :: illegal_roots_too_close = 31
      !! the root functions have zeros at two very close values of `t`

end module daskr_status_codes
