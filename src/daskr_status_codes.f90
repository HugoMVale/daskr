module daskr_status_codes
!! Status codes.
!!
!! * The status of the Fortran API, [[daskr_status]], and its codes `DASKR_*`. The codes
!!   have the values of `idid` of DASKR; for illegal input, `DASKR_ILLEGAL_INPUT`, the
!!   component `detail` tells the reason, with the codes `illegal_*`.
!! * Named constants for the values of `idid` of DASKR, and for the reasons of illegal
!!   input: 1 to 31 are the message numbers of the original DASKR (the numbers 16, 28 and
!!   29 do not exist; 1, 4, 5 and 12 concern only its calling sequence and do not occur
!!   here), 40 and above are those of the Fortran API, 50 and above those of the C
!!   API.
!! * `DASKR_OUT_OF_MEMORY = -20`, outside the values of `idid` (-15 was an internal error
!!   of DASKR): an allocation failed. The library never stops the program for it.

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
   integer, parameter, public :: idid_preconditioner_space = -16
      !! the arrays of a preconditioner of the library are too small (not in DASKR)
   integer, parameter, public :: idid_roots_failed = -17
      !! a root function is a NaN, or returned `ierr > 0` (not in DASKR)
   integer, parameter, public :: idid_illegal_input = -33
      !! illegal input; the reason is one of the codes `illegal_*`

   ! Codes of illegal input
   integer, parameter, public :: illegal_info = 1
      !! not used: an element of `info` of DASKR is out of range
   integer, parameter, public :: illegal_neq = 2
      !! `neq <= 0`
   integer, parameter, public :: illegal_maxord = 3
      !! `max_order` is not in `1:5`
   integer, parameter, public :: illegal_lrw = 4
      !! not used: the real work array of DASKR is too short
   integer, parameter, public :: illegal_liw = 5
      !! not used: the integer work array of DASKR is too short
   integer, parameter, public :: illegal_rtol = 6
      !! some element of `rtol` is negative, infinite or a NaN
   integer, parameter, public :: illegal_atol = 7
      !! some element of `atol` is negative, infinite or a NaN
   integer, parameter, public :: illegal_tol_zero = 8
      !! all elements of `rtol` and `atol` are zero
   integer, parameter, public :: illegal_tstop_behind_tout = 9
      !! `tstop` is behind `tout`
   integer, parameter, public :: illegal_hmax = 10
      !! `hmax` is negative or a NaN
   integer, parameter, public :: illegal_tout_behind_t = 11
      !! `tout` is behind `t` (in the direction of integration), or `h0` has the wrong
      !! sign
   integer, parameter, public :: illegal_h0 = 12
      !! `h0` is infinite or a NaN (in DASKR: zero; here, `h0 = 0` means automatic)
   integer, parameter, public :: illegal_weight = 13
      !! some error weight is not positive at the start of the problem
   integer, parameter, public :: illegal_tout_too_close = 14
      !! `tout` is too close to `t` to start the integration
   integer, parameter, public :: illegal_tstop_behind_t = 15
      !! `tstop` is behind the point that the solver has reached internally (`tn` of the
      !! statistics), which can be after `t`
   integer, parameter, public :: illegal_ml = 17
      !! `ml` is negative or not smaller than `neq` (banded matrix)
   integer, parameter, public :: illegal_mu = 18
      !! `mu` is negative or not smaller than `neq` (banded matrix)
   integer, parameter, public :: illegal_tout_equal_t = 19
      !! `tout = t` (allowed only after a root exactly at `tout`)
   integer, parameter, public :: illegal_maxl = 20
      !! the maximum dimension of the Krylov subspace is not in `1:neq`
   integer, parameter, public :: illegal_kmp = 21
      !! the number of vectors of the orthogonalization is not in `1:max_dimension`
   integer, parameter, public :: illegal_nrmax = 22
      !! the maximum number of restarts of the Krylov method is negative
   integer, parameter, public :: illegal_epli = 23
      !! the tolerance of an iterative linear solver is not in the open interval `(0, 1)`
   integer, parameter, public :: illegal_id = 24
      !! `algebraic` is needed (`DASKR_IC_ALGEBRAIC` or `exclude_algebraic`), but not
      !! given
   integer, parameter, public :: illegal_ic_controls = 25
      !! a control of the initial condition calculation (`initial_*`) is negative
   integer, parameter, public :: illegal_icnstr = 26
      !! an element of `constraints` is not in `-2:2`
   integer, parameter, public :: illegal_y_constraints = 27
      !! the initial `y` violates `constraints`
   integer, parameter, public :: illegal_nrt = 30
      !! the number of root functions is negative
   integer, parameter, public :: illegal_roots_too_close = 31
      !! a root function is zero at the start of the integration, and also just after it

   ! Reasons of illegal input that only the Fortran API has
   integer, parameter, public :: illegal_not_initialized = 40
      !! the solver was not initialized, or its initialization failed
   integer, parameter, public :: illegal_not_started = 41
      !! no integration was started (`start`)
   integer, parameter, public :: illegal_callback = 42
      !! a required procedure is not given
   integer, parameter, public :: illegal_size = 43
      !! an array argument or component has a wrong size
   integer, parameter, public :: illegal_option = 44
      !! a component of the configuration has an illegal value
   integer, parameter, public :: illegal_ic_after_step = 45
      !! the initial conditions can only be corrected before the first step
   integer, parameter, public :: illegal_linear_solver = 46
      !! the linear solver has an illegal option, or does not fit the problem
   integer, parameter, public :: illegal_preconditioner = 47
      !! the preconditioner has an illegal option, or does not fit the problem
   integer, parameter, public :: illegal_after_failure = 48
      !! the last call failed, and the integration cannot go on: call `start`
   integer, parameter, public :: illegal_not_finite = 49
      !! `t0`, `y0`, `ydot0`, `tout` or `tstop` is a NaN (or infinite, except `tstop`)
   integer, parameter, public :: illegal_reentrant_call = 52
      !! a procedure of the user called a method of the solver that is calling it
      !! (the value is that of the C API)

   integer, parameter, public :: illegal_order_change = 54
      !! `set_max_order`: the order is below that of the next step, or above the value of
      !! `initialize`

   ! Codes of the Fortran API
   integer, parameter, public :: DASKR_SUCCESS = 0
      !! `initialize`, `start`, `set_*`: success
   integer, parameter, public :: DASKR_STEP_TAKEN = idid_step_taken
      !! `step`: a step was taken, and `tout` was not reached yet
   integer, parameter, public :: DASKR_TSTOP_REACHED = idid_tstop_reached
      !! the integration reached `tstop`
   integer, parameter, public :: DASKR_TOUT_REACHED = idid_tout_reached
      !! the integration reached `tout`
   integer, parameter, public :: DASKR_INITIAL_CONDITIONS = idid_initial_conditions
      !! `correct_initial`: the initial conditions were computed
   integer, parameter, public :: DASKR_ROOT_FOUND = idid_root_found
      !! one or more roots were found
   integer, parameter, public :: DASKR_TOO_MANY_STEPS = idid_too_many_steps
      !! `max_steps` steps were taken in this call before `tout` was reached
   integer, parameter, public :: DASKR_TOO_MUCH_ACCURACY = idid_too_much_accuracy
      !! the tolerances are too small for the machine precision; the solver increased
      !! them, and the integration can be continued
   integer, parameter, public :: DASKR_ZERO_WEIGHT = idid_zero_weight
      !! an error weight became zero (a zero `atol` and a zero solution component)
   integer, parameter, public :: DASKR_PRECONDITIONER_FAILED = idid_preconditioner_failed
      !! repeated failures of the preconditioner setup
   integer, parameter, public :: DASKR_ERROR_TEST_FAILED = idid_error_test_failed
      !! repeated failures of the error test
   integer, parameter, public :: DASKR_CONVERGENCE_FAILED = idid_convergence_failed
      !! repeated failures of the convergence of the Newton iteration
   integer, parameter, public :: DASKR_SINGULAR_MATRIX = idid_singular_matrix
      !! the iteration matrix is singular
   integer, parameter, public :: DASKR_CONVERGENCE_AND_ERROR_TEST_FAILED = &
      idid_convergence_and_error_test_failed
      !! failures of the convergence of the Newton iteration, after failures of the
      !! error test
   integer, parameter, public :: DASKR_CALLBACK_RECOVERABLE = idid_res_ierr_recoverable
      !! the Newton iteration failed, because a callback returned `ierr > 0` repeatedly
   integer, parameter, public :: DASKR_CALLBACK_STOP = idid_res_ierr_fatal
      !! a callback returned `ierr < 0`
   integer, parameter, public :: DASKR_INITIAL_CONDITIONS_FAILED = &
      idid_initial_conditions_failed
      !! the calculation of the initial conditions failed
   integer, parameter, public :: DASKR_PSOLVE_FAILED = idid_psol_failed
      !! the iterative linear solver, or its preconditioner, returned `ierr < 0`
   integer, parameter, public :: DASKR_KRYLOV_FAILED = idid_krylov_failed
      !! the Krylov iteration did not converge, or `solve` of a user-written linear solver
      !! returned `ierr > 0` repeatedly
   integer, parameter, public :: DASKR_PRECONDITIONER_SPACE = idid_preconditioner_space
      !! the ILU preconditioner needs more space: increase `lenpfac` or `lenplufac`
   integer, parameter, public :: DASKR_ROOTS_FAILED = idid_roots_failed
      !! a root function is a NaN, or returned `ierr > 0`
   integer, parameter, public :: DASKR_ILLEGAL_INPUT = idid_illegal_input
      !! illegal input; the reason is in `detail`
   integer, parameter, public :: DASKR_OUT_OF_MEMORY = -20
      !! the memory for the arrays of the solver could not be allocated (or their size is
      !! larger than the largest default integer): after `initialize` the solver is not
      !! initialized, after `start` it is not started. Not a value of `idid` of DASKR.

   integer, parameter, public :: DASKR_MESSAGE_LEN = 160
      !! Length of the result of `message`.

   type, public :: daskr_status
   !! Result of a procedure of [[daskr_solver]].
      integer :: code = DASKR_SUCCESS
         !! A code `DASKR_*`. Success if it is not negative.
      integer :: detail = 0
         !! If `code = DASKR_ILLEGAL_INPUT`: the reason, a code `illegal_*`; else `0`.
   contains
      procedure :: ok => daskr_status_ok
      procedure :: message => daskr_status_message
   end type daskr_status

contains

   pure elemental logical function daskr_status_ok(self) result(ok)
   !! `.true.` if the status is a success (`code >= 0`).
      class(daskr_status), intent(in) :: self
      ok = self%code >= 0
   end function daskr_status_ok

   pure function daskr_status_message(self) result(text)
   !! Description of the status.
      class(daskr_status), intent(in) :: self
      character(len=DASKR_MESSAGE_LEN) :: text

      select case (self%code)
      case (DASKR_SUCCESS)
         text = 'success'
      case (DASKR_STEP_TAKEN)
         text = 'a step was taken'
      case (DASKR_TSTOP_REACHED)
         text = 'tstop was reached'
      case (DASKR_TOUT_REACHED)
         text = 'tout was reached'
      case (DASKR_INITIAL_CONDITIONS)
         text = 'the initial conditions were computed'
      case (DASKR_ROOT_FOUND)
         text = 'a root was found'
      case (DASKR_TOO_MANY_STEPS)
         text = 'too many steps before tout'
      case (DASKR_TOO_MUCH_ACCURACY)
         text = 'the tolerances were too small for the machine precision, and were '// &
                'increased'
      case (DASKR_ZERO_WEIGHT)
         text = 'an error weight became zero'
      case (DASKR_PRECONDITIONER_FAILED)
         text = 'repeated failures of the preconditioner setup'
      case (DASKR_ERROR_TEST_FAILED)
         text = 'repeated failures of the error test'
      case (DASKR_CONVERGENCE_FAILED)
         text = 'repeated failures of the convergence of the Newton iteration'
      case (DASKR_SINGULAR_MATRIX)
         text = 'the iteration matrix is singular'
      case (DASKR_CONVERGENCE_AND_ERROR_TEST_FAILED)
         text = 'convergence failures of the Newton iteration after error test failures'
      case (DASKR_CALLBACK_RECOVERABLE)
         text = 'the Newton iteration failed because a callback returned ierr > 0'
      case (DASKR_CALLBACK_STOP)
         text = 'a callback returned ierr < 0'
      case (DASKR_INITIAL_CONDITIONS_FAILED)
         text = 'the calculation of the initial conditions failed'
      case (DASKR_PSOLVE_FAILED)
         text = 'the linear solver or the preconditioner returned ierr < 0'
      case (DASKR_KRYLOV_FAILED)
         text = 'the linear solver did not converge, or returned ierr > 0'
      case (DASKR_PRECONDITIONER_SPACE)
         text = 'the ILU preconditioner needs more space: increase lenpfac or lenplufac'
      case (DASKR_ROOTS_FAILED)
         text = 'a root function is not a number (NaN), or returned ierr > 0'
      case (DASKR_ILLEGAL_INPUT)
         text = 'illegal input: '//trim(illegal_text(self%detail))
      case (DASKR_OUT_OF_MEMORY)
         text = 'out of memory: an array of the solver could not be allocated'
      case default
         text = 'unknown status code'
      end select
   end function daskr_status_message

   pure function illegal_text(detail) result(text)
   !! Description of a reason of illegal input.
      integer, intent(in) :: detail
      character(len=DASKR_MESSAGE_LEN) :: text

      select case (detail)
      case (illegal_info)
         text = 'an option is out of range'
      case (illegal_neq)
         text = 'neq <= 0'
      case (illegal_maxord)
         text = 'the maximum order is not in 1:5'
      case (illegal_lrw, illegal_liw)
         text = 'a work array is too short'
      case (illegal_rtol)
         text = 'an element of rtol is negative or not finite'
      case (illegal_atol)
         text = 'an element of atol is negative or not finite'
      case (illegal_tol_zero)
         text = 'all elements of rtol and atol are zero'
      case (illegal_tstop_behind_tout)
         text = 'tstop is behind tout'
      case (illegal_hmax)
         text = 'hmax is negative or a NaN'
      case (illegal_tout_behind_t)
         text = 'tout is behind t, or h0 has the wrong sign'
      case (illegal_h0)
         text = 'h0 is not a finite number'
      case (illegal_weight)
         text = 'an error weight is not positive at the start'
      case (illegal_tout_too_close)
         text = 'tout is too close to t to start the integration'
      case (illegal_tstop_behind_t)
         text = 'tstop is behind the point that the solver has reached (tn, which '// &
                'can be after t)'
      case (illegal_ml)
         text = 'ml is not in 0:neq-1'
      case (illegal_mu)
         text = 'mu is not in 0:neq-1'
      case (illegal_tout_equal_t)
         text = 'tout = t: there is nothing to integrate'
      case (illegal_maxl)
         text = 'the maximum dimension of the Krylov subspace is not in 1:neq'
      case (illegal_kmp)
         text = 'the number of orthogonalized vectors is not in 1:max_dimension'
      case (illegal_nrmax)
         text = 'the maximum number of Krylov restarts is negative'
      case (illegal_epli)
         text = 'the tolerance factor of the Krylov iteration is not in (0, 1)'
      case (illegal_id)
         text = 'the algebraic components are needed, but not given'
      case (illegal_ic_controls)
         text = 'a control of the initial condition calculation is illegal'
      case (illegal_icnstr)
         text = 'a constraint type is not in -2:2'
      case (illegal_y_constraints)
         text = 'y violates its constraints'
      case (illegal_nrt)
         text = 'the number of root functions is negative'
      case (illegal_roots_too_close)
         text = 'a root function is zero at the start and just after it'
      case (illegal_not_initialized)
         text = 'the solver is not initialized'
      case (illegal_not_started)
         text = 'no integration was started'
      case (illegal_callback)
         text = 'a required callback is missing'
      case (illegal_size)
         text = 'an array has a wrong size'
      case (illegal_option)
         text = 'an option of the configuration is illegal'
      case (illegal_ic_after_step)
         text = 'the initial conditions can only be corrected before the first step'
      case (illegal_linear_solver)
         text = 'the linear solver has an illegal option, or does not fit the problem'
      case (illegal_after_failure)
         text = 'the last call failed, and the integration cannot go on: call start'
      case (illegal_not_finite)
         text = 'an initial value, tout or tstop is not a finite number'
      case (illegal_order_change)
         text = 'the maximum order is below the order in use, or above that of initialize'
      case (illegal_reentrant_call)
         text = 'a callback called a method of the solver that is calling it'
      case (illegal_preconditioner)
         text = 'the preconditioner has an illegal option, or does not fit the problem'
      case default
         text = 'unknown reason'
      end select
   end function illegal_text

end module daskr_status_codes
