module daskr_status_codes
!! Status codes.
!!
!! * The status of the Fortran API, [[daskr_status]], and its codes `DASKR_*`. The codes
!!   have the values of `idid` of DASKR; for illegal input, `DASKR_ILLEGAL_INPUT`, the
!!   component `detail` tells the reason, with the codes `DASKR_ILLEGAL_*`.
!! * The reasons of illegal input. 1 to 31 are the message numbers of the original DASKR
!!   (the numbers 16, 28 and 29 do not exist; 1, 4 and 5 concern only its calling sequence
!!   and do not occur here), 40 and above are those of this library (50 and 51 occur only
!!   in the C API, and are defined in `daskr_capi`; do not use 53, which was 47 in its
!!   version 2).
!! * `DASKR_OUT_OF_MEMORY = -20`, outside the values of `idid` (-15 was an internal error
!!   of DASKR): an allocation failed. The library never stops the program for it.

   implicit none
   private

   ! Reasons of illegal input
   integer, parameter, public :: DASKR_ILLEGAL_NONE = 0
      !! no illegal input
   integer, parameter, public :: DASKR_ILLEGAL_NEQ = 2
      !! `neq <= 0`
   integer, parameter, public :: DASKR_ILLEGAL_MAX_ORDER = 3
      !! `max_order` is not in `1:5`
   integer, parameter, public :: DASKR_ILLEGAL_RTOL = 6
      !! some element of `rtol` is negative, infinite or a NaN
   integer, parameter, public :: DASKR_ILLEGAL_ATOL = 7
      !! some element of `atol` is negative, infinite or a NaN
   integer, parameter, public :: DASKR_ILLEGAL_TOL_ZERO = 8
      !! all elements of `rtol` and `atol` are zero
   integer, parameter, public :: DASKR_ILLEGAL_TSTOP_BEHIND_TOUT = 9
      !! `tstop` is behind `tout`
   integer, parameter, public :: DASKR_ILLEGAL_HMAX = 10
      !! `hmax` is negative or a NaN
   integer, parameter, public :: DASKR_ILLEGAL_TOUT_BEHIND_T = 11
      !! `tout` is behind `t` (in the direction of integration), or `h0` has the wrong
      !! sign
   integer, parameter, public :: DASKR_ILLEGAL_H0 = 12
      !! `h0` is infinite or a NaN (in DASKR: zero; here, `h0 = 0` means automatic)
   integer, parameter, public :: DASKR_ILLEGAL_WEIGHT = 13
      !! some error weight is not positive at the start of the problem
   integer, parameter, public :: DASKR_ILLEGAL_TOUT_TOO_CLOSE = 14
      !! `tout` is too close to `t` to start the integration
   integer, parameter, public :: DASKR_ILLEGAL_TSTOP_BEHIND_T = 15
      !! `tstop` is behind the point that the solver has reached internally (`tn` of the
      !! statistics), which can be after `t`
   integer, parameter, public :: DASKR_ILLEGAL_ML = 17
      !! `ml` is negative or not smaller than `neq` (banded matrix)
   integer, parameter, public :: DASKR_ILLEGAL_MU = 18
      !! `mu` is negative or not smaller than `neq` (banded matrix)
   integer, parameter, public :: DASKR_ILLEGAL_TOUT_EQUAL_T = 19
      !! `tout = t` (allowed only after a root exactly at `tout`)
   integer, parameter, public :: DASKR_ILLEGAL_KRYLOV_MAX_DIMENSION = 20
      !! the maximum dimension of the Krylov subspace is not in `1:neq`
   integer, parameter, public :: DASKR_ILLEGAL_KRYLOV_ORTHOGONALIZATION = 21
      !! the number of vectors of the orthogonalization is not in `1:max_dimension`
   integer, parameter, public :: DASKR_ILLEGAL_KRYLOV_MAX_RESTARTS = 22
      !! the maximum number of restarts of the Krylov method is negative
   integer, parameter, public :: DASKR_ILLEGAL_KRYLOV_TOLERANCE = 23
      !! the tolerance of an iterative linear solver is not in the open interval `(0, 1)`
   integer, parameter, public :: DASKR_ILLEGAL_ALGEBRAIC = 24
      !! `algebraic` is needed (`DASKR_IC_ALGEBRAIC` or `exclude_algebraic`), but not
      !! given
   integer, parameter, public :: DASKR_ILLEGAL_IC_CONTROLS = 25
      !! a control of the initial condition calculation (`initial_*`) is negative
   integer, parameter, public :: DASKR_ILLEGAL_CONSTRAINTS = 26
      !! an element of `constraints` is not in `-2:2`
   integer, parameter, public :: DASKR_ILLEGAL_Y_CONSTRAINTS = 27
      !! the initial `y` violates `constraints`
   integer, parameter, public :: DASKR_ILLEGAL_NROOTS = 30
      !! the number of root functions is negative
   integer, parameter, public :: DASKR_ILLEGAL_ROOTS_TOO_CLOSE = 31
      !! a root function is zero at the start of the integration, and also just after it

   ! Reasons of illegal input that are not in DASKR
   integer, parameter, public :: DASKR_ILLEGAL_NOT_INITIALIZED = 40
      !! the solver was not initialized, or its initialization failed
   integer, parameter, public :: DASKR_ILLEGAL_NOT_STARTED = 41
      !! no integration was started (`start`)
   integer, parameter, public :: DASKR_ILLEGAL_CALLBACK = 42
      !! a required procedure is not given
   integer, parameter, public :: DASKR_ILLEGAL_SIZE = 43
      !! an array argument or component has a wrong size
   integer, parameter, public :: DASKR_ILLEGAL_OPTION = 44
      !! a component of the configuration has an illegal value
   integer, parameter, public :: DASKR_ILLEGAL_IC_AFTER_STEP = 45
      !! the initial conditions can only be corrected before the first step
   integer, parameter, public :: DASKR_ILLEGAL_LINEAR_SOLVER = 46
      !! the linear solver has an illegal option, or does not fit the problem
   integer, parameter, public :: DASKR_ILLEGAL_PRECONDITIONER = 47
      !! the preconditioner has an illegal option, or does not fit the problem
   integer, parameter, public :: DASKR_ILLEGAL_AFTER_FAILURE = 48
      !! the last call failed, and the integration cannot go on: call `start`
   integer, parameter, public :: DASKR_ILLEGAL_NOT_FINITE = 49
      !! `t0`, `y0`, `ydot0`, `tout` or `tstop` is a NaN (or infinite, except `tstop`)
   integer, parameter, public :: DASKR_ILLEGAL_REENTRANT_CALL = 52
      !! a procedure of the user called a method of the solver that is calling it
   integer, parameter, public :: DASKR_ILLEGAL_ORDER_CHANGE = 54
      !! `set_max_order`: the order is below that of the next step, or above the value of
      !! `initialize`
   integer, parameter, public :: DASKR_ILLEGAL_COPY = 55
      !! the solver was assigned (`b = a`), but a solver cannot be copied

   ! Codes of the Fortran API
   integer, parameter, public :: DASKR_SUCCESS = 0
      !! `initialize`, `start`, `set_*`: success
   integer, parameter, public :: DASKR_STEP_TAKEN = 1
      !! `step`: a step was taken, and `tout` was not reached yet
   integer, parameter, public :: DASKR_TSTOP_REACHED = 2
      !! the integration reached `tstop`
   integer, parameter, public :: DASKR_TOUT_REACHED = 3
      !! the integration reached `tout`
   integer, parameter, public :: DASKR_INITIAL_CONDITIONS = 4
      !! `correct_initial`: the initial conditions were computed
   integer, parameter, public :: DASKR_ROOT_FOUND = 5
      !! one or more roots were found
   integer, parameter, public :: DASKR_TOO_MANY_STEPS = -1
      !! `max_steps` steps were taken in this call before `tout` was reached
   integer, parameter, public :: DASKR_TOO_MUCH_ACCURACY = -2
      !! the tolerances are too small for the machine precision; the solver increased
      !! them, and the integration can be continued
   integer, parameter, public :: DASKR_ZERO_WEIGHT = -3
      !! an error weight became zero (a zero `atol` and a zero solution component)
   integer, parameter, public :: DASKR_PRECONDITIONER_FAILED = -5
      !! repeated failures of the preconditioner setup
   integer, parameter, public :: DASKR_ERROR_TEST_FAILED = -6
      !! repeated failures of the error test
   integer, parameter, public :: DASKR_CONVERGENCE_FAILED = -7
      !! repeated failures of the convergence of the Newton iteration
   integer, parameter, public :: DASKR_SINGULAR_MATRIX = -8
      !! the iteration matrix is singular
   integer, parameter, public :: DASKR_CONVERGENCE_AND_ERROR_TEST_FAILED = -9
      !! failures of the convergence of the Newton iteration, after failures of the
      !! error test
   integer, parameter, public :: DASKR_CALLBACK_RECOVERABLE = -10
      !! the Newton iteration failed, because a callback returned `ierr > 0` repeatedly
   integer, parameter, public :: DASKR_CALLBACK_STOP = -11
      !! a callback returned `ierr < 0`
   integer, parameter, public :: DASKR_INITIAL_CONDITIONS_FAILED = -12
      !! the calculation of the initial conditions failed
   integer, parameter, public :: DASKR_PSOLVE_FAILED = -13
      !! the iterative linear solver, or its preconditioner, returned `ierr < 0`
   integer, parameter, public :: DASKR_KRYLOV_FAILED = -14
      !! the Krylov iteration did not converge, or `solve` of a user-written linear solver
      !! returned `ierr > 0` repeatedly
   integer, parameter, public :: DASKR_PRECONDITIONER_SPACE = -16
      !! the ILU preconditioner needs more space: increase `lenpfac` or `lenplufac`
   integer, parameter, public :: DASKR_ROOTS_FAILED = -17
      !! a root function is a NaN, or returned `ierr > 0`
   integer, parameter, public :: DASKR_ILLEGAL_INPUT = -33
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
         !! If `code = DASKR_ILLEGAL_INPUT`: the reason, a code `DASKR_ILLEGAL_*`; else
         !! `0`.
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
      case (DASKR_ILLEGAL_NEQ)
         text = 'neq <= 0'
      case (DASKR_ILLEGAL_MAX_ORDER)
         text = 'the maximum order is not in 1:5'
      case (DASKR_ILLEGAL_RTOL)
         text = 'an element of rtol is negative or not finite'
      case (DASKR_ILLEGAL_ATOL)
         text = 'an element of atol is negative or not finite'
      case (DASKR_ILLEGAL_TOL_ZERO)
         text = 'all elements of rtol and atol are zero'
      case (DASKR_ILLEGAL_TSTOP_BEHIND_TOUT)
         text = 'tstop is behind tout'
      case (DASKR_ILLEGAL_HMAX)
         text = 'hmax is negative or a NaN'
      case (DASKR_ILLEGAL_TOUT_BEHIND_T)
         text = 'tout is behind t, or h0 has the wrong sign'
      case (DASKR_ILLEGAL_H0)
         text = 'h0 is not a finite number'
      case (DASKR_ILLEGAL_WEIGHT)
         text = 'an error weight is not positive at the start'
      case (DASKR_ILLEGAL_TOUT_TOO_CLOSE)
         text = 'tout is too close to t to start the integration'
      case (DASKR_ILLEGAL_TSTOP_BEHIND_T)
         text = 'tstop is behind the point that the solver has reached (tn, which '// &
                'can be after t)'
      case (DASKR_ILLEGAL_ML)
         text = 'ml is not in 0:neq-1'
      case (DASKR_ILLEGAL_MU)
         text = 'mu is not in 0:neq-1'
      case (DASKR_ILLEGAL_TOUT_EQUAL_T)
         text = 'tout = t: there is nothing to integrate'
      case (DASKR_ILLEGAL_KRYLOV_MAX_DIMENSION)
         text = 'the maximum dimension of the Krylov subspace is not in 1:neq'
      case (DASKR_ILLEGAL_KRYLOV_ORTHOGONALIZATION)
         text = 'the number of orthogonalized vectors is not in 1:max_dimension'
      case (DASKR_ILLEGAL_KRYLOV_MAX_RESTARTS)
         text = 'the maximum number of Krylov restarts is negative'
      case (DASKR_ILLEGAL_KRYLOV_TOLERANCE)
         text = 'the tolerance factor of the Krylov iteration is not in (0, 1)'
      case (DASKR_ILLEGAL_ALGEBRAIC)
         text = 'the algebraic components are needed, but not given'
      case (DASKR_ILLEGAL_IC_CONTROLS)
         text = 'a control of the initial condition calculation is illegal'
      case (DASKR_ILLEGAL_CONSTRAINTS)
         text = 'a constraint type is not in -2:2'
      case (DASKR_ILLEGAL_Y_CONSTRAINTS)
         text = 'y violates its constraints'
      case (DASKR_ILLEGAL_NROOTS)
         text = 'the number of root functions is negative'
      case (DASKR_ILLEGAL_ROOTS_TOO_CLOSE)
         text = 'a root function is zero at the start and just after it'
      case (DASKR_ILLEGAL_NOT_INITIALIZED)
         text = 'the solver is not initialized'
      case (DASKR_ILLEGAL_NOT_STARTED)
         text = 'no integration was started'
      case (DASKR_ILLEGAL_CALLBACK)
         text = 'a required callback is missing'
      case (DASKR_ILLEGAL_SIZE)
         text = 'an array has a wrong size'
      case (DASKR_ILLEGAL_OPTION)
         text = 'an option of the configuration is illegal'
      case (DASKR_ILLEGAL_IC_AFTER_STEP)
         text = 'the initial conditions can only be corrected before the first step'
      case (DASKR_ILLEGAL_LINEAR_SOLVER)
         text = 'the linear solver has an illegal option, or does not fit the problem'
      case (DASKR_ILLEGAL_AFTER_FAILURE)
         text = 'the last call failed, and the integration cannot go on: call start'
      case (DASKR_ILLEGAL_NOT_FINITE)
         text = 'an initial value, tout or tstop is not a finite number'
      case (DASKR_ILLEGAL_ORDER_CHANGE)
         text = 'the maximum order is below the order in use, or above that of initialize'
      case (DASKR_ILLEGAL_COPY)
         text = 'a solver cannot be copied (b = a): call initialize'
      case (DASKR_ILLEGAL_REENTRANT_CALL)
         text = 'a callback called a method of the solver that is calling it'
      case (DASKR_ILLEGAL_PRECONDITIONER)
         text = 'the preconditioner has an illegal option, or does not fit the problem'
      case default
         text = 'unknown reason'
      end select
   end function illegal_text

end module daskr_status_codes
