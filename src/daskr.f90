module daskr
!! Public interface of the library: the only module that programs need to use.
!!
!! All reals are `real(real64)`, with `real64` from `iso_fortran_env` (double precision);
!! programs define their own kind parameter. `DASKR_VERSION` is the version of the library, a
!! character constant. The module offers:
!!
!! * the solver [[daskr_solver]], configured with [[daskr_config]], to integrate systems
!!   of differential-algebraic equations \(G(t, y, \dot{y}) = 0\) with variable-order
!!   BDF methods, a choice of linear solvers, and root finding; its counters are in
!!   [[daskr_statistics]], and its results in the status [[daskr_status]], with the codes
!!   `DASKR_*`;
!! * the interfaces of the procedures of the user: [[res_t]], [[roots_t]] and [[jac_t]];
!! * the linear solvers, as objects: dense ([[dense_solver]]), banded ([[banded_solver]])
!!   and Krylov ([[krylov_solver]]), and the types to write others: [[base_linear_solver]],
!!   with the [[newton_system]] to be solved, and [[sparse_solver]];
!! * the preconditioners of the Krylov method, as objects: banded
!!   ([[banded_preconditioner]]), incomplete LU ([[ilu_preconditioner]] with its options
!!   [[ilu_options]]), and reaction-based, without and with block-grouping
!!   ([[rbd_preconditioner]], [[rbg_preconditioner]], with the interface [[rblock_t]] of
!!   the reaction routine), and [[base_preconditioner]] to write others.

   use daskr_kinds, only: DASKR_VERSION
   use daskr_problem, only: res_t, jac_t, roots_t
   use daskr_status_codes, only: daskr_status, DASKR_MESSAGE_LEN, DASKR_SUCCESS, &
      DASKR_STEP_TAKEN, &
      DASKR_TSTOP_REACHED, DASKR_TOUT_REACHED, DASKR_INITIAL_CONDITIONS, &
      DASKR_ROOT_FOUND, DASKR_TOO_MANY_STEPS, DASKR_TOO_MUCH_ACCURACY, &
      DASKR_ZERO_WEIGHT, DASKR_PRECONDITIONER_FAILED, DASKR_ERROR_TEST_FAILED, &
      DASKR_CONVERGENCE_FAILED, DASKR_SINGULAR_MATRIX, &
      DASKR_CONVERGENCE_AND_ERROR_TEST_FAILED, DASKR_CALLBACK_RECOVERABLE, &
      DASKR_CALLBACK_STOP, DASKR_INITIAL_CONDITIONS_FAILED, DASKR_PSOLVE_FAILED, &
      DASKR_KRYLOV_FAILED, DASKR_PRECONDITIONER_SPACE, DASKR_ROOTS_FAILED, &
      DASKR_ILLEGAL_INPUT, DASKR_OUT_OF_MEMORY
   use daskr_status_codes, only: &
      DASKR_ILLEGAL_NONE, DASKR_ILLEGAL_NEQ, DASKR_ILLEGAL_MAX_ORDER, &
      DASKR_ILLEGAL_RTOL, DASKR_ILLEGAL_ATOL, DASKR_ILLEGAL_TOL_ZERO, &
      DASKR_ILLEGAL_TSTOP_BEHIND_TOUT, DASKR_ILLEGAL_HMAX, DASKR_ILLEGAL_TOUT_BEHIND_T, &
      DASKR_ILLEGAL_H0, DASKR_ILLEGAL_WEIGHT, DASKR_ILLEGAL_TOUT_TOO_CLOSE, &
      DASKR_ILLEGAL_TSTOP_BEHIND_T, DASKR_ILLEGAL_ML, DASKR_ILLEGAL_MU, &
      DASKR_ILLEGAL_TOUT_EQUAL_T, DASKR_ILLEGAL_KRYLOV_MAX_DIMENSION, &
      DASKR_ILLEGAL_KRYLOV_ORTHOGONALIZATION, DASKR_ILLEGAL_KRYLOV_MAX_RESTARTS, &
      DASKR_ILLEGAL_KRYLOV_TOLERANCE, DASKR_ILLEGAL_ALGEBRAIC, &
      DASKR_ILLEGAL_IC_CONTROLS, DASKR_ILLEGAL_CONSTRAINTS, &
      DASKR_ILLEGAL_Y_CONSTRAINTS, DASKR_ILLEGAL_NROOTS, DASKR_ILLEGAL_ROOTS_TOO_CLOSE, &
      DASKR_ILLEGAL_NOT_INITIALIZED, DASKR_ILLEGAL_NOT_STARTED, DASKR_ILLEGAL_CALLBACK, &
      DASKR_ILLEGAL_SIZE, DASKR_ILLEGAL_OPTION, DASKR_ILLEGAL_IC_AFTER_STEP, &
      DASKR_ILLEGAL_LINEAR_SOLVER, DASKR_ILLEGAL_PRECONDITIONER, &
      DASKR_ILLEGAL_AFTER_FAILURE, DASKR_ILLEGAL_NOT_FINITE, &
      DASKR_ILLEGAL_REENTRANT_CALL, DASKR_ILLEGAL_ORDER_CHANGE, DASKR_ILLEGAL_COPY
   use daskr_api, only: daskr_solver, daskr_config, daskr_statistics, &
      DASKR_IC_NONE, DASKR_IC_ALGEBRAIC, DASKR_IC_Y
   use daskr_solver_types, only: banded_solver, base_linear_solver, base_preconditioner, &
      dense_solver, newton_system, sparse_jac_t, sparse_solver, SOLVER_RECOVERABLE, &
      SOLVER_STOP, SOLVER_SUCCESS
   use daskr_krylov, only: krylov_solver
   use daskr_banpre, only: banded_preconditioner
   use daskr_ilupre, only: ilu_options, ilu_preconditioner, ILU_METHOD_ILUT, &
      ILU_METHOD_ILUTP
   use daskr_rbdpre, only: rblock_t, rbd_preconditioner
   use daskr_rbgpre, only: rbg_preconditioner
   implicit none
   private

   public :: DASKR_VERSION
   public :: daskr_solver, daskr_config, daskr_statistics
   public :: DASKR_IC_NONE, DASKR_IC_ALGEBRAIC, DASKR_IC_Y
   public :: base_linear_solver, newton_system, dense_solver, banded_solver, &
      sparse_solver, sparse_jac_t, krylov_solver, base_preconditioner
   public :: SOLVER_SUCCESS, SOLVER_RECOVERABLE, SOLVER_STOP
   public :: res_t, jac_t, roots_t
   public :: daskr_status, DASKR_MESSAGE_LEN, DASKR_SUCCESS, DASKR_STEP_TAKEN, &
      DASKR_TSTOP_REACHED, &
      DASKR_TOUT_REACHED, DASKR_INITIAL_CONDITIONS, DASKR_ROOT_FOUND, &
      DASKR_TOO_MANY_STEPS, DASKR_TOO_MUCH_ACCURACY, DASKR_ZERO_WEIGHT, &
      DASKR_PRECONDITIONER_FAILED, DASKR_ERROR_TEST_FAILED, DASKR_CONVERGENCE_FAILED, &
      DASKR_SINGULAR_MATRIX, DASKR_CONVERGENCE_AND_ERROR_TEST_FAILED, &
      DASKR_CALLBACK_RECOVERABLE, DASKR_CALLBACK_STOP, DASKR_INITIAL_CONDITIONS_FAILED, &
      DASKR_PSOLVE_FAILED, DASKR_KRYLOV_FAILED, DASKR_PRECONDITIONER_SPACE, &
      DASKR_ROOTS_FAILED, &
      DASKR_ILLEGAL_INPUT, DASKR_OUT_OF_MEMORY
   public :: &
      DASKR_ILLEGAL_NONE, DASKR_ILLEGAL_NEQ, DASKR_ILLEGAL_MAX_ORDER, &
      DASKR_ILLEGAL_RTOL, DASKR_ILLEGAL_ATOL, DASKR_ILLEGAL_TOL_ZERO, &
      DASKR_ILLEGAL_TSTOP_BEHIND_TOUT, DASKR_ILLEGAL_HMAX, DASKR_ILLEGAL_TOUT_BEHIND_T, &
      DASKR_ILLEGAL_H0, DASKR_ILLEGAL_WEIGHT, DASKR_ILLEGAL_TOUT_TOO_CLOSE, &
      DASKR_ILLEGAL_TSTOP_BEHIND_T, DASKR_ILLEGAL_ML, DASKR_ILLEGAL_MU, &
      DASKR_ILLEGAL_TOUT_EQUAL_T, DASKR_ILLEGAL_KRYLOV_MAX_DIMENSION, &
      DASKR_ILLEGAL_KRYLOV_ORTHOGONALIZATION, DASKR_ILLEGAL_KRYLOV_MAX_RESTARTS, &
      DASKR_ILLEGAL_KRYLOV_TOLERANCE, DASKR_ILLEGAL_ALGEBRAIC, &
      DASKR_ILLEGAL_IC_CONTROLS, DASKR_ILLEGAL_CONSTRAINTS, &
      DASKR_ILLEGAL_Y_CONSTRAINTS, DASKR_ILLEGAL_NROOTS, DASKR_ILLEGAL_ROOTS_TOO_CLOSE, &
      DASKR_ILLEGAL_NOT_INITIALIZED, DASKR_ILLEGAL_NOT_STARTED, DASKR_ILLEGAL_CALLBACK, &
      DASKR_ILLEGAL_SIZE, DASKR_ILLEGAL_OPTION, DASKR_ILLEGAL_IC_AFTER_STEP, &
      DASKR_ILLEGAL_LINEAR_SOLVER, DASKR_ILLEGAL_PRECONDITIONER, &
      DASKR_ILLEGAL_AFTER_FAILURE, DASKR_ILLEGAL_NOT_FINITE, &
      DASKR_ILLEGAL_REENTRANT_CALL, DASKR_ILLEGAL_ORDER_CHANGE, DASKR_ILLEGAL_COPY
   public :: banded_preconditioner, ilu_options, ilu_preconditioner, rblock_t, &
      rbd_preconditioner, rbg_preconditioner, ILU_METHOD_ILUT, ILU_METHOD_ILUTP

end module daskr
