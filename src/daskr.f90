module daskr
!! Public interface of the library: the only module that programs need to use.
!!
!! All reals are `real(real64)`, with `real64` from `iso_fortran_env` (double precision);
!! programs define their own kind parameter. It offers:
!!
!! * the solver [[daskr_solver]], configured with [[daskr_config]], to integrate systems
!!   of differential-algebraic equations \(G(t, y, \dot{y}) = 0\) with variable-order
!!   BDF methods, direct (dense or banded) or Krylov linear solvers, and root finding;
!!   its counters are in [[daskr_statistics]];
!! * the callbacks [[res_t]], [[jac_t]], [[psetup_t]], [[psolve_t]], [[roots_t]] and
!!   their container [[daskr_callbacks]], and the status [[daskr_status]] with its codes
!!   `DASKR_*`;
!! * the preconditioners for Krylov methods, as types that own their data: banded
!!   ([[banded_preconditioner]]), incomplete LU ([[ilu_preconditioner]] with its options
!!   [[ilu_options]]), and reaction-based, without and with block-grouping
!!   ([[rbd_preconditioner]], [[rbg_preconditioner]], with the interface [[rblock_t]] of
!!   the reaction routine).

   use daskr_problem, only: res_t, jac_t, psetup_t, psolve_t, roots_t, daskr_callbacks
   use daskr_status_codes, only: daskr_status, DASKR_MESSAGE_LEN, DASKR_SUCCESS, &
      DASKR_STEP_TAKEN, &
      DASKR_TSTOP_REACHED, DASKR_TOUT_REACHED, DASKR_INITIAL_CONDITIONS, &
      DASKR_ROOT_FOUND, DASKR_TOO_MANY_STEPS, DASKR_TOO_MUCH_ACCURACY, &
      DASKR_ZERO_WEIGHT, DASKR_PRECONDITIONER_FAILED, DASKR_ERROR_TEST_FAILED, &
      DASKR_CONVERGENCE_FAILED, DASKR_SINGULAR_MATRIX, &
      DASKR_CONVERGENCE_AND_ERROR_TEST_FAILED, DASKR_CALLBACK_RECOVERABLE, &
      DASKR_CALLBACK_STOP, DASKR_INITIAL_CONDITIONS_FAILED, DASKR_PSOLVE_FAILED, &
      DASKR_KRYLOV_FAILED, DASKR_ILLEGAL_INPUT, DASKR_OUT_OF_MEMORY
   use daskr_api, only: daskr_solver, daskr_config, daskr_statistics, DASKR_DENSE, &
      DASKR_BANDED, DASKR_KRYLOV, DASKR_IC_NONE, DASKR_IC_ALGEBRAIC, DASKR_IC_Y
   use daskr_solver_types, only: banded_solver, base_linear_solver, dense_solver, &
      newton_system, sparse_jac_t, sparse_solver, SOLVER_RECOVERABLE, SOLVER_STOP, &
      SOLVER_SUCCESS
   use daskr_banpre, only: banded_preconditioner
   use daskr_ilupre, only: ilu_options, ilu_preconditioner, ILU_METHOD_ILUT, &
      ILU_METHOD_ILUTP
   use daskr_rbdpre, only: rblock_t, rbd_preconditioner
   use daskr_rbgpre, only: rbg_preconditioner
   implicit none
   private

   public :: daskr_solver, daskr_config, daskr_statistics
   public :: DASKR_DENSE, DASKR_BANDED, DASKR_KRYLOV
   public :: DASKR_IC_NONE, DASKR_IC_ALGEBRAIC, DASKR_IC_Y
   public :: base_linear_solver, newton_system, dense_solver, banded_solver, &
      sparse_solver, sparse_jac_t
   public :: SOLVER_SUCCESS, SOLVER_RECOVERABLE, SOLVER_STOP
   public :: res_t, jac_t, psetup_t, psolve_t, roots_t, daskr_callbacks
   public :: daskr_status, DASKR_MESSAGE_LEN, DASKR_SUCCESS, DASKR_STEP_TAKEN, &
      DASKR_TSTOP_REACHED, &
      DASKR_TOUT_REACHED, DASKR_INITIAL_CONDITIONS, DASKR_ROOT_FOUND, &
      DASKR_TOO_MANY_STEPS, DASKR_TOO_MUCH_ACCURACY, DASKR_ZERO_WEIGHT, &
      DASKR_PRECONDITIONER_FAILED, DASKR_ERROR_TEST_FAILED, DASKR_CONVERGENCE_FAILED, &
      DASKR_SINGULAR_MATRIX, DASKR_CONVERGENCE_AND_ERROR_TEST_FAILED, &
      DASKR_CALLBACK_RECOVERABLE, DASKR_CALLBACK_STOP, DASKR_INITIAL_CONDITIONS_FAILED, &
      DASKR_PSOLVE_FAILED, DASKR_KRYLOV_FAILED, DASKR_ILLEGAL_INPUT, &
      DASKR_OUT_OF_MEMORY
   public :: banded_preconditioner, ilu_options, ilu_preconditioner, rblock_t, &
      rbd_preconditioner, rbg_preconditioner, ILU_METHOD_ILUT, ILU_METHOD_ILUTP

end module daskr
