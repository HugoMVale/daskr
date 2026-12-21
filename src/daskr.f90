module daskr
!! Public interface of the library: the only module that programs need to use.
!!
!! It offers:
!!
!! * the double precision kind `dp`;
!! * the solver [[ddaskr]], with the calling sequence of the original DASKR code, to
!!   integrate systems of differential-algebraic equations \(G(t, y, \dot{y}) = 0\) with
!!   variable-order BDF methods, direct (dense or banded) or Krylov linear solvers, and
!!   root finding;
!! * the abstract interfaces of its user procedures: the residuals [[ddaskr_res_t]], the
!!   Jacobian [[ddaskr_jac_t]] for direct methods, the preconditioner setup
!!   [[ddaskr_jack_t]] and solve [[ddaskr_psol_t]] for Krylov methods, and the root
!!   functions [[ddaskr_rt_t]];
!! * for the Fortran API (in progress): the callbacks [[res_t]], [[jac_t]], [[psetup_t]],
!!   [[psolve_t]], [[roots_t]] and their container [[daskr_callbacks]], and the status
!!   [[daskr_status]] with its codes `DASKR_*`;
!! * the preconditioners for Krylov methods: banded (`pjac_banpre`, `psol_banpre`), incomplete
!!   LU (`setup_ilupre`, `pjac_ilupre`, `psol_ilupre`), and reaction-based, without and with
!!   block-grouping (`setup_rbdpre`, `pjac_rbdpre`, `psol_rbdpre`, `setup_rbgpre`,
!!   `pjac_rbgpre`, `psol_rbgpre`).

   use daskr_kinds, only: dp
   use daskr_problem, only: ddaskr_res_t, ddaskr_jac_t, ddaskr_jack_t, ddaskr_psol_t, &
      ddaskr_rt_t, res_t, jac_t, psetup_t, psolve_t, roots_t, daskr_callbacks
   use daskr_status_codes, only: daskr_status, DASKR_MESSAGE_LEN, DASKR_STEP_TAKEN, &
      DASKR_TSTOP_REACHED, DASKR_TOUT_REACHED, DASKR_INITIAL_CONDITIONS, &
      DASKR_ROOT_FOUND, DASKR_TOO_MANY_STEPS, DASKR_TOO_MUCH_ACCURACY, &
      DASKR_ZERO_WEIGHT, DASKR_PRECONDITIONER_FAILED, DASKR_ERROR_TEST_FAILED, &
      DASKR_CONVERGENCE_FAILED, DASKR_SINGULAR_MATRIX, &
      DASKR_CONVERGENCE_AND_ERROR_TEST_FAILED, DASKR_CALLBACK_RECOVERABLE, &
      DASKR_CALLBACK_STOP, DASKR_INITIAL_CONDITIONS_FAILED, DASKR_PSOLVE_FAILED, &
      DASKR_KRYLOV_FAILED, DASKR_ILLEGAL_INPUT
   use daskr_driver, only: ddaskr
   use daskr_banpre, only: pjac_banpre, psol_banpre
   use daskr_ilupre, only: setup_ilupre, pjac_ilupre, psol_ilupre
   use daskr_rbdpre, only: setup_rbdpre, pjac_rbdpre, psol_rbdpre
   use daskr_rbgpre, only: setup_rbgpre, pjac_rbgpre, psol_rbgpre
   implicit none
   private

   public :: dp
   public :: ddaskr
   public :: ddaskr_res_t, ddaskr_jac_t, ddaskr_jack_t, ddaskr_psol_t, ddaskr_rt_t
   public :: res_t, jac_t, psetup_t, psolve_t, roots_t, daskr_callbacks
   public :: daskr_status, DASKR_MESSAGE_LEN, DASKR_STEP_TAKEN, DASKR_TSTOP_REACHED, &
      DASKR_TOUT_REACHED, DASKR_INITIAL_CONDITIONS, DASKR_ROOT_FOUND, &
      DASKR_TOO_MANY_STEPS, DASKR_TOO_MUCH_ACCURACY, DASKR_ZERO_WEIGHT, &
      DASKR_PRECONDITIONER_FAILED, DASKR_ERROR_TEST_FAILED, DASKR_CONVERGENCE_FAILED, &
      DASKR_SINGULAR_MATRIX, DASKR_CONVERGENCE_AND_ERROR_TEST_FAILED, &
      DASKR_CALLBACK_RECOVERABLE, DASKR_CALLBACK_STOP, DASKR_INITIAL_CONDITIONS_FAILED, &
      DASKR_PSOLVE_FAILED, DASKR_KRYLOV_FAILED, DASKR_ILLEGAL_INPUT
   public :: pjac_banpre, psol_banpre
   public :: setup_ilupre, pjac_ilupre, psol_ilupre
   public :: setup_rbdpre, pjac_rbdpre, psol_rbdpre
   public :: setup_rbgpre, pjac_rbgpre, psol_rbgpre

end module daskr
