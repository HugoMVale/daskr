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
!! * the abstract interfaces of the user procedures: the residuals [[res_t]], the
!!   Jacobian [[jac_t]] for direct methods, the preconditioner setup [[jack_t]] and
!!   solve [[psol_t]] for Krylov methods, and the root functions [[rt_t]];
!! * the preconditioners for Krylov methods: banded (`pjac_banpre`, `psol_banpre`), incomplete
!!   LU (`setup_ilupre`, `pjac_ilupre`, `psol_ilupre`), and reaction-based, without and with
!!   block-grouping (`setup_rbdpre`, `pjac_rbdpre`, `psol_rbdpre`, `setup_rbgpre`,
!!   `pjac_rbgpre`, `psol_rbgpre`).

   use daskr_kinds, only: dp
   use daskr_problem, only: res_t, jac_t, jack_t, psol_t, rt_t
   use daskr_driver, only: ddaskr
   use daskr_banpre, only: pjac_banpre, psol_banpre
   use daskr_ilupre, only: setup_ilupre, pjac_ilupre, psol_ilupre
   use daskr_rbdpre, only: setup_rbdpre, pjac_rbdpre, psol_rbdpre
   use daskr_rbgpre, only: setup_rbgpre, pjac_rbgpre, psol_rbgpre
   implicit none
   private

   public :: dp
   public :: ddaskr
   public :: res_t, jac_t, jack_t, psol_t, rt_t
   public :: pjac_banpre, psol_banpre
   public :: setup_ilupre, pjac_ilupre, psol_ilupre
   public :: setup_rbdpre, pjac_rbdpre, psol_rbdpre
   public :: setup_rbgpre, pjac_rbgpre, psol_rbgpre

end module daskr
