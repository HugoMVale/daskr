module daskr_legacy
!! The problem of the legacy driver [[ddaskr]]: [[dae_problem]] with the callbacks of
!! DASKR.
!! It disappears with the legacy driver (wave 4).

   use, intrinsic :: iso_c_binding, only: c_f_pointer, c_loc
   use daskr_kinds, only: dp
   use daskr_problem, only: dae_problem, ddaskr_jac_t, ddaskr_jack_t, ddaskr_psol_t, &
      ddaskr_res_t, ddaskr_rt_t
   implicit none
   private

   public :: legacy_problem, legacy_init, legacy_set_jac, legacy_set_jack

   type, extends(dae_problem) :: legacy_problem
   !! Callbacks with the interfaces of DASKR, and pointers to the arrays that the driver
   !! passes to them. The pointers are valid during one call of the driver only.
      procedure(ddaskr_res_t), pointer, nopass :: res => null()
      procedure(ddaskr_jac_t), pointer, nopass :: jac => null()
         !! Jacobian (direct methods).
      procedure(ddaskr_jack_t), pointer, nopass :: jack => null()
         !! Preconditioner setup (Krylov methods): the dummy argument `jac` of the driver.
      procedure(ddaskr_psol_t), pointer, nopass :: psol => null()
      procedure(ddaskr_rt_t), pointer, nopass :: rt => null()
      real(dp), pointer, contiguous :: rpar(:) => null()
         !! `rpar` of the caller. Its length is unknown: this pointer has length 1, and is
         !! passed on to the assumed-size arrays of the callbacks.
      integer, pointer, contiguous :: ipar(:) => null()
         !! `ipar` of the caller, as `rpar`.
      real(dp), pointer, contiguous :: rwp(:) => null()
         !! Real work space of the preconditioner, a part of `rwork`.
      integer, pointer, contiguous :: iwp(:) => null()
         !! Integer work space of the preconditioner, a part of `iwork`.
   contains
      procedure :: residual => legacy_residual
      procedure :: jacobian => legacy_jacobian
      procedure :: psetup => legacy_psetup
      procedure :: psolve => legacy_psolve
      procedure :: roots => legacy_roots
   end type legacy_problem

contains

   subroutine legacy_init(self, neq, nrt, res, psol, rt, rpar, ipar, rwp, iwp)
   !! Sets the callbacks other than the Jacobian (see [[legacy_set_jac]] and
   !! [[legacy_set_jack]]), and the pointers to the arrays.
      type(legacy_problem), intent(out) :: self
      integer, intent(in) :: neq
      integer, intent(in) :: nrt
      procedure(ddaskr_res_t) :: res
      procedure(ddaskr_psol_t) :: psol
      procedure(ddaskr_rt_t) :: rt
      real(dp), intent(inout), target :: rpar(*)
      integer, intent(inout), target :: ipar(*)
      real(dp), intent(inout), target, contiguous :: rwp(:)
      integer, intent(inout), target, contiguous :: iwp(:)

      self%neq = neq
      self%nrt = nrt
      self%res => res
      self%psol => psol
      self%rt => rt
      call c_f_pointer(c_loc(rpar(1)), self%rpar, [1])
      call c_f_pointer(c_loc(ipar(1)), self%ipar, [1])
      self%rwp => rwp
      self%iwp => iwp
   end subroutine legacy_init

   subroutine legacy_set_jac(self, jac)
   !! Sets the Jacobian routine of the direct methods. The driver receives it as an
   !! `external` argument, and calls this procedure only if `info(12) = 0`.
      type(legacy_problem), intent(inout) :: self
      procedure(ddaskr_jac_t) :: jac
      self%jac => jac
   end subroutine legacy_set_jac

   subroutine legacy_set_jack(self, jack)
   !! Sets the preconditioner setup routine of the Krylov methods (`info(12) = 1`).
      type(legacy_problem), intent(inout) :: self
      procedure(ddaskr_jack_t) :: jack
      self%jack => jack
   end subroutine legacy_set_jack

   subroutine legacy_residual(self, t, y, ydot, cj, delta, ires)
      class(legacy_problem), intent(inout) :: self
      real(dp), intent(in) :: t
      real(dp), intent(in) :: y(self%neq)
      real(dp), intent(in) :: ydot(self%neq)
      real(dp), intent(in) :: cj
      real(dp), intent(out) :: delta(self%neq)
      integer, intent(inout) :: ires
      call self%res(t, y, ydot, cj, delta, ires, self%rpar, self%ipar)
   end subroutine legacy_residual

   subroutine legacy_jacobian(self, t, y, ydot, cj, npd, pd, ires)
      class(legacy_problem), intent(inout) :: self
      real(dp), intent(in) :: t
      real(dp), intent(in) :: y(self%neq)
      real(dp), intent(in) :: ydot(self%neq)
      real(dp), intent(in) :: cj
      integer, intent(in) :: npd
      real(dp), intent(inout) :: pd(npd)
      integer, intent(inout) :: ires
      call self%jac(t, y, ydot, pd, cj, self%rpar, self%ipar)
   end subroutine legacy_jacobian

   subroutine legacy_psetup(self, t, y, ydot, wt, savr, wk, h, cj, ires, ierr)
      class(legacy_problem), intent(inout) :: self
      real(dp), intent(in) :: t
      real(dp), intent(inout) :: y(self%neq)
      real(dp), intent(inout) :: ydot(self%neq)
      real(dp), intent(in) :: wt(self%neq)
      real(dp), intent(inout) :: savr(self%neq)
      real(dp), intent(inout) :: wk(self%neq)
      real(dp), intent(in) :: h
      real(dp), intent(in) :: cj
      integer, intent(inout) :: ires
      integer, intent(inout) :: ierr
      call self%jack(self%res, ires, self%neq, t, y, ydot, wt, savr, wk, h, cj, &
                     self%rwp, self%iwp, ierr, self%rpar, self%ipar)
   end subroutine legacy_psetup

   subroutine legacy_psolve(self, t, y, ydot, savr, wk, cj, wt, b, epslin, ierr)
      class(legacy_problem), intent(inout) :: self
      real(dp), intent(in) :: t
      real(dp), intent(in) :: y(self%neq)
      real(dp), intent(in) :: ydot(self%neq)
      real(dp), intent(in) :: savr(self%neq)
      real(dp), intent(inout) :: wk(self%neq)
      real(dp), intent(in) :: cj
      real(dp), intent(in) :: wt(self%neq)
      real(dp), intent(inout) :: b(self%neq)
      real(dp), intent(in) :: epslin
      integer, intent(inout) :: ierr
      call self%psol(self%neq, t, y, ydot, savr, wk, cj, wt, self%rwp, self%iwp, b, &
                     epslin, ierr, self%rpar, self%ipar)
   end subroutine legacy_psolve

   subroutine legacy_roots(self, t, y, ydot, rval)
      class(legacy_problem), intent(inout) :: self
      real(dp), intent(in) :: t
      real(dp), intent(in) :: y(self%neq)
      real(dp), intent(in) :: ydot(self%neq)
      real(dp), intent(out) :: rval(self%nrt)
      call self%rt(self%neq, t, y, ydot, self%nrt, rval, self%rpar, self%ipar)
   end subroutine legacy_roots

end module daskr_legacy
