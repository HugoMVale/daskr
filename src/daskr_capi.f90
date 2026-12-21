module daskr_capi
!! C API of the solver: the functions of `c/include/daskr/daskr.h`, a thin layer over
!! [[daskr_solver]].
!!
!! This module declares the interoperable types of the header (`daskr_config`,
!! `daskr_statistics`, `daskr_callbacks`) and the interfaces of the C callbacks. The
!! layouts must match the header exactly: a change of one of them is a change of the ABI
!! (`DASKR_ABI_VERSION`).

   use, intrinsic :: iso_c_binding, only: c_double, c_funptr, c_int, c_null_funptr, &
      c_null_ptr, c_ptr
   implicit none
   private

   integer(c_int), parameter :: DASKR_ABI_VERSION = 1
      !! Version of the ABI; equal to `DASKR_ABI_VERSION` of the header.

   ! Reasons of illegal input of the C API (`enum daskr_illegal_reason`, from 50)
   integer, parameter :: illegal_null_handle = 50
      !! The handle is NULL.
   integer, parameter :: illegal_null_pointer = 51
      !! A required pointer argument or member of the configuration is NULL.
   integer, parameter :: illegal_reentrant_call = 52
      !! A callback called a function of the C API on its own handle.
   integer, parameter :: illegal_preconditioner = 53
      !! An option of the built-in preconditioner is illegal.

   ! Preconditioners of the configuration (`enum daskr_preconditioner`)
   integer, parameter :: DASKR_PRECOND_USER = 0
      !! The callbacks `psetup` and `psolve`.
   integer, parameter :: DASKR_PRECOND_BANDED = 1
      !! Built-in [[banded_preconditioner]].
   integer, parameter :: DASKR_PRECOND_ILU = 2
      !! Built-in [[ilu_preconditioner]].

   type, bind(C) :: config_c
   !! `daskr_config` of the header.
      integer(c_int) :: ntol = 0
      type(c_ptr) :: rtol = c_null_ptr
      type(c_ptr) :: atol = c_null_ptr
      integer(c_int) :: linear_solver = 0
      integer(c_int) :: ml = 0
      integer(c_int) :: mu = 0
      real(c_double) :: hmax = 0
      real(c_double) :: h0 = 0
      integer(c_int) :: max_order = 5
      integer(c_int) :: max_steps = 500
      integer(c_int) :: nonnegative = 0
      type(c_ptr) :: constraints = c_null_ptr
      integer(c_int) :: initial_conditions = 0
      type(c_ptr) :: algebraic = c_null_ptr
      integer(c_int) :: exclude_algebraic = 0
      integer(c_int) :: initial_max_iterations = 0
      integer(c_int) :: initial_max_jacobians = 0
      integer(c_int) :: initial_max_h = 0
      integer(c_int) :: initial_line_search = 1
      real(c_double) :: initial_newton_factor = 0
      real(c_double) :: initial_step_tolerance = 0
      integer(c_int) :: krylov_max_dimension = 0
      integer(c_int) :: krylov_orthogonalization = 0
      integer(c_int) :: krylov_max_restarts = 5
      real(c_double) :: krylov_tolerance = 0.05_c_double
      integer(c_int) :: preconditioner = DASKR_PRECOND_USER
      integer(c_int) :: precond_ml = 0
      integer(c_int) :: precond_mu = 0
      integer(c_int) :: ilu_method = 1
      integer(c_int) :: ilu_lenpfac = 0
      integer(c_int) :: ilu_lenplufac = 0
      integer(c_int) :: ilu_lfil = 0
      integer(c_int) :: ilu_reorder = 0
      integer(c_int) :: ilu_row_norm = 0
      integer(c_int) :: ilu_norm_type = 0
      integer(c_int) :: ilu_scale_columns = 0
      real(c_double) :: ilu_tolilut = 0
      real(c_double) :: ilu_permtol = 0
   end type config_c

   type, bind(C) :: statistics_c
   !! `daskr_statistics` of the header.
      integer(c_int) :: nst = 0
      integer(c_int) :: nre = 0
      integer(c_int) :: nje = 0
      integer(c_int) :: netf = 0
      integer(c_int) :: ncfn = 0
      integer(c_int) :: ncfl = 0
      integer(c_int) :: nni = 0
      integer(c_int) :: nli = 0
      integer(c_int) :: nps = 0
      integer(c_int) :: nrte = 0
      integer(c_int) :: nre_precond = 0
      real(c_double) :: h_last = 0
      real(c_double) :: h_next = 0
      real(c_double) :: tn = 0
      integer(c_int) :: order_last = 0
      integer(c_int) :: order_next = 0
   end type statistics_c

   type, bind(C) :: callbacks_c
   !! `daskr_callbacks` of the header: C function pointers, or `c_null_funptr`.
      type(c_funptr) :: res = c_null_funptr
         !! [[res_c]]
      type(c_funptr) :: jac = c_null_funptr
         !! [[jac_c]]
      type(c_funptr) :: psetup = c_null_funptr
         !! [[psetup_c]]
      type(c_funptr) :: psolve = c_null_funptr
         !! [[psolve_c]]
      type(c_funptr) :: roots = c_null_funptr
         !! [[roots_c]]
   end type callbacks_c

   abstract interface

      function res_c(neq, t, y, ydot, cj, delta, data) result(ierr) bind(C)
      !! `daskr_res_fn`.
         import :: c_double, c_int, c_ptr
         integer(c_int), value :: neq
         real(c_double), value :: t
         real(c_double), intent(in) :: y(*)
         real(c_double), intent(in) :: ydot(*)
         real(c_double), value :: cj
         real(c_double), intent(inout) :: delta(*)
         type(c_ptr), value :: data
         integer(c_int) :: ierr
      end function res_c

      function jac_c(neq, t, y, ydot, cj, ldpd, pd, data) result(ierr) bind(C)
      !! `daskr_jac_fn`.
         import :: c_double, c_int, c_ptr
         integer(c_int), value :: neq
         real(c_double), value :: t
         real(c_double), intent(in) :: y(*)
         real(c_double), intent(in) :: ydot(*)
         real(c_double), value :: cj
         integer(c_int), value :: ldpd
         real(c_double), intent(inout) :: pd(*)
         type(c_ptr), value :: data
         integer(c_int) :: ierr
      end function jac_c

      function psetup_c(neq, t, y, ydot, savr, rwt, h, cj, data) result(ierr) bind(C)
      !! `daskr_psetup_fn`.
         import :: c_double, c_int, c_ptr
         integer(c_int), value :: neq
         real(c_double), value :: t
         real(c_double), intent(in) :: y(*)
         real(c_double), intent(in) :: ydot(*)
         real(c_double), intent(in) :: savr(*)
         real(c_double), intent(in) :: rwt(*)
         real(c_double), value :: h
         real(c_double), value :: cj
         type(c_ptr), value :: data
         integer(c_int) :: ierr
      end function psetup_c

      function psolve_c(neq, t, y, ydot, savr, rwt, cj, epslin, b, data) result(ierr) &
         bind(C)
      !! `daskr_psolve_fn`.
         import :: c_double, c_int, c_ptr
         integer(c_int), value :: neq
         real(c_double), value :: t
         real(c_double), intent(in) :: y(*)
         real(c_double), intent(in) :: ydot(*)
         real(c_double), intent(in) :: savr(*)
         real(c_double), intent(in) :: rwt(*)
         real(c_double), value :: cj
         real(c_double), value :: epslin
         real(c_double), intent(inout) :: b(*)
         type(c_ptr), value :: data
         integer(c_int) :: ierr
      end function psolve_c

      subroutine roots_c(neq, t, y, ydot, nroots, rval, data) bind(C)
      !! `daskr_roots_fn`.
         import :: c_double, c_int, c_ptr
         integer(c_int), value :: neq
         real(c_double), value :: t
         real(c_double), intent(in) :: y(*)
         real(c_double), intent(in) :: ydot(*)
         integer(c_int), value :: nroots
         real(c_double), intent(inout) :: rval(*)
         type(c_ptr), value :: data
      end subroutine roots_c

   end interface

end module daskr_capi
