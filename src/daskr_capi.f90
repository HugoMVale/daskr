module daskr_capi
!! C API of the solver: the functions of `c/include/daskr/daskr.h`, a thin layer over
!! [[daskr_solver]].
!!
!! This module declares the interoperable types of the header (`daskr_config`,
!! `daskr_statistics`, `daskr_callbacks`) and the interfaces of the C callbacks. The
!! layouts must match the header exactly: a change of one of them is a change of the ABI
!! (`DASKR_ABI_VERSION`).

   use iso_c_binding, only: c_associated, c_char, c_double, c_f_pointer, &
      c_f_procpointer, c_funptr, c_int, c_loc, c_null_char, c_null_funptr, c_null_ptr, &
      c_ptr
   use daskr_kinds, only: dp
   use daskr_stats, only: daskr_statistics
   use daskr_status_codes, only: daskr_status, DASKR_MESSAGE_LEN, DASKR_SUCCESS, &
      DASKR_STEP_TAKEN, DASKR_TSTOP_REACHED, DASKR_TOUT_REACHED, &
      DASKR_INITIAL_CONDITIONS, DASKR_ROOT_FOUND, DASKR_TOO_MANY_STEPS, &
      DASKR_TOO_MUCH_ACCURACY, DASKR_ZERO_WEIGHT, DASKR_PRECONDITIONER_FAILED, &
      DASKR_ERROR_TEST_FAILED, DASKR_CONVERGENCE_FAILED, DASKR_SINGULAR_MATRIX, &
      DASKR_CONVERGENCE_AND_ERROR_TEST_FAILED, DASKR_CALLBACK_RECOVERABLE, &
      DASKR_CALLBACK_STOP, DASKR_INITIAL_CONDITIONS_FAILED, DASKR_PSOLVE_FAILED, &
      DASKR_KRYLOV_FAILED, DASKR_ILLEGAL_INPUT, DASKR_OUT_OF_MEMORY, illegal_callback, &
      illegal_neq, illegal_not_initialized, illegal_nrt, illegal_option, illegal_size, &
      illegal_fortran_preconditioner => illegal_preconditioner
   use daskr_api, only: daskr_solver, daskr_config
   use daskr_solver_types, only: banded_solver, base_linear_solver, base_preconditioner, &
      dense_solver, newton_system
   use daskr_krylov, only: krylov_solver
   use daskr_banpre, only: banded_preconditioner
   use daskr_ilupre, only: ilu_options, ilu_preconditioner
   implicit none
   private

   public :: config_c, statistics_c, callbacks_c
   public :: res_c, jac_c, psetup_c, psolve_c, roots_c
   public :: ABI_VERSION, DASKR_PRECOND_USER, DASKR_PRECOND_BANDED, DASKR_PRECOND_ILU
   public :: illegal_null_handle, illegal_null_pointer, illegal_reentrant_call, &
      illegal_preconditioner

   integer(c_int), parameter :: ABI_VERSION = 1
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

      impure function res_c(neq, t, y, ydot, cj, delta, data) result(ierr) bind(C)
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

      impure function jac_c(neq, t, y, ydot, cj, ldpd, pd, data) result(ierr) bind(C)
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

      impure function psetup_c(neq, t, y, ydot, savr, rwt, h, cj, data) &
         result(ierr) bind(C)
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

      impure function psolve_c(neq, t, y, ydot, savr, rwt, cj, epslin, b, data) &
         result(ierr) bind(C)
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

      impure subroutine roots_c(neq, t, y, ydot, nroots, rval, data) bind(C)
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

   ! Values of `linear_solver` in `daskr_config` of the header
   integer, parameter :: LINEAR_SOLVER_DENSE = 0
   integer, parameter :: LINEAR_SOLVER_BANDED = 1
   integer, parameter :: LINEAR_SOLVER_KRYLOV = 2

   integer, parameter :: MSG_LEN = DASKR_MESSAGE_LEN + 1
      !! Length of the message buffer, with the terminating null character.

   type, extends(base_preconditioner) :: c_preconditioner
   !! Preconditioner with the C functions `psetup` and `psolve` of the user.
      type(c_funptr) :: c_setup = c_null_funptr
      type(c_funptr) :: c_solve = c_null_funptr
      type(c_ptr) :: data = c_null_ptr
         !! Data of the user.
   contains
      procedure :: setup => c_preconditioner_setup
      procedure :: solve => c_preconditioner_solve
   end type c_preconditioner

   type :: capi_context
   !! What a handle of the C API points to. Allocated by `daskr_create`, released by
   !! `daskr_destroy`; its address never changes, because the solver stores it in the
   !! `data` of its callbacks.
      type(daskr_solver) :: solver
      type(callbacks_c) :: cb
         !! Copy of the callbacks of the user.
      type(c_ptr) :: data = c_null_ptr
         !! Data of the user, given to the callbacks of the user.
      integer :: neq = 0
      integer :: nroots = 0
      integer :: ntol = 0
         !! Number of elements of the tolerances.
      logical :: busy = .false.
         !! A call of the solver is running (reentrant calls are illegal).
      logical :: initialized = .false.
      integer :: last_detail = 0
         !! Reason of illegal input of the last call, else 0.
      character(kind=c_char, len=MSG_LEN) :: message = c_null_char
         !! Text of the last call, null-terminated.
      integer, allocatable :: jroot(:)
         !! Work array for the roots (`nroots` elements).
   end type capi_context

   ! Names of the status codes, for `daskr_status_string`. Read-only: initialized here and
   ! never written, so that all threads can read them without a race (a function that
   ! builds a text at each call would need a buffer, and `write` is forbidden in `src/`).
   integer, parameter :: NAME_LEN = 48
   integer, parameter :: NCODES = 21
   integer, parameter :: CODES(NCODES) = [DASKR_SUCCESS, DASKR_STEP_TAKEN, &
      DASKR_TSTOP_REACHED, DASKR_TOUT_REACHED, DASKR_INITIAL_CONDITIONS, &
      DASKR_ROOT_FOUND, DASKR_TOO_MANY_STEPS, DASKR_TOO_MUCH_ACCURACY, &
      DASKR_ZERO_WEIGHT, DASKR_PRECONDITIONER_FAILED, DASKR_ERROR_TEST_FAILED, &
      DASKR_CONVERGENCE_FAILED, DASKR_SINGULAR_MATRIX, &
      DASKR_CONVERGENCE_AND_ERROR_TEST_FAILED, DASKR_CALLBACK_RECOVERABLE, &
      DASKR_CALLBACK_STOP, DASKR_INITIAL_CONDITIONS_FAILED, DASKR_PSOLVE_FAILED, &
      DASKR_KRYLOV_FAILED, DASKR_ILLEGAL_INPUT, DASKR_OUT_OF_MEMORY]
   character(kind=c_char, len=NAME_LEN), target :: status_names(NCODES) = &
      [character(kind=c_char, len=NAME_LEN) :: &
       'DASKR_SUCCESS'//c_null_char, 'DASKR_STEP_TAKEN'//c_null_char, &
       'DASKR_TSTOP_REACHED'//c_null_char, 'DASKR_TOUT_REACHED'//c_null_char, &
       'DASKR_INITIAL_CONDITIONS'//c_null_char, 'DASKR_ROOT_FOUND'//c_null_char, &
       'DASKR_TOO_MANY_STEPS'//c_null_char, 'DASKR_TOO_MUCH_ACCURACY'//c_null_char, &
       'DASKR_ZERO_WEIGHT'//c_null_char, 'DASKR_PRECONDITIONER_FAILED'//c_null_char, &
       'DASKR_ERROR_TEST_FAILED'//c_null_char, 'DASKR_CONVERGENCE_FAILED'//c_null_char, &
       'DASKR_SINGULAR_MATRIX'//c_null_char, &
       'DASKR_CONVERGENCE_AND_ERROR_TEST_FAILED'//c_null_char, &
       'DASKR_CALLBACK_RECOVERABLE'//c_null_char, 'DASKR_CALLBACK_STOP'//c_null_char, &
       'DASKR_INITIAL_CONDITIONS_FAILED'//c_null_char, &
       'DASKR_PSOLVE_FAILED'//c_null_char, 'DASKR_KRYLOV_FAILED'//c_null_char, &
       'DASKR_ILLEGAL_INPUT'//c_null_char, 'DASKR_OUT_OF_MEMORY'//c_null_char]
   character(kind=c_char, len=8), target :: unknown_name = 'unknown'//c_null_char
      !! Result of `daskr_status_string` for a value that is not a code. Read-only.
   character(kind=c_char, len=40), target :: null_handle_message = &
      'illegal input: the handle is NULL'//c_null_char
      !! Result of `daskr_message` for a NULL handle. Read-only.

contains

   ! ---------------------------------------------------------------------------------
   ! Callbacks: Fortran procedures with the interfaces of `daskr_problem`, that call the
   ! C functions of the user. The solver gets `data = c_loc(context)`.
   ! ---------------------------------------------------------------------------------

   impure subroutine ctx_res(neq, t, y, ydot, cj, delta, ierr, data)
   !! `res_t` that calls the `res` of the user.
      integer, intent(in) :: neq
      real(dp), intent(in) :: t
      real(dp), intent(in) :: y(neq)
      real(dp), intent(in) :: ydot(neq)
      real(dp), intent(in) :: cj
      real(dp), intent(out) :: delta(neq)
      integer, intent(inout) :: ierr
      type(c_ptr), value :: data

      type(capi_context), pointer :: ctx
      procedure(res_c), pointer :: f

      call c_f_pointer(data, ctx)
      call c_f_procpointer(ctx%cb%res, f)
      ierr = f(int(neq, c_int), t, y, ydot, cj, delta, ctx%data)
   end subroutine ctx_res

   impure subroutine ctx_jac(neq, t, y, ydot, cj, ldpd, pd, ierr, data)
   !! `jac_t` that calls the `jac` of the user.
      integer, intent(in) :: neq
      real(dp), intent(in) :: t
      real(dp), intent(in) :: y(neq)
      real(dp), intent(in) :: ydot(neq)
      real(dp), intent(in) :: cj
      integer, intent(in) :: ldpd
      real(dp), intent(inout) :: pd(ldpd, neq)
      integer, intent(inout) :: ierr
      type(c_ptr), value :: data

      type(capi_context), pointer :: ctx
      procedure(jac_c), pointer :: f

      call c_f_pointer(data, ctx)
      call c_f_procpointer(ctx%cb%jac, f)
      ierr = f(int(neq, c_int), t, y, ydot, cj, int(ldpd, c_int), pd, ctx%data)
   end subroutine ctx_jac

   impure subroutine c_preconditioner_setup(self, system, ierr)
   !! Calls the `psetup` of the user.
      class(c_preconditioner), intent(inout) :: self
      type(newton_system), intent(inout) :: system
      integer, intent(out) :: ierr

      procedure(psetup_c), pointer :: f

      call c_f_procpointer(self%c_setup, f)
      ierr = f(int(system%neq, c_int), system%t, system%y, system%ydot, system%residual, &
               system%weights, system%h, system%cj, self%data)
   end subroutine c_preconditioner_setup

   impure subroutine c_preconditioner_solve(self, system, b, ierr)
   !! Calls the `psolve` of the user, if there is one.
      class(c_preconditioner), intent(inout) :: self
      type(newton_system), intent(inout) :: system
      real(dp), intent(inout) :: b(system%neq)
      integer, intent(out) :: ierr

      procedure(psolve_c), pointer :: f

      ierr = 0
      if (.not. c_associated(self%c_solve)) return
      call c_f_procpointer(self%c_solve, f)
      ierr = f(int(system%neq, c_int), system%t, system%y, system%ydot, system%residual, &
               system%weights, system%cj, system%tolerance, b, self%data)
   end subroutine c_preconditioner_solve

   impure subroutine ctx_roots(neq, t, y, ydot, nroots, rval, data)
   !! `roots_t` that calls the `roots` of the user.
      integer, intent(in) :: neq
      real(dp), intent(in) :: t
      real(dp), intent(in) :: y(neq)
      real(dp), intent(in) :: ydot(neq)
      integer, intent(in) :: nroots
      real(dp), intent(out) :: rval(nroots)
      type(c_ptr), value :: data

      type(capi_context), pointer :: ctx
      procedure(roots_c), pointer :: f

      call c_f_pointer(data, ctx)
      call c_f_procpointer(ctx%cb%roots, f)
      call f(int(neq, c_int), t, y, ydot, int(nroots, c_int), rval, ctx%data)
   end subroutine ctx_roots

   ! ---------------------------------------------------------------------------------
   ! State of the handle
   ! ---------------------------------------------------------------------------------

   impure subroutine set_message(ctx, text)
   !! Copies `text` (at most `DASKR_MESSAGE_LEN` characters) to the message buffer.
      type(capi_context), intent(inout) :: ctx
      character(len=*), intent(in) :: text

      ctx%message = trim(text)//c_null_char
   end subroutine set_message

   impure subroutine store(ctx, status, code)
   !! Stores the status of a call of the Fortran API in the handle; `code` is its code.
      type(capi_context), intent(inout) :: ctx
      type(daskr_status), intent(in) :: status
      integer(c_int), intent(out) :: code

      ctx%last_detail = status%detail
      call set_message(ctx, status%message())
      code = int(status%code, c_int)
   end subroutine store

   impure subroutine reject(ctx, reason, text, code)
   !! Stores an illegal input of the C API (`reason` >= 50, with its `text`); `code` is
   !! `DASKR_ILLEGAL_INPUT`. A call that is rejected because the handle is busy also
   !! comes here: it stores only the code, the reason and the text, which the running call
   !! overwrites when it returns; nothing else of the handle is touched.
      type(capi_context), intent(inout) :: ctx
      integer, intent(in) :: reason
      character(len=*), intent(in) :: text
      integer(c_int), intent(out) :: code

      ctx%last_detail = reason
      call set_message(ctx, 'illegal input: '//text)
      code = int(DASKR_ILLEGAL_INPUT, c_int)
   end subroutine reject

   impure subroutine null_pointer(ctx, name, code)
   !! `reject` for the NULL pointer argument `name`.
      type(capi_context), intent(inout) :: ctx
      character(len=*), intent(in) :: name
      integer(c_int), intent(out) :: code

      call reject(ctx, illegal_null_pointer, name//' is NULL', code)
   end subroutine null_pointer

   impure function enter(s, ctx, code) result(ok)
   !! Converts the handle `s`. `ok` is false, with the `code` to return, if the handle is
   !! NULL or busy.
      type(c_ptr), intent(in) :: s
      type(capi_context), pointer, intent(out) :: ctx
      integer(c_int), intent(out) :: code
      logical :: ok

      ok = .false.
      code = int(DASKR_ILLEGAL_INPUT, c_int)
      ctx => null()
      if (.not. c_associated(s)) return
      call c_f_pointer(s, ctx)
      if (ctx%busy) then
         call reject(ctx, illegal_reentrant_call, &
                     'a callback called a function of the C API on its own handle', &
                     code)
         return
      end if
      ok = .true.
   end function enter

   impure subroutine ready(ctx, code, ok)
   !! `ok` is false, with the `code` to return, if the handle is not initialized.
      type(capi_context), intent(inout) :: ctx
      integer(c_int), intent(out) :: code
      logical, intent(out) :: ok

      ok = ctx%initialized
      code = 0
      if (.not. ok) call store(ctx, daskr_status(DASKR_ILLEGAL_INPUT, &
                                                 illegal_not_initialized), code)
   end subroutine ready

   ! ---------------------------------------------------------------------------------
   ! Functions of the header
   ! ---------------------------------------------------------------------------------

   pure function daskr_abi_version() result(version) bind(C, name='daskr_abi_version')
   !! `daskr_abi_version`.
      integer(c_int) :: version

      version = ABI_VERSION
   end function daskr_abi_version

   impure function daskr_create() result(s) bind(C, name='daskr_create')
   !! `daskr_create`: NULL if memory runs out.
      type(c_ptr) :: s

      type(capi_context), pointer :: ctx
      integer :: ierr

      s = c_null_ptr
      allocate (ctx, stat=ierr)
      if (ierr /= 0) return
      s = c_loc(ctx)
   end function daskr_create

   impure subroutine daskr_destroy(s) bind(C, name='daskr_destroy')
   !! `daskr_destroy`: NULL, and a handle whose call is running, are ignored.
      type(c_ptr), value :: s

      type(capi_context), pointer :: ctx

      if (.not. c_associated(s)) return
      call c_f_pointer(s, ctx)
      if (ctx%busy) return
      deallocate (ctx)
   end subroutine daskr_destroy

   impure subroutine daskr_config_defaults(config) bind(C, name='daskr_config_defaults')
   !! `daskr_config_defaults`: the defaults of [[daskr_config]] (Fortran), `ntol = 0`.
      type(c_ptr), value :: config

      type(config_c), pointer :: c

      if (.not. c_associated(config)) return
      call c_f_pointer(config, c)
      c = config_c()
   end subroutine daskr_config_defaults

   impure function daskr_initialize(s, neq, nroots, cb, data, config) &
      result(code) bind(C, name='daskr_initialize')
   !! `daskr_initialize`.
      type(c_ptr), value :: s
      integer(c_int), value :: neq
      integer(c_int), value :: nroots
      type(c_ptr), value :: cb
      type(c_ptr), value :: data
      type(c_ptr), value :: config
      integer(c_int) :: code

      type(capi_context), pointer :: ctx
      logical :: ok
      type(callbacks_c), pointer :: cbf
      type(config_c), pointer :: cfg
      type(banded_preconditioner) :: banded
      type(ilu_preconditioner) :: ilu
      class(base_linear_solver), allocatable :: linear_solver
      type(daskr_config) :: fc
      type(daskr_status) :: status
      integer :: ierr, n
      character(len=40) :: name

      if (.not. enter(s, ctx, code)) return
      ctx%initialized = .false.
      if (.not. c_associated(cb)) then
         call null_pointer(ctx, 'the argument cb', code)
         return
      end if
      if (.not. c_associated(config)) then
         call null_pointer(ctx, 'the argument config', code)
         return
      end if
      call c_f_pointer(cb, cbf)
      call c_f_pointer(config, cfg)
      n = neq

      ! Checks that the Fortran API makes first, in its order, before it can read the
      ! configuration
      if (n <= 0) then
         call store(ctx, daskr_status(DASKR_ILLEGAL_INPUT, illegal_neq), code)
         return
      end if
      if (nroots < 0) then
         call store(ctx, daskr_status(DASKR_ILLEGAL_INPUT, illegal_nrt), code)
         return
      end if
      if (.not. c_associated(cbf%res)) then
         call store(ctx, daskr_status(DASKR_ILLEGAL_INPUT, illegal_callback), code)
         return
      end if
      if (nroots > 0 .and. .not. c_associated(cbf%roots)) then
         call store(ctx, daskr_status(DASKR_ILLEGAL_INPUT, illegal_callback), code)
         return
      end if

      ! What the Fortran API cannot see
      if (.not. c_associated(cfg%rtol)) then
         call null_pointer(ctx, 'config->rtol', code)
         return
      end if
      if (.not. c_associated(cfg%atol)) then
         call null_pointer(ctx, 'config->atol', code)
         return
      end if
      if (cfg%ntol /= 1 .and. cfg%ntol /= n) then
         call store(ctx, daskr_status(DASKR_ILLEGAL_INPUT, illegal_size), code)
         return
      end if
      call check_precond(ctx, cfg, cbf, code, ok)
      if (.not. ok) return

      call to_fortran_config(cfg, n, fc, ierr)
      if (ierr /= 0) then
         call store(ctx, daskr_status(DASKR_OUT_OF_MEMORY, 0), code)
         return
      end if
      call to_linear_solver(cfg, cbf, data, linear_solver, ierr)
      if (ierr /= 0) then
         call store(ctx, daskr_status(DASKR_OUT_OF_MEMORY, 0), code)
         return
      end if

      ctx%cb = cbf
      ctx%data = data
      ! (`ctx_roots` is called only if `nroots > 0`; then `cbf%roots` is checked)
      status = ctx%solver%initialize(ctx_res, n, fc, roots=ctx_roots, &
                                     nroots=int(nroots), linear_solver=linear_solver, &
                                     data=c_loc(ctx))
      if (status%code == DASKR_ILLEGAL_INPUT .and. &
          status%detail == illegal_fortran_preconditioner) then
         select case (cfg%preconditioner)
         case (DASKR_PRECOND_BANDED)
            banded = banded_preconditioner(int(cfg%precond_ml), int(cfg%precond_mu))
            name = banded_option_name(banded%check(n))
         case default
            ilu = ilu_preconditioner(to_ilu_options(cfg))
            name = ilu_option_name(ilu%check(n))
         end select
         call reject(ctx, illegal_preconditioner, 'illegal '//trim(name), code)
         return
      end if
      if (status%code /= DASKR_SUCCESS) then
         call store(ctx, status, code)
         return
      end if

      ctx%neq = n
      ctx%nroots = nroots
      ctx%ntol = cfg%ntol
      if (allocated(ctx%jroot)) deallocate (ctx%jroot)
      allocate (ctx%jroot(nroots), stat=ierr)
      if (ierr /= 0) then
         call store(ctx, daskr_status(DASKR_OUT_OF_MEMORY, 0), code)
         return
      end if
      ctx%jroot = 0
      ctx%initialized = .true.
      call store(ctx, status, code)
   end function daskr_initialize

   impure subroutine check_precond(ctx, cfg, cbf, code, ok)
   !! Checks the choice of the preconditioner, and the callbacks that go with it.
      type(capi_context), intent(inout) :: ctx
      type(config_c), intent(in) :: cfg
      type(callbacks_c), intent(in) :: cbf
      integer(c_int), intent(out) :: code
      logical, intent(out) :: ok

      ok = .false.
      code = 0
      if (cfg%linear_solver < LINEAR_SOLVER_DENSE .or. &
          cfg%linear_solver > LINEAR_SOLVER_KRYLOV .or. &
          cfg%preconditioner < DASKR_PRECOND_USER .or. &
          cfg%preconditioner > DASKR_PRECOND_ILU) then
         call store(ctx, daskr_status(DASKR_ILLEGAL_INPUT, illegal_option), code)
         return
      end if
      if (cfg%preconditioner /= DASKR_PRECOND_USER) then
         if (cfg%linear_solver /= LINEAR_SOLVER_KRYLOV) then
            call store(ctx, daskr_status(DASKR_ILLEGAL_INPUT, illegal_option), code)
            return
         end if
         if (c_associated(cbf%psetup) .or. c_associated(cbf%psolve)) then
            call store(ctx, daskr_status(DASKR_ILLEGAL_INPUT, illegal_callback), code)
            return
         end if
      end if
      ok = .true.
   end subroutine check_precond

   impure subroutine to_fortran_config(cfg, neq, fc, ierr)
   !! The configuration of the Fortran API for `cfg`, whose pointers are checked.
      type(config_c), intent(in) :: cfg
      integer, intent(in) :: neq
      type(daskr_config), intent(out) :: fc
      integer, intent(out) :: ierr
         !! `0` success; `1` out of memory.

      integer :: i
      real(c_double), pointer :: x(:)
      integer(c_int), pointer :: k(:)

      ierr = 0
      allocate (fc%rtol(cfg%ntol), fc%atol(cfg%ntol), stat=ierr)
      if (ierr == 0 .and. c_associated(cfg%constraints)) then
         allocate (fc%constraints(neq), stat=ierr)
      end if
      if (ierr == 0 .and. c_associated(cfg%algebraic)) then
         allocate (fc%algebraic(neq), stat=ierr)
      end if
      if (ierr /= 0) then
         ierr = 1
         return
      end if
      call c_f_pointer(cfg%rtol, x, [int(cfg%ntol)])
      fc%rtol = x
      call c_f_pointer(cfg%atol, x, [int(cfg%ntol)])
      fc%atol = x
      fc%hmax = cfg%hmax
      fc%h0 = cfg%h0
      fc%max_order = cfg%max_order
      fc%max_steps = cfg%max_steps
      fc%nonnegative = cfg%nonnegative /= 0
      if (c_associated(cfg%constraints)) then
         call c_f_pointer(cfg%constraints, k, [neq])
         fc%constraints = k
      end if
      fc%initial_conditions = cfg%initial_conditions
      if (c_associated(cfg%algebraic)) then
         call c_f_pointer(cfg%algebraic, k, [neq])
         do i = 1, neq
            fc%algebraic(i) = k(i) /= 0
         end do
      end if
      fc%exclude_algebraic = cfg%exclude_algebraic /= 0
      fc%initial_max_iterations = cfg%initial_max_iterations
      fc%initial_max_jacobians = cfg%initial_max_jacobians
      fc%initial_max_h = cfg%initial_max_h
      fc%initial_line_search = cfg%initial_line_search /= 0
      fc%initial_newton_factor = cfg%initial_newton_factor
      fc%initial_step_tolerance = cfg%initial_step_tolerance
   end subroutine to_fortran_config

   impure subroutine to_linear_solver(cfg, cbf, data, solver, ierr)
   !! The linear solver of the Fortran API for `cfg` and the callbacks.
      type(config_c), intent(in) :: cfg
      type(callbacks_c), intent(in) :: cbf
      type(c_ptr), intent(in) :: data
      class(base_linear_solver), allocatable, intent(out) :: solver
      integer, intent(out) :: ierr
         !! `0` success; `1` out of memory.

      type(banded_solver) :: banded
      type(dense_solver) :: dense
      type(krylov_solver), allocatable :: krylov

      select case (cfg%linear_solver)
      case (LINEAR_SOLVER_DENSE)
         if (c_associated(cbf%jac)) dense%jac => ctx_jac
         allocate (solver, source=dense, stat=ierr)
      case (LINEAR_SOLVER_BANDED)
         banded%ml = cfg%ml
         banded%mu = cfg%mu
         if (c_associated(cbf%jac)) banded%jac => ctx_jac
         allocate (solver, source=banded, stat=ierr)
      case default
         allocate (krylov, stat=ierr)
         if (ierr /= 0) return
         krylov%max_dimension = cfg%krylov_max_dimension
         krylov%orthogonalization = cfg%krylov_orthogonalization
         krylov%max_restarts = cfg%krylov_max_restarts
         krylov%tolerance = cfg%krylov_tolerance
         select case (cfg%preconditioner)
         case (DASKR_PRECOND_BANDED)
            allocate (krylov%preconditioner, stat=ierr, source= &
                      banded_preconditioner(int(cfg%precond_ml), int(cfg%precond_mu)))
         case (DASKR_PRECOND_ILU)
            allocate (krylov%preconditioner, stat=ierr, source= &
                      ilu_preconditioner(to_ilu_options(cfg)))
         case default
            allocate (krylov%preconditioner, stat=ierr, source= &
                      c_preconditioner(has_setup=c_associated(cbf%psetup), &
                                       c_setup=cbf%psetup, c_solve=cbf%psolve, data=data))
         end select
         if (ierr == 0) call move_alloc(krylov, solver)
      end select
   end subroutine to_linear_solver

   pure function to_ilu_options(cfg) result(o)
   !! Options of the ILU preconditioner.
      type(config_c), intent(in) :: cfg
      type(ilu_options) :: o

      o%ml = cfg%precond_ml
      o%mu = cfg%precond_mu
      o%lenpfac = cfg%ilu_lenpfac
      o%lenplufac = cfg%ilu_lenplufac
      o%method = cfg%ilu_method
      o%lfil = cfg%ilu_lfil
      o%reorder = cfg%ilu_reorder /= 0
      o%row_norm = cfg%ilu_row_norm /= 0
      o%norm_type = cfg%ilu_norm_type
      o%scale_columns = cfg%ilu_scale_columns /= 0
      o%tolilut = cfg%ilu_tolilut
      o%permtol = cfg%ilu_permtol
   end function to_ilu_options

   pure function banded_option_name(ierr) result(name)
   !! Option of the configuration for the `ierr` of `banded_preconditioner%check`.
      integer, intent(in) :: ierr
      character(len=40) :: name

      select case (ierr)
      case (2)
         name = 'precond_ml'
      case (3)
         name = 'precond_mu'
      case default
         name = 'built-in preconditioner option'
      end select
   end function banded_option_name

   pure function ilu_option_name(ierr) result(name)
   !! Option of the configuration for the `ierr` of `ilu_preconditioner%check`.
      integer, intent(in) :: ierr
      character(len=40) :: name

      select case (ierr)
      case (1)
         name = 'precond_ml'
      case (2)
         name = 'precond_mu'
      case (3)
         name = 'ilu_lenpfac'
      case (4)
         name = 'ilu_lenplufac'
      case (5)
         name = 'ilu_method'
      case (6)
         name = 'ilu_lfil'
      case (9)
         name = 'ilu_norm_type'
      case (21)
         name = 'ilu_tolilut'
      case (22)
         name = 'ilu_permtol'
      case default
         name = 'built-in preconditioner option'
      end select
   end function ilu_option_name

   impure function daskr_start(s, t0, y0, ydot0) result(code) bind(C, name='daskr_start')
   !! `daskr_start`.
      type(c_ptr), value :: s
      real(c_double), value :: t0
      type(c_ptr), value :: y0
      type(c_ptr), value :: ydot0
      integer(c_int) :: code

      type(capi_context), pointer :: ctx
      logical :: ok
      real(c_double), pointer :: y(:), yd(:)

      if (.not. enter(s, ctx, code)) return
      call ready(ctx, code, ok)
      if (.not. ok) return
      if (.not. c_associated(y0)) then
         call null_pointer(ctx, 'the argument y0', code)
         return
      end if
      if (.not. c_associated(ydot0)) then
         call null_pointer(ctx, 'the argument ydot0', code)
         return
      end if
      call c_f_pointer(y0, y, [ctx%neq])
      call c_f_pointer(ydot0, yd, [ctx%neq])
      call store(ctx, ctx%solver%start(t0, y, yd), code)
   end function daskr_start

   impure function daskr_correct_initial(s, tout, tstop, y, ydot) &
      result(code) bind(C, name='daskr_correct_initial')
   !! `daskr_correct_initial`.
      type(c_ptr), value :: s
      real(c_double), value :: tout
      type(c_ptr), value :: tstop
      type(c_ptr), value :: y
      type(c_ptr), value :: ydot
      integer(c_int) :: code

      type(capi_context), pointer :: ctx
      logical :: ok
      real(c_double), pointer :: ts, yp(:), ydp(:)
      real(c_double), allocatable, target :: ytmp(:), ydtmp(:)
      type(daskr_status) :: status
      integer :: ierr

      if (.not. enter(s, ctx, code)) return
      call ready(ctx, code, ok)
      if (.not. ok) return
      if (c_associated(y)) then
         call c_f_pointer(y, yp, [ctx%neq])
      else
         allocate (ytmp(ctx%neq), stat=ierr)
         if (ierr /= 0) then
            call store(ctx, daskr_status(DASKR_OUT_OF_MEMORY, 0), code)
            return
         end if
         yp => ytmp
      end if
      if (c_associated(ydot)) then
         call c_f_pointer(ydot, ydp, [ctx%neq])
      else
         allocate (ydtmp(ctx%neq), stat=ierr)
         if (ierr /= 0) then
            call store(ctx, daskr_status(DASKR_OUT_OF_MEMORY, 0), code)
            return
         end if
         ydp => ydtmp
      end if
      ctx%busy = .true.
      if (c_associated(tstop)) then
         call c_f_pointer(tstop, ts)
         status = ctx%solver%correct_initial(tout, yp, ydp, tstop=ts)
      else
         status = ctx%solver%correct_initial(tout, yp, ydp)
      end if
      ctx%busy = .false.
      call store(ctx, status, code)
   end function daskr_correct_initial

   impure function run(s, intermediate, tout, tstop, t, y, ydot, roots) result(code)
   !! `daskr_solve` and `daskr_step`.
      type(c_ptr), intent(in) :: s
      logical, intent(in) :: intermediate
      real(c_double), intent(in) :: tout
      type(c_ptr), intent(in) :: tstop
      type(c_ptr), intent(in) :: t
      type(c_ptr), intent(in) :: y
      type(c_ptr), intent(in) :: ydot
      type(c_ptr), intent(in) :: roots
      integer(c_int) :: code

      type(capi_context), pointer :: ctx
      logical :: ok
      real(c_double), pointer :: ts, tp, yp(:), ydp(:)
      integer(c_int), pointer :: rp(:)
      type(daskr_status) :: status
      real(dp) :: tl

      if (.not. enter(s, ctx, code)) return
      call ready(ctx, code, ok)
      if (.not. ok) return
      if (.not. c_associated(t)) then
         call null_pointer(ctx, 'the argument t', code)
         return
      end if
      if (.not. c_associated(y)) then
         call null_pointer(ctx, 'the argument y', code)
         return
      end if
      if (.not. c_associated(ydot)) then
         call null_pointer(ctx, 'the argument ydot', code)
         return
      end if
      call c_f_pointer(t, tp)
      call c_f_pointer(y, yp, [ctx%neq])
      call c_f_pointer(ydot, ydp, [ctx%neq])

      ctx%busy = .true.
      if (c_associated(tstop)) then
         call c_f_pointer(tstop, ts)
         call advance(ctx, intermediate, tout, tl, yp, ydp, status, ts)
      else
         call advance(ctx, intermediate, tout, tl, yp, ydp, status)
      end if
      ctx%busy = .false.

      if (status%code /= DASKR_ILLEGAL_INPUT) then
         tp = tl
         if (c_associated(roots)) then
            call c_f_pointer(roots, rp, [ctx%nroots])
            rp = ctx%jroot
         end if
      end if
      call store(ctx, status, code)
   end function run

   impure subroutine advance(ctx, intermediate, tout, t, y, ydot, status, tstop)
   !! Calls `solve` or `step` of the solver, with or without `tstop`.
      type(capi_context), intent(inout) :: ctx
      logical, intent(in) :: intermediate
      real(dp), intent(in) :: tout
      real(dp), intent(out) :: t
      real(dp), intent(inout) :: y(:)
      real(dp), intent(inout) :: ydot(:)
      type(daskr_status), intent(out) :: status
      real(dp), intent(in), optional :: tstop

      if (intermediate) then
         status = ctx%solver%step(tout, t, y, ydot, tstop=tstop, roots=ctx%jroot)
      else
         status = ctx%solver%solve(tout, t, y, ydot, tstop=tstop, roots=ctx%jroot)
      end if
   end subroutine advance

   impure function daskr_solve(s, tout, tstop, t, y, ydot, roots) &
      result(code) bind(C, name='daskr_solve')
   !! `daskr_solve`.
      type(c_ptr), value :: s
      real(c_double), value :: tout
      type(c_ptr), value :: tstop
      type(c_ptr), value :: t
      type(c_ptr), value :: y
      type(c_ptr), value :: ydot
      type(c_ptr), value :: roots
      integer(c_int) :: code

      code = run(s, .false., tout, tstop, t, y, ydot, roots)
   end function daskr_solve

   impure function daskr_step(s, tout, tstop, t, y, ydot, roots) &
      result(code) bind(C, name='daskr_step')
   !! `daskr_step`.
      type(c_ptr), value :: s
      real(c_double), value :: tout
      type(c_ptr), value :: tstop
      type(c_ptr), value :: t
      type(c_ptr), value :: y
      type(c_ptr), value :: ydot
      type(c_ptr), value :: roots
      integer(c_int) :: code

      code = run(s, .true., tout, tstop, t, y, ydot, roots)
   end function daskr_step

   impure function daskr_set_max_step(s, hmax) &
      result(code) bind(C, name='daskr_set_max_step')
   !! `daskr_set_max_step`.
      type(c_ptr), value :: s
      real(c_double), value :: hmax
      integer(c_int) :: code

      type(capi_context), pointer :: ctx
      logical :: ok

      if (.not. enter(s, ctx, code)) return
      call ready(ctx, code, ok)
      if (.not. ok) return
      call store(ctx, ctx%solver%set_max_step(hmax), code)
   end function daskr_set_max_step

   impure function daskr_set_max_order(s, max_order) &
      result(code) bind(C, name='daskr_set_max_order')
   !! `daskr_set_max_order`.
      type(c_ptr), value :: s
      integer(c_int), value :: max_order
      integer(c_int) :: code

      type(capi_context), pointer :: ctx
      logical :: ok

      if (.not. enter(s, ctx, code)) return
      call ready(ctx, code, ok)
      if (.not. ok) return
      call store(ctx, ctx%solver%set_max_order(int(max_order)), code)
   end function daskr_set_max_order

   impure function daskr_get_statistics(s, stats) &
      result(code) bind(C, name='daskr_get_statistics')
   !! `daskr_get_statistics`. A getter stores the status only if it fails, so that it does
   !! not hide the status of the last integration call (`daskr_message`).
      type(c_ptr), value :: s
      type(c_ptr), value :: stats
      integer(c_int) :: code

      type(capi_context), pointer :: ctx
      logical :: ok
      type(statistics_c), pointer :: out
      type(daskr_statistics) :: st

      if (.not. enter(s, ctx, code)) return
      call ready(ctx, code, ok)
      if (.not. ok) return
      if (.not. c_associated(stats)) then
         call null_pointer(ctx, 'the argument stats', code)
         return
      end if
      call c_f_pointer(stats, out)
      st = ctx%solver%statistics()
      out%nst = st%nst
      out%nre = st%nre
      out%nje = st%nje
      out%netf = st%netf
      out%ncfn = st%ncfn
      out%ncfl = st%ncfl
      out%nni = st%nni
      out%nli = st%nli
      out%nps = st%nps
      out%nrte = st%nrte
      out%nre_precond = st%nre_precond
      out%h_last = st%h_last
      out%h_next = st%h_next
      out%tn = st%tn
      out%order_last = st%order_last
      out%order_next = st%order_next
      code = DASKR_SUCCESS
   end function daskr_get_statistics

   impure function daskr_get_tolerances(s, rtol, atol) &
      result(code) bind(C, name='daskr_get_tolerances')
   !! `daskr_get_tolerances`. Stores the status only if it fails, as
   !! `daskr_get_statistics`.
      type(c_ptr), value :: s
      type(c_ptr), value :: rtol
      type(c_ptr), value :: atol
      integer(c_int) :: code

      type(capi_context), pointer :: ctx
      logical :: ok
      real(c_double), pointer :: r(:), a(:)
      real(dp), allocatable :: rt(:), at(:)
      type(daskr_status) :: status

      if (.not. enter(s, ctx, code)) return
      call ready(ctx, code, ok)
      if (.not. ok) return
      if (.not. c_associated(rtol)) then
         call null_pointer(ctx, 'the argument rtol', code)
         return
      end if
      if (.not. c_associated(atol)) then
         call null_pointer(ctx, 'the argument atol', code)
         return
      end if
      call c_f_pointer(rtol, r, [ctx%ntol])
      call c_f_pointer(atol, a, [ctx%ntol])
      call ctx%solver%tolerances(rt, at, status)
      if (status%code /= DASKR_SUCCESS) then
         call store(ctx, status, code)
         return
      end if
      r = rt(1:ctx%ntol)
      a = at(1:ctx%ntol)
      code = DASKR_SUCCESS
   end function daskr_get_tolerances

   impure function daskr_status_detail(s) &
      result(detail) bind(C, name='daskr_status_detail')
   !! `daskr_status_detail`.
      type(c_ptr), value :: s
      integer(c_int) :: detail

      type(capi_context), pointer :: ctx

      if (.not. c_associated(s)) then
         detail = illegal_null_handle
         return
      end if
      call c_f_pointer(s, ctx)
      detail = ctx%last_detail
   end function daskr_status_detail

   impure function daskr_message(s) result(text) bind(C, name='daskr_message')
   !! `daskr_message`.
      type(c_ptr), value :: s
      type(c_ptr) :: text

      type(capi_context), pointer :: ctx

      if (.not. c_associated(s)) then
         text = c_loc(null_handle_message)
         return
      end if
      call c_f_pointer(s, ctx)
      text = c_loc(ctx%message)
   end function daskr_message

   pure function daskr_status_string(code) &
      result(text) bind(C, name='daskr_status_string')
   !! `daskr_status_string`.
      integer(c_int), value :: code
      type(c_ptr) :: text

      integer :: i

      text = c_loc(unknown_name)
      do i = 1, NCODES
         if (CODES(i) == code) then
            text = c_loc(status_names(i))
            return
         end if
      end do
   end function daskr_status_string

end module daskr_capi
