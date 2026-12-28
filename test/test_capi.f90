module capi_support
!! Problems, callbacks and the interfaces of the functions of the C API, for
!! [[test_capi]]. The C functions are called through `bind(C, name='daskr_...')`
!! interfaces, as a C program would, and the C callbacks are `bind(C)` Fortran functions.
!!
!! Three small problems: 1 Robertson (3 equations, index 1), 2 heat-like chain (10
!! equations, tridiagonal), 3 index-1 DAE with 2 equations. The residual counts its calls
!! (`nres`) and can fail on request, to test the return values of the callbacks.

   use iso_c_binding, only: c_double, c_f_pointer, c_funptr, c_int, c_loc, &
      c_null_funptr, c_null_ptr, c_ptr, c_char, c_associated, c_size_t, c_sizeof
   use iso_fortran_env, only: real64
   use daskr, only: base_preconditioner, newton_system
   use api_options, only: BANDED, DENSE, KRYLOV
   use daskr_capi, only: config_c, ilu_options_c, krylov_options_c, newton_system_c, &
      preconditioner_functions_c
   use test_utils, only: neq_of, core_res, core_jac, core_roots
   implicit none
   integer, parameter :: dp = real64

   integer, parameter :: PRECOND_USER = 0
      !! `preconditioner` in [[choices_t]]: `psetup` and `psolve`, or none.
   integer, parameter :: PRECOND_BANDED = 1
   integer, parameter :: PRECOND_ILU = 2

   type :: choices_t
   !! The options of the three structures of the C API, and the choice of the objects that
   !! [[c_initialize]] creates.
      type(config_c) :: config
      type(krylov_options_c) :: krylov
      type(ilu_options_c) :: ilu
         !! `ml` and `mu` are also those of the banded preconditioner.
      integer :: linear_solver = DENSE
      integer :: ml = 0
      integer :: mu = 0
         !! Half-bandwidths of the banded solver.
      integer :: preconditioner = PRECOND_USER
   end type choices_t

   type :: functions_t
   !! The C functions of a problem.
      type(c_funptr) :: res = c_null_funptr
      type(c_funptr) :: jac = c_null_funptr
      type(c_funptr) :: psetup = c_null_funptr
      type(c_funptr) :: psolve = c_null_funptr
      type(c_funptr) :: roots = c_null_funptr
   end type functions_t

   type :: rec_t
   !! What a callback received: the number of calls, the sums of its scalar arguments
   !! (`s`, by position: res `t cj`; psetup `t h cj`; psolve `t cj epslin`; roots `t`),
   !! and of its array arguments, each weighted by the index (`a`: `y ydot savr rwt b`).
   !! The C path and the Fortran path must receive the same, bit by bit.
      integer :: ncalls = 0
      integer :: sum_neq = 0
      integer :: sum_nroots = 0
      real(dp) :: s(3) = 0
      real(dp) :: a(5) = 0
   end type rec_t

   type, extends(base_preconditioner) :: user_preconditioner
   !! Preconditioner of the Fortran run that calls `p_psetup` and `p_psolve`.
   contains
      procedure :: setup => user_preconditioner_setup
      procedure :: solve => user_preconditioner_solve
   end type user_preconditioner

   type :: prob_t
      integer :: id = 1
      integer :: ml = -1
      integer :: mu = -1
         !! Half-bandwidths of the matrix of `jac`; `ml < 0`: dense.
      real(dp), allocatable :: diag(:)
      integer :: nres = 0
      integer :: njac = 0
      integer :: npsetup = 0
      integer :: npsolve = 0
      integer :: res_fail_at = 0
      integer :: res_fail_ierr = 0
      integer :: res_fail_count = 1
      integer :: psetup_fail_at = 0
      integer :: psetup_ierr = 0
      integer :: psolve_fail_at = 0
      integer :: psolve_ierr = 0
      type(rec_t) :: rec_res, rec_psetup, rec_psolve, rec_roots
      ! Reentrant calls, from the third call of `res`
      logical :: reenter = .false.
      type(c_ptr) :: handle = c_null_ptr
      integer :: re_codes(10) = 0
      integer :: re_details(10) = 0
      integer :: re_detail_after = 0
      character(len=200) :: re_message = ''
      logical :: re_done = .false.
   end type prob_t

   interface
      impure function c_abi_version() bind(C, name='daskr_abi_version')
         import :: c_int
         integer(c_int) :: c_abi_version
      end function c_abi_version
      impure function c_create() bind(C, name='daskr_create')
         import :: c_ptr
         type(c_ptr) :: c_create
      end function c_create
      impure subroutine c_destroy(s) bind(C, name='daskr_destroy')
         import :: c_ptr
         type(c_ptr), value :: s
      end subroutine c_destroy
      impure subroutine api_config_defaults(config, size) &
         bind(C, name='daskr_config_defaults')
         import :: c_ptr, c_size_t
         type(c_ptr), value :: config
         integer(c_size_t), value :: size
      end subroutine api_config_defaults
      impure subroutine api_krylov_options_defaults(options, size) &
         bind(C, name='daskr_krylov_options_defaults')
         import :: c_ptr, c_size_t
         type(c_ptr), value :: options
         integer(c_size_t), value :: size
      end subroutine api_krylov_options_defaults
      impure subroutine api_ilu_options_defaults(options, size) &
         bind(C, name='daskr_ilu_options_defaults')
         import :: c_ptr, c_size_t
         type(c_ptr), value :: options
         integer(c_size_t), value :: size
      end subroutine api_ilu_options_defaults
      impure function api_dense_solver(jac) bind(C, name='daskr_dense_solver')
         import :: c_funptr, c_ptr
         type(c_funptr), value :: jac
         type(c_ptr) :: api_dense_solver
      end function api_dense_solver
      impure function api_banded_solver(ml, mu, jac) bind(C, name='daskr_banded_solver')
         import :: c_funptr, c_int, c_ptr
         integer(c_int), value :: ml, mu
         type(c_funptr), value :: jac
         type(c_ptr) :: api_banded_solver
      end function api_banded_solver
      impure function api_krylov_solver(preconditioner, options) &
         bind(C, name='daskr_krylov_solver')
         import :: c_ptr
         type(c_ptr), value :: preconditioner, options
         type(c_ptr) :: api_krylov_solver
      end function api_krylov_solver
      impure subroutine api_linear_solver_destroy(linear_solver) &
         bind(C, name='daskr_linear_solver_destroy')
         import :: c_ptr
         type(c_ptr), value :: linear_solver
      end subroutine api_linear_solver_destroy
      impure function api_user_preconditioner(functions, data) &
         bind(C, name='daskr_user_preconditioner')
         import :: c_ptr
         type(c_ptr), value :: functions, data
         type(c_ptr) :: api_user_preconditioner
      end function api_user_preconditioner
      impure function api_banded_preconditioner(ml, mu) &
         bind(C, name='daskr_banded_preconditioner')
         import :: c_int, c_ptr
         integer(c_int), value :: ml, mu
         type(c_ptr) :: api_banded_preconditioner
      end function api_banded_preconditioner
      impure function api_ilu_preconditioner(options) &
         bind(C, name='daskr_ilu_preconditioner')
         import :: c_ptr
         type(c_ptr), value :: options
         type(c_ptr) :: api_ilu_preconditioner
      end function api_ilu_preconditioner
      impure subroutine api_preconditioner_destroy(preconditioner) &
         bind(C, name='daskr_preconditioner_destroy')
         import :: c_ptr
         type(c_ptr), value :: preconditioner
      end subroutine api_preconditioner_destroy
      impure function api_initialize(s, res, neq, config, roots, nroots, linear_solver, &
                                     data) bind(C, name='daskr_initialize')
         import :: c_funptr, c_int, c_ptr
         type(c_ptr), value :: s
         integer(c_int), value :: neq, nroots
         type(c_funptr), value :: res, roots
         type(c_ptr), value :: linear_solver, data, config
         integer(c_int) :: api_initialize
      end function api_initialize
      impure function c_start(s, t0, y0, ydot0) bind(C, name='daskr_start')
         import :: c_double, c_int, c_ptr
         type(c_ptr), value :: s
         real(c_double), value :: t0
         type(c_ptr), value :: y0, ydot0
         integer(c_int) :: c_start
      end function c_start
      impure function c_correct_initial(s, tout, tstop, y, ydot) &
         bind(C, name='daskr_correct_initial')
         import :: c_double, c_int, c_ptr
         type(c_ptr), value :: s
         real(c_double), value :: tout
         type(c_ptr), value :: tstop, y, ydot
         integer(c_int) :: c_correct_initial
      end function c_correct_initial
      impure function c_solve(s, tout, tstop, t, y, ydot, roots) &
         bind(C, name='daskr_solve')
         import :: c_double, c_int, c_ptr
         type(c_ptr), value :: s
         real(c_double), value :: tout
         type(c_ptr), value :: tstop, t, y, ydot, roots
         integer(c_int) :: c_solve
      end function c_solve
      impure function c_step(s, tout, tstop, t, y, ydot, roots) bind(C, name='daskr_step')
         import :: c_double, c_int, c_ptr
         type(c_ptr), value :: s
         real(c_double), value :: tout
         type(c_ptr), value :: tstop, t, y, ydot, roots
         integer(c_int) :: c_step
      end function c_step
      impure function c_set_max_step(s, hmax) bind(C, name='daskr_set_max_step')
         import :: c_double, c_int, c_ptr
         type(c_ptr), value :: s
         real(c_double), value :: hmax
         integer(c_int) :: c_set_max_step
      end function c_set_max_step
      impure function c_set_max_order(s, max_order) bind(C, name='daskr_set_max_order')
         import :: c_int, c_ptr
         type(c_ptr), value :: s
         integer(c_int), value :: max_order
         integer(c_int) :: c_set_max_order
      end function c_set_max_order
      impure function api_get_statistics(s, stats, size) &
         bind(C, name='daskr_get_statistics')
         import :: c_int, c_ptr, c_size_t
         type(c_ptr), value :: s, stats
         integer(c_size_t), value :: size
         integer(c_int) :: api_get_statistics
      end function api_get_statistics
      impure function c_get_tolerances(s, rtol, atol) bind(C, name='daskr_get_tolerances')
         import :: c_int, c_ptr
         type(c_ptr), value :: s, rtol, atol
         integer(c_int) :: c_get_tolerances
      end function c_get_tolerances
      impure function c_status_detail(s) bind(C, name='daskr_status_detail')
         import :: c_int, c_ptr
         type(c_ptr), value :: s
         integer(c_int) :: c_status_detail
      end function c_status_detail
      impure function c_message(s) bind(C, name='daskr_message')
         import :: c_ptr
         type(c_ptr), value :: s
         type(c_ptr) :: c_message
      end function c_message
      impure function c_status_string(code) bind(C, name='daskr_status_string')
         import :: c_int, c_ptr
         integer(c_int), value :: code
         type(c_ptr) :: c_status_string
      end function c_status_string
   end interface

contains

   impure function c_get_statistics(s, stats) result(code)
   !! With the size of `statistics_c`.
      use daskr_capi, only: statistics_c
      type(c_ptr), intent(in) :: s, stats
      integer(c_int) :: code
      type(statistics_c) :: x
      code = api_get_statistics(s, stats, c_sizeof(x))
   end function c_get_statistics

   impure subroutine c_config_defaults(config)
   !! The default values of all the options.
      type(choices_t), target, intent(out) :: config
      call api_config_defaults(c_loc(config%config), c_sizeof(config%config))
      call api_krylov_options_defaults(c_loc(config%krylov), c_sizeof(config%krylov))
      call api_ilu_options_defaults(c_loc(config%ilu), c_sizeof(config%ilu))
   end subroutine c_config_defaults

   impure function c_initialize(s, neq, nroots, cb, data, config) result(code)
   !! Creates the linear solver that `config` chooses, with the functions of `cb`,
   !! initializes the handle `s`, and releases the linear solver.
      type(c_ptr), intent(in) :: s, data
      integer, intent(in) :: neq, nroots
      type(functions_t), intent(in) :: cb
      type(choices_t), target, intent(in) :: config
      integer(c_int) :: code

      type(preconditioner_functions_c), target :: functions
      type(c_ptr) :: preconditioner, linear_solver

      preconditioner = c_null_ptr
      select case (config%linear_solver)
      case (DENSE)
         linear_solver = c_null_ptr
         if (c_associated(cb%jac)) linear_solver = api_dense_solver(cb%jac)
      case (BANDED)
         linear_solver = api_banded_solver(config%ml, config%mu, cb%jac)
      case default
         select case (config%preconditioner)
         case (PRECOND_BANDED)
            preconditioner = api_banded_preconditioner(config%ilu%ml, config%ilu%mu)
         case (PRECOND_ILU)
            preconditioner = api_ilu_preconditioner(c_loc(config%ilu))
         case default
            if (c_associated(cb%psetup) .or. c_associated(cb%psolve)) then
               functions%size = c_sizeof(functions)
               functions%setup = cb%psetup
               functions%solve = cb%psolve
               preconditioner = api_user_preconditioner(c_loc(functions), data)
            end if
         end select
         linear_solver = api_krylov_solver(preconditioner, c_loc(config%krylov))
         call api_preconditioner_destroy(preconditioner)
      end select
      code = api_initialize(s, cb%res, neq, c_loc(config%config), cb%roots, nroots, &
                            linear_solver, data)
      call api_linear_solver_destroy(linear_solver)
   end function c_initialize

   impure function cstr(p) result(str)
   !! The text of a null-terminated C string.
      type(c_ptr), intent(in) :: p
      character(len=:), allocatable :: str

      character(kind=c_char), pointer :: chars(:)
      integer :: i

      str = ''
      if (.not. c_associated(p)) return
      call c_f_pointer(p, chars, [400])
      do i = 1, 400
         if (chars(i) == achar(0)) exit
         str = str//chars(i)
      end do
   end function cstr

   ! ---- Callbacks, common part

   pure subroutine p_roots(p, neq, t, y, ydot, nroots, rval)
      type(prob_t), intent(inout) :: p
      integer, intent(in) :: neq, nroots
      real(dp), intent(in) :: t, y(*), ydot(*)
      real(dp), intent(out) :: rval(*)
      p%rec_roots%ncalls = p%rec_roots%ncalls + 1
      p%rec_roots%sum_neq = p%rec_roots%sum_neq + neq
      p%rec_roots%sum_nroots = p%rec_roots%sum_nroots + nroots
      p%rec_roots%s(1) = p%rec_roots%s(1) + t
      p%rec_roots%a(1:2) = p%rec_roots%a(1:2) + [wsum(y, neq), wsum(ydot, neq)]
      call core_roots(p%id, y, nroots, rval)
   end subroutine p_roots

   pure function wsum(x, n) result(w)
   !! Checksum of `x(1:n)`, weighted by the index.
      real(dp), intent(in) :: x(*)
      integer, intent(in) :: n
      real(dp) :: w
      integer :: i
      w = 0
      do i = 1, n
         w = w + x(i)*(1.0_dp + 0.37_dp*i)
      end do
   end function wsum

   impure subroutine p_res(p, neq, t, y, ydot, cj, delta, ierr)
      type(prob_t), intent(inout) :: p
      integer, intent(in) :: neq
      real(dp), intent(in) :: t, y(*), ydot(*), cj
      real(dp), intent(out) :: delta(*)
      integer, intent(inout) :: ierr
      p%nres = p%nres + 1
      p%rec_res%ncalls = p%rec_res%ncalls + 1
      p%rec_res%sum_neq = p%rec_res%sum_neq + neq
      p%rec_res%s(1:2) = p%rec_res%s(1:2) + [t, cj]
      p%rec_res%a(1:2) = p%rec_res%a(1:2) + [wsum(y, neq), wsum(ydot, neq)]
      call core_res(p%id, t, y, ydot, delta)
      if (p%res_fail_at > 0) then
         if (p%nres >= p%res_fail_at .and. p%nres < p%res_fail_at + p%res_fail_count) &
            ierr = p%res_fail_ierr
      end if
      if (p%reenter .and. p%nres == 3 .and. .not. p%re_done) call reenter_calls(p)
   end subroutine p_res

   pure subroutine p_jac(p, neq, y, cj, ldpd, pd)
      type(prob_t), intent(inout) :: p
      integer, intent(in) :: neq, ldpd
      real(dp), intent(in) :: y(*), cj
      real(dp), intent(inout) :: pd(*)
      real(dp) :: a(neq, neq)
      integer :: i, j
      p%njac = p%njac + 1
      call core_jac(p%id, y, cj, a)
      if (p%ml < 0) then
         do j = 1, neq
            do i = 1, neq
               pd(i + (j - 1)*ldpd) = a(i, j)
            end do
         end do
      else
         do j = 1, neq
            do i = max(1, j - p%mu), min(neq, j + p%ml)
               pd(i - j + p%ml + p%mu + 1 + (j - 1)*ldpd) = a(i, j)
            end do
         end do
      end if
   end subroutine p_jac

   pure subroutine p_psetup(p, neq, t, y, ydot, savr, rwt, h, cj, ierr)
      type(prob_t), intent(inout) :: p
      integer, intent(in) :: neq
      real(dp), intent(in) :: t, y(*), ydot(*), savr(*), rwt(*), h, cj
      integer, intent(inout) :: ierr
      real(dp) :: a(neq, neq)
      integer :: i
      p%npsetup = p%npsetup + 1
      p%rec_psetup%ncalls = p%rec_psetup%ncalls + 1
      p%rec_psetup%sum_neq = p%rec_psetup%sum_neq + neq
      p%rec_psetup%s = p%rec_psetup%s + [t, h, cj]
      p%rec_psetup%a(1:4) = p%rec_psetup%a(1:4) + [wsum(y, neq), wsum(ydot, neq), &
                                                   wsum(savr, neq), wsum(rwt, neq)]
      if (p%psetup_fail_at > 0 .and. p%npsetup >= p%psetup_fail_at) then
         ierr = p%psetup_ierr
         return
      end if
      call core_jac(p%id, y, cj, a)
      if (.not. allocated(p%diag)) allocate (p%diag(neq))
      do i = 1, neq
         p%diag(i) = 1.0_dp/a(i, i)
      end do
   end subroutine p_psetup

   pure subroutine p_psolve(p, neq, t, y, ydot, savr, rwt, cj, epslin, b, ierr)
      type(prob_t), intent(inout) :: p
      integer, intent(in) :: neq
      real(dp), intent(in) :: t, y(*), ydot(*), savr(*), rwt(*), cj, epslin
      real(dp), intent(inout) :: b(*)
      integer, intent(inout) :: ierr
      p%npsolve = p%npsolve + 1
      p%rec_psolve%ncalls = p%rec_psolve%ncalls + 1
      p%rec_psolve%sum_neq = p%rec_psolve%sum_neq + neq
      p%rec_psolve%s = p%rec_psolve%s + [t, cj, epslin]
      p%rec_psolve%a = p%rec_psolve%a + [wsum(y, neq), wsum(ydot, neq), &
                                         wsum(savr, neq), wsum(rwt, neq), wsum(b, neq)]
      if (p%psolve_fail_at > 0 .and. p%npsolve >= p%psolve_fail_at) then
         ierr = p%psolve_ierr
         return
      end if
      b(1:neq) = b(1:neq)*p%diag
   end subroutine p_psolve

   ! ---- Fortran callbacks

   impure subroutine f_res(neq, t, y, ydot, cj, delta, ierr, data)
      integer, intent(in) :: neq
      real(dp), intent(in) :: t, y(neq), ydot(neq), cj
      real(dp), intent(out) :: delta(neq)
      integer, intent(inout) :: ierr
      type(c_ptr), value :: data
      type(prob_t), pointer :: p
      call c_f_pointer(data, p)
      call p_res(p, neq, t, y, ydot, cj, delta, ierr)
   end subroutine f_res

   impure subroutine f_jac(neq, t, y, ydot, cj, ldpd, pd, ierr, data)
      integer, intent(in) :: neq
      real(dp), intent(in) :: t, y(neq), ydot(neq), cj
      integer, intent(in) :: ldpd
      real(dp), intent(inout) :: pd(ldpd, neq)
      integer, intent(inout) :: ierr
      type(c_ptr), value :: data
      type(prob_t), pointer :: p
      call c_f_pointer(data, p)
      call p_jac(p, neq, y, cj, ldpd, pd)
   end subroutine f_jac

   impure subroutine user_preconditioner_setup(self, system, ierr)
      class(user_preconditioner), intent(inout) :: self
      type(newton_system), intent(inout) :: system
      integer, intent(out) :: ierr
      type(prob_t), pointer :: p
      call c_f_pointer(system%data, p)
      ierr = 0
      call p_psetup(p, system%neq, system%t, system%y, system%ydot, system%residual, &
                    system%weights, system%h, system%cj, ierr)
   end subroutine user_preconditioner_setup

   impure subroutine user_preconditioner_solve(self, system, b, ierr)
      class(user_preconditioner), intent(inout) :: self
      type(newton_system), intent(inout) :: system
      real(dp), intent(inout) :: b(system%neq)
      integer, intent(out) :: ierr
      type(prob_t), pointer :: p
      call c_f_pointer(system%data, p)
      ierr = 0
      call p_psolve(p, system%neq, system%t, system%y, system%ydot, system%residual, &
                    system%weights, system%cj, system%tolerance, b, ierr)
   end subroutine user_preconditioner_solve

   impure subroutine f_roots(neq, t, y, ydot, nroots, rval, ierr, data)
      integer, intent(in) :: neq, nroots
      real(dp), intent(in) :: t, y(neq), ydot(neq)
      real(dp), intent(out) :: rval(nroots)
      integer, intent(inout) :: ierr
      type(c_ptr), value :: data
      type(prob_t), pointer :: p
      call c_f_pointer(data, p)
      call p_roots(p, neq, t, y, ydot, nroots, rval)
   end subroutine f_roots

   ! ---- C callbacks

   impure function c_res(neq, t, y, ydot, cj, delta, data) result(ierr) bind(C)
      integer(c_int), value :: neq
      real(c_double), value :: t
      real(c_double), intent(in) :: y(*), ydot(*)
      real(c_double), value :: cj
      real(c_double), intent(inout) :: delta(*)
      type(c_ptr), value :: data
      integer(c_int) :: ierr
      type(prob_t), pointer :: p
      integer :: ie
      call c_f_pointer(data, p)
      ie = 0
      call p_res(p, int(neq), t, y, ydot, cj, delta, ie)
      ierr = ie
   end function c_res

   impure function c_jac(neq, t, y, ydot, cj, ldpd, pd, data) result(ierr) bind(C)
      integer(c_int), value :: neq
      real(c_double), value :: t
      real(c_double), intent(in) :: y(*), ydot(*)
      real(c_double), value :: cj
      integer(c_int), value :: ldpd
      real(c_double), intent(inout) :: pd(*)
      type(c_ptr), value :: data
      integer(c_int) :: ierr
      type(prob_t), pointer :: p
      call c_f_pointer(data, p)
      call p_jac(p, int(neq), y, cj, int(ldpd), pd)
      ierr = 0
   end function c_jac

   impure function c_psetup(system, memory) result(ierr) bind(C)
      type(newton_system_c), intent(inout) :: system
      type(c_ptr), value :: memory
      integer(c_int) :: ierr
      type(prob_t), pointer :: p
      real(c_double), pointer :: y(:), ydot(:), savr(:), rwt(:)
      integer :: ie
      call c_f_pointer(memory, p)
      call system_arrays(system, y, ydot, savr, rwt)
      ie = 0
      call p_psetup(p, int(system%neq), system%t, y, ydot, savr, rwt, system%h, system%cj, ie)
      ierr = ie
   end function c_psetup

   impure function c_psolve(system, b, memory) result(ierr) bind(C)
      type(newton_system_c), intent(inout) :: system
      real(c_double), intent(inout) :: b(*)
      type(c_ptr), value :: memory
      integer(c_int) :: ierr
      type(prob_t), pointer :: p
      real(c_double), pointer :: y(:), ydot(:), savr(:), rwt(:)
      integer :: ie
      ! (The data of the constructor and those of the problem are the same here)
      call c_f_pointer(system%data, p)
      call system_arrays(system, y, ydot, savr, rwt)
      ie = 0
      if (.not. c_associated(system%data, memory)) ie = -1
      call p_psolve(p, int(system%neq), system%t, y, ydot, savr, rwt, system%cj, &
                    system%tolerance, b, ie)
      ierr = ie
   end function c_psolve

   impure subroutine system_arrays(system, y, ydot, savr, rwt)
      type(newton_system_c), intent(in) :: system
      real(c_double), pointer, intent(out) :: y(:), ydot(:), savr(:), rwt(:)
      call c_f_pointer(system%y, y, [system%neq])
      call c_f_pointer(system%ydot, ydot, [system%neq])
      call c_f_pointer(system%residual, savr, [system%neq])
      call c_f_pointer(system%weights, rwt, [system%neq])
   end subroutine system_arrays

   impure function c_roots(neq, t, y, ydot, nroots, rval, data) result(ierr) bind(C)
      integer(c_int), value :: neq
      real(c_double), value :: t
      real(c_double), intent(in) :: y(*), ydot(*)
      integer(c_int), value :: nroots
      real(c_double), intent(inout) :: rval(*)
      type(c_ptr), value :: data
      integer(c_int) :: ierr
      type(prob_t), pointer :: p
      call c_f_pointer(data, p)
      call p_roots(p, int(neq), t, y, ydot, int(nroots), rval)
      ierr = 0
   end function c_roots

   impure subroutine reenter_calls(p)
   !! Calls every function of the C API on the handle that is running; all must be
   !! refused.
      use daskr_capi, only: statistics_c
      type(prob_t), intent(inout) :: p
      real(dp), target :: t, y(10), ydot(10), tol(10), tstop
      type(statistics_c), target :: st
      type(choices_t), target :: cfg
      type(functions_t), target :: cb
      integer :: k

      p%re_done = .true.
      y = 0
      ydot = 0
      tol = 1
      tstop = 1
      k = 0
      call next(c_solve(p%handle, 1.0_dp, c_null_ptr, c_loc(t), c_loc(y), c_loc(ydot), &
                        c_null_ptr))
      call next(c_step(p%handle, 1.0_dp, c_loc(tstop), c_loc(t), c_loc(y), c_loc(ydot), &
                       c_null_ptr))
      call next(c_start(p%handle, 0.0_dp, c_loc(y), c_loc(ydot)))
      call next(c_initialize(p%handle, 3, 0, cb, c_null_ptr, cfg))
      call next(c_correct_initial(p%handle, 1.0_dp, c_null_ptr, c_null_ptr, c_null_ptr))
      call next(c_set_max_step(p%handle, 1.0_dp))
      call next(c_set_max_order(p%handle, 3))
      call next(c_get_statistics(p%handle, c_loc(st)))
      call next(c_get_tolerances(p%handle, c_loc(tol), c_loc(tol)))
      p%re_detail_after = c_status_detail(p%handle)
      p%re_message = cstr(c_message(p%handle))
      ! Ignored while busy
      call c_destroy(p%handle)
   contains
      impure subroutine next(code)
         integer(c_int), intent(in) :: code
         k = k + 1
         p%re_codes(k) = code
         p%re_details(k) = c_status_detail(p%handle)
      end subroutine next
   end subroutine reenter_calls

end module capi_support

program test_capi
!! The C API against the Fortran API: the functions of `daskr_capi` are called through
!! their C names, as a C program does, and every result (status, reason, text, `t`, `y`,
!! `ydot`, roots, the tolerances and all the statistics) is compared bit by bit with
!! that of a `daskr_solver` used directly, with the same options and the same problem.
!! Then the errors of the C API (reasons 47 and 50 to 52), its texts and its life cycle.

   use iso_c_binding, only: c_associated, c_double, c_funloc, c_int, &
      c_loc, c_null_funptr, c_null_ptr, c_ptr
   use iso_fortran_env, only: int64
   use api_options, only: DASKR_BANDED => BANDED, DASKR_DENSE => DENSE, init, &
      DASKR_KRYLOV => KRYLOV, options_t, procedures_t
   use daskr, only: banded_preconditioner, daskr_solver, daskr_statistics, daskr_status, &
      ilu_options, ilu_preconditioner, DASKR_IC_NONE, &
      DASKR_IC_ALGEBRAIC, DASKR_IC_Y, ILU_METHOD_ILUT, ILU_METHOD_ILUTP, DASKR_SUCCESS, &
      DASKR_STEP_TAKEN, DASKR_TOUT_REACHED, DASKR_TSTOP_REACHED, DASKR_ROOT_FOUND, &
      DASKR_INITIAL_CONDITIONS, DASKR_TOO_MANY_STEPS, DASKR_TOO_MUCH_ACCURACY, &
      DASKR_ZERO_WEIGHT, DASKR_PRECONDITIONER_FAILED, DASKR_ERROR_TEST_FAILED, &
      DASKR_CONVERGENCE_FAILED, DASKR_SINGULAR_MATRIX, &
      DASKR_CONVERGENCE_AND_ERROR_TEST_FAILED, DASKR_CALLBACK_RECOVERABLE, &
      DASKR_CALLBACK_STOP, DASKR_INITIAL_CONDITIONS_FAILED, DASKR_PSOLVE_FAILED, &
      DASKR_KRYLOV_FAILED, DASKR_ILLEGAL_INPUT
   use daskr_capi, only: statistics_c, ABI_VERSION
   use capi_support
   use test_utils, only: check, finish, same_bits, same_array
   implicit none

   logical :: verbose = .false.
      !! `DASKR_VERBOSE=1`: print the status of each call

   type :: case_t
      integer :: id = 1
      integer :: linear = DASKR_DENSE
      integer :: ml = 0, mu = 0, nrt = 0
      logical :: use_jac = .false.
      integer :: precond = 0
         !! 0 none, 1 user `psetup`/`psolve`, 2 banded, 3 ILU
      integer :: pml = 1, pmu = 1
      integer :: ilu_method = ILU_METHOD_ILUT
      logical :: ilu_flags = .true.
      real(dp) :: rtol = 1.0e-6_dp, atol = 1.0e-8_dp
      logical :: vector_tol = .false.
      real(dp) :: hmax = 0, h0 = 0
      integer :: max_order = 5, max_steps = 500
      logical :: nonneg = .false.
      integer, allocatable :: constraints(:)
      integer :: ic = DASKR_IC_NONE
      logical, allocatable :: algebraic(:)
      logical :: excl = .false.
      integer :: maxl = 0, kmp = 0, nrmax = 5
      real(dp) :: epli = 0.05_dp
      integer :: mxnit = 0, mxnj = 0, mxnh = 0
      logical :: line_search = .true.
      real(dp) :: epin = 0, stptol = 0
      real(dp) :: t0 = 0
      real(dp), allocatable :: y0(:), yd0(:)
      real(dp), allocatable :: touts(:)
      logical :: step_mode = .false.
      logical :: do_ic = .false.
      logical :: ic_null_out = .false.
      real(dp) :: tstop = -1
         !! If `>= 0`, `tstop` of every call
      real(dp) :: set_hmax = -1
         !! If `>= 0`, `set_max_step` after the first call
      integer :: set_order = 0
         !! If `> 0`, `set_max_order` after the first call
      integer :: res_fail_at = 0, res_fail_ierr = 0, res_fail_count = 1
      integer :: psetup_fail_at = 0, psetup_ierr = 0
      integer :: psolve_fail_at = 0, psolve_ierr = 0
      logical :: reenter = .false.
      integer :: max_calls = 12
      logical :: neg_bool = .false.
         !! The C booleans that are true are -1, not the usual other values
   end type case_t

   type :: pair_t
   !! The same problem and options, in the C API and in the Fortran API.
      type(case_t) :: c
      integer :: neq = 0
      type(prob_t) :: pf, pc
      type(daskr_solver) :: fs
      type(c_ptr) :: h = c_null_ptr
      real(dp) :: rtol(10) = 0, atol(10) = 0
      integer(c_int) :: icons(10) = 0, ialg(10) = 0
      type(choices_t) :: cc
      type(functions_t) :: cbc
      real(dp) :: yc(10) = -7, ydc(10) = -7, yf(10) = -7, ydf(10) = -7
      real(dp) :: tc = -7, tf = -7
      integer(c_int) :: rc(3) = -9
      integer :: rf(3) = -9
      real(dp) :: tstop = 0
   end type pair_t

   block
      character(len=8) :: v
      call get_environment_variable('DASKR_VERBOSE', v)
      verbose = trim(v) == '1'
   end block
   call test_defaults()
   call test_compare_cases()
   call test_options_errors()
   call test_c_errors()
   call test_reentrant()
   call test_strings()
   call test_life_cycle()
   call test_ntol()
   call test_messages()
   call test_untouched_on_illegal_input()
   call test_restart_counters()
   call test_reinitialize_roots()
   call test_reentrant_correct_initial()

   call finish('test_capi')
   print '(a)', 'test_capi: all passed'

contains

   ! ---------------------------------------------------------------------------------
   ! Defaults of the configuration
   ! ---------------------------------------------------------------------------------

   impure subroutine test_defaults()
      type(choices_t), target :: c
      type(options_t) :: f
      type(ilu_options) :: o

      call c_config_defaults(c)
      call check(c%config%ntol == 0, 'defaults: ntol')
      call check(.not. c_associated(c%config%rtol) .and. .not. c_associated(c%config%atol), &
                 'defaults: rtol, atol are NULL')
      call check(same_bits(c%config%hmax, f%hmax) .and. same_bits(c%config%h0, f%h0), &
                 'defaults: hmax, h0')
      call check(c%config%max_order == f%max_order, 'defaults: max_order')
      call check(c%config%max_steps == f%max_steps, 'defaults: max_steps')
      call check((c%config%nonnegative /= 0) .eqv. f%nonnegative, 'defaults: nonnegative')
      call check(.not. c_associated(c%config%constraints), 'defaults: constraints')
      call check(c%config%initial_conditions == f%initial_conditions, 'defaults: ic')
      call check(.not. c_associated(c%config%algebraic), 'defaults: algebraic')
      call check((c%config%exclude_algebraic /= 0) .eqv. f%exclude_algebraic, 'defaults: excl')
      call check(c%config%initial_max_iterations == f%initial_max_iterations, 'defaults: mxnit')
      call check(c%config%initial_max_jacobians == f%initial_max_jacobians, 'defaults: mxnj')
      call check(c%config%initial_max_h == f%initial_max_h, 'defaults: mxnh')
      call check((c%config%initial_line_search /= 0) .eqv. f%initial_line_search, &
                 'defaults: line search')
      call check(same_bits(c%config%initial_newton_factor, f%initial_newton_factor), &
                 'defaults: epin')
      call check(same_bits(c%config%initial_step_tolerance, f%initial_step_tolerance), &
                 'defaults: stptol')
      call check(c%krylov%max_dimension == f%max_dimension, 'defaults: maxl')
      call check(c%krylov%orthogonalization == f%orthogonalization, &
                 'defaults: kmp')
      call check(c%krylov%max_restarts == f%max_restarts, 'defaults: nrmax')
      call check(same_bits(c%krylov%tolerance, f%tolerance), 'defaults: epli')
      call check(c%ilu%ml == o%ml .and. c%ilu%mu == o%mu, 'defaults: precond_m*')
      call check(c%ilu%method == o%method, 'defaults: ilu_method')
      call check(c%ilu%lenpfac == o%lenpfac .and. c%ilu%lenplufac == o%lenplufac, &
                 'defaults: ilu_len*')
      call check(c%ilu%lfil == o%lfil, 'defaults: ilu_lfil')
      call check((c%ilu%reorder /= 0) .eqv. o%reorder, 'defaults: ilu_reorder')
      call check((c%ilu%row_norm /= 0) .eqv. o%row_norm, 'defaults: ilu_row_norm')
      call check(c%ilu%norm_type == o%norm_type, 'defaults: ilu_norm_type')
      call check((c%ilu%scale_columns /= 0) .eqv. o%scale_columns, 'defaults: ilu_scale')
      call check(same_bits(c%ilu%tolilut, o%tolilut) &
                 .and. same_bits(c%ilu%permtol, o%permtol), &
                 'defaults: ilu tolerances')
      call api_config_defaults(c_null_ptr, 200_c_size_t)
   end subroutine test_defaults

   ! ---------------------------------------------------------------------------------
   ! Pairs
   ! ---------------------------------------------------------------------------------

   impure subroutine same_status(p, tag, cc, fs)
   !! Code, reason and text of the C API against those of the Fortran status.
      type(pair_t), intent(in) :: p
      character(len=*), intent(in) :: tag
      integer, intent(in) :: cc
      type(daskr_status), intent(in) :: fs

      call check(cc == fs%code, tag//': code')
      call check(c_status_detail(p%h) == fs%detail, tag//': detail')
      call check(cstr(c_message(p%h)) == trim(fs%message()), tag//': message')
   end subroutine same_status

   impure subroutine same_state(p, tag, cc, fs, with_y)
   !! Status, `t`, `y`, `ydot`, roots, statistics, tolerances and callback counters.
      type(pair_t), target, intent(inout) :: p
      character(len=*), intent(in) :: tag
      integer, intent(in) :: cc
      type(daskr_status), intent(in) :: fs
      logical, intent(in) :: with_y

      type(statistics_c), target :: sc
      type(daskr_statistics) :: sf
      real(dp), target :: rc(10), ac(10)
      real(dp), allocatable :: rf(:), af(:)
      integer :: n

      n = p%neq
      call same_status(p, tag, cc, fs)
      if (with_y) then
         call check(same_bits(p%tc, p%tf), tag//': t')
         call check(same_array(p%yc(1:n), p%yf(1:n)), tag//': y')
         call check(same_array(p%ydc(1:n), p%ydf(1:n)), tag//': ydot')
         if (p%c%nrt > 0) call check(all(p%rc(1:p%c%nrt) == p%rf(1:p%c%nrt)), &
                                     tag//': roots')
      end if
      if (p%c%ic /= DASKR_IC_NONE .and. .not. with_y) then
         call check(same_array(p%yc(1:n), p%yf(1:n)), tag//': y of the IC')
         call check(same_array(p%ydc(1:n), p%ydf(1:n)), tag//': ydot of the IC')
      end if

      call check(c_get_statistics(p%h, c_loc(sc)) == 0, tag//': get_statistics')
      sf = p%fs%statistics()
      call check(sc%nst == sf%nst .and. sc%nre == sf%nre .and. sc%nje == sf%nje, &
                 tag//': nst nre nje')
      call check(sc%netf == sf%netf .and. sc%ncfn == sf%ncfn .and. sc%ncfl == sf%ncfl, &
                 tag//': netf ncfn ncfl')
      call check(sc%nni == sf%nni .and. sc%nli == sf%nli .and. sc%nps == sf%nps &
                 .and. sc%nrte == sf%nrte, tag//': nni nli nps nrte')
      call check(same_bits(sc%h_last, sf%h_last) .and. same_bits(sc%h_next, sf%h_next) &
                 .and. same_bits(sc%tn, sf%tn), tag//': h_last h_next tn')
      call check(sc%order_last == sf%order_last .and. sc%order_next == sf%order_next, &
                 tag//': orders')
      call check(sc%nre_precond == sf%nre_precond, tag//': nre_precond')

      call p%fs%tolerances(rf, af)
      call check(c_get_tolerances(p%h, c_loc(rc), c_loc(ac)) == 0, tag//': get_tol')
      call check(same_array(rc(1:size(rf)), rf) .and. same_array(ac(1:size(af)), af), &
                 tag//': tolerances')

      call check(p%pc%nres == p%pf%nres, tag//': calls of res')
      call check(p%pc%njac == p%pf%njac, tag//': calls of jac')
      call check(p%pc%npsetup == p%pf%npsetup, tag//': calls of psetup')
      call check(p%pc%npsolve == p%pf%npsolve, tag//': calls of psolve')
      ! The arguments of the callbacks
      call same_rec(p%pc%rec_res, p%pf%rec_res, tag//': arguments of res')
      call same_rec(p%pc%rec_psetup, p%pf%rec_psetup, tag//': arguments of psetup')
      call same_rec(p%pc%rec_psolve, p%pf%rec_psolve, tag//': arguments of psolve')
      call same_rec(p%pc%rec_roots, p%pf%rec_roots, tag//': arguments of roots')
   end subroutine same_state

   impure subroutine same_rec(a, b, msg)
   !! What a callback received in the C path and in the Fortran path, bit by bit.
      type(rec_t), intent(in) :: a, b
      character(len=*), intent(in) :: msg

      call check(a%ncalls == b%ncalls .and. a%sum_neq == b%sum_neq &
                 .and. a%sum_nroots == b%sum_nroots, msg//' (counts, neq, nroots)')
      call check(same_array(a%s, b%s), msg//' (scalars)')
      call check(same_array(a%a, b%a), msg//' (arrays)')
   end subroutine same_rec

   pure integer function bval(c, v)
   !! The C value of a true boolean: `v`, or -1.
      type(case_t), intent(in) :: c
      integer, intent(in) :: v
      bval = merge(-1, v, c%neg_bool)
   end function bval

   impure subroutine setup_pair(p, name, ok)
   !! Initializes and starts both, and compares the statuses. `ok`: the integration can
   !! begin.
      type(pair_t), target, intent(inout) :: p
      character(len=*), intent(in) :: name
      logical, intent(out) :: ok

      type(options_t) :: fc
      type(procedures_t) :: fcb
      type(daskr_status) :: fst
      type(ilu_options) :: io
      integer :: n, i, cst, ntol
      real(dp) :: delta(10)
      type(c_ptr) :: tolp
      character(len=:), allocatable :: tag
      type(case_t), pointer :: c

      ok = .false.
      tag = name//': initialize'
      c => p%c
      block
         n = neq_of(c%id)
         p%neq = n
         if (.not. allocated(c%y0)) then
            select case (c%id)
            case (1)
               c%y0 = [1.0_dp, 0.0_dp, 0.0_dp]
               c%yd0 = [-0.04_dp, 0.04_dp, 0.0_dp]
            case (3)
               c%y0 = [(sin(3.14159265_dp*real(i, dp)/11.0_dp), i=1, 10)]
               c%yd0 = spread(0.0_dp, 1, 10)
               call core_res(3, 0.0_dp, c%y0, c%yd0, delta)
               c%yd0 = -delta(1:10)
            case default
               c%y0 = [1.0_dp, 2.0_dp]
               c%yd0 = [1.0_dp, 0.0_dp]
            end select
         end if
         ntol = 1
         p%rtol = c%rtol
         p%atol = c%atol
         if (c%vector_tol) then
            ntol = n
            do i = 1, n
               p%rtol(i) = c%rtol*(1.0_dp + 0.1_dp*i)
               p%atol(i) = c%atol*(1.0_dp + 0.05_dp*i)
            end do
         end if

         ! Problem data
         p%pf%id = c%id
         p%pc%id = c%id
         if (c%linear == DASKR_BANDED) then
            p%pf%ml = c%ml
            p%pf%mu = c%mu
            p%pc%ml = c%ml
            p%pc%mu = c%mu
         end if
         p%pf%res_fail_at = c%res_fail_at
         p%pf%res_fail_ierr = c%res_fail_ierr
         p%pf%res_fail_count = c%res_fail_count
         p%pf%psetup_fail_at = c%psetup_fail_at
         p%pf%psetup_ierr = c%psetup_ierr
         p%pf%psolve_fail_at = c%psolve_fail_at
         p%pf%psolve_ierr = c%psolve_ierr
         p%pc%res_fail_at = c%res_fail_at
         p%pc%res_fail_ierr = c%res_fail_ierr
         p%pc%res_fail_count = c%res_fail_count
         p%pc%psetup_fail_at = c%psetup_fail_at
         p%pc%psetup_ierr = c%psetup_ierr
         p%pc%psolve_fail_at = c%psolve_fail_at
         p%pc%psolve_ierr = c%psolve_ierr

         ! Fortran side
         fc%rtol = p%rtol(1:ntol)
         fc%atol = p%atol(1:ntol)
         fc%linear_solver = c%linear
         fc%ml = c%ml
         fc%mu = c%mu
         fc%hmax = c%hmax
         fc%h0 = c%h0
         fc%max_order = c%max_order
         fc%max_steps = c%max_steps
         fc%nonnegative = c%nonneg
         if (allocated(c%constraints)) fc%constraints = c%constraints
         fc%initial_conditions = c%ic
         if (allocated(c%algebraic)) fc%algebraic = c%algebraic
         fc%exclude_algebraic = c%excl
         fc%initial_max_iterations = c%mxnit
         fc%initial_max_jacobians = c%mxnj
         fc%initial_max_h = c%mxnh
         fc%initial_line_search = c%line_search
         fc%initial_newton_factor = c%epin
         fc%initial_step_tolerance = c%stptol
         fc%max_dimension = c%maxl
         fc%orthogonalization = c%kmp
         fc%max_restarts = c%nrmax
         fc%tolerance = c%epli
         fcb%res => f_res
         if (c%use_jac) fcb%jac => f_jac
         if (c%nrt > 0) fcb%roots => f_roots
         fcb%data = c_loc(p%pf)

         ! C side
         call c_config_defaults(p%cc)
         p%cc%config%ntol = ntol
         p%cc%config%rtol = c_loc(p%rtol)
         p%cc%config%atol = c_loc(p%atol)
         p%cc%linear_solver = c%linear
         p%cc%ml = c%ml
         p%cc%mu = c%mu
         p%cc%config%hmax = c%hmax
         p%cc%config%h0 = c%h0
         p%cc%config%max_order = c%max_order
         p%cc%config%max_steps = c%max_steps
         p%cc%config%nonnegative = merge(bval(c, 7), 0, c%nonneg)
         if (allocated(c%constraints)) then
            p%icons(1:n) = c%constraints
            p%cc%config%constraints = c_loc(p%icons)
         end if
         p%cc%config%initial_conditions = c%ic
         if (allocated(c%algebraic)) then
            p%ialg(1:n) = merge(bval(c, 5), 0, c%algebraic)
            p%cc%config%algebraic = c_loc(p%ialg)
         end if
         p%cc%config%exclude_algebraic = merge(bval(c, 3), 0, c%excl)
         p%cc%config%initial_max_iterations = c%mxnit
         p%cc%config%initial_max_jacobians = c%mxnj
         p%cc%config%initial_max_h = c%mxnh
         p%cc%config%initial_line_search = merge(bval(c, 9), 0, c%line_search)
         p%cc%config%initial_newton_factor = c%epin
         p%cc%config%initial_step_tolerance = c%stptol
         p%cc%krylov%max_dimension = c%maxl
         p%cc%krylov%orthogonalization = c%kmp
         p%cc%krylov%max_restarts = c%nrmax
         p%cc%krylov%tolerance = c%epli
         p%cbc%res = c_funloc(c_res)
         if (c%use_jac) p%cbc%jac = c_funloc(c_jac)
         if (c%precond == 1) then
            p%cbc%psetup = c_funloc(c_psetup)
            p%cbc%psolve = c_funloc(c_psolve)
         end if
         if (c%nrt > 0) p%cbc%roots = c_funloc(c_roots)

         ! Built-in preconditioners
         io%ml = c%pml
         io%mu = c%pmu
         io%lenpfac = 4
         io%lenplufac = 4
         io%method = c%ilu_method
         io%lfil = 3
         io%tolilut = 1.0e-3_dp
         p%cc%ilu%ml = c%pml
         p%cc%ilu%mu = c%pmu
         p%cc%ilu%method = c%ilu_method
         p%cc%ilu%lenpfac = 4
         p%cc%ilu%lenplufac = 4
         p%cc%ilu%lfil = 3
         p%cc%ilu%tolilut = 1.0e-3_dp
         if (c%ilu_method == ILU_METHOD_ILUTP) then
            io%permtol = 0.05_dp
            p%cc%ilu%permtol = 0.05_dp
         end if
         if (c%ilu_flags) then
            io%reorder = .true.
            io%row_norm = .true.
            io%norm_type = 2
            io%scale_columns = .true.
            p%cc%ilu%reorder = bval(c, 6)
            p%cc%ilu%row_norm = bval(c, 2)
            p%cc%ilu%norm_type = 2
            p%cc%ilu%scale_columns = bval(c, 4)
         end if
         if (c%precond == 2) then
            p%cc%preconditioner = PRECOND_BANDED
         else if (c%precond == 3) then
            p%cc%preconditioner = PRECOND_ILU
         end if
         select case (c%precond)
         case (1)
            allocate (user_preconditioner :: fcb%preconditioner)
         case (2)
            fcb%preconditioner = banded_preconditioner(c%pml, c%pmu)
         case (3)
            fcb%preconditioner = ilu_preconditioner(io)
         end select
         fst = init(p%fs, fcb, n, fc, nroots=c%nrt)

         p%pc%reenter = c%reenter
         p%h = c_create()
         call check(c_associated(p%h), tag//': create')
         p%pc%handle = p%h
         cst = c_initialize(p%h, n, c%nrt, p%cbc, c_loc(p%pc), p%cc)
         call same_status(p, tag, cst, fst)
         if (fst%code /= 0) return

         tag = name//': start'
         fst = p%fs%start(c%t0, c%y0, c%yd0)
         p%yc(1:n) = c%y0
         p%ydc(1:n) = c%yd0
         cst = c_start(p%h, c%t0, c_loc(p%yc), c_loc(p%ydc))
         p%yc = -7
         p%ydc = -7
         tolp = c_null_ptr
         call same_status(p, tag, cst, fst)
         ok = fst%code == 0
      end block
   end subroutine setup_pair

   impure function pair_solve(p, tag, tout, step) result(code)
   !! One call of `solve` or `step` in both, with the comparison; returns the code.
      type(pair_t), target, intent(inout) :: p
      character(len=*), intent(in) :: tag
      real(dp), intent(in) :: tout
      logical, intent(in) :: step
      integer :: code

      type(daskr_status) :: fst
      integer :: n, cst
      real(dp), target :: ts

      n = p%neq
      p%tc = -7
      p%tf = -7
      p%yc = -7
      p%ydc = -7
      p%yf = -7
      p%ydf = -7
      p%rc = -9
      p%rf = -9
      ts = p%c%tstop
      if (p%c%tstop >= 0) then
         if (step) then
            fst = p%fs%step(tout, p%tf, p%yf(1:n), p%ydf(1:n), tstop=ts, &
                            roots=p%rf(1:p%c%nrt))
            cst = c_step(p%h, tout, c_loc(ts), c_loc(p%tc), c_loc(p%yc), c_loc(p%ydc), &
                         c_loc(p%rc))
         else
            fst = p%fs%solve(tout, p%tf, p%yf(1:n), p%ydf(1:n), tstop=ts, &
                             roots=p%rf(1:p%c%nrt))
            cst = c_solve(p%h, tout, c_loc(ts), c_loc(p%tc), c_loc(p%yc), c_loc(p%ydc), &
                          c_loc(p%rc))
         end if
      else
         if (step) then
            fst = p%fs%step(tout, p%tf, p%yf(1:n), p%ydf(1:n), roots=p%rf(1:p%c%nrt))
            cst = c_step(p%h, tout, c_null_ptr, c_loc(p%tc), c_loc(p%yc), c_loc(p%ydc), &
                         c_loc(p%rc))
         else
            fst = p%fs%solve(tout, p%tf, p%yf(1:n), p%ydf(1:n), roots=p%rf(1:p%c%nrt))
            cst = c_solve(p%h, tout, c_null_ptr, c_loc(p%tc), c_loc(p%yc), c_loc(p%ydc), &
                          c_loc(p%rc))
         end if
      end if
      code = fst%code
      if (verbose) print '(2a,i0,a,i0,a,es10.3)', tag, ' code=', code, ' detail=', &
         fst%detail, ' t=', p%tf
      call same_state(p, tag, cst, fst, fst%code /= DASKR_ILLEGAL_INPUT)
   end function pair_solve

   impure subroutine run_case(c, name)
   !! The whole case, in both APIs.
      type(case_t), intent(in) :: c
      character(len=*), intent(in) :: name

      type(pair_t), pointer :: p
      logical :: ok
      integer :: i, k, code, cst, n, ncalls
      type(daskr_status) :: fst
      real(dp), target :: ts
      character(len=:), allocatable :: tag

      allocate (p)
      p%c = c
      call setup_pair(p, name, ok)
      if (ok) then
         n = p%neq
         ncalls = 0
         if (c%do_ic) then
            tag = name//': correct_initial'
            ts = c%tstop
            p%yc = -7
            p%ydc = -7
            p%yf = -7
            p%ydf = -7
            if (c%ic_null_out) then
               if (c%tstop >= 0) then
                  fst = p%fs%correct_initial(c%touts(1), tstop=ts)
                  cst = c_correct_initial(p%h, c%touts(1), c_loc(ts), c_null_ptr, &
                                          c_null_ptr)
               else
                  fst = p%fs%correct_initial(c%touts(1))
                  cst = c_correct_initial(p%h, c%touts(1), c_null_ptr, c_null_ptr, &
                                          c_null_ptr)
               end if
            else if (c%tstop >= 0) then
               fst = p%fs%correct_initial(c%touts(1), p%yf(1:n), p%ydf(1:n), tstop=ts)
               cst = c_correct_initial(p%h, c%touts(1), c_loc(ts), c_loc(p%yc), &
                                       c_loc(p%ydc))
            else
               fst = p%fs%correct_initial(c%touts(1), p%yf(1:n), p%ydf(1:n))
               cst = c_correct_initial(p%h, c%touts(1), c_null_ptr, c_loc(p%yc), &
                                       c_loc(p%ydc))
            end if
            if (verbose) print '(2a,i0,a,i0)', tag, ' code=', fst%code, &
               ' detail=', fst%detail
            call same_state(p, tag, cst, fst, .false.)
            if (fst%code < 0) ok = .false.
         end if
      end if
      if (ok) then
         outer: do i = 1, size(c%touts)
            do k = 1, c%max_calls
               tag = name//': call'
               if (c%step_mode) then
                  code = pair_solve(p, tag, c%touts(i), .true.)
                  ncalls = ncalls + 1
                  if (code == DASKR_STEP_TAKEN .and. k < c%max_calls) cycle
               else
                  code = pair_solve(p, tag, c%touts(i), .false.)
                  ncalls = ncalls + 1
               end if
               if (ncalls == 1) call after_first(p, name)
               if (code == DASKR_ROOT_FOUND .or. code == DASKR_TOO_MANY_STEPS &
                   .or. code == DASKR_TOO_MUCH_ACCURACY) cycle
               exit
            end do
            if (code < 0 .or. code == DASKR_TSTOP_REACHED) exit outer
         end do outer
      end if
      if (c%reenter) then
         call check(p%pc%re_done, name//': the reentrant calls were made')
      end if
      call c_destroy(p%h)
      deallocate (p)
   end subroutine run_case

   impure subroutine after_first(p, name)
   !! `set_max_step` and `set_max_order` after the first call, if the case asks for it.
      type(pair_t), intent(inout) :: p
      character(len=*), intent(in) :: name

      type(daskr_status) :: fst
      integer :: cst

      if (p%c%set_hmax >= 0) then
         fst = p%fs%set_max_step(p%c%set_hmax)
         cst = c_set_max_step(p%h, p%c%set_hmax)
         call same_status(p, name//': set_max_step', cst, fst)
      end if
      if (p%c%set_order > 0) then
         fst = p%fs%set_max_order(p%c%set_order)
         cst = c_set_max_order(p%h, p%c%set_order)
         call same_status(p, name//': set_max_order', cst, fst)
      end if
   end subroutine after_first

   pure function new_case(id) result(c)
      integer, intent(in) :: id
      type(case_t) :: c

      c%id = id
      select case (id)
      case (1)
         c%touts = [0.4_dp, 4.0_dp, 40.0_dp]
      case (3)
         c%touts = [0.01_dp, 0.1_dp, 0.5_dp]
         c%linear = DASKR_BANDED
         c%ml = 1
         c%mu = 1
      case default
         c%touts = [0.5_dp, 2.0_dp]
      end select
   end function new_case

   ! ---------------------------------------------------------------------------------
   ! Comparison with the Fortran API
   ! ---------------------------------------------------------------------------------

   impure subroutine test_compare_cases()
      type(case_t) :: c

      ! Direct methods
      c = new_case(1)
      call run_case(c, 'robertson dense')
      c%use_jac = .true.
      call run_case(c, 'robertson dense jac')
      c%vector_tol = .true.
      call run_case(c, 'robertson vector tolerances')

      c = new_case(3)
      c%use_jac = .true.
      call run_case(c, 'heat banded jac')
      c%use_jac = .false.
      call run_case(c, 'heat banded')
      c%linear = DASKR_DENSE
      call run_case(c, 'heat dense')
      c%linear = DASKR_BANDED
      c%ml = 2
      c%mu = 3
      c%use_jac = .true.
      call run_case(c, 'heat banded 2 3 jac')

      ! Krylov
      c = new_case(3)
      c%linear = DASKR_KRYLOV
      call run_case(c, 'heat krylov')
      c%maxl = 6
      c%kmp = 4
      c%nrmax = 2
      c%epli = 0.1_dp
      call run_case(c, 'heat krylov options')
      ! Restarts and orthogonalization: small subspaces, so that they are used
      c%maxl = 2
      c%kmp = 1
      c%nrmax = 0
      c%epli = 0.05_dp
      call run_case(c, 'heat krylov maxl 2 kmp 1 no restarts')
      c%nrmax = 1
      call run_case(c, 'heat krylov maxl 2 kmp 1 one restart')
      c%nrmax = 8
      call run_case(c, 'heat krylov maxl 2 kmp 1 eight restarts')
      c%maxl = 1
      c%kmp = 1
      c%max_calls = 60
      c%nrmax = 0
      call run_case(c, 'heat krylov maxl 1 no restarts')
      c%nrmax = 1
      call run_case(c, 'heat krylov maxl 1 one restart')
      c%nrmax = 3
      call run_case(c, 'heat krylov maxl 1 three restarts')
      c%max_calls = 12
      c%maxl = 4
      c%kmp = 2
      c%nrmax = 3
      call run_case(c, 'heat krylov maxl 4 kmp 2 three restarts')
      c%kmp = 4
      call run_case(c, 'heat krylov maxl 4 kmp 4 three restarts')
      c = new_case(3)
      c%linear = DASKR_KRYLOV
      c%precond = 1
      call run_case(c, 'heat krylov user preconditioner')
      c%precond = 2
      call run_case(c, 'heat krylov banded preconditioner')
      c%pml = 2
      c%pmu = 0
      call run_case(c, 'heat krylov banded preconditioner 2 0')
      c%precond = 3
      c%pml = 1
      c%pmu = 1
      call run_case(c, 'heat krylov ilu')
      c%neg_bool = .true.
      call run_case(c, 'heat krylov ilu, booleans -1')
      c%neg_bool = .false.
      c%ilu_method = ILU_METHOD_ILUTP
      call run_case(c, 'heat krylov ilutp')
      c%ilu_flags = .false.
      call run_case(c, 'heat krylov ilutp without flags')
      c%ilu_method = ILU_METHOD_ILUT
      call run_case(c, 'heat krylov ilut without flags')

      ! A start at t0 /= 0
      c = new_case(1)
      c%t0 = 1.5_dp
      c%touts = [2.0_dp, 10.0_dp, 100.0_dp]
      call run_case(c, 'robertson t0 = 1.5')
      c%nrt = 2
      call run_case(c, 'robertson t0 = 1.5, roots')
      c%nrt = 0
      c%tstop = 3.0_dp
      c%step_mode = .true.
      c%max_calls = 3000
      c%touts = [2.0_dp, 3.0_dp]
      call run_case(c, 'robertson t0 = 1.5, tstop, step mode')
      c = new_case(1)
      c%t0 = -0.3_dp
      c%touts = [0.4_dp, 4.0_dp]
      call run_case(c, 'robertson t0 = -0.3')
      c = new_case(3)
      c%t0 = 0.02_dp
      c%touts = [0.05_dp, 0.3_dp]
      c%linear = DASKR_KRYLOV
      c%precond = 1
      call run_case(c, 'heat krylov user preconditioner, t0 = 0.02')
      c = new_case(1)
      c%t0 = 1.5_dp
      c%touts = [2.0_dp, 10.0_dp]
      c%y0 = [1.0_dp, 0.0_dp, 0.0_dp]
      c%yd0 = [0.0_dp, 0.0_dp, 0.0_dp]
      c%ic = DASKR_IC_ALGEBRAIC
      c%algebraic = [.false., .false., .true.]
      c%do_ic = .true.
      call run_case(c, 'robertson ic algebraic, t0 = 1.5')

      ! Roots
      c = new_case(1)
      c%nrt = 2
      call run_case(c, 'robertson roots')
      c%use_jac = .true.
      c%step_mode = .true.
      c%max_calls = 3000
      call run_case(c, 'robertson roots step mode')
      c = new_case(3)
      c%nrt = 2
      c%touts = [0.05_dp, 0.3_dp]
      c%linear = DASKR_KRYLOV
      c%precond = 2
      call run_case(c, 'heat roots krylov banded')

      ! tstop
      c = new_case(1)
      c%tstop = 1.5_dp
      c%touts = [1.0_dp, 1.5_dp]
      call run_case(c, 'robertson tstop')
      c%step_mode = .true.
      c%max_calls = 3000
      call run_case(c, 'robertson tstop step mode')
      c%step_mode = .false.
      c%tstop = 0.5_dp
      c%touts = [1.0_dp]
      call run_case(c, 'robertson tstop behind tout')

      ! Consistent initial values
      c = new_case(1)
      c%y0 = [1.0_dp, 0.0_dp, 0.0_dp]
      c%yd0 = [0.0_dp, 0.0_dp, 0.0_dp]
      c%ic = DASKR_IC_ALGEBRAIC
      c%algebraic = [.false., .false., .true.]
      c%do_ic = .true.
      call run_case(c, 'robertson ic algebraic')
      c%neg_bool = .true.
      call run_case(c, 'robertson ic algebraic, booleans -1')
      c%neg_bool = .false.
      c%ic_null_out = .true.
      call run_case(c, 'robertson ic algebraic, NULL outputs')
      c%tstop = 100.0_dp
      c%ic_null_out = .false.
      call run_case(c, 'robertson ic algebraic, tstop')
      ! tstop limits the first step of the calculation
      c%h0 = 0.5_dp
      c%tstop = 0.4_dp
      c%touts = [0.4_dp]
      call run_case(c, 'robertson ic algebraic, tstop limits h0')
      c%tstop = -1
      call run_case(c, 'robertson ic algebraic, large h0')
      c%h0 = 0
      c%touts = [0.4_dp, 4.0_dp, 40.0_dp]
      c%tstop = 100.0_dp
      c%tstop = -1
      c%mxnit = 8
      c%mxnj = 4
      c%mxnh = 6
      c%line_search = .false.
      c%epin = 0.02_dp
      c%stptol = 1.0e-9_dp
      call run_case(c, 'robertson ic controls')
      c%do_ic = .false.
      call run_case(c, 'robertson ic in the first call')
      ! A start far from the solution: the line search makes a difference
      c%line_search = .true.
      c%y0 = [1.0e3_dp, 1.0_dp, 1.0e-3_dp]
      c%yd0 = [0.0_dp, 0.0_dp, 0.0_dp]
      c%do_ic = .true.
      call run_case(c, 'robertson ic from far away, with line search')
      c%neg_bool = .true.
      call run_case(c, 'robertson ic from far away, with line search, booleans -1')
      c%neg_bool = .false.
      c%line_search = .false.
      call run_case(c, 'robertson ic from far away, without line search')
      c%line_search = .true.
      c%y0 = [1.0_dp, 1.0e-2_dp, 1.0e4_dp]
      call run_case(c, 'robertson ic from far away 2, with line search')
      c%y0 = [1.0_dp, 0.0_dp, 0.0_dp]
      c%yd0 = [0.0_dp, 0.0_dp, 0.0_dp]
      c%do_ic = .false.
      c%excl = .true.
      c%ic = DASKR_IC_NONE
      c%y0 = [1.0_dp, 0.0_dp, 0.0_dp]
      c%yd0 = [-0.04_dp, 0.04_dp, 0.0_dp]
      call run_case(c, 'robertson exclude algebraic')
      c%neg_bool = .true.
      call run_case(c, 'robertson exclude algebraic, booleans -1')
      c%neg_bool = .false.

      c = new_case(4)
      c%y0 = [1.2_dp, 2.0_dp]
      c%yd0 = [1.0_dp, 0.0_dp]
      c%ic = DASKR_IC_Y
      c%do_ic = .true.
      call run_case(c, 'dae ic y')
      c%do_ic = .false.
      call run_case(c, 'dae ic y, first call')
      c%y0 = [1.0_dp, 5.0_dp]
      c%do_ic = .true.
      call run_case(c, 'dae ic y, inconsistent y')

      ! Constraints
      c = new_case(1)
      c%constraints = [1, 1, 1]
      call run_case(c, 'robertson constraints')
      c%constraints = [0, 2, -1]
      call run_case(c, 'robertson constraint violated at the start')
      c%constraints = [0, 0, 0]
      c%nonneg = .true.
      call run_case(c, 'robertson nonnegative')
      c%neg_bool = .true.
      call run_case(c, 'robertson nonnegative, booleans -1')
      c%neg_bool = .false.
      ! The initial y violates the constraint only if nonnegative is true
      c%y0 = [1.0_dp, -1.0e-3_dp, 1.0e-3_dp]
      c%yd0 = [-0.04_dp, 0.04_dp, 0.0_dp]
      call run_case(c, 'robertson nonnegative violated at the start')
      c%neg_bool = .true.
      call run_case(c, 'robertson nonnegative violated at the start, booleans -1')
      c%neg_bool = .false.
      c%nonneg = .false.
      call run_case(c, 'robertson negative y0, not constrained')

      ! set_max_step, set_max_order, h0, hmax, max_order
      c = new_case(1)
      c%set_hmax = 0.05_dp
      c%set_order = 5
      call run_case(c, 'robertson set_max_step, set_max_order')
      c%set_hmax = 0
      c%set_order = 2
      call run_case(c, 'robertson set_max_order 2')
      c%set_order = 7
      c%set_hmax = -1
      call run_case(c, 'robertson set_max_order 7')
      c%set_order = 0
      c%set_hmax = 1.0e-3_dp
      c%hmax = 0.5_dp
      c%h0 = 1.0e-6_dp
      c%max_order = 3
      call run_case(c, 'robertson hmax h0 max_order')
      c%set_hmax = -1
      c%max_order = 2
      c%set_order = 3
      call run_case(c, 'robertson set_max_order above initialize')

      ! Too many steps, too much accuracy
      c = new_case(1)
      c%max_steps = 7
      c%max_calls = 100
      call run_case(c, 'robertson too many steps')
      c = new_case(1)
      c%rtol = 1.0e-15_dp
      c%atol = 1.0e-18_dp
      c%touts = [1.0_dp, 10.0_dp]
      call run_case(c, 'robertson too much accuracy')
      c%vector_tol = .true.
      call run_case(c, 'robertson too much accuracy, vector tolerances')
      c = new_case(1)
      c%rtol = 1.0e-3_dp
      c%atol = 0
      call run_case(c, 'robertson zero atol')

      ! Callbacks that return a nonzero value
      c = new_case(1)
      c%res_fail_at = 40
      c%res_fail_ierr = 1
      call run_case(c, 'res returns 1 once')
      c%res_fail_count = 3
      call run_case(c, 'res returns 1 three times')
      c%res_fail_count = 100000
      call run_case(c, 'res returns 1 always')
      c%res_fail_ierr = -1
      c%res_fail_count = 1
      call run_case(c, 'res returns -1')
      c%res_fail_at = 2
      call run_case(c, 'res returns -1 at the beginning')
      c = new_case(3)
      c%linear = DASKR_KRYLOV
      c%precond = 1
      c%psetup_fail_at = 2
      c%psetup_ierr = 1
      call run_case(c, 'psetup returns 1')
      c%psetup_ierr = -1
      call run_case(c, 'psetup returns -1')
      c%psetup_fail_at = 0
      c%psolve_fail_at = 5
      c%psolve_ierr = -1
      call run_case(c, 'psolve returns -1')
      c%psolve_ierr = 1
      call run_case(c, 'psolve returns 1')
      c = new_case(3)
      c%linear = DASKR_KRYLOV
      c%precond = 2
      c%res_fail_at = 30
      c%res_fail_ierr = 1
      call run_case(c, 'res returns 1 in the banded preconditioner')
      c%res_fail_ierr = -1
      call run_case(c, 'res returns -1 in the banded preconditioner')
      c%precond = 3
      call run_case(c, 'res returns -1 in the ilu preconditioner')
      c%res_fail_ierr = 1
      call run_case(c, 'res returns 1 in the ilu preconditioner')

      ! Illegal input, with the same reasons as the Fortran API
      c = new_case(1)
      c%max_order = 6
      call run_case(c, 'illegal max_order')
      c = new_case(1)
      c%touts = [0.0_dp]
      call run_case(c, 'illegal tout equal to t')
      c = new_case(1)
      c%hmax = -1
      call run_case(c, 'illegal hmax')
      c = new_case(1)
      c%constraints = [3, 0, 0]
      call run_case(c, 'illegal constraints')
      c = new_case(1)
      c%ic = DASKR_IC_ALGEBRAIC
      call run_case(c, 'illegal algebraic')
      c = new_case(3)
      c%ml = 10
      call run_case(c, 'illegal ml')
      c = new_case(3)
      c%linear = DASKR_KRYLOV
      c%maxl = 11
      call run_case(c, 'illegal krylov_max_dimension')
      c%maxl = 0
      c%epli = 1.5_dp
      call run_case(c, 'illegal krylov_tolerance')
      c = new_case(1)
      c%rtol = -1.0_dp
      call run_case(c, 'illegal rtol')
      c = new_case(1)
      c%rtol = 0
      c%atol = 0
      call run_case(c, 'illegal zero tolerances')
   end subroutine test_compare_cases

   ! ---------------------------------------------------------------------------------
   ! The options that only the C API has, and the errors
   ! ---------------------------------------------------------------------------------

   impure subroutine init_c(h, cc, cbc, pc, rtol, atol, neq, nroots, code)
   !! A C-API handle for the heat problem, with the configuration `cc`.
      type(c_ptr), intent(in) :: h
      type(choices_t), target, intent(inout) :: cc
      type(functions_t), target, intent(in) :: cbc
      type(prob_t), target, intent(inout) :: pc
      real(dp), target, intent(in) :: rtol(:), atol(:)
      integer, intent(in) :: neq, nroots
      integer, intent(out) :: code

      cc%config%ntol = 1
      cc%config%rtol = c_loc(rtol)
      cc%config%atol = c_loc(atol)
      code = c_initialize(h, neq, nroots, cbc, c_loc(pc), cc)
   end subroutine init_c

   impure subroutine expect(h, code, want_code, want_detail, text, msg)
   !! The code, the reason and a part of the message.
      type(c_ptr), intent(in) :: h
      integer, intent(in) :: code, want_code, want_detail
      character(len=*), intent(in) :: text, msg

      call check(code == want_code, msg//': code')
      call check(c_status_detail(h) == want_detail, msg//': detail')
      if (len(text) > 0) then
         call check(index(cstr(c_message(h)), text) > 0, &
                    msg//': message "'//cstr(c_message(h))//'" has no "'//text//'"')
      end if
   end subroutine expect

   impure subroutine test_options_errors()
      type(c_ptr) :: h
      type(choices_t), target :: cc
      type(functions_t), target :: cb
      type(prob_t), target :: pc
      real(dp), target :: rtol(3), atol(3)
      integer(c_int), target :: algebraic(3)
      integer :: code

      rtol = 1.0e-6_dp
      atol = 1.0e-8_dp
      pc%id = 3
      h = c_create()
      cb%res = c_funloc(c_res)
      call c_config_defaults(cc)

      ! Null pointers
      cc%config%ntol = 1
      cc%config%rtol = c_loc(rtol)
      cc%config%atol = c_loc(atol)
      code = api_initialize(h, cb%res, 10, c_null_ptr, c_null_funptr, 0, &
                            c_null_ptr, c_loc(pc))
      call expect(h, code, DASKR_ILLEGAL_INPUT, 51, &
         'config', 'initialize: config is NULL')
      cc%config%rtol = c_null_ptr
      code = c_initialize(h, 10, 0, cb, c_loc(pc), cc)
      call expect(h, code, DASKR_ILLEGAL_INPUT, 51, 'rtol', 'initialize: rtol is NULL')
      cc%config%rtol = c_loc(rtol)
      cc%config%atol = c_null_ptr
      code = c_initialize(h, 10, 0, cb, c_loc(pc), cc)
      call expect(h, code, DASKR_ILLEGAL_INPUT, 51, 'atol', 'initialize: atol is NULL')
      cc%config%atol = c_loc(atol)
      cb%res = c_null_funptr
      code = c_initialize(h, 10, 0, cb, c_loc(pc), cc)
      call expect(h, code, DASKR_ILLEGAL_INPUT, 42, '', 'initialize: res is NULL')
      cb%res = c_funloc(c_res)

      ! The reasons of the Fortran API
      code = c_initialize(h, 0, 0, cb, c_loc(pc), cc)
      call expect(h, code, DASKR_ILLEGAL_INPUT, 2, 'neq', 'initialize: neq = 0')
      cc%config%rtol = c_null_ptr
      code = c_initialize(h, -3, 0, cb, c_loc(pc), cc)
      call expect(h, code, DASKR_ILLEGAL_INPUT, 2, &
         'neq', 'initialize: neq < 0, rtol NULL')
      cc%config%rtol = c_loc(rtol)
      code = c_initialize(h, 10, -1, cb, c_loc(pc), cc)
      call expect(h, code, DASKR_ILLEGAL_INPUT, 30, '', 'initialize: nroots < 0')
      code = c_initialize(h, 10, 2, cb, c_loc(pc), cc)
      call expect(h, code, DASKR_ILLEGAL_INPUT, 42, '', 'initialize: no roots callback')
      cc%config%ntol = 2
      code = c_initialize(h, 10, 0, cb, c_loc(pc), cc)
      call expect(h, code, DASKR_ILLEGAL_INPUT, 43, '', 'initialize: ntol = 2')
      cc%config%ntol = 0
      code = c_initialize(h, 10, 0, cb, c_loc(pc), cc)
      call expect(h, code, DASKR_ILLEGAL_INPUT, 43, '', 'initialize: ntol = 0')
      cc%config%ntol = 1
      cc%config%initial_conditions = DASKR_IC_ALGEBRAIC
      code = c_initialize(h, 10, 0, cb, c_loc(pc), cc)
      call expect(h, code, DASKR_ILLEGAL_INPUT, 24, '', 'initialize: algebraic is NULL')
      cc%config%algebraic = c_loc(algebraic)
      algebraic = [0, 0, 1]
      cc%config%ntol = 1
      cc%config%initial_conditions = 5
      code = c_initialize(h, 3, 0, cb, c_loc(pc), cc)
      call expect(h, code, DASKR_ILLEGAL_INPUT, 44, '', 'initialize: illegal ic option')
      cc%config%initial_conditions = DASKR_IC_ALGEBRAIC
      pc%id = 1
      code = c_initialize(h, 3, 0, cb, c_loc(pc), cc)
      call expect(h, code, 0, 0, 'success', 'initialize: algebraic')
      ! After a failure, the handle is not initialized
      cc%config%ntol = 7
      code = c_initialize(h, 3, 0, cb, c_loc(pc), cc)
      call expect(h, code, DASKR_ILLEGAL_INPUT, 43, '', 'initialize: ntol = 7')
      code = c_solve(h, 1.0_dp, c_null_ptr, c_loc(rtol), c_loc(rtol), c_loc(rtol), &
                     c_null_ptr)
      call expect(h, code, DASKR_ILLEGAL_INPUT, 40, '', 'solve after a failed initialize')
      call c_destroy(h)

      call test_preconditioner_options()
   end subroutine test_options_errors

   impure subroutine test_preconditioner_options()
      type(c_ptr) :: h
      type(choices_t), target :: cc
      type(functions_t), target :: cb
      type(prob_t), target :: pc
      real(dp), target :: rtol(1), atol(1)
      integer :: code

      rtol = 1.0e-6_dp
      atol = 1.0e-8_dp
      pc%id = 3
      h = c_create()
      cb%res = c_funloc(c_res)
      call c_config_defaults(cc)
      cc%linear_solver = DASKR_KRYLOV

      ! `psolve` is required
      cb%psetup = c_funloc(c_psetup)
      call init_c(h, cc, cb, pc, rtol, atol, 10, 0, code)
      call expect(h, code, DASKR_ILLEGAL_INPUT, 42, '', 'user preconditioner, no psolve')
      cb%psetup = c_null_funptr

      ! Banded
      cc%preconditioner = PRECOND_BANDED
      cc%ilu%ml = -1
      call init_c(h, cc, cb, pc, rtol, atol, 10, 0, code)
      call expect(h, code, DASKR_ILLEGAL_INPUT, 47, &
         'illegal ml of the preconditioner', 'banded: ml < 0')
      cc%ilu%ml = 1
      cc%ilu%mu = 10
      call init_c(h, cc, cb, pc, rtol, atol, 10, 0, code)
      call expect(h, code, DASKR_ILLEGAL_INPUT, 47, &
         'illegal mu of the preconditioner', 'banded: mu = neq')
      cc%ilu%mu = 1
      call init_c(h, cc, cb, pc, rtol, atol, 10, 0, code)
      call expect(h, code, 0, 0, '', 'banded: legal')

      ! ILU
      cc%preconditioner = PRECOND_ILU
      cc%ilu%ml = 1
      cc%ilu%mu = 1
      call init_c(h, cc, cb, pc, rtol, atol, 10, 0, code)
      call expect(h, code, DASKR_ILLEGAL_INPUT, 47, &
                  'illegal lenpfac of the preconditioner', &
                  'ilu: lenpfac = 0 (default)')
      cc%ilu%lenpfac = 4
      call init_c(h, cc, cb, pc, rtol, atol, 10, 0, code)
      call expect(h, code, DASKR_ILLEGAL_INPUT, 47, &
                  'illegal lenplufac of the preconditioner', &
                  'ilu: lenplufac = 0 (default)')
      cc%ilu%lenplufac = 4
      call init_c(h, cc, cb, pc, rtol, atol, 10, 0, code)
      call expect(h, code, 0, 0, '', 'ilu: legal')
      cc%ilu%ml = 0
      call init_c(h, cc, cb, pc, rtol, atol, 10, 0, code)
      call expect(h, code, DASKR_ILLEGAL_INPUT, 47, 'illegal ml of the preconditioner', &
         'ilu: ml = 0')
      cc%ilu%ml = 1
      cc%ilu%mu = 0
      call init_c(h, cc, cb, pc, rtol, atol, 10, 0, code)
      call expect(h, code, DASKR_ILLEGAL_INPUT, 47, 'illegal mu of the preconditioner', &
         'ilu: mu = 0')
      cc%ilu%mu = 1
      cc%ilu%method = 3
      call init_c(h, cc, cb, pc, rtol, atol, 10, 0, code)
      call expect(h, code, DASKR_ILLEGAL_INPUT, 47, &
                  'illegal method of the preconditioner', &
         'ilu: method 3')
      cc%ilu%method = 1
      cc%ilu%lfil = -1
      call init_c(h, cc, cb, pc, rtol, atol, 10, 0, code)
      call expect(h, code, DASKR_ILLEGAL_INPUT, 47, &
                  'illegal lfil of the preconditioner', &
         'ilu: lfil < 0')
      cc%ilu%lfil = 2
      cc%ilu%norm_type = 3
      call init_c(h, cc, cb, pc, rtol, atol, 10, 0, code)
      call expect(h, code, DASKR_ILLEGAL_INPUT, 47, &
                  'illegal norm_type of the preconditioner', &
                  'ilu: norm_type 3')
      cc%ilu%norm_type = 0
      cc%ilu%tolilut = -1.0_dp
      call init_c(h, cc, cb, pc, rtol, atol, 10, 0, code)
      call expect(h, code, DASKR_ILLEGAL_INPUT, 47, &
         'illegal tolilut of the preconditioner', 'ilu: tolilut < 0')
      cc%ilu%tolilut = 0.001_dp
      cc%ilu%method = 2
      cc%ilu%permtol = -1.0_dp
      call init_c(h, cc, cb, pc, rtol, atol, 10, 0, code)
      call expect(h, code, DASKR_ILLEGAL_INPUT, 47, &
                  'illegal permtol of the preconditioner', &
                  'ilu: permtol < 0')
      ! The option of the other methods is not checked
      cc%ilu%method = 1
      call init_c(h, cc, cb, pc, rtol, atol, 10, 0, code)
      call expect(h, code, 0, 0, '', 'ilut ignores permtol')

      ! A failed re-initialization leaves the handle unusable, a good one restores it
      cc%ilu%lfil = -1
      call init_c(h, cc, cb, pc, rtol, atol, 10, 0, code)
      code = c_set_max_step(h, 1.0_dp)
      call expect(h, code, DASKR_ILLEGAL_INPUT, 40, '', 'set_max_step after failed ilu')
      call c_destroy(h)
   end subroutine test_preconditioner_options

   impure subroutine test_c_errors()
      type(c_ptr) :: h
      type(choices_t), target :: cc
      type(functions_t), target :: cb
      type(prob_t), target :: pc
      type(statistics_c), target :: st
      real(dp), target :: rtol(1), atol(1), y(3), ydot(3), t, tol(3), rt(3), tst
      integer(c_int), target :: roots(3)
      integer :: code

      ! NULL handle
      call check(c_status_detail(c_null_ptr) == 50, 'null handle: detail')
      call check(index(cstr(c_message(c_null_ptr)), 'NULL') > 0, 'null handle: message')
      code = c_start(c_null_ptr, 0.0_dp, c_loc(y), c_loc(ydot))
      call check(code == DASKR_ILLEGAL_INPUT, 'null handle: start')
      code = c_initialize(c_null_ptr, 3, 0, cb, c_null_ptr, cc)
      call check(code == DASKR_ILLEGAL_INPUT, 'null handle: initialize')
      code = c_correct_initial(c_null_ptr, 1.0_dp, c_null_ptr, c_null_ptr, c_null_ptr)
      call check(code == DASKR_ILLEGAL_INPUT, 'null handle: correct_initial')
      code = c_solve(c_null_ptr, 1.0_dp, c_null_ptr, c_loc(t), c_loc(y), c_loc(ydot), &
                     c_null_ptr)
      call check(code == DASKR_ILLEGAL_INPUT, 'null handle: solve')
      code = c_step(c_null_ptr, 1.0_dp, c_null_ptr, c_loc(t), c_loc(y), c_loc(ydot), &
                    c_null_ptr)
      call check(code == DASKR_ILLEGAL_INPUT, 'null handle: step')
      code = c_set_max_step(c_null_ptr, 1.0_dp)
      call check(code == DASKR_ILLEGAL_INPUT, 'null handle: set_max_step')
      code = c_set_max_order(c_null_ptr, 3)
      call check(code == DASKR_ILLEGAL_INPUT, 'null handle: set_max_order')
      code = c_get_statistics(c_null_ptr, c_loc(st))
      call check(code == DASKR_ILLEGAL_INPUT, 'null handle: get_statistics')
      code = c_get_tolerances(c_null_ptr, c_loc(tol), c_loc(tol))
      call check(code == DASKR_ILLEGAL_INPUT, 'null handle: get_tolerances')
      call c_destroy(c_null_ptr)

      ! Not initialized, not started
      h = c_create()
      call check(c_status_detail(h) == 0, 'new handle: detail')
      call check(cstr(c_message(h)) == '', 'new handle: message')
      code = c_start(h, 0.0_dp, c_loc(y), c_loc(ydot))
      call expect(h, code, DASKR_ILLEGAL_INPUT, 40, 'not initialized', 'start')
      code = c_correct_initial(h, 1.0_dp, c_null_ptr, c_null_ptr, c_null_ptr)
      call expect(h, code, DASKR_ILLEGAL_INPUT, 40, '', 'correct_initial')
      code = c_solve(h, 1.0_dp, c_null_ptr, c_loc(t), c_loc(y), c_loc(ydot), c_null_ptr)
      call expect(h, code, DASKR_ILLEGAL_INPUT, 40, '', 'solve')
      code = c_step(h, 1.0_dp, c_null_ptr, c_loc(t), c_loc(y), c_loc(ydot), c_null_ptr)
      call expect(h, code, DASKR_ILLEGAL_INPUT, 40, '', 'step')
      code = c_set_max_step(h, 1.0_dp)
      call expect(h, code, DASKR_ILLEGAL_INPUT, 40, '', 'set_max_step')
      code = c_set_max_order(h, 3)
      call expect(h, code, DASKR_ILLEGAL_INPUT, 40, '', 'set_max_order')
      code = c_get_statistics(h, c_loc(st))
      call expect(h, code, DASKR_ILLEGAL_INPUT, 40, '', 'get_statistics')
      code = c_get_tolerances(h, c_loc(tol), c_loc(tol))
      call expect(h, code, DASKR_ILLEGAL_INPUT, 40, '', 'get_tolerances')

      rtol = 1.0e-6_dp
      atol = 1.0e-8_dp
      pc%id = 1
      cb%res = c_funloc(c_res)
      call c_config_defaults(cc)
      call init_c(h, cc, cb, pc, rtol, atol, 3, 0, code)
      call expect(h, code, 0, 0, 'success', 'initialize')
      code = c_solve(h, 1.0_dp, c_null_ptr, c_loc(t), c_loc(y), c_loc(ydot), c_null_ptr)
      call expect(h, code, DASKR_ILLEGAL_INPUT, 41, &
         'no integration', 'solve, not started')
      code = c_step(h, 1.0_dp, c_null_ptr, c_loc(t), c_loc(y), c_loc(ydot), c_null_ptr)
      call expect(h, code, DASKR_ILLEGAL_INPUT, 41, '', 'step, not started')
      code = c_correct_initial(h, 1.0_dp, c_null_ptr, c_null_ptr, c_null_ptr)
      call expect(h, code, DASKR_ILLEGAL_INPUT, 41, '', 'correct_initial, not started')
      code = c_set_max_step(h, 1.0_dp)
      call expect(h, code, DASKR_ILLEGAL_INPUT, 41, '', 'set_max_step, not started')
      code = c_set_max_order(h, 3)
      call expect(h, code, DASKR_ILLEGAL_INPUT, 41, '', 'set_max_order, not started')

      ! Null pointers
      y = [1.0_dp, 0.0_dp, 0.0_dp]
      ydot = [-0.04_dp, 0.04_dp, 0.0_dp]
      code = c_start(h, 0.0_dp, c_null_ptr, c_loc(ydot))
      call expect(h, code, DASKR_ILLEGAL_INPUT, 51, 'y0', 'start: y0 is NULL')
      code = c_start(h, 0.0_dp, c_loc(y), c_null_ptr)
      call expect(h, code, DASKR_ILLEGAL_INPUT, 51, 'ydot0', 'start: ydot0 is NULL')
      code = c_start(h, 0.0_dp, c_loc(y), c_loc(ydot))
      call expect(h, code, 0, 0, 'success', 'start')
      code = c_solve(h, 0.4_dp, c_null_ptr, c_null_ptr, c_loc(y), c_loc(ydot), c_null_ptr)
      call expect(h, code, DASKR_ILLEGAL_INPUT, 51, 'argument t ', 'solve: t is NULL')
      code = c_solve(h, 0.4_dp, c_null_ptr, c_loc(t), c_null_ptr, c_loc(ydot), c_null_ptr)
      call expect(h, code, DASKR_ILLEGAL_INPUT, 51, 'argument y ', 'solve: y is NULL')
      code = c_solve(h, 0.4_dp, c_null_ptr, c_loc(t), c_loc(y), c_null_ptr, c_null_ptr)
      call expect(h, code, DASKR_ILLEGAL_INPUT, 51, 'ydot', 'solve: ydot is NULL')
      code = c_step(h, 0.4_dp, c_null_ptr, c_null_ptr, c_loc(y), c_loc(ydot), c_null_ptr)
      call expect(h, code, DASKR_ILLEGAL_INPUT, 51, 'argument t ', 'step: t is NULL')
      code = c_step(h, 0.4_dp, c_null_ptr, c_loc(t), c_null_ptr, c_loc(ydot), c_null_ptr)
      call expect(h, code, DASKR_ILLEGAL_INPUT, 51, 'argument y ', 'step: y is NULL')
      code = c_step(h, 0.4_dp, c_null_ptr, c_loc(t), c_loc(y), c_null_ptr, c_null_ptr)
      call expect(h, code, DASKR_ILLEGAL_INPUT, 51, 'ydot', 'step: ydot is NULL')
      code = c_get_statistics(h, c_null_ptr)
      call expect(h, code, DASKR_ILLEGAL_INPUT, 51, 'stats', 'get_statistics: NULL')
      code = c_get_tolerances(h, c_null_ptr, c_loc(tol))
      call expect(h, code, DASKR_ILLEGAL_INPUT, 51, 'rtol', 'get_tolerances: rtol NULL')
      code = c_get_tolerances(h, c_loc(tol), c_null_ptr)
      call expect(h, code, DASKR_ILLEGAL_INPUT, 51, 'atol', 'get_tolerances: atol NULL')

      ! The integration was not harmed by the refused calls
      tst = 0.5_dp
      code = c_solve(h, 0.4_dp, c_loc(tst), c_loc(t), c_loc(y), c_loc(ydot), c_loc(roots))
      call expect(h, code, DASKR_TOUT_REACHED, 0, 'tout was reached', 'solve with tstop')
      code = c_solve(h, 0.5_dp, c_loc(tst), c_loc(t), c_loc(y), c_loc(ydot), c_loc(roots))
      call expect(h, code, DASKR_TSTOP_REACHED, 0, 'tstop was reached', 'solve to tstop')
      call check(t == 0.5_dp, 'tstop: t')
      ! A getter does not hide the last status of an integration call
      code = c_solve(h, 0.6_dp, c_null_ptr, c_loc(t), c_loc(y), c_loc(ydot), c_loc(roots))
      call expect(h, code, DASKR_TOUT_REACHED, 0, 'tout was reached', 'solve to tout')
      code = c_get_statistics(h, c_loc(st))
      call check(code == 0 .and. st%nst > 0, 'get_statistics')
      call check(c_status_detail(h) == 0, 'detail after get_statistics')
      call check(index(cstr(c_message(h)), 'tout was reached') > 0, &
                 'message after get_statistics')
      code = c_get_tolerances(h, c_loc(rt), c_loc(tol))
      call check(code == 0 .and. rt(1) == 1.0e-6_dp .and. tol(1) == 1.0e-8_dp, &
                 'get_tolerances')
      code = c_set_max_step(h, -1.0_dp)
      call expect(h, code, DASKR_ILLEGAL_INPUT, 10, '', 'set_max_step < 0')
      code = c_set_max_order(h, 9)
      call expect(h, code, DASKR_ILLEGAL_INPUT, 3, '', 'set_max_order 9')
      code = c_set_max_order(h, 5)
      call expect(h, code, 0, 0, 'success', 'set_max_order 5')
      tst = 0.1_dp
      code = c_solve(h, 0.8_dp, c_loc(tst), c_loc(t), c_loc(y), c_loc(ydot), c_null_ptr)
      call expect(h, code, DASKR_ILLEGAL_INPUT, 15, 'tstop', 'tstop behind t')
      call c_destroy(h)
   end subroutine test_c_errors

   impure subroutine test_reentrant()
      type(case_t) :: c
      type(pair_t), pointer :: p
      logical :: ok
      integer :: k, code
      character(len=:), allocatable :: tag

      c = new_case(1)
      c%reenter = .true.
      c%use_jac = .true.
      call run_case(c, 'reentrant calls')

      ! The refused calls, in detail
      allocate (p)
      p%c = c
      call setup_pair(p, 'reentrant detail', ok)
      call check(ok, 'reentrant: setup')
      tag = 'reentrant detail'
      code = pair_solve(p, tag, 0.4_dp, .false.)
      call check(code == DASKR_TOUT_REACHED, 'reentrant: the solve succeeds')
      call check(p%pc%re_done, 'reentrant: the calls were made')
      do k = 1, 9
         call check(p%pc%re_codes(k) == DASKR_ILLEGAL_INPUT, 'reentrant: code')
         call check(p%pc%re_details(k) == 52, 'reentrant: detail')
      end do
      call check(p%pc%re_detail_after == 52, 'reentrant: detail from the callback')
      call check(index(p%pc%re_message, 'own handle') > 0, 'reentrant: message')
      ! The result of the outer call replaced the state of the refused ones
      call check(c_status_detail(p%h) == 0, 'reentrant: detail after the call')
      call check(index(cstr(c_message(p%h)), 'tout was reached') > 0, &
                 'reentrant: message after the call')
      ! The handle was not destroyed
      code = c_set_max_step(p%h, 0.0_dp)
      call check(code == 0, 'reentrant: the handle was not destroyed')
      call c_destroy(p%h)
      deallocate (p)
   end subroutine test_reentrant

   impure subroutine test_strings()
      integer, parameter :: codes(20) = [0, 1, 2, 3, 4, 5, -1, -2, -3, -5, -6, -7, -8, &
         -9, -10, -11, -12, -13, -14, -33]
      character(len=40), parameter :: names(20) = [character(len=40) :: &
         'DASKR_SUCCESS', 'DASKR_STEP_TAKEN', 'DASKR_TSTOP_REACHED', &
         'DASKR_TOUT_REACHED', 'DASKR_INITIAL_CONDITIONS', 'DASKR_ROOT_FOUND', &
         'DASKR_TOO_MANY_STEPS', 'DASKR_TOO_MUCH_ACCURACY', 'DASKR_ZERO_WEIGHT', &
         'DASKR_PRECONDITIONER_FAILED', 'DASKR_ERROR_TEST_FAILED', &
         'DASKR_CONVERGENCE_FAILED', 'DASKR_SINGULAR_MATRIX', &
         'DASKR_CONVERGENCE_AND_ERROR_TEST_FAILED', 'DASKR_CALLBACK_RECOVERABLE', &
         'DASKR_CALLBACK_STOP', 'DASKR_INITIAL_CONDITIONS_FAILED', &
         'DASKR_PSOLVE_FAILED', 'DASKR_KRYLOV_FAILED', 'DASKR_ILLEGAL_INPUT']
      integer :: i

      do i = 1, 20
         call check(cstr(c_status_string(codes(i))) == trim(names(i)), &
                    'status_string of '//trim(names(i)))
      end do
      call check(cstr(c_status_string(7)) == 'unknown', 'status_string(7)')
      call check(cstr(c_status_string(-4)) == 'unknown', 'status_string(-4)')
      call check(cstr(c_status_string(-100)) == 'unknown', 'status_string(-100)')
      call check(c_abi_version() == ABI_VERSION .and. ABI_VERSION == 3, 'abi version')
      call check(cstr(c_message(c_null_ptr)) == 'illegal input: the handle is NULL', &
                 'message(NULL)')
   end subroutine test_strings

   impure subroutine test_life_cycle()
   !! Several handles at the same time, a new initialization, and a handle that is
   !! destroyed after use.
      type(pair_t), pointer :: p1, p2
      type(case_t) :: c
      logical :: ok1, ok2
      integer :: code1, code2
      character(len=:), allocatable :: tag

      allocate (p1, p2)
      c = new_case(1)
      p1%c = c
      c = new_case(3)
      c%linear = DASKR_KRYLOV
      c%precond = 3
      p2%c = c
      call setup_pair(p1, 'handle 1', ok1)
      call setup_pair(p2, 'handle 2', ok2)
      call check(ok1 .and. ok2, 'two handles')
      ! Interleaved: the handles do not influence each other
      tag = 'interleaved'
      code1 = pair_solve(p1, tag, 0.4_dp, .false.)
      code2 = pair_solve(p2, tag, 0.01_dp, .false.)
      code1 = pair_solve(p1, tag, 4.0_dp, .false.)
      code2 = pair_solve(p2, tag, 0.1_dp, .false.)
      call check(code1 == DASKR_TOUT_REACHED .and. code2 == DASKR_TOUT_REACHED, &
                 'interleaved: codes')
      call c_destroy(p1%h)
      code2 = pair_solve(p2, tag, 0.5_dp, .false.)
      call check(code2 == DASKR_TOUT_REACHED, 'one handle destroyed')
      call c_destroy(p2%h)
      deallocate (p1, p2)
   end subroutine test_life_cycle

   ! ---------------------------------------------------------------------------------
   ! Gaps of the review of the first version
   ! ---------------------------------------------------------------------------------

   impure subroutine test_ntol()
   !! `ntol` is 1 or `neq`; any other value is illegal (reason 43), whatever the arrays.
      type(c_ptr) :: h
      type(choices_t), target :: cc
      type(functions_t), target :: cb
      type(prob_t), target :: pc
      real(dp), target :: rtol(30), atol(30)
      integer :: code, ntol

      rtol = 1.0e-6_dp
      atol = 1.0e-8_dp
      pc%id = 3
      h = c_create()
      cb%res = c_funloc(c_res)
      call c_config_defaults(cc)
      cc%config%rtol = c_loc(rtol)
      cc%config%atol = c_loc(atol)
      do ntol = -1, 12
         cc%config%ntol = ntol
         code = c_initialize(h, 10, 0, cb, c_loc(pc), cc)
         if (ntol == 1 .or. ntol == 10) then
            call expect(h, code, 0, 0, 'success', 'ntol legal')
         else
            call expect(h, code, DASKR_ILLEGAL_INPUT, 43, 'illegal input', 'ntol illegal')
         end if
      end do
      ! The same for the other sizes of the problem
      pc%id = 1
      do ntol = 0, 5
         cc%config%ntol = ntol
         code = c_initialize(h, 3, 0, cb, c_loc(pc), cc)
         if (ntol == 1 .or. ntol == 3) then
            call expect(h, code, 0, 0, 'success', 'ntol legal, neq = 3')
         else
            call expect(h, code, DASKR_ILLEGAL_INPUT, 43, '', 'ntol illegal, neq = 3')
         end if
      end do
      call c_destroy(h)
   end subroutine test_ntol

   impure subroutine expect_message(h, want, msg)
   !! The whole text of the message of the handle.
      type(c_ptr), intent(in) :: h
      character(len=*), intent(in) :: want, msg
      call check(cstr(c_message(h)) == want, &
                 msg//': message "'//cstr(c_message(h))//'", expected "'//want//'"')
   end subroutine expect_message

   impure subroutine test_messages()
   !! The reasons 47 and 50 to 52, and the whole text of their messages, which begins with
   !! `illegal input: `.
      type(c_ptr) :: h
      type(choices_t), target :: cc
      type(functions_t), target :: cb
      type(prob_t), target :: pc
      type(statistics_c), target :: st
      real(dp), target :: rtol(1), atol(1), y(3), ydot(3), t, tol(3)
      integer :: code
      character(len=*), parameter :: pre = 'illegal input: '

      rtol = 1.0e-6_dp
      atol = 1.0e-8_dp
      pc%id = 1
      h = c_create()
      cb%res = c_funloc(c_res)
      call c_config_defaults(cc)
      cc%config%ntol = 1
      cc%config%rtol = c_loc(rtol)
      cc%config%atol = c_loc(atol)

      ! initialize
      code = api_initialize(h, cb%res, 3, c_null_ptr, c_null_funptr, 0, &
                            c_null_ptr, c_null_ptr)
      call expect(h, code, DASKR_ILLEGAL_INPUT, 51, '', 'initialize: config')
      call expect_message(h, pre//'the argument config is NULL', 'initialize: config')
      cc%config%rtol = c_null_ptr
      code = c_initialize(h, 3, 0, cb, c_null_ptr, cc)
      call expect(h, code, DASKR_ILLEGAL_INPUT, 51, '', 'initialize: rtol')
      call expect_message(h, pre//'config->rtol is NULL', 'initialize: rtol')
      cc%config%rtol = c_loc(rtol)
      cc%config%atol = c_null_ptr
      code = c_initialize(h, 3, 0, cb, c_null_ptr, cc)
      call expect(h, code, DASKR_ILLEGAL_INPUT, 51, '', 'initialize: atol')
      call expect_message(h, pre//'config->atol is NULL', 'initialize: atol')
      cc%config%atol = c_loc(atol)
      cc%linear_solver = DASKR_KRYLOV
      cc%preconditioner = PRECOND_BANDED
      cc%ilu%ml = -1
      code = c_initialize(h, 3, 0, cb, c_null_ptr, cc)
      call expect(h, code, DASKR_ILLEGAL_INPUT, 47, '', 'initialize: precond_ml')
      call expect_message(h, pre//'illegal ml of the preconditioner', 'initialize: precond_ml')
      cc%ilu%ml = 1
      cc%ilu%mu = 7
      code = c_initialize(h, 3, 0, cb, c_null_ptr, cc)
      call expect_message(h, pre//'illegal mu of the preconditioner', 'initialize: precond_mu')
      cc%preconditioner = PRECOND_USER
      cc%linear_solver = DASKR_DENSE
      code = c_initialize(h, 3, 0, cb, c_null_ptr, cc)
      call expect(h, code, 0, 0, 'success', 'initialize')

      ! start, solve, step, getters
      code = c_start(h, 0.0_dp, c_null_ptr, c_loc(ydot))
      call expect_message(h, pre//'the argument y0 is NULL', 'start: y0')
      code = c_start(h, 0.0_dp, c_loc(y), c_null_ptr)
      call expect_message(h, pre//'the argument ydot0 is NULL', 'start: ydot0')
      y = [1.0_dp, 0.0_dp, 0.0_dp]
      ydot = [-0.04_dp, 0.04_dp, 0.0_dp]
      code = c_start(h, 0.0_dp, c_loc(y), c_loc(ydot))
      call expect(h, code, 0, 0, 'success', 'start')
      code = c_solve(h, 0.4_dp, c_null_ptr, c_null_ptr, c_loc(y), c_loc(ydot), c_null_ptr)
      call expect_message(h, pre//'the argument t is NULL', 'solve: t')
      code = c_solve(h, 0.4_dp, c_null_ptr, c_loc(t), c_null_ptr, c_loc(ydot), c_null_ptr)
      call expect_message(h, pre//'the argument y is NULL', 'solve: y')
      code = c_solve(h, 0.4_dp, c_null_ptr, c_loc(t), c_loc(y), c_null_ptr, c_null_ptr)
      call expect_message(h, pre//'the argument ydot is NULL', 'solve: ydot')
      code = c_step(h, 0.4_dp, c_null_ptr, c_null_ptr, c_loc(y), c_loc(ydot), c_null_ptr)
      call expect_message(h, pre//'the argument t is NULL', 'step: t')
      code = c_step(h, 0.4_dp, c_null_ptr, c_loc(t), c_null_ptr, c_loc(ydot), c_null_ptr)
      call expect_message(h, pre//'the argument y is NULL', 'step: y')
      code = c_step(h, 0.4_dp, c_null_ptr, c_loc(t), c_loc(y), c_null_ptr, c_null_ptr)
      call expect_message(h, pre//'the argument ydot is NULL', 'step: ydot')
      code = c_get_statistics(h, c_null_ptr)
      call expect_message(h, pre//'the argument stats is NULL', 'get_statistics')
      code = c_get_tolerances(h, c_null_ptr, c_loc(tol))
      call expect_message(h, pre//'the argument rtol is NULL', 'get_tolerances: rtol')
      code = c_get_tolerances(h, c_loc(tol), c_null_ptr)
      call expect_message(h, pre//'the argument atol is NULL', 'get_tolerances: atol')
      code = c_get_statistics(h, c_loc(st))

      ! Not initialized (reason 40) and not started (41): texts of the Fortran API
      call c_destroy(h)
      h = c_create()
      code = c_solve(h, 0.4_dp, c_null_ptr, c_loc(t), c_loc(y), c_loc(ydot), c_null_ptr)
      call expect(h, code, DASKR_ILLEGAL_INPUT, 40, 'not initialized', 'solve')
      call c_destroy(h)

      ! The reentrant text, from a call in a callback
      pc%reenter = .true.
      pc%handle = c_create()
      h = pc%handle
      cb%jac = c_funloc(c_jac)
      code = c_initialize(h, 3, 0, cb, c_loc(pc), cc)
      y = [1.0_dp, 0.0_dp, 0.0_dp]
      ydot = [-0.04_dp, 0.04_dp, 0.0_dp]
      code = c_start(h, 0.0_dp, c_loc(y), c_loc(ydot))
      code = c_solve(h, 0.4_dp, c_null_ptr, c_loc(t), c_loc(y), c_loc(ydot), c_null_ptr)
      call check(pc%re_done, 'reentrant text: the calls were made')
      call check(pc%re_message == pre//'a callback called a function of the C API on ' &
                 //'its own handle', 'reentrant: whole message')
      call c_destroy(h)
   end subroutine test_messages

   impure subroutine test_untouched_on_illegal_input()
   !! After DASKR_ILLEGAL_INPUT of `solve` or `step`, `t`, `y`, `ydot` and `roots` are
   !! left untouched.
      type(c_ptr) :: h
      type(choices_t), target :: cc
      type(functions_t), target :: cb
      type(prob_t), target :: pc
      real(dp), target :: rtol(1), atol(1), y(3), ydot(3), t, tst
      integer(c_int), target :: roots(2)
      integer :: code, k
      logical :: step
      character(len=:), allocatable :: tag

      rtol = 1.0e-6_dp
      atol = 1.0e-8_dp
      pc%id = 1
      h = c_create()
      cb%res = c_funloc(c_res)
      cb%roots = c_funloc(c_roots)
      call c_config_defaults(cc)
      cc%config%ntol = 1
      cc%config%rtol = c_loc(rtol)
      cc%config%atol = c_loc(atol)
      code = c_initialize(h, 3, 2, cb, c_loc(pc), cc)
      call expect(h, code, 0, 0, 'success', 'untouched: initialize')
      do k = 1, 4
         step = k > 2
         tag = merge('step ', 'solve', step)
         y = [1.0_dp, 0.0_dp, 0.0_dp]
         ydot = [-0.04_dp, 0.04_dp, 0.0_dp]
         code = c_start(h, 0.0_dp, c_loc(y), c_loc(ydot))
         if (mod(k, 2) == 0) then
            ! Illegal after some steps: tstop behind tout
            code = c_solve(h, 0.4_dp, c_null_ptr, c_loc(t), c_loc(y), c_loc(ydot), &
                           c_loc(roots))
            tst = 0.1_dp
         else
            ! Illegal on the first call: tout = t
            tst = 5.0_dp
         end if
         t = -7
         y = -7
         ydot = -7
         roots = -9
         if (mod(k, 2) == 0) then
            if (step) then
               code = c_step(h, 0.8_dp, c_loc(tst), c_loc(t), c_loc(y), c_loc(ydot), &
                             c_loc(roots))
            else
               code = c_solve(h, 0.8_dp, c_loc(tst), c_loc(t), c_loc(y), c_loc(ydot), &
                              c_loc(roots))
            end if
            call expect(h, code, DASKR_ILLEGAL_INPUT, 9, '', tag//': tstop behind tout')
         else
            if (step) then
               code = c_step(h, 0.0_dp, c_null_ptr, c_loc(t), c_loc(y), c_loc(ydot), &
                             c_loc(roots))
            else
               code = c_solve(h, 0.0_dp, c_null_ptr, c_loc(t), c_loc(y), c_loc(ydot), &
                              c_loc(roots))
            end if
            call expect(h, code, DASKR_ILLEGAL_INPUT, 19, '', tag//': tout = t')
         end if
         call check(t == -7 .and. all(y == -7) .and. all(ydot == -7), &
                    tag//': t, y, ydot untouched')
         call check(all(roots == -9), tag//': roots untouched')
      end do
      call c_destroy(h)
   end subroutine test_untouched_on_illegal_input

   impure subroutine heat_integrate(h, st)
   !! Starts the heat problem and integrates to 0.2; the statistics are in `st`.
      type(c_ptr), intent(in) :: h
      type(statistics_c), target, intent(out) :: st
      real(dp), target :: y(10), ydot(10), delta(10), t
      integer :: i, code

      y = [(sin(3.14159265_dp*real(i, dp)/11.0_dp), i=1, 10)]
      ydot = 0
      call core_res(3, 0.0_dp, y, ydot, delta)
      ydot = -delta
      code = c_start(h, 0.0_dp, c_loc(y), c_loc(ydot))
      call check(code == 0, 'heat_integrate: start')
      code = c_solve(h, 0.05_dp, c_null_ptr, c_loc(t), c_loc(y), c_loc(ydot), c_null_ptr)
      call check(code == DASKR_TOUT_REACHED, 'heat_integrate: solve 1')
      code = c_solve(h, 0.2_dp, c_null_ptr, c_loc(t), c_loc(y), c_loc(ydot), c_null_ptr)
      call check(code == DASKR_TOUT_REACHED, 'heat_integrate: solve 2')
      code = c_get_statistics(h, c_loc(st))
      call check(code == 0, 'heat_integrate: get_statistics')
   end subroutine heat_integrate

   impure subroutine test_restart_counters()
   !! `daskr_start` resets the counter of the calls of `res` of the built-in
   !! preconditioners: after a second start, `nre_precond` counts only since the second
   !! start, as in a new handle.
      type(c_ptr) :: ha, hb
      type(choices_t), target :: cc
      type(functions_t), target :: cb
      type(prob_t), target :: pa, pb
      type(statistics_c), target :: s1, s2, sb
      real(dp), target :: rtol(1), atol(1)
      integer :: code, kind
      character(len=:), allocatable :: tag

      rtol = 1.0e-6_dp
      atol = 1.0e-8_dp
      pa%id = 3
      pb%id = 3
      cb%res = c_funloc(c_res)
      do kind = PRECOND_BANDED, PRECOND_ILU
         tag = merge('banded', 'ilu   ', kind == PRECOND_BANDED)
         call c_config_defaults(cc)
         cc%config%ntol = 1
         cc%config%rtol = c_loc(rtol)
         cc%config%atol = c_loc(atol)
         cc%linear_solver = DASKR_KRYLOV
         cc%preconditioner = kind
         cc%ilu%ml = 1
         cc%ilu%mu = 1
         cc%ilu%lenpfac = 4
         cc%ilu%lenplufac = 4
         cc%ilu%lfil = 3
         cc%ilu%tolilut = 1.0e-3_dp
         ha = c_create()
         hb = c_create()
         code = c_initialize(ha, 10, 0, cb, c_loc(pa), cc)
         call check(code == 0, trim(tag)//': initialize a')
         code = c_initialize(hb, 10, 0, cb, c_loc(pb), cc)
         call check(code == 0, trim(tag)//': initialize b')
         call heat_integrate(ha, s1)
         call heat_integrate(ha, s2)
         call heat_integrate(hb, sb)
         call check(s1%nre_precond > 0, trim(tag)//': nre_precond > 0')
         call check(s2%nre_precond == sb%nre_precond, &
                    trim(tag)//': nre_precond after a second start, as a new handle')
         call check(s2%nre_precond == s1%nre_precond, &
                    trim(tag)//': nre_precond of the same integration')
         call check(s2%nst == sb%nst .and. s2%nre == sb%nre .and. s2%nje == sb%nje, &
                    trim(tag)//': the counters of the integration are reset')
         ! The call counters of the problem confirm that the integration was repeated
         call check(pa%nres == 2*pb%nres, trim(tag)//': calls of res')
         call c_destroy(ha)
         call c_destroy(hb)
      end do
   end subroutine test_restart_counters

   impure subroutine test_reinitialize_roots()
   !! A new initialization with another number of root functions (2, 1, 0, 2): the
   !! `roots` array has exactly `nroots` elements written, the others are untouched.
      type(c_ptr) :: h
      type(choices_t), target :: cc
      type(functions_t), target :: cb
      type(prob_t), target :: pc
      real(dp), target :: rtol(1), atol(1), y(3), ydot(3), t
      integer(c_int), target :: roots(3)
      integer :: code, k, nrt
      integer, parameter :: seq(5) = [2, 1, 0, 2, 1]

      rtol = 1.0e-6_dp
      atol = 1.0e-8_dp
      pc%id = 1
      h = c_create()
      cb%res = c_funloc(c_res)
      call c_config_defaults(cc)
      cc%config%ntol = 1
      cc%config%rtol = c_loc(rtol)
      cc%config%atol = c_loc(atol)
      do k = 1, size(seq)
         nrt = seq(k)
         cb%roots = merge(c_funloc(c_roots), c_null_funptr, nrt > 0)
         code = c_initialize(h, 3, nrt, cb, c_loc(pc), cc)
         call expect(h, code, 0, 0, 'success', 'reinitialize roots: initialize')
         y = [1.0_dp, 0.0_dp, 0.0_dp]
         ydot = [-0.04_dp, 0.04_dp, 0.0_dp]
         code = c_start(h, 0.0_dp, c_loc(y), c_loc(ydot))
         roots = -9
         ! y3 = 1e-3 is crossed at t = 0.026, going up; y1 = 0.98 at t = 0.554, going down
         code = c_solve(h, 40.0_dp, c_null_ptr, c_loc(t), c_loc(y), c_loc(ydot), &
                        c_loc(roots))
         if (nrt == 0) then
            call check(code == DASKR_TOUT_REACHED, 'reinitialize roots: no roots, code')
            call check(all(roots == -9), 'reinitialize roots: nroots = 0, untouched')
            cycle
         end if
         call check(code == DASKR_ROOT_FOUND, 'reinitialize roots: root found')
         if (nrt == 2) then
            call check(roots(1) == 0 .and. roots(2) == 1, &
                       'reinitialize roots: roots of two functions')
            call check(abs(t - 0.026_dp) < 1.0e-3_dp, 'reinitialize roots: t, two')
         else
            call check(roots(1) == -1, 'reinitialize roots: the root of one function')
            call check(abs(t - 0.554_dp) < 1.0e-3_dp, 'reinitialize roots: t, one')
         end if
         call check(all(roots(nrt + 1:3) == -9), &
                    'reinitialize roots: elements beyond nroots untouched')
         ! A call without the roots array
         code = c_solve(h, 40.0_dp, c_null_ptr, c_loc(t), c_loc(y), c_loc(ydot), &
                        c_null_ptr)
         call check(code == DASKR_ROOT_FOUND .or. code == DASKR_TOUT_REACHED, &
                    'reinitialize roots: roots NULL')
      end do
      call c_destroy(h)
   end subroutine test_reinitialize_roots

   impure subroutine test_reentrant_correct_initial()
   !! `correct_initial` is a running call too: a callback that calls the C API on the
   !! handle is refused (reason 52), and the result is that of the Fortran API.
      type(case_t) :: c
      type(pair_t), pointer :: p
      logical :: ok
      integer :: k

      allocate (p)
      c = new_case(1)
      c%y0 = [1.0_dp, 0.0_dp, 0.0_dp]
      c%yd0 = [0.0_dp, 0.0_dp, 0.0_dp]
      c%ic = DASKR_IC_ALGEBRAIC
      c%algebraic = [.false., .false., .true.]
      c%reenter = .true.
      p%c = c
      call setup_pair(p, 'reentrant correct_initial', ok)
      call check(ok, 'reentrant correct_initial: setup')
      block
         type(daskr_status) :: fst
         integer :: cst
         fst = p%fs%correct_initial(0.4_dp, p%yf(1:3), p%ydf(1:3))
         cst = c_correct_initial(p%h, 0.4_dp, c_null_ptr, c_loc(p%yc), c_loc(p%ydc))
         call check(p%pc%re_done, 'reentrant correct_initial: the calls were made')
         do k = 1, 9
            call check(p%pc%re_codes(k) == DASKR_ILLEGAL_INPUT, &
                       'reentrant correct_initial: code')
            call check(p%pc%re_details(k) == 52, 'reentrant correct_initial: detail')
         end do
         call check(p%pc%re_detail_after == 52, 'reentrant correct_initial: detail 2')
         call same_state(p, 'reentrant correct_initial', cst, fst, .false.)
         call check(cst == DASKR_INITIAL_CONDITIONS, 'reentrant correct_initial: code')
      end block
      call check(c_set_max_step(p%h, 0.0_dp) == 0, &
                 'reentrant correct_initial: the handle was not destroyed')
      call c_destroy(p%h)
      deallocate (p)
   end subroutine test_reentrant_correct_initial

end program test_capi
