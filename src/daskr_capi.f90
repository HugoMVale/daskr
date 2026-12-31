module daskr_capi
!! C API of the solver: the functions of `c/include/daskr/daskr.h`, a thin layer over
!! [[daskr_solver]].
!!
!! This module declares the interoperable types of the header (`daskr_config`,
!! `daskr_statistics`, `daskr_krylov_options`, `daskr_ilu_options`, `daskr_newton_system`,
!! `daskr_user_solver_functions`, `daskr_user_preconditioner_functions`, `daskr_matrix`,
!! `daskr_user_matrix_functions`, `daskr_sparse_matrix`, `daskr_user_sparse_functions`)
!! and the interfaces of the C callbacks. The layouts must match the header exactly: a
!! change of one of them is a change of the ABI (`DASKR_ABI_VERSION`).
!!
!! A `daskr_linear_solver *` and a `daskr_preconditioner *` of the header are objects of
!! `linear_solver_handle` and `preconditioner_handle`, which hold an object of the
!! Fortran API. The callbacks receive the context of the solver as their `data`, and call
!! the functions of the user with the pointer of the user.

   use iso_c_binding, only: c_associated, c_char, c_double, c_f_pointer, &
      c_f_procpointer, c_funptr, c_int, c_int64_t, c_loc, c_null_char, c_null_funptr, &
      c_null_ptr, c_ptr, c_size_t, c_sizeof
   use daskr_kinds, only: DASKR_VERSION, dp
   use daskr_stats, only: daskr_statistics
   use daskr_status_codes, only: daskr_status, DASKR_MESSAGE_LEN, DASKR_SUCCESS, &
      DASKR_STEP_TAKEN, DASKR_TSTOP_REACHED, DASKR_TOUT_REACHED, &
      DASKR_INITIAL_CONDITIONS, DASKR_ROOT_FOUND, DASKR_TOO_MANY_STEPS, &
      DASKR_TOO_MUCH_ACCURACY, DASKR_ZERO_WEIGHT, DASKR_PRECONDITIONER_FAILED, &
      DASKR_ERROR_TEST_FAILED, DASKR_CONVERGENCE_FAILED, DASKR_SINGULAR_MATRIX, &
      DASKR_CONVERGENCE_AND_ERROR_TEST_FAILED, DASKR_CALLBACK_RECOVERABLE, &
      DASKR_CALLBACK_STOP, DASKR_INITIAL_CONDITIONS_FAILED, DASKR_PSOLVE_FAILED, &
      DASKR_KRYLOV_FAILED, DASKR_PRECONDITIONER_SPACE, DASKR_ROOTS_FAILED, &
      DASKR_ILLEGAL_INPUT, DASKR_OUT_OF_MEMORY, DASKR_ILLEGAL_CALLBACK, &
      DASKR_ILLEGAL_REENTRANT_CALL, DASKR_ILLEGAL_NEQ, DASKR_ILLEGAL_NOT_INITIALIZED, &
      DASKR_ILLEGAL_NROOTS, DASKR_ILLEGAL_SIZE, DASKR_ILLEGAL_PRECONDITIONER
   use daskr_api, only: daskr_solver, daskr_config
   use daskr_solver_types, only: banded_solver, base_linear_solver, base_preconditioner, &
      dense_solver, newton_system, sparse_solver
   use daskr_krylov, only: krylov_solver, release_linear_solver
   use daskr_banpre, only: banded_preconditioner
   use daskr_ilupre, only: ilu_preconditioner
   implicit none
   private

   public :: config_c, statistics_c, krylov_options_c, ilu_options_c
   public :: newton_system_c, solver_functions_c
   public :: preconditioner_functions_c, matrix_c, matrix_functions_c, sparse_matrix_c, &
      sparse_functions_c, c_sparse_solver
   public :: res_c, jac_c, sparse_jac_c, roots_c
   public :: ABI_VERSION
   public :: c_illegal_null_handle, c_illegal_null_pointer, DASKR_ILLEGAL_REENTRANT_CALL

   integer(c_int), parameter :: ABI_VERSION = 3
      !! Version of the ABI; equal to `DASKR_ABI_VERSION` of the header.

   ! Reasons of illegal input of the C API (`enum daskr_illegal_reason`, from 50)
   integer, parameter :: c_illegal_null_handle = 50
      !! The handle is NULL.
   integer, parameter :: c_illegal_null_pointer = 51
      !! A required pointer argument or member of the configuration is NULL.

   type, bind(C) :: config_c
   !! `daskr_config` of the header.
      integer(c_size_t) :: size = 0
      integer(c_int) :: ntol = 0
      type(c_ptr) :: rtol = c_null_ptr
      type(c_ptr) :: atol = c_null_ptr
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
   end type config_c

   type, bind(C) :: statistics_c
   !! `daskr_statistics` of the header.
      integer(c_int64_t) :: nst = 0
      integer(c_int64_t) :: nre = 0
      integer(c_int64_t) :: nje = 0
      integer(c_int64_t) :: netf = 0
      integer(c_int64_t) :: ncfn = 0
      integer(c_int64_t) :: ncfl = 0
      integer(c_int64_t) :: nni = 0
      integer(c_int64_t) :: nli = 0
      integer(c_int64_t) :: nps = 0
      integer(c_int64_t) :: nrte = 0
      integer(c_int64_t) :: nre_precond = 0
      real(c_double) :: h_last = 0
      real(c_double) :: h_next = 0
      real(c_double) :: tn = 0
      integer(c_int) :: order_last = 0
      integer(c_int) :: order_next = 0
   end type statistics_c

   type, bind(C) :: krylov_options_c
   !! `daskr_krylov_options` of the header.
      integer(c_size_t) :: size = 0
      integer(c_int) :: max_dimension = 0
      integer(c_int) :: orthogonalization = 0
      integer(c_int) :: max_restarts = 5
      real(c_double) :: tolerance = 0.05_c_double
   end type krylov_options_c

   type, bind(C) :: ilu_options_c
   !! `daskr_ilu_options` of the header.
      integer(c_size_t) :: size = 0
      integer(c_int) :: ml = 0
      integer(c_int) :: mu = 0
      integer(c_int) :: lenpfac = 0
      integer(c_int) :: lenplufac = 0
      integer(c_int) :: method = 1
      integer(c_int) :: lfil = 0
      integer(c_int) :: reorder = 0
      integer(c_int) :: row_norm = 1
      integer(c_int) :: norm_type = 0
      integer(c_int) :: scale_columns = 0
      real(c_double) :: tolilut = 1.0e-3_c_double
      real(c_double) :: permtol = 0
   end type ilu_options_c

   type, bind(C) :: newton_system_c
   !! `daskr_newton_system` of the header: a [[newton_system]].
      integer(c_int) :: neq = 0
      real(c_double) :: t = 0
      real(c_double) :: cj = 0
      real(c_double) :: h = 0
      real(c_double) :: tolerance = 0
      type(c_ptr) :: y = c_null_ptr
      type(c_ptr) :: ydot = c_null_ptr
      type(c_ptr) :: residual = c_null_ptr
      type(c_ptr) :: weights = c_null_ptr
      type(c_ptr) :: data = c_null_ptr
      integer(c_int) :: iterations = 0
      integer(c_int) :: preconditioner_solves = 0
      type(c_ptr) :: internal = c_null_ptr
         !! The [[newton_system]].
   end type newton_system_c

   type, bind(C) :: solver_functions_c
   !! `daskr_user_solver_functions` of the header.
      integer(c_size_t) :: size = 0
         !! `sizeof` of the structure of the program.
      integer(c_int) :: iterative = 0
      real(c_double) :: tolerance = 0
      type(c_funptr) :: initialize = c_null_funptr
         !! `solver_initialize_c`.
      type(c_funptr) :: setup = c_null_funptr
         !! `solver_setup_c`.
      type(c_funptr) :: solve = c_null_funptr
         !! `solver_solve_c`.
      type(c_funptr) :: precondition = c_null_funptr
         !! `solver_solve_c`.
      type(c_funptr) :: destroy = c_null_funptr
         !! `solver_destroy_c`.
   end type solver_functions_c

   type, bind(C) :: preconditioner_functions_c
   !! `daskr_user_preconditioner_functions` of the header.
      integer(c_size_t) :: size = 0
         !! `sizeof` of the structure of the program.
      type(c_funptr) :: initialize = c_null_funptr
         !! `solver_initialize_c`.
      type(c_funptr) :: setup = c_null_funptr
         !! `solver_setup_c`.
      type(c_funptr) :: solve = c_null_funptr
         !! `solver_solve_c`.
      type(c_funptr) :: destroy = c_null_funptr
         !! `solver_destroy_c`.
   end type preconditioner_functions_c

   type, bind(C) :: matrix_c
   !! `daskr_matrix` of the header.
      integer(c_int) :: neq = 0
      integer(c_int) :: ml = 0
      integer(c_int) :: mu = 0
      integer(c_int) :: ld = 0
      type(c_ptr) :: values = c_null_ptr
      type(c_ptr) :: pivots = c_null_ptr
   end type matrix_c

   type, bind(C) :: matrix_functions_c
   !! `daskr_user_matrix_functions` of the header.
      integer(c_size_t) :: size = 0
         !! `sizeof` of the structure of the program.
      type(c_funptr) :: initialize = c_null_funptr
         !! `matrix_initialize_c`.
      type(c_funptr) :: factorize = c_null_funptr
         !! `matrix_factorize_c`.
      type(c_funptr) :: solve = c_null_funptr
         !! `matrix_solve_c`.
      type(c_funptr) :: destroy = c_null_funptr
         !! `solver_destroy_c`.
   end type matrix_functions_c

   type, bind(C) :: sparse_matrix_c
   !! `daskr_sparse_matrix` of the header.
      integer(c_int) :: neq = 0
      integer(c_int) :: nnz = 0
      type(c_ptr) :: colptr = c_null_ptr
      type(c_ptr) :: rowind = c_null_ptr
      type(c_ptr) :: values = c_null_ptr
   end type sparse_matrix_c

   type, bind(C) :: sparse_functions_c
   !! `daskr_user_sparse_functions` of the header.
      integer(c_size_t) :: size = 0
         !! `sizeof` of the structure of the program.
      type(c_funptr) :: initialize = c_null_funptr
         !! `matrix_initialize_c`.
      type(c_funptr) :: factorize = c_null_funptr
         !! `sparse_factorize_c`.
      type(c_funptr) :: solve = c_null_funptr
         !! `sparse_solve_c`.
      type(c_funptr) :: destroy = c_null_funptr
         !! `solver_destroy_c`.
   end type sparse_functions_c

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

      impure function sparse_jac_c(neq, t, y, ydot, cj, nnz, values, data) &
         result(ierr) bind(C)
      !! `daskr_sparse_jac_fn`.
         import :: c_double, c_int, c_ptr
         integer(c_int), value :: neq
         real(c_double), value :: t
         real(c_double), intent(in) :: y(*)
         real(c_double), intent(in) :: ydot(*)
         real(c_double), value :: cj
         integer(c_int), value :: nnz
         real(c_double), intent(inout) :: values(*)
         type(c_ptr), value :: data
         integer(c_int) :: ierr
      end function sparse_jac_c

      impure function roots_c(neq, t, y, ydot, nroots, rval, data) result(ierr) bind(C)
      !! `daskr_roots_fn`.
         import :: c_double, c_int, c_ptr
         integer(c_int), value :: neq
         real(c_double), value :: t
         real(c_double), intent(in) :: y(*)
         real(c_double), intent(in) :: ydot(*)
         integer(c_int), value :: nroots
         real(c_double), intent(inout) :: rval(*)
         type(c_ptr), value :: data
         integer(c_int) :: ierr
      end function roots_c

      impure function solver_initialize_c(neq, data, memory) result(ierr) bind(C)
      !! `initialize` of `daskr_user_solver_functions` and
      !! `daskr_user_preconditioner_functions`.
         import :: c_int, c_ptr
         integer(c_int), value :: neq
         type(c_ptr), value :: data
         type(c_ptr), intent(inout) :: memory
         integer(c_int) :: ierr
      end function solver_initialize_c

      impure function solver_setup_c(system, memory) result(ierr) bind(C)
      !! `setup` of `daskr_user_solver_functions` and
      !! `daskr_user_preconditioner_functions`.
         import :: c_int, c_ptr, newton_system_c
         type(newton_system_c), intent(inout) :: system
         type(c_ptr), value :: memory
         integer(c_int) :: ierr
      end function solver_setup_c

      impure function solver_solve_c(system, b, memory) result(ierr) bind(C)
      !! `solve` and `precondition` of `daskr_user_solver_functions`, `solve` of
      !! `daskr_user_preconditioner_functions`.
         import :: c_double, c_int, c_ptr, newton_system_c
         type(newton_system_c), intent(inout) :: system
         real(c_double), intent(inout) :: b(*)
         type(c_ptr), value :: memory
         integer(c_int) :: ierr
      end function solver_solve_c

      impure function matrix_initialize_c(matrix, data, memory) result(ierr) bind(C)
      !! `initialize` of `daskr_user_matrix_functions` and `daskr_user_sparse_functions`.
         import :: c_int, c_ptr
         type(c_ptr), value :: matrix
            !! A [[matrix_c]] or [[sparse_matrix_c]].
         type(c_ptr), value :: data
         type(c_ptr), intent(inout) :: memory
         integer(c_int) :: ierr
      end function matrix_initialize_c

      impure function matrix_factorize_c(matrix, memory) result(ierr) bind(C)
      !! `factorize` of `daskr_user_matrix_functions`.
         import :: c_int, c_ptr, matrix_c
         type(matrix_c), intent(in) :: matrix
         type(c_ptr), value :: memory
         integer(c_int) :: ierr
      end function matrix_factorize_c

      impure function matrix_solve_c(matrix, b, memory) result(ierr) bind(C)
      !! `solve` of `daskr_user_matrix_functions`.
         import :: c_double, c_int, c_ptr, matrix_c
         type(matrix_c), intent(in) :: matrix
         real(c_double), intent(inout) :: b(*)
         type(c_ptr), value :: memory
         integer(c_int) :: ierr
      end function matrix_solve_c

      impure function sparse_factorize_c(matrix, memory) result(ierr) bind(C)
      !! `factorize` of `daskr_user_sparse_functions`.
         import :: c_int, c_ptr, sparse_matrix_c
         type(sparse_matrix_c), intent(in) :: matrix
         type(c_ptr), value :: memory
         integer(c_int) :: ierr
      end function sparse_factorize_c

      impure function sparse_solve_c(matrix, b, memory) result(ierr) bind(C)
      !! `solve` of `daskr_user_sparse_functions`.
         import :: c_double, c_int, c_ptr, sparse_matrix_c
         type(sparse_matrix_c), intent(in) :: matrix
         real(c_double), intent(inout) :: b(*)
         type(c_ptr), value :: memory
         integer(c_int) :: ierr
      end function sparse_solve_c

      impure subroutine solver_destroy_c(memory) bind(C)
      !! `destroy` of `daskr_user_solver_functions` and
      !! `daskr_user_preconditioner_functions`.
         import :: c_ptr
         type(c_ptr), value :: memory
      end subroutine solver_destroy_c

   end interface

   integer, parameter :: MSG_LEN = DASKR_MESSAGE_LEN + 1
      !! Length of the message buffer, with the terminating null character.

   type :: c_memory
   !! Memory of a linear solver or preconditioner of the user: the last argument of its
   !! functions. The types with this component have a final procedure that calls
   !! `release`. Only the object for which `initialize` created the memory releases it,
   !! not a copy of this object: the compiler can make one, and finalize both (gfortran
   !! does, for the result of a function).
      type(c_ptr) :: data = c_null_ptr
         !! Data of the constructor.
      type(c_ptr) :: pointer = c_null_ptr
      type(c_ptr) :: owner = c_null_ptr
         !! Address of the object for which `initialize` of the user created `pointer`;
         !! else `c_null_ptr`.
      type(c_funptr) :: destroy = c_null_funptr
         !! `solver_destroy_c` for the memory that is owned.
   contains
      procedure :: create => c_memory_create
      procedure :: release => c_memory_release
   end type c_memory

   type, extends(base_preconditioner) :: c_preconditioner
   !! Preconditioner with the C functions of the user.
      type(preconditioner_functions_c) :: functions
      type(c_memory) :: memory
   contains
      procedure :: initialize => c_preconditioner_initialize
      procedure :: setup => c_preconditioner_setup
      procedure :: solve => c_preconditioner_solve
      final :: c_preconditioner_final
   end type c_preconditioner

   type, extends(base_linear_solver) :: c_linear_solver
   !! Linear solver with the C functions of the user.
      type(solver_functions_c) :: functions
      type(c_memory) :: memory
   contains
      procedure :: initialize => c_linear_solver_initialize
      procedure :: setup => c_linear_solver_setup
      procedure :: solve => c_linear_solver_solve
      procedure :: precondition => c_linear_solver_precondition
      final :: c_linear_solver_final
   end type c_linear_solver

   type, extends(dense_solver) :: c_dense_solver
   !! Dense solver with the factorization of the user, in C.
      type(matrix_functions_c) :: functions
      type(c_memory) :: memory
   contains
      procedure :: initialize => c_dense_solver_initialize
      procedure :: factorize => c_dense_solver_factorize
      procedure :: backsolve => c_dense_solver_backsolve
      final :: c_dense_solver_final
   end type c_dense_solver

   type, extends(banded_solver) :: c_banded_solver
   !! Banded solver with the factorization of the user, in C.
      type(matrix_functions_c) :: functions
      type(c_memory) :: memory
   contains
      procedure :: initialize => c_banded_solver_initialize
      procedure :: factorize => c_banded_solver_factorize
      procedure :: backsolve => c_banded_solver_backsolve
      final :: c_banded_solver_final
   end type c_banded_solver

   type, extends(sparse_solver) :: c_sparse_solver
   !! Sparse solver with the factorization of the user, in C. The solvers of `extras` with a
   !! library of C extend it: their `analyze` calls `set_functions`, and then that of this
   !! type.
      type(sparse_functions_c), private :: functions
      type(c_memory), private :: memory
      integer(c_int), allocatable, private :: colptr0(:)
         !! `colptr`, from 0.
      integer(c_int), allocatable, private :: rowind0(:)
         !! `rowind`, from 0.
   contains
      procedure :: set_functions => c_sparse_solver_set_functions
      procedure :: clone => c_sparse_solver_clone
      procedure :: analyze => c_sparse_solver_analyze
      procedure :: factorize => c_sparse_solver_factorize
      procedure :: backsolve => c_sparse_solver_backsolve
      final :: c_sparse_solver_final
   end type c_sparse_solver

   type :: linear_solver_handle
   !! What a `daskr_linear_solver *` points to.
      class(base_linear_solver), allocatable :: solver
         !! If it has a routine `jac`, that is `ctx_jac` or `ctx_sparse_jac`, which
         !! calls `jac`.
      type(c_funptr) :: jac = c_null_funptr
         !! [[jac_c]] or [[sparse_jac_c]]; else `c_null_funptr`.
      logical :: legal_size = .true.
         !! `size` of the options, also of those of the preconditioner, was right.
   end type linear_solver_handle

   type :: preconditioner_handle
   !! What a `daskr_preconditioner *` points to.
      class(base_preconditioner), allocatable :: preconditioner
      logical :: legal_size = .true.
         !! `size` of the options was right.
   end type preconditioner_handle

   type :: capi_context
   !! What a handle of the C API points to. Allocated by `daskr_create`, released by
   !! `daskr_destroy`; its address never changes, because the solver stores it in the
   !! `data` of its callbacks.
      type(daskr_solver) :: solver
      type(c_funptr) :: res = c_null_funptr
         !! [[res_c]] of the user.
      type(c_funptr) :: roots = c_null_funptr
         !! [[roots_c]] of the user.
      type(c_funptr) :: jac = c_null_funptr
         !! [[jac_c]] or [[sparse_jac_c]] of the user.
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
   integer, parameter :: NCODES = 23
   integer, parameter :: CODES(NCODES) = [DASKR_SUCCESS, DASKR_STEP_TAKEN, &
      DASKR_TSTOP_REACHED, DASKR_TOUT_REACHED, DASKR_INITIAL_CONDITIONS, &
      DASKR_ROOT_FOUND, DASKR_TOO_MANY_STEPS, DASKR_TOO_MUCH_ACCURACY, &
      DASKR_ZERO_WEIGHT, DASKR_PRECONDITIONER_FAILED, DASKR_ERROR_TEST_FAILED, &
      DASKR_CONVERGENCE_FAILED, DASKR_SINGULAR_MATRIX, &
      DASKR_CONVERGENCE_AND_ERROR_TEST_FAILED, DASKR_CALLBACK_RECOVERABLE, &
      DASKR_CALLBACK_STOP, DASKR_INITIAL_CONDITIONS_FAILED, DASKR_PSOLVE_FAILED, &
      DASKR_KRYLOV_FAILED, DASKR_PRECONDITIONER_SPACE, DASKR_ROOTS_FAILED, &
      DASKR_ILLEGAL_INPUT, &
      DASKR_OUT_OF_MEMORY]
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
       'DASKR_PRECONDITIONER_SPACE'//c_null_char, &
       'DASKR_ROOTS_FAILED'//c_null_char, &
       'DASKR_ILLEGAL_INPUT'//c_null_char, 'DASKR_OUT_OF_MEMORY'//c_null_char]
   character(kind=c_char, len=8), target :: unknown_name = 'unknown'//c_null_char
      !! Result of `daskr_status_string` for a value that is not a code. Read-only.
   character(kind=c_char, len=20), target :: version_text = DASKR_VERSION//c_null_char
   character(kind=c_char, len=40), target :: null_handle_message = &
      'illegal input: the handle is NULL'//c_null_char
      !! Result of `daskr_message` for a NULL handle. Read-only.

   interface

      impure function memcpy(dst, src, n) result(r) bind(C, name='memcpy')
      !! That of C. (Fortran pointers of another type to the same memory would not do: the
      !! compiler can assume that they do not overlap with the structure.)
         import :: c_ptr, c_size_t
         type(c_ptr), value :: dst
         type(c_ptr), value :: src
         integer(c_size_t), value :: n
         type(c_ptr) :: r
      end function memcpy

   end interface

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
      call c_f_procpointer(ctx%res, f)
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
      call c_f_procpointer(ctx%jac, f)
      ierr = f(int(neq, c_int), t, y, ydot, cj, int(ldpd, c_int), pd, ctx%data)
   end subroutine ctx_jac

   impure subroutine ctx_sparse_jac(neq, t, y, ydot, cj, nnz, values, ierr, data)
   !! `sparse_jac_t` that calls the `jac` of the user.
      integer, intent(in) :: neq
      real(dp), intent(in) :: t
      real(dp), intent(in) :: y(neq)
      real(dp), intent(in) :: ydot(neq)
      real(dp), intent(in) :: cj
      integer, intent(in) :: nnz
      real(dp), intent(out) :: values(nnz)
      integer, intent(inout) :: ierr
      type(c_ptr), value :: data

      type(capi_context), pointer :: ctx
      procedure(sparse_jac_c), pointer :: f

      call c_f_pointer(data, ctx)
      call c_f_procpointer(ctx%jac, f)
      values = 0
      ierr = f(int(neq, c_int), t, y, ydot, cj, int(nnz, c_int), values, ctx%data)
   end subroutine ctx_sparse_jac

   impure subroutine c_memory_create(self, initialize, destroy, neq, ierr, matrix)
   !! Calls the `initialize` of the user. Without it, the memory is `data`.
      class(c_memory), intent(inout), target :: self
      type(c_funptr), intent(in) :: initialize
         !! `solver_initialize_c`, or `matrix_initialize_c` if `matrix` is present; or
         !! `c_null_funptr`.
      type(c_funptr), intent(in) :: destroy
         !! `solver_destroy_c`, or `c_null_funptr`.
      integer, intent(in) :: neq
      integer, intent(out) :: ierr
         !! `0`: success; `1`: out of memory; `-1`: illegal.
      type(c_ptr), intent(in), optional :: matrix
         !! A [[matrix_c]] or [[sparse_matrix_c]].

      procedure(solver_initialize_c), pointer :: f
      procedure(matrix_initialize_c), pointer :: f_matrix

      ierr = 0
      call self%release()
      self%pointer = self%data
      if (.not. c_associated(initialize)) return
      self%pointer = c_null_ptr
      if (present(matrix)) then
         call c_f_procpointer(initialize, f_matrix)
         ierr = f_matrix(matrix, self%data, self%pointer)
      else
         call c_f_procpointer(initialize, f)
         ierr = f(int(neq, c_int), self%data, self%pointer)
      end if
      if (ierr > 0) ierr = 1
      if (ierr < 0) ierr = -1
      if (ierr == 0) self%owner = c_loc(self%data)
      self%destroy = destroy
   end subroutine c_memory_create

   impure subroutine c_memory_release(self)
   !! Calls the `destroy` of the user for the memory that `initialize` created, unless
   !! `self` is a copy of the object that owns it.
      class(c_memory), intent(inout), target :: self

      procedure(solver_destroy_c), pointer :: f

      if (c_associated(self%owner, c_loc(self%data)) &
          .and. c_associated(self%destroy)) then
         call c_f_procpointer(self%destroy, f)
         call f(self%pointer)
      end if
      self%pointer = c_null_ptr
      self%owner = c_null_ptr
   end subroutine c_memory_release

   impure subroutine c_preconditioner_initialize(self, neq, ierr)
   !! Calls the `initialize` of the user.
      class(c_preconditioner), intent(inout) :: self
      integer, intent(in) :: neq
      integer, intent(out) :: ierr

      self%has_setup = c_associated(self%functions%setup)
      call self%memory%create(self%functions%initialize, self%functions%destroy, neq, ierr)
   end subroutine c_preconditioner_initialize

   impure subroutine c_preconditioner_setup(self, system, ierr)
   !! Calls the `setup` of the user, if there is one.
      class(c_preconditioner), intent(inout) :: self
      type(newton_system), intent(inout) :: system
      integer, intent(out) :: ierr

      call call_setup(self%functions%setup, self%memory%pointer, system, ierr)
   end subroutine c_preconditioner_setup

   impure subroutine c_preconditioner_solve(self, system, b, ierr)
   !! Calls the `solve` of the user. The counts of iterations are those of the linear solver.
      class(c_preconditioner), intent(inout) :: self
      type(newton_system), intent(inout) :: system
      real(dp), intent(inout) :: b(system%neq)
      integer, intent(out) :: ierr

      integer :: iterations, preconditioner_solves

      iterations = system%iterations
      preconditioner_solves = system%preconditioner_solves
      call call_solve(self%functions%solve, self%memory%pointer, system, b, ierr)
      system%iterations = iterations
      system%preconditioner_solves = preconditioner_solves
   end subroutine c_preconditioner_solve

   impure subroutine c_preconditioner_final(self)
   !! Release the memory of the user.
      type(c_preconditioner), intent(inout) :: self

      call self%memory%release()
   end subroutine c_preconditioner_final

   impure subroutine c_linear_solver_initialize(self, neq, ierr)
   !! Calls the `initialize` of the user.
      class(c_linear_solver), intent(inout) :: self
      integer, intent(in) :: neq
      integer, intent(out) :: ierr

      self%iterative = self%functions%iterative /= 0
      self%has_setup = c_associated(self%functions%setup)
      ! (A NaN is copied, too: it is illegal)
      if (.not. abs(self%functions%tolerance) <= 0) then
         self%tolerance = self%functions%tolerance
      end if
      call self%memory%create(self%functions%initialize, self%functions%destroy, neq, ierr)
   end subroutine c_linear_solver_initialize

   impure subroutine c_linear_solver_setup(self, system, ierr)
   !! Calls the `setup` of the user, if there is one.
      class(c_linear_solver), intent(inout) :: self
      type(newton_system), intent(inout) :: system
      integer, intent(out) :: ierr

      call call_setup(self%functions%setup, self%memory%pointer, system, ierr)
   end subroutine c_linear_solver_setup

   impure subroutine c_linear_solver_solve(self, system, b, ierr)
   !! Calls the `solve` of the user.
      class(c_linear_solver), intent(inout) :: self
      type(newton_system), intent(inout) :: system
      real(dp), intent(inout) :: b(system%neq)
      integer, intent(out) :: ierr

      call call_solve(self%functions%solve, self%memory%pointer, system, b, ierr)
   end subroutine c_linear_solver_solve

   impure subroutine c_linear_solver_precondition(self, system, b, ierr)
   !! Calls the `precondition` of the user, or `solve` if there is none.
      class(c_linear_solver), intent(inout) :: self
      type(newton_system), intent(inout) :: system
      real(dp), intent(inout) :: b(system%neq)
      integer, intent(out) :: ierr

      type(c_funptr) :: f

      f = self%functions%precondition
      if (.not. c_associated(f)) f = self%functions%solve
      call call_solve(f, self%memory%pointer, system, b, ierr)
   end subroutine c_linear_solver_precondition

   impure subroutine c_dense_solver_initialize(self, neq, ierr)
   !! Allocates the matrix, and calls the `initialize` of the user.
      class(c_dense_solver), intent(inout) :: self
      integer, intent(in) :: neq
      integer, intent(out) :: ierr

      type(matrix_c), target :: matrix

      call self%dense_solver%initialize(neq, ierr)
      if (ierr /= 0) return
      matrix = matrix_view(self%matrix, self%pivots, neq - 1, neq - 1)
      call self%memory%create(self%functions%initialize, self%functions%destroy, neq, &
                              ierr, c_loc(matrix))
   end subroutine c_dense_solver_initialize

   impure subroutine c_dense_solver_factorize(self, ierr)
      class(c_dense_solver), intent(inout) :: self
      integer, intent(out) :: ierr

      type(matrix_c) :: matrix
      integer :: n

      n = size(self%matrix, 2)
      matrix = matrix_view(self%matrix, self%pivots, n - 1, n - 1)
      call call_factorize(self%functions%factorize, matrix, self%memory%pointer, ierr)
   end subroutine c_dense_solver_factorize

   impure subroutine c_dense_solver_backsolve(self, b, ierr)
      class(c_dense_solver), intent(inout) :: self
      real(dp), intent(inout) :: b(:)
      integer, intent(out) :: ierr

      type(matrix_c) :: matrix
      integer :: n

      n = size(self%matrix, 2)
      matrix = matrix_view(self%matrix, self%pivots, n - 1, n - 1)
      call call_backsolve(self%functions%solve, matrix, self%memory%pointer, b, ierr)
   end subroutine c_dense_solver_backsolve

   impure subroutine c_dense_solver_final(self)
   !! Release the memory of the user.
      type(c_dense_solver), intent(inout) :: self

      call self%memory%release()
   end subroutine c_dense_solver_final

   impure subroutine c_banded_solver_initialize(self, neq, ierr)
   !! Allocates the matrix, and calls the `initialize` of the user.
      class(c_banded_solver), intent(inout) :: self
      integer, intent(in) :: neq
      integer, intent(out) :: ierr

      type(matrix_c), target :: matrix

      call self%banded_solver%initialize(neq, ierr)
      if (ierr /= 0) return
      matrix = matrix_view(self%matrix, self%pivots, self%ml, self%mu)
      call self%memory%create(self%functions%initialize, self%functions%destroy, neq, &
                              ierr, c_loc(matrix))
   end subroutine c_banded_solver_initialize

   impure subroutine c_banded_solver_factorize(self, ierr)
      class(c_banded_solver), intent(inout) :: self
      integer, intent(out) :: ierr

      type(matrix_c) :: matrix

      matrix = matrix_view(self%matrix, self%pivots, self%ml, self%mu)
      call call_factorize(self%functions%factorize, matrix, self%memory%pointer, ierr)
   end subroutine c_banded_solver_factorize

   impure subroutine c_banded_solver_backsolve(self, b, ierr)
      class(c_banded_solver), intent(inout) :: self
      real(dp), intent(inout) :: b(:)
      integer, intent(out) :: ierr

      type(matrix_c) :: matrix

      matrix = matrix_view(self%matrix, self%pivots, self%ml, self%mu)
      call call_backsolve(self%functions%solve, matrix, self%memory%pointer, b, ierr)
   end subroutine c_banded_solver_backsolve

   impure subroutine c_banded_solver_final(self)
   !! Release the memory of the user.
      type(c_banded_solver), intent(inout) :: self

      call self%memory%release()
   end subroutine c_banded_solver_final

   impure function matrix_view(values, pivots, ml, mu) result(matrix)
   !! The structure of C for the matrix of a dense or banded solver (see `make_matrix`).
      real(dp), intent(in), contiguous, target :: values(:, :)
      integer, intent(in), contiguous, target :: pivots(:)
      integer, intent(in) :: ml
      integer, intent(in) :: mu
      type(matrix_c) :: matrix

      matrix%neq = size(values, 2)
      matrix%ml = ml
      matrix%mu = mu
      matrix%ld = size(values, 1)
      matrix%values = c_loc(values)
      matrix%pivots = c_loc(pivots)
   end function matrix_view

   impure subroutine call_factorize(fn, matrix, memory, ierr)
   !! Calls the `matrix_factorize_c` `fn`.
      type(c_funptr), intent(in) :: fn
      type(matrix_c), intent(in) :: matrix
      type(c_ptr), intent(in) :: memory
      integer, intent(out) :: ierr

      procedure(matrix_factorize_c), pointer :: f

      call c_f_procpointer(fn, f)
      ierr = f(matrix, memory)
   end subroutine call_factorize

   impure subroutine call_backsolve(fn, matrix, memory, b, ierr)
   !! Calls the `matrix_solve_c` `fn`.
      type(c_funptr), intent(in) :: fn
      type(matrix_c), intent(in) :: matrix
      type(c_ptr), intent(in) :: memory
      real(dp), intent(inout) :: b(:)
      integer, intent(out) :: ierr

      procedure(matrix_solve_c), pointer :: f

      call c_f_procpointer(fn, f)
      ierr = f(matrix, b, memory)
   end subroutine call_backsolve

   impure subroutine c_sparse_solver_clone(self, copy, ierr)
   !! Copies the pattern and the functions, but not the memory of the user. An extension with
   !! components of its own needs its own `clone`.
      class(c_sparse_solver), intent(in) :: self
      class(base_linear_solver), allocatable, intent(out) :: copy
      integer, intent(out) :: ierr

      class(c_sparse_solver), allocatable :: new
      integer :: i

      allocate (new, mold=self, stat=ierr)
      if (ierr /= 0) return
      new%jac => self%jac
      new%functions = self%functions
      new%memory%data = self%memory%data
      if (allocated(self%colptr) .and. allocated(self%rowind)) then
         allocate (new%colptr(size(self%colptr)), new%rowind(size(self%rowind)), stat=ierr)
         if (ierr /= 0) return
         do i = 1, size(self%colptr)
            new%colptr(i) = self%colptr(i)
         end do
         do i = 1, size(self%rowind)
            new%rowind(i) = self%rowind(i)
         end do
      end if
      call move_alloc(new, copy)
   end subroutine c_sparse_solver_clone

   pure subroutine c_sparse_solver_set_functions(self, functions)
   !! Sets the functions of C, before `initialize` or in `analyze`.
      class(c_sparse_solver), intent(inout) :: self
      type(sparse_functions_c), intent(in) :: functions

      self%functions = functions
   end subroutine c_sparse_solver_set_functions

   impure subroutine c_sparse_solver_analyze(self, ierr)
   !! Makes the pattern of C, and calls the `initialize` of the user.
      class(c_sparse_solver), intent(inout) :: self
      integer, intent(out) :: ierr

      type(sparse_matrix_c), target :: matrix
      integer :: j

      if (allocated(self%colptr0)) deallocate (self%colptr0)
      if (allocated(self%rowind0)) deallocate (self%rowind0)
      allocate (self%colptr0(size(self%colptr)), self%rowind0(size(self%rowind)), stat=ierr)
      if (ierr /= 0) then
         ierr = 1
         return
      end if
      do j = 1, size(self%colptr)
         self%colptr0(j) = self%colptr(j) - 1
      end do
      do j = 1, size(self%rowind)
         self%rowind0(j) = self%rowind(j) - 1
      end do
      call make_matrix(self, matrix)
      call self%memory%create(self%functions%initialize, self%functions%destroy, &
                              int(matrix%neq), ierr, c_loc(matrix))
   end subroutine c_sparse_solver_analyze

   impure subroutine c_sparse_solver_factorize(self, ierr)
   !! Calls the `factorize` of the user.
      class(c_sparse_solver), intent(inout) :: self
      integer, intent(out) :: ierr

      type(sparse_matrix_c) :: matrix
      procedure(sparse_factorize_c), pointer :: f

      call make_matrix(self, matrix)
      call c_f_procpointer(self%functions%factorize, f)
      ierr = f(matrix, self%memory%pointer)
   end subroutine c_sparse_solver_factorize

   impure subroutine c_sparse_solver_backsolve(self, b, ierr)
   !! Calls the `solve` of the user.
      class(c_sparse_solver), intent(inout) :: self
      real(dp), intent(inout) :: b(:)
      integer, intent(out) :: ierr

      type(sparse_matrix_c) :: matrix
      procedure(sparse_solve_c), pointer :: f

      call make_matrix(self, matrix)
      call c_f_procpointer(self%functions%solve, f)
      ierr = f(matrix, b, self%memory%pointer)
   end subroutine c_sparse_solver_backsolve

   impure subroutine make_matrix(solver, matrix)
   !! The structure of C for the matrix of `solver`. The object is allocated on the heap and
   !! does not move, so that the pointers are valid as long as it exists.
      class(c_sparse_solver), intent(in), target :: solver
      type(sparse_matrix_c), intent(out) :: matrix

      matrix%neq = size(solver%colptr0) - 1
      matrix%nnz = size(solver%rowind0)
      matrix%colptr = c_loc(solver%colptr0)
      if (matrix%nnz == 0) return
      matrix%rowind = c_loc(solver%rowind0)
      matrix%values = c_loc(solver%values)
   end subroutine make_matrix

   impure subroutine c_sparse_solver_final(self)
   !! Release the memory of the user.
      type(c_sparse_solver), intent(inout) :: self

      call self%memory%release()
   end subroutine c_sparse_solver_final

   impure subroutine call_setup(fn, memory, system, ierr)
   !! Calls the `solver_setup_c` `fn`, if there is one.
      type(c_funptr), intent(in) :: fn
      type(c_ptr), intent(in) :: memory
      type(newton_system), intent(inout) :: system
      integer, intent(out) :: ierr

      type(newton_system_c) :: view
      procedure(solver_setup_c), pointer :: f

      ierr = 0
      if (.not. c_associated(fn)) return
      call make_view(system, view)
      call c_f_procpointer(fn, f)
      ierr = f(view, memory)
   end subroutine call_setup

   impure subroutine call_solve(fn, memory, system, b, ierr)
   !! Calls the `solver_solve_c` `fn`, and gives its counts to `system`.
      type(c_funptr), intent(in) :: fn
      type(c_ptr), intent(in) :: memory
      type(newton_system), intent(inout) :: system
      real(dp), intent(inout) :: b(system%neq)
      integer, intent(out) :: ierr

      type(newton_system_c) :: view
      procedure(solver_solve_c), pointer :: f

      call make_view(system, view)
      call c_f_procpointer(fn, f)
      ierr = f(view, b, memory)
      system%iterations = view%iterations
      system%preconditioner_solves = view%preconditioner_solves
   end subroutine call_solve

   impure subroutine make_view(system, view)
   !! The structure of C for `system`. It points to `system`, which must exist as long as
   !! `view` is used.
      type(newton_system), intent(in), target :: system
      type(newton_system_c), intent(out) :: view

      view%neq = system%neq
      view%t = system%t
      view%cj = system%cj
      view%h = system%h
      view%tolerance = system%tolerance
      view%y = c_loc(system%y)
      view%ydot = c_loc(system%ydot)
      if (associated(system%residual)) view%residual = c_loc(system%residual)
      view%weights = c_loc(system%weights)
      call user_data(system%data, view%data)
      view%iterations = system%iterations
      view%preconditioner_solves = system%preconditioner_solves
      view%internal = c_loc(system)
   end subroutine make_view

   impure subroutine user_data(context, data)
   !! Data of the user, from the `data` of the Fortran solver.
      type(c_ptr), intent(in) :: context
      type(c_ptr), intent(out) :: data

      type(capi_context), pointer :: ctx

      call c_f_pointer(context, ctx)
      data = ctx%data
   end subroutine user_data

   impure subroutine c_linear_solver_final(self)
   !! Release the memory of the user.
      type(c_linear_solver), intent(inout) :: self

      call self%memory%release()
   end subroutine c_linear_solver_final

   impure subroutine ctx_roots(neq, t, y, ydot, nroots, rval, ierr, data)
   !! `roots_t` that calls the `roots` of the user.
      integer, intent(in) :: neq
      real(dp), intent(in) :: t
      real(dp), intent(in) :: y(neq)
      real(dp), intent(in) :: ydot(neq)
      integer, intent(in) :: nroots
      real(dp), intent(out) :: rval(nroots)
      integer, intent(inout) :: ierr
      type(c_ptr), value :: data

      type(capi_context), pointer :: ctx
      procedure(roots_c), pointer :: f

      call c_f_pointer(data, ctx)
      call c_f_procpointer(ctx%roots, f)
      ierr = f(int(neq, c_int), t, y, ydot, int(nroots, c_int), rval, ctx%data)
   end subroutine ctx_roots

   ! ---------------------------------------------------------------------------------
   ! State of the handle
   ! ---------------------------------------------------------------------------------

   impure subroutine set_message(ctx, text)
   !! Copies `text` (at most `DASKR_MESSAGE_LEN` characters) to the message buffer.
      type(capi_context), intent(inout) :: ctx
      character(len=*), intent(in) :: text

      integer :: i, n

      ! (Loops: `trim(text)//c_null_char` allocates a temporary string)
      n = min(len_trim(text), len(ctx%message) - 1)
      do i = 1, n
         ctx%message(i:i) = text(i:i)
      end do
      do i = n + 1, len(ctx%message)
         ctx%message(i:i) = c_null_char
      end do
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
   !! Stores an illegal input of the C API (`reason`, with its `text`); `code` is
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

      call reject(ctx, c_illegal_null_pointer, name//' is NULL', code)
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
         call reject(ctx, DASKR_ILLEGAL_REENTRANT_CALL, &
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
                                                 DASKR_ILLEGAL_NOT_INITIALIZED), code)
   end subroutine ready

   ! ---------------------------------------------------------------------------------
   ! Functions of the header
   ! ---------------------------------------------------------------------------------

   pure function daskr_abi_version() result(version) bind(C, name='daskr_abi_version')
   !! `daskr_abi_version`.
      integer(c_int) :: version

      version = ABI_VERSION
   end function daskr_abi_version

   impure function daskr_version_c() result(text) bind(C, name='daskr_version')
   !! `daskr_version`.
      type(c_ptr) :: text

      text = c_loc(version_text)
   end function daskr_version_c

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
      ctx%busy = .true. ! for `destroy` of the user
      deallocate (ctx)
   end subroutine daskr_destroy

   impure subroutine daskr_config_defaults(config, size) &
      bind(C, name='daskr_config_defaults')
   !! `daskr_config_defaults`: the defaults of [[daskr_config]] (Fortran), `ntol = 0`.
      type(c_ptr), value :: config
      integer(c_size_t), value :: size

      type(config_c), target :: c

      if (.not. c_associated(config) .or. size < c_sizeof(size)) return
      c%size = size
      call copy_out(c_loc(c), c_sizeof(c), config, size)
   end subroutine daskr_config_defaults

   impure function daskr_dense_solver(jac) result(h) bind(C, name='daskr_dense_solver')
   !! `daskr_dense_solver`: NULL if memory runs out.
      type(c_funptr), value :: jac
      type(c_ptr) :: h

      type(dense_solver) :: solver

      if (c_associated(jac)) solver%jac => ctx_jac
      h = new_linear_solver(solver, jac)
   end function daskr_dense_solver

   impure function daskr_banded_solver(ml, mu, jac) result(h) &
      bind(C, name='daskr_banded_solver')
   !! `daskr_banded_solver`: NULL if memory runs out.
      integer(c_int), value :: ml
      integer(c_int), value :: mu
      type(c_funptr), value :: jac
      type(c_ptr) :: h

      type(banded_solver) :: solver

      solver%ml = ml
      solver%mu = mu
      if (c_associated(jac)) solver%jac => ctx_jac
      h = new_linear_solver(solver, jac)
   end function daskr_banded_solver

   impure function daskr_krylov_solver(preconditioner, options) result(h) &
      bind(C, name='daskr_krylov_solver')
   !! `daskr_krylov_solver`: NULL if memory runs out.
      type(c_ptr), value :: preconditioner
      type(c_ptr), value :: options
      type(c_ptr) :: h

      type(krylov_solver) :: solver
      type(preconditioner_handle), pointer :: p
      type(krylov_options_c), target :: o
      logical :: legal
      integer :: ierr

      h = c_null_ptr
      legal = .true.
      if (c_associated(options)) then
         call read_options(options, c_loc(o), c_sizeof(o), legal)
         solver%max_dimension = o%max_dimension
         solver%orthogonalization = o%orthogonalization
         solver%max_restarts = o%max_restarts
         solver%tolerance = o%tolerance
      end if
      if (c_associated(preconditioner)) then
         call c_f_pointer(preconditioner, p)
         legal = legal .and. p%legal_size
         call p%preconditioner%clone(solver%preconditioner, ierr)
         if (ierr /= 0) return
      end if
      h = new_linear_solver(solver, c_null_funptr, legal)
      ! (See `release_linear_solver`)
      if (allocated(solver%preconditioner)) deallocate (solver%preconditioner)
   end function daskr_krylov_solver

   impure function daskr_user_dense_solver(jac, functions, data) result(h) &
      bind(C, name='daskr_user_dense_solver')
   !! `daskr_user_dense_solver`: NULL if memory runs out. Without functions, an object
   !! that `daskr_initialize` rejects.
      type(c_funptr), value :: jac
      type(c_ptr), value :: functions
      type(c_ptr), value :: data
      type(c_ptr) :: h

      type(c_dense_solver), target :: solver
      logical :: legal

      call read_functions(functions, c_loc(solver%functions), c_sizeof(solver%functions), &
                          legal)
      solver%memory%data = data
      if (c_associated(jac)) solver%jac => ctx_jac
      h = new_linear_solver(solver, jac, legal)
   end function daskr_user_dense_solver

   impure function daskr_user_banded_solver(ml, mu, jac, functions, data) result(h) &
      bind(C, name='daskr_user_banded_solver')
   !! `daskr_user_banded_solver`: as `daskr_user_dense_solver`.
      integer(c_int), value :: ml
      integer(c_int), value :: mu
      type(c_funptr), value :: jac
      type(c_ptr), value :: functions
      type(c_ptr), value :: data
      type(c_ptr) :: h

      type(c_banded_solver), target :: solver
      logical :: legal

      call read_functions(functions, c_loc(solver%functions), c_sizeof(solver%functions), &
                          legal)
      solver%memory%data = data
      solver%ml = ml
      solver%mu = mu
      if (c_associated(jac)) solver%jac => ctx_jac
      h = new_linear_solver(solver, jac, legal)
   end function daskr_user_banded_solver

   impure function daskr_user_sparse_solver(neq, colptr, rowind, jac, functions, data) &
      result(h) bind(C, name='daskr_user_sparse_solver')
   !! `daskr_user_sparse_solver`: NULL if memory runs out. With an illegal pattern, or
   !! without functions, an object that `daskr_initialize` rejects.
      integer(c_int), value :: neq
      type(c_ptr), value :: colptr
      type(c_ptr), value :: rowind
      type(c_funptr), value :: jac
      type(c_ptr), value :: functions
      type(c_ptr), value :: data
      type(c_ptr) :: h

      type(c_sparse_solver), target :: solver
      integer(c_int), pointer :: cp(:), ri(:)
      integer :: ierr, j, nnz
      logical :: legal, legal_size

      h = c_null_ptr
      call read_functions(functions, c_loc(solver%functions), c_sizeof(solver%functions), &
                          legal_size)
      solver%memory%data = data
      if (c_associated(jac)) solver%jac => ctx_sparse_jac
      if (neq > 0 .and. neq < huge(0) .and. c_associated(colptr) .and. c_associated(rowind)) then
         ! A column has at most `neq` elements: check this before reading the rows
         call c_f_pointer(colptr, cp, [neq + 1])
         legal = cp(1) == 0
         do j = 1, neq
            if (.not. legal) exit
            legal = cp(j + 1) >= cp(j)
            if (legal) legal = cp(j + 1) - cp(j) <= neq
         end do
         if (legal) then
            nnz = cp(neq + 1)
            call c_f_pointer(rowind, ri, [nnz])
            allocate (solver%colptr(neq + 1), solver%rowind(nnz), stat=ierr)
            if (ierr /= 0) return
            ! (Loops: with flang, an array expression can need a temporary array)
            do j = 1, neq + 1
               solver%colptr(j) = cp(j) + 1
            end do
            do j = 1, nnz
               solver%rowind(j) = min(ri(j), huge(0) - 1) + 1
            end do
         end if
      end if
      h = new_linear_solver(solver, jac, legal_size)
   end function daskr_user_sparse_solver

   impure function daskr_user_solver(functions, data) result(h) &
      bind(C, name='daskr_user_solver')
   !! `daskr_user_solver`: NULL if memory runs out. Without functions, `solve` is missing,
   !! which `daskr_initialize` rejects.
      type(c_ptr), value :: functions
      type(c_ptr), value :: data
      type(c_ptr) :: h

      type(c_linear_solver), target :: solver
      logical :: legal

      call read_functions(functions, c_loc(solver%functions), c_sizeof(solver%functions), &
                          legal)
      solver%memory%data = data
      h = new_linear_solver(solver, c_null_funptr, legal)
   end function daskr_user_solver

   impure function daskr_eval_residual(system, y, ydot, r) result(code) &
      bind(C, name='daskr_eval_residual')
   !! `daskr_eval_residual`: [[newton_system]]`%eval_residual`.
      type(newton_system_c), intent(in) :: system
      real(c_double), intent(in) :: y(*)
      real(c_double), intent(in) :: ydot(*)
      real(c_double), intent(inout) :: r(*)
      integer(c_int) :: code

      type(newton_system), pointer :: s
      integer :: ierr

      call c_f_pointer(system%internal, s)
      call s%eval_residual(y, ydot, r, ierr)
      code = ierr
   end function daskr_eval_residual

   impure function new_linear_solver(solver, jac, legal_size) result(h)
   !! A handle with a copy of `solver`; `c_null_ptr` if memory runs out.
      class(base_linear_solver), intent(in) :: solver
      type(c_funptr), intent(in) :: jac
      logical, intent(in), optional :: legal_size
         !! `.false.`: `daskr_initialize` rejects the object, because the `size` of a
         !! structure is wrong.
      type(c_ptr) :: h

      type(linear_solver_handle), pointer :: p
      integer :: ierr

      h = c_null_ptr
      allocate (p, stat=ierr)
      if (ierr /= 0) return
      call solver%clone(p%solver, ierr)
      if (ierr /= 0) then
         deallocate (p)
         return
      end if
      p%jac = jac
      if (present(legal_size)) p%legal_size = legal_size
      h = c_loc(p)
   end function new_linear_solver

   impure subroutine daskr_linear_solver_destroy(linear_solver) &
      bind(C, name='daskr_linear_solver_destroy')
   !! `daskr_linear_solver_destroy`: NULL is ignored.
      type(c_ptr), value :: linear_solver

      type(linear_solver_handle), pointer :: p

      if (.not. c_associated(linear_solver)) return
      call c_f_pointer(linear_solver, p)
      call release_linear_solver(p%solver)
      deallocate (p)
   end subroutine daskr_linear_solver_destroy

   impure subroutine daskr_krylov_options_defaults(options, size) &
      bind(C, name='daskr_krylov_options_defaults')
   !! `daskr_krylov_options_defaults`: the defaults of [[krylov_solver]].
      type(c_ptr), value :: options
      integer(c_size_t), value :: size

      type(krylov_options_c), target :: o

      if (.not. c_associated(options) .or. size < c_sizeof(size)) return
      o%size = size
      call copy_out(c_loc(o), c_sizeof(o), options, size)
   end subroutine daskr_krylov_options_defaults

   impure function daskr_user_preconditioner(functions, data) result(h) &
      bind(C, name='daskr_user_preconditioner')
   !! `daskr_user_preconditioner`: NULL if memory runs out. Without functions, `solve` is
   !! missing, which `daskr_initialize` rejects.
      type(c_ptr), value :: functions
      type(c_ptr), value :: data
      type(c_ptr) :: h

      type(c_preconditioner), target :: preconditioner
      logical :: legal

      call read_functions(functions, c_loc(preconditioner%functions), &
                          c_sizeof(preconditioner%functions), legal)
      preconditioner%memory%data = data
      h = new_preconditioner(preconditioner, legal)
   end function daskr_user_preconditioner

   impure function daskr_banded_preconditioner(ml, mu) result(h) &
      bind(C, name='daskr_banded_preconditioner')
   !! `daskr_banded_preconditioner`: NULL if memory runs out.
      integer(c_int), value :: ml
      integer(c_int), value :: mu
      type(c_ptr) :: h

      type(banded_preconditioner) :: preconditioner

      preconditioner%ml = ml
      preconditioner%mu = mu
      h = new_preconditioner(preconditioner)
   end function daskr_banded_preconditioner

   impure function daskr_ilu_preconditioner(options) result(h) &
      bind(C, name='daskr_ilu_preconditioner')
   !! `daskr_ilu_preconditioner`: NULL if memory runs out. Without options, the default
   !! ones, which `daskr_initialize` rejects.
      type(c_ptr), value :: options
      type(c_ptr) :: h

      type(ilu_preconditioner) :: preconditioner
      type(preconditioner_handle), pointer :: p
      type(ilu_options_c), target :: o
      logical :: legal

      legal = .true.
      if (c_associated(options)) then
         call read_options(options, c_loc(o), c_sizeof(o), legal)
         preconditioner%options%ml = o%ml
         preconditioner%options%mu = o%mu
         preconditioner%options%lenpfac = o%lenpfac
         preconditioner%options%lenplufac = o%lenplufac
         preconditioner%options%method = o%method
         preconditioner%options%lfil = o%lfil
         preconditioner%options%reorder = o%reorder /= 0
         preconditioner%options%row_norm = o%row_norm /= 0
         preconditioner%options%norm_type = o%norm_type
         preconditioner%options%scale_columns = o%scale_columns /= 0
         preconditioner%options%tolilut = o%tolilut
         preconditioner%options%permtol = o%permtol
      end if
      h = new_preconditioner(preconditioner)
      if (c_associated(h)) then
         call c_f_pointer(h, p)
         p%legal_size = legal
      end if
   end function daskr_ilu_preconditioner

   impure function new_preconditioner(preconditioner, legal_size) result(h)
   !! A handle with a copy of `preconditioner`; `c_null_ptr` if memory runs out.
      class(base_preconditioner), intent(in) :: preconditioner
      logical, intent(in), optional :: legal_size
         !! As in `new_linear_solver`.
      type(c_ptr) :: h

      type(preconditioner_handle), pointer :: p
      integer :: ierr

      h = c_null_ptr
      allocate (p, stat=ierr)
      if (ierr /= 0) return
      call preconditioner%clone(p%preconditioner, ierr)
      if (ierr /= 0) then
         deallocate (p)
         return
      end if
      if (present(legal_size)) p%legal_size = legal_size
      h = c_loc(p)
   end function new_preconditioner

   impure subroutine daskr_preconditioner_destroy(preconditioner) &
      bind(C, name='daskr_preconditioner_destroy')
   !! `daskr_preconditioner_destroy`: NULL is ignored.
      type(c_ptr), value :: preconditioner

      type(preconditioner_handle), pointer :: p

      if (.not. c_associated(preconditioner)) return
      call c_f_pointer(preconditioner, p)
      deallocate (p%preconditioner)
      deallocate (p)
   end subroutine daskr_preconditioner_destroy

   impure subroutine daskr_ilu_options_defaults(options, size) &
      bind(C, name='daskr_ilu_options_defaults')
   !! `daskr_ilu_options_defaults`: the defaults of [[ilu_options]].
      type(c_ptr), value :: options
      integer(c_size_t), value :: size

      type(ilu_options_c), target :: o

      if (.not. c_associated(options) .or. size < c_sizeof(size)) return
      o%size = size
      call copy_out(c_loc(o), c_sizeof(o), options, size)
   end subroutine daskr_ilu_options_defaults

   impure function daskr_initialize(s, res, neq, config, roots, nroots, linear_solver, &
                                    data) result(code) bind(C, name='daskr_initialize')
   !! `daskr_initialize`.
      type(c_ptr), value :: s
      type(c_funptr), value :: res
      integer(c_int), value :: neq
      type(c_ptr), value :: config
      type(c_funptr), value :: roots
      integer(c_int), value :: nroots
      type(c_ptr), value :: linear_solver
      type(c_ptr), value :: data
      integer(c_int) :: code

      type(capi_context), pointer :: ctx
      type(config_c), target :: cfg
      type(linear_solver_handle), pointer :: ls
      type(daskr_config) :: fc
      logical :: legal
      type(daskr_status) :: status
      integer :: ierr, n
      character(len=40) :: name

      if (.not. enter(s, ctx, code)) return
      ctx%initialized = .false.
      if (.not. c_associated(config)) then
         call null_pointer(ctx, 'the argument config', code)
         return
      end if
      call read_options(config, c_loc(cfg), c_sizeof(cfg), legal)
      if (.not. legal) then
         call reject(ctx, DASKR_ILLEGAL_SIZE, &
                     'config->size: use daskr_config_defaults()', code)
         return
      end if
      n = neq

      ! Checks that the Fortran API makes first, in its order, before it can read the
      ! configuration
      if (n <= 0) then
         call store(ctx, daskr_status(DASKR_ILLEGAL_INPUT, DASKR_ILLEGAL_NEQ), code)
         return
      end if
      if (nroots < 0) then
         call store(ctx, daskr_status(DASKR_ILLEGAL_INPUT, DASKR_ILLEGAL_NROOTS), code)
         return
      end if
      ls => null()
      if (c_associated(linear_solver)) call c_f_pointer(linear_solver, ls)
      if (associated(ls)) then
         ! (Before the functions: a table with a wrong size was not read)
         if (.not. ls%legal_size) then
            call reject(ctx, DASKR_ILLEGAL_SIZE, 'size of the options (use '// &
                        'daskr_*_options_defaults()) or of the functions (use sizeof) '// &
                        'of the linear solver', code)
            return
         end if
      end if
      if (.not. c_associated(res) .or. (nroots > 0 .and. .not. c_associated(roots)) &
          .or. lacks_function(ls)) then
         call store(ctx, daskr_status(DASKR_ILLEGAL_INPUT, DASKR_ILLEGAL_CALLBACK), code)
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
         call store(ctx, daskr_status(DASKR_ILLEGAL_INPUT, DASKR_ILLEGAL_SIZE), code)
         return
      end if

      call to_fortran_config(cfg, n, fc, ierr)
      if (ierr /= 0) then
         call store(ctx, daskr_status(DASKR_OUT_OF_MEMORY, 0), code)
         return
      end if

      ctx%res = res
      ctx%roots = roots
      ctx%data = data
      ! (`ctx_roots` is called only if `nroots > 0`; then `roots` is checked)
      ctx%busy = .true.
      if (associated(ls)) then
         ctx%jac = ls%jac
         status = ctx%solver%initialize(ctx_res, n, fc, roots=ctx_roots, &
                                        nroots=int(nroots), linear_solver=ls%solver, &
                                        data=c_loc(ctx))
      else
         status = ctx%solver%initialize(ctx_res, n, fc, roots=ctx_roots, &
                                        nroots=int(nroots), data=c_loc(ctx))
      end if
      ctx%busy = .false.
      if (status%code == DASKR_ILLEGAL_INPUT .and. &
          status%detail == DASKR_ILLEGAL_PRECONDITIONER) then
         call find_illegal_option(ls%solver, n, name)
         call reject(ctx, DASKR_ILLEGAL_PRECONDITIONER, &
                     'illegal '//trim(name)//' of the preconditioner', code)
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

   pure function lacks_function(ls) result(yes)
   !! The linear solver or its preconditioner is one of the user, without the required
   !! `solve`; or `destroy` has no `initialize`.
      type(linear_solver_handle), pointer, intent(in) :: ls
      logical :: yes

      yes = .false.
      if (.not. associated(ls)) return
      select type (solver => ls%solver)
      type is (krylov_solver)
         if (.not. allocated(solver%preconditioner)) return
         select type (p => solver%preconditioner)
         type is (c_preconditioner)
            yes = incomplete(p%functions%initialize, p%functions%solve, p%functions%destroy)
         end select
      type is (c_linear_solver)
         yes = incomplete(solver%functions%initialize, solver%functions%solve, &
                          solver%functions%destroy)
      type is (c_dense_solver)
         yes = .not. c_associated(solver%functions%factorize) &
               .or. incomplete(solver%functions%initialize, solver%functions%solve, &
                               solver%functions%destroy)
      type is (c_banded_solver)
         yes = .not. c_associated(solver%functions%factorize) &
               .or. incomplete(solver%functions%initialize, solver%functions%solve, &
                               solver%functions%destroy)
      type is (c_sparse_solver)
         yes = .not. c_associated(solver%functions%factorize) &
               .or. incomplete(solver%functions%initialize, solver%functions%solve, &
                               solver%functions%destroy)
      end select
   end function lacks_function

   pure function incomplete(initialize, solve, destroy) result(yes)
   !! `solve` is missing, or `destroy` has no `initialize`.
      type(c_funptr), intent(in) :: initialize
      type(c_funptr), intent(in) :: solve
      type(c_funptr), intent(in) :: destroy
      logical :: yes

      yes = .not. c_associated(solve) &
            .or. (c_associated(destroy) .and. .not. c_associated(initialize))
   end function incomplete

   impure subroutine copy_out(src, src_size, dst, dst_size)
   !! Copies a structure of the library to the program, which can have been compiled with
   !! another version of the header: an older one, with fewer members, or a newer one, whose
   !! additional members become zero. (New members come at the end.)
      type(c_ptr), intent(in) :: src
      integer(c_size_t), intent(in) :: src_size
      type(c_ptr), intent(in) :: dst
      integer(c_size_t), intent(in) :: dst_size
         !! Sizes in bytes.

      type(c_ptr) :: unused
      character(kind=c_char), pointer :: to(:)
      integer(c_size_t) :: i

      unused = memcpy(dst, src, min(src_size, dst_size))
      call c_f_pointer(dst, to, [dst_size])
      do i = src_size + 1, dst_size
         to(i) = c_null_char
      end do
   end subroutine copy_out

   impure subroutine read_options(src, dst, own, legal)
   !! Copies a structure of options or functions of the program, whose first member is its
   !! size. The members that an older program does not have keep their default values.
   !! Those that this version of the library does not know must be zero.
      type(c_ptr), intent(in) :: src
      type(c_ptr), intent(in) :: dst
         !! Structure of the library, with the default values.
      integer(c_size_t), intent(in) :: own
         !! Size of `dst` in bytes.
      logical, intent(out) :: legal
         !! `.false.`: `size` is wrong, or an unknown member is not zero.

      type(c_ptr) :: unused
      character(kind=c_char), pointer :: from(:)
      integer(c_size_t), pointer :: n
      integer(c_size_t) :: i

      call c_f_pointer(src, n)
      ! (More than 64 kB: `size` was not set. No structure was ever smaller than the lower
      ! limit)
      legal = n >= 4*c_sizeof(n) .and. n <= 65536
      if (.not. legal) return
      unused = memcpy(dst, src, min(n, own))
      call c_f_pointer(src, from, [n])
      do i = own + 1, n
         if (from(i) /= c_null_char) legal = .false.
      end do
   end subroutine read_options

   impure subroutine read_functions(functions, dst, own, legal)
   !! `read_options` for a table of functions. NULL is legal here: the table stays empty,
   !! and `lacks_function` finds this.
      type(c_ptr), intent(in) :: functions
      type(c_ptr), intent(in) :: dst
      integer(c_size_t), intent(in) :: own
      logical, intent(out) :: legal

      legal = .true.
      if (c_associated(functions)) call read_options(functions, dst, own, legal)
   end subroutine read_functions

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

   pure subroutine find_illegal_option(solver, neq, name)
   !! Name of the first illegal option of the preconditioner of `solver`.
      class(base_linear_solver), intent(in) :: solver
      integer, intent(in) :: neq
      character(len=40), intent(out) :: name

      name = 'option'
      select type (solver)
      type is (krylov_solver)
         select type (p => solver%preconditioner)
         type is (banded_preconditioner)
            name = banded_option_name(p%check(neq))
         type is (ilu_preconditioner)
            name = ilu_option_name(p%check(neq))
         end select
      end select
   end subroutine find_illegal_option

   pure function banded_option_name(ierr) result(name)
   !! Option for the `ierr` of `banded_preconditioner%check`.
      integer, intent(in) :: ierr
      character(len=40) :: name

      select case (ierr)
      case (2)
         name = 'ml'
      case (3)
         name = 'mu'
      case default
         name = 'option'
      end select
   end function banded_option_name

   pure function ilu_option_name(ierr) result(name)
   !! Option for the `ierr` of `ilu_preconditioner%check`.
      integer, intent(in) :: ierr
      character(len=40) :: name

      select case (ierr)
      case (1)
         name = 'ml'
      case (2)
         name = 'mu'
      case (3)
         name = 'lenpfac'
      case (4)
         name = 'lenplufac'
      case (5)
         name = 'method'
      case (6)
         name = 'lfil'
      case (9)
         name = 'norm_type'
      case (21)
         name = 'tolilut'
      case (22)
         name = 'permtol'
      case default
         name = 'option'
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
      type(daskr_status) :: status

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
      ctx%busy = .true.
      status = ctx%solver%start(t0, y, yd)
      ctx%busy = .false.
      if (status%code == DASKR_ILLEGAL_INPUT .and. &
          status%detail == DASKR_ILLEGAL_PRECONDITIONER) then
         call reject(ctx, DASKR_ILLEGAL_PRECONDITIONER, &
                     'the preconditioner does not fit the problem', code)
         return
      end if
      call store(ctx, status, code)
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
      type(daskr_status) :: status

      if (.not. enter(s, ctx, code)) return
      call ready(ctx, code, ok)
      if (.not. ok) return
      ! (A null pointer is an absent optional argument)
      nullify (ts, yp, ydp)
      if (c_associated(tstop)) call c_f_pointer(tstop, ts)
      if (c_associated(y)) call c_f_pointer(y, yp, [ctx%neq])
      if (c_associated(ydot)) call c_f_pointer(ydot, ydp, [ctx%neq])
      ctx%busy = .true.
      status = ctx%solver%correct_initial(tout, yp, ydp, tstop=ts)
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
      nullify (ts) ! an absent optional argument
      if (c_associated(tstop)) call c_f_pointer(tstop, ts)

      ctx%busy = .true.
      if (intermediate) then
         status = ctx%solver%step(tout, tl, yp, ydp, tstop=ts, roots=ctx%jroot)
      else
         status = ctx%solver%solve(tout, tl, yp, ydp, tstop=ts, roots=ctx%jroot)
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

   impure function daskr_get_statistics(s, stats, size) &
      result(code) bind(C, name='daskr_get_statistics')
   !! `daskr_get_statistics`. A getter stores the status only if it fails, so that it does
   !! not hide the status of the last integration call (`daskr_message`).
      type(c_ptr), value :: s
      type(c_ptr), value :: stats
      integer(c_size_t), value :: size
      integer(c_int) :: code

      type(capi_context), pointer :: ctx
      logical :: ok
      type(statistics_c), target :: out
      type(daskr_statistics) :: st

      if (.not. enter(s, ctx, code)) return
      call ready(ctx, code, ok)
      if (.not. ok) return
      if (.not. c_associated(stats)) then
         call null_pointer(ctx, 'the argument stats', code)
         return
      end if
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
      call copy_out(c_loc(out), c_sizeof(out), stats, size)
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
         detail = c_illegal_null_handle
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
