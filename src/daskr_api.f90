module daskr_api
!! The solver of the Fortran API: [[daskr_solver]], configured with [[daskr_config]].
!!
!! A program fills a [[daskr_config]], then calls, in this order, `initialize` (gives the
!! problem and the linear solver, checks, allocates), `start` (initial point),
!! optionally `correct_initial`, and `solve` or `step` as often as needed. All of them
!! return a [[daskr_status]]; the library never stops the program, not even if memory
!! runs out: `initialize` and `start`, which allocate, return `DASKR_OUT_OF_MEMORY`, and
!! then the solver is not initialized (`initialize`) or not started (`start`; `solve`,
!! `step` and `correct_initial` need a new `start`). The solver stays valid: it is
!! initialized again with `initialize`, and its memory is released with the object. The
!! numbers are those of the original DASKR for the same options, bit by bit, if
!! DASKR is linked with the norms and the dot product of the library: here, the sums
!! have another order.

   use iso_c_binding, only: c_null_ptr, c_ptr
   use daskr_kinds, only: dp, zero
   use daskr_problem, only: callback_problem, res_t, roots_t
   use daskr_stats, only: daskr_statistics
   use daskr_status_codes, only: daskr_status, DASKR_ILLEGAL_INPUT, &
      DASKR_INITIAL_CONDITIONS, DASKR_OUT_OF_MEMORY, DASKR_ILLEGAL_ATOL, &
      DASKR_ILLEGAL_CALLBACK, DASKR_ILLEGAL_COPY, DASKR_ILLEGAL_HMAX, &
      DASKR_ILLEGAL_IC_AFTER_STEP, &
      DASKR_ILLEGAL_IC_CONTROLS, DASKR_ILLEGAL_CONSTRAINTS, DASKR_ILLEGAL_ALGEBRAIC, &
      DASKR_ILLEGAL_LINEAR_SOLVER, DASKR_ILLEGAL_MAX_ORDER, DASKR_ILLEGAL_NEQ, &
      DASKR_ILLEGAL_NOT_INITIALIZED, DASKR_ILLEGAL_NOT_STARTED, DASKR_ILLEGAL_NROOTS, &
      DASKR_ILLEGAL_OPTION, DASKR_ILLEGAL_RTOL, DASKR_ILLEGAL_SIZE, &
      DASKR_ILLEGAL_TOL_ZERO, DASKR_ILLEGAL_TOUT_EQUAL_T, DASKR_ILLEGAL_Y_CONSTRAINTS, &
      DASKR_ILLEGAL_AFTER_FAILURE, DASKR_ILLEGAL_REENTRANT_CALL, DASKR_ILLEGAL_ML, &
      DASKR_ILLEGAL_ORDER_CHANGE, DASKR_ILLEGAL_MU, DASKR_ILLEGAL_KRYLOV_MAX_DIMENSION, &
      DASKR_ILLEGAL_KRYLOV_ORTHOGONALIZATION, DASKR_ILLEGAL_KRYLOV_MAX_RESTARTS, &
      DASKR_ILLEGAL_KRYLOV_TOLERANCE, DASKR_ILLEGAL_PRECONDITIONER, &
      DASKR_ILLEGAL_NOT_FINITE, DASKR_ILLEGAL_H0, DASKR_ROOT_FOUND, DASKR_STEP_TAKEN, &
      DASKR_TOO_MANY_STEPS, DASKR_TOO_MUCH_ACCURACY
   use daskr_krylov, only: release_linear_solver
   use daskr_linear_solver, only: linear_solver_holder => linear_solver
   use daskr_solver_types, only: base_linear_solver, dense_solver
   use daskr_norms, only: check_initial_constraints
   use daskr_state, only: solver_options, solver_state, solver_state_init, &
      release_state, copy_options, ic_defaults, default_stptol
   implicit none
   private

   public :: daskr_solver, daskr_config, daskr_statistics
   public :: DASKR_IC_NONE, DASKR_IC_ALGEBRAIC, DASKR_IC_Y

   integer, parameter :: DASKR_IC_NONE = 0
      !! The initial values are consistent.
   integer, parameter :: DASKR_IC_ALGEBRAIC = 1
      !! Compute the algebraic components of `y` and the differential ones of `ydot`;
      !! needs `algebraic`.
   integer, parameter :: DASKR_IC_Y = 2
      !! Compute `y` from `ydot`. The Newton iteration solves \(G(t, y, \dot{y}) = 0\)
      !! for `y`: it needs a nonsingular \(\partial G / \partial y\), which semi-explicit
      !! systems with algebraic constraints often do not have (then it fails).
      !! For these, use `DASKR_IC_ALGEBRAIC`.

   type :: daskr_config
   !! Options of the solver. The numerical controls have `0` as default value ("let the
   !! solver choose"). Only `rtol` and `atol` are required.
      real(dp), allocatable :: rtol(:)
         !! Relative tolerance: one value or `neq` values.
      real(dp), allocatable :: atol(:)
         !! Absolute tolerance: one value or `neq` values. If both have one value, the
         !! tolerances are scalar; else a one-value array is expanded.
      real(dp) :: hmax = 0
         !! Maximum absolute step size; `0`: none. Negative is illegal.
      real(dp) :: h0 = 0
         !! Initial step size, with the sign of the direction of integration; `0`:
         !! automatic. The first step is at least the distance from `t0` to the next
         !! number.
      integer :: max_order = 5
         !! Maximum order of the method, `1:5`.
      integer :: max_steps = 500
         !! Maximum number of steps in one call of `solve` or `step`.
      logical :: nonnegative = .false.
         !! All components of the solution must be non-negative, during the
         !! integration: after each converged corrector iteration, negative components
         !! are set to zero if the change is small in the error norm; otherwise the
         !! step is retried with a smaller step size. It applies to all components. The
         !! solutions between two steps, which are interpolated, are limited in the same
         !! way. (`ydot` is not.)
      integer, allocatable :: constraints(:)
         !! If allocated, `neq` sign constraints, one per component: `0` none, `1`
         !! `y >= 0`, `2` `y > 0`, `-1` `y <= 0`, `-2` `y < 0`. They act only on the
         !! calculation of the initial values and on the check of the initial `y`,
         !! not during the integration (see `nonnegative`).
      integer :: initial_conditions = DASKR_IC_NONE
         !! `DASKR_IC_NONE`, `DASKR_IC_ALGEBRAIC` or `DASKR_IC_Y`.
      logical, allocatable :: algebraic(:)
         !! `neq` values: `.true.` for an algebraic component (`id = -1`), `.false.`
         !! for a differential one (`id = 1`). Required if `initial_conditions` is
         !! `DASKR_IC_ALGEBRAIC` or `exclude_algebraic`.
      logical :: exclude_algebraic = .false.
         !! Exclude the algebraic components from the error test. Needed for systems of
         !! index 2 or 3, whose index-2 and index-3 variables (in mechanics: velocities,
         !! accelerations, multipliers) are flagged in `algebraic`. They stay in the
         !! convergence test of the Newton iteration: if they are large or badly
         !! scaled, give them their own absolute tolerances (vector `atol`), or the
         !! iteration may fail to converge, already at the first step.
      integer :: initial_max_iterations = 0
         !! Initial conditions: maximum Newton iterations per Jacobian (`mxnit`); `0`:
         !! 5, or 15 for an iterative linear solver.
      integer :: initial_max_jacobians = 0
         !! Initial conditions: maximum Jacobian evaluations (`mxnj`); `0`: 6, or 2 for
         !! an iterative linear solver.
      integer :: initial_max_h = 0
         !! Initial conditions: maximum values of the artificial step size (`mxnh`);
         !! `0`: 5.
      logical :: initial_line_search = .true.
         !! Initial conditions: use the line search (`lsoff = .not.`).
      real(dp) :: initial_newton_factor = 0
         !! Initial conditions: factor of the convergence test (`epin`); `0`: 0.01.
      real(dp) :: initial_step_tolerance = 0
         !! Initial conditions: tolerance of the step (`stptol`); `0`: the unit roundoff
         !! to the power 0.6667.
   end type daskr_config

   type :: daskr_solver
   !! Solver of systems \(G(t, y, \dot{y}) = 0\). It owns `y` and `ydot`, which `solve`
   !! and `step` copy to the arguments.
   !!
   !! A solver cannot be copied. After `b = a`, the calls of `b` return the reason
   !! `DASKR_ILLEGAL_COPY`, until `initialize`; `a` does not change. This is also so if
   !! `a` is the result of a function. Do not use `allocate (b, source=a)`: it is not an
   !! assignment, and gives no error.
      private
      logical :: initialized = .false.
      logical :: assigned = .false.
         !! `self = other` was executed after the last `initialize`.
      logical :: started = .false.
      logical :: failed = .false.
         !! The last call failed, and the integration cannot go on.
      logical :: busy = .false.
         !! A procedure of the user can be running: its calls of the methods are refused.
      logical :: first_call = .true.
         !! The next call of the solver is a first call (not a continuation).
      logical :: ic_done = .false.
         !! `correct_initial` computed the initial values: the next first call does not
         !! compute them again (DASKR: `info(11) = 0` after `idid = 4`).
      integer :: neq = 0
      integer :: nroots = 0
      type(solver_state) :: state
      type(solver_options) :: options
         !! The options as `initialize` made them; `start` restores them.
      type(callback_problem) :: problem
      real(dp), allocatable :: rtol0(:), atol0(:)
         !! The tolerances of `initialize`, of the length of `rtol`, `atol`.
      real(dp), allocatable :: rtol(:), atol(:)
         !! Current tolerances (raised after `DASKR_TOO_MUCH_ACCURACY`).
      real(dp), allocatable :: y(:), ydot(:)
      integer, allocatable :: jroot(:)
      real(dp) :: t = zero
      class(base_linear_solver), allocatable :: linear_solver
         !! The linear solver that `initialize` received; never used, only copied.
      type(linear_solver_holder) :: current
         !! The copy in use.
   contains
      procedure :: initialize => daskr_solver_initialize
      procedure :: start => daskr_solver_start
      procedure :: correct_initial => daskr_solver_correct_initial
      procedure :: solve => daskr_solver_solve
      procedure :: step => daskr_solver_step
      procedure :: set_max_step => daskr_solver_set_max_step
      procedure :: set_max_order => daskr_solver_set_max_order
      procedure :: statistics => daskr_solver_statistics
      procedure :: tolerances => daskr_solver_tolerances
      procedure :: get_linear_solver => daskr_solver_get_linear_solver
      procedure, private :: assign => daskr_solver_assign
      generic :: assignment(=) => assign
      final :: daskr_solver_final
   end type daskr_solver

contains

   impure function daskr_solver_get_linear_solver(self) result(linear_solver)
   !! The linear solver object in use: the copy of the one that `initialize` received, for
   !! instance to read the counts that it keeps; a [[dense_solver]] if it received none. Not
   !! associated if the solver is not initialized. The actual argument needs the attribute
   !! `target`. The pointer is valid until the next `initialize` or `start`: each of them
   !! makes a new copy of the original object.
      class(daskr_solver), intent(in), target :: self
      class(base_linear_solver), pointer :: linear_solver

      linear_solver => null()
      if (.not. self%initialized) return
      if (allocated(self%current%solver)) linear_solver => self%current%solver
   end function daskr_solver_get_linear_solver

   impure subroutine daskr_solver_final(self)
   !! Release the linear solver (see [[release_linear_solver]]).
      type(daskr_solver), intent(inout) :: self

      call release_linear_solver(self%linear_solver)
   end subroutine daskr_solver_final

   pure function finite(x)
   !! `x` is neither infinite nor a NaN.
      real(dp), intent(in) :: x
      logical :: finite

      finite = abs(x) <= huge(x)
   end function finite

   pure function illegal(reason) result(status)
   !! Status of an illegal input.
      integer, intent(in) :: reason
      type(daskr_status) :: status

      status = daskr_status(DASKR_ILLEGAL_INPUT, reason)
   end function illegal

   impure function daskr_solver_initialize(self, res, neq, config, roots, nroots, &
                                           linear_solver, data) result(status)
   !! Checks the configuration, allocates the solver and prepares it. Calling it again
   !! re-initializes the solver. The procedures must exist as long as the solver uses them:
   !! an internal procedure, until its host returns. If `initialize` returns
   !! `DASKR_OUT_OF_MEMORY` (an allocation failed, or an array would have more than
   !! `huge(0)` elements), the solver is not initialized and holds no memory.
      class(daskr_solver), intent(inout) :: self
      procedure(res_t) :: res
         !! Residual of the problem.
      integer, intent(in) :: neq
         !! Problem size.
      type(daskr_config), intent(in) :: config
         !! Options.
      procedure(roots_t), optional :: roots
         !! Root functions; needs `nroots`.
      integer, intent(in), optional :: nroots
         !! Number of root functions; if positive, it needs `roots`.
      class(base_linear_solver), intent(in), optional :: linear_solver
         !! Linear solver; default: `dense_solver()`, with finite differences. The solver
         !! keeps a copy; `get_linear_solver` gives access to it.
      type(c_ptr), intent(in), optional :: data
         !! User data, passed to all the procedures of the user. Default: `c_null_ptr`.
      type(daskr_status) :: status

      integer :: ierr, nrt

      if (self%busy) then
         status = illegal(DASKR_ILLEGAL_REENTRANT_CALL)
         return
      end if
      self%assigned = .false.
      self%initialized = .false.
      self%started = .false.
      self%failed = .false.
      nrt = 0
      if (present(nroots)) nrt = nroots

      if (neq <= 0) then
         status = illegal(DASKR_ILLEGAL_NEQ)
         return
      end if
      if (neq == huge(0)) then ! `neq + 1` elements are needed
         status = daskr_status(DASKR_OUT_OF_MEMORY, 0)
         return
      end if
      if (nrt < 0) then
         status = illegal(DASKR_ILLEGAL_NROOTS)
         return
      end if
      if ((nrt > 0 .and. .not. present(roots)) &
          .or. (present(roots) .and. .not. present(nroots))) then
         status = illegal(DASKR_ILLEGAL_CALLBACK)
         return
      end if

      call check_config(neq, config, ierr)
      if (ierr /= 0) then
         status = illegal(ierr)
         return
      end if

      ! The allocations can fail, and the linear solver can be illegal; then the solver is
      ! not initialized, and nothing stays allocated.
      self%neq = neq
      self%nroots = nrt
      self%problem%neq = neq
      self%problem%nrt = nrt
      self%problem%res => res
      self%problem%root_functions => null()
      if (present(roots)) self%problem%root_functions => roots
      self%problem%data = c_null_ptr
      if (present(data)) self%problem%data = data
      ! (Procedures of the linear solver run from here on)
      self%busy = .true.
      call release_linear_solver(self%linear_solver)
      if (present(linear_solver)) then
         call linear_solver%clone(self%linear_solver, ierr)
      else
         allocate (dense_solver :: self%linear_solver, stat=ierr)
      end if
      if (ierr == 0) call self%current%init(neq, self%linear_solver, ierr)
      if (ierr == 0) then
         call make_options(neq, config, self%current%iterative, self%options, ierr)
      end if
      if (ierr == 0) then
         if (self%current%iterative) self%options%epli = self%current%solver%tolerance
         call set_vectors(self, config, ierr)
      end if
      if (ierr == 0) call build_state(self, ierr)
      if (ierr /= 0) then
         call release_solver(self)
         self%busy = .false.
         status = solver_failure(ierr)
         return
      end if
      self%t = zero
      self%first_call = .true.
      self%initialized = .true.
      self%busy = .false.
      status = daskr_status()
   end function daskr_solver_initialize

   pure function solver_failure(ierr) result(status)
   !! Status for the nonzero `ierr` of an allocation or of `initialize` of the linear solver:
   !! positive, out of memory; negative, illegal options (`-1`, or the negative of a code
   !! `DASKR_ILLEGAL_*`).
      integer, intent(in) :: ierr
      type(daskr_status) :: status

      if (ierr > 0) then
         status = daskr_status(DASKR_OUT_OF_MEMORY, 0)
         return
      end if
      select case (ierr)
      case (-DASKR_ILLEGAL_ML, -DASKR_ILLEGAL_MU, -DASKR_ILLEGAL_KRYLOV_MAX_DIMENSION, &
            -DASKR_ILLEGAL_KRYLOV_ORTHOGONALIZATION, -DASKR_ILLEGAL_KRYLOV_MAX_RESTARTS, &
            -DASKR_ILLEGAL_KRYLOV_TOLERANCE, -DASKR_ILLEGAL_PRECONDITIONER)
         status = illegal(-ierr)
      case default
         status = illegal(DASKR_ILLEGAL_LINEAR_SOLVER)
      end select
   end function solver_failure

   impure subroutine set_vectors(self, config, ierr)
   !! Allocates the vectors of the solver. The tolerances are those of `config`: a single
   !! value, or `neq` values (if one of `rtol` and `atol` has `neq`, the other one is
   !! expanded); the others are zero.
      type(daskr_solver), intent(inout) :: self
      type(daskr_config), intent(in) :: config
      integer, intent(out) :: ierr
         !! `0` success; `1` out of memory.

      integer :: i, ntol

      call free_vectors(self)
      ntol = 1
      if (self%options%vector_tolerances) ntol = self%neq
      allocate (self%rtol0(ntol), self%atol0(ntol), self%rtol(ntol), self%atol(ntol), &
                self%y(self%neq), self%ydot(self%neq), self%jroot(self%nroots), &
                stat=ierr)
      if (ierr /= 0) then
         ierr = 1
         return
      end if
      do i = 1, ntol
         self%rtol0(i) = config%rtol(min(i, size(config%rtol)))
         self%atol0(i) = config%atol(min(i, size(config%atol)))
      end do
      self%rtol = self%rtol0
      self%atol = self%atol0
      self%y = zero
      self%ydot = zero
      self%jroot = 0
   end subroutine set_vectors

   impure subroutine free_vectors(self)
   !! Deallocates the vectors of the solver that are allocated.
      type(daskr_solver), intent(inout) :: self

      if (allocated(self%rtol0)) deallocate (self%rtol0)
      if (allocated(self%atol0)) deallocate (self%atol0)
      if (allocated(self%rtol)) deallocate (self%rtol)
      if (allocated(self%atol)) deallocate (self%atol)
      if (allocated(self%y)) deallocate (self%y)
      if (allocated(self%ydot)) deallocate (self%ydot)
      if (allocated(self%jroot)) deallocate (self%jroot)
   end subroutine free_vectors

   pure subroutine daskr_solver_assign(self, other)
   !! `self = other`. The linear solver can hold resources that two objects must not
   !! share, such as pointers to the memory of a C library, so that this is an error,
   !! which the next call of `self` returns. (Nothing is released here: in `a = a`,
   !! gfortran can pass a temporary object with the same arrays.)
      class(daskr_solver), intent(inout) :: self
      class(daskr_solver), intent(in) :: other

      self%assigned = .true.
      associate (unused => other)
      end associate
   end subroutine daskr_solver_assign

   impure subroutine release_solver(self)
   !! Frees what a failed initialization allocated: the solver is neither initialized nor
   !! started.
      type(daskr_solver), intent(inout) :: self

      call free_vectors(self)
      call release_state(self%state)
      if (allocated(self%options%ic%icnstr)) deallocate (self%options%ic%icnstr)
      if (allocated(self%options%id)) deallocate (self%options%id)
      call release_linear_solver(self%linear_solver)
      call release_linear_solver(self%current%solver)
      self%initialized = .false.
      self%started = .false.
   end subroutine release_solver

   pure subroutine check_config(neq, config, ierr)
   !! Checks the sizes and the values of `config`. `ierr` is a code `DASKR_ILLEGAL_*`, or
   !! `0`.
      integer, intent(in) :: neq
      type(daskr_config), intent(in) :: config
      integer, intent(out) :: ierr

      logical :: uses_id

      ierr = 0

      ! Sizes
      if (.not. allocated(config%rtol) .or. .not. allocated(config%atol)) then
         ierr = DASKR_ILLEGAL_SIZE
         return
      end if
      if ((size(config%rtol) /= 1 .and. size(config%rtol) /= neq) &
          .or. (size(config%atol) /= 1 .and. size(config%atol) /= neq)) then
         ierr = DASKR_ILLEGAL_SIZE
         return
      end if
      if (allocated(config%constraints)) then
         if (size(config%constraints) /= neq) ierr = DASKR_ILLEGAL_SIZE
      end if
      if (allocated(config%algebraic)) then
         if (size(config%algebraic) /= neq) ierr = DASKR_ILLEGAL_SIZE
      end if
      if (ierr /= 0) return

      ! Options out of range
      if (config%initial_conditions < DASKR_IC_NONE &
          .or. config%initial_conditions > DASKR_IC_Y &
          .or. config%max_steps < 1) then
         ierr = DASKR_ILLEGAL_OPTION
         return
      end if

      if (config%max_order < 1 .or. config%max_order > 5) then
         ierr = DASKR_ILLEGAL_MAX_ORDER
         return
      end if

      ! Initial conditions
      uses_id = config%initial_conditions == DASKR_IC_ALGEBRAIC &
                .or. config%exclude_algebraic
      if (config%initial_conditions /= DASKR_IC_NONE) then
         if (config%initial_max_iterations < 0 .or. config%initial_max_jacobians < 0 &
             .or. config%initial_max_h < 0 &
             .or. .not. (config%initial_newton_factor >= zero) &
             .or. .not. (config%initial_step_tolerance >= zero) &
             .or. .not. finite(config%initial_newton_factor) &
             .or. .not. finite(config%initial_step_tolerance)) then
            ierr = DASKR_ILLEGAL_IC_CONTROLS
            return
         end if
      end if
      if (uses_id .and. .not. allocated(config%algebraic)) then
         ierr = DASKR_ILLEGAL_ALGEBRAIC
         return
      end if

      if (allocated(config%constraints)) then
         if (any(config%constraints < -2 .or. config%constraints > 2)) then
            ierr = DASKR_ILLEGAL_CONSTRAINTS
            return
         end if
      end if
      ! (Written so that NaN is illegal)
      if (.not. (config%hmax >= zero)) then
         ierr = DASKR_ILLEGAL_HMAX
         return
      end if
      if (.not. finite(config%h0)) then
         ierr = DASKR_ILLEGAL_H0
         return
      end if
      call check_tolerances(neq, config%rtol, config%atol, ierr)
   end subroutine check_config

   pure subroutine check_tolerances(neq, rtol, atol, ierr)
   !! No negative element, and not all zero (as DASKR); no NaN and no infinite element.
      integer, intent(in) :: neq
      real(dp), intent(in) :: rtol(:), atol(:)
      integer, intent(out) :: ierr

      integer :: i
      logical :: nonzero
      real(dp) :: atoli, rtoli

      ierr = 0
      nonzero = .false.
      do i = 1, neq
         rtoli = rtol(min(i, size(rtol)))
         atoli = atol(min(i, size(atol)))
         if (rtoli > zero .or. atoli > zero) nonzero = .true.
         if (.not. (rtoli >= zero .and. finite(rtoli))) then
            ierr = DASKR_ILLEGAL_RTOL
            return
         end if
         if (.not. (atoli >= zero .and. finite(atoli))) then
            ierr = DASKR_ILLEGAL_ATOL
            return
         end if
      end do
      if (.not. nonzero) ierr = DASKR_ILLEGAL_TOL_ZERO
   end subroutine check_tolerances

   pure subroutine make_options(neq, config, iterative, opt, ierr)
   !! Translates the (checked) `config` to the internal options. The values are those
   !! that DASKR derives from `info`, `iwork` and `rwork`.
      integer, intent(in) :: neq
      type(daskr_config), intent(in) :: config
      logical, intent(in) :: iterative
         !! The linear solver is an iterative method.
      type(solver_options), intent(out) :: opt
      integer, intent(out) :: ierr
         !! `0` success; `1` out of memory.

      integer :: i, mxnit, mxnj, mxnh
      logical :: uses_id
      real(dp) :: epin

      allocate (opt%ic%icnstr(neq), opt%id(neq), stat=ierr)
      if (ierr /= 0) then
         ierr = 1
         if (allocated(opt%ic%icnstr)) deallocate (opt%ic%icnstr)
         if (allocated(opt%id)) deallocate (opt%id)
         return
      end if
      opt%ic%icnstr = 0
      opt%id = 1
      opt%iterative = iterative

      opt%vector_tolerances = size(config%rtol) /= 1 .or. size(config%atol) /= 1
      opt%use_hmax = config%hmax > zero
      opt%hmax = config%hmax
      opt%h0_given = config%h0 /= zero
      opt%h0 = config%h0
      opt%max_order = config%max_order
      opt%max_steps = config%max_steps
      opt%nonneg = config%nonnegative
      opt%ic%constrained = allocated(config%constraints)
      if (opt%ic%constrained) opt%ic%icnstr = config%constraints
      opt%exclude_algebraic = config%exclude_algebraic
      opt%ic%mode = config%initial_conditions
      uses_id = config%initial_conditions == DASKR_IC_ALGEBRAIC &
                .or. config%exclude_algebraic
      if (uses_id) then
         do i = 1, neq
            if (config%algebraic(i)) opt%id(i) = -1
         end do
         opt%all_differential = .not. any(config%algebraic)
      end if

      ! Initial condition controls; 0 means the default
      call ic_defaults(iterative, mxnit, mxnj, mxnh, epin)
      if (config%initial_max_iterations /= 0) mxnit = config%initial_max_iterations
      if (config%initial_max_jacobians /= 0) mxnj = config%initial_max_jacobians
      if (config%initial_max_h /= 0) mxnh = config%initial_max_h
      if (config%initial_newton_factor /= zero) epin = config%initial_newton_factor
      opt%ic%mxnit = mxnit
      opt%ic%mxnj = mxnj
      opt%ic%mxnh = mxnh
      opt%ic%lsoff = .not. config%initial_line_search
      opt%ic%epin = epin
      opt%ic%stptol = default_stptol()
      if (config%initial_step_tolerance /= zero) then
         opt%ic%stptol = config%initial_step_tolerance
      end if
   end subroutine make_options

   impure subroutine build_state(self, ierr)
   !! Sets the state to zero, with the pristine options. The next call is a first call.
      type(daskr_solver), intent(inout) :: self
      integer, intent(out) :: ierr
         !! `0` success; `1` out of memory (the state is then empty).

      call solver_state_init(self%state, self%neq, self%nroots, &
                             self%options%max_order + 1, &
                             self%options%exclude_algebraic, ierr)
      if (ierr /= 0) return
      call copy_options(self%state%config, self%options)
      self%state%bdf%maxord = self%options%max_order
      self%state%bdf%nonneg = self%options%nonneg
   end subroutine build_state

   impure function daskr_solver_start(self, t0, y0, ydot0) result(status)
   !! Begins an integration at `t0` with the values `y0` and `ydot0`, which the solver
   !! copies. It resets the state, the counters, the tolerances and the options that
   !! `set_max_step` and `set_max_order` changed. The next call of `solve`, `step` or
   !! `correct_initial` is a first call. If it returns `DASKR_OUT_OF_MEMORY`, no
   !! integration is started.
      class(daskr_solver), intent(inout) :: self
      real(dp), intent(in) :: t0
         !! Initial value of the independent variable.
      real(dp), intent(in) :: y0(:)
         !! Initial values of the solution, `neq` elements.
      real(dp), intent(in) :: ydot0(:)
         !! Initial values of the derivative, `neq` elements.
      type(daskr_status) :: status

      integer :: i, ierr
      logical :: ok

      if (self%busy) then
         status = illegal(DASKR_ILLEGAL_REENTRANT_CALL)
         return
      end if
      if (self%assigned) then
         status = illegal(DASKR_ILLEGAL_COPY)
         return
      end if
      if (.not. self%initialized) then
         status = illegal(DASKR_ILLEGAL_NOT_INITIALIZED)
         return
      end if
      if (size(y0) /= self%neq .or. size(ydot0) /= self%neq) then
         status = illegal(DASKR_ILLEGAL_SIZE)
         return
      end if
      ! (A loop: `all(finite(y0))` can need a temporary array, whose allocation can fail)
      ok = finite(t0)
      do i = 1, self%neq
         ok = ok .and. finite(y0(i)) .and. finite(ydot0(i))
      end do
      if (.not. ok) then
         status = illegal(DASKR_ILLEGAL_NOT_FINITE)
         return
      end if
      self%started = .false.
      self%failed = .false.
      self%busy = .true.
      call self%current%init(self%neq, self%linear_solver, ierr)
      self%busy = .false.
      if (ierr == 0) call build_state(self, ierr)
      if (ierr /= 0) then
         status = solver_failure(ierr)
         return
      end if
      self%t = t0
      self%y = y0
      self%ydot = ydot0
      self%rtol = self%rtol0
      self%atol = self%atol0
      self%jroot = 0
      self%first_call = .true.
      self%ic_done = .false.
      self%started = .true.
      status = daskr_status()
   end function daskr_solver_start

   impure function daskr_solver_correct_initial(self, tout, y, ydot, tstop) result(status)
   !! Computes the consistent initial values (a first call that returns after the
   !! calculation). Needs `initial_conditions /= DASKR_IC_NONE`, and no step taken.
   !! Returns `DASKR_INITIAL_CONDITIONS` on success; the next `solve` or `step` is a
   !! first call again, without the calculation of the initial values. Calling it again
   !! computes them again.
      class(daskr_solver), intent(inout) :: self
      real(dp), intent(in) :: tout
         !! Point towards which the integration will go: gives the direction.
      real(dp), intent(inout), optional :: y(:)
         !! The computed `y`, `neq` elements (unchanged on illegal input).
      real(dp), intent(inout), optional :: ydot(:)
         !! The computed `ydot`, `neq` elements (unchanged on illegal input).
      real(dp), intent(in), optional :: tstop
         !! Point that the integration must not pass, as in `solve`: it bounds the first
         !! step size, which the calculation uses.
      type(daskr_status) :: status

      real(dp) :: tstop_

      status = check_ready(self)
      if (status%code /= 0) return
      if (present(y)) then
         if (size(y) /= self%neq) status = illegal(DASKR_ILLEGAL_SIZE)
      end if
      if (present(ydot)) then
         if (size(ydot) /= self%neq) status = illegal(DASKR_ILLEGAL_SIZE)
      end if
      if (status%code /= 0) return
      if (self%options%ic%mode == DASKR_IC_NONE) then
         status = illegal(DASKR_ILLEGAL_OPTION)
         return
      end if
      if (.not. self%first_call) then
         status = illegal(DASKR_ILLEGAL_IC_AFTER_STEP)
         return
      end if
      self%ic_done = .false.
      tstop_ = zero
      if (present(tstop)) tstop_ = tstop
      status = advance(self, tout, present(tstop), tstop_, .false., .true.)
      if (status%code == DASKR_ILLEGAL_INPUT) return
      if (present(y)) y = self%y
      if (present(ydot)) ydot = self%ydot
   end function daskr_solver_correct_initial

   impure function daskr_solver_solve(self, tout, t, y, ydot, tstop, roots) result(status)
   !! Integrates to `tout`, and returns there, or when a root is found (see the code of the
   !! status). On `DASKR_ILLEGAL_INPUT`, `t`, `y`, `ydot` and `roots` are unchanged.
   !!
   !! To go on, call it again; after `DASKR_TOO_MANY_STEPS` and `DASKR_TOO_MUCH_ACCURACY`
   !! too. After any other failure, the integration has ended, and the next call returns
   !! illegal input until `start` is called.
      class(daskr_solver), intent(inout) :: self
      real(dp), intent(in) :: tout
         !! Point where the solution is wanted.
      real(dp), intent(inout) :: t
         !! Point reached (`intent(inout)`: unchanged on illegal input).
      real(dp), intent(inout) :: y(:)
         !! Solution at `t`, `neq` elements (unchanged on illegal input).
      real(dp), intent(inout) :: ydot(:)
         !! Derivative at `t`, `neq` elements (unchanged on illegal input).
      real(dp), intent(in), optional :: tstop
         !! The solver must not pass this point, not even internally. Give it from the
         !! first call on: without it, the solver goes beyond `tout`, and can be after
         !! `tstop` already (illegal input). It must not be before `tout`. If both are the
         !! same, the code is `DASKR_TSTOP_REACHED`; to go on, give a later `tstop`, or
         !! none.
      integer, intent(inout), optional :: roots(:)
         !! The roots found, `nroots` elements: `1` if the function increases in the
         !! direction of integration, `-1` if it decreases, `0` if it has no root here. All
         !! `0` if the code is not `DASKR_ROOT_FOUND`.
      type(daskr_status) :: status

      status = run_call(self, .false., tout, t, y, ydot, tstop, roots)
   end function daskr_solver_solve

   impure function daskr_solver_step(self, tout, t, y, ydot, tstop, roots) result(status)
   !! As `solve`, but returns after each step (intermediate output) with
   !! `DASKR_STEP_TAKEN`, unless `tout`, `tstop` or a root is reached.
      class(daskr_solver), intent(inout) :: self
      real(dp), intent(in) :: tout
         !! Point towards which the integration goes.
      real(dp), intent(inout) :: t
         !! Point reached (`intent(inout)`: unchanged on illegal input).
      real(dp), intent(inout) :: y(:)
         !! Solution at `t`, `neq` elements (unchanged on illegal input).
      real(dp), intent(inout) :: ydot(:)
         !! Derivative at `t`, `neq` elements (unchanged on illegal input).
      real(dp), intent(in), optional :: tstop
         !! The solver must not pass this point, not even internally. Give it from the
         !! first call on: without it, the solver goes beyond `tout`, and can be after
         !! `tstop` already (illegal input). It must not be before `tout`. If both are the
         !! same, the code is `DASKR_TSTOP_REACHED`; to go on, give a later `tstop`, or
         !! none.
      integer, intent(inout), optional :: roots(:)
         !! The roots found, `nroots` elements: `1` if the function increases in the
         !! direction of integration, `-1` if it decreases, `0` if it has no root here. All
         !! `0` if the code is not `DASKR_ROOT_FOUND`.
      type(daskr_status) :: status

      status = run_call(self, .true., tout, t, y, ydot, tstop, roots)
   end function daskr_solver_step

   pure function check_ready(self) result(status)
   !! Illegal input if the solver is running, assigned, not initialized or not started,
   !! or if the last call failed; else `code = 0`.
      type(daskr_solver), intent(in) :: self
      type(daskr_status) :: status

      status = daskr_status()
      if (self%busy) then
         status = illegal(DASKR_ILLEGAL_REENTRANT_CALL)
      else if (self%assigned) then
         status = illegal(DASKR_ILLEGAL_COPY)
      else if (.not. self%initialized) then
         status = illegal(DASKR_ILLEGAL_NOT_INITIALIZED)
      else if (.not. self%started) then
         status = illegal(DASKR_ILLEGAL_NOT_STARTED)
      else if (self%failed) then
         status = illegal(DASKR_ILLEGAL_AFTER_FAILURE)
      end if
   end function check_ready

   impure function run_call(self, intermediate, tout, t, y, ydot, tstop, roots) &
      result(status)
   !! Common part of `solve` and `step`: checks the arguments, integrates, and copies
   !! the result.
      type(daskr_solver), intent(inout) :: self
      logical, intent(in) :: intermediate
      real(dp), intent(in) :: tout
      real(dp), intent(inout) :: t
      real(dp), intent(inout) :: y(:), ydot(:)
      real(dp), intent(in), optional :: tstop
      integer, intent(inout), optional :: roots(:)
      type(daskr_status) :: status

      real(dp) :: tstop_value

      status = check_ready(self)
      if (status%code /= 0) return
      if (size(y) /= self%neq .or. size(ydot) /= self%neq) then
         status = illegal(DASKR_ILLEGAL_SIZE)
      end if
      if (present(roots)) then
         if (size(roots) /= self%nroots) status = illegal(DASKR_ILLEGAL_SIZE)
      end if
      if (status%code /= 0) return

      tstop_value = zero
      if (present(tstop)) tstop_value = tstop
      status = advance(self, tout, present(tstop), tstop_value, intermediate, .false.)
      if (status%code == DASKR_ILLEGAL_INPUT) return
      t = self%t
      y = self%y
      ydot = self%ydot
      if (present(roots)) then
         roots = 0
         if (status%code == DASKR_ROOT_FOUND) roots = self%jroot
      end if
   end function run_call

   impure function advance(self, tout, use_tstop, tstop, intermediate, ic_only) &
      result(status)
   !! Prepares a first call or a continuation, and runs the state. The result is in
   !! `self%t`, `self%y`, `self%ydot` and `self%jroot`.
      type(daskr_solver), intent(inout) :: self
      real(dp), intent(in) :: tout
      logical, intent(in) :: use_tstop, intermediate, ic_only
      real(dp), intent(in) :: tstop
      type(daskr_status) :: status

      integer :: idid, ierr, iret

      ! (`tstop` can be infinite: no limit)
      if (.not. finite(tout) .or. (use_tstop .and. .not. (abs(tstop) >= zero))) then
         status = illegal(DASKR_ILLEGAL_NOT_FINITE)
         return
      end if

      associate (c => self%state%config, s => self%state)
         c%intermediate_output = intermediate
         c%use_tstop = use_tstop
         c%tstop = tstop
         c%stop_after_ic = ic_only

         if (self%first_call) then
            c%ic%mode = self%options%ic%mode
            if (self%ic_done) c%ic%mode = DASKR_IC_NONE
            ! Checks of the first call that need `t`, `tout` and `y`
            if (c%ic%constrained) then
               call check_initial_constraints(self%neq, self%y, c%ic%icnstr, iret)
               if (iret /= 0) then
                  status = illegal(DASKR_ILLEGAL_Y_CONSTRAINTS)
                  return
               end if
            end if
            if (tout == self%t) then
               status = illegal(DASKR_ILLEGAL_TOUT_EQUAL_T)
               return
            end if
            ! Counters and flags, as DASKR does on a first call
            s%stats = daskr_statistics()
            s%bdf%k = 0
         end if
         s%first_step = self%first_call
         s%nstl = s%stats%nst

         idid = DASKR_STEP_TAKEN
         self%busy = .true.
         call s%run(self%problem, self%t, tout, self%y, self%ydot, self%rtol, &
                    self%atol, self%jroot, idid, ierr, self%current)
         self%busy = .false.
      end associate

      if (ierr /= 0) then
         status = illegal(ierr)
         return
      end if
      status = daskr_status(idid, 0)
      ! After the initial conditions, the next call is a first call; else a continuation.
      ! After a failure, only `start` can follow: the state is not one from which the
      ! method can go on. (DASKR leaves this to the caller.) The exceptions are the two
      ! codes that mean "call again".
      self%failed = idid < 0 .and. idid /= DASKR_TOO_MANY_STEPS &
                    .and. idid /= DASKR_TOO_MUCH_ACCURACY
      self%first_call = idid == DASKR_INITIAL_CONDITIONS
      self%ic_done = self%first_call
   end function advance

   impure function daskr_solver_set_max_step(self, hmax) result(status)
   !! Changes the maximum step size between calls. `0`: no limit.
      class(daskr_solver), intent(inout) :: self
      real(dp), intent(in) :: hmax
         !! Maximum absolute step size, or `0`.
      type(daskr_status) :: status

      status = check_ready(self)
      if (status%code /= 0) return
      if (.not. (hmax >= zero)) then
         status = illegal(DASKR_ILLEGAL_HMAX)
         return
      end if
      self%state%config%use_hmax = hmax > zero
      self%state%config%hmax = hmax
   end function daskr_solver_set_max_step

   impure function daskr_solver_set_max_order(self, max_order) result(status)
   !! Changes the maximum order between calls. It cannot exceed the value of
   !! `initialize`, which sized the arrays, and it cannot be lower than the order of the
   !! next step, because the method does not lower the order by itself (the original DASKR
   !! then reads and writes outside of its arrays; this procedure refuses).
      class(daskr_solver), intent(inout) :: self
      integer, intent(in) :: max_order
         !! Maximum order, `1:5`.
      type(daskr_status) :: status

      status = check_ready(self)
      if (status%code /= 0) return
      if (max_order < 1 .or. max_order > 5) then
         status = illegal(DASKR_ILLEGAL_MAX_ORDER)
         return
      end if
      if (max_order > self%options%max_order &
          .or. max_order < self%state%bdf%k) then
         status = illegal(DASKR_ILLEGAL_ORDER_CHANGE)
         return
      end if
      self%state%config%max_order = max_order
      self%state%bdf%maxord = max_order
   end function daskr_solver_set_max_order

   pure function daskr_solver_statistics(self) result(stats)
   !! Counters, step sizes and orders of the integration.
      class(daskr_solver), intent(in) :: self
      type(daskr_statistics) :: stats

      stats = self%state%stats
      stats%h_last = self%state%bdf%hold
      stats%h_next = self%state%h
      stats%tn = self%state%tn
      stats%order_last = self%state%bdf%kold
      stats%order_next = self%state%bdf%k
   end function daskr_solver_statistics

   pure subroutine daskr_solver_tolerances(self, rtol, atol, status)
   !! Current tolerances: those of `config` (one value or `neq`; expanded if only one of
   !! them is a vector), increased if the solver returned `DASKR_TOO_MUCH_ACCURACY`.
      class(daskr_solver), intent(in) :: self
      real(dp), allocatable, intent(out) :: rtol(:)
      real(dp), allocatable, intent(out) :: atol(:)
      type(daskr_status), intent(out), optional :: status
         !! `DASKR_SUCCESS`, or `DASKR_OUT_OF_MEMORY` (then `rtol` and `atol` are not
         !! allocated).

      integer :: n, ierr

      if (present(status)) status = daskr_status()
      n = 0
      if (allocated(self%rtol)) n = size(self%rtol)
      allocate (rtol(n), atol(n), stat=ierr)
      if (ierr /= 0) then
         if (allocated(rtol)) deallocate (rtol)
         if (allocated(atol)) deallocate (atol)
         if (present(status)) status = daskr_status(DASKR_OUT_OF_MEMORY, 0)
         return
      end if
      if (n > 0) then
         rtol = self%rtol
         atol = self%atol
      end if
   end subroutine daskr_solver_tolerances

end module daskr_api
