module daskr_api
!! The solver of the Fortran API: [[daskr_solver]], configured with [[daskr_config]].
!!
!! A program fills a [[daskr_callbacks]] and a [[daskr_config]], then calls, in this
!! order, `initialize` (checks the configuration, allocates), `start` (initial point),
!! optionally `correct_initial`, and `solve` or `step` as often as needed. All of them
!! return a [[daskr_status]]; the library never stops the program, not even if memory
!! runs out: `initialize` and `start`, which allocate, return `DASKR_OUT_OF_MEMORY`, and
!! then the solver is not initialized (`initialize`) or not started (`start`; `solve`,
!! `step` and `correct_initial` need a new `start`). The solver stays valid: it is
!! initialized again with `initialize`, and its memory is released with the object. The
!! numbers are those of the original DASKR for the same options, bit by bit (for the
!! Krylov method, of DASKR linked with the dot product of [[daskr_vector]]).

   use daskr_kinds, only: dp, i8, zero
   use daskr_problem, only: callback_problem, daskr_callbacks
   use daskr_stats, only: daskr_statistics
   use daskr_status_codes, only: daskr_status, DASKR_ILLEGAL_INPUT, &
      DASKR_INITIAL_CONDITIONS, DASKR_OUT_OF_MEMORY, illegal_atol, illegal_epli, &
      illegal_hmax, illegal_icnstr, illegal_ic_after_step, illegal_ic_controls, &
      illegal_id, &
      illegal_callback, &
      illegal_kmp, illegal_maxl, illegal_maxord, illegal_ml, illegal_mu, illegal_neq, &
      illegal_not_initialized, illegal_not_started, illegal_nrmax, illegal_nrt, &
      illegal_option, illegal_rtol, illegal_size, illegal_tol_zero, &
      illegal_tout_equal_t, illegal_y_constraints
   use daskr_external_solver, only: external_solver
   use daskr_solver_types, only: base_linear_solver
   use daskr_norms, only: check_initial_constraints
   use daskr_state, only: solver_options, solver_state, solver_state_init, &
      release_state, copy_options, phi_columns, krylov_defaults, ic_defaults, &
      default_stptol
   implicit none
   private

   public :: daskr_solver, daskr_config, daskr_statistics
   public :: DASKR_DENSE, DASKR_BANDED, DASKR_KRYLOV
   public :: DASKR_IC_NONE, DASKR_IC_ALGEBRAIC, DASKR_IC_Y

   integer, parameter :: DASKR_DENSE = 0
      !! Direct method with a dense iteration matrix.
   integer, parameter :: DASKR_BANDED = 1
      !! Direct method with a banded iteration matrix (`ml`, `mu`).
   integer, parameter :: DASKR_KRYLOV = 2
      !! Krylov method (GMRES).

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
      integer :: linear_solver = DASKR_DENSE
         !! `DASKR_DENSE`, `DASKR_BANDED` or `DASKR_KRYLOV`.
      integer :: ml = 0
         !! Lower half-bandwidth, `0 <= ml < neq`, if `linear_solver = DASKR_BANDED`.
      integer :: mu = 0
         !! Upper half-bandwidth, `0 <= mu < neq`, if `linear_solver = DASKR_BANDED`.
      real(dp) :: hmax = 0
         !! Maximum absolute step size; `0`: none. Negative is illegal.
      real(dp) :: h0 = 0
         !! Initial step size, with the sign of the direction of integration; `0`:
         !! automatic.
      integer :: max_order = 5
         !! Maximum order of the method, `1:5`.
      integer :: max_steps = 500
         !! Maximum number of steps in one call of `solve` or `step`.
      logical :: nonnegative = .false.
         !! All components of the solution must be non-negative, during the
         !! integration: after each converged corrector iteration, negative components
         !! are set to zero if the change is small in the error norm; otherwise the
         !! step is retried with a smaller step size. It applies to all components.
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
         !! 5, or 15 for the Krylov method.
      integer :: initial_max_jacobians = 0
         !! Initial conditions: maximum Jacobian evaluations (`mxnj`); `0`: 6, or 2 for
         !! the Krylov method.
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
      integer :: krylov_max_dimension = 0
         !! Krylov: maximum dimension of the subspace (`maxl`); `0`: `min(5, neq)`.
      integer :: krylov_orthogonalization = 0
         !! Krylov: number of vectors of the orthogonalization (`kmp`); `0`: `maxl`.
      integer :: krylov_max_restarts = 5
         !! Krylov: maximum number of restarts (`nrmax`); `0` is legal.
      real(dp) :: krylov_tolerance = 0.05_dp
         !! Krylov: convergence test constant (`epli`), in `(0, 1)`. With a weak
         !! preconditioner (many iterations per Newton step, or many error test
         !! failures), a smaller value (0.01 to 0.02) or a larger
         !! `krylov_max_dimension` (10 to 20) can save many steps.
   end type daskr_config

   type :: daskr_solver
   !! Solver of systems \(G(t, y, \dot{y}) = 0\). It owns `y` and `ydot`, which `solve`
   !! and `step` copy to the arguments.
      private
      logical :: initialized = .false.
      logical :: started = .false.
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
         !! The linear solver that `initialize` received, if any; never used, only copied.
      type(external_solver) :: external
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
   end type daskr_solver

contains

   impure function daskr_solver_get_linear_solver(self) result(linear_solver)
   !! The linear solver object in use: the copy of the one that `initialize` received, for
   !! instance to read the counts that it keeps. Not associated if `initialize` received
   !! none. The actual argument needs the attribute `target`. The pointer is valid until the
   !! next `initialize` or `start`: each of them makes a new copy of the original object.
      class(daskr_solver), intent(in), target :: self
      class(base_linear_solver), pointer :: linear_solver

      linear_solver => null()
      if (.not. self%initialized .or. .not. self%options%external) return
      if (allocated(self%external%solver)) linear_solver => self%external%solver
   end function daskr_solver_get_linear_solver

   pure function illegal(reason) result(status)
   !! Status of an illegal input.
      integer, intent(in) :: reason
      type(daskr_status) :: status

      status = daskr_status(DASKR_ILLEGAL_INPUT, reason)
   end function illegal

   impure function daskr_solver_initialize(self, callbacks, neq, config, nroots, &
                                         linear_solver) &
      result(status)
   !! Checks the configuration, allocates the solver and prepares it. Calling it again
   !! re-initializes the solver. `nroots` is the number of root functions (default 0). If
   !! it returns `DASKR_OUT_OF_MEMORY` (an allocation failed, or an array would have more
   !! than `huge(0)` elements), the solver is not initialized and holds no memory.
      class(daskr_solver), intent(inout) :: self
      type(daskr_callbacks), intent(in) :: callbacks
         !! The procedures of the problem; `res` is required, `roots` if `nroots > 0`.
      integer, intent(in) :: neq
         !! Problem size.
      type(daskr_config), intent(in) :: config
         !! Options.
      integer, intent(in), optional :: nroots
         !! Number of root functions.
      class(base_linear_solver), intent(in), optional :: linear_solver
         !! Linear solver, instead of that of `config%linear_solver`, which must then have
         !! its default value. The solver keeps a copy; `get_linear_solver` gives access to
         !! it.
      type(daskr_status) :: status

      integer :: ierr, nrt

      self%initialized = .false.
      self%started = .false.
      nrt = 0
      if (present(nroots)) nrt = nroots

      if (neq <= 0) then
         status = illegal(illegal_neq)
         return
      end if
      if (nrt < 0) then
         status = illegal(illegal_nrt)
         return
      end if
      if (.not. associated(callbacks%res)) then
         status = illegal(illegal_callback)
         return
      end if
      if (nrt > 0) then
         if (.not. associated(callbacks%roots)) then
            status = illegal(illegal_callback)
            return
         end if
      end if

      call check_config(neq, config, ierr)
      if (ierr /= 0) then
         status = illegal(ierr)
         return
      end if

      if (present(linear_solver) .and. config%linear_solver /= DASKR_DENSE) then
         status = illegal(illegal_option)
         return
      end if

      ! Everything is legal: commit. The allocations can fail; then the solver is not
      ! initialized, and nothing stays allocated.
      call make_options(neq, callbacks, config, self%options, ierr)
      if (ierr /= 0) then
         call release_solver(self)
         status = daskr_status(DASKR_OUT_OF_MEMORY, 0)
         return
      end if
      if (allocated(self%linear_solver)) deallocate (self%linear_solver)
      if (allocated(self%external%solver)) deallocate (self%external%solver)
      self%options%external = present(linear_solver)
      if (present(linear_solver)) then
         allocate (self%linear_solver, source=linear_solver, stat=ierr)
         if (ierr /= 0) then
            call release_solver(self)
            status = daskr_status(DASKR_OUT_OF_MEMORY, 0)
            return
         end if
      end if
      self%neq = neq
      self%nroots = nrt
      self%problem%neq = neq
      self%problem%nrt = nrt
      self%problem%callbacks = callbacks
      call set_vectors(self, config, ierr)
      if (ierr /= 0) then
         call release_solver(self)
         status = daskr_status(DASKR_OUT_OF_MEMORY, 0)
         return
      end if
      self%t = zero
      call prepare(self, ierr)
      if (ierr /= 0) then
         call release_solver(self)
         status = daskr_status(DASKR_OUT_OF_MEMORY, 0)
         if (ierr < 0) status = illegal(illegal_option)
         return
      end if
      self%first_call = .true.
      self%initialized = .true.
      status = daskr_status()
   end function daskr_solver_initialize

   pure subroutine set_vectors(self, config, ierr)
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
      if (self%options%tolerance_kind == 1) ntol = self%neq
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

   pure subroutine free_vectors(self)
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

   pure subroutine release_solver(self)
   !! Frees what a failed initialization allocated: the solver is neither initialized nor
   !! started.
      type(daskr_solver), intent(inout) :: self

      call free_vectors(self)
      call release_state(self%state)
      if (allocated(self%options%icnstr)) deallocate (self%options%icnstr)
      if (allocated(self%options%id)) deallocate (self%options%id)
      self%initialized = .false.
      self%started = .false.
   end subroutine release_solver

   pure subroutine check_config(neq, config, ierr)
   !! Checks the sizes and the values of `config`. `ierr` is a code `illegal_*`, or `0`.
      integer, intent(in) :: neq
      type(daskr_config), intent(in) :: config
      integer, intent(out) :: ierr

      integer :: maxl
      logical :: krylov, uses_id

      ierr = 0

      ! Sizes
      if (.not. allocated(config%rtol) .or. .not. allocated(config%atol)) then
         ierr = illegal_size
         return
      end if
      if ((size(config%rtol) /= 1 .and. size(config%rtol) /= neq) &
          .or. (size(config%atol) /= 1 .and. size(config%atol) /= neq)) then
         ierr = illegal_size
         return
      end if
      if (allocated(config%constraints)) then
         if (size(config%constraints) /= neq) ierr = illegal_size
      end if
      if (allocated(config%algebraic)) then
         if (size(config%algebraic) /= neq) ierr = illegal_size
      end if
      if (ierr /= 0) return

      ! Options out of range
      if (config%linear_solver < DASKR_DENSE .or. config%linear_solver > DASKR_KRYLOV &
          .or. config%initial_conditions < DASKR_IC_NONE &
          .or. config%initial_conditions > DASKR_IC_Y &
          .or. config%max_steps < 1) then
         ierr = illegal_option
         return
      end if
      krylov = config%linear_solver == DASKR_KRYLOV

      if (config%max_order < 1 .or. config%max_order > 5) then
         ierr = illegal_maxord
         return
      end if

      ! Krylov method
      if (krylov) then
         maxl = config%krylov_max_dimension
         if (maxl == 0) maxl = min(5, neq)
         if (maxl < 1 .or. maxl > neq) then
            ierr = illegal_maxl
         else if (config%krylov_orthogonalization < 0 &
                  .or. config%krylov_orthogonalization > maxl) then
            ierr = illegal_kmp
         else if (config%krylov_max_restarts < 0) then
            ierr = illegal_nrmax
         else if (config%krylov_tolerance <= zero .or. config%krylov_tolerance >= 1) then
            ierr = illegal_epli
         end if
         if (ierr /= 0) return
      end if

      ! Initial conditions
      uses_id = config%initial_conditions == DASKR_IC_ALGEBRAIC &
                .or. config%exclude_algebraic
      if (config%initial_conditions /= DASKR_IC_NONE) then
         if (config%initial_max_iterations < 0 .or. config%initial_max_jacobians < 0 &
             .or. config%initial_max_h < 0 .or. config%initial_newton_factor < zero &
             .or. config%initial_step_tolerance < zero) then
            ierr = illegal_ic_controls
            return
         end if
      end if
      if (uses_id .and. .not. allocated(config%algebraic)) then
         ierr = illegal_id
         return
      end if

      ! Band
      if (config%linear_solver == DASKR_BANDED) then
         if (config%ml < 0 .or. config%ml >= neq) then
            ierr = illegal_ml
            return
         end if
         if (config%mu < 0 .or. config%mu >= neq) then
            ierr = illegal_mu
            return
         end if
      end if

      if (allocated(config%constraints)) then
         if (any(config%constraints < -2 .or. config%constraints > 2)) then
            ierr = illegal_icnstr
            return
         end if
      end if
      if (config%hmax < zero) then
         ierr = illegal_hmax
         return
      end if
      call check_tolerances(neq, config%rtol, config%atol, ierr)
   end subroutine check_config

   pure subroutine check_tolerances(neq, rtol, atol, ierr)
   !! No negative element, and not all zero (as DASKR).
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
         if (rtoli < zero) then
            ierr = illegal_rtol
            return
         end if
         if (atoli < zero) then
            ierr = illegal_atol
            return
         end if
      end do
      if (.not. nonzero) ierr = illegal_tol_zero
   end subroutine check_tolerances

   pure subroutine make_options(neq, callbacks, config, opt, ierr)
   !! Translates the (checked) `config` to the internal options. The values are those
   !! that DASKR derives from `info`, `iwork` and `rwork`.
      integer, intent(in) :: neq
      type(daskr_callbacks), intent(in) :: callbacks
      type(daskr_config), intent(in) :: config
      type(solver_options), intent(out) :: opt
      integer, intent(out) :: ierr
         !! `0` success; `1` out of memory.

      integer :: i, mxnit, mxnj, mxnh
      logical :: krylov, lsoff, uses_id
      real(dp) :: epin

      krylov = config%linear_solver == DASKR_KRYLOV
      allocate (opt%icnstr(neq), opt%id(neq), stat=ierr)
      if (ierr /= 0) then
         ierr = 1
         if (allocated(opt%icnstr)) deallocate (opt%icnstr)
         if (allocated(opt%id)) deallocate (opt%id)
         return
      end if
      opt%icnstr = 0
      opt%id = 1

      opt%tolerance_kind = 0
      if (size(config%rtol) /= 1 .or. size(config%atol) /= 1) opt%tolerance_kind = 1
      opt%use_hmax = config%hmax > zero
      opt%hmax = config%hmax
      opt%h0_given = config%h0 /= zero
      opt%h0 = config%h0
      opt%max_order = config%max_order
      opt%max_steps = config%max_steps
      if (config%nonnegative) opt%nonneg = 1
      if (allocated(config%constraints)) then
         opt%icnflg = 1
         opt%icnstr = config%constraints
      end if
      opt%exclude_algebraic = config%exclude_algebraic
      opt%ic_mode = config%initial_conditions
      uses_id = config%initial_conditions == DASKR_IC_ALGEBRAIC &
                .or. config%exclude_algebraic
      if (uses_id) then
         do i = 1, neq
            if (config%algebraic(i)) opt%id(i) = -1
         end do
         opt%all_differential = .not. any(config%algebraic)
      end if

      ! Initial condition controls; 0 means the default
      call ic_defaults(krylov, mxnit, mxnj, mxnh, lsoff, epin)
      if (config%initial_max_iterations /= 0) mxnit = config%initial_max_iterations
      if (config%initial_max_jacobians /= 0) mxnj = config%initial_max_jacobians
      if (config%initial_max_h /= 0) mxnh = config%initial_max_h
      if (config%initial_newton_factor /= zero) epin = config%initial_newton_factor
      opt%ic_controls_given = .true.
      opt%mxnit = mxnit
      opt%mxnj = mxnj
      opt%mxnh = mxnh
      opt%lsoff = .not. config%initial_line_search
      opt%epin = epin
      opt%stptol = default_stptol()
      if (config%initial_step_tolerance /= zero) then
         opt%stptol = config%initial_step_tolerance
      end if

      if (krylov) then
         opt%krylov = .true.
         opt%has_psetup = associated(callbacks%psetup)
         call krylov_defaults(neq, opt%maxl, opt%kmp, opt%nrmax, opt%epli)
         if (config%krylov_max_dimension /= 0) opt%maxl = config%krylov_max_dimension
         if (config%krylov_orthogonalization /= 0) then
            opt%kmp = config%krylov_orthogonalization
         else
            opt%kmp = opt%maxl
         end if
         opt%nrmax = config%krylov_max_restarts
         opt%epli = config%krylov_tolerance
      else
         ! As DASKR: the Krylov parameters are zero
         opt%epli = zero
         opt%analytic_jacobian = associated(callbacks%jac)
         if (config%linear_solver == DASKR_BANDED) then
            opt%banded = .true.
            opt%ml = config%ml
            opt%mu = config%mu
         end if
      end if
   end subroutine make_options

   impure subroutine prepare(self, ierr)
   !! Prepares the state and, if there is one, the linear solver of the user.
      type(daskr_solver), intent(inout) :: self
      integer, intent(out) :: ierr
         !! `0` success; positive: out of memory; negative: the linear solver of the user
         !! has illegal options.

      call build_state(self, ierr)
      if (ierr == 0 .and. self%options%external) then
         call self%external%init(self%neq, self%options%analytic_jacobian, &
                                 self%linear_solver, ierr)
      end if
   end subroutine prepare

   pure subroutine build_state(self, ierr)
   !! Sets the state to zero, with the pristine options. The next call is a first call.
      type(daskr_solver), intent(inout) :: self
      integer, intent(out) :: ierr
         !! `0` success; `1` out of memory (the state is then empty).

      integer :: ncphi

      ncphi = phi_columns(self%options%max_order, self%options%krylov)
      call solver_state_init(self%state, self%neq, self%nroots, ncphi, &
                             self%options%exclude_algebraic, ierr)
      if (ierr /= 0) return
      call copy_options(self%state%config, self%options)
      call self%state%configure(ierr)
      if (ierr /= 0) call release_state(self%state)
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

      integer :: ierr

      if (.not. self%initialized) then
         status = illegal(illegal_not_initialized)
         return
      end if
      if (size(y0) /= self%neq .or. size(ydot0) /= self%neq) then
         status = illegal(illegal_size)
         return
      end if
      self%started = .false.
      call prepare(self, ierr)
      if (ierr /= 0) then
         status = daskr_status(DASKR_OUT_OF_MEMORY, 0)
         if (ierr < 0) status = illegal(illegal_option)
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
      real(dp), intent(out), optional :: y(:)
         !! The computed `y`, `neq` elements.
      real(dp), intent(out), optional :: ydot(:)
         !! The computed `ydot`, `neq` elements.
      real(dp), intent(in), optional :: tstop
         !! Point that the integration must not pass, as in `solve`: it bounds the first
         !! step size, which the calculation uses.
      type(daskr_status) :: status

      real(dp) :: tstop_

      status = check_ready(self)
      if (status%code /= 0) return
      if (present(y)) then
         if (size(y) /= self%neq) status = illegal(illegal_size)
      end if
      if (present(ydot)) then
         if (size(ydot) /= self%neq) status = illegal(illegal_size)
      end if
      if (status%code /= 0) return
      if (self%options%ic_mode == DASKR_IC_NONE) then
         status = illegal(illegal_option)
         return
      end if
      if (.not. self%first_call) then
         status = illegal(illegal_ic_after_step)
         return
      end if
      self%ic_done = .false.
      tstop_ = zero
      if (present(tstop)) tstop_ = tstop
      status = advance(self, tout, present(tstop), tstop_, .false., .true.)
      if (present(y)) y = self%y
      if (present(ydot)) ydot = self%ydot
   end function daskr_solver_correct_initial

   impure function daskr_solver_solve(self, tout, t, y, ydot, tstop, roots) result(status)
   !! Integrates towards `tout`, and returns at `tout`, at `tstop`, or when a root is
   !! found (see the code of the status). On `DASKR_ILLEGAL_INPUT`, `t` is `0`, and `y`,
   !! `ydot` and `roots` are unchanged.
      class(daskr_solver), intent(inout) :: self
      real(dp), intent(in) :: tout
         !! Point where the solution is wanted.
      real(dp), intent(out) :: t
         !! Point reached.
      real(dp), intent(inout) :: y(:)
         !! Solution at `t`, `neq` elements (`intent(inout)`: unchanged on illegal input).
      real(dp), intent(inout) :: ydot(:)
         !! Derivative at `t`, `neq` elements (unchanged on illegal input).
      real(dp), intent(in), optional :: tstop
         !! The integration must not pass this point.
      integer, intent(inout), optional :: roots(:)
         !! The roots found (`jroot`), `nroots` elements.
      type(daskr_status) :: status

      status = run_call(self, .false., tout, t, y, ydot, tstop, roots)
   end function daskr_solver_solve

   impure function daskr_solver_step(self, tout, t, y, ydot, tstop, roots) result(status)
   !! As `solve`, but returns after each step (intermediate output) with
   !! `DASKR_STEP_TAKEN`, unless `tout`, `tstop` or a root is reached.
      class(daskr_solver), intent(inout) :: self
      real(dp), intent(in) :: tout
         !! Point towards which the integration goes.
      real(dp), intent(out) :: t
         !! Point reached.
      real(dp), intent(inout) :: y(:)
         !! Solution at `t`, `neq` elements (`intent(inout)`: unchanged on illegal input).
      real(dp), intent(inout) :: ydot(:)
         !! Derivative at `t`, `neq` elements (unchanged on illegal input).
      real(dp), intent(in), optional :: tstop
         !! The integration must not pass this point.
      integer, intent(inout), optional :: roots(:)
         !! The roots found (`jroot`), `nroots` elements.
      type(daskr_status) :: status

      status = run_call(self, .true., tout, t, y, ydot, tstop, roots)
   end function daskr_solver_step

   pure function check_ready(self) result(status)
   !! Illegal input if the solver is not initialized or not started; else `code = 0`.
      type(daskr_solver), intent(in) :: self
      type(daskr_status) :: status

      status = daskr_status()
      if (.not. self%initialized) then
         status = illegal(illegal_not_initialized)
      else if (.not. self%started) then
         status = illegal(illegal_not_started)
      end if
   end function check_ready

   impure function run_call(self, intermediate, tout, t, y, ydot, tstop, roots) &
      result(status)
   !! Common part of `solve` and `step`: checks the arguments, integrates, and copies
   !! the result.
      type(daskr_solver), intent(inout) :: self
      logical, intent(in) :: intermediate
      real(dp), intent(in) :: tout
      real(dp), intent(out) :: t
      real(dp), intent(inout) :: y(:), ydot(:)
      real(dp), intent(in), optional :: tstop
      integer, intent(inout), optional :: roots(:)
      type(daskr_status) :: status

      real(dp) :: tstop_value

      t = zero
      status = check_ready(self)
      if (status%code /= 0) return
      if (size(y) /= self%neq .or. size(ydot) /= self%neq) status = illegal(illegal_size)
      if (present(roots)) then
         if (size(roots) /= self%nroots) status = illegal(illegal_size)
      end if
      if (status%code /= 0) return

      tstop_value = zero
      if (present(tstop)) tstop_value = tstop
      status = advance(self, tout, present(tstop), tstop_value, intermediate, .false.)
      if (status%code == DASKR_ILLEGAL_INPUT) return
      t = self%t
      y = self%y
      ydot = self%ydot
      if (present(roots)) roots = self%jroot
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

      associate (c => self%state%config, s => self%state)
         c%intermediate_output = intermediate
         c%use_tstop = use_tstop
         c%tstop = tstop
         c%stop_after_ic = ic_only

         if (self%first_call) then
            c%ic_mode = self%options%ic_mode
            if (self%ic_done) c%ic_mode = DASKR_IC_NONE
            ! Checks of the first call that need `t`, `tout` and `y`
            if (c%icnflg == 1) then
               call check_initial_constraints(self%neq, self%y, c%icnstr, iret)
               if (iret /= 0) then
                  status = illegal(illegal_y_constraints)
                  return
               end if
            end if
            if (tout == self%t) then
               status = illegal(illegal_tout_equal_t)
               return
            end if
            ! Counters and flags, as DASKR does on a first call
            s%stats = daskr_statistics()
            s%bdf%k = 0
            s%jstart = 0
            s%pwk = zero
            if (c%krylov) then
               s%yic = zero
               s%ypic = zero
            else
               s%yic = s%bdf%phi(:, 3)
               s%ypic = s%bdf%phi(:, 4)
            end if
         else
            s%jstart = 1
         end if
         s%nstl = s%stats%nst

         idid = 1
         call s%run(self%problem, self%t, tout, self%y, self%ydot, self%rtol, &
                    self%atol, self%jroot, idid, ierr, self%external)
      end associate

      if (ierr /= 0) then
         status = illegal(ierr)
         return
      end if
      status = daskr_status(idid, 0)
      ! After the initial conditions, the next call is a first call; else a continuation,
      ! also after a failure, except a failure of the initial condition calculation of a
      ! first call: the steps were never set up (`h = 0`), so the next call starts again
      ! (as DASKR called again with `info(1) = 0`).
      if (self%first_call .and. idid < 0 .and. self%state%h == zero) then
         self%ic_done = .false.
      else
         self%first_call = idid == DASKR_INITIAL_CONDITIONS
         self%ic_done = self%first_call
      end if
   end function advance

   impure function daskr_solver_set_max_step(self, hmax) result(status)
   !! Changes the maximum step size between calls. `0`: no limit.
      class(daskr_solver), intent(inout) :: self
      real(dp), intent(in) :: hmax
         !! Maximum absolute step size, or `0`.
      type(daskr_status) :: status

      status = check_ready(self)
      if (status%code /= 0) return
      if (hmax < zero) then
         status = illegal(illegal_hmax)
         return
      end if
      self%state%config%use_hmax = hmax > zero
      self%state%config%hmax = hmax
   end function daskr_solver_set_max_step

   impure function daskr_solver_set_max_order(self, max_order) result(status)
   !! Changes the maximum order between calls. It cannot exceed the value of
   !! `initialize`, which sized the arrays (for the direct methods, 3 is always
   !! possible), and it cannot be lower than the order of the next step, because the
   !! method does not lower the order by itself (the original DASKR then reads and writes
   !! outside of its arrays; this procedure refuses).
      class(daskr_solver), intent(inout) :: self
      integer, intent(in) :: max_order
         !! Maximum order, `1:5`.
      type(daskr_status) :: status

      status = check_ready(self)
      if (status%code /= 0) return
      if (max_order < 1 .or. max_order > 5 &
          .or. max_order + 1 > size(self%state%bdf%phi, 2) &
          .or. max_order < self%state%bdf%k) then
         status = illegal(illegal_maxord)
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
