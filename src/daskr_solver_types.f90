module daskr_solver_types
!! The linear solvers that a user can choose, extend or write.
!!
!! At every Newton iteration, the solver needs the solution of a linear system with the
!! iteration matrix `J = dG/dy + cj*dG/dydot`. An object that extends
!! [[base_linear_solver]] provides it, in two steps: `setup`, which is called when `J` has
!! to be updated, and `solve`, which is called at every iteration.
!!
!! There are two levels to extend:
!!
!! * [[base_linear_solver]], for a method that does everything itself. It gets the
!!   [[newton_system]]: the current point, and procedures that evaluate the residual and
!!   the Jacobian.
!! * [[dense_solver]], [[banded_solver]] or [[sparse_solver]], to use another library for
!!   the same kind of matrix. These types evaluate the matrix, with the routine of the user
!!   or by finite differences; the extension overrides `factorize` and `backsolve`, and for
!!   a sparse matrix also `analyze`, if the library prepares itself for the pattern.
!!
!! The Krylov method of the library is [[krylov_solver]]; its preconditioner is an object
!! that extends [[base_preconditioner]].
!!
!! `daskr_solver%initialize` copies the object that it receives, and calls `initialize` of
!! the copy. So, resources that must not be copied, such as pointers to the memory of a C
!! library, are created in `initialize`, `analyze` or later, never in a constructor, and
!! are released by a final procedure.

   use iso_c_binding, only: c_null_ptr, c_ptr
   use daskr_kinds, only: dp, i8, zero
   use daskr_linpack, only: dgbfa, dgbsl, dgefa, dgesl
   use daskr_problem, only: dae_problem, jac_t
   use daskr_status_codes, only: DASKR_ILLEGAL_ML, DASKR_ILLEGAL_MU
   implicit none
   private

   public :: newton_system, base_linear_solver, base_preconditioner
   public :: dense_solver, banded_solver, sparse_solver, sparse_jac_t
   public :: SOLVER_SUCCESS, SOLVER_RECOVERABLE, SOLVER_STOP
   public :: open_system, out_of_space, close_system, setup_preconditioner, apply_preconditioner

   integer, parameter :: SOLVER_SUCCESS = 0
      !! The step of the linear solver succeeded.
   integer, parameter :: SOLVER_RECOVERABLE = 1
      !! It failed, for instance because the matrix is singular: try a smaller step.
      !! Any positive value has this meaning.
   integer, parameter :: SOLVER_STOP = -1
      !! It failed: stop the integration. Any negative value has this meaning.

   type :: newton_system
   !! The linear system of a Newton iteration, as a linear solver sees it. The arrays
   !! have `neq` elements, and must not be changed. They are associated only during the
   !! call of the linear solver.
      integer :: neq = 0
         !! Problem size.
      real(dp) :: t = zero
         !! Independent variable.
      real(dp) :: cj = zero
         !! Factor of `dG/dydot` in the iteration matrix.
      real(dp) :: h = zero
         !! Step size; `0` in `solve`.
      real(dp) :: tolerance = zero
         !! For an iterative method, in `solve`: bound of the norm of the error, which is
         !! `sqrt(sum((weights*error)**2)/neq)`. `0` for the other methods.
      real(dp), pointer, contiguous :: y(:) => null()
         !! Solution.
      real(dp), pointer, contiguous :: ydot(:) => null()
         !! Derivative of the solution.
      real(dp), pointer, contiguous :: residual(:) => null()
         !! Residual at `(t, y, ydot)`; in `solve`, only for an iterative method.
      real(dp), pointer, contiguous :: weights(:) => null()
         !! Error weights: `1/(rtol*abs(y) + atol)`. In `solve` of a preconditioner, they
         !! are divided by `sqrt(neq)`: the norm is `sqrt(sum((weights*error)**2))`.
      type(c_ptr) :: data = c_null_ptr
         !! User data, as `daskr_solver%initialize` received it.
      integer :: iterations = 0
         !! For an iterative method: `solve` adds the iterations that it does (`nli` of the
         !! statistics).
      integer :: preconditioner_solves = 0
         !! For an iterative method: `solve` adds the calls of the preconditioner (`nps` of
         !! the statistics).
      class(dae_problem), pointer, private :: problem => null()
      integer, private :: nre = 0
         !! Number of residuals evaluated.
      integer, private :: nre_precond = 0
         !! Number of residuals evaluated by the preconditioner.
      integer, private :: ires = 0
         !! Error flag of the last call of a routine of the user, or `-3` (see
         !! [[out_of_space]]).
   contains
      procedure :: eval_residual => newton_system_eval_residual
   end type newton_system

   type, abstract :: base_linear_solver
   !! A linear solver of the Newton iterations. The components are the properties that the
   !! integrator needs. It reads them after `initialize`, which is the place to change them.
      logical :: iterative = .false.
         !! The method is iterative: it solves the system within `system%tolerance`. The
         !! Newton iteration then uses the convergence test and the defaults of the Krylov
         !! method.
      logical :: has_setup = .true.
         !! `setup` must be called before `solve`.
      real(dp) :: tolerance = 0.05_dp
         !! Only if `iterative`: tolerance of the linear systems relative to that of the
         !! Newton iteration, in `(0, 1)`.
   contains
      procedure :: clone => base_linear_solver_clone
         !! Copies the object; `ierr` is positive if memory runs out. The solver copies the
         !! object that it receives. The default copies all the components, but the failure of
         !! an allocation inside a component can end the program. An extension with large
         !! arrays, set before `initialize`, can override it; it must copy everything.
      procedure :: initialize => base_linear_solver_initialize
         !! Prepares the solver for a problem of size `neq`. Called before each
         !! integration. The default does nothing.
      procedure(setup_t), deferred :: setup
      procedure(solve_t), deferred :: solve
      procedure :: precondition => base_linear_solver_precondition
         !! Applies an approximate inverse of the matrix, for the norm of the residual in
         !! the calculation of the initial values. The default calls `solve`.
   end type base_linear_solver

   type, abstract :: base_preconditioner
   !! A preconditioner of a Krylov method: an approximation `P` of the iteration matrix,
   !! with which linear systems are cheap to solve.
      logical :: has_setup = .true.
         !! `setup` must be called before `solve`. Set it to `.false.` for a preconditioner
         !! that does not depend on the point: the integrator then never updates it.
   contains
      procedure :: clone => base_preconditioner_clone
         !! Copies the object; `ierr` is positive if memory runs out. The solver copies the
         !! object that it receives. The default copies all the components, but the failure of
         !! an allocation inside a component can end the program. An extension with large
         !! arrays, set before `initialize`, can override it; it must copy everything.
      procedure :: initialize => base_preconditioner_initialize
         !! Prepares the preconditioner for a problem of size `neq`. Called before each
         !! integration. The default does nothing.
      procedure :: setup => base_preconditioner_setup
         !! Update `P` for the point of `system`, as `setup` of a linear solver. The default
         !! does nothing. The residuals that it evaluates are counted apart (`nre_precond`).
      procedure(preconditioner_solve_t), deferred :: solve
   end type base_preconditioner

   abstract interface

      impure subroutine setup_t(self, system, ierr)
      !! Update the solver for the iteration matrix at the point of `system`. `ierr` is
      !! one of the constants `SOLVER_*`.
         import :: base_linear_solver, newton_system
         class(base_linear_solver), intent(inout) :: self
         type(newton_system), intent(inout) :: system
         integer, intent(out) :: ierr
      end subroutine setup_t

      impure subroutine solve_t(self, system, b, ierr)
      !! Solve `J*x = b`, with the matrix of the last `setup`; `x` replaces `b`. `ierr` is
      !! one of the constants `SOLVER_*`. The point of `system` can be later than that of
      !! the last `setup`.
         import :: base_linear_solver, newton_system, dp
         class(base_linear_solver), intent(inout) :: self
         type(newton_system), intent(inout) :: system
         real(dp), intent(inout) :: b(system%neq)
         integer, intent(out) :: ierr
      end subroutine solve_t

      impure subroutine preconditioner_solve_t(self, system, b, ierr)
      !! Solve `P*x = b`; `x` replaces `b`. `ierr` is one of the constants `SOLVER_*`; with
      !! `SOLVER_RECOVERABLE`, the integrator tries again after a new `setup`.
         import :: base_preconditioner, newton_system, dp
         class(base_preconditioner), intent(inout) :: self
         type(newton_system), intent(inout) :: system
         real(dp), intent(inout) :: b(system%neq)
         integer, intent(out) :: ierr
      end subroutine preconditioner_solve_t

      impure subroutine sparse_jac_t(neq, t, y, ydot, cj, nnz, values, ierr, data)
      !! Iteration matrix `dG/dy + cj*dG/dydot` of a [[sparse_solver]]: the elements of the
      !! pattern, in its order. `ierr` as in [[res_t]].
         import :: c_ptr, dp
         integer, intent(in) :: neq
         real(dp), intent(in) :: t
         real(dp), intent(in) :: y(neq)
         real(dp), intent(in) :: ydot(neq)
         real(dp), intent(in) :: cj
         integer, intent(in) :: nnz
         real(dp), intent(out) :: values(nnz)
         integer, intent(inout) :: ierr
         type(c_ptr), value :: data
      end subroutine sparse_jac_t

   end interface

   type, extends(base_linear_solver) :: dense_solver
   !! Dense matrix, LU factorization of LINPACK. To use another library, override
   !! `factorize` and `backsolve`.
      procedure(jac_t), pointer, nopass :: jac => null()
         !! Routine that evaluates the matrix; if it is not associated, finite differences.
      real(dp), allocatable :: matrix(:, :)
         !! The matrix, and what `factorize` makes of it.
      integer, allocatable :: pivots(:)
         !! `neq` integers for `factorize`.
      real(dp), allocatable, private :: y(:), ydot(:), r(:)
   contains
      procedure :: initialize => dense_solver_initialize
      procedure :: setup => dense_solver_setup
      procedure :: solve => dense_solver_solve
      procedure :: factorize => dense_solver_factorize
      procedure :: backsolve => dense_solver_backsolve
   end type dense_solver

   interface dense_solver
      module procedure :: new_dense_solver
   end interface dense_solver

   type, extends(base_linear_solver) :: banded_solver
   !! Band matrix, LU factorization of LINPACK. To use another library, override
   !! `factorize` and `backsolve`.
      integer :: ml = 0
         !! Lower half-bandwidth.
      integer :: mu = 0
         !! Upper half-bandwidth.
      procedure(jac_t), pointer, nopass :: jac => null()
         !! Routine that evaluates the matrix; if it is not associated, finite differences.
      real(dp), allocatable :: matrix(:, :)
         !! The matrix, and what `factorize` makes of it: `2*ml + mu + 1` rows, with the
         !! element `(i, j)` in `matrix(i - j + ml + mu + 1, j)`, as in LINPACK and LAPACK.
      integer, allocatable :: pivots(:)
         !! `neq` integers for `factorize`.
      real(dp), allocatable, private :: y(:), ydot(:), r(:)
   contains
      procedure :: initialize => banded_solver_initialize
      procedure :: setup => banded_solver_setup
      procedure :: solve => banded_solver_solve
      procedure :: factorize => banded_solver_factorize
      procedure :: backsolve => banded_solver_backsolve
   end type banded_solver

   interface banded_solver
      module procedure :: new_banded_solver
   end interface banded_solver

   type, abstract, extends(base_linear_solver) :: sparse_solver
   !! Sparse matrix. There is no factorization in the library: an extension must provide
   !! `factorize` and `backsolve`. The constructor of the extension sets the pattern, with
   !! `set_pattern`.
      integer, allocatable :: colptr(:)
         !! The elements of the column `j` are those from `colptr(j)` to
         !! `colptr(j + 1) - 1`; `neq + 1` elements, `colptr(1) = 1`.
      integer, allocatable :: rowind(:)
         !! Row of each element, in increasing order in each column.
      real(dp), allocatable :: values(:)
         !! The elements.
      procedure(sparse_jac_t), pointer, nopass :: jac => null()
         !! Routine for the elements; without it, the solver uses finite differences.
      integer, allocatable, private :: group(:)
         !! Group of each column: columns of the same group have no row in common, so that
         !! one residual gives the finite differences of all of them.
      integer, private :: ngroups = 0
      real(dp), allocatable, private :: y(:), ydot(:), r(:), del(:)
   contains
      procedure :: set_pattern => sparse_solver_set_pattern
      procedure :: clone => sparse_solver_clone
      procedure :: initialize => sparse_solver_initialize
      procedure :: setup => sparse_solver_setup
      procedure :: solve => sparse_solver_solve
      procedure :: analyze => sparse_solver_analyze
         !! Prepares the library for the pattern, before each integration. The default
         !! does nothing.
      procedure(sparse_factorize_t), deferred :: factorize
      procedure(sparse_backsolve_t), deferred :: backsolve
   end type sparse_solver

   abstract interface

      impure subroutine sparse_factorize_t(self, ierr)
      !! Factorize the matrix with the elements `values`.
         import :: sparse_solver
         class(sparse_solver), intent(inout) :: self
         integer, intent(out) :: ierr
      end subroutine sparse_factorize_t

      impure subroutine sparse_backsolve_t(self, b, ierr)
      !! Solve with the factors of the last `factorize`.
         import :: sparse_solver, dp
         class(sparse_solver), intent(inout) :: self
         real(dp), intent(inout) :: b(:)
         integer, intent(out) :: ierr
      end subroutine sparse_backsolve_t

   end interface

contains

   ! ---------------------------------------------------------------- newton_system

   impure subroutine open_system(system, problem, neq, t, y, ydot, cj, weights)
   !! For the library: associate `system` with the current point. The actual arguments may
   !! lack the attribute `target`: then the pointers are valid only in a procedure whose
   !! dummy arguments have it. (`neq` is an argument, so that the arrays have an explicit
   !! shape: array descriptors would take a noticeable time in small problems.)
      type(newton_system), intent(inout) :: system
      class(dae_problem), intent(in), target :: problem
      integer, intent(in) :: neq
      real(dp), intent(in) :: t
      real(dp), intent(in), target :: y(neq)
      real(dp), intent(in), target :: ydot(neq)
      real(dp), intent(in) :: cj
      real(dp), intent(in), target :: weights(neq)

      system%problem => problem
      system%neq = neq
      system%t = t
      system%y => y
      system%ydot => ydot
      system%cj = cj
      system%weights => weights
      system%data = problem%data
      system%iterations = 0
      system%preconditioner_solves = 0
      system%nre = 0
      system%nre_precond = 0
      system%ires = 0
   end subroutine open_system

   pure subroutine close_system(system, nre, nre_precond, ires)
   !! For the library: numbers of residuals evaluated, and error flag of the last routine of
   !! the user (`0`, or negative as in DASKR).
      type(newton_system), intent(in) :: system
      integer, intent(out) :: nre
      integer, intent(out) :: nre_precond
         !! By the preconditioner; not in `nre`.
      integer, intent(out) :: ires

      nre = system%nre
      nre_precond = system%nre_precond
      ires = system%ires
   end subroutine close_system

   pure subroutine out_of_space(system)
   !! For the preconditioners of the library: record that `setup` failed because an array is
   !! too small. The integration then ends with `DASKR_PRECONDITIONER_SPACE`.
      type(newton_system), intent(inout) :: system

      system%ires = -3
   end subroutine out_of_space

   impure subroutine newton_system_eval_residual(self, y, ydot, r, ierr)
   !! Residual `G(t, y, ydot)`, for finite differences or products with the matrix. If
   !! `ierr` is not zero, return it from `setup` or `solve`.
      class(newton_system), intent(inout) :: self
      real(dp), intent(in) :: y(self%neq)
      real(dp), intent(in) :: ydot(self%neq)
      real(dp), intent(out) :: r(self%neq)
      integer, intent(out) :: ierr

      self%ires = 0
      call self%problem%residual(self%t, y, ydot, self%cj, r, self%ires)
      self%nre = self%nre + 1
      ierr = callback_error(self%ires)
   end subroutine newton_system_eval_residual

   impure subroutine eval_jacobian(system, jac, ld, matrix, ierr)
   !! Iteration matrix, with the routine `jac` of the user: dense (`ld = neq`) or banded
   !! (`ld = 2*ml + mu + 1`), and set to zero before the call.
      type(newton_system), intent(inout) :: system
      procedure(jac_t) :: jac
      integer, intent(in) :: ld
      real(dp), intent(out) :: matrix(ld, system%neq)
      integer, intent(out) :: ierr

      matrix = zero
      ierr = 0
      call jac(system%neq, system%t, system%y, system%ydot, system%cj, ld, matrix, ierr, &
               system%data)
      call user_error(system, ierr)
   end subroutine eval_jacobian

   pure subroutine user_error(system, ierr)
   !! Record that the `ierr` of a routine of the user, and not the linear solver, is the
   !! reason of a failure. `ierr` becomes a constant `SOLVER_*`.
      type(newton_system), intent(inout) :: system
      integer, intent(inout) :: ierr

      system%ires = 0
      if (ierr > 0) system%ires = -1
      if (ierr < 0) system%ires = -2
      ierr = callback_error(system%ires)
   end subroutine user_error

   impure subroutine setup_preconditioner(preconditioner, system, ierr)
   !! For the library: call `setup` of the preconditioner. The residuals that it evaluates
   !! are counted apart, as in DASKR, and a failure of one is a failure of the setup.
      class(base_preconditioner), intent(inout) :: preconditioner
      type(newton_system), intent(inout) :: system
      integer, intent(out) :: ierr

      integer :: nre

      nre = system%nre
      call preconditioner%setup(system, ierr)
      system%nre_precond = system%nre_precond + system%nre - nre
      system%nre = nre
      if (system%ires /= -3) system%ires = 0 ! (see `out_of_space`)
   end subroutine setup_preconditioner

   impure subroutine apply_preconditioner(preconditioner, system, b, ierr)
   !! For the library: `b` becomes the solution with the preconditioner; unchanged if there
   !! is none. See [[setup_preconditioner]].
      class(base_preconditioner), allocatable, intent(inout) :: preconditioner
      type(newton_system), intent(inout) :: system
      real(dp), intent(inout) :: b(system%neq)
      integer, intent(out) :: ierr

      integer :: nre

      ierr = SOLVER_SUCCESS
      if (.not. allocated(preconditioner)) return
      nre = system%nre
      call preconditioner%solve(system, b, ierr)
      system%nre_precond = system%nre_precond + system%nre - nre
      system%nre = nre
      system%ires = 0
   end subroutine apply_preconditioner

   pure function callback_error(ires) result(ierr)
   !! Constant `SOLVER_*` for an error flag of DASKR.
      integer, intent(in) :: ires
      integer :: ierr

      ierr = SOLVER_SUCCESS
      if (ires < 0) ierr = SOLVER_RECOVERABLE
      if (ires < -1) ierr = SOLVER_STOP
   end function callback_error

   pure function increment(y, ydot, h, weight) result(del)
   !! Increment of a variable for the finite differences, as in DASKR.
      real(dp), intent(in) :: y, ydot, h, weight
      real(dp) :: del

      real(dp), parameter :: squr = sqrt(epsilon(1.0_dp))

      del = max(squr*max(abs(y), abs(h*ydot)), 1/weight)
      del = sign(del, h*ydot)
      del = (y + del) - y
   end function increment

   impure subroutine base_linear_solver_clone(self, copy, ierr)
   !! (`allocate (copy, source=self, stat=ierr)` would do, but gfortran writes to the copy
   !! also if its allocation failed.)
      class(base_linear_solver), intent(in) :: self
      class(base_linear_solver), allocatable, intent(out) :: copy
      integer, intent(out) :: ierr

      allocate (copy, mold=self, stat=ierr)
      if (ierr == 0) copy = self
   end subroutine base_linear_solver_clone

   impure subroutine base_linear_solver_initialize(self, neq, ierr)
      class(base_linear_solver), intent(inout) :: self
      integer, intent(in) :: neq
      integer, intent(out) :: ierr
         !! `0`: success; positive: out of memory; `-1`: the solver has illegal options, or
         !! does not fit a problem of size `neq`. (The solvers of the library return the
         !! negative of the code `DASKR_ILLEGAL_*` of the option.)

      ierr = 0
   end subroutine base_linear_solver_initialize

   impure subroutine base_linear_solver_precondition(self, system, b, ierr)
      class(base_linear_solver), intent(inout) :: self
      type(newton_system), intent(inout) :: system
      real(dp), intent(inout) :: b(system%neq)
      integer, intent(out) :: ierr

      call self%solve(system, b, ierr)
   end subroutine base_linear_solver_precondition

   impure subroutine base_preconditioner_clone(self, copy, ierr)
   !! (`allocate (copy, source=self, stat=ierr)` would do, but gfortran writes to the copy
   !! also if its allocation failed.)
      class(base_preconditioner), intent(in) :: self
      class(base_preconditioner), allocatable, intent(out) :: copy
      integer, intent(out) :: ierr

      allocate (copy, mold=self, stat=ierr)
      if (ierr == 0) copy = self
   end subroutine base_preconditioner_clone

   impure subroutine base_preconditioner_initialize(self, neq, ierr)
      class(base_preconditioner), intent(inout) :: self
      integer, intent(in) :: neq
      integer, intent(out) :: ierr
         !! As `initialize` of [[base_linear_solver]].

      ierr = 0
   end subroutine base_preconditioner_initialize

   impure subroutine base_preconditioner_setup(self, system, ierr)
      class(base_preconditioner), intent(inout) :: self
      type(newton_system), intent(inout) :: system
      integer, intent(out) :: ierr

      ierr = SOLVER_SUCCESS
   end subroutine base_preconditioner_setup

   ! ---------------------------------------------------------------- dense_solver

   impure function new_dense_solver(jac) result(solver)
   !! Dense solver, with the routine `jac` or with finite differences.
      procedure(jac_t), optional :: jac
      type(dense_solver) :: solver

      if (present(jac)) solver%jac => jac
   end function new_dense_solver

   impure subroutine dense_solver_initialize(self, neq, ierr)
      class(dense_solver), intent(inout) :: self
      integer, intent(in) :: neq
      integer, intent(out) :: ierr

      if (allocated(self%matrix)) deallocate (self%matrix)
      if (allocated(self%pivots)) deallocate (self%pivots)
      if (allocated(self%y)) deallocate (self%y, self%ydot, self%r)
      ierr = 1
      if (int(neq, i8)**2 > huge(0)) return
      allocate (self%matrix(neq, neq), self%pivots(neq), stat=ierr)
      if (ierr == 0) allocate (self%y(neq), self%ydot(neq), self%r(neq), stat=ierr)
      if (ierr /= 0) then
         ierr = 1
         return
      end if
      self%matrix = zero
      self%pivots = 0
   end subroutine dense_solver_initialize

   impure subroutine dense_solver_setup(self, system, ierr)
      class(dense_solver), intent(inout) :: self
      type(newton_system), intent(inout) :: system
      integer, intent(out) :: ierr

      integer :: i, j
      real(dp) :: del, delinv

      if (associated(self%jac)) then
         call eval_jacobian(system, self%jac, system%neq, self%matrix, ierr)
         if (ierr /= SOLVER_SUCCESS) return
      else
         self%y = system%y
         self%ydot = system%ydot
         do j = 1, system%neq
            del = increment(system%y(j), system%ydot(j), system%h, system%weights(j))
            self%y(j) = system%y(j) + del
            self%ydot(j) = system%ydot(j) + system%cj*del
            call system%eval_residual(self%y, self%ydot, self%r, ierr)
            if (ierr /= SOLVER_SUCCESS) return
            delinv = 1/del
            do i = 1, system%neq ! (An array expression can need a temporary array)
               self%matrix(i, j) = (self%r(i) - system%residual(i))*delinv
            end do
            self%y(j) = system%y(j)
            self%ydot(j) = system%ydot(j)
         end do
      end if
      call self%factorize(ierr)
   end subroutine dense_solver_setup

   impure subroutine dense_solver_solve(self, system, b, ierr)
      class(dense_solver), intent(inout) :: self
      type(newton_system), intent(inout) :: system
      real(dp), intent(inout) :: b(system%neq)
      integer, intent(out) :: ierr

      call self%backsolve(b, ierr)
   end subroutine dense_solver_solve

   impure subroutine dense_solver_factorize(self, ierr)
   !! Factorize `matrix`.
      class(dense_solver), intent(inout) :: self
      integer, intent(out) :: ierr

      integer :: n

      n = size(self%matrix, 2)
      call dgefa(self%matrix, n, n, self%pivots, ierr)
   end subroutine dense_solver_factorize

   impure subroutine dense_solver_backsolve(self, b, ierr)
   !! Solve with the factors of the last `factorize`.
      class(dense_solver), intent(inout) :: self
      real(dp), intent(inout) :: b(:)
      integer, intent(out) :: ierr

      integer :: n

      n = size(self%matrix, 2)
      call dgesl(self%matrix, n, n, self%pivots, b, 0)
      ierr = SOLVER_SUCCESS
   end subroutine dense_solver_backsolve

   ! --------------------------------------------------------------- banded_solver

   impure function new_banded_solver(ml, mu, jac) result(solver)
   !! Banded solver with the half-bandwidths `ml` and `mu`, with the routine `jac` or with
   !! finite differences.
      integer, intent(in) :: ml
      integer, intent(in) :: mu
      procedure(jac_t), optional :: jac
      type(banded_solver) :: solver

      solver%ml = ml
      solver%mu = mu
      if (present(jac)) solver%jac => jac
   end function new_banded_solver

   impure subroutine banded_solver_initialize(self, neq, ierr)
      class(banded_solver), intent(inout) :: self
      integer, intent(in) :: neq
      integer, intent(out) :: ierr

      integer(i8) :: ld

      if (allocated(self%matrix)) deallocate (self%matrix)
      if (allocated(self%pivots)) deallocate (self%pivots)
      if (allocated(self%y)) deallocate (self%y, self%ydot, self%r)
      ierr = 0
      if (self%ml < 0 .or. self%ml >= neq) ierr = -DASKR_ILLEGAL_ML
      if (ierr == 0 .and. (self%mu < 0 .or. self%mu >= neq)) ierr = -DASKR_ILLEGAL_MU
      if (ierr /= 0) return
      ierr = 1
      ld = 2_i8*self%ml + self%mu + 1
      if (ld*neq > huge(0)) return
      allocate (self%matrix(int(ld), neq), self%pivots(neq), stat=ierr)
      if (ierr == 0) allocate (self%y(neq), self%ydot(neq), self%r(neq), stat=ierr)
      if (ierr /= 0) then
         ierr = 1
         return
      end if
      self%matrix = zero
      self%pivots = 0
   end subroutine banded_solver_initialize

   impure subroutine banded_solver_setup(self, system, ierr)
      class(banded_solver), intent(inout) :: self
      type(newton_system), intent(inout) :: system
      integer, intent(out) :: ierr

      integer :: i, i1, i2, j, j1, m, width
      real(dp) :: del, delinv

      if (associated(self%jac)) then
         call eval_jacobian(system, self%jac, size(self%matrix, 1), self%matrix, ierr)
         if (ierr /= SOLVER_SUCCESS) return
      else
         ! Columns at a distance of `width` have no row in common
         m = self%ml + self%mu + 1
         width = m
         self%y = system%y
         self%ydot = system%ydot
         do j1 = 1, min(width, system%neq)
            do j = j1, system%neq, width
               del = increment(system%y(j), system%ydot(j), system%h, system%weights(j))
               self%y(j) = system%y(j) + del
               self%ydot(j) = system%ydot(j) + system%cj*del
            end do
            call system%eval_residual(self%y, self%ydot, self%r, ierr)
            if (ierr /= SOLVER_SUCCESS) return
            do j = j1, system%neq, width
               del = increment(system%y(j), system%ydot(j), system%h, system%weights(j))
               delinv = 1/del
               i1 = max(1, j - self%mu)
               i2 = min(system%neq, j + self%ml)
               do i = i1, i2
                  self%matrix(i - j + m, j) = (self%r(i) - system%residual(i))*delinv
               end do
               self%y(j) = system%y(j)
               self%ydot(j) = system%ydot(j)
            end do
         end do
      end if
      call self%factorize(ierr)
   end subroutine banded_solver_setup

   impure subroutine banded_solver_solve(self, system, b, ierr)
      class(banded_solver), intent(inout) :: self
      type(newton_system), intent(inout) :: system
      real(dp), intent(inout) :: b(system%neq)
      integer, intent(out) :: ierr

      call self%backsolve(b, ierr)
   end subroutine banded_solver_solve

   impure subroutine banded_solver_factorize(self, ierr)
   !! Factorize `matrix`.
      class(banded_solver), intent(inout) :: self
      integer, intent(out) :: ierr

      call dgbfa(self%matrix, size(self%matrix, 1), size(self%matrix, 2), self%ml, &
                 self%mu, self%pivots, ierr)
   end subroutine banded_solver_factorize

   impure subroutine banded_solver_backsolve(self, b, ierr)
   !! Solve with the factors of the last `factorize`.
      class(banded_solver), intent(inout) :: self
      real(dp), intent(inout) :: b(:)
      integer, intent(out) :: ierr

      call dgbsl(self%matrix, size(self%matrix, 1), size(self%matrix, 2), self%ml, &
                 self%mu, self%pivots, b, 0)
      ierr = SOLVER_SUCCESS
   end subroutine banded_solver_backsolve

   ! --------------------------------------------------------------- sparse_solver

   pure subroutine sparse_solver_set_pattern(self, colptr, rowind)
   !! Set the pattern: the elements where `dG/dy` or `dG/dydot` can be nonzero. It is
   !! checked by `initialize`.
      class(sparse_solver), intent(inout) :: self
      integer, intent(in) :: colptr(:)
      integer, intent(in) :: rowind(:)

      self%colptr = colptr
      self%rowind = rowind
   end subroutine sparse_solver_set_pattern

   impure subroutine sparse_solver_clone(self, copy, ierr)
   !! As the default, but tries first if there is memory for the pattern.
      class(sparse_solver), intent(in) :: self
      class(base_linear_solver), allocatable, intent(out) :: copy
      integer, intent(out) :: ierr

      integer, allocatable :: colptr(:), rowind(:)

      ierr = 0
      if (allocated(self%colptr)) allocate (colptr(size(self%colptr)), stat=ierr)
      if (ierr == 0 .and. allocated(self%rowind)) then
         allocate (rowind(size(self%rowind)), stat=ierr)
      end if
      if (allocated(colptr)) deallocate (colptr)
      if (allocated(rowind)) deallocate (rowind)
      if (ierr == 0) call base_linear_solver_clone(self, copy, ierr)
   end subroutine sparse_solver_clone

   impure subroutine sparse_solver_initialize(self, neq, ierr)
      class(sparse_solver), intent(inout) :: self
      integer, intent(in) :: neq
      integer, intent(out) :: ierr

      integer :: j, k

      ierr = -1
      if (.not. allocated(self%colptr) .or. .not. allocated(self%rowind)) return
      if (size(self%colptr) /= neq + 1) return
      if (self%colptr(1) /= 1 .or. self%colptr(neq + 1) /= size(self%rowind) + 1) return
      ! (Loops: `any` can need a temporary array)
      do j = 1, neq
         if (self%colptr(j + 1) < self%colptr(j)) return
      end do
      do k = 1, size(self%rowind)
         if (self%rowind(k) < 1 .or. self%rowind(k) > neq) return
      end do
      do j = 1, neq
         do k = self%colptr(j) + 1, self%colptr(j + 1) - 1
            if (self%rowind(k) <= self%rowind(k - 1)) return
         end do
      end do

      if (allocated(self%values)) deallocate (self%values)
      if (allocated(self%group)) deallocate (self%group)
      if (allocated(self%y)) deallocate (self%y, self%ydot, self%r, self%del)
      allocate (self%values(size(self%rowind)), self%group(neq), stat=ierr)
      if (ierr == 0) allocate (self%y(neq), self%ydot(neq), self%r(neq), self%del(neq), &
                               stat=ierr)
      ! The groups are only for finite differences
      self%ngroups = 0
      if (ierr == 0 .and. .not. associated(self%jac)) then
         call group_columns(neq, self%colptr, self%rowind, self%group, self%ngroups, ierr)
      end if
      if (ierr /= 0) then
         ierr = 1
         return
      end if
      self%values = zero
      call self%analyze(ierr)
   end subroutine sparse_solver_initialize

   impure subroutine sparse_solver_analyze(self, ierr)
      class(sparse_solver), intent(inout) :: self
      integer, intent(out) :: ierr
         !! As in `initialize`.

      ierr = 0
   end subroutine sparse_solver_analyze

   pure subroutine group_columns(neq, colptr, rowind, group, ngroups, ierr)
   !! Groups of columns without common rows (Curtis, Powell and Reid): each group takes,
   !! from the first column to the last, those that fit.
      integer, intent(in) :: neq
      integer, intent(in) :: colptr(neq + 1)
      integer, intent(in) :: rowind(:)
      integer, intent(out) :: group(neq)
      integer, intent(out) :: ngroups
      integer, intent(out) :: ierr

      integer :: j, k, left
      logical :: fits
      integer, allocatable :: used(:)
         !! Last group that has an element in the row.

      ngroups = 0
      group = 0
      allocate (used(neq), stat=ierr)
      if (ierr /= 0) return
      used = 0
      left = neq
      do while (left > 0)
         ngroups = ngroups + 1
         do j = 1, neq
            if (group(j) /= 0) cycle
            fits = .true.
            do k = colptr(j), colptr(j + 1) - 1
               if (used(rowind(k)) == ngroups) fits = .false.
            end do
            if (.not. fits) cycle
            do k = colptr(j), colptr(j + 1) - 1
               used(rowind(k)) = ngroups
            end do
            group(j) = ngroups
            left = left - 1
         end do
      end do
   end subroutine group_columns

   impure subroutine sparse_solver_setup(self, system, ierr)
      class(sparse_solver), intent(inout) :: self
      type(newton_system), intent(inout) :: system
      integer, intent(out) :: ierr

      integer :: g, i, j, k
      real(dp) :: delinv

      if (associated(self%jac)) then
         ierr = 0
         call self%jac(system%neq, system%t, system%y, system%ydot, system%cj, &
                       size(self%values), self%values, ierr, system%data)
         call user_error(system, ierr)
         if (ierr /= SOLVER_SUCCESS) return
      else
         do j = 1, system%neq
            self%del(j) = increment(system%y(j), system%ydot(j), system%h, &
                                    system%weights(j))
         end do
         do g = 1, self%ngroups
            ! (A loop: `where` needs a temporary array)
            do j = 1, system%neq
               self%y(j) = system%y(j)
               self%ydot(j) = system%ydot(j)
               if (self%group(j) /= g) cycle
               self%y(j) = self%y(j) + self%del(j)
               self%ydot(j) = self%ydot(j) + system%cj*self%del(j)
            end do
            call system%eval_residual(self%y, self%ydot, self%r, ierr)
            if (ierr /= SOLVER_SUCCESS) return
            do j = 1, system%neq
               if (self%group(j) /= g) cycle
               delinv = 1/self%del(j)
               do k = self%colptr(j), self%colptr(j + 1) - 1
                  i = self%rowind(k)
                  self%values(k) = (self%r(i) - system%residual(i))*delinv
               end do
            end do
         end do
      end if
      call self%factorize(ierr)
   end subroutine sparse_solver_setup

   impure subroutine sparse_solver_solve(self, system, b, ierr)
      class(sparse_solver), intent(inout) :: self
      type(newton_system), intent(inout) :: system
      real(dp), intent(inout) :: b(system%neq)
      integer, intent(out) :: ierr

      call self%backsolve(b, ierr)
   end subroutine sparse_solver_solve

end module daskr_solver_types
