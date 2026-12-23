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
!! `daskr_solver%initialize` copies the object that it receives, and calls `initialize` of
!! the copy. So, resources that must not be copied, such as pointers to the memory of a C
!! library, are created in `initialize`, `analyze` or later, never in a constructor, and
!! are released by a final procedure.

   use iso_c_binding, only: c_null_ptr, c_ptr
   use daskr_kinds, only: dp, i8, zero
   use daskr_linpack, only: dgbfa, dgbsl, dgefa, dgesl
   use daskr_problem, only: dae_problem
   implicit none
   private

   public :: newton_system, base_linear_solver
   public :: dense_solver, banded_solver, sparse_solver, sparse_jac_t
   public :: SOLVER_SUCCESS, SOLVER_RECOVERABLE, SOLVER_STOP
   public :: open_system, close_system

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
      logical :: has_jacobian = .false.
         !! `.true.` if the user supplied the routine `jac`.
      real(dp) :: t = zero
         !! Independent variable.
      real(dp) :: cj = zero
         !! Factor of `dG/dydot` in the iteration matrix.
      real(dp) :: h = zero
         !! Step size; `0` in `solve`.
      real(dp) :: tolerance = zero
         !! For an iterative method: bound of the weighted norm of the error; `0`: solve
         !! as exactly as possible.
      real(dp), pointer, contiguous :: y(:) => null()
         !! Solution.
      real(dp), pointer, contiguous :: ydot(:) => null()
         !! Derivative of the solution.
      real(dp), pointer, contiguous :: residual(:) => null()
         !! Residual at `(t, y, ydot)`; only in `setup`.
      real(dp), pointer, contiguous :: weights(:) => null()
         !! Error weights: `1/(rtol*abs(y) + atol)`.
      class(dae_problem), pointer, private :: problem => null()
      integer, private :: nre = 0
         !! Number of residuals evaluated.
      integer, private :: ires = 0
         !! Error flag of the last call of a routine of the user.
   contains
      procedure :: eval_residual => newton_system_eval_residual
      procedure :: eval_jacobian => newton_system_eval_jacobian
   end type newton_system

   type, abstract :: base_linear_solver
   !! A linear solver of the Newton iterations.
   contains
      procedure :: initialize => base_linear_solver_initialize
         !! Prepares the solver for a problem of size `neq`. Called before each
         !! integration. The default does nothing.
      procedure(setup_t), deferred :: setup
      procedure(solve_t), deferred :: solve
   end type base_linear_solver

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

   type, extends(base_linear_solver) :: banded_solver
   !! Band matrix, LU factorization of LINPACK. To use another library, override
   !! `factorize` and `backsolve`.
      integer :: ml = 0
         !! Lower half-bandwidth.
      integer :: mu = 0
         !! Upper half-bandwidth.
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
      type(c_ptr) :: data = c_null_ptr
         !! User data for `jac`.
      integer, allocatable, private :: group(:)
         !! Group of each column: columns of the same group have no row in common, so that
         !! one residual gives the finite differences of all of them.
      integer, private :: ngroups = 0
      real(dp), allocatable, private :: y(:), ydot(:), r(:), del(:)
   contains
      procedure :: set_pattern => sparse_solver_set_pattern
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

   impure subroutine open_system(system, problem, t, y, ydot, cj, weights)
   !! For the library: associate `system` with the current point. The actual arguments may
   !! lack the attribute `target`: then the pointers are valid only in a procedure whose
   !! dummy arguments have it.
      type(newton_system), intent(inout) :: system
      class(dae_problem), intent(in), target :: problem
      real(dp), intent(in) :: t
      real(dp), intent(in), target, contiguous :: y(:)
      real(dp), intent(in), target, contiguous :: ydot(:)
      real(dp), intent(in) :: cj
      real(dp), intent(in), target, contiguous :: weights(:)

      system%problem => problem
      system%neq = problem%neq
      system%t = t
      system%y => y
      system%ydot => ydot
      system%cj = cj
      system%weights => weights
      system%nre = 0
      system%ires = 0
   end subroutine open_system

   pure subroutine close_system(system, nre, ires)
   !! For the library: number of residuals evaluated, and error flag of the last routine of
   !! the user (`0`, or negative as in DASKR).
      type(newton_system), intent(in) :: system
      integer, intent(out) :: nre
      integer, intent(out) :: ires

      nre = system%nre
      ires = system%ires
   end subroutine close_system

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

   impure subroutine newton_system_eval_jacobian(self, ld, matrix, ierr)
   !! Iteration matrix, with the routine `jac` of the user; only if `has_jacobian`. The
   !! matrix is dense (`ld = neq`) or banded (`ld = 2*ml + mu + 1`), and set to zero before
   !! the call. If `ierr` is not zero, return it from `setup`.
      class(newton_system), intent(inout) :: self
      integer, intent(in) :: ld
      real(dp), intent(out) :: matrix(ld, self%neq)
      integer, intent(out) :: ierr

      matrix = zero
      self%ires = 0
      call self%problem%jacobian(self%t, self%y, self%ydot, self%cj, ld*self%neq, &
                                 matrix, self%ires)
      ierr = callback_error(self%ires)
   end subroutine newton_system_eval_jacobian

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

   impure subroutine base_linear_solver_initialize(self, neq, ierr)
      class(base_linear_solver), intent(inout) :: self
      integer, intent(in) :: neq
      integer, intent(out) :: ierr
         !! `0`: success; positive: out of memory; negative: the solver has illegal options,
         !! or does not fit a problem of size `neq`.

      ierr = 0
   end subroutine base_linear_solver_initialize

   ! ---------------------------------------------------------------- dense_solver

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

      integer :: j
      real(dp) :: del, delinv

      if (system%has_jacobian) then
         call system%eval_jacobian(system%neq, self%matrix, ierr)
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
            self%matrix(:, j) = (self%r - system%residual)*delinv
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

   pure function new_banded_solver(ml, mu) result(solver)
   !! Banded solver with the half-bandwidths `ml` and `mu`.
      integer, intent(in) :: ml
      integer, intent(in) :: mu
      type(banded_solver) :: solver

      solver%ml = ml
      solver%mu = mu
   end function new_banded_solver

   impure subroutine banded_solver_initialize(self, neq, ierr)
      class(banded_solver), intent(inout) :: self
      integer, intent(in) :: neq
      integer, intent(out) :: ierr

      integer(i8) :: ld

      if (allocated(self%matrix)) deallocate (self%matrix)
      if (allocated(self%pivots)) deallocate (self%pivots)
      if (allocated(self%y)) deallocate (self%y, self%ydot, self%r)
      ierr = -1
      if (self%ml < 0 .or. self%ml >= neq .or. self%mu < 0 .or. self%mu >= neq) return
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

      if (system%has_jacobian) then
         call system%eval_jacobian(size(self%matrix, 1), self%matrix, ierr)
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

   impure subroutine sparse_solver_initialize(self, neq, ierr)
      class(sparse_solver), intent(inout) :: self
      integer, intent(in) :: neq
      integer, intent(out) :: ierr

      integer :: j, k

      ierr = -1
      if (.not. allocated(self%colptr) .or. .not. allocated(self%rowind)) return
      if (size(self%colptr) /= neq + 1) return
      if (self%colptr(1) /= 1 .or. self%colptr(neq + 1) /= size(self%rowind) + 1) return
      if (any(self%colptr(2:) < self%colptr(:neq))) return
      if (any(self%rowind < 1) .or. any(self%rowind > neq)) return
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
      if (ierr == 0) call group_columns(neq, self%colptr, self%rowind, self%group, &
                                        self%ngroups, ierr)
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

      integer :: j, left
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
            if (any(used(rowind(colptr(j):colptr(j + 1) - 1)) == ngroups)) cycle
            used(rowind(colptr(j):colptr(j + 1) - 1)) = ngroups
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
                       size(self%values), self%values, ierr, self%data)
         if (ierr /= SOLVER_SUCCESS) return
      else
         do j = 1, system%neq
            self%del(j) = increment(system%y(j), system%ydot(j), system%h, &
                                    system%weights(j))
         end do
         do g = 1, self%ngroups
            where (self%group == g)
               self%y = system%y + self%del
               self%ydot = system%ydot + system%cj*self%del
            elsewhere
               self%y = system%y
               self%ydot = system%ydot
            end where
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
