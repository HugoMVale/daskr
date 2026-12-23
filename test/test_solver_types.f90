module my_solvers
!! Linear solvers written with the public types, as a user would.

   use daskr, only: base_linear_solver, newton_system, sparse_solver, &
      SOLVER_RECOVERABLE, SOLVER_STOP, SOLVER_SUCCESS
   use solver_problem, only: coeff, dp, interior, m, neq
   implicit none
   private

   public :: gauss_seidel, failing_solver, sparse_lu

   type, extends(base_linear_solver) :: gauss_seidel
   !! Uses the structure of the problem: no matrix, only its diagonal.
      real(dp), allocatable :: diagonal(:)
   contains
      procedure :: setup => gauss_seidel_setup
      procedure :: solve => gauss_seidel_solve
   end type gauss_seidel

   type, extends(gauss_seidel) :: failing_solver
   !! Fails in the call `fail_setup` of `setup` or `fail_solve` of `solve`, with `code`.
      integer :: fail_setup = 0
      integer :: fail_solve = 0
      integer :: code = SOLVER_RECOVERABLE
      integer :: nsetup = 0
      integer :: nsolve = 0
   contains
      procedure :: setup => failing_solver_setup
      procedure :: solve => failing_solver_solve
   end type failing_solver

   type, extends(sparse_solver) :: sparse_lu
   !! Stands for a sparse library: expands the matrix, and eliminates without pivoting.
      real(dp), allocatable :: a(:, :)
   contains
      procedure :: factorize => sparse_lu_factorize
      procedure :: backsolve => sparse_lu_backsolve
   end type sparse_lu

contains

   impure subroutine gauss_seidel_setup(self, system, ierr)
      class(gauss_seidel), intent(inout) :: self
      type(newton_system), intent(inout) :: system
      integer, intent(out) :: ierr
      integer :: k
      if (.not. allocated(self%diagonal)) allocate (self%diagonal(system%neq))
      do k = 1, system%neq
         self%diagonal(k) = merge(system%cj + 2*system%y(k) + 4*coeff, 1.0_dp, interior(k))
      end do
      ierr = SOLVER_SUCCESS
   end subroutine gauss_seidel_setup

   impure subroutine gauss_seidel_solve(self, system, b, ierr)
      class(gauss_seidel), intent(inout) :: self
      type(newton_system), intent(inout) :: system
      real(dp), intent(inout) :: b(system%neq)
      integer, intent(out) :: ierr
      real(dp) :: x(neq)
      integer :: k, sweep
      x = 0
      do sweep = 1, 500
         do k = 1, neq
            if (interior(k)) then
               x(k) = (b(k) + coeff*(x(k - 1) + x(k + 1) + x(k - m) + x(k + m))) &
                      /self%diagonal(k)
            else
               x(k) = b(k)
            end if
         end do
      end do
      b = x
      ierr = SOLVER_SUCCESS
   end subroutine gauss_seidel_solve

   impure subroutine failing_solver_setup(self, system, ierr)
      class(failing_solver), intent(inout) :: self
      type(newton_system), intent(inout) :: system
      integer, intent(out) :: ierr
      call self%gauss_seidel%setup(system, ierr)
      self%nsetup = self%nsetup + 1
      if (self%nsetup == self%fail_setup) ierr = self%code
   end subroutine failing_solver_setup

   impure subroutine failing_solver_solve(self, system, b, ierr)
      class(failing_solver), intent(inout) :: self
      type(newton_system), intent(inout) :: system
      real(dp), intent(inout) :: b(system%neq)
      integer, intent(out) :: ierr
      call self%gauss_seidel%solve(system, b, ierr)
      self%nsolve = self%nsolve + 1
      if (self%nsolve == self%fail_solve) ierr = self%code
   end subroutine failing_solver_solve

   impure subroutine sparse_lu_factorize(self, ierr)
      class(sparse_lu), intent(inout) :: self
      integer, intent(out) :: ierr
      integer :: j, k, n
      n = size(self%colptr) - 1
      if (.not. allocated(self%a)) allocate (self%a(n, n))
      self%a = 0
      do j = 1, n
         do k = self%colptr(j), self%colptr(j + 1) - 1
            self%a(self%rowind(k), j) = self%values(k)
         end do
      end do
      do k = 1, n - 1
         self%a(k + 1:, k) = self%a(k + 1:, k)/self%a(k, k)
         do j = k + 1, n
            self%a(k + 1:, j) = self%a(k + 1:, j) - self%a(k, j)*self%a(k + 1:, k)
         end do
      end do
      ierr = SOLVER_SUCCESS
   end subroutine sparse_lu_factorize

   impure subroutine sparse_lu_backsolve(self, b, ierr)
      class(sparse_lu), intent(inout) :: self
      real(dp), intent(inout) :: b(:)
      integer, intent(out) :: ierr
      integer :: k
      do k = 1, size(b)
         b(k + 1:) = b(k + 1:) - b(k)*self%a(k + 1:, k)
      end do
      do k = size(b), 1, -1
         b(k) = b(k)/self%a(k, k)
         b(:k - 1) = b(:k - 1) - b(k)*self%a(:k - 1, k)
      end do
      ierr = SOLVER_SUCCESS
   end subroutine sparse_lu_backsolve

end module my_solvers

program test_solver_types
!! The public types of linear solvers. `dense_solver` and `banded_solver` must give the
!! results of `DASKR_DENSE` and `DASKR_BANDED` bit by bit, with the same counts; solvers
!! that a user writes must give the same solution within the tolerance; the failures of a
!! solver must have the documented effect.

   use daskr, only: banded_solver, base_linear_solver, daskr_statistics, daskr_status, &
      dense_solver, DASKR_BANDED, DASKR_CALLBACK_STOP, DASKR_DENSE, DASKR_ILLEGAL_INPUT, &
      SOLVER_RECOVERABLE, SOLVER_STOP
   use my_solvers, only: failing_solver, gauss_seidel, sparse_lu
   use solver_problem, only: dp, integrate, neq, sparse_jac, sparse_pattern, tol
   use test_utils, only: check, finish, same_array
   implicit none

   logical :: ic, user_jac
   integer :: i, j

   do i = 0, 1
      do j = 0, 1
         user_jac = i == 1
         ic = j == 1
         call same_as_builtin('dense', DASKR_DENSE, dense_solver())
         call same_as_builtin('banded', DASKR_BANDED, banded_solver(9, 9))
      end do
   end do
   call user_written()
   call sparse()
   call failures()
   call finish('test_solver_types')

contains

   impure subroutine same_as_builtin(name, builtin, linear_solver)
      character(len=*), intent(in) :: name
      integer, intent(in) :: builtin
      class(base_linear_solver), intent(in) :: linear_solver
      real(dp) :: y1(neq), y2(neq)
      type(daskr_statistics) :: s1, s2
      type(daskr_status) :: status
      call integrate(builtin, user_jac, ic, y1, s1, status)
      call check(status%ok(), name//': built-in')
      call integrate(DASKR_DENSE, user_jac, ic, y2, s2, status, linear_solver)
      call check(status%ok(), name//': object')
      call check(same_array(y1, y2), name//': same solution')
      call check(all([s1%nst, s1%nre, s1%nje, s1%nni, s1%netf, s1%ncfn] == &
                     [s2%nst, s2%nre, s2%nje, s2%nni, s2%netf, s2%ncfn]), &
                 name//': same counts')
   end subroutine same_as_builtin

   impure subroutine user_written()
      class(base_linear_solver), allocatable :: used
      real(dp) :: y1(neq), y2(neq)
      type(daskr_statistics) :: s
      type(daskr_status) :: status
      call integrate(DASKR_DENSE, .true., .false., y1, s, status)
      call integrate(DASKR_DENSE, .true., .false., y2, s, status, gauss_seidel())
      call check(status%ok(), 'user-written: status')
      call check(maxval(abs(y1 - y2)) < 10*tol, 'user-written: solution')
      ! The object after the integration, with the counts that it keeps
      call integrate(DASKR_DENSE, .true., .false., y2, s, status, failing_solver(), used)
      call check(allocated(used), 'object in use')
      if (allocated(used)) then
         select type (used)
         type is (failing_solver)
            call check(used%nsetup == s%nje .and. used%nsolve == s%nni, 'its counts')
         class default
            call check(.false., 'its type')
         end select
      end if
      call integrate(DASKR_DENSE, .true., .false., y2, s, status, used=used)
      call check(.not. allocated(used), 'no object')
   end subroutine user_written

   impure subroutine sparse()
      type(sparse_lu) :: solver
      integer, allocatable :: colptr(:), rowind(:)
      real(dp) :: y1(neq), y2(neq)
      type(daskr_statistics) :: s1, s2
      type(daskr_status) :: status
      call sparse_pattern(colptr, rowind)
      call integrate(DASKR_BANDED, .false., .false., y1, s1, status)
      call solver%set_pattern(colptr, rowind)
      call integrate(DASKR_DENSE, .false., .false., y2, s2, status, solver)
      call check(status%ok(), 'sparse, differences: status')
      call check(maxval(abs(y1 - y2)) < 10*tol, 'sparse, differences: solution')
      ! 5 to 8 groups of columns, against 19 of the banded matrix
      call check(s2%nre - s2%nni < s2%nst + 10*s2%nje, 'sparse, differences: groups')
      solver%jac => sparse_jac
      call integrate(DASKR_DENSE, .false., .false., y2, s2, status, solver)
      call check(status%ok(), 'sparse, jac: status')
      call check(maxval(abs(y1 - y2)) < 10*tol, 'sparse, jac: solution')
      rowind(1) = 0
      call solver%set_pattern(colptr, rowind)
      call integrate(DASKR_DENSE, .false., .false., y2, s2, status, solver)
      call check(status%code == DASKR_ILLEGAL_INPUT, 'sparse: illegal pattern')
   end subroutine sparse

   impure subroutine failures()
      real(dp) :: y1(neq), y2(neq)
      type(daskr_statistics) :: s
      type(daskr_status) :: status
      call integrate(DASKR_DENSE, .true., .false., y1, s, status)
      call integrate(DASKR_DENSE, .true., .false., y2, s, status, &
                     failing_solver(fail_setup=2, code=SOLVER_RECOVERABLE))
      call check(status%ok() .and. maxval(abs(y1 - y2)) < 10*tol, 'recoverable setup')
      call integrate(DASKR_DENSE, .true., .false., y2, s, status, &
                     failing_solver(fail_solve=5, code=SOLVER_RECOVERABLE))
      call check(status%ok() .and. maxval(abs(y1 - y2)) < 10*tol, 'recoverable solve')
      call integrate(DASKR_DENSE, .true., .false., y2, s, status, &
                     failing_solver(fail_setup=2, code=SOLVER_STOP))
      call check(status%code == DASKR_CALLBACK_STOP, 'stop in setup')
      call integrate(DASKR_DENSE, .true., .false., y2, s, status, &
                     failing_solver(fail_solve=5, code=SOLVER_STOP))
      call check(status%code == DASKR_CALLBACK_STOP, 'stop in solve')
      call integrate(DASKR_DENSE, .true., .false., y2, s, status, banded_solver(neq, 1))
      call check(status%code == DASKR_ILLEGAL_INPUT, 'illegal half-bandwidth')
      call integrate(DASKR_BANDED, .true., .false., y2, s, status, dense_solver())
      call check(status%code == DASKR_ILLEGAL_INPUT, 'object and option of config')
   end subroutine failures

end program test_solver_types
