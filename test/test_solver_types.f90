module my_solvers
!! Linear solvers written with the public types, as a user would.

   use daskr, only: base_linear_solver, newton_system, sparse_solver, &
      SOLVER_RECOVERABLE, SOLVER_STOP, SOLVER_SUCCESS
   use solver_problem, only: coeff, dp, interior, m, neq
   implicit none
   private

   public :: gauss_seidel, inexact_gauss_seidel, failing_solver, sparse_lu

   type, extends(base_linear_solver) :: gauss_seidel
   !! Uses the structure of the problem: no matrix, only its diagonal.
      real(dp), allocatable :: diagonal(:)
   contains
      procedure :: setup => gauss_seidel_setup
      procedure :: solve => gauss_seidel_solve
   end type gauss_seidel

   type, extends(gauss_seidel) :: inexact_gauss_seidel
   !! Stops at the tolerance of the integrator.
   contains
      procedure :: initialize => inexact_gauss_seidel_initialize
      procedure :: solve => inexact_gauss_seidel_solve
   end type inexact_gauss_seidel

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
      integer :: i
      x = 0
      do i = 1, 500
         call sweep(self%diagonal, b, x)
      end do
      b = x
      ierr = SOLVER_SUCCESS
   end subroutine gauss_seidel_solve

   pure subroutine sweep(diagonal, b, x)
      real(dp), intent(in) :: diagonal(neq), b(neq)
      real(dp), intent(inout) :: x(neq)
      integer :: k
      do k = 1, neq
         if (interior(k)) then
            x(k) = (b(k) + coeff*(x(k - 1) + x(k + 1) + x(k - m) + x(k + m)))/diagonal(k)
         else
            x(k) = b(k)
         end if
      end do
   end subroutine sweep

   impure subroutine inexact_gauss_seidel_initialize(self, neq, ierr)
      class(inexact_gauss_seidel), intent(inout) :: self
      integer, intent(in) :: neq
      integer, intent(out) :: ierr
      self%iterative = .true.
      ierr = 0
   end subroutine inexact_gauss_seidel_initialize

   impure subroutine inexact_gauss_seidel_solve(self, system, b, ierr)
      class(inexact_gauss_seidel), intent(inout) :: self
      type(newton_system), intent(inout) :: system
      real(dp), intent(inout) :: b(system%neq)
      integer, intent(out) :: ierr
      real(dp) :: x(neq), old(neq)
      x = 0
      ierr = SOLVER_RECOVERABLE
      do while (system%iterations < 1000)
         old = x
         call sweep(self%diagonal, b, x)
         system%iterations = system%iterations + 1
         ! (The error is larger than the change: a tenth of the tolerance)
         if (sqrt(sum((system%weights*(x - old))**2)/neq) < 0.1_dp*system%tolerance) then
            ierr = SOLVER_SUCCESS
            exit
         end if
      end do
      b = x
   end subroutine inexact_gauss_seidel_solve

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
!! The public types of linear solvers and preconditioners. All of them must give the same
!! solution within the tolerance, also those that a user writes; the default must be
!! `dense_solver()`; the failures of a solver must have the documented effect. (The tests
!! with the reference data compare the solvers of the library with the original DASKR.)

   use daskr, only: banded_preconditioner, banded_solver, base_linear_solver, &
      daskr_statistics, daskr_status, dense_solver, ilu_options, ilu_preconditioner, &
      krylov_solver, DASKR_CALLBACK_STOP, DASKR_ILLEGAL_INPUT, SOLVER_RECOVERABLE, &
      SOLVER_STOP
   use daskr_status_codes, only: DASKR_ILLEGAL_KRYLOV_TOLERANCE, &
      DASKR_ILLEGAL_LINEAR_SOLVER, DASKR_ILLEGAL_KRYLOV_MAX_DIMENSION, DASKR_ILLEGAL_MU, &
      DASKR_ILLEGAL_PRECONDITIONER
   use my_solvers, only: failing_solver, gauss_seidel, inexact_gauss_seidel, sparse_lu
   use solver_problem, only: copies_refused, dp, integrate, jac, m, neq, &
      sparse_jac, sparse_pattern, tol
   use test_utils, only: check, finish, same_array
   implicit none

   call library()
   call user_written()
   call sparse()
   call failures()
   call check(copies_refused(dense_solver()), 'copies refused: dense')
   call check(copies_refused(krylov_solver(max_dimension=20)), 'copies refused: krylov')
   call check(copies_refused(gauss_seidel()), 'copies refused: user-written')
   call finish('test_solver_types')

contains

   impure subroutine library()
      real(dp) :: y1(neq), y2(neq)
      type(daskr_statistics) :: s1, s2
      type(daskr_status) :: status
      integer :: i
      logical :: ic

      call integrate(.false., y1, s1, status)
      call integrate(.false., y2, s2, status, dense_solver())
      call check(same_array(y1, y2) .and. s1%nre == s2%nre, 'the default is dense_solver()')
      do i = 1, 2
         ic = i == 2
         call integrate(ic, y1, s1, status, dense_solver(jac))
         call check(status%ok(), 'dense, jac')
         call same('dense', ic, y1, dense_solver())
         call same('banded', ic, y1, banded_solver(m, m))
         call same('banded, jac', ic, y1, banded_solver(m, m, jac))
         call same('krylov', ic, y1, krylov_solver(max_dimension=20))
         call same('krylov, banded', ic, y1, krylov_solver(banded_preconditioner(1, 1)))
         call same('krylov, ilu', ic, y1, krylov_solver(ilu_preconditioner( &
            ilu_options(ml=m, mu=m, lenpfac=5, lenplufac=10, lfil=5, tolilut=1e-3_dp))))
      end do
   end subroutine library

   impure subroutine same(name, ic, y, linear_solver)
      character(len=*), intent(in) :: name
      logical, intent(in) :: ic
      real(dp), intent(in) :: y(neq)
      class(base_linear_solver), intent(in) :: linear_solver
      real(dp) :: y2(neq)
      type(daskr_statistics) :: s
      type(daskr_status) :: status
      call integrate(ic, y2, s, status, linear_solver)
      call check(status%ok(), name//': status')
      call check(maxval(abs(y - y2)) < 10*tol, name//': solution')
      select type (linear_solver)
      type is (krylov_solver)
         call check(s%nli > 0 .and. s%nps > 0, name//': counts')
         call check((s%nre_precond > 0) .eqv. allocated(linear_solver%preconditioner), &
                    name//': residuals of the preconditioner')
      class default
         call check(s%nli == 0 .and. s%nps == 0 .and. s%nre_precond == 0, name//': counts')
      end select
   end subroutine same

   impure subroutine user_written()
      class(base_linear_solver), allocatable :: used
      real(dp) :: y1(neq), y2(neq)
      type(daskr_statistics) :: s
      type(daskr_status) :: status
      call integrate(.false., y1, s, status)
      call integrate(.false., y2, s, status, gauss_seidel())
      call check(status%ok(), 'user-written: status')
      call check(maxval(abs(y1 - y2)) < 10*tol, 'user-written: solution')
      ! The object after the integration, with the counts that it keeps
      call integrate(.false., y2, s, status, failing_solver(), used)
      call check(allocated(used), 'object in use')
      if (allocated(used)) then
         select type (used)
         type is (failing_solver)
            call check(used%nsetup == s%nje .and. used%nsolve == s%nni, 'its counts')
         class default
            call check(.false., 'its type')
         end select
      end if
      call integrate(.false., y2, s, status, used=used)
      call check(same_type_as(used, dense_solver()), 'the default object')
      ! An iterative method: the integrator gives the tolerance
      call same_inexact(.false.)
      call same_inexact(.true.)
   end subroutine user_written

   impure subroutine same_inexact(ic)
      logical, intent(in) :: ic
      real(dp) :: y1(neq), y2(neq)
      type(daskr_statistics) :: s
      type(daskr_status) :: status
      call integrate(ic, y1, s, status, dense_solver(jac))
      call integrate(ic, y2, s, status, inexact_gauss_seidel())
      call check(status%ok(), 'inexact: status')
      call check(maxval(abs(y1 - y2)) < 10*tol, 'inexact: solution')
      call check(s%nli > s%nni .and. s%ncfl == 0, 'inexact: counts')
   end subroutine same_inexact

   impure subroutine sparse()
      type(sparse_lu) :: solver
      integer, allocatable :: colptr(:), rowind(:)
      real(dp) :: y1(neq), y2(neq)
      type(daskr_statistics) :: s1, s2
      type(daskr_status) :: status
      call sparse_pattern(colptr, rowind)
      call integrate(.false., y1, s1, status, banded_solver(m, m))
      call solver%set_pattern(colptr, rowind)
      call integrate(.false., y2, s2, status, solver)
      call check(status%ok(), 'sparse, differences: status')
      call check(maxval(abs(y1 - y2)) < 10*tol, 'sparse, differences: solution')
      ! 5 to 8 groups of columns, against 19 of the banded matrix
      call check(s2%nre - s2%nni < s2%nst + 10*s2%nje, 'sparse, differences: groups')
      solver%jac => sparse_jac
      call integrate(.false., y2, s2, status, solver)
      call check(status%ok(), 'sparse, jac: status')
      call check(maxval(abs(y1 - y2)) < 10*tol, 'sparse, jac: solution')
      rowind(1) = 0
      call solver%set_pattern(colptr, rowind)
      call integrate(.false., y2, s2, status, solver)
      call check(status%detail == DASKR_ILLEGAL_LINEAR_SOLVER, 'sparse: illegal pattern')
   end subroutine sparse

   impure subroutine failures()
      real(dp) :: y1(neq), y2(neq)
      type(daskr_statistics) :: s
      type(daskr_status) :: status
      call integrate(.false., y1, s, status)
      call integrate(.false., y2, s, status, &
                     failing_solver(fail_setup=2, code=SOLVER_RECOVERABLE))
      call check(status%ok() .and. maxval(abs(y1 - y2)) < 10*tol, 'recoverable setup')
      call integrate(.false., y2, s, status, &
                     failing_solver(fail_solve=5, code=SOLVER_RECOVERABLE))
      call check(status%ok() .and. maxval(abs(y1 - y2)) < 10*tol, 'recoverable solve')
      call integrate(.false., y2, s, status, &
                     failing_solver(fail_setup=2, code=SOLVER_STOP))
      call check(status%code == DASKR_CALLBACK_STOP, 'stop in setup')
      call integrate(.false., y2, s, status, &
                     failing_solver(fail_solve=5, code=SOLVER_STOP))
      call check(status%code == DASKR_CALLBACK_STOP, 'stop in solve')
      call integrate(.false., y2, s, status, banded_solver(neq, 1))
      call check(status%code == DASKR_ILLEGAL_INPUT, 'illegal half-bandwidth')
      call illegal(banded_solver(1, neq), DASKR_ILLEGAL_MU, 'mu')
      call illegal(krylov_solver(max_dimension=neq + 1), &
                   DASKR_ILLEGAL_KRYLOV_MAX_DIMENSION, 'max_dimension')
      call illegal(krylov_solver(banded_preconditioner(neq, 1)), &
                   DASKR_ILLEGAL_PRECONDITIONER, &
                   'preconditioner')
      call illegal(inexact_gauss_seidel(tolerance=2.0_dp), &
                   DASKR_ILLEGAL_KRYLOV_TOLERANCE, 'tolerance')
   end subroutine failures

   impure subroutine illegal(linear_solver, detail, name)
      class(base_linear_solver), intent(in) :: linear_solver
      integer, intent(in) :: detail
      character(len=*), intent(in) :: name
      real(dp) :: y(neq)
      type(daskr_statistics) :: s
      type(daskr_status) :: status
      call integrate(.false., y, s, status, linear_solver)
      call check(status%code == DASKR_ILLEGAL_INPUT .and. status%detail == detail, &
                 'illegal: '//name)
   end subroutine illegal

end program test_solver_types
