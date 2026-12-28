module sparse_solver_test
!! The tests of a sparse solver of `extras`, against the dense solver of the library.

   use daskr, only: base_linear_solver, daskr_statistics, daskr_status, sparse_solver
   use solver_problem, only: copies_refused, dp, integrate, neq, tol
   use test_utils, only: check
   implicit none
   private

   public :: run

contains

   impure subroutine run(differences, with_jac)
      class(sparse_solver), intent(in) :: differences
         !! Solver without `jac`.
      class(sparse_solver), intent(in) :: with_jac

      integer :: ierr
      real(dp) :: y1(neq), y2(neq)
      class(base_linear_solver), allocatable :: used, copy
      type(daskr_statistics) :: s
      type(daskr_status) :: status

      call integrate(.false., y1, s, status)
      call integrate(.false., y2, s, status, differences)
      call check(status%ok(), 'differences: status')
      call check(maxval(abs(y1 - y2)) < 10*tol, 'differences: solution')
      call integrate(.false., y2, s, status, with_jac)
      call check(status%ok(), 'jac: status')
      call check(maxval(abs(y1 - y2)) < 10*tol, 'jac: solution')

      ! A copy of a solver in use has its own memory
      call differences%clone(used, ierr)
      call check(ierr == 0, 'copy: clone')
      call used%initialize(neq, ierr)
      call check(ierr == 0, 'copy: initialize')
      call used%clone(copy, ierr)
      call check(ierr == 0, 'copy: clone of a solver in use')
      call integrate(.false., y2, s, status, used)
      call check(status%ok(), 'copy: status')
      call check(maxval(abs(y1 - y2)) < 10*tol, 'copy: solution')
      deallocate (used)
      call integrate(.false., y2, s, status, copy)
      call check(status%ok(), 'copy alone: status')
      call check(maxval(abs(y1 - y2)) < 10*tol, 'copy alone: solution')

      call check(copies_refused(differences), 'copies of a daskr_solver refused')
   end subroutine run

end module sparse_solver_test
