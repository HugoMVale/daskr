program test_superlu
!! The solver of SuperLU against the dense solver of the library.

   use daskr, only: base_linear_solver, daskr_statistics, daskr_status
   use daskr_superlu, only: superlu_solver
   use solver_problem, only: dp, integrate, neq, sparse_jac, sparse_pattern, tol
   use test_utils, only: check, finish
   implicit none

   call run()
   call finish('test_superlu')

contains

   impure subroutine run()
      ! Not in the main program, which does not deallocate its variables (Valgrind)
      integer, allocatable :: colptr(:), rowind(:)
      integer :: ierr
      real(dp) :: y1(neq), y2(neq)
      class(base_linear_solver), allocatable :: copy
      type(superlu_solver) :: solver
      type(daskr_statistics) :: s
      type(daskr_status) :: status

      call sparse_pattern(colptr, rowind)
      call integrate(.false., y1, s, status)
      call integrate(.false., y2, s, status, superlu_solver(colptr, rowind))
      call check(status%ok(), 'differences: status')
      call check(maxval(abs(y1 - y2)) < 10*tol, 'differences: solution')
      call integrate(.false., y2, s, status, &
                     superlu_solver(colptr, rowind, sparse_jac))
      call check(status%ok(), 'jac: status')
      call check(maxval(abs(y1 - y2)) < 10*tol, 'jac: solution')

      ! A copy of a solver in use has its own memory
      solver = superlu_solver(colptr, rowind)
      call solver%initialize(neq, ierr)
      call check(ierr == 0, 'copy: initialize')
      call solver%clone(copy, ierr)
      call check(ierr == 0, 'copy: clone')
      call integrate(.false., y2, s, status, solver)
      call check(status%ok(), 'copy: status')
      call check(maxval(abs(y1 - y2)) < 10*tol, 'copy: solution')
   end subroutine run

end program test_superlu
