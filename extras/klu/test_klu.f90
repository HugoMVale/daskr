program test_klu
!! The solver of KLU against the dense solver of the library.

   use daskr, only: daskr_statistics, daskr_status, DASKR_DENSE
   use daskr_klu, only: klu_solver
   use solver_problem, only: dp, integrate, neq, sparse_jac, sparse_pattern, tol
   use test_utils, only: check, finish
   implicit none

   call run()
   call finish('test_klu')

contains

   impure subroutine run()
      ! Not in the main program, which does not deallocate its variables (Valgrind)
      integer, allocatable :: colptr(:), rowind(:)
      real(dp) :: y1(neq), y2(neq)
      type(daskr_statistics) :: s
      type(daskr_status) :: status

      call sparse_pattern(colptr, rowind)
      call integrate(DASKR_DENSE, .true., .false., y1, s, status)
      call integrate(DASKR_DENSE, .false., .false., y2, s, status, klu_solver(colptr, rowind))
      call check(status%ok(), 'differences: status')
      call check(maxval(abs(y1 - y2)) < 10*tol, 'differences: solution')
      call integrate(DASKR_DENSE, .false., .false., y2, s, status, &
                     klu_solver(colptr, rowind, sparse_jac))
      call check(status%ok(), 'jac: status')
      call check(maxval(abs(y1 - y2)) < 10*tol, 'jac: solution')
   end subroutine run

end program test_klu
