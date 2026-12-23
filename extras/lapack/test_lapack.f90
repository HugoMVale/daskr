program test_lapack
!! The LAPACK solvers against the solvers of the library.

   use daskr, only: base_linear_solver, daskr_statistics, daskr_status, DASKR_DENSE
   use daskr_lapack, only: lapack_banded_solver, lapack_dense_solver
   use solver_problem, only: dp, integrate, m, neq, tol
   use test_utils, only: check, finish
   implicit none

   call compare('dense', lapack_dense_solver())
   call compare('banded', lapack_banded_solver(m, m))
   call finish('test_lapack')

contains

   impure subroutine compare(name, linear_solver)
      character(len=*), intent(in) :: name
      class(base_linear_solver), intent(in) :: linear_solver
      real(dp) :: y1(neq), y2(neq)
      type(daskr_statistics) :: s
      type(daskr_status) :: status
      integer :: i
      do i = 0, 1
         call integrate(DASKR_DENSE, i == 1, i == 1, y1, s, status)
         call integrate(DASKR_DENSE, i == 1, i == 1, y2, s, status, linear_solver)
         call check(status%ok(), name//': status')
         call check(maxval(abs(y1 - y2)) < 10*tol, name//': solution')
      end do
   end subroutine compare

end program test_lapack
