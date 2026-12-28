program test_lapack
!! The LAPACK solvers against the solvers of the library.

   use daskr, only: banded_solver, base_linear_solver, daskr_statistics, daskr_status, &
      dense_solver
   use daskr_lapack, only: lapack_banded_solver, lapack_dense_solver
   use solver_problem, only: dp, integrate, jac, m, neq, tol
   use test_utils, only: check, finish
   implicit none

   call compare('dense', .false., dense_solver(), lapack_dense_solver())
   call compare('dense, jac', .true., dense_solver(jac), lapack_dense_solver(jac))
   call compare('banded', .false., banded_solver(m, m), lapack_banded_solver(m, m))
   call compare('banded, jac', .true., banded_solver(m, m, jac), &
                lapack_banded_solver(m, m, jac))
   call finish('test_lapack')

contains

   impure subroutine compare(name, ic, solver1, solver2)
      character(len=*), intent(in) :: name
      logical, intent(in) :: ic
      class(base_linear_solver), intent(in) :: solver1, solver2
      real(dp) :: y1(neq), y2(neq)
      type(daskr_statistics) :: s
      type(daskr_status) :: status
      call integrate(ic, y1, s, status, solver1)
      call integrate(ic, y2, s, status, solver2)
      call check(status%ok(), name//': status')
      call check(maxval(abs(y1 - y2)) < 10*tol, name//': solution')
   end subroutine compare

end program test_lapack
