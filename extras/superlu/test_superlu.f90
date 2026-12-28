program test_superlu
!! The solver of SuperLU against the dense solver of the library.

   use daskr_superlu, only: superlu_solver
   use solver_problem, only: sparse_jac, sparse_pattern
   use sparse_solver_test, only: run
   use test_utils, only: finish
   implicit none

   integer, allocatable :: colptr(:), rowind(:)

   call sparse_pattern(colptr, rowind)
   call run(superlu_solver(colptr, rowind), superlu_solver(colptr, rowind, sparse_jac))
   deallocate (colptr, rowind) ! the main program does not do it (Valgrind)
   call finish('test_superlu')

end program test_superlu
