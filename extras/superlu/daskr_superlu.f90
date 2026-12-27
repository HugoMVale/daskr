module daskr_superlu
!! Sparse direct linear solver with SuperLU (the sequential one). A separate library:
!! `daskr` itself does not need SuperLU. SuperLU has a BSD license.
!!
!! If memory runs out, SuperLU can stop the program: it calls `exit()`. The other solvers
!! of `daskr` return a status instead.

   use daskr, only: sparse_jac_t
   use daskr_capi, only: c_sparse_solver, sparse_functions_c
   implicit none
   private

   public :: superlu_solver

   type, extends(c_sparse_solver) :: superlu_solver
   !! [[sparse_solver]] with SuperLU.
   contains
      procedure :: analyze => superlu_solver_analyze
   end type superlu_solver

   interface superlu_solver
      module procedure :: new_superlu_solver
   end interface superlu_solver

   interface
      impure subroutine daskr_superlu_functions(functions) bind(c)
      !! The functions that call SuperLU, in `daskr_superlu.c`.
         import :: sparse_functions_c
         type(sparse_functions_c), intent(out) :: functions
      end subroutine daskr_superlu_functions
   end interface

contains

   impure function new_superlu_solver(colptr, rowind, jac) result(solver)
   !! SuperLU solver for the pattern `colptr`, `rowind` (see [[sparse_solver]]). Without
   !! `jac`, finite differences.
      integer, intent(in) :: colptr(:)
      integer, intent(in) :: rowind(:)
      procedure(sparse_jac_t), optional :: jac
      type(superlu_solver) :: solver

      call solver%set_pattern(colptr, rowind)
      if (present(jac)) solver%jac => jac
   end function new_superlu_solver

   impure subroutine superlu_solver_analyze(self, ierr)
      class(superlu_solver), intent(inout) :: self
      integer, intent(out) :: ierr

      type(sparse_functions_c) :: functions

      call daskr_superlu_functions(functions)
      call self%set_functions(functions)
      call self%c_sparse_solver%analyze(ierr)
   end subroutine superlu_solver_analyze

end module daskr_superlu
