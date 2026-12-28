module daskr_klu
!! Sparse direct linear solver with KLU, of SuiteSparse. A separate library: `daskr` itself
!! does not need KLU. KLU has the license LGPL 2.1 or later.

   use daskr, only: sparse_jac_t
   use daskr_capi, only: c_sparse_solver, sparse_functions_c
   implicit none
   private

   public :: klu_solver

   type, extends(c_sparse_solver) :: klu_solver
   !! [[sparse_solver]] with KLU.
   contains
      procedure :: analyze => klu_solver_analyze
   end type klu_solver

   interface klu_solver
      module procedure :: new_klu_solver
   end interface klu_solver

   interface
      impure subroutine daskr_klu_functions(functions) bind(c)
      !! The functions that call KLU, in `daskr_klu.c`.
         import :: sparse_functions_c
         type(sparse_functions_c), intent(out) :: functions
      end subroutine daskr_klu_functions
   end interface

contains

   impure function new_klu_solver(colptr, rowind, jac) result(solver)
   !! KLU solver for the pattern `colptr`, `rowind` (see [[sparse_solver]]). Without
   !! `jac`, finite differences.
      integer, intent(in) :: colptr(:)
      integer, intent(in) :: rowind(:)
      procedure(sparse_jac_t), optional :: jac
      type(klu_solver) :: solver

      call solver%set_pattern(colptr, rowind)
      if (present(jac)) solver%jac => jac
   end function new_klu_solver

   impure subroutine klu_solver_analyze(self, ierr)
      class(klu_solver), intent(inout) :: self
      integer, intent(out) :: ierr

      type(sparse_functions_c) :: functions

      call daskr_klu_functions(functions)
      call self%set_functions(functions)
      call self%c_sparse_solver%analyze(ierr)
   end subroutine klu_solver_analyze

end module daskr_klu
