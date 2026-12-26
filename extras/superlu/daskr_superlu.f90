module daskr_superlu
!! Sparse direct linear solver with SuperLU (the sequential one). A separate library:
!! `daskr` itself does not need SuperLU. SuperLU has a BSD license.
!!
!! If memory runs out, SuperLU can stop the program: it calls `exit()`. The other solvers
!! of `daskr` return a status instead.

   use daskr, only: base_linear_solver, sparse_jac_t, sparse_solver
   use iso_c_binding, only: c_associated, c_double, c_int, c_null_ptr, c_ptr
   use iso_fortran_env, only: real64
   implicit none
   private

   integer, parameter :: dp = real64

   public :: superlu_solver

   type, extends(sparse_solver) :: superlu_solver
   !! [[sparse_solver]] with SuperLU.
      type(c_ptr), private :: handle = c_null_ptr
         !! Memory of SuperLU; created by `analyze`.
   contains
      procedure :: clone => superlu_solver_clone
      procedure :: analyze => superlu_solver_analyze
      procedure :: factorize => superlu_solver_factorize
      procedure :: backsolve => superlu_solver_backsolve
      final :: superlu_solver_final
   end type superlu_solver

   interface superlu_solver
      module procedure :: new_superlu_solver
   end interface superlu_solver

   interface

      impure function daskr_superlu_create(n, colptr, rowind, base, ierr) &
         result(handle) bind(c)
         import :: c_int, c_ptr
         integer(c_int), value :: n
         integer(c_int), intent(in) :: colptr(*), rowind(*)
         integer(c_int), value :: base
         integer(c_int), intent(out) :: ierr
         type(c_ptr) :: handle
      end function daskr_superlu_create

      impure function daskr_superlu_factorize(handle, values) result(ierr) bind(c)
         import :: c_double, c_int, c_ptr
         type(c_ptr), value :: handle
         real(c_double), intent(in) :: values(*)
         integer(c_int) :: ierr
      end function daskr_superlu_factorize

      impure function daskr_superlu_solve(handle, b) result(ierr) bind(c)
         import :: c_double, c_int, c_ptr
         type(c_ptr), value :: handle
         real(c_double), intent(inout) :: b(*)
         integer(c_int) :: ierr
      end function daskr_superlu_solve

      impure subroutine daskr_superlu_free(handle) bind(c)
         import :: c_ptr
         type(c_ptr), value :: handle
      end subroutine daskr_superlu_free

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

   impure subroutine superlu_solver_clone(self, copy, ierr)
   !! As that of [[sparse_solver]], but the copy does not share the memory of SuperLU.
      class(superlu_solver), intent(in) :: self
      class(base_linear_solver), allocatable, intent(out) :: copy
      integer, intent(out) :: ierr

      integer, allocatable :: pattern(:)
      integer :: n

      n = 0
      if (allocated(self%colptr)) n = n + size(self%colptr)
      if (allocated(self%rowind)) n = n + size(self%rowind)
      allocate (pattern(n), stat=ierr)
      if (ierr /= 0) return
      deallocate (pattern)
      allocate (copy, mold=self, stat=ierr)
      if (ierr /= 0) return
      copy = self
      select type (copy)
      class is (superlu_solver)
         copy%handle = c_null_ptr
      end select
   end subroutine superlu_solver_clone

   impure subroutine superlu_solver_analyze(self, ierr)
      class(superlu_solver), intent(inout) :: self
      integer, intent(out) :: ierr

      integer(c_int) :: ierr_c

      if (c_associated(self%handle)) call daskr_superlu_free(self%handle)
      self%handle = daskr_superlu_create(size(self%colptr) - 1, self%colptr, &
                                         self%rowind, 1, ierr_c)
      ierr = ierr_c
   end subroutine superlu_solver_analyze

   impure subroutine superlu_solver_factorize(self, ierr)
      class(superlu_solver), intent(inout) :: self
      integer, intent(out) :: ierr

      ierr = daskr_superlu_factorize(self%handle, self%values)
   end subroutine superlu_solver_factorize

   impure subroutine superlu_solver_backsolve(self, b, ierr)
      class(superlu_solver), intent(inout) :: self
      real(dp), intent(inout) :: b(:)
      integer, intent(out) :: ierr

      ierr = daskr_superlu_solve(self%handle, b)
   end subroutine superlu_solver_backsolve

   impure subroutine superlu_solver_final(self)
      type(superlu_solver), intent(inout) :: self

      if (c_associated(self%handle)) call daskr_superlu_free(self%handle)
      self%handle = c_null_ptr
   end subroutine superlu_solver_final

end module daskr_superlu
