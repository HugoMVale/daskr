module daskr_klu
!! Sparse direct linear solver with KLU, of SuiteSparse. A separate library: `daskr` itself
!! does not need KLU. KLU has the license LGPL 2.1 or later.

   use daskr, only: base_linear_solver, sparse_jac_t, sparse_solver
   use iso_c_binding, only: c_associated, c_double, c_int, c_null_ptr, c_ptr
   use iso_fortran_env, only: real64
   implicit none
   private

   integer, parameter :: dp = real64

   public :: klu_solver

   type, extends(sparse_solver) :: klu_solver
   !! [[sparse_solver]] with KLU.
      type(c_ptr), private :: handle = c_null_ptr
         !! Memory of KLU; created by `analyze`.
   contains
      procedure :: clone => klu_solver_clone
      procedure :: analyze => klu_solver_analyze
      procedure :: factorize => klu_solver_factorize
      procedure :: backsolve => klu_solver_backsolve
      final :: klu_solver_final
   end type klu_solver

   interface klu_solver
      module procedure :: new_klu_solver
   end interface klu_solver

   interface

      impure function daskr_klu_create(n, colptr, rowind, base, ierr) &
         result(handle) bind(c)
         import :: c_int, c_ptr
         integer(c_int), value :: n
         integer(c_int), intent(in) :: colptr(*), rowind(*)
         integer(c_int), value :: base
         integer(c_int), intent(out) :: ierr
         type(c_ptr) :: handle
      end function daskr_klu_create

      impure function daskr_klu_factorize(handle, values) result(ierr) bind(c)
         import :: c_double, c_int, c_ptr
         type(c_ptr), value :: handle
         real(c_double), intent(in) :: values(*)
         integer(c_int) :: ierr
      end function daskr_klu_factorize

      impure function daskr_klu_solve(handle, b) result(ierr) bind(c)
         import :: c_double, c_int, c_ptr
         type(c_ptr), value :: handle
         real(c_double), intent(inout) :: b(*)
         integer(c_int) :: ierr
      end function daskr_klu_solve

      impure subroutine daskr_klu_free(handle) bind(c)
         import :: c_ptr
         type(c_ptr), value :: handle
      end subroutine daskr_klu_free

   end interface

contains

   impure function new_klu_solver(colptr, rowind, jac) result(solver)
   !! KLU solver for the pattern `colptr`, `rowind` (see [[sparse_solver]]). Without `jac`,
   !! finite differences.
      integer, intent(in) :: colptr(:)
      integer, intent(in) :: rowind(:)
      procedure(sparse_jac_t), optional :: jac
      type(klu_solver) :: solver

      call solver%set_pattern(colptr, rowind)
      if (present(jac)) solver%jac => jac
   end function new_klu_solver

   impure subroutine klu_solver_clone(self, copy, ierr)
   !! As that of [[sparse_solver]], but the copy does not share the memory of KLU.
      class(klu_solver), intent(in) :: self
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
      class is (klu_solver)
         copy%handle = c_null_ptr
      end select
   end subroutine klu_solver_clone

   impure subroutine klu_solver_analyze(self, ierr)
      class(klu_solver), intent(inout) :: self
      integer, intent(out) :: ierr

      integer(c_int) :: ierr_c

      if (c_associated(self%handle)) call daskr_klu_free(self%handle)
      self%handle = daskr_klu_create(size(self%colptr) - 1, self%colptr, self%rowind, 1, &
                                     ierr_c)
      ierr = ierr_c
   end subroutine klu_solver_analyze

   impure subroutine klu_solver_factorize(self, ierr)
      class(klu_solver), intent(inout) :: self
      integer, intent(out) :: ierr

      ierr = daskr_klu_factorize(self%handle, self%values)
   end subroutine klu_solver_factorize

   impure subroutine klu_solver_backsolve(self, b, ierr)
      class(klu_solver), intent(inout) :: self
      real(dp), intent(inout) :: b(:)
      integer, intent(out) :: ierr

      ierr = daskr_klu_solve(self%handle, b)
   end subroutine klu_solver_backsolve

   impure subroutine klu_solver_final(self)
      type(klu_solver), intent(inout) :: self

      if (c_associated(self%handle)) call daskr_klu_free(self%handle)
      self%handle = c_null_ptr
   end subroutine klu_solver_final

end module daskr_klu
