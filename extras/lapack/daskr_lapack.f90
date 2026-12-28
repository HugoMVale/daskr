module daskr_lapack
!! Dense and banded linear solvers with the LU factorization of LAPACK. A separate library:
!! `daskr` itself does not need LAPACK. Faster than the solvers of `daskr` for full
!! matrices from about 100 equations, with an optimized LAPACK; slower for matrices with
!! many zeros, which LINPACK skips.
!!
!! The functions `daskr_lapack_*` are those of the C header `daskr/daskr_lapack.h`. They
!! use the C functions `daskr_user_dense_solver` and `daskr_user_banded_solver`.

   use daskr, only: banded_solver, dense_solver, jac_t
   use daskr_capi, only: matrix_c, matrix_functions_c
   use iso_c_binding, only: c_double, c_f_pointer, c_funloc, c_funptr, c_int, c_loc, &
      c_null_ptr, c_ptr, c_sizeof
   use iso_fortran_env, only: real64
   implicit none
   private

   integer, parameter :: dp = real64

   public :: lapack_dense_solver, lapack_banded_solver

   type, extends(dense_solver) :: lapack_dense_solver
   !! [[dense_solver]] with `dgetrf` and `dgetrs`.
   contains
      procedure :: factorize => lapack_dense_solver_factorize
      procedure :: backsolve => lapack_dense_solver_backsolve
   end type lapack_dense_solver

   type, extends(banded_solver) :: lapack_banded_solver
   !! [[banded_solver]] with `dgbtrf` and `dgbtrs`.
   contains
      procedure :: factorize => lapack_banded_solver_factorize
      procedure :: backsolve => lapack_banded_solver_backsolve
   end type lapack_banded_solver

   interface lapack_dense_solver
      module procedure :: new_lapack_dense_solver
   end interface lapack_dense_solver

   interface lapack_banded_solver
      module procedure :: new_lapack_banded_solver
   end interface lapack_banded_solver

   interface

      pure subroutine dgetrf(m, n, a, lda, ipiv, info)
         import :: dp
         integer, intent(in) :: m, n, lda
         real(dp), intent(inout) :: a(lda, *)
         integer, intent(out) :: ipiv(*)
         integer, intent(out) :: info
      end subroutine dgetrf

      pure subroutine dgetrs(trans, n, nrhs, a, lda, ipiv, b, ldb, info)
         import :: dp
         character(len=1), intent(in) :: trans
         integer, intent(in) :: n, nrhs, lda, ldb
         real(dp), intent(in) :: a(lda, *)
         integer, intent(in) :: ipiv(*)
         real(dp), intent(inout) :: b(ldb, *)
         integer, intent(out) :: info
      end subroutine dgetrs

      pure subroutine dgbtrf(m, n, kl, ku, ab, ldab, ipiv, info)
         import :: dp
         integer, intent(in) :: m, n, kl, ku, ldab
         real(dp), intent(inout) :: ab(ldab, *)
         integer, intent(out) :: ipiv(*)
         integer, intent(out) :: info
      end subroutine dgbtrf

      pure subroutine dgbtrs(trans, n, kl, ku, nrhs, ab, ldab, ipiv, b, ldb, info)
         import :: dp
         character(len=1), intent(in) :: trans
         integer, intent(in) :: n, kl, ku, nrhs, ldab, ldb
         real(dp), intent(in) :: ab(ldab, *)
         integer, intent(in) :: ipiv(*)
         real(dp), intent(inout) :: b(ldb, *)
         integer, intent(out) :: info
      end subroutine dgbtrs

      impure function daskr_user_dense_solver(jac, functions, data) bind(C)
         import :: c_funptr, c_ptr
         type(c_funptr), value :: jac
         type(c_ptr), value :: functions, data
         type(c_ptr) :: daskr_user_dense_solver
      end function daskr_user_dense_solver

      impure function daskr_user_banded_solver(ml, mu, jac, functions, data) bind(C)
         import :: c_funptr, c_int, c_ptr
         integer(c_int), value :: ml, mu
         type(c_funptr), value :: jac
         type(c_ptr), value :: functions, data
         type(c_ptr) :: daskr_user_banded_solver
      end function daskr_user_banded_solver

   end interface

contains

   impure function new_lapack_dense_solver(jac) result(solver)
   !! Dense solver, with the routine `jac` or with finite differences.
      procedure(jac_t), optional :: jac
      type(lapack_dense_solver) :: solver

      if (present(jac)) solver%jac => jac
   end function new_lapack_dense_solver

   impure subroutine lapack_dense_solver_factorize(self, ierr)
      class(lapack_dense_solver), intent(inout) :: self
      integer, intent(out) :: ierr

      integer :: n

      n = size(self%matrix, 2)
      call dgetrf(n, n, self%matrix, n, self%pivots, ierr)
   end subroutine lapack_dense_solver_factorize

   impure subroutine lapack_dense_solver_backsolve(self, b, ierr)
      class(lapack_dense_solver), intent(inout) :: self
      real(dp), intent(inout) :: b(:)
      integer, intent(out) :: ierr

      integer :: n

      n = size(self%matrix, 2)
      call dgetrs('N', n, 1, self%matrix, n, self%pivots, b, n, ierr)
   end subroutine lapack_dense_solver_backsolve

   impure function new_lapack_banded_solver(ml, mu, jac) result(solver)
   !! Banded solver with the half-bandwidths `ml` and `mu`.
      integer, intent(in) :: ml
      integer, intent(in) :: mu
      procedure(jac_t), optional :: jac
      type(lapack_banded_solver) :: solver

      solver%ml = ml
      solver%mu = mu
      if (present(jac)) solver%jac => jac
   end function new_lapack_banded_solver

   impure subroutine lapack_banded_solver_factorize(self, ierr)
      class(lapack_banded_solver), intent(inout) :: self
      integer, intent(out) :: ierr

      integer :: n

      n = size(self%matrix, 2)
      call dgbtrf(n, n, self%ml, self%mu, self%matrix, size(self%matrix, 1), &
                  self%pivots, ierr)
   end subroutine lapack_banded_solver_factorize

   impure subroutine lapack_banded_solver_backsolve(self, b, ierr)
      class(lapack_banded_solver), intent(inout) :: self
      real(dp), intent(inout) :: b(:)
      integer, intent(out) :: ierr

      integer :: n

      n = size(self%matrix, 2)
      call dgbtrs('N', n, self%ml, self%mu, 1, self%matrix, size(self%matrix, 1), &
                  self%pivots, b, n, ierr)
   end subroutine lapack_banded_solver_backsolve

   ! ---------------------------------------------------------------- C interface

   impure function daskr_lapack_dense_solver(jac) result(solver) bind(C)
   !! `daskr_lapack_dense_solver` of `daskr/daskr_lapack.h`.
      type(c_funptr), value :: jac
      type(c_ptr) :: solver

      type(matrix_functions_c), target :: functions

      functions%size = c_sizeof(functions)
      functions%factorize = c_funloc(daskr_lapack_dense_factorize)
      functions%solve = c_funloc(daskr_lapack_dense_solve)
      solver = daskr_user_dense_solver(jac, c_loc(functions), c_null_ptr)
   end function daskr_lapack_dense_solver

   impure function daskr_lapack_banded_solver(ml, mu, jac) result(solver) bind(C)
   !! `daskr_lapack_banded_solver` of `daskr/daskr_lapack.h`.
      integer(c_int), value :: ml
      integer(c_int), value :: mu
      type(c_funptr), value :: jac
      type(c_ptr) :: solver

      type(matrix_functions_c), target :: functions

      functions%size = c_sizeof(functions)
      functions%factorize = c_funloc(daskr_lapack_banded_factorize)
      functions%solve = c_funloc(daskr_lapack_banded_solve)
      solver = daskr_user_banded_solver(ml, mu, jac, c_loc(functions), c_null_ptr)
   end function daskr_lapack_banded_solver

   impure subroutine arrays(matrix, values, pivots)
   !! The arrays of `matrix`.
      type(matrix_c), intent(in) :: matrix
      real(c_double), pointer, contiguous, intent(out) :: values(:, :)
      integer(c_int), pointer, contiguous, intent(out) :: pivots(:)

      call c_f_pointer(matrix%values, values, [matrix%ld, matrix%neq])
      call c_f_pointer(matrix%pivots, pivots, [matrix%neq])
   end subroutine arrays

   impure function daskr_lapack_dense_factorize(matrix, memory) result(ierr) bind(C)
      type(matrix_c), intent(in) :: matrix
      type(c_ptr), value :: memory
      integer(c_int) :: ierr

      real(c_double), pointer, contiguous :: values(:, :)
      integer(c_int), pointer, contiguous :: pivots(:)

      call arrays(matrix, values, pivots)
      call dgetrf(matrix%neq, matrix%neq, values, matrix%ld, pivots, ierr)
   end function daskr_lapack_dense_factorize

   impure function daskr_lapack_dense_solve(matrix, b, memory) result(ierr) bind(C)
      type(matrix_c), intent(in) :: matrix
      real(c_double), intent(inout) :: b(matrix%neq)
      type(c_ptr), value :: memory
      integer(c_int) :: ierr

      real(c_double), pointer, contiguous :: values(:, :)
      integer(c_int), pointer, contiguous :: pivots(:)

      call arrays(matrix, values, pivots)
      call dgetrs('N', matrix%neq, 1, values, matrix%ld, pivots, b, matrix%neq, ierr)
   end function daskr_lapack_dense_solve

   impure function daskr_lapack_banded_factorize(matrix, memory) result(ierr) bind(C)
      type(matrix_c), intent(in) :: matrix
      type(c_ptr), value :: memory
      integer(c_int) :: ierr

      real(c_double), pointer, contiguous :: values(:, :)
      integer(c_int), pointer, contiguous :: pivots(:)

      call arrays(matrix, values, pivots)
      call dgbtrf(matrix%neq, matrix%neq, matrix%ml, matrix%mu, values, matrix%ld, &
                  pivots, ierr)
   end function daskr_lapack_banded_factorize

   impure function daskr_lapack_banded_solve(matrix, b, memory) result(ierr) bind(C)
      type(matrix_c), intent(in) :: matrix
      real(c_double), intent(inout) :: b(matrix%neq)
      type(c_ptr), value :: memory
      integer(c_int) :: ierr

      real(c_double), pointer, contiguous :: values(:, :)
      integer(c_int), pointer, contiguous :: pivots(:)

      call arrays(matrix, values, pivots)
      call dgbtrs('N', matrix%neq, matrix%ml, matrix%mu, 1, values, matrix%ld, pivots, &
                  b, matrix%neq, ierr)
   end function daskr_lapack_banded_solve

end module daskr_lapack
