module daskr_lapack
!! Dense and banded linear solvers with the LU factorization of LAPACK. A separate library:
!! `daskr` itself does not need LAPACK. Faster than the solvers of `daskr` for full
!! matrices from about 50 equations, with an optimized LAPACK; slower for matrices with
!! many zeros, which LINPACK skips.

   use daskr, only: banded_solver, dense_solver, jac_t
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

end module daskr_lapack
