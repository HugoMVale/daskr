module daskr_linpack
!! Selected routines from LINPACK.

   use daskr_kinds, only: dp, zero, one
   implicit none

contains

   pure subroutine dgbfa(abd, lda, n, ml, mu, ipvt, info)
   !! LU factorization of a band matrix by Gaussian elimination with partial pivoting.
   !!
   !! Port of the LINPACK routine `dgbfa` (Cleve Moler, version of 08/14/78).
   !!
   !! Band storage: `A(i,j)` is stored in `abd(i-j+m, j)`, with `m = ml + mu + 1`, for
   !! `max(1, j-mu) <= i <= min(n, j+ml)`. This uses the rows `ml+1` to `2*ml+mu+1`; the
   !! first `ml` rows are for elements generated during the factorization.

      use daskr_blas_interfaces, only: daxpy, dscal, idamax

      integer, intent(in) :: lda
         !! Leading dimension of `abd`, at least `2*ml + mu + 1`.
      integer, intent(in) :: n
         !! Order of the matrix.
      real(dp), intent(inout) :: abd(lda, n)
         !! On entry, the matrix in band storage. On return, the upper triangular matrix
         !! `U` in band storage and the multipliers of `L`, where `A = L*U` and `L` is a
         !! product of permutation and unit lower triangular matrices.
      integer, intent(in) :: ml
         !! Number of diagonals below the main diagonal, `0 <= ml < n`.
      integer, intent(in) :: mu
         !! Number of diagonals above the main diagonal, `0 <= mu < n`.
      integer, intent(out) :: ipvt(n)
         !! Pivot indices.
      integer, intent(out) :: info
         !! `0`: normal return; `k`: `U(k,k) == 0`. The latter is not an error here, but
         !! [[dgbsl]] would divide by zero.

      integer :: j, ju, jz, k, l, lm, m, mm
      real(dp) :: t

      m = ml + mu + 1
      info = 0

      ! Zero the initial fill-in columns
      do jz = mu + 2, min(n, m) - 1
         abd(m + 1 - jz:ml, jz) = zero
      end do

      jz = min(n, m) - 1
      ju = 0

      do k = 1, n - 1

         ! Zero the next fill-in column
         jz = jz + 1
         if (jz <= n) abd(1:ml, jz) = zero

         ! Find the pivot index
         lm = min(ml, n - k)
         l = idamax(lm + 1, abd(m, k), 1) + m - 1
         ipvt(k) = l + k - m

         ! A zero pivot implies that this column is already triangularized
         if (abd(l, k) == zero) then
            info = k
            cycle
         end if

         ! Interchange if necessary
         if (l /= m) then
            t = abd(l, k)
            abd(l, k) = abd(m, k)
            abd(m, k) = t
         end if

         ! Compute the multipliers. The section `m+1:` is empty for `ml == 0`, where the
         ! element `abd(m+1,k)` may not exist.
         t = -one/abd(m, k)
         call dscal(lm, t, abd(m + 1:, k), 1)

         ! Row elimination with column indexing
         ju = min(max(ju, mu + ipvt(k)), n)
         mm = m
         do j = k + 1, ju
            l = l - 1
            mm = mm - 1
            t = abd(l, j)
            if (l /= mm) then
               abd(l, j) = abd(mm, j)
               abd(mm, j) = t
            end if
            call daxpy(lm, t, abd(m + 1:, k), 1, abd(mm + 1, j), 1)
         end do

      end do

      ipvt(n) = n
      if (abd(m, n) == zero) info = n

   end subroutine dgbfa

   pure subroutine dgbsl(abd, lda, n, ml, mu, ipvt, b, job)
   !! Solution of the banded linear system `A*x = b` or `transpose(A)*x = b`, with the
   !! factors computed by [[dgbfa]].
   !!
   !! Port of the LINPACK routine `dgbsl` (Cleve Moler, version of 08/14/78). A division
   !! by zero occurs if the factor `U` has a zero on the diagonal, which does not happen
   !! if [[dgbfa]] returned `info == 0`.

      use daskr_blas_interfaces, only: daxpy, ddot

      integer, intent(in) :: lda
         !! Leading dimension of `abd`.
      integer, intent(in) :: n
         !! Order of the matrix.
      real(dp), intent(in) :: abd(lda, n)
         !! Factors computed by [[dgbfa]].
      integer, intent(in) :: ml
         !! Number of diagonals below the main diagonal.
      integer, intent(in) :: mu
         !! Number of diagonals above the main diagonal.
      integer, intent(in) :: ipvt(n)
         !! Pivot indices computed by [[dgbfa]].
      real(dp), intent(inout) :: b(n)
         !! On entry, the right-hand side. On return, the solution.
      integer, intent(in) :: job
         !! `0`: solve `A*x = b`; nonzero: solve `transpose(A)*x = b`.

      integer :: k, l, la, lb, lm, m
      real(dp) :: t

      m = ml + mu + 1

      if (job == 0) then

         ! Solve L*y = b
         if (ml > 0) then
            do k = 1, n - 1
               lm = min(ml, n - k)
               l = ipvt(k)
               t = b(l)
               if (l /= k) then
                  b(l) = b(k)
                  b(k) = t
               end if
               call daxpy(lm, t, abd(m + 1, k), 1, b(k + 1), 1)
            end do
         end if

         ! Solve U*x = y
         do k = n, 1, -1
            b(k) = b(k)/abd(m, k)
            lm = min(k, m) - 1
            la = m - lm
            lb = k - lm
            t = -b(k)
            call daxpy(lm, t, abd(la, k), 1, b(lb), 1)
         end do

      else

         ! Solve transpose(U)*y = b
         do k = 1, n
            lm = min(k, m) - 1
            la = m - lm
            lb = k - lm
            t = ddot(lm, abd(la, k), 1, b(lb), 1)
            b(k) = (b(k) - t)/abd(m, k)
         end do

         ! Solve transpose(L)*x = y
         if (ml > 0) then
            do k = n - 1, 1, -1
               lm = min(ml, n - k)
               b(k) = b(k) + ddot(lm, abd(m + 1, k), 1, b(k + 1), 1)
               l = ipvt(k)
               if (l /= k) then
                  t = b(l)
                  b(l) = b(k)
                  b(k) = t
               end if
            end do
         end if

      end if

   end subroutine dgbsl

   pure subroutine dgefa(a, lda, n, ipvt, info)
   !! LU factorization of a dense matrix by Gaussian elimination with partial pivoting.
   !!
   !! Port of the LINPACK routine `dgefa` (Cleve Moler, version of 08/14/78). The columns
   !! are updated with `daxpy`, as in the original: it returns at once for a zero
   !! multiplier, which saves most of the work for matrices with many zeros.

      use daskr_blas_interfaces, only: daxpy, dscal, idamax

      integer, intent(in) :: lda
         !! Leading dimension of `a`.
      integer, intent(in) :: n
         !! Order of the matrix.
      real(dp), intent(inout) :: a(lda, n)
         !! On entry, the matrix. On return, the upper triangular matrix `U` and the
         !! multipliers of `L`, where `A = L*U` and `L` is a product of permutation and
         !! unit lower triangular matrices.
      integer, intent(out) :: ipvt(n)
         !! Pivot indices.
      integer, intent(out) :: info
         !! `0`: normal return; `k`: `U(k,k) == 0`. The latter is not an error here, but
         !! [[dgesl]] would divide by zero.

      integer :: j, k, l
      real(dp) :: t

      info = 0

      do k = 1, n - 1

         ! Find the pivot index
         l = idamax(n - k + 1, a(k, k), 1) + k - 1
         ipvt(k) = l

         ! A zero pivot implies that this column is already triangularized
         if (a(l, k) == zero) then
            info = k
            cycle
         end if

         ! Interchange if necessary
         if (l /= k) then
            t = a(l, k)
            a(l, k) = a(k, k)
            a(k, k) = t
         end if

         ! Compute the multipliers
         t = -one/a(k, k)
         call dscal(n - k, t, a(k + 1, k), 1)

         ! Row elimination with column indexing
         do j = k + 1, n
            t = a(l, j)
            if (l /= k) then
               a(l, j) = a(k, j)
               a(k, j) = t
            end if
            call daxpy(n - k, t, a(k + 1, k), 1, a(k + 1, j), 1)
         end do

      end do

      ipvt(n) = n
      if (a(n, n) == zero) info = n

   end subroutine dgefa

   pure subroutine dgesl(a, lda, n, ipvt, b, job)
   !! Solution of the dense linear system `A*x = b` or `transpose(A)*x = b`, with the
   !! factors computed by [[dgefa]].
   !!
   !! Port of the LINPACK routine `dgesl` (Cleve Moler, version of 08/14/78). A division
   !! by zero occurs if the factor `U` has a zero on the diagonal, which does not happen
   !! if [[dgefa]] returned `info == 0`.

      use daskr_blas_interfaces, only: daxpy, ddot

      integer, intent(in) :: lda
         !! Leading dimension of `a`.
      integer, intent(in) :: n
         !! Order of the matrix.
      real(dp), intent(in) :: a(lda, n)
         !! Factors computed by [[dgefa]].
      integer, intent(in) :: ipvt(n)
         !! Pivot indices computed by [[dgefa]].
      real(dp), intent(inout) :: b(n)
         !! On entry, the right-hand side. On return, the solution.
      integer, intent(in) :: job
         !! `0`: solve `A*x = b`; nonzero: solve `transpose(A)*x = b`.

      integer :: k, l
      real(dp) :: t

      if (job == 0) then

         ! Solve L*y = b
         do k = 1, n - 1
            l = ipvt(k)
            t = b(l)
            if (l /= k) then
               b(l) = b(k)
               b(k) = t
            end if
            call daxpy(n - k, t, a(k + 1, k), 1, b(k + 1), 1)
         end do

         ! Solve U*x = y
         do k = n, 1, -1
            b(k) = b(k)/a(k, k)
            t = -b(k)
            call daxpy(k - 1, t, a(1, k), 1, b(1), 1)
         end do

      else

         ! Solve transpose(U)*y = b
         do k = 1, n
            t = ddot(k - 1, a(1, k), 1, b(1), 1)
            b(k) = (b(k) - t)/a(k, k)
         end do

         ! Solve transpose(L)*x = y
         do k = n - 1, 1, -1
            b(k) = b(k) + ddot(n - k, a(k + 1, k), 1, b(k + 1), 1)
            l = ipvt(k)
            if (l /= k) then
               t = b(l)
               b(l) = b(k)
               b(k) = t
            end if
         end do

      end if

   end subroutine dgesl

end module daskr_linpack
