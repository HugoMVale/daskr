module sparskit_test_m
!! Procedures for [[test_sparskit]].

   use daskr_kinds, only: dp, zero, one
   implicit none
   private

   public :: check, matvec, dense_from_csr, test_matrix, residual_norm, csr_to_dense_perm

   integer, public :: nfail = 0

contains

   subroutine check(cond, msg)
   !! Records a failure, and prints a message, if `cond` is false.
      logical, intent(in) :: cond
      character(len=*), intent(in) :: msg
      if (.not. cond) then
         nfail = nfail + 1
         write (*, '(2a)') 'FAIL: ', msg
      end if
   end subroutine check

   subroutine matvec(n, a, ja, ia, x, y)
   !! `y = A x` for a matrix in CSR format.
      integer, intent(in) :: n
      real(dp), intent(in) :: a(*), x(n)
      integer, intent(in) :: ja(*), ia(n + 1)
      real(dp), intent(out) :: y(n)
      integer :: i, k
      do i = 1, n
         y(i) = zero
         do k = ia(i), ia(i + 1) - 1
            y(i) = y(i) + a(k)*x(ja(k))
         end do
      end do
   end subroutine matvec

   subroutine dense_from_csr(n, a, ja, ia, d)
   !! Dense copy of a square matrix in CSR format.
      integer, intent(in) :: n
      real(dp), intent(in) :: a(*)
      integer, intent(in) :: ja(*), ia(n + 1)
      real(dp), intent(out) :: d(n, n)
      integer :: i, k
      d = zero
      do i = 1, n
         do k = ia(i), ia(i + 1) - 1
            d(i, ja(k)) = d(i, ja(k)) + a(k)
         end do
      end do
   end subroutine dense_from_csr

   subroutine csr_to_dense_perm(n, a, ja, ia, perm, qperm, d)
   !! Dense matrix `P A Q`: element `(i, j)` of `A` goes to `(perm(i), qperm(j))`.
      integer, intent(in) :: n
      real(dp), intent(in) :: a(*)
      integer, intent(in) :: ja(*), ia(n + 1), perm(n), qperm(n)
      real(dp), intent(out) :: d(n, n)
      integer :: i, k
      d = zero
      do i = 1, n
         do k = ia(i), ia(i + 1) - 1
            d(perm(i), qperm(ja(k))) = a(k)
         end do
      end do
   end subroutine csr_to_dense_perm

   subroutine test_matrix(n, bw, a, ja, ia, diag_shift)
   !! Nonsymmetric banded matrix in CSR format, with columns sorted. The diagonal is
   !! `diag_shift` plus a bounded number, so that `diag_shift = 0` gives a matrix with
   !! small diagonal and strong off-diagonals, and `diag_shift` large a dominant diagonal.
      integer, intent(in) :: n, bw
      real(dp), intent(in) :: diag_shift
      real(dp), allocatable, intent(out) :: a(:)
      integer, allocatable, intent(out) :: ja(:), ia(:)
      integer :: i, j, k
      allocate (a(n*(2*bw + 1)), ja(n*(2*bw + 1)), ia(n + 1))
      k = 0
      do i = 1, n
         ia(i) = k + 1
         do j = max(1, i - bw), min(n, i + bw)
            k = k + 1
            ja(k) = j
            if (i == j) then
               a(k) = diag_shift + 0.1_dp*mod(7*i, 5)
            else
               a(k) = 1.0_dp/(1 + abs(i - j)) + 0.1_dp*mod(3*i + 5*j, 7) - 0.3_dp
            end if
         end do
      end do
      ia(n + 1) = k + 1
      ! Only the elements that are set
      a = a(:k)
      ja = ja(:k)
   end subroutine test_matrix

   function residual_norm(n, a, ja, ia, x, b) result(r)
   !! Max norm of `b - A x`, relative to the max norm of `b`.
      integer, intent(in) :: n
      real(dp), intent(in) :: a(*), x(n), b(n)
      integer, intent(in) :: ja(*), ia(n + 1)
      real(dp) :: r
      real(dp) :: ax(n)
      call matvec(n, a, ja, ia, x, ax)
      r = maxval(abs(b - ax))/maxval(abs(b))
   end function residual_norm

end module sparskit_test_m

module sparskit_ilupre_m
!! Linear problem `G = ydot - A y`, to test [[daskr_ilupre]].

   use daskr_kinds, only: dp
   implicit none
   private

   public :: res

contains

   subroutine res(t, y, ydot, cj, delta, ierr, rpar, ipar)
   !! Residuals. The matrix `A` (`n` by `n`, by columns) is in `rpar(3:)`, and `n` in
   !! `ipar(33)`.
      real(dp), intent(in) :: t
      real(dp), intent(in) :: y(*)
      real(dp), intent(in) :: ydot(*)
      real(dp), intent(in) :: cj
      real(dp), intent(out) :: delta(*)
      integer, intent(inout) :: ierr
      real(dp), intent(inout) :: rpar(*)
      integer, intent(inout) :: ipar(*)
      integer :: n, i, j
      n = ipar(33)
      do i = 1, n
         delta(i) = ydot(i)
         do j = 1, n
            delta(i) = delta(i) - rpar(2 + (j - 1)*n + i)*y(j)
         end do
      end do
      ierr = 0
   end subroutine res

end module sparskit_ilupre_m

program test_sparskit
!! Tests of [[daskr_sparskit]], and of the reordering option of [[daskr_ilupre]].

   use daskr_kinds, only: dp, zero, one
   use daskr_sparskit
   use daskr_ilupre, only: setup_ilupre, pjac_ilupre, psol_ilupre
   use sparskit_test_m
   use sparskit_ilupre_m, only: res
   implicit none

   call test_ilut()
   call test_ilutp()
   call test_ilut_errors()
   call test_ilut_limits()
   call test_coocsr_atob()
   call test_dperm()
   call test_dvperm()
   call test_scaling()
   call test_bfs()
   call test_prtmt()
   call test_ilupre()

   if (nfail > 0) then
      write (*, '(a, i0, a)') 'test_sparskit: ', nfail, ' check(s) failed'
      error stop 1
   end if
   write (*, '(a)') 'test_sparskit: all checks passed'

contains

   subroutine test_ilut()
   !! Without dropping, ILUT is an exact LU factorization.
      integer, parameter :: n = 12
      real(dp), allocatable :: a(:)
      integer, allocatable :: ja(:), ia(:)
      real(dp) :: alu(20*n), w(n), x(n), b(n), xt(n)
      integer :: jlu(20*n), ju(n), jw(2*n), ierr, i

      call test_matrix(n, 2, a, ja, ia, 5.0_dp)
      xt = [(1.0_dp + 0.25_dp*i - 0.01_dp*i**2, i=1, n)]
      call matvec(n, a, ja, ia, xt, b)

      call ilut(n, a, ja, ia, n, 0.0_dp, alu, jlu, ju, size(alu), w, jw, ierr)
      call check(ierr == 0, 'ilut: ierr')
      call lusol(n, b, x, alu, jlu, ju)
      call check(maxval(abs(x - xt)) < 1e-12_dp, 'ilut: exact solution')
      call check(residual_norm(n, a, ja, ia, x, b) < 1e-13_dp, 'ilut: residual')

      ! MSR format: the diagonal is stored inverted, `jlu(1) = n + 2`.
      call check(jlu(1) == n + 2, 'ilut: jlu(1)')
      call check(jlu(n + 1) > n + 1, 'ilut: jlu(n+1)')
   end subroutine test_ilut

   subroutine test_ilutp()
   !! Without dropping, ILUTP is exact too, also if pivoting is needed.
      integer, parameter :: n = 12
      real(dp), allocatable :: a(:), a0(:)
      integer, allocatable :: ja(:), ia(:), ja0(:)
      real(dp) :: alu(40*n), w(n), x(n), xp(n), b(n), xt(n)
      integer :: jlu(40*n), ju(n), jw(2*n), iperm(2*n), ierr, i, j
      logical :: isperm

      xt = [(1.0_dp + 0.25_dp*i - 0.01_dp*i**2, i=1, n)]

      ! Dominant diagonal: no pivoting happens.
      call test_matrix(n, 2, a0, ja0, ia, 5.0_dp)
      a = a0
      ja = ja0
      call matvec(n, a0, ja0, ia, xt, b)
      call ilutp(n, a, ja, ia, n, 0.0_dp, 0.1_dp, n, alu, jlu, ju, size(alu), w, jw, &
                 iperm, ierr)
      call check(ierr == 0, 'ilutp: ierr (no pivoting)')
      call check(all(iperm(1:n) == [(i, i=1, n)]), 'ilutp: identity permutation')
      call check(all(ja == ja0), 'ilutp: columns of A not changed')
      call lusol(n, b, x, alu, jlu, ju)
      call check(maxval(abs(x - xt)) < 1e-12_dp, 'ilutp: exact solution (no pivoting)')

      ! Zero diagonal: pivoting is needed. ILUT would replace the zero pivots.
      call test_matrix(n, 2, a0, ja0, ia, 0.0_dp)
      do i = 1, n
         do j = ia(i), ia(i + 1) - 1
            if (ja0(j) == i) a0(j) = 0.0_dp
         end do
      end do
      call matvec(n, a0, ja0, ia, xt, b)
      a = a0
      ja = ja0
      call ilutp(n, a, ja, ia, n, 0.0_dp, 1.0_dp, n, alu, jlu, ju, size(alu), w, jw, &
                 iperm, ierr)
      call check(ierr == 0, 'ilutp: ierr (pivoting)')
      isperm = all([(count(iperm(1:n) == i) == 1, i=1, n)])
      call check(isperm, 'ilutp: iperm is a permutation')
      call check(any(iperm(1:n) /= [(i, i=1, n)]), 'ilutp: pivoting happened')
      call check(all([(iperm(iperm(n + i)) == i, i=1, n)]), 'ilutp: inverse permutation')
      ! The columns of A are permuted: new column of old column j is iperm(n + j).
      call check(all([(ja(i) == iperm(n + ja0(i)), i=1, ia(n + 1) - 1)]), &
                 'ilutp: permuted columns of A')
      ! The solution is in the new numbering.
      call lusol(n, b, xp, alu, jlu, ju)
      x = [(xp(iperm(n + i)), i=1, n)]
      call check(maxval(abs(x - xt)) < 1e-10_dp, 'ilutp: exact solution (pivoting)')
      call check(residual_norm(n, a0, ja0, ia, x, b) < 1e-11_dp, 'ilutp: residual')

      ! ILUT with the same matrix does not give the solution.
      call ilut(n, a0, ja0, ia, n, 0.0_dp, alu, jlu, ju, size(alu), w, jw, ierr)
      call lusol(n, b, x, alu, jlu, ju)
      call check(maxval(abs(x - xt)) > 1e-8_dp, 'ilut: fails on zero diagonal (control)')

      ! With `mbloc = 1`, no column can be exchanged.
      a = a0
      ja = ja0
      call ilutp(n, a, ja, ia, n, 0.0_dp, 1.0_dp, 1, alu, jlu, ju, size(alu), w, jw, &
                 iperm, ierr)
      call check(all(iperm(1:n) == [(i, i=1, n)]), 'ilutp: mbloc = 1 inhibits pivoting')
   end subroutine test_ilutp

   subroutine test_ilut_errors()
      integer, parameter :: n = 6
      real(dp) :: a(20), alu(100), w(n)
      integer :: ja(20), ia(n + 1), jlu(100), ju(n), jw(2*n), iperm(2*n), ierr
      real(dp), allocatable :: at(:)
      integer, allocatable :: jat(:), iat(:)

      ! Lower and upper bidiagonal plus diagonal.
      call test_matrix(n, 1, at, jat, iat, 5.0_dp)

      ! Illegal lfil.
      call ilut(n, at, jat, iat, -1, 0.0_dp, alu, jlu, ju, 100, w, jw, ierr)
      call check(ierr == -4, 'ilut: lfil < 0 gives -4')
      call ilutp(n, at, jat, iat, -1, 0.0_dp, 0.1_dp, n, alu, jlu, ju, 100, w, jw, &
         iperm, ierr)
      call check(ierr == -4, 'ilutp: lfil < 0 gives -4')

      ! Zero row (no elements) in the middle: rows 1:3 and 5:6 have one element.
      a(1:5) = [2.0_dp, 3.0_dp, 4.0_dp, 5.0_dp, 6.0_dp]
      ja(1:5) = [1, 2, 3, 5, 6]
      ia = [1, 2, 3, 4, 4, 5, 6]
      call ilut(n, a, ja, ia, n, 0.0_dp, alu, jlu, ju, 100, w, jw, ierr)
      call check(ierr == -5, 'ilut: zero row gives -5')
      call ilutp(n, a, ja, ia, n, 0.0_dp, 0.1_dp, n, alu, jlu, ju, 100, w, jw, iperm, &
         ierr)
      call check(ierr == -5, 'ilutp: zero row gives -5')

      ! Row with only explicit zeros is a zero row too.
      a(1:6) = [2.0_dp, 3.0_dp, 4.0_dp, 0.0_dp, 5.0_dp, 6.0_dp]
      ja(1:6) = [1, 2, 3, 4, 5, 6]
      ia = [1, 2, 3, 4, 5, 6, 7]
      call ilut(n, a, ja, ia, n, 0.0_dp, alu, jlu, ju, 100, w, jw, ierr)
      call check(ierr == -5, 'ilut: row of zeros gives -5')

      ! Upper bidiagonal: insufficient storage for U.
      a(1:11) = 2.0_dp
      ja(1:11) = [1, 2, 2, 3, 3, 4, 4, 5, 5, 6, 6]
      ia = [1, 3, 5, 7, 9, 11, 12]
      call ilut(n, a, ja, ia, n, 0.0_dp, alu, jlu, ju, n + 2, w, jw, ierr)
      call check(ierr == -3, 'ilut: storage for U gives -3')
      call ilutp(n, a, ja, ia, n, 0.0_dp, 0.1_dp, n, alu, jlu, ju, n + 2, w, jw, &
         iperm, ierr)
      call check(ierr == -3, 'ilutp: storage for U gives -3')

      ! Scan of the storage length: -2 and -3 occur, and success from some length on.
      call test_matrix(n, 3, at, jat, iat, 5.0_dp)
      call scan_storage(n, at, jat, iat, .false.)
      call scan_storage(n, at, jat, iat, .true.)
      ! With enough storage it works.
      call ilut(n, a, ja, ia, n, 0.0_dp, alu, jlu, ju, 100, w, jw, ierr)
      call check(ierr == 0, 'ilut: upper bidiagonal')

   end subroutine test_ilut_errors

   subroutine scan_storage(n, at, jat, iat, pivot)
   !! Scan of the storage length: only -2 and -3 occur, both do, and success from some
   !! length.
      integer, intent(in) :: n
      real(dp), intent(in) :: at(*)
      integer, intent(in) :: jat(*), iat(n + 1)
      logical, intent(in) :: pivot
      real(dp) :: alu(200), w(n)
      integer :: jlu(200), ju(n), jw(2*n), iperm(2*n), ja(100), iwk, ier
      logical :: seen2, seen3, ok
      seen2 = .false.
      seen3 = .false.
      ok = .true.
      do iwk = n + 2, 90
         ja(1:iat(n + 1) - 1) = jat(1:iat(n + 1) - 1)
         if (pivot) then
            call ilutp(n, at, ja, iat, n, 0.0_dp, 0.1_dp, n, alu, jlu, ju, iwk, w, jw, &
                       iperm, ier)
         else
            call ilut(n, at, ja, iat, n, 0.0_dp, alu, jlu, ju, iwk, w, jw, ier)
         end if
         if (ier == -2) seen2 = .true.
         if (ier == -3) seen3 = .true.
         if (ier /= 0 .and. ier /= -2 .and. ier /= -3) ok = .false.
      end do
      call check(ok, 'ilut(p): only 0, -2, -3 for any storage length')
      call check(seen2 .and. seen3, 'ilut(p): both overflow codes occur')
      call check(ier == 0, 'ilut(p): success with enough storage')
   end subroutine scan_storage

   subroutine test_ilut_limits()
   !! Effect of `lfil` and `droptol`.
      integer, parameter :: n = 12
      real(dp), allocatable :: a(:)
      integer, allocatable :: ja(:), ia(:)
      real(dp) :: alu(40*n), w(n), x(n), b(n), xt(n), dd(n, n)
      integer :: jlu(40*n), ju(n), jw(2*n), iperm(2*n), ierr, i, lfil

      call test_matrix(n, 3, a, ja, ia, 5.0_dp)
      call dense_from_csr(n, a, ja, ia, dd)
      xt = one
      call matvec(n, a, ja, ia, xt, b)

      ! At most `lfil` elements per row in L and in U, excluding the diagonal.
      do lfil = 0, 3
         call ilut(n, a, ja, ia, lfil, 0.0_dp, alu, jlu, ju, size(alu), w, jw, ierr)
         call check(ierr == 0, 'ilut lfil: ierr')
         call check(all([(ju(i) - jlu(i) <= lfil, i=1, n)]), 'ilut: L row length <= lfil')
         call check(all([(jlu(i + 1) - ju(i) <= lfil, i=1, n)]), &
                    'ilut: U row length <= lfil')
      end do
      ! With lfil = 0 the factorization is diagonal: x = b/diag.
      call ilut(n, a, ja, ia, 0, 0.0_dp, alu, jlu, ju, size(alu), w, jw, ierr)
      call check(jlu(n + 1) == n + 2, 'ilut: lfil = 0 stores only the diagonal')
      call lusol(n, b, x, alu, jlu, ju)
      call check(all([(abs(x(i) - b(i)/dd(i, i)) < 1e-14_dp*abs(x(i)), i=1, n)]), &
                 'ilut: lfil = 0 is a diagonal solve')

      ! A large droptol drops everything except the diagonal.
      call ilut(n, a, ja, ia, n, 1.0e10_dp, alu, jlu, ju, size(alu), w, jw, ierr)
      call check(ierr == 0 .and. jlu(n + 1) == n + 2, 'ilut: large droptol')
      call ilutp(n, a, ja, ia, n, 1.0e10_dp, 0.0_dp, n, alu, jlu, ju, size(alu), w, jw, &
                 iperm, ierr)
      call check(ierr == 0 .and. jlu(n + 1) == n + 2, 'ilutp: large droptol')

      ! A moderate droptol gives fewer elements than no dropping, but a usable
      ! preconditioner.
      call ilut(n, a, ja, ia, n, 0.0_dp, alu, jlu, ju, size(alu), w, jw, ierr)
      i = jlu(n + 1)
      call ilut(n, a, ja, ia, n, 0.05_dp, alu, jlu, ju, size(alu), w, jw, ierr)
      call check(ierr == 0 .and. jlu(n + 1) < i, 'ilut: droptol reduces the fill')
      call lusol(n, b, x, alu, jlu, ju)
      call check(maxval(abs(x - xt)) < 0.5_dp, &
         'ilut: droptol still gives a preconditioner')
   end subroutine test_ilut_limits

   subroutine test_coocsr_atob()
      integer, parameter :: n = 4, nnz = 7
      ! Coordinate format: rows interleaved, columns increasing within each row.
      real(dp) :: ac(nnz) = [1.0_dp, 5.0_dp, 2.0_dp, 6.0_dp, 3.0_dp, 4.0_dp, 7.0_dp]
      integer :: ir(nnz) = [1, 3, 1, 3, 2, 4, 4]
      integer :: jc(nnz) = [1, 1, 3, 4, 2, 2, 4]
      real(dp) :: ao(nnz), bo(nnz)
      integer :: jao(nnz), iao(n + 1), jbo(nnz), ibo(n + 1)

      call coocsr(n, nnz, ac, ir, jc, ao, jao, iao)
      call check(all(iao == [1, 3, 4, 6, 8]), 'coocsr: ia')
      call check(all(jao == [1, 3, 2, 1, 4, 2, 4]), 'coocsr: ja')
      call check(all(ao == [1.0_dp, 2.0_dp, 3.0_dp, 5.0_dp, 6.0_dp, 4.0_dp, 7.0_dp]), &
                 'coocsr: a')
      call atob(n, ao, jao, iao, bo, jbo, ibo)
      call check(all(ibo == iao) .and. all(jbo == jao) .and. all(bo == ao), 'atob')
   end subroutine test_coocsr_atob

   subroutine test_dperm()
      integer, parameter :: n = 8
      real(dp), allocatable :: a(:)
      integer, allocatable :: ja(:), ia(:)
      real(dp), allocatable :: ao(:)
      integer, allocatable :: jao(:), iao(:)
      integer :: perm(n) = [3, 1, 8, 2, 7, 4, 6, 5]
      integer :: qperm(n) = [2, 4, 6, 8, 1, 3, 5, 7]
      real(dp) :: d(n, n), do_(n, n), dexp(n, n)
      integer :: job, nnz, i, j

      call test_matrix(n, 2, a, ja, ia, 3.0_dp)
      nnz = ia(n + 1) - 1
      allocate (ao(nnz), jao(nnz), iao(n + 1))
      call dense_from_csr(n, a, ja, ia, d)

      do job = 1, 4
         ao = -99.0_dp
         if (job <= 2) then
            call csr_to_dense_perm(n, a, ja, ia, perm, perm, dexp)
         else
            call csr_to_dense_perm(n, a, ja, ia, perm, qperm, dexp)
         end if
         call dperm(n, a, ja, ia, ao, jao, iao, perm, qperm, job)
         call check(iao(n + 1) == ia(n + 1), 'dperm: nnz')
         if (mod(job, 2) == 1) then
            call dense_from_csr(n, ao, jao, iao, do_)
            call check(all(do_ == dexp), 'dperm: permuted matrix (values)')
         else
            call check(all(ao == -99.0_dp), 'dperm: values untouched if job is even')
            ! Same structure as the expected one.
            do_ = zero
            do i = 1, n
               do j = iao(i), iao(i + 1) - 1
                  do_(i, jao(j)) = 1.0_dp
               end do
            end do
            call check(all((do_ /= zero) .eqv. (dexp /= zero)), &
               'dperm: permuted structure')
         end if
      end do
   end subroutine test_dperm

   subroutine test_dvperm()
      integer, parameter :: n = 7
      real(dp) :: x(n), x0(n)
      integer :: perm(n), perm0(n), i

      perm0 = [4, 6, 1, 7, 2, 3, 5]
      x0 = [(10.0_dp*i, i=1, n)]
      x = x0
      perm = perm0
      call dvperm(n, x, perm)
      call check(all(perm == perm0), 'dvperm: perm restored')
      call check(all([(x(perm0(i)) == x0(i), i=1, n)]), 'dvperm: x(perm(j)) = x0(j)')
      ! Identity.
      perm = [(i, i=1, n)]
      x = x0
      call dvperm(n, x, perm)
      call check(all(x == x0), 'dvperm: identity')
   end subroutine test_dvperm

   subroutine test_scaling()
      integer, parameter :: n = 8
      real(dp), allocatable :: a(:), a0(:)
      integer, allocatable :: ja(:), ia(:)
      real(dp) :: diag(n), dcol(n), rn(n), d0(n, n), d1(n, n)
      integer :: ierr, nrm, i, k

      call test_matrix(n, 2, a0, ja, ia, 3.0_dp)
      call dense_from_csr(n, a0, ja, ia, d0)
      dcol = [(0.5_dp + 0.3_dp*i, i=1, n)]

      ! Row scaling, in place; the norms of the rows become 1.
      do nrm = 0, 2
         a = a0
         call roscal(n, nrm, a, ia, diag, ierr)
         call check(ierr == 0, 'roscal: ierr')
         do i = 1, n
            select case (nrm)
            case (0)
               rn(i) = maxval(abs(a(ia(i):ia(i + 1) - 1)))
            case (1)
               rn(i) = sum(abs(a(ia(i):ia(i + 1) - 1)))
            case default
               rn(i) = sqrt(sum(a(ia(i):ia(i + 1) - 1)**2))
            end select
         end do
         call check(all(abs(rn - one) < 1e-14_dp), 'roscal: unit row norms')
         call dense_from_csr(n, a, ja, ia, d1)
         ! diag holds the inverse norms: B = Diag A.
         call check(all([(all(abs(d1(i, :) - diag(i)*d0(i, :)) < 1e-15_dp), i=1, n)]), &
                    'roscal: B = Diag A')
      end do

      ! Zero row: error code is the row, and the matrix is not changed.
      a = a0
      k = ia(4)
      a(ia(4):ia(5) - 1) = zero
      call roscal(n, 2, a, ia, diag, ierr)
      call check(ierr == 4, 'roscal: zero row gives its number')
      call check(all(a(1:ia(4) - 1) == a0(1:ia(4) - 1)), &
         'roscal: matrix unchanged on error')

      ! Column scaling, in place.
      a = a0
      call amudia(n, a, ja, ia, dcol)
      call dense_from_csr(n, a, ja, ia, d1)
      call check(all([(all(abs(d1(:, i) - d0(:, i)*dcol(i)) < 1e-15_dp), i=1, n)]), &
                 'amudia: B = A Diag')
   end subroutine test_scaling

   subroutine test_bfs()
   !! Reverse Cuthill-McKee as done in the preconditioner: `bfs`, then `rversp`.
      integer, parameter :: n = 10
      ! Two components (nodes 1:6 and 7:10), numbered in a scrambled order.
      integer, parameter :: ne = 11
      integer :: e1(ne) = [1, 2, 3, 4, 5, 1, 7, 8, 9, 10, 2]
      integer :: e2(ne) = [3, 4, 5, 6, 2, 6, 9, 10, 8, 7, 5]
      real(dp) :: ac(2*ne + n), ao(2*ne + n)
      integer :: ir(2*ne + n), jc(2*ne + n), ja(2*ne + n), ia(n + 1)
      integer :: iperm(n), mask(n), riord(n), levels(n + 1), perm(n), nlev, k, i, kk
      integer :: riord0(n)

      ! Symmetric pattern with diagonal, in coordinate format.
      kk = 0
      do k = 1, ne
         kk = kk + 1; ir(kk) = e1(k); jc(kk) = e2(k)
         kk = kk + 1; ir(kk) = e2(k); jc(kk) = e1(k)
      end do
      do i = 1, n
         kk = kk + 1; ir(kk) = i; jc(kk) = i
      end do
      ac = one
      call coocsr(n, kk, ac, ir, jc, ao, ja, ia)

      ! Start from node 1, traverse the other components in natural order.
      iperm = 0
      mask = 1
      riord = 0
      riord(1) = 1
      call bfs(n, ja, ia, 1, iperm, mask, 1, riord, levels, nlev)
      call check(all(mask == 1), 'bfs: mask restored')
      call check(all([(count(riord == i) == 1, i=1, n)]), 'bfs: riord is a permutation')
      call check(riord(1) == 1, 'bfs: starts at the given node')
      call check(nlev >= 3, 'bfs: number of levels')
      call check(levels(1) == 1 .and. levels(nlev + 1) == n + 1, 'bfs: level pointers')
      call check(all([(levels(i + 1) > levels(i), i=1, nlev)]), &
         'bfs: levels are not empty')
      ! Nodes of a level are neighbors of nodes of the previous level (inside a
      ! component).
      call check(all([(adjacent(ja, ia, riord(k), riord(levels(1):levels(2) - 1)), &
                       k=levels(2), levels(3) - 1)]), 'bfs: second level')

      ! Reverse permutation.
      riord0 = riord
      call rversp(n, riord)
      call check(all(riord == riord0(n:1:-1)), 'rversp')
      call check(all([(count(riord == i) == 1, i=1, n)]), 'rversp: still a permutation')
      ! Inverse, as in the preconditioner: perm(riord(i)) = i.
      do i = 1, n
         perm(riord(i)) = i
      end do
      call check(all([(riord(perm(i)) == i, i=1, n)]), 'bfs: inverse permutation')

      ! A traversal order given in iperm, and a mask excluding nodes 7:10.
      iperm = [(n + 1 - i, i=1, n)]
      mask = 1
      mask(7:10) = 2
      riord(1) = 3
      call bfs(n, ja, ia, 1, iperm, mask, 1, riord, levels, nlev)
      call check(all(mask(1:6) == 1) .and. all(mask(7:10) == 2), 'bfs: mask restored (2)')
      call check(all([(count(riord(1:6) == i) == 1, i=1, 6)]), &
         'bfs: masked nodes excluded')
      call check(levels(nlev + 1) == 7, 'bfs: last pointer with mask')

   end subroutine test_bfs

   logical function adjacent(ja, ia, node, set)
   !! True if `node` is adjacent to a node of `set` in the graph of a CSR pattern.
      integer, intent(in) :: ja(*), ia(*), node, set(:)
      integer :: q, m
      adjacent = .false.
      do q = ia(node), ia(node + 1) - 1
         do m = 1, size(set)
            if (ja(q) == set(m)) adjacent = .true.
         end do
      end do
   end function adjacent

   subroutine test_prtmt()
   !! Harwell-Boeing output: write to a scratch file, read it back.
      integer, parameter :: n = 5
      real(dp), allocatable :: a(:)
      integer, allocatable :: ja(:), ia(:)
      real(dp) :: rhs(n), arow(100), rrow(n)
      integer :: u, nnz, i, ptrcrd, indcrd, valcrd, rhscrd, totcrd, nr, nc, nz, nrhs
      integer, allocatable :: ia2(:), ja2(:)
      character(len=80) :: line
      character(len=72) :: title, ttl = 'Test matrix'
      character(len=3) :: type

      call test_matrix(n, 1, a, ja, ia, 3.0_dp)
      nnz = ia(n + 1) - 1
      rhs = [(0.5_dp*i, i=1, n)]
      open (newunit=u, status='scratch', form='formatted')
      call prtmt(n, n, a, ja, ia, rhs, ttl, 'KEY     ', 'RUA', 15, u)
      rewind (u)
      read (u, '(a72)') title
      call check(title(1:11) == 'Test matrix', 'prtmt: title')
      rewind (u)
      read (u, '(a80)') line
      call check(line(73:80) == 'KEY     ', 'prtmt: key')
      read (u, '(5i14)') totcrd, ptrcrd, indcrd, valcrd, rhscrd
      read (u, '(a3, 11x, 4i14)') type, nr, nc, nz, nrhs
      call check(type == 'RUA' .and. nr == n .and. nc == n, 'prtmt: type and size')
      call check(nz == nnz .and. nrhs == 1, 'prtmt: nnz and nrhs')
      call check(totcrd == ptrcrd + indcrd + valcrd + rhscrd, 'prtmt: card count')
      read (u, '(a80)') line
      call check(index(line, '(40I2)') == 1 .and. index(line, '(13I1)') == 17 .and. &
                 index(line, '(3D21.15)') == 33, 'prtmt: formats')
      read (u, '(a80)') line
      call check(line(1:3) == 'FNN', 'prtmt: rhs type')
      allocate (ia2(n + 1), ja2(nnz))
      read (u, '(40i2)') ia2
      read (u, '(13i1)') ja2
      read (u, '(3d21.15)') arow(1:nnz)
      read (u, '(3d21.15)') rrow
      call check(all(ia2 == ia(1:n + 1)) .and. all(ja2 == ja(1:nnz)), 'prtmt: structure')
      call check(all(abs(arow(1:nnz) - a(1:nnz)) <= 1e-14_dp*abs(a(1:nnz))), &
         'prtmt: values')
      call check(all(rrow == rhs), 'prtmt: rhs')
      close (u)
   end subroutine test_prtmt

   subroutine test_ilupre()
   !! The preconditioner solves exactly a linear system with a banded Jacobian, with and
   !! without reordering, with both factorizations and all scaling options.
      integer, parameter :: n = 12, ml = 2, mu = 2, lenpfac = 5, lenplufac = 5
      integer, parameter :: lrwp = 2*lenpfac*n + lenplufac*n + n + 2*(n + 1)
      integer, parameter :: liwp = 4*(n + 1) + 3*lenpfac*n + 2*lenplufac*n + 4*n
      real(dp) :: rpar(2 + n*n), rwp(lrwp), y(n), ydot(n), rewt(n), savr(n), wk(n)
      real(dp) :: wght(n)
      real(dp) :: b(n), xt(n), jmat(n, n), t, h, cj, err, r0(n)
      integer :: ipar(40), iwp(liwp), ierr, ierr_res, ierr_pjac, i, j, p(n), q(n)
      integer :: ireorder, ipremeth, isrnorm, jscalcol, lperm, lqperm, lrwp_min, liwp_min

      ! A: banded, nonsymmetric.
      rpar = 0.0_dp
      do j = 1, n
         do i = max(1, j - mu), min(n, j + ml)
            rpar(2 + (j - 1)*n + i) = -0.5_dp/(1 + abs(i - j)) + 0.1_dp*mod(2*i + j, 5)
         end do
      end do
      cj = 10.0_dp
      t = 0.0_dp
      h = 0.01_dp
      xt = [(1.0_dp - 0.1_dp*i + 0.02_dp*i**2, i=1, n)]
      rewt = [(1.0_dp + 0.5_dp*mod(i, 3), i=1, n)]
      wght = rewt/sqrt(real(n, dp))
      ! Exact Jacobian: cj I - A.
      do j = 1, n
         do i = 1, n
            jmat(i, j) = -rpar(2 + (j - 1)*n + i)
         end do
         jmat(j, j) = jmat(j, j) + cj
      end do
      b = matmul(jmat, xt)

      do ireorder = 0, 1
         do ipremeth = 1, 2
            do isrnorm = 0, 1
               do jscalcol = 0, 1
                  ipar = 0
                  ipar(1) = ml
                  ipar(2) = mu
                  ipar(3) = lenpfac
                  ipar(4) = lenplufac
                  ipar(5) = ipremeth
                  ipar(6) = n
                  ipar(7) = ireorder
                  ipar(8) = isrnorm
                  ipar(9) = 2
                  ipar(10) = 0
                  ipar(11) = jscalcol
                  ipar(33) = n
                  rpar(1) = 0.0_dp
                  rpar(2) = 0.01_dp
                  call setup_ilupre(n, lrwp, liwp, rpar, ipar, ierr, lrwp_min, liwp_min)
                  call check(ierr == 0, 'ilupre: setup')

                  y = [(0.3_dp*i, i=1, n)]
                  ydot = [(1.0_dp/i, i=1, n)]
                  call res(t, y, ydot, cj, r0, ierr_res, rpar, ipar)
                  savr = r0
                  call pjac_ilupre(res, ierr_res, n, t, y, ydot, rewt, savr, wk, h, cj, &
                                   rwp, iwp, ierr_pjac, rpar, ipar)
                  call check(ierr_pjac == 0 .and. ierr_res == 0, 'ilupre: pjac')

                  if (ireorder == 1) then
                     lperm = ipar(25)
                     lqperm = ipar(26)
                     p = iwp(lperm:lperm + n - 1)
                     q = iwp(lqperm:lqperm + n - 1)
                     call check(all([(count(p == i) == 1, i=1, n)]), &
                                'ilupre: perm is a permutation')
                     call check(all([(p(q(i)) == i, i=1, n)]), &
                                'ilupre: qperm is the inverse of perm')
                     call check(any(p /= [(i, i=1, n)]), &
                                'ilupre: the matrix was reordered')
                  end if

                  wk = 0.0_dp
                  call psol_ilupre(n, t, y, ydot, r0, wk, cj, wght, rwp, iwp, b, 0.0_dp, &
                                   ierr, rpar, ipar)
                  err = maxval(abs(b - xt))/maxval(abs(xt))
                  call check(ierr == 0 .and. err < 1e-5_dp, 'ilupre: exact solve')
                  if (err >= 1e-5_dp) then
                     write (*, '(a, 4i2, es10.2)') &
                        '   ireorder, ipremeth, isrnorm, jscalcol, err:', &
                        ireorder, ipremeth, isrnorm, jscalcol, err
                  end if
                  b = matmul(jmat, xt)
               end do
            end do
         end do
      end do
   end subroutine test_ilupre

end program test_sparskit

