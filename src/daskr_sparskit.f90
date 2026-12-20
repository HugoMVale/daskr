module daskr_sparskit
!! # Sparse Matrix Utilities (SPARSKIT subset)
!!
!! The subset of the SPARSKIT library (Y. Saad, Department of Computer Science and
!! Engineering, University of Minnesota) that is used by [[daskr_ilupre]]: format
!! conversion, permutations, scalings, the incomplete factorizations ILUT and ILUTP, the
!! triangular solve with their factors, and a level-set (Cuthill-McKee) reordering.
!!
!! Sparse matrices are stored in compressed sparse row (CSR) format: `a(k)` and `ja(k)`
!! are
!! the value and the column index of the \(k\)-th stored element, and the elements of row
!! \(i\) are those with `ia(i) <= k < ia(i+1)`.
!!
!! The incomplete factors are stored in modified sparse row (MSR) format, in the arrays
!! `alu`, `jlu` and `ju`: see [[ilut]].
!!
!! ## Reference
!!
!! Y. Saad, *SPARSKIT: a basic tool kit for sparse matrix computations*, Technical Report
!! RIACS-90-20, Research Institute for Advanced Computer Science, NASA Ames Research
!! Center, 1990.

   use daskr_kinds, only: dp, zero, one
   implicit none
   private

   public :: amudia, roscal, dvperm, lusol, coocsr, ilut, ilutp, atob, bfs, rversp, dperm
   public :: prtmt

contains

   subroutine diamua(nrow, a, ia, diag)
   !! Scales the rows of a matrix in place: \(A \leftarrow \mathrm{Diag}\, A\).
   !!
   !! The column indices are not needed.

      integer, intent(in) :: nrow
         !! Row dimension of `a`.
      real(dp), intent(inout) :: a(*)
         !! Values of the matrix, in CSR format. On return, the scaled values.
      integer, intent(in) :: ia(nrow + 1)
         !! Row pointers of the matrix.
      real(dp), intent(in) :: diag(nrow)
         !! Diagonal of the scaling matrix.

      integer :: ii, k
      real(dp) :: scal

      do ii = 1, nrow
         scal = diag(ii)
         do k = ia(ii), ia(ii + 1) - 1
            a(k) = a(k)*scal
         end do
      end do

   end subroutine diamua

   subroutine amudia(nrow, a, ja, ia, diag)
   !! Scales the columns of a matrix in place: \(A \leftarrow A\, \mathrm{Diag}\).

      integer, intent(in) :: nrow
         !! Row dimension of `a`.
      real(dp), intent(inout) :: a(*)
         !! Values of the matrix, in CSR format. On return, the scaled values.
      integer, intent(in) :: ja(*)
         !! Column indices of the matrix.
      integer, intent(in) :: ia(nrow + 1)
         !! Row pointers of the matrix.
      real(dp), intent(in) :: diag(*)
         !! Diagonal of the scaling matrix (one value per column).

      integer :: ii, k

      do ii = 1, nrow
         do k = ia(ii), ia(ii + 1) - 1
            a(k) = a(k)*diag(ja(k))
         end do
      end do

   end subroutine amudia

   subroutine rnrms(nrow, nrm, a, ia, diag)
   !! Computes the norm of each row of a matrix.

      integer, intent(in) :: nrow
         !! Row dimension of `a`.
      integer, intent(in) :: nrm
         !! Norm indicator: `0` is the max norm, `1` the 1-norm, and any other value (`2`)
         !! the 2-norm.
      real(dp), intent(in) :: a(*)
         !! Values of the matrix, in CSR format.
      integer, intent(in) :: ia(nrow + 1)
         !! Row pointers of the matrix.
      real(dp), intent(out) :: diag(nrow)
         !! Norms of the rows.

      integer :: ii, k
      real(dp) :: scal

      do ii = 1, nrow
         scal = zero
         if (nrm == 0) then
            do k = ia(ii), ia(ii + 1) - 1
               scal = max(scal, abs(a(k)))
            end do
         else if (nrm == 1) then
            do k = ia(ii), ia(ii + 1) - 1
               scal = scal + abs(a(k))
            end do
         else
            do k = ia(ii), ia(ii + 1) - 1
               scal = scal + a(k)**2
            end do
         end if
         if (nrm == 2) scal = sqrt(scal)
         diag(ii) = scal
      end do

   end subroutine rnrms

   subroutine roscal(nrow, nrm, a, ia, diag, ierr)
   !! Scales the rows of a matrix in place, such that their norms are one.
   !!
   !! Three norms are available: the 1-norm, the 2-norm and the max norm. On return, the
   !! matrix is \(\mathrm{Diag}\, A\), where `diag` holds the inverse of the row norms.

      integer, intent(in) :: nrow
         !! Row dimension of `a`.
      integer, intent(in) :: nrm
         !! Norm indicator: `1` for the 1-norm, `2` for the 2-norm, `0` for the max norm.
      real(dp), intent(inout) :: a(*)
         !! Values of the matrix, in CSR format. On return, the scaled values.
      integer, intent(in) :: ia(nrow + 1)
         !! Row pointers of the matrix.
      real(dp), intent(out) :: diag(nrow)
         !! Diagonal of the scaling matrix, i.e., the inverses of the row norms. If a zero
         !! row is found, the entries from that row on are not defined.
      integer, intent(out) :: ierr
         !! Error flag: `0` is a normal return, `i > 0` means that row `i` is a zero row
         !! (the
         !! matrix is not changed).

      integer :: j

      call rnrms(nrow, nrm, a, ia, diag)
      ierr = 0
      do j = 1, nrow
         if (diag(j) == zero) then
            ierr = j
            return
         else
            diag(j) = one/diag(j)
         end if
      end do
      call diamua(nrow, a, ia, diag)

   end subroutine roscal

   subroutine prtmt(nrow, ncol, a, ja, ia, rhs, title, key, type, ifmt, iounit)
   !! Writes a matrix and one right-hand side, in Harwell-Boeing format, to a file.
   !!
   !! The matrix is assumed to be stored in compressed sparse column format. The values
   !! are
   !! written with the `D` edit descriptor. The code packs as many elements as possible in
   !! each 80-character line.
   !!
   !! Author: Youcef Saad, September 1989, updated October 1989. In SPARSKIT, the routine
   !! can also write only the structure, several right-hand sides, initial guesses, exact
   !! solutions, and values with the `F` edit descriptor; only the case used by
   !! [[daskr_ilupre]] is kept here (`job = 3`, `guesol = 'NN'`, `ifmt < 100`).

      integer, intent(in) :: nrow
         !! Number of rows of the matrix.
      integer, intent(in) :: ncol
         !! Number of columns of the matrix.
      real(dp), intent(in) :: a(*)
         !! Values of the matrix, stored columnwise.
      integer, intent(in) :: ja(*)
         !! Indices of the elements of `a` (row indices if the matrix is stored
         !! columnwise).
      integer, intent(in) :: ia(*)
         !! Pointers to the beginning of each column in `a` and `ja` (`ncol + 1` values).
      real(dp), intent(in) :: rhs(*)
         !! Right-hand side (`nrow` values).
      character(len=72), intent(in) :: title
         !! Title of the matrix.
      character(len=8), intent(in) :: key
         !! Key of the matrix.
      character(len=3), intent(in) :: type
         !! Type of the matrix.
      integer, intent(in) :: ifmt
         !! Format of the real values: the `D` descriptor is used, `Dd.m`, where `m =
         !! ifmt` is
         !! the length of the mantissa and `d = ifmt + 6`. For example, `ifmt = 4` gives
         !! `D10.4`. The format of `ja` and `ia` is computed internally. Must be `< 100`.
      integer, intent(in) :: iounit
         !! Logical unit of the file, which must be open.

      integer :: totcrd, ptrcrd, indcrd, valcrd, rhscrd, nnz, nrhs, len, nperli, nrwindx
      integer :: i
      character(len=16) :: ptrfmt, indfmt
      character(len=20) :: valfmt
      character(len=3) :: rhstyp

      ! Pointer format. The length of the integers is computed in single precision, as in
      ! SPARSKIT.
      nnz = ia(ncol + 1) - 1
      len = int(log10(0.1 + real(nnz + 1))) + 1
      nperli = 80/len
      ptrcrd = ncol/nperli + 1
      ptrfmt = ' '
      ptrfmt(1:1) = '('
      call put_int(ptrfmt, 2, nperli, 2)
      ptrfmt(4:4) = 'I'
      if (len > 9) then
         call put_int(ptrfmt, 5, len, 2)
         ptrfmt(7:7) = ')'
      else
         call put_int(ptrfmt, 5, len, 1)
         ptrfmt(6:6) = ')'
      end if

      ! Row index format.
      len = int(log10(0.1 + real(nrow))) + 1
      nperli = min(80/len, nnz)
      indcrd = (nnz - 1)/nperli + 1
      indfmt = ' '
      indfmt(1:1) = '('
      call put_int(indfmt, 2, nperli, 2)
      indfmt(4:4) = 'I'
      call put_int(indfmt, 5, len, 1)
      indfmt(6:6) = ')'

      ! Values and right-hand side format (the same for both).
      len = ifmt + 6
      nperli = 80/len
      valfmt = ' '
      valfmt(1:1) = '('
      i = 2
      if (nperli <= 9) then
         call put_int(valfmt, i, nperli, 1)
         i = i + 1
      else
         call put_int(valfmt, i, nperli, 2)
         i = i + 2
      end if
      valfmt(i:i) = 'D'
      i = i + 1
      if (len <= 9) then
         call put_int(valfmt, i, len, 1)
         i = i + 1
      else
         call put_int(valfmt, i, len, 2)
         i = i + 2
      end if
      valfmt(i:i) = '.'
      i = i + 1
      if (ifmt <= 9) then
         call put_int(valfmt, i, ifmt, 1)
         i = i + 1
      else
         call put_int(valfmt, i, ifmt, 2)
         i = i + 2
      end if
      valfmt(i:i) = ')'

      valcrd = (nnz - 1)/nperli + 1
      nrhs = 1
      rhscrd = (nrhs*nrow - 1)/nperli + 1
      rhstyp = 'FNN'

      totcrd = ptrcrd + indcrd + valcrd + rhscrd
      nrwindx = 0

      ! Header.
      write (iounit, '(a72, a8 / 5i14 / a3, 11x, 4i14 / 2a16, 2a20)') &
         title, key, totcrd, ptrcrd, indcrd, valcrd, rhscrd, type, nrow, ncol, nnz, &
         nrhs, ptrfmt, indfmt, valfmt, valfmt
      write (iounit, '(a3, 11x, i14, i14)') rhstyp, nrhs, nrwindx

      ! Data.
      write (iounit, ptrfmt) (ia(i), i=1, ncol + 1)
      write (iounit, indfmt) (ja(i), i=1, nnz)
      write (iounit, valfmt) (a(i), i=1, nnz)
      write (iounit, valfmt) (rhs(i), i=1, nrow*nrhs)

   end subroutine prtmt

   pure subroutine put_int(str, pos, val, width)
   !! Writes a non-negative integer, right-justified in `width` characters, into `str`,
   !! starting at `pos`. Used to build edit descriptors without internal I/O.

      character(len=*), intent(inout) :: str
         !! String to modify.
      integer, intent(in) :: pos
         !! Position of the first character.
      integer, intent(in) :: val
         !! Value to write (`val >= 0`).
      integer, intent(in) :: width
         !! Number of characters.

      integer :: k, v

      v = val
      do k = pos + width - 1, pos, -1
         if (v > 0 .or. k == pos + width - 1) then
            str(k:k) = achar(iachar('0') + mod(v, 10))
            v = v/10
         else
            str(k:k) = ' '
         end if
      end do

   end subroutine put_int

   subroutine coocsr(nrow, nnz, a, ir, jc, ao, jao, iao)
   !! Converts a matrix from coordinate format to compressed sparse row format.
   !!
   !! The order of the elements in coordinate format is arbitrary. The routine is not in
   !! place. Coded by Y. Saad, September 1989.

      integer, intent(in) :: nrow
         !! Dimension of the matrix.
      integer, intent(in) :: nnz
         !! Number of nonzero elements.
      real(dp), intent(in) :: a(*)
         !! Values of the nonzero elements, in coordinate format.
      integer, intent(in) :: ir(*)
         !! Row indices of the nonzero elements.
      integer, intent(in) :: jc(*)
         !! Column indices of the nonzero elements.
      real(dp), intent(out) :: ao(*)
         !! Values of the matrix, in CSR format.
      integer, intent(out) :: jao(*)
         !! Column indices of the matrix, in CSR format.
      integer, intent(out) :: iao(*)
         !! Row pointers of the matrix, in CSR format (`nrow + 1` values).

      integer :: k, k0, j, i, iad
      real(dp) :: x

      iao(1:nrow + 1) = 0
      ! Row lengths.
      do k = 1, nnz
         iao(ir(k)) = iao(ir(k)) + 1
      end do
      ! Starting position of each row.
      k = 1
      do j = 1, nrow + 1
         k0 = iao(j)
         iao(j) = k
         k = k + k0
      end do
      ! Fill in the output matrix.
      do k = 1, nnz
         i = ir(k)
         j = jc(k)
         x = a(k)
         iad = iao(i)
         ao(iad) = x
         jao(iad) = j
         iao(i) = iad + 1
      end do
      ! Shift back iao.
      do j = nrow, 1, -1
         iao(j + 1) = iao(j)
      end do
      iao(1) = 1

   end subroutine coocsr

   subroutine rperm(nrow, a, ja, ia, ao, jao, iao, perm, job)
   !! Permutes the rows of a matrix in CSR format: \(B = P A\), where \(P\) is a
   !! permutation
   !! matrix.
   !!
   !! Row `j` of `a` becomes row `perm(j)` of the output. Y. Saad, May 1990, recoded
   !! January 1991.

      integer, intent(in) :: nrow
         !! Dimension of the matrix.
      real(dp), intent(in) :: a(*)
         !! Values of the input matrix (not used if `job /= 1`).
      integer, intent(in) :: ja(*)
         !! Column indices of the input matrix.
      integer, intent(in) :: ia(nrow + 1)
         !! Row pointers of the input matrix.
      real(dp), intent(inout) :: ao(*)
         !! Values of the output matrix (not used if `job /= 1`).
      integer, intent(inout) :: jao(*)
         !! Column indices of the output matrix.
      integer, intent(inout) :: iao(nrow + 1)
         !! Row pointers of the output matrix.
      integer, intent(in) :: perm(nrow)
         !! Destination of each row.
      integer, intent(in) :: job
         !! If `job = 1`, the values are copied too; otherwise they are ignored.

      integer :: i, j, ii, k, ko
      logical :: values

      values = (job == 1)

      ! Pointers of the output matrix.
      do j = 1, nrow
         i = perm(j)
         iao(i + 1) = ia(j + 1) - ia(j)
      end do
      iao(1) = 1
      do j = 1, nrow
         iao(j + 1) = iao(j + 1) + iao(j)
      end do

      ! Copy. Old row `ii` is new row `perm(ii)`; `ko` is the new pointer.
      do ii = 1, nrow
         ko = iao(perm(ii))
         do k = ia(ii), ia(ii + 1) - 1
            jao(ko) = ja(k)
            if (values) ao(ko) = a(k)
            ko = ko + 1
         end do
      end do

   end subroutine rperm

   subroutine cperm(ja, nnz, perm)
   !! Permutes in place the columns of a matrix in CSR format: \(B = A P\), where \(P\)
   !! is a
   !! permutation matrix.
   !!
   !! Column `j` becomes column `perm(j)`. Only the column indices change. Y. Saad, May
   !! 1990,
   !! modified January 1991.

      integer, intent(inout) :: ja(*)
         !! Column indices of the matrix.
      integer, intent(in) :: nnz
         !! Number of stored elements, `ia(nrow + 1) - 1`.
      integer, intent(in) :: perm(*)
         !! Destination of each column.

      integer :: k

      do k = 1, nnz
         ja(k) = perm(ja(k))
      end do

   end subroutine cperm

   subroutine dperm(nrow, a, ja, ia, ao, jao, iao, perm, qperm, job)
   !! Permutes the rows and columns of a matrix in CSR format: \(A_o = P A Q\), where
   !! \(P\)
   !! and \(Q\) are permutation matrices.
   !!
   !! \(P\) maps row `i` into row `perm(i)` and \(Q\) maps column `j` into column
   !! `qperm(j)`: `a(i,j)` becomes `a(perm(i), qperm(j))`. The output matrix is not
   !! necessarily sorted. The input and output matrices must not overlap. Y. Saad,
   !! September 1989, recoded January 1991.

      integer, intent(in) :: nrow
         !! Dimension of the matrix.
      real(dp), intent(in) :: a(*)
         !! Values of the input matrix (not used if `job = 2, 4`).
      integer, intent(in) :: ja(*)
         !! Column indices of the input matrix.
      integer, intent(in) :: ia(nrow + 1)
         !! Row pointers of the input matrix.
      real(dp), intent(inout) :: ao(*)
         !! Values of the output matrix (not used if `job = 2, 4`).
      integer, intent(inout) :: jao(*)
         !! Column indices of the output matrix.
      integer, intent(inout) :: iao(nrow + 1)
         !! Row pointers of the output matrix.
      integer, intent(in) :: perm(nrow)
         !! Destination of each row, and also of each column if the permutation is
         !! symmetric
         !! (`job = 1, 2`).
      integer, intent(in) :: qperm(*)
         !! Destination of each column. Used only if `job = 3, 4`.
      integer, intent(in) :: job
         !! Work to be done: `1`, symmetric permutation, \(P A P^T\); `2`, as `1`,
         !! ignoring
         !! the values; `3`, nonsymmetric permutation, \(P A Q\); `4`, as `3`, ignoring
         !! the
         !! values.

      integer :: locjob

      ! The values are copied only if job is odd.
      locjob = mod(job, 2)

      ! Rows first, then columns.
      call rperm(nrow, a, ja, ia, ao, jao, iao, perm, locjob)
      if (job <= 2) then
         call cperm(jao, ia(nrow + 1) - 1, perm)
      else
         call cperm(jao, ia(nrow + 1) - 1, qperm)
      end if

   end subroutine dperm

   subroutine dvperm(n, x, perm)
   !! Permutes in place a real vector: on return, `x(perm(j))` is the original `x(j)`.
   !!
   !! The array `perm` is modified during the execution, but restored on return. Y. Saad,
   !! September 1989.

      integer, intent(in) :: n
         !! Length of the vectors.
      real(dp), intent(inout) :: x(n)
         !! Vector to permute.
      integer, intent(inout) :: perm(n)
         !! Permutation. Unchanged on return.

      real(dp) :: tmp, tmp1
      integer :: init, ii, k, next, j

      k = 0
      outer: do init = 1, n
         if (perm(init) < 0) cycle outer
         ! New cycle.
         tmp = x(init)
         ii = perm(init)
         perm(init) = -perm(init)
         chase: do
            k = k + 1
            ! Save the chased element.
            tmp1 = x(ii)
            x(ii) = tmp
            next = perm(ii)
            if (next < 0) exit chase  ! the cycle is closed
            if (k > n) exit outer
            tmp = tmp1
            perm(ii) = -perm(ii)
            ii = next
         end do chase
      end do outer

      do j = 1, n
         perm(j) = -perm(j)
      end do

   end subroutine dvperm

   subroutine ilut(n, a, ja, ia, lfil, droptol, alu, jlu, ju, iwk, w, jw, ierr)
   !! ILUT preconditioner: incomplete LU factorization with dual truncation mechanism.
   !!
   !! Author: Yousef Saad, May 1990, latest revision August 1996.
   !!
   !! ## Dual drop strategy
   !!
   !! 1. Thresholding in L and U, set by `droptol`: any element whose magnitude is less
   !!   than
   !!    some tolerance (relative to the average absolute value of the elements of the
   !! row of
   !!    `a`) is dropped.
   !! 2. Keeping only the largest `lfil` elements in the \(i\)-th row of L and the largest
   !!    `lfil` elements in the \(i\)-th row of U (excluding the diagonal elements).
   !!
   !! One can use `droptol = 0` to get a strategy based on keeping the largest elements in
   !! each row of L and U. Taking `droptol /= 0` but `lfil = n` gives the usual threshold
   !! strategy (however, fill-in is then unpredictable).
   !!
   !! ## Storage
   !!
   !! `alu` and `jlu` contain the L and U factors together, in modified sparse row (MSR)
   !! format. The diagonal (stored in `alu(1:n)`) is inverted. Each \(i\)-th row of the
   !! matrix contains the \(i\)-th row of L (excluding the diagonal entry, which is 1)
   !! followed by the \(i\)-th row of U. The diagonal elements of the input matrix must be
   !! nonzero (at least structurally).

      integer, intent(in) :: n
         !! Row dimension of the matrix.
      real(dp), intent(in) :: a(*)
         !! Values of the matrix, in CSR format.
      integer, intent(in) :: ja(*)
         !! Column indices of the matrix.
      integer, intent(in) :: ia(n + 1)
         !! Row pointers of the matrix.
      integer, intent(in) :: lfil
         !! Fill-in parameter: each row of L and each row of U will have a maximum of
         !! `lfil`
         !! elements (excluding the diagonal element). Must be `>= 0`.
      real(dp), intent(in) :: droptol
         !! Threshold for dropping small terms in the factorization.
      real(dp), intent(inout) :: alu(*)
         !! Values of the L and U factors, in MSR format.
      integer, intent(inout) :: jlu(*)
         !! Indices of the L and U factors, in MSR format.
      integer, intent(inout) :: ju(n)
         !! Pointer to the beginning of each row of U in `alu` and `jlu`.
      integer, intent(in) :: iwk
         !! Length of the arrays `alu` and `jlu`. If they are not big enough to store the
         !! factorization, the routine stops with an error.
      real(dp), intent(inout) :: w(n)
         !! Real work array.
      integer, intent(inout) :: jw(2*n)
         !! Integer work array. `w` and `ju` store the working row (`1:ii-1` is the L
         !! part,
         !! `ii:n` the U part); `jw(n+1:2*n)` stores nonzero indicators.
      integer, intent(out) :: ierr
         !! Error flag:
         !!
         !! - `0`: successful return.
         !! - `-1`: the input matrix may be wrong (the elimination generated a row of L
         !!   or U
         !!   whose length is greater than `n`).
         !! - `-2`: the matrix L overflows the array `alu`.
         !! - `-3`: the matrix U overflows the array `alu`.
         !! - `-4`: illegal value of `lfil`.
         !! - `-5`: zero row encountered.

      integer :: ju0, k, j1, j2, j, ii, i, lenl, lenu, jj, jrow, jpos, nlen
      real(dp) :: tnorm, t, s, fact

      if (lfil < 0) then
         ierr = -4
         return
      end if

      ! `ju0` points to the next element to be added to alu, jlu.
      ju0 = n + 2
      jlu(1) = ju0

      ! Nonzero indicator array.
      jw(n + 1:2*n) = 0

      ! Main loop.
      do ii = 1, n
         j1 = ia(ii)
         j2 = ia(ii + 1) - 1
         tnorm = zero
         do k = j1, j2
            tnorm = tnorm + abs(a(k))
         end do
         if (tnorm == zero) then
            ierr = -5
            return
         end if
         tnorm = tnorm/real(j2 - j1 + 1, dp)

         ! Unpack the L and U parts of the row of `a` in the arrays `w` and `jw`.
         lenu = 1
         lenl = 0
         jw(ii) = ii
         w(ii) = zero
         jw(n + ii) = ii

         do j = j1, j2
            k = ja(j)
            t = a(j)
            if (k < ii) then
               lenl = lenl + 1
               jw(lenl) = k
               w(lenl) = t
               jw(n + k) = lenl
            else if (k == ii) then
               w(ii) = t
            else
               lenu = lenu + 1
               jpos = ii + lenu - 1
               jw(jpos) = k
               w(jpos) = t
               jw(n + k) = jpos
            end if
         end do
         jj = 0
         nlen = 0

         ! Eliminate previous rows.
         elim: do
            jj = jj + 1
            if (jj > lenl) exit elim

            ! To eliminate in the correct order, select the smallest column index among
            ! jw(k), k = jj+1, ..., lenl.
            jrow = jw(jj)
            k = jj
            do j = jj + 1, lenl
               if (jw(j) < jrow) then
                  jrow = jw(j)
                  k = j
               end if
            end do

            if (k /= jj) then
               ! Exchange in jw.
               j = jw(jj)
               jw(jj) = jw(k)
               jw(k) = j
               ! Exchange in the indicator array.
               jw(n + jrow) = jj
               jw(n + j) = k
               ! Exchange in w.
               s = w(jj)
               w(jj) = w(k)
               w(k) = s
            end if

            ! Zero out the element in the row by setting the indicator to zero.
            jw(n + jrow) = 0

            ! Multiplier for the row to be eliminated.
            fact = w(jj)*alu(jrow)
            if (abs(fact) <= droptol) cycle elim

            ! Combine the current row and row `jrow`.
            do k = ju(jrow), jlu(jrow + 1) - 1
               s = fact*alu(k)
               j = jlu(k)
               jpos = jw(n + j)
               if (j >= ii) then
                  ! Upper part.
                  if (jpos == 0) then
                     ! Fill-in element.
                     lenu = lenu + 1
                     if (lenu > n) then
                        ierr = -1
                        return
                     end if
                     i = ii + lenu - 1
                     jw(i) = j
                     jw(n + j) = i
                     w(i) = -s
                  else
                     w(jpos) = w(jpos) - s
                  end if
               else
                  ! Lower part.
                  if (jpos == 0) then
                     ! Fill-in element.
                     lenl = lenl + 1
                     if (lenl > n) then
                        ierr = -1
                        return
                     end if
                     jw(lenl) = j
                     jw(n + j) = lenl
                     w(lenl) = -s
                  else
                     w(jpos) = w(jpos) - s
                  end if
               end if
            end do

            ! Store this pivot element, from left to right: no danger of overlap with the
            ! working elements in L (pivots).
            nlen = nlen + 1
            w(nlen) = fact
            jw(nlen) = jrow
         end do elim

         ! Reset the indicator to zero (U part).
         do k = 1, lenu
            jw(n + jw(ii + k - 1)) = 0
         end do

         ! Update the L matrix, sorting by quick-split.
         lenl = nlen
         nlen = min(lenl, lfil)
         call qsplit(w, jw, lenl, nlen)

         ! Store the L part.
         do k = 1, nlen
            if (ju0 > iwk) then
               ierr = -2
               return
            end if
            alu(ju0) = w(k)
            jlu(ju0) = jw(k)
            ju0 = ju0 + 1
         end do

         ! Pointer to the beginning of row ii of U.
         ju(ii) = ju0

         ! Update the U matrix: first apply the dropping strategy.
         nlen = 0
         do k = 1, lenu - 1
            if (abs(w(ii + k)) > droptol*tnorm) then
               nlen = nlen + 1
               w(ii + nlen) = w(ii + k)
               jw(ii + nlen) = jw(ii + k)
            end if
         end do
         lenu = nlen + 1
         nlen = min(lenu, lfil)

         if (lenu > 1) call qsplit(w(ii + 1), jw(ii + 1), lenu - 1, nlen)

         ! Copy.
         if (nlen + ju0 > iwk) then
            ierr = -3
            return
         end if
         do k = ii + 1, ii + nlen - 1
            jlu(ju0) = jw(k)
            alu(ju0) = w(k)
            ju0 = ju0 + 1
         end do

         ! Store the inverse of the diagonal element of U. Note that the constant is a
         ! single precision value, as in SPARSKIT.
         if (w(ii) == zero) w(ii) = (real(0.0001, dp) + droptol)*tnorm
         alu(ii) = one/w(ii)

         ! Pointer to the beginning of the next row of U.
         jlu(ii + 1) = ju0
      end do

      ierr = 0

   end subroutine ilut

   subroutine ilutp( &
      n, a, ja, ia, lfil, droptol, permtol, mbloc, alu, jlu, ju, iwk, w, jw, iperm, ierr)
   !! ILUTP preconditioner: ILUT with column pivoting.
   !!
   !! Incomplete LU factorization with dual truncation mechanism, as [[ilut]], and with
   !! pivoting. Author: Yousef Saad, September 1993, latest revision August 1996.
   !!
   !! To avoid permuting the solution vectors for each LU solve, the matrix `a` is
   !! permuted
   !! on return (all the column indices are changed), and so is the U matrix. To permute
   !! the
   !! matrix back to its original state, use `ja(k) = iperm(ja(k))` for `k = ia(1),
   !! ia(n+1)-1`.
   !! Columns `i` and `j` are permuted at step `i` when `abs(a(i,j))*permtol >
   !! abs(a(i,i))`.

      integer, intent(in) :: n
         !! Dimension of the matrix.
      real(dp), intent(in) :: a(*)
         !! Values of the matrix, in CSR format.
      integer, intent(inout) :: ja(*)
         !! Column indices of the matrix. **The columns are permuted on return.**
      integer, intent(in) :: ia(n + 1)
         !! Row pointers of the matrix.
      integer, intent(in) :: lfil
         !! Fill-in parameter: each row of L and each row of U will have a maximum of
         !! `lfil`
         !! elements. Must be `>= 0`.
      real(dp), intent(in) :: droptol
         !! Threshold for dropping small terms in the factorization (see [[ilut]]).
      real(dp), intent(in) :: permtol
         !! Tolerance ratio used to determine whether or not to permute two columns. `0`
         !! means never permute; good values are 0.1 to 0.01.
      integer, intent(in) :: mbloc
         !! Permuting can be done only within the diagonal blocks of size `mbloc`; useful
         !! for
         !! PDE problems with several degrees of freedom. Take `mbloc = n` if the feature
         !! is
         !! not wanted.
      real(dp), intent(inout) :: alu(*)
         !! Values of the L and U factors, in MSR format (see [[ilut]]).
      integer, intent(inout) :: jlu(*)
         !! Indices of the L and U factors, in MSR format.
      integer, intent(inout) :: ju(n)
         !! Pointer to the beginning of each row of U in `alu` and `jlu`.
      integer, intent(in) :: iwk
         !! Length of the arrays `alu` and `jlu`. If they are not big enough to store the
         !! factorization, the routine stops with an error.
      real(dp), intent(inout) :: w(n)
         !! Real work array.
      integer, intent(inout) :: jw(2*n)
         !! Integer work array.
      integer, intent(inout) :: iperm(2*n)
         !! Permutation arrays: `iperm(1:n)` are the old numbers of the unknowns, and
         !! `iperm(n+1:2*n)` the reverse permutation, i.e., the new unknowns.
      integer, intent(out) :: ierr
         !! Error flag:
         !!
         !! - `0`: successful return.
         !! - `-1`: the input matrix may be wrong (the elimination generated a row of L
         !!   or U
         !!   whose length is greater than `n`).
         !! - `-2`: the matrix L overflows the array `alu`.
         !! - `-3`: the matrix U overflows the array `alu`.
         !! - `-4`: illegal value of `lfil`.
         !! - `-5`: zero row encountered.

      integer :: k, i, j, jrow, ju0, ii, j1, j2, jpos, nlen, imax, lenu, lenl, jj, icut
      real(dp) :: s, tmp, tnorm, xmax, xmax0, fact, t

      if (lfil < 0) then
         ierr = -4
         return
      end if

      ! `ju0` points to the next element to be added to alu, jlu.
      ju0 = n + 2
      jlu(1) = ju0

      ! Integer double pointer array.
      do j = 1, n
         jw(n + j) = 0
         iperm(j) = j
         iperm(n + j) = j
      end do

      ! Main loop.
      do ii = 1, n
         j1 = ia(ii)
         j2 = ia(ii + 1) - 1
         tnorm = zero
         do k = j1, j2
            tnorm = tnorm + abs(a(k))
         end do
         if (tnorm == zero) then
            ierr = -5
            return
         end if
         tnorm = tnorm/(j2 - j1 + 1)

         ! Unpack the L and U parts of the row of `a` in the arrays `w` and `jw`.
         lenu = 1
         lenl = 0
         jw(ii) = ii
         w(ii) = zero
         jw(n + ii) = ii

         do j = j1, j2
            k = iperm(n + ja(j))
            t = a(j)
            if (k < ii) then
               lenl = lenl + 1
               jw(lenl) = k
               w(lenl) = t
               jw(n + k) = lenl
            else if (k == ii) then
               w(ii) = t
            else
               lenu = lenu + 1
               jpos = ii + lenu - 1
               jw(jpos) = k
               w(jpos) = t
               jw(n + k) = jpos
            end if
         end do
         jj = 0
         nlen = 0

         ! Eliminate previous rows.
         elim: do
            jj = jj + 1
            if (jj > lenl) exit elim

            ! To eliminate in the correct order, select the smallest column index among
            ! jw(k), k = jj+1, ..., lenl.
            jrow = jw(jj)
            k = jj
            do j = jj + 1, lenl
               if (jw(j) < jrow) then
                  jrow = jw(j)
                  k = j
               end if
            end do

            if (k /= jj) then
               ! Exchange in jw.
               j = jw(jj)
               jw(jj) = jw(k)
               jw(k) = j
               ! Exchange in the indicator array.
               jw(n + jrow) = jj
               jw(n + j) = k
               ! Exchange in w.
               s = w(jj)
               w(jj) = w(k)
               w(k) = s
            end if

            ! Zero out the element in the row by resetting the indicator to zero.
            jw(n + jrow) = 0

            ! Multiplier for the row to be eliminated; drop the term if small.
            fact = w(jj)*alu(jrow)
            if (abs(fact) <= droptol) cycle elim

            ! Combine the current row and row `jrow`.
            do k = ju(jrow), jlu(jrow + 1) - 1
               s = fact*alu(k)
               ! New column number.
               j = iperm(n + jlu(k))
               jpos = jw(n + j)
               if (j >= ii) then
                  ! Upper part.
                  if (jpos == 0) then
                     ! Fill-in element.
                     lenu = lenu + 1
                     i = ii + lenu - 1
                     if (lenu > n) then
                        ierr = -1
                        return
                     end if
                     jw(i) = j
                     jw(n + j) = i
                     w(i) = -s
                  else
                     w(jpos) = w(jpos) - s
                  end if
               else
                  ! Lower part.
                  if (jpos == 0) then
                     ! Fill-in element.
                     lenl = lenl + 1
                     if (lenl > n) then
                        ierr = -1
                        return
                     end if
                     jw(lenl) = j
                     jw(n + j) = lenl
                     w(lenl) = -s
                  else
                     w(jpos) = w(jpos) - s
                  end if
               end if
            end do

            ! Store this pivot element, from left to right: no danger of overlap with the
            ! working elements in L (pivots).
            nlen = nlen + 1
            w(nlen) = fact
            jw(nlen) = jrow
         end do elim

         ! Reset the indicator to zero (U part).
         do k = 1, lenu
            jw(n + jw(ii + k - 1)) = 0
         end do

         ! Update the L matrix, sorting by quick-split.
         lenl = nlen
         nlen = min(lenl, lfil)
         call qsplit(w, jw, lenl, nlen)

         ! Store the L part, in original coordinates.
         do k = 1, nlen
            if (ju0 > iwk) then
               ierr = -2
               return
            end if
            alu(ju0) = w(k)
            jlu(ju0) = iperm(jw(k))
            ju0 = ju0 + 1
         end do

         ! Pointer to the beginning of row ii of U.
         ju(ii) = ju0

         ! Update the U matrix: first apply the dropping strategy.
         nlen = 0
         do k = 1, lenu - 1
            if (abs(w(ii + k)) > droptol*tnorm) then
               nlen = nlen + 1
               w(ii + nlen) = w(ii + k)
               jw(ii + nlen) = jw(ii + k)
            end if
         end do
         lenu = nlen + 1
         nlen = min(lenu, lfil)
         if (lenu > 1) call qsplit(w(ii + 1), jw(ii + 1), lenu - 1, nlen)

         ! Determine the next pivot.
         imax = ii
         xmax = abs(w(imax))
         xmax0 = xmax
         icut = ii - 1 + mbloc - mod(ii - 1, mbloc)
         do k = ii + 1, ii + nlen - 1
            t = abs(w(k))
            if (t > xmax .and. t*permtol > xmax0 .and. jw(k) <= icut) then
               imax = k
               xmax = t
            end if
         end do

         ! Exchange the w's.
         tmp = w(ii)
         w(ii) = w(imax)
         w(imax) = tmp

         ! Update iperm and the reverse iperm.
         j = jw(imax)
         i = iperm(ii)
         iperm(ii) = iperm(j)
         iperm(j) = i
         iperm(n + iperm(ii)) = ii
         iperm(n + iperm(j)) = j

         if (nlen + ju0 > iwk) then
            ierr = -3
            return
         end if

         ! Copy the U part, in original coordinates.
         do k = ii + 1, ii + nlen - 1
            jlu(ju0) = iperm(jw(k))
            alu(ju0) = w(k)
            ju0 = ju0 + 1
         end do

         ! Store the inverse of the diagonal element of U.
         if (w(ii) == zero) w(ii) = (1.0e-4_dp + droptol)*tnorm
         alu(ii) = one/w(ii)

         ! Pointer to the beginning of the next row of U.
         jlu(ii + 1) = ju0
      end do

      ! Permute all the column indices of LU...
      do k = jlu(1), jlu(n + 1) - 1
         jlu(k) = iperm(n + jlu(k))
      end do

      ! ...and of `a`.
      do k = ia(1), ia(n + 1) - 1
         ja(k) = iperm(n + ja(k))
      end do

      ierr = 0

   end subroutine ilutp

   subroutine qsplit(a, ind, n, ncut)
   !! Quick-sort split of a real array.
   !!
   !! On return, `a` is permuted such that `abs(a(i)) >= abs(a(ncut))` for `i < ncut` and
   !! `abs(a(i)) <= abs(a(ncut))` for `i > ncut`. The array `ind` is permuted in the same
   !! way. Nothing is done if `ncut` is not in `1:n`.

      integer, intent(in) :: n
         !! Length of the arrays.
      real(dp), intent(inout) :: a(n)
         !! Array to split.
      integer, intent(inout) :: ind(n)
         !! Integer array permuted like `a`.
      integer, intent(in) :: ncut
         !! Position of the split.

      real(dp) :: tmp, abskey
      integer :: itmp, first, last, mid, j

      first = 1
      last = n
      if (ncut < first .or. ncut > last) return

      do
         mid = first
         abskey = abs(a(mid))
         do j = first + 1, last
            if (abs(a(j)) > abskey) then
               mid = mid + 1
               ! Interchange.
               tmp = a(mid)
               itmp = ind(mid)
               a(mid) = a(j)
               ind(mid) = ind(j)
               a(j) = tmp
               ind(j) = itmp
            end if
         end do

         ! Interchange.
         tmp = a(mid)
         a(mid) = a(first)
         a(first) = tmp

         itmp = ind(mid)
         ind(mid) = ind(first)
         ind(first) = itmp

         if (mid == ncut) return
         if (mid > ncut) then
            last = mid - 1
         else
            first = mid + 1
         end if
      end do

   end subroutine qsplit

   subroutine lusol(n, y, x, alu, jlu, ju)
   !! Solves the system \((LU) x = y\), given an incomplete LU decomposition stored in
   !! modified sparse row format (see [[ilut]]).
   !!
   !! The routine can be called in place (`y` and `x` the same array), but then the
   !! arguments do not comply with the standard.

      integer, intent(in) :: n
         !! Dimension of the system.
      real(dp), intent(in) :: y(n)
         !! Right-hand side.
      real(dp), intent(out) :: x(n)
         !! Solution.
      real(dp), intent(in) :: alu(*)
         !! Values of the L and U factors, as provided by [[ilut]] or [[ilutp]].
      integer, intent(in) :: jlu(*)
         !! Indices of the L and U factors.
      integer, intent(in) :: ju(*)
         !! Pointer to the beginning of each row of U.

      integer :: i, k

      ! Forward solve.
      do i = 1, n
         x(i) = y(i)
         do k = jlu(i), ju(i) - 1
            x(i) = x(i) - alu(k)*x(jlu(k))
         end do
      end do

      ! Backward solve.
      do i = n, 1, -1
         do k = ju(i), jlu(i + 1) - 1
            x(i) = x(i) - alu(k)*x(jlu(k))
         end do
         x(i) = alu(i)*x(i)
      end do

   end subroutine lusol

   subroutine bfs(n, ja, ia, nfirst, iperm, mask, maskval, riord, levels, nlev)
   !! Finds the level structure (breadth-first search, or Cuthill-McKee ordering) of a
   !! sparse matrix. A set of nodes can be given as the initial level, instead of a single
   !! node.
   !!
   !! On return, `riord` is the reverse permutation array (see [[rversp]]): it holds the
   !! labels of the nodes of all the levels found, from the first to the last.

      integer, intent(in) :: n
         !! Number of nodes in the graph.
      integer, intent(in) :: ja(*)
         !! Column indices of the pattern of the matrix, in CSR format.
      integer, intent(in) :: ia(*)
         !! Row pointers of the pattern of the matrix.
      integer, intent(in) :: nfirst
         !! Number of nodes in the first level, given in `riord`.
      integer, intent(in) :: iperm(n)
         !! Order in which to traverse the graph, to generate all the connected
         !! components.
         !! If `iperm(1) = 0`, the nodes are traversed in the order `1, 2, ..., n`.
      integer, intent(inout) :: mask(n)
         !! Indicates whether a node is considered in the graph: node `i` is considered
         !! only
         !! when `mask(i) = maskval`. Used also as a marker of the visited nodes; restored
         !! on return. To consider all the nodes, take `mask(1:n) = maskval`.
      integer, intent(in) :: maskval
         !! Value of the mask for the nodes to consider (`maskval > 0`).
      integer, intent(inout) :: riord(*)
         !! On entry, the labels of the `nfirst` nodes of the first level. On return, the
         !! labels of the nodes of all the levels.
      integer, intent(out) :: levels(*)
         !! Pointers to the level structure: if `lev` is a level number, the nodes of that
         !! level are `riord(k)`, with `levels(lev) <= k < levels(lev + 1)`.
      integer, intent(out) :: nlev
         !! Number of levels found.

      integer :: j, ii, nod, istart, iend
      logical :: permut, found

      permut = (iperm(1) /= 0)

      nlev = 0
      istart = 0  ! previous end
      ii = 0
      iend = nfirst  ! current end

      ! Initialize the masks to zero, except for the nodes of the first level.
      do j = 1, nfirst
         mask(riord(j)) = 0
      end do

      do
         nlev = nlev + 1
         levels(nlev) = istart + 1
         call add_lvst(istart, iend, riord, ja, ia, mask, maskval)
         if (istart < iend) cycle

         ! The component is complete: look for a node to start a new level.
         found = .false.
         do while (ii < n)
            ii = ii + 1
            nod = ii
            if (permut) nod = iperm(nod)
            if (mask(nod) == maskval) then
               istart = iend
               iend = iend + 1
               riord(iend) = nod
               mask(nod) = 0
               found = .true.
               exit
            end if
         end do
         if (.not. found) exit
      end do

      levels(nlev + 1) = iend + 1
      do j = 1, iend
         mask(riord(j)) = maskval
      end do

   end subroutine bfs

   subroutine add_lvst(istart, iend, riord, ja, ia, mask, maskval)
   !! Adds one level set to the previous sets: spans all the nodes of the previous level.
   !! Used by [[bfs]].

      integer, intent(inout) :: istart
         !! Position in `riord` of the end of the level before the previous one. On
         !! return,
         !! the previous value of `iend`.
      integer, intent(inout) :: iend
         !! Position in `riord` of the end of the previous level. On return, the end of
         !! the
         !! new one.
      integer, intent(inout) :: riord(*)
         !! Labels of the nodes of the levels.
      integer, intent(in) :: ja(*)
         !! Column indices of the pattern of the matrix.
      integer, intent(in) :: ia(*)
         !! Row pointers of the pattern of the matrix.
      integer, intent(inout) :: mask(*)
         !! Mask of the nodes: the nodes found are set to zero.
      integer, intent(in) :: maskval
         !! Value of the mask for the nodes to consider.

      integer :: nod, ir, i, j, k

      nod = iend
      do ir = istart + 1, iend
         i = riord(ir)
         do k = ia(i), ia(i + 1) - 1
            j = ja(k)
            if (mask(j) == maskval) then
               nod = nod + 1
               mask(j) = 0
               riord(nod) = j
            end if
         end do
      end do
      istart = iend
      iend = nod

   end subroutine add_lvst

   subroutine rversp(n, riord)
   !! Reverses in place a permutation array, e.g., to obtain the reverse Cuthill-McKee
   !! ordering.

      integer, intent(in) :: n
         !! Length of the array.
      integer, intent(inout) :: riord(n)
         !! Permutation array.

      integer :: j, k

      do j = 1, n/2
         k = riord(j)
         riord(j) = riord(n - j + 1)
         riord(n - j + 1) = k
      end do

   end subroutine rversp

   subroutine atob(n, a, ja, ia, b, jb, ib)
   !! Copies a matrix in compressed sparse row format, `a, ja, ia`, into `b, jb, ib`.

      integer, intent(in) :: n
         !! Dimension of the matrix.
      real(dp), intent(in) :: a(*)
         !! Values of the matrix.
      integer, intent(in) :: ja(*)
         !! Column indices of the matrix.
      integer, intent(in) :: ia(n + 1)
         !! Row pointers of the matrix.
      real(dp), intent(out) :: b(*)
         !! Values of the copy.
      integer, intent(out) :: jb(*)
         !! Column indices of the copy.
      integer, intent(out) :: ib(n + 1)
         !! Row pointers of the copy.

      integer :: i

      do i = 1, ia(n + 1) - 1
         b(i) = a(i)
         jb(i) = ja(i)
      end do
      do i = 1, n + 1
         ib(i) = ia(i)
      end do

   end subroutine atob

end module daskr_sparskit
