module daskr_ilupre
!! # Preconditioner Routines for Sparse Problems
!!
!! This module provides a general-purpose sparse incomplete LU (ILU) preconditioner for use
!! with the [[daskr]] solver, with the Krylov linear system method.
!!
!! When using [[daskr]] to solve a problem \(G(t,y,\dot{y}) = 0\), whose Jacobian
!! \( J = \partial G/ \partial y + c_J \partial G/ \partial \dot{y} \), where \(c_J\) is a
!! scalar, is a general sparse matrix, the type [[ilu_preconditioner]] can be used to
!! generate an approximation to \(J\) as the preconditioner and to solve the resulting
!! sparse linear system, in conjunction with the Krylov method option.
!!
!! Internally, the incomplete LU factorization is achieved via one of two routines — [[ilut]]
!! or [[ilutp]] — from the SPARSKIT library. The routine [[ilut]] performs an ILU factorization
!! of a sparse matrix using a dual thresholding technique based on a drop tolerance (`tolilut`)
!! and a level of fill-in parameter (`lfililut`). The parameter `lfililut` controls the
!! amount of fill-in allowed in the factorization (limited to a maximum of `2*lfililut*neq`,
!! but normally much less). Increasing `lfililut` will generally make the ILU factorization
!! more accurate. The parameter `tolilut` also controls the accuracy of the ILU factorization
!! via a drop tolerance based on element size. Decreasing `tolilut` will increase the amount
!! of fill-in and make for a more accurate factorization. The routine [[ilutp]] is a variant
!! of [[ilut]] that in addition performs pivoting based on a tolerance ratio `permtol`.
!! The two parameters `tolilut` and `lfil` give the user a great deal of flexibility.
!! One can use `tolilut = 0` to get a strategy based on keeping the largest elements in
!! each row of \(L\) and \(U\). Taking `tolilut /= 0` but `lfil = neq` will give the
!! usual threshold strategy (however, fill-in is then unpredictable).
!!
!! An important aspect of using incomplete factorization techniques is that of reordering
!! the rows and columns in the Jacobian matrix \(J\) before performing the ILU. In this
!! package, this is accomplished via the option `reorder`, which when true performs
!! a reverse Cuthill-McKee (RCM) reordering before performing the ILU factorization. Based
!! on the limited amount of testing done so far, RCM seems the best overall choice. It is
!! possible to include a different reordering technique if desired.
!!
!! ## Usage
!!
!! A program holds an [[ilu_preconditioner]] (for example, in the data behind the `data`
!! pointer of the callbacks) and:
!!
!! * fills an [[ilu_options]] and calls `init(neq, options, ierr)` once, before the
!!   integration;
!! * calls `setup(res, data, neq, t, y, ydot, savr, rwt, h, cj, ierr)` from its `psetup`
!!   callback, passing the `res` and `data` of the problem and the arguments of `psetup`;
!! * calls `solve(b, rwt, ierr)` from its `psolve` callback; `rwt` is the weight array
!!   that `psolve` receives (it is used only if `scale_columns` is set).
!!
!! The object owns its work arrays, so that several objects can be used at the same time,
!! also in different threads. The number of calls of `res` made by `setup` is accumulated
!! in the component `nre`.
!!
!! ## Example
!!
!! The program [[example_heat_ilu]] demonstrates the use of this preconditioner.

   use iso_c_binding, only: c_ptr
   use daskr_kinds, only: dp, i8, zero, one
   use daskr_problem, only: res_t
   implicit none
   private

   public :: ILU_METHOD_ILUT, ILU_METHOD_ILUTP
   public :: ilu_options, ilu_preconditioner

   integer, parameter :: ILU_METHOD_ILUT = 1
      !! Incomplete factorization by [[ilut]].
   integer, parameter :: ILU_METHOD_ILUTP = 2
      !! Incomplete factorization by [[ilutp]] (with pivoting).

   type :: ilu_options
   !! Options of [[ilu_preconditioner]].
      integer :: ml = 0
         !! Lower bandwidth used in calculating \(J\), `> 0`.
      integer :: mu = 0
         !! Upper bandwidth used in calculating \(J\), `> 0`.
      integer :: lenpfac = 0
         !! Average number of nonzeros in a row of \(J\), `>= 2`; the maximum number of
         !! nonzeros is `lenpfac*neq`.
      integer :: lenplufac = 0
         !! Average amount of fill-in per row in the factored \(J\), `>= 2`; the maximum
         !! number of nonzeros in the factored \(J\) is `lenpfac*neq + lenplufac*neq`.
      integer :: method = ILU_METHOD_ILUT
         !! `ILU_METHOD_ILUT` or `ILU_METHOD_ILUTP`.
      integer :: lfil = 0
         !! Fill-in parameter of [[ilut]] and [[ilutp]], `>= 0`: the largest `lfil`
         !! elements per row of the L and U factors are kept, in addition to the original
         !! nonzero elements.
      logical :: reorder = .false.
         !! Reverse Cuthill-McKee reordering of \(J\) before the factorization.
      logical :: row_norm = .false.
         !! Row norms as scalings of the preconditioner system.
      integer :: norm_type = 0
         !! Type of row norm scaling: `0` max-norm, `1` 1-norm, `2` 2-norm.
      logical :: scale_columns = .false.
         !! Scaling of the columns of \(J\) by the inverses of the weights.
      real(dp) :: tolilut = 0
         !! Drop tolerance of [[ilut]] and [[ilutp]], `>= 0`; good values range from 0.001
         !! to 0.01.
      real(dp) :: permtol = 0
         !! Tolerance ratio for the column pivoting of [[ilutp]], `>= 0`; good values are
         !! from 0.1 to 0.01.
   end type ilu_options

   type :: ilu_preconditioner
   !! Incomplete LU factorization of a finite-difference sparse approximation of the
   !! iteration matrix. It owns all its data.
   !!
   !! Error flags `ierr` of `setup`: `0` success; `> 0` recoverable failure (DASKR tries a
   !! smaller step): row `ierr` of \(J\) is zero (with `row_norm`), or the absolute
   !! value of the flag of [[ilut]] or [[ilutp]] (a zero pivot, or `1`, `4`, `5` for the
   !! negative flags `-1`, `-4`, `-5`, whose meaning is described there); `-1` more than
   !! `lenpfac*neq` nonzeros in \(J\) (increase `lenpfac`); `-2`, `-3` more storage needed
   !! in the factorization (increase `lenplufac`, or decrease `lfil`); the nonzero `ierr`
   !! set by `res`, as it is; `-99` the object is not initialized or `neq` differs from
   !! the size given to `init`.
      private
      integer :: neq = 0
      type(ilu_options) :: opts
      integer :: nnzmx = 0
      integer :: lenplumx = 0
      real(dp), allocatable :: jac(:)
         !! Nonzeros of the Jacobian in compressed sparse row format, `(nnzmx)`. Its first
         !! `2*neq` elements are also the saved values of `y` and `ydot` while the
         !! Jacobian is computed.
      integer, allocatable :: jac_ja(:)
         !! Column indices of `jac`, `(nnzmx)`.
      integer, allocatable :: jac_ia(:)
         !! Pointers to the rows of `jac`, `(neq + 1)`.
      real(dp), allocatable :: rownrms(:)
         !! Row normalization factors, `(neq)` with `row_norm`, else empty.
      real(dp), allocatable :: plu(:)
         !! Nonzeros of the ILU factors, `(lenplumx)`. While the Jacobian is computed, the
         !! values in coordinate format.
      integer, allocatable :: jlu(:)
         !! Indices of the ILU factors, `(lenplumx)`. While the Jacobian is computed, the
         !! column indices in coordinate format; during the reordering, its elements
         !! `nnzmx + 1 : nnzmx + 2*neq` are the work arrays of [[bfs]].
      integer, allocatable :: ju(:)
         !! Pointers to the rows of U in `plu` and `jlu`, `(lenplumx)`. While the Jacobian
         !! is computed, the row indices in coordinate format.
      integer, allocatable :: perm(:)
         !! Permutation of the reordering, `(neq)` with `reorder`, else empty.
      integer, allocatable :: qperm(:)
         !! Inverse of `perm`, `(neq)` with `reorder`, else empty.
      real(dp), allocatable :: rwk1(:)
         !! Real work array of the factorization, `(neq)`.
      integer, allocatable :: iwk1(:)
         !! Integer work array of the factorization, `(2*neq)`.
      integer, allocatable :: iperm(:)
         !! Column permutation of [[ilutp]], `(2*neq)` with `ILUTP`, else empty.
      real(dp), allocatable :: yw(:)
      real(dp), allocatable :: ydw(:)
      real(dp), allocatable :: wk(:)
      integer, public :: nre = 0
         !! Number of calls of `res` made by `setup`, accumulated.
      logical, private :: factored = .false.
         !! `setup` succeeded since `init`: `solve` can be called.
   contains
      procedure :: init => ilu_preconditioner_init
      procedure :: setup => ilu_preconditioner_setup
      procedure :: solve => ilu_preconditioner_solve
   end type ilu_preconditioner

contains

   pure subroutine ilu_factorize(neq, nnzmx, jac, ja, ia, ju, plu, jlu, rwk1, iwk1, &
                                 lenplumx, tolilut, lfililut, permtol, premeth, iperm, &
                                 ierr)
   !! This subroutine computes the incomplete LU decomposition of the Jacobian matrix and
   !! returns it in any given storage format.
   !!
   !! In DASKR: `JILU`.

      use daskr_sparskit, only: ilut, ilutp

      integer, intent(in) :: neq
         !! Problem size.
      integer, intent(in) :: nnzmx
         !! Maximum number of nonzeros in Jacobian.
      real(dp), intent(in) :: jac(nnzmx)
         !! Nonzero Jacobian elements.
      integer, intent(inout) :: ja(nnzmx)
         !! Column indices of nonzero Jacobian elements.
      integer, intent(in) :: ia(neq + 1)
         !! Pointers to beginning of each row in `jac` and `ja`.
      integer, intent(out) :: ju(neq)
         !! Pointer to beginning of each row of U in matrix `plu` and `jlu`.
      real(dp), intent(inout) :: rwk1(neq)
         !! Real work space.
      integer, intent(inout) :: iwk1(2*neq)
         !! Integer work space.
      integer, intent(in) :: lenplumx
         !! Length of `plu` and `jlu` arrays.
      integer, intent(out) :: jlu(lenplumx)
         !! Sizes and array indices for elements of ILU.
      real(dp), intent(out) :: plu(lenplumx)
         !! Matrix elements of ILU.
      real(dp), intent(in) :: tolilut
         !! Tolerance for ILU decomposition.
      integer, intent(in) :: lfililut
         !! Fill-in parameter: the largest `lfililut` elements per row of the L and U
         !! factors are kept, in addition to the original nonzeros.
      real(dp), intent(in) :: permtol
         !! Tolerance for permutation.
      character(len=8), intent(in) :: premeth
         !! Preconditioner method.
      integer, intent(inout) :: iperm(*)
         !! Integer work space, `(2*neq)`; used only by `ILUTP`.
      integer, intent(out) :: ierr
         !! Error flag of [[ilut]] or [[ilutp]] (0 means success, else failure); see
         !! those procedures for the meaning of the values.

      ierr = 0

      if (premeth == 'ILUT') then
         call ilut(neq, jac, ja, ia, lfililut, tolilut, plu, jlu, ju, lenplumx, &
                   rwk1, iwk1, ierr)
      else if (premeth == 'ILUTP') then
         call ilutp(neq, jac, ja, ia, lfililut, tolilut, permtol, neq, plu, jlu, ju, &
                    lenplumx, rwk1, iwk1, iperm, ierr)
      end if

   end subroutine ilu_factorize

   pure subroutine ilu_reorder(neq, nnzmx, jac, ja, ia, awk, jwk, iwk, perm, qperm, &
                               levels, mask)
   !! This subroutine reorders the Jacobian matrix.
   !!
   !! In DASKR: `JREORD`.

      use daskr_sparskit, only: atob, bfs, rversp, dperm

      integer, intent(in) :: neq
         !! Problem size.
      integer, intent(in) :: nnzmx
         !! Maximum number of nonzeroes in Jacobian.
      real(dp), intent(inout) :: jac(nnzmx)
         !! Nonzero Jacobian elements.
      integer, intent(inout) :: ja(nnzmx)
         !! Column indices of nonzero Jacobian elements.
      integer, intent(inout) :: ia(neq + 1)
         !! Indices of 1st nonzero element in each row.
      real(dp), intent(inout) :: awk(nnzmx)
         !! Work array.
      integer, intent(inout) :: jwk(nnzmx)
         !! Work array.
      integer, intent(inout) :: iwk(neq + 1)
         !! Work array.
      integer, intent(inout) :: perm(neq)
         !! Array containing the permutation used in reordering the rows and columns of
         !! the Jacobian matrix.
      integer, intent(inout) :: qperm(neq)
         !! Integer array holding the inverse of the permutation in array `perm`.
      integer, intent(inout) :: levels(neq)
         !! Work array used by the [[bfs]] reordering subroutine.
      integer, intent(inout) :: mask(neq)
         !! Work array used by the [[bfs]] reordering subroutine.

      integer :: i, nfirst, nlev, maskval

      ! Copy JAC, JA, and IA to AWK, JWK, and IWK.
      call atob(neq, jac, ja, ia, awk, jwk, iwk)

      ! Perform a Cuthill-McKee reordering of the Jacobian.
      nfirst = 1
      perm(1) = 0
      mask = 1
      maskval = 1
      qperm(1) = 1
      call bfs(neq, jwk, iwk, nfirst, perm, mask, maskval, qperm, levels, nlev)

      ! Reverse the permutation to obtain the reverse Cuthill-McKee reordering.
      call rversp(neq, qperm)

      ! Calculate the inverse of QPERM and put it in PERM.
      do i = 1, neq
         perm(qperm(i)) = i
      end do

      ! Permute rows and columns of Jacobian using PERM.
      call dperm(neq, awk, jwk, iwk, jac, ja, ia, perm, perm, 1)

   end subroutine ilu_reorder

   pure subroutine ilu_perturb(j, neq, mband, h, cj, rewt, y, ydot, ysave, ydsave)
   !! Saves and perturbs the components `j, j + mband, ...` of `y` and `ydot` (the saved
   !! values are in the positions of the components).
      integer, intent(in) :: j
      integer, intent(in) :: neq
      integer, intent(in) :: mband
      real(dp), intent(in) :: h
      real(dp), intent(in) :: cj
      real(dp), intent(in) :: rewt(*)
      real(dp), intent(inout) :: y(*)
      real(dp), intent(inout) :: ydot(*)
      real(dp), intent(inout) :: ysave(*)
      real(dp), intent(inout) :: ydsave(*)

      real(dp) :: del, sqrt_uround
      integer :: jj

      sqrt_uround = sqrt(epsilon(one))
      do jj = j, neq, mband
         ysave(jj) = y(jj)
         ydsave(jj) = ydot(jj)
         del = sqrt_uround*max(abs(y(jj)), abs(h*ydot(jj)), abs(1/rewt(jj)))
         del = sign(del, h*ydot(jj))
         del = (y(jj) + del) - y(jj)
         y(jj) = y(jj) + del
         ydot(jj) = ydot(jj) + cj*del
      end do

   end subroutine ilu_perturb

   pure subroutine ilu_collect( &
      j, neq, ml, mu, h, rewt, r1, r0, y, ydot, ysave, ydsave, nnzmx, rcoo, jcoo, icoo, &
      nnz, overflow)
   !! Restores the components of `y` and `ydot` perturbed by `ilu_perturb` and appends
   !! the nonzero difference quotients to the coordinate format. `overflow` is `.true.` if
   !! more than `nnzmx` nonzeros are found.
      integer, intent(in) :: j
      integer, intent(in) :: neq
      integer, intent(in) :: ml
      integer, intent(in) :: mu
      real(dp), intent(in) :: h
      real(dp), intent(in) :: rewt(*)
      real(dp), intent(in) :: r1(*)
      real(dp), intent(in) :: r0(*)
      real(dp), intent(inout) :: y(*)
      real(dp), intent(inout) :: ydot(*)
      real(dp), intent(in) :: ysave(*)
      real(dp), intent(in) :: ydsave(*)
      integer, intent(in) :: nnzmx
      real(dp), intent(inout) :: rcoo(*)
      integer, intent(inout) :: jcoo(*)
      integer, intent(inout) :: icoo(*)
      integer, intent(inout) :: nnz
      logical, intent(out) :: overflow

      real(dp) :: del, delinv, jacelem, sqrt_uround
      integer :: i, i1, i2, jj, mband

      overflow = .false.
      mband = ml + mu + 1
      sqrt_uround = sqrt(epsilon(one))
      do jj = j, neq, mband
         y(jj) = ysave(jj)
         ydot(jj) = ydsave(jj)
         del = sqrt_uround*max(abs(y(jj)), abs(h*ydot(jj)), abs(1/rewt(jj)))
         del = sign(del, h*ydot(jj))
         del = (y(jj) + del) - y(jj)
         delinv = 1/del
         i1 = max(1, (jj - mu))
         i2 = min(neq, (jj + ml))
         do i = i1, i2
            ! Calculate possibly nonzero Jacobian elements for this variable,
            ! and store nonzero elements in coordinate format.
            jacelem = (r1(i) - r0(i))*delinv
            if (jacelem /= zero) then
               if (nnz > nnzmx) then
                  overflow = .true.
                  return
               end if
               rcoo(nnz) = jacelem
               jcoo(nnz) = jj
               icoo(nnz) = i
               nnz = nnz + 1
            end if
         end do
      end do

   end subroutine ilu_collect

   pure subroutine ilu_finish(self, rewt, ierr, stop_res)
   !! From the Jacobian in compressed sparse row format (`jac`, `jac_ja`, `jac_ia`):
   !! scaling of the columns and rows, reordering, and incomplete LU factorization.
   !! `ierr` is the flag of the last step; `stop_res` is `.true.` if more storage is
   !! needed (`ierr = -2, -3`).
      use daskr_sparskit, only: amudia, roscal

      class(ilu_preconditioner), intent(inout) :: self
      real(dp), intent(in) :: rewt(*)
      integer, intent(inout) :: ierr
      logical, intent(out) :: stop_res

      character(len=8), parameter :: pmeth(2) = [character(len=8) :: 'ILUT', 'ILUTP']
      integer :: i, neq, nnzmx
      real(dp) :: sqrtn

      stop_res = .false.
      neq = self%neq
      nnzmx = self%nnzmx

      associate (o => self%opts)

         ! Multiply Jacobian columns by inverse of scaling vector REWT.
         ! In PSOLILU, the WGHT array equals REWT/SQRT(NEQ), so we must be consistent
         ! here.
         if (o%scale_columns) then
            sqrtn = sqrt(real(neq))
            do i = 1, neq
               self%wk(i) = sqrtn/rewt(i)
            end do
            call amudia(neq, self%jac, self%jac_ja, self%jac_ia, self%wk)
         end if

         ! Normalize Jacobian rows, if desired.
         if (o%row_norm) then
            call roscal(neq, o%norm_type, self%jac, self%jac_ia, self%rownrms, ierr)
            if (ierr /= 0) return
         end if

         ! Reorder Jacobian rows and columns, if desired. `plu`, `jlu` and `ju` are work
         ! arrays here.
         if (o%reorder) then
            call ilu_reorder(neq, nnzmx, self%jac, self%jac_ja, self%jac_ia, self%plu, &
                             self%jlu, self%ju, self%perm, self%qperm, &
                             self%jlu(nnzmx + 1:nnzmx + neq), &
                             self%jlu(nnzmx + neq + 1:nnzmx + 2*neq))
         end if

         ! Compute ILU decomposition.
         call ilu_factorize(neq, nnzmx, self%jac, self%jac_ja, self%jac_ia, self%ju, &
                            self%plu, self%jlu, self%rwk1, self%iwk1, self%lenplumx, &
                            o%tolilut, o%lfil, o%permtol, pmeth(o%method), self%iperm, &
                            ierr)
         stop_res = (ierr == -2) .or. (ierr == -3)

      end associate

   end subroutine ilu_finish

   pure subroutine ilu_apply(self, b, wght)
   !! Solution of the preconditioner system, in place.
      use daskr_sparskit, only: lusol, dvperm

      class(ilu_preconditioner), intent(inout) :: self
      real(dp), intent(inout) :: b(*)
      real(dp), intent(in) :: wght(*)

      integer :: i, neq

      neq = self%neq
      associate (o => self%opts)

         ! Scale c by multiplying by row-normalization factors, if used.
         if (o%row_norm) then
            do i = 1, neq
               b(i) = b(i)*self%rownrms(i)
            end do
         end if

         ! Solve P*x=b for a preconditioner stored as a sparse matrix in compressed
         ! sparse row format. If rows and columns of P were reordered (permuted),
         ! permute b, then use inverse permutation on x.
         if (o%reorder) call dvperm(neq, b, self%perm)
         call lusol(neq, b, self%wk, self%plu, self%jlu, self%ju)
         if (o%reorder) call dvperm(neq, self%wk, self%qperm)

         ! Unscale x by dividing by column scaling vector WGHT.
         if (o%scale_columns) then
            b(1:neq) = self%wk(1:neq)/wght(1:neq)
         else
            b(1:neq) = self%wk(1:neq)
         end if

      end associate

   end subroutine ilu_apply

   pure subroutine ilu_check(neq, o, ierr, nnzmx, lenplumx)
   !! Checks the options, and computes the lengths of the Jacobian (`nnzmx`) and of the
   !! factors (`lenplumx`); the other arrays have lengths that are `neq`, `2*neq` or
   !! `neq + 1` (see the components of [[ilu_preconditioner]]).
      integer, intent(in) :: neq
         !! Problem size.
      type(ilu_options), intent(in) :: o
         !! Options.
      integer, intent(out) :: ierr
         !! `0` success; else the error flag of `init` (`41` if a length is larger than
         !! `huge(0)`).
      integer, intent(out) :: nnzmx
         !! Maximum number of nonzeros of the Jacobian.
      integer, intent(out) :: lenplumx
         !! Maximum number of nonzeros of the factors.

      nnzmx = 0
      lenplumx = 0
      ierr = 0
      if (o%ml <= 0) then
         ierr = 1
      else if (o%mu <= 0) then
         ierr = 2
      else if (o%lenpfac <= 1) then
         ierr = 3
      else if (o%lenplufac <= 1) then
         ierr = 4
      else if (o%method /= ILU_METHOD_ILUT .and. o%method /= ILU_METHOD_ILUTP) then
         ierr = 5
      else if (o%lfil < 0) then
         ierr = 6
      else if (o%norm_type < 0 .or. o%norm_type > 2) then
         ierr = 9
      else if (o%tolilut < zero) then
         ierr = 21
      else if (o%method == ILU_METHOD_ILUTP .and. o%permtol < zero) then
         ierr = 22
      end if
      if (ierr /= 0) return

      ! The lengths, in 64 bits: they must not overflow.
      if (int(o%lenpfac, i8)*neq + int(o%lenplufac, i8)*neq > huge(0) &
          .or. 2_i8*neq + 1 > huge(0)) then
         ierr = 41
         return
      end if
      nnzmx = o%lenpfac*neq
      lenplumx = nnzmx + o%lenplufac*neq
   end subroutine ilu_check

   pure subroutine ilu_preconditioner_free(self)
   !! Deallocates the arrays that are allocated.
      type(ilu_preconditioner), intent(inout) :: self

      if (allocated(self%jac)) deallocate (self%jac)
      if (allocated(self%jac_ja)) deallocate (self%jac_ja)
      if (allocated(self%jac_ia)) deallocate (self%jac_ia)
      if (allocated(self%rownrms)) deallocate (self%rownrms)
      if (allocated(self%plu)) deallocate (self%plu)
      if (allocated(self%jlu)) deallocate (self%jlu)
      if (allocated(self%ju)) deallocate (self%ju)
      if (allocated(self%perm)) deallocate (self%perm)
      if (allocated(self%qperm)) deallocate (self%qperm)
      if (allocated(self%rwk1)) deallocate (self%rwk1)
      if (allocated(self%iwk1)) deallocate (self%iwk1)
      if (allocated(self%iperm)) deallocate (self%iperm)
      if (allocated(self%yw)) deallocate (self%yw)
      if (allocated(self%ydw)) deallocate (self%ydw)
      if (allocated(self%wk)) deallocate (self%wk)
   end subroutine ilu_preconditioner_free

   pure subroutine ilu_preconditioner_init(self, neq, options, ierr)
   !! Checks the options and allocates the storage. It can be called again to change them.
      class(ilu_preconditioner), intent(inout) :: self
      integer, intent(in) :: neq
         !! Problem size.
      type(ilu_options), intent(in) :: options
         !! Options.
      integer, intent(out) :: ierr
         !! `0` success; `1`, `2`, `3`, `4`, `5`, `6`, `9` illegal `ml`, `mu`, `lenpfac`,
         !! `lenplufac`, `method`, `lfil`, `norm_type`; `21` illegal `tolilut`; `22`
         !! illegal `permtol` (only for `ILUTP`); `40` illegal `neq` (`< 1`); `41` out of
         !! memory (or an array with more than `huge(0)` elements). The object is
         !! unusable after an error; after
         !! out of memory it holds no memory.

      integer :: nnzmx, lenplumx, nnorm, nperm, niperm

      self%neq = 0
      self%factored = .false.
      if (neq < 1) then
         ierr = 40
         return
      end if

      call ilu_check(neq, options, ierr, nnzmx, lenplumx)
      if (ierr /= 0) return

      self%neq = neq
      self%opts = options
      self%nre = 0
      self%nnzmx = nnzmx
      self%lenplumx = lenplumx
      nnorm = merge(neq, 0, options%row_norm)
      nperm = merge(neq, 0, options%reorder)
      niperm = merge(2*neq, 0, options%method == ILU_METHOD_ILUTP)
      call ilu_preconditioner_free(self)
      allocate (self%jac(nnzmx), self%jac_ja(nnzmx), self%jac_ia(neq + 1), &
                self%rownrms(nnorm), self%plu(lenplumx), self%jlu(lenplumx), &
                self%ju(lenplumx), self%perm(nperm), self%qperm(nperm), &
                self%rwk1(neq), self%iwk1(2*neq), self%iperm(niperm), self%yw(neq), &
                self%ydw(neq), self%wk(neq), stat=ierr)
      if (ierr /= 0) then
         ierr = 41
         self%neq = 0
         call ilu_preconditioner_free(self)
         return
      end if
      self%jac = 0
      self%jac_ja = 0
      self%jac_ia = 0
      self%rownrms = 0
      self%plu = 0
      self%jlu = 0
      self%ju = 0
      self%perm = 0
      self%qperm = 0
      self%rwk1 = 0
      self%iwk1 = 0
      self%iperm = 0

   end subroutine ilu_preconditioner_init

   impure subroutine ilu_preconditioner_setup(self, res, data, neq, t, y, ydot, savr, &
                                              rwt, h, cj, ierr)
   !! Computes the sparse approximation of the iteration matrix by finite differences,
   !! with `min(ml + mu + 1, neq)` calls of `res`, and its incomplete LU factorization
   !! ([[ilut]] or [[ilutp]]). To be called from `psetup`.
      use daskr_sparskit, only: coocsr

      class(ilu_preconditioner), intent(inout) :: self
      procedure(res_t) :: res
         !! Residual of the problem.
      type(c_ptr), intent(in) :: data
         !! User data, passed to `res`.
      integer, intent(in) :: neq
         !! Problem size.
      real(dp), intent(in) :: t
         !! Independent variable.
      real(dp), intent(in) :: y(neq)
         !! Solution.
      real(dp), intent(in) :: ydot(neq)
         !! Derivative of the solution.
      real(dp), intent(in) :: savr(neq)
         !! Residual at `(t, y, ydot)`.
      real(dp), intent(in) :: rwt(neq)
         !! Reciprocal error weights.
      real(dp), intent(in) :: h
         !! Step size.
      real(dp), intent(in) :: cj
         !! Scalar of the iteration matrix.
      integer, intent(out) :: ierr
         !! `0` success; see [[ilu_preconditioner]] for the other values.

      integer :: j, mband, mba, nnz, nre, ierr_res
      logical :: overflow, stop_res

      ierr = 0
      self%factored = .false.
      if (self%neq < 1 .or. neq /= self%neq) then
         ierr = -99
         return
      end if

      associate (o => self%opts)
         mband = o%ml + o%mu + 1
         mba = min(mband, neq)

         ! Calculate Jacobian matrix.
         self%yw = y
         self%ydw = ydot
         nnz = 1
         nre = 0
         do j = 1, mba
            call ilu_perturb(j, neq, mband, h, cj, rwt, self%yw, self%ydw, &
                             self%jac, self%jac(neq + 1:))
            ierr_res = 0
            call res(neq, t, self%yw, self%ydw, cj, self%wk, ierr_res, data)
            if (ierr_res /= 0) then
               ierr = ierr_res
               return
            end if
            nre = nre + 1
            call ilu_collect(j, neq, o%ml, o%mu, h, rwt, self%wk, savr, self%yw, &
                             self%ydw, self%jac, self%jac(neq + 1:), self%nnzmx, &
                             self%plu, self%jlu, self%ju, nnz, overflow)
            if (overflow) then
               ierr = -1
               return
            end if
         end do
         nnz = nnz - 1

         ! Convert Jacobian from coordinate to compressed sparse row format.
         call coocsr(neq, nnz, self%plu, self%ju, self%jlu, self%jac, self%jac_ja, &
                     self%jac_ia)
         self%nre = self%nre + nre

         ! Scale, reorder and factorize.
         call ilu_finish(self, rwt, ierr, stop_res)
      end associate

      if (.not. stop_res .and. ierr < 0) ierr = -ierr
      self%factored = ierr == 0

   end subroutine ilu_preconditioner_setup

   pure subroutine ilu_preconditioner_solve(self, b, rwt, ierr)
   !! Solves \(P x = b\) with the incomplete LU factors of the last `setup`
   !! ([[lusol]]). To be called from `psolve`.
      class(ilu_preconditioner), intent(inout) :: self
      real(dp), intent(inout) :: b(:)
         !! Right-hand side on entry, solution on return.
      real(dp), intent(in) :: rwt(:)
         !! Weights, as received by `psolve` (used only with `scale_columns`).
      integer, intent(out) :: ierr
         !! `0` success; `-99` no successful `setup` since `init`, or wrong size of `b` or
         !! `rwt`.

      if (.not. self%factored .or. self%neq < 1 .or. size(b) /= self%neq &
          .or. size(rwt) /= self%neq) then
         ierr = -99
         return
      end if
      ierr = 0
      call ilu_apply(self, b, rwt)

   end subroutine ilu_preconditioner_solve

end module daskr_ilupre
