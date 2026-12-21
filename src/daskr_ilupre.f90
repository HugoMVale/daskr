!-----------------------------------------------------------------------------------------
! Adapted from original Fortran code in `original/preconds/dilupre.f`
!-----------------------------------------------------------------------------------------

module daskr_ilupre
!! # Preconditioner Routines for Sparse Problems
!!
!! This module provides a general-purpose sparse incomplete LU (ILU) preconditioner for use
!! with the [[daskr]] solver, with the Krylov linear system method.
!!
!! When using [[daskr]] to solve a problem \(G(t,y,\dot{y}) = 0\), whose Jacobian
!! \( J = \partial G/ \partial y + c_J \partial G/ \partial \dot{y} \), where \(c_J\) is a
!! scalar, is a general sparse matrix, the type [[ilu_preconditioner]] (or, for the legacy
!! driver, the routines [[pjac_ilupre]] and [[psol_ilupre]]) can be used to generate an
!! approximation to \(J\) as the preconditioner and to solve the resulting sparse linear
!! system, in conjunction with the Krylov method option.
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
!!
!! An important aspect of using incomplete factorization techniques is that of reordering
!! the rows and columns in the Jacobian matrix \(J\) before performing the ILU. In this
!! package, this is accomplished via the parameter `ireorder`, which when equal to 1 performs
!! a reverse Cuthill-McKee (RCM) reordering before performing the ILU factorization. Based
!! on the limited amount of testing done so far, RCM seems the best overall choice. It is
!! possible to include a different reordering technique if desired.
!!
!! ## Usage
!!
!! With the Fortran API, a program holds an [[ilu_preconditioner]] (for example, in the
!! data
!! behind the `data` pointer of the callbacks) and:
!!
!! * fills an [[ilu_options]] (the parameters of the tables below, with the names of the
!!   components) and calls `init(neq, options, ierr)` once, before the integration;
!! * calls `setup(res, data, neq, t, y, ydot, savr, rwt, h, cj, ierr)` from its `psetup`
!!   callback, passing the `res` and `data` of the problem and the arguments of `psetup`;
!! * calls `solve(b, rwt, ierr)` from its `psolve` callback; `rwt` is the weight array
!!   that
!!   `psolve` receives (it is used only if `scale_columns` is set).
!!
!! The object owns its work arrays (no `rwp`, `iwp`, `ipar`, `rpar`), so that several
!! objects can be used at the same time, also in different threads. The number of calls of
!! `res` made by `setup` is accumulated in the component `nre` (`ipar(30)` of the legacy
!! procedures).
!!
!! The components of [[ilu_options]] correspond to the entries of `ipar` and `rpar` of
!! the legacy procedures (see the tables below): `ml`, `mu`, `lenpfac`, `lenplufac`,
!! `method` (`ipremeth`: `ILU_METHOD_ILUT` or `ILU_METHOD_ILUTP`), `lfil` (`lfililut`),
!! `reorder` (`ireorder = 1`), `row_norm` (`isrnorm = 1`), `norm_type` (`normtype`),
!! `scale_columns` (`jscalcol = 1`), `tolilut` and `permtol`.
!!
!! ## Usage of the legacy procedures
!!
!! To use the legacy procedures [[setup_ilupre]], [[pjac_ilupre]] and [[psol_ilupre]] in
!! conjunction with [[ddaskr]], the following steps are needed:
!
!! * Dimension the array `ipar` to have length at least 30, and load the following parameters
!!   into `ipar` as:
!!
!!    | Index  | Name         | Description                                                      |
!!    |--------|--------------|------------------------------------------------------------------|
!!    | 1      | `ml`         | The lower bandwidth used in calculating \(J\).                   |
!!    | 2      | `mu`         | The upper bandwidth used in calculating \(J\).                   |
!!    | 3      | `lenpfac`    | The average number of nonzeros in a row of \(J\). The maximum of nonzeros allowed in \(J\) is `nnzmx = lenpfac*neq`. `lenpfac >= 2`. |
!!    | 4      | `lenplufac`  | The average amount of fill-in per row in the factored \(J\). The maximum number of nonzeros allowed in the factored \(J\) is `lenplumx = nnzmx + lenplufac*neq`. `lenplufac >=2`. |
!!    | 5      | `ipremeth`   | Preconditioner type flag. `=1` means [[ilut]] and `=2` means [[ilutp]]. |
!!    | 6      | `lfililut`   | Fill-in parameter for [[ilut]] and [[ilutp]]. The largest `lfililut` elements per row of the L and U factors are kept. Each row of L and U will have a maximum of `lfililut` elements in addition to their original number of nonzero elements. |
!!    | 7      | `ireorder`   | Reordering flag. `=0` means no reordering of \(J\) rows/columns before incomplete factorization. `=1` means reverse Cuthill-McKee (RCM) reordering is performed. |
!!    | 8      | `isrnorm`    | Row norm flag. `=1` means compute and use row norms as scalings in the preconditioner system \(P x = b\). `=0` means no row norm scaling. |
!!    | 9      | `normtype`   | Type of row norm scaling for `isrnorm`. `=0` means max-norm. `=1` means 1-norm. `=2` means 2-norm. |
!!    | 10     | —            | Reserved, must be 0. |
!!    | 11     | `jscalcol`   | Flag for scaling \(J\) columns by the inverses of elements in the `ewt` array. `=0` means no scaling. `=1` means perform scaling. |
!!    | 21:28  | —            | Used to hold pointer information.                                |
!!    | 30     | `rescalls`   | On return from [[daskr]], holds the number of calls to the `res` routine used in preconditioner evaluations. |
!!
!! * Dimension the array `rpar` to have length at least 2, and load the parameters shown in the
!!   table below into `rpar`.
!!
!!    | Index | Name      | Description                                                          |
!!    |-------|-----------|----------------------------------------------------------------------|
!!    | 1     | `tolilut` | Drop tolerance for use by [[ilut]] and [[ilutp]]. `tolilut >= 0`. Larger values cause less fill-in. Good values range from 0.001 to 0.01.                                   |
!!    | 2     | `permtol` | Tolerance ratio used in determining column pivoting by ILUTP. `permtol >= 0`. Good values are from 0.1 to 0.01. Two columns are permuted only if `a(i,j)*permtol > a(i,i)`. |
!!
!! * The two parameters `tolilut` and `lfililut` give the user a great deal of flexibility.
!!   One can use `tolilut = 0` to get a strategy based on keeping the largest elements in
!!   each row of \(L\) and \(U\). Taking `tolilut /= 0` but `lfililut = neq` will give the
!!   usual threshold strategy (however, fill-in is then unpredictable).
!!
!! * Set `info(12) = 1` to select the Krylov iterative method and `info(15) = 1` to indicate
!!   that a `pjac` routine exists. Then in the call to [[daskr]], pass the procedure names
!!   `pjac_ilupre` and `psol_ilupre` as the arguments `pjac` and `psol`, respectively.
!!
!! * The [[daskr]] work arrays `rwork` and `iwork` must include segments `rwp` and `iwp`
!!   for use by [[pjac_ilupre]] and [[psol_ilupre]]. The lengths of these depend on the
!!   problem size, half-bandwidths, and other parameters as shown in the table below. Load
!!   these lengths in `iwork` as `iwork(27) = lrwp` and `iwork(28) = liwp` and include these
!!   values in the declared size of `rwork` and `iwork`, respectively.
!!
!!    | Variable | Length                                                                              |
!!    |----------|-------------------------------------------------------------------------------------|
!!    | `lrwp`   | `2*lenpfac*neq + lenplufac*neq + isrnorm*neq + neq`                                 |
!!    | `liwp`   | `3*neq + 1 + 3*lenpfac*neq + 2*lenplufac*neq + 2*ireorder*neq + 2*(ipremeth-1)*neq` |
!!
!! ## Example
!!
!! The program [[example_heatilu]] demonstrates the use of this preconditioner.

   use, intrinsic :: iso_c_binding, only: c_ptr
   use daskr_kinds, only: dp, zero, one
   use daskr_problem, only: ddaskr_res_t, res_t
   implicit none
   private

   public :: ILU_METHOD_ILUT, ILU_METHOD_ILUTP
   public :: ilu_options, ilu_preconditioner
   public :: setup_ilupre, pjac_ilupre, psol_ilupre

   integer, parameter :: ILU_METHOD_ILUT = 1
      !! Incomplete factorization by [[ilut]].
   integer, parameter :: ILU_METHOD_ILUTP = 2
      !! Incomplete factorization by [[ilutp]] (with pivoting).

   type :: ilu_options
   !! Options of [[ilu_preconditioner]]. The names in brackets are those of the entries
   !! of `ipar` and `rpar` of the legacy procedures.
      integer :: ml = 0
         !! Lower bandwidth used in calculating \(J\) (`ipar(1)`), `> 0`.
      integer :: mu = 0
         !! Upper bandwidth used in calculating \(J\) (`ipar(2)`), `> 0`.
      integer :: lenpfac = 0
         !! Average number of nonzeros in a row of \(J\) (`ipar(3)`), `>= 2`; the maximum
         !! number of nonzeros is `lenpfac*neq`.
      integer :: lenplufac = 0
         !! Average amount of fill-in per row in the factored \(J\) (`ipar(4)`), `>= 2`;
         !! the
         !! maximum number of nonzeros in the factored \(J\) is
         !! `lenpfac*neq + lenplufac*neq`.
      integer :: method = ILU_METHOD_ILUT
         !! `ILU_METHOD_ILUT` or `ILU_METHOD_ILUTP` (`ipar(5)`).
      integer :: lfil = 0
         !! Fill-in parameter of [[ilut]] and [[ilutp]] (`ipar(6)`, `lfililut`), `>= 0`.
      logical :: reorder = .false.
         !! Reverse Cuthill-McKee reordering of \(J\) before the factorization
         !! (`ipar(7) = 1`).
      logical :: row_norm = .false.
         !! Row norms as scalings of the preconditioner system (`ipar(8) = 1`).
      integer :: norm_type = 0
         !! Type of row norm scaling (`ipar(9)`): `0` max-norm, `1` 1-norm, `2` 2-norm.
      logical :: scale_columns = .false.
         !! Scaling of the columns of \(J\) by the inverses of the weights (`ipar(11) =
         !! 1`).
      real(dp) :: tolilut = 0
         !! Drop tolerance of [[ilut]] and [[ilutp]] (`rpar(1)`), `>= 0`.
      real(dp) :: permtol = 0
         !! Tolerance ratio for the column pivoting of [[ilutp]] (`rpar(2)`), `>= 0`.
   end type ilu_options

   type :: ilu_preconditioner
   !! Incomplete LU factorization of a finite-difference sparse approximation of the
   !! iteration matrix. It owns all its data.
   !!
   !! Error flags `ierr` of `setup`: `0` success; `> 0` recoverable failure (DASKR tries a
   !! smaller step): row `ierr` of \(J\) is zero (with `row_norm`), or the absolute value
   !! of
   !! the flag of [[ilut]] or [[ilutp]] (a zero pivot, or `1`, `4`, `5` for the negative
   !! flags `-1`, `-4`, `-5`, whose meaning is described there); `-1` more than
   !! `lenpfac*neq` nonzeros in \(J\) (increase `lenpfac`); `-2`, `-3` more storage needed
   !! in the factorization (increase `lenplufac`, or decrease `lfil`); the nonzero `ierr`
   !! set by `res`, as it is; `-99` the object is not initialized or `neq` differs from
   !! the
   !! size given to `init`.
      private
      integer :: neq = 0
      type(ilu_options) :: opts
      integer :: nnzmx = 0
      integer :: lenplumx = 0
      integer :: lplu = 0
      integer :: lju = 0
      integer :: ljlu = 0
      integer :: lrownrms = 0
      integer :: lperm = 0
      integer :: lqperm = 0
      real(dp), allocatable :: rwp(:)
         !! Real storage: matrix, row norms, ILU factors, work (layout as in the legacy
         !! procedures).
      integer, allocatable :: iwp(:)
         !! Integer storage: indices of the matrix and of the ILU factors, permutations.
      real(dp), allocatable :: yw(:)
      real(dp), allocatable :: ydw(:)
      real(dp), allocatable :: wk(:)
      integer, public :: nre = 0
         !! Number of calls of `res` made by `setup`, accumulated.
   contains
      procedure :: init => ilu_preconditioner_init
      procedure :: setup => ilu_preconditioner_setup
      procedure :: solve => ilu_preconditioner_solve
   end type ilu_preconditioner

contains

   pure subroutine setup_ilupre(neq, lrwp, liwp, rpar, ipar, ierr, lrwp_min, liwp_min)
   !! Setup routine for the incomplete LU preconditioner. This routine checks the user
   !! input and calculates the minimum length needed for the preconditioner workspace
   !! arrays.

      integer, intent(in) :: neq
         !! Problem size.
      integer, intent(in) :: lrwp
         !! Current length of `rwp`.
      integer, intent(in) :: liwp
         !! Current length of `iwp`.
      real(dp), intent(in) :: rpar(*)
         !! User real workspace.
      integer, intent(in) :: ipar(*)
         !! User integer workspace.
      integer, intent(out) :: ierr
         !! Error flag (0 means success, else failure):
         !! `1 <= ierr <= 11` means there's an illegal value for `ipar(ierr)`
         !! (`ipar(10)` must be 0);
         !! `ierr = 21` means `rpar(1)` is illegal;
         !! `ierr = 22` means `rpar(2)` is illegal;
         !! `ierr = 30` means more `wp` length is needed;
         !! `ierr = 31` means more `iwp` length is needed.
      integer, intent(out) :: lrwp_min
         !! Minimum `rwp` length needed.
      integer, intent(out) :: liwp_min
         !! Minimum `iwp` length needed.

      integer :: lbw, ubw, lenplumx, ljac, ljaci, ljacj, lrownrms, lrwk1, liwk1, &
                 lenpfac, lenplufac, lfililut, ipremeth, neqp1, nnzmx, lplu, lju, ljlu, &
                 lperm, lqperm, llevels, lmask
      integer :: isrnorm  ! =1 causes row normalization of JAC.
      integer :: normtype ! =0,1,2 for max-norm, 1-norm, or 2-norm row scaling
      integer :: ireorder ! =1 causes row and column reordering of JAC.
      integer :: jscalcol ! =1 causes the columns of the Jacobian matrix to be scaled by EWT-inverse
      real(dp)  :: tolilut, permtol

      ! Load values from IPAR and RPAR. Check for illegal values.
      lbw = ipar(1)        ! LBW must be > 0
      if (lbw <= 0) then
         ierr = 1
         return
      end if

      ubw = ipar(2)        ! UBW must be > 0
      if (ubw <= 0) then
         ierr = 2
         return
      end if

      lenpfac = ipar(3)    ! LENPFAC must be >= 2
      if (lenpfac <= 1) then
         ierr = 3
         return
      end if

      lenplufac = ipar(4)  ! LENPLUFAC must be >= 2
      if (lenplufac <= 1) then
         ierr = 4
         return
      end if

      ipremeth = ipar(5)   ! IPREMETH must be == 1 or 2 currently
      if (ipremeth /= 1 .and. ipremeth /= 2) then
         ierr = 5
         return
      end if

      lfililut = ipar(6)   ! LFILILUT must be >= 0
      if (lfililut < 0) then
         ierr = 6
         return
      end if

      ireorder = ipar(7)   ! IREORDER must be 0 or 1
      if ((ireorder < 0) .or. (ireorder > 1)) then
         ierr = 7
         return
      end if

      isrnorm = ipar(8)    ! ISRNORM must be 0 or 1
      if ((isrnorm < 0) .or. (isrnorm > 1)) then
         ierr = 8
         return
      end if

      normtype = ipar(9)   ! NORMTYPE must be 0, 1, or 2
      if ((normtype < 0) .or. (normtype > 2)) then
         ierr = 9
         return
      end if

      if (ipar(10) /= 0) then  ! IPAR(10) is reserved, must be 0
         ierr = 10
         return
      end if

      jscalcol = ipar(11)    ! JSCALCOL must be 0 or 1
      if ((jscalcol < 0) .or. (jscalcol > 1)) then
         ierr = 11
         return
      end if

      tolilut = rpar(1)    ! TOLILUT must be >= 0.0
      if (tolilut < zero) then
         ierr = 21
         return
      end if

      if (ipremeth == 2) then
         permtol = rpar(2)        ! PERMTOL must be >= 0.0
         if (permtol < zero) then
            ierr = 22
            return
         end if
      end if

      ! Calculate minimum work lengths for WP and IWP arrays.
      neqp1 = neq + 1
      nnzmx = lenpfac*neq
      lenplumx = nnzmx + lenplufac*neq

      ! Set up pointers into WP.
      ljac = 1
      lrownrms = nnzmx + ljac
      if (isrnorm == 1) then
         lplu = lrownrms + neq
      else
         lplu = lrownrms
      end if

      lrwk1 = lplu + lenplumx
      lrwp_min = lrwk1 + neq - 1
      if (lrwp < lrwp_min) then
         ierr = 30  ! more WP length needed.
         return
      end if

      ! Set up pointers into IWP
      ljaci = 1
      ljacj = ljaci + neqp1
      lju = ljacj + nnzmx
      ljlu = lju + max(lenplumx, neqp1)
      if (ireorder /= 0) then
         lperm = ljlu + lenplumx
         lqperm = lperm + neq
         liwk1 = lqperm + neq
         llevels = ljlu + nnzmx          ! assumes that LENPLUFAC >= 2.
         lmask = llevels + neq
      else
         lperm = 0
         lqperm = 0
         llevels = 0
         lmask = 0
         liwk1 = ljlu + lenplumx
      end if

      liwp_min = liwk1 + 2*neq - 1
      if (ipremeth == 2) liwp_min = liwp_min + 2*neq
      if (liwp < liwp_min) then
         ierr = 31 ! more IWP length needed.
         return
      end if

      ierr = 0

   end subroutine setup_ilupre

   subroutine pjac_ilupre( &
      res, ierr_res, neq, t, y, ydot, rewt, savr, wk, h, cj, rwp, iwp, ierr_pjac, rpar, ipar)
   !! This subroutine uses finite-differences to calculate the Jacobian matrix in sparse
   !! format, and then performs an incomplete LU decomposition using either [[ilut]] or
   !! [[ilutp]] from SPARSKIT.

      use daskr_sparskit, only: amudia, roscal

      procedure(ddaskr_res_t) :: res
         !! User-defined residuals routine.
      integer, intent(out) :: ierr_res
         !! Error flag set by `res`.
      integer, intent(in) :: neq
         !! Problem size.
      real(dp), intent(in) :: t
         !! Current independent variable.
      real(dp), intent(inout) :: y(neq)
         !! Current dependent variables.
      real(dp), intent(inout) :: ydot(neq)
         !! Current derivatives of dependent variables.
      real(dp), intent(in) :: rewt(neq)
         !! Reciprocal error weights for scaling `y` and `ydot`.
      real(dp), intent(inout) :: savr(neq)
         !! Current residual evaluated at `(t, y, ydot)`.
      real(dp), intent(inout) :: wk(neq)
         !! Real work space available to this subroutine.
      real(dp), intent(in) :: h
         !! Current step size.
      real(dp), intent(in) :: cj
         !! Scalar used in forming the system Jacobian.
      real(dp), intent(inout) :: rwp(*)
         !! Matrix elements of ILU.
      integer, intent(inout) :: iwp(*)
         !! Array indices for elements of ILU.
      integer, intent(inout) :: ierr_pjac
         !! Error flag (0 means success, else failure):
         !! `ierr_pjac = 1` means that the Jacobian has more than `lenpfac*neq` nonzeros
         !! (increase `lenpfac`; `ierr_res = -2`); if `isrnorm = 1`, `ierr_pjac = j > 0`
         !! means that row `j` of the Jacobian is zero; otherwise, it is the error flag of
         !! [[ilut]] or [[ilutp]], whose values are described there (`ierr_pjac = -2` or
         !! `-3` means that `lenplufac` must be increased, or `lfililut` decreased;
         !! `ierr_res = -2`).
      real(dp), intent(inout) :: rpar(*)
         !! Real array used for communication between the calling program and user routines.
      integer, intent(inout) :: ipar(*)
         !! Integer array used for communication between the calling program and user routines.


      character(len=8), parameter :: PMETH(4) = [character(len=8) :: 'ILUT', 'ILUTP', 'ILU0', 'MILU0']
      real(dp) :: tolilut, permtol
      integer :: lbw, ubw, lenplumx, ljac, ljaci, ljacj, lrownrms, lrwk1, &
                 lenpfac, lenplufac, lfililut, ipremeth, nnzmx, lplu, &
                 lju, ljlu, lperm, lqperm
      integer :: isrnorm  ! =1 causes row normalization of JAC.
      integer :: normtype ! =0,1,2 for max-norm, 1-norm, or 2-norm row scaling
      integer :: ireorder ! =1 causes row and column reordering of JAC.
      integer :: jscalcol ! =1 causes the columns of the Jacobian matrix to be scaled by REWT-inverse
      integer :: nre      ! number of RES calls needed to evaluate Jacobian. NRE is returned in IPAR(30).
      logical :: stop_res, done

      ! Zero out NRE counter (number of RES calls needed to evaluate Jacobian)
      nre = 0

      ! Load values from IPAR and RPAR.
      lbw = ipar(1)
      ubw = ipar(2)
      lenpfac = ipar(3)
      lenplufac = ipar(4)
      ipremeth = ipar(5)
      lfililut = ipar(6)
      ireorder = ipar(7)
      isrnorm = ipar(8)
      normtype = ipar(9)
      jscalcol = ipar(11)
      tolilut = rpar(1)
      permtol = rpar(2)

      ! Set pointers into the WP and IWP arrays.
      nnzmx = lenpfac*neq
      lenplumx = nnzmx + lenplufac*neq
      call ilu_layout(neq, nnzmx, lenplumx, isrnorm, ljac, lrownrms, lplu, lrwk1, ljaci, &
                      ljacj, lju, ljlu)

      ! Calculate Jacobian matrix.
      ierr_pjac = 0
      call jcalc(neq, t, y, ydot, savr, lbw, ubw, wk, rewt, res, h, cj, nnzmx, &
                 rwp(ljac), iwp(ljacj), iwp(ljaci), rwp(lplu), iwp(ljlu), iwp(lju), &
                 ipar, rpar, ierr_res, nre, ierr_pjac)
      if (ierr_res < 0) return
      if (ierr_pjac /= 0) return

      ! Save NRE value for user output.
      ipar(30) = ipar(30) + nre

      ! Scale, reorder and factorize.
      call ilu_finish(neq, nnzmx, lenplumx, pmeth(ipremeth), lfililut, ireorder, &
                      isrnorm, normtype, jscalcol, tolilut, permtol, rewt, wk, rwp, iwp, &
                      ljac, ljacj, ljaci, lrownrms, lplu, lju, ljlu, lperm, lqperm, &
                      ierr_pjac, stop_res, done)
      if (stop_res) ierr_res = -2 ! Stop since more storage needed.
      if (.not. done) return

      ! Save pointers for use in DPSOLILU into IPAR array.
      ipar(21) = lplu
      ipar(22) = lju
      ipar(23) = ljlu
      ipar(24) = lrownrms
      ipar(25) = lperm
      ipar(26) = lqperm

   end subroutine pjac_ilupre

   subroutine psol_ilupre( &
      neq, t, y, ydot, r0, wk, cj, wght, rwp, iwp, b, epslin, ierr, rpar, ipar)
   !! This subroutine solves the linear system \(P x = b\) for the sparse preconditioner
   !! \(P\), given a vector \(b\), using the incomplete LU decomposition produced by
   !! [[pjac_ilupre]]. The solution is carried out by [[lusol]] from SPARSKIT.

      use daskr_sparskit, only: lusol, dvperm

      integer, intent(in) :: neq
         !! Problem size.
      real(dp), intent(in) :: t
         !! Current independent variable (not used).
      real(dp), intent(in) :: y(*)
         !! Current dependent variables (not used).
      real(dp), intent(in) :: ydot(*)
         !! Current derivatives of dependent variables (not used).
      real(dp), intent(in) :: r0(*)
         !! Current residual evaluated at `(t, y, ydot)` (not used).
      real(dp), intent(inout) :: wk(*)
         !! Real work space available to this subroutine.
      real(dp), intent(in) :: cj
         !! Scalar used in forming the system Jacobian.
      real(dp), intent(in) :: wght(*)
         !! Error weights for computing norms.
      real(dp), intent(inout) :: rwp(*)
         !! Matrix elements of ILU.
      integer, intent(inout) :: iwp(*)
         !! Array indices for elements of ILU
      real(dp), intent(inout) :: b(*)
         !! Right-hand side vector on input; solution on output.
      real(dp), intent(in) :: epslin
         !! Tolerance for linear system (not used).
      integer, intent(inout) :: ierr
         !! Error flag (not used).
      real(dp), intent(inout) :: rpar(*)
         !! Real array used for communication between the calling program and user routines
         !! (not used).
      integer, intent(inout) :: ipar(*)
         !! Integer array used for communication between the calling program and user routines.

      ! Load pointers into RWP and IWP arrays, and the options, from IPAR.
      call ilu_apply(neq, ipar(5), ipar(7), ipar(8), ipar(11), ipar(21), ipar(22), &
                     ipar(23), ipar(24), ipar(25), ipar(26), rwp, iwp, b, wk, wght)

      ierr = 0

   end subroutine psol_ilupre

   subroutine jcalc( &
      neq, t, y, ydot, r0, ml, mu, r1, rewt, res, h, cj, nnzmx, jac, ja, ia, rcoo, jcoo, &
      icoo, ipar, rpar, ierr_res, nre, ierr_pjac)
   !! This subroutine calculates the Jacobian matrix by one-sided finite-differences. Lower
   !! and upper bandwidths are used to select the elements to be computed. The Jacobian is
   !! stored in compressed sparse row format.

      use daskr_sparskit, only: coocsr

      integer, intent(in) :: neq
         !! Problem size.
      real(dp), intent(in) :: t
         !! Current independent variable.
      real(dp), intent(inout) :: y(neq)
         !! Current dependent variables.
      real(dp), intent(inout) :: ydot(neq)
         !! Current derivatives of dependent variables.
      real(dp), intent(in) :: r0(neq)
         !! Current residual evaluated at `(t, y, ydot)`.
      integer, intent(in) :: ml
         !! Lower bandwidth.
      integer, intent(in) :: mu
         !! Upper bandwidth.
      real(dp), intent(inout) :: r1(neq)
         !! Real work space available to this subroutine.
      real(dp), intent(in) :: rewt(neq)
         !! Reciprocal error weights for scaling `y` and `ydot`.
      procedure(ddaskr_res_t) :: res
         !! User-defined residuals routine.
      real(dp), intent(in) ::  h
         !! Current step size.
      real(dp), intent(in) :: cj
         !! Scalar used in forming the system Jacobian.
      integer, intent(in) :: nnzmx
         !! Maximum number of nonzeros in Jacobian.
      real(dp), intent(out) :: jac(nnzmx)
         !! Nonzero Jacobian elements.
      integer, intent(out) :: ja(nnzmx)
         !! Column indices of nonzero Jacobian elements.
      integer, intent(out) :: ia(neq + 1)
         !! Pointers to beginning of each row in `jac` and `ja`.
      real(dp), intent(inout) :: rcoo(nnzmx)
         !! Nonzero Jacobian elements.
      integer, intent(out) :: jcoo(nnzmx)
         !! Column indices of nonzero Jacobian elements.
      integer, intent(out) :: icoo(nnzmx)
         !! Row indices of nonzero Jacobian elements.
      integer, intent(inout) :: ipar(*)
         !! User integer workspace.
      real(dp), intent(inout) :: rpar(*)
         !! User real workspace.
      integer, intent(out) :: ierr_res
         !! Error flag for `res` routine; `-2` if `ierr_pjac = 1`.
      integer, intent(inout) :: nre
         !! Number of calls to `res`.
      integer, intent(out) :: ierr_pjac
         !! Error flag: 0 means success; 1 means that the Jacobian has more than `nnzmx`
         !! nonzeros.


      integer :: nnz, j, mba, mband
      logical :: overflow

      ! Set band parameters.
      nnz = 1
      mband = ml + mu + 1
      mba = min(mband, neq)

      ! Initial error flags.
      ierr_pjac = 0
      ierr_res = 0

      ! Make MBA calls to RES to approximate the Jacobian.
      ! Here, R0(1),...,R0(neq) contains the base RES value, and
      ! R1(1),...,R1(NEQ) contains the perturbed values of RES.
      do j = 1, mba

         call ilu_perturb(j, neq, mband, h, cj, rewt, y, ydot, jac, jac(neq + 1))

         call res(t, y, ydot, cj, r1, ierr_res, rpar, ipar)
         if (ierr_res < 0) return

         nre = nre + 1
         call ilu_collect(j, neq, ml, mu, h, rewt, r1, r0, y, ydot, jac, jac(neq + 1), &
                          nnzmx, rcoo, jcoo, icoo, nnz, overflow)
         if (overflow) then
            ierr_pjac = 1
            ierr_res = -2
            return
         end if

      end do
      nnz = nnz - 1

      ! Convert Jacobian from coordinate to compressed sparse row format.
      call coocsr(neq, nnz, rcoo, icoo, jcoo, jac, ja, ia)

   end subroutine jcalc

   subroutine jilu( &
      neq, nnzmx, jac, ja, ia, ju, plu, jlu, rwk1, iwk1, lenplumx, tolilut, lfililut, &
      permtol, premeth, iperm, ierr)
   !! This subroutine computes the incomplete LU decomposition of the Jacobian matrix and
   !! returns it in any given storage format.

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
      integer, intent(inout) :: iperm(2*neq)
         !! Integer work space.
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

   end subroutine jilu

   subroutine jreord(neq, nnzmx, jac, ja, ia, awk, jwk, iwk, perm, qperm, levels, mask)
   !! This subroutine reorders the Jacobian matrix.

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

   end subroutine jreord

   pure subroutine ilu_layout( &
      neq, nnzmx, lenplumx, isrnorm, ljac, lrownrms, lplu, lrwk1, ljaci, ljacj, lju, ljlu)
   !! Pointers into the real and integer storage that are used while the Jacobian is
   !! computed. Shared by the legacy procedures and the type.
      integer, intent(in) :: neq
      integer, intent(in) :: nnzmx
      integer, intent(in) :: lenplumx
      integer, intent(in) :: isrnorm
      integer, intent(out) :: ljac
      integer, intent(out) :: lrownrms
      integer, intent(out) :: lplu
      integer, intent(out) :: lrwk1
      integer, intent(out) :: ljaci
      integer, intent(out) :: ljacj
      integer, intent(out) :: lju
      integer, intent(out) :: ljlu

      ! Set up pointers into WP
      ljac = 1
      lrownrms = nnzmx + ljac
      if (isrnorm == 1) then
         lplu = lrownrms + neq
      else
         lplu = lrownrms
      end if
      lrwk1 = lplu + lenplumx

      ! Set up pointers into IWP
      ljaci = 1
      ljacj = ljaci + neq + 1
      lju = ljacj + nnzmx
      ljlu = lju + lenplumx

   end subroutine ilu_layout

   pure subroutine ilu_perturb(j, neq, mband, h, cj, rewt, y, ydot, ysave, ydsave)
   !! Saves and perturbs the components `j, j + mband, ...` of `y` and `ydot` (the saved
   !! values are in the positions of the components). Shared by the legacy procedure and
   !! the type.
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
   !! Restores the components of `y` and `ydot` perturbed by [[ilu_perturb]] and appends
   !! the nonzero difference quotients to the coordinate format. `overflow` is `.true.` if
   !! more than `nnzmx` nonzeros are found. Shared by the legacy procedure and the type.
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

   subroutine ilu_finish( &
      neq, nnzmx, lenplumx, premeth, lfililut, ireorder, isrnorm, normtype, jscalcol, &
      tolilut, permtol, rewt, wk, rwp, iwp, ljac, ljacj, ljaci, lrownrms, lplu, lju, &
      ljlu, lperm, lqperm, ierr, stop_res, done)
   !! From the Jacobian in compressed sparse row format (in `rwp` and `iwp`, at the
   !! pointers `ljac`, `ljacj`, `ljaci`): scaling of the columns and rows, reordering, and
   !! incomplete LU factorization. Shared by the legacy procedure and the type. `ierr` is
   !! the flag of the last step; `stop_res` is `.true.` if more storage is needed
   !! (`ierr = -2, -3`); `done` is `.false.` if the row scaling failed, in which case the
   !! output pointers `ljlu`, `lperm`, `lqperm` are not complete.
      use daskr_sparskit, only: amudia, roscal

      integer, intent(in) :: neq
      integer, intent(in) :: nnzmx
      integer, intent(in) :: lenplumx
      character(len=8), intent(in) :: premeth
      integer, intent(in) :: lfililut
      integer, intent(in) :: ireorder
      integer, intent(in) :: isrnorm
      integer, intent(in) :: normtype
      integer, intent(in) :: jscalcol
      real(dp), intent(in) :: tolilut
      real(dp), intent(in) :: permtol
      real(dp), intent(in) :: rewt(*)
      real(dp), intent(inout) :: wk(*)
      real(dp), intent(inout) :: rwp(*)
      integer, intent(inout) :: iwp(*)
      integer, intent(in) :: ljac
      integer, intent(in) :: ljacj
      integer, intent(in) :: ljaci
      integer, intent(in) :: lrownrms
      integer, intent(in) :: lplu
      integer, intent(in) :: lju
      integer, intent(out) :: ljlu
      integer, intent(out) :: lperm
      integer, intent(out) :: lqperm
      integer, intent(inout) :: ierr
      logical, intent(out) :: stop_res
      logical, intent(out) :: done

      integer :: i, liperm, liwk1, llevels, lmask, lrwk1, neqp1
      real(dp) :: sqrtn

      stop_res = .false.
      done = .false.
      neqp1 = neq + 1
      lrwk1 = lplu + lenplumx

      ! Modify pointers into IWP
      ljlu = lju + neqp1
      if (ireorder /= 0) then
         lperm = ljlu + lenplumx
         lqperm = lperm + neq
         liwk1 = lqperm + neq
         llevels = ljlu + nnzmx          ! assumes that LENPLUFAC >= 2.
         lmask = llevels + neq
      else
         lperm = 0
         lqperm = 0
         llevels = 0
         lmask = 0
         liwk1 = ljlu + lenplumx
      end if

      if (premeth == 'ILUTP') then
         liperm = liwk1 + 2*neq
      else
         liperm = liwk1
      end if

      ! Multiply Jacobian columns by inverse of scaling vector REWT.
      ! In PSOLILU, the WGHT array equals REWT/SQRT(NEQ), so we must be consistent here.
      if (jscalcol == 1) then
         sqrtn = sqrt(real(neq))
         do i = 1, neq
            wk(i) = sqrtn/rewt(i)
         end do
         call amudia(neq, rwp(ljac), iwp(ljacj), iwp(ljaci), wk)
      end if

      ! Normalize Jacobian rows, if desired.
      if (isrnorm == 1) then
         call roscal(neq, normtype, rwp(ljac), iwp(ljaci), rwp(lrownrms), ierr)
         if (ierr /= 0) return
      end if

      ! Reorder Jacobian rows and columns, if desired.
      if (ireorder == 1) then
         call jreord(neq, nnzmx, &
                     rwp(ljac), iwp(ljacj), iwp(ljaci), &
                     rwp(lplu), iwp(ljlu), iwp(lju), &
                     iwp(lperm), iwp(lqperm), iwp(llevels), iwp(lmask))
      end if

      ! Compute ILU decomposition.
      call jilu(neq, nnzmx, rwp(ljac), iwp(ljacj), iwp(ljaci), iwp(lju), rwp(lplu), &
                iwp(ljlu), rwp(lrwk1), iwp(liwk1), lenplumx, tolilut, lfililut, &
                permtol, premeth, iwp(liperm), ierr)
      stop_res = (ierr == -2) .or. (ierr == -3)
      done = .true.

   end subroutine ilu_finish

   subroutine ilu_apply( &
      neq, ipremeth, ireorder, isrnorm, jscalcol, lplu, lju, ljlu, lrownrms, lperm, &
      lqperm, rwp, iwp, b, wk, wght)
   !! Solution of the preconditioner system, in place. Shared by the legacy procedure and
   !! the type.
      use daskr_sparskit, only: lusol, dvperm

      integer, intent(in) :: neq
      integer, intent(in) :: ipremeth
      integer, intent(in) :: ireorder
      integer, intent(in) :: isrnorm
      integer, intent(in) :: jscalcol
      integer, intent(in) :: lplu
      integer, intent(in) :: lju
      integer, intent(in) :: ljlu
      integer, intent(in) :: lrownrms
      integer, intent(in) :: lperm
      integer, intent(in) :: lqperm
      real(dp), intent(inout) :: rwp(*)
      integer, intent(inout) :: iwp(*)
      real(dp), intent(inout) :: b(*)
      real(dp), intent(inout) :: wk(*)
      real(dp), intent(in) :: wght(*)

      integer :: i

      ! Scale c by multiplying by row-normalization factors, if used.
      if (isrnorm == 1) then
         do i = 1, neq
            b(i) = b(i)*rwp(lrownrms + i - 1)
         end do
      end if

      ! Solve P*x=b for a preconditioner stored as a sparse matrix in compressed sparse
      ! row format. If rows and columns of P were reordered (permuted), permute b, then
      ! use inverse permutation on x.
      if (ipremeth == 1 .or. ipremeth == 2) then
         if (ireorder == 1) call dvperm(neq, b, iwp(lperm))
         call lusol(neq, b, wk, rwp(lplu), iwp(ljlu), iwp(lju))
         if (ireorder == 1) call dvperm(neq, wk, iwp(lqperm))
      end if

      ! Unscale x by dividing by column scaling vector WGHT.
      if (jscalcol == 1) then
         b(1:neq) = wk(1:neq)/wght(1:neq)
      else
         b(1:neq) = wk(1:neq)
      end if

   end subroutine ilu_apply

   subroutine ilu_preconditioner_init(self, neq, options, ierr)
   !! Checks the options and allocates the storage. It can be called again to change them.
      class(ilu_preconditioner), intent(inout) :: self
      integer, intent(in) :: neq
         !! Problem size.
      type(ilu_options), intent(in) :: options
         !! Options.
      integer, intent(out) :: ierr
         !! `0` success; `1`, `2`, `3`, `4`, `5`, `6`, `9` illegal `ml`, `mu`, `lenpfac`,
         !! `lenplufac`, `method`, `lfil`, `norm_type`; `21` illegal `tolilut`; `22`
         !! illegal
         !! `permtol` (only for `ILUTP`); `40` illegal `neq` (`< 1`). The object is
         !! unusable after an error.

      integer :: ipar(30), lrwp, liwp
      real(dp) :: rpar(2)

      self%neq = 0
      if (neq < 1) then
         ierr = 40
         return
      end if

      ipar = 0
      ipar(1) = options%ml
      ipar(2) = options%mu
      ipar(3) = options%lenpfac
      ipar(4) = options%lenplufac
      ipar(5) = options%method
      ipar(6) = options%lfil
      if (options%reorder) ipar(7) = 1
      if (options%row_norm) ipar(8) = 1
      ipar(9) = options%norm_type
      if (options%scale_columns) ipar(11) = 1
      rpar(1) = options%tolilut
      rpar(2) = options%permtol
      call setup_ilupre(neq, huge(1), huge(1), rpar, ipar, ierr, lrwp, liwp)
      if (ierr /= 0) return

      self%neq = neq
      self%opts = options
      self%nre = 0
      self%nnzmx = options%lenpfac*neq
      self%lenplumx = self%nnzmx + options%lenplufac*neq
      if (allocated(self%rwp)) deallocate (self%rwp, self%iwp, self%yw, self%ydw, self%wk)
      allocate (self%rwp(lrwp), self%iwp(liwp), self%yw(neq), self%ydw(neq), &
                self%wk(neq))
      self%rwp = 0
      self%iwp = 0

   end subroutine ilu_preconditioner_init

   subroutine ilu_preconditioner_setup( &
      self, res, data, neq, t, y, ydot, savr, rwt, h, cj, ierr)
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

      character(len=8), parameter :: PMETH(2) = [character(len=8) :: 'ILUT', 'ILUTP']
      integer :: j, mband, mba, nnz, nre, ierr_res
      integer :: ljac, ljaci, ljacj, lrwk1, lplu, lju, ljlu, lrownrms, lperm, lqperm
      logical :: overflow, stop_res, done

      ierr = 0
      if (self%neq < 1 .or. neq /= self%neq) then
         ierr = -99
         return
      end if

      associate (o => self%opts)
         mband = o%ml + o%mu + 1
         mba = min(mband, neq)
         call ilu_layout(neq, self%nnzmx, self%lenplumx, merge(1, 0, o%row_norm), ljac, &
                         lrownrms, lplu, lrwk1, ljaci, ljacj, lju, ljlu)

         ! Calculate Jacobian matrix.
         self%yw = y
         self%ydw = ydot
         nnz = 1
         nre = 0
         do j = 1, mba
            call ilu_perturb(j, neq, mband, h, cj, rwt, self%yw, self%ydw, &
                             self%rwp(ljac), self%rwp(ljac + neq))
            ierr_res = 0
            call res(neq, t, self%yw, self%ydw, cj, self%wk, ierr_res, data)
            if (ierr_res /= 0) then
               ierr = ierr_res
               return
            end if
            nre = nre + 1
            call ilu_collect(j, neq, o%ml, o%mu, h, rwt, self%wk, savr, self%yw, &
                             self%ydw, self%rwp(ljac), self%rwp(ljac + neq), &
                             self%nnzmx, self%rwp(lplu), self%iwp(ljlu), self%iwp(lju), &
                             nnz, overflow)
            if (overflow) then
               ierr = -1
               return
            end if
         end do
         nnz = nnz - 1

         ! Convert Jacobian from coordinate to compressed sparse row format.
         call coocsr(neq, nnz, self%rwp(lplu), self%iwp(lju), self%iwp(ljlu), &
                     self%rwp(ljac), self%iwp(ljacj), self%iwp(ljaci))
         self%nre = self%nre + nre

         ! Scale, reorder and factorize.
         call ilu_finish(neq, self%nnzmx, self%lenplumx, pmeth(o%method), o%lfil, &
                         merge(1, 0, o%reorder), merge(1, 0, o%row_norm), o%norm_type, &
                         merge(1, 0, o%scale_columns), o%tolilut, o%permtol, rwt, &
                         self%wk, self%rwp, self%iwp, ljac, ljacj, ljaci, lrownrms, &
                         lplu, lju, ljlu, lperm, lqperm, ierr, stop_res, done)
      end associate

      if (done) then
         self%lplu = lplu
         self%lju = lju
         self%ljlu = ljlu
         self%lrownrms = lrownrms
         self%lperm = lperm
         self%lqperm = lqperm
      end if
      if (.not. stop_res .and. ierr < 0) ierr = -ierr

   end subroutine ilu_preconditioner_setup

   subroutine ilu_preconditioner_solve(self, b, rwt, ierr)
   !! Solves \(P x = b\) with the incomplete LU factors of the last `setup`
   !! ([[lusol]]). To be called from `psolve`.
      class(ilu_preconditioner), intent(inout) :: self
      real(dp), intent(inout) :: b(:)
         !! Right-hand side on entry, solution on return.
      real(dp), intent(in) :: rwt(:)
         !! Weights, as received by `psolve` (used only with `scale_columns`).
      integer, intent(out) :: ierr
         !! `0` success; `-99` not initialized or wrong size of `b` or `rwt`.

      if (self%neq < 1 .or. size(b) /= self%neq .or. size(rwt) /= self%neq) then
         ierr = -99
         return
      end if
      ierr = 0
      call ilu_apply(self%neq, self%opts%method, merge(1, 0, self%opts%reorder), &
                     merge(1, 0, self%opts%row_norm), &
                     merge(1, 0, self%opts%scale_columns), self%lplu, self%lju, &
                     self%ljlu, self%lrownrms, self%lperm, self%lqperm, self%rwp, &
                     self%iwp, b, self%wk, rwt)

   end subroutine ilu_preconditioner_solve

end module daskr_ilupre
