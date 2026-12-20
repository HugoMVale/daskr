!-----------------------------------------------------------------------------------------
! Adapted from original Fortran code in `original/solver/ddaskr.f`
!-----------------------------------------------------------------------------------------

module daskr_linear_solver
!! Iteration matrix and linear solver for the direct methods (dense and banded).

   use daskr_kinds, only: dp, zero
   use daskr_linpack, only: dgbfa, dgbsl, dgefa, dgesl
   use daskr_problem, only: jac_t, res_t
   use daskr_workspace, only: iwloc_liwp, iwloc_ml, iwloc_mtype, iwloc_mu, iwloc_npd, &
          iwloc_nre
   implicit none
   private

   public :: dmatd, dslvd

contains

   subroutine dmatd( &
      neq, t, y, ydot, delta, cj, h, ierr, ewt, e, &
      rwm, iwm, res, ires, uround, jac, rpar, ipar)
   !! This routine computes the iteration matrix:
   !!
   !! $$ J = \partial G/ \partial y + c_J \partial G/ \partial \dot{y} $$
   !!
   !! Here \(J\) is computed by the user-supplied routine `jac` if `mtype` is 1 or 4, or
   !! by numerical difference quotients if `mtype` is 2 or 5.


      integer, intent(in) :: neq
         !! Problem size.
      real(dp), intent(in) :: t
         !! Independent variable.
      real(dp), intent(inout) :: y(neq)
         !! Solution vector.
      real(dp), intent(inout) :: ydot(neq)
         !! Derivative of solution vector.
      real(dp), intent(inout) :: delta(neq)
         !! Residual evaluated at (t,y,y').
      real(dp), intent(in) :: cj
         !! Scalar used in forming the system Jacobian.
      real(dp), intent(in) :: h
         !! Current stepsize in integration.
      integer, intent(out) :: ierr
         !! Error flag returned by [[dgefa]] and [[dgbfa]].
         !!     `0`: matrix is not singular.
         !! `k > 0`: matrix is singular.
      real(dp), intent(inout) :: ewt(neq)
         !! Vector of error weights for computing norms.
      real(dp), intent(inout) :: e(neq)
         !! Real work array.
      real(dp), intent(inout) :: rwm(*)
         !! Real workspace for matrices. On output, it contains the LU decomposition
         !! of the iteration matrix.
      integer, intent(inout) :: iwm(*)
         !! Integer workspace containing matrix information.
      procedure(res_t) :: res
         !! User-defined residuals routine.
      integer, intent(inout) :: ires
         !! Error flag from `res`.
      real(dp), intent(in) :: uround ! @todo: remove this
         !! Unit roundoff error.
      procedure(jac_t) :: jac
         !! User-defined Jacobian routine.
      real(dp), intent(inout) :: rpar(*)
         !! User real workspace.
      integer, intent(inout) :: ipar(*)
         !! User integer workspace.

      integer :: i, i1, i2, ii, ipsave, isave, j, k, l, lenpd, lipvt, mba, mband, meb1, &
                 meband, msave, mtype, n, nrow
      real(dp) :: del, delinv, squr, ypsave, ysave
      logical :: isdense

      lipvt = iwm(iwloc_liwp)
      mtype = iwm(iwloc_mtype)
      ierr = 0

      select case (mtype)
      case (1)
         ! Dense user-supplied matrix.
         isdense = .true.
         lenpd = iwm(iwloc_npd)
         rwm(1:lenpd) = zero
         call jac(t, y, ydot, rwm, cj, rpar, ipar)

      case (2)
         ! Dense finite-difference-generated matrix.
         isdense = .true.
         ires = 0
         nrow = 0
         squr = sqrt(uround)
         do i = 1, neq
            del = max(squr*max(abs(y(i)), abs(h*ydot(i))), 1/ewt(i))
            del = sign(del, h*ydot(i))
            del = (y(i) + del) - y(i)
            ysave = y(i)
            ypsave = ydot(i)
            y(i) = y(i) + del
            ydot(i) = ydot(i) + cj*del
            call res(t, y, ydot, cj, e, ires, rpar, ipar)
            iwm(iwloc_nre) = iwm(iwloc_nre) + 1
            if (ires .lt. 0) return
            delinv = 1/del
            do l = 1, neq
               rwm(nrow + l) = (e(l) - delta(l))*delinv
            end do
            nrow = nrow + neq
            y(i) = ysave
            ydot(i) = ypsave
         end do

      case (3)
         ! dummy section for mtype=3.
         error stop "error: mtype=3 not implemented"

      case (4)
         ! Banded user-supplied matrix.
         isdense = .false.
         lenpd = iwm(iwloc_npd)
         rwm(1:lenpd) = zero
         call jac(t, y, ydot, rwm, cj, rpar, ipar)
         meband = 2*iwm(iwloc_ml) + iwm(iwloc_mu) + 1

      case (5)
         ! Banded finite-difference-generated matrix.
         isdense = .false.
         mband = iwm(iwloc_ml) + iwm(iwloc_mu) + 1
         mba = min(mband, neq)
         meband = mband + iwm(iwloc_ml)
         meb1 = meband - 1
         msave = (neq/mband) + 1
         isave = iwm(iwloc_npd)
         ipsave = isave + msave
         ires = 0
         squr = sqrt(uround)
         do j = 1, mba
            do n = j, neq, mband
               k = (n - j)/mband + 1
               rwm(isave + k) = y(n)
               rwm(ipsave + k) = ydot(n)
               del = max(squr*max(abs(y(n)), abs(h*ydot(n))), 1/ewt(n))
               del = sign(del, h*ydot(n))
               del = (y(n) + del) - y(n)
               y(n) = y(n) + del
               ydot(n) = ydot(n) + cj*del
            end do
            call res(t, y, ydot, cj, e, ires, rpar, ipar)
            iwm(iwloc_nre) = iwm(iwloc_nre) + 1
            if (ires .lt. 0) return
            do n = j, neq, mband
               k = (n - j)/mband + 1
               y(n) = rwm(isave + k)
               ydot(n) = rwm(ipsave + k)
               del = max(squr*max(abs(y(n)), abs(h*ydot(n))), 1/ewt(n))
               del = sign(del, h*ydot(n))
               del = (y(n) + del) - y(n)
               delinv = 1/del
               i1 = max(1, (n - iwm(iwloc_mu)))
               i2 = min(neq, (n + iwm(iwloc_ml)))
               ii = n*meb1 - iwm(iwloc_ml)
               do i = i1, i2
                  rwm(ii + i) = (e(i) - delta(i))*delinv
               end do
            end do
         end do

      case default
         error stop "error: unexpected value for mtype"

      end select

      if (isdense) then
         call dgefa(rwm, neq, neq, iwm(lipvt), ierr)
      else
         call dgbfa(rwm, meband, neq, iwm(iwloc_ml), iwm(iwloc_mu), iwm(lipvt), ierr)
      end if

   end subroutine dmatd

   subroutine dslvd(neq, delta, rwm, iwm)
   !! This routine manages the solution of the linear system arising in the Newton
   !! iteration. Real matrix information and real temporary storage is stored in the array
   !! `rwm`, while integer matrix information is stored in the array `iwm`.
   !! For a dense matrix, the LINPACK routine [[dgesl]] is called. For a banded matrix,
   !! the LINPACK routine [[dgbsl]] is called.


      integer, intent(in) :: neq
         !! Problem size.
      real(dp), intent(inout) :: delta(neq)
         !! On entry, the right-hand side vector of the linear system to be solved,
         !! and, on exit, the solution vector.
      real(dp), intent(inout) :: rwm(*)
         !! Real workspace for the linear system solver.
      integer, intent(inout) :: iwm(*)
         !! Integer workspace for the linear system solver.

      integer :: lipvt, meband, mtype

      lipvt = iwm(iwloc_liwp)
      mtype = iwm(iwloc_mtype)

      select case (mtype)
      case (1, 2)
         ! dense matrix.
         call dgesl(rwm, neq, neq, iwm(lipvt), delta, 0)
      case (3)
         ! dummy section for mtype=3.
         error stop "error: mtype=3 not implemented"
      case (4, 5)
         ! banded matrix.
         meband = 2*iwm(iwloc_ml) + iwm(iwloc_mu) + 1
         call dgbsl(rwm, meband, neq, iwm(iwloc_ml), iwm(iwloc_mu), iwm(lipvt), delta, 0)
      case default
         error stop "error: unexpected value for mtype"
      end select

   end subroutine dslvd

end module daskr_linear_solver
