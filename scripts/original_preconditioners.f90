module preconditioner_expected
!! For `make_reference.sh`: the original preconditioners in the place of the results that
!! `test/preconditioner_expected.f90` reads. It makes the calls of `test_preconditioners`
!! and writes the results to the file that `DASKR_EXPECTED` names.

   use iso_c_binding, only: c_null_ptr
   use iso_fortran_env, only: int64, real64
   use daskr, only: ilu_options
   use preconditioner_problems, only: make_state, rates, reaction_vector, residual_core
   implicit none
   integer, parameter :: dp = real64
   private

   public :: banded_expected, ilu_expected, rb_expected

   real(dp), parameter :: t = 0.3_dp, cj = 5.0_dp, h = 0.01_dp, epslin = 1.0e-3_dp
   real(dp), parameter :: kappa = 0.7_dp

   external :: dbanja, dbanps, dspsetup, djacilu, dpsolilu
   external :: dmset2, drbdja, drbdps, dgset2, drbgja, drbgps

   integer :: unit = 0
   logical :: opened = .false.

contains

   impure subroutine banded_expected(neq, ml, mu, x, ierr, sol)
   !! Solutions for the right-hand sides `x`.
      integer, intent(in) :: neq, ml, mu
      real(dp), intent(in) :: x(:, :)
      integer, intent(out) :: ierr
      real(dp), intent(out) :: sol(:, :)

      real(dp) :: y(neq), ydot(neq), rewt(neq), savr(neq), wk(neq), b(neq), rpar(1)
      real(dp) :: rwp((2*ml + mu + 1)*neq + 2*(neq/(ml + mu + 1) + 1))
      integer :: iwp(neq), ipar(32), ires, k, ierr_solve

      ipar = 0
      ipar(1:2) = [ml, mu]
      ipar(31:32) = [neq, neq]
      ires = 0
      ierr = 0
      call make_state(neq, y, ydot, rewt)
      call res(t, y, ydot, cj, savr, ires, rpar, ipar)
      call dbanja(res, ires, neq, t, y, ydot, rewt, savr, wk, h, cj, rwp, iwp, ierr, &
                  rpar, ipar)
      do k = 1, size(x, 2)
         b = x(:, k)
         ierr_solve = 0
         call dbanps(neq, t, y, ydot, savr, wk, cj, rewt, rwp, iwp, b, epslin, &
                     ierr_solve, rpar, ipar)
         sol(:, k) = b
      end do
      call write_expected('banded', ierr, 0, sol)
   end subroutine banded_expected

   impure subroutine ilu_expected(neq, mx, o, x, ierr, sol, nre)
   !! Solutions for the right-hand sides `x`, and the number of residuals of the setup.
      integer, intent(in) :: neq, mx
      type(ilu_options), intent(in) :: o
      real(dp), intent(in) :: x(:, :)
      integer, intent(out) :: ierr, nre
      real(dp), intent(out) :: sol(:, :)

      real(dp) :: y(neq), ydot(neq), rewt(neq), savr(neq), wk(neq), b(neq), rpar(2)
      real(dp), allocatable :: rwp(:)
      integer, allocatable :: iwp(:)
      integer :: ipar(32), ires, k, lrwp, liwp, ierr_solve

      ipar = 0
      ipar(1:6) = [o%ml, o%mu, o%lenpfac, o%lenplufac, o%method, o%lfil]
      ipar(7) = merge(1, 0, o%reorder)
      ipar(8) = merge(1, 0, o%row_norm)
      ipar(9) = o%norm_type
      ipar(11) = merge(1, 0, o%scale_columns)
      ipar(31:32) = [neq, mx]
      rpar = [o%tolilut, o%permtol]
      call dspsetup(neq, huge(1), huge(1), rpar, ipar, ierr, lrwp, liwp)
      allocate (rwp(lrwp), source=0.0_dp)
      allocate (iwp(liwp), source=0)
      ires = 0
      call make_state(neq, y, ydot, rewt)
      call res(t, y, ydot, cj, savr, ires, rpar, ipar)
      call djacilu(res, ires, neq, t, y, ydot, rewt, savr, wk, h, cj, rwp, iwp, ierr, &
                   rpar, ipar)
      nre = ipar(30)
      sol = 0
      if (ierr == 0 .and. ires >= 0) then
         do k = 1, size(x, 2)
            b = x(:, k)
            ierr_solve = 0
            call dpsolilu(neq, t, y, ydot, savr, wk, cj, rewt, rwp, iwp, b, epslin, &
                          ierr_solve, rpar, ipar)
            sol(:, k) = b
         end do
      end if
      call write_expected('ilu', ierr, nre, sol)
   end subroutine ilu_expected

   impure subroutine rb_expected(grouped, mx, my, ns, nsd, nxg, nyg, x, ierr, sol)
   !! Solutions for the right-hand sides `x`, with block-grouping or without.
      logical, intent(in) :: grouped
      integer, intent(in) :: mx, my, ns, nsd, nxg, nyg
      real(dp), intent(in) :: x(:, :)
      integer, intent(out) :: ierr
      real(dp), intent(out) :: sol(:, :)

      real(dp) :: u(ns*mx*my), ydot(ns*mx*my), rewt(ns*mx*my), r0(ns*mx*my), b(ns*mx*my)
      real(dp) :: r1(ns)
      real(dp), allocatable :: bd(:)
      integer, allocatable :: ipbd(:)
      integer :: iwork(60), k

      iwork = 0
      if (grouped) then
         call dgset2(mx, my, ns, nsd, nxg, nyg, 0, iwork)
      else
         call dmset2(mx, my, ns, nsd, 0, iwork)
      end if
      allocate (bd(iwork(27)), ipbd(iwork(28)))
      ierr = 0
      call make_state(size(u), u, ydot, rewt)
      call reaction_vector(mx, my, ns, t, u, r0)
      if (grouped) then
         call drbgja(t, u, r0, rblock, r1, rewt, cj, bd, ipbd, ierr)
      else
         call drbdja(t, u, r0, rblock, r1, rewt, cj, bd, ipbd, ierr)
      end if
      do k = 1, size(x, 2)
         b = x(:, k)
         if (grouped) then
            call drbgps(b, bd, ipbd)
         else
            call drbdps(b, bd, ipbd)
         end if
         sol(:, k) = b
      end do
      call write_expected(merge('rbg', 'rbd', grouped), ierr, 0, sol)
   end subroutine rb_expected

   impure subroutine write_expected(tag, ierr, nre, sol)
      character(len=*), intent(in) :: tag
      integer, intent(in) :: ierr, nre
      real(dp), intent(in) :: sol(:, :)
      character(len=512) :: file
      if (.not. opened) then
         call get_environment_variable('DASKR_EXPECTED', file)
         open (newunit=unit, file=trim(file), status='replace', action='write')
         opened = .true.
      end if
      write (unit, '(a,*(1x,i0))') tag, ierr, nre, shape(sol)
      write (unit, '(*(z16.16,1x))') transfer(sol, 0_int64, size(sol))
   end subroutine write_expected

   ! ---- The problems with the calling sequences of DASKR

   impure subroutine res(t, y, ydot, cj, delta, ires, rpar, ipar)
   !! `ipar(31)` is `neq`, `ipar(32)` the width of the grid.
      real(dp), intent(in) :: t, y(*), ydot(*), cj
      real(dp), intent(out) :: delta(*)
      integer, intent(inout) :: ires
      real(dp), intent(inout) :: rpar(*)
      integer, intent(inout) :: ipar(*)
      call residual_core(ipar(31), ipar(32), kappa, t, y, ydot, delta)
   end subroutine res

   impure subroutine rblock(t, jx, jy, uxy, rxy)
      real(dp), intent(in) :: t
      integer, intent(in) :: jx, jy
      real(dp), intent(in) :: uxy(*)
      real(dp), intent(out) :: rxy(*)
      integer :: ierr
      ierr = 0
      call rates(3, t, jx, jy, uxy, rxy, ierr, c_null_ptr)
   end subroutine rblock

end module preconditioner_expected
