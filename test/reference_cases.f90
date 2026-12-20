module reference_cases
!! Reference cases for DASKR.
!!
!! Each case solves a small problem with the legacy calling sequence of DASKR and records,
!! at every return of the solver, the quantities that do not depend on the API: `idid`,
!! `t`, `y`, `ydot`, `jroot` and the counters of `iwork`. The solver and the
!! preconditioners are passed in `procs_t`, because the original code (generator) and the
!! library (test) cannot be linked into the same executable. The data produced with the
!! original code are in
!! `test/reference/*.txt`.

   use daskr_kinds, only: dp, zero, one
   implicit none
   private

   public :: procs_t, record_t, ncases, case_name, case_exists, run_case
   public :: write_record, read_record

   integer, parameter :: ncount = 10
   integer, parameter :: count_index(ncount) = [11, 12, 13, 14, 15, 16, 19, 20, 21, 36]
   integer, parameter :: maxret = 4000

   type :: procs_t
   !! Procedures that differ between the original code and the library.
      procedure(), pointer, nopass :: solver => null()
      procedure(), pointer, nopass :: banja => null()
      procedure(), pointer, nopass :: banps => null()
      procedure(), pointer, nopass :: spsetup => null()
      procedure(), pointer, nopass :: jacilu => null()
      procedure(), pointer, nopass :: psolilu => null()
      procedure(), pointer, nopass :: rbdset => null()
      procedure(), pointer, nopass :: rbdja => null()
      procedure(), pointer, nopass :: rbdps => null()
      procedure(), pointer, nopass :: rbgset => null()
      procedure(), pointer, nopass :: rbgja => null()
      procedure(), pointer, nopass :: rbgps => null()
   end type procs_t

   type :: record_t
   !! Everything that is recorded for one case.
      character(len=32) :: name = ''
      integer :: nc = 0         ! number of recorded components
      integer :: nrt = 0
      integer :: nret = 0       ! number of returns
      real(dp) :: t0 = 0, tend = 0
      real(dp), allocatable :: rtol(:), atol(:)    ! (nc)
      integer, allocatable :: idid(:)              ! (nret)
      integer, allocatable :: jroot(:, :)          ! (nrt, nret)
      integer, allocatable :: counts(:, :)         ! (ncount, nret)
      real(dp), allocatable :: t(:)                ! (nret)
      real(dp), allocatable :: y(:, :), ydot(:, :) ! (nc, nret)
   end type record_t

   type :: cfg_t
   !! Definition of a case.
      integer :: prob = 0, neq = 0, nrt = 0, pre = 0, fmode = 0
      integer :: info(20) = 0
      integer :: iw_i(24) = 0, iw_v(24) = 0, niw = 0
      integer :: rw_i(24) = 0, nrw = 0
      real(dp) :: rw_v(24) = 0
      integer :: ml = 0, mu = 0, maxcont = 0, ilu_meth = 1, nxg = 0, nyg = 0
      real(dp) :: t0 = 0
      real(dp), allocatable :: y0(:), yd0(:), touts(:), rtol(:), atol(:)
      integer, allocatable :: icnstr(:), id(:)
   end type cfg_t

   ! Problems
   integer, parameter :: p_krdem1 = 1, p_vdp = 2, p_rob = 3, p_heat = 4, p_web = 5, &
                         p_singular = 6, p_zeroatol = 7, p_icfail = 8, p_expo = 9

   ! Preconditioners
   integer, parameter :: pre_none = 0, pre_ban = 1, pre_ilu = 2, pre_diag = 3, &
                         pre_rbd = 4, pre_rbg = 5

   ! Failure modes
   integer, parameter :: fm_none = 0, fm_ires1 = 1, fm_ires2 = 2, fm_ires_some = 3, &
                         fm_jac_fail = 4, fm_psol_m1 = 5, fm_psol_p1 = 6, fm_bad_jac = 7

   character(len=24), parameter :: names(*) = [character(len=24) :: &
      'kr1_dense_fd', 'kr1_dense_jac', 'kr1_backward', 'kr1_inter', 'kr1_tstop', &
      'kr1_tstop_inter', 'kr1_hmax', 'kr1_h0', 'kr1_maxord2', 'kr1_nrt0', &
      'vdp_dense_fd', 'vdp_dense_jac', 'vdp_root_t0', 'vdp_h0', &
      'rob_fd', 'rob_jac', 'rob_idtest', &
      'heat_band_fd', 'heat_band_jac', &
      'rob_ic1', 'rob_ic1_cont', 'rob_ic1_own', 'rob_ic1_nols', 'rob_ic1_kry', &
      'rob_ic1_own_kry', 'vdp_ic2', 'vdp_ic2_kry', 'vdp_ic2_con1', &
      'rob_con1_dir', 'rob_con1_kry', 'rob_con2_dir', 'rob_con2_kry', &
      'rob_con3_dir', 'rob_con3_kry', 'rob_con2_ic1_dir', 'rob_loose', &
      'heat_kry_ban', 'heat_kry_ban0', 'heat_kry_ilut', 'heat_kry_ilutp', &
      'heat_kry_nojac', &
      'heat_kry_small', 'heat_kry_restart', 'rob_kry_ban', &
      'web_dir', 'web_kry_rbd', 'web_kry_rbg', 'web2_kry_rbg', &
      'fail_nsteps', 'fail_toomuch', 'fail_zeroatol', 'fail_singular', 'fail_errtest', &
      'fail_badjac', 'fail_ires1', 'fail_ires2', 'fail_icfail', 'fail_jac5', &
      'fail_psol13', 'fail_psol14', 'fail_ires_some', 'fail_illegal_tout', &
      'fail_illegal_rtol']

   integer, parameter :: ncases = size(names)

   ! State of the case being run: the callbacks read it
   type(procs_t) :: lib
   type(cfg_t) :: cfg
   integer :: ncall = 0
   integer :: hm = 0                       ! heat: interior points per direction
   real(dp) :: hcoef = 0
   logical :: jband = .false.             ! the user Jacobian is banded
   integer :: jml = 0, jmu = 0

   ! Food web parameters
   integer :: np = 1, ns = 2, mx = 5, my = 5, mxns = 10
   real(dp) :: ax = 1, ay = 1, alpha = 50, beta = 300, dx = 0, dy = 0
   real(dp) :: acoef(8, 8) = 0, bcoef(8) = 0, cox(8) = 0, coy(8) = 0, diff(8) = 0
   real(dp) :: pred_ic = 1e5_dp, web_rootval = 10.5_dp

contains

   !--------------------------------------------------------------------------------------
   ! Names
   !--------------------------------------------------------------------------------------

   function case_name(i) result(name)
      integer, intent(in) :: i
      character(len=24) :: name
      name = names(i)
   end function case_name

   function case_exists(name) result(found)
      character(len=*), intent(in) :: name
      logical :: found
      found = any(names == trim(name))
   end function case_exists

   !--------------------------------------------------------------------------------------
   ! Problems
   !--------------------------------------------------------------------------------------

   subroutine heat_init(y, yd)
      real(dp), intent(out) :: y(:), yd(:)
      integer :: i, ioff, j, k
      real(dp) :: dxh, xj, yk
      dxh = 1.0_dp/(hm + 1)
      do k = 0, hm + 1
         yk = k*dxh
         ioff = (hm + 2)*k
         do j = 0, hm + 1
            xj = j*dxh
            i = ioff + j + 1
            y(i) = 16*xj*(1.0_dp - xj)*yk*(1.0_dp - yk)
         end do
      end do
      yd = 0
   end subroutine heat_init

   subroutine web_setpar(npin, mxin, myin)
      integer, intent(in) :: npin, mxin, myin
      integer :: i, j
      real(dp), parameter :: aa = 1, ee = 1e4_dp, gg = 0.5e-6_dp, bb = 1
      real(dp), parameter :: dprey = 1, dpred = 0.05_dp
      pred_ic = 1e5_dp
      np = npin
      ns = 2*np
      mx = mxin
      my = myin
      mxns = mx*ns
      ax = 1
      ay = 1
      alpha = 50
      beta = 300
      dx = ax/(mx - 1)
      dy = ay/(my - 1)
      acoef = 0
      bcoef = 0
      cox = 0
      coy = 0
      diff = 0
      do j = 1, np
         do i = 1, np
            acoef(np + i, j) = ee
            acoef(i, np + j) = -gg
         end do
         acoef(j, j) = -aa
         acoef(np + j, np + j) = -aa
         bcoef(j) = bb
         bcoef(np + j) = -bb
         diff(j) = dprey
         diff(np + j) = dpred
      end do
      do i = 1, ns
         cox(i) = diff(i)/dx**2
         coy(i) = diff(i)/dy**2
      end do
   end subroutine web_setpar

   subroutine web_cinit(c, cdot, rpar)
      real(dp), intent(out) :: c(*), cdot(*)
      real(dp), intent(inout) :: rpar(*)
      integer :: i, ioff, iyoff, jx, jy
      real(dp) :: argx, argy, x, y, pi
      pi = 4*atan(1.0_dp)
      do jy = 1, my
         y = (jy - 1)*dy
         argy = 16*y*y*(ay - y)*(ay - y)
         iyoff = mxns*(jy - 1)
         do jx = 1, mx
            x = (jx - 1)*dx
            argx = 16*x*x*(ax - x)*(ax - x)
            ioff = iyoff + ns*(jx - 1)
            do i = 1, np
               c(ioff + i) = 10.0_dp + i*argx*argy
            end do
            do i = np + 1, ns
               c(ioff + i) = pred_ic
            end do
         end do
      end do
      call web_f(0.0_dp, c, cdot, rpar)
      do jy = 1, my
         iyoff = mxns*(jy - 1)
         do jx = 1, mx
            ioff = iyoff + ns*(jx - 1)
            do i = np + 1, ns
               cdot(ioff + i) = 0
            end do
         end do
      end do
   end subroutine web_cinit

   subroutine web_f(t, c, cdot, rpar)
      real(dp), intent(in) :: t
      real(dp), intent(in) :: c(*)
      real(dp), intent(out) :: cdot(*)
      real(dp), intent(inout) :: rpar(*)
      integer :: i, ic, ici, idxl, idxu, idyl, idyu, iyoff, jx, jy
      real(dp) :: dcxli, dcxui, dcyli, dcyui
      do jy = 1, my
         iyoff = mxns*(jy - 1)
         idyu = mxns
         if (jy == my) idyu = -mxns
         idyl = mxns
         if (jy == 1) idyl = -mxns
         do jx = 1, mx
            ic = iyoff + ns*(jx - 1) + 1
            call web_rates(t, jx, jy, c(ic), rpar(ic))
            idxu = ns
            if (jx == mx) idxu = -ns
            idxl = ns
            if (jx == 1) idxl = -ns
            do i = 1, ns
               ici = ic + i - 1
               dcyli = c(ici) - c(ici - idyl)
               dcyui = c(ici + idyu) - c(ici)
               dcxli = c(ici) - c(ici - idxl)
               dcxui = c(ici + idxu) - c(ici)
               cdot(ici) = coy(i)*(dcyui - dcyli) + cox(i)*(dcxui - dcxli) + rpar(ici)
            end do
         end do
      end do
   end subroutine web_f

   subroutine web_rates(t, jx, jy, c, rxy)
      real(dp), intent(in) :: t
      integer, intent(in) :: jx, jy
      real(dp), intent(in) :: c(*)
      real(dp), intent(out) :: rxy(*)
      integer :: i
      real(dp) :: fac, x, y, pi
      pi = 4*atan(1.0_dp)
      y = (jy - 1)*dy
      x = (jx - 1)*dx
      fac = 1.0_dp + alpha*x*y + beta*sin(4*pi*x)*sin(4*pi*y)
      rxy(1:ns) = 0
      do i = 1, ns
         rxy(1:ns) = rxy(1:ns) + c(i)*acoef(1:ns, i)
      end do
      do i = 1, ns
         rxy(i) = c(i)*(bcoef(i)*fac + rxy(i))
      end do
   end subroutine web_rates

   function web_c1_average(c) result(c1ave)
      real(dp), intent(in) :: c(*)
      real(dp) :: c1ave
      integer :: jx, jy
      c1ave = 0
      do jy = 1, my
         do jx = 1, mx
            c1ave = c1ave + c(mxns*(jy - 1) + ns*(jx - 1) + 1)
         end do
      end do
      c1ave = c1ave/(mx*my)
   end function web_c1_average

   !--------------------------------------------------------------------------------------
   ! Callbacks with the legacy calling sequence
   !--------------------------------------------------------------------------------------

   subroutine res_gen(t, y, yd, cj, delta, ires, rpar, ipar)
      real(dp), intent(in) :: t, y(*), yd(*), cj
      real(dp), intent(out) :: delta(*)
      integer, intent(inout) :: ires
      real(dp), intent(inout) :: rpar(*)
      integer, intent(inout) :: ipar(*)

      integer :: i, ic0, ici, iyoff, jx, jy, j, k, m, m2
      real(dp) :: temx, temy

      ncall = ncall + 1
      select case (cfg%prob)
      case (p_krdem1)
         if (y(1) <= 0) then
            ires = -1
            delta(1) = 0
         else
            delta(1) = yd(1) - ((2*log(y(1)) + 8)/t - 5)*y(1)
         end if
      case (p_vdp)
         delta(1) = yd(1) - y(2)
         delta(2) = yd(2) - (100*(1 - y(1)**2)*y(2) - y(1))
      case (p_rob)
         delta(1) = yd(1) + 0.04_dp*y(1) - 1e4_dp*y(2)*y(3)
         delta(2) = yd(2) - 0.04_dp*y(1) + 1e4_dp*y(2)*y(3) + 3e7_dp*y(2)**2
         delta(3) = y(1) + y(2) + y(3) - 1
      case (p_heat)
         m = hm
         m2 = m + 2
         delta(1:m2*m2) = y(1:m2*m2)
         do k = 1, m
            do j = 1, m
               i = m2*k + j + 1
               temx = y(i - 1) + y(i + 1)
               temy = y(i - m2) + y(i + m2)
               delta(i) = yd(i) - (temx + temy - 4*y(i))*hcoef
            end do
         end do
      case (p_web)
         call web_f(t, y, delta, rpar)
         do jy = 1, my
            iyoff = mxns*(jy - 1)
            do jx = 1, mx
               ic0 = iyoff + ns*(jx - 1)
               do i = 1, ns
                  ici = ic0 + i
                  if (i > np) then
                     delta(ici) = -delta(ici)
                  else
                     delta(ici) = yd(ici) - delta(ici)
                  end if
               end do
            end do
         end do
      case (p_singular)
         delta(1) = yd(1) + y(1)
         delta(2) = 0
      case (p_zeroatol)
         delta(1) = yd(1) + y(1)
         delta(2) = y(2) - max(0.0_dp, 0.5_dp - t)**2
      case (p_icfail)
         delta(1) = yd(1) + y(1)
         delta(2) = y(2)**2 + 1
      case (p_expo)
         delta(1) = yd(1) + y(1)
      end select

      select case (cfg%fmode)
      case (fm_ires1)
         ires = -1
      case (fm_ires2)
         ires = -2
      case (fm_ires_some)
         if (mod(ncall, 17) == 0) ires = -1
      end select
   end subroutine res_gen

   integer function pdindex(i, j)
   !! Position of element (i,j) of the iteration matrix in `pd`.
      integer, intent(in) :: i, j
      if (jband) then
         pdindex = (i - j + jml + jmu + 1) + (j - 1)*(2*jml + jmu + 1)
      else
         pdindex = i + (j - 1)*cfg%neq
      end if
   end function pdindex

   subroutine jac_dense(t, y, yd, pd, cj, rpar, ipar)
      real(dp), intent(in) :: t, y(*), yd(*), cj
      real(dp), intent(inout) :: pd(*)
      real(dp), intent(inout) :: rpar(*)
      integer, intent(inout) :: ipar(*)

      integer :: i, j, k, m, m2

      select case (cfg%prob)
      case (p_krdem1)
         pd(1) = cj - ((2*log(y(1)) + 8)/t - 5 + 2/t)
      case (p_vdp)
         pd(pdindex(1, 1)) = cj
         pd(pdindex(1, 2)) = -1
         pd(pdindex(2, 1)) = 200*y(1)*y(2) + 1
         pd(pdindex(2, 2)) = cj - 100*(1 - y(1)**2)
         if (cfg%fmode == fm_bad_jac) then
            pd(pdindex(1, 1)) = 50*pd(pdindex(1, 1))
            pd(pdindex(1, 2)) = 50*pd(pdindex(1, 2))
            pd(pdindex(2, 1)) = 50*pd(pdindex(2, 1))
            pd(pdindex(2, 2)) = 50*pd(pdindex(2, 2))
         end if
      case (p_rob)
         pd(pdindex(1, 1)) = cj + 0.04_dp
         pd(pdindex(1, 2)) = -1e4_dp*y(3)
         pd(pdindex(1, 3)) = -1e4_dp*y(2)
         pd(pdindex(2, 1)) = -0.04_dp
         pd(pdindex(2, 2)) = cj + 1e4_dp*y(3) + 6e7_dp*y(2)
         pd(pdindex(2, 3)) = 1e4_dp*y(2)
         pd(pdindex(3, 1)) = 1
         pd(pdindex(3, 2)) = 1
         pd(pdindex(3, 3)) = 1
      case (p_heat)
         m = hm
         m2 = m + 2
         do i = 1, m2*m2
            pd(pdindex(i, i)) = 1
         end do
         do k = 1, m
            do j = 1, m
               i = m2*k + j + 1
               pd(pdindex(i, i)) = cj + 4*hcoef
               pd(pdindex(i, i - 1)) = -hcoef
               pd(pdindex(i, i + 1)) = -hcoef
               pd(pdindex(i, i - m2)) = -hcoef
               pd(pdindex(i, i + m2)) = -hcoef
            end do
         end do
      end select
   end subroutine jac_dense

   subroutine jac_kry(res, ires, neq, t, y, yd, rewt, savr, wk, h, cj, wp, iwp, ier, &
                      rpar, ipar)
      external :: res
      integer, intent(inout) :: ires
      integer, intent(in) :: neq
      real(dp), intent(inout) :: t, y(neq), yd(neq), rewt(neq), savr(neq), wk(neq), h, cj
      real(dp), intent(inout) :: wp(*)
      integer, intent(inout) :: iwp(*), ier
      real(dp), intent(inout) :: rpar(*)
      integer, intent(inout) :: ipar(*)

      if (cfg%fmode == fm_jac_fail) then
         ier = 1
         return
      end if
      select case (cfg%pre)
      case (pre_ban)
         call lib%banja(res, ires, neq, t, y, yd, rewt, savr, wk, h, cj, wp(1), iwp(1), &
                        ier, rpar(1), ipar(1))
      case (pre_ilu)
         call lib%jacilu(res, ires, neq, t, y, yd, rewt, savr, wk, h, cj, wp(1), iwp(1), &
                         ier, rpar(1), ipar(1))
      case (pre_rbd)
         call lib%rbdja(t, y, rpar(1), web_rates, wk, rewt, cj, wp(1), iwp(1), ier)
      case (pre_rbg)
         call lib%rbgja(t, y, rpar(1), web_rates, wk, rewt, cj, wp(1), iwp(1), ier)
      end select
   end subroutine jac_kry

   subroutine psol_gen(neq, t, y, yd, savr, wk, cj, wght, wp, iwp, b, epslin, ier, &
                       rpar, ipar)
      integer, intent(in) :: neq
      real(dp), intent(in) :: t, y(neq), yd(neq), savr(neq), cj, wght(neq), epslin
      real(dp), intent(inout) :: wk(neq), wp(*), b(neq), rpar(*)
      integer, intent(inout) :: iwp(*), ier, ipar(*)

      integer :: i, j, k, m2
      real(dp) :: hl0

      ier = 0
      select case (cfg%pre)
      case (pre_ban)
         call lib%banps(neq, t, y, yd, savr, wk, cj, wght, wp(1), iwp(1), b, epslin, &
                        ier, rpar(1), ipar(1))
      case (pre_ilu)
         call lib%psolilu(neq, t, y, yd, savr, wk, cj, wght, wp(1), iwp(1), b, epslin, &
                          ier, rpar(1), ipar(1))
      case (pre_diag)
         m2 = hm + 2
         do i = 1, neq
            k = (i - 1)/m2
            j = mod(i - 1, m2)
            if (k == 0 .or. k == hm + 1 .or. j == 0 .or. j == hm + 1) cycle
            b(i) = b(i)/(cj + 4*hcoef)
         end do
      case (pre_rbd, pre_rbg)
         hl0 = 1/cj
         call gauss_seidel(neq, hl0, b, wk)
         if (cfg%pre == pre_rbd) call lib%rbdps(b, wp(1), iwp(1))
         if (cfg%pre == pre_rbg) call lib%rbgps(b, wp(1), iwp(1))
      end select
      select case (cfg%fmode)
      case (fm_psol_m1)
         ier = -1
      case (fm_psol_p1)
         ier = 1
      end select
   end subroutine psol_gen

   subroutine root_gen(neq, t, y, yd, nrt, rval, rpar, ipar)
      integer, intent(in) :: neq, nrt
      real(dp), intent(in) :: t, y(neq), yd(neq)
      real(dp), intent(out) :: rval(nrt)
      real(dp), intent(inout) :: rpar(*)
      integer, intent(inout) :: ipar(*)

      select case (cfg%prob)
      case (p_krdem1)
         rval(1) = yd(1)
         rval(2) = log(y(1)) - 2.2491_dp
      case (p_vdp)
         if (cfg%fmode == 100) then
            rval(1) = y(2)
         else
            rval(1) = y(1)
         end if
      case (p_rob)
         rval(1) = y(1) - 0.8_dp
         rval(2) = y(2) - 2e-5_dp
      case (p_heat)
         rval(1) = maxval(y) - 0.1_dp
         rval(2) = maxval(y) - 0.01_dp
      case (p_web)
         rval(1) = web_c1_average(y) - web_rootval
      case default
         rval(1:nrt) = 1
      end select
   end subroutine root_gen

   subroutine gauss_seidel(n, hl0, z, x)

      integer, intent(in) :: n
      real(dp), intent(in) :: hl0
      real(dp), intent(inout) :: z(*)
      real(dp), intent(inout) :: x(*)

      integer, parameter :: itmax = 5
      integer :: i, ic, ici, iter, iyoff, jx, jy
      real(dp) :: elamda, beta1(ns), gamma1(ns), beta2(ns), gamma2(ns), dinv(ns)

      ! Write matrix as A = D - L - U.
      ! Load local arrays BETA, BETA2, GAMMA1, GAMMA2, and DINV.
      do i = 1, ns
         elamda = one/(one + 2*hl0*(cox(i) + coy(i)))
         beta1(i) = hl0*cox(i)*elamda
         beta2(i) = 2*beta1(i)
         gamma1(i) = hl0*coy(i)*elamda
         gamma2(i) = 2*gamma1(i)
         dinv(i) = elamda
      end do

      ! Zero X in all its components, since X is added to Z at the end.
      x(1:n) = zero

      ! Load array X with (D-inverse)*Z for first iteration.
      do jy = 1, my
         iyoff = mxns*(jy - 1)
         do jx = 1, mx
            ic = iyoff + ns*(jx - 1)
            do i = 1, ns
               ici = ic + i
               x(ici) = dinv(i)*z(ici)
               z(ici) = zero
            end do
         end do
      end do

      do iter = 1, itmax

         ! Calculate (D-inverse)*U*X
         if (iter > 1) then

            jy = 1
            jx = 1
            ic = ns*(jx - 1)
            do i = 1, ns
               ici = ic + i
               x(ici) = beta2(i)*x(ici + ns) + gamma2(i)*x(ici + mxns)
            end do
            do jx = 2, mx - 1
               ic = ns*(jx - 1)
               do i = 1, ns
                  ici = ic + i
                  x(ici) = beta1(i)*x(ici + ns) + gamma2(i)*x(ici + mxns)
               end do
            end do
            jx = mx
            ic = ns*(jx - 1)
            do i = 1, ns
               ici = ic + i
               x(ici) = gamma2(i)*x(ici + mxns)
            end do
            do jy = 2, my - 1
               iyoff = mxns*(jy - 1)
               jx = 1
               ic = iyoff
               do i = 1, ns
                  ici = ic + i
                  x(ici) = beta2(i)*x(ici + ns) + gamma1(i)*x(ici + mxns)
               end do
               do jx = 2, mx - 1
                  ic = iyoff + ns*(jx - 1)
                  do i = 1, ns
                     ici = ic + i
                     x(ici) = beta1(i)*x(ici + ns) + gamma1(i)*x(ici + mxns)
                  end do
               end do
               jx = mx
               ic = iyoff + ns*(jx - 1)
               do i = 1, ns
                  ici = ic + i
                  x(ici) = gamma1(i)*x(ici + mxns)
               end do
            end do
            jy = my
            iyoff = mxns*(jy - 1)
            jx = 1
            ic = iyoff
            do i = 1, ns
               ici = ic + i
               x(ici) = beta2(i)*x(ici + ns)
            end do
            do jx = 2, mx - 1
               ic = iyoff + ns*(jx - 1)
               do i = 1, ns
                  ici = ic + i
                  x(ici) = beta1(i)*x(ici + ns)
               end do
            end do
            jx = mx
            ic = iyoff + ns*(jx - 1)
            do i = 1, ns
               ici = ic + i
               x(ici) = zero
            end do

         end if

         ! Calculate [(I - (D-inverse)*L)]-inverse * X
         jy = 1
         do jx = 2, mx - 1
            ic = ns*(jx - 1)
            do i = 1, ns
               ici = ic + i
               x(ici) = x(ici) + beta1(i)*x(ici - ns)
            end do
         end do
         jx = mx
         ic = ns*(jx - 1)
         do i = 1, ns
            ici = ic + i
            x(ici) = x(ici) + beta2(i)*x(ici - ns)
         end do
         do jy = 2, my - 1
            iyoff = mxns*(jy - 1)
            jx = 1
            ic = iyoff
            do i = 1, ns
               ici = ic + i
               x(ici) = x(ici) + gamma1(i)*x(ici - mxns)
            end do
            do jx = 2, mx - 1
               ic = iyoff + ns*(jx - 1)
               do i = 1, ns
                  ici = ic + i
                  x(ici) = (x(ici) + beta1(i)*x(ici - ns)) + gamma1(i)*x(ici - mxns)
               end do
            end do
            jx = mx
            ic = iyoff + ns*(jx - 1)
            do i = 1, ns
               ici = ic + i
               x(ici) = (x(ici) + beta2(i)*x(ici - ns)) + gamma1(i)*x(ici - mxns)
            end do
         end do
         jy = my
         iyoff = mxns*(jy - 1)
         jx = 1
         ic = iyoff
         do i = 1, ns
            ici = ic + i
            x(ici) = x(ici) + gamma2(i)*x(ici - mxns)
         end do
         do jx = 2, mx - 1
            ic = iyoff + ns*(jx - 1)
            do i = 1, ns
               ici = ic + i
               x(ici) = (x(ici) + beta1(i)*x(ici - ns)) + gamma2(i)*x(ici - mxns)
            end do
         end do
         jx = mx
         ic = iyoff + ns*(jx - 1)
         do i = 1, ns
            ici = ic + i
            x(ici) = (x(ici) + beta2(i)*x(ici - ns)) + gamma2(i)*x(ici - mxns)
         end do

         ! Add increment X to Z
         do i = 1, n
            z(i) = z(i) + x(i)
         end do

      end do

   end subroutine gauss_seidel


   !--------------------------------------------------------------------------------------
   ! Definition of the cases
   !--------------------------------------------------------------------------------------

   subroutine seti(c, idx, val)
      type(cfg_t), intent(inout) :: c
      integer, intent(in) :: idx, val
      c%niw = c%niw + 1
      c%iw_i(c%niw) = idx
      c%iw_v(c%niw) = val
   end subroutine seti

   subroutine setr(c, idx, val)
      type(cfg_t), intent(inout) :: c
      integer, intent(in) :: idx
      real(dp), intent(in) :: val
      c%nrw = c%nrw + 1
      c%rw_i(c%nrw) = idx
      c%rw_v(c%nrw) = val
   end subroutine setr

   subroutine set_prob(c, prob)
   !! Default definition of each problem.
      type(cfg_t), intent(inout) :: c
      integer, intent(in) :: prob

      integer :: k

      c%prob = prob
      c%t0 = 0
      select case (prob)
      case (p_krdem1)
         c%neq = 1
         c%nrt = 2
         c%t0 = 1
         c%y0 = [1.0_dp]
         c%yd0 = [3.0_dp]
         c%touts = [2.0_dp, 3.0_dp, 4.0_dp, 5.0_dp, 6.0_dp]
         c%rtol = [0.0_dp]
         c%atol = [1e-6_dp]
      case (p_vdp)
         c%neq = 2
         c%nrt = 1
         c%y0 = [2.0_dp, 0.0_dp]
         c%yd0 = [0.0_dp, -2.0_dp]
         c%touts = [20.0_dp, 40.0_dp, 60.0_dp, 80.0_dp, 100.0_dp]
         c%rtol = [1e-6_dp, 1e-6_dp]
         c%atol = [1e-6_dp, 1e-4_dp]
         c%info(2) = 1
         c%ml = 1
         c%mu = 1
      case (p_rob)
         c%neq = 3
         c%nrt = 2
         c%y0 = [1.0_dp, 0.0_dp, 0.0_dp]
         c%yd0 = [-0.04_dp, 0.04_dp, 0.0_dp]
         c%touts = [0.4_dp, 4.0_dp, 40.0_dp, 400.0_dp, 4000.0_dp]
         c%rtol = [1e-4_dp, 1e-4_dp, 1e-4_dp]
         c%atol = [1e-8_dp, 1e-12_dp, 1e-8_dp]
         c%info(2) = 1
         c%id = [1, 1, -1]
         c%icnstr = [1, 1, 1]
         c%ml = 2
         c%mu = 2
      case (p_heat)
         hm = 6
         hcoef = (hm + 1)**2
         c%neq = (hm + 2)**2
         c%nrt = 2
         allocate (c%y0(c%neq), c%yd0(c%neq))
         call heat_init(c%y0, c%yd0)
         c%touts = [(0.01_dp*2**k, k=0, 6)]
         c%rtol = [0.0_dp]
         c%atol = [1e-5_dp]
         c%ml = hm + 2
         c%mu = hm + 2
      case (p_web)
         call web_setpar(1, 5, 5)
         call web_defaults(c)
      case (p_singular)
         c%neq = 2
         c%y0 = [1.0_dp, 0.0_dp]
         c%yd0 = [-1.0_dp, 0.0_dp]
         c%touts = [1.0_dp, 2.0_dp]
         c%rtol = [1e-6_dp]
         c%atol = [1e-8_dp]
      case (p_zeroatol)
         c%neq = 2
         c%y0 = [1.0_dp, 0.5_dp]
         c%yd0 = [-1.0_dp, -1.0_dp]
         c%touts = [1.0_dp, 2.0_dp]
         c%rtol = [1e-6_dp, 1e-6_dp]
         c%atol = [1e-8_dp, 0.0_dp]
         c%info(2) = 1
         c%info(16) = 1    ! the algebraic variable is not in the error test
         c%id = [1, -1]
      case (p_icfail)
         c%neq = 2
         c%y0 = [1.0_dp, 0.5_dp]
         c%yd0 = [0.0_dp, 0.0_dp]
         c%touts = [1.0_dp]
         c%rtol = [1e-6_dp]
         c%atol = [1e-8_dp]
         c%id = [1, -1]
         c%info(11) = 1
      case (p_expo)
         c%neq = 1
         c%y0 = [1.0_dp]
         c%yd0 = [-1.0_dp]
         c%touts = [1.0_dp, 2.0_dp, 3.0_dp]
         c%rtol = [1e-6_dp]
         c%atol = [1e-8_dp]
      end select
   end subroutine set_prob

   subroutine web_defaults(c)
      type(cfg_t), intent(inout) :: c
      integer :: i, jx, jy, k
      real(dp), allocatable :: work(:)
      c%neq = ns*mx*my
      c%nrt = 1
      allocate (c%y0(c%neq), c%yd0(c%neq), c%id(c%neq))
      allocate (work(c%neq))
      call web_cinit(c%y0, c%yd0, work)
      c%rtol = [1e-5_dp]
      c%atol = [1e-5_dp]
      k = 0
      do jy = 1, my
         do jx = 1, mx
            do i = 1, ns
               k = k + 1
               c%id(k) = merge(1, -1, i <= np)
            end do
         end do
      end do
      c%touts = [1e-8_dp, 1e-7_dp, 1e-6_dp, 1e-5_dp, 1e-4_dp, 1e-3_dp, 1e-2_dp, 1e-1_dp]
      c%info(11) = 1
      c%info(14) = 1
      c%info(16) = 1
   end subroutine web_defaults

   subroutine krylov(c, pre)
      type(cfg_t), intent(inout) :: c
      integer, intent(in) :: pre
      c%info(12) = 1
      c%info(15) = 1
      c%pre = pre
   end subroutine krylov

   subroutine define_case(name, c, found)
      character(len=*), intent(in) :: name
      type(cfg_t), intent(out) :: c
      logical, intent(out) :: found

      found = .true.
      select case (trim(name))
      ! --- krdem1: direct, dense, scalar problem
      case ('kr1_dense_fd')
         call set_prob(c, p_krdem1)
         c%info(5) = 0
      case ('kr1_dense_jac')
         call set_prob(c, p_krdem1)
         c%info(5) = 1
      case ('kr1_backward')
         call set_prob(c, p_krdem1)
         c%t0 = 6
         c%y0 = [exp(-10.0_dp)]
         c%yd0 = [((2*(-10.0_dp) + 8)/6 - 5)*exp(-10.0_dp)]
         c%touts = [5.0_dp, 4.0_dp, 3.0_dp, 2.0_dp, 1.0_dp]
         c%rtol = [1e-6_dp]
         c%atol = [1e-10_dp]
      case ('kr1_inter')
         call set_prob(c, p_krdem1)
         c%info(3) = 1
         c%touts = [2.0_dp, 3.0_dp]
      case ('kr1_tstop')
         call set_prob(c, p_krdem1)
         c%info(4) = 1
         call setr(c, 1, 4.0_dp)
         c%touts = [2.5_dp, 4.0_dp, 6.0_dp]
      case ('kr1_tstop_inter')
         call set_prob(c, p_krdem1)
         c%info(3) = 1
         c%info(4) = 1
         call setr(c, 1, 3.0_dp)
         c%touts = [2.0_dp, 3.0_dp, 3.5_dp]
      case ('kr1_hmax')
         call set_prob(c, p_krdem1)
         c%info(7) = 1
         call setr(c, 2, 0.05_dp)
         c%touts = [2.0_dp, 3.0_dp]
      case ('kr1_h0')
         call set_prob(c, p_krdem1)
         c%info(8) = 1
         call setr(c, 3, 1e-4_dp)
         c%touts = [2.0_dp, 4.0_dp]
      case ('kr1_maxord2')
         call set_prob(c, p_krdem1)
         c%info(9) = 1
         call seti(c, 3, 2)
      case ('kr1_nrt0')
         call set_prob(c, p_krdem1)
         c%nrt = 0
      ! --- Van der Pol: stiff, vector tolerances
      case ('vdp_dense_fd')
         call set_prob(c, p_vdp)
      case ('vdp_dense_jac')
         call set_prob(c, p_vdp)
         c%info(5) = 1
      case ('vdp_root_t0')
         call set_prob(c, p_vdp)
         c%fmode = 100          ! root function r = y(2), zero at the initial point
         c%touts = [20.0_dp, 40.0_dp]
      case ('vdp_h0')
         call set_prob(c, p_vdp)
         c%info(8) = 1
         c%info(5) = 1
         call setr(c, 3, 1e-6_dp)
         c%touts = [20.0_dp, 60.0_dp]
      ! --- Robertson DAE
      case ('rob_fd')
         call set_prob(c, p_rob)
      case ('rob_jac')
         call set_prob(c, p_rob)
         c%info(5) = 1
      case ('rob_idtest')
         call set_prob(c, p_rob)
         c%info(16) = 1
         c%info(5) = 1
      ! --- heat, banded
      case ('heat_band_fd')
         call set_prob(c, p_heat)
         c%info(6) = 1
         call seti(c, 1, hm + 2)
         call seti(c, 2, hm + 2)
      case ('heat_band_jac')
         call set_prob(c, p_heat)
         c%info(5) = 1
         c%info(6) = 1
         call seti(c, 1, hm + 2)
         call seti(c, 2, hm + 2)
      ! --- initial conditions
      case ('rob_ic1')
         call set_prob(c, p_rob)
         call ic1(c)
         c%info(14) = 1
      case ('rob_ic1_cont')
         call set_prob(c, p_rob)
         call ic1(c)
      case ('rob_ic1_own')
         call set_prob(c, p_rob)
         call ic1(c)
         c%info(14) = 1
         call own_ic(c, 0)
      case ('rob_ic1_nols')
         call set_prob(c, p_rob)
         call ic1(c)
         c%info(14) = 1
         call own_ic(c, 1)
      case ('rob_ic1_kry')
         call set_prob(c, p_rob)
         call ic1(c)
         c%info(14) = 1
         call krylov(c, pre_ban)
      case ('rob_ic1_own_kry')
         call set_prob(c, p_rob)
         call ic1(c)
         c%info(14) = 1
         call krylov(c, pre_ban)
         call own_ic(c, 0)
      case ('vdp_ic2')
         call set_prob(c, p_vdp)
         call ic2(c)
         c%info(14) = 1
      case ('vdp_ic2_kry')
         call set_prob(c, p_vdp)
         call ic2(c)
         c%info(14) = 1
         call krylov(c, pre_ban)
      case ('vdp_ic2_con1')
         call set_prob(c, p_vdp)
         call ic2(c)
         c%info(10) = 1
         c%icnstr = [1, 0]
         c%info(14) = 1
      ! --- constraints
      case ('rob_con1_dir')
         call set_prob(c, p_rob)
         call ic1(c)
         c%info(10) = 1
      case ('rob_con1_kry')
         call set_prob(c, p_rob)
         call ic1(c)
         c%info(10) = 1
         call krylov(c, pre_ban)
      case ('rob_loose')
         call set_prob(c, p_rob)
         call loose(c)
      case ('rob_con2_dir')
         call set_prob(c, p_rob)
         call loose(c)
         c%info(10) = 2
      case ('rob_con2_kry')
         call set_prob(c, p_rob)
         call loose(c)
         c%info(10) = 2
         call krylov(c, pre_ban)
      case ('rob_con3_dir')
         call set_prob(c, p_rob)
         call loose(c)
         call ic1(c)
         c%info(10) = 3
      case ('rob_con3_kry')
         call set_prob(c, p_rob)
         call loose(c)
         call ic1(c)
         c%info(10) = 3
         call krylov(c, pre_ban)
      case ('rob_con2_ic1_dir')
         call set_prob(c, p_rob)
         call loose(c)
         call ic1(c)
         c%info(10) = 2
      ! --- Krylov, heat
      case ('heat_kry_ban')
         call set_prob(c, p_heat)
         call krylov(c, pre_ban)
         c%ml = 1
         c%mu = 1
      case ('heat_kry_ban0')
         call set_prob(c, p_heat)
         call krylov(c, pre_ban)
         c%ml = 0
         c%mu = 0
      case ('heat_kry_ilut')
         call set_prob(c, p_heat)
         call krylov(c, pre_ilu)
         c%ilu_meth = 1
         c%ml = 1
         c%mu = 1
      case ('heat_kry_ilutp')
         call set_prob(c, p_heat)
         call krylov(c, pre_ilu)
         c%ilu_meth = 2
         c%ml = 1
         c%mu = 1
      case ('heat_kry_nojac')
         call set_prob(c, p_heat)
         call krylov(c, pre_diag)
         c%info(15) = 0
      case ('heat_kry_small')
         call set_prob(c, p_heat)
         call krylov(c, pre_ban)
         c%ml = 1
         c%mu = 1
         c%info(13) = 1
         call seti(c, 24, 4)
         call seti(c, 25, 2)
         call seti(c, 26, 3)
         call setr(c, 10, 0.1_dp)
      case ('heat_kry_restart')
         call set_prob(c, p_heat)
         call krylov(c, pre_ban)
         c%ml = 1
         c%mu = 1
         c%info(13) = 1
         call seti(c, 24, 2)
         call seti(c, 25, 2)
         call seti(c, 26, 6)
         call setr(c, 10, 0.05_dp)
      case ('rob_kry_ban')
         call set_prob(c, p_rob)
         call krylov(c, pre_ban)
      ! --- food web
      case ('web_dir')
         call set_prob(c, p_web)
         c%info(6) = 1
         call seti(c, 1, mxns)
         call seti(c, 2, mxns)
         c%ml = mxns
         c%mu = mxns
      case ('web_kry_rbd')
         call set_prob(c, p_web)
         call krylov(c, pre_rbd)
      case ('web_kry_rbg')
         call set_prob(c, p_web)
         call krylov(c, pre_rbg)
         c%nxg = 2
         c%nyg = 2
      case ('web2_kry_rbg')
         call web_setpar(2, 4, 4)
         pred_ic = 1e3_dp
         call set_prob_web2(c)
         call krylov(c, pre_rbg)
         c%nxg = 2
         c%nyg = 2
      ! --- failures
      case ('fail_nsteps')
         call set_prob(c, p_vdp)
         c%nrt = 0
         c%rtol = [1e-13_dp, 1e-13_dp]
         c%atol = [1e-13_dp, 1e-13_dp]
         c%touts = [100.0_dp]
         c%maxcont = 6
      case ('fail_toomuch')
         call set_prob(c, p_expo)
         c%rtol = [0.0_dp]
         c%atol = [2e-14_dp]
         c%maxcont = 0      ! the continuation depends on rounding: see the report
      case ('fail_zeroatol')
         call set_prob(c, p_zeroatol)
      case ('fail_singular')
         call set_prob(c, p_singular)
      case ('fail_errtest')
         call set_prob(c, p_rob)
         call loose(c)
         c%atol = [1e-3_dp, 1e-3_dp, 1e-3_dp]
      case ('fail_badjac')
         call set_prob(c, p_vdp)
         c%info(5) = 1
         c%fmode = fm_bad_jac
         c%touts = [20.0_dp]
      case ('fail_ires1')
         call set_prob(c, p_expo)
         c%fmode = fm_ires1
      case ('fail_ires2')
         call set_prob(c, p_expo)
         c%fmode = fm_ires2
      case ('fail_icfail')
         call set_prob(c, p_icfail)
      case ('fail_jac5')
         call set_prob(c, p_vdp)
         call krylov(c, pre_ban)
         c%fmode = fm_jac_fail
         c%touts = [20.0_dp]
      case ('fail_psol13')
         call set_prob(c, p_vdp)
         call krylov(c, pre_ban)
         c%fmode = fm_psol_m1
         c%touts = [20.0_dp]
      case ('fail_psol14')
         call set_prob(c, p_vdp)
         call krylov(c, pre_ban)
         c%fmode = fm_psol_p1
         c%touts = [20.0_dp]
      case ('fail_ires_some')
         call set_prob(c, p_expo)
         c%fmode = fm_ires_some
         c%touts = [1.0_dp, 2.0_dp, 4.0_dp, 8.0_dp]
      case ('fail_illegal_tout')
         call set_prob(c, p_expo)
         c%touts = [0.0_dp]
      case ('fail_illegal_rtol')
         call set_prob(c, p_expo)
         c%rtol = [-1.0_dp]
      case default
         found = .false.
      end select
   end subroutine define_case

   subroutine set_prob_web2(c)
      type(cfg_t), intent(inout) :: c
      c%prob = p_web
      call web_defaults(c)
   end subroutine set_prob_web2

   subroutine loose(c)
   !! Loose tolerances, so that the solution is tempted to become negative.
      type(cfg_t), intent(inout) :: c
      c%rtol = [1e-2_dp, 1e-2_dp, 1e-2_dp]
      c%atol = [1e-4_dp, 1e-6_dp, 1e-4_dp]
   end subroutine loose

   subroutine ic1(c)
   !! Robertson: y1 and y2 given, y3 and the derivatives are computed.
      type(cfg_t), intent(inout) :: c
      c%info(11) = 1
      c%y0 = [1.0_dp, 0.0_dp, 0.4_dp]
      c%yd0 = [0.0_dp, 0.0_dp, 0.0_dp]
   end subroutine ic1

   subroutine ic2(c)
   !! Van der Pol: the derivatives are given, y is computed.
      type(cfg_t), intent(inout) :: c
      c%info(11) = 2
      c%y0 = [2.5_dp, 0.0_dp]
      c%yd0 = [0.0_dp, -2.0_dp]
   end subroutine ic2

   subroutine own_ic(c, lsoff)
      type(cfg_t), intent(inout) :: c
      integer, intent(in) :: lsoff
      c%info(17) = 1
      call seti(c, 32, 8)
      call seti(c, 33, 4)
      call seti(c, 34, 3)
      call seti(c, 35, lsoff)
      call setr(c, 14, 1e-9_dp)
      call setr(c, 15, 0.02_dp)
   end subroutine own_ic

   !--------------------------------------------------------------------------------------
   ! Running a case
   !--------------------------------------------------------------------------------------

   subroutine run_case(name, procs, rec, ok)
   !! Runs the case `name` with the procedures `procs`.
      character(len=*), intent(in) :: name
      type(procs_t), intent(in) :: procs
      type(record_t), intent(out) :: rec
      logical, intent(out) :: ok

      integer :: i, idid, itout, lid, lrw, liw, maxl, nc, ncont, neq, nrt, ierr, &
                 lrwp, liwp, lrwp_min, liwp_min, ng, ml, mu
      integer :: info(20)
      integer, allocatable :: iwork(:), ipar(:), jroot(:), sel(:)
      real(dp), allocatable :: rwork(:), rpar(:), y(:), yd(:), rtol(:), atol(:)
      real(dp) :: t, tout
      procedure(), pointer :: jacp

      lib = procs
      call define_case(name, cfg, ok)
      if (.not. ok) return

      neq = cfg%neq
      nrt = cfg%nrt
      info = cfg%info
      ml = cfg%ml
      mu = cfg%mu
      ncall = 0
      jband = (info(6) == 1 .and. info(12) == 0)
      jml = ml
      jmu = mu

      ! Recorded components
      if (neq <= 10) then
         nc = neq
         allocate (sel(nc))
         sel = [(i, i=1, nc)]
      else
         nc = 6
         allocate (sel(nc))
         sel = [1, neq/4, neq/2, (3*neq)/4, neq, 0]
      end if

      ! Sizes of the work arrays (generous)
      maxl = min(5, neq)
      if (info(13) == 1) then
         do i = 1, cfg%niw
            if (cfg%iw_i(i) == 24) maxl = cfg%iw_v(i)
         end do
      end if
      lrwp = 0
      liwp = 0
      select case (cfg%pre)
      case (pre_ban)
         lrwp = (2*ml + mu + 1)*neq + 2*((neq/(ml + mu + 1)) + 1)
         liwp = neq
      case (pre_ilu)
         lrwp = 2*5*neq + 5*neq + neq + 2*(neq + 1)
         liwp = 4*(neq + 1) + 3*5*neq + 2*5*neq + 2*neq + (cfg%ilu_meth - 1)*2*neq
      case (pre_rbd)
         lrwp = ns*ns*mx*my
         liwp = ns*mx*my
      case (pre_rbg)
         ng = cfg%nxg*cfg%nyg
         lrwp = ns*ns*ng
         liwp = ns*ng
      end select
      lrw = 500 + 30*neq + 3*nrt + (maxl + 4)*neq + (maxl + 3)*maxl + lrwp
      if (info(12) == 0) then
         if (info(6) == 0) then
            lrw = lrw + neq*neq
         else
            lrw = lrw + (2*ml + mu + 1)*neq + 2*(neq/(ml + mu + 1) + 1)
         end if
      end if
      liw = 200 + 3*neq + liwp

      allocate (rwork(lrw), iwork(liw), rpar(max(neq, 16)), ipar(64), jroot(max(nrt, 1)))
      rwork = 0
      iwork = 0
      rpar = 0
      ipar = 0
      jroot = 0

      ! Constraints and ID, in the positions that DASKR expects
      lid = 40
      if (info(10) == 1 .or. info(10) == 3) then
         iwork(41:40 + neq) = cfg%icnstr
         lid = 40 + neq
      end if
      ! (the setup routines of the web preconditioners set the ID themselves)
      if ((info(11) == 1 .or. info(16) == 1) .and. cfg%pre /= pre_rbd &
          .and. cfg%pre /= pre_rbg) iwork(lid + 1:lid + neq) = cfg%id

      ! Preconditioners
      select case (cfg%pre)
      case (pre_ban)
         ipar(1) = ml
         ipar(2) = mu
         iwork(27) = lrwp
         iwork(28) = liwp
      case (pre_ilu)
         ipar(1) = ml
         ipar(2) = mu
         ipar(3) = 5
         ipar(4) = 5
         ipar(5) = cfg%ilu_meth
         ipar(6) = 10
         ipar(7) = 1
         ipar(8) = 1
         ipar(9) = 2
         ipar(10) = 0
         ipar(11) = 1
         ipar(30) = 0
         rpar(1) = 0.001_dp
         rpar(2) = 0.001_dp
         iwork(27) = lrwp
         iwork(28) = liwp
         call lib%spsetup(neq, lrwp, liwp, rpar, ipar, ierr, lrwp_min, liwp_min)
         if (ierr /= 0) then
            ok = .false.
            return
         end if
      case (pre_rbd)
         ipar(1) = 3     ! preconditioner flag: Gauss-Seidel times reaction factor
         ipar(2) = 0     ! no block-grouping
         call lib%rbdset(mx, my, ns, np, 40, iwork)
      case (pre_rbg)
         ipar(1) = 3
         ipar(2) = 1
         ! Twice, because the setup must be repeatable
         call lib%rbgset(mx, my, ns, np, cfg%nxg, cfg%nyg, 40, iwork)
         call lib%rbgset(mx, my, ns, np, cfg%nxg, cfg%nyg, 40, iwork)
      end select

      do i = 1, cfg%niw
         iwork(cfg%iw_i(i)) = cfg%iw_v(i)
      end do
      do i = 1, cfg%nrw
         rwork(cfg%rw_i(i)) = cfg%rw_v(i)
      end do

      allocate (y(neq), yd(neq), rtol(size(cfg%rtol)), atol(size(cfg%atol)))
      y = cfg%y0
      yd = cfg%yd0
      rtol = cfg%rtol
      atol = cfg%atol
      t = cfg%t0

      ! Record header
      rec%name = name
      rec%nc = nc
      rec%nrt = nrt
      rec%t0 = t
      rec%tend = cfg%touts(size(cfg%touts))
      allocate (rec%rtol(nc), rec%atol(nc))
      do i = 1, nc
         if (sel(i) == 0) then
            rec%rtol(i) = maxval(rtol)
            rec%atol(i) = maxval(atol)
         else
            rec%rtol(i) = rtol(min(sel(i), size(rtol)))
            rec%atol(i) = atol(min(sel(i), size(atol)))
         end if
      end do
      allocate (rec%idid(maxret), rec%jroot(nrt, maxret), rec%counts(ncount, maxret))
      allocate (rec%t(maxret), rec%y(nc, maxret), rec%ydot(nc, maxret))

      if (info(12) == 1) then
         jacp => jac_kry
      else
         jacp => jac_dense
      end if

      itout = 1
      ncont = 0
      tout = cfg%touts(itout)
      do while (rec%nret < maxret)
         call lib%solver(res_gen, neq, t, y, yd, tout, info, rtol, atol, idid, rwork, &
                         lrw, iwork, liw, rpar, ipar, jacp, psol_gen, root_gen, nrt, &
                         jroot)
         call store()
         select case (idid)
         case (1, 5)
            cycle
         case (2, 3)
            if (idid == 2) info(4) = 0
            itout = itout + 1
            if (itout > size(cfg%touts)) exit
            tout = cfg%touts(itout)
         case (4)
            info(11) = 0
         case (-1, -2)
            if (ncont >= cfg%maxcont) exit
            ncont = ncont + 1
            info(1) = 1
         case default
            exit
         end select
      end do
      ok = .true.

   contains

      subroutine store()
         integer :: k, n
         rec%nret = rec%nret + 1
         n = rec%nret
         rec%idid(n) = idid
         if (nrt > 0) rec%jroot(:, n) = jroot(1:nrt)
         rec%counts(:, n) = iwork(count_index)
         rec%t(n) = t
         do k = 1, nc
            if (sel(k) == 0) then
               rec%y(k, n) = maxval(abs(y))
               rec%ydot(k, n) = maxval(abs(yd))
            else
               rec%y(k, n) = y(sel(k))
               rec%ydot(k, n) = yd(sel(k))
            end if
         end do
      end subroutine store

   end subroutine run_case

   !--------------------------------------------------------------------------------------
   ! Files
   !--------------------------------------------------------------------------------------

   subroutine write_record(rec, unit)
      type(record_t), intent(in) :: rec
      integer, intent(in) :: unit
      integer :: n
      write (unit, '(a,3(1x,i0),2es25.16e3,a)') trim(rec%name), rec%nc, rec%nrt, &
         rec%nret, rec%t0, rec%tend, &
         '  ! name nc nrt nret t0 tend; then rtol, atol; per return: idid jroot(nrt) '// &
         'nst nre nje netf ncfn ncfl nni nli nps nrte / t y(nc) ydot(nc)'
      write (unit, '(*(es25.16e3))') rec%rtol, rec%atol
      do n = 1, rec%nret
         write (unit, '(*(i0,1x))') rec%idid(n), rec%jroot(:, n), rec%counts(:, n)
         write (unit, '(*(es25.16e3))') rec%t(n), rec%y(:, n), rec%ydot(:, n)
      end do
   end subroutine write_record

   subroutine read_record(unit, rec, ok)
      integer, intent(in) :: unit
      type(record_t), intent(out) :: rec
      logical, intent(out) :: ok
      integer :: n, ios
      read (unit, *, iostat=ios) rec%name, rec%nc, rec%nrt, rec%nret, rec%t0, rec%tend
      ok = (ios == 0)
      if (.not. ok) return
      allocate (rec%rtol(rec%nc), rec%atol(rec%nc))
      allocate (rec%idid(rec%nret), rec%jroot(rec%nrt, rec%nret))
      allocate (rec%counts(ncount, rec%nret), rec%t(rec%nret))
      allocate (rec%y(rec%nc, rec%nret), rec%ydot(rec%nc, rec%nret))
      read (unit, *, iostat=ios) rec%rtol, rec%atol
      ok = (ios == 0)
      if (.not. ok) return
      do n = 1, rec%nret
         read (unit, *, iostat=ios) rec%idid(n), rec%jroot(:, n), rec%counts(:, n)
         if (ios /= 0) exit
         read (unit, *, iostat=ios) rec%t(n), rec%y(:, n), rec%ydot(:, n)
         if (ios /= 0) exit
      end do
      ok = (ios == 0)
   end subroutine read_record

end module reference_cases
