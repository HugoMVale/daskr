!-----------------------------------------------------------------------------------------
! Adapted from original Fortran code in `original/examples/dweb.f`
!-----------------------------------------------------------------------------------------

module web_par
   !! Common set of parameters for [[example_web]].

   use daskr_kinds, only: dp, one
   implicit none

   integer, parameter :: np = 1, ns = 2*np, mx = 40, my = mx, mxns = mx*ns
   real(dp), parameter :: pi = 4*atan(one)

   real(dp) :: aa, ee, gg, bb, dprey, dpred
   real(dp) :: acoef(ns, ns), alpha, ax, ay, bcoef(ns), beta, cox(ns), coy(ns), &
               diff(ns), dx, dy

contains

   impure subroutine setpar()
   !! This routine sets the basic problem parameters which are passed to the various
   !! routines via the module [[web_par]].

      integer :: i, j

      ax = one
      ay = one

      aa = one
      ee = 1e4_dp
      gg = 0.5e-6_dp
      bb = one
      dprey = one
      dpred = 0.05_dp
      alpha = 5e1_dp
      beta = 3e2_dp

      dx = ax/(mx - 1)
      dy = ay/(my - 1)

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

   end subroutine setpar

end module web_par

module web_m
   !! Procedures for [[example_web]].

   use, intrinsic :: iso_c_binding, only: c_f_pointer, c_ptr
   use daskr_kinds, only: dp, zero, one
   use daskr, only: rbd_preconditioner, rbg_preconditioner
   implicit none
   private

   type :: web_data
   !! User data: the choices of the preconditioner, the preconditioners, and the work
   !! arrays that the callbacks share.
      integer :: jpre = 3
         !! Preconditioner flag: 1 = reaction factor \(A_R\), 2 = spatial factor
         !! \(A_S\), 3 = \(A_S A_R\), 4 = \(A_R A_S\).
      logical :: grouping = .false.
         !! Block-grouping in the reaction factor: use `rbg` instead of `rbd`.
      real(dp), allocatable :: r(:)
         !! The current vector \(R\), saved by `res` (through `f`) for the
         !! preconditioner.
      real(dp), allocatable :: wk(:)
         !! Work space of the Gauss-Seidel iterations.
      type(rbd_preconditioner) :: rbd
         !! Reaction-based preconditioner, without block-grouping.
      type(rbg_preconditioner) :: rbg
         !! Reaction-based preconditioner, with block-grouping.
   end type web_data

   public :: web_data
   public :: set_algebraic, cinit, output, res, psetup, psolve, root, c1_average

contains

   pure subroutine set_algebraic(mx, my, ns, nsd, algebraic)
   !! This routine sets the array that indicates which components are differential
   !! (`.false.`) and which are algebraic (`.true.`): at each mesh point, the first `nsd`
   !! components are differential.

      integer, intent(in) :: mx
      integer, intent(in) :: my
      integer, intent(in) :: ns
      integer, intent(in) :: nsd
      logical, intent(out) :: algebraic(:)

      integer :: i, i0, i00, jx, jy

      do jy = 1, my
         i00 = mx*ns*(jy - 1)
         do jx = 1, mx
            i0 = i00 + ns*(jx - 1)
            do i = 1, ns
               algebraic(i0 + i) = i > nsd
            end do
         end do
      end do

   end subroutine set_algebraic

   pure subroutine cinit(c, cdot, pred_ic, r)
   !! This routine computes and loads the vectors of initial values.

      use web_par, only: ax, ay, alpha, beta, dx, dy, ns, np, mx, my, mxns, pi

      real(dp), intent(out) :: c(:)
      real(dp), intent(out) :: cdot(:)
      real(dp), intent(in)  :: pred_ic
      real(dp), intent(inout) :: r(:)

      integer :: i, ioff, iyoff, jx, jy, npp1
      real(dp) :: argx, argy, fac, t, x, y

      ! Load C
      npp1 = np + 1
      do jy = 1, my
         y = (jy - 1)*dy
         argy = 16*y*y*(ay - y)*(ay - y)
         iyoff = mxns*(jy - 1)
         do jx = 1, mx
            x = (jx - 1)*dx
            argx = 16*x*x*(ax - x)*(ax - x)
            ioff = iyoff + ns*(jx - 1)
            fac = one + alpha*x*y + beta*sin(4*pi*x)*sin(4*pi*y)
            do i = 1, np
               c(ioff + i) = 10.0_dp + i*argx*argy
            end do
            do i = npp1, ns
               c(ioff + i) = pred_ic
            end do
         end do
      end do

      ! Load CDOT
      t = zero
      call f(t, c, cdot, r)
      do jy = 1, my
         iyoff = mxns*(jy - 1)
         do jx = 1, mx
            ioff = iyoff + ns*(jx - 1)
            do i = npp1, ns
               cdot(ioff + i) = zero
            end do
         end do
      end do

   end subroutine cinit

   impure subroutine output(t, c, ns, mx, my, lout)
   !! This routine prints the values of the individual species densities at the current
   !! time `t`, to logical unit `lout`.

      real(dp), intent(in) :: t
      integer, intent(in) :: ns
      integer, intent(in) :: mx
      integer, intent(in) :: my
      real(dp), intent(in) :: c(ns, mx, my)
      integer, intent(in) :: lout

      logical, save :: first = .true.
      integer :: i, jx, jy

      if (first) then
         write (lout, '(a16)', advance='no') 't'
         do i = 1, ns
            do jy = 1, my
               do jx = 1, mx
                  write (lout, '(1x, a16)', advance='no') &
                     "c("//to_string(i)//","//to_string(jx)//","//to_string(jy)//")"
               end do
            end do
         end do
         write (lout, *) ''
         first = .false.
      end if

      write (lout, '(es16.5e3)', advance="no") t
      do i = 1, ns
         do jy = 1, my
            do jx = 1, mx
               write (lout, '(1x, es16.5e3)', advance="no") c(i, jx, jy)
            end do
         end do
      end do
      write (lout, *) ''

   end subroutine output

   subroutine res(neq, t, c, cdot, cj, delta, ierr, data)
   !! This routine computes the residuals vector, using subroutine `f` for the right-hand
   !! sides.

      use web_par, only: ns, np, mx, my, mxns

      integer, intent(in) :: neq
      real(dp), intent(in) :: t
      real(dp), intent(in) :: c(neq)
      real(dp), intent(in) :: cdot(neq)
      real(dp), intent(in) :: cj
      real(dp), intent(out) :: delta(neq)
      integer, intent(inout) :: ierr
      type(c_ptr), value :: data

      type(web_data), pointer :: d
      integer :: i, ic0, ici, iyoff, jx, jy

      call c_f_pointer(data, d)
      call f(t, c, delta, d%r)

      do jy = 1, my
         iyoff = mxns*(jy - 1)
         do jx = 1, mx
            ic0 = iyoff + ns*(jx - 1)
            do i = 1, ns
               ici = ic0 + i
               if (i > np) then
                  delta(ici) = -delta(ici)
               else
                  delta(ici) = cdot(ici) - delta(ici)
               end if
            end do
         end do
      end do

   end subroutine res

   pure subroutine f(t, c, cdot, r)
   !! This routine computes the right-hand sides of all the equations and returns them in
   !! the array `cdot`. The interaction rates are computed by calls to `rates`, and these
   !! are saved in `r` for later use in preconditioning.

      use web_par, only: cox, coy, ns, mx, my, mxns

      real(dp), intent(in) :: t
      real(dp), intent(in) :: c(*)
      real(dp), intent(out) :: cdot(*)
      real(dp), intent(inout) :: r(*)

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
            ! Get interaction rates at one point (X,Y)
            call rates(t, jx, jy, c(ic), r(ic))
            idxu = ns
            if (jx == mx) idxu = -ns
            idxl = ns
            if (jx == 1) idxl = -ns
            do i = 1, ns
               ici = ic + i - 1
               ! Do differencing in Y
               dcyli = c(ici) - c(ici - idyl)
               dcyui = c(ici + idyu) - c(ici)
               ! Do differencing in X
               dcxli = c(ici) - c(ici - idxl)
               dcxui = c(ici + idxu) - c(ici)
               ! Collect terms and load CDOT elements
               cdot(ici) = coy(i)*(dcyui - dcyli) + cox(i)*(dcxui - dcxli) + r(ici)
            end do
         end do
      end do

   end subroutine f

   pure subroutine rates(t, jx, jy, c, rxy)
   !! This routine computes one block of the rate term of the system, namely block
   !! `(jx, jy)`, for use in preconditioning.

      use web_par, only: alpha, beta, acoef, bcoef, dx, dy, pi, ns

      real(dp), intent(in) :: t
      integer, intent(in) :: jx
      integer, intent(in) :: jy
      real(dp), intent(in) :: c(*)
      real(dp), intent(out) :: rxy(*)

      integer :: i
      real(dp) :: fac, x, y

      y = (jy - 1)*dy
      x = (jx - 1)*dx
      fac = one + alpha*x*y + beta*sin(4*pi*x)*sin(4*pi*y)

      rxy(1:ns) = zero
      do i = 1, ns
         rxy(1:ns) = rxy(1:ns) + c(i)*acoef(1:ns, i)
      end do

      do i = 1, ns
         rxy(i) = c(i)*(bcoef(i)*fac + rxy(i))
      end do

   end subroutine rates

   subroutine psetup(neq, t, c, cdot, savr, rwt, h, cj, ierr, data)
   !! This routine interfaces to the type-bound procedure `setup` of the preconditioner
   !! [[rbd_preconditioner]] or [[rbg_preconditioner]], depending on the flag `grouping`,
   !! to generate and preprocess the block-diagonal Jacobian corresponding to the
   !! reaction term.
   !!
   !! * If `grouping` is false, we call `rbd%setup`, without block-grouping.
   !! * If `grouping` is true, we call `rbg%setup`, with block-grouping.
   !!
   !! The vector `r` of the user data, containing the current \(R\) vector, is passed as
   !! argument `r0`, consistent with the loading of `r` in subroutine `f`. The procedure
   !! `rates` is passed as the routine which computes the individual blocks of \(R\).

      integer, intent(in) :: neq
      real(dp), intent(in) :: t
      real(dp), intent(in) :: c(neq)
      real(dp), intent(in) :: cdot(neq)
      real(dp), intent(in) :: savr(neq)
      real(dp), intent(in) :: rwt(neq)
      real(dp), intent(in) :: h
      real(dp), intent(in) :: cj
      integer, intent(inout) :: ierr
      type(c_ptr), value :: data

      type(web_data), pointer :: d

      call c_f_pointer(data, d)
      if (d%grouping) then
         call d%rbg%setup(rates, t, c, d%r, rwt, cj, ierr)
      else
         call d%rbd%setup(rates, t, c, d%r, rwt, cj, ierr)
      end if

   end subroutine psetup

   subroutine psolve(neq, t, c, cdot, savr, rwt, cj, epslin, b, ierr, data)
   !! This routine applies the inverse of a product preconditioner matrix to the vector in
   !! the array `b`. Depending on the flag `jpre`, this involves a call to `gauss_seidel`,
   !! for the inverse of the spatial factor, and/or a call to `rbd%solve` or `rbg%solve`
   !! for the inverse of the reaction-based factor
   !! \(c_J I_d - \partial R / \partial y \). If `grouping` is false, the latter factor
   !! does not use block-grouping and `rbd%solve` is called. Otherwise, block-grouping is
   !! used and `rbg%solve` is called. The array `b` is overwritten with the solution.

      integer, intent(in) :: neq
      real(dp), intent(in) :: t
      real(dp), intent(in) :: c(neq)
      real(dp), intent(in) :: cdot(neq)
      real(dp), intent(in) :: savr(neq)
      real(dp), intent(in) :: rwt(neq)
      real(dp), intent(in) :: cj
      real(dp), intent(in) :: epslin
      real(dp), intent(inout) :: b(neq)
      integer, intent(inout) :: ierr
      type(c_ptr), value :: data

      type(web_data), pointer :: d
      real(dp) :: hl0

      call c_f_pointer(data, d)
      ierr = 0
      hl0 = one/cj

      if (d%jpre == 2 .or. d%jpre == 3) call gauss_seidel(neq, hl0, b, d%wk)

      if (d%jpre /= 2) then
         if (d%grouping) then
            call d%rbg%solve(b, ierr)
         else
            call d%rbd%solve(b, ierr)
         end if
      end if

      if (d%jpre == 4) call gauss_seidel(neq, hl0, b, d%wk)

   end subroutine psolve

   pure subroutine gauss_seidel(n, hl0, z, x)
   !! This routine provides the inverse of the spatial factor for a product preconditoner
   !! in an ns-species reaction-diffusion problem. It performs `itmax` Gauss-Seidel iterations
   !! to compute an approximation to \(A_S^{-1} z\), where \(A_S = I - h_{l0} J_d \), and
   !! \(J_d\) represents the diffusion contributions to the Jacobian. The solution vector
   !! is returned in `z`.

      use web_par, only: cox, coy, ns, mx, my, mxns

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

   pure subroutine c1_average(c, c1ave)
   !! This routine computes the spatial average value of \(c_1\).

      use web_par, only: mx, my, ns, mxns
      real(dp), intent(in) :: c(*)
      real(dp), intent(out) :: c1ave

      integer :: ioff, iyoff, jx, jy
      real(dp) :: total

      total = zero
      do jy = 1, my
         iyoff = mxns*(jy - 1)
         do jx = 1, mx
            ioff = iyoff + ns*(jx - 1)
            total = total + c(ioff + 1)
         end do
      end do

      c1ave = total/(mx*my)

   end subroutine c1_average

   subroutine root(neq, t, c, cdot, nroots, rval, data)
   !! Roots routine.

      integer, intent(in) :: neq
      real(dp), intent(in) :: t
      real(dp), intent(in) :: c(neq)
      real(dp), intent(in) :: cdot(neq)
      integer, intent(in) :: nroots
      real(dp), intent(out) :: rval(nroots)
      type(c_ptr), value :: data

      real(dp) :: c1ave

      call c1_average(c, c1ave)
      rval(1) = c1ave - 20.0_dp

   end subroutine root

   function to_string(value) result(string)
      integer, intent(in) :: value
      character(len=:), allocatable :: string
      character(len=128) :: buffer

      write (buffer, *) value
      string = trim(adjustl(buffer))

   end function

end module web_m

program example_web
!! Example program for [[daskr]]:
!! DAE system derived from \(s\)-species interaction PDE in 2 dimensions.
!!
!! This program solves a DAE system that arises from a system of partial differential
!! equations. The PDE system is a food web population model, with predator-prey interaction
!! and diffusion on the unit square in two dimensions. The dependent variable vector is:
!!
!! $$ c = [c_1, c_2 , ..., c_s] $$
!!
!! and the PDEs are as follows:
!!
!! $$\begin{aligned}
!! \frac{\partial c_i}{\partial t} &= d_i \left( \frac{\partial^2 c_i}{\partial x^2}
!!           + \frac{\partial^2 c_i}{\partial y^2} \right) + R_i \quad i=1,...,s/2 \\
!!                               0 &= d_i \left( \frac{\partial^2 c_i}{\partial x^2}
!!           + \frac{\partial^2 c_i}{\partial y^2} \right) + R_i \quad i=s/2+1,...,s
!! \end{aligned}$$
!!
!! where the rate of formation of species \(i\) is given by:
!!
!! $$ R_i(x,y,c) = c_i \left( b_i + \sum_{j=1}^s a_{ij} c_j \right) $$
!!
!! The number of species is \(s = 2 p\), with the first \(p\) being prey and the last \(p\)
!! being predators. The coefficients \(a_{ij}\), \(b_i\), \(d_i\) are:
!!
!! $$\begin{aligned}
!!   a_{ii} &= -a  \quad (\mathrm{all}\; i) \\
!!   a_{ij} &= -g  \quad (i \le p,\; j > p) \\
!!   a_{ij} &=  e  \quad (i > p,\; j \le p)
!! \end{aligned}$$
!!
!! $$\begin{aligned}
!!   b_i    &=  b (1 + \alpha x y + \beta \sin(4 \pi x) \sin(4 \pi y)) \quad (i \le p) \\
!!   b_i    &= -b (1 + \alpha x y + \beta \sin(4 \pi x) \sin(4 \pi y)) \quad (i > p)
!! \end{aligned}$$
!!
!! $$\begin{aligned}
!!   d_i    &= d_{prey} \quad (i \le p) \\
!!   d_i    &= d_{pred} \quad (i > p)
!! \end{aligned}$$
!!
!! The various scalar parameters are set in subroutine [[setpar]].
!!
!! The boundary conditions are of Neumann type (zero normal derivative) everywhere. A
!! polynomial in \(x\) and \(y\) is used to set the initial conditions. The PDEs are
!! discretized by central differencing on a \( M_x \times M_y\) mesh.
!!
!! The root function is:
!!
!! $$ r(t,c,\dot{c}) = -20 + \iint c_1 dx dy $$
!!
!! The DAE system is solved by [[daskr_solver]] with three different method options:
!!
!! 1. Direct band method for the linear systems (internal Jacobian),
!! 2. Preconditioned Krylov method for the linear systems, without block-grouping in the
!!    reaction-based factor, and
!! 3. Preconditioned Krylov method for the linear systems, with block-grouping in the
!!    reaction-based factor.
!!
!! In the Krylov cases, the preconditioner is the product of two factors:
!!
!! * The spatial factor uses a fixed number of Gauss-Seidel iterations based on the diffusion
!!   terms only.
!! * The reaction-based factor is a block-diagonal matrix based on the partial derivatives
!!   of the interaction terms \(R\) only.
!!
!! With block-grouping, only a subset of the \((s \times s)\) blocks are computed. A flag,
!! `jpre`, is set in the main program to specify whether the preconditioner is to use only
!! one of the two factors or both, and in which order.
!!
!! The reaction-based preconditioner factor is set up and solved by independent types:
!!
!! * [[rbd_preconditioner]] (module [[daskr_rbdpre]]) without block-grouping, and
!! * [[rbg_preconditioner]] (module [[daskr_rbgpre]]) with block-grouping.
!!
!! These types are provided separately for general use on reaction-transport problems. The
!! program keeps them in its user data (the derived type `web_data`), together with the
!! work arrays of the callbacks; the user data reach the callbacks as a `type(c_ptr)`
!! (`c_loc` in the program, `c_f_pointer` in the callbacks). The initial values are
!! made consistent with `correct_initial`; the integration then starts from them.
!!
!! Two output files are written: one with the problem description and performance statistics
!! on and one with solution profiles at selected output times. The solution file is written
!! only in the case of the direct method.
!!
!! **References**
!!
!! 1. Peter N. Brown and Alan C. Hindmarsh, "Reduced Storage Matrix Methods in Stiff ODE
!!    Systems", J. Appl. Math. & Comp., 31 (1989), pp. 40-91.
!! 2. Peter N. Brown, Alan C. Hindmarsh, and Linda R. Petzold, "Using Krylov Methods in the
!!    Solution of Large-Scale Differential-Algebraic Systems", SIAM J. Sci. Comput., 15 (1994),
!!    pp. 1467-1488.
!! 3. Peter N. Brown, Alan C. Hindmarsh, and Linda R. Petzold, "Consistent Initial Condition
!!    Calculation for Differential-Algebraic Systems", LLNL Report UCRL-JC-122175, August 1995;
!!    SIAM J. Sci. Comput., 19 (1998), pp. 1495 - 1512.

   use, intrinsic :: iso_c_binding, only: c_loc
   use daskr_kinds, only: dp, zero, one
   use daskr, only: daskr_callbacks, daskr_config, daskr_solver, daskr_statistics, &
                    daskr_status, DASKR_BANDED, DASKR_KRYLOV, DASKR_IC_ALGEBRAIC, &
                    DASKR_IC_NONE, DASKR_ROOT_FOUND
   use web_par, only: aa, alpha, bb, beta, dpred, dprey, ee, gg, mx, my, mxns, np, ns, setpar
   use web_m, only: web_data, set_algebraic, cinit, output, res, psetup, psolve, root, &
                    c1_average
   implicit none

   integer, parameter :: neq = ns*mx*my, nrt = 1
   integer :: ierr, iout, jroot(nrt), ldout, lcout, meth, ng, nli, nlidif, nni, nnidif, &
              nout, nxg, nyg
   real(dp) :: avlin, c1ave, c(neq), cdot(neq), pred_ic, t, tout
   type(web_data), target :: d
   type(daskr_callbacks) :: callbacks
   type(daskr_config) :: config
   type(daskr_solver) :: solver
   type(daskr_status) :: status
   type(daskr_statistics) :: stats

   ! The solver needs no work arrays: the arrays of the user data below are used by the
   ! callbacks. `r` holds the reaction term saved by `res`; `wk` is the work space of the
   ! Gauss-Seidel iterations of the preconditioner.
   allocate (d%r(neq), d%wk(neq))

   ! Open output files.
   open (newunit=ldout, file='example_web_d.out', action="write", position="rewind")
   open (newunit=lcout, file='example_web_c.out', action="write", position="rewind")

   ! Call SETPAR to set basic problem parameters.
   call setpar

   ! The procedures of the problem, and the user data, which the solver passes to them as
   ! a C pointer. The preconditioner procedures are used only in the Krylov cases.
   callbacks%res => res
   callbacks%psetup => psetup
   callbacks%psolve => psolve
   callbacks%roots => root
   callbacks%data = c_loc(d)

   write (ldout, '(a, /)') 'DWEB: Example program for DASKR package'
   write (ldout, '(a, i4)') 'Food web problem with NS species, NS =', ns
   write (ldout, '(a, /)') 'Predator-prey interaction and diffusion on a 2-D square'
   write (ldout, '(a, e12.4, a, e12.4, a, e12.4)') &
      'Matrix parameters..  a =', aa, '  e =', ee, '  g =', gg
   write (ldout, '(21x, a, e12.4)') &
      'b =', bb
   write (ldout, '(a, e12.4, a, e12.4)') &
      'Diffusion coefficients: dprey =', dprey, '  dpred =', dpred
   write (ldout, '(a, e12.4, a, e12.4)') &
      'Rate parameters alphaa =', alpha, ' and beta =', beta
   write (ldout, '(a, 2i4, 5x, a, i7)') &
      'Mesh dimensions (MX,MY) =', mx, my, ' Total system size is NEQ =', neq
   write (ldout, '(a)') 'Root function is R(Y) = average(c1) - 20'

   ! Set the flat initial guess for the predators.
   pred_ic = 1e5_dp

   ! Set the options of the solver that are common to the three methods:
   ! * the tolerances,
   ! * the internal initial condition calculation (algebraic components of `c` and
   !   differential components of `cdot`), which needs to know which components are
   !   algebraic,
   ! * the alternative error test, on the differential variables only.
   config%rtol = [1e-5_dp]
   config%atol = config%rtol
   config%initial_conditions = DASKR_IC_ALGEBRAIC
   allocate (config%algebraic(neq))
   call set_algebraic(mx, my, ns, np, config%algebraic)
   config%exclude_algebraic = .true.

   write (ldout, '(/, a, e10.2, a, e10.2)') &
      'Tolerance parameters: RTOL =', config%rtol(1), '  ATOL =', config%atol(1)
   write (ldout, '(a)') &
      'Internal I.C. calculation: on'
   write (ldout, '(a, e10.2)') &
      'Predator I.C. guess =', pred_ic
   write (ldout, '(a)') &
      'Alternate error test: on'

   ! Set NOUT = number of output times.
   nout = 18

   ! Loop over method options:
   ! METH = 0 means use the direct method (banded).
   ! METH = 1 means use the Krylov method without block-grouping in the reaction-based
   !          factor in the preconditioner.
   ! METH = 2 means use the Krylov method with block-grouping in the reaction-based
   !          factor in the preconditioner.
   do meth = 0, 2

      config%linear_solver = merge(DASKR_BANDED, DASKR_KRYLOV, meth == 0)
      config%initial_conditions = DASKR_IC_ALGEBRAIC
      d%grouping = meth == 2

      if (meth == 0) then
         write (ldout, '(/, 80("."), //, a)') 'Linear solver method: direct (banded)'
      else
         write (ldout, '(/, 80("."), //, a)') 'Linear solver method: Krylov'
      end if

      ! In the case of the direct method, set the half-bandwidths. The iteration matrix is
      ! approximated by difference quotients, since there is no `jac` callback.
      if (meth == 0) then
         config%ml = mxns
         config%mu = mxns
         write (ldout, '(a, i4)') 'Difference-quotient banded Jacobian, half-bandwidths =', mxns
      end if

      ! In the case of the Krylov method, set and print various preconditioner parameters.
      if (meth > 0) then

         ! First set the preconditioner choice JPRE.
         !  JPRE = 1 means reaction-only (block-diagonal) factor A_R
         !  JPRE = 2 means spatial factor (Gauss-Seidel) A_S
         !  JPRE = 3 means A_S * A_R
         !  JPRE = 4 means A_R * A_S
         d%jpre = 3
         write (ldout, '(a, i3)') 'Preconditioner flag is JPRE =', d%jpre
         write (ldout, '(a)') &
            '(1 = reaction factor A_R, 2 = spatial factor A_S, 3 = A_S*A_R, 4 = A_R*A_S)'

         ! Set the 2D mesh parameters and block-grouping data of the reaction-based
         ! preconditioner (the differential components are the first NP of each block).
         if (.not. d%grouping) then
            call d%rbd%init(mx, my, ns, np, ierr)
            if (ierr /= 0) error stop 'Illegal parameters of the preconditioner'
            write (ldout, '(a)') 'No block-grouping in reaction factor'
         else
            nxg = 5
            nyg = 5
            ng = nxg*nyg
            call d%rbg%init(mx, my, ns, np, nxg, nyg, ierr)
            if (ierr /= 0) error stop 'Illegal parameters of the preconditioner'
            write (ldout, '(a)') 'Block-grouping in reaction factor'
            write (ldout, '(a, i5, a, i3, a, i3, a)') &
               'Number of groups =', ng, ' (NGX by NGY, NGX =', nxg, ',  NGY =', nyg, ')'
         end if
      end if

      ! Set the initial T and TOUT, and call CINIT to set initial values.
      t = zero
      tout = 1.0e-8_dp
      call cinit(c, cdot, pred_ic, d%r)

      nli = 0
      nni = 0

      ! Check the configuration, allocate the solver, and set the initial point.
      status = solver%initialize(callbacks, neq, config, nroots=nrt)
      if (.not. status%ok()) error stop trim(status%message())
      status = solver%start(t, c, cdot)
      if (.not. status%ok()) error stop trim(status%message())

      ! Header for "ldout"
      write (ldout, '(/10x, a)') &
         't      <c1>  NSTEP   NRE   NNI   NLI   NPE    NQ          H    AVLIN'

      ! Loop over output times and call the solver. At each output time, print average c1
      ! value and performance data.
      ! The first pass, with IOUT = 0, is to calculate initial values only
      ! (`correct_initial`). After it, the solver is initialized again without the
      ! initial condition calculation, and started from the computed values, with the
      ! initial TOUT.
      ! If a root was found, we flag this, and call the solver again.
      do iout = 0, nout

         do
            if (iout == 0) then
               status = solver%correct_initial(tout, c, cdot)
               t = zero
            else
               status = solver%solve(tout, t, c, cdot, roots=jroot)
            end if

            stats = solver%statistics()
            nnidif = stats%nni - nni
            nni = stats%nni
            nlidif = stats%nli - nli
            nli = stats%nli
            avlin = zero
            if (nnidif > 0) avlin = one*nlidif/nnidif

            if (meth == 0) then
               call output(t, c, ns, mx, my, lcout)
            end if

            call c1_average(c, c1ave)
            write (ldout, '(e11.5, f10.5, i7, i6, i6, i6, i6, i6, e11.2, f9.4)') &
               t, c1ave, stats%nst, stats%nre, nni, nli, stats%nje, stats%order_last, &
               stats%h_last, avlin

            if (status%code == DASKR_ROOT_FOUND) then
               write (ldout, '(15x, a, i3)') '*****   Root found, JROOT =', jroot
            else
               exit
            end if

         end do

         if (.not. status%ok()) then
            write (ldout, '(//a, e12.4//)') 'Final time reached =', t
            write (ldout, '(a)') trim(status%message())
            exit
         end if

         if (tout > 0.9_dp) then
            tout = tout + one
         else
            tout = 10*tout
         end if

         if (iout == 0) then
            config%initial_conditions = DASKR_IC_NONE
            status = solver%initialize(callbacks, neq, config, nroots=nrt)
            if (.not. status%ok()) error stop trim(status%message())
            status = solver%start(t, c, cdot)
            if (.not. status%ok()) error stop trim(status%message())
            tout = 1.0e-8_dp
            nli = 0
            nni = 0
         end if

      end do

      stats = solver%statistics()
      if (stats%nni > 0) avlin = real(stats%nli)/real(stats%nni)

      write (ldout, '(//a)') 'Final statistics for this run..'
      write (ldout, '(a, i5)') 'Number of time steps              =', stats%nst
      write (ldout, '(a, i5)') 'Number of residual evaluations    =', stats%nre
      write (ldout, '(a, i5)') 'Number of root fn. evaluations    =', stats%nrte
      write (ldout, '(a, i5)') 'Number of Jac. or prec. evals.    =', stats%nje
      write (ldout, '(a, i5)') 'Number of preconditioner solves   =', stats%nps
      write (ldout, '(a, i5)') 'Number of nonlinear iterations    =', stats%nni
      write (ldout, '(a, i5)') 'Number of linear iterations       =', stats%nli
      write (ldout, '(a, f8.4)') 'Average Krylov subspace dimension =', avlin
      write (ldout, '(i3, a, i5, a)') &
         stats%ncfn, ' nonlinear conv. failures,', stats%ncfl, ' linear conv. failures'

   end do

   close (unit=ldout)
   close (unit=lcout)

end program example_web
