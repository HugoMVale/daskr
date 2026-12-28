module web_m
!! Constants and procedures of [[example_web]].

   use iso_c_binding, only: c_f_pointer, c_null_ptr, c_ptr
   use iso_fortran_env, only: real64
   use daskr, only: base_preconditioner, newton_system, rbd_preconditioner, &
                    rbg_preconditioner
   implicit none
   integer, parameter :: dp = real64
   real(dp), parameter :: zero = 0.0_dp
   real(dp), parameter :: one = 1.0_dp
   private

   ! Size of the problem.
   integer, parameter :: np = 1
      !! Number of prey species (and of predator species).
   integer, parameter :: ns = 2*np
      !! Number of species.
   integer, parameter :: mx = 40
      !! Number of mesh points in the x-direction.
   integer, parameter :: my = mx
      !! Number of mesh points in the y-direction.
   integer, parameter :: neq = ns*mx*my
      !! Problem size.
   integer, parameter :: nrt = 1
      !! Number of root functions.

   ! Parameters of the PDE system.
   real(dp), parameter :: pi = 4*atan(one)
   real(dp), parameter :: ax = one
      !! Length of the domain in the x-direction.
   real(dp), parameter :: ay = one
      !! Length of the domain in the y-direction.
   real(dp), parameter :: aa = one
      !! Interaction coefficient \(a\), \(a_{ii} = -a\).
   real(dp), parameter :: ee = 1e4_dp
      !! Interaction coefficient \(e\) (effect of the prey on the predators).
   real(dp), parameter :: gg = 0.5e-6_dp
      !! Interaction coefficient \(g\) (effect of the predators on the prey).
   real(dp), parameter :: bb = one
      !! Coefficient \(b\) of the growth rate.
   real(dp), parameter :: dprey = one
      !! Diffusion coefficient of the prey.
   real(dp), parameter :: dpred = 0.05_dp
      !! Diffusion coefficient of the predators.
   real(dp), parameter :: alpha = 5e1_dp
      !! Coefficient \(\alpha\) of the growth rate.
   real(dp), parameter :: beta = 3e2_dp
      !! Coefficient \(\beta\) of the growth rate.

   ! Derived constants.
   real(dp), parameter :: dx = ax/(mx - 1)
      !! Mesh spacing in the x-direction.
   real(dp), parameter :: dy = ay/(my - 1)
      !! Mesh spacing in the y-direction.
   ! The tables below are written for one prey and one predator species (`np = 1`); the
   ! compiler rejects a different `np`.
   real(dp), parameter :: acoef(ns, ns) = reshape([-aa, ee, -gg, -aa], [ns, ns])
      !! Interaction matrix \(a_{ij}\).
   real(dp), parameter :: bcoef(ns) = [bb, -bb]
      !! Coefficients \(b_i\) of the growth rates (prey: \(+b\), predators: \(-b\)).
   real(dp), parameter :: diff(ns) = [dprey, dpred]
      !! Diffusion coefficients \(d_i\).
   real(dp), parameter :: cox(ns) = diff/dx**2
      !! Diffusion coefficients over \(\Delta x^2\).
   real(dp), parameter :: coy(ns) = diff/dy**2
      !! Diffusion coefficients over \(\Delta y^2\).
   logical, parameter :: algebraic(neq) = &
      reshape(spread([.false., .true.], 2, mx*my), [neq])
      !! Algebraic (`.true.`) and differential (`.false.`) components of the vector `c`:
      !! at each mesh point, the first `np` components are differential.

   type :: web_data
   !! User data: the interaction rates that `res` saves for the preconditioner.
      real(dp) :: r(neq) = zero
         !! The current vector \(R\) of interaction rates, saved by `res` (through `f`).
   end type web_data

   type, extends(base_preconditioner) :: web_preconditioner
   !! Product of a reaction-based factor and a spatial factor.
      integer :: jpre = 3
         !! Preconditioner flag: 1 = reaction factor \(A_R\), 2 = spatial factor
         !! \(A_S\), 3 = \(A_S A_R\), 4 = \(A_R A_S\).
      logical :: grouping = .false.
         !! Block-grouping in the reaction factor: use `rbg` instead of `rbd`.
      type(rbd_preconditioner) :: rbd
         !! Reaction-based factor, without block-grouping.
      type(rbg_preconditioner) :: rbg
         !! Reaction-based factor, with block-grouping.
   contains
      procedure :: initialize => web_preconditioner_initialize
      procedure :: setup => web_preconditioner_setup
      procedure :: solve => web_preconditioner_solve
   end type web_preconditioner

   public :: np, ns, mx, my, neq, nrt
   public :: aa, ee, gg, bb, dprey, dpred, alpha, beta
   public :: algebraic, web_data, web_preconditioner
   public :: cinit, output_header, output, rates, res, root, c1_average

contains

   pure subroutine cinit(pred_ic, c, cdot)
   !! This routine computes and loads the vectors of initial values: the polynomial
   !! profile for the prey, the flat guess `pred_ic` for the predators, and \(\dot{c}\)
   !! from the right-hand sides (zero for the predators).

      real(dp), intent(in) :: pred_ic
         !! Flat initial guess for the predators.
      real(dp), intent(out) :: c(ns, mx, my)
      real(dp), intent(out) :: cdot(ns, mx, my)

      integer :: i, jx, jy
      real(dp) :: argx, argy, r(ns, mx, my), x, y

      do jy = 1, my
         y = (jy - 1)*dy
         argy = 16*y*y*(ay - y)*(ay - y)
         do jx = 1, mx
            x = (jx - 1)*dx
            argx = 16*x*x*(ax - x)*(ax - x)
            do i = 1, np
               c(i, jx, jy) = 10.0_dp + i*argx*argy
            end do
            c(np + 1:ns, jx, jy) = pred_ic
         end do
      end do

      call f(zero, c, cdot, r)
      cdot(np + 1:ns, :, :) = zero

   end subroutine cinit

   impure subroutine output_header(lout)
   !! This routine writes the header of the solution file `lout`: the labels `c(i,jx,jy)`
   !! of the columns.

      integer, intent(in) :: lout

      character(len=16) :: label
      integer :: i, jx, jy

      write (lout, '(a16)', advance='no') 't'
      do i = 1, ns
         do jy = 1, my
            do jx = 1, mx
               write (label, '(a, i0, a, i0, a, i0, a)') 'c(', i, ',', jx, ',', jy, ')'
               write (lout, '(1x, a16)', advance='no') trim(label)
            end do
         end do
      end do
      write (lout, *) ''

   end subroutine output_header

   impure subroutine output(t, c, lout)
   !! This routine writes the time `t` and the values of the individual species
   !! densities as one line to the solution file `lout`.

      real(dp), intent(in) :: t
      real(dp), intent(in) :: c(ns, mx, my)
      integer, intent(in) :: lout

      integer :: i, jx, jy

      write (lout, '(es16.5e3)', advance='no') t
      do i = 1, ns
         do jy = 1, my
            do jx = 1, mx
               write (lout, '(1x, es16.5e3)', advance='no') c(i, jx, jy)
            end do
         end do
      end do
      write (lout, *) ''

   end subroutine output

   impure subroutine res(neq, t, c, cdot, cj, delta, ierr, data)
   !! This routine computes the residuals vector, using subroutine `f` for the right-hand
   !! sides. It saves the interaction rates in the user data, for the preconditioner. (It
   !! is impure for this reason.)

      integer, intent(in) :: neq
      real(dp), intent(in) :: t
      real(dp), intent(in) :: c(neq)
      real(dp), intent(in) :: cdot(neq)
      real(dp), intent(in) :: cj
      real(dp), intent(out) :: delta(neq)
      integer, intent(inout) :: ierr
      type(c_ptr), value :: data

      type(web_data), pointer :: d

      call c_f_pointer(data, d)
      call residual(t, c, cdot, delta, d%r)

   end subroutine res

   pure subroutine residual(t, c, cdot, delta, r)
   !! Residuals of the DAE system: \(\dot{c}_i - f_i\) for the differential components
   !! and \(-f_i\) for the algebraic ones. The interaction rates are returned in `r`.

      real(dp), intent(in) :: t
      real(dp), intent(in) :: c(ns, mx, my)
      real(dp), intent(in) :: cdot(ns, mx, my)
      real(dp), intent(out) :: delta(ns, mx, my)
      real(dp), intent(out) :: r(ns, mx, my)

      call f(t, c, delta, r)
      delta(1:np, :, :) = cdot(1:np, :, :) - delta(1:np, :, :)
      delta(np + 1:ns, :, :) = -delta(np + 1:ns, :, :)

   end subroutine residual

   pure subroutine f(t, c, cdot, r)
   !! This routine computes the right-hand sides of all the equations and returns them in
   !! the array `cdot`. The interaction rates are computed by calls to `rates`, and these
   !! are saved in `r` for later use in preconditioning. The boundary conditions (zero
   !! normal derivative) are imposed by mirroring the neighbor of the boundary points.

      real(dp), intent(in) :: t
      real(dp), intent(in) :: c(ns, mx, my)
      real(dp), intent(out) :: cdot(ns, mx, my)
      real(dp), intent(out) :: r(ns, mx, my)

      integer :: i, ierr, jx, jxl, jxu, jy, jyl, jyu
      real(dp) :: dcxli, dcxui, dcyli, dcyui

      ierr = 0
      do jy = 1, my
         jyu = merge(jy - 1, jy + 1, jy == my)
         jyl = merge(jy + 1, jy - 1, jy == 1)
         do jx = 1, mx
            ! Get interaction rates at one point (x, y).
            call rates(ns, t, jx, jy, c(:, jx, jy), r(:, jx, jy), ierr, c_null_ptr)
            jxu = merge(jx - 1, jx + 1, jx == mx)
            jxl = merge(jx + 1, jx - 1, jx == 1)
            do i = 1, ns
               ! Do differencing in y.
               dcyli = c(i, jx, jy) - c(i, jx, jyl)
               dcyui = c(i, jx, jyu) - c(i, jx, jy)
               ! Do differencing in x.
               dcxli = c(i, jx, jy) - c(i, jxl, jy)
               dcxui = c(i, jxu, jy) - c(i, jx, jy)
               ! Collect terms and load cdot elements.
               cdot(i, jx, jy) = coy(i)*(dcyui - dcyli) + cox(i)*(dcxui - dcxli) &
                                 + r(i, jx, jy)
            end do
         end do
      end do

   end subroutine f

   pure subroutine rates(ns, t, jx, jy, c, rxy, ierr, data)
   !! This routine computes one block of the interaction term of the system, namely block
   !! `(jx, jy)`, for use in the function `f` and in preconditioning. (The arguments are
   !! those of the interface of the reaction-based preconditioners.)

      integer, intent(in) :: ns
      real(dp), intent(in) :: t
      integer, intent(in) :: jx
      integer, intent(in) :: jy
      real(dp), intent(in) :: c(ns)
      real(dp), intent(out) :: rxy(ns)
      integer, intent(inout) :: ierr
         !! Not changed: the rates are defined for all `c`.
      type(c_ptr), value :: data
         !! User data; not used.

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

   impure subroutine web_preconditioner_initialize(self, neq, ierr)
   !! Initializes the reaction-based factor.

      class(web_preconditioner), intent(inout) :: self
      integer, intent(in) :: neq
      integer, intent(out) :: ierr

      if (self%grouping) then
         call self%rbg%initialize(neq, ierr)
      else
         call self%rbd%initialize(neq, ierr)
      end if

   end subroutine web_preconditioner_initialize

   impure subroutine web_preconditioner_setup(self, system, ierr)
   !! Generates and factorizes the block-diagonal Jacobian corresponding to the reaction
   !! term, with or without block-grouping. The vector `r` of the user data, containing the
   !! current \(R\) vector, is passed as argument `r0`, consistent with the loading of `r` in
   !! subroutine `f`. (`setup` of the factor, instead of `factorize`, would compute it.)

      class(web_preconditioner), intent(inout) :: self
      type(newton_system), intent(inout) :: system
      integer, intent(out) :: ierr

      type(web_data), pointer :: d

      call c_f_pointer(system%data, d)
      if (self%grouping) then
         call self%rbg%factorize(system, d%r, ierr)
      else
         call self%rbd%factorize(system, d%r, ierr)
      end if

   end subroutine web_preconditioner_setup

   impure subroutine web_preconditioner_solve(self, system, b, ierr)
   !! This routine applies the inverse of a product preconditioner matrix to the vector in
   !! the array `b`. Depending on the flag `jpre`, this involves a call to `gauss_seidel`,
   !! for the inverse of the spatial factor, and/or a call to `rbd%solve` or `rbg%solve`
   !! for the inverse of the reaction-based factor
   !! \(c_J I_d - \partial R / \partial y \), without or with block-grouping. The array `b`
   !! is overwritten with the solution.

      class(web_preconditioner), intent(inout) :: self
      type(newton_system), intent(inout) :: system
      real(dp), intent(inout) :: b(system%neq)
      integer, intent(out) :: ierr

      real(dp) :: hl0

      ierr = 0
      hl0 = one/system%cj

      if (self%jpre == 2 .or. self%jpre == 3) call gauss_seidel(hl0, b)

      if (self%jpre /= 2) then
         if (self%grouping) then
            call self%rbg%solve(system, b, ierr)
         else
            call self%rbd%solve(system, b, ierr)
         end if
      end if

      if (self%jpre == 4) call gauss_seidel(hl0, b)

   end subroutine web_preconditioner_solve

   pure subroutine gauss_seidel(hl0, z)
   !! This routine provides the inverse of the spatial factor for a product preconditioner
   !! in an ns-species reaction-diffusion problem. It performs `itmax` Gauss-Seidel
   !! iterations to compute an approximation to \(A_S^{-1} z\), where
   !! \(A_S = I - h_{l0} J_d \), and \(J_d\) represents the diffusion contributions to
   !! the Jacobian. The solution vector is returned in `z`.
   !!
   !! The matrix is written as \(A = D - L - U\). The iteration increment `x` is
   !! computed by `x = (D^-1 U) x` and `x = (I - D^-1 L)^-1 x`, with the boundary points
   !! having one neighbor less (and the coefficients of the mirrored neighbor doubled).

      real(dp), intent(in) :: hl0
      real(dp), intent(inout) :: z(ns, mx, my)

      integer, parameter :: itmax = 5
      integer :: i, iter, jx, jy
      real(dp) :: elamda, beta1(ns), gamma1(ns), beta2(ns), gamma2(ns), dinv(ns)
      real(dp) :: bl, br, gd, gu, x(ns, mx, my)

      ! Load the local arrays beta1, beta2, gamma1, gamma2 and dinv.
      do i = 1, ns
         elamda = one/(one + 2*hl0*(cox(i) + coy(i)))
         beta1(i) = hl0*cox(i)*elamda
         beta2(i) = 2*beta1(i)
         gamma1(i) = hl0*coy(i)*elamda
         gamma2(i) = 2*gamma1(i)
         dinv(i) = elamda
      end do

      ! Load x with (D^-1)*z for the first iteration; z accumulates the increments.
      do jy = 1, my
         do jx = 1, mx
            do i = 1, ns
               x(i, jx, jy) = dinv(i)*z(i, jx, jy)
               z(i, jx, jy) = zero
            end do
         end do
      end do

      do iter = 1, itmax

         ! Calculate (D^-1)*U*x.
         if (iter > 1) then
            do jy = 1, my
               do jx = 1, mx
                  do i = 1, ns
                     br = merge(beta2(i), beta1(i), jx == 1)
                     gu = merge(gamma2(i), gamma1(i), jy == 1)
                     if (jx < mx .and. jy < my) then
                        x(i, jx, jy) = br*x(i, jx + 1, jy) + gu*x(i, jx, jy + 1)
                     else if (jx < mx) then
                        x(i, jx, jy) = br*x(i, jx + 1, jy)
                     else if (jy < my) then
                        x(i, jx, jy) = gu*x(i, jx, jy + 1)
                     else
                        x(i, jx, jy) = zero
                     end if
                  end do
               end do
            end do
         end if

         ! Calculate [(I - (D^-1)*L)]^-1 * x.
         do jy = 1, my
            do jx = 1, mx
               do i = 1, ns
                  bl = merge(beta2(i), beta1(i), jx == mx)
                  gd = merge(gamma2(i), gamma1(i), jy == my)
                  if (jx > 1) x(i, jx, jy) = x(i, jx, jy) + bl*x(i, jx - 1, jy)
                  if (jy > 1) x(i, jx, jy) = x(i, jx, jy) + gd*x(i, jx, jy - 1)
               end do
            end do
         end do

         ! Add the increment x to z.
         z = z + x

      end do

   end subroutine gauss_seidel

   pure function c1_average(c) result(c1ave)
   !! This function computes the spatial average value of \(c_1\).

      real(dp), intent(in) :: c(ns, mx, my)
      real(dp) :: c1ave

      integer :: jx, jy
      real(dp) :: total

      total = zero
      do jy = 1, my
         do jx = 1, mx
            total = total + c(1, jx, jy)
         end do
      end do

      c1ave = total/(mx*my)

   end function c1_average

   pure subroutine root(neq, t, c, cdot, nroots, rval, ierr, data)
   !! Roots routine: the average of \(c_1\) minus 20.

      integer, intent(in) :: neq
      real(dp), intent(in) :: t
      real(dp), intent(in) :: c(neq)
      real(dp), intent(in) :: cdot(neq)
      integer, intent(in) :: nroots
      real(dp), intent(out) :: rval(nroots)
      integer, intent(inout) :: ierr
      type(c_ptr), value :: data

      rval(1) = c1_average(c) - 20.0_dp

   end subroutine root

end module web_m

program example_web
!! Example program for [[daskr]]:
!! DAE system derived from \(s\)-species interaction PDE in 2 dimensions.
!!
!! This program solves a DAE system that arises from a system of partial differential
!! equations. The PDE system is a food web population model, with predator-prey
!! interaction and diffusion on the unit square in two dimensions. The dependent variable
!! vector is:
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
!! The number of species is \(s = 2 p\), with the first \(p\) being prey and the last
!! \(p\) being predators. The coefficients \(a_{ij}\), \(b_i\), \(d_i\) are:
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
!! The parameters of the problem (\(a, e, g, b, \alpha, \beta, d_{prey}, d_{pred}\) and
!! the mesh) are named constants of the module `web_m`.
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
!! * The spatial factor uses a fixed number of Gauss-Seidel iterations based on the
!!   diffusion terms only.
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
!! preconditioner of this program, the type `web_preconditioner`, has them as components, and
!! combines them with the spatial factor. The interaction rates that `res` saves for the
!! preconditioner are in the user data (the derived type `web_data`), which reach the
!! procedures as a `type(c_ptr)` (`c_loc` in the program, `c_f_pointer` in the procedures).
!! The initial values are made consistent with `correct_initial`; the integration then
!! starts from them.
!!
!! Two output files are written: `example_web_d.out` with the problem description and
!! performance statistics, and `example_web_c.out` with the solution at the output times.
!! The solution file is written only in the case of the direct method.
!!
!! **References**
!!
!! 1. Peter N. Brown and Alan C. Hindmarsh, "Reduced Storage Matrix Methods in Stiff ODE
!!    Systems", J. Appl. Math. & Comp., 31 (1989), pp. 40-91.
!! 2. Peter N. Brown, Alan C. Hindmarsh, and Linda R. Petzold, "Using Krylov Methods in
!!    the Solution of Large-Scale Differential-Algebraic Systems", SIAM J. Sci. Comput.,
!!    15 (1994), pp. 1467-1488.
!! 3. Peter N. Brown, Alan C. Hindmarsh, and Linda R. Petzold, "Consistent Initial
!!    Condition Calculation for Differential-Algebraic Systems", LLNL Report
!!    UCRL-JC-122175, August 1995; SIAM J. Sci. Comput., 19 (1998), pp. 1495 - 1512.

   use iso_c_binding, only: c_loc
   use iso_fortran_env, only: int64, real64
   use daskr, only: banded_solver, daskr_config, daskr_solver, daskr_statistics, &
                    daskr_status, krylov_solver, rbd_preconditioner, &
                    rbg_preconditioner, DASKR_IC_ALGEBRAIC, DASKR_ROOT_FOUND
   use web_m, only: aa, algebraic, alpha, bb, beta, dpred, dprey, ee, gg, mx, my, neq, &
                    np, nrt, ns, web_data, web_preconditioner, c1_average, cinit, output, &
                    output_header, rates, res, root
   implicit none
   integer, parameter :: dp = real64
   real(dp), parameter :: zero = 0.0_dp
   real(dp), parameter :: one = 1.0_dp

   integer, parameter :: nout = 18
   integer :: iout, jroot(nrt), ldout, lcout, meth, ng, nxg, nyg
   integer(int64) :: nli_prev, nni_prev
   real(dp) :: c(neq), cdot(neq), pred_ic, t, tout
   type(web_data), target :: d
   type(web_preconditioner) :: preconditioner
   type(daskr_config) :: config
   type(daskr_solver) :: solver
   type(daskr_status) :: status
   type(daskr_statistics) :: stats

   ! Open output files.
   open (newunit=ldout, file='example_web_d.out', action='write', position='rewind')
   open (newunit=lcout, file='example_web_c.out', action='write', position='rewind')

   write (ldout, '(a, /)') 'example_web: example program for DASKR'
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
   config%algebraic = algebraic
   config%exclude_algebraic = .true.

   write (ldout, '(/, a, e10.2, a, e10.2)') &
      'Tolerance parameters: RTOL =', config%rtol(1), '  ATOL =', config%atol(1)
   write (ldout, '(a)') &
      'Internal I.C. calculation: on'
   write (ldout, '(a, e10.2)') &
      'Predator I.C. guess =', pred_ic
   write (ldout, '(a)') &
      'Alternate error test: on'

   ! Loop over method options:
   ! meth = 0 means use the direct method (banded).
   ! meth = 1 means use the Krylov method without block-grouping in the reaction-based
   !          factor in the preconditioner.
   ! meth = 2 means use the Krylov method with block-grouping in the reaction-based
   !          factor in the preconditioner.
   do meth = 0, 2

      preconditioner%grouping = meth == 2

      if (meth == 0) then
         write (ldout, '(/, 80("."), //, a)') 'Linear solver method: direct (banded)'
      else
         write (ldout, '(/, 80("."), //, a)') 'Linear solver method: Krylov'
      end if

      ! In the case of the direct method, the matrix is banded. The iteration matrix is
      ! approximated by difference quotients, since there is no routine `jac`.
      if (meth == 0) then
         write (ldout, '(a, i4)') &
            'Difference-quotient banded Jacobian, half-bandwidths =', mx*ns
      end if

      ! In the case of the Krylov method, set and print various preconditioner parameters.
      if (meth > 0) then

         ! First set the preconditioner choice jpre.
         !  jpre = 1 means reaction-only (block-diagonal) factor A_R
         !  jpre = 2 means spatial factor (Gauss-Seidel) A_S
         !  jpre = 3 means A_S * A_R
         !  jpre = 4 means A_R * A_S
         preconditioner%jpre = 3
         write (ldout, '(a, i3)') 'Preconditioner flag is JPRE =', preconditioner%jpre
         write (ldout, '(a)') &
            '(1 = reaction factor A_R, 2 = spatial factor A_S, 3 = A_S*A_R, 4 = A_R*A_S)'

         ! Set the 2D mesh parameters and block-grouping data of the reaction-based
         ! preconditioner (the differential components are the first `np` of each block).
         if (.not. preconditioner%grouping) then
            preconditioner%rbd = rbd_preconditioner(mx, my, ns, np, rates)
            write (ldout, '(a)') 'No block-grouping in reaction factor'
         else
            nxg = 5
            nyg = 5
            ng = nxg*nyg
            preconditioner%rbg = rbg_preconditioner(mx, my, ns, np, nxg, nyg, rates)
            write (ldout, '(a)') 'Block-grouping in reaction factor'
            write (ldout, '(a, i5, a, i3, a, i3, a)') &
               'Number of groups =', ng, ' (NGX by NGY, NGX =', nxg, ',  NGY =', nyg, ')'
         end if
      end if

      ! Set the initial t and tout, and set the initial values.
      t = zero
      tout = 1.0e-8_dp
      call cinit(pred_ic, c, cdot)

      ! Give the problem, the linear solver and the user data (a C pointer); check the
      ! configuration, and allocate. Then set the initial point.
      if (meth == 0) then
         status = solver%initialize(res, neq, config, roots=root, nroots=nrt, &
                                    linear_solver=banded_solver(ml=mx*ns, mu=mx*ns), &
                                    data=c_loc(d))
      else
         status = solver%initialize(res, neq, config, roots=root, nroots=nrt, &
                                    linear_solver=krylov_solver(preconditioner), &
                                    data=c_loc(d))
      end if
      if (.not. status%ok()) error stop trim(status%message())
      status = solver%start(t, c, cdot)
      if (.not. status%ok()) error stop trim(status%message())

      ! Header of the solution file (direct method only) and of the table of the
      ! performance data.
      if (meth == 0) call output_header(lcout)
      write (ldout, '(/10x, a)') &
         't      <c1>  NSTEP   NRE   NNI   NLI   NPE    NQ          H    AVLIN'

      ! Calculate the initial values only (`correct_initial`), and report them. The
      ! integration then starts from the computed values, with the initial tout; it does
      ! not compute them again. The iterations of this calculation are counted in the
      ! first output interval below.
      nni_prev = 0
      nli_prev = 0
      status = solver%correct_initial(tout, c, cdot)
      if (.not. status%ok()) error stop trim(status%message())
      call report()

      ! Loop over output times and call the solver. At each output time, print average c1
      ! value and performance data. If a root was found, we flag this, and call the solver
      ! again.
      do iout = 1, nout

         do
            status = solver%solve(tout, t, c, cdot, roots=jroot)

            call report()
            stats = solver%statistics()
            nni_prev = stats%nni
            nli_prev = stats%nli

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

      end do

      stats = solver%statistics()

      write (ldout, '(//a)') 'Final statistics for this run..'
      write (ldout, '(a, i5)') 'Number of time steps              =', stats%nst
      write (ldout, '(a, i5)') 'Number of residual evaluations    =', stats%nre
      write (ldout, '(a, i5)') 'Number of root fn. evaluations    =', stats%nrte
      write (ldout, '(a, i5)') 'Number of Jac. or prec. evals.    =', stats%nje
      write (ldout, '(a, i5)') 'Number of preconditioner solves   =', stats%nps
      write (ldout, '(a, i5)') 'Number of nonlinear iterations    =', stats%nni
      write (ldout, '(a, i5)') 'Number of linear iterations       =', stats%nli
      write (ldout, '(a, f8.4)') 'Average Krylov subspace dimension =', &
         average_krylov_dimension(stats%nli, stats%nni)
      write (ldout, '(i3, a, i5, a)') &
         stats%ncfn, ' nonlinear conv. failures,', stats%ncfl, ' linear conv. failures'

      if (.not. status%ok()) error stop 1

   end do

   close (unit=ldout)
   close (unit=lcout)

contains

   impure subroutine report()
   !! Writes one line of performance data for the point `t, c` just reached (and, with the
   !! direct method, one line of the solution file). The average Krylov subspace
   !! dimension is that of the iterations since the last output time (`nni_prev`,
   !! `nli_prev`).

      real(dp) :: avlin

      stats = solver%statistics()
      avlin = zero
      if (stats%nni > nni_prev) &
         avlin = average_krylov_dimension(stats%nli - nli_prev, stats%nni - nni_prev)

      if (meth == 0) call output(t, c, lcout)

      write (ldout, '(e11.5, f10.5, i7, i6, i6, i6, i6, i6, e11.2, f9.4)') &
         t, c1_average(c), stats%nst, stats%nre, stats%nni, stats%nli, stats%nje, &
         stats%order_last, stats%h_last, avlin

   end subroutine report

   pure function average_krylov_dimension(nli, nni) result(avdim)
   !! Ratio of the number of linear to nonlinear iterations (0 if there are none).

      integer(int64), intent(in) :: nli
      integer(int64), intent(in) :: nni
      real(dp) :: avdim

      avdim = zero
      if (nni > 0) avdim = real(nli, dp)/nni

   end function average_krylov_dimension

end program example_web
