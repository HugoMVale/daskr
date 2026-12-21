!-----------------------------------------------------------------------------------------
! Adapted from original Fortran code in `original/examples/dwebilu.f`
!-----------------------------------------------------------------------------------------

module webilu_par
   !! Common set of parameters for [[example_webilu]].

   use daskr_kinds, only: dp, one
   implicit none

   integer, parameter :: np = 1, ns = 2*np, mx = 20, my = mx, mxns = mx*ns
   real(dp), parameter :: pi = 4*atan(one)

   real(dp) :: aa, ee, gg, bb, dprey, dpred
   real(dp) :: acoef(ns, ns), alpha, ax, ay, bcoef(ns), beta, cox(ns), coy(ns), &
               diff(ns), dx, dy

contains

   impure subroutine setpar()
   !! This routine sets the basic problem parameters which are passed to the various
   !! routines via the module [[webilu_par]].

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
      beta = 1e2_dp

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

end module webilu_par

module webilu_m
   !! Procedures for [[example_webilu]].

   use, intrinsic :: iso_c_binding, only: c_f_pointer, c_ptr
   use daskr_kinds, only: dp, zero, one
   use daskr, only: ilu_preconditioner
   implicit none
   private

   type :: webilu_data
   !! User data: the preconditioner and the work array that `res` fills.
      real(dp), allocatable :: r(:)
         !! The current vector \(R\) of interaction rates, saved by `res` (through `f`).
      type(ilu_preconditioner) :: pre
         !! Sparse incomplete LU preconditioner.
   end type webilu_data

   public :: webilu_data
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

      use webilu_par, only: ax, ay, dx, dy, ns, np, mx, my, mxns

      real(dp), intent(out) :: c(:)
      real(dp), intent(out) :: cdot(:)
      real(dp), intent(in)  :: pred_ic
      real(dp), intent(inout) :: r(:)

      integer :: i, ioff, iyoff, jx, jy, npp1
      real(dp) :: argx, argy, t, x, y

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

      integer :: i, jx, jy

      write (lout, '(/, 1x, 79("-"), /, 30x, a, e16.8, /, 1x, 79("-"))') 'At time t = ', t

      do i = 1, ns
         write (lout, '(a, i2, a)') ' the species c(', i, ') values are '
         do jy = my, 1, -1
            write (lout, '(6(1x, g12.6))') (c(i, jx, jy), jx=1, mx)
         end do
         write (lout, '(1x, 79("-"), /)')
      end do

   end subroutine output

   subroutine res(neq, t, c, cdot, cj, delta, ierr, data)
   !! This routine computes the residuals vector, using subroutine `f` for the right-hand
   !! sides.

      use webilu_par, only: ns, np, mx, my, mxns

      integer, intent(in) :: neq
      real(dp), intent(in) :: t
      real(dp), intent(in) :: c(neq)
      real(dp), intent(in) :: cdot(neq)
      real(dp), intent(in) :: cj
      real(dp), intent(out) :: delta(neq)
      integer, intent(inout) :: ierr
      type(c_ptr), value :: data

      type(webilu_data), pointer :: d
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
   !! are saved in `r`.

      use webilu_par, only: cox, coy, ns, mx, my, mxns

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
   !! This routine computes one block of the interaction term of the system, namely block
   !! `(jx, jy)`.

      use webilu_par, only: alpha, beta, acoef, bcoef, dx, dy, pi, ns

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
   !! Preconditioner setup: the ILU preconditioner evaluates a sparse approximation of the
   !! iteration matrix (by difference quotients of `res`) and computes its incomplete LU
   !! factorization.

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

      type(webilu_data), pointer :: d

      call c_f_pointer(data, d)
      call d%pre%setup(res, data, neq, t, c, cdot, savr, rwt, h, cj, ierr)

   end subroutine psetup

   subroutine psolve(neq, t, c, cdot, savr, rwt, cj, epslin, b, ierr, data)
   !! Preconditioner solve: \(P x = b\), with the incomplete LU factors of the last setup.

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

      type(webilu_data), pointer :: d

      call c_f_pointer(data, d)
      call d%pre%solve(b, rwt, ierr)

   end subroutine psolve

   pure subroutine c1_average(c, c1ave)
   !! This routine computes the spatial average value of \(c_1\).

      use webilu_par, only: mx, my, ns, mxns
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

end module webilu_m

program example_webilu
!! Example program for [[daskr]]:
!! DAE system derived from \(s\)-species interaction PDE in 2 dimensions; solution using
!! the Krylov option with sparse incomplete LU preconditioner.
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
!! The DAE system is solved by [[daskr_solver]] with the preconditioned Krylov method for
!! the linear systems. The preconditioner is a sparse approximation of the iteration
!! matrix. The Jacobian is formed by finite differences of residual values, and is stored
!! in sparse format (compressed sparse row). An incomplete factorization is then performed
!! using the ILUT or ILUTP routine of the SPARSKIT library of Yousef Saad at the
!! University of Minnesota.
!!
!! The preconditioner is an [[ilu_preconditioner]], configured with an [[ilu_options]],
!! which the program keeps in its user data (the derived type `webilu_data`), together
!! with the array in which `res` saves the interaction rates. The procedures `psetup` and
!! `psolve` of the problem call its type-bound procedures `setup` and `solve`. The user
!! data reach the callbacks as a `type(c_ptr)` (`c_loc` in the program, `c_f_pointer` in
!! the callbacks). The initial values are made consistent with `correct_initial`; the
!! integration then starts from them.
!!
!! Two output files are written: `example_webilu_d.out` with the problem description and
!! performance statistics, and `example_webilu_c.out` with solution profiles at selected
!! output times.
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
!!
!! @note
!! [[example_web]] solves the same problem, but with the reaction-based preconditioner.

   use, intrinsic :: iso_c_binding, only: c_loc
   use daskr_kinds, only: dp, zero, one
   use daskr, only: daskr_callbacks, daskr_config, daskr_solver, daskr_statistics, &
                    daskr_status, ilu_options, DASKR_KRYLOV, DASKR_IC_ALGEBRAIC, &
                    DASKR_ROOT_FOUND, ILU_METHOD_ILUTP
   use webilu_par, only: aa, alpha, bb, beta, dpred, dprey, ee, gg, mx, my, np, ns, setpar
   use webilu_m, only: webilu_data, set_algebraic, cinit, output, res, psetup, psolve, &
                       root, c1_average
   implicit none

   integer, parameter :: neq = ns*mx*my, nrt = 1
   integer, parameter :: ml = ns*mx + 1, mu = ml
   integer, parameter :: lenpfac = 10, lenplufac = 2, lfililut = 10, norm_type = 2
   real(dp), parameter :: tolilut = 0.001_dp, permtol = 0.01_dp
   integer :: ierr, iout, jroot(nrt), ldout, lcout, nli, nlidif, nni, nnidif, nout
   real(dp) :: avlin, c1ave, c(neq), cdot(neq), pred_ic, t, tout
   type(ilu_options) :: ilu_opts
   type(webilu_data), target :: d
   type(daskr_callbacks) :: callbacks
   type(daskr_config) :: config
   type(daskr_solver) :: solver
   type(daskr_status) :: status
   type(daskr_statistics) :: stats

   ! The array of the user data in which `res` saves the interaction rates.
   allocate (d%r(neq))

   ! Open output files.
   open (newunit=ldout, file='example_webilu_d.out', action="write", position="rewind")
   open (newunit=lcout, file='example_webilu_c.out', action="write", position="rewind")

   ! Call SETPAR to set basic problem parameters.
   call setpar

   write (ldout, '(a, /)') 'DWEBILU: Example program for DASKR package'
   write (ldout, '(a, i4)') 'Food web problem with NS species, NS =', ns
   write (ldout, '(a, /)') 'Predator-prey interaction and diffusion on a 2-D square'
   write (ldout, '(a, e12.4, a, e12.4, a, e12.4)') &
      'Matrix parameters..  a =', aa, '  e =', ee, '  g =', gg
   write (ldout, '(21x, a, e12.4, /)') 'b parameter =', bb
   write (ldout, '(a, e12.4, a, e12.4, /)') &
      'Diffusion coefficients: dprey =', dprey, '  dpred =', dpred
   write (ldout, '(a, e12.4, a, e12.4, /)') &
      'Rate parameters alpha =', alpha, ' and beta =', beta
   write (ldout, '(a, 2i4, 5x, a, i7, /)') &
      'Mesh dimensions (MX,MY) =', mx, my, ' Total system size is NEQ =', neq
   write (ldout, '(a, /)') 'Root function is R(Y) = average(c1) - 20'

   ! Set the flat initial guess for the predators.
   pred_ic = 1e5_dp

   ! Set the options of the sparse preconditioner and allocate its data: half-bandwidths,
   ! storage (average number of nonzeros per row of J and of the fill-in), the incomplete
   ! factorization (ILUTP with fill-in parameter LFILILUT, drop tolerance TOLILUT and
   ! pivoting tolerance PERMTOL), reordering, scaling by the row norms and scaling of the
   ! columns by the weights. `init` checks the options and allocates the work arrays.
   ilu_opts%ml = ml
   ilu_opts%mu = mu
   ilu_opts%lenpfac = lenpfac
   ilu_opts%lenplufac = lenplufac
   ilu_opts%method = ILU_METHOD_ILUTP
   ilu_opts%lfil = lfililut
   ilu_opts%reorder = .true.
   ilu_opts%row_norm = .true.
   ilu_opts%norm_type = norm_type
   ilu_opts%scale_columns = .true.
   ilu_opts%tolilut = tolilut
   ilu_opts%permtol = permtol
   call d%pre%init(neq, ilu_opts, ierr)
   if (ierr /= 0) error stop 'Illegal options of the preconditioner'

   ! The procedures of the problem, and the user data, which the solver passes to them as
   ! a C pointer.
   callbacks%res => res
   callbacks%psetup => psetup
   callbacks%psolve => psolve
   callbacks%roots => root
   callbacks%data = c_loc(d)

   ! Set the options of the solver:
   ! * the Krylov linear solver, with the preconditioner procedures above,
   ! * the tolerances,
   ! * the internal initial condition calculation (algebraic components of `c` and
   !   differential components of `cdot`), which needs to know which components are
   !   algebraic,
   ! * the alternative error test, on the differential variables only.
   config%linear_solver = DASKR_KRYLOV
   config%rtol = [1e-5_dp]
   config%atol = config%rtol
   config%initial_conditions = DASKR_IC_ALGEBRAIC
   allocate (config%algebraic(neq))
   call set_algebraic(mx, my, ns, np, config%algebraic)
   config%exclude_algebraic = .true.

   write (ldout, '(a, e10.2, a, e10.2, /)') &
      'Tolerance parameters: RTOL =', config%rtol(1), '  ATOL =', config%atol(1)
   write (ldout, '(a)') 'Internal I.C. calculation: on'
   write (ldout, '(a, e10.2, /)') 'Predator I.C. guess =', pred_ic
   write (ldout, '(a, /)') 'Alternate error test: on'

   ! Set NOUT = number of output times.
   nout = 18

   write (ldout, '(a)') 'Linear solver is: Krylov with ILU preconditioner'
   write (ldout, '(a, i3, a)') 'Preconditioner flag is IPREMETH =', ilu_opts%method, &
      '  (1 = ILUT, 2 = ILUTP)'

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

   write (ldout, '(//, 3x, a, 12x, a, 4x, a, 10x, a)') &
      't', 'Ave.c1  NSTEP  NRE  NNI  NLI  NPE  NQ', 'H', 'AVLIN'

   ! Loop over output times and call the solver. At each output time, print average c1
   ! value and performance data.
   ! The first pass, with IOUT = 0, is to calculate initial values only
   ! (`correct_initial`). The integration then starts from the computed values, with
   ! the initial TOUT; it does not compute them again.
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
         if (nnidif > 0) avlin = real(nlidif, dp)/nnidif

         if (mod(iout, 3) == 0) call output(t, c, ns, mx, my, lcout)

         call c1_average(c, c1ave)
         write (ldout, '(e13.5, f10.5, i5, i6, 3i5, i4, e11.2, f9.4)') &
            t, c1ave, stats%nst, stats%nre, nni, nli, stats%nje, stats%order_last, &
            stats%h_last, avlin

         if (status%code == DASKR_ROOT_FOUND) then
            write (ldout, '(15x, a, i3)') '*****   Root found, JROOT =', jroot
         else
            exit
         end if

      end do

      if (.not. status%ok()) then
         write (ldout, '(//a, e12.4//)') ' Final time reached =', t
         write (ldout, '(a)') trim(status%message())
         exit
      end if

      if (tout > 0.9_dp) then
         tout = tout + one
      else
         tout = 10*tout
      end if

      if (iout == 0) then
         tout = 1.0e-8_dp
         nli = 0
         nni = 0
      end if

   end do

   stats = solver%statistics()
   if (stats%nni > 0) avlin = real(stats%nli, dp)/stats%nni

   write (ldout, '(//a)') ' Final statistics for this run..'
   write (ldout, '(a, i5)') ' Number of time steps            =', stats%nst
   write (ldout, '(a, i5)') ' Number of residual evaluations  =', stats%nre
   write (ldout, '(a, i5)') ' Number of res. evals. for prec. =', d%pre%nre
   write (ldout, '(a, i5)') ' Number of root fn. evaluations  =', stats%nrte
   write (ldout, '(a, i5)') ' Number of Jac. or prec. evals.  =', stats%nje
   write (ldout, '(a, i5)') ' Number of preconditioner solves =', stats%nps
   write (ldout, '(a, i5)') ' Number of nonlinear iterations  =', stats%nni
   write (ldout, '(a, i5)') ' Number of linear iterations     =', stats%nli
   write (ldout, '(a, f8.4)') ' Average Krylov subspace dimension =', avlin
   write (ldout, '(i3, a, i5, a)') &
      stats%ncfn, ' nonlinear conv. failures,', stats%ncfl, ' linear conv. failures'

   close (unit=ldout)
   close (unit=lcout)

end program example_webilu
