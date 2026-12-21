module web_ilu_m
!! Constants and procedures of [[example_web_ilu]].

   use iso_c_binding, only: c_f_pointer, c_ptr
   use iso_fortran_env, only: real64
   use daskr, only: ilu_preconditioner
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
   integer, parameter :: mx = 20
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
   real(dp), parameter :: beta = 1e2_dp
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

   type :: web_ilu_data
   !! User data: the preconditioner.
      type(ilu_preconditioner) :: pre
         !! Sparse incomplete LU preconditioner.
   end type web_ilu_data

   public :: ns, mx, my, neq, nrt
   public :: aa, ee, gg, bb, dprey, dpred, alpha, beta
   public :: algebraic, web_ilu_data
   public :: cinit, output, res, psetup, psolve, root, c1_average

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
      real(dp) :: argx, argy, x, y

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

      call f(zero, c, cdot)
      cdot(np + 1:ns, :, :) = zero

   end subroutine cinit

   impure subroutine output(t, c, lout)
   !! This routine prints the values of the individual species densities at the current
   !! time `t`, to the logical unit `lout`.

      real(dp), intent(in) :: t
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

   pure subroutine res(neq, t, c, cdot, cj, delta, ierr, data)
   !! This routine computes the residuals vector, using subroutine `f` for the right-hand
   !! sides.

      integer, intent(in) :: neq
      real(dp), intent(in) :: t
      real(dp), intent(in) :: c(neq)
      real(dp), intent(in) :: cdot(neq)
      real(dp), intent(in) :: cj
      real(dp), intent(out) :: delta(neq)
      integer, intent(inout) :: ierr
      type(c_ptr), value :: data

      call residual(t, c, cdot, delta)

   end subroutine res

   pure subroutine residual(t, c, cdot, delta)
   !! Residuals of the DAE system: \(\dot{c}_i - f_i\) for the differential components
   !! and \(-f_i\) for the algebraic ones.

      real(dp), intent(in) :: t
      real(dp), intent(in) :: c(ns, mx, my)
      real(dp), intent(in) :: cdot(ns, mx, my)
      real(dp), intent(out) :: delta(ns, mx, my)

      call f(t, c, delta)
      delta(1:np, :, :) = cdot(1:np, :, :) - delta(1:np, :, :)
      delta(np + 1:ns, :, :) = -delta(np + 1:ns, :, :)

   end subroutine residual

   pure subroutine f(t, c, cdot)
   !! This routine computes the right-hand sides of all the equations and returns them in
   !! the array `cdot`. The interaction rates of each mesh point are computed by `rates`.
   !! The boundary conditions (zero normal derivative) are imposed by mirroring the
   !! neighbor of the boundary points.

      real(dp), intent(in) :: t
      real(dp), intent(in) :: c(ns, mx, my)
      real(dp), intent(out) :: cdot(ns, mx, my)

      integer :: i, jx, jxl, jxu, jy, jyl, jyu
      real(dp) :: dcxli, dcxui, dcyli, dcyui, r(ns)

      do jy = 1, my
         jyu = merge(jy - 1, jy + 1, jy == my)
         jyl = merge(jy + 1, jy - 1, jy == 1)
         do jx = 1, mx
            ! Get interaction rates at one point (x, y).
            call rates(t, jx, jy, c(:, jx, jy), r)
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
               cdot(i, jx, jy) = coy(i)*(dcyui - dcyli) + cox(i)*(dcxui - dcxli) + r(i)
            end do
         end do
      end do

   end subroutine f

   pure subroutine rates(t, jx, jy, c, rxy)
   !! This routine computes one block of the interaction term of the system, namely block
   !! `(jx, jy)`.

      real(dp), intent(in) :: t
      integer, intent(in) :: jx
      integer, intent(in) :: jy
      real(dp), intent(in) :: c(ns)
      real(dp), intent(out) :: rxy(ns)

      integer :: i
      real(dp) :: fac, x, y

      y = (jy - 1)*dy
      x = (jx - 1)*dx
      fac = one + alpha*x*y + beta*sin(4*pi*x)*sin(4*pi*y)

      rxy = zero
      do i = 1, ns
         rxy = rxy + c(i)*acoef(:, i)
      end do

      do i = 1, ns
         rxy(i) = c(i)*(bcoef(i)*fac + rxy(i))
      end do

   end subroutine rates

   impure subroutine psetup(neq, t, c, cdot, savr, rwt, h, cj, ierr, data)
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

      type(web_ilu_data), pointer :: d

      call c_f_pointer(data, d)
      call d%pre%setup(res, data, neq, t, c, cdot, savr, rwt, h, cj, ierr)

   end subroutine psetup

   impure subroutine psolve(neq, t, c, cdot, savr, rwt, cj, epslin, b, ierr, data)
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

      type(web_ilu_data), pointer :: d

      call c_f_pointer(data, d)
      call d%pre%solve(b, rwt, ierr)

   end subroutine psolve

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

   pure subroutine root(neq, t, c, cdot, nroots, rval, data)
   !! Roots routine: the average of \(c_1\) minus 20.

      integer, intent(in) :: neq
      real(dp), intent(in) :: t
      real(dp), intent(in) :: c(neq)
      real(dp), intent(in) :: cdot(neq)
      integer, intent(in) :: nroots
      real(dp), intent(out) :: rval(nroots)
      type(c_ptr), value :: data

      rval(1) = c1_average(c) - 20.0_dp

   end subroutine root

end module web_ilu_m

program example_web_ilu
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
!! The parameters of the problem (\(a, e, g, b, \alpha, \beta, d_{prey}, d_{pred}\) and
!! the mesh) are named constants of the module `web_ilu_m`.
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
!! which the program keeps in its user data (the derived type `web_ilu_data`). The
!! procedures `psetup` and `psolve` of the problem call its type-bound procedures `setup`
!! and `solve`. The user data reach the callbacks as a `type(c_ptr)` (`c_loc` in the
!! program, `c_f_pointer` in the callbacks). The initial values are made consistent with
!! `correct_initial`; the integration then starts from them.
!!
!! Two output files are written: `example_web_ilu_d.out` with the problem description and
!! performance statistics, and `example_web_ilu_c.out` with solution profiles at selected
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

   use iso_c_binding, only: c_loc
   use iso_fortran_env, only: real64
   use daskr, only: daskr_callbacks, daskr_config, daskr_solver, daskr_statistics, &
                    daskr_status, ilu_options, DASKR_KRYLOV, DASKR_IC_ALGEBRAIC, &
                    DASKR_ROOT_FOUND, ILU_METHOD_ILUTP
   use web_ilu_m, only: aa, algebraic, alpha, bb, beta, dpred, dprey, ee, gg, mx, my, &
                        neq, nrt, ns, web_ilu_data, c1_average, cinit, output, psetup, &
                        psolve, res, root
   implicit none
   integer, parameter :: dp = real64
   real(dp), parameter :: zero = 0.0_dp
   real(dp), parameter :: one = 1.0_dp

   integer, parameter :: nout = 18
   integer :: ierr, iout, jroot(nrt), ldout, lcout, nli_prev, nni_prev
   real(dp) :: c(neq), cdot(neq), pred_ic, t, tout
   type(ilu_options) :: ilu_opts
   type(web_ilu_data), target :: d
   type(daskr_callbacks) :: callbacks
   type(daskr_config) :: config
   type(daskr_solver) :: solver
   type(daskr_status) :: status
   type(daskr_statistics) :: stats

   ! Open output files.
   open (newunit=ldout, file='example_web_ilu_d.out', action='write', position='rewind')
   open (newunit=lcout, file='example_web_ilu_c.out', action='write', position='rewind')

   write (ldout, '(a, /)') 'example_web_ilu: example program for DASKR'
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
   ! factorization (ILUTP with fill-in parameter `lfil`, drop tolerance `tolilut` and
   ! pivoting tolerance `permtol`), reordering, scaling by the row norms and scaling of
   ! the columns by the weights. `init` checks the options and allocates the work arrays.
   ilu_opts%ml = ns*mx + 1
   ilu_opts%mu = ns*mx + 1
   ilu_opts%lenpfac = 10
   ilu_opts%lenplufac = 2
   ilu_opts%method = ILU_METHOD_ILUTP
   ilu_opts%lfil = 10
   ilu_opts%reorder = .true.
   ilu_opts%row_norm = .true.
   ilu_opts%norm_type = 2
   ilu_opts%scale_columns = .true.
   ilu_opts%tolilut = 0.001_dp
   ilu_opts%permtol = 0.01_dp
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
   config%algebraic = algebraic
   config%exclude_algebraic = .true.

   write (ldout, '(a, e10.2, a, e10.2, /)') &
      'Tolerance parameters: RTOL =', config%rtol(1), '  ATOL =', config%atol(1)
   write (ldout, '(a)') 'Internal I.C. calculation: on'
   write (ldout, '(a, e10.2, /)') 'Predator I.C. guess =', pred_ic
   write (ldout, '(a, /)') 'Alternate error test: on'
   write (ldout, '(a)') 'Linear solver is: Krylov with ILU preconditioner'
   write (ldout, '(a, i3, a)') 'Preconditioner flag is IPREMETH =', ilu_opts%method, &
      '  (1 = ILUT, 2 = ILUTP)'

   ! Set the initial t and tout, and set the initial values.
   t = zero
   tout = 1.0e-8_dp
   call cinit(pred_ic, c, cdot)

   ! Check the configuration, allocate the solver, and set the initial point.
   status = solver%initialize(callbacks, neq, config, nroots=nrt)
   if (.not. status%ok()) error stop trim(status%message())
   status = solver%start(t, c, cdot)
   if (.not. status%ok()) error stop trim(status%message())

   write (ldout, '(//, 3x, a, 12x, a, 4x, a, 10x, a)') &
      't', 'Ave.c1  NSTEP  NRE  NNI  NLI  NPE  NQ', 'H', 'AVLIN'

   ! Calculate the initial values only (`correct_initial`), and report them. The
   ! integration then starts from the computed values, with the initial tout; it does not
   ! compute them again. The iterations of this calculation are counted in the first
   ! output interval below.
   nni_prev = 0
   nli_prev = 0
   status = solver%correct_initial(tout, c, cdot)
   if (.not. status%ok()) error stop trim(status%message())
   call report(0)

   ! Loop over output times and call the solver. At each output time, print average c1
   ! value and performance data. If a root was found, we flag this, and call the solver
   ! again.
   do iout = 1, nout

      do
         status = solver%solve(tout, t, c, cdot, roots=jroot)

         call report(iout)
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
         write (ldout, '(//a, e12.4//)') ' Final time reached =', t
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

   write (ldout, '(//a)') ' Final statistics for this run..'
   write (ldout, '(a, i5)') ' Number of time steps            =', stats%nst
   write (ldout, '(a, i5)') ' Number of residual evaluations  =', stats%nre
   write (ldout, '(a, i5)') ' Number of res. evals. for prec. =', d%pre%nre
   write (ldout, '(a, i5)') ' Number of root fn. evaluations  =', stats%nrte
   write (ldout, '(a, i5)') ' Number of Jac. or prec. evals.  =', stats%nje
   write (ldout, '(a, i5)') ' Number of preconditioner solves =', stats%nps
   write (ldout, '(a, i5)') ' Number of nonlinear iterations  =', stats%nni
   write (ldout, '(a, i5)') ' Number of linear iterations     =', stats%nli
   write (ldout, '(a, f8.4)') ' Average Krylov subspace dimension =', &
      average_krylov_dimension(stats%nli, stats%nni)
   write (ldout, '(i3, a, i5, a)') &
      stats%ncfn, ' nonlinear conv. failures,', stats%ncfl, ' linear conv. failures'

   close (unit=ldout)
   close (unit=lcout)

contains

   impure subroutine report(iout)
   !! Writes one line of performance data (and every third time the solution profiles),
   !! for the point `t, c` just reached. The average Krylov subspace dimension is that of
   !! the iterations since the last output time (`nni_prev`, `nli_prev`).

      integer, intent(in) :: iout

      real(dp) :: avlin

      stats = solver%statistics()
      avlin = zero
      if (stats%nni > nni_prev) &
         avlin = average_krylov_dimension(stats%nli - nli_prev, stats%nni - nni_prev)

      if (mod(iout, 3) == 0) call output(t, c, lcout)

      write (ldout, '(e13.5, f10.5, i5, i6, 3i5, i4, e11.2, f9.4)') &
         t, c1_average(c), stats%nst, stats%nre, stats%nni, stats%nli, stats%nje, &
         stats%order_last, stats%h_last, avlin

   end subroutine report

   pure function average_krylov_dimension(nli, nni) result(avdim)
   !! Ratio of the number of linear to nonlinear iterations (0 if there are none).

      integer, intent(in) :: nli
      integer, intent(in) :: nni
      real(dp) :: avdim

      avdim = zero
      if (nni > 0) avdim = real(nli, dp)/nni

   end function average_krylov_dimension

end program example_web_ilu
