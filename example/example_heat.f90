!-----------------------------------------------------------------------------------------
! Adapted from original Fortran code in `original/examples/dheat.f`
!-----------------------------------------------------------------------------------------

module heat_m
!! Procedures for [[example_heat]].

   use, intrinsic :: iso_c_binding, only: c_f_pointer, c_ptr
   use daskr_kinds, only: dp, zero, one
   use daskr, only: banded_preconditioner, res_t
   implicit none
   private

   integer, parameter :: nrt = 2

   type :: heat_data
   !! User data: the parameters of the problem and the preconditioner.
      integer :: m = 0
         !! Number of interior points in each direction.
      integer :: neq = 0
         !! Problem size.
      real(dp) :: dx = zero
         !! Mesh spacing.
      real(dp) :: coeff = zero
         !! Coefficient \(1/\Delta x^2\).
      type(banded_preconditioner) :: pre
         !! Banded preconditioner.
   end type heat_data

   public :: nrt, heat_data
   public :: uinit, res, root, psetup, psolve

contains

   pure subroutine uinit(d, u, udot)
   !! This routine computes and loads the vector of initial values.
   !! The initial \(u\) values are given by the polynomial:
   !!
   !! $$ u = 16 x (1-x) y (1-y) $$
   !!
   !! The initial \(\dot{u}\) values are set to zero; ([[daskr_solver]] corrects these
   !! during the first time step).

      type(heat_data), intent(in) :: d
      real(dp), intent(out) :: u(:)
      real(dp), intent(out) :: udot(:)

      integer :: i, ioff, j, k, m
      real(dp) :: dx, xj, yk

      m = d%m
      dx = d%dx

      do k = 0, m + 1
         yk = k*dx
         ioff = (m + 2)*k
         do j = 0, m + 1
            xj = j*dx
            i = ioff + j + 1
            u(i) = 16*xj*(one - xj)*yk*(one - yk)
         end do
      end do

      udot = zero

   end subroutine uinit

   subroutine res(neq, t, u, udot, cj, delta, ierr, data)
   !! User-defined residuals routine.
   !! It computes the residuals for the 2D discretized heat equation, with zero boundary
   !! values.

      integer, intent(in) :: neq
      real(dp), intent(in) :: t
      real(dp), intent(in) :: u(neq)
      real(dp), intent(in) :: udot(neq)
      real(dp), intent(in) :: cj
      real(dp), intent(out) :: delta(neq)
      integer, intent(inout) :: ierr
      type(c_ptr), value :: data

      type(heat_data), pointer :: d
      integer :: i, ioff, j, k, m, m2
      real(dp) :: coeff, temx, temy

      ! Recover the problem constants from the user data.
      call c_f_pointer(data, d)
      m = d%m
      coeff = d%coeff
      m2 = m + 2

      ! Load U into DELTA, in order to set boundary values.
      delta = u

      ! Loop over interior points, and load residual values.
      do k = 1, m
         ioff = m2*k
         do j = 1, m
            i = ioff + j + 1
            temx = u(i - 1) + u(i + 1)
            temy = u(i - m2) + u(i + m2)
            delta(i) = udot(i) - (temx + temy - 4*u(i))*coeff
         end do
      end do

   end subroutine res

   subroutine root(neq, t, u, udot, nroots, rval, data)
   !! User-defined roots routine.

      integer, intent(in) :: neq
      real(dp), intent(in) :: t
      real(dp), intent(in) :: u(neq)
      real(dp), intent(in) :: udot(neq)
      integer, intent(in) :: nroots
      real(dp), intent(out) :: rval(nroots)
      type(c_ptr), value :: data

      real(dp) :: umax

      umax = maxval(u)
      rval(1) = umax - 0.1_dp
      rval(2) = umax - 0.01_dp

   end subroutine root

   subroutine psetup(neq, t, u, udot, savr, rwt, h, cj, ierr, data)
   !! Preconditioner setup: the banded preconditioner evaluates and factorizes a banded
   !! approximation of the iteration matrix.

      integer, intent(in) :: neq
      real(dp), intent(in) :: t
      real(dp), intent(in) :: u(neq)
      real(dp), intent(in) :: udot(neq)
      real(dp), intent(in) :: savr(neq)
      real(dp), intent(in) :: rwt(neq)
      real(dp), intent(in) :: h
      real(dp), intent(in) :: cj
      integer, intent(inout) :: ierr
      type(c_ptr), value :: data

      type(heat_data), pointer :: d

      call c_f_pointer(data, d)
      call d%pre%setup(res, data, neq, t, u, udot, savr, rwt, h, cj, ierr)

   end subroutine psetup

   subroutine psolve(neq, t, u, udot, savr, rwt, cj, epslin, b, ierr, data)
   !! Preconditioner solve: \(P x = b\), with the factors of the last setup.

      integer, intent(in) :: neq
      real(dp), intent(in) :: t
      real(dp), intent(in) :: u(neq)
      real(dp), intent(in) :: udot(neq)
      real(dp), intent(in) :: savr(neq)
      real(dp), intent(in) :: rwt(neq)
      real(dp), intent(in) :: cj
      real(dp), intent(in) :: epslin
      real(dp), intent(inout) :: b(neq)
      integer, intent(inout) :: ierr
      type(c_ptr), value :: data

      type(heat_data), pointer :: d

      call c_f_pointer(data, d)
      call d%pre%solve(b, ierr)

   end subroutine psolve

end module heat_m

program example_heat
!! Example program for [[daskr]]:
!! DAE system derived from the discretized heat equation on a square; solution  using the
!! Krylov option with banded preconditioner.
!!
!! This program solves a DAE system that arises from the heat equation,
!!
!! $$ \frac{\partial u}{\partial t} =
!! \frac{\partial^2 u}{\partial x^2} + \frac{\partial^2 u}{\partial y^2} $$
!!
!! posed on the 2D unit square \(0 \le x,y \le y\) with zero Dirichlet boundary conditions.
!! An \((M+2)^2\) mesh is set on the square, with uniform spacing \(\Delta x = \Delta y = 1/(M+1)\).
!! The spatial deriviatives are represented by standard central finite difference
!! approximations. At each interior point of the mesh, the discretized PDE becomes an ODE
!! for the discrete value of \(u\). At each point on the boundary, we pose the equation
!! \(u = 0\). The discrete values of \(u\) form a vector \(U\), ordered first by \(x\),
!! then by \(y\). The result is a DAE system \(G(t,U,\dot{U}) = 0\) of size \(\mathrm{NEQ} = (M+2)^2\).
!!
!! The initial conditions are posed as:
!!
!! $$ u(x,y,0) = 16x(1-x)y(1-y) $$
!!
!! The problem is solved by [[daskr_solver]] on the time interval \(0 \le t \le 10.24\).
!!
!! The root functions are:
!!
!! $$\begin{aligned}
!! r_1(u) &= \max(u) - 0.1 \\
!! r_2(u) &= \max(u) - 0.01
!! \end{aligned}$$
!!
!! The Krylov linear system solution method, with preconditioning, is selected. The
!! preconditioner is a band matrix with half-bandwidths equal to 1, i.e. a tridiagonal
!! matrix. (The true half-bandwidths are equal to \(M+2\)). This corresponds to ignoring
!! the y-direction coupling in the ODEs, for purposes of preconditioning. The extra
!! iterations resulting from this approximation are offset by the lower storage and linear
!! system solution costs for a tridiagonal matrix.
!!
!! The preconditioner is a [[banded_preconditioner]], which the program keeps in its user
!! data (the derived type `heat_data`). The procedures `psetup` and `psolve` of the
!! problem call its type-bound procedures `setup` and `solve`. The user data reach the
!! callbacks as a `type(c_ptr)` (`c_loc` in the program, `c_f_pointer` in the callbacks).
!!
!! The output times are \(t = 0.01 \times 2^n, (n = 0,..., 10)\). The maximum of \(|u|\)
!! over the mesh and various performance statistics are printed.
!!
!! For details and test results on this problem, see Brown et al. [1].
!!
!! **References**
!!
!! 1. Peter N. Brown, Alan C. Hindmarsh, and Linda R. Petzold, "Using Krylov Methods in the
!!    Solution of Large-Scale Differential-Algebraic Systems", SIAM J. Sci. Comput., 15 (1994),
!!    pp. 1467-1488.
!!
!! @note
!! [[example_heatilu]] solves the same problem, but using sparse incomplete LU factorization.

   use, intrinsic :: iso_c_binding, only: c_loc
   use iso_fortran_env, only: stdout => output_unit
   use daskr_kinds, only: dp, one, zero
   use daskr, only: daskr_callbacks, daskr_config, daskr_solver, daskr_statistics, &
                    daskr_status, DASKR_KRYLOV, DASKR_ROOT_FOUND
   use heat_m, only: heat_data, nrt, psetup, psolve, res, root, uinit
   implicit none

   integer, parameter :: m = 10, neq = (m + 2)**2, ml = 1, mu = 1
   integer :: iout, nout, ierr, jroot(nrt)
   real(dp) :: avdim, t, tout, umax
   real(dp) :: u(neq), udot(neq)
   integer :: nre
   type(heat_data), target :: d
   type(daskr_callbacks) :: callbacks
   type(daskr_config) :: config
   type(daskr_solver) :: solver
   type(daskr_status) :: status
   type(daskr_statistics) :: stats

   ! Set parameters for the problem being solved. They are communicated to the callbacks
   ! through the user data.
   d%m = m
   d%neq = neq
   d%dx = one/(m + 1)
   d%coeff = one/d%dx**2

   ! Set the half-bandwidths of the preconditioner and allocate its data.
   call d%pre%init(neq, ml, mu, ierr)
   if (ierr /= 0) error stop 'Illegal dimensions of the preconditioner'

   ! Call subroutine UINIT to initialize U and UDOT.
   call uinit(d, u, udot)

   ! Describe the problem to the solver: the procedures, and the user data.
   !
   ! We select the iterative preconditioned Krylov method, and supply the preconditioner
   ! procedures PSETUP and PSOLVE. Since the preconditioner involves approximate Jacobian
   ! elements requiring preprocessing, we have a PSETUP routine. The user data are passed
   ! as a C pointer; the callbacks convert it back with C_F_POINTER.
   callbacks%res => res
   callbacks%psetup => psetup
   callbacks%psolve => psolve
   callbacks%roots => root
   callbacks%data = c_loc(d)

   ! Set tolerances to indicate how much accuracy we want in the solution, in the sense of
   ! local error control. For this example, we ask for pure absolute error control with a
   ! tolerance of 1e-5. No other options need to be changed for this example.
   config%linear_solver = DASKR_KRYLOV
   config%rtol = [zero]
   config%atol = [1.0e-5_dp]

   ! Generate a heading with important parameter values.
   write (stdout, '(a, /)') &
      'DHEAT: Heat Equation Example Program for DASKR'
   write (stdout, '(a, i3, a, i4)') &
      'M+2 by M+2 mesh, M =', m, ',  System size NEQ =', neq
   write (stdout, '(a)') &
      'Root functions are: R1 = max(u) - 0.1 and R2 = max(u) - 0.01'
   write (stdout, '(a)') &
      'Linear solver method: Krylov, with preconditioner'
   write (stdout, '(a, i3, a, i3)') &
      'Preconditioner is a banded approximation with ML =', ml, '  MU =', mu
   write (stdout, '(a, e10.1, a, e10.1, /)') &
      'Tolerances are RTOL =', config%rtol(1), '   ATOL =', config%atol(1)
   write (stdout, '("t", 12x, "UMAX", 9x, "NQ", 6x, "H", 8x, "STEPS", 5x, "NNI", 5x, "NLI")')

   ! Check the configuration, allocate the solver, and set the initial point.
   status = solver%initialize(callbacks, neq, config, nroots=nrt)
   if (.not. status%ok()) error stop trim(status%message())
   t = zero
   status = solver%start(t, u, udot)
   if (.not. status%ok()) error stop trim(status%message())

   !--------------------------------------------------------------------------------------
   ! Solve the problem.
   !
   ! The solver will be called to compute 11 intermediate solutions from tout=0.01 to
   ! tout=10.24 by powers of 2.
   !
   ! At each output time, we compute and print the max-norm of the solution (which should
   ! decay exponentially in t). We also print some relevant statistics -- the current
   ! method order and step size, the number of time steps so far, and the numbers of
   ! nonlinear and linear iterations so far.
   !
   ! If a root was found, we flag this, and call the solver again.
   !
   ! If the solver failed in any way (status%ok() is false) we print a message and stop
   ! the integration.
   !--------------------------------------------------------------------------------------

   tout = 0.01_dp
   nout = 11
   do iout = 1, nout

      do
         status = solver%solve(tout, t, u, udot, roots=jroot)

         umax = maxval(abs(u))

         stats = solver%statistics()
         write (stdout, '(e11.5, e12.4, i5, e14.3, i7, i8, i8)') &
            t, umax, stats%order_last, stats%h_last, stats%nst, stats%nni, stats%nli

         if (status%code == DASKR_ROOT_FOUND) then
            write (stdout, '(15x, a, 2i3)') '*****   Root found, JROOT =', jroot(1:2)
         else
            exit
         end if

      end do

      if (.not. status%ok()) then
         write (stdout, '(/, a, e12.4,/)') ' Final time reached =', t
         write (stdout, '(a)') trim(status%message())
         exit
      end if

      tout = 2*tout

   end do

   ! Display some final statistics for the problem.
   ! The ratio NLI/NNI is the average dimension of the Krylov subspace involved in the
   ! Krylov linear iterative method.
   ! The residual evaluations include those of the preconditioner setup.
   stats = solver%statistics()
   nre = stats%nre + d%pre%nre
   avdim = zero
   if (stats%nni /= 0) avdim = real(stats%nli)/real(stats%nni)

   write (stdout, '(/, a)') &
      'Final statistics for this run:'
   write (stdout, '(a, i5)') &
      'Number of time steps ................ =', stats%nst
   write (stdout, '(a, i5)') &
      'Number of residual evaluations ...... =', nre
   write (stdout, '(a, i5)') &
      'Number of root function evaluations . =', stats%nrte
   write (stdout, '(a, i5)') &
      'Number of preconditioner evaluations  =', stats%nje
   write (stdout, '(a, i5)') &
      'Number of preconditioner solves ..... =', stats%nps
   write (stdout, '(a, i5)') &
      'Number of nonlinear iterations ...... =', stats%nni
   write (stdout, '(a, i5)') &
      'Number of linear iterations ......... =', stats%nli
   write (stdout, '(a, f8.4)') &
      'Average Krylov subspace dimension ... =', avdim
   write (stdout, '(1x, i5, 1x, a, i5, 1x, a, /)') &
      stats%ncfn, 'nonlinear conv. failures,', stats%ncfl, 'linear conv. failures'

end program example_heat
