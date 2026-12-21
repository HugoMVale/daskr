module heat_ilu_m
!! Procedures and constants of [[example_heat_ilu]].

   use iso_c_binding, only: c_f_pointer, c_ptr
   use iso_fortran_env, only: real64
   use daskr, only: ilu_preconditioner
   implicit none
   integer, parameter :: dp = real64
   real(dp), parameter :: zero = 0.0_dp
   real(dp), parameter :: one = 1.0_dp
   private

   integer, parameter :: m = 10
      !! Number of interior points in each direction.
   integer, parameter :: neq = (m + 2)**2
      !! Problem size.
   integer, parameter :: nrt = 2
      !! Number of root functions.
   real(dp), parameter :: dx = one/(m + 1)
      !! Mesh spacing.
   real(dp), parameter :: coeff = one/dx**2
      !! Coefficient \(1/\Delta x^2\).

   type :: heat_ilu_data
   !! User data: the preconditioner.
      type(ilu_preconditioner) :: pre
         !! Sparse incomplete LU preconditioner.
   end type heat_ilu_data

   public :: m, neq, nrt, heat_ilu_data
   public :: uinit, res, root, psetup, psolve

contains

   pure subroutine uinit(u, udot)
   !! This routine computes and loads the vector of initial values.
   !! The initial \(u\) values are given by the polynomial:
   !!
   !! $$ u = 16 x (1-x) y (1-y) $$
   !!
   !! The initial \(\dot{u}\) values are set to zero; ([[daskr_solver]] corrects these
   !! during the first time step).

      real(dp), intent(out) :: u(0:m + 1, 0:m + 1)
      real(dp), intent(out) :: udot(0:m + 1, 0:m + 1)

      integer :: j, k
      real(dp) :: xj, yk

      do k = 0, m + 1
         yk = k*dx
         do j = 0, m + 1
            xj = j*dx
            u(j, k) = 16*xj*(one - xj)*yk*(one - yk)
         end do
      end do

      udot = zero

   end subroutine uinit

   pure subroutine res(neq, t, u, udot, cj, delta, ierr, data)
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

      call residual(u, udot, delta)

   end subroutine res

   pure subroutine residual(u, udot, delta)
   !! Residuals of the discretized heat equation on the mesh, as a function of the values
   !! `u` and `udot` on the \((M+2) \times (M+2)\) points (first index: \(x\); second
   !! index: \(y\)).

      real(dp), intent(in) :: u(0:m + 1, 0:m + 1)
      real(dp), intent(in) :: udot(0:m + 1, 0:m + 1)
      real(dp), intent(out) :: delta(0:m + 1, 0:m + 1)

      integer :: j, k
      real(dp) :: temx, temy

      ! Boundary points: the residual is the value itself (zero boundary values).
      delta = u

      ! Interior points: the discretized PDE.
      do k = 1, m
         do j = 1, m
            temx = u(j - 1, k) + u(j + 1, k)
            temy = u(j, k - 1) + u(j, k + 1)
            delta(j, k) = udot(j, k) - (temx + temy - 4*u(j, k))*coeff
         end do
      end do

   end subroutine residual

   pure subroutine root(neq, t, u, udot, nroots, rval, data)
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

   impure subroutine psetup(neq, t, u, udot, savr, rwt, h, cj, ierr, data)
   !! Preconditioner setup: the ILU preconditioner evaluates a sparse approximation of the
   !! iteration matrix and computes its incomplete LU factorization.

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

      type(heat_ilu_data), pointer :: d

      call c_f_pointer(data, d)
      call d%pre%setup(res, data, neq, t, u, udot, savr, rwt, h, cj, ierr)

   end subroutine psetup

   impure subroutine psolve(neq, t, u, udot, savr, rwt, cj, epslin, b, ierr, data)
   !! Preconditioner solve: \(P x = b\), with the incomplete LU factors of the last setup.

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

      type(heat_ilu_data), pointer :: d

      call c_f_pointer(data, d)
      call d%pre%solve(b, rwt, ierr)

   end subroutine psolve

end module heat_ilu_m

program example_heat_ilu
!! Example program for [[daskr]]:
!! DAE system derived from the discretized heat equation on a square; solution using the
!! Krylov option with sparse incomplete LU preconditioner.
!!
!! This program solves a DAE system that arises from the heat equation,
!!
!! $$ \frac{\partial u}{\partial t} =
!! \frac{\partial^2 u}{\partial x^2} + \frac{\partial^2 u}{\partial y^2} $$
!!
!! posed on the 2D unit square \(0 \le x,y \le 1\) with zero Dirichlet boundary
!! conditions. An \((M+2)^2\) mesh is set on the square, with uniform spacing
!! \(\Delta x = \Delta y = 1/(M+1)\).
!! The spatial deriviatives are represented by standard central finite difference
!! approximations. At each interior point of the mesh, the discretized PDE becomes an ODE
!! for the discrete value of \(u\). At each point on the boundary, we pose the equation
!! \(u = 0\). The discrete values of \(u\) form a vector \(U\), ordered first by \(x\),
!! then by \(y\). The result is a DAE system \(G(t,U,\dot{U}) = 0\) of size
!! \(\mathrm{NEQ} = (M+2)^2\).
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
!! preconditioner is a sparse matrix with half-bandwidths equal to 1, i.e. a tridiagonal
!! matrix. (The true half-bandwidths are equal to \(M+2\)). This corresponds to ignoring
!! the y-direction coupling in the ODEs, for purposes of preconditioning. The extra
!! iterations resulting from this approximation are offset by the lower storage and linear
!! system solution costs for a tridiagonal matrix.
!!
!! The constants of the problem (mesh size, spacing) are named constants of the module
!! `heat_ilu_m`. The preconditioner is an [[ilu_preconditioner]], configured with an
!! [[ilu_options]], which the program keeps in its user data (the derived type
!! `heat_ilu_data`). The procedures `psetup` and `psolve` of the problem call its
!! type-bound procedures `setup` and `solve`. The user data reach the callbacks as a
!! `type(c_ptr)` (`c_loc` in the program, `c_f_pointer` in the callbacks).
!!
!! The output times are \(t = 0.01 \times 2^n, (n = 0,..., 10)\). The maximum of \(|u|\)
!! over the mesh and various performance statistics are printed.
!!
!! For details and test results on this problem, see Brown et al. [1].
!!
!! **References**
!!
!! 1. Peter N. Brown, Alan C. Hindmarsh, and Linda R. Petzold, "Using Krylov Methods in
!!    the Solution of Large-Scale Differential-Algebraic Systems", SIAM J. Sci. Comput.,
!!    15 (1994), pp. 1467-1488.
!!
!! @note
!! [[example_heat]] solves the same problem, but without using incomplete LU
!! factorization.

   use iso_c_binding, only: c_loc
   use iso_fortran_env, only: stdout => output_unit, real64
   use daskr, only: daskr_callbacks, daskr_config, daskr_solver, daskr_statistics, &
                    daskr_status, ilu_options, DASKR_KRYLOV, DASKR_ROOT_FOUND, &
                    ILU_METHOD_ILUT
   use heat_ilu_m, only: heat_ilu_data, m, neq, nrt, psetup, psolve, res, root, uinit
   implicit none
   integer, parameter :: dp = real64
   real(dp), parameter :: zero = 0.0_dp

   integer, parameter :: ml = 1, mu = 1
   integer :: iout, ierr, jroot(nrt), nre
   real(dp) :: avdim, t, tout, umax
   real(dp) :: u(neq), udot(neq)
   type(ilu_options) :: ilu_opts
   type(heat_ilu_data), target :: d
   type(daskr_callbacks) :: callbacks
   type(daskr_config) :: config
   type(daskr_solver) :: solver
   type(daskr_status) :: status
   type(daskr_statistics) :: stats

   ! Set the options of the sparse preconditioner and allocate its data: half-bandwidths,
   ! storage (average number of nonzeros per row of J and of the fill-in), the incomplete
   ! factorization (ILUT with fill-in parameter `lfil` and drop tolerance `tolilut`),
   ! reordering and scaling by the row norms (2-norm).
   ilu_opts%ml = ml
   ilu_opts%mu = mu
   ilu_opts%lenpfac = 5
   ilu_opts%lenplufac = 5
   ilu_opts%method = ILU_METHOD_ILUT
   ilu_opts%lfil = 5
   ilu_opts%reorder = .true.
   ilu_opts%row_norm = .true.
   ilu_opts%norm_type = 2
   ilu_opts%scale_columns = .true.
   ilu_opts%tolilut = 0.001_dp
   ilu_opts%permtol = 0.01_dp
   call d%pre%init(neq, ilu_opts, ierr)
   if (ierr /= 0) error stop 'Illegal options of the preconditioner'

   ! Initialize u and udot.
   call uinit(u, udot)

   ! Describe the problem to the solver: the procedures, and the user data.
   !
   ! We select the iterative preconditioned Krylov method, and supply the preconditioner
   ! procedures `psetup` and `psolve`. Since the preconditioner involves approximate
   ! Jacobian elements requiring preprocessing, we have a `psetup` routine. The user data
   ! are passed as a C pointer; the callbacks convert it back with `c_f_pointer`.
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
   write (stdout, '(a, /)') 'example_heat_ilu: heat equation example program for DASKR'
   write (stdout, '(a, i3, a, i4)') 'M+2 by M+2 mesh, M =', m, ', System size NEQ =', neq
   write (stdout, '(a)') 'Root functions are: r1 = max(u) - 0.1 and r2 = max(u) - 0.01'
   write (stdout, '(a)') 'Linear solver method: Krylov, with preconditioner'
   write (stdout, '(a, i3, a, i3)') &
      'Preconditioner is a sparse approximation with ML =', ml, ' MU =', mu
   write (stdout, '(a, i2, a)') &
      'Incomplete factorization option =', ilu_opts%method, ' (1 = ILUT, 2 = ILUTP)'
   write (stdout, '(a, e10.1, a, e10.1, /)') &
      'Tolerances are RTOL =', config%rtol(1), ' ATOL =', config%atol(1)
   write (stdout, '("t", 12x, "UMAX", 9x, "NQ", 5x, "H", 10x, "STEPS", 5x, "NNI", 5x, &
                   &"NLI")')

   ! Check the configuration, allocate the solver, and set the initial point.
   status = solver%initialize(callbacks, neq, config, nroots=nrt)
   if (.not. status%ok()) error stop trim(status%message())
   t = zero
   status = solver%start(t, u, udot)
   if (.not. status%ok()) error stop trim(status%message())

   !--------------------------------------------------------------------------------------
   ! Solve the problem.
   !
   ! The solver will be called to compute 11 intermediate solutions from tout = 0.01 to
   ! tout = 10.24 by powers of 2.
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
   do iout = 1, 11

      do
         status = solver%solve(tout, t, u, udot, roots=jroot)

         umax = maxval(abs(u))

         stats = solver%statistics()
         write (stdout, '(e11.5, e12.4, i5, e14.3, i7, i8, i8)') &
            t, umax, stats%order_last, stats%h_last, stats%nst, stats%nni, stats%nli

         if (status%code == DASKR_ROOT_FOUND) then
            write (stdout, '(15x, a, 2i3)') '*****   Root found, JROOT =', jroot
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
   ! The ratio nli/nni is the average dimension of the Krylov subspace involved in the
   ! Krylov linear iterative method.
   stats = solver%statistics()
   nre = stats%nre + stats%nje*(ml + mu + 1)
   avdim = zero
   if (stats%nni /= 0) avdim = real(stats%nli, dp)/stats%nni

   write (stdout, '(/, a)') 'Final statistics for this run:'
   write (stdout, '(a, i5)') 'Number of time steps ................ =', stats%nst
   write (stdout, '(a, i5)') 'Number of residual evaluations ...... =', nre
   write (stdout, '(a, i5)') 'Number of res. evals. for precond.... =', d%pre%nre
   write (stdout, '(a, i5)') 'Number of root function evaluations . =', stats%nrte
   write (stdout, '(a, i5)') 'Number of preconditioner evaluations  =', stats%nje
   write (stdout, '(a, i5)') 'Number of preconditioner solves ..... =', stats%nps
   write (stdout, '(a, i5)') 'Number of nonlinear iterations ...... =', stats%nni
   write (stdout, '(a, i5)') 'Number of linear iterations ......... =', stats%nli
   write (stdout, '(a, f8.4)') 'Average Krylov subspace dimension =', avdim
   write (stdout, '(i5, 1x, a, i5, 1x, a)') &
      stats%ncfn, 'nonlinear conv. failures,', stats%ncfl, 'linear conv. failures'

end program example_heat_ilu
