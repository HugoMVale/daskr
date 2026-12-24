module krdem2_m
!! Procedures for [[test_krdem2]].

   use iso_c_binding, only: c_ptr
   use iso_fortran_env, only: real64
   implicit none
   integer, parameter :: dp = real64
   real(dp), parameter :: zero = 0.0_dp
   real(dp), parameter :: one = 1.0_dp
   private

   integer, parameter :: neq = 2, nrt = 1

   public :: neq, nrt
   public :: res, jac, root

contains

   pure subroutine res(neq, t, y, ydot, cj, delta, ierr, data)
   !! Residuals routine.

      integer, intent(in) :: neq
      real(dp), intent(in) :: t
      real(dp), intent(in) :: y(neq)
      real(dp), intent(in) :: ydot(neq)
      real(dp), intent(in) :: cj
      real(dp), intent(out) :: delta(neq)
      integer, intent(inout) :: ierr
      type(c_ptr), value :: data

      call f(t, y(1:neq), delta(1:neq))
      delta(1:neq) = ydot(1:neq) - delta(1:neq)

   end subroutine res

   pure subroutine f(t, y, ydot)
   !! dy/dt routine.

      real(dp), intent(in) :: t
      real(dp), intent(in) :: y(:)
      real(dp), intent(out) :: ydot(:)

      ydot(1) = y(2)
      ydot(2) = 100*(one - y(1)**2)*y(2) - y(1)

   end subroutine f

   pure subroutine jac(neq, t, y, ydot, cj, ldpd, pd, ierr, data)
   !! Jacobian routine.

      integer, intent(in) :: neq
      real(dp), intent(in) :: t
      real(dp), intent(in) :: y(neq)
      real(dp), intent(in) :: ydot(neq)
      real(dp), intent(in) :: cj
      integer, intent(in) :: ldpd
      real(dp), intent(inout) :: pd(ldpd, neq)
      integer, intent(inout) :: ierr
      type(c_ptr), value :: data

      ! First define the Jacobian matrix for the right-hand side of the ODE:
      ! Y' = F(T,Y), i.e. dF/dY.
      pd(1, 1) = zero
      pd(1, 2) = one
      pd(2, 1) = -200*y(1)*y(2) - one
      pd(2, 2) = 100*(one - y(1)**2)

      ! Next update the Jacobian with the right-hand side to form the DAE Jacobian:
      ! cj*dG/dY' + dG/dY = cj*I - dF/dY.
      pd(1, 1) = cj - pd(1, 1)
      pd(1, 2) = -pd(1, 2)
      pd(2, 1) = -pd(2, 1)
      pd(2, 2) = cj - pd(2, 2)

   end subroutine jac

   pure subroutine root(neq, t, y, ydot, nroots, rval, ierr, data)
     !! Roots routine.

      integer, intent(in) :: neq
      real(dp), intent(in) :: t
      real(dp), intent(in) :: y(neq)
      real(dp), intent(in) :: ydot(neq)
      integer, intent(in) :: nroots
      real(dp), intent(out) :: rval(nroots)
      integer, intent(inout) :: ierr
      type(c_ptr), value :: data

      rval(1) = y(1)

   end subroutine root

end module krdem2_m

program test_krdem2
!! Test program for [[daskr]]: intermittently stiff problem.
!!
!! The initial value problem is:
!!
!! $$\begin{aligned}
!! \dot{y}_1(t) &= y_2 \\
!! \dot{y}_2(t) &= 100(1 - y_1^2)y_2 - y_1
!! \end{aligned}$$
!!
!! with initial conditions:
!!
!! $$\begin{aligned}
!! y_1(0)  &= 2, \quad y_2(0)  = 0, \quad 0 \le t \le 200 \\
!! \dot{y}_1(0) &= 0, \quad \dot{y}_2'(0) = -2
!! \end{aligned}$$
!!
!! The root function is:
!!
!! $$ r_1(t, y, \dot{y}) = y_1 $$
!!
!! The analytical solution is not known, but the zeros of \(y_1\) are known to 15 figures.
!!
!! If the errors are too large, or other difficulty occurs, a warning message is printed.
!! To run the demonstration problem with full printing, set `iprint = 3`.

   use iso_fortran_env, only: int64, stdout => output_unit, real64
   use daskr, only: daskr_config, daskr_solver, daskr_statistics, dense_solver, &
                    daskr_status, DASKR_ROOT_FOUND
   use krdem2_m, only: res, root, jac, neq, nrt
   implicit none
   integer, parameter :: dp = real64
   real(dp), parameter :: zero = 0.0_dp
   real(dp), parameter :: one = 1.0_dp
   real(dp), parameter :: two = 2.0_dp

   integer :: iout, jtype, iprint, lout, nerr, kroot
   integer(int64) :: nre, nrea, nrte, nje, nst
   integer :: jroot(nrt)
   real(dp) :: errt, t, tout, tzero
   real(dp) :: y(neq), ydot(neq)
   type(dense_solver) :: linear_solver
   type(daskr_config) :: config
   type(daskr_solver) :: solver
   type(daskr_status) :: status
   type(daskr_statistics) :: stats

   ! Set report options
   lout = stdout
   iprint = 3

   ! Initialize variables and set tolerance parameters.
   ! Note that RTOL and ATOL are arrays with one entry for each component.
   nerr = 0
   config%rtol = [1e-6_dp, 1e-6_dp]
   config%atol = [1e-6_dp, 1e-4_dp]

   if (iprint >= 2) then
      write (lout, '(/, a, /)') "DKRDEM-2: Test Program for DASKR"
      write (lout, '(a)') "Van Der Pol oscillator"
      write (lout, '(a)') "Problem is dy1/dt = y2,  dy2/dt = 100*(1-y1**2)*y2 - y1"
      write (lout, '(a)') "            y1(0) = 2,    y2(0) = 0"
      write (lout, '(a)') "Root function is  r(t,y,y') = y1"
      write (lout, '(a, e10.1, a, 2(e10.1))') &
         'RTOL =', config%rtol(1), ' ATOL =', config%atol(1:2)
   end if

   ! Note: JTYPE indicates the Jacobian type:
   ! JTYPE = 1 ==> Jacobian is dense and user-supplied
   ! JTYPE = 2 ==> Jacobian is dense and computed internally

   ! Loop over JTYPE = 1, 2.  Set remaining parameters and print JTYPE.
   do jtype = 1, 2

      ! Start a new problem. Tell the solver the Jacobian type: with JTYPE = 1, it has the
      ! routine `jac`, otherwise the solver computes the Jacobian internally.
      if (jtype == 1) then
         linear_solver = dense_solver(jac)
      else
         linear_solver = dense_solver()
      end if
      status = solver%initialize(res, neq, config, roots=root, nroots=nrt, &
                                 linear_solver=linear_solver)
      if (.not. status%ok()) error stop trim(status%message())
      t = zero
      y(1) = two
      y(2) = zero
      ydot(1) = zero
      ydot(2) = -two
      tout = 20.0_dp
      status = solver%start(t, y, ydot)
      if (.not. status%ok()) error stop trim(status%message())

      if (iprint > 2) then
         write (lout, '(/, 70("."), /, a, i2, /)') 'Solution with JTYPE =', jtype
      end if

      ! Call DASKR in loop over TOUT values = 20, 40, ..., 200.
      do iout = 1, 10

         do
            status = solver%solve(tout, t, y, ydot, roots=jroot)

            ! Print Y1 and Y2.
            if (iprint > 2) then
               write (lout, '(a, e15.7, 5x, a, e15.7, 5x, a, e15.7)') &
                  'At t =', t, 'y1 =', y(1), 'y2 =', y(2)
            end if

            if (.not. status%ok()) exit

            ! If no root found, increment TOUT and loop back.
            ! If a root was found, write results and check root location.
            ! Then return to DASKR to continue the integration.
            if (status%code /= DASKR_ROOT_FOUND) then
               tout = tout + 20.0_dp
               exit
            else

               if (iprint > 2) then
                  write (lout, '(/, a, e15.7, 2x, a, i3)') &
                     'Root found at t =', t, 'JROOT =', jroot(1)
               end if

               kroot = int(t/81.2_dp + 0.5_dp)
               tzero = 81.17237787055_dp + (kroot - 1)*81.41853556212_dp
               errt = t - tzero
               if (iprint > 2) then
                  write (lout, '(a, e12.4, /)') 'Error in t location of root is', errt
               end if

               if (errt >= one) then
                  nerr = nerr + 1
                  if (iprint >= 2) then
                     write (lout, '(/, a, /)') 'WARNING: Root error exceeds 1.0'
                  end if
               end if

            end if

         end do

         if (.not. status%ok()) exit

      end do

      ! Problem complete. Print final statistics.
      if (.not. status%ok()) nerr = nerr + 1
      stats = solver%statistics()
      nst = stats%nst
      nre = stats%nre
      nje = stats%nje
      nrte = stats%nrte
      nrea = nre
      if (jtype == 2) nre = nre + neq*nje

      if (iprint >= 2) then
         write (lout, '(/, a)') 'Final statistics for this run:'
         write (lout, '(a, i5)') 'number of steps =', nst
         write (lout, '(a, i5)') 'number of Gs    =', nre
         write (lout, '(a, i5)') '(excluding Js)  =', nrea
         write (lout, '(a, i5)') 'number of Js    =', nje
         write (lout, '(a, i5)') 'number of Rs    =', nrte
      end if

   end do

   if (iprint >= 1) then
      write (lout, '(/, a, i3)') 'Number of errors encountered =', nerr
   end if

   if (nerr == 0) then
      stop '>>> Test passed. <<<'
   else
      error stop '>>> Test failed. <<<'
   end if

end program test_krdem2
