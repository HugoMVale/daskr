module figure_problems
!! Problems of [[readme_figure]]: Robertson's DAE and the discretized 2D heat equation.

   use iso_c_binding, only: c_f_pointer, c_ptr
   use iso_fortran_env, only: real64
   use daskr, only: banded_preconditioner
   implicit none
   private
   integer, parameter :: dp = real64

   integer, parameter, public :: m = 40
      !! Interior mesh points of the heat problem, in each direction.
   integer, parameter, public :: neq_heat = (m + 2)**2
   real(dp), parameter :: dx = 1.0_dp/(m + 1)

   type, public :: heat_data
      type(banded_preconditioner) :: pre
   end type heat_data

   public :: res_rober, jac_rober, roots_rober
   public :: res_heat, roots_heat, psetup_heat, psolve_heat, heat_initial

contains

   impure subroutine res_rober(neq, t, y, ydot, cj, delta, ierr, data)
      integer, intent(in) :: neq
      real(dp), intent(in) :: t, y(neq), ydot(neq), cj
      real(dp), intent(out) :: delta(neq)
      integer, intent(inout) :: ierr
      type(c_ptr), value :: data
      delta(1) = ydot(1) + 0.04_dp*y(1) - 1.0e4_dp*y(2)*y(3)
      delta(2) = ydot(2) - 0.04_dp*y(1) + 1.0e4_dp*y(2)*y(3) + 3.0e7_dp*y(2)**2
      delta(3) = y(1) + y(2) + y(3) - 1.0_dp
   end subroutine res_rober

   impure subroutine jac_rober(neq, t, y, ydot, cj, ldpd, pd, ierr, data)
      integer, intent(in) :: neq, ldpd
      real(dp), intent(in) :: t, y(neq), ydot(neq), cj
      real(dp), intent(inout) :: pd(ldpd, neq)
      integer, intent(inout) :: ierr
      type(c_ptr), value :: data
      pd(1, 1) = 0.04_dp + cj
      pd(1, 2) = -1.0e4_dp*y(3)
      pd(1, 3) = -1.0e4_dp*y(2)
      pd(2, 1) = -0.04_dp
      pd(2, 2) = 1.0e4_dp*y(3) + 6.0e7_dp*y(2) + cj
      pd(2, 3) = 1.0e4_dp*y(2)
      pd(3, :) = 1.0_dp
   end subroutine jac_rober

   impure subroutine roots_rober(neq, t, y, ydot, nroots, rval, data)
      integer, intent(in) :: neq, nroots
      real(dp), intent(in) :: t, y(neq), ydot(neq)
      real(dp), intent(out) :: rval(nroots)
      type(c_ptr), value :: data
      rval(1) = y(1) - 0.5_dp
      rval(2) = y(2) - 2.0e-5_dp
   end subroutine roots_rober

   pure subroutine heat_initial(u, udot)
   !! Two Gaussian bumps, zero on the boundary; `udot` is the discrete Laplacian.
      real(dp), intent(out) :: u(0:m + 1, 0:m + 1), udot(0:m + 1, 0:m + 1)
      integer :: j, k
      real(dp) :: x, y
      u = 0.0_dp
      do k = 1, m
         y = k*dx
         do j = 1, m
            x = j*dx
            u(j, k) = exp(-((x - 0.3_dp)**2 + (y - 0.35_dp)**2)/0.006_dp) &
                      + 0.7_dp*exp(-((x - 0.7_dp)**2 + (y - 0.65_dp)**2)/0.004_dp)
         end do
      end do
      udot = 0.0_dp
      do k = 1, m
         do j = 1, m
            udot(j, k) = (u(j - 1, k) + u(j + 1, k) + u(j, k - 1) + u(j, k + 1) &
                          - 4*u(j, k))/dx**2
         end do
      end do
   end subroutine heat_initial

   impure subroutine res_heat(neq, t, u, udot, cj, delta, ierr, data)
      integer, intent(in) :: neq
      real(dp), intent(in) :: t, u(neq), udot(neq), cj
      real(dp), intent(out) :: delta(neq)
      integer, intent(inout) :: ierr
      type(c_ptr), value :: data
      call heat_residual(u, udot, delta)
   end subroutine res_heat

   pure subroutine heat_residual(u, udot, delta)
      real(dp), intent(in) :: u(0:m + 1, 0:m + 1), udot(0:m + 1, 0:m + 1)
      real(dp), intent(out) :: delta(0:m + 1, 0:m + 1)
      integer :: j, k
      delta = u
      do k = 1, m
         do j = 1, m
            delta(j, k) = udot(j, k) - (u(j - 1, k) + u(j + 1, k) + u(j, k - 1) &
                                        + u(j, k + 1) - 4*u(j, k))/dx**2
         end do
      end do
   end subroutine heat_residual

   impure subroutine roots_heat(neq, t, u, udot, nroots, rval, data)
      integer, intent(in) :: neq, nroots
      real(dp), intent(in) :: t, u(neq), udot(neq)
      real(dp), intent(out) :: rval(nroots)
      type(c_ptr), value :: data
      rval(1) = maxval(u) - 0.5_dp
   end subroutine roots_heat

   impure subroutine psetup_heat(neq, t, u, udot, savr, rwt, h, cj, ierr, data)
      integer, intent(in) :: neq
      real(dp), intent(in) :: t, u(neq), udot(neq), savr(neq), rwt(neq), h, cj
      integer, intent(inout) :: ierr
      type(c_ptr), value :: data
      type(heat_data), pointer :: d
      call c_f_pointer(data, d)
      call d%pre%setup(res_heat, data, neq, t, u, udot, savr, rwt, h, cj, ierr)
   end subroutine psetup_heat

   impure subroutine psolve_heat(neq, t, u, udot, savr, rwt, cj, epslin, b, ierr, data)
      integer, intent(in) :: neq
      real(dp), intent(in) :: t, u(neq), udot(neq), savr(neq), rwt(neq), cj, epslin
      real(dp), intent(inout) :: b(neq)
      integer, intent(inout) :: ierr
      type(c_ptr), value :: data
      type(heat_data), pointer :: d
      call c_f_pointer(data, d)
      call d%pre%solve(b, ierr)
   end subroutine psolve_heat

end module figure_problems

program readme_figure
!! Generates the data of the figure of the README (see `readme_figure.py`):
!!
!! * `robertson.txt`: every step of Robertson's DAE (dense direct method, index 1, with
!!   root finding): `t y1 y2 y3 event`, where `event` is the index of the root found.
!! * `heat.txt`: the solution of the 2D heat equation (Krylov method with a banded
!!   preconditioner) at some times, one block per time; the first line of each block is
!!   `t nsteps_so_far`.
!!
!! Usage: `readme_figure <directory>`

   use iso_c_binding, only: c_loc
   use iso_fortran_env, only: real64
   use daskr, only: daskr_callbacks, daskr_config, daskr_solver, daskr_status, &
                    daskr_statistics, DASKR_KRYLOV, DASKR_ROOT_FOUND
   use figure_problems
   implicit none
   integer, parameter :: dp = real64

   character(len=256) :: dir
   if (command_argument_count() /= 1) error stop 'usage: readme_figure <directory>'
   call get_command_argument(1, dir)

   call robertson(trim(dir)//'/robertson.txt')
   call heat(trim(dir)//'/heat.txt')

contains

   subroutine robertson(file)
      character(len=*), intent(in) :: file
      type(daskr_callbacks) :: cb
      type(daskr_config) :: config
      type(daskr_solver) :: solver
      type(daskr_status) :: status
      type(daskr_statistics) :: stats
      real(dp) :: y(3), ydot(3), t
      integer :: jroot(2), unit, ev

      cb%res => res_rober
      cb%jac => jac_rober
      cb%roots => roots_rober
      config%rtol = [1.0e-6_dp]
      config%atol = [1.0e-8_dp, 1.0e-10_dp, 1.0e-8_dp]
      config%max_steps = 5000

      status = solver%initialize(cb, 3, config, nroots=2)
      if (.not. status%ok()) error stop trim(status%message())
      y = [1.0_dp, 0.0_dp, 0.0_dp]
      ydot = [-0.04_dp, 0.04_dp, 0.0_dp]   ! consistent
      status = solver%start(0.0_dp, y, ydot)
      if (.not. status%ok()) error stop trim(status%message())

      open (newunit=unit, file=file, status='replace', action='write')
      write (unit, '(a)') '# t y1 y2 y3 event'
      write (unit, '(es24.16, 3es24.16, i3)') 0.0_dp, y, 0
      do
         status = solver%step(1.0e11_dp, t, y, ydot, tstop=1.0e11_dp, roots=jroot)
         ev = 0
         if (status%code == DASKR_ROOT_FOUND) ev = findloc(jroot /= 0, .true., 1)
         if (status%code < 0) error stop trim(status%message())
         write (unit, '(es24.16, 3es24.16, i3)') t, y, ev
         if (status%code == 2 .or. t >= 1.0e11_dp) exit
      end do
      close (unit)
      stats = solver%statistics()
      print '(a, i0, a)', 'robertson: ', stats%nst, ' steps'
   end subroutine robertson

   subroutine heat(file)
      character(len=*), intent(in) :: file
      real(dp), parameter :: tout(*) = [0.0_dp, 0.0005_dp, 0.002_dp, 0.006_dp]
      type(daskr_callbacks) :: cb
      type(daskr_config) :: config
      type(daskr_solver) :: solver
      type(daskr_status) :: status
      type(daskr_statistics) :: stats
      type(heat_data), target :: d
      real(dp) :: u(neq_heat), udot(neq_heat), t
      integer :: unit, i, ierr, jroot(1)

      call d%pre%init(neq_heat, 1, 1, ierr)
      if (ierr /= 0) error stop 'preconditioner'
      call heat_initial(u, udot)

      cb%res => res_heat
      cb%psetup => psetup_heat
      cb%psolve => psolve_heat
      cb%roots => roots_heat
      cb%data = c_loc(d)
      config%linear_solver = DASKR_KRYLOV
      config%rtol = [1.0e-4_dp]
      config%atol = [1.0e-6_dp]
      config%max_steps = 5000

      status = solver%initialize(cb, neq_heat, config, nroots=1)
      if (.not. status%ok()) error stop trim(status%message())
      status = solver%start(0.0_dp, u, udot)
      if (.not. status%ok()) error stop trim(status%message())

      open (newunit=unit, file=file, status='replace', action='write')
      t = 0.0_dp
      do i = 1, size(tout)
         if (i > 1) then
            do
               status = solver%solve(tout(i), t, u, udot, roots=jroot)
               if (status%code /= DASKR_ROOT_FOUND) exit
            end do
            if (.not. status%ok()) error stop trim(status%message())
         end if
         stats = solver%statistics()
         write (unit, '(es24.16, i8)') t, stats%nst
         write (unit, '(es16.8)') u
      end do
      close (unit)
      print '(a, i0, a, i0, a)', 'heat: ', stats%nst, ' steps, ', stats%nli, ' linear its'
   end subroutine heat

end program readme_figure
