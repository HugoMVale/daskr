module preconditioner_problems
!! Problems for [[test_preconditioners]].

   use iso_c_binding, only: c_ptr, c_f_pointer, c_null_ptr
   use iso_fortran_env, only: real64
   implicit none
   integer, parameter :: dp = real64
   private

   public :: residual_core, res_new, res_zero, make_state, rates, scaled_rates, &
             failing_rates, reaction_vector, rhs_vector, problem_t

   type :: problem_t
      !! Grid `mx` by `neq/mx` and the diffusion coefficient.
      integer :: neq = 0
      integer :: mx = 0
      real(dp) :: kappa = 1.0_dp
      integer :: fail = 0
         !! `ierr` returned by `res_new`.
      integer :: ncalls = 0
      integer :: zero_row = 0
         !! If not `0`: `res_new` makes this row of the residual constant.
   end type problem_t

contains

   pure subroutine residual_core(neq, mx, kappa, t, y, ydot, delta)
   !! Diffusion on a grid `mx` by `neq/mx`, with a nonlinear reaction.
      integer, intent(in) :: neq, mx
      real(dp), intent(in) :: kappa, t, y(neq), ydot(neq)
      real(dp), intent(out) :: delta(neq)
      integer :: i, ix, iy, my
      real(dp) :: lap
      my = neq/mx
      do i = 1, neq
         ix = mod(i - 1, mx) + 1
         iy = (i - 1)/mx + 1
         lap = 0
         if (ix > 1) lap = lap + (y(i - 1) - y(i))
         if (ix < mx) lap = lap + (y(i + 1) - y(i))
         if (iy > 1) lap = lap + (y(i - mx) - y(i))
         if (iy < my) lap = lap + (y(i + mx) - y(i))
         delta(i) = ydot(i) - kappa*lap + 0.1_dp*y(i)**2 + t*y(i)
      end do
   end subroutine residual_core

   impure subroutine res_new(neq, t, y, ydot, cj, delta, ierr, data)
      integer, intent(in) :: neq
      real(dp), intent(in) :: t, y(neq), ydot(neq), cj
      real(dp), intent(out) :: delta(neq)
      integer, intent(inout) :: ierr
      type(c_ptr), value :: data
      type(problem_t), pointer :: p
      call c_f_pointer(data, p)
      p%ncalls = p%ncalls + 1
      call residual_core(neq, p%mx, p%kappa, t, y, ydot, delta)
      if (p%zero_row /= 0) delta(p%zero_row) = 1.0_dp
      if (p%fail /= 0) ierr = p%fail
   end subroutine res_new

   pure subroutine res_zero(neq, t, y, ydot, cj, delta, ierr, data)
   !! `y(1) = y(3) = exp(-t)`, and the algebraic variable `y(2) = y(3) - y(1)`, zero.
      integer, intent(in) :: neq
      real(dp), intent(in) :: t, y(neq), ydot(neq), cj
      real(dp), intent(out) :: delta(neq)
      integer, intent(inout) :: ierr
      type(c_ptr), value :: data
      delta(1) = ydot(1) + y(1)
      delta(2) = y(2) + y(1) - y(3)
      delta(3) = ydot(3) + y(3)
   end subroutine res_zero

   pure subroutine make_state(neq, y, ydot, rewt)
      integer, intent(in) :: neq
      real(dp), intent(out) :: y(neq), ydot(neq), rewt(neq)
      integer :: i
      do i = 1, neq
         y(i) = 1.0_dp + 0.1_dp*i + 0.3_dp*sin(1.7_dp*i)
         ydot(i) = 0.2_dp*cos(0.9_dp*i)
         rewt(i) = 1.0_dp/(1e-3_dp*abs(y(i)) + 1e-5_dp)
      end do
   end subroutine make_state

   pure subroutine rhs_vector(neq, k, b)
   !! `k = 1..neq`: unit vector; `k > neq`: a deterministic vector.
      integer, intent(in) :: neq, k
      real(dp), intent(out) :: b(neq)
      integer :: i
      if (k <= neq) then
         b = 0
         b(k) = 1
      else
         do i = 1, neq
            b(i) = sin(0.37_dp*i*(k - neq)) + 0.5_dp
         end do
      end if
   end subroutine rhs_vector

   pure subroutine rates(ns, t, jx, jy, uxy, rxy, ierr, data)
   !! Reaction of a food-web-like system with 3 variables per point, the last algebraic.
      integer, intent(in) :: ns
      real(dp), intent(in) :: t
      integer, intent(in) :: jx, jy
      real(dp), intent(in) :: uxy(ns)
      real(dp), intent(out) :: rxy(ns)
      integer, intent(inout) :: ierr
      type(c_ptr), value :: data
      rxy(1) = uxy(1)*(1.0_dp - 0.5_dp*uxy(2) - 0.1_dp*uxy(3)) + 0.01_dp*jx
      rxy(2) = uxy(2)*(0.3_dp*uxy(1) - 0.7_dp) + 0.01_dp*jy + 0.001_dp*t
      rxy(3) = uxy(1) + uxy(2)*uxy(2) - (1.0_dp + 0.1_dp*jx)*uxy(3)
   end subroutine rates

   impure subroutine scaled_rates(ns, t, jx, jy, uxy, rxy, ierr, data)
   !! `rates` times the number that `data` points to.
      integer, intent(in) :: ns
      real(dp), intent(in) :: t
      integer, intent(in) :: jx, jy
      real(dp), intent(in) :: uxy(ns)
      real(dp), intent(out) :: rxy(ns)
      integer, intent(inout) :: ierr
      type(c_ptr), value :: data
      real(dp), pointer :: factor
      call c_f_pointer(data, factor)
      call rates(ns, t, jx, jy, uxy, rxy, ierr, data)
      rxy(1:3) = factor*rxy(1:3)
   end subroutine scaled_rates

   impure subroutine failing_rates(ns, t, jx, jy, uxy, rxy, ierr, data)
   !! `rates`, but `ierr` is `fail(1)` at the call number `fail(2)`, which counts down;
   !! `data` points to `fail`.
      integer, intent(in) :: ns
      real(dp), intent(in) :: t
      integer, intent(in) :: jx, jy
      real(dp), intent(in) :: uxy(ns)
      real(dp), intent(out) :: rxy(ns)
      integer, intent(inout) :: ierr
      type(c_ptr), value :: data
      integer, pointer :: fail(:)
      call c_f_pointer(data, fail, [2])
      call rates(ns, t, jx, jy, uxy, rxy, ierr, data)
      fail(2) = fail(2) - 1
      if (fail(2) == 0) ierr = fail(1)
   end subroutine failing_rates

   pure subroutine reaction_vector(mx, my, ns, t, u, r)
      integer, intent(in) :: mx, my, ns
      real(dp), intent(in) :: t, u(*)
      real(dp), intent(out) :: r(*)
      integer :: ierr, jx, jy, j0
      ierr = 0
      j0 = 0
      do jy = 1, my
         do jx = 1, mx
            call rates(ns, t, jx, jy, u(j0 + 1), r(j0 + 1), ierr, c_null_ptr)
            j0 = j0 + ns
         end do
      end do
   end subroutine reaction_vector

end module preconditioner_problems
