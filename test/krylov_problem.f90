module krylov_problem
!! The problem of [[test_krylov_solver]]: a chain with a small nonlinear term, and an
!! approximate diagonal preconditioner.

   use iso_fortran_env, only: real64
   implicit none
   integer, parameter :: dp = real64
   private

   public :: neq, t, cj, chain_residual, chain_diagonal, precondition, make_inputs

   integer, parameter :: neq = 9
   real(dp), parameter :: t = 0.3_dp, cj = 7.0_dp
      !! The point of the linear systems.

contains

   pure subroutine chain_residual(a, t, y, ydot, delta)
   !! `a` is the coupling of the chain.
      real(dp), intent(in) :: a, t, y(neq), ydot(neq)
      real(dp), intent(out) :: delta(neq)
      integer :: i
      real(dp) :: left, right
      do i = 1, neq
         left = 0
         right = 0
         if (i > 1) left = y(i - 1)
         if (i < neq) right = y(i + 1)
         delta(i) = ydot(i) + a*(2*y(i) - left - right) + 0.1_dp*y(i)**2 + t*y(i)
      end do
   end subroutine chain_residual

   pure function chain_diagonal(a, t, y, wt, cj) result(d)
   !! About the diagonal of the iteration matrix. It depends on the weights, to detect
   !! wrong ones.
      real(dp), intent(in) :: a, t, y(neq), wt(neq), cj
      real(dp) :: d(neq)
      d = cj + 2*a + 0.2_dp*y + t + 0.01_dp*wt
   end function chain_diagonal

   pure subroutine precondition(d, wt, b)
      real(dp), intent(in) :: d(neq), wt(neq)
      real(dp), intent(inout) :: b(neq)
      b = b/d*(1.0_dp + 1.0e-3_dp*wt)
   end subroutine precondition

   pure subroutine make_inputs(y, ydot, wt, x)
      real(dp), intent(out) :: y(neq), ydot(neq), wt(neq), x(neq)
      integer :: i
      do i = 1, neq
         y(i) = 1.0_dp + 0.3_dp*sin(real(i, dp))
         ydot(i) = -0.5_dp*cos(real(2*i, dp))
         wt(i) = 10.0_dp**(1 + mod(i, 3))*(1.0_dp + 0.1_dp*i)
         x(i) = sin(1.7_dp*i) + 0.2_dp
      end do
   end subroutine make_inputs

end module krylov_problem
