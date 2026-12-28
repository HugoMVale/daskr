module solver_problem
!! Test problem of the linear solvers: `u' = c*laplacian(u) - u**2` on a square grid of
!! `m*m` points, with the algebraic equations `u = 0` on the boundary.

   use iso_c_binding, only: c_null_ptr, c_ptr
   use iso_fortran_env, only: real64
   use daskr, only: base_linear_solver, daskr_config, daskr_solver, &
      daskr_statistics, daskr_status, DASKR_IC_ALGEBRAIC, DASKR_ILLEGAL_COPY, &
      DASKR_ILLEGAL_INPUT, DASKR_ILLEGAL_NOT_INITIALIZED
   implicit none
   private

   integer, parameter, public :: dp = real64
   integer, parameter, public :: m = 9
   integer, parameter, public :: neq = m*m
   real(dp), parameter, public :: coeff = 0.1_dp*(m - 1)**2
   real(dp), parameter, public :: tol = 1.0e-6_dp

   public :: copies_refused, interior, integrate, jac, sparse_pattern, sparse_jac

contains

   pure function interior(k) result(inside)
      integer, intent(in) :: k
      logical :: inside
      integer :: i, j
      i = mod(k - 1, m) + 1
      j = (k - 1)/m + 1
      inside = i > 1 .and. i < m .and. j > 1 .and. j < m
   end function interior

   impure subroutine res(n, t, y, ydot, cj, delta, ierr, data)
      integer, intent(in) :: n
      real(dp), intent(in) :: t, y(n), ydot(n), cj
      real(dp), intent(out) :: delta(n)
      integer, intent(inout) :: ierr
      type(c_ptr), value :: data
      integer :: k
      do k = 1, n
         if (interior(k)) then
            delta(k) = ydot(k) + y(k)**2 &
                       - coeff*(y(k - 1) + y(k + 1) + y(k - m) + y(k + m) - 4*y(k))
         else
            delta(k) = y(k)
         end if
      end do
   end subroutine res

   impure subroutine jac(n, t, y, ydot, cj, ldpd, pd, ierr, data)
   !! Dense if `ldpd == n`, otherwise banded with `ml = mu = m`.
      integer, intent(in) :: n, ldpd
      real(dp), intent(in) :: t, y(n), ydot(n), cj
      real(dp), intent(inout) :: pd(ldpd, n)
      integer, intent(inout) :: ierr
      type(c_ptr), value :: data
      integer, parameter :: offset(4) = [-m, -1, 1, m]
      integer :: k, l
      do k = 1, n
         if (interior(k)) then
            call put(k, k, cj + 2*y(k) + 4*coeff)
            do l = 1, 4
               call put(k, k + offset(l), -coeff)
            end do
         else
            call put(k, k, 1.0_dp)
         end if
      end do
   contains
      impure subroutine put(i, j, value)
         integer, intent(in) :: i, j
         real(dp), intent(in) :: value
         if (ldpd == n) then
            pd(i, j) = value
         else
            pd(i - j + 2*m + 1, j) = value
         end if
      end subroutine put
   end subroutine jac

   pure function element(i, j, y, cj) result(value)
   !! Element of the iteration matrix.
      integer, intent(in) :: i, j
      real(dp), intent(in) :: y(neq), cj
      real(dp) :: value
      if (.not. interior(i)) then
         value = merge(1.0_dp, 0.0_dp, i == j)
      else if (i == j) then
         value = cj + 2*y(i) + 4*coeff
      else
         value = -coeff
      end if
   end function element

   pure subroutine sparse_pattern(colptr, rowind)
   !! Pattern of the matrix, for a `sparse_solver`.
      integer, allocatable, intent(out) :: colptr(:), rowind(:)
      integer, parameter :: offset(5) = [-m, -1, 0, 1, m]
      integer :: i, j, l
      allocate (colptr(neq + 1), rowind(0))
      colptr(1) = 1
      do j = 1, neq
         do l = 1, 5
            i = j + offset(l)
            if (i < 1 .or. i > neq) cycle
            if (i == j) then
               rowind = [rowind, i]
            else if (interior(i)) then
               rowind = [rowind, i]
            end if
         end do
         colptr(j + 1) = size(rowind) + 1
      end do
   end subroutine sparse_pattern

   impure subroutine sparse_jac(n, t, y, ydot, cj, nnz, values, ierr, data)
   !! Elements of the matrix, in the order of `sparse_pattern`.
      integer, intent(in) :: n, nnz
      real(dp), intent(in) :: t, y(n), ydot(n), cj
      real(dp), intent(out) :: values(nnz)
      integer, intent(inout) :: ierr
      type(c_ptr), value :: data
      integer, allocatable :: colptr(:), rowind(:)
      integer :: j, k
      call sparse_pattern(colptr, rowind)
      do j = 1, n
         do k = colptr(j), colptr(j + 1) - 1
            values(k) = element(rowind(k), j, y, cj)
         end do
      end do
   end subroutine sparse_jac

   impure subroutine integrate(ic, y, stats, status, linear_solver, used)
   !! Integrates from 0 to 1 with `linear_solver`, or with the default one. `ic`: compute the
   !! initial values. `used`: copy of the object after the integration.
      logical, intent(in) :: ic
      real(dp), intent(out) :: y(neq)
      type(daskr_statistics), intent(out) :: stats
      type(daskr_status), intent(out) :: status
      class(base_linear_solver), intent(in), optional :: linear_solver
      class(base_linear_solver), allocatable, intent(out), optional :: used

      class(base_linear_solver), pointer :: current
      type(daskr_config) :: config
      type(daskr_solver), target :: solver
      real(dp) :: ydot(neq), y0(neq), ydot0(neq), t, x, z
      integer :: k, ierr, pass

      config%rtol = [tol]
      config%atol = [tol]
      if (ic) then
         config%initial_conditions = DASKR_IC_ALGEBRAIC
         config%algebraic = [(.not. interior(k), k=1, neq)]
      end if
      y = 0
      status = solver%initialize(res, neq, config, linear_solver=linear_solver)
      if (.not. status%ok()) return

      do k = 1, neq
         x = real(mod(k - 1, m), dp)/(m - 1)
         z = real((k - 1)/m, dp)/(m - 1)
         y0(k) = 16*x*(1 - x)*z*(1 - z)
      end do
      ydot0 = 0
      ierr = 0
      call res(neq, 0.0_dp, y0, ydot0, 0.0_dp, ydot, ierr, c_null_ptr)
      ydot0 = -ydot
      if (ic) then
         ! Not with `where`: flang 22 crashes on a function call in its mask
         do k = 1, neq
            if (.not. interior(k)) y0(k) = 0.01_dp
         end do
         ydot0 = 0
      end if
      ! Twice, with a new start of the same solver
      do pass = 1, 2
         status = solver%start(0.0_dp, y0, ydot0)
         if (.not. status%ok()) return
         status = solver%solve(1.0_dp, t, y, ydot)
         if (.not. status%ok()) return
      end do
      stats = solver%statistics()
      if (present(used)) then
         current => solver%get_linear_solver()
         if (associated(current)) allocate (used, source=current)
      end if
   end subroutine integrate

   impure function copies_refused(linear_solver) result(ok)
   !! A solver that was assigned returns an error until `initialize`, and the original
   !! goes on. Under Valgrind, this also tests that no memory is released twice. (No copy
   !! of a type with a solver as a component: the solver refuses, but gfortran loses the
   !! memory of a temporary object.)
      class(base_linear_solver), intent(in) :: linear_solver
      logical :: ok

      type(daskr_solver) :: a, b
      type(daskr_status) :: status
      real(dp) :: t, y(neq), ydot(neq)

      ok = .true.
      call new_solver(linear_solver, a)
      call new_solver(linear_solver, b)
      call expect(a, 0.1_dp, .true.)

      ! Over a solver in use: every call that returns a status refuses
      b = a
      call expect(b, 0.1_dp, .false.)
      y = 0
      ydot = 0
      ok = ok .and. refused(b%start(0.0_dp, y, ydot))
      ok = ok .and. refused(b%step(0.1_dp, t, y, ydot))
      ok = ok .and. refused(b%correct_initial(0.1_dp))
      ok = ok .and. refused(b%set_max_step(0.1_dp))
      ok = ok .and. refused(b%set_max_order(5))
      call expect(a, 0.2_dp, .true.)
      call new_solver(linear_solver, b)
      call expect(b, 0.1_dp, .true.)

      ! The result of a function
      b = returned_solver(linear_solver)
      call expect(b, 0.1_dp, .false.)

      ! Itself
      a = a
      call expect(a, 0.3_dp, .false.)

      ! A failed `initialize` replaces the reason
      status = a%initialize(res, 0, daskr_config())
      status = a%start(0.0_dp, y, ydot)
      ok = ok .and. status%detail == DASKR_ILLEGAL_NOT_INITIALIZED

   contains

      pure function refused(status)
         type(daskr_status), intent(in) :: status
         logical :: refused
         refused = status%code == DASKR_ILLEGAL_INPUT &
                   .and. status%detail == DASKR_ILLEGAL_COPY
      end function refused

      impure subroutine expect(solver, tout, success)
         type(daskr_solver), intent(inout) :: solver
         real(dp), intent(in) :: tout
         logical, intent(in) :: success
         status = solver%solve(tout, t, y, ydot)
         if (success) then
            ok = ok .and. status%ok()
         else
            ok = ok .and. refused(status)
         end if
      end subroutine expect

   end function copies_refused

   impure subroutine new_solver(linear_solver, solver)
   !! A started solver of the problem. (If it fails, so does the next `solve`.)
      class(base_linear_solver), intent(in) :: linear_solver
      type(daskr_solver), intent(inout) :: solver

      type(daskr_config) :: config
      type(daskr_status) :: status
      real(dp) :: y0(neq), zeros(neq), delta(neq)
      integer :: k, ierr

      config%rtol = [tol]
      config%atol = [tol]
      y0 = [(merge(1.0_dp, 0.0_dp, interior(k)), k=1, neq)]
      ierr = 0
      zeros = 0
      call res(neq, 0.0_dp, y0, zeros, 0.0_dp, delta, ierr, c_null_ptr)
      status = solver%initialize(res, neq, config, linear_solver=linear_solver)
      if (status%ok()) status = solver%start(0.0_dp, y0, -delta)
   end subroutine new_solver

   impure function returned_solver(linear_solver) result(solver)
   !! What a user must not do. gfortran copies the result, and finalizes both objects.
      class(base_linear_solver), intent(in) :: linear_solver
      type(daskr_solver) :: solver

      call new_solver(linear_solver, solver)
   end function returned_solver

end module solver_problem
