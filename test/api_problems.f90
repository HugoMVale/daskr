module api_problems
!! Four small problems for [[test_api]] (`core_*`): 1 Robertson (index-1 DAE, 3
!! equations), 2 Van der Pol (2 equations, stiff), 3 heat-like chain (10 equations,
!! tridiagonal), 4 index-1 DAE (2 equations), 5 a DAE without consistent initial values
!! (2 equations). `id`, `ml`, `mu` are in [[ctx_t]].

   use iso_c_binding, only: c_f_pointer, c_ptr
   use iso_fortran_env, only: real64
   use api_options, only: DENSE
   use daskr, only: base_preconditioner, newton_system
   use test_utils, only: neq_of, core_res, core_jac, core_roots
   implicit none
   integer, parameter :: dp = real64
   private

   public :: ctx_t, neq_of, core_res, core_jac, core_roots
   public :: new_res, new_jac, new_roots, diagonal, store_band
   public :: case_t, expected_t

   type :: case_t
   !! A problem and its options.
      integer :: id = 1
      integer :: linear = DENSE
      integer :: ml = 0, mu = 0, nrt = 0
      logical :: use_jac = .false., use_psetup = .false.
      real(dp), allocatable :: rtol(:), atol(:)
      real(dp) :: hmax = 0, h0 = 0
      integer :: max_order = 5
      logical :: nonneg = .false., excl = .false.
      integer, allocatable :: constraints(:)
      integer :: ic = 0
      logical, allocatable :: algebraic(:)
      integer :: mxnit = 0, mxnj = 0, mxnh = 0
      logical :: line_search = .true.
      real(dp) :: epin = 0, stptol = 0
      integer :: maxl = 0, kmp = 0, nrmax = 5
      real(dp) :: epli = 0.05_dp
      real(dp) :: t0 = 0
      real(dp), allocatable :: y0(:), yd0(:)
   end type case_t

   type :: expected_t
   !! What the original DASKR returned for one call.
      integer :: idid = 0
      integer :: detail = 0
         !! The reason of an illegal input: the number of the message.
      integer :: counters(10) = 0
         !! `nst`, `nre`, `nje`, `netf`, `ncfn`, `ncfl`, `nni`, `nli`, `nps`, `nrte`
      integer :: k = 0, kold = 0
      real(dp) :: h = 0, tn = 0, hold = 0, t = 0
      real(dp), allocatable :: rtol(:), atol(:), y(:), ydot(:)
      integer, allocatable :: jroot(:)
   end type expected_t

   type :: ctx_t
      integer :: id = 1
      integer :: ml = 0
      integer :: mu = 0
      integer :: psetup_ierr = 0
         !! `ierr` that `setup` of `diagonal` returns, if not `0`.
   end type ctx_t

   type, extends(base_preconditioner) :: diagonal
   !! The diagonal of the matrix as preconditioner.
      real(dp), allocatable :: diag(:)
   contains
      procedure :: setup => diagonal_setup
      procedure :: solve => diagonal_solve
   end type diagonal

contains

   pure subroutine store_band(n, ml, mu, a, pd)
   !! Copies `a` to `pd`: dense if `ml < 0`, else the band storage of LINPACK.
      integer, intent(in) :: n, ml, mu
      real(dp), intent(in) :: a(n, n)
      real(dp), intent(inout) :: pd(*)
      integer :: i, j, ld
      if (ml < 0) then
         do j = 1, n
            do i = 1, n
               pd(i + (j - 1)*n) = a(i, j)
            end do
         end do
      else
         ld = 2*ml + mu + 1
         do j = 1, n
            do i = max(1, j - mu), min(n, j + ml)
               pd(i - j + ml + mu + 1 + (j - 1)*ld) = a(i, j)
            end do
         end do
      end if
   end subroutine store_band

   ! ---- New API

   impure subroutine new_res(neq, t, y, ydot, cj, delta, ierr, data)
      integer, intent(in) :: neq
      real(dp), intent(in) :: t, y(neq), ydot(neq), cj
      real(dp), intent(out) :: delta(neq)
      integer, intent(inout) :: ierr
      type(c_ptr), value :: data
      type(ctx_t), pointer :: c
      call c_f_pointer(data, c)
      call core_res(c%id, t, y, ydot, delta)
   end subroutine new_res

   impure subroutine new_jac(neq, t, y, ydot, cj, ldpd, pd, ierr, data)
      integer, intent(in) :: neq
      real(dp), intent(in) :: t, y(neq), ydot(neq), cj
      integer, intent(in) :: ldpd
      real(dp), intent(inout) :: pd(ldpd, neq)
      integer, intent(inout) :: ierr
      type(c_ptr), value :: data
      type(ctx_t), pointer :: c
      real(dp) :: a(neq, neq)
      call c_f_pointer(data, c)
      ! The leading dimension of the dense or banded storage; else stop
      if (ldpd /= merge(neq, 2*c%ml + c%mu + 1, c%ml < 0)) then
         ierr = -1
         return
      end if
      call core_jac(c%id, y, cj, a)
      call store_band(neq, c%ml, c%mu, a, pd)
   end subroutine new_jac

   impure subroutine diagonal_setup(self, system, ierr)
      class(diagonal), intent(inout) :: self
      type(newton_system), intent(inout) :: system
      integer, intent(out) :: ierr
      type(ctx_t), pointer :: c
      real(dp) :: a(system%neq, system%neq)
      integer :: i
      call c_f_pointer(system%data, c)
      ierr = c%psetup_ierr
      if (ierr /= 0) return
      call core_jac(c%id, system%y, system%cj, a)
      if (.not. allocated(self%diag)) allocate (self%diag(system%neq))
      do i = 1, system%neq
         self%diag(i) = 1.0_dp/a(i, i)
      end do
   end subroutine diagonal_setup

   impure subroutine diagonal_solve(self, system, b, ierr)
      class(diagonal), intent(inout) :: self
      type(newton_system), intent(inout) :: system
      real(dp), intent(inout) :: b(system%neq)
      integer, intent(out) :: ierr
      b = b*self%diag
      ierr = 0
   end subroutine diagonal_solve

   impure subroutine new_roots(neq, t, y, ydot, nroots, rval, ierr, data)
      integer, intent(in) :: neq, nroots
      real(dp), intent(in) :: t, y(neq), ydot(neq)
      real(dp), intent(out) :: rval(nroots)
      integer, intent(inout) :: ierr
      type(c_ptr), value :: data
      type(ctx_t), pointer :: c
      call c_f_pointer(data, c)
      call core_roots(c%id, y, nroots, rval)
   end subroutine new_roots

end module api_problems
