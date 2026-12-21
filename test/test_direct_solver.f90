module direct_solver_problem
!! Test problem: \(G_i = \dot y_i (1 + 0.1 y_i) + \sum_j a_{ij} y_j + 0.1 y_i y_{k(i)}\),
!! with a dense or banded coupling.
   use daskr_kinds, only: dp, zero
   use daskr_problem, only: dae_problem
   implicit none
   private
   public :: test_problem, normal, singular, failing

   integer, parameter :: normal = 0, singular = 1, failing = 2

   type, extends(dae_problem) :: test_problem
      integer :: lo = 0, up = 0
         !! Half-bandwidths of the coupling (`neq - 1` for a dense coupling).
      integer :: ldab = 0
         !! Leading dimension of the Jacobian: `neq` (dense) or `2*lo + up + 1` (banded).
      logical :: packed = .false.
         !! Banded storage of the Jacobian.
      integer :: mode = normal
      integer :: ncalls = 0
      integer :: fail_at = 3
   contains
      procedure :: residual => test_residual
      procedure :: jacobian => test_jacobian
      procedure :: psetup => test_psetup
      procedure :: psolve => test_psolve
      procedure :: roots => test_roots
   end type test_problem

contains

   pure function coef(i, j) result(a)
      integer, intent(in) :: i, j
      real(dp) :: a
      a = 1.0_dp/real(2 + abs(i - j) + i, dp) + merge(1.5_dp, 0.0_dp, i == j)
   end function coef

   pure subroutine test_residual(self, t, y, ydot, cj, delta, ires)
      class(test_problem), intent(inout) :: self
      real(dp), intent(in) :: t
      real(dp), intent(in) :: y(self%neq)
      real(dp), intent(in) :: ydot(self%neq)
      real(dp), intent(in) :: cj
      real(dp), intent(out) :: delta(self%neq)
      integer, intent(inout) :: ires

      integer :: i, j, k

      self%ncalls = self%ncalls + 1
      if (self%mode == failing .and. self%ncalls == self%fail_at) ires = -1
      if (self%mode == singular) then
         delta = zero
         return
      end if
      do i = 1, self%neq
         k = min(self%neq, i + self%up)
         delta(i) = ydot(i)*(1 + 0.1_dp*y(i)) + 0.1_dp*y(i)*y(k)
         do j = max(1, i - self%lo), min(self%neq, i + self%up)
            delta(i) = delta(i) + coef(i, j)*y(j)
         end do
      end do
   end subroutine test_residual

   pure subroutine test_jacobian(self, t, y, ydot, cj, npd, pd, ires)
      class(test_problem), intent(inout) :: self
      real(dp), intent(in) :: t
      real(dp), intent(in) :: y(self%neq)
      real(dp), intent(in) :: ydot(self%neq)
      real(dp), intent(in) :: cj
      integer, intent(in) :: npd
      real(dp), intent(inout) :: pd(npd)
      integer, intent(inout) :: ires

      integer :: i, j, k
      real(dp) :: a(self%neq, self%neq)

      if (self%mode == singular) return
      a = zero
      do i = 1, self%neq
         k = min(self%neq, i + self%up)
         a(i, i) = a(i, i) + 0.1_dp*ydot(i) + 0.1_dp*y(k) + cj*(1 + 0.1_dp*y(i))
         a(i, k) = a(i, k) + 0.1_dp*y(i)
         do j = max(1, i - self%lo), min(self%neq, i + self%up)
            a(i, j) = a(i, j) + coef(i, j)
         end do
      end do
      do j = 1, self%neq
         do i = 1, self%neq
            if (a(i, j) == zero) cycle
            if (self%packed) then
               pd((j - 1)*self%ldab + i - j + self%lo + self%up + 1) = a(i, j)
            else
               pd((j - 1)*self%ldab + i) = a(i, j)
            end if
         end do
      end do
   end subroutine test_jacobian

   pure subroutine test_psetup(self, t, y, ydot, wt, savr, wk, h, cj, ires, ierr)
      class(test_problem), intent(inout) :: self
      real(dp), intent(in) :: t
      real(dp), intent(inout) :: y(self%neq)
      real(dp), intent(inout) :: ydot(self%neq)
      real(dp), intent(in) :: wt(self%neq)
      real(dp), intent(inout) :: savr(self%neq)
      real(dp), intent(inout) :: wk(self%neq)
      real(dp), intent(in) :: h
      real(dp), intent(in) :: cj
      integer, intent(inout) :: ires
      integer, intent(inout) :: ierr
      ierr = 0
   end subroutine test_psetup

   pure subroutine test_psolve(self, t, y, ydot, savr, wk, cj, wt, b, epslin, ierr)
      class(test_problem), intent(inout) :: self
      real(dp), intent(in) :: t
      real(dp), intent(in) :: y(self%neq)
      real(dp), intent(in) :: ydot(self%neq)
      real(dp), intent(in) :: savr(self%neq)
      real(dp), intent(inout) :: wk(self%neq)
      real(dp), intent(in) :: cj
      real(dp), intent(in) :: wt(self%neq)
      real(dp), intent(inout) :: b(self%neq)
      real(dp), intent(in) :: epslin
      integer, intent(inout) :: ierr
      ierr = 0
   end subroutine test_psolve

   pure subroutine test_roots(self, t, y, ydot, rval)
      class(test_problem), intent(inout) :: self
      real(dp), intent(in) :: t
      real(dp), intent(in) :: y(self%neq)
      real(dp), intent(in) :: ydot(self%neq)
      real(dp), intent(out) :: rval(self%nrt)
      rval = zero
   end subroutine test_roots

end module direct_solver_problem

program test_direct_solver
!! The type `direct_solver` against `dmatd` and `dslvd`: the results must be identical
!! bit by bit.

   use daskr_kinds, only: dp, zero
   use direct_solver_problem, only: test_problem, normal, singular, failing
   use daskr_stats, only: daskr_statistics
   use daskr_linear_solver, only: iwloc_liwp, iwloc_ml, iwloc_mtype, iwloc_mu, iwloc_npd
   use daskr_linear_solver, only: direct_solver, dmatd, dslvd
   implicit none

   integer, parameter :: liwp = 41


   integer :: ncases = 0

   ! dense, then banded with ml = 2, mu = 1, ml = 0, mu = 0; neq = 7 is not a multiple
   ! of ml + mu + 1 = 4, 2, 3 (and 7 is also checked with ml = 1, mu = 1).
   call run_all(7, .false., 0, 0)
   call run_all(7, .true., 2, 1)
   call run_all(7, .true., 0, 1)
   call run_all(7, .true., 2, 0)
   call run_all(7, .true., 1, 1)
   call run_all(10, .true., 3, 2)

   ! A user Jacobian that writes only its nonzero entries: the setup must zero the matrix
   call run_stale(7, .false., 1, 1)
   call run_stale(7, .true., 2, 1)
   call run_stale(10, .true., 0, 2)

   print '(a,i0,a)', 'direct_solver: ', ncases, ' cases passed'

contains

   impure subroutine run_all(neq, banded, ml, mu)
      integer, intent(in) :: neq, ml, mu
      logical, intent(in) :: banded

      integer :: mode

      do mode = normal, failing
         call run_case(neq, banded, .false., ml, mu, mode)
         call run_case(neq, banded, .true., ml, mu, mode)
      end do
   end subroutine run_all

   impure subroutine run_stale(neq, banded, ml, mu)
   !! Two setups with a user Jacobian that writes only its nonzero entries, on a matrix
   !! that is not zero (garbage before the first, the factors of the first before the
   !! second), against `dmatd`, which zeroes it: the matrices must be equal. The coupling
   !! is banded (`ml`, `mu`), also if the storage is dense, so that there are zero entries
   !! in the Jacobian, and fill-in in the factors.
      integer, intent(in) :: neq, ml, mu
      logical, intent(in) :: banded

      type(test_problem) :: p1, p2
      type(direct_solver) :: ds
      type(daskr_statistics) :: st1, st2
      real(dp), allocatable :: rwm(:), y(:), yd(:), d(:), wt(:), e(:)
      integer, allocatable :: iwm(:)
      real(dp) :: cj, uround
      integer :: i, k, lenpd, mtype, ires1, ires2, ierr1, ierr2
      character(len=80) :: name

      mtype = merge(4, 1, banded)
      lenpd = merge((2*ml + mu + 1)*neq, neq**2, banded)
      write (name, '(a,l1,a,i0,a,i0)') 'stale matrix: banded=', banded, ' ml=', ml, &
         ' mu=', mu

      p1%neq = neq
      p1%lo = ml
      p1%up = mu
      p1%packed = banded
      p1%ldab = merge(2*ml + mu + 1, neq, banded)
      p2 = p1

      call ds%init(neq, banded, .true., ml, mu)
      allocate (rwm(lenpd), iwm(liwp + neq))
      iwm = 0
      iwm(iwloc_mtype) = mtype
      iwm(iwloc_ml) = merge(ml, 0, banded)
      iwm(iwloc_mu) = merge(mu, 0, banded)
      iwm(iwloc_npd) = lenpd
      iwm(iwloc_liwp) = liwp
      allocate (y(neq), yd(neq), d(neq), wt(neq), e(neq))
      uround = epsilon(1.0_dp)

      ds%matrix = 1.0e3_dp
      rwm = 1.0e3_dp
      do k = 1, 2
         do i = 1, neq
            y(i) = 1.0_dp + 0.3_dp*real(i, dp) - 0.05_dp*real(i*i, dp) + 0.1_dp*k
            yd(i) = 0.2_dp*real(i, dp) - 0.7_dp
            wt(i) = 1/(1.0e-4_dp*abs(y(i)) + 1.0e-6_dp)
         end do
         d = zero
         e = zero
         cj = 0.7_dp*k
         ires1 = 0
         ires2 = 0
         call dmatd(neq, 0.1_dp, y, yd, d, cj, 0.0123_dp, ierr1, wt, e, rwm, iwm, p1, &
                    st1, ires1, uround)
         call ds%setup(p2, st2, 0.1_dp, y, yd, d, wt, e, cj, 0.0123_dp, uround, ires2, &
                       ierr2)
         call check(ierr1 == ierr2 .and. ires1 == ires2, name, 'setup flags')
         call check(all(rwm(1:lenpd) == ds%matrix), name, 'matrix')
         call check(all(iwm(liwp:liwp + neq - 1) == ds%pivots), name, 'pivots')
      end do

      ncases = ncases + 1
      print '(a,a)', 'ok  ', trim(name)
   end subroutine run_stale

   impure subroutine run_case(neq, banded, user_jac, ml, mu, mode)
      integer, intent(in) :: neq, ml, mu, mode
      logical, intent(in) :: banded, user_jac

      type(test_problem) :: p1, p2
      type(direct_solver) :: ds
      type(daskr_statistics) :: st1, st2
      real(dp), allocatable :: rwm(:), y1(:), y2(:), yd1(:), yd2(:), d1(:), d2(:)
      real(dp), allocatable :: wt1(:), wt2(:), e1(:), e2(:), b1(:), b2(:), s(:)
      integer, allocatable :: iwm(:)
      real(dp) :: cj, h, uround
      integer :: i, lenpd, msave, mtype, ires1, ires2, ierr1, ierr2, ierr3, ierr4
      character(len=80) :: name

      ! Expected mtype as in the driver.
      if (.not. banded) then
         mtype = merge(1, 2, user_jac)
         lenpd = neq**2
         msave = 0
      else
         mtype = merge(4, 5, user_jac)
         lenpd = (2*ml + mu + 1)*neq
         msave = neq/(ml + mu + 1) + 1
      end if
      write (name, '(a,i0,a,l1,a,i0,a,i0,a,i0,a,i0)') 'neq=', neq, ' banded=', banded, &
         ' ml=', ml, ' mu=', mu, ' mtype=', mtype, ' mode=', mode

      call setup_problem(p1, neq, banded, ml, mu, mode)
      call setup_problem(p2, neq, banded, ml, mu, mode)

      ! The new type.
      call ds%init(neq, banded, user_jac, ml, mu)
      call check(ds%mtype == mtype, name, 'mtype')
      call check(.not. ds%iterative .and. ds%has_setup, name, 'flags')
      call check(size(ds%matrix) == lenpd, name, 'lenpd')
      call check(size(ds%pivots) == neq, name, 'pivots')
      if (mtype == 5) then
         call check(size(ds%y_save) == msave .and. size(ds%ydot_save) == msave, name, &
                    'msave')
      end if

      ! Legacy workspace, as the driver sets it up.
      allocate (rwm(lenpd + 2*msave), iwm(liwp + neq))
      rwm = zero
      iwm = 0
      iwm(iwloc_mtype) = mtype
      iwm(iwloc_ml) = ml
      iwm(iwloc_mu) = mu
      iwm(iwloc_npd) = lenpd
      iwm(iwloc_liwp) = liwp
      if (.not. banded) then
         iwm(iwloc_ml) = 0
         iwm(iwloc_mu) = 0
      end if

      ! Inputs.
      allocate (y1(neq), yd1(neq), d1(neq), wt1(neq), e1(neq), b1(neq), s(neq))
      do i = 1, neq
         y1(i) = 1.0_dp + 0.3_dp*real(i, dp) - 0.05_dp*real(i*i, dp)
         yd1(i) = 0.2_dp*real(i, dp) - 0.7_dp
         wt1(i) = 1/(1.0e-4_dp*abs(y1(i)) + 1.0e-6_dp)
         e1(i) = 0.01_dp*real(i, dp)
         b1(i) = sin(real(i, dp))
         s(i) = cos(real(i, dp))
      end do
      cj = 0.7_dp
      h = 0.0123_dp
      uround = epsilon(1.0_dp)
      y2 = y1
      yd2 = yd1
      wt2 = wt1
      e2 = e1
      b2 = b1
      d1 = zero
      ires1 = 0
      if (mode /= singular) call p1%residual(0.0_dp, y1, yd1, cj, d1, ires1)
      p1%ncalls = 0
      d2 = d1

      ! Setup.
      ires1 = 5
      ires2 = 5
      call dmatd(neq, 0.1_dp, y1, yd1, d1, cj, h, ierr1, wt1, e1, rwm, iwm, p1, st1, &
                 ires1, uround)
      st1%nje = st1%nje + 1
      call ds%setup(p2, st2, 0.1_dp, y2, yd2, d2, wt2, e2, cj, h, uround, ires2, ierr2)

      call check(ierr1 == ierr2, name, 'setup ierr')
      call check(ires1 == ires2, name, 'setup ires')
      call check(st1%nre == st2%nre .and. st1%nje == st2%nje, name, 'stats')
      call check(all(y1 == y2) .and. all(yd1 == yd2), name, 'y, ydot')
      call check(all(d1 == d2) .and. all(wt1 == wt2) .and. all(e1 == e2), name, 'work')
      call check(all(rwm(1:lenpd) == ds%matrix), name, 'matrix')
      call check(all(iwm(liwp:liwp + neq - 1) == ds%pivots), name, 'pivots')
      call check(p1%ncalls == p2%ncalls, name, 'calls')
      if (mode == singular) call check(ierr1 /= 0, name, 'singular expected')
      if (mode == failing .and. .not. user_jac) call check(ires1 < 0, name, 'ires < 0')
      if (mode == normal) call check(ierr1 == 0 .and. ires1 >= 0, name, 'normal')

      ! Solve and precondition.
      if (ierr1 == 0 .and. ires1 >= 0) then
         call dslvd(neq, b1, rwm, iwm)
         call ds%solve(p2, st2, 0.1_dp, y2, yd2, s, b2, wt2, cj, 0.05_dp, ires2, ierr3)
         call check(ires2 == 0 .and. ierr3 == 0, name, 'solve ires, ierr')
         call check(all(b1 == b2), name, 'solution')
         call check(.not. all(b1 == sin([(real(i, dp), i=1, neq)])), name, 'changed')
         b1 = cos([(real(i, dp), i=1, neq)])
         b2 = b1
         call dslvd(neq, b1, rwm, iwm)
         call ds%precondition(p2, 0.1_dp, y2, yd2, s, e2, cj, wt2, b2, 0.05_dp, ierr4)
         call check(ierr4 == 0, name, 'precondition ierr')
         call check(all(b1 == b2), name, 'precondition')
         call check(all(y1 == y2) .and. all(yd1 == yd2), name, 'y, ydot after solve')
      end if

      ncases = ncases + 1
      print '(a,a)', 'ok  ', trim(name)
   end subroutine run_case

   pure subroutine setup_problem(p, neq, banded, ml, mu, mode)
      type(test_problem), intent(out) :: p
      integer, intent(in) :: neq, ml, mu, mode
      logical, intent(in) :: banded

      p%neq = neq
      p%mode = mode
      p%packed = banded
      ! Fail at the last residual of the finite differences.
      p%fail_at = merge(min(ml + mu + 1, neq), neq, banded)
      if (banded) then
         p%lo = ml
         p%up = mu
         p%ldab = 2*ml + mu + 1
      else
         p%lo = neq - 1
         p%up = neq - 1
         p%ldab = neq
      end if
   end subroutine setup_problem

   impure subroutine check(ok, name, what)
      logical, intent(in) :: ok
      character(len=*), intent(in) :: name, what

      if (.not. ok) then
         print '(a,a,a,a)', 'FAIL ', trim(name), ': ', what
         error stop 1
      end if
   end subroutine check

end program test_direct_solver
