module direct_solver_problem
!! Test problem: \(G_i = \dot y_i (1 + 0.1 y_i) + \sum_j a_{ij} y_j + 0.1 y_i y_{k(i)}\),
!! with a dense or banded coupling.
   use iso_fortran_env, only: real64
   use daskr_problem, only: dae_problem
   implicit none
   integer, parameter :: dp = real64
   real(dp), parameter :: zero = 0.0_dp
   private
   public :: test_problem, normal, singular, failing

   integer, parameter :: normal = 0, singular = 1, failing = 2

   type, extends(dae_problem) :: test_problem
      integer :: lo = 0, up = 0
         !! Half-bandwidths of the coupling (`neq - 1` for a dense coupling).
      integer :: clo = -1, cup = -1
         !! If not negative, half-bandwidths of the coupling in `jacobian`, instead of
         !! `lo` and `up`, which then only define the banded storage.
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

      integer :: i, j, k, lo, up
      real(dp) :: a(self%neq, self%neq)

      if (self%mode == singular) return
      lo = merge(self%clo, self%lo, self%clo >= 0)
      up = merge(self%cup, self%up, self%cup >= 0)
      a = zero
      do i = 1, self%neq
         k = min(self%neq, i + up)
         a(i, i) = a(i, i) + 0.1_dp*ydot(i) + 0.1_dp*y(k) + cj*(1 + 0.1_dp*y(i))
         a(i, k) = a(i, k) + 0.1_dp*y(i)
         do j = max(1, i - lo), min(self%neq, i + up)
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
!! The type `direct_solver` against independent computations in this file: the iteration
!! matrix from the Jacobian routine of the problem, or from finite differences taken one
!! column at a time (the type groups the columns of a banded matrix), factorized and
!! solved with the LINPACK routines called directly. The results must be identical bit by
!! bit. As the components of the type are private, only its behavior is tested: the
!! flags, the counters, the arguments that must be restored, and the solutions of `solve`
!! and `precondition`.

   use iso_fortran_env, only: real64
   use direct_solver_problem, only: test_problem, normal, singular, failing
   use daskr_stats, only: daskr_statistics
   use daskr_linear_solver, only: direct_solver
   use daskr_linpack, only: dgbfa, dgbsl, dgefa, dgesl
   implicit none
   integer, parameter :: dp = real64
   real(dp), parameter :: zero = 0.0_dp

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

   impure subroutine reference_matrix(p, neq, banded, user_jac, ml, mu, t, y, ydot, &
                                      delta, wt, cj, h, uround, a, piv, ierr)
   !! Independent iteration matrix, LU factors and pivots, in the storage of LINPACK.
   !! `p` is a copy of the problem that is not counted.
      type(test_problem), intent(inout) :: p
      integer, intent(in) :: neq, ml, mu
      logical, intent(in) :: banded, user_jac
      real(dp), intent(in) :: t, y(neq), ydot(neq), delta(neq), wt(neq), cj, h, uround
      real(dp), allocatable, intent(out) :: a(:)
      integer, intent(out) :: piv(neq), ierr

      real(dp) :: dm(neq, neq), yp(neq), ydp(neq), wk(neq), del
      integer :: i, j, meband, ires

      meband = 2*ml + mu + 1
      ires = 0
      if (banded) then
         allocate (a(meband*neq), source=zero)
      else
         allocate (a(neq**2), source=zero)
      end if

      if (user_jac) then
         call p%jacobian(t, y, ydot, cj, size(a), a, ires)
      else
         ! Finite differences, one column at a time.
         do j = 1, neq
            del = max(sqrt(uround)*max(abs(y(j)), abs(h*ydot(j))), 1/wt(j))
            del = sign(del, h*ydot(j))
            del = (y(j) + del) - y(j)
            yp = y
            ydp = ydot
            yp(j) = yp(j) + del
            ydp(j) = ydp(j) + cj*del
            call p%residual(t, yp, ydp, cj, wk, ires)
            dm(:, j) = (wk - delta)*(1/del)
         end do
         if (banded) then
            do j = 1, neq
               do i = max(1, j - mu), min(neq, j + ml)
                  a((j - 1)*meband + ml + mu + 1 + i - j) = dm(i, j)
               end do
            end do
         else
            a = reshape(dm, [neq**2])
         end if
      end if

      if (banded) then
         call dgbfa(a, meband, neq, ml, mu, piv, ierr)
      else
         call dgefa(a, neq, neq, piv, ierr)
      end if
   end subroutine reference_matrix

   pure subroutine reference_solve(a, piv, neq, banded, ml, mu, b)
      real(dp), intent(in) :: a(:)
      integer, intent(in) :: piv(:), neq, ml, mu
      logical, intent(in) :: banded
      real(dp), intent(inout) :: b(neq)

      if (banded) then
         call dgbsl(a, 2*ml + mu + 1, neq, ml, mu, piv, b, 0)
      else
         call dgesl(a, neq, neq, piv, b, 0)
      end if
   end subroutine reference_solve

   impure subroutine run_stale(neq, banded, ml, mu)
   !! Two setups with a user Jacobian that writes only its nonzero entries, on the same
   !! solver: the first with a wide coupling (full for dense storage, `ml`, `mu` for
   !! banded storage), the second with a diagonal coupling, so that the first leaves
   !! nonzero factors where the second Jacobian is zero. The solution after the second
   !! setup must be identical to the one of a new solver that has only the second setup,
   !! and to the one of the independent matrix and solve: they are only if the setup
   !! zeroes the matrix before calling the user Jacobian.
      integer, intent(in) :: neq, ml, mu
      logical, intent(in) :: banded

      type(test_problem) :: pw, pn
      type(direct_solver) :: ds, fresh
      type(daskr_statistics) :: st
      real(dp), allocatable :: a(:), y(:), yd(:), d(:), wt(:), e(:), b1(:), b2(:), b3(:)
      real(dp), allocatable :: s(:)
      integer, allocatable :: piv(:)
      real(dp) :: cj, uround
      integer :: i, k, ires, ierr, ierr_ref
      integer :: ierr_init
      character(len=80) :: name

      write (name, '(a,l1,a,i0,a,i0)') 'stale matrix: banded=', banded, ' ml=', ml, &
         ' mu=', mu

      pw%neq = neq
      pw%lo = ml
      pw%up = mu
      pw%packed = banded
      pw%ldab = merge(2*ml + mu + 1, neq, banded)
      if (.not. banded) then
         pw%clo = neq - 1
         pw%cup = neq - 1
      end if
      pn = pw
      pn%clo = 0
      pn%cup = 0

      call ds%init(neq, banded, .true., ml, mu, ierr_init)
      call check(ierr_init == 0, 'init', 'init failed')
      allocate (y(neq), yd(neq), d(neq), wt(neq), e(neq), b1(neq), b2(neq), b3(neq), &
                s(neq), piv(neq))
      uround = epsilon(1.0_dp)
      s = zero
      d = zero
      e = zero
      ires = 0

      do k = 1, 2
         do i = 1, neq
            y(i) = 1.0_dp + 0.3_dp*real(i, dp) - 0.05_dp*real(i*i, dp) + 0.1_dp*k
            yd(i) = 0.2_dp*real(i, dp) - 0.7_dp
            wt(i) = 1/(1.0e-4_dp*abs(y(i)) + 1.0e-6_dp)
            b1(i) = sin(real(i, dp))
         end do
         b2 = b1
         b3 = b1
         cj = 0.7_dp*k

         ! k=1: wide coupling; k=2: diagonal coupling, on the same solver.
         if (k == 1) then
            call ds%setup(pw, st, 0.1_dp, y, yd, d, wt, e, cj, 0.0123_dp, uround, ires, &
                          ierr)
         else
            call ds%setup(pn, st, 0.1_dp, y, yd, d, wt, e, cj, 0.0123_dp, uround, ires, &
                          ierr)
         end if
         call check(ierr == 0 .and. ires == 0, name, 'setup flags')
         call ds%solve(pn, st, 0.1_dp, y, yd, s, b1, wt, cj, 0.05_dp, ires, ierr)
         call check(ierr == 0, name, 'solve')

         ! A really new solver, one setup with the same Jacobian.
         call fresh%init(neq, banded, .true., ml, mu, ierr_init)
         call check(ierr_init == 0, 'init', 'init failed')
         if (k == 1) then
            call fresh%setup(pw, st, 0.1_dp, y, yd, d, wt, e, cj, 0.0123_dp, uround, &
                             ires, ierr)
         else
            call fresh%setup(pn, st, 0.1_dp, y, yd, d, wt, e, cj, 0.0123_dp, uround, &
                             ires, ierr)
         end if
         call fresh%solve(pn, st, 0.1_dp, y, yd, s, b2, wt, cj, 0.05_dp, ires, ierr)
         call check(all(b1 == b2), name, 'matrix zeroed by setup')

         ! Independent computation.
         if (k == 1) then
            call reference_matrix(pw, neq, banded, .true., ml, mu, 0.1_dp, y, yd, d, wt, &
                                  cj, 0.0123_dp, uround, a, piv, ierr_ref)
         else
            call reference_matrix(pn, neq, banded, .true., ml, mu, 0.1_dp, y, yd, d, wt, &
                                  cj, 0.0123_dp, uround, a, piv, ierr_ref)
         end if
         call check(ierr_ref == 0, name, 'reference factorization')
         call reference_solve(a, piv, neq, banded, ml, mu, b3)
         call check(all(b1 == b3), name, 'solution')
      end do

      ncases = ncases + 1
      print '(a,a)', 'ok  ', trim(name)
   end subroutine run_stale

   impure subroutine run_case(neq, banded, user_jac, ml, mu, mode)
      integer, intent(in) :: neq, ml, mu, mode
      logical, intent(in) :: banded, user_jac

      type(test_problem) :: p, pref
      type(direct_solver) :: ds
      type(daskr_statistics) :: st
      real(dp), allocatable :: a(:), y(:), yd(:), d(:), wt(:), e(:), b(:), bref(:), s(:)
      real(dp), allocatable :: y0(:), yd0(:), d0(:), wt0(:)
      integer, allocatable :: piv(:)
      real(dp) :: cj, h, uround
      integer :: i, ires, ierr, ierr_ref, nre_expected
      integer :: ierr_init
      logical :: fd_failure
      character(len=80) :: name

      write (name, '(a,i0,a,l1,a,i0,a,i0,a,l1,a,i0)') 'neq=', neq, ' banded=', banded, &
         ' ml=', ml, ' mu=', mu, ' user_jac=', user_jac, ' mode=', mode

      call setup_problem(p, neq, banded, ml, mu, mode)
      pref = p
      pref%mode = merge(normal, mode, mode == failing)

      call ds%init(neq, banded, user_jac, ml, mu, ierr_init)
      call check(ierr_init == 0, 'init', 'init failed')
      call check(.not. ds%iterative .and. ds%has_setup, name, 'flags')

      ! Inputs.
      allocate (y(neq), yd(neq), d(neq), wt(neq), e(neq), b(neq), s(neq), piv(neq))
      do i = 1, neq
         y(i) = 1.0_dp + 0.3_dp*real(i, dp) - 0.05_dp*real(i*i, dp)
         yd(i) = 0.2_dp*real(i, dp) - 0.7_dp
         wt(i) = 1/(1.0e-4_dp*abs(y(i)) + 1.0e-6_dp)
         e(i) = 0.01_dp*real(i, dp)
         b(i) = sin(real(i, dp))
         s(i) = cos(real(i, dp))
      end do
      cj = 0.7_dp
      h = 0.0123_dp
      uround = epsilon(1.0_dp)
      d = zero
      ires = 0
      if (mode /= singular) call p%residual(0.0_dp, y, yd, cj, d, ires)
      p%ncalls = 0
      pref%ncalls = 0
      y0 = y
      yd0 = yd
      d0 = d
      wt0 = wt

      ! The independent matrix and solution (before the setup, which changes `e`).
      call reference_matrix(pref, neq, banded, user_jac, ml, mu, 0.1_dp, y, yd, d, wt, &
                            cj, h, uround, a, piv, ierr_ref)
      bref = b
      if (ierr_ref == 0) call reference_solve(a, piv, neq, banded, ml, mu, bref)

      ! Setup.
      ires = 5
      call ds%setup(p, st, 0.1_dp, y, yd, d, wt, e, cj, h, uround, ires, ierr)

      fd_failure = mode == failing .and. .not. user_jac
      call check(st%nje == 1, name, 'nje')
      if (fd_failure) then
         ! The residual fails at the call `fail_at`, which is the last.
         call check(ires < 0 .and. ierr == 0, name, 'ires < 0')
         call check(p%ncalls == p%fail_at .and. st%nre == p%fail_at, name, 'calls')
      else
         if (user_jac) then
            nre_expected = 0
         else if (banded) then
            nre_expected = min(ml + mu + 1, neq)
         else
            nre_expected = neq
         end if
         call check(st%nre == nre_expected .and. p%ncalls == nre_expected, name, &
                    'calls')
         call check(ierr == ierr_ref, name, 'setup ierr')
         call check(ires == merge(5, 0, user_jac), name, 'setup ires')
         call check(all(y == y0) .and. all(yd == yd0), name, 'y, ydot restored')
         call check(all(d == d0) .and. all(wt == wt0), name, 'delta, wt unchanged')
         if (mode == singular) call check(ierr /= 0, name, 'singular expected')
         if (mode == normal) call check(ierr == 0, name, 'normal')
      end if

      ! Solve and precondition.
      if (.not. fd_failure .and. ierr == 0) then
         call ds%solve(p, st, 0.1_dp, y, yd, s, b, wt, cj, 0.05_dp, ires, ierr)
         call check(ires == 0 .and. ierr == 0, name, 'solve ires, ierr')
         call check(all(b == bref), name, 'solution')
         call check(.not. all(b == sin([(real(i, dp), i=1, neq)])), name, 'changed')
         call check(all(y == y0) .and. all(yd == yd0), name, 'y, ydot after solve')
         b = cos([(real(i, dp), i=1, neq)])
         bref = b
         call reference_solve(a, piv, neq, banded, ml, mu, bref)
         call ds%precondition(p, 0.1_dp, y, yd, s, e, cj, wt, b, 0.05_dp, ierr)
         call check(ierr == 0, name, 'precondition ierr')
         call check(all(b == bref), name, 'precondition')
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
