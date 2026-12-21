module daskr_banpre
!! # Preconditioner Routines for Banded Problems
!!
!! This module provides a general-purpose banded preconditioner for use with the [[daskr]]
!! solver, with the Krylov linear system method.
!!
!! When using [[daskr]] to solve a problem \(G(t,y,\dot{y}) = 0\), whose Jacobian
!! \( J = \partial G/ \partial y + c_J \partial G/ \partial \dot{y} \), where \(c_J\) is a
!! scalar, is either banded or approximately equal to a banded matrix, the type
!! [[banded_preconditioner]] can be used to generate a banded approximation to
!! \(J\) as the preconditioner and to solve the resulting banded linear system, in
!! conjunction with the Krylov method option.
!!
!! Other than the user-supplied residual routine `res` defining \(G(t,y,\dot{y})\), the only
!! other inputs required by these routines are the half-bandwidth parameters \(\mathrm{ml}\)
!! and \(\mathrm{mu}\) of the approximate banded Jacobian. If the system size is \(\mathrm{neq}\),
!! the half-bandwidths are defined as integers between 0 and \(\mathrm{neq} -1\) such that
!! only elements with indices \((i,j)\) satisfying \( -\mathrm{ml} \le j, i \le \mathrm{mu} \)
!! are to be retained in the preconditioner. For example, if \(\mathrm{ml} = \mathrm{mu} = 0\),
!! a diagonal matrix will be generated as the preconditioner. The banded preconditioner is
!! obtained by difference quotient approximations. If the true problem Jacobian is not banded
!! but is approximately equal to a matrix that is banded, the procedure used here will have
!! the effect of lumping the elements outside of the band onto the elements within the band.
!!
!! ## Usage
!!
!! A program holds a [[banded_preconditioner]] (for example, in the data behind the
!! `data` pointer of the callbacks) and:
!!
!! * calls `init(neq, ml, mu, ierr)` once, before the integration;
!! * calls `setup(res, data, neq, t, y, ydot, savr, rwt, h, cj, ierr)` from its `psetup`
!!   callback, passing the `res` and `data` of the problem and the arguments of `psetup`;
!! * calls `solve(b, ierr)` from its `psolve` callback.
!!
!! The object owns its work arrays, so that several objects can be used at the same time,
!! also in different threads.
!!
!! ## Example
!!
!! The program [[example_heat]] demonstrates the use of this preconditioner.

   use iso_c_binding, only: c_ptr
   use daskr_kinds, only: dp, i8, one
   use daskr_problem, only: res_t
   implicit none
   private

   public :: banded_preconditioner

   type :: banded_preconditioner
   !! Banded approximation of the iteration matrix, by finite differences, and its LU
   !! factors. It owns all its data.
   !!
   !! Error flags `ierr` of `setup` and `solve`: `0` success; `> 0` the matrix is singular
   !! (recoverable: DASKR tries a smaller step); the nonzero `ierr` set by `res` (positive
   !! recoverable, negative stop), as it is, without further calls of `res`; `-99` the
   !! object is not initialized or `neq` differs from the size given to `init`.
      integer, public :: nre = 0
         !! Number of calls of `res` made by `setup`, since `init`.
      integer, private :: neq = 0
      integer, private :: ml = 0
      integer, private :: mu = 0
      real(dp), allocatable, private :: p(:)
         !! Band storage of LINPACK of the matrix, then of its LU factors.
      real(dp), allocatable, private :: ysave(:)
      real(dp), allocatable, private :: ydsave(:)
      real(dp), allocatable, private :: yw(:)
         !! Copy of `y`, which is perturbed.
      real(dp), allocatable, private :: ydw(:)
         !! Copy of `ydot`, which is perturbed.
      real(dp), allocatable, private :: wk(:)
      integer, allocatable, private :: ipvt(:)
      logical, private :: factored = .false.
         !! `setup` succeeded since `init`: `solve` can be called.
   contains
      procedure :: init => banded_preconditioner_init
      procedure :: setup => banded_preconditioner_setup
      procedure :: solve => banded_preconditioner_solve
   end type banded_preconditioner

contains

   pure subroutine ban_perturb(j, neq, mband, h, cj, rewt, y, ydot, ysave, ydsave)
   !! Saves and perturbs the components `j, j + mband, ...` of `y` and `ydot`.
      integer, intent(in) :: j
      integer, intent(in) :: neq
      integer, intent(in) :: mband
      real(dp), intent(in) :: h
      real(dp), intent(in) :: cj
      real(dp), intent(in) :: rewt(*)
      real(dp), intent(inout) :: y(*)
      real(dp), intent(inout) :: ydot(*)
      real(dp), intent(out) :: ysave(*)
      real(dp), intent(out) :: ydsave(*)

      real(dp) :: del, sqrt_uround
      integer :: k, n

      sqrt_uround = sqrt(epsilon(one))
      do n = j, neq, mband
         k = (n - j)/mband + 1
         ysave(k) = y(n)
         ydsave(k) = ydot(n)
         del = sqrt_uround*max(abs(y(n)), abs(h*ydot(n)), abs(1/rewt(n)))
         del = sign(del, h*ydot(n))
         del = (y(n) + del) - y(n)
         y(n) = y(n) + del
         ydot(n) = ydot(n) + cj*del
      end do

   end subroutine ban_perturb

   pure subroutine ban_difference( &
      j, neq, ml, mu, h, rewt, delta, savr, y, ydot, ysave, ydsave, p)
   !! Restores the components of `y` and `ydot` perturbed by `ban_perturb`, and stores in
   !! `p` the difference quotients of the residual `delta` of the perturbed state.
      integer, intent(in) :: j
      integer, intent(in) :: neq
      integer, intent(in) :: ml
      integer, intent(in) :: mu
      real(dp), intent(in) :: h
      real(dp), intent(in) :: rewt(*)
      real(dp), intent(in) :: delta(*)
      real(dp), intent(in) :: savr(*)
      real(dp), intent(inout) :: y(*)
      real(dp), intent(inout) :: ydot(*)
      real(dp), intent(in) :: ysave(*)
      real(dp), intent(in) :: ydsave(*)
      real(dp), intent(inout) :: p(*)

      real(dp) :: del, delinv, sqrt_uround
      integer :: i, i1, i2, ii, k, mband, meb1, n

      mband = ml + mu + 1
      meb1 = mband + ml - 1
      sqrt_uround = sqrt(epsilon(one))
      do n = j, neq, mband
         k = (n - j)/mband + 1
         y(n) = ysave(k)
         ydot(n) = ydsave(k)
         del = sqrt_uround*max(abs(y(n)), abs(h*ydot(n)), abs(1/rewt(n)))
         del = sign(del, h*ydot(n))
         del = (y(n) + del) - y(n)
         delinv = 1/del
         i1 = max(1, n - mu)
         i2 = min(neq, n + ml)
         ii = n*meb1 - ml
         do i = i1, i2
            p(ii + i) = (delta(i) - savr(i))*delinv
         end do
      end do

   end subroutine ban_difference

   pure subroutine banded_preconditioner_free(self)
   !! Deallocates the arrays that are allocated.
      type(banded_preconditioner), intent(inout) :: self

      if (allocated(self%p)) deallocate (self%p)
      if (allocated(self%ysave)) deallocate (self%ysave)
      if (allocated(self%ydsave)) deallocate (self%ydsave)
      if (allocated(self%yw)) deallocate (self%yw)
      if (allocated(self%ydw)) deallocate (self%ydw)
      if (allocated(self%wk)) deallocate (self%wk)
      if (allocated(self%ipvt)) deallocate (self%ipvt)
   end subroutine banded_preconditioner_free

   pure subroutine banded_preconditioner_init(self, neq, ml, mu, ierr)
   !! Sets the dimensions and allocates the arrays of the preconditioner. It can be called
   !! again to change them.
      class(banded_preconditioner), intent(inout) :: self
      integer, intent(in) :: neq
         !! Problem size.
      integer, intent(in) :: ml
         !! Lower half-bandwidth, `0 <= ml <= neq - 1`.
      integer, intent(in) :: mu
         !! Upper half-bandwidth, `0 <= mu <= neq - 1`.
      integer, intent(out) :: ierr
         !! `0` success; `1` illegal `neq` (`< 1`); `2` illegal `ml`; `3` illegal `mu`;
         !! `4` out of memory (or an array with more than `huge(0)` elements). The object
         !! is unusable after an error; after
         !! out of memory it holds no memory.

      integer :: nsave
      self%neq = 0
      self%factored = .false.
      if (neq < 1) then
         ierr = 1
      else if (ml < 0 .or. ml > neq - 1) then
         ierr = 2
      else if (mu < 0 .or. mu > neq - 1) then
         ierr = 3
      else
         ierr = 0
      end if
      if (ierr /= 0) return

      self%neq = neq
      self%nre = 0
      self%ml = ml
      self%mu = mu
      call banded_preconditioner_free(self)
      if ((2_i8*ml + mu + 1)*neq > huge(0) .or. int(neq, i8) + 1 > huge(0)) then
         ierr = 4
         self%neq = 0
         return
      end if
      nsave = neq/(ml + mu + 1) + 1
      allocate (self%p((2*ml + mu + 1)*neq), self%ysave(nsave), self%ydsave(nsave), &
                self%yw(neq), self%ydw(neq), self%wk(neq), self%ipvt(neq), stat=ierr)
      if (ierr /= 0) then
         ierr = 4
         self%neq = 0
         call banded_preconditioner_free(self)
         return
      end if
      self%p = 0
      self%ipvt = 0

   end subroutine banded_preconditioner_init

   impure subroutine banded_preconditioner_setup(self, res, data, neq, t, y, ydot, savr, &
                                                 rwt, h, cj, ierr)
   !! Computes the banded approximation of the iteration matrix, by
   !! `min(ml + mu + 1, neq)` calls of `res`, and its LU factorization ([[dgbfa]]). To
   !! be called from `psetup`.
      use daskr_linpack, only: dgbfa

      class(banded_preconditioner), intent(inout) :: self
      procedure(res_t) :: res
         !! Residual of the problem.
      type(c_ptr), intent(in) :: data
         !! User data, passed to `res`.
      integer, intent(in) :: neq
         !! Problem size.
      real(dp), intent(in) :: t
         !! Independent variable.
      real(dp), intent(in) :: y(neq)
         !! Solution.
      real(dp), intent(in) :: ydot(neq)
         !! Derivative of the solution.
      real(dp), intent(in) :: savr(neq)
         !! Residual at `(t, y, ydot)`.
      real(dp), intent(in) :: rwt(neq)
         !! Reciprocal error weights.
      real(dp), intent(in) :: h
         !! Step size.
      real(dp), intent(in) :: cj
         !! Scalar of the iteration matrix.
      integer, intent(out) :: ierr
         !! `0` success; `> 0` singular matrix; the `ierr` of `res`, if nonzero; `-99` not
         !! initialized or wrong `neq`.

      integer :: j, mba, ml, mu

      ierr = 0
      self%factored = .false.
      if (self%neq < 1 .or. neq /= self%neq) then
         ierr = -99
         return
      end if
      ml = self%ml
      mu = self%mu
      mba = min(ml + mu + 1, neq)
      self%yw = y
      self%ydw = ydot

      do j = 1, mba
         call ban_perturb(j, neq, ml + mu + 1, h, cj, rwt, self%yw, self%ydw, &
                          self%ysave, self%ydsave)
         ierr = 0
         call res(neq, t, self%yw, self%ydw, cj, self%wk, ierr, data)
         self%nre = self%nre + 1
         if (ierr /= 0) return
         call ban_difference(j, neq, ml, mu, h, rwt, self%wk, savr, self%yw, self%ydw, &
                             self%ysave, self%ydsave, self%p)
      end do

      call dgbfa(self%p, 2*ml + mu + 1, neq, ml, mu, self%ipvt, ierr)
      self%factored = ierr == 0

   end subroutine banded_preconditioner_setup

   pure subroutine banded_preconditioner_solve(self, b, ierr)
   !! Solves \(P x = b\) with the LU factors of the last `setup` ([[dgbsl]]). To be called
   !! from `psolve`.
      use daskr_linpack, only: dgbsl

      class(banded_preconditioner), intent(in) :: self
      real(dp), intent(inout) :: b(:)
         !! Right-hand side on entry, solution on return.
      integer, intent(out) :: ierr
         !! `0` success; `-99` no successful `setup` since `init`, or wrong size of `b`.

      if (.not. self%factored .or. self%neq < 1 .or. size(b) /= self%neq) then
         ierr = -99
         return
      end if
      ierr = 0
      call dgbsl(self%p, 2*self%ml + self%mu + 1, self%neq, self%ml, self%mu, &
                 self%ipvt, b, 0)

   end subroutine banded_preconditioner_solve

end module daskr_banpre
