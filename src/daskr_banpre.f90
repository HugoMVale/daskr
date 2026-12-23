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
!! The only inputs are the half-bandwidth parameters \(\mathrm{ml}\) and
!! \(\mathrm{mu}\) of the approximate banded Jacobian. If the system size is
!! \(\mathrm{neq}\), the half-bandwidths are integers between 0 and \(\mathrm{neq} -1\) such that
!! only elements with indices \((i,j)\) satisfying \( -\mathrm{ml} \le j - i \le \mathrm{mu} \)
!! are to be retained in the preconditioner. For example, if \(\mathrm{ml} = \mathrm{mu} = 0\),
!! a diagonal matrix will be generated as the preconditioner. The banded preconditioner is
!! obtained by difference quotient approximations. If the true problem Jacobian is not banded
!! but is approximately equal to a matrix that is banded, the procedure used here will have
!! the effect of lumping the elements outside of the band onto the elements within the band.
!!
!! ## Usage
!!
!! ```fortran
!! status = solver%initialize(res, neq, config, &
!!                            linear_solver=krylov_solver(banded_preconditioner(ml, mu)))
!! ```
!!
!! It can also be a part of a preconditioner that the user writes, whose procedures then call
!! `initialize`, `setup` and `solve` of the part.
!!
!! ## Example
!!
!! The program [[example_heat]] demonstrates the use of this preconditioner.

   use daskr_kinds, only: dp, i8, one
   use daskr_linpack, only: dgbfa, dgbsl
   use daskr_solver_types, only: base_preconditioner, newton_system
   implicit none
   private

   public :: banded_preconditioner

   type, extends(base_preconditioner) :: banded_preconditioner
   !! Banded approximation of the iteration matrix, by finite differences, and its LU
   !! factors. It owns all its data.
   !!
   !! Error flags `ierr` of `setup` and `solve`: `0` success; `> 0` the matrix is singular
   !! (recoverable: DASKR tries a smaller step), or a recoverable failure of the residual;
   !! `< 0` the residual stops the integration, or (`-99`) the object is not initialized or
   !! `neq` differs from the size given to `initialize`.
      integer :: ml = 0
         !! Lower half-bandwidth, `0 <= ml <= neq - 1`.
      integer :: mu = 0
         !! Upper half-bandwidth, `0 <= mu <= neq - 1`.
      integer, private :: neq = 0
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
         !! `setup` succeeded since `initialize`: `solve` can be called.
   contains
      procedure :: check => banded_preconditioner_check
      procedure :: initialize => banded_preconditioner_initialize
      procedure :: setup => banded_preconditioner_setup
      procedure :: solve => banded_preconditioner_solve
   end type banded_preconditioner

   interface banded_preconditioner
      module procedure :: new_banded_preconditioner
   end interface banded_preconditioner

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

   pure function new_banded_preconditioner(ml, mu) result(preconditioner)
   !! Banded preconditioner with the half-bandwidths `ml` and `mu`.
      integer, intent(in) :: ml
      integer, intent(in) :: mu
      type(banded_preconditioner) :: preconditioner

      preconditioner%ml = ml
      preconditioner%mu = mu
   end function new_banded_preconditioner

   pure function banded_preconditioner_check(self, neq) result(ierr)
   !! Checks the options for a problem of size `neq`: `0` legal; `1` illegal `neq` (`< 1`);
   !! `2` illegal `ml`; `3` illegal `mu`.
      class(banded_preconditioner), intent(in) :: self
      integer, intent(in) :: neq
      integer :: ierr

      if (neq < 1) then
         ierr = 1
      else if (self%ml < 0 .or. self%ml > neq - 1) then
         ierr = 2
      else if (self%mu < 0 .or. self%mu > neq - 1) then
         ierr = 3
      else
         ierr = 0
      end if
   end function banded_preconditioner_check

   impure subroutine banded_preconditioner_initialize(self, neq, ierr)
   !! Checks the options and allocates the arrays. The object is unusable after an error;
   !! after out of memory it holds no memory.
      class(banded_preconditioner), intent(inout) :: self
      integer, intent(in) :: neq
         !! Problem size.
      integer, intent(out) :: ierr
         !! `0` success; `-1` illegal options (see `check`); `1` out of memory (or an array
         !! with more than `huge(0)` elements).

      integer :: nsave

      self%neq = 0
      self%factored = .false.
      ierr = 0
      if (self%check(neq) /= 0) ierr = -1
      if (ierr /= 0) return

      call banded_preconditioner_free(self)
      ierr = 1
      if ((2_i8*self%ml + self%mu + 1)*neq > huge(0) .or. int(neq, i8) + 1 > huge(0)) return
      nsave = neq/(self%ml + self%mu + 1) + 1
      allocate (self%p((2*self%ml + self%mu + 1)*neq), self%ysave(nsave), &
                self%ydsave(nsave), self%yw(neq), self%ydw(neq), self%wk(neq), &
                self%ipvt(neq), stat=ierr)
      if (ierr /= 0) then
         ierr = 1
         call banded_preconditioner_free(self)
         return
      end if
      self%neq = neq
      self%p = 0
      self%ipvt = 0

   end subroutine banded_preconditioner_initialize

   impure subroutine banded_preconditioner_setup(self, system, ierr)
   !! Computes the banded approximation of the iteration matrix, by
   !! `min(ml + mu + 1, neq)` residuals, and its LU factorization ([[dgbfa]]).
      class(banded_preconditioner), intent(inout) :: self
      type(newton_system), intent(inout) :: system
      integer, intent(out) :: ierr

      integer :: j, ml, mu, neq

      ierr = 0
      self%factored = .false.
      neq = system%neq
      if (self%neq < 1 .or. neq /= self%neq) then
         ierr = -99
         return
      end if
      ml = self%ml
      mu = self%mu
      self%yw = system%y
      self%ydw = system%ydot

      do j = 1, min(ml + mu + 1, neq)
         call ban_perturb(j, neq, ml + mu + 1, system%h, system%cj, system%weights, &
                          self%yw, self%ydw, self%ysave, self%ydsave)
         call system%eval_residual(self%yw, self%ydw, self%wk, ierr)
         if (ierr /= 0) return
         call ban_difference(j, neq, ml, mu, system%h, system%weights, self%wk, &
                             system%residual, self%yw, self%ydw, self%ysave, &
                             self%ydsave, self%p)
      end do

      call dgbfa(self%p, 2*ml + mu + 1, neq, ml, mu, self%ipvt, ierr)
      self%factored = ierr == 0

   end subroutine banded_preconditioner_setup

   impure subroutine banded_preconditioner_solve(self, system, b, ierr)
   !! Solves \(P x = b\) with the LU factors of the last `setup` ([[dgbsl]]).
      class(banded_preconditioner), intent(inout) :: self
      type(newton_system), intent(inout) :: system
      real(dp), intent(inout) :: b(system%neq)
         !! Right-hand side on entry, solution on return.
      integer, intent(out) :: ierr
         !! `0` success; `-99` no successful `setup` since `initialize`, or wrong size.

      if (.not. self%factored .or. system%neq /= self%neq) then
         ierr = -99
         return
      end if
      ierr = 0
      call dgbsl(self%p, 2*self%ml + self%mu + 1, self%neq, self%ml, self%mu, &
                 self%ipvt, b, 0)

   end subroutine banded_preconditioner_solve

end module daskr_banpre
