module daskr_linear_solver
!! The linear solvers of the Newton iterations: the abstract type [[linear_solver]],
!! and the iteration matrix and linear solver for the direct methods (dense and
!! banded).

   use daskr_kinds, only: dp, i8, zero
   use daskr_linpack, only: dgbfa, dgbsl, dgefa, dgesl
   use daskr_problem, only: dae_problem
   use daskr_stats, only: daskr_statistics
   implicit none
   private

   public :: linear_solver, setup_t, solve_t, precondition_t
   public :: direct_solver

   type, abstract :: linear_solver
      !! Linear solver of the Newton iterations, for the systems with the iteration
      !! matrix `dG/dy + cj*dG/dydot`: a direct method that factorizes the matrix, or a
      !! Krylov method with a preconditioner. The solver keeps the matrix or the work
      !! arrays between the calls; the preconditioner is part of the [[dae_problem]].
      integer :: neq = 0
         !! Size of the problem.
      logical :: iterative = .false.
         !! `.true.` for a Krylov method.
      logical :: has_setup = .true.
         !! `.true.` if `setup` must be called before `solve`: always for a direct
         !! method; for a Krylov method, if the preconditioner has a setup
         !! (`info(15) = 1`).
      real(dp) :: cj_setup = zero
         !! Value of `cj` at the last call of `setup` (`cjold` in DASKR). Set by the
         !! caller.
   contains
      procedure(setup_t), deferred :: setup
      procedure(solve_t), deferred :: solve
      procedure(precondition_t), deferred :: precondition
   end type linear_solver

   type, extends(linear_solver) :: direct_solver
      !! Direct linear solver: dense or banded iteration matrix, factorized with LINPACK.
      private
      integer :: mtype = 0
         !! Type of the matrix: `1`: dense, user-supplied Jacobian; `2`: dense,
         !! finite differences; `4`: banded, user-supplied Jacobian; `5`: banded,
         !! finite differences.
      integer :: ml = 0
         !! Lower half-bandwidth (banded matrix).
      integer :: mu = 0
         !! Upper half-bandwidth (banded matrix).
      real(dp), allocatable :: matrix(:)
         !! Iteration matrix, and its LU factors after `setup`. Length `neq**2` (dense)
         !! or `(2*ml + mu + 1)*neq` (banded, LINPACK band storage).
      integer, allocatable :: pivots(:)
         !! Pivots of the LU factorization; length `neq`.
      real(dp), allocatable :: y_save(:)
         !! Saved values of `y` in the banded finite-difference case; length
         !! `neq/(ml + mu + 1) + 1`.
      real(dp), allocatable :: ydot_save(:)
         !! Saved values of `ydot` in the banded finite-difference case; same length as
         !! `y_save`.
   contains
      procedure :: init => direct_solver_init
      procedure :: setup => direct_solver_setup
      procedure :: solve => direct_solver_solve
      procedure :: precondition => direct_solver_precondition
   end type direct_solver

   abstract interface

      impure subroutine setup_t(self, problem, stats, t, y, ydot, delta, wt, wk, cj, h, &
                                uround, ires, ierr)
         !! Evaluate and factorize the iteration matrix, or set up the preconditioner.
         !! Counts one evaluation of the matrix (`stats%nje`), and the residuals it
         !! evaluates.
         import :: linear_solver, dae_problem, daskr_statistics, dp
         class(linear_solver), intent(inout) :: self
         class(dae_problem), intent(inout) :: problem
         type(daskr_statistics), intent(inout) :: stats
         real(dp), intent(in) :: t
         real(dp), intent(inout) :: y(self%neq)
            !! Changed during the call, restored at the end.
         real(dp), intent(inout) :: ydot(self%neq)
            !! Changed during the call, restored at the end.
         real(dp), intent(inout) :: delta(self%neq)
            !! Residual at `(t, y, ydot)`.
         real(dp), intent(inout) :: wt(self%neq)
            !! Error weights.
         real(dp), intent(inout) :: wk(self%neq)
            !! Work array.
         real(dp), intent(in) :: cj
         real(dp), intent(in) :: h
         real(dp), intent(in) :: uround
         integer, intent(inout) :: ires
            !! Error flag of the residual: negative if it failed.
         integer, intent(out) :: ierr
            !! `0`: success; nonzero: the matrix is singular, or the setup failed.
      end subroutine setup_t

      impure subroutine solve_t(self, problem, stats, t, y, ydot, savr, x, wt, cj, &
                                epslin, ires, ierr)
         !! Solve the linear system of a Newton iteration. Counts the linear iterations,
         !! the calls of the preconditioner and the residuals that the solver evaluates.
         import :: linear_solver, dae_problem, daskr_statistics, dp
         class(linear_solver), intent(inout) :: self
         class(dae_problem), intent(inout) :: problem
         type(daskr_statistics), intent(inout) :: stats
         real(dp), intent(in) :: t
         real(dp), intent(in) :: y(self%neq)
         real(dp), intent(in) :: ydot(self%neq)
         real(dp), intent(in) :: savr(self%neq)
            !! Residual at `(t, y, ydot)`. Not used by a direct method.
         real(dp), intent(inout) :: x(self%neq)
            !! On entry, the residual; on exit, the Newton step.
         real(dp), intent(inout) :: wt(self%neq)
            !! Error weights. A Krylov method scales them during the call.
         real(dp), intent(in) :: cj
         real(dp), intent(in) :: epslin
            !! Tolerance of a Krylov method.
         integer, intent(out) :: ires
            !! Error flag of the residual: negative if it failed.
         integer, intent(out) :: ierr
            !! `0`: success; `1`: recoverable failure; `-1`: unrecoverable failure.
      end subroutine solve_t

      impure subroutine precondition_t(self, problem, t, y, ydot, savr, wk, cj, wt, r, &
                                       epslin, ierr)
         !! Apply the inverse of the iteration matrix (direct method) or of the left
         !! preconditioner (Krylov method) to `r`. Used by the line search of the initial
         !! condition calculation. Counts nothing.
         import :: linear_solver, dae_problem, dp
         class(linear_solver), intent(inout) :: self
         class(dae_problem), intent(inout) :: problem
         real(dp), intent(in) :: t
         real(dp), intent(in) :: y(self%neq)
         real(dp), intent(in) :: ydot(self%neq)
         real(dp), intent(in) :: savr(self%neq)
            !! Residual at `(t, y, ydot)`.
         real(dp), intent(inout) :: wk(self%neq)
            !! Work array.
         real(dp), intent(in) :: cj
         real(dp), intent(inout) :: wt(self%neq)
            !! Error weights. A Krylov method scales them during the call.
         real(dp), intent(inout) :: r(self%neq)
            !! On entry, the vector; on exit, the result.
         real(dp), intent(in) :: epslin
         integer, intent(out) :: ierr
            !! `0`: success; nonzero: the preconditioner failed.
      end subroutine precondition_t

   end interface

contains

   pure subroutine direct_solver_init(self, neq, banded, user_jacobian, ml, mu, ierr)
   !! Select the type of matrix (as the driver does from `info(5)` and `info(6)`) and
   !! allocate the arrays. `ml` and `mu` are not checked.
      class(direct_solver), intent(inout) :: self
      integer, intent(in) :: neq
         !! Problem size.
      logical, intent(in) :: banded
         !! `.true.` for a banded matrix.
      logical, intent(in) :: user_jacobian
         !! `.true.` if the Jacobian is supplied by the problem; `.false.` for finite
         !! differences.
      integer, intent(in) :: ml
         !! Lower half-bandwidth (used only if `banded`).
      integer, intent(in) :: mu
         !! Upper half-bandwidth (used only if `banded`).
      integer, intent(out) :: ierr
         !! `0` success; `1` out of memory, or a matrix with more elements than
         !! `huge(0)`. After an error the arrays are not allocated.

      integer :: lenpd, msave
      integer(i8) :: lenpd8

      self%neq = neq
      self%iterative = .false.
      self%has_setup = .true.
      if (banded) then
         self%ml = ml
         self%mu = mu
         lenpd8 = (2_i8*ml + mu + 1)*neq
         lenpd = int(min(lenpd8, int(huge(0), i8)))
         msave = int(min(neq/(int(ml, i8) + mu + 1) + 1, int(huge(0), i8)))
         if (user_jacobian) then
            self%mtype = 4
         else
            self%mtype = 5
         end if
      else
         self%ml = 0
         self%mu = 0
         lenpd8 = int(neq, i8)**2
         lenpd = int(min(lenpd8, int(huge(0), i8)))
         msave = 0
         if (user_jacobian) then
            self%mtype = 1
         else
            self%mtype = 2
         end if
      end if

      call direct_solver_free(self)
      ierr = 0
      if (lenpd8 > huge(0)) then
         ierr = 1
         return
      end if
      allocate (self%matrix(lenpd), self%pivots(neq), stat=ierr)
      if (ierr == 0 .and. self%mtype == 5) then
         allocate (self%y_save(msave), self%ydot_save(msave), stat=ierr)
      end if
      if (ierr /= 0) then
         ierr = 1
         call direct_solver_free(self)
         return
      end if
      self%matrix = zero
      self%pivots = 0
      if (self%mtype == 5) then
         self%y_save = zero
         self%ydot_save = zero
      end if

   end subroutine direct_solver_init

   pure subroutine direct_solver_free(self)
   !! Deallocates the arrays that are allocated.
      class(direct_solver), intent(inout) :: self

      if (allocated(self%matrix)) deallocate (self%matrix)
      if (allocated(self%pivots)) deallocate (self%pivots)
      if (allocated(self%y_save)) deallocate (self%y_save)
      if (allocated(self%ydot_save)) deallocate (self%ydot_save)
   end subroutine direct_solver_free

   impure subroutine direct_solver_setup(self, problem, stats, t, y, ydot, delta, wt, &
                                         wk, cj, h, uround, ires, ierr)
   !! Compute and factorize the iteration matrix; counts one evaluation
   !! (`stats%nje`), and the residuals of the finite differences (`stats%nre`).
      class(direct_solver), intent(inout) :: self
      class(dae_problem), intent(inout) :: problem
      type(daskr_statistics), intent(inout) :: stats
      real(dp), intent(in) :: t
      real(dp), intent(inout) :: y(self%neq)
      real(dp), intent(inout) :: ydot(self%neq)
      real(dp), intent(inout) :: delta(self%neq)
      real(dp), intent(inout) :: wt(self%neq)
      real(dp), intent(inout) :: wk(self%neq)
      real(dp), intent(in) :: cj
      real(dp), intent(in) :: h
      real(dp), intent(in) :: uround
      integer, intent(inout) :: ires
      integer, intent(out) :: ierr

      integer :: i, i1, i2, ii, j, k, l, lenpd, mba, mband, meb1, meband, n, neq, &
                 nrow
      real(dp) :: del, delinv, squr, ypsave, ysave
      logical :: isdense

      neq = self%neq
      stats%nje = stats%nje + 1
      ierr = 0

      select case (self%mtype)
      case (1)
         ! Dense user-supplied matrix.
         isdense = .true.
         lenpd = size(self%matrix)
         self%matrix = zero
         call problem%jacobian(t, y, ydot, cj, lenpd, self%matrix, ires)
         if (ires < 0) return

      case (2)
         ! Dense finite-difference-generated matrix.
         isdense = .true.
         ires = 0
         nrow = 0
         squr = sqrt(uround)
         do i = 1, neq
            del = max(squr*max(abs(y(i)), abs(h*ydot(i))), 1/wt(i))
            del = sign(del, h*ydot(i))
            del = (y(i) + del) - y(i)
            ysave = y(i)
            ypsave = ydot(i)
            y(i) = y(i) + del
            ydot(i) = ydot(i) + cj*del
            call problem%residual(t, y, ydot, cj, wk, ires)
            stats%nre = stats%nre + 1
            if (ires < 0) return
            delinv = 1/del
            do l = 1, neq
               self%matrix(nrow + l) = (wk(l) - delta(l))*delinv
            end do
            nrow = nrow + neq
            y(i) = ysave
            ydot(i) = ypsave
         end do

      case (4)
         ! Banded user-supplied matrix.
         isdense = .false.
         lenpd = size(self%matrix)
         self%matrix = zero
         call problem%jacobian(t, y, ydot, cj, lenpd, self%matrix, ires)
         if (ires < 0) return
         meband = 2*self%ml + self%mu + 1

      case (5)
         ! Banded finite-difference-generated matrix.
         isdense = .false.
         mband = self%ml + self%mu + 1
         mba = min(mband, neq)
         meband = mband + self%ml
         meb1 = meband - 1
         ires = 0
         squr = sqrt(uround)
         do j = 1, mba
            do n = j, neq, mband
               k = (n - j)/mband + 1
               self%y_save(k) = y(n)
               self%ydot_save(k) = ydot(n)
               del = max(squr*max(abs(y(n)), abs(h*ydot(n))), 1/wt(n))
               del = sign(del, h*ydot(n))
               del = (y(n) + del) - y(n)
               y(n) = y(n) + del
               ydot(n) = ydot(n) + cj*del
            end do
            call problem%residual(t, y, ydot, cj, wk, ires)
            stats%nre = stats%nre + 1
            if (ires < 0) return
            do n = j, neq, mband
               k = (n - j)/mband + 1
               y(n) = self%y_save(k)
               ydot(n) = self%ydot_save(k)
               del = max(squr*max(abs(y(n)), abs(h*ydot(n))), 1/wt(n))
               del = sign(del, h*ydot(n))
               del = (y(n) + del) - y(n)
               delinv = 1/del
               i1 = max(1, (n - self%mu))
               i2 = min(neq, (n + self%ml))
               ii = n*meb1 - self%ml
               do i = i1, i2
                  self%matrix(ii + i) = (wk(i) - delta(i))*delinv
               end do
            end do
         end do

      case default
         ! Not possible with the checks of the driver. Treated as a failure.
         ierr = 1
         return

      end select

      if (isdense) then
         call dgefa(self%matrix, neq, neq, self%pivots, ierr)
      else
         call dgbfa(self%matrix, meband, neq, self%ml, self%mu, self%pivots, ierr)
      end if

   end subroutine direct_solver_setup

   pure subroutine direct_solver_solve(self, problem, stats, t, y, ydot, savr, x, wt, &
                                       cj, epslin, ires, ierr)
   !! Solve the linear system with the LU factors of the last `setup`.
   !! `savr`, `wt`, `cj` and `epslin` are not used.
      class(direct_solver), intent(inout) :: self
      class(dae_problem), intent(inout) :: problem
      type(daskr_statistics), intent(inout) :: stats
      real(dp), intent(in) :: t
      real(dp), intent(in) :: y(self%neq)
      real(dp), intent(in) :: ydot(self%neq)
      real(dp), intent(in) :: savr(self%neq)
      real(dp), intent(inout) :: x(self%neq)
      real(dp), intent(inout) :: wt(self%neq)
      real(dp), intent(in) :: cj
      real(dp), intent(in) :: epslin
      integer, intent(out) :: ires
      integer, intent(out) :: ierr

      ires = 0
      ierr = 0
      call direct_solver_lusolve(self, x)

   end subroutine direct_solver_solve

   pure subroutine direct_solver_precondition(self, problem, t, y, ydot, savr, wk, cj, &
                                              wt, r, epslin, ierr)
   !! Apply the inverse of the iteration matrix to `r`. Only `r` is used.
      class(direct_solver), intent(inout) :: self
      class(dae_problem), intent(inout) :: problem
      real(dp), intent(in) :: t
      real(dp), intent(in) :: y(self%neq)
      real(dp), intent(in) :: ydot(self%neq)
      real(dp), intent(in) :: savr(self%neq)
      real(dp), intent(inout) :: wk(self%neq)
      real(dp), intent(in) :: cj
      real(dp), intent(inout) :: wt(self%neq)
      real(dp), intent(inout) :: r(self%neq)
      real(dp), intent(in) :: epslin
      integer, intent(out) :: ierr

      ierr = 0
      call direct_solver_lusolve(self, r)

   end subroutine direct_solver_precondition

   pure subroutine direct_solver_lusolve(self, x)
   !! Back-substitution with the LU factors.
      class(direct_solver), intent(in) :: self
      real(dp), intent(inout) :: x(self%neq)

      integer :: meband

      select case (self%mtype)
      case (1, 2)
         ! dense matrix.
         call dgesl(self%matrix, self%neq, self%neq, self%pivots, x, 0)
      case (4, 5)
         ! banded matrix.
         meband = 2*self%ml + self%mu + 1
         call dgbsl(self%matrix, meband, self%neq, self%ml, self%mu, self%pivots, x, 0)
      case default
         ! Not possible with the checks of the driver: nothing to do.
         continue
      end select

   end subroutine direct_solver_lusolve

end module daskr_linear_solver
