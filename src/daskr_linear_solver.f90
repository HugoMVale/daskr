!-----------------------------------------------------------------------------------------
! Adapted from original Fortran code in `original/solver/ddaskr.f`
!-----------------------------------------------------------------------------------------

module daskr_linear_solver
!! The linear solvers of the Newton iterations: the abstract type [[linear_solver]],
!! and the iteration matrix and linear solver for the direct methods (dense and
!! banded).

   use daskr_kinds, only: dp, zero
   use daskr_linpack, only: dgbfa, dgbsl, dgefa, dgesl
   use daskr_problem, only: dae_problem
   use daskr_stats, only: daskr_statistics
   implicit none
   private

   public :: linear_solver, setup_t, solve_t, precondition_t
   public :: direct_solver
   public :: dmatd, dslvd

   ! Positions in `iwm` of the procedures `dmatd` and `dslvd`, which keep the layout of
   ! the integer work array of DASKR. They and the procedures serve only as references of
   ! the tests, and go in task 6.1.
   integer, parameter, public :: iwloc_ml = 1
   integer, parameter, public :: iwloc_mu = 2
   integer, parameter, public :: iwloc_mtype = 4
   integer, parameter, public :: iwloc_npd = 22
   integer, parameter, public :: iwloc_liwp = 30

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
      !! The components are public: the tests read them.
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

      subroutine setup_t(self, problem, stats, t, y, ydot, delta, wt, wk, cj, h, uround, &
                         ires, ierr)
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

      subroutine solve_t(self, problem, stats, t, y, ydot, savr, x, wt, cj, epslin, &
                         ires, ierr)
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

      subroutine precondition_t(self, problem, t, y, ydot, savr, wk, cj, wt, r, epslin, &
                                ierr)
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

   subroutine direct_solver_init(self, neq, banded, user_jacobian, ml, mu)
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

      integer :: lenpd, msave

      self%neq = neq
      self%iterative = .false.
      self%has_setup = .true.
      if (banded) then
         self%ml = ml
         self%mu = mu
         lenpd = (2*ml + mu + 1)*neq
         msave = neq/(ml + mu + 1) + 1
         if (user_jacobian) then
            self%mtype = 4
         else
            self%mtype = 5
         end if
      else
         self%ml = 0
         self%mu = 0
         lenpd = neq**2
         msave = 0
         if (user_jacobian) then
            self%mtype = 1
         else
            self%mtype = 2
         end if
      end if

      if (allocated(self%matrix)) deallocate (self%matrix)
      if (allocated(self%pivots)) deallocate (self%pivots)
      if (allocated(self%y_save)) deallocate (self%y_save)
      if (allocated(self%ydot_save)) deallocate (self%ydot_save)
      allocate (self%matrix(lenpd), self%pivots(neq))
      self%matrix = zero
      self%pivots = 0
      if (self%mtype == 5) then
         allocate (self%y_save(msave), self%ydot_save(msave))
         self%y_save = zero
         self%ydot_save = zero
      end if

   end subroutine direct_solver_init

   subroutine direct_solver_setup(self, problem, stats, t, y, ydot, delta, wt, wk, cj, &
                                  h, uround, ires, ierr)
   !! Compute and factorize the iteration matrix (as [[dmatd]]); counts one evaluation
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

   subroutine direct_solver_solve(self, problem, stats, t, y, ydot, savr, x, wt, cj, &
                                  epslin, ires, ierr)
   !! Solve the linear system with the LU factors of the last `setup` (as [[dslvd]]).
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

   subroutine direct_solver_precondition(self, problem, t, y, ydot, savr, wk, cj, wt, r, &
                                         epslin, ierr)
   !! Apply the inverse of the iteration matrix to `r` (as [[dslvd]]). Only `r` is used.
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

   subroutine direct_solver_lusolve(self, x)
   !! Back-substitution with the LU factors, as [[dslvd]].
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

   subroutine dmatd( &
      neq, t, y, ydot, delta, cj, h, ierr, ewt, e, &
      rwm, iwm, problem, stats, ires, uround)
   !! This routine computes the iteration matrix:
   !!
   !! $$ J = \partial G/ \partial y + c_J \partial G/ \partial \dot{y} $$
   !!
   !! Here \(J\) is computed by the user-supplied routine `jac` if `mtype` is 1 or 4, or
   !! by numerical difference quotients if `mtype` is 2 or 5.

      integer, intent(in) :: neq
         !! Problem size.
      real(dp), intent(in) :: t
         !! Independent variable.
      real(dp), intent(inout) :: y(neq)
         !! Solution vector.
      real(dp), intent(inout) :: ydot(neq)
         !! Derivative of solution vector.
      real(dp), intent(inout) :: delta(neq)
         !! Residual evaluated at (t,y,y').
      real(dp), intent(in) :: cj
         !! Scalar used in forming the system Jacobian.
      real(dp), intent(in) :: h
         !! Current stepsize in integration.
      integer, intent(out) :: ierr
         !! Error flag returned by [[dgefa]] and [[dgbfa]].
         !!     `0`: matrix is not singular.
         !! `k > 0`: matrix is singular, or `mtype` has an unexpected value (`k = 1`).
      real(dp), intent(inout) :: ewt(neq)
         !! Vector of error weights for computing norms.
      real(dp), intent(inout) :: e(neq)
         !! Real work array.
      real(dp), intent(inout) :: rwm(*)
         !! Real workspace for matrices. On output, it contains the LU decomposition
         !! of the iteration matrix.
      integer, intent(inout) :: iwm(*)
         !! Integer workspace containing matrix information.
      class(dae_problem), intent(inout) :: problem
         !! The problem: residual and Jacobian routines.
      type(daskr_statistics), intent(inout) :: stats
         !! Counters; `nre` is updated.
      integer, intent(inout) :: ires
         !! Error flag from `res`.
      real(dp), intent(in) :: uround
         !! Unit roundoff error.

      integer :: i, i1, i2, ii, ipsave, isave, j, k, l, lenpd, lipvt, mba, mband, meb1, &
                 meband, msave, mtype, n, nrow
      real(dp) :: del, delinv, squr, ypsave, ysave
      logical :: isdense

      lipvt = iwm(iwloc_liwp)
      mtype = iwm(iwloc_mtype)
      ierr = 0

      select case (mtype)
      case (1)
         ! Dense user-supplied matrix.
         isdense = .true.
         lenpd = iwm(iwloc_npd)
         rwm(1:lenpd) = zero
         call problem%jacobian(t, y, ydot, cj, lenpd, rwm, ires)

      case (2)
         ! Dense finite-difference-generated matrix.
         isdense = .true.
         ires = 0
         nrow = 0
         squr = sqrt(uround)
         do i = 1, neq
            del = max(squr*max(abs(y(i)), abs(h*ydot(i))), 1/ewt(i))
            del = sign(del, h*ydot(i))
            del = (y(i) + del) - y(i)
            ysave = y(i)
            ypsave = ydot(i)
            y(i) = y(i) + del
            ydot(i) = ydot(i) + cj*del
            call problem%residual(t, y, ydot, cj, e, ires)
            stats%nre = stats%nre + 1
            if (ires < 0) return
            delinv = 1/del
            do l = 1, neq
               rwm(nrow + l) = (e(l) - delta(l))*delinv
            end do
            nrow = nrow + neq
            y(i) = ysave
            ydot(i) = ypsave
         end do

      case (4)
         ! Banded user-supplied matrix.
         isdense = .false.
         lenpd = iwm(iwloc_npd)
         rwm(1:lenpd) = zero
         call problem%jacobian(t, y, ydot, cj, lenpd, rwm, ires)
         meband = 2*iwm(iwloc_ml) + iwm(iwloc_mu) + 1

      case (5)
         ! Banded finite-difference-generated matrix.
         isdense = .false.
         mband = iwm(iwloc_ml) + iwm(iwloc_mu) + 1
         mba = min(mband, neq)
         meband = mband + iwm(iwloc_ml)
         meb1 = meband - 1
         msave = (neq/mband) + 1
         isave = iwm(iwloc_npd)
         ipsave = isave + msave
         ires = 0
         squr = sqrt(uround)
         do j = 1, mba
            do n = j, neq, mband
               k = (n - j)/mband + 1
               rwm(isave + k) = y(n)
               rwm(ipsave + k) = ydot(n)
               del = max(squr*max(abs(y(n)), abs(h*ydot(n))), 1/ewt(n))
               del = sign(del, h*ydot(n))
               del = (y(n) + del) - y(n)
               y(n) = y(n) + del
               ydot(n) = ydot(n) + cj*del
            end do
            call problem%residual(t, y, ydot, cj, e, ires)
            stats%nre = stats%nre + 1
            if (ires < 0) return
            do n = j, neq, mband
               k = (n - j)/mband + 1
               y(n) = rwm(isave + k)
               ydot(n) = rwm(ipsave + k)
               del = max(squr*max(abs(y(n)), abs(h*ydot(n))), 1/ewt(n))
               del = sign(del, h*ydot(n))
               del = (y(n) + del) - y(n)
               delinv = 1/del
               i1 = max(1, (n - iwm(iwloc_mu)))
               i2 = min(neq, (n + iwm(iwloc_ml)))
               ii = n*meb1 - iwm(iwloc_ml)
               do i = i1, i2
                  rwm(ii + i) = (e(i) - delta(i))*delinv
               end do
            end do
         end do

      case default
         ! Not possible with the checks of the driver. Treated as a failure.
         ierr = 1
         return

      end select

      if (isdense) then
         call dgefa(rwm, neq, neq, iwm(lipvt), ierr)
      else
         call dgbfa(rwm, meband, neq, iwm(iwloc_ml), iwm(iwloc_mu), iwm(lipvt), ierr)
      end if

   end subroutine dmatd

   subroutine dslvd(neq, delta, rwm, iwm)
   !! This routine manages the solution of the linear system arising in the Newton
   !! iteration. Real matrix information and real temporary storage is stored in the array
   !! `rwm`, while integer matrix information is stored in the array `iwm`.
   !! For a dense matrix, the LINPACK routine [[dgesl]] is called. For a banded matrix,
   !! the LINPACK routine [[dgbsl]] is called.


      integer, intent(in) :: neq
         !! Problem size.
      real(dp), intent(inout) :: delta(neq)
         !! On entry, the right-hand side vector of the linear system to be solved,
         !! and, on exit, the solution vector.
      real(dp), intent(inout) :: rwm(*)
         !! Real workspace for the linear system solver.
      integer, intent(inout) :: iwm(*)
         !! Integer workspace for the linear system solver.

      integer :: lipvt, meband, mtype

      lipvt = iwm(iwloc_liwp)
      mtype = iwm(iwloc_mtype)

      select case (mtype)
      case (1, 2)
         ! dense matrix.
         call dgesl(rwm, neq, neq, iwm(lipvt), delta, 0)
      case (4, 5)
         ! banded matrix.
         meband = 2*iwm(iwloc_ml) + iwm(iwloc_mu) + 1
         call dgbsl(rwm, meband, neq, iwm(iwloc_ml), iwm(iwloc_mu), iwm(lipvt), delta, 0)
      case default
         ! Not possible with the checks of the driver: nothing to do.
         continue
      end select

   end subroutine dslvd

end module daskr_linear_solver
