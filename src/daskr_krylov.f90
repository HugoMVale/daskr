module daskr_krylov
!! Preconditioned GMRES for the Krylov methods.

   use daskr_kinds, only: dp, zero, one
   use daskr_blas_interfaces, only: daxpy, dcopy, ddot, dnrm2, dscal
   use daskr_linear_solver, only: linear_solver
   use daskr_problem, only: dae_problem
   use daskr_stats, only: daskr_statistics
   implicit none
   private

   public :: krylov_solver
   public :: dslvk, dspigm, datv, dorth, dheqr, dhels

   ! Positions in `iwm` of the procedure `dslvk`, which keeps the layout of the integer
   ! work array of DASKR. They and the procedure serve only as references of the tests,
   ! and go in task 6.1.
   integer, parameter, public :: iwloc_miter = 23
   integer, parameter, public :: iwloc_maxl = 24
   integer, parameter, public :: iwloc_kmp = 25
   integer, parameter, public :: iwloc_nrmax = 26

   type, extends(linear_solver) :: krylov_solver
      !! Preconditioned GMRES with restarts, as linear solver of the Newton iterations.
      !! The Krylov basis and the other work arrays are components, which [[init]]
      !! allocates; the preconditioner belongs to the [[dae_problem]].
      integer :: maxl = 0
         !! Maximum dimension of the Krylov subspace (`iwork(24)`).
      integer :: kmp = 0
         !! Number of vectors against which the new Krylov vector is orthogonalized
         !! (`iwork(25)`); `kmp == maxl` is full orthogonalization.
      integer :: nrmax = 0
         !! Maximum number of restarts of GMRES (`iwork(26)`).
      real(dp) :: sqrtn = zero
         !! Square root of `neq`.
      real(dp) :: rsqrtn = zero
         !! Reciprocal of the square root of `neq`.
      real(dp), allocatable :: v(:, :)
         !! Orthonormal basis of the Krylov subspace, `(neq, maxl + 1)`. In [[dslvk]],
         !! the last column is `rwm(lr)`, which overlaps `r`; this is harmless there,
         !! because `r` is only work space after the first column is formed.
      real(dp), allocatable :: r(:)
         !! Right-hand side of the system being solved by GMRES, `(neq + 1)`.
      real(dp), allocatable :: hes(:, :)
         !! Hessenberg matrix, `(maxl + 1, maxl)`.
      real(dp), allocatable :: q(:)
         !! Givens rotations, `(2*maxl)`.
      real(dp), allocatable :: wk(:)
         !! Work array, `(neq)`: the incomplete orthogonalization, and the temporary
         !! vector of [[datv]] and the preconditioner. In [[dslvk]] it is `rwm(lwk)`,
         !! of length `min(1, maxl - kmp)*neq`, which overlaps `dl` if `kmp == maxl`;
         !! this is harmless there, because `dl` is not used while `wk` is.
      real(dp), allocatable :: dl(:)
         !! Residual of the restarts, `(neq)`.
      real(dp), allocatable :: z(:)
         !! Solution of GMRES for the current restart, `(neq)`.
   contains
      procedure :: init => krylov_solver_init
      procedure :: setup => krylov_solver_setup
      procedure :: solve => krylov_solver_solve
      procedure :: precondition => krylov_solver_precondition
   end type krylov_solver

contains

   pure subroutine krylov_solver_init(self, neq, maxl, kmp, nrmax, has_setup)
   !! Set the parameters of the solver and allocate its work arrays. The arguments
   !! are not checked: the driver does it.
      class(krylov_solver), intent(inout) :: self
         !! The solver.
      integer, intent(in) :: neq
         !! Problem size.
      integer, intent(in) :: maxl
         !! Maximum dimension of the Krylov subspace.
      integer, intent(in) :: kmp
         !! Number of vectors for the orthogonalization, `kmp <= maxl`.
      integer, intent(in) :: nrmax
         !! Maximum number of restarts.
      logical, intent(in) :: has_setup
         !! `.true.` if the preconditioner has a setup (`info(15) = 1`).

      ! A pure procedure cannot have a polymorphic `intent(out)` argument: reset by hand
      if (allocated(self%v)) deallocate (self%v, self%r, self%hes, self%q, self%wk, &
                                         self%dl, self%z)
      self%cj_setup = zero
      self%neq = neq
      self%iterative = .true.
      self%has_setup = has_setup
      self%maxl = maxl
      self%kmp = kmp
      self%nrmax = nrmax
      self%sqrtn = sqrt(real(neq, dp))
      self%rsqrtn = 1.0_dp/self%sqrtn
      allocate (self%v(neq, maxl + 1), self%r(neq + 1), self%hes(maxl + 1, maxl))
      allocate (self%q(2*maxl), self%wk(neq))
      allocate (self%dl(neq), self%z(neq))

   end subroutine krylov_solver_init

   impure subroutine krylov_solver_setup(self, problem, stats, t, y, ydot, delta, wt, &
                                         wk, cj, h, uround, ires, ierr)
   !! Set up the preconditioner, with `problem%psetup`. Counts one evaluation of the
   !! matrix (`stats%nje`).
      class(krylov_solver), intent(inout) :: self
         !! The solver.
      class(dae_problem), intent(inout) :: problem
         !! The problem: preconditioner setup.
      type(daskr_statistics), intent(inout) :: stats
         !! Counters; `nje` is updated.
      real(dp), intent(in) :: t
         !! Independent variable.
      real(dp), intent(inout) :: y(self%neq)
         !! Solution vector.
      real(dp), intent(inout) :: ydot(self%neq)
         !! Derivative of the solution vector.
      real(dp), intent(inout) :: delta(self%neq)
         !! Residual at `(t, y, ydot)`.
      real(dp), intent(inout) :: wt(self%neq)
         !! Error weights.
      real(dp), intent(inout) :: wk(self%neq)
         !! Work array.
      real(dp), intent(in) :: cj
         !! Scalar used in forming the system Jacobian.
      real(dp), intent(in) :: h
         !! Current step size.
      real(dp), intent(in) :: uround
         !! Unit roundoff error. Not used.
      integer, intent(inout) :: ires
         !! Error flag of the residual.
      integer, intent(out) :: ierr
         !! Error flag of the preconditioner setup: `0` on success.

      ierr = 0
      call problem%psetup(t, y, ydot, wt, delta, wk, h, cj, ires, ierr)
      stats%nje = stats%nje + 1

   end subroutine krylov_solver_setup

   impure subroutine krylov_solver_solve(self, problem, stats, t, y, ydot, savr, x, wt, &
                                         cj, epslin, ires, ierr)
   !! Solve the linear system of a Newton iteration with GMRES and restarts, as
   !! [[dslvk]]. The weights `wt` are scaled by `1/sqrt(neq)` during the call, which
   !! changes their last bits.
      class(krylov_solver), intent(inout) :: self
         !! The solver.
      class(dae_problem), intent(inout) :: problem
         !! The problem: residual and preconditioner solve.
      type(daskr_statistics), intent(inout) :: stats
         !! Counters; `nli`, `nps`, `ncfl` and `nre` are updated.
      real(dp), intent(in) :: t
         !! Independent variable.
      real(dp), intent(in) :: y(self%neq)
         !! Solution vector.
      real(dp), intent(in) :: ydot(self%neq)
         !! Derivative of the solution vector.
      real(dp), intent(in) :: savr(self%neq)
         !! Residual at `(t, y, ydot)`.
      real(dp), intent(inout) :: x(self%neq)
         !! On entry, the right-hand side; on exit, the solution.
      real(dp), intent(inout) :: wt(self%neq)
         !! Error weights.
      real(dp), intent(in) :: cj
         !! Scalar used in forming the system Jacobian.
      real(dp), intent(in) :: epslin
         !! Tolerance of the linear system solver.
      integer, intent(out) :: ires
         !! Error flag of the residual: negative if it failed.
      integer, intent(out) :: ierr
         !! `0`: success (or `ires < 0`); `1`: GMRES did not converge; `-1`:
         !! unrecoverable error of GMRES.

      integer, parameter :: irst = 1
      integer :: i, iflag, lgmr, neq, npsol, nres, nrsts
      real(dp) :: rhok

      neq = self%neq
      ierr = 0
      ires = 0

      ! Restart strategy for P*X = -F, with zero as initial guess for X.
      call dscal(neq, self%rsqrtn, wt, 1)
      call dcopy(neq, x, 1, self%r, 1)
      x = zero

      ! The first pass approximates X and sets up a transformed system for the
      ! restarts. If convergence is not achieved after nrmax restarts, the linear
      ! solver has failed.
      iflag = 1
      nrsts = -1
      do while ((iflag == 1) .and. (nrsts < self%nrmax) .and. (ires == 0))
         nrsts = nrsts + 1
         if (nrsts > 0) call dcopy(neq, self%dl, 1, self%r, 1)
         call dspigm(neq, t, y, ydot, savr, self%r, wt, self%maxl, &
                     self%kmp, epslin, cj, problem, ires, nres, npsol, self%z, self%v, &
                     self%hes, self%q, lgmr, self%wk, &
                     self%dl, rhok, iflag, irst, nrsts)
         stats%nli = stats%nli + lgmr
         stats%nps = stats%nps + npsol
         stats%nre = stats%nre + nres
         do i = 1, neq
            x(i) = x(i) + self%z(i)
         end do
      end do

      if (ires < 0) then
         stats%ncfl = stats%ncfl + 1
      elseif (iflag /= 0) then
         stats%ncfl = stats%ncfl + 1
         if (iflag > 0) ierr = 1
         if (iflag < 0) ierr = -1
      end if

      call dscal(neq, self%sqrtn, wt, 1)

   end subroutine krylov_solver_solve

   impure subroutine krylov_solver_precondition(self, problem, t, y, ydot, savr, wk, cj, &
                                                wt, r, epslin, ierr)
   !! Apply the inverse of the left preconditioner to `r`, with `problem%psolve`. The
   !! weights `wt` are scaled by `1/sqrt(neq)` during the call.
      class(krylov_solver), intent(inout) :: self
         !! The solver.
      class(dae_problem), intent(inout) :: problem
         !! The problem: preconditioner solve.
      real(dp), intent(in) :: t
         !! Independent variable.
      real(dp), intent(in) :: y(self%neq)
         !! Solution vector.
      real(dp), intent(in) :: ydot(self%neq)
         !! Derivative of the solution vector.
      real(dp), intent(in) :: savr(self%neq)
         !! Residual at `(t, y, ydot)`.
      real(dp), intent(inout) :: wk(self%neq)
         !! Work array.
      real(dp), intent(in) :: cj
         !! Scalar used in forming the system Jacobian.
      real(dp), intent(inout) :: wt(self%neq)
         !! Error weights.
      real(dp), intent(inout) :: r(self%neq)
         !! On entry, the vector; on exit, the result.
      real(dp), intent(in) :: epslin
         !! Tolerance of the preconditioner solve.
      integer, intent(out) :: ierr
         !! Error flag of the preconditioner: `0` on success.

      ierr = 0
      call dscal(self%neq, self%rsqrtn, wt, 1)
      call problem%psolve(t, y, ydot, savr, wk, cj, wt, r, epslin, ierr)
      call dscal(self%neq, self%sqrtn, wt, 1)

   end subroutine krylov_solver_precondition

   impure subroutine dslvk(neq, y, t, ydot, savr, x, ewt, rwm, iwm, problem, stats, &
                           ires, iersl, cj, epslin, sqrtn, rsqrtn, rhok)
   !! This routine uses a restart algorithm and interfaces to [[dspigm]] for the solution
   !! of the linear system arising from a Newton iteration.


      integer, intent(in) :: neq
         !! Problem size.
      real(dp), intent(in) :: y(neq)
         !! Current dependent variables.
      real(dp), intent(in) :: t
         !! Current independent variable.
      real(dp), intent(in) :: ydot(neq)
         !! Current derivatives of dependent variables.
      real(dp), intent(in) :: savr(neq)
         !! Current residual evaluated at `(t, y, ydot)`.
      real(dp), intent(inout) :: x(neq)
         !! On entry, the right-hand side vector of the linear system to be solved,
         !! and, on exit, the solution vector.
      real(dp), intent(inout) :: ewt(neq)
         !! Nonzero elements of the diagonal scaling matrix.
      real(dp), intent(inout) :: rwm(*)
         !! Real work space containing data for the algorithm (Krylov basis vectors,
         !! Hessenberg matrix, etc.).
      integer, intent(inout) :: iwm(*)
         !! Integer work space containing data for the algorithm.
      class(dae_problem), intent(inout) :: problem
         !! The problem: residual and preconditioner routines.
      type(daskr_statistics), intent(inout) :: stats
         !! Counters; `nli`, `nps`, `ncfl` and `nre` are updated.
      integer, intent(out) :: ires
         !! Error flag from `res`.
      integer, intent(out) :: iersl
         !! Error flag.
         !!  `0`: no trouble occurred (or user `res` routine returned `ires < 0`).
         !!  `1`: iterative method failed to converge ([[dspigm]] returned `iflag > 0`).
         !! `-1`: nonrecoverable error in the iterative solver, and an error exit will
         !! occur.
      real(dp), intent(in) :: cj
         !! Scalar used in forming the system Jacobian.
      real(dp), intent(in) :: epslin
         !! Tolerance for linear system solver.
      real(dp), intent(in) :: sqrtn
         !! Square root of `neq`.
      real(dp), intent(in) :: rsqrtn
         !! Reciprocal of square root of `neq`.
      real(dp), intent(out) :: rhok
         !! Weighted norm of the final preconditioned residual.

      integer, parameter :: irst = 1
      integer :: i, iflag, kmp, ldl, lhes, lgmr, lq, lr, lv, lwk, lz, maxl, maxlp1, &
                 miter, npsol, nres, nrmax, nrsts

      maxl = iwm(iwloc_maxl)
      kmp = iwm(iwloc_kmp)
      nrmax = iwm(iwloc_nrmax)
      miter = iwm(iwloc_miter)
      iersl = 0
      ires = 0

      ! Use a restarting strategy to solve the linear system P*X = -F. Parse the work
      ! vector, and perform initializations. Note that zero is the initial guess for X.
      maxlp1 = maxl + 1
      lv = 1
      lr = lv + neq*maxl
      lhes = lr + neq + 1
      lq = lhes + maxl*maxlp1
      lwk = lq + 2*maxl
      ldl = lwk + min(1, maxl - kmp)*neq
      lz = ldl + neq
      call dscal(neq, rsqrtn, ewt, 1)
      call dcopy(neq, x, 1, rwm(lr), 1)
      x = zero

      ! Top of loop for the restart algorithm. Initial pass approximates X and sets up a
      ! transformed system to perform subsequent restarts to update X. NRSTS is
      ! initialized to -1, because restarting does not occur until after the first pass.
      ! Update NRSTS; conditionally copy DL to R; call the DSPIGM algorithm to solve A*Z =
      ! R; updated counters; update X with the residual solution.
      ! Note: if convergence is not achieved after NRMAX restarts, then the linear solver
      ! is considered to have failed.
      iflag = 1
      nrsts = -1
      do while ((iflag == 1) .and. (nrsts < nrmax) .and. (ires == 0))
         nrsts = nrsts + 1
         if (nrsts > 0) call dcopy(neq, rwm(ldl), 1, rwm(lr), 1)
         call dspigm(neq, t, y, ydot, savr, rwm(lr), ewt, maxl, &
                     kmp, epslin, cj, problem, ires, nres, npsol, rwm(lz), rwm(lv), &
                     rwm(lhes), rwm(lq), lgmr, rwm(lwk), &
                     rwm(ldl), rhok, iflag, irst, nrsts)
         stats%nli = stats%nli + lgmr
         stats%nps = stats%nps + npsol
         stats%nre = stats%nre + nres
         do i = 1, neq
            x(i) = x(i) + rwm(lz + i - 1)
         end do
      end do

      ! The restart scheme is finished. Test IRES and IFLAG to see if convergence was not
      ! achieved, and set flags accordingly.
      if (ires < 0) then
         stats%ncfl = stats%ncfl + 1
      elseif (iflag /= 0) then
         stats%ncfl = stats%ncfl + 1
         if (iflag > 0) iersl = 1
         if (iflag < 0) iersl = -1
      end if

      ! Rescale EWT, and return.
      call dscal(neq, sqrtn, ewt, 1)

   end subroutine dslvk

   impure subroutine dspigm(neq, t, y, ydot, savr, r, wght, maxl, kmp, epslin, cj, &
                            problem, ires, nres, npsol, z, v, hes, q, lgmr, wk, dl, &
                            rhok, iflag, irst, nrsts)
   !! This routine solves the linear system \(A z = r\) using a scaled preconditioned
   !! version of the generalized minimum residual method. An initial guess of \(z=0\) is
   !! assumed.



      integer, intent(in) :: neq
         !! Problem size.
      real(dp), intent(in) :: t
         !! Current independent variable.
      real(dp), intent(in) :: y(neq)
         !! Current dependent variables.
      real(dp), intent(in) :: ydot(neq)
         !! Current derivatives of dependent variables.
      real(dp), intent(in) :: savr(neq)
         !! Current residual evaluated at `(t, y, ydot)`.
      real(dp), intent(inout) :: r(neq + 1)
         !! On entry, the right hand side vector. Also used as workspace when computing
         !! the final approximation and will therefore be destroyed. `r` is the same as
         !! `v(:,maxl+1)` in the call to this routine.
      real(dp), intent(in) :: wght(neq)
         !! Nonzero elements of the diagonal scaling matrix.
      integer, intent(in) :: maxl
         !! Maximum allowable order of the matrix `hes`.
      integer, intent(in) :: kmp
         !! Number of previous vectors the new vector `vnew` must be made orthogonal to
         !! (`kmp <= maxl`).
      real(dp), intent(in) :: epslin
         !! Tolerance on residuals \(Az - r\) in weighted rms norm.
      real(dp), intent(in) :: cj
         !! Scalar used in forming the system Jacobian.
      class(dae_problem), intent(inout) :: problem
         !! The problem: residual and preconditioner routines.
      integer, intent(inout) :: ires
         !! Error flag from `res`.
      integer, intent(inout) :: nres
         !! Number of calls to `res`.
      integer, intent(inout) :: npsol
         !! Number of calls to `psol`.
      real(dp), intent(out) :: z(neq)
         !! Final computed approximation to the solution of the system \(Az = r\).
      real(dp), intent(inout) :: v(neq, *)
         !! Matrix of shape `(neq,lgmr+1)` containing the `lgmr` orthogonal vectors
         !! `v(:,1)` to `v(:,lgmr)`.
      real(dp), intent(out) :: hes(maxl + 1, maxl)
         !! Upper triangular factor of the QR decomposition of the upper Hessenberg matrix
         !! whose entries are the scaled inner-products of `A*v(:,i)` and `v(:,k)`.
      real(dp), intent(inout) :: q(2*maxl)
         !! Components of the Givens rotations used in the QR decomposition of `hes`. It
         !! is loaded in [[dheqr]] and used in [[dhels]].
      integer, intent(out) :: lgmr
         !! The number of iterations performed and the current order of the upper
         !! Hessenberg matrix `hes`.
      real(dp), intent(inout) :: wk(*)
         !! Real work array used by [[datv]] and `psol`.
      real(dp), intent(inout) :: dl(*)
         !! Real work array used for calculation of the residual norm `rhok` when the
         !! method is incomplete (`kmp < maxl`) and/or when using restarting.
      real(dp), intent(out) :: rhok
         !! Weighted norm of the final preconditioned residual.
      integer, intent(out) :: iflag
         !! Error flag. `0`: convergence in `lgmr` iterations, `lgmr <= maxl`. `1`:
         !! convergence test did not pass in `maxl` iterations, but the new residual norm
         !! (`rho`) is less than the old residual norm (`rnrm`), and so `z` is computed.
         !! `2`: convergence test did not pass in `maxl` iterations, new residual norm
         !! (`rho`) is greater than or equal to old residual norm (`rnrm`), and the
         !! initial guess, `z = 0`, is returned. `3`: recoverable error in `psol` caused
         !! by the preconditioner being out of date. `-1`: unrecoverable error in `psol`.
      integer, intent(in) :: irst
         !! Restarting flag. If `irst > 0`, then restarting is being performed.
      integer, intent(in) :: nrsts
         !! Number of restarts on the current call to [[dspigm]]. If `nrsts > 0`, then the
         !! residual `r` is already scaled, and so scaling of `r` is not necessary.

      integer :: info, ierr, k, ll, maxlp1
      real(dp) :: c, dlnorm, prod, rho, rnorm, s, snormw, tem

      ierr = 0
      iflag = 0
      lgmr = 0
      npsol = 0
      nres = 0

      ! The initial guess for Z is 0. The initial residual is therefore
      ! the vector R. Initialize Z to 0.
      z = zero

      ! Apply inverse of left preconditioner to vector R if NRSTS == 0.
      ! Form V(:,1), the scaled preconditioned right hand side.
      if (nrsts == 0) then
         call problem%psolve(t, y, ydot, savr, wk, cj, wght, r, epslin, ierr)
         npsol = 1
         if (ierr /= 0) then
            iflag = psol_iflag(ierr)
            return
         end if
         v(:, 1) = r(1:neq)*wght
      else
         v(:, 1) = r(1:neq)
      end if

      ! Calculate norm of scaled vector V(:,1) and normalize it
      ! If, however, the norm of V(:,1) (i.e. the norm of the preconditioned
      ! residual) is <= EPSLIN, then return with Z=0.
      rnorm = dnrm2(neq, v, 1)
      if (rnorm <= epslin) then
         rhok = rnorm
         return
      end if
      tem = one/rnorm
      call dscal(neq, tem, v(1, 1), 1)

      ! Zero out the HES array.
      hes = zero

      ! Main loop to compute the vectors V(:,2) to V(:,MAXL).
      ! The running product PROD is needed for the convergence test.
      prod = one
      maxlp1 = maxl + 1
      do ll = 1, maxl
         lgmr = ll

         ! Call routine DATV to compute VNEW = ABAR*V(LL), where ABAR is
         ! the matrix A with scaling and inverse preconditioner factors applied.
         call datv(neq, y, t, ydot, savr, v(1, ll), wght, z, &
                   problem, ires, v(1, ll + 1), wk, cj, epslin, ierr, nres, npsol)
         if (ires < 0) return
         if (ierr /= 0) then
            iflag = psol_iflag(ierr)
            return
         end if

         ! Call routine DORTH to orthogonalize the new vector VNEW = V(:,LL+1).
         call dorth(v(1, ll + 1), v, hes, neq, ll, maxlp1, kmp, snormw)
         hes(ll + 1, ll) = snormw

         ! Call routine DHEQR to update the factors of HES.
         call dheqr(hes, maxlp1, ll, q, info, ll)
         if (info == ll) then
            iflag = 2
            z = zero
            return
         end if

         ! Update RHO, the estimate of the norm of the residual R - A*ZL.
         ! If KMP < MAXL, then the vectors V(:,1),...,V(:,LL+1) are not
         ! necessarily orthogonal for LL > KMP.  The vector DL must then
         ! be computed, and its norm used in the calculation of RHO.
         prod = prod*q(2*ll)
         rho = abs(prod*rnorm)
         if ((ll > kmp) .and. (kmp < maxl)) then
            if (ll == kmp + 1) then
               call dcopy(neq, v(1, 1), 1, dl, 1)
               call dl_rotate(neq, kmp, q, v, dl)
            end if
            s = q(2*ll)
            c = q(2*ll - 1)/snormw
            do k = 1, neq
               dl(k) = s*dl(k) + c*v(k, ll + 1)
            end do
            dlnorm = dnrm2(neq, dl, 1)
            rho = rho*dlnorm
         end if

         ! Test for convergence. If passed, compute approximation ZL.
         ! If failed and LL < MAXL, then continue iterating.
         if (rho <= epslin) then
            call dspigm_zl(neq, lgmr, maxlp1, rnorm, hes, q, r, v, wght, z)
            rhok = rho
            return
         end if
         if (ll == maxl) exit

         ! Rescale so that the norm of V(1,LL+1) is one.
         tem = one/snormw
         call dscal(neq, tem, v(1, ll + 1), 1)

      end do

      ! The maximum number of iterations was done without meeting the tolerance. If the
      ! residual norm was not reduced, return Z = 0.
      if (.not. (rho < rnorm)) then
         iflag = 2
         z = zero
         return
      end if

      ! The tolerance was not met, but the residual norm was reduced.
      ! If performing restarting (IRST > 0) calculate the residual vector
      ! RL and store it in the DL array.  If the incomplete version is
      ! being used (KMP < MAXL) then DL has already been calculated.
      iflag = 1
      if (irst > 0) then

         if (kmp == maxl) then
            !  Calculate DL from the V(I)'s.
            call dcopy(neq, v(1, 1), 1, dl, 1)
            call dl_rotate(neq, maxl - 1, q, v, dl)
            s = q(2*maxl)
            c = q(2*maxl - 1)/snormw
            do k = 1, neq
               dl(k) = s*dl(k) + c*v(k, maxlp1)
            end do
         end if

         ! Scale DL by RNRM*PROD to obtain the residual RL.
         tem = rnorm*prod
         call dscal(neq, tem, dl, 1)
      end if

      ! Compute the approximation ZL to the solution.
      call dspigm_zl(neq, lgmr, maxlp1, rnorm, hes, q, r, v, wght, z)
      ! Load RHO into RHOK.
      rhok = rho

   end subroutine dspigm

   pure function psol_iflag(ierr) result(iflag)
   !! Value of the error flag `iflag` of [[dspigm]] for a nonzero error flag `ierr` of
   !! `psol`: `-1` (unrecoverable error) if `ierr < 0`, and `3` (recoverable error: the
   !! preconditioner is out of date) if `ierr > 0`.

      integer, intent(in) :: ierr
         !! Error flag from `psol`.
      integer :: iflag

      iflag = 0
      if (ierr < 0) iflag = -1
      if (ierr > 0) iflag = 3

   end function psol_iflag

   pure subroutine dl_rotate(neq, nrot, q, v, dl)
   !! Applies the first `nrot` Givens rotations in `q` to `dl`, with the basis vectors
   !! `v(:,2:nrot+1)`, as in the computation of the vector `dl` in [[dspigm]].

      integer, intent(in) :: neq
         !! Problem size.
      integer, intent(in) :: nrot
         !! Number of rotations.
      real(dp), intent(in) :: q(*)
         !! Coefficients of the Givens rotations.
      real(dp), intent(in) :: v(neq, *)
         !! Basis vectors.
      real(dp), intent(inout) :: dl(*)
         !! On entry, `v(:,1)`. On return, the rotated vector.

      integer :: i, k
      real(dp) :: c, s

      do i = 1, nrot
         s = q(2*i)
         c = q(2*i - 1)
         do k = 1, neq
            dl(k) = s*dl(k) + c*v(k, i + 1)
         end do
      end do

   end subroutine dl_rotate

   pure subroutine dspigm_zl(neq, ll, maxlp1, rnorm, hes, q, r, v, wght, z)
   !! Computes the approximation `z` to the solution of [[dspigm]] after `ll` iterations.
   !! The vector `r` is used as workspace, and `z` is reset to zero first, because it was
   !! used as workspace too.

      integer, intent(in) :: neq
         !! Problem size.
      integer, intent(in) :: ll
         !! Number of iterations performed.
      integer, intent(in) :: maxlp1
         !! Leading dimension of `hes`.
      real(dp), intent(in) :: rnorm
         !! Norm of the scaled right hand side.
      real(dp), intent(in) :: hes(maxlp1, *)
         !! QR factors of the Hessenberg matrix.
      real(dp), intent(in) :: q(*)
         !! Coefficients of the Givens rotations.
      real(dp), intent(inout) :: r(*)
         !! Workspace of length at least `max(neq, ll+1)`.
      real(dp), intent(in) :: v(neq, *)
         !! Orthogonal basis vectors.
      real(dp), intent(in) :: wght(neq)
         !! Scaling factors.
      real(dp), intent(out) :: z(neq)
         !! Approximation to the solution.

      integer :: i

      r(1:ll + 1) = zero
      r(1) = rnorm
      call dhels(hes, maxlp1, ll, q, r)
      z = zero
      do i = 1, ll
         call daxpy(neq, r(i), v(1, i), 1, z, 1)
      end do
      z = z/wght

   end subroutine dspigm_zl

   impure subroutine datv(neq, y, t, ydot, savr, v, wght, ydottemp, problem, ires, z, &
                          vtemp, cj, epslin, ierr, nres, npsol)
   !! This routine computes the matrix-vector product:
   !!
   !! $$ z = D^{-1} P^{-1} (\partial F / \partial y) D v $$
   !!
   !! where \(F = G(t, y, c_J(y - a))\), \(c_J\) is a scalar proportional to \(1/h\), and
   !! \(a\) involves the past history of \(y\). The quantity \(c_J(y - a)\) is an
   !! approximation to the first derivative of \(y\) and is stored in \(\dot{y}\).
   !!
   !! \(D\) is a diagonal scaling matrix, and \(P\) is the left preconditioning matrix.
   !! \(v\) is assumed to have L-2 norm equal to 1. The product is stored in \(z\) and is
   !! computed by means of a difference quotient, a call to `res`, and one call to `psol`.


      integer, intent(in) :: neq
         !! Problem size.
      real(dp), intent(in) :: y(neq)
         !! Current dependent variables.
      real(dp), intent(in) :: t
         !! Current independent variable.
      real(dp), intent(in) :: ydot(neq)
         !! Current derivatives of dependent variables.
      real(dp), intent(in) :: savr(neq)
         !! Current residual evaluated at `(t, y, ydot)`.
      real(dp), intent(in) :: v(neq)
         !! Orthonormal vector (can be the same as `z`).
      real(dp), intent(in) :: wght(neq)
         !! Scaling factors. `1/wght(i)` are the diagonal elements of the matrix \(D\).
      real(dp), intent(out) :: ydottemp(neq)
         !! Work array used to store the incremented value of `ydot`.
      class(dae_problem), intent(inout) :: problem
         !! The problem: residual and preconditioner routines.
      integer, intent(out) :: ires
         !! Error flag from `res`.
      real(dp), intent(out) :: z(neq)
         !! Desired scaled matrix-vector product.
      real(dp), intent(out) :: vtemp(neq)
         !! Work array used to store the unscaled version of `v`.
      real(dp), intent(in) :: cj
         !! Scalar used in forming the system Jacobian.
      real(dp), intent(in) :: epslin
         !! Tolerance for linear system.
      integer, intent(out) :: ierr
         !! Error flag from `psol`.
      integer, intent(inout) :: nres
         !! Number of calls to `res`.
      integer, intent(inout) :: npsol
         !! Number of calls to `psol`.

      ! Set VTEMP = D * V.
      vtemp = v/wght

      ! Store Y in Z and increment Z by VTEMP.
      ! Store YDOT in YDOTTEMP and increment YDOTTEMP by VTEM*CJ.
      ydottemp = ydot + vtemp*cj
      z = y + vtemp

      ! Call RES with incremented Y, YDOT arguments
      ! stored in Z, YDOTTEMP. VTEMP is overwritten with new residual.
      ires = 0
      call problem%residual(t, z, ydottemp, cj, vtemp, ires)
      nres = nres + 1
      if (ires < 0) return

      ! Set Z = (dF/dY) * VBAR using difference quotient.
      ! (VBAR is old value of VTEMP before calling RES)
      z = vtemp - savr

      ! Apply inverse of left preconditioner to Z.
      ierr = 0
      call problem%psolve(t, y, ydot, savr, ydottemp, cj, wght, z, epslin, ierr)
      npsol = npsol + 1
      if (ierr /= 0) return

      ! Apply D-inverse to Z
      z = z*wght

   end subroutine datv

   pure subroutine dorth(vnew, v, hes, n, ll, ldhes, kmp, snormw)
   !! This routine orthogonalizes the vector `vnew` against the previous `kmp` vectors in
   !! the `v` matrix. It uses a modified Gram-Schmidt orthogonalization procedure with
   !! conditional reorthogonalization.


      integer, intent(in) :: n
         !! Order of the matrix `a`.
      real(dp), intent(inout) :: vnew(n)
         !! On entry, vector containing a scaled product of the Jacobian and the vector
         !! `v(:,ll)`. On return, the new vector orthogonal to `v(:,i0)`, where `i0 =
         !! max(1, ll - kmp + 1)`.
      integer, intent(in) :: ll
         !! Current order of the matrix `hes`.
      real(dp), intent(in) :: v(n, ll)
         !! Matrix containing the previous `ll` orthogonal vectors `v(:,1)` to `v(:,ll)`.
      integer, intent(in) :: ldhes
         !! Leading dimension of `hes`.
      real(dp), intent(inout) :: hes(ldhes, ll)
         !! On entry, an upper Hessenberg matrix of shape `(ll, ll)` containing in
         !! `hes(i,k)`, for `k < ll`, the scaled inner products of `a*v(:,k)` and
         !! `v(:,i)`. On return, an upper Hessenberg matrix with column `ll` filled in
         !! with the scaled inner products of `a*v(:,ll)` and `v(:,i)`.
      integer, intent(in) :: kmp
         !! Number of previous vectors the new vector `vnew` must be made orthogonal to
         !! (`kmp <= maxl`).
      real(dp), intent(out) :: snormw
         !! L-2 norm of `vnew`.

      integer :: i, i0
      real(dp) :: arg, sumdsq, tem, vnorm

      ! Get norm of unaltered VNEW for later use.
      vnorm = dnrm2(n, vnew, 1)

      ! Do Modified Gram-Schmidt on VNEW = A*V(LL).
      ! Scaled inner products give new column of HES.
      ! Projections of earlier vectors are subtracted from VNEW.
      i0 = max(1, ll - kmp + 1)
      do i = i0, ll
         hes(i, ll) = ddot(n, v(1, i), 1, vnew, 1)
         tem = -hes(i, ll)
         call daxpy(n, tem, v(1, i), 1, vnew, 1)
      end do

      ! Compute SNORMW = norm of VNEW.
      ! If VNEW is small compared to its input value (in norm), then
      ! Reorthogonalize VNEW to V(*,1) through V(*,LL).
      ! Correct if relative correction exceeds 1000*(unit roundoff).
      ! Finally, correct SNORMW using the dot products involved.
      snormw = dnrm2(n, vnew, 1)
      ! The test is done in floating point: `vnorm + snormw/1000 = vnorm` holds if
      ! `snormw` is smaller than about 1000 times the unit roundoff times `vnorm`, that
      ! is, if the orthogonalization cancelled almost all of `vnew`. Otherwise, return.
      if (vnorm + 0.001_dp*snormw /= vnorm) return

      sumdsq = zero
      do i = i0, ll
         tem = -ddot(n, v(1, i), 1, vnew, 1)
         ! Skip the correction if it is negligible: adding `tem/1000` to `hes(i,ll)` does
         ! not change it in floating point.
         if (hes(i, ll) + 0.001_dp*tem == hes(i, ll)) cycle
         hes(i, ll) = hes(i, ll) - tem
         call daxpy(n, tem, v(1, i), 1, vnew, 1)
         sumdsq = sumdsq + tem**2
      end do
      if (sumdsq == zero) return

      arg = max(zero, snormw**2 - sumdsq)
      snormw = sqrt(arg)

   end subroutine dorth

   pure subroutine dheqr(a, lda, n, q, info, ijob)
   !! This routine performs a QR decomposition of an upper Hessenberg matrix `a` using
   !! Givens rotations. There are two options available:
   !!
   !! 1. Performing a fresh decomposition;
   !! 2. Updating the QR factors by adding a row and a column to the matrix `a`.


      integer, intent(in) :: lda
         !! Leading dimension of `a`.
      integer, intent(in) :: n
         !! Number of columns in `a` (originally a matrix with shape `(n+1, n)`).
      real(dp), intent(inout) :: a(lda, n)
         !! On entry, the Hessenberg matrix to be decomposed. On return, the upper
         !! triangular matrix R from the QR decomposition of `a`.
      real(dp), intent(inout) :: q(2*n)
         !! Coefficients of the Givens rotations used in decomposing `a`.
      integer, intent(out) :: info
         !! Info flag.
         !! `info = 0`, if successful.
         !! `info = k`, if `a(k,k) = 0`; this is not an error condition for this
         !! subroutine, but it does indicate that [[dhels]] will divide by zero if called.
      integer, intent(in) :: ijob
         !! Job flag.
         !! `ijob = 1`, means that a fresh decomposition of the matrix `a` is desired.
         !! `ijob >= 2`, means that the current decomposition of `a` will be updated by
         !! the addition of a row and a column.

      integer :: i, iq, j, k, km1, nm1
      real(dp) :: c, s, t1, t2

      ! A new factorization is desired.
      if (ijob == 1) then

         ! QR decomposition without pivoting.
         info = 0
         do k = 1, n

            km1 = k - 1

            ! Compute Kth column of R.
            ! First, multiply the Kth column of A by the previous K-1 Givens rotations.
            do j = 1, km1
               i = 2*(j - 1) + 1
               t1 = a(j, k)
               t2 = a(j + 1, k)
               c = q(i)
               s = q(i + 1)
               a(j, k) = c*t1 - s*t2
               a(j + 1, k) = s*t1 + c*t2
            end do

            ! Compute Givens components C and S.
            iq = 2*km1 + 1
            t1 = a(k, k)
            t2 = a(k + 1, k)
            call givens(t1, t2, c, s)
            q(iq) = c
            q(iq + 1) = s
            a(k, k) = c*t1 - s*t2
            if (a(k, k) == zero) info = k
         end do

         ! The old factorization of A will be updated.  A row and a column
         ! has been added to the matrix A.
         ! N by N-1 is now the old size of the matrix.
      else if (ijob >= 2) then

         nm1 = n - 1

         ! Multiply the new column by the N previous Givens rotations.
         do k = 1, nm1
            i = 2*(k - 1) + 1
            t1 = a(k, n)
            t2 = a(k + 1, n)
            c = q(i)
            s = q(i + 1)
            a(k, n) = c*t1 - s*t2
            a(k + 1, n) = s*t1 + c*t2
         end do

         ! Complete update of decomposition by forming last Givens rotation,
         ! and multiplying it times the column vector (A(N,N),A(NP1,N)).
         info = 0
         t1 = a(n, n)
         t2 = a(n + 1, n)
         call givens(t1, t2, c, s)
         iq = 2*n - 1
         q(iq) = c
         q(iq + 1) = s
         a(n, n) = c*t1 - s*t2
         if (a(n, n) == zero) info = n

      end if

   end subroutine dheqr

   pure subroutine givens(t1, t2, c, s)
   !! Computes the components `c` and `s` of the Givens rotation that zeroes `t2`, as used
   !! in [[dheqr]].

      real(dp), intent(in) :: t1
         !! First component of the vector.
      real(dp), intent(in) :: t2
         !! Second component of the vector (to be zeroed).
      real(dp), intent(out) :: c
         !! Cosine of the rotation.
      real(dp), intent(out) :: s
         !! Sine of the rotation.

      real(dp) :: t

      if (t2 /= zero) then
         if (abs(t2) < abs(t1)) then
            t = t2/t1
            c = one/sqrt(one + t*t)
            s = -c*t
         else
            t = t1/t2
            s = -one/sqrt(one + t*t)
            c = -s*t
         end if
      else
         c = one
         s = zero
      end if

   end subroutine givens

   pure subroutine dhels(a, lda, n, q, b)
   !! This routine solves the least squares problem:
   !!
   !!  $$ \min{\| b - A x \|^2} $$
   !!
   !! using the factors computed by [[dheqr]]. This is similar to the LINPACK routine
   !! [[dgesl]] except that \(A\) is an upper Hessenberg matrix.


      integer, intent(in) :: lda
         !! Leading dimension of `a`.
      integer, intent(in) :: n
         !! Number of columns in `a` (originally a matrix with shape `(n+1, n)`).
      real(dp), intent(in) :: a(lda, n)
         !! Output from [[dheqr]] which contains the upper triangular factor R in the QR
         !! decomposition of `a`.
      real(dp), intent(in) :: q(2*n)
         !! Coefficients of the Givens rotations used in decomposing `a`.
      real(dp), intent(inout) :: b(n + 1)
         !! On entry, the right hand side vector. On return, the solution vector \(x\).

      integer :: iq, k, kb, kp1
      real(dp) :: c, s, t, t1, t2

      ! Minimize (B-A*X,B-A*X).
      ! First form Q*B.
      do k = 1, n
         kp1 = k + 1
         iq = 2*(k - 1) + 1
         c = q(iq)
         s = q(iq + 1)
         t1 = b(k)
         t2 = b(kp1)
         b(k) = c*t1 - s*t2
         b(kp1) = s*t1 + c*t2
      end do

      ! Now solve R*X = Q*B.
      do kb = 1, n
         k = n + 1 - kb
         b(k) = b(k)/a(k, k)
         t = -b(k)
         call daxpy(k - 1, t, a(1, k), 1, b(1), 1)
      end do

   end subroutine dhels

end module daskr_krylov
