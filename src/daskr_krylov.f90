module daskr_krylov
!! Preconditioned GMRES for the Krylov methods.

   use daskr_kinds, only: dp, i8, zero, one
   use daskr_vector, only: axpy, dot, norm
   use daskr_solver_types, only: apply_preconditioner, base_linear_solver, &
      base_preconditioner, newton_system, setup_preconditioner, SOLVER_RECOVERABLE, &
      SOLVER_STOP, SOLVER_SUCCESS
   use daskr_status_codes, only: illegal_kmp, illegal_maxl, illegal_nrmax, &
      illegal_preconditioner
   implicit none
   private

   public :: krylov_solver, release_linear_solver

   type, extends(base_linear_solver) :: krylov_solver
      !! Krylov method: preconditioned GMRES with restarts. It needs no matrix, only
      !! products with it, which it takes from differences of the residual. The inherited
      !! component `tolerance` is the constant of the convergence test (`rwork(10)`, `epli`):
      !! with a weak preconditioner (many iterations per Newton step, or many error test
      !! failures), a smaller value (0.01 to 0.02) or a larger `max_dimension` (10 to 20)
      !! can save many steps.
      integer :: max_dimension = 0
         !! Maximum dimension of the Krylov subspace (`iwork(24)`, `maxl`); `0`:
         !! `min(5, neq)`.
      integer :: orthogonalization = 0
         !! Number of vectors against which the new Krylov vector is orthogonalized
         !! (`iwork(25)`, `kmp`); `0`: all of them.
      integer :: max_restarts = 5
         !! Maximum number of restarts of GMRES (`iwork(26)`, `nrmax`); `0` is legal.
      class(base_preconditioner), allocatable :: preconditioner
         !! Left preconditioner, if any.
      logical, private :: incomplete = .false.
         !! There was no memory for the copy of the preconditioner.
      integer, private :: maxl = 0
         !! `max_dimension`, or its default value.
      integer, private :: kmp = 0
         !! `orthogonalization`, or its default value.
      real(dp), private :: sqrtn = zero
         !! Square root of `neq`.
      real(dp), private :: rsqrtn = zero
         !! Reciprocal of the square root of `neq`.
      real(dp), allocatable, private :: v(:, :)
         !! Orthonormal basis of the Krylov subspace, `(neq, maxl + 1)`.
      real(dp), allocatable, private :: r(:)
         !! Right-hand side of the system being solved by GMRES, `(neq + 1)`.
      real(dp), allocatable, private :: hes(:, :)
         !! Hessenberg matrix, `(maxl + 1, maxl)`.
      real(dp), allocatable, private :: q(:)
         !! Givens rotations, `(2*maxl)`.
      real(dp), allocatable, private :: wk(:)
         !! Work array of `precond_matvec`, `(neq)`.
      real(dp), allocatable, private :: dl(:)
         !! Residual of the restarts, `(neq)`.
      real(dp), allocatable, private :: z(:)
         !! Solution of GMRES for the current restart, `(neq)`.
   contains
      procedure :: clone => krylov_solver_clone
      procedure :: initialize => krylov_solver_initialize
      procedure :: setup => krylov_solver_setup
      procedure :: solve => krylov_solver_solve
      procedure :: precondition => krylov_solver_precondition
   end type krylov_solver

   interface krylov_solver
      module procedure :: new_krylov_solver
   end interface krylov_solver

contains

   impure function new_krylov_solver(preconditioner, max_dimension, orthogonalization, &
                                     max_restarts, tolerance) result(solver)
   !! Krylov solver with a copy of `preconditioner`; see the components of
   !! [[krylov_solver]]. If memory runs out, `initialize` of the solver says so.
      class(base_preconditioner), intent(in), optional :: preconditioner
      integer, intent(in), optional :: max_dimension
      integer, intent(in), optional :: orthogonalization
      integer, intent(in), optional :: max_restarts
      real(dp), intent(in), optional :: tolerance
      type(krylov_solver) :: solver

      integer :: ierr

      if (present(preconditioner)) then
         call preconditioner%clone(solver%preconditioner, ierr)
         solver%incomplete = ierr /= 0
      end if
      if (present(max_dimension)) solver%max_dimension = max_dimension
      if (present(orthogonalization)) solver%orthogonalization = orthogonalization
      if (present(max_restarts)) solver%max_restarts = max_restarts
      if (present(tolerance)) solver%tolerance = tolerance
   end function new_krylov_solver

   impure subroutine krylov_solver_clone(self, copy, ierr)
   !! Copies the options and the preconditioner.
      class(krylov_solver), intent(in) :: self
      class(base_linear_solver), allocatable, intent(out) :: copy
      integer, intent(out) :: ierr

      type(krylov_solver), allocatable :: new

      select type (self)
      type is (krylov_solver)
         allocate (new, stat=ierr)
         if (ierr /= 0) return
         new%iterative = self%iterative
         new%has_setup = self%has_setup
         new%tolerance = self%tolerance
         new%max_dimension = self%max_dimension
         new%orthogonalization = self%orthogonalization
         new%max_restarts = self%max_restarts
         new%incomplete = self%incomplete
         if (allocated(self%preconditioner)) then
            call self%preconditioner%clone(new%preconditioner, ierr)
         end if
         if (ierr == 0) call move_alloc(new, copy)
      class default
         ! An extension: all its components
         allocate (copy, mold=self, stat=ierr)
         if (ierr == 0) copy = self
      end select
   end subroutine krylov_solver_clone

   impure subroutine krylov_solver_initialize(self, neq, ierr)
   !! Checks the options, allocates the work arrays, and initializes the preconditioner.
      class(krylov_solver), intent(inout) :: self
      integer, intent(in) :: neq
      integer, intent(out) :: ierr

      integer :: maxl

      call krylov_solver_free(self)
      ierr = 1
      if (self%incomplete) return
      self%iterative = .true.
      self%has_setup = .false.
      if (allocated(self%preconditioner)) self%has_setup = self%preconditioner%has_setup

      maxl = self%max_dimension
      if (maxl == 0) maxl = min(5, neq)
      ierr = 0
      if (maxl < 1 .or. maxl > neq) then
         ierr = -illegal_maxl
      else if (self%orthogonalization < 0 .or. self%orthogonalization > maxl) then
         ierr = -illegal_kmp
      else if (self%max_restarts < 0) then
         ierr = -illegal_nrmax
      end if
      if (ierr /= 0) return
      self%maxl = maxl
      self%kmp = self%orthogonalization
      if (self%kmp == 0) self%kmp = maxl
      self%sqrtn = sqrt(real(neq, dp))
      self%rsqrtn = 1.0_dp/self%sqrtn

      ierr = 1
      if (int(neq, i8)*(int(maxl, i8) + 1) > huge(0) .or. int(neq, i8) + 1 > huge(0) &
          .or. (int(maxl, i8) + 1)*maxl > huge(0) .or. 2_i8*maxl > huge(0)) return
      allocate (self%v(neq, maxl + 1), self%r(neq + 1), self%hes(maxl + 1, maxl), &
                stat=ierr)
      if (ierr == 0) allocate (self%q(2*maxl), self%wk(neq), stat=ierr)
      if (ierr == 0) allocate (self%dl(neq), self%z(neq), stat=ierr)
      if (ierr /= 0) then
         ierr = 1
         call krylov_solver_free(self)
         return
      end if
      if (allocated(self%preconditioner)) then
         call self%preconditioner%initialize(neq, ierr)
         if (ierr < 0) ierr = -illegal_preconditioner
         self%has_setup = self%preconditioner%has_setup
      end if
   end subroutine krylov_solver_initialize

   pure subroutine krylov_solver_free(self)
   !! Deallocates the work arrays that are allocated.
      class(krylov_solver), intent(inout) :: self

      if (allocated(self%v)) deallocate (self%v)
      if (allocated(self%r)) deallocate (self%r)
      if (allocated(self%hes)) deallocate (self%hes)
      if (allocated(self%q)) deallocate (self%q)
      if (allocated(self%wk)) deallocate (self%wk)
      if (allocated(self%dl)) deallocate (self%dl)
      if (allocated(self%z)) deallocate (self%z)
   end subroutine krylov_solver_free

   impure subroutine release_linear_solver(solver)
   !! Deallocate a linear solver. `deallocate (solver)` is enough by the language, but flang
   !! 22 does not free the allocatable components of a polymorphic component. (A final
   !! procedure of [[krylov_solver]] would do it, but with one, gfortran 13 does not free the
   !! result of the constructor.)
      class(base_linear_solver), allocatable, intent(inout) :: solver

      if (.not. allocated(solver)) return
      select type (solver)
      class is (krylov_solver)
         if (allocated(solver%preconditioner)) deallocate (solver%preconditioner)
      end select
      deallocate (solver)
   end subroutine release_linear_solver

   impure subroutine krylov_solver_setup(self, system, ierr)
   !! Set up the preconditioner.
      class(krylov_solver), intent(inout) :: self
      type(newton_system), intent(inout) :: system
      integer, intent(out) :: ierr

      ierr = SOLVER_SUCCESS
      if (.not. allocated(self%preconditioner)) return
      call setup_preconditioner(self%preconditioner, system, ierr)
   end subroutine krylov_solver_setup

   impure subroutine krylov_solver_solve(self, system, b, ierr)
   !! Solve the linear system of a Newton iteration with GMRES and restarts.
   !! The weights are scaled by `1/sqrt(neq)` during the call, which changes their last
   !! bits, as in DASKR.
      class(krylov_solver), intent(inout) :: self
      type(newton_system), intent(inout) :: system
      real(dp), intent(inout) :: b(system%neq)
      integer, intent(out) :: ierr

      integer, parameter :: irst = 1
      integer :: iflag, lgmr, neq, npsol, nrsts
      real(dp) :: rhok

      neq = system%neq
      ierr = SOLVER_SUCCESS

      ! Restart strategy for P*X = -F, with zero as initial guess for X.
      system%weights = self%rsqrtn*system%weights
      self%r(1:neq) = b
      b = zero

      ! The first pass approximates X and sets up a transformed system for the
      ! restarts. If convergence is not achieved after nrmax restarts, the linear
      ! solver has failed.
      iflag = 1
      nrsts = -1
      do while ((iflag == 1) .and. (nrsts < self%max_restarts) .and. (ierr == 0))
         nrsts = nrsts + 1
         if (nrsts > 0) self%r(1:neq) = self%dl(1:neq)
         call gmres(neq, system, self%preconditioner, self%r, system%weights, self%maxl, &
                    self%kmp, system%tolerance, ierr, npsol, self%z, self%v, self%hes, &
                    self%q, lgmr, self%wk, self%dl, rhok, iflag, irst, nrsts)
         system%iterations = system%iterations + lgmr
         system%preconditioner_solves = system%preconditioner_solves + npsol
         b = b + self%z
      end do

      ! A failure of the residual (`ierr`), or of GMRES
      if (ierr == 0 .and. iflag > 0) ierr = SOLVER_RECOVERABLE
      if (ierr == 0 .and. iflag < 0) ierr = SOLVER_STOP

      system%weights = self%sqrtn*system%weights

   end subroutine krylov_solver_solve

   impure subroutine krylov_solver_precondition(self, system, b, ierr)
   !! Apply the inverse of the left preconditioner. The weights are scaled by `1/sqrt(neq)`
   !! during the call.
      class(krylov_solver), intent(inout) :: self
      type(newton_system), intent(inout) :: system
      real(dp), intent(inout) :: b(system%neq)
      integer, intent(out) :: ierr

      system%weights = self%rsqrtn*system%weights
      call apply_preconditioner(self%preconditioner, system, b, ierr)
      system%weights = self%sqrtn*system%weights

   end subroutine krylov_solver_precondition

   impure subroutine gmres(neq, system, preconditioner, r, wght, maxl, kmp, epslin, ires, &
                           npsol, z, v, hes, q, lgmr, wk, dl, rhok, iflag, irst, nrsts)
   !! This routine solves the linear system \(A z = r\) using a scaled preconditioned
   !! version of the generalized minimum residual method. An initial guess of \(z=0\) is
   !! assumed.
   !!
   !! In DASKR: `DSPIGM`.



      integer, intent(in) :: neq
         !! Problem size.
      type(newton_system), intent(inout) :: system
         !! Current point, and evaluation of the residual.
      class(base_preconditioner), allocatable, intent(inout) :: preconditioner
         !! Left preconditioner.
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
      integer, intent(inout) :: ires
         !! Error flag of the residual, nonzero if it failed.
      integer, intent(inout) :: npsol
         !! Number of calls of the preconditioner.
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
         !! is loaded in `hessenberg_qr` and used in `hessenberg_solve`.
      integer, intent(out) :: lgmr
         !! The number of iterations performed and the current order of the upper
         !! Hessenberg matrix `hes`.
      real(dp), intent(inout) :: wk(*)
         !! Real work array used by `precond_matvec`.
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
         !! initial guess, `z = 0`, is returned. `3`: recoverable error in the preconditioner caused
         !! by the preconditioner being out of date. `-1`: unrecoverable error in the preconditioner.
      integer, intent(in) :: irst
         !! Restarting flag. If `irst > 0`, then restarting is being performed.
      integer, intent(in) :: nrsts
         !! Number of restarts on the current call to `gmres`. If `nrsts > 0`, then the
         !! residual `r` is already scaled, and so scaling of `r` is not necessary.

      integer :: info, ierr, k, ll, maxlp1
      real(dp) :: c, dlnorm, prod, rho, rnorm, s, snormw, tem

      ierr = 0
      iflag = 0
      lgmr = 0
      npsol = 0
      ! Set in the first iteration of the loop below (maxl >= 1) before any use; the
      ! assignments only silence -Wmaybe-uninitialized.
      rho = zero
      snormw = zero

      ! The initial guess for Z is 0. The initial residual is therefore
      ! the vector R. Initialize Z to 0.
      z = zero

      ! Apply inverse of left preconditioner to vector R if NRSTS == 0.
      ! Form V(:,1), the scaled preconditioned right hand side.
      if (nrsts == 0) then
         call apply_preconditioner(preconditioner, system, r(1:neq), ierr)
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
      rnorm = norm(neq, v)
      if (rnorm <= epslin) then
         rhok = rnorm
         return
      end if
      tem = one/rnorm
      v(1:neq, 1) = tem*v(1:neq, 1)

      ! Zero out the HES array.
      hes = zero

      ! Main loop to compute the vectors V(:,2) to V(:,MAXL).
      ! The running product PROD is needed for the convergence test.
      prod = one
      maxlp1 = maxl + 1
      do ll = 1, maxl
         lgmr = ll

         ! Call routine precond_matvec to compute VNEW = ABAR*V(LL), where ABAR is
         ! the matrix A with scaling and inverse preconditioner factors applied.
         call precond_matvec(neq, system, preconditioner, v(1, ll), wght, z, ires, &
                             v(1, ll + 1), wk, ierr, npsol)
         if (ires /= 0) return
         if (ierr /= 0) then
            iflag = psol_iflag(ierr)
            return
         end if

         ! Call routine orthogonalize to orthogonalize the new vector VNEW = V(:,LL+1).
         call orthogonalize(v(1, ll + 1), v, hes, neq, ll, maxlp1, kmp, snormw)
         hes(ll + 1, ll) = snormw

         ! Call routine hessenberg_qr to update the factors of HES.
         call hessenberg_qr(hes, maxlp1, ll, q, info, ll)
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
               dl(1:neq) = v(1:neq, 1)
               call dl_rotate(neq, kmp, q, v, dl)
            end if
            s = q(2*ll)
            c = q(2*ll - 1)/snormw
            do k = 1, neq
               dl(k) = s*dl(k) + c*v(k, ll + 1)
            end do
            dlnorm = norm(neq, dl)
            rho = rho*dlnorm
         end if

         ! Test for convergence. If passed, compute approximation ZL.
         ! If failed and LL < MAXL, then continue iterating.
         if (rho <= epslin) then
            call gmres_solution(neq, lgmr, maxlp1, rnorm, hes, q, r, v, wght, z)
            rhok = rho
            return
         end if
         if (ll == maxl) exit

         ! Rescale so that the norm of V(1,LL+1) is one.
         tem = one/snormw
         v(1:neq, ll + 1) = tem*v(1:neq, ll + 1)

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
            dl(1:neq) = v(1:neq, 1)
            call dl_rotate(neq, maxl - 1, q, v, dl)
            s = q(2*maxl)
            c = q(2*maxl - 1)/snormw
            do k = 1, neq
               dl(k) = s*dl(k) + c*v(k, maxlp1)
            end do
         end if

         ! Scale DL by RNRM*PROD to obtain the residual RL.
         tem = rnorm*prod
         dl(1:neq) = tem*dl(1:neq)
      end if

      ! Compute the approximation ZL to the solution.
      call gmres_solution(neq, lgmr, maxlp1, rnorm, hes, q, r, v, wght, z)
      ! Load RHO into RHOK.
      rhok = rho

   end subroutine gmres

   pure function psol_iflag(ierr) result(iflag)
   !! Value of the error flag `iflag` of `gmres` for a nonzero error flag `ierr` of the
   !! preconditioner: `-1` (unrecoverable error) if `ierr < 0`, and `3` (recoverable error: the
   !! preconditioner is out of date) if `ierr > 0`.

      integer, intent(in) :: ierr
         !! Error flag of the preconditioner.
      integer :: iflag

      iflag = 0
      if (ierr < 0) iflag = -1
      if (ierr > 0) iflag = 3

   end function psol_iflag

   pure subroutine dl_rotate(neq, nrot, q, v, dl)
   !! Applies the first `nrot` Givens rotations in `q` to `dl`, with the basis vectors
   !! `v(:,2:nrot+1)`, as in the computation of the vector `dl` in `gmres`.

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

   pure subroutine gmres_solution(neq, ll, maxlp1, rnorm, hes, q, r, v, wght, z)
   !! Computes the approximation `z` to the solution of `gmres` after `ll` iterations.
   !! The vector `r` is used as workspace, and `z` is reset to zero first, because it was
   !! used as workspace too.
   !!
   !! Part of `DSPIGM` in DASKR, where it is in-line.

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
      call hessenberg_solve(hes, maxlp1, ll, q, r)
      z = zero
      do i = 1, ll
         call axpy(neq, r(i), v(1, i), z)
      end do
      z = z/wght

   end subroutine gmres_solution

   impure subroutine precond_matvec(neq, system, preconditioner, v, wght, ydottemp, ires, &
                                    z, vtemp, ierr, npsol)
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
   !! computed by means of a difference quotient, an evaluation of the residual, and one call of the
   !! preconditioner.
   !!
   !! In DASKR: `DATV`.


      integer, intent(in) :: neq
         !! Problem size.
      type(newton_system), intent(inout) :: system
         !! Current point, and evaluation of the residual.
      class(base_preconditioner), allocatable, intent(inout) :: preconditioner
         !! Left preconditioner.
      real(dp), intent(in) :: v(neq)
         !! Orthonormal vector (can be the same as `z`).
      real(dp), intent(in) :: wght(neq)
         !! Scaling factors. `1/wght(i)` are the diagonal elements of the matrix \(D\).
      real(dp), intent(out) :: ydottemp(neq)
         !! Work array used to store the incremented value of `ydot`.
      integer, intent(out) :: ires
         !! Error flag of the residual, nonzero if it failed.
      real(dp), intent(out) :: z(neq)
         !! Desired scaled matrix-vector product.
      real(dp), intent(out) :: vtemp(neq)
         !! Work array used to store the unscaled version of `v`.
      integer, intent(out) :: ierr
         !! Error flag of the preconditioner.
      integer, intent(inout) :: npsol
         !! Number of calls of the preconditioner.

      ! Set VTEMP = D * V.
      vtemp = v/wght

      ! Store Y in Z and increment Z by VTEMP.
      ! Store YDOT in YDOTTEMP and increment YDOTTEMP by VTEM*CJ.
      ydottemp = system%ydot + vtemp*system%cj
      z = system%y + vtemp

      ! Call RES with incremented Y, YDOT arguments
      ! stored in Z, YDOTTEMP. VTEMP is overwritten with new residual.
      call system%eval_residual(z, ydottemp, vtemp, ires)
      if (ires /= 0) return

      ! Set Z = (dF/dY) * VBAR using difference quotient.
      ! (VBAR is old value of VTEMP before calling RES)
      z = vtemp - system%residual

      ! Apply inverse of left preconditioner to Z.
      call apply_preconditioner(preconditioner, system, z, ierr)
      npsol = npsol + 1
      if (ierr /= 0) return

      ! Apply D-inverse to Z
      z = z*wght

   end subroutine precond_matvec

   pure subroutine orthogonalize(vnew, v, hes, n, ll, ldhes, kmp, snormw)
   !! This routine orthogonalizes the vector `vnew` against the previous `kmp` vectors in
   !! the `v` matrix. It uses a modified Gram-Schmidt orthogonalization procedure with
   !! conditional reorthogonalization.
   !!
   !! In DASKR: `DORTH`.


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
      vnorm = norm(n, vnew)

      ! Do Modified Gram-Schmidt on VNEW = A*V(LL).
      ! Scaled inner products give new column of HES.
      ! Projections of earlier vectors are subtracted from VNEW.
      i0 = max(1, ll - kmp + 1)
      do i = i0, ll
         hes(i, ll) = dot(n, v(1, i), vnew)
         tem = -hes(i, ll)
         call axpy(n, tem, v(1, i), vnew)
      end do

      ! Compute SNORMW = norm of VNEW.
      ! If VNEW is small compared to its input value (in norm), then
      ! Reorthogonalize VNEW to V(*,1) through V(*,LL).
      ! Correct if relative correction exceeds 1000*(unit roundoff).
      ! Finally, correct SNORMW using the dot products involved.
      snormw = norm(n, vnew)
      ! The test is done in floating point: `vnorm + snormw/1000 = vnorm` holds if
      ! `snormw` is smaller than about 1000 times the unit roundoff times `vnorm`, that
      ! is, if the orthogonalization cancelled almost all of `vnew`. Otherwise, return.
      if (vnorm + 0.001_dp*snormw /= vnorm) return

      sumdsq = zero
      do i = i0, ll
         tem = -dot(n, v(1, i), vnew)
         ! Skip the correction if it is negligible: adding `tem/1000` to `hes(i,ll)` does
         ! not change it in floating point.
         if (hes(i, ll) + 0.001_dp*tem == hes(i, ll)) cycle
         hes(i, ll) = hes(i, ll) - tem
         call axpy(n, tem, v(1, i), vnew)
         sumdsq = sumdsq + tem**2
      end do
      if (sumdsq == zero) return

      arg = max(zero, snormw**2 - sumdsq)
      snormw = sqrt(arg)

   end subroutine orthogonalize

   pure subroutine hessenberg_qr(a, lda, n, q, info, ijob)
   !! This routine performs a QR decomposition of an upper Hessenberg matrix `a` using
   !! Givens rotations. There are two options available:
   !!
   !! 1. Performing a fresh decomposition;
   !! 2. Updating the QR factors by adding a row and a column to the matrix `a`.
   !!
   !! In DASKR: `DHEQR`.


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
         !! subroutine, but it does indicate that `hessenberg_solve` will divide by zero
         !! if called.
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

   end subroutine hessenberg_qr

   pure subroutine givens(t1, t2, c, s)
   !! Computes the components `c` and `s` of the Givens rotation that zeroes `t2`, as used
   !! in `hessenberg_qr`.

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

   pure subroutine hessenberg_solve(a, lda, n, q, b)
   !! This routine solves the least squares problem:
   !!
   !!  $$ \min{\| b - A x \|^2} $$
   !!
   !! using the factors computed by `hessenberg_qr`. This is similar to the LINPACK
   !! routine [[dgesl]] except that \(A\) is an upper Hessenberg matrix.
   !!
   !! In DASKR: `DHELS`.


      integer, intent(in) :: lda
         !! Leading dimension of `a`.
      integer, intent(in) :: n
         !! Number of columns in `a` (originally a matrix with shape `(n+1, n)`).
      real(dp), intent(in) :: a(lda, n)
         !! Output from `hessenberg_qr` which contains the upper triangular factor R in
         !! the QR decomposition of `a`.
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
         call axpy(k - 1, t, a(1, k), b(1))
      end do

   end subroutine hessenberg_solve

end module daskr_krylov
