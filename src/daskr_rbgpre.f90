module daskr_rbgpre
!! # Preconditioner Tools for Reaction-Transport Problems. Part II: Block-Grouping in Block-Diagonal Reaction-Based Factor
!!
!! This module is provided to assist in the generation and solution of preconditioner
!! matrices for problems arising from reaction-transport systems. More specifically, the
!! type [[rbg_preconditioner]] is intended as an *auxiliary* tool for the user-supplied
!! preconditioner of the Krylov method.
!!
!! These routines are meant for a DAE system obtained from a system of reaction-transport
!! PDEs, in which some of the PDE variables obey differential equations, and the rest obey
!! algebraic equations [2, section 4]. It is assumed that the right-hand sides of all the
!! equations have the form of a sum of a reaction term \(R\) and a transport term \(S\),
!! that the transport term is discretized by finite differences, and that in the spatial
!! discretization the PDE variables at each spatial point are kept together. Thus, the DAE
!! system function, in terms of a dependent variable vector \(u\), has the form:
!!
!!   $$  G(t,u,\dot{u}) = I_d \dot{u} - R(t,u) - S(t,u) $$
!!
!! where \(I_d\) is the identity matrix with zeros in the positions corresponding to the
!! algebraic components and ones in those for the differential components, \(R(t,u)\)
!! denotes the reaction terms (spatial coupling absent), and \(S(t,u)\) denotes the spatial
!! transport terms.
!!
!! As shown in Brown et al. [2], two possible preconditioners for such a system are:
!!
!! * \(P_R = c_J I_d - \partial R/ \partial u\), based on the reaction term \(R\) alone.
!! * \(P_{SR} = (I - c_J^{-1} \partial S/\partial u) (c_J I_d - \partial R / \partial u)\),
!!   the product of two factors (in either order), one being \(P_R\) and the other being
!!   based on the spatial term \(S\) alone.
!!
!! The routines given here can be used to compute the reaction-based factor \(P_R\). More
!! precisely, they provide an approximation \(A_R\) to \(P_R\). The matrix \(P_R\) is
!! block-diagonal, with each block corresponding to one spatial point. In \(A_R\), we
!! compute each block by difference quotient approximations, by way of calls to a
!! user-supplied subroutine `rblock`, that evaluates the reaction terms at a single spatial
!! point. In addition, rather than evaluating a block at every spatial point in the mesh,
!! we use a block-grouping scheme, described in Brown et al. [1]. In this scheme, the mesh
!! points are grouped, as in domain decomposition, and only one block of \(\partial R / \partial u)\)
!! is computed for each group; then in solving \(A_R x = b\), the inverse of the representative
!! block is applied to all the blocks of unknowns in the group. Block-grouping greatly
!! reduces the storage required for the preconditioner.
!!
!! The routines given here are specialized to the case of a 2D problem on a rectangular mesh in
!! the x-y plane, and for a block-grouping arrangement that is rectangular (i.e. the Cartesian
!! product of two 1D groupings). However, they can be easily modified for a different problem
!! geometry or a different grouping arrangement.  It is also assumed that the PDE variables are
!! ordered so that the differential variables appear first, followed by the algebraic variables.
!!
!! ## Usage
!!
!! Alone, \(A_R\) is a preconditioner without the spatial coupling:
!!
!! ```fortran
!! status = solver%initialize(res, neq, config, linear_solver=krylov_solver( &
!!    rbg_preconditioner(mx, my, ns, nsd, nxg, nyg, rblock)))
!! ```
!!
!! More often it is a factor of a preconditioner that the user writes, an extension of
!! [[base_preconditioner]] with a component [[rbg_preconditioner]]. The procedures of the
!! preconditioner then call those of the factor: `initialize`, `setup` and `solve`. If the
!! program already has the current value of the reaction vector \(R\), for example saved by
!! `res`, call `factorize` instead of `setup`, which computes it with `rblock`.
!!
!! The ID array of the algebraic components is not set by the type; the first `nsd`
!! variables at each mesh point are the differential ones.
!!
!! ## Example
!!
!! The program [[example_web]] demonstrates the use of this preconditioner.
!!
!! ## References
!!
!! 1. Peter N. Brown and Alan C. Hindmarsh,
!!    Reduced Storage Matrix Methods in Stiff ODE Systems,
!!    J. Appl. Math. & Comp., 31 (1989), pp. 40-91.
!! 2. Peter N. Brown, Alan C. Hindmarsh, and Linda R. Petzold,
!!    Using Krylov Methods in the Solution of Large-Scale Differential-Algebraic Systems,
!!    SIAM J. Sci. Comput., 15 (1994), pp. 1467-1488.
!! 3. Peter N. Brown, Alan C. Hindmarsh, and Linda R. Petzold,
!!    Consistent Initial Condition Calculation for Differential-Algebraic Systems,
!!    SIAM Journal on Scientific Computing 19.5 (1998): 1495-1512.

   use daskr_kinds, only: dp, i8, one, half
   use daskr_rbdpre, only: rblock_t
   use daskr_solver_types, only: base_preconditioner, newton_system
   implicit none
   private

   public :: rbg_preconditioner

   type, extends(base_preconditioner) :: rbg_preconditioner
   !! Block-diagonal reaction-based preconditioner with block-grouping, for a 2D
   !! rectangular mesh. It owns the mesh and grouping parameters and the factors of the
   !! blocks (one per group).
   !!
   !! Error flags `ierr` of `setup` and `solve`: `0` success; `k > 0` a zero pivot was
   !! found
   !! at the `k`-th stage in one of the LU factorizations (recoverable); `-99` the object
   !! is
   !! not initialized or the size of an argument is wrong.
      private
      integer, public :: mx = 0
         !! Number of mesh points in x-direction, `>= 1`.
      integer, public :: my = 0
         !! Number of mesh points in y-direction, `>= 1`.
      integer, public :: ns = 0
         !! Number of PDE variables, the size of each block, `>= 1`.
      integer, public :: nsd = 0
         !! Number of differential PDE variables: the first `nsd` variables at each spatial
         !! point have time derivatives, and the remaining `ns - nsd` do not;
         !! `0 <= nsd <= ns`.
      integer, public :: nxg = 0
         !! Number of groups in x-direction, `1 <= nxg <= mx`.
      integer, public :: nyg = 0
         !! Number of groups in y-direction, `1 <= nyg <= my`.
      procedure(rblock_t), pointer, nopass, public :: rblock => null()
         !! User routine that computes a single block of \(R\).
      logical :: ready = .false.
         !! `initialize` succeeded.
      real(dp), allocatable :: r0(:)
         !! Reaction vector.
      integer, allocatable :: jigx(:)
         !! Group index in x-direction of each mesh point.
      integer, allocatable :: jigy(:)
         !! Group index in y-direction of each mesh point.
      integer, allocatable :: jxr(:)
         !! Representative mesh point of each group in x-direction.
      integer, allocatable :: jyr(:)
         !! Representative mesh point of each group in y-direction.
      real(dp), allocatable :: bd(:)
         !! LU factors of the diagonal blocks, one per group.
      integer, allocatable :: ipbd(:)
         !! Pivots of the LU factorizations.
      real(dp), allocatable :: r1(:)
         !! Work space of one block.
      real(dp), allocatable :: uw(:)
         !! Copy of `u`, which is perturbed.
      logical, private :: factored = .false.
         !! `factorize` succeeded since `initialize`: `solve` can be called.
   contains
      procedure :: check => rbg_preconditioner_check
      procedure :: initialize => rbg_preconditioner_initialize
      procedure :: factorize => rbg_preconditioner_factorize
      procedure :: setup => rbg_preconditioner_setup
      procedure :: solve => rbg_preconditioner_solve
   end type rbg_preconditioner

   interface rbg_preconditioner
      module procedure :: new_rbg_preconditioner
   end interface rbg_preconditioner

contains

   pure subroutine set_grouping(m, ng, jg, jig, jr)
   !! This routine sets arrays `jg`, `jig`, and `jr` describing a uniform,  or nearly
   !! uniform, partition of (1, 2,...,`m`) into `ng` groups.

      integer, intent(in) :: m
         !! Number of mesh points in the direction being grouped.
      integer, intent(in) :: ng
         !! Number of groups in the direction being grouped.
      integer, intent(inout) :: jg(:)
         !! Array of length `ng + 1` of group boundaries in the direction being grouped.
         !! Group `ig` has indices `j = jg(ig),...,jg(ig+1)-1`.
      integer, intent(inout) :: jig(:)
         !! Array of length `m` of group indices vs mesh point index.
         !! Mesh point index `j` is in group `jig(j)`.
      integer, intent(inout) :: jr(:)
         !! Array of length `ng` of representative indices for the groups.
         !! The index for group `ig` is `jr(ig)`.

      integer :: ig, j, len1, mper, ngm1

      mper = m/ng
      do ig = 1, ng
         jg(ig) = 1 + (ig - 1)*mper
      end do
      jg(ng + 1) = m + 1

      ngm1 = ng - 1
      len1 = ngm1*mper
      do j = 1, len1
         jig(j) = 1 + (j - 1)/mper
      end do

      len1 = len1 + 1
      do j = len1, m
         jig(j) = ng
      end do

      ! I couldn't tell for sure if the original intention was to roundoff or truncate...
      ! I assumed the latter, while fixing the mixed precision issues.
      do ig = 1, ngm1
         !jr(ig) = 0.5d0 + (real(ig) - 0.5d0)*real(mper)
         jr(ig) = int(half + (real(ig, dp) - half)*mper)
      end do
      !jr(ng) = 0.5d0*real(1 + ngm1*mper + m)
      jr(ng) = int(half*(1 + ngm1*mper + m))

   end subroutine set_grouping

   impure subroutine rbg_factor(t, mx, my, mp, mpd, ngx, ngy, jxr, jyr, u, r0, rblock, &
                                r1, rewt, cj, bd, ipbd, ierr)
   !! Kernel of `rbg_preconditioner%factorize`: generates and factorizes the diagonal blocks
   !! of the groups, for a mesh of `mx` by `my` points with `mp` variables per point, the
   !! first `mpd` of them differential, and `ngx` by `ngy` groups with the representative
   !! points `jxr`, `jyr`. `u` is perturbed and restored.
      use daskr_linpack, only: dgefa

      real(dp), intent(in) :: t
      integer, intent(in) :: mx
      integer, intent(in) :: my
      integer, intent(in) :: mp
      integer, intent(in) :: mpd
      integer, intent(in) :: ngx
      integer, intent(in) :: ngy
      integer, intent(in) :: jxr(:)
      integer, intent(in) :: jyr(:)
      real(dp), intent(inout) :: u(*)
      real(dp), intent(in) :: r0(*)
      procedure(rblock_t) :: rblock
      real(dp), intent(inout) :: r1(*)
      real(dp), intent(in) :: rewt(*)
      real(dp), intent(in) :: cj
      real(dp), intent(out) :: bd(*)
      integer, intent(out) :: ipbd(*)
      integer, intent(inout) :: ierr

      integer :: i, ibd, idiag, ig, igx, igy, iip, j, j0, j00, js, jx, jy, mpsq, mxmp
      real(dp) :: del, dfac, fac, uj, srur

      srur = sqrt(epsilon(one))
      mpsq = mp*mp
      mxmp = mx*mp

      ! Make MP calls to RBLOCK to approximate each diagonal block of dR/du.
      dfac = 1e-2_dp
      ibd = 0
      do igy = 1, ngy
         jy = jyr(igy)
         j00 = (jy - 1)*mxmp
         do igx = 1, ngx
            jx = jxr(igx)
            j0 = j00 + (jx - 1)*mp
            ! If R0 has not been set previously as an array of length NEQ, it can
            ! be set here, as an array of length MP, with the call
            !    CALL RBLOCK (T, JX, JY, U(J0+1), R0)
            ! In this case, change R0(J0+I) below to R0(I).
            do js = 1, mp
               j = j0 + js
               uj = u(j)
               del = max(srur*abs(uj), dfac/rewt(j))
               u(j) = u(j) + del
               fac = -one/del
               call rblock(t, jx, jy, u(j0 + 1), r1)
               do i = 1, mp
                  bd(ibd + i) = (r1(i) - r0(j0 + i))*fac
               end do
               u(j) = uj
               ibd = ibd + mp
            end do
         end do
      end do

      ! Add matrix CJ*Id, and do LU decomposition on blocks.
      ibd = 1
      iip = 1
      do ig = 1, ngx*ngy
         idiag = ibd
         do i = 1, mp
            if (i <= mpd) bd(idiag) = bd(idiag) + cj
            idiag = idiag + (mp + 1)
         end do
         call dgefa(bd(ibd), mp, mp, ipbd(iip), ierr)
         if (ierr /= 0) exit
         ibd = ibd + mpsq
         iip = iip + mp
      end do

   end subroutine rbg_factor

   pure subroutine rbg_solve(mx, my, mp, ngx, jigx, jigy, b, bd, ipbd)
   !! Kernel of `rbg_preconditioner%solve`.
      use daskr_linpack, only: dgesl

      integer, intent(in) :: mx
      integer, intent(in) :: my
      integer, intent(in) :: mp
      integer, intent(in) :: ngx
      integer, intent(in) :: jigx(:)
      integer, intent(in) :: jigy(:)
      real(dp), intent(inout) :: b(*)
      real(dp), intent(in) :: bd(*)
      integer, intent(in) :: ipbd(*)

      integer :: ib, ibd, ig0, igm1, igx, igy, iip, jx, jy

      ib = 1
      do jy = 1, my
         igy = jigy(jy)
         ig0 = (igy - 1)*ngx
         do jx = 1, mx
            igx = jigx(jx)
            igm1 = igx - 1 + ig0
            ibd = 1 + igm1*mp*mp
            iip = 1 + igm1*mp
            call dgesl(bd(ibd), mp, mp, ipbd(iip), b(ib), 0)
            ib = ib + mp
         end do
      end do

   end subroutine rbg_solve

   pure subroutine rbg_preconditioner_free(self)
   !! Deallocates the arrays that are allocated.
      type(rbg_preconditioner), intent(inout) :: self

      if (allocated(self%jigx)) deallocate (self%jigx)
      if (allocated(self%jigy)) deallocate (self%jigy)
      if (allocated(self%jxr)) deallocate (self%jxr)
      if (allocated(self%jyr)) deallocate (self%jyr)
      if (allocated(self%bd)) deallocate (self%bd)
      if (allocated(self%ipbd)) deallocate (self%ipbd)
      if (allocated(self%r1)) deallocate (self%r1)
      if (allocated(self%uw)) deallocate (self%uw)
      if (allocated(self%r0)) deallocate (self%r0)
   end subroutine rbg_preconditioner_free

   impure function new_rbg_preconditioner(mx, my, ns, nsd, nxg, nyg, rblock) &
      result(preconditioner)
   !! Preconditioner with these components (see [[rbg_preconditioner]]).
      integer, intent(in) :: mx
      integer, intent(in) :: my
      integer, intent(in) :: ns
      integer, intent(in) :: nsd
      integer, intent(in) :: nxg
      integer, intent(in) :: nyg
      procedure(rblock_t) :: rblock
      type(rbg_preconditioner) :: preconditioner

      preconditioner%mx = mx
      preconditioner%my = my
      preconditioner%ns = ns
      preconditioner%nsd = nsd
      preconditioner%nxg = nxg
      preconditioner%nyg = nyg
      preconditioner%rblock => rblock
   end function new_rbg_preconditioner

   pure function rbg_preconditioner_check(self, neq) result(ierr)
   !! Checks the components for a problem of size `neq`: `0` legal; `1`, `2`, `3`, `4`, `5`, `6`: illegal `mx`, `my`,
   !! `ns`, `nsd`, `nxg`, `nyg`; `7`:
   !! `neq` is not `ns*mx*my`, or `rblock` is not associated.
      class(rbg_preconditioner), intent(in) :: self
      integer, intent(in) :: neq
      integer :: ierr

      if (self%mx < 1) then
         ierr = 1
      else if (self%my < 1) then
         ierr = 2
      else if (self%ns < 1) then
         ierr = 3
      else if (self%nsd < 0 .or. self%nsd > self%ns) then
         ierr = 4
      else if (self%nxg < 1 .or. self%nxg > self%mx) then
         ierr = 5
      else if (self%nyg < 1 .or. self%nyg > self%my) then
         ierr = 6
      else if (int(self%ns, i8)*self%mx*self%my /= neq &
               .or. .not. associated(self%rblock)) then
         ierr = 7
      else
         ierr = 0
      end if
   end function rbg_preconditioner_check

   impure subroutine rbg_preconditioner_initialize(self, neq, ierr)
   !! Checks the components and allocates the arrays. The object is unusable after an error;
   !! after out of memory it holds no memory.
      class(rbg_preconditioner), intent(inout) :: self
      integer, intent(in) :: neq
         !! Problem size, `ns*mx*my`.
      integer, intent(out) :: ierr
         !! `0` success; `-1` illegal components (see `check`); `1` out of memory (or an
         !! array with more than `huge(0)` elements).

      integer :: maxm
      integer, allocatable :: jgx(:), jgy(:)

      self%ready = .false.
      self%factored = .false.
      ierr = 0
      if (self%check(neq) /= 0) ierr = -1
      if (ierr /= 0) return

      call rbg_preconditioner_free(self)
      ierr = 1
      maxm = max(self%mx, self%my)
      if (int(self%ns, i8)*self%ns*self%nxg*self%nyg > huge(0) &
          .or. int(maxm, i8) + 1 > huge(0)) return
      allocate (jgx(maxm + 1), jgy(maxm + 1), self%jigx(maxm), self%jigy(maxm), &
                self%jxr(maxm), self%jyr(maxm), stat=ierr)
      if (ierr == 0) then
         allocate (self%bd(self%ns**2*self%nxg*self%nyg), &
                   self%ipbd(self%ns*self%nxg*self%nyg), self%r1(self%ns), &
                   self%uw(neq), self%r0(neq), stat=ierr)
      end if
      if (ierr /= 0) then
         ierr = 1
         call rbg_preconditioner_free(self)
         return
      end if
      call set_grouping(self%mx, self%nxg, jgx, self%jigx, self%jxr)
      call set_grouping(self%my, self%nyg, jgy, self%jigy, self%jyr)
      self%bd = 0
      self%ipbd = 0
      self%ready = .true.

   end subroutine rbg_preconditioner_initialize

   impure subroutine rbg_preconditioner_setup(self, system, ierr)
   !! Computes the reaction vector with `rblock`, then calls `factorize`.
      class(rbg_preconditioner), intent(inout) :: self
      type(newton_system), intent(inout) :: system
      integer, intent(out) :: ierr

      integer :: j, jx, jy

      ierr = -99
      if (.not. self%ready .or. system%neq /= self%ns*self%mx*self%my) return
      self%uw = system%y
      j = 1
      do jy = 1, self%my
         do jx = 1, self%mx
            call self%rblock(system%t, jx, jy, self%uw(j), self%r0(j))
            j = j + self%ns
         end do
      end do
      call self%factorize(system%t, system%y, self%r0, system%weights, system%cj, ierr)

   end subroutine rbg_preconditioner_setup

   impure subroutine rbg_preconditioner_factorize(self, t, u, r0, rwt, cj, ierr)
   !! Generates the block-diagonal matrix \(c_J I_d - \partial R/ \partial u\) by
   !! difference quotients, one block per group, and factorizes each block ([[dgefa]]).
   !!
      class(rbg_preconditioner), intent(inout) :: self
      real(dp), intent(in) :: t
         !! Independent variable.
      real(dp), intent(in) :: u(:)
         !! Solution, of size `ns*mx*my`.
      real(dp), intent(in) :: r0(:)
         !! Current value of the vector \(R(t,u)\), of size `ns*mx*my`.
      real(dp), intent(in) :: rwt(:)
         !! Reciprocal error weights, of size `ns*mx*my`.
      real(dp), intent(in) :: cj
         !! Scalar of the iteration matrix.
      integer, intent(out) :: ierr
         !! `0` success; `k > 0` zero pivot; `-99` not initialized or wrong size.

      ierr = 0
      self%factored = .false.
      if (.not. self%ready) then
         ierr = -99
         return
      end if
      if (size(u) /= self%ns*self%mx*self%my .or. size(r0) /= size(u) &
          .or. size(rwt) /= size(u)) then
         ierr = -99
         return
      end if
      self%uw = u
      call rbg_factor(t, self%mx, self%my, self%ns, self%nsd, self%nxg, self%nyg, &
                      self%jxr, self%jyr, self%uw, r0, self%rblock, self%r1, rwt, cj, &
                      self%bd, self%ipbd, ierr)
      self%factored = ierr == 0

   end subroutine rbg_preconditioner_factorize

   impure subroutine rbg_preconditioner_solve(self, system, b, ierr)
   !! Solves \(A_R x = b\) with the LU factors of the last `setup` or `factorize`
   !! ([[dgesl]]).
      class(rbg_preconditioner), intent(inout) :: self
      type(newton_system), intent(inout) :: system
      real(dp), intent(inout) :: b(system%neq)
         !! Right-hand side on entry, solution on return.
      integer, intent(out) :: ierr
         !! `0` success; `-99` no successful `setup` or `factorize` since `initialize`, or
         !! wrong size.

      if (.not. self%factored .or. system%neq /= self%ns*self%mx*self%my) then
         ierr = -99
         return
      end if
      ierr = 0
      call rbg_solve(self%mx, self%my, self%ns, self%nxg, self%jigx, self%jigy, b, &
                     self%bd, self%ipbd)

   end subroutine rbg_preconditioner_solve

end module daskr_rbgpre
