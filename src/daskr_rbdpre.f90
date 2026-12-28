module daskr_rbdpre
!! # Preconditioner Tools for Reaction-Transport Problems. Part I: Block-Diagonal Reaction-Based Factor without Grouping
!!
!! This module is provided to assist in the generation and solution of preconditioner
!! matrices for problems arising from reaction-transport systems. More specifically, the
!! type [[rbd_preconditioner]] is intended as an *auxiliary* tool for the user-supplied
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
!! point. \(A_R\) has one such block for each spatial point in the mesh. For a more
!! economical approximation, see [[daskr_rbgpre]] which uses block-grouping in \(A_R\).
!!
!! The routines given here are specialized to the case of a 2D problem on a rectangular
!! mesh in the x-y plane. However, they can be easily modified for a different problem
!! geometry.  It is also assumed that the PDE variables are ordered so that the differential
!! variables appear first, followed by the algebraic variables.
!!
!! ## Usage
!!
!! Alone, \(A_R\) is a preconditioner without the spatial coupling:
!!
!! ```fortran
!! status = solver%initialize(res, neq, config, linear_solver=krylov_solver( &
!!    rbd_preconditioner(mx, my, ns, nsd, rblock)))
!! ```
!!
!! More often it is a factor of a preconditioner that the user writes, an extension of
!! [[base_preconditioner]] with a component [[rbd_preconditioner]]. The procedures of the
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

   use daskr_kinds, only: dp
   use daskr_rbgpre, only: rblock_t, rbg_preconditioner
   use daskr_solver_types, only: base_preconditioner, newton_system
   implicit none
   private

   public :: rblock_t, rbd_preconditioner

   type, extends(base_preconditioner) :: rbd_preconditioner
   !! Block-diagonal reaction-based preconditioner without grouping, for a 2D rectangular
   !! mesh. It owns the mesh parameters and the factors of the blocks. It is an
   !! [[rbg_preconditioner]] with one group for each mesh point.
   !!
   !! Error flags `ierr` of `setup` and `solve`: `0` success; `k > 0` a zero pivot was
   !! found at the `k`-th stage in one of the LU factorizations (recoverable); `-99` the
   !! object is not initialized or the size of an argument is wrong. If `rblock` fails,
   !! `setup` returns its `ierr`.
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
      procedure(rblock_t), pointer, nopass, public :: rblock => null()
         !! User routine that computes a single block of \(R\).
      type(rbg_preconditioner) :: points
         !! The preconditioner: one group for each mesh point.
   contains
      procedure :: check => rbd_preconditioner_check
      procedure :: initialize => rbd_preconditioner_initialize
      procedure :: factorize => rbd_preconditioner_factorize
      procedure :: setup => rbd_preconditioner_setup
      procedure :: solve => rbd_preconditioner_solve
   end type rbd_preconditioner

   interface rbd_preconditioner
      module procedure :: new_rbd_preconditioner
   end interface rbd_preconditioner

contains

   pure function one_group_per_point(self) result(points)
   !! [[rbg_preconditioner]] with the components of `self`, not initialized.
      class(rbd_preconditioner), intent(in) :: self
      type(rbg_preconditioner) :: points

      points%mx = self%mx
      points%my = self%my
      points%ns = self%ns
      points%nsd = self%nsd
      points%nxg = self%mx
      points%nyg = self%my
      points%rblock => self%rblock
   end function one_group_per_point

   impure function new_rbd_preconditioner(mx, my, ns, nsd, rblock) &
      result(preconditioner)
   !! Preconditioner with these components (see [[rbd_preconditioner]]).
      integer, intent(in) :: mx
      integer, intent(in) :: my
      integer, intent(in) :: ns
      integer, intent(in) :: nsd
      procedure(rblock_t) :: rblock
      type(rbd_preconditioner) :: preconditioner

      preconditioner%mx = mx
      preconditioner%my = my
      preconditioner%ns = ns
      preconditioner%nsd = nsd
      preconditioner%rblock => rblock
   end function new_rbd_preconditioner

   pure function rbd_preconditioner_check(self, neq) result(ierr)
   !! Checks the components for a problem of size `neq`: `0` legal; `1`, `2`, `3`, `4`:
   !! illegal `mx`, `my`, `ns`, `nsd`; `5`: `neq` is not `ns*mx*my`, or `rblock` is not
   !! associated.
      class(rbd_preconditioner), intent(in) :: self
      integer, intent(in) :: neq
      integer :: ierr

      type(rbg_preconditioner) :: points

      points = one_group_per_point(self)
      ierr = points%check(neq)
      ! (`5` and `6` are the numbers of groups, which are legal if `mx` and `my` are)
      if (ierr == 7) ierr = 5
   end function rbd_preconditioner_check

   impure subroutine rbd_preconditioner_initialize(self, neq, ierr)
   !! Checks the components and allocates the arrays. The object is unusable after an error;
   !! after out of memory it holds no memory.
      class(rbd_preconditioner), intent(inout) :: self
      integer, intent(in) :: neq
         !! Problem size, `ns*mx*my`.
      integer, intent(out) :: ierr
         !! `0` success; `-1` illegal components (see `check`); `1` out of memory (or an
         !! array with more than `huge(0)` elements).

      self%points = one_group_per_point(self)
      call self%points%initialize(neq, ierr)

   end subroutine rbd_preconditioner_initialize

   impure subroutine rbd_preconditioner_setup(self, system, ierr)
   !! Computes the reaction vector with `rblock`, then calls `factorize`.
      class(rbd_preconditioner), intent(inout) :: self
      type(newton_system), intent(inout) :: system
      integer, intent(out) :: ierr

      call self%points%setup(system, ierr)

   end subroutine rbd_preconditioner_setup

   impure subroutine rbd_preconditioner_factorize(self, system, r0, ierr)
   !! Generates the block-diagonal matrix \(c_J I_d - \partial R/ \partial u\) by
   !! difference quotients, one block per spatial point, and factorizes each block
   !! ([[dgefa]]).
      class(rbd_preconditioner), intent(inout) :: self
      type(newton_system), intent(inout) :: system
         !! Current point.
      real(dp), intent(in) :: r0(:)
         !! Current value of the vector \(R(t,u)\), of size `ns*mx*my`.
      integer, intent(out) :: ierr
         !! `0` success; `k > 0` zero pivot; `-99` not initialized or wrong size; or that
         !! of `rblock`, if it failed.

      call self%points%factorize(system, r0, ierr)

   end subroutine rbd_preconditioner_factorize

   impure subroutine rbd_preconditioner_solve(self, system, b, ierr)
   !! Solves \(A_R x = b\) with the LU factors of the last `setup` or `factorize`
   !! ([[dgesl]]).
      class(rbd_preconditioner), intent(inout) :: self
      type(newton_system), intent(inout) :: system
      real(dp), intent(inout) :: b(system%neq)
         !! Right-hand side on entry, solution on return.
      integer, intent(out) :: ierr
         !! `0` success; `-99` no successful `setup` or `factorize` since `initialize`, or
         !! wrong size.

      call self%points%solve(system, b, ierr)

   end subroutine rbd_preconditioner_solve

end module daskr_rbdpre
