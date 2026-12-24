module preconditioner_calls
!! The procedures of the preconditioners with explicit arguments instead of a
!! `newton_system`, for the tests.

   use iso_c_binding, only: c_null_ptr, c_ptr
   use iso_fortran_env, only: real64
   use daskr, only: banded_preconditioner, base_preconditioner, ilu_options, &
      ilu_preconditioner, newton_system, rblock_t, rbd_preconditioner, &
      rbg_preconditioner, res_t
   use daskr_problem, only: callback_problem
   use daskr_solver_types, only: close_system, open_system
   implicit none
   private

   integer, parameter :: dp = real64
   integer, parameter, public :: OUT_OF_MEMORY = 1000

   integer, public, protected :: nre = 0
      !! Number of residuals that `setup` evaluated since the last `init`.

   public :: factorize, init, setup, solve

   interface init
   !! Sets the options, and calls `initialize`. `ierr` is the result of `check`, or
   !! `OUT_OF_MEMORY`.
      module procedure :: init_banded, init_ilu, init_rbd, init_rbg
   end interface init

contains

   impure subroutine init_banded(pre, neq, ml, mu, ierr)
      type(banded_preconditioner), intent(inout) :: pre
      integer, intent(in) :: neq, ml, mu
      integer, intent(out) :: ierr
      pre%ml = ml
      pre%mu = mu
      ierr = pre%check(neq)
      call initialize(pre, neq, ierr)
   end subroutine init_banded

   impure subroutine init_ilu(pre, neq, options, ierr)
      type(ilu_preconditioner), intent(inout) :: pre
      integer, intent(in) :: neq
      type(ilu_options), intent(in) :: options
      integer, intent(out) :: ierr
      pre%options = options
      ierr = pre%check(neq)
      call initialize(pre, neq, ierr)
   end subroutine init_ilu

   impure subroutine init_rbd(pre, mx, my, ns, nsd, rblock, ierr)
      type(rbd_preconditioner), intent(inout) :: pre
      integer, intent(in) :: mx, my, ns, nsd
      procedure(rblock_t) :: rblock
      integer, intent(out) :: ierr
      pre%mx = mx
      pre%my = my
      pre%ns = ns
      pre%nsd = nsd
      pre%rblock => rblock
      ierr = pre%check(ns*mx*my)
      call initialize(pre, ns*mx*my, ierr)
   end subroutine init_rbd

   impure subroutine init_rbg(pre, mx, my, ns, nsd, nxg, nyg, rblock, ierr)
      type(rbg_preconditioner), intent(inout) :: pre
      integer, intent(in) :: mx, my, ns, nsd, nxg, nyg
      procedure(rblock_t) :: rblock
      integer, intent(out) :: ierr
      pre%mx = mx
      pre%my = my
      pre%ns = ns
      pre%nsd = nsd
      pre%nxg = nxg
      pre%nyg = nyg
      pre%rblock => rblock
      ierr = pre%check(ns*mx*my)
      call initialize(pre, ns*mx*my, ierr)
   end subroutine init_rbg

   impure subroutine initialize(pre, neq, ierr)
   !! `initialize` must agree with the `ierr` of `check`.
      class(base_preconditioner), intent(inout) :: pre
      integer, intent(in) :: neq
      integer, intent(inout) :: ierr
      integer :: ierr_initialize
      nre = 0
      call pre%initialize(neq, ierr_initialize)
      if (ierr_initialize > 0) ierr = OUT_OF_MEMORY
      if ((ierr_initialize < 0) .neqv. (ierr /= 0 .and. ierr /= OUT_OF_MEMORY)) ierr = -1
   end subroutine initialize

   impure subroutine setup(pre, res, data, neq, t, y, ydot, savr, rwt, h, cj, ierr)
      class(base_preconditioner), intent(inout) :: pre
      procedure(res_t) :: res
      type(c_ptr), intent(in) :: data
      integer, intent(in) :: neq
      real(dp), intent(in) :: t
      real(dp), intent(in), target :: y(neq), ydot(neq), savr(neq), rwt(neq)
      real(dp), intent(in) :: h, cj
      integer, intent(out) :: ierr
      type(callback_problem), target :: problem
      type(newton_system) :: system
      integer :: ires, n, n_precond
      problem%neq = neq
      problem%res => res
      problem%data = data
      call open_system(system, problem, problem%neq, t, y, ydot, cj, rwt)
      system%residual => savr
      system%h = h
      call pre%setup(system, ierr)
      call close_system(system, n, n_precond, ires)
      nre = nre + n
   end subroutine setup

   impure subroutine factorize(pre, t, u, r0, rwt, cj, ierr)
   !! `factorize` of the reaction-based preconditioners, without user data.
      class(base_preconditioner), intent(inout) :: pre
      real(dp), intent(in) :: t
      real(dp), intent(in), target, contiguous :: u(:), rwt(:)
      real(dp), intent(in) :: r0(:), cj
      integer, intent(out) :: ierr
      type(newton_system) :: system
      system%neq = size(u)
      system%t = t
      system%cj = cj
      system%y => u
      system%weights => rwt
      system%data = c_null_ptr
      ierr = 0
      select type (pre)
      type is (rbd_preconditioner)
         call pre%factorize(system, r0, ierr)
      type is (rbg_preconditioner)
         call pre%factorize(system, r0, ierr)
      end select
   end subroutine factorize

   impure subroutine solve(pre, b, ierr, rwt)
      class(base_preconditioner), intent(inout) :: pre
      real(dp), intent(inout) :: b(:)
      integer, intent(out) :: ierr
      real(dp), intent(in), target, contiguous, optional :: rwt(:)
      type(newton_system) :: system
      system%neq = size(b)
      if (present(rwt)) system%weights => rwt
      call pre%solve(system, b, ierr)
   end subroutine solve

end module preconditioner_calls
