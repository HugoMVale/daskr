module api_expected
!! For `make_reference.sh`: the original DASKR in the place of the results that
!! `test/api_expected.f90` reads. It makes the calls of `test_api` and writes what the
!! original code returns to the file that `DASKR_EXPECTED` names.

   use iso_fortran_env, only: int64, real64
   use api_options, only: BANDED, DENSE, KRYLOV
   use api_problems, only: case_t, core_jac, core_res, core_roots, expected_t, neq_of, &
      store_band
   implicit none
   integer, parameter :: dp = real64
   private

   public :: original_t

   integer, parameter :: lrw = 6000, liw = 600
   integer, parameter :: at_counters(10) = [11, 12, 13, 14, 15, 16, 19, 20, 21, 36]
      !! `iwork`: `nst`, `nre`, `nje`, `netf`, `ncfn`, `ncfl`, `nni`, `nli`, `nps`, `nrte`

   type :: original_t
   !! The arguments of DDASKR for one case, kept between the calls.
      type(case_t) :: c
      integer :: neq = 0
      integer :: info(20) = 0
      integer :: iwork(liw) = 0
      real(dp) :: rwork(lrw) = 0
      real(dp) :: rpar(1) = 0
      integer :: ipar(3) = 0
         !! `ml`, `mu` (-1: dense matrix) and `id`
      real(dp) :: t = 0
      real(dp), allocatable :: y(:), ydot(:), rtol(:), atol(:)
      integer, allocatable :: jroot(:)
      logical :: first = .true.
   contains
      procedure :: setup
      procedure :: call_solver
      procedure :: set_max_step
      procedure :: set_max_order
   end type original_t

   external :: ddaskr

   integer :: unit = 0
   logical :: opened = .false.

contains

   impure subroutine setup(self, c)
   !! Begins the case `c`, with its initial values.
      class(original_t), intent(inout) :: self
      type(case_t), intent(in) :: c

      integer :: i, lid, n

      n = neq_of(c%id)
      self%c = c
      self%neq = n
      self%info = 0
      self%iwork = 0
      self%rwork = 0
      self%ipar = [-1, -1, c%id]
      if (c%linear == BANDED) self%ipar(1:2) = [c%ml, c%mu]
      self%t = c%t0
      self%y = c%y0
      self%ydot = c%yd0
      self%jroot = [(0, i=1, max(c%nrt, 1))]
      self%first = .true.
      if (size(c%rtol) > 1 .or. size(c%atol) > 1) then
         self%info(2) = 1
         self%rtol = [(c%rtol(min(i, size(c%rtol))), i=1, n)]
         self%atol = [(c%atol(min(i, size(c%atol))), i=1, n)]
      else
         self%rtol = c%rtol
         self%atol = c%atol
      end if
      if (c%linear /= KRYLOV .and. c%use_jac) self%info(5) = 1
      if (c%linear == BANDED) then
         self%info(6) = 1
         self%iwork(1:2) = [c%ml, c%mu]
      end if
      if (c%linear == KRYLOV) then
         self%info(12) = 1
         if (c%use_psetup) then
            self%info(15) = 1
            self%iwork(27) = n
         end if
         if (c%maxl /= 0 .or. c%kmp /= 0 .or. c%nrmax /= 5 &
             .or. abs(c%epli - 0.05_dp) > 0) then
            self%info(13) = 1
            self%iwork(24) = merge(c%maxl, min(5, n), c%maxl /= 0)
            self%iwork(25) = merge(c%kmp, self%iwork(24), c%kmp /= 0)
            self%iwork(26) = c%nrmax
            self%rwork(10) = c%epli
         end if
      end if
      if (c%hmax > 0) call self%set_max_step(c%hmax)
      if (abs(c%h0) > 0) then
         self%info(8) = 1
         self%rwork(3) = c%h0
      end if
      if (c%max_order /= 5) call self%set_max_order(c%max_order)
      if (allocated(c%constraints)) self%info(10) = 1
      if (c%nonneg) self%info(10) = self%info(10) + 2
      lid = 41
      if (allocated(c%constraints)) then
         self%iwork(41:40 + n) = c%constraints
         lid = 41 + n
      end if
      self%info(11) = c%ic
      if (c%excl) self%info(16) = 1
      if (allocated(c%algebraic) .and. (c%ic == 1 .or. c%excl)) &
         self%iwork(lid:lid + n - 1) = merge(-1, 1, c%algebraic)
      if (c%ic /= 0 .and. (c%mxnit /= 0 .or. c%mxnj /= 0 .or. c%mxnh /= 0 &
                           .or. .not. c%line_search .or. c%epin > 0 &
                           .or. c%stptol > 0)) then
         ! All the controls, with the documented default values
         self%info(17) = 1
         self%iwork(32) = merge(15, 5, c%linear == KRYLOV)
         self%iwork(33) = merge(2, 6, c%linear == KRYLOV)
         self%iwork(34) = 5
         if (c%mxnit /= 0) self%iwork(32) = c%mxnit
         if (c%mxnj /= 0) self%iwork(33) = c%mxnj
         if (c%mxnh /= 0) self%iwork(34) = c%mxnh
         self%iwork(35) = merge(0, 1, c%line_search)
         self%rwork(14) = epsilon(1.0_dp)**0.6667_dp
         self%rwork(15) = 0.01_dp
         if (c%stptol > 0) self%rwork(14) = c%stptol
         if (c%epin > 0) self%rwork(15) = c%epin
      end if
   end subroutine setup

   impure subroutine set_max_step(self, hmax)
      class(original_t), intent(inout) :: self
      real(dp), intent(in) :: hmax
      self%info(7) = merge(1, 0, hmax > 0)
      self%rwork(2) = hmax
   end subroutine set_max_step

   impure subroutine set_max_order(self, max_order)
      class(original_t), intent(inout) :: self
      integer, intent(in) :: max_order
      self%info(9) = 1
      self%iwork(3) = max_order
   end subroutine set_max_order

   impure subroutine call_solver(self, name, tout, step, ic_only, tstop, e)
   !! Calls DDASKR, and records what it returns.
      class(original_t), intent(inout) :: self
      character(len=*), intent(in) :: name
      real(dp), intent(in) :: tout
      logical, intent(in) :: step
         !! Return after each step.
      logical, intent(in) :: ic_only
         !! Only compute the initial conditions.
      real(dp), intent(in), optional :: tstop
      type(expected_t), intent(out) :: e

      integer :: idid
      integer :: message
         !! Number of the first message of the call (see `original_messages.f90`).
      common /original_message/ message

      self%info(1) = merge(0, 1, self%first)
      self%info(3) = merge(1, 0, step)
      self%info(4) = merge(1, 0, present(tstop))
      if (present(tstop)) self%rwork(1) = tstop
      self%info(14) = merge(1, 0, ic_only)
      ! `correct_initial` computes the initial values again, if called again
      if (ic_only) self%info(11) = self%c%ic
      idid = 0
      message = 0
      if (self%c%linear /= KRYLOV) then
         call ddaskr(res, self%neq, self%t, self%y, self%ydot, tout, self%info, &
                     self%rtol, self%atol, idid, self%rwork, lrw, self%iwork, liw, &
                     self%rpar, self%ipar, jac, psol, rt, self%c%nrt, self%jroot)
      else if (self%c%use_psetup) then
         call ddaskr(res, self%neq, self%t, self%y, self%ydot, tout, self%info, &
                     self%rtol, self%atol, idid, self%rwork, lrw, self%iwork, liw, &
                     self%rpar, self%ipar, setup_diagonal, psol_diagonal, rt, &
                     self%c%nrt, self%jroot)
      else
         call ddaskr(res, self%neq, self%t, self%y, self%ydot, tout, self%info, &
                     self%rtol, self%atol, idid, self%rwork, lrw, self%iwork, liw, &
                     self%rpar, self%ipar, setup_diagonal, psol, rt, self%c%nrt, &
                     self%jroot)
      end if
      if (idid /= -33) self%first = idid == 4
      if (idid == -2 .and. self%iwork(11) == 0) then
         ! The tolerances are too small at the first point. DASKR documents that it can go
         ! on with `info(1) = 1`, but then it reads and writes outside of its arrays,
         ! because no step has set the order. The library corrects this. So call DASKR as
         ! the first time, with the same step size.
         self%first = .true.
         self%info(8) = 1
      end if
      ! As DASKR documents: after `idid = 4`, reset `info(11) = 0` and call again
      if (idid == 4) self%info(11) = 0

      e%idid = idid
      if (idid == -33) e%detail = message
      e%counters = self%iwork(at_counters)
      e%k = self%iwork(7)
      e%kold = self%iwork(8)
      e%h = self%rwork(3)
      e%tn = self%rwork(4)
      e%hold = self%rwork(7)
      e%t = self%t
      e%rtol = self%rtol
      e%atol = self%atol
      e%y = self%y
      e%ydot = self%ydot
      e%jroot = self%jroot(1:self%c%nrt)
      call write_expected(name, self%neq, e)
   end subroutine call_solver

   impure subroutine write_expected(name, neq, e)
      character(len=*), intent(in) :: name
      integer, intent(in) :: neq
      type(expected_t), intent(in) :: e

      character(len=512) :: file
      real(dp) :: x(5 + size(e%rtol) + size(e%atol) + 2*neq)

      if (.not. opened) then
         call get_environment_variable('DASKR_EXPECTED', file)
         open (newunit=unit, file=trim(file), status='replace', action='write')
         opened = .true.
      end if
      write (unit, '(a)') name
      write (unit, '(*(i0,1x))') e%idid, e%detail, e%counters, e%k, e%kold, &
         size(e%rtol), size(e%atol), neq, size(e%jroot), e%jroot
      x = [e%h, e%tn, e%hold, e%t, 0.0_dp, e%rtol, e%atol, e%y, e%ydot]
      write (unit, '(*(z16.16,1x))') transfer(x, 0_int64, size(x))
   end subroutine write_expected

   ! ---- The problems with the calling sequences of DASKR

   impure subroutine res(t, y, ydot, cj, delta, ires, rpar, ipar)
      real(dp), intent(in) :: t, y(*), ydot(*), cj
      real(dp), intent(out) :: delta(*)
      integer, intent(inout) :: ires
      real(dp), intent(inout) :: rpar(*)
      integer, intent(inout) :: ipar(*)
      call core_res(ipar(3), t, y, ydot, delta)
   end subroutine res

   impure subroutine jac(t, y, ydot, pd, cj, rpar, ipar)
      real(dp), intent(in) :: t, y(*), ydot(*), cj
      real(dp), intent(inout) :: pd(*), rpar(*)
      integer, intent(inout) :: ipar(*)
      real(dp) :: a(neq_of(ipar(3)), neq_of(ipar(3)))
      call core_jac(ipar(3), y, cj, a)
      call store_band(neq_of(ipar(3)), ipar(1), ipar(2), a, pd)
   end subroutine jac

   impure subroutine setup_diagonal(res, ires, neq, t, y, ydot, rewt, savr, wk, h, cj, &
                                    rwp, iwp, ierr, rpar, ipar)
      external :: res
      integer, intent(inout) :: ires
      integer, intent(in) :: neq
      real(dp), intent(in) :: t, rewt(*), h, cj
      real(dp), intent(inout) :: y(*), ydot(*), savr(*), wk(*), rwp(*), rpar(*)
      integer, intent(inout) :: iwp(*), ierr, ipar(*)
      real(dp) :: a(neq, neq)
      integer :: i
      call core_jac(ipar(3), y, cj, a)
      do i = 1, neq
         rwp(i) = 1.0_dp/a(i, i)
      end do
   end subroutine setup_diagonal

   impure subroutine psol_diagonal(neq, t, y, ydot, savr, wk, cj, wght, rwp, iwp, b, &
                                   epslin, ierr, rpar, ipar)
      integer, intent(in) :: neq
      real(dp), intent(in) :: t, y(*), ydot(*), savr(*), cj, wght(*), epslin
      real(dp), intent(inout) :: wk(*), rwp(*), b(*), rpar(*)
      integer, intent(inout) :: iwp(*), ierr, ipar(*)
      b(1:neq) = b(1:neq)*rwp(1:neq)
   end subroutine psol_diagonal

   impure subroutine psol(neq, t, y, ydot, savr, wk, cj, wght, rwp, iwp, b, epslin, &
                          ierr, rpar, ipar)
   !! No preconditioner.
      integer, intent(in) :: neq
      real(dp), intent(in) :: t, y(*), ydot(*), savr(*), cj, wght(*), epslin
      real(dp), intent(inout) :: wk(*), rwp(*), b(*), rpar(*)
      integer, intent(inout) :: iwp(*), ierr, ipar(*)
   end subroutine psol

   impure subroutine rt(neq, t, y, ydot, nrt, rval, rpar, ipar)
      integer, intent(in) :: neq, nrt
      real(dp), intent(in) :: t, y(*), ydot(*)
      real(dp), intent(out) :: rval(*)
      real(dp), intent(inout) :: rpar(*)
      integer, intent(inout) :: ipar(*)
      call core_roots(ipar(3), y, nrt, rval)
   end subroutine rt

end module api_expected
