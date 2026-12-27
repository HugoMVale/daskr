module api_problems
!! Four small problems for [[test_api]] (`core_*`): 1 Robertson (index-1 DAE, 3
!! equations), 2 Van der Pol (2 equations, stiff), 3 heat-like chain (10 equations,
!! tridiagonal), 4 index-1 DAE (2 equations), 5 a DAE without consistent initial values
!! (2 equations). `id`, `ml`, `mu` are in [[ctx_t]].

   use iso_c_binding, only: c_f_pointer, c_ptr
   use iso_fortran_env, only: real64
   use daskr, only: base_preconditioner, newton_system
   use test_utils, only: neq_of, core_res, core_jac, core_roots
   implicit none
   integer, parameter :: dp = real64
   private

   public :: ctx_t, neq_of, core_res, core_jac, core_roots
   public :: new_res, new_jac, new_roots, diagonal

   type :: ctx_t
      integer :: id = 1
      integer :: ml = 0
      integer :: mu = 0
      integer :: psetup_ierr = 0
         !! `ierr` that `setup` of `diagonal` returns, if not `0`.
   end type ctx_t

   type, extends(base_preconditioner) :: diagonal
   !! The diagonal of the matrix as preconditioner.
      real(dp), allocatable :: diag(:)
   contains
      procedure :: setup => diagonal_setup
      procedure :: solve => diagonal_solve
   end type diagonal

contains

   pure subroutine store_band(n, ml, mu, a, pd)
   !! Copies `a` to `pd`: dense if `ml < 0`, else the band storage of LINPACK.
      integer, intent(in) :: n, ml, mu
      real(dp), intent(in) :: a(n, n)
      real(dp), intent(inout) :: pd(*)
      integer :: i, j, ld
      if (ml < 0) then
         do j = 1, n
            do i = 1, n
               pd(i + (j - 1)*n) = a(i, j)
            end do
         end do
      else
         ld = 2*ml + mu + 1
         do j = 1, n
            do i = max(1, j - mu), min(n, j + ml)
               pd(i - j + ml + mu + 1 + (j - 1)*ld) = a(i, j)
            end do
         end do
      end if
   end subroutine store_band

   ! ---- New API

   impure subroutine new_res(neq, t, y, ydot, cj, delta, ierr, data)
      integer, intent(in) :: neq
      real(dp), intent(in) :: t, y(neq), ydot(neq), cj
      real(dp), intent(out) :: delta(neq)
      integer, intent(inout) :: ierr
      type(c_ptr), value :: data
      type(ctx_t), pointer :: c
      call c_f_pointer(data, c)
      call core_res(c%id, t, y, ydot, delta)
   end subroutine new_res

   impure subroutine new_jac(neq, t, y, ydot, cj, ldpd, pd, ierr, data)
      integer, intent(in) :: neq
      real(dp), intent(in) :: t, y(neq), ydot(neq), cj
      integer, intent(in) :: ldpd
      real(dp), intent(inout) :: pd(ldpd, neq)
      integer, intent(inout) :: ierr
      type(c_ptr), value :: data
      type(ctx_t), pointer :: c
      real(dp) :: a(neq, neq)
      call c_f_pointer(data, c)
      ! The leading dimension of the dense or banded storage; else stop
      if (ldpd /= merge(neq, 2*c%ml + c%mu + 1, c%ml < 0)) then
         ierr = -1
         return
      end if
      call core_jac(c%id, y, cj, a)
      call store_band(neq, c%ml, c%mu, a, pd)
   end subroutine new_jac

   impure subroutine diagonal_setup(self, system, ierr)
      class(diagonal), intent(inout) :: self
      type(newton_system), intent(inout) :: system
      integer, intent(out) :: ierr
      type(ctx_t), pointer :: c
      real(dp) :: a(system%neq, system%neq)
      integer :: i
      call c_f_pointer(system%data, c)
      ierr = c%psetup_ierr
      if (ierr /= 0) return
      call core_jac(c%id, system%y, system%cj, a)
      if (.not. allocated(self%diag)) allocate (self%diag(system%neq))
      do i = 1, system%neq
         self%diag(i) = 1.0_dp/a(i, i)
      end do
   end subroutine diagonal_setup

   impure subroutine diagonal_solve(self, system, b, ierr)
      class(diagonal), intent(inout) :: self
      type(newton_system), intent(inout) :: system
      real(dp), intent(inout) :: b(system%neq)
      integer, intent(out) :: ierr
      b = b*self%diag
      ierr = 0
   end subroutine diagonal_solve

   impure subroutine new_roots(neq, t, y, ydot, nroots, rval, ierr, data)
      integer, intent(in) :: neq, nroots
      real(dp), intent(in) :: t, y(neq), ydot(neq)
      real(dp), intent(out) :: rval(nroots)
      integer, intent(inout) :: ierr
      type(c_ptr), value :: data
      type(ctx_t), pointer :: c
      call c_f_pointer(data, c)
      call core_roots(c%id, y, nroots, rval)
   end subroutine new_roots


end module api_problems

module api_pair
!! A case run with the new API, whose every call is compared with the result of
!! the legacy driver `ddaskr` for the same call, in `test/api_expected.txt`. The legacy
!! driver, equal bit by bit to the original DASKR on all the reference cases, wrote that
!! file: `DASKR_API_RECORD=file` with the test of commit 31546c9, where `ddot` and `dnrm2`
!! were replaced by those of `scripts/reference_blas.f90` and `src/daskr_vector.f90`.
!! The current code cannot write it, so the cases must not change; add new cases to the
!! reference cases instead. The test runs from the root of the repository.
!!
!! Two levels, as in `test_reference`: with `DASKR_STRICT=1` (gfortran or flang, debug,
!! like the recording), everything bit by bit; otherwise the same status,
!! reason and `jroot`, and `t` and `y` within 100 times the tolerances when the status
!! is `tstop`, `tout`, a root or the initial conditions (otherwise the point depends on
!! the rounding).
!!
!! After a failure of the initial condition calculation, the legacy driver (called again
!! with `info(1) = 1`) integrated from steps that were never set up, and returned a
!! result without taking a step; the API refuses the next calls until `start`. So they are
!! only checked for this, and not compared.

   use iso_c_binding, only: c_loc
   use iso_fortran_env, only: int64, real64
   use api_options, only: BANDED, DENSE, init, KRYLOV, options_t, procedures_t
   use daskr, only: daskr_solver, daskr_status, daskr_statistics, DASKR_ILLEGAL_INPUT, &
      DASKR_SUCCESS
   use daskr_status_codes, only: DASKR_ILLEGAL_AFTER_FAILURE
   use api_problems
   use test_utils, only: nfail, fail
   implicit none
   integer, parameter :: dp = real64
   private

   public :: case_t, pair_t, nfail, setup_pair, solve_pair, step_pair, ic_pair, &
      max_step_pair, max_order_pair, fail

   character(len=*), parameter :: expected_file = 'test/api_expected.txt'

   type :: case_t
      integer :: id = 1
      integer :: linear = DENSE
      integer :: ml = 0, mu = 0, nrt = 0
      logical :: use_jac = .false., use_psetup = .false.
      real(dp), allocatable :: rtol(:), atol(:)
      real(dp) :: hmax = 0, h0 = 0
      integer :: max_order = 5
      logical :: nonneg = .false., excl = .false.
      integer, allocatable :: constraints(:)
      integer :: ic = 0
      logical, allocatable :: algebraic(:)
      integer :: mxnit = 0, mxnj = 0, mxnh = 0
      logical :: line_search = .true.
      real(dp) :: epin = 0, stptol = 0
      integer :: maxl = 0, kmp = 0, nrmax = 5
      real(dp) :: epli = 0.05_dp
      real(dp) :: t0 = 0
      real(dp), allocatable :: y0(:), yd0(:)
   end type case_t

   type :: expected_t
   !! What the legacy driver returned for one call.
      integer :: idid = 0
      integer :: detail = 0
         !! `iwork(31)`: the reason of an illegal input
      integer :: counters(10) = 0
         !! `nst`, `nre`, `nje`, `netf`, `ncfn`, `ncfl`, `nni`, `nli`, `nps`, `nrte`
      integer :: k = 0, kold = 0
      real(dp) :: h = 0, tn = 0, hold = 0, t = 0
      real(dp), allocatable :: rtol(:), atol(:), y(:), ydot(:)
      integer, allocatable :: jroot(:)
   end type expected_t

   type :: pair_t
      type(case_t) :: c
      type(ctx_t) :: ctx
      type(daskr_solver) :: s
      integer :: neq = 0
      type(expected_t) :: e
      integer :: ic_failure = 0
         !! The status of a failure of the initial condition calculation, after which
         !! the legacy driver continued from steps that were never set up (the API
         !! computes the initial values again); `0` otherwise.
   end type pair_t

   integer :: unit = 0
   logical :: opened = .false.
   logical :: strict = .false.

contains

   impure subroutine setup_pair(p, name, status)
   !! Sets up the solver. `status` is the status of `initialize` and `start`.
      type(pair_t), target, intent(inout) :: p
      character(len=*), intent(in) :: name
      type(daskr_status), intent(out) :: status

      type(options_t) :: cfg
      type(procedures_t) :: cb
      integer :: n, i
      real(dp) :: delta(10)
      associate (c => p%c)
         n = neq_of(c%id)
         p%neq = n
         if (.not. allocated(c%y0)) then
            select case (c%id)
            case (1)
               c%y0 = [1.0_dp, 0.0_dp, 0.0_dp]
               c%yd0 = [-0.04_dp, 0.04_dp, 0.0_dp]
            case (2)
               c%y0 = [2.0_dp, 0.0_dp]
               c%yd0 = [0.0_dp, -200.0_dp]
            case (3)
               c%y0 = [(sin(3.14159265_dp*real(i, dp)/11.0_dp), i=1, 10)]
               c%yd0 = spread(0.0_dp, 1, 10)
               call core_res(3, 0.0_dp, c%y0, c%yd0, delta)
               c%yd0 = -delta
            case default
               c%y0 = [1.0_dp, 2.0_dp]
               c%yd0 = [1.0_dp, 0.0_dp]
            end select
         end if
         p%ctx%id = c%id
         p%ctx%ml = -1
         p%ctx%mu = -1
         if (c%linear == BANDED) then
            p%ctx%ml = c%ml
            p%ctx%mu = c%mu
         end if

         cfg%rtol = c%rtol
         cfg%atol = c%atol
         cfg%linear_solver = c%linear
         cfg%ml = c%ml
         cfg%mu = c%mu
         cfg%hmax = c%hmax
         cfg%h0 = c%h0
         cfg%max_order = c%max_order
         cfg%nonnegative = c%nonneg
         if (allocated(c%constraints)) cfg%constraints = c%constraints
         cfg%initial_conditions = c%ic
         if (allocated(c%algebraic)) cfg%algebraic = c%algebraic
         cfg%exclude_algebraic = c%excl
         cfg%initial_max_iterations = c%mxnit
         cfg%initial_max_jacobians = c%mxnj
         cfg%initial_max_h = c%mxnh
         cfg%initial_line_search = c%line_search
         cfg%initial_newton_factor = c%epin
         cfg%initial_step_tolerance = c%stptol
         cfg%max_dimension = c%maxl
         cfg%orthogonalization = c%kmp
         cfg%max_restarts = c%nrmax
         cfg%tolerance = c%epli
         cb%res => new_res
         if (c%use_jac) cb%jac => new_jac
         if (c%use_psetup) allocate (diagonal :: cb%preconditioner)
         if (c%nrt > 0) cb%roots => new_roots
         cb%data = c_loc(p%ctx)
         status = init(p%s, cb, n, cfg, nroots=c%nrt)
         if (status%code /= 0) return
         if (.not. status%ok()) call fail(name//': initialize is not ok()')
         status = p%s%start(c%t0, c%y0, c%yd0)
         if (status%code /= DASKR_SUCCESS .or. .not. status%ok()) &
            call fail(name//': start failed')
      end associate
   end subroutine setup_pair

   impure subroutine read_expected(p, name)
   !! Reads the next record of the legacy driver into `p%e`; its name must be `name`.
      type(pair_t), intent(inout) :: p
      character(len=*), intent(in) :: name

      character(len=256) :: line
      integer :: ints(18), nrtol, natol, neq, nrt, ios, n
      integer(int64), allocatable :: r(:)
      real(dp), allocatable :: x(:)

      if (.not. opened) then
         open (newunit=unit, file=expected_file, status='old', action='read', iostat=ios)
         if (ios /= 0) then
            print '(a)', 'test_api: cannot open '//expected_file// &
               ' (run from the root of the repository)'
            error stop 1
         end if
         opened = .true.
         call get_environment_variable('DASKR_STRICT', line)
         strict = trim(line) == '1'
      end if
      read (unit, '(a)', iostat=ios) line
      if (ios /= 0 .or. trim(line) /= name) then
         print '(a)', 'test_api: the record of '//expected_file//' is not "'//name// &
            '": the cases changed'
         error stop 1
      end if
      read (unit, '(a)') line
      read (line, *) ints
      nrtol = ints(15)
      natol = ints(16)
      neq = ints(17)
      nrt = ints(18)
      associate (e => p%e)
         e%idid = ints(1)
         e%detail = ints(2)
         e%counters = ints(3:12)
         e%k = ints(13)
         e%kold = ints(14)
         if (allocated(e%jroot)) deallocate (e%jroot)
         allocate (e%jroot(nrt))
         if (nrt > 0) read (line, *) ints, e%jroot
         n = 5 + nrtol + natol + 2*neq
         allocate (r(n))
         read (unit, '(*(z16,1x))') r
         x = transfer(r, 0.0_dp, n)
         e%h = x(1)
         e%tn = x(2)
         e%hold = x(3)
         e%t = x(4)
         e%rtol = x(6:5 + nrtol)
         e%atol = x(6 + nrtol:5 + nrtol + natol)
         e%y = x(6 + nrtol + natol:5 + nrtol + natol + neq)
         e%ydot = x(6 + nrtol + natol + neq:n)
      end associate
   end subroutine read_expected

   impure subroutine compare(p, name, status)
      type(pair_t), intent(inout) :: p
      character(len=*), intent(in) :: name
      type(daskr_status), intent(in) :: status

      type(daskr_statistics) :: st
      real(dp), allocatable :: rtol(:), atol(:)

      call read_expected(p, name)
      associate (e => p%e)
         if (p%ic_failure /= 0) then
            st = p%s%statistics()
            if (status%code /= DASKR_ILLEGAL_INPUT .or. &
                status%detail /= DASKR_ILLEGAL_AFTER_FAILURE .or. st%nst /= 0) then
               call fail(name//': a call after a failure of the IC is not refused')
               print '(a,2i6)', '   status, nst:', status%code, st%nst
            end if
            return
         end if
         if (e%idid < 0 .and. e%idid /= DASKR_ILLEGAL_INPUT .and. e%h == 0 &
             .and. e%counters(1) == 0) p%ic_failure = e%idid
         if (.not. strict .and. (name == 'accuracy 2' .or. name == 'accuracy 3')) then
            ! The continuation after `DASKR_TOO_MUCH_ACCURACY` runs at the limit of the
            ! precision: its outcome depends on rounding (with FMA: -7 after 312 steps,
            ! instead of -1 after 500). Only strict comparison checks the record. After -7,
            ! the next call is refused.
            if (status%ok() .or. (status%code == DASKR_ILLEGAL_INPUT .and. &
                                  status%detail /= DASKR_ILLEGAL_AFTER_FAILURE)) &
               call fail(name//': expected a failure of the integration')
            return
         end if
         if (status%code /= e%idid) then
            call fail(name//': status differs from idid')
            return
         end if
         if (e%idid == DASKR_ILLEGAL_INPUT) then
            if (status%detail /= e%detail) call fail(name//': reason differs')
            return
         end if
         call p%s%tolerances(rtol, atol)
         if (size(rtol) /= size(e%rtol) .or. size(atol) /= size(e%atol)) then
            call fail(name//': size of tolerances')
         else if (any(rtol /= e%rtol) .or. any(atol /= e%atol)) then
            call fail(name//': tolerances differ')
         end if
         if (.not. strict) return
         st = p%s%statistics()
         if (any([st%nst, st%nre, st%nje, st%netf, st%ncfn, st%ncfl, st%nni, st%nli, &
                  st%nps, st%nrte] /= e%counters)) then
            call fail(name//': counters differ')
         end if
         if (st%h_next /= e%h .or. st%tn /= e%tn .or. st%h_last /= e%hold &
             .or. st%order_next /= e%k .or. st%order_last /= e%kold) then
            call fail(name//': h, tn or orders differ')
         end if
      end associate
   end subroutine compare

   pure logical function close_to(p, x, ex)
   !! `x` is within 100 times the tolerances of the case from `ex`.
      type(pair_t), intent(in) :: p
      real(dp), intent(in) :: x(:), ex(:)
      integer :: i
      real(dp) :: r, a
      close_to = .true.
      do i = 1, size(x)
         r = p%e%rtol(min(i, size(p%e%rtol)))
         a = p%e%atol(min(i, size(p%e%atol)))
         if (abs(x(i) - ex(i)) > 100*(r*abs(ex(i)) + a)) close_to = .false.
      end do
   end function close_to

   impure subroutine finish(p, name, status, t, y, ydot, roots)
      type(pair_t), intent(inout) :: p
      character(len=*), intent(in) :: name
      type(daskr_status), intent(in) :: status
      real(dp), intent(in) :: t, y(:), ydot(:)
      integer, intent(in) :: roots(:)

      call compare(p, name, status)
      if (p%e%idid == DASKR_ILLEGAL_INPUT .or. status%code /= p%e%idid) return
      if (p%ic_failure /= 0) return
      if (p%c%nrt > 0) then
         if (any(roots /= p%e%jroot)) call fail(name//': jroot differs')
      end if
      if (strict) then
         if (t /= p%e%t) call fail(name//': t differs')
         if (any(y /= p%e%y)) call fail(name//': y differs')
         if (any(ydot /= p%e%ydot)) call fail(name//': ydot differs')
      else if (p%e%idid >= 2) then
         ! (`tstop`, `tout`, a root: points that do not depend on the rounding)
         if (.not. close_to(p, [t], [p%e%t])) call fail(name//': t differs')
         if (.not. close_to(p, y, p%e%y)) call fail(name//': y differs')
      end if
   end subroutine finish

   impure function solve_pair(p, name, tout, tstop) result(status)
      type(pair_t), intent(inout) :: p
      character(len=*), intent(in) :: name
      real(dp), intent(in) :: tout
      real(dp), intent(in), optional :: tstop
      type(daskr_status) :: status
      real(dp) :: t, y(p%neq), ydot(p%neq)
      integer :: roots(max(p%c%nrt, 1))
      roots = 0
      if (present(tstop) .and. p%c%nrt > 0) then
         status = p%s%solve(tout, t, y, ydot, tstop=tstop, roots=roots(1:p%c%nrt))
      else if (present(tstop)) then
         status = p%s%solve(tout, t, y, ydot, tstop=tstop)
      else if (p%c%nrt > 0) then
         status = p%s%solve(tout, t, y, ydot, roots=roots(1:p%c%nrt))
      else
         status = p%s%solve(tout, t, y, ydot)
      end if
      call finish(p, name, status, t, y, ydot, roots(1:p%c%nrt))
   end function solve_pair

   impure function step_pair(p, name, tout, tstop) result(status)
      type(pair_t), intent(inout) :: p
      character(len=*), intent(in) :: name
      real(dp), intent(in) :: tout
      real(dp), intent(in), optional :: tstop
      type(daskr_status) :: status
      real(dp) :: t, y(p%neq), ydot(p%neq)
      integer :: roots(max(p%c%nrt, 1))
      roots = 0
      if (present(tstop)) then
         status = p%s%step(tout, t, y, ydot, tstop=tstop, roots=roots(1:p%c%nrt))
      else
         status = p%s%step(tout, t, y, ydot, roots=roots(1:p%c%nrt))
      end if
      call finish(p, name, status, t, y, ydot, roots(1:p%c%nrt))
   end function step_pair

   impure function ic_pair(p, name, tout, tstop) result(status)
      type(pair_t), intent(inout) :: p
      character(len=*), intent(in) :: name
      real(dp), intent(in) :: tout
      real(dp), intent(in), optional :: tstop
      type(daskr_status) :: status
      real(dp) :: y(p%neq), ydot(p%neq)
      if (present(tstop)) then
         status = p%s%correct_initial(tout, y, ydot, tstop=tstop)
      else
         status = p%s%correct_initial(tout, y, ydot)
      end if
      call compare(p, name, status)
      if (p%ic_failure /= 0) return
      if (status%code /= DASKR_ILLEGAL_INPUT .and. status%code == p%e%idid) then
         if (strict) then
            if (any(y /= p%e%y) .or. any(ydot /= p%e%ydot)) &
               call fail(name//': corrected y or ydot differ')
         else if (.not. close_to(p, y, p%e%y)) then
            call fail(name//': corrected y differs')
         end if
      end if
   end function ic_pair

   impure function max_step_pair(p, hmax) result(status)
      type(pair_t), intent(inout) :: p
      real(dp), intent(in) :: hmax
      type(daskr_status) :: status
      status = p%s%set_max_step(hmax)
   end function max_step_pair

   impure function max_order_pair(p, m) result(status)
      type(pair_t), intent(inout) :: p
      integer, intent(in) :: m
      type(daskr_status) :: status
      status = p%s%set_max_order(m)
   end function max_order_pair

end module api_pair

program test_api
!! The Fortran API: life cycle and checks, equality bit by bit with the results of the
!! legacy driver (see `api_pair`), and two solvers interleaved.

   use iso_c_binding, only: c_loc, c_ptr
   use iso_fortran_env, only: real64
   use api_options, only: BANDED, DENSE, init, KRYLOV, options_t, procedures_t
   use daskr, only: daskr_solver, daskr_status, daskr_statistics, DASKR_IC_NONE, &
      DASKR_IC_ALGEBRAIC, DASKR_IC_Y, DASKR_ILLEGAL_INPUT, DASKR_INITIAL_CONDITIONS, &
      DASKR_TOO_MUCH_ACCURACY, DASKR_TOO_MANY_STEPS, DASKR_ROOT_FOUND, &
      DASKR_TSTOP_REACHED, DASKR_STEP_TAKEN, DASKR_TOUT_REACHED, &
      DASKR_INITIAL_CONDITIONS_FAILED, DASKR_CALLBACK_STOP, DASKR_SUCCESS, &
      DASKR_ZERO_WEIGHT, DASKR_PRECONDITIONER_FAILED, DASKR_ERROR_TEST_FAILED, &
      DASKR_CONVERGENCE_FAILED, DASKR_SINGULAR_MATRIX, &
      DASKR_CONVERGENCE_AND_ERROR_TEST_FAILED, DASKR_CALLBACK_RECOVERABLE, &
      DASKR_PSOLVE_FAILED, DASKR_KRYLOV_FAILED, DASKR_MESSAGE_LEN, DASKR_OUT_OF_MEMORY, &
      banded_preconditioner, ilu_options, ilu_preconditioner, rbd_preconditioner, &
      rbg_preconditioner
   use daskr_status_codes, only: DASKR_ILLEGAL_AFTER_FAILURE, DASKR_ILLEGAL_ATOL, &
      DASKR_ILLEGAL_CALLBACK, DASKR_ILLEGAL_KRYLOV_TOLERANCE, DASKR_ILLEGAL_H0, &
      DASKR_ILLEGAL_HMAX, DASKR_ILLEGAL_IC_AFTER_STEP, DASKR_ILLEGAL_IC_CONTROLS, &
      DASKR_ILLEGAL_CONSTRAINTS, DASKR_ILLEGAL_ALGEBRAIC, &
      DASKR_ILLEGAL_KRYLOV_ORTHOGONALIZATION, DASKR_ILLEGAL_KRYLOV_MAX_DIMENSION, &
      DASKR_ILLEGAL_MAX_ORDER, DASKR_ILLEGAL_ML, DASKR_ILLEGAL_MU, DASKR_ILLEGAL_NEQ, &
      DASKR_ILLEGAL_NOT_INITIALIZED, DASKR_ILLEGAL_NOT_STARTED, &
      DASKR_ILLEGAL_KRYLOV_MAX_RESTARTS, DASKR_ILLEGAL_NROOTS, DASKR_ILLEGAL_OPTION, &
      DASKR_ILLEGAL_RTOL, DASKR_ILLEGAL_SIZE, DASKR_ILLEGAL_TOL_ZERO, &
      DASKR_ILLEGAL_TOUT_BEHIND_T, DASKR_ILLEGAL_TOUT_EQUAL_T, &
      DASKR_ILLEGAL_TOUT_TOO_CLOSE, DASKR_ILLEGAL_TSTOP_BEHIND_TOUT, &
      DASKR_ILLEGAL_Y_CONSTRAINTS, DASKR_ILLEGAL_WEIGHT, DASKR_ILLEGAL_TSTOP_BEHIND_T, &
      DASKR_ILLEGAL_ROOTS_TOO_CLOSE, DASKR_ILLEGAL_ORDER_CHANGE
   use api_problems
   use api_pair
   use test_utils, only: finish
   implicit none
   integer, parameter :: dp = real64

   real(dp), parameter :: ydot_ref(3) = [-0.04_dp, 0.04_dp, 0.0_dp]

   call test_checks()
   call test_direct()
   call test_krylov()
   call test_roots_tstop_step()
   call test_initial_conditions()
   call test_ic_failure()
   call test_options()
   call test_between_calls()
   call test_failures()
   call test_interleaved()
   call test_config_boundaries()
   call test_max_order_and_ic_sizes()
   call test_raise_max_order()
   call test_start_resets()
   call test_status_messages()
   call test_out_of_memory()

   call finish('test_api')
   print '(a)', 'test_api: all passed'

contains

   pure function base_case(id, rtol, atol) result(c)
      integer, intent(in) :: id
      real(dp), intent(in) :: rtol, atol
      type(case_t) :: c
      c%id = id
      c%rtol = [rtol]
      c%atol = [atol]
   end function base_case

   impure subroutine expect(status, code, detail, name)
      type(daskr_status), intent(in) :: status
      integer, intent(in) :: code, detail
      character(len=*), intent(in) :: name
      if (status%code /= code .or. status%detail /= detail) then
         call fail(name//': status')
         print '(a,2i5,a,2i5)', '   got', status%code, status%detail, ' expected', &
            code, detail
      end if
   end subroutine expect

   impure subroutine need_ok(status, name)
      type(daskr_status), intent(in) :: status
      character(len=*), intent(in) :: name
      if (status%code <= 0 .or. .not. status%ok()) then
         call fail(name//': not a success')
         print '(a,2i5)', '   got', status%code, status%detail
      end if
   end subroutine need_ok

   impure subroutine ill(status, reason, name)
      type(daskr_status), intent(in) :: status
      integer, intent(in) :: reason
      character(len=*), intent(in) :: name
      call expect(status, DASKR_ILLEGAL_INPUT, reason, name)
   end subroutine ill

   ! ---------------------------------------------------------------------------------
   ! Life cycle and checks
   ! ---------------------------------------------------------------------------------

   impure subroutine test_checks()
      type(daskr_solver) :: s
      type(options_t) :: cfg
      type(procedures_t) :: cb
      type(ctx_t), target :: ctx
      type(daskr_status) :: st
      real(dp) :: t, y(3), yd(3)
      type(daskr_statistics) :: stats
      integer :: roots(1)

      ctx%id = 1
      cb%res => new_res
      cb%data = c_loc(ctx)
      cfg%rtol = [1.0e-6_dp]
      cfg%atol = [1.0e-8_dp]

      ! Not initialized
      call ill(s%start(0.0_dp, y, yd), DASKR_ILLEGAL_NOT_INITIALIZED, 'start before init')
      call ill(s%solve(1.0_dp, t, y, yd), DASKR_ILLEGAL_NOT_INITIALIZED, &
               'solve before init')
      call ill(s%step(1.0_dp, t, y, yd), DASKR_ILLEGAL_NOT_INITIALIZED, &
               'step before init')
      call ill(s%correct_initial(1.0_dp), DASKR_ILLEGAL_NOT_INITIALIZED, 'ic before init')
      call ill(s%set_max_step(1.0_dp), DASKR_ILLEGAL_NOT_INITIALIZED, &
               'max_step before init')
      call ill(s%set_max_order(2), DASKR_ILLEGAL_NOT_INITIALIZED, 'max_order before init')

      ! initialize
      call ill(init(s, cb, 0, cfg), DASKR_ILLEGAL_NEQ, 'neq = 0')
      call ill(init(s, cb, 3, cfg, nroots=-1), DASKR_ILLEGAL_NROOTS, 'nroots < 0')
      call ill(init(s, cb, 3, cfg, nroots=1), DASKR_ILLEGAL_CALLBACK, 'no roots')
      call check_cfg('no rtol', DASKR_ILLEGAL_SIZE, cfg, cb)
      call check_cfg('size rtol', DASKR_ILLEGAL_SIZE, cfg, cb)
      call check_cfg('size atol', DASKR_ILLEGAL_SIZE, cfg, cb)
      call check_cfg('size constraints', DASKR_ILLEGAL_SIZE, cfg, cb)
      call check_cfg('size algebraic', DASKR_ILLEGAL_SIZE, cfg, cb)
      call check_cfg('rtol < 0', DASKR_ILLEGAL_RTOL, cfg, cb)
      call check_cfg('atol < 0', DASKR_ILLEGAL_ATOL, cfg, cb)
      call check_cfg('tol 0', DASKR_ILLEGAL_TOL_ZERO, cfg, cb)
      call check_cfg('maxord 0', DASKR_ILLEGAL_MAX_ORDER, cfg, cb)
      call check_cfg('maxord 6', DASKR_ILLEGAL_MAX_ORDER, cfg, cb)
      call check_cfg('ml', DASKR_ILLEGAL_ML, cfg, cb)
      call check_cfg('ml big', DASKR_ILLEGAL_ML, cfg, cb)
      call check_cfg('mu', DASKR_ILLEGAL_MU, cfg, cb)
      call check_cfg('maxl', DASKR_ILLEGAL_KRYLOV_MAX_DIMENSION, cfg, cb)
      call check_cfg('maxl neg', DASKR_ILLEGAL_KRYLOV_MAX_DIMENSION, cfg, cb)
      call check_cfg('kmp', DASKR_ILLEGAL_KRYLOV_ORTHOGONALIZATION, cfg, cb)
      call check_cfg('nrmax', DASKR_ILLEGAL_KRYLOV_MAX_RESTARTS, cfg, cb)
      call check_cfg('epli 0', DASKR_ILLEGAL_KRYLOV_TOLERANCE, cfg, cb)
      call check_cfg('epli 1', DASKR_ILLEGAL_KRYLOV_TOLERANCE, cfg, cb)
      call check_cfg('icnstr', DASKR_ILLEGAL_CONSTRAINTS, cfg, cb)
      call check_cfg('ic mxnit', DASKR_ILLEGAL_IC_CONTROLS, cfg, cb)
      call check_cfg('ic epin', DASKR_ILLEGAL_IC_CONTROLS, cfg, cb)
      call check_cfg('ic stptol', DASKR_ILLEGAL_IC_CONTROLS, cfg, cb)
      call check_cfg('hmax', DASKR_ILLEGAL_HMAX, cfg, cb)
      call check_cfg('ic option', DASKR_ILLEGAL_OPTION, cfg, cb)
      call check_cfg('max_steps', DASKR_ILLEGAL_OPTION, cfg, cb)
      call check_cfg('no algebraic', DASKR_ILLEGAL_ALGEBRAIC, cfg, cb)
      call check_cfg('no algebraic excl', DASKR_ILLEGAL_ALGEBRAIC, cfg, cb)

      ! Not started
      st = init(s, cb, 3, cfg)
      call expect(st, 0, 0, 'initialize')
      call ill(s%solve(1.0_dp, t, y, yd), DASKR_ILLEGAL_NOT_STARTED, 'solve before start')
      call ill(s%step(1.0_dp, t, y, yd), DASKR_ILLEGAL_NOT_STARTED, 'step before start')
      call ill(s%correct_initial(1.0_dp), DASKR_ILLEGAL_NOT_STARTED, 'ic before start')
      call ill(s%set_max_step(1.0_dp), DASKR_ILLEGAL_NOT_STARTED, 'max_step before start')
      call ill(s%set_max_order(2), DASKR_ILLEGAL_NOT_STARTED, 'max_order before start')
      call ill(s%start(0.0_dp, [1.0_dp, 0.0_dp], yd), DASKR_ILLEGAL_SIZE, 'size y0')
      call ill(s%start(0.0_dp, y, [1.0_dp]), DASKR_ILLEGAL_SIZE, 'size ydot0')

      ! start, solve
      y = [1.0_dp, 0.0_dp, 0.0_dp]
      yd = [-0.04_dp, 0.04_dp, 0.0_dp]
      call expect(s%start(0.0_dp, y, yd), 0, 0, 'start')
      call ill(s%solve(1.0_dp, t, y(1:2), yd), DASKR_ILLEGAL_SIZE, 'size y')
      call ill(s%solve(1.0_dp, t, y, yd(1:2)), DASKR_ILLEGAL_SIZE, 'size ydot')
      call ill(s%solve(1.0_dp, t, y, yd, roots=roots), DASKR_ILLEGAL_SIZE, &
               'roots, nroots = 0')
      call ill(s%solve(0.0_dp, t, y, yd), DASKR_ILLEGAL_TOUT_EQUAL_T, 'tout = t')
      call expect(s%start(1.0_dp, [1.0_dp, 0.0_dp, 0.0_dp], yd), 0, 0, 'start 1')
      call ill(s%solve(1.0_dp + 4.0e-16_dp, t, y, yd), DASKR_ILLEGAL_TOUT_TOO_CLOSE, &
               'too close')
      call expect(s%start(0.0_dp, [1.0_dp, 0.0_dp, 0.0_dp], yd), 0, 0, 'start 0')
      call ill(s%solve(1.0_dp, t, y, yd, tstop=0.5_dp), DASKR_ILLEGAL_TSTOP_BEHIND_TOUT, &
               'tstop')
      call ill(s%correct_initial(1.0_dp), DASKR_ILLEGAL_OPTION, 'ic without option')
      ! The illegal calls left the first call as it was
      call need_ok(s%solve(1.0_dp, t, y, yd), 'solve after illegal input')
      call ill(s%solve(1.0_dp, t, y, yd), DASKR_ILLEGAL_TOUT_EQUAL_T, &
               'tout = t (continuation)')
      call need_ok(s%solve(2.0_dp, t, y, yd), 'continue after illegal input')
      call ill(s%set_max_step(-1.0_dp), DASKR_ILLEGAL_HMAX, 'set_max_step < 0')
      call ill(s%set_max_order(0), DASKR_ILLEGAL_MAX_ORDER, 'set_max_order 0')
      call ill(s%set_max_order(6), DASKR_ILLEGAL_MAX_ORDER, 'set_max_order 6')
      ! set_max_order cannot exceed the maximum order of initialize
      cfg%max_order = 1
      call expect(init(s, cb, 3, cfg), 0, 0, 're-initialize')
      call expect(s%start(0.0_dp, [1.0_dp, 0.0_dp, 0.0_dp], yd), 0, 0, 'start 2')
      call ill(s%set_max_order(2), DASKR_ILLEGAL_ORDER_CHANGE, &
               'set_max_order 2 > initial 1')
      call ill(s%set_max_order(3), DASKR_ILLEGAL_ORDER_CHANGE, &
               'set_max_order 3 > initial 1')
      call need_ok(s%solve(1.0e-3_dp, t, y, yd), 'solve after refused set_max_order')
      stats = s%statistics()
      if (stats%order_last /= 1) call fail('set_max_order refused: order')

      ! constraints of y
      cfg%max_order = 5
      cfg%constraints = [1, 1, 1]
      call expect(init(s, cb, 3, cfg), 0, 0, 'initialize constraints')
      call expect(s%start(0.0_dp, [-1.0_dp, 0.0_dp, 0.0_dp], yd), 0, 0, 'start 3')
      call ill(s%solve(1.0_dp, t, y, yd), DASKR_ILLEGAL_Y_CONSTRAINTS, 'constraints of y')
      ! ic after a step, h0 with the wrong sign
      deallocate (cfg%constraints)
      cfg%initial_conditions = DASKR_IC_Y
      cfg%h0 = 1.0e-3_dp
      call expect(init(s, cb, 3, cfg), 0, 0, 'initialize ic')
      call expect(s%start(0.0_dp, [1.0_dp, 0.0_dp, 0.0_dp], yd), 0, 0, 'start 4')
      call ill(s%solve(-1.0_dp, t, y, yd), DASKR_ILLEGAL_TOUT_BEHIND_T, 'h0 vs tout')
      cfg%h0 = 0.0_dp
      call expect(init(s, cb, 3, cfg), 0, 0, 'initialize ic 2')
      call expect(s%start(0.0_dp, [1.0_dp, 0.0_dp, 0.0_dp], &
                          [-0.04_dp, 0.04_dp, 0.0_dp]), 0, 0, 'start 5')
      call need_ok(s%correct_initial(1.0_dp), 'correct_initial')
      call need_ok(s%solve(1.0_dp, t, y, yd), 'solve after correct_initial')
      call ill(s%correct_initial(2.0_dp), DASKR_ILLEGAL_IC_AFTER_STEP, 'ic after step')
      ! start again begins again
      call expect(s%start(0.0_dp, [1.0_dp, 0.0_dp, 0.0_dp], &
                          [-0.04_dp, 0.04_dp, 0.0_dp]), 0, 0, 'restart')
      call need_ok(s%correct_initial(1.0_dp), 'correct_initial after restart')
      call need_ok(s%correct_initial(1.0_dp), 'correct_initial twice')

      ! A zero weight: atol = 0 and y(2) = 0
      cfg%initial_conditions = DASKR_IC_NONE
      cfg%atol = [0.0_dp]
      call expect(init(s, cb, 3, cfg), 0, 0, 'initialize atol 0')
      call expect(s%start(0.0_dp, [1.0_dp, 0.0_dp, 0.0_dp], yd), 0, 0, 'start 6')
      call ill(s%solve(1.0_dp, t, y, yd), DASKR_ILLEGAL_WEIGHT, 'zero weight')
      ! tstop behind t, on the first call and on a continuation
      cfg%atol = [1.0e-8_dp]
      call expect(init(s, cb, 3, cfg), 0, 0, 'initialize tstop')
      call expect(s%start(0.0_dp, [1.0_dp, 0.0_dp, 0.0_dp], &
                          [-0.04_dp, 0.04_dp, 0.0_dp]), 0, 0, 'start 7')
      call ill(s%solve(1.0_dp, t, y, yd, tstop=-1.0_dp), DASKR_ILLEGAL_TSTOP_BEHIND_T, &
               'tstop behind t')
      call need_ok(s%solve(1.0_dp, t, y, yd), 'solve before tstop behind t')
      call ill(s%solve(2.0_dp, t, y, yd, tstop=0.5_dp), DASKR_ILLEGAL_TSTOP_BEHIND_T, &
               'tstop behind t (continuation)')
      ! A root function zero at t0 and just after: y(1) - 0.98 with ydot(1) = 0
      cb%roots => new_roots
      call expect(init(s, cb, 3, cfg, nroots=1), 0, 0, 'initialize roots')
      call expect(s%start(0.0_dp, [0.98_dp, 0.0_dp, 0.0_dp], [0.0_dp, 0.0_dp, 0.0_dp]), &
                  0, 0, 'start 8')
      call ill(s%solve(1.0_dp, t, y, yd, roots=roots), DASKR_ILLEGAL_ROOTS_TOO_CLOSE, &
               'roots too close')

   end subroutine test_checks

      impure subroutine check_cfg(what, reason, cfg, cb)
      !! Modifies a copy of the good configuration, as `what` says, and checks.
         character(len=*), intent(in) :: what
         integer, intent(in) :: reason
         type(options_t), intent(in) :: cfg
         type(procedures_t), intent(in) :: cb
         type(options_t) :: c
         type(daskr_solver) :: s2
         real(dp) :: y(3), yd(3)
         c = cfg
         select case (what)
         case ('no rtol')
            deallocate (c%rtol)
         case ('size rtol')
            c%rtol = [1.0e-6_dp, 1.0e-6_dp]
         case ('size atol')
            c%atol = [1.0e-6_dp, 1.0e-6_dp]
         case ('size constraints')
            c%constraints = [1, 1]
         case ('size algebraic')
            c%algebraic = [.true.]
         case ('rtol < 0')
            c%rtol = [-1.0_dp]
         case ('atol < 0')
            c%atol = [-1.0_dp]
         case ('tol 0')
            c%rtol = [0.0_dp]
            c%atol = [0.0_dp]
         case ('maxord 0')
            c%max_order = 0
         case ('maxord 6')
            c%max_order = 6
         case ('ml')
            c%linear_solver = BANDED
            c%ml = -1
         case ('ml big')
            c%linear_solver = BANDED
            c%ml = 3
         case ('mu')
            c%linear_solver = BANDED
            c%mu = 3
         case ('maxl')
            c%linear_solver = KRYLOV
            c%max_dimension = 4
         case ('maxl neg')
            c%linear_solver = KRYLOV
            c%max_dimension = -1
         case ('kmp')
            c%linear_solver = KRYLOV
            c%max_dimension = 2
            c%orthogonalization = 3
         case ('nrmax')
            c%linear_solver = KRYLOV
            c%max_restarts = -1
         case ('epli 0')
            c%linear_solver = KRYLOV
            c%tolerance = 0.0_dp
         case ('epli 1')
            c%linear_solver = KRYLOV
            c%tolerance = 1.0_dp
         case ('icnstr')
            c%constraints = [1, 3, 1]
         case ('ic mxnit')
            c%initial_conditions = DASKR_IC_Y
            c%initial_max_iterations = -1
         case ('ic epin')
            c%initial_conditions = DASKR_IC_Y
            c%initial_newton_factor = -1.0_dp
         case ('ic stptol')
            c%initial_conditions = DASKR_IC_Y
            c%initial_step_tolerance = -1.0_dp
         case ('hmax')
            c%hmax = -1.0_dp
         case ('ic option')
            c%initial_conditions = 3
         case ('max_steps')
            c%max_steps = 0
         case ('no algebraic')
            c%initial_conditions = DASKR_IC_ALGEBRAIC
         case ('no algebraic excl')
            c%exclude_algebraic = .true.
         end select
         call ill(init(s2, cb, 3, c), reason, what)
         y = 0.0_dp
         yd = 0.0_dp
         ! A failed initialize leaves the solver not initialized
         call ill(s2%start(0.0_dp, y, yd), DASKR_ILLEGAL_NOT_INITIALIZED, what//': start')
      end subroutine check_cfg

   ! ---------------------------------------------------------------------------------
   ! Equality with the legacy driver
   ! ---------------------------------------------------------------------------------

   impure subroutine run_solves(c, name, touts, allow_failure)
   !! Runs a case with the touts; every call is compared with the legacy driver.
      type(case_t), intent(in) :: c
      character(len=*), intent(in) :: name
      real(dp), intent(in) :: touts(:)
      logical, intent(in), optional :: allow_failure
      type(pair_t), allocatable, target :: p
      type(daskr_status) :: st
      integer :: i

      allocate (p)
      p%c = c
      call setup_pair(p, name, st)
      if (st%code /= 0) then
         call fail(name//': setup')
         return
      end if
      do i = 1, size(touts)
         st = solve_pair(p, name, touts(i))
         if (st%code < 0) then
            if (present(allow_failure)) then
               if (allow_failure) cycle
            end if
            call fail(name//': unexpected failure')
            print '(a,2i5)', '   ', st%code, st%detail
            return
         end if
      end do
   end subroutine run_solves

   impure subroutine test_direct()
      type(case_t) :: c

      c = base_case(1, 1.0e-6_dp, 1.0e-9_dp)
      call run_solves(c, 'dense', [0.4_dp, 4.0_dp, 40.0_dp, 400.0_dp])
      c%use_jac = .true.
      call run_solves(c, 'dense jac', [0.4_dp, 4.0_dp, 40.0_dp, 400.0_dp])
      c%linear = BANDED
      c%ml = 2
      c%mu = 1
      call run_solves(c, 'banded robertson jac', [0.4_dp, 4.0_dp, 40.0_dp])
      c%use_jac = .false.
      call run_solves(c, 'banded robertson', [0.4_dp, 4.0_dp, 40.0_dp])

      c = base_case(3, 1.0e-6_dp, 1.0e-8_dp)
      c%linear = BANDED
      c%ml = 1
      c%mu = 1
      call run_solves(c, 'heat banded', [0.01_dp, 0.05_dp, 0.2_dp, 1.0_dp])
      c%use_jac = .true.
      call run_solves(c, 'heat banded jac', [0.01_dp, 0.05_dp, 0.2_dp, 1.0_dp])
      c%linear = DENSE
      call run_solves(c, 'heat dense jac', [0.01_dp, 0.05_dp, 0.2_dp, 1.0_dp])

      c = base_case(2, 1.0e-6_dp, 1.0e-8_dp)
      c%use_jac = .true.
      call run_solves(c, 'vdp', [0.5_dp, 1.0_dp, 2.0_dp, 3.0_dp])
      c%rtol = [1.0e-6_dp, 1.0e-8_dp]
      c%atol = [1.0e-8_dp, 1.0e-6_dp]
      call run_solves(c, 'vdp vector tolerances', [0.5_dp, 1.0_dp, 2.0_dp, 3.0_dp])
      c%rtol = [1.0e-6_dp]
      call run_solves(c, 'vdp vector atol', [0.5_dp, 1.0_dp, 2.0_dp, 3.0_dp])
      c%atol = [1.0e-8_dp]
      c%rtol = [1.0e-6_dp, 1.0e-8_dp]
      call run_solves(c, 'vdp vector rtol', [0.5_dp, 1.0_dp, 2.0_dp, 3.0_dp], .true.)
   end subroutine test_direct

   impure subroutine test_krylov()
      type(case_t) :: c

      c = base_case(1, 1.0e-6_dp, 1.0e-9_dp)
      c%linear = KRYLOV
      call run_solves(c, 'krylov robertson', [0.4_dp, 4.0_dp, 40.0_dp])
      c%use_psetup = .true.
      call run_solves(c, 'krylov robertson psetup', [0.4_dp, 4.0_dp, 40.0_dp, 400.0_dp])
      c = base_case(3, 1.0e-6_dp, 1.0e-8_dp)
      c%linear = KRYLOV
      c%use_psetup = .true.
      call run_solves(c, 'krylov heat psetup', [0.01_dp, 0.05_dp, 0.2_dp, 1.0_dp])
      c%use_psetup = .false.
      call run_solves(c, 'krylov heat', [0.01_dp, 0.05_dp, 0.2_dp, 1.0_dp])
      c%maxl = 7
      c%kmp = 4
      c%nrmax = 2
      c%epli = 0.1_dp
      c%use_psetup = .true.
      call run_solves(c, 'krylov heat controls', [0.01_dp, 0.05_dp, 0.2_dp, 1.0_dp])
      c%kmp = 0
      c%nrmax = 0
      call run_solves(c, 'krylov heat nrmax 0', [0.01_dp, 0.05_dp, 0.2_dp, 1.0_dp])
   end subroutine test_krylov

   impure subroutine test_roots_tstop_step()
      type(case_t) :: c
      type(pair_t), allocatable, target :: p
      type(daskr_status) :: st
      integer :: i

      c = base_case(2, 1.0e-6_dp, 1.0e-8_dp)
      c%use_jac = .true.
      c%nrt = 2
      allocate (p)
      p%c = c
      call setup_pair(p, 'vdp roots', st)
      do i = 1, 12
         st = solve_pair(p, 'vdp roots', 20.0_dp)
         if (st%code < 0) call fail('vdp roots: failure')
         if (st%code /= DASKR_ROOT_FOUND) exit
      end do
      if (i < 3) call fail('vdp roots: found too few roots')
      deallocate (p)

      c = base_case(1, 1.0e-6_dp, 1.0e-9_dp)
      c%nrt = 2
      allocate (p)
      p%c = c
      call setup_pair(p, 'robertson roots tstop', st)
      st = solve_pair(p, 'roots tstop 1', 0.25_dp, tstop=0.3_dp)
      if (st%code < 0) call fail('tstop 0.3 failed')
      st = solve_pair(p, 'roots tstop 2', 2.0_dp, tstop=5.0_dp)
      st = solve_pair(p, 'roots tstop 3', 5.0_dp, tstop=5.0_dp)
      st = solve_pair(p, 'roots tstop 4', 1.0e3_dp, tstop=1.0e3_dp)
      st = solve_pair(p, 'roots tstop 5', 1.0e4_dp)
      deallocate (p)

      ! tstop in the first call
      c = base_case(3, 1.0e-6_dp, 1.0e-8_dp)
      c%nrt = 1
      allocate (p)
      p%c = c
      call setup_pair(p, 'heat tstop first', st)
      st = solve_pair(p, 'heat tstop first 1', 0.05_dp, tstop=0.1_dp)
      if (st%code < 0) call fail('heat: tstop failed')
      st = solve_pair(p, 'heat tstop first 2', 1.0_dp)
      deallocate (p)

      ! step mode
      c = base_case(1, 1.0e-6_dp, 1.0e-9_dp)
      c%use_jac = .true.
      c%nrt = 1
      allocate (p)
      p%c = c
      call setup_pair(p, 'step', st)
      do i = 1, 25
         st = step_pair(p, 'step', 100.0_dp)
         if (st%code /= DASKR_STEP_TAKEN .and. st%code /= DASKR_ROOT_FOUND) &
            call fail('step: unexpected status')
      end do
      st = solve_pair(p, 'step then solve', 10.0_dp)
      st = step_pair(p, 'step with tstop', 15.0_dp, tstop=20.0_dp)
      st = step_pair(p, 'step with tstop 2', 100.0_dp, tstop=20.0_dp)
      deallocate (p)
   end subroutine test_roots_tstop_step

   impure subroutine test_initial_conditions()
      type(case_t) :: c
      real(dp) :: delta(10)
      integer :: i
      type(pair_t), allocatable, target :: p
      type(daskr_status) :: st

      ! Index-1 DAE, inconsistent y(2); algebraic computed
      c = base_case(4, 1.0e-6_dp, 1.0e-8_dp)
      c%ic = DASKR_IC_ALGEBRAIC
      c%algebraic = [.false., .true.]
      c%y0 = [1.0_dp, 0.5_dp]
      c%yd0 = [0.0_dp, 0.0_dp]
      allocate (p)
      p%c = c
      call setup_pair(p, 'ic algebraic', st)
      st = ic_pair(p, 'ic algebraic: correct_initial', 1.0_dp)
      if (st%code /= DASKR_INITIAL_CONDITIONS) call fail('ic algebraic: not computed')
      st = solve_pair(p, 'ic algebraic: solve', 1.0_dp)
      st = solve_pair(p, 'ic algebraic: solve 2', 2.0_dp)
      deallocate (p)

      ! Same, with a `tstop` that bounds the first step size, and one behind `tout`
      allocate (p)
      p%c = c
      call setup_pair(p, 'ic tstop', st)
      st = ic_pair(p, 'ic tstop: correct_initial', 1.0_dp, tstop=1.0e-6_dp)
      st = ic_pair(p, 'ic tstop: behind tout', 1.0_dp, tstop=-1.0_dp)
      st = solve_pair(p, 'ic tstop: solve', 1.0_dp)
      deallocate (p)

      ! Same, computed by the first solve
      allocate (p)
      p%c = c
      call setup_pair(p, 'ic by solve', st)
      st = solve_pair(p, 'ic by solve 1', 1.0_dp)
      st = solve_pair(p, 'ic by solve 2', 2.0_dp)
      deallocate (p)

      ! Robertson, y from ydot (mode 2), and with the controls
      c = base_case(1, 1.0e-6_dp, 1.0e-9_dp)
      c%ic = DASKR_IC_Y
      c%y0 = [0.99_dp, 0.004_dp, 0.006_dp]
      c%yd0 = [-0.04_dp, 0.04_dp, 0.0_dp]
      allocate (p)
      p%c = c
      call setup_pair(p, 'ic y', st)
      st = ic_pair(p, 'ic y: correct_initial', 1.0_dp)
      st = solve_pair(p, 'ic y: solve', 1.0_dp)
      st = solve_pair(p, 'ic y: solve 2', 10.0_dp)
      deallocate (p)

      c%mxnit = 8
      c%mxnj = 3
      c%mxnh = 4
      c%line_search = .false.
      c%epin = 0.02_dp
      c%stptol = 1.0e-8_dp
      call run_ic_case(c, 'ic y controls', .false.)
      c%linear = KRYLOV
      c%use_psetup = .true.
      call run_ic_case(c, 'ic y krylov controls', .false.)
      c = base_case(1, 1.0e-6_dp, 1.0e-9_dp)
      c%ic = DASKR_IC_Y
      c%linear = KRYLOV
      c%y0 = [0.99_dp, 0.004_dp, 0.006_dp]
      c%yd0 = [-0.04_dp, 0.04_dp, 0.0_dp]
      call run_ic_case(c, 'ic y krylov', .false.)

      ! Heat: y from ydot, a linear problem
      c = base_case(3, 1.0e-6_dp, 1.0e-8_dp)
      c%ic = DASKR_IC_Y
      c%y0 = [(sin(3.14159265_dp*real(i, dp)/11.0_dp), i=1, 10)]
      c%yd0 = spread(0.0_dp, 1, 10)
      call core_res(3, 0.0_dp, c%y0, c%yd0, delta)
      c%yd0 = -delta
      c%y0 = 0.9_dp*c%y0
      call run_ic_case(c, 'ic y heat', .true.)
      c%linear = KRYLOV
      c%use_psetup = .true.
      call run_ic_case(c, 'ic y heat krylov', .true.)
      c%mxnit = 12
      c%mxnj = 4
      c%line_search = .false.
      call run_ic_case(c, 'ic y heat krylov controls', .true.)

      ! Algebraic with the exclusion from the error test, and the constraints
      c = base_case(1, 1.0e-6_dp, 1.0e-9_dp)
      c%ic = DASKR_IC_ALGEBRAIC
      c%algebraic = [.false., .false., .true.]
      c%excl = .true.
      c%constraints = [1, 1, 1]
      c%y0 = [1.0_dp, 0.0_dp, 0.3_dp]
      c%yd0 = [-0.04_dp, 0.04_dp, 0.0_dp]
      call run_ic_case(c, 'ic algebraic excl constraints', .true.)
      c%linear = KRYLOV
      call run_ic_case(c, 'ic algebraic excl constraints krylov', .false.)
      c%ic = DASKR_IC_NONE
      c%y0 = [1.0_dp, 0.0_dp, 0.0_dp]
      c%nonneg = .true.
      call run_solves(c, 'excl, constraints, nonneg', [0.4_dp, 4.0_dp, 40.0_dp])
      c%linear = DENSE
      c%algebraic = [.false., .false., .false.]
      call run_solves(c, 'excl, all differential', [0.4_dp, 4.0_dp])
   end subroutine test_initial_conditions

   impure subroutine test_ic_failure()
   !! After a failure of the initial condition calculation, the next calls are refused until
   !! `start`: the steps were never set up.
      type(daskr_solver) :: s
      type(options_t) :: cfg
      type(procedures_t) :: cb
      type(ctx_t), target :: ctx
      real(dp) :: t, y(2), yd(2)
      type(daskr_statistics) :: st

      ctx%id = 5
      cb%res => new_res
      cb%data = c_loc(ctx)
      cfg%rtol = [1.0e-6_dp]
      cfg%atol = [1.0e-8_dp]
      cfg%initial_conditions = DASKR_IC_ALGEBRAIC
      cfg%algebraic = [.false., .true.]
      call expect(init(s, cb, 2, cfg), 0, 0, 'ic failure: initialize')
      call expect(s%start(0.0_dp, [1.0_dp, 1.0_dp], [-1.0_dp, 0.0_dp]), 0, 0, &
                  'ic failure: start')
      call expect(s%correct_initial(1.0_dp), DASKR_INITIAL_CONDITIONS_FAILED, 0, &
                  'ic failure: correct_initial')
      call expect(s%correct_initial(1.0_dp), DASKR_ILLEGAL_INPUT, &
                  DASKR_ILLEGAL_AFTER_FAILURE, &
                  'ic failure: correct_initial again')
      call expect(s%solve(1.0_dp, t, y, yd), DASKR_ILLEGAL_INPUT, &
                  DASKR_ILLEGAL_AFTER_FAILURE, &
                  'ic failure: solve')
      call expect(s%start(0.0_dp, [1.0_dp, 1.0_dp], [-1.0_dp, 0.0_dp]), 0, 0, &
                  'ic failure: start again')
      call expect(s%solve(1.0_dp, t, y, yd), DASKR_INITIAL_CONDITIONS_FAILED, 0, &
                  'ic failure: solve again')
      st = s%statistics()
      if (st%nst /= 0) call fail('ic failure: steps taken')
   end subroutine test_ic_failure

   impure subroutine run_ic_case(c, name, must_work)
   !! correct_initial, then solve; and solve alone (the first solve does the calculation).
      type(case_t), intent(in) :: c
      character(len=*), intent(in) :: name
      logical, intent(in) :: must_work
      type(pair_t), allocatable, target :: p
      type(daskr_status) :: st

      allocate (p)
      p%c = c
      call setup_pair(p, name, st)
      st = ic_pair(p, name//': ic', 1.0_dp)
      if (must_work .and. st%code /= DASKR_INITIAL_CONDITIONS) &
         call fail(name//': ic did not work')
      st = solve_pair(p, name//': solve', 1.0_dp)
      st = solve_pair(p, name//': solve 2', 5.0_dp)
      deallocate (p)
      allocate (p)
      p%c = c
      call setup_pair(p, name, st)
      st = solve_pair(p, name//': first solve', 1.0_dp)
      st = solve_pair(p, name//': first solve 2', 5.0_dp)
   end subroutine run_ic_case

   impure subroutine test_options()
      type(case_t) :: c

      c = base_case(1, 1.0e-6_dp, 1.0e-9_dp)
      c%h0 = 1.0e-5_dp
      call run_solves(c, 'h0', [0.4_dp, 4.0_dp])
      c%h0 = 0
      c%hmax = 0.05_dp
      call run_solves(c, 'hmax', [0.4_dp, 4.0_dp])
      c%hmax = 0
      c%max_order = 3
      call run_solves(c, 'max_order 3', [0.4_dp, 4.0_dp, 40.0_dp])
      c%max_order = 1
      call run_solves(c, 'max_order 1', [0.4_dp, 1.0_dp], allow_failure=.true.)
      c%max_order = 2
      c%h0 = 1.0e-4_dp
      c%hmax = 1.0_dp
      c%linear = KRYLOV
      call run_solves(c, 'krylov h0 hmax max_order 2', [0.4_dp, 4.0_dp])
      c = base_case(1, 1.0e-6_dp, 1.0e-9_dp)
      c%nonneg = .true.
      call run_solves(c, 'nonneg', [0.4_dp, 4.0_dp, 40.0_dp])
      c%constraints = [1, 1, 1]
      call run_solves(c, 'nonneg and constraints', [0.4_dp, 4.0_dp, 40.0_dp])
      c%nonneg = .false.
      call run_solves(c, 'constraints', [0.4_dp, 4.0_dp, 40.0_dp])
   end subroutine test_options

   impure subroutine test_between_calls()
      type(case_t) :: c
      type(pair_t), allocatable, target :: p
      type(daskr_status) :: st
      integer :: k
      type(daskr_statistics) :: sx

      c = base_case(1, 1.0e-6_dp, 1.0e-9_dp)
      allocate (p)
      p%c = c
      call setup_pair(p, 'between', st)
      st = solve_pair(p, 'between 1', 0.4_dp)
      st = max_step_pair(p, 0.02_dp)
      call need_ok_code(st, 'set_max_step')
      st = solve_pair(p, 'between 2', 0.8_dp)
      sx = p%s%statistics()
      k = sx%order_next
      st = max_order_pair(p, k)
      call need_ok_code(st, 'set_max_order')
      if (k > 1) call ill(p%s%set_max_order(k - 1), &
                           DASKR_ILLEGAL_ORDER_CHANGE, 'order below')
      st = solve_pair(p, 'between 3', 4.0_dp)
      st = max_step_pair(p, 0.0_dp)
      sx = p%s%statistics()
      k = sx%order_next
      st = max_order_pair(p, min(5, k + 1))
      st = solve_pair(p, 'between 4', 40.0_dp)
      deallocate (p)

      ! Krylov: the order can only be lowered
      c%linear = KRYLOV
      c%use_psetup = .true.
      allocate (p)
      p%c = c
      call setup_pair(p, 'between krylov', st)
      st = solve_pair(p, 'between krylov 1', 0.4_dp)
      st = max_order_pair(p, 5)
      st = max_step_pair(p, 0.05_dp)
      st = solve_pair(p, 'between krylov 2', 4.0_dp)
   end subroutine test_between_calls

   impure subroutine test_failures()
      type(case_t) :: c
      type(pair_t), allocatable, target :: p
      type(daskr_status) :: st
      real(dp), allocatable :: rtol(:), atol(:)

      ! Too much accuracy: the tolerances are increased; a continuation works
      c = base_case(1, 1.0e-18_dp, 1.0e-20_dp)
      allocate (p)
      p%c = c
      call setup_pair(p, 'accuracy', st)
      st = solve_pair(p, 'accuracy 1', 1.0_dp)
      if (st%code /= DASKR_TOO_MUCH_ACCURACY) call fail('accuracy: expected -2')
      call p%s%tolerances(rtol, atol)
      if (rtol(1) <= 1.0e-18_dp) call fail('accuracy: rtol not increased')
      st = solve_pair(p, 'accuracy 2', 1.0_dp)
      st = solve_pair(p, 'accuracy 3', 10.0_dp)
      ! start restores the tolerances
      st = p%s%start(0.0_dp, p%c%y0, p%c%yd0)
      call p%s%tolerances(rtol, atol)
      if (rtol(1) /= 1.0e-18_dp) call fail('start: tolerances not restored')
      deallocate (p)

      ! Too many steps (500 in each call)
      c = base_case(2, 1.0e-8_dp, 1.0e-10_dp)
      c%use_jac = .true.
      allocate (p)
      p%c = c
      call setup_pair(p, 'many steps', st)
      st = solve_pair(p, 'many steps 1', 100.0_dp)
      if (st%code /= DASKR_TOO_MANY_STEPS) call fail('many steps: expected -1')
      st = solve_pair(p, 'many steps 2', 100.0_dp)
      st = solve_pair(p, 'many steps 3', 100.0_dp)
      deallocate (p)

      ! Too many steps, then the first call (initial conditions) of a Krylov method
      c%linear = KRYLOV
      c%use_psetup = .true.
      allocate (p)
      p%c = c
      call setup_pair(p, 'many steps krylov', st)
      st = solve_pair(p, 'many steps krylov 1', 100.0_dp)
      st = solve_pair(p, 'many steps krylov 2', 100.0_dp)
      deallocate (p)

      call psetup_stops()
   end subroutine test_failures

   impure subroutine psetup_stops()
   !! A negative `ierr` of `psetup` stops the integration.
      type(daskr_solver) :: s
      type(options_t) :: cfg
      type(procedures_t) :: cb
      type(ctx_t), target :: ctx
      real(dp) :: t, y(3), yd(3)

      ctx%id = 1
      ctx%psetup_ierr = -1
      cb%res => new_res
      allocate (diagonal :: cb%preconditioner)
      cb%data = c_loc(ctx)
      cfg%rtol = [1.0e-6_dp]
      cfg%atol = [1.0e-8_dp]
      cfg%linear_solver = KRYLOV
      call expect(init(s, cb, 3, cfg), 0, 0, 'psetup stops: initialize')
      y = [1.0_dp, 0.0_dp, 0.0_dp]
      yd = [-0.04_dp, 0.04_dp, 0.0_dp]
      call expect(s%start(0.0_dp, y, yd), 0, 0, 'psetup stops: start')
      call expect(s%solve(1.0_dp, t, y, yd), DASKR_CALLBACK_STOP, 0, 'psetup stops')
   end subroutine psetup_stops

   ! ---------------------------------------------------------------------------------
   ! Boundaries of the checks of `initialize`, and other standalone checks
   ! ---------------------------------------------------------------------------------

   impure subroutine try_cfg(neq, c, cb, reason, name)
   !! `initialize` with `c`: success if `reason = 0`, else this illegal input.
      integer, intent(in) :: neq
      type(options_t), intent(in) :: c
      type(procedures_t), intent(in) :: cb
      integer, intent(in) :: reason
      character(len=*), intent(in) :: name
      type(daskr_solver) :: s

      if (reason == 0) then
         call expect(init(s, cb, neq, c), 0, 0, name)
      else
         call ill(init(s, cb, neq, c), reason, name)
      end if
   end subroutine try_cfg

   impure subroutine test_config_boundaries()
   !! Every check of `check_config` and `check_tolerances` at both sides of its limit.
      type(options_t) :: g, c
      type(procedures_t) :: cb
      type(ctx_t), target :: ctx
      type(daskr_solver) :: s
      type(daskr_status) :: st
      real(dp) :: t, y(3), yd(3)

      ctx%id = 1
      cb%res => new_res
      cb%data = c_loc(ctx)
      g%rtol = [1.0e-6_dp]
      g%atol = [1.0e-8_dp]
      call try_cfg(3, g, cb, 0, 'cfg: good')

      ! Sizes
      c = g
      deallocate (c%atol)
      call try_cfg(3, c, cb, DASKR_ILLEGAL_SIZE, 'cfg: atol not allocated')
      c = g
      deallocate (c%rtol)
      call try_cfg(3, c, cb, DASKR_ILLEGAL_SIZE, 'cfg: rtol not allocated')
      deallocate (c%atol)
      call try_cfg(3, c, cb, DASKR_ILLEGAL_SIZE, 'cfg: none allocated')
      c = g
      c%rtol = [1.0e-6_dp, 1.0e-6_dp, 1.0e-6_dp, 1.0e-6_dp]
      call try_cfg(3, c, cb, DASKR_ILLEGAL_SIZE, 'cfg: rtol larger than neq')
      c%rtol = [1.0e-6_dp, 1.0e-6_dp]
      call try_cfg(3, c, cb, DASKR_ILLEGAL_SIZE, 'cfg: rtol smaller than neq')
      c%rtol = [1.0e-6_dp, 1.0e-6_dp, 1.0e-6_dp]
      call try_cfg(3, c, cb, 0, 'cfg: rtol of size neq')
      c = g
      c%atol = [1.0e-8_dp, 1.0e-8_dp, 1.0e-8_dp, 1.0e-8_dp]
      call try_cfg(3, c, cb, DASKR_ILLEGAL_SIZE, 'cfg: atol larger than neq')
      c%atol = [1.0e-8_dp, 1.0e-8_dp]
      call try_cfg(3, c, cb, DASKR_ILLEGAL_SIZE, 'cfg: atol smaller than neq')
      c%atol = [1.0e-8_dp, 1.0e-8_dp, 1.0e-8_dp]
      call try_cfg(3, c, cb, 0, 'cfg: atol of size neq')
      c = g
      c%constraints = [1, 1, 1, 1]
      call try_cfg(3, c, cb, DASKR_ILLEGAL_SIZE, 'cfg: constraints larger than neq')
      c%constraints = [1, 1]
      call try_cfg(3, c, cb, DASKR_ILLEGAL_SIZE, 'cfg: constraints smaller than neq')
      c%constraints = [1, 0, -1]
      call try_cfg(3, c, cb, 0, 'cfg: constraints of size neq')
      c = g
      c%algebraic = [.true., .false., .true., .false.]
      call try_cfg(3, c, cb, DASKR_ILLEGAL_SIZE, 'cfg: algebraic larger than neq')
      c%algebraic = [.true., .false.]
      call try_cfg(3, c, cb, DASKR_ILLEGAL_SIZE, 'cfg: algebraic smaller than neq')
      c%algebraic = [.false., .false., .true.]
      call try_cfg(3, c, cb, 0, 'cfg: algebraic of size neq')
      ! a wrong size of one of them is enough, whatever the other is
      c%constraints = [1, 1, 1, 1]
      call try_cfg(3, c, cb, DASKR_ILLEGAL_SIZE, &
                   'cfg: constraints wrong, algebraic right')
      c%constraints = [1, 1, 1]
      c%algebraic = [.true.]
      call try_cfg(3, c, cb, DASKR_ILLEGAL_SIZE, &
                   'cfg: constraints right, algebraic wrong')

      ! Options out of range
      c = g
      c%linear_solver = BANDED
      call try_cfg(3, c, cb, 0, 'cfg: linear_solver banded')
      c%linear_solver = KRYLOV
      call try_cfg(3, c, cb, 0, 'cfg: linear_solver krylov')
      c = g
      c%initial_conditions = -1
      call try_cfg(3, c, cb, DASKR_ILLEGAL_OPTION, 'cfg: initial_conditions -1')
      c%initial_conditions = 3
      call try_cfg(3, c, cb, DASKR_ILLEGAL_OPTION, 'cfg: initial_conditions 3')
      c%initial_conditions = DASKR_IC_Y
      call try_cfg(3, c, cb, 0, 'cfg: initial_conditions y')
      c = g
      c%max_steps = -1
      call try_cfg(3, c, cb, DASKR_ILLEGAL_OPTION, 'cfg: max_steps -1')
      c%max_steps = 0
      call try_cfg(3, c, cb, DASKR_ILLEGAL_OPTION, 'cfg: max_steps 0')
      c%max_steps = 1
      call try_cfg(3, c, cb, 0, 'cfg: max_steps 1')
      c = g
      c%max_order = -1
      call try_cfg(3, c, cb, DASKR_ILLEGAL_MAX_ORDER, 'cfg: max_order -1')
      c%max_order = 0
      call try_cfg(3, c, cb, DASKR_ILLEGAL_MAX_ORDER, 'cfg: max_order 0')
      c%max_order = 1
      call try_cfg(3, c, cb, 0, 'cfg: max_order 1')
      c%max_order = 5
      call try_cfg(3, c, cb, 0, 'cfg: max_order 5')
      c%max_order = 6
      call try_cfg(3, c, cb, DASKR_ILLEGAL_MAX_ORDER, 'cfg: max_order 6')

      ! Krylov: maxl (default min(5, neq)), kmp, nrmax, epli
      c = g
      c%linear_solver = KRYLOV
      c%orthogonalization = 3
      call try_cfg(3, c, cb, 0, 'cfg: kmp = default maxl = neq')
      c%orthogonalization = 4
      call try_cfg(3, c, cb, DASKR_ILLEGAL_KRYLOV_ORTHOGONALIZATION, &
                   'cfg: kmp > default maxl = neq')
      c%orthogonalization = 1
      call try_cfg(3, c, cb, 0, 'cfg: kmp 1')
      c%orthogonalization = 0
      call try_cfg(3, c, cb, 0, 'cfg: kmp 0 (default)')
      c%orthogonalization = -1
      call try_cfg(3, c, cb, DASKR_ILLEGAL_KRYLOV_ORTHOGONALIZATION, 'cfg: kmp -1')
      c%orthogonalization = 5
      call try_cfg(10, c, cb, 0, 'cfg: kmp = default maxl = 5, neq = 10')
      c%orthogonalization = 6
      call try_cfg(10, c, cb, DASKR_ILLEGAL_KRYLOV_ORTHOGONALIZATION, &
                   'cfg: kmp > default maxl = 5, neq = 10')
      c%max_dimension = 10
      c%orthogonalization = 10
      call try_cfg(10, c, cb, 0, 'cfg: maxl = kmp = neq')
      c%max_dimension = 11
      call try_cfg(10, c, cb, DASKR_ILLEGAL_KRYLOV_MAX_DIMENSION, 'cfg: maxl > neq')
      c%max_dimension = 1
      c%orthogonalization = 1
      call try_cfg(10, c, cb, 0, 'cfg: maxl = kmp = 1')
      c%max_dimension = -1
      call try_cfg(10, c, cb, DASKR_ILLEGAL_KRYLOV_MAX_DIMENSION, 'cfg: maxl -1')
      c%max_dimension = 4
      c%orthogonalization = 5
      call try_cfg(10, c, cb, DASKR_ILLEGAL_KRYLOV_ORTHOGONALIZATION, &
                   'cfg: kmp = maxl + 1')
      c%orthogonalization = 4
      call try_cfg(10, c, cb, 0, 'cfg: kmp = maxl')
      c = g
      c%linear_solver = KRYLOV
      c%max_restarts = 0
      call try_cfg(3, c, cb, 0, 'cfg: nrmax 0')
      c%max_restarts = -1
      call try_cfg(3, c, cb, DASKR_ILLEGAL_KRYLOV_MAX_RESTARTS, 'cfg: nrmax -1')
      c%max_restarts = 5
      c%tolerance = 1.0e-9_dp
      call try_cfg(3, c, cb, 0, 'cfg: epli tiny')
      c%tolerance = 0.999_dp
      call try_cfg(3, c, cb, 0, 'cfg: epli 0.999')
      c%tolerance = -0.1_dp
      call try_cfg(3, c, cb, DASKR_ILLEGAL_KRYLOV_TOLERANCE, 'cfg: epli < 0')
      c%tolerance = 1.5_dp
      call try_cfg(3, c, cb, DASKR_ILLEGAL_KRYLOV_TOLERANCE, 'cfg: epli > 1')
      ! the Krylov controls are not checked for the other methods
      c = g
      c%max_dimension = -1
      c%orthogonalization = -1
      c%max_restarts = -1
      c%tolerance = 5.0_dp
      call try_cfg(3, c, cb, 0, 'cfg: Krylov controls of a direct method')
      c%linear_solver = BANDED
      call try_cfg(3, c, cb, 0, 'cfg: Krylov controls of a banded method')

      ! Controls of the initial condition calculation (only with `initial_conditions`)
      c = g
      c%initial_conditions = DASKR_IC_Y
      call try_cfg(3, c, cb, 0, 'cfg: ic controls default')
      c%initial_max_h = -1
      call try_cfg(3, c, cb, DASKR_ILLEGAL_IC_CONTROLS, 'cfg: initial_max_h -1')
      c%initial_max_h = 0
      call try_cfg(3, c, cb, 0, 'cfg: initial_max_h 0')
      c%initial_max_h = 1
      call try_cfg(3, c, cb, 0, 'cfg: initial_max_h 1')
      c%initial_max_h = 0
      c%initial_max_jacobians = -1
      call try_cfg(3, c, cb, DASKR_ILLEGAL_IC_CONTROLS, 'cfg: initial_max_jacobians -1')
      c%initial_max_jacobians = 1
      call try_cfg(3, c, cb, 0, 'cfg: initial_max_jacobians 1')
      c%initial_max_jacobians = 0
      c%initial_max_iterations = -1
      call try_cfg(3, c, cb, DASKR_ILLEGAL_IC_CONTROLS, 'cfg: initial_max_iterations -1')
      c%initial_max_iterations = 1
      call try_cfg(3, c, cb, 0, 'cfg: initial_max_iterations 1')
      c%initial_max_iterations = 0
      c%initial_newton_factor = -1.0e-3_dp
      call try_cfg(3, c, cb, DASKR_ILLEGAL_IC_CONTROLS, 'cfg: initial_newton_factor < 0')
      c%initial_newton_factor = 1.0e-3_dp
      call try_cfg(3, c, cb, 0, 'cfg: initial_newton_factor > 0')
      c%initial_newton_factor = 0
      c%initial_step_tolerance = -1.0e-3_dp
      call try_cfg(3, c, cb, DASKR_ILLEGAL_IC_CONTROLS, 'cfg: initial_step_tolerance < 0')
      c%initial_step_tolerance = 1.0e-3_dp
      call try_cfg(3, c, cb, 0, 'cfg: initial_step_tolerance > 0')
      ! with the algebraic components, and with a Krylov method
      c = g
      c%initial_conditions = DASKR_IC_ALGEBRAIC
      c%algebraic = [.false., .false., .true.]
      c%initial_max_h = -1
      call try_cfg(3, c, cb, DASKR_ILLEGAL_IC_CONTROLS, &
                   'cfg: initial_max_h -1 (algebraic)')
      c%linear_solver = KRYLOV
      call try_cfg(3, c, cb, DASKR_ILLEGAL_IC_CONTROLS, 'cfg: initial_max_h -1 (krylov)')
      ! checked before `algebraic`
      deallocate (c%algebraic)
      call try_cfg(3, c, cb, DASKR_ILLEGAL_IC_CONTROLS, 'cfg: ic controls before id')
      c%initial_max_h = 0
      c%linear_solver = DENSE
      call try_cfg(3, c, cb, DASKR_ILLEGAL_ALGEBRAIC, 'cfg: algebraic needed for ic')
      c%initial_conditions = DASKR_IC_Y
      call try_cfg(3, c, cb, 0, 'cfg: algebraic not needed for ic y')
      c%exclude_algebraic = .true.
      call try_cfg(3, c, cb, DASKR_ILLEGAL_ALGEBRAIC, 'cfg: algebraic needed to exclude')
      c%algebraic = [.true., .true., .true.]
      call try_cfg(3, c, cb, 0, 'cfg: algebraic given to exclude')
      ! without `initial_conditions` the controls are not checked
      c = g
      c%initial_max_h = -1
      c%initial_max_jacobians = -1
      c%initial_max_iterations = -1
      c%initial_newton_factor = -1.0_dp
      c%initial_step_tolerance = -1.0_dp
      call try_cfg(3, c, cb, 0, 'cfg: ic controls without ic')

      ! Band
      c = g
      c%linear_solver = BANDED
      call try_cfg(3, c, cb, 0, 'cfg: ml = mu = 0')
      c%ml = 2
      c%mu = 2
      call try_cfg(3, c, cb, 0, 'cfg: ml = mu = neq - 1')
      c%ml = 3
      c%mu = 0
      call try_cfg(3, c, cb, DASKR_ILLEGAL_ML, 'cfg: ml = neq')
      c%ml = -1
      call try_cfg(3, c, cb, DASKR_ILLEGAL_ML, 'cfg: ml = -1')
      c%ml = 0
      c%mu = 3
      call try_cfg(3, c, cb, DASKR_ILLEGAL_MU, 'cfg: mu = neq')
      c%mu = -1
      call try_cfg(3, c, cb, DASKR_ILLEGAL_MU, 'cfg: mu = -1')
      c%ml = -1
      call try_cfg(3, c, cb, DASKR_ILLEGAL_ML, 'cfg: ml and mu illegal')
      c%linear_solver = DENSE
      c%ml = 7
      c%mu = -4
      call try_cfg(3, c, cb, 0, 'cfg: the band of a dense method')
      c%linear_solver = KRYLOV
      call try_cfg(3, c, cb, 0, 'cfg: the band of a Krylov method')

      ! Constraints, hmax
      c = g
      c%constraints = [0, 0, -3]
      call try_cfg(3, c, cb, DASKR_ILLEGAL_CONSTRAINTS, 'cfg: constraint -3')
      c%constraints = [3, 0, 0]
      call try_cfg(3, c, cb, DASKR_ILLEGAL_CONSTRAINTS, 'cfg: constraint 3')
      c%constraints = [-2, 2, 0]
      call try_cfg(3, c, cb, 0, 'cfg: constraints -2, 2')
      c = g
      c%hmax = -1.0e-300_dp
      call try_cfg(3, c, cb, DASKR_ILLEGAL_HMAX, 'cfg: hmax is negative or a NaN')
      c%hmax = 0
      call try_cfg(3, c, cb, 0, 'cfg: hmax 0')
      c%hmax = 1.0e-300_dp
      call try_cfg(3, c, cb, 0, 'cfg: hmax > 0')

      ! Tolerances
      c = g
      c%rtol = [0.0_dp]
      call try_cfg(3, c, cb, 0, 'cfg: rtol 0, atol > 0')
      c = g
      c%atol = [0.0_dp]
      call try_cfg(3, c, cb, 0, 'cfg: rtol > 0, atol 0')
      c%rtol = [0.0_dp]
      call try_cfg(3, c, cb, DASKR_ILLEGAL_TOL_ZERO, 'cfg: both 0')
      c%rtol = [0.0_dp, 0.0_dp, 0.0_dp]
      c%atol = [0.0_dp, 0.0_dp, 0.0_dp]
      call try_cfg(3, c, cb, DASKR_ILLEGAL_TOL_ZERO, 'cfg: both 0, vectors')
      c%atol = [1.0e-8_dp, 0.0_dp, 0.0_dp]
      call try_cfg(3, c, cb, 0, 'cfg: one atol > 0 (first)')
      c%atol = [0.0_dp, 0.0_dp, 1.0e-8_dp]
      call try_cfg(3, c, cb, 0, 'cfg: one atol > 0 (last)')
      c%atol = [0.0_dp]
      c%rtol = [0.0_dp, 0.0_dp, 1.0e-6_dp]
      call try_cfg(3, c, cb, 0, 'cfg: one rtol > 0 (last)')
      c%rtol = [1.0e-6_dp, -1.0e-6_dp, 1.0e-6_dp]
      call try_cfg(3, c, cb, DASKR_ILLEGAL_RTOL, 'cfg: rtol < 0 (middle)')
      c%rtol = [1.0e-6_dp, 1.0e-6_dp, -1.0e-30_dp]
      call try_cfg(3, c, cb, DASKR_ILLEGAL_RTOL, 'cfg: rtol < 0 (last)')
      c%rtol = [-1.0_dp, 1.0_dp, 1.0_dp]
      call try_cfg(3, c, cb, DASKR_ILLEGAL_RTOL, 'cfg: rtol < 0 (first), atol 0')
      c = g
      c%atol = [1.0e-8_dp, 1.0e-8_dp, -1.0e-30_dp]
      call try_cfg(3, c, cb, DASKR_ILLEGAL_ATOL, 'cfg: atol < 0 (last)')
      c%atol = [-1.0e-8_dp, 1.0e-8_dp, 1.0e-8_dp]
      call try_cfg(3, c, cb, DASKR_ILLEGAL_ATOL, 'cfg: atol < 0 (first)')
      c%rtol = [-1.0_dp]
      call try_cfg(3, c, cb, DASKR_ILLEGAL_RTOL, 'cfg: rtol and atol < 0')
      c%rtol = [0.0_dp]
      c%atol = [-1.0_dp]
      call try_cfg(3, c, cb, DASKR_ILLEGAL_ATOL, 'cfg: rtol 0, atol < 0')

      ! h0: the sign must agree with the direction `tout - t`
      c = g
      c%h0 = -1.0e-3_dp
      call expect(init(s, cb, 3, c), 0, 0, 'h0 < 0: initialize')
      y = [1.0_dp, 0.0_dp, 0.0_dp]
      yd = [-0.04_dp, 0.04_dp, 0.0_dp]
      call expect(s%start(0.0_dp, y, yd), 0, 0, 'h0 < 0: start')
      call ill(s%solve(1.0_dp, t, y, yd), DASKR_ILLEGAL_TOUT_BEHIND_T, 'h0 < 0, tout > t')
      call expect(s%start(0.0_dp, [1.0_dp, 0.0_dp, 0.0_dp], yd), 0, 0, 'h0 < 0: start 2')
      st = s%solve(-1.0e-2_dp, t, y, yd)
      if (st%code == DASKR_ILLEGAL_INPUT .or. st%code < 0) then
         call fail('h0 < 0, tout < t: not a success')
         print '(a,2i5)', '   got', st%code, st%detail
      end if
      c%h0 = 1.0e-3_dp
      call expect(init(s, cb, 3, c), 0, 0, 'h0 > 0: initialize')
      call expect(s%start(0.0_dp, [1.0_dp, 0.0_dp, 0.0_dp], yd), 0, 0, 'h0 > 0: start')
      call ill(s%solve(-1.0_dp, t, y, yd), DASKR_ILLEGAL_TOUT_BEHIND_T, &
               'h0 > 0, tout < t')
      call need_ok(s%solve(1.0_dp, t, y, yd), 'h0 > 0, tout > t')
   end subroutine test_config_boundaries

   impure subroutine test_max_order_and_ic_sizes()
   !! `set_max_order` before the first step; sizes of the arguments of `correct_initial`.
      type(daskr_solver) :: s
      type(options_t) :: cfg
      type(procedures_t) :: cb
      type(ctx_t), target :: ctx
      real(dp) :: t, y(3), yd(3)
      real(dp) :: y3(3), yd3(3), y2s(2), y4(4), yd2s(2), yd4(4)
      type(daskr_statistics) :: stats
      integer :: i

      ctx%id = 1
      cb%res => new_res
      cb%data = c_loc(ctx)
      cfg%rtol = [1.0e-6_dp]
      cfg%atol = [1.0e-8_dp]
      y = [1.0_dp, 0.0_dp, 0.0_dp]
      yd = [-0.04_dp, 0.04_dp, 0.0_dp]
      call expect(init(s, cb, 3, cfg), 0, 0, 'max order: initialize')
      call expect(s%start(0.0_dp, y, yd), 0, 0, 'max order: start')
      ! before the first step the order is 0: only the range matters
      call ill(s%set_max_order(0), DASKR_ILLEGAL_MAX_ORDER, &
               'set_max_order 0 before a step')
      call ill(s%set_max_order(-1), DASKR_ILLEGAL_MAX_ORDER, &
               'set_max_order -1 before a step')
      call ill(s%set_max_order(6), DASKR_ILLEGAL_MAX_ORDER, &
               'set_max_order 6 before a step')
      call expect(s%set_max_order(1), 0, 0, 'set_max_order 1 before a step')
      call expect(s%set_max_order(5), 0, 0, 'set_max_order 5 before a step')
      ! the maximum order is used
      call expect(s%set_max_order(1), 0, 0, 'set_max_order 1')
      call need_ok(s%solve(1.0e-2_dp, t, y, yd), 'solve with max order 1')
      stats = s%statistics()
      if (stats%order_last /= 1) call fail('max order 1: order of the steps')
      call expect(s%start(0.0_dp, [1.0_dp, 0.0_dp, 0.0_dp], ydot_ref), &
                  0, 0, 'start again')
      call expect(s%set_max_order(5), 0, 0, 'set_max_order 5 after start')
      call need_ok(s%solve(100.0_dp, t, y, yd), 'solve with max order 5')
      stats = s%statistics()
      if (stats%order_next < 2) call fail('max order 5: order not raised')
      ! it cannot be lower than the order of the next step
      call ill(s%set_max_order(stats%order_next - 1), DASKR_ILLEGAL_ORDER_CHANGE, &
               'set_max_order below the order of the next step')
      call expect(s%set_max_order(stats%order_next), 0, 0, &
                  'set_max_order = order of the next step')

      ! The limit is that of `initialize`, for all the linear solvers
      cfg%max_order = 2
      cfg%initial_conditions = DASKR_IC_ALGEBRAIC
      cfg%algebraic = [.false., .false., .true.]
      do i = 1, 2
         cfg%linear_solver = merge(KRYLOV, DENSE, i == 1)
         call expect(init(s, cb, 3, cfg), 0, 0, 'max order limit: initialize')
         call expect(s%start(0.0_dp, [1.0_dp, 0.0_dp, 0.0_dp], ydot_ref), &
                     0, 0, 'max order limit: start')
         call expect(s%set_max_order(2), 0, 0, 'set_max_order = initialize')
         call ill(s%set_max_order(3), DASKR_ILLEGAL_ORDER_CHANGE, &
                  'set_max_order > initialize')
         call expect(s%set_max_order(1), 0, 0, 'set_max_order < initialize')
         call expect(s%set_max_order(2), 0, 0, 'set_max_order: back to initialize')
         call need_ok(s%solve(1.0e-3_dp, t, y, yd), 'max order limit: solve')
      end do

      ! correct_initial: sizes of y and ydot
      cfg%linear_solver = DENSE
      cfg%max_order = 5
      cfg%initial_conditions = DASKR_IC_Y
      call expect(init(s, cb, 3, cfg), 0, 0, 'ic sizes: initialize')
      call expect(s%start(0.0_dp, [1.0_dp, 0.0_dp, 0.0_dp], ydot_ref), &
                  0, 0, 'ic sizes: start')
      call ill(s%correct_initial(1.0_dp, y=y2s), DASKR_ILLEGAL_SIZE, 'ic: y small')
      call ill(s%correct_initial(1.0_dp, y=y4), &
               DASKR_ILLEGAL_SIZE, 'ic: y large')
      call ill(s%correct_initial(1.0_dp, ydot=yd2s), DASKR_ILLEGAL_SIZE, &
               'ic: ydot small')
      call ill(s%correct_initial(1.0_dp, ydot=yd4), &
               DASKR_ILLEGAL_SIZE, 'ic: ydot large')
      call ill(s%correct_initial(1.0_dp, y=y3, ydot=yd2s), DASKR_ILLEGAL_SIZE, &
               'ic: y right, ydot small')
      call ill(s%correct_initial(1.0_dp, y=y2s, ydot=yd3), DASKR_ILLEGAL_SIZE, &
               'ic: y small, ydot right')
      ! nothing was computed: a call with the right sizes is a first call
      call expect(s%correct_initial(1.0_dp, y=y3, ydot=yd3), &
                  DASKR_INITIAL_CONDITIONS, 0, 'ic: right sizes')
      call expect(s%correct_initial(1.0_dp, y=y3), DASKR_INITIAL_CONDITIONS, 0, &
                  'ic: only y')
      call expect(s%correct_initial(1.0_dp, ydot=yd3), DASKR_INITIAL_CONDITIONS, 0, &
                  'ic: only ydot')
   end subroutine test_max_order_and_ic_sizes

   impure subroutine test_raise_max_order()
   !! `set_max_order` raises the order after steps at the maximum. The solution is smooth
   !! and the step size constant, so that the estimate for order 2 is much smaller than
   !! that for order 1: the next step has to choose order 2. The estimate needs the
   !! correction of the previous step, which DASKR does not save at the maximum order.
      type(daskr_solver) :: s
      type(options_t) :: cfg
      type(procedures_t) :: cb
      type(ctx_t), target :: ctx
      type(daskr_statistics) :: stats
      real(dp) :: t, y(3), yd(3)
      integer :: i, linsol
      integer, parameter :: solvers(2) = [DENSE, KRYLOV]

      ctx%id = 1
      cb%res => new_res
      cb%data = c_loc(ctx)
      cfg%rtol = [1.0e-6_dp]
      cfg%atol = [1.0e-8_dp]
      cfg%hmax = 1.0e-3_dp
      cfg%h0 = 1.0e-3_dp
      cfg%max_steps = 10000
      do linsol = 1, 2
         cfg%linear_solver = solvers(linsol)
         call expect(init(s, cb, 3, cfg), 0, 0, 'raise max order: initialize')
         ! consistent values after the fast transient
         call expect(s%start(0.0_dp, [1.0_dp, 0.0_dp, 0.0_dp], ydot_ref), &
                     0, 0, 'raise max order: start')
         call need_ok(s%solve(1.0_dp, t, y, yd), 'raise max order: solve')
         call expect(s%start(t, y, yd), 0, 0, 'raise max order: start again')
         call expect(s%set_max_order(1), 0, 0, 'raise max order: 1')
         do i = 1, 20
            call need_ok(s%step(2.0_dp, t, y, yd), 'raise max order: step')
         end do
         stats = s%statistics()
         if (stats%order_next /= 1) call fail('raise max order: order before')
         call expect(s%set_max_order(5), 0, 0, 'raise max order: 5')
         call need_ok(s%step(2.0_dp, t, y, yd), 'raise max order: step after')
         stats = s%statistics()
         if (stats%order_next /= 2) call fail('raise max order: order not raised')
      end do
   end subroutine test_raise_max_order

   impure subroutine test_start_resets()
   !! `start` resets `jroot` and the memory of a calculation of the initial values; a
   !! second `correct_initial` computes the initial values again.
      type(daskr_solver) :: s, f
      type(options_t) :: cfg
      type(procedures_t) :: cb
      type(ctx_t), target :: ctx
      real(dp) :: t, y(3), yd(3), t2, y2(3), yd2(3), t2d, y2d(2), yd2d(2)
      integer :: roots(1)
      type(daskr_statistics) :: a, b
      integer :: nre_first

      ctx%id = 1
      cb%res => new_res
      cb%roots => new_roots
      cb%data = c_loc(ctx)
      cfg%rtol = [1.0e-6_dp]
      cfg%atol = [1.0e-9_dp]

      ! jroot: a root of y(1) - 0.98 at about t = 0.5
      call expect(init(s, cb, 3, cfg, nroots=1), 0, 0, 'jroot: initialize')
      call expect(s%start(0.0_dp, [1.0_dp, 0.0_dp, 0.0_dp], ydot_ref), &
                  0, 0, 'jroot: start')
      roots = -7
      call expect(s%solve(2.0_dp, t, y, yd, roots=roots), DASKR_ROOT_FOUND, 0, &
                  'jroot: root')
      if (roots(1) == 0) call fail('jroot: root not flagged')
      call expect(s%start(0.0_dp, [1.0_dp, 0.0_dp, 0.0_dp], ydot_ref), &
                  0, 0, 'jroot: start again')
      roots = -7
      call expect(s%solve(0.1_dp, t, y, yd, roots=roots), DASKR_TOUT_REACHED, 0, &
                  'jroot: tout before the root')
      if (roots(1) /= 0) call fail('jroot: not reset by start')
      ! A call that fails before the root check returns the `jroot` of the object: the
      ! root of a previous integration must not appear (problems 4 and 5 have 2 equations)
      ctx%id = 4
      cfg%initial_conditions = DASKR_IC_ALGEBRAIC
      cfg%algebraic = [.false., .true.]
      call expect(init(s, cb, 2, cfg, nroots=1), 0, 0, 'jroot ic: initialize')
      call expect(s%start(0.0_dp, [1.0_dp, 2.0_dp], [1.0_dp, 0.0_dp]), 0, 0, &
                  'jroot ic: start')
      call expect(s%solve(3.0_dp, t2d, y2d, yd2d, roots=roots), DASKR_ROOT_FOUND, 0, &
                  'jroot ic: root')
      if (roots(1) == 0) call fail('jroot ic: root not flagged')
      ctx%id = 5
      call expect(s%start(0.0_dp, [1.0_dp, 1.0_dp], [-1.0_dp, 0.0_dp]), 0, 0, &
                  'jroot ic: start 2')
      roots = -7
      call expect(s%solve(1.0_dp, t2d, y2d, yd2d, roots=roots), &
                  DASKR_INITIAL_CONDITIONS_FAILED, 0, 'jroot ic: failure')
      if (roots(1) /= 0) call fail('jroot ic: root of the previous integration')
      ctx%id = 1
      cfg%initial_conditions = DASKR_IC_NONE
      deallocate (cfg%algebraic)

      ! ic_done: the first call after `start` computes the initial values again
      cfg%initial_conditions = DASKR_IC_ALGEBRAIC
      cfg%algebraic = [.false., .false., .true.]
      call expect(init(s, cb, 3, cfg), 0, 0, 'ic_done: initialize')
      call expect(s%start(0.0_dp, [1.0_dp, 0.0_dp, 0.0_dp], ydot_ref), &
                  0, 0, 'ic_done: start')
      call expect(s%correct_initial(1.0_dp), DASKR_INITIAL_CONDITIONS, 0, &
                  'ic_done: correct_initial')
      ! inconsistent: y(3) is wrong
      call expect(s%start(0.0_dp, [1.0_dp, 0.0_dp, 0.5_dp], ydot_ref), &
                  0, 0, 'ic_done: start inconsistent')
      call need_ok(s%solve(1.0_dp, t, y, yd), 'ic_done: solve')
      a = s%statistics()
      ! the same, with a solver that never computed anything before
      call expect(init(f, cb, 3, cfg), 0, 0, 'ic_done: initialize fresh')
      call expect(f%start(0.0_dp, [1.0_dp, 0.0_dp, 0.5_dp], ydot_ref), &
                  0, 0, 'ic_done: start fresh')
      call need_ok(f%solve(1.0_dp, t2, y2, yd2), 'ic_done: solve fresh')
      b = f%statistics()
      if (t /= t2 .or. any(y /= y2) .or. any(yd /= yd2)) &
         call fail('ic_done: result differs from a fresh solver')
      if (a%nst /= b%nst .or. a%nre /= b%nre .or. a%nni /= b%nni) &
         call fail('ic_done: counters differ from a fresh solver')
      if (abs(sum(y) - 1.0_dp) > 1.0e-6_dp) call fail('ic_done: y(3) not corrected')

      ! A second correct_initial computes them again
      call expect(s%start(0.0_dp, [1.0_dp, 0.0_dp, 0.5_dp], ydot_ref), &
                  0, 0, 'twice: start')
      call expect(s%correct_initial(1.0_dp, y=y, ydot=yd), DASKR_INITIAL_CONDITIONS, 0, &
                  'twice: first')
      a = s%statistics()
      nre_first = int(a%nre)
      if (nre_first < 2 .or. a%nst /= 0) call fail('twice: counters of the first')
      if (abs(sum(y) - 1.0_dp) > 1.0e-6_dp) call fail('twice: y(3) not corrected')
      call expect(s%correct_initial(1.0_dp, y=y2, ydot=yd2), &
                  DASKR_INITIAL_CONDITIONS, 0, 'twice: second')
      b = s%statistics()
      if (b%nre < 1 .or. b%nst /= 0) call fail('twice: second did not compute')
      if (any(abs(y2 - y) > 1.0e-6_dp)) call fail('twice: second changed y')
      ! and the next solve does not compute them a third time
      call need_ok(s%solve(1.0_dp, t, y, yd), 'twice: solve')
   end subroutine test_start_resets

   impure subroutine test_status_messages()
   !! Texts and values of the codes of `daskr_status`.
      type(daskr_status) :: st
      integer, parameter :: codes(19) = [0, 1, 2, 3, 4, 5, -1, -2, -3, -5, -6, -7, -8, &
                                         -9, -10, -11, -12, -13, -14]
      character(len=DASKR_MESSAGE_LEN) :: msgs(size(codes) + 1)
      integer :: i, j

      call text_is(daskr_status(DASKR_SUCCESS, 0), 'success', 'message: success')
      call text_is(daskr_status(DASKR_STEP_TAKEN, 0), 'a step was taken', 'message: step')
      call text_is(daskr_status(DASKR_TSTOP_REACHED, 0), 'tstop was reached', &
                   'message: tstop')
      call text_is(daskr_status(DASKR_TOUT_REACHED, 0), 'tout was reached', &
                   'message: tout')
      call text_is(daskr_status(DASKR_ROOT_FOUND, 0), 'a root was found', 'message: root')
      call text_is(daskr_status(DASKR_PSOLVE_FAILED, 0), 'the linear solver or the preconditioner returned ierr < 0', &
                   'message: psolve')
      call text_is(daskr_status(DASKR_ILLEGAL_INPUT, DASKR_ILLEGAL_HMAX), &
                   'illegal input: hmax is negative or a NaN', 'message: hmax')
      call text_is(daskr_status(DASKR_ILLEGAL_INPUT, DASKR_ILLEGAL_NEQ), &
                   'illegal input: neq <= 0', 'message: neq')
      call text_is(daskr_status(DASKR_ILLEGAL_INPUT, DASKR_ILLEGAL_IC_AFTER_STEP), &
                   'illegal input: the initial conditions can only be corrected '// &
                   'before the first step', 'message: ic after step')
      call text_is(daskr_status(DASKR_ILLEGAL_INPUT, 99), &
                   'illegal input: unknown reason', 'message: unknown reason')
      call text_is(daskr_status(99, 0), 'unknown status code', 'message: unknown code')
      ! every code has a text of its own
      do i = 1, size(codes)
         st = daskr_status(codes(i), 0)
         msgs(i) = st%message()
         if (index(msgs(i), 'unknown') > 0 .or. len_trim(msgs(i)) == 0) &
            call fail('message: no text for a code')
         do j = 1, i - 1
            if (msgs(i) == msgs(j)) call fail('message: equal texts of two codes')
         end do
      end do
      st = daskr_status(DASKR_ILLEGAL_INPUT, 1)
      msgs(size(codes) + 1) = st%message()
      do j = 1, size(codes)
         if (msgs(size(codes) + 1) == msgs(j)) call fail('message: illegal as another')
      end do
      ! the values of DASKR (`idid`, and the numbers of the messages of `iwork(31)`)
      call same_value(DASKR_STEP_TAKEN, 1, 'DASKR_STEP_TAKEN')
      call same_value(DASKR_TSTOP_REACHED, 2, 'DASKR_TSTOP_REACHED')
      call same_value(DASKR_TOUT_REACHED, 3, 'DASKR_TOUT_REACHED')
      call same_value(DASKR_INITIAL_CONDITIONS, 4, 'DASKR_INITIAL_CONDITIONS')
      call same_value(DASKR_ROOT_FOUND, 5, 'DASKR_ROOT_FOUND')
      call same_value(DASKR_TOO_MANY_STEPS, -1, 'DASKR_TOO_MANY_STEPS')
      call same_value(DASKR_TOO_MUCH_ACCURACY, -2, 'DASKR_TOO_MUCH_ACCURACY')
      call same_value(DASKR_ZERO_WEIGHT, -3, 'DASKR_ZERO_WEIGHT')
      call same_value(DASKR_PRECONDITIONER_FAILED, -5, 'DASKR_PRECONDITIONER_FAILED')
      call same_value(DASKR_ERROR_TEST_FAILED, -6, 'DASKR_ERROR_TEST_FAILED')
      call same_value(DASKR_CONVERGENCE_FAILED, -7, 'DASKR_CONVERGENCE_FAILED')
      call same_value(DASKR_SINGULAR_MATRIX, -8, 'DASKR_SINGULAR_MATRIX')
      call same_value(DASKR_CONVERGENCE_AND_ERROR_TEST_FAILED, -9, 'DASKR_CONV_ERR')
      call same_value(DASKR_CALLBACK_RECOVERABLE, -10, 'DASKR_CALLBACK_RECOVERABLE')
      call same_value(DASKR_CALLBACK_STOP, -11, 'DASKR_CALLBACK_STOP')
      call same_value(DASKR_INITIAL_CONDITIONS_FAILED, -12, 'DASKR_IC_FAILED')
      call same_value(DASKR_PSOLVE_FAILED, -13, 'DASKR_PSOLVE_FAILED')
      call same_value(DASKR_KRYLOV_FAILED, -14, 'DASKR_KRYLOV_FAILED')
      call same_value(DASKR_ILLEGAL_INPUT, -33, 'DASKR_ILLEGAL_INPUT')
      call same_value(DASKR_OUT_OF_MEMORY, -20, 'DASKR_OUT_OF_MEMORY')
      call text_is(daskr_status(DASKR_OUT_OF_MEMORY, 0), 'out of memory: an array of '// &
                   'the solver could not be allocated', 'message: out of memory')
      call check_ok(daskr_status(DASKR_OUT_OF_MEMORY, 0), .false., 'ok: out of memory')
      call same_value(DASKR_ILLEGAL_KRYLOV_TOLERANCE, 23, &
                      'DASKR_ILLEGAL_KRYLOV_TOLERANCE')
      call same_value(DASKR_ILLEGAL_KRYLOV_MAX_RESTARTS, 22, &
                      'DASKR_ILLEGAL_KRYLOV_MAX_RESTARTS')
      call same_value(DASKR_ILLEGAL_KRYLOV_ORTHOGONALIZATION, 21, &
                      'DASKR_ILLEGAL_KRYLOV_ORTHOGONALIZATION')
      call same_value(DASKR_ILLEGAL_KRYLOV_MAX_DIMENSION, 20, &
                      'DASKR_ILLEGAL_KRYLOV_MAX_DIMENSION')
      call same_value(DASKR_ILLEGAL_ALGEBRAIC, 24, 'DASKR_ILLEGAL_ALGEBRAIC')
      call same_value(DASKR_ILLEGAL_IC_CONTROLS, 25, 'DASKR_ILLEGAL_IC_CONTROLS')
      call same_value(DASKR_ILLEGAL_CONSTRAINTS, 26, 'DASKR_ILLEGAL_CONSTRAINTS')
      call same_value(DASKR_ILLEGAL_Y_CONSTRAINTS, 27, 'DASKR_ILLEGAL_Y_CONSTRAINTS')
      call same_value(DASKR_ILLEGAL_NROOTS, 30, 'DASKR_ILLEGAL_NROOTS')
      call same_value(DASKR_ILLEGAL_ROOTS_TOO_CLOSE, 31, 'DASKR_ILLEGAL_ROOTS_TOO_CLOSE')
      call same_value(DASKR_ILLEGAL_HMAX, 10, 'DASKR_ILLEGAL_HMAX')
      call same_value(DASKR_ILLEGAL_H0, 12, 'DASKR_ILLEGAL_H0')
      call same_value(DASKR_ILLEGAL_IC_AFTER_STEP, 45, 'DASKR_ILLEGAL_IC_AFTER_STEP')
      call same_value(DASKR_ILLEGAL_NOT_INITIALIZED, 40, 'DASKR_ILLEGAL_NOT_INITIALIZED')
      call same_value(DASKR_ILLEGAL_NOT_STARTED, 41, 'DASKR_ILLEGAL_NOT_STARTED')
      call same_value(DASKR_ILLEGAL_CALLBACK, 42, 'DASKR_ILLEGAL_CALLBACK')
      call same_value(DASKR_ILLEGAL_SIZE, 43, 'DASKR_ILLEGAL_SIZE')
      call same_value(DASKR_ILLEGAL_OPTION, 44, 'DASKR_ILLEGAL_OPTION')
      call same_value(DASKR_ILLEGAL_ORDER_CHANGE, 54, 'DASKR_ILLEGAL_ORDER_CHANGE')
      call text_is(daskr_status(DASKR_ILLEGAL_INPUT, DASKR_ILLEGAL_ORDER_CHANGE), &
                   'illegal input: the maximum order is below the order in use, or '// &
                   'above that of initialize', &
                   'message: order change')
      call text_is(daskr_status(DASKR_ILLEGAL_INPUT, DASKR_ILLEGAL_TSTOP_BEHIND_T), &
                   'illegal input: tstop is behind the point that the solver has '// &
                   'reached (tn, which can be after t)', 'message: tstop')

      ! ok(): success if the code is not negative
      call check_ok(daskr_status(DASKR_SUCCESS, 0), .true., 'ok: success')
      call check_ok(daskr_status(DASKR_TOUT_REACHED, 0), .true., 'ok: tout')
      call check_ok(daskr_status(DASKR_TOO_MANY_STEPS, 0), .false., 'ok: -1')
      call check_ok(daskr_status(DASKR_ILLEGAL_INPUT, 2), .false., 'ok: illegal')
   end subroutine test_status_messages

   impure subroutine text_is(status, expected, name)
      type(daskr_status), intent(in) :: status
      character(len=*), intent(in) :: expected, name
      if (trim(status%message()) /= expected) then
         call fail(name//': text')
         print '(2a)', '   got: ', trim(status%message())
      end if
   end subroutine text_is

   impure subroutine same_value(actual, expected, name)
      integer, intent(in) :: actual, expected
      character(len=*), intent(in) :: name
      if (actual /= expected) then
         call fail(name//': value')
         print '(a,2i5)', '   got, expected', actual, expected
      end if
   end subroutine same_value

   impure subroutine check_ok(status, expected, name)
      type(daskr_status), intent(in) :: status
      logical, intent(in) :: expected
      character(len=*), intent(in) :: name
      if (status%ok() .neqv. expected) call fail(name)
   end subroutine check_ok

   ! ---------------------------------------------------------------------------------
   ! Two solvers, interleaved
   ! ---------------------------------------------------------------------------------

   impure subroutine test_interleaved()
      type(daskr_solver) :: sa, sb, ra, rb
      type(options_t) :: ca, cb2
      type(procedures_t) :: cba, cbb
      type(ctx_t), target :: xa, xb, ya, yb
      type(daskr_status) :: st
      real(dp) :: ta, tb, ya1(3), yda(3), yb1(2), ydb(2), tout
      real(dp) :: ra_t(6), rb_t(6), ra_y(3, 6), rb_y(2, 6), ra_yd(3, 6), rb_yd(2, 6)
      real(dp) :: ta2, tb2, y2a(3), y2b(2), yd2a(3), yd2b(2)
      type(daskr_statistics) :: s1, s2, s3
      integer :: i, rootsb(2)
      real(dp), parameter :: toa(6) = [0.4_dp, 4.0_dp, 40.0_dp, 400.0_dp, 4000.0_dp, &
                                       4.0e4_dp]
      real(dp), parameter :: tob(6) = [0.5_dp, 1.0_dp, 2.0_dp, 4.0_dp, 8.0_dp, 16.0_dp]

      xa%id = 1
      xb%id = 2
      ya%id = 1
      yb%id = 2
      ca%rtol = [1.0e-6_dp]
      ca%atol = [1.0e-9_dp]
      cb2%rtol = [1.0e-6_dp]
      cb2%atol = [1.0e-8_dp]
      cb2%linear_solver = KRYLOV
      cba%res => new_res
      cba%data = c_loc(xa)
      cbb%res => new_res
      cbb%roots => new_roots
      cbb%data = c_loc(xb)

      ! Interleaved: solver a (Robertson, dense) and b (Van der Pol, Krylov, roots)
      call need_ok_code(init(sa, cba, 3, ca), 'a')
      call need_ok_code(init(sb, cbb, 2, cb2, nroots=2), 'b')
      call need_ok_code(sa%start(0.0_dp, [1.0_dp, 0.0_dp, 0.0_dp], &
                                 [-0.04_dp, 0.04_dp, 0.0_dp]), 'a start')
      call need_ok_code(sb%start(0.0_dp, [2.0_dp, 0.0_dp], [0.0_dp, -200.0_dp]), &
                        'b start')
      do i = 1, 6
         st = sa%solve(toa(i), ta, ya1, yda)
         call need_ok(st, 'interleaved a')
         ra_t(i) = ta
         ra_y(:, i) = ya1
         ra_yd(:, i) = yda
         st = sb%solve(tob(i), tb, yb1, ydb, roots=rootsb)
         call need_ok(st, 'interleaved b')
         rb_t(i) = tb
         rb_y(:, i) = yb1
         rb_yd(:, i) = ydb
      end do
      s1 = sa%statistics()
      s2 = sb%statistics()

      ! Alone
      call need_ok_code(init(ra, cba, 3, ca), 'ra')
      call need_ok_code(ra%start(0.0_dp, [1.0_dp, 0.0_dp, 0.0_dp], &
                                 [-0.04_dp, 0.04_dp, 0.0_dp]), 'ra start')
      do i = 1, 6
         st = ra%solve(toa(i), ta2, y2a, yd2a)
         if (ta2 /= ra_t(i) .or. any(y2a /= ra_y(:, i)) .or. any(yd2a /= ra_yd(:, i))) &
            call fail('interleaved: a differs from a alone')
      end do
      s3 = ra%statistics()
      if (s3%nst /= s1%nst .or. s3%nre /= s1%nre) &
         call fail('interleaved: counters of a')
      call need_ok_code(init(rb, cbb, 2, cb2, nroots=2), 'rb')
      call need_ok_code(rb%start(0.0_dp, [2.0_dp, 0.0_dp], [0.0_dp, -200.0_dp]), &
                        'rb start')
      do i = 1, 6
         tout = tob(i)
         st = rb%solve(tout, tb2, y2b, yd2b, roots=rootsb)
         if (tb2 /= rb_t(i) .or. any(y2b /= rb_y(:, i)) .or. any(yd2b /= rb_yd(:, i))) &
            call fail('interleaved: b differs from b alone')
      end do
      s3 = rb%statistics()
      if (s3%nst /= s2%nst .or. s3%nre /= s2%nre &
          .or. s3%nrte /= s2%nrte) call fail('interleaved: counters of b')
   end subroutine test_interleaved

   impure subroutine test_out_of_memory()
   !! Out of memory is a status. Sizes that cannot be allocated, because an array would
   !! have more than `huge(0)` elements (a dense matrix of `neq >= 46341`, ...): the same
   !! code as an allocation that fails, but reproducible, with the small arrays that are
   !! allocated before. After the failure the solver is not initialized, and a correct
   !! sequence works and gives what a new solver gives. (The allocation failures of the
   !! operating system are tested in `c/test/test_memory.c`.)
      type(daskr_solver) :: s, f
      type(options_t) :: cfg
      type(procedures_t) :: cb
      type(ctx_t), target :: ctx
      type(banded_preconditioner) :: bp
      type(ilu_preconditioner) :: ip
      type(rbd_preconditioner) :: rd
      type(rbg_preconditioner) :: rg
      real(dp) :: t, y(3), yd(3), t2, y2(3), yd2(3)
      real(dp), allocatable :: rt(:), at(:)
      type(daskr_status) :: st
      integer :: ierr

      ctx%id = 1
      cb%res => new_res
      cb%data = c_loc(ctx)
      cfg%rtol = [1.0e-6_dp]
      cfg%atol = [1.0e-9_dp]

      ! The result of a solver that never failed
      call expect(init(f, cb, 3, cfg), 0, 0, 'oom: initialize fresh')
      call expect(f%start(0.0_dp, [1.0_dp, 0.0_dp, 0.0_dp], ydot_ref), 0, 0, &
                  'oom: start fresh')
      call need_ok(f%solve(4.0_dp, t2, y2, yd2), 'oom: solve fresh')

      ! Dense: neq**2 > huge(0)
      call expect(init(s, cb, 46341, cfg), DASKR_OUT_OF_MEMORY, 0, 'oom: dense')
      call ill(s%start(0.0_dp, [1.0_dp, 0.0_dp, 0.0_dp], ydot_ref), &
               DASKR_ILLEGAL_NOT_INITIALIZED, 'oom: start after dense')
      call oom_then_normal(s, cb, cfg, 'oom: after dense', t2, y2, yd2)

      ! Banded: (2*ml + mu + 1)*neq > huge(0)
      cfg%linear_solver = BANDED
      cfg%ml = 39999
      cfg%mu = 39999
      call expect(init(s, cb, 40000, cfg), DASKR_OUT_OF_MEMORY, 0, 'oom: banded')
      call ill(s%start(0.0_dp, [1.0_dp, 0.0_dp, 0.0_dp], ydot_ref), &
               DASKR_ILLEGAL_NOT_INITIALIZED, 'oom: start after banded')
      call oom_then_normal(s, cb, cfg, 'oom: after banded', t2, y2, yd2)

      ! Krylov: neq*(maxl + 1) > huge(0)
      cfg%linear_solver = KRYLOV
      cfg%max_dimension = 50000
      call expect(init(s, cb, 50000, cfg), DASKR_OUT_OF_MEMORY, 0, 'oom: krylov')
      call ill(s%start(0.0_dp, [1.0_dp, 0.0_dp, 0.0_dp], ydot_ref), &
               DASKR_ILLEGAL_NOT_INITIALIZED, 'oom: start after krylov')
      call oom_then_normal(s, cb, cfg, 'oom: after krylov', t2, y2, yd2)

      ! A failed initialization of an initialized solver leaves it not initialized
      cfg%linear_solver = DENSE
      cfg%max_dimension = 0
      call expect(init(s, cb, 3, cfg), 0, 0, 'oom: initialize')
      call expect(s%start(0.0_dp, [1.0_dp, 0.0_dp, 0.0_dp], ydot_ref), 0, 0, &
                  'oom: start')
      call expect(init(s, cb, 46341, cfg), DASKR_OUT_OF_MEMORY, 0, 'oom: again')
      call ill(s%solve(1.0_dp, t, y, yd), DASKR_ILLEGAL_NOT_INITIALIZED, 'oom: solve')
      call ill(s%step(1.0_dp, t, y, yd), DASKR_ILLEGAL_NOT_INITIALIZED, 'oom: step')
      call ill(s%correct_initial(1.0_dp), DASKR_ILLEGAL_NOT_INITIALIZED, 'oom: correct')
      call ill(s%set_max_step(1.0_dp), DASKR_ILLEGAL_NOT_INITIALIZED, 'oom: set_max_step')
      call oom_then_normal(s, cb, cfg, 'oom: after again', t2, y2, yd2)
      call s%tolerances(rt, at, st)
      call expect(st, DASKR_SUCCESS, 0, 'oom: tolerances')
      if (size(rt) /= 1 .or. size(at) /= 1) call fail('oom: tolerances size')

      ! The preconditioners
      bp = banded_preconditioner(39999, 39999)
      call bp%initialize(40000, ierr)
      call same_value(ierr, 1, 'oom: banded preconditioner')
      bp = banded_preconditioner(1, 1)
      call bp%initialize(10, ierr)
      call same_value(ierr, 0, 'oom: banded preconditioner again')
      ip = ilu_preconditioner(ilu_options(ml=1, mu=1, lenpfac=715827883, lenplufac=2, &
                                          lfil=1))
      call same_value(ip%check(3), 0, 'oom: ilu lenpfac is legal')
      call ip%initialize(3, ierr)
      call same_value(ierr, 1, 'oom: ilu lenpfac')
      ip%options = ilu_options(ml=1, mu=1, lenpfac=2, lenplufac=715827882, lfil=1)
      call ip%initialize(3, ierr)
      call same_value(ierr, 1, 'oom: ilu lenplufac')
      ip%options%lenpfac = 0
      call ip%initialize(3, ierr)
      call same_value(ierr, -1, 'oom: ilu illegal option first')
      ip%options = ilu_options(ml=1, mu=1, lenpfac=4, lenplufac=4, lfil=1)
      call ip%initialize(3, ierr)
      call same_value(ierr, 0, 'oom: ilu again')
      rd = rbd_preconditioner(1, 1, 50000, 1, rblock)
      call rd%initialize(50000, ierr)
      call same_value(ierr, 1, 'oom: rbd')
      rd = rbd_preconditioner(2, 2, 2, 1, rblock)
      call rd%initialize(8, ierr)
      call same_value(ierr, 0, 'oom: rbd again')
      rg = rbg_preconditioner(1, 1, 50000, 1, 1, 1, rblock)
      call rg%initialize(50000, ierr)
      call same_value(ierr, 1, 'oom: rbg')
      rg = rbg_preconditioner(2, 2, 2, 1, 1, 1, rblock)
      call rg%initialize(8, ierr)
      call same_value(ierr, 0, 'oom: rbg again')

   end subroutine test_out_of_memory

   impure subroutine rblock(t, jx, jy, uxy, rxy, data)
   !! Never called.
      real(dp), intent(in) :: t
      integer, intent(in) :: jx, jy
      real(dp), intent(in) :: uxy(*)
      real(dp), intent(out) :: rxy(*)
      type(c_ptr), value :: data
      rxy(1) = uxy(1)
   end subroutine rblock

   impure subroutine oom_then_normal(s, cb, cfg, name, t2, y2, yd2)
   !! The same solver, with a normal size: it works, and gives the result of a new one.
      type(daskr_solver), intent(inout) :: s
      type(procedures_t), intent(in) :: cb
      type(options_t), intent(inout) :: cfg
      character(len=*), intent(in) :: name
      real(dp), intent(in) :: t2, y2(3), yd2(3)
      real(dp) :: t, y(3), yd(3)

      cfg%linear_solver = DENSE
      cfg%max_dimension = 0
      cfg%ml = 0
      cfg%mu = 0
      call expect(init(s, cb, 3, cfg), 0, 0, name//': initialize')
      call expect(s%start(0.0_dp, [1.0_dp, 0.0_dp, 0.0_dp], ydot_ref), 0, 0, &
                  name//': start')
      call need_ok(s%solve(4.0_dp, t, y, yd), name//': solve')
      if (t /= t2 .or. any(y /= y2) .or. any(yd /= yd2)) &
         call fail(name//': result differs from a new solver')
   end subroutine oom_then_normal

   impure subroutine need_ok_code(status, name)
   !! `initialize` and `start` return the code 0.
      type(daskr_status), intent(in) :: status
      character(len=*), intent(in) :: name
      if (status%code /= 0) call fail(name//': status /= 0')
   end subroutine need_ok_code

end program test_api
