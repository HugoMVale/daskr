module daskr_state
!! The state and the options of an integration, and the logic of the solver that works on
!! them: preparation of the first call and of the continuations, the loop of the steps,
!! the tests of the roots and of the stop conditions. [[daskr_solver]] holds a
!! [[solver_state]]. The comments name the arguments of DASKR (`info`, `iwork`,
!! `rwork`) that correspond to the options and the state.

   use daskr_kinds, only: dp, zero, one
   use iso_fortran_env, only: int64
   use daskr_problem, only: dae_problem
   use daskr_stats, only: daskr_statistics
   use daskr_status_codes, only: idid_initial_conditions, idid_root_found, &
      idid_res_ierr_fatal, idid_step_taken, idid_too_many_steps, &
      idid_too_much_accuracy, idid_tout_reached, idid_roots_failed, idid_tstop_reached, &
      idid_zero_weight, illegal_h0, illegal_ic_controls, illegal_roots_too_close, &
      illegal_tout_behind_t, illegal_tout_equal_t, illegal_tout_too_close, &
      illegal_tstop_behind_t, illegal_tstop_behind_tout, illegal_weight
   use daskr_norms, only: error_weights, weighted_rms_norm, invert_weights
   use daskr_bdf, only: bdf_init, bdf_state, bdf_interpolate, bdf_step
   use daskr_nonlinear, only: newton_init, newton_state
   use daskr_linear_solver, only: linear_solver
   use daskr_initial, only: ic_solve
   use daskr_roots, only: root_check, root_init, root_state
   implicit none
   private

   public :: solver_options, solver_state, solver_state_init, release_state, &
      copy_options
   public :: phi_columns, ic_defaults, default_stptol

   type :: solver_options
   !! Options of an integration; [[daskr_solver]] makes them from [[daskr_config]] and
   !! from the arguments of each call.
      integer :: tolerance_kind = 0
         !! `info(2)`: `0` scalar tolerances, `1` vectors. Kept as the integer, because
         !! DASKR tests it in two ways: the weights use vectors if it is not `0`, the test
         !! for too much accuracy only if it is `1`.
      logical :: intermediate_output = .false.
         !! Return after each step (`info(3) /= 0`).
      logical :: use_tstop = .false.
         !! The integration must not pass `tstop` (`info(4) /= 0`).
      real(dp) :: tstop = zero
         !! Value of the independent variable that the integration must not pass
         !! (`rwork(1)`).
      logical :: use_hmax = .false.
         !! The step size is bounded by `hmax` (`info(7)`).
      real(dp) :: hmax = zero
         !! Maximum absolute step size (`rwork(2)`).
      logical :: h0_given = .false.
         !! The initial step size `h0` is given (`info(8)`).
      real(dp) :: h0 = zero
         !! Initial step size (`rwork(3)` at the first call).
      integer :: max_order = 5
         !! Maximum order of the method (`iwork(3)`).
      integer :: nonneg = 0
         !! `1` if the solution must be non-negative (`info(10) = 2` or `3`).
      integer :: icnflg = 0
         !! `1` if constraints are checked in the initial condition calculation
         !! (`info(10) = 1` or `3`).
      integer, allocatable :: icnstr(:)
         !! Types of the constraints of the variables, if `icnflg = 1` (`iwork(41:)`).
      integer :: ic_mode = 0
         !! Initial condition calculation: `0` none, `1` compute `y` of the algebraic
         !! variables and `ydot` of the differential ones, `2` compute `y` (`info(11)`).
      integer, allocatable :: id(:)
         !! `1` for a differential variable and `-1` for an algebraic one, used if
         !! `ic_mode = 1` or the algebraic variables are excluded from the error test.
      logical :: all_differential = .false.
         !! `id` is given and has no algebraic variable (index 0).
      logical :: stop_after_ic = .false.
         !! Return after the initial condition calculation (`info(14)`).
      logical :: exclude_algebraic = .false.
         !! Exclude the algebraic variables from the error test (`info(16)`).
      logical :: ic_controls_given = .false.
         !! The controls of the initial condition calculation are given (`info(17)`).
      integer :: mxnit = 5
         !! Maximum number of Newton iterations per Jacobian evaluation in the initial
         !! condition calculation (`iwork(32)`).
      integer :: mxnj = 6
         !! Maximum number of Jacobian evaluations in the initial condition calculation
         !! (`iwork(33)`).
      integer :: mxnh = 5
         !! Maximum number of values of the artificial step size in the initial condition
         !! calculation (`iwork(34)`).
      logical :: lsoff = .false.
         !! Turn off the line search in the initial condition calculation (`iwork(35)`).
      real(dp) :: epin = 0.01_dp
         !! Convergence test factor of the Newton iteration in the initial condition
         !! calculation (`rwork(15)`).
      real(dp) :: stptol = zero
         !! Tolerance of the step in the initial condition calculation (`rwork(14)`).
      logical :: iterative = .false.
         !! The linear solver is an iterative method (`info(12)`).
      real(dp) :: epli = zero
         !! Convergence test constant of the iterative linear solver (`rwork(10)`).
      integer :: max_steps = 500
         !! Maximum number of steps in one call (500 in DASKR).
   end type solver_options

   type :: solver_state
   !! Everything that an integration keeps between the calls of the solver.
      integer :: neq = 0
         !! Problem size.
      integer :: nrt = 0
         !! Number of root functions.
      type(solver_options) :: config
         !! Options.
      type(daskr_statistics) :: stats
         !! Counters.
      type(bdf_state) :: bdf
         !! State of the BDF method.
      type(newton_state) :: newton
         !! State of the Newton iteration.
      type(root_state) :: roots
         !! State of the root search.
      real(dp), allocatable :: wt(:)
         !! Error weights (inverted).
      real(dp), allocatable :: vt(:)
         !! Error weights without the algebraic variables. Allocated only if they are
         !! excluded from the error test (`config%exclude_algebraic`); otherwise `wt` is
         !! used, and not a copy, because the Krylov solver changes the last bits of `wt`.
      real(dp), allocatable :: yic(:)
         !! Work array of the initial condition calculation.
      real(dp), allocatable :: ypic(:)
         !! Work array of the initial condition calculation.
      real(dp) :: tn = zero
         !! Current value of the independent variable.
      real(dp) :: h = zero
         !! Step size of the next step.
      real(dp) :: h_phi = zero
         !! Before the first step: the step size of `phi(:, 2) = h*ydot`.
      real(dp) :: uround = zero
         !! Unit roundoff.
      real(dp) :: epcon = zero
         !! Convergence test constant of the Newton iteration.
      real(dp) :: sqrtn = zero
         !! Square root of `neq`.
      real(dp) :: rsqrtn = zero
         !! Reciprocal of the square root of `neq`.
      integer(int64) :: nstl = 0
         !! Number of steps taken at the start of the current call.
      integer :: jstart = 0
         !! `0` before the first step, `1` after it, `-1` after a failure.
      logical :: root_returned = .false.
         !! The last call returned at a root.
   contains
      procedure :: run => solver_state_run
   end type solver_state

contains

   pure function phi_columns(max_order, iterative) result(ncphi)
   !! Number of columns of `phi`, which the first call fixes: the maximum order + 1, and
   !! at least 4 for the direct methods, whose initial condition calculation uses the
   !! columns 3 and 4 as work arrays.
      integer, intent(in) :: max_order
         !! Maximum order of the method.
      logical, intent(in) :: iterative
         !! The linear solver is an iterative method.
      integer :: ncphi

      if (iterative) then
         ncphi = max_order + 1
      else
         ncphi = max(max_order + 1, 4)
      end if
   end function phi_columns

   pure subroutine ic_defaults(iterative, mxnit, mxnj, mxnh, lsoff, epin)
   !! Default values of the controls of the initial condition calculation
   !! (`info(17) = 0`), except `stptol` (see [[default_stptol]]).
      logical, intent(in) :: iterative
      integer, intent(out) :: mxnit, mxnj, mxnh
      logical, intent(out) :: lsoff
      real(dp), intent(out) :: epin

      mxnit = 5
      if (iterative) mxnit = 15
      mxnj = 6
      if (iterative) mxnj = 2
      mxnh = 5
      lsoff = .false.
      epin = 0.01_dp
   end subroutine ic_defaults

   pure function default_stptol() result(stptol)
   !! Default tolerance of the step in the initial condition calculation: the unit
   !! roundoff to the power 0.6667. A procedure of its own, so that all callers get
   !! the same bits.
      real(dp) :: stptol

      stptol = epsilon(one)**0.6667_dp
   end function default_stptol

   pure subroutine solver_state_init(self, neq, nrt, ncphi, with_vt, ierr)
   !! Allocates the arrays of the state for a problem of size `neq` with `nrt` root
   !! functions and `ncphi` columns of `phi`, and sets all values to zero, except `id`,
   !! which is `1` (all variables differential).
   !! Not type-bound: a pure procedure cannot have a polymorphic `intent(out)` argument.
      type(solver_state), intent(out) :: self
         !! The state.
      integer, intent(in) :: neq
         !! Problem size.
      integer, intent(in) :: nrt
         !! Number of root functions.
      integer, intent(in) :: ncphi
         !! Number of columns of `phi`: the maximum order + 1 or more.
      logical, intent(in) :: with_vt
         !! The algebraic variables are excluded from the error test.
      integer, intent(out) :: ierr
         !! `0` success; `1` out of memory. After an error nothing is allocated.

      self%neq = neq
      self%nrt = nrt
      allocate (self%config%icnstr(neq), self%config%id(neq), stat=ierr)
      if (ierr /= 0) then
         call release_state(self)
         ierr = 1
         return
      end if
      self%config%icnstr = 0
      self%config%id = 1
      call bdf_init(self%bdf, neq, ncphi, ierr)
      if (ierr == 0) call newton_init(self%newton, neq, ierr)
      if (ierr == 0) call root_init(self%roots, nrt, ierr)
      if (ierr == 0) then
         allocate (self%wt(neq), self%yic(neq), self%ypic(neq), stat=ierr)
      end if
      if (ierr == 0 .and. with_vt) allocate (self%vt(neq), stat=ierr)
      if (ierr /= 0) then
         call release_state(self)
         ierr = 1
         return
      end if
      self%wt = zero
      self%yic = zero
      self%ypic = zero
      if (with_vt) self%vt = zero
   end subroutine solver_state_init

   pure subroutine copy_options(dst, src)
   !! `dst = src`, without allocating: the intrinsic assignment of a derived type with
   !! allocatable components allocates them again, with no `stat=` (it would stop the
   !! program, or crash, if memory ran out). The arrays `icnstr` and `id` of `dst` must be
   !! allocated, with the shape of those of `src`. `src` is not changed.
      type(solver_options), intent(inout) :: dst
      type(solver_options), intent(inout) :: src

      integer, allocatable :: src_icnstr(:), src_id(:), dst_icnstr(:), dst_id(:)

      call move_alloc(src%icnstr, src_icnstr)
      call move_alloc(src%id, src_id)
      call move_alloc(dst%icnstr, dst_icnstr)
      call move_alloc(dst%id, dst_id)
      dst = src
      call move_alloc(dst_icnstr, dst%icnstr)
      call move_alloc(dst_id, dst%id)
      dst%icnstr = src_icnstr
      dst%id = src_id
      call move_alloc(src_icnstr, src%icnstr)
      call move_alloc(src_id, src%id)
   end subroutine copy_options

   pure subroutine release_state(self)
   !! Deallocates all the arrays of the state, and resets it.
      type(solver_state), intent(out) :: self
   end subroutine release_state

   impure subroutine solver_state_run(self, problem, t, tout, y, ydot, rtol, atol, &
                                      jroot, idid, ierr, solver)
   !! Integrates from `t` towards `tout`: the first call (`jstart = 0`) or a
   !! continuation. On return, `idid` tells why it stopped, and `jstart` is `-1` after a
   !! failure. `ierr /= 0` if the input is illegal, with a code of
   !! `daskr_status_codes`; then the caller sets `idid` and `jstart`.
      class(solver_state), intent(inout) :: self
         !! The state.
      class(dae_problem), intent(inout) :: problem
         !! The problem.
      real(dp), intent(inout) :: t
         !! Independent variable; on return, the point reached.
      real(dp), intent(in) :: tout
         !! Point where the solution is wanted.
      real(dp), intent(inout) :: y(:)
         !! Solution, `neq` elements.
      real(dp), intent(inout) :: ydot(:)
         !! Derivative of the solution, `neq` elements.
      real(dp), intent(inout) :: rtol(:)
         !! Relative tolerance (one element or `neq`).
      real(dp), intent(inout) :: atol(:)
         !! Absolute tolerance (one element or `neq`).
      integer, intent(inout) :: jroot(:)
         !! Roots found, `nrt` elements.
      integer, intent(inout) :: idid
         !! Completion code.
      integer, intent(out) :: ierr
         !! Code of the illegal input, or `0`.
      type(linear_solver), intent(inout) :: solver
         !! Linear solver. Not in the state: a pure procedure cannot have an `intent(out)`
         !! argument with polymorphic components.

      call run_steps(self, solver, problem, t, tout, y, ydot, rtol, atol, jroot, idid, ierr)
   end subroutine solver_state_run

   impure subroutine run_steps(state, solver, problem, t, tout, y, ydot, rtol, atol, &
                               jroot, idid, ierr)
   !! Prepares the integration (first call or continuation) and integrates. `ierr /= 0`
   !! if the input is illegal. `solver` is the linear solver.
      type(solver_state), intent(inout) :: state
      type(linear_solver), intent(inout) :: solver
      class(dae_problem), intent(inout) :: problem
      real(dp), intent(inout) :: t
      real(dp), intent(in) :: tout
      real(dp), intent(inout) :: y(:), ydot(:)
      real(dp), intent(inout) :: rtol(:), atol(:)
      integer, intent(inout) :: jroot(:)
      integer, intent(inout) :: idid
      integer, intent(out) :: ierr

      logical :: finished
      real(dp) :: h, tn, tstop

      tstop = zero
      h = zero
      tn = zero

      ! Prepare the integration. If this is enough to return, `finished` is set.
      if (state%jstart == 0) then
         call start_first_call(state, solver, problem, t, tout, y, ydot, rtol, atol, &
                               idid, jroot, tn, h, tstop, ierr, finished)
      else
         call start_continuation(state, problem, t, tout, y, ydot, idid, jroot, tn, h, &
                                 tstop, ierr, finished)
      end if
      if (ierr /= 0) return
      if (.not. finished) then
         call integrate(state, solver, problem, t, tout, y, ydot, rtol, atol, idid, &
                        jroot, tn, h, tstop)
      end if
      state%root_returned = idid == idid_root_found

   end subroutine run_steps

   !--------------------------------------------------------------------------------------
   ! Start of the integration
   !--------------------------------------------------------------------------------------

   impure subroutine start_first_call(state, solver, problem, t, tout, y, ydot, rtol, &
                                      atol, idid, jroot, tn, h, tstop, ierr, finished)
   !! First call: sets the initial step size, the error weights and `phi`, and computes
   !! the unknown initial components of `y` and `ydot`, if requested. If it is enough
   !! to return (initial condition calculation failed, or `stop_after_ic`), it does so
   !! and sets `finished`.
      type(solver_state), intent(inout) :: state
      type(linear_solver), intent(inout) :: solver
      class(dae_problem), intent(inout) :: problem
      real(dp), intent(inout) :: t
      real(dp), intent(in) :: tout
      real(dp), intent(inout) :: y(:), ydot(:)
      real(dp), intent(inout) :: rtol(:), atol(:)
      integer, intent(inout) :: idid
      integer, intent(inout) :: jroot(:)
      real(dp), intent(out) :: tn, h, tstop
      integer, intent(out) :: ierr
      logical, intent(out) :: finished

      integer :: ier, irt
      real(dp) :: h0, hmin, tdist, uround

      ierr = 0
      finished = .false.
      tstop = zero
      h = zero
      h0 = zero
      tn = t
      idid = 1

      ! Set error weight array `wt` and altered weight array `vt`.
      call set_weights(state, rtol, atol, y, .true., ier)
      if (ier /= 0) then
         ierr = illegal_weight
         return
      end if

      ! Compute unit roundoff and `hmin`.
      uround = epsilon(one)
      state%uround = uround
      hmin = 4.0_dp*uround*max(abs(t), abs(tout))

      ! Set/check `stptol` control for the initial condition calculation.
      if (state%config%ic_mode /= 0) then
         if (.not. state%config%ic_controls_given) then
            state%config%stptol = default_stptol()
         else if (state%config%stptol <= zero) then
            ierr = illegal_ic_controls
            return
         end if
      end if

      ! Compute `epcon` and the square root of `neq` and its reciprocal, used inside the
      ! iterative solver.
      state%epcon = 0.33_dp
      state%sqrtn = sqrt(real(state%neq, dp))
      state%rsqrtn = 1.0_dp/state%sqrtn

      ! Check initial interval to see that it is long enough.
      tdist = abs(tout - t)
      if (tdist < hmin) then
         ierr = illegal_tout_too_close
         return
      end if

      call check_first_stepsize(state, t, tout, tdist, ydot, h0, tstop, ierr)
      if (ierr /= 0) return

      if (state%config%ic_mode /= 0) then

         call compute_initial_conditions(state, solver, problem, tdist, tn, y, ydot, &
                                         rtol, atol, idid, h0)
         if (idid < 0) then
            ! `h` is still zero, as in the original.
            call failure_return(state, tn, h, t)
            finished = .true.
            return
         end if

         ! If `stop_after_ic`, return now with `idid = 4`.
         if (state%config%stop_after_ic) then
            idid = idid_initial_conditions
            h = h0
            if (state%config%ic_mode == 1) state%bdf%hold = h0
            call success_return(state, tn, t, h)
            finished = .true.
            return
         end if

         ! Update the `wt` and `vt` arrays one more time, with the new `y`.
         call set_weights(state, rtol, atol, y, .true., ier)
         if (ier /= 0) then
            ! (A failure, not illegal input: `y` has changed)
            idid = idid_zero_weight
            call failure_return(state, tn, h, t)
            finished = .true.
            return
         end if

         call reset_first_stepsize(state, t, tout, tdist, ydot, h0, tstop)

      end if

      ! Load `h` and `state%h` with `h0`.
      h = h0
      state%h = h

      ! Load `y` and `h*ydot` into `phi(*,1)` and `phi(*,2)`.
      state%bdf%phi(:, 1) = y(1:state%neq)
      state%bdf%phi(:, 2) = h*ydot(1:state%neq)
      state%h_phi = h

      ! Initialize `t0`; check for a zero of `r` near the initial `t`.
      state%roots%t0 = t
      state%roots%irfnd = 0
      state%bdf%psi(1) = h
      state%bdf%psi(2) = 2.0_dp*h
      state%bdf%kold = 1
      if (state%nrt /= 0) then
         state%newton%delta = ydot(1:state%neq) ! only as a work array
         call root_check(1, problem, state%stats, state%nrt, state%neq, t, tout, y, &
                         ydot, state%bdf, state%roots, jroot, irt, state%uround)
         if (irt <= -3) then
            call roots_failed(state, irt, tn, y, ydot, h, t, idid)
            finished = .true.
         else if (irt < 0) then
            ierr = illegal_roots_too_close
         end if
         ! `root_check` changes `y` and `ydot`, but they must still be those of `t`: this call
         ! can return before a step, and after illegal input it is repeated.
         y(1:state%neq) = state%bdf%phi(:, 1)
         ydot(1:state%neq) = state%newton%delta
      end if
   end subroutine start_first_call

   pure subroutine check_first_stepsize(state, t, tout, tdist, ydot, h0, tstop, ierr)
   !! Sets the initial step size `h0`, to be used by `bdf_step` or `ic_solve`,
   !! depending on `ic_mode`, and checks it against `hmax` and `tstop`.
      type(solver_state), intent(in) :: state
      real(dp), intent(in) :: t, tout, tdist, ydot(:)
      real(dp), intent(out) :: h0
      real(dp), intent(inout) :: tstop
      integer, intent(out) :: ierr

      ierr = 0
      if (state%config%h0_given) then
         ! Check `h0`, which was input.
         h0 = state%config%h0
         if ((tout - t)*h0 < zero) then
            ierr = illegal_tout_behind_t
            return
         end if
         if (h0 == zero) then
            ierr = illegal_h0
            return
         end if
      else
         h0 = default_stepsize(state, t, tout, tdist, ydot)
      end if
      call limit_first_stepsize(t, h0)

      ! Adjust `h0` if necessary to meet the `hmax` bound.
      if (state%config%use_hmax) call apply_hmax(state%config%hmax, h0)

      ! Check against `tstop`, if applicable.
      if (state%config%use_tstop) then
         tstop = state%config%tstop
         if ((tstop - t)*h0 < zero) then
            ierr = illegal_tstop_behind_t
            return
         end if
         if ((tstop - tout)*h0 < zero) then ! (also if `tstop = t`)
            ierr = illegal_tstop_behind_tout
            return
         end if
         if ((t + h0 - tstop)*h0 > zero) h0 = tstop - t
      end if
   end subroutine check_first_stepsize

   pure subroutine reset_first_stepsize(state, t, tout, tdist, ydot, h0, tstop)
   !! Resets the initial step size to be used by `bdf_step`, after the initial condition
   !! calculation. Uses `h0`, if this was input. Otherwise, recomputes it, with the new
   !! `ydot`. It is adjusted to meet the `hmax` and `tstop` bounds. Unlike
   !! `check_first_stepsize`, it checks nothing.
      type(solver_state), intent(in) :: state
      real(dp), intent(in) :: t, tout, tdist, ydot(:)
      real(dp), intent(out) :: h0
      real(dp), intent(inout) :: tstop

      if (state%config%h0_given) then
         h0 = state%config%h0
      else
         h0 = default_stepsize(state, t, tout, tdist, ydot)
      end if
      call limit_first_stepsize(t, h0)

      if (state%config%use_hmax) call apply_hmax(state%config%hmax, h0)

      if (state%config%use_tstop) then
         tstop = state%config%tstop
         if ((t + h0 - tstop)*h0 > zero) h0 = tstop - t
      end if
   end subroutine reset_first_stepsize

   pure function default_stepsize(state, t, tout, tdist, ydot) result(h0)
   !! Initial step size when the caller gives none: a fraction of the interval, reduced if
   !! `ydot` is large, with the sign of the direction of integration.
      type(solver_state), intent(in) :: state
      real(dp), intent(in) :: t, tout, tdist, ydot(:)
      real(dp) :: h0

      real(dp) :: ypnorm

      h0 = 0.001_dp*tdist
      if (allocated(state%vt)) then
         ypnorm = weighted_rms_norm(state%neq, ydot, state%vt)
      else
         ypnorm = weighted_rms_norm(state%neq, ydot, state%wt)
      end if
      if (ypnorm > 0.5_dp/h0) h0 = 0.5_dp/ypnorm
      h0 = sign(h0, tout - t)
   end function default_stepsize

   pure subroutine limit_first_stepsize(t, h0)
   !! Increases `abs(h0)`, if it is so small that `t + h0` could be `t`. DASKR does not
   !! check this: `t` can stay the same for several steps, while `y` changes. (Not `hmin`,
   !! which is 4 to 8 times larger and also depends on `tout`: the error test of the first
   !! step would fail more often, and a smaller step is not tried. Later steps are safe:
   !! after a failure, `bdf_step` accepts no step below `hmin`.)
      real(dp), intent(in) :: t
      real(dp), intent(inout) :: h0

      if (abs(h0) < spacing(t)) h0 = sign(spacing(t), h0)
   end subroutine limit_first_stepsize

   pure subroutine apply_hmax(hmax, h)
   !! Reduces `abs(h)` to `hmax`, if it is larger.
      real(dp), intent(in) :: hmax
      real(dp), intent(inout) :: h

      real(dp) :: rh

      rh = abs(h)/hmax
      if (rh > one) h = h/rh
   end subroutine apply_hmax

   pure subroutine set_weights(state, rtol, atol, y, with_vt, ier)
   !! Sets the error weights `wt` from `y` (inverted: `ier /= 0` if one is not positive)
   !! and, if `with_vt` and the algebraic variables are excluded from the error test, the
   !! altered weights `vt`, in which the algebraic variables have no weight.
      type(solver_state), intent(inout) :: state
      real(dp), intent(in) :: rtol(:), atol(:), y(:)
      logical, intent(in) :: with_vt
      integer, intent(out) :: ier

      integer :: i

      call error_weights(state%neq, state%config%tolerance_kind, rtol, atol, y, state%wt)
      call invert_weights(state%neq, state%wt, ier)
      if (ier /= 0) return
      if (with_vt .and. state%config%exclude_algebraic) then
         do i = 1, state%neq
            state%vt(i) = max(state%config%id(i), 0)*state%wt(i)
         end do
      end if
   end subroutine set_weights

   impure subroutine compute_initial_conditions(state, solver, problem, tdist, tn, y, &
                                                ydot, rtol, atol, idid, h0)
   !! Computes the unknown components of the initial `y` and `ydot` with `ic_solve`,
   !! depending on `ic_mode`. The first time, the weights are those of the given `y`;
   !! then they are updated with the computed `y`, and `ic_solve` is called again.
   !! `idid < 0` if `ic_solve` fails, or if an error weight is then not positive.
      type(solver_state), intent(inout) :: state
      type(linear_solver), intent(inout) :: solver
      class(dae_problem), intent(inout) :: problem
      real(dp), intent(in) :: tdist
      real(dp), intent(inout) :: tn, y(:), ydot(:)
      real(dp), intent(in) :: rtol(:), atol(:)
      integer, intent(inout) :: idid
      real(dp), intent(inout) :: h0

      integer :: ier, nwt
      real(dp) :: epconi, tscale

      nwt = 1
      epconi = state%config%epin*state%epcon
      ! For use in stopping tests, pass `tscale = tdist` if `index = 0`.
      tscale = zero
      if (state%config%all_differential) tscale = tdist
      do
         call call_ic_solve(state, solver, problem, tn, y, ydot, h0, tscale, nwt, idid, &
                            epconi)
         if (idid < 0) return

         ! `ic_solve` was successful. If this was the first call, update the `wt` array
         ! (with the current `y`) and call it again.
         if (nwt == 2) exit
         nwt = 2
         call set_weights(state, rtol, atol, y, .false., ier)
         if (ier /= 0) then
            idid = idid_zero_weight
            return
         end if
      end do
   end subroutine compute_initial_conditions

   impure subroutine call_ic_solve(state, solver, problem, tn, y, ydot, h0, tscale, nwt, &
                                   idid, epconi)
   !! Calls `ic_solve`.
      type(solver_state), intent(inout) :: state
      type(linear_solver), intent(inout) :: solver
      class(dae_problem), intent(inout) :: problem
      real(dp), intent(inout) :: tn, y(:), ydot(:), h0
      real(dp), intent(in) :: tscale, epconi
      integer, intent(in) :: nwt
      integer, intent(inout) :: idid

      call ic_solve(tn, y, ydot, state%neq, state%config%ic_mode, state%config%id, &
                    problem, state%stats, solver, h0, tscale, state%wt, nwt, idid, &
                    state%bdf%phi, state%newton%savr, state%newton%delta, &
                    state%newton%e, state%yic, state%ypic, &
                    state%config%mxnit, state%config%mxnj, state%config%mxnh, &
                    state%config%lsoff, state%config%epli, epconi, &
                    state%config%stptol, state%config%icnflg, state%config%icnstr)

      ! DASKR keeps the results of a direct method in the columns 3 and 4 of `phi`, which
      ! are not used before the first step.
      if (.not. state%config%iterative) then
         state%bdf%phi(:, 3) = state%yic
         state%bdf%phi(:, 4) = state%ypic
      end if
   end subroutine call_ic_solve

   impure subroutine start_continuation(state, problem, t, tout, y, ydot, idid, jroot, &
                                        tn, h, tstop, ierr, finished)
   !! Continuation call: checks for a root near `tn`, and the stop conditions before
   !! taking a step. If one of them is enough to return, it does so and sets `finished`.
   !! Adjusts `h` if necessary to meet the `hmax` bound.
      type(solver_state), intent(inout) :: state
      class(dae_problem), intent(inout) :: problem
      real(dp), intent(inout) :: t
      real(dp), intent(in) :: tout
      real(dp), intent(inout) :: y(:), ydot(:)
      integer, intent(inout) :: idid
      integer, intent(inout) :: jroot(:)
      real(dp), intent(out) :: tn, h
      real(dp), intent(inout) :: tstop
      integer, intent(out) :: ierr
      logical, intent(out) :: finished

      integer :: irt

      ierr = 0
      finished = .false.
      tn = state%tn
      h = state%h

      if (state%nrt /= 0) then
         ! Check for a zero of `r` near `tn`.
         call root_check(2, problem, state%stats, state%nrt, state%neq, tn, tout, y, &
                         ydot, state%bdf, state%roots, jroot, irt, state%uround)
         if (irt <= -3) then
            call roots_failed(state, irt, tn, y, ydot, h, t, idid)
            finished = .true.
            return
         end if
         if (irt == 1) then
            call root_found(state, t, idid)
            call success_return(state, tn, t, h)
            finished = .true.
            return
         end if
      end if

      if (state%config%use_hmax) call apply_hmax(state%config%hmax, h)
      if (t == tout .and. .not. state%root_returned) then
         ierr = illegal_tout_equal_t
         return
      end if
      if ((t - tout)*h > zero) then
         ierr = illegal_tout_behind_t
         return
      end if

      call stop_tests_before_step(state, tout, tn, y, ydot, t, h, idid, tstop, finished, &
                                  ierr)
      if (ierr /= 0) return
      if (finished) call success_return(state, tn, t, h)
   end subroutine start_continuation

   !--------------------------------------------------------------------------------------
   ! Integration steps
   !--------------------------------------------------------------------------------------

   impure subroutine integrate(state, solver, problem, t, tout, y, ydot, rtol, atol, &
                               idid, jroot, tn, h, tstop)
   !! Loop of the integration steps: checks for too many steps, updates the error
   !! weights, checks for too much accuracy requested, computes the minimum step size,
   !! calls the one-step integrator, and tests for roots and for the stop conditions.
   !! It returns when the task is completed or interrupted.
      type(solver_state), intent(inout) :: state
      type(linear_solver), intent(inout) :: solver
      class(dae_problem), intent(inout) :: problem
      real(dp), intent(inout) :: t
      real(dp), intent(in) :: tout
      real(dp), intent(inout) :: y(:), ydot(:)
      real(dp), intent(inout) :: rtol(:), atol(:)
      integer, intent(inout) :: idid
      integer, intent(inout) :: jroot(:)
      real(dp), intent(inout) :: tn, h
      real(dp), intent(in) :: tstop

      integer :: ier, irt
      logical :: done, ok
      real(dp) :: hmin

      do

         ! Check for too many steps.
         if ((state%stats%nst - state%nstl) >= state%config%max_steps) then
            idid = idid_too_many_steps
            call solution_at_tn(state, tn, y, ydot)
            call failure_return(state, tn, h, t)
            return
         end if

         ! Update `wt` and `vt`.
         call set_weights(state, rtol, atol, state%bdf%phi(:, 1), .true., ier)
         if (ier /= 0) then
            idid = idid_zero_weight
            call solution_at_tn(state, tn, y, ydot)
            call failure_return(state, tn, h, t)
            return
         end if

         ! Test for too much accuracy requested.
         call check_accuracy(state, rtol, atol, ok)
         if (.not. ok) then
            idid = idid_too_much_accuracy
            call solution_at_tn(state, tn, y, ydot)
            call failure_return(state, tn, h, t)
            return
         end if

         ! Compute minimum stepsize.
         hmin = 4.0_dp*state%uround*max(abs(tn), abs(tout))

         ! Test `h` vs. `hmax`.
         if (state%config%use_hmax) call apply_hmax(state%config%hmax, h)

         call take_step(state, solver, problem, tn, y, ydot, h, idid, hmin)
         if (idid < 0) then
            call failure_return(state, tn, h, t)
            return
         end if

         ! Successful step (`idid = 1`). Test for roots and for stop conditions.
         if (state%nrt /= 0) then
            ! Check for a zero of `r` near `tn`.
            call root_check(3, problem, state%stats, state%nrt, state%neq, tn, tout, y, &
                            ydot, state%bdf, state%roots, jroot, irt, state%uround)
            if (irt <= -3) then
               call roots_failed(state, irt, tn, y, ydot, h, t, idid)
               return
            end if
            if (irt == 1) then
               call root_found(state, t, idid)
               call success_return(state, tn, t, h)
               return
            end if
         end if

         call stop_tests_after_step(state, tout, tn, tstop, y, ydot, t, h, idid, done)
         if (done) then
            call success_return(state, tn, t, h)
            return
         end if

      end do
   end subroutine integrate

   pure subroutine check_accuracy(state, rtol, atol, ok)
   !! Tests for too much accuracy requested. If so (`ok = .false.`), multiplies `rtol` and
   !! `atol` by the factor that the machine precision requires.
      type(solver_state), intent(in) :: state
      real(dp), intent(inout) :: rtol(:), atol(:)
      logical, intent(out) :: ok

      integer :: i
      real(dp) :: r

      r = weighted_rms_norm(state%neq, state%bdf%phi(:, 1), state%wt)*100.0_dp* &
          state%uround
      ok = r <= one
      if (ok) return
      if (.not. (r <= huge(one))) r = 1/state%uround ! The norm overflowed
      if (state%config%tolerance_kind == 1) then
         do i = 1, state%neq
            rtol(i) = r*rtol(i)
            atol(i) = r*atol(i)
         end do
      else
         rtol(1) = r*rtol(1)
         atol(1) = r*atol(1)
      end if
   end subroutine check_accuracy

   impure subroutine take_step(state, solver, problem, tn, y, ydot, h, idid, hmin)
   !! Calls the one-step integrator `bdf_step`.
      type(solver_state), intent(inout) :: state
      type(linear_solver), intent(inout) :: solver
      class(dae_problem), intent(inout) :: problem
      real(dp), intent(inout) :: tn, y(:), ydot(:), h
      integer, intent(inout) :: idid
      real(dp), intent(in) :: hmin

      integer :: jstart

      ! A continuation before the first step, when the order is still `k = 0`, starts the
      ! steps as on the first call. DASKR documents this continuation after `idid = -2`
      ! on the first call, but there uses `k = 0` as order, and reads and writes outside
      ! of the arrays of the step. The first step expects `phi(:, 2) = h*ydot`; the
      ! first call computed it with the step size `state%h_phi`, and this
      ! call can have changed `h` (`hmax`, `tstop`): rescale it, as `bdf_step` does
      ! when it retries the first step.
      jstart = state%jstart
      if (jstart /= 0 .and. state%bdf%k < 1) then
         jstart = 0
         if (h /= state%h_phi) then
            state%bdf%phi(:, 2) = state%bdf%phi(:, 2)*(h/state%h_phi)
            state%h_phi = h
         end if
      end if

      call bdf_step(tn, y, ydot, state%neq, problem, state%stats, solver, h, state%wt, &
                    state%vt, jstart, idid, state%bdf, state%newton, hmin, state%uround, &
                    state%config%epli, state%epcon, state%config%nonneg)
      state%jstart = jstart
   end subroutine take_step

   !--------------------------------------------------------------------------------------
   ! Stop tests
   !--------------------------------------------------------------------------------------

   pure subroutine stop_tests_before_step(state, tout, tn, y, ydot, t, h, idid, tstop, &
                                          done, ierr)
   !! Continuation call: checks the stop conditions before taking a step. If `tout`,
   !! the next step (intermediate-output mode) or `tstop` was reached, interpolates, sets
   !! `t` and `idid`, and `done`. Otherwise, it adjusts `h` not to step over `tstop`.
      type(solver_state), intent(inout) :: state
      real(dp), intent(in) :: tout, tn
      real(dp), intent(inout) :: y(:), ydot(:)
      real(dp), intent(inout) :: t, h
      integer, intent(inout) :: idid
      real(dp), intent(inout) :: tstop
      logical, intent(out) :: done
      integer, intent(out) :: ierr

      integer :: code
      real(dp) :: tnext

      ierr = 0
      done = .false.
      code = idid_tout_reached

      if (state%config%use_tstop) then
         tstop = state%config%tstop
         if ((tn - tstop)*h > zero) then
            ierr = illegal_tstop_behind_t
            return
         end if
         if ((tstop - tout)*h < zero) then
            ierr = illegal_tstop_behind_tout
            return
         end if
         ! (As after a step. DASKR returns another code here)
         if (tstop == tout) code = idid_tstop_reached
      end if

      if (.not. state%config%intermediate_output .or. t == tout) then
         ! Interval-output mode, or a root was at `tout`.
         if ((tn - tout)*h >= zero) then
            call interpolate_output(state, tout, code, tn, y, ydot, t, idid)
            done = .true.
         end if
      else if ((tn - t)*h > zero) then
         ! Intermediate-output mode.
         if ((tn - tout)*h >= zero) then
            call interpolate_output(state, tout, code, tn, y, ydot, t, idid)
         else
            call interpolate_output(state, tn, idid_step_taken, tn, y, ydot, t, idid)
         end if
         done = .true.
      end if
      if (done .or. .not. state%config%use_tstop) return

      ! Check whether we are within roundoff of `tstop`.
      if (abs(tn - tstop) > 100.0_dp*state%uround*(abs(tn) + abs(h))) then
         tnext = tn + h
         if ((tnext - tstop)*h > zero) then
            h = tstop - tn
            state%h = h
         end if
      else
         call interpolate_output(state, tstop, idid_tstop_reached, tn, y, ydot, t, idid)
         done = .true.
      end if
   end subroutine stop_tests_before_step

   pure subroutine stop_tests_after_step(state, tout, tn, tstop, y, ydot, t, h, idid, &
                                         done)
   !! Checks the stop conditions after a successful step: `tstop` (if used), then `tout`,
   !! then the intermediate-output mode. (DASKR returns at `tstop` also if the step passed a
   !! `tout` before it; then the next call can go backwards.) If one is met, interpolates, sets `t` and `idid`,
   !! and `done`. Otherwise, it adjusts `h` not to step over `tstop`.
      type(solver_state), intent(in) :: state
      real(dp), intent(in) :: tout, tn, tstop
      real(dp), intent(inout) :: y(:), ydot(:)
      real(dp), intent(inout) :: t, h
      integer, intent(inout) :: idid
      logical, intent(out) :: done

      real(dp) :: tnext

      done = .true.
      if (state%config%use_tstop .and. .not. ((tstop - tout)*h > zero &
                                              .and. (tn - tout)*h >= zero)) then
         if (abs(tn - tstop) <= 100.0_dp*state%uround*(abs(tn) + abs(h))) then
            call interpolate_output(state, tstop, idid_tstop_reached, tn, y, ydot, t, &
                                    idid)
            return
         end if
      end if
      if ((tn - tout)*h >= zero) then
         call interpolate_output(state, tout, idid_tout_reached, tn, y, ydot, t, idid)
         return
      end if
      if (state%config%intermediate_output) then
         t = tn
         idid = idid_step_taken
         return
      end if

      ! Continue stepping, but not past `tstop`.
      done = .false.
      if (state%config%use_tstop) then
         tnext = tn + h
         if ((tnext - tstop)*h > zero) h = tstop - tn
      end if
   end subroutine stop_tests_after_step

   pure subroutine interpolate_output(state, tt, code, tn, y, ydot, t, idid)
   !! Interpolates the solution at `tt` into `y` and `ydot`, and sets `t = tt` and
   !! `idid = code`.
      type(solver_state), intent(in) :: state
      real(dp), intent(in) :: tt
      integer, intent(in) :: code
      real(dp), intent(in) :: tn
      real(dp), intent(inout) :: y(:), ydot(:)
      real(dp), intent(out) :: t
      integer, intent(out) :: idid

      call bdf_interpolate(tn, tt, y, ydot, state%neq, state%bdf%kold, state%bdf%phi, &
                           state%bdf%psi)
      t = tt
      idid = code
   end subroutine interpolate_output

   pure subroutine root_found(state, t, idid)
   !! A root was found: flags it, and returns the point where it is.
      type(solver_state), intent(inout) :: state
      real(dp), intent(out) :: t
      integer, intent(out) :: idid

      state%roots%irfnd = 1
      idid = idid_root_found
      t = state%roots%t0
   end subroutine root_found

   pure subroutine solution_at_tn(state, tn, y, ydot)
   !! For an unsuccessful return between two steps: `y` and `ydot` at `tn`. They can be those of
   !! the last output, if there was no step in this call, or of a point of the root search.
      type(solver_state), intent(in) :: state
      real(dp), intent(in) :: tn
      real(dp), intent(inout) :: y(:), ydot(:)

      if (state%bdf%k < 1) return ! no step yet
      if (state%stats%nst > state%nstl .and. state%nrt == 0) return
      call bdf_interpolate(tn, tn, y, ydot, state%neq, state%bdf%kold, state%bdf%phi, &
                           state%bdf%psi)
   end subroutine solution_at_tn

   pure subroutine roots_failed(state, irt, tn, y, ydot, h, t, idid)
   !! A root function failed: unsuccessful return, with the solution at `tn`. `irt` is that of
   !! [[root_check]].
      type(solver_state), intent(inout) :: state
      integer, intent(in) :: irt
      real(dp), intent(in) :: tn, h
      real(dp), intent(inout) :: y(:), ydot(:)
      real(dp), intent(out) :: t
      integer, intent(out) :: idid

      call bdf_interpolate(tn, tn, y, ydot, state%neq, state%bdf%kold, state%bdf%phi, &
                           state%bdf%psi)
      idid = idid_roots_failed
      if (irt == -4) idid = idid_res_ierr_fatal
      call failure_return(state, tn, h, t)
   end subroutine roots_failed

   !--------------------------------------------------------------------------------------
   ! Returns
   !--------------------------------------------------------------------------------------

   pure subroutine success_return(state, tn, t, h)
   !! All successful returns: saves `tn`, the last `t` and `h` for the next call.
      type(solver_state), intent(inout) :: state
      real(dp), intent(in) :: tn, t, h

      state%tn = tn
      state%roots%tlast = t
      state%h = h
   end subroutine success_return

   pure subroutine failure_return(state, tn, h, t)
   !! All unsuccessful returns other than for illegal input: `jstart = -1`, `t = tn`;
   !! saves `tn` and `h`.
      type(solver_state), intent(inout) :: state
      real(dp), intent(in) :: tn, h
      real(dp), intent(out) :: t

      state%jstart = -1
      t = tn
      state%tn = tn
      state%h = h
   end subroutine failure_return

end module daskr_state
