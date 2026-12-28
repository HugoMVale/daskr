module daskr_roots
!! Root finding.

   use daskr_kinds, only: dp, zero, half, one, two, uround
   use daskr_problem, only: dae_problem
   use daskr_stats, only: daskr_statistics
   use daskr_bdf, only: bdf_state, bdf_interpolate
   implicit none
   private

   public :: root_state, root_init, root_locate
   public :: root_check_start, root_check_continuation, root_check_step

   type :: root_state
   !! State of the root search.
      real(dp), allocatable :: r0(:)
         !! Values of the root functions at `t0`.
      real(dp), allocatable :: r1(:)
         !! Work array: values of the root functions at the end of the interval.
      real(dp), allocatable :: rx(:)
         !! Work array: values of the root functions at the point of the search.
      logical, allocatable :: active(:)
         !! `.false.` for a root function that is zero since the start of the integration,
         !! or since its last root: no root is reported for it until it is nonzero (see
         !! `root_check_continuation`).
      integer, allocatable :: direction(:)
         !! `jroot` of the last root: the sign that the root functions have after it.
      real(dp), allocatable :: twake(:)
         !! Work array: points where the functions that are not active become nonzero.
      logical :: at_root = .false.
         !! `t0` is a root, and the search did not go on after it yet.
      logical :: asleep_new = .false.
         !! A function became inactive since the last search.
      real(dp), allocatable :: rstart(:)
         !! Values of the root functions at `tstart`, if `look_ahead`.
      logical :: look_ahead = .false.
         !! A root function is zero at the start, so that `t0` is a point of the first step
         !! that was planned; no step was taken yet.
      logical :: failed_ahead = .false.
         !! The root functions could not be evaluated at that point.
      real(dp) :: tstart = zero
         !! Start of the integration.
      real(dp) :: t0 = zero
         !! Time of the last evaluation of the root functions.
      real(dp) :: tlast = zero
         !! Time of the last return of the solver.
      logical :: found = .false.
         !! A root was found since the start of the integration.
      real(dp) :: alpha = zero
         !! State of [[root_locate]]: factor of the Illinois algorithm.
      real(dp) :: x2 = zero
         !! State of [[root_locate]]: last point where \(R\) was requested.
      integer :: imax = 0
         !! State of [[root_locate]]: index of the component with the largest relative
         !! change.
      logical :: x1_moved = .false.
         !! State of [[root_locate]]: the last move was of `x1`, not of `x0`.
   end type root_state

contains

   pure subroutine root_init(root, nrt, ierr)
   !! Allocates the arrays of `root` for `nrt` root functions, and sets all values to
   !! zero.
      type(root_state), intent(out) :: root
         !! State of the root search.
      integer, intent(in) :: nrt
         !! Number of root functions.
      integer, intent(out) :: ierr
         !! `0` success; `1` out of memory. After an error, the caller frees the arrays.

      allocate (root%r0(nrt), root%r1(nrt), root%rx(nrt), root%active(nrt), &
                root%rstart(nrt), root%direction(nrt), root%twake(nrt), stat=ierr)
      if (ierr /= 0) then
         ierr = 1
         return
      end if
      root%r0 = zero
      root%r1 = zero
      root%rx = zero
      root%active = .true.
      root%rstart = zero
      root%direction = 0
      root%twake = zero
   end subroutine root_init

   impure subroutine root_check_start(problem, stats, tn, y, yp, bdf, root, irt)
   !! Prepares the root search of a new integration, which begins at `root%t0`, and looks
   !! for root functions that are zero at or very near this point.
   !!
   !! If a root function is zero at the start, the search begins a tenth of the first step
   !! later. DASKR decides this with the step size of the first attempt, and keeps the
   !! point if the step is then reduced. If the point is after the end of the step, it searches
   !! backwards, on an extrapolated solution: it can report a root that does not exist, or
   !! never end. Here, `root_check_step` chooses the point again with the size of the step
   !! taken.
   !!
   !! In DASKR: `DRCHEK` with `job = 1`.

      class(dae_problem), intent(inout) :: problem
         !! The problem; its root functions are called.
      type(daskr_statistics), intent(inout) :: stats
         !! Counters; `nrte` is updated.
      real(dp), intent(in) :: tn
         !! Current value of the independent variable.
      real(dp), intent(inout) :: y(problem%neq)
         !! Work array: the solution vector at the points where \(R\) is evaluated.
      real(dp), intent(inout) :: yp(problem%neq)
         !! Work array: the derivative at these points.
      type(bdf_state), intent(in) :: bdf
         !! State of the BDF method: `phi`, `psi` and `kold` are used to interpolate.
      type(root_state), intent(inout) :: root
         !! State of the root search. On entry, `t0` is the initial \(t\).
      integer, intent(out) :: irt
         !! Completion flag:
         !!
         !! * `0`: the integration can start.
         !! * `-1`: a root function is zero both at `t0` and very close to `t0`.
         !! * `-3`: a root function is a NaN, or returned `ierr > 0`.
         !! * `-4`: a root function returned `ierr < 0`.

      integer :: i
      real(dp) :: h, temp1, temp2

      irt = 0
      h = bdf%psi(1)

      ! Evaluate R at the initial T; check for zero values.
      call bdf_interpolate(tn, root%t0, y, yp, problem%neq, bdf%kold, bdf%phi, bdf%psi)
      root%tstart = root%t0
      root%active = .true.
      root%direction = 0
      root%at_root = .false.
      root%asleep_new = .false.
      root%look_ahead = .false.
      root%failed_ahead = .false.
      stats%nrte = 0
      call root_evaluate(problem, stats, root%t0, y, yp, root%r0, irt)
      if (irt /= 0) return
      if (.not. any(abs(root%r0) == zero)) return
      ! R has a zero at T. Look at R at T + (small increment).
      root%look_ahead = .true.
      root%rstart = root%r0
      temp2 = max(root_resolution(tn, h)/abs(h), 0.1_dp)
      temp1 = temp2*h
      root%t0 = root%t0 + temp1
      do i = 1, problem%neq
         y(i) = y(i) + temp2*bdf%phi(i, 2)
      end do
      call root_evaluate(problem, stats, root%t0, y, yp, root%r0, irt)
      if (irt == -3) then
         ! The point is only a guess: it can be outside of the domain of R, where the
         ! solution never goes. Choose it again after the first step.
         root%failed_ahead = .true.
         irt = 0
         return
      end if
      if (irt /= 0) return
      if (.not. any(abs(root%rstart) == zero .and. abs(root%r0) == zero)) return
      ! R has a zero at T and also close to T. Take error return.
      irt = -1

   end subroutine root_check_start

   impure subroutine root_check_continuation(problem, stats, tn, tout, y, yp, bdf, root, &
                                             jroot, irt)
   !! Looks for a root when the solver is called again, in the part of the last step after
   !! the last return.
   !!
   !! After a root at `t0`, the search goes on from `t0` plus a small increment. A
   !! function can still be zero there, because its change is lost by rounding; DASKR then
   !! ends with an error. Here, the function is not active until it is nonzero: the sign
   !! that it has after the root is taken from points farther from `t0` (see `wake`, in
   !! `root_search`), so that its next root is found. A function that stays zero is not
   !! active, and has no more roots.
   !!
   !! In DASKR: `DRCHEK` with `job = 2`.

      class(dae_problem), intent(inout) :: problem
         !! The problem; its root functions are called.
      type(daskr_statistics), intent(inout) :: stats
         !! Counters; `nrte` is updated.
      real(dp), intent(in) :: tn
         !! Current value of the independent variable.
      real(dp), intent(in) :: tout
         !! Final output time for the solver.
      real(dp), intent(inout) :: y(problem%neq)
         !! Solution vector. On return with `irt = 1`, it is the solution at the root;
         !! otherwise, that of another point of the search.
      real(dp), intent(inout) :: yp(problem%neq)
         !! Derivative of the solution vector, as `y`.
      type(bdf_state), intent(in) :: bdf
         !! State of the BDF method: `phi`, `psi` and `kold` are used to interpolate.
      type(root_state), intent(inout) :: root
         !! State of the root search. On return with `irt = 1`, `t0` is the root.
      integer, intent(out) :: jroot(problem%nrt)
         !! Root information: `jroot(i) = 1` if \(R_i\) has a root at the returned \(t\)
         !! and changes from negative to positive, `-1` if it changes from positive to
         !! negative, and `0` otherwise.
      integer, intent(out) :: irt
         !! Completion flag:
         !!
         !! * `0`: no root was found.
         !! * `1`: a root was found. On return, `root%t0` is its location, and `y` is the
         !!   corresponding solution vector.
         !! * `-3`: a root function is a NaN, or returned `ierr > 0`.
         !! * `-4`: a root function returned `ierr < 0`.

      integer :: i
      real(dp) :: h, temp1, temp2, tnext

      irt = 0
      jroot = 0
      h = bdf%psi(1)

      if (root%found) then
         ! If a root was found on the previous step, evaluate R(T0). (Also after later
         ! returns, as DASKR does; then R0 is already known)
         call bdf_interpolate(tn, root%t0, y, yp, problem%neq, bdf%kold, bdf%phi, bdf%psi)
         call root_evaluate(problem, stats, root%t0, y, yp, root%rx, irt)
         if (irt /= 0) return
      end if
      if (root%at_root) then
         root%r0 = root%rx
         if (any(root%active .and. abs(root%r0) == zero)) then
            ! R has a zero at T0. Look at R at T0+ = T0 + (small increment).
            temp1 = sign(root_resolution(tn, h), h)
            tnext = root%t0 + temp1
            ! (If `tout` is before this point: do it in the next call)
            if ((tout - tn)*h < zero .and. (tnext - tout)*h > zero) return
            root%t0 = tnext
            if ((root%t0 - tn)*h < zero) then
               call bdf_interpolate(tn, root%t0, y, yp, problem%neq, bdf%kold, bdf%phi, &
                                    bdf%psi)
            else
               temp2 = temp1/h
               do i = 1, problem%neq
                  y(i) = y(i) + temp2*bdf%phi(i, 2)
               end do
            end if
            call root_evaluate(problem, stats, root%t0, y, yp, root%r0, irt)
            if (irt /= 0) return
            do i = 1, problem%nrt
               if (.not. root%active(i)) cycle
               if (abs(root%rx(i)) == zero .or. root%direction(i) /= 0) then
                  ! The root at T0 is a root of Ri. If Ri does not have the sign of its
                  ! direction yet, look farther before the next search.
                  if (root%r0(i)*root%direction(i) > zero) cycle
                  root%active(i) = .false.
                  root%asleep_new = .true.
               else if (root%r0(i)*sign(one, root%rx(i)) <= zero) then
                  ! Another root between T0 and T0+: the next search finds it.
                  root%r0(i) = root%rx(i)
               end if
            end do
         end if
         root%at_root = .false.
      end if
      if (tn == root%tlast) return

      call root_search(problem, stats, tn, tout, y, yp, bdf, root, jroot, irt)

   end subroutine root_check_continuation

   impure subroutine root_check_step(problem, stats, tn, tout, y, yp, bdf, root, jroot, &
                                     irt)
   !! Looks for a root in the interval of the step that was just taken. After the first
   !! step, it can choose again the point where the search begins (see
   !! `root_check_start`).
   !!
   !! In DASKR: `DRCHEK` with `job = 3`.

      class(dae_problem), intent(inout) :: problem
         !! The problem; its root functions are called.
      type(daskr_statistics), intent(inout) :: stats
         !! Counters; `nrte` is updated.
      real(dp), intent(in) :: tn
         !! Current value of the independent variable.
      real(dp), intent(in) :: tout
         !! Final output time for the solver.
      real(dp), intent(inout) :: y(problem%neq)
         !! Solution vector. On return with `irt = 1`, it is the solution at the root;
         !! otherwise, that of another point of the search.
      real(dp), intent(inout) :: yp(problem%neq)
         !! Derivative of the solution vector, as `y`.
      type(bdf_state), intent(in) :: bdf
         !! State of the BDF method: `phi`, `psi` and `kold` are used to interpolate.
      type(root_state), intent(inout) :: root
         !! State of the root search. On return with `irt = 1`, `t0` is the root.
      integer, intent(out) :: jroot(problem%nrt)
         !! Root information: `jroot(i) = 1` if \(R_i\) has a root at the returned \(t\)
         !! and changes from negative to positive, `-1` if it changes from positive to
         !! negative, and `0` otherwise.
      integer, intent(out) :: irt
         !! Completion flag:
         !!
         !! * `0`: no root was found.
         !! * `1`: a root was found. On return, `root%t0` is its location, and `y` is the
         !!   corresponding solution vector.
         !! * `-3`: a root function is a NaN, or returned `ierr > 0`.
         !! * `-4`: a root function returned `ierr < 0`.

      integer :: i
      real(dp) :: h
      logical :: rewind

      irt = 0
      jroot = 0
      h = bdf%psi(1)

      if (root%look_ahead .and. &
          (root%failed_ahead .or. (tn - root%t0)*h <= zero)) then
         ! The first step ended before the point where the search should begin (see
         ! `root_check_start`): choose the point again. A function that is still zero there (the step
         ! can be so small that its change is lost by rounding) is not searched until it
         ! is nonzero.
         root%t0 = root%tstart + 0.1_dp*(tn - root%tstart)
         call bdf_interpolate(tn, root%t0, y, yp, problem%neq, bdf%kold, bdf%phi, bdf%psi)
         call root_evaluate(problem, stats, root%t0, y, yp, root%r0, irt)
         if (irt /= 0) return
         root%active = abs(root%r0) > zero
      end if
      if (root%look_ahead) then
         ! The other functions can have a root before that point. Then, search them from
         ! the start.
         rewind = .false.
         do i = 1, problem%nrt
            if (abs(root%rstart(i)) == zero) cycle
            if (abs(root%r0(i)) == zero) then
               rewind = .true.
            else if (sign(one, root%rstart(i)) /= sign(one, root%r0(i))) then
               rewind = .true.
            end if
         end do
         if (rewind) then
            root%t0 = root%tstart
            root%r0 = root%rstart
            root%active = abs(root%r0) > zero
         end if
      end if
      root%look_ahead = .false.

      call root_search(problem, stats, tn, tout, y, yp, bdf, root, jroot, irt)

   end subroutine root_check_step

   impure subroutine root_search(problem, stats, tn, tout, y, yp, bdf, root, jroot, irt)
   !! Searches the first root between `root%t0` and `tn` or `tout`, whichever comes first,
   !! with [[root_locate]]. The common part of `root_check_continuation` and
   !! `root_check_step`, which describe the arguments.

      class(dae_problem), intent(inout) :: problem
      type(daskr_statistics), intent(inout) :: stats
      real(dp), intent(in) :: tn
      real(dp), intent(in) :: tout
      real(dp), intent(inout) :: y(problem%neq)
      real(dp), intent(inout) :: yp(problem%neq)
      type(bdf_state), intent(in) :: bdf
      type(root_state), intent(inout) :: root
      integer, intent(inout) :: jroot(problem%nrt)
         !! On entry, `0`.
      integer, intent(inout) :: irt
         !! On entry, `0`.

      integer :: i, jflag
      real(dp) :: h, hminr, t1, tsearch, x

      h = bdf%psi(1)
      hminr = root_resolution(tn, h)

      ! Set T1 to TN or TOUT, whichever comes first, and get R at T1.
      if ((tout - tn)*h >= zero) then
         t1 = tn
         ! (`t0` can be after `tn`: just after a root at `tn`, or before the first step)
         if ((t1 - root%t0)*h < zero) return
      else
         t1 = tout
         if ((t1 - root%t0)*h <= zero) return
      end if
      call bdf_interpolate(tn, t1, y, yp, problem%neq, bdf%kold, bdf%phi, bdf%psi)
      call root_evaluate(problem, stats, t1, y, yp, root%r1, irt)
      if (irt /= 0) return

      ! Functions that are not active: do they become nonzero in the interval?
      root%twake = root%t0
      if (any(.not. root%active .and. (root%asleep_new .or. abs(root%r1) > zero))) then
         call wake
         if (irt /= 0) return
      end if
      root%asleep_new = .false.

      ! Call root_locate to search for root in interval from T0 to T1.
      root%alpha = zero
      root%x2 = zero
      root%imax = 0
      root%x1_moved = .false.
      tsearch = root%t0
      jflag = 0
      do
         call root_locate(problem%nrt, hminr, jflag, t1, x, jroot, root)
         if (jflag > 1) exit
         call bdf_interpolate(tn, x, y, yp, problem%neq, bdf%kold, bdf%phi, bdf%psi)
         call root_evaluate(problem, stats, x, y, yp, root%rx, irt)
         if (irt /= 0) return
         do i = 1, problem%nrt
            if ((x - root%twake(i))*h < zero) root%rx(i) = root%r0(i)
         end do
      end do
      root%t0 = x
      root%r0 = root%rx
      do i = 1, problem%nrt
         if (root%active(i) .or. abs(root%r0(i)) == zero) cycle
         ! Now it is nonzero. Very near its last root, the sign can be a rounding error.
         if (root%r0(i)*root%direction(i) > zero .or. &
             abs(x - tsearch) > 1.0e4_dp*hminr) then
            root%active(i) = .true.
         else
            root%asleep_new = .true.
         end if
      end do
      if (jflag == 4) then
         do i = 1, problem%nrt
            if (root%active(i)) root%direction(i) = 0
         end do
         return
      end if

      ! Found a root. Interpolate to X and return.
      call bdf_interpolate(tn, x, y, yp, problem%neq, bdf%kold, bdf%phi, bdf%psi)
      irt = 1
      root%at_root = .true.
      do i = 1, problem%nrt
         if (root%active(i)) root%direction(i) = jroot(i)
      end do

   contains

      impure subroutine wake
      !! Evaluates the root functions at points farther and farther from `t0`, until all
      !! the functions that are not active are nonzero, or `t1` is reached. The value
      !! found is that of `r0`, and the function becomes active. It counts if the sign is
      !! that after the last root. Any other sign can be a rounding error; it counts if
      !! the value grows with the distance.
         real(dp) :: distance, x
         logical :: done

         distance = hminr
         do
            distance = 10*distance
            if (.not. distance < abs(t1 - root%t0)) exit
            x = root%t0 + sign(distance, h)
            call bdf_interpolate(tn, x, y, yp, problem%neq, bdf%kold, bdf%phi, bdf%psi)
            call root_evaluate(problem, stats, x, y, yp, root%rx, irt)
            if (irt /= 0) return
            done = .true.
            do i = 1, problem%nrt
               if (root%active(i)) cycle
               if (root%rx(i)*root%direction(i) > zero .or. &
                   (root%rx(i)*sign(one, root%r0(i)) > zero .and. &
                    abs(root%r0(i)) > zero .and. &
                    abs(root%rx(i)) >= 4*abs(root%r0(i)))) then
                  root%active(i) = .true.
                  root%twake(i) = x
               else
                  done = .false.
               end if
               root%r0(i) = root%rx(i)
            end do
            if (done) return
         end do
      end subroutine wake

   end subroutine root_search

   impure subroutine root_evaluate(problem, stats, t, y, yp, r, irt)
   !! Evaluates the root functions at `t`.
      class(dae_problem), intent(inout) :: problem
      type(daskr_statistics), intent(inout) :: stats
         !! Counters; `nrte` is updated.
      real(dp), intent(in) :: t
      real(dp), intent(in) :: y(problem%neq)
      real(dp), intent(in) :: yp(problem%neq)
      real(dp), intent(inout) :: r(problem%nrt)
         !! Values of the root functions.
      integer, intent(out) :: irt
         !! `0`: success; `-3`: a value is a NaN, or a function returned `ierr > 0`;
         !! `-4`: a function returned `ierr < 0`.

      integer :: ierr

      irt = 0
      ierr = 0
      call problem%roots(t, y, yp, r, ierr)
      stats%nrte = stats%nrte + 1
      if (ierr == 0 .and. all(abs(r) >= zero)) return ! (not true for a NaN)
      irt = -3
      if (ierr < 0) irt = -4
   end subroutine root_evaluate

   pure real(dp) function root_resolution(tn, h)
   !! Resolution in `t` of the root search near `tn`, with the step size `h`.
      real(dp), intent(in) :: tn
      real(dp), intent(in) :: h

      root_resolution = (abs(tn) + abs(h))*uround*100.0_dp
   end function root_resolution

   pure subroutine root_locate(nrt, hmin, jflag, x1, x, jroot, root)
   !! This subroutine finds the leftmost root of a set of arbitrary functions \(R_i(x)\)
   !! (\(i = 1, \ldots, nrt\)) in an interval \((x_0, x_1)\). Only roots of odd
   !! multiplicity (i.e. changes of sign of the \(R_i\)) are found. Here the sign of \(x_1
   !! - x_0\) is arbitrary, but is constant for a given problem, and *leftmost* means
   !! nearest to \(x_0\).
   !! The values of the vector-valued function \(R(x) = (R_i, i = 1, \ldots, nrt)\) are
   !! communicated through the call sequence. The method used is the Illinois algorithm.
   !!
   !! ## Reference
   !!
   !! Kathie L. Hiebert and Lawrence F. Shampine, Implicitly Defined Output Points for
   !! Solutions of ODEs, Sandia Report SAND80-0180, February 1980.
   !!
   !! In DASKR: `DROOTS`.


      integer, intent(in) :: nrt
         !! Number of functions \(R_i\), or the number of components of the vector valued
         !! function \(R(x)\).
      real(dp), intent(in) :: hmin
         !! Resolution parameter in `x`. When a root is found, it is located only to
         !! within an error of `hmin` in `x`. Typically, it should be set to something on
         !! the order of `100*uround*max(abs(x0), abs(x1))`, where `uround` is the unit
         !! roundoff of the machine.
      integer, intent(inout) :: jflag
         !! Flag for input and output communication. On input, set `jflag = 0` on the
         !! first call for the problem, and leave it unchanged until the problem is
         !! completed (it is
         !! completed when `jflag >= 2` on return). On output, it has the following
         !! values:
         !!
         !! * `1`: needs a value of \(R(x)\). Set `rx = R(x)` and call again.
         !! * `2`: a root has been found. The root is at `x`, and `rx` contains \(R(x)\)
         !!   (actually, `x` is the rightmost approximation to the root on an interval
         !!   \((x_0, x_1)\) of size `hmin` or less).
         !! * `3`: `x = x1` is a root, with one or more of the \(R_i\) being zero at `x1`
         !!   and no sign changes in \((x_0, x_1)\). `rx` contains \(R(x)\) on output.
         !! * `4`: no roots (of odd multiplicity) were found in \((x_0, x_1)\) (no sign
         !!   changes).
      real(dp), intent(inout) :: x1
         !! Endpoint of the interval where roots are sought. The other endpoint, `x0`, is
         !! `root%t0`. They are input when `jflag = 0` (first call), and must be left
         !! unchanged between calls until the problem is completed. `x0` and `x1` must be
         !! distinct, but `x1 - x0` may be of either sign. However, the notion of *left*
         !! and *right* is used to mean nearer to `x0` or `x1`, respectively. When
         !! `jflag >= 2` on return, `x0` and `x1` are output, and are the endpoints of the
         !! relevant interval.
      real(dp), intent(out) :: x
         !! Independent variable value. When `jflag = 1` on output, `x` is the point at
         !! which \(R(x)\) is to be evaluated and loaded into `rx`. When `jflag = 2` or
         !! `3`, `x` is the root. When `jflag = 4`, `x` is the right endpoint of the
         !! interval, `x1`.
      integer, intent(inout) :: jroot(nrt)
         !! Root information. When `jflag = 2` or `3`, it indicates which components of
         !! \(R(x)\) have a root at `x`, and the direction of the sign change across the
         !! root in the direction of integration: `jroot(i) = 1` if \(R_i\) has a root and
         !! changes from - to +, `jroot(i) = -1` if \(R_i\) has a root and changes from +
         !! to -, and `jroot(i) = 0` otherwise.
      type(root_state), intent(inout) :: root
         !! State of the root search. `root%t0` is the endpoint `x0`. `root%r0`, `root%r1`
         !! and `root%rx` are the values \(R(x_0)\), \(R(x_1)\) and \(R(x)\):
         !!
         !! * `r0`: when `jflag = 0`, it is input and none of the `r0(i)` should be zero.
         !!   When `jflag >= 2` on return, it is output.
         !! * `r1`: when `jflag = 0`, it is input. When `jflag >= 2` on return, it is
         !!   output.
         !! * `rx`: input when `jflag = 1`, and output when `jflag >= 2`.
         !!
         !! `alpha`, `x2`, `imax` and `x1_moved` are the state kept between the calls:
         !! factor of the Illinois algorithm, last point where \(R\) was requested,
         !! index of the component with the largest relative change, and if the last
         !! move was of `x1`.

      real(dp), parameter :: tenth = 0.1_dp, five = 5.0_dp

      integer :: i, imxold
      real(dp) :: t2, tmax, fracint, fracsub
      logical :: zroot, sgnchg, xroot, x1_moved_before

      if (jflag == 1) then

         ! Check to see in which interval R changes sign.
         imxold = root%imax
         root%imax = 0
         tmax = zero
         zroot = .false.
         do i = 1, nrt
            if (.not. root%active(i)) cycle
            if (abs(root%rx(i)) > zero) then
               ! Neither R0(i) nor RX(i) can be zero at this point.
               if (sign(one, root%r0(i)) == sign(one, root%rx(i))) cycle
               t2 = abs(root%rx(i)/(root%rx(i) - root%r0(i)))
               ! (`t2` can be zero, if a value is infinite or very large)
               if (root%imax > 0 .and. t2 <= tmax) cycle
               tmax = t2
               root%imax = i
            else
               zroot = .true.
            end if
         end do
         sgnchg = root%imax > 0
         if (.not. sgnchg) root%imax = imxold
         x1_moved_before = root%x1_moved
         if (sgnchg) then
            ! Sign change between X0 and X2, so replace X1 with X2.
            x1 = root%x2
            root%r1(1:nrt) = root%rx(1:nrt)
            root%x1_moved = .true.
            xroot = .false.
         else if (zroot) then
            ! Zero value at X2 and no sign change in (X0,X2), so X2 is a root.
            x1 = root%x2
            root%r1(1:nrt) = root%rx(1:nrt)
            xroot = .true.
         else
            ! No sign change between X0 and X2. Replace X0 with X2.
            root%r0(1:nrt) = root%rx(1:nrt)
            root%t0 = root%x2
            root%x1_moved = .false.
            xroot = .false.
         end if
         if (abs(x1 - root%t0) <= hmin) xroot = .true.

      else

         ! JFLAG /= 1. Check for change in sign of R or zero at X1.
         root%imax = 0
         tmax = zero
         zroot = .false.
         do i = 1, nrt
            if (.not. root%active(i)) cycle
            if (abs(root%r1(i)) > zero) then
               ! At this point, R0(i) has been checked and cannot be zero.
               if (sign(one, root%r0(i)) == sign(one, root%r1(i))) cycle
               t2 = abs(root%r1(i)/(root%r1(i) - root%r0(i)))
               ! (`t2` can be zero, if a value is infinite or very large)
               if (root%imax > 0 .and. t2 <= tmax) cycle
               tmax = t2
               root%imax = i
            else
               zroot = .true.
            end if
         end do

         if (root%imax == 0) then
            ! No sign change in the interval. Check for zero at right endpoint.
            if (zroot) then
               ! Zero value at X1 and no sign change in (X0,X1). Return JFLAG = 3.
               x = x1
               root%rx(1:nrt) = root%r1(1:nrt)
               do i = 1, nrt
                  jroot(i) = 0
                  if (.not. root%active(i)) cycle
                  if (abs(root%r1(i)) == zero) jroot(i) = int(-sign(one, root%r0(i)))
               end do
               jflag = 3
            else
               ! No sign changes in this interval. Set X = X1, return JFLAG = 4.
               root%rx(1:nrt) = root%r1(1:nrt)
               x = x1
               jflag = 4
            end if
            return
         end if

         ! There is a sign change. Find the first root in the interval.
         ! (An interval of length zero is possible just after another root)
         xroot = abs(x1 - root%t0) == zero
         x1_moved_before = .false.
         root%x1_moved = .true.

      end if

      if (.not. xroot) then
         ! Not yet found: compute the next point X2, and return to the calling routine to
         ! get a value of RX = R(X).
         if (x1_moved_before .neqv. root%x1_moved) then
            root%alpha = one
         else if (.not. root%x1_moved) then
            root%alpha = two*root%alpha
         else
            root%alpha = half*root%alpha
         end if
         root%x2 = x1 - (x1 - root%t0)*root%r1(root%imax)/ &
                   (root%r1(root%imax) - root%alpha*root%r0(root%imax))
         ! (An infinite value of a root function: the middle)
         if (.not. (abs(root%x2) <= huge(one) &
                    .and. abs(root%r0(root%imax)) <= huge(one) &
                    .and. abs(root%r1(root%imax)) <= huge(one))) then
            root%x2 = root%t0 + half*(x1 - root%t0)
         end if
         if (abs(root%x2 - root%t0) < half*hmin) then
            fracint = abs(x1 - root%t0)/hmin
            if (fracint > five) then
               fracsub = tenth
            else
               fracsub = half/fracint
            end if
            root%x2 = root%t0 + fracsub*(x1 - root%t0)
         end if
         if (abs(x1 - root%x2) < half*hmin) then
            fracint = abs(x1 - root%t0)/hmin
            if (fracint > five) then
               fracsub = tenth
            else
               fracsub = half/fracint
            end if
            root%x2 = x1 - fracsub*(x1 - root%t0)
         end if
         jflag = 1
         x = root%x2
         return
      end if

      ! Return with X1 as the root. Set JROOT. Set X = X1 and RX = R1.
      jflag = 2
      x = x1
      root%rx(1:nrt) = root%r1(1:nrt)
      do i = 1, nrt
         jroot(i) = 0
         if (.not. root%active(i)) cycle
         if (abs(root%r1(i)) == zero) then
            jroot(i) = int(-sign(one, root%r0(i)))
         else if (sign(one, root%r0(i)) /= sign(one, root%r1(i))) then
            jroot(i) = int(sign(one, root%r1(i) - root%r0(i)))
         end if
      end do

   end subroutine root_locate

end module daskr_roots
