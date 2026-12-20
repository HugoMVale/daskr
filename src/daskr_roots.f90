!-----------------------------------------------------------------------------------------
! Adapted from original Fortran code in `original/solver/ddaskr.f`
!-----------------------------------------------------------------------------------------

module daskr_roots
!! Root finding.

   use daskr_kinds, only: dp, zero, half, one, two
   use daskr_blas_interfaces, only: dcopy
   use daskr_problem, only: rt_t
   use daskr_workspace, only: iwloc_irfnd, iwloc_nrtfn, rwloc_t0, rwloc_tlast
   use daskr_bdf, only: ddatrp
   implicit none
   private

   public :: drchek, droots

contains

   subroutine drchek(job, rt, nrt, neq, tn, tout, y, yp, phi, psi, kold, r0, r1, rx, &
                     jroot, irt, uround, info3, rwork, iwork, rpar, ipar)
   !! This routine checks for the presence of a root of \(R(t,y,\dot{y})\) in the vicinity
   !! of the current \(t\), in a manner depending on the input flag `job`. It calls
   !! [[droots]] to locate the root as precisely as possible.
   !!
   !! The root search state (the time `t0` of the last evaluation of \(R\), the time
   !! `tlast` of the last return of the solver, the number of calls to `rt`, and the flag
   !! `irfnd`) is kept in `rwork(51)`, `rwork(52)`, `iwork(36)` and `iwork(37)`,
   !! respectively.


      integer, intent(in) :: job
         !! Type of call:
         !!
         !! * `1`: the problem is being initialized, and a root is sought at or very near
         !!   the initial \(t\).
         !! * `2`: a continuation call to the solver was just made, and a root is sought
         !!   in the relevant part of the step last taken.
         !! * `3`: a successful step was just taken, and a root is sought in the interval
         !!   of the step.
      procedure(rt_t) :: rt
         !! User-defined root function [[rt_t]].
      integer, intent(in) :: nrt
         !! Number of root functions.
      integer, intent(in) :: neq
         !! Problem size.
      real(dp), intent(in) :: tn
         !! Current value of the independent variable.
      real(dp), intent(in) :: tout
         !! Final output time for the solver.
      real(dp), intent(inout) :: y(*)
         !! Solution vector. On return with `irt = 1`, it is the solution at the root.
      real(dp), intent(inout) :: yp(*)
         !! Derivative of the solution vector.
      real(dp), intent(in) :: phi(neq, *)
         !! Array of divided differences used by the interpolation.
      real(dp), intent(in) :: psi(*)
         !! Array of past stepsize history.
      integer, intent(in) :: kold
         !! Order used on the last step.
      real(dp), intent(inout) :: r0(*)
         !! Values of the root functions at `t0`. Input for `job >= 2`, output in all
         !! cases.
      real(dp), intent(inout) :: r1(*)
         !! Work array of length `nrt`.
      real(dp), intent(inout) :: rx(*)
         !! Work array of length `nrt`.
      integer, intent(inout) :: jroot(*)
         !! Root information: `jroot(i) = 1` if \(R_i\) has a root at the returned \(t\)
         !! and changes from negative to positive, `-1` if it changes from positive to
         !! negative, and `0` otherwise.
      integer, intent(out) :: irt
         !! Completion flag:
         !!
         !! * `0`: no root was found.
         !! * `-1`: `job = 1` and a zero was found both at `t0` and very close to `t0`.
         !! * `-2`: `job = 2` and some \(R_i\) was found to have a zero both at `t0` and
         !!   very close to `t0`.
         !! * `1`: a legitimate root was found (`job = 2` or `3`). On return, `t0` is the
         !!   root location, and `y` is the corresponding solution vector.
      real(dp), intent(in) :: uround
         !! Unit roundoff.
      integer, intent(in) :: info3
         !! Copy of `info(3)` (not used).
      real(dp), intent(inout) :: rwork(*)
         !! Real work array of the solver.
      integer, intent(inout) :: iwork(*)
         !! Integer work array of the solver.
      real(dp), intent(inout) :: rpar(*)
         !! User real workspace.
      integer, intent(inout) :: ipar(*)
         !! User integer workspace.


      integer :: i, jflag, imax, last
      real(dp) :: h, hminr, t1, temp1, temp2, x, alpha, x2
      logical :: zroot

      ! `alpha`, `x2`, `imax` and `last` hold the state of `droots` between its calls
      alpha = zero
      x2 = zero
      imax = 0
      last = 0

      h = psi(1)
      irt = 0
      jroot(1:nrt) = 0
      hminr = (abs(tn) + abs(h))*uround*100.0_dp

      select case (job)

      case (1)
         ! Evaluate R at initial T (= RWORK(LT0)); check for zero values.
         call ddatrp(tn, rwork(rwloc_t0), y, yp, neq, kold, phi, psi)
         call rt(neq, rwork(rwloc_t0), y, yp, nrt, r0, rpar, ipar)
         iwork(iwloc_nrtfn) = 1
         zroot = any(abs(r0(1:nrt)) == zero)
         if (.not. zroot) return
         ! R has a zero at T. Look at R at T + (small increment).
         temp2 = max(hminr/abs(h), 0.1_dp)
         temp1 = temp2*h
         rwork(rwloc_t0) = rwork(rwloc_t0) + temp1
         do i = 1, neq
            y(i) = y(i) + temp2*phi(i, 2)
         end do
         call rt(neq, rwork(rwloc_t0), y, yp, nrt, r0, rpar, ipar)
         iwork(iwloc_nrtfn) = iwork(iwloc_nrtfn) + 1
         zroot = any(abs(r0(1:nrt)) == zero)
         if (.not. zroot) return
         ! R has a zero at T and also close to T. Take error return.
         irt = -1
         return

      case (2)
         if (iwork(iwloc_irfnd) /= 0) then
            ! If a root was found on the previous step, evaluate R0 = R(T0).
            call ddatrp(tn, rwork(rwloc_t0), y, yp, neq, kold, phi, psi)
            call rt(neq, rwork(rwloc_t0), y, yp, nrt, r0, rpar, ipar)
            iwork(iwloc_nrtfn) = iwork(iwloc_nrtfn) + 1
            zroot = .false.
            do i = 1, nrt
               if (abs(r0(i)) == zero) then
                  zroot = .true.
                  jroot(i) = 1
               end if
            end do
            if (zroot) then
               ! R has a zero at T0. Look at R at T0+ = T0 + (small increment).
               temp1 = sign(hminr, h)
               rwork(rwloc_t0) = rwork(rwloc_t0) + temp1
               if ((rwork(rwloc_t0) - tn)*h < zero) then
                  call ddatrp(tn, rwork(rwloc_t0), y, yp, neq, kold, phi, psi)
               else
                  temp2 = temp1/h
                  do i = 1, neq
                     y(i) = y(i) + temp2*phi(i, 2)
                  end do
               end if
               call rt(neq, rwork(rwloc_t0), y, yp, nrt, r0, rpar, ipar)
               iwork(iwloc_nrtfn) = iwork(iwloc_nrtfn) + 1
               do i = 1, nrt
                  if (abs(r0(i)) > zero) cycle
                  if (jroot(i) == 1) then
                     ! If Ri has a zero at both T0+ and T0, return an error flag.
                     irt = -2
                     return
                  else
                     ! If Ri has a zero at T0+, but not at T0, return valid root.
                     jroot(i) = int(-sign(one, r0(i)))
                     irt = 1
                  end if
               end do
               if (irt == 1) return
            end if
            ! R0 has no zero components. Proceed to check relevant interval.
         end if
         if (tn == rwork(rwloc_tlast)) return

      case (3)
         continue

      end select

      ! Set T1 to TN or TOUT, whichever comes first, and get R at T1.
      if ((tout - tn)*h >= zero) then
         t1 = tn
      else
         t1 = tout
         if ((t1 - rwork(rwloc_t0))*h <= zero) return
      end if
      call ddatrp(tn, t1, y, yp, neq, kold, phi, psi)
      call rt(neq, t1, y, yp, nrt, r1, rpar, ipar)
      iwork(iwloc_nrtfn) = iwork(iwloc_nrtfn) + 1

      ! Call DROOTS to search for root in interval from T0 to T1.
      jflag = 0
      do
         call droots(nrt, hminr, jflag, rwork(rwloc_t0), t1, r0, r1, rx, x, jroot, alpha, &
                     x2, imax, last)
         if (jflag > 1) exit
         call ddatrp(tn, x, y, yp, neq, kold, phi, psi)
         call rt(neq, x, y, yp, nrt, rx, rpar, ipar)
         iwork(iwloc_nrtfn) = iwork(iwloc_nrtfn) + 1
      end do
      rwork(rwloc_t0) = x
      call dcopy(nrt, rx, 1, r0, 1)
      if (jflag == 4) return

      ! Found a root. Interpolate to X and return.
      call ddatrp(tn, x, y, yp, neq, kold, phi, psi)
      irt = 1

   end subroutine drchek

   subroutine droots(nrt, hmin, jflag, x0, x1, r0, r1, rx, x, jroot, alpha, x2, imax, &
                     last)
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
      real(dp), intent(inout) :: x0
         !! Endpoint of the interval where roots are sought. It is input when `jflag = 0`
         !! (first call), and must be left unchanged between calls until the problem is
         !! completed. `x0` and `x1` must be distinct, but `x1 - x0` may be of either
         !! sign. However, the notion of *left* and *right* is used to mean nearer to `x0`
         !! or `x1`, respectively. When `jflag >= 2` on return, `x0` and `x1` are output,
         !! and are the endpoints of the relevant interval.
      real(dp), intent(inout) :: x1
         !! Endpoint of the interval where roots are sought. See `x0`.
      real(dp), intent(inout) :: r0(nrt)
         !! Values \(R(x_0)\). When `jflag = 0`, it is input and none of the `r0(i)`
         !! should be zero. When `jflag >= 2` on return, it is output.
      real(dp), intent(inout) :: r1(nrt)
         !! Values \(R(x_1)\). When `jflag = 0`, it is input. When `jflag >= 2` on return,
         !! it is output.
      real(dp), intent(inout) :: rx(nrt)
         !! Values \(R(x)\). Input when `jflag = 1`, and output when `jflag >= 2`.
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
      real(dp), intent(inout) :: alpha
         !! State kept between calls: factor of the Illinois algorithm.
      real(dp), intent(inout) :: x2
         !! State kept between calls: last point where \(R\) was requested.
      integer, intent(inout) :: imax
         !! State kept between calls: index of the component with the largest relative
         !! change.
      integer, intent(inout) :: last
         !! State kept between calls: `1` if the last move was of `x1`, `0` if it was of
         !! `x0`.

      real(dp), parameter :: tenth = 0.1_dp, five = 5.0_dp

      integer :: i, imxold, nxlast
      real(dp) :: t2, tmax, fracint, fracsub
      logical :: zroot, sgnchg, xroot

      if (jflag == 1) then

         ! Check to see in which interval R changes sign.
         imxold = imax
         imax = 0
         tmax = zero
         zroot = .false.
         do i = 1, nrt
            if (abs(rx(i)) > zero) then
               ! Neither R0(i) nor RX(i) can be zero at this point.
               if (sign(one, r0(i)) == sign(one, rx(i))) cycle
               t2 = abs(rx(i)/(rx(i) - r0(i)))
               if (t2 <= tmax) cycle
               tmax = t2
               imax = i
            else
               zroot = .true.
            end if
         end do
         sgnchg = imax > 0
         if (.not. sgnchg) imax = imxold
         nxlast = last
         if (sgnchg) then
            ! Sign change between X0 and X2, so replace X1 with X2.
            x1 = x2
            call dcopy(nrt, rx, 1, r1, 1)
            last = 1
            xroot = .false.
         else if (zroot) then
            ! Zero value at X2 and no sign change in (X0,X2), so X2 is a root.
            x1 = x2
            call dcopy(nrt, rx, 1, r1, 1)
            xroot = .true.
         else
            ! No sign change between X0 and X2. Replace X0 with X2.
            call dcopy(nrt, rx, 1, r0, 1)
            x0 = x2
            last = 0
            xroot = .false.
         end if
         if (abs(x1 - x0) <= hmin) xroot = .true.

      else

         ! JFLAG /= 1. Check for change in sign of R or zero at X1.
         imax = 0
         tmax = zero
         zroot = .false.
         do i = 1, nrt
            if (abs(r1(i)) > zero) then
               ! At this point, R0(i) has been checked and cannot be zero.
               if (sign(one, r0(i)) == sign(one, r1(i))) cycle
               t2 = abs(r1(i)/(r1(i) - r0(i)))
               if (t2 <= tmax) cycle
               tmax = t2
               imax = i
            else
               zroot = .true.
            end if
         end do

         if (imax == 0) then
            ! No sign change in the interval. Check for zero at right endpoint.
            if (zroot) then
               ! Zero value at X1 and no sign change in (X0,X1). Return JFLAG = 3.
               x = x1
               call dcopy(nrt, r1, 1, rx, 1)
               do i = 1, nrt
                  jroot(i) = 0
                  if (abs(r1(i)) == zero) jroot(i) = int(-sign(one, r0(i)))
               end do
               jflag = 3
            else
               ! No sign changes in this interval. Set X = X1, return JFLAG = 4.
               call dcopy(nrt, r1, 1, rx, 1)
               x = x1
               jflag = 4
            end if
            return
         end if

         ! There is a sign change. Find the first root in the interval.
         xroot = .false.
         nxlast = 0
         last = 1

      end if

      if (.not. xroot) then
         ! Not yet found: compute the next point X2, and return to the calling routine to
         ! get a value of RX = R(X).
         if (nxlast /= last) then
            alpha = one
         else if (last == 0) then
            alpha = two*alpha
         else
            alpha = half*alpha
         end if
         x2 = x1 - (x1 - x0)*r1(imax)/(r1(imax) - alpha*r0(imax))
         if (abs(x2 - x0) < half*hmin) then
            fracint = abs(x1 - x0)/hmin
            if (fracint > five) then
               fracsub = tenth
            else
               fracsub = half/fracint
            end if
            x2 = x0 + fracsub*(x1 - x0)
         end if
         if (abs(x1 - x2) < half*hmin) then
            fracint = abs(x1 - x0)/hmin
            if (fracint > five) then
               fracsub = tenth
            else
               fracsub = half/fracint
            end if
            x2 = x1 - fracsub*(x1 - x0)
         end if
         jflag = 1
         x = x2
         return
      end if

      ! Return with X1 as the root. Set JROOT. Set X = X1 and RX = R1.
      jflag = 2
      x = x1
      call dcopy(nrt, r1, 1, rx, 1)
      do i = 1, nrt
         jroot(i) = 0
         if (abs(r1(i)) == zero) then
            jroot(i) = int(-sign(one, r0(i)))
         else if (sign(one, r0(i)) /= sign(one, r1(i))) then
            jroot(i) = int(sign(one, r1(i) - r0(i)))
         end if
      end do

   end subroutine droots

end module daskr_roots
