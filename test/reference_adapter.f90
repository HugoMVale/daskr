module reference_adapter
!! Runs the reference cases through the Fortran API.
!!
!! The reference cases (`reference_cases`) call the solver and the preconditioners with
!! the calling sequences of the original DASKR, because the generator of the data links
!! the original code. This module offers procedures with those calling sequences,
!! written only with `daskr_solver`, `daskr_config`, and the types of the linear solvers and
!! preconditioners:
!!
!! * `adapter_solver` (calling sequence of `ddaskr`) translates `info`, `iwork`, `rwork`,
!!   `rtol` and `atol` to a `daskr_config` at each first call (`info(1) = 0`: `initialize`
!!   and `start`, then `correct_initial` if `info(14) = 1` and `info(11) > 0`, else
!!   `solve` or `step`; the first call after `idid = 4` is a `solve` or `step` of the
!!   same solver). At a continuation (`info(1) = 1`) it applies what the case changes
!!   between calls: `info(3)` (`solve` or `step`), `info(4)` and `rwork(1)` (`tstop`),
!!   `info(7)` and `rwork(2)` (`set_max_step`), `iwork(3)` (`set_max_order`). After a
!!   call it writes back `t`, `y`, `yprime`, `idid` (the code of the status), `jroot`,
!!   `info(1)` (`0` after `idid = 4`, `1` after any other return, `-1` after illegal
!!   input), the counters `iwork(11:16, 19:21, 36)`, `iwork(7:8)` and `rwork(3:4, 7)`
!!   (from `statistics`), and the tolerances (from `tolerances`).
!! * The callbacks of the case have the legacy calling sequence and use `rpar` and `ipar`:
!!   the adapter keeps copies of them (`rpar_m`, `ipar_m`, of the lengths that
!!   `run_case` allocates) for the callbacks of the new API, copied in and out at each
!!   call.
!! * The preconditioner procedures (`adapter_banja`, `adapter_banps`, `adapter_spsetup`,
!!   ...) have the calling sequences of the legacy ones, and use `banded_preconditioner`,
!!   `ilu_preconditioner`, `rbd_preconditioner` and `rbg_preconditioner`. The objects live
!!   in module variables (reset by `adapter_spsetup`, `adapter_rbdset`, `adapter_rbgset`,
!!   and, for the banded one, at each first call of the solver).
!!
!! What the new API does not have is not translated: the lengths `lrw` and `liw` (a case
!! that tests a work array that is too short cannot be expressed), and the values that
!! DASKR writes back to `iwork(17:18)`, `iwork(32:35)` and `rwork(14:15)`.
!!
!! Known difference of semantics: in the legacy calling sequence a preconditioner setup
!! reports a failure of `res` with `ires = -1`, which the solver counts as a failure of
!! `res` (`idid = -10`); `setup` of a preconditioner has only `ierr`, and a positive value is
!! a failure of the preconditioner (`idid = -5`). The adapter passes `ires = -1` as
!! `ierr = 1`.

   use iso_c_binding, only: c_ptr
   use iso_fortran_env, only: real64
   use reference_cases, only: leg_res_t, leg_jac_t, leg_pjac_t, leg_psol_t, leg_rt_t, &
                              leg_rblock_t
   use daskr, only: daskr_solver, daskr_config, daskr_status, daskr_statistics, &
                    DASKR_ILLEGAL_INPUT, DASKR_INITIAL_CONDITIONS, &
                    base_linear_solver, base_preconditioner, newton_system, &
                    dense_solver, banded_solver, krylov_solver, &
                    banded_preconditioner, ilu_options, ilu_preconditioner, &
                    rbd_preconditioner, rbg_preconditioner
   implicit none
   integer, parameter :: dp = real64
   private

   public :: adapter_solver, adapter_solver_kry
   public :: adapter_banja, adapter_banps
   public :: adapter_spsetup, adapter_jacilu, adapter_psolilu
   public :: adapter_rbdset, adapter_rbdja, adapter_rbdps
   public :: adapter_rbgset, adapter_rbgja, adapter_rbgps

   integer, parameter :: nrpar_min = 16, nipar = 64    ! lengths of `rpar`, `ipar`

   ! The solver and the callbacks of the case being run
   type(daskr_solver) :: solver
   logical :: ready = .false.             ! `solver` is initialized and started
   logical :: after_ic = .false.          ! the last return was `idid = 4`
   integer :: maxord_now = 5
   procedure(leg_res_t), pointer :: res_p => null()
   ! The same `jac` of DASKR, with the arguments of the direct or of the Krylov method
   procedure(leg_jac_t), pointer :: jac_p => null()
   procedure(leg_pjac_t), pointer :: pjac_p => null()
   procedure(leg_psol_t), pointer :: psol_p => null()
   procedure(leg_rt_t), pointer :: rt_p => null()
   real(dp), allocatable :: rpar_m(:), wk_m(:)
   integer, allocatable :: ipar_m(:)
   real(dp) :: dummy_rwp(1) = 0
   integer :: dummy_iwp(1) = 0

   type, extends(base_preconditioner) :: case_preconditioner
   !! The preconditioner of the case: calls its legacy procedures.
   contains
      procedure :: setup => case_preconditioner_setup
      procedure :: solve => case_preconditioner_solve
   end type case_preconditioner

   ! The preconditioners
   procedure(leg_rblock_t), pointer :: rblock_p => null()   ! during a setup
   type(newton_system) :: system_now      ! during a call of the above
   type(banded_preconditioner) :: bpre
   logical :: bpre_ready = .false.
   type(ilu_preconditioner) :: ipre
   type(rbd_preconditioner) :: dpre
   type(rbg_preconditioner) :: gpre
   integer :: nrb = 0                     ! size of the web problem: ns*mx*my

contains

   !--------------------------------------------------------------------------------------
   ! Solver
   !--------------------------------------------------------------------------------------

   impure subroutine adapter_solver(res, neq, t, y, yprime, tout, info, rtol, atol, &
                                    idid, rwork, lrw, iwork, liw, rpar, ipar, jac, psol, &
                                    rt, nrt, jroot)
   !! Calling sequence of `ddaskr` when `info(12) = 0`: `jac` is the dense Jacobian.
      procedure(leg_res_t) :: res
      integer, intent(in) :: neq
      real(dp), intent(inout) :: t, y(*), yprime(*)
      real(dp), intent(in) :: tout
      integer, intent(inout) :: info(20)
      real(dp), intent(inout) :: rtol(*), atol(*)
      integer, intent(out) :: idid
      real(dp), intent(inout) :: rwork(*)
      integer, intent(in) :: lrw
      integer, intent(inout) :: iwork(*)
      integer, intent(in) :: liw
      real(dp), intent(inout) :: rpar(*)
      integer, intent(inout) :: ipar(*)
      procedure(leg_jac_t) :: jac
      procedure(leg_psol_t) :: psol
      procedure(leg_rt_t) :: rt
      integer, intent(in) :: nrt
      integer, intent(inout) :: jroot(*)

      call solve_common(res, neq, t, y, yprime, tout, info, rtol, atol, idid, rwork, &
                        lrw, iwork, liw, rpar, ipar, psol, rt, nrt, jroot, jac_d=jac)
   end subroutine adapter_solver

   impure subroutine adapter_solver_kry(res, neq, t, y, yprime, tout, info, rtol, atol, &
                                        idid, rwork, lrw, iwork, liw, rpar, ipar, jac, &
                                        psol, rt, nrt, jroot)
   !! Calling sequence of `ddaskr` when `info(12) = 1`: `jac` sets up the preconditioner.
      procedure(leg_res_t) :: res
      integer, intent(in) :: neq
      real(dp), intent(inout) :: t, y(*), yprime(*)
      real(dp), intent(in) :: tout
      integer, intent(inout) :: info(20)
      real(dp), intent(inout) :: rtol(*), atol(*)
      integer, intent(out) :: idid
      real(dp), intent(inout) :: rwork(*)
      integer, intent(in) :: lrw
      integer, intent(inout) :: iwork(*)
      integer, intent(in) :: liw
      real(dp), intent(inout) :: rpar(*)
      integer, intent(inout) :: ipar(*)
      procedure(leg_pjac_t) :: jac
      procedure(leg_psol_t) :: psol
      procedure(leg_rt_t) :: rt
      integer, intent(in) :: nrt
      integer, intent(inout) :: jroot(*)

      call solve_common(res, neq, t, y, yprime, tout, info, rtol, atol, idid, rwork, &
                        lrw, iwork, liw, rpar, ipar, psol, rt, nrt, jroot, jac_k=jac)
   end subroutine adapter_solver_kry

   impure subroutine solve_common(res, neq, t, y, yprime, tout, info, rtol, atol, idid, &
                                  rwork, lrw, iwork, liw, rpar, ipar, psol, rt, nrt, &
                                  jroot, jac_d, jac_k)
      procedure(leg_res_t) :: res
      integer, intent(in) :: neq
      real(dp), intent(inout) :: t, y(*), yprime(*)
      real(dp), intent(in) :: tout
      integer, intent(inout) :: info(20)
      real(dp), intent(inout) :: rtol(*), atol(*)
      integer, intent(out) :: idid
      real(dp), intent(inout) :: rwork(*)
      integer, intent(in) :: lrw
      integer, intent(inout) :: iwork(*)
      integer, intent(in) :: liw
      real(dp), intent(inout) :: rpar(*)
      integer, intent(inout) :: ipar(*)
      procedure(leg_psol_t) :: psol
      procedure(leg_rt_t) :: rt
      integer, intent(in) :: nrt
      integer, intent(inout) :: jroot(*)
      procedure(leg_jac_t), optional :: jac_d
      procedure(leg_pjac_t), optional :: jac_k

      type(daskr_status) :: status
      real(dp) :: tl, yl(neq), ydl(neq)
      integer :: jr(nrt), nrpar

      idid = 0
      if (info(1) == -1) return

      ! Callbacks, and copies of `rpar` and `ipar`
      res_p => res
      jac_p => null()
      pjac_p => null()
      if (present(jac_d)) jac_p => jac_d
      if (present(jac_k)) pjac_p => jac_k
      psol_p => psol
      rt_p => rt
      nrpar = max(neq, nrpar_min)
      if (.not. allocated(rpar_m)) then
         allocate (rpar_m(nrpar), ipar_m(nipar), wk_m(neq))
      else if (size(rpar_m) /= nrpar .or. size(wk_m) /= neq) then
         deallocate (rpar_m, ipar_m, wk_m)
         allocate (rpar_m(nrpar), ipar_m(nipar), wk_m(neq))
      end if
      rpar_m = rpar(1:nrpar)
      ipar_m = ipar(1:nipar)

      tl = t
      yl = y(1:neq)
      ydl = yprime(1:neq)
      jr = 0

      if (info(1) == 0 .and. after_ic .and. ready) then
         ! The call after `idid = 4` (`info(1)` stays 0, `info(11)` is 0 now): the next
         ! first call of the solver, which does not compute the initial values again
         call advance(neq, tl, yl, ydl, tout, info, rwork, jr, status)
      else if (info(1) == 0) then
         bpre_ready = .false.
         call first_call(neq, nrt, tl, yl, ydl, tout, info, rtol, atol, rwork, iwork, &
                         jr, status)
      else
         call continuation(neq, tl, yl, ydl, tout, info, rwork, iwork, jr, status)
      end if

      idid = status%code
      after_ic = (idid == DASKR_INITIAL_CONDITIONS)
      if (idid /= DASKR_ILLEGAL_INPUT) then
         t = tl
         y(1:neq) = yl
         yprime(1:neq) = ydl
         if (nrt > 0) jroot(1:nrt) = jr
         info(1) = merge(0, 1, idid == DASKR_INITIAL_CONDITIONS)
         call write_back(neq, info, rtol, atol, rwork, iwork)
      else if (info(1) == 0) then
         info(1) = -1
      end if
      rpar(1:nrpar) = rpar_m
      ipar(1:nipar) = ipar_m
   end subroutine solve_common

   impure subroutine first_call(neq, nrt, t, y, ydot, tout, info, rtol, atol, rwork, &
                                iwork, jr, status)
   !! `initialize` and `start`, then the first call of the integration.
      integer, intent(in) :: neq, nrt
      real(dp), intent(inout) :: t, y(neq), ydot(neq)
      real(dp), intent(in) :: tout
      integer, intent(in) :: info(20)
      real(dp), intent(in) :: rtol(*), atol(*), rwork(*)
      integer, intent(in) :: iwork(*)
      integer, intent(inout) :: jr(:)
      type(daskr_status), intent(out) :: status

      type(daskr_config) :: config
      type(krylov_solver) :: krylov
      type(case_preconditioner) :: pre
      class(base_linear_solver), allocatable :: linear_solver
      type(banded_solver) :: banded
      type(dense_solver) :: dense
      integer :: lid

      ready = .false.

      ! Tolerances
      if (info(2) == 0) then
         config%rtol = rtol(1:1)
         config%atol = atol(1:1)
      else
         config%rtol = rtol(1:neq)
         config%atol = atol(1:neq)
      end if

      ! Linear solver
      if (info(12) == 1) then
         pre%has_setup = info(15) == 1
         krylov = krylov_solver(pre)
         if (info(13) == 1) then
            krylov%max_dimension = iwork(24)
            krylov%orthogonalization = iwork(25)
            krylov%max_restarts = iwork(26)
            krylov%tolerance = rwork(10)
         end if
         allocate (linear_solver, source=krylov)
      else if (info(6) == 1) then
         banded%ml = iwork(1)
         banded%mu = iwork(2)
         if (info(5) == 1) banded%jac => adapter_jac
         allocate (linear_solver, source=banded)
      else
         if (info(5) == 1) dense%jac => adapter_jac
         allocate (linear_solver, source=dense)
      end if

      if (info(7) == 1) config%hmax = rwork(2)
      if (info(8) == 1) config%h0 = rwork(3)
      if (info(9) == 1) config%max_order = iwork(3)
      maxord_now = config%max_order

      ! Constraints
      lid = 40
      if (info(10) == 1 .or. info(10) == 3) then
         config%constraints = iwork(41:40 + neq)
         lid = 40 + neq
      end if
      config%nonnegative = (info(10) == 2 .or. info(10) == 3)

      ! Initial conditions and algebraic components
      config%initial_conditions = info(11)
      config%exclude_algebraic = (info(16) == 1)
      if (info(11) == 1 .or. info(16) == 1) then
         config%algebraic = iwork(lid + 1:lid + neq) < 0
      end if
      if (info(17) == 1 .and. info(11) > 0) then
         config%initial_max_iterations = iwork(32)
         config%initial_max_jacobians = iwork(33)
         config%initial_max_h = iwork(34)
         config%initial_line_search = (iwork(35) == 0)
         config%initial_step_tolerance = rwork(14)
         config%initial_newton_factor = rwork(15)
      end if

      status = solver%initialize(adapter_res, neq, config, roots=adapter_roots, &
                                 nroots=nrt, linear_solver=linear_solver)
      if (status%code /= 0) return
      status = solver%start(t, y, ydot)
      if (status%code /= 0) return
      ready = .true.

      if (info(14) == 1 .and. info(11) > 0) then
         ! (`t` does not change; `info(14)` is ignored if `info(11) = 0`)
         if (info(4) == 1) then
            status = solver%correct_initial(tout, y, ydot, tstop=rwork(1))
         else
            status = solver%correct_initial(tout, y, ydot)
         end if
      else
         call advance(neq, t, y, ydot, tout, info, rwork, jr, status)
      end if
   end subroutine first_call

   impure subroutine continuation(neq, t, y, ydot, tout, info, rwork, iwork, jr, status)
   !! The changes that the case makes between calls, then the call.
      integer, intent(in) :: neq
      real(dp), intent(inout) :: t, y(neq), ydot(neq)
      real(dp), intent(in) :: tout
      integer, intent(in) :: info(20)
      real(dp), intent(in) :: rwork(*)
      integer, intent(in) :: iwork(*)
      integer, intent(inout) :: jr(:)
      type(daskr_status), intent(out) :: status

      if (.not. ready) then
         status = daskr_status(DASKR_ILLEGAL_INPUT, 0)
         return
      end if
      status = solver%set_max_step(merge(rwork(2), 0.0_dp, info(7) == 1))
      if (status%code /= 0) return
      if (info(9) == 1 .and. iwork(3) /= maxord_now) then
         status = solver%set_max_order(iwork(3))
         if (status%code /= 0) return
         maxord_now = iwork(3)
      end if
      call advance(neq, t, y, ydot, tout, info, rwork, jr, status)
   end subroutine continuation

   impure subroutine advance(neq, t, y, ydot, tout, info, rwork, jr, status)
   !! `solve` or `step`, with or without `tstop`.
      integer, intent(in) :: neq
      real(dp), intent(inout) :: t, y(neq), ydot(neq)
      real(dp), intent(in) :: tout
      integer, intent(in) :: info(20)
      real(dp), intent(in) :: rwork(*)
      integer, intent(inout) :: jr(:)
      type(daskr_status), intent(out) :: status

      if (info(3) == 1) then
         if (info(4) == 1) then
            status = solver%step(tout, t, y, ydot, tstop=rwork(1), roots=jr)
         else
            status = solver%step(tout, t, y, ydot, roots=jr)
         end if
      else
         if (info(4) == 1) then
            status = solver%solve(tout, t, y, ydot, tstop=rwork(1), roots=jr)
         else
            status = solver%solve(tout, t, y, ydot, roots=jr)
         end if
      end if
   end subroutine advance

   pure subroutine write_back(neq, info, rtol, atol, rwork, iwork)
   !! Counters, step sizes, orders and tolerances, where DASKR has them.
      integer, intent(in) :: neq
      integer, intent(in) :: info(20)
      real(dp), intent(inout) :: rtol(*), atol(*), rwork(*)
      integer, intent(inout) :: iwork(*)

      type(daskr_statistics) :: s
      real(dp), allocatable :: r(:), a(:)

      s = solver%statistics()
      iwork(11) = int(s%nst)
      iwork(12) = int(s%nre)
      iwork(13) = int(s%nje)
      iwork(14) = int(s%netf)
      iwork(15) = int(s%ncfn)
      iwork(16) = int(s%ncfl)
      iwork(19) = int(s%nni)
      iwork(20) = int(s%nli)
      iwork(21) = int(s%nps)
      iwork(36) = int(s%nrte)
      iwork(7) = s%order_next
      iwork(8) = s%order_last
      rwork(3) = s%h_next
      rwork(4) = s%tn
      rwork(7) = s%h_last
      call solver%tolerances(r, a)
      if (size(r) == 0) return
      if (info(2) == 0) then
         rtol(1) = r(1)
         atol(1) = a(1)
      else
         rtol(1:neq) = r
         atol(1:neq) = a
      end if
   end subroutine write_back

   !--------------------------------------------------------------------------------------
   ! Callbacks of the new API, which call those of the case
   !--------------------------------------------------------------------------------------

   impure subroutine adapter_res(neq, t, y, ydot, cj, delta, ierr, data)
      integer, intent(in) :: neq
      real(dp), intent(in) :: t, y(neq), ydot(neq), cj
      real(dp), intent(out) :: delta(neq)
      integer, intent(inout) :: ierr
      type(c_ptr), value :: data

      integer :: ires

      ires = 0
      call res_p(t, y, ydot, cj, delta, ires, rpar_m, ipar_m)
      ierr = ires_to_ierr(ires)
   end subroutine adapter_res

   impure subroutine adapter_jac(neq, t, y, ydot, cj, ldpd, pd, ierr, data)
      integer, intent(in) :: neq
      real(dp), intent(in) :: t, y(neq), ydot(neq), cj
      integer, intent(in) :: ldpd
      real(dp), intent(inout) :: pd(ldpd, neq)
      integer, intent(inout) :: ierr
      type(c_ptr), value :: data

      call jac_p(t, y, ydot, pd, cj, rpar_m, ipar_m)
   end subroutine adapter_jac

   impure subroutine case_preconditioner_setup(self, system, ierr)
      class(case_preconditioner), intent(inout) :: self
      type(newton_system), intent(inout) :: system
      integer, intent(out) :: ierr

      integer :: ires, ier
      real(dp) :: yl(system%neq), ydl(system%neq), sl(system%neq)

      ierr = 0
      ires = 0
      ier = 0
      yl = system%y
      ydl = system%ydot
      sl = system%residual
      system_now = system
      call pjac_p(res_p, ires, system%neq, system%t, yl, ydl, system%weights, sl, wk_m, &
                  system%h, system%cj, dummy_rwp, dummy_iwp, ier, rpar_m, ipar_m)
      if (ires < 0) then
         ierr = ires_to_ierr(ires)
      else if (ier /= 0) then
         ierr = abs(ier)
      end if
   end subroutine case_preconditioner_setup

   impure subroutine case_preconditioner_solve(self, system, b, ierr)
      class(case_preconditioner), intent(inout) :: self
      type(newton_system), intent(inout) :: system
      real(dp), intent(inout) :: b(system%neq)
      integer, intent(out) :: ierr

      ierr = 0
      system_now = system
      call psol_p(system%neq, system%t, system%y, system%ydot, system%residual, wk_m, &
                  system%cj, system%weights, dummy_rwp, dummy_iwp, b, system%tolerance, &
                  ierr, rpar_m, ipar_m)
   end subroutine case_preconditioner_solve

   impure subroutine adapter_roots(neq, t, y, ydot, nroots, rval, ierr, data)
      integer, intent(in) :: neq, nroots
      real(dp), intent(in) :: t, y(neq), ydot(neq)
      real(dp), intent(out) :: rval(nroots)
      integer, intent(inout) :: ierr
      type(c_ptr), value :: data

      call rt_p(neq, t, y, ydot, nroots, rval, rpar_m, ipar_m)
   end subroutine adapter_roots

   pure function ires_to_ierr(ires) result(ierr)
   !! `ierr` of the new API for an `ires` of DASKR: `-1` is recoverable, `-2` stops.
      integer, intent(in) :: ires
      integer :: ierr

      if (ires == -1) then
         ierr = 1
      else if (ires < -1) then
         ierr = -1
      else
         ierr = 0
      end if
   end function ires_to_ierr

   pure subroutine setup_result(ierr, ires, ierr_pjac)
   !! The `ires` and `ierr_pjac` of the legacy calling sequence, from the `ierr` of
   !! `setup`: a negative value stops the integration.
      integer, intent(in) :: ierr
      integer, intent(out) :: ires, ierr_pjac

      ires = 0
      if (ierr < 0) ires = -2
      ierr_pjac = ierr
   end subroutine setup_result

   !--------------------------------------------------------------------------------------
   ! Preconditioners, with the legacy calling sequences
   !--------------------------------------------------------------------------------------

   impure subroutine adapter_banja(res, ires, neq, t, y, ydot, rewt, savr, wk, h, cj, &
                                   rwp, iwp, ierr_pjac, rpar, ipar)
      procedure(leg_res_t) :: res
      integer, intent(inout) :: ires
      integer, intent(in) :: neq
      real(dp), intent(in) :: t, y(neq), ydot(neq), rewt(neq), savr(neq), h, cj
      real(dp), intent(inout) :: wk(neq), rwp(*), rpar(*)
      integer, intent(inout) :: iwp(*), ierr_pjac, ipar(*)

      integer :: ierr, ierr_init

      if (.not. bpre_ready) then
         bpre = banded_preconditioner(ipar(1), ipar(2))
         call bpre%initialize(neq, ierr_init)
         bpre_ready = (ierr_init == 0)
      end if
      call bpre%setup(system_now, ierr)
      call setup_result(ierr, ires, ierr_pjac)
   end subroutine adapter_banja

   impure subroutine adapter_banps(neq, t, y, ydot, savr, wk, cj, wght, rwp, iwp, b, &
                                 epslin, ierr, rpar, ipar)
      integer, intent(in) :: neq
      real(dp), intent(in) :: t, y(neq), ydot(neq), savr(neq), cj, wght(neq), epslin
      real(dp), intent(inout) :: wk(neq), rwp(*), b(neq), rpar(*)
      integer, intent(inout) :: iwp(*), ierr, ipar(*)

      call bpre%solve(system_now, b, ierr)
   end subroutine adapter_banps

   impure subroutine adapter_spsetup(neq, lrwp, liwp, rpar, ipar, ierr, lrwp_min, &
                                     liwp_min)
   !! Sets up the ILU preconditioner from the options in `ipar` and `rpar`, as the legacy
   !! `setup_ilupre`. The minimum lengths are not needed: they are returned as zero.
      integer, intent(in) :: neq, lrwp, liwp
      real(dp), intent(in) :: rpar(*)
      integer, intent(in) :: ipar(*)
      integer, intent(out) :: ierr, lrwp_min, liwp_min

      type(ilu_options) :: o

      o%ml = ipar(1)
      o%mu = ipar(2)
      o%lenpfac = ipar(3)
      o%lenplufac = ipar(4)
      o%method = ipar(5)
      o%lfil = ipar(6)
      o%reorder = (ipar(7) == 1)
      o%row_norm = (ipar(8) == 1)
      o%norm_type = ipar(9)
      o%scale_columns = (ipar(11) == 1)
      o%tolilut = rpar(1)
      o%permtol = rpar(2)
      ipre = ilu_preconditioner(o)
      ierr = ipre%check(neq)
      if (ierr == 0) call ipre%initialize(neq, ierr)
      lrwp_min = 0
      liwp_min = 0
   end subroutine adapter_spsetup

   impure subroutine adapter_jacilu(res, ires, neq, t, y, ydot, rewt, savr, wk, h, cj, &
                                    rwp, iwp, ierr_pjac, rpar, ipar)
      procedure(leg_res_t) :: res
      integer, intent(inout) :: ires
      integer, intent(in) :: neq
      real(dp), intent(in) :: t, y(neq), ydot(neq), rewt(neq), savr(neq), h, cj
      real(dp), intent(inout) :: wk(neq), rwp(*), rpar(*)
      integer, intent(inout) :: iwp(*), ierr_pjac, ipar(*)

      integer :: ierr

      call ipre%setup(system_now, ierr)
      call setup_result(ierr, ires, ierr_pjac)
   end subroutine adapter_jacilu

   impure subroutine adapter_psolilu(neq, t, y, ydot, savr, wk, cj, wght, rwp, iwp, b, &
                                     epslin, ierr, rpar, ipar)
      integer, intent(in) :: neq
      real(dp), intent(in) :: t, y(neq), ydot(neq), savr(neq), cj, wght(neq), epslin
      real(dp), intent(inout) :: wk(neq), rwp(*), b(neq), rpar(*)
      integer, intent(inout) :: iwp(*), ierr, ipar(*)

      call ipre%solve(system_now, b, ierr)
   end subroutine adapter_psolilu

   impure subroutine adapter_rbdset(mx, my, ns, nsd, lid, iwork)
      integer, intent(in) :: mx, my, ns, nsd, lid
      integer, intent(inout) :: iwork(*)

      integer :: ierr

      nrb = ns*mx*my
      dpre = rbd_preconditioner(mx, my, ns, nsd, adapter_rblock)
      call dpre%initialize(nrb, ierr)
      iwork(27) = ns*ns*mx*my
      iwork(28) = ns*mx*my
      call set_id(mx*my, ns, nsd, lid, iwork)
   end subroutine adapter_rbdset

   impure subroutine adapter_rbgset(mx, my, ns, nsd, nxg, nyg, lid, iwork)
      integer, intent(in) :: mx, my, ns, nsd, nxg, nyg, lid
      integer, intent(inout) :: iwork(*)

      integer :: ierr

      nrb = ns*mx*my
      gpre = rbg_preconditioner(mx, my, ns, nsd, nxg, nyg, adapter_rblock)
      call gpre%initialize(nrb, ierr)
      iwork(27) = ns*ns*nxg*nyg
      iwork(28) = ns*nxg*nyg
      call set_id(mx*my, ns, nsd, lid, iwork)
   end subroutine adapter_rbgset

   impure subroutine adapter_rblock(ns, t, jx, jy, uxy, rxy, ierr, data)
   !! Calls the `rblock` that the setup of the case received.
      integer, intent(in) :: ns
      real(dp), intent(in) :: t
      integer, intent(in) :: jx, jy
      real(dp), intent(in) :: uxy(ns)
      real(dp), intent(out) :: rxy(ns)
      integer, intent(inout) :: ierr
      type(c_ptr), value :: data

      call rblock_p(t, jx, jy, uxy, rxy)
   end subroutine adapter_rblock

   pure subroutine set_id(npoints, ns, nsd, lid, iwork)
   !! `iwork(lid + 1:)`: `1` for the first `nsd` of the `ns` components of each point of
   !! the mesh (differential), `-1` for the others (algebraic). Not if `lid = 0`.
      integer, intent(in) :: npoints, ns, nsd, lid
      integer, intent(inout) :: iwork(*)

      integer :: i, k

      if (lid == 0) return
      do k = 0, npoints - 1
         do i = 1, ns
            iwork(lid + k*ns + i) = merge(1, -1, i <= nsd)
         end do
      end do
   end subroutine set_id

   impure subroutine adapter_rbdja(t, u, r0, rblock, wk, rewt, cj, bd, ipbd, ierr)
      real(dp), intent(in) :: t, u(*), r0(*), rewt(*), cj
      procedure(leg_rblock_t) :: rblock
      real(dp), intent(inout) :: wk(*), bd(*)
      integer, intent(inout) :: ipbd(*), ierr

      rblock_p => rblock
      call dpre%factorize(system_now, r0(1:nrb), ierr)
   end subroutine adapter_rbdja

   impure subroutine adapter_rbdps(b, bd, ipbd)
      real(dp), intent(inout) :: b(*), bd(*)
      integer, intent(inout) :: ipbd(*)

      integer :: ierr

      call dpre%solve(system_now, b(1:nrb), ierr)
   end subroutine adapter_rbdps

   impure subroutine adapter_rbgja(t, u, r0, rblock, wk, rewt, cj, bd, ipbd, ierr)
      real(dp), intent(in) :: t, u(*), r0(*), rewt(*), cj
      procedure(leg_rblock_t) :: rblock
      real(dp), intent(inout) :: wk(*), bd(*)
      integer, intent(inout) :: ipbd(*), ierr

      rblock_p => rblock
      call gpre%factorize(system_now, r0(1:nrb), ierr)
   end subroutine adapter_rbgja

   impure subroutine adapter_rbgps(b, bd, ipbd)
      real(dp), intent(inout) :: b(*), bd(*)
      integer, intent(inout) :: ipbd(*)

      integer :: ierr

      call gpre%solve(system_now, b(1:nrb), ierr)
   end subroutine adapter_rbgps

end module reference_adapter
