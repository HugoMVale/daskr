module krylov_expected
!! For `make_reference.sh`: DSLVK, the Krylov method of the original DASKR, in the place
!! of the results that `test/krylov_expected.f90` reads. It solves the linear systems of
!! `test_krylov_solver` and writes the results to the file that `DASKR_EXPECTED` names.

   use iso_fortran_env, only: int64, real64
   use krylov_problem, only: chain_diagonal, chain_residual, cj, make_inputs, neq, &
      precondition, t
   implicit none
   integer, parameter :: dp = real64
   private

   public :: solve_expected

   external :: dslvk

   ! State of the case: the procedures read it
   real(dp) :: a_case = 0, d(neq) = 0
   integer :: res_fail = 0, ps_fail = 0, ps_code = 0, nres = 0, nps = 0

   integer :: unit = 0
   logical :: opened = .false.

contains

   impure subroutine solve_expected(name, maxl, kmp, nrmax, epslin, a, res_fail_at, &
                                    ps_fail_at, ps_fail_code, flags, x)
   !! Calls DSLVK, and records what it returns.
      character(len=*), intent(in) :: name
      integer, intent(in) :: maxl, kmp, nrmax
      real(dp), intent(in) :: epslin, a
      integer, intent(in) :: res_fail_at, ps_fail_at, ps_fail_code
      integer, intent(out) :: flags(6)
         !! `ires`, `ierr`, `nli`, `nps`, `ncfl`, `nre`
      real(dp), intent(out) :: x(neq)

      character(len=512) :: file
      real(dp) :: y(neq), ydot(neq), wt(neq), savr(neq), rpar(1), rhok, sqrtn
      real(dp) :: wm(neq*maxl + neq + 1 + maxl*(maxl + 1) + 2*maxl &
                     + min(1, maxl - kmp)*neq + 2*neq + 1)
      integer :: iwm(40), ipar(1), ires, ierr

      call make_inputs(y, ydot, wt, x)
      call chain_residual(a, t, y, ydot, savr)
      a_case = a
      d = chain_diagonal(a, t, y, wt, cj)
      res_fail = res_fail_at
      ps_fail = ps_fail_at
      ps_code = ps_fail_code
      nres = 0
      nps = 0
      wm = 0
      iwm = 0
      iwm(23:26) = [1, maxl, kmp, nrmax]
      iwm(29:30) = [size(wm), size(iwm)]
         ! Where the arrays of the preconditioner would begin
      rpar = 0
      ipar = 0
      ires = 0
      ierr = 0
      sqrtn = sqrt(real(neq, dp))
      call dslvk(neq, y, t, ydot, savr, x, wt, wm, iwm, res, ires, psol, ierr, cj, &
                 epslin, sqrtn, 1/sqrtn, rhok, rpar, ipar)
      flags = [ires, ierr, iwm(20), iwm(21), iwm(16), iwm(12)]
      if (nres /= iwm(12) .or. nps /= iwm(21)) error stop 'DSLVK: counters'

      if (.not. opened) then
         call get_environment_variable('DASKR_EXPECTED', file)
         open (newunit=unit, file=trim(file), status='replace', action='write')
         opened = .true.
      end if
      write (unit, '(a)') name
      write (unit, '(*(i0,1x))') flags
      write (unit, '(*(z16.16,1x))') transfer(x, 0_int64, neq)
   end subroutine solve_expected

   ! ---- The problem with the calling sequences of DASKR

   impure subroutine res(t, y, ydot, cj, delta, ires, rpar, ipar)
      real(dp), intent(in) :: t, y(neq), ydot(neq), cj
      real(dp), intent(out) :: delta(neq)
      integer, intent(inout) :: ires
      real(dp), intent(inout) :: rpar(*)
      integer, intent(inout) :: ipar(*)
      nres = nres + 1
      if (nres == res_fail) ires = -1
      call chain_residual(a_case, t, y, ydot, delta)
   end subroutine res

   impure subroutine psol(n, t, y, ydot, savr, wk, cj, wght, rwp, iwp, b, epslin, ierr, &
                          rpar, ipar)
      integer, intent(in) :: n
      real(dp), intent(in) :: t, y(*), ydot(*), savr(*), cj, wght(neq), epslin
      real(dp), intent(inout) :: wk(*), rwp(*), b(neq), rpar(*)
      integer, intent(inout) :: iwp(*), ierr, ipar(*)
      nps = nps + 1
      call precondition(d, wght, b)
      if (nps == ps_fail) ierr = ps_code
   end subroutine psol

end module krylov_expected
