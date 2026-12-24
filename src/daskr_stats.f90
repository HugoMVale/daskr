module daskr_stats
!! Counters of an integration (the module has another name than its type).

   use daskr_kinds, only: dp
   use iso_fortran_env, only: int64
   implicit none
   private

   public :: daskr_statistics

   type :: daskr_statistics
   !! Counters, step sizes and orders of an integration, since `start`. The counters begin
   !! again after the calculation of the initial values. They have 64 bits.
      integer(int64) :: nst = 0
         !! Number of steps taken.
      integer(int64) :: nre = 0
         !! Number of `res` calls.
      integer(int64) :: nre_precond = 0
         !! Residual evaluations of the preconditioner (not in `nre`).
      integer(int64) :: nje = 0
         !! Number of evaluations of the Jacobian or of the preconditioner (setup).
      integer(int64) :: netf = 0
         !! Number of error test failures.
      integer(int64) :: ncfn = 0
         !! Number of nonlinear convergence failures.
      integer(int64) :: ncfl = 0
         !! Number of convergence failures of the linear (Krylov) iteration.
      integer(int64) :: nni = 0
         !! Number of nonlinear iterations.
      integer(int64) :: nli = 0
         !! Number of linear (Krylov) iterations.
      integer(int64) :: nps = 0
         !! Number of preconditioner solves (`psol` calls).
      integer(int64) :: nrte = 0
         !! Number of evaluations of the root functions.
      real(dp) :: h_last = 0
         !! Step size of the last successful step. Set only by `daskr_solver%statistics`.
      real(dp) :: h_next = 0
         !! Step size of the next step. Set only by `statistics`.
      real(dp) :: tn = 0
         !! Current value of the independent variable: the point that the
         !! integration reached internally, which is not `t` if it returned by
         !! interpolation. Set only by `statistics`.
      integer :: order_last = 0
         !! Order of the last successful step. Set only by `statistics`.
      integer :: order_next = 0
         !! Order of the next step. Set only by `statistics`.
   end type daskr_statistics

end module daskr_stats
