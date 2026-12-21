module daskr_stats
!! Counters of an integration (the module has another name than its type).

   use daskr_kinds, only: dp
   implicit none
   private

   public :: daskr_statistics

   type :: daskr_statistics
   !! Counters of an integration. In the legacy driver, they are `iwork(11:16)`,
   !! `iwork(19:21)` and `iwork(36)`.
      integer :: nst = 0
         !! Number of steps taken.
      integer :: nre = 0
         !! Number of `res` calls.
      integer :: nje = 0
         !! Number of evaluations of the Jacobian or of the preconditioner (setup).
      integer :: netf = 0
         !! Number of error test failures.
      integer :: ncfn = 0
         !! Number of nonlinear convergence failures.
      integer :: ncfl = 0
         !! Number of convergence failures of the linear (Krylov) iteration.
      integer :: nni = 0
         !! Number of nonlinear iterations.
      integer :: nli = 0
         !! Number of linear (Krylov) iterations.
      integer :: nps = 0
         !! Number of preconditioner solves (`psol` calls).
      integer :: nrte = 0
         !! Number of evaluations of the root functions.
      real(dp) :: h_last = 0
         !! Step size of the last successful step (`rwork(7)` of the legacy driver).
         !! Set only by `daskr_solver%statistics`.
      real(dp) :: h_next = 0
         !! Step size of the next step (`rwork(3)`). Set only by `statistics`.
      real(dp) :: tn = 0
         !! Current value of the independent variable (`rwork(4)`): the point that the
         !! integration reached internally, which is not `t` if it returned by
         !! interpolation. Set only by `statistics`.
      integer :: order_last = 0
         !! Order of the last successful step (`iwork(8)`). Set only by `statistics`.
      integer :: order_next = 0
         !! Order of the next step (`iwork(7)`). Set only by `statistics`.
   end type daskr_statistics

end module daskr_stats
