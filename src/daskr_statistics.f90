module daskr_statistics
!! Counters of an integration.

   implicit none
   private

   public :: solver_statistics

   type :: solver_statistics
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
   end type solver_statistics

end module daskr_statistics
