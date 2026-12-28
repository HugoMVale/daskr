module api_options
!! The choices of a run of [[test_api]] as values, and `init`, which makes the objects and
!! calls `initialize` with them.

   use iso_c_binding, only: c_null_ptr, c_ptr
   use iso_fortran_env, only: real64
   use daskr, only: banded_solver, base_linear_solver, base_preconditioner, &
      daskr_config, daskr_solver, daskr_status, dense_solver, jac_t, krylov_solver, res_t, roots_t
   implicit none
   private

   integer, parameter :: dp = real64
   integer, parameter, public :: DENSE = 0, BANDED = 1, KRYLOV = 2

   public :: procedures_t, options_t, init

   type :: procedures_t
   !! What defines the problem.
      procedure(res_t), pointer, nopass :: res => null()
      procedure(jac_t), pointer, nopass :: jac => null()
      procedure(roots_t), pointer, nopass :: roots => null()
      class(base_preconditioner), allocatable :: preconditioner
      type(c_ptr) :: data = c_null_ptr
   end type procedures_t

   type, extends(daskr_config) :: options_t
   !! The configuration, and the choice of the linear solver.
      integer :: linear_solver = DENSE
      integer :: ml = 0, mu = 0
      integer :: max_dimension = 0, orthogonalization = 0, max_restarts = 5
      real(dp) :: tolerance = 0.05_dp
   end type options_t

contains

   impure function init(solver, p, neq, options, nroots) result(status)
      class(daskr_solver), intent(inout) :: solver
      type(procedures_t), intent(in) :: p
      integer, intent(in) :: neq
      type(options_t), intent(in) :: options
      integer, intent(in), optional :: nroots
      type(daskr_status) :: status

      class(base_linear_solver), allocatable :: linear_solver

      select case (options%linear_solver)
      case (DENSE)
         ! (Without `jac`, the default)
         if (associated(p%jac)) allocate (linear_solver, source=dense_solver(p%jac))
      case (BANDED)
         if (associated(p%jac)) then
            allocate (linear_solver, &
                      source=banded_solver(options%ml, options%mu, p%jac))
         else
            allocate (linear_solver, source=banded_solver(options%ml, options%mu))
         end if
      case default
         allocate (linear_solver, source= &
                   krylov_solver(p%preconditioner, options%max_dimension, &
                                 options%orthogonalization, options%max_restarts, &
                                 options%tolerance))
      end select
      if (associated(p%roots)) then
         status = solver%initialize(p%res, neq, options%daskr_config, p%roots, &
                                    or_zero(nroots), linear_solver, p%data)
      else
         status = solver%initialize(p%res, neq, options%daskr_config, nroots=nroots, &
                                    linear_solver=linear_solver, data=p%data)
      end if
   end function init

   pure function or_zero(nroots) result(n)
      integer, intent(in), optional :: nroots
      integer :: n
      n = 0
      if (present(nroots)) n = nroots
   end function or_zero

end module api_options
