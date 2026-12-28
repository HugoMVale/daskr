module capi_layout
!! The layout, seen by the Fortran compiler, of the `bind(C)` types of `daskr_capi`
!! (`config_c`, `statistics_c`, ...), for `c/test/test_layout.c`, which
!! compares it with the layout of the structures of the header, member by member. A
!! difference is a break of the ABI.

   use iso_c_binding, only: c_int, c_intptr_t, c_loc, c_ptr
   use daskr_capi, only: config_c, ilu_options_c, krylov_options_c, newton_system_c, &
      preconditioner_functions_c, solver_functions_c, sparse_functions_c, sparse_matrix_c, &
      matrix_c, matrix_functions_c, statistics_c
   use daskr, only: &
      DASKR_ILLEGAL_NONE, DASKR_ILLEGAL_NEQ, DASKR_ILLEGAL_MAX_ORDER, &
      DASKR_ILLEGAL_RTOL, DASKR_ILLEGAL_ATOL, DASKR_ILLEGAL_TOL_ZERO, &
      DASKR_ILLEGAL_TSTOP_BEHIND_TOUT, DASKR_ILLEGAL_HMAX, DASKR_ILLEGAL_TOUT_BEHIND_T, &
      DASKR_ILLEGAL_H0, DASKR_ILLEGAL_WEIGHT, DASKR_ILLEGAL_TOUT_TOO_CLOSE, &
      DASKR_ILLEGAL_TSTOP_BEHIND_T, DASKR_ILLEGAL_ML, DASKR_ILLEGAL_MU, &
      DASKR_ILLEGAL_TOUT_EQUAL_T, DASKR_ILLEGAL_KRYLOV_MAX_DIMENSION, &
      DASKR_ILLEGAL_KRYLOV_ORTHOGONALIZATION, DASKR_ILLEGAL_KRYLOV_MAX_RESTARTS, &
      DASKR_ILLEGAL_KRYLOV_TOLERANCE, DASKR_ILLEGAL_ALGEBRAIC, &
      DASKR_ILLEGAL_IC_CONTROLS, DASKR_ILLEGAL_CONSTRAINTS, &
      DASKR_ILLEGAL_Y_CONSTRAINTS, DASKR_ILLEGAL_NROOTS, DASKR_ILLEGAL_ROOTS_TOO_CLOSE, &
      DASKR_ILLEGAL_NOT_INITIALIZED, DASKR_ILLEGAL_NOT_STARTED, DASKR_ILLEGAL_CALLBACK, &
      DASKR_ILLEGAL_SIZE, DASKR_ILLEGAL_OPTION, DASKR_ILLEGAL_IC_AFTER_STEP, &
      DASKR_ILLEGAL_LINEAR_SOLVER, DASKR_ILLEGAL_PRECONDITIONER, &
      DASKR_ILLEGAL_AFTER_FAILURE, DASKR_ILLEGAL_NOT_FINITE, &
      DASKR_ILLEGAL_REENTRANT_CALL, DASKR_ILLEGAL_ORDER_CHANGE
   implicit none
   private

   public :: layout_config, layout_statistics, layout_krylov_options, &
      layout_ilu_options, layout_newton_system, layout_solver_functions, &
      layout_preconditioner_functions, layout_sparse_matrix, layout_sparse_functions, &
      layout_matrix, layout_matrix_functions, illegal_reasons

contains

   impure function illegal_reasons(values, cap) &
      bind(C, name='daskr_test_illegal_reasons') result(n)
   !! Values of the constants `DASKR_ILLEGAL_*`, in the order of the header: `n` values,
   !! or 0 if `cap` is too small.
      integer(c_int), intent(out) :: values(*)
      integer(c_int), value :: cap
      integer(c_int) :: n

      integer, parameter :: reasons(*) = [ &
         DASKR_ILLEGAL_NONE, DASKR_ILLEGAL_NEQ, DASKR_ILLEGAL_MAX_ORDER, &
         DASKR_ILLEGAL_RTOL, DASKR_ILLEGAL_ATOL, DASKR_ILLEGAL_TOL_ZERO, &
         DASKR_ILLEGAL_TSTOP_BEHIND_TOUT, DASKR_ILLEGAL_HMAX, &
         DASKR_ILLEGAL_TOUT_BEHIND_T, DASKR_ILLEGAL_H0, DASKR_ILLEGAL_WEIGHT, &
         DASKR_ILLEGAL_TOUT_TOO_CLOSE, DASKR_ILLEGAL_TSTOP_BEHIND_T, DASKR_ILLEGAL_ML, &
         DASKR_ILLEGAL_MU, DASKR_ILLEGAL_TOUT_EQUAL_T, &
         DASKR_ILLEGAL_KRYLOV_MAX_DIMENSION, DASKR_ILLEGAL_KRYLOV_ORTHOGONALIZATION, &
         DASKR_ILLEGAL_KRYLOV_MAX_RESTARTS, DASKR_ILLEGAL_KRYLOV_TOLERANCE, &
         DASKR_ILLEGAL_ALGEBRAIC, DASKR_ILLEGAL_IC_CONTROLS, DASKR_ILLEGAL_CONSTRAINTS, &
         DASKR_ILLEGAL_Y_CONSTRAINTS, DASKR_ILLEGAL_NROOTS, &
         DASKR_ILLEGAL_ROOTS_TOO_CLOSE, DASKR_ILLEGAL_NOT_INITIALIZED, &
         DASKR_ILLEGAL_NOT_STARTED, DASKR_ILLEGAL_CALLBACK, DASKR_ILLEGAL_SIZE, &
         DASKR_ILLEGAL_OPTION, DASKR_ILLEGAL_IC_AFTER_STEP, &
         DASKR_ILLEGAL_LINEAR_SOLVER, DASKR_ILLEGAL_PRECONDITIONER, &
         DASKR_ILLEGAL_AFTER_FAILURE, DASKR_ILLEGAL_NOT_FINITE, &
         DASKR_ILLEGAL_REENTRANT_CALL, DASKR_ILLEGAL_ORDER_CHANGE]

      n = 0
      if (cap < size(reasons)) return
      n = size(reasons)
      values(1:n) = reasons
   end function illegal_reasons

   pure function distance(a, b) result(d)
   !! Number of bytes from the address `a` to the address `b`.
      type(c_ptr), intent(in) :: a, b
      integer(c_int) :: d

      d = int(transfer(b, 0_c_intptr_t) - transfer(a, 0_c_intptr_t), c_int)
   end function distance

   impure function layout_config(offsets, cap) bind(C, name='daskr_test_layout_config') &
      result(n)
   !! Offsets of the members of `config_c` in bytes, in the order of the header, then its
   !! size (the distance between two elements of an array): `n` values, or 0 if `cap` is
   !! too small. The addresses are those that the Fortran compiler gives to the
   !! components.
      integer(c_int), intent(out) :: offsets(*)
      integer(c_int), value :: cap
      integer(c_int) :: n

      type(config_c), target :: x(2)

      n = 0
      if (cap < 20) return
      offsets(1) = distance(c_loc(x(1)), c_loc(x(1)%size))
      offsets(2) = distance(c_loc(x(1)), c_loc(x(1)%ntol))
      offsets(3) = distance(c_loc(x(1)), c_loc(x(1)%rtol))
      offsets(4) = distance(c_loc(x(1)), c_loc(x(1)%atol))
      offsets(5) = distance(c_loc(x(1)), c_loc(x(1)%hmax))
      offsets(6) = distance(c_loc(x(1)), c_loc(x(1)%h0))
      offsets(7) = distance(c_loc(x(1)), c_loc(x(1)%max_order))
      offsets(8) = distance(c_loc(x(1)), c_loc(x(1)%max_steps))
      offsets(9) = distance(c_loc(x(1)), c_loc(x(1)%nonnegative))
      offsets(10) = distance(c_loc(x(1)), c_loc(x(1)%constraints))
      offsets(11) = distance(c_loc(x(1)), c_loc(x(1)%initial_conditions))
      offsets(12) = distance(c_loc(x(1)), c_loc(x(1)%algebraic))
      offsets(13) = distance(c_loc(x(1)), c_loc(x(1)%exclude_algebraic))
      offsets(14) = distance(c_loc(x(1)), c_loc(x(1)%initial_max_iterations))
      offsets(15) = distance(c_loc(x(1)), c_loc(x(1)%initial_max_jacobians))
      offsets(16) = distance(c_loc(x(1)), c_loc(x(1)%initial_max_h))
      offsets(17) = distance(c_loc(x(1)), c_loc(x(1)%initial_line_search))
      offsets(18) = distance(c_loc(x(1)), c_loc(x(1)%initial_newton_factor))
      offsets(19) = distance(c_loc(x(1)), c_loc(x(1)%initial_step_tolerance))
      offsets(20) = distance(c_loc(x(1)), c_loc(x(2)))
      n = 20
   end function layout_config

   impure function layout_statistics(offsets, cap) &
      bind(C, name='daskr_test_layout_statistics') result(n)
   !! Offsets of the members of `statistics_c` in bytes, in the order of the header,
   !! then its
   !! size (the distance between two elements of an array): `n` values, or 0 if `cap` is
   !! too small. The addresses are those that the Fortran compiler gives to the
   !! components.
      integer(c_int), intent(out) :: offsets(*)
      integer(c_int), value :: cap
      integer(c_int) :: n

      type(statistics_c), target :: x(2)

      n = 0
      if (cap < 17) return
      offsets(1) = distance(c_loc(x(1)), c_loc(x(1)%nst))
      offsets(2) = distance(c_loc(x(1)), c_loc(x(1)%nre))
      offsets(3) = distance(c_loc(x(1)), c_loc(x(1)%nje))
      offsets(4) = distance(c_loc(x(1)), c_loc(x(1)%netf))
      offsets(5) = distance(c_loc(x(1)), c_loc(x(1)%ncfn))
      offsets(6) = distance(c_loc(x(1)), c_loc(x(1)%ncfl))
      offsets(7) = distance(c_loc(x(1)), c_loc(x(1)%nni))
      offsets(8) = distance(c_loc(x(1)), c_loc(x(1)%nli))
      offsets(9) = distance(c_loc(x(1)), c_loc(x(1)%nps))
      offsets(10) = distance(c_loc(x(1)), c_loc(x(1)%nrte))
      offsets(11) = distance(c_loc(x(1)), c_loc(x(1)%nre_precond))
      offsets(12) = distance(c_loc(x(1)), c_loc(x(1)%h_last))
      offsets(13) = distance(c_loc(x(1)), c_loc(x(1)%h_next))
      offsets(14) = distance(c_loc(x(1)), c_loc(x(1)%tn))
      offsets(15) = distance(c_loc(x(1)), c_loc(x(1)%order_last))
      offsets(16) = distance(c_loc(x(1)), c_loc(x(1)%order_next))
      offsets(17) = distance(c_loc(x(1)), c_loc(x(2)))
      n = 17
   end function layout_statistics

   impure function layout_krylov_options(offsets, cap) &
      bind(C, name='daskr_test_layout_krylov_options') result(n)
   !! As `layout_config`, for `krylov_options_c`.
      integer(c_int), intent(out) :: offsets(*)
      integer(c_int), value :: cap
      integer(c_int) :: n

      type(krylov_options_c), target :: x(2)

      n = 0
      if (cap < 6) return
      offsets(1) = distance(c_loc(x(1)), c_loc(x(1)%size))
      offsets(2) = distance(c_loc(x(1)), c_loc(x(1)%max_dimension))
      offsets(3) = distance(c_loc(x(1)), c_loc(x(1)%orthogonalization))
      offsets(4) = distance(c_loc(x(1)), c_loc(x(1)%max_restarts))
      offsets(5) = distance(c_loc(x(1)), c_loc(x(1)%tolerance))
      offsets(6) = distance(c_loc(x(1)), c_loc(x(2)))
      n = 6
   end function layout_krylov_options

   impure function layout_ilu_options(offsets, cap) &
      bind(C, name='daskr_test_layout_ilu_options') result(n)
   !! As `layout_config`, for `ilu_options_c`.
      integer(c_int), intent(out) :: offsets(*)
      integer(c_int), value :: cap
      integer(c_int) :: n

      type(ilu_options_c), target :: x(2)

      n = 0
      if (cap < 14) return
      offsets(1) = distance(c_loc(x(1)), c_loc(x(1)%size))
      offsets(2) = distance(c_loc(x(1)), c_loc(x(1)%ml))
      offsets(3) = distance(c_loc(x(1)), c_loc(x(1)%mu))
      offsets(4) = distance(c_loc(x(1)), c_loc(x(1)%lenpfac))
      offsets(5) = distance(c_loc(x(1)), c_loc(x(1)%lenplufac))
      offsets(6) = distance(c_loc(x(1)), c_loc(x(1)%method))
      offsets(7) = distance(c_loc(x(1)), c_loc(x(1)%lfil))
      offsets(8) = distance(c_loc(x(1)), c_loc(x(1)%reorder))
      offsets(9) = distance(c_loc(x(1)), c_loc(x(1)%row_norm))
      offsets(10) = distance(c_loc(x(1)), c_loc(x(1)%norm_type))
      offsets(11) = distance(c_loc(x(1)), c_loc(x(1)%scale_columns))
      offsets(12) = distance(c_loc(x(1)), c_loc(x(1)%tolilut))
      offsets(13) = distance(c_loc(x(1)), c_loc(x(1)%permtol))
      offsets(14) = distance(c_loc(x(1)), c_loc(x(2)))
      n = 14
   end function layout_ilu_options

   impure function layout_newton_system(offsets, cap) &
      bind(C, name='daskr_test_layout_newton_system') result(n)
   !! As `layout_config`, for `newton_system_c`.
      integer(c_int), intent(out) :: offsets(*)
      integer(c_int), value :: cap
      integer(c_int) :: n

      type(newton_system_c), target :: x(2)

      n = 0
      if (cap < 14) return
      offsets(1) = distance(c_loc(x(1)), c_loc(x(1)%neq))
      offsets(2) = distance(c_loc(x(1)), c_loc(x(1)%t))
      offsets(3) = distance(c_loc(x(1)), c_loc(x(1)%cj))
      offsets(4) = distance(c_loc(x(1)), c_loc(x(1)%h))
      offsets(5) = distance(c_loc(x(1)), c_loc(x(1)%tolerance))
      offsets(6) = distance(c_loc(x(1)), c_loc(x(1)%y))
      offsets(7) = distance(c_loc(x(1)), c_loc(x(1)%ydot))
      offsets(8) = distance(c_loc(x(1)), c_loc(x(1)%residual))
      offsets(9) = distance(c_loc(x(1)), c_loc(x(1)%weights))
      offsets(10) = distance(c_loc(x(1)), c_loc(x(1)%data))
      offsets(11) = distance(c_loc(x(1)), c_loc(x(1)%iterations))
      offsets(12) = distance(c_loc(x(1)), c_loc(x(1)%preconditioner_solves))
      offsets(13) = distance(c_loc(x(1)), c_loc(x(1)%internal))
      offsets(14) = distance(c_loc(x(1)), c_loc(x(2)))
      n = 14
   end function layout_newton_system

   impure function layout_solver_functions(offsets, cap) &
      bind(C, name='daskr_test_layout_solver_functions') result(n)
   !! As `layout_config`, for `solver_functions_c`.
      integer(c_int), intent(out) :: offsets(*)
      integer(c_int), value :: cap
      integer(c_int) :: n

      type(solver_functions_c), target :: x(2)

      n = 0
      if (cap < 9) return
      offsets(1) = distance(c_loc(x(1)), c_loc(x(1)%size))
      offsets(2) = distance(c_loc(x(1)), c_loc(x(1)%iterative))
      offsets(3) = distance(c_loc(x(1)), c_loc(x(1)%tolerance))
      offsets(4) = distance(c_loc(x(1)), c_loc(x(1)%initialize))
      offsets(5) = distance(c_loc(x(1)), c_loc(x(1)%setup))
      offsets(6) = distance(c_loc(x(1)), c_loc(x(1)%solve))
      offsets(7) = distance(c_loc(x(1)), c_loc(x(1)%precondition))
      offsets(8) = distance(c_loc(x(1)), c_loc(x(1)%destroy))
      offsets(9) = distance(c_loc(x(1)), c_loc(x(2)))
      n = 9
   end function layout_solver_functions

   impure function layout_preconditioner_functions(offsets, cap) &
      bind(C, name='daskr_test_layout_preconditioner_functions') result(n)
   !! As `layout_config`, for `preconditioner_functions_c`.
      integer(c_int), intent(out) :: offsets(*)
      integer(c_int), value :: cap
      integer(c_int) :: n

      type(preconditioner_functions_c), target :: x(2)

      n = 0
      if (cap < 6) return
      offsets(1) = distance(c_loc(x(1)), c_loc(x(1)%size))
      offsets(2) = distance(c_loc(x(1)), c_loc(x(1)%initialize))
      offsets(3) = distance(c_loc(x(1)), c_loc(x(1)%setup))
      offsets(4) = distance(c_loc(x(1)), c_loc(x(1)%solve))
      offsets(5) = distance(c_loc(x(1)), c_loc(x(1)%destroy))
      offsets(6) = distance(c_loc(x(1)), c_loc(x(2)))
      n = 6
   end function layout_preconditioner_functions

   impure function layout_sparse_matrix(offsets, cap) &
      bind(C, name='daskr_test_layout_sparse_matrix') result(n)
   !! As `layout_config`, for `sparse_matrix_c`.
      integer(c_int), intent(out) :: offsets(*)
      integer(c_int), value :: cap
      integer(c_int) :: n

      type(sparse_matrix_c), target :: x(2)

      n = 0
      if (cap < 6) return
      offsets(1) = distance(c_loc(x(1)), c_loc(x(1)%neq))
      offsets(2) = distance(c_loc(x(1)), c_loc(x(1)%nnz))
      offsets(3) = distance(c_loc(x(1)), c_loc(x(1)%colptr))
      offsets(4) = distance(c_loc(x(1)), c_loc(x(1)%rowind))
      offsets(5) = distance(c_loc(x(1)), c_loc(x(1)%values))
      offsets(6) = distance(c_loc(x(1)), c_loc(x(2)))
      n = 6
   end function layout_sparse_matrix

   impure function layout_sparse_functions(offsets, cap) &
      bind(C, name='daskr_test_layout_sparse_functions') result(n)
   !! As `layout_config`, for `sparse_functions_c`.
      integer(c_int), intent(out) :: offsets(*)
      integer(c_int), value :: cap
      integer(c_int) :: n

      type(sparse_functions_c), target :: x(2)

      n = 0
      if (cap < 6) return
      offsets(1) = distance(c_loc(x(1)), c_loc(x(1)%size))
      offsets(2) = distance(c_loc(x(1)), c_loc(x(1)%initialize))
      offsets(3) = distance(c_loc(x(1)), c_loc(x(1)%factorize))
      offsets(4) = distance(c_loc(x(1)), c_loc(x(1)%solve))
      offsets(5) = distance(c_loc(x(1)), c_loc(x(1)%destroy))
      offsets(6) = distance(c_loc(x(1)), c_loc(x(2)))
      n = 6
   end function layout_sparse_functions

   impure function layout_matrix(offsets, cap) &
      bind(C, name='daskr_test_layout_matrix') result(n)
   !! As `layout_config`, for `matrix_c`.
      integer(c_int), intent(out) :: offsets(*)
      integer(c_int), value :: cap
      integer(c_int) :: n

      type(matrix_c), target :: x(2)

      n = 0
      if (cap < 7) return
      offsets(1) = distance(c_loc(x(1)), c_loc(x(1)%neq))
      offsets(2) = distance(c_loc(x(1)), c_loc(x(1)%ml))
      offsets(3) = distance(c_loc(x(1)), c_loc(x(1)%mu))
      offsets(4) = distance(c_loc(x(1)), c_loc(x(1)%ld))
      offsets(5) = distance(c_loc(x(1)), c_loc(x(1)%values))
      offsets(6) = distance(c_loc(x(1)), c_loc(x(1)%pivots))
      offsets(7) = distance(c_loc(x(1)), c_loc(x(2)))
      n = 7
   end function layout_matrix

   impure function layout_matrix_functions(offsets, cap) &
      bind(C, name='daskr_test_layout_matrix_functions') result(n)
   !! As `layout_config`, for `matrix_functions_c`.
      integer(c_int), intent(out) :: offsets(*)
      integer(c_int), value :: cap
      integer(c_int) :: n

      type(matrix_functions_c), target :: x(2)

      n = 0
      if (cap < 6) return
      offsets(1) = distance(c_loc(x(1)), c_loc(x(1)%size))
      offsets(2) = distance(c_loc(x(1)), c_loc(x(1)%initialize))
      offsets(3) = distance(c_loc(x(1)), c_loc(x(1)%factorize))
      offsets(4) = distance(c_loc(x(1)), c_loc(x(1)%solve))
      offsets(5) = distance(c_loc(x(1)), c_loc(x(1)%destroy))
      offsets(6) = distance(c_loc(x(1)), c_loc(x(2)))
      n = 6
   end function layout_matrix_functions

end module capi_layout
