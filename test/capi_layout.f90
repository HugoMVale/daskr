module capi_layout
!! The layout, seen by the Fortran compiler, of the `bind(C)` types of `daskr_capi`
!! (`config_c`, `statistics_c`, `callbacks_c`), for `c/test/test_layout.c`, which
!! compares it with the layout of the structures of the header, member by member. A
!! difference is a break of the ABI.

   use, intrinsic :: iso_c_binding, only: c_int, c_intptr_t, c_loc, c_ptr
   use daskr_capi, only: config_c, statistics_c, callbacks_c
   implicit none
   private

   public :: layout_config, layout_statistics, layout_callbacks

contains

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
      if (cap < 39) return
      offsets(1) = distance(c_loc(x(1)), c_loc(x(1)%ntol))
      offsets(2) = distance(c_loc(x(1)), c_loc(x(1)%rtol))
      offsets(3) = distance(c_loc(x(1)), c_loc(x(1)%atol))
      offsets(4) = distance(c_loc(x(1)), c_loc(x(1)%linear_solver))
      offsets(5) = distance(c_loc(x(1)), c_loc(x(1)%ml))
      offsets(6) = distance(c_loc(x(1)), c_loc(x(1)%mu))
      offsets(7) = distance(c_loc(x(1)), c_loc(x(1)%hmax))
      offsets(8) = distance(c_loc(x(1)), c_loc(x(1)%h0))
      offsets(9) = distance(c_loc(x(1)), c_loc(x(1)%max_order))
      offsets(10) = distance(c_loc(x(1)), c_loc(x(1)%max_steps))
      offsets(11) = distance(c_loc(x(1)), c_loc(x(1)%nonnegative))
      offsets(12) = distance(c_loc(x(1)), c_loc(x(1)%constraints))
      offsets(13) = distance(c_loc(x(1)), c_loc(x(1)%initial_conditions))
      offsets(14) = distance(c_loc(x(1)), c_loc(x(1)%algebraic))
      offsets(15) = distance(c_loc(x(1)), c_loc(x(1)%exclude_algebraic))
      offsets(16) = distance(c_loc(x(1)), c_loc(x(1)%initial_max_iterations))
      offsets(17) = distance(c_loc(x(1)), c_loc(x(1)%initial_max_jacobians))
      offsets(18) = distance(c_loc(x(1)), c_loc(x(1)%initial_max_h))
      offsets(19) = distance(c_loc(x(1)), c_loc(x(1)%initial_line_search))
      offsets(20) = distance(c_loc(x(1)), c_loc(x(1)%initial_newton_factor))
      offsets(21) = distance(c_loc(x(1)), c_loc(x(1)%initial_step_tolerance))
      offsets(22) = distance(c_loc(x(1)), c_loc(x(1)%krylov_max_dimension))
      offsets(23) = distance(c_loc(x(1)), c_loc(x(1)%krylov_orthogonalization))
      offsets(24) = distance(c_loc(x(1)), c_loc(x(1)%krylov_max_restarts))
      offsets(25) = distance(c_loc(x(1)), c_loc(x(1)%krylov_tolerance))
      offsets(26) = distance(c_loc(x(1)), c_loc(x(1)%preconditioner))
      offsets(27) = distance(c_loc(x(1)), c_loc(x(1)%precond_ml))
      offsets(28) = distance(c_loc(x(1)), c_loc(x(1)%precond_mu))
      offsets(29) = distance(c_loc(x(1)), c_loc(x(1)%ilu_method))
      offsets(30) = distance(c_loc(x(1)), c_loc(x(1)%ilu_lenpfac))
      offsets(31) = distance(c_loc(x(1)), c_loc(x(1)%ilu_lenplufac))
      offsets(32) = distance(c_loc(x(1)), c_loc(x(1)%ilu_lfil))
      offsets(33) = distance(c_loc(x(1)), c_loc(x(1)%ilu_reorder))
      offsets(34) = distance(c_loc(x(1)), c_loc(x(1)%ilu_row_norm))
      offsets(35) = distance(c_loc(x(1)), c_loc(x(1)%ilu_norm_type))
      offsets(36) = distance(c_loc(x(1)), c_loc(x(1)%ilu_scale_columns))
      offsets(37) = distance(c_loc(x(1)), c_loc(x(1)%ilu_tolilut))
      offsets(38) = distance(c_loc(x(1)), c_loc(x(1)%ilu_permtol))
      offsets(39) = distance(c_loc(x(1)), c_loc(x(2)))
      n = 39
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

   impure function layout_callbacks(offsets, cap) &
      bind(C, name='daskr_test_layout_callbacks') result(n)
   !! Offsets of the members of `callbacks_c` in bytes, in the order of the header,
   !! then its
   !! size (the distance between two elements of an array): `n` values, or 0 if `cap` is
   !! too small. The addresses are those that the Fortran compiler gives to the
   !! components.
      integer(c_int), intent(out) :: offsets(*)
      integer(c_int), value :: cap
      integer(c_int) :: n

      type(callbacks_c), target :: x(2)

      n = 0
      if (cap < 6) return
      offsets(1) = distance(c_loc(x(1)), c_loc(x(1)%res))
      offsets(2) = distance(c_loc(x(1)), c_loc(x(1)%jac))
      offsets(3) = distance(c_loc(x(1)), c_loc(x(1)%psetup))
      offsets(4) = distance(c_loc(x(1)), c_loc(x(1)%psolve))
      offsets(5) = distance(c_loc(x(1)), c_loc(x(1)%roots))
      offsets(6) = distance(c_loc(x(1)), c_loc(x(2)))
      n = 6
   end function layout_callbacks

end module capi_layout
