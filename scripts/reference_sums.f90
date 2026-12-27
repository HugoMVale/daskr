! `ddot` and `dnrm2` for the original DASKR, with the sums of the library (`daskr_vector`).
! DASKR works with any BLAS. With these two routines, the modern Krylov method must give its
! results bit by bit. Used by make_reference.sh and by the benchmark; the other BLAS routines
! are those of DASKR itself, in `original/solver/dlinpk.f`.

double precision function ddot(n, dx, incx, dy, incy)
   use daskr_vector, only: dot
   implicit none
   integer, intent(in) :: n, incx, incy
   double precision, intent(in) :: dx(*), dy(*)

   if (incx /= 1 .or. incy /= 1) error stop 'ddot: increment'
   ddot = dot(n, dx, dy)
end function ddot

double precision function dnrm2(n, dx, incx)
   use daskr_vector, only: norm
   implicit none
   integer, intent(in) :: n, incx
   double precision, intent(in) :: dx(*)

   if (incx /= 1) error stop 'dnrm2: increment'
   dnrm2 = norm(n, dx)
end function dnrm2
