! `ddot`, `dnrm2` and `ddwnrm` for the original DASKR, with the sums of the library
! (`daskr_vector` and `daskr_norms`), which adds in an order that compilers can vectorize. With
! these routines, the library must give the results of DASKR bit by bit. Used by
! make_reference.sh and by the benchmark; without_sums.py leaves out the original ones.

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

! Weighted root-mean-square norm. (For a vector of NaN, that of DASKR is zero.)
double precision function ddwnrm(neq, v, rwt, rpar, ipar)
   use daskr_norms, only: weighted_rms_norm
   implicit none
   integer, intent(in) :: neq, ipar(*)
   double precision, intent(in) :: v(*), rwt(*), rpar(*)

   ddwnrm = weighted_rms_norm(neq, v, rwt)
end function ddwnrm
