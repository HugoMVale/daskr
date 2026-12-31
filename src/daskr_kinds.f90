module daskr_kinds
!! Real kinds, common numeric constants, and the version of the library.

   use iso_fortran_env, only: int64, real64
   implicit none
   private

   public :: dp, i8
   public :: zero, half, one, two, uround
   public :: DASKR_VERSION

   character(len=*), parameter :: DASKR_VERSION = '0.4.0'
      !! Version of the library.

   integer, parameter :: dp = real64
   integer, parameter :: i8 = int64
      !! Integer kind for the computation of array sizes, which can exceed `huge(0)`.

   real(dp), parameter :: zero = 0.0_dp
   real(dp), parameter :: half = 0.5_dp
   real(dp), parameter :: one = 1.0_dp
   real(dp), parameter :: two = 2.0_dp
   real(dp), parameter :: uround = epsilon(one)
      !! Unit roundoff.

end module daskr_kinds
