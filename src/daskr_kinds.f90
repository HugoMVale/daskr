module daskr_kinds
!! Real kinds and common numeric constants.

   use iso_fortran_env, only: real64
   implicit none

   integer, parameter :: dp = real64

   real(dp), parameter :: zero = 0.0_dp
   real(dp), parameter :: half = 0.5_dp
   real(dp), parameter :: one = 1.0_dp
   real(dp), parameter :: two = 2.0_dp
   real(dp), parameter :: ten = 10.0_dp
   real(dp), parameter :: pi = 4*atan(one)

end module daskr_kinds
