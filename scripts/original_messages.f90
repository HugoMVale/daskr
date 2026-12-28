impure subroutine xerrwd(msg, nmes, nerr, level, ni, i1, i2, nr, r1, r2)
!! For `make_reference.sh`, in the place of XERRWD of `daux.f`, which prints the messages:
!! it keeps the number of the first one of the call, the reason of an illegal input.
   implicit none
   integer, intent(in) :: nmes, nerr, level, ni, i1, i2, nr
   character(len=*), intent(in) :: msg
   double precision, intent(in) :: r1, r2
   integer :: message
   common /original_message/ message
   if (message == 0) message = nerr
end subroutine xerrwd
