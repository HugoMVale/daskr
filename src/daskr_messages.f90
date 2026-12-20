!-----------------------------------------------------------------------------------------
! Adapted from original Fortran code in `original/solver/daux.f`
!-----------------------------------------------------------------------------------------

module daskr_messages
!! Error messages of the legacy driver: a simplified version of the SLATEC error handling
!! package (`xerrwd`, `xsetf`, `xsetun`, `ixsav`).
!!
!! This module is temporary: it holds state (`save`) and does I/O, and is removed together
!! with the legacy driver.

   use daskr_kinds, only: dp
   implicit none
   private

   public :: xerrwd, xsetf, xsetun, ixsav

contains

   subroutine xerrwd(msg, nmes, nerr, level, ni, i1, i2, nr, r1, r2)
   !! Writes an error message, with values. All arguments are input arguments.
   !!
   !! The message is printed with the format `(1x,a)`, to the unit set by [[xsetun]],
   !! unless printing is turned off by [[xsetf]]. If `level = 2`, the run is aborted.
      character(len=*), intent(in) :: msg
         !! The message.
      integer, intent(in) :: nmes
         !! The length of `msg` (number of characters).
      integer, intent(in) :: nerr
         !! The error number (not used).
      integer, intent(in) :: level
         !! The error level: `0` or `1` means recoverable (control returns to the caller);
         !! `2` means fatal (the run is aborted).
      integer, intent(in) :: ni
         !! Number of integers (0, 1, or 2) to be printed with the message.
      integer, intent(in) :: i1
         !! First integer to be printed.
      integer, intent(in) :: i2
         !! Second integer to be printed.
      integer, intent(in) :: nr
         !! Number of reals (0, 1, or 2) to be printed with the message.
      real(dp), intent(in) :: r1
         !! First real to be printed, in `d21.13` format.
      real(dp), intent(in) :: r2
         !! Second real to be printed, in `d21.13` format.

      integer :: lunit, mesflg

      ! Get logical unit number and message print flag.
      lunit = ixsav(1, 0, .false.)
      mesflg = ixsav(2, 0, .false.)

      if (mesflg /= 0) then
         ! Write the message.
         write (lunit, '(1x,a)') msg
         if (ni == 1) write (lunit, '(6x,a,i10)') 'In above message,  I1 =', i1
         if (ni == 2) write (lunit, '(6x,a,i10,3x,a,i10)') &
            'In above message,  I1 =', i1, 'I2 =', i2
         if (nr == 1) write (lunit, '(6x,a,d21.13)') 'In above message,  R1 =', r1
         if (nr == 2) write (lunit, '(6x,a,d21.13,3x,a,d21.13)') &
            'In above,  R1 =', r1, 'R2 =', r2
      end if

      ! Abort the run if level = 2.
      if (level == 2) stop

   end subroutine xerrwd

   subroutine xsetf(mflag)
   !! Resets the error print control flag: `mflag = 1` means print all messages (the
   !! default), `mflag = 0` means no printing.
      integer, intent(in) :: mflag
         !! New value of the flag.

      integer :: junk

      if (mflag == 0 .or. mflag == 1) junk = ixsav(2, mflag, .true.)

   end subroutine xsetf

   subroutine xsetun(lun)
   !! Resets the logical unit number for error messages to `lun`, if `lun > 0`.
      integer, intent(in) :: lun
         !! New logical unit number.

      integer :: junk

      if (lun > 0) junk = ixsav(1, lun, .true.)

   end subroutine xsetun

   function ixsav(ipar, ivalue, iset) result(old)
   !! Saves and recalls one of two error message parameters: the logical unit number to
   !! which messages are printed (`ipar = 1`), and the message print flag (`ipar = 2`). It
   !! returns the old value of the parameter.
      integer, intent(in) :: ipar
         !! Parameter indicator (`1` for the unit, `2` for the flag).
      integer, intent(in) :: ivalue
         !! The value to be set for the parameter, if `iset` is true.
      logical, intent(in) :: iset
         !! If true, the parameter is given the value `ivalue`; otherwise it is unchanged.
      integer :: old
         !! The (old) value of the parameter.

      integer, save :: lunit = -1, mesflg = 1
      integer, parameter :: lundef = 6

      old = 0
      if (ipar == 1) then
         if (lunit == -1) lunit = lundef
         old = lunit
         if (iset) lunit = ivalue
      end if

      if (ipar == 2) then
         old = mesflg
         if (iset) mesflg = ivalue
      end if

   end function ixsav

end module daskr_messages
