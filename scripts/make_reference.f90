program make_reference
!! Generates the reference data in `test/reference/*.txt` with the ORIGINAL solver
!! (`original/solver`, `original/preconds`).
!! Usage: `make_reference outdir [case ...]` or `make_reference --list`.

   use reference_cases, only: procs_t, record_t, ncases, case_name, case_exists, &
                              run_case, write_record
   implicit none

   external :: ddaskr, dbanja, dbanps, dspsetup, djacilu, dpsolilu, dmset2, drbdja, &
               drbdps, dgset2, drbgja, drbgps

   type(procs_t) :: procs
   type(record_t) :: rec
   character(len=256) :: outdir, arg
   character(len=24) :: name
   integer :: i, narg, unit
   logical :: ok

   procs%solver => ddaskr
   procs%solver_kry => ddaskr
   procs%banja => dbanja
   procs%banps => dbanps
   procs%spsetup => dspsetup
   procs%jacilu => djacilu
   procs%psolilu => dpsolilu
   procs%rbdset => dmset2
   procs%rbdja => drbdja
   procs%rbdps => drbdps
   procs%rbgset => dgset2
   procs%rbgja => drbgja
   procs%rbgps => drbgps

   narg = command_argument_count()
   if (narg < 1) error stop 'usage: make_reference outdir [case ...]'
   call get_command_argument(1, outdir)

   if (trim(outdir) == '--list') then
      do i = 1, ncases
         write (*, '(a)') trim(case_name(i))
      end do
      stop
   end if

   if (narg == 1) then
      do i = 1, ncases
         call generate(case_name(i))
      end do
   else
      do i = 2, narg
         call get_command_argument(i, arg)
         call generate(trim(arg))
      end do
   end if

contains

   subroutine generate(name)
      character(len=*), intent(in) :: name
      if (.not. case_exists(name)) error stop 'unknown case'
      call run_case(name, procs, rec, ok)
      if (.not. ok) error stop 'case failed to run'
      open (newunit=unit, file=trim(outdir)//'/'//trim(name)//'.txt', status='replace')
      call write_record(rec, unit)
      close (unit)
      write (*, '(a24,i6,a)') name, rec%nret, ' returns'
   end subroutine generate

end program make_reference
