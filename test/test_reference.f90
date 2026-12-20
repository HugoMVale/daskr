module reference_compare
!! Comparison of the results of a case with the reference data.

   use daskr_kinds, only: dp
   use reference_cases, only: record_t
   implicit none
   private

   public :: compare

   real(dp), parameter :: mult = 100.0_dp       ! default level: multiple of tolerances
   real(dp), parameter :: strict_tol = 1e-10_dp ! strict level: relative tolerance
   integer, parameter :: max_report = 8         ! differences reported per case
   character(len=*), parameter :: names_extra(2) = [character(len=7) :: 'leniw', 'lenrw']
   character(len=*), parameter :: names_state_i(4) = [character(len=6) :: 'mxnit', &
      'mxnj', 'mxnh', 'lsoff']
   character(len=*), parameter :: names_state_r(7) = [character(len=6) :: 'rtol1', &
      'atol1', 'h', 'tn', 'hold', 'stptol', 'epinit']
   character(len=*), parameter :: names_cnt(10) = [character(len=5) :: 'nst', 'nre', &
      'nje', 'netf', 'ncfn', 'ncfl', 'nni', 'nli', 'nps', 'nrte']

contains

   function compare(name, ref, got, strict) result(same)
      character(len=*), intent(in) :: name
      type(record_t), intent(in) :: ref, got
      logical, intent(in) :: strict
      logical :: same

      integer, allocatable :: ir(:), ig(:)
      integer :: k, n, nrep

      same = .true.
      nrep = 0

      if (ref%nc /= got%nc .or. ref%nrt /= got%nrt) then
         call report('header differs: nc, nrt = ', ref%nc, ref%nrt, got%nc, got%nrt)
         same = .false.
         return
      end if

      ! Indices of the returns to compare
      if (strict) then
         ir = [(k, k=1, ref%nret)]
         ig = [(k, k=1, got%nret)]
      else
         ir = pack([(k, k=1, ref%nret)], ref%idid /= 1)
         ig = pack([(k, k=1, got%nret)], got%idid(1:got%nret) /= 1)
      end if

      if (size(ir) /= size(ig)) then
         call report_n('number of returns', size(ir), size(ig))
         same = .false.
      end if

      do n = 1, min(size(ir), size(ig))
         call compare_return(ir(n), ig(n), n)
      end do

   contains

      subroutine report(text, a1, a2, b1, b2)
         character(len=*), intent(in) :: text
         integer, intent(in) :: a1, a2, b1, b2
         write (*, '(a,2(i0,1x),a,2(i0,1x))') 'FAIL '//name//': '//text//'reference ', &
            a1, a2, 'library ', b1, b2
      end subroutine report

      subroutine report_n(text, a, b)
         character(len=*), intent(in) :: text
         integer, intent(in) :: a, b
         write (*, '(a,i0,a,i0)') 'FAIL '//name//': '//text//': reference ', a, &
            ', library ', b
      end subroutine report_n

      subroutine diff_int(what, n, a, b)
         character(len=*), intent(in) :: what
         integer, intent(in) :: n, a, b
         same = .false.
         nrep = nrep + 1
         if (nrep <= max_report) write (*, '(a,i0,a,i0,a,i0)') &
            'FAIL '//name//': return ', n, ': '//what//': reference ', a, ', library ', b
      end subroutine diff_int

      subroutine diff_real(what, n, a, b, tol)
         character(len=*), intent(in) :: what
         integer, intent(in) :: n
         real(dp), intent(in) :: a, b, tol
         same = .false.
         nrep = nrep + 1
         if (nrep <= max_report) write (*, '(a,i0,a,es24.16,a,es24.16,a,es9.2,a,es9.2)') &
            'FAIL '//name//': return ', n, ': '//what//': reference ', a, &
            ', library ', b, &
            ', difference ', abs(a - b), ' > ', tol
      end subroutine diff_real

      subroutine compare_return(kr, kg, n)
         integer, intent(in) :: kr, kg, n

         integer :: j, id
         real(dp) :: tolt, tolv, tscale, dt
         character(len=24) :: lbl

         id = ref%idid(kr)
         if (id /= got%idid(kg)) then
            call diff_int('idid', n, id, got%idid(kg))
            return      ! the rest is not comparable
         end if
         do j = 1, ref%nrt
            if (ref%jroot(j, kr) /= got%jroot(j, kg)) then
               write (lbl, '(a,i0,a)') 'jroot(', j, ')'
               call diff_int(trim(lbl), n, ref%jroot(j, kr), got%jroot(j, kg))
            end if
         end do

         ! Lengths of the work arrays (`iwork(17)`, `iwork(18)`), if the case records them
         if (ref%nx /= got%nx) then
            call diff_int('number of extra values', n, ref%nx, got%nx)
         else
            do j = 1, ref%nx
               if (ref%extra(j, kr) /= got%extra(j, kg)) &
                  call diff_int(trim(names_extra(j)), n, ref%extra(j, kr), &
                                got%extra(j, kg))
            end do
         end if

         ! State (`iwork(32:35)`, `rtol(1)`, ...), if the case records it: the controls
         ! and the tolerances at all levels; the stepsizes and `tn` only at the strict
         ! one.
         if (ref%ny /= got%ny .or. ref%nz /= got%nz) then
            call diff_int('number of state values', n, ref%ny, got%ny)
         else
            do j = 1, ref%ny
               if (ref%xi(j, kr) /= got%xi(j, kg)) &
                  call diff_int(trim(names_state_i(j)), n, ref%xi(j, kr), got%xi(j, kg))
            end do
            do j = 1, ref%nz
               if (j >= 3 .and. j <= 5 .and. .not. strict) cycle
               if (.not. abs(ref%xr(j, kr) - got%xr(j, kg)) &
                   <= 1e-9_dp*abs(ref%xr(j, kr))) &
                  call diff_real(trim(names_state_r(j)), n, ref%xr(j, kr), &
                                 got%xr(j, kg), 1e-9_dp*abs(ref%xr(j, kr)))
            end do
         end if

         ! Differences are tested with `.not. x <= tol`, which is also true if x is NaN
         tscale = max(abs(ref%tend - ref%t0), tiny(1.0_dp))
         dt = abs(ref%t(kr) - got%t(kg))

         if (strict) then
            do j = 1, 10
               if (ref%counts(j, kr) /= got%counts(j, kg)) &
                  call diff_int(trim(names_cnt(j)), n, ref%counts(j, kr), &
                                got%counts(j, kg))
            end do
            tolt = strict_tol*max(abs(ref%t(kr)), tiny(1.0_dp))
            if (.not. dt <= tolt) call diff_real('t', n, ref%t(kr), got%t(kg), tolt)
            do j = 1, ref%nc
               tolv = strict_tol*max(abs(ref%y(j, kr)), ref%atol(j))
               if (.not. abs(ref%y(j, kr) - got%y(j, kg)) <= tolv) then
                  write (lbl, '(a,i0,a)') 'y(', j, ')'
                  call diff_real(trim(lbl), n, ref%y(j, kr), got%y(j, kg), tolv)
               end if
               tolv = strict_tol*(abs(ref%ydot(j, kr)) + ref%atol(j)/tscale)
               if (.not. abs(ref%ydot(j, kr) - got%ydot(j, kg)) <= tolv) then
                  write (lbl, '(a,i0,a)') 'ydot(', j, ')'
                  call diff_real(trim(lbl), n, ref%ydot(j, kr), got%ydot(j, kg), tolv)
               end if
            end do
            return
         end if

         ! Default level: failures (idid < 0) only by their code
         if (id < 0) return
         tolt = 0
         if (id == 5) then
            tolt = 1e-3_dp*abs(ref%t(kr) - ref%t0) + 1e-12_dp
            if (.not. dt <= tolt) call diff_real('t (root)', n, ref%t(kr), got%t(kg), tolt)
         else if (.not. dt <= 1e-10_dp*max(abs(ref%t(kr)), tscale)) then
            call diff_real('t', n, ref%t(kr), got%t(kg), 1e-10_dp*tscale)
         end if
         do j = 1, ref%nc
            tolv = mult*(ref%rtol(j)*abs(ref%y(j, kr)) + ref%atol(j)) &
                   + 2*abs(ref%ydot(j, kr))*tolt
            if (.not. abs(ref%y(j, kr) - got%y(j, kg)) <= tolv) then
               write (lbl, '(a,i0,a)') 'y(', j, ')'
               call diff_real(trim(lbl), n, ref%y(j, kr), got%y(j, kg), tolv)
            end if
         end do
      end subroutine compare_return

   end function compare

end module reference_compare

program test_reference
!! Runs the reference cases through the library and compares them with the data in
!! `test/reference/*.txt`, which were generated with the ORIGINAL solver by
!! `scripts/make_reference.sh`.
!!
!! Usage (from the root of the repository): `test-reference [case]`. Without argument it
!! runs all cases, each in its own process. The exit status is nonzero if a case differs.
!!
!! Two levels of comparison:
!!
!! * default (any compiler and BLAS): same `idid` and `jroot` at the returns that are not
!!   intermediate output (`idid = 1`), and solution within a multiple of the tolerances;
!! * strict (`DASKR_STRICT=1`; gfortran, debug, reference BLAS, like the generator): all
!!   returns, equal counters, and `t`, `y`, `ydot` to a relative 1e-10.

   use daskr, only: ddaskr, pjac_banpre, psol_banpre, setup_ilupre, pjac_ilupre, &
                    psol_ilupre, setup_rbdpre, pjac_rbdpre, psol_rbdpre, setup_rbgpre, &
                    pjac_rbgpre, psol_rbgpre
   use reference_compare, only: compare
   use reference_cases, only: procs_t, record_t, ncases, case_name, case_exists, &
                              run_case, read_record
   implicit none



   character(len=*), parameter :: refdir = 'test/reference/'

   type(procs_t) :: procs
   character(len=256) :: arg, exe, cmd
   character(len=16) :: env
   integer :: i, nfail, stat, envlen
   logical :: strict

   procs%solver => ddaskr
   procs%banja => pjac_banpre
   procs%banps => psol_banpre
   procs%spsetup => setup_ilupre
   procs%jacilu => pjac_ilupre
   procs%psolilu => psol_ilupre
   procs%rbdset => setup_rbdpre
   procs%rbdja => pjac_rbdpre
   procs%rbdps => psol_rbdpre
   procs%rbgset => setup_rbgpre
   procs%rbgja => pjac_rbgpre
   procs%rbgps => psol_rbgpre

   strict = .false.
   call get_environment_variable('DASKR_STRICT', env, envlen)
   if (envlen > 0) strict = (env(1:1) == '1')

   if (command_argument_count() >= 1) then
      call get_command_argument(1, arg)
      if (.not. case_exists(arg)) then
         write (*, '(a)') 'unknown case: '//trim(arg)
         stop 2
      end if
      if (.not. run_one(trim(arg))) stop 1
   else
      ! All cases, each one in its own process: the preconditioners of the original code
      ! keep data between calls, and a failure must not hide the others.
      call get_command_argument(0, exe)
      nfail = 0
      do i = 1, ncases
         cmd = trim(exe)//' '//trim(case_name(i))
         call execute_command_line(trim(cmd), exitstat=stat)
         if (stat /= 0) nfail = nfail + 1
      end do
      write (*, '(a,i0,a,i0,a)') 'reference cases: ', ncases - nfail, ' of ', ncases, &
         ' passed'
      if (nfail > 0) stop 1
   end if

contains

   function run_one(name) result(passed)
      character(len=*), intent(in) :: name
      logical :: passed

      type(record_t) :: ref, got
      logical :: ok
      integer :: unit, ios
      character(len=8) :: level

      level = merge('strict ', 'default', strict)
      passed = .false.

      open (newunit=unit, file=refdir//name//'.txt', status='old', action='read', &
            iostat=ios)
      if (ios /= 0) then
         write (*, '(a)') 'FAIL '//name//': cannot open '//refdir//name//'.txt (run '// &
            'from the root of the repository)'
         return
      end if
      call read_record(unit, ref, ok)
      close (unit)
      if (.not. ok) then
         write (*, '(a)') 'FAIL '//name//': cannot read '//refdir//name//'.txt'
         return
      end if

      call run_case(name, procs, got, ok)
      if (.not. ok) then
         write (*, '(a)') 'FAIL '//name//': the case did not run'
         return
      end if

      passed = compare(name, ref, got, strict)
      if (passed) write (*, '(a)') 'PASS '//name//' ('//trim(level)//')'
   end function run_one

end program test_reference
