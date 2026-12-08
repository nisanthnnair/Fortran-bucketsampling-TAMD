! test_parse.f90 — parse_reals must give bit-identical doubles to list-directed READ.
! (1) random numbers written in many formats; (2) every line of a COLVAR (argument 1,
! optional; first N lines, argument 2).
program test_parse
   use bs_parse
   implicit none
   integer, parameter :: dp = selected_real_kind(15, 300), i8 = selected_int_kind(18)
   character(len=1024) :: line, path, a
   character(len=40) :: fmts(10)
   real(dp) :: v1(9), v2(9), x
   integer :: i, j, k, ios1, ios2, u, nmax, nbad, ncol
   integer(i8) :: s, nl
   fmts = [character(len=40) :: '(ES25.17E3)', '(ES30.20E3)', '(F24.17)', '(G0)', '(ES12.4)', &
           '(F10.3)', '(EN26.16)', '(ES24.15E2)', '(F28.20)', '(E30.21E3)']
   nbad = 0;  s = 987654321_i8
   do k = 1, 400000
      do j = 1, 4
         x = (urand(s) - 0.5_dp) * 10.0_dp**(int(60.0_dp * urand(s)) - 30)
         if (mod(k, 7) == 0) x = real(int(1000.0_dp * urand(s)), dp) / 1000.0_dp
         write(line, fmts(1 + mod(k + j, 10))) x
         call parse_reals(trim(line), v1(1:1), ios1)
         read(line, *, iostat=ios2) v2(1)
         if (ios1 /= ios2 .or. (ios1 == 0 .and. transfer(v1(1), 1_i8) /= transfer(v2(1), 1_i8))) then
            nbad = nbad + 1
            if (nbad <= 5) write(*,*) 'mismatch: ', trim(line), v1(1), v2(1)
         end if
      end do
   end do
   write(*,'(A,I0,A)') 'test_parse: random numbers: ', nbad, ' mismatches'
   call get_command_argument(1, path)
   if (len_trim(path) > 0) then
      nmax = huge(1);  call get_command_argument(2, a)
      if (len_trim(a) > 0) read(a, *) nmax
      call get_command_argument(3, a);  ncol = 5
      if (len_trim(a) > 0) read(a, *) ncol
      open(newunit=u, file=path, status='old', action='read')
      nl = 0
      do i = 1, nmax
         read(u, '(A)', iostat=ios1) line
         if (ios1 /= 0) exit
         nl = nl + 1
         call parse_reals(trim(line), v1(1:ncol), ios1)
         read(line, *, iostat=ios2) v2(1:ncol)
         if (ios1 /= ios2 .or. (ios1 == 0 .and. any(transfer(v1(1:ncol), 1_i8, ncol) /= transfer(v2(1:ncol), 1_i8, ncol)))) then
            nbad = nbad + 1
            if (nbad <= 5) write(*,*) 'mismatch line ', nl, ': ', trim(line)
         end if
      end do
      close(u)
      write(*,'(A,I0,A,I0,A)') 'test_parse: ', nl, ' COLVAR lines, ', nbad, ' mismatches in total'
   end if
   if (nbad > 0) error stop 1
contains
   real(dp) function urand(s)
      integer(i8), intent(inout) :: s
      s = modulo(6364136223846793005_i8 * s + 1442695040888963407_i8, huge(s))
      urand = real(ishft(s, -11), dp) / real(ishft(huge(s), -11), dp)
   end function urand
end program test_parse
