!===============================================================================
! bs_parse.f90 — thread-safe reading of the numbers of one COLVAR line.
!
! gfortran's internal list-directed READ takes a library lock, so OpenMP
! threads that parse lines with it run slower than one thread.  parse_reals
! reads plain decimal numbers itself and gives the same double as READ:
!   * at most 18 significant digits and |exponent| <= 22, mantissa <= 2^53:
!     one exact-operand multiply/divide (correctly rounded, "Clinger fast path");
!   * otherwise, up to 18 digits and a power of ten 10^|e| <= 10^48: the
!     product/quotient in real128 (exact operands, 113-bit result) rounded to
!     real64 (equal to the correctly rounded value except in the practically
!     impossible case of a 113-bit result exactly on a real64 rounding tie);
!   * anything else (more digits, inf/nan, Fortran forms such as 1.0+3,
!     repeat counts r*x, '/'): list-directed READ inside a critical section.
! Separators: blanks, tabs and commas, as in list-directed input.
!===============================================================================
module bs_parse
   implicit none
   private
   public :: parse_reals

   integer, parameter :: dp = selected_real_kind(15, 300)
   integer, parameter :: qp = selected_real_kind(30)
   integer, parameter :: i8 = selected_int_kind(18)
   integer(i8), parameter :: TWO53 = 2_i8**53

contains

   ! v(1:size(v)) from line s; ios /= 0 if fewer numbers or a bad token
   subroutine parse_reals(s, v, ios)
      character(len=*), intent(in)  :: s
      real(dp),         intent(out) :: v(:)
      integer,          intent(out) :: ios
      integer :: p, n, a, b, nv
      logical :: ok
      n = len(s);  nv = size(v)
      ios = 0
      p = 1
      do a = 1, nv
         do while (p <= n)                        ! skip separators
            if (.not. is_sep(s(p:p))) exit
            p = p + 1
         end do
         if (p > n) then
            ios = -1;  return                      ! too few numbers
         end if
         b = p
         do while (b <= n)
            if (is_sep(s(b:b))) exit
            b = b + 1
         end do
         call one_real(s(p:b - 1), v(a), ok)
         if (.not. ok) then
            call slow_read(s, v, ios)
            return
         end if
         p = b
      end do
   end subroutine parse_reals

   pure logical function is_sep(c)
      character, intent(in) :: c
      is_sep = (c == ' ' .or. c == achar(9) .or. c == ',' .or. c == achar(13))
   end function is_sep

   subroutine slow_read(s, v, ios)
      character(len=*), intent(in)  :: s
      real(dp),         intent(out) :: v(:)
      integer,          intent(out) :: ios
      !$omp critical (bs_parse_read)
      read(s, *, iostat=ios) v
      !$omp end critical (bs_parse_read)
   end subroutine slow_read

   ! one token -> x; ok = .false. if not a plain decimal number we can convert exactly
   subroutine one_real(t, x, ok)
      character(len=*), intent(in)  :: t
      real(dp),         intent(out) :: x
      logical,          intent(out) :: ok
      integer :: i, n, nsig, e10, ex, esign, d
      integer(i8) :: m
      logical :: neg, seen_dot, seen_digit
      character :: c
      ok = .false.;  x = 0.0_dp
      n = len(t);  i = 1
      neg = .false.
      if (t(1:1) == '-' .or. t(1:1) == '+') then
         neg = (t(1:1) == '-');  i = 2
      end if
      m = 0;  nsig = 0;  e10 = 0
      seen_dot = .false.;  seen_digit = .false.
      do while (i <= n)
         c = t(i:i)
         if (c >= '0' .and. c <= '9') then
            seen_digit = .true.
            d = ichar(c) - ichar('0')
            if (nsig > 0 .or. d /= 0) then
               if (nsig == 18) return                 ! >18 digits (int64 overflow): slow path
               m = m * 10_i8 + int(d, i8)
               nsig = nsig + 1
            end if
            if (seen_dot) e10 = e10 - 1
         else if (c == '.' .and. .not. seen_dot) then
            seen_dot = .true.
         else
            exit
         end if
         i = i + 1
      end do
      if (.not. seen_digit) return
      if (i <= n) then                                ! exponent
         c = t(i:i)
         if (.not. (c == 'e' .or. c == 'E' .or. c == 'd' .or. c == 'D')) return
         i = i + 1
         if (i > n) return
         esign = 1
         if (t(i:i) == '-' .or. t(i:i) == '+') then
            if (t(i:i) == '-') esign = -1
            i = i + 1
         end if
         if (i > n) return
         ex = 0
         do while (i <= n)
            c = t(i:i)
            if (c < '0' .or. c > '9') return
            if (ex > 100000) return
            ex = ex * 10 + (ichar(c) - ichar('0'))
            i = i + 1
         end do
         e10 = e10 + esign * ex
      end if
      if (m == 0) then
         x = 0.0_dp
      else if (m <= TWO53 .and. abs(e10) <= 22) then
         if (e10 >= 0) then
            x = real(m, dp) * p10d(e10)
         else
            x = real(m, dp) / p10d(-e10)
         end if
      else if (abs(e10) <= 48) then
         if (e10 >= 0) then
            x = real(real(m, qp) * p10q(e10), dp)
         else
            x = real(real(m, qp) / p10q(-e10), dp)
         end if
      else
         return
      end if
      if (neg) x = -x
      ok = .true.
   end subroutine one_real

   pure real(dp) function p10d(e)           ! 10^e exactly, 0 <= e <= 22
      integer, intent(in) :: e
      integer :: k
      p10d = 1.0_dp
      do k = 1, e
         p10d = p10d * 10.0_dp
      end do
   end function p10d

   pure real(qp) function p10q(e)           ! 10^e exactly in real128, 0 <= e <= 48
      integer, intent(in) :: e
      integer :: k
      p10q = 1.0_qp
      do k = 1, e
         p10q = p10q * 10.0_qp
      end do
   end function p10q

end module bs_parse
