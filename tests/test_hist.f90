!===============================================================================
! test_hist.f90 — bs_hist against a plain sequential reference histogram.
! Run serially and under MPI (tests/run_unit_tests.sh does np = 1, 2, 4).
! Every case is built in memory mode and in disk mode (small budget -> several
! slab groups); counts, marginals and frame totals must equal the reference.
!===============================================================================
program test_hist
   use bs_mpi
   use bs_hist
   implicit none
   integer,  parameter :: dp = selected_real_kind(15, 300)
   integer,  parameter :: i8 = selected_int_kind(18)
   real(dp), parameter :: TWOPI = 8.0_dp * atan(1.0_dp), PI = 0.5_dp * TWOPI
   integer :: nfail = 0, npass = 0
   character(len=256) :: dir

   call par_init()
   call get_command_argument(1, dir)
   if (len_trim(dir) == 0) dir = '.'

   call run_case('plain', 3, 2, 4, 37, -50, 20011, .false.)
   call run_case('torsion', 3, 1, 3, 1, -1, 15013, .true.)
   call run_case('onecv', 1, 1, 5, 11, 9000, 12007, .false.)
   call run_case('fourcv', 4, 2, 10, 1, -1, 30011, .false.)

   if (par_is_root()) write(*,'(A,I0,A,I0,A)') 'test_hist: ', npass, ' passed, ', nfail, ' failed'
   call par_finalize()
   if (nfail > 0) error stop 1

contains

   subroutine check(cond, what)
      logical,          intent(in) :: cond
      character(len=*), intent(in) :: what
      integer(i8) :: bad
      bad = merge(0_i8, 1_i8, cond)
      call par_sum_i8(bad)                  ! a failure on any rank fails the check
      if (bad == 0) then
         npass = npass + 1
      else
         nfail = nfail + 1
         if (par_is_root()) write(*,'(A)') '  FAIL  '//trim(what)
      end if
   end subroutine check

   ! ---- one test case -----------------------------------------------------------------
   ! name, ncv, bucket axis, nblk, t_min, t_max (<-1: nframes + t_max), nframes, torsion axes
   subroutine run_case(name, ncv, icvb, nblk, tmin, tmax_in, nfr, tors)
      character(len=*), intent(in) :: name
      integer,          intent(in) :: ncv, icvb, nblk, tmin, tmax_in, nfr
      logical,          intent(in) :: tors
      type(hist_axis_t) :: ax(ncv)
      type(hist_t) :: h
      character(len=512) :: path
      integer :: tmax, mode, g, i
      integer(i8) :: budget, nu, nob
      integer(i8), allocatable :: ref(:, :, :), rmarg(:, :)
      integer, allocatable :: c(:, :, :)
      logical :: same
      character(len=64) :: tag

      path = trim(dir)//'/test_hist_'//trim(name)//'.dat'
      call make_axes(ncv, icvb, tors, ax)
      if (par_is_root()) call write_colvar(path, ncv, nfr, tors)
      call par_barrier()
      tmax = tmax_in
      if (tmax_in < -1) tmax = nfr + tmax_in
      call reference(path, ncv, icvb, ax, nblk, tmin, tmax, ref, rmarg, nu, nob)

      do mode = 1, 2
         if (mode == 1) then
            budget = 4_i8 * 1024_i8**3                 ! memory mode
            tag = trim(name)//' [memory]'
         else
            budget = 6_i8 * product(int(ax(:)%n, i8)) / ax(icvb)%n &
                     * nblk * 4_i8                     ! 3 s1 slices per group
            tag = trim(name)//' [disk]'
         end if
         call hist_build(h, path, ncv, icvb, ax, tmin, tmax, nblk, nblk + 3, budget, trim(dir), &
                         'th_'//trim(name))
         call check(h%on_disk .eqv. (mode == 2), trim(tag)//': mode')
         call check(h%n_used == nu, trim(tag)//': n_used')
         call check(h%n_outbox == nob, trim(tag)//': n_outbox')
         call check(all(h%marg == rmarg), trim(tag)//': marg')
         if (mode == 2) call check(h%ngroup > par_size(), trim(tag)//': several groups')
         same = .true.
         do g = 1, h%ngroup
            if (h%g_owner(g) /= par_rank()) cycle
            call hist_slab(h, g, c)
            do i = h%g_lo(g), h%g_hi(g)
               if (any(int(c(:, :, i), i8) /= ref(:, :, i))) same = .false.
            end do
            deallocate(c)
         end do
         call check(same, trim(tag)//': counts')
         call hist_free(h)
      end do
      call par_barrier()
      if (par_is_root()) then
         open(newunit=i, file=path)
         close(i, status='delete')
      end if
   end subroutine run_case

   subroutine make_axes(ncv, icvb, tors, ax)
      integer, intent(in) :: ncv, icvb
      logical, intent(in) :: tors
      type(hist_axis_t), intent(out) :: ax(ncv)
      integer :: i
      do i = 1, ncv
         ax(i)%x0 = -1.0_dp;  ax(i)%dx = 0.1_dp;  ax(i)%n = 15 + 2 * i
      end do
      ax(icvb)%x0 = -0.8_dp;  ax(icvb)%n = 13
      if (tors) then
         ! bucket axis: partial torsion window [1.0, pi], folded from its lower bin edge
         ax(icvb)%dx = TWOPI / 44;  ax(icvb)%x0 = -PI + 27 * ax(icvb)%dx
         ax(icvb)%n = 18;  ax(icvb)%fold = .true.
         ax(icvb)%fold_lo = ax(icvb)%x0 - 0.5_dp * ax(icvb)%dx
         ! axis 2: full circle (unique bins); axis 3: folded, partial range
         ax(2)%x0 = -PI;  ax(2)%dx = TWOPI / 36;  ax(2)%n = 36
         ax(2)%fold = .true.;  ax(2)%fold_lo = -PI;  ax(2)%circ = .true.
         ax(3)%x0 = -2.0_dp;  ax(3)%dx = 0.25_dp;  ax(3)%n = 13
         ax(3)%fold = .true.;  ax(3)%fold_lo = -PI
      end if
   end subroutine make_axes

   ! COLVAR with comments, blank lines, inline comments and values outside the grids
   subroutine write_colvar(path, ncv, nfr, tors)
      character(len=*), intent(in) :: path
      integer,          intent(in) :: ncv, nfr
      logical,          intent(in) :: tors
      integer :: u, k, i
      real(dp) :: x(ncv)
      integer(i8) :: s
      s = 12345_i8
      open(newunit=u, file=path, status='replace', action='write')
      write(u, '(A)') '#! FIELDS time cv...'
      do k = 1, nfr
         do i = 1, ncv
            x(i) = 2.4_dp * urand(s) - 1.2_dp
            if (tors) x(i) = 4.0_dp * PI * urand(s) - 2.0_dp * PI
         end do
         if (mod(k, 97) == 0)  write(u, '(A)') ''
         if (mod(k, 151) == 0) write(u, '(A)') '   # a comment line'
         if (mod(k, 89) == 0) then
            write(u, '(I0,*(1X,ES23.15E3))', advance='no') k, x
            write(u, '(A)') '   # inline comment'
         else
            write(u, '(I0,*(1X,ES23.15E3))') k, x
         end if
      end do
      close(u)
   end subroutine write_colvar

   real(dp) function urand(s)
      integer(i8), intent(inout) :: s
      s = modulo(6364136223846793005_i8 * s + 1442695040888963407_i8, huge(s))
      urand = real(ishft(s, -11), dp) / real(ishft(huge(s), -11), dp)
   end function urand

   ! sequential reference: read line by line (get_record rules), bin as the original
   subroutine reference(path, ncv, icvb, ax, nblk, tmin, tmax_in, ref, marg, nu, nob)
      character(len=*),  intent(in) :: path
      integer,           intent(in) :: ncv, icvb, nblk, tmin, tmax_in
      type(hist_axis_t), intent(in) :: ax(ncv)
      integer(i8), allocatable, intent(out) :: ref(:, :, :), marg(:, :)
      integer(i8), intent(out) :: nu, nob
      character(len=1024) :: line
      integer :: u, ios, k, nrec, tmax, i, j, is1, b, hp
      integer(i8) :: nt, it, stride(ncv)
      real(dp) :: v(ncv + 1), xw
      logical :: inside
      nt = 1
      do i = 1, ncv
         if (i == icvb) cycle
         stride(i) = nt;  nt = nt * ax(i)%n
      end do
      allocate(ref(nt, nblk, ax(icvb)%n), marg(nblk + 3, ax(icvb)%n))
      ref = 0;  marg = 0;  nu = 0;  nob = 0
      nrec = 0
      open(newunit=u, file=path, status='old', action='read')
      do
         read(u, '(A)', iostat=ios) line
         if (ios /= 0) exit
         hp = index(line, '#');  if (hp > 0) line = line(1:hp - 1)
         if (len_trim(line) > 0) nrec = nrec + 1
      end do
      tmax = tmax_in;  if (tmax < 0) tmax = nrec
      rewind(u)
      k = 0
      do
         read(u, '(A)', iostat=ios) line
         if (ios /= 0) exit
         hp = index(line, '#');  if (hp > 0) line = line(1:hp - 1)
         if (len_trim(line) == 0) cycle
         k = k + 1
         if (k < tmin .or. k > tmax) cycle
         read(line, *) v
         xw = v(icvb + 1)
         if (ax(icvb)%fold) xw = wr(xw, ax(icvb)%fold_lo)
         is1 = nint((xw - ax(icvb)%x0) / ax(icvb)%dx) + 1
         if (is1 < 1 .or. is1 > ax(icvb)%n) cycle
         it = 1;  inside = .true.
         do i = 1, ncv
            if (i == icvb) cycle
            xw = v(i + 1)
            if (ax(i)%fold) xw = wr(xw, ax(i)%fold_lo)
            j = nint((xw - ax(i)%x0) / ax(i)%dx) + 1
            if (ax(i)%circ) then
               j = modulo(j - 1, ax(i)%n) + 1
            else if (j < 1 .or. j > ax(i)%n) then
               inside = .false.;  exit
            end if
            it = it + (j - 1) * stride(i)
         end do
         b = 1 + int(int(k - tmin, i8) * (nblk + 3) / int(tmax - tmin + 1, i8))
         marg(b, is1) = marg(b, is1) + 1            ! all frames of the window
         if (.not. inside) then
            nob = nob + 1;  cycle
         end if
         b = 1 + int(int(k - tmin, i8) * nblk / int(tmax - tmin + 1, i8))
         ref(it, b, is1) = ref(it, b, is1) + 1
         nu = nu + 1
      end do
      close(u)
   end subroutine reference

   ! wrap_to_range of the original program
   real(dp) function wr(x, xmin)
      real(dp), intent(in) :: x, xmin
      wr = x - TWOPI * floor((x - xmin) / TWOPI)
      if (wr >= xmin + TWOPI) wr = xmin
      if (wr <  xmin)         wr = xmin
   end function wr

end program test_hist
