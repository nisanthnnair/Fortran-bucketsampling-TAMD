!===============================================================================
! bs_hist.f90 — n-dimensional count histogram of one bucket's COLVAR
! (version 2.1).  OpenMP inside a process, MPI across
! processes (bs_mpi), and a disk ("slab") mode when the histogram does not fit
! in the memory budget.
!
! AXES AND BINS (identical to deposit_chunk of the original program)
!   COLVAR line: time cv_1 ... cv_ncv.  Axis i has nodes x0 + (j-1)*dx,
!   j = 1..n; a value goes to its nearest node j = nint((x - x0)/dx) + 1.
!     fold : the value is first folded by 2*pi into [fold_lo, fold_lo + 2*pi)
!     circ : the node index is wrapped onto 1..n (a full circle of n bins);
!            otherwise a value outside 1..n is outside the grid.
!   The bucket axis (icvb) is the s1 axis.  A frame whose s1 node is outside
!   1..ns is not counted; a frame inside on s1 but outside on another axis is
!   not in the n-D counts (n_outbox) but is counted in the 1D marginal marg,
!   which is therefore the marginal of all frames of the window.
!
! LAYOUT
!   counts(it, b, is1): it = 1 + sum_{i /= icvb} (j_i - 1)*stride(i), the first
!   non-bucket CV fastest (as the original hist(nt, ns)); b = time block
!   (1..nblk, contiguous blocks of the frames t_min..t_max); is1 = s1 node.
!   One s1 node is therefore one contiguous block of nt*nblk counts (int32).
!
! FRAMES
!   Frame k = the k-th data line (blank lines and '#' comments are skipped, as
!   get_record of the original).  Frames t_min..t_max are used (t_max < 0: to
!   the end).  With MPI every rank parses its own byte range of the file; a
!   first pass counts the lines of each range so that k is global.
!
! OWNERSHIP AND MODES
!   The s1 nodes are split into contiguous ranges, one per rank (own_lo/own_hi).
!   memory mode: every rank fills a full local histogram; the s1 slices are then
!                summed onto their owners (MPI_Reduce).
!   disk mode  : (local histogram + owned slices > budget) every rank writes, for
!                each frame, its index within its "group" (a slab of s1 nodes that
!                fits in the budget) to scratch file <prefix>_g<g>_w<rank>.bin
!                (int64, stream).  The owner of a group then reads the files of
!                all ranks and builds that slab (hist_slab); files are deleted.
!   Both modes give identical counts.  The scratch directory must be visible to
!   every rank (shared file system) in disk mode.
!
! USE
!   call hist_build(h, path, ncv, icvb, ax, t_min, t_max, nblk, nblk1, budget, scratch, tag)
!   do ig = 1, h%ngroup;  if (h%g_owner(ig) /= par_rank()) cycle
!      call hist_slab(h, ig, c)       ! c(nt, nblk, h%g_lo(ig):h%g_hi(ig))
!   end do
!   h%marg(nblk1, ns): frames per 1D block and s1 node, also those outside the
!   grids of the other CVs (on every rank);
!   nblk1 contiguous blocks of t_min..t_max, independent of nblk.
!===============================================================================
module bs_hist
   use omp_lib
   use bs_mpi
   use bs_parse
   implicit none
   private
   public :: hist_axis_t, hist_t, hist_build, hist_slab, hist_free

   integer,  parameter :: dp = selected_real_kind(15, 300)
   integer,  parameter :: i8 = selected_int_kind(18)
   real(dp), parameter :: TWOPI = 8.0_dp * atan(1.0_dp)
   integer,  parameter :: CHUNK = 32 * 1024 * 1024   ! bytes read at a time
   integer,  parameter :: MAXLINES = CHUNK / 8        ! line slots per chunk
   integer,  parameter :: RBUF = 1024 * 1024          ! int64 read buffer (disk mode)
   character, parameter :: LF = achar(10)

   type :: hist_axis_t
      real(dp) :: x0 = 0.0_dp, dx = 1.0_dp, fold_lo = 0.0_dp
      integer  :: n = 1
      logical  :: fold = .false., circ = .false.
   end type hist_axis_t

   type :: hist_t
      integer     :: ncv = 0, icvb = 0, nblk = 1, nblk1 = 1, ns = 0, tlo = 1, thi = 0
      integer(i8) :: nt = 1
      type(hist_axis_t), allocatable :: ax(:)
      integer(i8), allocatable :: stride(:)
      integer(i8) :: n_records = 0     ! data lines in the file
      integer(i8) :: n_window  = 0     ! frames t_min..t_max
      integer(i8) :: n_used    = 0     ! frames in the n-D counts
      integer(i8) :: n_outbox  = 0     ! inside on s1, outside on another axis
      integer(i8), allocatable :: marg(:, :)            ! (nblk1, ns), all ranks; includes n_outbox frames
      integer,     allocatable :: own_lo(:), own_hi(:)  ! (0:nranks-1)
      logical     :: on_disk = .false.
      integer(i8) :: bytes_local = 0, bytes_slab = 0
      integer     :: ngroup = 0
      integer,     allocatable :: g_lo(:), g_hi(:), g_owner(:)
      integer,     allocatable :: cnt(:, :, :)          ! memory mode: owned slices
      character(len=512) :: prefix = ''
   end type hist_t

contains

   !============================================================================
   subroutine hist_build(h, path, ncv, icvb, ax, t_min, t_max, nblk, nblk1, budget, scratch, tag)
      type(hist_t),      intent(out) :: h
      character(len=*),  intent(in)  :: path, scratch, tag
      integer,           intent(in)  :: ncv, icvb, t_min, t_max, nblk, nblk1
      type(hist_axis_t), intent(in)  :: ax(ncv)
      integer(i8),       intent(in)  :: budget       ! bytes per rank
      integer :: i, r, np, me, nown_max, nslab, g, lo
      integer(i8) :: nrec_mine, k0, bslice, bbuf

      np = par_size();  me = par_rank()
      if (nblk < 1 .or. nblk1 < 1) call par_die('hist_build: nblk must be >= 1')
      if (icvb < 1 .or. icvb > ncv) call par_die('hist_build: bad bucket axis')
      h%ncv = ncv;  h%icvb = icvb;  h%nblk = nblk;  h%nblk1 = nblk1
      allocate(h%ax(ncv), h%stride(ncv))
      h%ax = ax
      h%ns = ax(icvb)%n
      h%nt = 1;  h%stride = 0
      do i = 1, ncv
         if (ax(i)%n < 1) call par_die('hist_build: an axis has no nodes')
         if (i == icvb) cycle
         h%stride(i) = h%nt
         if (h%nt > huge(1_i8) / 8 / int(ax(i)%n, i8)) call par_die('hist_build: too many bins')
         h%nt = h%nt * int(ax(i)%n, i8)
      end do

      ! ---- pass 1: data lines in my byte range -> global frame numbers ------------
      call scan_file(h, path, .false., 0_i8, nrec_mine)
      call par_exscan_i8(nrec_mine, k0)
      h%n_records = nrec_mine
      call par_sum_i8(h%n_records)
      if (h%n_records == 0) call par_die('no data lines in '//trim(path))
      h%tlo = max(1, t_min)
      if (t_max < 0) then
         if (h%n_records > huge(1)) call par_die('more than 2^31 frames in '//trim(path))
         h%thi = int(h%n_records)
      else
         h%thi = t_max
      end if
      if (int(h%thi, i8) > h%n_records) call par_die('t_max > number of frames in '//trim(path))
      if (h%thi < h%tlo) call par_die('t_max < t_min for '//trim(path))
      h%n_window = int(h%thi - h%tlo + 1, i8)

      ! ---- ownership of the s1 nodes ----------------------------------------------
      allocate(h%own_lo(0:np-1), h%own_hi(0:np-1))
      nown_max = 0
      do r = 0, np - 1
         h%own_lo(r) = int(int(r, i8) * h%ns / np) + 1
         h%own_hi(r) = int(int(r + 1, i8) * h%ns / np)
         nown_max = max(nown_max, h%own_hi(r) - h%own_lo(r) + 1)
      end do

      ! ---- memory or disk ------------------------------------------------------------
      bslice = h%nt * int(nblk, i8) * 4_i8
      h%bytes_local = bslice * int(h%ns, i8)
      if (np == 1) then
         h%on_disk = h%bytes_local > budget
      else
         h%on_disk = h%bytes_local + bslice * int(nown_max, i8) > budget
      end if
      if (.not. h%on_disk) then
         h%ngroup = 0
         allocate(h%g_lo(np), h%g_hi(np), h%g_owner(np))
         do r = 0, np - 1
            if (h%own_hi(r) < h%own_lo(r)) cycle
            h%ngroup = h%ngroup + 1
            h%g_lo(h%ngroup) = h%own_lo(r);  h%g_hi(h%ngroup) = h%own_hi(r)
            h%g_owner(h%ngroup) = r
         end do
         h%bytes_slab = bslice * int(nown_max, i8)
      else
         bbuf  = min(64_i8 * 1024_i8 * 1024_i8, budget / 2)   ! write buffers, roughly
         nslab = int(min(int(h%ns, i8), max(0_i8, (budget - bbuf) / bslice)))
         if (nslab < 1) call par_die('one s1 slice of the histogram does not fit in the '// &
              'memory budget (MEMLIMIT): coarsen the grids of the other CVs or use fewer blocks')
         h%ngroup = 0
         do r = 0, np - 1
            if (h%own_hi(r) >= h%own_lo(r)) &
               h%ngroup = h%ngroup + (h%own_hi(r) - h%own_lo(r)) / nslab + 1
         end do
         allocate(h%g_lo(h%ngroup), h%g_hi(h%ngroup), h%g_owner(h%ngroup))
         g = 0
         do r = 0, np - 1
            lo = h%own_lo(r)
            do while (lo <= h%own_hi(r))
               g = g + 1
               h%g_lo(g) = lo;  h%g_hi(g) = min(h%own_hi(r), lo + nslab - 1)
               h%g_owner(g) = r
               lo = h%g_hi(g) + 1
            end do
         end do
         h%bytes_slab = bslice * int(nslab, i8)
         h%prefix = trim(scratch)//'/'//trim(tag)
      end if

      ! ---- pass 2: bin the frames -------------------------------------------------------
      allocate(h%marg(nblk1, h%ns));  h%marg = 0
      call scan_file(h, path, .true., k0, nrec_mine)
      call par_sum_i8(h%n_used)
      call par_sum_i8(h%n_outbox)
      call sum_marg(h)
   end subroutine hist_build

   ! marg(nblk, ns) summed over ranks
   subroutine sum_marg(h)
      type(hist_t), intent(inout) :: h
      integer(i8), allocatable :: flat(:)
      allocate(flat(int(h%nblk1, i8) * h%ns))
      flat = reshape(h%marg, [size(flat)])
      call par_sum_i8(flat)
      h%marg = reshape(flat, [h%nblk1, h%ns])
   end subroutine sum_marg

   !============================================================================
   ! scan_file: read my byte range of the COLVAR in chunks.
   !   bin = .false.: count my data lines (nrec).
   !   bin = .true. : bin the frames; k0 = data lines before my range.
   !============================================================================
   subroutine scan_file(h, path, bin, k0, nrec)
      type(hist_t),     intent(inout) :: h
      character(len=*), intent(in)    :: path
      logical,          intent(in)    :: bin
      integer(i8),      intent(in)    :: k0
      integer(i8),      intent(out)   :: nrec
      character(len=:), allocatable :: buf
      character :: c1
      integer(i8) :: fsize, b0, b1, cur, base, n
      integer :: u, ios, fill, p, q, nl, np, me, carry
      integer, allocatable :: ls(:), le(:)
      logical :: skip_first, done, eof
      ! deposit state
      integer, allocatable :: loc(:, :, :)
      integer, allocatable :: wunit(:), wfill(:)
      integer(i8), allocatable :: wbuf(:, :)
      integer :: gw, g, wcap
      integer, allocatable :: grp_of(:)

      np = par_size();  me = par_rank()
      open(newunit=u, file=path, access='stream', form='unformatted', status='old', &
           action='read', iostat=ios)
      if (ios /= 0) call par_die('cannot open COLVAR: '//trim(path))
      inquire(unit=u, size=fsize)
      b0 = int(me, i8) * fsize / np
      b1 = int(me + 1, i8) * fsize / np
      skip_first = .false.
      if (b0 > 0) then                        ! a line starting before b0 is not mine
         read(u, pos=b0) c1                   ! byte at offset b0-1
         skip_first = (c1 /= LF)
      end if

      if (bin) then
         if (.not. h%on_disk) then
            allocate(loc(h%nt, h%nblk, h%ns))
            loc = 0
         else
            allocate(grp_of(h%ns))
            do g = 1, h%ngroup
               grp_of(h%g_lo(g):h%g_hi(g)) = g
            end do
            gw = h%ngroup
            wcap = int(max(4096_i8, min(65536_i8, 8_i8 * 1024_i8 * 1024_i8 / int(gw, i8))))
            allocate(wunit(gw), wfill(gw), wbuf(wcap, gw))
            wfill = 0
            do g = 1, gw
               open(newunit=wunit(g), file=scratch_name(h, g, me), access='stream', &
                    form='unformatted', status='replace', action='write', iostat=ios)
               if (ios /= 0) call par_die('cannot create scratch file '// &
                    scratch_name(h, g, me)//' (SCRATCH directory)')
            end do
         end if
      end if

      allocate(character(len=CHUNK) :: buf)
      allocate(ls(MAXLINES), le(MAXLINES))
      nrec = 0
      cur  = b0                 ! offset of the next byte to read
      carry = 0                 ! bytes kept at the front of buf
      done = .false.
      do while (.not. done)
         n = min(int(CHUNK - carry, i8), fsize - cur)
         if (n > 0) read(u, pos=cur + 1) buf(carry + 1:carry + int(n))
         base = cur - carry     ! file offset of buf(1:1)
         fill = carry + int(n)
         cur  = cur + n
         eof  = (cur >= fsize)
         ! ---- split into lines that start in [b0, b1) ----
         nl = 0
         p = 1
         do
            q = index(buf(p:fill), LF)
            if (q == 0) then
               if (eof .and. p <= fill) then       ! last line without a newline
                  q = fill + 1
               else
                  exit
               end if
            else
               q = p + q - 1
            end if
            if (skip_first) then
               skip_first = .false.
            else if (base + p - 1 >= b1) then
               done = .true.;  exit
            else
               nl = nl + 1
               ls(nl) = p;  le(nl) = q - 1
               if (nl == MAXLINES) then
                  call do_lines()
                  nl = 0
               end if
            end if
            p = q + 1
            if (p > fill) exit
         end do
         if (nl > 0) call do_lines()
         if (done .or. eof) exit
         carry = fill - p + 1
         if (carry >= CHUNK) call par_die('COLVAR line longer than the read buffer in '//trim(path))
         if (carry > 0) buf(1:carry) = buf(p:fill)
      end do
      close(u)

      if (bin) then
         if (.not. h%on_disk) then
            call gather_slices(h, loc)
         else
            do g = 1, gw
               if (wfill(g) > 0) write(wunit(g)) wbuf(1:wfill(g), g)
               close(wunit(g))
            end do
            call par_barrier()
         end if
      end if

   contains

      ! one batch of lines buf(ls(i):le(i)), i = 1..nl
      subroutine do_lines()
         integer, allocatable :: isrec(:)
         integer(i8), allocatable :: kk(:), lin(:)
         integer, allocatable :: is1v(:), bv(:), b1v(:), o1v(:)
         integer :: i, e, j, is1, ios2
         integer(i8) :: it, k
         real(dp) :: v(h%ncv + 1)
         logical :: ok
         allocate(isrec(nl))
         !$omp parallel do default(shared) private(i, e, j) schedule(static)
         do i = 1, nl
            e = le(i)
            j = index(buf(ls(i):e), '#')
            if (j > 0) e = ls(i) + j - 2
            le(i) = e
            isrec(i) = 0
            if (e >= ls(i)) then
               if (len_trim(buf(ls(i):e)) > 0) isrec(i) = 1
            end if
         end do
         !$omp end parallel do
         if (.not. bin) then
            nrec = nrec + sum(isrec)
            return
         end if
         allocate(kk(nl), lin(nl), is1v(nl), bv(nl), b1v(nl), o1v(nl))
         do i = 1, nl                         ! global frame numbers (serial prefix)
            nrec = nrec + isrec(i)
            kk(i) = merge(k0 + nrec, 0_i8, isrec(i) == 1)
         end do
         !$omp parallel do default(shared) private(i, k, v, ios2, is1, it, ok) schedule(static)
         do i = 1, nl
            is1v(i) = 0;  bv(i) = 0;  b1v(i) = 0;  o1v(i) = 0;  lin(i) = 0
            k = kk(i)
            if (k < int(h%tlo, i8) .or. k > int(h%thi, i8)) cycle
            call parse_reals(buf(ls(i):le(i)), v, ios2)
            if (ios2 /= 0) then
               is1v(i) = -1;  cycle
            end if
            call bin_frame(h, v(2:h%ncv + 1), is1, it, ok)
            if (is1 == 0) cycle
            b1v(i) = 1 + int((k - int(h%tlo, i8)) * int(h%nblk1, i8) / h%n_window)
            o1v(i) = is1
            if (.not. ok) then
               is1v(i) = -2;  cycle            ! counted in marg only
            end if
            is1v(i) = is1;  lin(i) = it
            bv(i) = 1 + int((k - int(h%tlo, i8)) * int(h%nblk, i8) / h%n_window)
         end do
         !$omp end parallel do
         do i = 1, nl
            if (is1v(i) == -1) call par_die('cannot parse COLVAR line in '//trim(path))
         end do
         h%n_outbox = h%n_outbox + count(is1v == -2)
         if (.not. h%on_disk) then
            !$omp parallel do default(shared) private(i) schedule(static)
            do i = 1, nl
               if (is1v(i) <= 0) cycle
               !$omp atomic
               loc(lin(i), bv(i), is1v(i)) = loc(lin(i), bv(i), is1v(i)) + 1
            end do
            !$omp end parallel do
         end if
         do i = 1, nl
            if (o1v(i) > 0) h%marg(b1v(i), o1v(i)) = h%marg(b1v(i), o1v(i)) + 1
            if (is1v(i) <= 0) cycle
            h%n_used = h%n_used + 1
            if (h%on_disk) then
               g = grp_of(is1v(i))
               wfill(g) = wfill(g) + 1
               wbuf(wfill(g), g) = lin(i) + h%nt * (int(bv(i) - 1, i8) + &
                                   int(h%nblk, i8) * int(is1v(i) - h%g_lo(g), i8))
               if (wfill(g) == wcap) then
                  write(wunit(g)) wbuf(1:wcap, g)
                  wfill(g) = 0
               end if
            end if
         end do
      end subroutine do_lines

   end subroutine scan_file

   !============================================================================
   ! memory mode: sum the s1 slices of every rank's local histogram onto owners
   !============================================================================
   subroutine gather_slices(h, loc)
      type(hist_t), intent(inout) :: h
      integer, allocatable, intent(inout) :: loc(:, :, :)
      integer :: r, is1, me, idum(1)
      integer(i8) :: ns1
      me = par_rank()
      if (par_size() == 1) then
         call move_alloc(loc, h%cnt)        ! own range = 1..ns
         return
      end if
      allocate(h%cnt(h%nt, h%nblk, h%own_lo(me):h%own_hi(me)))
      ns1 = h%nt * int(h%nblk, i8)
      do r = 0, par_size() - 1
         do is1 = h%own_lo(r), h%own_hi(r)
            if (r == me) then
               call par_reduce_i4(loc(:, :, is1), h%cnt(:, :, is1), ns1, r)
            else
               call par_reduce_i4(loc(:, :, is1), idum, ns1, r)
            end if
         end do
      end do
      deallocate(loc)
   end subroutine gather_slices

   !============================================================================
   ! hist_slab: counts c(nt, nblk, g_lo:g_hi) of group g (call on its owner only).
   ! Memory mode: hands over the owned slices (once).  Disk mode: reads the
   ! scratch files of every rank for this group and deletes them.
   !============================================================================
   subroutine hist_slab(h, g, c)
      type(hist_t), intent(inout) :: h
      integer,      intent(in)    :: g
      integer, allocatable, intent(out) :: c(:, :, :)
      integer, allocatable :: flat(:)
      integer(i8), allocatable :: rb(:)
      integer(i8) :: fsize, nrec, i0, n, ntot, i
      integer :: w, u, ios
      if (h%g_owner(g) /= par_rank()) call par_die('hist_slab: group not owned by this rank')
      if (.not. h%on_disk) then
         if (.not. allocated(h%cnt)) call par_die('hist_slab: slab already taken')
         call move_alloc(h%cnt, c)
         return
      end if
      ntot = h%nt * int(h%nblk, i8) * int(h%g_hi(g) - h%g_lo(g) + 1, i8)
      allocate(flat(ntot));  flat = 0
      allocate(rb(RBUF))
      do w = 0, par_size() - 1
         open(newunit=u, file=scratch_name(h, g, w), access='stream', form='unformatted', &
              status='old', action='read', iostat=ios)
         if (ios /= 0) call par_die('cannot open scratch file '//scratch_name(h, g, w))
         inquire(unit=u, size=fsize)
         nrec = fsize / 8
         i0 = 0
         do while (i0 < nrec)
            n = min(int(RBUF, i8), nrec - i0)
            read(u, pos=i0 * 8 + 1) rb(1:n)
            !$omp parallel do default(shared) private(i) schedule(static)
            do i = 1, n
               !$omp atomic
               flat(rb(i)) = flat(rb(i)) + 1
            end do
            !$omp end parallel do
            i0 = i0 + n
         end do
         close(u, status='delete')
      end do
      allocate(c(h%nt, h%nblk, h%g_lo(g):h%g_hi(g)))
      c = reshape(flat, shape(c))
   end subroutine hist_slab

   subroutine hist_free(h)
      type(hist_t), intent(inout) :: h
      if (allocated(h%cnt)) deallocate(h%cnt)
      if (allocated(h%marg)) deallocate(h%marg)
   end subroutine hist_free

   function scratch_name(h, g, w) result(s)
      type(hist_t), intent(in) :: h
      integer,      intent(in) :: g, w
      character(len=:), allocatable :: s
      character(len=32) :: t
      write(t, '(A,I0,A,I0,A)') '_g', g, '_w', w, '.bin'
      s = trim(h%prefix)//trim(t)
   end function scratch_name

   !============================================================================
   ! bin_frame: node of the s1 axis (is1 = 0: outside) and linear index it of
   ! the other axes (ok = .false.: outside on one of them).
   !============================================================================
   pure subroutine bin_frame(h, x, is1, it, ok)
      type(hist_t), intent(in)  :: h
      real(dp),     intent(in)  :: x(:)
      integer,      intent(out) :: is1
      integer(i8),  intent(out) :: it
      logical,      intent(out) :: ok
      integer :: i, j
      it = 1;  ok = .false.
      is1 = node_of(h%ax(h%icvb), x(h%icvb))
      if (is1 == 0) return
      do i = 1, h%ncv
         if (i == h%icvb) cycle
         j = node_of(h%ax(i), x(i))
         if (j == 0) return
         it = it + int(j - 1, i8) * h%stride(i)
      end do
      ok = .true.
   end subroutine bin_frame

   pure integer function node_of(a, x) result(j)
      type(hist_axis_t), intent(in) :: a
      real(dp),          intent(in) :: x
      real(dp) :: xw, r
      xw = x
      if (a%fold) xw = wrap_to_range(x, a%fold_lo, TWOPI)
      r = (xw - a%x0) / a%dx
      j = 0
      if (.not. (abs(r) < 1.0e9_dp)) return          ! NaN / far away
      j = nint(r) + 1
      if (a%circ) then
         j = modulo(j - 1, a%n) + 1
      else if (j < 1 .or. j > a%n) then
         j = 0
      end if
   end function node_of

   ! same as wrap_to_range of the original program
   pure real(dp) function wrap_to_range(x, xmin, period) result(xw)
      real(dp), intent(in) :: x, xmin, period
      xw = x - period * floor((x - xmin) / period)
      if (xw >= xmin + period) xw = xmin
      if (xw <  xmin)          xw = xmin
   end function wrap_to_range

end module bs_hist
