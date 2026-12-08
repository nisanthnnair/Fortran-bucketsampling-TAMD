! bucket_reweight_nobias.f90  —  version 2.3 (USER_MANUAL.md, docs/methods_GAUSS_SPLINE.tex)
!
! VERSION 2.3: STITCH HYBRID (option; default stays EXACT): exact increments of the fits, except on the
!   two intervals at a node shared by two buckets, which use the trapezoid rule with
!   the inverse-variance averaged mean force at the shared node.  All three profiles
!   (exact, trapezoid, hybrid) are written to free_energy_1D.dat.
! VERSION 2.2: FIT GAUSS stitches the buckets by the exact (analytic) integral of the
!   Gaussian fits, F_fit(s_i) - F_fit(s_i-1) per grid interval, and also by the
!   trapezoid rule of the mean forces (version 2.1); both are written to
!   free_energy_1D.dat.  Keyword STITCH EXACT (default) | TRAPEZOID selects the one
!   used for the n-D, T_phys and 2D outputs.  FIT SPLINE: trapezoid, as before.
!
! Bucket-sampling free energy WITHOUT metadynamics reweighting
! Fortran 2008 + OpenMP, optional MPI (bs_mpi.F90, -DUSE_MPI); no other libraries.
!
! VERSION 2.1, FIT GAUSS (default):
!   per bucket an n-D histogram of all CVs (bs_hist.f90: memory or disk mode,
!   MPI-parallel; numbers read by bs_parse.f90), its 1D marginal F_h(s1) at
!   T_ext, a weighted Gaussian fit (bs_gfit.f90) -> mean force; stitching with
!   inverse-variance weights at shared nodes and block-jackknife errors;
!   F(s1,..,sn) = F1d + Delta F(s_r|s1) -> free_energy_nD.bin (FORMAT_nD.md);
!   projection at T_phys with a grid-sensitivity check; 2D surfaces (PRINT2D
!   list) at T_ext and T_phys.  Keywords: FIT, PRINT2D, BLOCKS, NDBLOCKS,
!   MEMLIMIT, SCRATCH (USER_MANUAL.md, section 3.3).
! FIT SPLINE: the original method described below (no padding bins; the
!   minimum is taken over all nodes).
!
! ORIGINAL METHOD (FIT SPLINE).  WHAT IT DOES (per bucket / window):
!   1. Reads that bucket's COLVAR file (time + collective-variable columns).
!   2. Builds the RAW probability (no metadynamics weights; every frame counts
!      as 1).  ncv=1: P(s) on the bucket CV.  ncv>1: joint histogram of every
!      CV, then the marginal P(s1) at T_phys.  The joint P and the
!      n-dimensional free energy are not stored.
!      Bucket-CV axis: EXTENDED grid (two extra bins each side of [gmin,gmax])
!      so spline end conditions sit away from the bucket edges.  A torsion
!      (iwrap=1) whose window is a full 2*pi uses unique circular bins
!      instead (+pi identified with -pi).  Partial torsion windows still pad;
!      samples are folded by 2*pi into the pad.
!      Other CVs: that CV's GLOBAL lattice (full 2*pi period -> unique bins).
!   3. Free energy along the bucket CV, printed to free_energy_bucket.dat:
!        ncv=1:  F(s)  = -kB*T_ext  * ln P(s)
!        ncv>1:  F(s1) = -kB*T_phys * ln P(s1)
!      with P(s1) the normalized marginal of exp(-F_joint/kT_phys).
!   4. Fits a CUBIC SPLINE to F(s): periodic BCs (C2 around the circle) when
!      iwrap=1 and the window spans 2*pi; not-a-knot on the padded unwrapped
!      grid otherwise.  dF/ds is evaluated for stitching; at a periodic seam
!      the last-bucket wall (+pi) is averaged with bucket-1 (-pi).
!   Buckets are then stitched by trapezoidal integration of those mean forces
!   on the global user lattice (unchanged).
!
! OUTPUTS
!   <folder>/free_energy_bucket.dat :  s, P(s), F(s)  (extended grid: +2 bins
!                                                      each side of user [gmin,gmax])
!   <folder>/gradients.dat   :  s, F(s), dF/ds  (extended through gmax+2*dgrid;
!                               stitching still uses only user gmin..gmax-dgrid)
!   ./free_energy_1D.dat     :  s, F(s)   (stitched 1D profile, along bucket CV)
!   ./free_energy_2D.dat     :  s1, s2, F(s1,s2), P(s2|s1)   (only if PRINT2D)
!
! INPUT FILE (bucketsampling.inp) — see USER_MANUAL.md for a short guide
!     nbucket
!     ncv
!     iwrap(1:ncv)            ! 0/1; 1 = torsion, period 2*pi
!     icv_bucket              ! which CV carries the bucket bias (1..ncv)
!     T_phys  T_ext           ! K.  ncv=1 uses only T_ext.  ncv>1: T_ext is kT
!                             ! in F_joint=-kT_ext ln P_joint; T_phys is the
!                             ! temperature of the marginal F(s1).
!     ---- GLOBAL GRIDS (one line per CV, in CV order) ----
!        gmin gmax nbin       ! nbin = intervals; dgrid = (gmax-gmin)/nbin
!                             ! gmin/gmax may be -pi or pi
!                             ! This defines ONE uniform lattice per CV for
!                             ! all buckets (no per-window nbin guessing).
!     ---- per bucket ----
!        folder
!        wmin wmax            ! window on the BUCKET CV only (edges; may be
!                             ! -pi/pi or numeric). Snapped onto the global
!                             ! lattice of icv_bucket if slightly off.
!        t_min t_max
!        w_cv  w_hill         ! UNUSED
!     ---- optional ----
!        PRINT2D
!        icv2                 ! uses that CV's GLOBAL grid (must ≠ icv_bucket)
!
! PERIODIC GRIDS: prefer global limits -pi / pi so width = 2*pi exactly.
! If iwrap=1 but (gmax-gmin) is not 2*pi, a WARNING about boundary
! discontinuities is printed.
!
! Example: bias on CV2, 2D along CV1
!     icv_bucket = 2
!     global CV1: -pi  pi  44
!     global CV2: -pi  pi  44
!     buckets: windows (-pi,-1), (-1,1), (1,pi) on CV2 only
!     PRINT2D: 1
!
! RUN:   ./bucket_reweight_nobias  [input.inp]  [ROOT]
!        OMP_NUM_THREADS controls threads (see run_bucket_reweight_nobias.sh).
!
! Build: ./run_bucket_reweight_nobias.sh  (gfortran -fopenmp -O3).
!===============================================================================
program bucket_reweight_nobias
   use omp_lib
   use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_is_nan
   use, intrinsic :: iso_fortran_env, only: output_unit
   use bs_mpi
   use bs_hist
   use bs_gfit
   implicit none

   ! ---- precision and physical constants ------------------------------------
   integer,  parameter :: dp       = selected_real_kind(15, 300)
   integer,  parameter :: i8       = selected_int_kind(18)
   integer,  parameter :: i4       = selected_int_kind(9)
   integer,  parameter :: HIST_CHUNK = 200000   ! dummy frame buffer
   integer,  parameter :: HIST_WORK  = 262144   ! dummy slice of one s1 column
   real(dp), parameter :: KB       = 8.314472e-3_dp   ! kJ/(mol*K)
   real(dp), parameter :: MIN_PROB = 1.0e-32_dp       ! floor inside the log
   real(dp), parameter :: GRID_ERR = 1.0e-4_dp        ! bucket-tiling / snap tolerance
   real(dp), parameter :: TWOPI    = 8.0_dp * atan(1.0_dp)  ! 2*pi (dihedral period)
   real(dp), parameter :: PI       = 0.5_dp * TWOPI         ! pi  (for -pi/pi input tokens)

   ! ---- a derived type describing one bucket --------------------------------
   type :: bucket_t
      character(len=256)    :: folder
      real(dp), allocatable :: gmin(:), gmax(:), dgrid(:)   ! per-CV (window or full)
      integer,  allocatable :: nbin(:)                      ! intervals on that range
      integer               :: t_min, t_max
   end type bucket_t

   type :: i4buf_t                          ! int32 slice (n-D counts of one s1 node)
      integer, allocatable :: a(:, :)
   end type i4buf_t

   type :: map_t                            ! merged / grouped bins of the other CVs
      logical     :: identity = .true.
      integer(i8) :: ntm = 1
      integer     :: ng = 1
      integer(i8), allocatable :: m(:)      ! original bin -> merged bin
      real(dp),    allocatable :: w(:)      ! original bins per merged bin
      integer,     allocatable :: grp(:)    ! group (index along the 2D CV) of each merged bin
   end type map_t

   ! ---- global configuration (host-associated in the routines below) --------
   integer                      :: nbucket, ncv, icv_bucket
   integer,        allocatable  :: iwrap(:)
   real(dp)                     :: t_phys, t_ext   ! ncv=1: only t_ext.  ncv>1: both (see header)
   type(bucket_t), allocatable  :: buckets(:)

   ! ---- GLOBAL uniform lattice per CV (defined once in the input) -----------
   ! All buckets inherit these; the bucket CV only overrides gmin/gmax by its
   ! window edges.  dgrid is therefore identical in every window by construction.
   real(dp), allocatable :: glob_gmin(:), glob_gmax(:), glob_dgrid(:)
   integer,  allocatable :: glob_nbin(:)

   ! ---- stitching data (1D profile along the bucket CV) ---------------------
   real(dp), allocatable :: dfds_all(:)     ! mean force on the global s1 lattice
   integer               :: ngrid1
   real(dp), allocatable :: fes1(:)         ! 1D free energy F(s1), size ngrid1
   real(dp)              :: gridmin1, dgrid1 ! global bucket-CV grid origin/step

   ! ---- optional 2D free-energy surface (PRINT2D block) ---------------------
   logical  :: want_2d   = .false.          ! set .true. if a PRINT2D block is found
   integer  :: icv2      = 0                 ! 2nd CV index (1-based) for the surface
   integer  :: ngrid2    = 0                 ! number of grid points along CV2 (incl. endpoint)
   integer  :: nbin2     = 0                 ! number of INTERVALS along PRINT2D CV
   real(dp) :: gridmin2  = 0.0_dp, gridmax2 = 0.0_dp, dgrid2 = 0.0_dp

   ! ---- version 2.1 keywords (after the buckets; see USER_MANUAL.md) -------------
   logical  :: fit_gauss = .true.           ! FIT GAUSS (default) or FIT SPLINE (original)
   integer  :: fit_k = 0                    ! FIT GAUSS K r: K spacings (0: window nodes/2)
   real(dp) :: fit_r = 1.2_dp               !               width = r * spacing
   integer  :: nblk1 = 10                   ! BLOCKS: jackknife blocks of the 1D marginals
   integer  :: nblkn = 10                   ! NDBLOCKS: time blocks kept in the n-D histogram
   real(dp) :: memlimit_gb = 0.0_dp         ! MEMLIMIT (GB per process; 0: automatic)
   character(len=512) :: scratch_dir = ''   ! SCRATCH directory (default: ROOT)
   ! ---- FIT GAUSS: per-bucket histograms and jackknife mean forces ------------
   type(hist_t), allocatable :: hists(:)
   real(dp),     allocatable :: dfds_jk(:, :) ! (ngrid1, nblk1)
   real(dp),     allocatable :: sig1(:)       ! error of fes1 (GAUSS)
   real(dp),     allocatable :: fj1(:, :)     ! jackknife profiles of fes1 (ngrid1, nblk1)
   logical,      allocatable :: mask1(:)      ! GAUSS: node inside the sampled range of its bucket
   real(dp),     allocatable :: mf_w(:)       ! GAUSS: summed inverse-variance weights of dF/ds
   ! ---- version 2.2: analytic integration of the fits (STITCH EXACT) -----------
   ! interval i of the global s1 lattice = [node i-1, node i] (periodic: interval 1 =
   ! [node ngrid1, node 1]).  inc_d: inverse-variance weighted increment F_fit(i) -
   ! F_fit(i-1) of the bucket(s) whose fit range contains the interval; inc_w: summed
   ! weights (0: no bucket covers it -> trapezoid of the mean forces); inc_jk: jackknife.
   integer, parameter :: ST_EXACT = 1, ST_TRAP = 2, ST_HYBRID = 3
   integer  :: stitch_mode = ST_EXACT       ! STITCH EXACT (default) | HYBRID | TRAPEZOID: profile
                                            ! used for the n-D, T_phys and 2D outputs
   integer,      allocatable :: nbk_node(:) ! number of buckets whose fit range contains the node
   real(dp),     allocatable :: inc_d(:), inc_w(:), inc_jk(:, :)
   real(dp),     allocatable :: fes1_x(:), sig1_x(:), fes1_t(:), sig1_t(:)   ! the three profiles
   real(dp),     allocatable :: fes1_h(:), sig1_h(:)
   real(dp),     allocatable :: fj1_x(:, :), fj1_t(:, :), fj1_h(:, :)

   ! ---- FIT GAUSS n-D output (nd_outputs and its helpers) ----------------------
   integer               :: nd_u = -1
   integer(i8)           :: nd_hdr = 0, nd_nt = 1
   real(dp)              :: nd_dvol = 1.0_dp, nd_fmin_loc = 0.0_dp
   real(dp), parameter   :: LNONE = -1.0e300_dp     ! ln of an empty sum
   real(dp), allocatable :: nd_lnode(:), nd_ljk(:), nd_have(:), nd_lf(:)
   real(dp), allocatable :: nd_nall(:)                ! all frames at each s1 node (also off-grid)
   real(dp), allocatable :: nd_c2(:), nd_p2(:), nd_p2c(:) ! PRINT2D surfaces (flattened)
   integer               :: n2d = 0                  ! PRINT2D: number of CVs
   integer,  allocatable :: icv2_list(:), off2(:)    ! their CV numbers, offsets in nd_c2/p2
   type(map_t)           :: map1(2)                  ! 1D grid check: 2x, 4x
   type(map_t), allocatable :: map2f(:), map2c(:)    ! 2D: own grid, rest merged 2x

   character(len=256) :: inp_file, root
   integer            :: ib
   real(dp)           :: t_start, t_end, gridmax1

   ! -------------------------------------------------------------------------
   ! MPI (bs_mpi; a no-op without -DUSE_MPI).  Every rank reads the input;
   ! only rank 0 prints and writes files.  FIT GAUSS: all ranks share the
   ! histogramming.  FIT SPLINE (original method): rank 0 alone.
   ! -------------------------------------------------------------------------
   call par_init()
   if (.not. par_is_root()) open(unit=output_unit, file='/dev/null', action='write')

   ! -------------------------------------------------------------------------
   ! Command-line arguments:  arg1 = input file, arg2 = root directory.
   ! -------------------------------------------------------------------------
   call get_arg(1, inp_file, 'bucketsampling.inp')
   call get_arg(2, root,     '.')

   call read_input(trim(inp_file))
   if (len_trim(scratch_dir) == 0) scratch_dir = root
   if (.not. fit_gauss .and. n2d > 1) call die('PRINT2D: FIT SPLINE takes one CV only')
   call print_input_summary()
   if (.not. fit_gauss .and. .not. par_is_root()) then
      call par_finalize()
      stop
   end if

   ! -------------------------------------------------------------------------
   ! Global bucket-CV lattice: taken from the GLOBAL grid of icv_bucket
   ! (not reconstructed from window edges).  Windows must tile this lattice.
   ! -------------------------------------------------------------------------
   gridmin1 = glob_gmin(icv_bucket)
   gridmax1 = glob_gmax(icv_bucket)
   dgrid1   = glob_dgrid(icv_bucket)
   do ib = 2, nbucket
      if (buckets(ib-1)%gmin(icv_bucket) > buckets(ib)%gmin(icv_bucket) .or. &
          buckets(ib-1)%gmax(icv_bucket) > buckets(ib)%gmax(icv_bucket)) &
         call die('gridmin/gridmax must increase along the buckets')
      if (abs(buckets(ib-1)%gmax(icv_bucket) - buckets(ib)%gmin(icv_bucket)) > GRID_ERR) &
         call die('gridmax of bucket i must equal gridmin of bucket i+1')
   end do
   if (abs(buckets(1)%gmin(icv_bucket) - gridmin1) > GRID_ERR) &
      call die('first bucket window must start at the global bucket-CV gmin')
   if (abs(buckets(nbucket)%gmax(icv_bucket) - gridmax1) > GRID_ERR) &
      call die('last bucket window must end at the global bucket-CV gmax')

   ! Periodic commensurability warning (iwrap=1 on the bucket CV)
   if (iwrap(icv_bucket) == 1) then
      if (.not. spans_two_pi(gridmin1, gridmax1, dgrid1)) then
         write(*,'(A)') repeat('!', 70)
         write(*,'(A)') ' WARNING: iwrap=1 for the bucket CV, but the global lattice'
         write(*,'(A)') '          is NOT commensurate with a 2*pi periodic grid:'
         write(*,'(A,F14.8)') '            gridmax1 - gridmin1 = ', gridmax1 - gridmin1
         write(*,'(A,F14.8)') '            2*pi                = ', TWOPI
         write(*,'(A,F14.8)') '            |difference|        = ', abs(gridmax1 - gridmin1 - TWOPI)
         write(*,'(A)') '          Trapezoidal integration cannot close on the circle.'
         write(*,'(A)') '          Expect BOUNDARY DISCONTINUITIES in free_energy_1D.dat'
         write(*,'(A)') '          and in free_energy_2D.dat along the bucket CV.'
         write(*,'(A)') '          Fix: set the global bucket-CV grid to -pi  pi  N.'
         write(*,'(A)') repeat('!', 70)
      end if
   end if

   ! Number of mean-force / 1D-FES sample points:
   !   periodic full 2*pi: N UNIQUE nodes on [gridmin1, gridmax1); +pi == -pi
   !   otherwise:          inclusive endpoints on [gridmin1, gridmax1]
   if ((iwrap(icv_bucket) == 1) .and. spans_two_pi(gridmin1, gridmax1, dgrid1)) then
      ngrid1 = nint((gridmax1 - gridmin1) / dgrid1)   ! unique circular bins
   else
      ngrid1 = nint((gridmax1 - gridmin1) / dgrid1) + 1
   end if
   if (ngrid1 < 2) call die('global bucket-CV grid has fewer than 2 intervals')
   allocate(dfds_all(ngrid1))
   dfds_all = 0.0_dp

   write(*,'(A)') repeat('-', 70)
   write(*,'(A)') ' GLOBAL BUCKET-CV LATTICE'
   write(*,'(A,F12.6)') '   gridmin1 (bucket CV) : ', gridmin1
   write(*,'(A,F12.6)') '   gridmax1 (bucket CV) : ', gridmax1
   write(*,'(A,F12.6)') '   dgrid1 (from nbin)   : ', dgrid1
   write(*,'(A,I0)')    '   ngrid1 (MF samples)  : ', ngrid1
   if (iwrap(icv_bucket) == 1) then
      if (spans_two_pi(gridmin1, gridmax1, dgrid1)) then
         write(*,'(A)') '   periodic wrap        : YES  (iwrap=1, lattice spans 2*pi)'
         write(*,'(A)') '     unique nodes on [-pi, +pi); +pi is the same bin as -pi'
      else
         write(*,'(A)') '   periodic wrap        : values folded by 2*pi (lattice is not a full period)'
      end if
   end if
   write(*,'(A)') repeat('-', 70)

   ! -------------------------------------------------------------------------
   ! Per-bucket work (histogram -> F(s) -> spline -> dF/ds on the global lattice).
   ! -------------------------------------------------------------------------
   t_start = omp_get_wtime()
   if (fit_gauss) then
      allocate(hists(nbucket), dfds_jk(ngrid1, nblk1), mask1(ngrid1), mf_w(ngrid1))
      dfds_jk = 0.0_dp;  mask1 = .false.;  mf_w = 0.0_dp
      allocate(inc_d(ngrid1), inc_w(ngrid1), inc_jk(ngrid1, nblk1), nbk_node(ngrid1))
      inc_d = 0.0_dp;  inc_w = 0.0_dp;  inc_jk = 0.0_dp;  nbk_node = 0
      do ib = 1, nbucket
         call process_bucket_gauss(ib)
      end do
   else
      do ib = 1, nbucket
         call process_bucket(ib)
      end do
   end if
   t_end = omp_get_wtime()
   write(*,'(A)') repeat('-', 70)
   write(*,'(A,F0.3,A)') ' All per-bucket work done in ', t_end - t_start, ' s'

   ! -------------------------------------------------------------------------
   ! Stitch the 1D free-energy profile from the concatenated mean force.
   ! -------------------------------------------------------------------------
   if (fit_gauss) then
      call stitch_gauss()
      call nd_outputs()
   else
      call stitch()
   end if

   ! -------------------------------------------------------------------------
   ! Optional 2D free-energy surface  F(s1,s2) = -kT_ext ln P + F(s1).
   ! -------------------------------------------------------------------------
   if (want_2d .and. .not. fit_gauss) then
      call print_2D()
   else if (want_2d) then
      continue                                  ! FIT GAUSS: written by nd_outputs
   else
      write(*,'(A)') ' Exiting without computing 2D free energy surface....'
   end if

   write(*,'(A)') repeat('=', 70)
   write(*,'(A)') ' Done.'
   call par_finalize()

contains

   !===========================================================================
   !  Command-line helper: get argument i, or fall back to a default.
   !===========================================================================
   subroutine get_arg(i, val, default)
      integer,          intent(in)  :: i
      character(len=*), intent(out) :: val
      character(len=*), intent(in)  :: default
      integer :: length, stat
      call get_command_argument(i, val, length, stat)
      if (stat /= 0 .or. length == 0) val = default
   end subroutine get_arg

   !===========================================================================
   !  nbins: grid spacing -> number of grid points, nbin = nint((max-min)/d)+1
   !===========================================================================
   pure integer function nbins(gmin, gmax, dgrid)
      real(dp), intent(in) :: gmin, gmax, dgrid
      nbins = nint((gmax - gmin) / dgrid) + 1
   end function nbins

   !===========================================================================
   !  spans_two_pi: true if [gmin,gmax] is one dihedral period (2*pi).
   !  Then the node at gmin (-pi) and the node at gmax (+pi) are the same bin.
   !===========================================================================
   pure logical function spans_two_pi(gmin, gmax, dgrid) result(ok)
      real(dp), intent(in) :: gmin, gmax, dgrid
      ok = abs(gmax - gmin - TWOPI) <= max(0.5_dp * dgrid, 1.0e-3_dp)
   end function spans_two_pi

   !===========================================================================
   !  wrap_to_range: map x into [xmin, xmin+period).  The upper endpoint
   !  xmin+period (e.g. +pi) is folded onto xmin (e.g. -pi).
   !===========================================================================
   pure real(dp) function wrap_to_range(x, xmin, period) result(xw)
      real(dp), intent(in) :: x, xmin, period
      xw = x - period * floor((x - xmin) / period)
      if (xw >= xmin + period) xw = xmin
      if (xw <  xmin)          xw = xmin
   end function wrap_to_range

   !===========================================================================
   !  wrap_bin: fold a 1-based bin index onto 1..nbin (periodic lattice).
   !  nbin is the number of DISTINCT bins: +pi maps to the -pi bin.
   !===========================================================================
   pure integer function wrap_bin(ibin, nbin) result(k)
      integer, intent(in) :: ibin, nbin
      k = ibin
      if (nbin <= 0) return
      k = modulo(ibin - 1, nbin) + 1
   end function wrap_bin

   !===========================================================================
   !  fold_to_knots: map x onto the spline abscissa by a 2*pi image when wrap.
   !===========================================================================
   pure real(dp) function fold_to_knots(x, xmin, xmax, wrap) result(xw)
      real(dp), intent(in) :: x, xmin, xmax
      logical,  intent(in) :: wrap
      xw = x
      if (.not. wrap) return
      xw = wrap_to_range(x, xmin, TWOPI)
      if (xw > xmax) xw = xw - TWOPI
      if (xw < xmin) xw = xw + TWOPI
   end function fold_to_knots

   !===========================================================================
   !  get_record: read the next "useful" line from unit u.
   !  Skips blank lines and strips any trailing '#...' comment.  Returns
   !  ok=.false. at end-of-file.  Used for BOTH the input file and COLVAR.
   !===========================================================================
   subroutine get_record(u, line, ok)
      integer,          intent(in)  :: u
      character(len=*), intent(out) :: line
      logical,          intent(out) :: ok
      character(len=1024) :: buf
      integer :: ios, hpos
      ok = .false.
      do
         read(u, '(A)', iostat=ios) buf
         if (ios /= 0) return                 ! end of file / error
         hpos = index(buf, '#')               ! drop inline / full-line comments
         if (hpos > 0) buf = buf(1:hpos - 1)
         if (len_trim(buf) > 0) then
            line = buf
            ok   = .true.
            return
         end if
      end do
   end subroutine get_record

   !===========================================================================
   !  read_input: parse control file with GLOBAL grids + per-bucket windows.
   !===========================================================================
   subroutine read_input(fname)
      character(len=*), intent(in) :: fname
      integer :: u, ios, icv, nbin_line, nwin
      integer :: idummy1, idummy2               ! for the unused w_cv/w_hill line
      character(len=1024) :: line
      character(len=64)   :: snap_tag
      character(len=512)  :: tok, key
      integer :: pos
      logical :: ok
      real(dp) :: gmin_rd, gmax_rd, wmin, wmax, d_b

      open(newunit=u, file=fname, status='old', action='read', iostat=ios)
      if (ios /= 0) call die('cannot open input file: '//trim(fname))

      call need_record(u, line);  read(line, *) nbucket
      call need_record(u, line);  read(line, *) ncv
      allocate(iwrap(ncv))
      call need_record(u, line);  read(line, *) iwrap(1:ncv)   ! 1 = periodic torsion
      call need_record(u, line);  read(line, *) icv_bucket
      call need_record(u, line);  read(line, *) t_phys, t_ext   ! t_phys unused

      if (icv_bucket < 1 .or. icv_bucket > ncv) &
         call die('icv_bucket out of range 1..ncv')

      ! ---- GLOBAL uniform lattice for every CV (one line each, CV order) ----
      allocate(glob_gmin(ncv), glob_gmax(ncv), glob_dgrid(ncv), glob_nbin(ncv))
      do icv = 1, ncv
         call need_record(u, line)
         call parse_grid_line(line, gmin_rd, gmax_rd, nbin_line)
         if (nbin_line < 1) then
            write(0,'(A,I0)') '!!ERROR: global nbin < 1 for CV ', icv
            error stop 1
         end if
         if (gmax_rd <= gmin_rd) then
            write(0,'(A,I0)') '!!ERROR: global gmax <= gmin for CV ', icv
            error stop 1
         end if
         glob_gmin(icv)  = gmin_rd
         glob_gmax(icv)  = gmax_rd
         glob_nbin(icv)  = nbin_line
         glob_dgrid(icv) = (gmax_rd - gmin_rd) / real(nbin_line, dp)

         ! Warn early if a wrapped CV's global grid is not a full 2*pi period.
         if (iwrap(icv) == 1 .and. &
             .not. spans_two_pi(glob_gmin(icv), glob_gmax(icv), glob_dgrid(icv))) then
            write(*,'(A)') repeat('!', 70)
            write(*,'(A,I0,A)') ' WARNING: iwrap=1 for CV', icv, &
                 ', but its GLOBAL grid is NOT a 2*pi period:'
            write(*,'(A,F14.8)') '            gmax - gmin = ', glob_gmax(icv) - glob_gmin(icv)
            write(*,'(A,F14.8)') '            2*pi        = ', TWOPI
            write(*,'(A)') '          Expect BOUNDARY DISCONTINUITIES for this CV.'
            write(*,'(A)') '          Prefer:  -pi   pi   N'
            write(*,'(A)') repeat('!', 70)
         end if
      end do

      ! ---- per bucket: folder, window on bucket CV, times, unused ------------
      allocate(buckets(nbucket))
      d_b = glob_dgrid(icv_bucket)
      do ib = 1, nbucket
         allocate(buckets(ib)%gmin(ncv), buckets(ib)%gmax(ncv), &
                  buckets(ib)%dgrid(ncv), buckets(ib)%nbin(ncv))
         call need_record(u, line);  read(line, *) buckets(ib)%folder

         ! Window edges on the bucket CV only (no nbin — inherited from global).
         call need_record(u, line)
         call parse_window_line(line, wmin, wmax)
         if (wmax <= wmin) then
            write(0,'(A,I0)') '!!ERROR: window gmax <= gmin for bucket ', ib
            error stop 1
         end if

         ! Snap edges onto the global bucket-CV lattice (user-friendly for ±1 etc.)
         write(snap_tag,'(A,I0,A)') 'bucket ', ib, ' wmin'
         call snap_to_lattice(wmin, glob_gmin(icv_bucket), d_b, glob_nbin(icv_bucket), &
                              trim(snap_tag))
         write(snap_tag,'(A,I0,A)') 'bucket ', ib, ' wmax'
         call snap_to_lattice(wmax, glob_gmin(icv_bucket), d_b, glob_nbin(icv_bucket), &
                              trim(snap_tag))
         if (wmax <= wmin) then
            write(0,'(A,I0)') '!!ERROR: after lattice snap, empty window for bucket ', ib
            error stop 1
         end if

         nwin = nint((wmax - wmin) / d_b)
         if (nwin < 1) then
            write(0,'(A,I0)') '!!ERROR: window spans < 1 bin for bucket ', ib
            error stop 1
         end if
         if (abs((wmax - wmin) - real(nwin, dp) * d_b) > GRID_ERR) then
            write(0,'(A,I0)') '!!ERROR: window width is not an integer number of '// &
                 'global bins for bucket ', ib
            error stop 1
         end if

         ! Inherit full global grid for every CV, then override the bucket window.
         do icv = 1, ncv
            buckets(ib)%gmin(icv)  = glob_gmin(icv)
            buckets(ib)%gmax(icv)  = glob_gmax(icv)
            buckets(ib)%nbin(icv)  = glob_nbin(icv)
            buckets(ib)%dgrid(icv) = glob_dgrid(icv)
         end do
         buckets(ib)%gmin(icv_bucket)  = wmin
         buckets(ib)%gmax(icv_bucket)  = wmax
         buckets(ib)%nbin(icv_bucket)  = nwin
         buckets(ib)%dgrid(icv_bucket) = d_b   ! same as global, by construction

         call need_record(u, line);  read(line, *) buckets(ib)%t_min, buckets(ib)%t_max
         call need_record(u, line);  read(line, *) idummy1, idummy2  ! UNUSED
      end do

      ! ---- OPTIONAL KEYWORDS (any order, one per line; case-insensitive) --------
      !   PRINT2D            next line: icv2 (2D surface along the bucket CV and icv2)
      !   FIT GAUSS [K [r]]  Gaussian fit of each bucket's F_h(s1) (default; K = 0 or
      !                      absent: window nodes/2; r = width/spacing, default 1.2)
      !   FIT SPLINE         the original method (cubic spline, T_phys marginal)
      !   BLOCKS n           jackknife blocks of the 1D marginals (default 10, >= 2)
      !   NDBLOCKS n         time blocks kept in the n-D histogram (default 10, >= 1)
      !   MEMLIMIT x         memory budget per process in GB (default: half the free
      !                      memory / processes on the node); larger -> disk mode
      !   SCRATCH dir        directory of the disk-mode scratch files (default ROOT)
      do
         call get_record(u, line, ok)
         if (.not. ok) exit
         pos = 1
         call next_token(line, pos, tok, ok)
         call lower_token(tok, key)
         select case (trim(key))
         case ('print2d')
            ! next line: one or more CV numbers (FIT SPLINE: exactly one)
            call need_record(u, line)
            if (allocated(icv2_list)) deallocate(icv2_list)
            allocate(icv2_list(ncv))
            n2d = 0;  pos = 1
            do
               call next_token(line, pos, tok, ok)
               if (.not. ok) exit
               n2d = n2d + 1
               if (n2d > ncv) call die('PRINT2D: too many CVs')
               read(tok, *, iostat=ios) icv2_list(n2d)
               if (ios /= 0) call die('PRINT2D: expected CV numbers (integers)')
               if (icv2_list(n2d) == icv_bucket) call die('PRINT2D: a CV must differ from icv_bucket')
               if (icv2_list(n2d) < 1 .or. icv2_list(n2d) > ncv) call die('PRINT2D: CV out of range 1..ncv')
               if (count(icv2_list(1:n2d) == icv2_list(n2d)) > 1) call die('PRINT2D: a CV is listed twice')
            end do
            if (n2d == 0) call die('PRINT2D: expected icv2 (integer)')
            icv2 = icv2_list(1)
            want_2d = .true.
            gridmin2 = glob_gmin(icv2)
            gridmax2 = glob_gmax(icv2)
            nbin2    = glob_nbin(icv2)
            dgrid2   = glob_dgrid(icv2)
            ngrid2   = nbin2 + 1   ! inclusive endpoint for gnuplot; +pi wraps if periodic
         case ('fit')
            call next_token(line, pos, tok, ok)
            call lower_token(tok, key)
            select case (trim(key))
            case ('spline')
               fit_gauss = .false.
            case ('gauss')
               fit_gauss = .true.
               call next_token(line, pos, tok, ok)
               if (ok) then
                  read(tok, *, iostat=ios) fit_k
                  if (ios /= 0 .or. fit_k < 0) call die('FIT GAUSS: K must be an integer >= 0')
                  call next_token(line, pos, tok, ok)
                  if (ok) then
                     read(tok, *, iostat=ios) fit_r
                     if (ios /= 0 .or. fit_r <= 0.0_dp) call die('FIT GAUSS: r must be > 0')
                  end if
               end if
            case default
               call die('FIT must be GAUSS or SPLINE, got: '//trim(tok))
            end select
         case ('blocks', 'ndblocks')
            call next_token(line, pos, tok, ok)
            read(tok, *, iostat=ios) idummy1
            if (.not. ok .or. ios /= 0) call die(trim(key)//': expected an integer')
            if (trim(key) == 'blocks') then
               if (idummy1 < 2) call die('BLOCKS must be >= 2')
               nblk1 = idummy1
            else
               if (idummy1 < 1) call die('NDBLOCKS must be >= 1')
               nblkn = idummy1
            end if
         case ('stitch')
            call next_token(line, pos, tok, ok)
            call lower_token(tok, key)
            select case (trim(key))
            case ('hybrid')
               stitch_mode = ST_HYBRID
            case ('exact')
               stitch_mode = ST_EXACT
            case ('trapezoid')
               stitch_mode = ST_TRAP
            case default
               call die('STITCH must be HYBRID, EXACT or TRAPEZOID, got: '//trim(tok))
            end select
         case ('memlimit')
            call next_token(line, pos, tok, ok)
            read(tok, *, iostat=ios) memlimit_gb
            if (.not. ok .or. ios /= 0 .or. memlimit_gb <= 0.0_dp) &
               call die('MEMLIMIT: expected a positive number (GB)')
         case ('scratch')
            call next_token(line, pos, tok, ok)
            if (.not. ok) call die('SCRATCH: expected a directory')
            scratch_dir = tok
         case default
            call die('unknown keyword in the input: '//trim(tok)// &
                 '  (allowed: PRINT2D FIT STITCH BLOCKS NDBLOCKS MEMLIMIT SCRATCH)')
         end select
      end do
      close(u)
   end subroutine read_input

   !===========================================================================
   !  print_input_summary: echo every parsed input so mistakes are obvious.
   !===========================================================================
   subroutine print_input_summary()
      integer :: icv, iw
      integer(i8) :: mem_avail
      character(len=256) :: iwrap_str
      character(len=32)  :: tok, mem_txt

      write(*,'(A)') repeat('=', 70)
      write(*,'(A)') ' INPUT SUMMARY  (bucket_reweight_nobias)'
      write(*,'(A)') repeat('=', 70)
      write(*,'(A,A)')   '  input file              : ', trim(inp_file)
      write(*,'(A,A)')   '  root directory          : ', trim(root)
      write(*,'(A,I0)')  '  nbucket                 : ', nbucket
      write(*,'(A,I0)')  '  ncv                     : ', ncv

      iwrap_str = ''
      do iw = 1, ncv
         write(tok,'(I0)') iwrap(iw)
         if (iw == 1) then
            iwrap_str = adjustl(tok)
         else
            iwrap_str = trim(iwrap_str)//' '//adjustl(tok)
         end if
      end do
      write(*,'(A,A)')   '  iwrap(1:ncv)            : ', trim(iwrap_str)
      write(*,'(A)')      '    (1 = wrap torsion by 2*pi; -pi and +pi are the same bin)'
      write(*,'(A,I0,A,I0,A)') '  icv_bucket              : ', icv_bucket, &
           '   (COLVAR column ', icv_bucket + 1, ' = time+icv_bucket)'
      if (ncv == 1) then
         write(*,'(A,F12.4,A)') '  T_phys (K)              : ', t_phys, &
              '   [unused: single CV]'
         write(*,'(A,F12.4,A)') '  T_ext  (K)              : ', t_ext, &
              '   [F = -kT_ext ln P]'
      else
         write(*,'(A,F12.4,A)') '  T_phys (K)              : ', t_phys, &
              '   [marginal F(s1) = -kT_phys ln P(s1)]'
         write(*,'(A,F12.4,A)') '  T_ext  (K)              : ', t_ext, &
              '   [joint F = -kT_ext ln P; raw histogram, no bias weight]'
      end if
      write(*,'(A,F12.6,A)') '  kB * T_ext (kJ/mol)     : ', KB * t_ext, ''
      call available_memory(mem_avail)
      if (mem_avail > 0_i8) then
         call fmt_bytes(mem_avail, mem_txt)
         write(*,'(A,A)') '  available RAM           : ', trim(mem_txt)
      end if
      write(*,'(A,ES12.4)')  '  MIN_PROB               : ', MIN_PROB
      write(*,'(A,I0)')      '  OpenMP max threads     : ', omp_get_max_threads()
      write(*,'(A)') ''

      write(*,'(A)') '  ---- GLOBAL grids (uniform lattice per CV) ----'
      do icv = 1, ncv
         if (icv == icv_bucket) then
            write(*,'(A,I0,A,F12.6,A,F12.6,A,I0,A,F12.6)') &
                 '    CV', icv, '  [BUCKET]  gmin=', glob_gmin(icv), &
                 '  gmax=', glob_gmax(icv), &
                 '  nbin=', glob_nbin(icv), &
                 '  dgrid=', glob_dgrid(icv)
         else
            write(*,'(A,I0,A,F12.6,A,F12.6,A,I0,A,F12.6)') &
                 '    CV', icv, '           gmin=', glob_gmin(icv), &
                 '  gmax=', glob_gmax(icv), &
                 '  nbin=', glob_nbin(icv), &
                 '  dgrid=', glob_dgrid(icv)
         end if
      end do
      write(*,'(A)') ''

      write(*,'(A)') '  ---- per-bucket windows (on bucket CV; dgrid from global) ----'
      do ib = 1, nbucket
         write(*,'(A)') repeat('-', 70)
         write(*,'(A,I0,A,A)') '  bucket ', ib, '  folder = ', trim(buckets(ib)%folder)
         write(*,'(A,I0,A,I0)') '    t_min = ', buckets(ib)%t_min, &
              '   t_max = ', buckets(ib)%t_max
         write(*,'(A,F12.6,A,F12.6,A,I0,A,F12.6)') &
              '    window  gmin=', buckets(ib)%gmin(icv_bucket), &
              '  gmax=', buckets(ib)%gmax(icv_bucket), &
              '  nbin=', buckets(ib)%nbin(icv_bucket), &
              '  dgrid=', buckets(ib)%dgrid(icv_bucket)
      end do
      write(*,'(A)') repeat('-', 70)

      if (want_2d) then
         write(*,'(A,*(1X,I0))') '  PRINT2D                : yes, CV(s)', icv2_list(1:n2d)
         write(*,'(A,I0,A,I0,A,I0,A)') '    icv2 (surface CV)    : ', icv2, &
              '   (COLVAR column ', icv2 + 1, '; grid = GLOBAL CV', icv2, ')'
         write(*,'(A,F12.6)') '    gridmin2             : ', gridmin2
         write(*,'(A,F12.6)') '    gridmax2             : ', gridmax2
         write(*,'(A,I0)')    '    nbin2 (intervals)    : ', nbin2
         write(*,'(A,F12.6)') '    dgrid2 (computed)    : ', dgrid2
         write(*,'(A,I0)')    '    ngrid2 (points)      : ', ngrid2
      else
         write(*,'(A)') '  PRINT2D                : no  (1D profile only)'
      end if
      write(*,'(A,A,A,I0,A,I0)') '  parallel               : ', par_mode(), ', processes = ', &
           par_size(), ', OpenMP threads each = ', omp_get_max_threads()
      if (fit_gauss) then
         if (fit_k > 0) then
            write(*,'(A,I0,A,F0.3)') '  FIT                    : GAUSS, K = ', fit_k, ', r = ', fit_r
         else
            write(*,'(A,F0.3)') '  FIT                    : GAUSS, K = window nodes/2 (default), r = ', fit_r
         end if
         write(*,'(A)') '    F_h(s1) = -kT_ext ln P_h(s1), P_h = n-D histogram summed over the other CVs'
         write(*,'(A,A,A)') '  STITCH                 : ', trim(stitch_name(stitch_mode)), &
              ' (used for the n-D/T_phys/2D outputs; all three profiles are written)'
         write(*,'(A,I0,A,I0)') '  BLOCKS / NDBLOCKS      : ', nblk1, ' / ', nblkn
         if (memlimit_gb > 0.0_dp) then
            write(*,'(A,F0.3,A)') '  MEMLIMIT               : ', memlimit_gb, ' GB per process'
         else
            write(*,'(A)') '  MEMLIMIT               : automatic (half the free memory / processes on the node)'
         end if
         write(*,'(A,A)') '  SCRATCH                : ', trim(scratch_dir)
      else
         write(*,'(A)') '  FIT                    : SPLINE (original method; marginal at T_phys if ncv > 1)'
      end if
      write(*,'(A)') repeat('=', 70)
   end subroutine print_input_summary

   !===========================================================================
   !  need_record: like get_record but aborts if the file ends unexpectedly.
   !===========================================================================
   subroutine need_record(u, line)
      integer,          intent(in)  :: u
      character(len=*), intent(out) :: line
      logical :: ok
      call get_record(u, line, ok)
      if (.not. ok) call die('unexpected end of input file')
   end subroutine need_record

   !===========================================================================
   !  lower_token: copy tok to out in lowercase (ASCII), trimmed left.
   !===========================================================================
   subroutine lower_token(tok, out)
      character(len=*), intent(in)  :: tok
      character(len=*), intent(out) :: out
      integer :: i, n, c
      out = adjustl(tok)
      n = len_trim(out)
      do i = 1, n
         c = iachar(out(i:i))
         if (c >= iachar('A') .and. c <= iachar('Z')) &
            out(i:i) = achar(c - iachar('A') + iachar('a'))
      end do
   end subroutine lower_token

   !===========================================================================
   !  parse_real_token: map "-pi"/"pi"/"+pi" to +/- PI, else read a real.
   !  Enables commensurate torsion grids: gmin=-pi, gmax=pi => width 2*pi exact.
   !===========================================================================
   subroutine parse_real_token(tok, val)
      character(len=*), intent(in)  :: tok
      real(dp),         intent(out) :: val
      character(len=64) :: t
      integer :: ios
      call lower_token(tok, t)
      if (trim(t) == 'pi' .or. trim(t) == '+pi') then
         val = PI
      else if (trim(t) == '-pi') then
         val = -PI
      else
         read(t, *, iostat=ios) val
         if (ios /= 0) call die('cannot parse real token: '//trim(tok))
      end if
   end subroutine parse_real_token

   !===========================================================================
   !  next_token: extract the next whitespace-separated token from line.
   !  pos is the 1-based scan index (updated).  ok=.false. if no token left.
   !===========================================================================
   subroutine next_token(line, pos, tok, ok)
      character(len=*), intent(in)    :: line
      integer,          intent(inout) :: pos
      character(len=*), intent(out)   :: tok
      logical,          intent(out)   :: ok
      integer :: n, i0, i1
      n = len_trim(line)
      ok = .false.
      tok = ''
      do while (pos <= n)
         if (line(pos:pos) /= ' ' .and. line(pos:pos) /= char(9)) exit
         pos = pos + 1
      end do
      if (pos > n) return
      i0 = pos
      do while (pos <= n)
         if (line(pos:pos) == ' ' .or. line(pos:pos) == char(9)) exit
         pos = pos + 1
      end do
      i1 = pos - 1
      tok = line(i0:i1)
      ok = .true.
   end subroutine next_token

   !===========================================================================
   !  parse_grid_line: "gmin gmax nbin" with gmin/gmax allowing -pi / pi.
   !  nbin = number of INTERVALS; caller sets dgrid = (gmax-gmin)/nbin.
   !===========================================================================
   subroutine parse_grid_line(line, gmin, gmax, nbin)
      character(len=*), intent(in)  :: line
      real(dp),         intent(out) :: gmin, gmax
      integer,          intent(out) :: nbin
      character(len=64) :: t1, t2, t3
      integer :: pos, ios
      logical :: ok
      pos = 1
      call next_token(line, pos, t1, ok);  if (.not. ok) call die('grid line: missing gmin')
      call next_token(line, pos, t2, ok);  if (.not. ok) call die('grid line: missing gmax')
      call next_token(line, pos, t3, ok);  if (.not. ok) call die('grid line: missing nbin')
      call parse_real_token(t1, gmin)
      call parse_real_token(t2, gmax)
      read(t3, *, iostat=ios) nbin
      if (ios /= 0) call die('grid line: nbin must be an integer (not pi): '//trim(t3))
   end subroutine parse_grid_line

   !===========================================================================
   !  parse_window_line: "wmin wmax" (bucket window; -pi / pi allowed).
   !===========================================================================
   subroutine parse_window_line(line, wmin, wmax)
      character(len=*), intent(in)  :: line
      real(dp),         intent(out) :: wmin, wmax
      character(len=64) :: t1, t2
      integer :: pos
      logical :: ok
      pos = 1
      call next_token(line, pos, t1, ok);  if (.not. ok) call die('window line: missing wmin')
      call next_token(line, pos, t2, ok);  if (.not. ok) call die('window line: missing wmax')
      call parse_real_token(t1, wmin)
      call parse_real_token(t2, wmax)
   end subroutine parse_window_line

   !===========================================================================
   !  snap_to_lattice: move x onto gmin + k*dgrid, k = 0..nbin.
   !  Small offsets (e.g. user wrote -1.0 instead of the exact node) are
   !  corrected with an info message.  Offsets > 0.5*dgrid are fatal.
   !===========================================================================
   subroutine snap_to_lattice(x, gmin, dgrid, nbin, tag)
      real(dp),         intent(inout) :: x
      real(dp),         intent(in)    :: gmin, dgrid
      integer,          intent(in)    :: nbin
      character(len=*), intent(in)    :: tag
      integer  :: k
      real(dp) :: x_snap, dx

      k = nint((x - gmin) / dgrid)
      if (k < 0)    k = 0
      if (k > nbin) k = nbin
      x_snap = gmin + real(k, dp) * dgrid
      dx = abs(x_snap - x)
      if (dx > 0.5_dp * dgrid + GRID_ERR) then
         write(0,'(A)') '!!ERROR: '//trim(tag)//' is too far from the global lattice'
         write(0,'(A,ES16.8)') '   value     = ', x
         write(0,'(A,ES16.8)') '   nearest   = ', x_snap
         write(0,'(A,ES16.8)') '   dgrid     = ', dgrid
         error stop 1
      end if
      if (dx > 1.0e-12_dp) then
         write(*,'(A,A,A,ES14.6,A,ES14.6)') ' (Info) snapped ', trim(tag), &
              ' from ', x, ' to lattice node ', x_snap
      end if
      x = x_snap
   end subroutine snap_to_lattice

   !===========================================================================
   !  Memory helpers.  The only large array is the joint weight histogram
   !  (raw counts).  Frame I/O uses a small dummy buffer; F and P in n
   !  dimensions are never allocated.
   !===========================================================================
   subroutine fmt_bytes(n, s)
      integer(i8),      intent(in)  :: n
      character(len=*), intent(out) :: s
      if (n >= 1024_i8**3) then
         write(s, '(F0.2,A)') real(n, dp) / 1024.0_dp**3, ' GiB'
      else if (n >= 1024_i8**2) then
         write(s, '(F0.1,A)') real(n, dp) / 1024.0_dp**2, ' MiB'
      else
         write(s, '(I0,A)') int(n), ' B'
      end if
   end subroutine fmt_bytes

   subroutine grab_int_after(line, key, val)
      character(len=*), intent(in)  :: line, key
      integer(i8),      intent(out) :: val
      character(len=64) :: tok
      integer :: p, i, n, ios
      real(dp) :: rv
      val = 0_i8
      p = index(line, key)
      if (p <= 0) return
      tok = adjustl(line(p + len_trim(key):))
      n = 0
      do i = 1, len_trim(tok)
         if (tok(i:i) == ' ' .or. tok(i:i) == char(9)) exit
         n = i
      end do
      if (n == 0) return
      if (tok(n:n) == '.') n = n - 1
      if (n < 1) return
      read(tok(1:n), *, iostat=ios) rv
      if (ios == 0) val = nint(rv, kind=i8)
   end subroutine grab_int_after

   subroutine mem_linux(nbytes)
      integer(i8), intent(inout) :: nbytes
      integer :: u, ios
      character(len=256) :: line
      integer(i8) :: kb
      open(newunit=u, file='/proc/meminfo', status='old', action='read', iostat=ios)
      if (ios /= 0) return
      do
         read(u, '(A)', iostat=ios) line
         if (ios /= 0) exit
         if (index(line, 'MemAvailable:') == 1) then
            read(line(14:), *, iostat=ios) kb
            if (ios == 0 .and. kb > 0_i8) nbytes = kb * 1024_i8
            exit
         end if
      end do
      close(u)
   end subroutine mem_linux

   subroutine mem_macos(nbytes)
      integer(i8), intent(inout) :: nbytes
      integer :: u, ios, estat, cstat
      character(len=512) :: line
      character(len=256) :: path
      integer(i8) :: page, nfree, nina, nspec
      page = 0_i8;  nfree = 0_i8;  nina = 0_i8;  nspec = 0_i8
      write(path, '(A,I0,A)') '/tmp/bucket_reweight_vmstat_', par_rank(), '.txt'   ! one file per MPI rank
      call execute_command_line('vm_stat > '//trim(path), &
           exitstat=estat, cmdstat=cstat)
      if (cstat /= 0 .or. estat /= 0) return
      open(newunit=u, file=path, status='old', action='read', iostat=ios)
      if (ios /= 0) return
      do
         read(u, '(A)', iostat=ios) line
         if (ios /= 0) exit
         if (index(line, 'page size of') > 0) then
            call grab_int_after(line, 'page size of', page)
         else if (index(line, 'Pages free:') > 0) then
            call grab_int_after(line, ':', nfree)
         else if (index(line, 'Pages inactive:') > 0) then
            call grab_int_after(line, ':', nina)
         else if (index(line, 'Pages speculative:') > 0) then
            call grab_int_after(line, ':', nspec)
         end if
      end do
      close(u, status='delete')
      if (page > 0_i8 .and. (nfree + nina + nspec) > 0_i8) &
         nbytes = (nfree + nina + nspec) * page
   end subroutine mem_macos

   subroutine available_memory(nbytes)
      integer(i8), intent(out) :: nbytes
      integer(i8), save :: cached = -2_i8
      if (cached /= -2_i8) then
         nbytes = cached
         return
      end if
      cached = -1_i8
      call mem_linux(cached)
      if (cached < 0_i8) call mem_macos(cached)
      nbytes = cached
   end subroutine available_memory

   subroutine require_memory(nbytes, what)
      integer(i8),      intent(in) :: nbytes
      character(len=*), intent(in) :: what
      integer(i8) :: avail
      character(len=32) :: need_s, avail_s
      character(len=256) :: msg
      call available_memory(avail)
      if (avail <= 0_i8 .or. nbytes <= avail) return
      call fmt_bytes(nbytes, need_s)
      call fmt_bytes(avail, avail_s)
      msg = trim(what)//' needs '//trim(need_s)//' but only '//trim(avail_s)// &
            ' is available. Coarsen the global CV grids.'
      call die(msg)
   end subroutine require_memory

   pure function logaddexp(a, b) result(c)
      real(dp), intent(in) :: a, b
      real(dp) :: c, d
      d = abs(a - b)
      if (a >= b) then
         if (d > 40.0_dp) then
            c = a
         else
            c = a + log(1.0_dp + exp(b - a))
         end if
      else
         if (d > 40.0_dp) then
            c = b
         else
            c = b + log(1.0_dp + exp(a - b))
         end if
      end if
   end function logaddexp

   integer function nbin_of_global(icv)
      integer, intent(in) :: icv
      if (iwrap(icv) == 1 .and. &
          spans_two_pi(glob_gmin(icv), glob_gmax(icv), glob_dgrid(icv))) then
         nbin_of_global = glob_nbin(icv)          ! unique circular bins
      else
         nbin_of_global = glob_nbin(icv) + 1      ! inclusive endpoints
      end if
   end function nbin_of_global

   subroutine count_frames(path, n)
      character(len=*), intent(in)  :: path
      integer,          intent(out) :: n
      integer :: u, ios
      character(len=1024) :: line
      logical :: ok
      open(newunit=u, file=path, status='old', action='read', iostat=ios)
      if (ios /= 0) call die('cannot open COLVAR: '//trim(path))
      n = 0
      do
         call get_record(u, line, ok)
         if (.not. ok) exit
         n = n + 1
      end do
      close(u)
      if (n == 0) call die('no data lines in '//trim(path))
   end subroutine count_frames

   !---------------------------------------------------------------------------
   !  slice_logsumexp: ln(sum h^alpha) over h>0, in small dummy chunks.
   !  Empty bins contribute nothing (they are not replaced by MIN_PROB).
   !---------------------------------------------------------------------------
   subroutine slice_logsumexp(h, n, alpha, lse, anypos)
      integer,  intent(in)  :: n
      real(dp), intent(in)  :: h(n), alpha
      real(dp), intent(out) :: lse
      logical,  intent(out) :: anypos
      integer  :: s, e, i
      real(dp) :: vmax, v, sm, chunk_lse
      anypos = .false.
      lse = -1.0e300_dp
      s = 1
      do while (s <= n)
         e = min(n, s + HIST_WORK - 1)
         vmax = -1.0e300_dp
         do i = s, e
            if (h(i) > 0.0_dp) then
               v = alpha * log(h(i))
               if (v > vmax) vmax = v
            end if
         end do
         if (vmax > -1.0e299_dp) then
            sm = 0.0_dp
            do i = s, e
               if (h(i) > 0.0_dp) sm = sm + exp(alpha * log(h(i)) - vmax)
            end do
            chunk_lse = vmax + log(sm)
            if (.not. anypos) then
               lse = chunk_lse
               anypos = .true.
            else
               lse = logaddexp(lse, chunk_lse)
            end if
         end if
         s = e + 1
      end do
   end subroutine slice_logsumexp

   !---------------------------------------------------------------------------
   !  deposit_chunk: add one dummy frame block into the shared histogram.
   !  Bucket CV uses the spline grid (pad / circular).  Every other CV uses
   !  its GLOBAL lattice.  A frame is kept only when all of them land in-grid.
   !---------------------------------------------------------------------------
   subroutine deposit_chunk(buf, nfr, hist, nt, ns, gmin_ext, dgrid_b, wrap_b, &
                            stride, nbin_ax)
      integer,  intent(in)    :: nfr, nt, ns
      real(dp), intent(in)    :: buf(ncv, nfr), gmin_ext, dgrid_b
      real(dp), intent(inout) :: hist(nt, ns)
      logical,  intent(in)    :: wrap_b
      integer,  intent(in)    :: stride(ncv), nbin_ax(ncv)
      integer  :: j, is1, it, icv, ib
      logical  :: ins
      real(dp) :: cvw

      !$omp parallel do default(shared) private(j, is1, it, icv, ib, ins, cvw) &
      !$omp& schedule(static)
      do j = 1, nfr
         cvw = buf(icv_bucket, j)
         ! [fix of the original code] wrap origin = lower edge of the first bin
         if (wrap_b) cvw = wrap_to_range(buf(icv_bucket, j), gmin_ext - 0.5_dp * dgrid_b, TWOPI)
         is1 = nint((cvw - gmin_ext) / dgrid_b) + 1
         if (is1 >= 1 .and. is1 <= ns) then
            it  = 1
            ins = .true.
            do icv = 1, ncv
               if (icv == icv_bucket) cycle
               cvw = buf(icv, j)
               if (iwrap(icv) == 1) &
                  cvw = wrap_to_range(buf(icv, j), glob_gmin(icv), TWOPI)
               if (iwrap(icv) == 1 .and. spans_two_pi(glob_gmin(icv), &
                       glob_gmax(icv), glob_dgrid(icv))) then
                  ib = nint((cvw - glob_gmin(icv)) / glob_dgrid(icv)) + 1
                  ib = wrap_bin(ib, nbin_ax(icv))
               else
                  ib = nint((cvw - glob_gmin(icv)) / glob_dgrid(icv)) + 1
                  if (ib < 1 .or. ib > nbin_ax(icv)) then
                     ins = .false.
                     exit
                  end if
               end if
               it = it + (ib - 1) * stride(icv)
            end do
            if (ins) then
               !$omp atomic
               hist(it, is1) = hist(it, is1) + 1.0_dp
            end if
         end if
      end do
      !$omp end parallel do
   end subroutine deposit_chunk

   subroutine reduce_marginal(hist, nt, ns, ds, prob, n_used)
      integer,  intent(in)  :: nt, ns
      real(dp), intent(in)  :: hist(nt, ns), ds
      real(dp), intent(out) :: prob(ns)
      integer,  intent(out) :: n_used
      integer  :: is1
      real(dp) :: total, alpha, lnZ, lse
      real(dp), allocatable :: lnS(:)
      logical  :: anypos, have_bin
      total = sum(hist)
      if (total <= 0.0_dp) call die('no frames fell inside the joint CV grid')
      if (total > real(huge(n_used), dp)) then
         n_used = huge(n_used)
      else
         n_used = nint(total)
      end if
      ! Equal temperatures: the marginal is the plain sum of the raw counts.
      if (abs(t_ext - t_phys) <= 0.0_dp) then
         !$omp parallel do default(shared) private(is1) schedule(static)
         do is1 = 1, ns
            prob(is1) = sum(hist(:, is1))
         end do
         !$omp end parallel do
         prob = prob / (total * ds)
         return
      end if
      alpha = t_ext / t_phys
      allocate(lnS(ns))
      !$omp parallel do default(shared) private(is1, lse, anypos) schedule(static)
      do is1 = 1, ns
         call slice_logsumexp(hist(:, is1), nt, alpha, lse, anypos)
         if (anypos) then
            lnS(is1) = lse
         else
            lnS(is1) = -1.0e300_dp
         end if
      end do
      !$omp end parallel do
      have_bin = .false.
      lnZ = -1.0e300_dp
      do is1 = 1, ns
         if (lnS(is1) > -1.0e299_dp) then
            if (.not. have_bin) then
               lnZ = lnS(is1)
               have_bin = .true.
            else
               lnZ = logaddexp(lnZ, lnS(is1))
            end if
         end if
      end do
      if (.not. have_bin) call die('no frames fell inside the joint CV grid')
      do is1 = 1, ns
         if (lnS(is1) > -1.0e299_dp) then
            prob(is1) = exp(lnS(is1) - lnZ - log(ds))
         else
            prob(is1) = 0.0_dp
         end if
      end do
      do is1 = 1, ns
         if (.not. (prob(is1) <= huge(prob(is1)))) &
            call die('non-finite probability while marginalizing')
      end do
      deallocate(lnS)
   end subroutine reduce_marginal

   !---------------------------------------------------------------------------
   !  joint_marginal: raw P(s1) on the bucket spline grid.
   !  H is the joint count histogram.  With alpha = T_ext/T_phys,
   !    Z(s1) ∝ sum_{other bins} H^alpha
   !  because every bin of a CV has the same width, so the bin volume and the
   !  frame total cancel when Z is normalized.  P(s1) = Z / (sum Z * ds1).
   !---------------------------------------------------------------------------
   subroutine joint_marginal(path, tlo, thi, gmin_ext, dgrid_b, n_spl, wrap_b, &
                             prob, n_used)
      character(len=*), intent(in)  :: path
      integer,          intent(in)  :: tlo, thi, n_spl
      real(dp),         intent(in)  :: gmin_ext, dgrid_b
      logical,          intent(in)  :: wrap_b
      real(dp),         intent(out) :: prob(n_spl)
      integer,          intent(out) :: n_used
      integer :: u, ios, k, filled, chunk_n, nt, icv
      integer :: stride(ncv), nbin_ax(ncv)
      integer(i8) :: n_trans, nbytes, scratch
      character(len=1024) :: line
      character(len=32) :: btxt
      logical :: ok
      real(dp), allocatable :: hist(:, :), buf(:, :), tmp(:)

      n_trans = 1_i8
      stride  = 0
      nbin_ax = 0
      do icv = 1, ncv
         if (icv == icv_bucket) cycle
         nbin_ax(icv) = nbin_of_global(icv)
         if (nbin_ax(icv) < 1) call die('global grid has no bins')
         if (n_trans > huge(1_i8) / int(nbin_ax(icv), i8)) &
            call die('joint histogram has too many bins')
         stride(icv) = int(n_trans)
         n_trans = n_trans * int(nbin_ax(icv), i8)
      end do
      if (n_trans > int(huge(1), i8)) &
         call die('joint histogram has too many bins for the default integer')
      nt = int(n_trans)
      chunk_n = min(HIST_CHUNK, max(1, (16 * 1024 * 1024) / (8 * ncv)))
      nbytes  = n_trans * int(n_spl, i8) * 8_i8
      scratch = int(chunk_n, i8) * int(ncv, i8) * 8_i8 + int(HIST_WORK, i8) * 8_i8
      call require_memory(nbytes + scratch, 'joint histogram')
      allocate(hist(nt, n_spl), stat=ios)
      if (ios /= 0) call die('failed to allocate the joint histogram. '// &
           'Coarsen the global CV grids.')
      hist = 0.0_dp
      allocate(buf(ncv, chunk_n), tmp(ncv + 1))
      call fmt_bytes(nbytes, btxt)
      write(*,'(A,A)') '            joint histogram: ', trim(btxt)

      open(newunit=u, file=path, status='old', action='read', iostat=ios)
      if (ios /= 0) call die('cannot open COLVAR: '//trim(path))
      k = 0
      filled = 0
      do
         call get_record(u, line, ok)
         if (.not. ok) exit
         k = k + 1
         if (k < tlo) cycle
         if (k > thi) exit
         read(line, *, iostat=ios) tmp(1:ncv + 1)
         if (ios /= 0) call die('cannot parse COLVAR line in '//trim(path))
         filled = filled + 1
         buf(1:ncv, filled) = tmp(2:ncv + 1)
         if (filled == chunk_n) then
            call deposit_chunk(buf(:, 1:filled), filled, hist, nt, n_spl, &
                               gmin_ext, dgrid_b, wrap_b, stride, nbin_ax)
            filled = 0
         end if
      end do
      close(u)
      if (filled > 0) &
         call deposit_chunk(buf(:, 1:filled), filled, hist, nt, n_spl, &
                            gmin_ext, dgrid_b, wrap_b, stride, nbin_ax)

      call reduce_marginal(hist, nt, n_spl, dgrid_b, prob, n_used)
      deallocate(hist, buf, tmp)
   end subroutine joint_marginal

   !===========================================================================
   !  process_bucket: histogram -> F(s) on an EXTENDED grid (user [gmin,gmax]
   !  plus 2 bins on each side), spline on that grid, then write dF/ds onto the
   !  GLOBAL user lattice for stitching.
   !  ncv>1: F is the T_phys marginal of the raw joint distribution.
   !===========================================================================
   subroutine process_bucket(ibk)
      integer, intent(in) :: ibk

      integer, parameter :: NPAD = 0   ! [fix of the original code] no padding bins (was 2)

      character(len=512)    :: dir, colvar_path
      real(dp), allocatable :: cv(:)            ! bucket-CV value per MD frame
      real(dp), allocatable :: prob(:), s1(:), fes(:), y2(:), dfds_loc(:), dfds_ext(:)
      real(dp) :: gmin_b, gmax_b, dgrid_b, kt, kt_fes, xk, xw, dfds_seam
      real(dp) :: gmin_ext, gmax_ext
      integer  :: nbin, nbin_ext, md_steps, tlo, thi, n_used, k, ig, k0, n_spl, kmax
      real(dp) :: tb0, tb1
      logical  :: wrap_cv, full_per, glob_per

      tb0 = omp_get_wtime()
      dir = trim(root)//'/'//trim(buckets(ibk)%folder)
      colvar_path = trim(dir)//'/COLVAR'

      ! ---- user bucket-CV grid (stitching / global lattice use this) --------
      gmin_b  = buckets(ibk)%gmin(icv_bucket)
      gmax_b  = buckets(ibk)%gmax(icv_bucket)
      dgrid_b = buckets(ibk)%dgrid(icv_bucket)
      nbin    = nbins(gmin_b, gmax_b, dgrid_b)
      if (nbin <= 4) call die('need > 4 user grid points for the cubic spline in '//trim(dir))
      if (abs(dgrid_b - dgrid1) > GRID_ERR) &
         call die('bucket dgrid differs from global dgrid1 in '//trim(dir))

      wrap_cv  = (iwrap(icv_bucket) == 1)
      full_per = wrap_cv .and. spans_two_pi(gmin_b, gmax_b, dgrid_b)
      glob_per = wrap_cv .and. spans_two_pi(gridmin1, gridmax1, dgrid1)

      kt = KB * t_ext                          ! joint F and the 1-CV F use T_ext

      ! ncv=1 keeps the single-column read.  ncv>1 only counts frames here;
      ! the joint histogram streams COLVAR and does not store the trajectory.
      if (ncv == 1) then
         call read_colvar_column(trim(colvar_path), icv_bucket + 1, cv, md_steps)
      else
         if (.not. (t_phys > 0.0_dp)) call die('T_phys must be positive')
         call count_frames(trim(colvar_path), md_steps)
      end if

      tlo = buckets(ibk)%t_min
      thi = buckets(ibk)%t_max
      if (thi < 0) thi = md_steps               ! t_max<0 -> use all frames
      if (tlo < 1) tlo = 1
      if (thi > md_steps) call die('t_max > md_steps in '//trim(dir))

      if (full_per) then
         ! Unique circular bins: +pi is identified with -pi, no linear pad.
         n_spl    = nint((gmax_b - gmin_b) / dgrid_b)
         if (n_spl < 4) call die('need >= 4 distinct periodic bins in '//trim(dir))
         gmin_ext = gmin_b
         gmax_ext = gmin_b + real(n_spl, dp) * dgrid_b
         nbin_ext = n_spl
         k0       = 1
      else
         ! Extended histogram/spline grid: [gmin-2d, gmax+2d]
         ! iwrap=1: wrap_to_range folds ~+pi samples into the pad below -pi
         ! (unwrapped covering-space spline through the branch cut).
         gmin_ext = gmin_b - real(NPAD, dp) * dgrid_b
         gmax_ext = gmax_b + real(NPAD, dp) * dgrid_b
         nbin_ext = nbin + 2 * NPAD
         n_spl    = nbin_ext
         k0       = NPAD + 1
      end if

      allocate(prob(n_spl), s1(n_spl), fes(n_spl))
      if (ncv == 1) then
         ! Raw 1D histogram.  F = -kT_ext ln P.  T_phys is not used.
         prob = 0.0_dp
         call histogram_omp(cv, tlo, thi, gmin_ext, dgrid_b, n_spl, prob, wrap_cv)
         n_used = nint(sum(prob))
         if (n_used == 0) call die('no frames fall inside the extended grid for '//trim(dir))
         prob = prob / (real(n_used, dp) * dgrid_b)
         kt_fes = kt
      else
         ! Raw joint counts on (bucket spline grid) x (global grids of the
         ! other CVs).  No metadynamics weight.  Marginalize at T_phys.
         ! The n-dimensional histogram is freed inside joint_marginal.
         call joint_marginal(trim(colvar_path), tlo, thi, gmin_ext, dgrid_b, &
                             n_spl, wrap_cv, prob, n_used)
         kt_fes = KB * t_phys
      end if

      !$omp parallel do default(shared) private(k) schedule(static)
      do k = 1, n_spl
         s1(k)  = gmin_ext + real(k - 1, dp) * dgrid_b
         fes(k) = -kt_fes * log(max(MIN_PROB, prob(k)))
      end do
      !$omp end parallel do

      ! Print P and F (padded bins included; unique circular bins if full_per)
      call write_pu(trim(dir)//'/free_energy_bucket.dat', s1, prob, fes, n_spl)

      ! ---- spline: periodic BCs when this window is a full 2*pi torsion ----
      allocate(y2(n_spl))
      if (full_per) then
         call cubic_spline_periodic(s1, fes, n_spl, y2)
      else
         call cubic_spline_notaknot(s1, fes, n_spl, y2)
      end if

      ! Stitching / 1D+2D FES: mean force on unique circular nodes.
      ! Node 1 is -pi; node ngrid1 is +pi-d; +pi is the same as node 1.
      ! The wrap-around trapezoid in stitch() uses dfds(ngrid1) with dfds(1).
      if (full_per) then
         allocate(dfds_loc(n_spl))
         do k = 1, n_spl
            xk = gmin_b + real(k - 1, dp) * dgrid_b
            xw = xk
            ig = nint((xk - gridmin1) / dgrid1) + 1
            if (glob_per) ig = wrap_bin(ig, ngrid1)
            if (ig < 1 .or. ig > ngrid1) &
               call die('global lattice index out of range in '//trim(dir))
            dfds_loc(k) = spline_deriv(xk, s1, fes, y2, n_spl, .true.)
            dfds_all(ig) = dfds_loc(k)
         end do
      else
         kmax = merge(nbin, nbin - 1, ibk == nbucket .and. .not. glob_per)         
         allocate(dfds_loc(kmax))
         do k = 1, kmax
            xk = gmin_b + real(k - 1, dp) * dgrid_b   ! = s1(k0 + k - 1)
            xw = fold_to_knots(xk, s1(1), s1(n_spl), wrap_cv)
            ig = nint((xk - gridmin1) / dgrid1) + 1
            if (glob_per) ig = wrap_bin(ig, ngrid1)
            if (ig < 1 .or. ig > ngrid1) &
               call die('global lattice index out of range in '//trim(dir))
            dfds_loc(k) = spline_deriv(xw, s1, fes, y2, n_spl, .false.)
            dfds_all(ig) = dfds_loc(k)
         end do
         ! Last bucket wall at +pi is the same bin as bucket-1 gridmin (-pi).
         ! Evaluate dF/ds there (fold +pi onto the spline) and average with
         ! the seam value already stored from the first bucket.
         if (glob_per .and. abs(gmax_b - gridmax1) <= max(0.5_dp*dgrid_b, 1.0e-3_dp)) then
            xw = fold_to_knots(gmax_b, s1(1), s1(n_spl), .true.)
            dfds_seam = spline_deriv(xw, s1, fes, y2, n_spl, .false.)
            dfds_all(1) = 0.5_dp * (dfds_all(1) + dfds_seam)
         end if
      end if

      ! gradients.dat: full spline grid for inspection (not used for stitching).
      allocate(dfds_ext(n_spl))
      do k = 1, n_spl
         dfds_ext(k) = spline_deriv(s1(k), s1, fes, y2, n_spl, full_per)
      end do
      call write_gradients(trim(dir)//'/gradients.dat', s1, fes, dfds_ext, n_spl)

      tb1 = omp_get_wtime()
      if (full_per) then
         ! [fix of the original code] format had one I0 too few (runtime error: every full-circle window crashed)
         write(*,'(A,I0,A,A,A,I0,A,I0,A,I0,A,I0,A,F0.3,A)') '   [bucket ', ibk, '] ', &
              trim(dir), ': window ', tlo, '..', thi, ', frames used ', n_used, &
              ', periodic spline on ', n_spl, ' bins  (', tb1 - tb0, ' s)'
      else
         write(*,'(A,I0,A,A,A,I0,A,I0,A,I0,A,I0,A,I0,A,F0.3,A)') '   [bucket ', ibk, '] ', &
              trim(dir), ': window ', tlo, '..', thi, ', frames used ', n_used, &
              ', grid ', nbin, '+', 2*NPAD, ' pad  (', tb1 - tb0, ' s)'
         if (wrap_cv) then
            if (glob_per .and. abs(gmax_b - gridmax1) <= max(0.5_dp*dgrid_b, 1.0e-3_dp)) then
               write(*,'(A)') '            iwrap=1: wrapped-pad spline; ±pi seam dF/ds averaged'
            else
               write(*,'(A)') '            iwrap=1: histogram and spline argument folded by 2*pi'
            end if
         end if
      end if
      if (ncv > 1) write(*,'(A,F0.2,A)') &
           '            F(s1) = -kT_phys ln P(s1),  T_phys = ', t_phys, ' K'

      if (allocated(cv)) deallocate(cv)
      deallocate(prob, s1, fes, y2, dfds_loc, dfds_ext)
   end subroutine process_bucket

   !===========================================================================
   subroutine read_colvar_column(path, col, vals, n)
      character(len=*),       intent(in)  :: path
      integer,                intent(in)  :: col
      real(dp), allocatable,  intent(out) :: vals(:)
      integer,                intent(out) :: n
      integer :: u, ios, k
      character(len=1024) :: line
      logical :: ok
      real(dp) :: tmp(col)

      open(newunit=u, file=path, status='old', action='read', iostat=ios)
      if (ios /= 0) call die('cannot open COLVAR: '//trim(path))

      n = 0                                     ! pass 1: count data frames
      do
         call get_record(u, line, ok)
         if (.not. ok) exit
         n = n + 1
      end do
      if (n == 0) call die('no data lines in '//trim(path))

      allocate(vals(n))
      rewind(u)
      k = 0                                     ! pass 2: read the wanted column
      do
         call get_record(u, line, ok)
         if (.not. ok) exit
         k = k + 1
         read(line, *) tmp(1:col)               
         vals(k) = tmp(col)
      end do
      close(u)
   end subroutine read_colvar_column

   !===========================================================================
   subroutine histogram_omp(cv, tlo, thi, gmin_b, griddiff, nbin, prob, wrap)
      real(dp), intent(in)    :: cv(:)
      integer,  intent(in)    :: tlo, thi, nbin
      real(dp), intent(in)    :: gmin_b, griddiff
      real(dp), intent(inout) :: prob(:)
      logical,  intent(in)    :: wrap
      real(dp), allocatable   :: priv(:)
      integer :: i, ibin
      real(dp) :: cvw

      !$omp parallel default(shared) private(i, ibin, priv, cvw)
      allocate(priv(nbin));  priv = 0.0_dp        ! thread-private histogram

      !$omp do schedule(static)
      do i = tlo, thi
         cvw = cv(i)
         ! [fix of the original code] wrap origin = lower edge of the first bin
         if (wrap) cvw = wrap_to_range(cv(i), gmin_b - 0.5_dp * griddiff, TWOPI)
         ibin = nint((cvw - gmin_b) / griddiff) + 1
         if (ibin >= 1 .and. ibin <= nbin) priv(ibin) = priv(ibin) + 1.0_dp
      end do
      !$omp end do

      !$omp critical
      prob = prob + priv                          ! combine into shared histogram
      !$omp end critical

      deallocate(priv)
      !$omp end parallel
   end subroutine histogram_omp

   !===========================================================================
   subroutine cubic_spline_notaknot(x, y, n, y2)
      integer,  intent(in)  :: n
      real(dp), intent(in)  :: x(n), y(n)
      real(dp), intent(out) :: y2(n)
      real(dp) :: h, d(n), a(n), b(n), c(n), r(n), cp(n), dp_(n), denom
      integer  :: i, j

      h = x(2) - x(1)                            ! uniform spacing

      ! RHS: 6 * second difference / h^2, for the interior nodes i=2..n-1
      do i = 2, n - 1
         d(i) = 6.0_dp / (h*h) * (y(i+1) - 2.0_dp*y(i) + y(i-1))
      end do

      ! Tridiagonal system for the unknown moments M_2..M_{n-1}.
      do j = 2, n - 1
         if (j == 2 .or. j == n - 1) then        ! not-a-knot ends decouple
            a(j) = 0.0_dp;  b(j) = 6.0_dp;  c(j) = 0.0_dp
         else                                     ! standard interior row
            a(j) = 1.0_dp;  b(j) = 4.0_dp;  c(j) = 1.0_dp
         end if
         r(j) = d(j)
      end do

      ! Thomas algorithm (forward sweep + back substitution) over j=2..n-1.
      cp(2)  = c(2) / b(2)
      dp_(2) = r(2) / b(2)
      do j = 3, n - 1
         denom  = b(j) - a(j) * cp(j-1)
         cp(j)  = c(j) / denom
         dp_(j) = (r(j) - a(j) * dp_(j-1)) / denom
      end do
      y2(n-1) = dp_(n-1)
      do j = n - 2, 2, -1
         y2(j) = dp_(j) - cp(j) * y2(j+1)
      end do

      ! Not-a-knot end moments by linear extrapolation of the interior.
      y2(1) = 2.0_dp*y2(2)   - y2(3)
      y2(n) = 2.0_dp*y2(n-1) - y2(n-2)
   end subroutine cubic_spline_notaknot

   !===========================================================================
   !  tridag_off: Thomas algorithm, constant sub/super-diagonal, variable diag.
   !  a x_{i-1} + b_i x_i + c x_{i+1} = r_i
   !===========================================================================
   subroutine tridag_off(n, a, b, c, r, u)
      integer,  intent(in)  :: n
      real(dp), intent(in)  :: a, c, b(n), r(n)
      real(dp), intent(out) :: u(n)
      real(dp) :: cp(n), dpv(n), den
      integer  :: j
      cp(1)  = c / b(1)
      dpv(1) = r(1) / b(1)
      do j = 2, n
         den = b(j) - a * cp(j-1)
         if (j < n) cp(j) = c / den
         dpv(j) = (r(j) - a * dpv(j-1)) / den
      end do
      u(n) = dpv(n)
      do j = n - 1, 1, -1
         u(j) = dpv(j) - cp(j) * u(j+1)
      end do
   end subroutine tridag_off

   !===========================================================================
   !  cubic_spline_periodic: cubic spline with periodic BCs
   !    y(n+1)=y(1), y'(n+1)=y'(1), y''(n+1)=y''(1)
   !  Knots are n DISTINCT points, spacing h, period = n*h
   !  (the node at +pi is NOT stored; it is identified with knot 1).
   !  Moments M_i from the cyclic 1-4-1 system (Numerical Recipes `cyclic`).
   !===========================================================================
   subroutine cubic_spline_periodic(x, y, n, y2)
      integer,  intent(in)  :: n
      real(dp), intent(in)  :: x(n), y(n)
      real(dp), intent(out) :: y2(n)
      real(dp), parameter :: AA = 1.0_dp, BB = 4.0_dp, CC = 1.0_dp
      real(dp) :: h, gamma, fact, alpha, beta
      real(dp) :: bwork(n), r(n), u(n), z(n)
      integer  :: i

      if (n < 3) then
         y2 = 0.0_dp
         return
      end if

      h = x(2) - x(1)
      r(1) = 6.0_dp / (h*h) * (y(2) - 2.0_dp*y(1) + y(n))
      do i = 2, n - 1
         r(i) = 6.0_dp / (h*h) * (y(i+1) - 2.0_dp*y(i) + y(i-1))
      end do
      r(n) = 6.0_dp / (h*h) * (y(1) - 2.0_dp*y(n) + y(n-1))

      ! Cyclic tridiagonal: corners A(1,n)=alpha=1, A(n,1)=beta=1
      alpha = CC
      beta  = AA
      gamma = -BB
      bwork(1) = BB - gamma
      bwork(n) = BB - alpha * beta / gamma
      do i = 2, n - 1
         bwork(i) = BB
      end do

      call tridag_off(n, AA, bwork, CC, r, y2)

      u(1) = gamma
      u(n) = alpha
      do i = 2, n - 1
         u(i) = 0.0_dp
      end do
      call tridag_off(n, AA, bwork, CC, u, z)

      fact = (y2(1) + beta * y2(n) / gamma) / (1.0_dp + z(1) + beta * z(n) / gamma)
      do i = 1, n
         y2(i) = y2(i) - fact * z(i)
      end do
   end subroutine cubic_spline_periodic

   !===========================================================================
   !  spline_deriv: d/dx of the cubic spline.  If periodic=.true., x is folded
   !  into one period and the last interval wraps from knot n back to knot 1.
   !===========================================================================
   pure real(dp) function spline_deriv(x, xa, ya, y2, n, periodic) result(d)
      integer,  intent(in) :: n
      real(dp), intent(in) :: x, xa(n), ya(n), y2(n)
      logical,  intent(in) :: periodic
      integer  :: klo, khi
      real(dp) :: h, a, b, xw, period, xhi

      h = xa(2) - xa(1)
      xw = x
      if (periodic) then
         period = real(n, dp) * h
         xw = wrap_to_range(x, xa(1), period)
         klo = int((xw - xa(1)) / h) + 1
         if (klo < 1) klo = n
         if (klo >= n) then
            ! wrap-around interval: xa(n) .. xa(1)+period  (length h)
            xhi = xa(1) + period
            h   = xhi - xa(n)
            if (h <= 0.0_dp) h = xa(2) - xa(1)
            a = (xhi - xw) / h
            b = (xw  - xa(n)) / h
            d = (ya(1) - ya(n)) / h                                          &
              + (h / 6.0_dp) * ( -(3.0_dp*a*a - 1.0_dp) * y2(n)              &
                                + (3.0_dp*b*b - 1.0_dp) * y2(1) )
            return
         end if
         khi = klo + 1
      else
         klo = int((xw - xa(1)) / h) + 1
         if (klo < 1)     klo = 1
         if (klo > n - 1) klo = n - 1
         khi = klo + 1
      end if
      h   = xa(khi) - xa(klo)
      a   = (xa(khi) - xw) / h
      b   = (xw - xa(klo)) / h
      d   = (ya(khi) - ya(klo)) / h                                          &
          + (h / 6.0_dp) * ( -(3.0_dp*a*a - 1.0_dp) * y2(klo)                &
                            + (3.0_dp*b*b - 1.0_dp) * y2(khi) )
   end function spline_deriv

   !===========================================================================
   !  stitch: integrate mean force -> 1D FES, shift so min(F)=0, then write.
   !
   !  Linear CV: trapezoid over the open/closed user lattice as before.
   !
   !  Periodic torsion (iwrap=1, lattice spans 2*pi):
   !    Unique nodes i=1..ngrid1 at s_i = gridmin1 + (i-1)*d  (s_1=-pi, ...,
   !    s_N=pi-d).  The missing interval is the seam [pi-d, +pi] ≡ [s_N, s_1+2pi],
   !    using dF/ds at nodes N and 1 (no off-grid point at +pi+d is required;
   !    +pi is the same angle as -pi).
   !
   !    Single-valued F on the circle (enforce ∮ dF = 0):
   !      g_i <- g_i - mean(g)   so the discrete loop integral vanishes, then
   !      trapezoidal integration yields F(+pi) = F(-pi).  Without this, a
   !      nonzero mean force around the ring would make F multi-valued and
   !      produce a jump at the periodic seam in free_energy_1D/2D.dat.
   !===========================================================================
   !===========================================================================
   !  FIT GAUSS (version 2.1)
   !
   !  process_bucket_gauss: n-D histogram of the bucket (bs_hist), its 1D
   !  marginal P_h(s1) at T_ext (the n-D counts summed over the other CVs),
   !  F_h = -kT_ext ln P_h, node errors sigma_F by the block jackknife (BLOCKS),
   !  weighted least-squares fit of F_h with Gaussians (bs_gfit), and the mean
   !  force of the fit on the global lattice (same node ownership as the
   !  spline path).  The fit is repeated for every jackknife sample (block b
   !  left out) -> dfds_jk(:, b) for the errors of the stitched profile.
   !===========================================================================
   subroutine process_bucket_gauss(ibk)
      integer, intent(in) :: ibk
      character(len=512) :: dir, colvar_path, tag
      type(hist_axis_t), allocatable :: ax(:)
      type(gbasis_t) :: bas
      real(dp), allocatable :: s1(:), prob(:), fh(:), sig(:), ffit(:), dfit(:)
      real(dp), allocatable :: xf(:), yf(:), sf(:), coef(:), cjk(:, :), fj(:), fjk(:, :)
      integer(i8), allocatable :: n1(:), nj(:, :)
      logical, allocatable :: used(:)
      real(dp) :: gmin_b, gmax_b, dgrid_b, kt, chi2, chi2j, fv, dv, mf, tb0, tb1, xw
      real(dp) :: dvj(nblk1), vj, wk
      integer(i8) :: ntot, budget, avail
      integer :: icv, nbin, ns, k, b, nfit, kfit, nexcl, ig, kmax, nwarn, klo, khi, kp
      logical :: wrap_cv, full_per, glob_per, ok

      tb0 = omp_get_wtime()
      dir = trim(root)//'/'//trim(buckets(ibk)%folder)
      colvar_path = trim(dir)//'/COLVAR'
      gmin_b  = buckets(ibk)%gmin(icv_bucket)
      gmax_b  = buckets(ibk)%gmax(icv_bucket)
      dgrid_b = buckets(ibk)%dgrid(icv_bucket)
      nbin    = nbins(gmin_b, gmax_b, dgrid_b)
      if (abs(dgrid_b - dgrid1) > GRID_ERR) &
         call die('bucket dgrid differs from global dgrid1 in '//trim(dir))
      wrap_cv  = (iwrap(icv_bucket) == 1)
      full_per = wrap_cv .and. spans_two_pi(gmin_b, gmax_b, dgrid_b)
      glob_per = wrap_cv .and. spans_two_pi(gridmin1, gridmax1, dgrid1)
      kt = KB * t_ext
      ns = nbin
      if (full_per) ns = nint((gmax_b - gmin_b) / dgrid_b)    ! unique circular bins

      ! ---- axes of the n-D histogram ------------------------------------------
      allocate(ax(ncv))
      do icv = 1, ncv
         if (icv == icv_bucket) then
            ax(icv) = hist_axis_t(gmin_b, dgrid_b, gmin_b - 0.5_dp * dgrid_b, ns, &
                                  wrap_cv, .false.)
         else
            ax(icv) = hist_axis_t(glob_gmin(icv), glob_dgrid(icv), glob_gmin(icv), &
                 nbin_of_global(icv), iwrap(icv) == 1, &
                 iwrap(icv) == 1 .and. spans_two_pi(glob_gmin(icv), glob_gmax(icv), glob_dgrid(icv)))
         end if
      end do
      if (memlimit_gb > 0.0_dp) then
         budget = int(memlimit_gb * 1024.0_dp**3, i8)
      else
         call available_memory(avail)
         if (avail <= 0) avail = 4_i8 * 1024_i8**3
         budget = avail / 2 / par_local_size()
      end if
      write(tag, '(A,I0)') 'scratch_bucket', ibk
      call hist_build(hists(ibk), trim(colvar_path), ncv, icv_bucket, ax, buckets(ibk)%t_min, &
                      buckets(ibk)%t_max, nblkn, nblk1, budget, trim(scratch_dir), trim(tag))
      associate (h => hists(ibk))
      if (h%n_used == 0) call die('no frames fall inside the grids for '//trim(dir))

      ! ---- 1D marginal at T_ext and its block-jackknife errors -----------------
      allocate(s1(ns), prob(ns), fh(ns), sig(ns), used(ns), n1(ns), nj(nblk1, ns), fj(nblk1))
      ntot = sum(h%marg)
      do k = 1, ns
         s1(k) = gmin_b + real(k - 1, dp) * dgrid_b
         n1(k) = sum(h%marg(:, k))
         nj(:, k) = n1(k) - h%marg(:, k)
         prob(k) = real(n1(k), dp) / (real(ntot, dp) * dgrid_b)
         fh(k) = ieee_value(1.0_dp, ieee_quiet_nan);  sig(k) = fh(k)
         used(k) = (n1(k) > 0) .and. all(nj(:, k) > 0)
         if (n1(k) > 0) fh(k) = -kt * log(prob(k))
         if (used(k)) then
            fj = -kt * log(real(nj(:, k), dp))
            sig(k) = sqrt(real(nblk1 - 1, dp) / nblk1 * sum((fj - sum(fj) / nblk1)**2))
            ! lower bound: counting error of n1 independent frames (the jackknife
            ! underestimates sigma where a node has only a few counts per block)
            sig(k) = max(sig(k), kt / sqrt(real(n1(k), dp)))
         end if
      end do
      nfit  = count(used)
      nexcl = ns - nfit
      allocate(xf(nfit), yf(nfit), sf(nfit))
      xf = pack(s1, used);  yf = pack(fh, used);  sf = pack(sig, used)

      ! ---- Gaussian fit ----------------------------------------------------------------
      ! fit range: the sampled nodes of the window (from the first to the last node
      ! with data).  Outside it F_h is unknown: no fit, zero mean force, mask = 0.
      if (nfit == 0) call die('no sampled node in the window of '//trim(dir))
      if (full_per) then
         klo = 1;  khi = ns
      else
         klo = findloc(used, .true., 1);  khi = findloc(used, .true., 1, back=.true.)
      end if
      kfit = fit_k
      if (kfit <= 0) kfit = max(2, (khi - klo + 1) / 2)
      nwarn = 0
      do
         if (full_per) then
            if (kfit + 1 < nfit) exit
         else
            if (kfit + 2 < nfit) exit
         end if
         kfit = kfit - 1;  nwarn = 1
         if (kfit < 1) call die('too few sampled nodes for the Gaussian fit in '//trim(dir))
      end do
      if (full_per) then
         call gbasis_make(gmin_b, gmin_b + TWOPI, kfit, fit_r, .true., bas)
      else
         call gbasis_make(s1(klo), s1(khi), kfit, fit_r, .false., bas)
      end if
      allocate(coef(0:bas%nb), cjk(0:bas%nb, nblk1))
      call gfit_wls(bas, nfit, xf, yf, sf, coef, chi2, ok)
      if (.not. ok) call die('Gaussian fit failed in '//trim(dir))
      do b = 1, nblk1
         yf = pack(-kt * log(real(max(1_i8, nj(b, :)), dp) / (real(ntot - sum(h%marg(b, :)), dp) * dgrid_b)), used)
         call gfit_wls(bas, nfit, xf, yf, sf, cjk(:, b), chi2j, ok)
      end do
      allocate(ffit(ns), dfit(ns))
      do k = 1, ns
         if (k < klo .or. k > khi) then
            ffit(k) = ieee_value(1.0_dp, ieee_quiet_nan);  dfit(k) = 0.0_dp
         else
            call gbasis_eval(bas, coef, s1(k), ffit(k), dfit(k))
         end if
      end do

      ! ---- mean force on the global lattice ----------------------------------------------
      ! Every sampled node of the window contributes.  Where two windows share a
      ! node (bucket edges, and the +-pi seam of a periodic bucket CV), the mean
      ! forces of both fits are averaged with inverse-variance weights (block
      ! jackknife): a fit's derivative is least certain at the window's ends.
      ! The jackknife samples are combined with the same weights.  stitch_gauss
      ! divides by the summed weights.
      do k = klo, khi
         ig = nint((s1(k) - gridmin1) / dgrid1) + 1
         if (glob_per) ig = wrap_bin(ig, ngrid1)
         if (ig < 1 .or. ig > ngrid1) call die('global lattice index out of range in '//trim(dir))
         do b = 1, nblk1
            call gbasis_eval(bas, cjk(:, b), s1(k), fv, dvj(b))
         end do
         vj = real(nblk1 - 1, dp) / nblk1 * sum((dvj - sum(dvj) / nblk1)**2)
         wk = 1.0_dp / max(vj, 1.0e-12_dp * (1.0_dp + dfit(k)**2))
         mf_w(ig) = mf_w(ig) + wk
         dfds_all(ig) = dfds_all(ig) + wk * dfit(k)
         dfds_jk(ig, :) = dfds_jk(ig, :) + wk * dvj
         mask1(ig) = .true.
         nbk_node(ig) = nbk_node(ig) + 1
      end do

      ! ---- version 2.2: exact increments of the fit (STITCH EXACT) ------------------------
      ! The mean force is the derivative of the fit, so its integral over the interval
      ! [s1(k-1), s1(k)] is F_fit(k) - F_fit(k-1), exactly.  Windows share nodes, not
      ! intervals; where several fits cover an interval (overlapping windows) their
      ! increments are averaged with inverse-variance weights (block jackknife).
      allocate(fjk(nblk1, ns))
      do k = klo, khi
         do b = 1, nblk1
            call gbasis_eval(bas, cjk(:, b), s1(k), fjk(b, k), fv)
         end do
      end do
      do k = klo, khi
         if (k > klo) then
            kp = k - 1
         else if (full_per) then
            kp = ns                                   ! closing interval of the full circle
         else
            cycle
         end if
         ig = nint((s1(k) - gridmin1) / dgrid1) + 1
         if (glob_per) ig = wrap_bin(ig, ngrid1)
         dvj = fjk(:, k) - fjk(:, kp)
         vj = real(nblk1 - 1, dp) / nblk1 * sum((dvj - sum(dvj) / nblk1)**2)
         wk = 1.0_dp / max(vj, 1.0e-12_dp * (1.0_dp + (ffit(k) - ffit(kp))**2))
         inc_w(ig) = inc_w(ig) + wk
         inc_d(ig) = inc_d(ig) + wk * (ffit(k) - ffit(kp))
         inc_jk(ig, :) = inc_jk(ig, :) + wk * dvj
      end do
      deallocate(fjk)

      ! ---- outputs ------------------------------------------------------------------------
      call write_bucket_gauss(trim(dir)//'/free_energy_bucket.dat', s1, prob, fh, sig, ffit, used, ns)
      call write_gradients(trim(dir)//'/gradients.dat', s1, ffit, dfit, ns)

      tb1 = omp_get_wtime()
      write(*,'(A,I0,A,A,A,I0,A,I0,A,I0,A,F0.3,A)') '   [bucket ', ibk, '] ', trim(dir), &
           ': frames ', h%tlo, '..', h%thi, ', used ', h%n_used, '  (', tb1 - tb0, ' s)'
      if (h%n_outbox > 0) then
         write(*,'(A,I0,A,F0.3,A)') '            ', h%n_outbox, ' frames (', &
              100.0_dp * h%n_outbox / real(ntot, dp), '%) inside the window but outside the grid of '// &
              'another CV: in P_h(s1), not in the n-D histogram'
         if (real(h%n_outbox, dp) > 1.0e-3_dp * real(ntot, dp)) write(*,'(A,I0,A)') &
              ' WARNING: bucket ', ibk, ': more than 0.1% of the frames are outside the grids of the'// &
              ' other CVs; the n-D surface, 2D surfaces and F_phys miss them: widen those grids'
      end if
      write(*,'(A,I0,A,I0,A,A,A,I0,A,F0.3)') '            n-D histogram: ', ncv, ' CVs, ', &
           h%nt * ns, ' bins x ', trim(merge('disk  ', 'memory', h%on_disk)), ' mode, ', &
           h%ngroup, ' slab group(s); MB per slab ', real(h%bytes_slab, dp) / 1024.0_dp**2
      write(*,'(A,I0,A,I0,A,F0.3,A,F0.4,A,F0.4,A,I0,A,I0,A)') '            Gaussian fit: K = ', &
           kfit, ' (', bas%nb, ' functions), r = ', fit_r, ' on [', s1(klo), ', ', s1(khi), &
           '], ', nfit, ' nodes (', nexcl, ' left out: empty in some block)'
      if (klo > 1 .or. khi < ns) write(*,'(A,I0,A)') '            ', ns - (khi - klo + 1), &
           ' window node(s) outside the sampled range: mask = 0, no mean force'
      mf = real(max(1, nfit - bas%nb - 1), dp)
      write(*,'(A,F0.3,A)') '            chi2/dof = ', chi2 / mf, &
           '   (about 1 expected; >> 1: increase K, << 1: K can be smaller)'
      if (nwarn > 0) write(*,'(A)') ' WARNING: K reduced: not enough sampled nodes in this window'
      if (chi2 / mf > 3.0_dp) write(*,'(A,I0,A)') ' WARNING: bucket ', ibk, &
           ': chi2/dof > 3, the Gaussian fit does not follow F_h within its errors (FIT GAUSS K r)'
      end associate
   end subroutine process_bucket_gauss

   !===========================================================================
   !  stitch_gauss: F1d(s1) at T_ext, three ways (versions 2.2, 2.3):
   !    exact    : sum of the exact increments of the fits, F_fit(i) - F_fit(i-1)
   !               (inc_d; an interval no fit covers falls back to the trapezoid)
   !    trapezoid: trapezoid of the mean forces at the nodes (version 2.1)
   !    hybrid   : exact, except on the intervals that touch a node shared by two
   !               or more buckets: trapezoid there, with the inverse-variance
   !               averaged mean force at the shared node (version 2.3)
   !  All with block-jackknife errors (each jackknife profile set to 0 at the
   !  minimum of the full profile).  STITCH selects the one kept in fes1/sig1/fj1
   !  for the n-D, T_phys and 2D outputs.
   !  -> free_energy_1D.dat:  s  F_exact sigma  mask  F_trap sigma  F_hybrid sigma
   !===========================================================================
   subroutine stitch_gauss()
      real(dp) :: resid_x, resid_t, resid_h, s, dxt, dxh, dth
      integer  :: i, u, ios, nfb, nfb2
      logical  :: glob_per
      glob_per = (iwrap(icv_bucket) == 1) .and. spans_two_pi(gridmin1, gridmax1, dgrid1)
      do i = 1, ngrid1                      ! weighted means (process_bucket_gauss)
         if (mf_w(i) > 0.0_dp) then
            dfds_all(i) = dfds_all(i) / mf_w(i)
            dfds_jk(i, :) = dfds_jk(i, :) / mf_w(i)
         end if
         if (inc_w(i) > 0.0_dp) then
            inc_d(i) = inc_d(i) / inc_w(i)
            inc_jk(i, :) = inc_jk(i, :) / inc_w(i)
         end if
      end do
      if (.not. any(mask1)) call die('no sampled node on the bucket CV')
      allocate(fes1_x(ngrid1), sig1_x(ngrid1), fj1_x(ngrid1, nblk1))
      allocate(fes1_t(ngrid1), sig1_t(ngrid1), fj1_t(ngrid1, nblk1))
      allocate(fes1_h(ngrid1), sig1_h(ngrid1), fj1_h(ngrid1, nblk1))
      call make_profile(ST_EXACT,  fes1_x, sig1_x, fj1_x, resid_x, nfb)
      call make_profile(ST_TRAP,   fes1_t, sig1_t, fj1_t, resid_t, i)
      call make_profile(ST_HYBRID, fes1_h, sig1_h, fj1_h, resid_h, nfb2)
      allocate(fes1(ngrid1), sig1(ngrid1), fj1(ngrid1, nblk1))
      select case (stitch_mode)
      case (ST_EXACT)
         fes1 = fes1_x;  sig1 = sig1_x;  fj1 = fj1_x
      case (ST_TRAP)
         fes1 = fes1_t;  sig1 = sig1_t;  fj1 = fj1_t
      case default
         fes1 = fes1_h;  sig1 = sig1_h;  fj1 = fj1_h
      end select
      if (glob_per) then
         write(*,'(A,3(ES12.4,A))') ' (Info) periodic loop residual (removed): exact ', &
              resid_x, ', trapezoid ', resid_t, ', hybrid ', resid_h, ' kJ/mol'
      end if
      do i = 2, ngrid1 - 1
         if (.not. mask1(i) .and. any(mask1(1:i-1)) .and. any(mask1(i+1:))) then
            write(*,'(A,F0.6,A)') ' WARNING: unsampled node s1 = ', gridmin1 + (i - 1) * dgrid1, &
                 ' between sampled ones: F across it is not determined (zero mean force used)'
         end if
      end do
      if (nfb > 0) write(*,'(A,I0,A)') ' WARNING: ', nfb, ' interval(s) between sampled nodes '// &
           'are covered by no fit: trapezoid of the mean forces used there (exact, hybrid)'
      write(*,'(A,I0,A)') ' (Info) shared nodes (bucket edges): ', count(nbk_node >= 2), &
           '; hybrid uses the trapezoid on the intervals next to them'
      dxt = maxval(abs(fes1_x - fes1_t), mask=mask1)
      dxh = maxval(abs(fes1_x - fes1_h), mask=mask1)
      dth = maxval(abs(fes1_t - fes1_h), mask=mask1)
      write(*,'(A,I0,A)') ' (Info) 1D profile at T_ext from the Gaussian fits; errors: ', &
           nblk1, '-block jackknife, relative to the minimum'
      write(*,'(A,3(F0.4,A))') '        max |difference|: exact-trapezoid ', dxt, &
           ', exact-hybrid ', dxh, ', trapezoid-hybrid ', dth, ' kJ/mol'
      write(*,'(A)') ' (Info) Free-energy profile (kJ/mol):          exact  +- sigma'// &
           '          trapezoid  +- sigma             hybrid  +- sigma'
      do i = 1, ngrid1
         s = gridmin1 + real(i - 1, dp) * dgrid1
         if (mask1(i)) then
            write(*,'(A,I6,A,F12.6,3(F16.6,A,F10.4),A)') '   bin ', i, '   s =', s, fes1_x(i), &
                 '  +-', sig1_x(i), fes1_t(i), '  +-', sig1_t(i), fes1_h(i), '  +-', sig1_h(i), &
                 trim(merge('   (shared)', '           ', nbk_node(i) >= 2))
         else
            write(*,'(A,I6,A,F12.6,A)') '   bin ', i, '   s =', s, '   (no data)'
         end if
      end do
      if (par_is_root()) then
         open(newunit=u, file='free_energy_1D.dat', status='replace', action='write', iostat=ios)
         if (ios /= 0) call die('cannot write free_energy_1D.dat')
         write(u,'(A)') '# s1   F_exact  sigma   mask (1: sampled; 0: no data, F = nan)'// &
              '   F_trap  sigma   F_hybrid  sigma'
         write(u,'(A)') '# F(s1) at T_ext (kJ/mol, min = 0) stitched by: exact = analytic integral of the'// &
              ' Gaussian fits; trap = trapezoid of the mean forces; hybrid = exact, trapezoid with the'// &
              ' averaged mean force on the intervals next to a shared (bucket-edge) node'
         write(u,'(A)') '# sigma: block jackknife relative to the minimum; STITCH '// &
              trim(stitch_name(stitch_mode))//' profile used for the n-D, T_phys and 2D outputs'
         do i = 1, ngrid1
            s = gridmin1 + real(i - 1, dp) * dgrid1
            call write_f1(u, s, i)
         end do
         if (glob_per) call write_f1(u, gridmax1, 1)
         close(u)
      end if
      write(*,'(A)') ' (Info) Free energy profiles along bucket CV -> free_energy_1D.dat'
   end subroutine stitch_gauss

   pure function stitch_name(m) result(nm)
      integer, intent(in) :: m
      character(len=9) :: nm
      select case (m)
      case (ST_EXACT);  nm = 'EXACT'
      case (ST_TRAP);   nm = 'TRAPEZOID'
      case default;     nm = 'HYBRID'
      end select
   end function stitch_name

   !  make_profile: one stitched profile (mode ST_*) and its jackknife.
   subroutine make_profile(mode, fe, sg, fj, resid, nfb)
      integer,  intent(in)  :: mode
      real(dp), intent(out) :: fe(ngrid1), sg(ngrid1), fj(ngrid1, nblk1), resid
      integer,  intent(out) :: nfb
      real(dp) :: d(ngrid1), r, mj
      integer  :: i, b, imin
      call increments(mode, dfds_all, inc_d, d, nfb)
      call integrate_inc(d, fe, resid)
      fe = fe - minval(fe, mask=mask1)
      imin = minloc(fe, 1, mask=mask1)
      do b = 1, nblk1
         call increments(mode, dfds_jk(:, b), inc_jk(:, b), d, i)
         call integrate_inc(d, fj(:, b), r)
         fj(:, b) = fj(:, b) - fj(imin, b)
      end do
      do i = 1, ngrid1
         mj = sum(fj(i, :)) / nblk1
         sg(i) = sqrt(real(nblk1 - 1, dp) / nblk1 * sum((fj(i, :) - mj)**2))
      end do
   end subroutine make_profile

   !  increments: d(i) = F(node i) - F(node i-1) over interval i.
   !    ST_EXACT : the fits' increment where a fit covers the interval
   !    ST_HYBRID: as ST_EXACT, but the trapezoid where node i-1 or node i is shared
   !               by two or more buckets (df there = inverse-variance averaged mean force)
   !    ST_TRAP  : the trapezoid of the mean forces everywhere
   !  The trapezoid is also the fallback where no fit covers the interval.
   !  Non-periodic: d(1) = 0.  nfb: intervals between two sampled nodes that needed
   !  the fallback (exact and hybrid only).
   subroutine increments(mode, df, inc, d, nfb)
      integer,  intent(in)  :: mode
      real(dp), intent(in)  :: df(ngrid1), inc(ngrid1)
      real(dp), intent(out) :: d(ngrid1)
      integer,  intent(out) :: nfb
      integer :: i, im
      logical :: glob_per, use_fit
      glob_per = (iwrap(icv_bucket) == 1) .and. spans_two_pi(gridmin1, gridmax1, dgrid1)
      nfb = 0
      do i = 1, ngrid1
         if (i == 1 .and. .not. glob_per) then
            d(1) = 0.0_dp
            cycle
         end if
         im = i - 1
         if (i == 1) im = ngrid1
         select case (mode)
         case (ST_EXACT)
            use_fit = .true.
         case (ST_HYBRID)
            use_fit = nbk_node(im) < 2 .and. nbk_node(i) < 2
         case default
            use_fit = .false.
         end select
         if (use_fit .and. inc_w(i) > 0.0_dp) then
            d(i) = inc(i)
         else
            d(i) = 0.5_dp * dgrid1 * (df(im) + df(i))
            if (use_fit .and. mask1(im) .and. mask1(i)) nfb = nfb + 1
         end if
      end do
   end subroutine increments

   !  integrate_inc: F(1) = 0, F(i) = F(i-1) + d(i).  Periodic: the loop sum
   !  (residual) is spread evenly over the intervals so that F closes.
   subroutine integrate_inc(d_in, fe, resid)
      real(dp), intent(in)  :: d_in(ngrid1)
      real(dp), intent(out) :: fe(ngrid1), resid
      real(dp) :: d(ngrid1)
      integer  :: i
      logical  :: glob_per
      glob_per = (iwrap(icv_bucket) == 1) .and. spans_two_pi(gridmin1, gridmax1, dgrid1)
      d = d_in
      resid = 0.0_dp
      if (glob_per) then
         resid = sum(d)
         d = d - resid / real(ngrid1, dp)
      end if
      fe(1) = 0.0_dp
      do i = 2, ngrid1
         fe(i) = fe(i-1) + d(i)
      end do
   end subroutine integrate_inc

   subroutine write_f1(u, s, i)
      integer,  intent(in) :: u, i
      real(dp), intent(in) :: s
      real(dp) :: nan
      nan = ieee_value(1.0_dp, ieee_quiet_nan)
      if (mask1(i)) then
         write(u,'(1x,f14.6,3x,f18.8,3x,f14.8,3x,i1,2(3x,f18.8,3x,f14.8))') s, fes1_x(i), sig1_x(i), 1, &
              fes1_t(i), sig1_t(i), fes1_h(i), sig1_h(i)
      else
         write(u,'(1x,f14.6,3x,f18.8,3x,f14.8,3x,i1,2(3x,f18.8,3x,f14.8))') s, nan, nan, 0, nan, nan, nan, nan
      end if
   end subroutine write_f1

   ! B*/free_energy_bucket.dat (GAUSS): s  P_h  F_h  sigma_F  F_fit  used
   subroutine write_bucket_gauss(path, s1, prob, fh, sig, ffit, used, n)
      character(len=*), intent(in) :: path
      integer,          intent(in) :: n
      real(dp),         intent(in) :: s1(n), prob(n), fh(n), sig(n), ffit(n)
      logical,          intent(in) :: used(n)
      integer :: u, ios, k
      if (.not. par_is_root()) return
      open(newunit=u, file=path, status='replace', action='write', iostat=ios)
      if (ios /= 0) call die('cannot write '//trim(path))
      write(u,'(A)') '# s1   P_h(s1)   F_h = -kT_ext ln P_h   sigma_F   F_fit (Gaussian fit)'// &
           '   used (1: in the fit)'
      do k = 1, n
         write(u,'(1x,f14.6,4(1x,es18.10),1x,i2)') s1(k), prob(k), fh(k), sig(k), ffit(k), &
              merge(1, 0, used(k))
      end do
      close(u)
   end subroutine write_bucket_gauss


   !===========================================================================
   !  FIT GAUSS, n-D part.  For every s1 node of the global
   !  lattice, from the n-D counts H(s1, s_r) of the buckets whose window holds
   !  that node (pooled where two windows share it: the conditional does not
   !  depend on the bucket bias):
   !    p(s_r|s1) = H / (sum_r H * dV_r)              conditional density
   !    Delta F   = -kT_ext ln p                       (nan where H = 0)
   !    F(s1,s_r) = F1d(s1) + Delta F                  -> free_energy_nD.bin
   !    F_phys(s1) = F1d(s1) - kT_phys ln sum_r p^(T_ext/T_phys) dV_r
   !                                                    -> free_energy_1D_phys.dat
   !  Errors of F_phys: jackknife of F1d (BLOCKS) and of the conditional term
   !  (NDBLOCKS), added in quadrature (marginal and conditional estimates of a
   !  multinomial are asymptotically independent), relative to the minimum.
   !  PRINT2D: F(s1,s2) = F1d(s1) - kT_ext ln P(s2|s1) from the same counts.
   !  Every rank handles the slabs it owns and writes its s1 blocks itself.
   !===========================================================================
   subroutine nd_outputs()
      integer, parameter :: HDR0 = 56          ! header bytes before the axis records
      integer :: ibk, g, is, ig, k, b, ios, me, i, nocc_max, nsh, ish, ihold
      integer, allocatable :: nocc(:), occ_rank(:, :), shared_id(:), c(:, :, :), buf(:, :), fac(:)
      type(i4buf_t), allocatable :: stash(:)
      real(dp) :: t0, t1
      character(len=*), parameter :: fname = 'free_energy_nD.bin'

      t0 = omp_get_wtime()
      me = par_rank()
      nd_nt = hists(1)%nt
      nd_dvol = 1.0_dp
      do i = 1, ncv
         if (i /= icv_bucket) nd_dvol = nd_dvol * glob_dgrid(i)
      end do
      allocate(off2(max(1, n2d)))
      k = 0
      do i = 1, n2d
         off2(i) = k
         k = k + ngrid1 * hists(1)%ax(icv2_list(i))%n
      end do

      ! ---- which buckets hold each global node, and which rank holds that slice --
      nocc_max = 4
      allocate(nocc(ngrid1), occ_rank(nocc_max, ngrid1), shared_id(ngrid1))
      nocc = 0
      do ibk = 1, nbucket
         do is = 1, hists(ibk)%ns
            ig = global_node(ibk, is)
            nocc(ig) = nocc(ig) + 1
            if (nocc(ig) > nocc_max) call die('nd_outputs: a node is in more than 4 windows')
            do g = 1, hists(ibk)%ngroup
               if (is >= hists(ibk)%g_lo(g) .and. is <= hists(ibk)%g_hi(g)) &
                  occ_rank(nocc(ig), ig) = hists(ibk)%g_owner(g)
            end do
         end do
      end do
      if (any(nocc == 0)) call die('nd_outputs: a node of the bucket-CV lattice is in no window')
      nsh = 0;  shared_id = 0
      do ig = 1, ngrid1
         if (nocc(ig) > 1) then
            nsh = nsh + 1;  shared_id(ig) = nsh
         end if
      end do
      allocate(stash(nsh))

      ! ---- header (rank 0), then every rank opens the file ---------------------------
      nd_hdr = HDR0 + 32_i8 * ncv
      if (par_is_root()) call nd_header(fname, nd_hdr, 0.0_dp, .true.)
      call par_barrier()
      open(newunit=nd_u, file=fname, access='stream', form='unformatted', status='old', &
           action='readwrite', iostat=ios)
      if (ios /= 0) call die('cannot open '//fname)

      allocate(nd_lnode(ngrid1), nd_ljk(ngrid1 * nblkn), nd_have(ngrid1), nd_lf(2 * ngrid1), &
               nd_c2(max(1, k)), nd_p2(max(1, k)), nd_p2c(max(1, k)))
      nd_lnode = 0.0_dp;  nd_ljk = 0.0_dp;  nd_have = 0.0_dp;  nd_lf = 0.0_dp
      nd_c2 = 0.0_dp;  nd_p2 = 0.0_dp;  nd_p2c = 0.0_dp
      nd_fmin_loc = huge(1.0_dp)

      ! ---- frames per s1 node, including those outside the other CVs' grids: the
      !      conditional density is normalised by them (pooled over shared nodes)
      allocate(nd_nall(ngrid1));  nd_nall = 0.0_dp
      do ibk = 1, nbucket
         do is = 1, hists(ibk)%ns
            ig = global_node(ibk, is)
            nd_nall(ig) = nd_nall(ig) + real(sum(hists(ibk)%marg(:, is)), dp)
         end do
      end do

      ! ---- index maps of the grid check and the 2D surfaces -----------------------------
      allocate(fac(ncv), map2f(max(1, n2d)), map2c(max(1, n2d)))
      do k = 1, 2
         fac = 2**k;  fac(icv_bucket) = 1
         call build_map(fac, 0, map1(k))
      end do
      do k = 1, n2d
         fac = 1
         call build_map(fac, icv2_list(k), map2f(k))
         fac = 2;  fac(icv_bucket) = 1;  fac(icv2_list(k)) = 1
         call build_map(fac, icv2_list(k), map2c(k))
      end do

      ! ---- own slabs: unshared nodes now, shared ones into the stash ------------------
      do ibk = 1, nbucket
         do g = 1, hists(ibk)%ngroup
            if (hists(ibk)%g_owner(g) /= me) cycle
            call hist_slab(hists(ibk), g, c)
            do is = hists(ibk)%g_lo(g), hists(ibk)%g_hi(g)
               ig = global_node(ibk, is)
               if (nocc(ig) == 1) then
                  call nd_node(ig, c(:, :, is))
               else
                  ish = shared_id(ig)
                  if (.not. allocated(stash(ish)%a)) then
                     allocate(stash(ish)%a(nd_nt, nblkn));  stash(ish)%a = 0
                  end if
                  stash(ish)%a = stash(ish)%a + c(:, :, is)
               end if
            end do
            deallocate(c)
         end do
         call hist_free(hists(ibk))
      end do

      ! ---- shared nodes: sum the slices onto the rank of the first occurrence --------
      if (nsh > 0) allocate(buf(nd_nt, nblkn))
      do ig = 1, ngrid1
         if (nocc(ig) < 2) cycle
         ish = shared_id(ig);  ihold = occ_rank(1, ig)
         if (allocated(stash(ish)%a)) then
            call par_reduce_i4(stash(ish)%a, buf, nd_nt * nblkn, ihold)
            deallocate(stash(ish)%a)
         else
            buf = 0
            call par_reduce_i4(buf, buf, nd_nt * nblkn, ihold)   ! zeros; recv unused here
         end if
         if (me == ihold) call nd_node(ig, buf)
      end do
      close(nd_u)

      ! ---- collect, project, write --------------------------------------------------------
      call par_sum_r8(nd_lnode);  call par_sum_r8(nd_ljk);  call par_sum_r8(nd_have)
      call par_sum_r8(nd_lf)
      if (n2d > 0) then
         call par_sum_r8(nd_c2);  call par_sum_r8(nd_p2);  call par_sum_r8(nd_p2c)
      end if
      call par_min_r8(nd_fmin_loc)
      call par_barrier()
      if (par_is_root()) then
         call nd_header(fname, nd_hdr, nd_fmin_loc, .false.)
         call write_phys()
         if (n2d > 0) call write_2d_all()
      end if
      t1 = omp_get_wtime()
      write(*,'(A,A,A,I0,A,I0,A,F0.3,A)') ' (Info) n-D free energy F(s1,...) -> ', fname, &
           ' (', ngrid1, ' x ', nd_nt, ' values, real64; format: FORMAT_nD.md)  (', t1 - t0, ' s)'
      write(*,'(A,ES14.6,A)') '        min F over the bins with data = ', nd_fmin_loc, &
           ' kJ/mol (stored in the header; F = F1d + Delta F, F1d min = 0)'

   end subroutine nd_outputs


   ! one global node: Delta F block, projection terms, 2D marginals
   subroutine nd_node(ig, cnt)
      integer, intent(in) :: ig
      integer, intent(in) :: cnt(nd_nt, nblkn)
      real(dp), allocatable :: fblk(:), tot(:), lg(:), pe(:)
      real(dp) :: ntot, nb_, lg1(1), nin, scl
      integer(i8) :: it
      integer :: bb, j2, k, c, lev, n2
      allocate(fblk(nd_nt), tot(nd_nt))
      do it = 1, nd_nt
         tot(it) = real(sum(cnt(it, :)), dp)
      end do
      nin = sum(tot)                     ! frames in the n-D grid at this node
      ntot = max(nd_nall(ig), nin)       ! all frames at this node (normalisation)
      scl = 1.0_dp
      if (nin > 0.0_dp) scl = ntot / nin
      fblk = ieee_value(1.0_dp, ieee_quiet_nan)
      if (nin > 0.0_dp .and. mask1(ig)) then
         !$omp parallel do default(shared) private(it) schedule(static)
         do it = 1, nd_nt
            if (tot(it) > 0.0_dp) fblk(it) = fes1(ig) - KB * t_ext * log(tot(it) / (ntot * nd_dvol))
         end do
         !$omp end parallel do
         nd_fmin_loc = min(nd_fmin_loc, minval(fblk, mask=(tot > 0.0_dp)))
         nd_have(ig) = 1.0_dp
         nd_lnode(ig) = cond_lse(tot, ntot)
         if (nblkn >= 2) then
            do bb = 1, nblkn
               nb_ = (nin - real(sum(int(cnt(:, bb), i8)), dp)) * scl
               if (nb_ > 0.0_dp) then
                  nd_ljk((bb - 1) * ngrid1 + ig) = cond_lse(tot - real(cnt(:, bb), dp), nb_)
               else
                  nd_ljk((bb - 1) * ngrid1 + ig) = ieee_value(1.0_dp, ieee_quiet_nan)
               end if
            end do
         end if
         ! grid-sensitivity check of the 1D projection: other CVs' bins merged 2x and 4x
         do lev = 1, 2
            call map_lse(map1(lev), tot, ntot, lg1)
            nd_lf((lev - 1) * ngrid1 + ig) = lg1(1)
         end do
         ! 2D surfaces with each PRINT2D CV
         do k = 1, n2d
            c = icv2_list(k);  n2 = hists(1)%ax(c)%n
            allocate(lg(n2), pe(n2))
            pe = 0.0_dp                                         ! T_ext: P(s2|s1)
            do it = 1, nd_nt
               j2 = map2f(k)%grp(it)
               pe(j2) = pe(j2) + tot(it)
            end do
            do j2 = 1, n2
               nd_c2(off2(k) + (j2 - 1) * ngrid1 + ig) = pe(j2) / ntot
            end do
            call map_lse(map2f(k), tot, ntot, lg)               ! T_phys, own grid
            do j2 = 1, n2
               nd_p2(off2(k) + (j2 - 1) * ngrid1 + ig) = lg(j2)
            end do
            call map_lse(map2c(k), tot, ntot, lg)               ! T_phys, rest merged 2x
            do j2 = 1, n2
               nd_p2c(off2(k) + (j2 - 1) * ngrid1 + ig) = lg(j2)
            end do
            deallocate(lg, pe)
         end do
      end if
      write(nd_u, pos=nd_hdr + (ig - 1) * nd_nt * 8_i8 + 1) fblk
   end subroutine nd_node

   ! ln sum_r (n_r / (N dV))^alpha dV over the bins with n_r > 0
   real(dp) function cond_lse(n, ntot) result(l)
      real(dp), intent(in) :: n(nd_nt), ntot
      real(dp) :: alpha, mx, sm, v
      integer(i8) :: it
      alpha = t_ext / t_phys
      mx = -huge(1.0_dp)
      do it = 1, nd_nt
         if (n(it) > 0.0_dp) mx = max(mx, alpha * log(n(it) / (ntot * nd_dvol)))
      end do
      sm = 0.0_dp
      !$omp parallel do default(shared) private(it, v) reduction(+:sm) schedule(static)
      do it = 1, nd_nt
         if (n(it) > 0.0_dp) then
            v = alpha * log(n(it) / (ntot * nd_dvol)) - mx
            sm = sm + exp(v)
         end if
      end do
      !$omp end parallel do
      l = mx + log(sm * nd_dvol)
   end function cond_lse

   !---------------------------------------------------------------------------
   ! build_map: bins of the other CVs merged fac(i) at a time along axis i
   ! (fac(icv_bucket) ignored), grouped by the merged index along CV c (c = 0:
   ! one group).  mp%m(it) = merged bin of original bin it; mp%w = number of
   ! original bins in each merged bin (the last one of an axis may hold
   ! fewer); mp%grp = group of each merged bin.  identity: no merging.
   !---------------------------------------------------------------------------
   subroutine build_map(fac, c, mp)
      integer,     intent(in)  :: fac(ncv), c
      type(map_t), intent(out) :: mp
      integer(i8) :: it, itm, strm(ncv), str_c
      integer :: i, j, nm(ncv)
      mp%ntm = 1;  strm = 0;  nm = 1
      do i = 1, ncv
         if (i == icv_bucket) cycle
         nm(i) = (hists(1)%ax(i)%n + fac(i) - 1) / fac(i)
         strm(i) = mp%ntm
         mp%ntm = mp%ntm * int(nm(i), i8)
      end do
      mp%identity = all(fac == 1 .or. [(i == icv_bucket, i = 1, ncv)])
      mp%ng = 1;  str_c = 1
      if (c > 0) then
         mp%ng = nm(c);  str_c = strm(c)
      end if
      allocate(mp%w(mp%ntm), mp%grp(mp%ntm))
      if (.not. mp%identity) allocate(mp%m(nd_nt))
      mp%w = 0.0_dp
      do it = 1, nd_nt
         itm = 1
         do i = 1, ncv
            if (i == icv_bucket) cycle
            j = int(mod((it - 1) / hists(1)%stride(i), int(hists(1)%ax(i)%n, i8)))   ! 0-based
            itm = itm + int(j / fac(i), i8) * strm(i)
         end do
         if (.not. mp%identity) mp%m(it) = itm
         mp%w(itm) = mp%w(itm) + 1.0_dp
      end do
      do itm = 1, mp%ntm
         mp%grp(itm) = int(mod((itm - 1) / str_c, int(mp%ng, i8))) + 1
      end do
   end subroutine build_map

   !---------------------------------------------------------------------------
   ! map_lse: lg(g) = ln sum (n/(N w dV))^alpha (w dV) over the merged bins of
   ! group g (LNONE if the group has no counts).  tot = counts per original bin.
   !---------------------------------------------------------------------------
   subroutine map_lse(mp, tot, ntot, lg)
      type(map_t), intent(in)  :: mp
      real(dp),    intent(in)  :: tot(nd_nt), ntot
      real(dp),    intent(out) :: lg(mp%ng)
      real(dp), allocatable :: totm(:), v(:)
      real(dp) :: mx(mp%ng), sm(mp%ng), alpha
      integer(i8) :: it
      integer :: g
      alpha = t_ext / t_phys
      if (mp%identity) then
         allocate(totm(mp%ntm));  totm = tot
      else
         allocate(totm(mp%ntm));  totm = 0.0_dp
         do it = 1, nd_nt
            totm(mp%m(it)) = totm(mp%m(it)) + tot(it)
         end do
      end if
      allocate(v(mp%ntm))
      !$omp parallel do default(shared) private(it) schedule(static)
      do it = 1, mp%ntm
         if (totm(it) > 0.0_dp) then
            v(it) = alpha * log(totm(it) / (ntot * mp%w(it) * nd_dvol)) + log(mp%w(it) * nd_dvol)
         else
            v(it) = LNONE
         end if
      end do
      !$omp end parallel do
      mx = LNONE;  sm = 0.0_dp
      do it = 1, mp%ntm
         g = mp%grp(it)
         if (v(it) > mx(g)) mx(g) = v(it)
      end do
      do it = 1, mp%ntm
         if (totm(it) > 0.0_dp) then
            g = mp%grp(it)
            sm(g) = sm(g) + exp(v(it) - mx(g))
         end if
      end do
      lg = LNONE
      do g = 1, mp%ng
         if (sm(g) > 0.0_dp) lg(g) = mx(g) + log(sm(g))
      end do
   end subroutine map_lse

   ! free_energy_1D_phys.dat: s  F_phys  sigma  mask  F_phys(2x)  F_phys(4x)
   subroutine write_phys()
      real(dp) :: fp(ngrid1), sg(ngrid1), fc(ngrid1, 2), s, kp, d1(nblk1), d2(max(1, nblkn)), nan
      real(dp) :: rz(2), fr(2), z
      logical :: ok(ngrid1), glob_per
      integer :: iref, uo, j, b, ios, lev, nz
      nan = ieee_value(1.0_dp, ieee_quiet_nan)
      glob_per = (iwrap(icv_bucket) == 1) .and. spans_two_pi(gridmin1, gridmax1, dgrid1)
      kp = KB * t_phys
      ok = mask1 .and. (nd_have > 0.5_dp)
      fp = nan;  sg = nan;  fc = nan
      if (.not. any(ok)) return
      where (ok) fp = fes1 - kp * nd_lnode
      fp = fp - minval(fp, mask=ok)
      iref = minloc(fp, 1, mask=ok)
      do lev = 1, 2                     ! coarse profiles, equal to the fine one at iref
         do j = 1, ngrid1
            if (ok(j)) fc(j, lev) = fes1(j) - kp * nd_lf((lev - 1) * ngrid1 + j)
         end do
         fc(:, lev) = fc(:, lev) - fc(iref, lev)
      end do
      do j = 1, ngrid1
         if (.not. ok(j)) cycle
         d1 = fj1(j, :) - fj1(iref, :)
         sg(j) = real(nblk1 - 1, dp) / nblk1 * sum((d1 - sum(d1) / nblk1)**2)
         if (nblkn >= 2) then
            do b = 1, nblkn
               d2(b) = -kp * (nd_ljk((b - 1) * ngrid1 + j) - nd_ljk((b - 1) * ngrid1 + iref))
            end do
            sg(j) = sg(j) + real(nblkn - 1, dp) / nblkn * sum((d2 - sum(d2) / nblkn)**2)
         end if
         sg(j) = sqrt(sg(j))
      end do
      open(newunit=uo, file='free_energy_1D_phys.dat', status='replace', action='write', iostat=ios)
      if (ios /= 0) call die('cannot write free_energy_1D_phys.dat')
      write(uo,'(A)') '# s1   F_phys(s1) = -kT_phys ln int exp(-F(s1,s_r)/kT_phys) ds_r'// &
           ' (kJ/mol, min = 0)   sigma   mask   F_phys(2x)   F_phys(4x)'
      write(uo,'(A)') '# F_phys(2x), (4x): the same projection with the other CVs'' bins merged'// &
           ' 2 and 4 at a time (grid-sensitivity check; equal to F_phys at its minimum)'
      if (nblkn < 2) write(uo,'(A)') '# NDBLOCKS = 1: sigma holds only the error of F1d'
      do j = 1, ngrid1
         s = gridmin1 + real(j - 1, dp) * dgrid1
         write(uo,'(1x,f14.6,3x,f18.8,3x,f14.8,3x,i1,2(3x,f18.8))') s, fp(j), sg(j), &
              merge(1, 0, ok(j)), fc(j, :)
      end do
      if (glob_per) write(uo,'(1x,f14.6,3x,f18.8,3x,f14.8,3x,i1,2(3x,f18.8))') gridmax1, fp(1), &
           sg(1), merge(1, 0, ok(1)), fc(1, :)
      close(uo)
      write(*,'(A,F0.1,A)') ' (Info) physical projection at T_phys = ', t_phys, &
           ' K -> free_energy_1D_phys.dat  (s  F  sigma  mask  F(2x)  F(4x))'
      ! ---- grid-sensitivity summary --------------------------------------------------
      do lev = 1, 2
         rz(lev) = 0.0_dp;  nz = 0;  fr(lev) = 0.0_dp
         do j = 1, ngrid1
            if (.not. ok(j) .or. j == iref) cycle      ! (nested: sg = NaN where not ok)
            if (.not. (sg(j) > 0.0_dp)) cycle
            z = (fc(j, lev) - fp(j)) / sg(j)
            rz(lev) = rz(lev) + z * z;  nz = nz + 1
            if (abs(z) > 1.0_dp) fr(lev) = fr(lev) + 1.0_dp
         end do
         if (nz > 0) then
            rz(lev) = sqrt(rz(lev) / nz);  fr(lev) = 100.0_dp * fr(lev) / nz
         end if
      end do
      write(*,'(A)') ' (Info) grid-sensitivity check of F_phys (other CVs'' bins merged):'
      write(*,'(A,F8.2,A,F6.1,A)') '        2x coarser: RMS(dF/sigma) = ', rz(1), ',  ', fr(1), &
           '% of the nodes differ by more than sigma'
      write(*,'(A,F8.2,A,F6.1,A)') '        4x coarser: RMS(dF/sigma) = ', rz(2), ',  ', fr(2), &
           '% of the nodes differ by more than sigma'
      if (rz(1) > 1.0_dp) then
         write(*,'(A)') ' WARNING: F_phys changes by more than its error when the other CVs'' bins are'
         write(*,'(A)') '          merged 2x: the projection depends on the grid (sparse n-D histogram'
         write(*,'(A)') '          or too coarse bins).  Compare the F(2x)/F(4x) columns, change the grids'
         write(*,'(A)') '          of the other CVs, or project over fewer CVs.'
      end if
      do j = 1, ngrid1
         s = gridmin1 + real(j - 1, dp) * dgrid1
         if (ok(j)) write(*,'(A,I6,A,F16.8,A,F16.8,A,F12.6,A,2F12.4,A)') '   bin ', j, '   s =', s, &
              '   F_phys =', fp(j), '  +-', sg(j), '   (2x, 4x:', fc(j, :), ')'
      end do
   end subroutine write_phys

   !---------------------------------------------------------------------------
   ! 2D surfaces with each PRINT2D CV c:
   !  free_energy_2D_cv<c>.dat      : s1 s2 F(s1,s2) P(s2|s1)   at T_ext
   !        F = F1d(s1) - kT_ext ln P(s2|s1)
   !  free_energy_2D_phys_cv<c>.dat : s1 s2 F_phys(s1,s2) F_phys(2x)   at T_phys
   !        F_phys = F1d(s1) - kT_phys ln sum_{other CVs} p^(T_ext/T_phys) dV
   !        (2x: the other CVs' bins merged 2 at a time; equal at the minimum)
   !  min = 0, nan where there is no data; a blank line after each s1 block.
   !---------------------------------------------------------------------------
   subroutine write_2d_all()
      real(dp), allocatable :: fe(:, :), fp(:, :), fc(:, :)
      real(dp) :: p, nan, s, s2, kp, ke, rms
      integer :: uo, i1, j, jj, nout2, i, ios, k, c, n2, imn(2), nrm
      logical :: circ2, glob_per
      character(len=64) :: f1, f2
      nan = ieee_value(1.0_dp, ieee_quiet_nan)
      glob_per = (iwrap(icv_bucket) == 1) .and. spans_two_pi(gridmin1, gridmax1, dgrid1)
      kp = KB * t_phys;  ke = KB * t_ext
      do k = 1, n2d
         c = icv2_list(k);  n2 = hists(1)%ax(c)%n
         circ2 = hists(1)%ax(c)%circ
         nout2 = n2;  if (circ2) nout2 = n2 + 1
         allocate(fe(ngrid1, n2), fp(ngrid1, n2), fc(ngrid1, n2))
         fe = nan;  fp = nan;  fc = nan
         do i1 = 1, ngrid1
            if (.not. (mask1(i1) .and. nd_have(i1) > 0.5_dp)) cycle
            do j = 1, n2
               p = nd_c2(off2(k) + (j - 1) * ngrid1 + i1)
               if (p > 0.0_dp) fe(i1, j) = fes1(i1) - ke * log(p)
               if (nd_p2(off2(k) + (j - 1) * ngrid1 + i1) > LNONE * 0.1_dp) &
                  fp(i1, j) = fes1(i1) - kp * nd_p2(off2(k) + (j - 1) * ngrid1 + i1)
               if (nd_p2c(off2(k) + (j - 1) * ngrid1 + i1) > LNONE * 0.1_dp) &
                  fc(i1, j) = fes1(i1) - kp * nd_p2c(off2(k) + (j - 1) * ngrid1 + i1)
            end do
         end do
         fe = fe - minval(fe, mask=.not. ieee_is_nan(fe))
         imn = minloc(fp, mask=.not. ieee_is_nan(fp))
         fp = fp - fp(imn(1), imn(2))
         fc = fc - fc(imn(1), imn(2))
         rms = 0.0_dp;  nrm = 0
         do i1 = 1, ngrid1
            do j = 1, n2
               if (ieee_is_nan(fp(i1, j)) .or. ieee_is_nan(fc(i1, j))) cycle
               if (fp(i1, j) > 10.0_dp * kp) cycle
               rms = rms + (fc(i1, j) - fp(i1, j))**2;  nrm = nrm + 1
            end do
         end do
         if (nrm > 0) rms = sqrt(rms / nrm)
         write(f1, '(A,I0,A)') 'free_energy_2D_cv', c, '.dat'
         write(f2, '(A,I0,A)') 'free_energy_2D_phys_cv', c, '.dat'
         open(newunit=uo, file=trim(f1), status='replace', action='write', iostat=ios)
         if (ios /= 0) call die('cannot write '//trim(f1))
         write(uo,'(A,I0,A,I0,A)') '# s', icv_bucket, '  s', c, '  F(s1,s2) at T_ext (kJ/mol, min 0;'// &
              ' nan: no data)  P(s2|s1) (bin probability)'
         do i1 = 1, ngrid1 + merge(1, 0, glob_per)
            i = i1;  if (i1 > ngrid1) i = 1
            s = gridmin1 + real(i1 - 1, dp) * dgrid1
            do j = 1, nout2
               jj = j;  if (circ2) jj = wrap_bin(j, n2)
               s2 = hists(1)%ax(c)%x0 + real(j - 1, dp) * hists(1)%ax(c)%dx
               write(uo,'(4es16.8)') s, s2, fe(i, jj), nd_c2(off2(k) + (jj - 1) * ngrid1 + i)
            end do
            write(uo,'(A)') ''
         end do
         close(uo)
         open(newunit=uo, file=trim(f2), status='replace', action='write', iostat=ios)
         if (ios /= 0) call die('cannot write '//trim(f2))
         write(uo,'(A,I0,A,I0,A)') '# s', icv_bucket, '  s', c, '  F_phys(s1,s2) at T_phys (kJ/mol,'// &
              ' min 0; nan: no data)  F_phys(2x: other CVs'' bins merged 2 at a time)'
         do i1 = 1, ngrid1 + merge(1, 0, glob_per)
            i = i1;  if (i1 > ngrid1) i = 1
            s = gridmin1 + real(i1 - 1, dp) * dgrid1
            do j = 1, nout2
               jj = j;  if (circ2) jj = wrap_bin(j, n2)
               s2 = hists(1)%ax(c)%x0 + real(j - 1, dp) * hists(1)%ax(c)%dx
               write(uo,'(4es16.8)') s, s2, fp(i, jj), fc(i, jj)
            end do
            write(uo,'(A)') ''
         end do
         close(uo)
         write(*,'(A,I0,A,A,A,A)') ' (Info) 2D surfaces with CV ', c, ' -> ', trim(f1), ' (T_ext), ', &
              trim(f2)//' (T_phys)'
         write(*,'(A,F0.3,A)') '        T_phys grid check: RMS(F(2x) - F) = ', rms, &
              ' kJ/mol over the points with F_phys < 10 kT_phys'
         deallocate(fe, fp, fc)
      end do
   end subroutine write_2d_all


   ! global lattice node of window node is of bucket ibk
   integer function global_node(ibk, is) result(ig)
      integer, intent(in) :: ibk, is
      real(dp) :: s
      s = buckets(ibk)%gmin(icv_bucket) + real(is - 1, dp) * dgrid1
      ig = nint((s - gridmin1) / dgrid1) + 1
      if ((iwrap(icv_bucket) == 1) .and. spans_two_pi(gridmin1, gridmax1, dgrid1)) &
         ig = wrap_bin(ig, ngrid1)
      if (ig < 1 .or. ig > ngrid1) call die('global_node: index out of range')
   end function global_node

   ! header of free_energy_nD.bin (see FORMAT_nD.md)
   subroutine nd_header(fname, hdr, fmin, create)
      character(len=*), intent(in) :: fname
      integer(i8),      intent(in) :: hdr
      real(dp),         intent(in) :: fmin
      logical,          intent(in) :: create     ! new file, or rewrite the header only
      integer :: u, ios, i
      logical :: glob_per
      integer(i8) :: nval
      glob_per = (iwrap(icv_bucket) == 1) .and. spans_two_pi(gridmin1, gridmax1, dgrid1)
      if (create) then
         open(newunit=u, file=fname, access='stream', form='unformatted', status='replace', &
              action='write', iostat=ios)
      else
         open(newunit=u, file=fname, access='stream', form='unformatted', status='old', &
              action='readwrite', iostat=ios)
      end if
      if (ios /= 0) call die('cannot write '//fname)
      nval = hists(1)%nt * int(ngrid1, i8)
      write(u, pos=1) 'BRNDF001', 1_i4, int(ncv, i4), int(icv_bucket, i4), 0_i4, &
                      t_ext, t_phys, fmin
      do i = 1, ncv                                    ! other CVs, then the bucket CV
         if (i == icv_bucket) cycle
         write(u) int(i, i4), int(hists(1)%ax(i)%n, i4), merge(1_i4, 0_i4, hists(1)%ax(i)%circ), &
                  0_i4, hists(1)%ax(i)%x0, hists(1)%ax(i)%dx
      end do
      write(u) int(icv_bucket, i4), int(ngrid1, i4), merge(1_i4, 0_i4, glob_per), 0_i4, &
               gridmin1, dgrid1
      write(u) nval
      close(u)
      if (hdr /= 56_i8 + 32_i8 * ncv) call die('nd_header: header size mismatch')
   end subroutine nd_header

   subroutine stitch()
      real(dp) :: s, ref_f1, mean_f, f_loop
      integer :: i, u, ios, nout
      logical :: glob_per

      glob_per = (iwrap(icv_bucket) == 1) .and. &
                 spans_two_pi(gridmin1, gridmax1, dgrid1)

      allocate(fes1(ngrid1));  fes1 = 0.0_dp

      if (glob_per) then
         ! Uniform closed trapezoid: ∮ f ds = dgrid1 * sum(f_i).  Remove the
         ! non-conservative part so F is single-valued on the circle.
         mean_f = 0.0_dp
         do i = 1, ngrid1
            mean_f = mean_f + dfds_all(i)
         end do
         mean_f = mean_f / real(ngrid1, dp)
         do i = 1, ngrid1
            dfds_all(i) = dfds_all(i) - mean_f
         end do
         write(*,'(A,ES14.6,A)') &
              ' (Info) periodic dF/ds: subtracted mean ', mean_f, &
              ' so loop integral ∮ dF = 0'

         ! F at the mean-force nodes: F(s_1)=0, then trapezoid including the
         ! wrap-around interval (f_N, f_1) which closes +pi onto -pi.
         fes1(1) = 0.0_dp
         do i = 1, ngrid1 - 1
            fes1(i+1) = fes1(i) + 0.5_dp * dgrid1 * (dfds_all(i) + dfds_all(i+1))
         end do
         f_loop = fes1(ngrid1) + 0.5_dp * dgrid1 * (dfds_all(ngrid1) + dfds_all(1))
         write(*,'(A,ES14.6,A)') &
              ' (Info) periodic trapezoid residual F(+pi)-F(-pi) = ', f_loop, &
              ' kJ/mol  (should be ~0)'

         nout = ngrid1
         ref_f1 = fes1(1)
         do i = 2, ngrid1
            if (fes1(i) < ref_f1) ref_f1 = fes1(i)
         end do
         do i = 1, ngrid1
            fes1(i) = fes1(i) - ref_f1
         end do
      else
         ! cumulative trapezoid of dF/ds (open interval, original indexing)
         !fes1(1) = 0.5_dp * dgrid1 * (dfds_all(1) + dfds_all(2))
         fes1(1) = 0.0_dp
         do i = 2, ngrid1
            !fes1(i) = fes1(i-1) + 0.5_dp * dgrid1 * (dfds_all(i) + dfds_all(i+1))
            fes1(i) = fes1(i-1) + 0.5_dp * dgrid1 * (dfds_all(i-1) + dfds_all(i))
         end do
         nout = ngrid1 
         ! [fix of the original code] min over ALL nodes and shift ALL nodes (the original used
         ! 1..ngrid1-1, leaving the last written point unshifted).
         ref_f1 = fes1(1)
         do i = 2, ngrid1
            if (fes1(i) < ref_f1) ref_f1 = fes1(i)
         end do
         do i = 1, ngrid1
            fes1(i) = fes1(i) - ref_f1
         end do
      end if

      write(*,'(A,F18.8,A)') ' (Info) 1D reference REF_F1 = min(F) = ', ref_f1, &
           ' kJ/mol  (subtracted; output min is 0)'

      write(*,'(A,I0)') ' (Info) Number of grids along bucket CV = ', ngrid1
      write(*,'(A)') ' (Info) Free-energy profile (shifted, kJ/mol):'
      do i = 1, nout
         s = gridmin1 + real(i - 1, dp) * dgrid1
         write(*,'(A,I6,A,F16.8,A,F16.8)') '   bin ', i, '   s =', s, '   F =', fes1(i)
      end do

      open(newunit=u, file='free_energy_1D.dat', status='replace', &
           action='write', iostat=ios)
      if (ios /= 0) call die('cannot write free_energy_1D.dat')
      do i = 1, nout
         s = gridmin1 + real(i - 1, dp) * dgrid1
         write(u,'(1x,f14.6,3x,f18.8)') s, fes1(i)
      end do
      ! Periodic CV: close the profile so F(+pi) = F(-pi).
      if (glob_per) write(u,'(1x,f14.6,3x,f18.8)') gridmax1, fes1(1)
      close(u)
      write(*,'(A)') ' (Info) Free energy profile along bucket CV -> free_energy_1D.dat'
   end subroutine stitch

   !===========================================================================
   subroutine write_pu(path, s1, prob, fes, n)
      character(len=*), intent(in) :: path
      integer,          intent(in) :: n
      real(dp),         intent(in) :: s1(n), prob(n), fes(n)
      integer :: u, ios, k
      open(newunit=u, file=path, status='replace', action='write', iostat=ios)
      if (ios /= 0) call die('cannot write '//trim(path))
      do k = 1, n
         write(u,'(1x,f14.6,2(1x,es18.10))') s1(k), prob(k), fes(k)
      end do
      close(u)
   end subroutine write_pu

   subroutine write_gradients(path, s1, fes, dfds, n)
      character(len=*), intent(in) :: path
      integer,          intent(in) :: n
      real(dp),         intent(in) :: s1(n), fes(n), dfds(n)
      integer :: u, ios, k
      if (.not. par_is_root()) return
      open(newunit=u, file=path, status='replace', action='write', iostat=ios)
      if (ios /= 0) call die('cannot write '//trim(path))
      do k = 1, n                              ! s, F(s), dF/ds
         write(u,'(f14.6,2x,f16.8,2x,f16.8)') s1(k), fes(k), dfds(k)
      end do
      close(u)
   end subroutine write_gradients

   !===========================================================================
   subroutine read_colvar_two(path, c1, c2, v1, v2, n)
      character(len=*),      intent(in)  :: path
      integer,               intent(in)  :: c1, c2
      real(dp), allocatable, intent(out) :: v1(:), v2(:)
      integer,               intent(out) :: n
      integer :: u, ios, k, cmax
      character(len=1024) :: line
      logical :: ok
      real(dp), allocatable :: tmp(:)

      cmax = max(c1, c2)
      allocate(tmp(cmax))
      open(newunit=u, file=path, status='old', action='read', iostat=ios)
      if (ios /= 0) call die('cannot open COLVAR: '//trim(path))

      n = 0                                     ! pass 1: count data frames
      do
         call get_record(u, line, ok)
         if (.not. ok) exit
         n = n + 1
      end do
      if (n == 0) call die('no data lines in '//trim(path))

      allocate(v1(n), v2(n))
      rewind(u)
      k = 0                                     ! pass 2: read the two columns
      do
         call get_record(u, line, ok)
         if (.not. ok) exit
         k = k + 1
         read(line, *) tmp(1:cmax)
         v1(k) = tmp(c1)
         v2(k) = tmp(c2)
      end do
      close(u)
      deallocate(tmp)
   end subroutine read_colvar_two

   !===========================================================================
   !  hist2d_omp: 2D histogram of one bucket.
   !
   !  Periodic CVs (iwrap=1): fold samples by 2*pi before binning.  If the
   !  global lattice spans a full period, the first node (gridmin = -pi,
   !  bucket 1) and the last node (gridmax = +pi, last bucket) are the SAME
   !  distinct bin: wrap_bin maps nbin+1 -> 1, and +pi is folded onto -pi.
   !===========================================================================
   subroutine hist2d_omp(cv_b, cv_p, tlo, thi, gminb, gmaxb, prob, norm)
      real(dp), intent(in)    :: cv_b(:), cv_p(:)
      integer,  intent(in)    :: tlo, thi
      real(dp), intent(in)    :: gminb, gmaxb
      real(dp), intent(inout) :: prob(:,:), norm(:)
      real(dp), allocatable   :: pp(:,:), pn(:)
      integer :: i, ibin, jbin, nper1, nper2
      logical :: wrap1, wrap2, full1, full2, inb
      real(dp) :: cvb, cvp

      wrap1 = (iwrap(icv_bucket) == 1)
      wrap2 = (iwrap(icv2) == 1)
      full1 = wrap1 .and. spans_two_pi(gridmin1, gridmax1, dgrid1)
      full2 = wrap2 .and. spans_two_pi(gridmin2, gridmax2, dgrid2)
      nper1 = ngrid1                          ! already interval count (no +pi node)
      nper2 = ngrid2
      if (full2) nper2 = max(1, ngrid2 - 1)   ! drop duplicate +pi node

      !$omp parallel default(shared) private(i, ibin, jbin, pp, pn, cvb, cvp, inb)
      allocate(pp(ngrid1, ngrid2), pn(ngrid1))
      pp = 0.0_dp;  pn = 0.0_dp

      !$omp do schedule(static)
      do i = tlo, thi
         cvb = cv_b(i)
         cvp = cv_p(i)
         if (wrap1) cvb = wrap_to_range(cv_b(i), gridmin1, TWOPI)
         if (wrap2) cvp = wrap_to_range(cv_p(i), gridmin2, TWOPI)

         ! Full-period lattice: [gmin, gmax) so -pi is kept in bucket 1 and
         ! +pi (folded onto -pi) is not double-counted in the last bucket.
         if (full1) then
            inb = (cvb >= gminb .and. cvb < gmaxb)
         else
            inb = (cv_b(i) > gminb .and. cv_b(i) <= gmaxb)
         end if

         if (inb) then
            ibin = nint((cvb - gridmin1) / dgrid1) + 1
            jbin = nint((cvp - gridmin2) / dgrid2) + 1
            if (full1) ibin = wrap_bin(ibin, nper1)
            if (full2) jbin = wrap_bin(jbin, nper2)
            if (ibin >= 1 .and. ibin <= ngrid1 .and.  &
                jbin >= 1 .and. jbin <= ngrid2) then
               pp(ibin, jbin) = pp(ibin, jbin) + 1.0_dp
               pn(ibin)       = pn(ibin)       + 1.0_dp
            end if
         end if
      end do
      !$omp end do

      !$omp critical
      prob = prob + pp
      norm = norm + pn
      !$omp end critical

      deallocate(pp, pn)
      !$omp end parallel
   end subroutine hist2d_omp

   !===========================================================================
   !  print_2D: build and write the 2D free-energy surface F(s1, s2).
   !
   !  Method matches reweight_MF.f90 with vbias=ct=0 (unit weights):
   !    1. Histogram (s1,s2) into prob(i,j); accumulate per-s1 weight norm(i).
   !       Periodic CVs: -pi (bucket 1) and +pi (last bucket) share one bin.
   !    2. P(i,j) = prob(i,j) / ( norm(i) * dgrid1 * dgrid2 )
   !    3. F(s1,s2) = -kT_ext ln P(i,j)  +  fes1(i)
   !  Then shift so min(F)=0 (REF_F2), and report the highest F still below
   !  MAX_F = -kB*T_ext*ln(MIN_PROB)  (the empty-bin floor of -kT ln P).
   !  Output columns of free_energy_2D.dat:  s1  s2  F(s1,s2)  P
   !  If a CV spans 2*pi, the +pi edge is written as a copy of the -pi bin
   !  so the plotted surface is continuous across the periodic seam.
   !===========================================================================
   subroutine print_2D()
      real(dp), allocatable :: prob(:,:), norm(:), inv_norm(:)
      real(dp), allocatable :: s1grid(:), s2grid(:), fes2d(:,:)
      real(dp), allocatable :: cv_b(:), cv_p(:)   ! bucket CV, PRINT2D CV
      character(len=512) :: dir
      real(dp) :: kt, gminb, gmaxb, p_ij, fe, tt0, tt1
      real(dp) :: max_f, ref_f2, fmax_below, f_shift
      integer  :: ib, u, ios, i, j, jj, md_steps, tlo, thi, nper2, n1_out
      logical  :: have_below, wrap1, wrap2, full1, full2

      write(*,'(A)') ' Computing 2D free energy surface....'
      write(*,'(A,I0,A,I0,A)') '   (bucket CV = ', icv_bucket, &
           ', PRINT2D CV = ', icv2, ')'
      tt0 = omp_get_wtime()
      kt  = KB * t_ext                           ! -kT ln P uses T_ext only
      max_f = -kt * log(MIN_PROB)                ! empty-bin floor of -kT ln P

      wrap1 = (iwrap(icv_bucket) == 1)
      wrap2 = (iwrap(icv2) == 1)
      full1 = wrap1 .and. spans_two_pi(gridmin1, gridmax1, dgrid1)
      full2 = wrap2 .and. spans_two_pi(gridmin2, gridmax2, dgrid2)
      nper2 = ngrid2
      if (full2) nper2 = max(1, ngrid2 - 1)
      n1_out = ngrid1 
      if (full1) n1_out = ngrid1
      if (full1) write(*,'(A)') &
           '   wrapping bucket CV: gridmin(-pi) of bucket 1 and gridmax(+pi)'// &
           ' of the last bucket are the same bin'
      if (full2) write(*,'(A)') &
           '   wrapping PRINT2D CV: -pi and +pi are the same bin'

      allocate(prob(ngrid1, ngrid2), norm(ngrid1))
      prob = 0.0_dp;  norm = 0.0_dp

      ! ---- accumulate counts bucket by bucket (weight = 1; vbias=ct=0) -----
      do ib = 1, nbucket
         dir   = trim(root)//'/'//trim(buckets(ib)%folder)
         gminb = buckets(ib)%gmin(icv_bucket)
         gmaxb = buckets(ib)%gmax(icv_bucket)
         ! COLVAR columns: 1=time, 2=CV1, 3=CV2, ...  => CV k is column k+1
         call read_colvar_two(trim(dir)//'/COLVAR', icv_bucket + 1, icv2 + 1, &
                              cv_b, cv_p, md_steps)
         tlo = buckets(ib)%t_min
         thi = buckets(ib)%t_max
         if (thi < 0)        thi = md_steps      ! t_max<0 -> use all frames
         if (tlo < 1)        tlo = 1
         if (thi > md_steps) thi = md_steps      ! ignore frames past end of file
         call hist2d_omp(cv_b, cv_p, tlo, thi, gminb, gmaxb, prob, norm)
         deallocate(cv_b, cv_p)
      end do
      write(*,'(A)') ' (Info) probability is computed.'

      ! ---- per-s1 normalisation (reweight_MF.f90): 1/(N_s1 * ds1 * ds2) ----
      allocate(inv_norm(ngrid1))
      do i = 1, ngrid1
         if (norm(i) > 0.0_dp) then
            inv_norm(i) = 1.0_dp / (norm(i) * dgrid1 * dgrid2)
         else
            inv_norm(i) = 0.0_dp
         end if
      end do

      ! ---- grid coordinates ------------------------------------------------
      allocate(s1grid(ngrid1), s2grid(ngrid2))
      do i = 1, ngrid1;  s1grid(i) = gridmin1 + real(i - 1, dp) * dgrid1;  end do
      do j = 1, ngrid2;  s2grid(j) = gridmin2 + real(j - 1, dp) * dgrid2;  end do

      ! ---- build F(s1,s2); fes1 is defined on all unique periodic nodes -----
      ! full2: last s2 node is the periodic image of the first — use bin 1.
      allocate(fes2d(n1_out, ngrid2))
      do i = 1, n1_out
         do j = 1, ngrid2
            jj = j
            if (full2) jj = wrap_bin(j, nper2)
            p_ij = prob(i, jj) * inv_norm(i)
            fes2d(i, j) = -kt * log(max(p_ij, MIN_PROB)) + fes1(i)
         end do
      end do

      ! ---- REF_F2 = min(F); also max F strictly below MAX_F ----------------
      ref_f2 = fes2d(1, 1)
      have_below = .false.
      fmax_below = 0.0_dp
      do i = 1, n1_out
         do j = 1, ngrid2
            fe = fes2d(i, j)
            if (fe < ref_f2) ref_f2 = fe
            if (fe < max_f) then
               if (.not. have_below .or. fe > fmax_below) then
                  fmax_below = fe
                  have_below = .true.
               end if
            end if
         end do
      end do

      write(*,'(A,ES14.6,A)') ' (Info) MAX_F = -kB*T_ext*ln(MIN_PROB) = ', &
           max_f, ' kJ/mol'
      write(*,'(A,F18.8,A)') ' (Info) 2D reference REF_F2 = min(F) = ', ref_f2, &
           ' kJ/mol  (subtracted; output min is 0)'
      if (have_below) then
         write(*,'(A,F18.8,A)') &
              ' (Info) max F below MAX_F (after REF_F2 shift) = ', &
              fmax_below - ref_f2, ' kJ/mol'
      else
         write(*,'(A)') ' (Info) WARNING: no grid point has F < MAX_F'
      end if

      ! ---- write shifted surface -------------------------------------------
      open(newunit=u, file='free_energy_2D.dat', status='replace', &
           action='write', iostat=ios)
      if (ios /= 0) call die('cannot write free_energy_2D.dat')
      do i = 1, n1_out
         do j = 1, ngrid2
            jj = j
            if (full2) jj = wrap_bin(j, nper2)
            p_ij    = prob(i, jj) * inv_norm(i)
            f_shift = fes2d(i, j) - ref_f2
            write(u,'(4es16.8)') s1grid(i), s2grid(j), f_shift, p_ij
         end do
         write(u,'(A)') ''                       ! blank line after each s1 block (gnuplot)
      end do
      ! Close the periodic seam along s1 for gnuplot: write +pi as a COPY of
      ! the -pi column (same P and F).  This is plot-only; the unique MF/FES
      ! nodes remain on [-pi, +pi).  Do not integrate an independent bin at +pi.
      if (full1) then
         do j = 1, ngrid2
            jj = j
            if (full2) jj = wrap_bin(j, nper2)
            p_ij    = prob(1, jj) * inv_norm(1)
            f_shift = fes2d(1, j) - ref_f2
            write(u,'(4es16.8)') gridmax1, s2grid(j), f_shift, p_ij
         end do
         write(u,'(A)') ''
      end if
      close(u)

      tt1 = omp_get_wtime()
      write(*,'(A,F0.3,A)') ' (Info) Free energy + P -> free_energy_2D.dat (', &
           tt1 - tt0, ' s)'
      deallocate(prob, norm, inv_norm, s1grid, s2grid, fes2d)
   end subroutine print_2D

   !===========================================================================
   !  die: print an error message and stop with a non-zero exit code.
   !===========================================================================
   subroutine die(msg)
      character(len=*), intent(in) :: msg
      call par_die(msg)
   end subroutine die

end program bucket_reweight_nobias
