!===============================================================================
! bs_mpi.F90 — thin MPI layer for bucket_reweight_nobias (version 2.1).
!
! Built with -DUSE_MPI (mpif90): real MPI calls.  Built without it (gfortran):
! a single "rank" 0 of size 1, so the rest of the program needs no #ifdefs.
!===============================================================================
module bs_mpi
#ifdef USE_MPI
   use mpi_f08
#endif
   implicit none
   private
   public :: par_init, par_finalize, par_rank, par_size, par_abort, par_barrier, &
             par_is_root, par_mode, par_die, par_local_size, &
             par_sum_i8, par_exscan_i8, par_reduce_i4, par_max_i4, par_sum_r8, par_min_r8

   integer, parameter :: dp = selected_real_kind(15, 300)
   integer, parameter :: i8 = selected_int_kind(18)
   integer(i8), parameter :: MAXCHUNK = 2_i8**30   ! elements per MPI call

   interface par_sum_i8
      module procedure par_sum_i8_s, par_sum_i8_a
   end interface par_sum_i8

   integer :: my_rank = 0, n_ranks = 1, n_local = 1

contains

   subroutine par_init()
#ifdef USE_MPI
      integer :: provided
      type(MPI_Comm) :: node
      call MPI_Init_thread(MPI_THREAD_FUNNELED, provided)
      call MPI_Comm_rank(MPI_COMM_WORLD, my_rank)
      call MPI_Comm_size(MPI_COMM_WORLD, n_ranks)
      ! ranks sharing this node's memory (for the default memory budget)
      call MPI_Comm_split_type(MPI_COMM_WORLD, MPI_COMM_TYPE_SHARED, my_rank, &
                               MPI_INFO_NULL, node)
      call MPI_Comm_size(node, n_local)
      call MPI_Comm_free(node)
#endif
   end subroutine par_init

   subroutine par_finalize()
#ifdef USE_MPI
      call MPI_Finalize()
#endif
   end subroutine par_finalize

   integer function par_rank()
      par_rank = my_rank
   end function par_rank

   integer function par_size()
      par_size = n_ranks
   end function par_size

   ! number of ranks on this node (1 without MPI)
   integer function par_local_size()
      par_local_size = n_local
   end function par_local_size

   logical function par_is_root()
      par_is_root = (my_rank == 0)
   end function par_is_root

   ! 'MPI' or 'serial' (for the input summary)
   function par_mode() result(s)
      character(len=:), allocatable :: s
#ifdef USE_MPI
      s = 'MPI'
#else
      s = 'serial (no MPI)'
#endif
   end function par_mode

   subroutine par_barrier()
#ifdef USE_MPI
      call MPI_Barrier(MPI_COMM_WORLD)
#endif
   end subroutine par_barrier

   ! Stop every rank (called by die()).
   subroutine par_abort(code)
      integer, intent(in) :: code
#ifdef USE_MPI
      if (n_ranks > 1) call MPI_Abort(MPI_COMM_WORLD, code)
#endif
      error stop code
   end subroutine par_abort

   ! Error message (with the rank when running on several) and stop every rank.
   subroutine par_die(msg)
      character(len=*), intent(in) :: msg
      if (n_ranks > 1) then
         write(0,'(A,I0,A)') '!!ERROR (rank ', my_rank, '): '//trim(msg)
      else
         write(0,'(A)') '!!ERROR: '//trim(msg)
      end if
      call par_abort(1)
   end subroutine par_die

   ! ---- collectives -----------------------------------------------------------
   subroutine par_sum_i8_s(x)          ! x = sum over ranks (all ranks get it)
      integer(i8), intent(inout) :: x
#ifdef USE_MPI
      integer(i8) :: y
      y = x
      call MPI_Allreduce(y, x, 1, MPI_INTEGER8, MPI_SUM, MPI_COMM_WORLD)
#endif
   end subroutine par_sum_i8_s

   subroutine par_sum_i8_a(x)          ! element-wise sum over ranks
      integer(i8), intent(inout), contiguous :: x(:)
#ifdef USE_MPI
      integer(i8), allocatable :: y(:)
      integer(i8) :: i0, i1, n
      n = size(x, kind=i8)
      allocate(y(n));  y = x
      i0 = 1
      do while (i0 <= n)
         i1 = min(n, i0 + MAXCHUNK - 1)
         call MPI_Allreduce(y(i0:i1), x(i0:i1), int(i1 - i0 + 1), MPI_INTEGER8, &
                            MPI_SUM, MPI_COMM_WORLD)
         i0 = i1 + 1
      end do
#endif
   end subroutine par_sum_i8_a

   subroutine par_sum_r8(x)            ! element-wise sum over ranks (real64)
      real(dp), intent(inout), contiguous :: x(:)
#ifdef USE_MPI
      real(dp), allocatable :: y(:)
      allocate(y(size(x)));  y = x
      call MPI_Allreduce(y, x, size(x), MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD)
#endif
   end subroutine par_sum_r8

   subroutine par_min_r8(x)            ! x = min over ranks (real64)
      real(dp), intent(inout) :: x
#ifdef USE_MPI
      real(dp) :: y
      y = x
      call MPI_Allreduce(y, x, 1, MPI_DOUBLE_PRECISION, MPI_MIN, MPI_COMM_WORLD)
#endif
   end subroutine par_min_r8

   subroutine par_max_i4(x)            ! x = max over ranks
      integer, intent(inout) :: x
#ifdef USE_MPI
      integer :: y
      y = x
      call MPI_Allreduce(y, x, 1, MPI_INTEGER, MPI_MAX, MPI_COMM_WORLD)
#endif
   end subroutine par_max_i4

   ! exclusive prefix sum: rank r gets the sum of x over ranks 0..r-1 (0 on rank 0)
   subroutine par_exscan_i8(x, pre)
      integer(i8), intent(in)  :: x
      integer(i8), intent(out) :: pre
      pre = 0
#ifdef USE_MPI
      call MPI_Exscan(x, pre, 1, MPI_INTEGER8, MPI_SUM, MPI_COMM_WORLD)
      if (my_rank == 0) pre = 0
#endif
   end subroutine par_exscan_i8

   ! recv(1:n) on rank root = sum over ranks of send(1:n); recv untouched elsewhere.
   ! Without MPI: recv = send.
   subroutine par_reduce_i4(send, recv, n, root)
      integer(i8), intent(in)    :: n
      integer,     intent(in)    :: send(n), root
      integer,     intent(inout) :: recv(*)
#ifdef USE_MPI
      integer(i8) :: i0, i1
      integer :: dum(1)
      i0 = 1
      do while (i0 <= n)
         i1 = min(n, i0 + MAXCHUNK - 1)
         if (my_rank == root) then
            call MPI_Reduce(send(i0:i1), recv(i0:i1), int(i1 - i0 + 1), MPI_INTEGER, &
                            MPI_SUM, root, MPI_COMM_WORLD)
         else
            call MPI_Reduce(send(i0:i1), dum, int(i1 - i0 + 1), MPI_INTEGER, &
                            MPI_SUM, root, MPI_COMM_WORLD)
         end if
         i0 = i1 + 1
      end do
#else
      recv(1:n) = send(1:n)
#endif
   end subroutine par_reduce_i4

end module bs_mpi
