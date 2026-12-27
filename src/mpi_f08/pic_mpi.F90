#ifndef USE_SERIAL
module pic_mpi_f08
   !! Modern MPI wrapper module using mpi_f08 interface
   !!
   !! This module provides a high-level object-oriented interface to MPI
   !! using the modern mpi_f08 bindings. It wraps MPI communicators and
   !! requests into derived types with type-bound procedures.
   use pic_types, only: int32, int64, sp, dp
   use mpi_f08, only: MPI_Comm, MPI_Status, MPI_Request, MPI_COMM_NULL, MPI_COMM_WORLD, &
                      MPI_COMM_TYPE_SHARED, MPI_INFO_NULL, MPI_UNDEFINED, &
                      MPI_INTEGER, MPI_INTEGER8, MPI_STATUS_IGNORE, MPI_REQUEST_NULL, MPI_Comm_rank, &
                      MPI_Comm_size, MPI_Comm_dup, MPI_Barrier, &
                      MPI_Comm_split_type, MPI_Comm_split, MPI_Send, MPI_Recv, &
                      MPI_Isend, MPI_Irecv, MPI_Wait, MPI_Waitall, MPI_Test, &
                      MPI_Probe, MPI_Get_count, MPI_Iprobe, MPI_Comm_free, &
                      MPI_Abort, MPI_Allgather, MPI_Get_processor_name, &
                      MPI_Bcast, MPI_Init, MPI_Init_thread, MPI_Query_thread, MPI_Finalize, &
                      MPI_THREAD_SINGLE, MPI_THREAD_FUNNELED, MPI_THREAD_SERIALIZED, MPI_THREAD_MULTIPLE, &
                      MPI_ANY_SOURCE, MPI_ANY_TAG, &
                      MPI_MAX_PROCESSOR_NAME, MPI_LOGICAL, &
                      operator(==), operator(/=), MPI_DOUBLE_PRECISION, MPI_REAL, &
                      MPI_Win, MPI_Op, MPI_WIN_NULL, MPI_Win_create, MPI_Win_create_dynamic, &
                      MPI_Win_free, MPI_Win_fence, MPI_Win_lock, MPI_Win_unlock, &
                      MPI_Win_lock_all, MPI_Win_unlock_all, MPI_Win_flush, MPI_Win_flush_all, &
                      MPI_Rget, MPI_Rput, MPI_Win_allocate, &
                      MPI_Get, MPI_Put, MPI_Accumulate, MPI_Fetch_and_op, &
                      MPI_Allreduce, MPI_ADDRESS_KIND, MPI_LOCK_SHARED, MPI_SUM, MPI_MIN, MPI_MAX, MPI_IN_PLACE
   ! vapaa has no shared-memory windows; see PIC_VAPAA in CMakeLists.txt
#ifndef PIC_VAPAA
   use mpi_f08, only: MPI_Win_allocate_shared, MPI_Win_shared_query, MPI_Win_sync
   ! nor the datatype constructors the patch operations need
   use mpi_f08, only: MPI_Datatype, MPI_Type_create_hvector, MPI_Type_create_hindexed_block, &
                      MPI_Type_commit, MPI_Type_free
#endif
   implicit none
   private

   public :: comm_t, comm_world, comm_null, comm_from_handle
   public :: send, recv, isend, irecv
   public :: comm_isend_real_dp_array_n, comm_irecv_real_dp_array_n  ! Direct export for host_data blocks (nvhpc bug workaround)
   public :: comm_isend_real_sp_array_n, comm_irecv_real_sp_array_n  ! Single precision equivalents
   public :: comm_recv_real_dp_array_n, comm_recv_real_sp_array_n    ! Fixed-size blocking recv variants
   public :: comm_recv_integer_array_n, comm_recv_integer64_array_n
   ! 2D fixed-count variants — send/recv contiguous (m, n) arrays without
   ! the dim-prefix protocol used by the 2D allocatable overloads.
   public :: comm_send_real_dp_array_2d_n, comm_recv_real_dp_array_2d_n
   public :: comm_isend_real_dp_array_2d_n
   public :: comm_send_integer_array_2d_n, comm_recv_integer_array_2d_n
   public :: request_t, wait, waitall, test
   public :: iprobe, probe, abort_comm, allgather, get_processor_name, bcast
   public :: pic_mpi_init, pic_mpi_finalize, pic_mpi_query_thread_level
   public :: win_t, win_create, win_create_dynamic, win_allocate
#ifndef PIC_VAPAA
   public :: win_allocate_shared
#endif
   public :: allreduce

   ! Export MPI types and constants needed by applications
   public :: MPI_Status, MPI_ANY_SOURCE, MPI_ANY_TAG, MPI_MAX_PROCESSOR_NAME, MPI_Request
   public :: MPI_THREAD_SINGLE, MPI_THREAD_FUNNELED, MPI_THREAD_SERIALIZED, MPI_THREAD_MULTIPLE
   public :: MPI_SUM, MPI_MIN, MPI_MAX

   integer(int64), parameter :: max_chunk = 2_int64**24
      !! Most elements given to one MPI call by the routines with int64 counts
   integer(int64), parameter :: dp_bytes = storage_size(1.0_dp)/8
      !! Size of a double precision number in bytes

   type :: request_t
   !! Wraps MPI_Request to provide object-oriented interface for
   !! non-blocking communication operations (isend, irecv)
      private
      type(MPI_Request) :: m_request = MPI_REQUEST_NULL !! Internal MPI request handle
      logical :: is_valid = .false. !! Validity flag
   contains
      procedure :: is_null => request_is_null !! Check if request is null
      procedure :: get => request_get !! Get underlying MPI_Request
      procedure :: free => request_free !! Free the request
   end type request_t

   type :: win_t
      !! MPI-3 Window type for one-sided communication (RMA)
      !!
      !! Wraps MPI_Win to provide object-oriented interface for
      !! Remote Memory Access (RMA) operations needed for DDI
      private
      type(MPI_Win) :: m_win = MPI_WIN_NULL
      logical :: is_valid = .false.
      logical :: is_shared = .false. !! Shared window: lock_all held from allocation to finalize
   contains
      procedure :: is_null => win_is_null
      procedure :: get_handle => win_get_handle
      procedure :: fence => win_fence
      procedure :: lock => win_lock
      procedure :: unlock => win_unlock
      procedure :: lock_all => win_lock_all
      procedure :: unlock_all => win_unlock_all
      procedure :: flush => win_flush
      procedure :: flush_all => win_flush_all
#ifndef PIC_VAPAA
      procedure :: sync => win_sync
#endif
      ! Double precision (dp) RMA operations
      procedure :: get_dp => win_get_dp
      procedure :: put_dp => win_put_dp
      procedure :: rget_dp => win_rget_dp
      procedure :: rput_dp => win_rput_dp
      procedure :: accumulate_dp => win_accumulate_dp
      ! Single precision (sp) RMA operations
      procedure :: get_sp => win_get_sp
      procedure :: put_sp => win_put_sp
      procedure :: rget_sp => win_rget_sp
      procedure :: rput_sp => win_rput_sp
      procedure :: accumulate_sp => win_accumulate_sp
      ! Integer32 RMA operations
      procedure :: get_i32 => win_get_i32
      procedure :: put_i32 => win_put_i32
      procedure :: rget_i32 => win_rget_i32
      procedure :: rput_i32 => win_rput_i32
      procedure :: accumulate_i32 => win_accumulate_i32
      ! Integer64 RMA operations
      procedure :: get_i64 => win_get_i64
      procedure :: put_i64 => win_put_i64
      procedure :: rget_i64 => win_rget_i64
      procedure :: rput_i64 => win_rput_i64
      procedure :: accumulate_i64 => win_accumulate_i64
      procedure :: fetch_and_add_i64 => win_fetch_and_add_i64
#ifndef PIC_VAPAA
      ! Patches of a matrix, and single scattered elements
      procedure :: get_dp_patch => win_get_dp_patch
      procedure :: put_dp_patch => win_put_dp_patch
      procedure :: accumulate_dp_patch => win_accumulate_dp_patch
      procedure :: accumulate_dp_indexed => win_accumulate_dp_indexed
#endif
      procedure :: finalize => win_finalize
   end type win_t

   ! Targets for the zero-size case of window allocation: a pointer cannot be
   ! associated with nothing, and the address MPI hands back for 0 bytes is not
   ! one to build an array on.
   real(dp), target, save :: empty_dp(0)
   integer(int64), target, save :: empty_i64(0)
#ifndef PIC_VAPAA
   real(sp), target, save :: empty_sp(0)
   integer(int32), target, save :: empty_i32(0)
#endif

   type :: comm_t
      !! MPI communicator wrapper type
      !!
      !! Provides object-oriented interface to MPI communicators with
      !! type-bound procedures for common operations. Automatically caches
      !! rank and size information for efficient access.
      private
      type(MPI_Comm) :: m_comm = MPI_COMM_NULL !! Internal MPI communicator
      integer(int32) :: m_rank = -1 !! Cached rank in this communicator
      integer(int32) :: m_size = -1 !! Cached size of this communicator
      logical :: is_valid = .false. !! Validity flag
   contains
      procedure :: rank => comm_rank !! Get rank in communicator
      procedure :: size => m_size_func !! Get size of communicator
      procedure :: leader => comm_leader !! Check if this rank is leader (rank 0)
      procedure :: is_null => comm_is_null !! Check if communicator is null
      procedure :: get => comm_get !! Get underlying MPI_Comm
      procedure :: fortran_handle => comm_fortran_handle !! Plain integer handle, for a handle-based API

      procedure :: barrier => comm_barrier !! Synchronization barrier

      procedure :: split => comm_split_shared !! Split into shared memory communicators
      procedure :: split_by => comm_split_by_color !! Split communicator by color
      procedure :: discard_leader => comm_discard_leader !! Create communicator without leader
      procedure :: discard_to => comm_discard_to !! Create communicator with first N ranks
      procedure :: duplicate => comm_duplicate !! Duplicate communicator

      procedure :: finalize => comm_finalize !! Free communicator resources
   end type comm_t

   interface comm_world
      module procedure create_world_comm
   end interface

   interface comm_null
      module procedure create_null_comm
   end interface

   interface comm_from_handle
      module procedure create_comm_from_handle
   end interface

   interface send
      module procedure :: comm_send_integer
      module procedure :: comm_send_integer_array
      module procedure :: comm_send_integer64
      module procedure :: comm_send_integer64_array
      module procedure :: comm_send_real_dp
      module procedure :: comm_send_real_dp_array
      module procedure :: comm_send_real_dp_array_2d
      module procedure :: comm_send_real_dp_array_2d_n
      module procedure :: comm_send_integer_array_2d_n
      module procedure :: comm_send_real_sp
      module procedure :: comm_send_real_sp_array
      module procedure :: comm_send_real_sp_array_2d
      module procedure :: comm_send_logical
   end interface send

   interface recv
      module procedure :: comm_recv_integer
      module procedure :: comm_recv_integer_array
      module procedure :: comm_recv_integer64
      module procedure :: comm_recv_integer64_array
      module procedure :: comm_recv_real_dp
      module procedure :: comm_recv_real_dp_array
      module procedure :: comm_recv_real_dp_array_2d
      module procedure :: comm_recv_real_sp
      module procedure :: comm_recv_real_sp_array
      module procedure :: comm_recv_real_sp_array_2d
      module procedure :: comm_recv_logical
      ! Fixed-size receive variants (count is positional, no probe-then-allocate).
      ! Use these when receiving into a pre-allocated buffer.
      module procedure :: comm_recv_integer_array_n
      module procedure :: comm_recv_integer64_array_n
      module procedure :: comm_recv_real_dp_array_n
      module procedure :: comm_recv_real_sp_array_n
      module procedure :: comm_recv_real_dp_array_2d_n
      module procedure :: comm_recv_integer_array_2d_n
   end interface recv

   interface iprobe
      module procedure :: comm_iprobe
   end interface iprobe

   interface probe
      module procedure :: comm_probe
   end interface probe

   interface allgather
      module procedure :: comm_allgather_integer
   end interface allgather

   interface bcast
      module procedure :: comm_bcast_integer
      module procedure :: comm_bcast_integer64
      module procedure :: comm_bcast_real_dp
      module procedure :: comm_bcast_real_dp_array
      module procedure :: comm_bcast_real_sp
      module procedure :: comm_bcast_real_sp_array
      module procedure :: comm_bcast_integer_array
      module procedure :: comm_bcast_integer64_array
      module procedure :: comm_bcast_logical
      module procedure :: comm_bcast_real_dp_array_large
      module procedure :: comm_bcast_integer64_array_large
   end interface bcast

   interface isend
      module procedure :: comm_isend_integer
      module procedure :: comm_isend_integer_array
      module procedure :: comm_isend_integer64
      module procedure :: comm_isend_integer64_array
      module procedure :: comm_isend_real_dp
      module procedure :: comm_isend_real_dp_array
      module procedure :: comm_isend_real_dp_array_2d
      module procedure :: comm_isend_real_dp_array_2d_n
      module procedure :: comm_isend_real_sp
      module procedure :: comm_isend_real_sp_array
      module procedure :: comm_isend_real_sp_array_2d
      module procedure :: comm_isend_logical
   end interface isend

   interface irecv
      module procedure :: comm_irecv_integer
      module procedure :: comm_irecv_integer_array
      module procedure :: comm_irecv_integer64
      module procedure :: comm_irecv_integer64_array
      module procedure :: comm_irecv_real_dp
      module procedure :: comm_irecv_real_dp_array
      module procedure :: comm_irecv_real_dp_array_2d
      module procedure :: comm_irecv_real_sp
      module procedure :: comm_irecv_real_sp_array
      module procedure :: comm_irecv_real_sp_array_2d
      module procedure :: comm_irecv_logical
   end interface irecv

   interface wait
      module procedure :: request_wait
   end interface wait

   interface waitall
      module procedure :: request_waitall
   end interface waitall

   interface test
      module procedure :: request_test
   end interface test

   interface win_create
      module procedure create_win_dp_array
   end interface win_create

   interface win_create_dynamic
      module procedure create_win_dynamic
   end interface win_create_dynamic

   interface win_allocate
      module procedure create_win_allocate_dp_1d
      module procedure create_win_allocate_dp_2d
      module procedure create_win_allocate_sp_1d
      module procedure create_win_allocate_i32_1d
      module procedure create_win_allocate_i64_1d
      module procedure create_win_allocate_dp_1d_large
      module procedure create_win_allocate_i64_1d_large
   end interface win_allocate

#ifndef PIC_VAPAA
   interface win_allocate_shared
      module procedure create_win_allocate_shared_dp_1d
      module procedure create_win_allocate_shared_dp_2d
      module procedure create_win_allocate_shared_sp_1d
      module procedure create_win_allocate_shared_i32_1d
      module procedure create_win_allocate_shared_i64_1d
   end interface win_allocate_shared
#endif

   interface allreduce
      module procedure :: allreduce_dp
      module procedure :: allreduce_dp_array
      module procedure :: allreduce_sp
      module procedure :: allreduce_sp_array
      module procedure :: allreduce_i32
      module procedure :: allreduce_i32_array
      module procedure :: allreduce_dp_to
      module procedure :: allreduce_dp_array_to
      module procedure :: allreduce_sp_to
      module procedure :: allreduce_sp_array_to
      module procedure :: allreduce_i64
      module procedure :: allreduce_i64_array
      module procedure :: allreduce_dp_array_large
      module procedure :: allreduce_i64_array_large
   end interface allreduce

contains

   function create_comm_from_mpi(mpi_comm_in) result(comm)
   !! Internal helper function that wraps an MPI_Comm into a comm_t object
   !! and caches rank and size information
      type(MPI_Comm), intent(in) :: mpi_comm_in
      type(comm_t) :: comm
      integer(int32) :: ierr

      comm%m_comm = mpi_comm_in
      if (mpi_comm_in /= MPI_COMM_NULL) then
         call MPI_Comm_rank(comm%m_comm, comm%m_rank, ierr)
         call MPI_Comm_size(comm%m_comm, comm%m_size, ierr)
         comm%is_valid = .true.
      else
         comm%is_valid = .false.
      end if

   end function create_comm_from_mpi

   function create_world_comm() result(comm)
   !! Creates a new communicator that duplicates MPI_COMM_WORLD.
   !! This is the standard way to obtain a communicator for application use.
      type(comm_t) :: comm
      type(MPI_Comm) :: dup_comm
      integer(int32) :: ierr

      call MPI_Comm_dup(MPI_COMM_WORLD, dup_comm, ierr)
      comm = create_comm_from_mpi(dup_comm)

   end function create_world_comm

   function create_comm_from_handle(fhandle) result(comm)
   !! Builds an OWNED comm_t from a caller's Fortran MPI communicator handle.
   !!
   !! `fhandle` is the plain integer a caller holds for a communicator: the
   !! result of MPI_Comm_c2f, or a communicator from the older `mpi` module.
   !! Under mpi_f08 it is the MPI_VAL component of MPI_Comm. It is a default
   !! integer because that is what the MPI standard makes a Fortran handle;
   !! pinning it to a specific kind would break a build whose MPI uses a
   !! different default integer width.
   !!
   !! The communicator is DUPLICATED rather than wrapped. That is what makes
   !! the result owned: pic-mpi's messages on it cannot be confused with the
   !! caller's, and `finalize` frees only this copy, leaving the caller's
   !! communicator untouched. Wrapping the handle directly would have
   !! `finalize` free a communicator pic-mpi does not own.
   !!
   !! COLLECTIVE over the communicator `fhandle` names, because MPI_Comm_dup
   !! is: every rank in that communicator must call this, together.
   !!
   !! A handle naming MPI_COMM_NULL returns an invalid comm_t and makes no
   !! MPI call.
      integer, intent(in) :: fhandle
      type(comm_t) :: comm
      type(MPI_Comm) :: given, dup_comm
      integer(int32) :: ierr

      given%MPI_VAL = fhandle

      if (given == MPI_COMM_NULL) then
         comm = create_null_comm()
         return
      end if

      call MPI_Comm_dup(given, dup_comm, ierr)
      comm = create_comm_from_mpi(dup_comm)

   end function create_comm_from_handle

   function create_null_comm() result(comm)
   !! Creates an invalid/null communicator object that can be used
   !! for initialization or to represent absence of a communicator.
      type(comm_t) :: comm

      ! Explicitly initialize to null/invalid state
      comm%m_comm = MPI_COMM_NULL
      comm%m_rank = -1
      comm%m_size = -1
      comm%is_valid = .false.
   end function create_null_comm

   pure function comm_rank(this) result(rank)
   !!
   !! Returns the 0-indexed rank of the calling process
      class(comm_t), intent(in) :: this
      integer :: rank
      rank = this%m_rank
   end function comm_rank

   pure function m_size_func(this) result(size)
   !! Returns the number of processes in the communicator
      class(comm_t), intent(in) :: this
      integer :: size
      size = this%m_size
   end function m_size_func

   pure function comm_leader(this) result(is_leader)
   !! Returns true if the calling process has rank 0
      class(comm_t), intent(in) :: this
      logical :: is_leader
      is_leader = (this%m_rank == 0)
   end function comm_leader

   pure function comm_is_null(this) result(is_null)
      class(comm_t), intent(in) :: this
      logical :: is_null
      is_null = .not. this%is_valid
   end function comm_is_null

   function comm_get(this) result(mpi_comm_out)
      class(comm_t), intent(in) :: this
      type(MPI_Comm) :: mpi_comm_out

      if (.not. this%is_valid) then
         error stop "Cannot get MPI_Comm from null Comm"
      end if
      mpi_comm_out = this%m_comm
   end function comm_get

   function comm_fortran_handle(this) result(fh)
   !! The plain default-integer handle this communicator is known by --
   !! what `comm_from_handle` takes back, and what a handle-based API (one
   !! that is not itself written against pic-mpi, such as MPI_Comm_c2f's C
   !! callers) expects. Under mpi_f08 this is MPI_Comm's MPI_VAL component;
   !! the MPI standard guarantees it is the same integer the legacy `mpi`
   !! module would hand back for the same communicator, so a caller on
   !! either backend gets a value usable the same way.
      class(comm_t), intent(in) :: this
      integer :: fh
      if (.not. this%is_valid) then
         error stop "Cannot get a Fortran handle from a null Comm"
      end if
      fh = this%m_comm%MPI_VAL
   end function comm_fortran_handle

   subroutine comm_barrier(this)
   !! Blocks until all processes in the communicator have called barrier
      class(comm_t), intent(in) :: this
      integer(int32) :: ierr
      call MPI_Barrier(this%m_comm, ierr)
   end subroutine comm_barrier

   function comm_split_shared(this) result(new_comm)
   !! Creates a new communicator containing only processes that share
   !! memory with each other (typically processes on the same node)
      class(comm_t), intent(in) :: this
      type(comm_t) :: new_comm
      type(MPI_Comm) :: mpi_comm_new
      integer(int32) :: ierr

      if (.not. this%is_valid) then
         new_comm = comm_null()
         return
      end if

      call MPI_Comm_split_type(this%get(), MPI_COMM_TYPE_SHARED, 0, MPI_INFO_NULL, mpi_comm_new, ierr)
      new_comm = create_comm_from_mpi(mpi_comm_new)
   end function comm_split_shared

   function comm_split_by_color(this, color, key) result(new_comm)
   !! Partitions the communicator into disjoint subgroups based on color.
   !! Processes with the same color end up in the same new communicator.
   !! Ranks there are ordered by `key`, 0 when absent, then by rank in this one.
      class(comm_t), intent(in) :: this
      integer, intent(in) :: color
      integer, intent(in), optional :: key
      type(comm_t) :: new_comm
      type(MPI_Comm) :: mpi_comm_new
      integer(int32) :: ierr, key_used

      if (.not. this%is_valid) then
         new_comm = comm_null()
         return
      end if

      key_used = 0
      if (present(key)) key_used = key

      call MPI_Comm_split(this%m_comm, color, key_used, mpi_comm_new, ierr)
      new_comm = create_comm_from_mpi(mpi_comm_new)
   end function comm_split_by_color

   function comm_discard_leader(this) result(new_comm)
      class(comm_t), intent(in) :: this
      type(comm_t) :: new_comm
      integer :: color

      if (.not. this%is_valid) then
         new_comm = comm_null()
         return
      end if

      if (this%rank() == 0) then
         color = MPI_UNDEFINED
      else
         color = 0
      end if
      new_comm = this%split_by(color)
   end function comm_discard_leader

   function comm_discard_to(this, num_ranks) result(new_comm)
      class(comm_t), intent(in) :: this
      integer, intent(in) :: num_ranks
      type(comm_t) :: new_comm
      integer :: color

      if (.not. this%is_valid) then
         new_comm = comm_null()
         return
      end if

      if (this%rank() < num_ranks) then
         color = 0
      else
         color = MPI_UNDEFINED
      end if
      new_comm = this%split_by(color)
   end function comm_discard_to

   function comm_duplicate(this) result(new_comm)
      class(comm_t), intent(in) :: this
      type(comm_t) :: new_comm
      type(MPI_Comm) :: mpi_comm_new
      integer(int32) :: ierr

      if (.not. this%is_valid) then
         new_comm = comm_null()
         return
      end if

      call MPI_Comm_dup(this%m_comm, mpi_comm_new, ierr)
      new_comm = create_comm_from_mpi(mpi_comm_new)
   end function comm_duplicate

   subroutine comm_send_integer(comm, data, dest, tag)
   !! Blocking send of an integer to specified destination
      type(comm_t), intent(in) :: comm
      integer(int32), intent(in) :: data
      integer(int32), intent(in) :: dest
      integer(int32), intent(in) :: tag
      integer(int32) :: ierr

      call MPI_Send(data, 1, MPI_INTEGER, dest, tag, comm%m_comm, ierr)
   end subroutine comm_send_integer

   subroutine comm_send_integer_array(comm, data, dest, tag)
   !! Blocking send of an integer array to specified destination
      type(comm_t), intent(in) :: comm
      integer(int32), intent(in) :: data(:)
      integer(int32), intent(in) :: dest
      integer(int32), intent(in) :: tag
      integer(int32) :: ierr

      call MPI_Send(data, size(data), MPI_INTEGER, dest, tag, comm%m_comm, ierr)
   end subroutine comm_send_integer_array

   subroutine comm_send_integer64(comm, data, dest, tag)
   !! Blocking send of an integer64 to specified destination
      type(comm_t), intent(in) :: comm
      integer(int64), intent(in) :: data
      integer(int32), intent(in) :: dest
      integer(int32), intent(in) :: tag
      integer(int32) :: ierr

      call MPI_Send(data, 1, MPI_INTEGER8, dest, tag, comm%m_comm, ierr)
   end subroutine comm_send_integer64

   subroutine comm_send_integer64_array(comm, data, dest, tag)
   !! Blocking send of an integer64 array to specified destination
      type(comm_t), intent(in) :: comm
      integer(int64), intent(in) :: data(:)
      integer(int32), intent(in) :: dest
      integer(int32), intent(in) :: tag
      integer(int32) :: ierr

      call MPI_Send(data, size(data), MPI_INTEGER8, dest, tag, comm%m_comm, ierr)
   end subroutine comm_send_integer64_array

   subroutine comm_send_real_dp(comm, data, dest, tag)
      !! Blocking send of a single double precision real to specified destination
      type(comm_t), intent(in) :: comm
      real(dp), intent(in) :: data
      integer(int32), intent(in) :: dest
      integer(int32), intent(in) :: tag
      integer(int32) :: ierr

      call MPI_Send(data, 1, MPI_DOUBLE_PRECISION, dest, tag, comm%m_comm, ierr)
   end subroutine comm_send_real_dp

   subroutine comm_send_real_dp_array(comm, data, dest, tag)
      !! Blocking send of a double precision real array to specified destination
      type(comm_t), intent(in) :: comm
      real(dp), intent(in) :: data(:)
      integer(int32), intent(in) :: dest
      integer(int32), intent(in) :: tag
      integer(int32) :: ierr

      call MPI_Send(data, size(data), MPI_DOUBLE_PRECISION, dest, tag, comm%m_comm, ierr)
   end subroutine comm_send_real_dp_array

   subroutine comm_send_real_dp_array_2d(comm, data, dest, tag)
   !! Blocking send of a 2D double precision real array to specified destination
      type(comm_t), intent(in) :: comm
      real(dp), intent(in) :: data(:, :)
      integer(int32), intent(in) :: dest
      integer(int32), intent(in) :: tag
      integer(int32) :: ierr, dim1, dim2

      ! Send dimensions first
      dim1 = size(data, 1)
      dim2 = size(data, 2)
      call MPI_Send(dim1, 1, MPI_INTEGER, dest, tag, comm%m_comm, ierr)
      call MPI_Send(dim2, 1, MPI_INTEGER, dest, tag, comm%m_comm, ierr)

      ! Send data
      call MPI_Send(data, size(data), MPI_DOUBLE_PRECISION, dest, tag, comm%m_comm, ierr)
   end subroutine comm_send_real_dp_array_2d

   subroutine comm_send_real_dp_array_2d_n(comm, data, count, dest, tag)
      !! Blocking send of a contiguous 2D double-precision array using
      !! an explicit count.  Unlike `comm_send_real_dp_array_2d`, this
      !! variant does NOT prefix the message with the dimensions —
      !! caller and receiver agree on the shape via the protocol.  The
      !! receiver uses `comm_recv_real_dp_array_2d_n` (or any of the
      !! `_array_n` overloads) with the same `count`.
      type(comm_t), intent(in) :: comm
      real(dp), intent(in) :: data(:, :)
      integer(int32), intent(in) :: count
      integer(int32), intent(in) :: dest
      integer(int32), intent(in) :: tag
      integer(int32) :: ierr

      call MPI_Send(data, count, MPI_DOUBLE_PRECISION, dest, tag, &
                    comm%m_comm, ierr)
   end subroutine comm_send_real_dp_array_2d_n

   subroutine comm_send_integer_array_2d_n(comm, data, count, dest, tag)
      !! Blocking send of a contiguous 2D int32 array using an explicit
      !! count, no dim-prefix.  Pairs with `comm_recv_integer_array_2d_n`.
      type(comm_t), intent(in) :: comm
      integer(int32), intent(in) :: data(:, :)
      integer(int32), intent(in) :: count
      integer(int32), intent(in) :: dest
      integer(int32), intent(in) :: tag
      integer(int32) :: ierr

      call MPI_Send(data, count, MPI_INTEGER, dest, tag, &
                    comm%m_comm, ierr)
   end subroutine comm_send_integer_array_2d_n

   subroutine comm_send_real_sp(comm, data, dest, tag)
      !! Blocking send of a single single-precision real to specified destination
      type(comm_t), intent(in) :: comm
      real(sp), intent(in) :: data
      integer(int32), intent(in) :: dest
      integer(int32), intent(in) :: tag
      integer(int32) :: ierr

      call MPI_Send(data, 1, MPI_REAL, dest, tag, comm%m_comm, ierr)
   end subroutine comm_send_real_sp

   subroutine comm_send_real_sp_array(comm, data, dest, tag)
      !! Blocking send of a single-precision real array to specified destination
      type(comm_t), intent(in) :: comm
      real(sp), intent(in) :: data(:)
      integer(int32), intent(in) :: dest
      integer(int32), intent(in) :: tag
      integer(int32) :: ierr

      call MPI_Send(data, size(data), MPI_REAL, dest, tag, comm%m_comm, ierr)
   end subroutine comm_send_real_sp_array

   subroutine comm_send_real_sp_array_2d(comm, data, dest, tag)
   !! Blocking send of a 2D single-precision real array to specified destination
      type(comm_t), intent(in) :: comm
      real(sp), intent(in) :: data(:, :)
      integer(int32), intent(in) :: dest
      integer(int32), intent(in) :: tag
      integer(int32) :: ierr, dim1, dim2

      ! Send dimensions first
      dim1 = size(data, 1)
      dim2 = size(data, 2)
      call MPI_Send(dim1, 1, MPI_INTEGER, dest, tag, comm%m_comm, ierr)
      call MPI_Send(dim2, 1, MPI_INTEGER, dest, tag, comm%m_comm, ierr)

      ! Send data
      call MPI_Send(data, size(data), MPI_REAL, dest, tag, comm%m_comm, ierr)
   end subroutine comm_send_real_sp_array_2d

   subroutine comm_send_logical(comm, data, dest, tag)
   !! Blocking send of a logical value to specified destination
      type(comm_t), intent(in) :: comm
      logical, intent(in) :: data
      integer(int32), intent(in) :: dest
      integer(int32), intent(in) :: tag
      integer(int32) :: ierr

      call MPI_Send(data, 1, MPI_LOGICAL, dest, tag, comm%m_comm, ierr)
   end subroutine comm_send_logical

   subroutine comm_recv_integer(comm, data, source, tag, status)
   !! Blocking receive of an integer from specified source.
   !! Use MPI_ANY_SOURCE or MPI_ANY_TAG for wildcards.
      type(comm_t), intent(in) :: comm
      integer(int32), intent(out) :: data
      integer(int32), intent(in) :: source
      integer(int32), intent(in) :: tag
      integer(int32) :: ierr
      type(MPI_Status), intent(out), optional :: status

      if (present(status)) then
         call MPI_Recv(data, 1, MPI_INTEGER, source, tag, comm%m_comm, status, ierr)
      else
         call MPI_Recv(data, 1, MPI_INTEGER, source, tag, comm%m_comm, MPI_STATUS_IGNORE, ierr)
      end if
   end subroutine comm_recv_integer

   subroutine comm_recv_integer_array(comm, data, source, tag, status)
   !! Blocking receive of an integer array from specified source.
      type(comm_t), intent(in) :: comm
      integer(int32), allocatable, intent(out) :: data(:)
      integer(int32), intent(in) :: source
      integer(int32), intent(in) :: tag
      type(MPI_Status), intent(out) :: status
      integer(int32) :: count
      integer(int32) :: ierr

      ! First probe to get message size
      call MPI_Probe(source, tag, comm%m_comm, status, ierr)
      call MPI_Get_count(status, MPI_INTEGER, count, ierr)

      ! Allocate and receive
      allocate (data(count))
      call MPI_Recv(data, count, MPI_INTEGER, source, tag, comm%m_comm, MPI_STATUS_IGNORE, ierr)
   end subroutine comm_recv_integer_array

   subroutine comm_recv_integer64(comm, data, source, tag, status)
   !! Blocking receive of an integer64 from specified source.
   !! Use MPI_ANY_SOURCE or MPI_ANY_TAG for wildcards.
      type(comm_t), intent(in) :: comm
      integer(int64), intent(out) :: data
      integer(int32), intent(in) :: source
      integer(int32), intent(in) :: tag
      integer(int32) :: ierr
      type(MPI_Status), intent(out), optional :: status

      if (present(status)) then
         call MPI_Recv(data, 1, MPI_INTEGER8, source, tag, comm%m_comm, status, ierr)
      else
         call MPI_Recv(data, 1, MPI_INTEGER8, source, tag, comm%m_comm, MPI_STATUS_IGNORE, ierr)
      end if
   end subroutine comm_recv_integer64

   subroutine comm_recv_integer64_array(comm, data, source, tag, status)
   !! Blocking receive of an integer64 array from specified source.
   !! Array is automatically allocated to the correct size.
      type(comm_t), intent(in) :: comm
      integer(int64), allocatable, intent(out) :: data(:)
      integer(int32), intent(in) :: source
      integer(int32), intent(in) :: tag
      type(MPI_Status), intent(out) :: status
      integer(int32) :: count
      integer(int32) :: ierr

      ! First probe to get message size
      call MPI_Probe(source, tag, comm%m_comm, status, ierr)
      call MPI_Get_count(status, MPI_INTEGER8, count, ierr)

      ! Allocate and receive
      allocate (data(count))
      call MPI_Recv(data, count, MPI_INTEGER8, source, tag, comm%m_comm, MPI_STATUS_IGNORE, ierr)
   end subroutine comm_recv_integer64_array

   subroutine comm_recv_real_dp(comm, data, source, tag, status)
      !! Blocking receive of a single double precision real from specified source.
      type(comm_t), intent(in) :: comm
      real(dp), intent(out) :: data
      integer(int32), intent(in) :: source
      integer(int32), intent(in) :: tag
      integer(int32) :: ierr
      type(MPI_Status), intent(out), optional :: status

      if (present(status)) then
         call MPI_Recv(data, 1, MPI_DOUBLE_PRECISION, source, tag, comm%m_comm, status, ierr)
      else
         call MPI_Recv(data, 1, MPI_DOUBLE_PRECISION, source, tag, comm%m_comm, MPI_STATUS_IGNORE, ierr)
      end if
   end subroutine comm_recv_real_dp

   subroutine comm_recv_real_dp_array(comm, data, source, tag, status)
      !! Blocking receive of a double precision real array from specified source.
      type(comm_t), intent(in) :: comm
      real(dp), allocatable, intent(out) :: data(:)
      integer(int32), intent(in) :: source
      integer(int32), intent(in) :: tag
      type(MPI_Status) :: status
      integer(int32) :: count
      integer(int32) :: ierr

      ! First probe to get message size
      call MPI_Probe(source, tag, comm%m_comm, status, ierr)
      call MPI_Get_count(status, MPI_DOUBLE_PRECISION, count, ierr)

      ! Allocate and receive
      allocate (data(count))
      call MPI_Recv(data, count, MPI_DOUBLE_PRECISION, source, tag, comm%m_comm, MPI_STATUS_IGNORE, ierr)
   end subroutine comm_recv_real_dp_array

   subroutine comm_recv_real_dp_array_2d(comm, data, source, tag, status)
   !! Blocking receive of a 2D allocatable double precision real array
      type(comm_t), intent(in) :: comm
      real(dp), intent(inout), allocatable :: data(:, :)
      integer(int32), intent(in) :: source
      integer(int32), intent(in) :: tag
      type(MPI_Status), intent(out) :: status
      integer(int32) :: ierr, count, dim1, dim2

      ! Receive dimensions first
      call MPI_Recv(dim1, 1, MPI_INTEGER, source, tag, comm%m_comm, MPI_STATUS_IGNORE, ierr)
      call MPI_Recv(dim2, 1, MPI_INTEGER, source, tag, comm%m_comm, MPI_STATUS_IGNORE, ierr)

      ! Allocate array with received dimensions
      if (.not. allocated(data)) then
         allocate (data(dim1, dim2))
      end if

      ! Receive data
      count = dim1*dim2
      call MPI_Recv(data, count, MPI_DOUBLE_PRECISION, source, tag, comm%m_comm, status, ierr)
   end subroutine comm_recv_real_dp_array_2d

   subroutine comm_recv_real_dp_array_2d_n(comm, data, count, source, tag, status)
      !! Blocking receive of a contiguous 2D double-precision array
      !! with explicit `count`.  No dim-prefix protocol — the caller
      !! has already shaped `data`.  Mirrors `comm_send_real_dp_array_2d_n`.
      type(comm_t), intent(in)    :: comm
      real(dp), intent(out)   :: data(:, :)
      integer(int32), intent(in)    :: count
      integer(int32), intent(in)    :: source
      integer(int32), intent(in)    :: tag
      type(MPI_Status), intent(out), optional :: status
      integer(int32) :: ierr

      if (present(status)) then
         call MPI_Recv(data, count, MPI_DOUBLE_PRECISION, source, tag, &
                       comm%m_comm, status, ierr)
      else
         call MPI_Recv(data, count, MPI_DOUBLE_PRECISION, source, tag, &
                       comm%m_comm, MPI_STATUS_IGNORE, ierr)
      end if
   end subroutine comm_recv_real_dp_array_2d_n

   subroutine comm_recv_integer_array_2d_n(comm, data, count, source, tag, status)
      !! Blocking recv of a contiguous 2D int32 array with explicit count.
      type(comm_t), intent(in)    :: comm
      integer(int32), intent(out)   :: data(:, :)
      integer(int32), intent(in)    :: count
      integer(int32), intent(in)    :: source
      integer(int32), intent(in)    :: tag
      type(MPI_Status), intent(out), optional :: status
      integer(int32) :: ierr

      if (present(status)) then
         call MPI_Recv(data, count, MPI_INTEGER, source, tag, &
                       comm%m_comm, status, ierr)
      else
         call MPI_Recv(data, count, MPI_INTEGER, source, tag, &
                       comm%m_comm, MPI_STATUS_IGNORE, ierr)
      end if
   end subroutine comm_recv_integer_array_2d_n

   subroutine comm_recv_real_sp(comm, data, source, tag, status)
      !! Blocking receive of a single single-precision real from specified source.
      type(comm_t), intent(in) :: comm
      real(sp), intent(out) :: data
      integer(int32), intent(in) :: source
      integer(int32), intent(in) :: tag
      integer(int32) :: ierr
      type(MPI_Status), intent(out), optional :: status

      if (present(status)) then
         call MPI_Recv(data, 1, MPI_REAL, source, tag, comm%m_comm, status, ierr)
      else
         call MPI_Recv(data, 1, MPI_REAL, source, tag, comm%m_comm, MPI_STATUS_IGNORE, ierr)
      end if
   end subroutine comm_recv_real_sp

   subroutine comm_recv_real_sp_array(comm, data, source, tag, status)
      !! Blocking receive of a single-precision real array from specified source.
      type(comm_t), intent(in) :: comm
      real(sp), allocatable, intent(out) :: data(:)
      integer(int32), intent(in) :: source
      integer(int32), intent(in) :: tag
      type(MPI_Status) :: status
      integer(int32) :: count
      integer(int32) :: ierr

      ! First probe to get message size
      call MPI_Probe(source, tag, comm%m_comm, status, ierr)
      call MPI_Get_count(status, MPI_REAL, count, ierr)

      ! Allocate and receive
      allocate (data(count))
      call MPI_Recv(data, count, MPI_REAL, source, tag, comm%m_comm, MPI_STATUS_IGNORE, ierr)
   end subroutine comm_recv_real_sp_array

   subroutine comm_recv_real_sp_array_2d(comm, data, source, tag, status)
   !! Blocking receive of a 2D allocatable single-precision real array
      type(comm_t), intent(in) :: comm
      real(sp), intent(inout), allocatable :: data(:, :)
      integer(int32), intent(in) :: source
      integer(int32), intent(in) :: tag
      type(MPI_Status), intent(out) :: status
      integer(int32) :: ierr, count, dim1, dim2

      ! Receive dimensions first
      call MPI_Recv(dim1, 1, MPI_INTEGER, source, tag, comm%m_comm, MPI_STATUS_IGNORE, ierr)
      call MPI_Recv(dim2, 1, MPI_INTEGER, source, tag, comm%m_comm, MPI_STATUS_IGNORE, ierr)

      ! Allocate array with received dimensions
      if (.not. allocated(data)) then
         allocate (data(dim1, dim2))
      end if

      ! Receive data
      count = dim1*dim2
      call MPI_Recv(data, count, MPI_REAL, source, tag, comm%m_comm, status, ierr)
   end subroutine comm_recv_real_sp_array_2d

   subroutine comm_recv_logical(comm, data, source, tag, status)
   !! Blocking receive of a logical value from specified source
      type(comm_t), intent(in) :: comm
      logical, intent(out) :: data
      integer(int32), intent(in) :: source
      integer(int32), intent(in) :: tag
      type(MPI_Status), intent(out), optional :: status
      integer(int32) :: ierr

      if (present(status)) then
         call MPI_Recv(data, 1, MPI_LOGICAL, source, tag, comm%m_comm, status, ierr)
      else
         call MPI_Recv(data, 1, MPI_LOGICAL, source, tag, comm%m_comm, MPI_STATUS_IGNORE, ierr)
      end if
   end subroutine comm_recv_logical

   ! ========================================================================
   ! Fixed-size blocking receive variants
   !
   ! Mirror the existing `_array_n` shape used by the isend / irecv
   ! interfaces.  Take an explicit `count` instead of probing for size,
   ! so callers can receive into a pre-allocated buffer.  Useful for
   ! the I/O server pattern where buffer shapes are known up front.
   ! ========================================================================

   subroutine comm_recv_real_dp_array_n(comm, data, count, source, tag, status)
      !! Blocking receive into a pre-allocated double-precision array.
      type(comm_t), intent(in) :: comm
      real(dp), intent(out) :: data(:)
      integer(int32), intent(in) :: count
      integer(int32), intent(in) :: source
      integer(int32), intent(in) :: tag
      type(MPI_Status), intent(out), optional :: status
      integer(int32) :: ierr

      if (present(status)) then
         call MPI_Recv(data, count, MPI_DOUBLE_PRECISION, source, tag, &
                       comm%m_comm, status, ierr)
      else
         call MPI_Recv(data, count, MPI_DOUBLE_PRECISION, source, tag, &
                       comm%m_comm, MPI_STATUS_IGNORE, ierr)
      end if
   end subroutine comm_recv_real_dp_array_n

   subroutine comm_recv_real_sp_array_n(comm, data, count, source, tag, status)
      !! Blocking receive into a pre-allocated single-precision array.
      type(comm_t), intent(in) :: comm
      real(sp), intent(out) :: data(:)
      integer(int32), intent(in) :: count
      integer(int32), intent(in) :: source
      integer(int32), intent(in) :: tag
      type(MPI_Status), intent(out), optional :: status
      integer(int32) :: ierr

      if (present(status)) then
         call MPI_Recv(data, count, MPI_REAL, source, tag, &
                       comm%m_comm, status, ierr)
      else
         call MPI_Recv(data, count, MPI_REAL, source, tag, &
                       comm%m_comm, MPI_STATUS_IGNORE, ierr)
      end if
   end subroutine comm_recv_real_sp_array_n

   subroutine comm_recv_integer_array_n(comm, data, count, source, tag, status)
      !! Blocking receive into a pre-allocated int32 array.
      type(comm_t), intent(in) :: comm
      integer(int32), intent(out) :: data(:)
      integer(int32), intent(in) :: count
      integer(int32), intent(in) :: source
      integer(int32), intent(in) :: tag
      type(MPI_Status), intent(out), optional :: status
      integer(int32) :: ierr

      if (present(status)) then
         call MPI_Recv(data, count, MPI_INTEGER, source, tag, &
                       comm%m_comm, status, ierr)
      else
         call MPI_Recv(data, count, MPI_INTEGER, source, tag, &
                       comm%m_comm, MPI_STATUS_IGNORE, ierr)
      end if
   end subroutine comm_recv_integer_array_n

   subroutine comm_recv_integer64_array_n(comm, data, count, source, tag, status)
      !! Blocking receive into a pre-allocated int64 array.
      type(comm_t), intent(in) :: comm
      integer(int64), intent(out) :: data(:)
      integer(int32), intent(in) :: count
      integer(int32), intent(in) :: source
      integer(int32), intent(in) :: tag
      type(MPI_Status), intent(out), optional :: status
      integer(int32) :: ierr

      if (present(status)) then
         call MPI_Recv(data, count, MPI_INTEGER8, source, tag, &
                       comm%m_comm, status, ierr)
      else
         call MPI_Recv(data, count, MPI_INTEGER8, source, tag, &
                       comm%m_comm, MPI_STATUS_IGNORE, ierr)
      end if
   end subroutine comm_recv_integer64_array_n

   subroutine comm_iprobe(comm, source, tag, message_pending, status)
      !! Non-blocking probe for incoming messages
      type(comm_t), intent(in) :: comm
      integer(int32), intent(in) :: source
      integer(int32), intent(in) :: tag
      logical, intent(out) :: message_pending
      type(MPI_Status), intent(out) :: status
      integer(int32) :: ierr

      call MPI_Iprobe(source, tag, comm%m_comm, message_pending, status, ierr)
   end subroutine comm_iprobe

   subroutine comm_probe(comm, source, tag, status)
      !! Blocking probe for incoming messages.  Returns once a message
      !! matching `(source, tag)` is queued at the receiver — caller
      !! reads `status%MPI_SOURCE` and `status%MPI_TAG` to decide who's
      !! talking and what kind of message it is, then issues the
      !! matching `recv`.  Use `MPI_ANY_SOURCE` / `MPI_ANY_TAG` to
      !! dispatch on whichever rank speaks first.
      type(comm_t), intent(in) :: comm
      integer(int32), intent(in) :: source
      integer(int32), intent(in) :: tag
      type(MPI_Status), intent(out) :: status
      integer(int32) :: ierr

      call MPI_Probe(source, tag, comm%m_comm, status, ierr)
   end subroutine comm_probe

   subroutine comm_finalize(this)
      !! Frees the MPI communicator resources
      class(comm_t), intent(inout) :: this
      integer(int32) :: ierr

      if (this%is_valid .and. this%m_comm /= MPI_COMM_NULL) then
         call MPI_Comm_free(this%m_comm, ierr)
         this%is_valid = .false.
         this%m_comm = MPI_COMM_NULL
      end if
   end subroutine comm_finalize

   subroutine abort_comm(comm, errorcode)
      !! Aborts all processes in the communicator with the given error code
      type(comm_t), intent(in) :: comm
      integer(int32), intent(in) :: errorcode
      integer(int32) :: ierr

      call MPI_Abort(comm%m_comm, errorcode, ierr)
   end subroutine abort_comm

   subroutine comm_allgather_integer(comm, sendbuf, recvbuf)
      !! Gathers integer values from all processes in the communicator
      type(comm_t), intent(in) :: comm
      integer(int32), intent(in) :: sendbuf
      integer(int32), intent(out) :: recvbuf(:)
      integer(int32) :: ierr

      call MPI_Allgather(sendbuf, 1, MPI_INTEGER, recvbuf, 1, MPI_INTEGER, comm%m_comm, ierr)
   end subroutine comm_allgather_integer

   subroutine comm_bcast_integer(comm, buffer, count, root)
      !! Broadcasts integer data from root process to all processes in communicator
      type(comm_t), intent(in) :: comm
      integer(int32), intent(inout) :: buffer
      integer(int32), intent(in) :: count
      integer(int32), intent(in) :: root
      integer(int32) :: ierr

      call MPI_Bcast(buffer, count, MPI_INTEGER, root, comm%m_comm, ierr)
   end subroutine comm_bcast_integer

   subroutine comm_bcast_integer64(comm, buffer, count, root)
      !! Broadcasts integer64 data from root process to all processes in communicator
      type(comm_t), intent(in) :: comm
      integer(int64), intent(inout) :: buffer
      integer(int32), intent(in) :: count
      integer(int32), intent(in) :: root
      integer(int32) :: ierr

      call MPI_Bcast(buffer, count, MPI_INTEGER8, root, comm%m_comm, ierr)
   end subroutine comm_bcast_integer64

   subroutine comm_bcast_real_dp(comm, buffer, count, root)
      !! Broadcasts double precision data from root process to all processes in communicator
      type(comm_t), intent(in) :: comm
      real(dp), intent(inout) :: buffer
      integer(int32), intent(in) :: count
      integer(int32), intent(in) :: root
      integer(int32) :: ierr

      call MPI_Bcast(buffer, count, MPI_DOUBLE_PRECISION, root, comm%m_comm, ierr)
   end subroutine comm_bcast_real_dp

   subroutine comm_bcast_real_dp_array(comm, buffer, count, root)
      !! Broadcasts double precision array from root process to all processes in communicator
      type(comm_t), intent(in) :: comm
      real(dp), intent(inout) :: buffer(:)
      integer(int32), intent(in) :: count
      integer(int32), intent(in) :: root
      integer(int32) :: ierr

      call MPI_Bcast(buffer, count, MPI_DOUBLE_PRECISION, root, comm%m_comm, ierr)
   end subroutine comm_bcast_real_dp_array

   subroutine comm_bcast_real_sp(comm, buffer, count, root)
      !! Broadcasts single-precision data from root process to all processes in communicator
      type(comm_t), intent(in) :: comm
      real(sp), intent(inout) :: buffer
      integer(int32), intent(in) :: count
      integer(int32), intent(in) :: root
      integer(int32) :: ierr

      call MPI_Bcast(buffer, count, MPI_REAL, root, comm%m_comm, ierr)
   end subroutine comm_bcast_real_sp

   subroutine comm_bcast_real_sp_array(comm, buffer, count, root)
      !! Broadcasts single-precision array from root process to all processes in communicator
      type(comm_t), intent(in) :: comm
      real(sp), intent(inout) :: buffer(:)
      integer(int32), intent(in) :: count
      integer(int32), intent(in) :: root
      integer(int32) :: ierr

      call MPI_Bcast(buffer, count, MPI_REAL, root, comm%m_comm, ierr)
   end subroutine comm_bcast_real_sp_array

   subroutine comm_bcast_integer_array(comm, buffer, count, root)
      !! Broadcasts an int32 array from root process to all processes in communicator
      type(comm_t), intent(in) :: comm
      integer(int32), intent(inout) :: buffer(:)
      integer(int32), intent(in) :: count
      integer(int32), intent(in) :: root
      integer(int32) :: ierr

      call MPI_Bcast(buffer, count, MPI_INTEGER, root, comm%m_comm, ierr)
   end subroutine comm_bcast_integer_array

   subroutine comm_bcast_integer64_array(comm, buffer, count, root)
      !! Broadcasts an int64 array from root process to all processes in communicator
      type(comm_t), intent(in) :: comm
      integer(int64), intent(inout) :: buffer(:)
      integer(int32), intent(in) :: count
      integer(int32), intent(in) :: root
      integer(int32) :: ierr

      call MPI_Bcast(buffer, count, MPI_INTEGER8, root, comm%m_comm, ierr)
   end subroutine comm_bcast_integer64_array

   subroutine comm_bcast_logical(comm, buffer, count, root)
      !! Broadcasts logical data from root process to all processes in communicator
      type(comm_t), intent(in) :: comm
      logical, intent(inout) :: buffer
      integer(int32), intent(in) :: count
      integer(int32), intent(in) :: root
      integer(int32) :: ierr

      call MPI_Bcast(buffer, count, MPI_LOGICAL, root, comm%m_comm, ierr)
   end subroutine comm_bcast_logical

   subroutine comm_bcast_real_dp_array_large(comm, buffer, count, root)
      !! Broadcasts a double precision array from root process to all processes in communicator
      !!
      !! `count` may exceed what an MPI count holds: the data goes out in
      !! pieces of at most `max_chunk` elements.
      type(comm_t), intent(in) :: comm
      real(dp), intent(inout) :: buffer(:)
      integer(int64), intent(in) :: count
      integer(int32), intent(in) :: root
      integer(int64) :: first, last
      integer(int32) :: ierr

      first = 1_int64
      do while (first <= count)
         last = min(count, first + max_chunk - 1_int64)
         call MPI_Bcast(buffer(first:last), int(last - first + 1_int64, int32), MPI_DOUBLE_PRECISION, &
                        root, comm%m_comm, ierr)
         first = last + 1_int64
      end do
   end subroutine comm_bcast_real_dp_array_large

   subroutine comm_bcast_integer64_array_large(comm, buffer, count, root)
      !! Broadcasts an int64 array from root process to all processes in communicator
      !!
      !! `count` may exceed what an MPI count holds: the data goes out in
      !! pieces of at most `max_chunk` elements.
      type(comm_t), intent(in) :: comm
      integer(int64), intent(inout) :: buffer(:)
      integer(int64), intent(in) :: count
      integer(int32), intent(in) :: root
      integer(int64) :: first, last
      integer(int32) :: ierr

      first = 1_int64
      do while (first <= count)
         last = min(count, first + max_chunk - 1_int64)
         call MPI_Bcast(buffer(first:last), int(last - first + 1_int64, int32), MPI_INTEGER8, &
                        root, comm%m_comm, ierr)
         first = last + 1_int64
      end do
   end subroutine comm_bcast_integer64_array_large

   subroutine get_processor_name(name, namelen)
      !! Retrieves the name of the processor
      character(len=*), intent(inout) :: name
      integer(int32), intent(out) :: namelen
      integer(int32) :: ierr

      call MPI_Get_processor_name(name, namelen, ierr)
   end subroutine get_processor_name

   subroutine pic_mpi_init(requested_thread_level, provided_thread_level)
      !! Initialize MPI environment with optional threading support
      !!
      !! If no thread level is requested, uses MPI_THREAD_FUNNELED by default
      !! to allow OpenMP threading in compute_mbe_energy and similar functions.
      !!
      !! Thread levels:
      !!   MPI_THREAD_SINGLE: No threading support
      !!   MPI_THREAD_FUNNELED: Only main thread makes MPI calls (good for OpenMP)
      !!   MPI_THREAD_SERIALIZED: Multiple threads can make MPI calls, but not simultaneously
      !!   MPI_THREAD_MULTIPLE: Full thread safety
      integer(int32), intent(in), optional :: requested_thread_level
      integer(int32), intent(out), optional :: provided_thread_level
      integer(int32) :: ierr, requested, provided

      ! Default to FUNNELED for OpenMP compatibility
      if (present(requested_thread_level)) then
         requested = requested_thread_level
      else
         requested = MPI_THREAD_FUNNELED
      end if

      call MPI_Init_thread(requested, provided, ierr)

      ! Return the provided level if requested
      if (present(provided_thread_level)) then
         provided_thread_level = provided
      end if

      ! Warn if we didn't get what we asked for
      if (provided < requested .and. requested /= MPI_THREAD_SINGLE) then
         if (requested == MPI_THREAD_FUNNELED) then
            write (*, '(a)') "Warning: MPI_THREAD_FUNNELED requested but not provided."
            write (*, '(a)') "OpenMP threading in compute functions may not work correctly."
         else if (requested == MPI_THREAD_SERIALIZED) then
            write (*, '(a)') "Warning: MPI_THREAD_SERIALIZED requested but not provided."
         else if (requested == MPI_THREAD_MULTIPLE) then
            write (*, '(a)') "Warning: MPI_THREAD_MULTIPLE requested but not provided."
         end if
      end if
   end subroutine pic_mpi_init

   function pic_mpi_query_thread_level() result(thread_level)
      !! Query the current MPI thread support level
      use mpi_f08, only: MPI_Query_thread
      integer(int32) :: thread_level
      integer(int32) :: ierr

      call MPI_Query_thread(thread_level, ierr)
   end function pic_mpi_query_thread_level

   subroutine pic_mpi_finalize(ierr)
      !! Finalize MPI environment
      integer(int32), optional, intent(out) :: ierr
      integer(int32) :: ierr_local
      call MPI_Finalize(ierr_local)
      if (present(ierr)) ierr = ierr_local
   end subroutine pic_mpi_finalize

   ! ========================================================================
   ! Request type methods
   ! ========================================================================

   pure function request_is_null(this) result(is_null)
      !! Checks if the request is null/invalid
      class(request_t), intent(in) :: this
      logical :: is_null
      is_null = .not. this%is_valid
   end function request_is_null

   function request_get(this) result(mpi_request_out)
      !! Retrieves the underlying MPI_Request handle
      class(request_t), intent(in) :: this
      type(MPI_Request) :: mpi_request_out

      if (.not. this%is_valid) then
         error stop "Cannot get MPI_Request from null request"
      end if
      mpi_request_out = this%m_request
   end function request_get

   subroutine request_free(this)
      !! Frees the MPI request resources
      class(request_t), intent(inout) :: this
      this%m_request = MPI_REQUEST_NULL
      this%is_valid = .false.
   end subroutine request_free

   ! ========================================================================
   ! Non-blocking send operations
   ! ========================================================================

   subroutine comm_isend_integer(comm, data, dest, tag, request)
   !! Initiates a non-blocking send operation. The request must be
   !! waited on using wait() or test() before the buffer can be reused.
      type(comm_t), intent(in) :: comm
      integer(int32), intent(in) :: data
      integer(int32), intent(in) :: dest
      integer(int32), intent(in) :: tag
      type(request_t), intent(out) :: request
      integer(int32) :: ierr

      call MPI_Isend(data, 1, MPI_INTEGER, dest, tag, comm%m_comm, request%m_request, ierr)
      request%is_valid = .true.
   end subroutine comm_isend_integer

   subroutine comm_isend_integer_array(comm, data, dest, tag, request)
   !! Initiates a non-blocking send operation. The request must be
   !! waited on using wait() or test() before the buffer can be reused.
      type(comm_t), intent(in) :: comm
      integer(int32), intent(in) :: data(:)
      integer(int32), intent(in) :: dest
      integer(int32), intent(in) :: tag
      type(request_t), intent(out) :: request
      integer(int32) :: ierr

      call MPI_Isend(data, size(data), MPI_INTEGER, dest, tag, comm%m_comm, request%m_request, ierr)
      request%is_valid = .true.
   end subroutine comm_isend_integer_array

   subroutine comm_isend_integer64(comm, data, dest, tag, request)
   !! Initiates a non-blocking send operation. The request must be
   !! waited on using wait() or test() before the buffer can be reused.
      type(comm_t), intent(in) :: comm
      integer(int64), intent(in) :: data
      integer(int32), intent(in) :: dest
      integer(int32), intent(in) :: tag
      type(request_t), intent(out) :: request
      integer(int32) :: ierr

      call MPI_Isend(data, 1, MPI_INTEGER8, dest, tag, comm%m_comm, request%m_request, ierr)
      request%is_valid = .true.
   end subroutine comm_isend_integer64

   subroutine comm_isend_integer64_array(comm, data, dest, tag, request)
   !! Initiates a non-blocking send operation. The request must be
   !! waited on using wait() or test() before the buffer can be reused.
      type(comm_t), intent(in) :: comm
      integer(int64), intent(in) :: data(:)
      integer(int32), intent(in) :: dest
      integer(int32), intent(in) :: tag
      type(request_t), intent(out) :: request
      integer(int32) :: ierr

      call MPI_Isend(data, size(data), MPI_INTEGER8, dest, tag, comm%m_comm, request%m_request, ierr)
      request%is_valid = .true.
   end subroutine comm_isend_integer64_array

   subroutine comm_isend_real_dp(comm, data, dest, tag, request)
   !! Initiates a non-blocking send operation. The request must be
   !! waited on using wait() or test() before the buffer can be reused.
      type(comm_t), intent(in) :: comm
      real(dp), intent(in) :: data
      integer(int32), intent(in) :: dest
      integer(int32), intent(in) :: tag
      type(request_t), intent(out) :: request
      integer(int32) :: ierr

      call MPI_Isend(data, 1, MPI_DOUBLE_PRECISION, dest, tag, comm%m_comm, request%m_request, ierr)
      request%is_valid = .true.
   end subroutine comm_isend_real_dp

   subroutine comm_isend_real_dp_array(comm, data, dest, tag, request)
      !! Initiates a non-blocking send operation. The request must be
      !! waited on using wait() or test() before the buffer can be reused.
      type(comm_t), intent(in) :: comm
      real(dp), intent(in) :: data(:)
      integer(int32), intent(in) :: dest
      integer(int32), intent(in) :: tag
      type(request_t), intent(out) :: request
      integer(int32) :: ierr

      call MPI_Isend(data, size(data), MPI_DOUBLE_PRECISION, dest, tag, comm%m_comm, request%m_request, ierr)
      request%is_valid = .true.
   end subroutine comm_isend_real_dp_array

   subroutine comm_isend_real_dp_array_2d(comm, data, dest, tag, request)
   !! Non-blocking send of a 2D double precision real array
      type(comm_t), intent(in) :: comm
      real(dp), intent(in) :: data(:, :)
      integer(int32), intent(in) :: dest
      integer(int32), intent(in) :: tag
      type(request_t), intent(out) :: request
      integer(int32) :: ierr, dim1, dim2

      ! Send dimensions first (blocking - simple approach)
      dim1 = size(data, 1)
      dim2 = size(data, 2)
      call MPI_Send(dim1, 1, MPI_INTEGER, dest, tag, comm%m_comm, ierr)
      call MPI_Send(dim2, 1, MPI_INTEGER, dest, tag, comm%m_comm, ierr)

      ! Send data (non-blocking)
      call MPI_Isend(data, size(data), MPI_DOUBLE_PRECISION, dest, tag, comm%m_comm, request%m_request, ierr)
      request%is_valid = .true.
   end subroutine comm_isend_real_dp_array_2d

   subroutine comm_isend_real_dp_array_2d_n(comm, data, count, dest, tag, request)
      !! Non-blocking send of a contiguous 2D double-precision array
      !! with explicit count — no dim-prefix protocol.  Pairs with
      !! `comm_recv_real_dp_array_2d_n` on the receive side.  The
      !! caller must keep `data` valid until `wait`/`waitall` on the
      !! returned request completes.
      type(comm_t), intent(in)  :: comm
      real(dp), intent(in)  :: data(:, :)
      integer(int32), intent(in)  :: count
      integer(int32), intent(in)  :: dest
      integer(int32), intent(in)  :: tag
      type(request_t), intent(out) :: request
      integer(int32) :: ierr

      call MPI_Isend(data, count, MPI_DOUBLE_PRECISION, dest, tag, &
                     comm%m_comm, request%m_request, ierr)
      request%is_valid = .true.
   end subroutine comm_isend_real_dp_array_2d_n

   subroutine comm_isend_logical(comm, data, dest, tag, request)
   !! Non-blocking send of a logical value
      type(comm_t), intent(in) :: comm
      logical, intent(in) :: data
      integer(int32), intent(in) :: dest
      integer(int32), intent(in) :: tag
      type(request_t), intent(out) :: request
      integer(int32) :: ierr

      call MPI_Isend(data, 1, MPI_LOGICAL, dest, tag, comm%m_comm, request%m_request, ierr)
      request%is_valid = .true.
   end subroutine comm_isend_logical

   subroutine comm_isend_real_dp_array_n(comm, data, count, dest, tag, request)
      !! Non-blocking send with explicit count (for device pointers in host_data blocks)
      type(comm_t), intent(in) :: comm
      real(dp) :: data(:)
      integer(int32), intent(in) :: count
      integer(int32), intent(in) :: dest
      integer(int32), intent(in) :: tag
      type(request_t), intent(out) :: request
      integer(int32) :: ierr

      call MPI_Isend(data, count, MPI_DOUBLE_PRECISION, dest, tag, comm%m_comm, request%m_request, ierr)
      request%is_valid = .true.
   end subroutine comm_isend_real_dp_array_n

   subroutine comm_isend_real_sp(comm, data, dest, tag, request)
   !! Non-blocking send of a single single-precision real
      type(comm_t), intent(in) :: comm
      real(sp), intent(in) :: data
      integer(int32), intent(in) :: dest
      integer(int32), intent(in) :: tag
      type(request_t), intent(out) :: request
      integer(int32) :: ierr

      call MPI_Isend(data, 1, MPI_REAL, dest, tag, comm%m_comm, request%m_request, ierr)
      request%is_valid = .true.
   end subroutine comm_isend_real_sp

   subroutine comm_isend_real_sp_array(comm, data, dest, tag, request)
      !! Non-blocking send of a single-precision real array
      type(comm_t), intent(in) :: comm
      real(sp), intent(in) :: data(:)
      integer(int32), intent(in) :: dest
      integer(int32), intent(in) :: tag
      type(request_t), intent(out) :: request
      integer(int32) :: ierr

      call MPI_Isend(data, size(data), MPI_REAL, dest, tag, comm%m_comm, request%m_request, ierr)
      request%is_valid = .true.
   end subroutine comm_isend_real_sp_array

   subroutine comm_isend_real_sp_array_2d(comm, data, dest, tag, request)
   !! Non-blocking send of a 2D single-precision real array
      type(comm_t), intent(in) :: comm
      real(sp), intent(in) :: data(:, :)
      integer(int32), intent(in) :: dest
      integer(int32), intent(in) :: tag
      type(request_t), intent(out) :: request
      integer(int32) :: ierr, dim1, dim2

      ! Send dimensions first (blocking - simple approach)
      dim1 = size(data, 1)
      dim2 = size(data, 2)
      call MPI_Send(dim1, 1, MPI_INTEGER, dest, tag, comm%m_comm, ierr)
      call MPI_Send(dim2, 1, MPI_INTEGER, dest, tag, comm%m_comm, ierr)

      ! Send data (non-blocking)
      call MPI_Isend(data, size(data), MPI_REAL, dest, tag, comm%m_comm, request%m_request, ierr)
      request%is_valid = .true.
   end subroutine comm_isend_real_sp_array_2d

   subroutine comm_isend_real_sp_array_n(comm, data, count, dest, tag, request)
      !! Non-blocking send with explicit count for single-precision (for device pointers in host_data blocks)
      type(comm_t), intent(in) :: comm
      real(sp) :: data(:)
      integer(int32), intent(in) :: count
      integer(int32), intent(in) :: dest
      integer(int32), intent(in) :: tag
      type(request_t), intent(out) :: request
      integer(int32) :: ierr

      call MPI_Isend(data, count, MPI_REAL, dest, tag, comm%m_comm, request%m_request, ierr)
      request%is_valid = .true.
   end subroutine comm_isend_real_sp_array_n

   ! ========================================================================
   ! Non-blocking receive operations
   ! ========================================================================

   subroutine comm_irecv_integer(comm, data, source, tag, request)
      !! Initiates a non-blocking receive operation. The request must be
      !! waited on using wait() or test() before the buffer can be used.
      type(comm_t), intent(in) :: comm
      integer(int32), intent(out) :: data
      integer(int32), intent(in) :: source
      integer(int32), intent(in) :: tag
      type(request_t), intent(out) :: request
      integer(int32) :: ierr

      call MPI_Irecv(data, 1, MPI_INTEGER, source, tag, comm%m_comm, request%m_request, ierr)
      request%is_valid = .true.
   end subroutine comm_irecv_integer

   subroutine comm_irecv_integer_array(comm, data, source, tag, request)
      !! Initiates a non-blocking receive operation. The request must be
      !! waited on using wait() or test() before the buffer can be used.
      !!
      !! `data` is allocated here when it arrives unallocated, to the size
      !! the incoming message actually carries. Passing an unallocated
      !! buffer is therefore how a caller that cannot know the size asks
      !! for one, and matches what the blocking `recv` and the 2-D
      !! `irecv` already do.
      type(comm_t), intent(in) :: comm
      integer(int32), allocatable, intent(inout) :: data(:)
      integer(int32), intent(in) :: source
      integer(int32), intent(in) :: tag
      type(request_t), intent(out) :: request
      integer(int32) :: ierr
      integer(int32) :: count
      integer(int32) :: msg_source, msg_tag
      type(MPI_Status) :: probe_status

      msg_source = source
      msg_tag = tag

      ! Sizing an unallocated buffer needs the message to have been matched,
      ! so probe first. That blocks until the envelope arrives, not until the
      ! data does, and the receive below is still the non-blocking one. The
      ! probed source and tag are what the receive then asks for, so that a
      ! wildcard cannot match a second, differently sized message between the
      ! two calls; for a fixed pair MPI's non-overtaking rule already gives
      ! the receive the message that was probed.
      if (.not. allocated(data)) then
         call MPI_Probe(source, tag, comm%m_comm, probe_status, ierr)
         call MPI_Get_count(probe_status, MPI_INTEGER, count, ierr)
         msg_source = probe_status%MPI_SOURCE
         msg_tag = probe_status%MPI_TAG
         allocate (data(count))
      end if

      call MPI_Irecv(data, size(data), MPI_INTEGER, msg_source, msg_tag, comm%m_comm, &
                     request%m_request, ierr)
      request%is_valid = .true.
   end subroutine comm_irecv_integer_array

   subroutine comm_irecv_integer64(comm, data, source, tag, request)
   !! Initiates a non-blocking receive operation. The request must be
   !! waited on using wait() or test() before the buffer can be used.
      type(comm_t), intent(in) :: comm
      integer(int64), intent(out) :: data
      integer(int32), intent(in) :: source
      integer(int32), intent(in) :: tag
      type(request_t), intent(out) :: request
      integer(int32) :: ierr

      call MPI_Irecv(data, 1, MPI_INTEGER8, source, tag, comm%m_comm, request%m_request, ierr)
      request%is_valid = .true.
   end subroutine comm_irecv_integer64

   subroutine comm_irecv_integer64_array(comm, data, source, tag, request)
      !! Initiates a non-blocking receive operation. The request must be
      !! waited on using wait() or test() before the buffer can be used.
      !!
      !! `data` is allocated here when it arrives unallocated, to the size
      !! the incoming message actually carries. Passing an unallocated
      !! buffer is therefore how a caller that cannot know the size asks
      !! for one, and matches what the blocking `recv` and the 2-D
      !! `irecv` already do.
      type(comm_t), intent(in) :: comm
      integer(int64), allocatable, intent(inout) :: data(:)
      integer(int32), intent(in) :: source
      integer(int32), intent(in) :: tag
      type(request_t), intent(out) :: request
      integer(int32) :: ierr
      integer(int32) :: count
      integer(int32) :: msg_source, msg_tag
      type(MPI_Status) :: probe_status

      msg_source = source
      msg_tag = tag

      ! Sizing an unallocated buffer needs the message to have been matched,
      ! so probe first. That blocks until the envelope arrives, not until the
      ! data does, and the receive below is still the non-blocking one. The
      ! probed source and tag are what the receive then asks for, so that a
      ! wildcard cannot match a second, differently sized message between the
      ! two calls; for a fixed pair MPI's non-overtaking rule already gives
      ! the receive the message that was probed.
      if (.not. allocated(data)) then
         call MPI_Probe(source, tag, comm%m_comm, probe_status, ierr)
         call MPI_Get_count(probe_status, MPI_INTEGER8, count, ierr)
         msg_source = probe_status%MPI_SOURCE
         msg_tag = probe_status%MPI_TAG
         allocate (data(count))
      end if

      call MPI_Irecv(data, size(data), MPI_INTEGER8, msg_source, msg_tag, comm%m_comm, &
                     request%m_request, ierr)
      request%is_valid = .true.
   end subroutine comm_irecv_integer64_array

   subroutine comm_irecv_real_dp(comm, data, source, tag, request)
      type(comm_t), intent(in) :: comm
      real(dp), intent(out) :: data
      integer(int32), intent(in) :: source
      integer(int32), intent(in) :: tag
      type(request_t), intent(out) :: request
      integer(int32) :: ierr

      call MPI_Irecv(data, 1, MPI_DOUBLE_PRECISION, source, tag, comm%m_comm, request%m_request, ierr)
      request%is_valid = .true.
   end subroutine comm_irecv_real_dp

   subroutine comm_irecv_real_dp_array(comm, data, source, tag, request)
      !! Initiates a non-blocking receive operation. The request must be
      !! waited on using wait() or test() before the buffer can be used.
      !!
      !! `data` is allocated here when it arrives unallocated, to the size
      !! the incoming message actually carries. Passing an unallocated
      !! buffer is therefore how a caller that cannot know the size asks
      !! for one, and matches what the blocking `recv` and the 2-D
      !! `irecv` already do.
      type(comm_t), intent(in) :: comm
      real(dp), allocatable, intent(inout) :: data(:)
      integer(int32), intent(in) :: source
      integer(int32), intent(in) :: tag
      type(request_t), intent(out) :: request
      integer(int32) :: ierr
      integer(int32) :: count
      integer(int32) :: msg_source, msg_tag
      type(MPI_Status) :: probe_status

      msg_source = source
      msg_tag = tag

      ! Sizing an unallocated buffer needs the message to have been matched,
      ! so probe first. That blocks until the envelope arrives, not until the
      ! data does, and the receive below is still the non-blocking one. The
      ! probed source and tag are what the receive then asks for, so that a
      ! wildcard cannot match a second, differently sized message between the
      ! two calls; for a fixed pair MPI's non-overtaking rule already gives
      ! the receive the message that was probed.
      if (.not. allocated(data)) then
         call MPI_Probe(source, tag, comm%m_comm, probe_status, ierr)
         call MPI_Get_count(probe_status, MPI_DOUBLE_PRECISION, count, ierr)
         msg_source = probe_status%MPI_SOURCE
         msg_tag = probe_status%MPI_TAG
         allocate (data(count))
      end if

      call MPI_Irecv(data, size(data), MPI_DOUBLE_PRECISION, msg_source, msg_tag, comm%m_comm, &
                     request%m_request, ierr)
      request%is_valid = .true.
   end subroutine comm_irecv_real_dp_array

   subroutine comm_irecv_real_dp_array_2d(comm, data, source, tag, request)
   !! Non-blocking receive of a 2D allocatable double precision real array
      type(comm_t), intent(in) :: comm
      real(dp), intent(inout), allocatable :: data(:, :)
      integer(int32), intent(in) :: source
      integer(int32), intent(in) :: tag
      type(request_t), intent(out) :: request
      integer(int32) :: ierr, dim1, dim2

      ! Receive dimensions first (blocking - needed to allocate)
      call MPI_Recv(dim1, 1, MPI_INTEGER, source, tag, comm%m_comm, MPI_STATUS_IGNORE, ierr)
      call MPI_Recv(dim2, 1, MPI_INTEGER, source, tag, comm%m_comm, MPI_STATUS_IGNORE, ierr)

      ! Allocate array with received dimensions
      if (.not. allocated(data)) then
         allocate (data(dim1, dim2))
      end if

      ! Receive data (non-blocking)
      call MPI_Irecv(data, dim1*dim2, MPI_DOUBLE_PRECISION, source, tag, comm%m_comm, request%m_request, ierr)
      request%is_valid = .true.
   end subroutine comm_irecv_real_dp_array_2d

   subroutine comm_irecv_logical(comm, data, source, tag, request)
   !! Non-blocking receive of a logical value
      type(comm_t), intent(in) :: comm
      logical, intent(out) :: data
      integer(int32), intent(in) :: source
      integer(int32), intent(in) :: tag
      type(request_t), intent(out) :: request
      integer(int32) :: ierr

      call MPI_Irecv(data, 1, MPI_LOGICAL, source, tag, comm%m_comm, request%m_request, ierr)
      request%is_valid = .true.
   end subroutine comm_irecv_logical

   subroutine comm_irecv_real_dp_array_n(comm, data, count, source, tag, request)
      !! Non-blocking receive with explicit count (for device pointers in host_data blocks)
      type(comm_t), intent(in) :: comm
      real(dp) :: data(:)
      integer(int32), intent(in) :: count
      integer(int32), intent(in) :: source
      integer(int32), intent(in) :: tag
      type(request_t), intent(out) :: request
      integer(int32) :: ierr

      call MPI_Irecv(data, count, MPI_DOUBLE_PRECISION, source, tag, comm%m_comm, request%m_request, ierr)
      request%is_valid = .true.
   end subroutine comm_irecv_real_dp_array_n

   subroutine comm_irecv_real_sp(comm, data, source, tag, request)
      !! Non-blocking receive of a single single-precision real
      type(comm_t), intent(in) :: comm
      real(sp), intent(out) :: data
      integer(int32), intent(in) :: source
      integer(int32), intent(in) :: tag
      type(request_t), intent(out) :: request
      integer(int32) :: ierr

      call MPI_Irecv(data, 1, MPI_REAL, source, tag, comm%m_comm, request%m_request, ierr)
      request%is_valid = .true.
   end subroutine comm_irecv_real_sp

   subroutine comm_irecv_real_sp_array(comm, data, source, tag, request)
      !! Initiates a non-blocking receive operation. The request must be
      !! waited on using wait() or test() before the buffer can be used.
      !!
      !! `data` is allocated here when it arrives unallocated, to the size
      !! the incoming message actually carries. Passing an unallocated
      !! buffer is therefore how a caller that cannot know the size asks
      !! for one, and matches what the blocking `recv` and the 2-D
      !! `irecv` already do.
      type(comm_t), intent(in) :: comm
      real(sp), allocatable, intent(inout) :: data(:)
      integer(int32), intent(in) :: source
      integer(int32), intent(in) :: tag
      type(request_t), intent(out) :: request
      integer(int32) :: ierr
      integer(int32) :: count
      integer(int32) :: msg_source, msg_tag
      type(MPI_Status) :: probe_status

      msg_source = source
      msg_tag = tag

      ! Sizing an unallocated buffer needs the message to have been matched,
      ! so probe first. That blocks until the envelope arrives, not until the
      ! data does, and the receive below is still the non-blocking one. The
      ! probed source and tag are what the receive then asks for, so that a
      ! wildcard cannot match a second, differently sized message between the
      ! two calls; for a fixed pair MPI's non-overtaking rule already gives
      ! the receive the message that was probed.
      if (.not. allocated(data)) then
         call MPI_Probe(source, tag, comm%m_comm, probe_status, ierr)
         call MPI_Get_count(probe_status, MPI_REAL, count, ierr)
         msg_source = probe_status%MPI_SOURCE
         msg_tag = probe_status%MPI_TAG
         allocate (data(count))
      end if

      call MPI_Irecv(data, size(data), MPI_REAL, msg_source, msg_tag, comm%m_comm, &
                     request%m_request, ierr)
      request%is_valid = .true.
   end subroutine comm_irecv_real_sp_array

   subroutine comm_irecv_real_sp_array_2d(comm, data, source, tag, request)
   !! Non-blocking receive of a 2D allocatable single-precision real array
      type(comm_t), intent(in) :: comm
      real(sp), intent(inout), allocatable :: data(:, :)
      integer(int32), intent(in) :: source
      integer(int32), intent(in) :: tag
      type(request_t), intent(out) :: request
      integer(int32) :: ierr, dim1, dim2

      ! Receive dimensions first (blocking - needed to allocate)
      call MPI_Recv(dim1, 1, MPI_INTEGER, source, tag, comm%m_comm, MPI_STATUS_IGNORE, ierr)
      call MPI_Recv(dim2, 1, MPI_INTEGER, source, tag, comm%m_comm, MPI_STATUS_IGNORE, ierr)

      ! Allocate array with received dimensions
      if (.not. allocated(data)) then
         allocate (data(dim1, dim2))
      end if

      ! Receive data (non-blocking)
      call MPI_Irecv(data, dim1*dim2, MPI_REAL, source, tag, comm%m_comm, request%m_request, ierr)
      request%is_valid = .true.
   end subroutine comm_irecv_real_sp_array_2d

   subroutine comm_irecv_real_sp_array_n(comm, data, count, source, tag, request)
      !! Non-blocking receive with explicit count for single-precision (for device pointers in host_data blocks)
      type(comm_t), intent(in) :: comm
      real(sp) :: data(:)
      integer(int32), intent(in) :: count
      integer(int32), intent(in) :: source
      integer(int32), intent(in) :: tag
      type(request_t), intent(out) :: request
      integer(int32) :: ierr

      call MPI_Irecv(data, count, MPI_REAL, source, tag, comm%m_comm, request%m_request, ierr)
      request%is_valid = .true.
   end subroutine comm_irecv_real_sp_array_n

   ! ========================================================================
   ! Request completion operations
   ! ========================================================================

   subroutine request_wait(request, status)
   !! Blocks until the operation associated with the request completes.
   !! The request is freed after completion.
      type(request_t), intent(inout) :: request
      type(MPI_Status), intent(out), optional :: status
      integer(int32) :: ierr

      if (.not. request%is_valid) then
         error stop "Cannot wait on null request"
      end if

      if (present(status)) then
         call MPI_Wait(request%m_request, status, ierr)
      else
         call MPI_Wait(request%m_request, MPI_STATUS_IGNORE, ierr)
      end if

      call request%free()
   end subroutine request_wait

   subroutine request_waitall(requests, statuses)
   !! Blocks until all operations in the request array complete.
   !! All requests are freed after completion.
      type(request_t), intent(inout) :: requests(:)
      type(MPI_Status), intent(out), optional :: statuses(:)
      type(MPI_Request), allocatable :: mpi_requests(:)
      type(MPI_Status), allocatable :: temp_statuses(:)
      integer(int32) :: i, count, ierr

      count = size(requests)
      allocate (mpi_requests(count))

      do i = 1, count
         if (requests(i)%is_valid) then
            mpi_requests(i) = requests(i)%m_request
         else
            mpi_requests(i) = MPI_REQUEST_NULL
         end if
      end do

      if (present(statuses)) then
         call MPI_Waitall(count, mpi_requests, statuses, ierr)
      else
         allocate (temp_statuses(count))
         call MPI_Waitall(count, mpi_requests, temp_statuses, ierr)
      end if

      do i = 1, count
         call requests(i)%free()
      end do
   end subroutine request_waitall

   subroutine request_test(request, flag, status)
      type(request_t), intent(inout) :: request
      logical, intent(out) :: flag
      type(MPI_Status), intent(out), optional :: status
      integer(int32) :: ierr

      if (.not. request%is_valid) then
         flag = .true.
         return
      end if

      if (present(status)) then
         call MPI_Test(request%m_request, flag, status, ierr)
      else
         call MPI_Test(request%m_request, flag, MPI_STATUS_IGNORE, ierr)
      end if

      if (flag) then
         call request%free()
      end if
   end subroutine request_test

   ! ========================================================================
   ! Window creation
   ! ========================================================================

   function create_win_dp_array(comm, base, win_size) result(win)
      !! Create MPI window for RMA operations
      !!
      !! Creates a window exposing local memory to remote RMA operations.
      !! Used for DDI distributed arrays.
      type(comm_t), intent(in) :: comm
      real(dp), target :: base(:)
      integer(MPI_ADDRESS_KIND), intent(in) :: win_size
      type(win_t) :: win
      integer(int32) :: ierr
      integer(int32) :: disp_unit

      disp_unit = int(storage_size(base(1))/8_int32, int32)
      call MPI_Win_create(base, win_size, disp_unit, &
                          MPI_INFO_NULL, comm%get(), win%m_win, ierr)
      win%is_valid = .true.
   end function create_win_dp_array

   function create_win_dynamic(comm) result(win)
      !! Create dynamic MPI window
      !!
      !! For windows where memory will be attached later.
      !! Useful for load balancing counters.
      type(comm_t), intent(in) :: comm
      type(win_t) :: win
      integer(int32) :: ierr

      call MPI_Win_create_dynamic(MPI_INFO_NULL, comm%get(), win%m_win, ierr)
      win%is_valid = .true.
   end function create_win_dynamic

   subroutine create_win_allocate_dp_1d(comm, length, baseptr, win)
      use iso_c_binding, only: c_ptr, c_f_pointer
      type(comm_t), intent(in) :: comm
      integer(int32), intent(in) :: length
      real(dp), pointer, intent(out) :: baseptr(:)
      type(win_t), intent(out) :: win
      type(c_ptr) :: cptr
      integer(MPI_ADDRESS_KIND) :: win_size
      integer(int32) :: disp_unit, ierr

      win_size = int(length, MPI_ADDRESS_KIND)*int(storage_size(1.0_dp)/8_int32, MPI_ADDRESS_KIND)
      disp_unit = int(storage_size(1.0_dp)/8_int32, int32)

      call MPI_Win_allocate(win_size, disp_unit, MPI_INFO_NULL, &
                            comm%get(), cptr, win%m_win, ierr)
      call c_f_pointer(cptr, baseptr, [length])
      win%is_valid = .true.
   end subroutine create_win_allocate_dp_1d

   !! Allocate window memory and create window in one call (2D array)
   !!
   !! This is more efficient than separate allocation + win_create.
   !! The baseptr is associated with the allocated memory.
   !! Memory is freed when window is finalized.
   subroutine create_win_allocate_dp_2d(comm, dim1, dim2, baseptr, win)
      use iso_c_binding, only: c_ptr, c_f_pointer
      type(comm_t), intent(in) :: comm
      integer(int32), intent(in) :: dim1, dim2
      real(dp), pointer, intent(out) :: baseptr(:, :)
      type(win_t), intent(out) :: win
      type(c_ptr) :: cptr
      integer(MPI_ADDRESS_KIND) :: win_size
      integer(int32) :: disp_unit, ierr, total_size

      total_size = dim1*dim2
      win_size = int(total_size, MPI_ADDRESS_KIND)*int(storage_size(1.0_dp)/8_int32, MPI_ADDRESS_KIND)
      disp_unit = int(storage_size(1.0_dp)/8_int32, int32)

      call MPI_Win_allocate(win_size, disp_unit, MPI_INFO_NULL, &
                            comm%get(), cptr, win%m_win, ierr)
      call c_f_pointer(cptr, baseptr, [dim1, dim2])
      win%is_valid = .true.
   end subroutine create_win_allocate_dp_2d

   !! Allocate window memory for integer64 array
   !!
   !! Used for atomic counters in dynamic load balancing.
   subroutine create_win_allocate_i64_1d(comm, length, baseptr, win)
      use iso_c_binding, only: c_ptr, c_f_pointer
      type(comm_t), intent(in) :: comm
      integer(int32), intent(in) :: length
      integer(int64), pointer, intent(out) :: baseptr(:)
      type(win_t), intent(out) :: win
      type(c_ptr) :: cptr
      integer(MPI_ADDRESS_KIND) :: win_size
      integer(int32) :: disp_unit, ierr

      win_size = int(length, MPI_ADDRESS_KIND)*int(storage_size(1_int64)/8_int32, MPI_ADDRESS_KIND)
      disp_unit = int(storage_size(1_int64)/8_int32, int32)

      call MPI_Win_allocate(win_size, disp_unit, MPI_INFO_NULL, &
                            comm%get(), cptr, win%m_win, ierr)
      call c_f_pointer(cptr, baseptr, [length])
      win%is_valid = .true.
   end subroutine create_win_allocate_i64_1d

   subroutine create_win_allocate_dp_1d_large(comm, length, baseptr, win)
      !! Allocates window memory for a double precision 1D array with an int64 length
      !!
      !! `length` is this rank's own and may be zero, in which case `baseptr`
      !! is associated with an empty array.
      use iso_c_binding, only: c_ptr, c_f_pointer
      type(comm_t), intent(in) :: comm
      integer(int64), intent(in) :: length
      real(dp), pointer, intent(out) :: baseptr(:)
      type(win_t), intent(out) :: win
      type(c_ptr) :: cptr
      integer(MPI_ADDRESS_KIND) :: win_size
      integer(int32) :: disp_unit, ierr

      disp_unit = int(storage_size(1.0_dp)/8_int32, int32)
      win_size = int(length, MPI_ADDRESS_KIND)*int(disp_unit, MPI_ADDRESS_KIND)

      call MPI_Win_allocate(win_size, disp_unit, MPI_INFO_NULL, &
                            comm%get(), cptr, win%m_win, ierr)
      if (length > 0_int64) then
         call c_f_pointer(cptr, baseptr, [length])
      else
         baseptr => empty_dp
      end if
      win%is_valid = .true.
   end subroutine create_win_allocate_dp_1d_large

   subroutine create_win_allocate_i64_1d_large(comm, length, baseptr, win)
      !! Allocates window memory for an int64 1D array with an int64 length
      !!
      !! `length` is this rank's own and may be zero, in which case `baseptr`
      !! is associated with an empty array.
      use iso_c_binding, only: c_ptr, c_f_pointer
      type(comm_t), intent(in) :: comm
      integer(int64), intent(in) :: length
      integer(int64), pointer, intent(out) :: baseptr(:)
      type(win_t), intent(out) :: win
      type(c_ptr) :: cptr
      integer(MPI_ADDRESS_KIND) :: win_size
      integer(int32) :: disp_unit, ierr

      disp_unit = int(storage_size(1_int64)/8_int32, int32)
      win_size = int(length, MPI_ADDRESS_KIND)*int(disp_unit, MPI_ADDRESS_KIND)

      call MPI_Win_allocate(win_size, disp_unit, MPI_INFO_NULL, &
                            comm%get(), cptr, win%m_win, ierr)
      if (length > 0_int64) then
         call c_f_pointer(cptr, baseptr, [length])
      else
         baseptr => empty_i64
      end if
      win%is_valid = .true.
   end subroutine create_win_allocate_i64_1d_large

   !! Allocate window memory for single precision array
   subroutine create_win_allocate_sp_1d(comm, length, baseptr, win)
      use iso_c_binding, only: c_ptr, c_f_pointer
      type(comm_t), intent(in) :: comm
      integer(int32), intent(in) :: length
      real(sp), pointer, intent(out) :: baseptr(:)
      type(win_t), intent(out) :: win
      type(c_ptr) :: cptr
      integer(MPI_ADDRESS_KIND) :: win_size
      integer(int32) :: disp_unit, ierr

      win_size = int(length, MPI_ADDRESS_KIND)*int(storage_size(1.0_sp)/8_int32, MPI_ADDRESS_KIND)
      disp_unit = int(storage_size(1.0_sp)/8_int32, int32)

      call MPI_Win_allocate(win_size, disp_unit, MPI_INFO_NULL, &
                            comm%get(), cptr, win%m_win, ierr)
      call c_f_pointer(cptr, baseptr, [length])
      win%is_valid = .true.
   end subroutine create_win_allocate_sp_1d

   !! Allocate window memory for integer32 array
   subroutine create_win_allocate_i32_1d(comm, length, baseptr, win)
      use iso_c_binding, only: c_ptr, c_f_pointer
      type(comm_t), intent(in) :: comm
      integer(int32), intent(in) :: length
      integer(int32), pointer, intent(out) :: baseptr(:)
      type(win_t), intent(out) :: win
      type(c_ptr) :: cptr
      integer(MPI_ADDRESS_KIND) :: win_size
      integer(int32) :: disp_unit, ierr

      win_size = int(length, MPI_ADDRESS_KIND)*int(storage_size(1_int32)/8_int32, MPI_ADDRESS_KIND)
      disp_unit = int(storage_size(1_int32)/8_int32, int32)

      call MPI_Win_allocate(win_size, disp_unit, MPI_INFO_NULL, &
                            comm%get(), cptr, win%m_win, ierr)
      call c_f_pointer(cptr, baseptr, [length])
      win%is_valid = .true.
   end subroutine create_win_allocate_i32_1d

#ifndef PIC_VAPAA
   subroutine shared_window_alloc(comm, full_bytes, disp_unit, cptr, win)
      !! Shared-window allocation common to every `win_allocate_shared` type
      !!
      !! Rank 0 of `comm` asks MPI for `full_bytes`, all others for nothing, and
      !! then every rank asks where rank 0's segment starts. `cptr` comes back
      !! as that address, valid on the calling rank. With nothing allocated the
      !! address is meaningless; the callers do not use it then.
      use iso_c_binding, only: c_ptr
      type(comm_t), intent(in) :: comm
      integer(MPI_ADDRESS_KIND), intent(in) :: full_bytes
      integer(int32), intent(in) :: disp_unit
      type(c_ptr), intent(out) :: cptr
      type(win_t), intent(inout) :: win
      integer(MPI_ADDRESS_KIND) :: my_bytes, query_bytes
      integer(int32) :: ierr
      integer :: query_unit

      my_bytes = 0_MPI_ADDRESS_KIND
      if (comm%rank() == 0) my_bytes = full_bytes

      call MPI_Win_allocate_shared(my_bytes, disp_unit, MPI_INFO_NULL, &
                                   comm%get(), cptr, win%m_win, ierr)
      win%is_valid = .true.
      call MPI_Win_shared_query(win%m_win, 0, query_bytes, query_unit, cptr, ierr)
      ! MPI_Win_sync is only valid inside a passive-target epoch, so open one
      ! for the life of the window; win_finalize closes it.
      call MPI_Win_lock_all(0, win%m_win, ierr)
      win%is_shared = .true.
   end subroutine shared_window_alloc

   subroutine create_win_allocate_shared_dp_1d(comm, length, baseptr, win)
      !! Allocate a node-shared window holding a real(dp) 1D array of `length` elements
      !!
      !! Collective over `comm`, which must be a SINGLE-NODE communicator, e.g.
      !! from `comm_t%split`; a communicator spanning nodes aborts inside MPI.
      !! Rank 0 of `comm` requests the whole array and every other rank requests
      !! 0 bytes; then every rank queries rank 0's segment, so `baseptr` points
      !! at the SAME memory on all ranks. Sizes are `integer(int64)`: the
      !! element count may exceed 2**31-1.
      !!
      !! The caller's pointer must itself be declared `contiguous`, otherwise
      !! this generic does not resolve. Open MPI backs the segment with a file
      !! in /dev/shm, so the node's tmpfs must be large enough for it.
      !!
      !! The window holds a passive-target epoch (`MPI_Win_lock_all`) from here
      !! to `finalize`, which is what makes `win%sync()` legal. To publish
      !! stores: the writer calls `win%sync()`, all ranks barrier on `comm`,
      !! and each reader calls `win%sync()` before reading. A barrier alone is
      !! not enough on weakly ordered hardware.
      !!
      !! A zero element count is legal. `baseptr` is then associated with a
      !! zero-size array and the window is still created, so the collective
      !! calls match on every rank. A negative extent is an error stop.
      !!
      !! Free with `win%finalize()`, which is collective and releases the
      !! memory. `baseptr` is not touched by it: nullify it afterwards.
      use iso_c_binding, only: c_ptr, c_f_pointer
      type(comm_t), intent(in) :: comm
      integer(int64), intent(in) :: length
      real(dp), pointer, contiguous, intent(out) :: baseptr(:)
      type(win_t), intent(out) :: win
      type(c_ptr) :: cptr
      integer(MPI_ADDRESS_KIND) :: full_bytes
      integer(int32) :: disp_unit

      if (length < 0) error stop "pic_mpi: win_allocate_shared: negative extent"

      disp_unit = int(storage_size(1.0_dp)/8_int32, int32)
      full_bytes = int(length, MPI_ADDRESS_KIND)*int(disp_unit, MPI_ADDRESS_KIND)

      call shared_window_alloc(comm, full_bytes, disp_unit, cptr, win)
      if (full_bytes == 0_MPI_ADDRESS_KIND) then
         baseptr => empty_dp
      else
         call c_f_pointer(cptr, baseptr, [length])
      end if
   end subroutine create_win_allocate_shared_dp_1d

   subroutine create_win_allocate_shared_dp_2d(comm, dim1, dim2, baseptr, win)
      !! Allocate a node-shared window holding a real(dp) 2D array of `dim1` x `dim2` elements
      !!
      !! Collective over `comm`, which must be a SINGLE-NODE communicator, e.g.
      !! from `comm_t%split`; a communicator spanning nodes aborts inside MPI.
      !! Rank 0 of `comm` requests the whole array and every other rank requests
      !! 0 bytes; then every rank queries rank 0's segment, so `baseptr` points
      !! at the SAME memory on all ranks. Sizes are `integer(int64)`: the
      !! element count may exceed 2**31-1.
      !!
      !! The caller's pointer must itself be declared `contiguous`, otherwise
      !! this generic does not resolve. Open MPI backs the segment with a file
      !! in /dev/shm, so the node's tmpfs must be large enough for it.
      !!
      !! The window holds a passive-target epoch (`MPI_Win_lock_all`) from here
      !! to `finalize`, which is what makes `win%sync()` legal. To publish
      !! stores: the writer calls `win%sync()`, all ranks barrier on `comm`,
      !! and each reader calls `win%sync()` before reading. A barrier alone is
      !! not enough on weakly ordered hardware.
      !!
      !! A zero element count is legal. `baseptr` is then associated with a
      !! zero-size array and the window is still created, so the collective
      !! calls match on every rank. A negative extent is an error stop.
      !!
      !! Free with `win%finalize()`, which is collective and releases the
      !! memory. `baseptr` is not touched by it: nullify it afterwards.
      use iso_c_binding, only: c_ptr, c_f_pointer
      type(comm_t), intent(in) :: comm
      integer(int64), intent(in) :: dim1, dim2
      real(dp), pointer, contiguous, intent(out) :: baseptr(:, :)
      type(win_t), intent(out) :: win
      type(c_ptr) :: cptr
      integer(MPI_ADDRESS_KIND) :: full_bytes
      integer(int32) :: disp_unit

      if (dim1 < 0 .or. dim2 < 0) error stop "pic_mpi: win_allocate_shared: negative extent"

      disp_unit = int(storage_size(1.0_dp)/8_int32, int32)
      full_bytes = int(dim1*dim2, MPI_ADDRESS_KIND)*int(disp_unit, MPI_ADDRESS_KIND)

      call shared_window_alloc(comm, full_bytes, disp_unit, cptr, win)
      if (full_bytes == 0_MPI_ADDRESS_KIND) then
         baseptr(1:dim1, 1:dim2) => empty_dp
      else
         call c_f_pointer(cptr, baseptr, [dim1, dim2])
      end if
   end subroutine create_win_allocate_shared_dp_2d

   subroutine create_win_allocate_shared_sp_1d(comm, length, baseptr, win)
      !! Allocate a node-shared window holding a real(sp) 1D array of `length` elements
      !!
      !! Collective over `comm`, which must be a SINGLE-NODE communicator, e.g.
      !! from `comm_t%split`; a communicator spanning nodes aborts inside MPI.
      !! Rank 0 of `comm` requests the whole array and every other rank requests
      !! 0 bytes; then every rank queries rank 0's segment, so `baseptr` points
      !! at the SAME memory on all ranks. Sizes are `integer(int64)`: the
      !! element count may exceed 2**31-1.
      !!
      !! The caller's pointer must itself be declared `contiguous`, otherwise
      !! this generic does not resolve. Open MPI backs the segment with a file
      !! in /dev/shm, so the node's tmpfs must be large enough for it.
      !!
      !! The window holds a passive-target epoch (`MPI_Win_lock_all`) from here
      !! to `finalize`, which is what makes `win%sync()` legal. To publish
      !! stores: the writer calls `win%sync()`, all ranks barrier on `comm`,
      !! and each reader calls `win%sync()` before reading. A barrier alone is
      !! not enough on weakly ordered hardware.
      !!
      !! A zero element count is legal. `baseptr` is then associated with a
      !! zero-size array and the window is still created, so the collective
      !! calls match on every rank. A negative extent is an error stop.
      !!
      !! Free with `win%finalize()`, which is collective and releases the
      !! memory. `baseptr` is not touched by it: nullify it afterwards.
      use iso_c_binding, only: c_ptr, c_f_pointer
      type(comm_t), intent(in) :: comm
      integer(int64), intent(in) :: length
      real(sp), pointer, contiguous, intent(out) :: baseptr(:)
      type(win_t), intent(out) :: win
      type(c_ptr) :: cptr
      integer(MPI_ADDRESS_KIND) :: full_bytes
      integer(int32) :: disp_unit

      if (length < 0) error stop "pic_mpi: win_allocate_shared: negative extent"

      disp_unit = int(storage_size(1.0_sp)/8_int32, int32)
      full_bytes = int(length, MPI_ADDRESS_KIND)*int(disp_unit, MPI_ADDRESS_KIND)

      call shared_window_alloc(comm, full_bytes, disp_unit, cptr, win)
      if (full_bytes == 0_MPI_ADDRESS_KIND) then
         baseptr => empty_sp
      else
         call c_f_pointer(cptr, baseptr, [length])
      end if
   end subroutine create_win_allocate_shared_sp_1d

   subroutine create_win_allocate_shared_i32_1d(comm, length, baseptr, win)
      !! Allocate a node-shared window holding a integer(int32) 1D array of `length` elements
      !!
      !! Collective over `comm`, which must be a SINGLE-NODE communicator, e.g.
      !! from `comm_t%split`; a communicator spanning nodes aborts inside MPI.
      !! Rank 0 of `comm` requests the whole array and every other rank requests
      !! 0 bytes; then every rank queries rank 0's segment, so `baseptr` points
      !! at the SAME memory on all ranks. Sizes are `integer(int64)`: the
      !! element count may exceed 2**31-1.
      !!
      !! The caller's pointer must itself be declared `contiguous`, otherwise
      !! this generic does not resolve. Open MPI backs the segment with a file
      !! in /dev/shm, so the node's tmpfs must be large enough for it.
      !!
      !! The window holds a passive-target epoch (`MPI_Win_lock_all`) from here
      !! to `finalize`, which is what makes `win%sync()` legal. To publish
      !! stores: the writer calls `win%sync()`, all ranks barrier on `comm`,
      !! and each reader calls `win%sync()` before reading. A barrier alone is
      !! not enough on weakly ordered hardware.
      !!
      !! A zero element count is legal. `baseptr` is then associated with a
      !! zero-size array and the window is still created, so the collective
      !! calls match on every rank. A negative extent is an error stop.
      !!
      !! Free with `win%finalize()`, which is collective and releases the
      !! memory. `baseptr` is not touched by it: nullify it afterwards.
      use iso_c_binding, only: c_ptr, c_f_pointer
      type(comm_t), intent(in) :: comm
      integer(int64), intent(in) :: length
      integer(int32), pointer, contiguous, intent(out) :: baseptr(:)
      type(win_t), intent(out) :: win
      type(c_ptr) :: cptr
      integer(MPI_ADDRESS_KIND) :: full_bytes
      integer(int32) :: disp_unit

      if (length < 0) error stop "pic_mpi: win_allocate_shared: negative extent"

      disp_unit = int(storage_size(1_int32)/8_int32, int32)
      full_bytes = int(length, MPI_ADDRESS_KIND)*int(disp_unit, MPI_ADDRESS_KIND)

      call shared_window_alloc(comm, full_bytes, disp_unit, cptr, win)
      if (full_bytes == 0_MPI_ADDRESS_KIND) then
         baseptr => empty_i32
      else
         call c_f_pointer(cptr, baseptr, [length])
      end if
   end subroutine create_win_allocate_shared_i32_1d

   subroutine create_win_allocate_shared_i64_1d(comm, length, baseptr, win)
      !! Allocate a node-shared window holding a integer(int64) 1D array of `length` elements
      !!
      !! Collective over `comm`, which must be a SINGLE-NODE communicator, e.g.
      !! from `comm_t%split`; a communicator spanning nodes aborts inside MPI.
      !! Rank 0 of `comm` requests the whole array and every other rank requests
      !! 0 bytes; then every rank queries rank 0's segment, so `baseptr` points
      !! at the SAME memory on all ranks. Sizes are `integer(int64)`: the
      !! element count may exceed 2**31-1.
      !!
      !! The caller's pointer must itself be declared `contiguous`, otherwise
      !! this generic does not resolve. Open MPI backs the segment with a file
      !! in /dev/shm, so the node's tmpfs must be large enough for it.
      !!
      !! The window holds a passive-target epoch (`MPI_Win_lock_all`) from here
      !! to `finalize`, which is what makes `win%sync()` legal. To publish
      !! stores: the writer calls `win%sync()`, all ranks barrier on `comm`,
      !! and each reader calls `win%sync()` before reading. A barrier alone is
      !! not enough on weakly ordered hardware.
      !!
      !! A zero element count is legal. `baseptr` is then associated with a
      !! zero-size array and the window is still created, so the collective
      !! calls match on every rank. A negative extent is an error stop.
      !!
      !! Free with `win%finalize()`, which is collective and releases the
      !! memory. `baseptr` is not touched by it: nullify it afterwards.
      use iso_c_binding, only: c_ptr, c_f_pointer
      type(comm_t), intent(in) :: comm
      integer(int64), intent(in) :: length
      integer(int64), pointer, contiguous, intent(out) :: baseptr(:)
      type(win_t), intent(out) :: win
      type(c_ptr) :: cptr
      integer(MPI_ADDRESS_KIND) :: full_bytes
      integer(int32) :: disp_unit

      if (length < 0) error stop "pic_mpi: win_allocate_shared: negative extent"

      disp_unit = int(storage_size(1_int64)/8_int32, int32)
      full_bytes = int(length, MPI_ADDRESS_KIND)*int(disp_unit, MPI_ADDRESS_KIND)

      call shared_window_alloc(comm, full_bytes, disp_unit, cptr, win)
      if (full_bytes == 0_MPI_ADDRESS_KIND) then
         baseptr => empty_i64
      else
         call c_f_pointer(cptr, baseptr, [length])
      end if
   end subroutine create_win_allocate_shared_i64_1d
#endif

   ! ========================================================================
   ! Window query methods
   ! ========================================================================

   pure function win_is_null(this) result(is_null)
      class(win_t), intent(in) :: this
      logical :: is_null
      is_null = .not. this%is_valid
   end function win_is_null

   function win_get_handle(this) result(mpi_win_out)
      class(win_t), intent(in) :: this
      type(MPI_Win) :: mpi_win_out

      if (.not. this%is_valid) then
         error stop "Cannot get MPI_Win from null window"
      end if
      mpi_win_out = this%m_win
   end function win_get_handle

   ! ========================================================================
   ! Synchronization
   ! ========================================================================

   !! Fence synchronization for active target RMA
   !!
   !! Completes all pending RMA operations.
   !! Use before/after Get/Put/Accumulate operations.
   subroutine win_fence(this, assert)
      class(win_t), intent(in) :: this
      integer(int32), intent(in), optional :: assert
      integer(int32) :: ierr, assert_val

      if (present(assert)) then
         assert_val = assert
      else
         assert_val = 0_int32
      end if

      call MPI_Win_fence(assert_val, this%m_win, ierr)
   end subroutine win_fence

   !! Lock window for passive target RMA
   !!
   !! Begins RMA access epoch for specified target rank.
   !! Must be paired with unlock.
   subroutine win_lock(this, rank, lock_type)
      class(win_t), intent(in) :: this
      integer(int32), intent(in) :: rank
      integer(int32), intent(in), optional :: lock_type
      integer(int32) :: ierr, ltype

      if (present(lock_type)) then
         ltype = lock_type
      else
         ltype = MPI_LOCK_SHARED
      end if

      call MPI_Win_lock(ltype, rank, 0_int32, this%m_win, ierr)
   end subroutine win_lock

   !! Unlock window for passive target RMA
   subroutine win_unlock(this, rank)
      class(win_t), intent(in) :: this
      integer(int32), intent(in) :: rank
      integer(int32) :: ierr

      call MPI_Win_unlock(rank, this%m_win, ierr)
   end subroutine win_unlock

   !! Lock window on all ranks for passive target RMA
   !!
   !! Begins RMA access epoch for all ranks simultaneously.
   !! More efficient than individual locks when accessing multiple ranks.
   !! Must be paired with unlock_all.
   subroutine win_lock_all(this, assert)
      class(win_t), intent(in) :: this
      integer(int32), intent(in), optional :: assert
      integer(int32) :: ierr, assert_val

      if (present(assert)) then
         assert_val = assert
      else
         assert_val = 0_int32
      end if

      call MPI_Win_lock_all(assert_val, this%m_win, ierr)
   end subroutine win_lock_all

   !! Unlock window on all ranks for passive target RMA
   subroutine win_unlock_all(this)
      class(win_t), intent(in) :: this
      integer(int32) :: ierr

      call MPI_Win_unlock_all(this%m_win, ierr)
   end subroutine win_unlock_all

#ifndef PIC_VAPAA
   subroutine win_sync(this)
      !! Synchronise the private and public copies of the window (MPI_Win_sync)
      !!
      !! The memory barrier a shared window needs: stores made through a
      !! `win_allocate_shared` pointer are visible to another rank only after
      !! the writer calls `sync`, the ranks synchronise (a barrier on the node
      !! communicator), and the reader calls `sync`. A barrier alone does not
      !! order memory on weakly ordered hardware such as ARM. MPI requires a
      !! passive-target epoch, which `win_allocate_shared` opens for you; on a
      !! window from `win_allocate` or `win_create` call `lock_all` first.
      class(win_t), intent(in) :: this
      integer(int32) :: ierr

      call MPI_Win_sync(this%m_win, ierr)
   end subroutine win_sync
#endif

   !! Flush pending RMA operations to a specific rank
   !!
   !! Ensures all RMA operations to target rank have completed.
   !! Use within lock_all/unlock_all epoch.
   subroutine win_flush(this, rank)
      class(win_t), intent(in) :: this
      integer(int32), intent(in) :: rank
      integer(int32) :: ierr

      call MPI_Win_flush(rank, this%m_win, ierr)
   end subroutine win_flush

   !! Flush pending RMA operations to all ranks
   !!
   !! Ensures all RMA operations to all ranks have completed.
   !! Use within lock_all/unlock_all epoch.
   subroutine win_flush_all(this)
      class(win_t), intent(in) :: this
      integer(int32) :: ierr

      call MPI_Win_flush_all(this%m_win, ierr)
   end subroutine win_flush_all

   ! ========================================================================
   ! RMA Get/Put/Accumulate operations
   ! ========================================================================

   !! Get data from remote window
   !!
   !! Retrieves data from target rank's window into local buffer.
   !! Must be called between fence or lock/unlock pairs.
   subroutine win_get_dp(this, target_rank, target_disp, count, buffer)
      class(win_t), intent(in) :: this
      integer(int32), intent(in) :: target_rank
      integer(MPI_ADDRESS_KIND), intent(in) :: target_disp
      integer(int32), intent(in) :: count
      real(dp), intent(out) :: buffer(*)
      integer(int32) :: ierr

      call MPI_Get(buffer, count, MPI_DOUBLE_PRECISION, &
                   target_rank, target_disp, count, MPI_DOUBLE_PRECISION, &
                   this%m_win, ierr)
   end subroutine win_get_dp

   !! Put data to remote window
   !!
   !! Sends data from local buffer to target rank's window.
   !! Must be called between fence or lock/unlock pairs.
   subroutine win_put_dp(this, target_rank, target_disp, count, buffer)
      class(win_t), intent(in) :: this
      integer(int32), intent(in) :: target_rank
      integer(MPI_ADDRESS_KIND), intent(in) :: target_disp
      integer(int32), intent(in) :: count
      real(dp), intent(in) :: buffer(*)
      integer(int32) :: ierr

      call MPI_Put(buffer, count, MPI_DOUBLE_PRECISION, &
                   target_rank, target_disp, count, MPI_DOUBLE_PRECISION, &
                   this%m_win, ierr)
   end subroutine win_put_dp

   !! Non-blocking get data from remote window
   !!
   !! Retrieves data from target rank's window into local buffer.
   !! Returns a request handle for later completion via wait().
   !! Must be called between lock_all/unlock_all pairs.
   subroutine win_rget_dp(this, target_rank, target_disp, count, buffer, request)
      class(win_t), intent(in) :: this
      integer(int32), intent(in) :: target_rank
      integer(MPI_ADDRESS_KIND), intent(in) :: target_disp
      integer(int32), intent(in) :: count
      real(dp), intent(out) :: buffer(*)
      type(request_t), intent(out) :: request
      integer(int32) :: ierr

      call MPI_Rget(buffer, count, MPI_DOUBLE_PRECISION, &
                    target_rank, target_disp, count, MPI_DOUBLE_PRECISION, &
                    this%m_win, request%m_request, ierr)
      request%is_valid = .true.
   end subroutine win_rget_dp

   !! Non-blocking put data to remote window
   !!
   !! Sends data from local buffer to target rank's window.
   !! Returns a request handle for later completion via wait().
   !! Must be called between lock_all/unlock_all pairs.
   subroutine win_rput_dp(this, target_rank, target_disp, count, buffer, request)
      class(win_t), intent(in) :: this
      integer(int32), intent(in) :: target_rank
      integer(MPI_ADDRESS_KIND), intent(in) :: target_disp
      integer(int32), intent(in) :: count
      real(dp), intent(in) :: buffer(*)
      type(request_t), intent(out) :: request
      integer(int32) :: ierr

      call MPI_Rput(buffer, count, MPI_DOUBLE_PRECISION, &
                    target_rank, target_disp, count, MPI_DOUBLE_PRECISION, &
                    this%m_win, request%m_request, ierr)
      request%is_valid = .true.
   end subroutine win_rput_dp

   !! Accumulate data to remote window
   !!
   !! Atomically adds local buffer to target rank's window.
   !! Critical for DDI_ACC (Fock matrix accumulation).
   subroutine win_accumulate_dp(this, target_rank, target_disp, count, buffer, op)
      class(win_t), intent(in) :: this
      integer(int32), intent(in) :: target_rank
      integer(MPI_ADDRESS_KIND), intent(in) :: target_disp
      integer(int32), intent(in) :: count
      real(dp), intent(in) :: buffer(*)
      type(MPI_Op), intent(in), optional :: op
      type(MPI_Op) :: op_used
      integer(int32) :: ierr

      if (present(op)) then
         op_used = op
      else
         op_used = MPI_SUM
      end if

      call MPI_Accumulate(buffer, count, MPI_DOUBLE_PRECISION, &
                          target_rank, target_disp, count, MPI_DOUBLE_PRECISION, &
                          op_used, this%m_win, ierr)
   end subroutine win_accumulate_dp

   ! ========================================================================
   ! Single precision (sp) RMA operations
   ! ========================================================================

   subroutine win_get_sp(this, target_rank, target_disp, count, buffer)
      class(win_t), intent(in) :: this
      integer(int32), intent(in) :: target_rank
      integer(MPI_ADDRESS_KIND), intent(in) :: target_disp
      integer(int32), intent(in) :: count
      real(sp), intent(out) :: buffer(*)
      integer(int32) :: ierr

      call MPI_Get(buffer, count, MPI_REAL, &
                   target_rank, target_disp, count, MPI_REAL, &
                   this%m_win, ierr)
   end subroutine win_get_sp

   subroutine win_put_sp(this, target_rank, target_disp, count, buffer)
      class(win_t), intent(in) :: this
      integer(int32), intent(in) :: target_rank
      integer(MPI_ADDRESS_KIND), intent(in) :: target_disp
      integer(int32), intent(in) :: count
      real(sp), intent(in) :: buffer(*)
      integer(int32) :: ierr

      call MPI_Put(buffer, count, MPI_REAL, &
                   target_rank, target_disp, count, MPI_REAL, &
                   this%m_win, ierr)
   end subroutine win_put_sp

   subroutine win_rget_sp(this, target_rank, target_disp, count, buffer, request)
      class(win_t), intent(in) :: this
      integer(int32), intent(in) :: target_rank
      integer(MPI_ADDRESS_KIND), intent(in) :: target_disp
      integer(int32), intent(in) :: count
      real(sp), intent(out) :: buffer(*)
      type(request_t), intent(out) :: request
      integer(int32) :: ierr

      call MPI_Rget(buffer, count, MPI_REAL, &
                    target_rank, target_disp, count, MPI_REAL, &
                    this%m_win, request%m_request, ierr)
      request%is_valid = .true.
   end subroutine win_rget_sp

   subroutine win_rput_sp(this, target_rank, target_disp, count, buffer, request)
      class(win_t), intent(in) :: this
      integer(int32), intent(in) :: target_rank
      integer(MPI_ADDRESS_KIND), intent(in) :: target_disp
      integer(int32), intent(in) :: count
      real(sp), intent(in) :: buffer(*)
      type(request_t), intent(out) :: request
      integer(int32) :: ierr

      call MPI_Rput(buffer, count, MPI_REAL, &
                    target_rank, target_disp, count, MPI_REAL, &
                    this%m_win, request%m_request, ierr)
      request%is_valid = .true.
   end subroutine win_rput_sp

   subroutine win_accumulate_sp(this, target_rank, target_disp, count, buffer, op)
      class(win_t), intent(in) :: this
      integer(int32), intent(in) :: target_rank
      integer(MPI_ADDRESS_KIND), intent(in) :: target_disp
      integer(int32), intent(in) :: count
      real(sp), intent(in) :: buffer(*)
      type(MPI_Op), intent(in), optional :: op
      type(MPI_Op) :: op_used
      integer(int32) :: ierr

      if (present(op)) then
         op_used = op
      else
         op_used = MPI_SUM
      end if

      call MPI_Accumulate(buffer, count, MPI_REAL, &
                          target_rank, target_disp, count, MPI_REAL, &
                          op_used, this%m_win, ierr)
   end subroutine win_accumulate_sp

   ! ========================================================================
   ! Integer32 (i32) RMA operations
   ! ========================================================================

   subroutine win_get_i32(this, target_rank, target_disp, count, buffer)
      class(win_t), intent(in) :: this
      integer(int32), intent(in) :: target_rank
      integer(MPI_ADDRESS_KIND), intent(in) :: target_disp
      integer(int32), intent(in) :: count
      integer(int32), intent(out) :: buffer(*)
      integer(int32) :: ierr

      call MPI_Get(buffer, count, MPI_INTEGER, &
                   target_rank, target_disp, count, MPI_INTEGER, &
                   this%m_win, ierr)
   end subroutine win_get_i32

   subroutine win_put_i32(this, target_rank, target_disp, count, buffer)
      class(win_t), intent(in) :: this
      integer(int32), intent(in) :: target_rank
      integer(MPI_ADDRESS_KIND), intent(in) :: target_disp
      integer(int32), intent(in) :: count
      integer(int32), intent(in) :: buffer(*)
      integer(int32) :: ierr

      call MPI_Put(buffer, count, MPI_INTEGER, &
                   target_rank, target_disp, count, MPI_INTEGER, &
                   this%m_win, ierr)
   end subroutine win_put_i32

   subroutine win_rget_i32(this, target_rank, target_disp, count, buffer, request)
      class(win_t), intent(in) :: this
      integer(int32), intent(in) :: target_rank
      integer(MPI_ADDRESS_KIND), intent(in) :: target_disp
      integer(int32), intent(in) :: count
      integer(int32), intent(out) :: buffer(*)
      type(request_t), intent(out) :: request
      integer(int32) :: ierr

      call MPI_Rget(buffer, count, MPI_INTEGER, &
                    target_rank, target_disp, count, MPI_INTEGER, &
                    this%m_win, request%m_request, ierr)
      request%is_valid = .true.
   end subroutine win_rget_i32

   subroutine win_rput_i32(this, target_rank, target_disp, count, buffer, request)
      class(win_t), intent(in) :: this
      integer(int32), intent(in) :: target_rank
      integer(MPI_ADDRESS_KIND), intent(in) :: target_disp
      integer(int32), intent(in) :: count
      integer(int32), intent(in) :: buffer(*)
      type(request_t), intent(out) :: request
      integer(int32) :: ierr

      call MPI_Rput(buffer, count, MPI_INTEGER, &
                    target_rank, target_disp, count, MPI_INTEGER, &
                    this%m_win, request%m_request, ierr)
      request%is_valid = .true.
   end subroutine win_rput_i32

   subroutine win_accumulate_i32(this, target_rank, target_disp, count, buffer, op)
      class(win_t), intent(in) :: this
      integer(int32), intent(in) :: target_rank
      integer(MPI_ADDRESS_KIND), intent(in) :: target_disp
      integer(int32), intent(in) :: count
      integer(int32), intent(in) :: buffer(*)
      type(MPI_Op), intent(in), optional :: op
      type(MPI_Op) :: op_used
      integer(int32) :: ierr

      if (present(op)) then
         op_used = op
      else
         op_used = MPI_SUM
      end if

      call MPI_Accumulate(buffer, count, MPI_INTEGER, &
                          target_rank, target_disp, count, MPI_INTEGER, &
                          op_used, this%m_win, ierr)
   end subroutine win_accumulate_i32

   ! ========================================================================
   ! Integer64 (i64) RMA operations
   ! ========================================================================

   subroutine win_get_i64(this, target_rank, target_disp, count, buffer)
      class(win_t), intent(in) :: this
      integer(int32), intent(in) :: target_rank
      integer(MPI_ADDRESS_KIND), intent(in) :: target_disp
      integer(int32), intent(in) :: count
      integer(int64), intent(out) :: buffer(*)
      integer(int32) :: ierr

      call MPI_Get(buffer, count, MPI_INTEGER8, &
                   target_rank, target_disp, count, MPI_INTEGER8, &
                   this%m_win, ierr)
   end subroutine win_get_i64

   subroutine win_put_i64(this, target_rank, target_disp, count, buffer)
      class(win_t), intent(in) :: this
      integer(int32), intent(in) :: target_rank
      integer(MPI_ADDRESS_KIND), intent(in) :: target_disp
      integer(int32), intent(in) :: count
      integer(int64), intent(in) :: buffer(*)
      integer(int32) :: ierr

      call MPI_Put(buffer, count, MPI_INTEGER8, &
                   target_rank, target_disp, count, MPI_INTEGER8, &
                   this%m_win, ierr)
   end subroutine win_put_i64

   subroutine win_rget_i64(this, target_rank, target_disp, count, buffer, request)
      class(win_t), intent(in) :: this
      integer(int32), intent(in) :: target_rank
      integer(MPI_ADDRESS_KIND), intent(in) :: target_disp
      integer(int32), intent(in) :: count
      integer(int64), intent(out) :: buffer(*)
      type(request_t), intent(out) :: request
      integer(int32) :: ierr

      call MPI_Rget(buffer, count, MPI_INTEGER8, &
                    target_rank, target_disp, count, MPI_INTEGER8, &
                    this%m_win, request%m_request, ierr)
      request%is_valid = .true.
   end subroutine win_rget_i64

   subroutine win_rput_i64(this, target_rank, target_disp, count, buffer, request)
      class(win_t), intent(in) :: this
      integer(int32), intent(in) :: target_rank
      integer(MPI_ADDRESS_KIND), intent(in) :: target_disp
      integer(int32), intent(in) :: count
      integer(int64), intent(in) :: buffer(*)
      type(request_t), intent(out) :: request
      integer(int32) :: ierr

      call MPI_Rput(buffer, count, MPI_INTEGER8, &
                    target_rank, target_disp, count, MPI_INTEGER8, &
                    this%m_win, request%m_request, ierr)
      request%is_valid = .true.
   end subroutine win_rput_i64

   subroutine win_accumulate_i64(this, target_rank, target_disp, count, buffer, op)
      class(win_t), intent(in) :: this
      integer(int32), intent(in) :: target_rank
      integer(MPI_ADDRESS_KIND), intent(in) :: target_disp
      integer(int32), intent(in) :: count
      integer(int64), intent(in) :: buffer(*)
      type(MPI_Op), intent(in), optional :: op
      type(MPI_Op) :: op_used
      integer(int32) :: ierr

      if (present(op)) then
         op_used = op
      else
         op_used = MPI_SUM
      end if

      call MPI_Accumulate(buffer, count, MPI_INTEGER8, &
                          target_rank, target_disp, count, MPI_INTEGER8, &
                          op_used, this%m_win, ierr)
   end subroutine win_accumulate_i64

   !! Atomic fetch-and-add for load balancing
   !!
   !! Atomically increments remote counter and returns old value.
   !! Used for DDI_DLBNEXT (dynamic load balancing).
   subroutine win_fetch_and_add_i64(this, target_rank, target_disp, value, result)
      class(win_t), intent(in) :: this
      integer(int32), intent(in) :: target_rank
      integer(MPI_ADDRESS_KIND), intent(in) :: target_disp
      integer(int64), intent(in) :: value
      integer(int64), intent(out) :: result
      integer(int32) :: ierr

      call MPI_Fetch_and_op(value, result, MPI_INTEGER8, &
                            target_rank, target_disp, MPI_SUM, this%m_win, ierr)
   end subroutine win_fetch_and_add_i64

#ifndef PIC_VAPAA
   subroutine win_get_dp_patch(this, target_rank, target_disp, nrow, ncol, target_ld, buffer)
      !! Gets an nrow by ncol patch from a matrix stored in the target's window
      !!
      !! `target_disp` is the 0-based displacement of the patch's first element
      !! and `target_ld` the leading dimension of the matrix it is part of.
      !! `buffer` holds the patch without gaps, column by column, and must not
      !! be read before the operation is completed, for example by `flush`.
      !! The patch may hold more elements than an MPI count does.
      class(win_t), intent(in) :: this
      integer(int32), intent(in) :: target_rank
      integer(MPI_ADDRESS_KIND), intent(in) :: target_disp
      integer(int64), intent(in) :: nrow, ncol, target_ld
      real(dp), intent(out) :: buffer(*)
      type(MPI_Datatype) :: patch_type
      integer(MPI_ADDRESS_KIND) :: disp
      integer(int64) :: nseg, seglen, iseg, first, last, batch, jcol, n
      integer(int32) :: ierr

      if (nrow <= 0_int64 .or. ncol <= 0_int64) return

      if (nrow == target_ld .or. ncol == 1_int64 .or. nrow > max_chunk) then
         ! Contiguous on both sides, as a whole or column by column
         if (nrow == target_ld) then
            nseg = 1_int64
            seglen = nrow*ncol
         else
            nseg = ncol
            seglen = nrow
         end if
         do iseg = 0_int64, nseg - 1_int64
            first = 1_int64
            do while (first <= seglen)
               last = min(seglen, first + max_chunk - 1_int64)
               n = last - first + 1_int64
               disp = target_disp + int(iseg*target_ld + first - 1_int64, MPI_ADDRESS_KIND)
               call MPI_Get(buffer(iseg*nrow + first:iseg*nrow + last), int(n, int32), MPI_DOUBLE_PRECISION, &
                            target_rank, disp, int(n, int32), MPI_DOUBLE_PRECISION, &
                            this%m_win, ierr)
               first = last + 1_int64
            end do
         end do
         return
      end if

      ! As many columns at a time as keep the element count within max_chunk
      batch = max_chunk/nrow
      jcol = 0_int64
      do while (jcol < ncol)
         n = min(batch, ncol - jcol)
         disp = target_disp + int(jcol*target_ld, MPI_ADDRESS_KIND)
         call MPI_Type_create_hvector(int(n, int32), int(nrow, int32), &
                                      int(target_ld*dp_bytes, MPI_ADDRESS_KIND), &
                                      MPI_DOUBLE_PRECISION, patch_type, ierr)
         call MPI_Type_commit(patch_type, ierr)
         call MPI_Get(buffer(jcol*nrow + 1_int64:(jcol + n)*nrow), int(n*nrow, int32), MPI_DOUBLE_PRECISION, &
                      target_rank, disp, 1, patch_type, &
                      this%m_win, ierr)
         ! MPI keeps the type alive until the pending operation is done with it
         call MPI_Type_free(patch_type, ierr)
         jcol = jcol + n
      end do
   end subroutine win_get_dp_patch

   subroutine win_put_dp_patch(this, target_rank, target_disp, nrow, ncol, target_ld, buffer)
      !! Puts an nrow by ncol patch into a matrix stored in the target's window
      !!
      !! `target_disp` is the 0-based displacement of the patch's first element
      !! and `target_ld` the leading dimension of the matrix it is part of.
      !! `buffer` holds the patch without gaps, column by column, and must not
      !! be changed before the operation is completed, for example by `flush`.
      !! The patch may hold more elements than an MPI count does.
      class(win_t), intent(in) :: this
      integer(int32), intent(in) :: target_rank
      integer(MPI_ADDRESS_KIND), intent(in) :: target_disp
      integer(int64), intent(in) :: nrow, ncol, target_ld
      real(dp), intent(in) :: buffer(*)
      type(MPI_Datatype) :: patch_type
      integer(MPI_ADDRESS_KIND) :: disp
      integer(int64) :: nseg, seglen, iseg, first, last, batch, jcol, n
      integer(int32) :: ierr

      if (nrow <= 0_int64 .or. ncol <= 0_int64) return

      if (nrow == target_ld .or. ncol == 1_int64 .or. nrow > max_chunk) then
         ! Contiguous on both sides, as a whole or column by column
         if (nrow == target_ld) then
            nseg = 1_int64
            seglen = nrow*ncol
         else
            nseg = ncol
            seglen = nrow
         end if
         do iseg = 0_int64, nseg - 1_int64
            first = 1_int64
            do while (first <= seglen)
               last = min(seglen, first + max_chunk - 1_int64)
               n = last - first + 1_int64
               disp = target_disp + int(iseg*target_ld + first - 1_int64, MPI_ADDRESS_KIND)
               call MPI_Put(buffer(iseg*nrow + first:iseg*nrow + last), int(n, int32), MPI_DOUBLE_PRECISION, &
                            target_rank, disp, int(n, int32), MPI_DOUBLE_PRECISION, &
                            this%m_win, ierr)
               first = last + 1_int64
            end do
         end do
         return
      end if

      ! As many columns at a time as keep the element count within max_chunk
      batch = max_chunk/nrow
      jcol = 0_int64
      do while (jcol < ncol)
         n = min(batch, ncol - jcol)
         disp = target_disp + int(jcol*target_ld, MPI_ADDRESS_KIND)
         call MPI_Type_create_hvector(int(n, int32), int(nrow, int32), &
                                      int(target_ld*dp_bytes, MPI_ADDRESS_KIND), &
                                      MPI_DOUBLE_PRECISION, patch_type, ierr)
         call MPI_Type_commit(patch_type, ierr)
         call MPI_Put(buffer(jcol*nrow + 1_int64:(jcol + n)*nrow), int(n*nrow, int32), MPI_DOUBLE_PRECISION, &
                      target_rank, disp, 1, patch_type, &
                      this%m_win, ierr)
         ! MPI keeps the type alive until the pending operation is done with it
         call MPI_Type_free(patch_type, ierr)
         jcol = jcol + n
      end do
   end subroutine win_put_dp_patch

   subroutine win_accumulate_dp_patch(this, target_rank, target_disp, nrow, ncol, target_ld, buffer, op)
      !! Accumulates an nrow by ncol patch into a matrix stored in the target's window
      !!
      !! `target_disp` is the 0-based displacement of the patch's first element
      !! and `target_ld` the leading dimension of the matrix it is part of.
      !! `buffer` holds the patch without gaps, column by column, and must not
      !! be changed before the operation is completed, for example by `flush`.
      !! The patch may hold more elements than an MPI count does.
      class(win_t), intent(in) :: this
      integer(int32), intent(in) :: target_rank
      integer(MPI_ADDRESS_KIND), intent(in) :: target_disp
      integer(int64), intent(in) :: nrow, ncol, target_ld
      real(dp), intent(in) :: buffer(*)
      type(MPI_Op), intent(in), optional :: op
      type(MPI_Op) :: op_used
      type(MPI_Datatype) :: patch_type
      integer(MPI_ADDRESS_KIND) :: disp
      integer(int64) :: nseg, seglen, iseg, first, last, batch, jcol, n
      integer(int32) :: ierr

      if (nrow <= 0_int64 .or. ncol <= 0_int64) return

      if (present(op)) then
         op_used = op
      else
         op_used = MPI_SUM
      end if

      if (nrow == target_ld .or. ncol == 1_int64 .or. nrow > max_chunk) then
         ! Contiguous on both sides, as a whole or column by column
         if (nrow == target_ld) then
            nseg = 1_int64
            seglen = nrow*ncol
         else
            nseg = ncol
            seglen = nrow
         end if
         do iseg = 0_int64, nseg - 1_int64
            first = 1_int64
            do while (first <= seglen)
               last = min(seglen, first + max_chunk - 1_int64)
               n = last - first + 1_int64
               disp = target_disp + int(iseg*target_ld + first - 1_int64, MPI_ADDRESS_KIND)
               call MPI_Accumulate(buffer(iseg*nrow + first:iseg*nrow + last), int(n, int32), MPI_DOUBLE_PRECISION, &
                                   target_rank, disp, int(n, int32), MPI_DOUBLE_PRECISION, &
                                   op_used, this%m_win, ierr)
               first = last + 1_int64
            end do
         end do
         return
      end if

      ! As many columns at a time as keep the element count within max_chunk
      batch = max_chunk/nrow
      jcol = 0_int64
      do while (jcol < ncol)
         n = min(batch, ncol - jcol)
         disp = target_disp + int(jcol*target_ld, MPI_ADDRESS_KIND)
         call MPI_Type_create_hvector(int(n, int32), int(nrow, int32), &
                                      int(target_ld*dp_bytes, MPI_ADDRESS_KIND), &
                                      MPI_DOUBLE_PRECISION, patch_type, ierr)
         call MPI_Type_commit(patch_type, ierr)
         call MPI_Accumulate(buffer(jcol*nrow + 1_int64:(jcol + n)*nrow), int(n*nrow, int32), MPI_DOUBLE_PRECISION, &
                             target_rank, disp, 1, patch_type, &
                             op_used, this%m_win, ierr)
         ! MPI keeps the type alive until the pending operation is done with it
         call MPI_Type_free(patch_type, ierr)
         jcol = jcol + n
      end do
   end subroutine win_accumulate_dp_patch

   subroutine win_accumulate_dp_indexed(this, target_rank, target_disps, count, buffer, op)
      !! Accumulates single elements into scattered places of the target's window
      !!
      !! Element `i` of `buffer` goes to the 0-based displacement
      !! `target_disps(i)`. The displacements must be DISTINCT: MPI does not
      !! define the result when one operation updates a location twice, so add
      !! up duplicates first. `buffer` must not be changed before the operation
      !! is completed, for example by `flush`.
      class(win_t), intent(in) :: this
      integer(int32), intent(in) :: target_rank
      integer(MPI_ADDRESS_KIND), intent(in) :: target_disps(*)
      integer(int32), intent(in) :: count
      real(dp), intent(in) :: buffer(*)
      type(MPI_Op), intent(in), optional :: op
      type(MPI_Op) :: op_used
      type(MPI_Datatype) :: index_type
      integer(MPI_ADDRESS_KIND), allocatable :: byte_disps(:)
      integer(int32) :: i, ierr

      if (count <= 0) return

      if (present(op)) then
         op_used = op
      else
         op_used = MPI_SUM
      end if

      allocate (byte_disps(count))
      do i = 1, count
         byte_disps(i) = target_disps(i)*int(dp_bytes, MPI_ADDRESS_KIND)
      end do

      call MPI_Type_create_hindexed_block(count, 1, byte_disps, MPI_DOUBLE_PRECISION, index_type, ierr)
      call MPI_Type_commit(index_type, ierr)
      call MPI_Accumulate(buffer, count, MPI_DOUBLE_PRECISION, &
                          target_rank, 0_MPI_ADDRESS_KIND, 1, index_type, &
                          op_used, this%m_win, ierr)
      call MPI_Type_free(index_type, ierr)
   end subroutine win_accumulate_dp_indexed
#endif

   ! ========================================================================
   ! Window cleanup
   ! ========================================================================

   subroutine win_finalize(this)
      class(win_t), intent(inout) :: this
      integer(int32) :: ierr

      if (this%is_valid .and. this%m_win /= MPI_WIN_NULL) then
         if (this%is_shared) call MPI_Win_unlock_all(this%m_win, ierr)
         call MPI_Win_free(this%m_win, ierr)
         this%is_valid = .false.
         this%is_shared = .false.
         this%m_win = MPI_WIN_NULL
      end if
   end subroutine win_finalize

   ! ========================================================================
   ! Allreduce operations (for DDI_GSUMF/GSUMI)
   ! ========================================================================

   !! Allreduce for scalar double precision
   !!
   !! In-place global reduction. Replaces DDI_GSUMF for scalars.
   subroutine allreduce_dp(comm, buffer, op)
      type(comm_t), intent(in) :: comm
      real(dp), intent(inout) :: buffer
      type(MPI_Op), intent(in), optional :: op
      type(MPI_Op) :: op_used
      integer :: ierr

      if (present(op)) then
         op_used = op
      else
         op_used = MPI_SUM
      end if

      call MPI_Allreduce(MPI_IN_PLACE, buffer, 1, MPI_DOUBLE_PRECISION, &
                         op_used, comm%get(), ierr)
   end subroutine allreduce_dp

   !! Allreduce for double precision array
   !!
   !! In-place global reduction. Replaces DDI_GSUMF for arrays.
   !! This is THE most-called DDI function (1,301 calls in GAMESS).
   subroutine allreduce_dp_array(comm, buffer, count, op)
      type(comm_t), intent(in) :: comm
      real(dp), intent(inout) :: buffer(:)
      integer, intent(in), optional :: count
      type(MPI_Op), intent(in), optional :: op
      type(MPI_Op) :: op_used
      integer :: ierr, n

      if (present(count)) then
         n = count
      else
         n = size(buffer)
      end if

      if (present(op)) then
         op_used = op
      else
         op_used = MPI_SUM
      end if

      call MPI_Allreduce(MPI_IN_PLACE, buffer, n, MPI_DOUBLE_PRECISION, &
                         op_used, comm%get(), ierr)
   end subroutine allreduce_dp_array

   !! Allreduce for scalar integer
   !!
   !! In-place global reduction. Replaces DDI_GSUMI for scalars.
   subroutine allreduce_i32(comm, buffer, op)
      type(comm_t), intent(in) :: comm
      integer(int32), intent(inout) :: buffer
      type(MPI_Op), intent(in), optional :: op
      type(MPI_Op) :: op_used
      integer :: ierr

      if (present(op)) then
         op_used = op
      else
         op_used = MPI_SUM
      end if

      call MPI_Allreduce(MPI_IN_PLACE, buffer, 1, MPI_INTEGER, &
                         op_used, comm%get(), ierr)
   end subroutine allreduce_i32

   !! Allreduce for integer array
   !!
   !! In-place global reduction. Replaces DDI_GSUMI for arrays.
   subroutine allreduce_i32_array(comm, buffer, count, op)
      type(comm_t), intent(in) :: comm
      integer(int32), intent(inout) :: buffer(:)
      integer, intent(in), optional :: count
      type(MPI_Op), intent(in), optional :: op
      type(MPI_Op) :: op_used
      integer :: ierr, n

      if (present(count)) then
         n = count
      else
         n = size(buffer)
      end if

      if (present(op)) then
         op_used = op
      else
         op_used = MPI_SUM
      end if

      call MPI_Allreduce(MPI_IN_PLACE, buffer, n, MPI_INTEGER, &
                         op_used, comm%get(), ierr)
   end subroutine allreduce_i32_array

   !! Non-in-place allreduce for scalar double precision
   !!
   !! Reduces sendbuf and stores result in recvbuf.
   !! Useful for timestep reduction where local value must be preserved.
   subroutine allreduce_dp_to(comm, sendbuf, recvbuf, op)
      type(comm_t), intent(in) :: comm
      real(dp), intent(in) :: sendbuf
      real(dp), intent(out) :: recvbuf
      type(MPI_Op), intent(in), optional :: op
      type(MPI_Op) :: op_used
      integer :: ierr

      if (present(op)) then
         op_used = op
      else
         op_used = MPI_SUM
      end if

      call MPI_Allreduce(sendbuf, recvbuf, 1, MPI_DOUBLE_PRECISION, &
                         op_used, comm%get(), ierr)
   end subroutine allreduce_dp_to

   !! Non-in-place allreduce for double precision array
   !!
   !! Reduces sendbuf and stores result in recvbuf.
   subroutine allreduce_dp_array_to(comm, sendbuf, recvbuf, count, op)
      type(comm_t), intent(in) :: comm
      real(dp), intent(in) :: sendbuf(:)
      real(dp), intent(out) :: recvbuf(:)
      integer, intent(in), optional :: count
      type(MPI_Op), intent(in), optional :: op
      type(MPI_Op) :: op_used
      integer :: ierr, n

      if (present(count)) then
         n = count
      else
         n = size(sendbuf)
      end if

      if (present(op)) then
         op_used = op
      else
         op_used = MPI_SUM
      end if

      call MPI_Allreduce(sendbuf, recvbuf, n, MPI_DOUBLE_PRECISION, &
                         op_used, comm%get(), ierr)
   end subroutine allreduce_dp_array_to

   !! Allreduce for single-precision scalar
   subroutine allreduce_sp(comm, buffer, op)
      type(comm_t), intent(in) :: comm
      real(sp), intent(inout) :: buffer
      type(MPI_Op), intent(in), optional :: op
      type(MPI_Op) :: op_used
      integer :: ierr

      if (present(op)) then
         op_used = op
      else
         op_used = MPI_SUM
      end if

      call MPI_Allreduce(MPI_IN_PLACE, buffer, 1, MPI_REAL, &
                         op_used, comm%get(), ierr)
   end subroutine allreduce_sp

   !! Allreduce for single-precision array
   subroutine allreduce_sp_array(comm, buffer, count, op)
      type(comm_t), intent(in) :: comm
      real(sp), intent(inout) :: buffer(:)
      integer, intent(in), optional :: count
      type(MPI_Op), intent(in), optional :: op
      type(MPI_Op) :: op_used
      integer :: ierr, n

      if (present(count)) then
         n = count
      else
         n = size(buffer)
      end if

      if (present(op)) then
         op_used = op
      else
         op_used = MPI_SUM
      end if

      call MPI_Allreduce(MPI_IN_PLACE, buffer, n, MPI_REAL, &
                         op_used, comm%get(), ierr)
   end subroutine allreduce_sp_array

   !! Non-in-place allreduce for scalar single-precision
   subroutine allreduce_sp_to(comm, sendbuf, recvbuf, op)
      type(comm_t), intent(in) :: comm
      real(sp), intent(in) :: sendbuf
      real(sp), intent(out) :: recvbuf
      type(MPI_Op), intent(in), optional :: op
      type(MPI_Op) :: op_used
      integer :: ierr

      if (present(op)) then
         op_used = op
      else
         op_used = MPI_SUM
      end if

      call MPI_Allreduce(sendbuf, recvbuf, 1, MPI_REAL, &
                         op_used, comm%get(), ierr)
   end subroutine allreduce_sp_to

   !! Non-in-place allreduce for single-precision array
   subroutine allreduce_sp_array_to(comm, sendbuf, recvbuf, count, op)
      type(comm_t), intent(in) :: comm
      real(sp), intent(in) :: sendbuf(:)
      real(sp), intent(out) :: recvbuf(:)
      integer, intent(in), optional :: count
      type(MPI_Op), intent(in), optional :: op
      type(MPI_Op) :: op_used
      integer :: ierr, n

      if (present(count)) then
         n = count
      else
         n = size(sendbuf)
      end if

      if (present(op)) then
         op_used = op
      else
         op_used = MPI_SUM
      end if

      call MPI_Allreduce(sendbuf, recvbuf, n, MPI_REAL, &
                         op_used, comm%get(), ierr)
   end subroutine allreduce_sp_array_to

   subroutine allreduce_i64(comm, buffer, op)
      !! In-place global reduction of an int64 scalar, a sum unless `op` says otherwise
      type(comm_t), intent(in) :: comm
      integer(int64), intent(inout) :: buffer
      type(MPI_Op), intent(in), optional :: op
      type(MPI_Op) :: op_used
      integer :: ierr

      if (present(op)) then
         op_used = op
      else
         op_used = MPI_SUM
      end if

      call MPI_Allreduce(MPI_IN_PLACE, buffer, 1, MPI_INTEGER8, &
                         op_used, comm%get(), ierr)
   end subroutine allreduce_i64

   subroutine allreduce_i64_array(comm, buffer, count, op)
      !! In-place global reduction of an int64 array, a sum unless `op` says otherwise
      type(comm_t), intent(in) :: comm
      integer(int64), intent(inout) :: buffer(:)
      integer, intent(in), optional :: count
      type(MPI_Op), intent(in), optional :: op
      type(MPI_Op) :: op_used
      integer :: ierr, n

      if (present(count)) then
         n = count
      else
         n = size(buffer)
      end if

      if (present(op)) then
         op_used = op
      else
         op_used = MPI_SUM
      end if

      call MPI_Allreduce(MPI_IN_PLACE, buffer, n, MPI_INTEGER8, &
                         op_used, comm%get(), ierr)
   end subroutine allreduce_i64_array

   subroutine allreduce_dp_array_large(comm, buffer, count, op)
      !! In-place global reduction of a double precision array with an int64 count
      !!
      !! `count` may exceed what an MPI count holds: the data is reduced in
      !! pieces of at most `max_chunk` elements.
      type(comm_t), intent(in) :: comm
      real(dp), intent(inout) :: buffer(:)
      integer(int64), intent(in) :: count
      type(MPI_Op), intent(in), optional :: op
      type(MPI_Op) :: op_used
      integer(int64) :: first, last
      integer :: ierr

      if (present(op)) then
         op_used = op
      else
         op_used = MPI_SUM
      end if

      first = 1_int64
      do while (first <= count)
         last = min(count, first + max_chunk - 1_int64)
         call MPI_Allreduce(MPI_IN_PLACE, buffer(first:last), int(last - first + 1_int64, int32), MPI_DOUBLE_PRECISION, &
                            op_used, comm%get(), ierr)
         first = last + 1_int64
      end do
   end subroutine allreduce_dp_array_large

   subroutine allreduce_i64_array_large(comm, buffer, count, op)
      !! In-place global reduction of an int64 array with an int64 count
      !!
      !! `count` may exceed what an MPI count holds: the data is reduced in
      !! pieces of at most `max_chunk` elements.
      type(comm_t), intent(in) :: comm
      integer(int64), intent(inout) :: buffer(:)
      integer(int64), intent(in) :: count
      type(MPI_Op), intent(in), optional :: op
      type(MPI_Op) :: op_used
      integer(int64) :: first, last
      integer :: ierr

      if (present(op)) then
         op_used = op
      else
         op_used = MPI_SUM
      end if

      first = 1_int64
      do while (first <= count)
         last = min(count, first + max_chunk - 1_int64)
         call MPI_Allreduce(MPI_IN_PLACE, buffer(first:last), int(last - first + 1_int64, int32), MPI_INTEGER8, &
                            op_used, comm%get(), ierr)
         first = last + 1_int64
      end do
   end subroutine allreduce_i64_array_large

end module pic_mpi_f08
#endif
