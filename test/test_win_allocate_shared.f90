!> Test node-shared window allocation
!!
!! Tests win_allocate_shared on a node communicator: rank 0 of the node
!! fills the array, every rank then checks every element bit for bit, so a
!! rank that got its own copy instead of rank 0's memory fails.
!! Run with: mpirun -np N ./test_win_allocate_shared (N = 1, 2, 4), or
!! directly in a build without MPI.
program test_win_allocate_shared
   use pic_mpi_lib
   use pic_types, only: dp, int32, int64
   implicit none

   type(comm_t) :: world_comm, node_comm
   integer :: n_failed

   n_failed = 0

   call pic_mpi_init()
   world_comm = comm_world()
   node_comm = world_comm%split()

   if (world_comm%leader()) then
      print *, "========================================"
      print *, "Testing node-shared window allocation"
      print *, "========================================"
      print *, "Number of ranks:", world_comm%size()
   end if

   call test_1d()
   call test_2d()
   call test_zero_size()
   call test_integers()
   call test_last_rank_writes()

   call world_comm%barrier()

   if (world_comm%leader()) then
      print *, "========================================"
   end if

   ! A failure on any rank has to fail the run, not only one on the leader.
   call allreduce(world_comm, n_failed)
   if (world_comm%leader()) print *, "Failures: ", n_failed

   call node_comm%finalize()
   call world_comm%finalize()
   call pic_mpi_finalize()

   if (n_failed > 0) stop 1

contains

   !> The value rank 0 writes at linear position i
   pure function pattern(i) result(v)
      integer(int64), intent(in) :: i
      real(dp) :: v
      v = real(i, dp)*0.1_dp + sqrt(real(i, dp)) - 1.0e-3_dp
   end function pattern

   !> Bitwise equality, so -0.0, NaN payloads and last-bit rounding all count
   pure function same_bits(a, b) result(ok)
      real(dp), intent(in) :: a, b
      logical :: ok
      ok = transfer(a, 0_int64) == transfer(b, 0_int64)
   end function same_bits

   !> Writer side done: make the stores visible, meet, then see them
   subroutine publish(win)
      type(win_t), intent(in) :: win
      call win%sync()
      call node_comm%barrier()
      call win%sync()
   end subroutine publish

   subroutine report(name, ok)
      character(*), intent(in) :: name
      logical, intent(in) :: ok
      if (.not. ok) then
         n_failed = n_failed + 1
         print *, "FAILED on rank", world_comm%rank(), ": ", name
      else if (world_comm%leader()) then
         print *, "PASSED: ", name
      end if
   end subroutine report

   subroutine test_1d()
      integer(int64), parameter :: LENGTH = 1237_int64
      real(dp), pointer, contiguous :: ptr(:)
      type(win_t) :: win
      integer(int64) :: i
      logical :: ok

      call win_allocate_shared(node_comm, LENGTH, ptr, win)

      ok = associated(ptr) .and. .not. win%is_null()
      if (ok) ok = size(ptr, kind=int64) == LENGTH

      if (node_comm%rank() == 0 .and. ok) then
         do i = 1, LENGTH
            ptr(i) = pattern(i)
         end do
      end if
      call publish(win)

      if (ok) then
         do i = 1, LENGTH
            if (.not. same_bits(ptr(i), pattern(i))) ok = .false.
         end do
      end if
      call node_comm%barrier()

      call win%finalize()
      nullify (ptr)
      call report("1D shared window, every rank sees rank 0's data", ok .and. win%is_null())
   end subroutine test_1d

   subroutine test_2d()
      integer(int64), parameter :: N1 = 37_int64, N2 = 53_int64
      real(dp), pointer, contiguous :: ptr(:, :)
      type(win_t) :: win
      integer(int64) :: i, j
      logical :: ok

      call win_allocate_shared(node_comm, N1, N2, ptr, win)

      ok = associated(ptr)
      if (ok) ok = size(ptr, 1, kind=int64) == N1 .and. size(ptr, 2, kind=int64) == N2

      if (node_comm%rank() == 0 .and. ok) then
         do j = 1, N2
            do i = 1, N1
               ptr(i, j) = pattern((j - 1)*N1 + i)
            end do
         end do
      end if
      call publish(win)

      if (ok) then
         do j = 1, N2
            do i = 1, N1
               if (.not. same_bits(ptr(i, j), pattern((j - 1)*N1 + i))) ok = .false.
            end do
         end do
      end if
      call node_comm%barrier()

      call win%finalize()
      nullify (ptr)
      call report("2D shared window, every rank sees rank 0's data", ok)
   end subroutine test_2d

   subroutine test_zero_size()
      real(dp), pointer, contiguous :: p1(:), p2(:, :)
      type(win_t) :: win1, win2
      logical :: ok

      call win_allocate_shared(node_comm, 0_int64, p1, win1)
      ok = associated(p1)
      if (ok) ok = size(p1) == 0
      call node_comm%barrier()
      call win1%finalize()
      nullify (p1)

      ! Either extent being zero is a zero-size array, whatever the other is.
      call win_allocate_shared(node_comm, 5_int64, 0_int64, p2, win2)
      if (ok) ok = associated(p2)
      if (ok) ok = size(p2, 1) == 5 .and. size(p2, 2) == 0
      call node_comm%barrier()
      call win2%finalize()
      nullify (p2)

      call report("zero-size request gives an associated zero-size pointer", ok)
   end subroutine test_zero_size

   subroutine test_integers()
      integer(int64), parameter :: LENGTH = 300_int64
      integer(int32), pointer, contiguous :: p32(:)
      integer(int64), pointer, contiguous :: p64(:)
      real(kind(1.0)), pointer, contiguous :: psp(:)
      type(win_t) :: w32, w64, wsp
      integer(int64) :: i
      logical :: ok

      call win_allocate_shared(node_comm, LENGTH, p32, w32)
      call win_allocate_shared(node_comm, LENGTH, p64, w64)
      call win_allocate_shared(node_comm, LENGTH, psp, wsp)

      if (node_comm%rank() == 0) then
         do i = 1, LENGTH
            p32(i) = int(7*i, int32)
            ! Above 2**32, so a truncated element is visible.
            p64(i) = 5000000000_int64 + 11_int64*i
            psp(i) = real(i)*0.5
         end do
      end if
      call publish(w32)
      call publish(w64)
      call publish(wsp)

      ok = .true.
      do i = 1, LENGTH
         if (p32(i) /= int(7*i, int32)) ok = .false.
         if (p64(i) /= 5000000000_int64 + 11_int64*i) ok = .false.
         if (transfer(psp(i), 0_int32) /= transfer(real(i)*0.5, 0_int32)) ok = .false.
      end do
      call node_comm%barrier()

      call w32%finalize()
      call w64%finalize()
      call wsp%finalize()
      nullify (p32, p64, psp)
      call report("int32, int64 and sp 1D shared windows", ok)
   end subroutine test_integers

   !> The writer is the LAST rank, so rank 0 -- whose segment it is -- must
   !! also see another rank's stores, not only its own.
   subroutine test_last_rank_writes()
      integer(int64), parameter :: LENGTH = 2049_int64
      real(dp), pointer, contiguous :: ptr(:)
      type(win_t) :: win
      integer(int64) :: i
      logical :: ok

      call win_allocate_shared(node_comm, LENGTH, ptr, win)

      if (node_comm%rank() == node_comm%size() - 1) then
         do i = 1, LENGTH
            ptr(i) = pattern(i)
         end do
      end if
      call publish(win)

      ok = .true.
      do i = 1, LENGTH
         if (.not. same_bits(ptr(i), pattern(i))) ok = .false.
      end do
      call node_comm%barrier()

      call win%finalize()
      nullify (ptr)
      call report("stores by the last rank are seen by every rank, rank 0 included", ok)
   end subroutine test_last_rank_writes

end program test_win_allocate_shared
