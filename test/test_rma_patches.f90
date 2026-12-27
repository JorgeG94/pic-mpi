!> Test the one-sided calls for a distributed matrix
!!
!! Windows with an int64 length, patches of a matrix, scattered accumulates.
!! Run with: mpirun -np 4 ./test_rma_patches
program test_rma_patches
   use pic_mpi_lib
   use pic_types, only: dp, int32, int64
   implicit none

   type(comm_t) :: comm
   integer(int32) :: n_failed, me, np

   !! Column count, leading dimension and size of the matrix block on each rank
   integer(int64), parameter :: ld = 7, ncol = 5, block_size = ld*ncol

   !! More elements than the library gives to one MPI call
   integer(int64), parameter :: many = 2_int64**24 + 3

   n_failed = 0
   call pic_mpi_init()
   comm = comm_world()
   me = comm%rank()
   np = comm%size()

   call test_allocate_zero()
   call test_patches()
   call test_patch_contiguous()
   call test_patch_accumulate()
   call test_patch_many()
   call test_indexed()

   call allreduce(comm, n_failed)
   if (me == 0) print *, "failed checks: ", n_failed
   call comm%finalize()
   call pic_mpi_finalize()
   if (n_failed > 0) stop 1

contains

   subroutine expect(ok, what)
      logical, intent(in) :: ok
      character(len=*), intent(in) :: what

      if (ok) return
      n_failed = n_failed + 1
      print *, "FAILED on rank ", me, ": ", what
   end subroutine expect

   subroutine test_allocate_zero()
      real(dp), pointer :: a(:)
      integer(int64), pointer :: b(:)
      type(win_t) :: win
      integer(int64) :: length, got

      ! Only the last rank has memory
      length = merge(3_int64, 0_int64, me == np - 1)
      call win_allocate(comm, length, a, win)
      call expect(associated(a) .and. size(a) == length, "win_allocate dp, int64 length")
      call win%finalize()

      call win_allocate(comm, length, b, win)
      call expect(associated(b) .and. size(b) == length, "win_allocate int64, int64 length")
      b = 40_int64
      call comm%barrier()
      call win%lock_all()
      call win%fetch_and_add_i64(np - 1, 2_int64, 1_int64, got)
      call win%flush(np - 1)
      call win%unlock_all()
      call expect(got >= 40_int64 .and. got < 40_int64 + np, "counter in an int64 window")
      call comm%barrier()
      if (me == np - 1) call expect(b(3) == 40_int64 + np, "counter total")
      call win%finalize()
   end subroutine test_allocate_zero

   pure function element(rank, i, j) result(value)
      !! What test_patches stores in row i, column j (from 1) on `rank`
      integer(int32), intent(in) :: rank
      integer(int64), intent(in) :: i, j
      real(dp) :: value
      value = real(10000*rank + 100*j + i, dp)
   end function element

   subroutine test_patches()
      integer(int64), parameter :: nr = 3, nc = 4, i0 = 2, j0 = 1
      real(dp), pointer :: a(:)
      real(dp) :: patch(nr*nc)
      type(win_t) :: win
      integer(int32) :: next
      integer(int64) :: i, j
      logical :: ok

      next = mod(me + 1, np)
      call win_allocate(comm, block_size, a, win)
      do j = 1, ncol
         do i = 1, ld
            a((j - 1)*ld + i) = element(me, i, j)
         end do
      end do
      call comm%barrier()

      ! Rows 3 to 5 of columns 2 to 5 of the next rank
      call win%lock_all()
      patch = -1.0_dp
      call win%get_dp_patch(next, j0*ld + i0, nr, nc, ld, patch)
      call win%flush(next)
      ok = .true.
      do j = 1, nc
         do i = 1, nr
            ok = ok .and. patch((j - 1)*nr + i) == element(next, i0 + i, j0 + j)
         end do
      end do
      call expect(ok, "get_dp_patch")
      call comm%barrier()

      ! Put it back negated; everything around it must stay
      patch = -patch
      call win%put_dp_patch(next, j0*ld + i0, nr, nc, ld, patch)
      call win%flush(next)
      call win%unlock_all()
      call comm%barrier()
      ok = .true.
      do j = 1, ncol
         do i = 1, ld
            if (i > i0 .and. i <= i0 + nr .and. j > j0 .and. j <= j0 + nc) then
               ok = ok .and. a((j - 1)*ld + i) == -element(me, i, j)
            else
               ok = ok .and. a((j - 1)*ld + i) == element(me, i, j)
            end if
         end do
      end do
      call expect(ok, "put_dp_patch")
      call win%finalize()
   end subroutine test_patches

   subroutine test_patch_contiguous()
      real(dp), pointer :: a(:)
      real(dp) :: cols(2*ld), one(3)
      type(win_t) :: win
      integer(int32) :: next
      integer(int64) :: i

      next = mod(me + 1, np)
      call win_allocate(comm, block_size, a, win)
      a = [(real(100*me + i, dp), i=1, block_size)]
      call comm%barrier()
      call win%lock_all()
      call win%get_dp_patch(next, 2*ld, ld, 2_int64, ld, cols)
      call win%get_dp_patch(next, ld + 4, 3_int64, 1_int64, ld, one)
      ! An empty patch does nothing, whatever the other arguments
      call win%get_dp_patch(next, 0_int64, 0_int64, 2_int64, ld, one)
      call win%flush(next)
      call win%unlock_all()
      call expect(all(cols == [(real(100*next + 2*ld + i, dp), i=1, 2*ld)]), "get whole columns")
      call expect(all(one == [(real(100*next + ld + 4 + i, dp), i=1, 3)]), "get part of a column")
      call comm%barrier()
      call win%finalize()
   end subroutine test_patch_contiguous

   subroutine test_patch_accumulate()
      integer(int32), parameter :: repeats = 50
      real(dp), pointer :: a(:)
      real(dp) :: patch(2*3)
      type(win_t) :: win
      integer(int64) :: i, j
      integer(int32) :: target, k
      logical :: ok, inside

      call win_allocate(comm, block_size, a, win)
      a = 1.0_dp
      call comm%barrier()
      call win%lock_all()
      patch = [(real(i, dp), i=1, 6)]
      ! Every rank into every rank at once: no update may be lost
      do k = 1, repeats
         do target = 0, np - 1
            call win%accumulate_dp_patch(target, ld + 1, 2_int64, 3_int64, ld, patch)
         end do
         call win%flush_all()
      end do
      call win%unlock_all()
      call comm%barrier()
      ok = .true.
      do j = 1, ncol
         do i = 1, ld
            inside = i >= 2 .and. i <= 3 .and. j >= 2 .and. j <= 4
            if (inside) then
               ok = ok .and. a((j - 1)*ld + i) == 1.0_dp + repeats*np*real((j - 2)*2 + i - 1, dp)
            else
               ok = ok .and. a((j - 1)*ld + i) == 1.0_dp
            end if
         end do
      end do
      call expect(ok, "accumulate_dp_patch")

      ! Another operation than the sum
      call win%lock_all()
      patch = real(1000000 + me, dp)
      call win%accumulate_dp_patch(0, 0_int64, 2_int64, 3_int64, ld, patch, MPI_MAX)
      call win%flush(0)
      call win%unlock_all()
      call comm%barrier()
      if (me == 0) call expect(all(a(1:2) == real(1000000 + np - 1, dp)) .and. a(4) == 1.0_dp, "accumulate_dp_patch max")
      call win%finalize()
   end subroutine test_patch_accumulate

   subroutine test_patch_many()
      !! More elements than one MPI call takes, with and without gaps
      integer(int64), parameter :: nr = 3, tall = 4, nc = many/nr + 1
      real(dp), pointer :: a(:)
      real(dp), allocatable :: buffer(:)
      type(win_t) :: win
      integer(int64) :: i, j, length
      logical :: ok

      length = merge(tall*nc, 0_int64, me == 0)
      call win_allocate(comm, length, a, win)
      do i = 1, length
         a(i) = real(i, dp)
      end do
      call comm%barrier()
      if (me == np - 1) then
         call win%lock_all()
         allocate (buffer(tall*nc))
         call win%get_dp_patch(0, 0_int64, tall, nc, tall, buffer)
         call win%flush(0)
         ok = .true.
         do i = 1, tall*nc
            ok = ok .and. buffer(i) == real(i, dp)
         end do
         call expect(ok, "whole columns above one chunk")
         buffer = -1.0_dp
         call win%get_dp_patch(0, 1_int64, nr, nc, tall, buffer)
         call win%flush(0)
         call win%unlock_all()
         ok = .true.
         do j = 1, nc
            do i = 1, nr
               ok = ok .and. buffer((j - 1)*nr + i) == real((j - 1)*tall + i + 1, dp)
            end do
         end do
         call expect(ok, "patch above one chunk")
      end if
      call comm%barrier()
      call win%finalize()
   end subroutine test_patch_many

   subroutine test_indexed()
      integer(int32), parameter :: n = 4
      integer(int64), parameter :: places(n) = [30_int64, 2_int64, 17_int64, 3_int64]
      real(dp), parameter :: values(n) = [1.0_dp, 10.0_dp, 100.0_dp, 1000.0_dp]
      real(dp), pointer :: a(:)
      real(dp) :: expected(block_size)
      type(win_t) :: win
      integer(int32) :: target

      call win_allocate(comm, block_size, a, win)
      a = 0.5_dp
      call comm%barrier()
      call win%lock_all()
      do target = 0, np - 1
         call win%accumulate_dp_indexed(target, places, n, values)
      end do
      call win%accumulate_dp_indexed(0, places, 0, values)
      call win%flush_all()
      call win%unlock_all()
      call comm%barrier()
      expected = 0.5_dp
      expected(places + 1) = 0.5_dp + np*values
      call expect(all(a == expected), "accumulate_dp_indexed")
      call win%finalize()
   end subroutine test_indexed

end program test_rma_patches
