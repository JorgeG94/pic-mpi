!> Test the int64 and logical collectives, int64 counts, and split_by with a key
!!
!! Run with: mpirun -np 4 ./test_collectives_int64
program test_collectives_int64
   use pic_mpi_lib
   use pic_types, only: dp, int32, int64
   implicit none

   type(comm_t) :: comm
   integer(int32) :: n_failed, me, np

   !! More elements than the library gives to one MPI call
   integer(int64), parameter :: many = 2_int64**24 + 3

   n_failed = 0
   call pic_mpi_init()
   comm = comm_world()
   me = comm%rank()
   np = comm%size()

   call test_bcast_small()
   call test_bcast_large()
   call test_allreduce_i64()
   call test_allreduce_large()
   call test_split_key()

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

   subroutine test_bcast_small()
      integer(int32) :: a4(6)
      integer(int64) :: a8(6)
      logical :: flag
      integer(int32) :: i, root

      ! The last element is not part of the count and must stay as it was
      do root = 0, np - 1
         a4 = [(1000*me + i, i=1, 6)]
         a8 = [(5000000000_int64*me + i, i=1, 6)]
         flag = me == root
         call bcast(comm, a4, 5, root)
         call bcast(comm, a8, 5, root)
         call bcast(comm, flag, 1, root)
         call expect(all(a4 == [(1000*root + i, i=1, 5), 1000*me + 6]), "bcast int32 array")
         call expect(all(a8 == [(5000000000_int64*root + i, i=1, 5), 5000000000_int64*me + 6]), "bcast int64 array")
         call expect(flag, "bcast logical")
      end do
   end subroutine test_bcast_small

   subroutine test_bcast_large()
      real(dp), allocatable :: a(:)
      integer(int64), allocatable :: b(:)
      integer(int64) :: i
      integer(int32) :: root

      root = np - 1
      allocate (a(many + 1), source=-1.0_dp)
      if (me == root) a = [(real(i, dp), i=1, many + 1)]
      call bcast(comm, a, many, root)
      call expect(all(a(1:many) == [(real(i, dp), i=1, many)]), "bcast dp above one chunk")
      if (me /= root) call expect(a(many + 1) == -1.0_dp, "bcast dp writes past its count")
      deallocate (a)

      allocate (b(many), source=-1_int64)
      if (me == root) b = [(i, i=1, many)]
      call bcast(comm, b, many, root)
      call expect(all(b == [(i, i=1, many)]), "bcast int64 above one chunk")
   end subroutine test_bcast_large

   subroutine test_allreduce_i64()
      integer(int64), parameter :: big = 3000000000_int64
      integer(int64) :: s, a(4)

      s = big + me
      call allreduce(comm, s)
      call expect(s == big*np + (np*(np - 1))/2, "allreduce int64 sum")
      s = big + me
      call allreduce(comm, s, op=MPI_MAX)
      call expect(s == big + np - 1, "allreduce int64 max")

      a = [big, int(me, int64), -big, 7_int64]
      call allreduce(comm, a, 3)
      call expect(all(a == [big*np, int((np*(np - 1))/2, int64), -big*np, 7_int64]), "allreduce int64 array")
      a = me
      call allreduce(comm, a, op=MPI_MIN)
      call expect(all(a == 0_int64), "allreduce int64 array min")
   end subroutine test_allreduce_i64

   subroutine test_allreduce_large()
      real(dp), allocatable :: a(:)
      integer(int64), allocatable :: b(:)
      integer(int64) :: i

      allocate (a(many + 1))
      a = [(real(i, dp), i=1, many + 1)]
      call allreduce(comm, a, many)
      call expect(all(a(1:many) == [(real(i, dp)*np, i=1, many)]), "allreduce dp above one chunk")
      call expect(a(many + 1) == real(many + 1, dp), "allreduce dp goes past its count")
      deallocate (a)

      allocate (b(many))
      b = [(i + me, i=1, many)]
      call allreduce(comm, b, many, MPI_MAX)
      call expect(all(b == [(i + np - 1, i=1, many)]), "allreduce int64 above one chunk")
   end subroutine test_allreduce_large

   subroutine test_split_key()
      type(comm_t) :: reversed, plain

      reversed = comm%split_by(0, key=np - me)
      call expect(reversed%rank() == np - 1 - me, "split_by orders ranks by key")
      call reversed%finalize()
      plain = comm%split_by(0)
      call expect(plain%rank() == me, "split_by keeps the order without a key")
      call plain%finalize()
   end subroutine test_split_key

end program test_collectives_int64
