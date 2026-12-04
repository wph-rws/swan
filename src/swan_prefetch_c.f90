module swan_prefetch
!
!     Asks the processor to fetch a range of memory into its caches ahead
!     of use (swan_prefetch.c). The sweep calls it for the data of the
!     grid point it visits next; see PREFETCH_SWEEP_POINT in swancom1.f90.
!     No value changes.
!
!     This is the form for a build with a C compiler; swan_prefetch_none.f90
!     is the form without one, which does nothing. CMake builds one of the
!     two.
!
   use, intrinsic :: iso_c_binding, only: c_size_t
   implicit none
   private
   public :: prefetch_range, copy_bytes, has_fast_copy

   logical, parameter :: has_fast_copy = .true.

   interface
!     ADDR: the first element of the range; NBYTES: its length in bytes.
      subroutine prefetch_range(addr, nbytes) bind(c, name='swan_prefetch_range')
         import :: c_size_t
         type(*), intent(in) :: addr
         integer(c_size_t), value :: nbytes
      end subroutine prefetch_range

      subroutine copy_bytes(dst, src, nbytes) bind(c, name='swan_copy_bytes')
         import :: c_size_t
         type(*), intent(inout) :: dst
         type(*), intent(in) :: src
         integer(c_size_t), value :: nbytes
      end subroutine copy_bytes
   end interface

end module swan_prefetch
