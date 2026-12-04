module swan_prefetch
!
!     The form of swan_prefetch for a build without a C compiler: no
!     prefetch is asked for (see swan_prefetch_c.f90).
!
   use, intrinsic :: iso_c_binding, only: c_size_t
   implicit none
   private
   public :: prefetch_range, copy_bytes, has_fast_copy

   logical, parameter :: has_fast_copy = .false.

contains

subroutine prefetch_range(addr, nbytes)
   type(*), intent(in) :: addr
   integer(c_size_t), value :: nbytes
end subroutine prefetch_range

subroutine copy_bytes(dst, src, nbytes)
   type(*), intent(inout) :: dst
   type(*), intent(in) :: src
   integer(c_size_t), value :: nbytes
end subroutine copy_bytes

end module swan_prefetch
