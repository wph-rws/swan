module swan_prefetch
!
!     The form of swan_prefetch for a build without a C compiler: no
!     prefetch is asked for (see swan_prefetch_c.f90).
!
   use, intrinsic :: iso_c_binding, only: c_size_t
   implicit none
   private
   public :: prefetch_range

contains

subroutine prefetch_range(addr, nbytes)
   type(*), intent(in) :: addr
   integer(c_size_t), value :: nbytes
end subroutine prefetch_range

end module swan_prefetch
