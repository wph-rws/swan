module swan_huge_pages
!
!     The form of swan_huge_pages for systems other than Linux: asking for
!     large pages is left to the system (see swan_huge_pages_linux.f90).
!
   implicit none
   private
   public :: advise_huge_pages

contains

subroutine advise_huge_pages(a, n)
   integer, intent(in) :: n
   real, intent(in) :: a(*)
end subroutine advise_huge_pages

end module swan_huge_pages
