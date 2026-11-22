module swan_huge_pages
!
!     Asks Linux to back a large array with pages of 2 MB instead of 4 kB.
!
!     The spectra of all grid points (AC2, and AC1 in a nonstationary run)
!     take hundreds of megabytes; on the operational so-rp deck AC2 alone
!     is 400 MB. Every visit of a grid point reads its spectrum, 5.5 kB,
!     which with pages of 4 kB lies on two pages, each needing its own
!     entry in the address translation of the processor. With pages of
!     2 MB one entry covers some 370 spectra. Linux gives such pages to a
!     region that asks for them with madvise(MADV_HUGEPAGE), when
!     transparent huge pages are set to "madvise" or "always", as is usual.
!     The values in the array are not touched, so no result changes; if
!     the system does not give the pages, nothing happens.
!
!     This is the Linux form; swan_huge_pages_none.f90 is the form for the
!     other systems, which does nothing. CMake builds one of the two.
!
   use, intrinsic :: iso_c_binding, only: c_int, c_size_t, c_intptr_t, c_ptr, c_loc, c_f_pointer
   implicit none
   private
   public :: advise_huge_pages

   integer(c_int), parameter :: MADV_HUGEPAGE = 14
   integer(c_intptr_t), parameter :: PAGE = 4096

   interface
      integer(c_int) function madvise(addr, length, advice) bind(c, name='madvise')
         import :: c_intptr_t, c_size_t, c_int
         integer(c_intptr_t), value :: addr
         integer(c_size_t), value :: length
         integer(c_int), value :: advice
      end function madvise
   end interface

contains

!     A: the first element of the array; N: the number of elements (4 bytes
!     each). Only the whole pages inside the array are advised.
subroutine advise_huge_pages(a, n)
   integer, intent(in) :: n
   real, intent(in), target :: a(*)
   integer(c_intptr_t) :: first, last
   integer(c_int) :: answer
   if (n .le. 0) return
   first = transfer(c_loc(a(1)), first)
   last = first + 4_c_intptr_t * int(n, c_intptr_t)
   first = ((first + PAGE - 1) / PAGE) * PAGE
   last = (last / PAGE) * PAGE
   if (last .le. first) return
   answer = madvise(first, int(last - first, c_size_t), MADV_HUGEPAGE)
end subroutine advise_huge_pages

end module swan_huge_pages
