program test_sweep_bin_mask
!
!  On the fast path of SWOMPU the bins of a sweep are the direction ranges of
!  the sweep window, and FILL_SWEEP_BIN_MASK makes ANYBIN their mask. It
!  remembers the ranges of the mask it filled and fills again only what
!  changed: nothing when all frequencies keep their one range, and with a
!  range for each frequency only the frequencies whose range moved.
!
!  A run seldom shows a mask that was left from another range, because most
!  kernels on that path step over the window and do not read the mask. So
!  this test checks the routine itself: the mask after every call, that a
!  changed range is filled again, that an unchanged one is left alone, and
!  that a reset by another writer of the mask fills everything anew.
!
   use swan_spectral_grid, only: MDC, MSC, spectral_window_t, fill_sweep_bin_mask
   implicit none(type, external)

   integer, parameter :: NDIR = 36, NFRQ = 5
   integer, target    :: idcmin(NFRQ), idcmax(NFRQ), iscmin(NDIR), iscmax(NDIR)
   integer, target    :: masklo(NFRQ), maskhi(NFRQ)
   integer :: keptmin(NFRQ), keptmax(NFRQ)
   type(spectral_window_t) :: WINDOW
   logical :: anybin(NDIR,NFRQ), expected(NDIR,NFRQ)
   integer :: is, pass

   MDC = NDIR
   MSC = NFRQ
   WINDOW%idcmin => idcmin
   WINDOW%idcmax => idcmax
   WINDOW%iscmin => iscmin
   WINDOW%iscmax => iscmax

!  the first pass remembers the range of every frequency, as SWCOMP sets the
!  window up; the second has no arrays for them and remembers one range only
   do pass = 1, 2
      if ( pass == 1 ) then
         WINDOW%mask_lo => masklo
         WINDOW%mask_hi => maskhi
      else
         nullify(WINDOW%mask_lo, WINDOW%mask_hi)
      end if
      WINDOW%mask_known = .false.
      WINDOW%isstop = NFRQ
      WINDOW%same_range = .true.
      anybin = .true.

!     one range for all frequencies
      call set_range(3, 11)
      call fill_sweep_bin_mask(WINDOW, anybin)
      call require(all(anybin .eqv. mask_of(3, 11)), 'first range')

!     another range: the mask must follow, here across direction 1
      call set_range(-4, 4)
      call fill_sweep_bin_mask(WINDOW, anybin)
      call require(all(anybin .eqv. mask_of(-4, 4)), 'the mask kept the previous range')

!     a range that only differs in its upper end
      call set_range(-4, 6)
      call fill_sweep_bin_mask(WINDOW, anybin)
      call require(all(anybin .eqv. mask_of(-4, 6)), 'a change of the upper end was missed')

!     a range beyond the running counters of SWPSEL, and back
      call set_range(76, 80)
      call fill_sweep_bin_mask(WINDOW, anybin)
      call require(all(anybin .eqv. mask_of(76, 80)), 'a range beyond twice the circle')
      call set_range(-4, 6)
      call fill_sweep_bin_mask(WINDOW, anybin)
      call require(all(anybin .eqv. mask_of(-4, 6)), 'back from a range beyond twice the circle')

!     the same range again: nothing to do, the mask is left as it is
      anybin(20,2) = .true.
      call fill_sweep_bin_mask(WINDOW, anybin)
      call require(anybin(20,2), 'an unchanged range was filled again')

!     whoever writes the mask says so, and it is filled anew
      WINDOW%mask_known = .false.
      call fill_sweep_bin_mask(WINDOW, anybin)
      call require(all(anybin .eqv. mask_of(-4, 6)), 'the mask was not filled anew after a reset')

!     a range for each frequency, up to ISSTOP
      WINDOW%same_range = .false.
      WINDOW%isstop = NFRQ - 1
      do is = 1, NFRQ
         idcmin(is) = 30 + is
         idcmax(is) = 38 + is
      end do
      call fill_sweep_bin_mask(WINDOW, anybin)
      call require(all(anybin .eqv. ranges()), 'ranges per frequency')

!     one frequency moves: its row must follow
      idcmax(3) = 44
      call fill_sweep_bin_mask(WINDOW, anybin)
      call require(all(anybin .eqv. ranges()), 'the row of a changed range was kept')

!     a frequency leaves the sweep, and one comes back
      WINDOW%isstop = NFRQ - 2
      call fill_sweep_bin_mask(WINDOW, anybin)
      call require(all(anybin .eqv. ranges()), 'a row above ISSTOP was kept')
      WINDOW%isstop = NFRQ
      call fill_sweep_bin_mask(WINDOW, anybin)
      call require(all(anybin .eqv. ranges()), 'a row below ISSTOP was not filled')

!     unchanged ranges: with the ranges remembered the rows are left alone,
!     without them every row is filled at every call
      anybin(20,2) = .true.
      call fill_sweep_bin_mask(WINDOW, anybin)
      if ( pass == 1 ) then
         call require(anybin(20,2), 'a row with an unchanged range was filled again')
         anybin(20,2) = .false.
      else
         call require(all(anybin .eqv. ranges()), 'rows were kept without their ranges')
      end if

!     a reset fills every row anew
      anybin = .true.
      WINDOW%mask_known = .false.
      call fill_sweep_bin_mask(WINDOW, anybin)
      call require(all(anybin .eqv. ranges()), 'rows were not filled anew after a reset')

!     and back to one range, the one that was remembered before
      keptmin = idcmin
      keptmax = idcmax
      WINDOW%same_range = .true.
      call set_range(-4, 6)
      call fill_sweep_bin_mask(WINDOW, anybin)
      call require(all(anybin .eqv. mask_of(-4, 6)), 'the mask of the ranges per frequency was kept')

!     the ranges per frequency of before the one range: every row moved
      WINDOW%same_range = .false.
      idcmin = keptmin
      idcmax = keptmax
      call fill_sweep_bin_mask(WINDOW, anybin)
      call require(all(anybin .eqv. ranges()), 'rows of the one range were taken for the ranges of before')
      WINDOW%same_range = .true.
      call set_range(-4, 6)
      call fill_sweep_bin_mask(WINDOW, anybin)

!     from one range to a range per frequency that equals it but for one row
      WINDOW%same_range = .false.
      idcmin(2) = -2
      call fill_sweep_bin_mask(WINDOW, anybin)
      call require(all(anybin .eqv. ranges()), 'a row was kept after the mask of one range')
   end do

   write (*,'(A)') 'PASS'

contains

subroutine set_range(lo, hi)
   integer, intent(in) :: lo, hi
   idcmin = lo
   idcmax = hi
end subroutine set_range

function column_of(lo, hi) result(column)
   integer, intent(in) :: lo, hi
   logical :: column(NDIR)
   integer :: iddum, id
   column = .false.
   do iddum = lo, hi
      id = modulo(iddum - 1, NDIR) + 1
      column(id) = .true.
   end do
end function column_of

function mask_of(lo, hi) result(mask)
   integer, intent(in) :: lo, hi
   logical :: mask(NDIR,NFRQ)
   integer :: k
   do k = 1, NFRQ
      mask(:,k) = column_of(lo, hi)
   end do
end function mask_of

!  the mask of the ranges of the window, up to ISSTOP
function ranges() result(mask)
   logical :: mask(NDIR,NFRQ)
   integer :: k
   mask = .false.
   do k = 1, WINDOW%isstop
      mask(:,k) = column_of(idcmin(k), idcmax(k))
   end do
end function ranges

subroutine require(ok, message)
   logical, intent(in) :: ok
   character(len=*), intent(in) :: message
   if ( .not.ok ) then
      write (*,'(2A,I2)') 'FAIL: ', message, pass
      error stop 1
   end if
end subroutine require

end program test_sweep_bin_mask
