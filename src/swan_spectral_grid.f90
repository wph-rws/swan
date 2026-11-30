module swan_spectral_grid
!
!     The discretisation of the spectrum: how many frequencies and directions
!     the action density is resolved on, and how they are spaced.
!
!     MSC and MDC are the two most-used symbols in the whole of SWCOMM3 -- 38
!     and 35 of its 56 importers -- because every routine that touches a
!     spectrum needs its shape. They came with the grid geometry, the physics
!     settings and the source-term coefficients attached.
!
!     Fixed by the CGRID command before the computation starts and read-only
!     from then on.
!
   implicit none(type, external)
   private

   public :: MSC, MDC, MTC
   public :: DDIR, FRINTF, FRINTH
   public :: SPDIR1, SPDIR2, FULCIR, SLOW, SHIG
   public :: MSC4MI, MSC4MA, MDC4MI, MDC4MA
   public :: spectral_window_t
   public :: sweep_window_covers_active_bins
   public :: direction_segments

!     Non-owning view of the active part of the spectrum for one sweep.
!     The solvers retain ownership of the thread-local arrays and counters;
!     grouping their aliases here lets propagation and source-term kernels
!     receive the window as one compiler-checked value.  The four dynamic
!     bounds remain pointer views; the scalar sweep counters live in the view
!     itself so they cannot outlive a stack target.
!
!     IDCMIN, IDCMAX, IDDLOW and IDDTOP are running counters of directions:
!     they go below 1 or above MDC when the range crosses the seam between
!     direction MDC and direction 1, and lie between 1 - MDC and MDC + 1
!     (see SWPSEL). A loop over such a range finds the direction with
!
!         ID = IDDUM
!         IF (ID.LT.1) ID = ID + MDC
!         IF (ID.GT.MDC) ID = ID - MDC
!
!     which gives the same ID as upstream's MOD ( IDDUM - 1 + MDC , MDC ) + 1
!     for every IDDUM up to 2 MDC, without an integer division for each bin.
   type :: spectral_window_t
      integer, pointer, contiguous :: idcmin(:) => null()
      integer, pointer, contiguous :: idcmax(:) => null()
      integer, pointer, contiguous :: iscmin(:) => null()
      integer, pointer, contiguous :: iscmax(:) => null()
      integer :: isstop
      integer :: iddlow
      integer :: iddtop
      integer :: idwmin
      integer :: idwmax
!     Whether the bins of the sweep are exactly IDCMIN(IS) to IDCMAX(IS) at
!     every frequency: one sector without a gap, and no bin outside it
!     (set by SWPSEL and SwanSweepSel). A routine that wants to step over
!     the sector without a look at ANYBIN must ask this first.
      logical :: exact_sector = .false.
!     Whether all frequencies 1..MSC share the same non-empty direction range
!     IDCMIN(1)..IDCMAX(1) (always true without a current when IDTOT > 0),
!     together with its 1 or 2 contiguous direction segments in sweep order.
      logical :: same_range = .false.
      integer :: nseg = 0
      integer :: seg_first(2) = 1
      integer :: seg_last(2) = 0
   end type spectral_window_t

!     MSC : number of frequencies
!     MDC : number of directions
!     MTC : number of time steps in a nonstationary run
   integer :: MSC, MDC, MTC

!     DDIR   : mesh size in theta-direction, (SPDIR2-SPDIR1)/MDC
!     FRINTF : frequency integration factor, ln(sigma(i+1)/sigma(i))
!     FRINTH : sqrt of the frequency ratio between neighbouring bins
   real :: DDIR, FRINTF, FRINTH

!     SPDIR1, SPDIR2 : first and last direction of the spectral grid
!     FULCIR : whether the directional grid covers the full circle
   real :: SPDIR1, SPDIR2
   logical :: FULCIR

!     SLOW, SHIG : lowest and highest sigma of the spectral grid, 2*PI times
!                  the lowest and highest frequency. FRINTF is derived from
!                  their ratio, so the three belong together.
   real :: SLOW, SHIG

!     Bounds of the extended frequency and direction range the quadruplet
!     routines work on: the interactions reach outside the computed grid, so
!     their arrays run from MSC4MI to MSC4MA rather than from 1 to MSC.
   integer :: MSC4MI, MSC4MA, MDC4MI, MDC4MA

contains

!  The directions ID_LOW to ID_HIGH of a sweep as one or two runs of
!  consecutive bins.
!
!  A sweep selector counts the directions of a sector on from its first one,
!  so a sector that crosses direction 1 starts at zero or below (SWPSEL) and
!  its bins are found by adding MDC. A loop that does so for every bin cannot
!  work on several directions at once. Here the sector is cut at direction 1
!  instead: FIRST(1) to LAST(1), and if the sector crosses direction 1 also
!  FIRST(2) to LAST(2), are ordinary bin numbers between 1 and MDC. NSEG is
!  the number of runs: none for an empty sector, one, or two. A sector of MDC
!  directions or more is the whole circle, 1 to MDC.
pure subroutine direction_segments(id_low, id_high, nseg, first, last)
   integer, intent(in) :: id_low, id_high
   integer, intent(out) :: nseg, first(2), last(2)

   integer :: lo, hi

   first = 1
   last = 0
   if ( id_high < id_low ) then
      nseg = 0
   else if ( id_high - id_low + 1 >= MDC ) then
      nseg = 1
      first(1) = 1
      last(1) = MDC
   else
      lo = modulo(id_low - 1, MDC) + 1
      hi = modulo(id_high - 1, MDC) + 1
      if ( lo <= hi ) then
         nseg = 1
         first(1) = lo
         last(1) = hi
      else
         nseg = 2
         first(1) = lo
         last(1) = MDC
         first(2) = 1
         last(2) = hi
      end if
   end if
end subroutine direction_segments

!  Whether every active bin of the sweep lies inside IDCMIN..IDCMAX.
!
!  Source-term kernels accumulate over IS = 1, ISSTOP and the directional
!  sector IDCMIN(IS)..IDCMAX(IS), while ADDDIS reads every bin for which
!  ANYBIN is set.  The two sets are not the same everywhere: SWPSEL widens the
!  sector to the full circle as soon as it counts more than one, but
!  SwanSweepSel keeps only the last pair of boundaries, so with a current an
!  unstructured sweep can leave active bins outside the sector.  Any consumer
!  that wants to touch only the sector must ask this first and fall back to the
!  full spectrum when it is false.  The test is made against ANYBIN itself, so
!  it stays valid whatever a sweep selector does.  SOURCE once cleared its
!  budgets per sector behind this check; it clears them whole again because
!  that is cheaper, so there is no caller at present.  The function stays
!  because the pitfall it guards against does.
logical function sweep_window_covers_active_bins(WINDOW, ANYBIN) result(covers)
   type(spectral_window_t), intent(in) :: WINDOW
   logical, intent(in) :: ANYBIN(MDC,MSC)

   integer :: id, is, lo, hi

   covers = .false.
   do is = 1, MSC
      if ( is > WINDOW%isstop ) then
!           the sector loop does not reach this frequency at all
         if ( any(ANYBIN(1:MDC,is)) ) return
         cycle
      end if
      lo = WINDOW%idcmin(is)
      hi = WINDOW%idcmax(is)
      do id = 1, MDC
         if ( .not.ANYBIN(id,is) ) cycle
         if ( id     >= lo .and. id     <= hi ) cycle
         if ( id-MDC >= lo .and. id-MDC <= hi ) cycle
         return
      end do
   end do
   covers = .true.
end function sweep_window_covers_active_bins

end module swan_spectral_grid
