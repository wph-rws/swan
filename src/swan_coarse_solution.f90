module swan_coarse_solution
!
!     The solution on the coarse grid of NUMERIC ... COARSE [factor], kept
!     until the computation on the full grid takes it as its first guess.
!
!     A stationary computation that starts from nothing makes a first guess
!     with the second-generation source terms (the first iteration of
!     SWCOMP) and iterates from there. With NUMERIC COARSE, swan_coarse_init
!     first solves the same problem on every [factor]-th grid line. At the
!     start of its second iteration SWCOMP calls second_iteration (below),
!     which puts the coarse solution, interpolated linearly along both grid
!     directions, in the place of the first guess.
!
!     The coarse grid does not see everything that the full grid sees: a
!     dam or a shoal between two coarse lines lets waves through that the
!     full grid stops. Behind it the coarse solution is far too high, and
!     the limiter lets the iteration take that away only a little per step.
!     The first guess of the full grid does have that shelter in it, and the
!     first guess of the coarse grid does not. So where the first guess of
!     the full grid has less wave energy than that of the coarse grid, the
!     coarse spectrum is lowered by that ratio. It is never raised: where
!     there is little energy the solution and the first guess can differ by
!     a large factor, and raising by the ratio started sheltered water on
!     examples/voordelta more than a metre too high.
!
!     A first guess may change how fast the iteration gets to its answer,
!     not the answer. Two things in SWAN can make the answer depend on where
!     the iteration started, and this module stays away from both:
!
!     - A sweep skips a grid point when one of its two upwind neighbours is
!       not a grid point (SWOMPU returns at once). The spectral bins of that
!       sweep then keep the value they started with for the whole
!       computation: zero, or the boundary condition. So a point of the full
!       grid only gets the coarse solution when its four neighbours are all
!       grid points, so that the four sweeps compute every bin of it again.
!
!     - Without linear wave growth, which is off by default, a spectrum of
!       zero stays zero. A pond or a narrow channel that the coarse grid
!       does not resolve has its waves from the first guess alone. So a
!       coarse cell is only used (usable, below) when the full grid has no
!       land, no dry point and no obstacle in that cell or on its sides,
!       and when each of its four corners has the same neighbours on the
!       coarse grid as on the full grid. The same sweeps have then computed
!       such a corner on the coarse grid as compute it on the full grid;
!       the bins that no sweep computes hold the boundary condition, or
!       zero, on both. A point where the coarse solution has no energy
!       keeps its first guess as well.
!
!     Everywhere else the first guess of SWCOMP stays as it is.
!
   use swan_physical_settings, only: DEPMIN
   use swan_io_units, only: PRINTF, SCREEN
   use swan_parallel_state, only: IAMMASTER
   implicit none(type, external)
   private

   public :: coarse_solution_t, COARSE_SOLUTION, is_grid_point, has_four_neighbours

   type :: coarse_solution_t
      logical :: collecting = .false. ! the coarse computation runs: keep the energy of its first guess
      logical :: ready = .false. ! the coarse solution waits for the computation on the full grid
      integer :: factor = 0 ! number of meshes of the full grid in one coarse mesh
      integer, allocatable :: ix_full(:) ! column of the full grid of each coarse column
      integer, allocatable :: iy_full(:) ! row of the full grid of each coarse row
      integer, allocatable :: kgrpnt(:,:) ! grid point index on the coarse grid
      logical, allocatable :: usable(:,:) ! the coarse cell with this lower left corner is used
      real, allocatable :: ac2(:,:,:) ! action density on the coarse grid
      real, allocatable :: first_guess_energy(:) ! wave energy of the first guess on the coarse grid
   contains
   procedure :: second_iteration
   procedure :: clear => clear_coarse_solution
   end type coarse_solution_t

!  The one coarse solution of the run. swan_coarse_init fills it just before
!  SWCOMP is called for the full grid, and SWCOMP uses it up.
   type(coarse_solution_t), save :: COARSE_SOLUTION

contains

!  Whether (ix,iy) lies in the grid and is a grid point (index 1 stands for
!  a point that is left out of the computation).
pure logical function is_grid_point(kgrpnt, ix, iy)
   integer, intent(in) :: kgrpnt(:,:)
   integer, intent(in) :: ix, iy

   is_grid_point = .false.
   if (ix < 1 .or. ix > size(kgrpnt, 1)) return
   if (iy < 1 .or. iy > size(kgrpnt, 2)) return
   is_grid_point = kgrpnt(ix,iy) > 1
end function is_grid_point

!  Whether the four neighbours of (ix,iy) are grid points, so that all four
!  sweeps compute this point.
pure logical function has_four_neighbours(kgrpnt, ix, iy)
   integer, intent(in) :: kgrpnt(:,:)
   integer, intent(in) :: ix, iy

   has_four_neighbours = is_grid_point(kgrpnt, ix - 1, iy) .and. is_grid_point(kgrpnt, ix + 1, iy) .and. &
      is_grid_point(kgrpnt, ix, iy - 1) .and. is_grid_point(kgrpnt, ix, iy + 1)
end function has_four_neighbours

!  The wave energy of one spectrum, but for a constant factor: only ratios
!  of it are used.
pure real function wave_energy(spectrum, spcsig)
   real, intent(in) :: spectrum(:,:) ! action density (MDC,MSC)
   real, intent(in) :: spcsig(:) ! relative frequencies (MSC)
   integer :: is

   wave_energy = 0.
   do is = 1, size(spcsig)
      wave_energy = wave_energy + spcsig(is)**2 * sum(spectrum(:,is))
   end do
end function wave_energy

!  Called by one thread, at the start of the second iteration of SWCOMP,
!  when AC2 holds the first guess. In the coarse computation it keeps the
!  energy of that first guess; in the computation on the full grid it puts
!  the coarse solution in. Does nothing without NUMERIC COARSE.
subroutine second_iteration(self, ac2, spcsig, kgrpnt, depth)
   class(coarse_solution_t), intent(inout) :: self
   real, intent(inout) :: ac2(:,:,:) ! action density (MDC,MSC,MCGRD)
   real, intent(in) :: spcsig(:) ! relative frequencies (MSC)
   integer, intent(in) :: kgrpnt(:,:) ! grid point index (MXC,MYC)
   real, intent(in) :: depth(:) ! water depth per grid point (MCGRD)

   integer :: ix, iy, ip, icx, icy, mxc_c, myc_c
   integer :: p00, p10, p01, p11
   integer :: wet, filled
   real :: tx, ty, w00, w10, w01, w11
   real :: energy, energy_coarse_guess
   real, allocatable :: spectrum(:,:)

   if (self%collecting) then
      allocate(self%first_guess_energy(size(ac2, 3)))
      do ip = 1, size(ac2, 3)
         self%first_guess_energy(ip) = wave_energy(ac2(:,:,ip), spcsig)
      end do
      self%collecting = .false.
      return
   end if
   if (.not. self%ready) return

   mxc_c = size(self%ix_full)
   myc_c = size(self%iy_full)
   allocate(spectrum(size(ac2, 1),size(ac2, 2)))
   wet = 0
   filled = 0

   do iy = 1, size(kgrpnt, 2)
!     the coarse cell this row lies in; the last cell may be narrower
      icy = min(myc_c - 1, (iy - 1) / self%factor + 1)
      ty = real(iy - self%iy_full(icy)) / real(self%iy_full(icy+1) - self%iy_full(icy))
      do ix = 1, size(kgrpnt, 1)
         ip = kgrpnt(ix,iy)
         if (ip <= 1) cycle
         if (depth(ip) <= DEPMIN) cycle
         wet = wet + 1
         if (.not. has_four_neighbours(kgrpnt, ix, iy)) cycle

         icx = min(mxc_c - 1, (ix - 1) / self%factor + 1)
         if (.not. self%usable(icx,icy)) cycle
         tx = real(ix - self%ix_full(icx)) / real(self%ix_full(icx+1) - self%ix_full(icx))

         p00 = self%kgrpnt(icx,icy)
         p10 = self%kgrpnt(icx+1,icy)
         p01 = self%kgrpnt(icx,icy+1)
         p11 = self%kgrpnt(icx+1,icy+1)
         w00 = (1. - tx) * (1. - ty)
         w10 = tx * (1. - ty)
         w01 = (1. - tx) * ty
         w11 = tx * ty
         spectrum = w00 * self%ac2(:,:,p00) + w10 * self%ac2(:,:,p10) + &
            w01 * self%ac2(:,:,p01) + w11 * self%ac2(:,:,p11)
         energy_coarse_guess = w00 * self%first_guess_energy(p00) + w10 * self%first_guess_energy(p10) + &
            w01 * self%first_guess_energy(p01) + w11 * self%first_guess_energy(p11)
         if (.not. energy_coarse_guess > 0.) cycle
         if (.not. wave_energy(spectrum, spcsig) > 0.) cycle

         energy = wave_energy(ac2(:,:,ip), spcsig)
         ac2(:,:,ip) = spectrum * min(1., energy / energy_coarse_guess)
         filled = filled + 1
      end do
   end do

   write(PRINTF, 100) filled, wet
   if (IAMMASTER .and. SCREEN /= PRINTF) write(SCREEN, 100) filled, wet
100 format(' NUMERIC COARSE: the coarse solution replaces the first guess in ', I0, &
       ' of ', I0, ' wet grid points')

   call self%clear()
end subroutine second_iteration

subroutine clear_coarse_solution(self)
   class(coarse_solution_t), intent(inout) :: self

   self%collecting = .false.
   self%ready = .false.
   if (allocated(self%ix_full)) deallocate(self%ix_full)
   if (allocated(self%iy_full)) deallocate(self%iy_full)
   if (allocated(self%kgrpnt)) deallocate(self%kgrpnt)
   if (allocated(self%usable)) deallocate(self%usable)
   if (allocated(self%ac2)) deallocate(self%ac2)
   if (allocated(self%first_guess_energy)) deallocate(self%first_guess_energy)
end subroutine clear_coarse_solution

end module swan_coarse_solution
