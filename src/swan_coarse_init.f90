module swan_coarse_init
!
!     NUMERIC ... COARSE [factor]: before a stationary computation on a
!     structured grid, solve the same problem on every [factor]-th grid line
!     and keep that solution as the first guess of the computation itself
!     (an option of this fork, off by default).
!
!     An iteration on the coarse grid takes about [factor]**2 times less
!     work. The coarse solution is not the answer, only a start that is
!     mostly closer to it than the second-generation first guess.
!     swan_coarse_solution says where the computation takes it over and
!     where it keeps its own first guess.
!
!     The coarse problem is the full one, sampled. The coarse grid has the
!     first, every [factor]-th and the last line of the full grid in each
!     direction, and a coarse point takes its depth, wind and other input
!     (COMPDA) and its starting spectrum from the point of the full grid at
!     the same place. The starting spectrum holds the boundary condition, so
!     a boundary on a line that is kept comes along by itself. A boundary
!     that follows the wet edge inside the grid can fall between two coarse
!     lines. The coarse grid then ends one line further in, at a point that
!     has no boundary condition, and no waves would come in. Such a coarse
!     edge point takes the spectrum of the nearest boundary point of the
!     full grid, if there is one less than [factor] lines away.
!
!     On a regular grid SWCOMP takes one mesh size for the whole grid. When
!     the number of meshes is not a multiple of [factor], the last coarse
!     mesh is shorter than the others, and the coarse computation treats it
!     as if it had the full length. On a curvilinear grid the coordinates
!     are used and the last mesh is right.
!
!     SWCOMP and the routines below it take the size of the grid, and some
!     of its arrays, from modules and not from their arguments. So this
!     routine puts the coarse grid in those module variables, calls SWCOMP
!     and puts the full grid back. SWMAIN does the same with MXC, MYC and
!     MCGRD to let SWOBST work on the global grid. Parts of SWAN that keep
!     more per grid point than COMPDA and the spectra are not supported;
!     the option is then ignored with a warning.
!
   use swan_computation, only: SWCOMP
   use swan_coarse_solution, only: COARSE_SOLUTION, is_grid_point, has_four_neighbours
   use swan_services, only: SWOBST
   use swan_service_interfaces, only: MSGERR
   use swan_io_units, only: PRINTF, SCREEN
   use swan_computational_grid, only: MXC, MYC, MCGRD, NX, NY, DX, DY, ONED
   use swan_computational_grid_kind, only: OPTG
   use swan_global_grid, only: MXCGL, MYCGL, MCGRDGL
   use swan_spectral_grid, only: MDC, MSC
   use swan_compda_layout, only: MCMVAR, JDP2, JHSIBC
   use swan_physical_settings, only: DEPMIN
   use swan_physics_selection, only: IWIND, IWCAP, IQUAD, ITRIAD, IBIPH, &
      IDIFFR, IBRAG, IGEN, IQCM, MODGAM
   use swan_numerics, only: PNUMS, PNUMS_COARSE, PNUMS_LIMGRW, PNUMS_ALFA, &
      NSTATC, NSTATM, MXITNS, LADDS, LSETUP, LSRFB, NUMOBS
   use swan_propagation_scheme, only: PROPSC
   use swan_spherical_geometry, only: KREPTX
   use swan_run_mode, only: ICOND
   use swan_test_output, only: NPTST, NPTSTA
   use swan_diffraction_state, only: diffraction_state_t
   use swan_triad_state, only: triad_state_t
   use swan_snl4_tables, only: snl4_tables_t
   use swan_spectral_powers, only: spectral_powers_t
   use swan_source_workspaces, only: thread_workspaces_t
   use M_GENARR, only: AC2, KGRPNT, XCGRID, YCGRID, SPCSIG, SPCDIR
   use M_PARALL, only: PARLL, IAMMASTER, MXF, MXL, MYF, MYL
   implicit none(type, external)
   private

   public :: compute_coarse_solution

contains

!  Called by SWMAIN just before the computation of a COMPUTE command, when
!  the deck has NUMERIC COARSE. Leaves the coarse solution in
!  COARSE_SOLUTION, or leaves that empty when the option does not apply.
subroutine compute_coarse_solution(compda, cross, triads, snl4, spectral_powers, thread_workspaces)
   real, intent(in) :: compda(:,:) ! input fields of the full grid (MCGRD,MCMVAR)
   integer, intent(in) :: cross(2,MCGRD) ! obstacles between neighbours on the full grid; only there with obstacles
   type(triad_state_t), intent(in) :: triads
   type(snl4_tables_t), intent(inout) :: snl4
   type(spectral_powers_t), intent(inout) :: spectral_powers
   type(thread_workspaces_t), intent(inout) :: thread_workspaces

   integer :: factor, mxc_c, myc_c, mcgrd_c
   integer :: icx, icy, ix, iy, jx, jy, ip, ip_c, nearest, distance, istat
   integer :: xytst_c(1)

   integer, allocatable :: ix_full(:), iy_full(:)
   integer, allocatable :: kgrpnt_c(:,:), cross_c(:,:)
   real, allocatable :: xcgrid_c(:,:), ycgrid_c(:,:)
   real, allocatable :: compda_c(:,:), ac2_c(:,:,:), ac1_c(:,:,:)
   logical, allocatable :: usable(:,:)
   type(diffraction_state_t) :: diffr_c
   type(triad_state_t) :: triads_c

!  the full grid, while the module variables hold the coarse one
   integer :: mxc_f, myc_f, mcgrd_f, nx_f, ny_f
   integer :: mxcgl_f, mycgl_f, mcgrdgl_f, mxf_f, mxl_f, myf_f, myl_f
   real :: dx_f, dy_f
   integer, allocatable :: kgrpnt_f(:,:)
   real, allocatable :: xcgrid_f(:,:), ycgrid_f(:,:), ac2_f(:,:,:)

!  settings that SWCOMP changes while it runs
   integer :: nptst_f, nptsta_f, iwind_f, iwcap_f, iquad_f
   real :: limgrw_f, alfa_f
   logical :: ladds_f, modgam_f

   call COARSE_SOLUTION%clear()
   factor = nint(PNUMS(PNUMS_COARSE))
   if (factor < 2) return

!  Where the option does not apply it is switched off for the rest of the
!  run, so that a run of many time steps says so once.
   if (NSTATC /= 0) then
      call ignore('applies to stationary computations only')
   else if (ICOND == 4) then
!     a second COMPUTE, or a hotfile: there is no first guess to replace
      call ignore('is not used when the computation starts from an earlier solution')
   else if (OPTG == 5) then
      call ignore('applies to structured grids only')
   else if (ONED) then
      call ignore('applies to 2D grids only')
   else if (PARLL) then
      call ignore('is not supported in a parallel MPI run')
   else if (KREPTX > 0) then
      call ignore('is not supported on repeating grids')
   else if (LSETUP > 0 .or. IQCM > 0 .or. IGEN == 4 .or. IQUAD >= 51 .or. IBRAG > 0 .or. LSRFB) then
      call ignore('is not supported with set-up, QCM, XNL, Bragg scattering or surf beat')
   else if (MXC < 2 * factor + 1 .or. MYC < 2 * factor + 1) then
      call ignore('needs a grid of more than twice [factor] meshes in each direction')
   end if
   if (.not. PNUMS(PNUMS_COARSE) > 0.) return

!  The coarse lines: the first, every [factor]-th, and the last.
   call coarse_lines(MXC, ix_full)
   call coarse_lines(MYC, iy_full)
   mxc_c = size(ix_full)
   myc_c = size(iy_full)

!  The coarse grid: a coarse point is a grid point when the point of the
!  full grid at its place is one. Index 1 stands for "no grid point", as in
!  KGRPNT.
   allocate(kgrpnt_c(mxc_c,myc_c), xcgrid_c(mxc_c,myc_c), ycgrid_c(mxc_c,myc_c))
   mcgrd_c = 1
   do icy = 1, myc_c
      do icx = 1, mxc_c
         ix = ix_full(icx)
         iy = iy_full(icy)
         xcgrid_c(icx,icy) = XCGRID(ix,iy)
         ycgrid_c(icx,icy) = YCGRID(ix,iy)
         if (KGRPNT(ix,iy) > 1) then
            mcgrd_c = mcgrd_c + 1
            kgrpnt_c(icx,icy) = mcgrd_c
         else
            kgrpnt_c(icx,icy) = 1
         end if
      end do
   end do
   if (mcgrd_c == 1) return

!  Input fields and starting spectra, taken from the same place on the full
!  grid.
   allocate(compda_c(mcgrd_c,MCMVAR), ac2_c(MDC,MSC,mcgrd_c), stat=istat)
   if (istat /= 0) then
      call ignore('has not enough memory for the coarse grid')
      return
   end if
   compda_c(1,:) = compda(1,:)
   ac2_c(:,:,1) = 0.
   do icy = 1, myc_c
      do icx = 1, mxc_c
         ip_c = kgrpnt_c(icx,icy)
         if (ip_c <= 1) cycle
         ip = KGRPNT(ix_full(icx),iy_full(icy))
         compda_c(ip_c,:) = compda(ip,:)
         ac2_c(:,:,ip_c) = AC2(:,:,ip)
      end do
   end do

!  A coarse edge point that lies inside the full grid has no boundary
!  condition of its own: it takes that of the nearest boundary point of the
!  full grid less than [factor] lines away. A boundary point is an edge
!  point of the full grid with a spectrum that is not zero.
   do icy = 1, myc_c
      do icx = 1, mxc_c
         ip_c = kgrpnt_c(icx,icy)
         if (ip_c <= 1) cycle
         if (has_four_neighbours(kgrpnt_c, icx, icy)) cycle
         ix = ix_full(icx)
         iy = iy_full(icy)
         if (.not. has_four_neighbours(KGRPNT, ix, iy)) cycle
         nearest = 0
         distance = huge(1)
         do jy = max(1, iy - factor + 1), min(MYC, iy + factor - 1)
            do jx = max(1, ix - factor + 1), min(MXC, ix + factor - 1)
               ip = KGRPNT(jx,jy)
               if (ip <= 1) cycle
               if ((jx - ix)**2 + (jy - iy)**2 >= distance) cycle
               if (has_four_neighbours(KGRPNT, jx, jy)) cycle
               if (compda(ip,JDP2) <= DEPMIN) cycle
               if (.not. any(AC2(:,:,ip) > 0.)) cycle
               nearest = ip
               distance = (jx - ix)**2 + (jy - iy)**2
            end do
         end do
         if (nearest > 0) then
            ac2_c(:,:,ip_c) = AC2(:,:,nearest)
            compda_c(ip_c,JHSIBC) = compda(nearest,JHSIBC)
         end if
      end do
   end do

!  The coarse cells that the full grid takes over (see
!  swan_coarse_solution): no land, dry point or obstacle in the cell or on
!  its sides, and corners that have the same neighbours on both grids.
!  CROSS(1,.) is the link of a point with its neighbour at ix-1, CROSS(2,.)
!  that with its neighbour at iy-1 (SWOBST).
   allocate(usable(mxc_c-1,myc_c-1))
   do icy = 1, myc_c - 1
      do icx = 1, mxc_c - 1
         usable(icx,icy) = same_neighbours(icx, icy) .and. same_neighbours(icx + 1, icy) .and. &
            same_neighbours(icx, icy + 1) .and. same_neighbours(icx + 1, icy + 1)
         do iy = iy_full(icy), iy_full(icy+1)
            do ix = ix_full(icx), ix_full(icx+1)
               if (.not. usable(icx,icy)) exit
               ip = KGRPNT(ix,iy)
               if (ip <= 1) then
                  usable(icx,icy) = .false.
               else if (compda(ip,JDP2) <= DEPMIN) then
                  usable(icx,icy) = .false.
               else if (NUMOBS > 0) then
                  if (ix > ix_full(icx) .and. cross(1,ip) /= 0) usable(icx,icy) = .false.
                  if (iy > iy_full(icy) .and. cross(2,ip) /= 0) usable(icx,icy) = .false.
               end if
            end do
         end do
      end do
   end do

!  What SWMAIN sets up for the full grid, here for the coarse one.
   if (NSTATM == 1 .and. MXITNS > 1 .or. PROPSC == 3) then
      allocate(ac1_c(MDC,MSC,mcgrd_c))
      ac1_c = 0.
   else
      allocate(ac1_c(0,0,0))
   end if
   allocate(cross_c(2,mcgrd_c))
   cross_c = 0
   triads_c%collinear = triads%collinear
   call triads_c%resize(ITRIAD, MSC, mcgrd_c, IBIPH, istat)
   if (istat /= 0) then
      call ignore('has not enough memory for the coarse grid')
      return
   end if
   if (IDIFFR == 1) then
      call diffr_c%resize(mcgrd_c)
   else
      call diffr_c%resize(0)
   end if
   xytst_c(1) = 0

   call put_coarse_grid_in_modules()
   if (NUMOBS > 0) call SWOBST(XCGRID, YCGRID, KGRPNT, cross_c)

   write(PRINTF, 100) factor, mxc_c, myc_c, mcgrd_c - 1
   if (IAMMASTER .and. SCREEN /= PRINTF) write(SCREEN, 100) factor, mxc_c, myc_c, mcgrd_c - 1
100 format(/, ' NUMERIC COARSE: computation on a grid that is ', I0, ' times as coarse (', I0, ' x ', I0, &
       ' lines, ', I0, ' grid points)')

!  SWCOMP hands the first guess of the coarse grid to COARSE_SOLUTION at the
!  start of its second iteration.
   COARSE_SOLUTION%collecting = .true.
   call SWCOMP(ac1_c, AC2, compda_c, SPCDIR, SPCSIG, xytst_c, 1, KGRPNT, XCGRID, YCGRID, &
      cross_c, diffr_c, triads_c, snl4, spectral_powers, thread_workspaces)
   COARSE_SOLUTION%collecting = .false.

   call put_full_grid_back()

   write(PRINTF, 110)
   if (IAMMASTER .and. SCREEN /= PRINTF) write(SCREEN, 110)
110 format(' NUMERIC COARSE: computation on the full grid', /)

!  With [mxitst] = 1 the coarse computation is no more than a first guess.
   if (.not. allocated(COARSE_SOLUTION%first_guess_energy)) return

   COARSE_SOLUTION%factor = factor
   call move_alloc(ix_full, COARSE_SOLUTION%ix_full)
   call move_alloc(iy_full, COARSE_SOLUTION%iy_full)
   call move_alloc(kgrpnt_c, COARSE_SOLUTION%kgrpnt)
   call move_alloc(usable, COARSE_SOLUTION%usable)
   call move_alloc(ac2_c, COARSE_SOLUTION%ac2)
   COARSE_SOLUTION%ready = .true.

contains

subroutine ignore(reason)
   character(len=*), intent(in) :: reason

   call MSGERR(1, 'NUMERIC COARSE ' // reason // '; ignored')
   PNUMS(PNUMS_COARSE) = 0.
end subroutine ignore

subroutine coarse_lines(n_full, lines)
   integer, intent(in) :: n_full
   integer, allocatable, intent(out) :: lines(:)
   integer :: n, i

   n = (n_full - 1) / factor + 1
   if (1 + (n - 1) * factor < n_full) n = n + 1
   allocate(lines(n))
   do i = 1, n - 1
      lines(i) = 1 + (i - 1) * factor
   end do
   lines(n) = n_full
end subroutine coarse_lines

!  Whether a coarse point has a neighbour on each side where the point of
!  the full grid at its place has one, and only there. The same sweeps then
!  compute it on both grids.
logical function same_neighbours(jcx, jcy)
   integer, intent(in) :: jcx, jcy
   integer :: jx, jy

   jx = ix_full(jcx)
   jy = iy_full(jcy)
   same_neighbours = &
      (is_grid_point(kgrpnt_c, jcx - 1, jcy) .eqv. is_grid_point(KGRPNT, jx - 1, jy)) .and. &
      (is_grid_point(kgrpnt_c, jcx + 1, jcy) .eqv. is_grid_point(KGRPNT, jx + 1, jy)) .and. &
      (is_grid_point(kgrpnt_c, jcx, jcy - 1) .eqv. is_grid_point(KGRPNT, jx, jy - 1)) .and. &
      (is_grid_point(kgrpnt_c, jcx, jcy + 1) .eqv. is_grid_point(KGRPNT, jx, jy + 1))
end function same_neighbours

!  From here to put_full_grid_back the module variables describe the coarse
!  grid. Nothing in between may return early.
subroutine put_coarse_grid_in_modules()
!     the size of the grid, which dimensions the arrays of SWCOMP
   mxc_f = MXC
   myc_f = MYC
   mcgrd_f = MCGRD
   nx_f = NX
   ny_f = NY
   MXC = mxc_c
   MYC = myc_c
   MCGRD = mcgrd_c
   NX = mxc_c - 1
   NY = myc_c - 1
!     the mesh size of a regular grid
   dx_f = DX
   dy_f = DY
   DX = DX * real(factor)
   DY = DY * real(factor)
!     the grid of all processes together, which the sweeps are laid out
!     with; in a run without MPI it is the same grid
   mxcgl_f = MXCGL
   mycgl_f = MYCGL
   mcgrdgl_f = MCGRDGL
   mxf_f = MXF
   mxl_f = MXL
   myf_f = MYF
   myl_f = MYL
   MXCGL = mxc_c
   MYCGL = myc_c
   MCGRDGL = mcgrd_c
   MXF = 1
   MXL = mxc_c
   MYF = 1
   MYL = myc_c
!     the arrays that SWSTPC and SWBIPM read from M_GENARR
   call move_alloc(AC2, ac2_f)
   call move_alloc(ac2_c, AC2)
   call move_alloc(KGRPNT, kgrpnt_f)
   call move_alloc(kgrpnt_c, KGRPNT)
   call move_alloc(XCGRID, xcgrid_f)
   call move_alloc(xcgrid_c, XCGRID)
   call move_alloc(YCGRID, ycgrid_f)
   call move_alloc(ycgrid_c, YCGRID)
!     no test points and no source terms for output: both belong to the
!     full grid
   nptst_f = NPTST
   nptsta_f = NPTSTA
   ladds_f = LADDS
   NPTST = 0
   NPTSTA = 1
   LADDS = .false.
!     SWCOMP switches MODGAM off when the iteration has settled, and it
!     changes the next five for its first guess and puts them back at the
!     second iteration, so not when [mxitst] is 1
   modgam_f = MODGAM
   iwind_f = IWIND
   iwcap_f = IWCAP
   iquad_f = IQUAD
   limgrw_f = PNUMS(PNUMS_LIMGRW)
   alfa_f = PNUMS(PNUMS_ALFA)
end subroutine put_coarse_grid_in_modules

subroutine put_full_grid_back()
   MXC = mxc_f
   MYC = myc_f
   MCGRD = mcgrd_f
   NX = nx_f
   NY = ny_f
   DX = dx_f
   DY = dy_f
   MXCGL = mxcgl_f
   MYCGL = mycgl_f
   MCGRDGL = mcgrdgl_f
   MXF = mxf_f
   MXL = mxl_f
   MYF = myf_f
   MYL = myl_f
   call move_alloc(AC2, ac2_c)
   call move_alloc(ac2_f, AC2)
   call move_alloc(KGRPNT, kgrpnt_c)
   call move_alloc(kgrpnt_f, KGRPNT)
   call move_alloc(XCGRID, xcgrid_c)
   call move_alloc(xcgrid_f, XCGRID)
   call move_alloc(YCGRID, ycgrid_c)
   call move_alloc(ycgrid_f, YCGRID)
   NPTST = nptst_f
   NPTSTA = nptsta_f
   LADDS = ladds_f
   MODGAM = modgam_f
   IWIND = iwind_f
   IWCAP = iwcap_f
   IQUAD = iquad_f
   PNUMS(PNUMS_LIMGRW) = limgrw_f
   PNUMS(PNUMS_ALFA) = alfa_f
end subroutine put_full_grid_back

end subroutine compute_coarse_solution

end module swan_coarse_init
