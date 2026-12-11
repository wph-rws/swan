module m_propcache
   use, intrinsic :: iso_fortran_env, only: int16, int32
   implicit none(type, external)
   private

   logical, public, save :: prop_cache_valid = .false.
   logical, public, save :: prop_cache_old_valid = .false.
   real, public, allocatable, save :: prop_kwave(:,:)
   real, public, allocatable, save :: prop_cgo(:,:)
   real, public, allocatable, save :: prop_dmw(:,:)
   real, public, allocatable, save :: prop_kwave_old(:,:)
   real, public, allocatable, save :: prop_cgo_old(:,:)
   real, public, allocatable, save :: prop_dmw_old(:,:)
   real, public, allocatable, save :: prop_sinh2(:,:), prop_tanh2(:,:)
   real, public, allocatable, save :: prop_sinh2kd(:,:)
   real, public, allocatable, save :: prop_dep(:), prop_mud(:), prop_spcsig(:)
   real, public, allocatable, save :: prop_dep_old(:), prop_mud_old(:)
   real, public, save :: prop_depmin_cached = -1.
   integer, public, save :: prop_imud_cached = -1
!  The mud parameters and the acceleration of gravity the tables were made
!  with: a deck can change them between two COMPUTE commands.
   real, public, save :: prop_pmud_cached(5) = -1., prop_grav_cached = -1.
!  Set when the tables did not fit in memory: SWAPRE then leaves the cache
!  off until prop_cache_reset is called (at the end of the run, SWCLME).
   logical, public, save :: prop_cache_no_room = .false.

!  Per-sweep geometry, stencil, sector and refraction cache for structured
!  grids. Built once in SWP_CACHE_PREPARE before the iteration loop of
!  SWCOMP and reused across iterations (and across consecutive fixed-depth
!  nonstationary time steps within one COMPUTE NONSTAT). Released on
!  return from the last time step, on stationary return, on error exit, or
!  via prop_cache_reset(), so there is no stale state across COMPUTE commands.
!  - swp_r(4, MCGRD, 4): [RDX(1), RDX(2), RDY(1), RDY(2)] per (IP, SWPDIR)
!  - swp_kc(6 or 12, MCGRD, 4): stencil addresses st_kc(2:7) for BSBT/SORDUP
!    or st_kc(2:13) for S&L (PROPSC == 3) per (IP, SWPDIR)
!  - swp_win(4, MCGRD, 4): [IDDLOW, IDDTOP, PROPSL, flags] per (IP, SWPDIR)
!  - swp_refr(3, MSC, MCGRD): sweep-independent centered differences along
!    grid xi and eta (entries 1..2) and refraction factor (entry 3) per
!    frequency and grid point, matching SPROSD's rounding order bit-for-bit
!  - swp_is_refr_max(MCGRD): highest frequency index with nonzero refraction
!    at point IP (0 when all frequencies have zero refraction)
!  - swp_cos_lat(MCGRD), swp_tan_lat_r(MCGRD): spherical latitude factors
!    indexed by grid point address IP (only allocated when KSPHER > 0)
!  Flag bits stored in swp_win(4, IP, SWPDIR):
!  - SWP_FLAG_FAST_OK: wet point with one exact non-empty sector, no active
!    obstacle link on this sweep and no budget output; SWOMPU can skip
!    stencil setup, SWGEOM, SPROXY, SWPSEL, SPROSD and DSPHER.
!  - SWP_FLAG_SKIP: upwind neighbour st_kc(2) or st_kc(3) is inactive (<= 1),
!    so SWOMPU returns immediately without updating this point.
!  - SWP_FLAG_ALL5_WET: all five centered-difference stencil points lie
!    inside the grid with DEP1 > DEPMIN and DEP2 > DEPMIN (matches SPROSD's
!    wet-neighbour guard for frequency shifting CAS under DYNDEP).
   integer(int16), parameter, public :: SWP_FLAG_FAST_OK    = 1_int16
   integer(int16), parameter, public :: SWP_FLAG_SKIP       = 2_int16
   integer(int16), parameter, public :: SWP_FLAG_ALL5_WET   = 4_int16
   integer(int16), parameter, public :: SWP_FLAG_GEOM_OK    = 8_int16
   integer(int16), parameter, public :: SWP_FLAG_SAME_RANGE = 16_int16
   integer(int16), parameter, public :: SWP_FLAG_NO_SHEAR   = 32_int16
   integer(int16), parameter, public :: SWP_FLAG_FULL_IS    = 64_int16

   logical, public, save :: swp_cache_valid = .false.
   logical, public, save :: swp_refr_valid = .false.
   integer, public, save :: swp_cache_last_it = -1
   integer, public, save :: swp_cache_mxc = -1, swp_cache_myc = -1, swp_cache_mcgrd = -1
   integer, public, save :: swp_cache_msc = -1, swp_cache_mdc = -1
   integer, public, save :: swp_cache_propsc = -1, swp_cache_kspher = -1
   integer, public, save :: swp_cache_irefr = -1, swp_cache_igradk = -1
   integer, public, save :: swp_cache_numobs = -1, swp_cache_icur = -1
   logical, public, save :: swp_cache_ladds = .false.
   logical, public, save :: swp_cache_dyndep = .false.
   logical, public, save :: swp_cache_use_lcton = .false.
   real, public, allocatable, save :: swp_r(:,:,:)
   integer(int32), public, allocatable, save :: swp_kc(:,:,:)
   integer(int16), public, allocatable, save :: swp_win(:,:,:)
   integer(int16), public, allocatable, save :: swp_idcmin(:,:,:)
   integer(int16), public, allocatable, save :: swp_idcmax(:,:,:)
   integer(int16), public, allocatable, save :: swp_isstop(:,:)
   real, public, allocatable, save :: swp_cur_grad(:,:)
   real, public, allocatable, save :: swp_ux(:), swp_uy(:)
   real, public, allocatable, save :: swp_cos_lat(:)
   real, public, allocatable, save :: swp_tan_lat_r(:)
   real, public, allocatable, save :: swp_refr(:,:,:)
   integer(int16), public, allocatable, save :: swp_is_refr_max(:)
   real, public, allocatable, save :: strssi_pnh(:), strssi_pn1(:), strssi_pn2(:)
   real, save :: strssi_css_cached = -999.
   real, save :: strssi_sig1_cached = -1., strssi_sign_cached = -1.

   public :: prop_cache_reset, swp_cache_reset, ensure_strssi_weights
   public :: bottom_motion_factors, bottom_sinh2

contains

subroutine swp_cache_reset()
   swp_cache_valid = .false.
   swp_refr_valid = .false.
   swp_cache_last_it = -1
   swp_cache_mxc = -1
   swp_cache_myc = -1
   swp_cache_mcgrd = -1
   swp_cache_msc = -1
   swp_cache_mdc = -1
   swp_cache_propsc = -1
   swp_cache_kspher = -1
   swp_cache_irefr = -1
   swp_cache_igradk = -1
   swp_cache_numobs = -1
   swp_cache_icur = -1
   swp_cache_ladds = .false.
   swp_cache_dyndep = .false.
   swp_cache_use_lcton = .false.
   if (allocated(swp_r))           deallocate(swp_r)
   if (allocated(swp_kc))          deallocate(swp_kc)
   if (allocated(swp_win))         deallocate(swp_win)
   if (allocated(swp_idcmin))      deallocate(swp_idcmin)
   if (allocated(swp_idcmax))      deallocate(swp_idcmax)
   if (allocated(swp_isstop))      deallocate(swp_isstop)
   if (allocated(swp_cur_grad))    deallocate(swp_cur_grad)
   if (allocated(swp_ux))          deallocate(swp_ux)
   if (allocated(swp_uy))          deallocate(swp_uy)
   if (allocated(swp_cos_lat))     deallocate(swp_cos_lat)
   if (allocated(swp_tan_lat_r))   deallocate(swp_tan_lat_r)
   if (allocated(swp_refr))        deallocate(swp_refr)
   if (allocated(swp_is_refr_max)) deallocate(swp_is_refr_max)
end subroutine swp_cache_reset

subroutine prop_cache_reset()
   call swp_cache_reset()
   prop_cache_valid = .false.
   prop_cache_old_valid = .false.
   prop_depmin_cached = -1.
   prop_imud_cached = -1
   prop_pmud_cached = -1.
   prop_grav_cached = -1.
   prop_cache_no_room = .false.
   if (allocated(prop_kwave))     deallocate(prop_kwave)
   if (allocated(prop_cgo))       deallocate(prop_cgo)
   if (allocated(prop_dmw))       deallocate(prop_dmw)
   if (allocated(prop_kwave_old)) deallocate(prop_kwave_old)
   if (allocated(prop_cgo_old))   deallocate(prop_cgo_old)
   if (allocated(prop_dmw_old))   deallocate(prop_dmw_old)
   if (allocated(prop_sinh2))     deallocate(prop_sinh2)
   if (allocated(prop_tanh2))     deallocate(prop_tanh2)
   if (allocated(prop_sinh2kd))   deallocate(prop_sinh2kd)
   if (allocated(prop_dep))       deallocate(prop_dep)
   if (allocated(strssi_pnh))     deallocate(strssi_pnh)
   if (allocated(strssi_pn1))     deallocate(strssi_pn1)
   if (allocated(strssi_pn2))     deallocate(strssi_pn2)
   strssi_css_cached = -999.
   strssi_sig1_cached = -1.
   strssi_sign_cached = -1.
   if (allocated(prop_mud))       deallocate(prop_mud)
   if (allocated(prop_spcsig))    deallocate(prop_spcsig)
   if (allocated(prop_dep_old))   deallocate(prop_dep_old)
   if (allocated(prop_mud_old))   deallocate(prop_mud_old)
end subroutine prop_cache_reset

pure subroutine bottom_motion_factors(n, kwave, depth, sinh2, tanh2)
   integer, intent(in) :: n
   real, intent(in) :: kwave(n), depth
   real, intent(out) :: sinh2(n), tanh2(n)

   sinh2(:) = sinh(min(30., kwave(:)*depth))**2
   tanh2(:) = tanh(min(30., kwave(:)*depth))**2
end subroutine bottom_motion_factors

pure subroutine bottom_sinh2(n, kwave, depth, sinh2)
   integer, intent(in) :: n
   real, intent(in) :: kwave(n), depth
   real, intent(out) :: sinh2(n)

   sinh2(:) = sinh(min(30., kwave(:)*depth))**2
end subroutine bottom_sinh2

subroutine ensure_strssi_weights(msc, spcsig, css)
   integer, intent(in) :: msc
   real, intent(in) :: spcsig(msc), css

   integer :: is
   real :: css_m, css_p

   if (msc .lt. 2) return
   if (allocated(strssi_pnh)) then
      if (size(strssi_pnh) .eq. msc .and. strssi_css_cached .eq. css .and. &
         strssi_sig1_cached .eq. spcsig(1) .and. strssi_sign_cached .eq. spcsig(msc)) return
      deallocate(strssi_pnh, strssi_pn1, strssi_pn2)
   end if
   allocate(strssi_pnh(msc), strssi_pn1(msc), strssi_pn2(msc))
   css_m = 1. - css
   css_p = 1. + css
   strssi_pnh(1) = 1. / (2. * (spcsig(2) - spcsig(1)))
   strssi_pn1(1) = css_m * strssi_pnh(1)
   strssi_pn2(1) = css_p * strssi_pnh(1)
   do is = 2, msc - 1
      strssi_pnh(is) = 1. / (2. * (0.5 * (spcsig(is + 1) - spcsig(is - 1))))
      strssi_pn1(is) = css_m * strssi_pnh(is)
      strssi_pn2(is) = css_p * strssi_pnh(is)
   end do
   strssi_pnh(msc) = 1. / (2. * (spcsig(msc) - spcsig(msc - 1)))
   strssi_pn1(msc) = css_m * strssi_pnh(msc)
   strssi_pn2(msc) = css_p * strssi_pnh(msc)
   strssi_css_cached = css
   strssi_sig1_cached = spcsig(1)
   strssi_sign_cached = spcsig(msc)
end subroutine ensure_strssi_weights

end module m_propcache
