module m_propcache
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

   public :: prop_cache_reset, bottom_motion_factors, bottom_sinh2

contains

subroutine prop_cache_reset()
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

end module m_propcache
