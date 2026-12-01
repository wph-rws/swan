module swan_propvel_x
   use swan_diffraction_state, only: diffraction_state_t
   implicit none(type, external)
   private
   public :: SwanPropvelX
contains

subroutine SwanPropvelX ( cax, cay, ux2, uy2, cgo, ecos, esin, diffr, kcgrd, icmax, &
                          ic_first, ic_last, is_first, is_last, id_lo, id_hi )
   USE swan_service_interfaces, ONLY: STRACE

!   --|-----------------------------------------------------------|--
!     | Delft University of Technology                            |
!     | Faculty of Civil Engineering and Geosciences              |
!     | Environmental Fluid Mechanics Section                     |
!     | P.O. Box 5048, 2600 GA  Delft, The Netherlands            |
!     |                                                           |
!     | Programmer: Marcel Zijlema                                |
!   --|-----------------------------------------------------------|--
!
!
!     SWAN (Simulating WAves Nearshore); a third generation wave model
!     Copyright (C) 1993-2024  Delft University of Technology
!
!     This program is free software: you can redistribute it and/or modify
!     it under the terms of the GNU General Public License as published by
!     the Free Software Foundation, either version 3 of the License, or
!     (at your option) any later version.
!
!     This program is distributed in the hope that it will be useful,
!     but WITHOUT ANY WARRANTY; without even the implied warranty of
!     MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
!     GNU General Public License for more details.
!
!     You should have received a copy of the GNU General Public License
!     along with this program. If not, see <http://www.gnu.org/licenses/>.
!
!
!   Authors
!
!   40.80: Marcel Zijlema
!   41.02: Marcel Zijlema
!
!   Updates
!
!   40.80,     July 2007: New subroutine
!   41.02, February 2009: adaption of velocities in case of diffraction
!
!   Purpose
!
!   computes wave transport velocities of energy in geographical space
!
!   Modules used

   use swan_diagnostics_level
   use swan_physics_selection
   use swan_spectral_grid
   use SwanGriddata
   use SwanCompdata

   implicit none(type, external)

!   Argument variables

   integer, intent(in)                           :: icmax ! number of active stencil points
   integer, dimension(icmax), intent(in)         :: kcgrd ! grid addresses of the stencil points
   integer, intent(in), optional                 :: ic_first, ic_last ! stencil points to fill; all if absent
   integer, intent(in), optional                 :: is_first, is_last ! frequency bins to fill; all if absent
   integer, intent(in), optional                 :: id_lo, id_hi ! directions of the sweep to fill (IDDLOW, IDDTOP); all if absent

   real, dimension(MDC,MSC,ICMAX), intent(inout) :: cax ! wave transport velocity in x-direction
   real, dimension(MDC,MSC,ICMAX), intent(inout) :: cay ! wave transport velocity in y-direction
   real, dimension(MSC,ICMAX), intent(in)      :: cgo ! group velocity
   real, dimension(MDC), intent(in)            :: ecos ! help array containing cosine of spectral directions
   real, dimension(MDC), intent(in)            :: esin ! help array containing sine of spectral directions
   type(diffraction_state_t), intent(in)       :: diffr ! diffraction parameter and its derivatives
   real, dimension(nverts), intent(in)         :: ux2 ! ambient velocity in x-direction at current time level
   real, dimension(nverts), intent(in)         :: uy2 ! ambient velocity in y-direction at current time level

!   Local variables

   integer       :: ic ! loop counter over stencil
   integer       :: ic1, ic2 ! first and last stencil point to fill
   integer       :: is1, is2 ! first and last frequency bin to fill
   integer       :: nseg, seg ! number of runs of direction bins to fill, and their counter
   integer       :: slo(2), shi(2) ! first and last bin of each run
   integer       :: id ! loop counter over direction bins
   integer, save :: ient = 0 ! number of entries in this subroutine
   integer       :: is ! loop counter over frequency bins
   integer       :: ivert ! vertex index

!   Structure
!
!   Description of the pseudo code
!
!   Source text

   if (ltrace) call strace (ient,'SwanPropvelX')

   ic1 = 1
   ic2 = ICMAX
   if ( present(ic_first) ) ic1 = ic_first
   if ( present(ic_last ) ) ic2 = ic_last

   is1 = 1
   is2 = MSC
   if ( present(is_first) ) is1 = is_first
   if ( present(is_last ) ) is2 = is_last

   ! without a window all directions are filled

   if ( present(id_lo) .and. present(id_hi) ) then
      call direction_segments(id_lo, id_hi, nseg, slo, shi)
   else
      call direction_segments(1, MDC, nseg, slo, shi)
   endif

   do ic = ic1, ic2

      ivert  = KCGRD(ic) ! points in computational stencil

      do is = is1, is2
         do seg = 1, nseg
            !$omp simd
            do id = slo(seg), shi(seg)
               cax(id,is,ic) = cgo(is,ic) * ecos(id)
               cay(id,is,ic) = cgo(is,ic) * esin(id)
            enddo
         enddo
      enddo

      ! adapt the celerities in case of diffraction

      if ( IDIFFR /= 0 .and. PDIFFR(3) /= 0. ) then
         do is = is1, is2
            do seg = 1, nseg
               !$omp simd
               do id = slo(seg), shi(seg)
                  cax(id,is,ic) = cax(id,is,ic)*diffr%param(ivert)
                  cay(id,is,ic) = cay(id,is,ic)*diffr%param(ivert)
               enddo
            enddo
         enddo
      endif

      ! ambient currents added

      if ( ICUR /= 0 )  then
         do is = is1, is2
            do seg = 1, nseg
               !$omp simd
               do id = slo(seg), shi(seg)
                  cax(id,is,ic) = cax(id,is,ic) + ux2(ivert)
                  cay(id,is,ic) = cay(id,is,ic) + uy2(ivert)
               enddo
            enddo
         enddo
      endif

   enddo

end subroutine SwanPropvelX

end module swan_propvel_x
