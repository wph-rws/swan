module swan_disp_parm
   implicit none(type, external)
   private
   public :: SwanDispParm
contains

subroutine SwanDispParm ( kwave, cgo, dmw, dep2, mudl2, spcsig, kcgrd, icmax, ic_first, ic_last )
   USE swan_service_interfaces, ONLY: STRACE
   USE swan_wave_physics, ONLY: KSCIP1, KSCIP2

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
!   40.59: Erick Rogers
!   40.80: Marcel Zijlema
!
!   Updates
!
!   40.59, August 2007: muddy bottom included
!   40.80,   July 2007: New subroutine
!
!   Purpose
!
!   computes dispersion parameters, wave number and group velocity,
!   in vertices of computational stencil
!
!   Modules used

   use swan_diagnostics_level
   use m_propcache, only: prop_cache_valid, prop_kwave, prop_cgo, prop_dmw
   use swan_input_grids
   use swan_physics_selection
   use swan_physical_settings
   use swan_spectral_grid
   use SwanGriddata
   use SwanCompdata

   implicit none(type, external)

!   Argument variables

   integer, intent(in)                       :: icmax ! number of active stencil points
   integer, dimension(icmax), intent(in)     :: kcgrd ! grid addresses of the stencil points
   integer, intent(in), optional             :: ic_first ! first stencil index to fill
   integer, intent(in), optional             :: ic_last ! last stencil index to fill

   real, dimension(MSC,ICMAX), intent(inout) :: cgo ! group velocity
   real, dimension(nverts), intent(in)     :: dep2 ! water depth at current time level
   real, dimension(MSC,ICMAX), intent(inout) :: dmw ! mud dissipation rate
   real, dimension(MSC,ICMAX), intent(inout) :: kwave ! wave number
   real, dimension(nverts), intent(in)     :: mudl2 ! mud thickness at current time level
   real, dimension(MSC), intent(in)        :: spcsig ! relative frequency bins

!   Local variables

   integer              :: ic ! loop counter over stencil
   integer              :: ic1, ic2 ! active stencil index range
   integer, save        :: ient = 0 ! number of entries in this subroutine
   integer              :: is ! loop counter over frequency bins
   integer              :: ivert ! vertex index

   real                 :: deploc ! local depth
   real                 :: dm ! local mud layer
   real, dimension(MSC) :: n ! ratio of group and phase velocity
   real, dimension(MSC) :: nd ! derivative of N with respect to depth

!   Structure
!
!   Description of the pseudo code
!
!   Source text

   if (ltrace) call strace (ient,'SwanDispParm')

   ic1 = 1
   ic2 = ICMAX
   if ( present(ic_first) ) ic1 = ic_first
   if ( present(ic_last ) ) ic2 = ic_last

   do ic = ic1, ic2

      ivert  = KCGRD(ic) ! points in computational stencil
      deploc = dep2(ivert)

      if (VARMUD) then
         dm = mudl2(ivert)
      else
         dm = PMUD(1)
      endif

      if ( prop_cache_valid ) then

         ! the depth is fixed during this computation: SWAPRE has stored
         ! what KSCIP1 and KSCIP2 give for this vertex

         kwave(1:MSC,ic) = prop_kwave(1:MSC,ivert)
         cgo  (1:MSC,ic) = prop_cgo  (1:MSC,ivert)
         if ( IMUD == 1 .and. allocated(prop_dmw) ) then
            dmw(1:MSC,ic) = prop_dmw(1:MSC,ivert)
         else
            dmw(1:MSC,ic) = 0.
         end if

      elseif ( deploc > DEPMIN ) then

         call KSCIP1 (MSC, spcsig, deploc, kwave(1,ic), cgo(1,ic), n, nd)
         if ( IMUD == 1 ) call KSCIP2 (MSC, spcsig, deploc, kwave(1,ic), cgo(1,ic), n, nd, dmw(1,ic), dm)

      else

         do is = 1, MSC
            kwave(is,ic) = -1.
            cgo  (is,ic) =  0.
            dmw  (is,ic) =  0.
         enddo

      endif
   enddo

end subroutine SwanDispParm

end module swan_disp_parm
