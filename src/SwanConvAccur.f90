module swan_conv_accur
   implicit none(type, external)
   private
   public :: SwanConvAccur
contains

subroutine SwanConvAccur ( accur, hscurr, tmcurr, delhs, deltm, xytst, spcsig, ac2 )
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
!   41.10: Marcel Zijlema
!
!   Updates
!
!   40.80, October 2007: New subroutine
!   41.10,  August 2009: parallelization using OpenMP directives
!
!   Purpose
!
!   Determine accuracy of some integral parameters for convergence check
!
!   Modules used

   use swan_diagnostics_level
   use swan_io_units
   use swan_numerics
   use swan_spectral_grid
   use swan_math_constants
   use swan_test_output
   use m_parall
   use SwanGriddata
   use SwanGridobjects

   implicit none(type, external)

!   Argument variables

   integer, dimension(NPTST), intent(in)       :: xytst ! test points for output purposes

   real, intent(out)                           :: accur ! percentage of active vertices in which required accuracy has been reached
   real, dimension(MDC,MSC,nverts), intent(in) :: ac2 ! action density at current time level
   real, dimension(nverts), intent(out)        :: delhs ! difference in wave height between last 2 iterations in all vertices
   real, dimension(nverts), intent(out)        :: deltm ! difference in mean period between last 2 iterations in all vertices
   real, dimension(nverts), intent(inout)      :: hscurr ! wave height at current iteration level
   real, dimension(nverts), intent(inout)      :: tmcurr ! mean period at current iteration level
   real, dimension(MSC), intent(in)            :: spcsig ! relative frequency bins

!   Local variables

   integer                               :: id ! loop counter over direction bins
   integer, save                         :: ient = 0 ! number of entries in this subroutine
   integer                               :: is ! loop counter over frequency bins
   integer                               :: ivert ! loop counter over vertices
   integer                               :: j ! loop counter

   real                                  :: ddir_fr ! FRINTF * DDIR precomputed outside vertex loop
   real                                  :: fact ! auxiliary factor
   real                                  :: hsabs ! absolute difference in wave height between last 2 iterations
   real                                  :: hsoval ! required accuracy with respect to overall error in wave height
   real                                  :: hsprev ! wave height at previous iteration level
   real                                  :: hsrel ! required accuracy with respect to relative error in wave height
   real                                  :: hsmean ! space-averaged wave height at previous iteration level
   real                                  :: m0 ! moment of zeroth order
   real                                  :: m1 ! moment of first order
   real                                  :: npacc ! number of vertices in which required accuracy has been reached
   real                                  :: nwetp ! total number of active vertices
   real                                  :: s_sum ! direction sum at one frequency
   real                                  :: sig2(MSC) ! spcsig(is)**2 precomputed once
   real                                  :: tmmean ! space-averaged mean period at previous iteration level
   real                                  :: tmabs ! absolute difference in mean period between last 2 iterations
   real                                  :: tmoval ! required accuracy with respect to overall error in mean period
   real                                  :: tmprev ! mean period at previous iteration level
   real                                  :: tmrel ! required accuracy with respect to relative error in mean period

   logical                               :: lhead ! logical indicating to write header
   logical                               :: tstfl ! indicates whether vertex is a test point

   type(verttype), dimension(:), pointer :: vert ! datastructure for vertices with their attributes
!   Structure
!
!   Description of the pseudo code
!
!   Source text

   if (ltrace) call strace (ient,'SwanConvAccur')

   ! point to vertex object

   vert => gridobject%vert_grid

   do is = 1, MSC
      sig2(is) = spcsig(is)**2
   enddo
   ddir_fr = FRINTF * DDIR

   npacc = 0.
   nwetp = 0.

   hsmean = 0.
   tmmean = 0.

   deltm = 0.
   delhs = 0.

   lhead = .true.

   ! calculate space-averaged wave height and mean period

   do ivert = 1, nverts

      if ( vert(ivert)%active ) then

         nwetp = nwetp + 1.

         hsmean = hsmean + hscurr(ivert)
         tmmean = tmmean + tmcurr(ivert)

      endif

   enddo

   ! perform global reductions in parallel run

   call SWREDUCE(  nwetp, 1, SWSUM )
   call SWREDUCE( hsmean, 1, SWSUM )
   call SWREDUCE( tmmean, 1, SWSUM )

   hsmean = hsmean/nwetp
   tmmean = tmmean/nwetp

   ! calculate a set of accuracy parameters based on relative and overall accuracy measures for Hs and Tm

   do ivert = 1, nverts

      if ( vert(ivert)%active ) then

         ! determine whether the present vertex is a test point

         tstfl = .false.
         if ( NPTST > 0 ) then
            do j = 1, NPTST
               if ( ivert /= xytst(j) ) cycle
               tstfl = .true.
            enddo
         endif

         ! store wave height and mean period of previous iteration level

         hsprev = max( 1.e-20, hscurr(ivert) )
         tmprev = max( 1.e-20, tmcurr(ivert) )

         ! compute wave height and mean period for present vertex

         m0 = 0.
         m1 = 0.
         do is = 1, MSC
            s_sum = 0.
            !$omp simd reduction(+:s_sum)
            do id = 1, MDC
               s_sum = s_sum + ac2(id,is,ivert)
            enddo
            fact = sig2(is) * s_sum
            m0 = m0 + fact
            m1 = m1 + fact * spcsig(is)
         enddo
         m0 = m0 * ddir_fr
         m1 = m1 * ddir_fr

         if ( m0 > 0. ) then
            hscurr(ivert) = max ( 1.e-20, 4.*sqrt(m0) )
         else
            hscurr(ivert) = 1.e-20
         endif
         if ( m1 > 0. ) then
            tmcurr(ivert) = max ( 1.e-20, PI2*(m0/m1) )
         else
            tmcurr(ivert) = 1.e-20
         endif

         ! compute absolute differences in wave height and mean period between last 2 iterations

         hsabs = abs ( hscurr(ivert) - hsprev )
         tmabs = abs ( tmcurr(ivert) - tmprev )

         delhs(ivert) = hsabs
         deltm(ivert) = tmabs

         ! compute required accuracies for wave height and mean period

         hsrel  = PNUMS(PNUMS_DREL) * hsprev
         hsoval = PNUMS(PNUMS_TOLHS) * hsmean

         tmrel  = PNUMS(PNUMS_DREL) * tmprev
         tmoval = PNUMS(PNUMS_TOLTM) * tmmean

         ! count vertices where wave height and mean period have reached required accuracies

         if ( hsabs <= max(hsrel,hsoval) .and. tmabs <= max(tmrel,tmoval) ) npacc = npacc + 1.

         if (tstfl) then
            if (lhead) write(PRINTF,"(13x,'dHrel          ','dHoval         ','dTm01rel       ','dTm01oval ')")
            write (PRINTF, &
                  "(1x,ss,'k=',i7,'  ',1pe13.6e2,'  ',1pe13.6e2,'  ',1pe13.6e2,'  ',1pe13.6e2)") &
                  ivert, hsabs/hsprev, hsabs/hsmean, tmabs/tmprev, tmabs/tmmean
            lhead = .false.
         endif

      else

         hscurr(ivert) = 1.e-20
         tmcurr(ivert) = 1.e-20

      endif

   enddo

   ! perform global reduction in parallel run

   call SWREDUCE( npacc, 1, SWSUM )

   ! compute percentage of active vertices where required accuracy has been reached

   if ( nwetp > 0. ) accur = ceiling(npacc*10000./nwetp)/100.

end subroutine SwanConvAccur

end module swan_conv_accur
