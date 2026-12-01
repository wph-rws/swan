module swan_conv_stopc
   implicit none(type, external)
   private
   public :: SwanConvStopc
contains

subroutine SwanConvStopc ( accur, hscurr, hsprev, hsdifc, tmcurr, tmprev, tmdifc, delhs, deltm, xytst, spcsig, ac2, &
                           conv_sums )
   USE swan_service_interfaces, ONLY: STRACE
   use, intrinsic :: iso_fortran_env, only: real64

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
!   40.93: Marcel Zijlema
!   41.10: Marcel Zijlema
!   41.90: Marcel Zijlema
!
!   Updates
!
!   40.80,   October 2007: New subroutine
!   40.93, September 2008: extended with curvature of mean period
!   41.10,    August 2009: parallelization using OpenMP directives
!   41.90,  December 2021: adapted to QCM
!
!   Purpose
!
!   Determine accuracy of wave height and period by means of curvature for convergence check
!
!   Method
!
!   In case of QC modelling, stopping criterion based on absolute and relative changes in wave height only
!   Also note that the curvature criterion is risky because of inherent rapid changes in Hs due to scattering
!   and/or surf breaking
!
!   Modules used

   use swan_diagnostics_level
   use swan_io_units
   use swan_physics_selection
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

   real, intent(inout)                         :: accur ! percentage of active vertices in which required accuracy has been reached
   real, dimension(MDC,MSC,nverts), intent(in) :: ac2 ! action density at current time level
   real, dimension(nverts), intent(out)        :: delhs ! difference in wave height between last 2 iterations in all vertices
   real, dimension(nverts), intent(out)        :: deltm ! difference in mean period between last 2 iterations in all vertices
   real, dimension(nverts), intent(inout)      :: hscurr ! wave height at current iteration level
   real, dimension(nverts), intent(inout)      :: hsdifc ! difference in wave height of current and one before previous iteration
   real, dimension(nverts), intent(inout)      :: hsprev ! wave height at previous iteration level
   real, dimension(nverts), intent(inout)      :: tmcurr ! mean period at current iteration level
   real, dimension(nverts), intent(inout)      :: tmdifc ! difference in mean period of current and one before previous iteration
   real, dimension(nverts), intent(inout)      :: tmprev ! mean period at previous iteration level
   real, dimension(MSC), intent(in)            :: spcsig ! relative frequency bins
   real(real64), dimension(4), intent(inout), optional :: conv_sums ! shared reduction scratch when called in parallel

!   Local variables

   integer                               :: id ! loop counter over direction bins
   integer, save                         :: ient = 0 ! number of entries in this subroutine
   integer                               :: is ! loop counter over frequency bins
   integer                               :: ivert ! loop counter over vertices
   integer                               :: j ! loop counter
   integer                               :: npacc_loc, nwetp_loc

   real                                  :: curvah ! required accuracy with respect to curvature in wave height
   real                                  :: curvat ! required accuracy with respect to curvature in mean period
   real                                  :: ddir_fr ! FRINTF * DDIR precomputed outside vertex loop
   real                                  :: fact ! auxiliary factor
   real                                  :: hsabs ! absolute difference in wave height between last 2 iterations
   real                                  :: hscurv ! curvature of iteration curve of wave height
   real                                  :: hsdif0 ! value of hsdifc at previous iteration level
   real                                  :: hsprev0 ! wave height at one before previous iteration level
   real                                  :: hsrel ! required accuracy with respect to relative error in wave height
   real                                  :: m0 ! moment of zeroth order
   real                                  :: m1 ! moment of first order
   real                                  :: npacc ! number of vertices in which required accuracy has been reached
   real                                  :: nwetp ! total number of active vertices
   real                                  :: s_sum ! direction sum at one frequency
   real                                  :: sig2(MSC) ! spcsig(is)**2 precomputed once
   real                                  :: tmabs ! absolute difference in mean period between last 2 iterations
   real                                  :: tmcurv ! curvature of iteration curve of mean period
   real                                  :: tmdif0 ! value of tmdifc at previous iteration level
   real                                  :: tmprev0 ! mean period at one before previous iteration level
   real                                  :: tmrel ! required accuracy with respect to relative error in mean period

   logical                               :: lconv ! logical indicating convergence
   logical                               :: lhead ! logical indicating to write header
   logical                               :: in_omp_region ! true when invoked by all threads of an OpenMP region
   logical                               :: tstfl ! indicates whether vertex is a test point

   type(verttype), dimension(:), pointer :: vert ! datastructure for vertices with their attributes

!   Structure
!
!   Description of the pseudo code
!
!   Source text

   in_omp_region = present(conv_sums)

   if (in_omp_region) then
      !$omp single
      if (ltrace) call strace (ient,'SwanConvStopc')
      !$omp end single nowait
   else
      if (ltrace) call strace (ient,'SwanConvStopc')
   endif

   ! point to vertex object

   vert => gridobject%vert_grid

   do is = 1, MSC
      sig2(is) = spcsig(is)**2
   enddo
   ddir_fr = FRINTF * DDIR

   if (in_omp_region .and. NPTST == 0) then

      ! Parallel path inside SwanCompUnstruc's OpenMP region: every thread
      ! handles a contiguous slice of vertices and accumulates exact integer
      ! counts into shared conv_sums, then one thread performs the MPI
      ! reduction and sets accur.

      !$omp single
      conv_sums(1:2) = 0.0_real64
      !$omp end single

      npacc_loc = 0
      nwetp_loc = 0

      !$omp do schedule(static)
      do ivert = 1, nverts

         if ( vert(ivert)%active ) then

            nwetp_loc = nwetp_loc + 1

            hsprev0       = max( 1.e-20, hsprev(ivert) )
            hsprev(ivert) = max( 1.e-20, hscurr(ivert) )
            tmprev0       = max( 1.e-20, tmprev(ivert) )
            tmprev(ivert) = max( 1.e-20, tmcurr(ivert) )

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
            elseif ( IQCM /= 0 .and. m0 < 0. ) then
               hscurr(ivert) = -1.
               nwetp_loc = nwetp_loc - 1
            else
               hscurr(ivert) = 1.e-20
            endif
            if ( m1 > 0. ) then
               tmcurr(ivert) = max ( 1.e-20, PI2*(m0/m1) )
            else
               tmcurr(ivert) = 1.e-20
            endif

            hsabs = abs ( hscurr(ivert) - hsprev(ivert) )
            tmabs = abs ( tmcurr(ivert) - tmprev(ivert) )

            delhs(ivert) = hsabs
            deltm(ivert) = tmabs

            hsdif0        = hsdifc(ivert)
            hsdifc(ivert) = 0.5*( hscurr(ivert) - hsprev0 )
            hscurv        = abs ( hsdifc(ivert) - hsdif0 )

            tmdif0        = tmdifc(ivert)
            tmdifc(ivert) = 0.5*( tmcurr(ivert) - tmprev0 )
            tmcurv        = abs ( tmdifc(ivert) - tmdif0 )

            hsrel  = PNUMS(PNUMS_DREL) * hscurr(ivert)
            curvah = PNUMS(PNUMS_TOLHS) * hscurr(ivert)

            tmrel  = PNUMS(PNUMS_DREL) * tmcurr(ivert)
            curvat = PNUMS(PNUMS_TOLTM) * tmcurr(ivert)

            if ( IQCM == 0 ) then

               lconv = ( hsabs <= PNUMS(PNUMS_DABS) .or. (hsabs <= hsrel .and. hscurv <= curvah) ) .and. &
                       ( tmcurv <= curvat .and. tmabs <= max(tmrel,PNUMS(PNUMS_DTABS)) )

            else

               if ( hscurr(ivert) /= -1. .and. hsprev(ivert) /= 1.e-20 ) then
                  lconv = hsabs <= max(hsrel,PNUMS(PNUMS_DABS))
               else
                  lconv = .false.
               endif

            endif

            if ( lconv ) npacc_loc = npacc_loc + 1

         else

            delhs(ivert)  = 0.
            deltm(ivert)  = 0.
            hscurr(ivert) = 1.e-20
            tmcurr(ivert) = 1.e-20

         endif

      enddo
      !$omp end do nowait

      !$omp atomic
      conv_sums(1) = conv_sums(1) + real(nwetp_loc, real64)
      !$omp atomic
      conv_sums(2) = conv_sums(2) + real(npacc_loc, real64)
      !$omp barrier

      !$omp single
      nwetp = real(conv_sums(1))
      npacc = real(conv_sums(2))
      call SWREDUCE( nwetp, 1, SWSUM )
      call SWREDUCE( npacc, 1, SWSUM )
      if ( nwetp > 0. ) accur = ceiling(npacc*10000./nwetp)/100.
      !$omp end single

      return

   endif

   ! Serial path (also used in !$omp single when NPTST > 0 so test-point
   ! output stays in exact vertex order).

   if (in_omp_region) then
      !$omp single
      call conv_stopc_serial()
      !$omp end single
   else
      call conv_stopc_serial()
   endif

contains

subroutine conv_stopc_serial()
   npacc = 0.
   nwetp = 0.

   deltm = 0.
   delhs = 0.

   lhead = .true.

   ! calculate a set of accuracy parameters based on relative error and curvature for Hs and Tm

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

         ! count active points

         nwetp = nwetp + 1.

         ! store wave height and mean period of previous iteration levels

         hsprev0       = max( 1.e-20, hsprev(ivert) )
         hsprev(ivert) = max( 1.e-20, hscurr(ivert) )
         tmprev0       = max( 1.e-20, tmprev(ivert) )
         tmprev(ivert) = max( 1.e-20, tmcurr(ivert) )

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
         elseif ( IQCM /= 0 .and. m0 < 0. ) then
            hscurr(ivert) = -1.
            nwetp = nwetp - 1.
         else
            hscurr(ivert) = 1.e-20
         endif
         if ( m1 > 0. ) then
            tmcurr(ivert) = max ( 1.e-20, PI2*(m0/m1) )
         else
            tmcurr(ivert) = 1.e-20
         endif

         ! compute absolute differences in wave height and mean period between last 2 iterations

         hsabs = abs ( hscurr(ivert) - hsprev(ivert) )
         tmabs = abs ( tmcurr(ivert) - tmprev(ivert) )

         delhs(ivert) = hsabs
         deltm(ivert) = tmabs

         ! compute curvature of wave height

         hsdif0        = hsdifc(ivert)
         hsdifc(ivert) = 0.5*( hscurr(ivert) - hsprev0 )
         hscurv        = abs ( hsdifc(ivert) - hsdif0 )

         ! compute curvature of mean period

         tmdif0        = tmdifc(ivert)
         tmdifc(ivert) = 0.5*( tmcurr(ivert) - tmprev0 )
         tmcurv        = abs ( tmdifc(ivert) - tmdif0 )

         ! compute required accuracies for wave height

         hsrel  = PNUMS(PNUMS_DREL) * hscurr(ivert)
         curvah = PNUMS(PNUMS_TOLHS) * hscurr(ivert)

         ! compute required accuracies for mean period

         tmrel  = PNUMS(PNUMS_DREL) * tmcurr(ivert)
         curvat = PNUMS(PNUMS_TOLTM) * tmcurr(ivert)

         if ( IQCM == 0 ) then

            lconv = ( hsabs <= PNUMS(PNUMS_DABS) .or. (hsabs <= hsrel .and. hscurv <= curvah) ) .and. &
                    ( tmcurv <= curvat .and. tmabs <= max(tmrel,PNUMS(PNUMS_DTABS)) )

         else

            if ( hscurr(ivert) /= -1. .and. hsprev(ivert) /= 1.e-20 ) then

               lconv = hsabs <= max(hsrel,PNUMS(PNUMS_DABS))

            else

               lconv = .false.

            endif

         endif

         ! count vertices where wave parameters have reached required accuracies

         if ( lconv ) npacc = npacc + 1.

         if ( tstfl .and. IQCM==0 ) then
            if (lhead) write(PRINTF, &
                  "(13x,'dHabs          ','dHrel          ','Curvature H    ','dTabs          ',&
                  &'dTrel          ','Curvature T    ')")
            write (PRINTF, &
                  "(1x,ss,'k=',i7,'  ',1pe13.6e2,'  ',1pe13.6e2,'  ',1pe13.6e2,'  ',1pe13.6e2,'  ',1pe13.6e2,'  ',1pe13.6e2)") &
                  ivert, hsabs, hsabs/hscurr(ivert), hscurv/hscurr(ivert), tmabs, tmabs/tmcurr(ivert), tmcurv/tmcurr(ivert)
            lhead = .false.
         endif

      else

         hscurr(ivert) = 1.e-20
         tmcurr(ivert) = 1.e-20

      endif

   enddo

   ! perform global reduction in parallel run

   call SWREDUCE(  nwetp, 1, SWSUM )
   call SWREDUCE(  npacc, 1, SWSUM )

   ! compute percentage of active vertices where required accuracy has been reached

   if ( nwetp > 0. ) accur = ceiling(npacc*10000./nwetp)/100.
end subroutine conv_stopc_serial

end subroutine SwanConvStopc

end module swan_conv_stopc
