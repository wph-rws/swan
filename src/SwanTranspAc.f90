module swan_transp_ac
   use swan_build_config, only: timing_enabled
   use swan_gse_corr, only: SwanGSECorr
   use swan_transp_x, only: SwanTranspX
   implicit none(type, external)
   private
   public :: SwanTranspAc
contains

subroutine SwanTranspAc ( amat  , rhs   , leakcf, ac2   , ac1   , &
                          cgo   , cax   , cay   , cad   , cas   , &
                          anybin, rdx   , rdy   , spcsig, spcdir, &
                          obredf, window, isslow, anyblk, &
                          trac0 , trac1 , kcgrd , coslat, icmax, TESTFL )
   USE swan_service_interfaces, ONLY: STRACE, SWTSTA, SWTSTO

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
!
!   Updates
!
!   40.80,   August 2007: New subroutine
!   40.85,   August 2008: add tranport terms for output purposes
!   41.00, February 2009: add GSE correction
!   41.07,     July 2009: add explicit scheme for sigma space
!
!   Purpose
!
!   Computes the transport part of the action balance equation
!
!   Modules used

   use swan_diagnostics_level
   use swan_propagation, only: STRSD, STRSSI, STRSSB, BUDGET_USE
   use swan_run_mode
   use swan_physics_selection
   use swan_numerics
   use swan_spectral_grid
   use swan_propagation_scheme
   use SwanGriddata

   implicit none(type, external)

!   Argument variables

   ! TESTFL : whether the grid point is a test point
   logical, intent(in) :: TESTFL
   integer, intent(in)                         :: isslow ! minimum frequency that is propagated within a sweep
   integer, intent(in)                         :: icmax ! number of active stencil points
   integer, dimension(icmax), intent(in)       :: kcgrd ! grid addresses of the stencil points

   type(spectral_window_t), intent(in)          :: window

   real, dimension(MDC,MSC,nverts), intent(in) :: ac1 ! action density at previous time level
   real, dimension(MDC,MSC,nverts), intent(in) :: ac2 ! action density at current time level
   real, dimension(MDC,MSC,5), intent(inout)   :: amat ! coefficient matrix of system of equations in (sigma,theta) space
                                                         ! 1: correspond to point (l  ,m  )
                                                         ! 2: correspond to point (l-1,m  )
                                                         ! 3: correspond to point (l+1,m  )
                                                         ! 4: correspond to point (l  ,m-1)
                                                         ! 5: correspond to point (l  ,m+1)
   real, dimension(MDC,MSC), intent(in)        :: cad ! wave transport velocity in theta-direction
   real, dimension(MDC,MSC), intent(in)        :: cas ! wave transport velocity in sigma-direction
   real, dimension(MDC,MSC,ICMAX), intent(in)  :: cax ! wave transport velocity in x-direction
   real, dimension(MDC,MSC,ICMAX), intent(in)  :: cay ! wave transport velocity in y-direction
   real, dimension(MSC,ICMAX), intent(in)      :: cgo ! group velocity
   real, dimension(icmax), intent(in)          :: coslat ! cosine of latitude at each stencil point
   real, dimension(MDC,MSC), intent(inout)     :: leakcf ! leak coefficient
   real, dimension(MDC,MSC,2), intent(in)      :: obredf ! action reduction coefficient based on transmission
   real, dimension(2), intent(in)              :: rdx ! first component of contravariant base vector rdx(b) = a^(b)_1
   real, dimension(2), intent(in)              :: rdy ! second component of contravariant base vector rdy(b) = a^(b)_2
   real, dimension(MDC,MSC), intent(inout)     :: rhs ! right-hand side of system of equations in (sigma,theta) space
   real, dimension(MDC,6), intent(in)          :: spcdir ! (*,1): spectral direction bins (radians)
                                                         ! (*,2): cosine of spectral directions
                                                         ! (*,3): sine of spectral directions
                                                         ! (*,4): cosine^2 of spectral directions
                                                         ! (*,5): cosine*sine of spectral directions
                                                         ! (*,6): sine^2 of spectral directions
   real, dimension(MSC), intent(in)            :: spcsig ! relative frequency bins
   real, dimension(MDC,MSC,MTRNP), intent(inout) :: trac0 ! explicit part of propagation in present vertex for output purposes
   real, dimension(MDC,MSC,MTRNP), intent(inout) :: trac1 ! implicit part of propagation in present vertex for output purposes

   logical, dimension(MDC,MSC), intent(in)     :: anybin ! true if bin is active in considered sweep
   logical, dimension(MDC,MSC), intent(out)    :: anyblk ! true if bin is blocked by a counter current based on a CFL criterion

!   Local variables

   integer, save :: ient = 0 ! number of entries in this subroutine
   integer       :: ndisp, is, id, dlo, dhi, seg, nseg, slo(2), shi(2)
   logical       :: want_genr, want_reds, want_tran, want_rads
   logical       :: need_freq_impl, fast_window

!   Structure
!
!   Description of the pseudo code
!
!   Source text

   if (ltrace) call strace (ient,'SwanTranspAc')

   want_tran = .false.
   if ( LADDS ) call BUDGET_USE(ndisp, want_genr, want_reds, want_tran, want_rads)
   need_freq_impl = (DYNDEP .OR. ICUR /= 0) .and. ITFRE /= 0 .and. int(PNUMS(PNUMS_SCHEMEFR)) == 1
   fast_window = window%exact_sector .and. ICUR == 0 .and. FULCIR .and. .not.DYNDEP .and. &
                 IQCM == 0 .and. IGEN /= 4

   ! Clear only the matrix and budget slices read in this cell. On the common
   ! zero-current full-circle path, SwanTranspX overwrites amat(:,:,1) and rhs
   ! on every active bin, so only the active refraction bands and leak need
   ! clearing.

   if ( fast_window ) then
      if ( IREFR /= 0 ) then
         dlo = window%IDDLOW
         dhi = window%IDDTOP
         call direction_segments(dlo, dhi, nseg, slo, shi)
         do is = 1, window%ISSTOP
            do seg = 1, nseg
               do id = slo(seg), shi(seg)
                  amat(id,is,4) = 0.
                  amat(id,is,5) = 0.
               enddo
            enddo
         enddo
         if ( LADDS ) then
            do is = 1, window%ISSTOP
               do seg = 1, nseg
                  do id = slo(seg), shi(seg)
                     leakcf(id,is) = 0.
                  enddo
               enddo
            enddo
         endif
      endif
      if ( want_tran ) then
         trac0 = 0.
         trac1 = 0.
      endif
   else
      amat(:,:,1) = 0.
      rhs         = 0.
      if ( IREFR /= 0 ) then
         amat(:,:,4) = 0.
         amat(:,:,5) = 0.
      endif
      if ( need_freq_impl ) then
         amat(:,:,2) = 0.
         amat(:,:,3) = 0.
      endif
      if ( LADDS .and. IREFR /= 0 ) leakcf = 0.
      if ( want_tran ) then
         trac0 = 0.
         trac1 = 0.
      endif
   endif

   ! compute transport in x-y space

   IF (timing_enabled) CALL SWTSTA(140)
   call SwanTranspX ( amat   , rhs  , ac2   , ac1   , cax   , cay   , &
                      rdx    , rdy  , obredf, window, isslow, &
                      trac0, trac1 , kcgrd , coslat, icmax )

   ! add GSE correction, if appropriate

   if ( WAVAGE > 0. ) call SwanGSECorr ( rhs, ac2, cgo, spcdir, window, &
                                         isslow, trac0, kcgrd(1), icmax )
   IF (timing_enabled) CALL SWTSTO(140)

   ! compute transport in theta space

   IF (timing_enabled) CALL SWTSTA(142)
   if ( IREFR /= 0 ) then

      call STRSD ( DDIR       , window     , cad    , &
                   amat(1,1,4), amat(1,1,1), amat(1,1,5), rhs    , &
                   ac2        , anybin     , leakcf , &
                   trac0      , trac1      , kcgrd(1)   , icmax, TESTFL  )

   endif
   IF (timing_enabled) CALL SWTSTO(142)

   ! compute transport in sigma space

   IF (timing_enabled) CALL SWTSTA(141)
   if ( (DYNDEP .OR. ICUR /= 0) .and. ITFRE /= 0 ) then

      if ( int(PNUMS(PNUMS_SCHEMEFR)) == 1 ) then

         ! implicit scheme

         call STRSSI ( spcsig     , cas   , amat(1,1,2), amat(1,1,1), &
                       amat(1,1,3), anybin, rhs        , ac2        , &
                       window     , &
                       trac0      , trac1 , kcgrd(1)   , icmax, TESTFL      )

      elseif ( int(PNUMS(PNUMS_SCHEMEFR)) == 2 ) then

         ! explicit scheme

         call STRSSB ( window, cax   , cay   , cas   , ac2   , spcsig, &
                       rhs   , anyblk, rdx   , rdy   , trac0 , &
                       kcgrd(1), icmax, TESTFL )

      endif

   endif
   IF (timing_enabled) CALL SWTSTO(141)

end subroutine SwanTranspAc

end module swan_transp_ac
