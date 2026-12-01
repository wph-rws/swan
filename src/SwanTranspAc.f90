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
                          trac0 , trac1 , kcgrd , coslat, icmax, TESTFL, &
                          use_rank1_xy, no_obst, use_rank1_refr, rx_refr, ry_refr, &
                          is_refr_max, zero_high_refr )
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
   use swan_propagation, only: STRSD, STRSD_RANK1, STRSSI, STRSSB, BUDGET_USE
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
   logical, intent(in), optional               :: use_rank1_xy ! true when cax=cgo*ecos, cay=cgo*esin
   logical, intent(in), optional               :: no_obst ! true when obredf is identically 1 on this cell
   logical, intent(in), optional               :: use_rank1_refr ! true when refraction uses rank-1 rx_refr/ry_refr
   real, dimension(MSC), intent(in), optional  :: rx_refr ! rank-1 refraction x-factor per frequency
   real, dimension(MSC), intent(in), optional  :: ry_refr ! rank-1 refraction y-factor per frequency
   integer, intent(in), optional               :: is_refr_max ! highest frequency index with nonzero refraction
   logical, intent(in), optional               :: zero_high_refr ! clear amat(:,:,4:5) above is_refr_max

!   Local variables

   integer, save :: ient = 0 ! number of entries in this subroutine
   integer       :: ndisp, is, id, dlo, dhi, seg, nseg, slo(2), shi(2), refr_max
   logical       :: want_genr, want_reds, want_tran, want_rads
   logical       :: need_freq_impl, fast_window, rank1_refr, zero_high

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
   rank1_refr = .false.
   if ( present(use_rank1_refr) ) then
      rank1_refr = use_rank1_refr .and. IREFR /= 0 .and. window%exact_sector .and. &
                   window%same_range .and. FULCIR .and. .not.want_tran .and. .not.TESTFL .and. &
                   present(rx_refr) .and. present(ry_refr)
   endif
   refr_max = window%ISSTOP
   if ( present(is_refr_max) ) refr_max = is_refr_max
   zero_high = .false.
   if ( present(zero_high_refr) ) zero_high = zero_high_refr

   ! Clear only the matrix and budget slices read in this cell. On the common
   ! zero-current full-circle path, SwanTranspX overwrites amat(:,:,1) and rhs
   ! on every active bin; when STRSD_RANK1 is used it also overwrites
   ! amat(:,:,4:5) up to refr_max (and clears above it when zero_high is set).

   if ( fast_window ) then
      if ( IREFR /= 0 .and. .not.rank1_refr ) then
         if ( window%same_range .and. window%nseg > 0 ) then
            nseg = window%nseg
            slo  = window%seg_first
            shi  = window%seg_last
         else
            dlo = window%IDDLOW
            dhi = window%IDDTOP
            call direction_segments(dlo, dhi, nseg, slo, shi)
         endif
         do is = 1, window%ISSTOP
            do seg = 1, nseg
               do id = slo(seg), shi(seg)
                  amat(id,is,4) = 0.
                  amat(id,is,5) = 0.
               enddo
            enddo
         enddo
      endif
      if ( want_tran ) then
         trac0 = 0.
         trac1 = 0.
      endif
   else
      amat(:,:,1) = 0.
      rhs         = 0.
      if ( IREFR /= 0 .and. .not.rank1_refr ) then
         amat(:,:,4) = 0.
         amat(:,:,5) = 0.
      endif
      if ( need_freq_impl ) then
         amat(:,:,2) = 0.
         amat(:,:,3) = 0.
      endif
      if ( LADDS .and. IREFR /= 0 .and. .not.FULCIR ) leakcf = 0.
      if ( want_tran ) then
         trac0 = 0.
         trac1 = 0.
      endif
   endif

   ! compute transport in x-y space

   IF (timing_enabled) CALL SWTSTA(140)
   call SwanTranspX ( amat   , rhs  , ac2   , ac1   , cax   , cay   , &
                      rdx    , rdy  , obredf, window, isslow, &
                      trac0, trac1 , kcgrd , coslat, icmax, &
                      cgo=cgo, ecos=spcdir(:,2), esin=spcdir(:,3), &
                      use_rank1=use_rank1_xy, no_obst=no_obst )

   ! add GSE correction, if appropriate

   if ( WAVAGE > 0. ) call SwanGSECorr ( rhs, ac2, cgo, spcdir, window, &
                                         isslow, trac0, kcgrd(1), icmax )
   IF (timing_enabled) CALL SWTSTO(140)

   ! compute transport in theta space

   IF (timing_enabled) CALL SWTSTA(142)
   if ( IREFR /= 0 ) then

      if ( rank1_refr ) then

         call STRSD_RANK1 ( DDIR       , window     , &
                            amat(1,1,4), amat(1,1,1), amat(1,1,5), rhs    , &
                            ac2        , spcdir(1,2), spcdir(1,3), rx_refr, ry_refr, &
                            kcgrd(1)   , refr_max   , zero_high )

      else

         call STRSD ( DDIR       , window     , cad    , &
                      amat(1,1,4), amat(1,1,1), amat(1,1,5), rhs    , &
                      ac2        , anybin     , leakcf , &
                      trac0      , trac1      , kcgrd(1)   , icmax, TESTFL, STORE_TRAN=want_tran )

      endif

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
