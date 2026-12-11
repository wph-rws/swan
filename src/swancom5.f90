
!     SWAN/COMPU    file 5 of 5
!
!
!     PROGRAM SWANCOM5.FOR
!
!     This file SWANCOM5 of the main program SWAN
!     includes the next subroutines (mainly subroutines for
!     the propagation in x,y,s,d space and parameters ) :
!
!     SWGEOM  ( determines geometric quantities )
!     SWPSEL  ( determine spectral counters in presence
!               or absence of a current )
!     SPROXY  ( compute spatial propagation velocities CAX, CAY )
!     SPROSD  ( compute spectral propagation velocities CAS, CAD )
!     DSPHER  ( compute Ctheta for propagation over the globe )           33.09
!     STRSXY  ( compute derivative in space and time )
!     SORDUP  ( compute spatial derivatives with SORDUP scheme )          33.10
!     SANDL   ( compute spatial derivatives with S&L scheme )             33.08
!     STRSSI  ( compute derivative in s-space implicit scheme )
!     STRSSB  ( compute derivative in s-space explicit scheme and
!               remove (or dissipate bin's that are blocked) )
!     STRSD   ( compute derivative in d-space implicit )
!     SPREDT  ( calculate action density in central point: first guess )
!     SWAPAR  ( compute wave parameters k, cgo and cg )
!     ADDDIS  ( adds leak and dissipation to arrays in COMPDA, after
!               action densities have been computed )
!     SWFLXD  ( compute derivative in theta-space by means of             40.23
!               flux-limiting )
!     DIFPAR  ( compute diffraction parameter and its derivatives )       40.21
!
!****************************************************************

module swan_propagation
   use swan_diffraction_state, only: diffraction_state_t
   use swan_output_settings, only: ERRPTS
   implicit none(type, external)
   private
   public :: SWGEOM, SWPSEL, SPROXY, SPROSD, DSPHER, STRSXY, SORDUP, SANDL
   public :: STRSSI, STRSSB, STRSD, STRSD_CACHED, STRSD_RANK1, SPREDT, SWAPAR, SWAPRE, SWAPRE_REFRESH_IN_PARALLEL
   public :: SWP_CACHE_PREPARE, SWP_CACHE_REFRESH_IN_PARALLEL, ADDDIS, SWFLXD, DIFPAR, DIFPAR_IN_PARALLEL
   public :: BUDGET_USE
   public :: RESET_PROPAGATION_STATE
!  SANDL gives its CFL error once per run: the flag must survive successive
!  COMPUTE commands and time steps, but not the end of the run, or a second
!  run in the same process skips an error that stops it.
   logical :: NOWARN = .false.
!  Persistent workspace for DIFPAR / DIFPAR_IN_PARALLEL so diffraction does
!  not allocate and free six grid-sized arrays on every iteration.
   real, allocatable :: difpar_en(:), difpar_lape(:), difpar_denom(:)
   real, allocatable :: difpar_k(:), difpar_cg(:), difpar_entmp(:,:)
contains

subroutine RESET_PROPAGATION_STATE()
   NOWARN = .false.
   if (allocated(difpar_en))    deallocate(difpar_en)
   if (allocated(difpar_lape))  deallocate(difpar_lape)
   if (allocated(difpar_denom)) deallocate(difpar_denom)
   if (allocated(difpar_k))     deallocate(difpar_k)
   if (allocated(difpar_cg))    deallocate(difpar_cg)
   if (allocated(difpar_entmp)) deallocate(difpar_entmp)
end subroutine RESET_PROPAGATION_STATE

pure subroutine prop_direction_segments(lo, hi, nseg, seg_lo, seg_hi)
   use swan_spectral_grid, only: MDC
   integer, intent(in) :: lo, hi
   integer, intent(out) :: nseg, seg_lo(2), seg_hi(2)
   integer :: l, h

   if (lo > hi) then
      nseg = 0
      return
   end if
   if (hi - lo + 1 >= MDC) then
      nseg = 1
      seg_lo(1) = 1
      seg_hi(1) = MDC
      return
   end if
   l = lo
   h = hi
   if (l < 1) then
      l = l + MDC
      h = h + MDC
   end if
   if (h <= MDC) then
      nseg = 1
      seg_lo(1) = l
      seg_hi(1) = h
   else
      nseg = 2
      seg_lo(1) = l
      seg_hi(1) = MDC
      seg_lo(2) = 1
      seg_hi(2) = h - MDC
   end if
end subroutine prop_direction_segments

SUBROUTINE SWGEOM ( RDX, RDY, XCGRID, YCGRID, SWPDIR, st_ix, st_iy, st_kc, st_n, st_cos, TESTFL, COS_LAT )

!****************************************************************

   USE swan_service_interfaces, ONLY: STRACE, internal_error
   USE swan_coordinate_offset
   USE swan_stencil, ONLY: MICMAX
   USE swan_computational_grid
   USE swan_math_constants
   USE swan_spherical_geometry
   USE swan_diagnostics_level
   USE swan_io_units
   USE M_PARALL

   IMPLICIT NONE(TYPE, EXTERNAL)

!  Stencil context passed explicitly by SWOMPU; latitude factors returned.

!   --|-----------------------------------------------------------|--
!     | Delft University of Technology                            |
!     | Faculty of Civil Engineering and Geosciences              |
!     | Environmental Fluid Mechanics Section                     |
!     | P.O. Box 5048, 2600 GA  Delft, The Netherlands            |
!     |                                                           |
!     | Programmers: The SWAN team                                |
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
!  0. Authors
!
!     40.41: Marcel Zijlema
!     40.98: Marcel Zijlema
!
!  1. Updates
!
!     40.41, Sep. 04: New subroutine (taken from routine SWPSEL)
!     40.41, Oct. 04: common blocks replaced by modules, include files removed
!     40.98, Feb. 09: SORDUP scheme is made consistent
!
!  2. Purpose
!
!     Determine geometric quantities due to curvilinear grid
!
!  3. Method
!
!     Trivial
!
!  4. Argument variables
!
!     RDX         contains derivatives of (ksi,eta) to x-direction
!                 (i.e. first component of contravariant base
!                  vector RDX(b) = a^(b)_1)
!     RDY         contains derivatives of (ksi,eta) to y-direction
!                 (i.e. second component of contravariant base
!                  vector RDY(b) = a^(b)_2)
!     ST_COS      cosine of the latitude in each point of the stencil
!                 (output; only computed in spherical coordinates)
!     ST_IX       x-index of each point of the stencil
!     ST_IY       y-index of each point of the stencil
!     ST_KC       index in the computational grid of each point of the
!                 stencil (1 if the point is not valid)
!     ST_N        number of points in the stencil
!     SWPDIR      sweep direction
!     XCGRID      coordinates of computational grid in x-direction
!     YCGRID      coordinates of computational grid in y-direction

!     TESTFL : whether the grid point is a test point
   LOGICAL, INTENT(IN) :: TESTFL
   INTEGER, INTENT(IN) :: st_ix(MICMAX), st_iy(MICMAX), st_kc(MICMAX), st_n
   REAL, INTENT(OUT) :: st_cos(MICMAX)
   INTEGER SWPDIR
   REAL    XCGRID(MXC,MYC), YCGRID(MXC,MYC), &
      RDX(MICMAX)    , RDY(MICMAX)
   REAL, INTENT(IN), OPTIONAL :: COS_LAT(MXC,MYC)

!  6. Local variables
!
!     DET   :     determinant or volume of cell
!     DX1   :     first component of covariant base vector a_(1)
!     DX2   :     second component of covariant base vector a_(1)
!     DY1   :     first component of covariant base vector a_(2)
!     DY2   :     second component of covariant base vector a_(2)
!     IC    :     counter
!     IENT  :     number of entries
!     IXY   :     counter
!     VIRT  :     indicates virtual point for 1D mode

   INTEGER, SAVE :: IENT = 0
   INTEGER IC, IXY
   REAL    VIRT, DET, DX1, DX2, DY1, DY2

!  7. Common blocks used
!
!
!  8. Subroutines used
!
!     STRACE           Tracing routine for debugging
!
!  9. Subroutines calling
!
!     SWOMPU
!
! 13. Source text

   IF (LTRACE) CALL STRACE (IENT,'SWGEOM')

   IF (KREPTX.GT.0) THEN
!       repeating x-axis (only regular grids)
      IF (SWPDIR.EQ.1 .OR. SWPDIR.EQ.4) THEN
         DX1 = DX * COSPC
         DY1 = DX * SINPC
      ELSE
         DX1 = -DX * COSPC
         DY1 = -DX * SINPC
      ENDIF
      IF ( ONED ) THEN
!         *** Inclusion of virtual point ***                              33.09
         VIRT = 1.E6
         IF ( SWPDIR .EQ. 1 .OR. SWPDIR .EQ. 3 ) THEN
            DX2 = -VIRT * DY1
            DY2 =  VIRT * DX1
         ELSE
            DX2 =  VIRT * DY1
            DY2 = -VIRT * DX1
         ENDIF
      ELSE
         IF (SWPDIR.LE.2) THEN
            DX2 = - DY * SINPC
            DY2 =   DY * COSPC
         ELSE
            DX2 =   DY * SINPC
            DY2 = - DY * COSPC
         ENDIF
      ENDIF
   ELSE
      DX1 = XCGRID(st_ix(1),st_iy(1)) - XCGRID(st_ix(2),st_iy(2))
      DY1 = YCGRID(st_ix(1),st_iy(1)) - YCGRID(st_ix(2),st_iy(2))
      IF  ( ONED ) THEN
!         *** Inclusion of virtual point ***                              32.02
         VIRT = 1.E6
         IF ( SWPDIR .EQ. 1 .OR. SWPDIR .EQ. 3 ) THEN
            DX2 = -VIRT * DY1
            DY2 =  VIRT * DX1
         ELSE IF ( SWPDIR .EQ. 2 .OR. SWPDIR .EQ. 4 ) THEN
            DX2 =  VIRT * DY1
            DY2 = -VIRT * DX1
         ELSE
            CALL internal_error('SWGEOM', 'sweep direction SWPDIR is not 1 to 4')
         ENDIF
      ELSE
         DX2 = XCGRID(st_ix(1),st_iy(1))-XCGRID(st_ix(3),st_iy(3))
         DY2 = YCGRID(st_ix(1),st_iy(1))-YCGRID(st_ix(3),st_iy(3))
      ENDIF
   ENDIF

   DET    =  DY2*DX1 - DY1*DX2
   RDX(1) =  DY2/DET
   RDY(1) = -DX2/DET
   RDX(2) = -DY1/DET
   RDY(2) =  DX1/DET

!     in case of spherical coordinates determine cos of latitude
!     note: latitude is in degrees

   IF (KSPHER.GT.0) THEN
      IF (PRESENT(COS_LAT)) THEN
         DO IC = 1, st_n
            IF ( st_kc(IC).EQ.1 ) CYCLE
            st_cos(IC) = COS_LAT(st_ix(IC), st_iy(IC))
         ENDDO
      ELSE
         DO IC = 1, st_n
            IF ( st_kc(IC).EQ.1 ) CYCLE ! if point is not valid, then cy
            st_cos(IC) = &
               COS(DEGRAD*(YCGRID(st_ix(IC),st_iy(IC))+YOFFS))
         ENDDO
      END IF
      DO IXY = 1, 2
         RDY(IXY) = RDY(IXY) / LENDEG
         RDX(IXY) = RDX(IXY) / (st_cos(1) * LENDEG)
      ENDDO
   ENDIF

   IF (TESTFL .AND. ITEST .GE. 30) THEN
      WRITE(PRINTF,"(' ...POINTS IN STENCIL IN SUBROUTINE SWGEOM...', /,'Point: IC,  Ix,  Iy, INDEX,        Xc,        Yc')")
      DO IC = 1, 3
         WRITE(PRINTF,"(3(1X,I4),3X,I5,5X,F10.2,4X,F10.2)") IC, st_ix(IC)+MXF-1, st_iy(IC)+MYF-1, &
            st_kc(IC), &
            XCGRID(st_ix(IC),st_iy(IC)),YCGRID(st_ix(IC),st_iy(IC))
      ENDDO
      WRITE(PRINTF,"('  DET,       RDX1,      RDX2,      RDY1,     RDY2',/, 5(E10.4,1X))") DET,RDX(1),RDX(2),RDY(1),RDY(2)
   ENDIF

   RETURN
end subroutine SWGEOM

!******************************************************************

SUBROUTINE SWPSEL(SWPDIR    ,WINDOW    ,CAX       , &
   CAY       ,ANYBIN    , &
   IDTOT     ,ISTOT     , &
   DEP2      ,UX2       ,UY2       , &
   SPCDIR    ,RDX       ,RDY       , &
   KGRPNT &
   ,kc1,ix1,iy1 &
   , TESTFL)

!******************************************************************

   USE swan_service_interfaces, ONLY: MSGERR, STRACE
   USE swan_stencil, ONLY: MICMAX
   USE swan_physics_selection
   USE swan_physical_settings
   USE swan_computational_grid
   USE swan_spectral_grid
   USE swan_math_constants
   USE swan_diagnostics_level
   USE swan_io_units
   USE M_PARALL

   IMPLICIT NONE(TYPE, EXTERNAL)

!   --|-----------------------------------------------------------|--
!     | Delft University of Technology                            |
!     | Faculty of Civil Engineering and Geosciences              |
!     | Environmental Fluid Mechanics Section                     |
!     | P.O. Box 5048, 2600 GA  Delft, The Netherlands            |
!     |                                                           |
!     | Programmers: The SWAN team                                |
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
!  0. Authors
!
!     32.02: Roeland Ris & Cor van der Schelde (1D-version)
!     30.82: IJsbrand Haagsma
!     33.09, 40.00, 40.13: Nico Booij
!     40.30: Marcel Zijlema
!     40.41: Marcel Zijlema
!
!  1. Updates
!
!     20.44, Sep. 96: Subroutine completely reorganised subroutine has new name
!                     instead of COUNT
!     32.02, Feb. 98: Introduced 1D-version
!     40.00, July 98: common swcomm3 introduced, argument list changed
!     30.82, Oct. 98: Updated description of several variables
!     33.09         : spherical ccordinates introduced
!                     repeating x-axis introduced
!     40.03, Nov. 99: error messages (see formats 555 and 556) corrected
!     40.13, Mar. 01: argument KGRPNT added in view of debug output
!                     error severity changed for "blocked" points
!                     "blocked" points written to error points file
!                     comments added
!                     minimal value of ISSTOP is 4 (in view of CGSTAB solver)
!     40.13, July 01: values of DX2 and DY2 corrected in repeating coordinates
!     40.30, Mar. 03: introduction distributed-memory approach using MPI
!     40.41, Sep. 04: part concerning computation of geometric quantities
!                     moved to new routine SWGEOM
!     40.41, Oct. 04: common blocks replaced by modules, include files removed
!
!  2. PURPOSE
!
!     compute the frequency dependent counters in directional space
!     in a situation with a current and without a current.
!     The counters are only computed for the gridpoint
!     considered. This means IC = 1 (see loop with CALL for ICCODE
!     function)
!
!  3. METHOD
!
!     In absence of a current the fully 360 degrees sector is
!     subdivided in 4 sectors of 90 degrees each.
!
!     In presence of a current this is not the case anymore. The
!     counters of the directional space are frequency dependent.
!     It is first determined which bins have to taken into account
!     for a particular sweep (unconditionally stable for a specific
!     sector). To which sector a bin belongs is determined by its
!     propagation velocity Cx and Cy.
!
!     For the first sweep, all the bins with a positive propagation
!     velocity Cx and Cy have to taken into account.
!     For one particular frequency IS:
!
!
!                           #
!                        -  #  +     +
!                    -      #              +     CAX, CAY > 0
!               -           #      |
!                    IDCMAX # ..*..*..*          +
!            -              #\.....|.....*
!                          *#  \...|.......*       +
!          -                #    \.|........
!                       --*-#------O--------*--     +
!                           #      | \......
!          -               *#      |   \...*        +
!     # # # # # # # # # # # # # # # # # #\# # # # # # # # #
!                           #  *   *   *  IDCMIN
!           -               #      |               -
!                           #
!                           #                    -
!              -            #
!                                            -
!                  -                       -
!                          -     -   -
!
!
!     As can be seen from the figure, the minimum and maximum
!     counter of the directional space are determined by the
!     vectorial sum of its groupvelocity and its current
!     velocity, c_g + U. Especially the higher frequencies are
!     modified by the current. The lower frequencies (due to
!     the larger propagation velocity) are less modified by a
!     current.
!
!     In general, we can distinguish 4 cases:
!
!     SWEEP 1:
!                                              ..*..
!                                           *.........*
!                                         |. ............      |   *..*
!            |              |            *|    ..o.......*     | *......*
!            |             *|*            |...... .......      | *......*
!            |           *  |..*          |*...     ....*      |   *..*
!       -----|-----    -*---|---*-   -----|--*-------*--    ---|-------------
!            |           *  |  *          |      *             |
!       * *  |             *|*            |                    |
!     *     *|              |             |                    |
!       * *
!
!     SECTOR = 0        SECTOR = 2        SECTOR = 4       SECTOR = 1
!
!
!     The integer array SECTOR denotes which case is present for
!     a certain frequency:
!
!     0  : no bins belongs to first sweep, no sector lies within the
!          first sweep
!     2  : circle has 2 intersections with sector boundary
!     4  : circle has 4 intersections with sector boundary
!     1  : full circle lies within the first quadrant, all directions
!          have to taken into account
!
!     Furthermore it is detemined whether a certain BIN lies within
!     a specific quadrant. This is denoted by a logical array ANYBIN
!     In case of SECTOR = 4, this array is used to clear the rows
!     in the matrix IMATDA, IMATRA, IMATLA, IMATUA, which do not
!     belong to the first (or other) sweep (see subroutine SOLPRE).
!
!  4. Argument variables
!
! i   SPCDIR: (*,1); spectral directions (radians)                        30.82
!             (*,2); cosine of spectral directions                        30.82
!             (*,3); sine of spectral directions                          30.82
!             (*,4); cosine^2 of spectral directions                      30.82
!             (*,5); cosine*sine of spectral directions                   30.82
!             (*,6); sine^2 of spectral directions                        30.82

!     TESTFL : whether the grid point is a test point
   LOGICAL, INTENT(IN) :: TESTFL
   REAL    SPCDIR(MDC,6)

!     INTEGERS:
!     --------------------------------------------------------------
!     IS                Counter of relative frequency band
!     ID                Counter of directional distribution
!     ICUR              Indicator for current
!     ICMAX             Indicator for nearby nodes
!     MSC               Maximum counter of relative frequency in
!                       computational model
!     MDC               Maximum counter of directional distribution in
!                       computational model
!     IDTOT             Maximum value between the lowest and highest
!                       counter in directional space
!     ISTOT             Maximum value between the lowest and highest
!                       counter in frequency space
!     FULCIR            logical: if true, computation on a full circle
!     KC1               input: address of the grid point being computed
!     IX1               input: x-index of that grid point
!     IY1               input: y-index of that grid point
!
!     REALS:
!     --------------------------------------------------------------
!     DD       input    Width of directional band
!
!     array's
!     -------
!
!     CAX     3D  propagation velocity
!     CAY     3D  propagation velocity
!     WINDOW      output: spectral window of the sweep (spectral_window_t);
!                 SWPSEL sets IDCMIN and IDCMAX, the minimum and maximum
!                 frequency dependent counter in directional space;
!                 ISCMIN and ISCMAX, the minimum and maximum counter in
!                 frequency space per direction; ISSTOP, the highest
!                 frequency counter of the sweep; and IDDLOW and IDDTOP,
!                 the lowest and highest directional counter of the sweep
!     SECTOR  1D  Counter for number enclosed sectors (INTEGER)
!     ANYBIN  2D  Is a certain bin enclosed in a sweep (LOGICAL)
!     SPCDIR  1D  spectral directions                                     20.44
!     RDX,RDY 1D  array  containing spatial derivative coeff
!                 (determined in routine SWGEOM)                          40.41

   INTEGER, INTENT(IN)  :: KGRPNT(1:MXC,1:MYC) ! grid addresses

!  6. Local variables
!
!  7. Common blocks used
!
!
!  8. Subroutines used
!
!     ---
!
!  9. Subroutines calling
!
!     SWOMPU
!
! 10. Error messages
!
!     ---
!
! 11. Remarks
!
!     ---
!
! 12. Structure
!
!     ----------------------------------------------------------
!     If current is on AND the current velocity is not equal zero then
!         compute for every frequency for every sweep the minimum
!         and maximum counters.
!         The minimum counter denotes the conversion from -- to ++
!         The maximum counter denotes the conversion from ++ to --
!
!         ++++++++++ ---------- +++++++++
!                 IDCMAX      IDCMIN
!
!         --------- ++++++++++ ----------
!                IDCMIN      IDCMAX
!
!     else if current is off or Ux=0 m/s and Uy = 0 m/s.
!         Without currents, the directional space counters
!         are constant during the computation, i.e. 4 sectors
!         of 90 degrees each
!     --------------------------------------------------------
!     End of SWPSEL
!     --------------------------------------------------------
!
! 13. Source text

   INTEGER, SAVE :: IENT = 0
   INTEGER, INTENT(IN) :: kc1, ix1, iy1
   TYPE(spectral_window_t), INTENT(INOUT) :: WINDOW
   INTEGER   IS    ,ID    ,                     SWPDIR, &
      IDSUM ,IDCLOW,IDCHGH, &
      IDTOT ,ISTOT , &
      ISSLOW, &
      IDDUM, ISCLOW, ISCHGH, IX, IY ,IC

   REAL      CAXMID,CAYMID, &
      GROUP, UABS, THDIR

   INTEGER   SECTOR_IS, SECTOR_1, IS2

!     Changed ICMAX to MICMAX, since MICMAX doesn't vary over gridpoint   40.22
   REAL  ::  CAX(MDC,MSC,MICMAX)
   REAL  ::  CAY(MDC,MSC,MICMAX)
   REAL  ::  DEP2(MCGRD)         , &
      UX2(MCGRD)          , &
      UY2(MCGRD)          , &
      RDX(MICMAX), RDY(MICMAX)

   LOGICAL   ANYBIN(MDC,MSC)     , &
      LOWEST, LOWBIN, HGHBIN
   LOGICAL :: IRREGULAR, PREV, CUR, IN_BIN(256)
   REAL :: RDX1, RDY1, RDX2, RDY2
   INTEGER :: SEG_A, SEG_B

   CALL STRACE (IENT,'SWPSEL')

   IDTOT  =     1
   ISTOT  =     1
   ISSLOW =  9999
   WINDOW%ISSTOP = -9999
   WINDOW%IDDLOW =  9999
   WINDOW%IDDTOP = -9999
   SECTOR_1 = 0
   IRREGULAR = .FALSE.
   WINDOW%exact_sector = .TRUE.
!     ANYBIN is filled below, so it is no longer the mask that
!     FILL_SWEEP_BIN_MASK remembers
   WINDOW%mask_known = .FALSE.

   IF (ICUR.GT.0 .AND. MDC.LE.256 .AND. .NOT.(TESTFL .AND. ITEST.GE.190)) THEN
!     Single-pass current path: evaluate active bins in a pure SIMD loop per
!     frequency, locate the two sector edges via a low-branch transition scan,
!     and update ISCMIN/ISCMAX only across the active direction segment.
      RDX1 = RDX(1)
      RDY1 = RDY(1)
      RDX2 = RDX(2)
      RDY2 = RDY(2)
      WINDOW%ISCMIN(1:MDC) = 0
      WINDOW%ISCMAX(1:MDC) = 0
      DO IS = 1, MSC
         IDSUM = 0
         !$OMP SIMD PRIVATE(CAXMID, CAYMID) REDUCTION(+:IDSUM)
         DO ID = 1, MDC
            CAXMID = CAX(ID,IS,1)*RDX1 + CAY(ID,IS,1)*RDY1
            CAYMID = CAX(ID,IS,1)*RDX2 + CAY(ID,IS,1)*RDY2
            IN_BIN(ID) = (CAXMID.GE.0. .AND. CAYMID.GE.0.)
            ANYBIN(ID,IS) = IN_BIN(ID)
            IF (IN_BIN(ID)) IDSUM = IDSUM + 1
         END DO

         IF (IDSUM.EQ.0) THEN
            WINDOW%IDCMIN(IS) = 9
            WINDOW%IDCMAX(IS) = -9
            CYCLE
         END IF

         ISSLOW = MIN(IS, ISSLOW)
         WINDOW%ISSTOP = MAX(IS, WINDOW%ISSTOP)

         IF (IDSUM.EQ.MDC) THEN
            WINDOW%IDCMIN(IS) = 1
            WINDOW%IDCMAX(IS) = MDC
            WINDOW%IDDLOW = MIN(WINDOW%IDDLOW, 1)
            WINDOW%IDDTOP = MAX(WINDOW%IDDTOP, MDC)
            !$OMP SIMD
            DO ID = 1, MDC
               IF (WINDOW%ISCMIN(ID).EQ.0) WINDOW%ISCMIN(ID) = IS
               WINDOW%ISCMAX(ID) = IS
            END DO
            CYCLE
         END IF

         SECTOR_IS = 0
         IDCLOW = 0
         IDCHGH = 0
         PREV = FULCIR .AND. IN_BIN(MDC)
         DO ID = 1, MDC
            CUR = IN_BIN(ID)
            IF (CUR .NEQV. PREV) THEN
               SECTOR_IS = SECTOR_IS + 1
               IF (CUR) THEN
                  IDCLOW = ID
               ELSE IF (ID.EQ.1) THEN
                  IDCHGH = MDC
               ELSE
                  IDCHGH = ID - 1
               END IF
               PREV = CUR
            END IF
         END DO
         IF (.NOT.FULCIR .AND. IN_BIN(MDC)) THEN
            SECTOR_IS = SECTOR_IS + 1
            IDCHGH = MDC
         END IF

         IF (SECTOR_IS.EQ.1 .OR. SECTOR_IS.EQ.3) WRITE (PRTEST, "(' error SWPSEL directions ', 6I6)") &
            SWPDIR, IS, SECTOR_IS, IDSUM, IDCLOW, IDCHGH
         IF (IDCLOW.GT.IDCHGH) IDCLOW = IDCLOW - MDC
         WINDOW%IDCMIN(IS) = IDCLOW
         WINDOW%IDCMAX(IS) = IDCHGH

         IF (SECTOR_IS.EQ.2) THEN
            IF (IDCLOW.GE.1) THEN
               DO ID = IDCLOW, IDCHGH
                  IF (WINDOW%ISCMIN(ID).EQ.0) WINDOW%ISCMIN(ID) = IS
                  WINDOW%ISCMAX(ID) = IS
               END DO
            ELSE
               SEG_A = IDCLOW + MDC
               SEG_B = IDCHGH
               DO ID = SEG_A, MDC
                  IF (WINDOW%ISCMIN(ID).EQ.0) WINDOW%ISCMIN(ID) = IS
                  WINDOW%ISCMAX(ID) = IS
               END DO
               DO ID = 1, SEG_B
                  IF (WINDOW%ISCMIN(ID).EQ.0) WINDOW%ISCMIN(ID) = IS
                  WINDOW%ISCMAX(ID) = IS
               END DO
            END IF
         ELSE
            DO ID = 1, MDC
               IF (IN_BIN(ID)) THEN
                  IF (WINDOW%ISCMIN(ID).EQ.0) WINDOW%ISCMIN(ID) = IS
                  WINDOW%ISCMAX(ID) = IS
               END IF
            END DO
            IF (SECTOR_IS.GT.2) THEN
               WINDOW%IDCMIN(IS) = 1
               WINDOW%IDCMAX(IS) = MDC
            END IF
            WINDOW%exact_sector = .FALSE.
         END IF
         IF (SECTOR_IS.GT.0) THEN
            WINDOW%IDDLOW = MIN(WINDOW%IDDLOW, WINDOW%IDCMIN(IS))
            WINDOW%IDDTOP = MAX(WINDOW%IDDTOP, WINDOW%IDCMAX(IS))
         END IF
      END DO
   ELSE

!     *** initialize array's in theta direction ***
!
!     Only the frequencies whose bins are worked out below need ANYBIN
!     to start at false: the first one, and all of them with a current.
!     Without a current every other frequency gets the bins of the first,
!     all MDC of them, so clearing those first only writes them twice.

      do IS = 1, MSC
         WINDOW%IDCMIN(IS) = 0
         WINDOW%IDCMAX(IS) = 0
      end do
      IF (ICUR.EQ.0) THEN
         do ID = 1, MDC
            ANYBIN(ID,1) = .FALSE.
         end do
      ELSE
         do IS = 1, MSC
            do ID = 1, MDC
               ANYBIN(ID,IS) = .FALSE.
            end do
         end do
      END IF

!     *** initialize arrays in frequency direction ***

      do ID = 1, MDC
         WINDOW%ISCMIN(ID) = 1
         WINDOW%ISCMAX(ID) = 1
      end do

!     *** set variables ***

!     --- part of computation of RDXs and RDYs moved to routine SWGEOM    40.41
!
!     *** For curvilinear version we do not distinguish if      ***
!     *** there is current or not, to know if certain bin       ***
!     *** belongs to certain sweep              VER. 30.21      ***
!
!     *** calculate minimum and maximum counters in theta space ***
!     *** if a current is present: IDCMIN and IDCMAX            ***
!
!     *** DO LOOP totally organized for curvilinear 30.21       ***
!
!     Without a current the propagation velocity has the same direction
!     at every frequency, so the bins of the sweep, their number and
!     their limits are those of the first frequency. They are copied
!     instead of being worked out again for every frequency. IDSUM still
!     holds the number of bins of the first frequency. Should the first
!     frequency have given one of the error messages below, every
!     frequency is worked out as before, so that it gives its own message.

      IRREGULAR = .FALSE.
!     exact_sector says whether the bins of the sweep are, at every
!     frequency, exactly the directions IDCMIN to IDCMAX. It is taken back
!     below for a frequency whose bins do not form one sector, and when
!     there are no bins at all.
      do IS = 1, MSC
         IF (IS.GT.1 .AND. ICUR.EQ.0 .AND. .NOT.IRREGULAR) THEN
!        All remaining frequencies at once: the same result as copying
!        them one by one, without the address arithmetic of the pointer
!        components of WINDOW at every frequency.
            DO IS2 = IS, MSC
               ANYBIN(:,IS2) = ANYBIN(:,1)
            ENDDO
            IF (IDSUM.GT.0) WINDOW%ISSTOP = MAX(MSC,WINDOW%ISSTOP)
            WINDOW%IDCMIN(IS:MSC) = WINDOW%IDCMIN(1)
            WINDOW%IDCMAX(IS:MSC) = WINDOW%IDCMAX(1)
            IF ( SECTOR_1 .GT. 0 ) THEN
               WINDOW%IDDLOW = MIN ( WINDOW%IDDLOW , WINDOW%IDCMIN(1) )
               WINDOW%IDDTOP = MAX ( WINDOW%IDDTOP , WINDOW%IDCMAX(1) )
            END IF
            EXIT
         ENDIF
         SECTOR_IS = 0
         IDCLOW  = 0
         IDCHGH  = 0
         IDSUM   = 0
         DO ID = 1, MDC
            IF (IS .EQ. 1 .OR. ICUR .GT. 0) THEN
               CAXMID = CAX(ID,IS,1)*RDX(1) + CAY(ID,IS,1)*RDY(1)
               CAYMID = CAX(ID,IS,1)*RDX(2) + CAY(ID,IS,1)*RDY(2)
               IF (CAXMID .GE. 0. .AND. CAYMID .GE. 0.) THEN
                  ANYBIN(ID,IS) = .TRUE.
                  IDSUM = IDSUM + 1
                  ISSLOW = MIN(IS,ISSLOW)
                  WINDOW%ISSTOP = MAX(IS,WINDOW%ISSTOP)
               ENDIF
               IF (TESTFL .AND. ITEST .GE. 190) &
                  WRITE(PRINTF,"( ' IS ID CXM CYM ANYBIN :',2(1X,I4),2(1X,E11.4),L2)") IS,ID,CAXMID,CAYMID,ANYBIN(ID,IS)
            ELSE
!           no current: if bin IS=1 is in sweep, all with same ID are     40.13
               ANYBIN(ID,IS) = ANYBIN(ID,1)
               IF (ANYBIN(ID,1)) THEN
                  IDSUM = IDSUM + 1
                  WINDOW%ISSTOP = MAX(IS,WINDOW%ISSTOP)
               ENDIF
            ENDIF
         ENDDO

!       determine boundaries of sector and counter SECTOR_IS

         do ID = 1, MDC
            LOWBIN = .FALSE.
            HGHBIN = .FALSE.
            IF (ANYBIN(ID,IS)) THEN
!           check if this active bin is a lower Theta-boundary            40.13
               IF ( ID .EQ. 1 ) THEN
                  IF (FULCIR) THEN
                     IF (.NOT.ANYBIN(MDC,IS)) LOWBIN = .TRUE.
                  ELSE
                     LOWBIN = .TRUE.
                  ENDIF
               ELSE
                  IF (.NOT.ANYBIN(ID-1,IS)) LOWBIN = .TRUE.
               ENDIF
!           check if this active bin is a higher Theta-boundary           40.13
               IF ( ID .EQ. MDC ) THEN
                  IF (FULCIR) THEN
                     IF (.NOT.ANYBIN(1,IS)) HGHBIN = .TRUE.
                  ELSE
                     HGHBIN = .TRUE.
                  ENDIF
               ELSE
                  IF (.NOT.ANYBIN(ID+1,IS)) HGHBIN = .TRUE.
               ENDIF
            END IF
            IF (LOWBIN) THEN
               SECTOR_IS = SECTOR_IS + 1
               IDCLOW = ID
            ENDIF
            IF (HGHBIN) THEN
               SECTOR_IS = SECTOR_IS + 1
               IDCHGH = ID
            ENDIF
         end do
         IF (IS.EQ.1) IRREGULAR = SECTOR_IS.EQ.1 .OR. SECTOR_IS.EQ.3 .OR. &
            (IDSUM.EQ.MDC .AND. FULCIR .AND. SECTOR_IS.NE.0) .OR. (IDSUM.EQ.0 .AND. SECTOR_IS.NE.0)
!       check value of SECTOR_IS
         IF (SECTOR_IS.EQ.1 .OR. SECTOR_IS.EQ.3) WRITE (PRTEST, "(' error SWPSEL directions ', 6I6)") &
            SWPDIR, IS, SECTOR_IS, IDSUM, IDCLOW, IDCHGH
!        *** set the minimum and maximum counters for a sweep ***

         IF ( IDSUM .EQ. MDC ) THEN
            IF (FULCIR .AND. SECTOR_IS.NE.0) WRITE (PRTEST, "(' error SWPSEL directions ', 6I6)") &
               SWPDIR, IS, SECTOR_IS, IDSUM, IDCLOW, IDCHGH
            WINDOW%IDCMIN(IS) = 1
            WINDOW%IDCMAX(IS) = MDC
            SECTOR_IS = 1
         ELSE IF ( IDSUM .EQ. 0 ) THEN
!         for this IS there are no active bins
            IF (SECTOR_IS.NE.0) WRITE (PRTEST, "(' error SWPSEL directions ', 6I6)") SWPDIR, IS, &
               SECTOR_IS, IDSUM, IDCLOW, IDCHGH
!         new values assigned because old ones cause problems in SWSNL2   40.13
            WINDOW%IDCMIN(IS) = 9
            WINDOW%IDCMAX(IS) = -9
            SECTOR_IS = 0
         ELSE
            IF ( IDCLOW .GT. IDCHGH ) IDCLOW = IDCLOW - MDC
            WINDOW%IDCMIN(IS) = IDCLOW
            WINDOW%IDCMAX(IS) = IDCHGH
         END IF

!       *** if 4 sectors are present then set counters ***

         IF ( SECTOR_IS .GT. 2 ) THEN
            WINDOW%IDCMIN(IS) = 1
            WINDOW%IDCMAX(IS) = MDC
            WINDOW%exact_sector = .FALSE.
         ELSE IF ( IDSUM .GT. 0 .AND. IDSUM .LT. MDC .AND. SECTOR_IS .NE. 2 ) THEN
            WINDOW%exact_sector = .FALSE.
         END IF
         IF (IS.EQ.1) SECTOR_1 = SECTOR_IS
         IF ( SECTOR_IS .GT. 0 ) THEN
            WINDOW%IDDLOW = MIN ( WINDOW%IDDLOW , WINDOW%IDCMIN(IS) )
            WINDOW%IDDTOP = MAX ( WINDOW%IDDTOP , WINDOW%IDCMAX(IS) )
         END IF

      end do

!     *** calculate minimum and maximum counters in frequency ***
!     *** space if a current is present: ISCMIN and ISCMAX    ***

!     *** Determine counters for a certain sweep ***

      do IDDUM = WINDOW%IDDLOW, WINDOW%IDDTOP
         ID = IDDUM
         IF (ID.LT.1) ID = ID + MDC
         IF (ID.GT.MDC) ID = ID - MDC
         LOWEST = .TRUE.
         IF (ICUR.EQ.0) THEN
!        The sweep copied the first frequency's directions to all the
!        others. Each direction is active at every frequency or at none.
            IF (ANYBIN(ID,1)) THEN
               ISCLOW = 1
               ISCHGH = MSC
               LOWEST = .FALSE.
            END IF
         ELSE
            do IS = 1, MSC
               IF (ANYBIN(ID,IS)) THEN
                  IF ( LOWEST ) THEN
                     ISCLOW = IS
                     LOWEST = .FALSE.
                  ENDIF
                  ISCHGH = IS
               END IF
            end do
         END IF

!       *** set the minimum and maximum counters in arrays ***

         IF (.NOT.LOWEST) THEN
            WINDOW%ISCMIN(ID) = ISCLOW
            WINDOW%ISCMAX(ID) = ISCHGH
            IF (WINDOW%ISCMIN(ID).LT.ISSLOW) WRITE (PRINTF,*) &
               ' error SWPSEL, ISSLOW=', ISSLOW, 'ISCMIN=', WINDOW%ISCMIN(ID), &
               ' for ID=', ID
            IF (WINDOW%ISCMAX(ID).GT.WINDOW%ISSTOP) WRITE (PRINTF,*) &
               ' error SWPSEL, ISSTOP=', WINDOW%ISSTOP, 'ISCMAX=', WINDOW%ISCMAX(ID), &
               ' for ID=', ID
         ELSE
!         *** no frequencies fall within the sweep ***
            WINDOW%ISCMIN(ID) = 0
            WINDOW%ISCMAX(ID) = 0
         ENDIF

      end do

   END IF

!     *** calculate the maximum number of counters in both ***
!     *** directional space and frequency space            ***

   IF (WINDOW%IDDLOW.NE.9999) THEN
      IF (WINDOW%IDDTOP.EQ.-9999) WRITE (PRTEST, "(' error SWPSEL min & max dir ', 5I7)") WINDOW%IDDLOW, WINDOW%IDDTOP
      IDTOT = ( WINDOW%IDDTOP - WINDOW%IDDLOW ) + 1
      IF (ICUR .EQ. 1) THEN
         IF (IDTOT.LT.3) THEN
            WINDOW%IDDTOP = WINDOW%IDDTOP + 1
            IF (IDTOT.EQ.1) WINDOW%IDDLOW = WINDOW%IDDLOW - 1
            IDTOT = 3
         ENDIF
      ENDIF
   ELSE
      IF (WINDOW%IDDTOP.NE.-9999) WRITE (PRTEST, "(' error SWPSEL min & max dir ', 5I7)") WINDOW%IDDLOW, WINDOW%IDDTOP
      IDTOT = 0
   ENDIF

   IF (ISSLOW.NE.9999) THEN
      IF (ITEST.GE.20) THEN
         IF (ISSLOW.NE.1 .OR. WINDOW%ISSTOP.EQ.-9999) &
            WRITE (PRTEST, "(' error SWPSEL in:', 2I5,',  min & max freq ', 5I7)") ix1-1, iy1-1, ISSLOW, WINDOW%ISSTOP
      ENDIF
      ISSLOW = 1
!       minimal value of ISSTOP is 4 (or MSC if MSC<4)                    40.13
      IF (ICUR.GT.0) WINDOW%ISSTOP = MAX(MIN(4,MSC),WINDOW%ISSTOP)
      ISTOT = ( WINDOW%ISSTOP - ISSLOW ) + 1
   ELSE
      IF (WINDOW%ISSTOP.NE.-9999) WRITE (PRTEST, "(' error SWPSEL in:', 2I5,',  min & max freq ', 5I7)") ix1-1, &
         iy1-1, ISSLOW, WINDOW%ISSTOP
      ISTOT = 0
      IF (IDTOT.NE.0) WRITE (PRTEST, "(' error SWPSEL in:', 2I5,'  min&max freq&dir ', 5I7)") ix1-1, &
         iy1-1, ISSLOW, WINDOW%ISSTOP, WINDOW%IDDLOW, WINDOW%IDDTOP
   ENDIF

   IF (ISSLOW.EQ.9999) WINDOW%exact_sector = .FALSE.

!     *** check if IDTOT is less then MDC ***

   IF ( IDTOT .GT. MDC ) THEN
      WINDOW%IDDLOW = 1
      WINDOW%IDDTOP = MDC
      IDTOT  = MDC
   END IF

!     Record whether every frequency 1..MSC has the same non-empty direction
!     range and store its 1 or 2 contiguous segments once per sweep visit.
!     Without a current (and without an irregular sector warning) SWPSEL
!     already copied IDCMIN(1)..IDCMAX(1) to every frequency, so no scan is
!     needed there. Downstream source, refraction and solver routines read
!     these cached segments instead of calling direction_segments per IS.
   WINDOW%same_range = .FALSE.
   WINDOW%nseg = 0
   WINDOW%seg_first = 1
   WINDOW%seg_last = 0
   IF ( WINDOW%ISSTOP.EQ.MSC .AND. IDTOT.GT.0 ) THEN
      IF ( WINDOW%IDCMIN(1).LE.WINDOW%IDCMAX(1) ) THEN
         WINDOW%same_range = .TRUE.
         IF (ICUR.NE.0 .OR. IRREGULAR) THEN
            DO IS = 2, MSC
               IF (WINDOW%IDCMIN(IS).NE.WINDOW%IDCMIN(1) .OR. &
                  WINDOW%IDCMAX(IS).NE.WINDOW%IDCMAX(1)) THEN
                  WINDOW%same_range = .FALSE.
                  EXIT
               END IF
            END DO
         END IF
         IF (WINDOW%same_range) THEN
            CALL direction_segments(WINDOW%IDCMIN(1), WINDOW%IDCMAX(1), &
               WINDOW%nseg, WINDOW%seg_first, WINDOW%seg_last)
         END IF
      END IF
   END IF

!     *** check if the lowest frequency is not blocked !    ***
!     *** this can occur in real cases if the depth is very ***
!     *** small and the current velocity is large           ***
!     *** the propagation velocity Cg = sqrt (gd) < U       ***

   IF (ICUR .EQ. 1 .AND. FULCIR .AND. &
      ISSLOW.NE.1 .AND. ISSLOW.NE.9999) THEN
      CALL MSGERR (2,'The lowest freqency is blocked')
      WRITE (PRINTF, "(A, 2I4, A, F6.2, A, 2F6.2)") ' at point:', ix1+MXF-2, &
         iy1+MYF-2, &
         ' dep=', DEP2(kc1), &
         '  U=', UX2(kc1), UY2(kc1)
      IF (ITEST.GE.10) THEN
         WRITE (PRINTF, "(A, 6I8,A,I1)") ' spectral limits:', ISTOT, ISSLOW, &
            WINDOW%ISSTOP, IDTOT, WINDOW%IDDLOW, WINDOW%IDDTOP, ' sweep=',SWPDIR
         IF (ITEST.GE.60) THEN
            IF (ix1.GT.1 .AND. ix1.LT.MXC .AND. &
               iy1.GT.1 .AND. iy1.LT.MYC) THEN
               WRITE (PRINTF, *) ' surrounding points'
               DO IY=-1,1
                  WRITE (PRINTF, "(1X, 3I6, 3(' | ', 3F9.2))") &
                     (KGRPNT(ix1+IX,iy1+IY), IX=-1,1), &
                     (DEP2(KGRPNT(ix1+IX,iy1+IY)), IX=-1,1), &
                     (UX2(KGRPNT(ix1+IX,iy1+IY)), IX=-1,1), &
                     (UY2(KGRPNT(ix1+IX,iy1+IY)), IX=-1,1)
               ENDDO
            ENDIF
         ENDIF
      ENDIF
!       write this point to ERRPTS file (BLOCKed option)                  40.13
      IF (ERRPTS.GT.0.AND.IAMMASTER) THEN
         WRITE(ERRPTS,"(I4, 1X, I4, 1X, I2)") ix1+MXF-1, iy1+MYF-1, 3
      END IF
      IC = 1
      GROUP = SQRT ( GRAV * DEP2(kc1) )
      UABS  = SQRT ( UX2(kc1)**2 + UY2(kc1)**2 )
      IF ( UABS .GT. GROUP ) THEN
         WRITE(PRINTF,"(' warning, at point:',2I4,' |U|=',F8.2,' > Cg=',F8.2)") ix1-1, iy1-1, UABS, GROUP
      ENDIF
   ENDIF

!     *** test output ***

   IF ( TESTFL .AND. ITEST .GE. 30 ) THEN
      IC = 1
      WRITE (PRTEST,"(' subr SWPSEL: Point  SWPDIR ICUR :',3I5 )") kc1,SWPDIR,ICUR
      WRITE (PRTEST,"('      IDDLOW IDDTOP ISSLOW ISSTOP:',4I4 )") WINDOW%IDDLOW, WINDOW%IDDTOP ,ISSLOW, WINDOW%ISSTOP
      WRITE (PRTEST,"('      IDTOT ISTOT                :',4I4 )") IDTOT , ISTOT
      IF (ITEST.GE.120) THEN
         WRITE(PRTEST,*) ' Counters in directional space '
         WRITE(PRTEST,*) '       IS     IDCMIN  IDCMAX  SECTOR'
         DO IS = ISSLOW, WINDOW%ISSTOP
            SECTOR_IS = 0
            IDSUM = 0
            DO ID = 1, MDC
               IF (ANYBIN(ID,IS)) THEN
                  IDSUM = IDSUM + 1
                  IF (ID.EQ.1) THEN
                     IF (.NOT.FULCIR .OR. .NOT.ANYBIN(MDC,IS)) SECTOR_IS = SECTOR_IS + 1
                  ELSE IF (.NOT.ANYBIN(ID-1,IS)) THEN
                     SECTOR_IS = SECTOR_IS + 1
                  END IF
                  IF (ID.EQ.MDC) THEN
                     IF (.NOT.FULCIR .OR. .NOT.ANYBIN(1,IS)) SECTOR_IS = SECTOR_IS + 1
                  ELSE IF (.NOT.ANYBIN(ID+1,IS)) THEN
                     SECTOR_IS = SECTOR_IS + 1
                  END IF
               END IF
            END DO
            IF (IDSUM.EQ.MDC) THEN
               SECTOR_IS = 1
            ELSE IF (IDSUM.EQ.0) THEN
               SECTOR_IS = 0
            END IF
            WRITE(PRTEST,"(2X,I5,3X,3I8)") IS, WINDOW%IDCMIN(IS), WINDOW%IDCMAX(IS) , SECTOR_IS
         ENDDO
         WRITE(PRTEST,*) ' Counters in frequency space '
         WRITE(PRTEST,*) '       ID     ISCMIN  ISCMAX  THETA'
         DO IDDUM = WINDOW%IDDTOP, WINDOW%IDDLOW, -1
            ID = MOD ( IDDUM - 1 + MDC, MDC) + 1
            THDIR = SPCDIR(ID,1) * 180. / PI
            WRITE(PRTEST,"(2X,I5,3X,2I8,3X,F8.2)") ID, WINDOW%ISCMIN(ID), WINDOW%ISCMAX(ID), THDIR
         ENDDO
         WRITE(PRTEST,*)
      ENDIF
      IF (IDTOT.GT.0) THEN
         IF (ITEST.GE.90) THEN
            WRITE(PRTEST,"(' Active bins in spectral space -> ID: ', I3,' to ',I3)") WINDOW%IDDLOW, WINDOW%IDDTOP
            DO IDDUM = WINDOW%IDDTOP+1, WINDOW%IDDLOW-1, -1
               ID = MOD ( IDDUM - 1 + MDC, MDC) + 1
               WRITE(PRTEST,"(I4,25L3)") &
                  ID, (ANYBIN(ID,IS),IS=ISSLOW, MIN(WINDOW%ISSTOP,25))
            ENDDO
            WRITE(PRTEST,"(6X,'1',9X,5(I3,12X))")(IS, IS=ISSLOW+4, MIN(WINDOW%ISSTOP,25), 5 )
            WRITE(PRTEST,*)
         ENDIF
      ELSE
         WRITE(PRTEST,"(' No active bins in sweep', I2)") SWPDIR
      ENDIF
      IF ( ICUR .EQ. 0 ) THEN
         WRITE (PRTEST,"(' SWPSEL: IDDLOW IDDTOP  :',5(1X,I3))") WINDOW%IDDLOW, WINDOW%IDDTOP
      END IF
   END IF

!     End of the subroutine SWPSEL

   RETURN
end subroutine SWPSEL

!****************************************************************

SUBROUTINE SPROXY (CAX        , &
   CAY        ,CGO        ,ECOS       , &
   ESIN       ,UX2        ,UY2        , &
   SWPDIR     ,DIFFR &
   ,st_kc,st_n,OLD_LEVEL &
   , TESTFL, IC_FIRST, IC_LAST, WINDOW, IS_FIRST, IS_LAST, ID_LO, ID_HI)

!****************************************************************

   USE swan_service_interfaces, ONLY: STRACE
   USE swan_stencil, ONLY: MICMAX
   USE swan_physics_selection
   USE swan_computational_grid
   USE swan_spectral_grid
   USE swan_diagnostics_level
   USE swan_io_units

   IMPLICIT NONE(TYPE, EXTERNAL)

   LOGICAL, INTENT(IN) :: TESTFL
   TYPE(diffraction_state_t), INTENT(IN) :: DIFFR
   INTEGER, INTENT(IN) :: st_kc(MICMAX), st_n
   LOGICAL, INTENT(IN) :: OLD_LEVEL
   INTEGER, INTENT(IN), OPTIONAL :: IC_FIRST, IC_LAST, IS_FIRST, IS_LAST, ID_LO, ID_HI
   TYPE(spectral_window_t), INTENT(IN), OPTIONAL :: WINDOW

!  IC_FIRST, IC_LAST: the points of the stencil to fill; without them all
!             st_n points.
!  WINDOW   : with it, only the bins of the sweep are filled: the
!             frequencies 1 to ISSTOP and the directions IDDLOW to IDDTOP.
!             Without it all bins. SWOMPU says which caller reads what.

!  TESTFL says whether the grid point is a test point.

!  Stencil addresses and width passed explicitly by SWOMPU.
!
!  OLD_LEVEL says that the velocities are those of the previous time level
!  (CAX1, CAY1), or serve as such (SWOMPU, when both levels are equal). The
!  points 4 and 5 of the stencil are read for that level only, by SANDL.
!  The velocities of the new level are read in the points 1 to 3 and from
!  6 on (SWPSEL, SPROSD, DSPHER, SPREDT, SWTRCF and the schemes STRSXY,
!  SORDUP and SANDL), so for that level alone the points 4 and 5 are left
!  as they are, unless the velocities are printed below.

!   --|-----------------------------------------------------------|--
!     | Delft University of Technology                            |
!     | Faculty of Civil Engineering and Geosciences              |
!     | Environmental Fluid Mechanics Section                     |
!     | P.O. Box 5048, 2600 GA  Delft, The Netherlands            |
!     |                                                           |
!     | Programmers: The SWAN team                                |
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
!     1. UPDATE
!
!        40.13, Oct. 01: loop over IC now inside this subroutine
!        40.21, Aug. 01: adaption of velocities in case of diffraction
!        40.41, Oct. 04: common blocks replaced by modules, include files removed
!
!     2. PURPOSE
!
!        computes the propagation velocities of energy in X-, Y-
!        -space, i.e., CAX, CAY, in the presence or absence of
!        currents, for the action balance equation.
!
!        The propagation velocities are computed for the fully 360
!        degrees sector.
!
!     3. METHOD
!
!        The next equation are calculated:
!
!              @X     _
!        CAX = -- = n C cos (id) + Ux  = CGO cos(id) + Ux
!              @T
!
!              @Y     _
!        CAY = -- = n C sin(id)  + Uy  = CGO sin(id) + Uy
!              @T
!                                                         _
!     4. PARAMETERLIST
!
!        IC       Dummy variable: ICode gridpoint:
!                 IC = 1  Top or Bottom gridpoint
!                 IC = 2  Left or Right gridpoint
!                 IC = 3  Central gridpoint
!                Whether which value IC has, depends of the sweep
!                If necessary ic can be enlarged by increasing
!                the array size of ICMAX
!        IX      Counter of gridpoints in x-direction
!        IY      Counter of gridpoints in y-direction
!        IS      Counter of relative frequency band
!        ID      Counter of directional distribution
!        ICUR    Indicator for current
!        ICMAX   Maximum array size for the points of the molecule
!        MXC     Maximum counter of gridppoints in x-direction
!        MYC     Maximum counter of gridppoints in y-direction
!        MSC     Maximum counter of relative frequency
!        MDC     Maximum counter of spectral directions
!
!        REAL:
!        ----
!        COEF    auxiliary coefficient
!        VLSINH  value of the SINH for a certain value of 2KD
!
!
!        one and more dimensional arrays:
!        ---------------------------------
!
!        CAX    3D    Wave transport velocity in x-dirction, function of
!                     (ID,IS,IC)
!        CAY    3D    Wave transport velocity in y-dirction, function of
!                     (ID,IS,IC)
!        CGO    2D    group velocity
!        DEP2   2D    (Nonstationary case) depth as function of X and Y
!                     at time T+DIT
!        ECOS   1D    Represent the values of cos(d) of each spectral
!                     direction
!        ESIN   1D    Represent the values of sin(d) of each spectral
!                     direction
!        KWAVE  2D    wavenumber as function of the relative frequency S
!        UX2    2D    X-component of current velocity of X and Y at
!                     time T+1
!        UY2    2D    Y-component of current velocity of X and Y at
!                     time T+1
!
!     5. SUBROUTINES CALLING
!
!        ---
!
!     6. SUBROUTINES USED
!
!        ---
!
!     7. Common blocks used
!
!
!     8. REMARKS
!
!     9. STRUCTURE
!
!       ******************************************************************
!       *  attention! in the action balance equation the term            *
!       *  dx                                                            *
!       *  -- = CGO + U = CX  with x, CGO, U and CX vectors              *
!       *  dt                                                            *
!       *  is in the literature the term dx/dt often indicated           *
!       *  with CX and CY in the action balance equation.                *
!       *  In this program we use:    CAX = CGO + U                      *
!       ******************************************************************
!
!   ------------------------------------------------------------
!   If depth is negative ( DEP(IX,IY) <= 0), then,
!     For every point in S and D-direction do,
!       Give propagation velocities default values :
!       CAX(ID,IS,IC)     = 0.   {propagation velocity of energy in X-dir.}
!       CAY(ID,IS,IC)     = 0.   {propagation velocity of energy in Y-dir.}
!     ---------------------------------------------------------
!   Else if current is on (ICUR > 0) then,
!     For every point in S and D-direction do,  {using the output of SWAPAR}
!       S = logaritmic distributed via LOGSIG
!       Compute propagation velocity in X-direction:
!
!               1    K(IS,IC)DEP2(IX,IY)      S cos(D)
!       CAX = ( - + ------------------------) --------- + UX2(IX,IY)
!               2   sinh 2K(IS,IC)DEP2(IX,IY) |K(IS,IC)|
!
!       ------------------------------------------------------
!       Compute propagation velocity in Y-direction:
!
!               1    K(IS,IC)DEP2(IX,IY)      S sin(D)
!       CAY = ( - + ------------------------) -------- + UY2(IX,IY)
!               2   sinh 2K(IS,IC)DEP2(IX,IY) |K(IS,IC)|
!
!       ------------------------------------------------------
!   Else if current is not on (ICUR = 0)
!     For every point in S and D-direction do
!       S = logarithmic distributed via LOGSIG
!       Compute propagation velocity in X-direction:
!
!               1    K(IS,IC)DEP2(IX,IY)        S cos(D)
!       CAX = ( - + ------------------------) ----------
!               2   sinh 2K(IS,IC)DEP2(IX,IY)  |K(IS,IC)|
!
!       ------------------------------------------------------
!       Compute propagation velocity in Y-direction:
!
!               1    K(IS,IC)DEP2(IX,IY)        S sin(D)
!       CAY = ( - + ------------------------) ----------
!               2   sinh 2K(IS,IC)DEP2(IX,IY)  |K(IS,IC)|
!
!     ----------------------------------------------------------
!   End IF
!   ------------------------------------------------------------
!   End of SPROXY
!   ------------------------------------------------------------
!
!     10. SOURCE
!
!************************************************************************

   INTEGER, SAVE :: IENT = 0
   INTEGER  IP, IC    ,IS    ,ID    ,SWPDIR
   INTEGER  IC1, IC2, IS1, IS2, NSEG, ISEG, IDFIRST(2), IDLAST(2)

   REAL     CAX(MDC,MSC,MICMAX)          , &
      CAY(MDC,MSC,MICMAX)          , &
      CGO(MSC,MICMAX)              , &
      ECOS(MDC)                   , &
      ESIN(MDC)                   , &
      UX2(MCGRD)                , &
      UY2(MCGRD)

   IF (LTRACE) CALL STRACE (IENT,'SPROXY')

   IF (TESTFL .AND. ITEST .GE. 5 ) WRITE (PRTEST,"(' Start SPROXY ', 4I5)")SWPDIR,st_kc(1)

!     which stencil points and which bins are filled

   IC1 = 1
   IC2 = st_n
   IF (PRESENT(IC_FIRST)) IC1 = IC_FIRST
   IF (PRESENT(IC_LAST)) IC2 = IC_LAST
   IS1 = 1
   IF (PRESENT(WINDOW)) THEN
      IS2 = WINDOW%ISSTOP
      CALL prop_direction_segments(WINDOW%IDDLOW, WINDOW%IDDTOP, NSEG, IDFIRST, IDLAST)
   ELSE
      IS2 = MSC
      CALL prop_direction_segments(1, MDC, NSEG, IDFIRST, IDLAST)
   END IF
   IF (PRESENT(IS_FIRST)) IS1 = IS_FIRST
   IF (PRESENT(IS_LAST)) IS2 = IS_LAST
   IF (PRESENT(ID_LO) .AND. PRESENT(ID_HI)) THEN
      IF (ID_HI - ID_LO + 1 .GE. MDC) THEN
         CALL prop_direction_segments(1, MDC, NSEG, IDFIRST, IDLAST)
      ELSE
         CALL prop_direction_segments(ID_LO, ID_HI, NSEG, IDFIRST, IDLAST)
      END IF
   END IF

   DO IC = IC1, IC2
      IF ((IC.GT.9 .OR. (.NOT.OLD_LEVEL .AND. (IC.EQ.4 .OR. IC.EQ.5))) .AND. &
         .NOT.(TESTFL .AND. ITEST .GE. 120)) CYCLE
      IF ( st_kc(IC) .LE. 1 ) THEN
         do IS = IS1, IS2
            do ISEG = 1, NSEG
               do ID = IDFIRST(ISEG), IDLAST(ISEG)
                  CAX(ID,IS,IC) = 0.
                  CAY(ID,IS,IC) = 0.
               end do
            end do
         end do
      ELSE IF (IDIFFR.EQ.1 .AND. PDIFFR(3).NE.0.) THEN
         IF (ICUR.EQ.1) THEN
            do IS = IS1, IS2
               do ISEG = 1, NSEG
                  !$OMP SIMD
                  do ID = IDFIRST(ISEG), IDLAST(ISEG)
                     CAX(ID,IS,IC) = (CGO(IS,IC) * ECOS(ID)) * diffr%param(st_kc(IC)) + UX2(st_kc(IC))
                     CAY(ID,IS,IC) = (CGO(IS,IC) * ESIN(ID)) * diffr%param(st_kc(IC)) + UY2(st_kc(IC))
                  end do
               end do
            end do
         ELSE
            do IS = IS1, IS2
               do ISEG = 1, NSEG
                  !$OMP SIMD
                  do ID = IDFIRST(ISEG), IDLAST(ISEG)
                     CAX(ID,IS,IC) = (CGO(IS,IC) * ECOS(ID)) * diffr%param(st_kc(IC))
                     CAY(ID,IS,IC) = (CGO(IS,IC) * ESIN(ID)) * diffr%param(st_kc(IC))
                  end do
               end do
            end do
         END IF
      ELSE IF (ICUR.EQ.1) THEN
         do IS = IS1, IS2
            do ISEG = 1, NSEG
               !$OMP SIMD
               do ID = IDFIRST(ISEG), IDLAST(ISEG)
                  CAX(ID,IS,IC) = CGO(IS,IC) * ECOS(ID) + UX2(st_kc(IC))
                  CAY(ID,IS,IC) = CGO(IS,IC) * ESIN(ID) + UY2(st_kc(IC))
               end do
            end do
         end do
      ELSE
         do IS = IS1, IS2
            do ISEG = 1, NSEG
               !$OMP SIMD
               do ID = IDFIRST(ISEG), IDLAST(ISEG)
                  CAX(ID,IS,IC) = CGO(IS,IC) * ECOS(ID)
                  CAY(ID,IS,IC) = CGO(IS,IC) * ESIN(ID)
               end do
            end do
         end do
      ENDIF

!       *** test output ***

      IF ( IC .EQ. 1 .AND. TESTFL .AND. ITEST .GE. 120 ) THEN
         DO IP = 1, st_n
            WRITE(PRINTF,"(' SPROXY: IC INDEX UX2 UY2       :', 2I5, '  UX,UY:', 2(1X,E12.4))") IP, &
                  st_kc(IP),UX2(st_kc(IP)),UY2(st_kc(IP))
         ENDDO
         IF (ITEST.GE.220) THEN
            do IS = 1, MSC
               do ID = 1, MDC
                  WRITE(PRINTF,"(' IS ID <CAX CAY>:',2I4,10(1X,2E11.4))") IS, ID, &
                     (CAX(ID,IS,IP), CAY(ID,IS,IP), IP=1,st_n)
               end do
            end do
         ENDIF
      ENDIF
   ENDDO ! end loop over IC

   RETURN
end subroutine SPROXY

!****************************************************************

SUBROUTINE SPROSD (SPCSIG     ,KWAVE      ,CAS        , &
   CAD        ,CGO        , &
   DEP2       ,DEP1       ,ECOS       , &
   ESIN       ,UX2        ,UY2        , &
   COSCOS     ,SINSIN     ,SINCOS     , &
   RDX        ,RDY        , &
   CAX        ,CAY        , &
   XCGRID     ,YCGRID     ,WINDOW     ,DIFFR &
   ,st_kc5,st_ix1,st_iy1 &
   , TESTFL)

!****************************************************************

   USE swan_avx2_kernels, ONLY: avx2_enabled, sprosd_fast_avx2
   USE swan_sse2_kernels, ONLY: sprosd_fast_sse2
   USE swan_service_interfaces, ONLY: STRACE, internal_error
   USE m_propcache, ONLY: prop_sinh2kd, prop_cache_valid, prop_kwave
   USE swan_coordinate_offset
   USE swan_run_mode
   USE swan_stencil, ONLY: MICMAX
   USE swan_physics_selection
   USE swan_numerics
   USE swan_physical_settings
   USE swan_computational_grid
   USE swan_spectral_grid
   USE swan_math_constants
   USE swan_diagnostics_level
   USE swan_io_units
   USE M_PARALL
   USE SwanIEM, ONLY: ntf, dfiem, sflog

   IMPLICIT NONE(TYPE, EXTERNAL)

!  Stencil context passed explicitly by SWOMPU.

!   --|-----------------------------------------------------------|--
!     | Delft University of Technology                            |
!     | Faculty of Civil Engineering and Geosciences              |
!     | Environmental Fluid Mechanics Section                     |
!     | P.O. Box 5048, 2600 GA  Delft, The Netherlands            |
!     |                                                           |
!     | Programmers: The SWAN team                                |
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
!  0. Authors
!     30.72: IJsbrand Haagsma
!     30.80: Nico Booij
!     40.03: Nico Booij
!     40.02: IJsbrand Haagsma
!     40.14: Annette Kieftenburg
!     40.21: Agnieszka Herman
!     40.30: Marcel Zijlema
!     40.41: Marcel Zijlema
!     40.59: Erick Rogers
!     40.61: John Warner
!     41.06: Gerbrant van Vledder
!     41.35: Casey Dietrich
!
!  1. Updates
!
!     30.72, Feb. 98: Introduced generic names XCGRID, YCGRID and SPCSIG for SWAN
!     30.80, Nov. 98: Provision for limitation on Ctheta (refraction)
!     30.80, Aug. 99: SWCOMM3.INC included
!     30.80, Sep. 99: SWCOMM2.INC included, limitation modified
!     40.03, Dec. 99: for directions outside the current sweep the depth and
!                     current gradients are computed using the gradient at the
!                     proper side of the grid point.
!                     argument KGRPNT added.
!                     argument IC removed (is always 1)
!                     argument DT removed, shared time state used
!                     code completely revised
!     40.02, Jan. 00: Introduction limiter dependent on Cx, Cy, Dx and Dy
!     40.02, Sep. 00: Corrected order of handling sweeps
!     40.02, Sep. 00: Limiter on refraction only activated when IREFR=-1
!     40.14, Nov. 00: Land points excluded (bug fix)
!     40.21, Aug. 01: adaption of velocities in case of diffraction
!     40.30, Mar. 03: correcting indices of test point with offsets MXF, MYF
!     40.41, Oct. 04: common blocks replaced by modules, include files removed
!     40.59, Aug. 07: replace upwind scheme with centered scheme;
!                     replace @h/@x method for computation of CAD with @C/@x method
!                     limitation procedure removed
!                     sweeping procedure removed
!     40.61, Dec. 06: correction DO loop 60 (IDCMIN, IDCMAX -> IDDLOW,IDDTOP)
!     41.06, Mar. 09: add option of limitation of velocity in theta-direction
!     41.35, Mar. 12: add option of limitation on csigma and ctheta
!
!  2. Purpose
!
!     computes the propagation velocities of energy in S- and
!     D-space, i.e., CAS, CAD, in the presence or absence of
!     currents, for the action balance equation.
!
!  3. Method
!
!     The next equation are solved numerically
!
!           @S   @S   @D   _     @D   @D          _   @U
!     CAS = -- = -- [ -- + U . ( -- + --) ] - CGO K . --
!           @T   @D   @T         @X   @Y              @s
!
!           with:   @S       KS
!                   -- =  ---------
!                   @D    sinh(2KD)
!
!           @D      Cg     @C         @C           @Ux   @Uy
!     CAD = -- = ------- [ --sin(D) - --cos(D)] + [--- - ---] *
!           @T      C      @X         @Y            @X   @Y
!
!                        @Uy               @Ux
!     * sin(D)cos(D) +   ---sin(D)sin(D) - ---cos(D)cos(D)
!                        @X                @Y
!
!     @C/@x appr by:   0.5*RDX(1) * (DEP(KCGRD(5)) - DEP(KCGRD(2)))
!                    + 0.5*RDX(2) * (DEP(KCGRD(4)) - DEP(KCGRD(3)))
!     @C/@y appr by:   0.5*RDY(1) * (DEP(KCGRD(5)) - DEP(KCGRD(2)))
!                    + 0.5*RDY(2) * (DEP(KCGRD(4)) - DEP(KCGRD(3)))
!     etc.
!
!  4. Argument variables
!
!     WINDOW  : spectral window of the grid point; used here are the minimum
!               and maximum direction that is propagated within a sweep
!               (IDDLOW, IDDTOP)
!     DIFFR   : diffraction parameter and its x- and y-derivatives per grid
!               point; used only if diffraction is on (IDIFFR=1)
!     ST_KC5  : grid addresses of the active grid point (1) and of its
!               neighbouring grid points in the stencil (2 to 5)
!     ST_IX1  : x-index of the active grid point
!     ST_IY1  : y-index of the active grid point

!     TESTFL : whether the grid point is a test point
   LOGICAL, INTENT(IN) :: TESTFL
   TYPE(diffraction_state_t), INTENT(IN) :: DIFFR
   INTEGER, INTENT(IN) :: st_kc5(5), st_ix1, st_iy1
   TYPE(spectral_window_t), INTENT(IN) :: WINDOW

!     CAS   : Wave transport velocity in S-direction, function of (ID,IS,IC)
!     CAD   : Wave transport velocity in D-dirctiion, function of (ID,IS,IC)
!     CAX   : Wave transport velocity in X-direction, function of (ID,IS,IC)
!     CAY   : Wave transport velocity in Y-direction, function of (ID,IS,IC)
!     CGO   : Group velocity as function of X and Y and sigma in the
!             direction of wave propagation in absence of currents
!     DEP1  : Depth as function of X and Y at time T
!     DEP2  : (Nonstationary case) depth as function of X and Y at time T+1
!     ECOS  : Represent the values of cos(d) of each spectral direction
!     ESIN  : Represent the values of sin(d) of each spectral direction
!     KWAVE : wavenumber as function of the relative frequency sigma
!     SPCSIG: Relative frequencies in computational domain in sigma-space
!     UX2   : X-component of current velocity of X and Y at time T+1
!     UY2   : Y-component of current velocity of X and Y at time T+1
!     XCGRID: x-coordinate of comput. grid points
!     YCGRID: y-coordinate of comput. grid points

   REAL  :: SPCSIG(MSC)
   REAL  :: XCGRID(MXC,MYC), YCGRID(MXC,MYC)
!     Changed ICMAX to MICMAX, since MICMAX doesn't vary over gridpoint   40.22
   REAL  :: CAS(MDC,MSC,MICMAX)
   REAL  :: CAD(MDC,MSC,MICMAX)
   REAL  :: CAX(MDC,MSC,MICMAX)
   REAL  :: CAY(MDC,MSC,MICMAX)
   REAL  :: CGO(MSC,MICMAX)
   REAL  :: DEP2(MCGRD)                 , &
      DEP1(MCGRD)                 , &
      ECOS(MDC)                   , &
      ESIN(MDC)                   , &
      COSCOS(MDC)                 , &
      SINSIN(MDC)                 , &
      SINCOS(MDC)
!     Changed ICMAX to MICMAX, since MICMAX doesn't vary over gridpoint   40.22
   REAL  :: KWAVE(MSC,MICMAX)
   REAL  :: UX2(MCGRD)                  , &
      UY2(MCGRD)                  , &
      RDX(MICMAX)                 , &
      RDY(MICMAX)

!     variables from common
!
!        ICUR    Indicator for current
!        NSTATC  Indicator if computation is stationary or not
!        MXC     Maximum counter of gridppoints in x-direction
!        MYC     Maximum counter of gridppoints in y-direction
!        MSC     Maximum counter of relative frequency
!        MDC     Maximum counter of spectral directions
!        DYNDEP  if True depths vary with time
!        DT      Time step
!        RDTIM   1/DT                                                     30.80
!
!     local integer variables :

   INTEGER, SAVE :: IENT = 0
   INTEGER  :: IS ! Counter of relative frequency band    !
   INTEGER  :: ID ,ID1   ,ID2 ! Counter of directions  !
   INTEGER  :: IDDUM ! aux. counter of directions !
   INTEGER  :: IDFIRST, IDLAST ! contiguous ranges in the direction loop
   INTEGER  :: KCG1 ! grid address of the active grid point  !
   INTEGER  :: KCG2  ,KCG3 , KCG4, KCG5 ! grid addresses of neighbouring grid points   !
   INTEGER  :: IX1 ! IX1   Counter of gridpoints in x-direction  !
   INTEGER  :: IY1 ! IY1   Counter of gridpoints in y-direction  !
   INTEGER  :: IGRADK ! depth gradient method: 0 @h/@x, 1 @C/@x

!     local real variables :

   REAL  :: KD1 ! KD1           wavenumber * depth
   REAL  :: VLSINH ! VLSINH        sinh of KD1
   REAL  :: CAST1,CAST2,CAST3,CAST4,CAST5 ! aux. quantities to compute Csigma !
   REAL  :: CAD_TMP ! aux. quantity to compute Ctheta  !
   REAL  :: REFR_COEF, REFR_DX, REFR_DY
   REAL  :: DIR_REFR(72), DIR_CUR_S(72), DIR_CUR_A(72), DIR_CUR_B(72), DIR_CUR_C(72), CAS_VAL, CAS_BASE, DUX_DY_SUM, DUX_M_DUY
   REAL  :: REFR_COEF_V(64), DCDX_V(64), DCDY_V(64), CAST1_V(64), CAST5_V(64)
   REAL  :: RDX1_H, RDX2_H, RDY1_H, RDY2_H
   LOGICAL :: HOIST_DIR, FAST_GRADK, USE_SINH_CACHE, USE_KWAVE_CACHE
   LOGICAL :: STENCIL_HAS_LAND ! a point of the five-point stencil is land or dry, now or in the previous time step
   REAL  :: DHDX   ,DHDY ! depth gradient
   REAL  :: DCDX   ,DCDY ! celerity gradient
   REAL  :: DUXDX ,DUXDY ,DUYDX ,DUYDY ! current velocity gradients
   REAL  :: DLOC1, DLOC2, DLOC3, DLOC4, DLOC5 ! depths at active and neighbouring grid points !
   REAL  :: CLOC1, CLOC2, CLOC3, CLOC4, CLOC5 ! depths at active and neighbouring grid points !
   REAL  :: CGLOC1 ! group velocity at active grid point !
   REAL  :: KLOC1, KLOC2, KLOC3, KLOC4, KLOC5 ! wavenumbers at active and neighbouring grid points !
   REAL  :: UXLOC1, UXLOC2, UXLOC3, UXLOC4, UXLOC5 ! Ux at active and neighbouring grid points !
   REAL  :: UYLOC1, UYLOC2, UYLOC3, UYLOC4, UYLOC5 ! Uy at active and neighbouring grid points !

   REAL  :: ALPHA ! upper limit of CFL restriction !
   REAL  :: FAC ! a factor ! 41.06
   REAL  :: FAC2 ! another factor !
   REAL  :: FRLIM ! frequency range in which limit on Ctheta is applied !
   REAL  :: PP ! power of the frequency dependent limiter on refraction !

!  8. Remarks
!
!  Motivation for using @C/@x instead of @h/@x :                                                                                     40.59
!  Formulae for computing CAD via @h/@x and @C/@x are identical. However, they differ in result due to numerics.                     40.59
!     Experiments suggest that @C/@x method with coarse resolution yields results that are similar to those                          40.59
!     using @C/@x or @h/@x with high resolution.                                                                                     40.59
!     By contrast, @h/@x method with coarse resolution yields considerably different result.                                         40.59
!  Further, using @C/@x allows for adding refraction by additional variables included in dispersion relation.                        40.59
!     Specifically, non-rigid seafloor (mud) can cause refraction even when water layer thickness (i.e. depths) are uniform.         40.59
!     Obviously, this type of refraction does require the mud to be non-uniform.                                                     40.59
!
!  Motivation for using centered scheme instead of upwind scheme :                                                                   40.59
!  Similar to above, the difference is only in numerics; experimental results suggest                                                40.59
!     better representation of unknown true solution via centered scheme.                                                            40.59
!  Further, upwind scheme can lead to non-physical asymmetry in CAD, and therefore wave action field                                 40.59
!  Further still, implementation of the upwind scheme in versions such as 40.41 and 40.51 used sweeping to                           40.59
!     keep track of results from neighboring sweeps. This involved large amounts of additional code, which is obviously undesirable. 40.59
!     The utility of this sweeping is not known to this author, since it does not seem to be strictly required by the upwind scheme. 40.59
!     As evidence, note that v30.75 used the upwind scheme, but did not have additional code for sweeping in SPROSD.                 40.59
!
!  Note that since we are using a centered scheme now, we stop before we get to the last grid point.                                 40.59
!  It would be possible to have separate code for falling back to the upwind scheme,                                                 40.59
!  but this may require sweeping, which would mean much additional code, see e.g. code of public release v40.51                      40.59
!
!  Note: RDX and RDY are unavailable for P5-P2 and P4-P3, so we use as approximation, 0.5*RDX(1), etc.                               40.59
!  Experience with implementation of more precise calculations of RDX,RDY, specifically with the SORDUP scheme,                      40.59
!      yielded imperceptible change in results. However, this could be added later if sufficiently motivated.                        40.59
!
!  The depth refraction limitation procedure (i.e. IREFR=-1) has been removed, because it is basically a "dirty fix" which           40.59
!      we hope/expect has been made unnecessary by the other changes here. If we are wrong about this, the "dirty fix" can be        40.59
!      restored, but this is not straightforward, since C is computed from k, which is an input argument not affected by IREFR.      40.59
!      To make this work, the depths would be limited here in SPROSD and k would then need to be calculated                          40.59
!      using the limited depths within SPROSD.                                                                                       40.59
!
!  9. STRUCTURE
!   ------------------------------------------------------------
!       determine celerity and current gradients
!   ------------------------------------------------------------
!   For each frequency do
!       determine auxiliary quantities depending on sigma
!           ----------------------------------------------------
!           using gradients ,  determine
!           Csigma (CAS) and Ctheta (CAD)
!   ------------------------------------------------------------
!   If ITFRE=0
!   Then make values of CAS=0
!   ------------------------------------------------------------
!   If IREFR=0
!   Then make values of CAD=0
!   ------------------------------------------------------------
!
!   10. SOURCE
!
!************************************************************************

   IF (LTRACE) CALL STRACE (IENT,'SPROSD')

   IGRADK = INT(PNUMS(PNUMS_GRADK))
   IF ( IGRADK.NE.0 .AND. IGRADK.NE.1 ) CALL internal_error('SPROSD', 'gradient method is not 0 or 1')

   CAST1 = 0.
   CAST2 = 0.
   CAST3 = 0.
   CAST4 = 0.
   CAST5 = 0.

   DHDX = 0.
   DHDY = 0.

   KCG1 = st_kc5(1)
   KCG2 = st_kc5(2)
   KCG3 = st_kc5(3)
   KCG4 = st_kc5(4)
   KCG5 = st_kc5(5)

!     Refraction and frequency shift are not defined for points
!     neighbouring to landpoints
!
!     Upstream tests the depth of the previous time step only (DEP1), but
!     takes the gradients below from the new depth (DEP2) and from wave
!     numbers that belong to it. A neighbour that falls dry in this time
!     step, or by the set-up of this iteration, has KWAVE = -1, so with the
!     gradient of the phase speed (IGRADK = 1) its phase speed is -sigma,
!     and the point next to the new waterline gets a refraction that belongs
!     to no depth. The fork tests both depths.

   STENCIL_HAS_LAND = (KCG1.EQ.1) .OR. (KCG2.EQ.1) .OR. (KCG3.EQ.1) .OR. &
      (KCG4.EQ.1) .OR. (KCG5.EQ.1) .OR. &
      (DEP1(KCG1).LE.DEPMIN) .OR. (DEP1(KCG2).LE.DEPMIN) .OR. &
      (DEP1(KCG3).LE.DEPMIN) .OR. (DEP1(KCG4).LE.DEPMIN) .OR. &
      (DEP1(KCG5).LE.DEPMIN) .OR. &
      (DEP2(KCG1).LE.DEPMIN) .OR. (DEP2(KCG2).LE.DEPMIN) .OR. &
      (DEP2(KCG3).LE.DEPMIN) .OR. (DEP2(KCG4).LE.DEPMIN) .OR. &
      (DEP2(KCG5).LE.DEPMIN)
   IF ( STENCIL_HAS_LAND ) THEN
      DO IS = 1, MSC
         DO ID = 1, MDC
            CAD(ID,IS,1) = 0.
            CAS(ID,IS,1) = 0.
         ENDDO
      ENDDO
      RETURN
   ENDIF

   IX1  = st_ix1
   IY1  = st_iy1

   DLOC1 = DEP2(KCG1)
   DLOC2 = DEP2(KCG2)
   DLOC3 = DEP2(KCG3)
   DLOC4 = DEP2(KCG4)
   DLOC5 = DEP2(KCG5)

   IF ( ICUR .EQ. 1 ) THEN

      UXLOC1 = UX2(KCG1)
      UXLOC2 = UX2(KCG2)
      UXLOC3 = UX2(KCG3)
      UXLOC4 = UX2(KCG4)
      UXLOC5 = UX2(KCG5)

      UYLOC1 = UY2(KCG1)
      UYLOC2 = UY2(KCG2)
      UYLOC3 = UY2(KCG3)
      UYLOC4 = UY2(KCG4)
      UYLOC5 = UY2(KCG5)

   ENDIF

!     *** test output ***

   IF (TESTFL .AND. ITEST .GE. 100 ) THEN
      WRITE(PRINTF, "(' test SPROSD, location:',2I5,2e12.4,', depth:',F9.2)") IX1+MXF-2, IY1+MYF-2, &
         XCGRID(IX1,IY1)+XOFFS, YCGRID(IX1,IY1)+YOFFS, &
         DLOC1
   ENDIF

!     *** set some terms = 0 ***

   DUXDX = 0.
   DUYDY = 0.
   DUYDX = 0.
   DUXDY = 0.

!     *** compute the derivatives of the depth and the current velocity ***
!
! old upwind scheme:   1DX USING P1-P2
!                      1DY USING P1-P3
! new centered scheme: 2DX USING P5-P2
!                      2DY USING P4-P3
!
!     *** @D/@X ***
!      DHDX = 1.0*RDX(1) * (DLOC1-DLOC2) + 1.0*RDX(2) * (DLOC1-DLOC3) ! upwind scheme
   DHDX = 0.5*RDX(1) * (DLOC5-DLOC2) + 0.5*RDX(2) * (DLOC4-DLOC3) ! centered scheme
!     *** @D/@Y ***
!      DHDY = 1.0*RDY(1) * (DLOC1-DLOC2) + 1.0*RDY(2) * (DLOC1-DLOC3) ! upwind scheme
   DHDY = 0.5*RDY(1) * (DLOC5-DLOC2) + 0.5*RDY(2) * (DLOC4-DLOC3) ! centered scheme

   IF ( ICUR .EQ. 1 .AND. IQCM.EQ.0 ) THEN !           *** current is on ***

!     *** @Ux/@X ***
!         DUXDX = 1.0*RDX(1) * (UXLOC1 - UXLOC2) +
!     &           1.0*RDX(2) * (UXLOC1 - UXLOC3)
      DUXDX = 0.5*RDX(1) * (UXLOC5 - UXLOC2) + &
         0.5*RDX(2) * (UXLOC4 - UXLOC3)
!     *** @Ux/@Y ***
!         DUXDY = 1.0*RDY(1) * (UXLOC1 - UXLOC2) +
!     &           1.0*RDY(2) * (UXLOC1 - UXLOC3)
      DUXDY = 0.5*RDY(1) * (UXLOC5 - UXLOC2) + &
         0.5*RDY(2) * (UXLOC4 - UXLOC3)
!     *** @Uy/@X ***
!         DUYDX = 1.0*RDX(1) * (UYLOC1 - UYLOC2) +
!     &           1.0*RDX(2) * (UYLOC1 - UYLOC3)
      DUYDX = 0.5*RDX(1) * (UYLOC5 - UYLOC2) + &
         0.5*RDX(2) * (UYLOC4 - UYLOC3)
!     *** @Uy/@Y ***
!         DUYDY = 1.0*RDY(1) * (UYLOC1 - UYLOC2) +
!     &           1.0*RDY(2) * (UYLOC1 - UYLOC3)
      DUYDY = 0.5*RDY(1) * (UYLOC5 - UYLOC2) + &
         0.5*RDY(2) * (UYLOC4 - UYLOC3)

      CAST3 = UXLOC1 * DHDX
      CAST4 = UYLOC1 * DHDY

   ELSE !           *** current is off ***

      DUXDX = 0.
      DUXDY = 0.
      DUYDX = 0.
      DUYDY = 0.
      CAST3 = 0.
      CAST4 = 0.

   ENDIF

!      *** test output ***

   IF (TESTFL .AND. ITEST .GE. 100 ) THEN
      IF (ICUR .EQ. 1) THEN
         WRITE(PRINTF, "(10X, 'UX:',3(1X,F8.3),/, 10X, 'UY:',3(1X,F8.3))") UXLOC1,UXLOC2,UXLOC3,UYLOC1,UYLOC2,UYLOC3
      ENDIF
      WRITE(PRINTF, "(10X, 'RDX etc.:',4(1X,E12.4))") RDX(1),RDX(2),RDY(1),RDY(2)
      WRITE(PRINTF, "(10x, 'DHDX,DHDY:',2(1X,E12.4))") DHDX,  DHDY
   ENDIF

!      *** coefficients for CAS -> function of IX and IY only ***

   IF ( NSTATC.EQ.0 .OR. .NOT.DYNDEP) THEN
      !       *** stationary calculation ***
      CAST2 = 0.
   ELSE
      !       nonstationary depth, CAST2 is @D/@t
      CAST2 = ( DLOC1 - DEP1(KCG1) ) * RDTIM
   ENDIF

!     The refraction stencil also needs the bins next to the sweep. If
!     this covers the full circle, fill each direction once. Otherwise
!     split the wrapped range into two contiguous parts.
   IDFIRST = WINDOW%IDDLOW - 1
   IDLAST = WINDOW%IDDTOP + 1
   IF (IDLAST-IDFIRST+1.GE.MDC) THEN
      IDFIRST = 1
      IDLAST = MDC
   ELSE IF (IDFIRST.LT.1) THEN
      IDFIRST = IDFIRST + MDC
      IDLAST = IDLAST + MDC
   END IF

   USE_KWAVE_CACHE = prop_cache_valid .AND. ALLOCATED(prop_kwave)
   USE_SINH_CACHE = ALLOCATED(prop_sinh2kd) .AND. DLOC1.GT.DEPMIN
   REFR_COEF = 0.
   HOIST_DIR = IGRADK.EQ.0 .AND. IDIFFR.EQ.0 .AND. MDC.LE.72
   FAST_GRADK = IGRADK.EQ.1 .AND. IDIFFR.EQ.0 .AND. MDC.LE.72 .AND. MSC.LE.64

   IF (HOIST_DIR .OR. FAST_GRADK) THEN
      ID1 = IDFIRST
      ID2 = MIN(IDLAST, MDC)
      IF (HOIST_DIR) THEN
         !$OMP SIMD
         DO ID = ID1, ID2
            DIR_REFR(ID) = ESIN(ID)*DHDX - ECOS(ID)*DHDY
         END DO
         IF (IDLAST.GT.MDC) THEN
            !$OMP SIMD
            DO ID = 1, IDLAST - MDC
               DIR_REFR(ID) = ESIN(ID)*DHDX - ECOS(ID)*DHDY
            END DO
         END IF
      END IF
      IF (ICUR.EQ.1) THEN
!        The three terms of the current in Ctheta are added one by one to
!        the refraction term, in the order of the loop below, so that the
!        result is the same to the last bit.
         DUX_DY_SUM = DUXDY + DUYDX
         DUX_M_DUY  = DUXDX - DUYDY
         !$OMP SIMD
         DO ID = ID1, ID2
            DIR_CUR_S(ID) = COSCOS(ID)*DUXDX + SINCOS(ID)*DUX_DY_SUM + SINSIN(ID)*DUYDY
            DIR_CUR_A(ID) = SINCOS(ID)*DUX_M_DUY
            DIR_CUR_B(ID) = SINSIN(ID)*DUYDX
            DIR_CUR_C(ID) = COSCOS(ID)*DUXDY
         END DO
         IF (IDLAST.GT.MDC) THEN
            !$OMP SIMD
            DO ID = 1, IDLAST - MDC
               DIR_CUR_S(ID) = COSCOS(ID)*DUXDX + SINCOS(ID)*DUX_DY_SUM + SINSIN(ID)*DUYDY
               DIR_CUR_A(ID) = SINCOS(ID)*DUX_M_DUY
               DIR_CUR_B(ID) = SINSIN(ID)*DUYDX
               DIR_CUR_C(ID) = COSCOS(ID)*DUXDY
            END DO
         END IF
      END IF
   END IF

   IF (FAST_GRADK .AND. MSC.LE.64) THEN
!     Vectorize the per-frequency celerity gradient and sinh(2kd) divisions
!     across IS = 1..MSC, reading neighbouring wavenumbers directly from the
!     propagation cache when valid so SWAPAR need not copy KWAVE(:,2:5).
      RDX1_H = 0.5 * RDX(1)
      RDX2_H = 0.5 * RDX(2)
      RDY1_H = 0.5 * RDY(1)
      RDY2_H = 0.5 * RDY(2)
      IF (USE_KWAVE_CACHE) THEN
         IF (USE_SINH_CACHE) THEN
            IF (avx2_enabled) THEN
               CALL sprosd_fast_avx2(MDC, MSC, MCGRD, IDFIRST, IDLAST, KCG1, KCG2, KCG3, KCG4, KCG5, &
                  .TRUE., (ICUR.EQ.1), (ICUR.EQ.1 .OR. (NSTATC.NE.0 .AND. DYNDEP)), .TRUE., &
                  DLOC1, RDX1_H, RDX2_H, RDY1_H, RDY2_H, CAST2, CAST2 + CAST3 + CAST4, &
                  SPCSIG, prop_kwave, CGO(1,1), prop_sinh2kd(1,KCG1), ECOS, ESIN, &
                  DIR_REFR, DIR_CUR_S, DIR_CUR_A, DIR_CUR_B, DIR_CUR_C, CAS(1,1,1), CAD(1,1,1))
            ELSE
               CALL sprosd_fast_sse2(MDC, MSC, MCGRD, IDFIRST, IDLAST, KCG1, KCG2, KCG3, KCG4, KCG5, &
                  .TRUE., (ICUR.EQ.1), (ICUR.EQ.1 .OR. (NSTATC.NE.0 .AND. DYNDEP)), .TRUE., &
                  DLOC1, RDX1_H, RDX2_H, RDY1_H, RDY2_H, CAST2, CAST2 + CAST3 + CAST4, &
                  SPCSIG, prop_kwave, CGO(1,1), prop_sinh2kd(1,KCG1), ECOS, ESIN, &
                  DIR_REFR, DIR_CUR_S, DIR_CUR_A, DIR_CUR_B, DIR_CUR_C, CAS(1,1,1), CAD(1,1,1))
            END IF
         ELSE
            IF (avx2_enabled) THEN
               CALL sprosd_fast_avx2(MDC, MSC, MCGRD, IDFIRST, IDLAST, KCG1, KCG2, KCG3, KCG4, KCG5, &
                  .TRUE., (ICUR.EQ.1), (ICUR.EQ.1 .OR. (NSTATC.NE.0 .AND. DYNDEP)), .FALSE., &
                  DLOC1, RDX1_H, RDX2_H, RDY1_H, RDY2_H, CAST2, CAST2 + CAST3 + CAST4, &
                  SPCSIG, prop_kwave, CGO(1,1), SPCSIG, ECOS, ESIN, &
                  DIR_REFR, DIR_CUR_S, DIR_CUR_A, DIR_CUR_B, DIR_CUR_C, CAS(1,1,1), CAD(1,1,1))
            ELSE
               CALL sprosd_fast_sse2(MDC, MSC, MCGRD, IDFIRST, IDLAST, KCG1, KCG2, KCG3, KCG4, KCG5, &
                  .TRUE., (ICUR.EQ.1), (ICUR.EQ.1 .OR. (NSTATC.NE.0 .AND. DYNDEP)), .FALSE., &
                  DLOC1, RDX1_H, RDX2_H, RDY1_H, RDY2_H, CAST2, CAST2 + CAST3 + CAST4, &
                  SPCSIG, prop_kwave, CGO(1,1), SPCSIG, ECOS, ESIN, &
                  DIR_REFR, DIR_CUR_S, DIR_CUR_A, DIR_CUR_B, DIR_CUR_C, CAS(1,1,1), CAD(1,1,1))
            END IF
         END IF
      ELSE
         IF (USE_SINH_CACHE) THEN
            IF (avx2_enabled) THEN
               CALL sprosd_fast_avx2(MDC, MSC, MICMAX, IDFIRST, IDLAST, 1, 2, 3, 4, 5, &
                  .TRUE., (ICUR.EQ.1), (ICUR.EQ.1 .OR. (NSTATC.NE.0 .AND. DYNDEP)), .TRUE., &
                  DLOC1, RDX1_H, RDX2_H, RDY1_H, RDY2_H, CAST2, CAST2 + CAST3 + CAST4, &
                  SPCSIG, KWAVE, CGO(1,1), prop_sinh2kd(1,KCG1), ECOS, ESIN, &
                  DIR_REFR, DIR_CUR_S, DIR_CUR_A, DIR_CUR_B, DIR_CUR_C, CAS(1,1,1), CAD(1,1,1))
            ELSE
               CALL sprosd_fast_sse2(MDC, MSC, MICMAX, IDFIRST, IDLAST, 1, 2, 3, 4, 5, &
                  .TRUE., (ICUR.EQ.1), (ICUR.EQ.1 .OR. (NSTATC.NE.0 .AND. DYNDEP)), .TRUE., &
                  DLOC1, RDX1_H, RDX2_H, RDY1_H, RDY2_H, CAST2, CAST2 + CAST3 + CAST4, &
                  SPCSIG, KWAVE, CGO(1,1), prop_sinh2kd(1,KCG1), ECOS, ESIN, &
                  DIR_REFR, DIR_CUR_S, DIR_CUR_A, DIR_CUR_B, DIR_CUR_C, CAS(1,1,1), CAD(1,1,1))
            END IF
         ELSE
            IF (avx2_enabled) THEN
               CALL sprosd_fast_avx2(MDC, MSC, MICMAX, IDFIRST, IDLAST, 1, 2, 3, 4, 5, &
                  .TRUE., (ICUR.EQ.1), (ICUR.EQ.1 .OR. (NSTATC.NE.0 .AND. DYNDEP)), .FALSE., &
                  DLOC1, RDX1_H, RDX2_H, RDY1_H, RDY2_H, CAST2, CAST2 + CAST3 + CAST4, &
                  SPCSIG, KWAVE, CGO(1,1), SPCSIG, ECOS, ESIN, &
                  DIR_REFR, DIR_CUR_S, DIR_CUR_A, DIR_CUR_B, DIR_CUR_C, CAS(1,1,1), CAD(1,1,1))
            ELSE
               CALL sprosd_fast_sse2(MDC, MSC, MICMAX, IDFIRST, IDLAST, 1, 2, 3, 4, 5, &
                  .TRUE., (ICUR.EQ.1), (ICUR.EQ.1 .OR. (NSTATC.NE.0 .AND. DYNDEP)), .FALSE., &
                  DLOC1, RDX1_H, RDX2_H, RDY1_H, RDY2_H, CAST2, CAST2 + CAST3 + CAST4, &
                  SPCSIG, KWAVE, CGO(1,1), SPCSIG, ECOS, ESIN, &
                  DIR_REFR, DIR_CUR_S, DIR_CUR_A, DIR_CUR_B, DIR_CUR_C, CAS(1,1,1), CAD(1,1,1))
            END IF
         END IF
      END IF
   ELSE IF (HOIST_DIR .AND. MSC.LE.64) THEN
      IF (USE_SINH_CACHE) THEN
         IF (avx2_enabled) THEN
            CALL sprosd_fast_avx2(MDC, MSC, MICMAX, IDFIRST, IDLAST, 1, 1, 1, 1, 1, &
               .FALSE., (ICUR.EQ.1), .TRUE., .TRUE., &
               DLOC1, 0., 0., 0., 0., CAST2, CAST2 + CAST3 + CAST4, &
               SPCSIG, KWAVE, CGO(1,1), prop_sinh2kd(1,KCG1), ECOS, ESIN, &
               DIR_REFR, DIR_CUR_S, DIR_CUR_A, DIR_CUR_B, DIR_CUR_C, CAS(1,1,1), CAD(1,1,1))
         ELSE
            CALL sprosd_fast_sse2(MDC, MSC, MICMAX, IDFIRST, IDLAST, 1, 1, 1, 1, 1, &
               .FALSE., (ICUR.EQ.1), .TRUE., .TRUE., &
               DLOC1, 0., 0., 0., 0., CAST2, CAST2 + CAST3 + CAST4, &
               SPCSIG, KWAVE, CGO(1,1), prop_sinh2kd(1,KCG1), ECOS, ESIN, &
               DIR_REFR, DIR_CUR_S, DIR_CUR_A, DIR_CUR_B, DIR_CUR_C, CAS(1,1,1), CAD(1,1,1))
         END IF
      ELSE
         IF (avx2_enabled) THEN
            CALL sprosd_fast_avx2(MDC, MSC, MICMAX, IDFIRST, IDLAST, 1, 1, 1, 1, 1, &
               .FALSE., (ICUR.EQ.1), .TRUE., .FALSE., &
               DLOC1, 0., 0., 0., 0., CAST2, CAST2 + CAST3 + CAST4, &
               SPCSIG, KWAVE, CGO(1,1), SPCSIG, ECOS, ESIN, &
               DIR_REFR, DIR_CUR_S, DIR_CUR_A, DIR_CUR_B, DIR_CUR_C, CAS(1,1,1), CAD(1,1,1))
         ELSE
            CALL sprosd_fast_sse2(MDC, MSC, MICMAX, IDFIRST, IDLAST, 1, 1, 1, 1, 1, &
               .FALSE., (ICUR.EQ.1), .TRUE., .FALSE., &
               DLOC1, 0., 0., 0., 0., CAST2, CAST2 + CAST3 + CAST4, &
               SPCSIG, KWAVE, CGO(1,1), SPCSIG, ECOS, ESIN, &
               DIR_REFR, DIR_CUR_S, DIR_CUR_A, DIR_CUR_B, DIR_CUR_C, CAS(1,1,1), CAD(1,1,1))
         END IF
      END IF
   ELSE
      DO IS = 1, MSC

         IF (IGRADK.EQ.0 .OR. ICUR.EQ.1 .OR. (NSTATC.NE.0 .AND. DYNDEP)) THEN
            IF (USE_SINH_CACHE) THEN
               VLSINH = prop_sinh2kd(IS, KCG1)
            ELSE
               KD1 = KWAVE(IS,1) * DLOC1
               IF (KD1.GT.30.) KD1 = 30.
               VLSINH = SINH (2.* KD1)
            END IF
            REFR_COEF = SPCSIG(IS) / VLSINH
            CAST1 = KWAVE(IS,1) * REFR_COEF
         ELSE
!        With a celerity gradient and fixed depth, neither refraction nor
!        frequency shift uses the depth derivative of the dispersion relation.
            CAST1 = 0.
         END IF
         CAST5 = CGO(IS,1) * KWAVE(IS,1)

         IF (HOIST_DIR) THEN
            ID1 = IDFIRST
            ID2 = MIN(IDLAST, MDC)
            IF (ICUR.EQ.0) THEN
               CAS_VAL = CAST1 * CAST2
               !$OMP SIMD
               DO ID = ID1, ID2
                  CAD(ID,IS,1) = REFR_COEF * DIR_REFR(ID)
                  CAS(ID,IS,1) = CAS_VAL
               END DO
               IF (IDLAST.GT.MDC) THEN
                  !$OMP SIMD
                  DO ID = 1, IDLAST - MDC
                     CAD(ID,IS,1) = REFR_COEF * DIR_REFR(ID)
                     CAS(ID,IS,1) = CAS_VAL
                  END DO
               END IF
            ELSE
               CAS_BASE = CAST1 * (CAST2 + CAST3 + CAST4)
               !$OMP SIMD
               DO ID = ID1, ID2
                  CAS(ID,IS,1) = CAS_BASE - CAST5 * DIR_CUR_S(ID)
                  CAD(ID,IS,1) = REFR_COEF * DIR_REFR(ID) + DIR_CUR_A(ID) + DIR_CUR_B(ID) - DIR_CUR_C(ID)
               END DO
               IF (IDLAST.GT.MDC) THEN
                  !$OMP SIMD
                  DO ID = 1, IDLAST - MDC
                     CAS(ID,IS,1) = CAS_BASE - CAST5 * DIR_CUR_S(ID)
                     CAD(ID,IS,1) = REFR_COEF * DIR_REFR(ID) + DIR_CUR_A(ID) + DIR_CUR_B(ID) - DIR_CUR_C(ID)
                  END DO
               END IF
            END IF
            CYCLE
         END IF

         IF (IGRADK.EQ.0) THEN
            REFR_DX = DHDX
            REFR_DY = DHDY
         ELSE
            IF (USE_KWAVE_CACHE) THEN
               KLOC1 = prop_kwave(IS, KCG1)
               KLOC2 = prop_kwave(IS, KCG2)
               KLOC3 = prop_kwave(IS, KCG3)
               KLOC4 = prop_kwave(IS, KCG4)
               KLOC5 = prop_kwave(IS, KCG5)
            ELSE
               KLOC1=KWAVE(IS,1)
               KLOC2=KWAVE(IS,2)
               KLOC3=KWAVE(IS,3)
               KLOC4=KWAVE(IS,4)
               KLOC5=KWAVE(IS,5)
            END IF
            CGLOC1 = CGO(IS,1)
            CLOC1=SPCSIG(IS)/KLOC1
            CLOC2=SPCSIG(IS)/KLOC2
            CLOC3=SPCSIG(IS)/KLOC3
            CLOC4=SPCSIG(IS)/KLOC4
            CLOC5=SPCSIG(IS)/KLOC5
!        Centered derivatives of the phase velocity (Young, 1999, p. 45).
            DCDX = 0.5*RDX(1) * (CLOC5-CLOC2) + 0.5*RDX(2) * (CLOC4-CLOC3)
            DCDY = 0.5*RDY(1) * (CLOC5-CLOC2) + 0.5*RDY(2) * (CLOC4-CLOC3)
            REFR_COEF = CGLOC1/CLOC1
            REFR_DX = DCDX
            REFR_DY = DCDY
         END IF

         IF (ICUR.EQ.0 .AND. IDIFFR.EQ.0) THEN
            ID1 = IDFIRST
            ID2 = MIN(IDLAST,MDC)
            CAD(ID1:ID2,IS,1) = REFR_COEF*(ESIN(ID1:ID2)*REFR_DX-ECOS(ID1:ID2)*REFR_DY)
            CAS(ID1:ID2,IS,1) = CAST1*CAST2
            IF (IDLAST.GT.MDC) THEN
               ID2 = IDLAST-MDC
               CAD(1:ID2,IS,1) = REFR_COEF*(ESIN(1:ID2)*REFR_DX-ECOS(1:ID2)*REFR_DY)
               CAS(1:ID2,IS,1) = CAST1*CAST2
            END IF
            CYCLE
         END IF
         IF (ICUR.EQ.0 .AND. IDIFFR.EQ.1) THEN
            BLOCK
               REAL :: A_SIN, A_COS, CAS_VAL
               A_SIN   = diffr%param(KCG1)*(REFR_COEF*REFR_DX) - diffr%dpardx(KCG1)*CGO(IS,1)
               A_COS   = diffr%param(KCG1)*(REFR_COEF*REFR_DY) - diffr%dpardy(KCG1)*CGO(IS,1)
               CAS_VAL = CAST1*CAST2
               ID1 = IDFIRST
               ID2 = MIN(IDLAST,MDC)
               !$OMP SIMD
               DO ID = ID1, ID2
                  CAD(ID,IS,1) = ESIN(ID)*A_SIN - ECOS(ID)*A_COS
                  CAS(ID,IS,1) = CAS_VAL
               END DO
               IF (IDLAST.GT.MDC) THEN
                  ID2 = IDLAST-MDC
                  !$OMP SIMD
                  DO ID = 1, ID2
                     CAD(ID,IS,1) = ESIN(ID)*A_SIN - ECOS(ID)*A_COS
                     CAS(ID,IS,1) = CAS_VAL
                  END DO
               END IF
            END BLOCK
            CYCLE
         END IF
!     With a current and no diffraction: the same values as the loop
!     below, over the same directions in contiguous pieces, so that the
!     compiler can vectorize them.
         IF (ICUR.EQ.1 .AND. IDIFFR.EQ.0) THEN
            BLOCK
               INTEGER :: ID_S, NSEG_C, ISEG_C, CLO(2), CHI(2)
               REAL :: CAD_TMP_C
               NSEG_C = 1
               CLO(1) = IDFIRST
               CHI(1) = MIN(IDLAST, MDC)
               IF (IDLAST.GT.MDC) THEN
                  NSEG_C = 2
                  CLO(2) = 1
                  CHI(2) = IDLAST - MDC
               END IF
               DO ISEG_C = 1, NSEG_C
                  !$OMP SIMD PRIVATE(CAD_TMP_C)
                  DO ID_S = CLO(ISEG_C), CHI(ISEG_C)
                     CAD_TMP_C = REFR_COEF*(ESIN(ID_S)*REFR_DX-ECOS(ID_S)*REFR_DY)
                     CAS(ID_S,IS,1) = CAST1*(CAST2+CAST3+CAST4) - &
                        CAST5* &
                        (COSCOS(ID_S)*DUXDX + &
                        SINCOS(ID_S)*(DUXDY+DUYDX) + &
                        SINSIN(ID_S)*DUYDY)
                     CAD(ID_S,IS,1) = CAD_TMP_C + &
                        SINCOS(ID_S)*(DUXDX-DUYDY) + &
                        SINSIN(ID_S)*DUYDX - &
                        COSCOS(ID_S)*DUXDY
                  END DO
               END DO
            END BLOCK
            CYCLE
         END IF

!       loop over spectral directions

         DO IDDUM = WINDOW%IDDLOW-1, WINDOW%IDDTOP+1 !            40.61 40.03
            ID = MOD ( IDDUM - 1 + MDC , MDC ) + 1

!          *** computation of CAS and CAD ***

            CAD_TMP = REFR_COEF*(ESIN(ID)*REFR_DX-ECOS(ID)*REFR_DY)

!         Intuitively, one may expect that variable currents could be included via @C/@x. However, this is not the case.
!         C is determined from sigma and k (and the latter is determined from sigma).
!         Thus, if dealing with a fixed sigma value, as in SWAN,
!            having non-uniform currents does not result in non-uniform k or C...i.e., @C/@x=0 in deep water.

            IF (ICUR .EQ. 0) THEN
               CAS(ID,IS,1)=CAST1*CAST2
               CAD(ID,IS,1)=CAD_TMP

!            --- adapt the velocity in case of diffraction                40.21
               IF (IDIFFR.EQ.1) THEN
                  CAD(ID,IS,1) = diffr%param(KCG1)*CAD(ID,IS,1) &
                     - diffr%dpardx(KCG1)*CGO(IS,1)*ESIN(ID) &
                     + diffr%dpardy(KCG1)*CGO(IS,1)*ECOS(ID)
               ENDIF

            ELSE
               IF (IDIFFR.EQ.0) THEN
                  CAS(ID,IS,1) = CAST1*(CAST2+CAST3+CAST4) - &
                     CAST5* &
                     (COSCOS(ID)*DUXDX + &
                     SINCOS(ID)*(DUXDY+DUYDX) + &
                     SINSIN(ID)*DUYDY)

                  CAD(ID,IS,1) = CAD_TMP + &
                     SINCOS(ID)*(DUXDX-DUYDY) + &
                     SINSIN(ID)*DUYDX - &
                     COSCOS(ID)*DUXDY ! add currents, Christof
               ELSE IF (IDIFFR.EQ.1) THEN
                  CAS(ID,IS,1) = CAST1*(CAST2+CAST3+CAST4) - &
                     diffr%param(KCG1)*CAST5* &
                     (COSCOS(ID)*DUXDX + &
                     SINCOS(ID)*(DUXDY+DUYDX) + &
                     SINSIN(ID)*DUYDY)

                  CAD(ID,IS,1) = diffr%param(KCG1)*CAD_TMP - &
                     diffr%dpardx(KCG1)*CGO(IS,1)*ESIN(ID) + &
                     diffr%dpardy(KCG1)*CGO(IS,1)*ECOS(ID) + &
                     SINCOS(ID)*(DUXDX-DUYDY) + &
                     SINSIN(ID)*DUYDX - &
                     COSCOS(ID)*DUXDY
               ENDIF
            ENDIF

         ENDDO
      ENDDO
   END IF

!     *** for most cases CAS and CAD will be activated. Therefore ***
!     *** for IREFR is set 0 (no refraction) or ITFRE = 0 (no     ***
!     *** frequency shift) we have put the IF statement outside   ***
!     *** the internal loop above                                 ***

   IF (ITFRE .EQ. 0) THEN
      DO IS = 1, MSC
         DO ID = 1, MDC
            CAS(ID,IS,1) = 0.0
         ENDDO
      ENDDO
   ENDIF

   IF (IREFR .EQ. 0) THEN
      DO IS = 1, MSC
         DO ID = 1, MDC
            CAD(ID,IS,1) = 0.0
         ENDDO
      ENDDO
   ENDIF

!     --- limit Ctheta in some frequency range if requested

   IF ( INT(PNUMS(PNUMS_LCTON)).EQ.1 ) THEN
      FRLIM = PI2*PNUMS(PNUMS_LCTFRQ)
      PP    =     PNUMS(PNUMS_LCTPP)
      DO IS = 1, MSC
         FAC = MIN(1.,(SPCSIG(IS)/FRLIM)**PP)
         DO ID = 1, MDC
            CAD(ID,IS,1) = FAC*CAD(ID,IS,1)
         ENDDO
      ENDDO
   ENDIF

!     --- limit Csigma using Courant number

   IF ( INT(PNUMS(PNUMS_LCSON)).EQ.1 ) THEN

      ALPHA = PNUMS(PNUMS_LCSAL)

      DO IS = 1, MSC

         IF ( LSRFB .AND. ntf.GT.0 .AND. .NOT.sflog ) THEN
            FAC2 = ALPHA * 2. * PI * dfiem
         ELSE
            FAC2 = ALPHA * FRINTF * SPCSIG(IS)
         ENDIF

         DO IDDUM = WINDOW%IDDLOW-1, WINDOW%IDDTOP+1
            ID = MOD ( IDDUM - 1 + MDC , MDC ) + 1

            FAC = FAC2 * ( ABS((RDX(1)+RDX(2))*CAX(ID,IS,1)) + &
               ABS((RDY(1)+RDY(2))*CAY(ID,IS,1)) )

            IF ( ABS(CAS(ID,IS,1)) > FAC ) THEN
               CAS(ID,IS,1) = CAS(ID,IS,1) * FAC / ABS(CAS(ID,IS,1))
            ENDIF

         ENDDO

      ENDDO

   ENDIF

!     --- limit Ctheta using Courant number

   IF ( INT(PNUMS(PNUMS_LCTCON)) == 1 ) THEN

      ALPHA = PNUMS(PNUMS_LCTAL)

      FAC2 = ALPHA * DDIR

      DO IS = 1, MSC

         DO IDDUM = WINDOW%IDDLOW-1, WINDOW%IDDTOP+1
            ID = MOD ( IDDUM - 1 + MDC , MDC ) + 1

            FAC = FAC2 * ( ABS((RDX(1)+RDX(2))*CAX(ID,IS,1)) + &
               ABS((RDY(1)+RDY(2))*CAY(ID,IS,1)) )

            IF ( ABS(CAD(ID,IS,1)) > FAC ) THEN
               CAD(ID,IS,1) = CAD(ID,IS,1) * FAC / ABS(CAD(ID,IS,1))
            ENDIF

         ENDDO

      ENDDO

   ENDIF

!     *** test output ***

   IF (TESTFL .AND. ITEST.GE.140) THEN
      IF (DYNDEP .OR. ICUR.GT.0) THEN
         WRITE(PRINTF, *) ' IS ID1 ID2        values of CAS'
         DO IS = 1, MSC
            ID1 = WINDOW%IDDLOW-1
            ID2 = WINDOW%IDDTOP+1
            WRITE(PRINTF, "(3I4, 2X, 600E12.4)") IS, ID1, ID2, &
               (CAS(MOD(IDDUM-1+MDC,MDC)+1, IS, 1), IDDUM=ID1,ID2)
         ENDDO
      ENDIF
      WRITE(PRINTF, *) ' IS ID1 ID2        values of CAD'
      DO IS = 1, MSC
         ID1 = WINDOW%IDDLOW-1
         ID2 = WINDOW%IDDTOP+1
         WRITE(PRINTF,"(3I4, 2X, 600E12.4)") IS, ID1, ID2, &
            (CAD(MOD(IDDUM-1+MDC,MDC)+1, IS, 1), IDDUM=ID1,ID2)
      ENDDO
   ENDIF

!     end of the subroutine SPROSD
   RETURN

end subroutine SPROSD
!****************************************************************

SUBROUTINE DSPHER (CAD, CAX, CAY, ANYBIN, YCGRID, ECOS, ESIN, st_ix1, st_iy1, &
   WINDOW, CGO, UX2, UY2, st_kc1, TAN_LAT_R)

!****************************************************************

   USE swan_service_interfaces, ONLY: STRACE
   USE swan_coordinate_offset
   USE swan_stencil, ONLY: MICMAX
   USE swan_computational_grid
   USE swan_spectral_grid
   USE swan_math_constants
   USE swan_spherical_geometry
   USE swan_diagnostics_level
   USE swan_physics_selection, ONLY: ICUR, IDIFFR, PDIFFR, IDIFFR

   IMPLICIT NONE(TYPE, EXTERNAL)

!  Stencil context passed explicitly by SWOMPU.

!   --|-----------------------------------------------------------|--
!     | Delft University of Technology                            |
!     | Faculty of Civil Engineering and Geosciences              |
!     | Environmental Fluid Mechanics Section                     |
!     | P.O. Box 5048, 2600 GA  Delft, The Netherlands            |
!     |                                                           |
!     | Programmers: The SWAN team                                |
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
!  0. Authors
!
!     33.09: Nico Booij
!     40.41: Marcel Zijlema
!
!  1. Updates
!
!     33.09, Aug. 99: new subroutine
!     40.41, Aug. 04: CG replaced by CAX*COS(D)+CAY*SIN(D)
!     40.41, Oct. 04: common blocks replaced by modules, include files removed
!
!  2. Purpose
!
!     computes the propagation velocities of energy in Theta-
!     space, i.e., CAD, due to use of spherical coordinates
!
!  3. Method
!
!     References:
!     W. E. Rogers, J. M. Kaihatu, H. A. H. Petit, N. Booij and L. H. Holthuijsen,
!     "Multiple-scale Propagation in a Third-Generation Wind Wave Model"
!     in preparation
!
!             Cg Cos(theta) Tan(latitude)
!     CAD = - ---------------------------
!                    Rearth
!
!     The group velocity CG in the direction of the wave propagation
!     in case with a current is equal to:
!
!                     1      K(IS,IC)DEP(IX,IY)        S
!     CG(ID,IS,IC)= ( - + -----------------------) --------- +
!                     2  sinh 2K(IS,IC)DEP(IX,IY)  |k(IS,IC)|
!
!                     + (UX2(IX,IY)cos(D) + UY2(IX,IY)sin(D))
!
!     which is equivalent with CAX*cos(D) + CAY*sin(D)
!
!
!  4. Argument variables
!
!     i  ST_IX1       x-index of the grid point being computed
!     i  ST_IY1       y-index of the grid point being computed
!
!        one and more dimensional arrays:
!        ---------------------------------
!
!     i  ANYBIN 2D    if True the spectral component (ID,IS) is to be
!                     computed

   INTEGER, INTENT(IN) :: st_ix1, st_iy1
   LOGICAL  ANYBIN(MDC,MSC)

!     o  CAD    3D    Wave transport velocity in D-direction, function of
!                     (ID,IS,IC)
!     i  CAX    3D    propagation velocity in X-direction (CGO+UX)
!     i  CAY    3D    propagation velocity in Y-direction (CGO+UY)
!     i  YCGRID 2D    Y-coordinate (latitude) for each geographic grid point
!     i  ECOS   1D    Represent the values of Cos(Theta) of each spectral
!                     direction
!     i  ESIN   1D    Represent the values of Sin(Theta) of each spectral
!                     direction
!
!     Changed ICMAX to MICMAX, since MICMAX doesn't vary over gridpoint   40.22
   REAL  :: CAD(MDC,MSC,MICMAX)
   REAL  :: CAX(MDC,MSC,MICMAX)
   REAL  :: CAY(MDC,MSC,MICMAX)
   REAL  :: YCGRID(MXC,MYC)
   REAL  :: ECOS(MDC)
   REAL  :: ESIN(MDC)
   TYPE(spectral_window_t), INTENT(IN), OPTIONAL :: WINDOW
   REAL, INTENT(IN), OPTIONAL :: CGO(MSC,MICMAX), UX2(MCGRD), UY2(MCGRD)
   REAL, INTENT(IN), OPTIONAL :: TAN_LAT_R(MXC,MYC)
   INTEGER, INTENT(IN), OPTIONAL :: st_kc1

!  4. Local variables
!
!        IX, IY       grid indices
!        ID, IS       spectral indices

   INTEGER :: IS    ,ID     ,IX    ,IY
   INTEGER :: NSEG  ,ISEG   ,SEG_LO(2), SEG_HI(2)

!        TANLAT       tan of latitude
!        CTTMP        temp. value used to compute contribution to Ctheta

   REAL     TANLAT, CTTMP, TANR, CG1, UX1, UY1

!     5. SUBROUTINES CALLING
!
!        ACTION
!
!     6. SUBROUTINES USED
!
!        ---
!
!     7. ERROR MESSAGES
!
!        ---
!
!     8. REMARKS
!
!     9. STRUCTURE
!
!        ------------------------------------------------------------
!        Calculate tan of latitude (TANLAT)
!        Then For every spectral direction do
!                 calculate Cspher
!                 For every spectral frequency do
!                     add Cspher to value of CAD
!        ------------------------------------------------------------
!
!     10. SOURCE
!
!************************************************************************

   INTEGER, SAVE :: IENT=0
   IF (LTRACE) CALL STRACE (IENT,'DSPHER')

!     *** TANLAT is Tan of Latitude

   IX     = st_ix1
   IY     = st_iy1
   IF (PRESENT(TAN_LAT_R)) THEN
      TANR = TAN_LAT_R(IX,IY)
   ELSE
      TANLAT = TAN(DEGRAD*(YCGRID(IX,IY)+YOFFS))
      TANR   = TANLAT / REARTH
   END IF

   IF (PRESENT(WINDOW) .AND. PRESENT(CGO) .AND. IDIFFR.EQ.0 .AND. &
      (ICUR.EQ.0 .OR. (PRESENT(UX2) .AND. PRESENT(UY2) .AND. PRESENT(st_kc1)))) THEN
      IF (WINDOW%ISSTOP.LE.0) RETURN
      IF (WINDOW%IDDTOP - WINDOW%IDDLOW + 3 .GE. MDC) THEN
         NSEG = 1
         SEG_LO(1) = 1
         SEG_HI(1) = MDC
      ELSE
         CALL prop_direction_segments(WINDOW%IDDLOW - 1, WINDOW%IDDTOP + 1, NSEG, SEG_LO, SEG_HI)
      END IF
      IF (ICUR.EQ.0) THEN
         DO IS = 1, WINDOW%ISSTOP
            CG1 = CGO(IS,1)
            DO ISEG = 1, NSEG
               !$OMP SIMD PRIVATE(CTTMP)
               DO ID = SEG_LO(ISEG), SEG_HI(ISEG)
                  CTTMP = ECOS(ID) * TANR
                  CAD(ID,IS,1) = CAD(ID,IS,1) - CG1 * CTTMP
               END DO
            END DO
         END DO
      ELSE
         UX1 = UX2(st_kc1)
         UY1 = UY2(st_kc1)
         DO IS = 1, WINDOW%ISSTOP
            CG1 = CGO(IS,1)
            DO ISEG = 1, NSEG
               !$OMP SIMD
               DO ID = SEG_LO(ISEG), SEG_HI(ISEG)
                  CAD(ID,IS,1) = CAD(ID,IS,1) - &
                     (CG1 + UX1*ECOS(ID) + UY1*ESIN(ID)) * (ECOS(ID) * TANR)
               END DO
            END DO
         END DO
      END IF
      RETURN
   END IF

   DO IS = 1, MSC
      !$OMP SIMD PRIVATE(CTTMP)
      DO ID = 1, MDC
         CTTMP = ECOS(ID) * TANR
         CAD(ID,IS,1) = CAD(ID,IS,1) - &
            (CAX(ID,IS,1)*ECOS(ID) + CAY(ID,IS,1)*ESIN(ID)) * CTTMP
      ENDDO
   ENDDO

!     end of the subroutine DSPHER
   RETURN
end subroutine DSPHER

!****************************************************************

SUBROUTINE STRSXY (         WINDOW  ,CAX     , &
   CAY     ,AC2     ,AC1     ,IMATRA  ,IMATDA  , &
   RDX     ,RDY     , &
   OBREDF  ,TRAC0   ,TRAC1   ,st_kc   ,st_cos, TESTFL, STORE_TRAN, &
   CGO     ,ECOS    ,ESIN    ,UX2     ,UY2     ,HAS_OBS ,USE_CACHE, DIFFR)

!****************************************************************

   USE m_propcache, ONLY: prop_cgo
   USE swan_service_interfaces, ONLY: STRACE
   USE swan_run_mode
   USE swan_stencil, ONLY: MICMAX
   USE swan_physics_selection
   USE swan_numerics
   USE swan_computational_grid
   USE swan_spectral_grid
   USE swan_spherical_geometry
   USE swan_diagnostics_level
   USE swan_io_units

   LOGICAL, INTENT(IN) :: TESTFL
   REAL, INTENT(IN) :: st_cos(MICMAX)
   INTEGER, INTENT(IN) :: st_kc(MICMAX)
   TYPE(diffraction_state_t), INTENT(IN), OPTIONAL :: DIFFR

!  TESTFL says whether the grid point is a test point.

!  Stencil addresses and latitude factors passed explicitly by ACTION.

!   --|-----------------------------------------------------------|--
!     | Delft University of Technology                            |
!     | Faculty of Civil Engineering and Geosciences              |
!     | Environmental Fluid Mechanics Section                     |
!     | P.O. Box 5048, 2600 GA  Delft, The Netherlands            |
!     |                                                           |
!     | Programmers: The SWAN team                                |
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
!     0. AUTHORS
!
!        30.72: IJsbrand Haagsma
!        33.08: W. Erick Rogers (a few changes related to the S&L scheme)
!        33.09: Nico Booij (changes related to spherical coordinates)
!        40.08: Erick Rogers
!        40.41: Marcel Zijlema
!        40.85: Marcel Zijlema
!
!     1. UPDATE
!
!        30.72, Oct. 97: changed floating point comparison to avoid equality
!                        comparisons
!        new subroutine replacing STRSX and STRSY
!        time derivative is included here
!        33.08, July 98: STRSXY must use the rolled back AC when S&L is used
!                        elsewhere in the domain.
!        33.09, June 99: commons swcomm2 and swcomm3 introduced, argument list
!                        modified; introduction of spherical coordinates
!        40.08, Mar. 03: Removed artifact from code
!        40.41, Oct. 04: common blocks replaced by modules, include files removed
!        40.85, Aug. 08: store xy-propagation for output purposes
!
!     2. PURPOSE
!
!        computation of space derivative of action transport
!
!     3. METHOD
!
!        Compute the derivative in x-direction:
!        The nearby points are indicated with the index IC (see
!        FUNCTION ICODE(_,_) ):
!        Central grid point     : IC = 1, grid index KCGRD(1)
!        Point in X-direction   : IC = 2, grid index KCGRD(2)
!        Point in Y-direction   : IC = 3, grid index KCGRD(3)
!
!        @[CAX AC2]
!        --------- =
!            @x
!
!      RDX(1) *
!      [CAX(ID,IS,1).AC2(ID,IS,KCGRD(1)) - CAX(ID,IS,2).AC2(ID,IS,KCGRD(2))]
!   +  RDX(2) *
!      [CAX(ID,IS,1).AC2(ID,IS,KCGRD(1)) - CAX(ID,IS,3).AC2(ID,IS,KCGRD(3))]
!
!        @[CAY AC2]
!        --------- =
!            @y
!
!      RDY(1) *
!      [CAY(ID,IS,1).AC2(ID,IS,KCGRD(1)) - CAY(ID,IS,2).AC2(ID,IS,KCGRD(2))]
!   +  RDY(2) *
!      [CAY(ID,IS,1).AC2(ID,IS,KCGRD(1)) - CAY(ID,IS,3).AC2(ID,IS,KCGRD(3))]
!
!        in diagonal matrix: 1/DT + (RDX(1)+RDX(2)) * CAX(ID,IS,1)
!                                 + (RDY(1)+RDY(2)) * CAY(ID,IS,1)
!        in r.h.s.: AC2/DT + RDX(1) * CAX(ID,IS,2).AC2(ID,IS,KCGRD(2))
!                          + RDX(2) * CAX(ID,IS,3).AC2(ID,IS,KCGRD(3))
!                          + RDY(1) * CAY(ID,IS,2).AC2(ID,IS,KCGRD(2))
!                          + RDY(2) * CAY(ID,IS,3).AC2(ID,IS,KCGRD(3))
!
!     4. PARAMETERLIST
!
!        KCGRD   int, i     Point index for grid points in comp molecule  30.40
!                           array of length ICMAX
!        MDC     int, i     Maximum counter of directional distribution
!        MSC     int, i     Maximum counter of relative frequency
!        MCGRD   int, i     Maximum counter of gridpoints in space        30.40
!        ICMAX   int, i     Maximum counter for the points of the molecule
!        ISSTOP  int, i     highest spectral frequency counter in the sweep
!        IDCMIN  int, i     minimum value of direction counter in this sweep
!        IDCMAX  int, i     maximum value of direction counter in this sweep
!        CAX     rea, i     3D array    propagation velocity in x
!        CAY     rea, i     3D array    propagation velocity in y
!        AC2     rea, i     array  spectral action density, function of
!                           x, y, theta, sigma
!        IMATDA  rea, i/o   array  Coefficients of diagonal of matrix
!        IMATRA  rea, i/o   array  Coefficients of right hand side of matrix
!        OBREDF  rea, i     action reduction factors, function of freq and
!                           direction
!        RDX,RDY 1D   i     array  containing spatial derivative coeff
!        NUMOBS  int, i     number of obstacles in comp grid
!
!     5. SUBROUTINES CALLING
!
!        ACTION
!
!     6. SUBROUTINES USED
!
!        ---
!
!     7. ERROR MESSAGES
!
!        ---
!
!     8. REMARKS
!
!     9. STRUCTURE
!
!   ------------------------------------------------------------
!   For every spectral bin do
!       If bin is in present sweep
!       Then If LOBST
!            Then For IC = 2 to ICMAX do
!                     multiply contribution from upwave point
!                     with reduction factor
!            ---------------------------------------------------
!            Compute the derivative in x-direction
!            Compute the derivative in y-direction
!            If computation is nonstationary
!            Then compute the derivative in t-direction
!            ---------------------------------------------------
!            Store the terms in arrays IMATRA and IMATDA
!   ------------------------------------------------------------

   TYPE(spectral_window_t), INTENT(IN) :: WINDOW
   INTEGER  IC, IND2, IND3, IS, ID, IDDUM

   REAL     ACOLD, FXY1, FXY2, TCF1, TCF2

   REAL  :: AC1(MDC,MSC,MCGRD) ,AC2(MDC,MSC,MCGRD)
!     Changed ICMAX to MICMAX, since MICMAX doesn't vary over gridpoint   40.22
   REAL  :: CAX(MDC,MSC,MICMAX) ,CAY(MDC,MSC,MICMAX)
   REAL  :: IMATRA(MDC,MSC)    ,IMATDA(MDC,MSC)            , &
      RDX(MICMAX)        ,RDY(MICMAX)                , &
      TRSCF(3)            , &
      OBREDF(MDC,MSC,2)
   REAL  :: TRAC0(MDC,MSC,MTRNP)
   REAL  :: TRAC1(MDC,MSC,MTRNP)

   INTEGER, SAVE :: IENT = 0
   LOGICAL, INTENT(IN), OPTIONAL :: STORE_TRAN, HAS_OBS, USE_CACHE
   REAL, INTENT(IN), OPTIONAL :: CGO(MSC,MICMAX), ECOS(MDC), ESIN(MDC), UX2(MCGRD), UY2(MCGRD)
   LOGICAL :: KEEP_TRAN, POINT_OBS, READ_CACHE
!     RDTIM_S : 1/DT in single precision. The time term is added in the
!               precision of the matrix, so the loops run on four bins at a
!               time instead of two; only the last bit of a coefficient moves.
   REAL :: RDTIM_S
!     WX_OK   : the fast loops can be used: no diffraction, at most 256
!               directions, and the group velocities and directions of the
!               stencil (and the current, if any) are passed
!     WX1, WX2, WX3: without a current, the direction weights of the centre
!               point and the two upwave points (R*cos + Y*sin), the same at
!               every frequency, so they are formed once per visit. The fast
!               loops and the general loop use them in the same expression,
!               so a point that keeps its budget gets the same bits as one
!               that does not. With a current the velocity C*cos + U is
!               formed first, as SPROXY and SWPSEL do: a bin whose velocity
!               is exactly zero (blocking) then adds exactly zero, where
!               rounding the wave and current terms apart could leave a
!               small negative diagonal.
!     U12_1 ... V2_3: the current at the three points of the stencil
   LOGICAL :: WX_OK
   REAL :: WX1(72), WX2(72), WX3(72)
   REAL :: U12_1, U1_2, U2_3, V12_1, V1_2, V2_3
   REAL :: R1, R2, Y1, Y2, Y1_2, Y2_3, R12, Y12, INV_C1, C1, C2, C3
   INTEGER :: IND1
   IF (LTRACE) CALL STRACE (IENT,'STRSXY')
   RDTIM_S = REAL(RDTIM)
   KEEP_TRAN = .TRUE.
   IF (PRESENT(STORE_TRAN)) KEEP_TRAN = STORE_TRAN
   POINT_OBS = NUMOBS.GT.0
   IF (PRESENT(HAS_OBS)) POINT_OBS = HAS_OBS
   READ_CACHE = .FALSE.
   IF (PRESENT(USE_CACHE)) READ_CACHE = USE_CACHE

!     The current at the stencil is set only when there is one; zero it
!     first so that the compiler can see it is never read unset.
   U12_1 = 0.
   U1_2  = 0.
   U2_3  = 0.
   V12_1 = 0.
   V1_2  = 0.
   V2_3  = 0.
   WX_OK = (IDIFFR.EQ.0 .OR. (IDIFFR.EQ.1 .AND. ICUR.EQ.0 .AND. PRESENT(DIFFR))) .AND. &
      MDC.LE.72 .AND. PRESENT(CGO) .AND. PRESENT(ECOS) .AND. PRESENT(ESIN)
   IF (WX_OK .AND. ICUR.NE.0) WX_OK = PRESENT(UX2) .AND. PRESENT(UY2)
   IF (WX_OK) THEN
      IND1 = st_kc(1)
      IND2 = st_kc(2)
      IND3 = st_kc(3)
      R1 = RDX(1)
      R2 = RDX(2)
      Y1 = RDY(1)
      Y2 = RDY(2)
      R12 = R1 + R2
      Y12 = Y1 + Y2
      IF (KSPHER.GT.0) THEN
         INV_C1 = 1. / st_cos(1)
         Y1_2 = Y1 * MERGE(1., st_cos(2)*INV_C1, IND2.LE.1)
         Y2_3 = Y2 * MERGE(1., st_cos(3)*INV_C1, IND3.LE.1)
      ELSE
         Y1_2 = Y1
         Y2_3 = Y2
      END IF
      IF (ICUR.EQ.0) THEN
         IF (TESTFL .AND. ITEST.GE.80) THEN
            !$OMP SIMD
            DO ID = 1, MDC
               WX1(ID) = R12 * ECOS(ID) + Y12 * ESIN(ID)
               WX2(ID) = R1 * ECOS(ID) + Y1_2 * ESIN(ID)
               WX3(ID) = R2 * ECOS(ID) + Y2_3 * ESIN(ID)
            END DO
         END IF
      ELSE
         U12_1 = MERGE(0., UX2(IND1), IND1.LE.1)
         U1_2  = MERGE(0., UX2(IND2), IND2.LE.1)
         U2_3  = MERGE(0., UX2(IND3), IND3.LE.1)
         V12_1 = MERGE(0., UY2(IND1), IND1.LE.1)
         V1_2  = MERGE(0., UY2(IND2), IND2.LE.1)
         V2_3  = MERGE(0., UY2(IND3), IND3.LE.1)
      END IF
   END IF

   IF (WX_OK .AND. .NOT.(TESTFL .AND. ITEST.GE.80)) THEN
      BLOCK
         INTEGER :: NSEG, ISEG, SEG_LO(2), SEG_HI(2)
!        Reuse cached contiguous direction segments when all frequencies share
!        the same sweep sector, and form WX1..WX3 only on the active bins.
         IF (WINDOW%same_range) THEN
            NSEG = WINDOW%nseg
            SEG_LO = WINDOW%seg_first
            SEG_HI = WINDOW%seg_last
         ELSE
            CALL prop_direction_segments(WINDOW%IDDLOW, WINDOW%IDDTOP, NSEG, SEG_LO, SEG_HI)
         END IF
         IF (ICUR.EQ.0) THEN
            BLOCK
               REAL :: DP1, DP2, DP3
               IF (IDIFFR.EQ.1 .AND. PDIFFR(3).NE.0.) THEN
                  DP1 = MERGE(0., DIFFR%param(IND1), IND1.LE.1)
                  DP2 = MERGE(0., DIFFR%param(IND2), IND2.LE.1)
                  DP3 = MERGE(0., DIFFR%param(IND3), IND3.LE.1)
               ELSE
                  DP1 = 1.
                  DP2 = 1.
                  DP3 = 1.
               END IF
               DO ISEG = 1, NSEG
                  !$OMP SIMD
                  DO ID = SEG_LO(ISEG), SEG_HI(ISEG)
                     WX1(ID) = (R12 * ECOS(ID) + Y12 * ESIN(ID)) * DP1
                     WX2(ID) = (R1 * ECOS(ID) + Y1_2 * ESIN(ID)) * DP2
                     WX3(ID) = (R2 * ECOS(ID) + Y2_3 * ESIN(ID)) * DP3
                  END DO
               END DO
            END BLOCK
         END IF
         IF (ICUR.EQ.0 .AND. .NOT.POINT_OBS) THEN
            IF (NSTATC.EQ.1 .AND. .NOT.KEEP_TRAN) THEN
               IF (ITERMX.EQ.1) THEN
                  DO IS = 1, WINDOW%ISSTOP
                     IF (READ_CACHE) THEN
                        C1 = MERGE(0., prop_cgo(IS,IND1), IND1.LE.1)
                        C2 = MERGE(0., prop_cgo(IS,IND2), IND2.LE.1)
                        C3 = MERGE(0., prop_cgo(IS,IND3), IND3.LE.1)
                     ELSE
                        C1 = MERGE(0., CGO(IS,1), IND1.LE.1)
                        C2 = MERGE(0., CGO(IS,2), IND2.LE.1)
                        C3 = MERGE(0., CGO(IS,3), IND3.LE.1)
                     END IF
                     DO ISEG = 1, NSEG
                        !$OMP SIMD PRIVATE(FXY1, FXY2)
                        DO ID = SEG_LO(ISEG), SEG_HI(ISEG)
                           FXY1 = C1*WX1(ID)
                           FXY2 = (C2*WX2(ID)) * AC2(ID,IS,IND2) + &
                              (C3*WX3(ID)) * AC2(ID,IS,IND3)
                           IMATRA(ID,IS) = (IMATRA(ID,IS) + FXY2) + AC2(ID,IS,IND1)*RDTIM_S
                           IMATDA(ID,IS) = (IMATDA(ID,IS) + FXY1) + RDTIM_S
                        END DO
                     END DO
                  END DO
               ELSE
                  DO IS = 1, WINDOW%ISSTOP
                     IF (READ_CACHE) THEN
                        C1 = MERGE(0., prop_cgo(IS,IND1), IND1.LE.1)
                        C2 = MERGE(0., prop_cgo(IS,IND2), IND2.LE.1)
                        C3 = MERGE(0., prop_cgo(IS,IND3), IND3.LE.1)
                     ELSE
                        C1 = MERGE(0., CGO(IS,1), IND1.LE.1)
                        C2 = MERGE(0., CGO(IS,2), IND2.LE.1)
                        C3 = MERGE(0., CGO(IS,3), IND3.LE.1)
                     END IF
                     DO ISEG = 1, NSEG
                        !$OMP SIMD PRIVATE(FXY1, FXY2)
                        DO ID = SEG_LO(ISEG), SEG_HI(ISEG)
                           FXY1 = C1*WX1(ID)
                           FXY2 = (C2*WX2(ID)) * AC2(ID,IS,IND2) + &
                              (C3*WX3(ID)) * AC2(ID,IS,IND3)
                           IMATRA(ID,IS) = (IMATRA(ID,IS) + FXY2) + AC1(ID,IS,IND1)*RDTIM_S
                           IMATDA(ID,IS) = (IMATDA(ID,IS) + FXY1) + RDTIM_S
                        END DO
                     END DO
                  END DO
               END IF
               RETURN
            ELSE IF (NSTATC.EQ.0 .AND. .NOT.KEEP_TRAN) THEN
               DO IS = 1, WINDOW%ISSTOP
                  IF (READ_CACHE) THEN
                     C1 = MERGE(0., prop_cgo(IS,IND1), IND1.LE.1)
                     C2 = MERGE(0., prop_cgo(IS,IND2), IND2.LE.1)
                     C3 = MERGE(0., prop_cgo(IS,IND3), IND3.LE.1)
                  ELSE
                     C1 = MERGE(0., CGO(IS,1), IND1.LE.1)
                     C2 = MERGE(0., CGO(IS,2), IND2.LE.1)
                     C3 = MERGE(0., CGO(IS,3), IND3.LE.1)
                  END IF
                  DO ISEG = 1, NSEG
                     !$OMP SIMD PRIVATE(FXY1, FXY2)
                     DO ID = SEG_LO(ISEG), SEG_HI(ISEG)
                        FXY1 = C1*WX1(ID)
                        FXY2 = (C2*WX2(ID)) * AC2(ID,IS,IND2) + &
                           (C3*WX3(ID)) * AC2(ID,IS,IND3)
                        IMATRA(ID,IS) = IMATRA(ID,IS) + FXY2
                        IMATDA(ID,IS) = IMATDA(ID,IS) + FXY1
                     END DO
                  END DO
               END DO
               RETURN
            END IF
         ELSE IF (ICUR.EQ.0 .AND. POINT_OBS) THEN
            IF (NSTATC.EQ.1 .AND. .NOT.KEEP_TRAN) THEN
               IF (ITERMX.EQ.1) THEN
                  DO IS = 1, WINDOW%ISSTOP
                     IF (READ_CACHE) THEN
                        C1 = MERGE(0., prop_cgo(IS,IND1), IND1.LE.1)
                        C2 = MERGE(0., prop_cgo(IS,IND2), IND2.LE.1)
                        C3 = MERGE(0., prop_cgo(IS,IND3), IND3.LE.1)
                     ELSE
                        C1 = MERGE(0., CGO(IS,1), IND1.LE.1)
                        C2 = MERGE(0., CGO(IS,2), IND2.LE.1)
                        C3 = MERGE(0., CGO(IS,3), IND3.LE.1)
                     END IF
                     DO ISEG = 1, NSEG
                        !$OMP SIMD PRIVATE(FXY1, FXY2, TCF1, TCF2)
                        DO ID = SEG_LO(ISEG), SEG_HI(ISEG)
                           TCF1 = OBREDF(ID,IS,1)
                           TCF2 = OBREDF(ID,IS,2)
                           FXY1 = C1*WX1(ID)
                           FXY2 = (C2*WX2(ID)) * TCF1 * AC2(ID,IS,IND2) + &
                              (C3*WX3(ID)) * TCF2 * AC2(ID,IS,IND3)
                           IMATRA(ID,IS) = (IMATRA(ID,IS) + FXY2) + AC2(ID,IS,IND1)*RDTIM_S
                           IMATDA(ID,IS) = (IMATDA(ID,IS) + FXY1) + RDTIM_S
                        END DO
                     END DO
                  END DO
               ELSE
                  DO IS = 1, WINDOW%ISSTOP
                     IF (READ_CACHE) THEN
                        C1 = MERGE(0., prop_cgo(IS,IND1), IND1.LE.1)
                        C2 = MERGE(0., prop_cgo(IS,IND2), IND2.LE.1)
                        C3 = MERGE(0., prop_cgo(IS,IND3), IND3.LE.1)
                     ELSE
                        C1 = MERGE(0., CGO(IS,1), IND1.LE.1)
                        C2 = MERGE(0., CGO(IS,2), IND2.LE.1)
                        C3 = MERGE(0., CGO(IS,3), IND3.LE.1)
                     END IF
                     DO ISEG = 1, NSEG
                        !$OMP SIMD PRIVATE(FXY1, FXY2, TCF1, TCF2)
                        DO ID = SEG_LO(ISEG), SEG_HI(ISEG)
                           TCF1 = OBREDF(ID,IS,1)
                           TCF2 = OBREDF(ID,IS,2)
                           FXY1 = C1*WX1(ID)
                           FXY2 = (C2*WX2(ID)) * TCF1 * AC2(ID,IS,IND2) + &
                              (C3*WX3(ID)) * TCF2 * AC2(ID,IS,IND3)
                           IMATRA(ID,IS) = (IMATRA(ID,IS) + FXY2) + AC1(ID,IS,IND1)*RDTIM_S
                           IMATDA(ID,IS) = (IMATDA(ID,IS) + FXY1) + RDTIM_S
                        END DO
                     END DO
                  END DO
               END IF
               RETURN
            ELSE IF (NSTATC.EQ.0 .AND. .NOT.KEEP_TRAN) THEN
               DO IS = 1, WINDOW%ISSTOP
                  IF (READ_CACHE) THEN
                     C1 = MERGE(0., prop_cgo(IS,IND1), IND1.LE.1)
                     C2 = MERGE(0., prop_cgo(IS,IND2), IND2.LE.1)
                     C3 = MERGE(0., prop_cgo(IS,IND3), IND3.LE.1)
                  ELSE
                     C1 = MERGE(0., CGO(IS,1), IND1.LE.1)
                     C2 = MERGE(0., CGO(IS,2), IND2.LE.1)
                     C3 = MERGE(0., CGO(IS,3), IND3.LE.1)
                  END IF
                  DO ISEG = 1, NSEG
                     !$OMP SIMD PRIVATE(FXY1, FXY2, TCF1, TCF2)
                     DO ID = SEG_LO(ISEG), SEG_HI(ISEG)
                        TCF1 = OBREDF(ID,IS,1)
                        TCF2 = OBREDF(ID,IS,2)
                        FXY1 = C1*WX1(ID)
                        FXY2 = (C2*WX2(ID)) * TCF1 * AC2(ID,IS,IND2) + &
                           (C3*WX3(ID)) * TCF2 * AC2(ID,IS,IND3)
                        IMATRA(ID,IS) = IMATRA(ID,IS) + FXY2
                        IMATDA(ID,IS) = IMATDA(ID,IS) + FXY1
                     END DO
                  END DO
               END DO
               RETURN
            END IF
         ELSE
            IF (.NOT.POINT_OBS) THEN
               IF (NSTATC.EQ.1 .AND. .NOT.KEEP_TRAN) THEN
                  DO IS = 1, WINDOW%ISSTOP
                     IF (WINDOW%IDCMIN(IS).GT.WINDOW%IDCMAX(IS)) CYCLE
                     CALL prop_direction_segments(WINDOW%IDCMIN(IS), WINDOW%IDCMAX(IS), NSEG, SEG_LO, SEG_HI)
                     IF (READ_CACHE) THEN
                        C1 = MERGE(0., prop_cgo(IS,IND1), IND1.LE.1)
                        C2 = MERGE(0., prop_cgo(IS,IND2), IND2.LE.1)
                        C3 = MERGE(0., prop_cgo(IS,IND3), IND3.LE.1)
                     ELSE
                        C1 = MERGE(0., CGO(IS,1), IND1.LE.1)
                        C2 = MERGE(0., CGO(IS,2), IND2.LE.1)
                        C3 = MERGE(0., CGO(IS,3), IND3.LE.1)
                     END IF
                     IF (ITERMX.EQ.1) THEN
                        DO ISEG = 1, NSEG
                           !$OMP SIMD PRIVATE(FXY1, FXY2)
                           DO ID = SEG_LO(ISEG), SEG_HI(ISEG)
                              FXY1 = R12 * (C1*ECOS(ID) + U12_1) + &
                                 Y12 * (C1*ESIN(ID) + V12_1)
                              FXY2 = R1 * (C2*ECOS(ID) + U1_2) * AC2(ID,IS,IND2) + &
                                 R2 * (C3*ECOS(ID) + U2_3) * AC2(ID,IS,IND3) + &
                                 Y1_2 * (C2*ESIN(ID) + V1_2) * AC2(ID,IS,IND2) + &
                                 Y2_3 * (C3*ESIN(ID) + V2_3) * AC2(ID,IS,IND3)
                              IMATRA(ID,IS) = (IMATRA(ID,IS) + FXY2) + AC2(ID,IS,IND1)*RDTIM_S
                              IMATDA(ID,IS) = (IMATDA(ID,IS) + FXY1) + RDTIM_S
                           END DO
                        END DO
                     ELSE
                        DO ISEG = 1, NSEG
                           !$OMP SIMD PRIVATE(FXY1, FXY2)
                           DO ID = SEG_LO(ISEG), SEG_HI(ISEG)
                              FXY1 = R12 * (C1*ECOS(ID) + U12_1) + &
                                 Y12 * (C1*ESIN(ID) + V12_1)
                              FXY2 = R1 * (C2*ECOS(ID) + U1_2) * AC2(ID,IS,IND2) + &
                                 R2 * (C3*ECOS(ID) + U2_3) * AC2(ID,IS,IND3) + &
                                 Y1_2 * (C2*ESIN(ID) + V1_2) * AC2(ID,IS,IND2) + &
                                 Y2_3 * (C3*ESIN(ID) + V2_3) * AC2(ID,IS,IND3)
                              IMATRA(ID,IS) = (IMATRA(ID,IS) + FXY2) + AC1(ID,IS,IND1)*RDTIM_S
                              IMATDA(ID,IS) = (IMATDA(ID,IS) + FXY1) + RDTIM_S
                           END DO
                        END DO
                     END IF
                  END DO
                  RETURN
               ELSE IF (NSTATC.EQ.0 .AND. .NOT.KEEP_TRAN) THEN
                  DO IS = 1, WINDOW%ISSTOP
                     IF (WINDOW%IDCMIN(IS).GT.WINDOW%IDCMAX(IS)) CYCLE
                     CALL prop_direction_segments(WINDOW%IDCMIN(IS), WINDOW%IDCMAX(IS), NSEG, SEG_LO, SEG_HI)
                     IF (READ_CACHE) THEN
                        C1 = MERGE(0., prop_cgo(IS,IND1), IND1.LE.1)
                        C2 = MERGE(0., prop_cgo(IS,IND2), IND2.LE.1)
                        C3 = MERGE(0., prop_cgo(IS,IND3), IND3.LE.1)
                     ELSE
                        C1 = MERGE(0., CGO(IS,1), IND1.LE.1)
                        C2 = MERGE(0., CGO(IS,2), IND2.LE.1)
                        C3 = MERGE(0., CGO(IS,3), IND3.LE.1)
                     END IF
                     DO ISEG = 1, NSEG
                        !$OMP SIMD PRIVATE(FXY1, FXY2)
                        DO ID = SEG_LO(ISEG), SEG_HI(ISEG)
                           FXY1 = R12 * (C1*ECOS(ID) + U12_1) + &
                              Y12 * (C1*ESIN(ID) + V12_1)
                           FXY2 = R1 * (C2*ECOS(ID) + U1_2) * AC2(ID,IS,IND2) + &
                              R2 * (C3*ECOS(ID) + U2_3) * AC2(ID,IS,IND3) + &
                              Y1_2 * (C2*ESIN(ID) + V1_2) * AC2(ID,IS,IND2) + &
                              Y2_3 * (C3*ESIN(ID) + V2_3) * AC2(ID,IS,IND3)
                           IMATRA(ID,IS) = IMATRA(ID,IS) + FXY2
                           IMATDA(ID,IS) = IMATDA(ID,IS) + FXY1
                        END DO
                     END DO
                  END DO
                  RETURN
               END IF
            ELSE
               IF (NSTATC.EQ.1 .AND. .NOT.KEEP_TRAN) THEN
                  DO IS = 1, WINDOW%ISSTOP
                     IF (WINDOW%IDCMIN(IS).GT.WINDOW%IDCMAX(IS)) CYCLE
                     CALL prop_direction_segments(WINDOW%IDCMIN(IS), WINDOW%IDCMAX(IS), NSEG, SEG_LO, SEG_HI)
                     IF (READ_CACHE) THEN
                        C1 = MERGE(0., prop_cgo(IS,IND1), IND1.LE.1)
                        C2 = MERGE(0., prop_cgo(IS,IND2), IND2.LE.1)
                        C3 = MERGE(0., prop_cgo(IS,IND3), IND3.LE.1)
                     ELSE
                        C1 = MERGE(0., CGO(IS,1), IND1.LE.1)
                        C2 = MERGE(0., CGO(IS,2), IND2.LE.1)
                        C3 = MERGE(0., CGO(IS,3), IND3.LE.1)
                     END IF
                     IF (ITERMX.EQ.1) THEN
                        DO ISEG = 1, NSEG
                           !$OMP SIMD PRIVATE(FXY1, FXY2, TCF1, TCF2)
                           DO ID = SEG_LO(ISEG), SEG_HI(ISEG)
                              TCF1 = OBREDF(ID,IS,1)
                              TCF2 = OBREDF(ID,IS,2)
                              FXY1 = R12 * (C1*ECOS(ID) + U12_1) + &
                                 Y12 * (C1*ESIN(ID) + V12_1)
                              FXY2 = R1 * (C2*ECOS(ID) + U1_2) * TCF1 * AC2(ID,IS,IND2) + &
                                 R2 * (C3*ECOS(ID) + U2_3) * TCF2 * AC2(ID,IS,IND3) + &
                                 Y1_2 * (C2*ESIN(ID) + V1_2) * TCF1 * AC2(ID,IS,IND2) + &
                                 Y2_3 * (C3*ESIN(ID) + V2_3) * TCF2 * AC2(ID,IS,IND3)
                              IMATRA(ID,IS) = (IMATRA(ID,IS) + FXY2) + AC2(ID,IS,IND1)*RDTIM_S
                              IMATDA(ID,IS) = (IMATDA(ID,IS) + FXY1) + RDTIM_S
                           END DO
                        END DO
                     ELSE
                        DO ISEG = 1, NSEG
                           !$OMP SIMD PRIVATE(FXY1, FXY2, TCF1, TCF2)
                           DO ID = SEG_LO(ISEG), SEG_HI(ISEG)
                              TCF1 = OBREDF(ID,IS,1)
                              TCF2 = OBREDF(ID,IS,2)
                              FXY1 = R12 * (C1*ECOS(ID) + U12_1) + &
                                 Y12 * (C1*ESIN(ID) + V12_1)
                              FXY2 = R1 * (C2*ECOS(ID) + U1_2) * TCF1 * AC2(ID,IS,IND2) + &
                                 R2 * (C3*ECOS(ID) + U2_3) * TCF2 * AC2(ID,IS,IND3) + &
                                 Y1_2 * (C2*ESIN(ID) + V1_2) * TCF1 * AC2(ID,IS,IND2) + &
                                 Y2_3 * (C3*ESIN(ID) + V2_3) * TCF2 * AC2(ID,IS,IND3)
                              IMATRA(ID,IS) = (IMATRA(ID,IS) + FXY2) + AC1(ID,IS,IND1)*RDTIM_S
                              IMATDA(ID,IS) = (IMATDA(ID,IS) + FXY1) + RDTIM_S
                           END DO
                        END DO
                     END IF
                  END DO
                  RETURN
               ELSE IF (NSTATC.EQ.0 .AND. .NOT.KEEP_TRAN) THEN
                  DO IS = 1, WINDOW%ISSTOP
                     IF (WINDOW%IDCMIN(IS).GT.WINDOW%IDCMAX(IS)) CYCLE
                     CALL prop_direction_segments(WINDOW%IDCMIN(IS), WINDOW%IDCMAX(IS), NSEG, SEG_LO, SEG_HI)
                     IF (READ_CACHE) THEN
                        C1 = MERGE(0., prop_cgo(IS,IND1), IND1.LE.1)
                        C2 = MERGE(0., prop_cgo(IS,IND2), IND2.LE.1)
                        C3 = MERGE(0., prop_cgo(IS,IND3), IND3.LE.1)
                     ELSE
                        C1 = MERGE(0., CGO(IS,1), IND1.LE.1)
                        C2 = MERGE(0., CGO(IS,2), IND2.LE.1)
                        C3 = MERGE(0., CGO(IS,3), IND3.LE.1)
                     END IF
                     DO ISEG = 1, NSEG
                        !$OMP SIMD PRIVATE(FXY1, FXY2, TCF1, TCF2)
                        DO ID = SEG_LO(ISEG), SEG_HI(ISEG)
                           TCF1 = OBREDF(ID,IS,1)
                           TCF2 = OBREDF(ID,IS,2)
                           FXY1 = R12 * (C1*ECOS(ID) + U12_1) + &
                              Y12 * (C1*ESIN(ID) + V12_1)
                           FXY2 = R1 * (C2*ECOS(ID) + U1_2) * TCF1 * AC2(ID,IS,IND2) + &
                              R2 * (C3*ECOS(ID) + U2_3) * TCF2 * AC2(ID,IS,IND3) + &
                              Y1_2 * (C2*ESIN(ID) + V1_2) * TCF1 * AC2(ID,IS,IND2) + &
                              Y2_3 * (C3*ESIN(ID) + V2_3) * TCF2 * AC2(ID,IS,IND3)
                           IMATRA(ID,IS) = IMATRA(ID,IS) + FXY2
                           IMATDA(ID,IS) = IMATDA(ID,IS) + FXY1
                        END DO
                     END DO
                  END DO
                  RETURN
               END IF
            END IF
         END IF
      END BLOCK
   END IF

   IF (TESTFL .AND. ITEST .GE. 120) THEN
      WRITE(PRINTF,*) ' Initial matrix coefficients at STRSXY : '
      WRITE(PRINTF,*) &
         'IS ID IDDUM     IMATDA    IMATRA'
      DO IS = 1, WINDOW%ISSTOP
         DO IDDUM = WINDOW%IDCMIN(IS), WINDOW%IDCMAX(IS)
            ID = IDDUM
            IF (ID.LT.1) ID = ID + MDC
            IF (ID.GT.MDC) ID = ID - MDC
            WRITE(PRINTF,"(3I3,2E12.4)") IS,IDDUM,ID, &
               IMATDA(ID,IS), IMATRA(ID,IS)
         ENDDO
      ENDDO
   END IF

   do IS = 1, WINDOW%ISSTOP
!       test output     ver 30.50

      IND2 = st_kc(2)
      IND3 = st_kc(3)
      IF (WX_OK) THEN
         IF (READ_CACHE) THEN
            C1 = MERGE(0., prop_cgo(IS,IND1), IND1.LE.1)
            C2 = MERGE(0., prop_cgo(IS,IND2), IND2.LE.1)
            C3 = MERGE(0., prop_cgo(IS,IND3), IND3.LE.1)
         ELSE
            C1 = MERGE(0., CGO(IS,1), IND1.LE.1)
            C2 = MERGE(0., CGO(IS,2), IND2.LE.1)
            C3 = MERGE(0., CGO(IS,3), IND3.LE.1)
         END IF
      END IF

      do IDDUM = WINDOW%IDCMIN(IS), WINDOW%IDCMAX(IS)
         ID = IDDUM
         IF (ID.LT.1) ID = ID + MDC
         IF (ID.GT.MDC) ID = ID - MDC
!         test output     ver 30.50

         IF (NUMOBS .GT. 0) THEN
            TCF1 = OBREDF(ID,IS,1)
            TCF2 = OBREDF(ID,IS,2)
            IF (TESTFL .AND. ITEST.GE.80) THEN
               WRITE(PRINTF,"(' STRSXY obst ',3(1X,I5),2(1X,E10.4))") st_kc(1),ID,IS,TCF1,TCF2
            ENDIF
         ELSE
            TCF1 = 1.
            TCF2 = 1.
         ENDIF

         FXY1 = 0.
         FXY2 = 0.

         IF (WX_OK .AND. ICUR.EQ.0) THEN
!           the expression of the fast loops above; a factor TCF of 1
!           leaves the bits as they are
            FXY1 = C1*WX1(ID)
            FXY2 = (C2*WX2(ID)) * TCF1 * AC2(ID,IS,IND2) + &
               (C3*WX3(ID)) * TCF2 * AC2(ID,IS,IND3)
         ELSE
            FXY1 =   (RDX(1)+RDX(2)) * CAX(ID,IS,1) &
               + (RDY(1)+RDY(2)) * CAY(ID,IS,1)

            IF (KSPHER.EQ.0) THEN

               FXY2 =  RDX(1) * CAX(ID,IS,2)* TCF1 * AC2(ID,IS,IND2) &
                  + RDX(2) * CAX(ID,IS,3)* TCF2 * AC2(ID,IS,IND3) &
                  + RDY(1) * CAY(ID,IS,2)* TCF1 * AC2(ID,IS,IND2) &
                  + RDY(2) * CAY(ID,IS,3)* TCF2 * AC2(ID,IS,IND3)
            ELSE
!           spherical coordinates                                         33.09

               TRSCF(2) = TCF1
               TRSCF(3) = TCF2
               DO IC = 2, 3
                  FXY2 = FXY2 + &
                     RDX(IC-1) * CAX(ID,IS,IC) * TRSCF(IC) * &
                     AC2(ID,IS,st_kc(IC)) &
                     + RDY(IC-1) * CAY(ID,IS,IC) * TRSCF(IC) * &
                     AC2(ID,IS,st_kc(IC)) * st_cos(IC) / st_cos(1)
               ENDDO
            ENDIF
         END IF

!         *** the term FXY2 is known, store in IMATRA ***
!         *** the term FXY1 is unknown, store in IMATDA ***
!
!         This business of doing rollback regardless of ITERMX was an artifact 40.08
!         and has been removed. Thus, the code reverts to its form in v40.01   40.08

         IF (NSTATC.EQ.1) THEN
            IF (ITERMX.EQ.1) THEN
               ACOLD = AC2(ID,IS,st_kc(1))
            ELSE
               ACOLD = AC1(ID,IS,st_kc(1))
            ENDIF
            IMATRA(ID,IS) = IMATRA(ID,IS) + FXY2 + ACOLD*RDTIM_S
            IMATDA(ID,IS) = IMATDA(ID,IS) + FXY1 + RDTIM_S
!           TRACx represent material derivative of action density
            IF (KEEP_TRAN) THEN
               TRAC0(ID,IS,1) = TRAC0(ID,IS,1) - FXY2 - ACOLD*RDTIM_S
               TRAC1(ID,IS,1) = TRAC1(ID,IS,1) + FXY1 + RDTIM_S
            END IF
         ELSE
            IMATRA(ID,IS) = IMATRA(ID,IS) + FXY2
            IMATDA(ID,IS) = IMATDA(ID,IS) + FXY1
            IF (KEEP_TRAN) THEN
               TRAC0(ID,IS,1) = TRAC0(ID,IS,1) - FXY2
               TRAC1(ID,IS,1) = TRAC1(ID,IS,1) + FXY1
            END IF
         ENDIF
!         --- Using an if statement like this--in conjunction with        40.08
!             inclusion of all directions in calculation, i.e. non-use    40.08
!             of IDCMIN, IDCMAX feature throughout code--would be a       40.08
!             "brute force" method of correcting problems with sweeping   40.08
!             and curvilinear scheme. I'm leaving it as-is for now,       40.08
!             since this would slow calculations. (Erick Rogers)          40.08
!          IF((FXY1.GE.0).AND.(FXY2.GE.0))THEN
!            IMATRA(ID,IS) = IMATRA(ID,IS) + FXY2
!            IMATDA(ID,IS) = IMATDA(ID,IS) + FXY1
!          ENDIF
!
!         *** test output ***

         IF ( ITEST .GE. 150 .AND. TESTFL ) THEN
            IF (NSTATC.EQ.1) THEN
               WRITE(PRINTF,"(' - ID FXY1 FXY2 ACOLD:', I4, 3(1X,E12.4))") ID, FXY1, FXY2, ACOLD
            ELSE
               WRITE(PRINTF,"(' - ID FXY1 FXY2:', I4, 2(1X,E12.4))") ID, FXY1, FXY2
            ENDIF
         ENDIF

      end do
   end do

   IF (TESTFL .AND. ITEST .GE. 100) THEN
      WRITE(PRINTF,*) '  matrix coefficients at STRSXY : '
      WRITE(PRINTF,*) &
         'IS ID IDDUM     IMATDA    IMATRA'
      DO IS = 1, WINDOW%ISSTOP
         DO IDDUM = WINDOW%IDCMIN(IS), WINDOW%IDCMAX(IS)
            ID = IDDUM
            IF (ID.LT.1) ID = ID + MDC
            IF (ID.GT.MDC) ID = ID - MDC
            WRITE(PRINTF,"(3I3,2E12.4)") IS,IDDUM,ID, &
               IMATDA(ID,IS), IMATRA(ID,IS)
         ENDDO
      ENDDO
   END IF
!     End of subroutine STRSXY
   RETURN
end subroutine STRSXY
!****************************************************************

SUBROUTINE SORDUP (         WINDOW  ,CAX     , &
   CAY     ,AC2     ,IMATRA  ,IMATDA  , &
   RDX     ,RDY     ,TRAC0   ,TRAC1   ,st_kc   ,st_cos, TESTFL, STORE_TRAN, CGO, ECOS, ESIN, USE_CACHE, &
   UX2, UY2, DIFFR)

!****************************************************************

   USE, INTRINSIC :: ISO_FORTRAN_ENV, ONLY: INT32
   USE m_propcache, ONLY: prop_cgo
   USE swan_service_interfaces, ONLY: MSGERR, STRACE
   USE swan_stencil, ONLY: MICMAX
   USE swan_physics_selection
   USE swan_numerics
   USE swan_computational_grid
   USE swan_spectral_grid
   USE swan_spherical_geometry
   USE swan_diagnostics_level
   USE swan_io_units

   IMPLICIT NONE(TYPE, EXTERNAL)

   LOGICAL, INTENT(IN) :: TESTFL
   LOGICAL, INTENT(IN), OPTIONAL :: STORE_TRAN, USE_CACHE
   TYPE(diffraction_state_t), INTENT(IN), OPTIONAL :: DIFFR
   REAL, INTENT(IN), OPTIONAL :: CGO(MSC,MICMAX), ECOS(MDC), ESIN(MDC)
   REAL, INTENT(IN), OPTIONAL :: UX2(MCGRD), UY2(MCGRD)
   REAL, INTENT(IN) :: st_cos(MICMAX)
   INTEGER, INTENT(IN) :: st_kc(MICMAX)

!  TESTFL says whether the grid point is a test point.

!  Stencil addresses and latitude factors passed explicitly by ACTION.

!   --|-----------------------------------------------------------|--
!     | Delft University of Technology                            |
!     | Faculty of Civil Engineering and Geosciences              |
!     | Environmental Fluid Mechanics Section                     |
!     | P.O. Box 5048, 2600 GA  Delft, The Netherlands            |
!     |                                                           |
!     | Programmers: The SWAN team                                |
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
!     0. AUTHORS
!
!        33.10: Nico Booij and Erick Rogers (changes related to the SORDUP scheme)
!        33.09: Nico Booij (changes related to spherical coordinates)
!        40.08: Erick Rogers
!        40.41: Marcel Zijlema
!        40.59: W. Erick Rogers
!        40.85: Marcel Zijlema
!        40.98: Marcel Zijlema
!
!     1. UPDATE
!
!        33.10, Jan. 2000: subroutine SORDUP created. It is a modified STRSXY.
!        40.08, Mar. 2003: Improve scheme to use dx,dy calculated over two grid
!                          spaces (instead of one) where appropriate. This involves
!                          the use of RDX(3),RDX(4),RDY(3),RDY(4). This may or may not
!                          be a noticeable improvement. (I have not seen an example of a
!                          case where the original SORDUP does poorly relative to BSBT,
!                          so this is a speculative improvement).
!                          Remove option for controllable 1st order diffusion ("XYMU",
!                          "THETAK", etc.)
!        40.41, Oct. 04: common blocks replaced by modules, include files removed
!        40.59, Aug. 07: stencil modification
!        40.85, Aug. 08: store xy-propagation for output purposes
!        40.98, Feb. 09: SORDUP scheme is made consistent
!
!     2. PURPOSE
!
!        Purpose is to compute the space derivative of action transport using
!        the SORDUP scheme.
!        This is for stationary runs only (no time derivative).
!        The scheme is 2nd order accurate.                                40.08
!        The scheme reduces to the "best" approximation of                40.08
!             d/dx which can be determined using Taylor Series for the    40.08
!             stencil (ix),(ix-1),(ix-2):                                 40.08
!                         3/2*mu*phi(ix)-2*mu*phi(ix-1)+1/2*mu*phi(ix-2)  40.08
!
!     3. METHOD
!
!     References:
!     W. E. Rogers, J. M. Kaihatu, H. A. H. Petit, N. Booij and L. H. Holthuijsen,
!     "Multiple-scale Propagation in a Third-Generation Wind Wave Model"
!     in preparation
!
!        Compute the derivative in x-direction:
!        The nearby points are indicated by KCGRD
!        KCGRD(1) :   IX  ,IY
!        KCGRD(2) :   IX-1,IY
!        KCGRD(3) :   IX  ,IY-1
!        KCGRD(6) :   IX-2,IY                                             40.59
!        KCGRD(7) :   IX  ,IY-2                                           40.59
!
!        The scheme is:
!
!        @[CAX AC2]
!        --------- =
!            @x
!
!        [1.5*CAX(ID,IS,1)*AC2(ID,IS,KCGRD(1))-2.0*CAX(ID,IS,2)*AC2(ID,IS,KCGRD(2))
!        +0.5*CAX(ID,IS,6)*AC2(ID,IS,KCGRD(6))]/DX
!
!        @[CAY AC2]
!        --------- =
!            @y
!
!        [1.5*CAY(ID,IS,1)*AC2(ID,IS,KCGRD(1))-2.0*CAY(ID,IS,3)*AC2(ID,IS,KCGRD(3))
!        +0.5*CAY(ID,IS,7)*AC2(ID,IS,KCGRD(7))]/DY
!
!        ADD TO DIAGONAL:
!        +1.5*CAX(ID,IS,1)/DX+1.5*CAY(ID,IS,1)/DY
!        ADD TO RHS:
!        +[2.0*CAX(ID,IS,2)*AC2(ID,IS,KCGRD(2)-0.5*CAX(ID,IS,6)*AC2(ID,IS,KCGRD(6)]/DX
!        +[2.0*CAY(ID,IS,3)*AC2(ID,IS,KCGRD(3)-0.5*CAY(ID,IS,7)*AC2(ID,IS,KCGRD(7)]/DY
!
!     4. PARAMETERLIST
!
!        KCGRD   int, i     Point index for grid points in comp molecule  30.40
!                           array of length ICMAX
!        MDC     int, i     Maximum counter of directional distribution
!        MSC     int, i     Maximum counter of relative frequency
!        MCGRD   int, i     Maximum counter of gridpoints in space        30.40
!        ICMAX   int, i     Maximum counter for the points of the molecule
!        ISSTOP  int, i     highest spectral frequency counter in the sweep
!        IDCMIN  int, i     minimum value of direction counter in this sweep
!        IDCMAX  int, i     maximum value of direction counter in this sweep
!        CAX     rea, i     3D array    propagation velocity in x
!        CAY     rea, i     3D array    propagation velocity in y
!        AC2     rea, i     array  spectral action density, function of
!                           x, y, theta, sigma
!        IMATDA  rea, i/o   array  Coefficients of diagonal of matrix
!        IMATRA  rea, i/o   array  Coefficients of right hand side of matrix
!        RDX,RDY 1D   i     array  containing spatial derivative coeff
!
!     5. SUBROUTINES CALLING
!
!        ACTION
!
!     6. SUBROUTINES USED
!
!        ---
!
!     7. ERROR MESSAGES
!
!        ---
!
!     8. REMARKS
!
!     9. STRUCTURE
!
!   ------------------------------------------------------------
!   For every spectral bin do
!       If bin is in present sweep
!            ---------------------------------------------------
!            Compute the derivative in x-direction
!            Compute the derivative in y-direction
!            If computation is nonstationary
!            Then compute the derivative in t-direction
!            ---------------------------------------------------
!            Store the terms in arrays IMATRA and IMATDA
!   ------------------------------------------------------------

   TYPE(spectral_window_t), INTENT(IN) :: WINDOW
   INTEGER  IS,ID,IDDUM &
      ,IND1,IND2,IND3,IND6,IND7

   REAL  :: FXY1 ,FXY2

   REAL  :: AC2(MDC,MSC,MCGRD)
!     Changed ICMAX to MICMAX, since MICMAX doesn't vary over gridpoint   40.22
   REAL  :: CAX(MDC,MSC,MICMAX) ,CAY(MDC,MSC,MICMAX)
   REAL  :: IMATRA(MDC,MSC)    ,IMATDA(MDC,MSC)            , &
      RDX(MICMAX)        ,RDY(MICMAX)                , &
      XMU(7)             ,YMU(7)
   REAL  :: TRAC0(MDC,MSC,MTRNP)
   REAL  :: TRAC1(MDC,MSC,MTRNP)

   INTEGER, SAVE :: IENT = 0
   INTEGER  IXY
   LOGICAL  XNUM, KEEP_TRAN, READ_CACHE
   INTEGER :: FIRST

   IF (LTRACE) CALL STRACE (IENT,'SORDUP')
   KEEP_TRAN = .TRUE.
   IF (PRESENT(STORE_TRAN)) KEEP_TRAN = STORE_TRAN
   READ_CACHE = .FALSE.
   IF (PRESENT(USE_CACHE)) READ_CACHE = USE_CACHE

   IF(NSTATC.EQ.1)THEN
      CALL MSGERR (3, 'SORDUP scheme is for stationary mode only.')
   END IF

   IND1 = st_kc(1)
   IND2 = st_kc(2)
   IND3 = st_kc(3)
   IND6 = st_kc(6)
   IND7 = st_kc(7)

!     SWPSEL puts a sector that crosses direction 1 at negative or zero
!     indices first. Take the two contiguous parts in that order so each
!     inner loop can work on several directions at once.
   IF (KSPHER.EQ.0 .AND. .NOT.(TESTFL .AND. ITEST.GE.100)) THEN
      IF ((IDIFFR.EQ.0 .OR. (IDIFFR.EQ.1 .AND. ICUR.EQ.0 .AND. PRESENT(DIFFR))) .AND. &
         MDC.LE.72 .AND. PRESENT(CGO) .AND. PRESENT(ECOS) .AND. PRESENT(ESIN) .AND. &
         (ICUR.EQ.0 .OR. (PRESENT(UX2) .AND. PRESENT(UY2)))) THEN
         BLOCK
            REAL :: EX1(72), EY2(72), E12(72)
            REAL :: C1, C2, C3, C6, C7, DP1, DP2, DP3, DP6, DP7
            REAL :: U12_1, U2_2, U6_6, U3_3, U7_7
            INTEGER :: NSEG, ISEG, SEG_LO(2), SEG_HI(2)
            INTEGER :: NSEG_IS, SEG_LO_IS(2), SEG_HI_IS(2), PREV_DLO, PREV_DHI, DLO_IS, DHI_IS
            LOGICAL :: USE_SAME_SEG
!           Reuse cached contiguous direction segments when all frequencies
!           share one sweep sector (same_range).
            IF (WINDOW%same_range) THEN
               NSEG = WINDOW%nseg
               SEG_LO = WINDOW%seg_first
               SEG_HI = WINDOW%seg_last
            ELSE
               CALL prop_direction_segments(WINDOW%IDDLOW, WINDOW%IDDTOP, NSEG, SEG_LO, SEG_HI)
            END IF
            DO ISEG = 1, NSEG
               !$OMP SIMD
               DO ID = SEG_LO(ISEG), SEG_HI(ISEG)
                  EX1(ID) = RDX(1)*ECOS(ID) + RDY(1)*ESIN(ID)
                  EY2(ID) = RDX(2)*ECOS(ID) + RDY(2)*ESIN(ID)
                  E12(ID) = 1.5 * (EX1(ID) + EY2(ID))
               END DO
            END DO
            IF (ICUR.EQ.0) THEN
               IF (IDIFFR.EQ.1 .AND. PDIFFR(3).NE.0.) THEN
                  DP1 = DIFFR%param(IND1)
                  DP2 = 2.0 * DIFFR%param(IND2)
                  DP3 = 2.0 * DIFFR%param(IND3)
                  DP6 = 0.5 * DIFFR%param(IND6)
                  DP7 = 0.5 * DIFFR%param(IND7)
               ELSE
                  DP1 = 1.0
                  DP2 = 2.0
                  DP3 = 2.0
                  DP6 = 0.5
                  DP7 = 0.5
               END IF
               IF (KEEP_TRAN) THEN
                  DO ISEG = 1, NSEG
                     DO IS = 1, WINDOW%ISSTOP
                        IF (READ_CACHE) THEN
                           C1 = DP1 * prop_cgo(IS,IND1)
                           C2 = DP2 * prop_cgo(IS,IND2)
                           C3 = DP3 * prop_cgo(IS,IND3)
                           C6 = DP6 * prop_cgo(IS,IND6)
                           C7 = DP7 * prop_cgo(IS,IND7)
                        ELSE
                           C1 = DP1 * CGO(IS,1)
                           C2 = DP2 * CGO(IS,2)
                           C3 = DP3 * CGO(IS,3)
                           C6 = DP6 * CGO(IS,6)
                           C7 = DP7 * CGO(IS,7)
                        END IF
                        !$OMP SIMD PRIVATE(FXY1, FXY2)
                        DO ID = SEG_LO(ISEG), SEG_HI(ISEG)
                           FXY1 = C1 * E12(ID)
                           FXY2 = (AC2(ID,IS,IND2)*C2 - AC2(ID,IS,IND6)*C6) * EX1(ID) + &
                              (AC2(ID,IS,IND3)*C3 - AC2(ID,IS,IND7)*C7) * EY2(ID)
                           IMATRA(ID,IS)  = IMATRA(ID,IS)  + FXY2
                           IMATDA(ID,IS)  = IMATDA(ID,IS)  + FXY1
                           TRAC0(ID,IS,1) = TRAC0(ID,IS,1) - FXY2
                           TRAC1(ID,IS,1) = TRAC1(ID,IS,1) + FXY1
                        END DO
                     END DO
                  END DO
               ELSE IF (READ_CACHE) THEN
                  DO ISEG = 1, NSEG
                     DO IS = 1, WINDOW%ISSTOP
                        C1 = DP1 * prop_cgo(IS,IND1)
                        C2 = DP2 * prop_cgo(IS,IND2)
                        C3 = DP3 * prop_cgo(IS,IND3)
                        C6 = DP6 * prop_cgo(IS,IND6)
                        C7 = DP7 * prop_cgo(IS,IND7)
                        !$OMP SIMD PRIVATE(FXY1, FXY2)
                        DO ID = SEG_LO(ISEG), SEG_HI(ISEG)
                           FXY1 = C1 * E12(ID)
                           FXY2 = (AC2(ID,IS,IND2)*C2 - AC2(ID,IS,IND6)*C6) * EX1(ID) + &
                              (AC2(ID,IS,IND3)*C3 - AC2(ID,IS,IND7)*C7) * EY2(ID)
                           IMATRA(ID,IS) = IMATRA(ID,IS) + FXY2
                           IMATDA(ID,IS) = IMATDA(ID,IS) + FXY1
                        END DO
                     END DO
                  END DO
               ELSE
                  DO ISEG = 1, NSEG
                     DO IS = 1, WINDOW%ISSTOP
                        C1 = DP1 * CGO(IS,1)
                        C2 = DP2 * CGO(IS,2)
                        C3 = DP3 * CGO(IS,3)
                        C6 = DP6 * CGO(IS,6)
                        C7 = DP7 * CGO(IS,7)
                        !$OMP SIMD PRIVATE(FXY1, FXY2)
                        DO ID = SEG_LO(ISEG), SEG_HI(ISEG)
                           FXY1 = C1 * E12(ID)
                           FXY2 = (AC2(ID,IS,IND2)*C2 - AC2(ID,IS,IND6)*C6) * EX1(ID) + &
                              (AC2(ID,IS,IND3)*C3 - AC2(ID,IS,IND7)*C7) * EY2(ID)
                           IMATRA(ID,IS) = IMATRA(ID,IS) + FXY2
                           IMATDA(ID,IS) = IMATDA(ID,IS) + FXY1
                        END DO
                     END DO
                  END DO
               END IF
            ELSE
               U12_1 = 1.5 * ((RDX(1) + RDX(2))*UX2(IND1) + (RDY(1) + RDY(2))*UY2(IND1))
               U2_2  = 2.0 * (RDX(1)*UX2(IND2) + RDY(1)*UY2(IND2))
               U6_6  = 0.5 * (RDX(1)*UX2(IND6) + RDY(1)*UY2(IND6))
               U3_3  = 2.0 * (RDX(2)*UX2(IND3) + RDY(2)*UY2(IND3))
               U7_7  = 0.5 * (RDX(2)*UX2(IND7) + RDY(2)*UY2(IND7))
               USE_SAME_SEG = WINDOW%same_range .AND. WINDOW%ISSTOP.GE.1 .AND. &
                  WINDOW%IDCMIN(1).LE.WINDOW%IDCMAX(1)
               IF (USE_SAME_SEG) THEN
                  NSEG_IS = NSEG
                  SEG_LO_IS(1:NSEG) = SEG_LO(1:NSEG)
                  SEG_HI_IS(1:NSEG) = SEG_HI(1:NSEG)
               END IF
               PREV_DLO = 99999
               PREV_DHI = -99999
               DO IS = 1, WINDOW%ISSTOP
                  IF (.NOT.USE_SAME_SEG) THEN
                     DLO_IS = WINDOW%IDCMIN(IS)
                     DHI_IS = WINDOW%IDCMAX(IS)
                     IF (DLO_IS.GT.DHI_IS) CYCLE
                     IF (DLO_IS.NE.PREV_DLO .OR. DHI_IS.NE.PREV_DHI) THEN
                        CALL prop_direction_segments(DLO_IS, DHI_IS, NSEG_IS, SEG_LO_IS, SEG_HI_IS)
                        PREV_DLO = DLO_IS
                        PREV_DHI = DHI_IS
                     END IF
                  END IF
                  IF (READ_CACHE) THEN
                     C1 = prop_cgo(IS,IND1)
                     C2 = 2.0 * prop_cgo(IS,IND2)
                     C3 = 2.0 * prop_cgo(IS,IND3)
                     C6 = 0.5 * prop_cgo(IS,IND6)
                     C7 = 0.5 * prop_cgo(IS,IND7)
                  ELSE
                     C1 = CGO(IS,1)
                     C2 = 2.0 * CGO(IS,2)
                     C3 = 2.0 * CGO(IS,3)
                     C6 = 0.5 * CGO(IS,6)
                     C7 = 0.5 * CGO(IS,7)
                  END IF
                  IF (KEEP_TRAN) THEN
                     DO ISEG = 1, NSEG_IS
                        !$OMP SIMD PRIVATE(FXY1, FXY2)
                        DO ID = SEG_LO_IS(ISEG), SEG_HI_IS(ISEG)
                           FXY1 = C1 * E12(ID) + U12_1
                           FXY2 = AC2(ID,IS,IND2) * (C2*EX1(ID) + U2_2) - &
                              AC2(ID,IS,IND6) * (C6*EX1(ID) + U6_6) + &
                              AC2(ID,IS,IND3) * (C3*EY2(ID) + U3_3) - &
                              AC2(ID,IS,IND7) * (C7*EY2(ID) + U7_7)
                           IMATRA(ID,IS)  = IMATRA(ID,IS)  + FXY2
                           IMATDA(ID,IS)  = IMATDA(ID,IS)  + FXY1
                           TRAC0(ID,IS,1) = TRAC0(ID,IS,1) - FXY2
                           TRAC1(ID,IS,1) = TRAC1(ID,IS,1) + FXY1
                        END DO
                     END DO
                  ELSE
                     DO ISEG = 1, NSEG_IS
                        !$OMP SIMD PRIVATE(FXY1, FXY2)
                        DO ID = SEG_LO_IS(ISEG), SEG_HI_IS(ISEG)
                           FXY1 = C1 * E12(ID) + U12_1
                           FXY2 = AC2(ID,IS,IND2) * (C2*EX1(ID) + U2_2) - &
                              AC2(ID,IS,IND6) * (C6*EX1(ID) + U6_6) + &
                              AC2(ID,IS,IND3) * (C3*EY2(ID) + U3_3) - &
                              AC2(ID,IS,IND7) * (C7*EY2(ID) + U7_7)
                           IMATRA(ID,IS) = IMATRA(ID,IS) + FXY2
                           IMATDA(ID,IS) = IMATDA(ID,IS) + FXY1
                        END DO
                     END DO
                  END IF
               END DO
            END IF
         END BLOCK
         RETURN
      END IF
      BLOCK
         INTEGER :: NSEG_C, ISEG_C, CLO(2), CHI(2)
         INTEGER(INT32) :: MASK_C
         REAL :: X1_C, Y1_C, X2_C, Y3_C, X6_C, Y7_C
         REAL :: B2_C, B3_C, B6_C, B7_C, FXY1_C, FXY2_C, XY_C, YX_C
         DO IS = 1, WINDOW%ISSTOP
            FIRST = WINDOW%IDCMIN(IS)
            IF (FIRST.LT.1) THEN
               NSEG_C = 2
               CLO(1) = FIRST + MDC
               CHI(1) = MDC
               CLO(2) = 1
               CHI(2) = WINDOW%IDCMAX(IS)
            ELSE
               NSEG_C = 1
               CLO(1) = FIRST
               CHI(1) = WINDOW%IDCMAX(IS)
            END IF
            IF (KEEP_TRAN) THEN
               DO ISEG_C = 1, NSEG_C
                  !$OMP SIMD PRIVATE(X1_C, Y1_C, X2_C, Y3_C, X6_C, Y7_C, B2_C, B3_C, B6_C, B7_C, FXY1_C, FXY2_C, XY_C, YX_C, MASK_C)
                  DO ID = CLO(ISEG_C), CHI(ISEG_C)
                     X1_C = RDX(1)*CAX(ID,IS,1) + RDY(1)*CAY(ID,IS,1)
                     Y1_C = RDX(2)*CAX(ID,IS,1) + RDY(2)*CAY(ID,IS,1)
                     X2_C = RDX(1)*CAX(ID,IS,2) + RDY(1)*CAY(ID,IS,2)
                     Y3_C = RDX(2)*CAX(ID,IS,3) + RDY(2)*CAY(ID,IS,3)
                     X6_C = RDX(1)*CAX(ID,IS,6) + RDY(1)*CAY(ID,IS,6)
                     Y7_C = RDX(2)*CAX(ID,IS,7) + RDY(2)*CAY(ID,IS,7)
                     B2_C = AC2(ID,IS,IND2) * 2.0*X2_C
                     B3_C = AC2(ID,IS,IND3) * 2.0*Y3_C
                     B6_C = AC2(ID,IS,IND6) * 0.5*X6_C
                     B7_C = AC2(ID,IS,IND7) * 0.5*Y7_C
                     FXY1_C = 1.5*X1_C + 1.5*Y1_C
                     XY_C = B2_C - B6_C + B3_C - B7_C
                     YX_C = B3_C - B7_C + B2_C - B6_C
                     MASK_C = MERGE(NOT(0_INT32), 0_INT32, Y1_C.GT.X1_C)
                     FXY2_C = TRANSFER(MERGE_BITS(TRANSFER(XY_C, 0_INT32), TRANSFER(YX_C, 0_INT32), MASK_C), 0.)
                     IMATRA(ID,IS) = IMATRA(ID,IS) + FXY2_C
                     IMATDA(ID,IS) = IMATDA(ID,IS) + FXY1_C
                     TRAC0(ID,IS,1) = TRAC0(ID,IS,1) - FXY2_C
                     TRAC1(ID,IS,1) = TRAC1(ID,IS,1) + FXY1_C
                  END DO
               END DO
            ELSE
               DO ISEG_C = 1, NSEG_C
                  !$OMP SIMD PRIVATE(X1_C, Y1_C, X2_C, Y3_C, X6_C, Y7_C, B2_C, B3_C, B6_C, B7_C, FXY1_C, FXY2_C, XY_C, YX_C, MASK_C)
                  DO ID = CLO(ISEG_C), CHI(ISEG_C)
                     X1_C = RDX(1)*CAX(ID,IS,1) + RDY(1)*CAY(ID,IS,1)
                     Y1_C = RDX(2)*CAX(ID,IS,1) + RDY(2)*CAY(ID,IS,1)
                     X2_C = RDX(1)*CAX(ID,IS,2) + RDY(1)*CAY(ID,IS,2)
                     Y3_C = RDX(2)*CAX(ID,IS,3) + RDY(2)*CAY(ID,IS,3)
                     X6_C = RDX(1)*CAX(ID,IS,6) + RDY(1)*CAY(ID,IS,6)
                     Y7_C = RDX(2)*CAX(ID,IS,7) + RDY(2)*CAY(ID,IS,7)
                     B2_C = AC2(ID,IS,IND2) * 2.0*X2_C
                     B3_C = AC2(ID,IS,IND3) * 2.0*Y3_C
                     B6_C = AC2(ID,IS,IND6) * 0.5*X6_C
                     B7_C = AC2(ID,IS,IND7) * 0.5*Y7_C
                     FXY1_C = 1.5*X1_C + 1.5*Y1_C
                     XY_C = B2_C - B6_C + B3_C - B7_C
                     YX_C = B3_C - B7_C + B2_C - B6_C
                     MASK_C = MERGE(NOT(0_INT32), 0_INT32, Y1_C.GT.X1_C)
                     FXY2_C = TRANSFER(MERGE_BITS(TRANSFER(XY_C, 0_INT32), TRANSFER(YX_C, 0_INT32), MASK_C), 0.)
                     IMATRA(ID,IS) = IMATRA(ID,IS) + FXY2_C
                     IMATDA(ID,IS) = IMATDA(ID,IS) + FXY1_C
                  END DO
               END DO
            END IF
         END DO
      END BLOCK
      RETURN
   ELSE IF (KSPHER.GT.0 .AND. .NOT.(TESTFL .AND. ITEST.GE.100) .AND. &
      (IDIFFR.EQ.0 .OR. (IDIFFR.EQ.1 .AND. ICUR.EQ.0 .AND. PRESENT(DIFFR))) .AND. &
      MDC.LE.72 .AND. PRESENT(CGO) .AND. PRESENT(ECOS) .AND. PRESENT(ESIN) .AND. &
      (ICUR.EQ.0 .OR. (PRESENT(UX2) .AND. PRESENT(UY2)))) THEN
      BLOCK
         REAL :: E12(72), E2(72), E6(72), E3(72), E7(72)
         REAL :: C1, C2, C3, C6, C7, DP1, DP2, DP3, DP6, DP7, INV_C1, Y1_2, Y1_6, Y2_3, Y2_7
         REAL :: U12_1, U2_2, U6_6, U3_3, U7_7
         INTEGER :: NSEG, ISEG, SEG_LO(2), SEG_HI(2)
         INTEGER :: NSEG_IS, SEG_LO_IS(2), SEG_HI_IS(2), PREV_DLO, PREV_DHI, DLO_IS, DHI_IS
         LOGICAL :: USE_SAME_SEG
         INV_C1 = 1. / st_cos(1)
         Y1_2 = RDY(1) * MERGE(1., st_cos(2)*INV_C1, IND2.LE.1)
         Y1_6 = RDY(1) * MERGE(1., st_cos(6)*INV_C1, IND6.LE.1)
         Y2_3 = RDY(2) * MERGE(1., st_cos(3)*INV_C1, IND3.LE.1)
         Y2_7 = RDY(2) * MERGE(1., st_cos(7)*INV_C1, IND7.LE.1)
!        Reuse cached contiguous direction segments when all frequencies
!        share one sweep sector (same_range).
         IF (WINDOW%same_range) THEN
            NSEG = WINDOW%nseg
            SEG_LO = WINDOW%seg_first
            SEG_HI = WINDOW%seg_last
         ELSE
            CALL prop_direction_segments(WINDOW%IDDLOW, WINDOW%IDDTOP, NSEG, SEG_LO, SEG_HI)
         END IF
         DO ISEG = 1, NSEG
            !$OMP SIMD
            DO ID = SEG_LO(ISEG), SEG_HI(ISEG)
               E12(ID) = 1.5 * ((RDX(1) + RDX(2))*ECOS(ID) + (RDY(1) + RDY(2))*ESIN(ID))
               E2(ID)  = RDX(1)*ECOS(ID) + Y1_2*ESIN(ID)
               E6(ID)  = RDX(1)*ECOS(ID) + Y1_6*ESIN(ID)
               E3(ID)  = RDX(2)*ECOS(ID) + Y2_3*ESIN(ID)
               E7(ID)  = RDX(2)*ECOS(ID) + Y2_7*ESIN(ID)
            END DO
         END DO
         IF (ICUR.EQ.0) THEN
            IF (IDIFFR.EQ.1 .AND. PDIFFR(3).NE.0.) THEN
               DP1 = DIFFR%param(IND1)
               DP2 = 2.0 * DIFFR%param(IND2)
               DP3 = 2.0 * DIFFR%param(IND3)
               DP6 = 0.5 * DIFFR%param(IND6)
               DP7 = 0.5 * DIFFR%param(IND7)
            ELSE
               DP1 = 1.0
               DP2 = 2.0
               DP3 = 2.0
               DP6 = 0.5
               DP7 = 0.5
            END IF
            IF (KEEP_TRAN) THEN
               DO IS = 1, WINDOW%ISSTOP
                  IF (READ_CACHE) THEN
                     C1 = DP1 * prop_cgo(IS,IND1)
                     C2 = DP2 * prop_cgo(IS,IND2)
                     C3 = DP3 * prop_cgo(IS,IND3)
                     C6 = DP6 * prop_cgo(IS,IND6)
                     C7 = DP7 * prop_cgo(IS,IND7)
                  ELSE
                     C1 = DP1 * CGO(IS,1)
                     C2 = DP2 * CGO(IS,2)
                     C3 = DP3 * CGO(IS,3)
                     C6 = DP6 * CGO(IS,6)
                     C7 = DP7 * CGO(IS,7)
                  END IF
                  DO ISEG = 1, NSEG
                     !$OMP SIMD PRIVATE(FXY1, FXY2)
                     DO ID = SEG_LO(ISEG), SEG_HI(ISEG)
                        FXY1 = C1 * E12(ID)
                        FXY2 = AC2(ID,IS,IND2)*C2*E2(ID) - AC2(ID,IS,IND6)*C6*E6(ID) + &
                           AC2(ID,IS,IND3)*C3*E3(ID) - AC2(ID,IS,IND7)*C7*E7(ID)
                        IMATRA(ID,IS)  = IMATRA(ID,IS)  + FXY2
                        IMATDA(ID,IS)  = IMATDA(ID,IS)  + FXY1
                        TRAC0(ID,IS,1) = TRAC0(ID,IS,1) - FXY2
                        TRAC1(ID,IS,1) = TRAC1(ID,IS,1) + FXY1
                     END DO
                  END DO
               END DO
            ELSE
               DO IS = 1, WINDOW%ISSTOP
                  IF (READ_CACHE) THEN
                     C1 = DP1 * prop_cgo(IS,IND1)
                     C2 = DP2 * prop_cgo(IS,IND2)
                     C3 = DP3 * prop_cgo(IS,IND3)
                     C6 = DP6 * prop_cgo(IS,IND6)
                     C7 = DP7 * prop_cgo(IS,IND7)
                  ELSE
                     C1 = DP1 * CGO(IS,1)
                     C2 = DP2 * CGO(IS,2)
                     C3 = DP3 * CGO(IS,3)
                     C6 = DP6 * CGO(IS,6)
                     C7 = DP7 * CGO(IS,7)
                  END IF
                  DO ISEG = 1, NSEG
                     !$OMP SIMD PRIVATE(FXY1, FXY2)
                     DO ID = SEG_LO(ISEG), SEG_HI(ISEG)
                        FXY1 = C1 * E12(ID)
                        FXY2 = AC2(ID,IS,IND2)*C2*E2(ID) - AC2(ID,IS,IND6)*C6*E6(ID) + &
                           AC2(ID,IS,IND3)*C3*E3(ID) - AC2(ID,IS,IND7)*C7*E7(ID)
                        IMATRA(ID,IS) = IMATRA(ID,IS) + FXY2
                        IMATDA(ID,IS) = IMATDA(ID,IS) + FXY1
                     END DO
                  END DO
               END DO
            END IF
         ELSE
            U12_1 = 1.5 * ((RDX(1) + RDX(2))*UX2(IND1) + (RDY(1) + RDY(2))*UY2(IND1))
            U2_2  = 2.0 * (RDX(1)*UX2(IND2) + Y1_2*UY2(IND2))
            U6_6  = 0.5 * (RDX(1)*UX2(IND6) + Y1_6*UY2(IND6))
            U3_3  = 2.0 * (RDX(2)*UX2(IND3) + Y2_3*UY2(IND3))
            U7_7  = 0.5 * (RDX(2)*UX2(IND7) + Y2_7*UY2(IND7))
            USE_SAME_SEG = WINDOW%same_range .AND. WINDOW%ISSTOP.GE.1 .AND. &
               WINDOW%IDCMIN(1).LE.WINDOW%IDCMAX(1)
            IF (USE_SAME_SEG) THEN
               NSEG_IS = NSEG
               SEG_LO_IS(1:NSEG) = SEG_LO(1:NSEG)
               SEG_HI_IS(1:NSEG) = SEG_HI(1:NSEG)
            END IF
            PREV_DLO = 99999
            PREV_DHI = -99999
            DO IS = 1, WINDOW%ISSTOP
               IF (.NOT.USE_SAME_SEG) THEN
                  DLO_IS = WINDOW%IDCMIN(IS)
                  DHI_IS = WINDOW%IDCMAX(IS)
                  IF (DLO_IS.GT.DHI_IS) CYCLE
                  IF (DLO_IS.NE.PREV_DLO .OR. DHI_IS.NE.PREV_DHI) THEN
                     CALL prop_direction_segments(DLO_IS, DHI_IS, NSEG_IS, SEG_LO_IS, SEG_HI_IS)
                     PREV_DLO = DLO_IS
                     PREV_DHI = DHI_IS
                  END IF
               END IF
               IF (READ_CACHE) THEN
                  C1 = prop_cgo(IS,IND1)
                  C2 = 2.0 * prop_cgo(IS,IND2)
                  C3 = 2.0 * prop_cgo(IS,IND3)
                  C6 = 0.5 * prop_cgo(IS,IND6)
                  C7 = 0.5 * prop_cgo(IS,IND7)
               ELSE
                  C1 = CGO(IS,1)
                  C2 = 2.0 * CGO(IS,2)
                  C3 = 2.0 * CGO(IS,3)
                  C6 = 0.5 * CGO(IS,6)
                  C7 = 0.5 * CGO(IS,7)
               END IF
               IF (KEEP_TRAN) THEN
                  DO ISEG = 1, NSEG_IS
                     !$OMP SIMD PRIVATE(FXY1, FXY2)
                     DO ID = SEG_LO_IS(ISEG), SEG_HI_IS(ISEG)
                        FXY1 = C1 * E12(ID) + U12_1
                        FXY2 = AC2(ID,IS,IND2)*(C2*E2(ID) + U2_2) - AC2(ID,IS,IND6)*(C6*E6(ID) + U6_6) + &
                           AC2(ID,IS,IND3)*(C3*E3(ID) + U3_3) - AC2(ID,IS,IND7)*(C7*E7(ID) + U7_7)
                        IMATRA(ID,IS)  = IMATRA(ID,IS)  + FXY2
                        IMATDA(ID,IS)  = IMATDA(ID,IS)  + FXY1
                        TRAC0(ID,IS,1) = TRAC0(ID,IS,1) - FXY2
                        TRAC1(ID,IS,1) = TRAC1(ID,IS,1) + FXY1
                     END DO
                  END DO
               ELSE
                  DO ISEG = 1, NSEG_IS
                     !$OMP SIMD PRIVATE(FXY1, FXY2)
                     DO ID = SEG_LO_IS(ISEG), SEG_HI_IS(ISEG)
                        FXY1 = C1 * E12(ID) + U12_1
                        FXY2 = AC2(ID,IS,IND2)*(C2*E2(ID) + U2_2) - AC2(ID,IS,IND6)*(C6*E6(ID) + U6_6) + &
                           AC2(ID,IS,IND3)*(C3*E3(ID) + U3_3) - AC2(ID,IS,IND7)*(C7*E7(ID) + U7_7)
                        IMATRA(ID,IS) = IMATRA(ID,IS) + FXY2
                        IMATDA(ID,IS) = IMATDA(ID,IS) + FXY1
                     END DO
                  END DO
               END IF
            END DO
         END IF
      END BLOCK
      RETURN
   END IF

   IF (TESTFL .AND. ITEST .GE. 120) THEN
      WRITE(PRINTF,*) ' Initial matrix coefficients at SORDUP : '
      WRITE(PRINTF,*) &
         'IS ID IDDUM     IMATDA    IMATRA'
      DO IS = 1, WINDOW%ISSTOP
         DO IDDUM = WINDOW%IDCMIN(IS), WINDOW%IDCMAX(IS)
            ID = IDDUM
            IF (ID.LT.1) ID = ID + MDC
            IF (ID.GT.MDC) ID = ID - MDC
            WRITE(PRINTF,"(3I3,2E12.4)") IS,IDDUM,ID, &
               IMATDA(ID,IS), IMATRA(ID,IS)
         ENDDO
      ENDDO
   END IF

   do IS = 1, WINDOW%ISSTOP
      do IDDUM = WINDOW%IDCMIN(IS), WINDOW%IDCMAX(IS)
         ID = IDDUM
         IF (ID.LT.1) ID = ID + MDC
         IF (ID.GT.MDC) ID = ID - MDC
!         find Courant number values: XMU, YMU                            40.08
!         depending on relative size of XMU and YMU, XNUM is true or      40.08
!         false because of RDX and RDY, XMU and YMU are always positive   40.08
         DO IXY=1,3
            XMU(IXY) = RDX(1)*CAX(ID,IS,IXY) + RDY(1)*CAY(ID,IS,IXY)
            YMU(IXY) = RDX(2)*CAX(ID,IS,IXY) + RDY(2)*CAY(ID,IS,IXY)
         END DO
         DO IXY=6,7
            XMU(IXY) = RDX(1)*CAX(ID,IS,IXY) + RDY(1)*CAY(ID,IS,IXY)
            YMU(IXY) = RDX(2)*CAX(ID,IS,IXY) + RDY(2)*CAY(ID,IS,IXY)
         END DO
         IF(YMU(1).GT.XMU(1))THEN
!            propagation mainly from grid point 3
            XNUM=.TRUE.
         ELSE
!            propagation mainly from grid point 2
            XNUM=.FALSE.
         END IF

!         now calculate diagonal and rhs                                  33.10

         IF(XNUM)THEN

!           diagonal  FXY1
            FXY1 = 1.5*XMU(1) + 1.5*YMU(1)

            IF (KSPHER.EQ.0) THEN
!             Cartesian coordinates
!
!             the known, rhs part FXY2                                    33.08
               FXY2 = AC2(ID,IS,IND2) * 2.0*XMU(2) &
                  -AC2(ID,IS,IND6) * 0.5*XMU(6) &
                  +AC2(ID,IS,IND3) * 2.0*YMU(3) &
                  -AC2(ID,IS,IND7) * 0.5*YMU(7)

            ELSE
!             Spherical coordinates
!
!             the known, rhs part FXY2                                    33.08

               FXY2 = &
                  AC2(ID,IS,IND2) * CAX(ID,IS,2) * RDX(1) * 2.0 &
                  -AC2(ID,IS,IND6) * CAX(ID,IS,6) * RDX(1) * 0.5 &
                  +AC2(ID,IS,IND3) * CAX(ID,IS,3) * RDX(2) * 2.0 &
                  -AC2(ID,IS,IND7) * CAX(ID,IS,7) * RDX(2) * 0.5 &
                  +(AC2(ID,IS,IND2) * CAY(ID,IS,2) * RDY(1) * st_cos(2) * 2.0 &
                  -AC2(ID,IS,IND6) * CAY(ID,IS,6) * RDY(1) * st_cos(6) * 0.5 &
                  +AC2(ID,IS,IND3) * CAY(ID,IS,3) * RDY(2) * st_cos(3) * 2.0 &
                  -AC2(ID,IS,IND7) * CAY(ID,IS,7) * RDY(2) * st_cos(7) * 0.5 &
                  ) / st_cos(1) !33.10
            ENDIF

         ELSE ! switch 2<==>3, 6<==>7 and YMU<==>XMU

! The diag part FXY1
            FXY1 = 1.5*YMU(1)+ 1.5*XMU(1)

            IF (KSPHER.EQ.0) THEN
!             Cartesian coordinates
!
!             the known, rhs part  FXY2                                   33.08
               FXY2 = AC2(ID,IS,IND3) * 2.0*YMU(3) &
                  -AC2(ID,IS,IND7) * 0.5*YMU(7) &
                  +AC2(ID,IS,IND2) * 2.0*XMU(2) &
                  -AC2(ID,IS,IND6) * 0.5*XMU(6)

            ELSE
!             Spherical coordinates
!
!             the known, rhs part  FXY2                                   33.08
               FXY2 = &
                  AC2(ID,IS,IND2) * CAX(ID,IS,2) * RDX(1) * 2.0 &
                  -AC2(ID,IS,IND6) * CAX(ID,IS,6) * RDX(1) * 0.5 &
                  +AC2(ID,IS,IND3) * CAX(ID,IS,3) * RDX(2) * 2.0 &
                  -AC2(ID,IS,IND7) * CAX(ID,IS,7) * RDX(2) * 0.5 &
                  +(AC2(ID,IS,IND2) * CAY(ID,IS,2) * RDY(1) * st_cos(2) * 2.0 &
                  -AC2(ID,IS,IND6) * CAY(ID,IS,6) * RDY(1) * st_cos(6) * 0.5 &
                  +AC2(ID,IS,IND3) * CAY(ID,IS,3) * RDY(2) * st_cos(3) * 2.0 &
                  -AC2(ID,IS,IND7) * CAY(ID,IS,7) * RDY(2) * st_cos(7) * 0.5 &
                  )/ st_cos(1)
            ENDIF
         END IF

         IF (TESTFL .AND. ITEST.GE.120) WRITE (PRTEST, "(2I3, 6(1X,E12.4))") ID, IS, &
            CAX(ID,IS,2), CAY(ID,IS,2), AC2(ID,IS,IND2), &
            CAX(ID,IS,3), CAY(ID,IS,3), AC2(ID,IS,IND3)

!         *** the term FXY2 is known, store in IMATRA ***
!         *** the term FXY1 is unknown, store in IMATDA ***

         IMATRA(ID,IS) = IMATRA(ID,IS) + FXY2
         IMATDA(ID,IS) = IMATDA(ID,IS) + FXY1
         IF (KEEP_TRAN) THEN
            TRAC0(ID,IS,1) = TRAC0(ID,IS,1) - FXY2
            TRAC1(ID,IS,1) = TRAC1(ID,IS,1) + FXY1
         END IF

!         *** test output ***
         IF ( ITEST .GE. 150 .AND. TESTFL ) THEN
            WRITE(PRINTF,"(' - ID FXY1 FXY2:', I4, 2(1X,E12.4))") ID, FXY1, FXY2
         ENDIF

      end do
   end do

   IF (TESTFL .AND. ITEST .GE. 100) THEN
      WRITE(PRINTF,*) '  matrix coefficients at SORDUP : '
      WRITE(PRINTF,*) &
         'IS ID IDDUM     IMATDA    IMATRA'
      DO IS = 1, WINDOW%ISSTOP
         DO IDDUM = WINDOW%IDCMIN(IS), WINDOW%IDCMAX(IS)
            ID = IDDUM
            IF (ID.LT.1) ID = ID + MDC
            IF (ID.GT.MDC) ID = ID - MDC
            WRITE(PRINTF,"(3I3,2E12.4)") IS,IDDUM,ID, &
               IMATDA(ID,IS), IMATRA(ID,IS)
         ENDDO
      ENDDO
   END IF
end subroutine SORDUP
!****************************************************************

SUBROUTINE SANDL ( WINDOW  ,CGO     ,CAX     , &
   CAY     ,AC2     ,AC1     ,IMATRA  ,IMATDA  , &
   RDX     ,RDY     ,CAX1    ,CAY1    ,SPCDIR  , &
   TRAC0   ,TRAC1   ,st_kc   ,st_cos, TESTFL, STORE_TRAN, &
   CGO1    ,UX1     ,UY1     ,UX2     ,UY2     ,USE_CACHE ,USE_OLD_CACHE)

!****************************************************************

   USE m_propcache, ONLY: prop_cgo, prop_cgo_old
   USE swan_avx2_kernels, ONLY: avx2_enabled, sandl_cart_no_cur_avx2, sandl_cart_cur_avx2
   USE swan_sse2_kernels, ONLY: sandl_cart_no_cur_sse2, sandl_cart_cur_sse2
   USE swan_service_interfaces, ONLY: MSGERR, STRACE
   USE swan_run_mode
   USE swan_stencil, ONLY: MICMAX
   USE swan_physics_selection
   USE swan_numerics
   USE swan_computational_grid
   USE swan_spectral_grid
   USE swan_propagation_scheme
   USE swan_spherical_geometry
   USE swan_diagnostics_level
   USE swan_io_units
   USE swan_time, ONLY: default_time_context

   IMPLICIT NONE(TYPE, EXTERNAL)

   LOGICAL, INTENT(IN) :: TESTFL
   REAL, INTENT(IN) :: st_cos(MICMAX)
   INTEGER, INTENT(IN) :: st_kc(MICMAX)

!  TESTFL says whether the grid point is a test point.

!  Stencil addresses and latitude factors passed explicitly by ACTION.

!   --|-----------------------------------------------------------|--
!     | Delft University of Technology                            |
!     | Faculty of Civil Engineering and Geosciences              |
!     | Environmental Fluid Mechanics Section                     |
!     | P.O. Box 5048, 2600 GA  Delft, The Netherlands            |
!     |                                                           |
!     | Programmers: The SWAN team                                |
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
!     0. AUTHORS
!
!        33.08: W. Erick Rogers
!        33.09: Nico Booij
!        40.02: IJsbrand Haagsma
!        40.08: W. Erick Rogers
!        40.41: Marcel Zijlema
!        40.85: Marcel Zijlema
!
!     1. UPDATE
!
!        33.08, July 98: SANDL: New subroutine using a Stelling and Leenderste
!                        SANDL: scheme (Qo=0,Q1=1/6) is created.
!        33.09, Aug. 99: extension with spherical coordinates
!        40.02, Aug. 00: Avoid more than 19 continuation lines
!        40.08, Feb. 03: Check for exceedence of soft CFL criterion
!        40.41, Oct. 04: common blocks replaced by modules, include files removed
!        40.85, Aug. 08: store xy-propagation for output purposes
!
!     2. PURPOSE
!
!        computation of space derivative of action transport
!
!     3. METHOD
!
!        References:
!     1) Rogers, W.E., J.M. Kaihatu, N. Booij and L.H. Holthuijsen,
!        "Improving the numerics of a third-generation wave action
!        model", Naval Research Laboratory, NRL/FR/7320-99-9695, 79p.
!     2) Rogers, W.E., J.M. Kaihatu, N. Booij, L.H. Holthuijsen,
!        and H. Petit, 2002: "Diffusion Reduction in an Arbitrary
!        Scale Wave Action Model", Ocean Eng, 29, 1357-1390.
!
!        computational stencil:                                     40.03
!                                                                   33.08
!      IY+1                 o 11 o 4  o 12                          33.08
!                           |    |    |                             33.08
!                 8    6    | 2  | 1  | 5                           33.08
!      IY         o----o----o----*----o                             33.08
!                           |    |    |                             33.08
!                           10   | 3  | 13                          33.08
!      IY-1                 o----o----o                             33.08
!                                |                                  33.08
!                                |                                  33.08
!      IY-2                      o 7                                33.08
!                                |                                  33.08
!                                |                                  33.08
!      IY-3                      o 9                                33.08
!
!                 ^    ^    ^    ^    ^
!                 |    |    |    |    |                             33.08
!               IX-3 IX-2 IX-1  IX  IX+1
!
!        Compute the derivative in x-direction:
!        The nearby points are indicated with the index IC (see
!        above scheme):
!        Central grid point     : IC = 1, grid index KCGRD(1)
!        Point in X-direction   : IC = 2, grid index KCGRD(2)
!        Point in Y-direction   : IC = 3, grid index KCGRD(3)
!
!        @[CAX AC2]
!        --------- =
!            @x
!
!       (1/4DX)*(CAX1(KCGRD(5))*AC1(KCGRD(5))-CAX1(KCGRD(2))*AC1(KCGRD(2)))          33.08
!       +(1/12DX)*( 10*CAX(KCGRD(1))*AC2(KCGRD(1))-15*CAX(KCGRD(2))*AC2(KCGRD(2))    33.08
!       +6*CAX(KCGRD(6))*AC2(KCGRD(6))-1*CAX(KCGRD(8))*AC2(KCGRD(8)) )               33.08
!
!
!        @[CAY AC2]
!        --------- =
!            @y
!
!       (1/4DY)*(CAY1(KCGRD(4))*AC1(KCGRD(4))-CAY1(KCGRD(3))*AC1(KCGRD(3)))          33.08
!       +(1/12DY)*( 10*CAY(KCGRD(1))*AC2(KCGRD(1))-15*CAY(KCGRD(3))*AC2(KCGRD(3))    33.08
!       +6*CAY(KCGRD(7))*AC2(KCGRD(7))-1*CAY(KCGRD(9))*AC2(KCGRD(9)) )               33.08
!
!        in diagonal matrix: 1/DT + (5./6.)*(RDX(1)+RDX(2)) * CAX(ID,IS,1)           33.08
!                                 + (5./6.)*(RDY(1)+RDY(2)) * CAY(ID,IS,1)           33.08
!
!        in r.h.s.: AC1/DT + RDX(1)*CAX(ID,IS,2)*AC2(ID,IS,KCGRD(2))                 33.08
!                  +(5./4.) *RDY(2)*CAY(ID,IS,3)*AC2(ID,IS,KCGRD(3))                 33.08
!                  -(1./2.) *RDX(1)*CAX(ID,IS,6)*AC2(ID,IS,KCGRD(6))                 33.08
!                  -(1./2.) *RDY(2)*CAY(ID,IS,7)*AC2(ID,IS,KCGRD(7))                 33.08
!                  +(1./12.)*RDX(1)*CAX(ID,IS,8)*AC2(ID,IS,KCGRD(8))                 33.08
!                  +(1./12.)*RDY(2)*CAY(ID,IS,9)*AC2(ID,IS,KCGRD(9))                 33.08
!                  +(0.25*RDX(1))*(CAX1(ID,IS,2)*AC1(ID,IS,KCGRD(2))                 33.08
!                  -               CAX1(ID,IS,5)*AC1(ID,IS,KCGRD(5)))                33.08
!                  +(0.25*RDY(2))*(CAY1(ID,IS,3)*AC1(ID,IS,KCGRD(3))                 33.08
!                  -               CAY1(ID,IS,4)*AC1(ID,IS,KCGRD(4)))                33.08
!
!        Anti-GSE correction:
!        reference: Booij and Holthuijsen (JCP 1987) equations 32-35.
!        To produce anisotrophic diffusion, we add to the r.h.s.:
!
!                  +RDX**2                                                           33.08
!                    *(+DXX(1)*(AC1(ID,IS,IND5)-AC1(ID,IS,IND1))                     33.08
!                      -DXX(2)*(AC1(ID,IS,IND1)-AC1(ID,IS,IND2)))                    33.08
!                  +RDY**2                                                           33.08
!                    *(+DYY(1)*(AC1(ID,IS,IND4)-AC1(ID,IS,IND1))                     33.08
!                      -DYY(3)*(AC1(ID,IS,IND1)-AC1(ID,IS,IND3)))                    33.08
!                  +(2.*DXY(1)*RDX*RDY)                                              33.08
!                           *(+AC1(ID,IS,IND1)-AC1(ID,IS,IND2)                       33.08
!                             -AC1(ID,IS,IND3)+AC1(ID,IS,IND10))                     33.08
!        note: factor 2 here since we have @@xy and @@yx
!
!                  Where DXX, DYY, and DXY are diffusion coefficients.               33.08
!
!         Notes (Rogers, Jan 10 2013) : I noticed a few years ago that there is
!            some asymmetry to this anti-GSE implementation that can be removed.
!            In some tests, the asymmetry results in something that looks like a lima bean
!            where we would expect an ellipsoid.
!            If we do this, it may make some swell dispersion look a bit more "natural"
!            Good news: the change is to the variable "D12AC", which means that it is not complicated by RDX RDY
!            Bad news: the change requires 3 new points in our stencil.
!
!         Notes (Rogers, Feb 21 2013) : this is now done.
!            from ./RDX_FD_NOSUBS/swan_clone.f90 :
!         < !            D12AC = 1.00*(QDENS(IX  ,JY  ) -     QDENS(IX-1,JY  ) - QDENS(IX  ,JY-1) + QDENS(IX-1,JY-1)) ! lima bean
!         <              D12AC = 0.25*(QDENS(IX+1,JY+1) -     QDENS(IX-1,JY+1) - QDENS(IX+1,JY-1) + QDENS(IX-1,JY-1)) ! corrected
!                        thus indices are :   + IND12              -IND11              -IND13            +IND10
!
!        The finite difference scheme for @^2/@x^2 is created by taking this relation:
!          @A/@x=(A(i+0.5)-A(i-0.5))/dx
!        ...and applying it twice, @(@A/@x)/@x=(A(i+1)-2*A(i)+A(i-1))/(dx^2)
!
!        The OLD finite difference scheme for @(@A/@x)/@y is mentioned in our paper, Rogers et al. (2002)
!          However, I don't know the origins of this scheme.
!
!        The NEW finite difference scheme for @(@A/@x)/@y is created by using these relations:
!          @A/@x=(A(i+1)-A(i-1))/(2*dx) @A/@y=(A(j+1)-A(j-1))/(2*dy)
!        ...and applying it together, giving @(@A/@x)/@y =
!           [A(i+1,j+1)-A(i-1,j+1)-A(i+1,j-1)+A(i-1,j-1)]/[4*dx*dy]
!
!     4. PARAMETERLIST
!
!        ISSTOP  int, i     highest spectral frequency counter in the sweep
!        IDCMIN  int, i     minimum value of direction counter in this sweep
!        IDCMAX  int, i     maximum value of direction counter in this sweep
!        CGO     rea, i     2D array    group velocity                    33.08
!        CAX     rea, i     3D array    propagation velocity in x  new time level
!        CAY     rea, i     3D array    propagation velocity in y
!        CAX1    rea, i     3D array    propagation velocity in x  old time level
!        CAY1    rea, i     3D array    propagation velocity in y
!        AC2     rea, i     array  spectral action density, function of
!                           x, y, theta, sigma
!        IMATDA  rea, i/o   array  Coefficients of diagonal of matrix
!        IMATRA  rea, i/o   array  Coefficients of right hand side of matrix
!        RDX,RDY 1D   i     array  containing spatial derivative coeff
!
!     5. SUBROUTINES CALLING
!
!        ACTION
!
!     6. Local variables
!
!     6. SUBROUTINES USED
!
!        ---
!
!     7. ERROR MESSAGES
!
!        ---
!
!     8. REMARKS
!
!     9. STRUCTURE
!
!   ------------------------------------------------------------
!   For every spectral bin do
!       If bin is in present sweep
!       Then If LOBST
!            Then For IC = 2 to ICMAX do
!                     multiply contribution from upwave point
!                     with reduction factor
!            ---------------------------------------------------
!            Compute the derivative in x-direction
!            Compute the derivative in y-direction
!            If computation is nonstationary
!            Then compute the derivative in t-direction
!            ---------------------------------------------------
!            Store the terms in arrays IMATRA and IMATDA
!   ------------------------------------------------------------

   TYPE(spectral_window_t), INTENT(IN) :: WINDOW
   INTEGER  IS      ,ID      ,IDDUM   ,IC    , &
      IND1,IND2,IND3,IND4,IND5,IND6,IND7,IND8,IND9,IND10, &
      IND11,IND12,IND13

   REAL     FXY1 ,FXY2, ACOLD, &
      DSS, DNN, D11AC, D12AC, D22AC

   REAL  :: TRAC0(MDC,MSC,MTRNP)
   REAL  :: TRAC1(MDC,MSC,MTRNP)
   REAL  :: AC1(MDC,MSC,MCGRD) ,AC2(MDC,MSC,MCGRD)
!     Changed ICMAX to MICMAX, since MICMAX doesn't vary over gridpoint   40.22
   REAL  :: CGO(MSC,MICMAX)
   REAL  :: CAX(MDC,MSC,MICMAX) ,CAY(MDC,MSC,MICMAX)
   REAL  :: IMATRA(MDC,MSC)    ,IMATDA(MDC,MSC)
   REAL  :: RDX(MICMAX)        ,RDY(MICMAX)
!     Changed ICMAX to MICMAX, since MICMAX doesn't vary over gridpoint   40.22
   REAL  :: CAX1(MDC,MSC,MICMAX),CAY1(MDC,MSC,MICMAX)
   REAL  :: DCG, SPCDIR(MDC,6), DXX, DYY, DXY
   REAL  :: MYU,DX1DUM,DY1DUM,DX2DUM,DY2DUM,DXMYU,DYMYU

   INTEGER, SAVE :: IENT=0
   LOGICAL, INTENT(IN), OPTIONAL :: STORE_TRAN, USE_CACHE, USE_OLD_CACHE
   REAL, INTENT(IN), OPTIONAL :: CGO1(MSC,MICMAX), UX1(MCGRD), UY1(MCGRD), UX2(MCGRD), UY2(MCGRD)
   LOGICAL :: KEEP_TRAN, READ_CACHE, READ_OLD_CACHE
!     RDTIM_S : 1/DT in single precision. The time term is added in the
!               precision of the matrix, so the loops run on four bins at a
!               time instead of two; only the last bit of a coefficient moves.
   REAL :: RDTIM_S
   IF (LTRACE) CALL STRACE (IENT,'SANDL')
   RDTIM_S = REAL(RDTIM)
   KEEP_TRAN = .TRUE.
   IF (PRESENT(STORE_TRAN)) KEEP_TRAN = STORE_TRAN
   READ_CACHE = .FALSE.
   IF (PRESENT(USE_CACHE)) READ_CACHE = USE_CACHE
   READ_OLD_CACHE = .FALSE.
   IF (PRESENT(USE_OLD_CACHE)) READ_OLD_CACHE = USE_OLD_CACHE

   IF (TESTFL .AND. ITEST .GE. 120) THEN
      WRITE(PRINTF,*) ' Initial matrix coefficients at SANDL : '
      WRITE(PRINTF,*) &
         'IS ID IDDUM     IMATDA    IMATRA'
      DO IS = 1, WINDOW%ISSTOP
         DO IDDUM = WINDOW%IDCMIN(IS), WINDOW%IDCMAX(IS)
            ID = IDDUM
            IF (ID.LT.1) ID = ID + MDC
            IF (ID.GT.MDC) ID = ID - MDC
            WRITE(PRINTF,"(3I3,2E12.4)") IS,IDDUM,ID, &
               IMATDA(ID,IS), IMATRA(ID,IS)
         ENDDO
      ENDDO
   END IF

   IND1  = st_kc(1)
   IND2  = st_kc(2)
   IND3  = st_kc(3)
   IND4  = st_kc(4)
   IND5  = st_kc(5)
   IND6  = st_kc(6)
   IND7  = st_kc(7)
   IND8  = st_kc(8)
   IND9  = st_kc(9)
   IND10 = st_kc(10)
   IND11 = st_kc(11)
   IND12 = st_kc(12)
   IND13 = st_kc(13)

   IF (TESTFL .AND. KSPHER.GT.0 .AND. ITEST.GE.60) THEN
      WRITE (PRTEST, "(' Cos(Lat) ',10(1X,F7.4))") (st_cos(IC), IC=1, 10)
   ENDIF
   IF (WAVAGE.GT.0. .AND. ITEST.GE.120 .AND. TESTFL) THEN
      WRITE (PRTEST, *) '  ID  IS  DSS    DNN   ', &
         '  DXX   DXY   DYY    D11AC   D12AC   D22AC'
   ENDIF

!     --- I have tested this code with Cartesian, curvilinear, and        40.08
!         spherical coords (Erick Rogers).                                40.08
!         Note that this might be improved by only performing the         40.08
!         check at the first time step (assuming that cgo does not        40.08
!         change greatly from one time step to the next)                  40.08

   IF (.NOT.NOWARN) THEN
!     1/MIN(DXMYU, DYMYU) <= MAX(|RDX(1)|, |RDY(1)|, |RDX(2)|, |RDY(2)|)
!     unless one of the (RDX, RDY) pairs is zero; skip the 5 divisions and
!     2 square roots whenever that cheap upper bound stays at or below 10.
      IF (ABS(default_time_context%DT*CGO(1,1)) * &
         MAX(ABS(RDX(1)), ABS(RDY(1)), ABS(RDX(2)), ABS(RDY(2))) .GT. 10.0 .OR. &
         (RDX(1).EQ.0.0 .AND. RDY(1).EQ.0.0) .OR. &
         (RDX(2).EQ.0.0 .AND. RDY(2).EQ.0.0)) THEN
         IF(RDX(1).EQ.0.0)THEN
            DX1DUM=0.0
         ELSE
            DX1DUM=1.0/RDX(1)
         END IF

         IF(RDY(1).EQ.0.0)THEN
            DY1DUM=0.0
         ELSE
            DY1DUM=1.0/RDY(1)
         END IF

         IF(RDX(2).EQ.0.0)THEN
            DX2DUM=0.0
         ELSE
            DX2DUM=1.0/RDX(2)
         END IF

         IF(RDY(2).EQ.0.0)THEN
            DY2DUM=0.0
         ELSE
            DY2DUM=1.0/RDY(2)
         END IF

!     --- Even if KSPHER=1, dx and dy are already in meters               40.08
         DXMYU=SQRT(DY1DUM**2+DX1DUM**2)
         DYMYU=SQRT(DY2DUM**2+DX2DUM**2)
         MYU=ABS(default_time_context%DT*CGO(1,1)/MIN(DXMYU,DYMYU))
!     --- Since there is no hard stability limit, we use a nonexact       40.08
!         definition of CFL. I only check IS=1, since that is the         40.08
!         fastest wave.                                                   40.08
         IF(MYU.GT.10.0)THEN
            CALL MSGERR(2,'It is inadvisable to use the higher order '// &
               'scheme for nonstationary computation with '    // &
               'CFL greater than 10. Consider using PROP BSBT.'// &
               ' If you are having this problem because you '  // &
               'are trying to run a high resolution model '    // &
               'with a large (e.g. 1 hour) time step and '     // &
               'COMP NONSTAT: Note that for smaller domains, ' // &
               'you can avoid this problem by using MODE '     // &
               'NONSTAT with multiple COMP STAT lines. (COMP ' // &
               'STAT is often ok when domain is less than '    // &
               '100km or 1 deg on a side, as a rule of thumb)')
!        --- Note that code will stop even without this line              40.08
!            (at beginning of next time step).                            40.08
!         IF(MAXERR.LT.2) STOP                                            40.08
            NOWARN=.TRUE.
         END IF
      END IF
   END IF

!  With no current, use the same stencil for the solve and the budget so
!  requesting transport cannot change the action density.
   IF (IDIFFR.EQ.0 .AND. MDC.LE.72 .AND. &
      .NOT.(TESTFL .AND. ITEST.GE.100) .AND. PRESENT(CGO1) .AND. &
      (ICUR.EQ.0 .OR. (.NOT.KEEP_TRAN .AND. PRESENT(UX1) .AND. PRESENT(UY1) .AND. &
      PRESENT(UX2) .AND. PRESENT(UY2)))) THEN
      BLOCK
         REAL :: R1, R2, Y1, Y2, R12, Y12, R1_125, Y1_125, R2_125, Y2_125
         REAL :: R1_05, Y1_05, R2_05, Y2_05, R1_08, Y1_08, R2_08, Y2_08
         REAL :: R1_25, Y1_25, R2_25, Y2_25
         REAL :: C1, C2, C3, C6, C7, C8, C9, O2, O3, O4, O5
         REAL :: UX_1, UY_1, UX_2, UY_2, UX_3, UY_3, UX_6, UY_6, UX_7, UY_7, UX_8, UY_8, UX_9, UY_9
         REAL :: VX_2, VY_2, VX_3, VY_3, VX_4, VY_4, VX_5, VY_5
         REAL :: U1_P, U2_P, U3_P, U6_P, U7_P, U8_P, U9_P, VO2_P, VO3_P, VO4_P, VO5_P
         REAL :: TMP_FXY2(72), EX1(72), EX2(72), E12(72)
         REAL :: C1_E, C2_E, C3_E, C6_E, C7_E, C8_E, C9_E, O2_E, O3_E, O4_E, O5_E
         REAL :: FX1_A, FX2_A, FU_A
         INTEGER :: NSEG, ISEG, SEG_LO(2), SEG_HI(2), NSEG_IS, SEG_LO_IS(2), SEG_HI_IS(2), IS_M
         INTEGER :: PREV_DLO, PREV_DHI, DLO_IS, DHI_IS
         LOGICAL :: DO_GSE, USE_SAME_SEG

         R1 = RDX(1)
         R2 = RDX(2)
         Y1 = RDY(1)
         Y2 = RDY(2)
         R12 = 0.83333 * (R1 + R2)
         Y12 = 0.83333 * (Y1 + Y2)
         R1_125 = 1.25 * R1
         Y1_125 = 1.25 * Y1
         R2_125 = 1.25 * R2
         Y2_125 = 1.25 * Y2
         R1_05  = 0.5 * R1
         Y1_05  = 0.5 * Y1
         R2_05  = 0.5 * R2
         Y2_05  = 0.5 * Y2
         R1_08  = 0.08333 * R1
         Y1_08  = 0.08333 * Y1
         R2_08  = 0.08333 * R2
         Y2_08  = 0.08333 * Y2
         R1_25  = 0.25 * R1
         Y1_25  = 0.25 * Y1
         R2_25  = 0.25 * R2
         Y2_25  = 0.25 * Y2

         IF (WINDOW%same_range) THEN
            NSEG = WINDOW%nseg
            SEG_LO = WINDOW%seg_first
            SEG_HI = WINDOW%seg_last
         ELSE
            CALL prop_direction_segments(WINDOW%IDDLOW, WINDOW%IDDTOP, NSEG, SEG_LO, SEG_HI)
         END IF

         DO_GSE = WAVAGE.GT.0.0

!        Cartesian fast path without GSE diffusion: all 11 stencil direction
!        weights are scalar multiples of two base projections EX1 and EX2,
!        eliminating register spills and fusing both ITERMX==1 and ITERMX>1
!        without TMP_FXY2. Both KEEP_TRAN=.FALSE. and KEEP_TRAN=.TRUE. use
!        this exact same arithmetic so requesting transport budgets cannot
!        change the wave field.
         IF (KSPHER.EQ.0 .AND. .NOT.DO_GSE) THEN
            DO ISEG = 1, NSEG
               !$OMP SIMD
               DO ID = SEG_LO(ISEG), SEG_HI(ISEG)
                  EX1(ID) = R1 * SPCDIR(ID,2) + Y1 * SPCDIR(ID,3)
                  EX2(ID) = R2 * SPCDIR(ID,2) + Y2 * SPCDIR(ID,3)
                  E12(ID) = 0.83333 * (EX1(ID) + EX2(ID))
               END DO
            END DO
            IF (ICUR.EQ.0) THEN
               BLOCK
                  LOGICAL :: ALL_WET
                  ALL_WET = IND1.GT.1 .AND. IND2.GT.1 .AND. IND3.GT.1 .AND. &
                     IND4.GT.1 .AND. IND5.GT.1 .AND. IND6.GT.1 .AND. &
                     IND7.GT.1 .AND. IND8.GT.1 .AND. IND9.GT.1
                  IF (ALL_WET .AND. READ_CACHE .AND. .NOT.KEEP_TRAN) THEN
                     IF (READ_OLD_CACHE) THEN
                        IF (ITERMX.EQ.1) THEN
                           IF (avx2_enabled) THEN
                              CALL sandl_cart_no_cur_avx2( &
                                 MDC, MSC, MCGRD, WINDOW%ISSTOP, NSEG, SEG_LO, SEG_HI, &
                                 IND1, IND2, IND3, IND4, IND5, IND6, IND7, IND8, IND9, &
                                 RDTIM_S, prop_cgo, prop_cgo_old, EX1, EX2, E12, AC1, AC2, AC2, &
                                 IMATRA, IMATDA)
                           ELSE
                              CALL sandl_cart_no_cur_sse2( &
                                 MDC, MSC, MCGRD, WINDOW%ISSTOP, NSEG, SEG_LO, SEG_HI, &
                                 IND1, IND2, IND3, IND4, IND5, IND6, IND7, IND8, IND9, &
                                 RDTIM_S, prop_cgo, prop_cgo_old, EX1, EX2, E12, AC1, AC2, AC2, &
                                 IMATRA, IMATDA)
                           END IF
                        ELSE
                           IF (avx2_enabled) THEN
                              CALL sandl_cart_no_cur_avx2( &
                                 MDC, MSC, MCGRD, WINDOW%ISSTOP, NSEG, SEG_LO, SEG_HI, &
                                 IND1, IND2, IND3, IND4, IND5, IND6, IND7, IND8, IND9, &
                                 RDTIM_S, prop_cgo, prop_cgo_old, EX1, EX2, E12, AC1, AC2, AC1, &
                                 IMATRA, IMATDA)
                           ELSE
                              CALL sandl_cart_no_cur_sse2( &
                                 MDC, MSC, MCGRD, WINDOW%ISSTOP, NSEG, SEG_LO, SEG_HI, &
                                 IND1, IND2, IND3, IND4, IND5, IND6, IND7, IND8, IND9, &
                                 RDTIM_S, prop_cgo, prop_cgo_old, EX1, EX2, E12, AC1, AC2, AC1, &
                                 IMATRA, IMATDA)
                           END IF
                        END IF
                     ELSE IF (ITERMX.EQ.1) THEN
                        IF (avx2_enabled) THEN
                           CALL sandl_cart_no_cur_avx2( &
                              MDC, MSC, MCGRD, WINDOW%ISSTOP, NSEG, SEG_LO, SEG_HI, &
                              IND1, IND2, IND3, IND4, IND5, IND6, IND7, IND8, IND9, &
                              RDTIM_S, prop_cgo, prop_cgo, EX1, EX2, E12, AC1, AC2, AC2, &
                              IMATRA, IMATDA)
                        ELSE
                           CALL sandl_cart_no_cur_sse2( &
                              MDC, MSC, MCGRD, WINDOW%ISSTOP, NSEG, SEG_LO, SEG_HI, &
                              IND1, IND2, IND3, IND4, IND5, IND6, IND7, IND8, IND9, &
                              RDTIM_S, prop_cgo, prop_cgo, EX1, EX2, E12, AC1, AC2, AC2, &
                              IMATRA, IMATDA)
                        END IF
                     ELSE
                        IF (avx2_enabled) THEN
                           CALL sandl_cart_no_cur_avx2( &
                              MDC, MSC, MCGRD, WINDOW%ISSTOP, NSEG, SEG_LO, SEG_HI, &
                              IND1, IND2, IND3, IND4, IND5, IND6, IND7, IND8, IND9, &
                              RDTIM_S, prop_cgo, prop_cgo, EX1, EX2, E12, AC1, AC2, AC1, &
                              IMATRA, IMATDA)
                        ELSE
                           CALL sandl_cart_no_cur_sse2( &
                              MDC, MSC, MCGRD, WINDOW%ISSTOP, NSEG, SEG_LO, SEG_HI, &
                              IND1, IND2, IND3, IND4, IND5, IND6, IND7, IND8, IND9, &
                              RDTIM_S, prop_cgo, prop_cgo, EX1, EX2, E12, AC1, AC2, AC1, &
                              IMATRA, IMATDA)
                        END IF
                     END IF
                  ELSE
                     DO ISEG = 1, NSEG
                        DO IS = 1, WINDOW%ISSTOP
                           IF (READ_CACHE) THEN
                              C1 = MERGE(0., prop_cgo(IS,IND1), IND1.LE.1)
                              C2 = MERGE(0., prop_cgo(IS,IND2), IND2.LE.1)
                              C3 = MERGE(0., prop_cgo(IS,IND3), IND3.LE.1)
                              C6 = MERGE(0., prop_cgo(IS,IND6), IND6.LE.1)
                              C7 = MERGE(0., prop_cgo(IS,IND7), IND7.LE.1)
                              C8 = MERGE(0., prop_cgo(IS,IND8), IND8.LE.1)
                              C9 = MERGE(0., prop_cgo(IS,IND9), IND9.LE.1)
                              IF (READ_OLD_CACHE) THEN
                                 O2 = MERGE(0., prop_cgo_old(IS,IND2), IND2.LE.1)
                                 O3 = MERGE(0., prop_cgo_old(IS,IND3), IND3.LE.1)
                                 O4 = MERGE(0., prop_cgo_old(IS,IND4), IND4.LE.1)
                                 O5 = MERGE(0., prop_cgo_old(IS,IND5), IND5.LE.1)
                              ELSE
                                 O2 = C2
                                 O3 = C3
                                 O4 = MERGE(0., prop_cgo(IS,IND4), IND4.LE.1)
                                 O5 = MERGE(0., prop_cgo(IS,IND5), IND5.LE.1)
                              END IF
                           ELSE
                              C1 = MERGE(0., CGO(IS,1), IND1.LE.1)
                              C2 = MERGE(0., CGO(IS,2), IND2.LE.1)
                              C3 = MERGE(0., CGO(IS,3), IND3.LE.1)
                              C6 = MERGE(0., CGO(IS,6), IND6.LE.1)
                              C7 = MERGE(0., CGO(IS,7), IND7.LE.1)
                              C8 = MERGE(0., CGO(IS,8), IND8.LE.1)
                              C9 = MERGE(0., CGO(IS,9), IND9.LE.1)
                              O2 = MERGE(0., CGO1(IS,2), IND2.LE.1)
                              O3 = MERGE(0., CGO1(IS,3), IND3.LE.1)
                              O4 = MERGE(0., CGO1(IS,4), IND4.LE.1)
                              O5 = MERGE(0., CGO1(IS,5), IND5.LE.1)
                           END IF
                           C2_E = 1.25 * C2;    C3_E = 1.25 * C3
                           C6_E = 0.5  * C6;    C7_E = 0.5  * C7
                           C8_E = 0.08333 * C8; C9_E = 0.08333 * C9
                           O2_E = 0.25 * O2;    O3_E = 0.25 * O3
                           O4_E = 0.25 * O4;    O5_E = 0.25 * O5
                           IF (KEEP_TRAN) THEN
                              IF (ITERMX.EQ.1) THEN
                                 !$OMP SIMD PRIVATE(FX1_A, FX2_A, FXY1, FXY2, ACOLD)
                                 DO ID = SEG_LO(ISEG), SEG_HI(ISEG)
                                    FX1_A = C2_E*AC2(ID,IS,IND2) - C6_E*AC2(ID,IS,IND6) + C8_E*AC2(ID,IS,IND8) &
                                       + O2_E*AC1(ID,IS,IND2) - O5_E*AC1(ID,IS,IND5)
                                    FX2_A = C3_E*AC2(ID,IS,IND3) - C7_E*AC2(ID,IS,IND7) + C9_E*AC2(ID,IS,IND9) &
                                       + O3_E*AC1(ID,IS,IND3) - O4_E*AC1(ID,IS,IND4)
                                    FXY1 = C1 * E12(ID)
                                    FXY2 = FX1_A * EX1(ID) + FX2_A * EX2(ID)
                                    ACOLD = AC2(ID,IS,IND1)
                                    IMATRA(ID,IS) = (IMATRA(ID,IS) + FXY2) + ACOLD*RDTIM_S
                                    IMATDA(ID,IS) = (IMATDA(ID,IS) + FXY1) + RDTIM_S
                                    TRAC0(ID,IS,1) = (TRAC0(ID,IS,1) - FXY2) - ACOLD*RDTIM_S
                                    TRAC1(ID,IS,1) = (TRAC1(ID,IS,1) + FXY1) + RDTIM_S
                                 END DO
                              ELSE
                                 !$OMP SIMD PRIVATE(FX1_A, FX2_A, FXY1, FXY2, ACOLD)
                                 DO ID = SEG_LO(ISEG), SEG_HI(ISEG)
                                    FX1_A = C2_E*AC2(ID,IS,IND2) - C6_E*AC2(ID,IS,IND6) + C8_E*AC2(ID,IS,IND8) &
                                       + O2_E*AC1(ID,IS,IND2) - O5_E*AC1(ID,IS,IND5)
                                    FX2_A = C3_E*AC2(ID,IS,IND3) - C7_E*AC2(ID,IS,IND7) + C9_E*AC2(ID,IS,IND9) &
                                       + O3_E*AC1(ID,IS,IND3) - O4_E*AC1(ID,IS,IND4)
                                    FXY1 = C1 * E12(ID)
                                    FXY2 = FX1_A * EX1(ID) + FX2_A * EX2(ID)
                                    ACOLD = AC1(ID,IS,IND1)
                                    IMATRA(ID,IS) = (IMATRA(ID,IS) + FXY2) + ACOLD*RDTIM_S
                                    IMATDA(ID,IS) = (IMATDA(ID,IS) + FXY1) + RDTIM_S
                                    TRAC0(ID,IS,1) = (TRAC0(ID,IS,1) - FXY2) - ACOLD*RDTIM_S
                                    TRAC1(ID,IS,1) = (TRAC1(ID,IS,1) + FXY1) + RDTIM_S
                                 END DO
                              END IF
                           ELSE IF (ITERMX.EQ.1) THEN
                              !$OMP SIMD PRIVATE(FX1_A, FX2_A, FXY1, FXY2)
                              DO ID = SEG_LO(ISEG), SEG_HI(ISEG)
                                 FX1_A = C2_E*AC2(ID,IS,IND2) - C6_E*AC2(ID,IS,IND6) + C8_E*AC2(ID,IS,IND8) &
                                    + O2_E*AC1(ID,IS,IND2) - O5_E*AC1(ID,IS,IND5)
                                 FX2_A = C3_E*AC2(ID,IS,IND3) - C7_E*AC2(ID,IS,IND7) + C9_E*AC2(ID,IS,IND9) &
                                    + O3_E*AC1(ID,IS,IND3) - O4_E*AC1(ID,IS,IND4)
                                 FXY1 = C1 * E12(ID)
                                 FXY2 = FX1_A * EX1(ID) + FX2_A * EX2(ID)
                                 IMATRA(ID,IS) = (IMATRA(ID,IS) + FXY2) + AC2(ID,IS,IND1)*RDTIM_S
                                 IMATDA(ID,IS) = (IMATDA(ID,IS) + FXY1) + RDTIM_S
                              END DO
                           ELSE
                              !$OMP SIMD PRIVATE(FX1_A, FX2_A, FXY1, FXY2)
                              DO ID = SEG_LO(ISEG), SEG_HI(ISEG)
                                 FX1_A = C2_E*AC2(ID,IS,IND2) - C6_E*AC2(ID,IS,IND6) + C8_E*AC2(ID,IS,IND8) &
                                    + O2_E*AC1(ID,IS,IND2) - O5_E*AC1(ID,IS,IND5)
                                 FX2_A = C3_E*AC2(ID,IS,IND3) - C7_E*AC2(ID,IS,IND7) + C9_E*AC2(ID,IS,IND9) &
                                    + O3_E*AC1(ID,IS,IND3) - O4_E*AC1(ID,IS,IND4)
                                 FXY1 = C1 * E12(ID)
                                 FXY2 = FX1_A * EX1(ID) + FX2_A * EX2(ID)
                                 IMATRA(ID,IS) = (IMATRA(ID,IS) + FXY2) + AC1(ID,IS,IND1)*RDTIM_S
                                 IMATDA(ID,IS) = (IMATDA(ID,IS) + FXY1) + RDTIM_S
                              END DO
                           END IF
                        END DO
                     END DO
                  END IF
               END BLOCK
            ELSE
               BLOCK
                  LOGICAL :: ALL_WET_C
                  REAL :: T2, T6, T8, S2, S5, T3, T7, T9, S3, S4
                  ALL_WET_C = IND1.GT.1 .AND. IND2.GT.1 .AND. IND3.GT.1 .AND. &
                     IND4.GT.1 .AND. IND5.GT.1 .AND. IND6.GT.1 .AND. &
                     IND7.GT.1 .AND. IND8.GT.1 .AND. IND9.GT.1
                  IF (ALL_WET_C) THEN
                     UX_1 = UX2(IND1); UY_1 = UY2(IND1)
                     UX_2 = UX2(IND2); UY_2 = UY2(IND2)
                     UX_3 = UX2(IND3); UY_3 = UY2(IND3)
                     UX_6 = UX2(IND6); UY_6 = UY2(IND6)
                     UX_7 = UX2(IND7); UY_7 = UY2(IND7)
                     UX_8 = UX2(IND8); UY_8 = UY2(IND8)
                     UX_9 = UX2(IND9); UY_9 = UY2(IND9)
                     VX_2 = UX1(IND2); VY_2 = UY1(IND2)
                     VX_3 = UX1(IND3); VY_3 = UY1(IND3)
                     VX_4 = UX1(IND4); VY_4 = UY1(IND4)
                     VX_5 = UX1(IND5); VY_5 = UY1(IND5)
                  ELSE
                     UX_1 = MERGE(0., UX2(IND1), IND1.LE.1); UY_1 = MERGE(0., UY2(IND1), IND1.LE.1)
                     UX_2 = MERGE(0., UX2(IND2), IND2.LE.1); UY_2 = MERGE(0., UY2(IND2), IND2.LE.1)
                     UX_3 = MERGE(0., UX2(IND3), IND3.LE.1); UY_3 = MERGE(0., UY2(IND3), IND3.LE.1)
                     UX_6 = MERGE(0., UX2(IND6), IND6.LE.1); UY_6 = MERGE(0., UY2(IND6), IND6.LE.1)
                     UX_7 = MERGE(0., UX2(IND7), IND7.LE.1); UY_7 = MERGE(0., UY2(IND7), IND7.LE.1)
                     UX_8 = MERGE(0., UX2(IND8), IND8.LE.1); UY_8 = MERGE(0., UY2(IND8), IND8.LE.1)
                     UX_9 = MERGE(0., UX2(IND9), IND9.LE.1); UY_9 = MERGE(0., UY2(IND9), IND9.LE.1)
                     VX_2 = MERGE(0., UX1(IND2), IND2.LE.1); VY_2 = MERGE(0., UY1(IND2), IND2.LE.1)
                     VX_3 = MERGE(0., UX1(IND3), IND3.LE.1); VY_3 = MERGE(0., UY1(IND3), IND3.LE.1)
                     VX_4 = MERGE(0., UX1(IND4), IND4.LE.1); VY_4 = MERGE(0., UY1(IND4), IND4.LE.1)
                     VX_5 = MERGE(0., UX1(IND5), IND5.LE.1); VY_5 = MERGE(0., UY1(IND5), IND5.LE.1)
                  END IF
                  U1_P  = R12    * UX_1 + Y12    * UY_1
                  U2_P  = R1_125 * UX_2 + Y1_125 * UY_2
                  U3_P  = R2_125 * UX_3 + Y2_125 * UY_3
                  U6_P  = R1_05  * UX_6 + Y1_05  * UY_6
                  U7_P  = R2_05  * UX_7 + Y2_05  * UY_7
                  U8_P  = R1_08  * UX_8 + Y1_08  * UY_8
                  U9_P  = R2_08  * UX_9 + Y2_08  * UY_9
                  VO2_P = R1_25  * VX_2 + Y1_25  * VY_2
                  VO3_P = R2_25  * VX_3 + Y2_25  * VY_3
                  VO4_P = R2_25  * VX_4 + Y2_25  * VY_4
                  VO5_P = R1_25  * VX_5 + Y1_25  * VY_5
                  USE_SAME_SEG = WINDOW%same_range .AND. WINDOW%ISSTOP.GE.1 .AND. &
                     WINDOW%IDCMIN(1).LE.WINDOW%IDCMAX(1)
                  IF (ALL_WET_C .AND. READ_CACHE) THEN
                     IF (READ_OLD_CACHE) THEN
                        IF (ITERMX.EQ.1) THEN
                           IF (avx2_enabled) THEN
                              CALL sandl_cart_cur_avx2(MDC, MSC, MCGRD, WINDOW%ISSTOP, USE_SAME_SEG, &
                                 NSEG, SEG_LO, SEG_HI, WINDOW%IDCMIN, WINDOW%IDCMAX, &
                                 IND1, IND2, IND3, IND4, IND5, IND6, IND7, IND8, IND9, RDTIM_S, &
                                 U1_P, U2_P, U3_P, U6_P, U7_P, U8_P, U9_P, VO2_P, VO3_P, VO4_P, VO5_P, &
                                 prop_cgo, prop_cgo_old, EX1(1:MDC), EX2(1:MDC), E12(1:MDC), &
                                 AC1, AC2, AC2, IMATRA, IMATDA)
                           ELSE
                              CALL sandl_cart_cur_sse2(MDC, MSC, MCGRD, WINDOW%ISSTOP, USE_SAME_SEG, &
                                 NSEG, SEG_LO, SEG_HI, WINDOW%IDCMIN, WINDOW%IDCMAX, &
                                 IND1, IND2, IND3, IND4, IND5, IND6, IND7, IND8, IND9, RDTIM_S, &
                                 U1_P, U2_P, U3_P, U6_P, U7_P, U8_P, U9_P, VO2_P, VO3_P, VO4_P, VO5_P, &
                                 prop_cgo, prop_cgo_old, EX1(1:MDC), EX2(1:MDC), E12(1:MDC), &
                                 AC1, AC2, AC2, IMATRA, IMATDA)
                           END IF
                        ELSE
                           IF (avx2_enabled) THEN
                              CALL sandl_cart_cur_avx2(MDC, MSC, MCGRD, WINDOW%ISSTOP, USE_SAME_SEG, &
                                 NSEG, SEG_LO, SEG_HI, WINDOW%IDCMIN, WINDOW%IDCMAX, &
                                 IND1, IND2, IND3, IND4, IND5, IND6, IND7, IND8, IND9, RDTIM_S, &
                                 U1_P, U2_P, U3_P, U6_P, U7_P, U8_P, U9_P, VO2_P, VO3_P, VO4_P, VO5_P, &
                                 prop_cgo, prop_cgo_old, EX1(1:MDC), EX2(1:MDC), E12(1:MDC), &
                                 AC1, AC2, AC1, IMATRA, IMATDA)
                           ELSE
                              CALL sandl_cart_cur_sse2(MDC, MSC, MCGRD, WINDOW%ISSTOP, USE_SAME_SEG, &
                                 NSEG, SEG_LO, SEG_HI, WINDOW%IDCMIN, WINDOW%IDCMAX, &
                                 IND1, IND2, IND3, IND4, IND5, IND6, IND7, IND8, IND9, RDTIM_S, &
                                 U1_P, U2_P, U3_P, U6_P, U7_P, U8_P, U9_P, VO2_P, VO3_P, VO4_P, VO5_P, &
                                 prop_cgo, prop_cgo_old, EX1(1:MDC), EX2(1:MDC), E12(1:MDC), &
                                 AC1, AC2, AC1, IMATRA, IMATDA)
                           END IF
                        END IF
                     ELSE IF (ITERMX.EQ.1) THEN
                        IF (avx2_enabled) THEN
                           CALL sandl_cart_cur_avx2(MDC, MSC, MCGRD, WINDOW%ISSTOP, USE_SAME_SEG, &
                              NSEG, SEG_LO, SEG_HI, WINDOW%IDCMIN, WINDOW%IDCMAX, &
                              IND1, IND2, IND3, IND4, IND5, IND6, IND7, IND8, IND9, RDTIM_S, &
                              U1_P, U2_P, U3_P, U6_P, U7_P, U8_P, U9_P, VO2_P, VO3_P, VO4_P, VO5_P, &
                              prop_cgo, prop_cgo, EX1(1:MDC), EX2(1:MDC), E12(1:MDC), &
                              AC1, AC2, AC2, IMATRA, IMATDA)
                        ELSE
                           CALL sandl_cart_cur_sse2(MDC, MSC, MCGRD, WINDOW%ISSTOP, USE_SAME_SEG, &
                              NSEG, SEG_LO, SEG_HI, WINDOW%IDCMIN, WINDOW%IDCMAX, &
                              IND1, IND2, IND3, IND4, IND5, IND6, IND7, IND8, IND9, RDTIM_S, &
                              U1_P, U2_P, U3_P, U6_P, U7_P, U8_P, U9_P, VO2_P, VO3_P, VO4_P, VO5_P, &
                              prop_cgo, prop_cgo, EX1(1:MDC), EX2(1:MDC), E12(1:MDC), &
                              AC1, AC2, AC2, IMATRA, IMATDA)
                        END IF
                     ELSE
                        IF (avx2_enabled) THEN
                           CALL sandl_cart_cur_avx2(MDC, MSC, MCGRD, WINDOW%ISSTOP, USE_SAME_SEG, &
                              NSEG, SEG_LO, SEG_HI, WINDOW%IDCMIN, WINDOW%IDCMAX, &
                              IND1, IND2, IND3, IND4, IND5, IND6, IND7, IND8, IND9, RDTIM_S, &
                              U1_P, U2_P, U3_P, U6_P, U7_P, U8_P, U9_P, VO2_P, VO3_P, VO4_P, VO5_P, &
                              prop_cgo, prop_cgo, EX1(1:MDC), EX2(1:MDC), E12(1:MDC), &
                              AC1, AC2, AC1, IMATRA, IMATDA)
                        ELSE
                           CALL sandl_cart_cur_sse2(MDC, MSC, MCGRD, WINDOW%ISSTOP, USE_SAME_SEG, &
                              NSEG, SEG_LO, SEG_HI, WINDOW%IDCMIN, WINDOW%IDCMAX, &
                              IND1, IND2, IND3, IND4, IND5, IND6, IND7, IND8, IND9, RDTIM_S, &
                              U1_P, U2_P, U3_P, U6_P, U7_P, U8_P, U9_P, VO2_P, VO3_P, VO4_P, VO5_P, &
                              prop_cgo, prop_cgo, EX1(1:MDC), EX2(1:MDC), E12(1:MDC), &
                              AC1, AC2, AC1, IMATRA, IMATDA)
                        END IF
                     END IF
                  ELSE
                     IF (USE_SAME_SEG) THEN
                        NSEG_IS = NSEG
                        SEG_LO_IS(1:NSEG) = SEG_LO(1:NSEG)
                        SEG_HI_IS(1:NSEG) = SEG_HI(1:NSEG)
                     END IF
                     PREV_DLO = 99999
                     PREV_DHI = -99999
                     DO IS = 1, WINDOW%ISSTOP
                        IF (.NOT.USE_SAME_SEG) THEN
                           DLO_IS = WINDOW%IDCMIN(IS)
                           DHI_IS = WINDOW%IDCMAX(IS)
                           IF (DLO_IS.GT.DHI_IS) CYCLE
                           IF (DLO_IS.NE.PREV_DLO .OR. DHI_IS.NE.PREV_DHI) THEN
                              CALL prop_direction_segments(DLO_IS, DHI_IS, NSEG_IS, SEG_LO_IS, SEG_HI_IS)
                              PREV_DLO = DLO_IS
                              PREV_DHI = DHI_IS
                           END IF
                        END IF
                        IF (ALL_WET_C .AND. READ_CACHE) THEN
                           C1 = prop_cgo(IS,IND1)
                           C2 = prop_cgo(IS,IND2)
                           C3 = prop_cgo(IS,IND3)
                           C6 = prop_cgo(IS,IND6)
                           C7 = prop_cgo(IS,IND7)
                           C8 = prop_cgo(IS,IND8)
                           C9 = prop_cgo(IS,IND9)
                           IF (READ_OLD_CACHE) THEN
                              O2 = prop_cgo_old(IS,IND2)
                              O3 = prop_cgo_old(IS,IND3)
                              O4 = prop_cgo_old(IS,IND4)
                              O5 = prop_cgo_old(IS,IND5)
                           ELSE
                              O2 = C2
                              O3 = C3
                              O4 = prop_cgo(IS,IND4)
                              O5 = prop_cgo(IS,IND5)
                           END IF
                        ELSE IF (READ_CACHE) THEN
                           C1 = MERGE(0., prop_cgo(IS,IND1), IND1.LE.1)
                           C2 = MERGE(0., prop_cgo(IS,IND2), IND2.LE.1)
                           C3 = MERGE(0., prop_cgo(IS,IND3), IND3.LE.1)
                           C6 = MERGE(0., prop_cgo(IS,IND6), IND6.LE.1)
                           C7 = MERGE(0., prop_cgo(IS,IND7), IND7.LE.1)
                           C8 = MERGE(0., prop_cgo(IS,IND8), IND8.LE.1)
                           C9 = MERGE(0., prop_cgo(IS,IND9), IND9.LE.1)
                           IF (READ_OLD_CACHE) THEN
                              O2 = MERGE(0., prop_cgo_old(IS,IND2), IND2.LE.1)
                              O3 = MERGE(0., prop_cgo_old(IS,IND3), IND3.LE.1)
                              O4 = MERGE(0., prop_cgo_old(IS,IND4), IND4.LE.1)
                              O5 = MERGE(0., prop_cgo_old(IS,IND5), IND5.LE.1)
                           ELSE
                              O2 = C2
                              O3 = C3
                              O4 = MERGE(0., prop_cgo(IS,IND4), IND4.LE.1)
                              O5 = MERGE(0., prop_cgo(IS,IND5), IND5.LE.1)
                           END IF
                        ELSE
                           C1 = MERGE(0., CGO(IS,1), IND1.LE.1)
                           C2 = MERGE(0., CGO(IS,2), IND2.LE.1)
                           C3 = MERGE(0., CGO(IS,3), IND3.LE.1)
                           C6 = MERGE(0., CGO(IS,6), IND6.LE.1)
                           C7 = MERGE(0., CGO(IS,7), IND7.LE.1)
                           C8 = MERGE(0., CGO(IS,8), IND8.LE.1)
                           C9 = MERGE(0., CGO(IS,9), IND9.LE.1)
                           O2 = MERGE(0., CGO1(IS,2), IND2.LE.1)
                           O3 = MERGE(0., CGO1(IS,3), IND3.LE.1)
                           O4 = MERGE(0., CGO1(IS,4), IND4.LE.1)
                           O5 = MERGE(0., CGO1(IS,5), IND5.LE.1)
                        END IF
                        C2_E = 1.25 * C2;    C3_E = 1.25 * C3
                        C6_E = 0.5  * C6;    C7_E = 0.5  * C7
                        C8_E = 0.08333 * C8; C9_E = 0.08333 * C9
                        O2_E = 0.25 * O2;    O3_E = 0.25 * O3
                        O4_E = 0.25 * O4;    O5_E = 0.25 * O5
!                    Split the 10-neighbour stencil into two axis passes (5
!                    neighbours each) via L1-resident TMP_FXY2 so all loop-
!                    invariant coefficients stay in XMM registers without
!                    stack spills.
                        IF (ITERMX.EQ.1) THEN
                           DO ISEG = 1, NSEG_IS
                              !$OMP SIMD PRIVATE(T2, T6, T8, S2, S5, FX1_A, FU_A)
                              DO ID = SEG_LO_IS(ISEG), SEG_HI_IS(ISEG)
                                 T2 = AC2(ID,IS,IND2)
                                 T6 = AC2(ID,IS,IND6)
                                 T8 = AC2(ID,IS,IND8)
                                 S2 = AC1(ID,IS,IND2)
                                 S5 = AC1(ID,IS,IND5)
                                 FX1_A = C2_E*T2 - C6_E*T6 + C8_E*T8 + O2_E*S2 - O5_E*S5
                                 FU_A  = U2_P*T2 - U6_P*T6 + U8_P*T8 + VO2_P*S2 - VO5_P*S5
                                 TMP_FXY2(ID) = FX1_A * EX1(ID) + FU_A
                              END DO
                              !$OMP SIMD PRIVATE(T3, T7, T9, S3, S4, FX2_A, FU_A, FXY2)
                              DO ID = SEG_LO_IS(ISEG), SEG_HI_IS(ISEG)
                                 T3 = AC2(ID,IS,IND3)
                                 T7 = AC2(ID,IS,IND7)
                                 T9 = AC2(ID,IS,IND9)
                                 S3 = AC1(ID,IS,IND3)
                                 S4 = AC1(ID,IS,IND4)
                                 FX2_A = C3_E*T3 - C7_E*T7 + C9_E*T9 + O3_E*S3 - O4_E*S4
                                 FU_A  = U3_P*T3 - U7_P*T7 + U9_P*T9 + VO3_P*S3 - VO4_P*S4
                                 FXY2  = TMP_FXY2(ID) + (FX2_A * EX2(ID) + FU_A)
                                 IMATRA(ID,IS) = (IMATRA(ID,IS) + FXY2) + AC2(ID,IS,IND1)*RDTIM_S
                              END DO
                              !$OMP SIMD PRIVATE(FXY1)
                              DO ID = SEG_LO_IS(ISEG), SEG_HI_IS(ISEG)
                                 FXY1 = C1 * E12(ID) + U1_P
                                 IMATDA(ID,IS) = (IMATDA(ID,IS) + FXY1) + RDTIM_S
                              END DO
                           END DO
                        ELSE
                           DO ISEG = 1, NSEG_IS
                              !$OMP SIMD PRIVATE(T2, T6, T8, S2, S5, FX1_A, FU_A)
                              DO ID = SEG_LO_IS(ISEG), SEG_HI_IS(ISEG)
                                 T2 = AC2(ID,IS,IND2)
                                 T6 = AC2(ID,IS,IND6)
                                 T8 = AC2(ID,IS,IND8)
                                 S2 = AC1(ID,IS,IND2)
                                 S5 = AC1(ID,IS,IND5)
                                 FX1_A = C2_E*T2 - C6_E*T6 + C8_E*T8 + O2_E*S2 - O5_E*S5
                                 FU_A  = U2_P*T2 - U6_P*T6 + U8_P*T8 + VO2_P*S2 - VO5_P*S5
                                 TMP_FXY2(ID) = FX1_A * EX1(ID) + FU_A
                              END DO
                              !$OMP SIMD PRIVATE(T3, T7, T9, S3, S4, FX2_A, FU_A, FXY2)
                              DO ID = SEG_LO_IS(ISEG), SEG_HI_IS(ISEG)
                                 T3 = AC2(ID,IS,IND3)
                                 T7 = AC2(ID,IS,IND7)
                                 T9 = AC2(ID,IS,IND9)
                                 S3 = AC1(ID,IS,IND3)
                                 S4 = AC1(ID,IS,IND4)
                                 FX2_A = C3_E*T3 - C7_E*T7 + C9_E*T9 + O3_E*S3 - O4_E*S4
                                 FU_A  = U3_P*T3 - U7_P*T7 + U9_P*T9 + VO3_P*S3 - VO4_P*S4
                                 FXY2  = TMP_FXY2(ID) + (FX2_A * EX2(ID) + FU_A)
                                 IMATRA(ID,IS) = (IMATRA(ID,IS) + FXY2) + AC1(ID,IS,IND1)*RDTIM_S
                              END DO
                              !$OMP SIMD PRIVATE(FXY1)
                              DO ID = SEG_LO_IS(ISEG), SEG_HI_IS(ISEG)
                                 FXY1 = C1 * E12(ID) + U1_P
                                 IMATDA(ID,IS) = (IMATDA(ID,IS) + FXY1) + RDTIM_S
                              END DO
                           END DO
                        END IF
                     END DO
                  END IF
               END BLOCK
            END IF
            RETURN
         END IF
         IF (MDC.LE.40) THEN
            CALL SANDL_SPHER_GSE(WINDOW, CGO, AC2, AC1, IMATRA, IMATDA, RDX, RDY, SPCDIR, &
               TRAC0, TRAC1, st_kc, st_cos, KEEP_TRAN, RDTIM_S, READ_CACHE, READ_OLD_CACHE, &
               DO_GSE, NSEG, SEG_LO, SEG_HI, CGO1, UX1, UY1, UX2, UY2)
            RETURN
         END IF
      END BLOCK
   END IF

   do IS = 1, WINDOW%ISSTOP

      do IDDUM = WINDOW%IDCMIN(IS), WINDOW%IDCMAX(IS)
         ID = IDDUM
         IF (ID.LT.1) ID = ID + MDC
         IF (ID.GT.MDC) ID = ID - MDC

         IF (WAVAGE.GT.0.) THEN
!           calculate DSS,DXX,DXY for the central grid point (IC=1)       33.08
!           we need DCG first. we calculate DCG (delta of Cg)             33.08
            IC = 1
            IF (IS.EQ.1) THEN
               DCG = ABS(CGO(IS+1,IC)-CGO(IS,IC))

            ELSE IF (IS.EQ.WINDOW%ISSTOP) THEN
               DCG = ABS(CGO(IS,IC)-CGO(IS-1,IC))

            ELSE
               DCG = 0.5 * ABS(CGO(IS+1,IC)-CGO(IS-1,IC))
            END IF
!           we obtain DSS etc. by using the wave age                      33.08
            DSS = DCG**2*WAVAGE/12.
            DNN = (CGO(IS,IC)*DDIR)**2 * WAVAGE/12.
!           we obtain DXX etc. by multiplication with Cos(theta)^2 etc.   33.08
            DXX = DSS*SPCDIR(ID,4) + DNN*SPCDIR(ID,6)
            DYY = DSS*SPCDIR(ID,6) + DNN*SPCDIR(ID,4)
            DXY = (DSS-DNN)*SPCDIR(ID,5)
         END IF

!         the unknown, diagonal part:                                     33.08

         FXY1 = 0.83333*(RDX(1)+RDX(2)) * CAX(ID,IS,1) &
            + 0.83333*(RDY(1)+RDY(2)) * CAY(ID,IS,1)
         IF (KSPHER.EQ.0) THEN
!           Cartesian coordinates
!
!           the known, rhs part                                           33.08
!
!
!         To avoid violation of the ANSI standard this statement is split 40.02

            FXY2 = &
               +1.25   * RDX(1) * CAX(ID,IS,2) * AC2(ID,IS,IND2) &
               +1.25   * RDY(1) * CAY(ID,IS,2) * AC2(ID,IS,IND2) &
               +1.25   * RDX(2) * CAX(ID,IS,3) * AC2(ID,IS,IND3) &
               +1.25   * RDY(2) * CAY(ID,IS,3) * AC2(ID,IS,IND3) &
               -0.5    * RDX(1) * CAX(ID,IS,6) * AC2(ID,IS,IND6) &
               -0.5    * RDY(1) * CAY(ID,IS,6) * AC2(ID,IS,IND6) &
               -0.5    * RDX(2) * CAX(ID,IS,7) * AC2(ID,IS,IND7) &
               -0.5    * RDY(2) * CAY(ID,IS,7) * AC2(ID,IS,IND7) &
               +0.08333* RDX(1) * CAX(ID,IS,8) * AC2(ID,IS,IND8) &
               +0.08333* RDY(1) * CAY(ID,IS,8) * AC2(ID,IS,IND8) &
               +0.08333* RDX(2) * CAX(ID,IS,9) * AC2(ID,IS,IND9) &
               +0.08333* RDY(2) * CAY(ID,IS,9) * AC2(ID,IS,IND9)
            FXY2 = FXY2 + ( &
               +(0.25*RDX(1)) * (CAX1(ID,IS,2) * AC1(ID,IS,IND2) &
               -                 CAX1(ID,IS,5) * AC1(ID,IS,IND5)) &
               +(0.25*RDY(1)) * (CAY1(ID,IS,2) * AC1(ID,IS,IND2) &
               -                 CAY1(ID,IS,5) * AC1(ID,IS,IND5)) &
               +(0.25*RDX(2)) * (CAX1(ID,IS,3) * AC1(ID,IS,IND3) &
               -                 CAX1(ID,IS,4) * AC1(ID,IS,IND4)) &
               +(0.25*RDY(2)) * (CAY1(ID,IS,3) * AC1(ID,IS,IND3) &
               -                 CAY1(ID,IS,4) * AC1(ID,IS,IND4)) )
         ELSE
!           spherical coordinates

            FXY2 = &
               1.25   * RDX(1)*CAX(ID,IS,2)*AC2(ID,IS,IND2) &
               +1.25   * RDX(2)*CAX(ID,IS,3)*AC2(ID,IS,IND3) &
               -0.5    * RDX(1)*CAX(ID,IS,6)*AC2(ID,IS,IND6) &
               -0.5    * RDX(2)*CAX(ID,IS,7)*AC2(ID,IS,IND7) &
               +0.08333* RDX(1)*CAX(ID,IS,8)*AC2(ID,IS,IND8) &
               +0.08333* RDX(2)*CAX(ID,IS,9)*AC2(ID,IS,IND9) &
               +(0.25*RDX(1))*(CAX1(ID,IS,2)*AC1(ID,IS,IND2) &
               -               CAX1(ID,IS,5)*AC1(ID,IS,IND5)) &
               +(0.25*RDX(2))*(CAX1(ID,IS,3)*AC1(ID,IS,IND3) &
               -               CAX1(ID,IS,4)*AC1(ID,IS,IND4))
            FXY2 = FXY2 + ( &
               +1.25   * RDY(1)*CAY(ID,IS,2)*AC2(ID,IS,IND2)*st_cos(2) &
               +1.25   * RDY(2)*CAY(ID,IS,3)*AC2(ID,IS,IND3)*st_cos(3) &
               -0.5    * RDY(1)*CAY(ID,IS,6)*AC2(ID,IS,IND6)*st_cos(6) &
               -0.5    * RDY(2)*CAY(ID,IS,7)*AC2(ID,IS,IND7)*st_cos(7) &
               +0.08333* RDY(1)*CAY(ID,IS,8)*AC2(ID,IS,IND8)*st_cos(8) &
               +0.08333* RDY(2)*CAY(ID,IS,9)*AC2(ID,IS,IND9)*st_cos(9) &
               +(0.25*RDY(1))*(CAY1(ID,IS,2)*AC1(ID,IS,IND2)*st_cos(2) &
               -               CAY1(ID,IS,5)*AC1(ID,IS,IND5)*st_cos(5)) &
               +(0.25*RDY(2))*(CAY1(ID,IS,3)*AC1(ID,IS,IND3)*st_cos(3) &
               -               CAY1(ID,IS,4)*AC1(ID,IS,IND4)*st_cos(4)) &
               ) / st_cos(1)
         ENDIF

         IF (WAVAGE.GT.0.0) THEN ! add the anti-GSE stuff
            D11AC = AC1(ID,IS,IND5) - 2.*AC1(ID,IS,IND1) + &
               AC1(ID,IS,IND2)
!           old method
!           D12AC = AC1(ID,IS,IND1) - AC1(ID,IS,IND2) -                   33.08
!    &              AC1(ID,IS,IND3) + AC1(ID,IS,IND10)                    33.08
!           new method
            D12AC = 0.25*(AC1(ID,IS,IND12) - AC1(ID,IS,IND11) &
               -AC1(ID,IS,IND13) + AC1(ID,IS,IND10))
            D22AC = AC1(ID,IS,IND4) - 2.*AC1(ID,IS,IND1) + &
               AC1(ID,IS,IND3)
            FXY2 = FXY2 + &
               DXX * (RDX(1)*RDX(1)*D11AC + 2.*RDX(1)*RDX(2)*D12AC + &
               RDX(2)*RDX(2)*D22AC) + &
               2.*DXY * (RDX(1)*RDY(1)*D11AC + RDX(2)*RDY(2)*D22AC + &
               (RDX(1)*RDY(2)+RDX(2)*RDY(1))*D12AC) + &
               DYY * (RDY(1)*RDY(1)*D11AC + 2.*RDY(1)*RDY(2)*D12AC + &
               RDY(2)*RDY(2)*D22AC)
            IF (ITEST.GE.120 .AND. TESTFL) WRITE (PRTEST, "(1X, 2I4, 1X, 2E12.4, 1X, 3E12.4, 1X, 4E12.4)") &
               ID, IS, DSS, DNN, DXX, DXY, DYY, D11AC, D12AC, D22AC
         END IF

!         *** the term FXY2 is known, store in IMATRA ***
!         *** the term FXY1 is unknown, store in IMATDA ***
!
!         This business of doing rollback regardless of ITERMX is an      40.08
!         artifact and has been removed.                                  40.08
         IF (ITERMX.EQ.1) THEN
            ACOLD = AC2(ID,IS,st_kc(1))
         ELSE
            ACOLD = AC1(ID,IS,st_kc(1))
         ENDIF
         IMATRA(ID,IS) = IMATRA(ID,IS) + FXY2 + ACOLD*RDTIM_S
         IMATDA(ID,IS) = IMATDA(ID,IS) + FXY1 + RDTIM_S
!         TRACx represent material derivative of action density
         IF (KEEP_TRAN) THEN
            TRAC0(ID,IS,1) = TRAC0(ID,IS,1) - FXY2 - ACOLD*RDTIM_S
            TRAC1(ID,IS,1) = TRAC1(ID,IS,1) + FXY1 + RDTIM_S
         END IF

!         *** test output ***

         IF ( ITEST .GE. 150 .AND. TESTFL ) THEN
            WRITE(PRINTF,"(' - ID FXY1 FXY2 ACOLD:', I4, 3(1X,E12.4))") ID, FXY1, FXY2, ACOLD
         ENDIF

      end do
   end do

   IF (TESTFL .AND. ITEST .GE. 100) THEN
      WRITE(PRINTF,*) '  matrix coefficients at SANDL : '
      WRITE(PRINTF,*) &
         'IS ID IDDUM     IMATDA    IMATRA'
      DO IS = 1, WINDOW%ISSTOP
         DO IDDUM = WINDOW%IDCMIN(IS), WINDOW%IDCMAX(IS)
            ID = IDDUM
            IF (ID.LT.1) ID = ID + MDC
            IF (ID.GT.MDC) ID = ID - MDC
            WRITE(PRINTF,"(3I3,2E12.4)") IS,IDDUM,ID, &
               IMATDA(ID,IS), IMATRA(ID,IS)
         ENDDO
      ENDDO
   END IF
!     End of subroutine SANDL
   RETURN
end subroutine SANDL

subroutine SANDL_SPHER_GSE(WINDOW, CGO, AC2, AC1, IMATRA, IMATDA, RDX, RDY, SPCDIR, &
   TRAC0, TRAC1, st_kc, st_cos, KEEP_TRAN, RDTIM_S, READ_CACHE, READ_OLD_CACHE, &
   DO_GSE, NSEG, SEG_LO, SEG_HI, CGO1, UX1, UY1, UX2, UY2)
   USE m_propcache, ONLY: prop_cgo, prop_cgo_old
   USE swan_stencil, ONLY: MICMAX
   USE swan_physics_selection, ONLY: ICUR
   USE swan_numerics, ONLY: ITERMX
   USE swan_computational_grid, ONLY: MCGRD
   USE swan_spectral_grid, ONLY: MDC, MSC, DDIR, spectral_window_t
   USE swan_propagation_scheme, ONLY: WAVAGE
   USE swan_spherical_geometry, ONLY: KSPHER
   IMPLICIT NONE(TYPE, EXTERNAL)

   TYPE(spectral_window_t), INTENT(IN) :: WINDOW
   INTEGER, INTENT(IN) :: st_kc(MICMAX), NSEG, SEG_LO(2), SEG_HI(2)
   LOGICAL, INTENT(IN) :: KEEP_TRAN, READ_CACHE, READ_OLD_CACHE, DO_GSE
   REAL, INTENT(IN) :: RDTIM_S, CGO(MSC,MICMAX), AC2(MDC,MSC,MCGRD), AC1(MDC,MSC,MCGRD)
   REAL, INTENT(IN) :: RDX(MICMAX), RDY(MICMAX), SPCDIR(MDC,6), st_cos(MICMAX)
   REAL, INTENT(IN) :: CGO1(MSC,MICMAX)
   REAL, INTENT(IN), OPTIONAL :: UX1(MCGRD), UY1(MCGRD), UX2(MCGRD), UY2(MCGRD)
   REAL, INTENT(INOUT) :: IMATRA(MDC,MSC), IMATDA(MDC,MSC)
   REAL, INTENT(INOUT) :: TRAC0(MDC,MSC,*), TRAC1(MDC,MSC,*)

   INTEGER :: IND1, IND2, IND3, IND4, IND5, IND6, IND7, IND8, IND9
   INTEGER :: IND10, IND11, IND12, IND13, IS, ID, ISEG, IS_M
   INTEGER :: NSEG_IS, SEG_LO_IS(2), SEG_HI_IS(2)
   LOGICAL :: USE_SAME_SEG
   REAL :: R1, R2, Y1, Y2, R12, Y12, R1_125, Y1_125, R2_125, Y2_125
   REAL :: R1_05, Y1_05, R2_05, Y2_05, R1_08, Y1_08, R2_08, Y2_08
   REAL :: R1_25, Y1_25, R2_25, Y2_25
   REAL :: Y1_125_2, Y2_125_3, Y1_05_6, Y2_05_7, Y1_08_8, Y2_08_9
   REAL :: Y1_25_2, Y1_25_5, Y2_25_3, Y2_25_4, INV_C1
   REAL :: C1, C2, C3, C6, C7, C8, C9, O2, O3, O4, O5
   REAL :: UX_1, UY_1, UX_2, UY_2, UX_3, UY_3, UX_6, UY_6, UX_7, UY_7, UX_8, UY_8, UX_9, UY_9
   REAL :: VX_2, VY_2, VX_3, VY_3, VX_4, VY_4, VX_5, VY_5
   REAL :: U1_P, U2_P, U3_P, U6_P, U7_P, U8_P, U9_P, VO2_P, VO3_P, VO4_P, VO5_P
   REAL :: R11, R12_G, R22, T11, T12, T22, S11, S12, S22
   REAL :: W1(40), W2(40), W3(40), W6(40), W7(40), W8(40), W9(40)
   REAL :: WOLD2(40), WOLD3(40), WOLD4(40), WOLD5(40), TMP_FXY2(40)
   REAL :: DCG, DSS, DNN, DXX, DYY, DXY, D11AC, D12AC, D22AC, FXY1, FXY2, ACOLD

   IND1  = st_kc(1); IND2  = st_kc(2); IND3  = st_kc(3)
   IND4  = st_kc(4); IND5  = st_kc(5); IND6  = st_kc(6)
   IND7  = st_kc(7); IND8  = st_kc(8); IND9  = st_kc(9)
   IND10 = st_kc(10); IND11 = st_kc(11); IND12 = st_kc(12); IND13 = st_kc(13)

   R1 = RDX(1); R2 = RDX(2); Y1 = RDY(1); Y2 = RDY(2)
   R12 = 0.83333 * (R1 + R2); Y12 = 0.83333 * (Y1 + Y2)
   R1_125 = 1.25 * R1; Y1_125 = 1.25 * Y1
   R2_125 = 1.25 * R2; Y2_125 = 1.25 * Y2
   R1_05  = 0.5 * R1;  Y1_05  = 0.5 * Y1
   R2_05  = 0.5 * R2;  Y2_05  = 0.5 * Y2
   R1_08  = 0.08333 * R1; Y1_08 = 0.08333 * Y1
   R2_08  = 0.08333 * R2; Y2_08 = 0.08333 * Y2
   R1_25  = 0.25 * R1; Y1_25 = 0.25 * Y1
   R2_25  = 0.25 * R2; Y2_25 = 0.25 * Y2
   IF (KSPHER.GT.0) THEN
      INV_C1   = 1. / st_cos(1)
      Y1_125_2 = Y1_125 * MERGE(1., st_cos(2)*INV_C1, IND2.LE.1)
      Y2_125_3 = Y2_125 * MERGE(1., st_cos(3)*INV_C1, IND3.LE.1)
      Y1_05_6  = Y1_05  * MERGE(1., st_cos(6)*INV_C1, IND6.LE.1)
      Y2_05_7  = Y2_05  * MERGE(1., st_cos(7)*INV_C1, IND7.LE.1)
      Y1_08_8  = Y1_08  * MERGE(1., st_cos(8)*INV_C1, IND8.LE.1)
      Y2_08_9  = Y2_08  * MERGE(1., st_cos(9)*INV_C1, IND9.LE.1)
      Y1_25_2  = Y1_25  * MERGE(1., st_cos(2)*INV_C1, IND2.LE.1)
      Y1_25_5  = Y1_25  * MERGE(1., st_cos(5)*INV_C1, IND5.LE.1)
      Y2_25_3  = Y2_25  * MERGE(1., st_cos(3)*INV_C1, IND3.LE.1)
      Y2_25_4  = Y2_25  * MERGE(1., st_cos(4)*INV_C1, IND4.LE.1)
   ELSE
      Y1_125_2 = Y1_125; Y2_125_3 = Y2_125
      Y1_05_6  = Y1_05;  Y2_05_7  = Y2_05
      Y1_08_8  = Y1_08;  Y2_08_9  = Y2_08
      Y1_25_2  = Y1_25;  Y1_25_5  = Y1_25
      Y2_25_3  = Y2_25;  Y2_25_4  = Y2_25
   END IF
   IF (DO_GSE) THEN
      R11 = R1*R1
      R12_G = 2.*R1*R2
      R22 = R2*R2
      T11 = R1*Y1
      T22 = R2*Y2
      T12 = R1*Y2 + R2*Y1
      S11 = Y1*Y1
      S12 = 2.*Y1*Y2
      S22 = Y2*Y2
   ELSE
      R11 = 0.; R12_G = 0.; R22 = 0.
      T11 = 0.; T12 = 0.; T22 = 0.
      S11 = 0.; S12 = 0.; S22 = 0.
   END IF

!        Project the direction-dependent stencil weights once per point across
!        the sweep's direction span (shared by both zero-current and current
!        paths; with a current, the frequency-independent current shifts are
!        also projected once into scalars outside DO IS).
   DO ISEG = 1, NSEG
      !$OMP SIMD
      DO ID = SEG_LO(ISEG), SEG_HI(ISEG)
         W1(ID) = R12 * SPCDIR(ID,2) + Y12 * SPCDIR(ID,3)
         W2(ID) = R1_125 * SPCDIR(ID,2) + Y1_125_2 * SPCDIR(ID,3)
         W3(ID) = R2_125 * SPCDIR(ID,2) + Y2_125_3 * SPCDIR(ID,3)
         W6(ID) = R1_05 * SPCDIR(ID,2) + Y1_05_6 * SPCDIR(ID,3)
         W7(ID) = R2_05 * SPCDIR(ID,2) + Y2_05_7 * SPCDIR(ID,3)
         W8(ID) = R1_08 * SPCDIR(ID,2) + Y1_08_8 * SPCDIR(ID,3)
         W9(ID) = R2_08 * SPCDIR(ID,2) + Y2_08_9 * SPCDIR(ID,3)
         WOLD2(ID) = R1_25 * SPCDIR(ID,2) + Y1_25_2 * SPCDIR(ID,3)
         WOLD3(ID) = R2_25 * SPCDIR(ID,2) + Y2_25_3 * SPCDIR(ID,3)
         WOLD4(ID) = R2_25 * SPCDIR(ID,2) + Y2_25_4 * SPCDIR(ID,3)
         WOLD5(ID) = R1_25 * SPCDIR(ID,2) + Y1_25_5 * SPCDIR(ID,3)
      END DO
   END DO

   IF (ICUR.EQ.0) THEN
      IF (.NOT.DO_GSE .AND. .NOT.KEEP_TRAN .AND. ITERMX.NE.1) THEN
         DO IS = 1, WINDOW%ISSTOP
            IF (READ_CACHE) THEN
               C1 = MERGE(0., prop_cgo(IS,IND1), IND1.LE.1)
               C2 = MERGE(0., prop_cgo(IS,IND2), IND2.LE.1)
               C3 = MERGE(0., prop_cgo(IS,IND3), IND3.LE.1)
               C6 = MERGE(0., prop_cgo(IS,IND6), IND6.LE.1)
               C7 = MERGE(0., prop_cgo(IS,IND7), IND7.LE.1)
               C8 = MERGE(0., prop_cgo(IS,IND8), IND8.LE.1)
               C9 = MERGE(0., prop_cgo(IS,IND9), IND9.LE.1)
               IF (READ_OLD_CACHE) THEN
                  O2 = MERGE(0., prop_cgo_old(IS,IND2), IND2.LE.1)
                  O3 = MERGE(0., prop_cgo_old(IS,IND3), IND3.LE.1)
                  O4 = MERGE(0., prop_cgo_old(IS,IND4), IND4.LE.1)
                  O5 = MERGE(0., prop_cgo_old(IS,IND5), IND5.LE.1)
               ELSE
                  O2 = C2
                  O3 = C3
                  O4 = MERGE(0., prop_cgo(IS,IND4), IND4.LE.1)
                  O5 = MERGE(0., prop_cgo(IS,IND5), IND5.LE.1)
               END IF
            ELSE
               C1 = MERGE(0., CGO(IS,1), IND1.LE.1)
               C2 = MERGE(0., CGO(IS,2), IND2.LE.1)
               C3 = MERGE(0., CGO(IS,3), IND3.LE.1)
               C6 = MERGE(0., CGO(IS,6), IND6.LE.1)
               C7 = MERGE(0., CGO(IS,7), IND7.LE.1)
               C8 = MERGE(0., CGO(IS,8), IND8.LE.1)
               C9 = MERGE(0., CGO(IS,9), IND9.LE.1)
               O2 = MERGE(0., CGO1(IS,2), IND2.LE.1)
               O3 = MERGE(0., CGO1(IS,3), IND3.LE.1)
               O4 = MERGE(0., CGO1(IS,4), IND4.LE.1)
               O5 = MERGE(0., CGO1(IS,5), IND5.LE.1)
            END IF
            DO ISEG = 1, NSEG
               !$OMP SIMD PRIVATE(FXY1, FXY2)
               DO ID = SEG_LO(ISEG), SEG_HI(ISEG)
                  FXY1 = C1 * W1(ID)
                  FXY2 = (C2 * W2(ID) * AC2(ID,IS,IND2) + &
                     C3 * W3(ID) * AC2(ID,IS,IND3) - &
                     C6 * W6(ID) * AC2(ID,IS,IND6) - &
                     C7 * W7(ID) * AC2(ID,IS,IND7) + &
                     C8 * W8(ID) * AC2(ID,IS,IND8) + &
                     C9 * W9(ID) * AC2(ID,IS,IND9)) + ( &
                     O2 * WOLD2(ID) * AC1(ID,IS,IND2) - &
                     O5 * WOLD5(ID) * AC1(ID,IS,IND5) + &
                     O3 * WOLD3(ID) * AC1(ID,IS,IND3) - &
                     O4 * WOLD4(ID) * AC1(ID,IS,IND4) )
                  IMATRA(ID,IS) = (IMATRA(ID,IS) + FXY2) + AC1(ID,IS,IND1)*RDTIM_S
                  IMATDA(ID,IS) = (IMATDA(ID,IS) + FXY1) + RDTIM_S
               END DO
            END DO
         END DO
      ELSE
         DO IS = 1, WINDOW%ISSTOP
            IS_M = MAX(1, IS - 1)
            IF (DO_GSE) THEN
               IF (IS.EQ.1) THEN
                  DCG = ABS(CGO(IS+1,1)-CGO(IS,1))
               ELSE IF (IS.EQ.WINDOW%ISSTOP) THEN
                  DCG = ABS(CGO(IS,1)-CGO(IS_M,1))
               ELSE
                  DCG = 0.5 * ABS(CGO(IS+1,1)-CGO(IS_M,1))
               END IF
               DSS = DCG**2 * WAVAGE / 12.
               DNN = (CGO(IS,1)*DDIR)**2 * WAVAGE / 12.
            END IF
            IF (READ_CACHE) THEN
               C1 = MERGE(0., prop_cgo(IS,IND1), IND1.LE.1)
               C2 = MERGE(0., prop_cgo(IS,IND2), IND2.LE.1)
               C3 = MERGE(0., prop_cgo(IS,IND3), IND3.LE.1)
               C6 = MERGE(0., prop_cgo(IS,IND6), IND6.LE.1)
               C7 = MERGE(0., prop_cgo(IS,IND7), IND7.LE.1)
               C8 = MERGE(0., prop_cgo(IS,IND8), IND8.LE.1)
               C9 = MERGE(0., prop_cgo(IS,IND9), IND9.LE.1)
               IF (READ_OLD_CACHE) THEN
                  O2 = MERGE(0., prop_cgo_old(IS,IND2), IND2.LE.1)
                  O3 = MERGE(0., prop_cgo_old(IS,IND3), IND3.LE.1)
                  O4 = MERGE(0., prop_cgo_old(IS,IND4), IND4.LE.1)
                  O5 = MERGE(0., prop_cgo_old(IS,IND5), IND5.LE.1)
               ELSE
                  O2 = C2
                  O3 = C3
                  O4 = MERGE(0., prop_cgo(IS,IND4), IND4.LE.1)
                  O5 = MERGE(0., prop_cgo(IS,IND5), IND5.LE.1)
               END IF
            ELSE
               C1 = MERGE(0., CGO(IS,1), IND1.LE.1)
               C2 = MERGE(0., CGO(IS,2), IND2.LE.1)
               C3 = MERGE(0., CGO(IS,3), IND3.LE.1)
               C6 = MERGE(0., CGO(IS,6), IND6.LE.1)
               C7 = MERGE(0., CGO(IS,7), IND7.LE.1)
               C8 = MERGE(0., CGO(IS,8), IND8.LE.1)
               C9 = MERGE(0., CGO(IS,9), IND9.LE.1)
               O2 = MERGE(0., CGO1(IS,2), IND2.LE.1)
               O3 = MERGE(0., CGO1(IS,3), IND3.LE.1)
               O4 = MERGE(0., CGO1(IS,4), IND4.LE.1)
               O5 = MERGE(0., CGO1(IS,5), IND5.LE.1)
            END IF
            DO ISEG = 1, NSEG
               !$OMP SIMD
               DO ID = SEG_LO(ISEG), SEG_HI(ISEG)
                  TMP_FXY2(ID) = (C2 * W2(ID) * AC2(ID,IS,IND2) + &
                     C3 * W3(ID) * AC2(ID,IS,IND3) - &
                     C6 * W6(ID) * AC2(ID,IS,IND6) - &
                     C7 * W7(ID) * AC2(ID,IS,IND7) + &
                     C8 * W8(ID) * AC2(ID,IS,IND8) + &
                     C9 * W9(ID) * AC2(ID,IS,IND9)) + ( &
                     O2 * WOLD2(ID) * AC1(ID,IS,IND2) - &
                     O5 * WOLD5(ID) * AC1(ID,IS,IND5) + &
                     O3 * WOLD3(ID) * AC1(ID,IS,IND3) - &
                     O4 * WOLD4(ID) * AC1(ID,IS,IND4) )
               END DO
               IF (DO_GSE) THEN
                  !$OMP SIMD PRIVATE(DXX, DYY, DXY, D11AC, D12AC, D22AC)
                  DO ID = SEG_LO(ISEG), SEG_HI(ISEG)
                     DXX = DSS*SPCDIR(ID,4) + DNN*SPCDIR(ID,6)
                     DYY = DSS*SPCDIR(ID,6) + DNN*SPCDIR(ID,4)
                     DXY = (DSS-DNN)*SPCDIR(ID,5)
                     D11AC = AC1(ID,IS,IND5) - 2.*AC1(ID,IS,IND1) + AC1(ID,IS,IND2)
                     D12AC = 0.25*(AC1(ID,IS,IND12) - AC1(ID,IS,IND11) - AC1(ID,IS,IND13) + AC1(ID,IS,IND10))
                     D22AC = AC1(ID,IS,IND4) - 2.*AC1(ID,IS,IND1) + AC1(ID,IS,IND3)
                     TMP_FXY2(ID) = TMP_FXY2(ID) + &
                        DXX * (R11*D11AC + R12_G*D12AC + R22*D22AC) + &
                        2.*DXY * (T11*D11AC + T22*D22AC + T12*D12AC) + &
                        DYY * (S11*D11AC + S12*D12AC + S22*D22AC)
                  END DO
               END IF
               IF (ITERMX.EQ.1) THEN
                  IF (KEEP_TRAN) THEN
                     !$OMP SIMD PRIVATE(FXY1, FXY2, ACOLD)
                     DO ID = SEG_LO(ISEG), SEG_HI(ISEG)
                        FXY1 = C1 * W1(ID)
                        FXY2 = TMP_FXY2(ID)
                        ACOLD = AC2(ID,IS,IND1)
                        IMATRA(ID,IS) = (IMATRA(ID,IS) + FXY2) + ACOLD*RDTIM_S
                        IMATDA(ID,IS) = (IMATDA(ID,IS) + FXY1) + RDTIM_S
                        TRAC0(ID,IS,1) = (TRAC0(ID,IS,1) - FXY2) - ACOLD*RDTIM_S
                        TRAC1(ID,IS,1) = (TRAC1(ID,IS,1) + FXY1) + RDTIM_S
                     END DO
                  ELSE
                     !$OMP SIMD PRIVATE(FXY1, FXY2, ACOLD)
                     DO ID = SEG_LO(ISEG), SEG_HI(ISEG)
                        FXY1 = C1 * W1(ID)
                        FXY2 = TMP_FXY2(ID)
                        ACOLD = AC2(ID,IS,IND1)
                        IMATRA(ID,IS) = (IMATRA(ID,IS) + FXY2) + ACOLD*RDTIM_S
                        IMATDA(ID,IS) = (IMATDA(ID,IS) + FXY1) + RDTIM_S
                     END DO
                  END IF
               ELSE
                  IF (KEEP_TRAN) THEN
                     !$OMP SIMD PRIVATE(FXY1, FXY2, ACOLD)
                     DO ID = SEG_LO(ISEG), SEG_HI(ISEG)
                        FXY1 = C1 * W1(ID)
                        FXY2 = TMP_FXY2(ID)
                        ACOLD = AC1(ID,IS,IND1)
                        IMATRA(ID,IS) = (IMATRA(ID,IS) + FXY2) + ACOLD*RDTIM_S
                        IMATDA(ID,IS) = (IMATDA(ID,IS) + FXY1) + RDTIM_S
                        TRAC0(ID,IS,1) = (TRAC0(ID,IS,1) - FXY2) - ACOLD*RDTIM_S
                        TRAC1(ID,IS,1) = (TRAC1(ID,IS,1) + FXY1) + RDTIM_S
                     END DO
                  ELSE
                     !$OMP SIMD PRIVATE(FXY1, FXY2, ACOLD)
                     DO ID = SEG_LO(ISEG), SEG_HI(ISEG)
                        FXY1 = C1 * W1(ID)
                        FXY2 = TMP_FXY2(ID)
                        ACOLD = AC1(ID,IS,IND1)
                        IMATRA(ID,IS) = (IMATRA(ID,IS) + FXY2) + ACOLD*RDTIM_S
                        IMATDA(ID,IS) = (IMATDA(ID,IS) + FXY1) + RDTIM_S
                     END DO
                  END IF
               END IF
            END DO
         END DO
      END IF
   ELSE
      UX_1 = MERGE(0., UX2(IND1), IND1.LE.1); UY_1 = MERGE(0., UY2(IND1), IND1.LE.1)
      UX_2 = MERGE(0., UX2(IND2), IND2.LE.1); UY_2 = MERGE(0., UY2(IND2), IND2.LE.1)
      UX_3 = MERGE(0., UX2(IND3), IND3.LE.1); UY_3 = MERGE(0., UY2(IND3), IND3.LE.1)
      UX_6 = MERGE(0., UX2(IND6), IND6.LE.1); UY_6 = MERGE(0., UY2(IND6), IND6.LE.1)
      UX_7 = MERGE(0., UX2(IND7), IND7.LE.1); UY_7 = MERGE(0., UY2(IND7), IND7.LE.1)
      UX_8 = MERGE(0., UX2(IND8), IND8.LE.1); UY_8 = MERGE(0., UY2(IND8), IND8.LE.1)
      UX_9 = MERGE(0., UX2(IND9), IND9.LE.1); UY_9 = MERGE(0., UY2(IND9), IND9.LE.1)
      VX_2 = MERGE(0., UX1(IND2), IND2.LE.1); VY_2 = MERGE(0., UY1(IND2), IND2.LE.1)
      VX_3 = MERGE(0., UX1(IND3), IND3.LE.1); VY_3 = MERGE(0., UY1(IND3), IND3.LE.1)
      VX_4 = MERGE(0., UX1(IND4), IND4.LE.1); VY_4 = MERGE(0., UY1(IND4), IND4.LE.1)
      VX_5 = MERGE(0., UX1(IND5), IND5.LE.1); VY_5 = MERGE(0., UY1(IND5), IND5.LE.1)
      U1_P  = R12    * UX_1 + Y12      * UY_1
      U2_P  = R1_125 * UX_2 + Y1_125_2 * UY_2
      U3_P  = R2_125 * UX_3 + Y2_125_3 * UY_3
      U6_P  = R1_05  * UX_6 + Y1_05_6  * UY_6
      U7_P  = R2_05  * UX_7 + Y2_05_7  * UY_7
      U8_P  = R1_08  * UX_8 + Y1_08_8  * UY_8
      U9_P  = R2_08  * UX_9 + Y2_08_9  * UY_9
      VO2_P = R1_25  * VX_2 + Y1_25_2  * VY_2
      VO3_P = R2_25  * VX_3 + Y2_25_3  * VY_3
      VO4_P = R2_25  * VX_4 + Y2_25_4  * VY_4
      VO5_P = R1_25  * VX_5 + Y1_25_5  * VY_5
      USE_SAME_SEG = WINDOW%same_range .AND. WINDOW%ISSTOP.GE.1 .AND. &
         WINDOW%IDCMIN(1).LE.WINDOW%IDCMAX(1)
      IF (USE_SAME_SEG) THEN
         NSEG_IS = NSEG
         SEG_LO_IS(1:NSEG) = SEG_LO(1:NSEG)
         SEG_HI_IS(1:NSEG) = SEG_HI(1:NSEG)
      END IF
      DO IS = 1, WINDOW%ISSTOP
         IS_M = MAX(1, IS - 1)
         IF (.NOT.USE_SAME_SEG) THEN
            IF (WINDOW%IDCMIN(IS).GT.WINDOW%IDCMAX(IS)) CYCLE
            CALL prop_direction_segments(WINDOW%IDCMIN(IS), WINDOW%IDCMAX(IS), NSEG_IS, SEG_LO_IS, SEG_HI_IS)
         END IF
         IF (DO_GSE) THEN
            IF (IS.EQ.1) THEN
               DCG = ABS(CGO(IS+1,1)-CGO(IS,1))
            ELSE IF (IS.EQ.WINDOW%ISSTOP) THEN
               DCG = ABS(CGO(IS,1)-CGO(IS_M,1))
            ELSE
               DCG = 0.5 * ABS(CGO(IS+1,1)-CGO(IS_M,1))
            END IF
            DSS = DCG**2 * WAVAGE / 12.
            DNN = (CGO(IS,1)*DDIR)**2 * WAVAGE / 12.
         END IF
         IF (READ_CACHE) THEN
            C1 = MERGE(0., prop_cgo(IS,IND1), IND1.LE.1)
            C2 = MERGE(0., prop_cgo(IS,IND2), IND2.LE.1)
            C3 = MERGE(0., prop_cgo(IS,IND3), IND3.LE.1)
            C6 = MERGE(0., prop_cgo(IS,IND6), IND6.LE.1)
            C7 = MERGE(0., prop_cgo(IS,IND7), IND7.LE.1)
            C8 = MERGE(0., prop_cgo(IS,IND8), IND8.LE.1)
            C9 = MERGE(0., prop_cgo(IS,IND9), IND9.LE.1)
            IF (READ_OLD_CACHE) THEN
               O2 = MERGE(0., prop_cgo_old(IS,IND2), IND2.LE.1)
               O3 = MERGE(0., prop_cgo_old(IS,IND3), IND3.LE.1)
               O4 = MERGE(0., prop_cgo_old(IS,IND4), IND4.LE.1)
               O5 = MERGE(0., prop_cgo_old(IS,IND5), IND5.LE.1)
            ELSE
               O2 = C2
               O3 = C3
               O4 = MERGE(0., prop_cgo(IS,IND4), IND4.LE.1)
               O5 = MERGE(0., prop_cgo(IS,IND5), IND5.LE.1)
            END IF
         ELSE
            C1 = MERGE(0., CGO(IS,1), IND1.LE.1)
            C2 = MERGE(0., CGO(IS,2), IND2.LE.1)
            C3 = MERGE(0., CGO(IS,3), IND3.LE.1)
            C6 = MERGE(0., CGO(IS,6), IND6.LE.1)
            C7 = MERGE(0., CGO(IS,7), IND7.LE.1)
            C8 = MERGE(0., CGO(IS,8), IND8.LE.1)
            C9 = MERGE(0., CGO(IS,9), IND9.LE.1)
            O2 = MERGE(0., CGO1(IS,2), IND2.LE.1)
            O3 = MERGE(0., CGO1(IS,3), IND3.LE.1)
            O4 = MERGE(0., CGO1(IS,4), IND4.LE.1)
            O5 = MERGE(0., CGO1(IS,5), IND5.LE.1)
         END IF
         IF (.NOT.DO_GSE .AND. ITERMX.NE.1) THEN
            DO ISEG = 1, NSEG_IS
               !$OMP SIMD PRIVATE(FXY1, FXY2)
               DO ID = SEG_LO_IS(ISEG), SEG_HI_IS(ISEG)
                  FXY1 = C1 * W1(ID) + U1_P
                  FXY2 = ((C2*W2(ID) + U2_P) * AC2(ID,IS,IND2) + &
                     (C3*W3(ID) + U3_P) * AC2(ID,IS,IND3) - &
                     (C6*W6(ID) + U6_P) * AC2(ID,IS,IND6) - &
                     (C7*W7(ID) + U7_P) * AC2(ID,IS,IND7) + &
                     (C8*W8(ID) + U8_P) * AC2(ID,IS,IND8) + &
                     (C9*W9(ID) + U9_P) * AC2(ID,IS,IND9)) + ( &
                     (O2*WOLD2(ID) + VO2_P) * AC1(ID,IS,IND2) - &
                     (O5*WOLD5(ID) + VO5_P) * AC1(ID,IS,IND5) + &
                     (O3*WOLD3(ID) + VO3_P) * AC1(ID,IS,IND3) - &
                     (O4*WOLD4(ID) + VO4_P) * AC1(ID,IS,IND4) )
                  IMATRA(ID,IS) = (IMATRA(ID,IS) + FXY2) + AC1(ID,IS,IND1)*RDTIM_S
                  IMATDA(ID,IS) = (IMATDA(ID,IS) + FXY1) + RDTIM_S
               END DO
            END DO
         ELSE
            DO ISEG = 1, NSEG_IS
               !$OMP SIMD
               DO ID = SEG_LO_IS(ISEG), SEG_HI_IS(ISEG)
                  TMP_FXY2(ID) = ((C2*W2(ID) + U2_P) * AC2(ID,IS,IND2) + &
                     (C3*W3(ID) + U3_P) * AC2(ID,IS,IND3) - &
                     (C6*W6(ID) + U6_P) * AC2(ID,IS,IND6) - &
                     (C7*W7(ID) + U7_P) * AC2(ID,IS,IND7) + &
                     (C8*W8(ID) + U8_P) * AC2(ID,IS,IND8) + &
                     (C9*W9(ID) + U9_P) * AC2(ID,IS,IND9)) + ( &
                     (O2*WOLD2(ID) + VO2_P) * AC1(ID,IS,IND2) - &
                     (O5*WOLD5(ID) + VO5_P) * AC1(ID,IS,IND5) + &
                     (O3*WOLD3(ID) + VO3_P) * AC1(ID,IS,IND3) - &
                     (O4*WOLD4(ID) + VO4_P) * AC1(ID,IS,IND4) )
               END DO
               IF (DO_GSE) THEN
                  !$OMP SIMD PRIVATE(DXX, DYY, DXY, D11AC, D12AC, D22AC)
                  DO ID = SEG_LO_IS(ISEG), SEG_HI_IS(ISEG)
                     DXX = DSS*SPCDIR(ID,4) + DNN*SPCDIR(ID,6)
                     DYY = DSS*SPCDIR(ID,6) + DNN*SPCDIR(ID,4)
                     DXY = (DSS-DNN)*SPCDIR(ID,5)
                     D11AC = AC1(ID,IS,IND5) - 2.*AC1(ID,IS,IND1) + AC1(ID,IS,IND2)
                     D12AC = 0.25*(AC1(ID,IS,IND12) - AC1(ID,IS,IND11) - AC1(ID,IS,IND13) + AC1(ID,IS,IND10))
                     D22AC = AC1(ID,IS,IND4) - 2.*AC1(ID,IS,IND1) + AC1(ID,IS,IND3)
                     TMP_FXY2(ID) = TMP_FXY2(ID) + &
                        DXX * (R11*D11AC + R12_G*D12AC + R22*D22AC) + &
                        2.*DXY * (T11*D11AC + T22*D22AC + T12*D12AC) + &
                        DYY * (S11*D11AC + S12*D12AC + S22*D22AC)
                  END DO
               END IF
               IF (ITERMX.EQ.1) THEN
                  !$OMP SIMD PRIVATE(FXY1, FXY2)
                  DO ID = SEG_LO_IS(ISEG), SEG_HI_IS(ISEG)
                     FXY1 = C1 * W1(ID) + U1_P
                     FXY2 = TMP_FXY2(ID)
                     IMATRA(ID,IS) = (IMATRA(ID,IS) + FXY2) + AC2(ID,IS,IND1)*RDTIM_S
                     IMATDA(ID,IS) = (IMATDA(ID,IS) + FXY1) + RDTIM_S
                  END DO
               ELSE
                  !$OMP SIMD PRIVATE(FXY1, FXY2)
                  DO ID = SEG_LO_IS(ISEG), SEG_HI_IS(ISEG)
                     FXY1 = C1 * W1(ID) + U1_P
                     FXY2 = TMP_FXY2(ID)
                     IMATRA(ID,IS) = (IMATRA(ID,IS) + FXY2) + AC1(ID,IS,IND1)*RDTIM_S
                     IMATDA(ID,IS) = (IMATDA(ID,IS) + FXY1) + RDTIM_S
                  END DO
               END IF
            END DO
         END IF
      END DO
   END IF
end subroutine SANDL_SPHER_GSE

!****************************************************************

SUBROUTINE STRSSI(SPCSIG  , &
   CAS     ,IMAT5L  ,IMATDA  ,IMAT6U  ,ANYBIN  , &
   IMATRA  ,AC2     ,WINDOW  , &
   TRAC0   ,TRAC1   ,st_kc1  ,st_n, TESTFL, STORE_TRAN, OVERWRITE, CAS_1D, ONLY_1D_OFFDIAG)

!****************************************************************

   USE swan_service_interfaces, ONLY: STRACE
   USE swan_physics_selection
   USE swan_numerics
   USE swan_computational_grid
   USE swan_spectral_grid
   USE swan_diagnostics_level
   USE swan_io_units

!  Stencil point and width passed explicitly by ACTION/SwanTranspAc.

!   --|-----------------------------------------------------------|--
!     | Delft University of Technology                            |
!     | Faculty of Civil Engineering and Geosciences              |
!     | Environmental Fluid Mechanics Section                     |
!     | P.O. Box 5048, 2600 GA  Delft, The Netherlands            |
!     |                                                           |
!     | Programmers: The SWAN team                                |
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
!  0. Authors
!
!     30.72: IJsbrand Haagsma
!     40.41: Marcel Zijlema
!     40.85: Marcel Zijlema
!
!  1. Updates
!
!     30.72, Feb. 98: Introduced generic names XCGRID, YCGRID and SPCSIG for SWAN
!     40.41, Oct. 04: common blocks replaced by modules, include files removed
!     40.85, Aug. 08: store sigma-propagation for output purposes
!
!  2. Purpose
!
!     comp. of @[CAS AC2]/@S initial & boundary : IMPLICIT SCHEME
!
!  3. Method
!
!     Compute the derivative in S-direction only n the central
!     gridpoint considered:
!                             Central grid point     : IC = 1
!
!     Depending on the parameter PNUMS(7) either a central difference
!     scheme (PNUMS(7) = 0) or an upstream scheme (PNUMS(7) = 1) is
!     used. Points 1, 2 and 3 are three consecutive points on the
!     T-axis. 2 is the central point for which @(C*A)/@SIGMA and
!     @(C*W*A)/@SIGMA is computed.
!
!               1       2       3
!            ---O-------O-------O--- > SIGMA
!
!
!     PNUMS() = 0.  central difference scheme
!     PNUMS() = 1.  upwind scheme
!
!     @[CAS AC2]
!     ----------  =
!        @S
!
!     CAS(ID,IS+1,1) AC2(ID,IS+1,IX,IY) - CAS(ID,IS-1,1) AC2(ID,IS-1,IX,IY)
!     --------------------------------------------------------------------
!                                      2 DS
!
!  4. Argument variables
!
!     SPCSIG: Relative frequencies in computational domain in sigma-space

!     TESTFL : whether the grid point is a test point
   LOGICAL, INTENT(IN) :: TESTFL
   LOGICAL, INTENT(IN), OPTIONAL :: STORE_TRAN, OVERWRITE, CAS_1D, ONLY_1D_OFFDIAG
   INTEGER, INTENT(IN) :: st_kc1, st_n
   REAL    SPCSIG(MSC)

!        IC          Dummy variable: ICode gridpoint:
!                      IC = 1  Top or Bottom gridpoint
!                      IC = 2  Left or Right gridpoint
!                      IC = 3  Central gridpoint
!                    Whether which value IC has, depends of the sweep
!                    If necessary IC can be enlarged by increasing
!                    the array size of ICMAX
!        IS          Counter of relative frequency band
!        ID          Counter of directional distribution
!        ICMAX       Maximum counter for the points of the molecule
!        ST_KC1      Grid address of the grid point being computed
!        ST_N        Number of points of the molecule (ICMAX); last
!                    dimension of CAS
!        MXC         Maximum counter of gridpoints in x-direction
!        MYC         Maximum counter of gridpoints in y-direction
!        MSC         Maximum counter of relative frequency
!        MDC         Maximum counter of directional distribution
!                    one sweep
!
!
!        REALS:
!        ---------
!
!        DD          Width of spectral direction band
!        PNH         Equal to (1/2)*DD
!        PI          (3,14)
!
!        one and more dimensional arrays:
!        ---------------------------------
!
!        CAS     3D  Wave transport velocity in S-dirction, function of
!                    (ID,IS,IC)
!        IMATDA  2D  Coefficients of diagonal of matrix
!        IMAT5L  2D  Coefficients of lower diagonal of matrix
!        IMAT6U  2D  Coefficients of upper diagonal of matrix
!        WINDOW      Spectral window of the sweep (spectral_window_t); used
!                    are IDDLOW and IDDTOP, the range of directions, and
!                    ISCMIN and ISCMAX, the minimum and maximum counter in
!                    frequency space per direction
!
!     5. SUBROUTINES CALLING
!
!        ACTION
!
!     6. SUBROUTINES USED
!
!        ---
!
!     7. Common blocks used
!
!
!        ---
!
!     8. REMARKS
!
!        ---
!
!     9. STRUCTURE
!
!   -----------------------------------------------------------
!   For every S and D-direction in direction of sweep do
!     Compute the derivative in S-direction:
!     ---------------------------------------------------------
!     Store the results of the transport terms in the
!     arrays IMATDA, IMAT5L, IMAT6U
!   -------------------------------------------------------------
!   End of STRSSI
!   ------------------------------------------------------------
!
!     10. SOURCE
!
!****************************************************************

   TYPE(spectral_window_t), INTENT(IN) :: WINDOW
   INTEGER, SAVE :: IENT = 0
   INTEGER  IS      ,ID      ,IDDUM

   REAL     DS      ,PNH     ,PN1     ,PN2     ,C1      ,C2      , &
      C3      ,A1      ,A3      ,PCD1    ,PCD2    ,PCD3, RHS12   , &
      RHS23   ,DIAG12  ,DIAG23
   REAL     TC12    ,TC23    ,S1      ,S3
   REAL     A_PREV  ,A_NEXT

   LOGICAL  BIN1    ,BIN3

   REAL     AC2(MDC,MSC,MCGRD)         , &
      CAS(MDC,MSC,st_n)         , &
      IMAT5L(MDC,MSC)            , &
      IMATDA(MDC,MSC)            , &
      IMAT6U(MDC,MSC)            , &
      IMATRA(MDC,MSC)
   REAL  :: TRAC0(MDC,MSC,MTRNP)
   REAL  :: TRAC1(MDC,MSC,MTRNP)

   LOGICAL  ANYBIN(MDC,MSC)
   LOGICAL :: KEEP_TRAN, DO_OVERWRITE, IS_CAS_1D, DO_ONLY_1D_OFF, POS, NEG
   LOGICAL :: PREV_SAME, NEXT_SAME, IN_P, IN_N
   INTEGER :: NSEG, ISEG, IDFIRST(2), IDLAST(2), ID_REF, IS_M
   INTEGER :: DLO, DHI, DLO_P, DHI_P, DLO_N, DHI_N, PREV_DLO, PREV_DHI
   INTEGER :: P_LO1, P_HI1, P_LO2, N_LO1, N_HI1, N_LO2
   REAL :: M5L_VAL, M6U_VAL, DIAG_VAL

   IF (LTRACE) CALL STRACE (IENT,'STRSSI')
   KEEP_TRAN = .TRUE.
   IF (PRESENT(STORE_TRAN)) KEEP_TRAN = STORE_TRAN
   DO_OVERWRITE = .FALSE.
   IF (PRESENT(OVERWRITE)) DO_OVERWRITE = OVERWRITE
   IS_CAS_1D = .FALSE.
   IF (PRESENT(CAS_1D)) IS_CAS_1D = CAS_1D
   DO_ONLY_1D_OFF = .FALSE.
   IF (PRESENT(ONLY_1D_OFFDIAG)) DO_ONLY_1D_OFF = ONLY_1D_OFFDIAG
   IDFIRST = 1
   IDLAST  = 0

   IF (((ICUR.EQ.0 .AND. INT(PNUMS(PNUMS_LCSON)).NE.1 .AND. WINDOW%ISSTOP.EQ.MSC .AND. &
      WINDOW%IDCMIN(1).LE.WINDOW%IDCMAX(1)) .OR. IS_CAS_1D) .AND. &
      WINDOW%exact_sector .AND. .NOT.KEEP_TRAN .AND. MSC.GE.2) THEN
!     CAS is independent of direction across the active sector (either zero
!     current without Courant limiter, or a locally uniform current with
!     1D CAS stored in CAS(1, :, 1)). Evaluate the frequency stencil once
!     per IS and broadcast across contiguous ID segments without reading ANYBIN.
      IF (IS_CAS_1D) THEN
         ID_REF = 1
      ELSE
         CALL prop_direction_segments(WINDOW%IDCMIN(1), WINDOW%IDCMAX(1), NSEG, IDFIRST, IDLAST)
         ID_REF = IDFIRST(1)
      END IF
      IF (WINDOW%same_range) THEN
         NSEG = WINDOW%nseg
         IDFIRST = WINDOW%seg_first
         IDLAST = WINDOW%seg_last
         DO IS = 1, WINDOW%ISSTOP
            IS_M = MAX(1, IS - 1)
            C2 = CAS(ID_REF, IS, 1)
            IF (IS.EQ.1) THEN
               C1 = 0.
               C3 = CAS(ID_REF, 2, 1)
               DS = SPCSIG(2) - SPCSIG(1)
            ELSE IF (IS.EQ.MSC) THEN
               C1 = CAS(ID_REF, MSC-1, 1)
               C3 = C2
               DS = SPCSIG(MSC) - SPCSIG(MSC-1)
            ELSE
               C1 = CAS(ID_REF, IS_M, 1)
               C3 = CAS(ID_REF, IS+1, 1)
               DS = 0.5 * (SPCSIG(IS+1) - SPCSIG(IS_M))
            END IF
            PNH = 1. / (2. * DS)
            PN1 = (1. - PNUMS(PNUMS_CSS)) * PNH
            PN2 = (1. + PNUMS(PNUMS_CSS)) * PNH

            IF (C1.GT.1.E-8 .AND. C2.GT.1.E-8) THEN
               PCD1 = PN2 * C1
               PCD2 = PN1 * C2
            ELSE IF (C1.LT.-1.E-8 .AND. C2.LT.-1.E-8) THEN
               PCD1 = PN1 * C1
               PCD2 = PN2 * C2
            ELSE
               PCD1 = PNH * C1
               PCD2 = PNH * C2
            END IF
            IF (IS.EQ.1) THEN
               IF (C2.LT.0.) THEN
                  DIAG12 = -PCD1 - PCD2
               ELSE
                  DIAG12 = -PCD2
               END IF
               M5L_VAL = 0.
            ELSE
               DIAG12  = -PCD2
               M5L_VAL = -PCD1
            END IF

            IF (C2.GT.1.E-8 .AND. C3.GT.1.E-8) THEN
               PCD2 = PN2 * C2
               PCD3 = PN1 * C3
            ELSE IF (C2.LT.-1.E-8 .AND. C3.LT.-1.E-8) THEN
               PCD2 = PN1 * C2
               PCD3 = PN2 * C3
            ELSE
               PCD2 = PNH * C2
               PCD3 = PNH * C3
            END IF
            IF (IS.EQ.MSC) THEN
               IF (C2.GT.0.) THEN
                  DIAG23 = PCD2 + PCD3
               ELSE
                  DIAG23 = PCD2
               END IF
               M6U_VAL = 0.
            ELSE
               DIAG23  = PCD2
               M6U_VAL = PCD3
            END IF

            DIAG_VAL = DIAG12 + DIAG23
            IF (DO_OVERWRITE .AND. DO_ONLY_1D_OFF) THEN
               IMAT5L(IDFIRST(1), IS) = M5L_VAL
               IMAT6U(IDFIRST(1), IS) = M6U_VAL
               DO ISEG = 1, NSEG
                  !$OMP SIMD
                  DO ID = IDFIRST(ISEG), IDLAST(ISEG)
                     IMATDA(ID,IS) = IMATDA(ID,IS) + DIAG_VAL
                  END DO
               END DO
            ELSE IF (DO_OVERWRITE) THEN
               DO ISEG = 1, NSEG
                  !$OMP SIMD
                  DO ID = IDFIRST(ISEG), IDLAST(ISEG)
                     IMATDA(ID,IS) = IMATDA(ID,IS) + DIAG_VAL
                     IMAT5L(ID,IS) = M5L_VAL
                     IMAT6U(ID,IS) = M6U_VAL
                  END DO
               END DO
            ELSE
               DO ISEG = 1, NSEG
                  !$OMP SIMD
                  DO ID = IDFIRST(ISEG), IDLAST(ISEG)
                     IMATDA(ID,IS) = IMATDA(ID,IS) + DIAG_VAL
                     IMAT5L(ID,IS) = IMAT5L(ID,IS) + M5L_VAL
                     IMAT6U(ID,IS) = IMAT6U(ID,IS) + M6U_VAL
                  END DO
               END DO
            END IF
         END DO
      ELSE
         PREV_DLO = 99999
         PREV_DHI = -99999
         DO IS = 1, WINDOW%ISSTOP
            DLO = WINDOW%IDCMIN(IS)
            DHI = WINDOW%IDCMAX(IS)
            IF (DLO.GT.DHI) CYCLE
            IF (DLO.NE.PREV_DLO .OR. DHI.NE.PREV_DHI) THEN
               CALL prop_direction_segments(DLO, DHI, NSEG, IDFIRST, IDLAST)
               PREV_DLO = DLO
               PREV_DHI = DHI
            END IF
            IS_M = MAX(1, IS - 1)
            C2 = CAS(ID_REF, IS, 1)
            IF (IS.EQ.1) THEN
               C1 = 0.
               C3 = CAS(ID_REF, 2, 1)
               DS = SPCSIG(2) - SPCSIG(1)
            ELSE IF (IS.EQ.MSC) THEN
               C1 = CAS(ID_REF, MSC-1, 1)
               C3 = C2
               DS = SPCSIG(MSC) - SPCSIG(MSC-1)
            ELSE
               C1 = CAS(ID_REF, IS_M, 1)
               C3 = CAS(ID_REF, IS+1, 1)
               DS = 0.5 * (SPCSIG(IS+1) - SPCSIG(IS_M))
            END IF
            PNH = 1. / (2. * DS)
            PN1 = (1. - PNUMS(PNUMS_CSS)) * PNH
            PN2 = (1. + PNUMS(PNUMS_CSS)) * PNH

            IF (C1.GT.1.E-8 .AND. C2.GT.1.E-8) THEN
               PCD1 = PN2 * C1
               PCD2 = PN1 * C2
            ELSE IF (C1.LT.-1.E-8 .AND. C2.LT.-1.E-8) THEN
               PCD1 = PN1 * C1
               PCD2 = PN2 * C2
            ELSE
               PCD1 = PNH * C1
               PCD2 = PNH * C2
            END IF
            IF (IS.EQ.1) THEN
               IF (C2.LT.0.) THEN
                  DIAG12 = -PCD1 - PCD2
               ELSE
                  DIAG12 = -PCD2
               END IF
               M5L_VAL = 0.
               PREV_SAME = .TRUE.
            ELSE
               DIAG12  = -PCD2
               M5L_VAL = -PCD1
               DLO_P = WINDOW%IDCMIN(IS-1)
               DHI_P = WINDOW%IDCMAX(IS-1)
               PREV_SAME = (DLO_P.EQ.DLO .AND. DHI_P.EQ.DHI) .OR. &
                  (DLO_P.LE.DHI_P .AND. DHI_P - DLO_P + 1 .GE. MDC)
            END IF

            IF (C2.GT.1.E-8 .AND. C3.GT.1.E-8) THEN
               PCD2 = PN2 * C2
               PCD3 = PN1 * C3
            ELSE IF (C2.LT.-1.E-8 .AND. C3.LT.-1.E-8) THEN
               PCD2 = PN1 * C2
               PCD3 = PN2 * C3
            ELSE
               PCD2 = PNH * C2
               PCD3 = PNH * C3
            END IF
            IF (IS.EQ.MSC) THEN
               IF (C2.GT.0.) THEN
                  DIAG23 = PCD2 + PCD3
               ELSE
                  DIAG23 = PCD2
               END IF
               M6U_VAL = 0.
               NEXT_SAME = .TRUE.
            ELSE
               DIAG23  = PCD2
               M6U_VAL = PCD3
               DLO_N = WINDOW%IDCMIN(IS+1)
               DHI_N = WINDOW%IDCMAX(IS+1)
               NEXT_SAME = (DLO_N.EQ.DLO .AND. DHI_N.EQ.DHI) .OR. &
                  (DLO_N.LE.DHI_N .AND. DHI_N - DLO_N + 1 .GE. MDC)
            END IF

            DIAG_VAL = DIAG12 + DIAG23
            IF (PREV_SAME .AND. NEXT_SAME) THEN
               IF (DO_OVERWRITE) THEN
                  DO ISEG = 1, NSEG
                     !$OMP SIMD
                     DO ID = IDFIRST(ISEG), IDLAST(ISEG)
                        IMATDA(ID,IS) = IMATDA(ID,IS) + DIAG_VAL
                        IMAT5L(ID,IS) = M5L_VAL
                        IMAT6U(ID,IS) = M6U_VAL
                     END DO
                  END DO
               ELSE
                  DO ISEG = 1, NSEG
                     !$OMP SIMD
                     DO ID = IDFIRST(ISEG), IDLAST(ISEG)
                        IMATDA(ID,IS) = IMATDA(ID,IS) + DIAG_VAL
                        IMAT5L(ID,IS) = IMAT5L(ID,IS) + M5L_VAL
                        IMAT6U(ID,IS) = IMAT6U(ID,IS) + M6U_VAL
                     END DO
                  END DO
               END IF
            ELSE
!              Check neighbour frequency membership directly from IDCMIN/IDCMAX
!              without reading ANYBIN.
               IF (PREV_SAME) THEN
                  P_LO1 = 1; P_HI1 = MDC; P_LO2 = MDC + 1
               ELSE IF (DLO_P.GT.DHI_P) THEN
                  P_LO1 = 1; P_HI1 = 0; P_LO2 = MDC + 1
               ELSE IF (DLO_P.GE.1) THEN
                  P_LO1 = DLO_P; P_HI1 = DHI_P; P_LO2 = MDC + 1
               ELSE
                  P_LO1 = 1; P_HI1 = DHI_P; P_LO2 = DLO_P + MDC
               END IF
               IF (NEXT_SAME) THEN
                  N_LO1 = 1; N_HI1 = MDC; N_LO2 = MDC + 1
               ELSE IF (DLO_N.GT.DHI_N) THEN
                  N_LO1 = 1; N_HI1 = 0; N_LO2 = MDC + 1
               ELSE IF (DLO_N.GE.1) THEN
                  N_LO1 = DLO_N; N_HI1 = DHI_N; N_LO2 = MDC + 1
               ELSE
                  N_LO1 = 1; N_HI1 = DHI_N; N_LO2 = DLO_N + MDC
               END IF
               IF (DO_OVERWRITE) THEN
                  DO ISEG = 1, NSEG
                     DO ID = IDFIRST(ISEG), IDLAST(ISEG)
                        IN_P = (ID.GE.P_LO1 .AND. ID.LE.P_HI1) .OR. ID.GE.P_LO2
                        IN_N = (ID.GE.N_LO1 .AND. ID.LE.N_HI1) .OR. ID.GE.N_LO2
                        IMATDA(ID,IS) = IMATDA(ID,IS) + DIAG_VAL
                        IF (IN_P) THEN
                           IMAT5L(ID,IS) = M5L_VAL
                        ELSE
                           IMAT5L(ID,IS) = 0.
                           IF (IS.GT.1) IMATRA(ID,IS) = IMATRA(ID,IS) - M5L_VAL * AC2(ID,IS-1,st_kc1)
                        END IF
                        IF (IN_N) THEN
                           IMAT6U(ID,IS) = M6U_VAL
                        ELSE
                           IMAT6U(ID,IS) = 0.
                           IF (IS.LT.MSC) IMATRA(ID,IS) = IMATRA(ID,IS) - M6U_VAL * AC2(ID,IS+1,st_kc1)
                        END IF
                     END DO
                  END DO
               ELSE
                  DO ISEG = 1, NSEG
                     DO ID = IDFIRST(ISEG), IDLAST(ISEG)
                        IN_P = (ID.GE.P_LO1 .AND. ID.LE.P_HI1) .OR. ID.GE.P_LO2
                        IN_N = (ID.GE.N_LO1 .AND. ID.LE.N_HI1) .OR. ID.GE.N_LO2
                        IMATDA(ID,IS) = IMATDA(ID,IS) + DIAG_VAL
                        IF (IN_P) THEN
                           IMAT5L(ID,IS) = IMAT5L(ID,IS) + M5L_VAL
                        ELSE IF (IS.GT.1) THEN
                           IMATRA(ID,IS) = IMATRA(ID,IS) - M5L_VAL * AC2(ID,IS-1,st_kc1)
                        END IF
                        IF (IN_N) THEN
                           IMAT6U(ID,IS) = IMAT6U(ID,IS) + M6U_VAL
                        ELSE IF (IS.LT.MSC) THEN
                           IMATRA(ID,IS) = IMATRA(ID,IS) - M6U_VAL * AC2(ID,IS+1,st_kc1)
                        END IF
                     END DO
                  END DO
               END IF
            END IF
         END DO
      END IF
   ELSE IF (.NOT.KEEP_TRAN .AND. WINDOW%exact_sector .AND. WINDOW%same_range .AND. &
      WINDOW%ISSTOP.EQ.MSC .AND. MSC.GE.2 .AND. MSC.LE.64 .AND. WINDOW%IDCMIN(1).LE.WINDOW%IDCMAX(1)) THEN
!     With a current (or Courant limiter) and all frequencies sharing one
!     exact direction sector: reuse WINDOW's cached segments, precompute
!     1/(2*DS) weights in fixed-size stack arrays, hoist ISEG outside DO IS
!     so wrapping sectors keep a constant inner trip count, and overwrite
!     IMAT5L/IMAT6U directly when ACTION skipped clearing them.
      NSEG = WINDOW%nseg
      IDFIRST = WINDOW%seg_first
      IDLAST = WINDOW%seg_last
      BLOCK
         REAL :: PNH_A(64), PN1_A(64), PN2_A(64), CSS_M, CSS_P
         CSS_M = 1. - PNUMS(PNUMS_CSS)
         CSS_P = 1. + PNUMS(PNUMS_CSS)
         PNH_A(1) = 1. / (2. * (SPCSIG(2) - SPCSIG(1)))
         PN1_A(1) = CSS_M * PNH_A(1)
         PN2_A(1) = CSS_P * PNH_A(1)
         !$OMP SIMD
         DO IS = 2, MSC - 1
            PNH_A(IS) = 1. / (2. * (0.5 * (SPCSIG(IS+1) - SPCSIG(IS-1))))
            PN1_A(IS) = CSS_M * PNH_A(IS)
            PN2_A(IS) = CSS_P * PNH_A(IS)
         END DO
         PNH_A(MSC) = 1. / (2. * (SPCSIG(MSC) - SPCSIG(MSC-1)))
         PN1_A(MSC) = CSS_M * PNH_A(MSC)
         PN2_A(MSC) = CSS_P * PNH_A(MSC)
         IF (DO_OVERWRITE) THEN
            PNH = PNH_A(1); PN1 = PN1_A(1); PN2 = PN2_A(1)
            DO ISEG = 1, NSEG
               !$OMP SIMD PRIVATE(C2, C3, DIAG12, PCD2, PCD3)
               DO ID = IDFIRST(ISEG), IDLAST(ISEG)
                  C2 = CAS(ID,1,1)
                  C3 = CAS(ID,2,1)
                  DIAG12 = -(PNH * C2)
                  PCD2 = MERGE(PN2, MERGE(PN1, PNH, MAX(C2,C3).LT.-1.E-8), MIN(C2,C3).GT.1.E-8) * C2
                  PCD3 = MERGE(PN1, MERGE(PN2, PNH, MAX(C2,C3).LT.-1.E-8), MIN(C2,C3).GT.1.E-8) * C3
                  IMAT5L(ID,1) = 0.
                  IMAT6U(ID,1) = PCD3
                  IMATDA(ID,1) = IMATDA(ID,1) + DIAG12 + PCD2
               END DO
            END DO
            DO ISEG = 1, NSEG
               DO IS = 2, MSC - 1
                  PNH = PNH_A(IS); PN1 = PN1_A(IS); PN2 = PN2_A(IS)
                  !$OMP SIMD PRIVATE(C1, C2, C3, PCD1, PCD2, PCD3, DIAG12)
                  DO ID = IDFIRST(ISEG), IDLAST(ISEG)
                     C1 = CAS(ID,IS-1,1)
                     C2 = CAS(ID,IS,1)
                     C3 = CAS(ID,IS+1,1)
                     PCD1 = MERGE(PN2, MERGE(PN1, PNH, MAX(C1,C2).LT.-1.E-8), MIN(C1,C2).GT.1.E-8) * C1
                     DIAG12 = -(MERGE(PN1, MERGE(PN2, PNH, MAX(C1,C2).LT.-1.E-8), MIN(C1,C2).GT.1.E-8) * C2)
                     PCD2 = MERGE(PN2, MERGE(PN1, PNH, MAX(C2,C3).LT.-1.E-8), MIN(C2,C3).GT.1.E-8) * C2
                     PCD3 = MERGE(PN1, MERGE(PN2, PNH, MAX(C2,C3).LT.-1.E-8), MIN(C2,C3).GT.1.E-8) * C3
                     IMAT5L(ID,IS) = -PCD1
                     IMAT6U(ID,IS) = PCD3
                     IMATDA(ID,IS) = IMATDA(ID,IS) + DIAG12 + PCD2
                  END DO
               END DO
            END DO
            PNH = PNH_A(MSC); PN1 = PN1_A(MSC); PN2 = PN2_A(MSC)
            DO ISEG = 1, NSEG
               !$OMP SIMD PRIVATE(C1, C2, PCD1, DIAG12, DIAG23)
               DO ID = IDFIRST(ISEG), IDLAST(ISEG)
                  C1 = CAS(ID,MSC-1,1)
                  C2 = CAS(ID,MSC,1)
                  PCD1 = MERGE(PN2, MERGE(PN1, PNH, MAX(C1,C2).LT.-1.E-8), MIN(C1,C2).GT.1.E-8) * C1
                  DIAG12 = -(MERGE(PN1, MERGE(PN2, PNH, MAX(C1,C2).LT.-1.E-8), MIN(C1,C2).GT.1.E-8) * C2)
                  DIAG23 = MERGE(PN2*C2 + PN1*C2, MERGE(PN1 * C2, MERGE(2.*PNH*C2, PNH*C2, C2.GT.0.), &
                     C2.LT.-1.E-8), C2.GT.1.E-8)
                  IMAT5L(ID,MSC) = -PCD1
                  IMAT6U(ID,MSC) = 0.
                  IMATDA(ID,MSC) = IMATDA(ID,MSC) + DIAG12 + DIAG23
               END DO
            END DO
         ELSE
            PNH = PNH_A(1); PN1 = PN1_A(1); PN2 = PN2_A(1)
            DO ISEG = 1, NSEG
               !$OMP SIMD PRIVATE(C2, C3, DIAG12, PCD2, PCD3)
               DO ID = IDFIRST(ISEG), IDLAST(ISEG)
                  C2 = CAS(ID,1,1)
                  C3 = CAS(ID,2,1)
                  DIAG12 = -(PNH * C2)
                  PCD2 = MERGE(PN2, MERGE(PN1, PNH, MAX(C2,C3).LT.-1.E-8), MIN(C2,C3).GT.1.E-8) * C2
                  PCD3 = MERGE(PN1, MERGE(PN2, PNH, MAX(C2,C3).LT.-1.E-8), MIN(C2,C3).GT.1.E-8) * C3
                  IMAT6U(ID,1) = IMAT6U(ID,1) + PCD3
                  IMATDA(ID,1) = IMATDA(ID,1) + DIAG12 + PCD2
               END DO
            END DO
            DO ISEG = 1, NSEG
               DO IS = 2, MSC - 1
                  PNH = PNH_A(IS); PN1 = PN1_A(IS); PN2 = PN2_A(IS)
                  !$OMP SIMD PRIVATE(C1, C2, C3, PCD1, PCD2, PCD3, DIAG12)
                  DO ID = IDFIRST(ISEG), IDLAST(ISEG)
                     C1 = CAS(ID,IS-1,1)
                     C2 = CAS(ID,IS,1)
                     C3 = CAS(ID,IS+1,1)
                     PCD1 = MERGE(PN2, MERGE(PN1, PNH, MAX(C1,C2).LT.-1.E-8), MIN(C1,C2).GT.1.E-8) * C1
                     DIAG12 = -(MERGE(PN1, MERGE(PN2, PNH, MAX(C1,C2).LT.-1.E-8), MIN(C1,C2).GT.1.E-8) * C2)
                     PCD2 = MERGE(PN2, MERGE(PN1, PNH, MAX(C2,C3).LT.-1.E-8), MIN(C2,C3).GT.1.E-8) * C2
                     PCD3 = MERGE(PN1, MERGE(PN2, PNH, MAX(C2,C3).LT.-1.E-8), MIN(C2,C3).GT.1.E-8) * C3
                     IMAT5L(ID,IS) = IMAT5L(ID,IS) - PCD1
                     IMAT6U(ID,IS) = IMAT6U(ID,IS) + PCD3
                     IMATDA(ID,IS) = IMATDA(ID,IS) + DIAG12 + PCD2
                  END DO
               END DO
            END DO
            PNH = PNH_A(MSC); PN1 = PN1_A(MSC); PN2 = PN2_A(MSC)
            DO ISEG = 1, NSEG
               !$OMP SIMD PRIVATE(C1, C2, PCD1, DIAG12, DIAG23)
               DO ID = IDFIRST(ISEG), IDLAST(ISEG)
                  C1 = CAS(ID,MSC-1,1)
                  C2 = CAS(ID,MSC,1)
                  PCD1 = MERGE(PN2, MERGE(PN1, PNH, MAX(C1,C2).LT.-1.E-8), MIN(C1,C2).GT.1.E-8) * C1
                  DIAG12 = -(MERGE(PN1, MERGE(PN2, PNH, MAX(C1,C2).LT.-1.E-8), MIN(C1,C2).GT.1.E-8) * C2)
                  DIAG23 = MERGE(PN2*C2 + PN1*C2, MERGE(PN1 * C2, MERGE(2.*PNH*C2, PNH*C2, C2.GT.0.), &
                     C2.LT.-1.E-8), C2.GT.1.E-8)
                  IMAT5L(ID,MSC) = IMAT5L(ID,MSC) - PCD1
                  IMATDA(ID,MSC) = IMATDA(ID,MSC) + DIAG12 + DIAG23
               END DO
            END DO
         END IF
      END BLOCK
   ELSE IF (.NOT.KEEP_TRAN .AND. WINDOW%exact_sector .AND. MSC.GE.2) THEN
!     With a current (or Courant limiter) and no transport budget output:
!     loop IS outer and contiguous ID inner for stride-1 cache access and
!     precompute 1/(2*DS) weights for MSC <= 64. When a frequency's sector
!     differs from IS-1 or IS+1, split each contiguous segment into the
!     interior [MID_LO..MID_HI] where both neighbours are active (pure
!     branchless SIMD without IN_P/IN_N or AC2 reads) and the 0..2 edge
!     bins before and after it.
      BLOCK
         REAL :: PNH_A(64), PN1_A(64), PN2_A(64), CSS_M, CSS_P
         INTEGER :: SEG_LO, SEG_HI, MID_LO, MID_HI
         INTEGER :: A1_I, B1_I, A2_I, B2_I, P_LO_S, P_HI_S, N_LO_S, N_HI_S
         LOGICAL :: HAS_PNH_A

         CSS_M = 1. - PNUMS(PNUMS_CSS)
         CSS_P = 1. + PNUMS(PNUMS_CSS)
         HAS_PNH_A = MSC.LE.64
         IF (HAS_PNH_A) THEN
            PNH_A(1) = 1. / (2. * (SPCSIG(2) - SPCSIG(1)))
            PN1_A(1) = CSS_M * PNH_A(1)
            PN2_A(1) = CSS_P * PNH_A(1)
            !$OMP SIMD
            DO IS = 2, MSC - 1
               PNH_A(IS) = 1. / (2. * (0.5 * (SPCSIG(IS+1) - SPCSIG(IS-1))))
               PN1_A(IS) = CSS_M * PNH_A(IS)
               PN2_A(IS) = CSS_P * PNH_A(IS)
            END DO
            PNH_A(MSC) = 1. / (2. * (SPCSIG(MSC) - SPCSIG(MSC-1)))
            PN1_A(MSC) = CSS_M * PNH_A(MSC)
            PN2_A(MSC) = CSS_P * PNH_A(MSC)
         END IF

         PREV_DLO = 99999
         PREV_DHI = -99999
         DO IS = 1, WINDOW%ISSTOP
            IS_M = MAX(1, IS - 1)
            DLO = WINDOW%IDCMIN(IS)
            DHI = WINDOW%IDCMAX(IS)
            IF (DLO.GT.DHI) CYCLE
            IF (DLO.NE.PREV_DLO .OR. DHI.NE.PREV_DHI) THEN
               CALL prop_direction_segments(DLO, DHI, NSEG, IDFIRST, IDLAST)
               PREV_DLO = DLO
               PREV_DHI = DHI
            END IF
            IF (IS.EQ.1) THEN
               PREV_SAME = .TRUE.
            ELSE
               DLO_P = WINDOW%IDCMIN(IS-1)
               DHI_P = WINDOW%IDCMAX(IS-1)
               PREV_SAME = (DLO_P.EQ.DLO .AND. DHI_P.EQ.DHI) .OR. &
                  (DLO_P.LE.DHI_P .AND. DHI_P - DLO_P + 1 .GE. MDC)
            END IF
            IF (IS.EQ.MSC) THEN
               NEXT_SAME = .TRUE.
            ELSE
               DLO_N = WINDOW%IDCMIN(IS+1)
               DHI_N = WINDOW%IDCMAX(IS+1)
               NEXT_SAME = (DLO_N.EQ.DLO .AND. DHI_N.EQ.DHI) .OR. &
                  (DLO_N.LE.DHI_N .AND. DHI_N - DLO_N + 1 .GE. MDC)
            END IF
            IF (HAS_PNH_A) THEN
               PNH = PNH_A(IS)
               PN1 = PN1_A(IS)
               PN2 = PN2_A(IS)
            ELSE
               IF (IS.EQ.1) THEN
                  DS = SPCSIG(2) - SPCSIG(1)
               ELSE IF (IS.EQ.MSC) THEN
                  DS = SPCSIG(MSC) - SPCSIG(MSC-1)
               ELSE
                  DS = 0.5 * (SPCSIG(IS+1) - SPCSIG(IS_M))
               END IF
               PNH = 1. / (2. * DS)
               PN1 = CSS_M * PNH
               PN2 = CSS_P * PNH
            END IF
            IF (.NOT.PREV_SAME) THEN
               IF (DLO_P.GT.DHI_P) THEN
                  P_LO1 = 1; P_HI1 = 0; P_LO2 = MDC + 1
               ELSE IF (DLO_P.GE.1) THEN
                  P_LO1 = DLO_P; P_HI1 = DHI_P; P_LO2 = MDC + 1
               ELSE
                  P_LO1 = 1; P_HI1 = DHI_P; P_LO2 = DLO_P + MDC
               END IF
            END IF
            IF (.NOT.NEXT_SAME) THEN
               IF (DLO_N.GT.DHI_N) THEN
                  N_LO1 = 1; N_HI1 = 0; N_LO2 = MDC + 1
               ELSE IF (DLO_N.GE.1) THEN
                  N_LO1 = DLO_N; N_HI1 = DHI_N; N_LO2 = MDC + 1
               ELSE
                  N_LO1 = 1; N_HI1 = DHI_N; N_LO2 = DLO_N + MDC
               END IF
            END IF
            IF (IS.EQ.1) THEN
               IF (NEXT_SAME .AND. DO_OVERWRITE) THEN
                  DO ISEG = 1, NSEG
                     !$OMP SIMD PRIVATE(C2, C3, DIAG12, PCD2, PCD3)
                     DO ID = IDFIRST(ISEG), IDLAST(ISEG)
                        C2 = CAS(ID,1,1)
                        C3 = CAS(ID,2,1)
                        DIAG12 = -(PNH * C2)
                        PCD2 = MERGE(PN2, MERGE(PN1, PNH, MAX(C2,C3).LT.-1.E-8), MIN(C2,C3).GT.1.E-8) * C2
                        PCD3 = MERGE(PN1, MERGE(PN2, PNH, MAX(C2,C3).LT.-1.E-8), MIN(C2,C3).GT.1.E-8) * C3
                        IMAT5L(ID,1) = 0.
                        IMAT6U(ID,1) = PCD3
                        IMATDA(ID,1) = IMATDA(ID,1) + DIAG12 + PCD2
                     END DO
                  END DO
               ELSE IF (NEXT_SAME) THEN
                  DO ISEG = 1, NSEG
                     !$OMP SIMD PRIVATE(C2, C3, DIAG12, PCD2, PCD3)
                     DO ID = IDFIRST(ISEG), IDLAST(ISEG)
                        C2 = CAS(ID,1,1)
                        C3 = CAS(ID,2,1)
                        DIAG12 = -(PNH * C2)
                        PCD2 = MERGE(PN2, MERGE(PN1, PNH, MAX(C2,C3).LT.-1.E-8), MIN(C2,C3).GT.1.E-8) * C2
                        PCD3 = MERGE(PN1, MERGE(PN2, PNH, MAX(C2,C3).LT.-1.E-8), MIN(C2,C3).GT.1.E-8) * C3
                        IMAT6U(ID,1) = IMAT6U(ID,1) + PCD3
                        IMATDA(ID,1) = IMATDA(ID,1) + DIAG12 + PCD2
                     END DO
                  END DO
               ELSE
                  DO ISEG = 1, NSEG
                     SEG_LO = IDFIRST(ISEG)
                     SEG_HI = IDLAST(ISEG)
                     A1_I = MAX(SEG_LO, N_LO1); B1_I = MIN(SEG_HI, N_HI1)
                     A2_I = MAX(SEG_LO, N_LO2); B2_I = SEG_HI
                     IF (B2_I - A2_I .GT. B1_I - A1_I) THEN
                        MID_LO = A2_I; MID_HI = B2_I
                     ELSE
                        MID_LO = A1_I; MID_HI = B1_I
                     END IF
                     IF (MID_LO.GT.MID_HI) THEN
                        MID_LO = SEG_HI + 1; MID_HI = SEG_HI
                     END IF
                     IF (DO_OVERWRITE) THEN
                        DO ID = SEG_LO, MID_LO - 1
                           C2 = CAS(ID,1,1); C3 = CAS(ID,2,1)
                           DIAG12 = -(PNH * C2)
                           PCD2 = MERGE(PN2, MERGE(PN1, PNH, MAX(C2,C3).LT.-1.E-8), MIN(C2,C3).GT.1.E-8) * C2
                           PCD3 = MERGE(PN1, MERGE(PN2, PNH, MAX(C2,C3).LT.-1.E-8), MIN(C2,C3).GT.1.E-8) * C3
                           A_NEXT = AC2(ID,2,st_kc1)
                           IN_N = (ID.GE.N_LO1 .AND. ID.LE.N_HI1) .OR. ID.GE.N_LO2
                           IMAT5L(ID,1) = 0.
                           IMAT6U(ID,1) = MERGE(PCD3, 0., IN_N)
                           IMATRA(ID,1) = IMATRA(ID,1) - MERGE(0., PCD3 * A_NEXT, IN_N)
                           IMATDA(ID,1) = IMATDA(ID,1) + DIAG12 + PCD2
                        END DO
                        !$OMP SIMD PRIVATE(C2, C3, DIAG12, PCD2, PCD3)
                        DO ID = MID_LO, MID_HI
                           C2 = CAS(ID,1,1); C3 = CAS(ID,2,1)
                           DIAG12 = -(PNH * C2)
                           PCD2 = MERGE(PN2, MERGE(PN1, PNH, MAX(C2,C3).LT.-1.E-8), MIN(C2,C3).GT.1.E-8) * C2
                           PCD3 = MERGE(PN1, MERGE(PN2, PNH, MAX(C2,C3).LT.-1.E-8), MIN(C2,C3).GT.1.E-8) * C3
                           IMAT5L(ID,1) = 0.
                           IMAT6U(ID,1) = PCD3
                           IMATDA(ID,1) = IMATDA(ID,1) + DIAG12 + PCD2
                        END DO
                        DO ID = MID_HI + 1, SEG_HI
                           C2 = CAS(ID,1,1); C3 = CAS(ID,2,1)
                           DIAG12 = -(PNH * C2)
                           PCD2 = MERGE(PN2, MERGE(PN1, PNH, MAX(C2,C3).LT.-1.E-8), MIN(C2,C3).GT.1.E-8) * C2
                           PCD3 = MERGE(PN1, MERGE(PN2, PNH, MAX(C2,C3).LT.-1.E-8), MIN(C2,C3).GT.1.E-8) * C3
                           A_NEXT = AC2(ID,2,st_kc1)
                           IN_N = (ID.GE.N_LO1 .AND. ID.LE.N_HI1) .OR. ID.GE.N_LO2
                           IMAT5L(ID,1) = 0.
                           IMAT6U(ID,1) = MERGE(PCD3, 0., IN_N)
                           IMATRA(ID,1) = IMATRA(ID,1) - MERGE(0., PCD3 * A_NEXT, IN_N)
                           IMATDA(ID,1) = IMATDA(ID,1) + DIAG12 + PCD2
                        END DO
                     ELSE
                        DO ID = SEG_LO, MID_LO - 1
                           C2 = CAS(ID,1,1); C3 = CAS(ID,2,1)
                           DIAG12 = -(PNH * C2)
                           PCD2 = MERGE(PN2, MERGE(PN1, PNH, MAX(C2,C3).LT.-1.E-8), MIN(C2,C3).GT.1.E-8) * C2
                           PCD3 = MERGE(PN1, MERGE(PN2, PNH, MAX(C2,C3).LT.-1.E-8), MIN(C2,C3).GT.1.E-8) * C3
                           A_NEXT = AC2(ID,2,st_kc1)
                           IN_N = (ID.GE.N_LO1 .AND. ID.LE.N_HI1) .OR. ID.GE.N_LO2
                           IMAT6U(ID,1) = IMAT6U(ID,1) + MERGE(PCD3, 0., IN_N)
                           IMATRA(ID,1) = IMATRA(ID,1) - MERGE(0., PCD3 * A_NEXT, IN_N)
                           IMATDA(ID,1) = IMATDA(ID,1) + DIAG12 + PCD2
                        END DO
                        !$OMP SIMD PRIVATE(C2, C3, DIAG12, PCD2, PCD3)
                        DO ID = MID_LO, MID_HI
                           C2 = CAS(ID,1,1); C3 = CAS(ID,2,1)
                           DIAG12 = -(PNH * C2)
                           PCD2 = MERGE(PN2, MERGE(PN1, PNH, MAX(C2,C3).LT.-1.E-8), MIN(C2,C3).GT.1.E-8) * C2
                           PCD3 = MERGE(PN1, MERGE(PN2, PNH, MAX(C2,C3).LT.-1.E-8), MIN(C2,C3).GT.1.E-8) * C3
                           IMAT6U(ID,1) = IMAT6U(ID,1) + PCD3
                           IMATDA(ID,1) = IMATDA(ID,1) + DIAG12 + PCD2
                        END DO
                        DO ID = MID_HI + 1, SEG_HI
                           C2 = CAS(ID,1,1); C3 = CAS(ID,2,1)
                           DIAG12 = -(PNH * C2)
                           PCD2 = MERGE(PN2, MERGE(PN1, PNH, MAX(C2,C3).LT.-1.E-8), MIN(C2,C3).GT.1.E-8) * C2
                           PCD3 = MERGE(PN1, MERGE(PN2, PNH, MAX(C2,C3).LT.-1.E-8), MIN(C2,C3).GT.1.E-8) * C3
                           A_NEXT = AC2(ID,2,st_kc1)
                           IN_N = (ID.GE.N_LO1 .AND. ID.LE.N_HI1) .OR. ID.GE.N_LO2
                           IMAT6U(ID,1) = IMAT6U(ID,1) + MERGE(PCD3, 0., IN_N)
                           IMATRA(ID,1) = IMATRA(ID,1) - MERGE(0., PCD3 * A_NEXT, IN_N)
                           IMATDA(ID,1) = IMATDA(ID,1) + DIAG12 + PCD2
                        END DO
                     END IF
                  END DO
               END IF
            ELSE IF (IS.EQ.MSC) THEN
               IF (PREV_SAME .AND. DO_OVERWRITE) THEN
                  DO ISEG = 1, NSEG
                     !$OMP SIMD PRIVATE(C1, C2, PCD1, DIAG12, DIAG23)
                     DO ID = IDFIRST(ISEG), IDLAST(ISEG)
                        C1 = CAS(ID,MSC-1,1)
                        C2 = CAS(ID,MSC,1)
                        PCD1 = MERGE(PN2, MERGE(PN1, PNH, MAX(C1,C2).LT.-1.E-8), MIN(C1,C2).GT.1.E-8) * C1
                        DIAG12 = -(MERGE(PN1, MERGE(PN2, PNH, MAX(C1,C2).LT.-1.E-8), MIN(C1,C2).GT.1.E-8) * C2)
                        DIAG23 = MERGE(PN2*C2 + PN1*C2, MERGE(PN1 * C2, MERGE(2.*PNH*C2, PNH*C2, C2.GT.0.), &
                           C2.LT.-1.E-8), C2.GT.1.E-8)
                        IMAT5L(ID,MSC) = -PCD1
                        IMAT6U(ID,MSC) = 0.
                        IMATDA(ID,MSC) = IMATDA(ID,MSC) + DIAG12 + DIAG23
                     END DO
                  END DO
               ELSE IF (PREV_SAME) THEN
                  DO ISEG = 1, NSEG
                     !$OMP SIMD PRIVATE(C1, C2, PCD1, DIAG12, DIAG23)
                     DO ID = IDFIRST(ISEG), IDLAST(ISEG)
                        C1 = CAS(ID,MSC-1,1)
                        C2 = CAS(ID,MSC,1)
                        PCD1 = MERGE(PN2, MERGE(PN1, PNH, MAX(C1,C2).LT.-1.E-8), MIN(C1,C2).GT.1.E-8) * C1
                        DIAG12 = -(MERGE(PN1, MERGE(PN2, PNH, MAX(C1,C2).LT.-1.E-8), MIN(C1,C2).GT.1.E-8) * C2)
                        DIAG23 = MERGE(PN2*C2 + PN1*C2, MERGE(PN1 * C2, MERGE(2.*PNH*C2, PNH*C2, C2.GT.0.), &
                           C2.LT.-1.E-8), C2.GT.1.E-8)
                        IMAT5L(ID,MSC) = IMAT5L(ID,MSC) - PCD1
                        IMATDA(ID,MSC) = IMATDA(ID,MSC) + DIAG12 + DIAG23
                     END DO
                  END DO
               ELSE
                  DO ISEG = 1, NSEG
                     SEG_LO = IDFIRST(ISEG)
                     SEG_HI = IDLAST(ISEG)
                     A1_I = MAX(SEG_LO, P_LO1); B1_I = MIN(SEG_HI, P_HI1)
                     A2_I = MAX(SEG_LO, P_LO2); B2_I = SEG_HI
                     IF (B2_I - A2_I .GT. B1_I - A1_I) THEN
                        MID_LO = A2_I; MID_HI = B2_I
                     ELSE
                        MID_LO = A1_I; MID_HI = B1_I
                     END IF
                     IF (MID_LO.GT.MID_HI) THEN
                        MID_LO = SEG_HI + 1; MID_HI = SEG_HI
                     END IF
                     IF (DO_OVERWRITE) THEN
                        DO ID = SEG_LO, MID_LO - 1
                           C1 = CAS(ID,MSC-1,1); C2 = CAS(ID,MSC,1)
                           PCD1 = MERGE(PN2, MERGE(PN1, PNH, MAX(C1,C2).LT.-1.E-8), MIN(C1,C2).GT.1.E-8) * C1
                           DIAG12 = -(MERGE(PN1, MERGE(PN2, PNH, MAX(C1,C2).LT.-1.E-8), MIN(C1,C2).GT.1.E-8) * C2)
                           A_PREV = AC2(ID,MSC-1,st_kc1)
                           IN_P = (ID.GE.P_LO1 .AND. ID.LE.P_HI1) .OR. ID.GE.P_LO2
                           IMAT5L(ID,MSC) = -MERGE(PCD1, 0., IN_P)
                           IMAT6U(ID,MSC) = 0.
                           IMATRA(ID,MSC) = IMATRA(ID,MSC) + MERGE(0., PCD1 * A_PREV, IN_P)
                           DIAG23 = MERGE(PN2*C2 + PN1*C2, MERGE(PN1 * C2, MERGE(2.*PNH*C2, PNH*C2, C2.GT.0.), &
                              C2.LT.-1.E-8), C2.GT.1.E-8)
                           IMATDA(ID,MSC) = IMATDA(ID,MSC) + DIAG12 + DIAG23
                        END DO
                        !$OMP SIMD PRIVATE(C1, C2, PCD1, DIAG12, DIAG23)
                        DO ID = MID_LO, MID_HI
                           C1 = CAS(ID,MSC-1,1); C2 = CAS(ID,MSC,1)
                           PCD1 = MERGE(PN2, MERGE(PN1, PNH, MAX(C1,C2).LT.-1.E-8), MIN(C1,C2).GT.1.E-8) * C1
                           DIAG12 = -(MERGE(PN1, MERGE(PN2, PNH, MAX(C1,C2).LT.-1.E-8), MIN(C1,C2).GT.1.E-8) * C2)
                           DIAG23 = MERGE(PN2*C2 + PN1*C2, MERGE(PN1 * C2, MERGE(2.*PNH*C2, PNH*C2, C2.GT.0.), &
                              C2.LT.-1.E-8), C2.GT.1.E-8)
                           IMAT5L(ID,MSC) = -PCD1
                           IMAT6U(ID,MSC) = 0.
                           IMATDA(ID,MSC) = IMATDA(ID,MSC) + DIAG12 + DIAG23
                        END DO
                        DO ID = MID_HI + 1, SEG_HI
                           C1 = CAS(ID,MSC-1,1); C2 = CAS(ID,MSC,1)
                           PCD1 = MERGE(PN2, MERGE(PN1, PNH, MAX(C1,C2).LT.-1.E-8), MIN(C1,C2).GT.1.E-8) * C1
                           DIAG12 = -(MERGE(PN1, MERGE(PN2, PNH, MAX(C1,C2).LT.-1.E-8), MIN(C1,C2).GT.1.E-8) * C2)
                           A_PREV = AC2(ID,MSC-1,st_kc1)
                           IN_P = (ID.GE.P_LO1 .AND. ID.LE.P_HI1) .OR. ID.GE.P_LO2
                           IMAT5L(ID,MSC) = -MERGE(PCD1, 0., IN_P)
                           IMAT6U(ID,MSC) = 0.
                           IMATRA(ID,MSC) = IMATRA(ID,MSC) + MERGE(0., PCD1 * A_PREV, IN_P)
                           DIAG23 = MERGE(PN2*C2 + PN1*C2, MERGE(PN1 * C2, MERGE(2.*PNH*C2, PNH*C2, C2.GT.0.), &
                              C2.LT.-1.E-8), C2.GT.1.E-8)
                           IMATDA(ID,MSC) = IMATDA(ID,MSC) + DIAG12 + DIAG23
                        END DO
                     ELSE
                        DO ID = SEG_LO, MID_LO - 1
                           C1 = CAS(ID,MSC-1,1); C2 = CAS(ID,MSC,1)
                           PCD1 = MERGE(PN2, MERGE(PN1, PNH, MAX(C1,C2).LT.-1.E-8), MIN(C1,C2).GT.1.E-8) * C1
                           DIAG12 = -(MERGE(PN1, MERGE(PN2, PNH, MAX(C1,C2).LT.-1.E-8), MIN(C1,C2).GT.1.E-8) * C2)
                           A_PREV = AC2(ID,MSC-1,st_kc1)
                           IN_P = (ID.GE.P_LO1 .AND. ID.LE.P_HI1) .OR. ID.GE.P_LO2
                           IMAT5L(ID,MSC) = IMAT5L(ID,MSC) - MERGE(PCD1, 0., IN_P)
                           IMATRA(ID,MSC) = IMATRA(ID,MSC) + MERGE(0., PCD1 * A_PREV, IN_P)
                           DIAG23 = MERGE(PN2*C2 + PN1*C2, MERGE(PN1 * C2, MERGE(2.*PNH*C2, PNH*C2, C2.GT.0.), &
                              C2.LT.-1.E-8), C2.GT.1.E-8)
                           IMATDA(ID,MSC) = IMATDA(ID,MSC) + DIAG12 + DIAG23
                        END DO
                        !$OMP SIMD PRIVATE(C1, C2, PCD1, DIAG12, DIAG23)
                        DO ID = MID_LO, MID_HI
                           C1 = CAS(ID,MSC-1,1); C2 = CAS(ID,MSC,1)
                           PCD1 = MERGE(PN2, MERGE(PN1, PNH, MAX(C1,C2).LT.-1.E-8), MIN(C1,C2).GT.1.E-8) * C1
                           DIAG12 = -(MERGE(PN1, MERGE(PN2, PNH, MAX(C1,C2).LT.-1.E-8), MIN(C1,C2).GT.1.E-8) * C2)
                           DIAG23 = MERGE(PN2*C2 + PN1*C2, MERGE(PN1 * C2, MERGE(2.*PNH*C2, PNH*C2, C2.GT.0.), &
                              C2.LT.-1.E-8), C2.GT.1.E-8)
                           IMAT5L(ID,MSC) = IMAT5L(ID,MSC) - PCD1
                           IMATDA(ID,MSC) = IMATDA(ID,MSC) + DIAG12 + DIAG23
                        END DO
                        DO ID = MID_HI + 1, SEG_HI
                           C1 = CAS(ID,MSC-1,1); C2 = CAS(ID,MSC,1)
                           PCD1 = MERGE(PN2, MERGE(PN1, PNH, MAX(C1,C2).LT.-1.E-8), MIN(C1,C2).GT.1.E-8) * C1
                           DIAG12 = -(MERGE(PN1, MERGE(PN2, PNH, MAX(C1,C2).LT.-1.E-8), MIN(C1,C2).GT.1.E-8) * C2)
                           A_PREV = AC2(ID,MSC-1,st_kc1)
                           IN_P = (ID.GE.P_LO1 .AND. ID.LE.P_HI1) .OR. ID.GE.P_LO2
                           IMAT5L(ID,MSC) = IMAT5L(ID,MSC) - MERGE(PCD1, 0., IN_P)
                           IMATRA(ID,MSC) = IMATRA(ID,MSC) + MERGE(0., PCD1 * A_PREV, IN_P)
                           DIAG23 = MERGE(PN2*C2 + PN1*C2, MERGE(PN1 * C2, MERGE(2.*PNH*C2, PNH*C2, C2.GT.0.), &
                              C2.LT.-1.E-8), C2.GT.1.E-8)
                           IMATDA(ID,MSC) = IMATDA(ID,MSC) + DIAG12 + DIAG23
                        END DO
                     END IF
                  END DO
               END IF
            ELSE IF (PREV_SAME .AND. NEXT_SAME) THEN
               IF (DO_OVERWRITE) THEN
                  DO ISEG = 1, NSEG
                     !$OMP SIMD PRIVATE(C1, C2, C3, PCD1, PCD2, PCD3, DIAG12)
                     DO ID = IDFIRST(ISEG), IDLAST(ISEG)
                        C1 = CAS(ID,IS-1,1)
                        C2 = CAS(ID,IS,1)
                        C3 = CAS(ID,IS+1,1)
                        PCD1 = MERGE(PN2, MERGE(PN1, PNH, MAX(C1,C2).LT.-1.E-8), MIN(C1,C2).GT.1.E-8) * C1
                        DIAG12 = -(MERGE(PN1, MERGE(PN2, PNH, MAX(C1,C2).LT.-1.E-8), MIN(C1,C2).GT.1.E-8) * C2)
                        PCD2 = MERGE(PN2, MERGE(PN1, PNH, MAX(C2,C3).LT.-1.E-8), MIN(C2,C3).GT.1.E-8) * C2
                        PCD3 = MERGE(PN1, MERGE(PN2, PNH, MAX(C2,C3).LT.-1.E-8), MIN(C2,C3).GT.1.E-8) * C3
                        IMAT5L(ID,IS) = -PCD1
                        IMAT6U(ID,IS) = PCD3
                        IMATDA(ID,IS) = IMATDA(ID,IS) + DIAG12 + PCD2
                     END DO
                  END DO
               ELSE
                  DO ISEG = 1, NSEG
                     !$OMP SIMD PRIVATE(C1, C2, C3, PCD1, PCD2, PCD3, DIAG12)
                     DO ID = IDFIRST(ISEG), IDLAST(ISEG)
                        C1 = CAS(ID,IS-1,1)
                        C2 = CAS(ID,IS,1)
                        C3 = CAS(ID,IS+1,1)
                        PCD1 = MERGE(PN2, MERGE(PN1, PNH, MAX(C1,C2).LT.-1.E-8), MIN(C1,C2).GT.1.E-8) * C1
                        DIAG12 = -(MERGE(PN1, MERGE(PN2, PNH, MAX(C1,C2).LT.-1.E-8), MIN(C1,C2).GT.1.E-8) * C2)
                        PCD2 = MERGE(PN2, MERGE(PN1, PNH, MAX(C2,C3).LT.-1.E-8), MIN(C2,C3).GT.1.E-8) * C2
                        PCD3 = MERGE(PN1, MERGE(PN2, PNH, MAX(C2,C3).LT.-1.E-8), MIN(C2,C3).GT.1.E-8) * C3
                        IMAT5L(ID,IS) = IMAT5L(ID,IS) - PCD1
                        IMAT6U(ID,IS) = IMAT6U(ID,IS) + PCD3
                        IMATDA(ID,IS) = IMATDA(ID,IS) + DIAG12 + PCD2
                     END DO
                  END DO
               END IF
            ELSE
               IF (PREV_SAME) THEN
                  P_LO1 = 1; P_HI1 = MDC; P_LO2 = MDC + 1
               END IF
               IF (NEXT_SAME) THEN
                  N_LO1 = 1; N_HI1 = MDC; N_LO2 = MDC + 1
               END IF
               DO ISEG = 1, NSEG
                  SEG_LO = IDFIRST(ISEG)
                  SEG_HI = IDLAST(ISEG)
                  A1_I = MAX(SEG_LO, P_LO1); B1_I = MIN(SEG_HI, P_HI1)
                  A2_I = MAX(SEG_LO, P_LO2); B2_I = SEG_HI
                  IF (B2_I - A2_I .GT. B1_I - A1_I) THEN
                     P_LO_S = A2_I; P_HI_S = B2_I
                  ELSE
                     P_LO_S = A1_I; P_HI_S = B1_I
                  END IF
                  A1_I = MAX(SEG_LO, N_LO1); B1_I = MIN(SEG_HI, N_HI1)
                  A2_I = MAX(SEG_LO, N_LO2); B2_I = SEG_HI
                  IF (B2_I - A2_I .GT. B1_I - A1_I) THEN
                     N_LO_S = A2_I; N_HI_S = B2_I
                  ELSE
                     N_LO_S = A1_I; N_HI_S = B1_I
                  END IF
                  MID_LO = MAX(P_LO_S, N_LO_S)
                  MID_HI = MIN(P_HI_S, N_HI_S)
                  IF (MID_LO.GT.MID_HI) THEN
                     MID_LO = SEG_HI + 1; MID_HI = SEG_HI
                  END IF
                  IF (DO_OVERWRITE) THEN
                     DO ID = SEG_LO, MID_LO - 1
                        C1 = CAS(ID,IS-1,1); C2 = CAS(ID,IS,1); C3 = CAS(ID,IS+1,1)
                        PCD1 = MERGE(PN2, MERGE(PN1, PNH, MAX(C1,C2).LT.-1.E-8), MIN(C1,C2).GT.1.E-8) * C1
                        PCD2 = MERGE(PN1, MERGE(PN2, PNH, MAX(C1,C2).LT.-1.E-8), MIN(C1,C2).GT.1.E-8) * C2
                        DIAG12 = -PCD2
                        A_PREV = AC2(ID,IS-1,st_kc1); A_NEXT = AC2(ID,IS+1,st_kc1)
                        IN_P = (ID.GE.P_LO1 .AND. ID.LE.P_HI1) .OR. ID.GE.P_LO2
                        IN_N = (ID.GE.N_LO1 .AND. ID.LE.N_HI1) .OR. ID.GE.N_LO2
                        IMAT5L(ID,IS) = -MERGE(PCD1, 0., IN_P)
                        RHS12 = MERGE(0., PCD1 * A_PREV, IN_P)
                        PCD2 = MERGE(PN2, MERGE(PN1, PNH, MAX(C2,C3).LT.-1.E-8), MIN(C2,C3).GT.1.E-8) * C2
                        PCD3 = MERGE(PN1, MERGE(PN2, PNH, MAX(C2,C3).LT.-1.E-8), MIN(C2,C3).GT.1.E-8) * C3
                        DIAG23 = PCD2
                        IMAT6U(ID,IS) = MERGE(PCD3, 0., IN_N)
                        RHS23 = MERGE(0., -PCD3 * A_NEXT, IN_N)
                        IMATDA(ID,IS) = IMATDA(ID,IS) + DIAG12 + DIAG23
                        IMATRA(ID,IS) = IMATRA(ID,IS) + RHS12 + RHS23
                     END DO
                     !$OMP SIMD PRIVATE(C1, C2, C3, PCD1, PCD2, PCD3, DIAG12)
                     DO ID = MID_LO, MID_HI
                        C1 = CAS(ID,IS-1,1); C2 = CAS(ID,IS,1); C3 = CAS(ID,IS+1,1)
                        PCD1 = MERGE(PN2, MERGE(PN1, PNH, MAX(C1,C2).LT.-1.E-8), MIN(C1,C2).GT.1.E-8) * C1
                        DIAG12 = -(MERGE(PN1, MERGE(PN2, PNH, MAX(C1,C2).LT.-1.E-8), MIN(C1,C2).GT.1.E-8) * C2)
                        PCD2 = MERGE(PN2, MERGE(PN1, PNH, MAX(C2,C3).LT.-1.E-8), MIN(C2,C3).GT.1.E-8) * C2
                        PCD3 = MERGE(PN1, MERGE(PN2, PNH, MAX(C2,C3).LT.-1.E-8), MIN(C2,C3).GT.1.E-8) * C3
                        IMAT5L(ID,IS) = -PCD1
                        IMAT6U(ID,IS) = PCD3
                        IMATDA(ID,IS) = IMATDA(ID,IS) + DIAG12 + PCD2
                     END DO
                     DO ID = MID_HI + 1, SEG_HI
                        C1 = CAS(ID,IS-1,1); C2 = CAS(ID,IS,1); C3 = CAS(ID,IS+1,1)
                        PCD1 = MERGE(PN2, MERGE(PN1, PNH, MAX(C1,C2).LT.-1.E-8), MIN(C1,C2).GT.1.E-8) * C1
                        PCD2 = MERGE(PN1, MERGE(PN2, PNH, MAX(C1,C2).LT.-1.E-8), MIN(C1,C2).GT.1.E-8) * C2
                        DIAG12 = -PCD2
                        A_PREV = AC2(ID,IS-1,st_kc1); A_NEXT = AC2(ID,IS+1,st_kc1)
                        IN_P = (ID.GE.P_LO1 .AND. ID.LE.P_HI1) .OR. ID.GE.P_LO2
                        IN_N = (ID.GE.N_LO1 .AND. ID.LE.N_HI1) .OR. ID.GE.N_LO2
                        IMAT5L(ID,IS) = -MERGE(PCD1, 0., IN_P)
                        RHS12 = MERGE(0., PCD1 * A_PREV, IN_P)
                        PCD2 = MERGE(PN2, MERGE(PN1, PNH, MAX(C2,C3).LT.-1.E-8), MIN(C2,C3).GT.1.E-8) * C2
                        PCD3 = MERGE(PN1, MERGE(PN2, PNH, MAX(C2,C3).LT.-1.E-8), MIN(C2,C3).GT.1.E-8) * C3
                        DIAG23 = PCD2
                        IMAT6U(ID,IS) = MERGE(PCD3, 0., IN_N)
                        RHS23 = MERGE(0., -PCD3 * A_NEXT, IN_N)
                        IMATDA(ID,IS) = IMATDA(ID,IS) + DIAG12 + DIAG23
                        IMATRA(ID,IS) = IMATRA(ID,IS) + RHS12 + RHS23
                     END DO
                  ELSE
                     DO ID = SEG_LO, MID_LO - 1
                        C1 = CAS(ID,IS-1,1); C2 = CAS(ID,IS,1); C3 = CAS(ID,IS+1,1)
                        PCD1 = MERGE(PN2, MERGE(PN1, PNH, MAX(C1,C2).LT.-1.E-8), MIN(C1,C2).GT.1.E-8) * C1
                        PCD2 = MERGE(PN1, MERGE(PN2, PNH, MAX(C1,C2).LT.-1.E-8), MIN(C1,C2).GT.1.E-8) * C2
                        DIAG12 = -PCD2
                        A_PREV = AC2(ID,IS-1,st_kc1); A_NEXT = AC2(ID,IS+1,st_kc1)
                        IN_P = (ID.GE.P_LO1 .AND. ID.LE.P_HI1) .OR. ID.GE.P_LO2
                        IN_N = (ID.GE.N_LO1 .AND. ID.LE.N_HI1) .OR. ID.GE.N_LO2
                        IMAT5L(ID,IS) = IMAT5L(ID,IS) - MERGE(PCD1, 0., IN_P)
                        RHS12 = MERGE(0., PCD1 * A_PREV, IN_P)
                        PCD2 = MERGE(PN2, MERGE(PN1, PNH, MAX(C2,C3).LT.-1.E-8), MIN(C2,C3).GT.1.E-8) * C2
                        PCD3 = MERGE(PN1, MERGE(PN2, PNH, MAX(C2,C3).LT.-1.E-8), MIN(C2,C3).GT.1.E-8) * C3
                        DIAG23 = PCD2
                        IMAT6U(ID,IS) = IMAT6U(ID,IS) + MERGE(PCD3, 0., IN_N)
                        RHS23 = MERGE(0., -PCD3 * A_NEXT, IN_N)
                        IMATDA(ID,IS) = IMATDA(ID,IS) + DIAG12 + DIAG23
                        IMATRA(ID,IS) = IMATRA(ID,IS) + RHS12 + RHS23
                     END DO
                     !$OMP SIMD PRIVATE(C1, C2, C3, PCD1, PCD2, PCD3, DIAG12)
                     DO ID = MID_LO, MID_HI
                        C1 = CAS(ID,IS-1,1); C2 = CAS(ID,IS,1); C3 = CAS(ID,IS+1,1)
                        PCD1 = MERGE(PN2, MERGE(PN1, PNH, MAX(C1,C2).LT.-1.E-8), MIN(C1,C2).GT.1.E-8) * C1
                        DIAG12 = -(MERGE(PN1, MERGE(PN2, PNH, MAX(C1,C2).LT.-1.E-8), MIN(C1,C2).GT.1.E-8) * C2)
                        PCD2 = MERGE(PN2, MERGE(PN1, PNH, MAX(C2,C3).LT.-1.E-8), MIN(C2,C3).GT.1.E-8) * C2
                        PCD3 = MERGE(PN1, MERGE(PN2, PNH, MAX(C2,C3).LT.-1.E-8), MIN(C2,C3).GT.1.E-8) * C3
                        IMAT5L(ID,IS) = IMAT5L(ID,IS) - PCD1
                        IMAT6U(ID,IS) = IMAT6U(ID,IS) + PCD3
                        IMATDA(ID,IS) = IMATDA(ID,IS) + DIAG12 + PCD2
                     END DO
                     DO ID = MID_HI + 1, SEG_HI
                        C1 = CAS(ID,IS-1,1); C2 = CAS(ID,IS,1); C3 = CAS(ID,IS+1,1)
                        PCD1 = MERGE(PN2, MERGE(PN1, PNH, MAX(C1,C2).LT.-1.E-8), MIN(C1,C2).GT.1.E-8) * C1
                        PCD2 = MERGE(PN1, MERGE(PN2, PNH, MAX(C1,C2).LT.-1.E-8), MIN(C1,C2).GT.1.E-8) * C2
                        DIAG12 = -PCD2
                        A_PREV = AC2(ID,IS-1,st_kc1); A_NEXT = AC2(ID,IS+1,st_kc1)
                        IN_P = (ID.GE.P_LO1 .AND. ID.LE.P_HI1) .OR. ID.GE.P_LO2
                        IN_N = (ID.GE.N_LO1 .AND. ID.LE.N_HI1) .OR. ID.GE.N_LO2
                        IMAT5L(ID,IS) = IMAT5L(ID,IS) - MERGE(PCD1, 0., IN_P)
                        RHS12 = MERGE(0., PCD1 * A_PREV, IN_P)
                        PCD2 = MERGE(PN2, MERGE(PN1, PNH, MAX(C2,C3).LT.-1.E-8), MIN(C2,C3).GT.1.E-8) * C2
                        PCD3 = MERGE(PN1, MERGE(PN2, PNH, MAX(C2,C3).LT.-1.E-8), MIN(C2,C3).GT.1.E-8) * C3
                        DIAG23 = PCD2
                        IMAT6U(ID,IS) = IMAT6U(ID,IS) + MERGE(PCD3, 0., IN_N)
                        RHS23 = MERGE(0., -PCD3 * A_NEXT, IN_N)
                        IMATDA(ID,IS) = IMATDA(ID,IS) + DIAG12 + DIAG23
                        IMATRA(ID,IS) = IMATRA(ID,IS) + RHS12 + RHS23
                     END DO
                  END IF
               END DO
            END IF
         END DO
      END BLOCK
   ELSE
      direction_loop: do IDDUM = WINDOW%IDDLOW, WINDOW%IDDTOP
         ID = IDDUM
         IF (ID.LT.1) ID = ID + MDC
         IF (ID.GT.MDC) ID = ID - MDC
         IF (WINDOW%ISCMIN(ID).EQ.0) CYCLE direction_loop
         do IS = WINDOW%ISCMIN(ID), WINDOW%ISCMAX(ID)
            A1 = 0.
            A3 = 0.
            C2 = CAS(ID,IS,1)
            IF ( IS .EQ. 1 ) THEN
               C1   = 0.
               A1   = 0.
               BIN1 = .FALSE.
               C3   = CAS(ID,IS+1,1)
               BIN3 = ANYBIN(ID,IS+1)
               IF (.NOT.BIN3) A3 = AC2(ID,IS+1,st_kc1)
               DS   = SPCSIG(IS+1) - SPCSIG(IS)
               S1 = 0.
               S3 = SPCSIG(IS+1)
            ELSE IF ( IS .EQ. MSC ) THEN
               C1   = CAS(ID,IS-1,1)
               BIN1 = ANYBIN(ID,IS-1)
               IF (.NOT.BIN1) A1 = AC2(ID,IS-1,st_kc1)
               C3   = C2
               A3   = 0.
               BIN3 = .FALSE.
               DS   = SPCSIG(IS) - SPCSIG(IS-1)
               S1 = SPCSIG(IS-1)
               S3 = 0.
            ELSE
               C1   = CAS(ID,IS-1,1)
               C3   = CAS(ID,IS+1,1)
               BIN1 = ANYBIN(ID,IS-1)
               BIN3 = ANYBIN(ID,IS+1)
               IF (.NOT.BIN1) A1 = AC2(ID,IS-1,st_kc1)
               IF (.NOT.BIN3) A3 = AC2(ID,IS+1,st_kc1)
               DS   = 0.5 * ( SPCSIG(IS+1) - SPCSIG(IS-1) )
               S1 = SPCSIG(IS-1)
               S3 = SPCSIG(IS+1)
            END IF

            PNH = 1. / (2. * DS)
            PN1 =  (1. - PNUMS(PNUMS_CSS) ) * PNH
            PN2 =  (1. + PNUMS(PNUMS_CSS) ) * PNH

!            *** fill the lower diagonal and the diagonal ***

            IF ( C1 .GT. 1.E-8 .AND. C2 .GT. 1.E-8 ) THEN
               PCD1 = PN2 * C1
               PCD2 = PN1 * C2
            ELSE IF ( C1 .LT. -1.E-8 .AND. C2 .LT. -1.E-8 ) THEN
               PCD1 = PN1 * C1
               PCD2 = PN2 * C2
            ELSE
               PCD1 = PNH * C1
               PCD2 = PNH * C2
            END IF

            RHS12 = 0.
            TC12  = 0.
            IF ( IS .EQ. 1 .AND. C2.LT.0.) THEN
!              fully upwind approximation at the boundary of the frequency space
               DIAG12 = - PCD1 - PCD2
            ELSE
               DIAG12 = - PCD2
               IF (BIN1) THEN
                  IMAT5L(ID,IS) = IMAT5L(ID,IS) - PCD1
               ELSE
                  RHS12 = PCD1 * A1
                  TC12  = RHS12* S1
               ENDIF
            ENDIF

            IF ( C2 .GT. 1.E-8 .AND. C3 .GT. 1.E-8 ) THEN
               PCD2 = PN2 * C2
               PCD3 = PN1 * C3
            ELSE IF ( C2 .LT. -1.E-8 .AND. C3 .LT. -1.E-8 ) THEN
               PCD2 = PN1 * C2
               PCD3 = PN2 * C3
            ELSE
               PCD2 = PNH * C2
               PCD3 = PNH * C3
            END IF

            RHS23 = 0.
            TC23  = 0.
            IF (IS .EQ. MSC .AND. C2.GT.0.) THEN
!              full upwind approximation at the boundary
               DIAG23 = PCD2 + PCD3
            ELSE
               DIAG23 = PCD2
               IF (BIN3) THEN
                  IMAT6U(ID,IS) = IMAT6U(ID,IS) + PCD3
               ELSE
                  RHS23 = - PCD3 * A3
                  TC23  = RHS23 * S3
               ENDIF
            ENDIF
            IMATDA(ID,IS) = IMATDA(ID,IS) + DIAG12 + DIAG23
            IMATRA(ID,IS) = IMATRA(ID,IS) + RHS12 + RHS23
            IF (KEEP_TRAN) THEN
               TRAC0(ID,IS,3) = TRAC0(ID,IS,3) - TC12 - TC23
               TRAC1(ID,IS,3) = TRAC1(ID,IS,3) + DIAG12 + DIAG23
            END IF
         end do
      end do direction_loop
   END IF

!     *** test output ***

   IF ( TESTFL .AND. ITEST .GE. 35 ) THEN
      WRITE(PRINTF,"(' STRSSI: POINT IDDLOW IDDTOP  :',3I5)") st_kc1, WINDOW%IDDLOW, WINDOW%IDDTOP
      WRITE(PRINTF,"(' STRSSI: CSS                  :',2E12.4)") PNUMS(PNUMS_CSS)
      WRITE(PRINTF,*)
      WRITE(PRINTF,*) ' matrix coefficients in STRSSI'
      WRITE(PRINTF,*)
      WRITE(PRINTF,*) &
         '   IS   ID    IMAT5L       IMATDA       IMAT6U    IMATRA    CAS'
      DO IDDUM = WINDOW%IDDLOW, WINDOW%IDDTOP
         ID = IDDUM
         IF (ID.LT.1) ID = ID + MDC
         IF (ID.GT.MDC) ID = ID - MDC
         IF (WINDOW%ISCMIN(ID).GT.0) THEN
            DO IS = WINDOW%ISCMIN(ID), WINDOW%ISCMAX(ID)
               WRITE(PRINTF,"(1X,2I4,4X,4E12.4,E10.2)") IS, ID, IMAT5L(ID,IS),IMATDA(ID,IS), &
                  IMAT6U(ID,IS),IMATRA(ID,IS),CAS(ID,IS,1)
            ENDDO
         ENDIF
      ENDDO
   END IF

!     End of subroutine STRSSI
   RETURN
end subroutine STRSSI

!****************************************************************

SUBROUTINE STRSSB (WINDOW  ,CAX     ,CAY     , &
   CAS     ,AC2     ,SPCSIG  ,IMATRA  , &
   ANYBLK  ,RDX     ,RDY     ,TRAC0   ,st_kc1  ,st_n, TESTFL)

!****************************************************************

   USE swan_service_interfaces, ONLY: STRACE
   USE swan_physics_selection
   USE swan_numerics
   USE swan_computational_grid
   USE swan_spectral_grid
   USE swan_diagnostics_level
   USE swan_io_units

   IMPLICIT NONE(TYPE, EXTERNAL)

!  Stencil point and width passed explicitly by ACTION/SwanTranspAc.

!   --|-----------------------------------------------------------|--
!     | Delft University of Technology                            |
!     | Faculty of Civil Engineering and Geosciences              |
!     | Environmental Fluid Mechanics Section                     |
!     | P.O. Box 5048, 2600 GA  Delft, The Netherlands            |
!     |                                                           |
!     | Programmers: The SWAN team                                |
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
!  0. Authors
!
!     30.72: IJsbrand Haagsma
!     40.41: Marcel Zijlema
!     41.07: Marcel Zijlema
!
!  1. Updates
!
!     30.72, Feb. 98: Introduced generic names XCGRID, YCGRID and SPCSIG for SWAN
!     40.41, Oct. 04: common blocks replaced by modules, include files removed
!     41.07, Jul. 09: also central scheme blended with upwind scheme
!
!  2. Purpose
!
!     comp. of @[CAS AC2]/@S initial & boundary with an explicit
!     scheme. The energy near the blocking point is removed
!     from the spectrum based on a CFL criterion
!
!     The frequencies beyond ISSTOP are blocked in a 1-D situation
!     For a 2-D case the situation is somewhat more complicated (
!     see below)
!
!
!        ^  |                       1-D case
!     E()|  |          *            ========
!           |        *   *
!           |              *
!           |       *        *      / blocking frequency
!           |                .... /
!           |      *         ....| *
!           |        SWEEP 1 ....| o o *
!           |     *          ....| o o o o o*
!          0---------------------|-----------|---------
!           0                  ISSTOP       MSC   --> s
!
!                           -|---|-
!                              ^
!                              |---- CFL > 0.5sqrt(2) -> ANYBLK = true
!
!
!               ANYBIN = TRUE     ANYBIN = FALSE
!           |--------------------|-----------|
!
!
!  3. Method
!
!     Compute the derivative in s-direction:
!     The nearby points are indicated with the index IC (see
!     FUNCTION ICODE(_,_):
!     Central grid point     : IC = 1
!     Point in X-direction   : IC = 2
!     Point in Y-direction   : IC = 3
!
!     @[CAS AC2]
!     --------- =
!        @S
!
!     CAS*AC2(ID,IS) - CAS*AC2(ID,IS-1)     F(IS+0.5) - F(IS-0.5)
!     ---------------------------------- = -----------------------
!                   DS                                DS
!
!                  /  CAS(IS+0.5) * ( (1-0.5mu)*AC2(IS+1) + 0.5mu*AC2(IS) )    IF CAS(IS+0.5) < 0
!     F(IS+0.5) =  |
!                  \  CAS(IS+0.5) * ( (1-0.5mu)*AC2(IS) + 0.5mu*AC2(IS+1) )    IF CAS(IS+0.5) > 0
!
!                  /  CAS(IS-0.5) * ( (1-0.5mu)*AC2(IS-1) + 0.5mu*AC2(IS) )    IF CAS(IS-0.5) > 0
!     F(IS-0.5) =  |
!                  \  CAS(IS-0.5) * ( (1-0.5mu)*AC2(IS) + 0.5mu*AC2(IS-1) )    IF CAS(IS-0.5) < 0
!
!     with
!
!           0 <= mu <= 1 a blending factor
!
!           mu = 0 corresponds to 1st order upwind scheme
!           mu = 1 corresponds to 2nd order central scheme
!
!           default value, mu = 0.5
!
!    and
!
!           CAS(IS+0.5) = ( CAS(IS+1) + CAS(IS) ) / 2.
!
!           CAS(IS-0.5) = ( CAS(IS) + CAS(IS-1) ) / 2.
!
!
!     ------------------------------------------------------------
!     Courant-Friedlich-Levich criterion :
!
!                  | Cs |
!                  | -- |
!                  | ds |         <
!               ---------------   =  0.5 * sqrt(2.0)
!      CFL  =  | Cx |   | Cy |
!              | -- | + | -- |
!              | dx |   | dy |
!
!     For a bin in which the CFL criterion is larger two
!     ways are possible:
!
!            1)  Cs can be limited
!            2)  Action in bin can be set equal zero
!
!     --------------------------------------------------------------
!
!  4. Argument variables
!
!     SPCSIG: Relative frequencies in computational domain in sigma-space

!     TESTFL : whether the grid point is a test point
   LOGICAL, INTENT(IN) :: TESTFL
   INTEGER, INTENT(IN) :: st_kc1, st_n
   REAL    SPCSIG(MSC)

!        IC          Dummy variable: ICode gridpoint:
!                      IC = 1  Top or Bottom gridpoint
!                      IC = 2  Left or Right gridpoint
!                      IC = 3  Central gridpoint
!                    Whether which value IC has, depends of the sweep
!                    If necessary IC can be enlarged by increasing
!                    the array size of ICMAX
!        IX          Counter of gridpoints in x-direction
!        IY          Counter of gridpoints in y-direction
!        IS          Counter of relative frequency band
!        ID          Counter of directional distribution
!        ICMAX       Maximum counter for the points of the molecule
!        MXC         Maximum counter of gridpoints in x-direction
!        MYC         Maximum counter of gridpoints in y-direction
!        MSC         Maximum counter of relative frequency
!        MDC         Maximum counter of directional distribution
!        ST_KC1      Grid address of the grid point being computed
!        ST_N        Number of points of the molecule (ICMAX); last
!                    dimension of CAS, CAX and CAY
!        WINDOW      Spectral window of the sweep (spectral_window_t); used
!                    are ISSTOP, the maximum frequency counter for wave
!                    components that are propagated within a sweep,
!                    IDCMIN and IDCMAX, the minimum and maximum direction
!                    per frequency, and IDDLOW and IDDTOP, the minimum and
!                    maximum direction that is propagated within a sweep
!
!        REALS:
!        ---------
!
!        FSA_        Dummy variable
!
!        one and more dimensional arrays:
!        ---------------------------------
!
!        AC2     4D  Action density as function of D,S,X,Y at time T
!        CAS     3D  Wave transport velocity in S-dirction, function of
!                    (ID,IS,IC)
!        CAX, CAY    Propagation velocities in x-y space
!        IMATRA  2D  Coefficients of right hand side of matrix
!        ISCMIN  1D  Diractional dependent counter
!        ISCMIN  1D  Directional dependent counter
!        ANYBLK  2D  Determines if a bin is BLOCKED by a counter current
!                    based on a CFL criterion
!
!     5. SUBROUTINES CALLING
!
!        ACTION
!
!     6. SUBROUTINES USED
!
!        ---
!
!     7. Common blocks used
!
!
!     8. REMARKS
!
!        ---
!
!     9. STRUCTURE
!
!   ------------------------------------------------------------
!   For every S and D-direction in direction of sweep do,
!     Determine if CFL criterion is satisfied
!     Compute the derivative in s-direction:
!     ---------------------------------------------------------
!     Compute transportation terms
!     Store the terms in the array IMATRA
!   -------------------------------------------------------------
!   End of STRSSB
!   -------------------------------------------------------------
!
!     10. SOURCE
!
!************************************************************************

   TYPE(spectral_window_t), INTENT(IN) :: WINDOW
   INTEGER, SAVE :: IENT = 0
   INTEGER  IS      ,ID      ,IDDUM

   REAL     FSA     ,FLEFT   ,FRGHT   ,DS      ,CFLMAX  ,CFLCEN  , &
      CAXCEN  ,CAYCEN  ,CASCEN  ,TX      ,TY      ,TS      , &
      CASL    ,CASR    ,PN1     ,PN2

   REAL     CAS(MDC,MSC,st_n)       , &
      CAX(MDC,MSC,st_n)       , &
      CAY(MDC,MSC,st_n)       , &
      AC2(MDC,MSC,MCGRD)       , &
      IMATRA(MDC,MSC)          , &
      RDX(*)                   , &
      RDY(*)
!  RDX/RDY assumed-size: the unstructured caller passes a 2-element array and
!  STRSSB only reads RDX(1:2). The module's explicit interface rejected the old
!  RDX(MICMAX) declaration against that shorter actual argument.
   REAL  :: TRAC0(MDC,MSC,MTRNP)

   LOGICAL  ANYBLK(MDC,MSC)

   IF (LTRACE) CALL STRACE (IENT,'STRSSB')

!     --- determine blending factor

   PN1 = 0.5*(1.+PNUMS(PNUMS_CSS))
   PN2 = 0.5*(1.-PNUMS(PNUMS_CSS))

!     *** initialization of ANYBLK and CFLMAX value ***

   DO IS = 1, MSC
      DO ID = 1, MDC
         ANYBLK(ID,IS) = .FALSE.
      ENDDO
   ENDDO
   CFLMAX = PNUMS(PNUMS_CFLFR)

   DO IS = 1, WINDOW%ISSTOP
      IF ( IS .EQ. 1 ) THEN
         DS = SPCSIG(IS+1) - SPCSIG(IS)
      ELSE IF ( IS .EQ. MSC ) THEN
         DS = SPCSIG(IS) - SPCSIG(IS-1)
      ELSE
         DS = 0.5 * ( SPCSIG(IS+1) - SPCSIG(IS-1) )
      END IF
      DO IDDUM = WINDOW%IDCMIN(IS), WINDOW%IDCMAX(IS)
         ID = IDDUM
         IF (ID.LT.1) ID = ID + MDC
         IF (ID.GT.MDC) ID = ID - MDC
         CAXCEN = ABS ( CAX(ID,IS,1) )
         CAYCEN = ABS ( CAY(ID,IS,1) )
         CASCEN = ABS ( CAS(ID,IS,1) )

         TX     = RDX(1) * CAXCEN + RDX(2) * CAXCEN
         TY     = RDY(1) * CAYCEN + RDY(2) * CAYCEN

         TS     = CASCEN / DS
         CFLCEN = TS / MAX( 1.E-20 , ( TX + TY ) )
         FRGHT = 0.
         FLEFT = 0.

!         *** check if a bin can be propagated or if it is blocked ***

         IF ( CFLCEN .GT. CFLMAX ) THEN

!           *** de-activate bin in solver by ANYBLK ***

            ANYBLK(ID,IS) = .TRUE.

         ELSE

!           *** calculate transport in frequency space ***

            IF ( IS .EQ. 1 ) THEN
!             *** for first point an upwind scheme is used ***
               CASR  = 0.5 * ( CAS(ID,IS,1) + CAS(ID,IS+1,1) )
               IF ( CASR .LT. 0. ) THEN
                  FRGHT = CASR * AC2(ID,IS+1,st_kc1)
               ELSE
                  FRGHT = CASR * AC2(ID,IS  ,st_kc1)
               END IF
               FLEFT = 0.
            ELSE IF ( IS .EQ. MSC ) THEN
!             *** for the last discrete point in frequency space ***
!             *** an upwind scheme is used                       ***
               CASL = CAS(ID,IS-1,1)
               CASR = CAS(ID,IS  ,1)
               IF ( CASL .LT. 0. ) THEN
                  FLEFT = CASL * AC2(ID,IS  ,st_kc1)
               ELSE
                  FLEFT = CASL * AC2(ID,IS-1,st_kc1)
               END IF
               IF ( CASR .LT. 0. ) THEN
!               *** assumption has been made that the flux is ***
!               *** zero for the bin beyond MSC               ***
                  FRGHT = 0.
               ELSE
                  FRGHT = CASR * AC2(ID,IS,st_kc1)
               END IF
            ELSE
!             *** point in frequency range ***
               CASL  = 0.5 * ( CAS(ID,IS,1) + CAS(ID,IS-1,1) )
               CASR  = 0.5 * ( CAS(ID,IS,1) + CAS(ID,IS+1,1) )
               IF ( CASL .LT. 0. ) THEN
                  FLEFT = CASL * ( PN1*AC2(ID,IS  ,st_kc1) + &
                     PN2*AC2(ID,IS-1,st_kc1) )
               ELSE
                  FLEFT = CASL * ( PN1*AC2(ID,IS-1,st_kc1) + &
                     PN2*AC2(ID,IS  ,st_kc1) )
               END IF
               IF ( CASR .LT. 0. ) THEN
                  FRGHT = CASR * ( PN1*AC2(ID,IS+1,st_kc1) + &
                     PN2*AC2(ID,IS  ,st_kc1) )
               ELSE
                  FRGHT = CASR * ( PN1*AC2(ID,IS  ,st_kc1) + &
                     PN2*AC2(ID,IS+1,st_kc1) )
               END IF
            END IF

            FSA  = ( FRGHT - FLEFT ) / DS

!           *** all the terms are known, store in IMATRA ***

            IMATRA(ID,IS) = IMATRA(ID,IS) - FSA
            TRAC0(ID,IS,3) = TRAC0(ID,IS,3) + FSA
         ENDIF

!         *** test output ***

         IF ( ITEST .GE. 50 .AND. TESTFL ) THEN
            WRITE(PRINTF,"(' STRSSB: FR FL CFLC ANYBLK:',2I3,3E12.4,L3)") IS,ID,FRGHT,FLEFT,CFLCEN,ANYBLK(ID,IS)
         END IF

      ENDDO
   ENDDO

!     *** test output ***

   IF ( ITEST .GE. 50 .AND. TESTFL ) THEN
      WRITE(PRINTF,"(' BLOCKB : MDC MSC MCGRD    : ',3I5)") MDC,MSC,MCGRD
      WRITE(PRINTF,"(' BLOCKB : POINT ISSTOP CFLMAX: ',2I5,F8.4)") st_kc1, WINDOW%ISSTOP, CFLMAX
      WRITE(PRINTF,"(' Active bins within a sweep  -> ID: ',I3,' to ',I3)") WINDOW%IDDLOW, WINDOW%IDDTOP
      WRITE(PRINTF,*)
      WRITE(PRINTF,*)(' Propagation of bin if blocking can occur')
      WRITE(PRINTF,*)('   1) No blocking of bin -> ANYBLK = .F.')
      WRITE(PRINTF,*)('   2) Blocking of bin    -> ANYBLK = .T.')
      WRITE(PRINTF,*)
      DO IDDUM = WINDOW%IDDTOP+1, WINDOW%IDDLOW-1, -1
         ID = MOD ( IDDUM - 1 + MDC, MDC) + 1
         WRITE(PRINTF,"(I4,25L3)") ID, (ANYBLK(ID,IS),IS=1,MIN(WINDOW%ISSTOP,25))
      ENDDO
      WRITE(PRINTF,"(6X,'1',9X,5(I3,12X))")(IS, IS=1+4, MIN(WINDOW%ISSTOP,25), 5 )
      WRITE(PRINTF,*)

   ENDIF

!     End of subroutine STRSSB
   RETURN
end subroutine STRSSB

!****************************************************************

SUBROUTINE STRSD (DD      ,WINDOW  , &
   CAD     ,IMATLA  ,IMATDA  ,IMATUA  , &
   IMATRA  ,AC2     , &
   ANYBIN  ,LEAKC1  ,TRAC0   ,TRAC1   ,st_kc1  ,st_n, TESTFL, STORE_TRAN, OVERWRITE)

!****************************************************************

   USE swan_service_interfaces, ONLY: STRACE
   USE swan_physics_selection
   USE swan_numerics
   USE swan_computational_grid
   USE swan_spectral_grid
   USE swan_diagnostics_level
   USE swan_io_units

   LOGICAL, INTENT(IN) :: TESTFL
   LOGICAL, INTENT(IN), OPTIONAL :: STORE_TRAN, OVERWRITE
   INTEGER, INTENT(IN) :: st_kc1, st_n

!  TESTFL says whether the grid point is a test point.

!  Stencil point and width passed explicitly by ACTION/SwanTranspAc.

!   --|-----------------------------------------------------------|--
!     | Delft University of Technology                            |
!     | Faculty of Civil Engineering and Geosciences              |
!     | Environmental Fluid Mechanics Section                     |
!     | P.O. Box 5048, 2600 GA  Delft, The Netherlands            |
!     |                                                           |
!     | Programmers: The SWAN team                                |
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
!     1. UPDATE
!
!        40.41, Oct. 04: common blocks replaced by modules, include files removed
!        40.85, Aug. 08: store theta-propagation for output purposes
!
!     2. PURPOSE
!
!        comp. of @[CAD AC2]/@D initial & boundary
!
!     3. METHOD
!
!        Compute the derivative in D-direction only n the central
!        gridpoint considered:
!                                Central grid point     : IC = 1
!
!       Depending on the parameter PNUMS(6) either a central difference
!       scheme (PNUMS(6) = 0) or an upstream scheme (PNUMS(6) = 1) is
!       used. Points 1, 2 and 3 are three consecutive points on the
!       T-axis. 2 is the central point for which @(C*A)/@THETA and
!       @(C*W*A)/@THETA is computed.
!
!                 1       2       3
!              ---O-------O-------O--- > THETA
!
!
!        PNUMS() = 0.  central difference scheme
!        PNUMS() = 1.  upwind scheme
!
!        @[CAD AC2]
!        ----------  =
!           @D
!
!        CAD(ID+1,IS,1) AC2(ID+1,IS,IX,IY) - CAD(ID-1,IS,1) AC2(ID-1,IS,IX,IY)
!        --------------------------------------------------------------------
!                                         2*DD
!
!     4. PARAMETERLIST
!
!        IC          Dummy variable: ICode gridpoint:
!                      IC = 1  Top or Bottom gridpoint
!                      IC = 2  Left or Right gridpoint
!                      IC = 3  Central gridpoint
!                    Whether which value IC has, depends of the sweep
!                    If necessary IC can be enlarged by increasing
!                    the array size of ICMAX
!        IS          Counter of relative frequency band
!        ID          Counter of directional distribution
!        ICMAX       Maximum counter for the points of the molecule
!        MXC         Maximum counter of gridpoints in x-direction
!        MYC         Maximum counter of gridpoints in y-direction
!        MSC         Maximum counter of relative frequency
!        MDC         Maximum counter of directional distribution
!        FULCIR      logical: if true, computation on a full circle
!
!        REALS:
!        ---------
!
!        DD          Width of spectral direction band
!        PNH         Equal to (1/2)*DD
!        PI          (3,14)
!
!        one and more dimensional arrays:
!        ---------------------------------
!
!        CAD     3D  Wave transport velocity in S-dirction, function of
!                    (ID,IS,IC)
!        IMATDA  2D  Coefficients of diagonal of matrix
!        IMATLA  2D  Coefficients of lower diagonal of matrix
!        IMATUA  2D  Coefficients of upper diagonal of matrix
!        IDCMIN  1D  frequency dependent counter
!        IDCMIN  1D  frequency dependent counter
!        ANYBIN  2D  see subr SWPSEL
!        LEAKC1  2D  leak coefficient
!
!     5. SUBROUTINES CALLING
!
!        ACTION
!
!     6. SUBROUTINES USED
!
!        ---
!
!     7. Common blocks used
!
!
!     8. REMARKS
!
!        ---
!
!     9. STRUCTURE
!
!   -----------------------------------------------------------
!   For every S and D-direction in direction of sweep do
!     Compute the derivative in D-direction:
!     ---------------------------------------------------------
!     Store the results of the transport terms in the
!     arrays IMATDA, IMATLA, IMATUA
!   -------------------------------------------------------------
!   End of STRSD
!   ------------------------------------------------------------
!
!     10. SOURCE
!
!****************************************************************

   LOGICAL  BIN1, BIN2, BIN3

   TYPE(spectral_window_t), INTENT(IN) :: WINDOW
   INTEGER, SAVE :: IENT = 0
   INTEGER  IS    ,ID    ,IIDM  ,IIDP  ,IDDUM

   REAL     DD, PNH, PN1, PN2, A1, A3, C1, C2, C3
   REAL     DIAG12, DIAG23, PCD1, PCD2, PCD3, RHS12, RHS23

   REAL     AC2(MDC,MSC,MCGRD)         , &
      CAD(MDC,MSC,st_n)         , &
      IMATLA(MDC,MSC)            , &
      IMATDA(MDC,MSC)            , &
      IMATUA(MDC,MSC)            , &
      IMATRA(MDC,MSC)            , &
      LEAKC1(MDC,MSC)
   REAL  :: TRAC0(MDC,MSC,MTRNP)
   REAL  :: TRAC1(MDC,MSC,MTRNP)

   LOGICAL  ANYBIN(MDC,MSC)
   LOGICAL :: KEEP_TRAN, DO_OVERWRITE, FULL_SECT, POS, NEG
   INTEGER :: DLO, DHI, ND, K, NSEG, ISEG, IDFIRST(2), IDLAST(2), OFF, LEN_SEG
   REAL :: PCD1_L, PCD2_L, PCD2_R, PCD3_R
   REAL :: C_LOC(0:73), F1(0:72), F2(0:72)

   IF (LTRACE) CALL STRACE (IENT,'STRSD')
   KEEP_TRAN = .TRUE.
   IF (PRESENT(STORE_TRAN)) KEEP_TRAN = STORE_TRAN
   DO_OVERWRITE = .FALSE.
   IF (PRESENT(OVERWRITE)) DO_OVERWRITE = OVERWRITE

   PNH = 1. / (2. * DD)
   PN1 =  (1. - PNUMS(PNUMS_CDD) ) * PNH
   PN2 =  (1. + PNUMS(PNUMS_CDD) ) * PNH

   IF (FULCIR .AND. WINDOW%exact_sector .AND. .NOT.KEEP_TRAN .AND. MDC.LE.72) THEN
!     On a full circle with one contiguous sector per frequency, evaluate
!     every face flux once in a branchless SIMD loop and update the matrix
!     across contiguous direction segments. When all frequencies share the
!     same sector (no current), segment bounds are hoisted out of the
!     frequency loop and interior sectors read CAD directly without copying.
      IF (WINDOW%same_range .AND. WINDOW%ISSTOP.GE.1) THEN
!        Every frequency shares one direction range, so segment bounds and
!        neighbour indices IIDM/IIDP are computed once outside the IS loop.
         DLO = WINDOW%IDCMIN(1)
         DHI = WINDOW%IDCMAX(1)
         ND = DHI - DLO + 1
         FULL_SECT = (ND.EQ.MDC)
         NSEG = WINDOW%nseg
         IDFIRST = WINDOW%seg_first
         IDLAST = WINDOW%seg_last
         IIDM = IDFIRST(1) - 1
         IF (IIDM.LT.1) IIDM = MDC
         IIDP = IDLAST(NSEG) + 1
         IF (IIDP.GT.MDC) IIDP = 1
         IF (NSEG.EQ.1 .AND. IDFIRST(1).GT.1 .AND. IDLAST(1).LT.MDC) THEN
!           The sector and both of its neighbouring bins (IDFIRST-1 and
!           IDLAST+1) lie strictly inside 1..MDC, so CAD(:,IS,1) is already
!           contiguous and does not need to be copied into C_LOC.
!           MIN(C1,C2) > 1e-8 is equivalent to (C1 > 1e-8 .AND. C2 > 1e-8),
!           and MAX(C1,C2) < -1e-8 to (C1 < -1e-8 .AND. C2 < -1e-8), halving
!           the SIMD comparisons per face with identical selection.
            ID = IDFIRST(1) - 1
            IF (DO_OVERWRITE) THEN
               DO IS = 1, WINDOW%ISSTOP
                  !$OMP SIMD PRIVATE(C1, C2, POS, NEG)
                  DO K = 0, ND
                     C1 = CAD(ID + K, IS, 1)
                     C2 = CAD(ID + K + 1, IS, 1)
                     POS = MIN(C1, C2).GT.1.E-8
                     NEG = MAX(C1, C2).LT.-1.E-8
                     F1(K) = MERGE(PN2, MERGE(PN1, PNH, NEG), POS) * C1
                     F2(K) = MERGE(PN1, MERGE(PN2, PNH, NEG), POS) * C2
                  END DO
                  !$OMP SIMD
                  DO K = 1, ND
                     IMATLA(ID + K, IS) = -F1(K - 1)
                     IMATUA(ID + K, IS) =  F2(K)
                     IMATDA(ID + K, IS) = IMATDA(ID + K, IS) + (-F2(K - 1)) + F1(K)
                  END DO
                  IMATLA(IDFIRST(1), IS) = 0.
                  IMATUA(IDLAST(1), IS) = 0.
                  IMATRA(IDFIRST(1), IS) = IMATRA(IDFIRST(1), IS) + F1(0) * AC2(IIDM, IS, st_kc1)
                  IMATRA(IDLAST(1), IS) = IMATRA(IDLAST(1), IS) - F2(ND) * AC2(IIDP, IS, st_kc1)
               END DO
            ELSE
               DO IS = 1, WINDOW%ISSTOP
                  !$OMP SIMD PRIVATE(C1, C2, POS, NEG)
                  DO K = 0, ND
                     C1 = CAD(ID + K, IS, 1)
                     C2 = CAD(ID + K + 1, IS, 1)
                     POS = MIN(C1, C2).GT.1.E-8
                     NEG = MAX(C1, C2).LT.-1.E-8
                     F1(K) = MERGE(PN2, MERGE(PN1, PNH, NEG), POS) * C1
                     F2(K) = MERGE(PN1, MERGE(PN2, PNH, NEG), POS) * C2
                  END DO
                  !$OMP SIMD
                  DO K = 1, ND
                     IMATLA(ID + K, IS) = IMATLA(ID + K, IS) - F1(K - 1)
                     IMATUA(ID + K, IS) = IMATUA(ID + K, IS) + F2(K)
                     IMATDA(ID + K, IS) = IMATDA(ID + K, IS) + (-F2(K - 1)) + F1(K)
                  END DO
                  IMATLA(IDFIRST(1), IS) = IMATLA(IDFIRST(1), IS) + F1(0)
                  IMATUA(IDLAST(1), IS) = IMATUA(IDLAST(1), IS) - F2(ND)
                  IMATRA(IDFIRST(1), IS) = IMATRA(IDFIRST(1), IS) + F1(0) * AC2(IIDM, IS, st_kc1)
                  IMATRA(IDLAST(1), IS) = IMATRA(IDLAST(1), IS) - F2(ND) * AC2(IIDP, IS, st_kc1)
               END DO
            END IF
         ELSE
            DO IS = 1, WINDOW%ISSTOP
               C_LOC(0) = CAD(IIDM, IS, 1)
               OFF = 0
               DO ISEG = 1, NSEG
                  LEN_SEG = IDLAST(ISEG) - IDFIRST(ISEG) + 1
                  C_LOC(OFF+1:OFF+LEN_SEG) = CAD(IDFIRST(ISEG):IDLAST(ISEG), IS, 1)
                  OFF = OFF + LEN_SEG
               END DO
               C_LOC(ND+1) = CAD(IIDP, IS, 1)

               !$OMP SIMD PRIVATE(C1, C2, POS, NEG)
               DO K = 0, ND
                  C1 = C_LOC(K)
                  C2 = C_LOC(K+1)
                  POS = MIN(C1, C2).GT.1.E-8
                  NEG = MAX(C1, C2).LT.-1.E-8
                  F1(K) = MERGE(PN2, MERGE(PN1, PNH, NEG), POS) * C1
                  F2(K) = MERGE(PN1, MERGE(PN2, PNH, NEG), POS) * C2
               END DO

               IF (DO_OVERWRITE) THEN
                  OFF = 0
                  DO ISEG = 1, NSEG
                     LEN_SEG = IDLAST(ISEG) - IDFIRST(ISEG) + 1
                     ID = IDFIRST(ISEG) - 1
                     !$OMP SIMD
                     DO K = 1, LEN_SEG
                        IMATLA(ID+K,IS) = -F1(OFF+K-1)
                        IMATUA(ID+K,IS) =  F2(OFF+K)
                        IMATDA(ID+K,IS) = IMATDA(ID+K,IS) + (-F2(OFF+K-1)) + F1(OFF+K)
                     END DO
                     OFF = OFF + LEN_SEG
                  END DO
                  IF (.NOT.FULL_SECT) THEN
                     IMATLA(IDFIRST(1), IS) = 0.
                     IMATUA(IDLAST(NSEG), IS) = 0.
                     IMATRA(IDFIRST(1), IS) = IMATRA(IDFIRST(1), IS) + F1(0) * AC2(IIDM, IS, st_kc1)
                     IMATRA(IDLAST(NSEG), IS) = IMATRA(IDLAST(NSEG), IS) - F2(ND) * AC2(IIDP, IS, st_kc1)
                  END IF
               ELSE
                  OFF = 0
                  DO ISEG = 1, NSEG
                     LEN_SEG = IDLAST(ISEG) - IDFIRST(ISEG) + 1
                     ID = IDFIRST(ISEG) - 1
                     !$OMP SIMD
                     DO K = 1, LEN_SEG
                        IMATLA(ID+K,IS) = IMATLA(ID+K,IS) - F1(OFF+K-1)
                        IMATUA(ID+K,IS) = IMATUA(ID+K,IS) + F2(OFF+K)
                        IMATDA(ID+K,IS) = IMATDA(ID+K,IS) + (-F2(OFF+K-1)) + F1(OFF+K)
                     END DO
                     OFF = OFF + LEN_SEG
                  END DO
                  IF (.NOT.FULL_SECT) THEN
                     IMATLA(IDFIRST(1), IS) = IMATLA(IDFIRST(1), IS) + F1(0)
                     IMATUA(IDLAST(NSEG), IS) = IMATUA(IDLAST(NSEG), IS) - F2(ND)
                     IMATRA(IDFIRST(1), IS) = IMATRA(IDFIRST(1), IS) + F1(0) * AC2(IIDM, IS, st_kc1)
                     IMATRA(IDLAST(NSEG), IS) = IMATRA(IDLAST(NSEG), IS) - F2(ND) * AC2(IIDP, IS, st_kc1)
                  END IF
               END IF
            END DO
         END IF
      ELSE
         DO IS = 1, WINDOW%ISSTOP
            DLO = WINDOW%IDCMIN(IS)
            DHI = WINDOW%IDCMAX(IS)
            IF (DLO.GT.DHI) CYCLE
            ND = DHI - DLO + 1
            FULL_SECT = (ND.EQ.MDC)
            IF (DLO.GT.1 .AND. DHI.LT.MDC) THEN
               ID = DLO - 1
               IIDM = ID
               IIDP = DHI + 1
               !$OMP SIMD PRIVATE(C1, C2, POS, NEG)
               DO K = 0, ND
                  C1 = CAD(ID + K, IS, 1)
                  C2 = CAD(ID + K + 1, IS, 1)
                  POS = MIN(C1, C2).GT.1.E-8
                  NEG = MAX(C1, C2).LT.-1.E-8
                  F1(K) = MERGE(PN2, MERGE(PN1, PNH, NEG), POS) * C1
                  F2(K) = MERGE(PN1, MERGE(PN2, PNH, NEG), POS) * C2
               END DO
               IF (DO_OVERWRITE) THEN
                  !$OMP SIMD
                  DO K = 1, ND
                     IMATLA(ID + K, IS) = -F1(K - 1)
                     IMATUA(ID + K, IS) =  F2(K)
                     IMATDA(ID + K, IS) = IMATDA(ID + K, IS) + (-F2(K - 1)) + F1(K)
                  END DO
                  IMATLA(DLO, IS) = 0.
                  IMATUA(DHI, IS) = 0.
               ELSE
                  !$OMP SIMD
                  DO K = 1, ND
                     IMATLA(ID + K, IS) = IMATLA(ID + K, IS) - F1(K - 1)
                     IMATUA(ID + K, IS) = IMATUA(ID + K, IS) + F2(K)
                     IMATDA(ID + K, IS) = IMATDA(ID + K, IS) + (-F2(K - 1)) + F1(K)
                  END DO
                  IMATLA(DLO, IS) = IMATLA(DLO, IS) + F1(0)
                  IMATUA(DHI, IS) = IMATUA(DHI, IS) - F2(ND)
               END IF
               IMATRA(DLO, IS) = IMATRA(DLO, IS) + F1(0) * AC2(IIDM, IS, st_kc1)
               IMATRA(DHI, IS) = IMATRA(DHI, IS) - F2(ND) * AC2(IIDP, IS, st_kc1)
               CYCLE
            END IF
            CALL prop_direction_segments(DLO, DHI, NSEG, IDFIRST, IDLAST)
            IIDM = IDFIRST(1) - 1
            IF (IIDM.LT.1) IIDM = MDC
            IIDP = IDLAST(NSEG) + 1
            IF (IIDP.GT.MDC) IIDP = 1
            C_LOC(0) = CAD(IIDM, IS, 1)
            OFF = 0
            DO ISEG = 1, NSEG
               LEN_SEG = IDLAST(ISEG) - IDFIRST(ISEG) + 1
               C_LOC(OFF+1:OFF+LEN_SEG) = CAD(IDFIRST(ISEG):IDLAST(ISEG), IS, 1)
               OFF = OFF + LEN_SEG
            END DO
            C_LOC(ND+1) = CAD(IIDP, IS, 1)

            !$OMP SIMD PRIVATE(C1, C2, POS, NEG)
            DO K = 0, ND
               C1 = C_LOC(K)
               C2 = C_LOC(K+1)
               POS = MIN(C1, C2).GT.1.E-8
               NEG = MAX(C1, C2).LT.-1.E-8
               F1(K) = MERGE(PN2, MERGE(PN1, PNH, NEG), POS) * C1
               F2(K) = MERGE(PN1, MERGE(PN2, PNH, NEG), POS) * C2
            END DO

            IF (DO_OVERWRITE) THEN
               OFF = 0
               DO ISEG = 1, NSEG
                  LEN_SEG = IDLAST(ISEG) - IDFIRST(ISEG) + 1
                  ID = IDFIRST(ISEG) - 1
                  !$OMP SIMD
                  DO K = 1, LEN_SEG
                     IMATLA(ID+K,IS) = -F1(OFF+K-1)
                     IMATUA(ID+K,IS) =  F2(OFF+K)
                     IMATDA(ID+K,IS) = IMATDA(ID+K,IS) + (-F2(OFF+K-1)) + F1(OFF+K)
                  END DO
                  OFF = OFF + LEN_SEG
               END DO
               IF (.NOT.FULL_SECT) THEN
                  IMATLA(IDFIRST(1), IS) = 0.
                  IMATUA(IDLAST(NSEG), IS) = 0.
                  IMATRA(IDFIRST(1), IS) = IMATRA(IDFIRST(1), IS) + F1(0) * AC2(IIDM, IS, st_kc1)
                  IMATRA(IDLAST(NSEG), IS) = IMATRA(IDLAST(NSEG), IS) - F2(ND) * AC2(IIDP, IS, st_kc1)
               END IF
            ELSE
               OFF = 0
               DO ISEG = 1, NSEG
                  LEN_SEG = IDLAST(ISEG) - IDFIRST(ISEG) + 1
                  ID = IDFIRST(ISEG) - 1
                  !$OMP SIMD
                  DO K = 1, LEN_SEG
                     IMATLA(ID+K,IS) = IMATLA(ID+K,IS) - F1(OFF+K-1)
                     IMATUA(ID+K,IS) = IMATUA(ID+K,IS) + F2(OFF+K)
                     IMATDA(ID+K,IS) = IMATDA(ID+K,IS) + (-F2(OFF+K-1)) + F1(OFF+K)
                  END DO
                  OFF = OFF + LEN_SEG
               END DO
               IF (.NOT.FULL_SECT) THEN
                  IMATLA(IDFIRST(1), IS) = IMATLA(IDFIRST(1), IS) + F1(0)
                  IMATUA(IDLAST(NSEG), IS) = IMATUA(IDLAST(NSEG), IS) - F2(ND)
                  IMATRA(IDFIRST(1), IS) = IMATRA(IDFIRST(1), IS) + F1(0) * AC2(IIDM, IS, st_kc1)
                  IMATRA(IDLAST(NSEG), IS) = IMATRA(IDLAST(NSEG), IS) - F2(ND) * AC2(IIDP, IS, st_kc1)
               END IF
            END IF
         END DO
      END IF
   ELSE IF (FULCIR .AND. WINDOW%exact_sector .AND. .NOT.KEEP_TRAN) THEN
!     On a full circle with one contiguous sector per frequency, every
!     interior bin has active neighbours on both sides and shares its right
!     face with the next bin's left face. Each face is therefore evaluated
!     once instead of twice, with identical arithmetic.
      DO IS = 1, WINDOW%ISSTOP
         DLO = WINDOW%IDCMIN(IS)
         DHI = WINDOW%IDCMAX(IS)
         IF (DLO.GT.DHI) CYCLE
         FULL_SECT = (DHI - DLO + 1 .EQ. MDC)
         ID = DLO
         IF (ID.LT.1) ID = ID + MDC
         IF (ID.GT.MDC) ID = ID - MDC
         IIDM = ID - 1
         IF (IIDM.LT.1) IIDM = MDC
         C1 = CAD(IIDM,IS,1)
         C2 = CAD(ID,IS,1)
         IF (C1.GT.1.E-8 .AND. C2.GT.1.E-8) THEN
            PCD1_L = PN2 * C1
            PCD2_L = PN1 * C2
         ELSE IF (C1.LT.-1.E-8 .AND. C2.LT.-1.E-8) THEN
            PCD1_L = PN1 * C1
            PCD2_L = PN2 * C2
         ELSE
            PCD1_L = PNH * C1
            PCD2_L = PNH * C2
         END IF
         DO IDDUM = DLO, DHI
            IIDP = ID + 1
            IF (IIDP.GT.MDC) IIDP = 1
            C3 = CAD(IIDP,IS,1)
            IF (C2.GT.1.E-8 .AND. C3.GT.1.E-8) THEN
               PCD2_R = PN2 * C2
               PCD3_R = PN1 * C3
            ELSE IF (C2.LT.-1.E-8 .AND. C3.LT.-1.E-8) THEN
               PCD2_R = PN1 * C2
               PCD3_R = PN2 * C3
            ELSE
               PCD2_R = PNH * C2
               PCD3_R = PNH * C3
            END IF

            RHS12 = 0.
            IF (FULL_SECT .OR. IDDUM.GT.DLO) THEN
               IMATLA(ID,IS) = IMATLA(ID,IS) - PCD1_L
            ELSE
               RHS12 = PCD1_L * AC2(IIDM,IS,st_kc1)
            END IF

            RHS23 = 0.
            IF (FULL_SECT .OR. IDDUM.LT.DHI) THEN
               IMATUA(ID,IS) = IMATUA(ID,IS) + PCD3_R
            ELSE
               RHS23 = -PCD3_R * AC2(IIDP,IS,st_kc1)
            END IF

            IMATDA(ID,IS) = IMATDA(ID,IS) + (-PCD2_L) + PCD2_R
            IF (.NOT.FULL_SECT .AND. (IDDUM.EQ.DLO .OR. IDDUM.EQ.DHI)) THEN
               IMATRA(ID,IS) = IMATRA(ID,IS) + RHS12 + RHS23
            END IF

            ID = IIDP
            C2 = C3
            PCD1_L = PCD2_R
            PCD2_L = PCD3_R
         END DO
      END DO
   ELSE
      do IS = 1, WINDOW%ISSTOP
         do IDDUM = WINDOW%IDCMIN(IS), WINDOW%IDCMAX(IS)
            ID = IDDUM
            IF (ID.LT.1) ID = ID + MDC
            IF (ID.GT.MDC) ID = ID - MDC
            C2 = CAD(ID,IS,1)
            BIN2 = ANYBIN(ID,IS)
            IF (BIN2) THEN
               IF (FULCIR .OR. ID.GT.1) THEN
!                 the bin below ID on the circle, as MOD (IDDUM-2+MDC, MDC) + 1
                  IIDM = ID - 1
                  IF (IIDM.LT.1) IIDM = MDC
                  C1   = CAD(IIDM,IS,1)
                  BIN1 = ANYBIN(IIDM,IS)
                  IF (.NOT.BIN1) A1 = AC2(IIDM,IS,st_kc1)
               ELSE
                  IIDM = 0
                  C1   = C2
                  BIN1 = .FALSE.
                  A1   = 0.
               ENDIF
               IF (FULCIR .OR. ID.LT.MDC) THEN
!                 the bin above ID on the circle, as MOD (IDDUM+MDC, MDC) + 1
                  IIDP = ID + 1
                  IF (IIDP.GT.MDC) IIDP = 1
                  C3   = CAD(IIDP,IS,1)
                  BIN3 = ANYBIN(IIDP,IS)
                  IF (.NOT.BIN3) A3 = AC2(IIDP,IS,st_kc1)
               ELSE
                  IIDP = 0
                  C3   = C2
                  BIN3 = .FALSE.
                  A3   = 0.
               ENDIF

!              *** fill the lower diagonal and the diagonal ***

               IF ( C1 .GT. 1.E-8 .AND. C2 .GT. 1.E-8 ) THEN
                  PCD1 = PN2 * C1
                  PCD2 = PN1 * C2
               ELSE IF ( C1 .LT. -1.E-8 .AND. C2 .LT. -1.E-8 ) THEN
                  PCD1 = PN1 * C1
                  PCD2 = PN2 * C2
               ELSE
                  PCD1 = PNH * C1
                  PCD2 = PNH * C2
               END IF

               RHS12 = 0.
               IF (IIDM.EQ.0 .AND. C2.LT.0.) THEN
!                fully upwind approximation at the boundary of the directional
!                sector
                  DIAG12 = - PCD1 - PCD2
                  LEAKC1(ID,IS) = -C2
               ELSE
                  DIAG12 = - PCD2
                  IF (BIN1) THEN
                     IMATLA(ID,IS) = IMATLA(ID,IS) - PCD1
                  ELSE
                     RHS12 = PCD1 * A1
                  ENDIF
               ENDIF

               IF ( C2 .GT. 1.E-8 .AND. C3 .GT. 1.E-8 ) THEN
                  PCD2 = PN2 * C2
                  PCD3 = PN1 * C3
               ELSE IF ( C2 .LT. -1.E-8 .AND. C3 .LT. -1.E-8 ) THEN
                  PCD2 = PN1 * C2
                  PCD3 = PN2 * C3
               ELSE
                  PCD2 = PNH * C2
                  PCD3 = PNH * C3
               END IF

               RHS23 = 0.
               IF (IIDP.EQ.0 .AND. C2.GT.0.) THEN
!                full upwind approximation at the boundary
                  DIAG23 = PCD2 + PCD3
                  LEAKC1(ID,IS) = C2
               ELSE
                  DIAG23 = PCD2
                  IF (BIN3) THEN
                     IMATUA(ID,IS) = IMATUA(ID,IS) + PCD3
                  ELSE
                     RHS23 = - PCD3 * A3
                  ENDIF
               ENDIF
               IMATDA(ID,IS) = IMATDA(ID,IS) + DIAG12 + DIAG23
               IMATRA(ID,IS) = IMATRA(ID,IS) + RHS12 + RHS23
               IF (KEEP_TRAN) THEN
                  TRAC0(ID,IS,2) = TRAC0(ID,IS,2) - RHS12 - RHS23
                  TRAC1(ID,IS,2) = TRAC1(ID,IS,2) + DIAG12 + DIAG23
               END IF
            ENDIF

         end do
      end do
   END IF

!     *** test output

   IF ( ITEST .GE. 80 .AND. TESTFL ) THEN
      WRITE(PRINTF,"(' FULL CIRCLE                   ',L4)") FULCIR
      WRITE(PRINTF,"(' STRSD :POINT ISTOP CDD      :',2I5,E12.4)") st_kc1, WINDOW%ISSTOP, PNUMS(PNUMS_CDD)
      WRITE(PRINTF,"(' STRSD : PN1 PN2 PNH DD      :',4E12.4)") PN1, PN2, PNH ,DD
   END IF

!     End of subroutine STRSD
   RETURN
end subroutine STRSD

!****************************************************************

SUBROUTINE STRSD_CACHED (DD      ,WINDOW  , &
   IMATLA  ,IMATDA  ,IMATUA  ,IMATRA  , &
   AC2     ,ECOS    ,ESIN    ,RDX     ,RDY     , &
   KSX     ,KSY     ,st_kc1  ,IS_REFR_MAX, ZERO_HIGH, &
   COSCOS  ,SINCOS  ,SINSIN  ,UX2     ,UY2     ,HAS_SHEAR, DIFFR, DIFFR_ALL5)

!****************************************************************
!
!     Full-circle refraction matrix assembly driven by the precomputed
!     grid-space gradients in m_propcache (swp_refr and swp_cur_grad).
!     Replaces SPROSD + DSPHER + STRSD on cached sweeps (both zero
!     current and current):
!     - avoids writing/reading the 2D CAD scratch array,
!     - evaluates refraction only up to IS_REFR_MAX (skipping deep-water
!       frequencies whose phase-velocity gradient is identically zero
!       when local current shear is absent),
!     - optionally clears IMATLA/IMATUA above IS_REFR_MAX when a caller
!       such as SWSIP or balance-residual tracking reads all frequencies.

   USE m_propcache, ONLY: swp_refr, swp_cur_grad, swp_tan_lat_r, prop_cgo
   USE swan_avx2_kernels, ONLY: avx2_enabled, strsd_cached_same_range_avx2, strsd_cached_var_avx2
   USE swan_sse2_kernels, ONLY: strsd_cached_same_range_sse2, strsd_cached_var_sse2
   USE swan_stencil, ONLY: MICMAX
   USE swan_numerics, ONLY: PNUMS, PNUMS_CDD
   USE swan_physics_selection, ONLY: ICUR, IDIFFR, PDIFFR
   USE swan_computational_grid, ONLY: MCGRD
   USE swan_spectral_grid, ONLY: MSC, MDC, spectral_window_t
   USE swan_spherical_geometry, ONLY: KSPHER

   IMPLICIT NONE(TYPE, EXTERNAL)

   TYPE(spectral_window_t), INTENT(IN) :: WINDOW
   INTEGER, INTENT(IN) :: KSX, KSY, st_kc1, IS_REFR_MAX
   LOGICAL, INTENT(IN) :: ZERO_HIGH
   REAL, INTENT(IN) :: DD, AC2(MDC,MSC,MCGRD), ECOS(MDC), ESIN(MDC)
   REAL, INTENT(IN) :: RDX(MICMAX), RDY(MICMAX)
   REAL, INTENT(INOUT) :: IMATLA(MDC,MSC), IMATDA(MDC,MSC), IMATUA(MDC,MSC), IMATRA(MDC,MSC)
   REAL, INTENT(IN), OPTIONAL :: COSCOS(MDC), SINCOS(MDC), SINSIN(MDC), UX2(MCGRD), UY2(MCGRD)
   LOGICAL, INTENT(IN), OPTIONAL :: HAS_SHEAR, DIFFR_ALL5
   TYPE(diffraction_state_t), INTENT(IN), OPTIONAL :: DIFFR

   INTEGER :: IS, IS_MAX, DLO, DHI, ND, NSEG, ISEG, IDFIRST(2), IDLAST(2)
   INTEGER :: IIDM, IIDP, OFF, LEN_SEG, PREV_DLO, PREV_DHI
   LOGICAL :: FULL_SECT, DO_SHEAR, USE_CUR_CAD, DO_DIFFR, ALL5_OK
   REAL :: PNH, PN1, PN2, RDX1_H, RDX2_H, RDY1_H, RDY2_H, TANR
   REAL :: ECOS_LOC(0:73), ESIN_LOC(0:73)

   IS_MAX = MIN(IS_REFR_MAX, WINDOW%ISSTOP)
   IF (IS_MAX.LE.0 .AND. .NOT.ZERO_HIGH) RETURN

   FULL_SECT = .FALSE.
   IIDM = 0
   IIDP = 0
   ND   = 0

   DO_SHEAR = .FALSE.
   IF (PRESENT(HAS_SHEAR)) DO_SHEAR = HAS_SHEAR
   USE_CUR_CAD = KSPHER.GT.0 .AND. ICUR.EQ.1
   DO_DIFFR = IDIFFR.EQ.1 .AND. ICUR.EQ.0 .AND. PRESENT(DIFFR)
   ALL5_OK  = .TRUE.
   IF (PRESENT(DIFFR_ALL5)) ALL5_OK = DIFFR_ALL5
   IF (IS_MAX.GT.0) THEN
      PNH = 1. / (2. * DD)
      PN1 = (1. - PNUMS(PNUMS_CDD)) * PNH
      PN2 = (1. + PNUMS(PNUMS_CDD)) * PNH

!     Use the exact same operation order as SPROSD + DSPHER so cached
!     points round bit-for-bit identically to non-cached (e.g. test/budget)
!     points: DCDX = (0.5*RDX1)*(CLOC5-CLOC2) + (0.5*RDX2)*(CLOC4-CLOC3),
!     CAD = REFR_COEF * (ESIN*DCDX - ECOS*DCDY) + CURA + CURB - CURC [- C*ECOS*TANR].
      RDX1_H = 0.5 * RDX(1)
      RDX2_H = 0.5 * RDX(2)
      RDY1_H = 0.5 * RDY(1)
      RDY2_H = 0.5 * RDY(2)
      TANR = 0.
      IF (KSPHER.GT.0) TANR = swp_tan_lat_r(st_kc1)

      IF (DO_DIFFR .OR. MDC.GT.72) THEN
         CALL STRSD_CACHED_GENERAL(WINDOW, IMATLA, IMATDA, IMATUA, IMATRA, AC2, &
            ECOS, ESIN, KSX, KSY, st_kc1, IS_MAX, PNH, PN1, PN2, &
            RDX1_H, RDX2_H, RDY1_H, RDY2_H, TANR, DO_SHEAR, USE_CUR_CAD, DO_DIFFR, ALL5_OK, &
            COSCOS, SINCOS, SINSIN, UX2, UY2, DIFFR)
      ELSE IF (WINDOW%same_range .AND. .NOT.DO_SHEAR .AND. .NOT.USE_CUR_CAD) THEN
         DLO = WINDOW%IDCMIN(1)
         DHI = WINDOW%IDCMAX(1)
         ND = DHI - DLO + 1
         FULL_SECT = (ND.EQ.MDC)
         NSEG = WINDOW%nseg
         IDFIRST = WINDOW%seg_first
         IDLAST = WINDOW%seg_last
         IIDM = IDFIRST(1) - 1
         IF (IIDM.LT.1) IIDM = MDC
         IIDP = IDLAST(NSEG) + 1
         IF (IIDP.GT.MDC) IIDP = 1

         ECOS_LOC(0) = ECOS(IIDM)
         ESIN_LOC(0) = ESIN(IIDM)
         OFF = 0
         DO ISEG = 1, NSEG
            LEN_SEG = IDLAST(ISEG) - IDFIRST(ISEG) + 1
            ECOS_LOC(OFF+1:OFF+LEN_SEG) = ECOS(IDFIRST(ISEG):IDLAST(ISEG))
            ESIN_LOC(OFF+1:OFF+LEN_SEG) = ESIN(IDFIRST(ISEG):IDLAST(ISEG))
            OFF = OFF + LEN_SEG
         END DO
         ECOS_LOC(ND+1) = ECOS(IIDP)
         ESIN_LOC(ND+1) = ESIN(IIDP)

         IF (avx2_enabled) THEN
            CALL strsd_cached_same_range_avx2( &
               MDC, MSC, MCGRD, ND, IS_MAX, NSEG, IDFIRST, IDLAST, &
               KSX, KSY, st_kc1, IIDM, IIDP, KSPHER, FULL_SECT, &
               RDX1_H, RDX2_H, RDY1_H, RDY2_H, PN1, PN2, PNH, TANR, &
               ECOS_LOC(0:ND+1), ESIN_LOC(0:ND+1), swp_refr, prop_cgo, AC2, &
               IMATLA, IMATDA, IMATUA, IMATRA)
         ELSE
            CALL strsd_cached_same_range_sse2( &
               MDC, MSC, MCGRD, ND, IS_MAX, NSEG, IDFIRST, IDLAST, &
               KSX, KSY, st_kc1, IIDM, IIDP, KSPHER, FULL_SECT, &
               RDX1_H, RDX2_H, RDY1_H, RDY2_H, PN1, PN2, PNH, TANR, &
               ECOS_LOC(0:ND+1), ESIN_LOC(0:ND+1), swp_refr, prop_cgo, AC2, &
               IMATLA, IMATDA, IMATUA, IMATRA)
         END IF
      ELSE
         CALL STRSD_CACHED_VAR_PATH(WINDOW, IMATLA, IMATDA, IMATUA, IMATRA, AC2, &
            ECOS, ESIN, KSX, KSY, st_kc1, IS_MAX, PNH, PN1, PN2, &
            RDX1_H, RDX2_H, RDY1_H, RDY2_H, TANR, DO_SHEAR, USE_CUR_CAD, &
            COSCOS, SINCOS, SINSIN, UX2, UY2)
      END IF
   END IF

!     When SWSIP or balance-residual tracking is enabled (ZERO_HIGH), clear
!     stale off-diagonals above IS_MAX because they read IMATLA and IMATUA
!     over all 1..ISSTOP even where refraction is zero.
   IF (ZERO_HIGH .AND. IS_MAX.LT.WINDOW%ISSTOP) THEN
      IF (WINDOW%same_range) THEN
         NSEG = WINDOW%nseg
         IDFIRST = WINDOW%seg_first
         IDLAST = WINDOW%seg_last
         DO IS = MAX(1, IS_MAX + 1), WINDOW%ISSTOP
            DO ISEG = 1, NSEG
               IMATLA(IDFIRST(ISEG):IDLAST(ISEG), IS) = 0.
               IMATUA(IDFIRST(ISEG):IDLAST(ISEG), IS) = 0.
            END DO
         END DO
      ELSE
         PREV_DLO = 99999
         PREV_DHI = -99999
         DO IS = MAX(1, IS_MAX + 1), WINDOW%ISSTOP
            DLO = WINDOW%IDCMIN(IS)
            DHI = WINDOW%IDCMAX(IS)
            IF (DLO.GT.DHI) CYCLE
            IF (DLO.NE.PREV_DLO .OR. DHI.NE.PREV_DHI) THEN
               CALL prop_direction_segments(DLO, DHI, NSEG, IDFIRST, IDLAST)
               PREV_DLO = DLO
               PREV_DHI = DHI
            END IF
            DO ISEG = 1, NSEG
               IMATLA(IDFIRST(ISEG):IDLAST(ISEG), IS) = 0.
               IMATUA(IDFIRST(ISEG):IDLAST(ISEG), IS) = 0.
            END DO
         END DO
      END IF
   END IF

end subroutine STRSD_CACHED

subroutine STRSD_CACHED_VAR_PATH(WINDOW, IMATLA, IMATDA, IMATUA, IMATRA, AC2, &
   ECOS, ESIN, KSX, KSY, st_kc1, IS_MAX, PNH, PN1, PN2, &
   RDX1_H, RDX2_H, RDY1_H, RDY2_H, TANR, DO_SHEAR, USE_CUR_CAD, &
   COSCOS, SINCOS, SINSIN, UX2, UY2)
   USE swan_avx2_kernels, ONLY: avx2_enabled, strsd_cached_var_avx2
   USE swan_sse2_kernels, ONLY: strsd_cached_var_sse2
   USE m_propcache, ONLY: swp_refr, prop_cgo, swp_cur_grad
   USE swan_computational_grid, ONLY: MCGRD
   USE swan_spectral_grid, ONLY: MDC, MSC, spectral_window_t
   USE swan_spherical_geometry, ONLY: KSPHER
   IMPLICIT NONE(TYPE, EXTERNAL)

   TYPE(spectral_window_t), INTENT(IN) :: WINDOW
   INTEGER, INTENT(IN) :: KSX, KSY, st_kc1, IS_MAX
   REAL, INTENT(IN) :: PNH, PN1, PN2, RDX1_H, RDX2_H, RDY1_H, RDY2_H, TANR
   REAL, INTENT(IN) :: AC2(MDC,MSC,MCGRD), ECOS(MDC), ESIN(MDC)
   REAL, INTENT(INOUT) :: IMATLA(MDC,MSC), IMATDA(MDC,MSC), IMATUA(MDC,MSC), IMATRA(MDC,MSC)
   LOGICAL, INTENT(IN) :: DO_SHEAR, USE_CUR_CAD
   REAL, INTENT(IN), OPTIONAL :: COSCOS(MDC), SINCOS(MDC), SINSIN(MDC), UX2(MCGRD), UY2(MCGRD)

   INTEGER :: ID
   REAL :: DXI_UX, DETA_UX, DXI_UY, DETA_UY, DUXDX, DUXDY, DUYDX, DUYDY, UX1, UY1
   REAL :: CURA_FULL(72), CURB_FULL(72), CURC_FULL(72), CURS_FULL(72)

   IF (DO_SHEAR) THEN
      DXI_UX  = MERGE(swp_cur_grad(3, st_kc1), -swp_cur_grad(3, st_kc1), KSX.LT.0)
      DETA_UX = MERGE(swp_cur_grad(4, st_kc1), -swp_cur_grad(4, st_kc1), KSY.LT.0)
      DXI_UY  = MERGE(swp_cur_grad(5, st_kc1), -swp_cur_grad(5, st_kc1), KSX.LT.0)
      DETA_UY = MERGE(swp_cur_grad(6, st_kc1), -swp_cur_grad(6, st_kc1), KSY.LT.0)
      DUXDX = RDX1_H * DXI_UX + RDX2_H * DETA_UX
      DUXDY = RDY1_H * DXI_UX + RDY2_H * DETA_UX
      DUYDX = RDX1_H * DXI_UY + RDX2_H * DETA_UY
      DUYDY = RDY1_H * DXI_UY + RDY2_H * DETA_UY
      !$OMP SIMD
      DO ID = 1, MDC
         CURA_FULL(ID) = SINCOS(ID)*(DUXDX - DUYDY)
         CURB_FULL(ID) = SINSIN(ID)*DUYDX
         CURC_FULL(ID) = COSCOS(ID)*DUXDY
      END DO
   END IF
   IF (USE_CUR_CAD) THEN
      UX1 = UX2(st_kc1)
      UY1 = UY2(st_kc1)
      !$OMP SIMD
      DO ID = 1, MDC
         CURS_FULL(ID) = UX1*ECOS(ID) + UY1*ESIN(ID)
      END DO
   END IF
   IF (avx2_enabled) THEN
      CALL strsd_cached_var_avx2(MDC, MSC, MCGRD, IS_MAX, WINDOW%IDCMIN, WINDOW%IDCMAX, &
         KSX, KSY, st_kc1, KSPHER, DO_SHEAR, USE_CUR_CAD, &
         RDX1_H, RDX2_H, RDY1_H, RDY2_H, PN1, PN2, PNH, TANR, &
         ECOS, ESIN, CURA_FULL(1:MDC), CURB_FULL(1:MDC), CURC_FULL(1:MDC), CURS_FULL(1:MDC), &
         swp_refr, prop_cgo, AC2, IMATLA, IMATDA, IMATUA, IMATRA)
   ELSE
      CALL strsd_cached_var_sse2(MDC, MSC, MCGRD, IS_MAX, WINDOW%IDCMIN, WINDOW%IDCMAX, &
         KSX, KSY, st_kc1, KSPHER, DO_SHEAR, USE_CUR_CAD, &
         RDX1_H, RDX2_H, RDY1_H, RDY2_H, PN1, PN2, PNH, TANR, &
         ECOS, ESIN, CURA_FULL(1:MDC), CURB_FULL(1:MDC), CURC_FULL(1:MDC), CURS_FULL(1:MDC), &
         swp_refr, prop_cgo, AC2, IMATLA, IMATDA, IMATUA, IMATRA)
   END IF
end subroutine STRSD_CACHED_VAR_PATH

subroutine STRSD_CACHED_GENERAL(WINDOW, IMATLA, IMATDA, IMATUA, IMATRA, AC2, &
   ECOS, ESIN, KSX, KSY, st_kc1, IS_MAX, PNH, PN1, PN2, &
   RDX1_H, RDX2_H, RDY1_H, RDY2_H, TANR, DO_SHEAR, USE_CUR_CAD, DO_DIFFR, ALL5_OK, &
   COSCOS, SINCOS, SINSIN, UX2, UY2, DIFFR)
   USE m_propcache, ONLY: swp_refr, prop_cgo, swp_cur_grad
   USE swan_computational_grid, ONLY: MCGRD
   USE swan_spectral_grid, ONLY: MDC, MSC, spectral_window_t
   USE swan_spherical_geometry, ONLY: KSPHER
   USE swan_physics_selection, ONLY: PDIFFR
   IMPLICIT NONE(TYPE, EXTERNAL)

   TYPE(spectral_window_t), INTENT(IN) :: WINDOW
   INTEGER, INTENT(IN) :: KSX, KSY, st_kc1, IS_MAX
   REAL, INTENT(IN) :: PNH, PN1, PN2, RDX1_H, RDX2_H, RDY1_H, RDY2_H, TANR
   REAL, INTENT(IN) :: AC2(MDC,MSC,MCGRD), ECOS(MDC), ESIN(MDC)
   REAL, INTENT(INOUT) :: IMATLA(MDC,MSC), IMATDA(MDC,MSC), IMATUA(MDC,MSC), IMATRA(MDC,MSC)
   LOGICAL, INTENT(IN) :: DO_SHEAR, USE_CUR_CAD, DO_DIFFR, ALL5_OK
   REAL, INTENT(IN), OPTIONAL :: COSCOS(MDC), SINCOS(MDC), SINSIN(MDC), UX2(MCGRD), UY2(MCGRD)
   TYPE(diffraction_state_t), INTENT(IN), OPTIONAL :: DIFFR

   INTEGER :: IS, DLO, DHI, ND, K, NSEG, ISEG, IDFIRST(2), IDLAST(2)
   INTEGER :: IIDM, IIDP, OFF, LEN_SEG, ID, PREV_DLO, PREV_DHI
   LOGICAL :: FULL_SECT, POS, NEG
   REAL :: DXI, DETA, RX, RY, RC, CG_TANR, C1, C2
   REAL :: DPAR, DPX, DPY, DP_PROP, A_SIN, A_COS, CG1
   REAL :: DXI_UX, DETA_UX, DXI_UY, DETA_UY, DUXDX, DUXDY, DUYDX, DUYDY, UX1, UY1
   REAL, ALLOCATABLE :: ECOS_LOC(:), ESIN_LOC(:), C_LOC(:), F1(:), F2(:)
   REAL, ALLOCATABLE :: CURA_FULL(:), CURB_FULL(:), CURC_FULL(:), CURS_FULL(:)
   REAL, ALLOCATABLE :: CURA_LOC(:), CURB_LOC(:), CURC_LOC(:), CURS_LOC(:)

   ALLOCATE(ECOS_LOC(0:MDC+1), ESIN_LOC(0:MDC+1), C_LOC(0:MDC+1), F1(0:MDC), F2(0:MDC))
   IF (DO_SHEAR) THEN
      ALLOCATE(CURA_FULL(MDC), CURB_FULL(MDC), CURC_FULL(MDC))
      ALLOCATE(CURA_LOC(0:MDC+1), CURB_LOC(0:MDC+1), CURC_LOC(0:MDC+1))
      DXI_UX  = MERGE(swp_cur_grad(3, st_kc1), -swp_cur_grad(3, st_kc1), KSX.LT.0)
      DETA_UX = MERGE(swp_cur_grad(4, st_kc1), -swp_cur_grad(4, st_kc1), KSY.LT.0)
      DXI_UY  = MERGE(swp_cur_grad(5, st_kc1), -swp_cur_grad(5, st_kc1), KSX.LT.0)
      DETA_UY = MERGE(swp_cur_grad(6, st_kc1), -swp_cur_grad(6, st_kc1), KSY.LT.0)
      DUXDX = RDX1_H * DXI_UX + RDX2_H * DETA_UX
      DUXDY = RDY1_H * DXI_UX + RDY2_H * DETA_UX
      DUYDX = RDX1_H * DXI_UY + RDX2_H * DETA_UY
      DUYDY = RDY1_H * DXI_UY + RDY2_H * DETA_UY
      !$OMP SIMD
      DO ID = 1, MDC
         CURA_FULL(ID) = SINCOS(ID)*(DUXDX - DUYDY)
         CURB_FULL(ID) = SINSIN(ID)*DUYDX
         CURC_FULL(ID) = COSCOS(ID)*DUXDY
      END DO
   END IF
   IF (USE_CUR_CAD) THEN
      ALLOCATE(CURS_FULL(MDC), CURS_LOC(0:MDC+1))
      UX1 = UX2(st_kc1)
      UY1 = UY2(st_kc1)
      !$OMP SIMD
      DO ID = 1, MDC
         CURS_FULL(ID) = UX1*ECOS(ID) + UY1*ESIN(ID)
      END DO
   END IF
   IF (DO_DIFFR) THEN
      DPAR = DIFFR%param(st_kc1)
      IF (ALL5_OK) THEN
         DPX = DIFFR%dpardx(st_kc1)
         DPY = DIFFR%dpardy(st_kc1)
      ELSE
         DPX = 0.
         DPY = 0.
      END IF
      DP_PROP = MERGE(DPAR, 1., PDIFFR(3).NE.0.)
   END IF

   FULL_SECT = .FALSE.
   IIDM = 1
   IIDP = 1
   ND = 0
   NSEG = 0
   PREV_DLO = 99999
   PREV_DHI = -99999
   DO IS = 1, IS_MAX
      DLO = WINDOW%IDCMIN(IS)
      DHI = WINDOW%IDCMAX(IS)
      IF (DLO.GT.DHI) CYCLE
      IF (DLO.NE.PREV_DLO .OR. DHI.NE.PREV_DHI) THEN
         ND = DHI - DLO + 1
         FULL_SECT = (ND.EQ.MDC)
         CALL prop_direction_segments(DLO, DHI, NSEG, IDFIRST, IDLAST)
         IIDM = IDFIRST(1) - 1
         IF (IIDM.LT.1) IIDM = MDC
         IIDP = IDLAST(NSEG) + 1
         IF (IIDP.GT.MDC) IIDP = 1
         ECOS_LOC(0) = ECOS(IIDM)
         ESIN_LOC(0) = ESIN(IIDM)
         OFF = 0
         DO ISEG = 1, NSEG
            LEN_SEG = IDLAST(ISEG) - IDFIRST(ISEG) + 1
            ECOS_LOC(OFF+1:OFF+LEN_SEG) = ECOS(IDFIRST(ISEG):IDLAST(ISEG))
            ESIN_LOC(OFF+1:OFF+LEN_SEG) = ESIN(IDFIRST(ISEG):IDLAST(ISEG))
            OFF = OFF + LEN_SEG
         END DO
         ECOS_LOC(ND+1) = ECOS(IIDP)
         ESIN_LOC(ND+1) = ESIN(IIDP)
         IF (DO_SHEAR) THEN
            CURA_LOC(0) = CURA_FULL(IIDM)
            CURB_LOC(0) = CURB_FULL(IIDM)
            CURC_LOC(0) = CURC_FULL(IIDM)
            OFF = 0
            DO ISEG = 1, NSEG
               LEN_SEG = IDLAST(ISEG) - IDFIRST(ISEG) + 1
               CURA_LOC(OFF+1:OFF+LEN_SEG) = CURA_FULL(IDFIRST(ISEG):IDLAST(ISEG))
               CURB_LOC(OFF+1:OFF+LEN_SEG) = CURB_FULL(IDFIRST(ISEG):IDLAST(ISEG))
               CURC_LOC(OFF+1:OFF+LEN_SEG) = CURC_FULL(IDFIRST(ISEG):IDLAST(ISEG))
               OFF = OFF + LEN_SEG
            END DO
            CURA_LOC(ND+1) = CURA_FULL(IIDP)
            CURB_LOC(ND+1) = CURB_FULL(IIDP)
            CURC_LOC(ND+1) = CURC_FULL(IIDP)
         END IF
         IF (USE_CUR_CAD) THEN
            CURS_LOC(0) = CURS_FULL(IIDM)
            OFF = 0
            DO ISEG = 1, NSEG
               LEN_SEG = IDLAST(ISEG) - IDFIRST(ISEG) + 1
               CURS_LOC(OFF+1:OFF+LEN_SEG) = CURS_FULL(IDFIRST(ISEG):IDLAST(ISEG))
               OFF = OFF + LEN_SEG
            END DO
            CURS_LOC(ND+1) = CURS_FULL(IIDP)
         END IF
         PREV_DLO = DLO
         PREV_DHI = DHI
      END IF

      DXI  = MERGE(swp_refr(1, IS, st_kc1), -swp_refr(1, IS, st_kc1), KSX.LT.0)
      DETA = MERGE(swp_refr(2, IS, st_kc1), -swp_refr(2, IS, st_kc1), KSY.LT.0)
      RC   = swp_refr(3, IS, st_kc1)
      RX   = RDX1_H * DXI + RDX2_H * DETA
      RY   = RDY1_H * DXI + RDY2_H * DETA

      IF (DO_DIFFR) THEN
         CG1   = prop_cgo(IS, st_kc1)
         A_SIN = DPAR * (RC * RX) - DPX * CG1
         A_COS = DPAR * (RC * RY) - DPY * CG1
         IF (KSPHER.GT.0) A_COS = A_COS + (DP_PROP * CG1) * TANR
         !$OMP SIMD
         DO K = 0, ND + 1
            C_LOC(K) = ESIN_LOC(K) * A_SIN - ECOS_LOC(K) * A_COS
         END DO
      ELSE IF (KSPHER.GT.0) THEN
         CG_TANR = prop_cgo(IS, st_kc1)
         IF (DO_SHEAR) THEN
            !$OMP SIMD
            DO K = 0, ND + 1
               C_LOC(K) = RC * (ESIN_LOC(K) * RX - ECOS_LOC(K) * RY) + &
                  CURA_LOC(K) + CURB_LOC(K) - CURC_LOC(K) - &
                  (CG_TANR + CURS_LOC(K)) * (ECOS_LOC(K) * TANR)
            END DO
         ELSE IF (USE_CUR_CAD) THEN
            !$OMP SIMD
            DO K = 0, ND + 1
               C_LOC(K) = RC * (ESIN_LOC(K) * RX - ECOS_LOC(K) * RY) - &
                  (CG_TANR + CURS_LOC(K)) * (ECOS_LOC(K) * TANR)
            END DO
         ELSE
            CG_TANR = CG_TANR * TANR
            !$OMP SIMD
            DO K = 0, ND + 1
               C_LOC(K) = RC * (ESIN_LOC(K) * RX - ECOS_LOC(K) * RY) - CG_TANR * ECOS_LOC(K)
            END DO
         END IF
      ELSE IF (DO_SHEAR) THEN
         !$OMP SIMD
         DO K = 0, ND + 1
            C_LOC(K) = RC * (ESIN_LOC(K) * RX - ECOS_LOC(K) * RY) + &
               CURA_LOC(K) + CURB_LOC(K) - CURC_LOC(K)
         END DO
      ELSE
         !$OMP SIMD
         DO K = 0, ND + 1
            C_LOC(K) = RC * (ESIN_LOC(K) * RX - ECOS_LOC(K) * RY)
         END DO
      END IF

      !$OMP SIMD PRIVATE(C1, C2, POS, NEG)
      DO K = 0, ND
         C1 = C_LOC(K)
         C2 = C_LOC(K+1)
         POS = MIN(C1, C2).GT.1.E-8
         NEG = MAX(C1, C2).LT.-1.E-8
         F1(K) = MERGE(PN2, MERGE(PN1, PNH, NEG), POS) * C1
         F2(K) = MERGE(PN1, MERGE(PN2, PNH, NEG), POS) * C2
      END DO

      OFF = 0
      DO ISEG = 1, NSEG
         LEN_SEG = IDLAST(ISEG) - IDFIRST(ISEG) + 1
         ID = IDFIRST(ISEG) - 1
         !$OMP SIMD
         DO K = 1, LEN_SEG
            IMATLA(ID+K,IS) = -F1(OFF+K-1)
            IMATUA(ID+K,IS) =  F2(OFF+K)
            IMATDA(ID+K,IS) = IMATDA(ID+K,IS) + (-F2(OFF+K-1)) + F1(OFF+K)
         END DO
         OFF = OFF + LEN_SEG
      END DO
      IF (.NOT.FULL_SECT) THEN
         IMATLA(IDFIRST(1), IS) = 0.
         IMATUA(IDLAST(NSEG), IS) = 0.
         IMATRA(IDFIRST(1), IS) = IMATRA(IDFIRST(1), IS) + F1(0) * AC2(IIDM, IS, st_kc1)
         IMATRA(IDLAST(NSEG), IS) = IMATRA(IDLAST(NSEG), IS) - F2(ND) * AC2(IIDP, IS, st_kc1)
      END IF
   END DO
end subroutine STRSD_CACHED_GENERAL

!****************************************************************

SUBROUTINE STRSD_RANK1 (DD      ,WINDOW  , &
   IMATLA  ,IMATDA  ,IMATUA  ,IMATRA  , &
   AC2     ,ECOS    ,ESIN    ,RX      ,RY      , &
   st_kc1  ,IS_REFR_MAX, ZERO_HIGH)

!****************************************************************
!
!     Full-circle refraction matrix assembly when the turning velocity has
!     the rank-1 form CAD(ID, IS) = ESIN(ID) * RX(IS) - ECOS(ID) * RY(IS)
!     (zero current, no diffraction, no Courant limiter on theta transport).
!     Used by the unstructured solver to assemble IMATLA/IMATDA/IMATUA/IMATRA
!     directly from per-vertex 1D RX/RY vectors without zeroing, filling or
!     re-reading the 2D CAD scratch array, and only up to IS_REFR_MAX.

   USE swan_numerics, ONLY: PNUMS, PNUMS_CDD
   USE swan_computational_grid, ONLY: MCGRD
   USE swan_spectral_grid, ONLY: MSC, MDC, spectral_window_t
   USE swan_avx2_kernels, ONLY: avx2_enabled, strsd_rank1_avx2
   USE swan_sse2_kernels, ONLY: strsd_rank1_sse2

   IMPLICIT NONE(TYPE, EXTERNAL)

   TYPE(spectral_window_t), INTENT(IN) :: WINDOW
   INTEGER, INTENT(IN) :: st_kc1, IS_REFR_MAX
   LOGICAL, INTENT(IN) :: ZERO_HIGH
   REAL, INTENT(IN) :: DD, AC2(MDC,MSC,MCGRD), ECOS(MDC), ESIN(MDC)
   REAL, INTENT(IN) :: RX(MSC), RY(MSC)
   REAL, INTENT(INOUT) :: IMATLA(MDC,MSC), IMATDA(MDC,MSC), IMATUA(MDC,MSC), IMATRA(MDC,MSC)

   INTEGER :: IS, IS_MAX, DLO, DHI, ND, K, NSEG, ISEG, IDFIRST(2), IDLAST(2)
   INTEGER :: IIDM, IIDP, OFF, LEN_SEG, ID
   LOGICAL :: FULL_SECT, POS, NEG
   REAL :: PNH, PN1, PN2, RXI, RYI, C1, C2
   REAL :: ECOS_LOC_S(0:73), ESIN_LOC_S(0:73)
   REAL, ALLOCATABLE :: ECOS_LOC(:), ESIN_LOC(:), C_LOC(:), F1(:), F2(:)

   IS_MAX = MIN(IS_REFR_MAX, WINDOW%ISSTOP)
   IF (IS_MAX.LE.0 .AND. .NOT.ZERO_HIGH) RETURN

   DLO = WINDOW%IDCMIN(1)
   DHI = WINDOW%IDCMAX(1)
   ND = DHI - DLO + 1
   FULL_SECT = (ND.EQ.MDC)
   NSEG = WINDOW%nseg
   IDFIRST = WINDOW%seg_first
   IDLAST = WINDOW%seg_last

   IF (MDC.LE.72) THEN
      IIDM = IDFIRST(1) - 1
      IF (IIDM.LT.1) IIDM = MDC
      IIDP = IDLAST(NSEG) + 1
      IF (IIDP.GT.MDC) IIDP = 1

      PNH = 1. / (2. * DD)
      PN1 = (1. - PNUMS(PNUMS_CDD)) * PNH
      PN2 = (1. + PNUMS(PNUMS_CDD)) * PNH

      IF (IS_MAX.GT.0) THEN
         ECOS_LOC_S(0) = ECOS(IIDM)
         ESIN_LOC_S(0) = ESIN(IIDM)
         OFF = 0
         DO ISEG = 1, NSEG
            LEN_SEG = IDLAST(ISEG) - IDFIRST(ISEG) + 1
            ECOS_LOC_S(OFF+1:OFF+LEN_SEG) = ECOS(IDFIRST(ISEG):IDLAST(ISEG))
            ESIN_LOC_S(OFF+1:OFF+LEN_SEG) = ESIN(IDFIRST(ISEG):IDLAST(ISEG))
            OFF = OFF + LEN_SEG
         END DO
         ECOS_LOC_S(ND+1) = ECOS(IIDP)
         ESIN_LOC_S(ND+1) = ESIN(IIDP)
      END IF

      IF (avx2_enabled) THEN
         CALL strsd_rank1_avx2(MDC, MSC, MCGRD, ND, IS_MAX, WINDOW%ISSTOP, NSEG, IDFIRST, IDLAST, &
            st_kc1, IIDM, IIDP, FULL_SECT, ZERO_HIGH, PN1, PN2, PNH, &
            ECOS_LOC_S(0:ND+1), ESIN_LOC_S(0:ND+1), RX, RY, AC2, IMATLA, IMATDA, IMATUA, IMATRA)
      ELSE
         CALL strsd_rank1_sse2(MDC, MSC, MCGRD, ND, IS_MAX, WINDOW%ISSTOP, NSEG, IDFIRST, IDLAST, &
            st_kc1, IIDM, IIDP, FULL_SECT, ZERO_HIGH, PN1, PN2, PNH, &
            ECOS_LOC_S(0:ND+1), ESIN_LOC_S(0:ND+1), RX, RY, AC2, IMATLA, IMATDA, IMATUA, IMATRA)
      END IF
      RETURN
   END IF

   IF (IS_MAX.GT.0) THEN
      ALLOCATE(ECOS_LOC(0:MDC+1), ESIN_LOC(0:MDC+1), C_LOC(0:MDC+1), F1(0:MDC), F2(0:MDC))
      IIDM = IDFIRST(1) - 1
      IF (IIDM.LT.1) IIDM = MDC
      IIDP = IDLAST(NSEG) + 1
      IF (IIDP.GT.MDC) IIDP = 1

      PNH = 1. / (2. * DD)
      PN1 = (1. - PNUMS(PNUMS_CDD)) * PNH
      PN2 = (1. + PNUMS(PNUMS_CDD)) * PNH

      ECOS_LOC(0) = ECOS(IIDM)
      ESIN_LOC(0) = ESIN(IIDM)
      OFF = 0
      DO ISEG = 1, NSEG
         LEN_SEG = IDLAST(ISEG) - IDFIRST(ISEG) + 1
         ECOS_LOC(OFF+1:OFF+LEN_SEG) = ECOS(IDFIRST(ISEG):IDLAST(ISEG))
         ESIN_LOC(OFF+1:OFF+LEN_SEG) = ESIN(IDFIRST(ISEG):IDLAST(ISEG))
         OFF = OFF + LEN_SEG
      END DO
      ECOS_LOC(ND+1) = ECOS(IIDP)
      ESIN_LOC(ND+1) = ESIN(IIDP)

      DO IS = 1, IS_MAX
         RXI = RX(IS)
         RYI = RY(IS)

         !$OMP SIMD
         DO K = 0, ND + 1
            C_LOC(K) = ESIN_LOC(K) * RXI - ECOS_LOC(K) * RYI
         END DO

         !$OMP SIMD PRIVATE(C1, C2, POS, NEG)
         DO K = 0, ND
            C1 = C_LOC(K)
            C2 = C_LOC(K+1)
            POS = MIN(C1, C2).GT.1.E-8
            NEG = MAX(C1, C2).LT.-1.E-8
            F1(K) = MERGE(PN2, MERGE(PN1, PNH, NEG), POS) * C1
            F2(K) = MERGE(PN1, MERGE(PN2, PNH, NEG), POS) * C2
         END DO

         OFF = 0
         DO ISEG = 1, NSEG
            LEN_SEG = IDLAST(ISEG) - IDFIRST(ISEG) + 1
            ID = IDFIRST(ISEG) - 1
            !$OMP SIMD
            DO K = 1, LEN_SEG
               IMATLA(ID+K,IS) = -F1(OFF+K-1)
               IMATUA(ID+K,IS) =  F2(OFF+K)
               IMATDA(ID+K,IS) = IMATDA(ID+K,IS) + (-F2(OFF+K-1)) + F1(OFF+K)
            END DO
            OFF = OFF + LEN_SEG
         END DO
         IF (.NOT.FULL_SECT) THEN
            IMATLA(IDFIRST(1), IS) = 0.
            IMATUA(IDLAST(NSEG), IS) = 0.
            IMATRA(IDFIRST(1), IS) = IMATRA(IDFIRST(1), IS) + F1(0) * AC2(IIDM, IS, st_kc1)
            IMATRA(IDLAST(NSEG), IS) = IMATRA(IDLAST(NSEG), IS) - F2(ND) * AC2(IIDP, IS, st_kc1)
         END IF
      END DO
   END IF

   IF (ZERO_HIGH .AND. IS_MAX.LT.WINDOW%ISSTOP) THEN
      DO IS = MAX(1, IS_MAX + 1), WINDOW%ISSTOP
         DO ISEG = 1, NSEG
            IMATLA(IDFIRST(ISEG):IDLAST(ISEG), IS) = 0.
            IMATUA(IDFIRST(ISEG):IDLAST(ISEG), IS) = 0.
         END DO
      END DO
   END IF

end subroutine STRSD_RANK1

!****************************************************************

SUBROUTINE SPREDT (SWPDIR     ,AC2        ,CAX       , &
   CAY        ,WINDOW     , &
   ANYBIN     , &
   XCGRID     ,YCGRID     , &
   RDX        ,RDY        ,OBREDF    ,IGP &
   ,st_ix1,st_iy1,st_ix2,st_iy2,st_ix3,st_iy3,st_kc2,st_kc3, TESTFL)

!****************************************************************

   USE swan_service_interfaces, ONLY: STRACE
   USE swan_coordinate_offset
   USE swan_computational_grid_kind
   USE swan_stencil, ONLY: MICMAX
   USE swan_numerics
   USE swan_computational_grid
   USE swan_spectral_grid
   USE swan_math_constants
   USE swan_spherical_geometry
   USE swan_diagnostics_level
   USE swan_io_units

   IMPLICIT NONE(TYPE, EXTERNAL)

   LOGICAL, INTENT(IN) :: TESTFL
   INTEGER, INTENT(IN) :: IGP
   INTEGER, INTENT(IN) :: st_ix1, st_iy1, st_ix2, st_iy2
   INTEGER, INTENT(IN) :: st_ix3, st_iy3, st_kc2, st_kc3

!  TESTFL says whether the grid point is a test point.

!  Stencil neighbours passed explicitly by both solvers.

!   --|-----------------------------------------------------------|--
!     | Delft University of Technology                            |
!     | Faculty of Civil Engineering and Geosciences              |
!     | Environmental Fluid Mechanics Section                     |
!     | P.O. Box 5048, 2600 GA  Delft, The Netherlands            |
!     |                                                           |
!     | Programmers: The SWAN team                                |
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
!     0. Authors
!
!     40.00, 40.13: Nico Booij
!     40.41: Marcel Zijlema
!     41.53: Marcel Zijlema
!
!     1. UPDATE
!
!        40.00, Aug 98: introduction of obstacle reduction factor to
!                       obtain correct initialisation
!                       argument list changed, swcomm3 added
!        40.13, Aug 01: modification of action densities is skipped
!                       in case of Mode Noupdate
!        40.41, Oct 04: common blocks replaced by modules, include files removed
!        41.53, Oct 14: correction curvilinear grid
!
!     2. PURPOSE
!
!        to estimate the action density depending of the sweep
!        direction during the first iteration of a stationary
!        computation. The reason for this is that AC2 is zero
!        at first iteration and no initialisation is given in
!        case of stationarity (NSTATC=0). Action density should
!        be nonzero because of the computation of the source
!        terms. The estimate is based on solving the equation
!
!            dN       dN
!        CAX -- + CAY -- = 0
!            dx       dy
!
!        in an explicit manner. In the estimate, the transmission
!        through obstacles or reflection at obstacles is taken into
!        account
!
!     3. METHOD
!
!
!          [RDX1*CAX + RDY1*CAY]*N(i-1,j) + [RDX2*CAX + RDY2*CAY]*N(i,j-1)
! N(i,j) = ---------------------------------------------------------------
!                      (RDX1+RDX2) * CAX  +  (RDY1+RDY2) * CAY
!
!     4. PARAMETERLIST
!
!       INTEGERS:
!       ---------
!       IC           Dummy variable: ICode gridpoint:
!                    IC = 1  Top or Bottom gridpoint
!                    IC = 2  Left or Right gridpoint
!                    IC = 3  Central gridpoint
!                    Whether which value IC has, depends of the sweep
!                    If necessary ic can be enlarged by increasing
!                    the array size of ICMAX
!       IX           Counter of gridpoints in x-direction
!       IY           Counter of gridpoints in y-direction
!       IS           Counter of relative frequency band
!       ID           Counter of directional distribution
!       ICMAX        Maximum array size for the points of the molecule
!       MXC          Maximum counter of gridppoints in x-direction
!       MYC          Maximum counter of gridppoints in y-direction
!       MSC          Maximum counter of relative frequency
!       MDC          Maximum counter of directional distribution
!       KSX          Dummy variable to get the right sign in the
!                    numerical difference scheme in X-direction
!                    depending on the sweep direction, KSX = -1 or +1
!       KSY          Dummy variable to get the right sign in the
!                    numerical difference scheme in Y-direction
!                    depending on the sweep direction, KSY = -1 or +1
!       SWPDIR       Sweep direction (..) (identical at the description
!                    of the direction the wind is blowing)
!
!       REALS:
!       ------
!
!       DX           Length of spatial cell in X-direction
!       DY           Length of spatial cell in Y-direction
!       ALEN         Part of side length of an angle side
!       BLEN         Part of side length of an angle side
!       LDIAG        Length of the diagonal of grid cel
!       ALPHA        angle of propagation velocity
!       BETA         angle between DX end DY
!       GAMMA        PI - alpha - beta
!       PI           3,14.......
!       FAC_A        Factor representing the influence of the action-
!                    density depening of the propagation velocity
!       FAC_B        Factor representing the influence of the action-
!                    density depening of the propagation velocity
!
!       REAL arrays:
!       -------------
!
!       AC2    4D    Action density as function of D,S,X,Y at time T
!       CAX    3D    Wave transport velocity in x-direction, function of
!                    (ID,IS,IC)
!       CAY    3D    Wave transport velocity in y-direction, function of
!                    (ID,IS,IC)
!       IDCMIN 1D    frequency dependent counters in case of a current
!       IDCMAX 1D    frequency dependent counters in case of a current
!       ANYBIN 2D    Determines if a bin fall within a sweep
!       XCGRID       coordinates of computational grid in x-direction
!       YCGRID       coordinates of computational grid in y-direction
!
!     5. SUBROUTINES CALLING
!
!        SWOMPU
!
!     6. SUBROUTINES USED
!
!        ---
!
!     7. Common blocks used
!
!
!     8. REMARKS
!
!     9. STRUCTURE
!
!   ------------------------------------------------------------
!   For every sweep direction do,
!     For every point in S and D direction in sweep direction do,
!       predict values for action density at new point from values
!       of neighbour gridpoints taking into account spectral propagation
!       direction (with currents !!) and the boundary conditions.
!       --------------------------------------------------------
!       If wave action AC2 is negative, then
!         Give wave action initial value 1.E-10
!     ---------------------------------------------------------
!   End of SPREDT
!   ------------------------------------------------------------
!
!     10. SOURCE
!
!************************************************************************

   TYPE(spectral_window_t), INTENT(IN) :: WINDOW
   INTEGER  IS    ,ID    , &
      SWPDIR,IDDUM

   REAL     FAC_A ,FAC_B, WEIG1, WEIG2, TCF1, TCF2, CDEN, CNUM

   REAL  :: AC2(MDC,MSC,MCGRD)
!     Changed ICMAX to MICMAX, since MICMAX doesn't vary over gridpoint   40.22
   REAL  :: CAX(MDC,MSC,MICMAX)
   REAL  :: CAY(MDC,MSC,MICMAX)
!  RDX/RDY assumed-size: unstructured callers pass a 2-element array; SPREDT
!  only reads RDX(1:2). XCGRID/YCGRID are OPTIONAL because they are dereferenced
!  only on the OPTG==3 (curvilinear) branch below, which unstructured (OPTG==5)
!  never reaches. Passing under-sized/scalar placeholders here was a latent
!  mismatch that the module's explicit interface now rejects.
   REAL  :: RDX(*),  RDY(*), &
      OBREDF(MDC,MSC,2)
   REAL, OPTIONAL  :: XCGRID(MXC,MYC), YCGRID(MXC,MYC)

   LOGICAL  ANYBIN(MDC,MSC)

   INTEGER  IDIR, IDCUM, IDMIN, IDMAX, NCURID, NID(4)
   REAL     IDX, IDY, CLAT

   INTEGER, SAVE :: IENT = 0
   IF (LTRACE) CALL STRACE (IENT,'SPREDT')

   IF ( OPTG.EQ.3 .AND. CCURV ) THEN

!        --- curvilinear grid                                             41.53
!            consider the equation on a rectangular grid                  41.53
!            so that all bins will be filled                              41.53

      IDX=1./(XCGRID(st_ix1,st_iy1)-XCGRID(st_ix2,st_iy2))
      IDY=1./(YCGRID(st_ix1,st_iy1)-YCGRID(st_ix3,st_iy3))

      IF ( KSPHER.GT.0 ) THEN
         CLAT = COS(DEGRAD*(YCGRID(st_ix1,st_iy1)+YOFFS))
         IDX  = IDX / (CLAT * LENDEG)
         IDY  = IDY / LENDEG
      ENDIF

      IDCUM = 0
      DO IDIR = 1, 4
         NID(IDIR) = (MDC*IDIR)/4 - IDCUM
         IDCUM     = (MDC*IDIR)/4
      ENDDO

      ! determine loop bounds in spectral space for current sweep

      IDMIN = MDC+1
      IDMAX = 0

      IDIR   = 1
      NCURID = 0

      DO ID = 1, MDC

         IF ( IDIR.EQ.SWPDIR ) THEN
            IDMIN = MIN(ID,IDMIN)
            IDMAX = MAX(ID,IDMAX)
         ENDIF
         NCURID = NCURID + 1

         IF ( NCURID.GE.NID(IDIR) ) THEN
            IDIR   = IDIR + 1
            NCURID = 0
         ENDIF

      ENDDO

      DO IS = 1, MSC
         DO ID = IDMIN, IDMAX

            IF ( NUMOBS.GT.0 ) THEN
               TCF1 = OBREDF(ID,IS,1)
               TCF2 = OBREDF(ID,IS,2)
            ELSE
               TCF1 = 1.
               TCF2 = 1.
            ENDIF

            CDEN = IDX * CAX(ID,IS,1) + IDY * CAY(ID,IS,1)

            CNUM = IDX * CAX(ID,IS,2) * TCF1 * AC2(ID,IS,st_kc2) + &
               IDY * CAY(ID,IS,3) * TCF2 * AC2(ID,IS,st_kc3)

            IF (ACUPDA) AC2(ID,IS,IGP) = CNUM / CDEN

         ENDDO
      ENDDO

   ELSE
      DO IS = 1, WINDOW%ISSTOP
         DO IDDUM = WINDOW%IDCMIN(IS), WINDOW%IDCMAX(IS)
            ID = IDDUM
            IF (ID.LT.1) ID = ID + MDC
            IF (ID.GT.MDC) ID = ID - MDC
            IF ( ANYBIN(ID,IS) ) THEN

!             *** Computation of weighting coefs WEIG1 AND WEIG2 ***

               CDEN = RDX(1) * CAX(ID,IS,1) + RDY(1) * CAY(ID,IS,1)
               CNUM =  (RDX(1) + RDX(2)) * CAX(ID,IS,1) &
                  + (RDY(1) + RDY(2)) * CAY(ID,IS,1)
               WEIG1 = CDEN/CNUM
               WEIG2 = 1. - WEIG1

               IF (NUMOBS .GT. 0) THEN
                  TCF1 = OBREDF(ID,IS,1)
                  TCF2 = OBREDF(ID,IS,2)
               ELSE
                  TCF1 = 1.
                  TCF2 = 1.
               ENDIF
               FAC_A = TCF1 * WEIG1 * AC2(ID,IS,st_kc2)
               FAC_B = TCF2 * WEIG2 * AC2(ID,IS,st_kc3)

               IF (ACUPDA) &
                  AC2(ID,IS,IGP) = MAX ( 0. , (FAC_A + FAC_B))

            END IF
         END DO
      END DO
   END IF

   IF ( ITEST .GE. 140 .AND. TESTFL ) THEN
      WRITE(PRINTF,"(' PREDT : POINT INDX  SWPDIR         :',2I5)") IGP, SWPDIR
      DO IS = 1, WINDOW%ISSTOP
         DO IDDUM = WINDOW%IDCMIN(IS)-1, WINDOW%IDCMAX(IS)+1
            ID = MOD ( IDDUM - 1 + MDC , MDC ) + 1
            WRITE (PRINTF,"('       : IS ID AC2 AC2(2) AC2(3) ANYBIN   :', 2I5,3(E12.4),L4)") IS, &
                  ID, AC2(ID,IS,IGP),AC2(ID,IS,st_kc2),AC2(ID,IS,st_kc3),ANYBIN(ID,IS)
         END DO
      END DO
   END IF

!     End of the subroutine SPREDT
   RETURN
end subroutine SPREDT

!****************************************************************

SUBROUTINE SWAPAR ( DEP, MUDL, KWAVE, CGO, DMW, SPCSIG, st_kc, st_n, TESTFL, USE_OLD, PROPSL, SKIP_45, ONLY_CENTER )

!****************************************************************

   USE swan_service_interfaces, ONLY: STRACE
   USE swan_wave_physics, ONLY: KSCIP1, KSCIP2
   USE swan_input_grids
   USE swan_stencil, ONLY: MICMAX
   USE swan_physics_selection
   USE swan_numerics, ONLY: PNUMS, PNUMS_GRADK
   USE swan_physical_settings
   USE swan_computational_grid
   USE swan_spectral_grid
   USE swan_diagnostics_level
   USE swan_io_units
   USE m_propcache, ONLY: prop_cache_valid, prop_kwave, &
      prop_cgo, prop_dmw, prop_cache_old_valid, &
      prop_kwave_old, prop_cgo_old, prop_dmw_old

!   --|-----------------------------------------------------------|--
!     | Delft University of Technology                            |
!     | Faculty of Civil Engineering and Geosciences              |
!     | Environmental Fluid Mechanics Section                     |
!     | P.O. Box 5048, 2600 GA  Delft, The Netherlands            |
!     |                                                           |
!     | Programmers: The SWAN team                                |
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
!  0. Authors
!
!     30.72: IJsbrand Haagsma
!     30.81: Annette Kieftenburg
!     30.82: IJsbrand Haagsma
!     40.13: Nico Booij
!     40.41: Marcel Zijlema
!     40.59: Erick Rogers
!
!  1. Updates
!
!     20.96, Jan. 96: Computation of CGO etc. taken out of ID loop
!     30.72, Feb. 98: Introduced generic names XCGRID, YCGRID and SPCSIG for SWAN
!     30.81, Dec. 98: Argument list KSCIP1 adjusted
!     30.82, July 99: Corrected argumentlist KSCIP1
!     40.13, Oct. 01: single call to KSCIP1 instead of loop over call
!                     N and ND declared as arrays
!                     loop over IC now inside routine SWAPAR
!     40.41, Aug. 04: CG moved to DSPHER and code optimized
!     40.41, Oct. 04: common blocks replaced by modules, include files removed
!     40.59, Aug. 07: muddy bottom included
!
!  2. Purpose
!
!     computes the wave parameters K and CGO in the nearby
!     points, depending of the sweep direction.
!     The nearby points are indicated with the index IC (see
!     FUNCTION ICODE(_,_)
!
!  3. Method
!
!     The wave number K(IS,iC) is computed with the dispersion relation:
!
!     S = GRAV K(IS,IC)tanh(K(IS,IC)DEP(IX,IY))
!
!     where S = is logarithmic distributed via LOGSIG
!
!     The group velocity CGO in the case without current is equal to
!
!                    1       K(IS,IC)DEP(IX,IY)          S
!     CGO(IS,IC) = ( - + --------------------------) -----------
!                    2   2 sinh 2K(IS,IC)DEP(IX,IY)  |k(IS,IC)|
!
!  4. Argument variables
!
!     SPCSIG: Relative frequencies in computational domain in sigma-space

!     TESTFL : whether the grid point is a test point
   LOGICAL, INTENT(IN) :: TESTFL
   REAL    SPCSIG(MSC)

!        INTEGERS:
!        ---------
!
!        IX          Counter of gridpoints in x-direction
!        IY          Counter of gridpoints in y-direction
!        IS          Counter of relative frequency band
!        ICMAX       Maximum array size for the points of the molecule
!        MXC         Maximum counter of gridppoints in x-direction
!        MYC         Maximum counter of gridppoints in y-direction
!        MSC         Maximum counter of relative frequency
!        MDC         Maximum counter of directional distribution
!        ST_N        Number of points of the molecule for which KWAVE, CGO
!                    and DMW are computed
!
!        REALS:
!        ---------
!
!        GRAV        Gravitational acceleration
!
!        one and more dimensional arrays:
!        ---------------------------------
!
!        CGO       2D    Group velocity as function of X and Y and S in the
!                        direction of wave propagation in absence of currents
!        DEP       2D    Depth as function of X and Y at certain time
!        KWAVE     2D    wavenumber as function of the relative frequency S
!        ST_KC     1D    grid addresses of the points of the molecule (INTEGER)
!
!     5. SUBROUTINES CALLING
!
!        SWOMPU
!
!     6. SUBROUTINES USED
!
!        ---
!
!     7. Common blocks used
!
!
!     8. REMARKS
!
!     9. STRUCTURE
!
!   -------------------------------------------------------------
!   If depth is negative ( D(IX,IY) <= 0), then,
!     For every point in S and D-direction do,
!       Give wave parameters default values :
!       CGO(IS,IC)  =  0.    ,  {group velocity in absence of a current}
!       K(IS,IC)    = -1.    ,                             {wave number}
!     ---------------------------------------------------------
!   Else
!         Then for every IS do
!           call KSCIP1 to compute wave number and group velocity
!           call KSCIP2 to compute muddy wave number and group velocity
!         ------------------------------------------------------
!   end if
!   ------------------------------------------------------------
!   End of SWAPAR
!   ------------------------------------------------------------
!
!     10. SOURCE
!
!************************************************************************
!
!        IC          Dummy variable: ICode gridpoint:
!                      IC = 1  Top or Bottom gridpoint
!                      IC = 2  Left or Right gridpoint
!                      IC = 3  Central gridpoint
!                    Whether which value IC has, depends of the sweep
!                    If necessary IC can be enlarged by increasing
!                    the array size of ICMAX
   INTEGER      IC, IS, INDX
   REAL         DEPLOC, DM

   REAL         DEP(MCGRD)         , &
      MUDL(MCGRD)        , &
      KWAVE(MSC,MICMAX)  , &
      CGO(MSC,MICMAX)    , &
      DMW(MSC,MICMAX)

   INTEGER, SAVE :: IENT=0
!  Stencil addresses and width passed explicitly by SWOMPU.
   INTEGER, INTENT(IN) :: st_kc(MICMAX), st_n
   LOGICAL, INTENT(IN), OPTIONAL :: USE_OLD, SKIP_45, ONLY_CENTER
   INTEGER, INTENT(IN), OPTIONAL :: PROPSL
   LOGICAL :: READ_OLD, DO_SKIP_45, DO_ONLY_CENTER, NEED_KWAVE_ALL
   INTEGER :: SCHEME, IC_LIST(13), N_IC, II
   IF (LTRACE) CALL STRACE (IENT,'SWAPAR')
   READ_OLD = .FALSE.
   IF (PRESENT(USE_OLD)) READ_OLD = USE_OLD
   DO_SKIP_45 = .FALSE.
   IF (PRESENT(SKIP_45)) DO_SKIP_45 = SKIP_45
   DO_ONLY_CENTER = .FALSE.
   IF (PRESENT(ONLY_CENTER)) DO_ONLY_CENTER = ONLY_CENTER
   SCHEME = 0
   IF (PRESENT(PROPSL)) SCHEME = PROPSL

   IF ( .NOT.(TESTFL .AND. ITEST.GE.100) ) THEN
      IF ( READ_OLD .AND. prop_cache_old_valid ) THEN
         IF ( .NOT.TESTFL .AND. SCHEME.EQ.3 .AND. st_n.GE.5 ) THEN
            DO IC = 2, 5
               INDX = st_kc(IC)
               !$OMP SIMD
               DO IS = 1, MSC
                  CGO(IS,IC) = prop_cgo_old(IS,INDX)
               END DO
            END DO
            RETURN
         END IF
         NEED_KWAVE_ALL = INT(PNUMS(PNUMS_GRADK)).NE.0 .OR. IQCM.GT.0 .OR. IGEN.EQ.4
         DO IC = 1, st_n
            INDX = st_kc(IC)
            IF (IC.EQ.1 .OR. NEED_KWAVE_ALL) THEN
               !$OMP SIMD
               DO IS = 1, MSC
                  KWAVE(IS,IC) = prop_kwave_old(IS,INDX)
               END DO
            END IF
            !$OMP SIMD
            DO IS = 1, MSC
               CGO(IS,IC) = prop_cgo_old(IS,INDX)
            END DO
            IF (IMUD.GT.0 .AND. IC.EQ.1 .AND. ALLOCATED(prop_dmw_old)) THEN
               !$OMP SIMD
               DO IS = 1, MSC
                  DMW(IS,1) = prop_dmw_old(IS,INDX)
               END DO
            END IF
         END DO
         RETURN
      ELSE IF ( .NOT.READ_OLD .AND. prop_cache_valid ) THEN
         IF ( DO_ONLY_CENTER .AND. .NOT.TESTFL ) THEN
            INDX = st_kc(1)
            !$OMP SIMD
            DO IS = 1, MSC
               KWAVE(IS,1) = prop_kwave(IS,INDX)
               CGO(IS,1)   = prop_cgo(IS,INDX)
            END DO
            IF (IMUD.GT.0 .AND. ALLOCATED(prop_dmw)) THEN
               !$OMP SIMD
               DO IS = 1, MSC
                  DMW(IS,1) = prop_dmw(IS,INDX)
               END DO
            END IF
            RETURN
         END IF
         NEED_KWAVE_ALL = INT(PNUMS(PNUMS_GRADK)).NE.0 .OR. IQCM.GT.0 .OR. IGEN.EQ.4
         IF ( .NOT.NEED_KWAVE_ALL .AND. .NOT.TESTFL .AND. SCHEME.GE.1 .AND. SCHEME.LE.3 ) THEN
            INDX = st_kc(1)
            !$OMP SIMD
            DO IS = 1, MSC
               KWAVE(IS,1) = prop_kwave(IS,INDX)
               CGO(IS,1)   = prop_cgo(IS,INDX)
            END DO
            IF (IMUD.GT.0 .AND. ALLOCATED(prop_dmw)) THEN
               !$OMP SIMD
               DO IS = 1, MSC
                  DMW(IS,1) = prop_dmw(IS,INDX)
               END DO
            END IF
            IF (SCHEME.EQ.1 .AND. st_n.GE.3) THEN
               N_IC = 2
               IC_LIST(1:2) = [2, 3]
            ELSE IF (SCHEME.EQ.2 .AND. st_n.GE.7) THEN
               N_IC = 4
               IC_LIST(1:4) = [2, 3, 6, 7]
            ELSE IF (SCHEME.EQ.3 .AND. st_n.GE.9) THEN
               IF (DO_SKIP_45) THEN
                  N_IC = 6
                  IC_LIST(1:6) = [2, 3, 6, 7, 8, 9]
               ELSE
                  N_IC = 8
                  IC_LIST(1:8) = [2, 3, 4, 5, 6, 7, 8, 9]
               END IF
            ELSE
               N_IC = st_n - 1
               DO II = 1, N_IC
                  IC_LIST(II) = II + 1
               END DO
            END IF
            DO II = 1, N_IC
               IC = IC_LIST(II)
               INDX = st_kc(IC)
               !$OMP SIMD
               DO IS = 1, MSC
                  CGO(IS,IC) = prop_cgo(IS,INDX)
               END DO
            END DO
            RETURN
         END IF
         DO IC = 1, st_n
            INDX = st_kc(IC)
            IF (IC.EQ.1 .OR. NEED_KWAVE_ALL) THEN
               !$OMP SIMD
               DO IS = 1, MSC
                  KWAVE(IS,IC) = prop_kwave(IS,INDX)
               END DO
            END IF
            !$OMP SIMD
            DO IS = 1, MSC
               CGO(IS,IC) = prop_cgo(IS,INDX)
            END DO
            IF (IMUD.GT.0 .AND. IC.EQ.1 .AND. ALLOCATED(prop_dmw)) THEN
               !$OMP SIMD
               DO IS = 1, MSC
                  DMW(IS,1) = prop_dmw(IS,INDX)
               END DO
            END IF
         END DO
         RETURN
      END IF
   END IF

   DO IC = 1, st_n
      INDX   = st_kc(IC)
      DEPLOC = DEP(INDX)
      IF ( READ_OLD .AND. prop_cache_old_valid ) THEN
         IF (IC.EQ.1 .OR. INT(PNUMS(PNUMS_GRADK)).NE.0 .OR. IQCM.GT.0 .OR. IGEN.EQ.4) THEN
            KWAVE(1:MSC,IC) = prop_kwave_old(1:MSC,INDX)
         END IF
         CGO(1:MSC,IC) = prop_cgo_old(1:MSC,INDX)
         IF (IMUD.GT.0 .AND. IC.EQ.1 .AND. ALLOCATED(prop_dmw_old)) DMW(1:MSC,IC) = prop_dmw_old(1:MSC,INDX)
      ELSE IF ( .NOT.READ_OLD .AND. prop_cache_valid ) THEN
         IF (IC.EQ.1 .OR. INT(PNUMS(PNUMS_GRADK)).NE.0 .OR. IQCM.GT.0 .OR. IGEN.EQ.4) THEN
            KWAVE(1:MSC,IC) = prop_kwave(1:MSC,INDX)
         END IF
         CGO(1:MSC,IC) = prop_cgo(1:MSC,INDX)
         IF (IMUD.GT.0 .AND. IC.EQ.1 .AND. ALLOCATED(prop_dmw)) DMW(1:MSC,IC) = prop_dmw(1:MSC,INDX)
      ELSE
         IF (VARMUD) THEN
            DM = MUDL(INDX)
         ELSE
            DM = PMUD(1)
         ENDIF
         IF ( DEPLOC .LE. DEPMIN) THEN
!         *** depth is negative ***
            do IS = 1, MSC
               KWAVE(IS,IC) = -1.
               CGO(IS,IC)   = 0.
               DMW(IS,IC)   = 0.
            end do
         ELSE
!       *** call KSCIP1 to compute KWAVE and CGO ***
            BLOCK
               REAL :: SWAPAR_REFRACTIVE_INDEX(1:MSC)
               REAL :: SWAPAR_REFRACTIVE_DERIVATIVE(1:MSC)
               CALL KSCIP1 (MSC, SPCSIG, DEPLOC, KWAVE(1,IC) , &
                  CGO(1,IC), SWAPAR_REFRACTIVE_INDEX, &
                  SWAPAR_REFRACTIVE_DERIVATIVE)
               IF (IMUD.EQ.1) THEN
!         *** call KSCIP2 to compute KWAVE, CGO and DMW ***
                  CALL KSCIP2 (MSC, SPCSIG, DEPLOC, KWAVE(1,IC) , &
                     CGO(1,IC), SWAPAR_REFRACTIVE_INDEX, &
                     SWAPAR_REFRACTIVE_DERIVATIVE, DMW(1,IC), DM)
               ELSE
                  DMW(1:MSC,IC) = 0.
               ENDIF
            END BLOCK
         ENDIF
      ENDIF

      IF ( TESTFL .AND. IC .EQ. 1 .AND. ITEST.GE. 100 ) THEN
         WRITE(PRINTF, &
               "(' SWAPAR :                   DEP :',E12.4, /, '   IS          K           CGO                 :')") DEP(st_kc(IC))
         do IS = 1, MSC
            WRITE(PRINTF,"(I4, 2E12.4)") IS, KWAVE(IS,IC), CGO(IS,IC)
         end do
      END IF
   ENDDO

!     end of subroutine SWAPAR
   RETURN
end subroutine SWAPAR

!*******************************************************************

SUBROUTINE SWAPRE ( DEP, MUDL, SPCSIG, DEP_OLD, MUDL_OLD )
   USE swan_service_interfaces, ONLY: MSGERR
   USE swan_wave_physics, ONLY: KSCIP1, KSCIP2

!*******************************************************************
!
!     Precompute dispersion quantities for a time step or stationary run.
!     The resulting module arrays are read-only inside the OpenMP sweeps.
!     Across nonstationary time steps the arrays stay allocated and points
!     whose depth (and mud thickness) did not change keep their stored
!     values. For S&L with a changing depth or mud layer, DEP_OLD/MUDL_OLD
!     fills the cache for the previous time level as well, copying from
!     the previous step's cache wherever the depth matches.

   USE swan_numerics, ONLY: LBOTMO, PNUMS, PNUMS_GRADK, NSTATC
   !$ USE swan_diagnostics_level, ONLY: LTRACE
   USE swan_test_output, ONLY: NPTST
   USE swan_input_grids
   USE swan_physics_selection
   USE swan_physical_settings
   USE swan_computational_grid
   USE swan_spectral_grid
   USE m_propcache, ONLY: prop_cache_valid, prop_cache_old_valid, prop_kwave, &
      prop_cgo, prop_dmw, prop_kwave_old, prop_cgo_old, prop_dmw_old, &
      prop_cache_reset, prop_sinh2, prop_tanh2, prop_sinh2kd, &
      prop_dep, prop_mud, prop_spcsig, prop_dep_old, prop_mud_old, &
      prop_depmin_cached, prop_imud_cached, prop_pmud_cached, prop_grav_cached, prop_cache_no_room, &
      bottom_motion_factors, bottom_sinh2

   IMPLICIT NONE(TYPE, EXTERNAL)

   REAL, INTENT(IN) :: DEP(MCGRD), MUDL(MCGRD), SPCSIG(MSC)
   REAL, INTENT(IN), OPTIONAL :: DEP_OLD(MCGRD), MUDL_OLD(MCGRD)
   INTEGER IP, ISTAT, IS_P
   REAL DEPLOC, DM, KD_P
   LOGICAL :: NEED_BOTTOM, NEED_TANH2, NEED_SINH2KD
   LOGICAL :: SAME_GRID, CAN_REUSE, CAN_REUSE_OLD, NEED_MUD, MATCH, ALL_MATCH
   REAL, ALLOCATABLE :: TMP_2D(:,:), TMP_1D(:)
   REAL SWAPRE_REFRACTIVE_INDEX(MSC)
   REAL SWAPRE_REFRACTIVE_DERIVATIVE(MSC)

   NEED_BOTTOM = IBOT.GE.1 .OR. LBOTMO .OR. IWCAP.EQ.8 .OR. NPTST.GT.0
   NEED_TANH2 = IWCAP.EQ.8
   NEED_MUD = IMUD.EQ.1
   ALL_MATCH = .FALSE.
!     After a failed allocation the computation goes on without the cache
!     (SWAPAR then works out every point, as without it) and does not try
!     again until the cache is cleared.
   IF (prop_cache_no_room) RETURN
   NEED_SINH2KD = INT(PNUMS(PNUMS_GRADK)).EQ.0 .OR. ICUR.EQ.1 .OR. NSTATC.NE.0

   SAME_GRID = prop_cache_valid .AND. ALLOCATED(prop_kwave) .AND. ALLOCATED(prop_dep) .AND. &
      ALLOCATED(prop_spcsig)
   IF (SAME_GRID) THEN
      SAME_GRID = SIZE(prop_kwave,1).EQ.MSC .AND. SIZE(prop_kwave,2).EQ.MCGRD .AND. &
         SIZE(prop_spcsig).EQ.MSC .AND. prop_imud_cached.EQ.IMUD .AND. &
         prop_depmin_cached.EQ.DEPMIN .AND. prop_grav_cached.EQ.GRAV .AND. &
         ALL(prop_pmud_cached.EQ.PMUD(1:5))
   END IF
   IF (SAME_GRID) THEN
      IF (ANY(prop_spcsig .NE. SPCSIG)) SAME_GRID = .FALSE.
   END IF

   ! Previous time level cache (S&L with changing depth or mud).
   ! Checked before updating the current cache so that points whose old
   ! depth equals the previous step's new depth can be copied directly.
   IF (PRESENT(DEP_OLD) .AND. PRESENT(MUDL_OLD)) THEN
      CAN_REUSE_OLD = prop_cache_old_valid .AND. SAME_GRID .AND. ALLOCATED(prop_kwave_old) .AND. &
         (ALLOCATED(prop_dmw_old) .EQV. NEED_MUD)
      IF (CAN_REUSE_OLD) THEN
         IF (SIZE(prop_kwave_old,1).NE.MSC .OR. SIZE(prop_kwave_old,2).NE.MCGRD) CAN_REUSE_OLD = .FALSE.
      END IF
      ALL_MATCH = .FALSE.
      IF (CAN_REUSE_OLD .AND. .NOT.NEED_MUD) THEN
         ALL_MATCH = ALL(prop_dep(1:MCGRD) .EQ. DEP_OLD(1:MCGRD))
      END IF
      IF (ALL_MATCH) THEN
!        Between consecutive nonstationary steps, DEP_OLD equals the previous
!        step's DEP everywhere. Swap the two caches in O(1) via MOVE_ALLOC
!        instead of copying MSC x MCGRD arrays.
         CALL MOVE_ALLOC(prop_kwave_old, TMP_2D)
         CALL MOVE_ALLOC(prop_kwave, prop_kwave_old)
         CALL MOVE_ALLOC(TMP_2D, prop_kwave)
         CALL MOVE_ALLOC(prop_cgo_old, TMP_2D)
         CALL MOVE_ALLOC(prop_cgo, prop_cgo_old)
         CALL MOVE_ALLOC(TMP_2D, prop_cgo)
         CALL MOVE_ALLOC(prop_dep_old, TMP_1D)
         CALL MOVE_ALLOC(prop_dep, prop_dep_old)
         CALL MOVE_ALLOC(TMP_1D, prop_dep)
      ELSE IF (.NOT.ALLOCATED(prop_kwave_old) .OR. .NOT.CAN_REUSE_OLD) THEN
         IF (ALLOCATED(prop_kwave_old)) THEN
            IF (SIZE(prop_kwave_old,1).NE.MSC .OR. SIZE(prop_kwave_old,2).NE.MCGRD) THEN
               DEALLOCATE(prop_kwave_old, prop_cgo_old, prop_dep_old)
               IF (ALLOCATED(prop_dmw_old)) DEALLOCATE(prop_dmw_old)
               IF (ALLOCATED(prop_mud_old)) DEALLOCATE(prop_mud_old)
            END IF
         END IF
         IF (ALLOCATED(prop_dmw_old) .AND. .NOT.NEED_MUD) DEALLOCATE(prop_dmw_old)
         ISTAT = 0
         IF (.NOT.ALLOCATED(prop_kwave_old)) THEN
            ALLOCATE(prop_kwave_old(MSC,MCGRD), prop_cgo_old(MSC,MCGRD), &
               prop_dep_old(MCGRD), STAT=ISTAT)
         END IF
         IF (ISTAT.EQ.0 .AND. NEED_MUD .AND. .NOT.ALLOCATED(prop_dmw_old)) THEN
            ALLOCATE(prop_dmw_old(MSC,MCGRD), STAT=ISTAT)
         END IF
         IF (ISTAT.EQ.0 .AND. NEED_MUD .AND. .NOT.ALLOCATED(prop_mud_old)) THEN
            ALLOCATE(prop_mud_old(MCGRD), STAT=ISTAT)
         END IF
         IF (ISTAT.NE.0) THEN
            prop_cache_old_valid = .FALSE.
            IF (ALLOCATED(prop_kwave_old)) DEALLOCATE(prop_kwave_old)
            IF (ALLOCATED(prop_cgo_old))   DEALLOCATE(prop_cgo_old)
            IF (ALLOCATED(prop_dmw_old))   DEALLOCATE(prop_dmw_old)
            IF (ALLOCATED(prop_dep_old))   DEALLOCATE(prop_dep_old)
            IF (ALLOCATED(prop_mud_old))   DEALLOCATE(prop_mud_old)
         ELSE
            !$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(IP, DEPLOC, DM, MATCH, &
               !$OMP SWAPRE_REFRACTIVE_INDEX, SWAPRE_REFRACTIVE_DERIVATIVE) SCHEDULE(STATIC) IF(.NOT.LTRACE)
            DO IP = 1, MCGRD
               DEPLOC = DEP_OLD(IP)
               IF (NEED_MUD) THEN
                  IF (VARMUD) THEN
                     DM = MUDL_OLD(IP)
                  ELSE
                     DM = PMUD(1)
                  END IF
               ELSE
                  DM = 0.
               END IF
               MATCH = .FALSE.
               IF (SAME_GRID) THEN
                  MATCH = prop_dep(IP).EQ.DEPLOC
                  IF (MATCH .AND. NEED_MUD) MATCH = prop_mud(IP).EQ.DM
               END IF
               IF (MATCH) THEN
                  prop_kwave_old(:,IP) = prop_kwave(:,IP)
                  prop_cgo_old(:,IP)   = prop_cgo(:,IP)
                  IF (NEED_MUD) prop_dmw_old(:,IP) = prop_dmw(:,IP)
               ELSE IF (DEPLOC.LE.DEPMIN) THEN
                  prop_kwave_old(:,IP) = -1.
                  prop_cgo_old(:,IP)   = 0.
                  IF (NEED_MUD) prop_dmw_old(:,IP) = 0.
               ELSE
                  CALL KSCIP1 (MSC, SPCSIG, DEPLOC, prop_kwave_old(1,IP), &
                     prop_cgo_old(1,IP), SWAPRE_REFRACTIVE_INDEX, &
                     SWAPRE_REFRACTIVE_DERIVATIVE)
                  IF (NEED_MUD) THEN
                     CALL KSCIP2 (MSC, SPCSIG, DEPLOC, prop_kwave_old(1,IP), &
                        prop_cgo_old(1,IP), SWAPRE_REFRACTIVE_INDEX, &
                        SWAPRE_REFRACTIVE_DERIVATIVE, prop_dmw_old(1,IP), DM)
                  END IF
               END IF
               prop_dep_old(IP) = DEPLOC
               IF (NEED_MUD) prop_mud_old(IP) = DM
            END DO
            !$OMP END PARALLEL DO
            prop_cache_old_valid = .TRUE.
         END IF
      ELSE
         !$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(IP, DEPLOC, DM, MATCH, &
            !$OMP SWAPRE_REFRACTIVE_INDEX, SWAPRE_REFRACTIVE_DERIVATIVE) SCHEDULE(STATIC) IF(.NOT.LTRACE)
         DO IP = 1, MCGRD
            DEPLOC = DEP_OLD(IP)
            IF (NEED_MUD) THEN
               IF (VARMUD) THEN
                  DM = MUDL_OLD(IP)
               ELSE
                  DM = PMUD(1)
               END IF
            ELSE
               DM = 0.
            END IF
            MATCH = prop_dep_old(IP).EQ.DEPLOC
            IF (MATCH .AND. NEED_MUD) MATCH = prop_mud_old(IP).EQ.DM
            IF (MATCH) CYCLE
            IF (prop_dep_old(IP).LE.DEPMIN .AND. DEPLOC.LE.DEPMIN) THEN
               prop_dep_old(IP) = DEPLOC
               CYCLE
            END IF
            MATCH = prop_dep(IP).EQ.DEPLOC
            IF (MATCH .AND. NEED_MUD) MATCH = prop_mud(IP).EQ.DM
            IF (MATCH) THEN
               prop_kwave_old(:,IP) = prop_kwave(:,IP)
               prop_cgo_old(:,IP)   = prop_cgo(:,IP)
               IF (NEED_MUD) prop_dmw_old(:,IP) = prop_dmw(:,IP)
            ELSE IF (DEPLOC.LE.DEPMIN) THEN
               prop_kwave_old(:,IP) = -1.
               prop_cgo_old(:,IP)   = 0.
               IF (NEED_MUD) prop_dmw_old(:,IP) = 0.
            ELSE
               CALL KSCIP1 (MSC, SPCSIG, DEPLOC, prop_kwave_old(1,IP), &
                  prop_cgo_old(1,IP), SWAPRE_REFRACTIVE_INDEX, &
                  SWAPRE_REFRACTIVE_DERIVATIVE)
               IF (NEED_MUD) THEN
                  CALL KSCIP2 (MSC, SPCSIG, DEPLOC, prop_kwave_old(1,IP), &
                     prop_cgo_old(1,IP), SWAPRE_REFRACTIVE_INDEX, &
                     SWAPRE_REFRACTIVE_DERIVATIVE, prop_dmw_old(1,IP), DM)
               END IF
            END IF
            prop_dep_old(IP) = DEPLOC
            IF (NEED_MUD) prop_mud_old(IP) = DM
         END DO
         !$OMP END PARALLEL DO
      END IF
   ELSE
      prop_cache_old_valid = .FALSE.
   END IF

   CAN_REUSE = SAME_GRID .AND. &
      (ALLOCATED(prop_sinh2) .EQV. NEED_BOTTOM) .AND. &
      (ALLOCATED(prop_tanh2) .EQV. (NEED_BOTTOM .AND. NEED_TANH2)) .AND. &
      (ALLOCATED(prop_sinh2kd) .EQV. NEED_SINH2KD) .AND. &
      (ALLOCATED(prop_dmw) .EQV. NEED_MUD) .AND. &
      (IMUD.NE.1 .OR. ALLOCATED(prop_mud))

   IF (.NOT.CAN_REUSE) THEN
      prop_cache_valid = .FALSE.
      IF (ALLOCATED(prop_kwave))   DEALLOCATE(prop_kwave)
      IF (ALLOCATED(prop_cgo))     DEALLOCATE(prop_cgo)
      IF (ALLOCATED(prop_dmw))     DEALLOCATE(prop_dmw)
      IF (ALLOCATED(prop_sinh2))   DEALLOCATE(prop_sinh2)
      IF (ALLOCATED(prop_tanh2))   DEALLOCATE(prop_tanh2)
      IF (ALLOCATED(prop_sinh2kd)) DEALLOCATE(prop_sinh2kd)
      IF (ALLOCATED(prop_dep))     DEALLOCATE(prop_dep)
      IF (ALLOCATED(prop_mud))     DEALLOCATE(prop_mud)
      IF (ALLOCATED(prop_spcsig))  DEALLOCATE(prop_spcsig)

      ISTAT = 0
      ALLOCATE(prop_kwave(MSC,MCGRD), prop_cgo(MSC,MCGRD), &
         prop_dep(MCGRD), prop_spcsig(MSC), STAT=ISTAT)
      IF (ISTAT.EQ.0 .AND. NEED_MUD) ALLOCATE(prop_dmw(MSC,MCGRD), prop_mud(MCGRD), STAT=ISTAT)
      IF ( ISTAT.NE.0 ) THEN
         CALL prop_cache_reset()
         prop_cache_no_room = .TRUE.
         CALL MSGERR (1, &
            'no room for the propagation cache in SWAPRE; the dispersion relation is solved per point')
         RETURN
      ENDIF

!     SINTGRL also uses two functions of wavenumber and depth. Cache these
!     if there is room. It can still compute them as needed otherwise.
!     Each table is made only where something reads it: sinh(kd)**2 for
!     the bottom friction (SBOT) and the orbital motion near the bottom
!     (SINTGRL: friction, the output of UBOT, URMS or TMBOT, a test point);
!     tanh(kd)**2 only for the swell dissipation of ST6; sinh(2kd) for the
!     depth gradient in SPROSD, under the same condition as there.
      ISTAT = 0
      IF (NEED_BOTTOM) ALLOCATE(prop_sinh2(MSC,MCGRD), STAT=ISTAT)
      IF (ISTAT.EQ.0 .AND. NEED_BOTTOM .AND. NEED_TANH2) ALLOCATE(prop_tanh2(MSC,MCGRD), STAT=ISTAT)
      IF (ISTAT.NE.0) THEN
         IF (ALLOCATED(prop_sinh2)) DEALLOCATE(prop_sinh2)
         IF (ALLOCATED(prop_tanh2)) DEALLOCATE(prop_tanh2)
      END IF
      ISTAT = 0
      IF (NEED_SINH2KD) ALLOCATE(prop_sinh2kd(MSC,MCGRD), STAT=ISTAT)
      IF (ISTAT.NE.0 .AND. ALLOCATED(prop_sinh2kd)) DEALLOCATE(prop_sinh2kd)
   END IF

   !$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(IP, DEPLOC, DM, IS_P, KD_P, MATCH, &
      !$OMP SWAPRE_REFRACTIVE_INDEX, SWAPRE_REFRACTIVE_DERIVATIVE) SCHEDULE(STATIC) IF(.NOT.LTRACE)
   DO IP = 1, MCGRD
      DEPLOC = DEP(IP)
      IF ( NEED_MUD ) THEN
         IF ( VARMUD ) THEN
            DM = MUDL(IP)
         ELSE
            DM = PMUD(1)
         ENDIF
      ELSE
         DM = 0.
      END IF
      IF ( CAN_REUSE ) THEN
         MATCH = prop_dep(IP).EQ.DEPLOC
         IF (MATCH .AND. NEED_MUD) MATCH = prop_mud(IP).EQ.DM
         IF (MATCH) THEN
!           When ALL_MATCH swapped prop_kwave/prop_cgo from t-2, those match
!           DEPLOC (skipping KSCIP1), but prop_sinh2/prop_tanh2/prop_sinh2kd
!           still hold t-1 and must be refreshed for wet points.
            IF (ALL_MATCH .AND. DEPLOC.GT.DEPMIN) THEN
               IF (ALLOCATED(prop_tanh2)) THEN
                  CALL bottom_motion_factors(MSC, prop_kwave(:,IP), DEPLOC, prop_sinh2(:,IP), prop_tanh2(:,IP))
               ELSE IF (ALLOCATED(prop_sinh2)) THEN
                  CALL bottom_sinh2(MSC, prop_kwave(:,IP), DEPLOC, prop_sinh2(:,IP))
               END IF
               IF (ALLOCATED(prop_sinh2kd)) THEN
                  DO IS_P = 1, MSC
                     KD_P = MIN(30., prop_kwave(IS_P, IP) * DEPLOC)
                     prop_sinh2kd(IS_P, IP) = SINH(2. * KD_P)
                  END DO
               END IF
            END IF
            CYCLE
         END IF
         IF ( prop_dep(IP).LE.DEPMIN .AND. DEPLOC.LE.DEPMIN ) THEN
            prop_dep(IP) = DEPLOC
            CYCLE
         END IF
      END IF
      IF ( DEPLOC.LE.DEPMIN ) THEN
         prop_kwave(:,IP) = -1.
         prop_cgo(:,IP)   = 0.
         IF (NEED_MUD) prop_dmw(:,IP) = 0.
      ELSE
         CALL KSCIP1 (MSC, SPCSIG, DEPLOC, prop_kwave(1,IP), &
            prop_cgo(1,IP), SWAPRE_REFRACTIVE_INDEX, &
            SWAPRE_REFRACTIVE_DERIVATIVE)
         IF ( NEED_MUD ) THEN
            CALL KSCIP2 (MSC, SPCSIG, DEPLOC, prop_kwave(1,IP), &
               prop_cgo(1,IP), SWAPRE_REFRACTIVE_INDEX, &
               SWAPRE_REFRACTIVE_DERIVATIVE, prop_dmw(1,IP), DM)
         ENDIF
         IF (ALLOCATED(prop_tanh2)) THEN
            CALL bottom_motion_factors(MSC, prop_kwave(:,IP), DEPLOC, prop_sinh2(:,IP), prop_tanh2(:,IP))
         ELSE IF (ALLOCATED(prop_sinh2)) THEN
            CALL bottom_sinh2(MSC, prop_kwave(:,IP), DEPLOC, prop_sinh2(:,IP))
         END IF
         IF (ALLOCATED(prop_sinh2kd)) THEN
            DO IS_P = 1, MSC
               KD_P = MIN(30., prop_kwave(IS_P, IP) * DEPLOC)
               prop_sinh2kd(IS_P, IP) = SINH(2. * KD_P)
            END DO
         END IF
      ENDIF
      prop_dep(IP) = DEPLOC
      IF (NEED_MUD) prop_mud(IP) = DM
   ENDDO
   !$OMP END PARALLEL DO
   prop_spcsig(:) = SPCSIG(:)
   prop_depmin_cached = DEPMIN
   prop_imud_cached = IMUD
   prop_pmud_cached = PMUD(1:5)
   prop_grav_cached = GRAV
   prop_cache_valid = .TRUE.

   RETURN
end subroutine SWAPRE

!*******************************************************************

SUBROUTINE SWAPRE_REFRESH_IN_PARALLEL ( DEP, MUDL, SPCSIG )

!*******************************************************************
!
!     Refresh the precomputed dispersion cache inside an active OpenMP
!     parallel region (used after SETUPP updates DEP2 between outer
!     iterations of SWCOMP). Only grid points whose depth (or mud layer)
!     changed since the previous iteration are recomputed.

   USE swan_wave_physics, ONLY: KSCIP1, KSCIP2
   USE swan_input_grids, ONLY: VARMUD
   USE swan_physics_selection, ONLY: IMUD, PMUD
   USE swan_physical_settings, ONLY: DEPMIN
   USE swan_computational_grid, ONLY: MCGRD
   USE swan_spectral_grid, ONLY: MSC
   USE m_propcache, ONLY: prop_cache_valid, prop_kwave, prop_cgo, prop_dmw, &
      prop_sinh2, prop_tanh2, prop_sinh2kd, prop_dep, prop_mud, &
      bottom_motion_factors, bottom_sinh2

   IMPLICIT NONE(TYPE, EXTERNAL)

   REAL, INTENT(IN) :: DEP(MCGRD), MUDL(MCGRD), SPCSIG(MSC)
   INTEGER :: IP, IS_P
   REAL :: DEPLOC, DM, KD_P
   LOGICAL :: NEED_MUD, MATCH
   REAL :: REFR_IDX(MSC), REFR_DER(MSC)

   IF (.NOT.prop_cache_valid) RETURN
   NEED_MUD = IMUD.EQ.1

   !$OMP DO SCHEDULE(STATIC, 16)
   DO IP = 1, MCGRD
      DEPLOC = DEP(IP)
      IF (NEED_MUD) THEN
         IF (VARMUD) THEN
            DM = MUDL(IP)
         ELSE
            DM = PMUD(1)
         END IF
      ELSE
         DM = 0.
      END IF
      MATCH = prop_dep(IP).EQ.DEPLOC
      IF (MATCH .AND. NEED_MUD) MATCH = prop_mud(IP).EQ.DM
      IF (MATCH) CYCLE
      IF (prop_dep(IP).LE.DEPMIN .AND. DEPLOC.LE.DEPMIN) THEN
         prop_dep(IP) = DEPLOC
         CYCLE
      END IF
      IF (DEPLOC.LE.DEPMIN) THEN
         prop_kwave(:,IP) = -1.
         prop_cgo(:,IP)   = 0.
         IF (NEED_MUD) prop_dmw(:,IP) = 0.
      ELSE
         CALL KSCIP1 (MSC, SPCSIG, DEPLOC, prop_kwave(1,IP), &
            prop_cgo(1,IP), REFR_IDX, REFR_DER)
         IF (NEED_MUD) THEN
            CALL KSCIP2 (MSC, SPCSIG, DEPLOC, prop_kwave(1,IP), &
               prop_cgo(1,IP), REFR_IDX, REFR_DER, prop_dmw(1,IP), DM)
         END IF
         IF (ALLOCATED(prop_tanh2)) THEN
            CALL bottom_motion_factors(MSC, prop_kwave(:,IP), DEPLOC, prop_sinh2(:,IP), prop_tanh2(:,IP))
         ELSE IF (ALLOCATED(prop_sinh2)) THEN
            CALL bottom_sinh2(MSC, prop_kwave(:,IP), DEPLOC, prop_sinh2(:,IP))
         END IF
         IF (ALLOCATED(prop_sinh2kd)) THEN
            DO IS_P = 1, MSC
               KD_P = MIN(30., prop_kwave(IS_P, IP) * DEPLOC)
               prop_sinh2kd(IS_P, IP) = SINH(2. * KD_P)
            END DO
         END IF
      END IF
      prop_dep(IP) = DEPLOC
      IF (NEED_MUD) prop_mud(IP) = DM
   END DO
   !$OMP END DO NOWAIT

end subroutine SWAPRE_REFRESH_IN_PARALLEL

!*******************************************************************

SUBROUTINE SWP_CACHE_PREPARE ( KGRPNT, XCGRID, YCGRID, DEP1, DEP2, UX2, UY2, CROSS, &
   SPCSIG, SPCDIR, SPHER_COS, SPHER_TANR, DYNDEP, IT )

!*******************************************************************
!
!     Precompute iteration-invariant sweep geometry, stencils, active
!     direction sectors and frequency-space refraction/current gradients
!     for structured grids (stationary and nonstationary, BSBT/SORDUP/S&L,
!     both zero-current and constant-over-iteration current). Built once
!     in parallel before the iteration loop of SWCOMP and reused across
!     consecutive fixed-depth, fixed-current nonstationary time steps
!     within one COMPUTE NONSTAT.
!
!     Only activates when depth, current and sweep sectors cannot change
!     across iterations of the current time step (no diffraction, no test
!     points, no current+setup, full circle, non-repeating 2D grid).
!     Points with obstacle links, budget output, irregular sectors,
!     lowest-frequency current blocking, or wet-to-dry stencil mismatches
!     under DYNDEP are left unmarked (without SWP_FLAG_FAST_OK) so SWOMPU
!     runs its standard code path on those points.

   USE, INTRINSIC :: ISO_FORTRAN_ENV, ONLY: INT16, INT32
   USE m_propcache, ONLY: prop_cache_valid, prop_cache_old_valid, prop_kwave, prop_cgo, prop_sinh2kd, &
      swp_cache_valid, swp_refr_valid, swp_r, swp_kc, swp_win, &
      swp_idcmin, swp_idcmax, swp_isstop, swp_cur_grad, swp_ux, swp_uy, &
      swp_cos_lat, swp_tan_lat_r, swp_refr, swp_is_refr_max, &
      SWP_FLAG_FAST_OK, SWP_FLAG_SKIP, SWP_FLAG_ALL5_WET, SWP_FLAG_GEOM_OK, &
      SWP_FLAG_SAME_RANGE, SWP_FLAG_NO_SHEAR, SWP_FLAG_FULL_IS, swp_cache_reset, &
      swp_cache_last_it, swp_cache_mxc, swp_cache_myc, swp_cache_mcgrd, &
      swp_cache_msc, swp_cache_mdc, swp_cache_propsc, swp_cache_kspher, &
      swp_cache_irefr, swp_cache_igradk, swp_cache_numobs, swp_cache_icur, &
      swp_cache_ladds, swp_cache_dyndep, swp_cache_use_lcton
   USE swan_budget_points, ONLY: BUDGET_AT, budget_everywhere
   USE swan_numerics, ONLY: NSTATC, LSETUP, ITERMX, NUMOBS, LADDS, &
      PNUMS, PNUMS_GRADK, PNUMS_LCTON, PNUMS_LCTFRQ, PNUMS_LCTPP, PNUMS_LCTCON, &
      PNUMS_LCSON, PNUMS_SCHEMEFR
   USE swan_propagation_scheme, ONLY: PROPSC, PROPFL, WAVAGE
   USE swan_physics_selection, ONLY: ICUR, IDIFFR, PDIFFR, IDIFFR, IREFR, ITFRE, IQCM, IGEN, IMUD
   USE swan_physical_settings, ONLY: DEPMIN
   USE swan_computational_grid, ONLY: MXC, MYC, MCGRD, ONED
   USE swan_spectral_grid, ONLY: MSC, MDC, MTC, FULCIR
   USE swan_spherical_geometry, ONLY: KSPHER, KREPTX, LENDEG
   USE swan_test_output, ONLY: NPTST
   USE swan_math_constants, ONLY: PI2
   !$ USE swan_diagnostics_level, ONLY: LTRACE

   IMPLICIT NONE(TYPE, EXTERNAL)

   INTEGER, INTENT(IN) :: KGRPNT(MXC,MYC), CROSS(2,MCGRD)
   REAL, INTENT(IN) :: XCGRID(MXC,MYC), YCGRID(MXC,MYC)
   REAL, INTENT(IN) :: DEP1(MCGRD), DEP2(MCGRD), UX2(MCGRD), UY2(MCGRD)
   REAL, INTENT(IN) :: SPCSIG(MSC), SPCDIR(MDC,6)
   REAL, INTENT(IN) :: SPHER_COS(:,:), SPHER_TANR(:,:)
   LOGICAL, INTENT(IN) :: DYNDEP
   INTEGER, INTENT(IN) :: IT

   LOGICAL :: WANT_REFR, NEED_REFR_TABLE, NEED_ALL5_CHECK, USE_SINH_CACHE, USE_LCTON
   LOGICAL :: CUR_SAME, NO_SHEAR_PT, SAME_RNG, FULL_IS_PT
   INTEGER :: IGRADK, ISTAT, IX, IY, IP, SWPDIR, KSX, KSY, IC, ID, IS, NKC_STOR
   INTEGER :: PROPSL_L, ST_NM_L, ST_IX_L(13), ST_IY_L(13), ST_KC_L(13), LINK_L(10)
   INTEGER :: IP_XP, IP_XM, IP_YP, IP_YM, IS_MAX_L
   INTEGER :: IDSUM, IDCLOW, IDCHGH, SECTOR_IS, ISSLOW_L, ISSTOP_L, IDDLOW_L, IDDTOP_L, IDTOT_L
   INTEGER :: IDCMIN_L(MSC), IDCMAX_L(MSC)
   LOGICAL :: INSIDE, HAS_OBS, IRREGULAR, EXACT_SECT, PREV, CUR, IN_BIN(256)
   LOGICAL :: ALL5_WET_D1, ALL5_WET_D2, ALL5_WET, ALL5_MISMATCH, POINT_BUDGET
   LOGICAL :: WANT_GENR_L, WANT_REDS_L, WANT_TRAN_L, WANT_RADS_L
   INTEGER :: NDISP_L
   INTEGER(INT16) :: FLAGS
   REAL :: DX1, DY1, DX2, DY2, DET, RDX1, RDX2, RDY1, RDY2
   REAL :: CG1, CAX1, CAY1, CAXMID, CAYMID, UX_PT, UY_PT
   REAL :: CLOC1, CLOC_XP, CLOC_XM, CLOC_YP, CLOC_YM, FAC, KD1, VLSINH
   REAL :: DXI_D, DETA_D, DXI_UX, DETA_UX, DXI_UY, DETA_UY, FRLIM, PP
   REAL :: LCTON_FAC(MSC)

   IGRADK = INT(PNUMS(PNUMS_GRADK))
   USE_LCTON = INT(PNUMS(PNUMS_LCTON)).EQ.1

!     In a fixed-depth nonstationary COMPUTE without setup, reuse the
!     existing cache across consecutive time steps (IT = 2..MTC) whenever
!     the current field (if active) is also unchanged.
!     Under DYNDEP without current or mud, keep the grid geometry (swp_r,
!     swp_kc, spherical factors) and depth-independent sectors and refresh
!     only the depth-dependent refraction and dry-stencil flags in place.
   IF (swp_cache_valid .AND. prop_cache_valid .AND. NSTATC.GT.0 .AND. &
      IMUD.EQ.0 .AND. IT.GT.1 .AND. IT.EQ.swp_cache_last_it + 1 .AND. &
      swp_cache_mxc.EQ.MXC .AND. swp_cache_myc.EQ.MYC .AND. swp_cache_mcgrd.EQ.MCGRD .AND. &
      swp_cache_msc.EQ.MSC .AND. swp_cache_mdc.EQ.MDC .AND. &
      swp_cache_propsc.EQ.PROPSC .AND. swp_cache_kspher.EQ.KSPHER .AND. &
      swp_cache_irefr.EQ.IREFR .AND. swp_cache_igradk.EQ.IGRADK .AND. &
      swp_cache_numobs.EQ.NUMOBS .AND. swp_cache_icur.EQ.ICUR .AND. &
      (swp_cache_ladds .EQV. LADDS) .AND. &
      (swp_cache_dyndep .EQV. DYNDEP) .AND. (swp_cache_use_lcton .EQV. USE_LCTON)) THEN
      IF (.NOT.DYNDEP .AND. LSETUP.EQ.0) THEN
         CUR_SAME = .TRUE.
         IF (ICUR.EQ.1) THEN
            CUR_SAME = ALLOCATED(swp_ux) .AND. ALLOCATED(swp_uy)
            IF (CUR_SAME) THEN
               DO IP = 1, MCGRD
                  IF (UX2(IP).NE.swp_ux(IP) .OR. UY2(IP).NE.swp_uy(IP)) THEN
                     CUR_SAME = .FALSE.
                     EXIT
                  END IF
               END DO
            END IF
         END IF
         IF (CUR_SAME) THEN
            swp_cache_last_it = IT
            RETURN
         ELSE IF (PROPSC.NE.3 .OR. prop_cache_old_valid) THEN
            !$OMP PARALLEL DEFAULT(SHARED) IF(.NOT.LTRACE)
            CALL SWP_CACHE_REFRESH_IN_PARALLEL (KGRPNT, XCGRID, YCGRID, DEP1, DEP2, &
               CROSS, SPCSIG, SPCDIR, UX2, UY2)
            !$OMP END PARALLEL
            IF (ALLOCATED(swp_ux)) THEN
               swp_ux(1:MCGRD) = UX2(1:MCGRD)
               swp_uy(1:MCGRD) = UY2(1:MCGRD)
            END IF
            swp_cache_last_it = IT
            RETURN
         END IF
      ELSE IF (DYNDEP .AND. (PROPSC.NE.3 .OR. prop_cache_old_valid)) THEN
         !$OMP PARALLEL DEFAULT(SHARED) IF(.NOT.LTRACE)
         CALL SWP_CACHE_REFRESH_IN_PARALLEL (KGRPNT, XCGRID, YCGRID, DEP1, DEP2, &
            CROSS, SPCSIG, SPCDIR, UX2, UY2)
         !$OMP END PARALLEL
         swp_cache_last_it = IT
         RETURN
      END IF
   END IF

   CALL swp_cache_reset()

!     Eligibility checks:
!     - prop_cache_valid ensures depth, k and Cg are cached across all four
!       sweeps of each iteration (refreshed after SETUPP when LSETUP > 0).
!     - Exclude ICUR /= 0 combined with LSETUP > 0 (set-up shifts Cg and
!       current-dependent sectors every outer iteration).
!     - IDIFFR=0 excludes diffraction, whose parameter updates every iteration.
!     - When frequency shifting is active (DYNDEP or ICUR=1, with ITFRE /= 0),
!       require implicit frequency shifting (SCHEMEFR=1) without Courant
!       limiter (LCSON=0) so SWOMPU can skip 2D SPROSD and CAX/CAY.
!     - For S&L (PROPSC=3) with changing depth or mud, require
!       prop_cache_old_valid so SANDL can read previous-level CGO directly.
!     - Skip single-iteration stationary steps, and single-iteration DYNDEP
!       steps that cannot reuse the cached geometry across time steps.
   IF (.NOT.prop_cache_valid) RETURN
   IF (IDIFFR.LT.0 .OR. IDIFFR.GT.1 .OR. ICUR.LT.0 .OR. ICUR.GT.1) RETURN
   IF (IDIFFR.EQ.1 .AND. (ICUR.NE.0 .OR. PROPSC.EQ.3)) RETURN
   IF (ICUR.EQ.1 .AND. LSETUP.GT.0) RETURN
   IF (IQCM.NE.0 .OR. IGEN.EQ.4 .OR. NPTST.NE.0 .OR. PROPSC.LT.1 .OR. PROPSC.GT.3) RETURN
   IF (.NOT.FULCIR .OR. ONED .OR. KREPTX.NE.0 .OR. &
      MDC.GT.MERGE(40, 72, PROPSC.EQ.3 .AND. (KSPHER.GT.0 .OR. WAVAGE.GT.0.0))) RETURN
   IF (NSTATC.EQ.0 .AND. ITERMX.LT.2) RETURN
   IF (DYNDEP .AND. ITERMX.LT.2 .AND. (IMUD.NE.0 .OR. MTC.LT.2)) RETURN
   IF (((NSTATC.GT.0 .AND. DYNDEP) .OR. ICUR.EQ.1) .AND. ITFRE.NE.0 .AND. &
      (INT(PNUMS(PNUMS_LCSON)).NE.0 .OR. INT(PNUMS(PNUMS_SCHEMEFR)).NE.1)) RETURN
   IF (PROPSC.EQ.3 .AND. NSTATC.GT.0 .AND. (DYNDEP .OR. IMUD.EQ.1) .AND. &
      .NOT.prop_cache_old_valid) RETURN
   WANT_TRAN_L = .FALSE.
   IF (LADDS) CALL BUDGET_USE(NDISP_L, WANT_GENR_L, WANT_REDS_L, WANT_TRAN_L, WANT_RADS_L)
   IF (LADDS .AND. WANT_TRAN_L .AND. budget_everywhere) RETURN

   WANT_REFR = (IREFR.EQ.0) .OR. &
      (PROPFL.EQ.0 .AND. INT(PNUMS(PNUMS_LCTCON)).EQ.0 .AND. (IGRADK.EQ.0 .OR. IGRADK.EQ.1))
   IF (.NOT.WANT_REFR) RETURN
   NEED_REFR_TABLE = IREFR.NE.0
   NEED_ALL5_CHECK = NEED_REFR_TABLE .OR. (NSTATC.GT.0 .AND. DYNDEP .AND. ITFRE.NE.0) .OR. ICUR.EQ.1
   USE_SINH_CACHE = ALLOCATED(prop_sinh2kd)
   IF (USE_LCTON) THEN
      FRLIM = PI2 * PNUMS(PNUMS_LCTFRQ)
      PP = PNUMS(PNUMS_LCTPP)
      DO IS = 1, MSC
         LCTON_FAC(IS) = MIN(1., (SPCSIG(IS) / FRLIM)**PP)
      END DO
   END IF

   NKC_STOR = MERGE(12, 6, PROPSC.EQ.3)
   ISTAT = 0
   ALLOCATE(swp_r(4, MCGRD, 4), swp_kc(NKC_STOR, MCGRD, 4), swp_win(4, MCGRD, 4), &
      swp_is_refr_max(MCGRD), STAT=ISTAT)
   IF (ISTAT.EQ.0 .AND. KSPHER.GT.0) THEN
      ALLOCATE(swp_cos_lat(MCGRD), swp_tan_lat_r(MCGRD), STAT=ISTAT)
   END IF
   IF (ISTAT.EQ.0 .AND. NEED_REFR_TABLE) THEN
      ALLOCATE(swp_refr(3, MSC, MCGRD), STAT=ISTAT)
   END IF
   IF (ISTAT.EQ.0 .AND. ICUR.EQ.1) THEN
      ALLOCATE(swp_idcmin(MSC, MCGRD, 4), swp_idcmax(MSC, MCGRD, 4), &
         swp_isstop(MCGRD, 4), swp_cur_grad(6, MCGRD), STAT=ISTAT)
      IF (ISTAT.EQ.0 .AND. NSTATC.GT.0 .AND. .NOT.DYNDEP) THEN
         ALLOCATE(swp_ux(MCGRD), swp_uy(MCGRD), STAT=ISTAT)
      END IF
   END IF
   IF (ISTAT.NE.0) THEN
      CALL swp_cache_reset()
      RETURN
   END IF

   swp_win(3, :, :) = 0_INT16
   swp_win(4, :, :) = 0_INT16
   swp_win(4, 1, :) = SWP_FLAG_SKIP
   swp_is_refr_max(:) = 0_INT16
   IF (KSPHER.GT.0) THEN
      swp_cos_lat(1) = 1.
      swp_tan_lat_r(1) = 0.
   END IF
   IF (ICUR.EQ.1) THEN
      swp_isstop(:,:) = 0_INT16
      swp_cur_grad(:, 1) = 0.
      IF (ALLOCATED(swp_ux)) THEN
         swp_ux(1:MCGRD) = UX2(1:MCGRD)
         swp_uy(1:MCGRD) = UY2(1:MCGRD)
      END IF
   END IF

   !$OMP PARALLEL DO DEFAULT(SHARED) SCHEDULE(STATIC) IF(.NOT.LTRACE) &
      !$OMP PRIVATE(IY, IX, IP, SWPDIR, KSX, KSY, IC, ID, IS, PROPSL_L, ST_NM_L, &
      !$OMP ST_IX_L, ST_IY_L, ST_KC_L, LINK_L, IP_XP, IP_XM, IP_YP, IP_YM, &
      !$OMP IS_MAX_L, IDSUM, IDCLOW, IDCHGH, SECTOR_IS, ISSLOW_L, ISSTOP_L, &
      !$OMP IDDLOW_L, IDDTOP_L, IDTOT_L, IDCMIN_L, IDCMAX_L, &
      !$OMP INSIDE, HAS_OBS, IRREGULAR, EXACT_SECT, PREV, CUR, IN_BIN, &
      !$OMP ALL5_WET_D1, ALL5_WET_D2, ALL5_WET, ALL5_MISMATCH, POINT_BUDGET, &
      !$OMP NO_SHEAR_PT, SAME_RNG, FULL_IS_PT, &
      !$OMP FLAGS, DX1, DY1, DX2, DY2, DET, RDX1, RDX2, RDY1, RDY2, &
      !$OMP CG1, CAX1, CAY1, CAXMID, CAYMID, UX_PT, UY_PT, &
      !$OMP CLOC1, CLOC_XP, CLOC_XM, CLOC_YP, CLOC_YM, FAC, KD1, VLSINH, &
      !$OMP DXI_D, DETA_D, DXI_UX, DETA_UX, DXI_UY, DETA_UY)
   DO IY = 1, MYC
      DO IX = 1, MXC
         IP = KGRPNT(IX, IY)
         IF (IP.LE.1) CYCLE

!        Store spherical latitude factors for every active grid index (even
!        dry points) before the DEP2<=DEPMIN skip, because STRSXY, SORDUP
!        and SANDL read st_cos(IC) for any active stencil neighbour with
!        st_kc(IC) > 1.
         IF (KSPHER.GT.0) THEN
            swp_cos_lat(IP) = SPHER_COS(IX, IY)
            swp_tan_lat_r(IP) = SPHER_TANR(IX, IY)
         END IF

         IF (DEP2(IP).LE.DEPMIN) CYCLE

!        Precompute sweep-independent refraction and current gradients along
!        grid xi and eta once per wet point (only the signs -KSX and -KSY
!        change between sweeps). SPROSD's dry-neighbour guard checks DEP1
!        on all five points, while IGRADK=1 also needs DEP2 > DEPMIN on the
!        four neighbours so prop_kwave is defined. On a wetting/drying
!        boundary point where DEP1 > DEPMIN but DEP2 <= DEPMIN on a neighbour
!        (ALL5_MISMATCH), leave SWP_FLAG_FAST_OK clear so SWOMPU runs SPROSD.
         ALL5_WET = .FALSE.
         ALL5_MISMATCH = .FALSE.
         NO_SHEAR_PT = .TRUE.
         IF (NEED_ALL5_CHECK) THEN
            ALL5_WET_D1 = IX.GT.1 .AND. IX.LT.MXC .AND. IY.GT.1 .AND. IY.LT.MYC
            IP_XP = 1
            IP_XM = 1
            IP_YP = 1
            IP_YM = 1
            IF (ALL5_WET_D1) THEN
               IP_XP = KGRPNT(MIN(MXC, IX+1), IY)
               IP_XM = KGRPNT(MAX(1, IX-1), IY)
               IP_YP = KGRPNT(IX, MIN(MYC, IY+1))
               IP_YM = KGRPNT(IX, MAX(1, IY-1))
               ALL5_WET_D1 = IP_XP.GT.1 .AND. IP_XM.GT.1 .AND. IP_YP.GT.1 .AND. IP_YM.GT.1
            END IF
            ALL5_WET_D2 = .FALSE.
            IF (ALL5_WET_D1) THEN
               ALL5_WET_D1 = DEP1(IP).GT.DEPMIN .AND. DEP1(IP_XP).GT.DEPMIN .AND. &
                  DEP1(IP_XM).GT.DEPMIN .AND. DEP1(IP_YP).GT.DEPMIN .AND. &
                  DEP1(IP_YM).GT.DEPMIN
               ALL5_WET_D2 = DEP2(IP_XP).GT.DEPMIN .AND. DEP2(IP_XM).GT.DEPMIN .AND. &
                  DEP2(IP_YP).GT.DEPMIN .AND. DEP2(IP_YM).GT.DEPMIN
            END IF
            ALL5_WET = ALL5_WET_D1 .AND. ALL5_WET_D2
            ALL5_MISMATCH = ALL5_WET_D1 .AND. .NOT.ALL5_WET_D2
         END IF
         IF (ICUR.EQ.1) THEN
            IF (ALL5_WET) THEN
               DXI_D   = DEP2(IP_XP) - DEP2(IP_XM)
               DETA_D  = DEP2(IP_YP) - DEP2(IP_YM)
               DXI_UX  = UX2(IP_XP) - UX2(IP_XM)
               DETA_UX = UX2(IP_YP) - UX2(IP_YM)
               DXI_UY  = UY2(IP_XP) - UY2(IP_XM)
               DETA_UY = UY2(IP_YP) - UY2(IP_YM)
               swp_cur_grad(1, IP) = DXI_D
               swp_cur_grad(2, IP) = DETA_D
               swp_cur_grad(3, IP) = DXI_UX
               swp_cur_grad(4, IP) = DETA_UX
               swp_cur_grad(5, IP) = DXI_UY
               swp_cur_grad(6, IP) = DETA_UY
               NO_SHEAR_PT = ABS(DXI_UX).LE.1.E-6*ABS(UX2(IP)) .AND. &
                  ABS(DETA_UX).LE.1.E-6*ABS(UX2(IP)) .AND. &
                  ABS(DXI_UY).LE.1.E-6*ABS(UY2(IP)) .AND. &
                  ABS(DETA_UY).LE.1.E-6*ABS(UY2(IP))
            ELSE
               swp_cur_grad(:, IP) = 0.
               NO_SHEAR_PT = .TRUE.
            END IF
         END IF
         IF (NEED_REFR_TABLE) THEN
            IF (ALL5_WET) THEN
               IF (IGRADK.EQ.1) THEN
                  DO IS = 1, MSC
                     CLOC1 = SPCSIG(IS) / prop_kwave(IS, IP)
                     CLOC_XP = SPCSIG(IS) / prop_kwave(IS, IP_XP)
                     CLOC_XM = SPCSIG(IS) / prop_kwave(IS, IP_XM)
                     CLOC_YP = SPCSIG(IS) / prop_kwave(IS, IP_YP)
                     CLOC_YM = SPCSIG(IS) / prop_kwave(IS, IP_YM)
                     FAC = prop_cgo(IS, IP) / CLOC1
                     IF (USE_LCTON) FAC = FAC * LCTON_FAC(IS)
                     swp_refr(1, IS, IP) = CLOC_XP - CLOC_XM
                     swp_refr(2, IS, IP) = CLOC_YP - CLOC_YM
                     swp_refr(3, IS, IP) = FAC
                  END DO
               ELSE
                  DXI_D = DEP2(IP_XP) - DEP2(IP_XM)
                  DETA_D = DEP2(IP_YP) - DEP2(IP_YM)
                  DO IS = 1, MSC
                     IF (USE_SINH_CACHE) THEN
                        VLSINH = prop_sinh2kd(IS, IP)
                     ELSE
                        KD1 = MIN(30., prop_kwave(IS, IP) * DEP2(IP))
                        VLSINH = SINH(2. * KD1)
                     END IF
                     FAC = SPCSIG(IS) / VLSINH
                     IF (USE_LCTON) FAC = FAC * LCTON_FAC(IS)
                     swp_refr(1, IS, IP) = DXI_D
                     swp_refr(2, IS, IP) = DETA_D
                     swp_refr(3, IS, IP) = FAC
                  END DO
               END IF
               IF (KSPHER.GT.0 .OR. .NOT.NO_SHEAR_PT) THEN
                  IS_MAX_L = MSC
               ELSE
                  IS_MAX_L = 0
                  DO IS = MSC, 1, -1
                     IF (swp_refr(3, IS, IP).NE.0. .AND. &
                        (swp_refr(1, IS, IP).NE.0. .OR. swp_refr(2, IS, IP).NE.0.)) THEN
                        IS_MAX_L = IS
                        EXIT
                     END IF
                  END DO
               END IF
               swp_is_refr_max(IP) = INT(IS_MAX_L, INT16)
            ELSE
               swp_refr(:, :, IP) = 0.
               swp_is_refr_max(IP) = MERGE(INT(MSC, INT16), 0_INT16, KSPHER.GT.0)
            END IF
         END IF

         POINT_BUDGET = WANT_TRAN_L .AND. BUDGET_AT(IP)
         CG1 = prop_cgo(1, IP)
         UX_PT = 0.
         UY_PT = 0.
         IF (ICUR.EQ.1) THEN
            UX_PT = UX2(IP)
            UY_PT = UY2(IP)
         END IF

         DO SWPDIR = 1, 4
            IF (SWPDIR.EQ.1) THEN
               KSX = -1
               KSY = -1
            ELSE IF (SWPDIR.EQ.2) THEN
               KSX = 1
               KSY = -1
            ELSE IF (SWPDIR.EQ.3) THEN
               KSX = 1
               KSY = 1
            ELSE
               KSX = -1
               KSY = 1
            END IF

            ST_IX_L(1) = IX
            ST_IY_L(1) = IY
            ST_KC_L(1) = IP
            ST_IX_L(2) = IX + KSX
            ST_IY_L(2) = IY
            ST_IX_L(3) = IX
            ST_IY_L(3) = IY + KSY
            ST_IX_L(4) = IX
            ST_IY_L(4) = IY - KSY
            ST_IX_L(5) = IX - KSX
            ST_IY_L(5) = IY
            PROPSL_L = PROPSC
            IF (PROPSC.EQ.1) THEN
               ST_NM_L = 5
            ELSE
               ST_NM_L = 7
               ST_IX_L(6) = IX + 2*KSX
               ST_IY_L(6) = IY
               ST_IX_L(7) = IX
               ST_IY_L(7) = IY + 2*KSY
            END IF
            IF (PROPSC.EQ.3) THEN
               ST_NM_L = 13
               ST_IX_L(8)  = IX + 3*KSX
               ST_IY_L(8)  = IY
               ST_IX_L(9)  = IX
               ST_IY_L(9)  = IY + 3*KSY
               ST_IX_L(10) = IX + KSX
               ST_IY_L(10) = IY + KSY
               ST_IX_L(11) = IX + KSX
               ST_IY_L(11) = IY - KSY
               ST_IX_L(12) = IX - KSX
               ST_IY_L(12) = IY - KSY
               ST_IX_L(13) = IX - KSX
               ST_IY_L(13) = IY + KSY
            END IF
            ST_KC_L(6:13) = 1

            DO IC = 2, ST_NM_L
               INSIDE = ST_IX_L(IC).GE.1 .AND. ST_IX_L(IC).LE.MXC .AND. &
                  ST_IY_L(IC).GE.1 .AND. ST_IY_L(IC).LE.MYC
               IF (INSIDE) THEN
                  ST_KC_L(IC) = KGRPNT(ST_IX_L(IC), ST_IY_L(IC))
               ELSE
                  ST_KC_L(IC) = 1
                  IF (IC.LE.3) THEN
                     PROPSL_L = 0
                  ELSE IF (PROPSC.GT.1) THEN
                     PROPSL_L = 1
                  END IF
               END IF
               IF (PROPSC.GT.1) THEN
                  IF (DEP2(ST_KC_L(IC)).LE.DEPMIN) PROPSL_L = 1
                  IF (NSTATC.GT.0) THEN
                     IF (DEP1(ST_KC_L(IC)).LE.DEPMIN) PROPSL_L = 1
                  END IF
               END IF
            END DO

            IF (ST_KC_L(2).LE.1 .OR. ST_KC_L(3).LE.1) THEN
               swp_win(4, IP, SWPDIR) = SWP_FLAG_SKIP
               CYCLE
            END IF

!           Obstacle fallback (PROPSL 2/3 -> 1) and direct obstacle crossings
!           (HAS_OBS) are tracked separately: a point downstream of an
!           obstacle falls back to BSBT without crossing an obstacle link
!           itself and can still take the fast path, while a point with
!           HAS_OBS=.TRUE. leaves SWP_FLAG_FAST_OK clear so SWOMPU runs
!           SWTRCF and fills ANYBIN/OBREDF/REFLSO on the standard path.
            IF (NUMOBS.NE.0 .AND. PROPSL_L.EQ.3) THEN
               IF (SWPDIR.EQ.1) THEN
                  LINK_L(1)  = CROSS(1, ST_KC_L(1))
                  LINK_L(2)  = CROSS(2, ST_KC_L(1))
                  LINK_L(3)  = CROSS(1, ST_KC_L(2))
                  LINK_L(4)  = CROSS(2, ST_KC_L(2))
                  LINK_L(5)  = CROSS(1, ST_KC_L(3))
                  LINK_L(6)  = CROSS(2, ST_KC_L(3))
                  LINK_L(7)  = CROSS(2, ST_KC_L(4))
                  LINK_L(8)  = CROSS(1, ST_KC_L(5))
                  LINK_L(9)  = CROSS(1, ST_KC_L(6))
                  LINK_L(10) = CROSS(2, ST_KC_L(7))
               ELSE IF (SWPDIR.EQ.2) THEN
                  LINK_L(1)  = CROSS(1, ST_KC_L(2))
                  LINK_L(2)  = CROSS(2, ST_KC_L(1))
                  LINK_L(3)  = CROSS(1, ST_KC_L(6))
                  LINK_L(4)  = CROSS(2, ST_KC_L(2))
                  LINK_L(5)  = CROSS(1, ST_KC_L(10))
                  LINK_L(6)  = CROSS(2, ST_KC_L(3))
                  LINK_L(7)  = CROSS(2, ST_KC_L(4))
                  LINK_L(8)  = CROSS(1, ST_KC_L(1))
                  LINK_L(9)  = CROSS(1, ST_KC_L(8))
                  LINK_L(10) = CROSS(2, ST_KC_L(7))
               ELSE IF (SWPDIR.EQ.3) THEN
                  LINK_L(1)  = CROSS(1, ST_KC_L(2))
                  LINK_L(2)  = CROSS(2, ST_KC_L(3))
                  LINK_L(3)  = CROSS(1, ST_KC_L(6))
                  LINK_L(4)  = CROSS(2, ST_KC_L(10))
                  LINK_L(5)  = CROSS(1, ST_KC_L(10))
                  LINK_L(6)  = CROSS(2, ST_KC_L(7))
                  LINK_L(7)  = CROSS(2, ST_KC_L(1))
                  LINK_L(8)  = CROSS(1, ST_KC_L(1))
                  LINK_L(9)  = CROSS(1, ST_KC_L(8))
                  LINK_L(10) = CROSS(2, ST_KC_L(9))
               ELSE
                  LINK_L(1)  = CROSS(1, ST_KC_L(1))
                  LINK_L(2)  = CROSS(2, ST_KC_L(3))
                  LINK_L(3)  = CROSS(1, ST_KC_L(2))
                  LINK_L(4)  = CROSS(2, ST_KC_L(10))
                  LINK_L(5)  = CROSS(1, ST_KC_L(3))
                  LINK_L(6)  = CROSS(2, ST_KC_L(7))
                  LINK_L(7)  = CROSS(2, ST_KC_L(1))
                  LINK_L(8)  = CROSS(1, ST_KC_L(5))
                  LINK_L(9)  = CROSS(1, ST_KC_L(6))
                  LINK_L(10) = CROSS(2, ST_KC_L(9))
               END IF
               IF (ANY(LINK_L(1:10).GT.0)) PROPSL_L = 1
            ELSE IF (NUMOBS.NE.0 .AND. PROPSL_L.EQ.2) THEN
               IF (SWPDIR.EQ.1) THEN
                  LINK_L(1) = CROSS(1, ST_KC_L(1))
                  LINK_L(2) = CROSS(2, ST_KC_L(1))
                  LINK_L(3) = CROSS(1, ST_KC_L(2))
                  LINK_L(4) = CROSS(2, ST_KC_L(3))
               ELSE IF (SWPDIR.EQ.2) THEN
                  LINK_L(1) = CROSS(1, ST_KC_L(2))
                  LINK_L(2) = CROSS(2, ST_KC_L(1))
                  LINK_L(3) = CROSS(1, ST_KC_L(6))
                  LINK_L(4) = CROSS(2, ST_KC_L(3))
               ELSE IF (SWPDIR.EQ.3) THEN
                  LINK_L(1) = CROSS(1, ST_KC_L(2))
                  LINK_L(2) = CROSS(2, ST_KC_L(3))
                  LINK_L(3) = CROSS(1, ST_KC_L(6))
                  LINK_L(4) = CROSS(2, ST_KC_L(7))
               ELSE
                  LINK_L(1) = CROSS(1, ST_KC_L(1))
                  LINK_L(2) = CROSS(2, ST_KC_L(3))
                  LINK_L(3) = CROSS(1, ST_KC_L(2))
                  LINK_L(4) = CROSS(2, ST_KC_L(7))
               END IF
               IF (ANY(LINK_L(1:4).GT.0)) PROPSL_L = 1
            END IF

            HAS_OBS = .FALSE.
            IF (NUMOBS.NE.0) THEN
               IF (SWPDIR.EQ.1) THEN
                  HAS_OBS = CROSS(1, ST_KC_L(1)).NE.0 .OR. CROSS(2, ST_KC_L(1)).NE.0
               ELSE IF (SWPDIR.EQ.2) THEN
                  HAS_OBS = CROSS(1, ST_KC_L(2)).NE.0 .OR. CROSS(2, ST_KC_L(1)).NE.0
               ELSE IF (SWPDIR.EQ.3) THEN
                  HAS_OBS = CROSS(1, ST_KC_L(2)).NE.0 .OR. CROSS(2, ST_KC_L(3)).NE.0
               ELSE
                  HAS_OBS = CROSS(1, ST_KC_L(1)).NE.0 .OR. CROSS(2, ST_KC_L(3)).NE.0
               END IF
            END IF

!           Geometric contravariant derivatives (identical to SWGEOM).
            DX1 = XCGRID(IX, IY) - XCGRID(ST_IX_L(2), ST_IY_L(2))
            DY1 = YCGRID(IX, IY) - YCGRID(ST_IX_L(2), ST_IY_L(2))
            DX2 = XCGRID(IX, IY) - XCGRID(ST_IX_L(3), ST_IY_L(3))
            DY2 = YCGRID(IX, IY) - YCGRID(ST_IX_L(3), ST_IY_L(3))
            DET = DY2*DX1 - DY1*DX2
            RDX1 =  DY2 / DET
            RDY1 = -DX2 / DET
            RDX2 = -DY1 / DET
            RDY2 =  DX1 / DET
            IF (KSPHER.GT.0) THEN
               RDY1 = RDY1 / LENDEG
               RDY2 = RDY2 / LENDEG
               RDX1 = RDX1 / (swp_cos_lat(IP) * LENDEG)
               RDX2 = RDX2 / (swp_cos_lat(IP) * LENDEG)
            END IF

!           Direction sector selection (identical to SPROXY + SWPSEL).
            IF (ICUR.EQ.0) THEN
               IDSUM = 0
               DO ID = 1, MDC
                  CAX1 = CG1 * SPCDIR(ID, 2)
                  CAY1 = CG1 * SPCDIR(ID, 3)
                  CAXMID = CAX1 * RDX1 + CAY1 * RDY1
                  CAYMID = CAX1 * RDX2 + CAY1 * RDY2
                  IN_BIN(ID) = (CAXMID.GE.0. .AND. CAYMID.GE.0.)
                  IF (IN_BIN(ID)) IDSUM = IDSUM + 1
               END DO

               SECTOR_IS = 0
               IDCLOW = 0
               IDCHGH = 0
               PREV = IN_BIN(MDC)
               DO ID = 1, MDC
                  CUR = IN_BIN(ID)
                  IF (CUR .NEQV. PREV) THEN
                     SECTOR_IS = SECTOR_IS + 1
                     IF (CUR) THEN
                        IDCLOW = ID
                     ELSE IF (ID.EQ.1) THEN
                        IDCHGH = MDC
                     ELSE
                        IDCHGH = ID - 1
                     END IF
                     PREV = CUR
                  END IF
               END DO

               IRREGULAR = SECTOR_IS.EQ.1 .OR. SECTOR_IS.EQ.3 .OR. &
                  (IDSUM.EQ.MDC .AND. SECTOR_IS.NE.0) .OR. (IDSUM.EQ.0 .AND. SECTOR_IS.NE.0)
               EXACT_SECT = .TRUE.
               IF (IDSUM.EQ.MDC) THEN
                  IDCLOW = 1
                  IDCHGH = MDC
                  SECTOR_IS = 1
               ELSE IF (IDSUM.EQ.0) THEN
                  IDCLOW = 9
                  IDCHGH = -9
                  SECTOR_IS = 0
                  EXACT_SECT = .FALSE.
               ELSE
                  IF (IDCLOW.GT.IDCHGH) IDCLOW = IDCLOW - MDC
                  IF (SECTOR_IS.NE.2) EXACT_SECT = .FALSE.
               END IF

               swp_r(1, IP, SWPDIR) = RDX1
               swp_r(2, IP, SWPDIR) = RDX2
               swp_r(3, IP, SWPDIR) = RDY1
               swp_r(4, IP, SWPDIR) = RDY2
               swp_kc(1:NKC_STOR, IP, SWPDIR) = ST_KC_L(2:NKC_STOR+1)
               swp_win(1, IP, SWPDIR) = INT(IDCLOW, INT16)
               swp_win(2, IP, SWPDIR) = INT(IDCHGH, INT16)
               swp_win(3, IP, SWPDIR) = INT(PROPSL_L, INT16)
               FLAGS = 0_INT16
               IF (IDSUM.EQ.0 .AND. .NOT.IRREGULAR .AND. .NOT.HAS_OBS) THEN
                  FLAGS = IOR(SWP_FLAG_SKIP, SWP_FLAG_GEOM_OK)
               ELSE IF (IDSUM.GT.0 .AND. .NOT.IRREGULAR .AND. EXACT_SECT .AND. &
                  .NOT.HAS_OBS .AND. .NOT.POINT_BUDGET) THEN
                  FLAGS = SWP_FLAG_GEOM_OK
                  IF (.NOT.ALL5_MISMATCH) THEN
                     FLAGS = IOR(FLAGS, SWP_FLAG_FAST_OK)
                     IF (ALL5_WET) FLAGS = IOR(FLAGS, SWP_FLAG_ALL5_WET)
                  END IF
               END IF
               swp_win(4, IP, SWPDIR) = FLAGS
            ELSE
               ISSLOW_L = 9999
               ISSTOP_L = -9999
               IDDLOW_L = 9999
               IDDTOP_L = -9999
               EXACT_SECT = .TRUE.
               IRREGULAR = .FALSE.
               FULL_IS_PT = .TRUE.
               DO IS = 1, MSC
                  CG1 = prop_cgo(IS, IP)
                  IDSUM = 0
                  !$OMP SIMD PRIVATE(CAX1, CAY1, CAXMID, CAYMID) REDUCTION(+:IDSUM)
                  DO ID = 1, MDC
                     CAX1 = CG1 * SPCDIR(ID, 2) + UX_PT
                     CAY1 = CG1 * SPCDIR(ID, 3) + UY_PT
                     CAXMID = CAX1 * RDX1 + CAY1 * RDY1
                     CAYMID = CAX1 * RDX2 + CAY1 * RDY2
                     IN_BIN(ID) = (CAXMID.GE.0. .AND. CAYMID.GE.0.)
                     IF (IN_BIN(ID)) IDSUM = IDSUM + 1
                  END DO
                  IF (IDSUM.EQ.0) THEN
                     IDCMIN_L(IS) = 9
                     IDCMAX_L(IS) = -9
                     FULL_IS_PT = .FALSE.
                     CYCLE
                  END IF
                  ISSLOW_L = MIN(IS, ISSLOW_L)
                  ISSTOP_L = MAX(IS, ISSTOP_L)
                  IF (IDSUM.EQ.MDC) THEN
                     IDCMIN_L(IS) = 1
                     IDCMAX_L(IS) = MDC
                     IDDLOW_L = MIN(IDDLOW_L, 1)
                     IDDTOP_L = MAX(IDDTOP_L, MDC)
                     CYCLE
                  END IF
                  SECTOR_IS = 0
                  IDCLOW = 0
                  IDCHGH = 0
                  PREV = IN_BIN(MDC)
                  DO ID = 1, MDC
                     CUR = IN_BIN(ID)
                     IF (CUR .NEQV. PREV) THEN
                        SECTOR_IS = SECTOR_IS + 1
                        IF (CUR) THEN
                           IDCLOW = ID
                        ELSE IF (ID.EQ.1) THEN
                           IDCHGH = MDC
                        ELSE
                           IDCHGH = ID - 1
                        END IF
                        PREV = CUR
                     END IF
                  END DO
                  IF (SECTOR_IS.NE.2) THEN
                     EXACT_SECT = .FALSE.
                     IRREGULAR = .TRUE.
                     EXIT
                  END IF
                  IF (IDCLOW.GT.IDCHGH) IDCLOW = IDCLOW - MDC
                  IDCMIN_L(IS) = IDCLOW
                  IDCMAX_L(IS) = IDCHGH
                  IDDLOW_L = MIN(IDDLOW_L, IDCLOW)
                  IDDTOP_L = MAX(IDDTOP_L, IDCHGH)
               END DO

               IDTOT_L = 0
               IF (EXACT_SECT .AND. IDDLOW_L.NE.9999) THEN
                  IDTOT_L = IDDTOP_L - IDDLOW_L + 1
                  IF (IDTOT_L.LT.3) THEN
                     IDDTOP_L = IDDTOP_L + 1
                     IF (IDTOT_L.EQ.1) IDDLOW_L = IDDLOW_L - 1
                     IDTOT_L = 3
                  END IF
                  IF (IDTOT_L.GT.MDC) THEN
                     IDDLOW_L = 1
                     IDDTOP_L = MDC
                     IDTOT_L = MDC
                  END IF
                  ISSTOP_L = MAX(MIN(4, MSC), ISSTOP_L)
               ELSE
                  EXACT_SECT = .FALSE.
               END IF

               SAME_RNG = .FALSE.
               IF (EXACT_SECT .AND. FULL_IS_PT .AND. ISSTOP_L.EQ.MSC .AND. IDTOT_L.GT.0) THEN
                  SAME_RNG = .TRUE.
                  DO IS = 2, MSC
                     IF (IDCMIN_L(IS).NE.IDCMIN_L(1) .OR. IDCMAX_L(IS).NE.IDCMAX_L(1)) THEN
                        SAME_RNG = .FALSE.
                        EXIT
                     END IF
                  END DO
               END IF

               swp_r(1, IP, SWPDIR) = RDX1
               swp_r(2, IP, SWPDIR) = RDX2
               swp_r(3, IP, SWPDIR) = RDY1
               swp_r(4, IP, SWPDIR) = RDY2
               swp_kc(1:NKC_STOR, IP, SWPDIR) = ST_KC_L(2:NKC_STOR+1)
               swp_win(1, IP, SWPDIR) = INT(IDDLOW_L, INT16)
               swp_win(2, IP, SWPDIR) = INT(IDDTOP_L, INT16)
               swp_win(3, IP, SWPDIR) = INT(PROPSL_L, INT16)
               swp_isstop(IP, SWPDIR) = INT(MAX(0, ISSTOP_L), INT16)
               FLAGS = 0_INT16
               IF (IDTOT_L.EQ.0 .AND. .NOT.IRREGULAR .AND. .NOT.HAS_OBS) THEN
                  FLAGS = IOR(SWP_FLAG_SKIP, SWP_FLAG_GEOM_OK)
               ELSE IF (IDTOT_L.GT.0 .AND. ISSLOW_L.EQ.1 .AND. FULL_IS_PT .AND. &
                  .NOT.IRREGULAR .AND. EXACT_SECT .AND. &
                  .NOT.HAS_OBS .AND. .NOT.POINT_BUDGET) THEN
                  swp_idcmin(1:MSC, IP, SWPDIR) = INT(IDCMIN_L(1:MSC), INT16)
                  swp_idcmax(1:MSC, IP, SWPDIR) = INT(IDCMAX_L(1:MSC), INT16)
                  FLAGS = SWP_FLAG_GEOM_OK
                  IF (.NOT.ALL5_MISMATCH) THEN
                     FLAGS = IOR(FLAGS, SWP_FLAG_FAST_OK)
                     IF (ALL5_WET) FLAGS = IOR(FLAGS, SWP_FLAG_ALL5_WET)
                     IF (SAME_RNG) FLAGS = IOR(FLAGS, SWP_FLAG_SAME_RANGE)
                     IF (NO_SHEAR_PT) FLAGS = IOR(FLAGS, SWP_FLAG_NO_SHEAR)
                     FLAGS = IOR(FLAGS, SWP_FLAG_FULL_IS)
                  END IF
               ELSE IF (.NOT.HAS_OBS .AND. .NOT.POINT_BUDGET) THEN
                  FLAGS = SWP_FLAG_GEOM_OK
               END IF
               swp_win(4, IP, SWPDIR) = FLAGS
            END IF
         END DO
      END DO
   END DO
   !$OMP END PARALLEL DO

   swp_cache_valid = .TRUE.
   swp_refr_valid = WANT_REFR
   swp_cache_last_it = IT
   swp_cache_mxc = MXC
   swp_cache_myc = MYC
   swp_cache_mcgrd = MCGRD
   swp_cache_msc = MSC
   swp_cache_mdc = MDC
   swp_cache_propsc = PROPSC
   swp_cache_kspher = KSPHER
   swp_cache_irefr = IREFR
   swp_cache_igradk = IGRADK
   swp_cache_numobs = NUMOBS
   swp_cache_icur = ICUR
   swp_cache_ladds = LADDS
   swp_cache_dyndep = DYNDEP
   swp_cache_use_lcton = USE_LCTON

end subroutine SWP_CACHE_PREPARE

!*******************************************************************

SUBROUTINE SWP_CACHE_REFRESH_IN_PARALLEL ( KGRPNT, XCGRID, YCGRID, DEP1, DEP2, &
   CROSS, SPCSIG, SPCDIR, UX2, UY2 )

!*******************************************************************
!
!     Refresh depth- and current-dependent entries of the sweep cache
!     (swp_refr, swp_is_refr_max, swp_cur_grad, current-dependent sectors,
!     dry-stencil PROPSL fallbacks, and FAST_OK/ALL5_WET flags) inside an
!     active OpenMP parallel region after SETUPP updates DEP2 or on a new
!     nonstationary time step. Grid geometry (swp_r, swp_cos_lat,
!     swp_tan_lat_r) and zero-current sectors (swp_win(1:2)) are reused
!     for previously wet points and populated on demand for newly
!     inundated points.

   USE, INTRINSIC :: ISO_FORTRAN_ENV, ONLY: INT16, INT32
   USE m_propcache, ONLY: prop_cache_valid, prop_kwave, prop_cgo, prop_sinh2kd, &
      swp_cache_valid, swp_r, swp_kc, swp_win, swp_cos_lat, swp_refr, &
      swp_idcmin, swp_idcmax, swp_isstop, swp_cur_grad, &
      swp_is_refr_max, swp_cache_dyndep, SWP_FLAG_FAST_OK, SWP_FLAG_SKIP, &
      SWP_FLAG_ALL5_WET, SWP_FLAG_GEOM_OK, SWP_FLAG_SAME_RANGE, &
      SWP_FLAG_NO_SHEAR, SWP_FLAG_FULL_IS
   USE swan_budget_points, ONLY: BUDGET_AT
   USE swan_numerics, ONLY: NSTATC, NUMOBS, LADDS, PNUMS, PNUMS_GRADK, PNUMS_LCTON, PNUMS_LCTFRQ, PNUMS_LCTPP
   USE swan_propagation_scheme, ONLY: PROPSC
   USE swan_physics_selection, ONLY: IREFR, ITFRE, ICUR
   USE swan_physical_settings, ONLY: DEPMIN
   USE swan_computational_grid, ONLY: MXC, MYC, MCGRD
   USE swan_spectral_grid, ONLY: MSC, MDC
   USE swan_spherical_geometry, ONLY: KSPHER, LENDEG
   USE swan_math_constants, ONLY: PI2

   IMPLICIT NONE(TYPE, EXTERNAL)

   INTEGER, INTENT(IN) :: KGRPNT(MXC,MYC), CROSS(2,MCGRD)
   REAL, INTENT(IN) :: XCGRID(MXC,MYC), YCGRID(MXC,MYC)
   REAL, INTENT(IN) :: DEP1(MCGRD), DEP2(MCGRD), SPCSIG(MSC), SPCDIR(MDC,6)
   REAL, INTENT(IN), OPTIONAL :: UX2(MCGRD), UY2(MCGRD)

   LOGICAL :: NEED_REFR_TABLE, NEED_ALL5_CHECK, USE_SINH_CACHE, USE_LCTON, HAS_CUR
   LOGICAL :: WANT_GENR_L, WANT_REDS_L, WANT_TRAN_L, WANT_RADS_L
   INTEGER :: NDISP_L
   INTEGER :: IGRADK, IX, IY, IP, SWPDIR, KSX, KSY, IC, ID, IS, NKC_STOR
   INTEGER :: PROPSL_L, ST_NM_L, ST_IX_L(13), ST_IY_L(13), ST_KC_L(13), LINK_L(10)
   INTEGER :: IP_XP, IP_XM, IP_YP, IP_YM, IS_MAX_L
   INTEGER :: IDSUM, IDCLOW, IDCHGH, SECTOR_IS
   INTEGER :: ISSLOW_L, ISSTOP_L, IDDLOW_L, IDDTOP_L, IDTOT_L
   INTEGER :: IDCMIN_L(MSC), IDCMAX_L(MSC)
   LOGICAL :: INSIDE, HAS_OBS, IRREGULAR, EXACT_SECT, PREV, CUR, IN_BIN(256)
   LOGICAL :: ALL5_WET_D1, ALL5_WET_D2, ALL5_WET, ALL5_MISMATCH, POINT_BUDGET, NEED_GEOM
   LOGICAL :: NO_SHEAR_PT, SAME_RNG, FULL_IS_PT
   INTEGER(INT16) :: FLAGS, OLD_FLAGS
   REAL :: DX1, DY1, DX2, DY2, DET, RDX1, RDX2, RDY1, RDY2
   REAL :: CG1, CAX1, CAY1, CAXMID, CAYMID, UX_PT, UY_PT
   REAL :: CLOC1, CLOC_XP, CLOC_XM, CLOC_YP, CLOC_YM, FAC, KD1, VLSINH
   REAL :: DXI_D, DETA_D, DXI_UX, DETA_UX, DXI_UY, DETA_UY, FRLIM, PP
   REAL :: LCTON_FAC(MSC), SINH_60

   IF (.NOT.swp_cache_valid .OR. .NOT.prop_cache_valid) RETURN

   HAS_CUR = ICUR.EQ.1 .AND. PRESENT(UX2) .AND. PRESENT(UY2) .AND. &
      ALLOCATED(swp_idcmin) .AND. ALLOCATED(swp_cur_grad)
   WANT_TRAN_L = .FALSE.
   IF (LADDS) CALL BUDGET_USE(NDISP_L, WANT_GENR_L, WANT_REDS_L, WANT_TRAN_L, WANT_RADS_L)
   SINH_60 = SINH(60.)
   IGRADK = INT(PNUMS(PNUMS_GRADK))
   NEED_REFR_TABLE = IREFR.NE.0 .AND. ALLOCATED(swp_refr)
   NEED_ALL5_CHECK = NEED_REFR_TABLE .OR. (NSTATC.GT.0 .AND. swp_cache_dyndep .AND. ITFRE.NE.0) .OR. HAS_CUR
   USE_SINH_CACHE = ALLOCATED(prop_sinh2kd)
   USE_LCTON = INT(PNUMS(PNUMS_LCTON)).EQ.1
   IF (USE_LCTON) THEN
      FRLIM = PI2 * PNUMS(PNUMS_LCTFRQ)
      PP = PNUMS(PNUMS_LCTPP)
      DO IS = 1, MSC
         LCTON_FAC(IS) = MIN(1., (SPCSIG(IS) / FRLIM)**PP)
      END DO
   END IF
   NKC_STOR = SIZE(swp_kc, 1)

   !$OMP DO SCHEDULE(STATIC, 1)
   DO IY = 1, MYC
      DO IX = 1, MXC
         IP = KGRPNT(IX, IY)
         IF (IP.LE.1) CYCLE

         IF (DEP2(IP).LE.DEPMIN) THEN
            swp_is_refr_max(IP) = 0_INT16
            IF (HAS_CUR) swp_cur_grad(:, IP) = 0.
            DO SWPDIR = 1, 4
               OLD_FLAGS = swp_win(4, IP, SWPDIR)
               swp_win(4, IP, SWPDIR) = IAND(OLD_FLAGS, IOR(SWP_FLAG_SKIP, SWP_FLAG_GEOM_OK))
            END DO
            CYCLE
         END IF

         ALL5_WET = .FALSE.
         ALL5_MISMATCH = .FALSE.
         NO_SHEAR_PT = .TRUE.
         IF (NEED_ALL5_CHECK) THEN
            ALL5_WET_D1 = IX.GT.1 .AND. IX.LT.MXC .AND. IY.GT.1 .AND. IY.LT.MYC
            IP_XP = 1
            IP_XM = 1
            IP_YP = 1
            IP_YM = 1
            IF (ALL5_WET_D1) THEN
               IP_XP = KGRPNT(MIN(MXC, IX+1), IY)
               IP_XM = KGRPNT(MAX(1, IX-1), IY)
               IP_YP = KGRPNT(IX, MIN(MYC, IY+1))
               IP_YM = KGRPNT(IX, MAX(1, IY-1))
               ALL5_WET_D1 = IP_XP.GT.1 .AND. IP_XM.GT.1 .AND. IP_YP.GT.1 .AND. IP_YM.GT.1
            END IF
            ALL5_WET_D2 = .FALSE.
            IF (ALL5_WET_D1) THEN
               ALL5_WET_D1 = DEP1(IP).GT.DEPMIN .AND. DEP1(IP_XP).GT.DEPMIN .AND. &
                  DEP1(IP_XM).GT.DEPMIN .AND. DEP1(IP_YP).GT.DEPMIN .AND. &
                  DEP1(IP_YM).GT.DEPMIN
               ALL5_WET_D2 = DEP2(IP_XP).GT.DEPMIN .AND. DEP2(IP_XM).GT.DEPMIN .AND. &
                  DEP2(IP_YP).GT.DEPMIN .AND. DEP2(IP_YM).GT.DEPMIN
            END IF
            ALL5_WET = ALL5_WET_D1 .AND. ALL5_WET_D2
            ALL5_MISMATCH = ALL5_WET_D1 .AND. .NOT.ALL5_WET_D2
         END IF
         IF (HAS_CUR) THEN
            IF (ALL5_WET) THEN
               DXI_D   = DEP2(IP_XP) - DEP2(IP_XM)
               DETA_D  = DEP2(IP_YP) - DEP2(IP_YM)
               DXI_UX  = UX2(IP_XP) - UX2(IP_XM)
               DETA_UX = UX2(IP_YP) - UX2(IP_YM)
               DXI_UY  = UY2(IP_XP) - UY2(IP_XM)
               DETA_UY = UY2(IP_YP) - UY2(IP_YM)
               swp_cur_grad(1, IP) = DXI_D
               swp_cur_grad(2, IP) = DETA_D
               swp_cur_grad(3, IP) = DXI_UX
               swp_cur_grad(4, IP) = DETA_UX
               swp_cur_grad(5, IP) = DXI_UY
               swp_cur_grad(6, IP) = DETA_UY
               NO_SHEAR_PT = ABS(DXI_UX).LE.1.E-6*ABS(UX2(IP)) .AND. &
                  ABS(DETA_UX).LE.1.E-6*ABS(UX2(IP)) .AND. &
                  ABS(DXI_UY).LE.1.E-6*ABS(UY2(IP)) .AND. &
                  ABS(DETA_UY).LE.1.E-6*ABS(UY2(IP))
            ELSE
               swp_cur_grad(:, IP) = 0.
               NO_SHEAR_PT = .TRUE.
            END IF
         END IF
         IF (NEED_REFR_TABLE) THEN
            IF (ALL5_WET) THEN
               IF (IGRADK.EQ.1) THEN
                  DO IS = 1, MSC
                     CLOC1 = SPCSIG(IS) / prop_kwave(IS, IP)
                     CLOC_XP = SPCSIG(IS) / prop_kwave(IS, IP_XP)
                     CLOC_XM = SPCSIG(IS) / prop_kwave(IS, IP_XM)
                     CLOC_YP = SPCSIG(IS) / prop_kwave(IS, IP_YP)
                     CLOC_YM = SPCSIG(IS) / prop_kwave(IS, IP_YM)
                     FAC = prop_cgo(IS, IP) / CLOC1
                     IF (USE_LCTON) FAC = FAC * LCTON_FAC(IS)
                     swp_refr(1, IS, IP) = CLOC_XP - CLOC_XM
                     swp_refr(2, IS, IP) = CLOC_YP - CLOC_YM
                     swp_refr(3, IS, IP) = FAC
                  END DO
               ELSE
                  DXI_D = DEP2(IP_XP) - DEP2(IP_XM)
                  DETA_D = DEP2(IP_YP) - DEP2(IP_YM)
                  DO IS = 1, MSC
                     IF (USE_SINH_CACHE) THEN
                        VLSINH = prop_sinh2kd(IS, IP)
                     ELSE
                        KD1 = prop_kwave(IS, IP) * DEP2(IP)
                        IF (KD1.GE.30.) THEN
                           VLSINH = SINH_60
                        ELSE
                           VLSINH = SINH(2. * KD1)
                        END IF
                     END IF
                     FAC = SPCSIG(IS) / VLSINH
                     IF (USE_LCTON) FAC = FAC * LCTON_FAC(IS)
                     swp_refr(1, IS, IP) = DXI_D
                     swp_refr(2, IS, IP) = DETA_D
                     swp_refr(3, IS, IP) = FAC
                  END DO
               END IF
               IF (KSPHER.GT.0 .OR. .NOT.NO_SHEAR_PT) THEN
                  IS_MAX_L = MSC
               ELSE
                  IS_MAX_L = 0
                  DO IS = MSC, 1, -1
                     IF (swp_refr(3, IS, IP).NE.0. .AND. &
                        (swp_refr(1, IS, IP).NE.0. .OR. swp_refr(2, IS, IP).NE.0.)) THEN
                        IS_MAX_L = IS
                        EXIT
                     END IF
                  END DO
               END IF
               swp_is_refr_max(IP) = INT(IS_MAX_L, INT16)
            ELSE
               swp_refr(:, :, IP) = 0.
               swp_is_refr_max(IP) = MERGE(INT(MSC, INT16), 0_INT16, KSPHER.GT.0)
            END IF
         END IF

         NEED_GEOM = swp_win(3, IP, 1).EQ.0_INT16 .AND. &
            IAND(swp_win(4, IP, 1), SWP_FLAG_SKIP).EQ.0_INT16 .AND. &
            swp_win(3, IP, 2).EQ.0_INT16 .AND. &
            swp_win(3, IP, 3).EQ.0_INT16 .AND. &
            swp_win(3, IP, 4).EQ.0_INT16

         POINT_BUDGET = WANT_TRAN_L .AND. BUDGET_AT(IP)
         IF (NEED_GEOM) THEN
            CG1 = prop_cgo(1, IP)
            DO SWPDIR = 1, 4
               IF (SWPDIR.EQ.1) THEN
                  KSX = -1; KSY = -1
               ELSE IF (SWPDIR.EQ.2) THEN
                  KSX = 1; KSY = -1
               ELSE IF (SWPDIR.EQ.3) THEN
                  KSX = 1; KSY = 1
               ELSE
                  KSX = -1; KSY = 1
               END IF
               ST_IX_L(1) = IX;       ST_IY_L(1) = IY;       ST_KC_L(1) = IP
               ST_IX_L(2) = IX + KSX; ST_IY_L(2) = IY
               ST_IX_L(3) = IX;       ST_IY_L(3) = IY + KSY
               ST_IX_L(4) = IX;       ST_IY_L(4) = IY - KSY
               ST_IX_L(5) = IX - KSX; ST_IY_L(5) = IY
               PROPSL_L = PROPSC
               IF (PROPSC.EQ.1) THEN
                  ST_NM_L = 5
               ELSE
                  ST_NM_L = 7
                  ST_IX_L(6) = IX + 2*KSX; ST_IY_L(6) = IY
                  ST_IX_L(7) = IX;         ST_IY_L(7) = IY + 2*KSY
               END IF
               IF (PROPSC.EQ.3) THEN
                  ST_NM_L = 13
                  ST_IX_L(8)  = IX + 3*KSX; ST_IY_L(8)  = IY
                  ST_IX_L(9)  = IX;         ST_IY_L(9)  = IY + 3*KSY
                  ST_IX_L(10) = IX + KSX;   ST_IY_L(10) = IY + KSY
                  ST_IX_L(11) = IX + KSX;   ST_IY_L(11) = IY - KSY
                  ST_IX_L(12) = IX - KSX;   ST_IY_L(12) = IY - KSY
                  ST_IX_L(13) = IX - KSX;   ST_IY_L(13) = IY + KSY
               END IF
               ST_KC_L(6:13) = 1
               DO IC = 2, ST_NM_L
                  INSIDE = ST_IX_L(IC).GE.1 .AND. ST_IX_L(IC).LE.MXC .AND. &
                     ST_IY_L(IC).GE.1 .AND. ST_IY_L(IC).LE.MYC
                  IF (INSIDE) THEN
                     ST_KC_L(IC) = KGRPNT(ST_IX_L(IC), ST_IY_L(IC))
                  ELSE
                     ST_KC_L(IC) = 1
                     IF (IC.LE.3) THEN
                        PROPSL_L = 0
                     ELSE IF (PROPSC.GT.1) THEN
                        PROPSL_L = 1
                     END IF
                  END IF
                  IF (PROPSC.GT.1) THEN
                     IF (DEP2(ST_KC_L(IC)).LE.DEPMIN) PROPSL_L = 1
                     IF (NSTATC.GT.0) THEN
                        IF (DEP1(ST_KC_L(IC)).LE.DEPMIN) PROPSL_L = 1
                     END IF
                  END IF
               END DO
               IF (ST_KC_L(2).LE.1 .OR. ST_KC_L(3).LE.1) THEN
                  swp_win(4, IP, SWPDIR) = SWP_FLAG_SKIP
                  CYCLE
               END IF
               IF (NUMOBS.NE.0 .AND. PROPSL_L.EQ.3) THEN
                  IF (SWPDIR.EQ.1) THEN
                     LINK_L(1)=CROSS(1,ST_KC_L(1)); LINK_L(2)=CROSS(2,ST_KC_L(1))
                     LINK_L(3)=CROSS(1,ST_KC_L(2)); LINK_L(4)=CROSS(2,ST_KC_L(2))
                     LINK_L(5)=CROSS(1,ST_KC_L(3)); LINK_L(6)=CROSS(2,ST_KC_L(3))
                     LINK_L(7)=CROSS(2,ST_KC_L(4)); LINK_L(8)=CROSS(1,ST_KC_L(5))
                     LINK_L(9)=CROSS(1,ST_KC_L(6)); LINK_L(10)=CROSS(2,ST_KC_L(7))
                  ELSE IF (SWPDIR.EQ.2) THEN
                     LINK_L(1)=CROSS(1,ST_KC_L(2)); LINK_L(2)=CROSS(2,ST_KC_L(1))
                     LINK_L(3)=CROSS(1,ST_KC_L(6)); LINK_L(4)=CROSS(2,ST_KC_L(2))
                     LINK_L(5)=CROSS(1,ST_KC_L(10)); LINK_L(6)=CROSS(2,ST_KC_L(3))
                     LINK_L(7)=CROSS(2,ST_KC_L(4)); LINK_L(8)=CROSS(1,ST_KC_L(1))
                     LINK_L(9)=CROSS(1,ST_KC_L(8)); LINK_L(10)=CROSS(2,ST_KC_L(7))
                  ELSE IF (SWPDIR.EQ.3) THEN
                     LINK_L(1)=CROSS(1,ST_KC_L(2)); LINK_L(2)=CROSS(2,ST_KC_L(3))
                     LINK_L(3)=CROSS(1,ST_KC_L(6)); LINK_L(4)=CROSS(2,ST_KC_L(10))
                     LINK_L(5)=CROSS(1,ST_KC_L(10)); LINK_L(6)=CROSS(2,ST_KC_L(7))
                     LINK_L(7)=CROSS(2,ST_KC_L(1)); LINK_L(8)=CROSS(1,ST_KC_L(1))
                     LINK_L(9)=CROSS(1,ST_KC_L(8)); LINK_L(10)=CROSS(2,ST_KC_L(9))
                  ELSE
                     LINK_L(1)=CROSS(1,ST_KC_L(1)); LINK_L(2)=CROSS(2,ST_KC_L(3))
                     LINK_L(3)=CROSS(1,ST_KC_L(2)); LINK_L(4)=CROSS(2,ST_KC_L(10))
                     LINK_L(5)=CROSS(1,ST_KC_L(3)); LINK_L(6)=CROSS(2,ST_KC_L(7))
                     LINK_L(7)=CROSS(2,ST_KC_L(1)); LINK_L(8)=CROSS(1,ST_KC_L(5))
                     LINK_L(9)=CROSS(1,ST_KC_L(6)); LINK_L(10)=CROSS(2,ST_KC_L(9))
                  END IF
                  IF (ANY(LINK_L(1:10).GT.0)) PROPSL_L = 1
               ELSE IF (NUMOBS.NE.0 .AND. PROPSL_L.EQ.2) THEN
                  IF (SWPDIR.EQ.1) THEN
                     LINK_L(1)=CROSS(1,ST_KC_L(1)); LINK_L(2)=CROSS(2,ST_KC_L(1))
                     LINK_L(3)=CROSS(1,ST_KC_L(2)); LINK_L(4)=CROSS(2,ST_KC_L(3))
                  ELSE IF (SWPDIR.EQ.2) THEN
                     LINK_L(1)=CROSS(1,ST_KC_L(2)); LINK_L(2)=CROSS(2,ST_KC_L(1))
                     LINK_L(3)=CROSS(1,ST_KC_L(6)); LINK_L(4)=CROSS(2,ST_KC_L(3))
                  ELSE IF (SWPDIR.EQ.3) THEN
                     LINK_L(1)=CROSS(1,ST_KC_L(2)); LINK_L(2)=CROSS(2,ST_KC_L(3))
                     LINK_L(3)=CROSS(1,ST_KC_L(6)); LINK_L(4)=CROSS(2,ST_KC_L(7))
                  ELSE
                     LINK_L(1)=CROSS(1,ST_KC_L(1)); LINK_L(2)=CROSS(2,ST_KC_L(3))
                     LINK_L(3)=CROSS(1,ST_KC_L(2)); LINK_L(4)=CROSS(2,ST_KC_L(7))
                  END IF
                  IF (ANY(LINK_L(1:4).GT.0)) PROPSL_L = 1
               END IF
               HAS_OBS = .FALSE.
               IF (NUMOBS.NE.0) THEN
                  IF (SWPDIR.EQ.1) THEN
                     HAS_OBS = CROSS(1, ST_KC_L(1)).NE.0 .OR. CROSS(2, ST_KC_L(1)).NE.0
                  ELSE IF (SWPDIR.EQ.2) THEN
                     HAS_OBS = CROSS(1, ST_KC_L(2)).NE.0 .OR. CROSS(2, ST_KC_L(1)).NE.0
                  ELSE IF (SWPDIR.EQ.3) THEN
                     HAS_OBS = CROSS(1, ST_KC_L(2)).NE.0 .OR. CROSS(2, ST_KC_L(3)).NE.0
                  ELSE
                     HAS_OBS = CROSS(1, ST_KC_L(1)).NE.0 .OR. CROSS(2, ST_KC_L(3)).NE.0
                  END IF
               END IF
               DX1 = XCGRID(IX, IY) - XCGRID(ST_IX_L(2), ST_IY_L(2))
               DY1 = YCGRID(IX, IY) - YCGRID(ST_IX_L(2), ST_IY_L(2))
               DX2 = XCGRID(IX, IY) - XCGRID(ST_IX_L(3), ST_IY_L(3))
               DY2 = YCGRID(IX, IY) - YCGRID(ST_IX_L(3), ST_IY_L(3))
               DET = DY2*DX1 - DY1*DX2
               RDX1 =  DY2 / DET
               RDY1 = -DX2 / DET
               RDX2 = -DY1 / DET
               RDY2 =  DX1 / DET
               IF (KSPHER.GT.0) THEN
                  RDY1 = RDY1 / LENDEG
                  RDY2 = RDY2 / LENDEG
                  RDX1 = RDX1 / (swp_cos_lat(IP) * LENDEG)
                  RDX2 = RDX2 / (swp_cos_lat(IP) * LENDEG)
               END IF
               IF (.NOT.HAS_CUR) THEN
                  IDSUM = 0
                  DO ID = 1, MDC
                     CAX1 = CG1 * SPCDIR(ID, 2)
                     CAY1 = CG1 * SPCDIR(ID, 3)
                     CAXMID = CAX1 * RDX1 + CAY1 * RDY1
                     CAYMID = CAX1 * RDX2 + CAY1 * RDY2
                     IN_BIN(ID) = (CAXMID.GE.0. .AND. CAYMID.GE.0.)
                     IF (IN_BIN(ID)) IDSUM = IDSUM + 1
                  END DO
                  SECTOR_IS = 0; IDCLOW = 0; IDCHGH = 0
                  PREV = IN_BIN(MDC)
                  DO ID = 1, MDC
                     CUR = IN_BIN(ID)
                     IF (CUR .NEQV. PREV) THEN
                        SECTOR_IS = SECTOR_IS + 1
                        IF (CUR) THEN
                           IDCLOW = ID
                        ELSE IF (ID.EQ.1) THEN
                           IDCHGH = MDC
                        ELSE
                           IDCHGH = ID - 1
                        END IF
                        PREV = CUR
                     END IF
                  END DO
                  IRREGULAR = SECTOR_IS.EQ.1 .OR. SECTOR_IS.EQ.3 .OR. &
                     (IDSUM.EQ.MDC .AND. SECTOR_IS.NE.0) .OR. (IDSUM.EQ.0 .AND. SECTOR_IS.NE.0)
                  EXACT_SECT = .TRUE.
                  IF (IDSUM.EQ.MDC) THEN
                     IDCLOW = 1; IDCHGH = MDC; SECTOR_IS = 1
                  ELSE IF (IDSUM.EQ.0) THEN
                     IDCLOW = 9; IDCHGH = -9; SECTOR_IS = 0; EXACT_SECT = .FALSE.
                  ELSE
                     IF (IDCLOW.GT.IDCHGH) IDCLOW = IDCLOW - MDC
                     IF (SECTOR_IS.NE.2) EXACT_SECT = .FALSE.
                  END IF
                  swp_r(1, IP, SWPDIR) = RDX1
                  swp_r(2, IP, SWPDIR) = RDX2
                  swp_r(3, IP, SWPDIR) = RDY1
                  swp_r(4, IP, SWPDIR) = RDY2
                  swp_kc(1:NKC_STOR, IP, SWPDIR) = ST_KC_L(2:NKC_STOR+1)
                  swp_win(1, IP, SWPDIR) = INT(IDCLOW, INT16)
                  swp_win(2, IP, SWPDIR) = INT(IDCHGH, INT16)
                  swp_win(3, IP, SWPDIR) = INT(PROPSL_L, INT16)
                  FLAGS = 0_INT16
                  IF (IDSUM.EQ.0 .AND. .NOT.IRREGULAR .AND. .NOT.HAS_OBS) THEN
                     FLAGS = IOR(SWP_FLAG_SKIP, SWP_FLAG_GEOM_OK)
                  ELSE IF (IDSUM.GT.0 .AND. .NOT.IRREGULAR .AND. EXACT_SECT .AND. &
                     .NOT.HAS_OBS .AND. .NOT.POINT_BUDGET) THEN
                     FLAGS = SWP_FLAG_GEOM_OK
                     IF (.NOT.ALL5_MISMATCH) THEN
                        FLAGS = IOR(FLAGS, SWP_FLAG_FAST_OK)
                        IF (ALL5_WET) FLAGS = IOR(FLAGS, SWP_FLAG_ALL5_WET)
                     END IF
                  END IF
                  swp_win(4, IP, SWPDIR) = FLAGS
               ELSE
                  UX_PT = UX2(IP)
                  UY_PT = UY2(IP)
                  ISSLOW_L = 9999
                  ISSTOP_L = -9999
                  IDDLOW_L = 9999
                  IDDTOP_L = -9999
                  EXACT_SECT = .TRUE.
                  IRREGULAR = .FALSE.
                  FULL_IS_PT = .TRUE.
                  DO IS = 1, MSC
                     CG1 = prop_cgo(IS, IP)
                     IDSUM = 0
                     !$OMP SIMD PRIVATE(CAX1, CAY1, CAXMID, CAYMID) REDUCTION(+:IDSUM)
                     DO ID = 1, MDC
                        CAX1 = CG1 * SPCDIR(ID, 2) + UX_PT
                        CAY1 = CG1 * SPCDIR(ID, 3) + UY_PT
                        CAXMID = CAX1 * RDX1 + CAY1 * RDY1
                        CAYMID = CAX1 * RDX2 + CAY1 * RDY2
                        IN_BIN(ID) = (CAXMID.GE.0. .AND. CAYMID.GE.0.)
                        IF (IN_BIN(ID)) IDSUM = IDSUM + 1
                     END DO
                     IF (IDSUM.EQ.0) THEN
                        IDCMIN_L(IS) = 9
                        IDCMAX_L(IS) = -9
                        FULL_IS_PT = .FALSE.
                        CYCLE
                     END IF
                     ISSLOW_L = MIN(IS, ISSLOW_L)
                     ISSTOP_L = MAX(IS, ISSTOP_L)
                     IF (IDSUM.EQ.MDC) THEN
                        IDCMIN_L(IS) = 1
                        IDCMAX_L(IS) = MDC
                        IDDLOW_L = MIN(IDDLOW_L, 1)
                        IDDTOP_L = MAX(IDDTOP_L, MDC)
                        CYCLE
                     END IF
                     SECTOR_IS = 0; IDCLOW = 0; IDCHGH = 0
                     PREV = IN_BIN(MDC)
                     DO ID = 1, MDC
                        CUR = IN_BIN(ID)
                        IF (CUR .NEQV. PREV) THEN
                           SECTOR_IS = SECTOR_IS + 1
                           IF (CUR) THEN
                              IDCLOW = ID
                           ELSE IF (ID.EQ.1) THEN
                              IDCHGH = MDC
                           ELSE
                              IDCHGH = ID - 1
                           END IF
                           PREV = CUR
                        END IF
                     END DO
                     IF (SECTOR_IS.NE.2) THEN
                        EXACT_SECT = .FALSE.
                        IRREGULAR = .TRUE.
                        EXIT
                     END IF
                     IF (IDCLOW.GT.IDCHGH) IDCLOW = IDCLOW - MDC
                     IDCMIN_L(IS) = IDCLOW
                     IDCMAX_L(IS) = IDCHGH
                     IDDLOW_L = MIN(IDDLOW_L, IDCLOW)
                     IDDTOP_L = MAX(IDDTOP_L, IDCHGH)
                  END DO
                  IDTOT_L = 0
                  IF (EXACT_SECT .AND. IDDLOW_L.NE.9999) THEN
                     IDTOT_L = IDDTOP_L - IDDLOW_L + 1
                     IF (IDTOT_L.LT.3) THEN
                        IDDTOP_L = IDDTOP_L + 1
                        IF (IDTOT_L.EQ.1) IDDLOW_L = IDDLOW_L - 1
                        IDTOT_L = 3
                     END IF
                     IF (IDTOT_L.GT.MDC) THEN
                        IDDLOW_L = 1; IDDTOP_L = MDC; IDTOT_L = MDC
                     END IF
                     ISSTOP_L = MAX(MIN(4, MSC), ISSTOP_L)
                  ELSE
                     EXACT_SECT = .FALSE.
                  END IF
                  SAME_RNG = .FALSE.
                  IF (EXACT_SECT .AND. FULL_IS_PT .AND. ISSTOP_L.EQ.MSC .AND. IDTOT_L.GT.0) THEN
                     SAME_RNG = .TRUE.
                     DO IS = 2, MSC
                        IF (IDCMIN_L(IS).NE.IDCMIN_L(1) .OR. IDCMAX_L(IS).NE.IDCMAX_L(1)) THEN
                           SAME_RNG = .FALSE.
                           EXIT
                        END IF
                     END DO
                  END IF
                  swp_r(1, IP, SWPDIR) = RDX1
                  swp_r(2, IP, SWPDIR) = RDX2
                  swp_r(3, IP, SWPDIR) = RDY1
                  swp_r(4, IP, SWPDIR) = RDY2
                  swp_kc(1:NKC_STOR, IP, SWPDIR) = ST_KC_L(2:NKC_STOR+1)
                  swp_win(1, IP, SWPDIR) = INT(IDDLOW_L, INT16)
                  swp_win(2, IP, SWPDIR) = INT(IDDTOP_L, INT16)
                  swp_win(3, IP, SWPDIR) = INT(PROPSL_L, INT16)
                  swp_isstop(IP, SWPDIR) = INT(MAX(0, ISSTOP_L), INT16)
                  FLAGS = 0_INT16
                  IF (IDTOT_L.EQ.0 .AND. .NOT.IRREGULAR .AND. .NOT.HAS_OBS) THEN
                     FLAGS = IOR(SWP_FLAG_SKIP, SWP_FLAG_GEOM_OK)
                  ELSE IF (IDTOT_L.GT.0 .AND. ISSLOW_L.EQ.1 .AND. FULL_IS_PT .AND. &
                     .NOT.IRREGULAR .AND. EXACT_SECT .AND. &
                     .NOT.HAS_OBS .AND. .NOT.POINT_BUDGET) THEN
                     swp_idcmin(1:MSC, IP, SWPDIR) = INT(IDCMIN_L(1:MSC), INT16)
                     swp_idcmax(1:MSC, IP, SWPDIR) = INT(IDCMAX_L(1:MSC), INT16)
                     FLAGS = SWP_FLAG_GEOM_OK
                     IF (.NOT.ALL5_MISMATCH) THEN
                        FLAGS = IOR(FLAGS, SWP_FLAG_FAST_OK)
                        IF (ALL5_WET) FLAGS = IOR(FLAGS, SWP_FLAG_ALL5_WET)
                        IF (SAME_RNG) FLAGS = IOR(FLAGS, SWP_FLAG_SAME_RANGE)
                        IF (NO_SHEAR_PT) FLAGS = IOR(FLAGS, SWP_FLAG_NO_SHEAR)
                        FLAGS = IOR(FLAGS, SWP_FLAG_FULL_IS)
                     END IF
                  ELSE IF (.NOT.HAS_OBS .AND. .NOT.POINT_BUDGET) THEN
                     FLAGS = SWP_FLAG_GEOM_OK
                  END IF
                  swp_win(4, IP, SWPDIR) = FLAGS
               END IF
            END DO
         ELSE
            ST_NM_L = MERGE(13, MERGE(7, 5, PROPSC.EQ.2), PROPSC.EQ.3)
            DO SWPDIR = 1, 4
               OLD_FLAGS = swp_win(4, IP, SWPDIR)
               IF (IAND(OLD_FLAGS, SWP_FLAG_SKIP).NE.0_INT16 .AND. &
                  (.NOT.HAS_CUR .OR. IAND(OLD_FLAGS, SWP_FLAG_GEOM_OK).EQ.0_INT16)) CYCLE
               ST_KC_L(1) = IP
               ST_KC_L(2:ST_NM_L) = swp_kc(1:ST_NM_L-1, IP, SWPDIR)
               PROPSL_L = PROPSC
               IF (PROPSC.GT.1) THEN
                  DO IC = 2, ST_NM_L
                     IF (ST_KC_L(IC).LE.1 .OR. DEP2(ST_KC_L(IC)).LE.DEPMIN) THEN
                        PROPSL_L = 1
                        EXIT
                     END IF
                     IF (NSTATC.GT.0) THEN
                        IF (DEP1(ST_KC_L(IC)).LE.DEPMIN) THEN
                           PROPSL_L = 1
                           EXIT
                        END IF
                     END IF
                  END DO
                  IF (NUMOBS.NE.0 .AND. PROPSL_L.EQ.3) THEN
                     IF (SWPDIR.EQ.1) THEN
                        LINK_L(1)=CROSS(1,ST_KC_L(1)); LINK_L(2)=CROSS(2,ST_KC_L(1))
                        LINK_L(3)=CROSS(1,ST_KC_L(2)); LINK_L(4)=CROSS(2,ST_KC_L(2))
                        LINK_L(5)=CROSS(1,ST_KC_L(3)); LINK_L(6)=CROSS(2,ST_KC_L(3))
                        LINK_L(7)=CROSS(2,ST_KC_L(4)); LINK_L(8)=CROSS(1,ST_KC_L(5))
                        LINK_L(9)=CROSS(1,ST_KC_L(6)); LINK_L(10)=CROSS(2,ST_KC_L(7))
                     ELSE IF (SWPDIR.EQ.2) THEN
                        LINK_L(1)=CROSS(1,ST_KC_L(2)); LINK_L(2)=CROSS(2,ST_KC_L(1))
                        LINK_L(3)=CROSS(1,ST_KC_L(6)); LINK_L(4)=CROSS(2,ST_KC_L(2))
                        LINK_L(5)=CROSS(1,ST_KC_L(10)); LINK_L(6)=CROSS(2,ST_KC_L(3))
                        LINK_L(7)=CROSS(2,ST_KC_L(4)); LINK_L(8)=CROSS(1,ST_KC_L(1))
                        LINK_L(9)=CROSS(1,ST_KC_L(8)); LINK_L(10)=CROSS(2,ST_KC_L(7))
                     ELSE IF (SWPDIR.EQ.3) THEN
                        LINK_L(1)=CROSS(1,ST_KC_L(2)); LINK_L(2)=CROSS(2,ST_KC_L(3))
                        LINK_L(3)=CROSS(1,ST_KC_L(6)); LINK_L(4)=CROSS(2,ST_KC_L(10))
                        LINK_L(5)=CROSS(1,ST_KC_L(10)); LINK_L(6)=CROSS(2,ST_KC_L(7))
                        LINK_L(7)=CROSS(2,ST_KC_L(1)); LINK_L(8)=CROSS(1,ST_KC_L(1))
                        LINK_L(9)=CROSS(1,ST_KC_L(8)); LINK_L(10)=CROSS(2,ST_KC_L(9))
                     ELSE
                        LINK_L(1)=CROSS(1,ST_KC_L(1)); LINK_L(2)=CROSS(2,ST_KC_L(3))
                        LINK_L(3)=CROSS(1,ST_KC_L(2)); LINK_L(4)=CROSS(2,ST_KC_L(10))
                        LINK_L(5)=CROSS(1,ST_KC_L(3)); LINK_L(6)=CROSS(2,ST_KC_L(7))
                        LINK_L(7)=CROSS(2,ST_KC_L(1)); LINK_L(8)=CROSS(1,ST_KC_L(5))
                        LINK_L(9)=CROSS(1,ST_KC_L(6)); LINK_L(10)=CROSS(2,ST_KC_L(9))
                     END IF
                     IF (ANY(LINK_L(1:10).GT.0)) PROPSL_L = 1
                  ELSE IF (NUMOBS.NE.0 .AND. PROPSL_L.EQ.2) THEN
                     IF (SWPDIR.EQ.1) THEN
                        LINK_L(1)=CROSS(1,ST_KC_L(1)); LINK_L(2)=CROSS(2,ST_KC_L(1))
                        LINK_L(3)=CROSS(1,ST_KC_L(2)); LINK_L(4)=CROSS(2,ST_KC_L(3))
                     ELSE IF (SWPDIR.EQ.2) THEN
                        LINK_L(1)=CROSS(1,ST_KC_L(2)); LINK_L(2)=CROSS(2,ST_KC_L(1))
                        LINK_L(3)=CROSS(1,ST_KC_L(6)); LINK_L(4)=CROSS(2,ST_KC_L(3))
                     ELSE IF (SWPDIR.EQ.3) THEN
                        LINK_L(1)=CROSS(1,ST_KC_L(2)); LINK_L(2)=CROSS(2,ST_KC_L(3))
                        LINK_L(3)=CROSS(1,ST_KC_L(6)); LINK_L(4)=CROSS(2,ST_KC_L(7))
                     ELSE
                        LINK_L(1)=CROSS(1,ST_KC_L(1)); LINK_L(2)=CROSS(2,ST_KC_L(3))
                        LINK_L(3)=CROSS(1,ST_KC_L(2)); LINK_L(4)=CROSS(2,ST_KC_L(7))
                     END IF
                     IF (ANY(LINK_L(1:4).GT.0)) PROPSL_L = 1
                  END IF
               END IF
               swp_win(3, IP, SWPDIR) = INT(PROPSL_L, INT16)
               IF (.NOT.HAS_CUR) THEN
                  FLAGS = IAND(OLD_FLAGS, SWP_FLAG_GEOM_OK)
                  IF (FLAGS.NE.0_INT16 .AND. .NOT.ALL5_MISMATCH .AND. .NOT.POINT_BUDGET) THEN
                     FLAGS = IOR(FLAGS, SWP_FLAG_FAST_OK)
                     IF (ALL5_WET) FLAGS = IOR(FLAGS, SWP_FLAG_ALL5_WET)
                  END IF
                  swp_win(4, IP, SWPDIR) = FLAGS
               ELSE IF (IAND(OLD_FLAGS, SWP_FLAG_GEOM_OK).NE.0_INT16) THEN
                  RDX1 = swp_r(1, IP, SWPDIR)
                  RDX2 = swp_r(2, IP, SWPDIR)
                  RDY1 = swp_r(3, IP, SWPDIR)
                  RDY2 = swp_r(4, IP, SWPDIR)
                  UX_PT = UX2(IP)
                  UY_PT = UY2(IP)
                  ISSLOW_L = 9999
                  ISSTOP_L = -9999
                  IDDLOW_L = 9999
                  IDDTOP_L = -9999
                  EXACT_SECT = .TRUE.
                  IRREGULAR = .FALSE.
                  FULL_IS_PT = .TRUE.
                  DO IS = 1, MSC
                     CG1 = prop_cgo(IS, IP)
                     IDSUM = 0
                     !$OMP SIMD PRIVATE(CAX1, CAY1, CAXMID, CAYMID) REDUCTION(+:IDSUM)
                     DO ID = 1, MDC
                        CAX1 = CG1 * SPCDIR(ID, 2) + UX_PT
                        CAY1 = CG1 * SPCDIR(ID, 3) + UY_PT
                        CAXMID = CAX1 * RDX1 + CAY1 * RDY1
                        CAYMID = CAX1 * RDX2 + CAY1 * RDY2
                        IN_BIN(ID) = (CAXMID.GE.0. .AND. CAYMID.GE.0.)
                        IF (IN_BIN(ID)) IDSUM = IDSUM + 1
                     END DO
                     IF (IDSUM.EQ.0) THEN
                        IDCMIN_L(IS) = 9
                        IDCMAX_L(IS) = -9
                        FULL_IS_PT = .FALSE.
                        CYCLE
                     END IF
                     ISSLOW_L = MIN(IS, ISSLOW_L)
                     ISSTOP_L = MAX(IS, ISSTOP_L)
                     IF (IDSUM.EQ.MDC) THEN
                        IDCMIN_L(IS) = 1
                        IDCMAX_L(IS) = MDC
                        IDDLOW_L = MIN(IDDLOW_L, 1)
                        IDDTOP_L = MAX(IDDTOP_L, MDC)
                        CYCLE
                     END IF
                     SECTOR_IS = 0; IDCLOW = 0; IDCHGH = 0
                     PREV = IN_BIN(MDC)
                     DO ID = 1, MDC
                        CUR = IN_BIN(ID)
                        IF (CUR .NEQV. PREV) THEN
                           SECTOR_IS = SECTOR_IS + 1
                           IF (CUR) THEN
                              IDCLOW = ID
                           ELSE IF (ID.EQ.1) THEN
                              IDCHGH = MDC
                           ELSE
                              IDCHGH = ID - 1
                           END IF
                           PREV = CUR
                        END IF
                     END DO
                     IF (SECTOR_IS.NE.2) THEN
                        EXACT_SECT = .FALSE.
                        IRREGULAR = .TRUE.
                        EXIT
                     END IF
                     IF (IDCLOW.GT.IDCHGH) IDCLOW = IDCLOW - MDC
                     IDCMIN_L(IS) = IDCLOW
                     IDCMAX_L(IS) = IDCHGH
                     IDDLOW_L = MIN(IDDLOW_L, IDCLOW)
                     IDDTOP_L = MAX(IDDTOP_L, IDCHGH)
                  END DO
                  IDTOT_L = 0
                  IF (EXACT_SECT .AND. IDDLOW_L.NE.9999) THEN
                     IDTOT_L = IDDTOP_L - IDDLOW_L + 1
                     IF (IDTOT_L.LT.3) THEN
                        IDDTOP_L = IDDTOP_L + 1
                        IF (IDTOT_L.EQ.1) IDDLOW_L = IDDLOW_L - 1
                        IDTOT_L = 3
                     END IF
                     IF (IDTOT_L.GT.MDC) THEN
                        IDDLOW_L = 1; IDDTOP_L = MDC; IDTOT_L = MDC
                     END IF
                     ISSTOP_L = MAX(MIN(4, MSC), ISSTOP_L)
                  ELSE
                     EXACT_SECT = .FALSE.
                  END IF
                  SAME_RNG = .FALSE.
                  IF (EXACT_SECT .AND. FULL_IS_PT .AND. ISSTOP_L.EQ.MSC .AND. IDTOT_L.GT.0) THEN
                     SAME_RNG = .TRUE.
                     DO IS = 2, MSC
                        IF (IDCMIN_L(IS).NE.IDCMIN_L(1) .OR. IDCMAX_L(IS).NE.IDCMAX_L(1)) THEN
                           SAME_RNG = .FALSE.
                           EXIT
                        END IF
                     END DO
                  END IF
                  swp_win(1, IP, SWPDIR) = INT(IDDLOW_L, INT16)
                  swp_win(2, IP, SWPDIR) = INT(IDDTOP_L, INT16)
                  swp_isstop(IP, SWPDIR) = INT(MAX(0, ISSTOP_L), INT16)
                  FLAGS = SWP_FLAG_GEOM_OK
                  IF (IDTOT_L.EQ.0 .AND. .NOT.IRREGULAR) THEN
                     FLAGS = IOR(SWP_FLAG_SKIP, SWP_FLAG_GEOM_OK)
                  ELSE IF (IDTOT_L.GT.0 .AND. ISSLOW_L.EQ.1 .AND. FULL_IS_PT .AND. &
                     .NOT.IRREGULAR .AND. EXACT_SECT .AND. .NOT.ALL5_MISMATCH .AND. &
                     .NOT.POINT_BUDGET) THEN
                     swp_idcmin(1:MSC, IP, SWPDIR) = INT(IDCMIN_L(1:MSC), INT16)
                     swp_idcmax(1:MSC, IP, SWPDIR) = INT(IDCMAX_L(1:MSC), INT16)
                     FLAGS = IOR(FLAGS, SWP_FLAG_FAST_OK)
                     IF (ALL5_WET) FLAGS = IOR(FLAGS, SWP_FLAG_ALL5_WET)
                     IF (SAME_RNG) FLAGS = IOR(FLAGS, SWP_FLAG_SAME_RANGE)
                     IF (NO_SHEAR_PT) FLAGS = IOR(FLAGS, SWP_FLAG_NO_SHEAR)
                     FLAGS = IOR(FLAGS, SWP_FLAG_FULL_IS)
                  END IF
                  swp_win(4, IP, SWPDIR) = FLAGS
               ELSE
                  swp_win(4, IP, SWPDIR) = 0_INT16
               END IF
            END DO
         END IF
      END DO
   END DO
   !$OMP END DO NOWAIT

end subroutine SWP_CACHE_REFRESH_IN_PARALLEL

!*******************************************************************

SUBROUTINE BUDGET_USE (NDISP, WANT_GENR, WANT_REDS, WANT_TRAN, WANT_RADS)

!*******************************************************************
!
!     Says which parts of the budget of source terms and transport
!     ADDDIS reads. ADDDIS is the only reader, and it runs only when an
!     output quantity asks for it (LADDS). SOURCE and ACTION clear the
!     budget at every point visit and ask here which parts need that, so
!     that what is cleared and what is read cannot drift apart.
!
!     NDISP is the number of dissipation terms that are summed. The last
!     four are vegetation (5), turbulence (6), mud (7) and sea ice (8).
!     Each has coefficients that only the routine of that physics writes
!     (SVEG, STURBV, SMUD, SICE), and SOURCE calls that routine only when
!     the physics is switched on. The terms after the last one that is
!     switched on are never written and are left out, which with the
!     usual physics halves the number of terms. Whitecapping, surf
!     breaking, bottom friction and swell dissipation (1 to 4) are always
!     summed.
!
!     The generation, redistribution and transport budgets are read only
!     for an output quantity that needs them, or for the radiation stress.

   USE swan_physics_selection
   USE swan_compda_layout, ONLY: JGENR, JGSXW, JREDS, JRSXQ, JRSXT, JRSXB, JRSXC, JTRAN, JTSXG, JTSXT, &
         JTSXS, JRADS

   IMPLICIT NONE(TYPE, EXTERNAL)

   INTEGER, INTENT(OUT) :: NDISP
   LOGICAL, INTENT(OUT) :: WANT_GENR, WANT_REDS, WANT_TRAN, WANT_RADS

   NDISP = 3
   IF (IWCAP.EQ.8)  NDISP = 4
   IF (IVEG.NE.0)   NDISP = 5
   IF (ITURBV.NE.0) NDISP = 6
   IF (IMUD.NE.0)   NDISP = 7
   IF (IICE.GT.2)   NDISP = MDISP

   WANT_RADS = JRADS.GT.1
   WANT_GENR = WANT_RADS .OR. JGENR.GT.1 .OR. JGSXW.GT.1
   WANT_REDS = WANT_RADS .OR. JREDS.GT.1 .OR. JRSXQ.GT.1 .OR. JRSXT.GT.1 .OR. JRSXB.GT.1 .OR. JRSXC.GT.1
   WANT_TRAN = WANT_RADS .OR. JTRAN.GT.1 .OR. JTSXG.GT.1 .OR. JTSXT.GT.1 .OR. JTSXS.GT.1
END SUBROUTINE BUDGET_USE

!*******************************************************************

SUBROUTINE ADDDIS (DISSXY     ,LEAKXY     , &
   AC2        ,ANYBIN     , &
   DISC0      ,DISC1      , &
   GENC0      ,GENC1      , &
   REDC0      ,REDC1      , &
   TRAC0      ,TRAC1      , &
   IMATLA     ,IMATUA     , &
   IMAT5L     ,IMAT6U     , &
   DSXBOT     , &
   DSXSRF     , &
   DSXWCP     , &
   DSXVEG     ,DSXTUR     , &
   DSXMUD     , &
   DSXICE     , &
   DSXSWL     , &
   GSXWND     ,GENRXY     , &
   RSXQUA     ,RSXTRI     , &
   RSXBRA     ,RSXSQC     ,REDSXY     , &
   TSXGEO     ,TSXSPT     , &
   TSXSPS     ,TRANXY     , &
   LEAKC1     ,RADSXY     ,SPCSIG     ,IGP        ,WINDOW)

!*******************************************************************

   USE swan_service_interfaces, ONLY: STRACE
   USE swan_physics_selection
   USE swan_computational_grid
   USE swan_spectral_grid

   IMPLICIT NONE(TYPE, EXTERNAL)

!   --|-----------------------------------------------------------|--
!     | Delft University of Technology                            |
!     | Faculty of Civil Engineering and Geosciences              |
!     | Environmental Fluid Mechanics Section                     |
!     | P.O. Box 5048, 2600 GA  Delft, The Netherlands            |
!     |                                                           |
!     | Programmers: The SWAN team                                |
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
!  0. Authors
!
!     30.72: IJsbrand Haagsma
!     40.61: Marcel Zijlema
!     40.67: Nico Booij
!     40.85: Marcel Zijlema
!     41.75: Erick Rogers
!
!  1. Updates
!
!     20.53, Aug. 95: New subroutine
!     30.74, Nov. 97: Prepared for version with INCLUDE statements
!     30.72, Feb. 98: Introduced generic names XCGRID, YCGRID and SPCSIG for SWAN
!     40.61, Sep. 06: introduction of all separate dissipation coefficients
!     40.67, Jun. 07: more accurate computation of dissipation terms
!     40.85, Aug. 08: add also propagation, generation and redistribution terms
!                     and radiation stress
!     41.75, Jan. 19: adding sea ice
!
!  2. Purpose
!
!     Adds propagation, generation, dissipation, redistribution, leak and radiation stress terms
!
!  3. Method
!
!     ---
!
!  4. Argument variables
!
!     IGP   : index of the grid point in the computational grid
!     SPCSIG: Relative frequencies in computational domain in sigma-space

   INTEGER, INTENT(IN) :: IGP
   REAL    SPCSIG(MSC)

!     IX          Counter of gridpoints in x-direction
!     IY          Counter of gridpoints in y-direction
!     MXC         Maximum counter of gridppoints in x-direction
!     MYC         Maximum counter of gridppoints in y-direction
!     MSC         Maximum counter of relative frequency
!     MDC         Maximum counter of directional distribution
!
!     one and more dimensional arrays:
!     ---------------------------------
!     AC2       4D    Action density as function of D,S,X,Y and T
!
!  7. Common blocks used
!
!
!  8. Subroutines used
!
!     ---
!
!  9. Subroutines calling
!
!     SWOMPU
!
! 11. Remarks
!
!     DISSXY and LEAKXY are dissipation and leak integrated over the
!     spectrum for each point in the computational grid
!     The same holds for DSXBOT, DSXSRF and DSXWCP for bottom friction-,
!     surf- and whitecapping dissipation, respectively
!     DISSC0 and DISSC1 give the dissipation distributed over the
!     spectral space in one point of the computational grid
!     The same holds for DISBOT, DISSRF and DISWCP for bottom friction-,
!     surf- and whitecapping dissipation, respectively
!
!     Note on different source terms and transport terms for output purposing:
!     these terms in absolute value are integrated over the spectral space for
!     each grid point. In this way we can estimate the associated time scale.
!     Besides these terms we may also compute energy transfer between waves
!     and currents due to radiation stress.
!
!     Further details can be found in the ICCE paper of
!     Holthuijsen, L.H., Zijlema, M. and Van der Ham, P.J. (2009)
!     Wave physics in a tidal inlet, in: J.M. Smith (Ed.),
!     Proc. 31st Int. Conf. on Coast. Engng.,
!     ASCE, World Scientific Publishing, Singapore, pp. 437-448
!
!     A quantity that no output command asks for has no column of its
!     own in COMPDA: its index is 1, the column that all such quantities
!     share and that nobody reads. The generation, redistribution and
!     propagation terms and the radiation stress are therefore summed
!     only when their column is asked for. The total dissipation and the
!     leak always have a column. The radiation stress is one running sum
!     over all terms of all bins, in which each bin ends with ABS, so it
!     cannot be split: when it is asked for, everything is summed as
!     before. Without it the sums of the separate terms do not wait for
!     each other, which is where the time goes. A sum that is made has
!     the same terms in the same order as before, so its value is the
!     same.
!
! 12. Structure
!
!     -------------------------------------------------------------
!     -------------------------------------------------------------
!
! 13. Source text

   INTEGER :: II ! counter
   TYPE(spectral_window_t), INTENT(IN), OPTIONAL :: WINDOW
   REAL    :: ADISSIP(1:MDISP)
   REAL    :: AGENERT(1:MGENR)
   REAL    :: AREDIST(1:MREDS)
   REAL    :: ATRANSP(1:MTRNP)
   REAL     DISSXY(MCGRD)    ,LEAKXY(MCGRD)      , &
      DSXBOT(MCGRD)      , &
      DSXSRF(MCGRD)      , &
      DSXWCP(MCGRD)      , &
      DSXMUD(MCGRD)      , &
      DSXVEG(MCGRD)      , &
      DSXTUR(MCGRD)      , &
      DSXICE(MCGRD)      , &
      DSXSWL(MCGRD)      , &
      GSXWND(MCGRD)      , &
      RSXQUA(MCGRD)      , &
      RSXTRI(MCGRD)      , &
      RSXBRA(MCGRD)      , &
      RSXSQC(MCGRD)      , &
      TSXGEO(MCGRD)      , &
      TSXSPT(MCGRD)      , &
      TSXSPS(MCGRD)      , &
      GENRXY(MCGRD)      ,REDSXY(MCGRD)    ,TRANXY(MCGRD), &
      RADSXY(MCGRD)      , &
      LEAKC1(MDC,MSC)  ,AC2(MDC,MSC,MCGRD)
   REAL :: DISC0(1:MDC,1:MSC,1:MDISP) ! dissipation coeff.
   REAL :: DISC1(1:MDC,1:MSC,1:MDISP) ! dissipation coeff.
   REAL :: GENC0(1:MDC,1:MSC,1:MGENR) ! generation coeff.
   REAL :: GENC1(1:MDC,1:MSC,1:MGENR) ! generation coeff.
   REAL :: REDC0(1:MDC,1:MSC,1:MREDS) ! redistribution coeff.
   REAL :: REDC1(1:MDC,1:MSC,1:MREDS) ! redistribution coeff.
   REAL :: TRAC0(1:MDC,1:MSC,1:MTRNP) ! transport coeff.
   REAL :: TRAC1(1:MDC,1:MSC,1:MTRNP) ! transport coeff.
   REAL    IMATLA(MDC,MSC)           , &
      IMATUA(MDC,MSC)           , &
      IMAT5L(MDC,MSC)           , &
      IMAT6U(MDC,MSC)

   REAL  ARADSTR, DSDD, SDSDD, S1, ACT1, S2
   REAL  ACT2, S3, ACT3, ACT4, ACT5, ACONTR
   INTEGER ISC, IDC, IDM, IDP, NDISP
   INTEGER :: NSEG, SEG, SLO(2), SHI(2), DLO, DHI
   LOGICAL :: HAS_LEAK, HAS_D0_WCAP, HAS_D0_SURF, FAST_DISS

   LOGICAL  ANYBIN(MDC,MSC)
   LOGICAL :: WANT_GENR, WANT_REDS, WANT_TRAN, WANT_RADS
   INTEGER, SAVE :: IENT=0
   CALL STRACE (IENT, 'ADDDIS')

!     which terms are summed: the same choice as where they are cleared
   CALL BUDGET_USE(NDISP, WANT_GENR, WANT_REDS, WANT_TRAN, WANT_RADS)

   ADISSIP(1:MDISP) = 0.
   AGENERT(1:MGENR) = 0.
   AREDIST(1:MREDS) = 0.
   ATRANSP(1:MTRNP) = 0.
   ARADSTR          = 0.

   HAS_LEAK    = .NOT.FULCIR .AND. IREFR.NE.0
   HAS_D0_WCAP = IWCAP.EQ.4 .OR. IWCAP.EQ.5
   HAS_D0_SURF = ISURF.GE.1
   FAST_DISS   = .FALSE.
   IF (PRESENT(WINDOW)) THEN
      FAST_DISS = WINDOW%exact_sector .AND. .NOT.(WANT_GENR .OR. WANT_REDS .OR. WANT_TRAN .OR. WANT_RADS)
   END IF

   IF (FAST_DISS) THEN
!     Visit only the active bins of this sweep, in ascending IDC order
!     (1..MDC) so every running sum matches the full scan bit for bit.
      DO ISC = 1, WINDOW%ISSTOP
         DLO = WINDOW%IDCMIN(ISC)
         DHI = WINDOW%IDCMAX(ISC)
         IF (DLO.GT.DHI) CYCLE
         IF (DLO.LT.1) THEN
            NSEG = 2
            SLO(1) = 1
            SHI(1) = DHI
            SLO(2) = DLO + MDC
            SHI(2) = MDC
         ELSE IF (DHI.GT.MDC) THEN
            NSEG = 2
            SLO(1) = 1
            SHI(1) = DHI - MDC
            SLO(2) = DLO
            SHI(2) = MDC
         ELSE
            NSEG = 1
            SLO(1) = DLO
            SHI(1) = DHI
         END IF
         DSDD  = DDIR * FRINTF * SPCSIG(ISC)
         SDSDD = DSDD * SPCSIG(ISC)
         DO SEG = 1, NSEG
            IF (NDISP.EQ.3 .AND. .NOT.HAS_LEAK .AND. .NOT.HAS_D0_WCAP .AND. HAS_D0_SURF) THEN
               BLOCK
                  REAL :: A1, A2, A3, ACT_V
                  A1 = 0.
                  A2 = 0.
                  A3 = 0.
                  !$OMP SIMD REDUCTION(+:A1,A2,A3) PRIVATE(ACT_V)
                  DO IDC = SLO(SEG), SHI(SEG)
                     ACT_V = AC2(IDC,ISC,IGP)
                     A1 = A1 + SDSDD * (DISC1(IDC,ISC,1) * ACT_V)
                     A2 = A2 + SDSDD * (DISC0(IDC,ISC,2) + DISC1(IDC,ISC,2) * ACT_V)
                     A3 = A3 + SDSDD * (DISC1(IDC,ISC,3) * ACT_V)
                  END DO
                  ADISSIP(1) = ADISSIP(1) + A1
                  ADISSIP(2) = ADISSIP(2) + A2
                  ADISSIP(3) = ADISSIP(3) + A3
               END BLOCK
            ELSE
               IF (HAS_LEAK) THEN
                  DO IDC = SLO(SEG), SHI(SEG)
                     LEAKXY(IGP) = LEAKXY(IGP) + SDSDD * LEAKC1(IDC,ISC) * AC2(IDC,ISC,IGP)
                  END DO
               END IF
               IF (HAS_D0_WCAP) THEN
                  DO IDC = SLO(SEG), SHI(SEG)
                     ADISSIP(1) = ADISSIP(1) + SDSDD * (DISC0(IDC,ISC,1) + DISC1(IDC,ISC,1) * AC2(IDC,ISC,IGP))
                  END DO
               ELSE
                  DO IDC = SLO(SEG), SHI(SEG)
                     ADISSIP(1) = ADISSIP(1) + SDSDD * (DISC1(IDC,ISC,1) * AC2(IDC,ISC,IGP))
                  END DO
               END IF
               IF (HAS_D0_SURF) THEN
                  DO IDC = SLO(SEG), SHI(SEG)
                     ADISSIP(2) = ADISSIP(2) + SDSDD * (DISC0(IDC,ISC,2) + DISC1(IDC,ISC,2) * AC2(IDC,ISC,IGP))
                  END DO
               ELSE
                  DO IDC = SLO(SEG), SHI(SEG)
                     ADISSIP(2) = ADISSIP(2) + SDSDD * (DISC1(IDC,ISC,2) * AC2(IDC,ISC,IGP))
                  END DO
               END IF
               DO II = 3, NDISP
                  DO IDC = SLO(SEG), SHI(SEG)
                     ADISSIP(II) = ADISSIP(II) + SDSDD * (DISC1(IDC,ISC,II) * AC2(IDC,ISC,IGP))
                  END DO
               END DO
            END IF
         END DO
      END DO
   ELSE IF (PRESENT(WINDOW) .AND. WINDOW%exact_sector .AND. .NOT.WANT_TRAN) THEN
!     Exact-sector sweep with generation or redistribution budget output
!     (no transport/radiation-stress budget): walk the active sector
!     directly in ascending IDC order without reading ANYBIN.
      DO ISC = 1, WINDOW%ISSTOP
         DLO = WINDOW%IDCMIN(ISC)
         DHI = WINDOW%IDCMAX(ISC)
         IF (DLO.GT.DHI) CYCLE
         IF (DLO.LT.1) THEN
            NSEG = 2
            SLO(1) = 1
            SHI(1) = DHI
            SLO(2) = DLO + MDC
            SHI(2) = MDC
         ELSE IF (DHI.GT.MDC) THEN
            NSEG = 2
            SLO(1) = 1
            SHI(1) = DHI - MDC
            SLO(2) = DLO
            SHI(2) = MDC
         ELSE
            NSEG = 1
            SLO(1) = DLO
            SHI(1) = DHI
         END IF
         DSDD  = DDIR * FRINTF * SPCSIG(ISC)
         SDSDD = DSDD * SPCSIG(ISC)
         DO SEG = 1, NSEG
            DO IDC = SLO(SEG), SHI(SEG)
               ACT1 = AC2(IDC,ISC,IGP)
               IF (HAS_LEAK) LEAKXY(IGP) = LEAKXY(IGP) + SDSDD * LEAKC1(IDC,ISC) * ACT1
               DO II = 1, NDISP
                  ADISSIP(II) = ADISSIP(II) + SDSDD * (DISC0(IDC,ISC,II) + DISC1(IDC,ISC,II) * ACT1)
               END DO
               IF (WANT_GENR) THEN
                  DO II = 1, MGENR
                     AGENERT(II) = AGENERT(II) + SDSDD * (GENC0(IDC,ISC,II) + GENC1(IDC,ISC,II) * ACT1)
                  END DO
               END IF
               IF (WANT_REDS) THEN
                  DO II = 1, MREDS
                     AREDIST(II) = AREDIST(II) + ABS(SDSDD * (REDC0(IDC,ISC,II) + REDC1(IDC,ISC,II) * ACT1))
                  END DO
               END IF
            END DO
         END DO
      END DO
   ELSE
      do ISC = 1, MSC
         DSDD  = DDIR * FRINTF * SPCSIG(ISC)
         SDSDD = DSDD * SPCSIG(ISC)
         do IDC = 1, MDC
            IF (ANYBIN(IDC,ISC)) THEN
               ACT1 = AC2(IDC,ISC,IGP)

               IF (HAS_LEAK) LEAKXY(IGP) = LEAKXY(IGP) + SDSDD* &
                  LEAKC1(IDC,ISC) * AC2(IDC,ISC,IGP)

!           --- compute for each dissipation term                         40.61

               DO II = 1, NDISP
                  ACONTR= SDSDD*(DISC0(IDC,ISC,II) + DISC1(IDC,ISC,II)*ACT1)
                  ADISSIP(II) = ADISSIP(II) + ACONTR
                  IF (WANT_RADS) ARADSTR = ARADSTR - ACONTR
               ENDDO

!           --- compute for each generation term                          40.85

               IF (WANT_GENR) THEN
                  DO II = 1, MGENR
                     ACONTR= SDSDD*(GENC0(IDC,ISC,II) + GENC1(IDC,ISC,II)*ACT1)
                     AGENERT(II) = AGENERT(II) + ACONTR
                     IF (WANT_RADS) ARADSTR = ARADSTR + ACONTR
                  ENDDO
               ENDIF

!           --- compute for each redistribution term                      40.85

               IF (WANT_REDS) THEN
                  DO II = 1, MREDS
                     ACONTR= SDSDD*(REDC0(IDC,ISC,II) + REDC1(IDC,ISC,II)*ACT1)
                     AREDIST(II) = AREDIST(II) + ABS(ACONTR)
                     IF (WANT_RADS) ARADSTR = ARADSTR + ACONTR
                  ENDDO
               ENDIF

!           --- compute for each propagation term

               IF (WANT_TRAN) THEN
                  IDM = IDC - 1
                  IF (IDM.LT.1) IDM = IDM + MDC
                  IF (IDM.GT.MDC) IDM = IDM - MDC
                  IDP = IDC + 1
                  IF (IDP.LT.1) IDP = IDP + MDC
                  IF (IDP.GT.MDC) IDP = IDP - MDC
                  S1   = SPCSIG(ISC)
                  IF (ISC.EQ.1) THEN
                     S2   = 0.
                     ACT2 = 0.
                  ELSE
                     S2   = SPCSIG(ISC-1)
                     ACT2 = AC2(IDC,ISC-1,IGP)
                  ENDIF
                  IF (ISC.EQ.MSC) THEN
                     S3   = 0.
                     ACT3 = 0.
                  ELSE
                     S3   = SPCSIG(ISC+1)
                     ACT3 = AC2(IDC,ISC+1,IGP)
                  ENDIF
                  IF (.NOT.FULCIR .AND. IDC.EQ.1) THEN
                     ACT4 = 0.
                  ELSE
                     ACT4 = AC2(IDM,ISC,IGP)
                  ENDIF
                  IF (.NOT.FULCIR .AND. IDC.EQ.MDC) THEN
                     ACT5 = 0.
                  ELSE
                     ACT5 = AC2(IDP,ISC,IGP)
                  ENDIF

                  ACONTR = SDSDD* (TRAC0(IDC,ISC,1) + TRAC1(IDC,ISC,1)*ACT1)
                  ATRANSP(1) = ATRANSP(1) + ABS(ACONTR)
                  IF (WANT_RADS) ARADSTR = ARADSTR - ACONTR

                  ACONTR = SDSDD* (TRAC0(IDC,ISC,2)      + &
                     TRAC1(IDC,ISC,2)*ACT1 + &
                     IMATLA(IDC,ISC) *ACT4 + &
                     IMATUA(IDC,ISC) *ACT5 )
                  ATRANSP(2) = ATRANSP(2) + ABS(ACONTR)
                  IF (WANT_RADS) ARADSTR = ARADSTR - ACONTR

                  ACONTR = DSDD * (TRAC0(IDC,ISC,3)           + &
                     TRAC1(IDC,ISC,3)* S1 *ACT1 + &
                     IMAT5L(IDC,ISC) * S2 *ACT2 + &
                     IMAT6U(IDC,ISC) * S3 *ACT3 )
                  ATRANSP(3) = ATRANSP(3) + ABS(ACONTR)
                  IF (WANT_RADS) ARADSTR = ARADSTR - ACONTR
               ENDIF

               IF (WANT_RADS) ARADSTR = ABS(ARADSTR)
            ENDIF
         end do
      end do
   END IF

   DSXWCP(IGP) = DSXWCP(IGP) + ADISSIP(1) ! whitecappin
   DSXSRF(IGP) = DSXSRF(IGP) + ADISSIP(2) ! surf break
   DSXBOT(IGP) = DSXBOT(IGP) + ADISSIP(3) ! bottom fric
   DSXSWL(IGP) = DSXSWL(IGP) + ADISSIP(4) ! swell dissi
   DSXVEG(IGP) = DSXVEG(IGP) + ADISSIP(5) ! vegetation
   DSXTUR(IGP) = DSXTUR(IGP) + ADISSIP(6) ! turbulence
   DSXMUD(IGP) = DSXMUD(IGP) + ADISSIP(7) ! mud dissip
   DSXICE(IGP) = DSXICE(IGP) + ADISSIP(8) ! ice dissip

   DISSXY(IGP) = DISSXY(IGP) + SUM(ADISSIP) ! total dissi

   GSXWND(IGP) = GSXWND(IGP) + AGENERT(1) ! wind input
   GENRXY(IGP) = GENRXY(IGP) + SUM(AGENERT) ! total gener

   RSXQUA(IGP) = RSXQUA(IGP) + AREDIST(1) ! quadruplets
   RSXTRI(IGP) = RSXTRI(IGP) + AREDIST(2) ! triads
   RSXBRA(IGP) = RSXBRA(IGP) + AREDIST(3) ! Bragg scatt
   RSXSQC(IGP) = RSXSQC(IGP) + AREDIST(4) ! QC scatteri
   REDSXY(IGP) = REDSXY(IGP) + SUM(AREDIST) ! total redis

   TSXGEO(IGP) = TSXGEO(IGP) + ATRANSP(1) ! xy-propagat
   TSXSPT(IGP) = TSXSPT(IGP) + ATRANSP(2) ! theta-propa
   TSXSPS(IGP) = TSXSPS(IGP) + ATRANSP(3) ! sigma-propa
   TRANXY(IGP) = TRANXY(IGP) + SUM(ATRANSP) ! total propa

!       energy transfer between waves and currents due to radiation stress, see page 439 of
!       the ICCE paper of Holthuijsen, L.H., Zijlema, M. and Van der Ham, P.J. (2009)
!       Wave physics in a tidal inlet, in: J.M. Smith (Ed.), Proc. 31st Int. Conf. on Coast. Engng.,
!       ASCE, World Scientific Publishing, Singapore, pp. 437-448

   RADSXY(IGP) = RADSXY(IGP) + ARADSTR

!     IMATLA, IMATUA, IMAT5L and IMAT6U are not cleared here: ACTION and
!     SwanTranspAc clear them at the next point, before they are filled.

   RETURN
end subroutine ADDDIS

!****************************************************************

SUBROUTINE SWFLXD (CAD   , IMATLA, IMATDA, IMATUA, IMATRA, &
   AC2   , DD    , ANYBIN, LEAKC1, WINDOW, &
   st_kc1, st_n, TESTFL)

!****************************************************************

   USE swan_service_interfaces, ONLY: STRACE
   USE swan_numerics
   USE swan_computational_grid
   USE swan_spectral_grid
   USE swan_diagnostics_level
   USE swan_io_units

   IMPLICIT NONE(TYPE, EXTERNAL)

!  Stencil point and width passed explicitly by ACTION/SwanTranspAc.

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
!  0. Authors
!
!     40.23: Marcel Zijlema
!     40.41: Marcel Zijlema
!
!  1. Updates
!
!     40.23, Nov. 02: New subroutine
!     40.41, Oct. 04: common blocks replaced by modules, include files removed
!
!  2. Purpose
!
!     computation of @[CAD AC2]/@D by means of flux-limiting
!
!  3. Method
!
!     Discretization is based on flux-limiting and is regarded
!     as the sum of first order upwind scheme and anti-diffusive
!     parts containing the PL-kappa slope limiter
!
!  4. Argument variables
!
!     AC2         action density
!     ANYBIN      logical: indicate whether current bin is selected
!     CAD         wave transport velocity in D-direction
!     DD          width of spectral direction band
!     IMATDA      coefficients of diagonal of matrix
!     IMATLA      coefficients of lower diagonal of matrix
!     IMATRA      coefficients of right hand side
!     IMATUA      coefficients of upper diagonal of matrix
!     LEAKC1      leak coefficient
!     ST_KC1      index of the grid point in the computational grid
!     ST_N        number of points in the stencil (last dimension of CAD)
!     WINDOW      spectral window of the grid point: frequency dependent
!                 counters in directional space (IDCMIN, IDCMAX) and the
!                 maximum frequency counter in a sweep (ISSTOP)

!     TESTFL : whether the grid point is a test point
   LOGICAL, INTENT(IN) :: TESTFL
   INTEGER, INTENT(IN) :: st_kc1, st_n
   TYPE(spectral_window_t), INTENT(IN) :: WINDOW
   REAL    DD
   REAL    AC2(MDC,MSC,MCGRD), &
      CAD(MDC,MSC,st_n), &
      IMATLA(MDC,MSC)   , &
      IMATDA(MDC,MSC)   , &
      IMATUA(MDC,MSC)   , &
      IMATRA(MDC,MSC)   , &
      LEAKC1(MDC,MSC)
   LOGICAL ANYBIN(MDC,MSC)

!  6. Local variables
!
!     ACM   :     lower action
!     ACP   :     upper action
!     ACT0  :     action in centroid (=ID)
!     ACT1  :     action in lower node (=ID-1)
!     ACT2  :     action in upper node (=ID+1)
!     ACT3  :     action in 2 points away from centre (=ID+2)
!     BINM  :     indicate whether lower bin is selected
!     BINP  :     indicate whether upper bin is selected
!     CADM  :     lower wave transport velocity
!     CADP  :     upper wave transport velocity
!     CAN   :     negative wave transport velocity
!     CAP   :     positive wave transport velocity
!     CAV   :     averaged wave transport velocity; may be
!                 regarded as flux velocity
!     DDI   :     inverse of width of spectral direction band
!     DFCOR :     auxiliary real containing anti-diffusive parts
!                 to be regarded as defect correction
!     FACT  :     auxiliary factor
!     ID    :     counter
!     IDDUM :     loop counter
!     IDM   :     index of point ID-1
!     IDP   :     index of point ID+1
!     IENT  :     number of entries
!     IS    :     loop counter
!     RAN   :     ratio of consecutive gradients i.c. negative velocity
!     RAP   :     ratio of consecutive gradients i.c. positive velocity
!     XKAP  :     control parameter meant for the kappa-scheme
!     XLIMN :     flux-limiter i.c. negative velocity
!     XLIMP :     flux-limiter i.c. positive velocity

   INTEGER, SAVE :: IENT = 0
   INTEGER ID, IDM, IDP, IDDUM, IS
   REAL    ACM, ACP, ACT0, ACT1, ACT2, ACT3, CADM, CADP, &
      CAN, CAP, CAV, DDI, DFCOR, FACT, RAN, RAP, XKAP, &
      XLIMN, XLIMP
   LOGICAL BINM, BINP

!  8. Subroutines used
!
!     STRACE           Tracing routine for debugging
!
!  9. Subroutines calling
!
!     ACTION (in SWANCOM1)
!
! 12. Structure
!
!     For every S and D-direction in direction of sweep do
!
!        Compute the derivative in D-direction and
!        store the results of this calculation in the
!        arrays IMATDA, IMATLA, IMATUA and IMATRA
!
! 13. Source text

   IF (LTRACE) CALL STRACE (IENT,'SWFLXD')

   DDI  = 1./DD
   XKAP = PNUMS(PNUMS_CDD)

   do IS = 1, WINDOW%ISSTOP

      do IDDUM = WINDOW%IDCMIN(IS), WINDOW%IDCMAX(IS)
         ID = IDDUM
         IF (ID.LT.1) ID = ID + MDC
         IF (ID.GT.MDC) ID = ID - MDC

         IF ( ANYBIN(ID,IS) ) THEN

            IF ( IDDUM.EQ.WINDOW%IDCMIN(IS) ) THEN

               IF ( FULCIR .OR. ID.GT.1 ) THEN
                  IDM  = MOD (IDDUM-2+MDC, MDC) + 1
                  CADM = CAD(IDM,IS,1)
                  BINM = ANYBIN(IDM,IS)
                  IF (.NOT.BINM) ACM = AC2(IDM,IS,st_kc1)
               ELSE
                  IDM  = 0
                  CADM = CAD(ID,IS,1)
                  BINM = .FALSE.
                  ACM  = 0.
               END IF

               CAV = 0.5*(CAD(ID,IS,1) + CADM)
               CAP = 0.5*(CAV + ABS(CAV))
               CAN = 0.5*(CAV - ABS(CAV))

               IF ( FULCIR .OR. ID.GT.1 ) THEN
                  ACT0 = AC2(MOD(IDDUM-2+MDC,MDC)+1,IS,st_kc1)
               ELSE
                  ACT0 = 0.
               END IF
               IF ( FULCIR .OR. ID.GT.2 ) THEN
                  ACT1 = AC2(MOD(IDDUM-3+MDC,MDC)+1,IS,st_kc1)
               ELSE
                  ACT1 = 0.
               END IF
               ACT2 = AC2(ID,IS,st_kc1)
               IF ( FULCIR .OR. ID.LT.MDC ) THEN
                  ACT3 = AC2(MOD(IDDUM+MDC,MDC)+1,IS,st_kc1)
               ELSE
                  ACT3 = 0.
               END IF

               RAP = (ACT2-ACT0+1.E-12)/(ACT0-ACT1+1.E-12)
               RAN = (ACT2-ACT0+1.E-12)/(ACT3-ACT2+1.E-12)

               FACT  = MIN( 2., 0.5*(1.+XKAP)*RAP + 0.5*(1.-XKAP) )
               XLIMP = MAX( 0., MIN(2.*RAP,FACT) )

               FACT  = MIN( 2., 0.5*(1.+XKAP)*RAN + 0.5*(1.-XKAP) )
               XLIMN = MAX( 0., MIN(2.*RAN,FACT) )

               DFCOR = 0.5*(CAP*XLIMP*(ACT0 - ACT1) - &
                  CAN*XLIMN*(ACT3 - ACT2))

               IF ( .NOT.BINM ) THEN
                  IMATDA(ID,IS) = IMATDA(ID,IS) - DDI * CAN
                  IMATRA(ID,IS) = IMATRA(ID,IS) + DDI * CAP * ACM
                  IF (IDM.NE.0) &
                     IMATRA(ID,IS) = IMATRA(ID,IS) + DDI * DFCOR
               END IF

               IF ( IDM.EQ.0 ) LEAKC1(ID,IS) = -CAN

            END IF

            IF ( FULCIR .OR. ID.LT.MDC ) THEN
               IDP  = MOD (IDDUM+MDC, MDC) + 1
               CADP = CAD(IDP,IS,1)
               BINP = ANYBIN(IDP,IS)
               IF (.NOT.BINP) ACP = AC2(IDP,IS,st_kc1)
            ELSE
               IDP  = 0
               CADP = CAD(ID,IS,1)
               BINP = .FALSE.
               ACP  = 0.
            END IF

            CAV = 0.5*(CAD(ID,IS,1) + CADP)
            CAP = 0.5*(CAV + ABS(CAV))
            CAN = 0.5*(CAV - ABS(CAV))

            ACT0 = AC2(ID,IS,st_kc1)
            IF ( FULCIR .OR. ID.GT.1 ) THEN
               ACT1 = AC2(MOD(IDDUM-2+MDC,MDC)+1,IS,st_kc1)
            ELSE
               ACT1 = 0.
            END IF
            IF ( FULCIR .OR. ID.LT.MDC ) THEN
               ACT2 = AC2(MOD(IDDUM+MDC,MDC)+1,IS,st_kc1)
            ELSE
               ACT2 = 0.
            END IF
            IF ( FULCIR .OR. ID.LT.MDC-1 ) THEN
               ACT3 = AC2(MOD(IDDUM+1+MDC,MDC)+1,IS,st_kc1)
            ELSE
               ACT3 = 0.
            END IF

            RAP = (ACT2-ACT0+1.E-12)/(ACT0-ACT1+1.E-12)
            RAN = (ACT2-ACT0+1.E-12)/(ACT3-ACT2+1.E-12)

            FACT  = MIN( 2., 0.5*(1.+XKAP)*RAP + 0.5*(1.-XKAP) )
            XLIMP = MAX( 0., MIN(2.*RAP,FACT) )

            FACT  = MIN( 2., 0.5*(1.+XKAP)*RAN + 0.5*(1.-XKAP) )
            XLIMN = MAX( 0., MIN(2.*RAN,FACT) )

            DFCOR = 0.5*(CAP*XLIMP*(ACT0-ACT1)-CAN*XLIMN*(ACT3-ACT2))

            IF ( BINP ) THEN
               IMATDA(ID ,IS) = IMATDA(ID ,IS) + DDI * CAP
               IMATUA(ID ,IS) = IMATUA(ID ,IS) + DDI * CAN
               IMATDA(IDP,IS) = IMATDA(IDP,IS) - DDI * CAN
               IMATLA(IDP,IS) = IMATLA(IDP,IS) - DDI * CAP
               IMATRA(ID ,IS) = IMATRA(ID ,IS) - DDI * DFCOR
               IMATRA(IDP,IS) = IMATRA(IDP,IS) + DDI * DFCOR
            ELSE
               IMATDA(ID,IS) = IMATDA(ID,IS) + DDI * CAP
               IMATRA(ID,IS) = IMATRA(ID,IS) - DDI * CAN * ACP
               IF (IDP.NE.0) &
                  IMATRA(ID,IS) = IMATRA(ID,IS) - DDI * DFCOR
            END IF

            IF ( IDP.EQ.0 ) LEAKC1(ID,IS) = CAP

         END IF

      end do
   end do

!     --- test output

   IF ( TESTFL .AND. ITEST.GE.80 ) THEN
      WRITE(PRINTF,"(' SWFLXD: POINT  ISSTOP  :',2I5)") st_kc1, WINDOW%ISSTOP
      WRITE(PRINTF,"(' SWFLXD: CDD            :',E12.4)") PNUMS(PNUMS_CDD)
      WRITE(PRINTF,*)
      WRITE(PRINTF,*) ' matrix coefficients in SWFLXD'
      WRITE(PRINTF,*)
      WRITE(PRINTF,*) &
         '   IS ID      IMATLA      IMATDA      IMATUA      IMATRA     CAD'
      DO IS = 1, WINDOW%ISSTOP
         DO IDDUM = WINDOW%IDCMIN(IS), WINDOW%IDCMAX(IS)
            ID = IDDUM
            IF (ID.LT.1) ID = ID + MDC
            IF (ID.GT.MDC) ID = ID - MDC
            WRITE(PRINTF,"(1X,2I4,4X,4E12.4,E10.2)") IS, ID, IMATLA(ID,IS),IMATDA(ID,IS), &
               IMATUA(ID,IS),IMATRA(ID,IS),CAD(ID,IS,1)
         END DO
      END DO
   END IF

   RETURN
end subroutine SWFLXD
!****************************************************************

SUBROUTINE DIFPAR( AC2   , SPCSIG, KGRPNT, DEP2  , DIFFR , &
   CROSS , XCGRID, YCGRID, XYTST )

!****************************************************************

   USE swan_service_interfaces, ONLY: STRACE, EQREAL, STPNOW
   USE swan_sweep_exchange_backend, ONLY: exchange_swan_field
   USE swan_wave_physics, ONLY: KSCIP1
   USE swan_coordinate_offset
   USE swan_computational_grid_kind
   USE swan_physics_selection
   USE swan_numerics
   USE swan_physical_settings
   USE swan_computational_grid
   USE swan_spectral_grid
   USE swan_math_constants
   USE swan_test_output
   USE swan_spherical_geometry
   USE swan_diagnostics_level
   USE swan_io_units
   USE M_PARALL

   IMPLICIT NONE(TYPE, EXTERNAL)

!   --|-----------------------------------------------------------|--
!     | Delft University of Technology                            |
!     | Faculty of Civil Engineering and Geosciences              |
!     | Environmental Fluid Mechanics Section                     |
!     | P.O. Box 5048, 2600 GA  Delft, The Netherlands            |
!     |                                                           |
!     | Programmers: The SWAN team                                |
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
!  0. Authors
!
!     40.21: Agnieszka Herman, Nico Booij
!     40.41: Marcel Zijlema
!     40.68: Marcel Zijlema
!
!  1. Updates
!
!     40.21, Aug. 01: New subroutine
!     40.41, Mar. 04: parallelization of diffraction
!     40.41, Oct. 04: common blocks replaced by modules, include files removed
!     40.68, Aug. 07: extension to spherical coordinates
!
!  2. Purpose
!
!     Computes diffraction parameter and its derivatives
!
!  3. Method
!
!     Parameters governing smoothing of the energy field.
!
!     Effectively, E(i,j) = (1-4*alpha) * E(i,j) +
!                           alpha * (E(i-1,j)+E(i+1,j)+E(i,j-1)+E(i,j+1))
!
!     Parameters governing numerical computation of diffraction
!     coefficient and its spatial derivatives:
!
!     diffr%param=SQRT(1+delta)
!
!     Near land and obstacles derivatives are assumed to be zero
!
!  4. Argument variables
!
!     AC2         action density
!     CROSS       integer array indicating obstacle crossing
!                 (0=no, 1=yes)
!     DEP2        current total depth
!     DIFFR       diffraction parameter and its x- and y-derivatives in
!                 each grid point, computed here
!     KGRPNT      indirect address for grid points
!     SPCSIG      relative frequencies in sigma-space
!     XCGRID      x-coordinate of computational grid
!     YCGRID      y-coordinate of computational grid
!     XYTST       grid indices of test points

   TYPE(diffraction_state_t), INTENT(INOUT) :: DIFFR
   INTEGER, INTENT(IN)    :: KGRPNT(MXC,MYC)
   REAL   , INTENT(IN)    :: SPCSIG(MSC)
   REAL   , INTENT(INOUT) :: AC2(MDC,MSC,MCGRD)
   REAL   , INTENT(IN)    :: DEP2(MCGRD)
   INTEGER, INTENT(IN)    :: CROSS(2,MCGRD)
   REAL   , INTENT(IN)    :: XCGRID(MXC,MYC)
   REAL   , INTENT(IN)    :: YCGRID(MXC,MYC)
   INTEGER, INTENT(IN)    :: XYTST(*)

!  6. Local variables
!
!     IENT  :     number of entries
!     IX1   :     lower index in x-direction
!     IX2   :     upper index in x-direction
!     IY1   :     lower index in y-direction
!     IY2   :     upper index in y-direction
!     NOOBST:     indicates obstacles in the model (FALSE) or not (TRUE)

   INTEGER, SAVE :: IENT = 0
   INTEGER           :: IS, ISM
   INTEGER           :: IX, IY, IND, INDL, INDR, INDB, INDT
   INTEGER           :: IX1, IX2, IY1, IY2, IXB, IXE, IYB, IYE
   INTEGER           :: MXCL, MYCL, IXX, IYY, IXXL, IXXR, IYYB, IYYT
   REAL              :: CETAIL, PPTAIL, CKTAIL
   REAL              :: ETOT, EKTOTL, ECGTOT, TMP
   REAL              :: EAD, TMP_X, TMP_Y, CSLAT
   REAL              :: DXLOC, DYLOC
   REAL, ALLOCATABLE :: KLOC(:), CGLOC(:)
   REAL, ALLOCATABLE :: EN(:), LAPE(:), DENOM(:), K(:), CG(:)
   REAL, ALLOCATABLE :: ENTMP(:,:)
   LOGICAL           :: NOOBST

!  8. Subroutines used
!
!     EQREAL           logical function, true if arguments are equal
!     KSCIP1           calculates wave number and group velocity
!     STPNOW           Logical indicating whether program must
!                      terminated or not
!     STRACE           Tracing routine for debugging
!     exchange_swan_field exchanges some data at subdomain boundaries

!  9. Subroutines calling
!
!     ---
!
! 10. Error messages
!
!     ---
!
! 11. Remarks
!
!     ---
!
! 12. Structure
!
!     ---
!
! 13. Source text

   IF (LTRACE) CALL STRACE (IENT,'DIFPAR')

!     --- allocate arrays
   ALLOCATE (KLOC(1:MSC), CGLOC(1:MSC))
   ALLOCATE (EN(1:MCGRD), LAPE(1:MCGRD), DENOM(1:MCGRD))
   ALLOCATE (K(1:MCGRD), CG(1:MCGRD))

!     --- determine bounds of own subdomain

   IX1 = 1
   IF (.NOT.LMXF) IX1 = 1+IHALOX
   IX2 = MXC
   IF (.NOT.LMXL) IX2 = MXC-IHALOX
   IY1 = 1
   IF (.NOT.LMYF) IY1 = 1+IHALOY
   IY2 = MYC
   IF (.NOT.LMYL) IY2 = MYC-IHALOY
   MXCL = IX2 - IX1 + 1
   MYCL = IY2 - IY1 + 1
   ALLOCATE (ENTMP(0:MXCL+1,0:MYCL+1))

   K (1) = 10.
   CG(1) = 0.
   EN(1) = 0.

!     --- compute total energy and mean wave number
!         in each computational grid point

   TMP = -1.
   DO IND = 2, MCGRD
      IF (DEP2(IND).GE.DEPMIN) THEN
!           --- compute Cg and wave number for all spectral frequencies
!               reusing the previous point's dispersion when depth is unchanged
         IF (DEP2(IND).NE.TMP) THEN
            CALL KSCIP1( MSC, SPCSIG, DEP2(IND), KLOC, CGLOC )
            TMP = DEP2(IND)
         END IF
         ETOT   = 0.
         EKTOTL = 0.
         ECGTOT = 0.
         DO IS = 1, MSC
!              --- integrate energy density over directions
            EAD = SUM(AC2(:,IS,IND)) * DDIR * SPCSIG(IS)**2
            ETOT   = ETOT   + EAD
            EKTOTL = EKTOTL + KLOC (IS) * EAD
            ECGTOT = ECGTOT + CGLOC(IS) * EAD
         END DO
         ETOT   = FRINTF * ETOT
         EKTOTL = FRINTF * EKTOTL
         ECGTOT = FRINTF * ECGTOT
         IF (MSC .GT. 3) THEN
            PPTAIL = PWTAIL(1) - 1.
            CETAIL = 1. / (PPTAIL * (1. + PPTAIL * (FRINTH-1.)))
            PPTAIL = PWTAIL(1) - 1. - 2.
            CKTAIL = 1. / (PPTAIL * (1. + PPTAIL * (FRINTH-1.)))
            ETOT   = ETOT   + CETAIL * EAD
            EKTOTL = EKTOTL + CKTAIL * EAD
            ECGTOT = ECGTOT + CKTAIL * EAD
         END IF
         IF (ETOT.LE.0.) THEN
            K (IND) = 10.
            CG(IND) = 0.
            EN(IND) = 0.
         ELSE
            K (IND) = EKTOTL / ETOT
            CG(IND) = ECGTOT / ETOT
            EN(IND) = MAX(ETOT,1.E-8)
         END IF
      ELSE
         K (IND) = 10.
         CG(IND) = 0.
         EN(IND) = 0.
      END IF
   END DO

!     --- apply a smoothing filter to the energy field

   DO ISM = 1, INT(PDIFFR(2))
      IXB = MAX(IX1-1,1  )
      IXE = MIN(IX2+1,MXC)
      IYB = MAX(IY1-1,1  )
      IYE = MIN(IY2+1,MYC)
      ENTMP = 0.
      DO IX= IXB, IXE
         DO IY = IYB, IYE
            ENTMP(IX-IX1+1,IY-IY1+1) = EN(KGRPNT(IX,IY))
         END DO
      END DO
      DO IX= 1, MXCL
         DO IY = 1, MYCL
            IXX  = IX + IX1 - 1
            IYY  = IY + IY1 - 1
            IXXL = MAX(IXX-1,1  )
            IXXR = MIN(IXX+1,MXC)
            IYYB = MAX(IYY-1,1  )
            IYYT = MIN(IYY+1,MYC)
            IND  = KGRPNT(IXX ,IYY )
            INDL = KGRPNT(IXXL,IYY )
            INDR = KGRPNT(IXXR,IYY )
            INDB = KGRPNT(IXX ,IYYB)
            INDT = KGRPNT(IXX ,IYYT)
            TMP = PDIFFR(1)
            IF (NUMOBS.EQ.0) THEN
               NOOBST=.TRUE.
            ELSE IF (CROSS(1,IND).EQ.0) THEN
               NOOBST=.TRUE.
            ELSE
               NOOBST=.FALSE.
            END IF
            IF (NOOBST &
               .AND. DEP2(IND ) .GT. DEPMIN &
               .AND. DEP2(INDL) .GT. DEPMIN &
               .AND. (.NOT.LMXF.OR.IX.NE.1) &
               .AND. (.NOT.LMYF.OR.IY.NE.1) ) THEN
               EN(IND) = ENTMP(IX,IY) - &
                  TMP*(ENTMP(IX,IY)-ENTMP(IX-1,IY))
            END IF
            IF (NUMOBS.EQ.0) THEN
               NOOBST=.TRUE.
            ELSE IF (CROSS(1,INDR).EQ.0) THEN
               NOOBST=.TRUE.
            ELSE
               NOOBST=.FALSE.
            END IF
            IF (NOOBST &
               .AND. DEP2(IND ) .GT. DEPMIN &
               .AND. DEP2(INDR) .GT. DEPMIN &
               .AND. (.NOT.LMXL.OR.IX.NE.MXCL) &
               .AND. (.NOT.LMYF.OR.IY.NE.1   ) ) THEN
               EN(IND) = EN(IND) - TMP*(ENTMP(IX,IY)-ENTMP(IX+1,IY))
            END IF
            IF (NUMOBS.EQ.0) THEN
               NOOBST=.TRUE.
            ELSE IF (CROSS(2,IND).EQ.0) THEN
               NOOBST=.TRUE.
            ELSE
               NOOBST=.FALSE.
            END IF
            IF (NOOBST &
               .AND. DEP2(IND ) .GT. DEPMIN &
               .AND. DEP2(INDB) .GT. DEPMIN &
               .AND. (.NOT.LMYF.OR.IY.NE.1) &
               .AND. (.NOT.LMXF.OR.IX.NE.1) ) THEN
               EN(IND) = EN(IND) - TMP*(ENTMP(IX,IY)-ENTMP(IX,IY-1))
            END IF
            IF (NUMOBS.EQ.0) THEN
               NOOBST=.TRUE.
            ELSE IF (CROSS(2,INDT).EQ.0) THEN
               NOOBST=.TRUE.
            ELSE
               NOOBST=.FALSE.
            END IF
            IF (NOOBST &
               .AND. DEP2(IND ) .GT. DEPMIN &
               .AND. DEP2(INDT) .GT. DEPMIN &
               .AND. (.NOT.LMYL.OR.IY.NE.MYCL) &
               .AND. (.NOT.LMXF.OR.IX.NE.1   ) ) THEN
               EN(IND) = EN(IND) - TMP*(ENTMP(IX,IY)-ENTMP(IX,IY+1))
            END IF
         END DO
      END DO
      CALL exchange_swan_field(EN,KGRPNT)
      IF (STPNOW()) RETURN
   END DO

!     --- transform energy density into wave amplitude
   EN(1:MCGRD) = SQRT(MAX(EN(1:MCGRD),0.))

!     --- compute Laplacian of SQRT(energy) in each computational grid point
!
!     --- initially, set all values to zero
   DENOM(1:MCGRD) = 0.
   LAPE (1:MCGRD) = 0.
   diffr%dpardx(1:MCGRD) = 0.
   diffr%dpardy(1:MCGRD) = 0.

!     --- loop over all X-connections
   DO IX = MAX(IX1,2), MIN(IX2+1,MXC)
      DO IY = IY1, IY2
         IND  = KGRPNT(IX  ,IY)
         INDL = KGRPNT(IX-1,IY)
         IF (NUMOBS.EQ.0) THEN
            NOOBST=.TRUE.
         ELSE IF (CROSS(1,IND).EQ.0) THEN
            NOOBST=.TRUE.
         ELSE
            NOOBST=.FALSE.
         END IF
         IF (NOOBST &
            .AND.DEP2(IND ).GT.DEPMIN &
            .AND.DEP2(INDL).GT.DEPMIN) THEN
            IF ( OPTG.EQ.1 ) THEN
               DXLOC = DX
               DYLOC = DY
            ELSE IF ( OPTG.EQ.3 ) THEN
               DXLOC = XCGRID(IX,IY) - XCGRID(IX-1,IY)
               IF (LMYF .AND. IY.EQ.1) THEN
                  DYLOC = YCGRID(IX,IY+1) - YCGRID(IX,IY)
               ELSE IF (LMYL .AND. IY.EQ.MYC) THEN
                  DYLOC = YCGRID(IX,IY) - YCGRID(IX,IY-1)
               ELSE
                  DYLOC = 0.5*( YCGRID(IX,IY+1) - &
                     YCGRID(IX,IY-1) )
               END IF
            END IF
            IF ( KSPHER.GT.0 ) THEN
               CSLAT = COS(DEGRAD*(YOFFS+YCGRID(IX,IY)))
               DXLOC = DXLOC * LENDEG * CSLAT
               DYLOC = DYLOC * LENDEG
            ENDIF
            DXLOC = ABS(DXLOC)
            DYLOC = ABS(DYLOC)
            IF (EQREAL(DXLOC,0.)) DXLOC = 0.01
            IF (EQREAL(DYLOC,0.)) DYLOC = 0.01
            TMP = 0.5*(CG(INDL)/K(INDL)+CG(IND)/K(IND)) * &
               DYLOC * (EN(IND)-EN(INDL)) / DXLOC
            EAD = DXLOC * DYLOC * EN(IND)*CG(IND)*K(IND)
            LAPE (INDL) = LAPE (INDL) + TMP
            LAPE (IND ) = LAPE (IND ) - TMP
            DENOM(IND ) = DENOM(IND ) + EAD
         END IF
      END DO
   END DO

!     --- loop over all Y-connections
   DO IX = IX1, IX2
      DO IY = MAX(IY1,2), MIN(IY2+1,MYC)
         IND  = KGRPNT(IX,IY  )
         INDB = KGRPNT(IX,IY-1)
         IF (NUMOBS.EQ.0) THEN
            NOOBST=.TRUE.
         ELSE IF (CROSS(2,IND).EQ.0) THEN
            NOOBST=.TRUE.
         ELSE
            NOOBST=.FALSE.
         END IF
         IF (NOOBST &
            .AND.DEP2(IND ).GT.DEPMIN &
            .AND.DEP2(INDB).GT.DEPMIN) THEN
            IF ( OPTG.EQ.1 ) THEN
               DXLOC = DX
               DYLOC = DY
            ELSE IF ( OPTG.EQ.3 ) THEN
               DYLOC = YCGRID(IX,IY) - YCGRID(IX,IY-1)
               IF (LMXF .AND. IX.EQ.1) THEN
                  DXLOC = XCGRID(IX+1,IY) - XCGRID(IX,IY)
               ELSE IF (LMXL .AND. IX.EQ.MXC) THEN
                  DXLOC = XCGRID(IX,IY) - XCGRID(IX-1,IY)
               ELSE
                  DXLOC = 0.5*( XCGRID(IX+1,IY) - &
                     XCGRID(IX-1,IY) )
               END IF
            END IF
            IF ( KSPHER.GT.0 ) THEN
               CSLAT = COS(DEGRAD*(YOFFS+YCGRID(IX,IY)))
               DXLOC = DXLOC * LENDEG * CSLAT
               DYLOC = DYLOC * LENDEG
            ENDIF
            DXLOC = ABS(DXLOC)
            DYLOC = ABS(DYLOC)
            IF (EQREAL(DXLOC,0.)) DXLOC = 0.01
            IF (EQREAL(DYLOC,0.)) DYLOC = 0.01
            TMP = 0.5*(CG(INDB)/K(INDB)+CG(IND)/K(IND)) * &
               DXLOC * (EN(IND)-EN(INDB)) / DYLOC
            EAD = DXLOC * DYLOC * EN(IND)*CG(IND)*K(IND)
            LAPE (INDB) = LAPE (INDB) + TMP
            LAPE (IND ) = LAPE (IND ) - TMP
            DENOM(IND ) = DENOM(IND ) + EAD
         END IF
      END DO
   END DO

!     --- calculate the diffraction coefficient

   DO IND = 1, MCGRD
      IF ( DENOM(IND).GT.0.0 ) THEN
         TMP = 2.*LAPE(IND)/DENOM(IND)
      ELSE
         TMP = 0.
      END IF
      IF (TMP.LT.-1.) THEN
         diffr%param(IND) = 0.
      ELSE
         diffr%param(IND) = SQRT(1.+TMP)
      END IF
   END DO
   CALL exchange_swan_field(diffr%param(:),KGRPNT)
   IF (STPNOW()) RETURN

!     --- calculate spatial derivatives of diffr%param
!
!     --- loop over all X-connections
   DO IX = MAX(IX1,2), MIN(IX2,MXC-1)
      DO IY = IY1, IY2
         IND  = KGRPNT(IX  ,IY)
         INDL = KGRPNT(IX-1,IY)
         INDR = KGRPNT(IX+1,IY)
         IF (NUMOBS.EQ.0) THEN
            NOOBST=.TRUE.
         ELSE IF (CROSS(1,IND).EQ.0) THEN
            NOOBST=.TRUE.
         ELSE
            NOOBST=.FALSE.
         END IF
         IF (NOOBST &
            .AND. DEP2(IND ).GT.DEPMIN &
            .AND. DEP2(INDL).GT.DEPMIN &
            .AND. DEP2(INDR).GT.DEPMIN) THEN
            IF ( OPTG.EQ.1 ) THEN
               DXLOC = DX
            ELSE IF ( OPTG.EQ.3 ) THEN
               DXLOC = 0.5*(XCGRID(IX+1,IY)-XCGRID(IX-1,IY))
            END IF
            IF ( KSPHER.GT.0 ) THEN
               CSLAT = COS(DEGRAD*(YOFFS+YCGRID(IX,IY)))
               DXLOC = DXLOC * LENDEG * CSLAT
            ENDIF
            DXLOC = ABS(DXLOC)
            IF (EQREAL(DXLOC,0.)) DXLOC=0.01
            TMP = (diffr%param(INDR) - diffr%param(INDL))/(2.*DXLOC)
            diffr%dpardx(IND) = diffr%dpardx(IND) + TMP
         END IF
      END DO
   END DO

!     --- loop over all Y-connections
   DO IX = IX1, IX2
      DO IY = MAX(IY1,2), MIN(IY2,MYC-1)
         IND  = KGRPNT(IX,IY  )
         INDB = KGRPNT(IX,IY-1)
         INDT = KGRPNT(IX,IY+1)
         IF (NUMOBS.EQ.0) THEN
            NOOBST=.TRUE.
         ELSE IF (CROSS(2,IND).EQ.0) THEN
            NOOBST=.TRUE.
         ELSE
            NOOBST=.FALSE.
         END IF
         IF (NOOBST &
            .AND. DEP2(IND ).GT.DEPMIN &
            .AND. DEP2(INDB).GT.DEPMIN &
            .AND. DEP2(INDT).GT.DEPMIN) THEN
            IF ( OPTG.EQ.1 ) THEN
               DYLOC = DY
            ELSE IF ( OPTG.EQ.3 ) THEN
               DYLOC = 0.5*(YCGRID(IX,IY+1)-YCGRID(IX,IY-1))
            END IF
            IF ( KSPHER.GT.0 ) DYLOC = DYLOC * LENDEG
            DYLOC = ABS(DYLOC)
            IF (EQREAL(DYLOC,0.)) DYLOC=0.01
            TMP = (diffr%param(INDT) - diffr%param(INDB))/(2.*DYLOC)
            diffr%dpardy(IND) = diffr%dpardy(IND) + TMP
         END IF
      END DO
   END DO

!     --- rotation over ALPC needed for non-standard orientation
!         of the computational grid

   IF ( OPTG.EQ.1 ) THEN
      DO IND = 1, MCGRD
         TMP_X = diffr%dpardx(IND)
         TMP_Y = diffr%dpardy(IND)
         diffr%dpardx(IND) = COSPC * TMP_X - SINPC * TMP_Y
         diffr%dpardy(IND) = SINPC * TMP_X + COSPC * TMP_Y
      END DO
   END IF

!     --- test output
   IF (NPTST .GT. 0) THEN
      WRITE (PRTEST, "(' test DIFPAR, IDIFFR=',I1, /, '     ampl        laplacian ', '     difpar      @/@x         @/@y')") IDIFFR
      DO IS = 1, NPTST
         IX  = XYTST(2*IS-1)
         IY  = XYTST(2*IS)
         IND = KGRPNT(IX,IY)
         WRITE (PRTEST, "(10(1X,E12.4))") EN(IND), LAPE(IND), &
            diffr%param(IND), &
            diffr%dpardx(IND), diffr%dpardy(IND)
      END DO
   END IF

!     --- deallocate arrays
   DEALLOCATE (KLOC, CGLOC)
   DEALLOCATE (EN, LAPE, DENOM, K, CG)
   DEALLOCATE (ENTMP)

!     End of subroutine DIFPAR
   RETURN
end subroutine DIFPAR

!****************************************************************
!
SUBROUTINE DIFPAR_IN_PARALLEL( AC2   , SPCSIG, KGRPNT, DEP2  , DIFFR , &
   CROSS , XCGRID, YCGRID, XYTST )
!
!****************************************************************
!
!     Parallel variant of DIFPAR called by all threads of SWCOMP's
!     persistent OpenMP team. Reuses persistent module workspace and
!     m_propcache dispersion tables; X- and Y-connection Laplacian loops
!     are parallelized over independent rows and columns so results are
!     bit-for-bit identical across all thread counts.

   USE swan_service_interfaces, ONLY: STRACE, EQREAL, STPNOW
   USE swan_sweep_exchange_backend, ONLY: exchange_swan_field
   USE swan_wave_physics, ONLY: KSCIP1
   USE m_propcache, ONLY: prop_cache_valid, prop_imud_cached, &
      prop_grav_cached, prop_kwave, prop_cgo, prop_dep
   USE swan_coordinate_offset
   USE swan_computational_grid_kind
   USE swan_physics_selection
   USE swan_numerics
   USE swan_physical_settings
   USE swan_computational_grid
   USE swan_spectral_grid
   USE swan_math_constants
   USE swan_test_output
   USE swan_spherical_geometry
   USE swan_diagnostics_level
   USE swan_io_units
   USE M_PARALL

   IMPLICIT NONE(TYPE, EXTERNAL)

   TYPE(diffraction_state_t), INTENT(INOUT) :: DIFFR
   INTEGER, INTENT(IN)    :: KGRPNT(MXC,MYC)
   REAL   , INTENT(IN)    :: SPCSIG(MSC)
   REAL   , INTENT(INOUT) :: AC2(MDC,MSC,MCGRD)
   REAL   , INTENT(IN)    :: DEP2(MCGRD)
   INTEGER, INTENT(IN)    :: CROSS(2,MCGRD)
   REAL   , INTENT(IN)    :: XCGRID(MXC,MYC)
   REAL   , INTENT(IN)    :: YCGRID(MXC,MYC)
   INTEGER, INTENT(IN)    :: XYTST(*)

   INTEGER, SAVE :: IENT = 0
   INTEGER :: IS, ID, ISM, IX, IY, IND, INDL, INDR, INDB, INDT
   INTEGER :: IX1, IX2, IY1, IY2, IXB, IXE, IYB, IYE
   INTEGER :: MXCL, MYCL, IXX, IYY, IXXL, IXXR, IYYB, IYYT
   REAL    :: CETAIL, PPTAIL, CKTAIL, SIG2_DD
   REAL    :: ETOT, EKTOTL, ECGTOT, TMP, ESUM
   REAL    :: EAD, TMP_X, TMP_Y, CSLAT, DXLOC, DYLOC, D_PREV
   REAL    :: KLOC(MSC), CGLOC(MSC)
   LOGICAL :: NOOBST, USE_PC, CACHE_HIT, HAS_TAIL, RESIZE_EN, RESIZE_ENTMP

   !$OMP MASTER
   IF (LTRACE) CALL STRACE (IENT,'DIFPAR')
   !$OMP END MASTER

   IX1 = 1
   IF (.NOT.LMXF) IX1 = 1+IHALOX
   IX2 = MXC
   IF (.NOT.LMXL) IX2 = MXC-IHALOX
   IY1 = 1
   IF (.NOT.LMYF) IY1 = 1+IHALOY
   IY2 = MYC
   IF (.NOT.LMYL) IY2 = MYC-IHALOY
   MXCL = IX2 - IX1 + 1
   MYCL = IY2 - IY1 + 1

   !$OMP MASTER
   RESIZE_EN = .NOT.ALLOCATED(difpar_en)
   IF (.NOT.RESIZE_EN) RESIZE_EN = SIZE(difpar_en).LT.MCGRD
   IF (RESIZE_EN) THEN
      IF (ALLOCATED(difpar_en)) DEALLOCATE(difpar_en, difpar_lape, difpar_denom, difpar_k, difpar_cg)
      ALLOCATE(difpar_en(MCGRD), difpar_lape(MCGRD), difpar_denom(MCGRD), &
         difpar_k(MCGRD), difpar_cg(MCGRD))
   END IF
   RESIZE_ENTMP = .NOT.ALLOCATED(difpar_entmp)
   IF (.NOT.RESIZE_ENTMP) THEN
      RESIZE_ENTMP = UBOUND(difpar_entmp,1).LT.MXCL+1 .OR. UBOUND(difpar_entmp,2).LT.MYCL+1
   END IF
   IF (RESIZE_ENTMP) THEN
      IF (ALLOCATED(difpar_entmp)) DEALLOCATE(difpar_entmp)
      ALLOCATE(difpar_entmp(0:MXCL+1, 0:MYCL+1))
   END IF
   difpar_k(1)  = 10.
   difpar_cg(1) = 0.
   difpar_en(1) = 0.
   !$OMP END MASTER
   !$OMP BARRIER

   USE_PC = prop_cache_valid .AND. IMUD.EQ.0 .AND. &
      prop_imud_cached.EQ.0 .AND. prop_grav_cached.EQ.GRAV .AND. &
      ALLOCATED(prop_kwave) .AND. ALLOCATED(prop_cgo) .AND. ALLOCATED(prop_dep)
   IF (USE_PC) THEN
      USE_PC = (SIZE(prop_kwave,1).EQ.MSC .AND. SIZE(prop_kwave,2).EQ.MCGRD .AND. &
         SIZE(prop_cgo,1).EQ.MSC .AND. SIZE(prop_cgo,2).EQ.MCGRD .AND. &
         SIZE(prop_dep).EQ.MCGRD)
   END IF

   HAS_TAIL = (MSC .GT. 3)
   IF (HAS_TAIL) THEN
      PPTAIL = PWTAIL(1) - 1.
      CETAIL = 1. / (PPTAIL * (1. + PPTAIL * (FRINTH-1.)))
      PPTAIL = PWTAIL(1) - 1. - 2.
      CKTAIL = 1. / (PPTAIL * (1. + PPTAIL * (FRINTH-1.)))
   END IF

   D_PREV = -1.
   !$OMP DO SCHEDULE(STATIC)
   DO IND = 2, MCGRD
      IF (DEP2(IND).GE.DEPMIN) THEN
         CACHE_HIT = .FALSE.
         IF (USE_PC) CACHE_HIT = (DEP2(IND).EQ.prop_dep(IND))
         EAD = 0.
         IF (CACHE_HIT) THEN
            ETOT   = 0.
            EKTOTL = 0.
            ECGTOT = 0.
            DO IS = 1, MSC
               ESUM = 0.
               !$OMP SIMD REDUCTION(+:ESUM)
               DO ID = 1, MDC
                  ESUM = ESUM + AC2(ID,IS,IND)
               END DO
               SIG2_DD = DDIR * SPCSIG(IS)**2
               EAD     = ESUM * SIG2_DD
               ETOT    = ETOT   + EAD
               EKTOTL  = EKTOTL + prop_kwave(IS,IND) * EAD
               ECGTOT  = ECGTOT + prop_cgo(IS,IND)   * EAD
            END DO
         ELSE
            IF (DEP2(IND).NE.D_PREV) THEN
               CALL KSCIP1( MSC, SPCSIG, DEP2(IND), KLOC, CGLOC )
               D_PREV = DEP2(IND)
            END IF
            ETOT   = 0.
            EKTOTL = 0.
            ECGTOT = 0.
            DO IS = 1, MSC
               ESUM = 0.
               !$OMP SIMD REDUCTION(+:ESUM)
               DO ID = 1, MDC
                  ESUM = ESUM + AC2(ID,IS,IND)
               END DO
               SIG2_DD = DDIR * SPCSIG(IS)**2
               EAD     = ESUM * SIG2_DD
               ETOT    = ETOT   + EAD
               EKTOTL  = EKTOTL + KLOC(IS)  * EAD
               ECGTOT  = ECGTOT + CGLOC(IS) * EAD
            END DO
         END IF
         ETOT   = FRINTF * ETOT
         EKTOTL = FRINTF * EKTOTL
         ECGTOT = FRINTF * ECGTOT
         IF (HAS_TAIL) THEN
            ETOT   = ETOT   + CETAIL * EAD
            EKTOTL = EKTOTL + CKTAIL * EAD
            ECGTOT = ECGTOT + CKTAIL * EAD
         END IF
         IF (ETOT.LE.0.) THEN
            difpar_k(IND)  = 10.
            difpar_cg(IND) = 0.
            difpar_en(IND) = 0.
         ELSE
            difpar_k(IND)  = EKTOTL / ETOT
            difpar_cg(IND) = ECGTOT / ETOT
            difpar_en(IND) = MAX(ETOT, 1.E-8)
         END IF
      ELSE
         difpar_k(IND)  = 10.
         difpar_cg(IND) = 0.
         difpar_en(IND) = 0.
      END IF
   END DO
   !$OMP END DO

!     --- smoothing filter on energy field
   IXB = MAX(IX1-1, 1)
   IXE = MIN(IX2+1, MXC)
   IYB = MAX(IY1-1, 1)
   IYE = MIN(IY2+1, MYC)
   TMP = PDIFFR(1)
   DO ISM = 1, INT(PDIFFR(2))
      !$OMP DO SCHEDULE(STATIC)
      DO IY = 0, MYCL+1
         difpar_entmp(0:MXCL+1, IY) = 0.
      END DO
      !$OMP END DO
      !$OMP DO SCHEDULE(STATIC)
      DO IY = IYB, IYE
         DO IX = IXB, IXE
            difpar_entmp(IX-IX1+1, IY-IY1+1) = difpar_en(KGRPNT(IX,IY))
         END DO
      END DO
      !$OMP END DO
      !$OMP DO SCHEDULE(STATIC)
      DO IY = 1, MYCL
         IYY  = IY + IY1 - 1
         IYYB = MAX(IYY-1, 1)
         IYYT = MIN(IYY+1, MYC)
         DO IX = 1, MXCL
            IXX  = IX + IX1 - 1
            IXXL = MAX(IXX-1, 1)
            IXXR = MIN(IXX+1, MXC)
            IND  = KGRPNT(IXX,  IYY)
            IF (DEP2(IND).LE.DEPMIN) CYCLE
            INDL = KGRPNT(IXXL, IYY)
            INDR = KGRPNT(IXXR, IYY)
            INDB = KGRPNT(IXX,  IYYB)
            INDT = KGRPNT(IXX,  IYYT)
            EAD  = difpar_entmp(IX, IY)
            IF (NUMOBS.EQ.0) THEN
               NOOBST = .TRUE.
            ELSE
               NOOBST = (CROSS(1,IND).EQ.0)
            END IF
            IF (NOOBST .AND. DEP2(INDL).GT.DEPMIN .AND. &
                (.NOT.LMXF.OR.IX.NE.1) .AND. (.NOT.LMYF.OR.IY.NE.1)) THEN
               difpar_en(IND) = EAD - TMP*(EAD - difpar_entmp(IX-1, IY))
            END IF
            IF (NUMOBS.EQ.0) THEN
               NOOBST = .TRUE.
            ELSE
               NOOBST = (CROSS(1,INDR).EQ.0)
            END IF
            IF (NOOBST .AND. DEP2(INDR).GT.DEPMIN .AND. &
                (.NOT.LMXL.OR.IX.NE.MXCL) .AND. (.NOT.LMYF.OR.IY.NE.1)) THEN
               difpar_en(IND) = difpar_en(IND) - TMP*(EAD - difpar_entmp(IX+1, IY))
            END IF
            IF (NUMOBS.EQ.0) THEN
               NOOBST = .TRUE.
            ELSE
               NOOBST = (CROSS(2,IND).EQ.0)
            END IF
            IF (NOOBST .AND. DEP2(INDB).GT.DEPMIN .AND. &
                (.NOT.LMYF.OR.IY.NE.1) .AND. (.NOT.LMXF.OR.IX.NE.1)) THEN
               difpar_en(IND) = difpar_en(IND) - TMP*(EAD - difpar_entmp(IX, IY-1))
            END IF
            IF (NUMOBS.EQ.0) THEN
               NOOBST = .TRUE.
            ELSE
               NOOBST = (CROSS(2,INDT).EQ.0)
            END IF
            IF (NOOBST .AND. DEP2(INDT).GT.DEPMIN .AND. &
                (.NOT.LMYL.OR.IY.NE.MYCL) .AND. (.NOT.LMXF.OR.IX.NE.1)) THEN
               difpar_en(IND) = difpar_en(IND) - TMP*(EAD - difpar_entmp(IX, IY+1))
            END IF
         END DO
      END DO
      !$OMP END DO
      !$OMP MASTER
      CALL exchange_swan_field(difpar_en(1:MCGRD), KGRPNT)
      !$OMP END MASTER
      !$OMP BARRIER
      IF (STPNOW()) RETURN
   END DO

!     --- transform energy density to amplitude and zero accumulators
   !$OMP DO SCHEDULE(STATIC)
   DO IND = 1, MCGRD
      difpar_en(IND)       = SQRT(MAX(difpar_en(IND), 0.))
      difpar_denom(IND)    = 0.
      difpar_lape(IND)     = 0.
      diffr%dpardx(IND)    = 0.
      diffr%dpardy(IND)    = 0.
   END DO
   !$OMP END DO

!     --- X-connections: parallel over independent rows IY (zero write conflicts)
   !$OMP DO SCHEDULE(STATIC)
   DO IY = IY1, IY2
      DO IX = MAX(IX1,2), MIN(IX2+1,MXC)
         IND  = KGRPNT(IX,   IY)
         INDL = KGRPNT(IX-1, IY)
         IF (DEP2(IND).LE.DEPMIN .OR. DEP2(INDL).LE.DEPMIN) CYCLE
         IF (NUMOBS.NE.0) THEN
            IF (CROSS(1,IND).NE.0) CYCLE
         END IF
         IF ( OPTG.EQ.1 ) THEN
            DXLOC = DX
            DYLOC = DY
         ELSE IF ( OPTG.EQ.3 ) THEN
            DXLOC = XCGRID(IX,IY) - XCGRID(IX-1,IY)
            IF (LMYF .AND. IY.EQ.1) THEN
               DYLOC = YCGRID(IX,IY+1) - YCGRID(IX,IY)
            ELSE IF (LMYL .AND. IY.EQ.MYC) THEN
               DYLOC = YCGRID(IX,IY) - YCGRID(IX,IY-1)
            ELSE
               DYLOC = 0.5*(YCGRID(IX,IY+1) - YCGRID(IX,IY-1))
            END IF
         END IF
         IF ( KSPHER.GT.0 ) THEN
            CSLAT = COS(DEGRAD*(YOFFS+YCGRID(IX,IY)))
            DXLOC = DXLOC * LENDEG * CSLAT
            DYLOC = DYLOC * LENDEG
         END IF
         DXLOC = ABS(DXLOC)
         DYLOC = ABS(DYLOC)
         IF (EQREAL(DXLOC,0.)) DXLOC = 0.01
         IF (EQREAL(DYLOC,0.)) DYLOC = 0.01
         TMP = 0.5*(difpar_cg(INDL)/difpar_k(INDL) + difpar_cg(IND)/difpar_k(IND)) * &
            DYLOC * (difpar_en(IND) - difpar_en(INDL)) / DXLOC
         EAD = DXLOC * DYLOC * difpar_en(IND) * difpar_cg(IND) * difpar_k(IND)
         difpar_lape(INDL) = difpar_lape(INDL) + TMP
         difpar_lape(IND)  = difpar_lape(IND)  - TMP
         difpar_denom(IND) = difpar_denom(IND) + EAD
      END DO
   END DO
   !$OMP END DO

!     --- Y-connections: parallel over independent columns IX (zero write conflicts)
   !$OMP DO SCHEDULE(STATIC)
   DO IX = IX1, IX2
      DO IY = MAX(IY1,2), MIN(IY2+1,MYC)
         IND  = KGRPNT(IX, IY)
         INDB = KGRPNT(IX, IY-1)
         IF (DEP2(IND).LE.DEPMIN .OR. DEP2(INDB).LE.DEPMIN) CYCLE
         IF (NUMOBS.NE.0) THEN
            IF (CROSS(2,IND).NE.0) CYCLE
         END IF
         IF ( OPTG.EQ.1 ) THEN
            DXLOC = DX
            DYLOC = DY
         ELSE IF ( OPTG.EQ.3 ) THEN
            DYLOC = YCGRID(IX,IY) - YCGRID(IX,IY-1)
            IF (LMXF .AND. IX.EQ.1) THEN
               DXLOC = XCGRID(IX+1,IY) - XCGRID(IX,IY)
            ELSE IF (LMXL .AND. IX.EQ.MXC) THEN
               DXLOC = XCGRID(IX,IY) - XCGRID(IX-1,IY)
            ELSE
               DXLOC = 0.5*(XCGRID(IX+1,IY) - XCGRID(IX-1,IY))
            END IF
         END IF
         IF ( KSPHER.GT.0 ) THEN
            CSLAT = COS(DEGRAD*(YOFFS+YCGRID(IX,IY)))
            DXLOC = DXLOC * LENDEG * CSLAT
            DYLOC = DYLOC * LENDEG
         END IF
         DXLOC = ABS(DXLOC)
         DYLOC = ABS(DYLOC)
         IF (EQREAL(DXLOC,0.)) DXLOC = 0.01
         IF (EQREAL(DYLOC,0.)) DYLOC = 0.01
         TMP = 0.5*(difpar_cg(INDB)/difpar_k(INDB) + difpar_cg(IND)/difpar_k(IND)) * &
            DXLOC * (difpar_en(IND) - difpar_en(INDB)) / DYLOC
         EAD = DXLOC * DYLOC * difpar_en(IND) * difpar_cg(IND) * difpar_k(IND)
         difpar_lape(INDB) = difpar_lape(INDB) + TMP
         difpar_lape(IND)  = difpar_lape(IND)  - TMP
         difpar_denom(IND) = difpar_denom(IND) + EAD
      END DO
   END DO
   !$OMP END DO

!     --- diffraction coefficient
   !$OMP DO SCHEDULE(STATIC)
   DO IND = 1, MCGRD
      IF ( difpar_denom(IND).GT.0.0 ) THEN
         TMP = 2. * difpar_lape(IND) / difpar_denom(IND)
      ELSE
         TMP = 0.
      END IF
      IF (TMP.LT.-1.) THEN
         diffr%param(IND) = 0.
      ELSE
         diffr%param(IND) = SQRT(1. + TMP)
      END IF
   END DO
   !$OMP END DO
   !$OMP MASTER
   CALL exchange_swan_field(diffr%param(:), KGRPNT)
   !$OMP END MASTER
   !$OMP BARRIER
   IF (STPNOW()) RETURN

!     --- spatial derivatives of diffr%param (X then Y, parallel over rows IY)
   !$OMP DO SCHEDULE(STATIC)
   DO IY = IY1, IY2
      DO IX = MAX(IX1,2), MIN(IX2,MXC-1)
         IND  = KGRPNT(IX,   IY)
         INDL = KGRPNT(IX-1, IY)
         INDR = KGRPNT(IX+1, IY)
         IF (DEP2(IND).LE.DEPMIN .OR. DEP2(INDL).LE.DEPMIN .OR. DEP2(INDR).LE.DEPMIN) CYCLE
         IF (NUMOBS.NE.0) THEN
            IF (CROSS(1,IND).NE.0) CYCLE
         END IF
         IF ( OPTG.EQ.1 ) THEN
            DXLOC = DX
         ELSE IF ( OPTG.EQ.3 ) THEN
            DXLOC = 0.5*(XCGRID(IX+1,IY) - XCGRID(IX-1,IY))
         END IF
         IF ( KSPHER.GT.0 ) THEN
            CSLAT = COS(DEGRAD*(YOFFS+YCGRID(IX,IY)))
            DXLOC = DXLOC * LENDEG * CSLAT
         END IF
         DXLOC = ABS(DXLOC)
         IF (EQREAL(DXLOC,0.)) DXLOC = 0.01
         diffr%dpardx(IND) = diffr%dpardx(IND) + (diffr%param(INDR) - diffr%param(INDL))/(2.*DXLOC)
      END DO
   END DO
   !$OMP END DO

   !$OMP DO SCHEDULE(STATIC)
   DO IY = MAX(IY1,2), MIN(IY2,MYC-1)
      DO IX = IX1, IX2
         IND  = KGRPNT(IX, IY)
         INDB = KGRPNT(IX, IY-1)
         INDT = KGRPNT(IX, IY+1)
         IF (DEP2(IND).LE.DEPMIN .OR. DEP2(INDB).LE.DEPMIN .OR. DEP2(INDT).LE.DEPMIN) CYCLE
         IF (NUMOBS.NE.0) THEN
            IF (CROSS(2,IND).NE.0) CYCLE
         END IF
         IF ( OPTG.EQ.1 ) THEN
            DYLOC = DY
         ELSE IF ( OPTG.EQ.3 ) THEN
            DYLOC = 0.5*(YCGRID(IX,IY+1) - YCGRID(IX,IY-1))
         END IF
         IF ( KSPHER.GT.0 ) DYLOC = DYLOC * LENDEG
         DYLOC = ABS(DYLOC)
         IF (EQREAL(DYLOC,0.)) DYLOC = 0.01
         diffr%dpardy(IND) = diffr%dpardy(IND) + (diffr%param(INDT) - diffr%param(INDB))/(2.*DYLOC)
      END DO
   END DO
   !$OMP END DO

   IF ( OPTG.EQ.1 ) THEN
      !$OMP DO SCHEDULE(STATIC)
      DO IND = 1, MCGRD
         TMP_X = diffr%dpardx(IND)
         TMP_Y = diffr%dpardy(IND)
         diffr%dpardx(IND) = COSPC * TMP_X - SINPC * TMP_Y
         diffr%dpardy(IND) = SINPC * TMP_X + COSPC * TMP_Y
      END DO
      !$OMP END DO
   END IF

   !$OMP MASTER
   IF (NPTST .GT. 0) THEN
      WRITE (PRTEST, "(' test DIFPAR, IDIFFR=',I1, /, '     ampl        laplacian ', '     difpar      @/@x         @/@y')") IDIFFR
      DO IS = 1, NPTST
         IX  = XYTST(2*IS-1)
         IY  = XYTST(2*IS)
         IND = KGRPNT(IX,IY)
         WRITE (PRTEST, "(10(1X,E12.4))") difpar_en(IND), difpar_lape(IND), &
            diffr%param(IND), &
            diffr%dpardx(IND), diffr%dpardy(IND)
      END DO
   END IF
   !$OMP END MASTER
   !$OMP BARRIER

   RETURN
end subroutine DIFPAR_IN_PARALLEL

end module swan_propagation
