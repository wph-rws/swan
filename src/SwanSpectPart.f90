!     Contents of this file
!
!     W3ODATMD           Parameters required for partitioning model output
!     SWPARTMD           Spectral partitioning according to the watershed method
!        includes the subroutines :
!        SWPART     (interface to watershed routines)
!        PTSORT     (sort discretized image)
!        PTNGHB     (define nearest neighbours)
!        PT_FLD     (incremental flooding algorithm)
!        FIFO_ADD, FIFO_EMPTY, FIFO_FIRST  (queue management)
!        PTMEAN     (compute mean parameters)

MODULE W3ODATMD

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
!     41.62: Andre van der Westhuysen, from code by H.L. Tolman
!
!  1. Updates
!
!     41.62, Nov. 15: New module
!
!  2. Purpose
!
!     This module considers the parameters required for partitioned model output
!     (from the WAVEWATCH III codes w3odatmd.ftn and ww3_grid.ftn)
!
!  3. Method
!
!     MODULE construct
!
!  4. Modules used
!
!     ---

   IMPLICIT NONE(TYPE, EXTERNAL)

!  5. Argument variables
!
!     ---
!
!  6. Parameter variables
!
!     ---
!
!  7. Local variables
!
!     Elements of OUT6 are aliased to pointers with the same
!     name. These pointers are defined as :
!
!      Name      Type  Scope    Description
!     ----------------------------------------------------------------    40.17
!      IHMAX     Int.  Public   Number of discrete spectral levels.
!      HSPMIN    Real  Public   Minimum significant height per part.
!      WSMULT    Real  Public   Multiplier for wind sea boundary.
!      WSCUT     Real  Public   Cut-off wind factor for wind seas.
!      FLCOMB    Log.  Public   Flag for combining wind seas.
!     ----------------------------------------------------------------    40.17

   PUBLIC

   INTEGER, PARAMETER :: IHMAX=100
   REAL, PARAMETER    :: HSPMIN=0.05, WSMULT=1.7, WSCUT=0.333
   LOGICAL, PARAMETER :: FLCOMB=.FALSE.

   ! These hardcoded values (from ww3_grid.ftn) can be made
   ! user-defined with the OUTPUT command

!  8. Subroutines and functions used
!
!     ---
!
!  9. Subroutines and functions calling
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
!
!      CONTAINS

end module W3ODATMD

MODULE SWPARTMD
   USE swan_service_interfaces, ONLY: STRACE

   USE W3ODATMD, ONLY: IHMAX, HSPMIN, WSMULT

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
!     41.62: Andre van der Westhuysen, based on code by Barbara Tracy
!            and H.L. Tolman, with contributions by M. Szyszka
!
!  1. Updates
!
!     41.62, Nov. 15: New module
!
!  2. Purpose
!
!     Spectral partitioning according to the watershed method
!
!  3. Method
!
!     MODULE construct
!
!  4. Modules used
!
!     ---

   use swan_output_settings, only: OUTPAR
   use swan_diagnostics_level, only: LTRACE
   IMPLICIT NONE(TYPE, EXTERNAL)

!  5. Argument variables
!
!     ---
!
!  6. Parameter variables
!
!     ---
!
!  7. Local variables
!
!      Name      Type  Scope    Description
!     ----------------------------------------------------------------    40.17
!      MK, MTH   Int.  Private  Dimensions of stored neighour array
!      NEIGH     I.A.  Private  Nearest Neighbor array
!     ----------------------------------------------------------------    40.17
!      Note: IHMAX, HSPMIN, WSMULT, WSCUT and FLCOMB used from W3ODATMD

   PUBLIC

   TYPE :: swpart_ws_t
      INTEGER :: nspc_cap = 0
      INTEGER :: dimxp_cap = 0
      INTEGER :: msc_cap = 0
      INTEGER :: mdc_cap = 0
      INTEGER :: npi_cap = -1
      REAL, ALLOCATABLE    :: zp(:)
      INTEGER, ALLOCATABLE :: imi(:), imo(:), ind(:), imd(:), iq(:)
      INTEGER, ALLOCATABLE :: idx(:), pmap(:)
      REAL, ALLOCATABLE    :: tp(:,:)
      REAL, ALLOCATABLE    :: c(:), wnp(:), fcdir(:)
      REAL, ALLOCATABLE    :: inv_ds(:), sigm(:), half_ds(:)
      INTEGER, ALLOCATABLE :: ifpmax(:)
      REAL, ALLOCATABLE    :: efpmax(:), sume(:), sumew(:), sumex(:), sumey(:), sumek(:)
      REAL, ALLOCATABLE    :: sumf(:,:), sumfw(:,:), sumfx(:,:), sumfy(:,:), sumfk(:,:)
   END TYPE swpart_ws_t

   INTEGER, PRIVATE              :: MK = -1, MTH = -1
   INTEGER, ALLOCATABLE, PRIVATE :: NEIGH(:,:)
   INTEGER, ALLOCATABLE, PRIVATE :: NEIGH8(:,:), NEIGH_CNT(:)

!  8. Subroutines and functions used
!
!     ---
!
!  9. Subroutines and functions calling
!
!     SWOEXA : Compute wave partitions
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

CONTAINS

!************************************************************************
!                                                                      *
SUBROUTINE SWPART ( SPEC, UABS, UDIR, DEPTH, WN, SPCSIG, SPCDIR, &
   NP, XP, DIMXP )
!                                                                      *
!************************************************************************

   USE swan_spectral_grid, ONLY: MSC, MDC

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
!     41.62: Andre van der Westhuysen, based on code by Barbara Tracy
!            and H.L. Tolman, with contributions by M. Szyszka
!
!  1. Updates
!
!     41.62, Nov. 15: New subroutine
!
!  2. Purpose
!
!     Interface to watershed partitioning routines
!
!  3. Method
!
!     Watershed Algorithm of Vincent and Soille, 1991, implemented by
!     Barbara Tracy (USACE/ERDC) for NOAA/NCEP
!
!  4. Modules used
!
!     ---

   IMPLICIT NONE(TYPE, EXTERNAL)

!  5. Argument variables
!
!       SPEC    R.A.   I   2D spectrum E(f,theta)
!       UABS    Real   I   Wind speed
!       UDIR    Real   I   Wind direction (Cartesian)                     41.62
!       DEPTH   Real   I   Water depth
!       WN      R.A.   I   Wavenumbers for each frequency
!       SPCDIR  REAL   I   Spectral directions                            41.62
!       SPCSIG  REAL   I   Spectral frequencies                           41.62
!       NP      Int.   O   Number of partitions
!                           -1 : Spectrum without minumum energy
!                            0 : Spectrum with minumum energy
!                                but no partitions
!       XP      R.A.   O   Parameters describing partitions
!                          Entry '0' contains entire spectrum
!       DIMXP   Int.   I   Second dimension of XP

   INTEGER, INTENT(OUT)          :: NP
   INTEGER, INTENT(IN)           :: DIMXP
   REAL, INTENT(IN)              :: SPEC(MSC,MDC), WN(MSC), UABS, &
      UDIR, DEPTH
   REAL, INTENT(OUT)             :: XP(7,0:DIMXP)
   REAL, INTENT(IN)              :: SPCDIR(MDC,6)
   REAL, INTENT(IN)              :: SPCSIG(MSC)

!  6. Parameter variables
!
!     ---
!
!  7. Local variables

   INTEGER, SAVE :: IENT = 0
   INTEGER                 :: ITH
   TYPE(swpart_ws_t)       :: WS

!  8. Subroutines and functions used
!
!     ---
!
!  9. Subroutines and functions calling
!
!     SWOEXA : Process partition output
!
! 10. Error messages
!
!     ---
!
! 11. Remarks
!
!     To achieve minimum storage but guaranteed storage of all
!     partitions DIMXP = ((MSC+1)/2) * ((MDC-1)/2)
!
! 12. Structure
!
!     ---
!
! 13. Source text
!
!
!/ ------------------------------------------------------------------- /
! 0.  Initializations

   IF (LTRACE) CALL STRACE (IENT, 'SWPART')

! -------------------------------------------------------------------- /
! 1.  Process input spectrum
! 1.a 2-D to 1-D spectrum

   CALL SWPART_WS_ENSURE ( WS, MSC, MDC, DIMXP )

   DO ITH=1, MDC
      WS%zp(1+(ITH-1)*MSC:ITH*MSC) = SPEC(:,ITH)
   END DO

   CALL SWPART_CORE_WS ( WS, UABS, UDIR, DEPTH, WN, SPCSIG, SPCDIR, &
      NP, XP, DIMXP )

   CALL SWPART_WS_FREE ( WS )

   RETURN

!     end of subroutine SWPART
end subroutine SWPART

!************************************************************************
!                                                                      *
SUBROUTINE SWPART_WS_ENSURE ( WS, MSC_IN, MDC_IN, DIMXP_IN )
!                                                                      *
!************************************************************************

   IMPLICIT NONE(TYPE, EXTERNAL)

   TYPE(swpart_ws_t), INTENT(INOUT) :: WS
   INTEGER, INTENT(IN)              :: MSC_IN, MDC_IN, DIMXP_IN
   INTEGER                          :: NSPC_NEED

   NSPC_NEED = MSC_IN * MDC_IN

   IF ( WS%nspc_cap .LT. NSPC_NEED ) THEN
      IF ( ALLOCATED(WS%zp) )  DEALLOCATE(WS%zp, WS%imi, WS%imo, WS%ind, WS%imd, WS%iq)
      ALLOCATE(WS%zp(NSPC_NEED), WS%imi(NSPC_NEED), WS%imo(NSPC_NEED), &
         WS%ind(NSPC_NEED), WS%imd(NSPC_NEED), WS%iq(2*NSPC_NEED+1))
      WS%nspc_cap = NSPC_NEED
   END IF

   IF ( WS%dimxp_cap .LT. DIMXP_IN ) THEN
      IF ( ALLOCATED(WS%idx) ) DEALLOCATE(WS%idx, WS%pmap, WS%tp)
      ALLOCATE(WS%idx(DIMXP_IN), WS%pmap(DIMXP_IN), WS%tp(7, DIMXP_IN))
      WS%dimxp_cap = DIMXP_IN
   END IF

   IF ( WS%msc_cap .LT. MSC_IN ) THEN
      IF ( ALLOCATED(WS%c) ) DEALLOCATE(WS%c, WS%wnp, WS%inv_ds, WS%sigm, WS%half_ds)
      ALLOCATE(WS%c(MSC_IN), WS%wnp(MSC_IN), WS%inv_ds(MSC_IN), WS%sigm(MSC_IN), WS%half_ds(MSC_IN))
      WS%msc_cap = MSC_IN
      WS%npi_cap = -1
   END IF

   IF ( WS%mdc_cap .LT. MDC_IN ) THEN
      IF ( ALLOCATED(WS%fcdir) ) DEALLOCATE(WS%fcdir)
      ALLOCATE(WS%fcdir(MDC_IN))
      WS%mdc_cap = MDC_IN
   END IF

   IF ( WS%npi_cap .LT. MAX(32, DIMXP_IN) ) THEN
      CALL SWPART_WS_ENSURE_NPI ( WS, MSC_IN, MAX(32, DIMXP_IN) )
   END IF

   RETURN
end subroutine SWPART_WS_ENSURE

!************************************************************************
!                                                                      *
SUBROUTINE SWPART_WS_ENSURE_NPI ( WS, MSC_IN, NPI_NEED )
!                                                                      *
!************************************************************************

   IMPLICIT NONE(TYPE, EXTERNAL)

   TYPE(swpart_ws_t), INTENT(INOUT) :: WS
   INTEGER, INTENT(IN)              :: MSC_IN, NPI_NEED
   INTEGER                          :: NEW_CAP

   IF ( WS%npi_cap .GE. NPI_NEED .AND. ALLOCATED(WS%sumf) ) THEN
      IF ( SIZE(WS%sumf, 1) .GE. MSC_IN + 2 ) RETURN
   END IF

   NEW_CAP = MAX(NPI_NEED, 32)
   IF ( ALLOCATED(WS%ifpmax) ) THEN
      DEALLOCATE(WS%ifpmax, WS%efpmax, WS%sume, WS%sumew, WS%sumex, WS%sumey, &
         WS%sumek, WS%sumf, WS%sumfw, WS%sumfx, WS%sumfy, WS%sumfk)
   END IF
   ALLOCATE(WS%ifpmax(0:NEW_CAP), WS%efpmax(0:NEW_CAP), &
      WS%sume(0:NEW_CAP), WS%sumew(0:NEW_CAP), WS%sumex(0:NEW_CAP), &
      WS%sumey(0:NEW_CAP), WS%sumek(0:NEW_CAP), &
      WS%sumf(0:MSC_IN+1, 0:NEW_CAP), WS%sumfw(MSC_IN, 0:NEW_CAP), &
      WS%sumfx(MSC_IN, 0:NEW_CAP), WS%sumfy(MSC_IN, 0:NEW_CAP), &
      WS%sumfk(MSC_IN, 0:NEW_CAP))
   WS%npi_cap = NEW_CAP

   RETURN
end subroutine SWPART_WS_ENSURE_NPI

!************************************************************************
!                                                                      *
SUBROUTINE SWPART_WS_FREE ( WS )
!                                                                      *
!************************************************************************

   IMPLICIT NONE(TYPE, EXTERNAL)

   TYPE(swpart_ws_t), INTENT(INOUT) :: WS

   IF ( ALLOCATED(WS%zp) )     DEALLOCATE(WS%zp, WS%imi, WS%imo, WS%ind, WS%imd, WS%iq)
   IF ( ALLOCATED(WS%idx) )    DEALLOCATE(WS%idx, WS%pmap, WS%tp)
   IF ( ALLOCATED(WS%c) )      DEALLOCATE(WS%c, WS%wnp, WS%inv_ds, WS%sigm, WS%half_ds)
   IF ( ALLOCATED(WS%fcdir) )  DEALLOCATE(WS%fcdir)
   IF ( ALLOCATED(WS%ifpmax) ) DEALLOCATE(WS%ifpmax, WS%efpmax, WS%sume, WS%sumew, &
      WS%sumex, WS%sumey, WS%sumek, WS%sumf, WS%sumfw, WS%sumfx, WS%sumfy, WS%sumfk)
   WS%nspc_cap  = 0
   WS%dimxp_cap = 0
   WS%msc_cap   = 0
   WS%mdc_cap   = 0
   WS%npi_cap   = -1

   RETURN
end subroutine SWPART_WS_FREE

!************************************************************************
!                                                                      *
SUBROUTINE SWPART_ACLOC ( ACLOC, UABS, UDIR, DEPTH, WN, SPCSIG, &
   SPCDIR, NP, XP, DIMXP, WS )
!                                                                      *
!************************************************************************

   USE swan_spectral_grid, ONLY: MSC, MDC

   IMPLICIT NONE(TYPE, EXTERNAL)

   INTEGER, INTENT(OUT)          :: NP
   INTEGER, INTENT(IN)           :: DIMXP
   REAL, INTENT(IN)              :: ACLOC(MDC,MSC), WN(MSC), UABS, &
      UDIR, DEPTH
   REAL, INTENT(OUT)             :: XP(7,0:DIMXP)
   REAL, INTENT(IN)              :: SPCDIR(MDC,6)
   REAL, INTENT(IN)              :: SPCSIG(MSC)
   TYPE(swpart_ws_t), INTENT(INOUT), OPTIONAL :: WS

   INTEGER                       :: IS, ITH, BASE
   TYPE(swpart_ws_t)             :: LOCAL_WS

   IF ( PRESENT(WS) ) THEN
      CALL SWPART_WS_ENSURE ( WS, MSC, MDC, DIMXP )
      DO ITH = 1, MDC
         BASE = (ITH - 1) * MSC
         DO IS = 1, MSC
            WS%zp(BASE + IS) = ACLOC(ITH, IS)
         END DO
      END DO
      CALL SWPART_CORE_WS ( WS, UABS, UDIR, DEPTH, WN, SPCSIG, SPCDIR, &
         NP, XP, DIMXP )
   ELSE
      CALL SWPART_WS_ENSURE ( LOCAL_WS, MSC, MDC, DIMXP )
      DO ITH = 1, MDC
         BASE = (ITH - 1) * MSC
         DO IS = 1, MSC
            LOCAL_WS%zp(BASE + IS) = ACLOC(ITH, IS)
         END DO
      END DO
      CALL SWPART_CORE_WS ( LOCAL_WS, UABS, UDIR, DEPTH, WN, SPCSIG, SPCDIR, &
         NP, XP, DIMXP )
      CALL SWPART_WS_FREE ( LOCAL_WS )
   END IF

   RETURN
end subroutine SWPART_ACLOC

!************************************************************************
!                                                                      *
SUBROUTINE SWPART_CORE_WS ( WS, UABS, UDIR, DEPTH, WN, SPCSIG, SPCDIR, &
   NP, XP, DIMXP )
!                                                                      *
!************************************************************************

   USE W3ODATMD, ONLY: WSCUT, FLCOMB
   USE swan_spectral_grid, ONLY: MSC, MDC

   IMPLICIT NONE(TYPE, EXTERNAL)

   TYPE(swpart_ws_t), INTENT(INOUT) :: WS
   INTEGER, INTENT(OUT)             :: NP
   INTEGER, INTENT(IN)              :: DIMXP
   REAL, INTENT(IN)                 :: WN(MSC), UABS, UDIR, DEPTH
   REAL, INTENT(OUT)                :: XP(7,0:DIMXP)
   REAL, INTENT(IN)                 :: SPCDIR(MDC,6)
   REAL, INTENT(IN)                 :: SPCSIG(MSC)

   INTEGER                          :: NP_MAX, IP, IT(1), NWS, &
      IPW, IPT, ISP, NSPC, I, IV, IN, N_MAX, IA_MAX
   INTEGER                          :: NUMV(IHMAX), IADDR(IHMAX), MSTART(IHMAX+1)
   REAL                             :: ZMIN, ZMAX, FACT, ZVAL

   NP     = 0
   XP     = 0.
   NSPC   = MSC * MDC

! 1.b Invert spectrum and 'digitize'

   ZMIN   = WS%zp(1)
   ZMAX   = WS%zp(1)
   DO ISP = 2, NSPC
      ZVAL = WS%zp(ISP)
      IF ( ZVAL .LT. ZMIN ) ZMIN = ZVAL
      IF ( ZVAL .GT. ZMAX ) ZMAX = ZVAL
   END DO
   IF ( ZMAX-ZMIN .LT. 1.E-9 ) RETURN

   FACT   = REAL(IHMAX-1) / ( ZMAX - ZMIN )
   NUMV   = 0
   N_MAX  = 0
   DO ISP = 1, NSPC
      ZVAL = WS%zp(ISP)
      IF ( ZVAL .EQ. ZMIN ) THEN
         WS%imi(ISP) = IHMAX
         N_MAX       = N_MAX + 1
      ELSE
         IV = MAX ( 1 , MIN ( IHMAX , NINT ( 1. + (ZMAX - ZVAL)*FACT ) ) )
         WS%imi(ISP) = IV
         IF ( IV .EQ. IHMAX ) THEN
            N_MAX    = N_MAX + 1
         ELSE
            NUMV(IV) = NUMV(IV) + 1
         END IF
      END IF
   END DO
   NUMV(IHMAX) = N_MAX

! 1.c Sort digitized image (counting sort; IHMAX pointer kept in scalar)

   MSTART(1) = 1
   DO I = 1, IHMAX
      MSTART(I+1) = MSTART(I) + NUMV(I)
   END DO
   IADDR(1:IHMAX-1) = MSTART(1:IHMAX-1)
   IA_MAX           = MSTART(IHMAX)

   DO ISP = 1, NSPC
      IV = WS%imi(ISP)
      IF ( IV .EQ. IHMAX ) THEN
         WS%ind(IA_MAX) = ISP
         IA_MAX         = IA_MAX + 1
      ELSE
         IN             = IADDR(IV)
         WS%ind(IN)     = ISP
         IADDR(IV)      = IN + 1
      END IF
   END DO

! -------------------------------------------------------------------- /
! 2.  Perform partitioning
! 2.a Update nearest neighbor info as needed

   IF ( MK .NE. MSC .OR. MTH .NE. MDC ) CALL PTNGHB

! 2.b Incremental flooding

   CALL PT_FLD_WS ( MSTART, WS%ind, WS%imo, WS%zp, ZMAX, NP_MAX, WS%imd, WS%iq )

! 2.c Compute parameters per partition
!     NP initialized inside routine

   CALL PTMEAN_WS ( NP_MAX, WS%imo, WS%zp, DEPTH, UABS, UDIR, WN, &
      SPCSIG, SPCDIR, NP, XP, DIMXP, WS%pmap, WS )

! -------------------------------------------------------------------- /
! 3.  Sort and recombine wind seas as needed
! 3.a Sort by wind sea fraction

   IF ( NP .LE. 1 ) RETURN

   WS%tp(:,1:NP)  = XP(:,1:NP)
   XP(:,1:NP)     = 0.
   WS%idx(1:NP)   = 0
   NWS            = 0

   DO IP=1, NP
      IT            = MAXLOC(WS%tp(6,1:NP))
      WS%idx(IP)    = IT(1)
      XP(:,IP)      = WS%tp(:,WS%idx(IP))
      IF ( WS%tp(6,IT(1)) .GE. WSCUT ) NWS = NWS + 1
      WS%tp(6,IT(1)) = -1.
   END DO

! 3.b Combine wind seas as needed and resort

   IF ( NWS.GT.1 .AND. FLCOMB ) THEN
      IPW    = WS%pmap(WS%idx(1))
      DO IP=2, NWS
         IPT    = WS%pmap(WS%idx(IP))
         DO ISP=1, NSPC
            IF ( WS%imo(ISP) .EQ. IPT ) WS%imo(ISP) = IPW
         END DO
      END DO

      XP(:,0:NP) = 0.
      CALL PTMEAN_WS ( NP_MAX, WS%imo, WS%zp, DEPTH, UABS, UDIR, WN, &
         SPCSIG, SPCDIR, NP, XP, DIMXP, WS%pmap, WS )
      IF ( NP .LE. 1 ) RETURN

      WS%tp(:,1:NP)  = XP(:,1:NP)
      XP(:,1:NP)     = 0.
      WS%idx(1:NP)   = 0
      NWS            = 0

      DO IP=1, NP
         IT            = MAXLOC(WS%tp(6,1:NP))
         WS%idx(IP)    = IT(1)
         XP(:,IP)      = WS%tp(:,WS%idx(IP))
         IF ( WS%tp(6,IT(1)) .GE. WSCUT ) NWS = NWS + 1
         WS%tp(6,IT(1)) = -1.
      END DO

   END IF

! 3.c Sort remaining fields by wave height

   NWS    = MIN ( 1 , NWS )

   WS%tp(:,1:NP)  = XP(:,1:NP)
   XP(:,1:NP)     = 0.

   IF ( NWS .GT. 0 ) THEN
      XP(:,1)    = WS%tp(:,1)
      WS%tp(1,1) = -1.
      NWS        = 1
   END IF

   DO IP=NWS+1, NP
      IT            = MAXLOC(WS%tp(1,1:NP))
      XP(:,IP)      = WS%tp(:,IT(1))
      WS%tp(1,IT(1)) = -1.
   END DO

   RETURN
end subroutine SWPART_CORE_WS

!************************************************************************
!                                                                      *
SUBROUTINE SWPART_CORE ( ZP, UABS, UDIR, DEPTH, WN, SPCSIG, SPCDIR, &
   NP, XP, DIMXP )
!                                                                      *
!************************************************************************

   USE W3ODATMD, ONLY: WSCUT, FLCOMB
   USE swan_spectral_grid, ONLY: MSC, MDC

   IMPLICIT NONE(TYPE, EXTERNAL)

   INTEGER, INTENT(OUT)          :: NP
   INTEGER, INTENT(IN)           :: DIMXP
   REAL, INTENT(IN)              :: ZP(MSC*MDC), WN(MSC), UABS, &
      UDIR, DEPTH
   REAL, INTENT(OUT)             :: XP(7,0:DIMXP)
   REAL, INTENT(IN)              :: SPCDIR(MDC,6)
   REAL, INTENT(IN)              :: SPCSIG(MSC)

   INTEGER                       :: IMI(MSC*MDC), &
      IMO(MSC*MDC), IND(MSC*MDC), NP_MAX, &
      IP, IT(1), INDEX(DIMXP), NWS, &
      IPW, IPT, ISP, NSPC
   INTEGER                       :: PMAP(DIMXP)
   REAL                          :: ZMIN, ZMAX, FACT
   REAL                          :: TP(7,DIMXP)

   NP     = 0
   XP     = 0.
   NSPC   = MSC * MDC

! 1.b Invert spectrum and 'digitize'

   ZMIN   = MINVAL ( ZP )
   ZMAX   = MAXVAL ( ZP )
   IF ( ZMAX-ZMIN .LT. 1.E-9 ) RETURN

   FACT   = REAL(IHMAX-1) / ( ZMAX - ZMIN )
   DO ISP = 1, NSPC
      IMI(ISP) = MAX ( 1 , MIN ( IHMAX , NINT ( 1. + (ZMAX - ZP(ISP))*FACT ) ) )
   END DO

! 1.c Sort digitized image

   CALL PTSORT ( IMI, IND, IHMAX )

! -------------------------------------------------------------------- /
! 2.  Perform partitioning
! 2.a Update nearest neighbor info as needed

   IF ( MK .NE. MSC .OR. MTH .NE. MDC ) CALL PTNGHB

! 2.b Incremental flooding

   CALL PT_FLD ( IMI, IND, IMO, ZP, NP_MAX )

! 2.c Compute parameters per partition
!     NP and NX initialized inside routine

   CALL PTMEAN ( NP_MAX, IMO, ZP, DEPTH, UABS, UDIR, WN, &
      SPCSIG, SPCDIR, NP, XP, DIMXP, PMAP )

! -------------------------------------------------------------------- /
! 3.  Sort and recombine wind seas as needed
! 3.a Sort by wind sea fraction

   IF ( NP .LE. 1 ) RETURN

   TP(:,1:NP)  = XP(:,1:NP)
   XP(:,1:NP)  = 0.
   INDEX(1:NP) = 0
   NWS         = 0

   DO IP=1, NP
      IT          = MAXLOC(TP(6,1:NP))
      INDEX(IP)   = IT(1)
      XP(:,IP)    = TP(:,INDEX(IP))
      IF ( TP(6,IT(1)) .GE. WSCUT ) NWS = NWS + 1
      TP(6,IT(1)) = -1.
   END DO

! 3.b Combine wind seas as needed and resort

   IF ( NWS.GT.1 .AND. FLCOMB ) THEN
      IPW    = PMAP(INDEX(1))
      DO IP=2, NWS
         IPT    = PMAP(INDEX(IP))
         DO ISP=1, NSPC
            IF ( IMO(ISP) .EQ. IPT ) IMO(ISP) = IPW
         END DO
      END DO

      CALL PTMEAN ( NP_MAX, IMO, ZP, DEPTH, UABS, UDIR, WN, &
         SPCSIG, SPCDIR, NP, XP, DIMXP, PMAP )
      IF ( NP .LE. 1 ) RETURN

      TP(:,1:NP)  = XP(:,1:NP)
      XP(:,1:NP)  = 0.
      INDEX(1:NP) = 0
      NWS         = 0

      DO IP=1, NP
         IT          = MAXLOC(TP(6,1:NP))
         INDEX(IP)   = IT(1)
         XP(:,IP)    = TP(:,INDEX(IP))
         IF ( TP(6,IT(1)) .GE. WSCUT ) NWS = NWS + 1
         TP(6,IT(1)) = -1.
      END DO

   END IF

! 3.c Sort remaining fields by wave height

   NWS    = MIN ( 1 , NWS )

   TP(:,1:NP)  = XP(:,1:NP)
   XP(:,1:NP)  = 0.

   IF ( NWS .GT. 0 ) THEN
      XP(:,1) = TP(:,1)
      TP(1,1) = -1.
      NWS     = 1
   END IF

   DO IP=NWS+1, NP
      IT          = MAXLOC(TP(1,1:NP))
      XP(:,IP)    = TP(:,IT(1))
      TP(1,IT(1)) = -1.
   END DO

   RETURN
end subroutine SWPART_CORE

!************************************************************************
!                                                                      *
SUBROUTINE PTSORT ( IMI, IND, IHMAX )
!                                                                      *
!************************************************************************

   USE swan_spectral_grid, ONLY: MSC, MDC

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
!     41.62: Andre van der Westhuysen, based on code by Barbara Tracy
!            and H.L. Tolman
!
!  1. Updates
!
!     41.62, Nov. 15: New subroutine
!
!  2. Purpose
!
!     This subroutine sorts the image data in ascending order
!     This sort original to F.T. Tracy (2006)
!
!  3. Method
!
!     ---
!
!  4. Modules used
!
!     ---

   IMPLICIT NONE(TYPE, EXTERNAL)

!  5. Argument variables
!
!       IMI     I.A.   I   Input discretized spectrum
!       IND     I.A.   O   Sorted data
!       IHMAX   Int.   I   Number of integer levels

   INTEGER, INTENT(IN)      :: IHMAX, IMI(MSC*MDC)
   INTEGER, INTENT(OUT)     :: IND(MSC*MDC)

!  6. Parameter variables
!
!     ---
!
!  7. Local variables

   INTEGER                 :: I, IN, IV, NSPC
   INTEGER                 :: NUMV(IHMAX), IADDR(IHMAX)

!  8. Subroutines and functions used
!
!     ---
!
!  9. Subroutines and functions calling
!
!     SWPART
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
!
! -------------------------------------------------------------------- /
! a.  Occurences per height

   NSPC   = MSC * MDC
   NUMV   = 0
   DO I=1, NSPC
      NUMV(IMI(I)) = NUMV(IMI(I)) + 1
   END DO

! -------------------------------------------------------------------- /
! b.  Starting address per height

   IADDR(1) = 1
   DO I=1, IHMAX-1
      IADDR(I+1) = IADDR(I) + NUMV(I)
   END DO

! -------------------------------------------------------------------- /
! c.  Order and sort points directly

   DO I=1, NSPC
      IV        = IMI(I)
      IN        = IADDR(IV)
      IND(IN)   = I
      IADDR(IV) = IN + 1
   END DO

   RETURN
!     end of subroutine PTSORT
end subroutine PTSORT

!************************************************************************
!                                                                      *
SUBROUTINE PTNGHB
!                                                                      *
!************************************************************************

   USE swan_spectral_grid, ONLY: MSC, MDC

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
!     41.62: Andre van der Westhuysen, based on code by Barbara Tracy
!            and H.L. Tolman
!
!  1. Updates
!
!     41.62, Nov. 15: New subroutine
!
!  2. Purpose
!
!     This subroutine computes the nearest neighbors for each grid
!     point. Wrapping of directional distribution (0 to 360) is taken
!     care of using the nearest neighbor system
!
!  3. Method
!
!     ---
!
!  4. Modules used
!
!     ---

   IMPLICIT NONE(TYPE, EXTERNAL)

!  5. Argument variables
!
!       IMI     I.A.   I   Input discretized spectrum
!       IMD     I.A.   O   Sorted data
!       IHMAX   Int.   I   Number of integer levels
!
!     INTEGER, INTENT(IN)      :: IHMAX, IMI(MSC*MDC)
!     INTEGER, INTENT(IN)      :: IMD(MSC*MDC)
!
!  6. Parameter variables
!
!     ---
!
!  7. Local variables

   INTEGER, SAVE :: IENT = 0
   INTEGER                 :: N, J, I, K

!  8. Subroutines and functions used
!
!     ---
!
!  9. Subroutines and functions calling
!
!     SWPART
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

   IF (LTRACE) CALL STRACE (IENT, 'PTNGHB')
! -------------------------------------------------------------------- /
! a.  Check on need of processing

   IF ( MK.EQ.MSC .AND. MTH.EQ.MDC ) RETURN

   IF ( MK.GT.0 ) THEN
      DEALLOCATE ( NEIGH )
      IF ( ALLOCATED(NEIGH8) ) DEALLOCATE ( NEIGH8, NEIGH_CNT )
   END IF
   ALLOCATE ( NEIGH(9,MSC*MDC), NEIGH8(8,MSC*MDC), NEIGH_CNT(MSC*MDC) )
   MK     = MSC
   MTH    = MDC

! -------------------------------------------------------------------- /
! b.  Build map

   NEIGH     = 0
   NEIGH8    = 0
   NEIGH_CNT = 0

! ... Base loop

   DO N = 1, MSC*MDC

      J      = (N-1) / MSC + 1
      I      = N - (J-1) * MSC
      K      = 0

! ... Point at the left(1)

      IF ( I .NE. 1 ) THEN
         K           = K + 1
         NEIGH(K, N) = N - 1
      END IF

! ... Point at the right (2)

      IF ( I .NE. MSC ) THEN
         K           = K + 1
         NEIGH(K, N) = N + 1
      END IF

! ... Point at the bottom(3)

      IF ( J .NE. 1 ) THEN
         K           = K + 1
         NEIGH(K, N) = N - MSC
      END IF

! ... ADD Point at bottom_wrap to top

      IF ( J .EQ. 1 ) THEN
         K          = K + 1
         NEIGH(K,N) = MSC*MDC - (MSC-I)
      END IF

! ... Point at the top(4)

      IF ( J .NE. MDC ) THEN
         K           = K + 1
         NEIGH(K, N) = N + MSC
      END IF

! ... ADD Point to top_wrap to bottom

      IF ( J .EQ. MDC ) THEN
         K          = K + 1
         NEIGH(K,N) = N - (MDC-1) * MSC
      END IF

! ... Point at the bottom, left(5)

      IF ( (I.NE.1) .AND. (J.NE.1) ) THEN
         K           = K + 1
         NEIGH(K, N) = N - MSC - 1
      END IF

! ... Point at the bottom, left with wrap.

      IF ( (I.NE.1) .AND. (J.EQ.1) ) THEN
         K          = K + 1
         NEIGH(K,N) = N - 1 + MSC * (MDC-1)
      END IF

! ... Point at the bottom, right(6)

      IF ( (I.NE.MSC) .AND. (J.NE.1) ) THEN
         K           = K + 1
         NEIGH(K, N) = N - MSC + 1
      END IF

! ... Point at the bottom, right with wrap

      IF ( (I.NE.MSC) .AND. (J.EQ.1) ) THEN
         K           = K + 1
         NEIGH(K,N) = N + 1 + MSC * (MDC - 1)
      END  IF

! ... Point at the top, left(7)

      IF ( (I.NE.1) .AND. (J.NE.MDC) ) THEN
         K           = K + 1
         NEIGH(K, N) = N + MSC - 1
      END IF

! ... Point at the top, left with wrap

      IF ( (I.NE.1) .AND. (J.EQ.MDC) ) THEN
         K           = K + 1
         NEIGH(K,N) = N - 1 - (MSC) * (MDC-1)
      END IF

! ... Point at the top, right(8)

      IF ( (I.NE.MSC) .AND. (J.NE.MDC) ) THEN
         K           = K + 1
         NEIGH(K, N) = N + MSC + 1
      END IF

! ... Point at top, right with wrap

      IF ( (I.NE.MSC) .AND. (J.EQ.MDC) ) THEN
         K           = K + 1
         NEIGH(K,N) = N + 1 - (MSC) * (MDC-1)
      END IF

      NEIGH(9,N)    = K
      NEIGH8(1:K,N) = NEIGH(1:K,N)
      NEIGH_CNT(N)  = K

   END DO

   RETURN
!     end of subroutine PTNGHB
end subroutine PTNGHB

!************************************************************************
!                                                                      *
SUBROUTINE PT_FLD_WS ( MSTART, IND, IMO, ZP, ZPMAX, NPART, IMD, IQ )
!                                                                      *
!************************************************************************

   USE swan_spectral_grid, ONLY: MSC, MDC

   IMPLICIT NONE(TYPE, EXTERNAL)

   INTEGER, INTENT(IN)     :: MSTART(IHMAX+1), IND(MSC*MDC)
   INTEGER, INTENT(OUT)    :: IMO(MSC*MDC), NPART
   INTEGER, INTENT(INOUT)  :: IMD(MSC*MDC), IQ(2*MSC*MDC+1)
   REAL, INTENT(IN)        :: ZP(MSC*MDC), ZPMAX

   INTEGER, PARAMETER      :: MASK = -2, INIT = -1, IWSHED = 0, IFICT_PIXEL = -100
   INTEGER                 :: IC_LABEL, M, IH, MSAVE, MEND, NSPC, &
      IP, I, IPP, IC_DIST, IPPP, JL, JN, IPT, J, &
      IQ_START, IQ_END, NCNT, IMO_IPP, LAB
   REAL                    :: EP1, DIFF
   LOGICAL                 :: HAS_WSHED, HAS_ZERO

   NSPC      = MSC * MDC
   IMO       = INIT
   IC_LABEL  = 0
   IMD       = 0
   HAS_WSHED = .FALSE.

! 1.  Loop over levels

   DO IH = 1, IHMAX
      MSAVE = MSTART(IH)
      MEND  = MSTART(IH+1) - 1
      IF ( MSAVE .GT. MEND ) CYCLE

!     All remaining pixels lie in the last non-empty level, and only one
!     basin exists without watershed pixels: every remaining pixel must
!     join basin 1.
      IF ( MEND .EQ. NSPC .AND. IC_LABEL .EQ. 1 .AND. .NOT. HAS_WSHED ) THEN
         DO M = MSAVE, MEND
            IMO(IND(M)) = 1
         END DO
         EXIT
      END IF

!     Single-pixel level: assign directly from neighbours without queue or IMD.
      IF ( MSAVE .EQ. MEND ) THEN
         IP   = IND(MSAVE)
         LAB  = MASK
         NCNT = NEIGH_CNT(IP)
         DO I = 1, NCNT
            IMO_IPP = IMO(NEIGH8(I, IP))
            IF ( IMO_IPP .GE. 0 ) THEN
               IF ( IMO_IPP .GT. 0 ) THEN
                  IF ( LAB .EQ. MASK .OR. LAB .EQ. IWSHED ) THEN
                     LAB = IMO_IPP
                  ELSE IF ( LAB .NE. IMO_IPP ) THEN
                     LAB       = IWSHED
                     HAS_WSHED = .TRUE.
                  END IF
               ELSE IF ( LAB .EQ. MASK ) THEN
                  LAB       = IWSHED
                  HAS_WSHED = .TRUE.
               END IF
            END IF
         END DO
         IF ( LAB .EQ. MASK ) THEN
            IC_LABEL = IC_LABEL + 1
            IMO(IP)  = IC_LABEL
         ELSE
            IMO(IP)  = LAB
         END IF
         CYCLE
      END IF

      IQ_START = 1
      IQ_END   = 1

! 1.a Pixels at level IH

      DO M = MSAVE, MEND
         IP      = IND(M)
         IMO(IP) = MASK
         NCNT    = NEIGH_CNT(IP)
         DO I = 1, NCNT
            IF ( IMO(NEIGH8(I, IP)) .GE. 0 ) THEN
               IMD(IP)    = 1
               IQ(IQ_END) = IP
               IQ_END     = IQ_END + 1
               EXIT
            END IF
         END DO
      END DO

! 1.b Process the queue

      IF ( IQ_START .NE. IQ_END ) THEN
         IC_DIST    = 1
         IQ(IQ_END) = IFICT_PIXEL
         IQ_END     = IQ_END + 1

         DO
            IP       = IQ(IQ_START)
            IQ_START = IQ_START + 1

            IF ( IP .EQ. IFICT_PIXEL ) THEN
               IF ( IQ_START .EQ. IQ_END ) THEN
                  EXIT
               ELSE
                  IQ(IQ_END) = IFICT_PIXEL
                  IQ_END     = IQ_END + 1
                  IC_DIST    = IC_DIST + 1
                  IP         = IQ(IQ_START)
                  IQ_START   = IQ_START + 1
               END IF
            END IF

            NCNT = NEIGH_CNT(IP)
            DO I = 1, NCNT
               IPP     = NEIGH8(I, IP)
               IMO_IPP = IMO(IPP)
               IF ( IMO_IPP .EQ. INIT ) CYCLE

               IF ( IMO_IPP .GE. 0 ) THEN
                  IF ( IMD(IPP) .LT. IC_DIST ) THEN
                     IF ( IMO_IPP .GT. 0 ) THEN
                        IF ( IMO(IP) .EQ. MASK .OR. IMO(IP) .EQ. IWSHED ) THEN
                           IMO(IP) = IMO_IPP
                        ELSE IF ( IMO(IP) .NE. IMO_IPP ) THEN
                           IMO(IP)   = IWSHED
                           HAS_WSHED = .TRUE.
                        END IF
                     ELSE IF ( IMO(IP) .EQ. MASK ) THEN
                        IMO(IP)   = IWSHED
                        HAS_WSHED = .TRUE.
                     END IF
                  END IF
               ELSE IF ( IMD(IPP) .EQ. 0 ) THEN
                  IMD(IPP)   = IC_DIST + 1
                  IQ(IQ_END) = IPP
                  IQ_END     = IQ_END + 1
               END IF
            END DO
         END DO
      END IF

! 1.c Check for mask values in IMO to identify new basins

      DO M = MSAVE, MEND
         IP      = IND(M)
         IMD(IP) = 0

         IF ( IMO(IP) .EQ. MASK ) THEN
            IC_LABEL = IC_LABEL + 1
            IQ_START = 1
            IQ_END   = 2
            IQ(1)    = IP
            IMO(IP)  = IC_LABEL

            DO WHILE ( IQ_START .NE. IQ_END )
               IPP      = IQ(IQ_START)
               IQ_START = IQ_START + 1
               NCNT     = NEIGH_CNT(IPP)
               DO I = 1, NCNT
                  IPPP = NEIGH8(I, IPP)
                  IF ( IMO(IPPP) .EQ. MASK ) THEN
                     IQ(IQ_END) = IPPP
                     IQ_END     = IQ_END + 1
                     IMO(IPPP)  = IC_LABEL
                  END IF
               END DO
            END DO
         END IF
      END DO

   END DO

! 2.  Find nearest neighbor of 0 watershed points and replace

   IF ( HAS_WSHED ) THEN
      DO J = 1, 5
         HAS_ZERO = .FALSE.
         DO JL = 1, NSPC
            IF ( IMO(JL) .EQ. 0 ) THEN
               IPT  = -1
               EP1  = ZPMAX
               NCNT = NEIGH_CNT(JL)
               DO JN = 1, NCNT
                  IPP = NEIGH8(JN, JL)
                  IF ( IMO(IPP) .NE. 0 ) THEN
                     DIFF = ABS ( ZP(JL) - ZP(IPP) )
                     IF ( DIFF .LE. EP1 ) THEN
                        EP1 = DIFF
                        IPT = IPP
                     END IF
                  END IF
               END DO
               IF ( IPT .GT. 0 ) THEN
                  IMD(JL) = IMO(IPT)
               ELSE
                  IMD(JL)  = 0
                  HAS_ZERO = .TRUE.
               END IF
            ELSE
               IMD(JL) = IMO(JL)
            END IF
         END DO
         IMO = IMD
         IF ( .NOT. HAS_ZERO ) EXIT
      END DO
   END IF

   NPART = IC_LABEL

   RETURN
end subroutine PT_FLD_WS

!************************************************************************
!                                                                      *
SUBROUTINE PT_FLD ( IMI, IND, IMO, ZP, NPART )
!                                                                      *
!************************************************************************

   USE swan_spectral_grid, ONLY: MSC, MDC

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
!     41.62: Andre van der Westhuysen, based on code by H.L. Tolman
!
!  1. Updates
!
!     41.62, Nov. 15: New subroutine
!
!  2. Purpose
!
!     This subroutine does incremental flooding of the image to
!     determine the watershed image
!
!  3. Method
!
!     ---
!
!  4. Modules used
!
!     ---

   IMPLICIT NONE(TYPE, EXTERNAL)

!  5. Argument variables
!
!       IMI     I.A.   I   Input discretized spectrum
!       IND     I.A.   I   Sorted addresses
!       IMO     I.A.   O   Output partitioned spectrum
!       ZP      R.A.   I   Spectral array
!       NPART   Int.   O   Number of partitions found

   INTEGER, INTENT(IN)     :: IMI(MSC*MDC), IND(MSC*MDC)
   INTEGER, INTENT(OUT)    :: IMO(MSC*MDC), NPART
   REAL, INTENT(IN)        :: ZP(MSC*MDC)

!  6. Parameter variables
!
!     ---
!
!  7. Local variables

   INTEGER, SAVE :: IENT = 0
   INTEGER                 :: MASK, INIT, IWSHED, IMD(MSC*MDC), &
      IC_LABEL, IFICT_PIXEL, M, IH, MSAVE, MEND, NSPC, &
      IP, I, IPP, IC_DIST, IPPP, &
      JL, JN, IPT, J
   INTEGER                 :: IQ(2*MSC*MDC+1), IQ_START, IQ_END
   REAL                    :: ZPMAX, EP1, DIFF
   LOGICAL                 :: HAS_WSHED, HAS_ZERO

!  8. Subroutines and functions used
!
!     ---
!
!  9. Subroutines and functions calling
!
!     SWPART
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

   IF (LTRACE) CALL STRACE (IENT, 'PT_FLD')
! -------------------------------------------------------------------- /
! 0.  Initializations

   NSPC        = MSC * MDC
   MASK        = -2
   INIT        = -1
   IWSHED      =  0
   IMO         = INIT
   IC_LABEL    =  0
   IMD         =  0
   IFICT_PIXEL = -100

   IQ_START    =  1
   IQ_END      =  1
   HAS_WSHED   = .FALSE.

   ZPMAX       = MAXVAL ( ZP )

! -------------------------------------------------------------------- /
! 1.  Loop over levels

   M      =  1

   DO IH=1, IHMAX
      IF ( M .GT. NSPC ) EXIT
      IF ( IMI(IND(M)) .NE. IH ) CYCLE
      MSAVE    = M
      IQ_START = 1
      IQ_END   = 1

! 1.a Pixels at level IH

      DO
         IP     = IND(M)
         IF ( IMI(IP) .NE. IH ) EXIT

!     Flag the point, if it stays flagge, it is a separate minimum

         IMO(IP) = MASK

!     Consider neighbors
!     If there is neighbor, set distance and add to queue

         DO I=1, NEIGH(9,IP)
            IPP    = NEIGH(I,IP)
            IF ( IMO(IPP) .GE. 0 ) THEN
               IMD(IP) = 1
               IQ(IQ_END) = IP
               IQ_END = IQ_END + 1
               EXIT
            END IF
         END DO

         M = M + 1
         IF ( M .GT. NSPC ) EXIT

      END DO
      MEND = M - 1

! 1.b Process the queue

      IF ( IQ_START .NE. IQ_END ) THEN
         IC_DIST = 1
         IQ(IQ_END) = IFICT_PIXEL
         IQ_END = IQ_END + 1

         DO
            IP = IQ(IQ_START)
            IQ_START = IQ_START + 1

!     Check for end of processing

            IF ( IP .EQ. IFICT_PIXEL ) THEN
               IF ( IQ_START .EQ. IQ_END ) THEN
                  EXIT
               ELSE
                  IQ(IQ_END) = IFICT_PIXEL
                  IQ_END = IQ_END + 1
                  IC_DIST = IC_DIST + 1
                  IP = IQ(IQ_START)
                  IQ_START = IQ_START + 1
               END IF
            END IF

!     Process queue

            DO I=1, NEIGH(9,IP)
               IPP = NEIGH(I,IP)

!     Check for labeled watersheds or basins

               IF ( (IMD(IPP).LT.IC_DIST) .AND. (IMO(IPP).GE.0) ) THEN

                  IF ( IMO(IPP) .GT. 0 ) THEN

                     IF ((IMO(IP) .EQ. MASK) .OR. (IMO(IP) .EQ. &
                        IWSHED)) THEN
                        IMO(IP) = IMO(IPP)
                     ELSE IF (IMO(IP) .NE. IMO(IPP)) THEN
                        IMO(IP) = IWSHED
                        HAS_WSHED = .TRUE.
                     END IF

                  ELSE IF (IMO(IP) .EQ. MASK) THEN

                     IMO(IP) = IWSHED
                     HAS_WSHED = .TRUE.

                  END IF

               ELSE IF ( (IMO(IPP).EQ.MASK) .AND. (IMD(IPP).EQ.0) ) THEN

                  IMD(IPP) = IC_DIST + 1
                  IQ(IQ_END) = IPP
                  IQ_END = IQ_END + 1

               END IF

            END DO

         END DO
      END IF

! 1.c Check for mask values in IMO to identify new basins

      DO M = MSAVE, MEND
         IP     = IND(M)
         IMD(IP) = 0

         IF (IMO(IP) .EQ. MASK) THEN

! ... New label for pixel

            IC_LABEL = IC_LABEL + 1
            IQ_START = 1
            IQ_END   = 2
            IQ(1)    = IP
            IMO(IP)  = IC_LABEL

! ... and all connected to it ...

            DO WHILE ( IQ_START .NE. IQ_END )
               IPP = IQ(IQ_START)
               IQ_START = IQ_START + 1

               DO I=1, NEIGH(9,IPP)
                  IPPP   = NEIGH(I,IPP)
                  IF ( IMO(IPPP) .EQ. MASK ) THEN
                     IQ(IQ_END) = IPPP
                     IQ_END = IQ_END + 1
                     IMO(IPPP) = IC_LABEL
                  END IF
               END DO

            END DO

         END IF

      END DO
      M = MEND + 1

   END DO

! -------------------------------------------------------------------- /
! 2.  Find nearest neighbor of 0 watershed points and replace
!     use original input to check which group to affiliate with 0
!     Soring changes first in IMD to assure symetry in adjustment

   IF ( HAS_WSHED ) THEN
      DO J=1, 5
         HAS_ZERO = .FALSE.
         DO JL=1 , NSPC
            IF ( IMO(JL) .EQ. 0 ) THEN
               IPT    = -1
               EP1    = ZPMAX
               DO JN=1, NEIGH (9,JL)
                  DIFF   = ABS ( ZP(JL) - ZP(NEIGH(JN,JL)))
                  IF ( (DIFF.LE.EP1) .AND. (IMO(NEIGH(JN,JL)).NE.0) ) THEN
                     EP1    = DIFF
                     IPT    = JN
                  END IF
               END DO
               IF ( IPT .GT. 0 ) THEN
                  IMD(JL) = IMO(NEIGH(IPT,JL))
               ELSE
                  IMD(JL) = 0
                  HAS_ZERO = .TRUE.
               END IF
            ELSE
               IMD(JL) = IMO(JL)
            END IF
         END DO
         IMO    = IMD
         IF ( .NOT. HAS_ZERO ) EXIT
      END DO
   END IF

   NPART = IC_LABEL

   RETURN

!     end of subroutine PT_FLD
end subroutine PT_FLD

!************************************************************************
!                                                                      *
SUBROUTINE PTMEAN ( NPI, IMO, ZP, DEPTH, UABS, UDIR, WN, &
   SPCSIG, SPCDIR, NPO, XP, DIMXP, PMAP )
!                                                                      *
!************************************************************************

   USE swan_spectral_grid, ONLY: MSC, MDC, DDIR, FRINTF
   USE swan_math_constants, ONLY: PI2, DEGRAD
   USE swan_math_constants
   USE swan_io_units, ONLY: PRINTF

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
!     41.62: Andre van der Westhuysen, based on code by Barbara Tracy
!            and H.L. Tolman, with contributions by M. Szyszka
!
!  1. Updates
!
!     41.62, Nov. 15: New subroutine
!
!  2. Purpose
!
!     Compute mean parameters per partition
!
!  3. Method
!
!     ---
!
!  4. Modules used
!
!     ---

   IMPLICIT NONE(TYPE, EXTERNAL)

!  5. Argument variables
!
!       NPI     Int.   I   Number of partitions found
!       IMO     I.A.   I   Partition map
!       ZP      R.A.   I   Input spectrum
!       DEPTH   Real   I   Water depth
!       UABS    Real   I   Wind speed
!       UDIR    Real   I   Wind direction (Cartesian)                     41.62
!       WN      R.A.   I   Wavenumebers for each frequency
!       SPCDIR  REAL   I   Spectral directions                            41.62
!       SPCSIG  REAL   I   Spectral frequencies                           41.62
!       NPO     Int.   O   Number of partitions with mean parameters
!       XP      R.A.   O   Array with output parameters
!       DIMXP   int.   I   Second dimesion of XP
!       PMAP    I.A.   O   Mapping between orig. and combined partitions

   INTEGER, INTENT(IN)     :: NPI, IMO(MSC*MDC), DIMXP
   INTEGER, INTENT(OUT)    :: NPO, PMAP(DIMXP)
   REAL, INTENT(IN)        :: ZP(MSC*MDC), DEPTH, UABS, UDIR, WN(MSC)
   REAL, INTENT(OUT)       :: XP(7,0:DIMXP)
   REAL, INTENT(IN)        :: SPCDIR(MDC,6)
   REAL, INTENT(IN)        :: SPCSIG(MSC)

!  6. Parameter variables
!
!     ---
!
!  7. Local variables

   INTEGER, SAVE :: IENT = 0
   INTEGER                 :: IS, ITH, ISP, IP, IFPMAX(0:NPI)
   REAL                    :: SUMF(0:MSC+1,0:NPI), SUMFW(MSC,0:NPI), &
      SUMFX(MSC,0:NPI), SUMFY(MSC,0:NPI), &
      SUME(0:NPI), SUMEW(0:NPI), &
      SUMEX(0:NPI), SUMEY(0:NPI), &
      EFPMAX(0:NPI), FCDIR(MDC)
   REAL                    :: SUMFK(MSC,0:NPI), SUMEK(0:NPI)
   REAL                    :: HS, XL, XH, XL2, XH2, EL, EH, DENOM, &
      SIGP, UPAR, C(MSC), RD, FACT, WNP(MSC), SIGMID
   REAL                    :: DS

!  8. Subroutines and functions used
!
!     ---
!
!  9. Subroutines and functions calling
!
!     SWPART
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

   IF (LTRACE) CALL STRACE (IENT, 'PTMEAN')
! -------------------------------------------------------------------- /
! 1.  Check on need of processing

   NPO    = 0
   XP     = 0.

   IF ( NPI .EQ. 0 ) RETURN

! -------------------------------------------------------------------- /
! 2.  Initialize arrays

   SUMF   = 0.
   SUMFW  = 0.
   SUMFX  = 0.
   SUMFY  = 0.
   SUMFK  = 0.
   SUME   = 0.
   SUMEW  = 0.
   SUMEX  = 0.
   SUMEY  = 0.
   SUMEK  = 0.
   IFPMAX = 0
   EFPMAX = 0.

   DO IS=1, MSC
      C(IS)  = SPCSIG(IS) / WN(IS)
   END DO

   DO ITH=1, MDC
      UPAR   = WSMULT * UABS * MAX(0.,COS(SPCDIR(ITH,1)-DEGRAD*UDIR))
      IF ( UPAR .LT. C(MSC) ) THEN
         FCDIR(ITH) = SPCSIG(MSC)*(1+FRINTF)
      ELSE
         DO IS=MSC-1, 2, -1
            IF ( UPAR .LT. C(IS) ) EXIT
         END DO
         RD     = (C(IS)-UPAR) / (C(IS)-C(IS+1))
         IF ( RD .LT. 0 ) THEN
            IS     = 0
            RD     = MAX ( 0., RD+1. )
         END IF
         IF (IS.EQ.0) THEN
            FCDIR(ITH) = SPCSIG(1)
         ELSE
            FCDIR(ITH) = RD*SPCSIG(IS+1) + (1.-RD)*SPCSIG(IS)
         END IF
      END IF
   END DO

! -------------------------------------------------------------------- /
! 3.  Spectral integrals and preps
! 3.a Integrals
!     NOTE: Factor DDIR only used in Hs computation

   DO IS = 2, MSC
      WNP(IS) = WN(IS)**OUTPAR(3)
   END DO

   DO IS=2, MSC
      DS     = SPCSIG(IS) * FRINTF
      SIGMID = 0.5*(SPCSIG(IS-1)+SPCSIG(IS))
      DO ITH=1, MDC
         ISP    = IS + (ITH-1)*MSC
         IF ( ZP(ISP) .EQ. 0. ) CYCLE
         IP     = IMO(ISP)
         FACT   = MAX ( 0. , MIN ( 1. , &
            1.-( FCDIR(ITH) - SIGMID )/DS) )
         SUMF (IS, 0) = SUMF (IS, 0) + ZP(ISP)
         SUMFW(IS, 0) = SUMFW(IS, 0) + ZP(ISP) * FACT
         SUMFX(IS, 0) = SUMFX(IS, 0) + ZP(ISP) * SPCDIR(ITH,2)
         SUMFY(IS, 0) = SUMFY(IS, 0) + ZP(ISP) * SPCDIR(ITH,3)
         SUMFK(IS, 0) = SUMFK(IS, 0) + ZP(ISP) * WNP(IS)
         IF ( IP .EQ. 0 ) CYCLE
         SUMF (IS,IP) = SUMF (IS,IP) + ZP(ISP)
         SUMFW(IS,IP) = SUMFW(IS,IP) + ZP(ISP) * FACT
         SUMFX(IS,IP) = SUMFX(IS,IP) + ZP(ISP) * SPCDIR(ITH,2)
         SUMFY(IS,IP) = SUMFY(IS,IP) + ZP(ISP) * SPCDIR(ITH,3)
         SUMFK(IS,IP) = SUMFK(IS,IP) + ZP(ISP) * WNP(IS)
      END DO
   END DO
!>      SUMF(MSC+1,:) = SUMF(MSC,:) * FACHFE                                41.62 !Tail addition deativated

   DO IP=0, NPI
      DO IS=2, MSC
         DS = SPCSIG(IS) * FRINTF
!          SUME (IP) = SUME (IP) + SUMF (IS,IP) * DS
!          SUMEW(IP) = SUMEW(IP) + SUMFW(IS,IP) * DS
!          SUMEX(IP) = SUMEX(IP) + SUMFX(IS,IP) * DS
!          SUMEY(IP) = SUMEY(IP) + SUMFY(IS,IP) * DS
         !Replaced original with more accurate trapezoidal rule
         SUME (IP) = SUME (IP) + 0.5*(SPCSIG(IS)*SUMF(IS,IP) + &
            SPCSIG(IS-1)*SUMF(IS-1,IP))*DS
         SUMEW(IP) = SUMEW(IP) + 0.5*(SPCSIG(IS)*SUMFW(IS,IP) + &
            SPCSIG(IS-1)*SUMFW(IS-1,IP))*DS
         SUMEX(IP) = SUMEX(IP) + 0.5*(SPCSIG(IS)*SUMFX(IS,IP) + &
            SPCSIG(IS-1)*SUMFX(IS-1,IP))*DS
         SUMEY(IP) = SUMEY(IP) + 0.5*(SPCSIG(IS)*SUMFY(IS,IP) + &
            SPCSIG(IS-1)*SUMFY(IS-1,IP))*DS
         SUMEK(IP) = SUMEK(IP) + 0.5*(SPCSIG(IS)*SUMFK(IS,IP) + &
            SPCSIG(IS-1)*SUMFK(IS-1,IP))*DS
         IF ( SUMF(IS,IP) .GT. EFPMAX(IP) ) THEN
            IFPMAX(IP) = IS
            EFPMAX(IP) = SUMF(IS,IP)
         END IF
      END DO
   END DO

! -------------------------------------------------------------------- /
! 4.  Compute pars

   NPO    = -1

   DO IP=0, NPI

      HS     = 4. * SQRT ( SUME(IP) * DDIR )
      IF ( HS .LT. HSPMIN ) CYCLE

      XL     = 1./(1+FRINTF) - 1.
      XH     = FRINTF
      XL2    = XL**2
      XH2    = XH**2
      EL     = SUMF(IFPMAX(IP)-1,IP) - SUMF(IFPMAX(IP),IP)
      EH     = SUMF(IFPMAX(IP)+1,IP) - SUMF(IFPMAX(IP),IP)
      DENOM  = XL*EH - XH*EL
      SIGP   = SPCSIG(IFPMAX(IP)) * ( 1. + 0.5 * ( XL2*EH - XH2*EL ) &
         / SIGN ( MAX(ABS(DENOM),1.E-15) , DENOM ) )

      IF ( NPO .GE. DIMXP ) THEN
         !$OMP CRITICAL(PTMEAN_ERR)
         WRITE (PRINTF,"(/' *** ERROR IN PTMEAN :'/ '     XP ARRAY TOO SMALL AT PARTITION',I6/)") NPO+1
         !$OMP END CRITICAL(PTMEAN_ERR)
         RETURN
      END IF
      NPO       = NPO + 1
      IF (IP.GT.0) PMAP(NPO) = IP
      XP(1,NPO) = HS
      XP(2,NPO) = PI2 / SIGP
!>        XP(3,NPO) = PI2 / WNP
      IF ( SUMEK(IP) .GT. 0 ) THEN
         XP(3,NPO) = PI2 * (SUME(IP) / SUMEK(IP)) ** (1./OUTPAR(3))
      ELSE
         XP(3,NPO) = 0.
      END IF
      XP(4,NPO) = MOD( 630.-ATAN2(SUMEY(IP),SUMEX(IP))/DEGRAD , 360. )
      XP(5,NPO) = (1/DEGRAD) * SQRT ( MAX ( 0. , 2. * ( 1. - SQRT ( &
         MAX(0.,(SUMEX(IP)**2+SUMEY(IP)**2)/SUME(IP)**2) ) ) ) )
      XP(6,NPO) = SUMEW(IP) / SUME(IP)
      IF ( XP(3,NPO) .GT. 0. ) THEN
         XP(7,NPO) = HS / XP(3,NPO)
      ELSE
         XP(7,NPO) = 0.
      END IF

   END DO

   RETURN

! Formats

!     end of subroutine PTMEAN
end subroutine PTMEAN

!************************************************************************
!                                                                      *
SUBROUTINE PTMEAN_WS ( NPI, IMO, ZP, DEPTH, UABS, UDIR, WN, &
   SPCSIG, SPCDIR, NPO, XP, DIMXP, PMAP, WS )
!                                                                      *
!************************************************************************

   USE swan_spectral_grid, ONLY: MSC, MDC, DDIR, FRINTF
   USE swan_math_constants, ONLY: PI2, DEGRAD
   USE swan_io_units, ONLY: PRINTF

   IMPLICIT NONE(TYPE, EXTERNAL)

   INTEGER, INTENT(IN)              :: NPI, IMO(MSC*MDC), DIMXP
   INTEGER, INTENT(OUT)             :: NPO, PMAP(DIMXP)
   REAL, INTENT(IN)                 :: ZP(MSC*MDC), DEPTH, UABS, UDIR, WN(MSC)
   REAL, INTENT(INOUT)              :: XP(7,0:DIMXP)
   REAL, INTENT(IN)                 :: SPCDIR(MDC,6)
   REAL, INTENT(IN)                 :: SPCSIG(MSC)
   TYPE(swpart_ws_t), INTENT(INOUT) :: WS

   INTEGER :: IS, ITH, ISP, IP, BASE
   REAL    :: HS, XL, XH, XL2, XH2, EL, EH, DENOM, &
      SIGP, UPAR, RD, FACT, DS, COSU, SINU, &
      COS_TH, SIN_TH, FCD, ZVAL, INV_OUTP3, E_IS, EW_IS, EX_IS, EY_IS, EK_IS
   LOGICAL :: UNIT_OUTP3, HAS_ZERO_IP

   NPO = 0
   IF ( NPI .EQ. 0 ) RETURN

   IF ( WS%npi_cap .LT. NPI ) THEN
      CALL SWPART_WS_ENSURE_NPI ( WS, MSC, NPI )
   END IF

   WS%sumf(0:MSC+1, 0:NPI) = 0.
   WS%sumfw(1:MSC,  0:NPI) = 0.
   WS%sumfx(1:MSC,  0:NPI) = 0.
   WS%sumfy(1:MSC,  0:NPI) = 0.
   WS%sumfk(1:MSC,  0:NPI) = 0.
   WS%sume(0:NPI)          = 0.
   WS%sumew(0:NPI)         = 0.
   WS%sumex(0:NPI)         = 0.
   WS%sumey(0:NPI)         = 0.
   WS%sumek(0:NPI)         = 0.
   WS%ifpmax(0:NPI)        = 0
   WS%efpmax(0:NPI)        = 0.

   DO IS = 1, MSC
      WS%c(IS) = SPCSIG(IS) / WN(IS)
   END DO

   COSU = COS(DEGRAD * UDIR)
   SINU = SIN(DEGRAD * UDIR)

   DO ITH = 1, MDC
      UPAR = WSMULT * UABS * MAX(0., SPCDIR(ITH,2)*COSU + SPCDIR(ITH,3)*SINU)
      IF ( UPAR .LT. WS%c(MSC) ) THEN
         WS%fcdir(ITH) = SPCSIG(MSC) * (1. + FRINTF)
      ELSE
         DO IS = MSC-1, 2, -1
            IF ( UPAR .LT. WS%c(IS) ) EXIT
         END DO
         RD = (WS%c(IS) - UPAR) / (WS%c(IS) - WS%c(IS+1))
         IF ( RD .LT. 0. ) THEN
            IS = 0
            RD = MAX ( 0., RD + 1. )
         END IF
!        as in PTMEAN: a cutoff below the first frequency is that frequency
         IF ( IS .EQ. 0 ) THEN
            WS%fcdir(ITH) = SPCSIG(1)
         ELSE
            WS%fcdir(ITH) = RD*SPCSIG(IS+1) + (1. - RD)*SPCSIG(IS)
         END IF
      END IF
   END DO

   UNIT_OUTP3 = (OUTPAR(3) .EQ. 1.)
   INV_OUTP3 = 1.
   IF ( UNIT_OUTP3 ) THEN
      DO IS = 2, MSC
         WS%wnp(IS) = WN(IS)
      END DO
   ELSE
      DO IS = 2, MSC
         WS%wnp(IS) = WN(IS)**OUTPAR(3)
      END DO
      INV_OUTP3 = 1. / OUTPAR(3)
   END IF

   DO IS = 2, MSC
      DS             = SPCSIG(IS) * FRINTF
      WS%inv_ds(IS)  = 1. / DS
      WS%half_ds(IS) = 0.5 * DS
      WS%sigm(IS)    = 0.5 * (SPCSIG(IS-1) + SPCSIG(IS))
   END DO

!  Unit-stride sweep over (IS, ITH); accumulate each pixel into its own
!  partition IP only, then form the total (IP=0) by summing partitions.
   HAS_ZERO_IP = .FALSE.
   DO ITH = 1, MDC
      BASE   = (ITH - 1) * MSC
      COS_TH = SPCDIR(ITH, 2)
      SIN_TH = SPCDIR(ITH, 3)
      FCD    = WS%fcdir(ITH)
      DO IS = 2, MSC
         ISP  = BASE + IS
         ZVAL = ZP(ISP)
         IF ( ZVAL .EQ. 0. ) CYCLE
         IP   = IMO(ISP)
         IF ( IP .EQ. 0 ) HAS_ZERO_IP = .TRUE.
         FACT = MAX ( 0., MIN ( 1., 1. - (FCD - WS%sigm(IS)) * WS%inv_ds(IS) ) )
         WS%sumf (IS, IP) = WS%sumf (IS, IP) + ZVAL
         WS%sumfw(IS, IP) = WS%sumfw(IS, IP) + ZVAL * FACT
         WS%sumfx(IS, IP) = WS%sumfx(IS, IP) + ZVAL * COS_TH
         WS%sumfy(IS, IP) = WS%sumfy(IS, IP) + ZVAL * SIN_TH
         WS%sumfk(IS, IP) = WS%sumfk(IS, IP) + ZVAL * WS%wnp(IS)
      END DO
   END DO

   IF ( NPI .EQ. 1 .AND. .NOT. HAS_ZERO_IP ) THEN
      DO IS = 2, MSC
         WS%sumf (IS, 0) = WS%sumf (IS, 1)
         WS%sumfw(IS, 0) = WS%sumfw(IS, 1)
         WS%sumfx(IS, 0) = WS%sumfx(IS, 1)
         WS%sumfy(IS, 0) = WS%sumfy(IS, 1)
         WS%sumfk(IS, 0) = WS%sumfk(IS, 1)
      END DO
   ELSE
      DO IP = 1, NPI
         DO IS = 2, MSC
            WS%sumf (IS, 0) = WS%sumf (IS, 0) + WS%sumf (IS, IP)
            WS%sumfw(IS, 0) = WS%sumfw(IS, 0) + WS%sumfw(IS, IP)
            WS%sumfx(IS, 0) = WS%sumfx(IS, 0) + WS%sumfx(IS, IP)
            WS%sumfy(IS, 0) = WS%sumfy(IS, 0) + WS%sumfy(IS, IP)
            WS%sumfk(IS, 0) = WS%sumfk(IS, 0) + WS%sumfk(IS, IP)
         END DO
      END DO
   END IF

   DO IP = 0, NPI
      E_IS  = 0.
      EW_IS = 0.
      EX_IS = 0.
      EY_IS = 0.
      EK_IS = 0.
      DO IS = 2, MSC
         E_IS  = E_IS  + (SPCSIG(IS)*WS%sumf (IS,IP) + SPCSIG(IS-1)*WS%sumf (IS-1,IP)) * WS%half_ds(IS)
         EW_IS = EW_IS + (SPCSIG(IS)*WS%sumfw(IS,IP) + SPCSIG(IS-1)*WS%sumfw(IS-1,IP)) * WS%half_ds(IS)
         EX_IS = EX_IS + (SPCSIG(IS)*WS%sumfx(IS,IP) + SPCSIG(IS-1)*WS%sumfx(IS-1,IP)) * WS%half_ds(IS)
         EY_IS = EY_IS + (SPCSIG(IS)*WS%sumfy(IS,IP) + SPCSIG(IS-1)*WS%sumfy(IS-1,IP)) * WS%half_ds(IS)
         EK_IS = EK_IS + (SPCSIG(IS)*WS%sumfk(IS,IP) + SPCSIG(IS-1)*WS%sumfk(IS-1,IP)) * WS%half_ds(IS)
         IF ( WS%sumf(IS,IP) .GT. WS%efpmax(IP) ) THEN
            WS%ifpmax(IP) = IS
            WS%efpmax(IP) = WS%sumf(IS,IP)
         END IF
      END DO
      WS%sume(IP)  = E_IS
      WS%sumew(IP) = EW_IS
      WS%sumex(IP) = EX_IS
      WS%sumey(IP) = EY_IS
      WS%sumek(IP) = EK_IS
   END DO

! 4.  Compute pars

   NPO = -1
   XL  = 1. / (1. + FRINTF) - 1.
   XH  = FRINTF
   XL2 = XL**2
   XH2 = XH**2

   DO IP = 0, NPI
      HS = 4. * SQRT ( WS%sume(IP) * DDIR )
      IF ( HS .LT. HSPMIN ) CYCLE

      EL    = WS%sumf(WS%ifpmax(IP)-1, IP) - WS%sumf(WS%ifpmax(IP), IP)
      EH    = WS%sumf(WS%ifpmax(IP)+1, IP) - WS%sumf(WS%ifpmax(IP), IP)
      DENOM = XL*EH - XH*EL
      SIGP  = SPCSIG(WS%ifpmax(IP)) * ( 1. + 0.5 * ( XL2*EH - XH2*EL ) &
         / SIGN ( MAX(ABS(DENOM), 1.E-15), DENOM ) )

      IF ( NPO .GE. DIMXP ) THEN
         !$OMP CRITICAL(PTMEAN_ERR)
         WRITE (PRINTF,"(/' *** ERROR IN PTMEAN :'/ '     XP ARRAY TOO SMALL AT PARTITION',I6/)") NPO+1
         !$OMP END CRITICAL(PTMEAN_ERR)
         RETURN
      END IF
      NPO = NPO + 1
      IF ( IP .GT. 0 ) PMAP(NPO) = IP
      XP(1, NPO) = HS
      XP(2, NPO) = PI2 / SIGP
      IF ( WS%sumek(IP) .GT. 0. ) THEN
         IF ( UNIT_OUTP3 ) THEN
            XP(3, NPO) = PI2 * (WS%sume(IP) / WS%sumek(IP))
         ELSE
            XP(3, NPO) = PI2 * (WS%sume(IP) / WS%sumek(IP)) ** INV_OUTP3
         END IF
      ELSE
         XP(3, NPO) = 0.
      END IF
      XP(4, NPO) = MOD( 630. - ATAN2(WS%sumey(IP), WS%sumex(IP))/DEGRAD, 360. )
      XP(5, NPO) = (1./DEGRAD) * SQRT ( MAX ( 0., 2. * ( 1. - SQRT ( &
         MAX(0., (WS%sumex(IP)**2 + WS%sumey(IP)**2) / WS%sume(IP)**2) ) ) ) )
      XP(6, NPO) = WS%sumew(IP) / WS%sume(IP)
      IF ( XP(3, NPO) .GT. 0. ) THEN
         XP(7, NPO) = HS / XP(3, NPO)
      ELSE
         XP(7, NPO) = 0.
      END IF
   END DO

   RETURN
end subroutine PTMEAN_WS

! End of module SWPARTMD

end module SWPARTMD
