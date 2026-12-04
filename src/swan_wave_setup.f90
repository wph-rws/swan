!  The wave-induced set-up: SETUPP and SETUP2D.
!
!  Upstream keeps these two routines at the end of swancom1, with the rest of
!  the computation. They form a separate computation: once the wave field is
!  known, SETUPP turns the radiation stress into a change of the water level,
!  in a one-dimensional run directly and in a two-dimensional run by solving
!  a Poisson equation in SETUP2D. They are called only from SWCOMP, share no
!  data with the rest of swan_computation, and only SETUPP needs to be
!  visible outside this module. The routines are otherwise as they were in
!  swancom1.f90; doc/upstream-map.json records the move.
!
module swan_wave_setup
   use, intrinsic :: iso_fortran_env, only: real64
   implicit none(type, external)
   private
   public :: SETUPP, cleanup_setup_workspace

!  Shared scratch buffers for the OpenMP-parallel SETUPP and SETUP2D calls
!  inside SWCOMP's active parallel region. Allocated once on the master thread
!  and released by cleanup_setup_workspace() when SWCOMP exits.
!  basin_of(INDX) is the number of the wet basin that grid point INDX lies
!  in, basin_shift(N) the correction that brings the deepest point of basin N
!  to the set-up the user asked for, basin_stack the work list of the search
!  (see SETUP_BASIN_SHIFTS).
   integer, allocatable, save :: basin_of(:), basin_stack(:)
   real, allocatable, save :: basin_shift(:)
   integer, save :: dry_warn_idx_s = 0
   logical, save :: solver_done_s = .false., solver_fallback_s = .false.
   integer, save :: solver_it_s = 0, solver_ixinf_s = 0, solver_iyinf_s = 0
   real(real64), save :: solver_resm_s = 0.0_real64, solver_resm0_s = 0.0_real64
   real(real64), allocatable, save :: s_d(:,:), s_msinv(:,:)
   real(real64), allocatable, save :: s_a1(:,:), s_a2(:,:), s_a3(:,:), s_a4(:,:)
   real(real64), allocatable, save :: s_a5(:,:), s_a6(:,:), s_a7(:,:), s_a8(:,:)
   real(real64), allocatable, save :: s_b(:,:), s_x(:,:)
   real(real64), allocatable, save :: s_r(:,:), s_r0(:,:), s_p(:,:), s_v(:,:)
   real(real64), allocatable, save :: s_s(:,:), s_t(:,:), s_z(:,:)
   real(real64), allocatable, save :: rb_rx(:,:), rb_rr(:,:), rb_rz(:,:), rb_rv(:,:), rb_rw(:,:)
   real(real64), allocatable, save :: rb_rd(:,:), rb_rdinv(:,:), rb_rmsinv(:,:)
   real(real64), allocatable, save :: rb_rp(:,:), rb_bt(:,:)
   real(real64), allocatable, save :: rb_ra1(:,:), rb_ra2(:,:), rb_ra3(:,:), rb_ra4(:,:)
   real(real64), allocatable, save :: rb_ba1(:,:), rb_ba2(:,:), rb_ba3(:,:), rb_ba4(:,:)
   real(real64), allocatable, save :: row_dot_a(:), row_dot_b(:), row_dot_c(:), row_rmax(:)
   integer, allocatable, save :: row_ixinf(:)
contains

subroutine cleanup_setup_workspace()
   if (allocated(basin_of))    deallocate(basin_of)
   if (allocated(basin_stack)) deallocate(basin_stack)
   if (allocated(basin_shift)) deallocate(basin_shift)
   if (allocated(s_d))        deallocate(s_d)
   if (allocated(s_msinv))    deallocate(s_msinv)
   if (allocated(s_a1))       deallocate(s_a1)
   if (allocated(s_a2))       deallocate(s_a2)
   if (allocated(s_a3))       deallocate(s_a3)
   if (allocated(s_a4))       deallocate(s_a4)
   if (allocated(s_a5))       deallocate(s_a5)
   if (allocated(s_a6))       deallocate(s_a6)
   if (allocated(s_a7))       deallocate(s_a7)
   if (allocated(s_a8))       deallocate(s_a8)
   if (allocated(s_b))        deallocate(s_b)
   if (allocated(s_x))        deallocate(s_x)
   if (allocated(s_r))        deallocate(s_r)
   if (allocated(s_r0))       deallocate(s_r0)
   if (allocated(s_p))        deallocate(s_p)
   if (allocated(s_v))        deallocate(s_v)
   if (allocated(s_s))        deallocate(s_s)
   if (allocated(s_t))        deallocate(s_t)
   if (allocated(s_z))        deallocate(s_z)
   if (allocated(rb_rx))      deallocate(rb_rx)
   if (allocated(rb_rr))      deallocate(rb_rr)
   if (allocated(rb_rz))      deallocate(rb_rz)
   if (allocated(rb_rv))      deallocate(rb_rv)
   if (allocated(rb_rw))      deallocate(rb_rw)
   if (allocated(rb_rd))      deallocate(rb_rd)
   if (allocated(rb_rdinv))   deallocate(rb_rdinv)
   if (allocated(rb_rmsinv))  deallocate(rb_rmsinv)
   if (allocated(rb_rp))      deallocate(rb_rp)
   if (allocated(rb_bt))      deallocate(rb_bt)
   if (allocated(rb_ra1))     deallocate(rb_ra1)
   if (allocated(rb_ra2))     deallocate(rb_ra2)
   if (allocated(rb_ra3))     deallocate(rb_ra3)
   if (allocated(rb_ra4))     deallocate(rb_ra4)
   if (allocated(rb_ba1))     deallocate(rb_ba1)
   if (allocated(rb_ba2))     deallocate(rb_ba2)
   if (allocated(rb_ba3))     deallocate(rb_ba3)
   if (allocated(rb_ba4))     deallocate(rb_ba4)
   if (allocated(row_dot_a))  deallocate(row_dot_a)
   if (allocated(row_dot_b))  deallocate(row_dot_b)
   if (allocated(row_dot_c))  deallocate(row_dot_c)
   if (allocated(row_rmax))   deallocate(row_rmax)
   if (allocated(row_ixinf))  deallocate(row_ixinf)
end subroutine cleanup_setup_workspace

!********************************************************************
!                                                                   *
SUBROUTINE SETUPP (KGRPNT, MSTPDA, SETPDA, AC2, DEP2, DEPSAV, &
   SETUP2, XCGRID, YCGRID, SPCSIG, SPCDIR, CONVERGED, ITER_OPT )
!                                                                   *
!********************************************************************

   USE swan_number_formatting, ONLY: INTSTR, NUMSTR
   USE swan_service_interfaces, ONLY: MSGERR, STRACE, TXPBLA
   USE swan_wave_physics, ONLY: KSCIP1
   USE m_propcache, ONLY: prop_cache_valid, prop_kwave, prop_cgo
   USE swan_physics_selection
   USE swan_numerics
   USE swan_physical_settings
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
!     30.70: Nico Booij
!     30.72: IJsbrand Haagsma
!     30.81: Annette Kieftenburg
!     30.82: IJsbrand Haagsma
!     31.03: Annette Kieftenburg
!     31.04: Nico Booij
!     32.01: Roeland Ris
!     32.03: IJsbrand Haagsma
!     34.01: Jeroen Adema
!     40.41: Marcel Zijlema
!
!  1. Updates
!
!     32.01, Sept 97: New Subroutine
!     32.03, Feb. 98: Comma added in FORMAT to prevent compilation error
!     30.72, Feb. 98: Introduced generic names XCGRID, YCGRID and SPCSIG for SWAN
!     30.70, Feb. 98: transformation of radiation stress in 1D case
!     30.82, Oct. 98: Updated description of several variables
!     30.81, Dec. 98: Argument list KSCIP1 adjusted
!     34.01, Feb. 99: Introducing STPNOW
!     30.82, July 99: Corrected argumentlist SETUPP and SETUP2D
!     30.82, July 99: Corrected argumentlist KSCIP1
!     40.41, Oct. 04: common blocks replaced by modules, include files removed
!     40.41, Dec. 04: this routine is reconsidered, cleaned up and moved to SWANCOM1
!
!  2. Purpose
!
!     computes the wave-induced forces and adds the set-up to the depth
!
!  3. Method
!
!     The wave-induced setup is calculated for the one-dimensional
!     mode of SWAN using the following equation:
!
!        d Sxx                d eta
!        ----- +  ( d + eta ) ----- = 0
!         d x                  d x
!
!     This equation is integrated using the forward Euler technique
!
!     For the two-dimensional case, a 2D Poisson equation in general coordinates
!     is solved by means of vertex-centered finite volume method
!
!  4. Argument variables
!
!     AC2       input    action density
!     CONVERGED output   false if the solver for the set-up did not
!                        converge (CSETUP in upstream, a module variable)
!     DEPSAV    input    depth following from original bottom and water level
!     DEP2      i/o      total depth including set-up
!                        on entry: includes previous estimate of set-up
!                        on exit : includes new estimate of set-up
!     KGRPNT    input    indirect addresses for grid points
!     MSTPDA    input    number of (aux.) data per grid point
!                        value is set at 23 in SWANCOM1
!     SETPDA    i/o      auxiliary data for computation of set-up
!                        1: x-comp of force, 2: y-comp of force,
!                        3: radiation stress component RSxx, 4: RSxy,
!                        5: RSyy
!                        SETPDA(*,6..MSTPDA) is used as work array
!     SETUP2    output   computed set-up
!     SPCDIR    input    (*,1); spectral directions (radians)             30.82
!                        (*,2); cosine of spectral directions             30.82
!                        (*,3); sine of spectral directions
!                        (*,4); cosine^2 of spectral directions           30.82
!                        (*,5); cosine*sine of spectral directions        30.82
!                        (*,6); sine^2 of spectral directions             30.82
!     SPCSIG    input    Relative frequencies in computational domain     30.72
!                        in sigma-space
!     XCGRID    input    Coordinates of computational grid in x-direction 30.72
!     YCGRID    input    Coordinates of computational grid in y-direction 30.72

   LOGICAL, INTENT(OUT) :: CONVERGED
   INTEGER, INTENT(IN), OPTIONAL :: ITER_OPT
   INTEGER MSTPDA, KGRPNT(MXC,MYC)

   REAL    AC2(MDC,MSC,MCGRD)
   REAL    DEP2(MCGRD)
   REAL    DEPSAV(MCGRD)
   REAL    SETPDA(MCGRD,MSTPDA)
   REAL    SETUP2(MCGRD)
   REAL    SPCDIR(MDC,6)
   REAL    SPCSIG(MSC)
   REAL    XCGRID(MXC,MYC), YCGRID(MXC,MYC)

!  5. Parameter variables
!
!     ---
!
!  6. Local variables
!
!     CG          group velocity
!     CHARS       array to pass character info to MSGERR
!     CK          CGO*KWAVE
!     DDET        determinant
!     DEPLOC      local depth
!     DIX         di/dx
!     DIY         di/dy
!     DJX         dj/dx
!     DJY         dj/dy
!     DP1         depth in point i in 1-D case
!     DP2         depth in point i+1 in 1-D case
!     DS2         square of mesh length in x- or y-direction
!     DXI         dx/di
!     DXJ         dx/dj
!     DYI         dy/di
!     DYJ         dy/dj
!     ELOC        local energy
!     ETA1        setup in  point i in 1-D case
!     ETA2        setup in  point i+1 in 1-D case
!     ID          counter in directional space
!     IENT        number of entries
!     IF1         first non-character in string1
!     IL1         last non-character in string1
!     INDX        address of current grid point (ix,iy)
!     INDXB       address of grid point (ix,iy-1)
!     INDXL       address of grid point (ix-1,iy)
!     INDXR       address of grid point (ix+1,iy)
!     INDXU       address of grid point (ix,iy+1)
!     IS          counter in frequency space
!     IX          counter in x-direction
!     IXLO        counter in x-direction for neighbouring grid point
!     IXUP        counter in x-direction for neighbouring grid point
!     IY          counter in y-direction
!     IYLO        counter in y-direction for neighbouring grid point
!     IYUP        counter in y-direction for neighbouring grid point
!     K           wavenumber
!     LINK        counter for neighbouring grid points
!     MSGSTR      string to pass message to call MSGERR
!     N           CGroup/CPhase
!     ND          derivative of N with respect to depth
!     NEIGHB      boolean variable indicating whether neighbouring point is wet
!     RRDI        1/number of steps in i-direction
!     RRDJ        1/number of steps in j-direction
!     RSXX        xx-component of the radiation stress
!     RSXXI       derivative of RSXX in i-direction
!     RSXXJ       derivative of RSXX in j-direction
!     RSXY        xy-component of the radiation stress
!     RSXYI       derivative of RSXY in i-direction
!     RSXYJ       derivative of RSXY in j-direction
!     RSYY        yy-component of the radiation stress
!     RSYYI       derivative of RSYY in i-direction
!     RSYYJ       derivative of RSYY in j-direction
!     SIG         dummy variable for frequency
!     SXX1        radiation stress in  point i in 1-D case
!     SXX2        radiation stress in  point i+1 in 1-D case

   INTEGER, SAVE :: IENT = 0
   INTEGER  INDXR, INDXU, INDXB, &
      ID, INDX, INDXL, IS, IX, &
      IXLO, IXUP, IY, IYLO, IYUP, LINK

   REAL     CK, DDET, DEPLOC, DIX, DIY, DJX, DJY, &
      DP1, DP2, DS2, DXI, DXJ, DYI, DYJ, ELOC, ETA1, ETA2, &
      RRDI, RRDJ, RSXX,  RSXXI, RSXXJ, RSXY, &
      RSXYI, RSXYJ, RSYY, RSYYI, RSYYJ, &
      SXX1  ,SXX2
   REAL     CG(MSC), K(MSC), N(MSC), ND(MSC)
   REAL     AC_CK(MDC), AC_E(MDC)
   REAL     S_E, S_C2, S_CS, S_S2, SIG_IS, HALF_SIG, FAC_DF, W_CK, W_E
   INTEGER  IF1, IL1, ITER_VAL, ICOL, ICOL_MAX
   CHARACTER(LEN=20) CHARS(1)
   CHARACTER(LEN=80) MSGSTR

   LOGICAL  NEIGHB, USE_PROP_CACHE

   ITER_VAL = 1
   IF (PRESENT(ITER_OPT)) ITER_VAL = ITER_OPT
   USE_PROP_CACHE = IMUD.EQ.0 .AND. prop_cache_valid .AND. ALLOCATED(prop_kwave) .AND. ALLOCATED(prop_cgo)

   !$OMP MASTER
   CONVERGED = .TRUE.
   dry_warn_idx_s = 0
   !$OMP END MASTER
   !$OMP BARRIER

!  8. Subroutines used
!
!     INTSTR           Converts integer to string
!     KSCIP1           Calculates KWAVE, CGO
!     MSGERR           Writes error message
!     SETUP2D          Computation of the change of waterlevel by waves,
!                      a 2D Poisson equation in general coordinates is solved
!     STRACE           Tracing routine for debugging
!     TXPBLA           Removes leading and trailing blanks in string      40.41
!
!  9. Subroutines calling
!
!     SWCOMP
!
! 10. Error messages
!
!     setup in dry point is unequal to zero
!
! 11. Remarks
!
! 12. Structure
!
!     ---------------------------------------------------------
!     For all grid points do
!         If depth > DEPMIN
!         Then Integrate over spectrum to compute RSxx, RSxy, RSyy
!     ---------------------------------------------------------
!     If one-dimensional mode of SWAN
!     Then Calculate Setup in all grid points
!     Else Call SETUP2 to compute setup in all grid points
!     ---------------------------------------------------------
!     For every wet basin: the set-up in its deepest point, minus the
!     set-up the user asked for there, is the correction of that basin
!     For all grid points do
!         If dep2 > DEPMIN
!            SETUP2 := SETUP2 - correction of its basin
!         If dep2 > DEPMIN
!            compute new value for DEP2
!     ---------------------------------------------------------
!     For all grid points do
!         If depth < DEPMIN
!         Then If water level + setup in neighbouring point above
!                   bottom level in current point
!              Then make depth equal to neighbouring water level
!                   + SETUP - bottom level in current point
!     ---------------------------------------------------------
!
! 13. Source text
!
!************************************************************************

   !$OMP MASTER
   CALL STRACE (IENT, 'SETUPP')
   !$OMP END MASTER

!     --- initialize SETPDA array (keep columns 16..23 holding grid-fixed
!         JCTA across outer iterations once built on ITER=1)
   ICOL_MAX = MERGE(MSTPDA, MIN(15, MSTPDA), ITER_VAL.LE.1)
   !$OMP DO SCHEDULE(STATIC)
   DO ICOL = 1, ICOL_MAX
      SETPDA(1:MCGRD, ICOL) = 0.
   END DO
   !$OMP END DO

   FAC_DF = DDIR * FRINTF

   !$OMP DO SCHEDULE(STATIC)
   DO IY = 1, MYC
      DO IX = 1, MXC
         INDX = KGRPNT(IX,IY)
         IF (INDX.GT.1) THEN
            IF (DEP2(INDX).GT.DEPMIN) THEN

!             --- compute radiation stress components RSXX, RSXY and RSYY

               DEPLOC = DEP2(INDX)
               IF (.NOT.USE_PROP_CACHE) THEN
                  CALL KSCIP1 (MSC, SPCSIG, DEPLOC, K, CG, N, ND)
               END IF
               AC_CK = 0.
               AC_E  = 0.
               DO IS = 1, MSC
                  SIG_IS = SPCSIG(IS)
                  HALF_SIG = 0.5 * SIG_IS
                  IF (USE_PROP_CACHE) THEN
                     CK = prop_cgo(IS,INDX) * prop_kwave(IS,INDX)
                  ELSE
                     CK = CG(IS) * K(IS)
                  END IF
                  W_CK = SIG_IS * CK
                  W_E  = SIG_IS * (CK - HALF_SIG)
                  !$OMP SIMD PRIVATE(ELOC)
                  DO ID = 1, MDC
                     ELOC = AC2(ID,IS,INDX)
                     AC_CK(ID) = AC_CK(ID) + W_CK * ELOC
                     AC_E(ID)  = AC_E(ID)  + W_E  * ELOC
                  END DO
               END DO
               S_E  = 0.
               S_C2 = 0.
               S_CS = 0.
               S_S2 = 0.
               !$OMP SIMD REDUCTION(+:S_E, S_C2, S_CS, S_S2)
               DO ID = 1, MDC
                  S_E  = S_E  + AC_E(ID)
                  S_C2 = S_C2 + SPCDIR(ID,4) * AC_CK(ID)
                  S_CS = S_CS + SPCDIR(ID,5) * AC_CK(ID)
                  S_S2 = S_S2 + SPCDIR(ID,6) * AC_CK(ID)
               END DO
               RSXX = S_C2 + S_E
               RSXY = S_CS
               RSYY = S_S2 + S_E

!             --- store radiation stress components in array SETPDA

               IF (ONED) THEN
!               transform to computational direction
                  SETPDA(INDX,3) = FAC_DF * &
                     ((COSPC*RSXX + SINPC*RSXY) * COSPC + &
                     (COSPC*RSXY + SINPC*RSYY) * SINPC)
               ELSE
                  SETPDA(INDX,3) = RSXX * FAC_DF
                  SETPDA(INDX,4) = RSXY * FAC_DF
                  SETPDA(INDX,5) = RSYY * FAC_DF
               ENDIF
            ENDIF
         ENDIF
      ENDDO
   ENDDO
   !$OMP END DO

   IF ( ONED ) THEN

!       *** compute on the basis of the radiation stresses the setup ***

      !$OMP MASTER
      DO IY = 1, MYC
!          *** boundary condition ***
         SETUP2(KGRPNT(1,IY)) = 0.
         ETA2 = 0.
         DO IX = 1, MXC-1
            INDX  = KGRPNT(IX  ,IY)
            INDXR = KGRPNT(IX+1,IY)
            DP1   = DEP2(INDX )
            DP2   = DEP2(INDXR)
            IF ( INDX .GT.1 .AND. DP1.GT.DEPMIN .AND. &
               INDXR.GT.1 .AND. DP2.GT.DEPMIN ) THEN
               ETA1 = SETUP2(INDX)
               SXX1 = SETPDA(INDX ,3)
               SXX2 = SETPDA(INDXR,3)
               ETA2 = ETA1 + ( SXX1 - SXX2 ) / ( 0.5 * ( DP2 + DP1 ) )
               SETUP2(INDXR) = ETA2
            ELSE
               SETUP2(INDXR) = 0.
            END IF
         END DO
      END DO
      !$OMP END MASTER
      !$OMP BARRIER

   ELSE

!       --- compute forces by taking derivative of radiation stress

      !$OMP DO SCHEDULE(STATIC)
      DO IY = 1, MYC
         DO IX = 1, MXC
            INDX = KGRPNT(IX,IY)
            DEPLOC = DEP2(INDX)
            IF (INDX.GT.1 .AND. DEPLOC.GT.DEPMIN) THEN
               IF (IX.EQ.1) THEN
                  IXLO = 1
                  IXUP = 2
               ELSE IF (IX.EQ.MXC) THEN
                  IXLO = MXC-1
                  IXUP = MXC
               ELSE
                  IXLO = IX-1
                  IXUP = IX+1
               END IF
               IF (DEP2(KGRPNT(IXLO,IY)).LE.DEPMIN) IXLO = IX
               IF (DEP2(KGRPNT(IXUP,IY)).LE.DEPMIN) IXUP = IX
               INDXL = KGRPNT(IXLO,IY)
               INDXR = KGRPNT(IXUP,IY)
               IF (IXLO.EQ.IXUP) THEN
                  RRDI = 1.E-20
               ELSE
                  RRDI = 1. / REAL(IXUP-IXLO)
               END IF
               IF (IY.EQ.1) THEN
                  IYLO = 1
                  IYUP = 2
               ELSE IF (IY.EQ.MYC) THEN
                  IYLO = MYC-1
                  IYUP = MYC
               ELSE
                  IYLO = IY-1
                  IYUP = IY+1
               ENDIF
               IF (DEP2(KGRPNT(IX,IYLO)).LE.DEPMIN) IYLO = IY
               IF (DEP2(KGRPNT(IX,IYUP)).LE.DEPMIN) IYUP = IY
               INDXB = KGRPNT(IX,IYLO)
               INDXU = KGRPNT(IX,IYUP)
               IF (IYLO.EQ.IYUP) THEN
                  RRDJ = 1.E-20
               ELSE
                  RRDJ = 1. / REAL(IYUP-IYLO)
               END IF

!                --- determine (x,y) derivatives w.r.t. i and j

               DXI = RRDI * (XCGRID(IXUP,IY)-XCGRID(IXLO,IY))
               DYI = RRDI * (YCGRID(IXUP,IY)-YCGRID(IXLO,IY))
               DXJ = RRDJ * (XCGRID(IX,IYUP)-XCGRID(IX,IYLO))
               DYJ = RRDJ * (YCGRID(IX,IYUP)-YCGRID(IX,IYLO))

               RSXXI = RRDI * (SETPDA(INDXR,3)-SETPDA(INDXL,3))
               RSXXJ = RRDJ * (SETPDA(INDXU,3)-SETPDA(INDXB,3))
               RSXYI = RRDI * (SETPDA(INDXR,4)-SETPDA(INDXL,4))
               RSXYJ = RRDJ * (SETPDA(INDXU,4)-SETPDA(INDXB,4))
               RSYYI = RRDI * (SETPDA(INDXR,5)-SETPDA(INDXL,5))
               RSYYJ = RRDJ * (SETPDA(INDXU,5)-SETPDA(INDXB,5))

               IF (IXLO.EQ.IXUP.AND.IYLO.EQ.IYUP) THEN
!                point surrounded by dry points
                  DIX = 0.
                  DIY = 0.
                  DJX = 0.
                  DJY = 0.
               ELSE IF (IXLO.EQ.IXUP) THEN
!                no forces in i-direction
                  DS2 = DXJ**2 + DYJ**2
                  DIX = 0.
                  DIY = 0.
                  DJX = DXJ/DS2
                  DJY = DYJ/DS2
               ELSE IF (IYLO.EQ.IYUP) THEN
!                no forces in j-direction
                  DS2 = DXI**2 + DYI**2
                  DIX = DXI/DS2
                  DIY = DYI/DS2
                  DJX = 0.
                  DJY = 0.
               ELSE
!                coefficients for transformation from
!                (i,j)-gradients to (x,y)-gradients
                  DDET = DXI*DYJ - DXJ*DYI
                  DIX  =  DYJ / DDET
                  DIY  = -DXJ / DDET
                  DJX  = -DYI / DDET
                  DJY  =  DXI / DDET
               END IF

!                --- forces based on spatial gradients of radiation stresses
               SETPDA(INDX,1) = &
                  -(RSXXI*DIX + RSXXJ*DJX + RSXYI*DIY + RSXYJ*DJY)
               SETPDA(INDX,2) = &
                  -(RSXYI*DIX + RSXYJ*DJX + RSYYI*DIY + RSYYJ*DJY)

            END IF
         END DO
      END DO
      !$OMP END DO

!       --- compute set-up in two dimensions

      CALL SETUP2D( SETUP2, XCGRID, YCGRID, SETPDA(1,1), SETPDA(1,2), &
         KGRPNT, DEP2, SETPDA(1,6), SETPDA(1,15), &
         SETPDA(1,16), CONVERGED, ITER_VAL )

   END IF

   IF (LSETUP.EQ.1) THEN
!       set set-up to 0 for deepest point (This is allowed because the    31.03
!       solution of a Poisson equation + constant is again a solution of  31.03
!       the same Poisson equation)
!
!       The same holds for every wet basin on its own: a basin that dry
!       points cut off from the others has a constant of its own. Upstream
!       takes the correction of the basin with the deepest point of the
!       grid for all of them, so a cut-off basin gets a level that depends
!       on how the solver happened to leave it. The fork brings the deepest
!       point of every basin to the set-up the user asked for. With one
!       basin that is what upstream does.
      !$OMP MASTER
      CALL SETUP_BASIN_SHIFTS (KGRPNT, DEP2, DEPSAV, SETUP2)
      !$OMP END MASTER
!       Wait until the master thread has read the set-up of the deepest
!       points before the loop below shifts them in place.
      !$OMP BARRIER
      !$OMP DO SCHEDULE(STATIC)
      DO IY = 1, MYC
         DO IX = 1, MXC
            INDX = KGRPNT(IX,IY)
            IF (INDX.GT.1) THEN
               IF (DEP2(INDX).GT.DEPMIN) THEN
                  SETUP2(INDX) = SETUP2(INDX) - basin_shift(basin_of(INDX))
               ELSE
                  IF (ABS(SETUP2(INDX)).GT.1.E-7) THEN
                     !$OMP ATOMIC WRITE
                     dry_warn_idx_s = INDX
                  END IF
               END IF
            END IF
         END DO
      END DO
      !$OMP END DO
      !$OMP MASTER
      IF (dry_warn_idx_s.GT.0) THEN
         DO IY = 1, MYC
            DO IX = 1, MXC
               INDX = KGRPNT(IX,IY)
               IF (INDX.GT.1) THEN
                  IF (DEP2(INDX).LE.DEPMIN .AND. ABS(SETUP2(INDX)).GT.1.E-7) THEN
                     CHARS(1) = INTSTR(INDX)
                     CALL TXPBLA(CHARS(1),IF1,IL1)
                     MSGSTR = 'Set-up in dry point with index '// &
                        CHARS(1)(IF1:IL1)
                     CALL MSGERR ( 2, MSGSTR )
                  END IF
               END IF
            END DO
         END DO
      END IF
      !$OMP END MASTER
      !$OMP BARRIER
   END IF

!     --- include computed set-up to depth

   !$OMP DO SCHEDULE(STATIC)
   DO IY = 1, MYC
      DO IX = 1, MXC
         INDX = KGRPNT(IX,IY)
         IF (INDX.GT.1) THEN
            DEP2(INDX) = DEPSAV(INDX) + SETUP2(INDX)
         END IF
      END DO
   END DO
   !$OMP END DO

!     --- check whether dry points should be inundated (serial on master
!         to preserve exact Gauss-Seidel wetting propagation order)

   !$OMP MASTER
   DO IY = 1, MYC
      DO IX = 1, MXC
         INDX = KGRPNT(IX,IY)
!         Note:    KGRPNT(.,.) = 1 means a permanently dry point!         31.03
         IF (INDX.GT.1) THEN
            IF (DEP2(INDX).LE.DEPMIN) THEN
               DO LINK = 1, 4
                  NEIGHB = .TRUE.
                  IF (LINK.EQ.1) THEN
                     IF (IX.EQ.1) THEN
                        NEIGHB = .FALSE.
                     ELSE
                        INDXL = KGRPNT(IX-1,IY)
                        IF (INDXL.LE.1) NEIGHB = .FALSE.
                     ENDIF
                  ELSE IF (LINK.EQ.2) THEN
                     IF (IY.EQ.1) THEN
                        NEIGHB = .FALSE.
                     ELSE
                        INDXL = KGRPNT(IX,IY-1)
                        IF (INDXL.LE.1) NEIGHB = .FALSE.
                     ENDIF
                  ELSE IF (LINK.EQ.3) THEN
                     IF (IX.EQ.MXC) THEN
                        NEIGHB = .FALSE.
                     ELSE
                        INDXL = KGRPNT(IX+1,IY)
                        IF (INDXL.LE.1) NEIGHB = .FALSE.
                     ENDIF
                  ELSE IF (LINK.EQ.4) THEN
                     IF (IY.EQ.MYC) THEN
                        NEIGHB = .FALSE.
                     ELSE
                        INDXL = KGRPNT(IX,IY+1)
                        IF (INDXL.LE.1) NEIGHB = .FALSE.
                     ENDIF
                  ENDIF
                  IF (NEIGHB) THEN
                     IF (DEPSAV(INDX) + SETUP2(INDXL) .GT. DEPMIN) THEN
                        SETUP2(INDX) = SETUP2(INDXL)
                        DEP2(INDX) = DEPSAV(INDX) + SETUP2(INDXL)
                     ENDIF
                  ENDIF
               ENDDO
            ENDIF
         ENDIF
      ENDDO
   ENDDO
   !$OMP END MASTER
   !$OMP BARRIER

   RETURN
!     end of subroutine SETUPP
end subroutine SETUPP

!********************************************************************
!                                                                   *
subroutine SETUP_BASIN_SHIFTS (KGRPNT, DEP2, DEPSAV, SETUP2)
!                                                                   *
!********************************************************************
!
!  Purpose
!
!     The set-up follows from a Poisson equation with a closed boundary, so
!     it is known up to a constant. That holds for every wet basin on its
!     own: two basins with dry points between them exchange nothing, and
!     each has a constant that the equation leaves free. This routine finds
!     the wet basins and gives each the correction that brings its deepest
!     point to the set-up the user asked for (PSETUP(2), zero by default).
!
!  Method
!
!     Two wet points belong to one basin when they are neighbours along a
!     grid line. That is the coupling of the matrix in SETUP2D: a flux is
!     only taken between two wet neighbours along a grid line, and the cross
!     terms of a curvilinear grid only use points next to one of those two.
!     The search goes through the grid row by row and, from every wet point
!     without a basin, walks to all wet points it can reach.
!
!     The deepest point of a basin is the one with the largest DEPSAV; of
!     equal depths the first in the order of the grid (rows, then columns),
!     as upstream chooses the deepest point of the whole grid. Upstream
!     only accepts a point with DEPSAV > 0 and reads SETUP2(0) when there is
!     none; here a basin always has a deepest point, and a grid without wet
!     points has no basin and no correction.
!
!  Result
!
!     basin_of(INDX)   number of the basin of wet point INDX, 0 if dry
!     basin_shift(N)   correction to subtract from the set-up in basin N
!
   USE swan_physics_selection, ONLY: PSETUP
   USE swan_physical_settings, ONLY: DEPMIN
   USE swan_computational_grid, ONLY: MXC, MYC, MCGRD

   IMPLICIT NONE(TYPE, EXTERNAL)

   INTEGER, INTENT(IN) :: KGRPNT(MXC,MYC)
   REAL, INTENT(IN)    :: DEP2(MCGRD), DEPSAV(MCGRD), SETUP2(MCGRD)

   INTEGER, PARAMETER :: STEP_X(4) = [1, -1, 0, 0], STEP_Y(4) = [0, 0, 1, -1]
   INTEGER :: IX, IY, JX, JY, INDX, JNDX, NBASIN, NSTACK, LINK
   INTEGER :: POS, JPOS, POS_DEEP, INDX_DEEP
   REAL    :: DEP_DEEP
   REAL, ALLOCATABLE :: GROWN(:)

   IF (ALLOCATED(basin_of)) THEN
      IF (SIZE(basin_of).NE.MCGRD) DEALLOCATE(basin_of, basin_stack)
   END IF
   IF (.NOT.ALLOCATED(basin_of)) ALLOCATE(basin_of(MCGRD), basin_stack(MCGRD))
   IF (.NOT.ALLOCATED(basin_shift)) ALLOCATE(basin_shift(16))
   basin_of = 0
   NBASIN = 0

   DO IY = 1, MYC
      DO IX = 1, MXC
         INDX = KGRPNT(IX,IY)
         IF (INDX.LE.1) CYCLE
         IF (DEP2(INDX).LE.DEPMIN .OR. basin_of(INDX).NE.0) CYCLE

!          --- a wet point without a basin: a new basin starts here

         NBASIN = NBASIN + 1
         basin_of(INDX) = NBASIN
         POS_DEEP  = (IY-1)*MXC + IX
         INDX_DEEP = INDX
         DEP_DEEP  = DEPSAV(INDX)
         NSTACK = 1
         basin_stack(1) = POS_DEEP
         DO WHILE (NSTACK.GT.0)
            POS = basin_stack(NSTACK)
            NSTACK = NSTACK - 1
            DO LINK = 1, 4
               JX = MOD(POS-1, MXC) + 1 + STEP_X(LINK)
               JY = (POS-1)/MXC + 1 + STEP_Y(LINK)
               IF (JX.LT.1 .OR. JX.GT.MXC .OR. JY.LT.1 .OR. JY.GT.MYC) CYCLE
               JNDX = KGRPNT(JX,JY)
               IF (JNDX.LE.1) CYCLE
               IF (DEP2(JNDX).LE.DEPMIN .OR. basin_of(JNDX).NE.0) CYCLE
               basin_of(JNDX) = NBASIN
               JPOS = (JY-1)*MXC + JX
               NSTACK = NSTACK + 1
               basin_stack(NSTACK) = JPOS
               IF (DEPSAV(JNDX).GT.DEP_DEEP .OR. &
                  (DEPSAV(JNDX).EQ.DEP_DEEP .AND. JPOS.LT.POS_DEEP)) THEN
                  POS_DEEP  = JPOS
                  INDX_DEEP = JNDX
                  DEP_DEEP  = DEPSAV(JNDX)
               END IF
            END DO
         END DO

         IF (NBASIN.GT.SIZE(basin_shift)) THEN
            ALLOCATE(GROWN(2*SIZE(basin_shift)))
            GROWN(1:NBASIN-1) = basin_shift(1:NBASIN-1)
            CALL MOVE_ALLOC(GROWN, basin_shift)
         END IF
         basin_shift(NBASIN) = SETUP2(INDX_DEEP) - PSETUP(2)
      END DO
   END DO

end subroutine SETUP_BASIN_SHIFTS
!****************************************************************

SUBROUTINE SETUP2D ( SETUP , XCGRID, YCGRID, WFRCX, WFRCY, &
   KGRPNT, DEPTH , AMAT  , RHS  , JCTA, CONVERGED, ITER_VAL )

!****************************************************************

   USE swan_service_interfaces, ONLY: STRACE
   USE swan_diagnostics_level
   USE swan_io_units
   USE swan_numerics
   USE swan_physical_settings
   USE swan_computational_grid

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
!     40.41: Marcel Zijlema
!
!  1. Updates
!
!     40.41, Dec. 04: New subroutine
!
!  2. Purpose
!
!     Computation of the change of waterlevel due to waves
!
!  3. Method
!
!     A 2D Poisson equation in general coordinates is solved
!     Vertex-centered finite volume method is employed
!     The system of equations is solved using a SOR method
!
!  4. Argument variables
!
!     AMAT        the coefficient matrix used in the linear system
!     CONVERGED   output: false if the iterative solver did not converge
!                 (CSETUP in upstream, a module variable)
!     DEPTH       water depth
!     JCTA        Jacobian times contravariant base vectors:
!                                          (K)
!                 JCTA(I,J,K,L)  contains a    in cell with index point I
!                                          L
!                 and point type J
!     KGRPNT      indirect addressing for grid points
!     RHS         the right-hand side vector of the system of equations
!     SETUP       set-up
!     WFRCX       x-component of wave-induced force
!     WFRCY       y-component of wave-induced force
!     XCGRID      x-coordinates of computational grid
!     YCGRID      y-coordinates of computational grid

   LOGICAL, INTENT(OUT) :: CONVERGED
   INTEGER, INTENT(IN) :: ITER_VAL
   INTEGER KGRPNT(MXC,MYC)
   REAL    XCGRID(MXC,MYC), YCGRID(MXC,MYC)
   REAL    DEPTH(MCGRD), SETUP(MCGRD), WFRCX(MCGRD), WFRCY(MCGRD)
   REAL    AMAT(MCGRD,9), JCTA(MCGRD,2,2,2), RHS(MCGRD)

!  5. Parameter variables
!
!     RELAX :     relaxation parameter
!                 =  -1: relaxation parameter based on gridsizes
!                 <> -1: a fixed (initial) relaxation parameter

   REAL, PARAMETER :: RELAX=-1.

!  6. Local variables
!
!     CONTRB:     auxiliary variable containing contribution to the matrix
!     DEPF  :     water depth in flux point
!     FACT  :     a factor
!     IAMOUT:     control parameter indicating the amount of
!                 output required
!                 0: no output
!                 1: only fatal errors will be printed
!                 2: gives output concerning the iteration process
!                 3: additional information about the iteration
!                    is printed
!     ICONV :     indicator for convergence (1=yes, 0=no)
!     IENT  :     number of entries
!     II    :     iteration count in case of omega#1
!     INDX  :     index counter for point (ix  ,iy  ) in computational grid
!     INDXB :     index counter for point (ix  ,iy-1) in computational grid
!     INDXL :     index counter for point (ix-1,iy  ) in computational grid
!     INDXLB:     index counter for point (ix-1,iy-1) in computational grid
!     INDXLU:     index counter for point (ix-1,iy+1) in computational grid
!     INDXR :     index counter for point (ix+1,iy  ) in computational grid
!     INDXRB:     index counter for point (ix+1,iy-1) in computational grid
!     INDXRU:     index counter for point (ix+1,iy+1) in computational grid
!     INDXU :     index counter for point (ix  ,iy+1) in computational grid
!     IT    :     iteration count
!     IX    :     counter in x-direction
!     IXINF :     point in x-direction with largest error in solution
!     IY    :     counter in y-direction
!     IYINF :     point in y-direction with largest error in solution
!     JAC   :     Jacobian
!     MAXIT :     the maximum number of iterations to be performed in
!                 the linear solver
!     RES   :     residual
!     RESM  :     inf-norm of residual vector
!     RESMI :     intermediate inf-norm of residual vector
!     RESMO :     inf-norm of residual vector at previous iteration
!     RESM0 :     inf-norm of initial residual vector
!     REPS  :     relative accuracy of the final approximation
!     RHOV  :     estimated largest real eigenvalue
!     SETPI :     intermediate solution for set-up
!     XL    :     measure of convergence speed
!     XOM   :     actual relaxation parameter
!     XOMEG :     optimal overrelaxation parameter for SOR method

   INTEGER, SAVE :: IENT = 0
   INTEGER IAMOUT, ICONV, INDX, INDXB, INDXL, &
      INDXR, INDXU, IT, IX, IY, &
      II, MAXIT, MAXIT_KRY, COLOR, IX0, IY0
   REAL    CONTRB, DEPF, FACT, JAC, RESM, RESMI, RESMO, RESM0, &
      REPS, RHOV, XL, XOM, XOMEG
   REAL(real64) :: INV_D, RV, RMAX_ROW, DOTA_ROW, DOTB_ROW
   REAL(real64) :: RHO_D, DENOM, TT, TS, ALPHA, OMEGA, BETA, REPS_D, REPS_KRY
   REAL(real64) :: XOM_D, XOM1_D, SETPI_D, RES_D
   INTEGER :: IXINF_ROW, ICOLOR_C, ICOLOR_X, ICOLOR_Y
   LOGICAL :: ROW_NON5, FIVE_PT, IS_SYM, DO_FALLBACK

!  7. Common blocks used
!
!
!  8. Subroutines used
!
!     STRACE           Tracing routine for debugging
!
!  9. Subroutines calling
!
!     SETUPP
!
! 10. Error messages
!
!     ---
!
! 11. Remarks
!
!     1) point type (=1,2) defines the position of the point in a cell:
!
!        *-------*
!        |       |
!        2       |
!        |       |
!        *---1---*
!
!        * = cell corner, depth point
!
!     2) Neumann boundary condition is imposed on all the boundaries
!
!     3) The determination of the overrelaxation factor by means of
!        alternatively switching between 1 and optimal omega is based
!        on the method as described in
!
!        E.F.F. Botta and M.H.M. Ellenbroek
!        A modified SOR method for the Poisson equation in unsteady
!        free-surface flow calculations
!        J. Comput. Phys., vol. 60, 119-134, 1985
!
! 12. Structure
!
!     initialize some arrays
!     determine contravariant base vectors times Jacobian
!     build right-hand side of the system of equations
!     build the matrix of the linear system
!     in case of nesting put Dirichlet boundary condition
!     set parameters for the solver
!     determine relaxation factor
!     solve the system of equations
!     investigate the reason to stop
!
! 13. Source text

   !$OMP MASTER
   IF (LTRACE) CALL STRACE (IENT,'SETUP2D')
   !$OMP END MASTER

!     --- JCTA depends only on grid coordinates and KGRPNT, so build it once
!         on the first outer iteration and reuse SETPDA(:, 16:23) thereafter.
!         AMAT and RHS were already zeroed in SETUPP.
   IF (ITER_VAL.LE.1) THEN
!        --- determine contravariant base vector a^(1) times Jacobian
!            in point type 1
      !$OMP MASTER
      DO IX = 1, MXC-1
         INDX = KGRPNT(IX,1)
         IF ( INDX.GT.1 ) THEN
            JCTA(INDX,1,1,1) = 0.5*( YCGRID(IX+1,2) + &
               YCGRID(IX  ,2) - &
               YCGRID(IX+1,1) - &
               YCGRID(IX  ,1) )
            JCTA(INDX,1,1,2) = 0.5*( XCGRID(IX+1,1) + &
               XCGRID(IX  ,1) - &
               XCGRID(IX+1,2) - &
               XCGRID(IX  ,2) )
         END IF
      END DO
      DO IX = 1, MXC-1
         INDX = KGRPNT(IX,MYC)
         IF ( INDX.GT.1 ) THEN
            JCTA(INDX,1,1,1) = 0.5*( YCGRID(IX+1,MYC  ) + &
               YCGRID(IX  ,MYC  ) - &
               YCGRID(IX+1,MYC-1) - &
               YCGRID(IX  ,MYC-1) )
            JCTA(INDX,1,1,2) = 0.5*( XCGRID(IX+1,MYC-1) + &
               XCGRID(IX  ,MYC-1) - &
               XCGRID(IX+1,MYC  ) - &
               XCGRID(IX  ,MYC  ) )
         END IF
      END DO
      !$OMP END MASTER
      !$OMP DO SCHEDULE(STATIC)
      DO IY = 2, MYC-1
         DO IX = 1, MXC-1
            INDX = KGRPNT(IX,IY)
            IF ( INDX.GT.1 ) THEN
               JCTA(INDX,1,1,1) = 0.25*( YCGRID(IX+1,IY+1) + &
                  YCGRID(IX  ,IY+1) - &
                  YCGRID(IX+1,IY-1) - &
                  YCGRID(IX  ,IY-1) )
               JCTA(INDX,1,1,2) = 0.25*( XCGRID(IX+1,IY-1) + &
                  XCGRID(IX  ,IY-1) - &
                  XCGRID(IX+1,IY+1) - &
                  XCGRID(IX  ,IY+1) )
            END IF
         END DO
      END DO
      !$OMP END DO NOWAIT

!        --- determine contravariant base vector a^(1) times Jacobian
!            in point type 2
      !$OMP DO SCHEDULE(STATIC)
      DO IY = 1, MYC-1
         DO IX = 1, MXC
            INDX = KGRPNT(IX,IY)
            IF ( INDX.GT.1 ) THEN
               JCTA(INDX,2,1,1) = YCGRID(IX,IY+1) - YCGRID(IX,IY  )
               JCTA(INDX,2,1,2) = XCGRID(IX,IY  ) - XCGRID(IX,IY+1)
            END IF
         END DO
      END DO
      !$OMP END DO NOWAIT

!        --- determine contravariant base vector a^(2) times Jacobian
!            in point type 1
      !$OMP DO SCHEDULE(STATIC)
      DO IY = 1, MYC
         DO IX = 1, MXC-1
            INDX = KGRPNT(IX,IY)
            IF ( INDX.GT.1 ) THEN
               JCTA(INDX,1,2,1) = YCGRID(IX  ,IY) - YCGRID(IX+1,IY)
               JCTA(INDX,1,2,2) = XCGRID(IX+1,IY) - XCGRID(IX  ,IY)
            END IF
         END DO
      END DO
      !$OMP END DO NOWAIT

!        --- determine contravariant base vector a^(2) times Jacobian
!            in point type 2
      !$OMP DO SCHEDULE(STATIC)
      DO IY = 1, MYC-1
         INDX = KGRPNT(1,IY)
         IF ( INDX.GT.1 ) THEN
            JCTA(INDX,2,2,1) = 0.5*( YCGRID(1,IY+1) + &
               YCGRID(1,IY  ) - &
               YCGRID(2,IY+1) - &
               YCGRID(2,IY  ) )
            JCTA(INDX,2,2,2) = 0.5*( XCGRID(2,IY+1) + &
               XCGRID(2,IY  ) - &
               XCGRID(1,IY+1) - &
               XCGRID(1,IY  ) )
         END IF
         DO IX = 2, MXC-1
            INDX = KGRPNT(IX,IY)
            IF ( INDX.GT.1 ) THEN
               JCTA(INDX,2,2,1) = 0.25*( YCGRID(IX-1,IY+1) + &
                  YCGRID(IX-1,IY  ) - &
                  YCGRID(IX+1,IY+1) - &
                  YCGRID(IX+1,IY  ) )
               JCTA(INDX,2,2,2) = 0.25*( XCGRID(IX+1,IY+1) + &
                  XCGRID(IX+1,IY  ) - &
                  XCGRID(IX-1,IY+1) - &
                  XCGRID(IX-1,IY  ) )
            END IF
         END DO
         INDX = KGRPNT(MXC,IY)
         IF ( INDX.GT.1 ) THEN
            JCTA(INDX,2,2,1) = 0.5*( YCGRID(MXC-1,IY+1) + &
               YCGRID(MXC-1,IY  ) - &
               YCGRID(MXC  ,IY+1) - &
               YCGRID(MXC  ,IY  ) )
            JCTA(INDX,2,2,2) = 0.5*( XCGRID(MXC  ,IY+1) + &
               XCGRID(MXC  ,IY  ) - &
               XCGRID(MXC-1,IY+1) - &
               XCGRID(MXC-1,IY  ) )
         END IF
      END DO
      !$OMP END DO
   END IF

!     --- build right-hand side and matrix of the system of equations
!
!     --- interior domain (parallel across rows)
   !$OMP DO SCHEDULE(STATIC, 1)
   DO IY = 2, MYC-1
      DO IX = 2, MXC-1
         INDX  = KGRPNT(IX  ,IY  )
         INDXL = KGRPNT(IX-1,IY  )
         INDXR = KGRPNT(IX+1,IY  )
         INDXB = KGRPNT(IX  ,IY-1)
         INDXU = KGRPNT(IX  ,IY+1)
         IF ( INDX.GT.1 .AND. DEPTH(INDX).GT.DEPMIN ) THEN
!              --- contribution of right flux
            IF ( INDXR.GT.1 .AND. DEPTH(INDXR).GT.DEPMIN ) THEN
               RHS(INDX) = RHS(INDX) - 0.5*JCTA(INDX,1,1,1) &
                  *(WFRCX(INDX)+WFRCX(INDXR)) &
                  - 0.5*JCTA(INDX,1,1,2) &
                  *(WFRCY(INDX)+WFRCY(INDXR))
               DEPF = 0.5*(DEPTH(INDX)+DEPTH(INDXR))
               JAC  = JCTA(INDX,1,1,1)*JCTA(INDX,1,2,2) - &
                  JCTA(INDX,1,1,2)*JCTA(INDX,1,2,1)
               IF ( JAC.NE.0. ) THEN
                  FACT = -DEPF/JAC
               ELSE
                  FACT = 0.
               END IF
               CONTRB = FACT*(JCTA(INDX,1,1,1)*JCTA(INDX,1,1,1)+ &
                  JCTA(INDX,1,1,2)*JCTA(INDX,1,1,2))
               AMAT(INDX,1) = AMAT(INDX,1) - CONTRB
               AMAT(INDX,6) = AMAT(INDX,6) + CONTRB
               CONTRB = FACT*(JCTA(INDX,1,1,1)*JCTA(INDX,1,2,1)+ &
                  JCTA(INDX,1,1,2)*JCTA(INDX,1,2,2))
               AMAT(INDX,3) = AMAT(INDX,3) - 0.25*CONTRB
               AMAT(INDX,4) = AMAT(INDX,4) - 0.25*CONTRB
               AMAT(INDX,8) = AMAT(INDX,8) + 0.25*CONTRB
               AMAT(INDX,9) = AMAT(INDX,9) + 0.25*CONTRB
            END IF
!              --- contribution of left flux
            IF ( INDXL.GT.1 .AND. DEPTH(INDXL).GT.DEPMIN ) THEN
               RHS(INDX) = RHS(INDX) + 0.5*JCTA(INDXL,1,1,1) &
                  *(WFRCX(INDXL)+WFRCX(INDX)) &
                  + 0.5*JCTA(INDXL,1,1,2) &
                  *(WFRCY(INDXL)+WFRCY(INDX))
               DEPF = 0.5*(DEPTH(INDXL)+DEPTH(INDX))
               JAC  = JCTA(INDXL,1,1,1)*JCTA(INDXL,1,2,2) - &
                  JCTA(INDXL,1,1,2)*JCTA(INDXL,1,2,1)
               IF ( JAC.NE.0. ) THEN
                  FACT = -DEPF/JAC
               ELSE
                  FACT = 0.
               END IF
               CONTRB = -FACT*(JCTA(INDXL,1,1,1)*JCTA(INDXL,1,1,1)+ &
                  JCTA(INDXL,1,1,2)*JCTA(INDXL,1,1,2))
               AMAT(INDX,1) = AMAT(INDX,1) + CONTRB
               AMAT(INDX,5) = AMAT(INDX,5) - CONTRB
               CONTRB = -FACT*(JCTA(INDXL,1,1,1)*JCTA(INDXL,1,2,1)+ &
                  JCTA(INDXL,1,1,2)*JCTA(INDXL,1,2,2))
               AMAT(INDX,2) = AMAT(INDX,2) - 0.25*CONTRB
               AMAT(INDX,3) = AMAT(INDX,3) - 0.25*CONTRB
               AMAT(INDX,7) = AMAT(INDX,7) + 0.25*CONTRB
               AMAT(INDX,8) = AMAT(INDX,8) + 0.25*CONTRB
            END IF
!              --- contribution of upper flux
            IF ( INDXU.GT.1 .AND. DEPTH(INDXU).GT.DEPMIN ) THEN
               RHS(INDX) = RHS(INDX) - 0.5*JCTA(INDX,2,2,1) &
                  *(WFRCX(INDX)+WFRCX(INDXU)) &
                  - 0.5*JCTA(INDX,2,2,2) &
                  *(WFRCY(INDX)+WFRCY(INDXU))
               DEPF = 0.5*(DEPTH(INDX)+DEPTH(INDXU))
               JAC  = JCTA(INDX,2,1,1)*JCTA(INDX,2,2,2) - &
                  JCTA(INDX,2,1,2)*JCTA(INDX,2,2,1)
               IF ( JAC.NE.0. ) THEN
                  FACT = -DEPF/JAC
               ELSE
                  FACT = 0.
               END IF
               CONTRB = FACT*(JCTA(INDX,2,2,1)*JCTA(INDX,2,2,1)+ &
                  JCTA(INDX,2,2,2)*JCTA(INDX,2,2,2))
               AMAT(INDX,1) = AMAT(INDX,1) - CONTRB
               AMAT(INDX,8) = AMAT(INDX,8) + CONTRB
               CONTRB = FACT*(JCTA(INDX,2,2,1)*JCTA(INDX,2,1,1)+ &
                  JCTA(INDX,2,2,2)*JCTA(INDX,2,1,2))
               AMAT(INDX,5) = AMAT(INDX,5) - 0.25*CONTRB
               AMAT(INDX,6) = AMAT(INDX,6) + 0.25*CONTRB
               AMAT(INDX,7) = AMAT(INDX,7) - 0.25*CONTRB
               AMAT(INDX,9) = AMAT(INDX,9) + 0.25*CONTRB
            END IF
!              --- contribution of bottom flux
            IF ( INDXB.GT.1 .AND. DEPTH(INDXB).GT.DEPMIN ) THEN
               RHS(INDX) = RHS(INDX) + 0.5*JCTA(INDXB,2,2,1) &
                  *(WFRCX(INDXB)+WFRCX(INDX)) &
                  + 0.5*JCTA(INDXB,2,2,2) &
                  *(WFRCY(INDXB)+WFRCY(INDX))
               DEPF = 0.5*(DEPTH(INDXB)+DEPTH(INDX))
               JAC  = JCTA(INDXB,2,1,1)*JCTA(INDXB,2,2,2) - &
                  JCTA(INDXB,2,1,2)*JCTA(INDXB,2,2,1)
               IF ( JAC.NE.0. ) THEN
                  FACT = -DEPF/JAC
               ELSE
                  FACT = 0.
               END IF
               CONTRB = -FACT*(JCTA(INDXB,2,2,1)*JCTA(INDXB,2,2,1)+ &
                  JCTA(INDXB,2,2,2)*JCTA(INDXB,2,2,2))
               AMAT(INDX,1) = AMAT(INDX,1) + CONTRB
               AMAT(INDX,3) = AMAT(INDX,3) - CONTRB
               CONTRB = -FACT*(JCTA(INDXB,2,2,1)*JCTA(INDXB,2,1,1)+ &
                  JCTA(INDXB,2,2,2)*JCTA(INDXB,2,1,2))
               AMAT(INDX,2) = AMAT(INDX,2) - 0.25*CONTRB
               AMAT(INDX,4) = AMAT(INDX,4) + 0.25*CONTRB
               AMAT(INDX,5) = AMAT(INDX,5) - 0.25*CONTRB
               AMAT(INDX,6) = AMAT(INDX,6) + 0.25*CONTRB
            END IF
         END IF
         IF ( INDX.GT.1 .AND. AMAT(INDX,1).EQ.0. ) THEN
            AMAT(INDX,:) = 0.0
            AMAT(INDX,1) = 1.0
            RHS (INDX  ) = 0.0
         END IF
      END DO
   END DO
   !$OMP END DO NOWAIT

!     --- boundaries and corners (O(MXC + MYC), executed on master)
   !$OMP MASTER
   AMAT(1,:) = 0.0
   AMAT(1,1) = 1.0
   RHS (1  ) = 0.0
!     --- lower boundary (IY=1)
   DO IX = 2, MXC-1
      INDX  = KGRPNT(IX  ,1)
      INDXL = KGRPNT(IX-1,1)
      INDXR = KGRPNT(IX+1,1)
      INDXU = KGRPNT(IX  ,2)
      IF ( INDX.GT.1 .AND. DEPTH(INDX).GT.DEPMIN ) THEN
!           --- contribution of right flux
         IF ( INDXR.GT.1 .AND. DEPTH(INDXR).GT.DEPMIN ) THEN
            RHS(INDX) = RHS(INDX) - 0.5*JCTA(INDX,1,1,1) &
               *(WFRCX(INDX)+WFRCX(INDXR)) &
               - 0.5*JCTA(INDX,1,1,2) &
               *(WFRCY(INDX)+WFRCY(INDXR))
         END IF
!           --- contribution of left flux
         IF ( INDXL.GT.1 .AND. DEPTH(INDXL).GT.DEPMIN ) THEN
            RHS(INDX) = RHS(INDX) + 0.5*JCTA(INDXL,1,1,1) &
               *(WFRCX(INDXL)+WFRCX(INDX)) &
               + 0.5*JCTA(INDXL,1,1,2) &
               *(WFRCY(INDXL)+WFRCY(INDX))
         END IF
!           --- contribution of upper flux
         IF ( INDXU.GT.1 .AND. DEPTH(INDXU).GT.DEPMIN ) THEN
            RHS(INDX) = RHS(INDX) - JCTA(INDX,2,2,1) &
               *(WFRCX(INDX)+WFRCX(INDXU)) &
               - JCTA(INDX,2,2,2) &
               *(WFRCY(INDX)+WFRCY(INDXU))
         END IF
      END IF
   END DO

!     --- upper boundary (IY=MYC)
   DO IX = 2, MXC-1
      INDX  = KGRPNT(IX  ,MYC  )
      INDXL = KGRPNT(IX-1,MYC  )
      INDXR = KGRPNT(IX+1,MYC  )
      INDXB = KGRPNT(IX  ,MYC-1)
      IF ( INDX.GT.1 .AND. DEPTH(INDX).GT.DEPMIN ) THEN
!           --- contribution of right flux
         IF ( INDXR.GT.1 .AND. DEPTH(INDXR).GT.DEPMIN ) THEN
            RHS(INDX) = RHS(INDX) - 0.5*JCTA(INDX,1,1,1) &
               *(WFRCX(INDX)+WFRCX(INDXR)) &
               - 0.5*JCTA(INDX,1,1,2) &
               *(WFRCY(INDX)+WFRCY(INDXR))
         END IF
!           --- contribution of left flux
         IF ( INDXL.GT.1 .AND. DEPTH(INDXL).GT.DEPMIN ) THEN
            RHS(INDX) = RHS(INDX) + 0.5*JCTA(INDXL,1,1,1) &
               *(WFRCX(INDXL)+WFRCX(INDX)) &
               + 0.5*JCTA(INDXL,1,1,2) &
               *(WFRCY(INDXL)+WFRCY(INDX))
         END IF
!           --- contribution of bottom flux
         IF ( INDXB.GT.1 .AND. DEPTH(INDXB).GT.DEPMIN ) THEN
            RHS(INDX) = RHS(INDX) + JCTA(INDXB,2,2,1) &
               *(WFRCX(INDXB)+WFRCX(INDX)) &
               + JCTA(INDXB,2,2,2) &
               *(WFRCY(INDXB)+WFRCY(INDX))
         END IF
      END IF
   END DO

!     --- left boundary (IX=1)
   DO IY = 2, MYC-1
      INDX  = KGRPNT(1,IY  )
      INDXR = KGRPNT(2,IY  )
      INDXB = KGRPNT(1,IY-1)
      INDXU = KGRPNT(1,IY+1)
      IF ( INDX.GT.1 .AND. DEPTH(INDX).GT.DEPMIN ) THEN
!           --- contribution of right flux
         IF ( INDXR.GT.1 .AND. DEPTH(INDXR).GT.DEPMIN ) THEN
            RHS(INDX) = RHS(INDX) - JCTA(INDX,1,1,1) &
               *(WFRCX(INDX)+WFRCX(INDXR)) &
               - JCTA(INDX,1,1,2) &
               *(WFRCY(INDX)+WFRCY(INDXR))
         END IF
!           --- contribution of upper flux
         IF ( INDXU.GT.1 .AND. DEPTH(INDXU).GT.DEPMIN ) THEN
            RHS(INDX) = RHS(INDX) - 0.5*JCTA(INDX,2,2,1) &
               *(WFRCX(INDX)+WFRCX(INDXU)) &
               - 0.5*JCTA(INDX,2,2,2) &
               *(WFRCY(INDX)+WFRCY(INDXU))
         END IF
!           --- contribution of bottom flux
         IF ( INDXB.GT.1 .AND. DEPTH(INDXB).GT.DEPMIN ) THEN
            RHS(INDX) = RHS(INDX) + 0.5*JCTA(INDXB,2,2,1) &
               *(WFRCX(INDXB)+WFRCX(INDX)) &
               + 0.5*JCTA(INDXB,2,2,2) &
               *(WFRCY(INDXB)+WFRCY(INDX))
         END IF
      END IF
   END DO

!     --- right boundary (IX=MXC)
   DO IY = 2, MYC-1
      INDX  = KGRPNT(MXC  ,IY  )
      INDXL = KGRPNT(MXC-1,IY  )
      INDXB = KGRPNT(MXC  ,IY-1)
      INDXU = KGRPNT(MXC  ,IY+1)
      IF ( INDX.GT.1 .AND. DEPTH(INDX).GT.DEPMIN ) THEN
!           --- contribution of left flux
         IF ( INDXL.GT.1 .AND. DEPTH(INDXL).GT.DEPMIN ) THEN
            RHS(INDX) = RHS(INDX) + JCTA(INDXL,1,1,1) &
               *(WFRCX(INDXL)+WFRCX(INDX)) &
               + JCTA(INDXL,1,1,2) &
               *(WFRCY(INDXL)+WFRCY(INDX))
         END IF
!           --- contribution of upper flux
         IF ( INDXU.GT.1 .AND. DEPTH(INDXU).GT.DEPMIN ) THEN
            RHS(INDX) = RHS(INDX) - 0.5*JCTA(INDX,2,2,1) &
               *(WFRCX(INDX)+WFRCX(INDXU)) &
               - 0.5*JCTA(INDX,2,2,2) &
               *(WFRCY(INDX)+WFRCY(INDXU))
         END IF
!           --- contribution of bottom flux
         IF ( INDXB.GT.1 .AND. DEPTH(INDXB).GT.DEPMIN ) THEN
            RHS(INDX) = RHS(INDX) + 0.5*JCTA(INDXB,2,2,1) &
               *(WFRCX(INDXB)+WFRCX(INDX)) &
               + 0.5*JCTA(INDXB,2,2,2) &
               *(WFRCY(INDXB)+WFRCY(INDX))
         END IF
      END IF
   END DO

!     --- left-lower corner (IX=1,IY=1)
   INDX  = KGRPNT(1,1)
   INDXR = KGRPNT(2,1)
   INDXU = KGRPNT(1,2)
   IF ( INDX.GT.1 .AND. DEPTH(INDX).GT.DEPMIN ) THEN
!        --- contribution of right flux
      IF ( INDXR.GT.1 .AND. DEPTH(INDXR).GT.DEPMIN ) THEN
         RHS(INDX) = RHS(INDX) - JCTA(INDX,1,1,1) &
            *(WFRCX(INDX)+WFRCX(INDXR)) &
            - JCTA(INDX,1,1,2) &
            *(WFRCY(INDX)+WFRCY(INDXR))
      END IF
!        --- contribution of upper flux
      IF ( INDXU.GT.1 .AND. DEPTH(INDXU).GT.DEPMIN ) THEN
         RHS(INDX) = RHS(INDX) - JCTA(INDX,2,2,1) &
            *(WFRCX(INDX)+WFRCX(INDXU)) &
            - JCTA(INDX,2,2,2) &
            *(WFRCY(INDX)+WFRCY(INDXU))
      END IF
   END IF

!     --- right-lower corner (IX=MXC,IY=1)
   INDX  = KGRPNT(MXC  ,1)
   INDXL = KGRPNT(MXC-1,1)
   INDXU = KGRPNT(MXC  ,2)
   IF ( INDX.GT.1 .AND. DEPTH(INDX).GT.DEPMIN ) THEN
!        --- contribution of left flux
      IF ( INDXL.GT.1 .AND. DEPTH(INDXL).GT.DEPMIN ) THEN
         RHS(INDX) = RHS(INDX) + JCTA(INDXL,1,1,1) &
            *(WFRCX(INDXL)+WFRCX(INDX)) &
            + JCTA(INDXL,1,1,2) &
            *(WFRCY(INDXL)+WFRCY(INDX))
      END IF
!        --- contribution of upper flux
      IF ( INDXU.GT.1 .AND. DEPTH(INDXU).GT.DEPMIN ) THEN
         RHS(INDX) = RHS(INDX) - JCTA(INDX,2,2,1) &
            *(WFRCX(INDX)+WFRCX(INDXU)) &
            - JCTA(INDX,2,2,2) &
            *(WFRCY(INDX)+WFRCY(INDXU))
      END IF
   END IF

!     --- left-upper corner (IX=1,IY=MYC)
   INDX  = KGRPNT(1,MYC  )
   INDXR = KGRPNT(2,MYC  )
   INDXB = KGRPNT(1,MYC-1)
   IF ( INDX.GT.1 .AND. DEPTH(INDX).GT.DEPMIN ) THEN
!        --- contribution of right flux
      IF ( INDXR.GT.1 .AND. DEPTH(INDXR).GT.DEPMIN ) THEN
         RHS(INDX) = RHS(INDX) - JCTA(INDX,1,1,1) &
            *(WFRCX(INDX)+WFRCX(INDXR)) &
            - JCTA(INDX,1,1,2) &
            *(WFRCY(INDX)+WFRCY(INDXR))
      END IF
!        --- contribution of bottom flux
      IF ( INDXB.GT.1 .AND. DEPTH(INDXB).GT.DEPMIN ) THEN
         RHS(INDX) = RHS(INDX) + JCTA(INDXB,2,2,1) &
            *(WFRCX(INDXB)+WFRCX(INDX)) &
            + JCTA(INDXB,2,2,2) &
            *(WFRCY(INDXB)+WFRCY(INDX))
      END IF
   END IF

!     --- right-upper corner (IX=MXC,IY=MYC)
   INDX  = KGRPNT(MXC  ,MYC  )
   INDXL = KGRPNT(MXC-1,MYC  )
   INDXB = KGRPNT(MXC  ,MYC-1)
   IF ( INDX.GT.1 .AND. DEPTH(INDX).GT.DEPMIN ) THEN
!        --- contribution of left flux
      IF ( INDXL.GT.1 .AND. DEPTH(INDXL).GT.DEPMIN ) THEN
         RHS(INDX) = RHS(INDX) + JCTA(INDXL,1,1,1) &
            *(WFRCX(INDXL)+WFRCX(INDX)) &
            + JCTA(INDXL,1,1,2) &
            *(WFRCY(INDXL)+WFRCY(INDX))
      END IF
!        --- contribution of bottom flux
      IF ( INDXB.GT.1 .AND. DEPTH(INDXB).GT.DEPMIN ) THEN
         RHS(INDX) = RHS(INDX) + JCTA(INDXB,2,2,1) &
            *(WFRCX(INDXB)+WFRCX(INDX)) &
            + JCTA(INDXB,2,2,2) &
            *(WFRCY(INDXB)+WFRCY(INDX))
      END IF
   END IF

!     --- build the matrix of the linear system (boundaries and corners;
!         interior rows were assembled in parallel above)
!
!     --- lower boundary (IY=1)
   DO IX = 2, MXC-1
      INDX  = KGRPNT(IX  ,1)
      INDXL = KGRPNT(IX-1,1)
      INDXR = KGRPNT(IX+1,1)
      INDXU = KGRPNT(IX  ,2)
      IF ( INDX.GT.1 .AND. DEPTH(INDX).GT.DEPMIN ) THEN
!           --- contribution of right flux
         IF ( INDXR.GT.1 .AND. DEPTH(INDXR).GT.DEPMIN ) THEN
            DEPF = 0.5*(DEPTH(INDX)+DEPTH(INDXR))
            JAC  = JCTA(INDX,1,1,1)*JCTA(INDX,1,2,2) - &
               JCTA(INDX,1,1,2)*JCTA(INDX,1,2,1)
            IF ( JAC.NE.0. ) THEN
               FACT = -DEPF/JAC
            ELSE
               FACT = 0.
            END IF
            CONTRB = FACT*(JCTA(INDX,1,1,1)*JCTA(INDX,1,1,1)+ &
               JCTA(INDX,1,1,2)*JCTA(INDX,1,1,2))
            AMAT(INDX,1) = AMAT(INDX,1) - CONTRB
            AMAT(INDX,6) = AMAT(INDX,6) + CONTRB
            CONTRB = FACT*(JCTA(INDX,1,1,1)*JCTA(INDX,1,2,1)+ &
               JCTA(INDX,1,1,2)*JCTA(INDX,1,2,2))
            AMAT(INDX,3) = AMAT(INDX,3) - 0.25*CONTRB
            AMAT(INDX,4) = AMAT(INDX,4) - 0.25*CONTRB
            AMAT(INDX,8) = AMAT(INDX,8) + 0.25*CONTRB
            AMAT(INDX,9) = AMAT(INDX,9) + 0.25*CONTRB
         END IF
!           --- contribution of left flux
         IF ( INDXL.GT.1 .AND. DEPTH(INDXL).GT.DEPMIN ) THEN
            DEPF = 0.5*(DEPTH(INDXL)+DEPTH(INDX))
            JAC  = JCTA(INDXL,1,1,1)*JCTA(INDXL,1,2,2) - &
               JCTA(INDXL,1,1,2)*JCTA(INDXL,1,2,1)
            IF ( JAC.NE.0. ) THEN
               FACT = -DEPF/JAC
            ELSE
               FACT = 0.
            END IF
            CONTRB = -FACT*(JCTA(INDXL,1,1,1)*JCTA(INDXL,1,1,1)+ &
               JCTA(INDXL,1,1,2)*JCTA(INDXL,1,1,2))
            AMAT(INDX,1) = AMAT(INDX,1) + CONTRB
            AMAT(INDX,5) = AMAT(INDX,5) - CONTRB
            CONTRB = -FACT*(JCTA(INDXL,1,1,1)*JCTA(INDXL,1,2,1)+ &
               JCTA(INDXL,1,1,2)*JCTA(INDXL,1,2,2))
            AMAT(INDX,2) = AMAT(INDX,2) - 0.25*CONTRB
            AMAT(INDX,3) = AMAT(INDX,3) - 0.25*CONTRB
            AMAT(INDX,7) = AMAT(INDX,7) + 0.25*CONTRB
            AMAT(INDX,8) = AMAT(INDX,8) + 0.25*CONTRB
         END IF
!           --- contribution of upper flux
         IF ( INDXU.GT.1 .AND. DEPTH(INDXU).GT.DEPMIN ) THEN
            DEPF = DEPTH(INDX)+DEPTH(INDXU)
            JAC  = JCTA(INDX,2,1,1)*JCTA(INDX,2,2,2) - &
               JCTA(INDX,2,1,2)*JCTA(INDX,2,2,1)
            IF ( JAC.NE.0. ) THEN
               FACT = -DEPF/JAC
            ELSE
               FACT = 0.
            END IF
            CONTRB = FACT*(JCTA(INDX,2,2,1)*JCTA(INDX,2,2,1)+ &
               JCTA(INDX,2,2,2)*JCTA(INDX,2,2,2))
            AMAT(INDX,1) = AMAT(INDX,1) - CONTRB
            AMAT(INDX,8) = AMAT(INDX,8) + CONTRB
            CONTRB = FACT*(JCTA(INDX,2,2,1)*JCTA(INDX,2,1,1)+ &
               JCTA(INDX,2,2,2)*JCTA(INDX,2,1,2))
            AMAT(INDX,5) = AMAT(INDX,5) - 0.25*CONTRB
            AMAT(INDX,6) = AMAT(INDX,6) + 0.25*CONTRB
            AMAT(INDX,7) = AMAT(INDX,7) - 0.25*CONTRB
            AMAT(INDX,9) = AMAT(INDX,9) + 0.25*CONTRB
         END IF
         AMAT(INDX,5) = AMAT(INDX,5) + 2.*AMAT(INDX,2)
         AMAT(INDX,7) = AMAT(INDX,7) - AMAT(INDX,2)
         AMAT(INDX,2) = 0.
         AMAT(INDX,1) = AMAT(INDX,1) + 2.*AMAT(INDX,3)
         AMAT(INDX,8) = AMAT(INDX,8) - AMAT(INDX,3)
         AMAT(INDX,3) = 0.
         AMAT(INDX,6) = AMAT(INDX,6) + 2.*AMAT(INDX,4)
         AMAT(INDX,9) = AMAT(INDX,9) - AMAT(INDX,4)
         AMAT(INDX,4) = 0.
      END IF
      IF ( AMAT(INDX,1).EQ.0. ) THEN
         AMAT(INDX,:) = 0.0
         AMAT(INDX,1) = 1.0
         RHS (INDX  ) = 0.0
      END IF
   END DO

!     --- upper boundary (IY=MYC)
   DO IX = 2, MXC-1
      INDX  = KGRPNT(IX  ,MYC  )
      INDXL = KGRPNT(IX-1,MYC  )
      INDXR = KGRPNT(IX+1,MYC  )
      INDXB = KGRPNT(IX  ,MYC-1)
      IF ( INDX.GT.1 .AND. DEPTH(INDX).GT.DEPMIN ) THEN
!           --- contribution of right flux
         IF ( INDXR.GT.1 .AND. DEPTH(INDXR).GT.DEPMIN ) THEN
            DEPF = 0.5*(DEPTH(INDX)+DEPTH(INDXR))
            JAC  = JCTA(INDX,1,1,1)*JCTA(INDX,1,2,2) - &
               JCTA(INDX,1,1,2)*JCTA(INDX,1,2,1)
            IF ( JAC.NE.0. ) THEN
               FACT = -DEPF/JAC
            ELSE
               FACT = 0.
            END IF
            CONTRB = FACT*(JCTA(INDX,1,1,1)*JCTA(INDX,1,1,1)+ &
               JCTA(INDX,1,1,2)*JCTA(INDX,1,1,2))
            AMAT(INDX,1) = AMAT(INDX,1) - CONTRB
            AMAT(INDX,6) = AMAT(INDX,6) + CONTRB
            CONTRB = FACT*(JCTA(INDX,1,1,1)*JCTA(INDX,1,2,1)+ &
               JCTA(INDX,1,1,2)*JCTA(INDX,1,2,2))
            AMAT(INDX,3) = AMAT(INDX,3) - 0.25*CONTRB
            AMAT(INDX,4) = AMAT(INDX,4) - 0.25*CONTRB
            AMAT(INDX,8) = AMAT(INDX,8) + 0.25*CONTRB
            AMAT(INDX,9) = AMAT(INDX,9) + 0.25*CONTRB
         END IF
!           --- contribution of left flux
         IF ( INDXL.GT.1 .AND. DEPTH(INDXL).GT.DEPMIN ) THEN
            DEPF = 0.5*(DEPTH(INDXL)+DEPTH(INDX))
            JAC  = JCTA(INDXL,1,1,1)*JCTA(INDXL,1,2,2) - &
               JCTA(INDXL,1,1,2)*JCTA(INDXL,1,2,1)
            IF ( JAC.NE.0. ) THEN
               FACT = -DEPF/JAC
            ELSE
               FACT = 0.
            END IF
            CONTRB = -FACT*(JCTA(INDXL,1,1,1)*JCTA(INDXL,1,1,1)+ &
               JCTA(INDXL,1,1,2)*JCTA(INDXL,1,1,2))
            AMAT(INDX,1) = AMAT(INDX,1) + CONTRB
            AMAT(INDX,5) = AMAT(INDX,5) - CONTRB
            CONTRB = -FACT*(JCTA(INDXL,1,1,1)*JCTA(INDXL,1,2,1)+ &
               JCTA(INDXL,1,1,2)*JCTA(INDXL,1,2,2))
            AMAT(INDX,2) = AMAT(INDX,2) - 0.25*CONTRB
            AMAT(INDX,3) = AMAT(INDX,3) - 0.25*CONTRB
            AMAT(INDX,7) = AMAT(INDX,7) + 0.25*CONTRB
            AMAT(INDX,8) = AMAT(INDX,8) + 0.25*CONTRB
         END IF
!           --- contribution of bottom flux
         IF ( INDXB.GT.1 .AND. DEPTH(INDXB).GT.DEPMIN ) THEN
            DEPF = DEPTH(INDXB)+DEPTH(INDX)
            JAC  = JCTA(INDXB,2,1,1)*JCTA(INDXB,2,2,2) - &
               JCTA(INDXB,2,1,2)*JCTA(INDXB,2,2,1)
            IF ( JAC.NE.0. ) THEN
               FACT = -DEPF/JAC
            ELSE
               FACT = 0.
            END IF
            CONTRB = -FACT*(JCTA(INDXB,2,2,1)*JCTA(INDXB,2,2,1)+ &
               JCTA(INDXB,2,2,2)*JCTA(INDXB,2,2,2))
            AMAT(INDX,1) = AMAT(INDX,1) + CONTRB
            AMAT(INDX,3) = AMAT(INDX,3) - CONTRB
            CONTRB = -FACT*(JCTA(INDXB,2,2,1)*JCTA(INDXB,2,1,1)+ &
               JCTA(INDXB,2,2,2)*JCTA(INDXB,2,1,2))
            AMAT(INDX,2) = AMAT(INDX,2) - 0.25*CONTRB
            AMAT(INDX,4) = AMAT(INDX,4) + 0.25*CONTRB
            AMAT(INDX,5) = AMAT(INDX,5) - 0.25*CONTRB
            AMAT(INDX,6) = AMAT(INDX,6) + 0.25*CONTRB
         END IF
         AMAT(INDX,5) = AMAT(INDX,5) + 2.*AMAT(INDX,7)
         AMAT(INDX,2) = AMAT(INDX,2) - AMAT(INDX,7)
         AMAT(INDX,7) = 0.
         AMAT(INDX,1) = AMAT(INDX,1) + 2.*AMAT(INDX,8)
         AMAT(INDX,3) = AMAT(INDX,3) - AMAT(INDX,8)
         AMAT(INDX,8) = 0.
         AMAT(INDX,6) = AMAT(INDX,6) + 2.*AMAT(INDX,9)
         AMAT(INDX,4) = AMAT(INDX,4) - AMAT(INDX,9)
         AMAT(INDX,9) = 0.
      END IF
      IF ( AMAT(INDX,1).EQ.0. ) THEN
         AMAT(INDX,:) = 0.0
         AMAT(INDX,1) = 1.0
         RHS (INDX  ) = 0.0
      END IF
   END DO

!     --- left boundary (IX=1)
   DO IY = 2, MYC-1
      INDX  = KGRPNT(1,IY  )
      INDXR = KGRPNT(2,IY  )
      INDXB = KGRPNT(1,IY-1)
      INDXU = KGRPNT(1,IY+1)
      IF ( INDX.GT.1 .AND. DEPTH(INDX).GT.DEPMIN ) THEN
!           --- contribution of right flux
         IF ( INDXR.GT.1 .AND. DEPTH(INDXR).GT.DEPMIN ) THEN
            DEPF = DEPTH(INDX)+DEPTH(INDXR)
            JAC  = JCTA(INDX,1,1,1)*JCTA(INDX,1,2,2) - &
               JCTA(INDX,1,1,2)*JCTA(INDX,1,2,1)
            IF ( JAC.NE.0. ) THEN
               FACT = -DEPF/JAC
            ELSE
               FACT = 0.
            END IF
            CONTRB = FACT*(JCTA(INDX,1,1,1)*JCTA(INDX,1,1,1)+ &
               JCTA(INDX,1,1,2)*JCTA(INDX,1,1,2))
            AMAT(INDX,1) = AMAT(INDX,1) - CONTRB
            AMAT(INDX,6) = AMAT(INDX,6) + CONTRB
            CONTRB = FACT*(JCTA(INDX,1,1,1)*JCTA(INDX,1,2,1)+ &
               JCTA(INDX,1,1,2)*JCTA(INDX,1,2,2))
            AMAT(INDX,3) = AMAT(INDX,3) - 0.25*CONTRB
            AMAT(INDX,4) = AMAT(INDX,4) - 0.25*CONTRB
            AMAT(INDX,8) = AMAT(INDX,8) + 0.25*CONTRB
            AMAT(INDX,9) = AMAT(INDX,9) + 0.25*CONTRB
         END IF
!           --- contribution of upper flux
         IF ( INDXU.GT.1 .AND. DEPTH(INDXU).GT.DEPMIN ) THEN
            DEPF = 0.5*(DEPTH(INDX)+DEPTH(INDXU))
            JAC  = JCTA(INDX,2,1,1)*JCTA(INDX,2,2,2) - &
               JCTA(INDX,2,1,2)*JCTA(INDX,2,2,1)
            IF ( JAC.NE.0. ) THEN
               FACT = -DEPF/JAC
            ELSE
               FACT = 0.
            END IF
            CONTRB = FACT*(JCTA(INDX,2,2,1)*JCTA(INDX,2,2,1)+ &
               JCTA(INDX,2,2,2)*JCTA(INDX,2,2,2))
            AMAT(INDX,1) = AMAT(INDX,1) - CONTRB
            AMAT(INDX,8) = AMAT(INDX,8) + CONTRB
            CONTRB = FACT*(JCTA(INDX,2,2,1)*JCTA(INDX,2,1,1)+ &
               JCTA(INDX,2,2,2)*JCTA(INDX,2,1,2))
            AMAT(INDX,5) = AMAT(INDX,5) - 0.25*CONTRB
            AMAT(INDX,6) = AMAT(INDX,6) + 0.25*CONTRB
            AMAT(INDX,7) = AMAT(INDX,7) - 0.25*CONTRB
            AMAT(INDX,9) = AMAT(INDX,9) + 0.25*CONTRB
         END IF
!           --- contribution of bottom flux
         IF ( INDXB.GT.1 .AND. DEPTH(INDXB).GT.DEPMIN ) THEN
            DEPF = 0.5*(DEPTH(INDXB)+DEPTH(INDX))
            JAC  = JCTA(INDXB,2,1,1)*JCTA(INDXB,2,2,2) - &
               JCTA(INDXB,2,1,2)*JCTA(INDXB,2,2,1)
            IF ( JAC.NE.0. ) THEN
               FACT = -DEPF/JAC
            ELSE
               FACT = 0.
            END IF
            CONTRB = -FACT*(JCTA(INDXB,2,2,1)*JCTA(INDXB,2,2,1)+ &
               JCTA(INDXB,2,2,2)*JCTA(INDXB,2,2,2))
            AMAT(INDX,1) = AMAT(INDX,1) + CONTRB
            AMAT(INDX,3) = AMAT(INDX,3) - CONTRB
            CONTRB = -FACT*(JCTA(INDXB,2,2,1)*JCTA(INDXB,2,1,1)+ &
               JCTA(INDXB,2,2,2)*JCTA(INDXB,2,1,2))
            AMAT(INDX,2) = AMAT(INDX,2) - 0.25*CONTRB
            AMAT(INDX,4) = AMAT(INDX,4) + 0.25*CONTRB
            AMAT(INDX,5) = AMAT(INDX,5) - 0.25*CONTRB
            AMAT(INDX,6) = AMAT(INDX,6) + 0.25*CONTRB
         END IF
         AMAT(INDX,3) = AMAT(INDX,3) + 2.*AMAT(INDX,2)
         AMAT(INDX,4) = AMAT(INDX,4) - AMAT(INDX,2)
         AMAT(INDX,2) = 0.
         AMAT(INDX,1) = AMAT(INDX,1) + 2.*AMAT(INDX,5)
         AMAT(INDX,6) = AMAT(INDX,6) - AMAT(INDX,5)
         AMAT(INDX,5) = 0.
         AMAT(INDX,8) = AMAT(INDX,8) + 2.*AMAT(INDX,7)
         AMAT(INDX,9) = AMAT(INDX,9) - AMAT(INDX,7)
         AMAT(INDX,7) = 0.
      END IF
      IF ( AMAT(INDX,1).EQ.0. ) THEN
         AMAT(INDX,:) = 0.0
         AMAT(INDX,1) = 1.0
         RHS (INDX  ) = 0.0
      END IF
   END DO

!     --- right boundary (IX=MXC)
   DO IY = 2, MYC-1
      INDX  = KGRPNT(MXC  ,IY  )
      INDXL = KGRPNT(MXC-1,IY  )
      INDXB = KGRPNT(MXC  ,IY-1)
      INDXU = KGRPNT(MXC  ,IY+1)
      IF ( INDX.GT.1 .AND. DEPTH(INDX).GT.DEPMIN ) THEN
!           --- contribution of left flux
         IF ( INDXL.GT.1 .AND. DEPTH(INDXL).GT.DEPMIN ) THEN
            DEPF = DEPTH(INDXL)+DEPTH(INDX)
            JAC  = JCTA(INDXL,1,1,1)*JCTA(INDXL,1,2,2) - &
               JCTA(INDXL,1,1,2)*JCTA(INDXL,1,2,1)
            IF ( JAC.NE.0. ) THEN
               FACT = -DEPF/JAC
            ELSE
               FACT = 0.
            END IF
            CONTRB = -FACT*(JCTA(INDXL,1,1,1)*JCTA(INDXL,1,1,1)+ &
               JCTA(INDXL,1,1,2)*JCTA(INDXL,1,1,2))
            AMAT(INDX,1) = AMAT(INDX,1) + CONTRB
            AMAT(INDX,5) = AMAT(INDX,5) - CONTRB
            CONTRB = -FACT*(JCTA(INDXL,1,1,1)*JCTA(INDXL,1,2,1)+ &
               JCTA(INDXL,1,1,2)*JCTA(INDXL,1,2,2))
            AMAT(INDX,2) = AMAT(INDX,2) - 0.25*CONTRB
            AMAT(INDX,3) = AMAT(INDX,3) - 0.25*CONTRB
            AMAT(INDX,7) = AMAT(INDX,7) + 0.25*CONTRB
            AMAT(INDX,8) = AMAT(INDX,8) + 0.25*CONTRB
         END IF
!           --- contribution of upper flux
         IF ( INDXU.GT.1 .AND. DEPTH(INDXU).GT.DEPMIN ) THEN
            DEPF = 0.5*(DEPTH(INDX)+DEPTH(INDXU))
            JAC  = JCTA(INDX,2,1,1)*JCTA(INDX,2,2,2) - &
               JCTA(INDX,2,1,2)*JCTA(INDX,2,2,1)
            IF ( JAC.NE.0. ) THEN
               FACT = -DEPF/JAC
            ELSE
               FACT = 0.
            END IF
            CONTRB = FACT*(JCTA(INDX,2,2,1)*JCTA(INDX,2,2,1)+ &
               JCTA(INDX,2,2,2)*JCTA(INDX,2,2,2))
            AMAT(INDX,1) = AMAT(INDX,1) - CONTRB
            AMAT(INDX,8) = AMAT(INDX,8) + CONTRB
            CONTRB = FACT*(JCTA(INDX,2,2,1)*JCTA(INDX,2,1,1)+ &
               JCTA(INDX,2,2,2)*JCTA(INDX,2,1,2))
            AMAT(INDX,5) = AMAT(INDX,5) - 0.25*CONTRB
            AMAT(INDX,6) = AMAT(INDX,6) + 0.25*CONTRB
            AMAT(INDX,7) = AMAT(INDX,7) - 0.25*CONTRB
            AMAT(INDX,9) = AMAT(INDX,9) + 0.25*CONTRB
         END IF
!           --- contribution of bottom flux
         IF ( INDXB.GT.1 .AND. DEPTH(INDXB).GT.DEPMIN ) THEN
            DEPF = 0.5*(DEPTH(INDXB)+DEPTH(INDX))
            JAC  = JCTA(INDXB,2,1,1)*JCTA(INDXB,2,2,2) - &
               JCTA(INDXB,2,1,2)*JCTA(INDXB,2,2,1)
            IF ( JAC.NE.0. ) THEN
               FACT = -DEPF/JAC
            ELSE
               FACT = 0.
            END IF
            CONTRB = -FACT*(JCTA(INDXB,2,2,1)*JCTA(INDXB,2,2,1)+ &
               JCTA(INDXB,2,2,2)*JCTA(INDXB,2,2,2))
            AMAT(INDX,1) = AMAT(INDX,1) + CONTRB
            AMAT(INDX,3) = AMAT(INDX,3) - CONTRB
            CONTRB = -FACT*(JCTA(INDXB,2,2,1)*JCTA(INDXB,2,1,1)+ &
               JCTA(INDXB,2,2,2)*JCTA(INDXB,2,1,2))
            AMAT(INDX,2) = AMAT(INDX,2) - 0.25*CONTRB
            AMAT(INDX,4) = AMAT(INDX,4) + 0.25*CONTRB
            AMAT(INDX,5) = AMAT(INDX,5) - 0.25*CONTRB
            AMAT(INDX,6) = AMAT(INDX,6) + 0.25*CONTRB
         END IF
         AMAT(INDX,3) = AMAT(INDX,3) + 2.*AMAT(INDX,4)
         AMAT(INDX,2) = AMAT(INDX,2) - AMAT(INDX,4)
         AMAT(INDX,4) = 0.
         AMAT(INDX,1) = AMAT(INDX,1) + 2.*AMAT(INDX,6)
         AMAT(INDX,5) = AMAT(INDX,5) - AMAT(INDX,6)
         AMAT(INDX,6) = 0.
         AMAT(INDX,8) = AMAT(INDX,8) + 2.*AMAT(INDX,9)
         AMAT(INDX,7) = AMAT(INDX,7) - AMAT(INDX,9)
         AMAT(INDX,9) = 0.
      END IF
      IF ( AMAT(INDX,1).EQ.0. ) THEN
         AMAT(INDX,:) = 0.0
         AMAT(INDX,1) = 1.0
         RHS (INDX  ) = 0.0
      END IF
   END DO

!     --- left-lower corner (IX=1,IY=1)
   INDX  = KGRPNT(1,1)
   INDXR = KGRPNT(2,1)
   INDXU = KGRPNT(1,2)
   IF ( INDX.GT.1 .AND. DEPTH(INDX).GT.DEPMIN ) THEN
!        --- contribution of right flux
      IF ( INDXR.GT.1 .AND. DEPTH(INDXR).GT.DEPMIN ) THEN
         DEPF = DEPTH(INDX)+DEPTH(INDXR)
         JAC  = JCTA(INDX,1,1,1)*JCTA(INDX,1,2,2) - &
            JCTA(INDX,1,1,2)*JCTA(INDX,1,2,1)
         IF ( JAC.NE.0. ) THEN
            FACT = -DEPF/JAC
         ELSE
            FACT = 0.
         END IF
         CONTRB = FACT*(JCTA(INDX,1,1,1)*JCTA(INDX,1,1,1)+ &
            JCTA(INDX,1,1,2)*JCTA(INDX,1,1,2))
         AMAT(INDX,1) = AMAT(INDX,1) - CONTRB
         AMAT(INDX,6) = AMAT(INDX,6) + CONTRB
         CONTRB = FACT*(JCTA(INDX,1,1,1)*JCTA(INDX,1,2,1)+ &
            JCTA(INDX,1,1,2)*JCTA(INDX,1,2,2))
         AMAT(INDX,3) = AMAT(INDX,3) - 0.25*CONTRB
         AMAT(INDX,4) = AMAT(INDX,4) - 0.25*CONTRB
         AMAT(INDX,8) = AMAT(INDX,8) + 0.25*CONTRB
         AMAT(INDX,9) = AMAT(INDX,9) + 0.25*CONTRB
      END IF
!        --- contribution of upper flux
      IF ( INDXU.GT.1 .AND. DEPTH(INDXU).GT.DEPMIN ) THEN
         DEPF = DEPTH(INDX)+DEPTH(INDXU)
         JAC  = JCTA(INDX,2,1,1)*JCTA(INDX,2,2,2) - &
            JCTA(INDX,2,1,2)*JCTA(INDX,2,2,1)
         IF ( JAC.NE.0. ) THEN
            FACT = -DEPF/JAC
         ELSE
            FACT = 0.
         END IF
         CONTRB = FACT*(JCTA(INDX,2,2,1)*JCTA(INDX,2,2,1)+ &
            JCTA(INDX,2,2,2)*JCTA(INDX,2,2,2))
         AMAT(INDX,1) = AMAT(INDX,1) - CONTRB
         AMAT(INDX,8) = AMAT(INDX,8) + CONTRB
         CONTRB = FACT*(JCTA(INDX,2,2,1)*JCTA(INDX,2,1,1)+ &
            JCTA(INDX,2,2,2)*JCTA(INDX,2,1,2))
         AMAT(INDX,5) = AMAT(INDX,5) - 0.25*CONTRB
         AMAT(INDX,6) = AMAT(INDX,6) + 0.25*CONTRB
         AMAT(INDX,7) = AMAT(INDX,7) - 0.25*CONTRB
         AMAT(INDX,9) = AMAT(INDX,9) + 0.25*CONTRB
      END IF
      AMAT(INDX,1) = AMAT(INDX,1) + 2.*AMAT(INDX,3)
      AMAT(INDX,8) = AMAT(INDX,8) - AMAT(INDX,3)
      AMAT(INDX,3) = 0.
      AMAT(INDX,6) = AMAT(INDX,6) + 2.*AMAT(INDX,4)
      AMAT(INDX,9) = AMAT(INDX,9) - AMAT(INDX,4)
      AMAT(INDX,4) = 0.
      AMAT(INDX,1) = AMAT(INDX,1) + 2.*AMAT(INDX,5)
      AMAT(INDX,6) = AMAT(INDX,6) - AMAT(INDX,5)
      AMAT(INDX,5) = 0.
      AMAT(INDX,8) = AMAT(INDX,8) + 2.*AMAT(INDX,7)
      AMAT(INDX,9) = AMAT(INDX,9) - AMAT(INDX,7)
      AMAT(INDX,7) = 0.
   END IF
   IF ( AMAT(INDX,1).EQ.0. ) THEN
      AMAT(INDX,:) = 0.0
      AMAT(INDX,1) = 1.0
      RHS (INDX  ) = 0.0
   END IF

!     --- right-lower corner (IX=MXC,IY=1)
   INDX  = KGRPNT(MXC  ,1)
   INDXL = KGRPNT(MXC-1,1)
   INDXU = KGRPNT(MXC  ,2)
   IF ( INDX.GT.1 .AND. DEPTH(INDX).GT.DEPMIN ) THEN
!        --- contribution of left flux
      IF ( INDXL.GT.1 .AND. DEPTH(INDXL).GT.DEPMIN ) THEN
         DEPF = DEPTH(INDXL)+DEPTH(INDX)
         JAC  = JCTA(INDXL,1,1,1)*JCTA(INDXL,1,2,2) - &
            JCTA(INDXL,1,1,2)*JCTA(INDXL,1,2,1)
         IF ( JAC.NE.0. ) THEN
            FACT = -DEPF/JAC
         ELSE
            FACT = 0.
         END IF
         CONTRB = -FACT*(JCTA(INDXL,1,1,1)*JCTA(INDXL,1,1,1)+ &
            JCTA(INDXL,1,1,2)*JCTA(INDXL,1,1,2))
         AMAT(INDX,1) = AMAT(INDX,1) + CONTRB
         AMAT(INDX,5) = AMAT(INDX,5) - CONTRB
         CONTRB = -FACT*(JCTA(INDXL,1,1,1)*JCTA(INDXL,1,2,1)+ &
            JCTA(INDXL,1,1,2)*JCTA(INDXL,1,2,2))
         AMAT(INDX,2) = AMAT(INDX,2) - 0.25*CONTRB
         AMAT(INDX,3) = AMAT(INDX,3) - 0.25*CONTRB
         AMAT(INDX,7) = AMAT(INDX,7) + 0.25*CONTRB
         AMAT(INDX,8) = AMAT(INDX,8) + 0.25*CONTRB
      END IF
!        --- contribution of upper flux
      IF ( INDXU.GT.1 .AND. DEPTH(INDXU).GT.DEPMIN ) THEN
         DEPF = DEPTH(INDX)+DEPTH(INDXU)
         JAC  = JCTA(INDX,2,1,1)*JCTA(INDX,2,2,2) - &
            JCTA(INDX,2,1,2)*JCTA(INDX,2,2,1)
         IF ( JAC.NE.0. ) THEN
            FACT = -DEPF/JAC
         ELSE
            FACT = 0.
         END IF
         CONTRB = FACT*(JCTA(INDX,2,2,1)*JCTA(INDX,2,2,1)+ &
            JCTA(INDX,2,2,2)*JCTA(INDX,2,2,2))
         AMAT(INDX,1) = AMAT(INDX,1) - CONTRB
         AMAT(INDX,8) = AMAT(INDX,8) + CONTRB
         CONTRB = FACT*(JCTA(INDX,2,2,1)*JCTA(INDX,2,1,1)+ &
            JCTA(INDX,2,2,2)*JCTA(INDX,2,1,2))
         AMAT(INDX,5) = AMAT(INDX,5) - 0.25*CONTRB
         AMAT(INDX,6) = AMAT(INDX,6) + 0.25*CONTRB
         AMAT(INDX,7) = AMAT(INDX,7) - 0.25*CONTRB
         AMAT(INDX,9) = AMAT(INDX,9) + 0.25*CONTRB
      END IF
      AMAT(INDX,5) = AMAT(INDX,5) + 2.*AMAT(INDX,2)
      AMAT(INDX,7) = AMAT(INDX,7) - AMAT(INDX,2)
      AMAT(INDX,2) = 0.
      AMAT(INDX,1) = AMAT(INDX,1) + 2.*AMAT(INDX,3)
      AMAT(INDX,8) = AMAT(INDX,8) - AMAT(INDX,3)
      AMAT(INDX,3) = 0.
      AMAT(INDX,1) = AMAT(INDX,1) + 2.*AMAT(INDX,6)
      AMAT(INDX,5) = AMAT(INDX,5) - AMAT(INDX,6)
      AMAT(INDX,6) = 0.
      AMAT(INDX,8) = AMAT(INDX,8) + 2.*AMAT(INDX,9)
      AMAT(INDX,7) = AMAT(INDX,7) - AMAT(INDX,9)
      AMAT(INDX,9) = 0.
   END IF
   IF ( AMAT(INDX,1).EQ.0. ) THEN
      AMAT(INDX,:) = 0.0
      AMAT(INDX,1) = 1.0
      RHS (INDX  ) = 0.0
   END IF

!     --- left-upper corner (IX=1,IY=MYC)
   INDX  = KGRPNT(1,MYC  )
   INDXR = KGRPNT(2,MYC  )
   INDXB = KGRPNT(1,MYC-1)
   IF ( INDX.GT.1 .AND. DEPTH(INDX).GT.DEPMIN ) THEN
!        --- contribution of right flux
      IF ( INDXR.GT.1 .AND. DEPTH(INDXR).GT.DEPMIN ) THEN
         DEPF = DEPTH(INDX)+DEPTH(INDXR)
         JAC  = JCTA(INDX,1,1,1)*JCTA(INDX,1,2,2) - &
            JCTA(INDX,1,1,2)*JCTA(INDX,1,2,1)
         IF ( JAC.NE.0. ) THEN
            FACT = -DEPF/JAC
         ELSE
            FACT = 0.
         END IF
         CONTRB = FACT*(JCTA(INDX,1,1,1)*JCTA(INDX,1,1,1)+ &
            JCTA(INDX,1,1,2)*JCTA(INDX,1,1,2))
         AMAT(INDX,1) = AMAT(INDX,1) - CONTRB
         AMAT(INDX,6) = AMAT(INDX,6) + CONTRB
         CONTRB = FACT*(JCTA(INDX,1,1,1)*JCTA(INDX,1,2,1)+ &
            JCTA(INDX,1,1,2)*JCTA(INDX,1,2,2))
         AMAT(INDX,3) = AMAT(INDX,3) - 0.25*CONTRB
         AMAT(INDX,4) = AMAT(INDX,4) - 0.25*CONTRB
         AMAT(INDX,8) = AMAT(INDX,8) + 0.25*CONTRB
         AMAT(INDX,9) = AMAT(INDX,9) + 0.25*CONTRB
      END IF
!        --- contribution of bottom flux
      IF ( INDXB.GT.1 .AND. DEPTH(INDXB).GT.DEPMIN ) THEN
         DEPF = DEPTH(INDXB)+DEPTH(INDX)
         JAC  = JCTA(INDXB,2,1,1)*JCTA(INDXB,2,2,2) - &
            JCTA(INDXB,2,1,2)*JCTA(INDXB,2,2,1)
         IF ( JAC.NE.0. ) THEN
            FACT = -DEPF/JAC
         ELSE
            FACT = 0.
         END IF
         CONTRB = -FACT*(JCTA(INDXB,2,2,1)*JCTA(INDXB,2,2,1)+ &
            JCTA(INDXB,2,2,2)*JCTA(INDXB,2,2,2))
         AMAT(INDX,1) = AMAT(INDX,1) + CONTRB
         AMAT(INDX,3) = AMAT(INDX,3) - CONTRB
         CONTRB = -FACT*(JCTA(INDXB,2,2,1)*JCTA(INDXB,2,1,1)+ &
            JCTA(INDXB,2,2,2)*JCTA(INDXB,2,1,2))
         AMAT(INDX,2) = AMAT(INDX,2) - 0.25*CONTRB
         AMAT(INDX,4) = AMAT(INDX,4) + 0.25*CONTRB
         AMAT(INDX,5) = AMAT(INDX,5) - 0.25*CONTRB
         AMAT(INDX,6) = AMAT(INDX,6) + 0.25*CONTRB
      END IF
      AMAT(INDX,1) = AMAT(INDX,1) + 2.*AMAT(INDX,8)
      AMAT(INDX,3) = AMAT(INDX,3) - AMAT(INDX,8)
      AMAT(INDX,8) = 0.
      AMAT(INDX,6) = AMAT(INDX,6) + 2.*AMAT(INDX,9)
      AMAT(INDX,4) = AMAT(INDX,4) - AMAT(INDX,9)
      AMAT(INDX,9) = 0.
      AMAT(INDX,3) = AMAT(INDX,3) + 2.*AMAT(INDX,2)
      AMAT(INDX,4) = AMAT(INDX,4) - AMAT(INDX,2)
      AMAT(INDX,2) = 0.
      AMAT(INDX,1) = AMAT(INDX,1) + 2.*AMAT(INDX,5)
      AMAT(INDX,6) = AMAT(INDX,6) - AMAT(INDX,5)
      AMAT(INDX,5) = 0.
   END IF
   IF ( AMAT(INDX,1).EQ.0. ) THEN
      AMAT(INDX,:) = 0.0
      AMAT(INDX,1) = 1.0
      RHS (INDX  ) = 0.0
   END IF

!     --- right-upper corner (IX=MXC,IY=MYC)
   INDX  = KGRPNT(MXC  ,MYC  )
   INDXL = KGRPNT(MXC-1,MYC  )
   INDXB = KGRPNT(MXC  ,MYC-1)
   IF ( INDX.GT.1 .AND. DEPTH(INDX).GT.DEPMIN ) THEN
!        --- contribution of left flux
      IF ( INDXL.GT.1 .AND. DEPTH(INDXL).GT.DEPMIN ) THEN
         DEPF = DEPTH(INDXL)+DEPTH(INDX)
         JAC  = JCTA(INDXL,1,1,1)*JCTA(INDXL,1,2,2) - &
            JCTA(INDXL,1,1,2)*JCTA(INDXL,1,2,1)
         IF ( JAC.NE.0. ) THEN
            FACT = -DEPF/JAC
         ELSE
            FACT = 0.
         END IF
         CONTRB = -FACT*(JCTA(INDXL,1,1,1)*JCTA(INDXL,1,1,1)+ &
            JCTA(INDXL,1,1,2)*JCTA(INDXL,1,1,2))
         AMAT(INDX,1) = AMAT(INDX,1) + CONTRB
         AMAT(INDX,5) = AMAT(INDX,5) - CONTRB
         CONTRB = -FACT*(JCTA(INDXL,1,1,1)*JCTA(INDXL,1,2,1)+ &
            JCTA(INDXL,1,1,2)*JCTA(INDXL,1,2,2))
         AMAT(INDX,2) = AMAT(INDX,2) - 0.25*CONTRB
         AMAT(INDX,3) = AMAT(INDX,3) - 0.25*CONTRB
         AMAT(INDX,7) = AMAT(INDX,7) + 0.25*CONTRB
         AMAT(INDX,8) = AMAT(INDX,8) + 0.25*CONTRB
      END IF
!        --- contribution of bottom flux
      IF ( INDXB.GT.1 .AND. DEPTH(INDXB).GT.DEPMIN ) THEN
         DEPF = DEPTH(INDXB)+DEPTH(INDX)
         JAC  = JCTA(INDXB,2,1,1)*JCTA(INDXB,2,2,2) - &
            JCTA(INDXB,2,1,2)*JCTA(INDXB,2,2,1)
         IF ( JAC.NE.0. ) THEN
            FACT = -DEPF/JAC
         ELSE
            FACT = 0.
         END IF
         CONTRB = -FACT*(JCTA(INDXB,2,2,1)*JCTA(INDXB,2,2,1)+ &
            JCTA(INDXB,2,2,2)*JCTA(INDXB,2,2,2))
         AMAT(INDX,1) = AMAT(INDX,1) + CONTRB
         AMAT(INDX,3) = AMAT(INDX,3) - CONTRB
         CONTRB = -FACT*(JCTA(INDXB,2,2,1)*JCTA(INDXB,2,1,1)+ &
            JCTA(INDXB,2,2,2)*JCTA(INDXB,2,1,2))
         AMAT(INDX,2) = AMAT(INDX,2) - 0.25*CONTRB
         AMAT(INDX,4) = AMAT(INDX,4) + 0.25*CONTRB
         AMAT(INDX,5) = AMAT(INDX,5) - 0.25*CONTRB
         AMAT(INDX,6) = AMAT(INDX,6) + 0.25*CONTRB
      END IF
      AMAT(INDX,5) = AMAT(INDX,5) + 2.*AMAT(INDX,7)
      AMAT(INDX,2) = AMAT(INDX,2) - AMAT(INDX,7)
      AMAT(INDX,7) = 0.
      AMAT(INDX,1) = AMAT(INDX,1) + 2.*AMAT(INDX,8)
      AMAT(INDX,3) = AMAT(INDX,3) - AMAT(INDX,8)
      AMAT(INDX,8) = 0.
      AMAT(INDX,3) = AMAT(INDX,3) + 2.*AMAT(INDX,4)
      AMAT(INDX,2) = AMAT(INDX,2) - AMAT(INDX,4)
      AMAT(INDX,4) = 0.
      AMAT(INDX,1) = AMAT(INDX,1) + 2.*AMAT(INDX,6)
      AMAT(INDX,5) = AMAT(INDX,5) - AMAT(INDX,6)
      AMAT(INDX,6) = 0.
   END IF
   IF ( AMAT(INDX,1).EQ.0. ) THEN
      AMAT(INDX,:) = 0.0
      AMAT(INDX,1) = 1.0
      RHS (INDX  ) = 0.0
   END IF

!     --- in case of nesting put Dirichlet boundary condition

   IF ( LSETUP.EQ.2 ) THEN
!        --- left and right boundaries
      DO IY = 1, MYC
         DO IX = 1, MXC, MXC-1
            INDX  = KGRPNT(IX,IY)
            AMAT(INDX,:) = 0.0
            AMAT(INDX,1) = 1.0
            IF ( INDX.GT.1 .AND. DEPTH(INDX).GT.DEPMIN ) THEN
               RHS(INDX) = SETUP(INDX)
            ELSE
               RHS(INDX) = 0.0
            END IF
         END DO
      END DO
!        --- lower and upper boundaries
      DO IY = 1, MYC, MYC-1
         DO IX = 1, MXC
            INDX  = KGRPNT(IX,IY)
            AMAT(INDX,:) = 0.0
            AMAT(INDX,1) = 1.0
            IF ( INDX.GT.1 .AND. DEPTH(INDX).GT.DEPMIN ) THEN
               RHS(INDX) = SETUP(INDX)
            ELSE
               RHS(INDX) = 0.0
            END IF
         END DO
      END DO
   END IF

!     --- allocate/reuse 2D solver workspace (with 1-cell zero halos on s_x,
!         s_z, s_b, s_p, s_d and s_a1..s_a4 so stencil and Schur-PCG loops
!         run uniformly without boundary checks)
   IF (.NOT.ALLOCATED(s_a1)) THEN
      ALLOCATE(s_d(0:MXC+1, 0:MYC+1), s_msinv(MXC, MYC), &
         s_a1(0:MXC+1, 0:MYC+1), s_a2(0:MXC+1, 0:MYC+1), &
         s_a3(0:MXC+1, 0:MYC+1), s_a4(0:MXC+1, 0:MYC+1), &
         s_a5(MXC, MYC), s_a6(MXC, MYC), s_a7(MXC, MYC), s_a8(MXC, MYC), &
         s_b(0:MXC+1, 0:MYC+1), &
         s_x(0:MXC+1, 0:MYC+1), s_r(MXC, MYC), s_r0(MXC, MYC), &
         s_p(0:MXC+1, 0:MYC+1), s_v(MXC, MYC), s_s(MXC, MYC), &
         s_t(0:MXC+1, 0:MYC+1), s_z(0:MXC+1, 0:MYC+1), &
         row_dot_a(MYC), row_dot_b(MYC), row_dot_c(MYC), row_rmax(MYC), row_ixinf(MYC))
   ELSE IF (SIZE(s_r,1).NE.MXC .OR. SIZE(s_r,2).NE.MYC) THEN
      DEALLOCATE(s_d, s_msinv, s_a1, s_a2, s_a3, s_a4, s_a5, s_a6, s_a7, s_a8, &
         s_b, s_x, s_r, s_r0, s_p, s_v, s_s, s_t, s_z, &
         row_dot_a, row_dot_b, row_dot_c, row_rmax, row_ixinf)
      ALLOCATE(s_d(0:MXC+1, 0:MYC+1), s_msinv(MXC, MYC), &
         s_a1(0:MXC+1, 0:MYC+1), s_a2(0:MXC+1, 0:MYC+1), &
         s_a3(0:MXC+1, 0:MYC+1), s_a4(0:MXC+1, 0:MYC+1), &
         s_a5(MXC, MYC), s_a6(MXC, MYC), s_a7(MXC, MYC), s_a8(MXC, MYC), &
         s_b(0:MXC+1, 0:MYC+1), &
         s_x(0:MXC+1, 0:MYC+1), s_r(MXC, MYC), s_r0(MXC, MYC), &
         s_p(0:MXC+1, 0:MYC+1), s_v(MXC, MYC), s_s(MXC, MYC), &
         s_t(0:MXC+1, 0:MYC+1), s_z(0:MXC+1, 0:MYC+1), &
         row_dot_a(MYC), row_dot_b(MYC), row_dot_c(MYC), row_rmax(MYC), row_ixinf(MYC))
   END IF
   s_d(0,:) = 0.0_real64;  s_d(MXC+1,:) = 0.0_real64;  s_d(:,0) = 0.0_real64;  s_d(:,MYC+1) = 0.0_real64
   s_a1(0,:) = 0.0_real64; s_a1(MXC+1,:) = 0.0_real64; s_a1(:,0) = 0.0_real64; s_a1(:,MYC+1) = 0.0_real64
   s_a2(0,:) = 0.0_real64; s_a2(MXC+1,:) = 0.0_real64; s_a2(:,0) = 0.0_real64; s_a2(:,MYC+1) = 0.0_real64
   s_a3(0,:) = 0.0_real64; s_a3(MXC+1,:) = 0.0_real64; s_a3(:,0) = 0.0_real64; s_a3(:,MYC+1) = 0.0_real64
   s_a4(0,:) = 0.0_real64; s_a4(MXC+1,:) = 0.0_real64; s_a4(:,0) = 0.0_real64; s_a4(:,MYC+1) = 0.0_real64
   s_b(0,:) = 0.0_real64;  s_b(MXC+1,:) = 0.0_real64;  s_b(:,0) = 0.0_real64;  s_b(:,MYC+1) = 0.0_real64
   s_x(0,:) = 0.0_real64;  s_x(MXC+1,:) = 0.0_real64;  s_x(:,0) = 0.0_real64;  s_x(:,MYC+1) = 0.0_real64
   s_p(0,:) = 0.0_real64;  s_p(MXC+1,:) = 0.0_real64;  s_p(:,0) = 0.0_real64;  s_p(:,MYC+1) = 0.0_real64
   s_t(0,:) = 0.0_real64;  s_t(MXC+1,:) = 0.0_real64;  s_t(:,0) = 0.0_real64;  s_t(:,MYC+1) = 0.0_real64
   s_z(0,:) = 0.0_real64;  s_z(MXC+1,:) = 0.0_real64;  s_z(:,0) = 0.0_real64;  s_z(:,MYC+1) = 0.0_real64
   CONVERGED = .TRUE.
   solver_done_s = .FALSE.
   solver_fallback_s = .FALSE.
   solver_it_s = 0
   solver_resm_s = 0.0_real64
   solver_resm0_s = 0.0_real64
   solver_ixinf_s = 0
   solver_iyinf_s = 0
   !$OMP END MASTER
   !$OMP BARRIER

!     --- pack row-scaled matrix D^{-1} A and right-hand side D^{-1} b into
!         contiguous 2D SoA double-precision arrays. s_d stores the boundary-
!         weighted diagonal W * AMAT(INDX,1) (W = 0.5 on grid edges, 0.25 at
!         corners) so W * A is symmetric on 5-point orthogonal grids.
   !$OMP DO SCHEDULE(STATIC)
   DO IY = 1, MYC
      ROW_NON5 = .FALSE.
      DO IX = 1, MXC
         INDX = KGRPNT(IX, IY)
         IF (INDX.GT.1 .AND. AMAT(INDX,1).NE.0.) THEN
            INV_D = 1.0_real64 / REAL(AMAT(INDX,1), real64)
            s_d(IX,IY)  = REAL(AMAT(INDX,1), real64)
            IF (IX.EQ.1 .OR. IX.EQ.MXC) s_d(IX,IY) = 0.5_real64 * s_d(IX,IY)
            IF (IY.EQ.1 .OR. IY.EQ.MYC) s_d(IX,IY) = 0.5_real64 * s_d(IX,IY)
            s_a1(IX,IY) = REAL(AMAT(INDX,3), real64) * INV_D
            s_a2(IX,IY) = REAL(AMAT(INDX,5), real64) * INV_D
            s_a3(IX,IY) = REAL(AMAT(INDX,6), real64) * INV_D
            s_a4(IX,IY) = REAL(AMAT(INDX,8), real64) * INV_D
            s_a5(IX,IY) = REAL(AMAT(INDX,2), real64) * INV_D
            s_a6(IX,IY) = REAL(AMAT(INDX,4), real64) * INV_D
            s_a7(IX,IY) = REAL(AMAT(INDX,7), real64) * INV_D
            s_a8(IX,IY) = REAL(AMAT(INDX,9), real64) * INV_D
            s_b(IX,IY)  = REAL(RHS(INDX), real64) * INV_D
            s_x(IX,IY)  = REAL(SETUP(INDX), real64)
            IF (s_a5(IX,IY).NE.0.0_real64 .OR. s_a6(IX,IY).NE.0.0_real64 .OR. &
               s_a7(IX,IY).NE.0.0_real64 .OR. s_a8(IX,IY).NE.0.0_real64) ROW_NON5 = .TRUE.
         ELSE
            s_d(IX,IY)  = 0.0_real64
            s_a1(IX,IY) = 0.0_real64; s_a2(IX,IY) = 0.0_real64
            s_a3(IX,IY) = 0.0_real64; s_a4(IX,IY) = 0.0_real64
            s_a5(IX,IY) = 0.0_real64; s_a6(IX,IY) = 0.0_real64
            s_a7(IX,IY) = 0.0_real64; s_a8(IX,IY) = 0.0_real64
            s_b(IX,IY)  = 0.0_real64
            s_x(IX,IY)  = 0.0_real64
         END IF
      END DO
      row_dot_a(IY) = MERGE(1.0_real64, 0.0_real64, ROW_NON5)
   END DO
   !$OMP END DO

   FIVE_PT = ALL(row_dot_a(1:MYC) .EQ. 0.0_real64)
   IS_SYM = .FALSE.
   IF (FIVE_PT .AND. LSETUP.EQ.1) THEN
      !$OMP DO SCHEDULE(STATIC)
      DO IY = 1, MYC
         ROW_NON5 = .FALSE.
         DO IX = 1, MXC
            IF (s_d(IX,IY).LT.0.0_real64) THEN
               ROW_NON5 = .TRUE.
            ELSE IF (s_d(IX,IY).GT.0.0_real64) THEN
               IF (IX.LT.MXC) THEN
                  IF (ABS(s_d(IX,IY)*s_a3(IX,IY) - s_d(IX+1,IY)*s_a2(IX+1,IY)) .GT. &
                     1.0E-4_real64 * (ABS(s_d(IX,IY)*s_a3(IX,IY)) + ABS(s_d(IX+1,IY)*s_a2(IX+1,IY)) + 1.0E-20_real64)) &
                     ROW_NON5 = .TRUE.
               END IF
               IF (IY.LT.MYC) THEN
                  IF (ABS(s_d(IX,IY)*s_a4(IX,IY) - s_d(IX,IY+1)*s_a1(IX,IY+1)) .GT. &
                     1.0E-4_real64 * (ABS(s_d(IX,IY)*s_a4(IX,IY)) + ABS(s_d(IX,IY+1)*s_a1(IX,IY+1)) + 1.0E-20_real64)) &
                     ROW_NON5 = .TRUE.
               END IF
            END IF
         END DO
         row_dot_b(IY) = MERGE(1.0_real64, 0.0_real64, ROW_NON5)
      END DO
      !$OMP END DO
      IS_SYM = ALL(row_dot_b(1:MYC) .EQ. 0.0_real64)
   END IF

!     --- set parameters for the solver

   REPS     = PNUMS(PNUMS_SUPEPS)
   REPS_D   = REAL(REPS, real64)
!  Upstream SOR checks |x^{k+1}-x^k| <= REPS with XOMEG ~ 1.85, which leaves a
!  tighter scaled residual than REPS itself; target 0.1*REPS in BiCGSTAB so the
!  smooth low-frequency Poisson modes match the converged solution closely.
   REPS_KRY = 0.1_real64 * REPS_D
   IAMOUT   = INT(PNUMS(PNUMS_SUPPRN))
   MAXIT    = INT(PNUMS(PNUMS_SUPMAX))

!     --- compute initial scaled residual r = b_s - A_s * x and its inf-norm.
!         Because A_s = D^{-1} A, ||r||_inf equals the Jacobi update norm
!         used as the stopping criterion in upstream SETUP2D.
   CALL setup2d_spmv(MXC, MYC, FIVE_PT, s_x, s_r, SUB_FROM_B=.TRUE.)
   !$OMP DO SCHEDULE(STATIC)
   DO IY = 1, MYC
      RMAX_ROW = 0.0_real64
      IXINF_ROW = 0
      DO IX = 1, MXC
         s_r0(IX,IY) = s_r(IX,IY)
         RV = ABS(s_r(IX,IY))
         IF (RV.GT.RMAX_ROW) THEN
            RMAX_ROW = RV
            IXINF_ROW = IX
         END IF
      END DO
      row_rmax(IY) = RMAX_ROW
      row_ixinf(IY) = IXINF_ROW
   END DO
   !$OMP END DO

   !$OMP MASTER
   solver_resm0_s = 0.0_real64
   solver_ixinf_s = 0
   solver_iyinf_s = 0
   DO IY = 1, MYC
      IF (row_rmax(IY).GT.solver_resm0_s) THEN
         solver_resm0_s = row_rmax(IY)
         solver_ixinf_s = row_ixinf(IY)
         solver_iyinf_s = IY
      END IF
   END DO
   solver_resm_s = solver_resm0_s
   IF (solver_resm0_s.LE.REPS_KRY) THEN
      solver_done_s = .TRUE.
      solver_it_s = 1
      IF (IAMOUT.EQ.2) THEN
         WRITE (PRINTF,'(A,I3,A,E12.6,A,I3,A,I3,A)') &
            ' ++ SETUP2D: iter = ',1,'    res = ',REAL(solver_resm0_s), &
            ' in (IX,IY) = (',solver_ixinf_s,',',solver_iyinf_s,')'
      END IF
   ELSE IF (.NOT.(solver_resm0_s.LE.1.0E8_real64)) THEN
      solver_fallback_s = .TRUE.
   END IF
   !$OMP END MASTER
   !$OMP BARRIER

!     --- solve the linear system in double precision. Symmetric 5-point
!         Neumann grids solve the reduced Red-only Schur complement on
!         compact unit-stride Red/Black arrays: serial on master (zero
!         OpenMP barriers, L2-resident) up to 32768 grid points where
!         Windows/OpenMP barrier latency outweighs parallel compute, and
!         3-barrier Chronopoulos-Gear parallel PCG on larger grids.
!         Non-symmetric, 9-point or Dirichlet grids use serial SoA BiCGSTAB
!         for small grids (< 4000) and fused parallel SoA BiCGSTAB above.
!         Every route is thread-deterministic.
   MAXIT_KRY = MIN(MAXIT, 250)
   IF (MXC * MYC .LT. 4000) THEN
      !$OMP MASTER
      IF (.NOT.solver_done_s .AND. .NOT.solver_fallback_s .AND. MAXIT_KRY.GT.0) THEN
         CALL setup2d_bicgstab_serial(MXC, MYC, FIVE_PT, MAXIT_KRY, REPS_D, REPS_KRY, IAMOUT)
      END IF
      !$OMP END MASTER
      !$OMP BARRIER
   ELSE IF (IS_SYM .AND. MXC * MYC .LE. 32768) THEN
      !$OMP MASTER
      IF (.NOT.solver_done_s .AND. .NOT.solver_fallback_s .AND. MAXIT_KRY.GT.0) THEN
         CALL setup2d_schur_pcg_serial(MXC, MYC, MAXIT_KRY, REPS_D, REPS_KRY, IAMOUT)
      END IF
      !$OMP END MASTER
      !$OMP BARRIER
   ELSE IF (.NOT.solver_done_s .AND. .NOT.solver_fallback_s .AND. MAXIT_KRY.GT.0) THEN
      IF (IS_SYM) THEN
         CALL setup2d_schur_pcg_parallel(MXC, MYC, MAXIT_KRY, REPS_D, REPS_KRY, IAMOUT)
      ELSE
         CALL setup2d_bicgstab_parallel(MXC, MYC, FIVE_PT, MAXIT_KRY, REPS_D, REPS_KRY, IAMOUT)
      END IF
   END IF

!     --- fallback: parallel Red-Black (5-point) or 4-color (9-point) SOR
!         whenever BiCGSTAB broke down, blew up, or did not reach REPS.
   DO_FALLBACK = .NOT.solver_done_s
   IF (DO_FALLBACK) THEN
!     If BiCGSTAB diverged (> 1e8 or NaN), restore initial SETUP before SOR.
      IF (.NOT.(solver_resm_s.LE.1.0E8_real64)) THEN
         !$OMP DO SCHEDULE(STATIC)
         DO IY = 1, MYC
            DO IX = 1, MXC
               INDX = KGRPNT(IX,IY)
               IF (INDX.GT.1 .AND. AMAT(INDX,1).NE.0.) THEN
                  s_x(IX,IY) = REAL(SETUP(INDX), real64)
               ELSE
                  s_x(IX,IY) = 0.0_real64
               END IF
            END DO
         END DO
         !$OMP END DO
      END IF

      IF ( RELAX.EQ.-1. ) THEN
         IF ( MCGRD.LT.100 ) THEN
            RHOV = 1. - 1./REAL(MCGRD)
         ELSE IF ( MCGRD.LT.1000 ) THEN
            RHOV = 1. - 3./REAL(MCGRD)
         ELSE
            RHOV = 1. - 10./REAL(MCGRD)
         END IF
         XOMEG = 2./(1.+SQRT(1.-RHOV*RHOV))
      ELSE
         XOMEG = RELAX
      END IF

      IT = solver_it_s
      ICONV = 0
      RESM = 1.
      RESMI = 1.
      XOM = 1.
      II = 0

      sor_fallback: DO WHILE ( ICONV.EQ.0 .AND. IT.LT.MAXIT )
         IT = IT + 1
         ICONV = 1
         RESMO = RESM
         XOM_D = REAL(XOM, real64)
         XOM1_D = 1.0_real64 - XOM_D

         !$OMP DO SCHEDULE(STATIC)
         DO IY = 1, MYC
            row_rmax(IY) = 0.0_real64
            row_ixinf(IY) = 0
         END DO
         !$OMP END DO

         IF (FIVE_PT) THEN
            DO COLOR = 0, 1
               !$OMP DO SCHEDULE(STATIC)
               DO IY = 1, MYC
                  RMAX_ROW = row_rmax(IY)
                  IXINF_ROW = row_ixinf(IY)
                  IX0 = 1 + MOD(IY + COLOR, 2)
                  DO IX = IX0, MXC, 2
                     SETPI_D = XOM_D * (s_b(IX,IY) &
                        - s_a1(IX,IY)*s_x(IX,IY-1) - s_a2(IX,IY)*s_x(IX-1,IY) &
                        - s_a3(IX,IY)*s_x(IX+1,IY) - s_a4(IX,IY)*s_x(IX,IY+1)) &
                        + XOM1_D * s_x(IX,IY)
                     RES_D = ABS(s_x(IX,IY) - SETPI_D)
                     IF (RES_D.GT.RMAX_ROW) THEN
                        RMAX_ROW = RES_D
                        IXINF_ROW = IX
                     END IF
                     s_x(IX,IY) = SETPI_D
                  END DO
                  row_rmax(IY) = RMAX_ROW
                  row_ixinf(IY) = IXINF_ROW
               END DO
               !$OMP END DO
            END DO
         ELSE
            DO ICOLOR_C = 0, 3
               ICOLOR_Y = ICOLOR_C / 2
               ICOLOR_X = MOD(ICOLOR_C, 2)
               IY0 = 1 + ICOLOR_Y
               IX0 = 1 + ICOLOR_X
               !$OMP DO SCHEDULE(STATIC)
               DO IY = IY0, MYC, 2
                  RMAX_ROW = row_rmax(IY)
                  IXINF_ROW = row_ixinf(IY)
                  DO IX = IX0, MXC, 2
                     SETPI_D = XOM_D * (s_b(IX,IY) &
                        - s_a1(IX,IY)*s_x(IX,IY-1)   - s_a2(IX,IY)*s_x(IX-1,IY) &
                        - s_a3(IX,IY)*s_x(IX+1,IY)   - s_a4(IX,IY)*s_x(IX,IY+1) &
                        - s_a5(IX,IY)*s_x(IX-1,IY-1) - s_a6(IX,IY)*s_x(IX+1,IY-1) &
                        - s_a7(IX,IY)*s_x(IX-1,IY+1) - s_a8(IX,IY)*s_x(IX+1,IY+1)) &
                        + XOM1_D * s_x(IX,IY)
                     RES_D = ABS(s_x(IX,IY) - SETPI_D)
                     IF (RES_D.GT.RMAX_ROW) THEN
                        RMAX_ROW = RES_D
                        IXINF_ROW = IX
                     END IF
                     s_x(IX,IY) = SETPI_D
                  END DO
                  row_rmax(IY) = RMAX_ROW
                  row_ixinf(IY) = IXINF_ROW
               END DO
               !$OMP END DO
            END DO
         END IF

         !$OMP MASTER
         solver_resm_s = 0.0_real64
         solver_ixinf_s = 0
         solver_iyinf_s = 0
         DO IY = 1, MYC
            IF (row_rmax(IY).GT.solver_resm_s) THEN
               solver_resm_s = row_rmax(IY)
               solver_ixinf_s = row_ixinf(IY)
               solver_iyinf_s = IY
            END IF
         END DO
         solver_it_s = IT
         !$OMP END MASTER
         !$OMP BARRIER

         RESM = REAL(solver_resm_s)
         IF (.NOT.(RESM.LE.1.E8)) THEN
            IT = MAXIT + 1
            ICONV = 0
            CYCLE sor_fallback
         END IF
         !$OMP MASTER
         IF ( IAMOUT.EQ.2 ) THEN
            WRITE (PRINTF,'(A,I3,A,E12.6,A,I3,A,I3,A)') &
               ' ++ SETUP2D: iter = ',IT,'    res = ',RESM, &
               ' in (IX,IY) = (',solver_ixinf_s,',',solver_iyinf_s,')'
         END IF
         !$OMP END MASTER
         IF ( RESM.GT.REPS ) THEN
            IF ( XOM.NE.1. ) THEN
               II = II + 1
               IF ( II.EQ.0 ) RESMI = RESM
               IF ( II.GT.0 .AND. &
                  RESM.GT.10.*RESMI*(XOMEG-1.)**II ) XOM = 1.
            ELSE
               XL = RESM/RESMO
               IF ( XL.GT.0.9*RHOV*RHOV ) THEN
                  XOM = XOMEG
                  II  = -10
               END IF
            END IF
            ICONV = 0
         END IF
      END DO sor_fallback

      !$OMP MASTER
      solver_done_s = (ICONV.EQ.1)
      solver_it_s = IT
      !$OMP END MASTER
      !$OMP BARRIER
   END IF

!     --- write converged solution back to SETUP (skip land index 1)
   IF (solver_done_s .OR. solver_resm_s.LE.1.0E8_real64) THEN
      !$OMP DO SCHEDULE(STATIC)
      DO IY = 1, MYC
         DO IX = 1, MXC
            INDX = KGRPNT(IX,IY)
            IF (INDX.GT.1) SETUP(INDX) = REAL(s_x(IX,IY))
         END DO
      END DO
      !$OMP END DO
   ELSE
      !$OMP DO SCHEDULE(STATIC)
      DO INDX = 1, MCGRD
         SETUP(INDX) = 0.
      END DO
      !$OMP END DO
   END IF

!     --- investigate the reason to stop

   !$OMP MASTER
   ICONV = MERGE(1, 0, solver_done_s)
   IT    = solver_it_s
   RESM  = REAL(solver_resm_s)
   RESM0 = REAL(solver_resm0_s)
   IF ( ICONV.EQ.0 ) THEN
      CONVERGED = .FALSE.
   END IF
   IF ( ICONV.EQ.0 .AND. IAMOUT.GE.1 ) THEN
      WRITE (PRINTF,'(A)') &
         ' ++ SETUP2D: no convergence for 2D Poisson equation'
      WRITE (PRINTF,'(A,I4)') &
         '             total number of iterations       = ',IT
      WRITE (PRINTF,'(A,E12.6)') &
         '             inf-norm of the residual         = ',RESM
      WRITE (PRINTF,'(A,E12.6)') &
         '             required accuracy                = ',REPS
   ELSE IF ( IAMOUT.EQ.3 ) THEN
      WRITE (PRINTF,'(A,E12.6)') &
         ' ++ SETUP2D: inf-norm of the initial residual = ',RESM0
      WRITE (PRINTF,'(A,I4)') &
         '             total number of iterations       = ',IT
      WRITE (PRINTF,'(A,E12.6)') &
         '             inf-norm of the residual         = ',RESM
   END IF
   !$OMP END MASTER
   !$OMP BARRIER

   RETURN
end subroutine SETUP2D

subroutine setup2d_spmv(nx, ny, five_pt, x_in, y_out, sub_from_b)
!  Apply the row-scaled 2D stencil A_s to x_in (with 1-cell zero halo):
!  y_out = b - A_s * x_in when sub_from_b is true, else y_out = A_s * x_in.
!  Executed cooperatively by all threads inside SWCOMP OpenMP region.
   integer, intent(in) :: nx, ny
   logical, intent(in) :: five_pt, sub_from_b
   real(real64), intent(in) :: x_in(0:nx+1, 0:ny+1)
   real(real64), intent(out) :: y_out(nx, ny)
   integer :: ix, iy
   real(real64) :: ax

   if (five_pt) then
      if (sub_from_b) then
         !$OMP DO SCHEDULE(STATIC)
         do iy = 1, ny
            !$OMP SIMD PRIVATE(ax)
            do ix = 1, nx
               ax = x_in(ix,iy) &
                  + s_a1(ix,iy)*x_in(ix,iy-1) + s_a2(ix,iy)*x_in(ix-1,iy) &
                  + s_a3(ix,iy)*x_in(ix+1,iy) + s_a4(ix,iy)*x_in(ix,iy+1)
               y_out(ix,iy) = s_b(ix,iy) - ax
            end do
         end do
         !$OMP END DO
      else
         !$OMP DO SCHEDULE(STATIC)
         do iy = 1, ny
            !$OMP SIMD
            do ix = 1, nx
               y_out(ix,iy) = x_in(ix,iy) &
                  + s_a1(ix,iy)*x_in(ix,iy-1) + s_a2(ix,iy)*x_in(ix-1,iy) &
                  + s_a3(ix,iy)*x_in(ix+1,iy) + s_a4(ix,iy)*x_in(ix,iy+1)
            end do
         end do
         !$OMP END DO
      end if
   else
      if (sub_from_b) then
         !$OMP DO SCHEDULE(STATIC)
         do iy = 1, ny
            !$OMP SIMD PRIVATE(ax)
            do ix = 1, nx
               ax = x_in(ix,iy) &
                  + s_a1(ix,iy)*x_in(ix,iy-1)   + s_a2(ix,iy)*x_in(ix-1,iy) &
                  + s_a3(ix,iy)*x_in(ix+1,iy)   + s_a4(ix,iy)*x_in(ix,iy+1) &
                  + s_a5(ix,iy)*x_in(ix-1,iy-1) + s_a6(ix,iy)*x_in(ix+1,iy-1) &
                  + s_a7(ix,iy)*x_in(ix-1,iy+1) + s_a8(ix,iy)*x_in(ix+1,iy+1)
               y_out(ix,iy) = s_b(ix,iy) - ax
            end do
         end do
         !$OMP END DO
      else
         !$OMP DO SCHEDULE(STATIC)
         do iy = 1, ny
            !$OMP SIMD
            do ix = 1, nx
               y_out(ix,iy) = x_in(ix,iy) &
                  + s_a1(ix,iy)*x_in(ix,iy-1)   + s_a2(ix,iy)*x_in(ix-1,iy) &
                  + s_a3(ix,iy)*x_in(ix+1,iy)   + s_a4(ix,iy)*x_in(ix,iy+1) &
                  + s_a5(ix,iy)*x_in(ix-1,iy-1) + s_a6(ix,iy)*x_in(ix+1,iy-1) &
                  + s_a7(ix,iy)*x_in(ix-1,iy+1) + s_a8(ix,iy)*x_in(ix+1,iy+1)
            end do
         end do
         !$OMP END DO
      end if
   end if
end subroutine setup2d_spmv

subroutine ensure_setup2d_rb_workspace(nh, ny)
   integer, intent(in) :: nh, ny
   if (.not.allocated(rb_rx)) then
      allocate(rb_rx(nh, ny), rb_rr(nh, ny), rb_rz(nh, ny), rb_rv(nh, ny), rb_rw(nh, ny), &
         rb_rd(nh, ny), rb_rdinv(nh, ny), rb_rmsinv(nh, ny), &
         rb_rp(0:nh+1, 0:ny+1), rb_bt(0:nh+1, 0:ny+1), &
         rb_ra1(nh, ny), rb_ra2(nh, ny), rb_ra3(nh, ny), rb_ra4(nh, ny), &
         rb_ba1(nh, ny), rb_ba2(nh, ny), rb_ba3(nh, ny), rb_ba4(nh, ny))
   else if (size(rb_rx, 1) .ne. nh .or. size(rb_rx, 2) .ne. ny) then
      deallocate(rb_rx, rb_rr, rb_rz, rb_rv, rb_rw, rb_rd, rb_rdinv, rb_rmsinv, &
         rb_rp, rb_bt, rb_ra1, rb_ra2, rb_ra3, rb_ra4, rb_ba1, rb_ba2, rb_ba3, rb_ba4)
      allocate(rb_rx(nh, ny), rb_rr(nh, ny), rb_rz(nh, ny), rb_rv(nh, ny), rb_rw(nh, ny), &
         rb_rd(nh, ny), rb_rdinv(nh, ny), rb_rmsinv(nh, ny), &
         rb_rp(0:nh+1, 0:ny+1), rb_bt(0:nh+1, 0:ny+1), &
         rb_ra1(nh, ny), rb_ra2(nh, ny), rb_ra3(nh, ny), rb_ra4(nh, ny), &
         rb_ba1(nh, ny), rb_ba2(nh, ny), rb_ba3(nh, ny), rb_ba4(nh, ny))
   end if
   rb_rp(0,:) = 0.0_real64; rb_rp(nh+1,:) = 0.0_real64; rb_rp(:,0) = 0.0_real64; rb_rp(:,ny+1) = 0.0_real64
   rb_bt(0,:) = 0.0_real64; rb_bt(nh+1,:) = 0.0_real64; rb_bt(:,0) = 0.0_real64; rb_bt(:,ny+1) = 0.0_real64
end subroutine ensure_setup2d_rb_workspace

subroutine setup2d_schur_pcg_serial(nx, ny, maxit_kry, reps_d, reps_kry, iamout)
!  Serial unit-stride diagonally-preconditioned Conjugate Gradient on the
!  compact Red-only Schur complement S x_R = f_R for symmetric 5-point
!  systems (LSETUP = 1). Runs on master with zero OpenMP barriers and keeps
!  all Red/Black arrays contiguous (stride-1) in cache.
   use swan_io_units, only: PRINTF
   integer, intent(in) :: nx, ny, maxit_kry, iamout
   real(real64), intent(in) :: reps_d, reps_kry
   integer :: nh, nr_odd, nr_even, nb_odd, nb_even
   integer :: it, ix, iy, j, ix0, ixinf_g, iyinf_g
   real(real64) :: diag_s, rz, rz_new, pv, alpha, beta, rmax_g, res_s, rv, tv, zv

   nh = (nx + 1) / 2
   nr_odd = nx / 2
   nr_even = nh
   nb_odd = nh
   nb_even = nx / 2
   call ensure_setup2d_rb_workspace(nh, ny)

!  Pack Red/Black coefficients using the exact same parity as upstream
!  Schur-PCG (odd iy: Black = 2*j-1, Red = 2*j; even iy: Red = 2*j-1,
!  Black = 2*j) and compute initial Black elimination t_B, Red residual r_R,
!  diagonal preconditioner rb_rmsinv, and search direction p_R.
   do iy = 1, ny
      if (mod(iy, 2) .eq. 1) then
         do j = 1, nb_odd
            ix = 2 * j - 1
            rb_ba1(j,iy) = s_a1(ix,iy); rb_ba2(j,iy) = s_a2(ix,iy)
            rb_ba3(j,iy) = s_a3(ix,iy); rb_ba4(j,iy) = s_a4(ix,iy)
            rb_bt(j,iy) = s_b(ix,iy) &
               - s_a1(ix,iy)*s_x(ix,iy-1) - s_a2(ix,iy)*s_x(ix-1,iy) &
               - s_a3(ix,iy)*s_x(ix+1,iy) - s_a4(ix,iy)*s_x(ix,iy+1)
         end do
      else
         do j = 1, nb_even
            ix = 2 * j
            rb_ba1(j,iy) = s_a1(ix,iy); rb_ba2(j,iy) = s_a2(ix,iy)
            rb_ba3(j,iy) = s_a3(ix,iy); rb_ba4(j,iy) = s_a4(ix,iy)
            rb_bt(j,iy) = s_b(ix,iy) &
               - s_a1(ix,iy)*s_x(ix,iy-1) - s_a2(ix,iy)*s_x(ix-1,iy) &
               - s_a3(ix,iy)*s_x(ix+1,iy) - s_a4(ix,iy)*s_x(ix,iy+1)
         end do
         if (nb_even .lt. nh) then
            rb_ba1(nh,iy) = 0.0_real64; rb_ba2(nh,iy) = 0.0_real64
            rb_ba3(nh,iy) = 0.0_real64; rb_ba4(nh,iy) = 0.0_real64
            rb_bt(nh,iy)  = 0.0_real64
         end if
      end if
   end do

   rz = 0.0_real64
   rmax_g = 0.0_real64
   ixinf_g = 0
   iyinf_g = 0
   do iy = 1, ny
      if (mod(iy, 2) .eq. 1) then
         do j = 1, nr_odd
            ix = 2 * j
            rb_ra1(j,iy) = s_a1(ix,iy); rb_ra2(j,iy) = s_a2(ix,iy)
            rb_ra3(j,iy) = s_a3(ix,iy); rb_ra4(j,iy) = s_a4(ix,iy)
            rb_rx(j,iy)  = s_x(ix,iy)
            rb_rd(j,iy)  = s_d(ix,iy)
            if (s_d(ix,iy) .gt. 0.0_real64) then
               rb_rdinv(j,iy) = 1.0_real64 / s_d(ix,iy)
               diag_s = s_d(ix,iy) * (1.0_real64 &
                  - s_a1(ix,iy)*s_a4(ix,iy-1) - s_a2(ix,iy)*s_a3(ix-1,iy) &
                  - s_a3(ix,iy)*s_a2(ix+1,iy) - s_a4(ix,iy)*s_a1(ix,iy+1))
               if (diag_s .gt. 1.0e-30_real64) then
                  rb_rmsinv(j,iy) = 1.0_real64 / diag_s
               else
                  rb_rmsinv(j,iy) = 0.0_real64
               end if
               res_s = s_b(ix,iy) - (s_x(ix,iy) &
                  + s_a1(ix,iy)*rb_bt(j,iy-1) + s_a2(ix,iy)*rb_bt(j,iy) &
                  + s_a3(ix,iy)*rb_bt(j+1,iy) + s_a4(ix,iy)*rb_bt(j,iy+1))
               rv = s_d(ix,iy) * res_s
               rb_rr(j,iy) = rv
               zv = rb_rmsinv(j,iy) * rv
               rb_rp(j,iy) = zv
               rz = rz + rv * zv
               if (abs(res_s) .gt. rmax_g) then
                  rmax_g = abs(res_s); ixinf_g = ix; iyinf_g = iy
               end if
            else
               rb_rdinv(j,iy) = 0.0_real64; rb_rmsinv(j,iy) = 0.0_real64
               rb_rr(j,iy) = 0.0_real64; rb_rp(j,iy) = 0.0_real64
            end if
         end do
         if (nr_odd .lt. nh) then
            rb_ra1(nh,iy) = 0.0_real64; rb_ra2(nh,iy) = 0.0_real64
            rb_ra3(nh,iy) = 0.0_real64; rb_ra4(nh,iy) = 0.0_real64
            rb_rx(nh,iy)  = 0.0_real64; rb_rd(nh,iy)  = 0.0_real64
            rb_rdinv(nh,iy) = 0.0_real64; rb_rmsinv(nh,iy) = 0.0_real64
            rb_rr(nh,iy)  = 0.0_real64; rb_rp(nh,iy)  = 0.0_real64
         end if
      else
         do j = 1, nr_even
            ix = 2 * j - 1
            rb_ra1(j,iy) = s_a1(ix,iy); rb_ra2(j,iy) = s_a2(ix,iy)
            rb_ra3(j,iy) = s_a3(ix,iy); rb_ra4(j,iy) = s_a4(ix,iy)
            rb_rx(j,iy)  = s_x(ix,iy)
            rb_rd(j,iy)  = s_d(ix,iy)
            if (s_d(ix,iy) .gt. 0.0_real64) then
               rb_rdinv(j,iy) = 1.0_real64 / s_d(ix,iy)
               diag_s = s_d(ix,iy) * (1.0_real64 &
                  - s_a1(ix,iy)*s_a4(ix,iy-1) - s_a2(ix,iy)*s_a3(ix-1,iy) &
                  - s_a3(ix,iy)*s_a2(ix+1,iy) - s_a4(ix,iy)*s_a1(ix,iy+1))
               if (diag_s .gt. 1.0e-30_real64) then
                  rb_rmsinv(j,iy) = 1.0_real64 / diag_s
               else
                  rb_rmsinv(j,iy) = 0.0_real64
               end if
               res_s = s_b(ix,iy) - (s_x(ix,iy) &
                  + s_a1(ix,iy)*rb_bt(j,iy-1) + s_a2(ix,iy)*rb_bt(j-1,iy) &
                  + s_a3(ix,iy)*rb_bt(j,iy)   + s_a4(ix,iy)*rb_bt(j,iy+1))
               rv = s_d(ix,iy) * res_s
               rb_rr(j,iy) = rv
               zv = rb_rmsinv(j,iy) * rv
               rb_rp(j,iy) = zv
               rz = rz + rv * zv
               if (abs(res_s) .gt. rmax_g) then
                  rmax_g = abs(res_s); ixinf_g = ix; iyinf_g = iy
               end if
            else
               rb_rdinv(j,iy) = 0.0_real64; rb_rmsinv(j,iy) = 0.0_real64
               rb_rr(j,iy) = 0.0_real64; rb_rp(j,iy) = 0.0_real64
            end if
         end do
      end if
   end do

   if (rmax_g .le. reps_kry) then
      do iy = 1, ny
         if (mod(iy, 2) .eq. 1) then
            do j = 1, nb_odd
               s_x(2 * j - 1, iy) = rb_bt(j, iy)
            end do
         else
            do j = 1, nb_even
               s_x(2 * j, iy) = rb_bt(j, iy)
            end do
         end if
      end do
      solver_resm_s = rmax_g
      solver_ixinf_s = ixinf_g
      solver_iyinf_s = iyinf_g
      solver_it_s = 1
      solver_done_s = .true.
      return
   end if

   pcg_serial_loop: do it = 1, maxit_kry
      if (.not.(rz .gt. 1.0e-60_real64) .or. .not.(rz .lt. huge(1.0_real64))) then
         solver_fallback_s = .true.
         exit pcg_serial_loop
      end if

!     1) t_B = D_B^{-1} A_BR p_R (contiguous unit-stride Black rows)
      do iy = 1, ny
         if (mod(iy, 2) .eq. 1) then
            !$OMP SIMD
            do j = 1, nb_odd
               rb_bt(j,iy) = rb_ba1(j,iy)*rb_rp(j,iy-1) + rb_ba2(j,iy)*rb_rp(j-1,iy) &
                  + rb_ba3(j,iy)*rb_rp(j,iy) + rb_ba4(j,iy)*rb_rp(j,iy+1)
            end do
         else
            !$OMP SIMD
            do j = 1, nb_even
               rb_bt(j,iy) = rb_ba1(j,iy)*rb_rp(j,iy-1) + rb_ba2(j,iy)*rb_rp(j,iy) &
                  + rb_ba3(j,iy)*rb_rp(j+1,iy) + rb_ba4(j,iy)*rb_rp(j,iy+1)
            end do
         end if
      end do

!     2) v_R = S p_R and pv = dot(p_R, v_R) (contiguous unit-stride Red rows)
      pv = 0.0_real64
      do iy = 1, ny
         if (mod(iy, 2) .eq. 1) then
            !$OMP SIMD PRIVATE(tv) REDUCTION(+:pv)
            do j = 1, nr_odd
               tv = rb_rd(j,iy) * (rb_rp(j,iy) &
                  - (rb_ra1(j,iy)*rb_bt(j,iy-1) + rb_ra2(j,iy)*rb_bt(j,iy) &
                  + rb_ra3(j,iy)*rb_bt(j+1,iy) + rb_ra4(j,iy)*rb_bt(j,iy+1)))
               rb_rv(j,iy) = tv
               pv = pv + rb_rp(j,iy) * tv
            end do
         else
            !$OMP SIMD PRIVATE(tv) REDUCTION(+:pv)
            do j = 1, nr_even
               tv = rb_rd(j,iy) * (rb_rp(j,iy) &
                  - (rb_ra1(j,iy)*rb_bt(j,iy-1) + rb_ra2(j,iy)*rb_bt(j-1,iy) &
                  + rb_ra3(j,iy)*rb_bt(j,iy) + rb_ra4(j,iy)*rb_bt(j,iy+1)))
               rb_rv(j,iy) = tv
               pv = pv + rb_rp(j,iy) * tv
            end do
         end if
      end do

      if (.not.(pv .gt. 1.0e-60_real64) .or. .not.(pv .lt. huge(1.0_real64))) then
         solver_fallback_s = .true.
         exit pcg_serial_loop
      end if
      alpha = rz / pv

!     3) x_R += alpha*p_R, r_R -= alpha*v_R, z_R = M^{-1} r_R, rz_new, rmax
      rz_new = 0.0_real64
      rmax_g = 0.0_real64
      do iy = 1, ny
         !$OMP SIMD PRIVATE(rv, zv, res_s) REDUCTION(+:rz_new) REDUCTION(MAX:rmax_g)
         do j = 1, nh
            rb_rx(j,iy) = rb_rx(j,iy) + alpha * rb_rp(j,iy)
            rv = rb_rr(j,iy) - alpha * rb_rv(j,iy)
            rb_rr(j,iy) = rv
            zv = rb_rmsinv(j,iy) * rv
            rb_rz(j,iy) = zv
            rz_new = rz_new + rv * zv
            res_s = abs(rv) * rb_rdinv(j,iy)
            rmax_g = max(rmax_g, res_s)
         end do
      end do

      if (iamout .eq. 2) then
         call find_rb_rmax_loc(nx, ny, nh, ixinf_g, iyinf_g)
         write (PRINTF,'(A,I3,A,E12.6,A,I3,A,I3,A)') &
            ' ++ SETUP2D: iter = ',it,'    res = ',real(rmax_g), &
            ' in (IX,IY) = (',ixinf_g,',',iyinf_g,')'
      end if

      if (rmax_g .le. reps_kry) then
         if (iamout .ne. 2) call find_rb_rmax_loc(nx, ny, nh, ixinf_g, iyinf_g)
         solver_resm_s = rmax_g
         solver_ixinf_s = ixinf_g
         solver_iyinf_s = iyinf_g
         solver_it_s = it
         solver_done_s = .true.
         exit pcg_serial_loop
      else if (.not.(rmax_g .le. 1.0e8_real64)) then
         solver_resm_s = rmax_g
         solver_it_s = it
         solver_fallback_s = .true.
         exit pcg_serial_loop
      end if

      beta = rz_new / rz
      rz = rz_new

!     4) p_R = z_R + beta * p_R (contiguous unit-stride)
      do iy = 1, ny
         !$OMP SIMD
         do j = 1, nh
            rb_rp(j,iy) = rb_rz(j,iy) + beta * rb_rp(j,iy)
         end do
      end do
   end do pcg_serial_loop

   if (.not.solver_done_s .and. .not.solver_fallback_s) then
      call find_rb_rmax_loc(nx, ny, nh, ixinf_g, iyinf_g)
      solver_resm_s = rmax_g
      solver_ixinf_s = ixinf_g
      solver_iyinf_s = iyinf_g
      solver_it_s = maxit_kry
      if (rmax_g .le. reps_d) solver_done_s = .true.
   end if

!  Unpack Red x_R back into s_x and recover exact Black solution x_B
   if (solver_done_s .or. solver_resm_s .le. 1.0e8_real64) then
      do iy = 1, ny
         if (mod(iy, 2) .eq. 1) then
            do j = 1, nr_odd
               s_x(2 * j, iy) = rb_rx(j, iy)
            end do
         else
            do j = 1, nr_even
               s_x(2 * j - 1, iy) = rb_rx(j, iy)
            end do
         end if
      end do
      do iy = 1, ny
         ix0 = 1 + mod(iy + 1, 2)
         !$OMP SIMD
         do ix = ix0, nx, 2
            s_x(ix,iy) = s_b(ix,iy) &
               - s_a1(ix,iy)*s_x(ix,iy-1) - s_a2(ix,iy)*s_x(ix-1,iy) &
               - s_a3(ix,iy)*s_x(ix+1,iy) - s_a4(ix,iy)*s_x(ix,iy+1)
         end do
      end do
   end if
end subroutine setup2d_schur_pcg_serial

subroutine find_rb_rmax_loc(nx, ny, nh, ix_out, iy_out)
   integer, intent(in) :: nx, ny, nh
   integer, intent(out) :: ix_out, iy_out
   integer :: iy, j, n_row
   real(real64) :: rmax_v, rv
   rmax_v = -1.0_real64
   ix_out = 0
   iy_out = 0
   do iy = 1, ny
      if (mod(iy, 2) .eq. 1) then
         n_row = nx / 2
         do j = 1, n_row
            rv = abs(rb_rr(j,iy)) * rb_rdinv(j,iy)
            if (rv .gt. rmax_v) then
               rmax_v = rv; ix_out = 2 * j; iy_out = iy
            end if
         end do
      else
         n_row = nh
         do j = 1, n_row
            rv = abs(rb_rr(j,iy)) * rb_rdinv(j,iy)
            if (rv .gt. rmax_v) then
               rmax_v = rv; ix_out = 2 * j - 1; iy_out = iy
            end if
         end do
      end if
   end do
end subroutine find_rb_rmax_loc

subroutine setup2d_schur_pcg_parallel(nx, ny, maxit_kry, reps_d, reps_kry, iamout)
!  OpenMP-parallel, thread-deterministic diagonally-preconditioned Conjugate
!  Gradient on the compact unit-stride Red-only Schur complement S x_R = f_R
!  for large symmetric 5-point systems (LSETUP = 1). Uses Chronopoulos-Gear
!  recurrence (3 barriers/iter) with periodic exact v_R = S p_R refresh every
!  40 iterations (and automatic safe fallback to standard PCG step on loss of
!  positivity).
   use swan_io_units, only: PRINTF
   integer, intent(in) :: nx, ny, maxit_kry, iamout
   real(real64), intent(in) :: reps_d, reps_kry
   integer :: nh, nr_odd, nr_even, nb_odd, nb_even
   integer :: it, ix, iy, j, ix0, ixinf_g, iyinf_g
   real(real64) :: diag_s, rz_row, zw_row, rz, rz_old, rz_new, delta, denom
   real(real64) :: alpha, alpha_old, beta, rmax_row, rmax_g, res_s, rv, tv, zv, pv_v
   logical :: cg_primed

   nh = (nx + 1) / 2
   nr_odd = nx / 2
   nr_even = nh
   nb_odd = nh
   nb_even = nx / 2

   !$OMP MASTER
   call ensure_setup2d_rb_workspace(nh, ny)
   !$OMP END MASTER
   !$OMP BARRIER

!  Pack Black coefficients and initial t_B = s_b_B - A_BR x_R
   !$OMP DO SCHEDULE(STATIC)
   do iy = 1, ny
      if (mod(iy, 2) .eq. 1) then
         do j = 1, nb_odd
            ix = 2 * j - 1
            rb_ba1(j,iy) = s_a1(ix,iy); rb_ba2(j,iy) = s_a2(ix,iy)
            rb_ba3(j,iy) = s_a3(ix,iy); rb_ba4(j,iy) = s_a4(ix,iy)
            rb_bt(j,iy) = s_b(ix,iy) &
               - s_a1(ix,iy)*s_x(ix,iy-1) - s_a2(ix,iy)*s_x(ix-1,iy) &
               - s_a3(ix,iy)*s_x(ix+1,iy) - s_a4(ix,iy)*s_x(ix,iy+1)
         end do
      else
         do j = 1, nb_even
            ix = 2 * j
            rb_ba1(j,iy) = s_a1(ix,iy); rb_ba2(j,iy) = s_a2(ix,iy)
            rb_ba3(j,iy) = s_a3(ix,iy); rb_ba4(j,iy) = s_a4(ix,iy)
            rb_bt(j,iy) = s_b(ix,iy) &
               - s_a1(ix,iy)*s_x(ix,iy-1) - s_a2(ix,iy)*s_x(ix-1,iy) &
               - s_a3(ix,iy)*s_x(ix+1,iy) - s_a4(ix,iy)*s_x(ix,iy+1)
         end do
         if (nb_even .lt. nh) then
            rb_ba1(nh,iy) = 0.0_real64; rb_ba2(nh,iy) = 0.0_real64
            rb_ba3(nh,iy) = 0.0_real64; rb_ba4(nh,iy) = 0.0_real64
            rb_bt(nh,iy)  = 0.0_real64
         end if
      end if
   end do
   !$OMP END DO

!  Pack Red coefficients, initial r_R, z_R (stored in rb_rp for Barrier 1),
!  diagonal preconditioner rb_rmsinv, rb_rdinv, and rz = dot(r_R, z_R).
   !$OMP DO SCHEDULE(STATIC)
   do iy = 1, ny
      rz_row = 0.0_real64
      rmax_row = 0.0_real64
      if (mod(iy, 2) .eq. 1) then
         do j = 1, nr_odd
            ix = 2 * j
            rb_ra1(j,iy) = s_a1(ix,iy); rb_ra2(j,iy) = s_a2(ix,iy)
            rb_ra3(j,iy) = s_a3(ix,iy); rb_ra4(j,iy) = s_a4(ix,iy)
            rb_rx(j,iy)  = s_x(ix,iy)
            rb_rd(j,iy)  = s_d(ix,iy)
            rb_rz(j,iy)  = 0.0_real64
            rb_rv(j,iy)  = 0.0_real64
            if (s_d(ix,iy) .gt. 0.0_real64) then
               rb_rdinv(j,iy) = 1.0_real64 / s_d(ix,iy)
               diag_s = s_d(ix,iy) * (1.0_real64 &
                  - s_a1(ix,iy)*s_a4(ix,iy-1) - s_a2(ix,iy)*s_a3(ix-1,iy) &
                  - s_a3(ix,iy)*s_a2(ix+1,iy) - s_a4(ix,iy)*s_a1(ix,iy+1))
               if (diag_s .gt. 1.0e-30_real64) then
                  rb_rmsinv(j,iy) = 1.0_real64 / diag_s
               else
                  rb_rmsinv(j,iy) = 0.0_real64
               end if
               res_s = s_b(ix,iy) - (s_x(ix,iy) &
                  + s_a1(ix,iy)*rb_bt(j,iy-1) + s_a2(ix,iy)*rb_bt(j,iy) &
                  + s_a3(ix,iy)*rb_bt(j+1,iy) + s_a4(ix,iy)*rb_bt(j,iy+1))
               rv = s_d(ix,iy) * res_s
               rb_rr(j,iy) = rv
               zv = rb_rmsinv(j,iy) * rv
               rb_rp(j,iy) = zv
               rz_row = rz_row + rv * zv
               rmax_row = max(rmax_row, abs(res_s))
            else
               rb_rdinv(j,iy) = 0.0_real64; rb_rmsinv(j,iy) = 0.0_real64
               rb_rr(j,iy) = 0.0_real64; rb_rp(j,iy) = 0.0_real64
            end if
         end do
         if (nr_odd .lt. nh) then
            rb_ra1(nh,iy) = 0.0_real64; rb_ra2(nh,iy) = 0.0_real64
            rb_ra3(nh,iy) = 0.0_real64; rb_ra4(nh,iy) = 0.0_real64
            rb_rx(nh,iy)  = 0.0_real64; rb_rd(nh,iy)  = 0.0_real64
            rb_rdinv(nh,iy) = 0.0_real64; rb_rmsinv(nh,iy) = 0.0_real64
            rb_rr(nh,iy)  = 0.0_real64; rb_rp(nh,iy)  = 0.0_real64
            rb_rz(nh,iy)  = 0.0_real64; rb_rv(nh,iy)  = 0.0_real64
         end if
      else
         do j = 1, nr_even
            ix = 2 * j - 1
            rb_ra1(j,iy) = s_a1(ix,iy); rb_ra2(j,iy) = s_a2(ix,iy)
            rb_ra3(j,iy) = s_a3(ix,iy); rb_ra4(j,iy) = s_a4(ix,iy)
            rb_rx(j,iy)  = s_x(ix,iy)
            rb_rd(j,iy)  = s_d(ix,iy)
            rb_rz(j,iy)  = 0.0_real64
            rb_rv(j,iy)  = 0.0_real64
            if (s_d(ix,iy) .gt. 0.0_real64) then
               rb_rdinv(j,iy) = 1.0_real64 / s_d(ix,iy)
               diag_s = s_d(ix,iy) * (1.0_real64 &
                  - s_a1(ix,iy)*s_a4(ix,iy-1) - s_a2(ix,iy)*s_a3(ix-1,iy) &
                  - s_a3(ix,iy)*s_a2(ix+1,iy) - s_a4(ix,iy)*s_a1(ix,iy+1))
               if (diag_s .gt. 1.0e-30_real64) then
                  rb_rmsinv(j,iy) = 1.0_real64 / diag_s
               else
                  rb_rmsinv(j,iy) = 0.0_real64
               end if
               res_s = s_b(ix,iy) - (s_x(ix,iy) &
                  + s_a1(ix,iy)*rb_bt(j,iy-1) + s_a2(ix,iy)*rb_bt(j-1,iy) &
                  + s_a3(ix,iy)*rb_bt(j,iy)   + s_a4(ix,iy)*rb_bt(j,iy+1))
               rv = s_d(ix,iy) * res_s
               rb_rr(j,iy) = rv
               zv = rb_rmsinv(j,iy) * rv
               rb_rp(j,iy) = zv
               rz_row = rz_row + rv * zv
               rmax_row = max(rmax_row, abs(res_s))
            else
               rb_rdinv(j,iy) = 0.0_real64; rb_rmsinv(j,iy) = 0.0_real64
               rb_rr(j,iy) = 0.0_real64; rb_rp(j,iy) = 0.0_real64
            end if
         end do
      end if
      row_dot_b(iy) = rz_row
      row_rmax(iy) = rmax_row
   end do
   !$OMP END DO

   rz = 0.0_real64
   rmax_g = 0.0_real64
   do iy = 1, ny
      rz = rz + row_dot_b(iy)
      if (row_rmax(iy) .gt. rmax_g) rmax_g = row_rmax(iy)
   end do

   if (rmax_g .le. reps_kry) then
      !$OMP DO SCHEDULE(STATIC)
      do iy = 1, ny
         if (mod(iy, 2) .eq. 1) then
            do j = 1, nb_odd
               s_x(2 * j - 1, iy) = rb_bt(j, iy)
            end do
         else
            do j = 1, nb_even
               s_x(2 * j, iy) = rb_bt(j, iy)
            end do
         end if
      end do
      !$OMP END DO
      !$OMP MASTER
      call find_rb_rmax_loc(nx, ny, nh, ixinf_g, iyinf_g)
      solver_resm_s = rmax_g
      solver_ixinf_s = ixinf_g
      solver_iyinf_s = iyinf_g
      solver_it_s = 1
      solver_done_s = .true.
      !$OMP END MASTER
      !$OMP BARRIER
      return
   end if

!  In Chronopoulos-Gear PCG, rb_rp holds current z_R for the Schur SpMV,
!  rb_rz holds the search direction p_R, and rb_rv holds v_R = S p_R.
   cg_primed = .false.
   rz_old = 1.0_real64
   alpha_old = 1.0_real64

   pcg_loop: do it = 1, maxit_kry
      if (.not.(rz .gt. 1.0e-60_real64) .or. .not.(rz .lt. huge(1.0_real64))) then
         !$OMP MASTER
         solver_fallback_s = .true.
         !$OMP END MASTER
         !$OMP BARRIER
         exit pcg_loop
      end if

!     Barrier 1: t_B = D_B^{-1} A_BR z_R (rb_rp holds z_R)
      !$OMP DO SCHEDULE(STATIC)
      do iy = 1, ny
         if (mod(iy, 2) .eq. 1) then
            !$OMP SIMD
            do j = 1, nb_odd
               rb_bt(j,iy) = rb_ba1(j,iy)*rb_rp(j,iy-1) + rb_ba2(j,iy)*rb_rp(j-1,iy) &
                  + rb_ba3(j,iy)*rb_rp(j,iy) + rb_ba4(j,iy)*rb_rp(j,iy+1)
            end do
         else
            !$OMP SIMD
            do j = 1, nb_even
               rb_bt(j,iy) = rb_ba1(j,iy)*rb_rp(j,iy-1) + rb_ba2(j,iy)*rb_rp(j,iy) &
                  + rb_ba3(j,iy)*rb_rp(j+1,iy) + rb_ba4(j,iy)*rb_rp(j,iy+1)
            end do
         end if
      end do
      !$OMP END DO

!     Barrier 2: w_R = S z_R and delta = dot(z_R, w_R)
      !$OMP DO SCHEDULE(STATIC)
      do iy = 1, ny
         zw_row = 0.0_real64
         if (mod(iy, 2) .eq. 1) then
            !$OMP SIMD PRIVATE(tv) REDUCTION(+:zw_row)
            do j = 1, nr_odd
               tv = rb_rd(j,iy) * (rb_rp(j,iy) &
                  - (rb_ra1(j,iy)*rb_bt(j,iy-1) + rb_ra2(j,iy)*rb_bt(j,iy) &
                  + rb_ra3(j,iy)*rb_bt(j+1,iy) + rb_ra4(j,iy)*rb_bt(j,iy+1)))
               rb_rw(j,iy) = tv
               zw_row = zw_row + rb_rp(j,iy) * tv
            end do
            if (nr_odd .lt. nh) rb_rw(nh,iy) = 0.0_real64
         else
            !$OMP SIMD PRIVATE(tv) REDUCTION(+:zw_row)
            do j = 1, nr_even
               tv = rb_rd(j,iy) * (rb_rp(j,iy) &
                  - (rb_ra1(j,iy)*rb_bt(j,iy-1) + rb_ra2(j,iy)*rb_bt(j-1,iy) &
                  + rb_ra3(j,iy)*rb_bt(j,iy) + rb_ra4(j,iy)*rb_bt(j,iy+1)))
               rb_rw(j,iy) = tv
               zw_row = zw_row + rb_rp(j,iy) * tv
            end do
         end if
         row_dot_a(iy) = zw_row
      end do
      !$OMP END DO

      delta = 0.0_real64
      do iy = 1, ny
         delta = delta + row_dot_a(iy)
      end do
      if (.not.(delta .gt. 1.0e-60_real64) .or. .not.(delta .lt. huge(1.0_real64))) then
         !$OMP MASTER
         solver_fallback_s = .true.
         !$OMP END MASTER
         !$OMP BARRIER
         exit pcg_loop
      end if

      if (.not.cg_primed .or. mod(it - 1, 40) .eq. 0) then
         beta = 0.0_real64
         denom = delta
      else
         beta = rz / rz_old
         denom = delta - (beta / alpha_old) * rz
         if (denom .le. 1.0e-6_real64 * delta) then
            beta = 0.0_real64
            denom = delta
         end if
      end if
      alpha = rz / denom
      cg_primed = .true.

!     Barrier 3: fused update of p_R (rb_rz), v_R (rb_rv), x_R, r_R, z_R (rb_rp),
!     rz_new = dot(r_R, z_R), and scaled residual inf-norm (branchless via rb_rdinv).
      !$OMP DO SCHEDULE(STATIC)
      do iy = 1, ny
         rz_row = 0.0_real64
         rmax_row = 0.0_real64
         !$OMP SIMD PRIVATE(pv_v, tv, rv, zv, res_s) REDUCTION(+:rz_row) REDUCTION(MAX:rmax_row)
         do j = 1, nh
            pv_v = rb_rp(j,iy) + beta * rb_rz(j,iy)
            tv   = rb_rw(j,iy) + beta * rb_rv(j,iy)
            rb_rz(j,iy) = pv_v
            rb_rv(j,iy) = tv
            rb_rx(j,iy) = rb_rx(j,iy) + alpha * pv_v
            rv = rb_rr(j,iy) - alpha * tv
            rb_rr(j,iy) = rv
            zv = rb_rmsinv(j,iy) * rv
            rb_rp(j,iy) = zv
            rz_row = rz_row + rv * zv
            res_s = abs(rv) * rb_rdinv(j,iy)
            rmax_row = max(rmax_row, res_s)
         end do
         row_dot_b(iy) = rz_row
         row_rmax(iy) = rmax_row
      end do
      !$OMP END DO

      rz_new = 0.0_real64
      rmax_g = 0.0_real64
      do iy = 1, ny
         rz_new = rz_new + row_dot_b(iy)
         if (row_rmax(iy) .gt. rmax_g) rmax_g = row_rmax(iy)
      end do

      if (iamout .eq. 2) then
         !$OMP MASTER
         call find_rb_rmax_loc(nx, ny, nh, ixinf_g, iyinf_g)
         write (PRINTF,'(A,I3,A,E12.6,A,I3,A,I3,A)') &
            ' ++ SETUP2D: iter = ',it,'    res = ',real(rmax_g), &
            ' in (IX,IY) = (',ixinf_g,',',iyinf_g,')'
         !$OMP END MASTER
      end if

      if (rmax_g .le. reps_kry) then
         !$OMP MASTER
         call find_rb_rmax_loc(nx, ny, nh, ixinf_g, iyinf_g)
         solver_resm_s = rmax_g
         solver_ixinf_s = ixinf_g
         solver_iyinf_s = iyinf_g
         solver_it_s = it
         solver_done_s = .true.
         !$OMP END MASTER
         !$OMP BARRIER
         exit pcg_loop
      else if (.not.(rmax_g .le. 1.0e8_real64)) then
         !$OMP MASTER
         solver_resm_s = rmax_g
         solver_it_s = it
         solver_fallback_s = .true.
         !$OMP END MASTER
         !$OMP BARRIER
         exit pcg_loop
      end if

      rz_old = rz
      alpha_old = alpha
      rz = rz_new
   end do pcg_loop

   !$OMP MASTER
   if (.not.solver_done_s .and. .not.solver_fallback_s) then
      call find_rb_rmax_loc(nx, ny, nh, ixinf_g, iyinf_g)
      solver_resm_s = rmax_g
      solver_ixinf_s = ixinf_g
      solver_iyinf_s = iyinf_g
      solver_it_s = maxit_kry
      if (rmax_g .le. reps_d) solver_done_s = .true.
   end if
   !$OMP END MASTER
   !$OMP BARRIER

!  Unpack Red x_R back into s_x and recover exact Black solution x_B
   if (solver_done_s .or. solver_resm_s .le. 1.0e8_real64) then
      !$OMP DO SCHEDULE(STATIC)
      do iy = 1, ny
         if (mod(iy, 2) .eq. 1) then
            do j = 1, nr_odd
               s_x(2 * j, iy) = rb_rx(j, iy)
            end do
         else
            do j = 1, nr_even
               s_x(2 * j - 1, iy) = rb_rx(j, iy)
            end do
         end if
      end do
      !$OMP END DO
      !$OMP DO SCHEDULE(STATIC)
      do iy = 1, ny
         ix0 = 1 + mod(iy + 1, 2)
         !$OMP SIMD
         do ix = ix0, nx, 2
            s_x(ix,iy) = s_b(ix,iy) &
               - s_a1(ix,iy)*s_x(ix,iy-1) - s_a2(ix,iy)*s_x(ix-1,iy) &
               - s_a3(ix,iy)*s_x(ix+1,iy) - s_a4(ix,iy)*s_x(ix,iy+1)
         end do
      end do
      !$OMP END DO
   end if
end subroutine setup2d_schur_pcg_parallel

subroutine setup2d_ssor_precond(nx, ny, five_pt, r_in, z_out, pre_copied)
!  Apply one symmetric Gauss-Seidel (SSOR with omega = 1) preconditioner step
!  z_out = M^{-1} r_in starting from z_out = 0: Red-Black (2 colors) for
!  5-point orthogonal grids and 4-color ordering for 9-point curvilinear grids.
!  When pre_copied is true and five_pt is true, Red points of z_out already
!  hold r_in (fused into the preceding vector update loop), saving 1 barrier.
   integer, intent(in) :: nx, ny
   logical, intent(in) :: five_pt
   logical, intent(in), optional :: pre_copied
!  r_in takes its shape from the caller. One caller passes the inner part of
!  an array with a halo, s_p(1:nx,1:ny). With the shape (nx,ny) written
!  here, the compiler copied that part to a new array at every call, on
!  every thread that takes part in the loops below.
   real(real64), intent(in) :: r_in(:, :)
   real(real64), intent(inout) :: z_out(0:nx+1, 0:ny+1)
   integer :: ix, iy, ix0, iy0, ic, ix_c, iy_c
   logical :: skip_copy

   skip_copy = .false.
   if (present(pre_copied)) skip_copy = pre_copied

   if (five_pt) then
      if (.not. skip_copy) then
         !$OMP DO SCHEDULE(STATIC)
         do iy = 1, ny
            ix0 = 1 + mod(iy, 2)
            !$OMP SIMD
            do ix = ix0, nx, 2
               z_out(ix,iy) = r_in(ix,iy)
            end do
         end do
         !$OMP END DO
      end if

      !$OMP DO SCHEDULE(STATIC)
      do iy = 1, ny
         ix0 = 1 + mod(iy + 1, 2)
         !$OMP SIMD
         do ix = ix0, nx, 2
            z_out(ix,iy) = r_in(ix,iy) &
               - s_a1(ix,iy)*z_out(ix,iy-1) - s_a2(ix,iy)*z_out(ix-1,iy) &
               - s_a3(ix,iy)*z_out(ix+1,iy) - s_a4(ix,iy)*z_out(ix,iy+1)
         end do
      end do
      !$OMP END DO

      !$OMP DO SCHEDULE(STATIC)
      do iy = 1, ny
         ix0 = 1 + mod(iy, 2)
         !$OMP SIMD
         do ix = ix0, nx, 2
            z_out(ix,iy) = z_out(ix,iy) &
               - s_a1(ix,iy)*z_out(ix,iy-1) - s_a2(ix,iy)*z_out(ix-1,iy) &
               - s_a3(ix,iy)*z_out(ix+1,iy) - s_a4(ix,iy)*z_out(ix,iy+1)
         end do
      end do
      !$OMP END DO
   else
      !$OMP DO SCHEDULE(STATIC)
      do iy = 1, ny
         !$OMP SIMD
         do ix = 1, nx
            z_out(ix,iy) = 0.0_real64
         end do
      end do
      !$OMP END DO

      do ic = 0, 3
         iy_c = ic / 2
         ix_c = mod(ic, 2)
         iy0 = 1 + iy_c
         ix0 = 1 + ix_c
         !$OMP DO SCHEDULE(STATIC)
         do iy = iy0, ny, 2
            !$OMP SIMD
            do ix = ix0, nx, 2
               z_out(ix,iy) = r_in(ix,iy) &
                  - s_a1(ix,iy)*z_out(ix,iy-1)   - s_a2(ix,iy)*z_out(ix-1,iy) &
                  - s_a3(ix,iy)*z_out(ix+1,iy)   - s_a4(ix,iy)*z_out(ix,iy+1) &
                  - s_a5(ix,iy)*z_out(ix-1,iy-1) - s_a6(ix,iy)*z_out(ix+1,iy-1) &
                  - s_a7(ix,iy)*z_out(ix-1,iy+1) - s_a8(ix,iy)*z_out(ix+1,iy+1)
            end do
         end do
         !$OMP END DO
      end do

      do ic = 2, 0, -1
         iy_c = ic / 2
         ix_c = mod(ic, 2)
         iy0 = 1 + iy_c
         ix0 = 1 + ix_c
         !$OMP DO SCHEDULE(STATIC)
         do iy = iy0, ny, 2
            !$OMP SIMD
            do ix = ix0, nx, 2
               z_out(ix,iy) = r_in(ix,iy) &
                  - s_a1(ix,iy)*z_out(ix,iy-1)   - s_a2(ix,iy)*z_out(ix-1,iy) &
                  - s_a3(ix,iy)*z_out(ix+1,iy)   - s_a4(ix,iy)*z_out(ix,iy+1) &
                  - s_a5(ix,iy)*z_out(ix-1,iy-1) - s_a6(ix,iy)*z_out(ix+1,iy-1) &
                  - s_a7(ix,iy)*z_out(ix-1,iy+1) - s_a8(ix,iy)*z_out(ix+1,iy+1)
            end do
         end do
         !$OMP END DO
      end do
   end if
end subroutine setup2d_ssor_precond

subroutine setup2d_bicgstab_parallel(nx, ny, five_pt, maxit_kry, reps_d, reps_kry, iamout)
!  Fused OpenMP-parallel, thread-deterministic BiCGSTAB with Red-Black / 4-color
!  SGS preconditioning for general (non-symmetric, 9-point or LSETUP=2) grids.
!  Fuses dot products into SpMV and residual updates, fuses Red-copy into p/s
!  updates, and reduces the small row arrays locally on every thread in fixed
!  row order, cutting 5-point barrier count from 19 down to 9 per iteration.
   use swan_io_units, only: PRINTF
   integer, intent(in) :: nx, ny, maxit_kry, iamout
   logical, intent(in) :: five_pt
   real(real64), intent(in) :: reps_d, reps_kry
   integer :: it, ix, iy, ixinf_r, ixinf_g, iyinf_g
   real(real64) :: rho_d, rho_old, alpha, omega, beta, denom, tt, ts
   real(real64) :: dota_row, dotb_row, rmax_row, rmax_g, rv, tv

   rho_old = 1.0_real64
   alpha   = 1.0_real64
   omega   = 1.0_real64
   rmax_g  = 0.0_real64

!  Initial rho = dot(r0, r)
   !$OMP DO SCHEDULE(STATIC)
   do iy = 1, ny
      dota_row = 0.0_real64
      !$OMP SIMD REDUCTION(+:dota_row)
      do ix = 1, nx
         dota_row = dota_row + s_r0(ix,iy) * s_r(ix,iy)
      end do
      row_dot_a(iy) = dota_row
   end do
   !$OMP END DO

   rho_d = 0.0_real64
   do iy = 1, ny
      rho_d = rho_d + row_dot_a(iy)
   end do

   bicg_loop: do it = 1, maxit_kry
      if (.not.(abs(rho_d).gt.1.0e-30_real64) .or. .not.(abs(rho_d).lt.huge(1.0_real64))) then
         !$OMP MASTER
         solver_fallback_s = .true.
         !$OMP END MASTER
         !$OMP BARRIER
         exit bicg_loop
      end if

      if (it .eq. 1) then
         !$OMP DO SCHEDULE(STATIC)
         do iy = 1, ny
            !$OMP SIMD
            do ix = 1, nx
               s_p(ix,iy) = s_r(ix,iy)
               if (five_pt) s_z(ix,iy) = s_r(ix,iy)
            end do
         end do
         !$OMP END DO
      else
         beta = (rho_d / rho_old) * (alpha / omega)
         if (.not.(abs(beta).lt.huge(1.0_real64))) then
            !$OMP MASTER
            solver_fallback_s = .true.
            !$OMP END MASTER
            !$OMP BARRIER
            exit bicg_loop
         end if
         !$OMP DO SCHEDULE(STATIC)
         do iy = 1, ny
            !$OMP SIMD PRIVATE(tv)
            do ix = 1, nx
               tv = s_r(ix,iy) + beta * (s_p(ix,iy) - omega * s_v(ix,iy))
               s_p(ix,iy) = tv
               if (five_pt) s_z(ix,iy) = tv
            end do
         end do
         !$OMP END DO
      end if

      call setup2d_ssor_precond(nx, ny, five_pt, s_p(1:nx, 1:ny), s_z, pre_copied=five_pt)

!     Fused v = A_s * z and denom = dot(r0, v)
      if (five_pt) then
         !$OMP DO SCHEDULE(STATIC)
         do iy = 1, ny
            dota_row = 0.0_real64
            !$OMP SIMD PRIVATE(tv) REDUCTION(+:dota_row)
            do ix = 1, nx
               tv = s_z(ix,iy) &
                  + s_a1(ix,iy)*s_z(ix,iy-1) + s_a2(ix,iy)*s_z(ix-1,iy) &
                  + s_a3(ix,iy)*s_z(ix+1,iy) + s_a4(ix,iy)*s_z(ix,iy+1)
               s_v(ix,iy) = tv
               dota_row = dota_row + s_r0(ix,iy) * tv
            end do
            row_dot_a(iy) = dota_row
         end do
         !$OMP END DO
      else
         !$OMP DO SCHEDULE(STATIC)
         do iy = 1, ny
            dota_row = 0.0_real64
            !$OMP SIMD PRIVATE(tv) REDUCTION(+:dota_row)
            do ix = 1, nx
               tv = s_z(ix,iy) &
                  + s_a1(ix,iy)*s_z(ix,iy-1)   + s_a2(ix,iy)*s_z(ix-1,iy) &
                  + s_a3(ix,iy)*s_z(ix+1,iy)   + s_a4(ix,iy)*s_z(ix,iy+1) &
                  + s_a5(ix,iy)*s_z(ix-1,iy-1) + s_a6(ix,iy)*s_z(ix+1,iy-1) &
                  + s_a7(ix,iy)*s_z(ix-1,iy+1) + s_a8(ix,iy)*s_z(ix+1,iy+1)
               s_v(ix,iy) = tv
               dota_row = dota_row + s_r0(ix,iy) * tv
            end do
            row_dot_a(iy) = dota_row
         end do
         !$OMP END DO
      end if

      denom = 0.0_real64
      do iy = 1, ny
         denom = denom + row_dot_a(iy)
      end do
      if (.not.(abs(denom).gt.1.0e-30_real64) .or. .not.(abs(denom).lt.huge(1.0_real64))) then
         !$OMP MASTER
         solver_fallback_s = .true.
         !$OMP END MASTER
         !$OMP BARRIER
         exit bicg_loop
      end if
      alpha = rho_d / denom
      if (.not.(abs(alpha).lt.huge(1.0_real64))) then
         !$OMP MASTER
         solver_fallback_s = .true.
         !$OMP END MASTER
         !$OMP BARRIER
         exit bicg_loop
      end if

!     Fused x += alpha*z, s = r - alpha*v, rmax, and z = s (for 5-pt SGS step 1)
      !$OMP DO SCHEDULE(STATIC)
      do iy = 1, ny
         rmax_row = 0.0_real64
         ixinf_r = 0
         do ix = 1, nx
            s_x(ix,iy) = s_x(ix,iy) + alpha * s_z(ix,iy)
            rv = s_r(ix,iy) - alpha * s_v(ix,iy)
            s_s(ix,iy) = rv
            if (five_pt) s_z(ix,iy) = rv
            if (abs(rv) .gt. rmax_row) then
               rmax_row = abs(rv)
               ixinf_r = ix
            end if
         end do
         row_rmax(iy) = rmax_row
         row_ixinf(iy) = ixinf_r
      end do
      !$OMP END DO

      rmax_g = 0.0_real64
      ixinf_g = 0
      iyinf_g = 0
      do iy = 1, ny
         if (row_rmax(iy) .gt. rmax_g) then
            rmax_g = row_rmax(iy)
            ixinf_g = row_ixinf(iy)
            iyinf_g = iy
         end if
      end do
      if (rmax_g .le. reps_kry) then
         !$OMP MASTER
         solver_resm_s = rmax_g
         solver_ixinf_s = ixinf_g
         solver_iyinf_s = iyinf_g
         solver_it_s = it
         solver_done_s = .true.
         if (iamout .eq. 2) then
            write (PRINTF,'(A,I3,A,E12.6,A,I3,A,I3,A)') &
               ' ++ SETUP2D: iter = ',it,'    res = ',real(rmax_g), &
               ' in (IX,IY) = (',ixinf_g,',',iyinf_g,')'
         end if
         !$OMP END MASTER
         !$OMP BARRIER
         exit bicg_loop
      end if

      call setup2d_ssor_precond(nx, ny, five_pt, s_s, s_z, pre_copied=five_pt)

!     Fused t = A_s * z, tt = dot(t, t), ts = dot(t, s)
      if (five_pt) then
         !$OMP DO SCHEDULE(STATIC)
         do iy = 1, ny
            dota_row = 0.0_real64
            dotb_row = 0.0_real64
            !$OMP SIMD PRIVATE(tv) REDUCTION(+:dota_row, dotb_row)
            do ix = 1, nx
               tv = s_z(ix,iy) &
                  + s_a1(ix,iy)*s_z(ix,iy-1) + s_a2(ix,iy)*s_z(ix-1,iy) &
                  + s_a3(ix,iy)*s_z(ix+1,iy) + s_a4(ix,iy)*s_z(ix,iy+1)
               s_t(ix,iy) = tv
               dota_row = dota_row + tv * tv
               dotb_row = dotb_row + tv * s_s(ix,iy)
            end do
            row_dot_a(iy) = dota_row
            row_dot_b(iy) = dotb_row
         end do
         !$OMP END DO
      else
         !$OMP DO SCHEDULE(STATIC)
         do iy = 1, ny
            dota_row = 0.0_real64
            dotb_row = 0.0_real64
            !$OMP SIMD PRIVATE(tv) REDUCTION(+:dota_row, dotb_row)
            do ix = 1, nx
               tv = s_z(ix,iy) &
                  + s_a1(ix,iy)*s_z(ix,iy-1)   + s_a2(ix,iy)*s_z(ix-1,iy) &
                  + s_a3(ix,iy)*s_z(ix+1,iy)   + s_a4(ix,iy)*s_z(ix,iy+1) &
                  + s_a5(ix,iy)*s_z(ix-1,iy-1) + s_a6(ix,iy)*s_z(ix+1,iy-1) &
                  + s_a7(ix,iy)*s_z(ix-1,iy+1) + s_a8(ix,iy)*s_z(ix+1,iy+1)
               s_t(ix,iy) = tv
               dota_row = dota_row + tv * tv
               dotb_row = dotb_row + tv * s_s(ix,iy)
            end do
            row_dot_a(iy) = dota_row
            row_dot_b(iy) = dotb_row
         end do
         !$OMP END DO
      end if

      tt = 0.0_real64
      ts = 0.0_real64
      do iy = 1, ny
         tt = tt + row_dot_a(iy)
         ts = ts + row_dot_b(iy)
      end do
      if (.not.(tt.gt.1.0e-30_real64) .or. .not.(tt.lt.huge(1.0_real64))) then
         !$OMP MASTER
         solver_fallback_s = .true.
         !$OMP END MASTER
         !$OMP BARRIER
         exit bicg_loop
      end if
      omega = ts / tt
      if (.not.(abs(omega).gt.1.0e-30_real64) .or. .not.(abs(omega).lt.huge(1.0_real64))) then
         !$OMP MASTER
         solver_fallback_s = .true.
         !$OMP END MASTER
         !$OMP BARRIER
         exit bicg_loop
      end if

!     Fused x += omega*z, r = s - omega*t, rmax, and next rho = dot(r0, r)
      !$OMP DO SCHEDULE(STATIC)
      do iy = 1, ny
         rmax_row = 0.0_real64
         ixinf_r = 0
         dota_row = 0.0_real64
         do ix = 1, nx
            s_x(ix,iy) = s_x(ix,iy) + omega * s_z(ix,iy)
            rv = s_s(ix,iy) - omega * s_t(ix,iy)
            s_r(ix,iy) = rv
            dota_row = dota_row + s_r0(ix,iy) * rv
            if (abs(rv) .gt. rmax_row) then
               rmax_row = abs(rv)
               ixinf_r = ix
            end if
         end do
         row_dot_c(iy) = dota_row
         row_rmax(iy) = rmax_row
         row_ixinf(iy) = ixinf_r
      end do
      !$OMP END DO

      rho_old = rho_d
      rho_d = 0.0_real64
      rmax_g = 0.0_real64
      ixinf_g = 0
      iyinf_g = 0
      do iy = 1, ny
         rho_d = rho_d + row_dot_c(iy)
         if (row_rmax(iy) .gt. rmax_g) then
            rmax_g = row_rmax(iy)
            ixinf_g = row_ixinf(iy)
            iyinf_g = iy
         end if
      end do

      if (iamout .eq. 2) then
         !$OMP MASTER
         write (PRINTF,'(A,I3,A,E12.6,A,I3,A,I3,A)') &
            ' ++ SETUP2D: iter = ',it,'    res = ',real(rmax_g), &
            ' in (IX,IY) = (',ixinf_g,',',iyinf_g,')'
         !$OMP END MASTER
      end if

      if (rmax_g .le. reps_kry) then
         !$OMP MASTER
         solver_resm_s = rmax_g
         solver_ixinf_s = ixinf_g
         solver_iyinf_s = iyinf_g
         solver_it_s = it
         solver_done_s = .true.
         !$OMP END MASTER
         !$OMP BARRIER
         exit bicg_loop
      else if (.not.(rmax_g .le. 1.0e8_real64)) then
         !$OMP MASTER
         solver_resm_s = rmax_g
         solver_it_s = it
         solver_fallback_s = .true.
         !$OMP END MASTER
         !$OMP BARRIER
         exit bicg_loop
      end if
   end do bicg_loop

   !$OMP MASTER
   if (.not.solver_done_s .and. .not.solver_fallback_s) then
      solver_resm_s = rmax_g
      solver_ixinf_s = ixinf_g
      solver_iyinf_s = iyinf_g
      solver_it_s = maxit_kry
      if (rmax_g .le. reps_d) solver_done_s = .true.
   end if
   !$OMP END MASTER
   !$OMP BARRIER
end subroutine setup2d_bicgstab_parallel

subroutine setup2d_bicgstab_serial(nx, ny, five_pt, maxit_kry, reps_d, reps_kry, iamout)
!  Serial twin of setup2d_bicgstab_parallel for small grids (nx*ny < 4000).
   use swan_io_units, only: PRINTF
   integer, intent(in) :: nx, ny, maxit_kry, iamout
   logical, intent(in) :: five_pt
   real(real64), intent(in) :: reps_d, reps_kry
   integer :: it, ix, iy, ix0, iy0, ic, ix_c, iy_c, ixinf_l, iyinf_l
   real(real64) :: rho_d, rho_old, alpha, omega, beta, denom, tt, ts
   real(real64) :: dota_row, dotb_row, rmax_l, rv

   rho_old = 1.0_real64
   alpha   = 1.0_real64
   omega   = 1.0_real64

   do it = 1, maxit_kry
      rho_d = 0.0_real64
      do iy = 1, ny
         dota_row = 0.0_real64
         !$OMP SIMD REDUCTION(+:dota_row)
         do ix = 1, nx
            dota_row = dota_row + s_r0(ix,iy) * s_r(ix,iy)
         end do
         rho_d = rho_d + dota_row
      end do
      if (.not.(abs(rho_d).gt.1.0e-30_real64) .or. .not.(abs(rho_d).lt.huge(1.0_real64))) then
         solver_fallback_s = .true.
         return
      end if
      if (it .eq. 1) then
         do iy = 1, ny
            !$OMP SIMD
            do ix = 1, nx
               s_p(ix,iy) = s_r(ix,iy)
            end do
         end do
      else
         beta = (rho_d / rho_old) * (alpha / omega)
         if (.not.(abs(beta).lt.huge(1.0_real64))) then
            solver_fallback_s = .true.
            return
         end if
         do iy = 1, ny
            !$OMP SIMD
            do ix = 1, nx
               s_p(ix,iy) = s_r(ix,iy) + beta * (s_p(ix,iy) - omega * s_v(ix,iy))
            end do
         end do
      end if

      call sgs_serial(s_p(1:nx, 1:ny), s_z)
      call spmv_serial(s_z, s_v)

      denom = 0.0_real64
      do iy = 1, ny
         dota_row = 0.0_real64
         !$OMP SIMD REDUCTION(+:dota_row)
         do ix = 1, nx
            dota_row = dota_row + s_r0(ix,iy) * s_v(ix,iy)
         end do
         denom = denom + dota_row
      end do
      if (.not.(abs(denom).gt.1.0e-30_real64) .or. .not.(abs(denom).lt.huge(1.0_real64))) then
         solver_fallback_s = .true.
         return
      end if
      alpha = rho_d / denom
      if (.not.(abs(alpha).lt.huge(1.0_real64))) then
         solver_fallback_s = .true.
         return
      end if

      rmax_l = 0.0_real64
      ixinf_l = 0
      iyinf_l = 0
      do iy = 1, ny
         do ix = 1, nx
            s_x(ix,iy) = s_x(ix,iy) + alpha * s_z(ix,iy)
            rv = s_r(ix,iy) - alpha * s_v(ix,iy)
            s_s(ix,iy) = rv
            if (abs(rv).gt.rmax_l) then
               rmax_l = abs(rv)
               ixinf_l = ix
               iyinf_l = iy
            end if
         end do
      end do
      solver_resm_s = rmax_l
      solver_ixinf_s = ixinf_l
      solver_iyinf_s = iyinf_l
      solver_it_s = it
      if (rmax_l .le. reps_kry) then
         solver_done_s = .true.
         if (iamout .eq. 2) then
            write (PRINTF,'(A,I3,A,E12.6,A,I3,A,I3,A)') &
               ' ++ SETUP2D: iter = ',it,'    res = ',real(rmax_l), &
               ' in (IX,IY) = (',ixinf_l,',',iyinf_l,')'
         end if
         return
      end if

      call sgs_serial(s_s, s_z)
      call spmv_serial(s_z, s_t(1:nx, 1:ny))

      tt = 0.0_real64
      ts = 0.0_real64
      do iy = 1, ny
         dota_row = 0.0_real64
         dotb_row = 0.0_real64
         !$OMP SIMD REDUCTION(+:dota_row, dotb_row)
         do ix = 1, nx
            dota_row = dota_row + s_t(ix,iy) * s_t(ix,iy)
            dotb_row = dotb_row + s_t(ix,iy) * s_s(ix,iy)
         end do
         tt = tt + dota_row
         ts = ts + dotb_row
      end do
      if (.not.(tt.gt.1.0e-30_real64) .or. .not.(tt.lt.huge(1.0_real64))) then
         solver_fallback_s = .true.
         return
      end if
      omega = ts / tt
      if (.not.(abs(omega).gt.1.0e-30_real64) .or. .not.(abs(omega).lt.huge(1.0_real64))) then
         solver_fallback_s = .true.
         return
      end if

      rmax_l = 0.0_real64
      ixinf_l = 0
      iyinf_l = 0
      do iy = 1, ny
         do ix = 1, nx
            s_x(ix,iy) = s_x(ix,iy) + omega * s_z(ix,iy)
            rv = s_s(ix,iy) - omega * s_t(ix,iy)
            s_r(ix,iy) = rv
            if (abs(rv).gt.rmax_l) then
               rmax_l = abs(rv)
               ixinf_l = ix
               iyinf_l = iy
            end if
         end do
      end do
      rho_old = rho_d
      solver_resm_s = rmax_l
      solver_ixinf_s = ixinf_l
      solver_iyinf_s = iyinf_l
      solver_it_s = it
      if (iamout .eq. 2) then
         write (PRINTF,'(A,I3,A,E12.6,A,I3,A,I3,A)') &
            ' ++ SETUP2D: iter = ',it,'    res = ',real(rmax_l), &
            ' in (IX,IY) = (',ixinf_l,',',iyinf_l,')'
      end if
      if (rmax_l .le. reps_kry) then
         solver_done_s = .true.
         return
      else if (.not.(rmax_l .le. 1.0e8_real64)) then
         solver_fallback_s = .true.
         return
      end if
   end do
   if (solver_resm_s .le. reps_d) solver_done_s = .true.

contains

subroutine spmv_serial(x_in, y_out)
   real(real64), intent(in) :: x_in(0:nx+1, 0:ny+1)
!  y_out and, in sgs_serial, r_in take their shape from the caller, which
!  passes the inner part of an array with a halo for them; see
!  setup2d_ssor_precond.
   real(real64), intent(out) :: y_out(:, :)
   if (five_pt) then
      do iy = 1, ny
         !$OMP SIMD
         do ix = 1, nx
            y_out(ix,iy) = x_in(ix,iy) &
               + s_a1(ix,iy)*x_in(ix,iy-1) + s_a2(ix,iy)*x_in(ix-1,iy) &
               + s_a3(ix,iy)*x_in(ix+1,iy) + s_a4(ix,iy)*x_in(ix,iy+1)
         end do
      end do
   else
      do iy = 1, ny
         !$OMP SIMD
         do ix = 1, nx
            y_out(ix,iy) = x_in(ix,iy) &
               + s_a1(ix,iy)*x_in(ix,iy-1)   + s_a2(ix,iy)*x_in(ix-1,iy) &
               + s_a3(ix,iy)*x_in(ix+1,iy)   + s_a4(ix,iy)*x_in(ix,iy+1) &
               + s_a5(ix,iy)*x_in(ix-1,iy-1) + s_a6(ix,iy)*x_in(ix+1,iy-1) &
               + s_a7(ix,iy)*x_in(ix-1,iy+1) + s_a8(ix,iy)*x_in(ix+1,iy+1)
         end do
      end do
   end if
end subroutine spmv_serial

subroutine sgs_serial(r_in, z_out)
   real(real64), intent(in) :: r_in(:, :)
   real(real64), intent(inout) :: z_out(0:nx+1, 0:ny+1)
   if (five_pt) then
      do iy = 1, ny
         ix0 = 1 + mod(iy, 2)
         !$OMP SIMD
         do ix = ix0, nx, 2
            z_out(ix,iy) = r_in(ix,iy)
         end do
      end do
      do iy = 1, ny
         ix0 = 1 + mod(iy + 1, 2)
         !$OMP SIMD
         do ix = ix0, nx, 2
            z_out(ix,iy) = r_in(ix,iy) &
               - s_a1(ix,iy)*z_out(ix,iy-1) - s_a2(ix,iy)*z_out(ix-1,iy) &
               - s_a3(ix,iy)*z_out(ix+1,iy) - s_a4(ix,iy)*z_out(ix,iy+1)
         end do
      end do
      do iy = 1, ny
         ix0 = 1 + mod(iy, 2)
         !$OMP SIMD
         do ix = ix0, nx, 2
            z_out(ix,iy) = z_out(ix,iy) &
               - s_a1(ix,iy)*z_out(ix,iy-1) - s_a2(ix,iy)*z_out(ix-1,iy) &
               - s_a3(ix,iy)*z_out(ix+1,iy) - s_a4(ix,iy)*z_out(ix,iy+1)
         end do
      end do
   else
      do iy = 1, ny
         !$OMP SIMD
         do ix = 1, nx
            z_out(ix,iy) = 0.0_real64
         end do
      end do
      do ic = 0, 3
         iy_c = ic / 2
         ix_c = mod(ic, 2)
         iy0 = 1 + iy_c
         ix0 = 1 + ix_c
         do iy = iy0, ny, 2
            !$OMP SIMD
            do ix = ix0, nx, 2
               z_out(ix,iy) = r_in(ix,iy) &
                  - s_a1(ix,iy)*z_out(ix,iy-1)   - s_a2(ix,iy)*z_out(ix-1,iy) &
                  - s_a3(ix,iy)*z_out(ix+1,iy)   - s_a4(ix,iy)*z_out(ix,iy+1) &
                  - s_a5(ix,iy)*z_out(ix-1,iy-1) - s_a6(ix,iy)*z_out(ix+1,iy-1) &
                  - s_a7(ix,iy)*z_out(ix-1,iy+1) - s_a8(ix,iy)*z_out(ix+1,iy+1)
            end do
         end do
      end do
      do ic = 2, 0, -1
         iy_c = ic / 2
         ix_c = mod(ic, 2)
         iy0 = 1 + iy_c
         ix0 = 1 + ix_c
         do iy = iy0, ny, 2
            !$OMP SIMD
            do ix = ix0, nx, 2
               z_out(ix,iy) = r_in(ix,iy) &
                  - s_a1(ix,iy)*z_out(ix,iy-1)   - s_a2(ix,iy)*z_out(ix-1,iy) &
                  - s_a3(ix,iy)*z_out(ix+1,iy)   - s_a4(ix,iy)*z_out(ix,iy+1) &
                  - s_a5(ix,iy)*z_out(ix-1,iy-1) - s_a6(ix,iy)*z_out(ix+1,iy-1) &
                  - s_a7(ix,iy)*z_out(ix-1,iy+1) - s_a8(ix,iy)*z_out(ix+1,iy+1)
            end do
         end do
      end do
   end if
end subroutine sgs_serial
end subroutine setup2d_bicgstab_serial

end module swan_wave_setup
