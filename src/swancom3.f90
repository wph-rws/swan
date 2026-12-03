
!     SWAN/COMPU   file 3 of 5
!
!     PROGRAM SWANCOM3.FOR
!
!     This file SWANCOM3 of the main program SWAN program
!     includes the next subroutines (mainly subroutines for
!     the source terms for generation of wave energy ) :
!
!     WNDPAR  (DOLPHIN-B formulations for the SWAN model for a
!             first- or a second generation first guess of the spectrum)
!     WINDP1 (computation of variables derived from the wind such as
!             mean wind velocity, mean wind direction, minimum counter
!             for the wind, maximum counter for the wind, wind friction
!             velocity and the Pierson Moskowitz frequency )
!     WINDP2 (computation of wind sea energy spectrum necessary for
!             the second generation wind growth model)
!     WINDP3 (limit the energy spectrum in the case of a first or
!             second generation wind growth model)
!     SWIND0 (linear input term Cavaleri and Malanotte Rizolli (1981)
!     SWIND3 (third generation wind growth model (Snyder et al. 1981;
!             Komen et al., 1984)
!     SWIND4 (third generation wind growth model (Janssen, 1989,1991)
!     SWIND5 (third generation wind growth model according to the
!             expression of Yan (1987) (especially derived for a
!             frequency range that extend to the high frequencies
!
!****************************************************************

module swan_wind_source
   implicit none(type, external)
   private
   public :: WNDPAR, WINDP1, WINDP1_SWELL_FAST, WINDP3, SWIND0, SWIND3, SWIND4, SWIND5
contains

SUBROUTINE WNDPAR (WINDOW, DEP2, WIND10, GENC0, GENC1, THETAW, AC2, KWAVE, IMATRA, IMATDA, SPCSIG, &
      CGO, ALIMW, GROWW, ETOTW, PLWNDS, PLWNDD, SPCDIR, ITER, AICELOC, IGP, TESTFL, IPTST)

!****************************************************************

   USE swan_service_interfaces, ONLY: STRACE
   USE swan_budget_points, ONLY: BUDGET_AT
   USE swan_stencil, ONLY: MICMAX
   USE swan_physics_selection
   USE swan_physical_settings
   USE swan_computational_grid
   USE swan_spectral_grid
   USE swan_math_constants
   USE swan_test_output
   USE swan_diagnostics_level
   USE swan_io_units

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
!     30.75: IJsbrand Haagsma (bug fix)
!     30.82: IJsbrand Haagsma
!     32.06: Roeland Ris
!     40.00: Nico Booij (Nonstationary boundary conditions)
!     40.41: Marcel Zijlema
!     40.85: Marcel Zijlema
!     41.75: Erick Rogers
!
!  1. Updates
!
!            Jan. 97: New subroutine (Roeland Ris)
!     30.72, Feb. 98: Introduced generic names XCGRID, YCGRID and SPCSIG for SWAN
!     30.70, Feb. 98: argument list of WINDP2 changed
!     30.75, Mar. 98: Set FPM=SIGPKD, due to change in argument list of WINDP2
!     40.00, July 98: argument list of WINDP2 changed
!     30.82, Oct. 98: Updated description of several variables
!     30.82, Apr. 99: Dimensioning KCGRD corrected
!     32.06, June 99: Reformulated directional spreading for first guess
!     30.82, June 99: Implicit none added; all variables declared
!     40.41, Aug. 04: COS(THETA-THETAW) replaced by sumrule to make it cheaper
!     40.41, Oct. 04: common blocks replaced by modules, include files removed
!     40.85, Aug. 08: store wind input for output purposes
!     41.75, Jan. 19: adding sea ice
!
!  2. Purpose
!
!     Computation of the wind input source term with formulations
!     of a first-generation model (constant porportionality coefficient)
!     and a second-generation model (proportionality coefficient depends
!     on the energy in the wind sea part of the spectrum). The
!     expressions are from Holthuijsen and de Boer (1988) and from
!     the DOLPHIN-B model (Holthuijsen and Booij). During the
!     implementation of the terms modifications to the code have been
!     made after personal communications with Holthuijsen and Booij.
!
!  3. Method
!
!     The source term of the following nature:
!
!     S = A + B E          for E < Elim   | t - tw | < pi/2
!
!         (Elim-E)
!     S = --------         for E > Elim   | t - tw | < pi/2
!            TAU
!
!     S = 0                for E > Elim   | t - tw | > pi/2
!
!     in which the terms A and B are:
!
!         [cf10]          2        2        2              4
!     A = ------ pi (1./g)  [rhoaw]  [cdrag]  (U cos(t-tw))
!          2 pi
!
!     and:
!                              U cos(t-tw)              s
!     B = 5 [cf20] [rhoaw] f { ----------- -  [cf30] } ----
!                                  Cph                 2 pi
!
!     The coefficient TAU in the relaxation model is given by:
!                           2
!                   / 2 pi \      g
!     TAU = [cf40] | -----  | ------------
!                   \  s    /  U cos(d-dw)
!
!     The limiting spectrum is given by:
!
!                    -3
!             ALPHA K                 s   -4    2     2
!     Elim = ----------- exp ( -5/4 (----)   ) --- cos ( t - tw )
!             2  Cg                  spm        pi
!
!     in which:
!
!        ALPHA   wind sea and/or depth dependent proportionality
!                coefficient which controls the energy scale of the
!                limiting spectrum.
!              * In the first-generation model ALPHA is a constant
!                equal to 0.0081 (fully developed)
!              * In the second-generation model ALPHA depends on the
!                energy in the wind sea part of the spectrum. ALPHA
!                is calculated here by:
!                                                [cf60]
!                            ALPHA = [cf50] * Edml
!
!        spm     adapted Pierson-Moskowitz (1964) peak frequency
!
!     The total non-dimensional energy in the wind sea part of the
!     spectrum is calculated by (see subroutine WINDP2):
!
!                   2
!               grav  * ETOTW
!       Edml =  -------------
!                       4
!                 wind10
!
!
!  4. Argument variables
!
! i   SPCDIR: (*,1); spectral directions (radians)                        30.82
!             (*,2); cosine of spectral directions                        30.82
!             (*,3); sine of spectral directions                          30.82
!             (*,4); cosine^2 of spectral directions                      30.82
!             (*,5); cosine*sine of spectral directions                   30.82
!             (*,6); sine^2 of spectral directions                        30.82
! i   SPCSIG: Relative frequencies in computational domain in sigma-space
! i   IGP   : Grid address of the point being computed (KCGRD(1) in upstream)
! i   WINDOW  : Spectral window of the grid point: the minimum and maximum
!             counter in the wind sector (IDWMIN, IDWMAX), the minimum
!             and maximum counter in directional space per frequency
!             (IDCMIN, IDCMAX) and the counter for the maximum frequency
!             of all directions (ISSTOP)

!     TESTFL : whether the grid point is a test point
!     IPTST  : sequence number of that test point
   LOGICAL, INTENT(IN) :: TESTFL
   INTEGER, INTENT(IN) :: IPTST
   TYPE(spectral_window_t) :: WINDOW
   INTEGER, INTENT(IN) :: IGP
   REAL    SPCDIR(MDC,6)
   REAL    SPCSIG(MSC)

!  6. Local variables
!
!     IENT  : Number of entries into this subroutine

   INTEGER, SAVE :: IENT = 0

   REAL  :: FPM ! Pierson-Moskowitz frequency
   REAL  :: SWIND_EXP, SWIND_IMP ! explicit and implicit part of wind source

!        INTEGERS:
!        ---------
!        IDWMIN      Minimum counter for spectral wind direction
!        IDWMAX      Maximum counter for spectral wind direction
!        IX          Counter of gridpoint in x-direction
!        IY          Counter of gridpoint in y-direction
!        IS          Counter of frequency bin
!        ISSTOP      Countrer for the maximum frequency of all directions
!        IDDUM       Dummy counter
!        ID          Counter of directional distribution
!        IDWMIN/IDWMAX  Minimum / maximum counter in wind sector (180 degrees)
!
!        REALS:
!        ---------
!        ALPM        Coefficient for overshoot at deep water
!        ALPMD       Coefficient for overshoot corrected for shallow
!                    water using expression of Bretschnieder (1973)
!        ALIMW       limiting spectrum in terms of action density
!        ARG1, ARG2  Exponent
!        CDRAG       Wind drag coefficient
!        DND         Nondimensional depth
!        DTHETA      Difference in rad between wave and wind direction
!        EDML        Dimensionless energy
!        ETOTW       Total energy of the wind sea part of the spectrum
!        RHOAW       Density of air devided by the density of water
!        SIGPK       Peak frequency in terms of rad /s
!        SIGPKD      Adapted peak frequency for shallow water
!        TAU         Variable for the wind growth equation
!        THETA       Spectral direction
!        THETAW      Mean direction of the relative wind vector
!        TWOPI       Two times pi
!        WIND10      Velocity of the relative wind vector
!        AICELOC     Local ice fraction
!
!        one and more dimensional arrays:
!        ---------------------------------
!        AC2       4D    Action density as function of D,S,X,Y and T
!        ALIMW     2D    Limiting action density spectrum
!        DEP2      1D    Depth
!        CGO       2D    Group velocity
!        KWAVE     2D    Wave number
!        LOGSIG    1D    Logaritmic distribution of frequency
!        IMATRA    2D    Coefficients of right hand side of vector
!        IMATDA    2D    Coefficients of the diagonal
!        PLWNDS    3D    Values of explicit part of wind input for test point
!        PLWNDD    3D    Values of implicit part of wind input for test point
!        SPCDIR    1D    Spectral direction of wave component
!        IDCMIN    1D    Minimum counter
!        IDCMAX    1D    Maximum counter in directional space
!        GROWW     2D    Aux. array to determine whether there are
!                        wave generation conditions
!
!        PWIND(1)  = CF10     188.0
!        PWIND(2)  = CF20     0.59
!        PWIND(3)  = CF30     0.12
!        PWIND(4)  = CF40     250.0
!        PWIND(5)  = CF50     0.0023
!        PWIND(6)  = CF60    -0.2233
!        PWIND(7)  = CF70     0.       (not used)
!        PWIND(8)  = CF80    -0.56     (not used)
!        PWIND(9)  = RHOAW    0.00125  (density air / density water)
!        PWIND(10) = EDMLPM   0.0036   (limit energy Pierson Moskowitz)
!        PWIND(11) = CDRAG    0.0012   (drag coefficient)
!        PWIND(12) = UMIN     1.0      (minimum wind velocity)
!        PWIND(13) = PMLM     0.13     (  )
!
!  7. Common blocks used
!
!
!     5. SUBROUTINES CALLING
!
!        SOURCE
!
!     6. SUBROUTINES USED
!
!        WINDP2     (compute the total energy in the wind sea part of
!                     the spectrum). Subroutine WINDP2 is called in
!                     SWANCOM1 in subroutine SOURCE
!
!     7. ERROR MESSAGES
!
!        ---
!
!     8. REMARKS
!
!     Regarding ICEWIND variable :
!        factor_on_Sin=(1-aice*(1-icewind))    (1)
!        This can be re-written as :
!        factor_on_Sin=awater+aice*icewind     (2)
!        where a_water is open water fraction and a_water+aice==1.0 by definition
!
!     9. STRUCTURE
!
!   --------------------------------------------------------------
!   Calculate the adapted peak frequency
!   --------------------------------------------------------------
!   If first-generation model
!     alpha is constant
!   else
!     Calculate energy in wind sea part of spectrum ETOTW
!     Calculate alpha on the basis of ETOTW
!   end
!   --------------------------------------------------------------
!   Take depth effects into account for alpha
!   --------------------------------------------------------------
!   For each frequency and direction
!     compute limiting spectrum and determine whether there is
!     grow or decay
!   end
!   --------------------------------------------------------------
!   Do for each frequency and direction
!     If wind-wave generation conditions are present
!       calculate A + B E
!     else if energy is larger than limiting spectrum
!       calculate dissipation rate with relaxation model
!     endif
!   enddo
!   --------------------------------------------------------------
!   Store results in matrix (IMATRA or IMATDA)
!   --------------------------------------------------------------
!   End of the subroutine WNDPAR
!   --------------------------------------------------------------
!
!     10. SOURCE
!
!************************************************************************

   INTEGER :: IS, ID, ITER, IDDUM

   REAL     WIND10,THETA ,THETAW,EDML  ,ARG1  ,ARG2  , &
      ALPM  ,ALPMD ,TEMP1 ,TEMP2 ,FACTA ,FACTB , &
      ADUM  ,BDUM  ,CINV  ,SIGTPI,SIGMA ,TWOPI ,TAUINV, &
      SIGPK ,SIGPKD,DND   ,ETOTW ,ALIM1D, &
      CTW   ,STW   ,COSDIF, &
      DIRDIS,AC2CEN,DTHETA
   REAL, INTENT(IN) :: AICELOC

   REAL  :: AC2(MDC,MSC,MCGRD)
   REAL  :: ALIMW(MDC,MSC)
   REAL  :: IMATDA(MDC,MSC), IMATRA(MDC,MSC)
!     Changed ICMAX to MICMAX, since MICMAX doesn't vary over gridpoint   40.22
   REAL  :: KWAVE(MSC,MICMAX)
   REAL  :: PLWNDS(MDC,MSC,NPTST)
   REAL  :: PLWNDD(MDC,MSC,NPTST)
   REAL  :: GENC0(MDC,MSC,MGENR)
   REAL  :: GENC1(MDC,MSC,MGENR)
   REAL  :: DEP2(MCGRD)
!     Changed ICMAX to MICMAX, since MICMAX doesn't vary over gridpoint   40.22
   REAL  :: CGO(MSC,MICMAX)
   REAL  :: FACTOR_ON_SIN ! See remarks.

   LOGICAL  GROWW(MDC,MSC)

   IF (LTRACE) CALL STRACE (IENT,'WNDPAR')

!     *** initialization of arrays ***

   DO IS = 1, MSC
      DO ID = 1, MDC
         GROWW(ID,IS) = .FALSE.
         ALIMW(ID,IS) = 0.
      ENDDO
   ENDDO

!     *** calculate the adapted shallow water peak frequency         ***
!     *** according to Bretschneider (1973) using the nondimensional ***
!     *** depth DND                                                  ***

   TWOPI  = 2. * PI
   DND    = MIN( 50. , GRAV * DEP2(IGP) / WIND10**2 )
   SIGPK  = TWOPI * 0.13 * GRAV / WIND10
   SIGPKD = SIGPK / TANH(0.833*DND**0.375)
   FPM    = SIGPKD
   CTW    = COS(THETAW)
   STW    = SIN(THETAW)

   FACTOR_ON_SIN = (1.-AICELOC*(1.-ICEWIND))

   IF ( IWIND .EQ. 1 ) THEN

!       *** first generation model ***

      ALPM = 0.0081

   ELSE IF (IWIND .EQ. 2 ) THEN

!       *** second generation model ***
!
!       *** Determine the proportionality constant alpha on the basis ***
!       *** of the total energy in the wind sea part of the spectrum  ***
!       *** output of subroutine (WINDP2) is ETOTW                    ***

      CALL WINDP2 (WINDOW, SIGPKD, FPM, ETOTW, AC2, SPCSIG, WIND10, IGP, TESTFL)

      EDML = MIN ( PWIND(10) , (GRAV**2 * ETOTW) / (WIND10*WIND10)**2 )
      EDML = MAX ( 1.E-25 , EDML )

      ARG1 = ABS(PWIND(6))
      ALPM = MAX( 0.0081, (PWIND(5) * (1./EDML)**ARG1) )

   ENDIF

!     *** Take into account depth effects for proportionality ***
!     *** constant alpha through the nondimensional depth DND ***

   ALPMD  = 0.0081 + ( 0.013 - 0.0081 ) * EXP ( -1. * DND )
   ALPM   = MIN ( 0.155  ,  MAX ( ALPMD , ALPM ) )

!     *** Calculate the limiting spectrum in terms of action density   ***
!     *** for the wind sea part (centered around the local wind        ***
!     *** direction). For conversion of f^-5 --> k^-3 and coefficients ***
!     *** see Kitaigorodskii et al. 1975                               ***

   IF (MDC.LE.256) THEN
      BLOCK
         REAL :: DIRDIS_ARR(256)
         INTEGER :: NSEG_W, ISEG_W, WFIRST(2), WLAST(2)
         CALL direction_segments(WINDOW%IDWMIN, WINDOW%IDWMAX, NSEG_W, WFIRST, WLAST)
         DO ISEG_W = 1, NSEG_W
            DO ID = WFIRST(ISEG_W), WLAST(ISEG_W)
               COSDIF = SPCDIR(ID,2)*CTW + SPCDIR(ID,3)*STW
               IF ((ITER.EQ.1).AND.(IGEN.EQ.3)) THEN
                  DIRDIS_ARR(ID) = 0.434917 * (MAX(0., COSDIF))**0.6
               ELSE
                  DIRDIS_ARR(ID) = (2./PI) * COSDIF**2
               END IF
            END DO
         END DO
         DO IS = 1, WINDOW%ISSTOP
            TEMP1  = ALPM / ( 2. * KWAVE(IS,1)**3 * CGO(IS,1) )
            ARG2   = MIN ( 2. , SIGPKD / SPCSIG(IS) )
            TEMP2  = EXP ( (-5./4.) * (ARG2*ARG2)**2 )
            ALIM1D = TEMP1 * TEMP2 / SPCSIG(IS)
            DO ISEG_W = 1, NSEG_W
               !$OMP SIMD PRIVATE(AC2CEN)
               DO ID = WFIRST(ISEG_W), WLAST(ISEG_W)
                  ALIMW(ID,IS) = ALIM1D * DIRDIS_ARR(ID)
                  AC2CEN       = AC2(ID,IS,IGP)
                  GROWW(ID,IS) = ( AC2CEN .LE. ALIMW(ID,IS) )
               END DO
            END DO
            IF ( TESTFL .AND. ITEST .GE. 10 ) THEN
               WRITE(PRINTF,"(' WNDPAR: IS SPCSIG KWAVE CGO :',I3,3E12.4)") IS, SPCSIG(IS), KWAVE(IS,1), CGO(IS,1)
               WRITE(PRINTF,"(' WNDPAR: TEMP1 TEMP2 ARG2    :',3X,3E12.4)") TEMP1, TEMP2, ARG2
            END IF
         END DO
      END BLOCK
   ELSE
      DO IS = 1, WINDOW%ISSTOP
         TEMP1  = ALPM / ( 2. * KWAVE(IS,1)**3 * CGO(IS,1) )
         ARG2   = MIN ( 2. , SIGPKD / SPCSIG(IS) )
         TEMP2  = EXP ( (-5./4.) * (ARG2*ARG2)**2 )
         ALIM1D = TEMP1 * TEMP2 / SPCSIG(IS)
         DO IDDUM = WINDOW%IDWMIN, WINDOW%IDWMAX
            ID     = MOD ( IDDUM - 1 + MDC, MDC ) + 1
            THETA  = SPCDIR(ID,1)
            COSDIF = SPCDIR(ID,2)*CTW + SPCDIR(ID,3)*STW

!     For better convergence the first guess of the directional spreading 32.06
!     is modified in third generation mode. The new formulation better    32.06
!     fits the directional spreading of the deep water growth curves.     32.06

            IF ((ITER.EQ.1).AND.(IGEN.EQ.3)) THEN
               DIRDIS = 0.434917 * (MAX(0., COSDIF))**0.6
            ELSE
               DIRDIS = (2./PI) * COSDIF**2
            END IF

            ALIMW(ID,IS) = ALIM1D * DIRDIS
            AC2CEN       = AC2(ID,IS,IGP)
            IF ( AC2CEN .LE. ALIMW(ID,IS) ) THEN
               GROWW(ID,IS) = .TRUE.
            ELSE
               GROWW(ID,IS) = .FALSE.
            ENDIF
         ENDDO
!       *** test output ***
         IF ( TESTFL .AND. ITEST .GE. 10 ) THEN
            WRITE(PRINTF,"(' WNDPAR: IS SPCSIG KWAVE CGO :',I3,3E12.4)") IS, SPCSIG(IS), KWAVE(IS,1), CGO(IS,1)
            WRITE(PRINTF,"(' WNDPAR: TEMP1 TEMP2 ARG2    :',3X,3E12.4)") TEMP1, TEMP2, ARG2
         END IF
      ENDDO
   END IF

!     *** Calculate the wind input (linear term A and exponential  ***
!     *** term B) in wave generating conditions or disspation term ***
!     *** if energy in bin is larger than limiting spectrum        ***

   FACTA = PWIND(1) * PI * PWIND(9)**2 * PWIND(11)**2 / GRAV**2

   IF (.NOT.TESTFL .AND. MDC.LE.256 .AND. WINDOW%same_range) THEN
      BLOCK
         REAL :: COSDIF_A(256), ADUM_DIR(256), DEN_TAU, SIG_THR, FAC_ICE, W_CINV, TAU_NUM
         REAL :: ALIM_V, EXP_G, EXP_D, IMP_D, WC_V
         INTEGER :: NSEG, ISEG, IDFIRST(2), IDLAST(2)
         LOGICAL :: STORE_GEN, DO_TERM_A
         NSEG = WINDOW%nseg
         IDFIRST = WINDOW%seg_first
         IDLAST = WINDOW%seg_last
         STORE_GEN = BUDGET_AT(IGP) .OR. IDRAG.EQ.6
         DEN_TAU = PWIND(4) * GRAV * TWOPI**2
         SIG_THR = 0.7 * SIGPKD
         FAC_ICE = MERGE(FACTOR_ON_SIN, 1., AICELOC.GT.0.)
         DO ISEG = 1, NSEG
            !$OMP SIMD PRIVATE(COSDIF, WC_V)
            DO ID = IDFIRST(ISEG), IDLAST(ISEG)
               COSDIF = SPCDIR(ID,2)*CTW + SPCDIR(ID,3)*STW
               COSDIF_A(ID) = COSDIF
               WC_V = WIND10 * COSDIF
               ADUM_DIR(ID) = FACTA * (WC_V * WC_V)**2
            END DO
         END DO
         IF (STORE_GEN) THEN
            DO ISEG = 1, NSEG
               DO IS = 1, WINDOW%ISSTOP
                  SIGMA   = SPCSIG(IS)
                  SIGTPI  = SIGMA * TWOPI
                  CINV    = KWAVE(IS,1) / SIGMA
                  FACTB   = PWIND(2) * PWIND(9) * SIGMA / TWOPI
                  W_CINV  = WIND10 * CINV
                  TAU_NUM = SIGMA**2 * WIND10
                  DO_TERM_A = SIGMA .GE. SIG_THR
                  !$OMP SIMD PRIVATE(COSDIF, AC2CEN, ADUM, BDUM, TAUINV, ALIM_V, EXP_G, EXP_D, IMP_D, SWIND_EXP, SWIND_IMP)
                  DO ID = IDFIRST(ISEG), IDLAST(ISEG)
                     COSDIF = COSDIF_A(ID)
                     AC2CEN = AC2(ID,IS,IGP)
                     ALIM_V = ALIMW(ID,IS)
                     ADUM   = MERGE(MAX(0., ADUM_DIR(ID) / SIGTPI), 0., DO_TERM_A)
                     BDUM   = FACTB * MAX(0., W_CINV * COSDIF - PWIND(3)) * 5.
                     EXP_G  = ADUM + BDUM * AC2CEN
                     TAUINV = MERGE(0., (TAU_NUM * ABS(COSDIF)) / DEN_TAU, COSDIF.LT.0.)
                     IMP_D  = MERGE(TAUINV, 0., AC2CEN.GT.0.)
                     EXP_D  = IMP_D * ALIM_V
                     SWIND_EXP = MERGE(EXP_G, EXP_D, GROWW(ID,IS)) * FAC_ICE
                     SWIND_IMP = MERGE(0., IMP_D, GROWW(ID,IS)) * FAC_ICE
                     IMATRA(ID,IS)  = IMATRA(ID,IS)  + SWIND_EXP
                     IMATDA(ID,IS)  = IMATDA(ID,IS)  + SWIND_IMP
                     GENC0(ID,IS,1) = GENC0(ID,IS,1) + SWIND_EXP
                     GENC1(ID,IS,1) = GENC1(ID,IS,1) - SWIND_IMP
                  END DO
               END DO
            END DO
         ELSE
            DO ISEG = 1, NSEG
               DO IS = 1, WINDOW%ISSTOP
                  SIGMA   = SPCSIG(IS)
                  SIGTPI  = SIGMA * TWOPI
                  CINV    = KWAVE(IS,1) / SIGMA
                  FACTB   = PWIND(2) * PWIND(9) * SIGMA / TWOPI
                  W_CINV  = WIND10 * CINV
                  TAU_NUM = SIGMA**2 * WIND10
                  DO_TERM_A = SIGMA .GE. SIG_THR
                  !$OMP SIMD PRIVATE(COSDIF, AC2CEN, ADUM, BDUM, TAUINV, ALIM_V, EXP_G, EXP_D, IMP_D, SWIND_EXP, SWIND_IMP)
                  DO ID = IDFIRST(ISEG), IDLAST(ISEG)
                     COSDIF = COSDIF_A(ID)
                     AC2CEN = AC2(ID,IS,IGP)
                     ALIM_V = ALIMW(ID,IS)
                     ADUM   = MERGE(MAX(0., ADUM_DIR(ID) / SIGTPI), 0., DO_TERM_A)
                     BDUM   = FACTB * MAX(0., W_CINV * COSDIF - PWIND(3)) * 5.
                     EXP_G  = ADUM + BDUM * AC2CEN
                     TAUINV = MERGE(0., (TAU_NUM * ABS(COSDIF)) / DEN_TAU, COSDIF.LT.0.)
                     IMP_D  = MERGE(TAUINV, 0., AC2CEN.GT.0.)
                     EXP_D  = IMP_D * ALIM_V
                     SWIND_EXP = MERGE(EXP_G, EXP_D, GROWW(ID,IS)) * FAC_ICE
                     SWIND_IMP = MERGE(0., IMP_D, GROWW(ID,IS)) * FAC_ICE
                     IMATRA(ID,IS) = IMATRA(ID,IS) + SWIND_EXP
                     IMATDA(ID,IS) = IMATDA(ID,IS) + SWIND_IMP
                  END DO
               END DO
            END DO
         END IF
      END BLOCK
   ELSE
      DO IS = 1, WINDOW%ISSTOP
         SIGMA   = SPCSIG(IS)
         SIGTPI  = SIGMA * TWOPI
         CINV    = KWAVE(IS,1) / SIGMA
         FACTB = PWIND(2) * PWIND(9) * SIGMA / TWOPI
         DO IDDUM = WINDOW%IDCMIN(IS), WINDOW%IDCMAX(IS)
            ID = IDDUM
            IF (ID.LT.1) ID = ID + MDC
            IF (ID.GT.MDC) ID = ID - MDC
            DTHETA = SPCDIR(ID,1) - THETAW
            COSDIF = SPCDIR(ID,2)*CTW + SPCDIR(ID,3)*STW
            AC2CEN = AC2(ID,IS,IGP)

            SWIND_EXP = 0.
            SWIND_IMP = 0.

            IF ( GROWW(ID,IS) ) THEN
!           *** term A ***
               IF ( SIGMA .GE. ( 0.7 * SIGPKD ) ) THEN
                  ADUM = FACTA * (((WIND10 * COSDIF))*((WIND10 * COSDIF)))**2
                  ADUM = MAX ( 0. , ADUM / SIGTPI )
               ELSE
                  ADUM = 0.
               END IF
!           *** term B; Note that BDUM is multiplied with a factor 5 ***
!           *** as in the DOLPHIN-B model                            ***

               BDUM = MAX( 0., ((WIND10 * CINV) * COSDIF-PWIND(3)))
               BDUM = FACTB * BDUM * 5.
               SWIND_EXP = ADUM + BDUM * AC2CEN

            ELSE IF ( .NOT. GROWW(ID,IS) .AND. AC2CEN .GT. 0. ) THEN

!           *** for no energy dissipation outside the wind field     ***
!           *** TAUINV is set equal zero (as in the DOLPHIN-B model) ***

               IF ( COSDIF .LT. 0. ) THEN
                  TAUINV = 0.
               ELSE
                  TAUINV = ( SIGMA**2 * WIND10 * ABS(COSDIF) ) / &
                     ( PWIND(4) * GRAV * TWOPI**2 )
               ENDIF
               SWIND_EXP = TAUINV * ALIMW(ID,IS)
               SWIND_IMP = TAUINV
               ADUM = ALIMW(ID,IS)
               BDUM = TAUINV
            END IF

            IF ( AICELOC.GT.0. ) THEN
               SWIND_EXP = SWIND_EXP * FACTOR_ON_SIN
               SWIND_IMP = SWIND_IMP * FACTOR_ON_SIN
            ENDIF

!         *** store results in IMATDA and IMATRA ***

            IMATRA(ID,IS) = IMATRA(ID,IS) + SWIND_EXP
            IMATDA(ID,IS) = IMATDA(ID,IS) + SWIND_IMP
            IF (TESTFL) PLWNDS(ID,IS,IPTST) = SWIND_EXP
            IF (TESTFL) PLWNDD(ID,IS,IPTST) = -1.*SWIND_IMP
            GENC0(ID,IS,1) = GENC0(ID,IS,1) + SWIND_EXP
            GENC1(ID,IS,1) = GENC1(ID,IS,1) - SWIND_IMP

!         *** test output ***
!
!         Value of ITEST changed from 10 to 110 to reduce test output     40.13
            IF ( TESTFL .AND. ITEST .GE. 110 ) THEN
               WRITE(PRINTF,"(' WNDPAR: IS ID GROWW ADUM BDUM     :', 2I3,2X,L1,2X,2E12.4)") IS, ID, GROWW(ID,IS), ADUM, BDUM
            END IF
         ENDDO
      ENDDO
   END IF

!     *** test output ***
!
!     Value of ITEST changed from 10 to 60 to reduce test output          40.13
   IF ( TESTFL .AND. ITEST .GE. 60 ) THEN
      WRITE(PRINTF,*)
      WRITE(PRINTF,"(' WNDPAR : IDWMIN IDWMAX     :',2I5)") WINDOW%IDWMIN, WINDOW%IDWMAX
      WRITE(PRINTF,"(' WNDPAR : Tw U10 Spk Spk,d   :',4E12.4)") THETAW,WIND10,SIGPK,SIGPKD
      WRITE(PRINTF,"(' WNDPAR: ETOW EDML ALPM ALPMD:',4E12.4)") ETOTW, EDML, ALPM, ALPMD
   ENDIF

   RETURN
!     end of subroutine WNDPAR
end subroutine WNDPAR

!****************************************************************

SUBROUTINE WINDP1 (WIND10, THETAW, WINDOW, FPM, UFRIC, WX2, WY2, ANYWND, SPCDIR, UX2, UY2, SPCSIG, &
      AC2, GENC0, KWAVE, IGP, icmax, TESTFL, RDFSIN)

!****************************************************************

   USE swan_service_interfaces, ONLY: STRACE
   USE swan_diagnostics_level
   USE swan_io_units
   USE swan_input_grids
   USE swan_stencil, ONLY: MICMAX
   USE swan_physics_selection
   USE swan_physical_settings
   USE swan_computational_grid
   USE swan_spectral_grid
   USE swan_math_constants
   USE SDSBABANIN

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
!     30.82: IJsbrand Haagsma
!     32.06: Roeland Ris
!     40.00: Nico Booij (Nonstationary boundary conditions)
!     40.41: Marcel Zijlema
!     41.20: Casey Dietrich
!     41.33: Marcel Zijlema
!
!  1. Updates
!
!     20.64,        : limited sector is now taken into account
!                     argument SPCDIR is added
!     30.70, Feb. 98: relative wind velocity is determined
!                     arguments UX2, UY2, SPCSIG added
!                     full common introduced
!     40.00, July 98: argument list changed: KCGRD removed
!     30.82, Oct. 98: Updated description of several variables
!     32.06, June 99: Reformulation of wind speed in terms of friction
!                     velocity for first and second generation
!     40.41, Oct. 04: common blocks replaced by modules, include files removed
!     41.20, Jun. 10: use ADCIRC's new sector-based wind drag
!     41.33, Mar. 12: extension drag coefficient based on 2nd order polynomial
!     41.33, Aug. 12: extension drag coefficient based on cross swell
!
!  2. Purpose
!
!        Computation of parameters derived from the wind for several
!        subroutines such as :
!                              SWIND1, SWIND2 SWIND3
!                              CUTOFF
!
!        Output of this subroutine :
!
!        WIND10 , THETAW, IDWMIN, IDWMAX , UFRIC, FPM
!
!     3. METHOD
!
!     a. For SWIND1 and SWIND2 :
!
!        SIGMA_FPM = 0.13 * GRAV * 2 * PI / WIND10
!
!     b. For SWIND3 (wind input according to Snyder (1981) ***
!
!       - wind friction velocity according to Wu (1982):
!          *                                                 -3
!         U  =  UFRIC = wind10 sqrt( (0.8 + 0.065 wind10 ) 10  )
!
!     c. For SWIND4 (wind input according to Janssen 1991)
!
!       - wind friction velocity:
!
!          UFRIC = sqrt ( CDRAG) * U10
!
!          for U10 < 7.5 m/s  ->  CDRAG = 1.2873.e-3
!
!          else wind friction velocity according to Wu (1982):
!
!          *                                                 -3
!         U  =  UFRIC = wind10 sqrt( (0.8 + 0.065 wind10 ) 10  )
!
!     d.
!        The Pierson Moskowitz radian frequency for a fully developed
!        sea state spectrum for all third generation wind input
!        models is equal to:
!
!                        grav
!        SIGMA_FPM  =  ---------
!                      28 UFRIC
!        -----------------------------------------------------------
!
!  4. Argument variables
!
! i   SPCDIR: (*,1); spectral directions (radians)                        30.82
!             (*,2); cosine of spectral directions                        30.82
!             (*,3); sine of spectral directions                          30.82
!             (*,4); cosine^2 of spectral directions                      30.82
!             (*,5); cosine*sine of spectral directions                   30.82
!             (*,6); sine^2 of spectral directions                        30.82
! i   SPCSIG: Relative frequencies in computational domain in sigma-space

!     TESTFL : whether the grid point is a test point
   LOGICAL, INTENT(IN) :: TESTFL
!     RDFSIN : reduction factor per frequency for the ST6 wind input of
!              the thread that calls, for SURF_ROUGH_ECMWF
   REAL, INTENT(IN) :: RDFSIN(MSC+100)
   TYPE(spectral_window_t) :: WINDOW
   INTEGER, INTENT(IN) :: IGP
!  Stencil width passed explicitly by the solver; forwarded to the drag law.
   INTEGER, INTENT(IN) :: icmax
   REAL    SPCDIR(MDC,6)
   REAL    SPCSIG(MSC)

!        WINDOW           Spectral window of the grid point; WINDP1 sets
!                         its minimum and maximum counter for the spectral
!                         wind direction (IDWMIN, IDWMAX)
!        IX               Counter of gridpoints in x-direction
!        IY               Counter of gridpoints in y-direction
!        MXC              Maximum counter of gridppoints in x-direction
!        MYC              Maximum counter of gridppoints in y-direction
!        IGP     int, i   Grid address of the point being computed
!                         (KCGRD(1) in upstream)
!        KCGRD   int, i   Point index for grid point                      30.21
!        MCGRD   int, i   Maximum counter of gridpoints in space          30.21
!        ICMAX   int, i   Maximum counter for the points of the molecule  30.21
!
!        REALS:
!        ---------
!
!        PI          (3,14)
!        GRAV        Gravitational acceleration
!        THETAW      Mean direction of the relative wind vector
!        WIND10      Velocity of the relative wind vector
!        U10         wind velocity from SWANPREn
!        WDIC        mean wind direction from SWANPREn
!        FPM         PM frequency
!        UFRIC       Wind friction velocity
!
!        one and more dimensional arrays:
!        ---------------------------------
!        WX2,WY2     2D   Wind velocity array relative to a current
!        PWIND       1D   coefficients for wind expressions
!        ANYWND      1D   Indicator if wind input has to be taken into
!                         account for a bin
!
!  7. Common blocks used
!
!
!     5. SUBROUTINES CALLING
!
!        SWOMPU
!
!     6. SUBROUTINES USED
!
!        NONE
!
!     7. ERROR MESSAGES
!
!        ---
!
!     8. REMARKS
!
!
!     9. STRUCTURE
!
!     ------------------------------------------------------------
!     If constant wind then
!       set parameters WIND10 and WDIC equal U10 and WDIC
!     else compute
!       wind velocity and mean wind direction
!     ----------------------------------------------------------
!     compute the minimum and maximum counters for wind source term
!     for which the wid input is active
!     compute the Pierson Moskowitz frequency for IWIND = 1, 2
!     compute the wind friction velocity and PM freq. for IWIND = 3
!     ------------------------------------------------------------
!     End of the subroutine WINDP1
!     ------------------------------------------------------------
!
!     10. SOURCE
!
!************************************************************************

   INTEGER, SAVE :: IENT = 0
   INTEGER      ID    ,IDDUM, IS

   REAL         WIND10 ,THETAW , &
      UFRIC  ,FPM    ,CDRAG  ,SDMEAN

   REAL :: UTL, UTL1, UTL2
   REAL, PARAMETER :: UREF=31.5, PP=0.55, QQ=2.97, RR=-1.49
   REAL, PARAMETER :: UREF1=27.5, NA=1.05, NB=1.25, NC=1.4
   REAL, PARAMETER :: CA=0.7, CB=1.1, CC=6., NSL1=30., NSH1=80., CS=50.
   REAL, PARAMETER :: UREF2=54., ND=2.3, NE=10., CD=8.2, CE=2.5
   REAL, PARAMETER :: NSL2=45., NSH2=55.
   REAL         A, B, C, D, E
   REAL         ETOTS ,EEX   ,EEY   , EAD   ,SIGMA1, &
      COSDIR,SINDIR,DETOT , FAC   ,DSPR

   REAL         WX2(MCGRD)   , &
      WY2(MCGRD)   , &
      UX2(MCGRD)   , &
      UY2(MCGRD)
   REAL         AC2(MDC,MSC,MCGRD)
   REAL         KWAVE(MSC,MICMAX)
   REAL         GENC0(MDC,MSC,MGENR)

   LOGICAL      ANYWND(MDC)

   REAL         AWX, AWY, RWX, RWY
   IF (LTRACE) CALL STRACE (IENT,'WINDP1')

!     compute absolute wind velocity                                      30.70
   IF (VARWI) THEN
      AWX = WX2(IGP)
      AWY = WY2(IGP)
   ELSE
      AWX = U10 * COS(WDIC)
      AWY = U10 * SIN(WDIC)
   ENDIF
!     compute relative wind velocity                                      30.70
   IF (ICUR.EQ.0) THEN
      RWX = AWX
      RWY = AWY
   ELSE
      RWX = AWX - UX2(IGP)
      RWY = AWY - UY2(IGP)
   ENDIF
!     compute absolute value of relative wind velocity                    30.70
   WIND10 = SQRT(RWX**2+RWY**2)
   IF (WIND10.GT.0.) THEN
      THETAW = ATAN2 (RWY,RWX)
      THETAW = MOD ( (THETAW + PI2) , PI2 )
   ELSE
      THETAW = 0.
   ENDIF

!     *** compute the minimum and maximum counter for the active  ***
!     *** wind field :                                            ***
!     ***                                   .                     ***
!     *** IDWMAX =135 degrees             .<--mean wind direction ***
!     ***              \ o o o | o o o  .     (THETAW)            ***
!     ***                \ o o | o o  .  o                        ***
!     ***                  \ o | o  .  o o                        ***
!     ***                    \ |  .  o o o                        ***
!     ***      ----------------\--------------------              ***
!     ***                      | \ o o o o                        ***
!     ***                      |   \ o o o                        ***
!     ***                      |     \ o o                        ***
!     ***                             IDWMIN = 325 degrees        ***
!     ***                                                         ***
!
!     move ThetaW to the right interval, shifting + or - 2*PI             20.64
   SDMEAN = 0.5 * (SPCDIR(1,1) + SPCDIR(MDC,1))
   IF (THETAW .LT. SDMEAN - PI) THETAW = THETAW + 2.*PI
   IF (THETAW .GT. SDMEAN + PI) THETAW = THETAW - 2.*PI

   IF ( (THETAW - 0.5 * PI) .LE. SPCDIR(1,1) ) THEN
      IF ( (THETAW + 1.5 * PI) .GE. SPCDIR(MDC,1) ) THEN
         WINDOW%IDWMIN = 1
      ELSE
         WINDOW%IDWMIN = NINT ( (THETAW + 1.5*PI - SPCDIR(1,1)) / DDIR ) + 1
      ENDIF
   ELSE
      WINDOW%IDWMIN = NINT ( (THETAW - 0.5*PI - SPCDIR(1,1)) / DDIR ) + 1
   END IF

   IF ( (THETAW + 0.5 * PI) .GE. SPCDIR(MDC,1) ) THEN
      IF ( (THETAW - 1.5 * PI) .LE. SPCDIR(1,1) ) THEN
         WINDOW%IDWMAX = MDC
      ELSE
         WINDOW%IDWMAX = NINT ( (THETAW - 1.5 * PI - SPCDIR(1,1)) / DDIR ) + 1
      ENDIF
   ELSE
      WINDOW%IDWMAX = NINT ( (THETAW + 0.5 * PI - SPCDIR(1,1)) / DDIR ) + 1
   ENDIF

   IF ( WINDOW%IDWMIN .GT. WINDOW%IDWMAX) WINDOW%IDWMAX = MDC + WINDOW%IDWMAX

!     *** determine for which bin the wind input is active ***
!     *** initialize array for active wind input           ***

   DO ID = 1, MDC
      ANYWND(ID) = .FALSE.
   ENDDO

   IF ( TESTFL .AND. ITEST .GE. 30 ) THEN
      WRITE(PRINTF,"(' WINDP1: IDWMIN IDWMAX :',2I15)") WINDOW%IDWMIN, WINDOW%IDWMAX
   ENDIF

   DO IDDUM = WINDOW%IDWMIN , WINDOW%IDWMAX
      ID = MOD ( IDDUM - 1 + MDC, MDC ) + 1
      ANYWND(ID) = .TRUE.

      IF ( TESTFL .AND. ITEST .GE. 40 ) THEN
         WRITE(PRINTF,"(' WINDP1: IDDUM ID ANYWND :',2I5,L4)") IDDUM, ID, ANYWND(ID)
      ENDIF

   ENDDO

!     --- determine directional spreading for cross swell

   IF ( IDRAG.EQ.3 ) THEN
      EEX   = 0.
      EEY   = 0.
      ETOTS = 0.
!     The fallback loop below walks AC2(ID,IS,IGP) with ID on the outside,
!     which steps through memory at stride MDC. Swapping the loops lets us
!     accumulate EAD_V(1:MDC) at unit stride in SIMD before reducing to
!     ETOTS, EEX and EEY.
      IF (MDC.LE.256) THEN
         BLOCK
            REAL :: EAD_V(256), SIG2
            EAD_V(1:MDC) = 0.
            DO IS = 1, MSC
               SIG2 = SPCSIG(IS) * SPCSIG(IS)
               !$OMP SIMD
               DO ID = 1, MDC
                  EAD_V(ID) = EAD_V(ID) + SIG2 * AC2(ID,IS,IGP)
               END DO
            END DO
            DO ID = 1, MDC
               ETOTS = ETOTS + EAD_V(ID)
               EEX   = EEX + EAD_V(ID) * SPCDIR(ID,2)
               EEY   = EEY + EAD_V(ID) * SPCDIR(ID,3)
            END DO
         END BLOCK
      ELSE
         DO ID = 1, MDC
            EAD = 0.
            DO IS = 1, MSC
               SIGMA1 = SPCSIG(IS)
               DETOT  = SIGMA1**2 * AC2(ID,IS,IGP)
               EAD    = EAD + DETOT
            ENDDO
            ETOTS = ETOTS + EAD
            EEX   = EEX + EAD * SPCDIR(ID,2)
            EEY   = EEY + EAD * SPCDIR(ID,3)
         ENDDO
      END IF
      IF ( ETOTS.GT.0. ) THEN
         COSDIR = EEX / ETOTS
         SINDIR = EEY / ETOTS
         FAC    = MIN( 1., SQRT(COSDIR**2+SINDIR**2) )
         DSPR   = SQRT(2.-2.*FAC)
      ELSE
         DSPR   = 0.
      ENDIF
      DSPR = DSPR * 180. / PI
   ENDIF

!     *** compute the Pierson Moskowitz frequency ***

   IF ( IWIND .EQ. 1 .OR. IWIND .EQ. 2 ) THEN

!       *** first and second generation wind wave model ***

      IF ( WIND10 .LT. PWIND(12) ) WIND10 = PWIND(12)
      FPM = 2. * PI * PWIND(13) * GRAV / WIND10

!       *** determine U friction in case predictor is obtained ***
!       *** with second genaration wave model                  ***

      IF ( IDRAG.EQ.1 ) THEN
!          Wu (1982) drag formulation
         IF ( WIND10 .GT. 7.5 ) THEN
            CDRAG = ( 0.8 + 0.065 * WIND10 ) * 0.001
            CDRAG = MIN ( CDCAP, CDRAG )
         ELSE
            CDRAG = 0.0012875
         ENDIF
      ELSE IF ( IDRAG.EQ.2 ) THEN
!          Zijlema et al (2012) drag formulation
         UTL   = WIND10/UREF
         CDRAG = ( PP + QQ*UTL + RR*UTL*UTL ) * 0.001
         CDRAG = MIN ( CDCAP, CDRAG )
      ELSE IF ( IDRAG.EQ.3 ) THEN
!          drag based on swell
         UTL1  = WIND10/UREF1
         UTL2  = WIND10/UREF2

         IF ( DSPR.NE.CS ) THEN
!             no swell, opposing or following swell
            A = NA
            B = NB
            C = NC
            D = ND
            E = NE
            IF ( DSPR.GT.NSL1 .AND. DSPR.LT.CS ) THEN
               FAC = (DSPR-NSL1) / (CS-NSL1)
               A = A + FAC * (CA-NA)
               B = B + FAC * (CB-NB)
               C = C + FAC * (CC-NC)
               IF ( DSPR.GT.NSL2 ) THEN
                  FAC = (DSPR-NSL2) / (CS-NSL2)
                  D = D + FAC * (CD-ND)
                  E = E + FAC * (CE-NE)
               ENDIF
            ELSE IF ( DSPR.GT.CS .AND. DSPR.LT.NSH1 ) THEN
               FAC = (DSPR-NSH1) / (CS-NSH1)
               A = A + FAC * (CA-NA)
               B = B + FAC * (CB-NB)
               C = C + FAC * (CC-NC)
               IF ( DSPR.LT.NSH2 ) THEN
                  FAC = (DSPR-NSH2) / (CS-NSH2)
                  D = D + FAC * (CD-ND)
                  E = E + FAC * (CE-NE)
               ENDIF
            ENDIF
         ELSE
!             cross swell
            A = CA
            B = CB
            C = CC
            D = CD
            E = CE
         ENDIF

         CDRAG = MIN ( A+B*UTL1**C, D*(1-UTL2**E) )
         CDRAG = MAX ( 0.7  , CDRAG )
         CDRAG = CDRAG * 0.001
         CDRAG = MIN ( CDCAP, CDRAG )
      ELSE
!          the drag formulations of ST6 (IDRAG 4 to 6) have no first or
!          second generation form; they only reach this point in the first
!          guess of a stationary run, which uses the second generation
!          model; use Wu (1982), the default drag, for that guess
         IF ( WIND10 .GT. 7.5 ) THEN
            CDRAG = ( 0.8 + 0.065 * WIND10 ) * 0.001
            CDRAG = MIN ( CDCAP, CDRAG )
         ELSE
            CDRAG = 0.0012875
         ENDIF
      ENDIF

      UFRIC = SQRT ( CDRAG ) * WIND10

!     Reformulation of the wind speed in terms of friction velocity.      32.06
!     This formulation is based on Bouws (1986) and described in Delft    32.06
!     Hydraulics report H3515 (1999)                                      32.06

      WIND10 = WIND10 * SQRT(((0.8 + 0.065 * WIND10) * 0.001) / &
         ((0.8 + 0.065 * 15.   ) * 0.001))

   ELSE IF (IWIND .GE. 3 ) THEN

!       *** Calculate the wind friction velocity  ***
!       *** based on wind drag formulation        ***
!       *** apply cd-cap if appropriate           ***

      IF ( IDRAG.EQ.1 ) THEN
!          Wu (1982) drag formulation
         IF ( WIND10 .GT. 7.5 ) THEN
            CDRAG = ( 0.8 + 0.065 * WIND10 ) * 0.001
            CDRAG = MIN ( CDCAP, CDRAG )
!            this call is deprecated
         ELSE
            CDRAG = 0.0012875
         ENDIF
         UFRIC = SQRT ( CDRAG ) * WIND10
      ELSE IF ( IDRAG.EQ.2 ) THEN
!          Zijlema et al (2012) drag formulation
         UTL   = WIND10/UREF
         CDRAG = ( PP + QQ*UTL + RR*UTL*UTL ) * 0.001
         CDRAG = MIN ( CDCAP, CDRAG )
         IF ( WIND10 .GT. 50.7 ) THEN
            UFRIC = 1.9441
         ELSE
            UFRIC = SQRT ( CDRAG ) * WIND10
         ENDIF
      ELSE IF ( IDRAG.EQ.3 ) THEN
!          drag based on swell
         UTL1  = WIND10/UREF1
         UTL2  = WIND10/UREF2

         IF ( DSPR.NE.CS ) THEN
!             no swell, opposing or following swell
            A = NA
            B = NB
            C = NC
            D = ND
            E = NE
            IF ( DSPR.GT.NSL1 .AND. DSPR.LT.CS ) THEN
               FAC = (DSPR-NSL1) / (CS-NSL1)
               A = A + FAC * (CA-NA)
               B = B + FAC * (CB-NB)
               C = C + FAC * (CC-NC)
               IF ( DSPR.GT.NSL2 ) THEN
                  FAC = (DSPR-NSL2) / (CS-NSL2)
                  D = D + FAC * (CD-ND)
                  E = E + FAC * (CE-NE)
               ENDIF
            ELSE IF ( DSPR.GT.CS .AND. DSPR.LT.NSH1 ) THEN
               FAC = (DSPR-NSH1) / (CS-NSH1)
               A = A + FAC * (CA-NA)
               B = B + FAC * (CB-NB)
               C = C + FAC * (CC-NC)
               IF ( DSPR.LT.NSH2 ) THEN
                  FAC = (DSPR-NSH2) / (CS-NSH2)
                  D = D + FAC * (CD-ND)
                  E = E + FAC * (CE-NE)
               ENDIF
            ENDIF
         ELSE
!             cross swell
            A = CA
            B = CB
            C = CC
            D = CD
            E = CE
         ENDIF

         CDRAG = MIN ( A+B*UTL1**C, D*(1-UTL2**E) )
         CDRAG = MAX ( 0.7  , CDRAG )
         CDRAG = CDRAG * 0.001
         CDRAG = MIN ( CDCAP, CDRAG )
         UFRIC = SQRT ( CDRAG ) * WIND10
      ELSE IF (IDRAG.EQ.4) THEN
!          Hwang (2011) drag formulation
!
! Sep 1 2010 : Wu formula replaced with Hwang eq 10.
!              Source Hwang, "A note on the ocean surface roughness spectrum"
!              Successfully tested with Hurricane Frances and Ivan in February 2011.
!              Cap is necessary or CDRAG = 0 when winds reach > or = to 70 m/s.
!              Capped at maximum Ustar for winds greater than 50.33 m/s.
!              Hwang formulation added to wave age calculation on 2/15/11 in swanout1.f.
! Dec 28 2016: CDFAC added to (optionally) counter bias in wind speeds
!            : Important: this is applied *after* the cap on UFRIC

         CDRAG = (-0.016*WIND10**2 + 0.967*WIND10 + 8.058) * 0.0001
         UFRIC = SQRT ( CDRAG ) * WIND10
         IF ( WIND10.GT.50.33 ) UFRIC = 2.02558
         UFRIC = MIN(USCAP,UFRIC) * SQRT(CDFAC)

      ELSE IF (IDRAG.EQ.5) THEN
!          Fan et al (2012) drag formulation
         CALL SURF_ROUGH_FAN (FPI, WIND10, UFRIC, CDRAG)
         FPM = GRAV / ( 28.0 * UFRIC )
      ELSE IF (IDRAG.EQ.6) THEN
!          ECMWF drag formulation
!
!          UFRIC comes in as 1.E-15: SWOMPU sets it just before it calls
!          WINDP1, in upstream as well. SURF_ROUGH_ECMWF then always takes
!          its first branch, the drag that follows from the wind speed
!          alone. Its second branch, which takes the wave stress from GENC0
!          and RDFSIN, is never reached. Those two hold what the previous
!          point of this thread left in them, so they must become values of
!          the point itself before that branch is ever opened.
         CALL SURF_ROUGH_ECMWF(WIND10, UFRIC, GENC0, SPCSIG, &
            KWAVE, CDRAG, icmax, RDFSIN)
      END IF

!       *** adapted wind friction velocity and PM-frequency ***

      IF (IDRAG.LT.5) THEN
         UFRIC = MAX ( 1.E-15 , UFRIC)
         FPM =  GRAV / ( 28.0 * UFRIC )
      END IF

   END IF

!     *** test output ***

   IF ( TESTFL .AND. ITEST .GE. 50 ) THEN
      WRITE(PRINTF,"(' WINDP1:INDEX MDC MCGRD IWND:',4I5)") IGP, MDC, MCGRD, IWIND
      WRITE(PRINTF,"('       : THAW WIND10 WDIC U10 :',4E12.4)") THETAW,WIND10,WDIC,U10
      WRITE(PRINTF,"('       : GRAV PI DDIR VARWI     :',3E12.4,L6)") GRAV, PI, DDIR, VARWI
      WRITE(PRINTF,"('       : IDWMIN IDWMAX FPM UFR:',2I4,2E12.4)") WINDOW%IDWMIN,WINDOW%IDWMAX,FPM, UFRIC
      WRITE(PRINTF,*)
   END IF

   RETURN
!     end of subroutine WINDP1
end subroutine WINDP1

!****************************************************************
!
subroutine WINDP1_SWELL_FAST (WIND10, THETAW, WINDOW, FPM, UFRIC, WX2, WY2, ANYWND, &
      SPCDIR, UX2, UY2, SPCSIG, AC2, IGP, VEC_HIT, SW_NS_VALID, SW_UFRIC_NS, &
      SW_LOG_UTL1, SW_LOG_UTL2, COMPUTE_ACTION_SUM, ACTOT_DSIG)
!
!****************************************************************
!
!     Fast path for WINDP1 when IDRAG=3 (swell-dependent drag), IWIND>=3,
!     not a test point and MDC<=256:
!     - reuses cached wind vector, active direction mask ANYWND, LOG(UTL1/2)
!       and no-swell UFRIC across points sharing (WX, WY, UX, UY);
!     - fuses the directional spreading scan over AC2(:,:,IGP) with the
!       8-partial-sum directional action sum ACTOT_DSIG(1:MSC) that SINTGRL
!       needs immediately afterwards, reading AC2 once instead of twice;
!     - avoids power calls in the no-swell band (DSPR <= 30 or >= 80 deg)
!       and replaces powf with EXP(C * LOG(UTL)) in the transition band.

   USE swan_input_grids
   USE swan_physics_selection
   USE swan_physical_settings
   USE swan_computational_grid
   USE swan_spectral_grid
   USE swan_math_constants

   IMPLICIT NONE(TYPE, EXTERNAL)

   TYPE(spectral_window_t), INTENT(INOUT) :: WINDOW
   INTEGER, INTENT(IN)  :: IGP
   LOGICAL, INTENT(IN)  :: VEC_HIT, COMPUTE_ACTION_SUM
   LOGICAL, INTENT(INOUT) :: SW_NS_VALID
   REAL, INTENT(INOUT)  :: WIND10, THETAW, SW_UFRIC_NS, SW_LOG_UTL1, SW_LOG_UTL2
   REAL, INTENT(OUT)    :: FPM, UFRIC
   REAL, INTENT(IN)     :: WX2(MCGRD), WY2(MCGRD), UX2(MCGRD), UY2(MCGRD)
   REAL, INTENT(IN)     :: SPCDIR(MDC,6), SPCSIG(MSC)
   REAL, INTENT(IN)     :: AC2(MDC,MSC,MCGRD)
   LOGICAL, INTENT(INOUT) :: ANYWND(MDC)
   REAL, INTENT(INOUT), OPTIONAL :: ACTOT_DSIG(MSC)

   REAL, PARAMETER :: UREF1=27.5, NA=1.05, NB=1.25, NC=1.4
   REAL, PARAMETER :: CA=0.7, CB=1.1, CC=6., NSL1=30., NSH1=80., CS=50.
   REAL, PARAMETER :: UREF2=54., ND=2.3, NE=10., CD=8.2, CE=2.5
   REAL, PARAMETER :: NSL2=45., NSH2=55.

   INTEGER :: ID, IS, ID8, HI1, HI2
   REAL    :: AWX, AWY, RWX, RWY, SDMEAN, UTL1, UTL2
   REAL    :: A, B, C, D, E, CDRAG, P1, P2
   REAL    :: ETOTS, EEX, EEY, COSDIR, SINDIR, FAC, DSPR
   REAL    :: EAD_V(256), SIG2, PART(8), V1, V2, V3, V4, V5, V6, V7, V8

   IF (.NOT.VEC_HIT) THEN
      IF (VARWI) THEN
         AWX = WX2(IGP)
         AWY = WY2(IGP)
      ELSE
         AWX = U10 * COS(WDIC)
         AWY = U10 * SIN(WDIC)
      END IF
      IF (ICUR.EQ.0) THEN
         RWX = AWX
         RWY = AWY
      ELSE
         RWX = AWX - UX2(IGP)
         RWY = AWY - UY2(IGP)
      END IF
      WIND10 = SQRT(RWX*RWX + RWY*RWY)
      IF (WIND10.GT.0.) THEN
         THETAW = ATAN2(RWY, RWX)
         THETAW = MOD(THETAW + PI2, PI2)
      ELSE
         THETAW = 0.
      END IF
      SDMEAN = 0.5 * (SPCDIR(1,1) + SPCDIR(MDC,1))
      IF (THETAW.LT.SDMEAN - PI) THETAW = THETAW + PI2
      IF (THETAW.GT.SDMEAN + PI) THETAW = THETAW - PI2

      IF ((THETAW - 0.5*PI).LE.SPCDIR(1,1)) THEN
         IF ((THETAW + 1.5*PI).GE.SPCDIR(MDC,1)) THEN
            WINDOW%IDWMIN = 1
         ELSE
            WINDOW%IDWMIN = NINT((THETAW + 1.5*PI - SPCDIR(1,1)) / DDIR) + 1
         END IF
      ELSE
         WINDOW%IDWMIN = NINT((THETAW - 0.5*PI - SPCDIR(1,1)) / DDIR) + 1
      END IF

      IF ((THETAW + 0.5*PI).GE.SPCDIR(MDC,1)) THEN
         IF ((THETAW - 1.5*PI).LE.SPCDIR(1,1)) THEN
            WINDOW%IDWMAX = MDC
         ELSE
            WINDOW%IDWMAX = NINT((THETAW - 1.5*PI - SPCDIR(1,1)) / DDIR) + 1
         END IF
      ELSE
         WINDOW%IDWMAX = NINT((THETAW + 0.5*PI - SPCDIR(1,1)) / DDIR) + 1
      END IF
      IF (WINDOW%IDWMIN.GT.WINDOW%IDWMAX) WINDOW%IDWMAX = MDC + WINDOW%IDWMAX

      ANYWND(1:MDC) = .FALSE.
      IF (WINDOW%IDWMIN.GE.1 .AND. WINDOW%IDWMAX.LE.2*MDC) THEN
         HI1 = MIN(WINDOW%IDWMAX, MDC)
         DO ID = WINDOW%IDWMIN, HI1
            ANYWND(ID) = .TRUE.
         END DO
         IF (WINDOW%IDWMAX.GT.MDC) THEN
            HI2 = WINDOW%IDWMAX - MDC
            DO ID = 1, HI2
               ANYWND(ID) = .TRUE.
            END DO
         END IF
      ELSE
         DO ID = WINDOW%IDWMIN, WINDOW%IDWMAX
            ANYWND(MOD(ID - 1 + MDC, MDC) + 1) = .TRUE.
         END DO
      END IF

      UTL1 = WIND10 / UREF1
      UTL2 = WIND10 / UREF2
      IF (UTL1.GT.0.) THEN
         SW_LOG_UTL1 = LOG(UTL1)
         SW_LOG_UTL2 = LOG(UTL2)
      ELSE
         SW_LOG_UTL1 = 0.
         SW_LOG_UTL2 = 0.
      END IF
      SW_NS_VALID = .FALSE.
   END IF

   EAD_V(1:MDC) = 0.
   IF (COMPUTE_ACTION_SUM .AND. PRESENT(ACTOT_DSIG)) THEN
      ID8 = 8 * (MDC / 8)
      DO IS = 1, MSC
         SIG2 = SPCSIG(IS) * SPCSIG(IS)
         PART = 0.
         DO ID = 1, ID8, 8
            V1 = AC2(ID,IS,IGP);   V2 = AC2(ID+1,IS,IGP)
            V3 = AC2(ID+2,IS,IGP); V4 = AC2(ID+3,IS,IGP)
            V5 = AC2(ID+4,IS,IGP); V6 = AC2(ID+5,IS,IGP)
            V7 = AC2(ID+6,IS,IGP); V8 = AC2(ID+7,IS,IGP)
            PART(1) = PART(1) + V1; PART(2) = PART(2) + V2
            PART(3) = PART(3) + V3; PART(4) = PART(4) + V4
            PART(5) = PART(5) + V5; PART(6) = PART(6) + V6
            PART(7) = PART(7) + V7; PART(8) = PART(8) + V8
            EAD_V(ID)   = EAD_V(ID)   + SIG2 * V1
            EAD_V(ID+1) = EAD_V(ID+1) + SIG2 * V2
            EAD_V(ID+2) = EAD_V(ID+2) + SIG2 * V3
            EAD_V(ID+3) = EAD_V(ID+3) + SIG2 * V4
            EAD_V(ID+4) = EAD_V(ID+4) + SIG2 * V5
            EAD_V(ID+5) = EAD_V(ID+5) + SIG2 * V6
            EAD_V(ID+6) = EAD_V(ID+6) + SIG2 * V7
            EAD_V(ID+7) = EAD_V(ID+7) + SIG2 * V8
         END DO
         DO ID = ID8 + 1, MDC
            V1 = AC2(ID,IS,IGP)
            PART(ID-ID8) = PART(ID-ID8) + V1
            EAD_V(ID)    = EAD_V(ID) + SIG2 * V1
         END DO
         ACTOT_DSIG(IS) = ((PART(1) + PART(5)) + (PART(2) + PART(6))) + &
            ((PART(3) + PART(7)) + (PART(4) + PART(8)))
      END DO
   ELSE
      DO IS = 1, MSC
         SIG2 = SPCSIG(IS) * SPCSIG(IS)
         !$OMP SIMD
         DO ID = 1, MDC
            EAD_V(ID) = EAD_V(ID) + SIG2 * AC2(ID,IS,IGP)
         END DO
      END DO
   END IF

   ETOTS = 0.
   EEX   = 0.
   EEY   = 0.
   DO ID = 1, MDC
      ETOTS = ETOTS + EAD_V(ID)
      EEX   = EEX + EAD_V(ID) * SPCDIR(ID,2)
      EEY   = EEY + EAD_V(ID) * SPCDIR(ID,3)
   END DO
   IF (ETOTS.GT.0.) THEN
      COSDIR = EEX / ETOTS
      SINDIR = EEY / ETOTS
      FAC    = MIN(1., SQRT(COSDIR*COSDIR + SINDIR*SINDIR))
      DSPR   = SQRT(2. - 2.*FAC) * (180. / PI)
   ELSE
      DSPR   = 0.
   END IF

   IF (WIND10.LE.0.) THEN
      UFRIC = 1.E-15
      FPM   = GRAV / (28.0 * UFRIC)
      RETURN
   END IF

   IF (DSPR.LE.NSL1 .OR. DSPR.GE.NSH1) THEN
      IF (.NOT.SW_NS_VALID) THEN
         P1 = EXP(NC * SW_LOG_UTL1)
         P2 = EXP(NE * SW_LOG_UTL2)
         CDRAG = MIN(NA + NB*P1, ND*(1. - P2))
         CDRAG = MAX(0.7, CDRAG) * 0.001
         CDRAG = MIN(CDCAP, CDRAG)
         SW_UFRIC_NS = MAX(1.E-15, SQRT(CDRAG) * WIND10)
         SW_NS_VALID = .TRUE.
      END IF
      UFRIC = SW_UFRIC_NS
      FPM   = GRAV / (28.0 * UFRIC)
      RETURN
   END IF

   IF (DSPR.NE.CS) THEN
      A = NA; B = NB; C = NC; D = ND; E = NE
      IF (DSPR.LT.CS) THEN
         FAC = (DSPR - NSL1) / (CS - NSL1)
         A = A + FAC * (CA - NA)
         B = B + FAC * (CB - NB)
         C = C + FAC * (CC - NC)
         IF (DSPR.GT.NSL2) THEN
            FAC = (DSPR - NSL2) / (CS - NSL2)
            D = D + FAC * (CD - ND)
            E = E + FAC * (CE - NE)
         END IF
      ELSE
         FAC = (DSPR - NSH1) / (CS - NSH1)
         A = A + FAC * (CA - NA)
         B = B + FAC * (CB - NB)
         C = C + FAC * (CC - NC)
         IF (DSPR.LT.NSH2) THEN
            FAC = (DSPR - NSH2) / (CS - NSH2)
            D = D + FAC * (CD - ND)
            E = E + FAC * (CE - NE)
         END IF
      END IF
   ELSE
      A = CA; B = CB; C = CC; D = CD; E = CE
   END IF

   P1 = EXP(C * SW_LOG_UTL1)
   P2 = EXP(E * SW_LOG_UTL2)
   CDRAG = MIN(A + B*P1, D*(1. - P2))
   CDRAG = MAX(0.7, CDRAG) * 0.001
   CDRAG = MIN(CDCAP, CDRAG)
   UFRIC = MAX(1.E-15, SQRT(CDRAG) * WIND10)
   FPM   = GRAV / (28.0 * UFRIC)

   RETURN
end subroutine WINDP1_SWELL_FAST

!****************************************************************

SUBROUTINE WINDP2 (WINDOW, SIGPKD, FPM, ETOTW, AC2, SPCSIG, WIND10, IGP, TESTFL)

!****************************************************************

   USE swan_service_interfaces, ONLY: STRACE
   USE swan_diagnostics_level
   USE swan_io_units
   USE swan_physics_selection
   USE swan_physical_settings
   USE swan_computational_grid
   USE swan_spectral_grid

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
!     30.70: Nico Booij
!     40.41: Marcel Zijlema
!
!  1. Updates
!
!     20.72, Jan. 96: Integration modified, using FRINTF, FRINTH
!                     and PWTAIL(6)
!     30.72, Feb. 98: Introduced generic names XCGRID, YCGRID and SPCSIG for SWAN
!     30.70, Feb. 98: full common introduced, argument list changed
!                     ISFPM changed (in case of very high value of FPM)
!     40.00, July 98: argument list changed: KCGRD removed
!     40.41, Oct. 04: common blocks replaced by modules, include files removed
!
!  2. Purpose
!
!     Computation of wind sea energy spectrum for the second
!     generation wind growth model. Output of the subroutine
!     is ETOTW (total wind sea energy spectrum)
!
!  3. Method
!
!     Compute the wind sea energy spectrum : ETOTW
!
!             +90  inf
!             |   |
!     ETOTW = |   |        E(s,d) ds dd
!            -90  0.7*FPM
!
!     Compute the total energy density ETOTW for F > 0.7 FPM
!
!          ^  |
!       E()|  |          *
!             |        *   *
!             |              *
!             |       *      | *      / ETOTW(e)
!             |              | o  * /
!             |      *       | o o/o *
!             |              | o o o o o *
!             |     *        | o o o o o o o o*
!            0---------------|---------------------------
!             0          0.7*FPM              SIGMA --> s
!
!                   SIGMA MAX
!                  |
!      ETOTW(d) =  |  E(s,d)ds      ISFPM = FPM
!                 0.7 FPM
!
!      and over the interval +/- 90 degrees (according to
!      the mean wind direction as computed in WINDP1 )
!
!            IDWMAX = "135"
!               o
!      ETOTW =  o  ETOTW(d)dd
!
!         IDWMIN ="325"
!
!
!  4. Argument variables
!
!     SPCSIG: Relative frequencies in computational domain in sigma-space

!     TESTFL : whether the grid point is a test point
   LOGICAL, INTENT(IN) :: TESTFL
   TYPE(spectral_window_t) :: WINDOW

   INTEGER, INTENT(IN) :: IGP
   REAL    SPCSIG(MSC)

!        ISFPM       Counter in point just for the Pierson Moskowitz
!                    frequency
!        WINDOW      Spectral window of the grid point: the minimum and
!                    maximum counter for spectral wind direction
!                    (IDWMIN, IDWMAX)
!        IGP         Grid address of the point being computed
!                    (KCGRD(1) in upstream)
!        IX          Counter of gridpoints in x-direction
!        IY          Counter of gridpoints in y-direction
!        IS          Counter of relative frequency band
!        ID          Counter of directional distribution
!        MXC         Maximum counter of gridppoints in x-direction
!        MYC         Maximum counter of gridppoints in y-direction
!        MSC         Maximum counter of relative frequency
!        MDC         Maximum counter of directional distribution
!
!        REALS:
!        ---------
!
!        DAC2        Difference in action density between two neighbour
!                    points (IS and IS+1)
!        DD          Directional band width
!        DSIG        Distance between FPM and next frequency
!        DUM_DS      Distance betwee the relative frequency and the
!                    next frequency value : LOGSIG(IS+1) - FPM
!        ETOT_       Dummy variables to compute the total energy
!        ETOTW       Total energy density over the sea spectrum, i.e.
!                    a > apm and a 180 degrees spectral interval
!        CNETOT      contribution of high frequency tail over the
!                    full spectrum
!        FPM         Pierson Moskowitz frequency
!        SIGFAC      Relative difference between two frequencies
!        THETAW      Mean direction of the relative wind vector
!        WIND10      Velocity of the relative wind vector
!
!        one and more dimensional arrays:
!        ---------------------------------
!        AC2       4D    Action density as function of D,S,X,Y and T
!
!  7. Common blocks used
!
!
!     5. SUBROUTINES CALLING
!
!        SWOMPU, SOURCE
!
!     6. SUBROUTINES USED
!
!        NONE
!
!     7. ERROR MESSAGES
!
!        ---
!
!     8. REMARKS
!
!
!     9. STRUCTURE
!
!     ------------------------------------------------------------
!     Determine the counter for the FPM frequency
!     integrate the wind sea energy spectrum
!     add the energy of the high frequency tail to the spectrum
!     ------------------------------------------------------------
!
!     10. SOURCE
!
!************************************************************************

   INTEGER :: IDDUM, ID, IS, ISFPM

   REAL     ETOTW, FPM, SIG, ATOTD, FACINT, SIGPKD, WIND10

   REAL     AC2(MDC,MSC,MCGRD)
   INTEGER, SAVE :: IENT = 0

   IF (LTRACE) CALL STRACE (IENT,'WINDP2')

!     *** compute wind sea energy spectrum for IS > 0.7 FPM       ***
!     *** minimum FPM is equal : 2 * pi * 0.13 * grav / pwind(12) ***
!     *** is equal 8 rad/s = 1.27 Hz                              ***

   ISFPM = MSC
   FACINT = 0.
   DO IS = 1, MSC
      SIG = SPCSIG(IS)
      IF (FRINTH * SIG .GT. (0.7 * FPM) ) THEN
         ISFPM =  IS
         FACINT = (FRINTH - 0.7*FPM/SIG) / (FRINTH - 1./FRINTH)
         EXIT
      END IF
   ENDDO

!     *** calculate the energy in the wind sea part of the spectrum ***
!     *** from ISFPM.                                               ***

   ETOTW = 0.
   DO IS = ISFPM, MSC
      SIG = SPCSIG(IS)
      ATOTD = 0.
!     ID follows IDDUM around the circle without an integer division per
!     bin: the same directions as MOD(IDDUM-1+MDC,MDC)+1, in the same order
      ID = MOD ( WINDOW%IDWMIN - 2 + MDC, MDC ) + 1
      DO IDDUM = WINDOW%IDWMIN, WINDOW%IDWMAX
         ID = ID + 1
         IF (ID.GT.MDC) ID = 1
         ATOTD = ATOTD + AC2(ID,IS,IGP)
      ENDDO
      IF (IS.EQ.ISFPM) THEN
         ETOTW = ETOTW + FACINT * FRINTF * SIG**2 * DDIR * ATOTD
      ELSE
         ETOTW = ETOTW + FRINTF * SIG**2 * DDIR * ATOTD
      ENDIF
   ENDDO
!     add high-frequency tail:
   ETOTW = ETOTW + PWTAIL(6) * SIG**2 * DDIR * ATOTD

!     *** test output ***

   IF ( TESTFL .AND. ITEST .GE. 70 ) THEN
      WRITE(PRINTF,*)
      WRITE(PRINTF,"(' WINDP2: IWND IDWMIN IDWMAX ISFPM ETOTW:',4I6,1X,E12.4)") IWIND,WINDOW%IDWMIN,WINDOW%IDWMAX, ISFPM, ETOTW
   END IF

   RETURN
!     end of subroutine WINDP2
end subroutine WINDP2

!********************************************************************

SUBROUTINE WINDP3 (WINDOW, ALIMW, AC2, GROWW, IGP, TESTFL)

!****************************************************************

   USE swan_service_interfaces, ONLY: STRACE
   USE swan_computational_grid
   USE swan_spectral_grid
   USE swan_diagnostics_level
   USE swan_io_units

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
!
!     2. PURPOSE
!
!        Reduce the energy density in spectral direction direct after
!        solving the tri-diagonal matrix if the energy density level is
!        larger then the upper bound limit given by a Pierson Moskowitz
!        spectrum. This is only carried out if a particular wave
!        component is 'growing'.
!
!        If the energy density in a bin is larger than the upper bound
!        limit (for instance when crossing wind seas are present) then
!        the energy density level is a lower limit.
!
!     3. METHOD
!
!        The upper bound limit is given by:
!
!                       2                  -4
!               ALPHA  g              sigma     2     2
!    A(s,t) = ----------- exp ( -5/4 (----)   ) --- cos ( d - dw )
!               sigma^6                FPM       pi
!
!         in which ALPHA is wind sea dependent (see subroutine
!         SWIND2) :
!
!                      /                                 C60   \
!                     |                / E_windsea g^2 \        |
!         ALPHA = MIN | 0.0081 ,  C50 |  ------------   |       |
!                      \               \    U_10^4     /        /
!
!
!     4. PARAMETERLIST
!
!        INTEGERS :
!        ----------
!        IX IY            Grid point in geographical space
!        MDC ,MSC         Counters in spectral space
!        ISSTOP           Maximum frequency that fall within a sweep
!
!        ARRAYS:
!        -------
!        AC2      4D      Action density as funciton of x,y,s,t
!        ALIMW    2D      Contains the action density upper bound
!                         limit regardind spectral action density per
!                         spectral bin (A(s,t))
!        GROWW    2D      Logical array which determines is there is
!                         a) generation  ( E < E_lim -> .TRUE.  ) or
!                         b) dissipation ( E > E_lim -> .FALSE. )
!        IDCMIN   1D      Frequency dependent minimum counter
!        IDCMAX   1D      Frequency dependent minimum counter
!
!     5. SUBROUTINES CALLING
!
!        SWOMPU
!
!     6. SUBROUTINES USED
!
!        NONE
!
!     7. Common blocks used
!
!
!     8. REMARKS
!
!
!     9. STRUCTURE
!
!   ------------------------------------------------------------
!   For every spectral bin
!     If wave input for a bin is true (GROWW(ID,IS) = .TRUE.) and
!        if wave action is larger then maximum then reduce
!        wave action to limit its value to upper boundary limit
!     else if no growth (see subroutine SWIND1 and SWIND2), check
!       if the energy density level in the wind sea part
!       of the spectrum is lower than upper bound limit. If so
!       set energy level equal to upper bound limit
!     endif
!   ------------------------------------------------------------
!   End of the subroutine WINDP3
!   ------------------------------------------------------------
!
!     10. SOURCE
!
!************************************************************************

!     TESTFL : whether the grid point is a test point
   LOGICAL, INTENT(IN) :: TESTFL
   TYPE(spectral_window_t) :: WINDOW

   INTEGER, INTENT(IN) :: IGP
   INTEGER, SAVE :: IENT = 0
   INTEGER :: IS, ID, IDDUM

   REAL        AC2CEN

   REAL        AC2(MDC,MSC,MCGRD)    , &
      ALIMW(MDC,MSC)

   LOGICAL     GROWW(MDC,MSC)

   IF (LTRACE) CALL STRACE (IENT,'WINDP3')

!     *** limit the action density spectrum ***

   DO IS = 1, WINDOW%ISSTOP
      DO IDDUM = WINDOW%IDCMIN(IS) , WINDOW%IDCMAX(IS)
         ID = IDDUM
         IF (ID.LT.1) ID = ID + MDC
         IF (ID.GT.MDC) ID = ID - MDC
         AC2CEN = AC2(ID,IS,IGP)
         IF ( GROWW(ID,IS) .AND. AC2CEN .GT. ALIMW(ID,IS) ) &
            AC2(ID,IS,IGP) = ALIMW(ID,IS)
         IF ( .NOT. GROWW(ID,IS) .AND. AC2CEN .LT. ALIMW(ID,IS) ) &
            AC2(ID,IS,IGP) = ALIMW(ID,IS)

         IF (TESTFL .AND. ITEST .GE. 50) THEN
            WRITE(PRINTF,"(' WINDP3 : IS ID GROWW AC2CEN ALIM:',2I4,L4,2E12.4)") IS,ID,GROWW(ID,IS),AC2CEN,ALIMW(ID,IS)
         END IF

      ENDDO
   ENDDO

!     *** test output ***

   IF (TESTFL .AND. ITEST .GE. 50) THEN
      WRITE(PRINTF,"(' WINDP3 : POINT ISSTOP MSC MDC MCGRD :',5I5)") IGP,WINDOW%ISSTOP,MSC,MDC,MCGRD
   END IF

   RETURN
!     end of subroutine WINDP3
end subroutine WINDP3

!****************************************************************

SUBROUTINE SWIND0 (WINDOW, SPCSIG, THETAW, ANYWND, UFRIC, FPM, PLWNDS, IMATRA, SPCDIR, GENC0, KWAVE, AICELOC, IGP, TESTFL, IPTST)

!****************************************************************

   USE swan_service_interfaces, ONLY: STRACE
   USE swan_stencil, ONLY: MICMAX
   USE swan_physics_selection
   USE swan_physical_settings
   USE swan_spectral_grid
   USE swan_math_constants
   USE swan_test_output
   USE swan_diagnostics_level
   USE swan_io_units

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
!     30.82: IJsbrand Haagsma
!     40.41: Marcel Zijlema
!     40.85: Marcel Zijlema
!     41.75: Erick Rogers
!
!  1. Updates
!
!     30.72, Feb. 98: Introduced generic names XCGRID, YCGRID and SPCSIG for SWAN
!     30.82, Oct. 98: Updated description of several variables
!     40.41, Aug. 04: COS(THETA-THETAW) replaced by sumrule to make it cheaper
!     40.41, Oct. 04: common blocks replaced by modules, include files removed
!     40.85, Aug. 08: store wind input for output purposes
!     41.75, Jan. 19: adding sea ice
!
!  2. PURPOSE
!
!     Computation of the source term for the wind input for a
!     third generation wind growth model:
!
!     1)  Linear wind input term according to Cavaleri and
!         Malanotte-Rizzoli (1981)
!
!  3. METHOD
!
!     To ensure wave growth when no wave energy is present in the
!     numerical model a linear growth term is used (see
!     Cavaleri and Malanotte-Rizzoli 1981). Contributions for
!     frequencies lower then FPM have been eliminated buy aa filter :
!
!                  -3
!            1.5*10      *                       4      sigma -4
!  A = Sin = ------- { U  max[0, (cos(d - dw )] } exp{-(-----)  } / Jac
!               2                                        FPM
!              g
!
!        With Jac = Jacobian =  2 pi sigma
!
!        The Pierson Moskowitz radian frequency for a fully developed
!        sea state spectrum is as follows (computed in WINDP2 :
!
!                1       g
!        FPM  = ---- ---------  * 2 pi
!               2 pi  28 UFRIC
!
!
!  4. Argument variables
!
! i   SPCDIR: (*,1); spectral directions (radians)                        30.82
!             (*,2); cosine of spectral directions                        30.82
!             (*,3); sine of spectral directions                          30.82
!             (*,4); cosine^2 of spectral directions                      30.82
!             (*,5); cosine*sine of spectral directions                   30.82
!             (*,6); sine^2 of spectral directions                        30.82
! i   SPCSIG: Relative frequencies in computational domain in sigma-space

!     TESTFL : whether the grid point is a test point
!     IPTST  : sequence number of that test point
   LOGICAL, INTENT(IN) :: TESTFL
   INTEGER, INTENT(IN) :: IPTST
   TYPE(spectral_window_t) :: WINDOW
   INTEGER, INTENT(IN) :: IGP
   REAL    SPCDIR(MDC,6)
   REAL    SPCSIG(MSC)

!        IDWMIN      Minimum counter for spectral wind direction
!        IDWMAX      Maximum counter for spectral wind direction
!        IGP         Grid address of the point being computed
!                    (KCGRD(1) in upstream)
!        IS          Counter of relative frequency band
!        ID          Counter of directional distribution
!        MSC         Maximum counter of relative frequency
!        MDC         Maximum counter of directional distribution
!
!        REALS:
!        ---------
!        FPM         Pierson Moskowitz frequecy (WAM)
!        GRAV        Gravitatiuonal acceleration
!        SWINEO      Coefficient stored in IMATRA
!        THETA       Spectral direction
!        THETAW      Mean direction of the relative wind vector
!        UFRIC       Wind friction velocity
!        AICELOC     Local ice fraction
!
!        one and more dimensional arrays:
!        ---------------------------------
!        IMATRA    2D    Coefficients of right hand side of matrix
!        ANYWND    1D    Determines the number of directional bins
!                        that fall within the wind sea part of the
!                        spectrum ( thetaw +- 90 degrees)
!        WINDOW          Spectral window of the grid point: the maximum
!                        frequency counter in this sweep (ISSTOP) and the
!                        frequency dependent directional counters
!                        (IDCMIN, IDCMAX)
!
!  7. Common blocks used
!
!
!     5. SUBROUTINES CALLING
!
!        SOURCE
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
! E. Rogers, May 16 2012: I have noticed that for computations beyond 1 Hz,
! the stress contribution from this term could be quite large. This is because
! 1) it is a linear term, so the smallness of E(f) in the tail does not make Sin(f) smaller
! 2) the linear term is flat, plotted as a function of frequency
! 3) the stress contribution is something like tau(f)=integral of Sin(f) / C df , so tau
!    increases with frequency
! And some other remarks:
! 1) Equation (5) in Cavaleri and Rizzoli (JGR 1981) does not make sense to me:
!    the units in particular do not seem correct.
! 2) I cannot see how equation (4) in Cavaleri and Rizzoli (JGR 1981) follows from
!    his source material. In particular, where does the "80" come from? There
!    appears to be at least one step missing in getting from Luigi's source material
!    to his equation (4).
! 3) I cannot see how eq (5) in Tolman (JPO 1992) follows from his source material
!    which is Luigi's paper. Again, there appears to be at least one step missing,
!    this time in getting from Luigi's eq (5) to Tolman's eq (10).
! 4) In particular, Luigi's eq (5) is proportional to (sigma)/(g^2*k^2), which is
!    for deep water sigma^-3. This dependency is completely missing in Tolman's eq (10)!
!
! ....so what to do?
! I don't want to make drastic changes to this formulation without knowing more about the
! highly suspicious genesis of the formulation, even though I have a strong feeling now
! that it is wrong. So, for now, I'll just apply the sigma^-3 drop-off for frequencies
! beyond 1 Hz. Thus, it won't affect most simulations, which stop at 1 Hz.
! Source for the sigma^-3 drop-off: Luigi eq (5)
! Source for the 1 Hz application/bending point: mostly arbitrary, intended to have
!   zero effect on typical simulations (which stop at 1 Hz)
! Alternate bending point: fpm, though this would have a much more noticeable effect on
!   typical simulations.
!
!     Regarding ICEWIND variable :
!        factor_on_Sin=(1-aice*(1-icewind))    (1)
!        This can be re-written as :
!        factor_on_Sin=awater+aice*icewind     (2)
!        where a_water is open water fraction and a_water+aice==1.0 by definition
!
!     9. STRUCTURE
!
!   ------------------------------------------------------------
!   For every spectral bin that faal witin the sweep considered:
!     compute the source term Sinl and store the results in array
!   --------------------------------------------------------------
!   End of the subroutine SWIND0
!   --------------------------------------------------------------
!
!     10. SOURCE
!
!************************************************************************

   INTEGER, SAVE :: IENT = 0
   INTEGER :: IDDUM, ID, IS

   REAL     FPM     ,UFRIC   ,THETA   ,THETAW  , &
      SWINEA  ,SIGMA   ,TEMP1   ,TEMP2   , &
      CTW     ,STW     ,COSDIF  , &
      TEMP3   ,FILTER  ,ARGU    ,REDUC   ,FREQ1
   REAL     TAUX    ,TAUY    ,CINV2   ,CTH     ,STH
   REAL, INTENT(IN) :: AICELOC

   REAL    IMATRA(MDC,MSC)      , &
      PLWNDS(MDC,MSC,NPTST)
   REAL    GENC0(MDC,MSC,MGENR)
   REAL    KWAVE(MSC,MICMAX)
   REAL    FACTOR_ON_SIN ! See remarks.

   LOGICAL ANYWND(MDC)

   IF (LTRACE) CALL STRACE (IENT,'SWIND0')

!     *** calculate linear wind input term ***

   CTW = COS(THETAW)
   STW = SIN(THETAW)
   FPM =  GRAV / ( 28.0 * UFRIC )
   TEMP1 = PWIND(31) / ( GRAV**2 * 2. * PI )
   IF ( AICELOC.GT.0. ) THEN
      FACTOR_ON_SIN = (1.-AICELOC*(1.-ICEWIND))
      TEMP1 = TEMP1 * FACTOR_ON_SIN
   ENDIF
   DO IS = 1, WINDOW%ISSTOP
      SIGMA  = SPCSIG(IS)

!       ****            ARGU   =  FPM / SIGMA                     ***
!       **** the value of ARGU was change for MIN () because for  ***
!       **** values of fpm/sigma too small could be some problems ***
!       **** with some computers to handle small numbers          ***
      ARGU   = MIN (2., FPM / SIGMA)
      FILTER = EXP ( - (ARGU*ARGU)**2 )
!       note that SIGMA below is not in eq A-2 of Ris (1997)
!       thus, we are calculating "A/sigma" here, not "A"
      TEMP2  = TEMP1 / SIGMA
      DO IDDUM = WINDOW%IDCMIN(IS), WINDOW%IDCMAX(IS)
         ID = IDDUM
         IF (ID.LT.1) ID = ID + MDC
         IF (ID.GT.MDC) ID = ID - MDC
         IF ( ANYWND(ID) .AND. SIGMA .GE. (0.7 * FPM) ) THEN
            THETA  = SPCDIR(ID,1)
            COSDIF = SPCDIR(ID,2)*CTW + SPCDIR(ID,3)*STW
            TEMP3  = ((( UFRIC *  MAX( 0. , COSDIF)))*(( UFRIC *  MAX( 0. , COSDIF))))**2
            SWINEA = MAX( 0. , TEMP2 * TEMP3 * FILTER )
!           see above remarks for rationale on reduction above 1 Hz
            FREQ1 = SIGMA/PI2
            IF ( FREQ1.GT.1. ) THEN
               REDUC = FREQ1**(-3)
            ELSE
               REDUC = 1.
            ENDIF
            SWINEA = REDUC * SWINEA
            IMATRA(ID,IS) = IMATRA(ID,IS) + SWINEA
            IF(TESTFL) PLWNDS(ID,IS,IPTST) = SWINEA
            GENC0(ID,IS,1) = GENC0(ID,IS,1) + SWINEA

!           *** test output ***

            IF (ITEST .GE. 80 .AND. TESTFL )WRITE (PRTEST, &
                  "(' ID IS FILTER  WIND SOURCE (IMATRA)', 2I4, 1X, 2(1X,E11.4))") ID, IS, FILTER, SWINEA
         END IF
      ENDDO
   ENDDO

! calculate stress (test point only)
   IF (ITEST.GE.40.AND.TESTFL) THEN
      TAUX=0.
      TAUY=0.
      DO IS = 1, MSC
         CINV2=KWAVE(IS,1)/SPCSIG(IS)
         DO ID = 1, MDC
            CTH = SPCDIR(ID,2) ! new local variable = cos(theta)
            STH = SPCDIR(ID,3) ! new local variable = sin(theta)
! SPCSIG(IS) replaces "EN" as used in SWIND_Donelan: Thus, factor AC2 is removed, EN=sig*ac2
            TAUX   =TAUX +CTH*CINV2*PLWNDS(ID,IS,IPTST) &
               *SPCSIG(IS)*DDIR*FRINTF*SPCSIG(IS)
            TAUY   =TAUY +STH*CINV2*PLWNDS(ID,IS,IPTST) &
               *SPCSIG(IS)*DDIR*FRINTF*SPCSIG(IS)
         ENDDO
      ENDDO
      TAUX=TAUX*PWIND(17)*GRAV
      TAUY=TAUY*PWIND(17)*GRAV
      WRITE(PRINTF,*)'SWIND0: TAUX,TAUY = ',TAUX,TAUY
   ENDIF

!     *** test output ***

   IF (ITEST.GE.60.AND.TESTFL) THEN
      WRITE(PRINTF,"(' SWIND0: POINT  THETAW       :',I5,E12.4)") IGP, THETAW*180./PI
      WRITE(PRINTF,"(' SWIND0: TEMP1 FPM UFRC     :',3E12.4)") TEMP1, FPM, UFRIC
      WRITE(PRINTF,*)
      IF (ITEST.GE. 120.AND.TESTFL) THEN
         DO IS = 1, WINDOW%ISSTOP
            DO IDDUM = WINDOW%IDCMIN(IS), WINDOW%IDCMAX(IS)
               ID = IDDUM
               IF (ID.LT.1) ID = ID + MDC
               IF (ID.GT.MDC) ID = ID - MDC
               WRITE(PRINTF,"(' IS ID ANYWND : ', 2I5,1X,L2)") IS,ID,ANYWND(ID)
            ENDDO
         ENDDO
      ENDIF
   END IF

   RETURN
!     end of subroutine SWIND0
end subroutine SWIND0

!****************************************************************

SUBROUTINE SWIND3 (SPCSIG, THETAW, KWAVE, IMATRA, GENC0, WINDOW, AC2, UFRIC, FPM, PLWNDS, SPCDIR, &
      ANYWND, AICELOC, IGP, TESTFL, IPTST)

!****************************************************************

   USE swan_service_interfaces, ONLY: STRACE
   USE swan_budget_points, ONLY: BUDGET_AT
   USE swan_stencil, ONLY: MICMAX
   USE swan_physics_selection
   USE swan_physical_settings
   USE swan_computational_grid
   USE swan_spectral_grid
   USE swan_math_constants
   USE swan_test_output
   USE swan_diagnostics_level
   USE swan_io_units
   USE swan_esmf_coupling_backend, ONLY: accumulate_exponential_wind_input, esmf_coupling_enabled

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
!     30.82: IJsbrand Haagsma
!     40.41: Marcel Zijlema
!     40.85: Marcel Zijlema
!     41.75: Erick Rogers
!
!  1. Updates
!
!     30.72, Feb. 98: Introduced generic names XCGRID, YCGRID and SPCSIG for SWAN
!     30.82, Oct. 98: Updated description of several variables
!     40.41, Aug. 04: COS(THETA-THETAW) replaced by sumrule to make it cheaper
!     40.41, Oct. 04: common blocks replaced by modules, include files removed
!     40.85, Aug. 08: store wind input for output purposes
!     41.75, Jan. 19: adding sea ice
!
!  2. PURPOSE
!
!     Computation of the source term for the wind input for a
!     third generation wind growth model:
!
!     1)  Exponential input term, (Snyder et al. 1981, which
!         expression has been modified by Komen et al. 1984).
!
!         This input term should be combined with the dissipation
!         term of Komen et al. (1984)
!
!  3. METHOD
!
!     The exponential term used is taken from Snyder et al. (1981)
!     and Komen et al. (1984):
!
!     Sin (s,d) =  B*E(s,d)
!        e                             *
!                                 28 U cos( d - dw )
!     B = max(0. , (0.25 rhoaw( -------------------  -1 ) )) sigma
!                                   sigma / kwave
!
!     with :
!
!        *                                                -3
!      U  =  UFRIC = wind10 sqrt( (0.8 + 0.065 wind10 ) 10  )
!
!     UFRIC is computed in WINDP1
!
!
!     The Pierson Moskowitz radian frequency for a fully developed
!     sea state spectrum is as follows (computed in WINDP1):
!
!             1       g
!     FPM  = ---- ---------  * 2 pi
!            2 pi  28 UFRIC
!
!
!  4. Argument variables
!
! i   SPCDIR: (*,1); spectral directions (radians)                        30.82
!             (*,2); cosine of spectral directions                        30.82
!             (*,3); sine of spectral directions                          30.82
!             (*,4); cosine^2 of spectral directions                      30.82
!             (*,5); cosine*sine of spectral directions                   30.82
!             (*,6); sine^2 of spectral directions                        30.82
! i   SPCSIG: Relative frequencies in computational domain in sigma-space

!     TESTFL : whether the grid point is a test point
!     IPTST  : sequence number of that test point
   LOGICAL, INTENT(IN) :: TESTFL
   INTEGER, INTENT(IN) :: IPTST
   TYPE(spectral_window_t) :: WINDOW
   INTEGER, INTENT(IN) :: IGP
   REAL    SPCDIR(MDC,6)
   REAL    SPCSIG(MSC)
   REAL, INTENT(IN) :: AICELOC

!        IS          Counter of relative frequency band
!        ID          Counter of directional distribution
!        MSC         Maximum counter of relative frequency
!        MDC         Maximum counter of directional distribution
!        IGP         Grid address of the point being computed
!                    (KCGRD(1) in upstream)
!
!        REALS:
!        ---------
!        FPM         Pierson Moskowitz frequecy (WAM)
!        THETA       Spectral direction
!        THETAW      Mean direction of the relative wind vector
!        UFRIC       Wind friction velocity
!        GENC0       generation coeff.
!        AC2         action density
!        PLWNDS      Values of wind input for test point
!        AICELOC     Local ice fraction
!
!        one and more dimensional arrays:
!        ---------------------------------
!        KWAVE     2D    Wavenumber
!        LOGSIG    1D    Logaritmic distribution of frequency
!        IMATRA    2D    Coefficients of right hand side of matrix
!        PWIND     1D    Wind coefficients
!        WINDOW          Spectral window of the grid point: the maximum
!                        frequency counter in this sweep (ISSTOP) and the
!                        frequency dependent directional counters
!                        (IDCMIN, IDCMAX)
!        ANYWND    1D    Wind input for bin considered
!
!  7. Common blocks used
!
!
!     5. SUBROUTINES CALLING
!
!        SOURCE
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
!     Regarding ICEWIND variable :
!        factor_on_Sin=(1-aice*(1-icewind))    (1)
!        This can be re-written as :
!        factor_on_Sin=awater+aice*icewind     (2)
!        where a_water is open water fraction and a_water+aice==1.0 by definition
!
!     9. STRUCTURE
!
!   ------------------------------------------------------------
!   For every spectral bin that fall in teh sweep considered
!     compute the source term and store the results in IMATRA
!   --------------------------------------------------------------
!   End of the subroutine SWIND3
!   --------------------------------------------------------------
!
!     10. SOURCE
!
!************************************************************************

   INTEGER, SAVE :: IENT = 0
   INTEGER :: IDDUM, ID, IS

   REAL     FPM   ,UFRIC ,THETA ,THETAW,SIGMA ,SWINEB,TEMP1, &
      CTW   ,STW   ,COSDIF, &
      TEMP2 ,TEMP3 ,CINV

   REAL    AC2(MDC,MSC,MCGRD)   , &
      IMATRA(MDC,MSC)      , &
      KWAVE(MSC,MICMAX)    , &
      PLWNDS(MDC,MSC,NPTST)
   REAL  :: GENC0(MDC,MSC,MGENR)
   REAL  :: FACTOR_ON_SIN ! See remarks.

   LOGICAL  ANYWND(MDC)

!/T      LOGICAL  IMP_EXP

   IF (LTRACE) CALL STRACE (IENT,'SWIND3')

!     Fast path when all frequencies share one direction range (same_range):
!     if none of the sweep's directions fall within 90 deg of the wind
!     (ANYWND all false, common on upwind sweeps), wind input is zero
!     everywhere in this sweep and we return before COS/SIN or the IS loop.
!     Otherwise compute WND_COS only for active directions and hoist the
!     cached segments out of the IS loop while keeping identical arithmetic.
   IF (.NOT.TESTFL .AND. .NOT.esmf_coupling_enabled .AND. MDC.LE.256 .AND. WINDOW%same_range) THEN
      BLOCK
         REAL :: WND_COS(256), SRC_VAL, MAX_WND_COS, T1_SIG, A_IS
         INTEGER :: NSEG, ISEG, IDFIRST(2), IDLAST(2)
         LOGICAL :: STORE_GEN, HAS_WND

         NSEG = WINDOW%nseg
         IDFIRST = WINDOW%seg_first
         IDLAST = WINDOW%seg_last
         HAS_WND = .FALSE.
         DO ISEG = 1, NSEG
            DO ID = IDFIRST(ISEG), IDLAST(ISEG)
               IF (ANYWND(ID)) THEN
                  HAS_WND = .TRUE.
                  EXIT
               END IF
            END DO
            IF (HAS_WND) EXIT
         END DO
         IF (.NOT.HAS_WND) RETURN

         CTW   = COS(THETAW)
         STW   = SIN(THETAW)
         TEMP1 = 0.25 * PWIND(9)
         IF ( AICELOC.GT.0. ) THEN
            FACTOR_ON_SIN = (1.-AICELOC*(1.-ICEWIND))
            TEMP1 = TEMP1 * FACTOR_ON_SIN
         ENDIF
         TEMP2 = 28.0 * UFRIC
         STORE_GEN = BUDGET_AT(IGP) .OR. IDRAG.EQ.6
         MAX_WND_COS = -1.0E10
         DO ISEG = 1, NSEG
            !$OMP SIMD REDUCTION(MAX:MAX_WND_COS)
            DO ID = IDFIRST(ISEG), IDLAST(ISEG)
               WND_COS(ID) = MERGE(SPCDIR(ID,2)*CTW + SPCDIR(ID,3)*STW, -1.0E10, ANYWND(ID))
               MAX_WND_COS = MAX(MAX_WND_COS, WND_COS(ID))
            END DO
         END DO
         IF (MAX_WND_COS.LE.0.) RETURN
         BLOCK
            INTEGER :: NACT_IS, ACT_IS(64), IA
            REAL :: A_IS_V(64), T1_V(64), T2_MAXC
            IF (WINDOW%ISSTOP.LE.64) THEN
               T2_MAXC = TEMP2 * MAX_WND_COS
               NACT_IS = 0
               DO IS = 1, WINDOW%ISSTOP
                  SIGMA = SPCSIG(IS)
                  IF (KWAVE(IS,1) * T2_MAXC .LE. SIGMA) CYCLE
                  TEMP3 = TEMP2 * (KWAVE(IS,1) / SIGMA)
                  IF (TEMP3 * MAX_WND_COS .LE. 1.0) CYCLE
                  NACT_IS = NACT_IS + 1
                  ACT_IS(NACT_IS) = IS
                  T1_V(NACT_IS)   = TEMP1 * SIGMA
                  A_IS_V(NACT_IS) = T1_V(NACT_IS) * TEMP3
               END DO
               IF (NACT_IS.EQ.0) RETURN
               IF (STORE_GEN) THEN
                  DO ISEG = 1, NSEG
                     DO IA = 1, NACT_IS
                        IS = ACT_IS(IA)
                        T1_SIG = T1_V(IA)
                        A_IS   = A_IS_V(IA)
                        !$OMP SIMD PRIVATE(SWINEB, SRC_VAL)
                        DO ID = IDFIRST(ISEG), IDLAST(ISEG)
                           SWINEB = MAX(0., A_IS * WND_COS(ID) - T1_SIG)
                           SRC_VAL = SWINEB * AC2(ID,IS,IGP)
                           IMATRA(ID,IS)  = IMATRA(ID,IS)  + SRC_VAL
                           GENC0(ID,IS,1) = GENC0(ID,IS,1) + SRC_VAL
                        END DO
                     END DO
                  END DO
               ELSE
                  DO ISEG = 1, NSEG
                     DO IA = 1, NACT_IS
                        IS = ACT_IS(IA)
                        T1_SIG = T1_V(IA)
                        A_IS   = A_IS_V(IA)
                        !$OMP SIMD PRIVATE(SWINEB)
                        DO ID = IDFIRST(ISEG), IDLAST(ISEG)
                           SWINEB = MAX(0., A_IS * WND_COS(ID) - T1_SIG)
                           IMATRA(ID,IS) = IMATRA(ID,IS) + SWINEB * AC2(ID,IS,IGP)
                        END DO
                     END DO
                  END DO
               END IF
            ELSE IF (STORE_GEN) THEN
               DO IS = 1, WINDOW%ISSTOP
                  SIGMA = SPCSIG(IS)
                  TEMP3 = TEMP2 * (KWAVE(IS,1) / SIGMA)
                  IF (TEMP3 * MAX_WND_COS .LE. 1.0) CYCLE
                  T1_SIG = TEMP1 * SIGMA
                  A_IS   = T1_SIG * TEMP3
                  DO ISEG = 1, NSEG
                     !$OMP SIMD PRIVATE(SWINEB, SRC_VAL)
                     DO ID = IDFIRST(ISEG), IDLAST(ISEG)
                        SWINEB = MAX(0., A_IS * WND_COS(ID) - T1_SIG)
                        SRC_VAL = SWINEB * AC2(ID,IS,IGP)
                        IMATRA(ID,IS)  = IMATRA(ID,IS)  + SRC_VAL
                        GENC0(ID,IS,1) = GENC0(ID,IS,1) + SRC_VAL
                     END DO
                  END DO
               END DO
            ELSE
               DO IS = 1, WINDOW%ISSTOP
                  SIGMA = SPCSIG(IS)
                  TEMP3 = TEMP2 * (KWAVE(IS,1) / SIGMA)
                  IF (TEMP3 * MAX_WND_COS .LE. 1.0) CYCLE
                  T1_SIG = TEMP1 * SIGMA
                  A_IS   = T1_SIG * TEMP3
                  DO ISEG = 1, NSEG
                     !$OMP SIMD PRIVATE(SWINEB)
                     DO ID = IDFIRST(ISEG), IDLAST(ISEG)
                        SWINEB = MAX(0., A_IS * WND_COS(ID) - T1_SIG)
                        IMATRA(ID,IS) = IMATRA(ID,IS) + SWINEB * AC2(ID,IS,IGP)
                     END DO
                  END DO
               END DO
            END IF
         END BLOCK
      END BLOCK
      RETURN
   END IF

   CTW   = COS(THETAW)
   STW   = SIN(THETAW)
   TEMP1 = 0.25 * PWIND(9)
   IF ( AICELOC.GT.0. ) THEN
      FACTOR_ON_SIN = (1.-AICELOC*(1.-ICEWIND))
      TEMP1 = TEMP1 * FACTOR_ON_SIN
   ENDIF
   TEMP2 = 28.0 * UFRIC
   IF (.NOT.TESTFL .AND. .NOT.esmf_coupling_enabled .AND. MDC.LE.256) THEN
      BLOCK
         REAL :: WND_COS(256), SRC_VAL
         INTEGER :: NSEG, ISEG, IDFIRST(2), IDLAST(2), DLO, DHI
         LOGICAL :: STORE_GEN
         STORE_GEN = BUDGET_AT(IGP) .OR. IDRAG.EQ.6
         !$OMP SIMD
         DO ID = 1, MDC
            WND_COS(ID) = MERGE(SPCDIR(ID,2)*CTW + SPCDIR(ID,3)*STW, -1.0E10, ANYWND(ID))
         END DO
         DO IS = 1, WINDOW%ISSTOP
            SIGMA = SPCSIG(IS)
            CINV  = KWAVE(IS,1) / SIGMA
            TEMP3 = TEMP2 * CINV
            DLO   = WINDOW%IDCMIN(IS)
            DHI   = WINDOW%IDCMAX(IS)
            IF (DHI.LT.DLO) CYCLE
            IF (DHI - DLO + 1 .GE. MDC) THEN
               NSEG = 1
               IDFIRST(1) = 1
               IDLAST(1) = MDC
            ELSE IF (DLO.GE.1 .AND. DHI.LE.MDC) THEN
               NSEG = 1
               IDFIRST(1) = DLO
               IDLAST(1) = DHI
            ELSE
               CALL direction_segments(DLO, DHI, NSEG, IDFIRST, IDLAST)
            END IF
            IF (STORE_GEN) THEN
               DO ISEG = 1, NSEG
                  !$OMP SIMD PRIVATE(SWINEB, SRC_VAL)
                  DO ID = IDFIRST(ISEG), IDLAST(ISEG)
                     SWINEB = MAX(0., TEMP1 * (TEMP3 * WND_COS(ID) - 1.0) * SIGMA)
                     SRC_VAL = SWINEB * AC2(ID,IS,IGP)
                     IMATRA(ID,IS)  = IMATRA(ID,IS)  + SRC_VAL
                     GENC0(ID,IS,1) = GENC0(ID,IS,1) + SRC_VAL
                  END DO
               END DO
            ELSE
               DO ISEG = 1, NSEG
                  !$OMP SIMD PRIVATE(SWINEB)
                  DO ID = IDFIRST(ISEG), IDLAST(ISEG)
                     SWINEB = MAX(0., TEMP1 * (TEMP3 * WND_COS(ID) - 1.0) * SIGMA)
                     IMATRA(ID,IS) = IMATRA(ID,IS) + SWINEB * AC2(ID,IS,IGP)
                  END DO
               END DO
            END IF
         END DO
      END BLOCK
   ELSE
      DO IS = 1, WINDOW%ISSTOP
         SIGMA = SPCSIG(IS)
         CINV  = KWAVE(IS,1) / SIGMA
         TEMP3 = TEMP2 * CINV
         DO IDDUM = WINDOW%IDCMIN(IS), WINDOW%IDCMAX(IS)
            ID = IDDUM
            IF (ID.LT.1) ID = ID + MDC
            IF (ID.GT.MDC) ID = ID - MDC
            IF ( ANYWND(ID) ) THEN
               THETA  = SPCDIR(ID,1)
               COSDIF = SPCDIR(ID,2)*CTW + SPCDIR(ID,3)*STW
               SWINEB = TEMP1 * ( TEMP3 * COSDIF - 1.0 )
               SWINEB = MAX ( 0. , SWINEB * SIGMA )

               IMATRA(ID,IS) = IMATRA(ID,IS) + SWINEB * AC2(ID,IS,IGP)
               IF (TESTFL) PLWNDS(ID,IS,IPTST) = PLWNDS(ID,IS,IPTST) + &
                  SWINEB*AC2(ID,IS,IGP)
               GENC0(ID,IS,1) = GENC0(ID,IS,1) + SWINEB*AC2(ID,IS,IGP)
               IF (esmf_coupling_enabled) CALL accumulate_exponential_wind_input(ID, IS, IGP, &
                  SWINEB*AC2(ID,IS,IGP))

            END IF
         ENDDO
      ENDDO
   END IF

!     *** test output ***

   IF (ITEST.GE. 80.AND.TESTFL) THEN
      WRITE(PRTEST,"(' SWIND3: POINT  THETAW        :',I5,E12.4)") IGP, THETAW*180./PI
      WRITE(PRTEST,"(' SWIND3: TEMP1 FPM UFRC     :',3E12.4, /, '  IS ID1 ID2       Wind source term')") TEMP1, FPM, UFRIC
      DO IS = 1, MSC
         WRITE(PRTEST,"(3I4, 600e12.4)") IS, WINDOW%IDCMIN(IS), WINDOW%IDCMAX(IS), &
            (PLWNDS(ID,IS,IPTST), ID=WINDOW%IDCMIN(IS), WINDOW%IDCMAX(IS))
      ENDDO
      WRITE(PRTEST,*)
   END IF

   RETURN
!     end of subroutine SWIND3
end subroutine SWIND3

!****************************************************************

SUBROUTINE SWIND4 (WINDOW, SPCSIG, WIND10, THETAW, XIS, DD, KWAVE, IMATRA, GENC0, AC2, UFRIC, &
      PLWNDS, ITER, USTAR, ZELEN, SPCDIR, ANYWND, IT, TAUWV, AICELOC, IGP, TESTFL, IPTST)

!******************************************************************

   USE swan_integer_powers, ONLY: power6
   USE swan_service_interfaces, ONLY: STRACE
   USE swan_budget_points, ONLY: BUDGET_AT
   USE swan_run_mode
   USE swan_stencil, ONLY: MICMAX
   USE swan_physics_selection
   USE swan_numerics
   USE swan_physical_settings
   USE swan_computational_grid
   USE swan_spectral_grid
   USE swan_math_constants
   USE swan_test_output
   USE swan_diagnostics_level
   USE swan_io_units
   USE swan_esmf_coupling_backend, ONLY: accumulate_exponential_wind_input, esmf_coupling_enabled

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
!     30.82: IJsbrand Haagsma
!     40.02: IJsbrand Haagsma
!     40.31: Tim Campbell and John Cazes
!     40.41: Marcel Zijlema
!     40.61: Roop Lalbeharry
!     40.85: Marcel Zijlema
!     41.75: Erick Rogers
!
!  1. Updates
!
!     30.72, Feb. 98: Introduced generic names XCGRID, YCGRID and SPCSIG for SWAN
!     30.82, Oct. 98: Updated description of several variables
!     40.02, Oct. 00: References to CDRAGP and TAUWP removed
!     40.31, Jul. 03: correction calculation TAUDIR in test output
!     40.41, Aug. 04: COS(THETA-THETAW) replaced by sumrule to make it cheaper
!     40.41, Oct. 04: common blocks replaced by modules, include files removed
!     40.61, Nov. 06: improvements to WAM4 based on WAM4.5
!     40.85, Aug. 08: store wind input for output purposes
!     41.75, Jan. 19: adding sea ice
!
!  2. Purpose
!
!     Computation of the source term for the wind input for a
!     third generation wind growth model:
!
!     1)  Computation of the exponential input term based on a
!         quasi linear theory developped by Janssen (1989, 1991).
!         This formulation should be used in combination with the
!         whitecapping dissipation source term according to
!         Janssen (1991) and Mastenbroek et al. (1993)
!
!  3. Method
!
!     The exponential term for the wind input used is taken
!     from Janssen (1991):
!
!     Sin (s,d) =  B*E(s,d)
!        e
!                                        *
!                               / kwave U  \    2
!     B = max(0. , (beta rhoaw | --------- | cos( d - dw ) sigma))
!                               \ sigma   /
!
!     The friction velocity is a fucntion of the roughness
!     length Ze. A first gues for U* is given by Wu (1982),
!     which is computed in subroutine WINDP2.
!
!  4. Argument variables
!
! i   SPCDIR: (*,1); spectral directions (radians)                        30.82
!             (*,2); cosine of spectral directions                        30.82
!             (*,3); sine of spectral directions                          30.82
!             (*,4); cosine^2 of spectral directions                      30.82
!             (*,5); cosine*sine of spectral directions                   30.82
!             (*,6); sine^2 of spectral directions                        30.82
! i   SPCSIG: Relative frequencies in computational domain in sigma-space

!     TESTFL : whether the grid point is a test point
!     IPTST  : sequence number of that test point
   LOGICAL, INTENT(IN) :: TESTFL
   INTEGER, INTENT(IN) :: IPTST
   TYPE(spectral_window_t) :: WINDOW
   INTEGER, INTENT(IN) :: IGP
   REAL    SPCDIR(MDC,6)
   REAL    SPCSIG(MSC)

!        IGP         Grid address of the point being computed
!                    (KCGRD(1) in upstream)
!        IS          Counter of relative frequency band
!        ID          Counter of directional distribution
!        MSC         Maximum counter of relative frequency
!        MDC         Maximum counter of directional distribution
!
!        REALS:
!        ---------
!        DD          Directional band width
!        GRAV        Gravitational acceleration
!        SWINEO      Coefficient stored in IMATRA
!        THETA       Spectral direction
!        THETAW      Mean direction of the relative wind vector
!        WIND10      Velocity of the relative wind vector
!        UFRIC       Wind friction velocity
!        ZALP        Wave growth parameter used in WAM4                   40.61
!        AICELOC     Local ice fraction
!
!        one and more dimensional arrays:
!        ---------------------------------
!        KWAVE     2D    Wavenumber
!        IMATRA    2D    Coefficients of right hand side of matrix
!        PWIND     1D    Wind coefficients
!        WINDOW          Spectral window of the grid point: the minimum
!                        and maximum counter for spectral wind direction
!                        (IDWMIN, IDWMAX), the maximum frequency counter
!                        in this sweep (ISSTOP) and the frequency
!                        dependent directional counters (IDCMIN, IDCMAX)
!        USTAR     2D    Friction velocity at previous iteration level
!        ZELEN     2D    Roughness length at previous iteration level
!        ANYWND    1D    Determine if wind input is active for bin
!
!        PWIND(9)  1D    Rho air / rho water
!        ------------
!        PWIND(14) 1D    alfa (which is tuned at 0.01)
!        PWIND(15) 1D    Kappa ( 0.41)
!        PWIND(16) 1D    Rho air
!        PWIND(17) 1D    Rho water
!
!  7. Common blocks used
!
!
!     5. SUBROUTINES CALLING
!
!        SOURCE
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
!     Regarding ICEWIND variable :
!        factor_on_Sin=(1-aice*(1-icewind))    (1)
!        This can be re-written as :
!        factor_on_Sin=awater+aice*icewind     (2)
!        where a_water is open water fraction and a_water+aice==1.0 by definition
!
!     9. STRUCTURE
!
!   ------------------------------------------------------------
!   For
!   --------------------------------------------------------------
!   End of the subroutine SWIND4
!   --------------------------------------------------------------
!
!     10. SOURCE
!
!
!************************************************************************

   INTEGER :: IDDUM, ID, IS

   REAL     THETA  ,THETAW ,DD     ,SWINEB ,WIND10 , &
      ZO     ,ZE     ,BETA1  ,BETA2  ,UFRIC  ,UFRIC2 ,DS     , &
      ZARG   ,ZLOG1  ,ZLOG2  ,ZCN1   ,ZCN2   ,ZCN    ,XIS    , &
      SIGMA  ,SIGMA1 ,SIGMA2 ,WAVEN  ,WAVEN1 ,WAVEN2 ,TAUW   , &
      TAUTOT ,TAUDIR ,COS1   ,COS2   ,CW1    ,RHOA   ,RHOW   , &
      RHOAW  ,ALPHA  ,XKAPPA ,F1     ,TAUWX  ,TAUWY  ,SE1    , &
      CTW    ,STW    ,COSDIF , &
      SE2    ,SINWAV ,COSWAV
   REAL     ZALP

   REAL    AC2(MDC,MSC,MCGRD)   , &
      IMATRA(MDC,MSC)      , &
      KWAVE(MSC,MICMAX)    , &
      PLWNDS(MDC,MSC,NPTST), &
      USTAR(MCGRD)         , &
      ZELEN(MCGRD)         , &
      TAUWV(MCGRD)
   REAL    GENC0(MDC,MSC,MGENR)

   REAL, INTENT(IN) :: AICELOC
   REAL    FACTOR_ON_SIN ! See remarks.

   LOGICAL ANYWND(MDC)

   INTEGER, SAVE :: IENT = 0
   INTEGER ITER,  IT,   J,  II
   REAL ZTEN,  RATIO,  BETAMX,  TXHFR,  TYHFR,  CW2,  X1,  X2, &
      ZARG1,  ZARG2,  GAMHF,  SIGMAX,  SIGHF1,  SIGHF2,  ZCNHF1, &
      ZCNHF2,  AUX,  COS3,  ZAHF1,  ZAHF2,  FACHFR, FA, FB, FC, FD, FE, &
      FCEN, FF1, FF2, FF3, DCEN, TAUNEW, XFAC2, BETA, ZLOG

   IF (LTRACE) CALL STRACE (IENT,'SWIND4')

!     *** initialization ***

   ALPHA  = PWIND(14)
   XKAPPA = PWIND(15)
   RHOA   = PWIND(16)
   RHOW   = PWIND(17)
   RHOAW  = RHOA / RHOW
   ZTEN   = 10.
   RATIO  = 0.75
   BETAMX = 1.2
   F1     = BETAMX / XKAPPA**2
   ZALP   = 0.011
   CTW    = COS(THETAW)
   STW    = SIN(THETAW)
   FACTOR_ON_SIN = (1.-AICELOC*(1.-ICEWIND))

   IF ( NSTATC.EQ.1 .AND. IT.EQ.1 ) THEN

!        *** nonstationary and first time step (the number of        ***
!        *** iterations however still can increase per time step     ***

      ZO     = ALPHA * UFRIC * UFRIC / GRAV
      ZE     = ZO / SQRT( 1. - RATIO )
      USTAR(IGP) = UFRIC
      ZELEN(IGP) = ZE
   ELSE IF ( NSTATC.EQ.0 .AND. ICOND.EQ.4 .AND. ITER .EQ. 1 ) THEN

!        *** non-first stationary computations and first iteration   ***

      ZO     = ALPHA * UFRIC * UFRIC / GRAV
      ZE     = ZO / SQRT( 1. - RATIO )
      USTAR(IGP) = UFRIC
      ZELEN(IGP) = ZE
   ELSE IF ( NSTATC.EQ.0 .AND. ICOND.NE.4 .AND. ITER .EQ. 2 ) THEN

!        *** first stationary computation (this subroutine is never ***
!        *** excecuted anyway, this subroutine in entered after 1   ***
!        *** iteration) and thus calculate ZO and ZE as a first     ***
!        *** prediction only and only in the second sweep           ***

      ZO     = ALPHA * UFRIC * UFRIC / GRAV
      ZE     = ZO / SQRT( 1. - RATIO )
      USTAR(IGP) = UFRIC
      ZELEN(IGP) = ZE
   ELSE

!       *** calculate wave stress using the value of the  ***
!       *** velocity U* and roughness length Ze from the  ***
!       *** previous iteration                            ***

      UFRIC = USTAR(IGP)
      ZE    = ZELEN(IGP)

      TAUW   = 0.
      TAUWX  = 0.
      TAUWY  = 0.
      TXHFR  = 0.
      TYHFR  = 0.

!       *** use old friction velocity to calculate wave stress ***

      UFRIC2 = UFRIC * UFRIC

      IF (MSC.GE.2 .AND. MSC.LE.256 .AND. MDC.LE.256 .AND. &
         .NOT.(ITEST.GE.40 .AND. TESTFL) .AND. ITEST.LT.45) THEN
!        Fast path for Janssen's wave-stress integral and high-frequency tail.
!        In the scalar ELSE branch below, the trapezoidal loop over IS=1..MSC-1
!        evaluates every interior frequency bin twice (once as IS+1 and once as
!        IS) and the 50-step tail loop repeats direction-independent LOG/EXP
!        calls for every wind direction. Here we:
!        1. Fold the adjacent trapezoidal half-steps into one weight W_TRAP(IS)
!           (0.5*(sig(2)-sig(1)) at IS=1, 0.5*(sig(IS+1)-sig(IS-1)) inside,
!           0.5*(sig(MSC)-sig(MSC-1)) at MSC), so each frequency bin is
!           evaluated once and walked over contiguous wind segments in SIMD.
!        2. Skip frequencies where ZCN + XKAPPA/(U*/c + ZALP) >= 0: since
!           0 < COS1 <= 1, XKAPPA/(UZ*COS1) >= XKAPPA/UZ, so no direction can
!           have ZLOG < 0 and BETA is identically zero across the whole bin.
!        3. Keep the single division XKAPPA/(UZ_IS * W_COS1(ID)) rather than
!           multiplying two reciprocals: ZCN and ZARG nearly cancel in ZLOG,
!           and a single division avoids extra rounding in ZLOG**4 and the
!           Newton-Raphson solve that follows.
!        4. Factor direction-independent BETA1/BETA2 out of the 50-step tail so
!           the direction sum runs once and the tail is a 1D loop over J=1..50.
         BLOCK
            INTEGER :: NSEG_W, ISEG, WFIRST(2), WLAST(2), ID_FIRST
            REAL :: W_COS1(256), W_CX(256), W_CY(256)
            REAL :: W_TRAP(256), ZCN_V(256), UZ_V(256), F1X_W(256)
            REAL :: CW_L, UZ_L, ZCN_IS, UZ_IS, SX, SY, ZLOG_L, ZN, BVAL, AVAL
            REAL :: TX_BASE, TY_BASE, TAIL_COEF, TAIL_SCALE, FIRST_COS1
            REAL :: INV_SIGMAX, INV_GRAV, GZE, UFRIC_SIGMAX_G

            CALL direction_segments(WINDOW%IDWMIN, WINDOW%IDWMAX, NSEG_W, WFIRST, WLAST)
            IF (NSEG_W.GT.0) THEN
!              Precompute wind-sector cosines once for both the resolved
!              integral and the high-frequency tail. For COS1 <= 0.01, setting
!              W_COS1 = 1.0E-20 drives ZLOG_L large and positive (~1e20, well
!              below single-precision overflow) so MERGE zeros the bin without
!              branching inside the SIMD loop.
               DO ISEG = 1, NSEG_W
                  !$OMP SIMD PRIVATE(COSDIF, COS1, COS2)
                  DO ID = WFIRST(ISEG), WLAST(ISEG)
                     COSDIF = SPCDIR(ID,2) * CTW + SPCDIR(ID,3) * STW
                     COS1   = MAX(0., COSDIF)
                     COS2   = COS1 * COS1
                     W_COS1(ID) = MERGE(COS1, 1.0E-20, COS1.GT.0.01)
                     W_CX(ID) = MERGE(SPCDIR(ID,2) * COS2, 0., COS1.GT.0.01)
                     W_CY(ID) = MERGE(SPCDIR(ID,3) * COS2, 0., COS1.GT.0.01)
                  END DO
               END DO

!              Combined trapezoidal frequency weights for IS = 1..MSC.
               W_TRAP(1) = 0.5 * (SPCSIG(2) - SPCSIG(1))
               DO IS = 2, MSC - 1
                  W_TRAP(IS) = 0.5 * (SPCSIG(IS+1) - SPCSIG(IS-1))
               END DO
               W_TRAP(MSC) = 0.5 * (SPCSIG(MSC) - SPCSIG(MSC-1))

               GZE = GRAV * ZE
               !$OMP SIMD PRIVATE(CW_L, UZ_L)
               DO IS = 1, MSC
                  CW_L = SPCSIG(IS) / KWAVE(IS,1)
                  UZ_L = UFRIC / CW_L + ZALP
                  ZCN_V(IS) = LOG(GZE / (CW_L * CW_L))
                  UZ_V(IS) = UZ_L
                  F1X_W(IS) = F1 * (UZ_L * UZ_L) * (SPCSIG(IS) * SPCSIG(IS) * SPCSIG(IS)) * W_TRAP(IS)
               END DO

               DO IS = 1, MSC
                  ZCN_IS = ZCN_V(IS)
                  UZ_IS = UZ_V(IS)
                  IF (ZCN_IS + XKAPPA / UZ_IS .GE. 0.) CYCLE
                  SX = 0.
                  SY = 0.
                  DO ISEG = 1, NSEG_W
                     !$OMP SIMD PRIVATE(ZLOG_L, ZN, BVAL, AVAL) REDUCTION(+:SX, SY)
                     DO ID = WFIRST(ISEG), WLAST(ISEG)
                        ZLOG_L = ZCN_IS + XKAPPA / (UZ_IS * W_COS1(ID))
                        ZN = MIN(0., ZLOG_L)
                        BVAL = MERGE(EXP(ZN) * ((ZN * ZN)**2), 0., ZLOG_L.LT.0.)
                        AVAL = BVAL * AC2(ID, IS, IGP)
                        SX = SX + AVAL * W_CX(ID)
                        SY = SY + AVAL * W_CY(ID)
                     END DO
                  END DO
                  TAUWX = TAUWX + F1X_W(IS) * SX
                  TAUWY = TAUWY + F1X_W(IS) * SY
               END DO

!              High-frequency tail contribution (J = 1..50).
!              Upstream checks AUX == 0 after the very first direction IDWMIN
!              and exits the whole tail loop if it has COS1 <= 0.01; it also
!              resets SIGHF1 = SIGMAX before computing CW1, ZAHF1 and SE1 while
!              keeping the growing SIGHF1 in DS and ZCNHF1. We preserve both
!              behaviours here so the factored 1D loop matches upstream.
               ID_FIRST = MODULO(WINDOW%IDWMIN - 1, MDC) + 1
               FIRST_COS1 = MAX(0., SPCDIR(ID_FIRST,2) * CTW + SPCDIR(ID_FIRST,3) * STW)
               IF (FIRST_COS1.GT.0.01) THEN
                  TX_BASE = 0.
                  TY_BASE = 0.
                  DO ISEG = 1, NSEG_W
                     !$OMP SIMD REDUCTION(+:TX_BASE, TY_BASE)
                     DO ID = WFIRST(ISEG), WLAST(ISEG)
                        TX_BASE = TX_BASE + AC2(ID, MSC, IGP) * W_CX(ID)
                        TY_BASE = TY_BASE + AC2(ID, MSC, IGP) * W_CY(ID)
                     END DO
                  END DO

                  SIGMAX = SPCSIG(MSC)
                  INV_SIGMAX = 1. / SIGMAX
                  INV_GRAV = 1. / GRAV
                  UFRIC_SIGMAX_G = UFRIC * SIGMAX * INV_GRAV
                  ZAHF1 = XKAPPA / (UFRIC_SIGMAX_G + ZALP)
                  SIGHF1 = SIGMAX
                  TAIL_COEF = 0.
                  DO J = 1, 50
                     SIGHF2 = XIS * SIGHF1
                     DS     = SIGHF2 - SIGHF1
                     ZCNHF1 = LOG(ZE * (SIGHF1 * SIGHF1) * INV_GRAV)
                     ZCNHF2 = LOG(ZE * (SIGHF2 * SIGHF2) * INV_GRAV)
                     ZAHF2  = XKAPPA / (UFRIC * SIGHF2 * INV_GRAV + ZALP)
                     ZLOG1  = ZCNHF1 + ZAHF1
                     ZLOG2  = ZCNHF2 + ZAHF2
                     BETA1  = 0.
                     BETA2  = 0.
                     IF (ZLOG1.LT.0.) BETA1 = F1 * EXP(ZLOG1) * (ZLOG1 * ZLOG1)**2
                     IF (ZLOG2.LT.0.) BETA2 = F1 * EXP(ZLOG2) * (ZLOG2 * ZLOG2)**2
                     IF (BETA1 + BETA2 .EQ. 0.) EXIT
                     TAIL_COEF = TAIL_COEF + 0.5 * (BETA1 * INV_SIGMAX + BETA2 / SIGHF2) * DS
                     SIGHF1 = SIGHF2
                  END DO
                  TAIL_SCALE = (power6(SIGMAX) * (INV_GRAV * INV_GRAV)) * TAIL_COEF
                  TXHFR = TAIL_SCALE * TX_BASE
                  TYHFR = TAIL_SCALE * TY_BASE
               END IF
            END IF
         END BLOCK
      ELSE
         DO IS = 1, MSC-1
            SIGMA1 = SPCSIG(IS)
            SIGMA2 = SPCSIG(IS+1)
            WAVEN1 = KWAVE(IS,1)
            WAVEN2 = KWAVE(IS+1,1)
            DS     = SIGMA2 - SIGMA1
            CW1    = SIGMA1 / WAVEN1
            CW2    = SIGMA2 / WAVEN2
            ZCN1   = ALOG ( GRAV * ZE / CW1**2 )
            ZCN2   = ALOG ( GRAV * ZE / CW2**2 )
            X1     = (UFRIC/CW1 + ZALP)**2
            X2     = (UFRIC/CW2 + ZALP)**2
            DO IDDUM = WINDOW%IDWMIN, WINDOW%IDWMAX
               ID = MOD ( IDDUM - 1 + MDC, MDC ) + 1
               THETA  = SPCDIR(ID,1)
               COSDIF = SPCDIR(ID,2)*CTW + SPCDIR(ID,3)*STW
               SINWAV = SPCDIR(ID,3)
               COSWAV = SPCDIR(ID,2)
               COS1   = MAX ( 0. , COSDIF )
               COS2   = COS1 * COS1
               BETA1  = 0.
               BETA2  = 0.

!              *** Miles constant Beta ***

               IF ( COS1 .GT. 0.01 ) THEN
                  ZARG1 = XKAPPA / ( (UFRIC / CW1 + ZALP ) * COS1 )
                  ZARG2 = XKAPPA / ( (UFRIC / CW2 + ZALP ) * COS1 )
                  ZLOG1 = ZCN1 + ZARG1
                  ZLOG2 = ZCN2 + ZARG2
                  IF (ZLOG1.LT.0.) BETA1 = F1 * X1 * EXP (ZLOG1) * (ZLOG1*ZLOG1)**2
                  IF (ZLOG2.LT.0.) BETA2 = F1 * X2 * EXP (ZLOG2) * (ZLOG2*ZLOG2)**2
               ENDIF

!              *** calculate wave stress by integrating input source ***
!              *** term in x- and y direction respectively           ***

               SE1 = BETA1 * SIGMA1**3 * AC2(ID,IS  ,IGP)
               SE2 = BETA2 * SIGMA2**3 * AC2(ID,IS+1,IGP)

               TAUWX = TAUWX + 0.5 * ( SE1 + SE2 ) * DS * COSWAV * COS2
               TAUWY = TAUWY + 0.5 * ( SE1 + SE2 ) * DS * SINWAV * COS2

!              *** test output ***

               IF (ITEST.GE. 40 .AND. TESTFL) THEN
                  WRITE(PRINTF,"(' SW4: IS ID UFRIC ZE     :',2I4,2E12.4)") IS, ID, UFRIC, ZE
                  WRITE(PRINTF,"(' SW4: ZOLG1-2 BETA1 BETA2:',4E12.4)") ZLOG1, ZLOG2, BETA1, BETA2
                  IF (ABS(TAUWX).GT.0. .OR. ABS(TAUWY).GT.0.) THEN
                     TAUDIR = ATAN2 ( TAUWX, TAUWY )
                  ELSE
                     TAUDIR = 0.
                  ENDIF
                  TAUDIR = MOD ( (TAUDIR + 2. * PI) , (2. * PI) )
                  WRITE(PRINTF,"(' SW4: TAUWX TAUWY TAUDIR :',3E12.4)") TAUWX, TAUWY, TAUDIR*180./PI
               ENDIF

            ENDDO
         ENDDO

!          *** determine effect of high frequency tail to wave stress ***
!          *** assuming deep water conditions                         ***

         GAMHF =  XKAPPA * GRAV / UFRIC
         SIGMAX = SPCSIG(MSC)
         SIGHF1 = SIGMAX
         frequency_tail_loop: DO J=1, 50
            SIGHF2 = XIS * SIGHF1
            DS     = SIGHF2 - SIGHF1
            ZCNHF1 = ALOG ( ZE * SIGHF1**2 / GRAV )
            ZCNHF2 = ALOG ( ZE * SIGHF2**2 / GRAV )
            AUX    = 0.0
            SIGHF1 = SIGMAX
            CW1    = GRAV/SIGHF1
            CW2    = GRAV/SIGHF2
            DO IDDUM = WINDOW%IDWMIN, WINDOW%IDWMAX
               ID = MOD ( IDDUM - 1 + MDC, MDC ) + 1
               THETA  = SPCDIR(ID,1)
               COSDIF = SPCDIR(ID,2)*CTW + SPCDIR(ID,3)*STW
               SINWAV = SPCDIR(ID,3)
               COSWAV = SPCDIR(ID,2)
               COS1   = MAX ( 0. , COSDIF )
               COS2   = COS1 * COS1
               COS3   = COS2 * COS1
               BETA1  = 0.0
               BETA2  = 0.0

               IF ( COS1 .GT. 0.01 ) THEN
!                *** beta is independent of direction ! ***
                  ZAHF1 = XKAPPA / ( UFRIC / CW1 + ZALP )
                  ZAHF2 = XKAPPA / ( UFRIC / CW2 + ZALP )
                  ZLOG1 = ZCNHF1 + ZAHF1
                  ZLOG2 = ZCNHF2 + ZAHF2
                  IF ( ZLOG1 .LT. 0. ) BETA1 = F1 * EXP (ZLOG1) * (ZLOG1*ZLOG1)**2
                  IF ( ZLOG2 .LT. 0. ) BETA2 = F1 * EXP (ZLOG2) * (ZLOG2*ZLOG2)**2
                  AUX = AUX + BETA1 + BETA2
               ENDIF

!              *** calculate contribution of high frequency tail to ***
!              *** wave stress by integrating input source term in  ***
!              *** x- and y direction respectively                  ***

               FACHFR = power6(SIGMAX) * AC2(ID,MSC,IGP) * COS2 / GRAV**2

               SE1 = FACHFR * BETA1 / SIGHF1
               SE2 = FACHFR * BETA2 / SIGHF2

               TXHFR = TXHFR + 0.5 * ( SE1 + SE2 ) * DS * COSWAV
               TYHFR = TYHFR + 0.5 * ( SE1 + SE2 ) * DS * SINWAV

!              *** if coeffcient BETA = 0. for a frequency over ***
!              *** all directions is zero skip loop             ***

               IF ( AUX .EQ. 0. ) EXIT frequency_tail_loop

            ENDDO

            IF (ITEST.GE. 45 ) THEN
               WRITE(PRINTF,"(' SW4: XIS SIGHF1 SIGHF2 J :',3E12.4,I4)") XIS, SIGHF1, SIGHF2, J
               WRITE(PRINTF,"(' SW4: TXHFR TYHFR BETA1,2 :',4E12.4)") TXHFR, TYHFR, BETA1, BETA2
            ENDIF

            SIGHF1 = SIGHF2
         ENDDO frequency_tail_loop
      END IF

      IF ( ITEST .GE. 45 ) THEN
         WRITE(PRINTF,"(' SW4: Twx Twy Thfx Thfy:',4E12.4)") TAUWX, TAUWY, TXHFR, TYHFR
      ENDIF

      TAUTOT = RHOA * UFRIC2
!       *** wave stress ***
      TAUWX  = TAUWX + TXHFR * UFRIC2
      TAUWY  = TAUWY + TYHFR * UFRIC2
      IF (ABS(TAUWX).GT.0. .OR. ABS(TAUWY).GT.0.) THEN
         TAUDIR = ATAN2 ( TAUWX, TAUWY )
      ELSE
         TAUDIR = 0.
      ENDIF
      TAUDIR = MOD ( (TAUDIR + 2. * PI) , (2. * PI) )
      TAUW   = RHOA * DD * SQRT ( TAUWX**2 + TAUWY**2 )
      TAUW   = MIN ( TAUW , 0.999 * TAUTOT )

      IF ( ITEST .GE. 45 ) THEN
         RATIO = TAUW / TAUTOT
         WRITE(PRINTF,"(' SW4: Tauw Taut  ratio :',3E12.4,' in ',I5)") TAUW, TAUTOT, RATIO, IGP
      ENDIF

      DO II = 1, 20
!         *** start iteration process ***
         FA = SQRT ( 1. - TAUW / TAUTOT )
         FB = ZTEN * RHOA * GRAV / ALPHA
         FC = FA * ( FB / TAUTOT  - 1. )
         FD = SQRT ( TAUTOT )
         FE = ALOG ( FC + 1. )

!         *** calculate function value and derivative in ***
!         *** numerical point considered                 ***

         FCEN = FD * FE - SQRT(RHOA) * WIND10 * XKAPPA
         FF1  = 0.5 * FE / FD
         FF2  = 0.5 * TAUW * FC / FA - FA * FB
         FF3  = TAUTOT**1.5 * ( FC + FA )
         DCEN = FF1 + FF2 / FF3

!         *** new total stress ***

         TAUNEW = TAUTOT - FCEN / DCEN

         IF ( ITEST .GT. 30 .AND. TESTFL ) THEN
            WRITE(PRINTF,"(' SW4: Tt Tnew Fcn DFcn II:',4E12.4,I2)") TAUTOT, TAUNEW, FCEN, DCEN, II
            WRITE(PRINTF,"(' SW4: FA FB FC FD        :',4E12.4)") FA, FB, FC, FD
            WRITE(PRINTF,"(' SW4: FE FF1 FF2 FF3     :',4E12.4)") FE, FF1, FF2, FF3
         ENDIF

         IF ( TAUNEW .LE. TAUW ) TAUNEW = .5 * (TAUTOT + TAUW)
         IF ( ABS ( TAUNEW - TAUTOT ) .LE. 1.E-5 ) EXIT

         TAUTOT = TAUNEW
      ENDDO

      UFRIC  = SQRT ( TAUTOT / RHOA )

      IF ( ITEST .GE. 20 .AND. TESTFL ) THEN
         WRITE(PRINTF,"(' SW4: Values after Newton-Raphson in point:',I5)") IGP
         WRITE(PRINTF,"(' SW4: Tauw Taut rat Us :',4E12.4)") TAUW, TAUTOT, TAUW/TAUTOT, UFRIC
         WRITE(PRINTF,*)
      ENDIF

      ZO     = ALPHA * UFRIC * UFRIC / GRAV
      ZE     = ZO / SQRT ( 1. - TAUW / TAUTOT )

      USTAR(IGP) = UFRIC
      ZELEN(IGP) = ZE
      TAUWV(IGP) = TAUW

   ENDIF

! ----->
!
!     *** calculate critical height and Miles parameter and  ***
!     *** calculate input source term B for with the updated ***
!     *** values of UFRIC and ZE                             ***

   UFRIC2 = UFRIC * UFRIC

   IF (.NOT.TESTFL .AND. .NOT.esmf_coupling_enabled .AND. MDC.LE.256 .AND. &
      WINDOW%ISSTOP.GE.1 .AND. WINDOW%ISSTOP.LE.256) THEN
!     Vectorised Janssen source-term pass (runs after USTAR/ZELEN/TAUWV have
!     already been updated above):
!     - When all frequencies share one sweep sector (same_range) and no active
!       direction has ANYWND, return before computing LOG/EXP.
!     - Precompute direction cosines once, using W_COS1 = 1.0E-20 for inactive
!       or COS1 <= 0.01 bins so ZLOG_L is large and positive and MERGE masks
!       them out in SIMD without branching.
!     - Skip frequencies where ZCN + XKAPPA/UZ >= 0 (no direction can reach
!       ZLOG < 0), keep the single division XKAPPA/(UZ_IS * W_COS1(ID)) to
!       limit rounding near ZLOG = 0, and skip GENC0 writes unless
!       BUDGET_AT(IGP) is true or IDRAG == 6 (SURF_ROUGH_ECMWF reads GENC0).
      BLOCK
         INTEGER :: NSEG, ISEG, IDFIRST(2), IDLAST(2), DLO, DHI
         LOGICAL :: STORE_GEN, HAS_WND
         REAL :: W_COS2(256), W_COS1(256)
         REAL :: ZCN_V(256), UZ_V(256), FAC_IS(256)
         REAL :: GZE, ICE_FAC, CW_L, UZ_L, ZCN_IS, UZ_IS, FAC_L, ZLOG_L, ZN, SRC_VAL

         STORE_GEN = BUDGET_AT(IGP) .OR. IDRAG.EQ.6
         ICE_FAC = 1.
         IF (AICELOC.GT.0.) ICE_FAC = FACTOR_ON_SIN

         IF (WINDOW%same_range) THEN
            NSEG = WINDOW%nseg
            IDFIRST = WINDOW%seg_first
            IDLAST = WINDOW%seg_last
            HAS_WND = .FALSE.
            DO ISEG = 1, NSEG
               DO ID = IDFIRST(ISEG), IDLAST(ISEG)
                  IF (ANYWND(ID)) THEN
                     HAS_WND = .TRUE.
                     EXIT
                  END IF
               END DO
               IF (HAS_WND) EXIT
            END DO
            IF (.NOT.HAS_WND) RETURN
            DO ISEG = 1, NSEG
               !$OMP SIMD PRIVATE(COSDIF, COS1)
               DO ID = IDFIRST(ISEG), IDLAST(ISEG)
                  COSDIF = SPCDIR(ID,2) * CTW + SPCDIR(ID,3) * STW
                  COS1   = MAX(0., COSDIF)
                  W_COS2(ID) = MERGE(COS1 * COS1, 0., ANYWND(ID) .AND. COS1.GT.0.01)
                  W_COS1(ID) = MERGE(COS1, 1.0E-20, ANYWND(ID) .AND. COS1.GT.0.01)
               END DO
            END DO
         ELSE
            !$OMP SIMD PRIVATE(COSDIF, COS1)
            DO ID = 1, MDC
               COSDIF = SPCDIR(ID,2) * CTW + SPCDIR(ID,3) * STW
               COS1   = MAX(0., COSDIF)
               W_COS2(ID) = MERGE(COS1 * COS1, 0., ANYWND(ID) .AND. COS1.GT.0.01)
               W_COS1(ID) = MERGE(COS1, 1.0E-20, ANYWND(ID) .AND. COS1.GT.0.01)
            END DO
         END IF

         GZE = GRAV * ZE
         !$OMP SIMD PRIVATE(CW_L, UZ_L)
         DO IS = 1, WINDOW%ISSTOP
            CW_L = SPCSIG(IS) / KWAVE(IS,1)
            UZ_L = UFRIC / CW_L + ZALP
            ZCN_V(IS) = LOG(GZE / (CW_L * CW_L))
            UZ_V(IS) = UZ_L
            FAC_IS(IS) = (RHOAW * F1 * ICE_FAC) * (UZ_L * UZ_L) * SPCSIG(IS)
         END DO

         IF (WINDOW%same_range) THEN
            IF (STORE_GEN) THEN
               DO IS = 1, WINDOW%ISSTOP
                  ZCN_IS = ZCN_V(IS)
                  UZ_IS = UZ_V(IS)
                  IF (ZCN_IS + XKAPPA / UZ_IS .GE. 0.) CYCLE
                  FAC_L = FAC_IS(IS)
                  DO ISEG = 1, NSEG
                     !$OMP SIMD PRIVATE(ZLOG_L, ZN, SRC_VAL)
                     DO ID = IDFIRST(ISEG), IDLAST(ISEG)
                        ZLOG_L = ZCN_IS + XKAPPA / (UZ_IS * W_COS1(ID))
                        ZN = MIN(0., ZLOG_L)
                        SRC_VAL = MERGE(FAC_L * EXP(ZN) * ((ZN * ZN)**2) * W_COS2(ID), 0., ZLOG_L.LT.0.) * &
                           AC2(ID, IS, IGP)
                        IMATRA(ID,IS)  = IMATRA(ID,IS)  + SRC_VAL
                        GENC0(ID,IS,1) = GENC0(ID,IS,1) + SRC_VAL
                     END DO
                  END DO
               END DO
            ELSE
               DO IS = 1, WINDOW%ISSTOP
                  ZCN_IS = ZCN_V(IS)
                  UZ_IS = UZ_V(IS)
                  IF (ZCN_IS + XKAPPA / UZ_IS .GE. 0.) CYCLE
                  FAC_L = FAC_IS(IS)
                  DO ISEG = 1, NSEG
                     !$OMP SIMD PRIVATE(ZLOG_L, ZN, SRC_VAL)
                     DO ID = IDFIRST(ISEG), IDLAST(ISEG)
                        ZLOG_L = ZCN_IS + XKAPPA / (UZ_IS * W_COS1(ID))
                        ZN = MIN(0., ZLOG_L)
                        SRC_VAL = MERGE(FAC_L * EXP(ZN) * ((ZN * ZN)**2) * W_COS2(ID), 0., ZLOG_L.LT.0.) * &
                           AC2(ID, IS, IGP)
                        IMATRA(ID,IS) = IMATRA(ID,IS) + SRC_VAL
                     END DO
                  END DO
               END DO
            END IF
         ELSE
            DO IS = 1, WINDOW%ISSTOP
               ZCN_IS = ZCN_V(IS)
               UZ_IS = UZ_V(IS)
               IF (ZCN_IS + XKAPPA / UZ_IS .GE. 0.) CYCLE
               DLO = WINDOW%IDCMIN(IS)
               DHI = WINDOW%IDCMAX(IS)
               IF (DHI.LT.DLO) CYCLE
               IF (DHI - DLO + 1 .GE. MDC) THEN
                  NSEG = 1
                  IDFIRST(1) = 1
                  IDLAST(1) = MDC
               ELSE IF (DLO.GE.1 .AND. DHI.LE.MDC) THEN
                  NSEG = 1
                  IDFIRST(1) = DLO
                  IDLAST(1) = DHI
               ELSE
                  CALL direction_segments(DLO, DHI, NSEG, IDFIRST, IDLAST)
               END IF
               FAC_L = FAC_IS(IS)
               IF (STORE_GEN) THEN
                  DO ISEG = 1, NSEG
                     !$OMP SIMD PRIVATE(ZLOG_L, ZN, SRC_VAL)
                     DO ID = IDFIRST(ISEG), IDLAST(ISEG)
                        ZLOG_L = ZCN_IS + XKAPPA / (UZ_IS * W_COS1(ID))
                        ZN = MIN(0., ZLOG_L)
                        SRC_VAL = MERGE(FAC_L * EXP(ZN) * ((ZN * ZN)**2) * W_COS2(ID), 0., ZLOG_L.LT.0.) * &
                           AC2(ID, IS, IGP)
                        IMATRA(ID,IS)  = IMATRA(ID,IS)  + SRC_VAL
                        GENC0(ID,IS,1) = GENC0(ID,IS,1) + SRC_VAL
                     END DO
                  END DO
               ELSE
                  DO ISEG = 1, NSEG
                     !$OMP SIMD PRIVATE(ZLOG_L, ZN, SRC_VAL)
                     DO ID = IDFIRST(ISEG), IDLAST(ISEG)
                        ZLOG_L = ZCN_IS + XKAPPA / (UZ_IS * W_COS1(ID))
                        ZN = MIN(0., ZLOG_L)
                        SRC_VAL = MERGE(FAC_L * EXP(ZN) * ((ZN * ZN)**2) * W_COS2(ID), 0., ZLOG_L.LT.0.) * &
                           AC2(ID, IS, IGP)
                        IMATRA(ID,IS) = IMATRA(ID,IS) + SRC_VAL
                     END DO
                  END DO
               END IF
            END DO
         END IF
      END BLOCK
   ELSE
      DO IS = 1, WINDOW%ISSTOP
         SIGMA  = SPCSIG(IS)
         WAVEN  = KWAVE(IS,1)
         CW1    = SIGMA / WAVEN
         ZCN    = ALOG ( GRAV * ZE / CW1**2 )
         DO IDDUM = WINDOW%IDCMIN(IS), WINDOW%IDCMAX(IS)
            ID = IDDUM
            IF (ID.LT.1) ID = ID + MDC
            IF (ID.GT.MDC) ID = ID - MDC
            IF ( ANYWND(ID) )  THEN
               THETA  = SPCDIR(ID,1)
               COSDIF = SPCDIR(ID,2)*CTW + SPCDIR(ID,3)*STW
               COS1   = MAX ( 0. , COSDIF )
               COS2   = COS1 * COS1
               XFAC2  = ( UFRIC / CW1 + ZALP )**2
               BETA   = 0.
               IF ( COS1 .GT. 0.01 ) THEN
                  ZARG = XKAPPA / ( (UFRIC / CW1 + ZALP ) * COS1 )
                  ZLOG = ZCN + ZARG
                  IF ( ZLOG .LT. 0. ) BETA = F1 * EXP (ZLOG) * (ZLOG*ZLOG)**2
               ENDIF

!              *** compute the factor B and store result in array ***

               SWINEB = RHOAW * BETA * XFAC2 * COS2 * SIGMA
               IF ( AICELOC.GT.0. ) THEN
                  SWINEB = SWINEB * FACTOR_ON_SIN
               ENDIF
               IMATRA(ID,IS) = IMATRA(ID,IS) + SWINEB * AC2(ID,IS,IGP)
               IF (TESTFL) PLWNDS(ID,IS,IPTST) = PLWNDS(ID,IS,IPTST) + &
                  SWINEB*AC2(ID,IS,IGP)
               GENC0(ID,IS,1) = GENC0(ID,IS,1) + SWINEB*AC2(ID,IS,IGP)
               IF (esmf_coupling_enabled) CALL accumulate_exponential_wind_input(ID, IS, IGP, &
                  SWINEB*AC2(ID,IS,IGP))
!
!              *** test output ***

               IF (ITEST.GE. 30 .AND. TESTFL) THEN
                  WRITE(PRINTF,"(' SW4: ZARG ZLOG ID IS  :',2E12.4,' in',2I3)") ZARG,ZLOG,ID,IS
                  WRITE(PRINTF,"(' SW4: COS1/2 XFAC BETA :',4E12.4)") COS1, COS2, XFAC2, BETA
               ENDIF

            ENDIF
         ENDDO

         IF (ITEST.GE. 20 .AND. TESTFL) THEN
            WRITE(PRINTF,"(' SW4: SIG WAV CW1 ZCN :',4E12.4)")  SIGMA, WAVEN, CW1, ZCN
         ENDIF
      ENDDO
   END IF

!     *** test output ***

   IF (ITEST.GE. 20.AND.TESTFL) THEN
      WRITE(PRINTF,"(' SW4: POINT IDWMIN IDWMAX :',3I5)") IGP, WINDOW%IDWMIN, WINDOW%IDWMAX
      WRITE(PRINTF,"(' SW4: WIND10 UFRIC THETAW :',3E12.4)") WIND10,UFRIC,THETAW*180./PI
      WRITE(PRINTF,"(' SW4: RHOAW  RHOA  RHOW   :',3E12.4)") PWIND(9), PWIND(16), PWIND(17)
      WRITE(PRINTF,"(' SW4: ALPHA XKAPPA ZTEN   :',3E12.4)") PWIND(14), PWIND(15), ZTEN

   END IF

   RETURN
!     end of subroutine SWIND4
end subroutine SWIND4

!****************************************************************

SUBROUTINE SWIND5 (SPCSIG, THETAW, WINDOW, UFRIC, KWAVE, IMATRA, AC2, ANYWND, PLWNDS, SPCDIR, GENC0, AICELOC, IGP, TESTFL, IPTST)

!****************************************************************

   USE swan_service_interfaces, ONLY: STRACE
   USE swan_budget_points, ONLY: BUDGET_AT
   USE swan_stencil, ONLY: MICMAX
   USE swan_physics_selection
   USE swan_physical_settings
   USE swan_computational_grid
   USE swan_spectral_grid
   USE swan_math_constants
   USE swan_test_output
   USE swan_diagnostics_level
   USE swan_io_units
   USE swan_esmf_coupling_backend, ONLY: accumulate_exponential_wind_input, esmf_coupling_enabled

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
!     30.82: IJsbrand Haagsma
!     40.41: Marcel Zijlema
!     40.53: Andre van der Westhuysen
!     40.85: Marcel Zijlema
!     41.75: Erick Rogers
!
!  1. Updates
!
!     30.72, Feb. 98: Introduced generic names XCGRID, YCGRID and SPCSIG for SWAN
!     30.82, Oct. 98: Updated description of several variables
!     40.41, Aug. 04: COS(THETA-THETAW) replaced by sumrule to make it cheaper
!     40.41, Oct. 04: common blocks replaced by modules, include files removed
!     40.53, Aug. 04: changes parameters of Yan formulae in case of Alves and
!                     Banner whitecapping method
!     40.85, Aug. 08: store wind input for output purposes
!     41.75, Jan. 19: adding sea ice
!
! 2. Purpose
!
!     Computation of the source term for the wind input for a
!     third generation wind growth model:
!
!     The exponential input term is according to Yan (1987). This
!     input term is valid for the higher frequency part of the
!     spectrum (strongly forced wave components). The expression
!     reduces to the Snyder (1982) expression form for spectral
!     wave components with weak wind forcing and to the Plant (1982)
!     form for more strongly forced wave components.
!
!  3. Method
!
!     The expression reads -->   with  X = Ustar / C
!
!            / /      2                      \
!     Sin = | | 0.04 X + 0.00544 X + 0.000055 | * cos (theta)
!            \ \                             /
!                       \
!              - 0.00031 | sigma * AC2(d,s,x,y)
!                       /
!
!  4. Argument variables
!
! i   SPCDIR: (*,1); spectral directions (radians)                        30.82
!             (*,2); cosine of spectral directions                        30.82
!             (*,3); sine of spectral directions                          30.82
!             (*,4); cosine^2 of spectral directions                      30.82
!             (*,5); cosine*sine of spectral directions                   30.82
!             (*,6); sine^2 of spectral directions                        30.82
! i   SPCSIG: Relative frequencies in computational domain in sigma-space

!     TESTFL : whether the grid point is a test point
!     IPTST  : sequence number of that test point
   LOGICAL, INTENT(IN) :: TESTFL
   INTEGER, INTENT(IN) :: IPTST
   TYPE(spectral_window_t) :: WINDOW
   INTEGER, INTENT(IN) :: IGP
   REAL    SPCDIR(MDC,6)
   REAL    SPCSIG(MSC)

!        IS          Counter of relative frequency band
!        ID          Counter of directional distribution
!        MSC         Maximum counter of relative frequency
!        MDC         Maximum counter of directional distribution
!        IGP         Grid address of the point being computed
!                    (KCGRD(1) in upstream)
!
!        REALS:
!        ---------
!        FPM         Pierson Moskowitz frequecy (WAM)
!        THETA       Spectral direction
!        THETAW      Mean direction of the relative wind vector
!        UFRIC       Wind friction velocity
!        AICELOC     Local ice fraction
!
!        one and more dimensional arrays:
!        ---------------------------------
!        KWAVE     2D    Wavenumber
!        IMATRA    2D    Coefficients of right hand side of matrix
!        WINDOW          Spectral window of the grid point: the maximum
!                        frequency counter in this sweep (ISSTOP) and the
!                        frequency dependent directional counters
!                        (IDCMIN, IDCMAX)
!        ANYWND    1D    Wind input for bin considered
!
!  7. Common blocks used
!
!
!     5. SUBROUTINES CALLING
!
!        SOURCE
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
!     Regarding ICEWIND variable :
!        factor_on_Sin=(1-aice*(1-icewind))    (1)
!        This can be re-written as :
!        factor_on_Sin=awater+aice*icewind     (2)
!        where a_water is open water fraction and a_water+aice==1.0 by definition
!
!     9. STRUCTURE
!
!   ------------------------------------------------------------
!   For every spectral bin that fall within a sweep considered
!     compute the source term and store the results in IMATRA
!   --------------------------------------------------------------
!   End of the subroutine SWIND5
!   --------------------------------------------------------------
!
!     10. SOURCE
!
!************************************************************************

   INTEGER, SAVE :: IENT = 0
   INTEGER :: IDDUM, ID, IS

   REAL     UFRIC  ,THETA  ,THETAW ,SIGMA  ,SWINEB , TEMP3, &
      CTW    ,STW    ,COSDIF , &
      USTAC1 ,USTAC2 ,COF1   ,COF2   ,COF3   ,COF4

   REAL    AC2(MDC,MSC,MCGRD)   , &
      IMATRA(MDC,MSC)      , &
      KWAVE(MSC,MICMAX)    , &
      PLWNDS(MDC,MSC,NPTST)
   REAL    GENC0(MDC,MSC,MGENR)

   REAL, INTENT(IN) :: AICELOC
   REAL    FACTOR_ON_SIN ! See remarks.

   LOGICAL  ANYWND(MDC)

   IF (LTRACE) CALL STRACE (IENT,'SWIND5')

!     *** input according to Yan (1987) ***

   COF1 = 0.04
   COF2 = 0.00544
   COF3 = 0.000055
   COF4 = 0.00031

!     adapted Yan fit for use of Alves and Banner method                  40.53

   IF (IWCAP.EQ.7) THEN
      COF1 = 0.04
      COF2 = 0.00552
      COF3 = 0.000052
      COF4 = 0.000302
   END IF

!     Fast path when all frequencies share one direction range (same_range):
!     return immediately when no active sweep direction has ANYWND (common on
!     upwind sweeps), compute WND_COS only over active directions, hoist the
!     cached segments outside DO IS, vectorise with SIMD, and skip GENC0
!     writes when BUDGET_AT(IGP) is false and IDRAG /= 6 (SURF_ROUGH_ECMWF
!     reads GENC0). Directions with ANYWND = .FALSE. get WND_COS = -1.0E10;
!     since TEMP3 >= 0 and COF4 > 0, MAX(0., ...) masks them to zero without
!     branching inside the SIMD loop.
   IF (.NOT.TESTFL .AND. .NOT.esmf_coupling_enabled .AND. MDC.LE.256 .AND. WINDOW%same_range) THEN
      BLOCK
         REAL :: WND_COS(256), SRC_VAL, ICE_FAC, MAX_WND_COS, SIG_ICE, A_IS, B_IS
         INTEGER :: NSEG, ISEG, IDFIRST(2), IDLAST(2)
         LOGICAL :: STORE_GEN, HAS_WND

         NSEG = WINDOW%nseg
         IDFIRST = WINDOW%seg_first
         IDLAST = WINDOW%seg_last
         HAS_WND = .FALSE.
         DO ISEG = 1, NSEG
            DO ID = IDFIRST(ISEG), IDLAST(ISEG)
               IF (ANYWND(ID)) THEN
                  HAS_WND = .TRUE.
                  EXIT
               END IF
            END DO
            IF (HAS_WND) EXIT
         END DO
         IF (.NOT.HAS_WND) RETURN

         CTW = COS(THETAW)
         STW = SIN(THETAW)
         ICE_FAC = 1.
         IF (AICELOC.GT.0.) ICE_FAC = 1. - AICELOC * (1. - ICEWIND)
         STORE_GEN = BUDGET_AT(IGP) .OR. IDRAG.EQ.6
         MAX_WND_COS = -1.0E10
         DO ISEG = 1, NSEG
            !$OMP SIMD REDUCTION(MAX:MAX_WND_COS)
            DO ID = IDFIRST(ISEG), IDLAST(ISEG)
               WND_COS(ID) = MERGE(SPCDIR(ID,2)*CTW + SPCDIR(ID,3)*STW, -1.0E10, ANYWND(ID))
               MAX_WND_COS = MAX(MAX_WND_COS, WND_COS(ID))
            END DO
         END DO
         IF (MAX_WND_COS.LE.0.) RETURN
         IF (STORE_GEN) THEN
            DO IS = 1, WINDOW%ISSTOP
               SIGMA  = SPCSIG(IS)
               USTAC1 = (UFRIC * KWAVE(IS,1)) / SIGMA
               USTAC2 = USTAC1 * USTAC1
               TEMP3  = COF1 * USTAC2 + COF2 * USTAC1 + COF3
               IF (TEMP3 * MAX_WND_COS .LE. COF4) CYCLE
               SIG_ICE = SIGMA * ICE_FAC
               A_IS    = TEMP3 * SIG_ICE
               B_IS    = COF4 * SIG_ICE
               DO ISEG = 1, NSEG
                  !$OMP SIMD PRIVATE(SWINEB, SRC_VAL)
                  DO ID = IDFIRST(ISEG), IDLAST(ISEG)
                     SWINEB  = MAX(0., A_IS * WND_COS(ID) - B_IS)
                     SRC_VAL = SWINEB * AC2(ID,IS,IGP)
                     IMATRA(ID,IS)  = IMATRA(ID,IS)  + SRC_VAL
                     GENC0(ID,IS,1) = GENC0(ID,IS,1) + SRC_VAL
                  END DO
               END DO
            END DO
         ELSE
            DO IS = 1, WINDOW%ISSTOP
               SIGMA  = SPCSIG(IS)
               USTAC1 = (UFRIC * KWAVE(IS,1)) / SIGMA
               USTAC2 = USTAC1 * USTAC1
               TEMP3  = COF1 * USTAC2 + COF2 * USTAC1 + COF3
               IF (TEMP3 * MAX_WND_COS .LE. COF4) CYCLE
               SIG_ICE = SIGMA * ICE_FAC
               A_IS    = TEMP3 * SIG_ICE
               B_IS    = COF4 * SIG_ICE
               DO ISEG = 1, NSEG
                  !$OMP SIMD PRIVATE(SWINEB)
                  DO ID = IDFIRST(ISEG), IDLAST(ISEG)
                     SWINEB = MAX(0., A_IS * WND_COS(ID) - B_IS)
                     IMATRA(ID,IS) = IMATRA(ID,IS) + SWINEB * AC2(ID,IS,IGP)
                  END DO
               END DO
            END DO
         END IF
      END BLOCK
      RETURN
   END IF

   CTW  = COS(THETAW)
   STW  = SIN(THETAW)
   FACTOR_ON_SIN = (1.-AICELOC*(1.-ICEWIND))
!     Vectorised path when direction bounds vary by frequency (for example in
!     the presence of a current where WINDOW%same_range is false): precompute
!     WND_COS(1:MDC) once, then walk each frequency's contiguous segments in
!     SIMD. The ELSE branch below stays for test points, ESMF coupling or
!     MDC > 256.
   IF (.NOT.TESTFL .AND. .NOT.esmf_coupling_enabled .AND. MDC.LE.256) THEN
      BLOCK
         REAL :: WND_COS(256), SRC_VAL, ICE_FAC
         INTEGER :: NSEG, ISEG, IDFIRST(2), IDLAST(2), DLO, DHI
         LOGICAL :: STORE_GEN
         ICE_FAC = 1.
         IF (AICELOC.GT.0.) ICE_FAC = FACTOR_ON_SIN
         STORE_GEN = BUDGET_AT(IGP) .OR. IDRAG.EQ.6
         !$OMP SIMD
         DO ID = 1, MDC
            WND_COS(ID) = MERGE(SPCDIR(ID,2)*CTW + SPCDIR(ID,3)*STW, -1.0E10, ANYWND(ID))
         END DO
         DO IS = 1, WINDOW%ISSTOP
            SIGMA  = SPCSIG(IS)
            USTAC1 = (UFRIC * KWAVE(IS,1)) / SIGMA
            USTAC2 = USTAC1 * USTAC1
            TEMP3  = COF1 * USTAC2 + COF2 * USTAC1 + COF3
            DLO = WINDOW%IDCMIN(IS)
            DHI = WINDOW%IDCMAX(IS)
            IF (DHI.LT.DLO) CYCLE
            IF (DHI - DLO + 1 .GE. MDC) THEN
               NSEG = 1
               IDFIRST(1) = 1
               IDLAST(1) = MDC
            ELSE IF (DLO.GE.1 .AND. DHI.LE.MDC) THEN
               NSEG = 1
               IDFIRST(1) = DLO
               IDLAST(1) = DHI
            ELSE
               CALL direction_segments(DLO, DHI, NSEG, IDFIRST, IDLAST)
            END IF
            IF (STORE_GEN) THEN
               DO ISEG = 1, NSEG
                  !$OMP SIMD PRIVATE(SWINEB, SRC_VAL)
                  DO ID = IDFIRST(ISEG), IDLAST(ISEG)
                     SWINEB  = MAX(0., (TEMP3 * WND_COS(ID) - COF4) * SIGMA) * ICE_FAC
                     SRC_VAL = SWINEB * AC2(ID,IS,IGP)
                     IMATRA(ID,IS)  = IMATRA(ID,IS)  + SRC_VAL
                     GENC0(ID,IS,1) = GENC0(ID,IS,1) + SRC_VAL
                  END DO
               END DO
            ELSE
               DO ISEG = 1, NSEG
                  !$OMP SIMD PRIVATE(SWINEB)
                  DO ID = IDFIRST(ISEG), IDLAST(ISEG)
                     SWINEB = MAX(0., (TEMP3 * WND_COS(ID) - COF4) * SIGMA) * ICE_FAC
                     IMATRA(ID,IS) = IMATRA(ID,IS) + SWINEB * AC2(ID,IS,IGP)
                  END DO
               END DO
            END IF
         END DO
      END BLOCK
   ELSE
      DO IS = 1, WINDOW%ISSTOP
         SIGMA  = SPCSIG(IS)
         USTAC1 = ( UFRIC * KWAVE(IS,1) ) / SIGMA
         USTAC2 = USTAC1 * USTAC1
         TEMP3  = ( COF1 * USTAC2 + COF2 * USTAC1 + COF3)
         DO IDDUM = WINDOW%IDCMIN(IS), WINDOW%IDCMAX(IS)
            ID = IDDUM
            IF (ID.LT.1) ID = ID + MDC
            IF (ID.GT.MDC) ID = ID - MDC
            IF ( ANYWND(ID) ) THEN
               THETA  = SPCDIR(ID,1)
               COSDIF = SPCDIR(ID,2)*CTW + SPCDIR(ID,3)*STW
               SWINEB = TEMP3 * COSDIF - COF4
               SWINEB = MAX ( 0. , SWINEB * SIGMA )
               IF ( AICELOC.GT.0. ) THEN
                  SWINEB = SWINEB * FACTOR_ON_SIN
               ENDIF
               IMATRA(ID,IS) = IMATRA(ID,IS) + SWINEB * AC2(ID,IS,IGP)
               IF (TESTFL) PLWNDS(ID,IS,IPTST) = PLWNDS(ID,IS,IPTST) + &
                  SWINEB*AC2(ID,IS,IGP)
               GENC0(ID,IS,1) = GENC0(ID,IS,1) + SWINEB*AC2(ID,IS,IGP)
               IF (esmf_coupling_enabled) CALL accumulate_exponential_wind_input(ID, IS, IGP, &
                  SWINEB*AC2(ID,IS,IGP))
            END IF
         ENDDO
      ENDDO
   END IF

!     *** test output ***

   IF (ITEST.GE. 60.AND.TESTFL) THEN
      WRITE(PRINTF,"(' SWIND5: POINT THETAW UFRIC  :',I5,2E12.4)") IGP, THETAW*180./PI, UFRIC
      WRITE(PRINTF,"(' SWIND5: COF1 COF2 COF3 COF4 :',4E12.4)") COF1, COF2, COF3, COF4
      WRITE(PRINTF,*)
   END IF

   RETURN
!     end of subroutine SWIND5
end subroutine SWIND5

end module swan_wind_source
