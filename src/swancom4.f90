
!     SWAN/COMPU   file 4 of 5
!
!
!     PROGRAM SWANCOM4.FOR
!
!
!     This file SWANCOM4 of the main program SWAN
!     include the next subroutines
!
!     *** nonlinear 4 wave-wave interactions ***
!
!     FAC4WW (compute the constants for the nonlinear wave
!             interactions)
!     RANGE4 (compute the counters for the different types of
!             computations for the nonlinear wave interactions)
!     SWSNL1 (nonlinear four wave interactions; semi-implicit and computed
!             for all bins that fall within a sweep with DIA technique.
!             Interaction are calculated per sweep)
!     SWSNL2 (nonlinear four wave interactions; fully explicit and computed
!             for all bins that fall within a sweep with DIA technique.
!             Interaction are calculated per sweep)
!     SWSNL3 (calculate nonlinear four wave interactions fully explicitly
!             for the full circle per iteration by means of DIA approach
!             and store results in auxiliary array MEMNL4)
!     SWSNL4 (calculate nonlinear four wave interactions fully explicitly
!             for the full circle per iteration by means of MDIA approach
!             and store results in auxiliary array MEMNL4)
!     SWSNL8 (calculate nonlinear four wave interactions fully explicitly
!             for the full circle per iteration by means of DIA approach
!             and store results in auxiliary array MEMNL4. Neighbouring
!             interactions are interpolated in piecewise constant manner)
!     FILNL3 (fill main diagonal and right-hand side of the system with
!             results of array MEMNL4)
!
!     SWINTFXNL (interface with SWAN model to compute nonlinear transfer
!                with the XNL method for given action density spectrum)
!
!     *** nonlinear 3 wave-wave interactions ***
!
!     TCOEF   (compute transfer coefficients)
!     FAC3WW  (compute scaling factors for the triad-wave interaction)
!     SWLTA   (triad-wave interactions calculated with the Lumped Triad
!              Approximation of Eldeberky, 1996)
!     SWDCTA  (triad-wave interactions calculated with the Distributed
!              Collinear Triad Approximation of Booij et al, 2009)
!     SWDNCTA (triad-wave interactions calculated with the Distributed
!              NonCollinear Triad Approximation)
!     SWFTIM  (triad-wave interactions calculated using the full integration
!              and the parametrized bispectrum)
!     PEREXC  (includes periodic exchange between first and second harmonics
!              for estimating biphase based on Saprykina et al, 2017)
!     SWBIDW  (compute the biphase based on the parametrization of De Wit, 2022)
!     SWBIPM  (spatially filter the De Wit's biphase)
!
!----------------------------------------------------------------------
!
!******************************************************************

module swan_nonlinear_interactions
   use swan_build_config, only: invariant_checks_enabled
   use swan_triad_state, only: triad_state_t
   use swan_snl4_tables, only: snl4_tables_t
   implicit none(type, external)
   private
   public :: FAC4WW, RANGE4, SWPRE4W, SWSNL1, SWSNL2, SWSNL3, SWSNL4, SWSNL8
   public :: FILNL3, SWINTFXNL, FAC3WW, SWLTA, SWDCTA, SWDNCTA, SWFTIM
   public :: PEREXC, SWBIDW, SWBIPM
contains

SUBROUTINE FAC4WW (XIS   ,SNLC1 , &
   DAL1  ,DAL2  ,DAL3         ,SPCSIG, &
   WWINT ,WWAWG ,WWSWG, SNL4          )

!******************************************************************

   USE swan_integer_powers, ONLY: power11
   USE swan_service_interfaces, ONLY: STRACE
   USE swan_physics_selection
   USE swan_physical_settings
   USE swan_spectral_grid
   USE swan_math_constants
   USE swan_diagnostics_level
   USE swan_io_units

!   --|-----------------------------------------------------------|--
!     | Delft University of Technology                            |
!     | Faculty of Civil Engineering                              |
!     | Fluid Mechanics Section                                   |
!     | P.O. Box 5048, 2600 GA  Delft, The Netherlands            |
!     |                                                           |
!     | Programmers: H.L. Tolman, R.C. Ris                        |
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
!     40.17: IJsbrand Haagsma
!     40.41: Marcel Zijlema
!
!  1. Updates
!
!     30.72, Feb. 98: Introduced generic names XCGRID, YCGRID and SPCSIG for SWAN
!     40.17, Dec. 01: Implementation of Multiple DIA
!     40.41, Sep. 04: compute indices for interactions which will be
!                     interpolated in piecewise constant manner
!     40.41, Oct. 04: common blocks replaced by modules, include files removed
!
!  2. Purpose :
!
!     Calculate interpolation constants for Snl.
!
!  3. Method :
!
!
!  4. Argument variables
!
!     SPCSIG: Relative frequencies in computational domain in sigma-space

   TYPE(snl4_tables_t), INTENT(INOUT) :: SNL4
   REAL    SPCSIG(MSC)

!     INTEGERS:
!     ---------
!     MSC2,MSC1         Auxiliary variables
!     MSC,MDC           Maximum counters in spectral space
!     IDP,IDP1          Positive range for ID
!     IDM,IDM1          Negative range for ID
!     ISP,ISP1          idem for IS
!     ISM,ISM1          idem for IS
!     ISCLW,ISCHG       Minimum and maximum counter for discrete
!                       computations in frequency space
!     ISLOW,ISHGH       Minimum and maximum range in frequency space
!     IDLOW,IDHGH       idem in directional space
!     IS                Frequency counter
!     MSC4MI,MSC4MA     Array dimensions in frequency space
!     MDC4MI,MDC4MA     Array dimensions in direction space
!
!     REALS:
!     ------
!     LAMBDA            Coefficient set 0.25
!     GRAV              Gravitational acceleration
!     SNLC1             Coefficient for the subroutines SWSNLn
!     LAMM2,LAMP2
!     DELTH3,DELTH4     Angles between the interacting wavenumbers
!     DAL1,DAL2,DAL3    Coefficients for the non linear interactions
!     CIDP,CIDM
!     WIDP,WIDP1,WIDM,WIDM1  Weight factors
!     WISP,WISP1,WISM,WISM1  idem
!     AWGn              Interpolation weight factors
!     SWGn              Quadratic interpolation weight factors
!     XIS,XISLN         Difference between succeeding frequencies
!     PI                3.14
!     FREQ              Auxiliary frequency to fill scaling array
!     DDIR,RADE         band width in directional space and factor        34.00
!
!     ARRAYS
!     ------
!     AF11    1D   Scaling frequency (frequency to the power 11), stored in
!                  SNL4 as SNL4%frequency_power_11
!     SNL4         tables of the quadruplet interactions (input/output);
!                  FAC4WW allocates and fills the scaling array AF11 in it
!     WWINT   1D   counters for 4WAVE interactions
!     WWAWG   1D   values for the interpolation
!     WWSWG   1D   vaules for the interpolation
!
!     WWINT ( 1 = IDP    WWAWG ( = AGW1    WWSWG ( = SWG1
!             2 = IDP1           = AWG2            = SWG2
!             3 = IDM            = AWG3            = SWG3
!             4 = IDM1           = AWG4            = SWG4
!             5 = ISP            = AWG5            = SWG5
!             6 = ISP1           = AWG6            = SWG6
!             7 = ISM            = AWG7            = SWG7
!             8 = ISM1           = AWG8 )          = SWG8  )
!             9 = ISLOW
!             10= ISHGH
!             11= ISCLW
!             12= ISCHG
!             13= IDLOW
!             14= IDHGH
!             15= MSC4MI
!             16= MSC4MA
!             17= MDC4MI
!             18= MDC4MA
!             19= MSCMAX
!             20= MDCMAX
!             21= IDPP
!             22= IDMM
!             23= ISPP
!             24= ISMM )
!
!  7. Common blocks used
!
!
!  9. Source code :
!
!     -----------------------------------------------------------------   40.00
!     Calculate :
!       1. counters for frequency and direction for NL-interaction
!       2. weight factors
!       3. the minimum and maximum counter in IS and ID space
!       4. the interpolation weights
!       5. the quadratic interpolation rates
!       6. fill the array for the frequency**11
!     ----------------------------------------------------------
!
!****************************************************************

   INTEGER, SAVE :: IENT = 0
   INTEGER     MSC2  ,MSC1  ,IS    ,IDP   ,IDP1  , &
      IDM   ,IDM1  ,ISP   ,ISP1  ,ISM   ,ISM1  , &
      IDPP  ,IDMM  ,ISPP  ,ISMM  , &
      ISLOW ,ISHGH ,ISCLW ,ISCHG ,IDLOW ,IDHGH , &
      MSCMAX,MDCMAX

   REAL        SNLC1 ,LAMM2 ,LAMP2 ,DELTH3, &
      AUX1  ,DELTH4,DAL1  ,DAL2  ,DAL3  ,CIDP  ,WIDP  , &
      WIDP1 ,CIDM  ,WIDM  ,WIDM1 ,XIS   ,XISLN ,WISP  , &
      WISP1 ,WISM  ,WISM1 ,AWG1  ,AWG2  ,AWG3  ,AWG4  , &
      AWG5  ,AWG6  ,AWG7  ,AWG8  ,SWG1  ,SWG2  ,SWG3  , &
      SWG4  ,SWG5  ,SWG6  ,SWG7  ,SWG8  ,FREQ  , &
      RADE

   REAL       WWAWG(*)               , &
      WWSWG(*)

   INTEGER    WWINT(*)

   IF (LTRACE) CALL STRACE (IENT,'FAC4WW')

   IF (ALLOCATED(SNL4%frequency_power_11)) &
      DEALLOCATE(SNL4%frequency_power_11)

!     *** Compute frequency indices                               ***
!     *** XIS is the relative increment of the relative frequency ***

   MSC2   = INT ( FLOAT(MSC) / 2.0 )
   MSC1   = MSC2 - 1
   XIS    = SPCSIG(MSC2) / SPCSIG(MSC1)

!     *** set values for the nonlinear four-wave interactions ***

   SNLC1  = 1. / (GRAV*GRAV)**2

   LAMM2  = (1.-PQUAD(1))**2
   LAMP2  = (1.+PQUAD(1))**2
   DELTH3 = ACOS( (LAMM2**2+4.-LAMP2**2) / (4.*LAMM2) )
   AUX1   = SIN(DELTH3)
   DELTH4 = ASIN(-AUX1*LAMM2/LAMP2)

   DAL1   = 1. / (((1.+PQUAD(1)))*((1.+PQUAD(1))))**2
   DAL2   = 1. / (((1.-PQUAD(1)))*((1.-PQUAD(1))))**2
   DAL3   = 2. * DAL1 * DAL2

!     *** Compute directional indices in sigma and theta space ***

   CIDP   = ABS(DELTH4/DDIR)
   IDP   = INT(CIDP)
   IDP1  = IDP + 1
   WIDP   = CIDP - REAL(IDP)
   WIDP1  = 1.- WIDP

   CIDM   = ABS(DELTH3/DDIR)
   IDM   = INT(CIDM)
   IDM1  = IDM + 1
   WIDM   = CIDM - REAL(IDM)
   WIDM1  = 1.- WIDM
   XISLN  = LOG( XIS )

   ISP    = INT( LOG(1.+PQUAD(1)) / XISLN )
   ISP1   = ISP + 1
   WISP   = (1.+PQUAD(1) - XIS**ISP) / (XIS**ISP1 - XIS**ISP)
   WISP1  = 1. - WISP

   ISM    = INT( LOG(1.-PQUAD(1)) / XISLN )
   ISM1   = ISM - 1
   WISM   = (XIS**ISM -(1.-PQUAD(1))) / (XIS**ISM - XIS**ISM1)
   WISM1  = 1. - WISM

!     *** Range of calculations ***

   ISLOW =  1  + ISM1
   ISHGH = MSC + ISP1 - ISM1
   ISCLW =  1
   ISCHG = MSC - ISM1
   IDLOW = 1 - MDC - MAX(IDM1,IDP1)
   IDHGH = MDC + MDC + MAX(IDM1,IDP1)

   MSC4MI = ISLOW
   MSC4MA = ISHGH
   MDC4MI = IDLOW
   MDC4MA = IDHGH
   MSCMAX = MSC4MA - MSC4MI + 1
   MDCMAX = MDC4MA - MDC4MI + 1

!     *** Interpolation weights ***

   AWG1   = WIDP  * WISP
   AWG2   = WIDP1 * WISP
   AWG3   = WIDP  * WISP1
   AWG4   = WIDP1 * WISP1

   AWG5   = WIDM  * WISM
   AWG6   = WIDM1 * WISM
   AWG7   = WIDM  * WISM1
   AWG8   = WIDM1 * WISM1

!     *** quadratic interpolation ***

   SWG1   = AWG1**2
   SWG2   = AWG2**2
   SWG3   = AWG3**2
   SWG4   = AWG4**2

   SWG5   = AWG5**2
   SWG6   = AWG6**2
   SWG7   = AWG7**2
   SWG8   = AWG8**2

!     --- determine discrete counters for piecewise                       40.41
!         constant interpolation                                          40.41

   IF (AWG1.LT.AWG2) THEN
      IF (AWG2.LT.AWG3) THEN
         IF (AWG3.LT.AWG4) THEN
            ISPP=ISP
            IDPP=IDP
         ELSE
            ISPP=ISP
            IDPP=IDP1
         END IF
      ELSE IF (AWG2.LT.AWG4) THEN
         ISPP=ISP
         IDPP=IDP
      ELSE
         ISPP=ISP1
         IDPP=IDP
      END IF
   ELSE IF (AWG1.LT.AWG3) THEN
      IF (AWG3.LT.AWG4) THEN
         ISPP=ISP
         IDPP=IDP
      ELSE
         ISPP=ISP
         IDPP=IDP1
      END IF
   ELSE IF (AWG1.LT.AWG4) THEN
      ISPP=ISP
      IDPP=IDP
   ELSE
      ISPP=ISP1
      IDPP=IDP1
   END IF
   IF (AWG5.LT.AWG6) THEN
      IF (AWG6.LT.AWG7) THEN
         IF (AWG7.LT.AWG8) THEN
            ISMM=ISM
            IDMM=IDM
         ELSE
            ISMM=ISM
            IDMM=IDM1
         END IF
      ELSE IF (AWG6.LT.AWG8) THEN
         ISMM=ISM
         IDMM=IDM
      ELSE
         ISMM=ISM1
         IDMM=IDM
      END IF
   ELSE IF (AWG5.LT.AWG7) THEN
      IF (AWG7.LT.AWG8) THEN
         ISMM=ISM
         IDMM=IDM
      ELSE
         ISMM=ISM
         IDMM=IDM1
      END IF
   ELSE IF (AWG5.LT.AWG8) THEN
      ISMM=ISM
      IDMM=IDM
   ELSE
      ISMM=ISM1
      IDMM=IDM1
   END IF

!     *** fill the arrays *

   WWINT(1) = IDP
   WWINT(2) = IDP1
   WWINT(3) = IDM
   WWINT(4) = IDM1
   WWINT(5) = ISP
   WWINT(6) = ISP1
   WWINT(7) = ISM
   WWINT(8) = ISM1
   WWINT(9) = ISLOW
   WWINT(10)= ISHGH
   WWINT(11)= ISCLW
   WWINT(12)= ISCHG
   WWINT(13)= IDLOW
   WWINT(14)= IDHGH
   WWINT(15)= MSC4MI
   WWINT(16)= MSC4MA
   WWINT(17)= MDC4MI
   WWINT(18)= MDC4MA
   WWINT(19)= MSCMAX
   WWINT(20)= MDCMAX
   WWINT(21)= IDPP
   WWINT(22)= IDMM
   WWINT(23)= ISPP
   WWINT(24)= ISMM

   WWAWG(1) = AWG1
   WWAWG(2) = AWG2
   WWAWG(3) = AWG3
   WWAWG(4) = AWG4
   WWAWG(5) = AWG5
   WWAWG(6) = AWG6
   WWAWG(7) = AWG7
   WWAWG(8) = AWG8

   WWSWG(1) = SWG1
   WWSWG(2) = SWG2
   WWSWG(3) = SWG3
   WWSWG(4) = SWG4
   WWSWG(5) = SWG5
   WWSWG(6) = SWG6
   WWSWG(7) = SWG7
   WWSWG(8) = SWG8

   ALLOCATE (SNL4%frequency_power_11(MSC4MI:MSC4MA))

!     *** Fill scaling array (f**11)                     ***
!     *** compute the radian frequency**11 for IS=1, MSC ***

   do IS=1, MSC
      SNL4%frequency_power_11(IS) = power11( SPCSIG(IS) / ( 2. * PI ) )
   end do

!     *** compute the radian frequency for the IS = MSC+1, ISHGH ***

   FREQ   = SPCSIG(MSC) / ( 2. * PI )
   do IS = MSC+1, ISHGH
      FREQ   = FREQ * XIS
      SNL4%frequency_power_11(IS) = power11(FREQ)
   end do

!     *** compute the radian frequency for IS = 0, ISLOW ***

   FREQ   = SPCSIG(1) / ( 2. * PI )
   do IS = 0, ISLOW, -1
      FREQ   = FREQ / XIS
      SNL4%frequency_power_11(IS) = power11(FREQ)
   end do

!     *** test output ***

   IF (ISLOW .LT. MSC4MI .OR. ISHGH .GT. MSC4MA .OR. &
      IDLOW .LT. MDC4MI .OR. IDHGH .GT. MDC4MA) THEN
      WRITE (PRINTF,"( ' ** Error : array bounds and maxima in subr FAC4WW', /,&
            &'            ISL,ISH : ',2I4, '   IDL,IDH : ',2I4, /,'            SMI,SMA : ',2I4, '   DMI,DMA : ',2I4)") &
         ISLOW, ISHGH, IDLOW, IDHGH, &
         MSC4MI,MSC4MA, MDC4MI, MDC4MA
   ENDIF

   IF (ITEST .GE. 40) THEN
      RADE = 360.0 / ( 2. * PI )
      WRITE(PRINTF,*)
      WRITE(PRINTF,*) ' FAC4WW subroutine '
      WRITE(PRINTF,"(' THET3 THET4 DDIR XIS  :',4E12.4)") DELTH4*RADE, DELTH3*RADE, DDIR*RADE, XIS
      WRITE(PRINTF,"(' IDP IDP1 IDM IDM1     :',4I5)") IDP, IDP1, IDM, IDM1
      WRITE(PRINTF,"(' WIDP WIDP1 WIDM WIDM1 :',4E12.4)") WIDP, WIDP1, WIDM, WIDM1
      WRITE (PRINTF,"(' ISP ISP1 ISM ISM1     :',4I5)") ISP, ISP1, ISM, ISM1
      WRITE (PRINTF,"(' WISP WISP1 WISM WISM1 :',4E12.4)") WISP, WISP1, WISM, WISM1
      WRITE(PRINTF,"(' ICLW ICHG             :',2I5)") ISCLW, ISCHG
      WRITE (PRINTF,"(' AWG1 AWG2 AWG3 AWG4   :',4E12.4)") AWG1, AWG2, AWG3, AWG4
      WRITE (PRINTF,"(' AWG5 AWG6 AWG7 AWG8   :',4E12.4)") AWG5, AWG6, AWG7, AWG8
      WRITE (PRINTF,"(' S4MI S4MA D4MI D4MA   :',4I6)") MSC4MI, MSC4MA, MDC4MI, MDC4MA
      WRITE (PRINTF,"(' ISLOW ISHG IDLOW IDHG :',4I5)") ISLOW, ISHGH, IDLOW,IDHGH
      WRITE(PRINTF,*)
   END IF

   RETURN
!     End of FAC4WW
end subroutine FAC4WW

!******************************************************************

SUBROUTINE RANGE4 (WWINT, WINDOW, IXCG, IYCG, TESTFL)

!******************************************************************

   USE swan_service_interfaces, ONLY: STRACE
   USE swan_physics_selection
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
!  0. Authors
!
!     40.00: Nico Booij
!     40.10: IJsbrand Haagsma
!     40.41: Marcel Zijlema
!
!  1. Updates
!
!     40.10, Mar. 00: Made modification for exact quadruplets
!     40.41, Oct. 04: common blocks replaced by modules, include files removed
!
!  2. Purpose :
!
!     calculate the minimum and maximum counters in frequency and
!     directional space which fall with the calculation for the
!     nonlinear wave-wave interactions.
!
!  3. Method :  review for the counters :
!
!                            Frequencies -->
!                 +---+---------------------+---------+- IDHGH
!              d  | 3 :          2          :    2    |
!              i  + - + - - - - - - - - - - + - - - - +- MDC
!              r  |   :                     :         |
!              e  | 3 :  original spectrum  :    1    |
!              c  |   :                     :         |
!              t. + - + - - - - - - - - - - + - - - - +- 1
!                 | 3 :          2          :    2    |
!                 +---+---------------------+---------+- IDLOW
!                 |   |                     |    ^    |
!             ISLOW   1                     MSC  |  ISHGH
!                     ^                          |
!                     |                          |
!                    ISCLW                     ISCHG
!              lowest discrete               highest discrete
!                central bin                   central bin
!
!
!       The directional counters depend on the numerical method that
!       is used.
!
!  4. Parameters :
!
!     INTEGER
!     -------
!     IQUAD         Counter for 4 wave interactions
!     ISLOW,ISHGH   Minimum and maximum counter in frequency space
!     ISCLW,ISCHG   idem for discrete computations
!     IDLOW,IDHGH   Minimum and maximum counters in directional space
!     MSC,MDC       Range of the original arrays
!     ISM1,ISP1,
!     IDM1,IDP1     see subroutine FAC4WW
!     IDDLOW        minimum counter of the bin that is propagated
!                   within a sweep
!     IDDTOP        minimum counter of the bin that is propagated
!                   within a sweep
!
!     array:
!     ------
!     WWINT         counters for the nonlinear interactions
!
!     WWINT ( 1  = IDP      2  = IDP1     3  = IDM     4  = IDM1
!             5  = ISP      6  = ISP1     7  = ISM     8  = ISM1
!             9  = ISLOW    10 = ISHGH    11 = ISCLW   12 = ISCHG
!             13 = IDLOW    14 = IDHGH    15 = MSC4MI  16 = MSC4MA
!             17 = MDC4MI   18 = MDC4MA
!             19 = MSCMAX   20 = MDCMAX )
!
!  5. Subroutines used :
!
!     ---
!
!  6. Called by :
!
!     SOURCE
!
!  7. Common blocks used
!
!
!  9. Source code :
!
!     -----------------------------------------------------------------   40.00
!     Calculate :
!       In absence of a current there are always four sectors
!         equal 90 degrees within a sweep that are propagated
!         Extend the boundaries to calculate the source term
!       In presence of a current and if IDTOT .eq. MDC then calculate
!         boundaries for calculation of interaction using the
!         unfolded area.
!     ----------------------------------------------------------
!
!****************************************************************

!     TESTFL : whether the grid point is a test point
   LOGICAL, INTENT(IN) :: TESTFL
   TYPE(spectral_window_t) :: WINDOW

   INTEGER, SAVE :: IENT = 0
   INTEGER, INTENT(IN) :: IXCG, IYCG

   INTEGER     WWINT(*)

   IF (LTRACE) CALL STRACE (IENT,'RANGE4')

!     *** Range in directional domain ***

   IF ( IQUAD .LT. 3 .AND. IQUAD .GT. 0 ) THEN
!       *** counters based on bins which fall within a sweep ***
      WWINT(13) = WINDOW%IDDLOW - MAX( WWINT(4), WWINT(2) )
      WWINT(14) = WINDOW%IDDTOP + MAX( WWINT(4), WWINT(2) )
   ELSE
!       *** counters initially based on full circle ***
      WWINT(13) = 1   - MAX( WWINT(4), WWINT(2) )
      WWINT(14) = MDC + MAX( WWINT(4), WWINT(2) )
   END IF

!     *** error message ***

   IF (WWINT(9)  .LT. WWINT(15) .OR. WWINT(10) .GT. WWINT(16) .OR. &
      WWINT(13) .LT. WWINT(17) .OR. WWINT(14) .GT. WWINT(18) ) THEN
      WRITE (PRINTF,"( ' ** Error : array bounds and maxima in subr RANGE4, ', ' point ', 2I5, /,&
            &'            ISL,ISH : ',2I4, '   IDL,IDH : ',2I4, /,'            SMI,SMA : ',2I4, '   DMI,DMA : ',2I4)") &
            IXCG, IYCG,WWINT(9) ,WWINT(10) ,WWINT(13) ,WWINT(14),WWINT(15),WWINT(16) ,WWINT(17) ,WWINT(18)
      IF (ITEST.GE.50) WRITE (PRTEST, "(' MSC, MDC, IDDLOW, IDDTOP: ', 4I5)") MSC, MDC, WINDOW%IDDLOW, WINDOW%IDDTOP
   ENDIF

!     test output

   IF (TESTFL .AND. ITEST .GE. 60) THEN
      WRITE(PRTEST,"(' RANGE4: IDM1 IDP1 ISM1 ISP1    :',4I5)") WWINT(4), WWINT(2), WWINT(8), WWINT(6)
      WRITE(PRTEST,"(' RANGE4: ISCLW ISCHG IQUAD      :',3I5)") WWINT(11), WWINT(12), IQUAD
      WRITE (PRTEST,"(' RANGE4: ISLOW ISHGH IDLOW IDHGH:',4I5)") WWINT(9), WWINT(10), WWINT(13), WWINT(14)
      WRITE (PRTEST,"(' RANGE4: MS4MI MS4MA MD4MI MD4MA:',4I5)") WWINT(15), WWINT(16), WWINT(17), WWINT(18)
      WRITE(PRINTF,*)
   END IF

   RETURN
!     End of RANGE4
end subroutine RANGE4

!********************************************************************

SUBROUTINE SWPRE4W (XIS   ,SNLC1 , &
   DAL1  ,DAL2  ,DAL3  ,SPCSIG, &
   WWINT ,WWAWG ,WWSWG, SNL4  )
   USE swan_integer_powers, ONLY: power11
   USE swan_service_interfaces, ONLY: MSGERR, STRACE

!********************************************************************

   USE swan_physics_selection
   USE swan_physical_settings
   USE swan_spectral_grid
   USE swan_math_constants
   USE swan_diagnostics_level
   TYPE(snl4_tables_t), INTENT(INOUT) :: SNL4

!  2. Purpose
!
!     Computes the interaction coefficients of all quadruplets of the
!     MDIA (IQUAD=4) once per computation and caches them in SNL4,
!     so that the source term evaluation does not have to call
!     FAC4WW again for every grid point and quadruplet. The spectral
!     ranges MSC4MI/MSC4MA/MDC4MI/MDC4MA are widened to cover all
!     quadruplets, so work arrays allocated with these bounds fit each
!     of them, and AF11 is filled for that widest range (its values do
!     not depend on the quadruplet)
!
!  4. Argument variables (see FAC4WW)
!
!     All arguments except SPCSIG and SNL4 are output as in FAC4WW; they
!     hold the values of the last quadruplet.
!
!     XIS          ratio of two succeeding relative frequencies
!     SNLC1        coefficient 1/GRAV**4 for the subroutines SWSNLn
!     DAL1         coefficient 1/(1+LAMBDA)**4 for the non linear
!                  interactions
!     DAL2         coefficient 1/(1-LAMBDA)**4
!     DAL3         coefficient 2*DAL1*DAL2
!     SPCSIG       relative frequencies in computational domain in
!                  sigma-space (input)
!     WWINT        counters for the four-wave interactions (see FAC4WW)
!     WWAWG        weight factors for the interpolation
!     WWSWG        quadratic weight factors for the interpolation
!     SNL4         tables of the quadruplet interactions; on input the
!                  number of quadruplets and their lambda values, on
!                  output the cached coefficients of every quadruplet
!                  and AF11 for the widest spectral range

   INTEGER WWINT(24)
   REAL    XIS, SNLC1, DAL1, DAL2, DAL3
   REAL    SPCSIG(MSC)
   REAL    WWAWG(8), WWSWG(8)

!  6. Local variables

   INTEGER IDIA, IS, ISTAT, MI4S, MA4S, MI4D, MA4D, MSCMAX, MDCMAX
   LOGICAL REBUILD
   REAL    FREQ

!     Cache identity. FAC4WW depends on the spectral grid, directional
!     resolution, gravity and the MDIA lambda values. Preserve exact inp
!     copies so a following non-stationary time step can reuse the cache
!     while a changed COMPUTE configuration rebuilds it automatically.
   INTEGER, SAVE :: MDISAV = -1, MSCSAV = -1, MDCSAV = -1
   REAL, SAVE :: DDIRSAV = 0., GRAVSAV = 0., PISAV = 0.
   REAL, SAVE :: XISSAV = 0., SNLSAV = 0.
   REAL, ALLOCATABLE, SAVE :: SIGSAV(:), LAMSAV(:)
   INTEGER, SAVE :: IENT = 0
   IF (LTRACE) CALL STRACE (IENT,'SWPRE4W')

   REBUILD = .TRUE.
   IF ( ALLOCATED(SNL4%cached_indices) .AND. &
      ALLOCATED(SNL4%cached_angular_weights) .AND. &
      ALLOCATED(SNL4%cached_spectral_weights) .AND. &
      ALLOCATED(SNL4%cached_dal1) .AND. ALLOCATED(SNL4%cached_dal2) .AND. &
      ALLOCATED(SNL4%cached_dal3) .AND. &
      ALLOCATED(SNL4%frequency_power_11) .AND. ALLOCATED(SIGSAV) .AND. &
      ALLOCATED(LAMSAV) ) THEN
      IF ( SIZE(SNL4%cached_indices,1).EQ.24 .AND. &
         SIZE(SNL4%cached_indices,2).EQ.SNL4%quadruplet_count .AND. &
         SIZE(SNL4%cached_angular_weights,1).EQ.8 .AND. &
         SIZE(SNL4%cached_angular_weights,2).EQ.SNL4%quadruplet_count .AND. &
         SIZE(SNL4%cached_spectral_weights,1).EQ.8 .AND. &
         SIZE(SNL4%cached_spectral_weights,2).EQ.SNL4%quadruplet_count .AND. &
         SIZE(SNL4%cached_dal1).EQ.SNL4%quadruplet_count .AND. &
         SIZE(SNL4%cached_dal2).EQ.SNL4%quadruplet_count .AND. &
         SIZE(SNL4%cached_dal3).EQ.SNL4%quadruplet_count .AND. &
         SIZE(SIGSAV).EQ.MSC .AND. &
         SIZE(LAMSAV).EQ.SNL4%quadruplet_count ) THEN
         REBUILD = .FALSE.
         IF ( MDISAV.NE.SNL4%quadruplet_count .OR. &
            MSCSAV.NE.MSC .OR. MDCSAV.NE.MDC ) &
            REBUILD = .TRUE.
         IF ( DDIRSAV.NE.DDIR .OR. GRAVSAV.NE.GRAV .OR. PISAV.NE.PI ) &
            REBUILD = .TRUE.
         IF ( .NOT.REBUILD ) THEN
            IF ( ANY(SIGSAV.NE.SPCSIG) .OR. &
               ANY(LAMSAV.NE.SNL4%lambda) ) &
               REBUILD = .TRUE.
         ENDIF
         IF ( .NOT.REBUILD ) THEN
            IF ( LBOUND(SNL4%frequency_power_11,1).NE. &
               SNL4%cached_indices(15,1) .OR. &
               UBOUND(SNL4%frequency_power_11,1).NE. &
               SNL4%cached_indices(16,1) ) REBUILD = .TRUE.
         ENDIF
      ENDIF
   ENDIF

   IF ( .NOT.REBUILD ) THEN
      XIS   = XISSAV
      SNLC1 = SNLSAV
      WWINT(1:24) = SNL4%cached_indices(1:24,SNL4%quadruplet_count)
      WWAWG(1:8) = SNL4%cached_angular_weights(1:8,SNL4%quadruplet_count)
      WWSWG(1:8) = SNL4%cached_spectral_weights(1:8,SNL4%quadruplet_count)
      DAL1 = SNL4%cached_dal1(SNL4%quadruplet_count)
      DAL2 = SNL4%cached_dal2(SNL4%quadruplet_count)
      DAL3 = SNL4%cached_dal3(SNL4%quadruplet_count)
      PQUAD(1) = SNL4%lambda(SNL4%quadruplet_count)
      MSC4MI = SNL4%cached_indices(15,1)
      MSC4MA = SNL4%cached_indices(16,1)
      MDC4MI = SNL4%cached_indices(17,1)
      MDC4MA = SNL4%cached_indices(18,1)
      MSCMAX = SNL4%cached_indices(19,1)
      MDCMAX = SNL4%cached_indices(20,1)
      RETURN
   ENDIF

   IF (ALLOCATED(SNL4%cached_indices)) DEALLOCATE(SNL4%cached_indices)
   IF (ALLOCATED(SNL4%cached_angular_weights)) &
      DEALLOCATE(SNL4%cached_angular_weights)
   IF (ALLOCATED(SNL4%cached_spectral_weights)) &
      DEALLOCATE(SNL4%cached_spectral_weights)
   IF (ALLOCATED(SNL4%cached_dal1)) DEALLOCATE(SNL4%cached_dal1)
   IF (ALLOCATED(SNL4%cached_dal2)) DEALLOCATE(SNL4%cached_dal2)
   IF (ALLOCATED(SNL4%cached_dal3)) DEALLOCATE(SNL4%cached_dal3)
   ISTAT = 0
   ALLOCATE (SNL4%cached_indices(24,SNL4%quadruplet_count), &
      SNL4%cached_angular_weights(8,SNL4%quadruplet_count), &
      SNL4%cached_spectral_weights(8,SNL4%quadruplet_count), &
      SNL4%cached_dal1(SNL4%quadruplet_count), &
      SNL4%cached_dal2(SNL4%quadruplet_count), &
      SNL4%cached_dal3(SNL4%quadruplet_count), &
      STAT=ISTAT)
   IF ( ISTAT.NE.0 ) THEN
      CALL MSGERR (4, &
         'Allocation problem in SWPRE4W: MDIA cache arrays')
      RETURN
   ENDIF

   DO IDIA = 1, SNL4%quadruplet_count
      PQUAD(1) = SNL4%lambda(IDIA)
      CALL FAC4WW (XIS   ,SNLC1 , &
         DAL1  ,DAL2  ,DAL3  ,SPCSIG, &
         WWINT ,WWAWG ,WWSWG, SNL4 )
      SNL4%cached_indices(1:24,IDIA) = WWINT(1:24)
      SNL4%cached_angular_weights(1:8,IDIA) = WWAWG(1:8)
      SNL4%cached_spectral_weights(1:8,IDIA) = WWSWG(1:8)
      SNL4%cached_dal1(IDIA) = DAL1
      SNL4%cached_dal2(IDIA) = DAL2
      SNL4%cached_dal3(IDIA) = DAL3
      IF ( IDIA.EQ.1 ) THEN
         MI4S = MSC4MI
         MA4S = MSC4MA
         MI4D = MDC4MI
         MA4D = MDC4MA
      ELSE
         MI4S = MIN( MI4S, MSC4MI )
         MA4S = MAX( MA4S, MSC4MA )
         MI4D = MIN( MI4D, MDC4MI )
         MA4D = MAX( MA4D, MDC4MA )
      ENDIF
   ENDDO

!     *** widest spectral range over all quadruplets ***

   MSC4MI = MI4S
   MSC4MA = MA4S
   MDC4MI = MI4D
   MDC4MA = MA4D
   MSCMAX = MSC4MA - MSC4MI + 1
   MDCMAX = MDC4MA - MDC4MI + 1

   DO IDIA = 1, SNL4%quadruplet_count
      SNL4%cached_indices(15,IDIA) = MSC4MI
      SNL4%cached_indices(16,IDIA) = MSC4MA
      SNL4%cached_indices(17,IDIA) = MDC4MI
      SNL4%cached_indices(18,IDIA) = MDC4MA
      SNL4%cached_indices(19,IDIA) = MSCMAX
      SNL4%cached_indices(20,IDIA) = MDCMAX
   ENDDO

!     *** refill scaling array (f**11) for the widest range; ***
!     *** the values do not depend on the quadruplet         ***

   IF (ALLOCATED(SNL4%frequency_power_11)) &
      DEALLOCATE(SNL4%frequency_power_11)
   ALLOCATE (SNL4%frequency_power_11(MSC4MI:MSC4MA))
   DO IS = 1, MSC
      SNL4%frequency_power_11(IS) = power11( SPCSIG(IS) / ( 2. * PI ) )
   ENDDO
   FREQ = SPCSIG(MSC) / ( 2. * PI )
   DO IS = MSC+1, MSC4MA
      FREQ = FREQ * XIS
      SNL4%frequency_power_11(IS) = power11(FREQ)
   ENDDO
   FREQ = SPCSIG(1) / ( 2. * PI )
   DO IS = 0, MSC4MI, -1
      FREQ = FREQ / XIS
      SNL4%frequency_power_11(IS) = power11(FREQ)
   ENDDO

!     *** remember the exact cache identity and reusable scalar outputs

   IF (ALLOCATED(SIGSAV)) DEALLOCATE(SIGSAV)
   IF (ALLOCATED(LAMSAV)) DEALLOCATE(LAMSAV)
   ISTAT = 0
   ALLOCATE (SIGSAV(MSC), LAMSAV(SNL4%quadruplet_count), STAT=ISTAT)
   IF ( ISTAT.NE.0 ) THEN
      IF (ALLOCATED(SIGSAV)) DEALLOCATE(SIGSAV)
      IF (ALLOCATED(LAMSAV)) DEALLOCATE(LAMSAV)
      CALL MSGERR (4, &
         'Allocation problem in SWPRE4W: cache identity arrays')
      RETURN
   ENDIF
   SIGSAV = SPCSIG
   LAMSAV = SNL4%lambda
   MDISAV = SNL4%quadruplet_count
   MSCSAV = MSC
   MDCSAV = MDC
   DDIRSAV = DDIR
   GRAVSAV = GRAV
   PISAV   = PI
   XISSAV  = XIS
   SNLSAV  = SNLC1

   RETURN
!     End of SWPRE4W
end subroutine SWPRE4W

!********************************************************************

SUBROUTINE SWSNL1 (DIA_WORKSPACE, WINDOW, WWINT, SPCSIG, KMESPC, FACHFR, DEP2, AC2, IMATDA, IMATRA, &
      PLNL4S, PLNL4D, REDC0, REDC1, AF11, IGP, TESTFL, IPTST)

!********************************************************************

   USE swan_service_interfaces, ONLY: STRACE
   USE swan_source_workspaces, ONLY: dia_workspace_t
   USE swan_physics_selection
   USE swan_computational_grid
   USE swan_spectral_grid
   USE swan_math_constants
   USE swan_test_output
   USE swan_diagnostics_level
   USE swan_io_units

!   --|-----------------------------------------------------------|--
!     | Delft University of Technology                            |
!     | Faculty of Civil Engineering                              |
!     | Fluid Mechanics Section                                   |
!     | P.O. Box 5048, 2600 GA  Delft, The Netherlands            |
!     |                                                           |
!     | Programmers: H.L. Tolman, R.C. Ris                        |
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
!     40.13: Nico Booij
!     40.17: IJsbrand Haagsma
!     40.23: Marcel Zijlema
!     40.41: Marcel Zijlema
!     40.85: Marcel Zijlema
!
!  1. Updates
!
!     30.72, Feb. 98: Introduced generic names XCGRID, YCGRID and SPCSIG for SWAN
!     40.17, Dec. 01: Implentation of Multiple DIA
!     40.23, Aug. 02: some corrections
!     40.41, Oct. 04: common blocks replaced by modules, include files removed
!     40.85, Aug. 08: store quadruplets for output purposes
!
!  2. Purpose
!
!     Calculate non-linear interaction using the discrete interaction
!     approximation (Hasselmann and Hasselmann 1985; WAMDI group 1988),
!     including the diagonal term for the implicit integration.
!
!     The interactions are calculated for all bin's that fall
!     within a sweep. No additional auxiliary array is required (see
!     SWSNL3)
!
!  3. Method
!
!     Discrete interaction approximation.
!
!     Since the domain in directional domain is by definition not
!     periodic, the spectral space can not beforehand
!     folded to the side angles. This can only be done if the
!     full circle has to be calculated
!
!
!                            Frequencies -->
!                 +---+---------------------+---------+- IDHGH
!              d  | 3 :          2          :    2    |
!              i  + - + - - - - - - - - - - + - - - - +- MDC
!              r  |   :                     :         |
!              e  | 3 :  original spectrum  :    1    |
!              c  |   :                     :         |
!              t. + - + - - - - - - - - - - + - - - - +- 1
!                 | 3 :          2          :    2    |
!                 +---+---------------------+---------+- IDLOW
!                 |   |                     |    ^    |
!             ISLOW   1                     MSC  |    ISHGH
!                     ^                          |
!                     |                          |
!                    ISCLW                     ISCHG
!              lowest discrete               highest discrete
!                central bin                   central bin
!
!                            1 : Extra tail added beyond MSC
!                            2 : Spectrum copied outside ID range
!                            3 : Empty bins at low frequencies
!
!     ISLOW =  1  + ISM1
!     ISHGH = MSC + ISP1 - ISM1
!     ISCLW =  1
!     ISCHG = MSC - ISM1
!     IDLOW =  IDDLOW - MAX(IDM1,IDP1)
!     IDHGH =  IDDTOP + MAX(IDM1,IDP1)
!
!     For the meaning of the counters on the right hand side of the
!     above equations see section 4.
!
!  4. Argument variables
!
!     SPCSIG: Relative frequencies in computational domain in sigma-space
!     DIA_WORKSPACE  : work space and coefficients of the DIA, in upstream
!             separate arguments: the proportionality constant SNLC1,
!             the LAMBDA dependend weight factors DAL1, DAL2, DAL3 and
!             the interpolation weights WWAWG, WWSWG (see FAC4WW), the
!             "unfolded" spectrum UE, the interaction contributions SA1
!             and SA2 of the first and second quadruplet (unfolded
!             space), their parts for the diagonal matrix DA1C, DA1P,
!             DA1M, DA2C, DA2P, DA2M, and the source term SFNL and its
!             part for the diagonal matrix DSNL
!     IGP   : grid address of the point being computed
!             (KCGRD(1) in upstream)
!     WINDOW  : spectral window of the grid point: the directional range
!             per frequency (IDCMIN, IDCMAX), the directional range
!             of the sweep (IDDLOW, IDDTOP) and the maximum frequency
!             counter that is propagated (ISSTOP)

!     TESTFL : whether the grid point is a test point
!     IPTST  : sequence number of that test point
   LOGICAL, INTENT(IN) :: TESTFL
   INTEGER, INTENT(IN) :: IPTST
   TYPE(spectral_window_t) :: WINDOW
   INTEGER, INTENT(IN) :: IGP
   REAL, INTENT(IN) :: AF11(MSC4MI:MSC4MA)
   TYPE(dia_workspace_t), INTENT(INOUT) :: DIA_WORKSPACE
   REAL    SPCSIG(MSC)

!     Data in PARAMETER statements :
!     ----------------------------------------------------------------    40.17
!       DIA_WORKSPACE%DAL1, %DAL2, %DAL3
!               Real  LAMBDA dependend weight factors (see FAC4WW)
!       ITHP, ITHP1, ITHM, ITHM1, IFRP, IFRP1, IFRM, IFRM1
!               Int.  Counters of interpolation point relative to
!                     central bin, see figure below (set in FAC4WW).
!       NFRLOW, NFRHGH, NFRCHG, NTHLOW, NTHHGH
!               Int.  Range of calculations, see section 2.
!       AF11    R.A.  Scaling array (Freq**11).
!       AWGn    Real  Interpolation weights, see numbers in fig.
!       SWGn    Real  Id. squared.
!       DIA_WORKSPACE%UE
!               R.A.  "Unfolded" spectrum.
!       DIA_WORKSPACE%SA1, %SA2
!               R.A.  Interaction constribution of first and second
!                       quadr. respectively (unfolded space).
!       DIA_WORKSPACE%DA1C, %DA1P, %DA1M, %DA2C, %DA2P, %DA2M
!               R.A.  Idem for diagonal matrix.
!       PERCIR        full circle or sector
!     ----------------------------------------------------------------    40.17
!
!       Relative offsets of interpolation points around central bin
!       "#" and corresponding numbers of AWGn :
!
!               ISM1  ISM
!                5        7    T |
!          IDM1   +------+     H +
!                 |      |     E |      ISP      ISP1
!                 |   \  |     T |       3           1
!           IDM   +------+     A +        +---------+  IDP1
!                6       \8      |        |         |
!                                |        |  /      |
!                           \    +        +---------+  IDP
!                                |      /4           2
!                              \ |  /
!          -+-----+------+-------#--------+---------+----------+
!                                |           FREQ.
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
!     SOURCE (in SWANCOM1)
!
! 12. Structure
!
!     -------------------------------------------
!       Initialisations.
!       Calculate proportionality constant.
!       Prepare auxiliary spectrum.
!       Calculate interactions :
!       -----------------------------------------
!         Energy at interacting bins
!         Contribution to interactions
!         Fold interactions to side angles
!       -----------------------------------------
!       Put source term together
!     -------------------------------------------
!
! 13. Source text
!
!*************************************************************

   INTEGER, SAVE :: IENT = 0
   INTEGER :: IS, ID, ID0, I, J, JC, IDDUM, IIID, ISLOW, ISHGH, IDLOW, ISP, ISP1, IDP, IDP1, ISM, ISM1, &
         IDHGH, IDM, IDM1, ISCLW, ISCHG, IDCLOW, IDCHGH

!     The counters that RANGE4 recomputes for this grid point and this sweep.
!     They must come from the caller's own copy: DIA_WORKSPACE%WWINT holds the
!     grid-wide table that SWPRE4W filled and that RANGE4 never touches, and its
!     elements 13 and 14 are exactly MDC4MI and MDC4MA -- the allocation bounds
!     of UE and the SA/DA arrays.  Reading them here would make the loops below
!     run from IDLOW - IIID to IDHGH + IIID and write outside those arrays.
   INTEGER :: WWINT(*)

   REAL      X      ,X2     ,CONS   ,FACTOR ,SNLCS1 ,SNLCS2 ,SNLCS3, &
      E00    ,EP1    ,EM1    ,EP2    ,EM2    ,SA1A   ,SA1B  , &
      SA2A   ,SA2B   ,KMESPC ,FACHFR ,AWG1   ,AWG2   ,AWG3  , &
      AWG4   ,AWG5   ,AWG6   ,AWG7   ,AWG8   ,SWG1   ,SWG2  , &
      SWG3   ,SWG4   ,SWG5   ,SWG6   ,SWG7   ,SWG8, JACOBI, SIGPI, PI3, DSNLC

   REAL      AC2(MDC,MSC,MCGRD)                    , &
      DEP2(MCGRD)                           , &
      IMATDA(MDC,MSC)                       , &
      IMATRA(MDC,MSC)                       , &
      PLNL4S(MDC,MSC,NPTST)                 , &
      PLNL4D(MDC,MSC,NPTST)
   REAL :: REDC0 (MDC,MSC,MREDS)
   REAL :: REDC1 (MDC,MSC,MREDS)

   LOGICAL   PERCIR

   LOGICAL   LTSTFL

   IF (LTRACE) CALL STRACE (IENT,'SWSNL1')

!     evaluate the test-output condition once; the per-bin loop below
!     only tests this single flag
   LTSTFL = ITEST.GE.100 .AND. TESTFL

   IDP    = WWINT(1)
   IDP1   = WWINT(2)
   IDM    = WWINT(3)
   IDM1   = WWINT(4)
   ISP    = WWINT(5)
   ISP1   = WWINT(6)
   ISM    = WWINT(7)
   ISM1   = WWINT(8)
   ISLOW  = WWINT(9)
   ISHGH  = WWINT(10)
   ISCLW  = WWINT(11)
   ISCHG  = WWINT(12)
   IDLOW  = WWINT(13)
   IDHGH  = WWINT(14)

   AWG1 = DIA_WORKSPACE%WWAWG(1)
   AWG2 = DIA_WORKSPACE%WWAWG(2)
   AWG3 = DIA_WORKSPACE%WWAWG(3)
   AWG4 = DIA_WORKSPACE%WWAWG(4)
   AWG5 = DIA_WORKSPACE%WWAWG(5)
   AWG6 = DIA_WORKSPACE%WWAWG(6)
   AWG7 = DIA_WORKSPACE%WWAWG(7)
   AWG8 = DIA_WORKSPACE%WWAWG(8)

   SWG1 = DIA_WORKSPACE%WWSWG(1)
   SWG2 = DIA_WORKSPACE%WWSWG(2)
   SWG3 = DIA_WORKSPACE%WWSWG(3)
   SWG4 = DIA_WORKSPACE%WWSWG(4)
   SWG5 = DIA_WORKSPACE%WWSWG(5)
   SWG6 = DIA_WORKSPACE%WWSWG(6)
   SWG7 = DIA_WORKSPACE%WWSWG(7)
   SWG8 = DIA_WORKSPACE%WWSWG(8)

!     *** Calculate factor R(X) to calculate the NL wave-wave ***
!     *** interaction for shallow water                       ***
!     *** DIA_WORKSPACE%SNLC1 = 1/GRAV**4                                   ***

   SNLCS1 = PQUAD(3)
   SNLCS2 = PQUAD(4)
   SNLCS3 = PQUAD(5)
   X      = MAX ( 0.75 * DEP2(IGP) * KMESPC , 0.5 )
   X2     = MAX ( -1.E15, SNLCS3*X)
   CONS   = DIA_WORKSPACE%SNLC1 * ( 1. + SNLCS1/X * (1.-SNLCS2*X) * EXP(X2))
   JACOBI = 2. * PI

!     *** check whether the spectral domain is periodic in ***
!     *** directional space and if so, modify boundaries   ***

   PERCIR = .FALSE.
   IF ( WINDOW%IDDLOW .EQ. 1 .AND. WINDOW%IDDTOP .EQ. MDC ) THEN
!       *** periodic in theta -> spectrum can be folded    ***
!       *** (can only be present in presence of a current) ***
      IDCLOW = 1
      IDCHGH = MDC
      IIID   = 0
      PERCIR = .TRUE.
   ELSE
!       *** different sectors per sweep -> extend range with IIID ***
      IIID   = MAX ( IDM1 , IDP1 )
      IDCLOW = IDLOW
      IDCHGH = IDHGH
   ENDIF

!     Only low-frequency rows are read without first being assigned.
!     DIA_WORKSPACE%SFNL and DIA_WORKSPACE%DSNL are assigned before use; the interaction and diagonal
!     arrays are assigned over ISCLW:ISCHG below.

   DO IDDUM = IDLOW - IIID, IDHGH + IIID
      DO IS = MSC4MI, 0
         DIA_WORKSPACE%UE(IS,IDDUM) = 0.
      ENDDO
   ENDDO
   DO ID = IDLOW, IDHGH
      DO IS = MSC4MI, 0
         DIA_WORKSPACE%SA1(IS,ID)  = 0.
         DIA_WORKSPACE%SA2(IS,ID)  = 0.
         DIA_WORKSPACE%DA1C(IS,ID) = 0.
         DIA_WORKSPACE%DA1P(IS,ID) = 0.
         DIA_WORKSPACE%DA1M(IS,ID) = 0.
         DIA_WORKSPACE%DA2C(IS,ID) = 0.
         DIA_WORKSPACE%DA2P(IS,ID) = 0.
         DIA_WORKSPACE%DA2M(IS,ID) = 0.
      ENDDO
   ENDDO

!     *** Prepare auxiliary spectrum               ***
!     *** set action original spectrum in array DIA_WORKSPACE%UE ***

   DO IDDUM = IDLOW - IIID, IDHGH + IIID
      ID = MOD ( IDDUM - 1 + MDC , MDC ) + 1
      DO IS = 1, MSC
         DIA_WORKSPACE%UE(IS,IDDUM) = AC2(ID,IS,IGP) * SPCSIG(IS) * JACOBI
      ENDDO
   ENDDO

!     *** set values in area 2 for IS > MSC+1  ***

   DO ID = IDLOW - IIID , IDHGH + IIID
      DO IS = MSC+1, ISHGH
         DIA_WORKSPACE%UE (IS,ID) = DIA_WORKSPACE%UE(IS-1,ID) * FACHFR
      ENDDO
   ENDDO

!     *** Calculate interactions      ***
!     *** Energy at interacting bins  ***

   DO IS = ISCLW, ISCHG
      DO ID = IDCLOW, IDCHGH
         E00    =        DIA_WORKSPACE%UE(IS      ,ID      )
         EP1    = AWG1 * DIA_WORKSPACE%UE(IS+ISP1,ID+IDP1) + &
            AWG2 * DIA_WORKSPACE%UE(IS+ISP1,ID+IDP ) + &
            AWG3 * DIA_WORKSPACE%UE(IS+ISP ,ID+IDP1) + &
            AWG4 * DIA_WORKSPACE%UE(IS+ISP ,ID+IDP )
         EM1    = AWG5 * DIA_WORKSPACE%UE(IS+ISM1,ID-IDM1) + &
            AWG6 * DIA_WORKSPACE%UE(IS+ISM1,ID-IDM ) + &
            AWG7 * DIA_WORKSPACE%UE(IS+ISM ,ID-IDM1) + &
            AWG8 * DIA_WORKSPACE%UE(IS+ISM ,ID-IDM )

         EP2    = AWG1 * DIA_WORKSPACE%UE(IS+ISP1,ID-IDP1) + &
            AWG2 * DIA_WORKSPACE%UE(IS+ISP1,ID-IDP ) + &
            AWG3 * DIA_WORKSPACE%UE(IS+ISP ,ID-IDP1) + &
            AWG4 * DIA_WORKSPACE%UE(IS+ISP ,ID-IDP )
         EM2    = AWG5 * DIA_WORKSPACE%UE(IS+ISM1,ID+IDM1) + &
            AWG6 * DIA_WORKSPACE%UE(IS+ISM1,ID+IDM ) + &
            AWG7 * DIA_WORKSPACE%UE(IS+ISM ,ID+IDM1) + &
            AWG8 * DIA_WORKSPACE%UE(IS+ISM ,ID+IDM )

!         *** Contribution to interactions                          ***
!         *** CONS is the shallow water factor for the NL interact. ***

         FACTOR = CONS * AF11(IS) * E00

         SA1A   = E00 * ( EP1*DIA_WORKSPACE%DAL1 + EM1*DIA_WORKSPACE%DAL2 ) * PQUAD(2)
         SA1B   = SA1A - EP1*EM1*DIA_WORKSPACE%DAL3 * PQUAD(2)
         SA2A   = E00 * ( EP2*DIA_WORKSPACE%DAL1 + EM2*DIA_WORKSPACE%DAL2 ) * PQUAD(2)
         SA2B   = SA2A - EP2*EM2*DIA_WORKSPACE%DAL3 * PQUAD(2)

         DIA_WORKSPACE%SA1 (IS,ID) = FACTOR * SA1B
         DIA_WORKSPACE%SA2 (IS,ID) = FACTOR * SA2B

         IF (LTSTFL) THEN
            WRITE(PRINTF,"(' E00 EP1 EM1 EP2 EM2  :',5E11.4)") E00,EP1,EM1,EP2,EM2
            WRITE(PRINTF,"(' SA1A SA1B SA2A SA2B  :',4E11.4)") SA1A,SA1B,SA2A,SA2B
            WRITE(PRINTF,"(' IS ID SA1() SA2()    :',2I4,2E12.4)") IS,ID, &
                  DIA_WORKSPACE%SA1(IS,ID),DIA_WORKSPACE%SA2(IS,ID)
            WRITE(PRINTF,"(' FACTOR               : ',E12.4)") FACTOR
         END IF

         DIA_WORKSPACE%DA1C(IS,ID) = CONS * AF11(IS) * ( SA1A + SA1B )
         DIA_WORKSPACE%DA1P(IS,ID) = FACTOR * ( DIA_WORKSPACE%DAL1*E00 - DIA_WORKSPACE%DAL3*EM1 ) * PQUAD(2)
         DIA_WORKSPACE%DA1M(IS,ID) = FACTOR * ( DIA_WORKSPACE%DAL2*E00 - DIA_WORKSPACE%DAL3*EP1 ) * PQUAD(2)

         DIA_WORKSPACE%DA2C(IS,ID) = CONS * AF11(IS) * ( SA2A + SA2B )
         DIA_WORKSPACE%DA2P(IS,ID) = FACTOR * ( DIA_WORKSPACE%DAL1*E00 - DIA_WORKSPACE%DAL3*EM2 ) * PQUAD(2)
         DIA_WORKSPACE%DA2M(IS,ID) = FACTOR * ( DIA_WORKSPACE%DAL2*E00 - DIA_WORKSPACE%DAL3*EP2 ) * PQUAD(2)
      ENDDO
   ENDDO

!     *** Fold interactions to side angles if spectral domain ***
!     *** is periodic in directional space                    ***

   IF ( PERCIR ) THEN
      DO ID = 1, IDHGH - MDC
         ID0   = 1 - ID
         DO IS = ISCLW, ISCHG
            DIA_WORKSPACE%SA1 (IS,MDC+ID) = DIA_WORKSPACE%SA1 (IS,  ID   )
            DIA_WORKSPACE%SA2 (IS,MDC+ID) = DIA_WORKSPACE%SA2 (IS,  ID   )
            DIA_WORKSPACE%DA1C(IS,MDC+ID) = DIA_WORKSPACE%DA1C(IS,  ID   )
            DIA_WORKSPACE%DA1P(IS,MDC+ID) = DIA_WORKSPACE%DA1P(IS,  ID   )
            DIA_WORKSPACE%DA1M(IS,MDC+ID) = DIA_WORKSPACE%DA1M(IS,  ID   )
            DIA_WORKSPACE%DA2C(IS,MDC+ID) = DIA_WORKSPACE%DA2C(IS,  ID   )
            DIA_WORKSPACE%DA2P(IS,MDC+ID) = DIA_WORKSPACE%DA2P(IS,  ID   )
            DIA_WORKSPACE%DA2M(IS,MDC+ID) = DIA_WORKSPACE%DA2M(IS,  ID   )

            DIA_WORKSPACE%SA1 (IS,  ID0 ) = DIA_WORKSPACE%SA1 (IS, MDC+ID0)
            DIA_WORKSPACE%SA2 (IS,  ID0 ) = DIA_WORKSPACE%SA2 (IS, MDC+ID0)
            DIA_WORKSPACE%DA1C(IS,  ID0 ) = DIA_WORKSPACE%DA1C(IS, MDC+ID0)
            DIA_WORKSPACE%DA1P(IS,  ID0 ) = DIA_WORKSPACE%DA1P(IS, MDC+ID0)
            DIA_WORKSPACE%DA1M(IS,  ID0 ) = DIA_WORKSPACE%DA1M(IS, MDC+ID0)
            DIA_WORKSPACE%DA2C(IS,  ID0 ) = DIA_WORKSPACE%DA2C(IS, MDC+ID0)
            DIA_WORKSPACE%DA2P(IS,  ID0 ) = DIA_WORKSPACE%DA2P(IS, MDC+ID0)
            DIA_WORKSPACE%DA2M(IS,  ID0 ) = DIA_WORKSPACE%DA2M(IS, MDC+ID0)
         ENDDO
      ENDDO
   ENDIF

!     *** Put source term together (To save space I=IS and J=ID ***
!     *** is used)                                              ***

   PI3   = (2. * PI)**3
   DO I = 1, WINDOW%ISSTOP
      SIGPI = SPCSIG(I) * JACOBI
      DO J = WINDOW%IDCMIN(I), WINDOW%IDCMAX(I)
         ID = J
         IF (ID.LT.1) ID = ID + MDC
         IF (ID.GT.MDC) ID = ID - MDC
!        With the full circle (PERCIR) the interactions are there for
!        the directions 1 to MDC and, folded, a few on either side. The
!        range of this frequency can then still be stored with counters
!        below 1 (SWPSEL); those columns are not filled, so take the
!        direction itself as the column.
         JC = J
         IF (PERCIR) JC = ID
         DIA_WORKSPACE%SFNL(I,ID) =   - 2. * ( DIA_WORKSPACE%SA1(I,JC) + DIA_WORKSPACE%SA2(I,JC) ) &
            + AWG1 * ( DIA_WORKSPACE%SA1(I-ISP1,JC-IDP1) + DIA_WORKSPACE%SA2(I-ISP1,JC+IDP1) ) &
            + AWG2 * ( DIA_WORKSPACE%SA1(I-ISP1,JC-IDP ) + DIA_WORKSPACE%SA2(I-ISP1,JC+IDP ) ) &
            + AWG3 * ( DIA_WORKSPACE%SA1(I-ISP ,JC-IDP1) + DIA_WORKSPACE%SA2(I-ISP ,JC+IDP1) ) &
            + AWG4 * ( DIA_WORKSPACE%SA1(I-ISP ,JC-IDP ) + DIA_WORKSPACE%SA2(I-ISP ,JC+IDP ) ) &
            + AWG5 * ( DIA_WORKSPACE%SA1(I-ISM1,JC+IDM1) + DIA_WORKSPACE%SA2(I-ISM1,JC-IDM1) ) &
            + AWG6 * ( DIA_WORKSPACE%SA1(I-ISM1,JC+IDM ) + DIA_WORKSPACE%SA2(I-ISM1,JC-IDM ) ) &
            + AWG7 * ( DIA_WORKSPACE%SA1(I-ISM ,JC+IDM1) + DIA_WORKSPACE%SA2(I-ISM ,JC-IDM1) ) &
            + AWG8 * ( DIA_WORKSPACE%SA1(I-ISM ,JC+IDM ) + DIA_WORKSPACE%SA2(I-ISM ,JC-IDM ) )

         DIA_WORKSPACE%DSNL(I,ID) =   - 2. * ( DIA_WORKSPACE%DA1C(I,JC) + DIA_WORKSPACE%DA2C(I,JC) ) &
            + SWG1 * ( DIA_WORKSPACE%DA1P(I-ISP1,JC-IDP1) + DIA_WORKSPACE%DA2P(I-ISP1,JC+IDP1) ) &
            + SWG2 * ( DIA_WORKSPACE%DA1P(I-ISP1,JC-IDP ) + DIA_WORKSPACE%DA2P(I-ISP1,JC+IDP ) ) &
            + SWG3 * ( DIA_WORKSPACE%DA1P(I-ISP ,JC-IDP1) + DIA_WORKSPACE%DA2P(I-ISP ,JC+IDP1) ) &
            + SWG4 * ( DIA_WORKSPACE%DA1P(I-ISP ,JC-IDP ) + DIA_WORKSPACE%DA2P(I-ISP ,JC+IDP ) ) &
            + SWG5 * ( DIA_WORKSPACE%DA1M(I-ISM1,JC+IDM1) + DIA_WORKSPACE%DA2M(I-ISM1,JC-IDM1) ) &
            + SWG6 * ( DIA_WORKSPACE%DA1M(I-ISM1,JC+IDM ) + DIA_WORKSPACE%DA2M(I-ISM1,JC-IDM ) ) &
            + SWG7 * ( DIA_WORKSPACE%DA1M(I-ISM ,JC+IDM1) + DIA_WORKSPACE%DA2M(I-ISM ,JC-IDM1) ) &
            + SWG8 * ( DIA_WORKSPACE%DA1M(I-ISM ,JC+IDM ) + DIA_WORKSPACE%DA2M(I-ISM ,JC-IDM ) )

!         *** store results in IMATDA and IMATRA ***

         IF(TESTFL) PLNL4S(ID,I,IPTST) = DIA_WORKSPACE%SFNL(I,ID) / SIGPI
         IF (DIA_NEWTON) THEN
!           This fork (BF-62): S(N) = S(N0) - DSNLC (N - N0). DSNL
!           is the derivative of SFNL to the energy of the same bin (with
!           KMESPC and the tail held fixed), and with E = N SIGPI that is
!           already the derivative of the action source SFNL/SIGPI, so no
!           division by PI3. Only a sink is put on the diagonal. The upstream
!           form below (QUADRUPLET 1 ... UPSTREAM) puts DSNL/PI3 on the diagonal without the matching
!           term on the right-hand side, so it converges to a different
!           balance than the explicit DIA (IQUAD 2).
            DSNLC = MAX(0., - DIA_WORKSPACE%DSNL(I,ID))
!           The test-point output gets the same two parts as the solver:
!           PLTSRC adds PLNL4D times the new action density, so that it
!           prints S(N0) + DSNLC (N0 - N). Without the DSNLC N0 part it
!           would print S - DSNLC N, which does not integrate to zero.
            IF(TESTFL) THEN
               PLNL4S(ID,I,IPTST) = DIA_WORKSPACE%SFNL(I,ID) / SIGPI &
                  + DSNLC * AC2(ID,I,IGP)
               PLNL4D(ID,I,IPTST) = - DSNLC
            END IF
            REDC0(ID,I,1) = REDC0(ID,I,1) + DIA_WORKSPACE%SFNL(I,ID) / SIGPI &
               + DSNLC * AC2(ID,I,IGP)
            REDC1(ID,I,1) = REDC1(ID,I,1) - DSNLC

            IMATRA(ID,I) = IMATRA(ID,I) + DIA_WORKSPACE%SFNL(I,ID) / SIGPI &
               + DSNLC * AC2(ID,I,IGP)
            IMATDA(ID,I) = IMATDA(ID,I) + DSNLC
         ELSE
            IF(TESTFL) PLNL4D(ID,I,IPTST) = DIA_WORKSPACE%DSNL(I,ID) / PI3
            REDC0(ID,I,1) = REDC0(ID,I,1) + DIA_WORKSPACE%SFNL(I,ID) / SIGPI
            REDC1(ID,I,1) = REDC1(ID,I,1) + DIA_WORKSPACE%DSNL(I,ID) / PI3

            IMATRA(ID,I) = IMATRA(ID,I) + DIA_WORKSPACE%SFNL(I,ID) / SIGPI
            IMATDA(ID,I) = IMATDA(ID,I) - DIA_WORKSPACE%DSNL(I,ID) / PI3
         END IF

         IF(ITEST.GE.90 .AND. TESTFL) THEN
            WRITE(PRINTF,"(' IS ID SFNL DSNL SPCSIG:',2I4,3E12.4)") I,J, &
                  DIA_WORKSPACE%SFNL(I,ID),DIA_WORKSPACE%DSNL(I,ID), &
               SPCSIG(I)
         END IF

      ENDDO
   ENDDO

!     *** test output ***

   IF (ITEST .GE. 50 .AND. TESTFL) THEN
      WRITE(PRINTF,*)
      WRITE(PRINTF,*) ' SWSNL1 subroutine '
      WRITE(PRINTF,"(' IDP IDP1 IDM IDM1     :',4I5)") IDP, IDP1, IDM, IDM1
      WRITE (PRINTF,"(' ISP ISP1 ISM ISM1     :',4I5)") ISP, ISP1, ISM, ISM1
      WRITE (PRINTF,"(' ISLOW ISHGH IDLOW IDHG:',4I5)") ISLOW, ISHGH, IDLOW,IDHGH
      WRITE(PRINTF,"(' ICLW ICHG IDDLOW IDDTO:',2I5)") ISCLW, ISCHG, WINDOW%IDDLOW, WINDOW%IDDTOP
      WRITE (PRINTF,"(' AWG1 AWG2 AWG3 AWG4   :',4E12.4)") AWG1, AWG2, AWG3, AWG4
      WRITE (PRINTF,"(' AWG5 AWG6 AWG7 AWG8   :',4E12.4)") AWG5, AWG6, AWG7, AWG8
      WRITE (PRINTF,"(' S4MI S4MA D4MI D4MA   :',4I6)") MSC4MI, MSC4MA, MDC4MI, MDC4MA
      WRITE(PRINTF,"(' SNLC1  X  X2  CONS    :',4E12.4)") DIA_WORKSPACE%SNLC1,X,X2,CONS
      WRITE(PRINTF,"(' DEPTH KMESPC FACHFR PI:',4E12.4)") DEP2(IGP),KMESPC, FACHFR, PI
      WRITE(PRINTF,"(' JACOBI                :',E12.4)") JACOBI
      WRITE(PRINTF,*)
   END IF

   RETURN
!     End of the subroutine SWSNL1
end subroutine SWSNL1

!*******************************************************************

SUBROUTINE SWSNL2 (WINDOW, WWINT, WWAWG, UE, SA1, SA2, SPCSIG, SNLC1, DAL1, DAL2, DAL3, SFNL, DEP2, &
      AC2, KMESPC, REDC0, REDC1, IMATDA, IMATRA, FACHFR, PLNL4S, AF11, IGP, TESTFL, IPTST, &
      STORE_REDS, UP_BUF, UM_BUF)

!*******************************************************************

   USE swan_service_interfaces, ONLY: STRACE
   USE swan_avx2_kernels, ONLY: avx2_enabled, swsnl2_fast_avx2
   USE swan_sse2_kernels, ONLY: swsnl2_fast_sse2
   USE swan_physics_selection
   USE swan_computational_grid
   USE swan_spectral_grid
   USE swan_math_constants
   USE swan_test_output
   USE swan_diagnostics_level
   USE swan_io_units

!   --|-----------------------------------------------------------|--
!     | Delft University of Technology                            |
!     | Faculty of Civil Engineering                              |
!     | Fluid Mechanics Section                                   |
!     | P.O. Box 5048, 2600 GA  Delft, The Netherlands            |
!     |                                                           |
!     | Programmers: H.L. Tolman, R.C. Ris                        |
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
!     40.13: Nico Booij
!     40.17: IJsbrand Haagsma
!     40.23: Marcel Zijlema
!     40.41: Marcel Zijlema
!     40.85: Marcel Zijlema
!
!  1. Updates
!
!     30.72, Feb. 98: Introduced generic names XCGRID, YCGRID and SPCSIG for SWAN
!     40.17, Dec. 01: Implemented Multiple DIA
!     40.23, Aug. 02: rhs and main diagonal adjusted according to Patankar-rules
!     40.41, Oct. 04: common blocks replaced by modules, include files removed
!     40.85, Aug. 08: store quadruplets for output purposes
!
!  2. Purpose
!
!     Calculate non-linear interaction using the discrete interaction
!     approximation (Hasselmann and Hasselmann 1985; WAMDI group 1988)
!
!  3. Method
!
!     Discrete interaction approximation.
!
!                            Frequencies -->
!                 +---+---------------------+---------+- IDHGH
!              d  | 3 :          2          :    2    |
!              i  + - + - - - - - - - - - - + - - - - +- MDC
!              r  |   :                     :         |
!              e  | 3 :  original spectrum  :    1    |
!              c  |   :                     :         |
!              t. + - + - - - - - - - - - - + - - - - +- 1
!                 | 3 :          2          :    2    |
!                 +---+---------------------+---------+- IDLOW
!                 |   |                     |     ^   |
!              ISLOW  1                    MSC    |   ISHGH
!                     |                           |
!                   ISCLW                        ISCHG
!              lowest discrete               highest discrete
!                central bin                   central bin
!
!                            1 : Extra tail added beyond MSC
!                            2 : Spectrum copied outside ID range
!                            3 : Empty bins at low frequencies
!
!     ISLOW =  1  + ISM1
!     ISHGH = MSC + ISP1 - ISM1
!     ISCLW =  1
!     ISCHG = MSC - ISM1
!     IDLOW = IDDLOW - MAX(IDM1,IDP1)
!     IDHGH = IDDTOP + MAX(IDM1,IDP1)
!
!       Relative offsets of interpolation points around central bin
!       "#" and corresponding numbers of AWGn :
!
!               ISM1  ISM
!                5        7    T |
!          IDM1   +------+     H +
!                 |      |     E |      ISP      ISP1
!                 |   \  |     T |       3           1
!           IDM   +------+     A +        +---------+  IDP1
!                6       \8      |        |         |
!                                |        |  /      |
!                           \    +        +---------+  IDP
!                                |      /4           2
!                              \ |  /
!          -+-----+------+-------#--------+---------+----------+
!                                |           FREQ.
!
!
!  4. Argument variables
!
!     SPCSIG: Relative frequencies in computational domain in sigma-space
!     AF11  : scaling array (Freq**11), the component frequency_power_11
!             of the quadruplet tables filled by FAC4WW (in upstream a
!             module array of M_SNL4)
!     IGP   : grid address of the point being computed
!             (KCGRD(1) in upstream)
!     WINDOW  : spectral window of the grid point: the directional range
!             per frequency (IDCMIN, IDCMAX), the directional range
!             of the sweep (IDDLOW, IDDTOP) and the maximum frequency
!             counter that is propagated (ISSTOP)

!     TESTFL : whether the grid point is a test point
!     IPTST  : sequence number of that test point
   LOGICAL, INTENT(IN) :: TESTFL
   LOGICAL, INTENT(IN), OPTIONAL :: STORE_REDS
   REAL, INTENT(INOUT), OPTIONAL :: UP_BUF(64, 64), UM_BUF(64, 64)
   INTEGER, INTENT(IN) :: IPTST
   TYPE(spectral_window_t) :: WINDOW
   INTEGER, INTENT(IN) :: IGP
   REAL, INTENT(IN) :: AF11(MSC4MI:MSC4MA)
   REAL    SPCSIG(MSC)

!  7. Common blocks used
!
!
!  8. Subroutines used
!
!     ---
!
!  9. Subroutines calling
!
!     SOURCE (in SWANCOM1)
!
! 12. Structure
!
!     -------------------------------------------
!       Initialisations.
!       Calculate proportionality constant.
!       Prepare auxiliary spectrum.
!       Calculate (unfolded) interactions :
!       -----------------------------------------
!         Energy at interacting bins
!         Contribution to interactions
!         Fold interactions to side angles
!       -----------------------------------------
!       Put source term together
!     -------------------------------------------
!
! 13. Source text
!
!*******************************************************************

   INTEGER, SAVE :: IENT = 0
   INTEGER :: IS, ID, ID0, I, J, IDDUM, IIID, ISLOW, ISHGH, ISP, ISP1, IDP, IDP1, ISM, ISM1, IDM, &
         IDM1, ISCLW, ISCHG, IDLOW, IDHGH, IDCLOW, IDCHGH

   REAL      X      ,X2     ,CONS   ,FACTOR ,SNLCS1 ,SNLCS2 ,SNLCS3 , &
      E00    ,EP1    ,EM1    ,EP2    ,EM2    ,SA1A   ,SA1B   , &
      SA2A   ,SA2B   ,KMESPC ,FACHFR ,AWG1   ,AWG2   ,AWG3   , &
      AWG4   ,AWG5   ,AWG6   ,AWG7   ,AWG8   ,DAL1   ,DAL2   , &
      DAL3, SNLC1, JACOBI, SIGPI

   REAL      AC2(MDC,MSC,MCGRD)                    , &
      DEP2(MCGRD)                           , &
      UE(MSC4MI:MSC4MA , MDC4MI:MDC4MA )    , &
      SA1(MSC4MI:MSC4MA , MDC4MI:MDC4MA )   , &
      SA2(MSC4MI:MSC4MA , MDC4MI:MDC4MA )   , &
      SFNL(MSC4MI:MSC4MA , MDC4MI:MDC4MA)   , &
      IMATRA(MDC,MSC)                       , &
      IMATDA(MDC,MSC)                       , &
      PLNL4S(MDC,MSC,NPTST)                 , &
      WWAWG(*)
   REAL :: REDC0 (MDC,MSC,MREDS)
   REAL :: REDC1 (MDC,MSC,MREDS)

   INTEGER :: WWINT(*)

   LOGICAL   PERCIR

   LOGICAL   LTSTFL, FAST_DONE_SFNL

   IF (LTRACE) CALL STRACE (IENT,'SWSNL2')
   FAST_DONE_SFNL = .FALSE.

!     evaluate the test-output condition once; the per-bin loop below
!     only tests this single flag
   LTSTFL = ITEST.GE.100 .AND. TESTFL

   IDP    = WWINT(1)
   IDP1   = WWINT(2)
   IDM    = WWINT(3)
   IDM1   = WWINT(4)
   ISP    = WWINT(5)
   ISP1   = WWINT(6)
   ISM    = WWINT(7)
   ISM1   = WWINT(8)
   ISLOW  = WWINT(9)
   ISHGH  = WWINT(10)
   ISCLW  = WWINT(11)
   ISCHG  = WWINT(12)
   IDLOW  = WWINT(13)
   IDHGH  = WWINT(14)

   AWG1 = WWAWG(1)
   AWG2 = WWAWG(2)
   AWG3 = WWAWG(3)
   AWG4 = WWAWG(4)
   AWG5 = WWAWG(5)
   AWG6 = WWAWG(6)
   AWG7 = WWAWG(7)
   AWG8 = WWAWG(8)

!     *** Calculate prop. constant.                           ***
!     *** Calculate factor R(X) to calculate the NL wave-wave ***
!     *** interaction for shallow water                       ***
!     *** SNLC1 = 1/GRAV**4                                   ***         40.17

   SNLCS1 = PQUAD(3)
   SNLCS2 = PQUAD(4)
   SNLCS3 = PQUAD(5)
   X      = MAX ( 0.75 * DEP2(IGP) * KMESPC , 0.5 )
   X2     = MAX ( -1.E15, SNLCS3*X)
   CONS   = SNLC1 * ( 1. + SNLCS1/X * (1.-SNLCS2*X) * EXP(X2))
   JACOBI = 2. * PI

!     *** check whether the spectral domain is periodic in ***
!     *** direction space and if so modify boundaries      ***

   PERCIR = .FALSE.
   IF ( WINDOW%IDDLOW .EQ. 1 .AND. WINDOW%IDDTOP .EQ. MDC ) THEN
!       *** periodic in theta -> spectrum can be folded  ***
!       *** (can only occur in presence of a current)    ***
      IDCLOW = 1
      IDCHGH = MDC
      IIID   = 0
      PERCIR = .TRUE.
   ELSE
!       *** different sectors per sweep -> extend range with IIID ***
      IIID   = MAX ( IDM1 , IDP1 )
      IDCLOW = IDLOW
      IDCHGH = IDHGH
   ENDIF

!     Validate the bounds on which the limited initialization below relies.

   IF (invariant_checks_enabled .AND. LTSTFL) THEN
      IF (ISCLW.GT.1 .OR. ISCLW+ISM1.LT.MSC4MI .OR. &
         ISCHG+ISP1.GT.ISHGH .OR. ISHGH.GT.MSC4MA) &
         ERROR STOP 'SWSNL2 frequency-range invariant violated'
      IF (IDLOW-IIID.LT.MDC4MI .OR. IDHGH+IIID.GT.MDC4MA) &
         ERROR STOP 'SWSNL2 UE direction range exceeds workspace'
      IF (IDCLOW-MAX(IDP1,IDM1).LT.IDLOW-IIID .OR. &
         IDCHGH+MAX(IDP1,IDM1).GT.IDHGH+IIID) &
         ERROR STOP 'SWSNL2 interaction direction hull is uninitialized'
      IF (WINDOW%ISSTOP.GT.0) THEN
         IF (1-ISP1.LT.MSC4MI .OR. WINDOW%ISSTOP-ISM1.GT.ISCHG) &
            ERROR STOP 'SWSNL2 source stencil frequency range is invalid'
         IF (MINVAL(WINDOW%IDCMIN(1:WINDOW%ISSTOP))-MAX(IDP1,IDM1).LT.MDC4MI .OR. &
            MAXVAL(WINDOW%IDCMAX(1:WINDOW%ISSTOP))+MAX(IDP1,IDM1).GT.MDC4MA) &
            ERROR STOP 'SWSNL2 source stencil direction range is invalid'
      END IF
   END IF

!     UE, SA1 and SA2 are zeroed once when the thread workspace is made;
!     ISCLW is 1, so rows MSC4MI:0 are never overwritten and stay zero.
   IF (ISCLW.LT.1) THEN
      DO IDDUM = IDLOW - IIID, IDHGH + IIID
         DO IS = MSC4MI, 0
            UE(IS,IDDUM) = 0.
         ENDDO
      ENDDO
      DO ID = IDLOW, IDHGH
         DO IS = MSC4MI, 0
            SA1(IS,ID) = 0.
            SA2(IS,ID) = 0.
         ENDDO
      ENDDO
   END IF

!     *** Prepare auxiliary spectrum               ***
!     *** set action original spectrum in array UE ***

   dia_calc: BLOCK
      INTEGER :: J_LO, J_HI, N_IS, N_ID, NTAIL, K
      INTEGER :: JP_LO, JP_HI, JM_LO, JM_HI, D_MAX, DP_MIN, DP_MAX, DM_MIN, DM_MAX
      INTEGER :: J1_LO, J1_HI, J2_LO, J2_HI, J_BOTH_LO, J_BOTH_HI
      INTEGER :: ISCHG_T, ISHGH_T, UE_LO_T, UE_HI_T
      REAL :: TAIL_FAC(64), FAC_IS(64)
      REAL :: U_TOP, CONS_PQ
      LOGICAL :: TIGHT_RANGE, DO_PAT_L, KEEP_REDS_L

      DP_MIN = MIN(IDP, IDP1)
      DP_MAX = MAX(IDP, IDP1)
      DM_MIN = MIN(IDM, IDM1)
      DM_MAX = MAX(IDM, IDM1)
      D_MAX = MAX(DP_MAX, DM_MAX)

      ISCHG_T = ISCHG
      ISHGH_T = ISHGH
      J_LO = IDLOW - IIID
      J_HI = IDHGH + IIID
      J1_LO = 0; J1_HI = 0; J2_LO = 0; J2_HI = 0
      J_BOTH_LO = 0; J_BOTH_HI = 0
      JP_LO = 0; JP_HI = 0; JM_LO = 0; JM_HI = 0

      TIGHT_RANGE = (.NOT.PERCIR) .AND. (.NOT.LTSTFL) .AND. &
         PRESENT(UP_BUF) .AND. PRESENT(UM_BUF) .AND. &
         IDP.GE.0 .AND. IDP1.GE.0 .AND. IDM.GE.0 .AND. IDM1.GE.0 .AND. &
         WINDOW%ISSTOP.GE.1 .AND. WINDOW%IDDLOW.LE.WINDOW%IDDTOP .AND. &
         (WINDOW%IDDLOW - D_MAX).GE.IDCLOW .AND. (WINDOW%IDDTOP + D_MAX).LE.IDCHGH

      IF (TIGHT_RANGE) THEN
         J1_LO = WINDOW%IDDLOW - DP_MAX
         J1_HI = WINDOW%IDDTOP + DM_MAX
         J2_LO = WINDOW%IDDLOW - DM_MAX
         J2_HI = WINDOW%IDDTOP + DP_MAX
         J_BOTH_LO = MAX(J1_LO, J2_LO)
         J_BOTH_HI = MIN(J1_HI, J2_HI)
         JP_LO = MIN(J1_LO + DP_MIN, J2_LO - DP_MAX)
         JP_HI = MAX(J1_HI + DP_MAX, J2_HI - DP_MIN)
         JM_LO = MIN(J1_LO - DM_MAX, J2_LO + DM_MIN)
         JM_HI = MAX(J1_HI - DM_MIN, J2_HI + DM_MAX)
         UE_LO_T = MIN(J1_LO, J2_LO, JP_LO, JM_LO)
         UE_HI_T = MAX(J1_HI, J2_HI, JP_HI, JM_HI)
         ISCHG_T = MIN(ISCHG, WINDOW%ISSTOP - MIN(0, ISP, ISP1, ISM, ISM1))
         ISHGH_T = MIN(ISHGH, ISCHG_T + MAX(0, ISP, ISP1, ISM, ISM1))
         N_IS = ISCHG_T - ISCLW + 1
         N_ID = UE_HI_T - UE_LO_T + 1
         IF (N_IS.GE.1 .AND. N_IS.LE.64 .AND. N_ID.GE.1 .AND. N_ID.LE.64 .AND. &
            UE_LO_T.GE.J_LO .AND. UE_HI_T.LE.J_HI) THEN
            J_LO = UE_LO_T
            J_HI = UE_HI_T
         ELSE
            TIGHT_RANGE = .FALSE.
            ISCHG_T = ISCHG
            ISHGH_T = ISHGH
         END IF
      END IF

      N_IS = ISCHG_T - ISCLW + 1
      N_ID = J_HI - J_LO + 1
      CONS_PQ = CONS * PQUAD(2)
      KEEP_REDS_L = .TRUE.
      IF (PRESENT(STORE_REDS)) KEEP_REDS_L = STORE_REDS
      DO_PAT_L = .NOT.TESTFL .AND. .NOT.KEEP_REDS_L

      IF (.NOT.LTSTFL .AND. PRESENT(UP_BUF) .AND. PRESENT(UM_BUF) .AND. &
         (TIGHT_RANGE .OR. (N_IS.GE.1 .AND. N_IS.LE.64 .AND. N_ID.GE.1 .AND. N_ID.LE.64 .AND. &
         IDCLOW - D_MAX.GE.J_LO .AND. IDCHGH + D_MAX.LE.J_HI))) THEN
         IF (avx2_enabled) THEN
            CALL swsnl2_fast_avx2( &
               MDC, MSC, MCGRD, IGP, MSC4MI, MSC4MA, MDC4MI, MDC4MA, &
               J_LO, J_HI, WINDOW%IDDLOW, WINDOW%IDDTOP, IDCLOW, IDCHGH, IDHGH, &
               ISCLW, ISCHG_T, ISHGH_T, WINDOW%ISSTOP, N_IS, &
               TIGHT_RANGE, PERCIR, DO_PAT_L, WINDOW%same_range, &
               J1_LO, J1_HI, J2_LO, J2_HI, J_BOTH_LO, J_BOTH_HI, &
               JP_LO, JP_HI, JM_LO, JM_HI, DP_MAX, DM_MAX, &
               ISP, ISP1, ISM, ISM1, IDP, IDP1, IDM, IDM1, &
               WINDOW%nseg, WINDOW%seg_first, WINDOW%seg_last, WINDOW%IDCMIN, WINDOW%IDCMAX, &
               CONS_PQ, DAL1, DAL2, DAL3, JACOBI, FACHFR, &
               AWG1, AWG2, AWG3, AWG4, AWG5, AWG6, AWG7, AWG8, &
               AF11, SPCSIG, AC2, UE, SA1, SA2, SFNL, IMATRA, IMATDA, UP_BUF, UM_BUF)
         ELSE
            CALL swsnl2_fast_sse2( &
               MDC, MSC, MCGRD, IGP, MSC4MI, MSC4MA, MDC4MI, MDC4MA, &
               J_LO, J_HI, WINDOW%IDDLOW, WINDOW%IDDTOP, IDCLOW, IDCHGH, IDHGH, &
               ISCLW, ISCHG_T, ISHGH_T, WINDOW%ISSTOP, N_IS, &
               TIGHT_RANGE, PERCIR, DO_PAT_L, WINDOW%same_range, &
               J1_LO, J1_HI, J2_LO, J2_HI, J_BOTH_LO, J_BOTH_HI, &
               JP_LO, JP_HI, JM_LO, JM_HI, DP_MAX, DM_MAX, &
               ISP, ISP1, ISM, ISM1, IDP, IDP1, IDM, IDM1, &
               WINDOW%nseg, WINDOW%seg_first, WINDOW%seg_last, WINDOW%IDCMIN, WINDOW%IDCMAX, &
               CONS_PQ, DAL1, DAL2, DAL3, JACOBI, FACHFR, &
               AWG1, AWG2, AWG3, AWG4, AWG5, AWG6, AWG7, AWG8, &
               AF11, SPCSIG, AC2, UE, SA1, SA2, SFNL, IMATRA, IMATDA, UP_BUF, UM_BUF)
         END IF
         IF (DO_PAT_L .AND. WINDOW%ISSTOP.LE.64) RETURN
         FAST_DONE_SFNL = .TRUE.
         EXIT dia_calc
      END IF

      NTAIL = ISHGH_T - MSC
!     Copy groups of neighbouring directions into contiguous frequency
!     columns of UE. Split at the seam once per group of directions and
!     compute the frequency factor once for the whole copy.
      IF (J_HI.GE.J_LO .AND. (J_HI - J_LO + 1).LE.96 .AND. MSC.LE.SIZE(FAC_IS)) THEN
         BLOCK
            INTEGER :: FIRST_ID, LAST_J
            !$OMP SIMD
            DO IS = 1, MSC
               FAC_IS(IS) = SPCSIG(IS) * JACOBI
            END DO
            J = J_LO
            FIRST_ID = MODULO(J_LO - 1, MDC) + 1
            DO WHILE (J.LE.J_HI)
               LAST_J = MIN(J_HI, J + MDC - FIRST_ID)
               DO WHILE (J + 3.LE.LAST_J)
                  !$OMP SIMD
                  DO IS = 1, MSC
                     UE(IS,J)   = AC2(FIRST_ID,  IS,IGP) * FAC_IS(IS)
                     UE(IS,J+1) = AC2(FIRST_ID+1,IS,IGP) * FAC_IS(IS)
                     UE(IS,J+2) = AC2(FIRST_ID+2,IS,IGP) * FAC_IS(IS)
                     UE(IS,J+3) = AC2(FIRST_ID+3,IS,IGP) * FAC_IS(IS)
                  END DO
                  J = J + 4
                  FIRST_ID = FIRST_ID + 4
               END DO
               DO WHILE (J.LE.LAST_J)
                  !$OMP SIMD
                  DO IS = 1, MSC
                     UE(IS,J) = AC2(FIRST_ID,IS,IGP) * FAC_IS(IS)
                  END DO
                  J = J + 1
                  FIRST_ID = FIRST_ID + 1
               END DO
               FIRST_ID = 1
            END DO
         END BLOCK
      ELSE IF (J_HI.GE.J_LO .AND. (J_HI - J_LO + 1).LE.96) THEN
         BLOCK
            INTEGER :: ID_MAP(96), N_UE, K_UE
            REAL :: SIG_J
            N_UE = J_HI - J_LO + 1
            DO K_UE = 1, N_UE
               ID_MAP(K_UE) = MODULO(J_LO + K_UE - 2, MDC) + 1
            END DO
            DO IS = 1, MSC
               SIG_J = SPCSIG(IS) * JACOBI
               DO K_UE = 1, N_UE
                  UE(IS, J_LO + K_UE - 1) = AC2(ID_MAP(K_UE), IS, IGP) * SIG_J
               END DO
            END DO
         END BLOCK
      ELSE
         DO IDDUM = J_LO, J_HI
            ID = MOD ( IDDUM - 1 + MDC , MDC ) + 1
            DO IS = 1, MSC
               UE(IS,IDDUM) = AC2(ID,IS,IGP) * SPCSIG(IS) * JACOBI
            END DO
         END DO
      END IF

!     *** set values in the areas 2 for IS > MSC+1 ***
!     Precompute FACHFR**k once so the high-frequency tail fills in SIMD
!     instead of running a serial multiply recurrence per direction.

      IF (NTAIL.GE.1 .AND. NTAIL.LE.64) THEN
         TAIL_FAC(1) = FACHFR
         DO K = 2, NTAIL
            TAIL_FAC(K) = TAIL_FAC(K - 1) * FACHFR
         END DO
         DO ID = J_LO, J_HI
            U_TOP = UE(MSC, ID)
            !$OMP SIMD
            DO K = 1, NTAIL
               UE(MSC + K, ID) = U_TOP * TAIL_FAC(K)
            END DO
         END DO
      ELSE IF (NTAIL.GE.1) THEN
         DO ID = J_LO, J_HI
            DO IS = MSC + 1, ISHGH_T
               UE(IS, ID) = UE(IS - 1, ID) * FACHFR
            END DO
         END DO
      END IF

!     *** Calculate interactions      ***
!     *** Energy at interacting bins  ***
!     General fallback when tracing (LTSTFL) is active, UP_BUF/UM_BUF
!     was not supplied, or the spectral window exceeds the 64x64 fast
!     kernel buffers.

      DO ID = IDCLOW , IDCHGH
!        the values of one bin are named private, so that the loop does
!        not rest on the compiler finding that out for itself
         !$OMP SIMD PRIVATE(E00, EP1, EM1, EP2, EM2, FACTOR, SA1A, SA1B, SA2A, SA2B)
         DO IS = ISCLW, ISCHG
            E00    =        UE(IS      ,ID      )
            EP1    = AWG1 * UE(IS+ISP1,ID+IDP1) + &
               AWG2 * UE(IS+ISP1,ID+IDP ) + &
               AWG3 * UE(IS+ISP ,ID+IDP1) + &
               AWG4 * UE(IS+ISP ,ID+IDP )
            EM1    = AWG5 * UE(IS+ISM1,ID-IDM1) + &
               AWG6 * UE(IS+ISM1,ID-IDM ) + &
               AWG7 * UE(IS+ISM ,ID-IDM1) + &
               AWG8 * UE(IS+ISM ,ID-IDM )

            EP2    = AWG1 * UE(IS+ISP1,ID-IDP1) + &
               AWG2 * UE(IS+ISP1,ID-IDP ) + &
               AWG3 * UE(IS+ISP ,ID-IDP1) + &
               AWG4 * UE(IS+ISP ,ID-IDP )
            EM2    = AWG5 * UE(IS+ISM1,ID+IDM1) + &
               AWG6 * UE(IS+ISM1,ID+IDM ) + &
               AWG7 * UE(IS+ISM ,ID+IDM1) + &
               AWG8 * UE(IS+ISM ,ID+IDM )

!           *** Contribution to interactions                          ***
!           *** CONS is the shallow water factor for the NL interact. ***

            FACTOR = CONS_PQ * AF11(IS) * E00

            SA1A   = E00 * ( EP1*DAL1 + EM1*DAL2 )
            SA1B   = SA1A - EP1*EM1*DAL3
            SA2A   = E00 * ( EP2*DAL1 + EM2*DAL2 )
            SA2B   = SA2A - EP2*EM2*DAL3

            SA1 (IS,ID) = FACTOR * SA1B
            SA2 (IS,ID) = FACTOR * SA2B
         END DO
      END DO
   END BLOCK dia_calc

!     Keep diagnostic output out of the vectorizable production loop.
!     The scalar quantities are recomputed only when detailed tracing is
!     requested; SA1 and SA2 retain the values from the production loop.

   IF (LTSTFL) THEN
      DO IS = ISCLW, ISCHG
         DO ID = IDCLOW , IDCHGH
            E00    =        UE(IS      ,ID      )
            EP1    = AWG1 * UE(IS+ISP1,ID+IDP1) + &
               AWG2 * UE(IS+ISP1,ID+IDP ) + &
               AWG3 * UE(IS+ISP ,ID+IDP1) + &
               AWG4 * UE(IS+ISP ,ID+IDP )
            EM1    = AWG5 * UE(IS+ISM1,ID-IDM1) + &
               AWG6 * UE(IS+ISM1,ID-IDM ) + &
               AWG7 * UE(IS+ISM ,ID-IDM1) + &
               AWG8 * UE(IS+ISM ,ID-IDM )
            EP2    = AWG1 * UE(IS+ISP1,ID-IDP1) + &
               AWG2 * UE(IS+ISP1,ID-IDP ) + &
               AWG3 * UE(IS+ISP ,ID-IDP1) + &
               AWG4 * UE(IS+ISP ,ID-IDP )
            EM2    = AWG5 * UE(IS+ISM1,ID+IDM1) + &
               AWG6 * UE(IS+ISM1,ID+IDM ) + &
               AWG7 * UE(IS+ISM ,ID+IDM1) + &
               AWG8 * UE(IS+ISM ,ID+IDM )
            FACTOR = CONS * AF11(IS) * E00
            SA1A   = E00 * ( EP1*DAL1 + EM1*DAL2 ) * PQUAD(2)
            SA1B   = SA1A - EP1*EM1*DAL3 * PQUAD(2)
            SA2A   = E00 * ( EP2*DAL1 + EM2*DAL2 ) * PQUAD(2)
            SA2B   = SA2A - EP2*EM2*DAL3 * PQUAD(2)
            WRITE(PRINTF,"(' E00 EP1 EM1 EP2 EM2  :',5E11.4)") E00,EP1,EM1,EP2,EM2
            WRITE(PRINTF,"(' SA1A SA1B SA2A SA2B  :',4E11.4)") SA1A,SA1B,SA2A,SA2B
            WRITE(PRINTF,"(' IS ID SA1() SA2()    :',2I4,2E12.4)") IS,ID,SA1(IS,ID),SA2(IS,ID)
            WRITE(PRINTF,"(' FACTOR ISLOW         : ',E12.4,I4)") FACTOR ,ISLOW
         ENDDO
      ENDDO
   END IF

!     *** Fold interactions to side angles if spectral domain ***
!     *** is periodic in directional space                    ***

   IF (.NOT.FAST_DONE_SFNL) THEN
      IF ( PERCIR ) THEN
         DO ID = 1, IDHGH - MDC
            ID0   = 1 - ID
            DO IS = ISCLW, ISCHG
               SA1 (IS,MDC+ID) = SA1 (IS ,  ID    )
               SA2 (IS,MDC+ID) = SA2 (IS ,  ID    )
               SA1 (IS,  ID0 ) = SA1 (IS , MDC+ID0)
               SA2 (IS,  ID0 ) = SA2 (IS , MDC+ID0)
            ENDDO
         ENDDO
      ENDIF

!     *** Put source term together. Keep this arithmetic stencil ***
!     *** separate from the sign-dependent Patankar update below ***
!     *** so the compiler can optimize both loops independently.  ***
!
!     The loop over the frequencies is the inner one: that is the order
!     in which SA1, SA2 and SFNL lie in memory, so that the processor can
!     take several frequencies in one instruction. It covers all
!     directions of the sweep, IDDLOW to IDDTOP, at every frequency. With
!     a current a frequency can have a smaller range, IDCMIN to IDCMAX;
!     the update below uses only that range. With the full circle
!     (PERCIR) that range can be stored with counters below 1 (SWPSEL),
!     for which SA1 and SA2 are not filled; IDDLOW to IDDTOP is then 1 to
!     MDC, which is filled.

      DO J = WINDOW%IDDLOW, WINDOW%IDDTOP
         ID = J
         IF (ID.LT.1) ID = ID + MDC
         IF (ID.GT.MDC) ID = ID - MDC
         !$OMP SIMD
         DO I = 1, WINDOW%ISSTOP
            SFNL(I,ID) =   - 2. * ( SA1(I,J) + SA2(I,J) ) &
               + AWG1 * ( SA1(I-ISP1,J-IDP1) + SA2(I-ISP1,J+IDP1) ) &
               + AWG2 * ( SA1(I-ISP1,J-IDP ) + SA2(I-ISP1,J+IDP ) ) &
               + AWG3 * ( SA1(I-ISP ,J-IDP1) + SA2(I-ISP ,J+IDP1) ) &
               + AWG4 * ( SA1(I-ISP ,J-IDP ) + SA2(I-ISP ,J+IDP ) ) &
               + AWG5 * ( SA1(I-ISM1,J+IDM1) + SA2(I-ISM1,J-IDM1) ) &
               + AWG6 * ( SA1(I-ISM1,J+IDM ) + SA2(I-ISM1,J-IDM ) ) &
               + AWG7 * ( SA1(I-ISM ,J+IDM1) + SA2(I-ISM ,J-IDM1) ) &
               + AWG8 * ( SA1(I-ISM ,J+IDM ) + SA2(I-ISM ,J-IDM ) )
         END DO
      END DO
   END IF

!     *** Store results in rhs and main diagonal according to ***
!     *** Patankar rules.                                      ***

   BLOCK
      LOGICAL :: KEEP_REDS
      REAL :: SVAL, INV_SIGPI
      KEEP_REDS = .TRUE.
      IF (PRESENT(STORE_REDS)) KEEP_REDS = STORE_REDS
!     Both branches multiply by the inverse of SIGPI instead of dividing
!     by it (upstream divides; that rounds differently in the last bit).
!     They must do the same: when one multiplied and the other divided,
!     the wave height depended on whether the output asked for the
!     redistribution budget, which takes the branch below.
      IF (.NOT.TESTFL .AND. .NOT.KEEP_REDS) THEN
         BLOCK
            INTEGER :: NSEG, ISEG, IDFIRST(2), IDLAST(2), DLO, DHI
            REAL :: SF_V, GAIN, LOSS
            IF (WINDOW%same_range) THEN
!              Reuse WINDOW's cached contiguous segments outside the IS loop
!              so IMATRA/IMATDA are updated at unit stride over ID with zero
!              per-frequency segment lookups.
               NSEG = WINDOW%nseg
               IDFIRST = WINDOW%seg_first
               IDLAST = WINDOW%seg_last
               IF (WINDOW%ISSTOP.LE.64) THEN
                  BLOCK
                     REAL :: SIGPI_A(64), INV_SIGPI_A(64)
                     !$OMP SIMD
                     DO I = 1, WINDOW%ISSTOP
                        SIGPI_A(I) = SPCSIG(I) * JACOBI
                        INV_SIGPI_A(I) = 1. / SIGPI_A(I)
                     END DO
                     DO ISEG = 1, NSEG
                        DO I = 1, WINDOW%ISSTOP
                           SIGPI = SIGPI_A(I)
                           INV_SIGPI = INV_SIGPI_A(I)
                           !$OMP SIMD PRIVATE(SF_V, GAIN, LOSS)
                           DO ID = IDFIRST(ISEG), IDLAST(ISEG)
                              SF_V = SFNL(I,ID)
                              GAIN = IMATRA(ID,I) + SF_V * INV_SIGPI
                              LOSS = IMATDA(ID,I) - SF_V / MAX(1.E-18, AC2(ID,I,IGP)*SIGPI)
                              IMATRA(ID,I) = MERGE(GAIN, IMATRA(ID,I), SF_V.GT.0.)
                              IMATDA(ID,I) = MERGE(IMATDA(ID,I), LOSS, SF_V.GT.0.)
                           END DO
                        END DO
                     END DO
                  END BLOCK
               ELSE
                  DO I = 1, WINDOW%ISSTOP
                     SIGPI = SPCSIG(I) * JACOBI
                     INV_SIGPI = 1. / SIGPI
                     DO ISEG = 1, NSEG
                        !$OMP SIMD PRIVATE(SF_V, GAIN, LOSS)
                        DO ID = IDFIRST(ISEG), IDLAST(ISEG)
                           SF_V = SFNL(I,ID)
                           GAIN = IMATRA(ID,I) + SF_V * INV_SIGPI
                           LOSS = IMATDA(ID,I) - SF_V / MAX(1.E-18, AC2(ID,I,IGP)*SIGPI)
                           IMATRA(ID,I) = MERGE(GAIN, IMATRA(ID,I), SF_V.GT.0.)
                           IMATDA(ID,I) = MERGE(IMATDA(ID,I), LOSS, SF_V.GT.0.)
                        END DO
                     END DO
                  END DO
               END IF
            ELSE
               DO I = 1, WINDOW%ISSTOP
                  SIGPI = SPCSIG(I) * JACOBI
                  INV_SIGPI = 1. / SIGPI
                  DLO = WINDOW%IDCMIN(I)
                  DHI = WINDOW%IDCMAX(I)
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
                  DO ISEG = 1, NSEG
!                    Compute both values before selecting the update, so that
!                    gfortran can use SIMD for the same bins.
                     !$OMP SIMD PRIVATE(SF_V, GAIN, LOSS)
                     DO ID = IDFIRST(ISEG), IDLAST(ISEG)
                        SF_V = SFNL(I,ID)
                        GAIN = IMATRA(ID,I) + SF_V * INV_SIGPI
                        LOSS = IMATDA(ID,I) - SF_V / MAX(1.E-18, AC2(ID,I,IGP)*SIGPI)
                        IMATRA(ID,I) = MERGE(GAIN, IMATRA(ID,I), SF_V.GT.0.)
                        IMATDA(ID,I) = MERGE(IMATDA(ID,I), LOSS, SF_V.GT.0.)
                     END DO
                  END DO
               END DO
            END IF
         END BLOCK
      ELSE
         DO I = 1, WINDOW%ISSTOP
            SIGPI = SPCSIG(I) * JACOBI
            INV_SIGPI = 1. / SIGPI
            ID = MOD ( WINDOW%IDCMIN(I) - 2 + MDC , MDC ) + 1
            DO J = WINDOW%IDCMIN(I), WINDOW%IDCMAX(I)
               ID = ID + 1
               IF (ID.GT.MDC) ID = 1
               IF (TESTFL) PLNL4S(ID,I,IPTST) = SFNL(I,ID) * INV_SIGPI
               IF (SFNL(I,ID).GT.0.) THEN
                  SVAL = SFNL(I,ID) * INV_SIGPI
                  IMATRA(ID,I) = IMATRA(ID,I) + SVAL
                  IF (KEEP_REDS) REDC0(ID,I,1) = REDC0(ID,I,1) + SVAL
               ELSE
                  SVAL = SFNL(I,ID) / MAX(1.E-18, AC2(ID,I,IGP)*SIGPI)
                  IMATDA(ID,I) = IMATDA(ID,I) - SVAL
                  IF (KEEP_REDS) REDC1(ID,I,1) = REDC1(ID,I,1) + SVAL
               END IF
            ENDDO
         ENDDO
      END IF
   END BLOCK

!     *** test output ***

   IF (ITEST .GE. 40 .AND. TESTFL) THEN
      WRITE(PRINTF,*) ' SWSNL2 subroutine '
      WRITE(PRINTF,"(' IDP IDP1 IDM IDM1     :',4I5)") IDP, IDP1, IDM, IDM1
      WRITE (PRINTF,"(' ISP ISP1 ISM ISM1     :',4I5)") ISP, ISP1, ISM, ISM1
      WRITE (PRINTF,"(' ISHG IDDLOW IDDTOP    :',3I5)") ISHGH, WINDOW%IDDLOW, WINDOW%IDDTOP
      WRITE(PRINTF,"(' ICLW ICHG IDLOW IDHGH :',4I5)") ISCLW, ISCHG, IDLOW, IDHGH
      WRITE (PRINTF,"(' AWG1 AWG2 AWG3 AWG4   :',4E12.4)") AWG1, AWG2, AWG3, AWG4
      WRITE (PRINTF,"(' AWG5 AWG6 AWG7 AWG8   :',4E12.4)") AWG5, AWG6, AWG7, AWG8
      WRITE (PRINTF,"(' S4MI S4MA D4MI D4MA   :',4I6)") MSC4MI, MSC4MA, MDC4MI, MDC4MA
      WRITE(PRINTF,"(' SNLC1  X  X2  CONS    :',4E12.4)") SNLC1,X,X2,CONS
      WRITE(PRINTF,"(' DEPTH KMESPC FACHFR PI:',4E12.4)") DEP2(IGP),KMESPC, FACHFR,PI
      WRITE(PRINTF,"(' JACOBI  ISLOW         :',E12.4,I4)") JACOBI,ISLOW
      WRITE(PRINTF,*)
   END IF

   RETURN
!     End of SWSNL2
end subroutine SWSNL2

!************************************************************

SUBROUTINE SWSNL3 (                  WWINT   ,WWAWG   , &
   UE      ,SA1     ,SA2     ,SPCSIG  ,SNLC1   , &
   DAL1    ,DAL2    ,DAL3    ,SFNL    ,DEP2    , &
   AC2     ,KMESPC  ,MEMNL4  ,FACHFR, AF11     ,IGP, TESTFL)

!*******************************************************************

   USE swan_service_interfaces, ONLY: STRACE
   USE swan_avx2_kernels, ONLY: avx2_enabled, swsnl3_fast_avx2
   USE swan_sse2_kernels, ONLY: swsnl3_fast_sse2
   USE swan_physics_selection
   USE swan_computational_grid
   USE swan_spectral_grid
   USE swan_math_constants
   USE swan_diagnostics_level
   USE swan_io_units

!   --|-----------------------------------------------------------|--
!     | Delft University of Technology                            |
!     | Faculty of Civil Engineering                              |
!     | Fluid Mechanics Section                                   |
!     | P.O. Box 5048, 2600 GA  Delft, The Netherlands            |
!     |                                                           |
!     | Programmers: H.L. Tolman, R.C. Ris                        |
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
!     40.17: IJsbrand Haagsma
!     40.41: Marcel Zijlema
!
!  1. Updates
!
!     30.72, Feb. 98: Introduced generic names XCGRID, YCGRID and SPCSIG for SWAN
!     40.17, Dec. 01: Implemented Multiple DIA
!     40.41, Oct. 04: common blocks replaced by modules, include files removed
!
!  2. Purpose
!
!     Calculate non-linear interaction using the discrete interaction
!     approximation (Hasselmann and Hasselmann 1985; WAMDI group 1988)
!     for the full circle (option if a current is present). Note: using
!     this subroutine requires an additional array with size
!     (MXC*MYC*MDC*MSC). This requires more internal memory but can
!     speed up the computations sigificantly if a current is present.
!
!  3. Method
!
!     Discrete interaction approximation. To make interpolation simple,
!     the interactions are calculated in a "folded" space.
!
!                            Frequencies -->
!                 +---+---------------------+---------+- IDHGH
!              d  | 3 :          2          :    2    |
!              i  + - + - - - - - - - - - - + - - - - +- MDC
!              r  |   :                     :         |
!              e  | 3 :  original spectrum  :    1    |
!              c  |   :                     :         |
!              t. + - + - - - - - - - - - - + - - - - +- 1
!                 | 3 :          2          :    2    |
!                 +---+---------------------+---------+- IDLOW
!                 |   |                     |     ^   |
!              ISLOW  1                    MSC    |   ISHGH
!                     |                           |
!                   ISCLW                        ISCHG
!              lowest discrete               highest discrete
!                central bin                   central bin
!
!                            1 : Extra tail added beyond MSC
!                            2 : Spectrum copied outside ID range
!                            3 : Empty bins at low frequencies
!
!     ISLOW =  1  + ISM1
!     ISHGH = MSC + ISP1 - ISM1
!     ISCLW =  1
!     ISCHG = MSC - ISM1
!     IDLOW =  1  - MAX(IDM1,IDP1)
!     IDHGH = MDC + MAX(IDM1,IDP1)
!
!       Relative offsets of interpolation points around central bin
!       "#" and corresponding numbers of AWGn :
!
!               ISM1  ISM
!                5        7    T |
!          IDM1   +------+     H +
!                 |      |     E |      ISP      ISP1
!                 |   \  |     T |       3           1
!           IDM   +------+     A +        +---------+  IDP1
!                6       \8      |        |         |
!                                |        |  /      |
!                           \    +        +---------+  IDP
!                                |      /4           2
!                              \ |  /
!          -+-----+------+-------#--------+---------+----------+
!                                |           FREQ.
!
!
!  4. Argument variables
!
!     IGP   : grid address of the point being computed
!             (KCGRD(1) in upstream)
!     MCGRD : number of wet grid points of the computational grid
!     MDC   : grid points in theta-direction of computational grid
!     MDC4MA: highest array counter in directional space (Snl4)
!     MDC4MI: lowest array counter in directional space (Snl4)
!     MSC   : grid points in sigma-direction of computational grid
!     MSC4MA: highest array counter in frequency space (Snl4)
!     MSC4MI: lowest array counter in frequency space (Snl4)
!     WWINT : counters for quadruplet interactions

!     TESTFL : whether the grid point is a test point
   LOGICAL, INTENT(IN) :: TESTFL
   INTEGER, INTENT(IN) :: IGP
   REAL, INTENT(IN) :: AF11(MSC4MI:MSC4MA)
   INTEGER WWINT(*)

!     AC2   : action density
!     AF11  : scaling frequency
!     DAL1  : coefficient for the quadruplet interactions
!     DAL2  : coefficient for the quadruplet interactions
!     DAL3  : coefficient for the quadruplet interactions
!     DEP2  : depth
!     FACHFR
!     KMESPC: mean average wavenumber over full spectrum
!     MEMNL4
!     PI    : circular constant
!     SA1   : interaction contribution of first quadruplet (unfolded space)
!     SA2   : interaction contribution of second quadruplet (unfolded space)
!     SFNL
!     SNLC1
!     SPCSIG: relative frequencies in computational domain in sigma-space
!     UE    : "unfolded" spectrum
!     WWAWG : weight coefficients for the quadruplet interactions

   REAL    DAL1, DAL2, DAL3, FACHFR, KMESPC, SNLC1
   REAL    AC2(MDC,MSC,MCGRD)
   REAL    DEP2(MCGRD)
   REAL    MEMNL4(MDC,MSC,MCGRD)
   REAL    SA1(MSC4MI:MSC4MA,MDC4MI:MDC4MA)
   REAL    SA2(MSC4MI:MSC4MA,MDC4MI:MDC4MA)
   REAL    SFNL(MSC4MI:MSC4MA,MDC4MI:MDC4MA)
   REAL    SPCSIG(MSC)
   REAL    UE(MSC4MI:MSC4MA,MDC4MI:MDC4MA)
   REAL    WWAWG(*)

!  7. Common blocks used
!
!
!  8. Subroutines used
!
!     ---
!
!  9. Subroutines calling
!
!     SOURCE (in SWANCOM1)
!
! 12. Structure
!
!     -------------------------------------------
!       Initialisations.
!       Calculate proportionality constant.
!       Prepare auxiliary spectrum.
!       Calculate (unfolded) interactions :
!       -----------------------------------------
!         Energy at interacting bins
!         Contribution to interactions
!         Fold interactions to side angles
!       -----------------------------------------
!       Put source term together
!     -------------------------------------------
!
! 13. Source text
!
!*******************************************************************

   INTEGER, SAVE :: IENT = 0
   INTEGER   IS, ID, ID0, I, J, IDDUM, ISLOW, &
      ISHGH   ,IDLOW   ,IDHGH   ,ISP     ,ISP1    , &
      IDP     ,IDP1    ,ISM     ,ISM1    ,IDM     ,IDM1    , &
      ISCLW   ,ISCHG

   REAL      X       ,X2      ,CONS    ,FACTOR  ,SNLCS2  , &
      SNLCS3  ,E00     ,EP1     ,EM1     ,EP2     ,EM2     , &
      SA1A    ,SA1B    ,SA2A    ,SA2B    , &
      AWG1    ,AWG2    ,AWG3    ,AWG4    ,AWG5    ,AWG6    , &
      AWG7    ,AWG8    , &
      JACOBI, SIGPI, SNLCS1

   LOGICAL   LTSTFL

   IF (LTRACE) CALL STRACE (IENT,'SWSNL3')

!     evaluate the test-output condition once; the per-bin loop below
!     only tests this single flag
   LTSTFL = ITEST.GE.100 .AND. TESTFL

   IDP    = WWINT(1)
   IDP1   = WWINT(2)
   IDM    = WWINT(3)
   IDM1   = WWINT(4)
   ISP    = WWINT(5)
   ISP1   = WWINT(6)
   ISM    = WWINT(7)
   ISM1   = WWINT(8)
   ISLOW  = WWINT(9)
   ISHGH  = WWINT(10)
   ISCLW  = WWINT(11)
   ISCHG  = WWINT(12)
   IDLOW  = WWINT(13)
   IDHGH  = WWINT(14)

   AWG1 = WWAWG(1)
   AWG2 = WWAWG(2)
   AWG3 = WWAWG(3)
   AWG4 = WWAWG(4)
   AWG5 = WWAWG(5)
   AWG6 = WWAWG(6)
   AWG7 = WWAWG(7)
   AWG8 = WWAWG(8)

!     *** Calculate prop. constant.                           ***
!     *** Calculate factor R(X) to calculate the NL wave-wave ***
!     *** interaction for shallow water                       ***
!     *** SNLC1 = 1/GRAV**4                                   ***         40.17

   SNLCS1 = PQUAD(3)
   SNLCS2 = PQUAD(4)
   SNLCS3 = PQUAD(5)
   X      = MAX ( 0.75 * DEP2(IGP) * KMESPC , 0.5 )
   X2     = MAX ( -1.E15, SNLCS3*X)
   CONS   = SNLC1 * ( 1. + SNLCS1/X * (1.-SNLCS2*X) * EXP(X2))
   JACOBI = 2. * PI

!     Fast portable AVX2/SSE2 path for the common full-circle DIA case.
   IF ((.NOT.LTSTFL) .AND. (ISCHG - ISCLW + 1).GE.1 .AND. (ISCHG - ISCLW + 1).LE.64 .AND. &
      (IDHGH - IDLOW + 1).GE.1 .AND. (IDHGH - IDLOW + 1).LE.96 .AND. &
      MSC.LE.64 .AND. MDC.LE.64 .AND. &
      1 - MAX(IDP, IDP1, IDM, IDM1).GE.IDLOW .AND. &
      MDC + MAX(IDP, IDP1, IDM, IDM1).LE.IDHGH) THEN
      IF (avx2_enabled) THEN
         CALL swsnl3_fast_avx2(MDC, MSC, MCGRD, IGP, MSC4MI, MSC4MA, MDC4MI, MDC4MA, &
            IDLOW, IDHGH, ISCLW, ISCHG, ISHGH, ISCHG - ISCLW + 1, &
            ISP, ISP1, ISM, ISM1, IDP, IDP1, IDM, IDM1, &
            CONS * PQUAD(2), DAL1, DAL2, DAL3, JACOBI, FACHFR, &
            AWG1, AWG2, AWG3, AWG4, AWG5, AWG6, AWG7, AWG8, &
            AF11, SPCSIG, AC2, UE, SA1, SA2, SFNL, MEMNL4)
      ELSE
         CALL swsnl3_fast_sse2(MDC, MSC, MCGRD, IGP, MSC4MI, MSC4MA, MDC4MI, MDC4MA, &
            IDLOW, IDHGH, ISCLW, ISCHG, ISHGH, ISCHG - ISCLW + 1, &
            ISP, ISP1, ISM, ISM1, IDP, IDP1, IDM, IDM1, &
            CONS * PQUAD(2), DAL1, DAL2, DAL3, JACOBI, FACHFR, &
            AWG1, AWG2, AWG3, AWG4, AWG5, AWG6, AWG7, AWG8, &
            AF11, SPCSIG, AC2, UE, SA1, SA2, SFNL, MEMNL4)
      END IF
      RETURN
   END IF

!     Only the low-frequency rows can be read before assignment.
!     UE is assigned for rows 1:ISHGH and SA1/SA2 for 1:ISCHG;
!     SFNL is assigned directly by the source stencil.

   DO ID = IDLOW, IDHGH
      DO IS = MSC4MI, 0
         UE(IS,ID)  = 0.
      ENDDO
   ENDDO
   DO ID = MDC4MI, MDC4MA
      DO IS = MSC4MI, 0
         SA1(IS,ID) = 0.
         SA2(IS,ID) = 0.
      ENDDO
   ENDDO

!     *** extend the area with action density at periodic boundaries ***

   BLOCK
      INTEGER :: N_UE, K_UE, NTAIL, N_IS, N_ID, K, K_OFF, ID_SHIFT
      INTEGER :: JP_LO, JP_HI, JM_LO, JM_HI, D_MAX
      INTEGER :: J_MP1, J_MP, J_PP1, J_PP, J_PM1, J_PM, J_MM1, J_MM
      INTEGER :: ID_MAP(96)
      REAL :: TAIL_FAC(64), FAC_IS(64), INV_SIGPI(64)
      REAL :: UP(64, 96), UM(64, 96)
      REAL :: WISP, WISP1, WIDP, WIDP1, WISM, WISM1, WIDM, WIDM1
      REAL :: SIG_J, U_TOP, CONS_PQ, INV_SI
      LOGICAL :: FACTORED_OK

      N_UE  = IDHGH - IDLOW + 1
      NTAIL = ISHGH - MSC
      IF (N_UE.GE.1 .AND. N_UE.LE.96) THEN
         DO K_UE = 1, N_UE
            ID_MAP(K_UE) = MODULO(IDLOW + K_UE - 2, MDC) + 1
         END DO
         DO IS = 1, MSC
            SIG_J = SPCSIG(IS) * JACOBI
            DO K_UE = 1, N_UE
               UE(IS, IDLOW + K_UE - 1) = AC2(ID_MAP(K_UE), IS, IGP) * SIG_J
            END DO
         END DO
      ELSE
         DO IDDUM = IDLOW, IDHGH
            ID = MOD ( IDDUM - 1 + MDC , MDC ) + 1
            DO IS=1, MSC
               UE (IS,IDDUM) = AC2(ID,IS,IGP) * SPCSIG(IS) * JACOBI
            ENDDO
         ENDDO
      END IF

      IF (NTAIL.GE.1 .AND. NTAIL.LE.64) THEN
         TAIL_FAC(1) = FACHFR
         DO K = 2, NTAIL
            TAIL_FAC(K) = TAIL_FAC(K - 1) * FACHFR
         END DO
         DO ID = IDLOW, IDHGH
            U_TOP = UE(MSC, ID)
            !$OMP SIMD
            DO K = 1, NTAIL
               UE(MSC + K, ID) = U_TOP * TAIL_FAC(K)
            END DO
         END DO
      ELSE
         DO ID = IDLOW, IDHGH
            DO IS = MSC+1, ISHGH
               UE(IS,ID) = UE(IS-1,ID) * FACHFR
            ENDDO
         ENDDO
      END IF

!     *** Calculate (unfolded) interactions ***
!     *** Energy at interacting bins        ***

      N_IS  = ISCHG - ISCLW + 1
      N_ID  = IDHGH - IDLOW + 1
      D_MAX = MAX(IDP, IDP1, IDM, IDM1)
      WISP  = AWG1 + AWG2
      WISP1 = AWG3 + AWG4
      WIDP  = AWG1 + AWG3
      WIDP1 = AWG2 + AWG4
      WISM  = AWG5 + AWG6
      WISM1 = AWG7 + AWG8
      WIDM  = AWG5 + AWG7
      WIDM1 = AWG6 + AWG8
      FACTORED_OK = (.NOT.LTSTFL) .AND. N_IS.GE.1 .AND. N_IS.LE.64 .AND. &
         N_ID.GE.1 .AND. N_ID.LE.96 .AND. &
         1 - D_MAX.GE.IDLOW .AND. MDC + D_MAX.LE.IDHGH

      IF (FACTORED_OK) THEN
         CONS_PQ  = CONS * PQUAD(2)
         K_OFF    = ISCLW - 1
         ID_SHIFT = 1 - IDLOW
         !$OMP SIMD
         DO K = 1, N_IS
            FAC_IS(K) = CONS_PQ * AF11(K_OFF + K)
         END DO
         JP_LO = 1 - MAX(IDP, IDP1)
         JP_HI = MDC + MAX(IDP, IDP1)
         DO ID = JP_LO, JP_HI
            !$OMP SIMD
            DO K = 1, N_IS
               UP(K, ID + ID_SHIFT) = WISP * UE(K_OFF + K + ISP1, ID) + &
                  WISP1 * UE(K_OFF + K + ISP, ID)
            END DO
         END DO
         JM_LO = 1 - MAX(IDM, IDM1)
         JM_HI = MDC + MAX(IDM, IDM1)
         DO ID = JM_LO, JM_HI
            !$OMP SIMD
            DO K = 1, N_IS
               UM(K, ID + ID_SHIFT) = WISM * UE(K_OFF + K + ISM1, ID) + &
                  WISM1 * UE(K_OFF + K + ISM, ID)
            END DO
         END DO
         DO ID = 1, MDC
            !$OMP SIMD PRIVATE(E00, EP1, EM1, EP2, EM2, FACTOR, SA1A, SA1B, SA2A, SA2B)
            DO K = 1, N_IS
               E00 = UE(K_OFF + K, ID)
               EP1 = WIDP * UP(K, ID + IDP1 + ID_SHIFT) + WIDP1 * UP(K, ID + IDP + ID_SHIFT)
               EM1 = WIDM * UM(K, ID - IDM1 + ID_SHIFT) + WIDM1 * UM(K, ID - IDM + ID_SHIFT)
               EP2 = WIDP * UP(K, ID - IDP1 + ID_SHIFT) + WIDP1 * UP(K, ID - IDP + ID_SHIFT)
               EM2 = WIDM * UM(K, ID + IDM1 + ID_SHIFT) + WIDM1 * UM(K, ID + IDM + ID_SHIFT)
               FACTOR = FAC_IS(K) * E00
               SA1A = E00 * (EP1 * DAL1 + EM1 * DAL2)
               SA1B = SA1A - EP1 * EM1 * DAL3
               SA2A = E00 * (EP2 * DAL1 + EM2 * DAL2)
               SA2B = SA2A - EP2 * EM2 * DAL3
               SA1(K_OFF + K, ID) = FACTOR * SA1B
               SA2(K_OFF + K, ID) = FACTOR * SA2B
            END DO
         END DO
      ELSE IF (.NOT.LTSTFL) THEN
         DO ID = 1, MDC
            !$OMP SIMD PRIVATE(E00, EP1, EM1, EP2, EM2, FACTOR, SA1A, SA1B, SA2A, SA2B)
            DO IS = ISCLW, ISCHG
               E00    =        UE(IS      ,ID      )
               EP1    = AWG1 * UE(IS+ISP1,ID+IDP1) + &
                  AWG2 * UE(IS+ISP1,ID+IDP ) + &
                  AWG3 * UE(IS+ISP ,ID+IDP1) + &
                  AWG4 * UE(IS+ISP ,ID+IDP )
               EM1    = AWG5 * UE(IS+ISM1,ID-IDM1) + &
                  AWG6 * UE(IS+ISM1,ID-IDM ) + &
                  AWG7 * UE(IS+ISM ,ID-IDM1) + &
                  AWG8 * UE(IS+ISM ,ID-IDM )
               EP2    = AWG1 * UE(IS+ISP1,ID-IDP1) + &
                  AWG2 * UE(IS+ISP1,ID-IDP ) + &
                  AWG3 * UE(IS+ISP ,ID-IDP1) + &
                  AWG4 * UE(IS+ISP ,ID-IDP )
               EM2    = AWG5 * UE(IS+ISM1,ID+IDM1) + &
                  AWG6 * UE(IS+ISM1,ID+IDM ) + &
                  AWG7 * UE(IS+ISM ,ID+IDM1) + &
                  AWG8 * UE(IS+ISM ,ID+IDM )

               FACTOR = CONS * AF11(IS) * E00

               SA1A   = E00 * ( EP1*DAL1 + EM1*DAL2 ) * PQUAD(2)
               SA1B   = SA1A - EP1*EM1*DAL3 * PQUAD(2)
               SA2A   = E00 * ( EP2*DAL1 + EM2*DAL2 ) * PQUAD(2)
               SA2B   = SA2A - EP2*EM2*DAL3 * PQUAD(2)

               SA1 (IS,ID) = FACTOR * SA1B
               SA2 (IS,ID) = FACTOR * SA2B
            ENDDO
         ENDDO
      ELSE
         DO IS = ISCLW, ISCHG
            DO ID = 1, MDC
               E00    =        UE(IS      ,ID      )
               EP1    = AWG1 * UE(IS+ISP1,ID+IDP1) + &
                  AWG2 * UE(IS+ISP1,ID+IDP ) + &
                  AWG3 * UE(IS+ISP ,ID+IDP1) + &
                  AWG4 * UE(IS+ISP ,ID+IDP )
               EM1    = AWG5 * UE(IS+ISM1,ID-IDM1) + &
                  AWG6 * UE(IS+ISM1,ID-IDM ) + &
                  AWG7 * UE(IS+ISM ,ID-IDM1) + &
                  AWG8 * UE(IS+ISM ,ID-IDM )
               EP2    = AWG1 * UE(IS+ISP1,ID-IDP1) + &
                  AWG2 * UE(IS+ISP1,ID-IDP ) + &
                  AWG3 * UE(IS+ISP ,ID-IDP1) + &
                  AWG4 * UE(IS+ISP ,ID-IDP )
               EM2    = AWG5 * UE(IS+ISM1,ID+IDM1) + &
                  AWG6 * UE(IS+ISM1,ID+IDM ) + &
                  AWG7 * UE(IS+ISM ,ID+IDM1) + &
                  AWG8 * UE(IS+ISM ,ID+IDM )

!            Contribution to interactions

               FACTOR = CONS * AF11(IS) * E00

               SA1A   = E00 * ( EP1*DAL1 + EM1*DAL2 ) * PQUAD(2)
               SA1B   = SA1A - EP1*EM1*DAL3 * PQUAD(2)
               SA2A   = E00 * ( EP2*DAL1 + EM2*DAL2 ) * PQUAD(2)
               SA2B   = SA2A - EP2*EM2*DAL3 * PQUAD(2)

               SA1 (IS,ID) = FACTOR * SA1B
               SA2 (IS,ID) = FACTOR * SA2B

               WRITE(PRINTF,"(' E00 EP1 EM1 EP2 EM2  :',5E11.4)") E00,EP1,EM1,EP2,EM2
               WRITE(PRINTF,"(' SA1A SA1B SA2A SA2B  :',4E11.4)") SA1A,SA1B,SA2A,SA2B
               WRITE(PRINTF,"(' IS ID SA1() SA2()    :',2I4,2E12.4)") IS,ID,SA1(IS,ID),SA2(IS,ID)
               WRITE(PRINTF,"(' FACTOR JACOBI        : ',2E12.4)") FACTOR,JACOBI
            ENDDO
         ENDDO
      END IF

!     *** Put source term together (factored in frequency, periodic in theta) ***

      IF (MSC.LE.64 .AND. MDC.LE.64) THEN
         BLOCK
            REAL :: SP1(64, 64), SP2(64, 64), SM1(64, 64), SM2(64, 64)
            DO J = 1, MDC
               !$OMP SIMD
               DO I = 1, MSC
                  SP1(I, J) = WISP * SA1(I - ISP1, J) + WISP1 * SA1(I - ISP, J)
                  SP2(I, J) = WISP * SA2(I - ISP1, J) + WISP1 * SA2(I - ISP, J)
                  SM1(I, J) = WISM * SA1(I - ISM1, J) + WISM1 * SA1(I - ISM, J)
                  SM2(I, J) = WISM * SA2(I - ISM1, J) + WISM1 * SA2(I - ISM, J)
               END DO
            END DO
            DO J = 1, MDC
               J_MP1 = MODULO(J - IDP1 - 1, MDC) + 1
               J_MP  = MODULO(J - IDP  - 1, MDC) + 1
               J_PP1 = MODULO(J + IDP1 - 1, MDC) + 1
               J_PP  = MODULO(J + IDP  - 1, MDC) + 1
               J_PM1 = MODULO(J + IDM1 - 1, MDC) + 1
               J_PM  = MODULO(J + IDM  - 1, MDC) + 1
               J_MM1 = MODULO(J - IDM1 - 1, MDC) + 1
               J_MM  = MODULO(J - IDM  - 1, MDC) + 1
               !$OMP SIMD
               DO I = 1, MSC
                  SFNL(I, J) = -2. * (SA1(I, J) + SA2(I, J)) &
                     + WIDP  * (SP1(I, J_MP1) + SP2(I, J_PP1)) &
                     + WIDP1 * (SP1(I, J_MP ) + SP2(I, J_PP )) &
                     + WIDM  * (SM1(I, J_PM1) + SM2(I, J_MM1)) &
                     + WIDM1 * (SM1(I, J_PM ) + SM2(I, J_MM ))
               END DO
            END DO
            DO I = 1, MSC
               INV_SI = 1. / (SPCSIG(I) * JACOBI)
               INV_SIGPI(I) = INV_SI
               !$OMP SIMD
               DO J = 1, MDC
                  MEMNL4(J, I, IGP) = SFNL(I, J) * INV_SI
               END DO
            END DO
         END BLOCK
      ELSE
         DO ID = 1, IDHGH - MDC
            ID0   = 1 - ID
            DO IS = ISCLW, ISCHG
               SA1 (IS,MDC+ID) = SA1 (IS,  ID   )
               SA2 (IS,MDC+ID) = SA2 (IS,  ID   )
               SA1 (IS,  ID0 ) = SA1 (IS,MDC+ID0)
               SA2 (IS,  ID0 ) = SA2 (IS,MDC+ID0)
            ENDDO
         ENDDO
         DO J = 1, MDC
            !$OMP SIMD PRIVATE(SIGPI)
            DO I = 1, MSC
               SIGPI = SPCSIG(I) * JACOBI
               SFNL(I,J) =   - 2. * ( SA1(I,J) + SA2(I,J) ) &
                  + AWG1 * ( SA1(I-ISP1,J-IDP1) + SA2(I-ISP1,J+IDP1) ) &
                  + AWG2 * ( SA1(I-ISP1,J-IDP ) + SA2(I-ISP1,J+IDP ) ) &
                  + AWG3 * ( SA1(I-ISP ,J-IDP1) + SA2(I-ISP ,J+IDP1) ) &
                  + AWG4 * ( SA1(I-ISP ,J-IDP ) + SA2(I-ISP ,J+IDP ) ) &
                  + AWG5 * ( SA1(I-ISM1,J+IDM1) + SA2(I-ISM1,J-IDM1) ) &
                  + AWG6 * ( SA1(I-ISM1,J+IDM ) + SA2(I-ISM1,J-IDM ) ) &
                  + AWG7 * ( SA1(I-ISM ,J+IDM1) + SA2(I-ISM ,J-IDM1) ) &
                  + AWG8 * ( SA1(I-ISM ,J+IDM ) + SA2(I-ISM ,J-IDM ) )
               MEMNL4(J,I,IGP) = SFNL(I,J) / SIGPI
            ENDDO
         ENDDO
      END IF
   END BLOCK

!     *** test output ***

   IF (ITEST .GE. 50 .AND. TESTFL) THEN
      WRITE(PRINTF,*)
      WRITE(PRINTF,*) ' SWSNL3 subroutine '
      WRITE(PRINTF,"(' IDP IDP1 IDM IDM1     :',4I5)") IDP, IDP1, IDM, IDM1
      WRITE (PRINTF,"(' ISP ISP1 ISM ISM1     :',4I5)") ISP, ISP1, ISM, ISM1
      WRITE (PRINTF,"(' ISLOW ISHG IDLOW IDHG :',4I5)") ISLOW, ISHGH, IDLOW, IDHGH
      WRITE(PRINTF,"(' ICLW ICHG JACOBI      :',2I5,E12.4)") ISCLW, ISCHG, JACOBI
      WRITE (PRINTF,"(' AWG1 AWG2 AWG3 AWG4   :',4E12.4)") AWG1, AWG2, AWG3, AWG4
      WRITE (PRINTF,"(' AWG5 AWG6 AWG7 AWG8   :',4E12.4)") AWG5, AWG6, AWG7, AWG8
      WRITE (PRINTF,"(' S4MI S4MA D4MI D4MA   :',4I6)") MSC4MI, MSC4MA, MDC4MI, MDC4MA
      WRITE(PRINTF,"(' SNLC1  X  X2  CONS    :',4E12.4)") SNLC1,X,X2,CONS
      WRITE(PRINTF,"(' DEPTH KMESPC FACHFR PI:',4E12.4)") DEP2(IGP),KMESPC,FACHFR,PI
      WRITE(PRINTF,*)

!       *** value source term in every bin ***

      IF(ITEST.GE. 150 ) THEN
         DO I=1, MSC
            DO J=1, MDC
               WRITE(PRINTF,"(' I J MEMNL() SFNL() SPCSIG:',2I4,3E12.4)") I,J,MEMNL4(J,I,IGP),SFNL(I,J), &
                  SPCSIG(I)
            ENDDO
         ENDDO
      END IF
   END IF

   RETURN

end subroutine SWSNL3

!*******************************************************************

SUBROUTINE SWSNL4 (WWINT   ,WWAWG   , &
   SPCSIG  ,SNLC1   , &
   DAL1    ,DAL2    ,DAL3    ,DEP2    , &
   AC2     ,KMESPC  ,MEMNL4  ,FACHFR  , &
   IDIA    ,ITER    ,UE      ,SA1     , &
   SA2     ,SFNL    ,AF11, CNL4_1, CNL4_2,IGP, TESTFL)

!*******************************************************************

   USE swan_service_interfaces, ONLY: STRACE
   USE swan_physics_selection
   USE swan_computational_grid
   USE swan_spectral_grid
   USE swan_math_constants
   USE swan_diagnostics_level
   USE swan_io_units

!  one coefficient per quadruplet, indexed by IDIA -- not spectral arrays

!   --|-----------------------------------------------------------|--
!     | Delft University of Technology                            |
!     | Faculty of Civil Engineering                              |
!     | Fluid Mechanics Section                                   |
!     | P.O. Box 5048, 2600 GA  Delft, The Netherlands            |
!     |                                                           |
!     | Programmers: H.L. Tolman, R.C. Ris                        |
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
!     40.17: IJsbrand Haagsma
!     40.41: Marcel Zijlema
!
!  1. Updates
!
!     40.17, Dec. 01: New Subroutine based on SWSNL3
!     40.41, Oct. 04: common blocks replaced by modules, include files removed
!
!  2. Purpose
!
!     Calculate non-linear interaction using the discrete interaction
!     approximation (Hasselmann and Hasselmann 1985; WAMDI group 1988)
!     for the full circle (option if a current is present). Note: using
!     this subroutine requires an additional array with size
!     (MXC*MYC*MDC*MSC). This requires more internal memory but can
!     speed up the computations sigificantly if a current is present.
!
!  3. Method
!
!     Discrete interaction approximation. To make interpolation simple,
!     the interactions are calculated in a "folded" space.
!
!                            Frequencies -->
!                 +---+---------------------+---------+- IDHGH
!              d  | 3 :          2          :    2    |
!              i  + - + - - - - - - - - - - + - - - - +- MDC
!              r  |   :                     :         |
!              e  | 3 :  original spectrum  :    1    |
!              c  |   :                     :         |
!              t. + - + - - - - - - - - - - + - - - - +- 1
!                 | 3 :          2          :    2    |
!                 +---+---------------------+---------+- IDLOW
!                 |   |                     |     ^   |
!              ISLOW  1                    MSC    |   ISHGH
!                     |                           |
!                   ISCLW                        ISCHG
!              lowest discrete               highest discrete
!                central bin                   central bin
!
!                            1 : Extra tail added beyond MSC
!                            2 : Spectrum copied outside ID range
!                            3 : Empty bins at low frequencies
!
!     ISLOW =  1  + ISM1
!     ISHGH = MSC + ISP1 - ISM1
!     ISCLW =  1
!     ISCHG = MSC - ISM1
!     IDLOW =  1  - MAX(IDM1,IDP1)
!     IDHGH = MDC + MAX(IDM1,IDP1)
!
!       Relative offsets of interpolation points around central bin
!       "#" and corresponding numbers of AWGn :
!
!               ISM1  ISM
!                5        7    T |
!          IDM1   +------+     H +
!                 |      |     E |      ISP      ISP1
!                 |   \  |     T |       3           1
!           IDM   +------+     A +        +---------+  IDP1
!                6       \8      |        |         |
!                                |        |  /      |
!                           \    +        +---------+  IDP
!                                |      /4           2
!                              \ |  /
!          -+-----+------+-------#--------+---------+----------+
!                                |           FREQ.
!
!
!  4. Argument variables
!
!     IGP   : grid address of the point being computed
!             (KCGRD(1) in upstream)
!     MCGRD : number of wet grid points of the computational grid
!     MDC   : grid points in theta-direction of computational grid
!     MDC4MA: highest array counter in directional space (Snl4)
!     MDC4MI: lowest array counter in directional space (Snl4)
!     MSC   : grid points in sigma-direction of computational grid
!     MSC4MA: highest array counter in frequency space (Snl4)
!     MSC4MI: lowest array counter in frequency space (Snl4)
!     WWINT : counters for quadruplet interactions

!     TESTFL : whether the grid point is a test point
   LOGICAL, INTENT(IN) :: TESTFL
   INTEGER, INTENT(IN) :: IGP
   REAL, INTENT(IN) :: AF11(MSC4MI:MSC4MA)
   REAL, INTENT(IN) :: CNL4_1(:)
   REAL, INTENT(IN) :: CNL4_2(:)
   INTEGER WWINT(*)
   INTEGER IDIA

!     AC2   : action density
!     AF11  : scaling frequency
!     CNL4_1  : values of C1 in the MDIA formulation, one per quadruplet
!             (in upstream a module array of M_SNL4)
!     CNL4_2  : values of C2 in the MDIA formulation, one per quadruplet
!             (in upstream a module array of M_SNL4)
!     DAL1  : coefficient for the quadruplet interactions
!     DAL2  : coefficient for the quadruplet interactions
!     DAL3  : coefficient for the quadruplet interactions
!     DEP2  : depth
!     FACHFR
!     KMESPC: mean average wavenumber over full spectrum
!     MEMNL4
!     PI    : circular constant
!     SA1   : interaction contribution of first quadruplet (unfolded space)
!     SA2   : interaction contribution of second quadruplet (unfolded space)
!     SFNL  : work array for the source term of quadruplet IDIA, before
!             it is stored in MEMNL4
!     SNLC1
!     SPCSIG: relative frequencies in computational domain in sigma-space
!     UE    : "unfolded" spectrum
!     WWAWG : weight coefficients for the quadruplet interactions

   REAL    DAL1, DAL2, DAL3, FACHFR, KMESPC, SNLC1
   REAL    AC2(MDC,MSC,MCGRD)
   REAL    DEP2(MCGRD)
   REAL    MEMNL4(MDC,MSC,MCGRD)
   REAL    SA1(MSC4MI:MSC4MA,MDC4MI:MDC4MA)
   REAL    SA2(MSC4MI:MSC4MA,MDC4MI:MDC4MA)
   REAL    SFNL(MSC4MI:MSC4MA,MDC4MI:MDC4MA)
   REAL    SPCSIG(MSC)
   REAL    UE(MSC4MI:MSC4MA,MDC4MI:MDC4MA)
   REAL    WWAWG(*)

!  6. Local variables
!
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
!     SOURCE (in SWANCOM1)
!
! 12. Structure
!
!     -------------------------------------------
!       Initialisations.
!       Calculate proportionality constant.
!       Prepare auxiliary spectrum.
!       Calculate (unfolded) interactions :
!       -----------------------------------------
!         Energy at interacting bins
!         Contribution to interactions
!         Fold interactions to side angles
!       -----------------------------------------
!       Put source term together
!     -------------------------------------------
!
! 13. Source text
!
!*******************************************************************

   INTEGER, SAVE :: IENT = 0
   INTEGER   IS, ID, ID0, I, J, IDDUM, ISLOW, ITER, &
      ISHGH   ,IDLOW   ,IDHGH   ,ISP     ,ISP1    , &
      IDP     ,IDP1    ,ISM     ,ISM1    ,IDM     ,IDM1    , &
      ISCLW   ,ISCHG

   REAL      X       ,X2      ,CONS    ,FACTOR  ,SNLCS2  , &
      SNLCS3  ,E00     ,EP1     ,EM1     ,EP2     ,EM2     , &
      SA1A    ,SA1B    ,SA2A    ,SA2B    , &
      AWG1    ,AWG2    ,AWG3    ,AWG4    ,AWG5    ,AWG6    , &
      AWG7    ,AWG8    , &
      JACOBI, SIGPI, SNLCS1, FAC

   LOGICAL   LTSTFL

   IF (LTRACE) CALL STRACE (IENT,'SWSNL4')

!     evaluate the test-output condition once; the per-bin loop below
!     only tests this single flag
   LTSTFL = ITEST.GE.100 .AND. TESTFL

   IDP    = WWINT(1)
   IDP1   = WWINT(2)
   IDM    = WWINT(3)
   IDM1   = WWINT(4)
   ISP    = WWINT(5)
   ISP1   = WWINT(6)
   ISM    = WWINT(7)
   ISM1   = WWINT(8)
   ISLOW  = WWINT(9)
   ISHGH  = WWINT(10)
   ISCLW  = WWINT(11)
   ISCHG  = WWINT(12)
   IDLOW  = WWINT(13)
   IDHGH  = WWINT(14)

   AWG1 = WWAWG(1)
   AWG2 = WWAWG(2)
   AWG3 = WWAWG(3)
   AWG4 = WWAWG(4)
   AWG5 = WWAWG(5)
   AWG6 = WWAWG(6)
   AWG7 = WWAWG(7)
   AWG8 = WWAWG(8)

!     Only the low-frequency rows (MSC4MI:0) can be read before assignment.
!     UE is assigned for rows 1:ISHGH and SA1/SA2 for 1:ISCHG;
!     SFNL is assigned directly by the source stencil.

   DO ID = IDLOW, IDHGH
      DO IS = MSC4MI, 0
         UE(IS,ID)  = 0.
      ENDDO
   ENDDO
   DO ID = MDC4MI, MDC4MA
      DO IS = MSC4MI, 0
         SA1(IS,ID) = 0.
         SA2(IS,ID) = 0.
      ENDDO
   ENDDO

!     *** Calculate prop. constant.                           ***
!     *** Calculate factor R(X) to calculate the NL wave-wave ***
!     *** interaction for shallow water                       ***
!     *** SNLC1 = 1/GRAV**4                                   ***         40.17

   SNLCS1 = PQUAD(3)
   SNLCS2 = PQUAD(4)
   SNLCS3 = PQUAD(5)
   X      = MAX ( 0.75 * DEP2(IGP) * KMESPC , 0.5 )
   X2     = MAX ( -1.E15, SNLCS3*X)
   CONS   = SNLC1 * ( 1. + SNLCS1/X * (1.-SNLCS2*X) * EXP(X2))
   JACOBI = 2. * PI

!     *** extend the area with action density at periodic boundaries ***

   BLOCK
      INTEGER :: N_UE, K_UE, NTAIL, N_IS, N_ID, K, K_OFF, ID_SHIFT
      INTEGER :: JP_LO, JP_HI, JM_LO, JM_HI, D_MAX
      INTEGER :: J_MP1, J_MP, J_PP1, J_PP, J_PM1, J_PM, J_MM1, J_MM
      INTEGER :: ID_MAP(96)
      REAL :: TAIL_FAC(64), FAC_IS(64)
      REAL :: UP(64, 96), UM(64, 96)
      REAL :: WISP, WISP1, WIDP, WIDP1, WISM, WISM1, WIDM, WIDM1
      REAL :: SIG_J, U_TOP, C1_VAL, C2_VAL, DAL1_C1, DAL2_C1, DAL3_C2, INV_SI
      LOGICAL :: FACTORED_OK

      N_UE  = IDHGH - IDLOW + 1
      NTAIL = ISHGH - MSC
      IF (N_UE.GE.1 .AND. N_UE.LE.96) THEN
         DO K_UE = 1, N_UE
            ID_MAP(K_UE) = MODULO(IDLOW + K_UE - 2, MDC) + 1
         END DO
         DO IS = 1, MSC
            SIG_J = SPCSIG(IS) * JACOBI
            DO K_UE = 1, N_UE
               UE(IS, IDLOW + K_UE - 1) = AC2(ID_MAP(K_UE), IS, IGP) * SIG_J
            END DO
         END DO
      ELSE
         DO IDDUM = IDLOW, IDHGH
            ID = MOD ( IDDUM - 1 + MDC , MDC ) + 1
            DO IS=1, MSC
               UE (IS,IDDUM) = AC2(ID,IS,IGP) * SPCSIG(IS) * JACOBI
            ENDDO
         ENDDO
      END IF

      IF (NTAIL.GE.1 .AND. NTAIL.LE.64) THEN
         TAIL_FAC(1) = FACHFR
         DO K = 2, NTAIL
            TAIL_FAC(K) = TAIL_FAC(K - 1) * FACHFR
         END DO
         DO ID = IDLOW, IDHGH
            U_TOP = UE(MSC, ID)
            !$OMP SIMD
            DO K = 1, NTAIL
               UE(MSC + K, ID) = U_TOP * TAIL_FAC(K)
            END DO
         END DO
      ELSE
         DO ID = IDLOW, IDHGH
            DO IS = MSC+1, ISHGH
               UE(IS,ID) = UE(IS-1,ID) * FACHFR
            ENDDO
         ENDDO
      END IF

!     *** Calculate (unfolded) interactions ***
!     *** Energy at interacting bins        ***

      N_IS  = ISCHG - ISCLW + 1
      N_ID  = IDHGH - IDLOW + 1
      D_MAX = MAX(IDP, IDP1, IDM, IDM1)
      WISP  = AWG1 + AWG2
      WISP1 = AWG3 + AWG4
      WIDP  = AWG1 + AWG3
      WIDP1 = AWG2 + AWG4
      WISM  = AWG5 + AWG6
      WISM1 = AWG7 + AWG8
      WIDM  = AWG5 + AWG7
      WIDM1 = AWG6 + AWG8
      C1_VAL = CNL4_1(IDIA)
      C2_VAL = CNL4_2(IDIA)
      FACTORED_OK = (.NOT.LTSTFL) .AND. N_IS.GE.1 .AND. N_IS.LE.64 .AND. &
         N_ID.GE.1 .AND. N_ID.LE.96 .AND. &
         1 - D_MAX.GE.IDLOW .AND. MDC + D_MAX.LE.IDHGH

      IF (FACTORED_OK) THEN
         K_OFF    = ISCLW - 1
         ID_SHIFT = 1 - IDLOW
         DAL1_C1  = DAL1 * C1_VAL
         DAL2_C1  = DAL2 * C1_VAL
         DAL3_C2  = DAL3 * C2_VAL
         !$OMP SIMD
         DO K = 1, N_IS
            FAC_IS(K) = CONS * AF11(K_OFF + K)
         END DO
         JP_LO = 1 - MAX(IDP, IDP1)
         JP_HI = MDC + MAX(IDP, IDP1)
         DO ID = JP_LO, JP_HI
            !$OMP SIMD
            DO K = 1, N_IS
               UP(K, ID + ID_SHIFT) = WISP * UE(K_OFF + K + ISP1, ID) + &
                  WISP1 * UE(K_OFF + K + ISP, ID)
            END DO
         END DO
         JM_LO = 1 - MAX(IDM, IDM1)
         JM_HI = MDC + MAX(IDM, IDM1)
         DO ID = JM_LO, JM_HI
            !$OMP SIMD
            DO K = 1, N_IS
               UM(K, ID + ID_SHIFT) = WISM * UE(K_OFF + K + ISM1, ID) + &
                  WISM1 * UE(K_OFF + K + ISM, ID)
            END DO
         END DO
         DO ID = 1, MDC
            !$OMP SIMD PRIVATE(E00, EP1, EM1, EP2, EM2, FACTOR, SA1A, SA1B, SA2A, SA2B)
            DO K = 1, N_IS
               E00 = UE(K_OFF + K, ID)
               EP1 = WIDP * UP(K, ID + IDP1 + ID_SHIFT) + WIDP1 * UP(K, ID + IDP + ID_SHIFT)
               EM1 = WIDM * UM(K, ID - IDM1 + ID_SHIFT) + WIDM1 * UM(K, ID - IDM + ID_SHIFT)
               EP2 = WIDP * UP(K, ID - IDP1 + ID_SHIFT) + WIDP1 * UP(K, ID - IDP + ID_SHIFT)
               EM2 = WIDM * UM(K, ID + IDM1 + ID_SHIFT) + WIDM1 * UM(K, ID + IDM + ID_SHIFT)
               FACTOR = FAC_IS(K) * E00
               SA1A = E00 * (EP1 * DAL1_C1 + EM1 * DAL2_C1)
               SA1B = SA1A - EP1 * EM1 * DAL3_C2
               SA2A = E00 * (EP2 * DAL1_C1 + EM2 * DAL2_C1)
               SA2B = SA2A - EP2 * EM2 * DAL3_C2
               SA1(K_OFF + K, ID) = FACTOR * SA1B
               SA2(K_OFF + K, ID) = FACTOR * SA2B
            END DO
         END DO
      ELSE IF (.NOT.LTSTFL) THEN
         DO ID = 1, MDC
            !$OMP SIMD PRIVATE(E00, EP1, EM1, EP2, EM2, FACTOR, SA1A, SA1B, SA2A, SA2B)
            DO IS = ISCLW, ISCHG
               E00    =        UE(IS      ,ID      )
               EP1    = AWG1 * UE(IS+ISP1,ID+IDP1) + &
                  AWG2 * UE(IS+ISP1,ID+IDP ) + &
                  AWG3 * UE(IS+ISP ,ID+IDP1) + &
                  AWG4 * UE(IS+ISP ,ID+IDP )
               EM1    = AWG5 * UE(IS+ISM1,ID-IDM1) + &
                  AWG6 * UE(IS+ISM1,ID-IDM ) + &
                  AWG7 * UE(IS+ISM ,ID-IDM1) + &
                  AWG8 * UE(IS+ISM ,ID-IDM )
               EP2    = AWG1 * UE(IS+ISP1,ID-IDP1) + &
                  AWG2 * UE(IS+ISP1,ID-IDP ) + &
                  AWG3 * UE(IS+ISP ,ID-IDP1) + &
                  AWG4 * UE(IS+ISP ,ID-IDP )
               EM2    = AWG5 * UE(IS+ISM1,ID+IDM1) + &
                  AWG6 * UE(IS+ISM1,ID+IDM ) + &
                  AWG7 * UE(IS+ISM ,ID+IDM1) + &
                  AWG8 * UE(IS+ISM ,ID+IDM )

               FACTOR = CONS * AF11(IS) * E00

               SA1A   = E00 * ( EP1*DAL1 + EM1*DAL2 ) * C1_VAL
               SA1B   = SA1A - EP1*EM1*DAL3 * C2_VAL
               SA2A   = E00 * ( EP2*DAL1 + EM2*DAL2 ) * C1_VAL
               SA2B   = SA2A - EP2*EM2*DAL3 * C2_VAL

               SA1 (IS,ID) = FACTOR * SA1B
               SA2 (IS,ID) = FACTOR * SA2B
            ENDDO
         ENDDO
      ELSE
         DO IS = ISCLW, ISCHG
            DO ID = 1, MDC
               E00    =        UE(IS      ,ID      )
               EP1    = AWG1 * UE(IS+ISP1,ID+IDP1) + &
                  AWG2 * UE(IS+ISP1,ID+IDP ) + &
                  AWG3 * UE(IS+ISP ,ID+IDP1) + &
                  AWG4 * UE(IS+ISP ,ID+IDP )
               EM1    = AWG5 * UE(IS+ISM1,ID-IDM1) + &
                  AWG6 * UE(IS+ISM1,ID-IDM ) + &
                  AWG7 * UE(IS+ISM ,ID-IDM1) + &
                  AWG8 * UE(IS+ISM ,ID-IDM )
               EP2    = AWG1 * UE(IS+ISP1,ID-IDP1) + &
                  AWG2 * UE(IS+ISP1,ID-IDP ) + &
                  AWG3 * UE(IS+ISP ,ID-IDP1) + &
                  AWG4 * UE(IS+ISP ,ID-IDP )
               EM2    = AWG5 * UE(IS+ISM1,ID+IDM1) + &
                  AWG6 * UE(IS+ISM1,ID+IDM ) + &
                  AWG7 * UE(IS+ISM ,ID+IDM1) + &
                  AWG8 * UE(IS+ISM ,ID+IDM )

!            Contribution to interactions

               FACTOR = CONS * AF11(IS) * E00

               SA1A   = E00 * ( EP1*DAL1 + EM1*DAL2 ) * C1_VAL
               SA1B   = SA1A - EP1*EM1*DAL3 * C2_VAL
               SA2A   = E00 * ( EP2*DAL1 + EM2*DAL2 ) * C1_VAL
               SA2B   = SA2A - EP2*EM2*DAL3 * C2_VAL

               SA1 (IS,ID) = FACTOR * SA1B
               SA2 (IS,ID) = FACTOR * SA2B

               WRITE(PRINTF,"(' E00 EP1 EM1 EP2 EM2  :',5E11.4)") E00,EP1,EM1,EP2,EM2
               WRITE(PRINTF,"(' SA1A SA1B SA2A SA2B  :',4E11.4)") SA1A,SA1B,SA2A,SA2B
               WRITE(PRINTF,"(' IS ID SA1() SA2()    :',2I4,2E12.4)") IS,ID,SA1(IS,ID),SA2(IS,ID)
               WRITE(PRINTF,"(' FACTOR JACOBI        : ',2E12.4)") FACTOR,JACOBI
            ENDDO
         ENDDO
      END IF

!     *** Put source term together ***

      FAC = 1.

      IF (MSC.LE.64 .AND. MDC.LE.64) THEN
         BLOCK
            REAL :: SP1(64, 64), SP2(64, 64), SM1(64, 64), SM2(64, 64)
            DO J = 1, MDC
               !$OMP SIMD
               DO I = 1, MSC
                  SP1(I, J) = WISP * SA1(I - ISP1, J) + WISP1 * SA1(I - ISP, J)
                  SP2(I, J) = WISP * SA2(I - ISP1, J) + WISP1 * SA2(I - ISP, J)
                  SM1(I, J) = WISM * SA1(I - ISM1, J) + WISM1 * SA1(I - ISM, J)
                  SM2(I, J) = WISM * SA2(I - ISM1, J) + WISM1 * SA2(I - ISM, J)
               END DO
            END DO
            DO J = 1, MDC
               J_MP1 = MODULO(J - IDP1 - 1, MDC) + 1
               J_MP  = MODULO(J - IDP  - 1, MDC) + 1
               J_PP1 = MODULO(J + IDP1 - 1, MDC) + 1
               J_PP  = MODULO(J + IDP  - 1, MDC) + 1
               J_PM1 = MODULO(J + IDM1 - 1, MDC) + 1
               J_PM  = MODULO(J + IDM  - 1, MDC) + 1
               J_MM1 = MODULO(J - IDM1 - 1, MDC) + 1
               J_MM  = MODULO(J - IDM  - 1, MDC) + 1
               !$OMP SIMD
               DO I = 1, MSC
                  SFNL(I, J) = -2. * (SA1(I, J) + SA2(I, J)) &
                     + WIDP  * (SP1(I, J_MP1) + SP2(I, J_PP1)) &
                     + WIDP1 * (SP1(I, J_MP ) + SP2(I, J_PP )) &
                     + WIDM  * (SM1(I, J_PM1) + SM2(I, J_MM1)) &
                     + WIDM1 * (SM1(I, J_PM ) + SM2(I, J_MM ))
               END DO
            END DO
            IF (IDIA.EQ.1) THEN
               DO I = 1, MSC
                  INV_SI = FAC / (SPCSIG(I) * JACOBI)
                  !$OMP SIMD
                  DO J = 1, MDC
                     MEMNL4(J, I, IGP) = SFNL(I, J) * INV_SI
                  END DO
               END DO
            ELSE
               DO I = 1, MSC
                  INV_SI = FAC / (SPCSIG(I) * JACOBI)
                  !$OMP SIMD
                  DO J = 1, MDC
                     MEMNL4(J, I, IGP) = MEMNL4(J, I, IGP) + SFNL(I, J) * INV_SI
                  END DO
               END DO
            END IF
         END BLOCK
      ELSE
         DO ID = 1, IDHGH - MDC
            ID0   = 1 - ID
            DO IS = ISCLW, ISCHG
               SA1 (IS,MDC+ID) = SA1 (IS,  ID   )
               SA2 (IS,MDC+ID) = SA2 (IS,  ID   )
               SA1 (IS,  ID0 ) = SA1 (IS,MDC+ID0)
               SA2 (IS,  ID0 ) = SA2 (IS,MDC+ID0)
            ENDDO
         ENDDO
         IF (IDIA.EQ.1) THEN
            DO J = 1, MDC
               !$OMP SIMD PRIVATE(SIGPI)
               DO I = 1, MSC
                  SIGPI = SPCSIG(I) * JACOBI
                  SFNL(I,J) =   - 2. * ( SA1(I,J) + SA2(I,J) ) &
                     + AWG1 * ( SA1(I-ISP1,J-IDP1) + SA2(I-ISP1,J+IDP1) ) &
                     + AWG2 * ( SA1(I-ISP1,J-IDP ) + SA2(I-ISP1,J+IDP ) ) &
                     + AWG3 * ( SA1(I-ISP ,J-IDP1) + SA2(I-ISP ,J+IDP1) ) &
                     + AWG4 * ( SA1(I-ISP ,J-IDP ) + SA2(I-ISP ,J+IDP ) ) &
                     + AWG5 * ( SA1(I-ISM1,J+IDM1) + SA2(I-ISM1,J-IDM1) ) &
                     + AWG6 * ( SA1(I-ISM1,J+IDM ) + SA2(I-ISM1,J-IDM ) ) &
                     + AWG7 * ( SA1(I-ISM ,J+IDM1) + SA2(I-ISM ,J-IDM1) ) &
                     + AWG8 * ( SA1(I-ISM ,J+IDM ) + SA2(I-ISM ,J-IDM ) )
                  MEMNL4(J,I,IGP) = FAC * SFNL(I,J) / SIGPI
               ENDDO
            ENDDO
         ELSE
            DO J = 1, MDC
               !$OMP SIMD PRIVATE(SIGPI)
               DO I = 1, MSC
                  SIGPI = SPCSIG(I) * JACOBI
                  SFNL(I,J) =   - 2. * ( SA1(I,J) + SA2(I,J) ) &
                     + AWG1 * ( SA1(I-ISP1,J-IDP1) + SA2(I-ISP1,J+IDP1) ) &
                     + AWG2 * ( SA1(I-ISP1,J-IDP ) + SA2(I-ISP1,J+IDP ) ) &
                     + AWG3 * ( SA1(I-ISP ,J-IDP1) + SA2(I-ISP ,J+IDP1) ) &
                     + AWG4 * ( SA1(I-ISP ,J-IDP ) + SA2(I-ISP ,J+IDP ) ) &
                     + AWG5 * ( SA1(I-ISM1,J+IDM1) + SA2(I-ISM1,J-IDM1) ) &
                     + AWG6 * ( SA1(I-ISM1,J+IDM ) + SA2(I-ISM1,J-IDM ) ) &
                     + AWG7 * ( SA1(I-ISM ,J+IDM1) + SA2(I-ISM ,J-IDM1) ) &
                     + AWG8 * ( SA1(I-ISM ,J+IDM ) + SA2(I-ISM ,J-IDM ) )
                  MEMNL4(J,I,IGP) = MEMNL4(J,I,IGP) + FAC * SFNL(I,J) / SIGPI
               ENDDO
            ENDDO
         END IF
      END IF
   END BLOCK

!     *** test output ***

   IF (ITEST .GE. 50 .AND. TESTFL) THEN
      WRITE(PRINTF,*)
      WRITE(PRINTF,*) ' SWSNL4 subroutine '
      WRITE(PRINTF,"(' IDP IDP1 IDM IDM1     :',4I5)") IDP, IDP1, IDM, IDM1
      WRITE (PRINTF,"(' ISP ISP1 ISM ISM1     :',4I5)") ISP, ISP1, ISM, ISM1
      WRITE (PRINTF,"(' ISLOW ISHG IDLOW IDHG :',4I5)") ISLOW, ISHGH, IDLOW, IDHGH
      WRITE(PRINTF,"(' ICLW ICHG JACOBI      :',2I5,E12.4)") ISCLW, ISCHG, JACOBI
      WRITE (PRINTF,"(' AWG1 AWG2 AWG3 AWG4   :',4E12.4)") AWG1, AWG2, AWG3, AWG4
      WRITE (PRINTF,"(' AWG5 AWG6 AWG7 AWG8   :',4E12.4)") AWG5, AWG6, AWG7, AWG8
      WRITE (PRINTF,"(' S4MI S4MA D4MI D4MA   :',4I6)") MSC4MI, MSC4MA, MDC4MI, MDC4MA
      WRITE(PRINTF,"(' SNLC1  X  X2  CONS    :',4E12.4)") SNLC1,X,X2,CONS
      WRITE(PRINTF,"(' DEPTH KMESPC FACHFR PI:',4E12.4)") DEP2(IGP),KMESPC,FACHFR,PI
      WRITE(PRINTF,*)

!       *** value source term in every bin ***

      IF(ITEST.GE. 150 ) THEN
         DO I=1, MSC
            DO J=1, MDC
               WRITE(PRINTF,"(' I J MEMNL() SFNL() SPCSIG:',2I4,3E12.4)") I,J,MEMNL4(J,I,IGP),SFNL(I,J), &
                  SPCSIG(I)
            ENDDO
         ENDDO
      END IF
   END IF

   RETURN

end subroutine SWSNL4

!*********************************************************************
SUBROUTINE SWSNL8 (WWINT   ,UE      ,SA1     ,SA2     ,SPCSIG  , &
   SNLC1   ,DAL1    ,DAL2    ,DAL3    ,SFNL    , &
   DEP2    ,AC2     ,KMESPC  ,MEMNL4  ,FACHFR, AF11 ,IGP, TESTFL)
!*********************************************************************

   USE swan_service_interfaces, ONLY: STRACE
   USE swan_physics_selection
   USE swan_computational_grid
   USE swan_spectral_grid
   USE swan_math_constants
   USE swan_diagnostics_level
   USE swan_io_units

   IMPLICIT NONE(TYPE, EXTERNAL)

!   --|-----------------------------------------------------------|--
!     | Delft University of Technology                            |
!     | Faculty of Civil Engineering                              |
!     | Fluid Mechanics Section                                   |
!     | P.O. Box 5048, 2600 GA  Delft, The Netherlands            |
!     |                                                           |
!     | Programmers: H.L. Tolman, R.C. Ris                        |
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
!     40.41, Sep. 04: piecewise constant interpolation instead
!                     of bi-linear one
!     40.41, Oct. 04: common blocks replaced by modules, include files removed
!
!  2. Purpose
!
!     Calculate non-linear interaction using the discrete interaction
!     approximation (Hasselmann and Hasselmann 1985; WAMDI group 1988)
!     for the full circle.
!
!  3. Method
!
!     Discrete interaction approximation. To make interpolation simple,
!     the interactions are calculated in a "folded" space.
!
!                            Frequencies -->
!                 +---+---------------------+---------+- IDHGH
!              d  | 3 :          2          :    2    |
!              i  + - + - - - - - - - - - - + - - - - +- MDC
!              r  |   :                     :         |
!              e  | 3 :  original spectrum  :    1    |
!              c  |   :                     :         |
!              t. + - + - - - - - - - - - - + - - - - +- 1
!                 | 3 :          2          :    2    |
!                 +---+---------------------+---------+- IDLOW
!                 |   |                     |     ^   |
!              ISLOW  1                    MSC    |   ISHGH
!                     |                           |
!                   ISCLW                        ISCHG
!              lowest discrete               highest discrete
!                central bin                   central bin
!
!                            1 : Extra tail added beyond MSC
!                            2 : Spectrum copied outside ID range
!                            3 : Empty bins at low frequencies
!
!     ISLOW =  1  + ISM1
!     ISHGH = MSC + ISP1 - ISM1
!     ISCLW =  1
!     ISCHG = MSC - ISM1
!     IDLOW =  1  - MAX(IDM1,IDP1)
!     IDHGH = MDC + MAX(IDM1,IDP1)
!
!     Note: using this subroutine requires an additional array
!           with size MXC*MYC*MDC*MSC.
!
!  4. Argument variables
!
!     IGP   : grid address of the point being computed
!             (KCGRD(1) in upstream)
!     MCGRD : number of wet grid points of the computational grid
!     MDC   : grid points in theta-direction of computational grid
!     MDC4MA: highest array counter in directional space (Snl4)
!     MDC4MI: lowest array counter in directional space (Snl4)
!     MSC   : grid points in sigma-direction of computational grid
!     MSC4MA: highest array counter in frequency space (Snl4)
!     MSC4MI: lowest array counter in frequency space (Snl4)
!     WWINT : counters for quadruplet interactions

!     TESTFL : whether the grid point is a test point
   LOGICAL, INTENT(IN) :: TESTFL
   INTEGER, INTENT(IN) :: IGP
   REAL, INTENT(IN) :: AF11(MSC4MI:MSC4MA)
   INTEGER WWINT(*)

!     AC2   : action density
!     AF11  : scaling frequency
!     DAL1  : coefficient for the quadruplet interactions
!     DAL2  : coefficient for the quadruplet interactions
!     DAL3  : coefficient for the quadruplet interactions
!     DEP2  : depth
!     FACHFR
!     KMESPC: mean average wavenumber over full spectrum
!     MEMNL4
!     PI    : circular constant
!     SA1   : interaction contribution of first quadruplet (unfolded space)
!     SA2   : interaction contribution of second quadruplet (unfolded space)
!     SFNL
!     SNLC1
!     SPCSIG: relative frequencies in computational domain in sigma-space
!     UE    : "unfolded" spectrum

   REAL    DAL1, DAL2, DAL3, FACHFR, KMESPC, SNLC1
   REAL    AC2(MDC,MSC,MCGRD)
   REAL    DEP2(MCGRD)
   REAL    MEMNL4(MDC,MSC,MCGRD)
   REAL    SA1(MSC4MI:MSC4MA,MDC4MI:MDC4MA)
   REAL    SA2(MSC4MI:MSC4MA,MDC4MI:MDC4MA)
   REAL    SFNL(MSC4MI:MSC4MA,MDC4MI:MDC4MA)
   REAL    SPCSIG(MSC)
   REAL    UE(MSC4MI:MSC4MA,MDC4MI:MDC4MA)

!  7. Common blocks used
!
!
!  8. Subroutines used
!
!     ---
!
!  9. Subroutines calling
!
!     SOURCE (in SWANCOM1)
!
! 12. Structure
!
!     -------------------------------------------
!       Initialisations.
!       Calculate proportionality constant.
!       Prepare auxiliary spectrum.
!       Calculate (unfolded) interactions :
!       -----------------------------------------
!         Energy at interacting bins
!         Contribution to interactions
!         Fold interactions to side angles
!       -----------------------------------------
!       Put source term together
!     -------------------------------------------
!
! 13. Source text
!
!*******************************************************************

   INTEGER, SAVE :: IENT = 0
   INTEGER   IS      ,ID      ,ID0     ,I       ,J       , &
      ISLOW   ,ISHGH   ,IDLOW   ,IDHGH   , &
      IDPP    ,IDMM    ,ISPP    ,ISMM    , &
      ISCLW   ,ISCHG   ,IDDUM

   REAL      X       ,X2      ,CONS    ,FACTOR  ,SNLCS1  ,SNLCS2  , &
      SNLCS3  ,E00     ,EP1     ,EM1     ,EP2     ,EM2     , &
      SA1A    ,SA1B    ,SA2A    ,SA2B    , &
      JACOBI  ,SIGPI

   IF (LTRACE) CALL STRACE (IENT,'SWSNL8')

   ISLOW  = WWINT(9)
   ISHGH  = WWINT(10)
   ISCLW  = WWINT(11)
   ISCHG  = WWINT(12)
   IDLOW  = WWINT(13)
   IDHGH  = WWINT(14)
   IDPP   = WWINT(21)
   IDMM   = WWINT(22)
   ISPP   = WWINT(23)
   ISMM   = WWINT(24)

!     *** Calculate prop. constant.                           ***
!     *** Calculate factor R(X) to calculate the NL wave-wave ***
!     *** interaction for shallow water                       ***
!     *** SNLC1 = 1/GRAV**4                                   ***         40.17

   SNLCS1 = PQUAD(3)
   SNLCS2 = PQUAD(4)
   SNLCS3 = PQUAD(5)
   X      = MAX ( 0.75 * DEP2(IGP) * KMESPC , 0.5 )
   X2     = MAX ( -1.E15, SNLCS3*X)
   CONS   = SNLC1 * ( 1. + SNLCS1/X * (1.-SNLCS2*X) * EXP(X2))
   JACOBI = 2. * PI

!     *** extend the area with action density at periodic boundaries ***

   DO IDDUM = IDLOW, IDHGH
      ID = MOD ( IDDUM - 1 + MDC , MDC ) + 1
      DO IS=1, MSC
         UE (IS,IDDUM) = AC2(ID,IS,IGP) * SPCSIG(IS) * JACOBI
      ENDDO
   ENDDO

   DO ID = IDLOW, IDHGH
      DO IS = MSC+1, ISHGH
         UE(IS,ID) = UE(IS-1,ID) * FACHFR
      ENDDO
   ENDDO

!     *** Calculate (unfolded) interactions ***
!     *** Energy at interacting bins        ***

   DO ID = 1, MDC
      DO IS = ISCLW, ISCHG
         E00 = UE(IS     ,ID     )
         EP1 = UE(IS+ISPP,ID+IDPP)
         EM1 = UE(IS+ISMM,ID-IDMM)
         EP2 = UE(IS+ISPP,ID-IDPP)
         EM2 = UE(IS+ISMM,ID+IDMM)

!         Contribution to interactions

         FACTOR = CONS * AF11(IS) * PQUAD(2) * E00

         SA1A   = E00 * ( EP1*DAL1 + EM1*DAL2 )
         SA1B   = SA1A - EP1*EM1*DAL3
         SA2A   = E00 * ( EP2*DAL1 + EM2*DAL2 )
         SA2B   = SA2A - EP2*EM2*DAL3

         SA1 (IS,ID) = FACTOR * SA1B
         SA2 (IS,ID) = FACTOR * SA2B

      ENDDO
   ENDDO

!     *** Fold interactions to side angles -> domain in theta is ***
!     *** periodic                                               ***

   DO ID = 1, IDHGH - MDC
      ID0   = 1 - ID
      DO IS = ISCLW, ISCHG
         SA1 (IS,MDC+ID) = SA1 (IS,  ID   )
         SA2 (IS,MDC+ID) = SA2 (IS,  ID   )
         SA1 (IS,  ID0 ) = SA1 (IS,MDC+ID0)
         SA2 (IS,  ID0 ) = SA2 (IS,MDC+ID0)
      ENDDO
   ENDDO

!     *** Put source term together (To save space I=IS and ***
!     *** J=MDC is used)  ----                             ***

   DO I = 1, MSC
      SIGPI = SPCSIG(I) * JACOBI
      DO J = 1, MDC
         SFNL(I,J) =   - 2. * ( SA1(I,J) + SA2(I,J) ) &
            + ( SA1(I-ISPP,J-IDPP) + SA2(I-ISPP,J+IDPP) ) &
            + ( SA1(I-ISMM,J+IDMM) + SA2(I-ISMM,J-IDMM) )

!         *** store value in auxiliary array and use values in ***
!         *** next four sweeps (see subroutine FILNL3)         ***

         MEMNL4(J,I,IGP) = SFNL(I,J) / SIGPI
      ENDDO
   ENDDO

!     *** value source term in every bin ***

   IF ( ITEST.GE.150 .AND. TESTFL ) THEN
      DO I=1, MSC
         DO J=1, MDC
            WRITE(PRINTF,"(' I J MEMNL() SFNL() SPCSIG:',2I4,3E12.4)") I,J,MEMNL4(J,I,IGP),SFNL(I,J), &
               SPCSIG(I)
         ENDDO
      ENDDO
   END IF

   RETURN

end subroutine SWSNL8

!*******************************************************************

SUBROUTINE FILNL3 (WINDOW, IMATRA, IMATDA, AC2, MEMNL4, PLNL4S, REDC0, REDC1, IGP, TESTFL, IPTST, STORE_REDS)

!*******************************************************************

   USE swan_service_interfaces, ONLY: STRACE
   USE swan_physics_selection
   USE swan_computational_grid
   USE swan_spectral_grid
   USE swan_test_output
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
!  0. Authors
!
!     40.23: Marcel Zijlema
!     40.41: Marcel Zijlema
!     40.85: Marcel Zijlema
!
!  1. Updates
!
!     40.23, Aug. 02: rhs and main diagonal adjusted according to Patankar-rules
!     40.41, Oct. 04: common blocks replaced by modules, include files removed
!     40.85, Aug. 08: store quadruplets for output purposes
!
!  2. Purpose
!
!     Fill the IMATRA/IMATDA arrays with the nonlinear wave-wave interaction
!     source term for a gridpoint ix,iy per sweep direction
!
!  3. Method
!
!
!  4. Argument variables
!
!     IGP   : grid address of the point being computed
!             (KCGRD(1) in upstream)
!     WINDOW  : spectral window of the grid point: the directional range
!             per frequency (IDCMIN, IDCMAX) and the maximum frequency
!             counter that is propagated (ISSTOP)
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
!     SOURCE (in SWANCOM1)
!
! 12. Structure
!
!     -------------------------------------------
!     Do for every frequency and spectral direction within a sweep
!         fill IMATRA/IMATDA
!     -------------------------------------------
!     End of FILNL3
!     -------------------------------------------
!
! 13. Source text
!
!*******************************************************************

!     TESTFL : whether the grid point is a test point
!     IPTST  : sequence number of that test point
   LOGICAL, INTENT(IN) :: TESTFL
   LOGICAL, INTENT(IN), OPTIONAL :: STORE_REDS
   INTEGER, INTENT(IN) :: IPTST
   TYPE(spectral_window_t) :: WINDOW

   INTEGER, INTENT(IN) :: IGP
   INTEGER, SAVE :: IENT = 0
   INTEGER :: IS, ID, IDDUM, ID_LO, ID_HI, NSEG, ISEG, SEG_LO(2), SEG_HI(2)
   REAL    :: VAL, DTERM, GAIN, LOSS
   LOGICAL :: KEEP_REDS

   REAL      IMATRA(MDC,MSC)           , &
      IMATDA(MDC,MSC)           , &
      AC2(MDC,MSC,MCGRD)        , &
      PLNL4S(MDC,MSC,NPTST)     , &
      MEMNL4(MDC,MSC,MCGRD)

   REAL ::   REDC0 (MDC,MSC,MREDS)
   REAL ::   REDC1 (MDC,MSC,MREDS)

   IF (LTRACE) CALL STRACE (IENT,'FILNL3')

   KEEP_REDS = .TRUE.
   IF (PRESENT(STORE_REDS)) KEEP_REDS = STORE_REDS

   IF (.NOT.TESTFL .AND. .NOT.KEEP_REDS) THEN
      DO IS = 1, WINDOW%ISSTOP
         ID_LO = WINDOW%IDCMIN(IS)
         ID_HI = WINDOW%IDCMAX(IS)
         IF (ID_LO .GT. ID_HI) CYCLE
         IF (ID_LO .LT. 1) THEN
            NSEG      = 2
            SEG_LO(1) = ID_LO + MDC
            SEG_HI(1) = MDC
            SEG_LO(2) = 1
            SEG_HI(2) = ID_HI
         ELSE IF (ID_HI .GT. MDC) THEN
            NSEG      = 2
            SEG_LO(1) = ID_LO
            SEG_HI(1) = MDC
            SEG_LO(2) = 1
            SEG_HI(2) = ID_HI - MDC
         ELSE
            NSEG      = 1
            SEG_LO(1) = ID_LO
            SEG_HI(1) = ID_HI
         END IF
         DO ISEG = 1, NSEG
            !$OMP SIMD PRIVATE(VAL, GAIN, LOSS)
            DO ID = SEG_LO(ISEG), SEG_HI(ISEG)
               VAL  = MEMNL4(ID,IS,IGP)
               GAIN = IMATRA(ID,IS) + VAL
               LOSS = IMATDA(ID,IS) - VAL / MAX(1.E-18, AC2(ID,IS,IGP))
               IMATRA(ID,IS) = MERGE(GAIN, IMATRA(ID,IS), VAL .GT. 0.)
               IMATDA(ID,IS) = MERGE(IMATDA(ID,IS), LOSS, VAL .GT. 0.)
            END DO
         END DO
      END DO
   ELSE
      do IS=1, WINDOW%ISSTOP
         do IDDUM = WINDOW%IDCMIN(IS), WINDOW%IDCMAX(IS)
            ID = IDDUM
            IF (ID.LT.1) ID = ID + MDC
            IF (ID.GT.MDC) ID = ID - MDC
            VAL = MEMNL4(ID,IS,IGP)
            IF(TESTFL) PLNL4S(ID,IS,IPTST) = VAL
            IF (VAL.GT.0.) THEN
               IMATRA(ID,IS) = IMATRA(ID,IS) + VAL
               IF (KEEP_REDS) REDC0(ID,IS,1) = REDC0(ID,IS,1) + VAL
            ELSE
               DTERM = VAL / MAX(1.E-18, AC2(ID,IS,IGP))
               IMATDA(ID,IS) = IMATDA(ID,IS) - DTERM
               IF (KEEP_REDS) REDC1(ID,IS,1) = REDC1(ID,IS,1) + DTERM
            END IF
         end do
      end do
   END IF

   IF ( TESTFL .AND. ITEST.GE.50 ) THEN
      WRITE(PRINTF,"(' FILNL3: ID_MIN ID_MAX MSC ISTOP :',4I6)") WINDOW%IDCMIN(1),WINDOW%IDCMAX(1),MSC,WINDOW%ISSTOP
      IF ( ITEST .GE. 100 ) THEN
         DO IS=1, WINDOW%ISSTOP
            DO IDDUM = WINDOW%IDCMIN(IS), WINDOW%IDCMAX(IS)
               ID = IDDUM
               IF (ID.LT.1) ID = ID + MDC
               IF (ID.GT.MDC) ID = ID - MDC
               WRITE(PRINTF,"(' FILNL3: IS ID MEMNL()          :',2I6,E12.4)") IS,ID,MEMNL4(ID,IS,IGP)
            ENDDO
         ENDDO
      ENDIF
   ENDIF

   RETURN
!     End of FILNL3
end subroutine FILNL3

!----------------------------------------------------------------------
SUBROUTINE SWINTFXNL ( ASWAN,SIGMA,DIR,NDIR,NSIG,NGRID,DEPTH, &
   IQTYPE,SNL,KCGRD,ICMAX,IERROR,IGP )
!----------------------------------------------------------------------
!
!   +-------+    ALKYON Hydraulic Consultancy & Research
!   |       |    Gerbrant Ph. van Vledder
!   |   +---+
!   |   | +---+  Last update:  9 September 2002
!   +---+ |   |  Release: 5.0
!         +---+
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

   USE M_PARALL
   USE serv_xnl4v5
   USE m_xnldata

   IMPLICIT NONE(TYPE, EXTERNAL)
!-----------------------------------------------------------------------------------
!
!  0. Update history
!
!     Date Modification
!
!     25/02/1999 Initial version
!     16/03/1999 Interface with SWAN updated
!     24/03/1999 Interface extended with KCGRD and ICMAX
!     22/06/1999 Parameter IERR added to interface
!     20/07/1999 Call to Q_QMAIN modified
!     25/07/1999 Output files updated
!     24/09/1999 Finite depth effects included
!     25/11/1999 Bug fixed in deleting files
!     27/12/1999 Interface extended with grav,rho and ftail
!     02/02/2001 Interface modified, was N(k), now A(sigma) like SWAN
!     06/11/2001 Bug fixed in initialisation of Snl
!     08/08/2002 Version 4
!     22/08/2002 Size of direction array modified to conform with SWAN 40.11
!     09/09/2002 Release 5
!     18/05/2004 Implemented in SWAN 40.41, with adapted values of IQTYPE
!
!
!  1. Purpose:
!
!     interface with SWAN model to compute nonlinear transfer with
!     the XNL method for given action density spectrum
!
!  2. Method
!
!     Resio/Tracy deep water geometric scaling
!     Rewritten by Gerbrant van Vledder
!
!  3. Parameter list:
!
! Type     I/O         Name      Description
!----------------------------------------------------------------------------------
   INTEGER, INTENT(IN) :: NDIR ! number of directions
   INTEGER, INTENT(IN) :: NSIG ! number of sigma values in array
   INTEGER, INTENT(IN) :: NGRID ! number of sea points in the comp. grid
   INTEGER, INTENT(IN) :: IQTYPE ! method of computing nonlinear quadruplet
!                                                      interactions
   REAL   , INTENT(IN) :: ASWAN(NDIR,NSIG,NGRID) ! action density spectrum as a
!                                                    ! function of (sigma,dir)
   REAL   , INTENT(IN) :: SIGMA(NSIG) ! Intrinsic frequencies
   REAL   , INTENT(IN) :: DIR(NDIR,6) ! directions in radians (when second index =1)
   REAL   , INTENT(IN) :: DEPTH(NGRID) ! depth array
   INTEGER, INTENT(IN) :: ICMAX ! number of points of the computational stencil
   INTEGER, INTENT(IN) :: KCGRD(ICMAX) ! grid addresses for points of computational stencil
   INTEGER, INTENT(IN) :: IGP ! current grid address
   REAL   , INTENT(INOUT):: SNL(NDIR,NSIG,NGRID) ! nonlinear quadruplet interaction computed with
!                                                    ! a certain exact method (sigma,dir)
   INTEGER, INTENT(OUT):: IERROR ! Error indicator. If no errors are detected IERR=0
!--------------------------------------------------------------------------------------------------
!
!  4. Error messages
!
!     An error message is produced within the QUAD system.
!     If no errors are detected IERROR=0
!     1, incorrect IQUAD
!     2, depth < 0
!
!  5. Subroutines calling
!
!     SOURCE
!
!  6. Subroutines used
!
!  7. Remarks
!
!     The SWAN spectrum is given as an action density spectrum
!     as a function of Sigma and Theta: ASWAN(itheta,isig)
!
!     SWINTFXNL is called for each active grid point in a stencil
!     and for each time the complete array with all grid points
!     is given. Related grid points are specified in the array
!     KCGRD and ICMAX.
!
!  8. Structure
!
!  9. Switches
!
! 10. Source code
!------------------------------------------------------------------------------
!     Local parameters

   INTEGER ISIG,IDIR ! counters
   INTEGER IGRID ! grid index
   INTEGER IQUAD ! type of computational method for Xnl

!     --- assign arrays for intermediate storage of results

   REAL AQUAD(NSIG,NDIR) ! action density spectrum A(sigma,dir)
   REAL XNL(NSIG,NDIR) ! transfer rate dA/dt(sigma,dir)
   REAL DIAG(NSIG,NDIR) ! diagonal term (dXnl/dA)
   REAL DIRR(NDIR) ! single array with directions in radians
!------------------------------------------------------------------------------
!
!     --- initialisations

   IERROR  = 0

   IGRID   = IGP ! set index of current grid index
   DIRR(:) = DIR(:,1) ! copy radian directions to single array

   SNL(:,:,IGRID)  = 0.
   DIAG            = 0.

!     --- check value of iquad

   IF ((IQTYPE.NE.51).AND.(IQTYPE.NE.52).AND.(IQTYPE.NE.53)) THEN
      IERROR = 1
      RETURN
   END IF

!  N.B. Take care of different order of indices in QUAD compared to SWAN
!
!     --- compute nonlinear interactions per individual spectrum
!         switch order of indices

   DO ISIG = 1, NSIG
      DO IDIR = 1, NDIR
         AQUAD(ISIG,IDIR) = ASWAN(IDIR,ISIG,IGRID)
      END DO
   END DO

!     --- transform parameter iquad of SWAN to the parameter iq_quad as
!         needed by the QUAD suite

   IQUAD = IQTYPE - 50

!     IQTYPE/IQUAD = 51/1   ! deep water transfer
!     IQTYPE/IQUAD = 52/2   ! deep water transfer with WAM depth scaling
!     IQTYPE/IQUAD = 53/3   ! finite depth transfer
!
!     --- call of main subroutine to compute nonlinear quadruplet interactions
!         for a given action density spectrum on a given spectral grid

   XNL   = 0.
   DIAG  = 0.
   CALL XNL_MAIN( AQUAD,SIGMA,DIRR,NSIG,NDIR,DEPTH(IGRID),IQUAD, &
      XNL,DIAG,INODE,IERROR )

   IF (IERROR.NE.0) RETURN

!     --- convert nonlinear transfer to SWAN convention, only sequence of indices

   DO ISIG = 1, NSIG
      DO IDIR = 1, NDIR
         SNL(IDIR,ISIG,IGRID) = XNL(ISIG,IDIR)
      END DO
   END DO

   RETURN

end subroutine SWINTFXNL

!********************************************************************

!****************************************************************

SUBROUTINE FAC3WW ( DEP, SPCSIG, TRIADS )

!****************************************************************

   USE swan_triads, ONLY: TCOEF
   USE swan_service_interfaces, ONLY: STRACE
   USE swan_wave_physics, ONLY: KSCIP1
   USE m_propcache, ONLY: prop_cache_valid, prop_kwave, prop_cgo, prop_dep
   USE swan_diagnostics_level
   USE swan_physics_selection
   USE swan_physical_settings
   USE swan_computational_grid
   USE swan_computational_grid_kind, ONLY: OPTG
   USE swan_spectral_grid
   USE swan_math_constants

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
!     42.01: Marcel Zijlema
!     42.15: Marcel Zijlema
!
!  1. Updates
!
!     42.01, November 2022: new subroutine
!     42.15,      May 2024: extenstion FTIM
!
!  2. Purpose
!
!     computes frequency-dependent interpolation factors
!     and frequency- and space-dependent scaling factors
!     for the triad-wave interactions
!
!  4. Argument variables
!
!     DEP         water depth
!     SPCSIG      relative frequencies
!     TRIADS      triad state; on input it says whether the interactions
!                 are collinear (TCOLL), on output it holds the
!                 interpolation counters and weight factors of the lower
!                 and higher harmonics (ISM, ISM1, ISP, ISP1, WISM, WISM1,
!                 WISP, WISP1, and those of 3/2 times the frequency), the
!                 frequency-dependent interpolation data (QTRI1) and the
!                 frequency- and space-dependent scaling factors (QTRI2);
!                 in upstream these were module variables of M_SNL3

   TYPE(triad_state_t), INTENT(INOUT) :: TRIADS
   REAL :: DEP(MCGRD)
   REAL :: SPCSIG(MSC)

!  6. Local variables
!
!     A     :     = (kd)^2
!     C0    :     phase velocity at central bin
!     CG    :     group velocity as function of frequency
!     CG1   :     group velocity at first frequency bin
!     CG2   :     group velocity at second frequency bin
!     DEPLOC:     local water depth
!     DF    :     frequency step
!     DK    :     wave number mismatch
!     FT    :     = tanh(kd)/kd
!     I1    :     auxiliary integer
!     I2    :     auxiliary integer
!     IENT  :     number of entries
!     IP    :     counter
!     IS    :     loop counter
!     IS1   :     first loop counter in frequency space
!     IS2   :     second loop counter in frequency space
!     IS3   :     frequency index of third component
!     ISB   :     broken frequency index for third component
!     ISLOW :     lowest frequency index for second component
!     J     :     counter
!     K     :     wave number as function of frequency
!     K1    :     wave number at first frequency bin
!     K2    :     wave number at second frequency bin
!     K3    :     wave number at third interpolated bin
!     KB    :     SPB (empirical) parameter that represents
!                 the broadness of resonance condition
!     KM    :     mean wave number
!     P     :     shape coefficient (=4/3)
!     R     :     the numerator of the transfer function
!     RINT  :     interaction coefficient
!     S     :     the denominator of the transfer function
!     SIG1  :     frequency of first component
!     SIG2  :     frequency of second component
!     SIG3  :     frequency of third component
!     W0    :     radian frequency of bound super harmonic (p)
!     WIS   :     interpolation weight factor
!     WM    :     radian frequency of secondary harmonic (m)
!     WPM   :     radian frequency of primary harmonic (p-m)
!     WN0   :     wave number of bound super harmonic (p)
!     WNM   :     wave number of secondary harmonic (m)
!     WNPM  :     wave number of primary harmonic (p-m)
!     XIS   :     rate between two succeeding frequency counters
!     XISLN :     log of XIS

   INTEGER, SAVE :: IENT = 0
   INTEGER I1, I2, IP, IS, IS1, IS2, IS3, ISLOW, J, PREV_IP
   REAL    C0, R, S, RINT, W0, WM, WPM, WN0, WNM, WNPM, &
      XIS, XISLN
   REAL    A, CG(MSC), CG1, CG2, DEPLOC, DF, DK, FT, ISB, &
      K(MSC), K1, K2, K3, KB, KM, P, PREV_DEP, SIG1, SIG2, SIG3, WIS
   REAL    K3A(1), SIG3A(1), KPOWER(MSC)
   LOGICAL :: USE_PROP_CACHE, CACHE_HIT

! 13. Source text

   ASSOCIATE(ISM => TRIADS%lower_index, &
      ISM1 => TRIADS%lower_index_next, &
      ISP => TRIADS%upper_index, &
      ISP1 => TRIADS%upper_index_next, &
      WISM => TRIADS%lower_weight, &
      WISM1 => TRIADS%lower_weight_next, &
      WISP => TRIADS%upper_weight, &
      WISP1 => TRIADS%upper_weight_next, &
      ISH => TRIADS%three_halves_index, &
      ISH1 => TRIADS%three_halves_index_next, &
      WISH => TRIADS%three_halves_weight, &
      WISH1 => TRIADS%three_halves_weight_next, &
      QTRI1 => TRIADS%interpolation, &
      QTRI2 => TRIADS%scaling, &
      TCOLL => TRIADS%collinear)
      IF (LTRACE) CALL STRACE (IENT,'FAC3WW')

      IF ( ITRIAD.NE.2 .AND. ITRIAD.NE.3 ) QTRI2 = 0.
!     With a mud layer the cache holds the wave number of the muddy bottom
!     (KSCIP2); the triads use that of a rigid bottom (KSCIP1), as upstream.
      USE_PROP_CACHE = prop_cache_valid .AND. ALLOCATED(prop_kwave) .AND. &
         ALLOCATED(prop_cgo) .AND. ALLOCATED(prop_dep) .AND. IMUD.NE.IMUD_ON
      IF (USE_PROP_CACHE) THEN
         USE_PROP_CACHE = SIZE(prop_kwave,1).EQ.MSC .AND. SIZE(prop_kwave,2).EQ.MCGRD .AND. &
            SIZE(prop_dep).EQ.MCGRD
      END IF

      IF ( ITRIAD.EQ.1 .OR. ITRIAD.EQ.11 ) THEN

!        --- compute some indices in sigma space

         I2    = INT (FLOAT(MSC) / 2.)
         I1    = I2 - 1
         XIS   = SPCSIG(I2) / SPCSIG(I1)
         XISLN = LOG( XIS )

!        --- indices of second harmonic (self interaction)

         ISP  (2) = INT( LOG(2.) / XISLN )
         ISP1 (2) = ISP(2) + 1
         WISP (2) = (2. - XIS**ISP(2)) / (XIS**ISP1(2) - XIS**ISP(2))
         WISP1(2) = 1. - WISP(2)

         ISM  (2,1) = INT( LOG(0.5) / XISLN )
         ISM1 (2,1) = ISM(2,1) - 1
         WISM (2,1) = (XIS**ISM(2,1) -0.5) / &
            (XIS**ISM(2,1) - XIS**ISM1(2,1))
         WISM1(2,1) = 1. - WISM(2,1)

!        --- indices of third harmonic (sum interaction)

         ISP  (3) = INT( LOG(3.) / XISLN )
         ISP1 (3) = ISP(3) + 1
         WISP (3) = (3. - XIS**ISP(3)) / (XIS**ISP1(3) - XIS**ISP(3))
         WISP1(3) = 1. - WISP(3)

!        --- indices of 3/2 times the frequency, where f is the secondary
!            wave (2p) of a third harmonic 3p; only the energy-conserving
!            form of SWLTA uses them (BF-63)

         ISH   = INT( LOG(1.5) / XISLN )
         ISH1  = ISH + 1
         WISH  = (1.5 - XIS**ISH) / (XIS**ISH1 - XIS**ISH)
         WISH1 = 1. - WISH

         ISM  (3,1) = INT( LOG(1./3.) / XISLN )
         ISM1 (3,1) = ISM(3,1) - 1
         WISM (3,1) = (XIS**ISM(3,1) -1./3.) / &
            (XIS**ISM(3,1) - XIS**ISM1(3,1))
         WISM1(3,1) = 1. - WISM(3,1)

         ISM  (3,2) = INT( LOG(2./3.) / XISLN )
         ISM1 (3,2) = ISM(3,2) - 1
         WISM (3,2) = (XIS**ISM(3,2) -2./3.) / &
            (XIS**ISM(3,2) - XIS**ISM1(3,2))
         WISM1(3,2) = 1. - WISM(3,2)

         !$OMP PARALLEL DEFAULT(SHARED) &
            !$OMP PRIVATE(IP, PREV_IP, PREV_DEP, DEPLOC, CACHE_HIT, K, CG, CG1, IS, &
            !$OMP W0, WN0, C0, WM, WNM, WPM, WNPM, R, S, RINT) &
            !$OMP IF(MCGRD.GE.64 .AND. .NOT.LTRACE)
         PREV_IP = 0
         PREV_DEP = -1.
         !$OMP DO SCHEDULE(STATIC)
         DO IP = MERGE(1, 2, OPTG.EQ.5), MCGRD

            DEPLOC = DEP(IP)

            IF ( DEPLOC.LE.DEPMIN ) CYCLE

            IF ( PREV_IP.GT.0 .AND. DEPLOC.EQ.PREV_DEP ) THEN
               QTRI2(1:MSC,IP,1:2) = QTRI2(1:MSC,PREV_IP,1:2)
               CYCLE
            ENDIF

!           --- compute wave number and group velocity (reuse SWAPRE cache when available)

!           (two tests: Fortran may read prop_dep even when the first is false)
            CACHE_HIT = .FALSE.
            IF ( USE_PROP_CACHE ) CACHE_HIT = prop_dep(IP).EQ.DEPLOC
            IF ( CACHE_HIT ) THEN
               K(1:MSC)  = prop_kwave(1:MSC, IP)
               CG(1:MSC) = prop_cgo(1:MSC, IP)
            ELSE
               CALL KSCIP1 (MSC, SPCSIG, DEPLOC, K, CG)
            END IF

            CG1 = 1.

!           --- compute LTA scaling factor

            DO IS = 1, MSC

               IF (ITRIAD.EQ.11) CG1 = CG(IS)

!              --- bound super harmonic (sum frequency)
               W0  = SPCSIG(IS)
               WN0 = K     (IS)
               C0  = W0 / WN0

!              --- primary wave (half the sum frequency)
               IF ( IS.GT.-ISM1(2,1) ) THEN
                  WM  = WISM (2,1) * SPCSIG(IS+ISM1(2,1)) + &
                     WISM1(2,1) * SPCSIG(IS+ISM (2,1))
                  WNM = WISM (2,1) * K     (IS+ISM1(2,1)) + &
                     WISM1(2,1) * K     (IS+ISM (2,1))
               ELSE
                  WM  = 0.
                  WNM = 0.
               END IF

!              compute interaction coefficient of self-self component
               CALL TCOEF (W0,WM,WM,WN0,WNM,WNM,DEPLOC,R,S)
               RINT = R / S

               QTRI2(IS,IP,1) = PTRIAD(1) * CG1 * C0 * RINT**2

!              --- primary wave (one third of the sum frequency)
               IF ( IS.GT.-ISM1(3,1) ) THEN
                  WPM  = WISM (3,1) * SPCSIG(IS+ISM1(3,1)) + &
                     WISM1(3,1) * SPCSIG(IS+ISM (3,1))
                  WNPM = WISM (3,1) * K     (IS+ISM1(3,1)) + &
                     WISM1(3,1) * K     (IS+ISM (3,1))
               ELSE
                  WPM  = 0.
                  WNPM = 0.
               END IF

!              --- secondary wave (two third of the sum frequency)
               IF ( IS.GT.-ISM1(3,2) ) THEN
                  WM  = WISM (3,2) * SPCSIG(IS+ISM1(3,2)) + &
                     WISM1(3,2) * SPCSIG(IS+ISM (3,2))
                  WNM = WISM (3,2) * K     (IS+ISM1(3,2)) + &
                     WISM1(3,2) * K     (IS+ISM (3,2))
               ELSE
                  WM  = 0.
                  WNM = 0.
               END IF

!              compute interaction coefficient for third harmonic
               CALL TCOEF (W0,WM,WPM,WN0,WNM,WNPM,DEPLOC,R,S)
               RINT = R / S

               QTRI2(IS,IP,2) = PTRIAD(1) * CG1 * C0 * RINT**2

            ENDDO

            PREV_IP = IP
            PREV_DEP = DEPLOC

         ENDDO
         !$OMP END DO
         !$OMP END PARALLEL

      ELSE IF ( ITRIAD.EQ.2 .OR. ITRIAD.EQ.3 ) THEN

         QTRI1 = 0.

!        The interpolation weights, cutoffs and third frequencies depend only
!        on the spectral grid. Pack active pairs (3 pre-multiplied coefs) and
!        tail pairs (1 pre-multiplied coef) contiguously per grid point.
         BLOCK
            INTEGER :: NFREQ_TRI, N_SUM, N_DIF, PACK_DIM, ITRF, P_OFF, L
            INTEGER :: S_IS1, S_IS2, D_IS1, D_IS2, JJ
            REAL    :: DEP_2, DEP_3, B_C, B2_C, B3_C, INV_G, M2_INV_G
            REAL    :: KLM, WLM2, FAC1, FAC2, PROD, RR, SS, CC1, CC2, CC3, Q1
            INTEGER, ALLOCATABLE :: SUM_IS1(:), SUM_IS2(:), SUM_J(:), SUM_OFF(:)
            INTEGER, ALLOCATABLE :: DIF_IS1(:), DIF_IS2(:), DIF_J(:), DIF_OFF(:)
            LOGICAL, ALLOCATABLE :: SUM_ACT(:), DIF_ACT(:)
            REAL, ALLOCATABLE :: SIG3_ALL(:), K3_ALL(:), DF_S(:)
            REAL, ALLOCATABLE :: SC1(:), SC2(:), SC3(:), DC1(:), DC2(:), DC3(:)

            NFREQ_TRI = TRIADS%frequency_dimension
            N_SUM = MSC * (MSC - 1) / 2
            N_DIF = MSC * MSC
            ALLOCATE(SIG3_ALL(NFREQ_TRI), DF_S(MSC))
            ALLOCATE(SUM_IS1(N_SUM), SUM_IS2(N_SUM), SUM_J(N_SUM), SUM_OFF(N_SUM), SUM_ACT(N_SUM))
            ALLOCATE(DIF_IS1(N_DIF), DIF_IS2(N_DIF), DIF_J(N_DIF), DIF_OFF(N_DIF), DIF_ACT(N_DIF))

            IF (.NOT.ALLOCATED(TRIADS%ftim_sum_cut)) THEN
               ALLOCATE(TRIADS%ftim_sum_cut(MSC), TRIADS%ftim_dif_cut(MSC))
            ELSE IF (SIZE(TRIADS%ftim_sum_cut).NE.MSC) THEN
               DEALLOCATE(TRIADS%ftim_sum_cut, TRIADS%ftim_dif_cut)
               ALLOCATE(TRIADS%ftim_sum_cut(MSC), TRIADS%ftim_dif_cut(MSC))
            END IF
            IF (.NOT.ALLOCATED(TRIADS%ftim_ipm)) THEN
               ALLOCATE(TRIADS%ftim_ipm(NFREQ_TRI), TRIADS%ftim_wis(NFREQ_TRI), TRIADS%ftim_w1m(NFREQ_TRI))
            ELSE IF (SIZE(TRIADS%ftim_ipm).NE.NFREQ_TRI) THEN
               DEALLOCATE(TRIADS%ftim_ipm, TRIADS%ftim_wis, TRIADS%ftim_w1m)
               ALLOCATE(TRIADS%ftim_ipm(NFREQ_TRI), TRIADS%ftim_wis(NFREQ_TRI), TRIADS%ftim_w1m(NFREQ_TRI))
            END IF
            TRIADS%ftim_ipm = 0
            TRIADS%ftim_wis = 0.
            TRIADS%ftim_w1m = 0.

            DO IS2 = 1, MSC
               DF_S(IS2) = FRINTF * SPCSIG(IS2) / PI2
            END DO

            J = 0
            S_IS1 = 0
            D_IS1 = 0
            P_OFF = 1
            DO IS1 = 1, MSC
               SIG1 = SPCSIG(IS1)
               TRIADS%ftim_sum_cut(IS1) = 0
               DO IS2 = 1, IS1 - 1
                  SIG2 = SPCSIG(IS2)
                  SIG3 = SIG1 - SIG2
                  J = J + 1
                  S_IS1 = S_IS1 + 1
                  SIG3_ALL(J) = SIG3
                  SUM_IS1(S_IS1) = IS1
                  SUM_IS2(S_IS1) = IS2
                  SUM_J(S_IS1)   = J
                  SUM_OFF(S_IS1) = P_OFF
                  IF ( SIG3.GT.SPCSIG(1) ) THEN
                     TRIADS%ftim_sum_cut(IS1) = IS2
                     SUM_ACT(S_IS1) = .TRUE.
                     ISB = LOG( SIG3/SPCSIG(1) ) / FRINTF
                     IS3 = INT(ISB)
                     WIS = ISB - REAL(IS3)
                     IS3 = IS3 + 1
                     QTRI1(J,1) = WIS
                     QTRI1(J,2) = FLOAT(IS3)
                     TRIADS%ftim_wis(J) = WIS
                     TRIADS%ftim_w1m(J) = 1. - WIS
                     TRIADS%ftim_ipm(J) = IS3
                     P_OFF = P_OFF + 3
                  ELSE
                     SUM_ACT(S_IS1) = .FALSE.
                     P_OFF = P_OFF + 1
                  ENDIF
               ENDDO
               TRIADS%ftim_dif_cut(IS1) = 0
               DO IS2 = 1, MSC
                  SIG2 = SPCSIG(IS2)
                  SIG3 = SIG1 + SIG2
                  J = J + 1
                  D_IS1 = D_IS1 + 1
                  SIG3_ALL(J) = SIG3
                  DIF_IS1(D_IS1) = IS1
                  DIF_IS2(D_IS1) = IS2
                  DIF_J(D_IS1)   = J
                  DIF_OFF(D_IS1) = P_OFF
                  IF ( SIG3.LT.SPCSIG(MSC) ) THEN
                     TRIADS%ftim_dif_cut(IS1) = IS2
                     DIF_ACT(D_IS1) = .TRUE.
                     ISB = LOG( SIG3/SPCSIG(1) ) / FRINTF
                     IS3 = INT(ISB)
                     WIS = ISB - REAL(IS3)
                     IS3 = IS3 + 1
                     QTRI1(J,1) = WIS
                     QTRI1(J,2) = FLOAT(IS3)
                     TRIADS%ftim_wis(J) = WIS
                     TRIADS%ftim_w1m(J) = 1. - WIS
                     TRIADS%ftim_ipm(J) = IS3
                     P_OFF = P_OFF + 3
                  ELSE
                     DIF_ACT(D_IS1) = .FALSE.
                     P_OFF = P_OFF + 1
                  ENDIF
               ENDDO
            ENDDO

            PACK_DIM = P_OFF - 1
            TRIADS%ftim_packed_dim = PACK_DIM
            IF (.NOT.ALLOCATED(TRIADS%ftim_packed)) THEN
               ALLOCATE(TRIADS%ftim_packed(PACK_DIM, MCGRD))
            ELSE IF (SIZE(TRIADS%ftim_packed, 1).NE.PACK_DIM .OR. &
               SIZE(TRIADS%ftim_packed, 2).NE.MCGRD) THEN
               DEALLOCATE(TRIADS%ftim_packed)
               ALLOCATE(TRIADS%ftim_packed(PACK_DIM, MCGRD))
            END IF

            ITRF = INT(PTRIAD(10))
            B_C  = 1. / 15.
            B2_C = 2. * B_C
            B3_C = B_C + 1. / 3.
            INV_G = 1. / GRAV
            M2_INV_G = -2. / GRAV

            !$OMP PARALLEL DEFAULT(SHARED) &
               !$OMP PRIVATE(IP, PREV_IP, PREV_DEP, DEPLOC, CACHE_HIT, K, CG, L, JJ, &
               !$OMP S_IS1, S_IS2, D_IS1, D_IS2, SIG1, K1, CG1, SIG2, K2, SIG3, K3, &
               !$OMP K3_ALL, SC1, SC2, SC3, DC1, DC2, DC3, DK, DF, R, S, RINT, KM, KB, FT, &
               !$OMP DEP_2, DEP_3, KLM, WLM2, FAC1, FAC2, PROD, RR, SS, CC1, CC2, CC3, Q1, P_OFF) &
               !$OMP IF(MCGRD.GE.16 .AND. .NOT.LTRACE)
            ALLOCATE(K3_ALL(NFREQ_TRI), SC1(N_SUM), SC2(N_SUM), SC3(N_SUM), &
               DC1(N_DIF), DC2(N_DIF), DC3(N_DIF))
            PREV_IP = 0
            PREV_DEP = -1.
            !$OMP DO SCHEDULE(STATIC)
            DO IP = MERGE(1, 2, OPTG.EQ.5), MCGRD

               DEPLOC = DEP(IP)

               IF ( DEPLOC.LE.DEPMIN ) THEN
                  TRIADS%ftim_packed(:, IP) = 0.
                  CYCLE
               END IF

               IF ( PREV_IP.GT.0 .AND. DEPLOC.EQ.PREV_DEP ) THEN
                  TRIADS%ftim_packed(:, IP) = TRIADS%ftim_packed(:, PREV_IP)
                  CYCLE
               ENDIF

!              --- compute wave number and group velocity (reuse SWAPRE cache when available)

!              (two tests: Fortran may read prop_dep even when the first is false)
               CACHE_HIT = .FALSE.
               IF ( USE_PROP_CACHE ) CACHE_HIT = prop_dep(IP).EQ.DEPLOC
               IF ( CACHE_HIT ) THEN
                  K(1:MSC)  = prop_kwave(1:MSC, IP)
                  CG(1:MSC) = prop_cgo(1:MSC, IP)
               ELSE
                  CALL KSCIP1 (MSC, SPCSIG, DEPLOC, K, CG)
               END IF

!              --- compute all third-component wave numbers in one batched call
               CALL KSCIP1 (NFREQ_TRI, SIG3_ALL, DEPLOC, K3_ALL)

               DEP_2 = DEPLOC * DEPLOC
               DEP_3 = DEP_2 * DEPLOC

               IF ( ITRF.EQ.2 .AND. .NOT.LTRACE ) THEN
                  !$OMP SIMD PRIVATE(S_IS1, S_IS2, JJ, SIG1, SIG2, SIG3, K1, K2, K3, CG1, &
                     !$OMP DK, DF, PROD, RR, SS, CC1, CC2, CC3, KM, KB, FT, Q1)
                  DO L = 1, N_SUM
                     S_IS1 = SUM_IS1(L)
                     S_IS2 = SUM_IS2(L)
                     JJ    = SUM_J(L)
                     SIG1  = SPCSIG(S_IS1); SIG2 = SPCSIG(S_IS2); SIG3 = SIG1 - SIG2
                     K1    = K(S_IS1);      K2   = K(S_IS2);      K3   = K3_ALL(JJ)
                     CG1   = CG(S_IS1)
                     DK    = K3 + K2 - K1
                     DF    = DF_S(S_IS2)
                     PROD  = SIGN(MAX(1.E-20, ABS(K2*K3)), K2*K3)
                     RR    = (0.5 + (SIG2*SIG3)/(GRAV*DEPLOC*PROD)) * (K2 + K3)**2
                     SS    = M2_INV_G * (GRAV*DEPLOC*K1 + B2_C*GRAV*DEP_3*K1*K1*K1 - B3_C*DEP_2*K1*SIG1*SIG1)
                     CC1   = RR / SS
                     PROD  = SIGN(MAX(1.E-20, ABS(-K1*K3)), -K1*K3)
                     RR    = (0.5 + (-SIG1*SIG3)/(GRAV*DEPLOC*PROD)) * (K1 - K3)**2
                     SS    = M2_INV_G * (GRAV*DEPLOC*K2 + B2_C*GRAV*DEP_3*K2*K2*K2 - B3_C*DEP_2*K2*SIG2*SIG2)
                     CC2   = RR / SS
                     PROD  = SIGN(MAX(1.E-20, ABS(-K1*K2)), -K1*K2)
                     RR    = (0.5 + (-SIG1*SIG2)/(GRAV*DEPLOC*PROD)) * (K1 - K2)**2
                     SS    = M2_INV_G * (GRAV*DEPLOC*K3 + B2_C*GRAV*DEP_3*K3*K3*K3 - B3_C*DEP_2*K3*SIG3*SIG3)
                     CC3   = RR / SS
                     IF ( ITRIAD.EQ.2 ) THEN
                        KM = MIN(K1, K2, K3)
                        KB = PTRIAD(6)*KM + PTRIAD(7)
                        FT = KB * DF / (DK*DK + KB*KB)
                     ELSE
                        FT = DF / MAX(ABS(DK), 0.1*K1)
                     END IF
                     Q1     = PTRIAD(1) * FT * CG1 * CC1
                     SC1(L) = Q1 * CC1
                     SC2(L) = Q1 * CC2
                     SC3(L) = Q1 * CC3
                  END DO

                  !$OMP SIMD PRIVATE(D_IS1, D_IS2, JJ, SIG1, SIG2, SIG3, K1, K2, K3, CG1, &
                     !$OMP DK, DF, PROD, RR, SS, CC1, CC2, CC3, KM, KB, FT, Q1)
                  DO L = 1, N_DIF
                     D_IS1 = DIF_IS1(L)
                     D_IS2 = DIF_IS2(L)
                     JJ    = DIF_J(L)
                     SIG1  = SPCSIG(D_IS1); SIG2 = SPCSIG(D_IS2); SIG3 = SIG1 + SIG2
                     K1    = K(D_IS1);      K2   = K(D_IS2);      K3   = K3_ALL(JJ)
                     CG1   = CG(D_IS1)
                     DK    = K1 + K2 - K3
                     DF    = DF_S(D_IS2)
                     PROD  = SIGN(MAX(1.E-20, ABS(K2*K1)), K2*K1)
                     RR    = (0.5 + (SIG2*SIG1)/(GRAV*DEPLOC*PROD)) * (K2 + K1)**2
                     SS    = M2_INV_G * (GRAV*DEPLOC*K3 + B2_C*GRAV*DEP_3*K3*K3*K3 - B3_C*DEP_2*K3*SIG3*SIG3)
                     CC1   = RR / SS
                     PROD  = SIGN(MAX(1.E-20, ABS(-K3*K1)), -K3*K1)
                     RR    = (0.5 + (-SIG3*SIG1)/(GRAV*DEPLOC*PROD)) * (K3 - K1)**2
                     SS    = M2_INV_G * (GRAV*DEPLOC*K2 + B2_C*GRAV*DEP_3*K2*K2*K2 - B3_C*DEP_2*K2*SIG2*SIG2)
                     CC2   = RR / SS
                     PROD  = SIGN(MAX(1.E-20, ABS(-K3*K2)), -K3*K2)
                     RR    = (0.5 + (-SIG3*SIG2)/(GRAV*DEPLOC*PROD)) * (K3 - K2)**2
                     SS    = M2_INV_G * (GRAV*DEPLOC*K1 + B2_C*GRAV*DEP_3*K1*K1*K1 - B3_C*DEP_2*K1*SIG1*SIG1)
                     CC3   = RR / SS
                     IF ( ITRIAD.EQ.2 ) THEN
                        KM = MIN(K1, K2, K3)
                        KB = PTRIAD(6)*KM + PTRIAD(7)
                        FT = KB * DF / (DK*DK + KB*KB)
                     ELSE
                        FT = DF / MAX(ABS(DK), 0.1*K1)
                     END IF
                     Q1     = -2. * PTRIAD(1) * FT * CG1 * CC3
                     DC1(L) = Q1 * CC1
                     DC2(L) = Q1 * CC2
                     DC3(L) = Q1 * CC3
                  END DO
               ELSE IF ( (ITRF.EQ.3 .OR. ITRF.EQ.4) .AND. .NOT.LTRACE ) THEN
                  !$OMP SIMD PRIVATE(S_IS1, S_IS2, JJ, SIG1, SIG2, SIG3, K1, K2, K3, CG1, &
                     !$OMP DK, DF, KLM, WLM2, FAC1, FAC2, PROD, RR, SS, CC1, CC2, CC3, KM, KB, FT, Q1)
                  DO L = 1, N_SUM
                     S_IS1 = SUM_IS1(L)
                     S_IS2 = SUM_IS2(L)
                     JJ    = SUM_J(L)
                     SIG1  = SPCSIG(S_IS1); SIG2 = SPCSIG(S_IS2); SIG3 = SIG1 - SIG2
                     K1    = K(S_IS1);      K2   = K(S_IS2);      K3   = K3_ALL(JJ)
                     CG1   = CG(S_IS1)
                     DK    = K3 + K2 - K1
                     DF    = DF_S(S_IS2)
!                    Call 1: (SIG1, SIG2, SIG3, K1, K2, K3)
                     KLM  = K2 + K3
                     WLM2 = GRAV * KLM * TANH(KLM * DEPLOC)
                     IF (ITRF.EQ.3) THEN
                        FAC2 = 1.
                     ELSE
                        FAC1 = ABS(KLM) * DEPLOC * (ABS(KLM) / ABS(K1))
                        FAC2 = EXP(-(FAC1 / 5.5)**0.4)
                     END IF
                     PROD = SIGN(MAX(1.E-20, ABS(SIG2*SIG3)), SIG2*SIG3)
                     RR   = -0.5 * FAC2 * GRAV / PROD * (WLM2*K2*K3 + SIG1*KLM*(K2*SIG3 + K3*SIG2)) &
                        - 0.5 * FAC2 * WLM2 * INV_G * (SIG2*SIG3 - SIG1*SIG1)
                     SS   = (SIG1*SIG1 - WLM2) / (K1 - KLM)
                     CC1  = RR / SS
!                    Call 2: (SIG2, SIG1, -SIG3, K2, K1, -K3)
                     IF (SUM_ACT(L)) THEN
                        KLM  = K1 - K3
                        WLM2 = GRAV * KLM * TANH(KLM * DEPLOC)
                        IF (ITRF.EQ.3) THEN
                           FAC2 = 1.
                        ELSE
                           FAC1 = ABS(KLM) * DEPLOC * (ABS(KLM) / ABS(K2))
                           FAC2 = EXP(-(FAC1 / 5.5)**0.4)
                        END IF
                        PROD = SIGN(MAX(1.E-20, ABS(-SIG1*SIG3)), -SIG1*SIG3)
                        RR   = -0.5 * FAC2 * GRAV / PROD * (-WLM2*K1*K3 + SIG2*KLM*(-K1*SIG3 - K3*SIG1)) &
                           - 0.5 * FAC2 * WLM2 * INV_G * (-SIG1*SIG3 - SIG2*SIG2)
                        SS   = (SIG2*SIG2 - WLM2) / (K2 - KLM)
                        CC2  = RR / SS
                     ELSE
                        CC2  = 0.
                     END IF
!                    Call 3: (SIG3, SIG1, -SIG2, K3, K1, -K2)
                     KLM  = K1 - K2
                     WLM2 = GRAV * KLM * TANH(KLM * DEPLOC)
                     IF (ITRF.EQ.3) THEN
                        FAC2 = 1.
                     ELSE
                        FAC1 = ABS(KLM) * DEPLOC * (ABS(KLM) / ABS(K3))
                        FAC2 = EXP(-(FAC1 / 5.5)**0.4)
                     END IF
                     PROD = SIGN(MAX(1.E-20, ABS(-SIG1*SIG2)), -SIG1*SIG2)
                     RR   = -0.5 * FAC2 * GRAV / PROD * (-WLM2*K1*K2 + SIG3*KLM*(-K1*SIG2 - K2*SIG1)) &
                        - 0.5 * FAC2 * WLM2 * INV_G * (-SIG1*SIG2 - SIG3*SIG3)
                     SS   = (SIG3*SIG3 - WLM2) / (K3 - KLM)
                     CC3  = RR / SS
                     IF ( ITRIAD.EQ.2 ) THEN
                        KM = MIN(K1, K2, K3)
                        KB = PTRIAD(6)*KM + PTRIAD(7)
                        FT = KB * DF / (DK*DK + KB*KB)
                     ELSE
                        FT = DF / MAX(ABS(DK), 0.1*K1)
                     END IF
                     Q1     = PTRIAD(1) * FT * CG1 * CC1
                     SC1(L) = Q1 * CC1
                     SC2(L) = Q1 * CC2
                     SC3(L) = Q1 * CC3
                  END DO

                  !$OMP SIMD PRIVATE(D_IS1, D_IS2, JJ, SIG1, SIG2, SIG3, K1, K2, K3, CG1, &
                     !$OMP DK, DF, KLM, WLM2, FAC1, FAC2, PROD, RR, SS, CC1, CC2, CC3, KM, KB, FT, Q1)
                  DO L = 1, N_DIF
                     D_IS1 = DIF_IS1(L)
                     D_IS2 = DIF_IS2(L)
                     JJ    = DIF_J(L)
                     SIG1  = SPCSIG(D_IS1); SIG2 = SPCSIG(D_IS2); SIG3 = SIG1 + SIG2
                     K1    = K(D_IS1);      K2   = K(D_IS2);      K3   = K3_ALL(JJ)
                     CG1   = CG(D_IS1)
                     DK    = K1 + K2 - K3
                     DF    = DF_S(D_IS2)
!                    Call 1: (SIG3, SIG2, SIG1, K3, K2, K1)
                     KLM  = K2 + K1
                     WLM2 = GRAV * KLM * TANH(KLM * DEPLOC)
                     IF (ITRF.EQ.3) THEN
                        FAC2 = 1.
                     ELSE
                        FAC1 = ABS(KLM) * DEPLOC * (ABS(KLM) / ABS(K3))
                        FAC2 = EXP(-(FAC1 / 5.5)**0.4)
                     END IF
                     PROD = SIGN(MAX(1.E-20, ABS(SIG2*SIG1)), SIG2*SIG1)
                     RR   = -0.5 * FAC2 * GRAV / PROD * (WLM2*K2*K1 + SIG3*KLM*(K2*SIG1 + K1*SIG2)) &
                        - 0.5 * FAC2 * WLM2 * INV_G * (SIG2*SIG1 - SIG3*SIG3)
                     SS   = (SIG3*SIG3 - WLM2) / (K3 - KLM)
                     CC1  = RR / SS
!                    Call 2: (SIG2, SIG3, -SIG1, K2, K3, -K1)
                     IF (DIF_ACT(L)) THEN
                        KLM  = K3 - K1
                        WLM2 = GRAV * KLM * TANH(KLM * DEPLOC)
                        IF (ITRF.EQ.3) THEN
                           FAC2 = 1.
                        ELSE
                           FAC1 = ABS(KLM) * DEPLOC * (ABS(KLM) / ABS(K2))
                           FAC2 = EXP(-(FAC1 / 5.5)**0.4)
                        END IF
                        PROD = SIGN(MAX(1.E-20, ABS(-SIG3*SIG1)), -SIG3*SIG1)
                        RR   = -0.5 * FAC2 * GRAV / PROD * (-WLM2*K3*K1 + SIG2*KLM*(-K3*SIG1 - K1*SIG3)) &
                           - 0.5 * FAC2 * WLM2 * INV_G * (-SIG3*SIG1 - SIG2*SIG2)
                        SS   = (SIG2*SIG2 - WLM2) / (K2 - KLM)
                        CC2  = RR / SS
                     ELSE
                        CC2  = 0.
                     END IF
!                    Call 3: (SIG1, SIG3, -SIG2, K1, K3, -K2)
                     KLM  = K3 - K2
                     WLM2 = GRAV * KLM * TANH(KLM * DEPLOC)
                     IF (ITRF.EQ.3) THEN
                        FAC2 = 1.
                     ELSE
                        FAC1 = ABS(KLM) * DEPLOC * (ABS(KLM) / ABS(K1))
                        FAC2 = EXP(-(FAC1 / 5.5)**0.4)
                     END IF
                     PROD = SIGN(MAX(1.E-20, ABS(-SIG3*SIG2)), -SIG3*SIG2)
                     RR   = -0.5 * FAC2 * GRAV / PROD * (-WLM2*K3*K2 + SIG1*KLM*(-K3*SIG2 - K2*SIG3)) &
                        - 0.5 * FAC2 * WLM2 * INV_G * (-SIG3*SIG2 - SIG1*SIG1)
                     SS   = (SIG1*SIG1 - WLM2) / (K1 - KLM)
                     CC3  = RR / SS
                     IF ( ITRIAD.EQ.2 ) THEN
                        KM = MIN(K1, K2, K3)
                        KB = PTRIAD(6)*KM + PTRIAD(7)
                        FT = KB * DF / (DK*DK + KB*KB)
                     ELSE
                        FT = DF / MAX(ABS(DK), 0.1*K1)
                     END IF
                     Q1     = -2. * PTRIAD(1) * FT * CG1 * CC3
                     DC1(L) = Q1 * CC1
                     DC2(L) = Q1 * CC2
                     DC3(L) = Q1 * CC3
                  END DO
               ELSE
                  DO L = 1, N_SUM
                     S_IS1 = SUM_IS1(L)
                     S_IS2 = SUM_IS2(L)
                     JJ    = SUM_J(L)
                     SIG1  = SPCSIG(S_IS1); SIG2 = SPCSIG(S_IS2); SIG3 = SIG1 - SIG2
                     K1    = K(S_IS1);      K2   = K(S_IS2);      K3   = K3_ALL(JJ)
                     CG1   = CG(S_IS1)
                     DK    = K3 + K2 - K1
                     DF    = DF_S(S_IS2)
                     CALL TCOEF(SIG1,SIG2, SIG3,K1,K2, K3,DEPLOC,R,S)
                     CC1 = R / S
                     IF (SUM_ACT(L)) THEN
                        CALL TCOEF(SIG2,SIG1,-SIG3,K2,K1,-K3,DEPLOC,R,S)
                        CC2 = R / S
                     ELSE
                        CC2 = 0.
                     END IF
                     CALL TCOEF(SIG3,SIG1,-SIG2,K3,K1,-K2,DEPLOC,R,S)
                     CC3 = R / S
                     IF ( ITRIAD.EQ.2 ) THEN
                        KM = MIN(K1, K2, K3)
                        KB = PTRIAD(6)*KM + PTRIAD(7)
                        FT = KB * DF / (DK*DK + KB*KB)
                     ELSE
                        FT = DF / MAX(ABS(DK), 0.1*K1)
                     END IF
                     Q1     = PTRIAD(1) * FT * CG1 * CC1
                     SC1(L) = Q1 * CC1
                     SC2(L) = Q1 * CC2
                     SC3(L) = Q1 * CC3
                  END DO
                  DO L = 1, N_DIF
                     D_IS1 = DIF_IS1(L)
                     D_IS2 = DIF_IS2(L)
                     JJ    = DIF_J(L)
                     SIG1  = SPCSIG(D_IS1); SIG2 = SPCSIG(D_IS2); SIG3 = SIG1 + SIG2
                     K1    = K(D_IS1);      K2   = K(D_IS2);      K3   = K3_ALL(JJ)
                     CG1   = CG(D_IS1)
                     DK    = K1 + K2 - K3
                     DF    = DF_S(D_IS2)
                     CALL TCOEF(SIG3,SIG2, SIG1,K3,K2, K1,DEPLOC,R,S)
                     CC1 = R / S
                     IF (DIF_ACT(L)) THEN
                        CALL TCOEF(SIG2,SIG3,-SIG1,K2,K3,-K1,DEPLOC,R,S)
                        CC2 = R / S
                     ELSE
                        CC2 = 0.
                     END IF
                     CALL TCOEF(SIG1,SIG3,-SIG2,K1,K3,-K2,DEPLOC,R,S)
                     CC3 = R / S
                     IF ( ITRIAD.EQ.2 ) THEN
                        KM = MIN(K1, K2, K3)
                        KB = PTRIAD(6)*KM + PTRIAD(7)
                        FT = KB * DF / (DK*DK + KB*KB)
                     ELSE
                        FT = DF / MAX(ABS(DK), 0.1*K1)
                     END IF
                     Q1     = -2. * PTRIAD(1) * FT * CG1 * CC3
                     DC1(L) = Q1 * CC1
                     DC2(L) = Q1 * CC2
                     DC3(L) = Q1 * CC3
                  END DO
               END IF

               DO L = 1, N_SUM
                  P_OFF = SUM_OFF(L)
                  IF (SUM_ACT(L)) THEN
                     TRIADS%ftim_packed(P_OFF,     IP) = SC1(L)
                     TRIADS%ftim_packed(P_OFF + 1, IP) = SC2(L)
                     TRIADS%ftim_packed(P_OFF + 2, IP) = SC3(L)
                  ELSE
                     TRIADS%ftim_packed(P_OFF,     IP) = SC3(L)
                  END IF
               END DO
               DO L = 1, N_DIF
                  P_OFF = DIF_OFF(L)
                  IF (DIF_ACT(L)) THEN
                     TRIADS%ftim_packed(P_OFF,     IP) = DC1(L)
                     TRIADS%ftim_packed(P_OFF + 1, IP) = DC2(L)
                     TRIADS%ftim_packed(P_OFF + 2, IP) = DC3(L)
                  ELSE
                     TRIADS%ftim_packed(P_OFF,     IP) = DC1(L)
                  END IF
               END DO

               PREV_IP = IP
               PREV_DEP = DEPLOC

            ENDDO
            !$OMP END DO
            DEALLOCATE(K3_ALL, SC1, SC2, SC3, DC1, DC2, DC3)
            !$OMP END PARALLEL
            DEALLOCATE(SIG3_ALL, DF_S, SUM_IS1, SUM_IS2, SUM_J, SUM_OFF, SUM_ACT, &
               DIF_IS1, DIF_IS2, DIF_J, DIF_OFF, DIF_ACT)
         END BLOCK

      ELSE IF ( ITRIAD.EQ.5 ) THEN

         P = PTRIAD(2)

         QTRI1 = 0.

!        The difference frequency and its interpolation weights depend
!        only on the spectral grid. Index zero marks an omitted pair.
         J = 0
         DO IS1 = 1, MSC
            ISLOW = 1
            IF (TCOLL) ISLOW = IS1+1
            DO IS2 = ISLOW, MSC
               J = J+1
               SIG3 = ABS(SPCSIG(IS2)-SPCSIG(IS1))
               IF (SIG3.LE.SPCSIG(1)) CYCLE
               ISB = LOG(SIG3/SPCSIG(1)) / FRINTF
               IS3 = INT(ISB)
               QTRI1(J,1) = ISB-REAL(IS3)
               QTRI1(J,2) = REAL(IS3+1)
            ENDDO
         ENDDO

         !$OMP PARALLEL DEFAULT(SHARED) &
            !$OMP PRIVATE(IP, PREV_IP, PREV_DEP, DEPLOC, CACHE_HIT, K, CG, IS, KPOWER, &
            !$OMP J, IS1, IS2, ISLOW, K1, CG1, K2, CG2, IS3, WIS, K3, &
            !$OMP KM, A, FT) &
            !$OMP IF(MCGRD.GE.32 .AND. .NOT.LTRACE)
         PREV_IP = 0
         PREV_DEP = -1.
         !$OMP DO SCHEDULE(STATIC)
         DO IP = MERGE(1, 2, OPTG.EQ.5), MCGRD

            DEPLOC = DEP(IP)

!           --- compute wave number and group velocity

            IF ( DEPLOC.LE.DEPMIN ) THEN
!              A dry point gets no triad coupling. Upstream goes on with
!              K = -1, and (-1)**P is NaN: when wave set-up makes the point
!              wet later in the iteration, the NaN reaches the action density,
!              the set-up and the water depth.
               QTRI2(:,IP,:) = 0.
               CYCLE
            ENDIF

            IF ( PREV_IP.GT.0 .AND. DEPLOC.EQ.PREV_DEP ) THEN
               QTRI2(:,IP,1:2) = QTRI2(:,PREV_IP,1:2)
               CYCLE
            ENDIF

!           (two tests: Fortran may read prop_dep even when the first is false)
            CACHE_HIT = .FALSE.
            IF ( USE_PROP_CACHE ) CACHE_HIT = prop_dep(IP).EQ.DEPLOC
            IF ( CACHE_HIT ) THEN
               K(1:MSC)  = prop_kwave(1:MSC, IP)
               CG(1:MSC) = prop_cgo(1:MSC, IP)
            ELSE
               CALL KSCIP1 (MSC, SPCSIG, DEPLOC, K, CG)
            END IF

!           Each wave number occurs in many pairs at this depth.
!           Use the same scalar power as the pair loop. The vector math
!           library can round the last bit differently.
            !GCC$ novector
            DO IS = 1, MSC
               KPOWER(IS) = K(IS)**P
            ENDDO

            J = 0

            DO IS1 = 1, MSC

!              --- get first wave component

               K1   = K     (IS1)
               CG1  = CG    (IS1)

               IF (TCOLL) THEN
                  ISLOW = IS1+1
               ELSE
                  ISLOW = 1
               ENDIF

               DO IS2 = ISLOW, MSC

!                 --- get second wave component

                  K2   = K     (IS2)
                  CG2  = CG    (IS2)

                  J = J + 1
                  IS3 = INT(QTRI1(J,2))
                  IF (IS3.GT.0) THEN
                     WIS = QTRI1(J,1)

!                    --- compute the wave number of third component

                     K3 = (1.-WIS) * K(IS3) + WIS * K(IS3+1)

!                    --- compute the mean of the three wave numbers

                     KM = ( K1 + K2 + K3 ) / 3.

!                    --- the interactions will be scaled with depth
!                        note: use truncation of a continued fraction
!                              to approximate tanh efficiently

                     A = KM*DEPLOC
                     IF ( A.GT.6 ) THEN
                        FT = 1./A
                     ELSE
                        A  = A*A
                        FT = 1./(1.+A/(3.+A/(5.+A/(7.+A/(9.+A/11.)))))
                     ENDIF

!                    --- compute and store the DCTA scaling factors

                     QTRI2(J,IP,1) = (FT*FT)**2 * CG1 * KPOWER(IS1)
                     QTRI2(J,IP,2) = (FT*FT)**2 * CG2 * KPOWER(IS2)

                  ENDIF

               ENDDO
            ENDDO

            PREV_IP = IP
            PREV_DEP = DEPLOC

         ENDDO
         !$OMP END DO
         !$OMP END PARALLEL

      ENDIF

   END ASSOCIATE
   RETURN
end subroutine FAC3WW

!****************************************************************

SUBROUTINE SWLTA (AC2, DEP2, CGO, SPCSIG, IMATRA, IMATDA, REDC0, REDC1, WINDOW, SMEBRK, PLTRI, &
      URSELL, BIPHAS, TRIADS, IGP, TESTFL, IPTST)

!****************************************************************

   USE swan_service_interfaces, ONLY: STRACE
   USE swan_budget_points, ONLY: BUDGET_AT
   USE swan_diagnostics_level
   USE swan_io_units
   USE swan_stencil, ONLY: MICMAX
   USE swan_physics_selection
   USE swan_physical_settings
   USE swan_computational_grid
   USE swan_spectral_grid
   USE swan_math_constants
   USE swan_test_output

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
!     40.56: Marcel Zijlema
!     40.85: Marcel Zijlema
!     41.44: James Salmon, Pieter Smit
!     42.01: Marcel Zijlema
!     42.11: Ad Reniers
!
!  1. Updates
!
!     40.56, Feb. 06: New subroutine
!     40.85, Aug. 08: store triads for output purposes
!     41.44, Oct. 13: include consistent collinear approximation (CCA)
!     42.01, Nov. 22: directional integration for CCA made tunable
!     42.11, May  24: add interaction at third harmonic
!
!  2. Purpose
!
!     In this subroutine the triad-wave interactions are calculated
!     with the Lumped Triad Approximation of Eldeberky (1996). His
!     expression is based on a parametrization of the biphase (as
!     function of the Ursell number), is directionally uncoupled and
!     takes into account for the self-self interactions only.
!
!     For a full description of the equations reference is made
!     to PhD thesis of Eldeberky (1996). Here only the main expressions
!     are given.
!
!  3. Method
!
!     The source term as function of frequency p is:
!
!                          +      -
!     S(p) = alpha Cg,p [ S(p) + S(p) ]
!
!     in which
!
!      +
!     S(p) = Cp (R(p/2,p/2))**2 sin (-beta) ( E(p/2)**2 -2 E(p) E(p/2) )
!
!     and
!
!      -          +
!     S(p) = - 2 S(2p)
!
!     with alpha a tunable coefficient, beta a parametrized biphase and
!     R(p/2,p/2) is the interaction coefficient
!
!     The biphase is computed in routine SINTGRL
!
!     The interaction coefficient is computed in routine TCOEF
!
!     Note that a slightly adapted formulation of the LTA is used in
!     in the SWAN model:
!
!     - Only positive contributions to higher harmonics are considered
!       here (no energy is transferred to lower harmonics).
!
!     - The mean frequency in the expression of the Ursell number
!       is calculated according to the first order moment over the
!       zeroth order moment (personal communication, Y.Eldeberky, 1997).
!
!     - The interactions are calculated up to 2.5 times the mean
!       frequency only.
!
!     - The consistent collinear approximation (CCA) of Salmon et al (2016)
!       is applied. The directional integration as given by their Eq. 13
!       is determined by a tunable parameter.
!
!     - Since the spectral grid is logarithmically distributed in frequency
!       space, the interactions between central bin and interacting bin
!       are interpolated such that the distance between these bins is
!       factor 2 (nearly).
!
!     - The interactions are calculated in terms of energy density
!       instead of action density. So the action density spectrum
!       is firstly converted to the energy density grid, then the
!       interactions are calculated and then the spectrum is converted
!       to the action density spectrum back.
!
!     - To ensure numerical stability the Patankar rule is used.
!
!  4. Argument variables
!
!     AC2         action density
!     BIPHAS      parameterized biphase of the spectrum                   41.97
!     CGO         group velocity
!     DEP2        water depth
!     IGP         grid address of the point being computed
!                 (KCGRD(1) in upstream)
!     IMATDA      main diagonal of the linear system
!     IMATRA      right-hand side of system of equations
!     PLTRI       triad contribution in TEST points
!     REDC0       explicit part of energy redistribution for output purposes
!     REDC1       implicit part of energy redistribution for output purposes
!     SMEBRK      average (angular) frequency
!     SPCSIG      relative frequencies in computational domain in sigma-space
!     TRIADS      triad state computed by FAC3WW: the interpolation
!                 counters and weight factors of the lower and higher
!                 harmonics and of 3/2 times the frequency (in upstream
!                 module variables of M_SNL3)
!     URSELL      Ursell number
!     WINDOW      spectral window of the grid point: the minimum and
!                 maximum counter in directional space (IDCMIN, IDCMAX),
!                 the minimum and maximum direction that is propagated
!                 within a sweep (IDDLOW, IDDTOP) and the maximum
!                 frequency counter in a sweep (ISSTOP)

!     TESTFL : whether the grid point is a test point
!     IPTST  : sequence number of that test point
   LOGICAL, INTENT(IN) :: TESTFL
   INTEGER, INTENT(IN) :: IPTST
   TYPE(spectral_window_t) :: WINDOW
   INTEGER, INTENT(IN) :: IGP
   TYPE(triad_state_t), INTENT(IN) :: TRIADS
   REAL :: SMEBRK
   REAL :: AC2(MDC,MSC,MCGRD)

   REAL :: DEP2(MCGRD)
   REAL :: IMATDA(MDC,MSC), IMATRA(MDC,MSC)
   REAL :: SPCSIG(MSC)
   REAL :: CGO(MSC,MICMAX)
   REAL :: PLTRI(MDC,MSC,NPTST)
   REAL :: URSELL(MCGRD)
   REAL :: BIPHAS(MCGRD)
   REAL :: REDC0 (MDC,MSC,MREDS)
   REAL :: REDC1 (MDC,MSC,MREDS)

!  6. Local variables
!
!     BIPH  :     local biphase
!     CG    :     local group velocity
!     DEP   :     water depth
!     E     :     energy density as function of frequency
!     E0    :     energy density of bound super harmonic (=p)             42.11
!     ED    :     integral energy density over directions                 41.44
!     ED0   :     integral energy density over directions of harmonic p   42.11 41.44
!     EDM   :     integral energy density over directions of second       42.11 41.44
!                 primary harmonic (m)                                    42.11
!     EDPM  :     integral energy density over directions of first        42.11
!                 primary harmonic (p-m)                                  42.11
!     EEx   :     quadratic products of energy density                    42.11
!     EM    :     energy density of second primary harmonic (m)           42.11
!     EPM   :     energy density of first primary harmonic (p-m)          42.11
!     FT    :     multiplication factor for triad contribution
!     ID    :     counter
!     ID1   :     first directional index
!     ID2   :     last directional index
!     IDD   :     another counter
!     IDDUM :     loop counter in direction space
!     IDW   :     directional range / 2
!     IENT  :     number of entries
!     II    :     loop counter
!     IS    :     loop counter in frequency space
!     ISMAX :     maximum of the counter in frequency space for
!                 which the triad interactions are calculated (cut-off)
!     PWDTH :     integral range in rad. / 2
!     SA    :     contribution of triad self interaction
!     SA3   :     contribution of triad sum interaction                   42.11
!     SIGPI :     frequency times 2pi
!     SINBPH:     sine of biphase
!     STRI  :     total triad contribution

   INTEGER, SAVE :: IENT = 0
   INTEGER ID, ID1, ID2, IDD, IDDUM, IDW, II, IS, ISMAX, BAND, FIRST, LAST, FIRST_FULL
   REAL    BIPH, CG, DEP, E0, ED0, EDM, EDPM, EE1, EE2, EE3, EM, EPM, &
      FT, PWDTH, SIGPI, SINBPH, STRI

!  9. Subroutines calling
!
!     SOURCE
!
! 12. Structure
!
!     Determine resonance condition and the maximum discrete freq.
!     for which the interactions are calculated.
!
!     If Ursell number larger than prescribed value compute interactions
!        determine biphase
!        Do for each direction
!           Convert action density to energy density
!           Do for all frequencies
!             Calculate interaction coefficient and interaction factor
!             Compute interactions and store results in matrix
!
! 13. Source text

   ASSOCIATE(ISM => TRIADS%lower_index, &
      ISM1 => TRIADS%lower_index_next, &
      ISP => TRIADS%upper_index, &
      ISP1 => TRIADS%upper_index_next, &
      WISM => TRIADS%lower_weight, &
      WISM1 => TRIADS%lower_weight_next, &
      WISP => TRIADS%upper_weight, &
      WISP1 => TRIADS%upper_weight_next, &
      ISH => TRIADS%three_halves_index, &
      ISH1 => TRIADS%three_halves_index_next, &
      WISH => TRIADS%three_halves_weight, &
      WISH1 => TRIADS%three_halves_weight_next)
      IF (LTRACE) CALL STRACE (IENT,'SWLTA')

      IF ( URSELL(IGP).LT.PTRIAD(5) .AND. .NOT.(ITEST.GE.5 .AND. TESTFL) ) RETURN

      DEP  = DEP2  (IGP)
      BIPH = BIPHAS(IGP)

      CG  = 1.

!     --- compute maximum frequency for which interactions are calculated

      ISMAX = 1
      DO IS = 1, MSC
         IF ( SPCSIG(IS) .LT. PTRIAD(2) * SMEBRK ) THEN
            ISMAX = IS
         ENDIF
      ENDDO
      ISMAX = MIN ( ISMAX, MIN( MSC+ISP1(2),MSC+ISP1(3) ) )
      IF (ITRIAD.EQ.1 .AND. .NOT.PTRIAD(2).NE.-1.) ISMAX = MSC

!     --- compute 3 wave-wave interactions

      IF ( .NOT.URSELL(IGP).LT.PTRIAD(5) ) THEN
         IF (.NOT.TESTFL .AND. MDC.LE.64 .AND. MSC + MAX(ISP1(2), ISP1(3)).LE.64) THEN
!           Fixed-size stack buffers in (IS, ID) layout eliminate per-point
!           heap allocation (and Windows heap lock contention), keep SA/SA3
!           stores unit-stride in frequency, skip SA3 when ITRIAD == 11, and
!           skip REDC0/REDC1 writes when budgets are not requested at IGP.
            BLOCK
               REAL :: E_L(64), ED_L(64), SA_L(64, 64), SA3_L(64, 64)
               REAL :: STR_G, STR_L, DEN_S
               INTEGER :: NS2, NS3, ID_S, NSEG_L, ISEG_L, IDFIRST_L(2), IDLAST_L(2)
               LOGICAL :: DO_BUDGET_L, DO_THIRD

               NS2 = MSC + ISP1(2)
               NS3 = MSC + ISP1(3)
               DO_BUDGET_L = BUDGET_AT(IGP)
               DO_THIRD = (ITRIAD.NE.11)
               SINBPH = SIN(-BIPH)

               IF ( PTRIAD(8).NE.-1. ) THEN
                  PWDTH = PTRIAD(8) * PI/180.
                  IDW = NINT(PWDTH/(2.*DDIR))
               ELSE
                  IDW = -1
               ENDIF

               IF ( IDW.EQ.-1 ) THEN
                  DO IS = 1, MSC
                     ED_L(IS) = SUM(AC2(1:MDC,IS,IGP)) * 2.*PI*SPCSIG(IS) * DDIR
                  END DO
               ENDIF

               FIRST_FULL = MAX(1, 1 - MIN(ISM1(2,1), ISM1(3,1), ISM1(3,2)))
               DO II = WINDOW%IDDLOW, WINDOW%IDDTOP
                  ID = MOD ( II - 1 + MDC , MDC ) + 1
                  !$OMP SIMD
                  DO IS = 1, MSC
                     E_L(IS) = AC2(ID,IS,IGP) * 2. * PI * SPCSIG(IS)
                  END DO
                  IF ( IDW.NE.-1 ) THEN
                     ID1 = II - IDW
                     ID2 = II + IDW
                     IF ( .NOT.FULCIR ) THEN
                        ID1 = MAX(ID1,  1)
                        ID2 = MIN(ID2,MDC)
                     ENDIF
                     ED_L(1:MSC) = 0.
                     DO IDDUM = ID1, ID2
                        IDD = MOD( IDDUM - 1 + MDC , MDC ) + 1
                        !$OMP SIMD
                        DO IS = 1, MSC
                           ED_L(IS) = ED_L(IS) + AC2(IDD,IS,IGP)
                        END DO
                     ENDDO
                     !$OMP SIMD
                     DO IS = 1, MSC
                        ED_L(IS) = ED_L(IS) * 2. * PI * SPCSIG(IS)
                     END DO
                     IF ( IDW.NE.0 ) THEN
                        !$OMP SIMD
                        DO IS = 1, MSC
                           ED_L(IS) = ED_L(IS) * DDIR
                        END DO
                     END IF
                  ENDIF

                  IF (ISMAX.LT.NS2) SA_L(ISMAX+1:NS2, ID) = 0.
                  IF (DO_THIRD .AND. ISMAX.LT.NS3) SA3_L(ISMAX+1:NS3, ID) = 0.

                  IF (.NOT.DO_THIRD) THEN
                     DO BAND = 1, 2
                        IF (BAND.EQ.1) THEN
                           FIRST = 1
                           LAST = MIN(ISMAX, FIRST_FULL-1)
                        ELSE
                           FIRST = FIRST_FULL
                           LAST = ISMAX
                        END IF
                        !$OMP SIMD PRIVATE(E0, ED0, EM, EDM, FT)
                        DO IS = FIRST, LAST
                           E0  = E_L(IS)
                           ED0 = ED_L(IS)
                           IF ( BAND.EQ.2 .OR. IS.GT.-ISM1(2,1) ) THEN
                              EM  = WISM (2,1) * E_L (IS+ISM1(2,1)) + WISM1(2,1) * E_L (IS+ISM (2,1))
                              EDM = WISM (2,1) * ED_L(IS+ISM1(2,1)) + WISM1(2,1) * ED_L(IS+ISM (2,1))
                           ELSE
                              EM  = 0.
                              EDM = 0.
                           END IF
                           FT = TRIADS%scaling(IS,IGP,1) * SINBPH
                           SA_L(IS,ID) = MAX(0., FT * ( EDM * (EM - E0) - ED0 * EM ))
                        END DO
                     END DO
                  ELSE
                     DO BAND = 1, 2
                        IF (BAND.EQ.1) THEN
                           FIRST = 1
                           LAST = MIN(ISMAX, FIRST_FULL-1)
                        ELSE
                           FIRST = FIRST_FULL
                           LAST = ISMAX
                        END IF
                        !$OMP SIMD PRIVATE(E0, ED0, EM, EDM, EPM, EDPM, FT, EE1, EE2, EE3)
                        DO IS = FIRST, LAST
                           E0  = E_L(IS)
                           ED0 = ED_L(IS)
                           IF ( BAND.EQ.2 .OR. IS.GT.-ISM1(2,1) ) THEN
                              EM  = WISM (2,1) * E_L (IS+ISM1(2,1)) + WISM1(2,1) * E_L (IS+ISM (2,1))
                              EDM = WISM (2,1) * ED_L(IS+ISM1(2,1)) + WISM1(2,1) * ED_L(IS+ISM (2,1))
                           ELSE
                              EM  = 0.
                              EDM = 0.
                           END IF
                           FT = TRIADS%scaling(IS,IGP,1) * SINBPH
                           SA_L(IS,ID) = MAX(0., FT * ( EDM * (EM - E0) - ED0 * EM ))
                           IF ( BAND.EQ.2 .OR. IS.GT.-ISM1(3,1) ) THEN
                              EPM  = WISM (3,1) * E_L (IS+ISM1(3,1)) + WISM1(3,1) * E_L (IS+ISM (3,1))
                              EDPM = WISM (3,1) * ED_L(IS+ISM1(3,1)) + WISM1(3,1) * ED_L(IS+ISM (3,1))
                           ELSE
                              EPM  = 0.
                              EDPM = 0.
                           END IF
                           IF ( BAND.EQ.2 .OR. IS.GT.-ISM1(3,2) ) THEN
                              EM  = WISM (3,2) * E_L (IS+ISM1(3,2)) + WISM1(3,2) * E_L (IS+ISM (3,2))
                              EDM = WISM (3,2) * ED_L(IS+ISM1(3,2)) + WISM1(3,2) * ED_L(IS+ISM (3,2))
                           ELSE
                              EM  = 0.
                              EDM = 0.
                           END IF
                           EE1 = 0.5 * ( EM*EDPM + EDM*EPM )
                           EE2 = 0.5 * ( E0*EDPM + ED0*EPM )
                           EE3 = 0.5 * ( EM*ED0  + EDM*E0  )
                           FT = TRIADS%scaling(IS,IGP,2) * SINBPH
                           SA3_L(IS,ID) = MAX(0., FT * ( EE1 - EE2 - EE3 ))
                        END DO
                     END DO
                  END IF
               END DO

               DO IS = 1, WINDOW%ISSTOP
                  SIGPI = SPCSIG(IS) * 2. * PI
                  IF (DO_THIRD) CG = CGO(IS,1)
                  IF (WINDOW%same_range) THEN
                     NSEG_L = WINDOW%nseg
                     IDFIRST_L = WINDOW%seg_first
                     IDLAST_L = WINDOW%seg_last
                  ELSE
                     CALL direction_segments(WINDOW%IDCMIN(IS), WINDOW%IDCMAX(IS), NSEG_L, IDFIRST_L, IDLAST_L)
                  END IF
                  DO ISEG_L = 1, NSEG_L
                     !$OMP SIMD PRIVATE(STRI, STR_G, STR_L, DEN_S)
                     DO ID_S = IDFIRST_L(ISEG_L), IDLAST_L(ISEG_L)
                        STRI = SA_L(IS,ID_S) - 2.*(WISP (2) * SA_L(IS+ISP1(2),ID_S) + &
                           WISP1(2) * SA_L(IS+ISP (2),ID_S))
                        IF (DO_THIRD) THEN
                           IF (LTA_CONSERVE) THEN
                              STRI = STRI + SA3_L(IS,ID_S) &
                                 - (WISP (3) * SA3_L(IS+ISP1(3),ID_S) + WISP1(3) * SA3_L(IS+ISP (3),ID_S)) &
                                 - (WISH     * SA3_L(IS+ISH1   ,ID_S) + WISH1    * SA3_L(IS+ISH    ,ID_S))
                           ELSE
                              STRI = STRI + SA3_L(IS,ID_S) &
                                 - 2.*(WISP (3) * SA3_L(IS+ISP1(3),ID_S) + WISP1(3) * SA3_L(IS+ISP (3),ID_S))
                           END IF
                        END IF
                        STRI = CG * STRI
                        DEN_S = MAX(1.E-18, AC2(ID_S,IS,IGP) * SIGPI)
                        STR_G = MERGE(STRI / SIGPI, 0., STRI.GT.0.)
                        STR_L = MERGE(0., STRI / DEN_S, STRI.GT.0.)
                        IMATRA(ID_S,IS) = IMATRA(ID_S,IS) + STR_G
                        IMATDA(ID_S,IS) = IMATDA(ID_S,IS) - STR_L
                        IF (DO_BUDGET_L) THEN
                           REDC0(ID_S,IS,2) = REDC0(ID_S,IS,2) + STR_G
                           REDC1(ID_S,IS,2) = REDC1(ID_S,IS,2) + STR_L
                        END IF
                     END DO
                  END DO
               END DO
            END BLOCK
         ELSE
            BLOCK
               REAL :: E(MSC), ED(MSC), &
                  SA(MDC,MSC+ISP1(2)), &
                  SA3(MDC,MSC+ISP1(3))
               E   = 0.
               ED  = 0.
               SA  = 0.
               SA3 = 0.

!        --- determine sine of biphase

               SINBPH = SIN(-BIPH)

!        --- determine directional range for CCA integration

               IF ( PTRIAD(8).NE.-1. ) THEN
                  PWDTH = PTRIAD(8) * PI/180.
                  IDW = NINT(PWDTH/(2.*DDIR))
               ELSE
!           full directional integration
                  IDW = -1
               ENDIF

!        --- calculate integral of E(f,t) over all directions, if desired
               IF ( IDW.EQ.-1 ) THEN
                  ED(:) = SUM(AC2(:,:,IGP),DIM=1) * 2.*PI*SPCSIG(:) *DDIR
               ENDIF

!           All lower harmonics are in range from this frequency onward.
!           gfortran can vectorize that band once it sees the fixed bounds.
               FIRST_FULL = MAX(1, 1 - MIN(ISM1(2,1), ISM1(3,1), ISM1(3,2)))
               DO II = WINDOW%IDDLOW, WINDOW%IDDTOP
                  ID = MOD ( II - 1 + MDC , MDC ) + 1

!           --- initialize array with E(f) for the direction theta considered

                  E(:) = AC2(ID,:,IGP) * 2. * PI * SPCSIG(:)

!           --- integrate E(f,t) over range dir-p <= theta <= dir+p

                  IF ( IDW.NE.-1 ) THEN
                     ID1 = II - IDW
                     ID2 = II + IDW
                     IF ( .NOT.FULCIR ) THEN
                        ID1 = MAX(ID1,  1)
                        ID2 = MIN(ID2,MDC)
                     ENDIF
                     ED(:) = 0.
                     DO IDDUM = ID1, ID2
                        IDD = MOD( IDDUM - 1 + MDC , MDC ) + 1
                        ED(:) = ED(:) + AC2(IDD,:,IGP)
                     ENDDO
                     ED(:) = ED(:) * 2. * PI * SPCSIG(:)
                     IF ( IDW.NE.0 ) ED = ED * DDIR
                  ENDIF

!           --- compute LTA contribution

                  DO BAND = 1, 2
                     IF (BAND.EQ.1) THEN
                        FIRST = 1
                        LAST = MIN(ISMAX, FIRST_FULL-1)
                     ELSE
                        FIRST = FIRST_FULL
                        LAST = ISMAX
                     END IF
                     !$OMP SIMD PRIVATE(E0, ED0, EM, EDM, EPM, EDPM, FT, EE1, EE2, EE3)
                     DO IS = FIRST, LAST

!              --- bound super harmonic
                        E0  = E (IS)
                        ED0 = ED(IS)

!              --- primary wave (self interaction)
                        IF ( BAND.EQ.2 .OR. IS.GT.-ISM1(2,1) ) THEN
                           EM  = WISM (2,1) * E (IS+ISM1(2,1)) + &
                              WISM1(2,1) * E (IS+ISM (2,1))
                           EDM = WISM (2,1) * ED(IS+ISM1(2,1)) + &
                              WISM1(2,1) * ED(IS+ISM (2,1))
                        ELSE
                           EM  = 0.
                           EDM = 0.
                        END IF

!              --- compute contribution
!                  (improved collinear approximation)

                        FT = TRIADS%scaling(IS,IGP,1) * SINBPH

                        SA(ID,IS) = MAX(0., FT * ( EDM * (EM - E0) - ED0 * EM ))

!              --- primary wave (sum interaction)
                        IF ( BAND.EQ.2 .OR. IS.GT.-ISM1(3,1) ) THEN
                           EPM  = WISM (3,1) * E (IS+ISM1(3,1)) + &
                              WISM1(3,1) * E (IS+ISM (3,1))
                           EDPM = WISM (3,1) * ED(IS+ISM1(3,1)) + &
                              WISM1(3,1) * ED(IS+ISM (3,1))
                        ELSE
                           EPM  = 0.
                           EDPM = 0.
                        END IF

!              --- secondary wave (sum interaction)
                        IF ( BAND.EQ.2 .OR. IS.GT.-ISM1(3,2) ) THEN
                           EM  = WISM (3,2) * E (IS+ISM1(3,2)) + &
                              WISM1(3,2) * E (IS+ISM (3,2))
                           EDM = WISM (3,2) * ED(IS+ISM1(3,2)) + &
                              WISM1(3,2) * ED(IS+ISM (3,2))
                        ELSE
                           EM  = 0.
                           EDM = 0.
                        END IF

!              --- compute quadratic products of energy density
!                  (improved collinear approximation)

                        EE1 = 0.5 * ( EM*EDPM + EDM*EPM )
                        EE2 = 0.5 * ( E0*EDPM + ED0*EPM )
                        EE3 = 0.5 * ( EM*ED0  + EDM*E0  )

!              --- compute contribution

                        FT = TRIADS%scaling(IS,IGP,2) * SINBPH
                        IF (ITRIAD.EQ.11) FT = 0.

                        SA3(ID,IS) = MAX(0., FT * ( EE1 - EE2 - EE3 ))

                     END DO
                  END DO
               END DO

!         ---  put source term together

               DO IS = 1, WINDOW%ISSTOP
                  SIGPI = SPCSIG(IS) * 2. * PI
                  IF (ITRIAD.NE.11) CG = CGO(IS,1)
                  DO IDDUM = WINDOW%IDCMIN(IS), WINDOW%IDCMAX(IS)
                     ID = IDDUM
                     IF (ID.LT.1) ID = ID + MDC
                     IF (ID.GT.MDC) ID = ID - MDC

!              --- self interaction
                     STRI = SA(ID,IS) - 2.*(WISP (2) * SA(ID,IS+ISP1(2)) + &
                        WISP1(2) * SA(ID,IS+ISP (2)))

!              --- interaction at third harmonic
                     IF (LTA_CONSERVE) THEN
!                 This fork (BF-63; TRIAD ... UPSTREAM for the form of
!                 TU Delft 41.51 below): the energy that
!                 arrives at 3p comes one third from p and two thirds from
!                 2p. Because the band at 3p is three times as wide as the
!                 band at p and 3/2 times as wide as the band at 2p, the
!                 density lost at f is SA3(3f) as primary wave plus
!                 SA3(3f/2) as secondary wave. Upstream takes 2*SA3(3f) from
!                 f and nothing from 2f, so one third of the gain at 3p is
!                 not taken from anywhere.
                        STRI = STRI + SA3(ID,IS) &
                           - (WISP (3) * SA3(ID,IS+ISP1(3)) + &
                           WISP1(3) * SA3(ID,IS+ISP (3))) &
                           - (WISH     * SA3(ID,IS+ISH1   ) + &
                           WISH1    * SA3(ID,IS+ISH    ))
                     ELSE
                        STRI = STRI + &
                           SA3(ID,IS) - 2.*(WISP (3) * SA3(ID,IS+ISP1(3)) + &
                           WISP1(3) * SA3(ID,IS+ISP (3)))
                     END IF

!              --- make energy flux conservative
                     STRI = CG * STRI

!              --- store results in rhs and main diagonal according
!                  to Patankar-rules

                     IF(TESTFL) PLTRI(ID,IS,IPTST) = STRI / SIGPI
                     IF (STRI.GT.0.) THEN
                        IMATRA(ID,IS) = IMATRA(ID,IS) + STRI / SIGPI
                        REDC0(ID,IS,2)= REDC0(ID,IS,2)+ STRI / SIGPI
                     ELSE
                        IMATDA(ID,IS) = IMATDA(ID,IS) - STRI / &
                           MAX(1.E-18,AC2(ID,IS,IGP)*SIGPI)
                        REDC1(ID,IS,2)= REDC1(ID,IS,2)+ STRI / &
                           MAX(1.E-18,AC2(ID,IS,IGP)*SIGPI)
                     END IF
                  END DO
               END DO
            END BLOCK
         END IF

      END IF

!     --- test output

      IF ( ITEST .GE. 5 .AND. TESTFL ) THEN
         WRITE(PRINTF,"(' SWLTA: KCGRD ISMAX  :',2I4)") IGP, ISMAX
         WRITE(PRINTF,"(' SWLTA: G DEP   :',2E12.4)") GRAV, DEP
         WRITE(PRINTF,"(' SWLTA: P(1) P(2) P4) URSELL  :',4E12.4)") PTRIAD(1), PTRIAD(2), URSELL(IGP)
         WRITE(PRINTF,"(' SWLTA: SMEBRK B SIN(-B) :',3E12.4)") SMEBRK, BIPH, SIN(-BIPH)
      END IF

   END ASSOCIATE
   RETURN
end subroutine SWLTA

!****************************************************************

SUBROUTINE SWDCTA (AC2, DEP2, CGO, SPCSIG, IMATRA, IMATDA, REDC0, REDC1, WINDOW, SIGM, PLTRI, &
      URSELL, BIPHAS, TRIADS, IGP, TESTFL, IPTST, STORE_REDS)

!****************************************************************

   USE swan_service_interfaces, ONLY: STRACE
   USE swan_diagnostics_level
   USE swan_stencil, ONLY: MICMAX
   USE swan_physics_selection
   USE swan_physical_settings
   USE swan_computational_grid
   USE swan_spectral_grid
   USE swan_test_output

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
!     40.45: Nico Booij
!     40.96: Matthijs Benit
!     41.45: James Salmon
!     42.01: Marcel Zijlema
!
!  1. Updates
!
!     40.45,       July 04: new subroutine
!     41.45,  October 2013: energy conservative form
!     42.01, November 2022: code revised
!
!  2. Purpose
!
!     the triad wave-wave interactions are calculated with
!     the distributed collinear triad approximation (DCTA)
!     as described in Booij et al (2009)
!
!  3. Method
!
!     Transfer of energy between two components under influence
!     of a third one is formulated as follows:
!
!                                           p          p
!     S    (f ,t) = T * sum R * E  * ( cg  k  E - cg  k  E  ) df
!      nl3   1                   3       2  2  2    1  1  1     2
!
!     in which
!
!     T  is a dimensional empirical coefficient
!     R  is a scaling factor depending on depth
!     E  is energy density
!     cg is group velocity
!     k  is wave number
!     p  is a shape coefficient to force the high-frequency tail
!
!     Note that factor T is a heuristically determined coefficient that depends
!     on the group velocity, water depth, mean frequency and mean wave number
!
!     Note that the interactions are calculated in terms of energy
!     density instead of action density
!
!  4. Argument variables
!
!     AC2         action density
!     BIPHAS      parameterized biphase of the spectrum
!     CGO         group velocity
!     DEP2        water depth
!     IGP         grid address of the point being computed
!                 (KCGRD(1) in upstream)
!     IMATDA      main diagonal of the linear system
!     IMATRA      right-hand side of system of equations
!     PLTRI       triad contribution in TEST points
!     QTL1        frequency-dependent interpolation factors
!     QTL2        frequency-dependent scaling factors
!     REDC0       explicit part of energy redistribution for output purposes
!     REDC1       implicit part of energy redistribution for output purposes
!     SIGM        mean angular frequency
!     SPCSIG      relative frequencies in computational domain in sigma-space
!     URSELL      Ursell number
!     WINDOW      spectral window of the grid point: the minimum and
!                 maximum counter in directional space (IDCMIN, IDCMAX),
!                 the minimum and maximum direction that is propagated
!                 within a sweep (IDDLOW, IDDTOP) and the maximum
!                 frequency counter in a sweep (ISSTOP)

!     TESTFL : whether the grid point is a test point
!     IPTST  : sequence number of that test point
   LOGICAL, INTENT(IN) :: TESTFL
   LOGICAL, INTENT(IN), OPTIONAL :: STORE_REDS
   INTEGER, INTENT(IN) :: IPTST
   TYPE(spectral_window_t) :: WINDOW
   TYPE(triad_state_t), INTENT(IN) :: TRIADS
   INTEGER, INTENT(IN) :: IGP

   REAL :: SIGM
   REAL :: AC2(MDC,MSC,MCGRD)
   REAL :: CGO(MSC,MICMAX)
   REAL :: DEP2(MCGRD)
   REAL :: IMATDA(MDC,MSC), IMATRA(MDC,MSC)
   REAL :: SPCSIG(MSC)
   REAL :: PLTRI(MDC,MSC,NPTST)
   REAL :: URSELL(MCGRD)
   REAL :: BIPHAS(MCGRD)
   REAL :: REDC0 (MDC,MSC,MREDS)
   REAL :: REDC1 (MDC,MSC,MREDS)

!  6. Local variables
!
!     BETA  :     proportionality factor for DCTA
!     BIPH  :     local biphase
!     CG    :     local group velocity
!     DEP   :     water depth
!     E     :     energy density as function of frequency
!     E1    :     energy density at first frequency bin
!     E2    :     energy density at second frequency bin
!     E3    :     energy density at third interpolated bin
!     FT    :     auxiliary factor
!     FT2   :     = FT * FT
!     ID    :     counter
!     IDDUM :     loop counter in direction space
!     IENT  :     number of entries
!     IS    :     loop counter
!     IS1   :     first loop counter in frequency space
!     IS2   :     second loop counter in frequency space
!     IS3   :     frequency index of third component
!     J     :     counter
!     KM    :     mean wave number
!     P     :     shape coefficient (=4/3)
!     SAN   :     negative contribution of triad interaction
!     SAP   :     positive contribution of triad interaction
!     SIG1  :     frequency of first component
!     SIG2  :     frequency of second component
!     SIG3  :     frequency of third component
!     SINBPH:     sine of biphase
!     STRI  :     total triad contribution
!     STRI1 :     triad contribution related to E1
!     STRI2 :     triad contribution related to E2
!     WIS   :     interpolation weight factor

   INTEGER, SAVE :: IENT = 0
   INTEGER ID, IDDUM, IDFIRST, IDLAST, IS, IS1, IS2, IS3, J
   REAL    BCG, BETA, BIPH, CG, DEP, E1, E2, E3, FSIG1, FSIG2, FT, FT2, &
      KM, OMW, P, Q1, Q2, SIG1, SIG2, SIG3, SINBPH, &
      STRI, STRI1, STRI2, WIS
   REAL    E(MDC,MSC), SAN(MDC,MSC), SAP(MDC,MSC)
   LOGICAL :: KEEP_REDS

! 13. Source text

   IF (LTRACE) CALL STRACE (IENT,'SWDCTA')

   DEP  = DEP2(IGP)
   BIPH = BIPHAS(IGP)
   P    = PTRIAD(2)
   KEEP_REDS = .TRUE.
   IF (PRESENT(STORE_REDS)) KEEP_REDS = STORE_REDS

!     --- compute 3 wave-wave interactions

   IF ( .NOT.URSELL(IGP).LT.PTRIAD(5) ) THEN

!       --- determine sine of biphase

      SINBPH = SIN(-BIPH)

!       --- scaling factor

      KM   = SIGM / SQRT(GRAV*DEP)
      FT   = DEP * SIGM
      FT2  = FT * FT
      BETA = PTRIAD(1) / FT2 * SINBPH * KM**(2.-P)

!     Each frequency pair uses the same two weights in every direction.
!     Work along contiguous directions and keep the order in which pairs
!     contribute to each bin. A sweep can cross the end of the circle.
      IDDUM = WINDOW%IDDLOW
      DO WHILE (IDDUM.LE.WINDOW%IDDTOP)
         IDFIRST = MODULO(IDDUM-1,MDC) + 1
         IDLAST = MIN(MDC, IDFIRST + (WINDOW%IDDTOP-IDDUM))

         DO IS = 1, MSC
            !$OMP SIMD
            DO ID = IDFIRST, IDLAST
               E(ID,IS)   = AC2(ID,IS,IGP) * SPCSIG(IS)
               SAN(ID,IS) = 0.
               SAP(ID,IS) = 0.
            ENDDO
         ENDDO

         J = 0
         DO IS1 = 1, MSC
            SIG1  = SPCSIG(IS1)
            FSIG1 = FRINTF * SIG1
            DO IS2 = IS1+1, MSC
               SIG2 = SPCSIG(IS2)
               SIG3 = SIG2 - SIG1
               J = J + 1
               IF ( SIG3.GT.SPCSIG(1) ) THEN
                  WIS   = TRIADS%interpolation(J,1)
                  OMW   = 1. - WIS
                  IS3   = INT(TRIADS%interpolation(J,2))
                  Q1    = TRIADS%scaling(J,IGP,1)
                  Q2    = TRIADS%scaling(J,IGP,2)
                  FSIG2 = FRINTF * SIG2
                  !$OMP SIMD PRIVATE(E1, E2, E3, STRI1, STRI2)
                  DO ID = IDFIRST, IDLAST
                     E1 = E(ID,IS1)
                     E2 = E(ID,IS2)
                     E3 = OMW * E(ID,IS3) + WIS * E(ID,IS3+1)
                     STRI1 = (Q1 * E3) * E1
                     STRI2 = (Q2 * E3) * E2

                     SAN(ID,IS1) = SAN(ID,IS1) + STRI1 * FSIG2
                     SAP(ID,IS1) = SAP(ID,IS1) + STRI2 * FSIG2
                     SAN(ID,IS2) = SAN(ID,IS2) + STRI2 * FSIG1
                     SAP(ID,IS2) = SAP(ID,IS2) + STRI1 * FSIG1
                  ENDDO
               ENDIF
            ENDDO
         ENDDO
         IDDUM = IDDUM + (IDLAST-IDFIRST+1)
      ENDDO

!       --- store results in rhs and main diagonal according
!           to Patankar-rules

      IF (.NOT.TESTFL .AND. .NOT.KEEP_REDS) THEN
         DO IS = 1, WINDOW%ISSTOP
            BCG = BETA * CGO(IS,1)
            IDDUM = WINDOW%IDCMIN(IS)
            DO WHILE (IDDUM.LE.WINDOW%IDCMAX(IS))
               IDFIRST = MODULO(IDDUM-1,MDC) + 1
               IDLAST  = MIN(MDC, IDFIRST + (WINDOW%IDCMAX(IS)-IDDUM))
               !$OMP SIMD
               DO ID = IDFIRST, IDLAST
                  IMATRA(ID,IS) = IMATRA(ID,IS) + BCG * SAP(ID,IS)
                  IMATDA(ID,IS) = IMATDA(ID,IS) + BCG * SAN(ID,IS) / &
                     MAX(1.E-18, AC2(ID,IS,IGP))
               ENDDO
               IDDUM = IDDUM + (IDLAST-IDFIRST+1)
            ENDDO
         ENDDO
      ELSE
         DO IS = 1, WINDOW%ISSTOP
            CG  = CGO(IS,1)
            BCG = BETA * CG
            IDDUM = WINDOW%IDCMIN(IS)
            DO WHILE (IDDUM.LE.WINDOW%IDCMAX(IS))
               IDFIRST = MODULO(IDDUM-1,MDC) + 1
               IDLAST  = MIN(MDC, IDFIRST + (WINDOW%IDCMAX(IS)-IDDUM))
               DO ID = IDFIRST, IDLAST
                  IF (TESTFL) PLTRI(ID,IS,IPTST) = BCG * ( SAP(ID,IS) - SAN(ID,IS) )

                  STRI = BCG * SAP(ID,IS)
                  IMATRA(ID,IS) = IMATRA(ID,IS) + STRI
                  IF (KEEP_REDS) REDC0(ID,IS,2) = REDC0(ID,IS,2) + STRI

                  STRI = BCG * SAN(ID,IS) / MAX(1.E-18, AC2(ID,IS,IGP))
                  IMATDA(ID,IS) = IMATDA(ID,IS) + STRI
                  IF (KEEP_REDS) REDC1(ID,IS,2) = REDC1(ID,IS,2) - STRI
               ENDDO
               IDDUM = IDDUM + (IDLAST-IDFIRST+1)
            ENDDO
         ENDDO
      ENDIF

   ENDIF

   RETURN
end subroutine SWDCTA

!******************************************************************

SUBROUTINE SWDNCTA (AC2, DEP2, CGO, SPCSIG, SPCDIR, KWAVE, IMATRA, IMATDA, REDC0, REDC1, WINDOW, &
      ETOT, SIGM, PLTRI, URSELL, BIPHAS, TRIADS, IGP, TESTFL, IPTST, STORE_REDS)

!******************************************************************

   USE swan_service_interfaces, ONLY: STRACE
   USE swan_diagnostics_level
   USE swan_stencil, ONLY: MICMAX
   USE swan_physics_selection
   USE swan_physical_settings
   USE swan_computational_grid
   USE swan_spectral_grid
   USE swan_math_constants
   USE swan_test_output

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
!     42.01: Matthijs Benit, Ad Reniers, Marcel Zijlema
!
!  1. Updates
!
!     42.01, November 2022: New subroutine
!
!  2. Purpose
!
!     the triad wave-wave interactions are calculated with
!     the distributed collinear triad approximation (DCTA)
!     as described in Booij et al (2009), and additionally,
!     the effect of noncollinear interactions is included
!
!     Note: this method is referred to as DNCTA
!           (Distributed NonCollinear Triad Approximation)
!
!  3. Method
!
!     Transfer of energy between two components under influence
!     of a third one is formulated as follows:
!
!                                            p          p
!     S    (f ,t ) = T * sum R * E  * ( cg  k  E - cg  k  E  ) df dt
!      nl3   1  1                 3       2  2  2    1  1  1     2  2
!
!     in which
!
!     T  is a dimensional empirical coefficient
!     R  is a scaling factor depending on depth and angle
!        difference between second and third component
!     E  is energy density
!     cg is group velocity
!     k  is wave number
!     p  is a shape coefficient to force the high-frequency tail
!
!     Note that factor T is a heuristically determined coefficient that depends
!     on the group velocity, water depth, mean frequency and mean wave number
!
!     Note that the interactions are calculated in terms of energy
!     density instead of action density
!
!  4. Argument variables
!
!     AC2         action density
!     BIPHAS      parameterized biphase of the spectrum
!     CGO         group velocity
!     DEP2        water depth
!     ETOT        total energy in grid point
!     IGP         grid address of the point being computed
!                 (KCGRD(1) in upstream)
!     IMATDA      main diagonal of the linear system
!     IMATRA      right-hand side of system of equations
!     KWAVE       wave number
!     PLTRI       triad contribution in TEST points
!     QTL1        frequency-dependent interpolation factors
!     QTL2        frequency-dependent scaling factors
!     REDC0       explicit part of energy redistribution for output purposes
!     REDC1       implicit part of energy redistribution for output purposes
!     SIGM        mean angular frequency
!     SPCDIR      (*,1); spectral directions (radians)
!                 (*,2); cosine of spectral directions
!                 (*,3); sine of spectral directions
!                 (*,4); cosine^2 of spectral directions
!                 (*,5); cosine*sine of spectral directions
!                 (*,6); sine^2 of spectral directions
!     SPCSIG      relative frequencies in computational domain in sigma-space
!     URSELL      Ursell number
!     WINDOW      spectral window of the grid point: the minimum and
!                 maximum counter in directional space (IDCMIN, IDCMAX),
!                 the minimum and maximum direction that is propagated
!                 within a sweep (IDDLOW, IDDTOP) and the maximum
!                 frequency counter in a sweep (ISSTOP)

!     TESTFL : whether the grid point is a test point
!     IPTST  : sequence number of that test point
   LOGICAL, INTENT(IN) :: TESTFL
   LOGICAL, INTENT(IN), OPTIONAL :: STORE_REDS
   INTEGER, INTENT(IN) :: IPTST
   TYPE(spectral_window_t) :: WINDOW
   TYPE(triad_state_t), INTENT(IN) :: TRIADS
   INTEGER, INTENT(IN) :: IGP

   REAL :: ETOT, SIGM
   REAL :: AC2(MDC,MSC,MCGRD)
   REAL :: CGO(MSC,MICMAX)
   REAL :: DEP2(MCGRD)
   REAL :: IMATDA(MDC,MSC), IMATRA(MDC,MSC)
   REAL :: SPCSIG(MSC), SPCDIR(MDC,6)
   REAL :: KWAVE(MSC,MICMAX)
   REAL :: PLTRI(MDC,MSC,NPTST)
   REAL :: URSELL(MCGRD)
   REAL :: BIPHAS(MCGRD)
   REAL :: REDC0 (MDC,MSC,MREDS)
   REAL :: REDC1 (MDC,MSC,MREDS)

!  6. Local variables
!
!     ANGLE :     angle from the second direction to the first
!     ANGULAR_COS: cosine of the angle between the second and third
!                 component, for every REL
!     ANGULAR_FACTOR: square of the transfer function of Sand (1982)
!                 for every REL for which it was needed
!     BETA  :     proportionality factor for DCTA
!     BIPH  :     local biphase
!     CG    :     local group velocity
!     COS12 :     = cos(th1-th2)
!     COS23 :     = cos(th2-th3)
!     COSINE:     cos(th1-th2) for every REL
!     DEP   :     water depth
!     DS2DD :     = dsigma2 * ddir
!     E     :     energy density
!     E1    :     energy density at first frequency bin
!     E2    :     energy density at second frequency bin
!     E3    :     energy density at third interpolated bin
!     ECOS1 :     cosine of first spectral direction
!     ECOS2 :     cosine of second spectral direction
!     ESIN1 :     sine of first spectral direction
!     ESIN2 :     sine of second spectral direction
!     ETRSH :     threshold to exclude very small contributions
!     EVALUATED:  whether ANGULAR_FACTOR has been worked out for a REL
!     FT    :     auxiliary factor
!     FT2   :     = FT * FT
!     I3    :     directional index of third component
!     ID    :     counter
!     ID1   :     first loop counter in directional space
!     ID2   :     second loop counter in directional space
!     ID3   :     directional index of third component
!     ID3P  :     = ID3 + 1
!     IDDUM :     loop counter in direction space
!     IDP   :     broken directional index for third component
!     IENT  :     number of entries
!     IS    :     loop counter
!     IS1   :     first loop counter in frequency space
!     IS2   :     second loop counter in frequency space
!     IS3   :     frequency index of third component
!     J     :     counter
!     K1    :     wave number at first frequency bin
!     K2    :     wave number at second frequency bin
!     K3    :     wave number at third interpolated bin
!     K12   :     wave number of difference wave number
!                 vector k1 - k2
!     KM    :     mean wave number
!     OFFSET:     number of bins from the first direction to the third
!     OUTSID:     indicates if interpolated value is/is not in grid
!     P     :     shape coefficient (=4/3)
!     REL   :     number of bins from the first direction to the
!                 second, counted round the circle (0 to MDC-1)
!     SAN   :     negative contribution of triad interaction
!     SAP   :     positive contribution of triad interaction
!     SIG1  :     frequency of first component
!     SIG2  :     frequency of second component
!     SIG3  :     frequency of third component
!     SHIFT :     whole part of OFFSET, for every REL
!     SINBPH:     sine of biphase
!     SINE  :     sin(th1-th2) for every REL
!     SIN12 :     = sin(th1-th2)
!     STRI  :     total triad contribution
!     STRI1 :     triad contribution related to E1
!     STRI2 :     triad contribution related to E2
!     TH1   :     direction of first component
!     TH2   :     direction of second component
!     TH3   :     direction of third component
!     WEIGHT:     fraction of OFFSET, for every REL; the interpolation
!                 weight in dir space
!     WID   :     interpolation weight factor in dir space
!     WIS   :     interpolation weight factor in freq space

   INTEGER I3, ID, ID1, ID2, ID3, IDDUM, ID3P, IS, IS1, IS2, IS3, J
   REAL    BETA, BIPH, CG, COS12, COS23, DEP, DS2DD, &
      E1, E2, E3, ECOS1, ECOS2, ESIN1, ESIN2, ETRSH, FT, FT2, &
      IDP, K1, K2, K3, K12, KM, P, SIG1, SIG2, SIG3, &
      SIN12, SINBPH, STRI, STRI1, STRI2, TH1, TH2, TH3, &
      WIS, WID
   REAL    E(MDC,MSC), SAN(MDC,MSC), SAP(MDC,MSC)
   REAL    PEAK(MSC), UPPER0, UPPER1, UPPER
   INTEGER REL, SHIFT(0:MDC-1)
   REAL    ANGLE, OFFSET
   REAL    COSINE(0:MDC-1), SINE(0:MDC-1), WEIGHT(0:MDC-1)
   REAL    ANGULAR_COS(0:MDC-1), ANGULAR_FACTOR(0:MDC-1)
   LOGICAL EVALUATED(0:MDC-1)
   LOGICAL OUTSID, KEEP_REDS
   REAL    Q1, Q2

!  9. Subroutines calling
!
!     SOURCE
!
! 13. Source text

   INTEGER, SAVE :: IENT = 0
   IF (LTRACE) CALL STRACE (IENT,'SWDNCTA')

   DEP   = DEP2(IGP)
   BIPH  = BIPHAS(IGP)
   P     = PTRIAD(2)
   ETRSH = 1.E-4 * ETOT
   KEEP_REDS = .TRUE.
   IF (PRESENT(STORE_REDS)) KEEP_REDS = STORE_REDS

   IF ( .NOT.URSELL(IGP).LT.PTRIAD(5) ) THEN
      SAN = 0.
      SAP = 0.
      DO IS = 1, MSC
         E(:,IS) = AC2(:,IS,IGP) * SPCSIG(IS)
         PEAK(IS) = MAX(0., MAXVAL(E(:,IS)))
      END DO

!       --- determine sine of biphase

      SINBPH = SIN(-BIPH)

!       --- scaling factor

      KM   = SIGM / SQRT(GRAV*DEP)
      FT   = DEP * SIGM
      FT2  = FT * FT
      BETA = PTRIAD(1) / FT2 * SINBPH * KM**(2.-P)

!       --- on a full circle the directions are evenly spaced all the
!           way round, so two directions act on each other in the same
!           way as two that are both turned by a number of bins: only
!           the angle between them counts. Tabulate the sine and cosine
!           of that angle for every number of bins REL between them

      IF (FULCIR) THEN
         DO REL = 0, MDC-1
            ANGLE = -REAL(REL)*DDIR
            SINE(REL) = SIN(ANGLE)
            COSINE(REL) = COS(ANGLE)
         ENDDO
      ENDIF

      J = 0
      DO IS1 = 1, MSC
         SIG1 = SPCSIG(IS1)
         K1 = KWAVE(IS1,1)
         DO IS2 = 1, MSC
            J = J + 1
            SIG2 = SPCSIG(IS2)
            SIG3 = ABS(SIG2-SIG1)
            IF (SIG3.LE.SPCSIG(1)) CYCLE

            WIS = TRIADS%interpolation(J,1)
            IS3 = INT(TRIADS%interpolation(J,2))
            Q1  = TRIADS%scaling(J,IGP,1)
            Q2  = TRIADS%scaling(J,IGP,2)
!           E3 is a sum of four products. Each angular weight is at most
!           one. Replace both by one and each energy by its frequency
!           maximum to bound each product, also after rounding.
            UPPER0 = (1.-WIS) * PEAK(IS3)
            UPPER1 = WIS * PEAK(IS3+1)
            UPPER = UPPER0 + UPPER0 + UPPER1 + UPPER1
            IF (UPPER * FRINTF * SIG3 * DDIR .LE. ETRSH) CYCLE

            K2 = KWAVE(IS2,1)
            K3 = (1.-WIS)*KWAVE(IS3,1) + WIS*KWAVE(IS3+1,1)
            DS2DD = FRINTF * SIG2 * DDIR
!           Full circle. The second direction lies REL bins beyond the
!           first. The third direction then lies a fixed number of bins
!           beyond the first (OFFSET, as a rule not a whole number), and
!           the factor of Sand (1982) is fixed as well, whatever the
!           first direction is. So both are worked out once for every
!           REL, and not for every pair of directions. Upstream works
!           them out per pair, from the sines and cosines of both
!           directions; the result is the same except for rounding. The
!           bounds keep a quotient that rounding lifted just above one
!           inside the domain of ASIN.
            IF (FULCIR) THEN
               EVALUATED = .FALSE.
               DO REL = 0, MDC-1
                  COS12 = COSINE(REL)
                  SIN12 = SINE(REL)
                  K12 = SQRT(K1*K1 + K2*K2 - 2.*K1*K2*COS12)
                  IF (SIG2.GT.SIG1) THEN
                     OFFSET = REAL(REL) - ASIN(MAX(-1.,MIN(1.,K1/K12*SIN12))) / DDIR
                  ELSE
                     OFFSET = -ASIN(MAX(-1.,MIN(1.,-K2/K12*SIN12))) / DDIR
                  ENDIF
                  SHIFT(REL) = MODULO(FLOOR(OFFSET),MDC)
                  WEIGHT(REL) = OFFSET - REAL(FLOOR(OFFSET))
                  COS23 = (K2-K1*COS12) / K12
                  IF (SIG2.LE.SIG1) COS23 = -COS23
                  ANGULAR_COS(REL) = COS23
               ENDDO
               DO IDDUM = WINDOW%IDDLOW, WINDOW%IDDTOP
                  ID1 = MODULO(IDDUM-1,MDC)+1
                  E1 = E(ID1,IS1)
                  REL = MODULO(1-ID1,MDC)
                  DO ID2 = 1, MDC
                     ID3 = ID1 + SHIFT(REL)
                     IF (ID3.LT.1) ID3 = ID3 + MDC
                     IF (ID3.GT.MDC) ID3 = ID3 - MDC
                     ID3P = ID3+1
                     IF (ID3P.GT.MDC) ID3P = 1
                     WID = WEIGHT(REL)
                     E3 = (1.-WIS)*(1.-WID)*E(ID3,IS3) + (1.-WIS)*WID*E(ID3P,IS3) + &
                        WIS*(1.-WID)*E(ID3,IS3+1) + WIS*WID*E(ID3P,IS3+1)
                     IF (E3*FRINTF*SIG3*DDIR.GT.ETRSH) THEN
                        IF (.NOT.EVALUATED(REL)) THEN
                           FT = 1.
                           IF (ANGULAR_COS(REL).NE.1.) FT = SANDN(ANGULAR_COS(REL))
                           ANGULAR_FACTOR(REL) = FT * FT
                           EVALUATED(REL) = .TRUE.
                        ENDIF
                        FT2 = ANGULAR_FACTOR(REL)
                        STRI1 = Q1*FT2*E3*E1
                        STRI2 = Q2*FT2*E3*E(ID2,IS2)
                        SAN(ID1,IS1) = SAN(ID1,IS1) + STRI1*DS2DD
                        SAP(ID1,IS1) = SAP(ID1,IS1) + STRI2*DS2DD
                     ENDIF
                     REL = REL+1
                     IF (REL.EQ.MDC) REL = 0
                  ENDDO
               ENDDO
               CYCLE
            ENDIF
!           A sector: the directions stop at its two ends, so the third
!           direction is looked up for every pair. This is the loop of
!           upstream; its own full-circle branch is no longer reached.
            DO IDDUM = WINDOW%IDDLOW, WINDOW%IDDTOP
               ID1 = MOD ( IDDUM - 1 + MDC , MDC ) + 1
               E1 = E(ID1,IS1)
               TH1 = SPCDIR(ID1,1)
               ECOS1 = SPCDIR(ID1,2)
               ESIN1 = SPCDIR(ID1,3)
               DO ID2 = 1, MDC
                  E2 = E(ID2,IS2)
                  TH2 = SPCDIR(ID2,1)
                  ECOS2 = SPCDIR(ID2,2)
                  ESIN2 = SPCDIR(ID2,3)

!                      --- compute wave number of the sum or difference wave number vector

                  SIN12 = ESIN1*ECOS2 - ECOS1*ESIN2
                  COS12 = ECOS1*ECOS2 + ESIN1*ESIN2

                  K12 = SQRT(K1*K1 + K2*K2 - 2. * K1 * K2 * COS12)

!                      --- compute the corresponding wave direction

                  IF (SIG2.GT.SIG1) THEN
!                         difference interactions
                     TH3 = TH2 - ASIN(K1/K12*SIN12)
                  ELSE
!                         sum interactions
                     TH3 = TH1 - ASIN(-K2/K12*SIN12)
                  ENDIF

!                      --- obtain third energy density by means of interpolation

                  OUTSID = .FALSE.

                  IF ( FULCIR ) THEN
                     IDP  = ( TH3 - SPCDIR(1,1) ) / DDIR
                     I3   = FLOOR(IDP)
                     WID  = IDP - REAL(I3)
                     ID3  = MOD( I3     + MDC , MDC ) + 1
                     ID3P = MOD( I3 + 1 + MDC , MDC ) + 1
                  ELSE
                     TH3 = MOD( (TH3 + PI2), PI2 )
                     IF ( SPCDIR(1,1).LT.0. .AND. &
                        TH3.GT.SPCDIR(MDC,1) ) TH3 = TH3 - PI2
                     IDP = ( TH3 - SPCDIR(1,1) ) / DDIR
                     IF ( IDP.LT.0. ) THEN
                        OUTSID = .TRUE.
                     ELSE IF ( IDP.GT.REAL(MDC-1) ) THEN
                        OUTSID = .TRUE.
                     ELSE IF ( .NOT. IDP.NE.REAL(MDC-1) ) THEN
                        ID3 = MDC - 1
                        WID = 1.
                     ELSE
                        ID3 = INT(IDP)
                        WID = IDP - REAL(ID3)
                        ID3 = ID3 + 1
                     ENDIF
                     IF (.NOT.OUTSID) ID3P = ID3 + 1
                  ENDIF

                  IF ( OUTSID ) THEN
                     E3 = -1.
                  ELSE
                     E3 = (1.-WIS)* (1.-WID) * E(ID3 ,IS3  ) + &
                        (1.-WIS)*     WID  * E(ID3P,IS3  ) + &
                        WIS * (1.-WID) * E(ID3 ,IS3+1) + &
                        WIS *     WID  * E(ID3P,IS3+1)
                  ENDIF

                  IF ( E3 * FRINTF * SIG3 * DDIR .GT. ETRSH ) THEN

!                         --- scale with angle difference between
!                             the second and third component using
!                             the transfer function of Sand (1982)

                     COS23 = (K2-K1*COS12) / K12
                     IF (.NOT.SIG2.GT.SIG1) COS23 = -COS23

                     IF (COS23.NE.1.) THEN
                        FT = SANDN(COS23)
                     ELSE
                        FT = 1.
                     ENDIF
                     FT2 = FT * FT

!                         --- assemble the triad contributions

                     STRI1 = Q1 * FT2 * E3 * E1
                     STRI2 = Q2 * FT2 * E3 * E2

                     SAN(ID1,IS1) = SAN(ID1,IS1) + STRI1 * DS2DD
                     SAP(ID1,IS1) = SAP(ID1,IS1) + STRI2 * DS2DD

                  ENDIF

               ENDDO
            ENDDO

         ENDDO
      ENDDO

!       --- store results in rhs and main diagonal according
!           to Patankar-rules

      DO IS = 1, WINDOW%ISSTOP
         CG = CGO(IS,1)
         DO IDDUM = WINDOW%IDCMIN(IS), WINDOW%IDCMAX(IS)
            ID = IDDUM
            IF (ID.LT.1) ID = ID + MDC
            IF (ID.GT.MDC) ID = ID - MDC

            STRI = BETA * CG * ( SAP(ID,IS) - SAN(ID,IS) )
            IF(TESTFL) PLTRI(ID,IS,IPTST) = STRI

            STRI = BETA * CG * SAP(ID,IS)
            IMATRA(ID,IS)  = IMATRA(ID,IS)  + STRI
            IF (KEEP_REDS) REDC0(ID,IS,2) = REDC0(ID,IS,2) + STRI

            STRI = BETA * CG * SAN(ID,IS) / &
               MAX(1.E-18,AC2(ID,IS,IGP))
            IMATDA(ID,IS)  = IMATDA(ID,IS)  + STRI
            IF (KEEP_REDS) REDC1(ID,IS,2) = REDC1(ID,IS,2) - STRI

         ENDDO
      ENDDO

   ENDIF

CONTAINS

REAL FUNCTION SAND( COSNM )

   REAL A, COSNM, DD, DM, DM2, DN, DN2, FAC, KDM, KDN, KH, &
      KM, KN, KNM, SM, SN, GH, ROOTDG

   ROOTDG = SQRT(DEP/GRAV)

   SM = SIG2 - SIG1
   SN = SIG2

   KM = K3 * SIGN(1.,SM)
   KN = K2

   KDM = KM * DEP
   KDN = KN * DEP

   DM = ROOTDG * SM
   DN = ROOTDG * SN

   DM2 = DM * DM
   DN2 = DN * DN

   DD = DN - DM

   FAC = KDN * KDM * COSNM

   KNM = SQRT(KN*KN + KM*KM - 2.*KN*KM*COSNM)

   A = KNM*DEP
   IF ( A.GT.6 ) THEN
      KH = A
   ELSE
      A  = A*A
      KH = A/(1.+A/(3.+A/(5.+A/(7.+A/(9.+A/11.)))))
   ENDIF

   IF ( DD*DD.NE.KH ) THEN
      GH = ( DD * ( DM*(KDN*KDN - DN2*DN2) - DN*(KDM*KDM - DM2*DM2) ) &
         + 2.*DD*DD * ( FAC + DN2*DM2 ) ) / (DD*DD - KH)
      SAND = 0.5 * ( (GH - FAC - DM2*DN2) / (DN*DM) + DN2 + DM2 )
   ELSE
      SAND = 0.
   ENDIF

   RETURN
end function SAND

REAL FUNCTION SANDN( COSNM )

   REAL A, B, C, COSNM, D, DD, DM, DM2, DN, DN2, E, FAC1, FACA, FACB, &
      FACC, KDM, KDN, KH1, KHC, KM, KN, KNM1, KNMC, SM, SN, &
      GH1, GHC, ROOTDG

   ROOTDG = SQRT(DEP/GRAV)

   SM = SIG2 - SIG1
   SN = SIG2

   KM = K3 * SIGN(1.,SM)
   KN = K2

   KDM = KM * DEP
   KDN = KN * DEP

   DM = ROOTDG * SM
   DN = ROOTDG * SN

   DM2 = DM * DM
   DN2 = DN * DN

   DD = DN - DM

   FAC1 = KDN * KDM
   FACC = FAC1 * COSNM

   FACA = KN*KN + KM*KM
   FACB = 2.*KN*KM

   KNM1 = SQRT(FACA - FACB)
   KNMC = SQRT(FACA - FACB*COSNM)

   A = KNM1*DEP
   IF ( A.GT.6 ) THEN
      KH1 = A
   ELSE
      A  = A*A
      KH1 = A/(1.+A/(3.+A/(5.+A/(7.+A/(9.+A/11.)))))
   ENDIF

   A = KNMC*DEP
   IF ( A.GT.6 ) THEN
      KHC = A
   ELSE
      A  = A*A
      KHC = A/(1.+A/(3.+A/(5.+A/(7.+A/(9.+A/11.)))))
   ENDIF

   A = DD * DD

   IF ( A.NE.KH1 .AND. A.NE.KHC ) THEN
      B  = DM2 * DN2
      C  = DM  * DN * (DM2 + DN2) - B
      D  = 2. * A
      E  = DD * ( DM*(KDN*KDN - DN2*DN2) - DN*(KDM*KDM - DM2*DM2) ) + &
         B*D

      GH1 = ( E + D * FAC1 ) / (A - KH1)
      GHC = ( E + D * FACC ) / (A - KHC)

      SANDN = (GHC - FACC + C) / (GH1 - FAC1 + C)
   ELSE
      SANDN = 0.
   ENDIF

   RETURN
end function SANDN

end subroutine SWDNCTA

!****************************************************************

SUBROUTINE SWFTIM (AC2, SPCSIG, IMATRA, IMATDA, REDC0, REDC1, WINDOW, PLTRI, URSELL, BIPHAS, TRIADS, IGP, TESTFL, IPTST, STORE_REDS)

!****************************************************************

   USE swan_service_interfaces, ONLY: STRACE
   USE swan_diagnostics_level
   USE swan_physics_selection
   USE swan_computational_grid
   USE swan_spectral_grid
   USE swan_math_constants
   USE swan_test_output

   IMPLICIT NONE(TYPE, EXTERNAL)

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
!     42.15: Marcel Zijlema
!
!  1. Updates
!
!     42.15, May 2024: New subroutine
!
!  2. Purpose
!
!     Computes triad source term by means of the full triad
!     interaction model (FTIM) with the parametrized bispectrum
!
!  3. Method
!
!     The spatial evolution equation for energy density is
!     expressed in terms of the full integration of the
!     imaginary part of the parametrized bispectrum
!
!     The integration over the entire frequency space is splitted
!     into the sum interaction and the difference interaction
!
!     The parametrization of the bispectrum is related either
!     to the quasi-normal closure with parametrized biphase or
!     the closure hypothesis of Holloway (1980) using a
!     parameter that represents the broadness of the resonance
!     condition
!
!     Both closures express the fourth-order moments of wave
!     energy distribution in terms of the second-order ones
!
!     Only collinear interactions are included
!
!     The consistent collinear approximation (CCA) of
!     Salmon et al (2016) is applied
!
!  4. Argument variables
!
!     AC2         action density
!     BIPHAS      parameterized biphase of the spectrum
!     IGP         grid address of the point being computed
!                 (KCGRD(1) in upstream)
!     IMATDA      main diagonal of the linear system
!     IMATRA      right-hand side of system of equations
!     PLTRI       triad contribution in TEST points
!     QTL1        frequency-dependent interpolation factors
!     QTL2        frequency-dependent scaling factors
!     REDC0       explicit part of energy redistribution for output purposes
!     REDC1       implicit part of energy redistribution for output purposes
!     SPCSIG      relative frequencies in computational domain in sigma-space
!     URSELL      Ursell number
!     WINDOW      spectral window of the grid point: the minimum and
!                 maximum counter in directional space (IDCMIN, IDCMAX),
!                 the minimum and maximum direction that is propagated
!                 within a sweep (IDDLOW, IDDTOP) and the maximum
!                 frequency counter in a sweep (ISSTOP)

!     TESTFL : whether the grid point is a test point
!     IPTST  : sequence number of that test point
   LOGICAL, INTENT(IN) :: TESTFL
   LOGICAL, INTENT(IN), OPTIONAL :: STORE_REDS
   INTEGER, INTENT(IN) :: IPTST
   TYPE(spectral_window_t) :: WINDOW
   TYPE(triad_state_t), INTENT(IN) :: TRIADS
   INTEGER, INTENT(IN) :: IGP

   REAL :: AC2(MDC,MSC,MCGRD)
   REAL :: IMATDA(MDC,MSC), IMATRA(MDC,MSC)
   REAL :: SPCSIG(MSC)
   REAL :: PLTRI(MDC,MSC,NPTST)
   REAL :: URSELL(MCGRD)
   REAL :: BIPHAS(MCGRD)
   REAL :: REDC0 (MDC,MSC,MREDS)
   REAL :: REDC1 (MDC,MSC,MREDS)

   INTEGER, SAVE :: IENT = 0
   INTEGER II, J
   INTEGER ID, ID1, ID2, IDD, IDDUM, IDW, IM, IP, IPM, IS, M, K, ND
   REAL    BIPH, E0, ED0, EDM, EDPM, EM, EPM, FT, &
      PWDTH, SIGPI, SINBPH, STRI, W0, WIS, WM, WPM
   REAL    CC1, CC2, CC3, EE1, EE2, EE3, W1M, APM, WM_COL, INV_SIGPI, DTERM
   LOGICAL :: KEEP_REDS

   IF (LTRACE) CALL STRACE (IENT,'SWFTIM')

   IF ( URSELL(IGP).LT.PTRIAD(5) ) RETURN

   KEEP_REDS = .TRUE.
   IF (PRESENT(STORE_REDS)) KEEP_REDS = STORE_REDS

   BIPH = BIPHAS(IGP)

!     --- determine sine of biphase, if required

   IF ( ITRIAD.EQ.2 ) THEN
      SINBPH = 1.
   ELSE IF ( ITRIAD.EQ.3 ) THEN
      SINBPH = SIN(-BIPH)
   ELSE
      SINBPH = 0.
   ENDIF

!     --- determine directional range for CCA integration

   IF ( PTRIAD(8).NE.-1. ) THEN
      PWDTH = PTRIAD(8) * PI/180.
      IDW = NINT(PWDTH/(2.*DDIR))
   ELSE
!        full directional integration
      IDW = -1
   ENDIF

   ND = WINDOW%IDDTOP - WINDOW%IDDLOW + 1
   IF ( ND.LE.0 .OR. WINDOW%ISSTOP.LE.0 ) RETURN

   ASSOCIATE(FPACK => TRIADS%ftim_packed, FIPM => TRIADS%ftim_ipm, &
      FWIS => TRIADS%ftim_wis, FW1M => TRIADS%ftim_w1m, &
      FSUM_CUT => TRIADS%ftim_sum_cut, FDIF_CUT => TRIADS%ftim_dif_cut)

!     Fast path for full-circle directional integration (IDW == -1, default
!     for SPB and FTIM): ED depends only on frequency, so the sum and
!     difference integrals reduce to a branchless sequential scan of the
!     packed per-point coefficients followed by a contiguous SIMD pass over
!     the active directions.
      IF ( IDW.EQ.-1 .AND. ND.LE.64 .AND. MSC.LE.64 .AND. MDC.LE.256 ) THEN
         BLOCK
            INTEGER :: ID_LIST(64), K_OF_ID(256), P_OFF, SCUT, DCUT
            INTEGER :: ID_LO, ID_HI, NSEG, ISEG, SEG_LO(2), SEG_HI(2)
            REAL :: ED_S(64), W_COL(64), STRI_K(64), E_ALL_S(64, 64)
            REAL :: SIG2P, E_SUM, WIP, C1, C2, C3, GAIN, LOSS

            K_OF_ID(1:MDC) = 0
            DO K = 1, ND
               ID = MOD ( WINDOW%IDDLOW + K - 2 + MDC , MDC ) + 1
               ID_LIST(K) = ID
               K_OF_ID(ID) = K
            END DO

            DO IP = 1, MSC
               SIG2P = 2. * PI * SPCSIG(IP)
               E_SUM = 0.
               !$OMP SIMD REDUCTION(+:E_SUM)
               DO ID = 1, MDC
                  E_SUM = E_SUM + AC2(ID, IP, IGP)
               END DO
               ED_S(IP) = E_SUM * SIG2P * DDIR
               DO K = 1, ND
                  E_ALL_S(K, IP) = AC2(ID_LIST(K), IP, IGP) * SIG2P
               END DO
            END DO

            J = 0
            P_OFF = 1
            DO IP = 1, WINDOW%ISSTOP
               W_COL(1:MSC) = 0.
               ED0  = ED_S(IP)
               WIP  = 0.
               SCUT = FSUM_CUT(IP)
               DCUT = FDIF_CUT(IP)

!              sum active pairs (W0 - WM > SPCSIG(1)): 3 pre-multiplied coefs
               DO IM = 1, SCUT
                  J    = J + 1
                  C1   = FPACK(P_OFF,     IGP)
                  C2   = FPACK(P_OFF + 1, IGP)
                  C3   = FPACK(P_OFF + 2, IGP)
                  P_OFF = P_OFF + 3
                  EDM  = ED_S(IM)
                  WIS  = FWIS(J)
                  W1M  = FW1M(J)
                  IPM  = FIPM(J)
                  EDPM = W1M * ED_S(IPM) + WIS * ED_S(IPM + 1)
                  WIP          = WIP          + (-C2*EDPM - C3*EDM)
                  W_COL(IM)    = W_COL(IM)    + ( C1*EDPM - C3*ED0)
                  APM          = (C1*EDM - C2*ED0)
                  W_COL(IPM)   = W_COL(IPM)   + APM * W1M
                  W_COL(IPM+1) = W_COL(IPM+1) + APM * WIS
               END DO
!              sum tail pairs (W0 - WM <= SPCSIG(1)): 1 pre-multiplied coef
               DO IM = SCUT + 1, IP - 1
                  J  = J + 1
                  C3 = FPACK(P_OFF, IGP)
                  P_OFF = P_OFF + 1
                  WIP       = WIP       - C3 * ED_S(IM)
                  W_COL(IM) = W_COL(IM) - C3 * ED0
               END DO

!              difference active pairs (W0 + WM < SPCSIG(MSC)): 3 pre-multiplied coefs
               DO IM = 1, DCUT
                  J    = J + 1
                  C1   = FPACK(P_OFF,     IGP)
                  C2   = FPACK(P_OFF + 1, IGP)
                  C3   = FPACK(P_OFF + 2, IGP)
                  P_OFF = P_OFF + 3
                  EDM  = ED_S(IM)
                  WIS  = FWIS(J)
                  W1M  = FW1M(J)
                  IPM  = FIPM(J)
                  EDPM = W1M * ED_S(IPM) + WIS * ED_S(IPM + 1)
                  WIP          = WIP          + ( C1*EDM - C2*EDPM)
                  W_COL(IM)    = W_COL(IM)    + ( C1*ED0 - C3*EDPM)
                  APM          = (-C2*ED0 - C3*EDM)
                  W_COL(IPM)   = W_COL(IPM)   + APM * W1M
                  W_COL(IPM+1) = W_COL(IPM+1) + APM * WIS
               END DO
!              difference tail pairs (W0 + WM >= SPCSIG(MSC)): 1 pre-multiplied coef
               DO IM = DCUT + 1, MSC
                  J  = J + 1
                  C1 = FPACK(P_OFF, IGP)
                  P_OFF = P_OFF + 1
                  WIP       = WIP       + C1 * ED_S(IM)
                  W_COL(IM) = W_COL(IM) + C1 * ED0
               END DO
               W_COL(IP) = W_COL(IP) + WIP

               IF ( SINBPH.NE.1. ) THEN
                  !$OMP SIMD
                  DO M = 1, MSC
                     W_COL(M) = W_COL(M) * SINBPH
                  END DO
               END IF

               STRI_K(1:ND) = 0.
               DO M = 1, MSC
                  WM_COL = W_COL(M)
                  IF ( WM_COL.NE.0. ) THEN
                     !$OMP SIMD
                     DO K = 1, ND
                        STRI_K(K) = STRI_K(K) + WM_COL * E_ALL_S(K, M)
                     END DO
                  END IF
               END DO

               SIGPI     = SPCSIG(IP) * 2. * PI
               INV_SIGPI = 1. / SIGPI
               IF (.NOT.TESTFL .AND. .NOT.KEEP_REDS) THEN
                  ID_LO = WINDOW%IDCMIN(IP)
                  ID_HI = WINDOW%IDCMAX(IP)
                  IF (ID_LO.LE.ID_HI) THEN
                     IF (ID_LO.LT.1) THEN
                        NSEG = 2
                        SEG_LO(1) = ID_LO + MDC; SEG_HI(1) = MDC
                        SEG_LO(2) = 1;           SEG_HI(2) = ID_HI
                     ELSE IF (ID_HI.GT.MDC) THEN
                        NSEG = 2
                        SEG_LO(1) = ID_LO;       SEG_HI(1) = MDC
                        SEG_LO(2) = 1;           SEG_HI(2) = ID_HI - MDC
                     ELSE
                        NSEG = 1
                        SEG_LO(1) = ID_LO;       SEG_HI(1) = ID_HI
                     END IF
                     DO ISEG = 1, NSEG
                        !$OMP SIMD PRIVATE(K, STRI, GAIN, LOSS)
                        DO ID = SEG_LO(ISEG), SEG_HI(ISEG)
                           K = K_OF_ID(ID)
                           IF (K.GT.0) THEN
                              STRI = STRI_K(K)
                              GAIN = IMATRA(ID, IP) + STRI * INV_SIGPI
                              LOSS = IMATDA(ID, IP) - STRI / MAX(1.E-18, AC2(ID, IP, IGP) * SIGPI)
                              IMATRA(ID, IP) = MERGE(GAIN, IMATRA(ID, IP), STRI.GT.0.)
                              IMATDA(ID, IP) = MERGE(IMATDA(ID, IP), LOSS, STRI.GT.0.)
                           END IF
                        END DO
                     END DO
                  END IF
               ELSE
                  DO IDDUM = WINDOW%IDCMIN(IP), WINDOW%IDCMAX(IP)
                     ID = IDDUM
                     IF (ID.LT.1) ID = ID + MDC
                     IF (ID.GT.MDC) ID = ID - MDC
                     K = K_OF_ID(ID)
                     IF (K.EQ.0) CYCLE
                     STRI = STRI_K(K)
                     IF (TESTFL) PLTRI(ID, IP, IPTST) = STRI * INV_SIGPI
                     IF (STRI.GT.0.) THEN
                        DTERM = STRI * INV_SIGPI
                        IMATRA(ID, IP) = IMATRA(ID, IP) + DTERM
                        IF (KEEP_REDS) REDC0(ID, IP, 2) = REDC0(ID, IP, 2) + DTERM
                     ELSE
                        DTERM = STRI / MAX(1.E-18, AC2(ID, IP, IGP) * SIGPI)
                        IMATDA(ID, IP) = IMATDA(ID, IP) - DTERM
                        IF (KEEP_REDS) REDC1(ID, IP, 2) = REDC1(ID, IP, 2) + DTERM
                     END IF
                  END DO
               END IF
            END DO
         END BLOCK
         RETURN
      END IF

!     General fallback (finite directional integration width IDW /= -1 or
!     spectral grid larger than stack fast path).
      BLOCK
         INTEGER, ALLOCATABLE :: ID_LIST(:), K_OF_ID(:)
         REAL, ALLOCATABLE :: ED_G(:), E_ALL_G(:,:), ED_ALL_G(:,:), STRI_T(:,:)
         INTEGER :: P_OFF, SCUT, DCUT
         REAL :: C1, C2, C3

         ALLOCATE(ID_LIST(ND), K_OF_ID(MDC), ED_G(MSC), &
            E_ALL_G(ND, MSC), ED_ALL_G(ND, MSC), STRI_T(ND, WINDOW%ISSTOP))
         K_OF_ID = 0

         IF ( IDW.EQ.-1 ) THEN
            DO IP = 1, MSC
               ED_G(IP) = SUM(AC2(:, IP, IGP)) * 2. * PI * SPCSIG(IP) * DDIR
            END DO
         END IF

         DO K = 1, ND
            II = WINDOW%IDDLOW + K - 1
            ID = MOD ( II - 1 + MDC , MDC ) + 1
            ID_LIST(K)  = ID
            K_OF_ID(ID) = K
            DO IP = 1, MSC
               E_ALL_G(K, IP) = AC2(ID, IP, IGP) * 2. * PI * SPCSIG(IP)
            END DO
            IF ( IDW.NE.-1 ) THEN
               ID1 = II - IDW
               ID2 = II + IDW
               IF ( .NOT.FULCIR ) THEN
                  ID1 = MAX(ID1, 1)
                  ID2 = MIN(ID2, MDC)
               END IF
               ED_G(:) = 0.
               DO IDDUM = ID1, ID2
                  IDD = MOD( IDDUM - 1 + MDC , MDC ) + 1
                  ED_G(:) = ED_G(:) + AC2(IDD, :, IGP)
               END DO
               ED_G(:) = ED_G(:) * 2. * PI * SPCSIG(:)
               IF ( IDW.NE.0 ) ED_G = ED_G * DDIR
            END IF
            DO IP = 1, MSC
               ED_ALL_G(K, IP) = ED_G(IP)
            END DO
         END DO

         STRI_T = 0.
         J = 0
         P_OFF = 1

         DO IP = 1, WINDOW%ISSTOP
            SCUT = FSUM_CUT(IP)
            DCUT = FDIF_CUT(IP)

            DO IM = 1, SCUT
               J    = J + 1
               C1   = FPACK(P_OFF,     IGP)
               C2   = FPACK(P_OFF + 1, IGP)
               C3   = FPACK(P_OFF + 2, IGP)
               P_OFF = P_OFF + 3
               WIS  = FWIS(J)
               W1M  = FW1M(J)
               IPM  = FIPM(J)
               !$OMP SIMD PRIVATE(E0, ED0, EM, EDM, EPM, EDPM, EE1, EE2, EE3)
               DO K = 1, ND
                  E0   = E_ALL_G(K, IP)
                  ED0  = ED_ALL_G(K, IP)
                  EM   = E_ALL_G(K, IM)
                  EDM  = ED_ALL_G(K, IM)
                  EPM  = W1M * E_ALL_G(K, IPM)  + WIS * E_ALL_G(K, IPM + 1)
                  EDPM = W1M * ED_ALL_G(K, IPM) + WIS * ED_ALL_G(K, IPM + 1)
                  EE1  = EM*EDPM + EDM*EPM
                  EE2  = E0*EDPM + ED0*EPM
                  EE3  = EM*ED0  + EDM*E0
                  STRI_T(K, IP) = STRI_T(K, IP) + (C1*EE1 - C2*EE2 - C3*EE3)
               END DO
            END DO
            DO IM = SCUT + 1, IP - 1
               J  = J + 1
               C3 = FPACK(P_OFF, IGP)
               P_OFF = P_OFF + 1
               !$OMP SIMD PRIVATE(E0, ED0, EM, EDM, EE3)
               DO K = 1, ND
                  E0   = E_ALL_G(K, IP)
                  ED0  = ED_ALL_G(K, IP)
                  EM   = E_ALL_G(K, IM)
                  EDM  = ED_ALL_G(K, IM)
                  EE3  = EM*ED0 + EDM*E0
                  STRI_T(K, IP) = STRI_T(K, IP) - C3 * EE3
               END DO
            END DO

            DO IM = 1, DCUT
               J    = J + 1
               C1   = FPACK(P_OFF,     IGP)
               C2   = FPACK(P_OFF + 1, IGP)
               C3   = FPACK(P_OFF + 2, IGP)
               P_OFF = P_OFF + 3
               WIS  = FWIS(J)
               W1M  = FW1M(J)
               IPM  = FIPM(J)
               !$OMP SIMD PRIVATE(E0, ED0, EM, EDM, EPM, EDPM, EE1, EE2, EE3)
               DO K = 1, ND
                  E0   = E_ALL_G(K, IP)
                  ED0  = ED_ALL_G(K, IP)
                  EM   = E_ALL_G(K, IM)
                  EDM  = ED_ALL_G(K, IM)
                  EPM  = W1M * E_ALL_G(K, IPM)  + WIS * E_ALL_G(K, IPM + 1)
                  EDPM = W1M * ED_ALL_G(K, IPM) + WIS * ED_ALL_G(K, IPM + 1)
                  EE1  = EM*ED0  + EDM*E0
                  EE2  = E0*EDPM + ED0*EPM
                  EE3  = EM*EDPM + EDM*EPM
                  STRI_T(K, IP) = STRI_T(K, IP) + (C1*EE1 - C2*EE2 - C3*EE3)
               END DO
            END DO
            DO IM = DCUT + 1, MSC
               J  = J + 1
               C1 = FPACK(P_OFF, IGP)
               P_OFF = P_OFF + 1
               !$OMP SIMD PRIVATE(E0, ED0, EM, EDM, EE1)
               DO K = 1, ND
                  E0   = E_ALL_G(K, IP)
                  ED0  = ED_ALL_G(K, IP)
                  EM   = E_ALL_G(K, IM)
                  EDM  = ED_ALL_G(K, IM)
                  EE1  = EM*ED0 + EDM*E0
                  STRI_T(K, IP) = STRI_T(K, IP) + C1 * EE1
               END DO
            END DO
         END DO

         DO IS = 1, WINDOW%ISSTOP
            SIGPI     = SPCSIG(IS) * 2. * PI
            INV_SIGPI = 1. / SIGPI
            DO IDDUM = WINDOW%IDCMIN(IS), WINDOW%IDCMAX(IS)
               ID = IDDUM
               IF (ID.LT.1) ID = ID + MDC
               IF (ID.GT.MDC) ID = ID - MDC
               K = K_OF_ID(ID)
               IF (K.EQ.0) CYCLE
               STRI = STRI_T(K, IS) * SINBPH
               IF (TESTFL) PLTRI(ID, IS, IPTST) = STRI * INV_SIGPI
               IF (STRI.GT.0.) THEN
                  DTERM = STRI * INV_SIGPI
                  IMATRA(ID, IS) = IMATRA(ID, IS) + DTERM
                  IF (KEEP_REDS) REDC0(ID, IS, 2) = REDC0(ID, IS, 2) + DTERM
               ELSE
                  DTERM = STRI / MAX(1.E-18, AC2(ID, IS, IGP) * SIGPI)
                  IMATDA(ID, IS) = IMATDA(ID, IS) - DTERM
                  IF (KEEP_REDS) REDC1(ID, IS, 2) = REDC1(ID, IS, 2) + DTERM
               END IF
            END DO
         END DO

         DEALLOCATE(ID_LIST, K_OF_ID, ED_G, E_ALL_G, ED_ALL_G, STRI_T)
      END BLOCK
   END ASSOCIATE

   RETURN
end subroutine SWFTIM

!****************************************************************

SUBROUTINE PEREXC ( DELL, DEP2, AC2, SPCSIG, RDX, RDY, BOTLV, IGP, &
   KGRD2, KGRD3 )

!****************************************************************

   USE swan_service_interfaces, ONLY: STRACE
   USE swan_wave_physics, ONLY: KSCIP1
   USE swan_diagnostics_level
   USE swan_computational_grid
   USE swan_spectral_grid
   USE swan_math_constants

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
!     41.97: Marcel Zijlema
!
!  1. Updates
!
!     41.97, Sep. 22: New subroutine
!
!  2. Purpose
!
!     Computes ratio of distance of maximum wave run to the coast
!     to the spatial period of energy exchange between first and
!     second harmonics
!
!  3. Method
!
!     See Saprykina et al., 2017, Oceanology, vol. 57, 253-264
!
!  4. Argument variables
!
!     IGP     : grid address of the point being computed (KCGRD(1) in
!               upstream)
!     KGRD2   : index in the computational grid of the neighbouring point
!               in x-direction (second point of the stencil)
!     KGRD3   : index in the computational grid of the neighbouring point
!               in y-direction (third point of the stencil)

   INTEGER, INTENT(IN) :: IGP, KGRD2, KGRD3
   REAL, INTENT(IN)  :: AC2(MDC,MSC,MCGRD) ! action densities
   REAL, INTENT(IN)  :: BOTLV(MCGRD) ! bottom levels
   REAL, INTENT(OUT) :: DELL ! delta l expressing the
   ! ratio related to periodi
   ! energy exchange
   REAL, INTENT(IN)  :: DEP2(MCGRD) ! depths at grid points
!  RDX/RDY assumed-size: reached from the unstructured path with a 2-element
!  array; only RDX(1:2) is ever read. See the SWTRCF note in swanser.
   REAL, INTENT(IN)  :: RDX(*), & ! geometric coeffs for
      RDY(*) ! spatial derivatives
   REAL, INTENT(IN)  :: SPCSIG(MSC) ! relative frequencies

!  6. Local variables

   INTEGER, SAVE :: IENT = 0
   INTEGER ID, IS, ISPK
   REAL    DEP, DDDS, DDDX, DDDY, EMAX, ETD, &
      K1, K2, LB, SIG1, SIG2
   REAL    CGA(1), KA(1), NA(1), NDA(1), SIGA(1)

! 13. Source text

   IF (LTRACE) CALL STRACE (IENT,'PEREXC')

!     --- determine local depth

   DEP = DEP2(IGP)

!     --- calculate peak frequency

   EMAX = 0.
   ISPK = -1
   DO IS = 1, MSC
      ETD = 0.
      DO ID = 1, MDC
         ETD = ETD + SPCSIG(IS)*AC2(ID,IS,IGP)*DDIR
      ENDDO
      IF ( ETD.GT.EMAX ) THEN
         EMAX = ETD
         ISPK = IS
      ENDIF
   ENDDO

!     --- calculate wave numbers of first and second harmonics

   IF ( ISPK.GT.0 ) THEN
!        first harmonic
      SIG1 = SPCSIG(ISPK)
      SIGA(1) = SIG1
      CALL KSCIP1 (1, SIGA, DEP, KA, CGA, NA, NDA)
      K1 = KA(1)
!        second harmonic
      SIG2 = 2.*SPCSIG(ISPK)
      SIGA(1) = SIG2
      CALL KSCIP1 (1, SIGA, DEP, KA, CGA, NA, NDA)
      K2 = KA(1)
   ELSE
      K1 = 1.
      K2 = 2.*K1 + 1.E-8
   ENDIF

!     --- compute detuning length due to mismatch between
!         first and second harmonics

   LB = MAX ( 1.E-8, PI2 / (K2 - 2.*K1) )

!     --- determine absolute bottom slope

   DDDX =  RDX(1) * (BOTLV(IGP) - BOTLV(KGRD2)) &
      + RDX(2) * (BOTLV(IGP) - BOTLV(KGRD3))
   DDDY =  RDY(1) * (BOTLV(IGP) - BOTLV(KGRD2)) &
      + RDY(2) * (BOTLV(IGP) - BOTLV(KGRD3))

   DDDS = -1. * ( DDDX + DDDY )
   DDDS = MAX( 1.E-8, ABS(DDDS) )

!     --- compute delta l

   DELL = ( DEP / DDDS ) / LB

   RETURN
end subroutine PEREXC
!****************************************************************

SUBROUTINE SWBIDW( BIP, AC2, SPCSIG, RDX, RDY, BOTLV, ECOS, ESIN, IGP, &
   KGRD2, KGRD3 )

!****************************************************************

   USE swan_service_interfaces, ONLY: STRACE
   USE swan_diagnostics_level
   USE swan_computational_grid
   USE swan_spectral_grid
   USE swan_math_constants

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
!     41.97: Floris de Wit, Ad Reniers
!
!  1. Updates
!
!     41.97, November 2022: New subroutine
!
!  2. Purpose
!
!     Computes the biphase based on the parametrization of De Wit (2022)
!
!  3. Method
!
!     The local biphase is computed by means of the lookup tables of
!     the bed slope and the peak period
!
!     The lookup tables are derived on the basis of Figure 4.8 of
!     De Wit, 2022, PhD thesis, Delft University of Technology
!
!     Note that the computed biphase is not scaled with the Ursell
!     number (see routine SINTGRL)
!
!  4. Argument variables
!
!     IGP     : grid address of the point being computed (KCGRD(1) in
!               upstream)
!     KGRD2   : index in the computational grid of the neighbouring point
!               in x-direction (second point of the stencil)
!     KGRD3   : index in the computational grid of the neighbouring point
!               in y-direction (third point of the stencil)

   INTEGER, INTENT(IN) :: IGP, KGRD2, KGRD3
   REAL, INTENT(IN)  :: AC2(MDC,MSC,MCGRD) ! action densities
   REAL, INTENT(OUT) :: BIP ! unscaled biphase
   REAL, INTENT(IN)  :: BOTLV(MCGRD) ! bottom levels
   REAL, INTENT(IN)  :: ECOS(MDC), ESIN(MDC) ! cos/sin of spectral dirs
!  RDX/RDY assumed-size: reached from the unstructured path with a 2-element
!  array; only RDX(1:2) is ever read. See the SWTRCF note in swanser.
   REAL, INTENT(IN)  :: RDX(*), & ! geometric coeffs for
      RDY(*) ! spatial derivatives
   REAL, INTENT(IN)  :: SPCSIG(MSC) ! relative frequencies

!  5. Parameter variables
!
!     IDIM        number of interpolation nodes related to the bed slopes
!     JDIM        number of interpolation nodes related to the peak periods

   INTEGER, PARAMETER :: IDIM = 8
   INTEGER, PARAMETER :: JDIM = 5

!  6. Local variables
!
!     COSDIR    cosine of mean wave direction
!     DDDS      local bed slope in mean wave direction
!     DDDX      bed slope in x-direction
!     DDDY      bed slope in y-direction
!     EEX       x-component of integrated wave energy
!     EEY       y-component of integrated wave energy
!     EMAX      maximum energy in spectrum
!     ET        energy integrated over spectral freq or dir
!     ETOT      total wave energy
!     ID        loop counter over directions
!     IENT      number of entries
!     IK        index of closest given value in array of bed slopes
!     IS        loop counter over frequencies
!     ISPK      index peak frequency
!     JK        index of closest given value in array of peak periods
!     NDPER     lookup table containing wave period nodes
!     NDSLP     lookup table containing bed slope nodes
!     PLBIP     lookup table of parametrized biphase polynomials as
!               function of local bed slope and local peak period
!     POFF      offset value w.r.t. given value in array peak period
!     RSGN      sign of slope
!               = -1; slope is positive
!               = +1; slope is negative
!     SINDIR    sine of mean wave direction
!     SOFF      offset value w.r.t. given value in array bed slopes
!     TP        local peak period
!     WI1       first weight factor related to the bed slope
!     WI2       second weight factor related to the bed slope
!     WJ1       first weight factor related to the peak period
!     WJ2       second weight factor related to the peak period

   INTEGER, SAVE :: IENT = 0
   INTEGER ID, IS, ISPK
   INTEGER IK(1), JK(1)

   REAL    EEX, EEY, EMAX, ET, ETOT, COSDIR, SINDIR
   REAL    DDDX, DDDY, DDDS, RSGN, TP
   REAL, PARAMETER :: NDPER(JDIM) = [1., 6., 8., 10., 12.]
   REAL, PARAMETER :: NDSLP(IDIM) = [0., 0.001, 0.005, 0.01, 0.02, 0.05, 0.111, 0.5]
   REAL, PARAMETER :: PLBIP(IDIM,JDIM) = RESHAPE([ &
      0.,0.1,0.5,0.9,2. ,4. ,4. ,4. , &
      0.,0.1,0.4,0.8,1.5,4. ,4. ,4. , &
      0.,0.1,0.3,0.6,1.2,3.3,3.3,3.3, &
      0.,0.1,0.3,0.6,1.2,3.3,3.3,3.3, &
      0.,0.1,0.3,0.6,1.2,3.3,3.3,3.3], [IDIM, JDIM])
   REAL    POFF(JDIM)
   REAL    SOFF(IDIM)
   REAL    WI1, WI2, WJ1, WJ2

! 13. Source text

   IF (LTRACE) CALL STRACE (IENT,'SWBIDW')

!     --- initialize biphase

   BIP = 0.

!     --- first, calculate the mean wave direction ...

   EEX  = 0.
   EEY  = 0.
   ETOT = 0.
   DO ID = 1, MDC
      ET = 0.
      DO IS = 1, MSC
         ET = ET + SPCSIG(IS)**2 * AC2(ID,IS,IGP)
      ENDDO
      ETOT = ETOT + ET
      EEX  = EEX  + ET * ECOS(ID)
      EEY  = EEY  + ET * ESIN(ID)
   ENDDO

   IF ( ETOT.GT.0. ) THEN
      COSDIR = EEX / ETOT
      SINDIR = EEY / ETOT
   ELSE
!        if no wave direction found, return
      RETURN
   ENDIF

!     ... next, calculate bottom slope in mean wave direction

   DDDX =  RDX(1) * (BOTLV(IGP) - BOTLV(KGRD2)) &
      + RDX(2) * (BOTLV(IGP) - BOTLV(KGRD3))
   DDDY =  RDY(1) * (BOTLV(IGP) - BOTLV(KGRD2)) &
      + RDY(2) * (BOTLV(IGP) - BOTLV(KGRD3))

   DDDS = -1. * ( DDDX * COSDIR + DDDY * SINDIR )

!     --- determine sign of the local slope

   RSGN = SIGN(1.,-DDDS)
   DDDS = ABS(DDDS)

!     --- calculate peak period

   EMAX = 0.
   ISPK = -1
   DO IS = 1, MSC
      ET = 0.
      DO ID = 1, MDC
         ET = ET + SPCSIG(IS) * AC2(ID,IS,IGP)
      ENDDO
      IF ( ET.GT.EMAX ) THEN
         EMAX = ET
         ISPK = IS
      ENDIF
   ENDDO
   IF ( ISPK.GT.0 ) THEN
      TP = PI2 / SPCSIG(ISPK)
   ELSE
!        if no peak period found, return
      RETURN
   ENDIF

!     --- search for closest given values of bed slope and peak period

   SOFF = NDSLP - DDDS
   IK = MINLOC(SOFF, MASK=SOFF.GT.0.)

   POFF = NDPER - TP
   JK = MINLOC(POFF, MASK=POFF.GT.0.)

!     --- compute interpolation factors
!
!         The bounds are tested inclusively. MINLOC returns 0 for an all-false
!         mask, so a value sitting exactly on the last table node -- SOFF and
!         POFF are then nowhere strictly positive -- left IK(1) or JK(1) at
!         zero and the interpolation below indexed NDSLP(-1) and PLBIP(-1,.).
!         Exclusive tests let that value through: it is neither strictly
!         below the first node nor strictly above the last one. The inclusive
!         form changes no interpolated value, because the clamped weights are
!         exactly the ones the general expression yields on a node, and it
!         leaves the ELSE branch with NDSLP(1) < DDDS < NDSLP(IDIM), where the
!         mask provably has a true element and IK(1) is at least 2.
!
!         The lower test only selects the flat-bottom value -- DDDS is absolute and
!         NDSLP(1) is zero -- but it is kept symmetric with the upper one
!         rather than removed, since the table is data and may gain a negative
!         first node.

   IF ( DDDS.LE.NDSLP(1) ) THEN
      IK(1) = 2
      WI2   = 0.
   ELSE IF ( DDDS.GE.NDSLP(IDIM) ) THEN
      IK(1) = IDIM
      WI2   = 1.
   ELSE
      WI2 = (DDDS - NDSLP(IK(1)-1)) / (NDSLP(IK(1))-NDSLP(IK(1)-1))
   ENDIF
   WI1 = 1. - WI2

   IF ( TP.LE.NDPER(1) ) THEN
      JK(1) = 2
      WJ2   = 0.
   ELSE IF ( TP.GE.NDPER(JDIM) ) THEN
      JK(1) = JDIM
      WJ2   = 1.
   ELSE
      WJ2 = (TP - NDPER(JK(1)-1)) / (NDPER(JK(1))-NDPER(JK(1)-1))
   ENDIF
   WJ1 = 1. - WJ2

!     --- determine unscaled biphase based on linear interpolation

   BIP = WI1 * WJ1 * PLBIP(IK(1)-1,JK(1)-1) + &
      WI1 * WJ2 * PLBIP(IK(1)-1,JK(1)  ) + &
      WI2 * WJ1 * PLBIP(IK(1)  ,JK(1)-1) + &
      WI2 * WJ2 * PLBIP(IK(1)  ,JK(1)  )

!     --- sign of biphase is made consistent, i.e. negative for a
!         positive slope and vice versa

   BIP = RSGN * BIP * PI/6.

   RETURN
end subroutine SWBIDW

!****************************************************************

SUBROUTINE SWBIPM( BIPHAS, DEP2, HSIBC, BPHTMP )

!****************************************************************

   USE swan_service_interfaces, ONLY: STPNOW, STRACE
   USE swan_wave_physics, ONLY: KSCIP1
   USE swan_diagnostics_level
   USE swan_io_units
   USE swan_computational_grid_kind
   USE swan_physics_selection
   USE swan_physical_settings
   USE swan_computational_grid
   USE swan_spectral_grid
   USE swan_math_constants
   USE M_GENARR
   USE M_PARALL
   USE swan_global_grid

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
!     41.97: Ad Reniers, Marcel Zijlema
!
!  1. Updates
!
!     41.97, November 2022: New subroutine
!
!  2. Purpose
!
!     Spatially averages the De Wit's biphase
!
!  4. Argument variables
!
!     BPHTMP  : biphase of De Wit (2022) per grid point before it is
!               spatially averaged, stored by SINTGRL (in upstream the
!               module array BPHTMP of M_SNL3)

   REAL   , INTENT(OUT) :: BIPHAS(MCGRD)
   REAL   , INTENT(IN)  :: DEP2(MCGRD)
   REAL   , INTENT(IN)  :: HSIBC(MCGRD)
   REAL   , INTENT(IN)  :: BPHTMP(:)

!  6. Local variables

   INTEGER, SAVE :: IENT = 0
   INTEGER :: I, J, K, ID, IS, IE, JS, JE, MLX, MLY
   INTEGER :: IX, IY, IX1, IX2, IY1, IY2, IXI, IYJ, IND, INDL, ISPK

   REAL    :: DXA, DYA, DEPLOC, EMAX, ET, KW, LW
   REAL    :: SIGMA(1), KWAVE(1)
   REAL    :: LPAR, BETA

! 13. Source text

   IF (LTRACE) CALL STRACE (IENT,'SWBIPM')

   LPAR = PTRIAD(9)

!     --- peak wave length at boundary
   K  = 0
   KW = 0.
   IF (LPAR.NE.0.) THEN
      DO IY = MYC, 1, -1
         DO IX = 1, MXC
            IND = KGRPNT(IX,IY)
            IF ( HSIBC(IND).GT.1.E-25 ) THEN
               K = K + 1
               EMAX = 0.
               ISPK = -1
               DO IS = 1, MSC
                  ET = 0.
                  DO ID = 1, MDC
                     ET = ET + SPCSIG(IS) * AC2(ID,IS,IND)
                  ENDDO
                  IF ( ET.GT.EMAX ) THEN
                     EMAX = ET
                     ISPK = IS
                  ENDIF
               ENDDO
               IF ( ISPK.GT.0 ) THEN
                  SIGMA(1) = SPCSIG(ISPK)
               ELSE
                  SIGMA(1) = SPCSIG(1)
               ENDIF
               DEPLOC = DEP2(IND)
               IF ( DEPLOC.GT.DEPMIN ) THEN
                  CALL KSCIP1(1, SIGMA, DEPLOC, KWAVE)
               ELSE
                  KWAVE(1) = 0.
               ENDIF
               KW = KW + KWAVE(1)
            ENDIF
         ENDDO
      ENDDO
      ! perform global reductions in parallel run
      CALL SWREDUCE( K , 1, SWSUM )
      CALL SWREDUCE( KW, 1, SWSUM )
      IF ( STPNOW() ) RETURN
   ENDIF
   IF (K.GE.1) THEN
      KW = KW / FLOAT(K)
   ELSE
      KW   = 1.
      LPAR = 0. ! no smoothing...
   ENDIF

   LW = LPAR * PI2 / KW
   IF (ITEST.GE.80.AND.IAMMASTER) &
      WRITE(PRINTF,'(A,2F12.5)') 'SWBIPM: KWAVE, LW ',KW,LW

!     --- compute computational area for smoothing purposes
   IF (.NOT.ONED) THEN
!        --- first, estimate average step sizes
      IF (OPTG.EQ.1) THEN
!           rectilinear grid
         DXA = DX*COSPC**2 + DY*SINPC**2
         DYA = DX*SINPC**2 + DY*COSPC**2
      ELSEIF (OPTG.EQ.3) THEN
!           curvilinear grid
         DXA = (XCLEN+YCLEN)/FLOAT(MXCGL+MYCGL)
         DYA = DXA
      ELSE
         DXA = 1.
         DYA = 1.
      ENDIF
!        --- next, compute the number of step sizes per
!            peak wave length
      MLX = FLOOR(CEILING(LW/DXA/SQRT(2.))/2.)
      MLY = FLOOR(CEILING(LW/DYA/SQRT(2.))/2.)
      IF (LPAR.NE.0.) THEN
         MLX = MAX(MLX,1)
         MLY = MAX(MLY,1)
      ENDIF
   ELSE
      MLX = FLOOR(CEILING(LW/DX)/2.)
      IF (LPAR.NE.0.) MLX = MAX(MLX,1)
      MLY = 0
   ENDIF
   IF (ITEST.GE.80) &
      WRITE(PRINTF,'(A,2I4)') '       MLX, MLY = ',MLX, MLY
   IS = -MLX
   IE =  MLX
   JS = -MLY
   JE =  MLY

   IF (OPTG.NE.5) THEN
!        --- 2D smoothing of the De Wit's biphase around
!            each structured internal grid point
      IX1 = 1
      IF (.NOT.LMXF) IX1 = 1+IHALOX
      IX2 = MXC
      IF (.NOT.LMXL) IX2 = MXC-IHALOX
      IY1 = 1
      IF (.NOT.LMYF) IY1 = 1+IHALOY
      IY2 = MYC
      IF (.NOT.LMYL) IY2 = MYC-IHALOY
      DO IY = IY1, IY2
         DO IX = IX1, IX2
            IND = KGRPNT(IX,IY)
            IF ( IND.GT.1 ) THEN
               K = 0
               BETA = 0.
               DO J = JS, JE
                  DO I = IS, IE
                     K = K + 1
                     IXI = MIN(MAX(IX+I,IX1),IX2)
                     IYJ = MIN(MAX(IY+J,IY1),IY2)
                     INDL = KGRPNT(IXI,IYJ)
                     IF (INDL.GT.1) BETA = BETA + BPHTMP(INDL)
                  ENDDO
               ENDDO
!                 --- store the spatially filtered biphase for triads
               IF (K.GE.1) THEN
                  BIPHAS(IND) = BETA / FLOAT(K)
               ELSE
                  BIPHAS(IND) = BPHTMP(IND)
               ENDIF
            ENDIF
         ENDDO
      ENDDO
   ELSE
!        unstructered mesh: remain unfiltered
      BIPHAS = BPHTMP
   ENDIF

!     End of subroutine SWBIPM
   RETURN
end subroutine SWBIPM

end module swan_nonlinear_interactions
