!   This file contains subroutines for the Babanin physics according to Rogers et al (JTECH 2012)
!   based on work of Babanin, Young, Tsagareli, Ardhuin and others
MODULE SDSBABANIN
   USE swan_service_interfaces, ONLY: STRACE
   use swan_output_variables, only: UST
   use swan_spectral_grid, only: spectral_window_t, direction_segments
   use swan_budget_points, only: BUDGET_AT
   use swan_time, only: CHTIME
   IMPLICIT NONE(TYPE, EXTERNAL)

CONTAINS

SUBROUTINE CALC_SDS(NFREQ,EDENS,F,KDS,ANAR_IN,TESTFL,KWAVE,CG)

   USE swan_physics_selection, ONLY: A1SDS, A2SDS, P1SDS, P2SDS, UPWARDS
   USE swan_math_constants, ONLY: PI
   USE swan_math_constants

   ! REAL   A1SDS  : coefficient on T1
   ! REAL   A2SDS  : coefficient on T2
   ! REAL   P1SDS  : power on T1
   ! REAL   P2SDS  : power on T2
   ! P1SDS,P2SDS is the power on (F-Fth)/Fth or (F-Fth)/F which is part of
   ! how I formulate "X" given by Young and Babanin eq 27 :
   ! P1SDS: power on threshold exceedence in T1 (precise definition depends
   ! on whether using "U" vs "D" method)
   ! P2SDS: power on threshold exceedence in T2 (precise definition depends on
   ! whether using "U" vs "D" method)
   ! LOGICAL UPWARDS : true if concave up

   IMPLICIT NONE(TYPE, EXTERNAL)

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

   ! INPUT: EDENS(f), f, OUTPUT: calculate Kds(f) [Kds(f)=Sds(f)/EDENS(f)]
   ! EDENS is given wave spectrum m2/Hz
   ! f is frequency in Hz example: f=0.01:0.01:0.5
   ! @EDENS/@t=Sin+Snl+Sds
   !
   ! Kds=T1+T2
   !
   ! T1=a1*f*A*DEDENS
   !   (inherent breaking dissipation)
   ! T2=a2*cumsum(A*DEDENS)   an integration of A*DEDENS from fp to f
   !   (induced breaking dissipation)
   !
   ! A is directional narrowness, calculated in calling subroutine, but set
   !   to unity in this version
   !
   ! DEDENS=EDENS-EDENST
   ! EDENST=(2*g.^2)*((2*pi).^-4)*(f.^-5).*(A.^-1)*Bnt
   ! a1 and a2 are function of U/cp given by Babanin
   ! Bnt is an empirical coefficient related to the spectral density in the
   !   saturation range (Babanin et al 2007)
   !
   ! Purpose: to calculate the spectral dissipation Sds based on given wave
   !   spectrum
   ! References:
   ! 1) Babanin and Young ("WAVES" conf. 2005)
   ! 2) Young and Babanin (JPO 2006)
   ! 3) Babanin et al. (H/F conf. 2007), "Implementation of new ..."
   ! 4) WISE presentations by Rogers in 2009, 2010
   ! 5) Babanin et al. (JPO 2010,) paper re: Sds term
   ! 6) Tsagareli et al. (JPO 2010), paper re: Sin term
   ! 7) Rogers et al. (JTECH 2012)
   ! The code is "unified" insofar as depending on the setting of the
   !   logical "UPWARDS", one gets something similar to the method of :
   !   =true: Fabrice et al. (more similar to the early, nondirectional
   !      version of Fabrice's Sds published in a conference paper, as
   !      opposed to the Ardhuin et al. JPO 2010 directional Sds). With L=2
   !      and large exceedence, the dissipation will get very strong
   !     NDEDENS(is)=DEDENS(is)/EDENST(is)
   !   =false: Tsagareli, Babanin, Young. (but it differs from theirs
   !      insofar as our normalization for the cumulative term is more correct
   !      mathemetically, so we do not have to created a set of a1, b1 for each
   !      wave age...with the normalization used here, one calibration works
   !      for all  wave age values. Another improvement is in the exponent L :
   !      in the Tsagereli formula, the only dimensionally correct form of the
   !      equation is for L=1. This means that the normalized value is always
   !      less than 1, which means that using L=2 instead of L=1 will
   !      actually make the dissipation weaker (though since a1 a2 would need
   !      to be recalibrated, this relation is a bit more complicated)
   !
   ! Notes on calibration, last updated Sep 19 2013.
   ! Because these physics are "observation-based", and in Rogers et al (2012)
   !   we apply a number of rules and physical constraints based on
   !   observations, this means that the new physics are *less* tunable than
   !   prior source term packages, like KHH1984. This is a bit of a paradox,
   !   since we probably have more free parameters than KHH. Most important
   !   example, we can easily control SWH (total energy) but have little
   !   control over Tp, Tm02, Tm01, Tm-1,0
   ! Possibilities for calibrations are noted in the SWAN user's manual.
   !
   ! Further documentation with more up-to-date information than what you get
   !   from Rogers et al. (2012) :
   ! If you are inside the .navy.mil domain, see these wiki pages:
   ! https://www7320.nrlssc.navy.mil/Alvin/index.php/SWAN
   !   (especially the pages about * Babanin physics * Improvements * and
   !   * Suggested Settings * )
   ! If you are not inside the .navy.mil domain, you can ask us for
   !   this info: erick.rogers@nrlssc.navy.mil
   !
   ! Subroutine arguments:
   LOGICAL          , INTENT(IN)  ::  TESTFL
   ! TESTFL: true if output requested for this point (use sparingly, can result
   ! in large files)
   REAL             , INTENT(IN)  ::  EDENS(:) ! E(f) m2/Hz
   REAL             , INTENT(IN)  ::  F(:) ! frequency in Hz
   REAL             , INTENT(IN)  ::  ANAR_IN(:)
   ! ANAR_IN: directional narrowness as defined in Babanin publications
   ! (input value)
   INTEGER          , INTENT(IN)  ::  NFREQ ! # freqs
   REAL             , INTENT(IN)  ::  KWAVE(:,:) ! KWAVE(MSC,MICMAX)
   REAL             , INTENT(IN)  ::  CG(:,:) ! CG(MSC,MICMAX)
   REAL             , INTENT(OUT) ::  KDS(:) ! Kds(f)=Sds(f)/E(f)

   ! Local variables:
   ! note: automatic arrays (not allocatables); this routine is called for
   ! every grid point, so heap traffic must stay out of it
   REAL              ::  NDEDENS(NFREQ)
   ! NDEDENS(f)=DEDENS(f)/EDENST(f)
   REAL              ::  POW1(NFREQ) ! NDEDENS**P1SDS
   REAL              ::  ADF(NFREQ) ! NDEDENS**P2SDS (for T2 cumulative sum)
   REAL              ::  ASUM ! temporary variable for integration
   REAL              ::  BNT
   INTEGER           ::  IS ! counter
   REAL              ::  CTMP1, K_IS, EDENST_IS, DED_IS, ND_IS, X2, T1_IS

   ! ------- START SUBROUTINE -------------------------------------------------

   BNT = (0.035**2) ! Bnt value given by Babanin et al (2007)

   ! ANAR is fixed to 1.0 in this version (see Rogers et al. 2012 notes above),
   ! so we skip storing and multiplying by an array of ones.
   ! Compute threshold EDENST, excess DEDENS and normalized excess NDEDENS in
   ! one SIMD pass.
   CTMP1 = 2.0 * PI * BNT
   IF (UPWARDS) THEN
      !$OMP SIMD PRIVATE(K_IS, EDENST_IS, DED_IS)
      DO IS = 1, NFREQ
         K_IS = KWAVE(IS,1)
         EDENST_IS = CTMP1 / (CG(IS,1) * (K_IS * K_IS * K_IS))
         DED_IS = MAX(0.0, EDENS(IS) - EDENST_IS)
         NDEDENS(IS) = MAX(0.0, DED_IS / EDENST_IS)
      END DO
   ELSE
      !$OMP SIMD PRIVATE(K_IS, EDENST_IS, DED_IS)
      DO IS = 1, NFREQ
         K_IS = KWAVE(IS,1)
         EDENST_IS = CTMP1 / (CG(IS,1) * (K_IS * K_IS * K_IS))
         DED_IS = MAX(0.0, EDENS(IS) - EDENST_IS)
         NDEDENS(IS) = MERGE(MAX(0.0, DED_IS / MAX(EDENS(IS), 1.0E-30)), 0.0, EDENS(IS) .GT. 0.0)
      END DO
   END IF

   ! Evaluate NDEDENS**P1SDS. Standard ST6 uses small integer exponents (4.0 in
   ! Rogers et al. 2012 and Zieger et al. 2015), where explicit multiplication
   ! avoids general powf calls.
   IF (P1SDS .EQ. 4.0) THEN
      !$OMP SIMD PRIVATE(X2)
      DO IS = 1, NFREQ
         X2 = NDEDENS(IS) * NDEDENS(IS)
         POW1(IS) = X2 * X2
      END DO
   ELSE IF (P1SDS .EQ. 2.0) THEN
      !$OMP SIMD
      DO IS = 1, NFREQ
         POW1(IS) = NDEDENS(IS) * NDEDENS(IS)
      END DO
   ELSE IF (P1SDS .EQ. 1.0) THEN
      POW1(1:NFREQ) = NDEDENS(1:NFREQ)
   ELSE IF (P1SDS .EQ. 3.0) THEN
      !$OMP SIMD PRIVATE(ND_IS)
      DO IS = 1, NFREQ
         ND_IS = NDEDENS(IS)
         POW1(IS) = (ND_IS * ND_IS) * ND_IS
      END DO
   ELSE
      !$OMP SIMD
      DO IS = 1, NFREQ
         POW1(IS) = NDEDENS(IS)**P1SDS
      END DO
   END IF

   ! --------------------------------------------------------------------------
   !                      calculate T1 and cumulative T2
   ! --------------------------------------------------------------------------
   IF (A2SDS .GT. 0.) THEN
      ! Reuse POW1 directly when P2SDS == P1SDS (the standard ST6 setting);
      ! otherwise apply the same small-integer-power specialisation for P2SDS.
      IF (P2SDS .EQ. P1SDS) THEN
         ADF(1:NFREQ) = POW1(1:NFREQ)
      ELSE IF (P2SDS .EQ. 4.0) THEN
         !$OMP SIMD PRIVATE(X2)
         DO IS = 1, NFREQ
            X2 = NDEDENS(IS) * NDEDENS(IS)
            ADF(IS) = X2 * X2
         END DO
      ELSE IF (P2SDS .EQ. 2.0) THEN
         !$OMP SIMD
         DO IS = 1, NFREQ
            ADF(IS) = NDEDENS(IS) * NDEDENS(IS)
         END DO
      ELSE IF (P2SDS .EQ. 1.0) THEN
         ADF(1:NFREQ) = NDEDENS(1:NFREQ)
      ELSE IF (P2SDS .EQ. 3.0) THEN
         !$OMP SIMD PRIVATE(ND_IS)
         DO IS = 1, NFREQ
            ND_IS = NDEDENS(IS)
            ADF(IS) = (ND_IS * ND_IS) * ND_IS
         END DO
      ELSE
         !$OMP SIMD
         DO IS = 1, NFREQ
            ADF(IS) = NDEDENS(IS)**P2SDS
         END DO
      END IF

      ASUM = 0.0
      KDS(1) = MAX(0.0, A1SDS * F(1) * POW1(1))
      DO IS = 2, NFREQ
         ASUM = ASUM + 0.5 * (ADF(IS - 1) + ADF(IS)) * (F(IS) - F(IS - 1))
         T1_IS = MAX(0.0, A1SDS * F(IS) * POW1(IS))
         KDS(IS) = T1_IS + MAX(0.0, A2SDS * ASUM)
      END DO
   ELSE
      !$OMP SIMD
      DO IS = 1, NFREQ
         KDS(IS) = MAX(0.0, A1SDS * F(IS) * POW1(IS))
      END DO
   END IF

  ! (test output for NRL purposes)
!NRL    IF(TESTFL)THEN
!NRL       WRITE(411,*)CHTIME,' % CHTIME'
!NRL       WRITE(412,*)'% f(is),EDENS(is),EDENST(is),T1(is),T2(is)'
!NRL       DO  IS=1,NFREQ
!NRL          WRITE(412,"(5(1X,E11.5))") F(IS),EDENS(IS),EDENST(IS),T1(IS),T2(IS)
!NRL       END DO
!NRL
!NRL       ! calculate integrated T1 and T2 (for output purposes only)
!NRL
!NRL       ! Since we have already non-dimensionalized by using NDEDENS instead of
!NRL       !   DEDENS, we do it backwards: Sds=Kds*Edens.
!NRL       !   Note that in most cases, the calling routine will not use Sds.
!NRL       DO IS=1,NFREQ
!NRL          SDS(IS)=KDS(IS)*EDENS(IS)
!NRL          ST1(IS)=T1(IS)*EDENS(IS)
!NRL          ST2(IS)=T2(IS)*EDENS(IS)
!NRL       END DO
!NRL
!NRL       CALL INTEGRATE(ST1_INT,F,ST1,NFREQ)
!NRL       CALL INTEGRATE(ST2_INT,F,ST2,NFREQ)
!NRL       CALL INTEGRATE(SDS_INT,F,SDS,NFREQ)
!NRL
!NRL       ! calculate T1 and T2 at 3fp
!NRL       IMAX=MAXLOC(EDENS,1)
!NRL       FP=F(IMAX)
!NRL       FD=ABS(F-FP*3.0)
!NRL       I3FP=MINLOC(FD,1)
!NRL
!NRL       ! (POINT OUTPUT WRITE LOCATION 3)
!NRL       WRITE(*,"('integral of T1,T2,Sds = ',5(1X,E14.8))") &
!NRL          ST1_INT,ST2_INT,SDS_INT,ST1(I3FP),ST2(I3FP)
!NRL    ENDIF

END SUBROUTINE CALC_SDS

 !****************************************************************************
SUBROUTINE SWIND_DBYB ( SPCSIG,THETAW,KWAVE,SINA_LOC,HAS_SINA,TAUX_LIN,TAUY_LIN,MEMSINB, &
                        AC2,UFRIC,WIND10,SPCDIR,ANYWND,CG &
                       ,ZELEN,IGP,icmax, TESTFL, RDFSIN )
 !****************************************************************************

   USE swan_physics_selection
   USE swan_numerics
   USE swan_physical_settings
   USE swan_computational_grid
   USE swan_spectral_grid
   USE swan_math_constants
   USE swan_diagnostics_level
   USE swan_io_units
   USE swan_esmf_coupling_backend, ONLY: accumulate_exponential_wind_input, esmf_coupling_enabled

   IMPLICIT NONE(TYPE, EXTERNAL)
!     TESTFL : whether the grid point is a test point
   LOGICAL, INTENT(IN) :: TESTFL
!     RDFSIN : reduction factor per frequency for the wind input of the
!              thread that calls; computed here for this grid point and
!              left for SURF_ROUGH_ECMWF
   REAL, INTENT(INOUT) :: RDFSIN(MSC+100)
   INTEGER, INTENT(IN) :: IGP
!   Stencil width passed explicitly by SOURCE.
   INTEGER, INTENT(IN) :: icmax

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

   !  SUBROUTINE SWIND_DBYB follows the structure of SWIND3 of SWAN.
   !     As such, it contains features that are not general to all wave models.
   !     In particular, the quadrant sweeping creates special challenges that
   !     are not general.
   !
   !  0. Authors
   !
   !     W.E. Rogers, NRL 7320
   !
   !  1. Updates
   !
   !  2. PURPOSE
   !
   !     Computation of the source term for the wind input for a
   !     third generation wind growth model:
   !
   !     1)  Exponential input term, (Donelan et al. JPO 2006)
   !
   !  3. METHOD
   !
   !     Sin (s,d) =  B*E(s,d)
   !
   !  4. Argument variables
   !
   ! i   SPCDIR: (*,1); spectral directions (radians)
   !             (*,2); cosine of spectral directions
   !             (*,3); sine of spectral directions
   !             (*,4); cosine^2 of spectral directions
   !             (*,5); cosine*sine of spectral directions
   !             (*,6); sine^2 of spectral directions
   ! i   SPCSIG: Relative frequencies in computational domain in sigma-space
   !
   !        IS          Counter of relative frequency band
   !        ID          Counter of directional distribution
   !        MSC         Maximum counter of relative frequency
   !        MDC         Maximum counter of directional distribution
   !
   !        REALS:
   !        ---------
   !        THETAW      Mean direction of the relative wind vector
   !        UFRIC       Wind friction velocity
   !
   !        one and more dimensional arrays:
   !        ---------------------------------
   !        KWAVE     2D    Wavenumber
   !        PWIND     1D    Wind coefficients
   !        ANYWND    1D    Wind input for bin considered
   !
   !     5. SUBROUTINES CALLING
   !
   !        SOURCE
   !
   !     6. SUBROUTINES USED
   !
   !        calc_Lfactor
   !
   !     7. ERROR MESSAGES
   !
   !        ---
   !
   !     8. REMARKS
   !
   !   Here is what I had prior to Oct 4 2011:
   !   U10PROXY=28.0*UFRIC
   !
   !   U10=28U* implies a fixed Cd. In order for the model to scale with U*,
   !   we must use a fixed Cd to convert the Donelan formula from U10 to U*.
   !   If  we use a proper, realistic Cd to do this, then we are basically
   !   keeping the Donelan formula in terms of U10. The 28U* comes from Komen
   !   et al. (1984). The physical constraint, which is in terms of U*, make
   !   the resulting scaling behavior less obvious.
   !
   !   Updated Aug 9 2012: When the new logical variable "TRUE_U10" is true,
   !   SWAN uses U10 instead of 28Ustar in SWIND_DBYB.  Ustar is used only
   !   for the physical constraint in this case.
   !
   !   Updated Feb 7 2014: "28" in the formula U10PROXY=28*UFRIC is made a
   !   user-defined variable. Note that "28" corresponds to C10=1.28e-3,
   !   which one might see for U10~5 m/s (pertinent to Snyder measurements
   !   and therefore used by Komen et al. (1984)) whereas a typical Lake
   !   George / DBYB value is C10=1.41e-3 to 1.43e-3. So U10=26.5*Ustar,
   !   and the max value of Cd would give U10~23.5*Ustar. Or, if we go by
   !   wind speed, a typical U10 during AUSWEX was 11 m/s, so with Hwang Cd,
   !   that comes out to a factor of 24 to 25. Via numerical experiments, I
   !   have found that using a factor (which I call "WINDSCALING") smaller
   !   than 28, and recalibrating the model, gives a stronger tendency to
   !   overpredict high frequency energy (already a problem mentioned in
   !   Rogers et al. JTECH 2012). Using WINDSCALING>28 and recalibrating
   !   the model improves the problem with overprediction of high frequency
   !   energy, but unfortunately, is making our manipulation of the DBYB
   !   formula more severe (noting that if we want to use DBYB without
   !   manipulation, we should use the "TRUE_U10" setting). Using larger factor
   !   also tends to reduce waveheights during tropical cyclones, e.g.
   !   maximum SWH during my Ivan simulation at 42040 is reduced by ~60 cm,
   !   which is a slight improvement. Suprisingly, using the larger factor
   !   does not make the "tail reduction" physical constraint more active.
   !   This is because energy in the tail is reduced, so Sin in the tail is
   !   reduced, so "first guess" of tau_wave is not significantly increased.
   !
   !   To summarize, the two options are as follows:
   !       a) U10PROXY=WINDSCALING*USTAR (recommended)
   !          (default WINDSCALING=28)
   !       b) U10=U10 (activated by using "TRUE_U10" setting)
   !
   !   Additional remarks about the tendency to overpredict high frequency
   !   energy (particularly with WINDSCALING=28) :
   !   This is evidenced by tendency to underpredict Tm02 even when
   !   SWH is overpredicted (in simulations of windsea-only situations). It
   !   can also be seen in direct comparison of E(f), of course. Another clear
   !   indicator is the tendency of E/ET to exceed 5, for example at 0.3 Hz
   !   when U10~12 m/s (see my slides from NRL External Review July 2009).
   !   E/ET, according to Babanin and Soloviev (1998) should not exceed 5, and
   !   this tendency of the "real ocean" is confirmed from buoy analyses by
   !   DW in these slides. Using larger values of p1 p2 also improves the
   !   overprediction, but not much. For example changing [p1,p2] from [4,4]
   !   to [8,8] improves the problem less than changing WINDSCALING from 28
   !   32 (with recalibration). Essentially, the Sds is like a spring that pulls
   !   E(f) toward ET(f). The values a1 a2 p1 p2 control the tension in the
   !   spring. Going from 28 to 32 requires a recalibration, an increase in
   !   a1 a2, i.e. an increase in the tension of the spring. Changing [p1,p2]
   !   from [4,4] to [8,8] is another type of increase in the tension of the
   !   spring. Another piece of evidence of overprediction of high frequency
   !   energy: it can be shown that the slope of the high-frequency tail in
   !   the saturation region is between -4 and -5, where we expect it to be -5.
   !
   !   Notes on method of calculating AINV:
   !
   !    1) Using single point model, U10=12 m/s
   !      CIRCLE 36 0.0271 10.0 62
   !      GEN3 BABANIN 6.24E-7 8.74E-6 4.0 4.0 1.2 0.0000 UP VECTAU AGROW
   !
   !      Using Babanin AINV as before
   !      max(HSKn1),max(HSKn2),max(HS) =  2.29 ;  2.77 ;  2.55
   !
   !    2) Using        AINV=4.0112*((RMSDIR(IS)-0.2) ** (0.81)) ! ER FORMULA
   !      (used in swancom2 in 2009, but precise origin unknown)
   !      (tends to give a high estimate of AINV)
   !      max(HSKn1),max(HSKn2),max(HS) =  2.29 ;  2.77 ;  2.52
   !
   !    3) Using        AINV=(RMSDIR(IS)/0.38) ** (1.0/0.94) ;   ! DW FORMULA
   !      (used in swancom2 in 2009, but precise origin unknown)
   !      max(HSKn1),max(HSKn2),max(HS) =  2.29 ;  2.77 ;  2.60
   !
   !    4) Using       AINV=(RMSDIR(IS)*3.4)-0.25 ! eyeball from Kuik_vs_AINV.m
   !      max(HSKn1),max(HSKn2),max(HS) =  2.29 ;  2.77 ;  2.55
   !
   !    5) Using       AINV=(RMSDIR(IS)*3.5333)-0.34862 ! robustfit from
   !      Kuik_vs_AINV.m
   !      max(HSKn1),max(HSKn2),max(HS) =  2.29 ;  2.77 ;  2.55
   !
   !    6) Using        AINV=RMSDIR(IS)*2.51 ! from experiments with
   !      test_DSPR_normal_sigma.m
   !      (tends to give a low estimate of AINV)
   !      max(HSKn1),max(HSKn2),max(HS) =  2.29 ;  2.77 ;  2.63
   !
   !    10. SOURCE
   !
   !***********************************************************************
   !
   ! Subroutine arguments:
   REAL    SPCDIR(MDC,6)
   REAL    SPCSIG(MSC)
   REAL    THETAW, KWAVE(MSC,icmax)
   REAL, INTENT(IN) :: SINA_LOC(MDC,MSC), TAUX_LIN, TAUY_LIN
   LOGICAL, INTENT(IN) :: HAS_SINA
   REAL    MEMSINB(MDC,MSC,MCGRD)
   REAL    UFRIC ,AC2(MDC,MSC,MCGRD) , WIND10
   REAL    CG(MSC,icmax)
   REAL    ZELEN(MCGRD)
   LOGICAL ANYWND(MDC)

   ! Local variables:
   INTEGER ID    ,IS, NSEG_W, ISEG, WFIRST(2), WLAST(2)
   LOGICAL IN_SEG
   REAL    SIGMA    ,CTW   ,STW
   REAL    TEMP2 ,UoverC
   REAL    S_IN(MDC,MSC)
   REAL    DMAX
   REAL    SQRTBN(MSC), CINV(MSC)
   REAL    COSDIF_V(MDC)
   REAL    GAMMAD, TEMP4, WPSI, BN, SQRTBN_IS, FAC_IS, SCALE_IS, K_IS
   INTEGER, SAVE :: IENT = 0
   REAL ZE !roughness length

   IF (LTRACE) CALL STRACE (IENT,'SWIND_DBYB')

   CTW   = COS(THETAW)
   STW   = SIN(THETAW)

!   Compute SQRT(Bn(IS)) without building the transposed KTHETA(MSC,MDC) array.
!   Upstream defines DMAX = max_d(AC2(d,IS,IGP)), KTHETA = AC2/DMAX,
!   AINV = sum(KTHETA)*DDIR = (sum(AC2)/DMAX)*DDIR, and SIGDENS = sum(AC2)*SIG*DDIR.
!   Therefore ANAR*SIGDENS = (1/AINV)*SIGDENS = DMAX*SIG algebraically (and 0
!   when DMAX == 0), so only the directional maximum per frequency is needed.
   DO IS = 1, MSC
      DMAX = 0.0
      !$OMP SIMD REDUCTION(MAX:DMAX)
      DO ID = 1, MDC
         DMAX = MAX(DMAX, AC2(ID,IS,IGP))
      END DO
      K_IS = KWAVE(IS,1)
      BN = (DMAX * SPCSIG(IS)) * (K_IS * K_IS * K_IS) * CG(IS,1)
      SQRTBN(IS) = SQRT(BN)
      CINV(IS) = K_IS / SPCSIG(IS)
   END DO

!   Find the contiguous ANYWND=.TRUE. segments (1 or 2 on a circle) so the
!   positive wind-input loop only evaluates TANH on the wind-sector half of
!   the circle rather than all MDC bins.
   NSEG_W = 0
   IN_SEG = .FALSE.
   DO ID = 1, MDC
      IF (ANYWND(ID)) THEN
         IF (.NOT.IN_SEG) THEN
            IF (NSEG_W .LT. 2) THEN
               NSEG_W = NSEG_W + 1
               WFIRST(NSEG_W) = ID
               IN_SEG = .TRUE.
            ELSE
               WFIRST(1) = 1
               WLAST(1) = MDC
               NSEG_W = 1
               IN_SEG = .FALSE.
               EXIT
            END IF
         END IF
         WLAST(NSEG_W) = ID
      ELSE IF (IN_SEG) THEN
         IN_SEG = .FALSE.
      END IF
   END DO

!   Precompute wind-wave direction cosines once for all frequencies.
   !$OMP SIMD
   DO ID = 1, MDC
      COSDIF_V(ID) = SPCDIR(ID,2) * CTW + SPCDIR(ID,3) * STW
   END DO

! Note, if this setting for TEMP2 is modified, it should also be modified in
! subroutine "CALC_LFACTOR" and "CALC_TAU_TOTAL".
   IF (TRUE_U10) THEN
      TEMP2 = WIND10
   ELSE
      TEMP2 = WNDSCL * UFRIC
   END IF

!   Positive wind input (Rogers et al. 2012 eq. 6).
!   When UOVERC <= 1.0, UOVERC*COSDIF - 1.0 <= 0 for every direction; when
!   SQRTBN == 0, GAMMAD is zero. Skip TANH completely on those frequencies,
!   and only walk the active ANYWND segments on the remaining frequencies.
   S_IN = 0.0
   IF (NSEG_W .GT. 0) THEN
      DO IS = 1, MSC
         SIGMA     = SPCSIG(IS)
         UOVERC    = TEMP2 * CINV(IS)
         SQRTBN_IS = SQRTBN(IS)
         IF (UOVERC .LE. 1.0 .OR. SQRTBN_IS .LE. 0.0) CYCLE
         FAC_IS = (SIGMA * SIGMA) * PWIND(9) * SQRTBN_IS
         DO ISEG = 1, NSEG_W
            !$OMP SIMD PRIVATE(TEMP4, WPSI, GAMMAD)
            DO ID = WFIRST(ISEG), WLAST(ISEG)
               TEMP4  = MAX(0.0, UOVERC * COSDIF_V(ID) - 1.0)
               WPSI   = TEMP4 * TEMP4
               GAMMAD = (1.8 - TANH(10.0 * SQRTBN_IS * WPSI - 11.0)) * WPSI
               S_IN(ID,IS) = (FAC_IS * GAMMAD) * AC2(ID,IS,IGP)
            END DO
         END DO
      END DO
   END IF

   CALL CALC_LFACTOR(TAUX_LIN,TAUY_LIN,RDFSIN,S_IN,UFRIC,PWIND,DDIR,SPCSIG,FRINTF,CINV,GRAV, &
                     WIND10,TESTFL,SPCDIR,VECTOR_TAU,TRUE_U10,CTW,STW,ZE)

   ZELEN(IGP) = ZE

!-------------------------------------------------------------------------------
!   Negative wind input for opposing/cross swell (Zieger et al. 2015).
!   RDCOEF defaults to 0.0 unless NEGATINP is specified; skip the entire loop
!   when RDCOEF == 0.0 so we do not evaluate MDC*MSC TANH calls only to
!   multiply them by zero.
!-------------------------------------------------------------------------------
   IF (ZIEGER .AND. RDCOEF .NE. 0.0) THEN
      DO IS = 1, MSC
         SQRTBN_IS = SQRTBN(IS)
         IF (SQRTBN_IS .LE. 0.0) CYCLE
         SIGMA  = SPCSIG(IS)
         UOVERC = TEMP2 * CINV(IS)
         FAC_IS = (SIGMA * SIGMA) * PWIND(9) * RDCOEF * SQRTBN_IS
         !$OMP SIMD PRIVATE(TEMP4, WPSI, GAMMAD)
         DO ID = 1, MDC
            TEMP4  = MIN(0.0, UOVERC * COSDIF_V(ID) - 1.0)
            WPSI   = TEMP4 * TEMP4
            GAMMAD = (1.8 - TANH(10.0 * SQRTBN_IS * WPSI - 11.0)) * WPSI
            S_IN(ID,IS) = S_IN(ID,IS) - (FAC_IS * GAMMAD) * AC2(ID,IS,IGP)
         END DO
      END DO
   END IF

!   Store total ST6 wind input in MEMSINB(ID,IS,IGP) for reuse across all sweeps
!   of this iteration via one FILSIN call. When linear wind input (SWIND0_NRL)
!   is active, merge SINA_LOC into MEMSINB here so FILSIN reads one 3D array
!   instead of two. ESMF coupling and ITEST >= 80 diagnostics still see the
!   exponential part alone first.
   IF (esmf_coupling_enabled .OR. (ITEST.GE.80 .AND. TESTFL)) THEN
      DO IS = 1, MSC
         SCALE_IS = RDFSIN(IS)
         SIGMA = SPCSIG(IS)
         DO ID = 1, MDC
            MEMSINB(ID,IS,IGP) = (S_IN(ID,IS) * SCALE_IS) / SIGMA
            IF (esmf_coupling_enabled) CALL accumulate_exponential_wind_input(ID, IS, IGP, &
               MEMSINB(ID,IS,IGP))
         END DO
      END DO
      IF (ITEST.GE.80 .AND. TESTFL) THEN
         WRITE(PRTEST,"(' SWIND_DBYB: POINT  THETAW        :',I5,E12.4)") IGP, THETAW*180./PI
         WRITE(PRTEST,"(' SWIND_DBYB: TEMP2 UFRC     :',3E12.4, /, '  IS ID1 ID2       Wind source term')") TEMP2, UFRIC
         DO IS = 1, MSC
            WRITE(PRTEST,"(3I4, 600e12.4)") IS, 1, MDC,(MEMSINB(ID,IS,IGP), &
               ID=1,MDC)
         END DO
         WRITE(PRTEST,*)
      END IF
      IF (HAS_SINA) THEN
         DO IS = 1, MSC
            !$OMP SIMD
            DO ID = 1, MDC
               MEMSINB(ID,IS,IGP) = MEMSINB(ID,IS,IGP) + SINA_LOC(ID,IS)
            END DO
         END DO
      END IF
   ELSE IF (HAS_SINA) THEN
      DO IS = 1, MSC
         SCALE_IS = RDFSIN(IS)
         SIGMA = SPCSIG(IS)
         !$OMP SIMD
         DO ID = 1, MDC
            MEMSINB(ID,IS,IGP) = (S_IN(ID,IS) * SCALE_IS) / SIGMA + SINA_LOC(ID,IS)
         END DO
      END DO
   ELSE
      DO IS = 1, MSC
         SCALE_IS = RDFSIN(IS)
         SIGMA = SPCSIG(IS)
         !$OMP SIMD
         DO ID = 1, MDC
            MEMSINB(ID,IS,IGP) = (S_IN(ID,IS) * SCALE_IS) / SIGMA
         END DO
      END DO
   END IF

   RETURN
END SUBROUTINE SWIND_DBYB

SUBROUTINE CALC_LFACTOR(TAUX_linear,TAUY_linear,LFACTOR_L,S_IN,UFRIC,PWIND,DDIR_RAD,SIGMA_S,FRINTF, &
                        CINV_S,GRAV,WIND10,TESTFL,SPCDIR,VECTOR_TAU,TRUE_U10,CTHETA_WIND, &
                        STHETA_WIND, ZE)

   USE swan_physics_selection, ONLY: WNDSCL

   IMPLICIT NONE(TYPE, EXTERNAL)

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
!   Objective : provide Lfactor (1-d array) by solving for optimal REDUC
!   (scalar). It uses a solver method that should work for all monotonic
!   relations. For non-monotonic relations, it may get confused. Here,
!   tau_normal definitely has a monotonic dependence on REDUC, so this
!   potential limitation on the solver is OK. (Monotonicity of S_in, or lack
!   thereof, is irrelevant.)
!
!   Points made here:
!   1) The normal stress plus the tangential/viscous stress cannot be greater
!      than the total stress.
!   2) We do not know what the contribution is beyond fmax, but we know that it
!      is not negative, so again, we say that the normal stress in our
!      prognostic range cannot be greater than the total stress...so
!      tau_total=tau_normal_prognostic+tau_normal_diagnostic+tau_tangential...
!      all are >=0, so maximum allowed value of tau_normal_prognostic is
!      tau_total.  Update: in this code, we partially address this issue by
!      extending the integration (fmax) to 10 Hz for the purposes of this
!      integration.
!   3) Similar to Kakha's argument, we use the exponential adjustment that is
!      stronger at the higher frequencies (more reduction) since this is where
!      our formula is less well-informed by observations (more wiggle room),
!      since typical observations are for the dominant waves, f=fp
!   4) Kakha uses f/fp to scale the reduction, which makes sense in the context
!      of item (3), but use of fp has disadvantages, so we use U/C instead.
!      This means that for young wind sea, S_in for the entire spectrum is
!      reduced...will this be a problem? It is probably worthwhile to try using
!      an fp value defined in a manner similar to Tolman and Chalikov, which
!      does not have the traditional problems with using fp.
!   5) S_in=S_in_linear+S_in_exponential....same argument as (1). Linear wind
!      input is assumed small and not included in the stress calculation. This
!      was in fact a major source of error in some cases, but I have limited
!      the linear wind input source function so that it cannot contribute more
!      than 1% of the total stress now. Thus, the error associated with
!      excluding it from the stress calculation here will be less than 1% now.
!      Having said that, it would be useful to include it, as a future code
!      improvement. (Update: Yalin has added linear part to stress calculation.
!      This was rev 669, Feb 26 2014.)
!
!    Notes re: "vector_tau":
!      In earlier versions of this code, to simplify calcs, I used S_in1D(f)
!      S_in1D_S=sum(S_in,1)*DDIR_rad*(2.0*PI) ! in units m2/Hz
!      this simplication implies that we will follow the Tsagareli et al.
!      (2010 JPO) method for calculating stress:
!      tau=integral (Sin(f)/C(f) df
!      This calculation is not so good, since it assumes all stresses are in
!      the same direction and so never counteract each other.
!      That is the method reported in Rogers et al. (JTECH 2012)
!    Updated August 2012:
!      We replace the non-directional
!      tau=integral of Sin(f)/C(f) df
!      with
!      tau_x=integral of Sin(f,theta)*k_x/(k*C(f)) df dtheta
!      tau_y=integral of Sin(f,theta)*k_y/(k*C(f)) df dtheta
!      essentially using the unit vector <k> = k_vector/k_scalar
!      and it can be written also
!      tau_vector=integral of (k_vector/omega) Sin(f,theta) df dtheta
!      Now, if vector_tau is true, we use a vector calculation.
!      If vector_tau is false, we do not need the directional Sin(f,theta).
!      However, to keep the code simple I pass Sin(f,theta) to calc_tau_total
!      routine regardless.
!
!   Note: "_S" denotes "short" (fewer freqs)
!         "_L" denotes "long" (freqs out to 10 Hz)
!         (1d version: was used for calculations, but now used only
!           for diagnostic output)
!         (2d version: added and now used for calculations)

   REAL             , INTENT(OUT) ::  LFACTOR_L(:)
   REAL             , INTENT(OUT) ::  ZE
   REAL             , INTENT(IN)  ::  S_IN(:,:)
   REAL             , INTENT(IN)  ::  SPCDIR(:,:)
   REAL             , INTENT(IN)  ::  UFRIC
   REAL             , INTENT(IN)  ::  DDIR_RAD
   REAL             , INTENT(IN)  ::  FRINTF
   REAL             , INTENT(IN)  ::  PWIND(:)
   REAL             , INTENT(IN)  ::  CINV_S(:)
   REAL             , INTENT(IN)  ::  SIGMA_S(:)
   REAL             , INTENT(IN)  ::  GRAV
   REAL             , INTENT(IN)  ::  TAUX_linear,TAUY_linear,WIND10,CTHETA_WIND,STHETA_WIND
   LOGICAL          , INTENT(IN)  ::  TESTFL
   LOGICAL          , INTENT(IN)  ::  VECTOR_TAU,TRUE_U10

   REAL :: REDUC
   REAL :: SIGN_NEW,SIGN_OLD
   REAL :: FRAT
   REAL :: ERR
   REAL :: RCHANGE
   REAL :: Z0
   REAL :: AFA
   REAL :: TAU_TOTAL, TAU_wav
   REAL :: TAU_TOTAL_MAX
   REAL :: RHOA,RHOW,PI
   REAL :: FREQ_TMP
   REAL :: U10PROXY,TAU_VISC,TAU_VISC_X,TAU_VISC_Y,TAU_VISC_MAG
   REAL :: TEMP2, STRESS_FAC, SIG_OLD, TAIL_SCALE

   INTEGER :: NF_OLD,NF_NEW,NDIR
   INTEGER :: ITER
   INTEGER :: SLOW_DOWN
   INTEGER :: ISOL
   INTEGER :: IS,IDIR

!...S_in(theta,freq)
   NDIR=SIZE(S_IN,1)
   NF_OLD=SIZE(S_IN,2)
   PI=2.0*ACOS(0.0)

   AFA = 0.01

!...find nf_new (first extended bin with f > 10 Hz)
   FRAT=FRINTF+1.0 ! =freq(nf_old)/freq(nf_old-1)
   FREQ_TMP=SIGMA_S(NF_OLD)/(2.0*PI)
   NF_NEW=NF_OLD+100
   DO IS=(NF_OLD+1),(NF_OLD+100)
      FREQ_TMP=FREQ_TMP*FRAT
      IF(FREQ_TMP > 10.0)THEN ! 10.0 here is f=10 Hz
         NF_NEW=IS
         EXIT
      ENDIF
   ENDDO

!  Stack-allocated workspace sized to NF_NEW (avoids the 8 per-point heap
!  ALLOCATE/DEALLOCATE calls of upstream). We never build S_IN_L(NDIR,NF_NEW)
!  or S_IN1D_L(NF_NEW):
!  - In STRESS_X/Y/S, the 2*PI conversion on S_IN cancels 1/(2*PI) in DF.
!  - On the f^-2 tail (IS = NF_OLD+1..NF_NEW), (SIG_OLD/SIG_L)^2 cancels
!    SIG_L^2 in CINV_L*DF = (0.102*SIG_L)*(SIG_L*FRINTF/(2*PI)), so every tail
!    bin carries the same unreduced stress as NF_OLD scaled by 0.102*SIG_OLD/CINV_OLD.
!  - Frequencies with U/c <= 1 always have LFACTOR = 1 and are summed once into
!    BASE_X/Y/S before the search loop; only bins with U/c > 1 run EXP() in SIMD.
!  - Final TAU_wav equals SUM(STRESS_S * LFACTOR_L) directly.
   BLOCK
      REAL :: STRESS_X(NF_NEW), STRESS_Y(NF_NEW), STRESS_S(NF_NEW)
      REAL :: UOVERC_M1(NF_NEW)
      REAL :: ACT_UM1(NF_NEW), ACT_X(NF_NEW), ACT_Y(NF_NEW), ACT_S(NF_NEW)
      REAL :: SX, SY, SS, BASE_X, BASE_Y, BASE_S, SIG_L, FAC_IS, EL
      INTEGER :: N_ACT, K
      LOGICAL :: IS_THIS_A_NAN

      RHOA = PWIND(16)
      RHOW = PWIND(17)
      TAU_TOTAL_MAX = (UFRIC * UFRIC) * RHOA

      U10PROXY = MIN(WIND10, 14.66666666)
      TAU_VISC = (1.408E-3) * (U10PROXY * U10PROXY) - (6.4E-5) * (U10PROXY * U10PROXY * U10PROXY)
      TAU_VISC = MIN(0.9 * TAU_TOTAL_MAX, TAU_VISC)
      TAU_VISC_X = TAU_VISC * CTHETA_WIND
      TAU_VISC_Y = TAU_VISC * STHETA_WIND
      TAU_VISC_MAG = SQRT(TAU_VISC_X * TAU_VISC_X + TAU_VISC_Y * TAU_VISC_Y)

      IF (TRUE_U10) THEN
         TEMP2 = WIND10
      ELSE
         TEMP2 = WNDSCL * UFRIC
      END IF

!     Unreduced stress per frequency over resolved bins IS = 1..NF_OLD.
      STRESS_FAC = RHOW * GRAV * FRINTF * DDIR_RAD
      DO IS = 1, NF_OLD
         SS = 0.0
         SX = 0.0
         SY = 0.0
         !$OMP SIMD REDUCTION(+:SS, SX, SY)
         DO IDIR = 1, NDIR
            SS = SS + S_IN(IDIR,IS)
            SX = SX + S_IN(IDIR,IS) * SPCDIR(IDIR,2)
            SY = SY + S_IN(IDIR,IS) * SPCDIR(IDIR,3)
         END DO
         FAC_IS = STRESS_FAC * CINV_S(IS) * SIGMA_S(IS)
         STRESS_S(IS) = SS * FAC_IS
         STRESS_X(IS) = SX * FAC_IS
         STRESS_Y(IS) = SY * FAC_IS
         UOVERC_M1(IS) = 1.0 - TEMP2 * CINV_S(IS)
      END DO

!     Analytical 1D high-frequency tail for IS = NF_OLD+1..NF_NEW.
      SIG_OLD = SIGMA_S(NF_OLD)
      TAIL_SCALE = (0.102 * SIG_OLD) / CINV_S(NF_OLD)
      SS = STRESS_S(NF_OLD) * TAIL_SCALE
      SX = STRESS_X(NF_OLD) * TAIL_SCALE
      SY = STRESS_Y(NF_OLD) * TAIL_SCALE
      SIG_L = SIG_OLD
      DO IS = NF_OLD + 1, NF_NEW
         SIG_L = SIG_L * FRAT
         STRESS_S(IS) = SS
         STRESS_X(IS) = SX
         STRESS_Y(IS) = SY
         UOVERC_M1(IS) = 1.0 - TEMP2 * (SIG_L * 0.102)
      END DO

!     Split bins into constant (U/c <= 1, LFACTOR = 1) and active (U/c > 1).
      BASE_X = TAU_VISC_X + TAUX_linear
      BASE_Y = TAU_VISC_Y + TAUY_linear
      BASE_S = TAU_VISC_MAG
      SX = BASE_X
      SY = BASE_Y
      SS = BASE_S
      N_ACT = 0
      DO IS = 1, NF_NEW
         SX = SX + STRESS_X(IS)
         SY = SY + STRESS_Y(IS)
         SS = SS + STRESS_S(IS)
         IF (UOVERC_M1(IS) .GE. 0.0) THEN
            BASE_X = BASE_X + STRESS_X(IS)
            BASE_Y = BASE_Y + STRESS_Y(IS)
            BASE_S = BASE_S + STRESS_S(IS)
         ELSE
            N_ACT = N_ACT + 1
            ACT_UM1(N_ACT) = UOVERC_M1(IS)
            ACT_X(N_ACT)   = STRESS_X(IS)
            ACT_Y(N_ACT)   = STRESS_Y(IS)
            ACT_S(N_ACT)   = STRESS_S(IS)
         END IF
      END DO

!     Total stress without reduction (REDUC = 0.0).
      IF (VECTOR_TAU) THEN
         TAU_TOTAL = SQRT(SX * SX + SY * SY)
      ELSE
         TAU_TOTAL = SS
      END IF
      IS_THIS_A_NAN = .NOT. (TAU_TOTAL .GE. -HUGE(TAU_TOTAL) .AND. TAU_TOTAL .LE. HUGE(TAU_TOTAL))
      IF (IS_THIS_A_NAN) THEN
         WRITE(*,*)'UFRIC = ',UFRIC
         WRITE(*,*)'stopping ; tau_total = ',TAU_TOTAL
         STOP
      END IF

      IF (TAU_TOTAL < TAU_TOTAL_MAX .OR. TAU_TOTAL < 1E-10) THEN
         LFACTOR_L(1:NF_OLD) = 1.0
         LFACTOR_L(NF_OLD+1:NF_NEW) = 0.0
!        ZE is INTENT(OUT) and SWIND_DBYB stores it in ZELEN; without reduction
!        TAU_wav is the sum of STRESS_S over resolved frequencies 1..NF_OLD.
         Z0 = AFA * UFRIC * UFRIC / GRAV
         IF (TAU_TOTAL < 1E-10) THEN
            ZE = Z0
         ELSE
            TAU_wav = 0.0
            !$OMP SIMD REDUCTION(+:TAU_wav)
            DO IS = 1, NF_OLD
               TAU_wav = TAU_wav + STRESS_S(IS)
            END DO
            ZE = Z0 / SQRT(1.0 - TAU_wav / TAU_TOTAL)
         END IF
         RETURN
      END IF

!     Initial probe with reduction (REDUC = 0.05).
      REDUC = 0.05
      IF (VECTOR_TAU) THEN
         SX = BASE_X
         SY = BASE_Y
         !$OMP SIMD PRIVATE(EL) REDUCTION(+:SX, SY)
         DO K = 1, N_ACT
            EL = EXP(ACT_UM1(K) * REDUC)
            SX = SX + ACT_X(K) * EL
            SY = SY + ACT_Y(K) * EL
         END DO
         TAU_TOTAL = SQRT(SX * SX + SY * SY)
      ELSE
         SS = BASE_S
         !$OMP SIMD PRIVATE(EL) REDUCTION(+:SS)
         DO K = 1, N_ACT
            EL = EXP(ACT_UM1(K) * REDUC)
            SS = SS + ACT_S(K) * EL
         END DO
         TAU_TOTAL = SS
      END IF
      IS_THIS_A_NAN = .NOT. (TAU_TOTAL .GE. -HUGE(TAU_TOTAL) .AND. TAU_TOTAL .LE. HUGE(TAU_TOTAL))
      IF (IS_THIS_A_NAN) THEN
         WRITE(*,*)'UFRIC = ',UFRIC
         WRITE(*,*)'stopping ; tau_total = ',TAU_TOTAL
         STOP
      END IF

      ERR = TAU_TOTAL - TAU_TOTAL_MAX
      SIGN_NEW = SIGN(1.0, ERR)
      SLOW_DOWN = 0
      RCHANGE = 2.0
      ISOL = 0

!     Exact upstream multiplicative search for REDUC so TAU_TOTAL matches
!     TAU_TOTAL_MAX within 5e-4 relative error.
      DO ITER = 1, 50
         IF (TAU_TOTAL > TAU_TOTAL_MAX) THEN
            REDUC = REDUC * RCHANGE
         ELSE
            REDUC = REDUC / RCHANGE
         END IF

         IF (VECTOR_TAU) THEN
            SX = BASE_X
            SY = BASE_Y
            !$OMP SIMD PRIVATE(EL) REDUCTION(+:SX, SY)
            DO K = 1, N_ACT
               EL = EXP(ACT_UM1(K) * REDUC)
               SX = SX + ACT_X(K) * EL
               SY = SY + ACT_Y(K) * EL
            END DO
            TAU_TOTAL = SQRT(SX * SX + SY * SY)
         ELSE
            SS = BASE_S
            !$OMP SIMD PRIVATE(EL) REDUCTION(+:SS)
            DO K = 1, N_ACT
               EL = EXP(ACT_UM1(K) * REDUC)
               SS = SS + ACT_S(K) * EL
            END DO
            TAU_TOTAL = SS
         END IF
         IS_THIS_A_NAN = .NOT. (TAU_TOTAL .GE. -HUGE(TAU_TOTAL) .AND. TAU_TOTAL .LE. HUGE(TAU_TOTAL))
         IF (IS_THIS_A_NAN) THEN
            WRITE(*,*)'UFRIC = ',UFRIC
            WRITE(*,*)'stopping ; tau_total = ',TAU_TOTAL
            STOP
         END IF

         ERR = TAU_TOTAL - TAU_TOTAL_MAX
         SIGN_OLD = SIGN_NEW
         SIGN_NEW = SIGN(1.0, ERR)
         IF (SIGN_NEW /= SIGN_OLD) SLOW_DOWN = 1
         IF (SLOW_DOWN == 1) RCHANGE = 0.5 * (1.0 + RCHANGE)
         IF ((ABS(ERR) / TAU_TOTAL_MAX) < 5.E-04) THEN
            ISOL = 1
            EXIT
         END IF
      END DO

      IF (ISOL == 0) THEN
         IF ((ABS(ERR) / TAU_TOTAL_MAX) .GE. 0.001) THEN
            WRITE(*,*)'warning: no solution found'
            WRITE(*,*)'  tau_total = ',TAU_TOTAL,' tau_total_max = ',TAU_TOTAL_MAX, &
                 ' err = ',ERR,'(abs(err)/tau_total_max)  = ',(ABS(ERR)/TAU_TOTAL_MAX)
         END IF
         IF (TAU_TOTAL .NE. TAU_TOTAL) THEN
            WRITE(*,*)'stopping due to tau_total=NaN'
            STOP
         END IF
      END IF

!     Populate LFACTOR_L(1:NF_NEW) (tail entries are read by SURF_ROUGH_ECMWF)
!     and compute TAU_wav directly from STRESS_S * LFACTOR_L.
      TAU_wav = 0.0
      !$OMP SIMD PRIVATE(EL) REDUCTION(+:TAU_wav)
      DO IS = 1, NF_NEW
         EL = MERGE(1.0, EXP(MIN(0.0, UOVERC_M1(IS)) * REDUC), UOVERC_M1(IS) .GE. 0.0)
         LFACTOR_L(IS) = EL
         TAU_wav = TAU_wav + STRESS_S(IS) * EL
      END DO

      Z0 = AFA * UFRIC * UFRIC / GRAV
      ZE = Z0 / SQRT(1.0 - TAU_wav / TAU_TOTAL)
   END BLOCK

END SUBROUTINE CALC_LFACTOR

SUBROUTINE CALC_TAU_TOTAL(TAU_TOTAL,LFACTOR,REDUC,STRESS_X,STRESS_Y,STRESS_S, &
                          CINV,WIND10,VECTOR_TAU,TRUE_U10,UFRIC,TAU_VISC_X,TAU_VISC_Y, &
                          TAU_SIN_X,TAU_SIN_Y,TAUX_l,TAUY_l)

!   Objective : apply exponential reduction...more reduction at higher U/C
!        with factor smoothly intersecting value=1 at U/C=1. It is not applied
!         for U/C<1 since that would produce an increase...so factor 1
!         for U/C<=1
!
!     On methods used (Aug 14 2012):
!        Old method (reasonable enough if tau_wave, tau_total, and tau_visc are
!        all in the same direction) (does not make much sense if tau_wave is
!        opposite to wind direction, which can be the case if we have negative
!         wind input)
!          * tau_total=(UFRIC**2)*rhoa
!          * tau_wave_maximum=tau_total-tauv;
!          * pass Sin(f,theta) and reduction factor to subroutine
!            calc_tau_normal
!          * subroutine calc_tau_normal integrates Sin with reduction factor
!            and returns tau_normal
!          * repeat until tau_normal is less than tau_wave_maximum
!        New method:
!          * there is no tau_wave_maximum
!          * tau_total_maximum=(UFRIC**2)*rhoa (this is a scalar)
!          * tau_visc is now a vector, in the wind direction
!          * pass Sin(f,theta), reduction factor, x-component of tauv,
!            y-component of tauv to subroutine calc_tau_total
!          * subroutine calc_tau_total integrates Sin with reduction factor,
!            plus tau_visc components and returns tau_total (a scalar)
!          * repeat until tau_total (a scalar) is less than tau_total_maximum
!            (a scalar)
!
!     On computational efficiency, David Johnson, March 1 2013, writes: "... I
!        profiled your SWAN code and found out that fully 50% of the total run
!        time is spent in subroutine calc_tau_total, with an effective doubling
!        of runtimes with the new physics - much of this is probably the
!        repeated subroutine calls and memalloc etc.. By inlining the shear
!        stress calculation within calc_Lfactor, I managed to reduce run time
!        by about 40%. " <end quote> I have experimented with this and do not
!        find any improvement to run time (it actually increases run time by
!        1%).Since calc_tau_total is called in 3 separate places, inlining
!        makes the code itself less concise, less readable and more prone to
!        bugs. Therefore, I keep calc_tau_total as a separate subroutine for
!        now.
!
!     On run time:
!        I find that for a square domain, deep water, run in serial mode,
!        there is the following increase in computation time (expressed as a
!        factor between total run time with new physics and total run time
!        with old physics):
!            domain size 7x7: factor 1.74
!            domain size 101x101: factor 1.27 (with substantial i/o, this drops
!            to 1.21)
!
!     In this fork the routine no longer receives Sin(f,theta). The reduction
!        factor depends on the frequency only, so CALC_LFACTOR integrates the
!        stress over the directions once, and this routine, which it calls
!        at every step of its iteration, only sums over the frequencies.
!        STRESS_X, STRESS_Y and STRESS_S are the x- and y-component and the
!        magnitude of the stress per frequency without reduction.

   USE swan_physics_selection, ONLY: WNDSCL

   IMPLICIT NONE(TYPE, EXTERNAL)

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

   REAL             , INTENT(OUT) ::  TAU_TOTAL
   REAL             , INTENT(OUT) ::  LFACTOR(:)
   REAL             , INTENT(IN)  ::  REDUC
   REAL             , INTENT(IN)  ::  STRESS_X(:),STRESS_Y(:),STRESS_S(:)
   REAL             , INTENT(IN)  ::  CINV(:)
   REAL             , INTENT(IN)  ::  WIND10,UFRIC
   REAL             , INTENT(IN)  ::  TAU_VISC_X,TAU_VISC_Y,TAUX_l,TAUY_l
   REAL             , INTENT(OUT) ::  TAU_SIN_X,TAU_SIN_Y

   LOGICAL          , INTENT(IN)  ::  VECTOR_TAU, TRUE_U10

!   Work arrays of the number of frequencies. They are automatic arrays:
!   this routine is called about ten times for every grid point visit
!   (the iteration for the stress in SWIND_DBYB), and allocations
!   per call were a visible part of its time.
   REAL :: AEXP(SIZE(CINV))
   REAL :: UOVERC(SIZE(CINV))

   INTEGER :: NF,IS
   LOGICAL :: IS_THIS_A_NAN
   REAL    :: TAU_TOTAL_X,TAU_TOTAL_Y,TAU_SIN_SCALAR,TEMP2

   NF=SIZE(CINV)

   IF(TRUE_U10)THEN
      TEMP2 = WIND10
   ELSE
      TEMP2 = WNDSCL * UFRIC
   ENDIF
   UOVERC=TEMP2 * CINV ! matrix op

   AEXP=EXP((1-UOVERC) * REDUC) ! MATRIX OP

   DO IS=1,NF
      LFACTOR(IS)=MIN(1.0,AEXP(IS))
   ENDDO

!   see notes above about this calculation
   TAU_SIN_X=0.0
   TAU_SIN_Y=0.0
   TAU_SIN_SCALAR=0.0
   DO IS=1,NF
!     (the scalar sum is only used by the old method below)
      IF (.NOT.VECTOR_TAU) &
         TAU_SIN_SCALAR=TAU_SIN_SCALAR+STRESS_S(IS)*LFACTOR(IS)
      TAU_SIN_X=TAU_SIN_X+STRESS_X(IS)*LFACTOR(IS)
      TAU_SIN_Y=TAU_SIN_Y+STRESS_Y(IS)*LFACTOR(IS)
!NRL!      IF(TESTFL)THEN
!NRL!         output stress in cumulative-with-freq format
!NRL!         this generates a large file, so use only when needed
!NRL!         TAU_TMP=SQRT(TAU_SIN_X**2+TAU_SIN_Y**2)
!NRL!         WRITE(417,*)IS,(SIGMA(IS)/(2.0*PI)),TAU_TMP
!NRL!      END IF
   ENDDO

   IF(VECTOR_TAU)THEN
      TAU_TOTAL_X=TAU_SIN_X+TAU_VISC_X+TAUX_l
      TAU_TOTAL_Y=TAU_SIN_Y+TAU_VISC_Y+TAUY_l
      TAU_TOTAL=SQRT(TAU_TOTAL_X**2+TAU_TOTAL_Y**2)
   ELSE ! recover old method, based on scalar addition
      TAU_TOTAL=TAU_SIN_SCALAR+SQRT(TAU_VISC_X**2+TAU_VISC_Y**2)
   ENDIF

!   NaN/Inf check
   IS_THIS_A_NAN = .NOT. ( TAU_TOTAL .GE. -HUGE(TAU_TOTAL) .AND. TAU_TOTAL &
                   .LE. HUGE(TAU_TOTAL) )
   IF(IS_THIS_A_NAN)THEN
      WRITE(*,*)'UFRIC = ',UFRIC
      WRITE(*,*)'stopping ; tau_total = ',TAU_TOTAL
      STOP
   ENDIF

! Deallocate and return

END SUBROUTINE CALC_TAU_TOTAL

!****************************************************************

SUBROUTINE SWIND0_NRL (SPCSIG,THETAW,ANYWND, &
                       UFRIC,FPM,SINA_LOC,TAUX_LIN,TAUY_LIN,SPCDIR,KWAVE,IGP, TESTFL)

!****************************************************************

   USE swan_stencil, ONLY: MICMAX
   USE swan_physics_selection
   USE swan_physical_settings
   USE swan_computational_grid
   USE swan_spectral_grid
   USE swan_math_constants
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
!     For background info on SWIND0_NRL, see SWIND0
!
!     Q: How is SWIND0_NRL different from SWIND0 ?
!     A: linear wind input term is reduced in some cases
!
!     See inline comments re:  methods of reducing the linear wind input term
!     Method 1: introduce a dependence on freq after f=1 Hz to draw it down
!     Method 2: limit the overall contribution to stress to 1% of the stress
!       that one would calculate from Ustar
!     Note that it is OK to use both together.
!     However, at high wind speeds (e.g. 38 m/s), Method 1 by itself is not
!       enough, since the contribution can grow to 37% of the total stress.
!     Note, Method 1 by itself actually causes a small *increase* in SWH for my
!       U=12 m/s case. I'm not sure why that is. Maybe via SNL.
!     Without either method, overall contribution to stress can be 1400% of
!       the stress calculated from Ufric! (factor 14)

!     TESTFL : whether the grid point is a test point
   LOGICAL, INTENT(IN) :: TESTFL
   INTEGER, INTENT(IN) :: IGP
   REAL    SPCDIR(MDC,6)
   REAL    SPCSIG(MSC)
   REAL, INTENT(OUT) :: SINA_LOC(MDC,MSC), TAUX_LIN, TAUY_LIN
   INTEGER ID      ,IS
   REAL    FPM     ,UFRIC   ,THETAW
   REAL    TEMP1   ,TEMP2
   REAL    CTW     ,STW     ,COSDIF
   REAL    FILTER
   REAL    SIGMASIGMA1,REDUCTION
   REAL    KWAVE(MSC,MICMAX)
   LOGICAL ANYWND(MDC)
   REAL    TAU_FROM_UFRIC,TAU_MAGNITUDE
   REAL    F_DIR(MDC), F_FREQ(MSC), DIR_X, DIR_Y, FREQ_SUM, FPM_CUT, INV_2PI, U_COS, F_IS
   INTEGER, SAVE :: IENT = 0
   REAL    ARGU

   IF (LTRACE) CALL STRACE (IENT,'SWIND0_NRL')

!     *** calculate linear wind input term ***
!     SWINEA(ID,IS) is rank-1 separable: F_DIR(ID) * F_FREQ(IS), where
!     F_DIR(ID) = (UFRIC * MAX(0, cos(theta - thetaw)))**4 on active wind bins
!     and F_FREQ(IS) holds the frequency filter, 1/sigma, and the f > 1 Hz
!     f**-3 reduction. Computing the two 1D factors separately avoids an
!     MDC*MSC stress reduction and lets us pass (TAUX_LIN, TAUY_LIN) straight
!     to SWIND_DBYB without re-integrating a 3D MEMSINA array.

   CTW = COS(THETAW)
   STW = SIN(THETAW)
   FPM = GRAV / (28.0 * UFRIC)
   FPM_CUT = 0.7 * FPM
   TEMP1 = PWIND(31) / (GRAV * GRAV * 2.0 * PI)
   INV_2PI = 1.0 / (2.0 * PI)

   DIR_X = 0.0
   DIR_Y = 0.0
   !$OMP SIMD PRIVATE(COSDIF, U_COS) REDUCTION(+:DIR_X, DIR_Y)
   DO ID = 1, MDC
      COSDIF = SPCDIR(ID,2) * CTW + SPCDIR(ID,3) * STW
      U_COS = MERGE(UFRIC * MAX(0.0, COSDIF), 0.0, ANYWND(ID))
      F_DIR(ID) = (U_COS * U_COS) * (U_COS * U_COS)
      DIR_X = DIR_X + F_DIR(ID) * SPCDIR(ID,2)
      DIR_Y = DIR_Y + F_DIR(ID) * SPCDIR(ID,3)
   END DO

   FREQ_SUM = 0.0
   DO IS = 1, MSC
      IF (SPCSIG(IS) .GE. FPM_CUT) THEN
         ARGU = MIN(2.0, FPM / SPCSIG(IS))
         FILTER = EXP(-(ARGU * ARGU)**2)
         TEMP2 = TEMP1 / SPCSIG(IS)
         REDUCTION = 1.0
         SIGMASIGMA1 = SPCSIG(IS) * INV_2PI
         IF (SIGMASIGMA1 .GT. 1.0) THEN
            REDUCTION = 1.0 / (SIGMASIGMA1 * SIGMASIGMA1 * SIGMASIGMA1)
         END IF
         F_IS = MAX(0.0, TEMP2 * FILTER) * REDUCTION
         F_FREQ(IS) = F_IS
         FREQ_SUM = FREQ_SUM + KWAVE(IS,1) * SPCSIG(IS) * F_IS
      ELSE
         F_FREQ(IS) = 0.0
      END IF
   END DO

!     Total linear wind stress (Method 2 caps it at 1% of rho_a * u*^2).
   TAU_FROM_UFRIC = PWIND(16) * UFRIC * UFRIC
   TAUX_LIN = DIR_X * FREQ_SUM * (DDIR * FRINTF * PWIND(17) * GRAV)
   TAUY_LIN = DIR_Y * FREQ_SUM * (DDIR * FRINTF * PWIND(17) * GRAV)
   TAU_MAGNITUDE = SQRT(TAUX_LIN * TAUX_LIN + TAUY_LIN * TAUY_LIN)
   REDUCTION = 1.0
   IF (TAU_MAGNITUDE .GT. (0.01 * TAU_FROM_UFRIC)) THEN
      REDUCTION = (0.01 * TAU_FROM_UFRIC) / TAU_MAGNITUDE
      TAUX_LIN = TAUX_LIN * REDUCTION
      TAUY_LIN = TAUY_LIN * REDUCTION
   END IF

   DO IS = 1, MSC
      F_IS = F_FREQ(IS) * REDUCTION
      IF (F_IS .GT. 0.0) THEN
         !$OMP SIMD
         DO ID = 1, MDC
            SINA_LOC(ID,IS) = F_IS * F_DIR(ID)
         END DO
         IF (ITEST .GE. 80 .AND. TESTFL) THEN
            ARGU = MIN(2.0, FPM / SPCSIG(IS))
            FILTER = EXP(-(ARGU * ARGU)**2)
            DO ID = 1, MDC
               WRITE (PRTEST, "(' ID IS FILTER  WIND SOURCE ',2I4, 1X, 2(1X,E11.4))") &
                  ID, IS, FILTER, SINA_LOC(ID,IS)
            END DO
         END IF
      ELSE
         SINA_LOC(1:MDC,IS) = 0.0
      END IF
   END DO

! calculate stress (test point only)
!NRL      IF(TESTFL)THEN
!NRL         TAUX_linear=0.0
!NRL         TAUY_linear=0.0
!NRL         DO  IS = 1, MSC
!NRL            CINV2=KWAVE(IS,1)/SPCSIG(IS)
!NRL            DO ID = 1, MDC
!NRL! Note that we include the entire range for ID, since we need to calc stress
!NRL               CTH = SPCDIR(ID,2) ! cos(theta)
!NRL               STH = SPCDIR(ID,3) ! sin(theta)
!NRL! SPCSIG(IS) replaces "EN" as used in SWIND_Donelan: Thus, factor AC2 is
!NRL! removed, EN=sig*ac2
!NRL               TAUX_linear   =TAUX_linear +CTH*CINV2*SWINEA(ID,IS)*SPCSIG(IS) &
!NRL                              *DDIR*FRINTF*SPCSIG(IS)
!NRL               TAUY_linear   =TAUY_linear +STH*CINV2*SWINEA(ID,IS)*SPCSIG(IS) &
!NRL                              *DDIR*FRINTF*SPCSIG(IS)
!NRL            END DO
!NRL         END DO
!NRL! recall:    PWIND(17) 1D    Rho water (1025)
!NRL         TAUX_linear=TAUX_linear*PWIND(17)*GRAV
!NRL         TAUY_linear=TAUY_linear*PWIND(17)*GRAV
!NRL         WRITE(*,*)'SWIND0: TAUX,TAUY = ',TAUX_linear,TAUY_linear
!NRL      ENDIF
!
!     *** test output ***

   IF (ITEST.GE. 60.AND.TESTFL) THEN
      WRITE(PRINTF,"(' SWIND0: POINT  THETAW       :',I5,E12.4)") IGP, THETAW*180./PI
      WRITE(PRINTF,"(' SWIND0: TEMP1 FPM UFRC     :',3E12.4)") TEMP1, FPM, UFRIC
      WRITE(PRINTF,*)
      IF (ITEST.GE. 120.AND.TESTFL) THEN
         DO IS = 1, MSC
            DO ID = 1, MDC
               WRITE(PRINTF,"(' IS ID ANYWND : ', 2I5,1X,L2)") IS,ID,ANYWND(ID)
            ENDDO
         ENDDO
      ENDIF
   END IF

   RETURN
!     end of subroutine SWIND0_NRL
END SUBROUTINE SWIND0_NRL

subroutine filsin (memsin, WINDOW, imatra, anywnd, plwnds, genc0, aiceloc, IGP, TESTFL, IPTST)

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
!   40.88: Marcel Zijlema
!   40.88: Erick Rogers
!   41.75: Erick Rogers
!
!   Updates
!
!   40.88, May 2017: New subroutine
!   40.88, Jun 2017: Check for ZIEGER to allow case of negative wind input,
!                    wave direction opposing wind direction
!   41.75, Jan 2019: adding sea ice
!
!   Purpose
!
!   Fills IMATRA and GENC0 arrays with wind input term for every gridpoint per sweep direction
!
!   Modules used

   use swan_physics_selection
   use swan_physical_settings
   use swan_computational_grid
   use swan_spectral_grid
   USE swan_test_output
   USE swan_diagnostics_level
   USE swan_io_units

   implicit none(type, external)

!     TESTFL : whether the grid point is a test point
!     IPTST  : sequence number of that test point
   LOGICAL, INTENT(IN) :: TESTFL
   INTEGER, INTENT(IN) :: IPTST
   TYPE(spectral_window_t) :: WINDOW

!   Argument variables

   INTEGER, INTENT(IN) :: IGP

   real, intent(in)                            :: aiceloc ! local ice fraction, at current time

   real, dimension(MDC,MSC)      , intent(out) :: imatra ! coefficients of right hand side of action balance equation
   real, dimension(MDC,MSC,MGENR), intent(out) :: genc0 ! explicit part of generation in present vertex for output purposes
   real, dimension(MDC,MSC,MCGRD), intent(in)  :: memsin ! wind input stored in all active grid points
   real, dimension(MDC,MSC,NPTST), intent(out) :: plwnds ! explicit part of wind input for test output

   logical, dimension(MDC)       , intent(in)  :: anywnd ! determine if wind input is active for bin

!   Local variables

   integer       :: id ! loop counter over direction bins
   integer       :: iddum ! counter in directional space for considered sweep
   integer, save :: ient = 0 ! number of entries in this subroutine
   integer       :: is ! loop counter over frequency bins

   real          :: memsins ! temp variable for memsin value
   real          :: factor_on_Sin ! exactly what it sounds like

!   Structure
!
!   Description of the pseudo code
!
!   Remarks
!
!   On ICEWIND :
!     factor_on_Sin=(1-aice*(1-icewind))    (1)
!     This can be re-written as :
!     factor_on_Sin=awater+aice*icewind     (2)
!     where a_water is open water fraction and a_water+aice==1.0 by definition
!     The factor is applied as:
!     memsins=memsins*factor_on_Sin         (3)
!     Eq. (3) is within an if-check for ice.
!     This if-check does not actually change the outcome,
!     but is intended to reduce the math operations.
!
!   Source text

   if (ltrace) call strace (ient,'filsin')

!  Fast path for non-test points: hoist cached WINDOW%same_range segments
!  outside DO IS, vectorise with OMP SIMD, return early when ZIEGER is false
!  and no active sweep direction has ANYWND, and skip GENC0 writes unless
!  BUDGET_AT(IGP) is true or IDRAG == 6 (SURF_ROUGH_ECMWF reads GENC0).
   if (.not.TESTFL .and. MDC .le. 256) then
      block
         integer :: nseg, iseg, idfirst(2), idlast(2), dlo, dhi
         logical :: store_gen, has_wnd
         real :: ice_fac, w_fac(256), src_val

         ice_fac = 1.0
         if (aiceloc > 0.0) ice_fac = 1.0 - aiceloc * (1.0 - icewind)
         store_gen = BUDGET_AT(IGP) .or. IDRAG == 6

         if (WINDOW%same_range) then
            nseg = WINDOW%nseg
            idfirst = WINDOW%seg_first
            idlast = WINDOW%seg_last
            if (ZIEGER) then
               if (store_gen) then
                  if (aiceloc > 0.0) then
                     do is = 1, WINDOW%ISSTOP
                        do iseg = 1, nseg
                           !$OMP SIMD PRIVATE(src_val)
                           do id = idfirst(iseg), idlast(iseg)
                              src_val = memsin(id,is,IGP) * ice_fac
                              imatra(id,is)  = imatra(id,is)  + src_val
                              genc0(id,is,1) = genc0(id,is,1) + src_val
                           end do
                        end do
                     end do
                  else
                     do is = 1, WINDOW%ISSTOP
                        do iseg = 1, nseg
                           !$OMP SIMD PRIVATE(src_val)
                           do id = idfirst(iseg), idlast(iseg)
                              src_val = memsin(id,is,IGP)
                              imatra(id,is)  = imatra(id,is)  + src_val
                              genc0(id,is,1) = genc0(id,is,1) + src_val
                           end do
                        end do
                     end do
                  end if
               else
                  if (aiceloc > 0.0) then
                     do is = 1, WINDOW%ISSTOP
                        do iseg = 1, nseg
                           !$OMP SIMD
                           do id = idfirst(iseg), idlast(iseg)
                              imatra(id,is) = imatra(id,is) + memsin(id,is,IGP) * ice_fac
                           end do
                        end do
                     end do
                  else
                     do is = 1, WINDOW%ISSTOP
                        do iseg = 1, nseg
                           !$OMP SIMD
                           do id = idfirst(iseg), idlast(iseg)
                              imatra(id,is) = imatra(id,is) + memsin(id,is,IGP)
                           end do
                        end do
                     end do
                  end if
               end if
            else
               has_wnd = .false.
               do iseg = 1, nseg
                  do id = idfirst(iseg), idlast(iseg)
                     if (anywnd(id)) then
                        has_wnd = .true.
                        exit
                     end if
                  end do
                  if (has_wnd) exit
               end do
               if (.not.has_wnd) return
               do iseg = 1, nseg
                  !$OMP SIMD
                  do id = idfirst(iseg), idlast(iseg)
                     w_fac(id) = merge(ice_fac, 0.0, anywnd(id))
                  end do
               end do
               if (store_gen) then
                  do is = 1, WINDOW%ISSTOP
                     do iseg = 1, nseg
                        !$OMP SIMD PRIVATE(src_val)
                        do id = idfirst(iseg), idlast(iseg)
                           src_val = memsin(id,is,IGP) * w_fac(id)
                           imatra(id,is)  = imatra(id,is)  + src_val
                           genc0(id,is,1) = genc0(id,is,1) + src_val
                        end do
                     end do
                  end do
               else
                  do is = 1, WINDOW%ISSTOP
                     do iseg = 1, nseg
                        !$OMP SIMD
                        do id = idfirst(iseg), idlast(iseg)
                           imatra(id,is) = imatra(id,is) + memsin(id,is,IGP) * w_fac(id)
                        end do
                     end do
                  end do
               end if
            end if
         else
            if (.not.ZIEGER) then
               !$OMP SIMD
               do id = 1, MDC
                  w_fac(id) = merge(ice_fac, 0.0, anywnd(id))
               end do
            end if
            do is = 1, WINDOW%ISSTOP
               dlo = WINDOW%IDCMIN(is)
               dhi = WINDOW%IDCMAX(is)
               if (dhi < dlo) cycle
               if (dhi - dlo + 1 >= MDC) then
                  nseg = 1
                  idfirst(1) = 1
                  idlast(1) = MDC
               else if (dlo >= 1 .and. dhi <= MDC) then
                  nseg = 1
                  idfirst(1) = dlo
                  idlast(1) = dhi
               else
                  call direction_segments(dlo, dhi, nseg, idfirst, idlast)
               end if
               if (ZIEGER) then
                  if (store_gen) then
                     do iseg = 1, nseg
                        !$OMP SIMD PRIVATE(src_val)
                        do id = idfirst(iseg), idlast(iseg)
                           src_val = memsin(id,is,IGP) * ice_fac
                           imatra(id,is)  = imatra(id,is)  + src_val
                           genc0(id,is,1) = genc0(id,is,1) + src_val
                        end do
                     end do
                  else
                     do iseg = 1, nseg
                        !$OMP SIMD
                        do id = idfirst(iseg), idlast(iseg)
                           imatra(id,is) = imatra(id,is) + memsin(id,is,IGP) * ice_fac
                        end do
                     end do
                  end if
               else if (store_gen) then
                  do iseg = 1, nseg
                     !$OMP SIMD PRIVATE(src_val)
                     do id = idfirst(iseg), idlast(iseg)
                        src_val = memsin(id,is,IGP) * w_fac(id)
                        imatra(id,is)  = imatra(id,is)  + src_val
                        genc0(id,is,1) = genc0(id,is,1) + src_val
                     end do
                  end do
               else
                  do iseg = 1, nseg
                     !$OMP SIMD
                     do id = idfirst(iseg), idlast(iseg)
                        imatra(id,is) = imatra(id,is) + memsin(id,is,IGP) * w_fac(id)
                     end do
                  end do
               end if
            end do
         end if
      end block
      return
   end if

   factor_on_Sin = (1.-aiceloc*(1.-icewind))
   do is = 1, WINDOW%ISSTOP
      do iddum = WINDOW%IDCMIN(is), WINDOW%IDCMAX(is)
         ID = IDDUM
         IF (ID.LT.1) ID = ID + MDC
         IF (ID.GT.MDC) ID = ID - MDC
         if ( anywnd(id).or.ZIEGER ) then
            memsins = memsin(id,is,IGP)
            if ( aiceloc > 0. ) then
               memsins = memsins * factor_on_Sin
            endif
            if(TESTFL) plwnds(id,is,IPTST) = plwnds(id,is,IPTST) + &
                                             memsins
            imatra(id,is) = imatra(id,is)  + memsins
            genc0(id,is,1)= genc0(id,is,1) + memsins
         endif
      enddo
   enddo

   if ( TESTFL .and. ITEST > 50 ) then
      write (PRINTF,"(' FILSIN: ID_MIN ID_MAX MSC ISTOP :',4i6)") WINDOW%IDCMIN(1), WINDOW%IDCMAX(1), MSC, WINDOW%ISSTOP
      if ( ITEST > 100 ) then
         do is = 1, WINDOW%ISSTOP
            do iddum = WINDOW%IDCMIN(is), WINDOW%IDCMAX(is)
               ID = IDDUM
               IF (ID.LT.1) ID = ID + MDC
               IF (ID.GT.MDC) ID = ID - MDC
               memsins = memsin(id,is,IGP)
               if ( aiceloc > 0. ) then
                  factor_on_Sin = (1.-aiceloc*(1.-icewind))
                  memsins = memsins * factor_on_Sin
               endif
               write (PRINTF,"(' FILSIN: IS ID MEMSIN()          :',2i6,e12.4)") is, id, memsins
            enddo
         enddo
      endif
   endif

end subroutine filsin

 !****************************************************************
SUBROUTINE SSWELL_ROGERS (SPCSIG, KWAVE, WINDOW, DISSC1, ETOT, IMATDA, URMSTOP, GRAV, RHOAW, MDC, &
      TESTFL, IPTST, PLSWEL, CGO, CDSV, FESWELL, IGP)

   ! note that CGo is for diagnostic purposes only
   ! excluded : SPCDIR AC2 DEP2 IMATRA
   !
   ! WARNING: This source term may have a large impact in stationary
   ! computations with SWAN, e.g. on scales of 2 deg x 2 deg
   !
   !****************************************************************

   IMPLICIT NONE(TYPE, EXTERNAL)
   TYPE(spectral_window_t) :: WINDOW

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

   LOGICAL, INTENT(IN) :: TESTFL
   INTEGER, INTENT(IN) :: MDC, IPTST, IGP

   REAL   , INTENT(IN)    :: ETOT
   REAL   , INTENT(IN)    :: KWAVE(:,:) ! KWAVE(MSC,MICMAX)
   REAL   , INTENT(IN)    :: CGo(:,:) ! CGo(MSC,MICMAX)
! CGo: group velocity without currents, but includes depth effects
   REAL   , INTENT(IN)    :: SPCSIG(:) ! SPCSIG(MSC)
   REAL   , INTENT(IN)    :: URMSTOP
! URMSTOP:  this should be the "rms velocity amplitude" *not* the "rms velocity"

   REAL   , INTENT(IN)    :: RHOAW
   REAL   , INTENT(IN)    :: GRAV
   REAL   , INTENT(IN)    :: CDSV
   REAL   , INTENT(IN)    :: FESWELL

   REAL   , INTENT(INOUT) :: IMATDA(:,:) ! IMATDA(MDC,MSC)
   REAL   , INTENT(INOUT) :: DISSC1(:,:,:) ! DISSC1(1:MDC,1:MSC,1:MDISP)
   REAL   , INTENT(OUT)   :: PLSWEL(:,:,:) ! PLSWEL(MDC,MSC,NPTST)

   ! parameters:
   REAL, PARAMETER   :: RE_CRIT=2.0E+5 ! Re_c or SWELLF4
   !          REAL, parameter   :: Cdsv=1.2 ! C_dsv or SWELLF5
   REAL, PARAMETER   :: NU_AIR=1.51E-5 ! 1.51E-5 m2/s at 20 deg C

   !   local variables:
   INTEGER           :: IS
   INTEGER           :: IDDUM,ID
   REAL              :: AORB,USIGTOP
   REAL              :: RE
   REAL              :: SWDIS(WINDOW%ISSTOP) ! this is S_SWELL / E(f,theta)

! Q: What should fe be?
!   1)  0.004 < fe < 0.013 according to JPO 2010, near final version and
!     March 2009 version
!   2)  "for a smooth surface, fe is of the order 0.002 to 0.008" (Fabrice
!     proposes 0.0035), GRL 2009
!   3)  "Most of the values of fe fall in the range 0.005 to 0.01" (2008
!     Conf paper)
!   4)  Supplemental information for "Ocean swell evolution from distant
!     storms" : experiments with 3 constant values ( 0 , 0.0035 , 0.0070)
!   5)  In Ardhuin et al. (JPO 2010), it is calculated using a formula (eq. 10)
!   6)  Ardhuin et al. (JPO 2010) say: "Assuming a constant fe in (9),
!     Ardhuin et al. (2009b) found that swell observations are consistent
!     with 0.004 < fe < 0.013.
!
! Q: What should Re_crit be ?
!   1) my original code (up to and including v54):
!     ==>Re_crit=1e+5
!   2) change to this code in v55 :
!     ==>Re_crit=2e+5
!   3) JPO 2010, near-final version: "Semi-empirical dissipation source
!     functions for ocean waves: Part I, definition, calibration and
!     validation."
!     ==>Re_crit=2e+5
!   4) JPO 2010, March 2009 draft
!     ==>Re_crit=1e+5
!   5) GRL 2009: Observation of swell dissipation across oceans
!     ==>Re_crit=1e+5
!   6) conf paper 2008: Spectral wave dissipation based on observations: a
!     global validation
!     ==>Re_crit=1e+5
!   7) auxiliary material for "Strong decay of steep swells observed across
!     oceans"
!     ==>Re_crit=1e+5
!   8) Nature submission (?), "Ocean swell evolution from distant storms"
!     ==>Re_crit=2e+5
!   9) Supplemental information for "Ocean swell evolution from distant
!     storms"
!     ==>Re_crit=1e+5
!
!   my notes from phone call w/Fabrice:
! "....10^5 w/bug ....2x10^5 w/out bug.....sqrt orbital displacement aorb"
!
! Method:
!    @N/@t=S/sig=C(sig)*E(sig,theta)/sig=C(sig)*N(sig,theta)
!    where C(sig) has units of rad/sec
!    ...so if we are passing to IMATDA, we just need to pass C(sig)
!    Here, SWDIS(IS) is my C(sig)
!
! Notes about proportionality:
! Both S_{swell,Babanin} and S_{swell,Ardhuin} are proportional
!      to a^1 and omega^3.
! The only difference is in
!      1) the proportionality coefficient
!      2) the manner in which amplitude is converted to E(f)
!
! The dissipation by viscosity in the water is different. It is proportional to
!      a^0 and omega^4.

   AORB=2.0*SQRT(ETOT)
   USIGTOP=URMSTOP*SQRT(2.0)
   RE=4.0*USIGTOP*AORB/NU_AIR

   IF (RE > RE_CRIT) THEN
      BLOCK
         REAL :: FAC_TURB
         FAC_TURB = RHOAW * 16.0 * FESWELL * USIGTOP / GRAV
         !$OMP SIMD
         DO IS = 1, WINDOW%ISSTOP
            SWDIS(IS) = FAC_TURB * (SPCSIG(IS) * SPCSIG(IS))
         END DO
      END BLOCK
   ELSE
      BLOCK
         REAL :: FAC_LAM, TWO_NU
         FAC_LAM = RHOAW * CDSV * 2.0
         TWO_NU = 2.0 * NU_AIR
         !$OMP SIMD
         DO IS = 1, WINDOW%ISSTOP
            SWDIS(IS) = FAC_LAM * KWAVE(IS,1) * SQRT(TWO_NU * SPCSIG(IS))
         END DO
      END BLOCK
   END IF

   IF (.NOT.TESTFL) THEN
      BLOCK
         INTEGER :: NSEG, ISEG, IDFIRST(2), IDLAST(2), DLO, DHI
         LOGICAL :: DO_BUDGET
         REAL :: SWDIS_IS
         DO_BUDGET = BUDGET_AT(IGP)
         IF (WINDOW%same_range) THEN
            NSEG = WINDOW%nseg
            IDFIRST = WINDOW%seg_first
            IDLAST = WINDOW%seg_last
            IF (DO_BUDGET) THEN
               DO IS = 1, WINDOW%ISSTOP
                  SWDIS_IS = SWDIS(IS)
                  DO ISEG = 1, NSEG
                     !$OMP SIMD
                     DO ID = IDFIRST(ISEG), IDLAST(ISEG)
                        IMATDA(ID,IS)   = IMATDA(ID,IS)   + SWDIS_IS
                        DISSC1(ID,IS,4) = DISSC1(ID,IS,4) + SWDIS_IS
                     END DO
                  END DO
               END DO
            ELSE
               DO IS = 1, WINDOW%ISSTOP
                  SWDIS_IS = SWDIS(IS)
                  DO ISEG = 1, NSEG
                     !$OMP SIMD
                     DO ID = IDFIRST(ISEG), IDLAST(ISEG)
                        IMATDA(ID,IS) = IMATDA(ID,IS) + SWDIS_IS
                     END DO
                  END DO
               END DO
            END IF
         ELSE
            DO IS = 1, WINDOW%ISSTOP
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
               SWDIS_IS = SWDIS(IS)
               IF (DO_BUDGET) THEN
                  DO ISEG = 1, NSEG
                     !$OMP SIMD
                     DO ID = IDFIRST(ISEG), IDLAST(ISEG)
                        IMATDA(ID,IS)   = IMATDA(ID,IS)   + SWDIS_IS
                        DISSC1(ID,IS,4) = DISSC1(ID,IS,4) + SWDIS_IS
                     END DO
                  END DO
               ELSE
                  DO ISEG = 1, NSEG
                     !$OMP SIMD
                     DO ID = IDFIRST(ISEG), IDLAST(ISEG)
                        IMATDA(ID,IS) = IMATDA(ID,IS) + SWDIS_IS
                     END DO
                  END DO
               END IF
            END DO
         END IF
      END BLOCK
   ELSE
      DO IS = 1, WINDOW%ISSTOP
         DO IDDUM = WINDOW%IDCMIN(IS), WINDOW%IDCMAX(IS)
            ID = IDDUM
            IF (ID.LT.1) ID = ID + MDC
            IF (ID.GT.MDC) ID = ID - MDC
            IMATDA(ID,IS)   = IMATDA(ID,IS)   + SWDIS(IS)
            DISSC1(ID,IS,4) = DISSC1(ID,IS,4) + SWDIS(IS)
            IF (TESTFL) PLSWEL(ID,IS,IPTST) = -1.*(SWDIS(IS))
         END DO
      END DO
   END IF

   RETURN
END SUBROUTINE SSWELL_ROGERS

SUBROUTINE SSWELL_ARDHUIN (SPCSIG, THETAW, KWAVE, WINDOW, DISSC1, ETOT, IMATDA, SPCDIR, UFRIC, &
      URMSTOP, GRAV, RHOAW, TESTFL, IPTST, PLSWEL, MDC, CGO, CDSV, IGP)
!---------------------------------------------------------------------------------------------
!  SUBROUTINE SSWELL_ARDHUIN calculates swell dissipation using equations (8) and (9) in
!  Ardhuin et al (2010). These equations are the same as Rogers et al 2012 in Subroutine
!  SSWELL_ROGERS, except fe is calculated using wind-wave angle, friction velocity and
!  the significant surface orbital velocity.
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
!     Yalin Fan
!
!  1. Updates
!
!  2. PURPOSE
!     Compute swell dissipation / attenuation for a third generation wave model
!
!  3. METHOD
!
!     Re > Recr
!     Sswell(f,theta) = 16 * (Rho_a/Rho_w) * fe * sigma^2 *uorb * E(f,theta) / g  (9)
!           fe = s1 * {feGM + [|s3| + s2 * cos(theta - theta_wnd)] * u* /uorb }
!
!     Ardhuin calculates using method by Grant and Madsen, which is quite involved,
!     so a shortcut taken here, based on what Ardhuin says: "fe,GM [is] of the order
!     of 0.003" (pg 1921, right column)
!
!     Re <= Recr
!     Sswell(f,theta) = 2 * (Rho_a/Rho_w) * Cdsv * k * sqrt(2*nv*sigma) * F(f,theta)  (8)
!
!  4. Argument variables
!
!     SPCSIG: Relative frequencies in computational domain in sigma-space
!     SPCDIR: (*,1); spectral directions (radians)                        30.82
!             (*,2); cosine of spectral directions                        30.82
!             (*,3); sine of spectral directions                          30.82
!             (*,4); cosine^2 of spectral directions                      30.82
!             (*,5); cosine*sine of spectral directions                   30.82
!             (*,6); sine^2 of spectral directions                        30.82
!        IS          Counter of relative frequency band
!        ID          Counter of directional distribution
!        MSC         Maximum counter of relative frequency
!        MDC         Maximum counter of directional distribution
!
!        one and more dimensional arrays:
!        ---------------------------------
!        KWAVE     2D    Wavenumber
!        IMATDA    2D    Coefficients of main diagonal of matrix
!        WINDOW          Spectral window of the grid point: the
!                        frequency dependent counters in directional
!                        space (IDCMIN, IDCMAX) and the maximum
!                        frequency counter that is propagated (ISSTOP)
!
!     5. SUBROUTINES CALLING
!        SOURCE
!-------------------------------------------------------------------------------------

   IMPLICIT NONE(TYPE, EXTERNAL)

   TYPE(spectral_window_t) :: WINDOW

   LOGICAL, INTENT(IN) :: TESTFL
   INTEGER, INTENT(IN) :: MDC, IPTST, IGP

   REAL   , INTENT(IN)    :: ETOT
   REAL   , INTENT(IN)    :: KWAVE(:,:) ! KWAVE(MSC,MICMAX)
   REAL   , INTENT(IN)    :: CGo(:,:) ! CGo(MSC,MICMAX)
! CGo: group velocity without currents, but includes depth effects
   REAL   , INTENT(IN)    :: SPCSIG(:) ! SPCSIG(MSC)
   REAL   , INTENT(IN)    :: SPCDIR(:,:) ! SPCDIR(MDC,6)
   REAL   , INTENT(IN)    :: URMSTOP
! URMSTOP:  this should be the "rms velocity amplitude" *not* the "rms velocity"

   REAL   , INTENT(IN)    :: RHOAW
   REAL   , INTENT(IN)    :: GRAV
   REAL   , INTENT(IN)    :: CDSV
   REAL   , INTENT(IN)    :: THETAW
   REAL   , INTENT(IN)    :: UFRIC

   REAL   , INTENT(INOUT) :: IMATDA(:,:) ! IMATDA(MDC,MSC)
   REAL   , INTENT(INOUT) :: DISSC1(:,:,:) ! DISSC1(1:MDC,1:MSC,1:MDISP)
   REAL   , INTENT(OUT)   :: PLSWEL(:,:,:) ! PLSWEL(MDC,MSC,NPTST)

   ! parameters:
   REAL, PARAMETER   :: RE_CRIT=2.0E+5 ! Re_c or SWELLF4
   !          REAL, parameter   :: Cdsv=1.2 ! C_dsv or SWELLF5
   REAL, PARAMETER   :: NU_AIR=1.51E-5 ! 1.51E-5 m2/s at 20 deg C

   !   local variables:
   INTEGER           :: IS
   INTEGER           :: IDDUM,ID
   REAL              :: AORB,USIGTOP
   REAL              :: RE
   REAL              :: SWDIS(MDC,WINDOW%ISSTOP) ! this is S_SWELL / E(f,theta)
   REAL              :: FESWELL, CTW, STW, COSDIF
   REAL, PARAMETER   :: s1 = 0.8 ! Ardhuin, table A1
   REAL, PARAMETER   :: s2 = -0.018 ! fixed by Ardhuin (pg 1921, right column)
   REAL, PARAMETER   :: s3 = 0.015 ! fixed by Ardhuin (pg 1921, right column)
   REAL, PARAMETER   :: feGM = 0.003 ! fe Grant and Madsen, see notes above

   CTW = COS(THETAW)
   STW = SIN(THETAW)

   AORB=2.0*SQRT(ETOT)
   USIGTOP=URMSTOP*SQRT(2.0)
   RE=4.0*USIGTOP*AORB/NU_AIR

!  Fast path for non-test points:
!  - When RE > RE_CRIT, the directional factor FE_DIR(ID) depends on direction
!    only, so we precompute it once and add FE_DIR(ID) * SPCSIG(IS)**2 in one
!    SIMD pass instead of filling and re-reading a 2D SWDIS(MDC,ISSTOP) array.
!  - When RE <= RE_CRIT, the laminar rate depends on frequency only.
!  - Hoist WINDOW%same_range segments and skip DISSC1 writes when BUDGET_AT(IGP)
!    is false.
   IF (.NOT.TESTFL .AND. MDC.LE.256) THEN
      BLOCK
         INTEGER :: NSEG, ISEG, IDFIRST(2), IDLAST(2), DLO, DHI
         LOGICAL :: DO_BUDGET
         REAL :: FE_DIR(256), FAC_TURB, U_RAT, SIG2, SWDIS_IS, VAL_L, FAC_LAM, TWO_NU

         DO_BUDGET = BUDGET_AT(IGP)
         IF (RE > RE_CRIT) THEN
            FAC_TURB = RHOAW * 16.0 * USIGTOP / GRAV
            U_RAT = UFRIC / USIGTOP
            IF (WINDOW%same_range) THEN
               NSEG = WINDOW%nseg
               IDFIRST = WINDOW%seg_first
               IDLAST = WINDOW%seg_last
               DO ISEG = 1, NSEG
                  !$OMP SIMD PRIVATE(COSDIF)
                  DO ID = IDFIRST(ISEG), IDLAST(ISEG)
                     COSDIF = SPCDIR(ID,2) * CTW + SPCDIR(ID,3) * STW
                     FE_DIR(ID) = FAC_TURB * s1 * (feGM + (ABS(s3) + s2 * COSDIF) * U_RAT)
                  END DO
               END DO
               IF (DO_BUDGET) THEN
                  DO IS = 1, WINDOW%ISSTOP
                     SIG2 = SPCSIG(IS) * SPCSIG(IS)
                     DO ISEG = 1, NSEG
                        !$OMP SIMD PRIVATE(VAL_L)
                        DO ID = IDFIRST(ISEG), IDLAST(ISEG)
                           VAL_L = FE_DIR(ID) * SIG2
                           IMATDA(ID,IS)   = IMATDA(ID,IS)   + VAL_L
                           DISSC1(ID,IS,4) = DISSC1(ID,IS,4) + VAL_L
                        END DO
                     END DO
                  END DO
               ELSE
                  DO IS = 1, WINDOW%ISSTOP
                     SIG2 = SPCSIG(IS) * SPCSIG(IS)
                     DO ISEG = 1, NSEG
                        !$OMP SIMD
                        DO ID = IDFIRST(ISEG), IDLAST(ISEG)
                           IMATDA(ID,IS) = IMATDA(ID,IS) + FE_DIR(ID) * SIG2
                        END DO
                     END DO
                  END DO
               END IF
            ELSE
               !$OMP SIMD PRIVATE(COSDIF)
               DO ID = 1, MDC
                  COSDIF = SPCDIR(ID,2) * CTW + SPCDIR(ID,3) * STW
                  FE_DIR(ID) = FAC_TURB * s1 * (feGM + (ABS(s3) + s2 * COSDIF) * U_RAT)
               END DO
               DO IS = 1, WINDOW%ISSTOP
                  DLO = WINDOW%IDCMIN(IS)
                  DHI = WINDOW%IDCMAX(IS)
                  IF (DHI.LT.DLO) CYCLE
                  IF (DHI - DLO + 1 .GE. MDC) THEN
                     NSEG = 1; IDFIRST(1) = 1; IDLAST(1) = MDC
                  ELSE IF (DLO.GE.1 .AND. DHI.LE.MDC) THEN
                     NSEG = 1; IDFIRST(1) = DLO; IDLAST(1) = DHI
                  ELSE
                     CALL direction_segments(DLO, DHI, NSEG, IDFIRST, IDLAST)
                  END IF
                  SIG2 = SPCSIG(IS) * SPCSIG(IS)
                  IF (DO_BUDGET) THEN
                     DO ISEG = 1, NSEG
                        !$OMP SIMD PRIVATE(VAL_L)
                        DO ID = IDFIRST(ISEG), IDLAST(ISEG)
                           VAL_L = FE_DIR(ID) * SIG2
                           IMATDA(ID,IS)   = IMATDA(ID,IS)   + VAL_L
                           DISSC1(ID,IS,4) = DISSC1(ID,IS,4) + VAL_L
                        END DO
                     END DO
                  ELSE
                     DO ISEG = 1, NSEG
                        !$OMP SIMD
                        DO ID = IDFIRST(ISEG), IDLAST(ISEG)
                           IMATDA(ID,IS) = IMATDA(ID,IS) + FE_DIR(ID) * SIG2
                        END DO
                     END DO
                  END IF
               END DO
            END IF
         ELSE
            FAC_LAM = RHOAW * CDSV * 2.0
            TWO_NU = 2.0 * NU_AIR
            IF (WINDOW%same_range) THEN
               NSEG = WINDOW%nseg
               IDFIRST = WINDOW%seg_first
               IDLAST = WINDOW%seg_last
               IF (DO_BUDGET) THEN
                  DO IS = 1, WINDOW%ISSTOP
                     SWDIS_IS = FAC_LAM * KWAVE(IS,1) * SQRT(TWO_NU * SPCSIG(IS))
                     DO ISEG = 1, NSEG
                        !$OMP SIMD
                        DO ID = IDFIRST(ISEG), IDLAST(ISEG)
                           IMATDA(ID,IS)   = IMATDA(ID,IS)   + SWDIS_IS
                           DISSC1(ID,IS,4) = DISSC1(ID,IS,4) + SWDIS_IS
                        END DO
                     END DO
                  END DO
               ELSE
                  DO IS = 1, WINDOW%ISSTOP
                     SWDIS_IS = FAC_LAM * KWAVE(IS,1) * SQRT(TWO_NU * SPCSIG(IS))
                     DO ISEG = 1, NSEG
                        !$OMP SIMD
                        DO ID = IDFIRST(ISEG), IDLAST(ISEG)
                           IMATDA(ID,IS) = IMATDA(ID,IS) + SWDIS_IS
                        END DO
                     END DO
                  END DO
               END IF
            ELSE
               DO IS = 1, WINDOW%ISSTOP
                  DLO = WINDOW%IDCMIN(IS)
                  DHI = WINDOW%IDCMAX(IS)
                  IF (DHI.LT.DLO) CYCLE
                  IF (DHI - DLO + 1 .GE. MDC) THEN
                     NSEG = 1; IDFIRST(1) = 1; IDLAST(1) = MDC
                  ELSE IF (DLO.GE.1 .AND. DHI.LE.MDC) THEN
                     NSEG = 1; IDFIRST(1) = DLO; IDLAST(1) = DHI
                  ELSE
                     CALL direction_segments(DLO, DHI, NSEG, IDFIRST, IDLAST)
                  END IF
                  SWDIS_IS = FAC_LAM * KWAVE(IS,1) * SQRT(TWO_NU * SPCSIG(IS))
                  IF (DO_BUDGET) THEN
                     DO ISEG = 1, NSEG
                        !$OMP SIMD
                        DO ID = IDFIRST(ISEG), IDLAST(ISEG)
                           IMATDA(ID,IS)   = IMATDA(ID,IS)   + SWDIS_IS
                           DISSC1(ID,IS,4) = DISSC1(ID,IS,4) + SWDIS_IS
                        END DO
                     END DO
                  ELSE
                     DO ISEG = 1, NSEG
                        !$OMP SIMD
                        DO ID = IDFIRST(ISEG), IDLAST(ISEG)
                           IMATDA(ID,IS) = IMATDA(ID,IS) + SWDIS_IS
                        END DO
                     END DO
                  END IF
               END DO
            END IF
         END IF
      END BLOCK
      RETURN
   END IF

   IF(RE > RE_CRIT)THEN
      DO IS=1, WINDOW%ISSTOP
         DO IDDUM = WINDOW%IDCMIN(IS), WINDOW%IDCMAX(IS)
            ID = IDDUM
            IF (ID.LT.1) ID = ID + MDC
            IF (ID.GT.MDC) ID = ID - MDC
            COSDIF = SPCDIR(ID,2)*CTW + SPCDIR(ID,3)*STW
            FESWELL = s1*(feGM + (abs(s3) + s2*COSDIF)*UFRIC/USIGTOP)
            ! note that "-1" omitted since LHS
            SWDIS(ID,IS) = RHOAW * 16.0 * FESWELL * SPCSIG(IS)**2 &
                          * USIGTOP / GRAV
         END DO
      END DO
   ELSE
      DO IS=1, WINDOW%ISSTOP
         DO IDDUM = WINDOW%IDCMIN(IS), WINDOW%IDCMAX(IS)
            ID = IDDUM
            IF (ID.LT.1) ID = ID + MDC
            IF (ID.GT.MDC) ID = ID - MDC
            SWDIS(ID,IS) = RHOAW * CDSV * 2.0 * KWAVE(IS,1) &
                           * SQRT(2.0 * NU_AIR * SPCSIG(IS))
         END DO
      END DO
   ENDIF

   DO IS=1, WINDOW%ISSTOP
      !         Only fill the values for the current sweep
      DO IDDUM = WINDOW%IDCMIN(IS), WINDOW%IDCMAX(IS)
         ID = IDDUM
         IF (ID.LT.1) ID = ID + MDC
         IF (ID.GT.MDC) ID = ID - MDC
         IMATDA(ID,IS)   = IMATDA(ID,IS)   + SWDIS(ID,IS)
         DISSC1(ID,IS,4) = DISSC1(ID,IS,4) + SWDIS(ID,IS)
         IF (TESTFL) PLSWEL(ID,IS,IPTST) = -1.*(SWDIS(ID,IS))
      END DO
   END DO

   RETURN
END SUBROUTINE SSWELL_ARDHUIN

SUBROUTINE SSWELL_ZIEGER (SPCSIG, KWAVE, AC2, CG, WINDOW, MDC, DISSC1, IMATDA, TESTFL, IPTST, PLSWEL, IGP)

!---------------------------------------------------------------------------------------------
!  SUBROUTINE SSWELL_ZIEGER calculates swell dissipation using equations (21) - (23) in
!  Zieger et al (2013), which are originally from Bowden (1950) and Babanin (2011)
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
!     Yalin Fan
!
!  1. Updates
!
!  2. PURPOSE
!     Compute swell dissipation / attenuation for a third generation wave model
!
!  3. METHOD
!
!     Sswell(sigma,d) = -2.0*b1*sigma*sqrt(Bn)*E(sigma,d)
!
!  4. Argument variables
!
! i   SPCSIG: Relative frequencies in computational domain in sigma-space
!
!        IS          Counter of relative frequency band
!        ID          Counter of directional distribution
!        MSC         Maximum counter of relative frequency
!        MDC         Maximum counter of directional distribution
!        IGP         Grid address of the point being computed
!                    (KCGRD(1) in upstream)
!
!        one and more dimensional arrays:
!        ---------------------------------
!        KWAVE     2D    Wavenumber
!        IMATDA    2D    Coefficients of main diagonal of matrix
!        WINDOW          Spectral window of the grid point: the
!                        frequency dependent counters in directional
!                        space (IDCMIN, IDCMAX) and the maximum
!                        frequency counter that is propagated (ISSTOP)
!
!     5. SUBROUTINES CALLING
!        SOURCE
!-------------------------------------------------------------------------------------

   USE swan_physics_selection, ONLY: B1Z
   USE swan_spectral_grid, ONLY: DDIR, MSC

   IMPLICIT NONE(TYPE, EXTERNAL)

   TYPE(spectral_window_t) :: WINDOW

  ! Subroutine arguments:
   INTEGER, INTENT(IN) :: IGP
   LOGICAL, INTENT(IN)   :: TESTFL
   INTEGER, INTENT(IN)   :: MDC, IPTST
   REAL  , INTENT(IN)    :: SPCSIG(:) ! SPCSIG(MSC)
   REAL  , INTENT(IN)    :: CG(:,:) ! CG(MSC,ICMAX)
   REAL  , INTENT(IN)    :: KWAVE(:,:) ! KWAVE(MSC,MICMAX)
   REAL  , INTENT(IN)    :: AC2(:,:,:) ! AC2(MDC,MSC,MCGRD)
   REAL  , INTENT(INOUT) :: IMATDA(:,:) ! IMATDA(MDC,MSC)
   REAL  , INTENT(INOUT) :: DISSC1(:,:,:) ! DISSC1(1:MDC,1:MSC,1:MDISP)
   REAL  , INTENT(OUT)   :: PLSWEL(:,:,:) ! PLSWEL(MDC,MSC,NPTST)

   ! Local variables:
   INTEGER              :: IDDUM ,ID    ,IS
   REAL                 :: DMAX,AINV,BN,SIGSUM,SWDIS

!   Algebraic simplification: AINV = (SIGSUM/DMAX)*DDIR and
!   E(sigma) = SIGSUM*SPCSIG*DDIR, so (1/AINV)*E(sigma) = DMAX*SPCSIG (and 0
!   when DMAX == 0). Thus only the directional maximum DMAX per frequency is
!   needed, without summing AC2. Fast path hoists WINDOW%same_range segments,
!   vectorises with SIMD, and skips DISSC1 writes when BUDGET_AT(IGP) is false.

   IF (.NOT.TESTFL .AND. WINDOW%ISSTOP.LE.256) THEN
      BLOCK
         INTEGER :: NSEG, ISEG, IDFIRST(2), IDLAST(2), DLO, DHI
         LOGICAL :: DO_BUDGET
         REAL :: SWDIS_V(256), FAC_Z, K_IS, SWDIS_IS

         DO_BUDGET = BUDGET_AT(IGP)
         FAC_Z = (2.0 / 3.0) * B1Z
         IF (WINDOW%same_range) THEN
            NSEG = WINDOW%nseg
            IDFIRST = WINDOW%seg_first
            IDLAST = WINDOW%seg_last
            IF (NSEG.EQ.0) RETURN
            DO IS = 1, WINDOW%ISSTOP
               DMAX = 0.0
               !$OMP SIMD REDUCTION(MAX:DMAX)
               DO ID = 1, MDC
                  DMAX = MAX(DMAX, AC2(ID,IS,IGP))
               END DO
               K_IS = KWAVE(IS,1)
               BN = (DMAX * SPCSIG(IS)) * (K_IS * K_IS * K_IS) * CG(IS,1)
               SWDIS_V(IS) = FAC_Z * SPCSIG(IS) * SQRT(BN)
            END DO
            IF (DO_BUDGET) THEN
               DO IS = 1, WINDOW%ISSTOP
                  SWDIS_IS = SWDIS_V(IS)
                  DO ISEG = 1, NSEG
                     !$OMP SIMD
                     DO ID = IDFIRST(ISEG), IDLAST(ISEG)
                        IMATDA(ID,IS)   = IMATDA(ID,IS)   + SWDIS_IS
                        DISSC1(ID,IS,4) = DISSC1(ID,IS,4) + SWDIS_IS
                     END DO
                  END DO
               END DO
            ELSE
               DO IS = 1, WINDOW%ISSTOP
                  SWDIS_IS = SWDIS_V(IS)
                  DO ISEG = 1, NSEG
                     !$OMP SIMD
                     DO ID = IDFIRST(ISEG), IDLAST(ISEG)
                        IMATDA(ID,IS) = IMATDA(ID,IS) + SWDIS_IS
                     END DO
                  END DO
               END DO
            END IF
         ELSE
            DO IS = 1, WINDOW%ISSTOP
               DLO = WINDOW%IDCMIN(IS)
               DHI = WINDOW%IDCMAX(IS)
               IF (DHI.LT.DLO) CYCLE
               DMAX = 0.0
               !$OMP SIMD REDUCTION(MAX:DMAX)
               DO ID = 1, MDC
                  DMAX = MAX(DMAX, AC2(ID,IS,IGP))
               END DO
               K_IS = KWAVE(IS,1)
               BN = (DMAX * SPCSIG(IS)) * (K_IS * K_IS * K_IS) * CG(IS,1)
               SWDIS_IS = FAC_Z * SPCSIG(IS) * SQRT(BN)
               IF (DHI - DLO + 1 .GE. MDC) THEN
                  NSEG = 1; IDFIRST(1) = 1; IDLAST(1) = MDC
               ELSE IF (DLO.GE.1 .AND. DHI.LE.MDC) THEN
                  NSEG = 1; IDFIRST(1) = DLO; IDLAST(1) = DHI
               ELSE
                  CALL direction_segments(DLO, DHI, NSEG, IDFIRST, IDLAST)
               END IF
               IF (DO_BUDGET) THEN
                  DO ISEG = 1, NSEG
                     !$OMP SIMD
                     DO ID = IDFIRST(ISEG), IDLAST(ISEG)
                        IMATDA(ID,IS)   = IMATDA(ID,IS)   + SWDIS_IS
                        DISSC1(ID,IS,4) = DISSC1(ID,IS,4) + SWDIS_IS
                     END DO
                  END DO
               ELSE
                  DO ISEG = 1, NSEG
                     !$OMP SIMD
                     DO ID = IDFIRST(ISEG), IDLAST(ISEG)
                        IMATDA(ID,IS) = IMATDA(ID,IS) + SWDIS_IS
                     END DO
                  END DO
               END IF
            END DO
         END IF
      END BLOCK
      RETURN
   END IF

   DO IS=1, WINDOW%ISSTOP
      IF (WINDOW%IDCMAX(IS).LT.WINDOW%IDCMIN(IS)) CYCLE

!   Calculate 1d spectrum E(sigma) (SIGSUM*SPCSIG*DDIR, units m^2/(radHz))
      SIGSUM=0.
      DMAX=-1.0
      DO  ID = 1, MDC
         SIGSUM=SIGSUM+AC2(ID,IS,IGP)
         IF(AC2(ID,IS,IGP).GT.DMAX)DMAX=AC2(ID,IS,IGP)
      END DO

!   Calculate SQRT(Bn(IS))
      IF(DMAX.EQ.0.0)THEN
         ! a fix for freq bins (usually first two or so) that are empty
         AINV=REAL(MDC)*DDIR
      ELSE
         AINV=(SIGSUM/DMAX)*DDIR
      ENDIF

!   Optional: use RMSDIR in place of AINV: to see how to do this, read notes in
!      rev 622 and prior

      BN=(1.0/AINV)*(SIGSUM*SPCSIG(IS)*DDIR)*(KWAVE(IS,1)**3)*CG(IS,1)

!   Calculate Swell dissipation Sswl divided by E(sigma,theta) (F(sigma,theta)
!   This is from WW3v4 and Zieger et al. (2015) eq. 23.
!   This does *not* include the steepness-dependent B1 that is introduced in
!   WW3v5 and Zieger et al. (2015) eq. 28.
      SWDIS = 2.0*B1Z*SPCSIG(IS)*SQRT(BN)/3.0

!   Re: usage of DISCC1(_,_,4): In case of Zieger Sswell,
!   this should go to tau_wave_to_ocean, not tau_wave_to_atm

      !         Only fill the values for the current sweep
      DO IDDUM = WINDOW%IDCMIN(IS), WINDOW%IDCMAX(IS)
         ID = IDDUM
         IF (ID.LT.1) ID = ID + MDC
         IF (ID.GT.MDC) ID = ID - MDC
         IMATDA(ID,IS)   = IMATDA(ID,IS)   + SWDIS
         DISSC1(ID,IS,4) = DISSC1(ID,IS,4) + SWDIS
         IF (TESTFL) PLSWEL(ID,IS,IPTST) = -1.*SWDIS
      END DO
   END DO

   RETURN
END SUBROUTINE SSWELL_ZIEGER

!----------------------------------------------------------------------------
SUBROUTINE integrate(ansNum, x,y,np)
!-------------------------------------------------------------------------

   IMPLICIT NONE(TYPE, EXTERNAL)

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

   !    Use Trapezoidal Rule to Integrate the area under the curve
   !    specified by the data points in x and y
   !
   !    John Mahaffy 4/9/95
   !
   !
   !   Local Variables
   !
   !    esterr   -   estimated error for Trapizoidal integration
   !    sum2     -   Trapizoidal integration using every other available point

   REAL          , INTENT(IN)  ::  X(:)
   REAL          , INTENT(IN)  ::  Y(:)
   REAL          , INTENT(OUT) :: ANSNUM
   INTEGER       , INTENT(IN)  :: NP
   INTEGER                     :: I

   ANSNUM=0.0
   !  np=size(x) ! we cannot do this because array may be partially filled

   DO  I=1,NP-1
      ANSNUM=ANSNUM+.5*(Y(I)+Y(I+1))*(X(I+1)-X(I))
   END DO

   RETURN
END  SUBROUTINE INTEGRATE
!-------------------------------------------------------------------------

SUBROUTINE SURF_ROUGH_FAN (FPI,U,UST,CD)

!     Parameter list
!     ----------------------------------------------------------------    40.17
!       FPI     Real   I   Peak-input frequency.
!       U       Real   I   True Wind speed.
!       UST     Real   O   Friction velocity.
!       CD      Real   O   Drag coefficient.
!     ----------------------------------------------------------------    40.17
!/
   IMPLICIT NONE(TYPE, EXTERNAL)
!/
!/ ------------------------------------------------------------------- /
!/ Parameter list
!/
   REAL, INTENT(IN)        :: FPI, U
   REAL, INTENT(OUT)       :: UST, CD
!/
!/ ------------------------------------------------------------------- /
!/ Local parameters
!/
   INTEGER                 :: I
   REAL                    :: Z0, &
                              G,CAPA,PII,CW,Z0FTN,CDFTN,CPEAK, &
                              ZCH,X,WAGE,A1,B1,B2,FX,xx1,slope
!/
!/ ------------------------------------------------------------------- /
!/
!
! 0. Definition of constant
   G=9.8
   CAPA=0.4
   PII=3.141517

!----      A1=0.57   produce too high Hs  ----------
!---- First try, use 0.4521, still too large
!---- Second try, use 0.3931, Hs is still 1.5m higher
!---- Third try, use 0.354
   A1=0.354
   B1=-1.5
   B2=1.5

!---- a transition point of wave age
   CW=11

! 1. Defining CD function ---------------------------------------------- *
   IF(U.LE.0.) THEN
      Z0FTN=0.000001
      CDFTN=0.000001
   ELSE IF(U.LE.12.5) THEN
      Z0FTN=0.0185/G*(0.001*U*U+0.028*U)**2
      CDFTN=0.4*0.4*(LOG(10./Z0FTN)**(-2))
   ELSE
      Z0FTN=(0.085*U-0.58)*0.001
      CDFTN=0.4*0.4*(LOG(10./Z0FTN)**(-2))
   END IF

!---- UST
   IF(UST.LE.0.) UST=SQRT(CDFTN)*U

!---- Phase velocity at peak
   CPEAK=SQRT(G**2/(2.*PII*FPI)**2)

!---- First check----------------------------------
   IF(U.LE.0.) THEN
      Z0  =  0.000001
      ZCH =  0.000001
      CD  =  0.000001
      UST =  0.000001
      RETURN
   ELSE

!----- Initial guess of UST using a function
      X=SQRT(CDFTN)*U

!----- Iteration to get UST------------------------------------------- *

      DO I=1,5

!----- Wave age
         WAGE=CPEAK/X

!----- Relationship between wave age and Charnock Coeff.
         xx1=100.0
         slope= 0.15*(U/12.5)
         ZCH=0.023/xx1**slope*WAGE**slope

!----- Calculation of Charnock Coefficient(Zch-Wage relationship)

         FX=X/CAPA*LOG(10.*G/(X**2*ZCH))-U

         IF(ABS(FX).GE. 0.001) THEN
            X=X-(X/CAPA*LOG(10*G/(X**2*ZCH))-U)/ &
                   ((1/CAPA)*(LOG(10*G/(X**2*ZCH))-2.))
         ELSE
            UST=X
         END IF

      END DO
!------------------ End of Iteration --------------------------------- *

      UST=X
      Z0=UST**2*ZCH/G
      IF (Z0.LT.0.00001) Z0 = 0.00001
      CD=(1/CAPA*LOG(10/Z0))**(-2)

!----- Second Check--------
!       IF((WAGE.GT.3.).AND.(WAGE.LT.32.)) THEN
!
!------- Roughness length and Drag coefficient
!         Z0=UST**2*ZCH/G
!         CD=(1/CAPA*LOG(10/Z0))**(-2)
!       ELSE
!         Z0=Z0FTN
!         CD=CDFTN
!         UST=SQRT(CD)*U
!         ZCH=Z0*G/UST**2
!       END IF
!---------------------------

   END IF
!--------------------------- First Check Ending
!
!----- Final check Cd
!       IF((ABS(CDFTN-CD).GT.0.001).OR.(CD.GT.0.005)) THEN
!          Z0=Z0FTN
!          CD=CDFTN
!          UST=SQRT(CD)*U
!          UST=SQRT(CD)*U/ASF(ISEA)
!          ZCH=Z0*G/UST**2
!       END IF
!
!---- Direction of Stress

   RETURN

END SUBROUTINE SURF_ROUGH_FAN

SUBROUTINE SURF_ROUGH_ECMWF(U, UST, S_IN, SPCSIG, KWAVE, CD, icmax, RDFSIN)
!------------------------------------------------------------------------------
!     variable list
!     ----------------------------------------------------------------    40.17
!       S_IN    Real   I   Wind input source function
!       SPCSIG  Real   I   Relative frequencies in computational domain in sigma-space
!       KWAVE   Real   I   2D    Wavenumber
!       U       Real   I   True Wind speed.
!       UST     Real   O   Friction velocity.
!       CD      Real   O   Drag coefficient.
!     ----------------------------------------------------------------    40.17
!/
   USE swan_physics_selection
   USE swan_spectral_grid

   IMPLICIT NONE(TYPE, EXTERNAL)
!     Stencil width passed explicitly by WINDP1.
   INTEGER, INTENT(IN) :: icmax
!     RDFSIN : reduction factor per frequency for the wind input, as
!              SWIND_DBYB left it at the grid point that the thread
!              computed before this one
   REAL, INTENT(IN) :: RDFSIN(MSC+100)
!/
!/ ------------------------------------------------------------------- /
!/ Parameter list
!/
   REAL, INTENT(IN)        :: S_IN(MDC,MSC,MGENR)
   REAL, INTENT(IN)        :: SPCSIG(MSC)
   REAL, INTENT(IN)        :: KWAVE(MSC,icmax)
   REAL, INTENT(IN)        :: U
   REAL, INTENT(INOUT)     :: UST
   REAL, INTENT(OUT)       :: CD
!/
!/ ------------------------------------------------------------------- /
!/ Local parameters
!/
   INTEGER  :: IS, IDIR, NDIR, NF_OLD, NF_NEW, K
   REAL     :: G, CAPA, PII, afa, TAU_wav, RHOW, RHOA, TAU_total
   REAL     :: FREQ_TMP, FRAT, Z0FTN, CDFTN, z0, ze, a, b, X, CDRAG
   REAL     :: S_SUM, S_TOP, TAIL_RDF, SIG_TOP

!      REAL                    :: SQRTH, SIX, R1, WNP, CP, UNZ, ALPHA, &
!                                 RDCH, AFP, Z0, afa,                  &
!                                 G,CAPA,PII,CW,Z0FTN,CDFTN,CPEAK,     &
!                                 ZCH,X,WAGE,A1,B1,A2,B2,FX,xx1,slope
!/
!/ ------------------------------------------------------------------- /
!/
!
! 0. Definition of constant
   G=9.81
   CAPA=0.4
   PII=3.141517
   AFA = 0.01
   RHOW = 1025.0
   RHOA = 1.28

! 1. Difining CD function ---------------------------------------------- *
   IF(U.LE.0.) THEN
      Z0FTN=0.000001
      CDFTN=0.000001
   ELSE IF(U.LE.12.5) THEN
      Z0FTN=0.0185/G*(0.001*U*U+0.028*U)**2
      CDFTN=0.4*0.4*(LOG(10./Z0FTN)**(-2))
   ELSE
      Z0FTN=(0.085*U-0.58)*0.001
      CDFTN=0.4*0.4*(LOG(10./Z0FTN)**(-2))
   END IF

!---- UST
   IF(UST.LE.1E-10) THEN
      CDRAG = CDFTN
      UST = SQRT ( CDRAG ) * U
   ELSE

!...S_in(theta,freq)
      NDIR=SIZE(S_IN,1)
      NF_OLD=SIZE(S_IN,2)

!...find nf_new
      FRAT=FRINTF+1.0 ! =freq(nf_old)/freq(nf_old-1)
      FREQ_TMP=SPCSIG(NF_OLD)/(2.0*PII)
      NF_NEW=NF_OLD+100
      DO IS=(NF_OLD+1),(NF_OLD+100)
         FREQ_TMP=FREQ_TMP*FRAT
         IF(FREQ_TMP > 10.0)THEN ! 10.0 here is f=10 Hz
            NF_NEW=IS
            EXIT
         ENDIF
      ENDDO

!     Compute TAU_wav directly without heap allocations or a 3D S_IN_L copy:
!     - Only layer 1 of S_IN(:,:,1) enters TAU_wav.
!     - For IS = 1..NF_OLD: CINV_L*SIGMA_L*DF_L = (KWAVE/SPCSIG)*SPCSIG*(SPCSIG*FRINTF)
!       = KWAVE*SPCSIG*FRINTF, summed over IDIR at unit stride in SIMD.
!     - For the f^-3 tail (IS = NF_OLD+1..NF_NEW): (SIG_TOP/SIG_L)^3 cancels
!       SIG_L^3 in CINV_L*SIG_L*DF_L = (0.102*SIG_L)*SIG_L*(SIG_L*FRINTF), so
!       the tail reduces to a single sum of RDFSIN(NF_OLD+1:NF_NEW).
      TAU_wav = 0.0
      S_SUM = 0.0
      DO IS = 1, NF_OLD
         S_SUM = 0.0
         !$OMP SIMD REDUCTION(+:S_SUM)
         DO IDIR = 1, NDIR
            S_SUM = S_SUM + S_IN(IDIR,IS,1)
         END DO
         TAU_wav = TAU_wav + S_SUM * KWAVE(IS,1) * SPCSIG(IS)
      END DO
      S_TOP = S_SUM / RDFSIN(NF_OLD)
      TAIL_RDF = 0.0
      DO IS = NF_OLD + 1, NF_NEW
         TAIL_RDF = TAIL_RDF + RDFSIN(IS)
      END DO
      SIG_TOP = SPCSIG(NF_OLD)
      TAU_wav = (TAU_wav + S_TOP * (0.102 * (SIG_TOP * SIG_TOP * SIG_TOP)) * TAIL_RDF) * &
         (RHOW * G * FRINTF * DDIR)

! now we got tau_w, need to cal z0 use tau_w, then iteration
      Z0 = AFA * UST**2 / G
      TAU_total = RHOA * UST**2
      ZE = Z0/SQRT(1-TAU_wav/TAU_total)
      X = SQRT(G*Z0/AFA)*LOG((10.0+ZE-Z0)/Z0)/CAPA - U

!     written as upstream's test, so that a NaN (TAU_wav > TAU_total) also
!     goes through the bisection, as with upstream's GO TO 100
      IF (.NOT.(ABS(X) .LT. 1E-6)) THEN
         IF (X.GT.0.0) THEN
            A = 0
            B = Z0
         ELSE
            A = Z0
            B = 0.1
         ENDIF

         K = 0
         DO
            Z0 = (A+B)/2
            UST = SQRT(Z0*G/AFA)
            TAU_total = RHOA * UST**2
            ZE = Z0/SQRT(1-TAU_wav/TAU_total)
            X = SQRT(G*Z0/AFA)*LOG((10.0+ZE-Z0)/Z0)/CAPA - U
            IF (X .GT. 0.0) THEN
               B = (A+B)/2
            ELSE
               A = (A+B)/2
            ENDIF
            K = K + 1
            IF (.NOT.(ABS(X) > u*1E-6 .or. X < 0)) EXIT
         END DO
      END IF

      UST = SQRT(Z0*G/AFA)
   END IF

   RETURN

END SUBROUTINE SURF_ROUGH_ECMWF

!------------------------------------------------------------------------------
REAL FUNCTION KUIK(E_AT_FREQ,DTHETA_RAD,CTH,STH,DIAGNOSTICS)
!------------------------------------------------------------------------------

   IMPLICIT NONE(TYPE, EXTERNAL)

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
!  0. Update history
!
!     Jan 3 2013 Initial version by Erick Rogers
!
!  1. Purpose:
!
!     Compute circular rms directional spreading (Kuik et al.)
!
!  2. Method
!
!     Kiuk et al. (JPO 1988), see also Rogers and Wang (2007) and Mardia book
!     referenced therein.
!
!  3. Parameter list:
!
! Type    I/O        Name    Description
!--------------------------------------------------------------------
   REAL, INTENT(IN) ::  E_AT_FREQ(:) !  E(f,theta) for one frequency f
   REAL, INTENT(IN) ::  DTHETA_RAD !  delta_theta
   REAL, INTENT(IN) ::  CTH(:) !  cos(theta)
   REAL, INTENT(IN) ::  STH(:) !  sin(theta)
   LOGICAL, INTENT(IN) ::  DIAGNOSTICS !  Flag for diagnostic output

!  4. Error messages
!
!  5. Called by:
!
!  6. Subroutines used:
!
!  7. Remarks
!
!  8. Structure
!
!  9. Switches
!
! 10. Source code:
!------------------------------------------------------------------------------
! local variables

   INTEGER NDIR,IDIR ! number of directions and counter for directions
   REAL EF ! E(f) at this frequency
   REAL INTEG3,INTEG4,a1,b1,m1,DSPR ! temporary variables for integration
!---------------------------------------------------------------------

   NDIR=SIZE(E_AT_FREQ)

   INTEG3=0.0
   INTEG4=0.0
   EF=0.0
   DO IDIR=1,NDIR
      INTEG3=INTEG3+E_AT_FREQ(IDIR)*CTH(IDIR)*DTHETA_RAD
      INTEG4=INTEG4+E_AT_FREQ(IDIR)*STH(IDIR)*DTHETA_RAD
      EF=EF+E_AT_FREQ(IDIR)*DTHETA_RAD
   END DO
! note that if dtheta_rad is constant, it cancels out, so it can be omitted from this routine
   A1=INTEG3/EF
   B1=INTEG4/EF
   M1=SQRT(A1**2+B1**2)
   DSPR=SQRT(2*(1-M1))

!NRL  IF(DIAGNOSTICS)THEN
!NRL     WRITE(415,*)'% calc_Kuik: using dtheta_rad = ',dtheta_rad,' radians'
!NRL     WRITE(415,*)'% calc_Kuik: DSPR = ',DSPR,' radians'
!NRL  END IF

   KUIK=DSPR

   RETURN
END  FUNCTION KUIK

END MODULE SDSBABANIN
