
!     SWAN/COMPU    file 1 of 5
!
!
!     PROGRAM SWANCOM1.FOR
!
!     This subroutine SWANCOM1 of the main program SWAN
!     includes the next subroutines :
!
!     SWCOMP  (main subroutine for the computational module)              31.02
!     SWOMPU  (carries out computation for one grid point)                31.02
!     SWPRSET (print all the settings used in SWAN run)                   40.80
!     SACCUR  (calculate the accuracy and check if the iteration process
!              can be terminated)
!     INSAC   (initialize the values for the calculation of accuracy)     40.00
!     ACTION  (fill the arrays with the derivatives of the action eq.)
!     SINTGRL (calculate some general wave (integral) parameters)         40.02
!     SOLPRE  (preparation before solving the system)
!     SOLMAT  (solve tri-diagonal system in absence of a current)
!     SOLMT1  (solve tri-diagonal system in presence of a current;
!              almost identical to SOLMAT, however, space in theta can
!              be periodic)
!     SOURCE  (fill the array with the source terms)
!     PHILIM  (limit the change in action density between two iterations)
!     HJLIM   (limit the change in action density between two iterations  40.61
!              based on Hersbach and Janssen limiter)                     40.61
!     RESCALE (remove negative values from action density)
!     SWSIP   (solve penta-diagonal system in spectral space by means     40.23
!              of Stone's SIP solver)                                     40.23
!     SWMTLB  (compute bounds of thread loop)                             40.31
!     SWSTPC  (calculate the accuracy and check if the iteration process  40.41
!              can be terminated based on curvature of Hs)                40.41
!
!     The wave-induced set-up, SETUPP and SETUP2D in upstream swancom1,
!     is in swan_wave_setup.f90: a computation of its own, which shares
!     no data with the routines above.
!
!******************************************************************

MODULE M_CONVERGENCE_SHARED
   IMPLICIT NONE(TYPE, EXTERNAL)
   PRIVATE
   PUBLIC :: SACCUR_HSMN2, SACCUR_SMN2, SACCUR_NINDX
   PUBLIC :: SACCUR_WETGRD, SACCUR_IACCUR
   PUBLIC :: SWSTPC_WETGRD, SWSTPC_IACCUR

   REAL    :: SACCUR_HSMN2 = 0.0
   REAL    :: SACCUR_SMN2  = 0.0
   INTEGER :: SACCUR_NINDX = 0
   INTEGER :: SACCUR_WETGRD = 0
   INTEGER :: SACCUR_IACCUR = 0
   INTEGER :: SWSTPC_WETGRD = 0
   INTEGER :: SWSTPC_IACCUR = 0
END MODULE M_CONVERGENCE_SHARED

module swan_computation
   use swan_build_config, only: timing_enabled
!  Timers are called from multiple procedures, so their interfaces belong at
!  module scope.
   use swan_service_interfaces, only: SWTSTA, SWTSTO
   use swan_diffraction_state, only: diffraction_state_t
   use swan_triad_state, only: triad_state_t
   use swan_snl4_tables, only: snl4_tables_t
   use swan_spectral_powers, only: spectral_powers_t
   use swan_source_workspaces, only: thread_workspaces_t, wcap_workspace_t, &
      dia_workspace_t, fft_workspace_t, point_integrals_t, test_output_t, &
      source_budget_t, iteration_cache_t, system_matrix_t
   use swan_time, only: CHTIME
   use swan_output_settings, only: ERRPTS
   use swan_budget_points, only: BUDGET_AT, budget_everywhere
   implicit none(type, external)
!  Matrix indices and workspace dimensions, previously in SWCOMM3. They are
!  used across several procedures of this module and nowhere else.
   INTEGER :: JABIN
   INTEGER :: JABLK
   INTEGER :: JAOLD
   INTEGER :: JDIS0
   INTEGER :: JDIS1
   INTEGER :: JGEN0
   INTEGER :: JGEN1
   INTEGER :: JLEK1
   INTEGER :: JMAT5
   INTEGER :: JMAT6
   INTEGER :: JMATD
   INTEGER :: JMATL
   INTEGER :: JMATR
   INTEGER :: JMATU
   INTEGER :: JRED0
   INTEGER :: JRED1
   INTEGER :: JTRA0
   INTEGER :: JTRA1
   INTEGER :: MLSWMAT
   INTEGER :: MSWMATR
   LOGICAL :: SWCOMP_STOP_REQUESTED = .FALSE.
   private
!  Entry points used by the driver (SWCOMP) and by the unstructured solver,
!  which reuses the structured sweep building blocks.
   public :: SWCOMP, SWPRSET, SINTGRL, SOLPRE, SOLMAT, SOLMT1, SOURCE
   public :: PHILIM, RESCALE, SWSIP, SWSIP_WORKSPACE, SWDEPCHK
   public :: CLEAR_SWSIP_WORKSPACE, SWSIP_WORKSPACE_IS_CLEAR
!  Work arrays of SWSIP, one set for every OpenMP thread (SWSIP_WORKSPACE)
   REAL, ALLOCATABLE :: SIP_WORK(:,:,:,:), SIP_ROWS(:,:,:), SIP_PACK(:,:)
   INTEGER, ALLOCATABLE :: SIP_BOUNDS(:,:,:)
contains

SUBROUTINE SWCOMP (AC1        ,AC2        , &
   COMPDA     , &
   SPCDIR     ,SPCSIG     , &
   XYTST      , &
   IT         ,KGRPNT     , &
   XCGRID     ,YCGRID     , &
   CROSS      ,DIFFR      ,TRIADS, SNL4, SPECTRAL_POWERS, THREAD_WORKSPACES)

!******************************************************************

   USE swan_number_formatting, ONLY: INTSTR, NUMSTR
   USE swan_avx2_kernels, ONLY: init_avx2_kernels
   USE swan_mpi_backend, ONLY: mpi_backend_enabled
   !$ USE swan_mpi_backend, ONLY: mpi_backend_thread_multiple
   USE swan_parallel, ONLY: SWCOLLECT
   USE swan_propagation, ONLY: DIFPAR, DIFPAR_IN_PARALLEL, SWAPRE, SWAPRE_REFRESH_IN_PARALLEL, &
      SWP_CACHE_PREPARE, SWP_CACHE_REFRESH_IN_PARALLEL
   USE swan_sweep_exchange_backend, ONLY: complete_sweep, &
      complete_sweep_iteration, configure_sweep_layout, &
      configured_sweep_direction, exchange_swan_field, &
      exchange_swan_fields, map_sweep_point, &
      propagation_stencil_length, receive_sweep_row, send_sweep_row, &
      sweep_layout_t
   !$ USE swan_sweep_exchange_backend, ONLY: sweep_exchange_is_jacobi
   USE swan_nonlinear_interactions, ONLY: FAC3WW, FAC4WW, SWBIPM, SWPRE4W
   USE swan_dissipation, ONLY: PLTSRC
   USE swan_wave_setup, ONLY: SETUPP, cleanup_setup_workspace
   USE swan_service_interfaces, ONLY: MSGERR, STRACE, TXPBLA, STPNOW
   USE swan_frequency_range, ONLY: check_frequency_range
   USE swan_stop_extrapolation, ONLY: hs_extrapolation_t
   USE swan_anderson, ONLY: anderson_t
   USE swan_coarse_solution, ONLY: COARSE_SOLUTION
   USE swan_balance_residual, ONLY: balance_residual_t, &
      balance_residual_summary_t, summarize_balance_residual, &
      balance_defect_system, DEFECT_NONE, write_balance_residual, &
      balance_residual_reached
   USE swan_time, ONLY: default_time_context, prepare_thread_timers
   USE swan_diagnostics_level
   USE swan_io_units
   USE swan_number_formatting
   USE swan_run_mode
   USE swan_stencil, ONLY: MICMAX, RDFSIN_MASTER
   USE, INTRINSIC :: IEEE_ARITHMETIC, ONLY: IEEE_SUPPORT_UNDERFLOW_CONTROL, IEEE_SET_UNDERFLOW_MODE, &
      IEEE_GET_UNDERFLOW_MODE
   USE swan_physics_selection
   USE swan_numerics
   USE swan_physical_settings
   USE swan_input_grids, ONLY: VARWI
   USE swan_computational_grid
   USE swan_spectral_grid
   USE swan_compda_layout
   USE swan_math_constants
   USE swan_test_output
   USE swan_propagation_scheme
   USE swan_spherical_geometry
   USE swan_coordinate_offset, ONLY: YOFFS
   USE SwanQCM
   USE M_PARALL
   USE swan_global_grid
   USE m_constants, ONLY: init_constants
   USE m_xnldata
   USE m_fileio
   USE m_propcache, ONLY: prop_cache_reset, swp_cache_reset
   USE swan_fftw_compat, ONLY: cfft2i
   USE swan_esmf_coupling_backend, ONLY: reset_exponential_wind_input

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
!     30.74: IJsbrand Haagsma (Include version)
!     30.75: IJsbrand Haagsma (Bug fix)
!     30.81: Annette Kieftenburg
!     30.82: IJsbrand Haagsma
!     30.90: IJsbrand Haagsma (Equivalence version)
!     31.03: Annette Kieftenburg
!     32.02: Roeland Ris & Cor van der Schelde (1D-version)
!     33.08: W. Erick Rogers (some S&L scheme-related changes)
!     33.10: Nico Booij and Erick Rogers
!     34.01: Jeroen Adema
!     40.00: Nico Booij
!     40.02: IJsbrand Haagsma
!     40.03, 40.13: Nico Booij
!     40.17: IJsbrand Haagsma
!     40.21: Agnieszka Herman
!     40.22: John Cazes and Tim Campbell
!     40.23: Marcel Zijlema
!     40.30: Marcel Zijlema
!     40.31: Tim Campbell and John Cazes
!     40.31: Andre van der Westhuysen
!     40.41: Andre van der Westhuysen
!     40.41: Marcel Zijlema
!     40.41: Andre van der Westhuysen
!     40.59: W. Erick Rogers
!     41.90: Gal Akrish, Pieter Smit and Marcel Zijlema
!
!  1. Updates
!
!     30.72, Nov. 97: Declaration of MSC4MI, MSC4MA, MDC4MI, MDC4MA and
!                     ISTAT removed because they are common and already
!                     declared in the INCLUDE file
!     30.72, Nov. 97: ITERMX can be chosen freely with NUM ACCUR also in dynamic
!                     mode. Default ITERMX=6. Needs extensive testing
!     30.74, Nov. 97: Prepared for version with INCLUDE statements
!     32.02, Jan. 98: Introduced 1D-version
!     30.72, Feb. 98: Introduced generic names XCGRID, YCGRID and SPCSIG for SWAN
!     30.70, Feb. 98: call WINDP0 removed, function taken over by WINDP1
!     30.72, Mar. 98: Current switched off for the first iteration, when
!                     preconditining is required
!     30.72, Mar. 98: Writes the result of the iteration step to the PRINT
!                     file
!     30.75, Mar. 98: Renamed SLOW to SIGLOW, because SLOW was used only locally
!     31.03, Feb. 98: Call SETUPP added, initialisation of array SETPDA
!     30.90, Oct. 98: Introduced EQUIVALENCE POOL-arrays
!     30.82, Oct. 98: Updated description of several variables
!     30.81, Jan. 99: Replaced variable STATUS by IERR (because STATUS is a
!                     reserved word)
!     34.01, Feb. 99: Introducing STPNOW
!     33.08, July 98: some S&L scheme-related changes
!     30.82, July 99: Corrected argumentlist SETUPP
!     40.00, July 99: argument KQUAD removed from call PLTSRC
!     30.82, Sep. 99: Modified messages in case of non-convergence
!     33.10, Jan. 00: minor changes re: the SORDUP scheme
!     40.03, Mar. 00: Ursell number is now array (value for each grid point)
!     40.02, Oct. 00: Avoided real/int conflict by introducing replacing
!                     RWAREA for WAREA in FAC4WW and SETUPP
!     40.13, Mar. 01: comments changed;
!                     order of calling SWAPAR and SPROXY changed
!                     message concerning lack of convergence only to print file
!                     in nonstationary cases
!     40.21, Aug. 01: implementation of diffraction
!     40.22, Sep. 01: WAREA, LWAREA, and RWAREA structures removed        40.22
!                     and replaced with allocated arrays to ease          40.22
!                     OpenMP implementation.                              40.22
!     40.22, Sep. 01: OpenMP directives were added to parallelize the     40.22
!                     outer Y loop for the call to SWOMPU in the sweep    40.22
!                     across the computational grid.                      40.22
!     40.22, Sep. 01: Added logical array LLOCK for thread management     40.22
!                     during parallel operation.  It will not affect      40.22
!                     serial execution.                                   40.22
!     40.22, Sep. 01: Changed array definitions to use the parameter      40.22
!                     MICMAX instead of ICMAX.                            40.22
!     40.17, Dec. 01: Implemented Multiple DIA
!     40.23, Aug. 02: Print of CPU times added
!     40.23, Aug. 02: Print of use of limiter and rescaling
!     40.30, Mar. 03: introduction distributed-memory approach using MPI
!     40.31, Jul. 03: some improvements and corrections w.r.t. OpenMP
!     40.31, Sep. 03: Under-relaxation parameter is set to zero in first
!                     iteration because of the first guess
!     40.41, May  04: Implemented XNL (Webb-Resio-Tracy) method for
!                     quadruplet interactions
!     40.41, Jun. 04: Implementation of curvature-based convergence check
!     40.41, Aug. 04: some code optimization
!     40.41, Oct. 04: common blocks replaced by modules, include files removed
!     40.59, Aug. 07: stencil modification
!     41.90, Oct. 21: adding QC scattering
!
!  2. Purpose
!
!     The aim of this model is to simulate the wave energy in
!     shallow water areas. In the subroutine SWCOMP the main processes
!     taking place in the shallow water zone are determined in
!     several subroutines.
!     The input for this subroutine comes from SWANPRE1 and SWANPRE2.
!     The output is send to the subroutines SWANOUT1 and SWANOUT2.
!     The output consist of some characteristic
!     wave parameters and the wave action density. The equations are
!     all based on the action density N which is a function of the
!     spatial position (x,y), the relative frequency (s) and the
!     spectral direction (d).
!
!  3. Method
!
!     Keywords:
!     Action density, propagation terms, refraction, reflection,
!     white capping, wave breaking, bottom friction, nonlinear
!     and nonhomogeneous wind- and current-fields, wave blocking,
!     fully spectral description, nonlinear wave-wave interaction,
!     higher order upwind schemes, flux limiting, SIP solver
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
! i   XCGRID: Coordinates of computational grid in x-direction            30.72
! i   YCGRID: Coordinates of computational grid in y-direction            30.72
! i/o DIFFR:  diffraction parameter and its x- and y-derivatives in each
!             grid point; computed here by DIFPAR before each iteration
! i/o TRIADS: frequency- and depth-dependent data of the triad
!             interactions; computed here by FAC3WW
! i/o SNL4:   precomputed tables of the quadruplet interactions;
!             computed here by FAC4WW or SWPRE4W
! i   SPECTRAL_POWERS: powers 1 to 6 of the relative frequencies
! i/o THREAD_WORKSPACES: scratch arrays of the source terms, one set per
!             thread (whitecapping, DIA quadruplets, Fourier transforms of
!             the QC scattering); sized and allocated here

   TYPE(diffraction_state_t), INTENT(INOUT) :: DIFFR
   TYPE(triad_state_t), INTENT(INOUT) :: TRIADS
   TYPE(snl4_tables_t), INTENT(INOUT) :: SNL4
   TYPE(spectral_powers_t), INTENT(IN) :: SPECTRAL_POWERS
   TYPE(thread_workspaces_t), INTENT(INOUT) :: THREAD_WORKSPACES
   REAL    SPCDIR(MDC,6)
   REAL    SPCSIG(MSC)
   REAL    XCGRID(MXC,MYC),    YCGRID(MXC,MYC)

!     INTEGERS:
!     --------------------------------------------------------------
!     IC                Dummy variable: ICode gridpoint:
!                       IC = 1  Top or Bottom gridpoint
!                       IC = 2  Left or Right gridpoint
!                       IC = 3  Central gridpoint
!                       Whether which value IC has, depends of the sweep
!                       If necessary, IC can be enlarged by increasing
!                       the array size of ICMAX
!     ITER              Counter of iterations per 4 sweeps for accuracy
!     ITERMX            Maximum number of iterations in model
!     IX                Counter of gridpoints in x-direction
!     IY                Counter of gridpoints in y-direction
!     IS                Counter of relative frequency band
!     IT                Counter in time space
!     ID                Counter of directional distribution
!     IBOT              Indicator for bottom friction
!                       IBOT = 0  no bottom friction dissipation
!                       IBOT = 1  Jonswap bottom dissipation model
!                       IBOT = 2  Dingemans bottom dissipation model
!                       IBOT = 3  Madsen bottom dissipation model
!                       IBOT = 5  bottom dissipation due to ripples
!     ICUR              Indicator for current
!     ISURF             Indicator for wave breaking
!     ITRIAD            Indicator for nonlinear triad interactions
!     IQUAD             Indicator for nonlinear quadruplet interactions
!     IWCAP             Indicator for white capping
!     IWIND             Indicator for which wind generation model is used
!                       IWIND = 1 first generation wind growth model
!                       IWIND = 2 second generation wind growth model
!                       IWIND = 3 third generation wind growth model
!     IREFR             indicator for refraction (can be tuned off)
!     ITFRE             indicator for transport of action in frequency
!                       space
!     ICMAX             Maximum array size for the points in the molecule
!     KSX      input    Dummy variable to get the right sign in the
!                       numerical difference scheme in X-direction
!                       depending on the sweep direction
!     KSY      input    Dummy variable to get the right sign in the
!                       numerical difference scheme in Y-direction
!                       depending on the sweep direction
!     MXC               Maximum counter of gridppoints in x-direction in
!                       computational model: (XLEN/DX + 1 )
!     MYC               Maximum counter of gridppoints in y-direction in
!                       computational model: (YLEN/DY + 1 )
!     MSC               Maximum counter of relative frequency in
!                       computational model
!     MDC               Maximum counter of directional distribution in
!                       computational model (2PI / DDIR + 1)
!     MTC               Maximum counter of the time, i.e.:
!                       (total time in proto type) / (time step)
!     MBOT              Maximum array size for PBOT
!     MSURF             Maximum array size for PSSURF
!     MTRIAD            Maximum array size for PTRIAD
!     MWCAP             Maximum array size for PWCAP
!     MWIND             Maximum array size for PWIND
!     MNISL             Minimum sigma-index occured in applying limiter
!     MXNFL             Maximum number of use of limiter in a spectral
!                       space
!     MXNFR             Maximum number of use of rescaling in a spectral
!                       space
!     NPFL              Number of geographical points in which limiter
!                       is used
!     NPFR              Number of geographical points in which rescaling
!                       is used
!     NVARW             Number of geographical points in which variance
!                       of the Wigner distribution is negative
!     NWETP             Total number of wet gridpoints
!     IDEBUG            Level of debug output:
!                       0 = no output
!                       1 = print of statistics w.r.t. use of limiter
!                           and rescaling
!     I1GRD             Lower index for thread loop over spatial grid     40.31
!     I2GRD             Upper index for thread loop over spatial grid     40.31
!     I1MYC             Lower index for thread loop over y-grid row       40.31
!     I2MYC             Upper index for thread loop over y-grid row       40.31
!
!     REALS:
!     --------------------------------------------------------------
!
!     ALEN              Part of side length of an angle side
!     BETA              Angle between DX end DY
!     BLEN              Part of side length of an angle side
!     DIR               Spectral direction (i.e., ID*DDIR)
!     DX       input    Length of spatial cell in X-direction
!     DY       input    Length of spatial cell in Y-direction
!     DS       input    Width of frequency band (is not constant because
!                       of the logarithmic distribution of the frequency
!     DDIR     input    Width of directional band
!     DT       input    Time step
!     DDX      input    Same as DX but with correct sign depending of the
!                       direction of the sweep (+1. OR -1. ) no input
!     DDY      input    Same as DY but with correct sign depending of the
!                       direction of the sweep (+1. OR -1. ) no input
!     FAC_A             Factor representing the influence of the action-
!                       density depening of the propagation velocity
!     FAC_B             Factor representing the influence of the action-
!                       density depending of the propagation velocity
!     GAMMA             PI - alpha - beta
!     HM                Maximum waveheight (breaking source term)
!     GRAV     input    Gravitational acceleration
!     FRAC              Fraction of total wet points
!
!     one and more dimensional arrays:
!     ---------------------------------
!
!     AC1       4D    Action density as function of D,S,X,Y at time T
!     AC2       4D    (Nonstationary case) action density as function
!                     of D,S,X,Y at time T+DT
!     CGO       2D    Group velocity as function of IC and IS in the
!                     direction of wave propagation in absence of currents
!     CAX       3D    Wave transport velocity in X-direction, function of
!                     (ID,IS,IC)
!     CAY       3D    Wave transport velocity in Y-direction, function of
!                     (ID,IS,IC)
!     CAS       3D    Wave transport velocity in S-direction, function of
!                     (ID,IS,IC)
!     CAD       3D    Wave transport velocity in D-dirction, function of
!                     (ID,IS,IC)
!     COMPDA    3D    array containing depth and other arrays of (IX,IY)  20.39
!                     JDP1    Depth as function of X and Y at time T
!                     JDP2    (Nonstationary case) depth as function of X and Y
!                             at time T+DT
!                     JVX1    X-component of current velocity of X and Y
!                             at time T
!                     JVX2    (Nonstationary case) X-component of current
!                             velocity in (X,Y) at time T+DT
!                     JVY1    Y-component of current velocity in (X,Y)
!                             at time T
!                     JVY2    (Nonstationary case) Y-component of current
!                             velocity in (X,Y) at time T+DT
!                     JWX2    X-component of wind velocity in (X,Y)       40.00
!                             at time T+DT (nonstationary case)           40.00
!                     JWY2    Y-component of wind velocity in (X,Y)       40.00
!                             at time T+DT (nonstationary case)           40.00
!                     JUBOT   Absolute orbital velocity in a gridpoint (IX,IY)
!     SWTSDA    4D    intermediate data computed for the test points;
!                     there are MTSVAR subarrays:
!                     JPWNDD   wind input term (implicit part)
!                     JPWNDS   wind input term (explicit part)
!                     JPWCAP   whitecapping source term
!                     JPBTFR   bottom friction
!                     JPVEGT   vegetation dissipation
!                     JPTURB   turbulent dissipation
!                     JPMUD    fluid mud-induced wave dissipation
!                     JPICE    dissipation by sea ice
!                     JPWBRK   surf breaking
!                     JPSWEL   swell dissipation
!                     JP4S     quadruplet interactions
!                     JP4D     quadruplet interactions
!                     JPTRI    triad interactions
!                     JPBRAG   Bragg scattering
!                     JPQCS    QC scattering
!     ALIMW     1D    Maximum energy by wind growth. This dummy array is
!                     used because the maximum value has to be checked
!                     direct after the solver of the tri-diagonal matrix
!                     see the subroutine SOLMAT
!     GROWW     1D    Check for a certain frequency if the waves are
!                     growing or not in a spectral direction (LOGICAL)
!     HSAC0     2D    Represent the significant wave height at iter-2
!     HSAC1     2D    Represent the significant wave height at iter-1
!     HSAC2     2D    Represent the significant wave height at iter
!     HSDIFC    2D    Represent Hs(iter) - Hs(iter-2) meant for
!                     computation of curvature of Hs
!     IMATDA    2D    Coefficients of main diagonal of matrix
!     IMATLA    2D    Coefficients of lower diagonal of matrix in theta-space
!     IMATUA    2D    Coefficients of upper diagonal of matrix in theta-space
!     IMAT5L    2D    Coefficients of lower diagonal of matrix in sigma-space
!     IMAT6U    2D    Coefficients of upper diagonal of matrix in sigma-space
!     IMATRA    2D    Coefficients of right hand side
!     KWAVE     2D    wavenumber as function of the relative frequency S
!                     and position IC(ix,iy)
!     DMW       2D    mud dissipation rate as function of IC and IS
!     PBOT      1D    Coefficient for the bottom friction models
!     PSURF     1D    Coefficient for the wave breaking model
!     PTRIAD    1D    Coefficient for the triad interaction model
!     PWCAP     1D    Coefficient for the white capping model
!     PWIND     1D    Coefficient for the wind growth model
!     SACC0     2D    Represents the mean wave frequency at iter-2
!     SACC1     2D    Represents the mean wave frequency at iter-1
!     SACC2     2D    Represents the mean wave frequency at iter
!     TMDIFC    2D    Represent Tm(iter) - Tm(iter-2) meant for
!                     computation of curvature of Tm
!     PWTAIL    1D    coefficients for tail of spectrum
!     QTL1      2D    local interpolation factors for triads
!     QTL2      2D    local scaling factors for triads
!     IDCMIN    1D    frequency dependent counter in directional space
!                     no current <---> current
!     IDCMAX    1D    frequency dependent counter in directional space
!                     no current <---> current
!     ISCMIN    1D    frequency dependent counter in frequency space
!                     no current <---> current
!     ISCMAX    1D    frequency dependent counter in frequency space
!                     no current <---> current
!     ANYBIN    2D    Set for a particular bin TRUE or FALSE depending on
!                     propagation velocities within a sweep
!     WWINT     1D    Counters for 4 wave-wave interactions
!     WWAWG     1D    Weight coefficients for the 4 wave-wave interactions
!     WWSWG     1D    Weights coefficients for the 4 wave-wave interactions
!                     for the semi-implicit computation
!     ISLMIN    1D    Lowest sigma-index occured in applying limiter
!     NFLIM     1D    Number of frequency use of limiter in each
!                     geographical point
!     NRSCAL    1D    Number of frequency use of rescaling in each
!                     geographical point
!     IARR      1D    help array of type integer for MPI communication
!     ARR       1D    help array of type real for MPI communication
!     REFLSO    2D    contribution to the source term due to reflection
!     FBD       3D    bottom spectrum for Bragg scattering
!
!     arrays for QC scattering:                                           41.90
!     ---------------
!
!     CGFT            Fourier-transformed modulation of group velocity
!     SIGFT           Fourier-transformed modulation of intrinsic frequency
!     UXFT            u-component of Fourier-transformed modulation of ambient current
!     UYFT            v-component of Fourier-transformed modulation of ambient current
!
!     CFT             Fourier coefficients (FFT)
!     RFT             input data (FFT)
!     SFT             input data (FFT)
!     WFT             work array (FFT)
!     WSAVE           work array (FFT)
!
!     arrays for QC surf breaking:                                        41.91
!     ---------------
!
!     CFD             Fourier coefficients (FFT)
!     WFD             work array (FFT)
!     WSAVD           work array (FFT)
!
!     Coefficients for the arrays:
!     -----------------------------
!                         default
!                         value:
!
!     PBOT(1)   = CFC      0.005    (Collins equation)
!     PBOT(2)   = CFW      0.01     (Collins equation)
!     PBOT(3)   = GAMJNS   0.038    (Jonswap formulation)
!     note: this lower friction value combined with second order polynomial wind drag
!     PBOT(4)   = MF      -0.08     (Madsen equation)
!     PBOT(5)   = KN       0.05     (bottom roughness)
!
!     ISURF                1        (Constant breaking coefficient)
!                          2        (variable breaking coefficient
!                                    according to Nelson (1994))
!     PSURF(1)  = ALFA     1.0      (Battjes Janssen)
!     PSURF(2)  = GAMMA    0.73     (breaking criterium)
!
!     PWCAP(1)  = ALFAWC   2.36e-5  (Empirical coefficient)
!     PWCAP(2)  = ALFAPM   3.02E-3  (Alpha of Pierson Moskowitz frequency)
!
!     PWIND(1)  = CF10     188.0    (second generation wind growth model)
!     PWIND(2)  = CF20     0.59     (second generation wind growth model)
!     PWIND(3)  = CF30     0.12     (second generation wind growth model)
!     PWIND(4)  = CF40     250.0    (second generation wind growth model)
!     PWIND(5)  = CF50     0.0023   (second generation wind growth model)
!     PWIND(6)  = CF60    -0.2233   (second generation wind growth model)
!     PWIND(7)  = CF70     0.       (second generation wind growth model)
!     PWIND(8)  = CF80    -0.56     (second generation wind growth model)
!     PWIND(9)  = RHOAW    0.00125  (density air / density water)
!     PWIND(10) = EDMLPM   0.0036   (limit energy Pierson Moskowitz)
!     PWIND(11) = CDRAG    0.0012   (drag coefficient)
!     PWIND(12) = UMIN     1.0      (minimum wind velocity)
!     PWIND(13) = PMLM     0.13     (  )
!
!     PNUMS(1)  = DREL     relative error in Hs and Tm
!     PNUMS(2)  = DHABS    absolute error in Hs
!     PNUMS(3)  = DTABS    absolute error in Tm
!     PNUMS(4)  = NPNTS    number of points were accuracy is reached
!
!     PNUMS(5)  = NOT USED
!     PNUMS(6)  = CDD      blending parameter for finite differences
!                          in theta space
!     PNUMS(7)  = CSS      blending parameter for finite differences
!                          in sigma space
!     PNUMS(8)  = NUMFRE   numerical scheme in frequency space :
!                          1) implicit scheme
!                          2) explicit scheme CFL limited
!                          3) explicit scheme filter after iteration
!     PNUMS(9)  = DIFFC    if explicit scheme is used, then numerical
!                          diffusion coefficient can be chosen
!     PNUMS(12) = EPS2     termination criterion in relative sense for a
!                          penta-diagonal solver
!     PNUMS(13) = OUTP     request for output for a penta-diagonal solver
!     PNUMS(14) = NITER    maximum number of iterations for a penta-diagonal
!                          solver
!     PNUMS(15) = DHOVAL   global error in Hs
!               = CURVAT   curvature of Hs meant for convergence check
!     PNUMS(16) = DTOVAL   global error in Tm01
!     PNUMS(17) = CDLIM    coefficient of limitation of Ctheta
!     PNUMS(18) = FROUDMAX maximum Froude number for reduction of currents
!     PNUMS(19) = CFL      CFL criterion for option explicit scheme
!                          in frequency space (see PNUMS(8))
!     PNUMS(20) = GRWMX    maximum growth in spectral bin
!
!     PNUMS(21) = STOPC    type of stopping criterion:
!                          0: standard SWAN based on relative and global
!                             errors of Hs and Tm01,
!                          1: based on absolute, relative and curvature
!                             errors of Hs
!
!     PNUMS(30) = ALFA     relaxation parameter for under-relaxation method
!
!     arrays for the 4-wave interactions:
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
!
!  6. Local variables
!

!  7. Common blocks used
!
!
!  8. Subroutines used
!
!     INSAC
!     SWOMPU
!     PLTSRC
!     SETUPP
!     SACCUR
!     SWSTPC
!     SWTSTA
!     SWTSTO
!     SWREDUCE                                                            40.30
!     sweep backend exchange and synchronization services
!     MSGERR : Handles error messages according to severity               40.41
!     NUMSTR : Converts integer/real to string                            40.41
!     TXPBLA : Removes leading and trailing blanks in string              40.41
!     STPNOW : Logical indicating whether program must
!              terminated or not
!
!
!  9. Subroutines calling
!
!     SWANPREn, SWANOUTn
!
! 10. Error messages
!
!     ---
!
! 11. Remarks
!
!     SWCOMP is the main subroutine is and called of the main program SWAN.
!     The main program SWAN is build of three main subroutines:
!
!     1. SWREAD    (preparation of the computation (reading parameters))
!     2. SWCOMP    (computation of the action densities (discussed below))
!     3. SWOUTP    (output of the computation)
!
!     In this part the subroutine SWCOMP is discussed:
!
!     SWCOMP
!     ======
!      |
!      |------+  INSAC                       determine initial values for
!      |                                     accuracy check
!      |
!      |
!      Begin parallel region over threads                                 40.22
!      |
!      |-------+ SWOMPU
!      |       |
!      |       |--------+ SWAPAR             determ. of waveparameters
!      |       |
!      |       |--------+ SPROXY             comp. of propagation
!      |       |                             velocities of energy:
!      |       |                             CAX, CAY
!      |       |
!      |       |--------+ SPROSD             comp. of propagation
!      |       |                             velocities of energy:
!      |       |                             CAS, CAD
!      |       |
!      |       |--------+ WINDP1             compute absolute wind, FPM
!      |       |                             mean wind direction, min. and
!      |       |                             max. counters for the wind,
!      |       |                             wind friction velocity
!      |       |
!      |       |--------+ CNTAIL             Compute contributions to
!      |       |                             spectrum due to high frequency
!      |       |                             tail
!      |       |
!      |       |--------+ SPREDT             predict energy density in
!      |       |                             gridpoints for first
!      |       |                             iteration
!      |       |
!      |       |--------+ SINTGRL            comp. Ub, Etot, Hmax, Qb,    40.02
!      |       |        |                    SME, SMA, SMESPC , SMASPC
!      |       |        |
!      |       |        +-------+ FRABRE     comp. of fraction of         30.77
!      |       |                             breaking waves
!      |       |
!      |       |--------+ SOURCE             comp. of source terms
!      |       |        |
!      |       |        +-------+ SBOT       bottom friction
!      |       |        |
!      |       |        +-------+ SVEG       dissipation due to vegetation
!      |       |        |
!      |       |        +-------+ STURBV     dissipation due to turbulence
!      |       |        |
!      |       |        +-------+ SMUD       fluid mud-induced wave dissipation
!      |       |        |
!      |       |        +-------+ SICE       dissipation by sea ice
!      |       |        |
!      |       |        +-------+ SWCAP      white capping
!      |       |        |
!      |       |        +-------+ SSURF      wave breaking
!      |       |        |
!      |       |        +-------+ SWLTA      nonlinear triad interactions based on LTA
!      |       |        |
!      |       |        +-------+ SWSNL?     nonlinear quadruplet interactions
!      |       |        |
!      |       |        +-------+ SWIND1     first generation wind model
!      |       |                |
!      |       |                + -- WINDP2  compute total wind sea energy o
!      |       |                |    SWIND2  second generation wind model
!      |       |                |
!      |       |                + SWIND3     third generation wind model
!      |       |
!      |       |--------+ ACTION             comp. of ACTION balance eq.
!      |       |        |                    (  @ CAn/@n )
!      |       |        |
!      |       |        +-------+ STIME      comp. of (@AC2/@t)
!      |       |        |
!      |       |        +-------+ STRSX      @[CAX AC2]/@X
!      |       |        |
!      |       |        +-------+ STRSY      @[CAY AC2]/@Y
!      |       |        |
!      |       |        +-------+ STRSS      @[CAS AC2]/@S
!      |       |        |
!      |       |        +-------+ STRSD      @[CAD AC2]/@D
!      |       |
!      |       |--------+ SOLMAT             solve the matrix which is
!      |       |                             filled in SOURCE and ACTION
!      |       |
!      |       |--------+ FILIMP             filter the frequency spectrum
!      |       |   |                         in presence of a current using
!      |       |   |                         a diffusion model (important for
!      |       |   |                         wave blocking) -->IMPLICIT SCHEME
!      |       |   |
!      |       |   |----+ DIFSOL             The matrix filled in FILIMP is
!      |       |                             solved for each direction separately
!      |       |
!      |       |--------+ WINDP3             Limit the energy spectrum
!      |                                     for first and second
!      |                                     generation wind model
!      |
!      |
!      End parallel region over threads                                   40.22
!      |
!      |-------+ PLTSRC                      write sourceterm after an
!      |                                     iteration to a file SOURCE
!      |
!      |-------+ SACCUR / SWSTPC             check accuracy of the comp.
!      |
!     END SWCOMP
!
!
! 12. Structure
!
!     The numerical procedure in SWAN is based on the four-direction
!     point Gauss-Seidel technique with the following
!
!       {**************************************************************}
!       {           definition of the sweep directions                 }
!       {                                                              }
!       {                   \         N         /                      }
!       {     swp_NW = 4     _\|      |      |/_   swp_EN = 3          }
!       {                             |                                }
!       {                             |                                }
!       {             W --------------------------- E  (0 degrees,id=1)}
!       {                             |                                }
!       {                   __.       |      .__                       }
!       {     swp_WS = 1     /|       |      |\    swp_SE = 2          }
!       {                  /          S         \                      }
!       {                                                              }
!       {**************************************************************}
!       {                                                              }
!       { swp_NW:         *  ksy=+1   swp_EN:        *  ksy=+1         }
!       {                 |                          |                 }
!       {                 |  -dy                -dy  |                 }
!       {            dx   |                          |  -dx            }
!       {       *---------o  IX,IY            IX,IY  o--------*        }
!       {     ksx=-1                                    ksx=+1         }
!       {                                                              }
!       {                                                              }
!       { swp_WS:    dx               swp_SE:           -dx            }
!       {       *---------o  IX,IY            IX,IY  o--------*        }
!       {       ksx=-1    |                          |     ksx=+1      }
!       {                 |  dy                  dy  |                 }
!       {                 |                          |                 }
!       {                 *  ksy=-1                  *  ksy=-1         }
!       {**************************************************************}
!
!     ----------------------------------------------------------
!     Call INSAC to give values to HSACC and SACC meant for accuracy check
!     ----------------------------------------------------------
!     For IT = 1 to end of computation time (MTC), do,
!
!       If accuracy <= given tolerance, then do iteration,
!
!         -----------------------------------------------------
!         give argument for sweep : swpdir = 1
!         KSX = -1         DDX = +DX.
!         KSY = -1         DDY = +DY.
!         give number of direction a start and an end value:
!         For IY=2 to MYC and IX=2 to MXC, do,
!            Call SWOMPU to compute the wave field
!         -----------------------------------------------------
!         give argument for sweep : swpdir = 2
!         KSX = +1         DDX = -DX.
!         KSY = -1         DDY = +DY.
!         give number of direction a start and an end value:
!         For IX=MXC-1 to 1 and IY=2 to MYC, do,
!            Call SWOMPU to compute the wave field
!         -----------------------------------------------------
!         give argument for sweep : swpdir = 3
!         KSX = +1.         DDX = -DX.
!         KSY = +1.         DDY = -DY.
!         give number of direction a start and an end value:
!         For IY=MYC-1 to 1 and IX=MXC-1 to 1, do,
!            Call SWOMPU to compute the wave field
!         -----------------------------------------------------
!         give argument for sweep : swpdir = 4
!         KSX = -1         DDX = +DX.
!         KSY = +1         DDY = -DY.
!         give number of direction a start and an end value:
!         For IX=2 to MXC and IY=MYC-1 to 1, do,
!            Call SWOMPU to compute the wave field
!         ----------------------------------------------------
!     CALL PLTSRC to write the source term to a file
!     ----------------------------------------------------
!     CALL SACCUR / SWSTPC to check the accuracy of the computation
!     --------------------------------------------------------
!     End of SWCOMP
!     --------------------------------------------------------
!
! 13. Source text
!
!     ************************************************************************
!     *                                                                      *
!     *                  MAIN SUBROUTINE OF COMPUTATIONAL PART               *
!     *                                                                      *
!     *                               -- SWCOMP --                           *
!     *                                                                      *
!     *                Definition of variables in main program               *
!     *                                                                      *
!     ************************************************************************

   INTEGER :: ITER  ,IX    ,IY    ,IS    ,IT
   INTEGER :: IP, IDC, ISC
   INTEGER :: KSX   ,KSY   ,SWPDIR
   INTEGER :: INOCNV
   INTEGER :: INOCNT

   REAL ::  DDX   ,DDY   ,ACCUR ,XIS

   LOGICAL :: PRECOR, SETUP_CONVERGED
!     DEPTH_NAN   true once the set-up has given a NaN water depth
   LOGICAL :: DEPTH_NAN

   INTEGER :: MNISL, MXNFL, MXNFR, NPFL, NPFR, NVARW, NWETP
   INTEGER, PARAMETER :: IDEBUG=0
   REAL    :: FRAC

   INTEGER   ISTAT, IF1, IL1
   CHARACTER(LEN=20) CHARS(1)
   CHARACTER(LEN=80) MSGSTR

   INTEGER IARR(10)
   REAL     ARR(10)
   REAL     VARW

   INTEGER JDUM, LSTCP, ISWP
   INTEGER II, IX1, IX2, IY1, IY2
   LOGICAL ROW_ACTIVE, STOP_REQUESTED
   TYPE(sweep_layout_t) :: SWEEP_LAYOUT

!     Add variables for the XNL interface (quadruplet interaction)        40.41
   INTEGER :: IXGRID, IXQUAD, IQERR

   INTEGER :: XYTST(2*NPTST)
   INTEGER :: KGRPNT(MXC,MYC)
   INTEGER :: CROSS(2,MCGRD)

   REAL     AC2(MDC,MSC,MCGRD)     , &
      AC1(MDC,MSC,MCGRD)     , &
      COMPDA(MCGRD,MCMVAR)

   INTEGER, DIMENSION(:), ALLOCATABLE, TARGET :: IDCMIN, IDCMAX, &
      ISCMIN, ISCMAX, MASKLO, MASKHI
   TYPE(spectral_window_t) :: SPECTRAL_WINDOW
   TYPE(iteration_cache_t) :: ITERATION_CACHE

   REAL, DIMENSION(:,:,:), ALLOCATABLE, TARGET :: MEMNL4
   REAL, DIMENSION(:,:,:), ALLOCATABLE, TARGET :: MEMBRG
   REAL, DIMENSION(:,:,:), ALLOCATABLE, TARGET :: MEMQCM
   REAL, DIMENSION(:,:,:), ALLOCATABLE, TARGET :: MEMQCB
   REAL, DIMENSION(:,:,:), ALLOCATABLE, TARGET :: MEMSINA
   REAL, DIMENSION(:,:,:), ALLOCATABLE, TARGET :: MEMSINB

   REAL, DIMENSION(:,:,:), ALLOCATABLE :: FBD

   REAL, DIMENSION(:), ALLOCATABLE :: HSAC1,HSAC2,SACC1,SACC2
!     NUMERIC FREEZE: FROZEN says which grid points are left out of the next
!     iteration, QUIET whose wave height changed less than FREEZE_TOL in the
!     last one; FREEZE_ON whether the option applies to this computation.
!     In a nonstationary computation CALM_ON says whether a grid point
!     without waves is left out (see CALM_STENCIL). A bin counts as empty
!     below CALM_EPS; CALM_HOT1 and CALM_HOT2 say which points have a bin
!     above it in AC1 and in AC2; CALM_AC1 says whether the old action
!     density is kept in AC1 (more than one iteration, or S&L), as SWAN
!     only then allocates it. CALM_DONE marks the points whose last
!     update had only empty input, so that what SWOMPU stored for them
!     still holds. CALM_IX1 to CALM_IY2 bound the points of this process
!     outside the halo.
   LOGICAL, DIMENSION(:), ALLOCATABLE :: FROZEN, QUIET
   LOGICAL, DIMENSION(:), ALLOCATABLE :: CALM_HOT1, CALM_HOT2
   LOGICAL, DIMENSION(:), ALLOCATABLE, SAVE :: CALM_DONE
   LOGICAL :: FREEZE_ON, CALM_ON, CALM_AC1, CALM_PT, NEED_ACC
   REAL :: FREEZE_TOL, CALM_EPS
   INTEGER :: NFROZEN, IXN, IYN, IPN, NPTST_ANY, NCALM, NCALM_T
   INTEGER :: CALM_IX1, CALM_IX2, CALM_IY1, CALM_IY2
   REAL, DIMENSION(:), ALLOCATABLE :: HSAC0,HSDIFC
   REAL, DIMENSION(:), ALLOCATABLE :: SACC0,TMDIFC

   REAL, DIMENSION(:,:), ALLOCATABLE :: SETPDA

   REAL, ALLOCATABLE :: SWTSDA(:,:,:,:)

   REAL, DIMENSION(:,:), ALLOCATABLE :: QTL1, QTL2
   REAL, DIMENSION(:,:), ALLOCATABLE :: SPHER_COS, SPHER_TANR

   !$ INTEGER, ALLOCATABLE :: ROW_DONE(:,:)
   !$ INTEGER :: ROW_IDX, UPWIND_ROW, U_POS, PREV_DONE, SPIN_CNT, NINNER_MAX
   !$ LOGICAL :: USE_TILED_SWEEP
   !$ INTEGER :: NTHR_SWEEP, NX_SWP, NY_SWP, TX_BLK, TY_BLK, NTX, NTY
   !$ INTEGER :: N_TILES_TOTAL, TILES_DONE, Q_HEAD, Q_TAIL, TILE_EPOCH
   !$ INTEGER :: TX, TY, U_TILE, V_TILE, TILES_LEFT, SEEN_EPOCH, CUR_EPOCH
   !$ INTEGER, ALLOCATABLE :: TILE_DEPS(:,:), READY_TX(:), READY_TY(:)
   LOGICAL :: UNDERFLOW_WAS_GRADUAL, OBST_DIRTY
   INTEGER :: IGP_SWEEP
   INTEGER :: IX_NEXT, IY_NEXT
   LOGICAL :: NEXT_ACTIVE

   INTEGER, ALLOCATABLE :: ISLMIN(:), NFLIM(:), NRSCAL(:)

!     Defect of the action balance, accumulated per grid point during the
!     sweeps and reduced once per iteration; see swan_balance_residual.
   TYPE(balance_residual_t) :: BALANCE_RESIDUAL
   TYPE(balance_residual_summary_t) :: RESIDUAL_SUMMARY
   LOGICAL, ALLOCATABLE :: RESIDUAL_COUNTED(:)
   LOGICAL :: RESIDUAL_SUPPORTED, RESIDUAL_REACHED
!     extrapolated change of Hs (NUMERIC EXTRAP); see swan_stop_extrapolation
   TYPE(hs_extrapolation_t) :: HS_EXTRAPOLATION
!     Anderson acceleration (NUMERIC ANDERSON); see swan_anderson
   TYPE(anderson_t) :: ANDERSON
   INTEGER :: RX1, RX2, RY1, RY2
!
!     Add variables for OMP thread parameters.                            40.31
   !$ INTEGER, EXTERNAL :: OMP_GET_NUM_THREADS, OMP_GET_THREAD_NUM
   !$ INTEGER, EXTERNAL :: OMP_GET_MAX_THREADS
   INTEGER :: THREAD_COUNT, THREAD_INDEX
!     What a thread keeps from one grid point to the next. Each thread has
!     its own copy, which starts with the value of the first thread before
!     the parallel region (TESTFL_MASTER, RDFSIN_MASTER); at the end the
!     first thread puts its copy back there.
!     TESTFL : whether the grid point that the thread computed last is a
!              test point; SWOMPU sets it, SACCUR prints on it
!     RDFSIN : reduction factor per frequency for the ST6 wind input;
!              SWIND_DBYB computes it at a grid point and
!              SURF_ROUGH_ECMWF reads it at the next
   LOGICAL :: TESTFL
   REAL, ALLOCATABLE :: RDFSIN(:)
   INTEGER I1GRD,I2GRD,I1MYC,I2MYC

   INTEGER, SAVE :: IENT = 0
   INTEGER MSTPDA, KWIND, KWCAP, KQUAD, IYSTEP, IJ, IK, ID
   REAL ALFAT, GRWOLD

   INTEGER IERR

!     The QC-scattering and surf-breaking Fourier arrays live in the
!     per-thread FFT workspace; SWCOMP only keeps the error status here.

!-----------------------------------------------------------------------
!                      End of variable definition
!-----------------------------------------------------------------------

   IF (LTRACE) CALL STRACE (IENT,'SWCOMP')
   CALL init_avx2_kernels()

   KWIND  = 0
   KWCAP  = 0
   KQUAD  = 0
   ALFAT  = 0.
   GRWOLD = 0.

   THREAD_COUNT = 1
   !$ THREAD_COUNT = OMP_GET_MAX_THREADS()
   CALL THREAD_WORKSPACES%ENSURE_STRUCTURED(THREAD_COUNT)
!     every thread of the parallel region below needs its own timers
   IF (timing_enabled) CALL prepare_thread_timers()

   IF (IT .EQ. 1 .AND. ITEST.GE.1) CALL SWPRSET (SPCSIG,SPCDIR, &
      TRIADS%collinear)

!     *** print test points ***

   IF (NPTST.GT.0) THEN
      do II = 1, NPTST
         WRITE(PRINTF,"(' Test points :',3I5)") II, XYTST(2*II-1)+MXF-2, XYTST(2*II)+MYF-2
      end do
   ENDIF

!     *** prepare ranges of spectral space, constants and      ***        40.41
!     *** weight factors for nonlinear 4 wave interactions     ***        40.41
!                                                                         40.41
   IF (timing_enabled) CALL SWTSTA(135)
   IF ( IQUAD.GE.1 ) THEN
!        --- cache the DIA coefficients once in every thread workspace.
!            The tables are read-only inside the parallel region (SOURCE
!            works on its own WWINTL/WWINT4 copies), so filling all
!            workspaces sequentially before the region preserves the
!            single shared calculation bit for bit.
      DO II = 1, THREAD_COUNT
         IF ( IQUAD.EQ.4 ) THEN
!            --- cache the MDIA coefficients once and set the widest
!                spectral range over all quadruplets
            CALL SWPRE4W (XIS, &
               THREAD_WORKSPACES%STRUCTURED(II)%SOURCE%DIA%SNLC1 , &
               THREAD_WORKSPACES%STRUCTURED(II)%SOURCE%DIA%DAL1  , &
               THREAD_WORKSPACES%STRUCTURED(II)%SOURCE%DIA%DAL2  , &
               THREAD_WORKSPACES%STRUCTURED(II)%SOURCE%DIA%DAL3  ,SPCSIG, &
               THREAD_WORKSPACES%STRUCTURED(II)%SOURCE%DIA%WWINT , &
               THREAD_WORKSPACES%STRUCTURED(II)%SOURCE%DIA%WWAWG , &
               THREAD_WORKSPACES%STRUCTURED(II)%SOURCE%DIA%WWSWG, SNL4 )
         ELSE
            CALL FAC4WW (XIS, &
               THREAD_WORKSPACES%STRUCTURED(II)%SOURCE%DIA%SNLC1 , &
               THREAD_WORKSPACES%STRUCTURED(II)%SOURCE%DIA%DAL1  , &
               THREAD_WORKSPACES%STRUCTURED(II)%SOURCE%DIA%DAL2  , &
               THREAD_WORKSPACES%STRUCTURED(II)%SOURCE%DIA%DAL3  ,SPCSIG, &
               THREAD_WORKSPACES%STRUCTURED(II)%SOURCE%DIA%WWINT , &
               THREAD_WORKSPACES%STRUCTURED(II)%SOURCE%DIA%WWAWG , &
               THREAD_WORKSPACES%STRUCTURED(II)%SOURCE%DIA%WWSWG, SNL4 )
         ENDIF
      ENDDO
   ENDIF
   IF (timing_enabled) CALL SWTSTO(135)
!     Wave number and group velocity depend only on the depth: cache them
!     once before FAC3WW so both triads and the sweeps reuse the same tables.
!     When LSETUP > 0, SETUPP updates DEP2 after each outer iteration and
!     SWAPRE_REFRESH_IN_PARALLEL refreshes only the points whose depth changed.
   IF (timing_enabled) CALL SWTSTA(101)
   IF ( PROPSC.EQ.3 .AND. NSTATC.GT.0 .AND. (DYNDEP .OR. IMUD.EQ.1) ) THEN
      CALL SWAPRE ( COMPDA(1,JDP2), COMPDA(1,JMUDL2), SPCSIG, &
         DEP_OLD=COMPDA(1,JDP1), MUDL_OLD=COMPDA(1,JMUDL1) )
   ELSE
      CALL SWAPRE ( COMPDA(1,JDP2), COMPDA(1,JMUDL2), SPCSIG )
   END IF
   IF (timing_enabled) CALL SWTSTO(101)
!
!     --- store frequency- and space-dependent data for triads            42.01
   IF (timing_enabled) CALL SWTSTA(134)
   IF ( ITRIAD.GT.0 ) THEN
      IF (IT.EQ.1 .OR. DYNDEP) CALL FAC3WW (COMPDA(1,JDP2), SPCSIG, &
         TRIADS)
   ENDIF
   IF (timing_enabled) CALL SWTSTO(134)
!                                                                         40.22
! *** Indexing and bounds for SWMAT arrays                                40.22

   JMATD = 1
   JMATR = 2
   JMATL = 3
   JMATU = 4
   JMAT5 = 5
   JMAT6 = 6
   JDIS0 = 7
   JDIS1 = JDIS0+MDISP
   JGEN0 = JDIS1+MDISP
   JGEN1 = JGEN0+MGENR
   JRED0 = JGEN1+MGENR
   JRED1 = JRED0+MREDS
   JTRA0 = JRED1+MREDS
   JTRA1 = JTRA0+MTRNP
   JAOLD = JTRA1+MTRNP
   JLEK1 = JAOLD+1
   MSWMATR = JLEK1
   JABIN = 1
   JABLK = 2
   MLSWMAT = 2

! *** Stencil width for this sweep (per-thread width travels with the
!     explicit stencil context passed to every kernel)
   LSTCP = propagation_stencil_length(PROPSC)

   IF (timing_enabled) CALL SWTSTA(101)
!
!----------------------------------------------------------------------   40.22
!     Begin allocate shared arrays.                                       40.22
!----------------------------------------------------------------------   40.22

   ALLOCATE(HSAC1(MCGRD))
   ALLOCATE(FROZEN(MCGRD), QUIET(MCGRD))
   FROZEN = .FALSE.
!     NUMERIC FREEZE applies to a stationary run without test points, and
!     not with the extrapolated stopping test (EXTRAP), which judges the
!     change of Hs that a point left out would not show. It does not go
!     with Anderson acceleration either, which changes the spectrum of
!     every point after the iteration, also of a point that the next
!     iteration would leave out; nor with a repeating grid, where the
!     neighbours of a point at the edge lie at the other side of the grid.
!     The balance residual keeps the defect of a point left out from its
!     last computation. Elsewhere every point is computed in every
!     iteration.
!     NPTST counts the test points of this MPI process only. FREEZE and the
!     choice of NEED_ACC below decide on exchanges and reductions that every
!     process must make alike, so they ask whether any process has one.
   NPTST_ANY = NPTST
   CALL SWREDUCE (NPTST_ANY, 1, SWMAX)
   FREEZE_ON = PNUMS(PNUMS_FREEZE).GT.0. .AND. NSTATC.EQ.0 .AND. NPTST_ANY.EQ.0 .AND. &
      .NOT.PNUMS(PNUMS_EXTRAP).GT.0. .AND. .NOT.PNUMS(PNUMS_AAM).GT.0. .AND. &
      KREPTX.EQ.0
!     A grid point without wind whose update reads only spectra without
!     waves stays without waves, so it is left out (see CALM_STENCIL).
!     When every wet point has wind, no point can ever be calm; turn the
!     check off so the sweep does not scan AC1/AC2 at every point visit.
   CALM_ON = PNUMS(PNUMS_FREEZE).GT.0. .AND. NSTATC.EQ.1 .AND. NPTST_ANY.EQ.0
   IF (CALM_ON .AND. IWIND.GT.0) THEN
      IF (.NOT.VARWI) THEN
         IF (U10.NE.0.) CALM_ON = .FALSE.
      ELSE
         CALM_ON = .FALSE.
         DO IP = 2, MCGRD
            IF (COMPDA(IP,JDP2).GT.DEPMIN .AND. &
               COMPDA(IP,JWX2).EQ.0. .AND. COMPDA(IP,JWY2).EQ.0.) THEN
               CALM_ON = .TRUE.
               EXIT
            END IF
         END DO
      END IF
   END IF
!     CALM_DONE is kept up to date only while CALM_ON is set. After a step
!     without the check it no longer says how each point was last updated,
!     so it starts again from nothing.
   IF (.NOT.CALM_ON .AND. ALLOCATED(CALM_DONE)) DEALLOCATE(CALM_DONE)
!     NEED_ACC says whether SWSTPC (or SACCUR) runs after each iteration.
!     A nonstationary step of one iteration under STOPC reads its result
!     only for the output of DHSIGN or DRTM01, at a test point, and for
!     the breaker index of BKD, which stops changing once the accuracy of
!     [bkdacc] is reached; otherwise it is left out.
   NEED_ACC = .NOT.(NSTATC.EQ.1 .AND. ITERMX.EQ.1 .AND. PNUMS(PNUMS_STOPTY).EQ.1. .AND. &
      .NOT.LDHS .AND. .NOT.FREEZE_ON .AND. NPTST_ANY.EQ.0 .AND. ITEST.LT.10 .AND. &
      .NOT.(MODGAM .AND. ISURF.EQ.6))
   IF (CALM_ON) THEN
      IF (ALLOCATED(CALM_DONE)) THEN
         IF (IT.LE.1 .OR. SIZE(CALM_DONE).NE.MCGRD) DEALLOCATE(CALM_DONE)
      END IF
      IF (.NOT.ALLOCATED(CALM_DONE)) THEN
         ALLOCATE(CALM_DONE(MCGRD))
         CALM_DONE = .FALSE.
      END IF
   END IF
   NCALM = 0
   ACCUR = 0.
!     A point counts as settled when its wave height changes a hundred
!     times less than the stopping criterion of the deck allows, and never
!     by more than [tol]: with the default [drel] of 0.01 that is the
!     default [tol] of 1E-4, and a deck that asks for a stricter [drel]
!     gets a stricter test.
   FREEZE_TOL = MIN(PNUMS(PNUMS_FREEZE), 0.01*PNUMS(PNUMS_DREL))
!     A bin counts as empty below the level at which a spectrum with all its
!     bins at that level has a wave height of FREEZE_TOL. A point that is
!     left out keeps bins below that level where its update would have put
!     bins below it as well, so the wave height nowhere changes by more
!     than about FREEZE_TOL.
   IF (CALM_ON) THEN
      CALM_AC1 = ITERMX.GT.1 .OR. PROPSC.EQ.3
      CALM_EPS = (0.25*FREEZE_TOL)**2 / (FRINTF*DDIR*REAL(MDC)*SUM(SPCSIG(1:MSC)**2))
      ALLOCATE(CALM_HOT1(MCGRD), CALM_HOT2(MCGRD))
      CALM_IX1 = 1
      IF (.NOT.LMXF) CALM_IX1 = 1+IHALOX
      CALM_IX2 = MXC
      IF (.NOT.LMXL) CALM_IX2 = MXC-IHALOX
      CALM_IY1 = 1
      IF (.NOT.LMYF) CALM_IY1 = 1+IHALOY
      CALM_IY2 = MYC
      IF (.NOT.LMYL) CALM_IY2 = MYC-IHALOY
   END IF
   ALLOCATE(HSAC2(MCGRD))
   ALLOCATE(SACC1(MCGRD))
   ALLOCATE(SACC2(MCGRD))
   ALLOCATE(HSAC0(MCGRD))
   ALLOCATE(HSDIFC(MCGRD))
   ALLOCATE(SACC0(MCGRD))
   ALLOCATE(TMDIFC(MCGRD))

   ALLOCATE(ISLMIN(MCGRD))
   ALLOCATE(NFLIM(MCGRD))
   ALLOCATE(NRSCAL(MCGRD))
   IF (KSPHER.GT.0) THEN
      ALLOCATE(SPHER_COS(MXC,MYC), SPHER_TANR(MXC,MYC))
      DO IY = 1, MYC
         DO IX = 1, MXC
            SPHER_COS(IX,IY)  = COS(DEGRAD*(YCGRID(IX,IY)+YOFFS))
            SPHER_TANR(IX,IY) = TAN(DEGRAD*(YCGRID(IX,IY)+YOFFS)) / REARTH
         END DO
      END DO
   ELSE
      ALLOCATE(SPHER_COS(0,0), SPHER_TANR(0,0))
   END IF

   IF ( IQUAD .GE. 1) THEN
!       *** quadruplets ***
      IF ( IQUAD .GE. 3 ) THEN
!         *** prior to every iteration full directional domain ***
         ALLOCATE(MEMNL4(MDC,MSC,MCGRD),STAT=ISTAT)
         IF ( ISTAT.NE.0 ) THEN
            CHARS(1) = NUMSTR(ISTAT,RNAN,'(I6)')
            CALL TXPBLA(CHARS(1),IF1,IL1)
            MSGSTR = &
               'Allocation problem: array MEMNL4 and return code is '// &
               CHARS(1)(IF1:IL1)
            CALL MSGERR ( 4, MSGSTR )
            RETURN
         END IF
      ELSE
!       *** iquad < 3 ***                                                 40.22
         ALLOCATE(MEMNL4(0,0,0))
      END IF
   ELSE
!       *** no quadruplets ***
      ALLOCATE(MEMNL4(0,0,0))
   ENDIF

   IF ( IBRAG.EQ.3 ) THEN
!        *** prior to every iteration full directional domain ***
      ISTAT=0
      ALLOCATE(MEMBRG(MDC,MSC,MCGRD),STAT=ISTAT)
      IF ( ISTAT.NE.0 ) THEN
         CHARS(1) = NUMSTR(ISTAT,RNAN,'(I6)')
         CALL TXPBLA(CHARS(1),IF1,IL1)
         MSGSTR = &
            'Allocation problem: array MEMBRG and return code is '// &
            CHARS(1)(IF1:IL1)
         CALL MSGERR ( 4, MSGSTR )
         RETURN
      END IF
   ELSE
      ALLOCATE(MEMBRG(0,0,0))
   END IF

   IF ( IQCM.GT.0 ) THEN
!        *** prior to every iteration full directional domain ***
      ISTAT=0
      ALLOCATE(MEMQCM(MDC,MSC,MCGRD),STAT=ISTAT)
      IF ( ISTAT.NE.0 ) THEN
         CHARS(1) = NUMSTR(ISTAT,RNAN,'(I6)')
         CALL TXPBLA(CHARS(1),IF1,IL1)
         MSGSTR = &
            'Allocation problem: array MEMQCM and return code is '// &
            CHARS(1)(IF1:IL1)
         CALL MSGERR ( 4, MSGSTR )
         RETURN
      END IF
   ELSE
      ALLOCATE(MEMQCM(0,0,0))
   END IF

   IF ( ISURF.GT.0 .AND. IGEN.EQ.4 ) THEN
!        *** prior to every iteration full directional domain ***
      ISTAT=0
      ALLOCATE(MEMQCB(MDC,MSC,MCGRD),STAT=ISTAT)
      IF ( ISTAT.NE.0 ) THEN
         CHARS(1) = NUMSTR(ISTAT,RNAN,'(I6)')
         CALL TXPBLA(CHARS(1),IF1,IL1)
         MSGSTR = &
            'Allocation problem: array MEMQCB and return code is '// &
            CHARS(1)(IF1:IL1)
         CALL MSGERR ( 4, MSGSTR )
         RETURN
      END IF
   ELSE
      ALLOCATE(MEMQCB(0,0,0))
   END IF

   IF ( IWIND.EQ.8 ) THEN
!        *** prior to every iteration full directional domain ***
!        Linear wind input (SWIND0_NRL) is merged into MEMSINB inside
!        SWIND_DBYB via a local 2D buffer in SOURCE, so MEMSINA does not
!        need a 3D grid-sized allocation.
      ISTAT=0
      ALLOCATE(MEMSINA(0,0,0))
      ALLOCATE(MEMSINB(MDC,MSC,MCGRD),STAT=ISTAT)
      IF ( ISTAT.NE.0 ) THEN
         CHARS(1) = NUMSTR(ISTAT,RNAN,'(I6)')
         CALL TXPBLA(CHARS(1),IF1,IL1)
         MSGSTR = &
            'Allocation problem: array MEMSIN and return code is '// &
            CHARS(1)(IF1:IL1)
         CALL MSGERR ( 4, MSGSTR )
         RETURN
      END IF
   ELSE
      ALLOCATE(MEMSINA(0,0,0))
      ALLOCATE(MEMSINB(0,0,0))
   END IF

!     *** Padded per-row progress counter and tile wavefront buffers      40.22
   CALL SWSIP_WORKSPACE
   !$ ALLOCATE(ROW_DONE(16, MAX(1, MAX(MXC, MYC))))
   !$ ALLOCATE(TILE_DEPS(MAX(1,(MXC+3)/4), MAX(1,(MYC+3)/4)))
   !$ ALLOCATE(READY_TX(MAX(1,(MXC+3)/4)*MAX(1,(MYC+3)/4)))
   !$ ALLOCATE(READY_TY(MAX(1,(MXC+3)/4)*MAX(1,(MYC+3)/4)))
!

!     A residual threshold the solver cannot honour must stop the run: an
!     ignored stopping criterion looks exactly like a satisfied one.
   RESIDUAL_SUPPORTED = balance_defect_system().NE.DEFECT_NONE
   IF (PNUMS(PNUMS_RESTOL).GT.0. .AND. .NOT.RESIDUAL_SUPPORTED) THEN
      CALL MSGERR ( 4, 'NUMERIC RESIDUAL is not available with a current '// &
         'or time-varying depth and a scheme in frequency space' )
      RETURN
   END IF
   RESIDUAL_REACHED = .TRUE.
   IF (PNUMS(PNUMS_RESTOL).GE.0.) THEN
      CALL BALANCE_RESIDUAL%start(MCGRD)
      ALLOCATE(RESIDUAL_COUNTED(MCGRD))
   END IF
   IF (PNUMS(PNUMS_EXTRAP).GT.0.) THEN
      IF (NSTATC.EQ.0) THEN
         CALL HS_EXTRAPOLATION%start(NINT(PNUMS(PNUMS_EXTRAP)), MCGRD)
      ELSE
         CALL MSGERR (1, 'NUMERIC EXTRAP applies to stationary computations only; ignored')
      END IF
   END IF
   IF (PNUMS(PNUMS_AAM).GT.0.) THEN
      IF (NSTATC.EQ.0) THEN
         CALL ANDERSON%start(NINT(PNUMS(PNUMS_AAM)), PNUMS(PNUMS_AABETA), COMPDA(:,JDP2), KGRPNT)
      ELSE
         CALL MSGERR (1, 'NUMERIC ANDERSON applies to stationary computations only; ignored')
      END IF
   END IF

   ALLOCATE(SWTSDA(MDC,MSC,NPTSTA,MTSVAR))
   SWTSDA = 0.

!     *** In case of SETUP expand array for setup data ***                32.02

   IF (LSETUP.GT.0) THEN
      MSTPDA = 23
      ALLOCATE(SETPDA(MCGRD,MSTPDA))
   ELSE
      ALLOCATE(SETPDA(0,0))
   END IF

!----------------------------------------------------------------------   40.22
!     End allocate shared arrays.                                         40.22
!----------------------------------------------------------------------   40.22
!
!----------------------------------------------------------------------   40.31
!     Begin initialization of shared arrays.                              40.31
!----------------------------------------------------------------------   40.31

   HSAC1 = 99999.
   HSAC2 = 0.
   SACC1 = 0.
   SACC2 = 0.
   HSAC0 = 0.
   HSDIFC= 0.
   SACC0 = 0.
   TMDIFC= 0.
   IF ( IQUAD.GE.3 ) MEMNL4 = 0.
   IF ( IBRAG.EQ.3 ) MEMBRG = 0.
   IF ( IQCM .GT.0 ) MEMQCM = 0.
   IF ( ISURF.GT.0 .AND. IGEN.EQ.4 ) MEMQCB = 0.
   IF ( IWIND.EQ.8 ) MEMSINB = 0.
   IF ( LSETUP.GT.0 ) SETPDA = 0.

!----------------------------------------------------------------------   40.31
!     End initialization shared arrays.                                   40.31
!----------------------------------------------------------------------   40.31

   IF (timing_enabled) CALL SWTSTO(101)
!
!     *** call initialization procedure of XNL to create *.BQF ***        40.41
!     *** interaction files                                    ***        40.41
!
!     Before the parallel region, so that a failed initialisation can end
!     the computation here: XNL_INIT reports a wrong configuration
!     (xnl4v5.cfg) through IQERR, and computing on would use interaction
!     tables that were never made.
!
   IF (timing_enabled) CALL SWTSTA(135)
   IF (IQUAD.EQ.51.OR.IQUAD.EQ.52.OR.IQUAD.EQ.53) THEN
      CALL init_constants
      IXQUAD = IQUAD - 50
      IF (IAMMASTER) THEN
         WRITE(SCREEN,*) 'GurboQuad initialization'
         WRITE(SCREEN,*) 'gravity               :', GRAV
         WRITE(SCREEN,*) 'pftail                :', PWTAIL(1)
         WRITE(SCREEN,*) 'number of sigma values:', MSC
         WRITE(SCREEN,*) 'number of directions  :', MDC
         WRITE(SCREEN,*) 'IQ_QUAD               :', IXQUAD
      END IF

      IXGRID = 3
      CALL xnl_init(SPCSIG  , SPCDIR(:,1)*180./PI , MSC , MDC , &
         -PWTAIL(1), GRAV   , COMPDA(2,JDP2) , &
         MCGRD-1   , IXQUAD , IXGRID   ,INODE,IQERR )
!     Each MPI process makes its own tables, for the depths of its own
!     points, so one process can fail where the others succeed. They
!     decide together, so that no process waits in an exchange for one
!     that has stopped.
      IQERR = MERGE(1, 0, IQERR.NE.0)
      CALL SWREDUCE (IQERR, 1, SWMAX)
      IF (IQERR.NE.0) THEN
         CALL MSGERR (4, 'initialisation of the exact quadruplet computation (XNL) failed; see xnl4v5.err')
         IF (timing_enabled) CALL SWTSTO(135)
         RETURN
      END IF
   END IF
   IF (timing_enabled) CALL SWTSTO(135)
!
!     Precompute iteration-invariant sweep geometry, stencils, sectors and
!     refraction gradients once before the iteration loop (reused across
!     consecutive fixed-depth nonstationary time steps within one COMPUTE).
   IF (timing_enabled) CALL SWTSTA(101)
   CALL SWP_CACHE_PREPARE ( KGRPNT, XCGRID, YCGRID, COMPDA(1,JDP1), COMPDA(1,JDP2), &
      COMPDA(1,JVX2), COMPDA(1,JVY2), CROSS, SPCSIG, SPCDIR, SPHER_COS, SPHER_TANR, DYNDEP, IT )
   IF (timing_enabled) CALL SWTSTO(101)
!
!----------------------------------------------------------------------   40.22
!     Begin parallel region.                                              40.22
!----------------------------------------------------------------------   40.22
!
   SETUP_CONVERGED = .TRUE.
   SWCOMP_STOP_REQUESTED = .FALSE.
   DEPTH_NAN = .FALSE.
!     every thread starts with the test flag and the reduction factor of
!     the wind input that the previous computation left
   TESTFL = TESTFL_MASTER
   ALLOCATE(RDFSIN(MSC+100))
   RDFSIN = 0.
   IF (ALLOCATED(RDFSIN_MASTER)) THEN
      RDFSIN(1:MIN(SIZE(RDFSIN),SIZE(RDFSIN_MASTER))) = &
         RDFSIN_MASTER(1:MIN(SIZE(RDFSIN),SIZE(RDFSIN_MASTER)))
   END IF
   !$OMP PARALLEL DEFAULT(SHARED) &
      !$OMP PRIVATE(ITER, SWPDIR, ISWP, IX, IY, II, IJ, IK, THREAD_INDEX) &
      !$OMP PRIVATE(IDCMIN, IDCMAX, ISCMIN, ISCMAX, MASKLO, MASKHI, SPECTRAL_WINDOW, ITERATION_CACHE) &
      !$OMP PRIVATE(OBST_DIRTY, INOCNT, NCALM_T, CALM_PT, FBD) &
      !$OMP PRIVATE(IP,IDC,ISC,IGP_SWEEP,IX_NEXT,IY_NEXT,NEXT_ACTIVE) &
      !$OMP PRIVATE(I1GRD,I2GRD,I1MYC,I2MYC) &
      !$OMP PRIVATE(JDUM,ROW_ACTIVE,STOP_REQUESTED,SWEEP_LAYOUT) &
      !$OMP PRIVATE(QTL1,QTL2) &
      !$OMP PRIVATE(ROW_IDX, UPWIND_ROW, U_POS, PREV_DONE, SPIN_CNT, TX, TY, U_TILE, V_TILE, TILES_LEFT, SEEN_EPOCH, CUR_EPOCH) &
      !$OMP PRIVATE(UNDERFLOW_WAS_GRADUAL) &
      !$OMP FIRSTPRIVATE(TESTFL, RDFSIN)
!
!  Every thread has its own floating-point modes, and a thread that was
!  made before SWMAIN set abrupt underflow does not have it. Set it here,
!  so that all threads compute alike (see SWMAIN). The threads can belong
!  to the program that called SWAN, so each of them remembers the mode it
!  came with and puts it back at the end of the parallel region.
   IF (IEEE_SUPPORT_UNDERFLOW_CONTROL(1.)) THEN
      CALL IEEE_GET_UNDERFLOW_MODE(UNDERFLOW_WAS_GRADUAL)
      CALL IEEE_SET_UNDERFLOW_MODE(GRADUAL=.FALSE.)
   END IF
!
   !$OMP MASTER
!  Print number of threads set by environment                             40.22
   !$ IF ( IT.EQ.1.AND.ITEST.GE.10 ) &
      !$ WRITE(SCREEN,'(a,i2/)') &
      !$ ' Number of threads during execution of parallel region = ', &
      !$ OMP_GET_NUM_THREADS()
   !$OMP END MASTER

   IF (timing_enabled) CALL SWTSTA(101)
!
   THREAD_INDEX = 1
   !$ THREAD_INDEX = OMP_GET_THREAD_NUM() + 1
   ITERATION_CACHE%MEMNL4 => MEMNL4
   ITERATION_CACHE%MEMBRG => MEMBRG
   ITERATION_CACHE%MEMQCM => MEMQCM
   ITERATION_CACHE%MEMQCB => MEMQCB
   ITERATION_CACHE%MEMSINA => MEMSINA
   ITERATION_CACHE%MEMSINB => MEMSINB
   ITERATION_CACHE%wind_valid = .FALSE.
   ITERATION_CACHE%wind_vec_valid = .FALSE.
   ITERATION_CACHE%sw_ns_valid = .FALSE.
!
!----------------------------------------------------------------------   40.22
!     Begin allocate private arrays.                                      40.22
!----------------------------------------------------------------------   40.22

!     Reuse persistent per-thread sweep scratch across nonstationary steps.
   CALL THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%ensure_sweep( &
      MDC, MSC, MCGRD, MICMAX, MSWMATR, MLSWMAT)
   THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%urmstop = 0.
   ALLOCATE(IDCMIN(MSC))
   ALLOCATE(IDCMAX(MSC))
   ALLOCATE(ISCMIN(MDC))
   ALLOCATE(ISCMAX(MDC))
   SPECTRAL_WINDOW%IDCMIN => IDCMIN
   SPECTRAL_WINDOW%IDCMAX => IDCMAX
   SPECTRAL_WINDOW%ISCMIN => ISCMIN
   SPECTRAL_WINDOW%ISCMAX => ISCMAX
!     the ranges for which the bin mask of this thread is filled; it holds
!     nothing yet that FILL_SWEEP_BIN_MASK may keep
   ALLOCATE(MASKLO(MSC))
   ALLOCATE(MASKHI(MSC))
   SPECTRAL_WINDOW%mask_lo => MASKLO
   SPECTRAL_WINDOW%mask_hi => MASKHI
   SPECTRAL_WINDOW%mask_known = .FALSE.
!     *** quadruplets ***
   IF ( IQUAD .GE. 1) THEN
      ALLOCATE(THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%SOURCE%DIA%UE(MSC4MI:MSC4MA,MDC4MI:MDC4MA))
      ALLOCATE(THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%SOURCE%DIA%SA1(MSC4MI:MSC4MA,MDC4MI:MDC4MA))
      ALLOCATE(THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%SOURCE%DIA%SA2(MSC4MI:MSC4MA,MDC4MI:MDC4MA))
      ALLOCATE(THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%SOURCE%DIA%SFNL(MSC4MI:MSC4MA,MDC4MI:MDC4MA))
      IF ( IQUAD .EQ. 1 ) THEN
!         *** semi-implicit calculation ***
         ALLOCATE(THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%SOURCE%DIA%DA1C(MSC4MI:MSC4MA,MDC4MI:MDC4MA))
         ALLOCATE(THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%SOURCE%DIA%DA1P(MSC4MI:MSC4MA,MDC4MI:MDC4MA))
         ALLOCATE(THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%SOURCE%DIA%DA1M(MSC4MI:MSC4MA,MDC4MI:MDC4MA))
         ALLOCATE(THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%SOURCE%DIA%DA2C(MSC4MI:MSC4MA,MDC4MI:MDC4MA))
         ALLOCATE(THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%SOURCE%DIA%DA2P(MSC4MI:MSC4MA,MDC4MI:MDC4MA))
         ALLOCATE(THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%SOURCE%DIA%DA2M(MSC4MI:MSC4MA,MDC4MI:MDC4MA))
         ALLOCATE(THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%SOURCE%DIA%DSNL(MSC4MI:MSC4MA,MDC4MI:MDC4MA))
      ELSE
!       *** iquad > 1 ***                                                 40.22
         ALLOCATE(THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%SOURCE%DIA%DA1C(0,0))
         ALLOCATE(THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%SOURCE%DIA%DA1P(0,0))
         ALLOCATE(THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%SOURCE%DIA%DA1M(0,0))
         ALLOCATE(THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%SOURCE%DIA%DA2C(0,0))
         ALLOCATE(THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%SOURCE%DIA%DA2P(0,0))
         ALLOCATE(THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%SOURCE%DIA%DA2M(0,0))
         ALLOCATE(THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%SOURCE%DIA%DSNL(0,0))
      END IF
   ELSE
!       *** no quadruplets ***
      ALLOCATE(THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%SOURCE%DIA%UE(0,0))
      ALLOCATE(THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%SOURCE%DIA%SA1(0,0))
      ALLOCATE(THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%SOURCE%DIA%SA2(0,0))
      ALLOCATE(THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%SOURCE%DIA%SFNL(0,0))
      ALLOCATE(THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%SOURCE%DIA%DA1C(0,0))
      ALLOCATE(THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%SOURCE%DIA%DA1P(0,0))
      ALLOCATE(THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%SOURCE%DIA%DA1M(0,0))
      ALLOCATE(THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%SOURCE%DIA%DA2C(0,0))
      ALLOCATE(THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%SOURCE%DIA%DA2P(0,0))
      ALLOCATE(THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%SOURCE%DIA%DA2M(0,0))
      ALLOCATE(THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%SOURCE%DIA%DSNL(0,0))
   END IF
!     *** triads ***                                                      42.01
   IF ( ITRIAD.GT.0 ) THEN
      IF (ITRIAD.EQ.1 .OR. ITRIAD.EQ.11 .OR. ITRIAD.EQ.2 .OR. ITRIAD.EQ.3) THEN
         ALLOCATE(QTL1(  0,0))
         ALLOCATE(QTL2(  0,0))
      ELSE IF (ITRIAD.EQ.5) THEN
         ALLOCATE(QTL1(TRIADS%frequency_dimension,2))
         ALLOCATE(QTL2(TRIADS%frequency_dimension,2))
      ENDIF
   ELSE
!        *** no triads ***                                                42.01
      ALLOCATE(QTL1(0,0))
      ALLOCATE(QTL2(0,0))
   ENDIF

!     *** for obstacles, to store the transmission coefficients ***
!     *** and contribution to the source terms                  ***

   THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%obredf = 1.
   THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%reflso = 0.
   OBST_DIRTY = .FALSE.

!     *** for Bragg scattering, bottom spectrum needs to be stored        41.80

   IF (IBRAG.GT.1) THEN
      ALLOCATE(FBD(MDC,MDC,MSC))
   ELSE
      ALLOCATE(FBD(0,0,0))
   ENDIF

!     *** arrays for QC scattering                                        41.90

   IF ( IQCM.GT.0 ) THEN

      ! allocate work arrays for FFT

      ALLOCATE(THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%SOURCE%FFT%RFT(NCOZ,NCOZ))
      ALLOCATE(THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%SOURCE%FFT%SFT(NCOZ,NCOZ))
      ALLOCATE(THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%SOURCE%FFT%CFT(NCOZ,NCOZ))

      ALLOCATE(THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%SOURCE%FFT%WFT(LENWFT))
      ALLOCATE(THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%SOURCE%FFT%WSAVE(LENSAV))

      ! initialization FFT

      CALL CFFT2I ( NCOZ, NCOZ, THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%SOURCE%FFT%WSAVE, LENSAV, IERR )
      IF ( IERR /= 0 ) THEN
         CHARS(1) = NUMSTR(IERR,RNAN,'(I6)')
         CALL TXPBLA(CHARS(1),IF1,IL1)
         MSGSTR = 'something went wrong with the FFT'// &
            ' initialization - return code is '// &
            CHARS(1)(IF1:IL1)
         CALL MSGERR ( 4, MSGSTR )
      ENDIF

      ! allocate Fourier-transformed modulations of
      ! relative frequency, group velocity and ambient current

      ALLOCATE(THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%SOURCE%FFT%SIGFT(NCOZ,NCOZ,MSC))
      ALLOCATE(THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%SOURCE%FFT%CGFT(NCOZ,NCOZ,MSC))
      ALLOCATE(THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%SOURCE%FFT%UXFT(NCOZ,NCOZ)    )
      ALLOCATE(THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%SOURCE%FFT%UYFT(NCOZ,NCOZ)    )
   ELSE
      ALLOCATE(THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%SOURCE%FFT%RFT(0,0))
      ALLOCATE(THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%SOURCE%FFT%SFT(0,0))
      ALLOCATE(THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%SOURCE%FFT%CFT(0,0))
      ALLOCATE(THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%SOURCE%FFT%WFT(0))
      ALLOCATE(THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%SOURCE%FFT%WSAVE(0))
      ALLOCATE(THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%SOURCE%FFT%SIGFT(0,0,0))
      ALLOCATE(THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%SOURCE%FFT%CGFT(0,0,0))
      ALLOCATE(THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%SOURCE%FFT%UXFT(0,0))
      ALLOCATE(THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%SOURCE%FFT%UYFT(0,0))
   ENDIF

!     *** arrays for QC surf breaking                                     41.91

   IF ( ISURF.GT.0 .AND. IGEN.EQ.4 ) THEN

      ! allocate work arrays for FFT

      ALLOCATE(THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%SOURCE%FFT%CFD(MYD,MXD))

      ALLOCATE(THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%SOURCE%FFT%WFD(LENWFD))
      ALLOCATE(THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%SOURCE%FFT%WSAVD(LENSVD))

      ! initialization FFT

      CALL CFFT2I ( MYD, MXD, THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%SOURCE%FFT%WSAVD, LENSVD, IERR )
      IF ( IERR /= 0 ) THEN
         CHARS(1) = NUMSTR(IERR,RNAN,'(I6)')
         CALL TXPBLA(CHARS(1),IF1,IL1)
         MSGSTR = 'something went wrong with the FFT'// &
            ' initialization - return code is '// &
            CHARS(1)(IF1:IL1)
         CALL MSGERR ( 4, MSGSTR )
      ENDIF

   ELSE
      ALLOCATE(THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%SOURCE%FFT%CFD(0,0))
      ALLOCATE(THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%SOURCE%FFT%WFD(0))
      ALLOCATE(THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%SOURCE%FFT%WSAVD(0))
   ENDIF

!----------------------------------------------------------------------   40.22
!     End allocate private arrays.                                        40.22
!----------------------------------------------------------------------   40.22
!
!----------------------------------------------------------------------   40.31
!     Begin initialization of private arrays.                             40.31
!----------------------------------------------------------------------   40.31

   THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%cax    = 0.
   THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%cay    = 0.
   THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%cax1   = 0.
   THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%cay1   = 0.
   THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%cas    = 0.
   THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%cad    = 0.
   THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%cgo    = 0.
   THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%cgo1   = 0.
   THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%kwave  = 0.
   THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%dmw    = 0.
   THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%swmatr = 0.
   THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%alimw  = 0.
   IF ( IQUAD.GE.1 ) THEN
      THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%SOURCE%DIA%UE   = 0.
      THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%SOURCE%DIA%SA1  = 0.
      THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%SOURCE%DIA%SA2  = 0.
      THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%SOURCE%DIA%SFNL = 0.
      IF ( IQUAD.EQ.1 ) THEN
         THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%SOURCE%DIA%DA1C = 0.
         THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%SOURCE%DIA%DA1P = 0.
         THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%SOURCE%DIA%DA1M = 0.
         THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%SOURCE%DIA%DA2C = 0.
         THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%SOURCE%DIA%DA2P = 0.
         THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%SOURCE%DIA%DA2M = 0.
         THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%SOURCE%DIA%DSNL = 0.
      END IF
   END IF
   IF ( IQCM.GT.0 ) THEN
      THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%SOURCE%FFT%SIGFT = 0.
      THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%SOURCE%FFT%CGFT  = 0.
      THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%SOURCE%FFT%UXFT  = (0.,0.)
      THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%SOURCE%FFT%UYFT  = (0.,0.)
   ENDIF
!     *** triads ***                                                      42.01
   IF (ITRIAD.EQ.1 .OR. ITRIAD.EQ.11) THEN
      QTL2 = 0.
   ELSE IF (ITRIAD.EQ.2 .OR. ITRIAD.EQ.3 .OR. ITRIAD.EQ.5) THEN
      QTL1 = 0.
      QTL2 = 0.
   ENDIF

!----------------------------------------------------------------------   40.31
!     End initialization private arrays.                                  40.31
!----------------------------------------------------------------------   40.31
   !$OMP BARRIER

   IF (timing_enabled) CALL SWTSTO(101)
!
! Each thread compute its own spatial grid loop bounds for MCGRD          40.31
   CALL SWMTLB(1,MCGRD,I1GRD,I2GRD)
! Each thread compute its own spatial grid loop bounds for MYC            40.31
   CALL SWMTLB(1,MYC,I1MYC,I2MYC)

!     *** initialise values for determining the accuracy that ***
!     *** has been reached                                    ***
!     *** This is done in parallel within OpenMP environment  ***         40.31
!
   IF (NEED_ACC) THEN
      IF (timing_enabled) CALL SWTSTA(102)
      CALL INSAC (AC2               ,SPCSIG          ,COMPDA(1,JDP2)  , &
         HSAC2             ,SACC2           ,KGRPNT          , &
         I1MYC             ,I2MYC                            )
      IF (timing_enabled) CALL SWTSTO(102)
   END IF
   !$OMP BARRIER
!
!     *** To obtain a first estimate of energy density in a    ***
!     *** gridpoint considered we run the SWAN model (in case  ***
!     *** of active wind) in a second generation mode first.   ***
!     *** After 1st iteration, the options, as defined by the  ***
!     *** user, are re-activated.                              ***
!     *** This first guess is not used in nonstationary        ***
!     *** computations (NSTATC>0), or if a restart file was    ***
!     *** used (ICOND=4)                                       ***
!
   !$OMP MASTER
   AC2(:,:,1) = 0.
   COMPDA(1,JHS) = 0.
   !$ NTHR_SWEEP = OMP_GET_NUM_THREADS()
!  With more than one thread per MPI process, threads other than the master
!  call MPI: the rows of the wavefront sweep, and the reductions in SINGLE
!  regions (Anderson acceleration) that may run while the master thread
!  exchanges data. Only MPI_THREAD_MULTIPLE allows that.
   !$ IF (NTHR_SWEEP.GT.1 .AND. PARLL .AND. .NOT.mpi_backend_thread_multiple) THEN
      !$ CALL MSGERR (4, 'hybrid MPI+OpenMP needs an MPI library with MPI_THREAD_MULTIPLE')
      !$ SWCOMP_STOP_REQUESTED = .TRUE.
   !$ END IF
!
   !$ USE_TILED_SWEEP = NTHR_SWEEP.GT.1 .AND. (.NOT.PARLL .OR. sweep_exchange_is_jacobi) .AND. &
      !$ .NOT.ONED .AND. KREPTX.EQ.0 .AND. NPTST.EQ.0 .AND. PROPSC.LE.3 .AND. &
      !$ .NOT.(IWIND.EQ.8 .AND. IDRAG.EQ.6) .AND. MXC.GE.10 .AND. MYC.GE.10
   IF ( IWIND.GE.3 .AND. NSTATC.EQ.0 .AND. ICOND.NE.4 ) THEN
!     --- first guess will be used
      PRECOR = .TRUE.
   ELSE
      PRECOR = .FALSE.
   END IF
   !$OMP END MASTER
   !$OMP BARRIER
!
   IF (CALM_ON) THEN
      !$OMP DO SCHEDULE(STATIC)
      DO IP = 1, MCGRD
         IF (CALM_AC1) CALM_HOT1(IP) = ANY(ABS(AC1(:,:,IP)).GT.CALM_EPS)
         CALM_HOT2(IP) = ANY(ABS(AC2(:,:,IP)).GT.CALM_EPS)
      END DO
      !$OMP END DO
   END IF
!
   IF (timing_enabled) CALL SWTSTA(103)
   iteration_loop: do ITER = 1, ITERMX
      IF (SWCOMP_STOP_REQUESTED) EXIT iteration_loop

!       initialise local (thread private) counter for SIP solver          40.31
      INOCNT = 0
      NCALM_T = 0

!       initialise propagation, generation, dissipation, redistribution,  40.85
!       leak and radiation stress for each iteration
!       this is done in parallel within OpenMP environment                40.31

!       The budget is written only by ADDDIS, and only where the output
!       reads it (BUDGET_AT); so it is cleared only there. Without budget
!       output it is never written and stays at the zero of COMPDA.
      DO IP = I1GRD,I2GRD
!        a frozen point keeps the values of its last computation
         IF (FROZEN(IP)) CYCLE
         IF ((LADDS .AND. budget_everywhere) .OR. BUDGET_AT(IP)) THEN
            COMPDA(IP,JDISS) = 0.
            COMPDA(IP,JLEAK) = 0.
            COMPDA(IP,JDSXB) = 0.
            COMPDA(IP,JDSXS) = 0.
            COMPDA(IP,JDSXW) = 0.
            COMPDA(IP,JDSXM) = 0.
            COMPDA(IP,JDSXV) = 0.
            COMPDA(IP,JDSXI) = 0.
            COMPDA(IP,JDSXT) = 0.
            COMPDA(IP,JDSXL) = 0.
            COMPDA(IP,JGENR) = 0.
            COMPDA(IP,JGSXW) = 0.
            COMPDA(IP,JREDS) = 0.
            COMPDA(IP,JRSXQ) = 0.
            COMPDA(IP,JRSXT) = 0.
            COMPDA(IP,JRSXB) = 0.
            COMPDA(IP,JRSXC) = 0.
            COMPDA(IP,JTRAN) = 0.
            COMPDA(IP,JTSXG) = 0.
            COMPDA(IP,JTSXT) = 0.
            COMPDA(IP,JTSXS) = 0.
            COMPDA(IP,JRADS) = 0.
         END IF
         COMPDA(IP,JQB  ) = 0.
         CALL reset_exponential_wind_input(IP)
!        A dry point has no waves. It is cleared here, before the sweeps,
!        and not only when the sweep reaches it: a point that falls dry
!        in this time step still holds the spectrum of the last one, and a
!        wet neighbour can read it before the sweep reaches the dry point.
!        This holds with test points as well, so that they do not change
!        the result.
         IF (IP.GT.1 .AND. (ITER.EQ.1 .OR. LSETUP.NE.0) .AND. &
            COMPDA(IP,JDP2).LE.DEPMIN) THEN
            AC2(:,:,IP) = 0.
            COMPDA(IP,JHS) = 0.
         END IF
      ENDDO

!       initialise Ursell number and biphase to 0 for each iteration      41.97 40.03
!       this is done in parallel within OpenMP environment                40.31

      IF (ITRIAD.GT.0 &
         .OR. ISURF.EQ.7 &
         ) THEN
         DO IP = I1GRD,I2GRD
            IF (FROZEN(IP)) CYCLE
            COMPDA(IP,JURSEL) = 0.
            COMPDA(IP,JBIPH ) = 0.
         ENDDO
      ENDIF

!       *** IQUAD = 3: the nonlinear wave interactions are     ***        40.31
!       *** calculated just once for an iteration. First,      ***        40.31
!       *** set the auxiliary array equal zero before a        ***        40.31
!       *** new iteration                                      ***        40.31
!       *** This is done in parallel within OpenMP environment ***        40.31

      IF ( IQUAD .GE. 3 ) THEN
         DO IP = I1GRD,I2GRD
            DO ISC = 1,MSC
               DO IDC = 1,MDC
                  MEMNL4(IDC,ISC,IP)=0.
               END DO
            END DO
         END DO
      END IF

      IF ( IBRAG .EQ. 3 ) THEN
         DO IP = I1GRD,I2GRD
            DO ISC = 1,MSC
               DO IDC = 1,MDC
                  MEMBRG(IDC,ISC,IP)=0.
               END DO
            END DO
         END DO
      END IF

      IF ( IQCM .GT. 0 ) THEN
         DO IP = I1GRD,I2GRD
            DO ISC = 1,MSC
               DO IDC = 1,MDC
                  MEMQCM(IDC,ISC,IP)=0.
               END DO
            END DO
         END DO
      END IF

      IF ( ISURF.GT.0 .AND. IGEN.EQ.4 ) THEN
         DO IP = I1GRD,I2GRD
            DO ISC = 1,MSC
               DO IDC = 1,MDC
                  MEMQCB(IDC,ISC,IP)=0.
               END DO
            END DO
         END DO
      END IF

      IF ( IWIND .EQ. 8 ) THEN
         DO IP = I1GRD,I2GRD
            DO ISC = 1,MSC
               DO IDC = 1,MDC
                  MEMSINB(IDC,ISC,IP)=0.
               END DO
            END DO
         END DO
      END IF

!     Each thread has cleared its own part of COMPDA above. The master
!     region below writes the filtered De Wit biphase into COMPDA(:,JBIPH)
!     for the whole grid (SWBIPM), so it has to wait until every thread
!     has finished clearing. Without this barrier a thread that is still
!     clearing its part overwrites the filtered biphase with zero, and the
!     result changes from run to run with more than one thread.
      !$OMP BARRIER

!----------------------------------------------------------------------   40.31
!     Begin master thread region.                                         40.31
!----------------------------------------------------------------------   40.31
      !$OMP MASTER
!                                                                         40.31
!       *** If a current is present and a penta-diagonal solver    ***    40.31
!       *** is employed, it is possible that the solver does       ***    40.31
!       *** not converged. For this, the counter INOCNV represents ***    40.31
!       *** the number of geographical points in which the solver  ***    40.31
!       *** did not converged                                      ***    40.31

      INOCNV = 0

!       --- NUMERIC COARSE: the solution on the coarse grid, if there is
!           one, takes the place of the first guess of iteration 1
      IF (ITER.EQ.2) CALL COARSE_SOLUTION%second_iteration(AC2, SPCSIG, KGRPNT, COMPDA(:,JDP2))

      IF ( ITEST.GE.30 .OR. IDEBUG.EQ.1 ) THEN
         ISLMIN(:) = 9999
         NFLIM (:) = 0
         NRSCAL(:) = 0
         IARR = 0
         ARR  = 0.
      END IF

      IF ( PRECOR ) THEN
!           *** third generation wave input ***
         IF ( ITER .EQ. 1 )THEN
!             *** save settings of 3rd generation model             ***   40.13
!             *** bottom friction, surf breaking and triads may     ***
!             *** still active                                      ***
            KWIND  = IWIND
            KWCAP  = IWCAP
            KQUAD  = IQUAD
!             ***  save maximum change per bin and under-relaxation ***   40.41 40.13
            GRWOLD = PNUMS(PNUMS_LIMGRW)
            ALFAT  = PNUMS(PNUMS_ALFA)

!             first guess settings                                        40.13
!
!             if 1st generation is to be used as first guess, replace     40.13
!             the next statement by IWIND = 1                             40.13
            IWIND = IWIND_GEN2
            IWCAP = IWCAP_OFF
            IQUAD = IQUAD_OFF
            PNUMS(PNUMS_LIMGRW) = 1.E22
!             ***  under-relaxation parameter is PNUMS(30) and            40.31
!                  temporarily set to zero                                40.31
            PNUMS(PNUMS_ALFA) = 0.
         ELSE IF ( ITER .EQ. 2 ) THEN
            IWIND  = KWIND
            IWCAP  = KWCAP
            IQUAD  = KQUAD
            PNUMS(PNUMS_LIMGRW) = GRWOLD
            PNUMS(PNUMS_ALFA) = ALFAT
         ENDIF

      ENDIF

      IF ( PRECOR .AND. ITER .LE. 2 ) THEN
         WRITE(PRINTF,*)' -----------------------------------------', &
            '----------------------'
         IF ( ITER .EQ. 1 ) THEN
            WRITE(PRINTF,*) ' First guess by 2nd generation model', &
               ' flags for first iteration:'
         ELSE IF ( ITER .EQ. 2 ) THEN
            WRITE(PRINTF,*) ' Options given by user are activated', &
               ' for proceeding calculation:'
         ENDIF
         WRITE(PRINTF,"('  ITER    ',I4,' GRWMX    ',E12.4,' ALFA     ', E12.4)") ITER, PNUMS(PNUMS_LIMGRW), PNUMS(PNUMS_ALFA)
         WRITE(PRINTF,"('  IWIND   ',I4,' IWCAP   ',I4,' IQUAD   ',I4)") IWIND, IWCAP, IQUAD
         WRITE(PRINTF,"('  ITRIAD  ',I4,' IBOT    ',I4,' ISURF   ',I4)") ITRIAD, IBOT , ISURF
         WRITE(PRINTF,"('  IVEG    ',I4,' ITURBV  ',I4,' IMUD    ',I4, '        IBRAG ',I4)") IVEG, ITURBV, IMUD, IBRAG
         WRITE(PRINTF,"('  IICE    ',I4,' ICEWIND   ',F5.2)") IICE, ICEWIND
         WRITE(PRINTF,*)' -----------------------------------------', &
            '----------------------'
      ENDIF

!       --- spatially filter the De Wit's biphase to prevent abrupt changes
      IF (IBIPH.EQ.3) CALL SWBIPM ( COMPDA(1,JBIPH ), COMPDA(1,JDP2), &
         COMPDA(1,JHSIBC), TRIADS%biphase_unfiltered )

!----------------------------------------------------------------------   40.22
!     End master thread region.                                           40.22
!----------------------------------------------------------------------   40.22
      !$OMP END MASTER
!
!----------------------------------------------------------------------   40.22
!     Synchronize threads before diffraction update and sweep loop.       40.22
!----------------------------------------------------------------------   40.22
      !$OMP BARRIER

!       --- calculate diffraction parameter and its derivatives in parallel
      IF ( IDIFFR.GT.0 ) THEN
         !$OMP MASTER
         IF (timing_enabled) CALL SWTSTA(137)
         !$OMP END MASTER
         CALL DIFPAR_IN_PARALLEL( AC2   , SPCSIG, KGRPNT, COMPDA(1,JDP2), DIFFR , &
            CROSS , XCGRID, YCGRID, XYTST  )
         !$OMP MASTER
         IF (timing_enabled) CALL SWTSTO(137)
         !$OMP END MASTER
         !$OMP BARRIER
      END IF
!
!               *** START ITERATION PROCESS WITH 4 SWEEPS ***
!
!       *** loop over sweep directions ***
!
      DO ISWP = 0, 3
         SWPDIR = configured_sweep_direction(ISWP, IBCOL)
!
!----------------------------------------------------------------------   40.31
!     Begin master thread region.                                         40.31
!----------------------------------------------------------------------   40.31
         !$OMP MASTER
!
!           reset padded per-row progress counters for the row-pipelined sweep
         !$ IF (.NOT.USE_TILED_SWEEP) THEN
            !$ NINNER_MAX = MAX(MXC, MYC) + 1
            !$ ROW_DONE(1, :) = 0
         !$ END IF
         IF (SWPDIR.EQ.1) THEN
            KSX = -1
            KSY = -1
            DDX = +DX
            DDY = +DY
            IF (KREPTX.EQ.0) THEN
               IX1 = 2
               IF (.NOT.LMXF) IX1 = IX1-1+IHALOX
            ELSE
               IX1 = 1
            ENDIF
            IX2 = MXC
            IY1 = 2
            IY2 = MYC
            IF (.NOT.LMXL) IX2 = IX2-IHALOX
            IF (.NOT.LMYF) IY1 = IY1-1+IHALOY
            IF (.NOT.LMYL) IY2 = IY2-IHALOY
         ELSE IF (SWPDIR.EQ.2) THEN
            KSX = +1
            KSY = -1
            DDX = -DX
            DDY = +DY
            IF (KREPTX.EQ.0) THEN
               IX1 = MXC-1
               IF (.NOT.LMXL) IX1 = IX1+1-IHALOX
            ELSE
               IX1 = MXC
            ENDIF
            IX2 = 1
            IY1 = 2
            IY2 = MYC
            IF (.NOT.LMXF) IX2 = IX2+IHALOX
            IF (.NOT.LMYF) IY1 = IY1-1+IHALOY
            IF (.NOT.LMYL) IY2 = IY2-IHALOY
         ELSE IF (SWPDIR.EQ.3) THEN
            KSX = +1
            KSY = +1
            DDX = -DX
            DDY = -DY
            IF (KREPTX.EQ.0) THEN
               IX1 = MXC-1
               IF (.NOT.LMXL) IX1 = IX1+1-IHALOX
            ELSE
               IX1 = MXC
            ENDIF
            IX2 = 1
            IY1 = MYC-1
            IY2 = 1
            IF (.NOT.LMXF) IX2 = IX2+IHALOX
            IF (.NOT.LMYL) IY1 = IY1+1-IHALOY
            IF (.NOT.LMYF) IY2 = IY2+IHALOY
         ELSE IF (SWPDIR.EQ.4) THEN
            KSX = -1
            KSY = +1
            DDX = +DX
            DDY = -DY
            IF (KREPTX.EQ.0) THEN
               IX1 = 2
               IF (.NOT.LMXF) IX1 = IX1-1+IHALOX
            ELSE
               IX1 = 1
            ENDIF
            IX2 = MXC
            IY1 = MYC-1
            IY2 = 1
            IF (.NOT.LMXL) IX2 = IX2-IHALOX
            IF (.NOT.LMYL) IY1 = IY1+1-IHALOY
            IF (.NOT.LMYF) IY2 = IY2+IHALOY
         ENDIF

         IYSTEP = KSY

!           *** change values of variables for one-dimensional run ***    32.02

         IF ( ONED ) THEN
            IY1    = 1
            IY2    = 1
            KSY    = 0
            IYSTEP = 1
         ENDIF

         IF (SCREEN.NE.PRINTF) THEN
            IF (NSTATC.EQ.1) THEN
               IF (IAMMASTER) WRITE(SCREEN,"('+time ', A18, ', step ',I6, '; iteration ' ,I4, '; sweep ',I1)") CHTIME, IT, &
                  ITER, SWPDIR
            ELSE
               WRITE(PRINTF,"(' iteration ', I4, '; sweep ', I1)") ITER, SWPDIR
               IF (IAMMASTER) THEN
                  IF (SWPDIR.EQ.1) THEN
                     WRITE(SCREEN,"(' iteration ', I4, '; sweep ', I1)") ITER, SWPDIR
                  ELSE
                     WRITE(SCREEN,"('+iteration ', I4, '; sweep ', I1)") ITER, SWPDIR
                  END IF
               END IF
            ENDIF
         ENDIF

         !$ IF (USE_TILED_SWEEP) THEN
            !$ NX_SWP = ABS(IX2 - IX1) + 1
            !$ NY_SWP = ABS(IY2 - IY1) + 1
!           Tiles of 4 by 4 points. Smaller tiles shorten the chain of
!           tiles that must be done one after the other, so threads wait
!           less at the start and end of a sweep. Larger tiles, chosen
!           from the grid size and the number of threads, were 5 to 10%
!           slower on the Voordelta grid on four and six threads and no
!           faster on the operational so-rp grid (3 December 2026).
            !$ TX_BLK = 4
            !$ TY_BLK = 4
            !$ NTX = (NX_SWP + TX_BLK - 1) / TX_BLK
            !$ NTY = (NY_SWP + TY_BLK - 1) / TY_BLK
            !$ N_TILES_TOTAL = NTX * NTY
            !$ TILES_DONE = 0
            !$ TILE_EPOCH = 0
            !$ DO TY = 1, NTY
               !$ DO TX = 1, NTX
                  !$ IF (TX.EQ.1 .AND. TY.EQ.1) THEN
                     !$ TILE_DEPS(TX, TY) = 0
                  !$ ELSE IF (TX.EQ.1 .OR. TY.EQ.1) THEN
                     !$ TILE_DEPS(TX, TY) = 1
                  !$ ELSE
                     !$ TILE_DEPS(TX, TY) = 2
                  !$ END IF
               !$ END DO
            !$ END DO
            !$ Q_HEAD = 1
            !$ Q_TAIL = 1
            !$ READY_TX(1) = 1
            !$ READY_TY(1) = 1
         !$ END IF

!----------------------------------------------------------------------   40.31
!     End master thread region and synchronize threads                    40.31
!----------------------------------------------------------------------   40.31
         !$OMP END MASTER
         !$OMP BARRIER
         !$OMP FLUSH
!
         !$ IF (USE_TILED_SWEEP) THEN
            !$ DO
               !$OMP CRITICAL(TILE_Q)
               !$ IF (Q_HEAD .LE. Q_TAIL) THEN
                  !$ TX = READY_TX(Q_HEAD)
                  !$ TY = READY_TY(Q_HEAD)
                  !$ Q_HEAD = Q_HEAD + 1
               !$ ELSE
                  !$ TX = 0
                  !$ SEEN_EPOCH = TILE_EPOCH
               !$ END IF
               !$ TILES_LEFT = N_TILES_TOTAL - TILES_DONE
               !$OMP END CRITICAL(TILE_Q)
               !$ IF (TX .EQ. 0) THEN
                  !$ IF (TILES_LEFT .LE. 0) EXIT
                  !$ SPIN_CNT = 0
                  !$ DO
                     !$OMP ATOMIC READ
                     !$ CUR_EPOCH = TILE_EPOCH
                     !$ IF (CUR_EPOCH .NE. SEEN_EPOCH) EXIT
                     !$ SPIN_CNT = SPIN_CNT + 1
                     !$ IF (SPIN_CNT .GE. 64) THEN
                        !$OMP TASKYIELD
                        !$ SPIN_CNT = 0
                     !$ END IF
                  !$ END DO
                  !$ CYCLE
               !$ END IF
               !$ DO V_TILE = (TY - 1) * TY_BLK + 1, MIN(TY * TY_BLK, NY_SWP)
                  !$ IY = IY1 - (V_TILE - 1) * KSY
                  !$ DO U_TILE = (TX - 1) * TX_BLK + 1, MIN(TX * TX_BLK, NX_SWP)
                     !$ IX = IX1 - (U_TILE - 1) * KSX
!                    fetch the data of the next point of the tile ahead of use;
!                    the arguments 6 and 7 are its place in the tile, counted
!                    from 1, so that only neighbours in other tiles are fetched
                     !$ IF (U_TILE.LT.MIN(TX * TX_BLK, NX_SWP)) THEN
                        !$ CALL PREFETCH_SWEEP_POINT(IX - KSX, IY, KSX, KSY, SWPDIR, U_TILE - (TX - 1) * TX_BLK + 1, &
                           !$ V_TILE - (TY - 1) * TY_BLK, KGRPNT, AC2, AC1, NSTATC.GT.0)
                     !$ ELSE IF (V_TILE.LT.MIN(TY * TY_BLK, NY_SWP)) THEN
                        !$ CALL PREFETCH_SWEEP_POINT(IX1 - (TX - 1) * TX_BLK * KSX, IY - KSY, KSX, KSY, SWPDIR, 1, &
                           !$ V_TILE - (TY - 1) * TY_BLK + 1, KGRPNT, AC2, AC1, NSTATC.GT.0)
                     !$ END IF
                     !$ IGP_SWEEP = KGRPNT(IX, IY)
                     !$ IF (IGP_SWEEP .LE. 1) CYCLE
                     !$ IF (COMPDA(IGP_SWEEP, JDP2) .LE. DEPMIN) CYCLE
                     !$ IF (FROZEN(IGP_SWEEP)) CYCLE
                     !$ IF (CALM_ON) THEN
                        !$ CALM_PT = CALM_STENCIL(IX, IY, KSX, KSY, CALM_AC1, AC2, COMPDA, KGRPNT, CALM_HOT1, &
                           !$ CALM_HOT2, CALM_EPS, CALM_IX1, CALM_IX2, CALM_IY1, CALM_IY2)
                        !$ IF (CALM_PT .AND. CALM_DONE(IGP_SWEEP)) THEN
                           !$ NCALM_T = NCALM_T + 1
                           !$ CYCLE
                        !$ END IF
                        !$ CALM_DONE(IGP_SWEEP) = CALM_PT
                     !$ END IF
                     !$ IF (timing_enabled) CALL SWTSTA(104)
                     !$ CALL SWOMPU (SWPDIR, KSX, KSY, IX, IY, DDX, DDY, default_time_context%DT, XIS, &
                        !$ SWTSDA, INOCNT, AC2, COMPDA, SPCDIR, SPCSIG, XYTST, ITER, &
                        !$ THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%cgo, &
                        !$ THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%cgo1, &
                        !$ THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%cax, &
                        !$ THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%cay, &
                        !$ THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%cas, &
                        !$ THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%cad, &
                        !$ THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%swmatr, &
                        !$ THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%lswmat, &
                        !$ THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%kwave, &
                        !$ THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%dmw, &
                        !$ THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%alimw, &
                        !$ THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%groww, &
                        !$ ITERATION_CACHE, QTL1, QTL2, SPECTRAL_WINDOW, &
                        !$ THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%anywnd, &
                        !$ AC1, IT, XCGRID, YCGRID, KGRPNT, CROSS, &
                        !$ THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%obredf, &
                        !$ THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%reflso, &
                        !$ OBST_DIRTY, FBD, ISLMIN, NFLIM, NRSCAL, &
                        !$ THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%urmstop, &
                        !$ THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%cax1, &
                        !$ THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%cay1, DIFFR, TRIADS, &
                        !$ SNL4, SPECTRAL_POWERS, THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%SOURCE%WCAP, &
                        !$ THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%SOURCE%DIA, &
                        !$ THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%SOURCE%FFT, BALANCE_RESIDUAL, &
                        !$ TESTFL, RDFSIN, SPHER_COS, SPHER_TANR)
                     !$ IF (CALM_ON) CALM_HOT2(IGP_SWEEP) = ANY(ABS(AC2(:,:,IGP_SWEEP)).GT.CALM_EPS)
                     !$ IF (timing_enabled) CALL SWTSTO(104)
                  !$ END DO
               !$ END DO
               !$OMP CRITICAL(TILE_Q)
               !$ TILES_DONE = TILES_DONE + 1
               !$ IF (TX .LT. NTX) THEN
                  !$ TILE_DEPS(TX + 1, TY) = TILE_DEPS(TX + 1, TY) - 1
                  !$ IF (TILE_DEPS(TX + 1, TY) .EQ. 0) THEN
                     !$ Q_TAIL = Q_TAIL + 1
                     !$ READY_TX(Q_TAIL) = TX + 1
                     !$ READY_TY(Q_TAIL) = TY
                  !$ END IF
               !$ END IF
               !$ IF (TY .LT. NTY) THEN
                  !$ TILE_DEPS(TX, TY + 1) = TILE_DEPS(TX, TY + 1) - 1
                  !$ IF (TILE_DEPS(TX, TY + 1) .EQ. 0) THEN
                     !$ Q_TAIL = Q_TAIL + 1
                     !$ READY_TX(Q_TAIL) = TX
                     !$ READY_TY(Q_TAIL) = TY + 1
                  !$ END IF
               !$ END IF
               !$OMP ATOMIC UPDATE
               !$ TILE_EPOCH = TILE_EPOCH + 1
               !$OMP END CRITICAL(TILE_Q)
            !$ END DO
            !$OMP BARRIER
            !$OMP MASTER
            !$ CALL complete_sweep(ISWP, AC2, KGRPNT, STOP_REQUESTED)
            !$ IF (STOP_REQUESTED) SWCOMP_STOP_REQUESTED = .TRUE.
            !$OMP END MASTER
         !$ ELSE
            CALL configure_sweep_layout(SWEEP_LAYOUT, SWPDIR, IX1, IX2, IY1, &
               IY2, KSX, IYSTEP, MXCGL, MYCGL, PARLL, INODE, NPROC)
!
!----------------------------------------------------------------------   40.22
!     Execute loop over rows of spatial grid in a                         40.22
!     pipelined parallel manner within OpenMP environment                 40.22
!----------------------------------------------------------------------   40.22
            !$OMP DO SCHEDULE(STATIC,1)
!
!            The WWINT counter table is read-only here: SOURCE computes on
!            local WWINTL/WWINT4 copies and each thread owns its workspace
!            copy, so the former FIRSTPRIVATE/LASTPRIVATE pair was redundant
!            synchronization.
!
            DO JDUM = SWEEP_LAYOUT%outer_first, SWEEP_LAYOUT%outer_last, &
               SWEEP_LAYOUT%outer_step
               CALL map_sweep_point(SWEEP_LAYOUT, JDUM, &
                  SWEEP_LAYOUT%inner_first, ROW_ACTIVE, IX, IY)

               IF (ROW_ACTIVE) THEN

! ======================================================================
!             Receive action density from the previous updated row in
!             the distributed wavefront strategy.
! ======================================================================
                  CALL receive_sweep_row(SWEEP_LAYOUT, JDUM, SWPDIR, LSTCP, &
                     AC2, KGRPNT, STOP_REQUESTED)
                  IF (STOP_REQUESTED) SWCOMP_STOP_REQUESTED = .TRUE.

                  !$ IF (.NOT.ONED) THEN
                     !$ IF (SWEEP_LAYOUT%transpose) THEN
                        !$ ROW_IDX = IX
                        !$ UPWIND_ROW = IX + KSX
                        !$ IF (ROW_IDX.EQ.IX1 .OR. UPWIND_ROW.LT.1 .OR. UPWIND_ROW.GT.MXC) THEN
                           !$ PREV_DONE = NINNER_MAX
                        !$ ELSE
                           !$ PREV_DONE = 0
                        !$ END IF
                     !$ ELSE
                        !$ ROW_IDX = IY
                        !$ UPWIND_ROW = IY + IYSTEP
                        !$ IF (ROW_IDX.EQ.IY1 .OR. UPWIND_ROW.LT.1 .OR. UPWIND_ROW.GT.MYC) THEN
                           !$ PREV_DONE = NINNER_MAX
                        !$ ELSE
                           !$ PREV_DONE = 0
                        !$ END IF
                     !$ END IF
                     !$ U_POS = 0
                  !$ END IF
                  DO II = SWEEP_LAYOUT%inner_first, SWEEP_LAYOUT%inner_last, &
                     SWEEP_LAYOUT%inner_step
                     !$ U_POS = U_POS + 1
                     CALL map_sweep_point(SWEEP_LAYOUT, JDUM, II, &
                        ROW_ACTIVE, IX, IY)
!                    fetch the data of the next point of the row ahead of use
                     IF ((II + SWEEP_LAYOUT%inner_step - SWEEP_LAYOUT%inner_last) * &
                        SWEEP_LAYOUT%inner_step.LE.0) THEN
                        CALL map_sweep_point(SWEEP_LAYOUT, JDUM, II + SWEEP_LAYOUT%inner_step, &
                           NEXT_ACTIVE, IX_NEXT, IY_NEXT)
                        IF (NEXT_ACTIVE) CALL PREFETCH_SWEEP_POINT(IX_NEXT, IY_NEXT, KSX, KSY, SWPDIR, 3, 3, &
                           KGRPNT, AC2, AC1, NSTATC.GT.0)
                     END IF
                     IGP_SWEEP = KGRPNT(IX,IY)
                     IF (NPTST.EQ.0) THEN
                        IF (IGP_SWEEP.LE.1 .OR. COMPDA(IGP_SWEEP,JDP2).LE.DEPMIN .OR. FROZEN(IGP_SWEEP)) THEN
                           !$ IF (.NOT.ONED .AND. IAND(U_POS, 7).EQ.0) THEN
                              !$OMP ATOMIC WRITE RELEASE
                              !$ ROW_DONE(1, ROW_IDX) = U_POS
                           !$ END IF
                           CYCLE
                        END IF
                     END IF
!
!----------------------------------------------------------------------   40.22
!               Wait until the upwind row has passed this column. Each
!               row owns a padded 64-byte slot in ROW_DONE so threads do
!               not share cache lines; PREV_DONE avoids atomic reads while
!               the upwind thread is ahead, and TASKYIELD runs only after
!               a short spin to avoid libgomp call overhead.
!----------------------------------------------------------------------   40.22
                     !$ IF ( .NOT.ONED ) THEN
                        !$ IF (U_POS.GT.PREV_DONE) THEN
                           !$ SPIN_CNT = 0
                           !$ DO
                              !$OMP ATOMIC READ ACQUIRE
                              !$ PREV_DONE = ROW_DONE(1, UPWIND_ROW)
                              !$ IF (PREV_DONE.GE.U_POS) EXIT
                              !$ SPIN_CNT = SPIN_CNT + 1
                              !$ IF (SPIN_CNT.GE.64) THEN
                                 !$OMP TASKYIELD
                                 !$ SPIN_CNT = 0
                              !$ END IF
                           !$ END DO
                        !$ END IF
                     !$ END IF
!
!                    A point without waves and without input from upwind
!                    is left out once SWOMPU has updated it from such input
!                    (CALM_PT then says that it is left out).
                     CALM_PT = .FALSE.
                     IF (CALM_ON) THEN
                        CALM_PT = CALM_STENCIL(IX, IY, KSX, KSY, CALM_AC1, AC2, COMPDA, KGRPNT, CALM_HOT1, &
                           CALM_HOT2, CALM_EPS, CALM_IX1, CALM_IX2, CALM_IY1, CALM_IY2)
                        IF (CALM_PT .AND. CALM_DONE(IGP_SWEEP)) THEN
                           NCALM_T = NCALM_T + 1
                        ELSE
                           CALM_DONE(IGP_SWEEP) = CALM_PT
                           CALM_PT = .FALSE.
                        END IF
                     END IF
                     IF (.NOT.CALM_PT) THEN
                        IF (timing_enabled) CALL SWTSTA(104)
                        CALL SWOMPU (SWPDIR, KSX, KSY, IX, IY, DDX, DDY, default_time_context%DT, XIS, &
                              SWTSDA, INOCNT, AC2, COMPDA, SPCDIR, SPCSIG, XYTST, ITER, &
                              THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%cgo, &
                              THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%cgo1, &
                              THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%cax, &
                              THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%cay, &
                              THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%cas, &
                              THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%cad, &
                              THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%swmatr, &
                              THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%lswmat, &
                              THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%kwave, &
                              THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%dmw, &
                              THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%alimw, &
                              THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%groww, &
                              ITERATION_CACHE, QTL1, QTL2, SPECTRAL_WINDOW, &
                              THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%anywnd, &
                              AC1, IT, XCGRID, YCGRID, KGRPNT, CROSS, &
                              THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%obredf, &
                              THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%reflso, &
                              OBST_DIRTY, FBD, ISLMIN, NFLIM, NRSCAL, &
                              THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%urmstop, &
                              THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%cax1, &
                              THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%cay1, DIFFR, TRIADS, &
                              SNL4, SPECTRAL_POWERS, THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%SOURCE%WCAP, &
                              THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%SOURCE%DIA, &
                              THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%SOURCE%FFT, BALANCE_RESIDUAL, &
                              TESTFL, RDFSIN, SPHER_COS, SPHER_TANR)
                        IF (CALM_ON) CALM_HOT2(IGP_SWEEP) = ANY(ABS(AC2(:,:,IGP_SWEEP)).GT.CALM_EPS)
                        IF (timing_enabled) CALL SWTSTO(104)
                     END IF
                     IF (mpi_backend_enabled) THEN
                        IF (STPNOW()) SWCOMP_STOP_REQUESTED = .TRUE.
                     END IF
!
!----------------------------------------------------------------------   40.22
!               Publish progress on this row with release semantics so
!               the downwind thread sees the updated spectrum.
!----------------------------------------------------------------------   40.22
                     !$ IF (.NOT.ONED) THEN
                        !$OMP ATOMIC WRITE RELEASE
                        !$ ROW_DONE(1, ROW_IDX) = U_POS
                     !$ END IF

                  END DO
                  !$ IF (.NOT.ONED) THEN
                     !$OMP ATOMIC WRITE RELEASE
                     !$ ROW_DONE(1, ROW_IDX) = NINNER_MAX
                  !$ END IF

! ======================================================================
!             Send action density to the next row in the distributed
!             wavefront strategy. The Jacobi backend is an explicit no-op.
! ======================================================================
                  CALL send_sweep_row(SWEEP_LAYOUT, JDUM, SWPDIR, LSTCP, &
                     AC2, KGRPNT, STOP_REQUESTED)
                  IF (STOP_REQUESTED) SWCOMP_STOP_REQUESTED = .TRUE.
               END IF
            END DO
            !$OMP ENDDO NOWAIT

            !$OMP BARRIER
            !$OMP MASTER
            CALL complete_sweep(ISWP, AC2, KGRPNT, STOP_REQUESTED)
            IF (STOP_REQUESTED) SWCOMP_STOP_REQUESTED = .TRUE.
            !$OMP END MASTER
         !$ END IF
!
!----------------------------------------------------------------------   40.22
!     Synchronize threads before checking stop condition and              40.22
!     before starting next sweep direction.                               40.22
!----------------------------------------------------------------------   40.22
         !$OMP BARRIER
      END DO

      !$OMP MASTER
      CALL complete_sweep_iteration(AC2, KGRPNT, STOP_REQUESTED)
      IF (STOP_REQUESTED) SWCOMP_STOP_REQUESTED = .TRUE.
      !$OMP END MASTER
!
!----------------------------------------------------------------------   40.31
!     Each thread sum contributions to the global INOCNV counter          40.31
!     which counts the number of grid points over the four sweeps         40.31
!     in which the SIP solver did not converge.                           40.31
!----------------------------------------------------------------------   40.31
      !$OMP ATOMIC
      INOCNV = INOCNV + INOCNT
      IF (CALM_ON) THEN
         !$OMP ATOMIC
         NCALM = NCALM + NCALM_T
      END IF

!----------------------------------------------------------------------   40.31
!     Synchronize threads before master thread stores source terms        40.31
!     and computes wave induced setup.                                    40.31
!----------------------------------------------------------------------   40.31
      !$OMP BARRIER
!
!----------------------------------------------------------------------   40.22
!     Begin master thread region.                                         40.22
!----------------------------------------------------------------------   40.22
      !$OMP MASTER

      IF ( ITEST.GE.30 .OR. IDEBUG.EQ.1 ) THEN
         NWETP = 0
         do IP = 2, MCGRD
            IF (COMPDA(IP,JDP2).GT.DEPMIN) NWETP = NWETP + 1
         end do

         MXNFL = MAXVAL(NFLIM)
         NPFL  = COUNT(MASK=NFLIM>0)

         MNISL = MINVAL(ISLMIN)

         MXNFR = MAXVAL(NRSCAL)
         NPFR  = COUNT(MASK=NRSCAL>0)

         NVARW = 0
         IF (IQCM.NE.0) THEN
!             --- compute Wigner variance and count negative ones         41.90
            DO IP = 2, MCGRD
               IF (COMPDA(IP,JDP2).GT.DEPMIN) THEN
                  VARW = 0.
                  DO IS = 1, MSC
                     DO ID = 1, MDC
                        VARW = VARW + AC2(ID,IS,IP)
                     ENDDO
                  ENDDO
                  IF (VARW.LT.0.) NVARW = NVARW + 1
               ENDIF
            ENDDO
         ENDIF

! ======================================================================
!
!          Gather data meant for global reductions in arrays
!          IARR and ARR within distributed-memory environment
!
! ======================================================================
!
         IF (mpi_backend_enabled) THEN
            IARR(1) = NWETP
            IARR(2) = NPFL
            IARR(3) = NPFR
            IARR(4) = INOCNV
            IARR(5) = NVARW
!                                                                         40.23
            ARR(1)  = REAL(MXNFL)
            ARR(2)  = REAL(MXNFR)
!                                                                         40.23
!          --- carry out reductions across all nodes
!                                                                         40.23
            CALL SWREDUCE(   ARR, 4, SWMAX )
            IF (STPNOW()) SWCOMP_STOP_REQUESTED = .TRUE.
            CALL SWREDUCE(  IARR, 5, SWSUM )
            IF (STPNOW()) SWCOMP_STOP_REQUESTED = .TRUE.
            CALL SWREDUCE( MNISL, 1, SWMIN )
            IF (STPNOW()) SWCOMP_STOP_REQUESTED = .TRUE.
!
            NWETP     = IARR(1)
            NPFL      = IARR(2)
            NPFR      = IARR(3)
            INOCNV    = IARR(4)
            NVARW     = IARR(5)
!                                                                         40.23
            MXNFL     = NINT(ARR(1))
            MXNFR     = NINT(ARR(2))
         END IF
!
         FRAC = REAL(NPFL)*100./REAL(NWETP)
         IF(NPFL.GT.0) WRITE(PRINTF, &
               "(1X,'use of ',A9,' in ',F6.2, ' % of wet points with maximum in spectral space = ', I4)") 'limiter',FRAC,MXNFL
         IF (NSTATC.EQ.0 .AND. NPFL.GT.0 .AND. IAMMASTER) &
            WRITE(SCREEN, &
                  "(1X,'use of ',A9,' in ',F6.2, ' % of wet points with maximum in spectral space = ', I4)") 'limiter',FRAC,MXNFL

         IF (NPFL.GT.0) WRITE(PRINTF, &
               "(1X, 'lowest frequency occured above which limiter is applied = ', F7.4,' Hz')") SPCSIG(MNISL)/PI2
         IF (NSTATC.EQ.0 .AND. NPFL.GT.0 .AND. IAMMASTER) &
            WRITE(SCREEN,"(1X, 'lowest frequency occured above which limiter is applied = ', F7.4,' Hz')") SPCSIG(MNISL)/PI2

         FRAC = REAL(NPFR)*100./REAL(NWETP)
         IF(NPFR.GT.0) WRITE(PRINTF, &
               "(1X,'use of ',A9,' in ',F6.2, ' % of wet points with maximum in spectral space = ', I4)") 'rescaling',FRAC,MXNFR
         IF (NSTATC.EQ.0 .AND. NPFR.GT.0 .AND. IAMMASTER) &
            WRITE(SCREEN, &
                  "(1X,'use of ',A9,' in ',F6.2, ' % of wet points with maximum in spectral space = ', I4)") 'rescaling',FRAC,MXNFR

         IF (IQCM.NE.0) THEN
            FRAC = REAL(NVARW)*100./REAL(NWETP)
            IF(NVARW.GT.0) WRITE(PRINTF,"(1X,'occurence of ',A17,' in ',F6.2, ' % of wet points')") 'negative variance',FRAC
            IF (NSTATC.EQ.0 .AND. NVARW.GT.0 .AND. IAMMASTER) &
               WRITE(SCREEN,"(1X,'occurence of ',A17,' in ',F6.2, ' % of wet points')") 'negative variance',FRAC
         ENDIF

      END IF

!       *** store the source terms for test gridpoints  ***
!       *** in the files IFPAR, IFS1D and IFS2D         ***
!
      IF (timing_enabled) CALL SWTSTA(105)
      IF (NPTST.GT.0 .AND. NSTATM.EQ.0 &
         ) THEN
         IF (IFPAR.GT.0) WRITE (IFPAR, "(I4, T41, 'iteration')") ITER
         IF (IFS1D.GT.0) WRITE (IFS1D, "(I4, T41, 'iteration')") ITER
         IF (IFS2D.GT.0) WRITE (IFS2D, "(I4, T41, 'iteration')") ITER
         CALL PLTSRC (SWTSDA(1,1,1,JPWNDS)  ,SWTSDA(1,1,1,JPWNDD)  , &
            SWTSDA(1,1,1,JPWCAP)  ,SWTSDA(1,1,1,JPBTFR)  , &
            SWTSDA(1,1,1,JPWBRK)  ,SWTSDA(1,1,1,JP4S)    , &
            SWTSDA(1,1,1,JP4D)    ,SWTSDA(1,1,1,JPTRI)   , &
            SWTSDA(1,1,1,JPVEGT)  ,SWTSDA(1,1,1,JPTURB)  , &
            SWTSDA(1,1,1,JPMUD)   ,SWTSDA(1,1,1,JPICE)   , &
            SWTSDA(1,1,1,JPBRAG)  ,SWTSDA(1,1,1,JPQCS)   , &
            SWTSDA(1,1,1,JPSWEL)  , &
            AC2                   ,SPCSIG                , &
            COMPDA(1,JDP2)        ,XYTST                 , &
            KGRPNT                )
      END IF
      IF (timing_enabled) CALL SWTSTO(105)
!
!----------------------------------------------------------------------   40.31
!     End master thread region before parallel set-up and accuracy.       40.31
!----------------------------------------------------------------------   40.31
      !$OMP END MASTER
!
!       *** compute wave-induced setup (parallel across OpenMP team) ***  32.02
!
      IF (LSETUP.GT.0) THEN
         !$OMP BARRIER
         !$OMP MASTER
         IF (timing_enabled) CALL SWTSTA(106)
         !$OMP END MASTER
         CALL SETUPP ( KGRPNT, MSTPDA, SETPDA, AC2, COMPDA(1,JDP2), &
            COMPDA(1,JDPSAV), COMPDA(1,JSETUP), &
            XCGRID, YCGRID, SPCSIG, SPCDIR, SETUP_CONVERGED, ITER )
         !$OMP BARRIER
!        the set-up has just been added to the water depth;
!        DEPTH_NAN is shared and read by all threads after the barrier below
         !$OMP MASTER
         CALL SWDEPCHK ( COMPDA, DEPTH_NAN )
         IF (DEPTH_NAN) SWCOMP_STOP_REQUESTED = .TRUE.
         IF (timing_enabled) CALL SWTSTO(106)
         !$OMP END MASTER
         !$OMP BARRIER
         IF (.NOT.SWCOMP_STOP_REQUESTED .AND. ITER.LT.ITERMX) THEN
            CALL SWAPRE_REFRESH_IN_PARALLEL ( COMPDA(1,JDP2), COMPDA(1,JMUDL2), SPCSIG )
            !$OMP BARRIER
            CALL SWP_CACHE_REFRESH_IN_PARALLEL ( KGRPNT, XCGRID, YCGRID, &
               COMPDA(1,JDP1), COMPDA(1,JDP2), CROSS, SPCSIG, SPCDIR )
            !$OMP BARRIER
         END IF
      END IF
!
!       *** check if numerical accuracy has been reached       ***
!       *** this is done in parallel within OpenMP environment ***        40.31
!
      IF (NEED_ACC) THEN
         IF (timing_enabled) CALL SWTSTA(102)
         IF (PNUMS(PNUMS_STOPTY).EQ.0.) THEN
            CALL SACCUR (COMPDA(1,JDP2),KGRPNT          , &
               XYTST           , &
               AC2             ,SPCSIG          ,ACCUR           , &
               HSAC1           ,HSAC2           ,SACC1           , &
               SACC2           ,COMPDA(1,JDHS)  ,COMPDA(1,JDTM)  , &
               I1MYC           ,I2MYC           ,TESTFL          )
         ELSE IF (PNUMS(PNUMS_STOPTY).EQ.1.) THEN
            CALL SWSTPC ( HSAC0         ,HSAC1           ,HSAC2 , &
               SACC0         ,SACC1           ,SACC2 , &
               HSDIFC        ,TMDIFC          , &
               COMPDA(1,JDHS),COMPDA(1,JDTM)  , &
               COMPDA(1,JDP2),ACCUR           , &
               I1MYC         ,I2MYC           )
         END IF
         IF (timing_enabled) CALL SWTSTO(102)
      END IF
!
!----------------------------------------------------------------------   40.31
!     Begin master thread region.                                         40.31
!----------------------------------------------------------------------   40.31
      !$OMP MASTER
!
!       *** info regarding the iteration process and the accuracy ***

      IF (PNUMS(PNUMS_STOPTY).EQ.1. .AND. ITER.EQ.1) THEN
         WRITE(PRINTF,"(' not possible to compute, first iteration',/)")
         IF (NSTATC.EQ.0.AND.IAMMASTER) WRITE(SCREEN,"(' not possible to compute, first iteration',/)")
      ELSE
         WRITE(PRINTF,"(' accuracy OK in ',F6.2, ' % of wet grid points (',F6.2,' % required)',/ )") ACCUR,PNUMS(PNUMS_NPNTS)
         IF (NSTATC.EQ.0.AND.IAMMASTER) &
            WRITE(SCREEN,"(' accuracy OK in ',F6.2, ' % of wet grid points (',F6.2,' % required)',/ )") ACCUR,PNUMS(PNUMS_NPNTS)
      END IF

!       *** NUMERIC FREEZE: from the fourth iteration on, a grid point ***
!       *** whose wave height changed less than [tol] (relative) in    ***
!       *** this iteration, and so did that of its eight neighbours,   ***
!       *** is left out of the next one. Every fifth iteration         ***
!       *** computes every point. A point left out keeps its budget    ***
!       *** of its last computation, like its other quantities, so     ***
!       *** that which points are left out does not depend on output.  ***

      IF (FREEZE_ON) THEN
         FROZEN = .FALSE.
         IF (ITER.GE.3 .AND. MOD(ITER+1,5).NE.0) THEN
!           with MPI the wave heights of the halo come from the neighbouring
!           subdomain, so that every point decides as in a serial run
            IF (mpi_backend_enabled) THEN
               CALL exchange_swan_field(HSAC1, KGRPNT)
               CALL exchange_swan_field(HSAC2, KGRPNT)
            END IF
            DO IP = 1, MCGRD
               QUIET(IP) = HSAC2(IP).GT.0. .AND. &
                  ABS(HSAC2(IP)-HSAC1(IP)).LE.FREEZE_TOL*HSAC2(IP)
            END DO
            QUIET(1) = .TRUE.
            DO IY = 1, MYC
               DO IX = 1, MXC
                  IP = KGRPNT(IX,IY)
                  IF (IP.LE.1) CYCLE
                  IF (.NOT.QUIET(IP)) CYCLE
                  FROZEN(IP) = .TRUE.
                  DO IYN = MAX(1,IY-1), MIN(MYC,IY+1)
                     DO IXN = MAX(1,IX-1), MIN(MXC,IX+1)
                        IPN = KGRPNT(IXN,IYN)
                        IF (.NOT.QUIET(IPN)) FROZEN(IP) = .FALSE.
                     END DO
                  END DO
               END DO
            END DO
         END IF
         NFROZEN = COUNT(FROZEN)
         WRITE(PRINTF,"(' NUMERIC FREEZE: ',I0,' grid points left out of the next iteration')") NFROZEN
      END IF

!       *** defect of the action balance over the wet points this ***
!       *** process owns; the halo belongs to a neighbour           ***

      IF (BALANCE_RESIDUAL%enabled) THEN
         RX1 = 1
         IF (.NOT.LMXF) RX1 = 1+IHALOX
         RX2 = MXC
         IF (.NOT.LMXL) RX2 = MXC-IHALOX
         RY1 = 1
         IF (.NOT.LMYF) RY1 = 1+IHALOY
         RY2 = MYC
         IF (.NOT.LMYL) RY2 = MYC-IHALOY
         RESIDUAL_COUNTED = .FALSE.
         DO IY = RY1, RY2
            DO IX = RX1, RX2
               IP = KGRPNT(IX,IY)
               IF (IP.GT.1) RESIDUAL_COUNTED(IP) = COMPDA(IP,JDP2).GT.DEPMIN
            END DO
         END DO
         CALL summarize_balance_residual(BALANCE_RESIDUAL, RESIDUAL_COUNTED, RESIDUAL_SUPPORTED, RESIDUAL_SUMMARY, &
            KEEP=FROZEN)
         IF (mpi_backend_enabled) THEN
            IF (STPNOW()) SWCOMP_STOP_REQUESTED = .TRUE.
         END IF
         CALL write_balance_residual(PRINTF, RESIDUAL_SUMMARY, PNUMS(PNUMS_RESTOL))
         IF (NSTATC.EQ.0.AND.IAMMASTER) &
            CALL write_balance_residual(SCREEN, RESIDUAL_SUMMARY, PNUMS(PNUMS_RESTOL))
         RESIDUAL_REACHED = balance_residual_reached(RESIDUAL_SUMMARY, PNUMS(PNUMS_RESTOL))
      END IF

!       *** extrapolated change of Hs, every [nstep] iterations     ***

      IF (HS_EXTRAPOLATION%check(ITER, AC2, SPCSIG, COMPDA(:,JDP2), KGRPNT)) THEN
         CALL HS_EXTRAPOLATION%write(PRINTF)
         IF (IAMMASTER) CALL HS_EXTRAPOLATION%write(SCREEN)
      END IF

!       *** number of points in which the penta-diagonal solver ***
!       *** did not converged                                   ***

      IF ( ITEST.GE.30 .OR. IDEBUG.EQ.1 ) THEN
         IF ((DYNDEP .OR. ICUR.EQ.1) .AND. INOCNV .NE. 0) THEN
            WRITE(PRINTF,"(2X,'SIP solver: no convergence in ',I4,' gridpoints')") INOCNV
         END IF
      END IF

!       --- exchange COMPDA at subdomain interfaces
!           within distributed-memory environment
!
      IF (mpi_backend_enabled) THEN
         IF (timing_enabled) CALL SWTSTA(213)
         CALL exchange_swan_fields(COMPDA, MCMVAR, KGRPNT)
         IF (timing_enabled) CALL SWTSTO(213)
         IF (STPNOW()) SWCOMP_STOP_REQUESTED = .TRUE.
      END IF
!
!       --- store QC bulk dissipation for the next iteration              41.91
      IF ( ISURF.GT.0 .AND. IGEN.EQ.4 ) THEN
!          --- make it global first and then scatter it to all nodes
         CALL SWCOLLECT ( disbk0, disbk1, .FALSE. )
         CALL SWBROADC  ( disbk0, MCGRDGL )
         IF (mpi_backend_enabled) THEN
            IF (STPNOW()) SWCOMP_STOP_REQUESTED = .TRUE.
         END IF
      ENDIF

!----------------------------------------------------------------------   40.22
!     End master thread region.                                           40.22
!----------------------------------------------------------------------   40.22
      !$OMP END MASTER

!----------------------------------------------------------------------   40.22
!     Synchronize threads before checking accuracy and before             40.22
!     starting next iteration.                                            40.22
!----------------------------------------------------------------------   40.22
      !$OMP BARRIER
!
!       --- a NaN water depth after the set-up: stop iterating (BF-61)
      IF (DEPTH_NAN) EXIT iteration_loop
!
!       --- a severe error during the previous iteration (STPNOW in an
!           MPI run): stop iterating. Upstream returns from SWCOMP at
!           once; inside the parallel region only the flag can be set,
!           so the iteration that saw it is completed first
      IF (SWCOMP_STOP_REQUESTED) EXIT iteration_loop
!
!       --- check if breaker index for BKD needs to be modified           41.96
      IF (MODGAM .AND. ACCUR.GE.PNUMS(PNUMS_BKDACC)) MODGAM = .FALSE.

!       *** if accuracy has been reached then the iteration ***
!       *** can be terminated ---> EXIT iteration_loop      ***

      IF ( (ITER.NE.1 .OR. PNUMS(PNUMS_STOPTY).EQ.0.) .AND. &
         ACCUR.GE.PNUMS(PNUMS_NPNTS) .AND. RESIDUAL_REACHED .AND. &
         (.NOT.HS_EXTRAPOLATION%enabled .OR. HS_EXTRAPOLATION%reached) ) EXIT iteration_loop

!       *** Anderson acceleration of stationary sweeps (NUMERIC ANDERSON) ***

      IF (ANDERSON%enabled .AND. ITER.LT.ITERMX) THEN
         CALL ANDERSON%step(AC2)
         IF (ANDERSON%applied .AND. mpi_backend_enabled .AND. PARLL) THEN
            !$OMP SINGLE
            CALL complete_sweep_iteration(AC2, KGRPNT, STOP_REQUESTED)
            IF (STOP_REQUESTED) SWCOMP_STOP_REQUESTED = .TRUE.
            !$OMP END SINGLE
         END IF
      END IF

   end do iteration_loop
   IF (timing_enabled) CALL SWTSTO(103)
!
!----------------------------------------------------------------------   40.22
!     Begin deallocate private arrays.                                    40.22
!----------------------------------------------------------------------   40.22
   IF (timing_enabled) CALL SWTSTA(101)
   DEALLOCATE(IDCMIN)
   DEALLOCATE(IDCMAX)
   DEALLOCATE(ISCMIN)
   DEALLOCATE(ISCMAX)
   DEALLOCATE(MASKLO)
   DEALLOCATE(MASKHI)
   CALL THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%SOURCE%DIA%RELEASE()
   DEALLOCATE(QTL1)
   DEALLOCATE(QTL2)
   DEALLOCATE(FBD)
   CALL THREAD_WORKSPACES%STRUCTURED(THREAD_INDEX)%SOURCE%FFT%RELEASE()
   IF (timing_enabled) CALL SWTSTO(101)
!----------------------------------------------------------------------   40.22
!     End deallocate private arrays.                                      40.22
!----------------------------------------------------------------------   40.22
!
!
!  give the thread the underflow mode back that it came with
   IF (IEEE_SUPPORT_UNDERFLOW_CONTROL(1.)) CALL IEEE_SET_UNDERFLOW_MODE(UNDERFLOW_WAS_GRADUAL)
!
!  the first thread leaves its test flag and its reduction factor of the
!  wind input for the part of the program that follows (see the
!  declaration of TESTFL and RDFSIN)
   !$OMP MASTER
   TESTFL_MASTER = TESTFL
   RDFSIN_MASTER = RDFSIN
   !$OMP END MASTER
!----------------------------------------------------------------------   40.22
!     End parallel region.                                                40.22
!----------------------------------------------------------------------   40.22
   !$OMP END PARALLEL

   IF (CALM_ON .AND. NCALM.GT.0) WRITE(PRINTF, &
      "(' NUMERIC FREEZE: ',I0,' updates of grid points without waves left out of time step ',I0)") &
      NCALM, IT

   IF (SWCOMP_STOP_REQUESTED) THEN
      CALL swp_cache_reset()
      IF (LSETUP.GT.0) CALL cleanup_setup_workspace()
      RETURN
   END IF

!     Warn when the frequency grid cuts off the spectral peak (a check of
!     this fork, see swan_frequency_range); stationary runs only.
   IF (NSTATC.EQ.0) CALL check_frequency_range(AC2, SPCSIG, COMPDA(:,JDP2), KGRPNT)
   IF (ANDERSON%enabled) THEN
      CALL ANDERSON%write_summary(PRINTF)
      IF (SCREEN.NE.PRINTF .AND. IAMMASTER) CALL ANDERSON%write_summary(SCREEN)
      CALL ANDERSON%release()
   END IF

!     Print message when the solver did not converge in setup calculation

   IF (.NOT.SETUP_CONVERGED) THEN
      WRITE(PRINTF,"(1X,'no convergence in set-up calculation')")
      IF (SCREEN.NE.PRINTF.AND.NSTATC.EQ.0.AND.IAMMASTER) &
         WRITE(SCREEN,"(1X,'no convergence in set-up calculation')")
   END IF

   IF (timing_enabled) CALL SWTSTA(105)
   IF (NPTST.GT.0 .AND. NSTATM.EQ.1 &
      ) THEN
      IF (IFPAR.GT.0) WRITE (IFPAR, "(A, T41, 'date-time')") CHTIME
      IF (IFS1D.GT.0) WRITE (IFS1D, "(A, T41, 'date-time')") CHTIME
      IF (IFS2D.GT.0) WRITE (IFS2D, "(A, T41, 'date-time')") CHTIME

      CALL PLTSRC (SWTSDA(1,1,1,JPWNDS)  ,SWTSDA(1,1,1,JPWNDD)  , &
         SWTSDA(1,1,1,JPWCAP)  ,SWTSDA(1,1,1,JPBTFR)  , &
         SWTSDA(1,1,1,JPWBRK)  ,SWTSDA(1,1,1,JP4S)    , &
         SWTSDA(1,1,1,JP4D)    ,SWTSDA(1,1,1,JPTRI)   , &
         SWTSDA(1,1,1,JPVEGT)  ,SWTSDA(1,1,1,JPTURB)  , &
         SWTSDA(1,1,1,JPMUD)   ,SWTSDA(1,1,1,JPICE)   , &
         SWTSDA(1,1,1,JPBRAG)  ,SWTSDA(1,1,1,JPQCS)   , &
         SWTSDA(1,1,1,JPSWEL)  , &
         AC2                   ,SPCSIG                , &
         COMPDA(1,JDP2)        ,XYTST                 , &
         KGRPNT                )
   END IF
   IF (timing_enabled) CALL SWTSTO(105)
!
!----------------------------------------------------------------------   40.22
!     Begin deallocate shared arrays.                                     40.22
!----------------------------------------------------------------------   40.22
   IF (timing_enabled) CALL SWTSTA(101)
   DEALLOCATE(SETPDA)
   DEALLOCATE(HSAC1)
   DEALLOCATE(HSAC2)
   DEALLOCATE(SACC1)
   DEALLOCATE(SACC2)
   DEALLOCATE(HSAC0)
   DEALLOCATE(FROZEN, QUIET)
   DEALLOCATE(HSDIFC)
   DEALLOCATE(SACC0)
   DEALLOCATE(TMDIFC)
   CALL BALANCE_RESIDUAL%finish()
   IF (ALLOCATED(RESIDUAL_COUNTED)) DEALLOCATE(RESIDUAL_COUNTED)
   DEALLOCATE(ISLMIN)
   DEALLOCATE(NFLIM)
   DEALLOCATE(NRSCAL)
   DEALLOCATE(SPHER_COS, SPHER_TANR)
   DEALLOCATE(MEMNL4)
   DEALLOCATE(MEMBRG)
   DEALLOCATE(MEMQCM)
   DEALLOCATE(MEMQCB)
   DEALLOCATE(MEMSINA)
   DEALLOCATE(MEMSINB)
   !$ DEALLOCATE(ROW_DONE)
   !$ DEALLOCATE(TILE_DEPS)
   !$ DEALLOCATE(READY_TX)
   !$ DEALLOCATE(READY_TY)
   DEALLOCATE(SWTSDA)
   IF (NSTATC.EQ.0 .OR. DYNDEP .OR. LSETUP.GT.0 .OR. IT.GE.MTC) CALL swp_cache_reset()
   IF (LSETUP.GT.0) CALL cleanup_setup_workspace()
   IF (timing_enabled) CALL SWTSTO(101)
!----------------------------------------------------------------------   40.22
!     End deallocate shared arrays.                                       40.22
!----------------------------------------------------------------------   40.22

   RETURN
end subroutine SWCOMP

!************************************************************************

!     Asks the processor to fetch the data that the sweep will read first
!     when it visits grid point (IX,IY): the spectrum of the point (AC2,
!     and AC1 in a nonstationary run), its entries in the caches of the
!     sweep and of the propagation, and the spectra of those upwind
!     neighbours that the calling thread did not just compute itself. All
!     spectra together are much larger than the caches, so without this
!     the visit begins by waiting for main memory. The sweep calls this for
!     the next point while it computes the present one. Nothing is
!     changed; a point outside the grid or on land is left alone.
!
!     KX_FIRST and KY_FIRST: the neighbours K points back in x (in y) are
!     fetched for K from KX_FIRST (KY_FIRST) up to the reach of the scheme,
!     one point for first-order schemes and two for second-order ones. A
!     neighbour that the thread computed a moment ago is still in its
!     cache, and asking for it again only takes the slots of the processor
!     for outstanding fetches, which then hold up the work: in a row of the
!     sweep on one thread that cost 11% of the run time of the so-rp deck
!     (VTune, 3 December 2026). So a row of the sweep passes 3 for both,
!     and a tile only asks for the neighbours that lie in another tile.
SUBROUTINE PREFETCH_SWEEP_POINT(IX, IY, KSX, KSY, SWPDIR, KX_FIRST, KY_FIRST, KGRPNT, AC2, AC1, HAS_AC1)

   USE, INTRINSIC :: ISO_C_BINDING, ONLY: C_SIZE_T
   USE swan_prefetch, ONLY: prefetch_range
   USE m_propcache, ONLY: swp_cache_valid, swp_kc, swp_r, swp_win, swp_refr, prop_kwave, &
      prop_cgo, prop_sinh2
   USE swan_computational_grid, ONLY: MXC, MYC, MCGRD
   USE swan_spectral_grid, ONLY: MDC, MSC
   USE swan_propagation_scheme, ONLY: PROPSC

   IMPLICIT NONE(TYPE, EXTERNAL)

   INTEGER, INTENT(IN) :: IX, IY, KSX, KSY, SWPDIR, KX_FIRST, KY_FIRST
   INTEGER, INTENT(IN) :: KGRPNT(MXC,MYC)
   REAL, INTENT(IN) :: AC2(MDC,MSC,MCGRD), AC1(MDC,MSC,MCGRD)
   LOGICAL, INTENT(IN) :: HAS_AC1

   INTEGER :: IP, IPU, K, NBACK, IXU, IYU
   INTEGER(C_SIZE_T) :: SPEC_BYTES, FREQ_BYTES

   IF (IX.LT.1 .OR. IX.GT.MXC .OR. IY.LT.1 .OR. IY.GT.MYC) RETURN
   IP = KGRPNT(IX,IY)
   IF (IP.LE.1) RETURN
   SPEC_BYTES = 4_C_SIZE_T * INT(MDC, C_SIZE_T) * INT(MSC, C_SIZE_T)
   FREQ_BYTES = 4_C_SIZE_T * INT(MSC, C_SIZE_T)

   CALL prefetch_range(AC2(1,1,IP), SPEC_BYTES)
   IF (HAS_AC1) CALL prefetch_range(AC1(1,1,IP), SPEC_BYTES)

!  upwind neighbours; second-order schemes reach two points back
   NBACK = 1
   IF (PROPSC.GE.2) NBACK = 2
   DO K = MAX(1, KX_FIRST), NBACK
      IXU = IX + K*KSX
      IF (IXU.GE.1 .AND. IXU.LE.MXC) THEN
         IPU = KGRPNT(IXU,IY)
         IF (IPU.GT.1) CALL prefetch_range(AC2(1,1,IPU), SPEC_BYTES)
      END IF
   END DO
   DO K = MAX(1, KY_FIRST), NBACK
      IYU = IY + K*KSY
      IF (IYU.GE.1 .AND. IYU.LE.MYC) THEN
         IPU = KGRPNT(IX,IYU)
         IF (IPU.GT.1) CALL prefetch_range(AC2(1,1,IPU), SPEC_BYTES)
      END IF
   END DO

   IF (swp_cache_valid) THEN
      CALL prefetch_range(swp_kc(1,IP,SWPDIR), 4_C_SIZE_T * INT(SIZE(swp_kc,1), C_SIZE_T))
      CALL prefetch_range(swp_r(1,IP,SWPDIR), 16_C_SIZE_T)
      CALL prefetch_range(swp_win(1,IP,SWPDIR), 8_C_SIZE_T)
      IF (ALLOCATED(swp_refr)) CALL prefetch_range(swp_refr(1,1,IP), 3_C_SIZE_T * FREQ_BYTES)
   END IF
   IF (ALLOCATED(prop_kwave)) THEN
      CALL prefetch_range(prop_kwave(1,IP), FREQ_BYTES)
      CALL prefetch_range(prop_cgo(1,IP), FREQ_BYTES)
   END IF
   IF (ALLOCATED(prop_sinh2)) CALL prefetch_range(prop_sinh2(1,IP), FREQ_BYTES)

END SUBROUTINE PREFETCH_SWEEP_POINT

!************************************************************************

SUBROUTINE SWOMPU (SWPDIR, KSX, KSY, IX, IY, DDX, DDY, DT, XIS, SWTSDA, INOCNV, AC2, COMPDA, SPCDIR, &
      SPCSIG, XYTST, ITER, CGO, CGO1, CAX, CAY, CAS, CAD, SWMATR, LSWMAT, KWAVE, DMW, ALIMW, GROWW, &
      ITERATION_CACHE, QTL1, QTL2, WINDOW, ANYWND, AC1, IT, XCGRID, YCGRID, KGRPNT, CROSS, OBREDF, &
      REFLSO, OBST_DIRTY, FBD, ISLMIN, NFLIM, NRSCAL, URMSTOP, CAX1, CAY1, DIFFR, TRIADS, SNL4, SPECTRAL_POWERS, &
      WCAP_WORKSPACE, DIA_WORKSPACE, FFT_WORKSPACE, BALANCE_RESIDUAL, TESTFL, RDFSIN, &
      SPHER_COS, SPHER_TANR)

!************************************************************************

   USE, INTRINSIC :: ISO_FORTRAN_ENV, ONLY: INT16, INT64
   USE swan_service_interfaces, ONLY: STRACE, internal_error
   USE swan_services, ONLY: SWTRCF
   USE swan_balance_residual, ONLY: balance_residual_t, accumulate_balance_defect
   USE swan_propagation, ONLY: ADDDIS, DSPHER, SPREDT, SPROSD, SPROXY, SWAPAR, SWGEOM, SWPSEL
   USE m_propcache, ONLY: prop_cache_valid, prop_cache_old_valid, prop_kwave, prop_cgo, prop_dmw, &
      prop_sinh2kd, swp_cache_valid, swp_refr_valid, swp_r, swp_kc, swp_win, &
      swp_idcmin, swp_idcmax, swp_isstop, swp_cur_grad, swp_cos_lat, &
      swp_is_refr_max, SWP_FLAG_FAST_OK, SWP_FLAG_SKIP, SWP_FLAG_ALL5_WET, &
      SWP_FLAG_SAME_RANGE, SWP_FLAG_NO_SHEAR, SWP_FLAG_FULL_IS
   USE swan_wind_source, ONLY: WINDP1, WINDP1_SWELL_FAST, WINDP3
   USE swan_diagnostics_level
   USE swan_io_units
   USE swan_run_mode
   USE swan_stencil, ONLY: MICMAX
   USE swan_physics_selection
   USE swan_numerics
   USE swan_physical_settings
   USE swan_computational_grid
   USE swan_spectral_grid
   USE swan_compda_layout
   USE swan_test_output
   USE swan_propagation_scheme
   USE swan_spherical_geometry
   USE SwanQCM
   USE M_PARALL

   IMPLICIT NONE(TYPE, EXTERNAL)

   TYPE(point_integrals_t) :: POINT_INTEGRALS
   TYPE(test_output_t) :: TEST_OUTPUT
   TYPE(source_budget_t) :: SOURCE_BUDGET
   TYPE(system_matrix_t) :: SYSTEM_MATRIX
   INTEGER :: st_ix(MICMAX), st_iy(MICMAX), st_kc(MICMAX), st_nm
   REAL :: st_co(MICMAX)

!  Thread-local stencil scratch. SWOMPU runs inside the solver's OpenMP
!  region, so one thread's grid point must never be visible to another
!  through module storage. Every consumer below receives these explicitly.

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
!     30.80: Nico Booij
!     30,81: Annette Kieftenburg
!     30.82: IJsbrand Haagsma
!     30.90: IJsbrand Haagsma (Equivalence version)
!     32.02: Roeland Ris & Cor van der Schelde (1D-version)
!     33.08: W. Erick Rogers (some S&L scheme-related changes)
!     33.09: Nico Booij (spherical coord.)
!     33.10: Nico Booij and Erick Rogers (2nd order upwind)
!     34.01: Jeroen Adema
!     40.00: Nico Booij
!     40.02: IJsbrand Haagsma
!     40.03, 40.13: Nico Booij
!     40.08: Erick Rogers
!     40.09: Annette Kieftenburg
!     40.16: IJsbrand Haagsma
!     40.17: IJsbrand Haagsma
!     40.22: John Cazes and Tim Campbell
!     40.23: Marcel Zijlema
!     40.28: Annette Kieftenburg
!     40.30: Marcel Zijlema
!     40.41: Marcel Zijlema
!     40.59: W. Erick Rogers
!     40.61: Roop Lalbeharry
!     41.75: W. Erick Rogers
!     41.90: Gal Akrish, Pieter Smit and Marcel Zijlema
!
!  1. Updates
!
!     30.72, Nov. 97: Declaration of ISTAT, ITFRE, DDIR, DX, DY, GRAV,
!                     PI, U10 and WDIC removed because they are
!                     common and already declared in the INCLUDE file
!     32.02, Jan. 98: Introduced 1D-version
!     30.72, Feb. 98: Introduced generic names XCGRID, YCGRID and SPCSIG for SWAN
!     30.72, Feb. 98: Modified argument list for update CGSTAB solver
!     30.70, Feb. 98: argument list of WINDP1 changed, current vel. added
!     40.00, July 98: KCGRD removed from Call WINDP1
!     40.00, Aug. 98: argument OBREDF added in call SPREDT
!                     subr SWTRCF called to calculate obstacle reduction factors
!     30.90, Oct. 98: Introduced EQUIVALENCE POOL-arrays
!     30.82, Oct. 98: Updated description several variables
!     30.80, Nov. 98: Provision for limitation on Ctheta (refraction)
!     30.81, Jan. 99: Replaced variable STATUS by IERR (because STATUS is a
!                     reserved word)
!     34.01, Feb. 99: Introducing STPNOW
!     33.08  July 98: some S&L scheme-related changes
!     30.80, Aug. 99: Argument list SPROSD modified
!     40.10, Nov. 99: two arguments in call SWTRCF changed;
!                     CHS -> COMPDA(1,JHS) and WLEV2 -> COMPDA(1,JWLV2)
!     33.09, Nov. 99: call DSPHER added (ray curvature due to spherical coord.)
!     33.10, Jan. 00: changes re: the SORDUP scheme
!     40.09, May  00: Argument list SWTRCF modified
!     40.03, Jun. 00: new version of SPROSD has new argument list
!                     Ursell array added to argument list of SDISPA and SOURCE
!                     readability of test output improved
!     40.10, Sep. 00: Replaced SDISPA with SINTGRL
!     40.02, Sep. 00: Replaced SWMATR(1,1,JABIN) with LSWMAT (logical equivalence)
!     40.13, Mar. 01: if point was dry at previous time level, fall back to BSBT scheme
!                     order of calling SWAPAR and SPROXY changed, in order
!                     to get correct values of CGO as input to SPROXY
!     40.22, Sep. 01: Removed WAREA constructs and split SWMATR into      40.22
!                     SWMATR(real) and LSWMAT(logical).                   40.22
!     40.22, Sep. 01: Changed array definitions to use the parameter      40.22
!                     MICMAX instead of ICMAX.                            40.22
!     40.13, Oct. 01: loop over IC moved to subroutines SWAPAR and SPROXY
!     40.16, Dec. 01: Implementation of limiter switches
!     40.17, Dec. 01: Implementation of Multiple DIA
!     40.28, Dec. 01: Argument list SWTRCF modified                       40.28
!     40.23, Aug. 02: Print of CPU times added
!     40.23, Aug. 02: Introducing arrays NFLIM and NRSCAL
!     40.30, Mar. 03: correcting indices of test point with offsets MXF, MYF
!     40.08, Mar. 03: Dimensioning of RDX, RDX changed to be consistent   40.08
!                     with other subroutines
!     40.41, Aug. 04: code optimization
!     40.41, Oct. 04: common blocks replaced by modules, include files removed
!     40.59, Aug. 07: stencil numbering made consistent, so that if used for
!                     varied purposes (e.g. SPROSD), if-then not required
!     40.61, Nov. 06: Hersbach and Janssen (1999) limiter option added
!     41.75, Jan. 19: adding sea ice
!     41.90, Oct. 21: adding QC scattering
!
!  2. Purpose
!
!     This subroutine computes the wave spectrum for one sweep
!     direction, and is called four times per iteration.
!
!  3. Method
!
!
!    THIS IS THE STENCIL USED WITH THE S&L SCHEME:                        33.08
!                                                                         33.08
!      IY+1                 o 11 o 4  o 12                                33.08
!                           |    |    |                                   33.08
!                 8    6    | 2  | 1  | 5                                 33.08
!      IY         O----O----O----*----O                                   33.08
!                           |    |    |                                   33.08
!                           10   | 3  | 13                                33.08
!      IY-1                 o----o----o                                   33.08
!                                |                                        33.08
!                                |                                        33.08
!      IY-2                      O 7                                      33.08
!                                |                                        33.08
!                                |                                        33.08
!      IY-3                      O 9                                      33.08
!
!                 ^    ^    ^    ^    ^
!                 |    |    |    |    |                                   33.08
!               IX-3 IX-2 IX-1  IX  IX+1
!
!     1: IX  , IY                                                         33.10
!     2: IX-1, IY                                                         33.10
!     3: IX  , IY-1                                                       33.10
!     4: IX  , IY+1                                                       33.10
!     5: IX+1, IY                                                         33.10
!     6: IX-2, IY                                                         33.10
!     7: IX  , IY-2                                                       33.10
!     8: IX-3, IY                                                         33.10
!     9: IX  , IY-3                                                       33.10
!    10: IX-1, IY-1                                                       33.10
!    11: IX-1, IY+1
!    12: IX+1, IY+1
!    13: IX+1, IY-1
!
!    THIS IS THE STENCIL USED WITH THE *OLD* SORDUP SCHEME:               40.59
!                                                                         33.10
!                      4    2                                             33.10
!      IY              O----O----* 1                                      33.10
!                                |                                        33.10
!                                |                                        33.10
!      IY-1                      O 3                                      33.10
!                                |                                        33.10
!                                |                                        33.10
!      IY-2                      O 5                                      33.10
!                                                                         33.10
!                      ^    ^    ^                                        33.10
!                      |    |    |                                        33.10
!                    IX-2 IX-1  IX                                        33.10
!     1: IX  , IY                                                         33.10
!     2: IX-1, IY                                                         33.10
!     3: IX  , IY-1                                                       33.10
!     4: IX-2, IY                                                         33.10
!     5: IX  , IY-2                                                       33.10
!
!    THIS IS THE STENCIL USED WITH THE *NEW* SORDUP SCHEME:               40.59
!    (NUMBERING HAS CHANGED)                                              40.59
!                                                                         40.59
!                                O 4(7)                                   40.59
!                                |                                        40.59
!                                |                                        40.59
!                  6(4)   2(2)   | 1(1) 5(6)                              40.59
!      IY          O------O------*------O                                 40.59
!                                |                                        40.59
!                                |                                        40.59
!                                |                                        40.59
!      IY-1                      O 3(3)                                   40.59
!                                |                                        40.59
!                                |                                        40.59
!                                |                                        40.59
!      IY-2                      O 7(5)                                   40.59
!                                                                         40.59
!                      ^    ^    ^                                        40.59
!                      |    |    |                                        40.59
!                    IX-2 IX-1  IX                                        40.59
!     1: IX  , IY                                                         40.59
!     2: IX-1, IY                                                         40.59
!     3: IX  , IY-1                                                       40.59
!     4: IX  , IY+1        7==>4                                          40.59
!     5: IX+1, IY          6==>5                                          40.59
!     6: IX-2, IY          4==>6                                          40.59
!     7: IX  , IY-2        5==>7                                          40.59
!                                                                         40.59
!  AND THE BSBT SCHEME:                                                   40.59
!                                                                         40.59
!                          O 4                                            40.59
!                          |                                              40.59
!                   2      | 1     5                                      40.59
!                   O------*------O                                       40.59
!                          |                                              40.59
!                          |                                              40.59
!                        3 O                                              40.59
!     1: IX  , IY                                                         40.59
!     2: IX-1, IY                                                         40.59
!     3: IX  , IY-1                                                       40.59
!     4: IX  , IY+1                                                       40.59
!     5: IX+1, IY                                                         40.59
!
!  4. Argument variables
!
!     ITER  : input Iteration counter for SWAN
!     IT    : input Time step counter for SWAN
!     ITERATION_CACHE   : input/output source terms kept from the previous
!                         iteration (MEMNL4, MEMBRG, MEMQCM, MEMQCB, MEMSINA,
!                         MEMSINB), passed on to SOURCE and QCSOURCE
!     WINDOW            : output directional and frequency window of the
!                         sweep in this grid point: IDCMIN, IDCMAX per
!                         frequency, ISCMIN, ISCMAX per direction, IDDLOW,
!                         IDDTOP, ISSTOP; computed here by SWPSEL, and the
!                         wind sector IDWMIN, IDWMAX by WINDP1
!     DIFFR             : input diffraction parameter and its x- and
!                         y-derivatives in each grid point
!     TRIADS            : input/output frequency- and depth-dependent data of
!                         the triad interactions
!     SNL4              : input/output precomputed tables of the quadruplet
!                         interactions
!     SPECTRAL_POWERS   : input powers 1 to 6 of the relative frequencies
!     WCAP_WORKSPACE    : input/output scratch of the whitecapping terms
!                         (spectral means) of this thread
!     DIA_WORKSPACE     : input/output scratch and coefficient tables of the
!                         DIA quadruplets of this thread
!     FFT_WORKSPACE     : input/output scratch of the Fourier transforms of
!                         the QC scattering of this thread
!     BALANCE_RESIDUAL  : input/output per grid point sums of the defect of
!                         the action balance (only if the balance residual is
!                         switched on, NUMERIC ... RESIDUAL)
!     TESTFL            : output whether this grid point is a test point.
!                         The routines called here get it as an argument;
!                         SWCOMP keeps the last value of each thread, because
!                         SACCUR prints on it
!     RDFSIN            : input/output reduction factor per frequency for the
!                         ST6 wind input of this thread. SWIND_DBYB computes
!                         it for this grid point; SURF_ROUGH_ECMWF reads the
!                         one of the grid point the thread computed before

   LOGICAL, INTENT(OUT) :: TESTFL
   LOGICAL, INTENT(INOUT) :: OBST_DIRTY
   REAL, INTENT(INOUT) :: RDFSIN(MSC+100)
   REAL, INTENT(IN) :: SPHER_COS(:,:), SPHER_TANR(:,:)
   TYPE(iteration_cache_t) :: ITERATION_CACHE
   TYPE(diffraction_state_t), INTENT(IN) :: DIFFR
   TYPE(triad_state_t), INTENT(INOUT) :: TRIADS
   TYPE(snl4_tables_t), INTENT(INOUT) :: SNL4
   TYPE(spectral_powers_t), INTENT(IN) :: SPECTRAL_POWERS
   TYPE(wcap_workspace_t), INTENT(INOUT) :: WCAP_WORKSPACE
   TYPE(dia_workspace_t), INTENT(INOUT) :: DIA_WORKSPACE
   TYPE(fft_workspace_t), INTENT(INOUT) :: FFT_WORKSPACE
   TYPE(balance_residual_t), INTENT(INOUT) :: BALANCE_RESIDUAL
   INTEGER ITER,   IT

! i   SPCDIR: (*,1); spectral directions (radians)                        30.82
!             (*,2); cosine of spectral directions                        30.82
!             (*,3); sine of spectral directions                          30.82
!             (*,4); cosine^2 of spectral directions                      30.82
!             (*,5); cosine*sine of spectral directions                   30.82
!             (*,6); sine^2 of spectral directions                        30.82
! i   SPCSIG: Relative frequencies in computational domain in sigma-space
! i   XCGRID: Coordinates of computational grid in x-direction            30.72
! i   YCGRID: Coordinates of computational grid in y-direction            30.72

   REAL :: SPCDIR(MDC,6)
   REAL :: SPCSIG(MSC)
   REAL :: XCGRID(MXC,MYC),    YCGRID(MXC,MYC)

!     Since the real piece of LSWMAT was removed, the dimensions of       40.22
!     LSWMAT are now MLSWMAT not MSWMAT.                                  40.22
   LOGICAL :: LSWMAT(MDC,MSC,MLSWMAT)
   INTEGER(INT64) :: NEG_MASK

!  7. Common blocks used
!
!
!  8. Subroutines used
!
!     SPREDT
!     SWAPAR
!     SPROXY
!     SINTGRL
!     SOURCE
!     ACTION
!     SOLMAT
!     SOLMT1
!     SPROSD
!     SWPSEL
!
!  9. Subroutines calling
!
!     SWCOMP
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
!     ---------------------------------------------------------
!     Call WINDP2 to compute some wave parameters necessarry for
!                 the wind subroutines. The wind sea energy spectrum
!                 is computed before every iteration
!     Compute for the two nearby points:
!       {to reduce the size of the arrays K, CPX, CPY, CAX, CAY, CAS, CAD
!       and CGO, CP use a FUNCTION ICODE(_,_) in were the information
!       of the nearby gridpoints is stored.
!       The size of the arrays of the wave parameters are reduced significantly,
!       par example: CAX(ID,IS,IX,IY) --> CAX(ID,IS,ICMAX)  with ICMAX = 3
!       If a higher order scheme is used ICMAX can be increased so that points
!       at locations ksx = -2,+2 and ksy = -2,+2 can be used:
!
!                                 o ksy=+2
!                                 |
!                                 |
!                                 o ksy=+1     with:  * = (0,0)
!                                 |
!                                 |
!                   o------o------*------o------o
!                ksx=-2   ksx=-1  |   ksx=+1   ksx=+2
!                                 |
!                                 o ksy=-1
!                                 |
!                                 |
!                                 o ksy=-2
!
!          Molecule:
!
!          (4)     2
!            o------o------* 1           Central grid point     : IC = 1              30.70(?), 33.10
!                          |             Point in X-direction   : IC = 2              30.70(?), 33.10
!                          |             Point in Y-direction   : IC = 3              30.70(?), 33.10
!                        3 o             Point in X-direction   : IC = (4)            30.70(?), 33.10
!                          |             Point in Y-diretion    : IC = (5)            30.70(?), 33.10
!                          |             5 gridpoints --> ICC = 5                     30.70(?), 33.10
!                      (5) o             ( ) = is not used by default (BSBT) scheme   30.70(?), 33.10
!
!          Notice that IX and IY are still in the argument list because of
!          the counter of DEP2(IX,IY) and UX2(IX,IY) and UY2(IX,IY) !
!
!     For every ICC = 1 to ICMAX do
!       If (ICC = 1) then
!         IC  = ICODE(0,0)                {central gridpoint}
!         ICX = IX
!         ICY = IY
!         --------------------------------------------------
!       Else if (ICC = 2) then
!         IC = ICODE(KSX,0)               {left or right gridpoint}
!         ICX = IX+KSX
!         ICY = IY
!         --------------------------------------------------
!       Else if (ICC = 3 ) then
!         IC = ICODE(0,KSY)               {top or bottom gridpoint)
!         ICX = IX
!         ICY = IY+KSY
!         --------------------------------------------------
!     End if
!
!     -----------------------------------------------------------------   40.00
!     For each gridpoint (IC=1,2,3)  do:
!       Call SWAPAR  to compute the wavenumber K and the group velocity CGO
!       Call SPROXY  to compute propagation velocities CAX, CAY of
!                    energy propagates
!       If central gridpoint (IC=1) do
!         Call SWGEOM  to compute geometric quantities due to
!                      curvilinear grid
!         Call SWPSEL  to compute the bins that fall within a sweep
!                      and which are propagated within a sweep
!         Call SPROSD  to calculate the propagation velocities in
!                      spectral space (CAS and CAD)
!     -------------------------------------------------------
!     If depth > 1.e-4 then do
!       If wind is present :
!         Call WINDP1 to compute the wind speed, PM frequency, mean
!                     wind direction, wind friction velocity and counters
!       -----------------------------------------------------------------
!       Call CNTAIL to compute the contribution of high frequency
!                   tail to the spectrum
!       -----------------------------------------------------------------
!       For the first iteration (ITER = 1), do:
!         Call SPREDT to estimate the action density in stationary mode
!       -----------------------------------------------------------------
!       Call SINTGRL to compute some wave parameters (mean frequency
!                    mean wave number, near bottom velocity and signi-
!                    ficant wave height, fraction of breaking waves
!       -----------------------------------------------------------------
!       Call SOURCE  to compute the source terms for each bin which fall
!                    within a sweep:
!                   1. Dissipation by wave-bottom effects
!                   2. Dissipation due to surf breaking
!                   3. Dissipation due to whitecapping
!                   4. Generation of wave energy by wind effects
!                   5. Nonlinear wave-wave interactions (quadruplets)
!                   6. Nonlinear wave-wave interactions (triads)
!                   7. Dissipation due to vegetation
!                   8. Dissipation due to turbulence
!                   9. Fluid mud-induced wave dissipation
!                  10. Dissipation by sea ice
!                  11. Bragg scattering
!       -----------------------------------------------------------------
!       Call ACTION  calculate the derivatives in x,y,s,d space and store
!                    the results in the corresponding arrays
!       -----------------------------------------------------------------
!       If a current is present do
!         If implicit scheme in frequency space do
!         -----
!           Call SWSIP    to solve penta-diagonal system by means
!                         of Stone's SIP solver
!         -----
!         endif
!       else if no current is present do
!         Call SOLMAT   to solve tri-diagonal system
!       end if
!     ------------------------------------------------------------------
!     CALL WINDP3   for a first or second generation model: limit the
!                   computed action density in a gridpoint according to
!                   the saturation spectra.
!     ---------------------------------------------------------
!     End of SWOMPU
!     ---------------------------------------------------------
!
! 13. Source text

   INTEGER  IC    ,IX    ,IY    ,IS    ,SWPDIR, &
      KSX   ,KSY   , &
      IDTOT ,ISTOT ,INOCNV
   INTEGER  LINK(MICMAX)

   REAL :: DDX, DDY, AC2TOT, THETAW, XIS, UFRIC
   REAL, TARGET :: ABRBOT, KMESPC, SMESPC, HS, ETOT, QBLOC
   REAL, TARGET :: HM, FPM, WIND10, ETOTW, SMEBRK, KTETA
   REAL(KIND=8) DT

   LOGICAL  INSIDE
   LOGICAL  LPREDT
!     SL_SAME_LEVELS : whether the S&L scheme can use the propagation
!                      velocities of the new time level for the old one
   LOGICAL  SL_SAME_LEVELS
!     FULL_SPROXY    : whether the propagation velocities are worked out
!                      for all bins at all points of the stencil
   LOGICAL  FULL_SPROXY, OLD_DEP_SAME, DIRECT_ADV, NEED_OLD_CGO, NEED_CAX_IS2, CACHE_DIRECT
   LOGICAL  USE_SWEEP_FAST, ZERO_REFR_TAIL_PT, CAS_IS_1D_PT, HAS_SHEAR_PT, FULL_IS_PT
   INTEGER  IS_REFR_MAX_PT, IDLO_C, IDHI_C, ID_CAS, NSEG_C, ISEG_C, SEG_LO_C(2), SEG_HI_C(2)
   INTEGER(INT16) :: SWP_FLAGS
   REAL :: CAST2_C, DLOC_C, KD_C, RDX1_H, RDX2_H, RDY1_H, RDY2_H
   REAL :: DXI_D_C, DETA_D_C, DHDX_C, DHDY_C, CAS_FAC_C
   REAL :: DXI_UX_C, DETA_UX_C, DXI_UY_C, DETA_UY_C, DUXDX_C, DUXDY_C, DUYDX_C, DUYDY_C
   REAL :: DUX_DY_SUM_C, CAS_BASE_C, CAST5_C, DIR_CUR_S_C(256)

   INTEGER :: XYTST(2*NPTST)
   INTEGER :: KGRPNT(MXC,MYC)
   INTEGER :: CROSS(2,MCGRD)
   TYPE(spectral_window_t) :: WINDOW

!     *** number of arrays for SWAN ***

   REAL  :: AC2(MDC,MSC,MCGRD)
   REAL  :: AC1(MDC,MSC,MCGRD)
   REAL, TARGET :: COMPDA(MCGRD,MCMVAR)
!     Changed ICMAX to MICMAX, since MICMAX doesn't vary over gridpoint   40.22
   REAL  :: CGO(MSC,MICMAX)          , &
      CGO1(MSC,MICMAX)         , &
      CAX(MDC,MSC,MICMAX)      , &
      CAY(MDC,MSC,MICMAX)      , &
      CAX1(MDC,MSC,MICMAX)     , &
      CAY1(MDC,MSC,MICMAX)     , &
      CAS(MDC,MSC,MICMAX)      , &
      CAD(MDC,MSC,MICMAX)
   REAL  :: ALIMW(MDC,MSC)
!              Since the logical piece of SWMATR was removed, the         40.22
!              dimensions of SWMATR are now MSWMATR not MSWMAT            40.22
   REAL, TARGET :: SWMATR(MDC,MSC,MSWMATR)
!     Changed ICMAX to MICMAX, since MICMAX doesn't vary over gridpoint   40.22
   REAL :: KWAVE(MSC,MICMAX), DMW(MSC,MICMAX), QTL1(:,:), QTL2(:,:), RDX(MICMAX), RDY(MICMAX), OBREDF(MDC,MSC,2), REFLSO(MDC,MSC)
   REAL, TARGET :: SWTSDA(MDC,MSC,NPTSTA,MTSVAR)
   REAL  :: FBD(MDC,MDC,MSC)
   REAL  :: URMSTOP(MCGRD)

   LOGICAL  GROWW(MDC,MSC)    , &
      ANYWND(MDC)
   LOGICAL :: HAS_ACTION_SUM, COMPUTE_ACTION_SUM, SWELL_VEC_HIT
   REAL, POINTER, CONTIGUOUS :: EARLY_AC2OLD(:,:)

   INTEGER :: ISLMIN(MCGRD), NFLIM(MCGRD), NRSCAL(MCGRD)

!     The QC-scattering and surf-breaking Fourier arrays arrive as the
!     per-thread FFT workspace; see swan_source_workspaces.

   INTEGER, SAVE :: IENT = 0
   INTEGER NLINK, II, INDEX, ID, &
      ID_MIN, ID_MAX, IDDUM
   REAL SP, TEMP

!     IPTST  : sequence number of the test point, if this grid point is one
!     PROPSL : propagation scheme used in this grid point: PROPSC, or a
!              lower order near a boundary, dry land or an obstacle
!              (1=BSBT, 2=SORDUP, 3=S&L; 0=the point is not in the grid, or
!              an upwind neighbour lies outside it)
   INTEGER IPTST, PROPSL

   POINT_INTEGRALS%ABRBOT => ABRBOT
   POINT_INTEGRALS%KMESPC => KMESPC
   POINT_INTEGRALS%SMESPC => SMESPC
   POINT_INTEGRALS%HS => HS
   POINT_INTEGRALS%ETOT => ETOT
   POINT_INTEGRALS%QBLOC => QBLOC
   POINT_INTEGRALS%HM => HM
   POINT_INTEGRALS%FPM => FPM
   POINT_INTEGRALS%WIND10 => WIND10
   POINT_INTEGRALS%ETOTW => ETOTW
   POINT_INTEGRALS%SMEBRK => SMEBRK
   POINT_INTEGRALS%KTETA => KTETA
   POINT_INTEGRALS%UBOT => COMPDA(:,JUBOT)
   POINT_INTEGRALS%USTAR => COMPDA(:,JUSTAR)
   POINT_INTEGRALS%ZELEN => COMPDA(:,JZEL)
   POINT_INTEGRALS%URSELL => COMPDA(:,JURSEL)
   POINT_INTEGRALS%TAUWV => COMPDA(:,JTAUW)
   POINT_INTEGRALS%BIPHAS => COMPDA(:,JBIPH)

   TEST_OUTPUT%PLWNDS => SWTSDA(:,:,:,JPWNDS)
   TEST_OUTPUT%PLWNDD => SWTSDA(:,:,:,JPWNDD)
   TEST_OUTPUT%PLWCAP => SWTSDA(:,:,:,JPWCAP)
   TEST_OUTPUT%PLBTFR => SWTSDA(:,:,:,JPBTFR)
   TEST_OUTPUT%PLSWEL => SWTSDA(:,:,:,JPSWEL)
   TEST_OUTPUT%PLWBRK => SWTSDA(:,:,:,JPWBRK)
   TEST_OUTPUT%PLNL4S => SWTSDA(:,:,:,JP4S)
   TEST_OUTPUT%PLNL4D => SWTSDA(:,:,:,JP4D)
   TEST_OUTPUT%PLVEGT => SWTSDA(:,:,:,JPVEGT)
   TEST_OUTPUT%PLTURB => SWTSDA(:,:,:,JPTURB)
   TEST_OUTPUT%PLMUD => SWTSDA(:,:,:,JPMUD)
   TEST_OUTPUT%PLICE => SWTSDA(:,:,:,JPICE)
   TEST_OUTPUT%PLBRAG => SWTSDA(:,:,:,JPBRAG)
   TEST_OUTPUT%PLTRI => SWTSDA(:,:,:,JPTRI)

   SOURCE_BUDGET%DISSC0 => SWMATR(:,:,JDIS0:JDIS0+MDISP-1)
   SOURCE_BUDGET%DISSC1 => SWMATR(:,:,JDIS1:JDIS1+MDISP-1)
   SOURCE_BUDGET%GENC0 => SWMATR(:,:,JGEN0:JGEN0+MGENR-1)
   SOURCE_BUDGET%GENC1 => SWMATR(:,:,JGEN1:JGEN1+MGENR-1)
   SOURCE_BUDGET%REDC0 => SWMATR(:,:,JRED0:JRED0+MREDS-1)
   SOURCE_BUDGET%REDC1 => SWMATR(:,:,JRED1:JRED1+MREDS-1)

   SYSTEM_MATRIX%IMATLA => SWMATR(:,:,JMATL)
   SYSTEM_MATRIX%IMATDA => SWMATR(:,:,JMATD)
   SYSTEM_MATRIX%IMATUA => SWMATR(:,:,JMATU)
   SYSTEM_MATRIX%IMATRA => SWMATR(:,:,JMATR)
   SYSTEM_MATRIX%IMAT5L => SWMATR(:,:,JMAT5)
   SYSTEM_MATRIX%IMAT6U => SWMATR(:,:,JMAT6)

   IF (LTRACE) CALL STRACE (IENT,'SWOMPU')

!     Stationary sweep fast path: when SWP_CACHE_PREPARE precomputed the
!     iteration-invariant stencil, contravariant grid derivatives, active
!     sector and refraction gradients for this point and sweep, restore
!     them directly instead of rebuilding the stencil and calling SWGEOM,
!     SPROXY, SWPSEL, SPROSD and DSPHER on every iteration.
!     The cold-start first iteration (ICOND /= 4, ITER == 1) stays on the
!     standard path so SPREDT receives CAX, CAY and ANYBIN.
   SWP_FLAGS = 0_INT16
   USE_SWEEP_FAST = .FALSE.
   CAS_IS_1D_PT = .FALSE.
   HAS_SHEAR_PT = .FALSE.
   FULL_IS_PT = .FALSE.
   IS_REFR_MAX_PT = MSC
   IF (swp_cache_valid) THEN
      st_ix(1) = IX
      st_iy(1) = IY
      st_kc(1) = KGRPNT(IX,IY)
      IF (st_kc(1).LE.1) RETURN
      IF (COMPDA(st_kc(1),JDP2).LE.DEPMIN) THEN
         DO IS = 1, MSC
            DO ID = 1, MDC
               AC2(ID,IS,st_kc(1)) = 0.
            END DO
         END DO
         COMPDA(st_kc(1),JHS) = 0.
         RETURN
      END IF
      SWP_FLAGS = swp_win(4, st_kc(1), SWPDIR)
      IF (IAND(SWP_FLAGS, SWP_FLAG_SKIP).NE.0) RETURN
      USE_SWEEP_FAST = .NOT.(ICOND.NE.4 .AND. ITER.EQ.1 .AND. NSTATC.EQ.0) .AND. &
         IAND(SWP_FLAGS, SWP_FLAG_FAST_OK).NE.0
!     The cached refraction path limits only the depth term. SPROSD limits
!     the whole coefficient, including current shear, so use it here.
      IF (ICUR.NE.0 .AND. INT(PNUMS(PNUMS_LCTON)).EQ.1) USE_SWEEP_FAST = .FALSE.
!     With frequency shifting off, the fast path does not compute CAS.
!     Current-induced whitecapping still needs it.
      IF (IWCCUR.EQ.1 .AND. ITFRE.EQ.0) USE_SWEEP_FAST = .FALSE.
      IF (USE_SWEEP_FAST .AND. IDIFFR.EQ.1 .AND. PDIFFR(3).NE.0.) THEN
         IF (DIFFR%param(st_kc(1)).LE.0.) USE_SWEEP_FAST = .FALSE.
      END IF
   END IF

   IF (USE_SWEEP_FAST) THEN
      IPTST = 0
      TESTFL = .FALSE.
      PROPSL = INT(swp_win(3, st_kc(1), SWPDIR))
      st_nm = MERGE(13, MERGE(7, 5, PROPSL.EQ.2), PROPSL.EQ.3)
      st_kc(2:st_nm) = swp_kc(1:st_nm-1, st_kc(1), SWPDIR)
      RDX(1) = swp_r(1, st_kc(1), SWPDIR)
      RDX(2) = swp_r(2, st_kc(1), SWPDIR)
      RDY(1) = swp_r(3, st_kc(1), SWPDIR)
      RDY(2) = swp_r(4, st_kc(1), SWPDIR)
      IF (KSPHER.GT.0) THEN
         DO IC = 1, st_nm
            st_co(IC) = swp_cos_lat(st_kc(IC))
         END DO
      END IF
      FULL_SPROXY = .FALSE.
      OLD_DEP_SAME = .NOT.DYNDEP .AND. IMUD.NE.1 .AND. prop_cache_valid
      SL_SAME_LEVELS = PROPSL.EQ.3 .AND. NSTATC.GT.0 .AND. OLD_DEP_SAME .AND. ICUR.EQ.0
      DIRECT_ADV = .TRUE.
      NEED_OLD_CGO = PROPSL.EQ.3 .AND. NSTATC.GT.0 .AND. .NOT.SL_SAME_LEVELS .AND. .NOT.OLD_DEP_SAME
      CACHE_DIRECT = .NOT.NEED_OLD_CGO .OR. prop_cache_old_valid

!     Inline copy of center-point dispersion parameters (equivalent to
!     SWAPAR(..., ONLY_CENTER=.TRUE.) without subroutine call overhead).
      IF (timing_enabled) CALL SWTSTA(110)
      !$OMP SIMD
      DO IS = 1, MSC
         KWAVE(IS,1) = prop_kwave(IS, st_kc(1))
         CGO(IS,1)   = prop_cgo(IS, st_kc(1))
      END DO
      IF (IMUD.GT.0 .AND. ALLOCATED(prop_dmw)) THEN
         !$OMP SIMD
         DO IS = 1, MSC
            DMW(IS,1) = prop_dmw(IS, st_kc(1))
         END DO
      END IF
      IF (timing_enabled) CALL SWTSTO(110)

!     Populate the directional window from the cached sectors. Every
!     downstream reader of ANYBIN needs this point's current bin mask.
      IDLO_C = INT(swp_win(1, st_kc(1), SWPDIR))
      IDHI_C = INT(swp_win(2, st_kc(1), SWPDIR))
      IDTOT = IDHI_C - IDLO_C + 1
      WINDOW%IDDLOW = IDLO_C
      WINDOW%IDDTOP = IDHI_C
      WINDOW%exact_sector = .TRUE.
      IF (ICUR.EQ.0) THEN
         ISTOT = MSC
         WINDOW%ISSTOP = MSC
         WINDOW%IDCMIN(1:MSC) = IDLO_C
         WINDOW%IDCMAX(1:MSC) = IDHI_C
         WINDOW%same_range = .TRUE.
         FULL_IS_PT = .TRUE.
         IF (IDTOT.GE.MDC) THEN
            WINDOW%nseg = 1
            WINDOW%seg_first(1) = 1
            WINDOW%seg_last(1) = MDC
         ELSE IF (IDLO_C.GE.1 .AND. IDHI_C.LE.MDC) THEN
            WINDOW%nseg = 1
            WINDOW%seg_first(1) = IDLO_C
            WINDOW%seg_last(1) = IDHI_C
         ELSE IF (IDLO_C.LT.1) THEN
            WINDOW%nseg = 2
            WINDOW%seg_first(1) = IDLO_C + MDC
            WINDOW%seg_last(1) = MDC
            WINDOW%seg_first(2) = 1
            WINDOW%seg_last(2) = IDHI_C
         ELSE
            WINDOW%nseg = 2
            WINDOW%seg_first(1) = IDLO_C
            WINDOW%seg_last(1) = MDC
            WINDOW%seg_first(2) = 1
            WINDOW%seg_last(2) = IDHI_C - MDC
         END IF
         IS_REFR_MAX_PT = INT(swp_is_refr_max(st_kc(1)))
         IF (IDIFFR.EQ.1 .AND. IAND(SWP_FLAGS, SWP_FLAG_ALL5_WET).NE.0) THEN
            IF (DIFFR%dpardx(st_kc(1)).NE.0. .OR. DIFFR%dpardy(st_kc(1)).NE.0.) THEN
               IS_REFR_MAX_PT = MSC
            END IF
         END IF

!        Under DYNDEP with zero current and implicit frequency shifting, CAS
!        does not depend on direction and STRSSI only reads CAS(seg_first(1), :, 1).
!        Fill that single 1D column here instead of calling 2D SPROSD.
         IF (NSTATC.GT.0 .AND. DYNDEP .AND. ITFRE.NE.0) THEN
            ID_CAS = WINDOW%seg_first(1)
            IF (IAND(SWP_FLAGS, SWP_FLAG_ALL5_WET).NE.0) THEN
               CAST2_C = REAL(DBLE(COMPDA(st_kc(1),JDP2) - COMPDA(st_kc(1),JDP1)) * (1.D0 / DT))
               IF (ALLOCATED(prop_sinh2kd)) THEN
                  !$OMP SIMD
                  DO IS = 1, MSC
                     CAS(ID_CAS,IS,1) = (KWAVE(IS,1) * (SPCSIG(IS) / prop_sinh2kd(IS, st_kc(1)))) * CAST2_C
                  END DO
               ELSE
                  DLOC_C = COMPDA(st_kc(1),JDP2)
                  DO IS = 1, MSC
                     KD_C = MIN(30., KWAVE(IS,1) * DLOC_C)
                     CAS(ID_CAS,IS,1) = (KWAVE(IS,1) * (SPCSIG(IS) / SINH(2. * KD_C))) * CAST2_C
                  END DO
               END IF
            ELSE
               CAS(ID_CAS,1:MSC,1) = 0.
            END IF
         END IF
      ELSE
         WINDOW%ISSTOP = INT(swp_isstop(st_kc(1), SWPDIR))
         ISTOT = WINDOW%ISSTOP
         WINDOW%IDCMIN(1:MSC) = INT(swp_idcmin(1:MSC, st_kc(1), SWPDIR))
         WINDOW%IDCMAX(1:MSC) = INT(swp_idcmax(1:MSC, st_kc(1), SWPDIR))
         WINDOW%same_range = IAND(SWP_FLAGS, SWP_FLAG_SAME_RANGE).NE.0
         FULL_IS_PT = IAND(SWP_FLAGS, SWP_FLAG_FULL_IS).NE.0
         IF (WINDOW%same_range) THEN
            CALL direction_segments(WINDOW%IDCMIN(1), WINDOW%IDCMAX(1), &
               WINDOW%nseg, WINDOW%seg_first, WINDOW%seg_last)
         ELSE
            WINDOW%nseg = 0
            WINDOW%seg_first = 1
            WINDOW%seg_last = 0
         END IF
         HAS_SHEAR_PT = IAND(SWP_FLAGS, SWP_FLAG_NO_SHEAR).EQ.0
         IS_REFR_MAX_PT = INT(swp_is_refr_max(st_kc(1)))
         IF (IDIFFR.EQ.1 .AND. IAND(SWP_FLAGS, SWP_FLAG_ALL5_WET).NE.0) THEN
            IF (DIFFR%dpardx(st_kc(1)).NE.0. .OR. DIFFR%dpardy(st_kc(1)).NE.0.) THEN
               IS_REFR_MAX_PT = MSC
            END IF
         END IF

!        Compute CAS directly from cached depth and current gradients instead
!        of running SPROSD. When local current shear is zero, CAS depends
!        only on frequency and is stored in the single 1D column CAS(1,:,1).
         IF (ITFRE.NE.0) THEN
            IF (IAND(SWP_FLAGS, SWP_FLAG_ALL5_WET).EQ.0) THEN
               CAS_IS_1D_PT = .TRUE.
               CAS(1, 1:MSC, 1) = 0.
            ELSE
               RDX1_H = 0.5 * RDX(1)
               RDX2_H = 0.5 * RDX(2)
               RDY1_H = 0.5 * RDY(1)
               RDY2_H = 0.5 * RDY(2)
               DXI_D_C  = MERGE(swp_cur_grad(1, st_kc(1)), -swp_cur_grad(1, st_kc(1)), KSX.LT.0)
               DETA_D_C = MERGE(swp_cur_grad(2, st_kc(1)), -swp_cur_grad(2, st_kc(1)), KSY.LT.0)
               DHDX_C = RDX1_H * DXI_D_C + RDX2_H * DETA_D_C
               DHDY_C = RDY1_H * DXI_D_C + RDY2_H * DETA_D_C
               IF (NSTATC.EQ.0 .OR. .NOT.DYNDEP) THEN
                  CAST2_C = 0.
               ELSE
                  CAST2_C = REAL(DBLE(COMPDA(st_kc(1),JDP2) - COMPDA(st_kc(1),JDP1)) * (1.D0 / DT))
               END IF
               CAS_FAC_C = CAST2_C + COMPDA(st_kc(1),JVX2)*DHDX_C + COMPDA(st_kc(1),JVY2)*DHDY_C
               IF (.NOT.HAS_SHEAR_PT) THEN
                  CAS_IS_1D_PT = .TRUE.
                  IF (ALLOCATED(prop_sinh2kd)) THEN
                     !$OMP SIMD
                     DO IS = 1, MSC
                        CAS(1,IS,1) = (KWAVE(IS,1) * (SPCSIG(IS) / prop_sinh2kd(IS, st_kc(1)))) * CAS_FAC_C
                     END DO
                  ELSE
                     DLOC_C = COMPDA(st_kc(1),JDP2)
                     DO IS = 1, MSC
                        KD_C = MIN(30., KWAVE(IS,1) * DLOC_C)
                        CAS(1,IS,1) = (KWAVE(IS,1) * (SPCSIG(IS) / SINH(2. * KD_C))) * CAS_FAC_C
                     END DO
                  END IF
               ELSE
                  CAS_IS_1D_PT = .FALSE.
                  DXI_UX_C  = MERGE(swp_cur_grad(3, st_kc(1)), -swp_cur_grad(3, st_kc(1)), KSX.LT.0)
                  DETA_UX_C = MERGE(swp_cur_grad(4, st_kc(1)), -swp_cur_grad(4, st_kc(1)), KSY.LT.0)
                  DXI_UY_C  = MERGE(swp_cur_grad(5, st_kc(1)), -swp_cur_grad(5, st_kc(1)), KSX.LT.0)
                  DETA_UY_C = MERGE(swp_cur_grad(6, st_kc(1)), -swp_cur_grad(6, st_kc(1)), KSY.LT.0)
                  DUXDX_C = RDX1_H * DXI_UX_C + RDX2_H * DETA_UX_C
                  DUXDY_C = RDY1_H * DXI_UX_C + RDY2_H * DETA_UX_C
                  DUYDX_C = RDX1_H * DXI_UY_C + RDX2_H * DETA_UY_C
                  DUYDY_C = RDY1_H * DXI_UY_C + RDY2_H * DETA_UY_C
                  DUX_DY_SUM_C = DUXDY_C + DUYDX_C
                  IF (WINDOW%same_range) THEN
                     NSEG_C = WINDOW%nseg
                     SEG_LO_C = WINDOW%seg_first
                     SEG_HI_C = WINDOW%seg_last
                  ELSE
                     CALL direction_segments(IDLO_C, IDHI_C, NSEG_C, SEG_LO_C, SEG_HI_C)
                  END IF
                  DO ISEG_C = 1, NSEG_C
                     !$OMP SIMD
                     DO ID = SEG_LO_C(ISEG_C), SEG_HI_C(ISEG_C)
                        DIR_CUR_S_C(ID) = SPCDIR(ID,4)*DUXDX_C + SPCDIR(ID,5)*DUX_DY_SUM_C + SPCDIR(ID,6)*DUYDY_C
                     END DO
                  END DO
                  IF (ALLOCATED(prop_sinh2kd)) THEN
                     DO IS = 1, MSC
                        CAS_BASE_C = (KWAVE(IS,1) * (SPCSIG(IS) / prop_sinh2kd(IS, st_kc(1)))) * CAS_FAC_C
                        CAST5_C = CGO(IS,1) * KWAVE(IS,1)
                        DO ISEG_C = 1, NSEG_C
                           !$OMP SIMD
                           DO ID = SEG_LO_C(ISEG_C), SEG_HI_C(ISEG_C)
                              CAS(ID,IS,1) = CAS_BASE_C - CAST5_C * DIR_CUR_S_C(ID)
                           END DO
                        END DO
                     END DO
                  ELSE
                     DLOC_C = COMPDA(st_kc(1),JDP2)
                     DO IS = 1, MSC
                        KD_C = MIN(30., KWAVE(IS,1) * DLOC_C)
                        CAS_BASE_C = (KWAVE(IS,1) * (SPCSIG(IS) / SINH(2. * KD_C))) * CAS_FAC_C
                        CAST5_C = CGO(IS,1) * KWAVE(IS,1)
                        DO ISEG_C = 1, NSEG_C
                           !$OMP SIMD
                           DO ID = SEG_LO_C(ISEG_C), SEG_HI_C(ISEG_C)
                              CAS(ID,IS,1) = CAS_BASE_C - CAST5_C * DIR_CUR_S_C(ID)
                           END DO
                        END DO
                     END DO
                  END IF
               END IF
            END IF
         END IF
      END IF

!     Current-induced whitecapping reads CAS in every direction. The
!     no-shear shortcut computed one column for frequency shifting.
      IF (IWCCUR.EQ.1 .AND. CAS_IS_1D_PT) THEN
         DO IS = 1, MSC
            CAS(:,IS,1) = CAS(1,IS,1)
         END DO
      END IF

!     Kernels without a route of their own for the sweep window read ANYBIN
!     on this fast path too: the limiter and the outside-bin step for a range
!     that differs per frequency. FILL_SWEEP_BIN_MASK keeps the mask that of
!     this point, and fills only the frequencies whose range changed since
!     the previous point. Skip the call when all frequencies share the range
!     already stored in the mask.
      IF (.NOT.(WINDOW%same_range .AND. WINDOW%isstop.EQ.MSC .AND. &
         WINDOW%mask_known .AND. WINDOW%mask_uniform .AND. &
         WINDOW%mask_idlo.EQ.WINDOW%IDCMIN(1) .AND. &
         WINDOW%mask_idhi.EQ.WINDOW%IDCMAX(1))) THEN
         CALL fill_sweep_bin_mask(WINDOW, LSWMAT(1,1,JABIN))
      END IF
   ELSE
!     *** Get grid point numbers for points in computational stencil ***
      st_ix(1) = IX
      st_iy(1) = IY
      st_kc(1)  = KGRPNT(IX,IY)
      IF (st_kc(1).GT.1) THEN
         st_ix(2) = IX+KSX
         st_iy(2) = IY
         st_ix(3) = IX
         st_iy(3) = IY+KSY
         st_ix(4) = IX
         st_iy(4) = IY-KSY
         st_ix(5) = IX-KSX
         st_iy(5) = IY
         PROPSL = PROPSC
         IF (PROPSC.EQ.1) THEN
            st_nm = 5
         ELSE
!         add more points for higher order schemes                        33.10
            st_nm = 7
            st_ix(6) = IX+2*KSX
            st_iy(6) = IY
            st_ix(7) = IX
            st_iy(7) = IY+2*KSY
         ENDIF
         IF (PROPSC.EQ.3) THEN
!         add more points for S&L scheme
            st_nm = 13
            st_ix(8)  = IX+3*KSX
            st_iy(8)  = IY
            st_ix(9)  = IX
            st_iy(9)  = IY+3*KSY
            st_ix(10) = IX+KSX
            st_iy(10) = IY+KSY
            st_ix(11) = IX+KSX
            st_iy(11) = IY-KSY
            st_ix(12) = IX-KSX
            st_iy(12) = IY-KSY
            st_ix(13) = IX-KSX
            st_iy(13) = IY+KSY
         ENDIF
         DO IC = 2, st_nm
!         if one of the points of a stencil is outside the computational  33.09
!         domain, fall back to first order scheme                         33.09
!
! Note that stencil of first order scheme has been increased to 5           40.59
! Also note that points 4 and 5 are used only for SPROSD.                   40.59
! In cases where user has chosen the first order scheme (PROPSC=1) , and    40.59
! points 4 and/or 5 fall outside the grid, we do not want to set PROPSL=0.  40.59
! However, we do want to set INSIDE=FALSE, so that KCGRD(IC) = 1, so that   40.59
! SPROSD will know that the point is not available. As the code is written  40.59
! now, no change is required. But also be aware that refraction will no     40.59
! longer be calculated at the last grid point (i.e. SPROSD is not coded to  40.59
! fall back to the first order scheme, it just set C_theta=0).              40.59

            INSIDE = .TRUE.
            IF (st_ix(IC).LT.1) THEN
               IF (KREPTX.GT.0) THEN
!             domain is repeating in x-direction                          33.09
                  st_ix(IC) = st_ix(IC) + MXC
               ELSE
                  IF (IC.LE.3) THEN
                     PROPSL = 0
                  ELSE
                     IF (PROPSC.GT.1) PROPSL = 1
                  ENDIF
                  INSIDE = .FALSE.
               ENDIF
            ENDIF
            IF (st_ix(IC).GT.MXC) THEN
               IF (KREPTX.GT.0) THEN
                  st_ix(IC) = st_ix(IC) - MXC
               ELSE
                  IF (IC.LE.3) THEN
                     PROPSL = 0
                  ELSE
                     IF (PROPSC.GT.1) PROPSL = 1
                  ENDIF
                  INSIDE = .FALSE.
               ENDIF
            ENDIF
            IF (st_iy(IC).LT.1 .OR. st_iy(IC).GT.MYC) THEN
               IF (.NOT.ONED) THEN
                  IF (IC.LE.3) THEN
                     PROPSL = 0
                  ELSE
                     IF (PROPSC.GT.1) PROPSL = 1
                  ENDIF
               ENDIF
               INSIDE = .FALSE.
            ENDIF
            IF (INSIDE) THEN
               st_kc(IC) = KGRPNT(st_ix(IC),st_iy(IC))
            ELSE
               st_kc(IC) = 1
            ENDIF
!         if point in stencil is dry, fall back to BSBT scheme.           33.10
            IF (PROPSC.GT.1) THEN
               IF (COMPDA(st_kc(IC),JDP2).LE.DEPMIN) PROPSL = 1
               IF (NSTATC.GT.0) THEN
!             if nonstationary, check also previous time level            40.13
                  IF (COMPDA(st_kc(IC),JDP1).LE.DEPMIN) PROPSL = 1
               ENDIF
            END IF
         ENDDO
         IF (PROPSL.EQ.0) THEN
            st_nm = 1
         ELSEIF (PROPSL.EQ.1) THEN
            st_nm = 5
         ENDIF
      ELSE
         PROPSL = 0
         st_nm = 1
      ENDIF

!     *** If there are obstacles crossing the points in the stencil ***
!     *** then fall back to first order scheme                      ***
!
      IF (timing_enabled) CALL SWTSTA(136)
      IF (NUMOBS.NE.0 .AND. PROPSL.NE.1) THEN
         IF (PROPSL.EQ.3) THEN
            NLINK  = 10
            IF (SWPDIR .EQ. 1 ) THEN
               LINK(1)  = CROSS(1,st_kc(1))
               LINK(2)  = CROSS(2,st_kc(1))
               LINK(3)  = CROSS(1,st_kc(2))
               LINK(4)  = CROSS(2,st_kc(2))
               LINK(5)  = CROSS(1,st_kc(3))
               LINK(6)  = CROSS(2,st_kc(3))
               LINK(7)  = CROSS(2,st_kc(4))
               LINK(8)  = CROSS(1,st_kc(5))
               LINK(9)  = CROSS(1,st_kc(6))
               LINK(10) = CROSS(2,st_kc(7))
            ELSE IF (SWPDIR .EQ. 2) THEN
               LINK(1)  = CROSS(1,st_kc(2))
               LINK(2)  = CROSS(2,st_kc(1))
               LINK(3)  = CROSS(1,st_kc(6))
               LINK(4)  = CROSS(2,st_kc(2))
               LINK(5)  = CROSS(1,st_kc(10))
               LINK(6)  = CROSS(2,st_kc(3))
               LINK(7)  = CROSS(2,st_kc(4))
               LINK(8)  = CROSS(1,st_kc(1))
               LINK(9)  = CROSS(1,st_kc(8))
               LINK(10) = CROSS(2,st_kc(7))
            ELSE IF (SWPDIR .EQ. 3) THEN
               LINK(1)  = CROSS(1,st_kc(2))
               LINK(2)  = CROSS(2,st_kc(3))
               LINK(3)  = CROSS(1,st_kc(6))
               LINK(4)  = CROSS(2,st_kc(10))
               LINK(5)  = CROSS(1,st_kc(10))
               LINK(6)  = CROSS(2,st_kc(7))
               LINK(7)  = CROSS(2,st_kc(1))
               LINK(8)  = CROSS(1,st_kc(1))
               LINK(9)  = CROSS(1,st_kc(8))
               LINK(10) = CROSS(2,st_kc(9))
            ELSE IF (SWPDIR .EQ. 4) THEN
               LINK(1)  = CROSS(1,st_kc(1))
               LINK(2)  = CROSS(2,st_kc(3))
               LINK(3)  = CROSS(1,st_kc(2))
               LINK(4)  = CROSS(2,st_kc(10))
               LINK(5)  = CROSS(1,st_kc(3))
               LINK(6)  = CROSS(2,st_kc(7))
               LINK(7)  = CROSS(2,st_kc(1))
               LINK(8)  = CROSS(1,st_kc(5))
               LINK(9)  = CROSS(1,st_kc(6))
               LINK(10) = CROSS(2,st_kc(9))
            ENDIF
         ELSE IF (PROPSL.EQ.2) THEN
            NLINK  = 4
            IF (SWPDIR .EQ. 1 ) THEN
               LINK(1)  = CROSS(1,st_kc(1))
               LINK(2)  = CROSS(2,st_kc(1))
               LINK(3)  = CROSS(1,st_kc(2))
               LINK(4)  = CROSS(2,st_kc(3))
            ELSE IF (SWPDIR .EQ. 2) THEN
               LINK(1)  = CROSS(1,st_kc(2))
               LINK(2)  = CROSS(2,st_kc(1))
               LINK(3)  = CROSS(1,st_kc(6))
               LINK(4)  = CROSS(2,st_kc(3))
            ELSE IF (SWPDIR .EQ. 3) THEN
               LINK(1)  = CROSS(1,st_kc(2))
               LINK(2)  = CROSS(2,st_kc(3))
               LINK(3)  = CROSS(1,st_kc(6))
               LINK(4)  = CROSS(2,st_kc(7))
            ELSE IF (SWPDIR .EQ. 4) THEN
               LINK(1)  = CROSS(1,st_kc(1))
               LINK(2)  = CROSS(2,st_kc(3))
               LINK(3)  = CROSS(1,st_kc(2))
               LINK(4)  = CROSS(2,st_kc(7))
            ENDIF
         ELSE IF (PROPSL.NE.0) THEN
            CALL internal_error('SWOMPU', 'propagation scheme PROPSL is not 0 to 3')
         ENDIF
         IF (PROPSL.GT.1) THEN
!           if there is an obstacle crossing, fall back to 1st order      33.10
            IF (ANY(LINK(1:NLINK).GT.0)) THEN
               PROPSL = 1
               st_nm = 5
            END IF
         ENDIF
      ENDIF
      IF (timing_enabled) CALL SWTSTO(136)

      IF (ITEST .GE. 180 ) THEN
         WRITE(PRINTF, &
               "(' Points in stencil in subr SWOMPU, sweep : ',I1, /,'POINT( IX, IY),  INDEX,    COORDX,       COORDY')") SWPDIR

         DO IC = 1, st_nm
            IF ( st_kc(IC).EQ.1 ) CYCLE ! if point is not valid, then cy
            WRITE(PRINTF,"(4X,I4,1X,I4,3X,I5,5X,F10.2,4X,F10.2)") st_ix(IC), st_iy(IC), st_kc(IC), &
               XCGRID(st_ix(IC),st_iy(IC)), YCGRID(st_ix(IC),st_iy(IC))
         ENDDO
      ENDIF

!     *** determine whether the point is a test point ***

      IPTST  = 0
      TESTFL = .FALSE.
      IF (NPTST.GT.0) THEN
         do II = 1, NPTST
            IF (IX.EQ.XYTST(2*II-1) .AND. IY.EQ.XYTST(2*II)) THEN
               IPTST = II
               TESTFL = .TRUE.
               IF (ITEST .GE. 10) &
                  WRITE(PRINTF, &
                        "(' Test point ', I2, ', (ix,iy)', 2I5, ', point index ',I5, ', iter ', I2, ', sweep ', I1)") &
                        IPTST, IX+MXF-2, IY+MYF-2, st_kc(1), ITER, &
                  SWPDIR
            END IF
         end do
      ENDIF

      IF (TESTFL .AND. ITEST .GE. 220) THEN
         INDEX = KGRPNT(IX,IY)
         WRITE(PRINTF,"(' Action densities for IX  IY IDNX: ', 2I4, I7)") IX+MXF-1,IY+MYF-1,INDEX
         DO IS = 1, MSC
            WRITE(PRINTF, "(' frequency ', I4)") IS
            WRITE(PRINTF, "(100E12.4)") (AC2(ID,IS,INDEX), ID=1, MDC)
         ENDDO
      ENDIF

      IF(TESTFL.AND.ITEST.GE.10) WRITE(PRINTF,"(//,' sweep direction and node IX, IY ',3I4)") SWPDIR,IX+MXF-1, &
         IY+MYF-1

!     --- in case of non-active point set action density in land points
!         equal to zero and go back to main program. Index 1 is already
!         zeroed once in SWCOMP before the sweeps so threads never race on it.
      IF (st_kc(1).LE.1) RETURN
      IF (COMPDA(st_kc(1),JDP2).LE.DEPMIN) THEN
         DO IS = 1, MSC
            DO ID = 1, MDC
               AC2(ID,IS,st_kc(1)) = 0.
            ENDDO
         ENDDO
         COMPDA(st_kc(1),JHS) = 0.
         RETURN
      END IF

      IF (st_kc(2) .LE. 1) RETURN
      IF (.NOT.ONED .AND. (st_kc(3).LE.1)) RETURN

!     The S&L scheme reads the propagation velocities of the old time
!     level as well (CAX1, CAY1). They are equal to those of the new level
!     when the depth is fixed (the stored wave numbers are in use, see
!     SWCOMP) and there is no current. Then they are computed once, in all
!     points of the stencil, and ACTION gets CAX and CAY for both levels.
!     A test point keeps the two computations, because each of them
!     writes test output.

      FULL_SPROXY = TESTFL .OR. (ICOND.NE.4 .AND. ITER.EQ.1 .AND. NSTATC.EQ.0)
      OLD_DEP_SAME = .NOT.DYNDEP .AND. IMUD.NE.1 .AND. prop_cache_valid
      SL_SAME_LEVELS = PROPSL.EQ.3 .AND. NSTATC.GT.0 .AND. OLD_DEP_SAME .AND. &
         ICUR.EQ.0 .AND. .NOT.TESTFL
      DIRECT_ADV = .NOT.FULL_SPROXY .AND. IDIFFR.EQ.0 .AND. &
         MDC.LE.256 .AND. .NOT.BUDGET_AT(st_kc(1)) .AND. &
         (PROPSL.EQ.3 .OR. PROPSL.EQ.2 .OR. PROPSL.EQ.1)
      NEED_OLD_CGO = PROPSL.EQ.3 .AND. NSTATC.GT.0 .AND. .NOT.SL_SAME_LEVELS .AND. &
         (.NOT.OLD_DEP_SAME .OR. TESTFL)
      CACHE_DIRECT = DIRECT_ADV .AND. prop_cache_valid .AND. &
         IQCM.EQ.0 .AND. IGEN.NE.4 .AND. &
         (.NOT.NEED_OLD_CGO .OR. prop_cache_old_valid)

      IF (NEED_OLD_CGO .AND. .NOT.CACHE_DIRECT) THEN
         IF (timing_enabled) CALL SWTSTA(110)
         CALL SWAPAR ( COMPDA(1,JDP1), COMPDA(1,JMUDL1), &
            KWAVE, CGO1, DMW, SPCSIG, st_kc, st_nm, TESTFL, USE_OLD=.TRUE., PROPSL=PROPSL )
         IF (timing_enabled) CALL SWTSTO(110)
      END IF

      IF (PROPSL.EQ.3 .AND. NSTATC.GT.0 .AND. .NOT.SL_SAME_LEVELS .AND. TESTFL) THEN
         IF (timing_enabled) CALL SWTSTA(111)
         CALL SPROXY (CAX1            , &
            CAY1           ,CGO1           ,SPCDIR(1,2)    , &
            SPCDIR(1,3)    ,COMPDA(1,JVX1) ,COMPDA(1,JVY1) , &
            SWPDIR         ,DIFFR &
            ,st_kc,st_nm,.TRUE. &
            , TESTFL)
         IF (timing_enabled) CALL SWTSTO(111)
      END IF

!     calculate propagation velocities for new time level                 40.13
!
!     *** Compute wavenumber KWAVE and group velocity CGO   ***
!     *** in the gridpoints of the stencil                  ***
!
      IF (timing_enabled) CALL SWTSTA(110)
      CALL SWAPAR ( COMPDA(1,JDP2), COMPDA(1,JMUDL2), &
         KWAVE, CGO, DMW, SPCSIG, st_kc, st_nm, TESTFL, PROPSL=PROPSL, SKIP_45=NEED_OLD_CGO, &
         ONLY_CENTER=CACHE_DIRECT )
      IF (timing_enabled) CALL SWTSTO(110)
!
!     *** compute the propagation velocities CAX and CAY        ***
!     *** for all directions for the gridpoints IC = 1 to ICMAX ***
!
      IF (timing_enabled) CALL SWTSTA(111)
      IF (FULL_SPROXY) THEN
         CALL SPROXY (CAX            , &
            CAY            ,CGO            ,SPCDIR(1,2)    , &
            SPCDIR(1,3)    ,COMPDA(1,JVX2) ,COMPDA(1,JVY2) , &
            SWPDIR         ,DIFFR &
            ,st_kc,st_nm,SL_SAME_LEVELS &
            , TESTFL)
      ELSE IF (ICUR.EQ.0) THEN
         CALL SPROXY (CAX            , &
            CAY            ,CGO            ,SPCDIR(1,2)    , &
            SPCDIR(1,3)    ,COMPDA(1,JVX2) ,COMPDA(1,JVY2) , &
            SWPDIR         ,DIFFR &
            ,st_kc,st_nm,SL_SAME_LEVELS &
            , TESTFL, IC_LAST=1, IS_LAST=1)
      ELSE
         CALL SPROXY (CAX            , &
            CAY            ,CGO            ,SPCDIR(1,2)    , &
            SPCDIR(1,3)    ,COMPDA(1,JVX2) ,COMPDA(1,JVY2) , &
            SWPDIR         ,DIFFR &
            ,st_kc,st_nm,SL_SAME_LEVELS &
            , TESTFL, IC_LAST=1)
      END IF
      IF (timing_enabled) CALL SWTSTO(111)
!
!     --- compute geometric quantities due to curvilinear grid            40.41
!
      IF (timing_enabled) CALL SWTSTA(112)
      IF (KSPHER.GT.0) THEN
         CALL SWGEOM ( RDX, RDY, XCGRID, YCGRID, SWPDIR, st_ix, st_iy, st_kc, st_nm, st_co, TESTFL, &
            COS_LAT=SPHER_COS )
      ELSE
         CALL SWGEOM ( RDX, RDY, XCGRID, YCGRID, SWPDIR, st_ix, st_iy, st_kc, st_nm, st_co, TESTFL )
      END IF
      IF (timing_enabled) CALL SWTSTO(112)
!
!     *** compute minimum and maximum counter (IDCMIN and ***
!     *** IDCMAX) and fill the array ANYBIN to determine  ***
!     *** if a bin lies within the sweep considered       ***
!
      IF (timing_enabled) CALL SWTSTA(112)
      CALL SWPSEL (SWPDIR                            ,WINDOW, &
         CAX              , &
         CAY             ,LSWMAT(1,1,JABIN), &
         IDTOT            ,ISTOT         , &
         COMPDA(1,JDP2)  ,COMPDA(1,JVX2)   ,COMPDA(1,JVY2), &
         SPCDIR          ,RDX              ,RDY           , &
         KGRPNT &
         ,st_kc(1),st_ix(1),st_iy(1) &
         , TESTFL)
      IF (timing_enabled) CALL SWTSTO(112)
!
!     *** the propagation velocities at the other points of the ***
!     *** stencil, for the bins of the sweep (see above)        ***
!
      IF (.NOT.FULL_SPROXY .AND. IDTOT.GT.0) THEN
         IF (timing_enabled) CALL SWTSTA(111)
         NEED_CAX_IS2 = INT(PNUMS(PNUMS_LCSON)).EQ.1 .OR. INT(PNUMS(PNUMS_LCTCON)).EQ.1 .OR. &
            ((DYNDEP .OR. ICUR.EQ.1) .AND. ITFRE.NE.0 .AND. INT(PNUMS(PNUMS_SCHEMEFR)).EQ.2)
         IF (DIRECT_ADV) THEN
!        SORDUP, STRSXY and SANDL compute Cartesian advection directly from
!        CGO, SPCDIR and UX/UY; CAX/CAY(:,:,1) for IS>=2 are only needed by
!        SPROSD Courant limiters or explicit frequency shifting (STRSSB).
            IF (ICUR.EQ.0 .AND. NEED_CAX_IS2 .AND. WINDOW%ISSTOP.GE.2) THEN
               CALL SPROXY (CAX            , &
                  CAY            ,CGO            ,SPCDIR(1,2)    , &
                  SPCDIR(1,3)    ,COMPDA(1,JVX2) ,COMPDA(1,JVY2) , &
                  SWPDIR         ,DIFFR &
                  ,st_kc,st_nm,SL_SAME_LEVELS &
                  , TESTFL, IC_FIRST=1, IC_LAST=1, IS_FIRST=2, IS_LAST=WINDOW%ISSTOP, &
                  ID_LO=WINDOW%IDDLOW-1, ID_HI=WINDOW%IDDTOP+1)
            END IF
         ELSE
            IF (ICUR.EQ.0 .AND. WINDOW%ISSTOP.GE.2) THEN
               CALL SPROXY (CAX            , &
                  CAY            ,CGO            ,SPCDIR(1,2)    , &
                  SPCDIR(1,3)    ,COMPDA(1,JVX2) ,COMPDA(1,JVY2) , &
                  SWPDIR         ,DIFFR &
                  ,st_kc,st_nm,SL_SAME_LEVELS &
                  , TESTFL, IC_FIRST=1, IC_LAST=1, IS_FIRST=2, IS_LAST=WINDOW%ISSTOP, &
                  ID_LO=WINDOW%IDDLOW-1, ID_HI=WINDOW%IDDTOP+1)
            END IF
            IF (st_nm.GE.2) THEN
               CALL SPROXY (CAX            , &
                  CAY            ,CGO            ,SPCDIR(1,2)    , &
                  SPCDIR(1,3)    ,COMPDA(1,JVX2) ,COMPDA(1,JVY2) , &
                  SWPDIR         ,DIFFR &
                  ,st_kc,st_nm,SL_SAME_LEVELS &
                  , TESTFL, IC_FIRST=2, WINDOW=WINDOW)
            END IF
            IF (PROPSL.EQ.3 .AND. NSTATC.GT.0 .AND. .NOT.SL_SAME_LEVELS) THEN
               IF (NEED_OLD_CGO) THEN
                  CALL SPROXY (CAX1, CAY1, CGO1, SPCDIR(1,2), SPCDIR(1,3), &
                     COMPDA(1,JVX1), COMPDA(1,JVY1), SWPDIR, DIFFR, &
                     st_kc, st_nm, .TRUE., TESTFL, IC_FIRST=2, IC_LAST=5, WINDOW=WINDOW)
               ELSE
                  CALL SPROXY (CAX1, CAY1, CGO, SPCDIR(1,2), SPCDIR(1,3), &
                     COMPDA(1,JVX1), COMPDA(1,JVY1), SWPDIR, DIFFR, &
                     st_kc, st_nm, .TRUE., TESTFL, IC_FIRST=2, IC_LAST=5, WINDOW=WINDOW)
               END IF
            END IF
         END IF
         IF (timing_enabled) CALL SWTSTO(111)
      END IF
!
!     *** compute the propagation velocities CAS and CAD   ***
!
      IF (timing_enabled) CALL SWTSTA(113)
      CALL SPROSD (SPCSIG         ,KWAVE          ,CAS            , &
         CAD            ,CGO            , &
         COMPDA(1,JDP2) ,COMPDA(1,JDP1) ,SPCDIR(1,2)    , &
         SPCDIR(1,3)    ,COMPDA(1,JVX2) ,COMPDA(1,JVY2) , &
         SPCDIR(1,4)    ,SPCDIR(1,6)    ,SPCDIR(1,5)    , &
         RDX            ,RDY            , &
         CAX            ,CAY            , &
         XCGRID         ,YCGRID         , &
         WINDOW,DIFFR &
         ,st_kc(1:5),st_ix(1),st_iy(1) &
         , TESTFL)
      IF (timing_enabled) CALL SWTSTO(113)
!
      IF (timing_enabled) CALL SWTSTA(114)
      IF (KSPHER.GT.0 .AND. IREFR.NE.0) THEN

!        *** compute the change of propagation velocity CAD   ***
!        *** due to the use of spherical coordinates          ***

         IF (IDIFFR.EQ.0) THEN
            CALL DSPHER (CAD                ,CAX            , &
               CAY                , &
               LSWMAT(1,1,JABIN)  ,YCGRID         , &
               SPCDIR(1,2)        ,SPCDIR(1,3)    , &
               st_ix(1),st_iy(1), &
               WINDOW=WINDOW, CGO=CGO, UX2=COMPDA(1,JVX2), UY2=COMPDA(1,JVY2), &
               st_kc1=st_kc(1), TAN_LAT_R=SPHER_TANR)
         ELSE
            CALL DSPHER (CAD                ,CAX            , &
               CAY                , &
               LSWMAT(1,1,JABIN)  ,YCGRID         , &
               SPCDIR(1,2)        ,SPCDIR(1,3)    , &
               st_ix(1),st_iy(1), TAN_LAT_R=SPHER_TANR)
         END IF
      ENDIF
      IF (timing_enabled) CALL SWTSTO(114)
   END IF

   IF ( IDTOT.GT.0 ) THEN

!       *** initialize friction velocity and Fpm frequency even ***
!       *** when there is no wind input                         ***

      UFRIC = 1.E-15
      POINT_INTEGRALS%fpm   = 1.E-15
      HAS_ACTION_SUM = .FALSE.
      NULLIFY(EARLY_AC2OLD)
      IF ( IWIND .GE. 1 ) THEN

!         *** compute the wind speed, mean wind direction, the    ***
!         *** PM frequency, wind friction velocity U*  and the    ***
!         *** minimum and maximum counters for active wind input  ***
!
         IF (timing_enabled) CALL SWTSTA(115)
!        With no current and a drag that does not depend on the spectrum
!        (not DRAG 3 or 6), WINDP1 depends only on the local wind vector
!        (WX, WY) and the wind physics (IWIND, IDRAG). Reuse the previous
!        point's result whenever those match — including spatially uniform
!        time-varying wind grids (VARWI=.TRUE. on a 1x1 grid). ANYWND is
!        thread-private and already holds the matching mask on a cache hit.
         IF (IDRAG.EQ.3 .AND. IWIND.GE.3 .AND. .NOT.TESTFL .AND. NPTST.EQ.0 .AND. MDC.LE.256) THEN
            SWELL_VEC_HIT = ITERATION_CACHE%wind_vec_valid .AND. &
               ITERATION_CACHE%iwind.EQ.IWIND .AND. &
               ITERATION_CACHE%idrag.EQ.IDRAG .AND. &
               COMPDA(st_kc(1),JWX2).EQ.ITERATION_CACHE%wx .AND. &
               COMPDA(st_kc(1),JWY2).EQ.ITERATION_CACHE%wy .AND. &
               (ICUR.EQ.0 .OR. (COMPDA(st_kc(1),JVX2).EQ.ITERATION_CACHE%ux .AND. &
               COMPDA(st_kc(1),JVY2).EQ.ITERATION_CACHE%uy))
            IF (SWELL_VEC_HIT) THEN
               POINT_INTEGRALS%wind10 = ITERATION_CACHE%wind10
               THETAW        = ITERATION_CACHE%thetaw
               WINDOW%IDWMIN = ITERATION_CACHE%idwmin
               WINDOW%IDWMAX = ITERATION_CACHE%idwmax
            END IF
            COMPUTE_ACTION_SUM = .NOT.(ICOND.NE.4 .AND. ITER.EQ.1 .AND. NSTATC.EQ.0)
            IF (COMPUTE_ACTION_SUM) THEN
               IF (ALLOCATED(WCAP_WORKSPACE%integral_terms)) THEN
                  IF (SIZE(WCAP_WORKSPACE%integral_terms,1).NE.MSC) DEALLOCATE(WCAP_WORKSPACE%integral_terms)
               END IF
               IF (.NOT.ALLOCATED(WCAP_WORKSPACE%integral_terms)) ALLOCATE(WCAP_WORKSPACE%integral_terms(MSC,13))
               CALL WINDP1_SWELL_FAST(POINT_INTEGRALS%wind10, THETAW, WINDOW, POINT_INTEGRALS%fpm, UFRIC, &
                  COMPDA(1,JWX2), COMPDA(1,JWY2), ANYWND, SPCDIR, COMPDA(1,JVX2), COMPDA(1,JVY2), &
                  SPCSIG, AC2, st_kc(1), SWELL_VEC_HIT, ITERATION_CACHE%sw_ns_valid, &
                  ITERATION_CACHE%sw_ufric_ns, ITERATION_CACHE%sw_log_utl1, ITERATION_CACHE%sw_log_utl2, &
                  .TRUE., WCAP_WORKSPACE%integral_terms(:,2))
               HAS_ACTION_SUM = .TRUE.
            ELSE
               CALL WINDP1_SWELL_FAST(POINT_INTEGRALS%wind10, THETAW, WINDOW, POINT_INTEGRALS%fpm, UFRIC, &
                  COMPDA(1,JWX2), COMPDA(1,JWY2), ANYWND, SPCDIR, COMPDA(1,JVX2), COMPDA(1,JVY2), &
                  SPCSIG, AC2, st_kc(1), SWELL_VEC_HIT, ITERATION_CACHE%sw_ns_valid, &
                  ITERATION_CACHE%sw_ufric_ns, ITERATION_CACHE%sw_log_utl1, ITERATION_CACHE%sw_log_utl2, &
                  .FALSE.)
            END IF
            IF (.NOT.SWELL_VEC_HIT) THEN
               ITERATION_CACHE%wx = COMPDA(st_kc(1),JWX2)
               ITERATION_CACHE%wy = COMPDA(st_kc(1),JWY2)
               IF (ICUR.NE.0) THEN
                  ITERATION_CACHE%ux = COMPDA(st_kc(1),JVX2)
                  ITERATION_CACHE%uy = COMPDA(st_kc(1),JVY2)
               END IF
               ITERATION_CACHE%wind10 = POINT_INTEGRALS%wind10
               ITERATION_CACHE%thetaw = THETAW
               ITERATION_CACHE%idwmin = WINDOW%IDWMIN
               ITERATION_CACHE%idwmax = WINDOW%IDWMAX
               ITERATION_CACHE%iwind  = IWIND
               ITERATION_CACHE%idrag  = IDRAG
               ITERATION_CACHE%wind_vec_valid = .TRUE.
            END IF
         ELSE IF (ITERATION_CACHE%wind_valid .AND. ITERATION_CACHE%iwind.EQ.IWIND .AND. &
            ITERATION_CACHE%idrag.EQ.IDRAG .AND. &
            COMPDA(st_kc(1),JWX2).EQ.ITERATION_CACHE%wx .AND. &
            COMPDA(st_kc(1),JWY2).EQ.ITERATION_CACHE%wy .AND. &
            (ICUR.EQ.0 .OR. (COMPDA(st_kc(1),JVX2).EQ.ITERATION_CACHE%ux .AND. &
            COMPDA(st_kc(1),JVY2).EQ.ITERATION_CACHE%uy))) THEN
            POINT_INTEGRALS%wind10 = ITERATION_CACHE%wind10
            THETAW = ITERATION_CACHE%thetaw
            POINT_INTEGRALS%fpm = ITERATION_CACHE%fpm
            UFRIC = ITERATION_CACHE%ufric
            WINDOW%IDWMIN = ITERATION_CACHE%idwmin
            WINDOW%IDWMAX = ITERATION_CACHE%idwmax
         ELSE
            CALL WINDP1 (POINT_INTEGRALS%wind10, THETAW, WINDOW, POINT_INTEGRALS%fpm, UFRIC, COMPDA(1, &
                  JWX2), COMPDA(1,JWY2), ANYWND, SPCDIR, COMPDA(1,JVX2), COMPDA(1,JVY2), SPCSIG, AC2, &
                  SWMATR(1,1,JGEN0), KWAVE, st_kc(1), st_nm, TESTFL, RDFSIN)
            IF (IDRAG.NE.3 .AND. IDRAG.NE.6 .AND. &
               .NOT.TESTFL .AND. NPTST.EQ.0) THEN
               ITERATION_CACHE%wx = COMPDA(st_kc(1),JWX2)
               ITERATION_CACHE%wy = COMPDA(st_kc(1),JWY2)
               IF (ICUR.NE.0) THEN
                  ITERATION_CACHE%ux = COMPDA(st_kc(1),JVX2)
                  ITERATION_CACHE%uy = COMPDA(st_kc(1),JVY2)
               END IF
               ITERATION_CACHE%wind10 = POINT_INTEGRALS%wind10
               ITERATION_CACHE%thetaw = THETAW
               ITERATION_CACHE%fpm = POINT_INTEGRALS%fpm
               ITERATION_CACHE%ufric = UFRIC
               ITERATION_CACHE%idwmin = WINDOW%IDWMIN
               ITERATION_CACHE%idwmax = WINDOW%IDWMAX
               ITERATION_CACHE%iwind = IWIND
               ITERATION_CACHE%idrag = IDRAG
               ITERATION_CACHE%wind_valid = .TRUE.
            END IF
         END IF
         IF (timing_enabled) CALL SWTSTO(115)
         IF (IWIND.NE.4) COMPDA(st_kc(1),JUSTAR) = UFRIC
      END IF

!       *** fill in the triad interpolation and scaling factors           42.01
!           for current grid point                                        42.01

!     LTA (ITRIAD 1 and 11) and SPB/FTIM (ITRIAD 2 and 3) read their
!     factors directly from TRIADS after the Ursell check; copying them
!     to QTL1/QTL2 at every visit took up to 30% of SPB/FTIM runs.
      IF (ITRIAD.EQ.5) THEN
         QTL1(:,1) = TRIADS%interpolation(:,1)
         QTL1(:,2) = TRIADS%interpolation(:,2)
         QTL2(:,1) = TRIADS%scaling(:,st_kc(1),1)
         QTL2(:,2) = TRIADS%scaling(:,st_kc(1),2)
      ENDIF

!       *** estimate action density in case of first iteration ***
!       *** in stationary mode (since it is zero in first      ***
!           stationary run)                                    ***

      prediction_flow: BLOCK
         LOGICAL :: postpone_prediction

         postpone_prediction = ICOND.NE.4 .AND. ITER.EQ.1 .AND. NSTATC.EQ.0
         LPREDT = postpone_prediction
         IF (ICOND.NE.4 .AND. ITER.EQ.1 .AND. NSTATC.EQ.0) THEN
            COMPDA(st_kc(1),JHS) = 0.
         END IF
         prediction_pass: DO
            IF (.NOT.postpone_prediction .AND. LPREDT) THEN
               CALL SPREDT (SWPDIR           ,AC2               ,CAX       , &
                  CAY              ,WINDOW   , &
                  LSWMAT(1,1,JABIN) , &
                  XCGRID           ,YCGRID            , &
                  RDX              ,RDY               ,OBREDF    ,st_kc(1) &
                  ,st_ix(1),st_iy(1),st_ix(2),st_iy(2) &
                  ,st_ix(3),st_iy(3),st_kc(2),st_kc(3), TESTFL)
               LPREDT=.FALSE.
            END IF

!       Calculate various integral parameters for use in the source terms
!
            IF (timing_enabled) CALL SWTSTA(116)
            IF (.NOT.postpone_prediction) THEN
!              On the cached Komen path, the source and transport terms
!              leave the spectrum alone until SOLPRE. Without relaxation
!              SOLPRE only needs to save it, so do that while summing it.
               IF (USE_SWEEP_FAST .AND. ACUPDA .AND. IGEN.EQ.3 .AND. IWIND.EQ.3 .AND. IWCAP.EQ.1 .AND. &
                  IQUAD.LE.2 .AND. IQCM.EQ.0 .AND. &
                  PNUMS(PNUMS_ALFA).LE.0. .AND. .NOT.HAS_ACTION_SUM) EARLY_AC2OLD => SWMATR(:,:,JAOLD)
               CALL SINTGRL  (SPCDIR, KWAVE, AC2, COMPDA(1,JDP2), POINT_INTEGRALS, RDX, RDY, AC2TOT, &
                     COMPDA(1,JQB), COMPDA(1,JPBOT), COMPDA(1,JBOTLV), COMPDA(1,JGAMMA), SWPDIR, &
                     URMSTOP, WINDOW, TRIADS, SPECTRAL_POWERS%value, WCAP_WORKSPACE, st_kc(1), &
                     st_kc(2), st_kc(3), st_ix(1), st_iy(1), TESTFL, HAS_ACTION_SUM=HAS_ACTION_SUM, OLD_SPECTRUM=EARLY_AC2OLD)
               HAS_ACTION_SUM = .FALSE.
               IF (timing_enabled) CALL SWTSTO(116)

               COMPDA(st_kc(1),JHS) = POINT_INTEGRALS%hs
            END IF
            postpone_prediction = .FALSE.

!       *** If there are obstacles crossing the points in the stencil ***
!       *** then the transmission and reflection coeff. are computed  ***
!       *** and also the contribution to the source term              ***

            IF (timing_enabled) CALL SWTSTA(136)
            IF (NUMOBS .NE. 0) THEN

!         *** OBREDF(:,:,2) are the transmission coeff for the two links ***
!         *** in the stencil (between the three point on the stencil)    ***
!         *** REFLSO(:,:) contains the contribution to the source term   ***

!         Reset OBREDF and REFLSO only after a visit that actually hit an
!         obstacle link; most grid points see no obstacle at all.

               IF (OBST_DIRTY) THEN
                  CALL FILL_BLOCK(OBREDF, SIZE(OBREDF), 1.)
                  CALL CLEAR_BUDGET(REFLSO, SIZE(REFLSO))
                  OBST_DIRTY = .FALSE.
               END IF

!              Points with SWP_FLAG_FAST_OK have no obstacle links on this
!              sweep, so skip CROSS lookups once OBST_DIRTY (if set by a
!              previous point on this thread) has been cleared above.
               IF (.NOT.USE_SWEEP_FAST) THEN
                  IF (SWPDIR .EQ. 1 ) THEN
                     LINK(1) = CROSS(1,st_kc(1))
                     LINK(2) = CROSS(2,st_kc(1))
                  ELSE IF (SWPDIR .EQ. 2) THEN
                     LINK(1) = CROSS(1,st_kc(2))
                     LINK(2) = CROSS(2,st_kc(1))
                  ELSE IF (SWPDIR .EQ. 3) THEN
                     LINK(1) = CROSS(1,st_kc(2))
                     LINK(2) = CROSS(2,st_kc(3))
                  ELSE IF (SWPDIR .EQ. 4) THEN
                     LINK(1) = CROSS(1,st_kc(1))
                     LINK(2) = CROSS(2,st_kc(3))
                  ENDIF

                  IF (LINK(1) .NE. 0 .OR. LINK(2) .NE. 0) THEN
                     OBST_DIRTY = .TRUE.
                     IF (.NOT.FULL_SPROXY .AND. ICUR.EQ.0) THEN
                        CALL SPROXY (CAX, CAY, CGO, SPCDIR(1,2), SPCDIR(1,3), COMPDA(1,JVX2), &
                           COMPDA(1,JVY2), SWPDIR, DIFFR, st_kc, st_nm, SL_SAME_LEVELS, TESTFL, &
                           IC_FIRST=1, IC_LAST=1)
                     END IF
                     IF (ITEST .GE. 120) WRITE(PRINTF, &
                           "(' SWOMPU:  SWPDIR POINT LINK1  LINK2 = ',4(1X,I5))")SWPDIR,st_kc(1),LINK(1),LINK(2)

                     CALL SWTRCF (COMPDA(1,JDP2),COMPDA(1,JWLV2), &
                        COMPDA(1,JHS), LINK, OBREDF, &
                        AC2, REFLSO, KGRPNT, XCGRID, &
                        YCGRID, CAX, CAY, RDX, RDY, LSWMAT(1,1,JABIN), &
                        SPCSIG, SPCDIR, CGO, KWAVE, &
                        COMPDA(1,JHSS2), COMPDA(1,JTSS2), COMPDA(1,JDSS2), &
                        st_kc, st_ix, st_iy, TESTFL)
                  ENDIF
               END IF

            ENDIF
            IF (timing_enabled) CALL SWTSTO(136)
            IF (.NOT.LPREDT) EXIT prediction_pass
         END DO prediction_pass
      END BLOCK prediction_flow

!       *** compute source terms and fill the matrix ***
!
      IF (timing_enabled) CALL SWTSTA(117)
      IF ( IGEN.NE.4 ) THEN
         CALL SOURCE (ITER, IX, IY, SWPDIR, KWAVE, SPCSIG, SPCDIR(1,2), SPCDIR(1,3), AC2, COMPDA(1, &
               JDP2), SWMATR(1,1,JMATD), SWMATR(1,1,JMATR), POINT_INTEGRALS, UFRIC, COMPDA(1,JVX2), &
               COMPDA(1,JVY2), WINDOW, TEST_OUTPUT, THETAW, GROWW, ALIMW, DIA_WORKSPACE, &
               ITERATION_CACHE%memnl4, CGO, SPCDIR, ANYWND, DMW, FBD, ITERATION_CACHE%membrg, CAS, &
               QTL1, QTL2, ITERATION_CACHE%memsina, ITERATION_CACHE%memsinb, SOURCE_BUDGET, XIS, &
               COMPDA(1,JFRC2), IT, COMPDA(1,JNPLA2), COMPDA(1,JTURB2), COMPDA(1,JMUDL2), COMPDA(1, &
               JAICE2), COMPDA(1,JHICE2), LSWMAT(1,1,JABIN), REFLSO, URMSTOP, TRIADS, SNL4, &
               SPECTRAL_POWERS, WCAP_WORKSPACE, st_kc(1), st_kc, st_nm, TESTFL, IPTST, RDFSIN, &
               HAS_REFL=OBST_DIRTY)
      ENDIF
      IF ( IQCM.GT.0 .OR. IGEN.EQ.4 ) THEN
         CALL QCSOURCE (SWMATR(1,1,JMATR), SWMATR(1,1,JMATD), ITER, AC2, COMPDA(1,JDP2), COMPDA(1, &
               JVX2), COMPDA(1,JVY2), SWPDIR, IX, IY, RDX, RDY, KWAVE, CGO, FFT_WORKSPACE, &
               ITERATION_CACHE%memqcm, ITERATION_CACHE%memqcb, SWTSDA(1,1,1,JPQCS), SWTSDA(1,1,1, &
               JPWBRK), SOURCE_BUDGET, SPCSIG, SPCDIR, WINDOW, SPCDIR(1,2), SPCDIR(1,3), &
               POINT_INTEGRALS%etot, POINT_INTEGRALS%hm, POINT_INTEGRALS%qbloc, &
               POINT_INTEGRALS%smebrk, POINT_INTEGRALS%kteta, POINT_INTEGRALS%kmespc, &
               WCAP_WORKSPACE%mean_frequency_wam, st_kc(1), st_kc, TESTFL, IPTST, PROPSL)
      ENDIF
      IF (timing_enabled) CALL SWTSTO(117)
!
!       *** compute transport of action and fill the matrix ***
!
      IF (timing_enabled) CALL SWTSTA(118)
      ZERO_REFR_TAIL_PT = BALANCE_RESIDUAL%enabled .OR. &
         ((DYNDEP .OR. ICUR.EQ.1) .AND. PNUMS(PNUMS_SCHEMEFR).NE.0.)
      IF (SL_SAME_LEVELS) THEN
!          the velocities of the old time level are those of the new one
         CALL ACTION (WINDOW, SPCSIG, AC2, CAX, CAY, CAS, CAD, SYSTEM_MATRIX, LSWMAT(1,1,JABLK), &
               LSWMAT(1,1,JABIN), SWMATR(1,1,JLEK1), AC1, DYNDEP, RDX, RDY, SWPDIR, IX, IY, KSX, KSY, &
               XCGRID, YCGRID, ITER, KGRPNT, OBREDF, CAX, CAY, SPCDIR, CGO, CGO, &
               COMPDA(1,JVX1), COMPDA(1,JVY1), COMPDA(1,JVX2), COMPDA(1,JVY2), SWMATR(1,1,JTRA0), &
               SWMATR(1,1,JTRA1), st_kc(1), st_kc, st_co, st_nm, TESTFL, PROPSL, HAS_OBS=OBST_DIRTY, &
               USE_CACHE=CACHE_DIRECT, USE_OLD_CACHE=.FALSE., &
               USE_REFR_CACHE=(USE_SWEEP_FAST .AND. swp_refr_valid), IS_REFR_MAX=IS_REFR_MAX_PT, &
               ZERO_REFR_TAIL=ZERO_REFR_TAIL_PT, CAS_1D=CAS_IS_1D_PT, HAS_SHEAR=HAS_SHEAR_PT, &
               FULL_IS=FULL_IS_PT, DIFFR=DIFFR, DIFFR_ALL5=(IAND(SWP_FLAGS, SWP_FLAG_ALL5_WET).NE.0))
      ELSE IF (NEED_OLD_CGO) THEN
         CALL ACTION (WINDOW, SPCSIG, AC2, CAX, CAY, CAS, CAD, SYSTEM_MATRIX, LSWMAT(1,1,JABLK), &
               LSWMAT(1,1,JABIN), SWMATR(1,1,JLEK1), AC1, DYNDEP, RDX, RDY, SWPDIR, IX, IY, KSX, KSY, &
               XCGRID, YCGRID, ITER, KGRPNT, OBREDF, CAX1, CAY1, SPCDIR, CGO, CGO1, &
               COMPDA(1,JVX1), COMPDA(1,JVY1), COMPDA(1,JVX2), COMPDA(1,JVY2), SWMATR(1,1,JTRA0), &
               SWMATR(1,1,JTRA1), st_kc(1), st_kc, st_co, st_nm, TESTFL, PROPSL, HAS_OBS=OBST_DIRTY, &
               USE_CACHE=CACHE_DIRECT, USE_OLD_CACHE=CACHE_DIRECT, &
               USE_REFR_CACHE=(USE_SWEEP_FAST .AND. swp_refr_valid), IS_REFR_MAX=IS_REFR_MAX_PT, &
               ZERO_REFR_TAIL=ZERO_REFR_TAIL_PT, CAS_1D=CAS_IS_1D_PT, HAS_SHEAR=HAS_SHEAR_PT, &
               FULL_IS=FULL_IS_PT, DIFFR=DIFFR, DIFFR_ALL5=(IAND(SWP_FLAGS, SWP_FLAG_ALL5_WET).NE.0))
      ELSE
         CALL ACTION (WINDOW, SPCSIG, AC2, CAX, CAY, CAS, CAD, SYSTEM_MATRIX, LSWMAT(1,1,JABLK), &
               LSWMAT(1,1,JABIN), SWMATR(1,1,JLEK1), AC1, DYNDEP, RDX, RDY, SWPDIR, IX, IY, KSX, KSY, &
               XCGRID, YCGRID, ITER, KGRPNT, OBREDF, CAX1, CAY1, SPCDIR, CGO, CGO, &
               COMPDA(1,JVX1), COMPDA(1,JVY1), COMPDA(1,JVX2), COMPDA(1,JVY2), SWMATR(1,1,JTRA0), &
               SWMATR(1,1,JTRA1), st_kc(1), st_kc, st_co, st_nm, TESTFL, PROPSL, HAS_OBS=OBST_DIRTY, &
               USE_CACHE=CACHE_DIRECT, USE_OLD_CACHE=.FALSE., &
               USE_REFR_CACHE=(USE_SWEEP_FAST .AND. swp_refr_valid), IS_REFR_MAX=IS_REFR_MAX_PT, &
               ZERO_REFR_TAIL=ZERO_REFR_TAIL_PT, CAS_1D=CAS_IS_1D_PT, HAS_SHEAR=HAS_SHEAR_PT, &
               FULL_IS=FULL_IS_PT, DIFFR=DIFFR, DIFFR_ALL5=(IAND(SWP_FLAGS, SWP_FLAG_ALL5_WET).NE.0))
      ENDIF
      IF (timing_enabled) CALL SWTSTO(118)
!
!       matrix is computed now; updating action densities starts
!       provided ACUPDA is true

      IF (.NOT.ACUPDA) THEN
         IF (TESTFL .AND. ITEST.GE.30) WRITE (PRINTF, *) ' No update'
      ENDIF

      IF (ACUPDA) THEN

!       defect of the balance at the current spectrum, before relaxation
!       and limiting can make it look smaller
!
         IF (BALANCE_RESIDUAL%enabled) CALL accumulate_balance_defect(BALANCE_RESIDUAL, st_kc(1), &
               WINDOW, AC2(1,1,st_kc(1)), SPCSIG, SWMATR(1,1,JMATL), SWMATR(1,1,JMATD), SWMATR(1,1, &
               JMATU), SWMATR(1,1,JMATR), SWMATR(1,1,JMAT5), SWMATR(1,1,JMAT6), LSWMAT(1,1,JABLK))

!       preparatory steps before solution of linear system
!
         IF (timing_enabled) CALL SWTSTA(119)
         CALL SOLPRE(AC2, SWMATR(1,1,JAOLD), SYSTEM_MATRIX, WINDOW, LSWMAT(1,1,JABIN), IDTOT, ISTOT, &
               SPCSIG, st_kc(1), TESTFL, &
               SECTOR_ONLY=(WINDOW%exact_sector .AND. FULCIR), &
               SIP_NEXT=(.NOT.(IREFR.EQ.0 .AND. ITFRE.EQ.0) .AND. (DYNDEP .OR. ICUR.EQ.1) .AND. &
               INT(PNUMS(PNUMS_SCHEMEFR)).EQ.1), AC2OLD_READY=ASSOCIATED(EARLY_AC2OLD))
         IF (timing_enabled) CALL SWTSTO(119)

         NEG_MASK = -1_INT64
         IF ( IREFR.EQ.0 .AND. ITFRE.EQ.0 ) THEN

!          *** No refraction and no frequency shift   ***
!          *** no need to solve a system, just update ***
!
            IF (timing_enabled) CALL SWTSTA(120)
            DO IS = 1, MSC
               DO IDDUM = WINDOW%IDCMIN(IS), WINDOW%IDCMAX(IS)
                  ID = IDDUM
                  IF (ID.LT.1) ID = ID + MDC
                  IF (ID.GT.MDC) ID = ID - MDC
                  SP = SWMATR(ID,IS,JMATD)
                  IF ( ABS(SP) .LE. 1.E-20 ) THEN
                     TEMP = SIGN (1.E-20,SP)
                  ELSE
                     TEMP = SP
                  ENDIF
                  AC2(ID,IS,st_kc(1)) = SWMATR(ID,IS,JMATR) / TEMP
               ENDDO
            ENDDO

!          IMATRA and IMATDA are cleared at the start of the next point by
!          SOURCE or QCSOURCE.
            IF (timing_enabled) CALL SWTSTO(120)

         ELSEIF ( (DYNDEP .OR. ICUR .EQ. 1) .AND. &
            PNUMS(PNUMS_SCHEMEFR).NE.0.                 ) THEN

!         *** Implicit or explicit scheme in frequency space and ***
!         *** implicit scheme in directional space               ***

            IF ( INT(PNUMS(PNUMS_SCHEMEFR)) .EQ. 1 ) THEN

!           *** Implicit scheme in frequency space. Solve penta- ***
!           *** diagonal system with the SIP solver              ***
!
               IF (timing_enabled) CALL SWTSTA(120)
               CALL SWSIP (AC2, SYSTEM_MATRIX, SWMATR(1,1,JAOLD), PNUMS(PNUMS_EPS2), &
                     NINT(PNUMS(PNUMS_SIPMAX)), NINT(PNUMS(PNUMS_SIPPRN)), INOCNV, WINDOW, st_kc(1), st_ix(1), st_iy(1), &
                     TESTFL, NEG_MASK=NEG_MASK)
               IF (timing_enabled) CALL SWTSTO(120)

            ELSE IF (INT(PNUMS(PNUMS_SCHEMEFR)).EQ.2 .OR. INT(PNUMS(PNUMS_SCHEMEFR)).EQ.3) THEN

!           *** Explicit scheme in frequency space. Energy near the ***
!           *** blocking point is removed from the spectrum based   ***
!           *** on CFL criterion                                    ***
!
               IF (timing_enabled) CALL SWTSTA(120)
               CALL SOLMT1  (WINDOW, AC2, SYSTEM_MATRIX, LSWMAT(1,1,JABLK), st_kc(1), TESTFL)
               IF (timing_enabled) CALL SWTSTO(120)

            END IF

         ELSE

!         *** No current. Only implicit scheme in directional space  ***
!         *** Solve the tri-diagonal matrix with Thomas algorithm    ***
!
            IF (timing_enabled) CALL SWTSTA(120)
            CALL SOLMAT (WINDOW, AC2, SYSTEM_MATRIX, st_kc(1), TESTFL, IS_REFR_MAX=IS_REFR_MAX_PT, &
               NEG_MASK=NEG_MASK)
            IF (timing_enabled) CALL SWTSTO(120)

         END IF

!       *** test output ***

         IF ( TESTFL .AND. ITEST .GE. 90 ) THEN
            WRITE (PRTEST, *) ' solution vector'
            WRITE (PRTEST, *) ' IS ID1 ID2     action densities'
            DO IS = 1, MSC
               ID_MIN = WINDOW%IDCMIN(IS)
               ID_MAX = WINDOW%IDCMAX(IS)
               WRITE(PRINTF,"(3I4,600(1X,E12.4))") IS, ID_MIN, ID_MAX, &
                  (AC2(MOD(IDDUM-1+MDC,MDC)+1, IS, st_kc(1)), &
                  IDDUM = ID_MIN, ID_MAX)
            ENDDO
         END IF

!       *** if negative action density occur rescale with a factor ***
!       *** only the sector computed is rescaled !!                ***
!
         IF (timing_enabled) CALL SWTSTA(121)
!       SOLMAT and SWSIP report in NEG_MASK which frequencies received a
!       negative action density (0 means none, -1 means scan all); RESCALE
!       then visits only those frequencies.
         IF (BRESCL .AND. NEG_MASK.NE.0_INT64) CALL RESCALE(AC2, WINDOW, NRSCAL, st_kc(1), TESTFL, NEG_MASK=NEG_MASK)
         IF (timing_enabled) CALL SWTSTO(121)
!
!       calculate propagation, generation, dissipation, redistribution
!       leak and radiation stress in present grid point
!
         IF (timing_enabled) CALL SWTSTA(124)
         IF ( BUDGET_AT(st_kc(1)) ) &
            CALL ADDDIS (COMPDA(1,JDISS)    ,COMPDA(1,JLEAK)    , &
            AC2                ,LSWMAT(1,1,JABIN)  , &
            SWMATR(1,1,JDIS0)  ,SWMATR(1,1,JDIS1)  , &
            SWMATR(1,1,JGEN0)  ,SWMATR(1,1,JGEN1)  , &
            SWMATR(1,1,JRED0)  ,SWMATR(1,1,JRED1)  , &
            SWMATR(1,1,JTRA0)  ,SWMATR(1,1,JTRA1)  , &
            SWMATR(1,1,JMATL)  ,SWMATR(1,1,JMATU)  , &
            SWMATR(1,1,JMAT5)  ,SWMATR(1,1,JMAT6)  , &
            COMPDA(1,JDSXB)    , &
            COMPDA(1,JDSXS)    , &
            COMPDA(1,JDSXW)    , &
            COMPDA(1,JDSXV)    ,COMPDA(1,JDSXT)    , &
            COMPDA(1,JDSXM)    , &
            COMPDA(1,JDSXI)    , &
            COMPDA(1,JDSXL)    , &
            COMPDA(1,JGSXW)    ,COMPDA(1,JGENR)    , &
            COMPDA(1,JRSXQ)    ,COMPDA(1,JRSXT)    , &
            COMPDA(1,JRSXB)    ,COMPDA(1,JRSXC)    , &
            COMPDA(1,JREDS)    , &
            COMPDA(1,JTSXG)    ,COMPDA(1,JTSXT)    , &
            COMPDA(1,JTSXS)    ,COMPDA(1,JTRAN)    , &
            SWMATR(1,1,JLEK1)  ,COMPDA(1,JRADS)    , &
            SPCSIG &
            , st_kc(1), WINDOW)
         IF (timing_enabled) CALL SWTSTO(124)
!
!       limit the change of the spectrum
!
         IF (timing_enabled) CALL SWTSTA(122)
         IF (PNUMS(PNUMS_LIMGRW).LT.100.) THEN
            IF (IWIND.NE.4 .OR. NSTATC.NE.1) THEN
!             default limiter
               CALL PHILIM (AC2, SWMATR(1,1,JAOLD), &
                  CGO, KWAVE, &
                  SPCSIG, LSWMAT(1,1,JABIN), &
                  ISLMIN, NFLIM, &
                  POINT_INTEGRALS%qbloc, st_kc(1), WINDOW)
            ELSE
!             Hersbach and Janssen (1999) limiter                         40.61
               CALL HJLIM (AC2, SWMATR(1,1,JAOLD), &
                  CGO, KWAVE, &
                  SPCSIG, LSWMAT(1,1,JABIN), &
                  ISLMIN, NFLIM, &
                  POINT_INTEGRALS%qbloc, COMPDA(1,JUSTAR), st_kc(1), WINDOW)
            END IF
         END IF
         IF (timing_enabled) CALL SWTSTO(122)
!
!       *** reduce the computed energy density if the value is  ***
!       *** larger then the limit value as computed in SWIND    ***
!       *** in case of first or second generation mode          ***
!
         IF (timing_enabled) CALL SWTSTA(123)
         IF ( IWIND .EQ. 1 .OR. IWIND .EQ. 2 ) &
            CALL WINDP3 (WINDOW, ALIMW, AC2, GROWW, st_kc(1), TESTFL)
         IF (timing_enabled) CALL SWTSTO(123)
!
!       *** test output ***

         IF ( TESTFL .AND. ITEST .GE. 70 ) THEN
            WRITE (PRINTF, *) ' action densities after adaptations'
            WRITE (PRTEST, *) ' IS ID1 ID2     action densities'
            DO IS = 1, MSC
               ID_MIN = WINDOW%IDCMIN(IS)
               ID_MAX = WINDOW%IDCMAX(IS)
               WRITE(PRINTF,"(3I4,600(1X,E12.4))") IS, ID_MIN, ID_MAX, &
                  (AC2(MOD(IDDUM-1+MDC,MDC)+1, IS, st_kc(1)), &
                  IDDUM = ID_MIN, ID_MAX)
            ENDDO
         END IF

      END IF

   END IF

!     End of the subroutine SWOMPU
   RETURN
end subroutine SWOMPU

!     Says whether grid point (IX,IY) is without waves and without wind, and
!     its update in this sweep reads only spectra without waves, so that
!     SWOMPU would leave it without waves. A spectrum is without waves when
!     no bin exceeds EPS. The update reads the new action density of the
!     point and of the upwind points of the widest stencil (three in each
!     direction, as in S&L) and the old action density of the point and its
!     four neighbours; all of these are final when the point is reached.
!     The old action density is AC1, or with one iteration per time step
!     and no S&L (HAVE_AC1 false) AC2 itself before the update; the two
!     downstream neighbours are only updated after this point.
!     HOT1 and HOT2 say which points have a bin above EPS in AC1 and AC2;
!     points in the halo of another process are looked at directly, as an
!     exchange can change them. Every source term vanishes with the
!     spectrum, except the input by wind, so a point with wind is never
!     calm.
LOGICAL FUNCTION CALM_STENCIL(IX, IY, KSX, KSY, HAVE_AC1, AC2, COMPDA, KGRPNT, HOT1, HOT2, &
   EPS, IXI1, IXI2, IYI1, IYI2)
   USE swan_computational_grid, ONLY: MXC, MYC, MCGRD
   USE swan_spectral_grid, ONLY: MDC, MSC
   USE swan_compda_layout, ONLY: MCMVAR, JWX2, JWY2
   USE swan_physics_selection, ONLY: IWIND, U10
   USE swan_input_grids, ONLY: VARWI
   USE swan_spherical_geometry, ONLY: KREPTX
   INTEGER, INTENT(IN) :: IX, IY, KSX, KSY, IXI1, IXI2, IYI1, IYI2
   REAL, INTENT(IN) :: AC2(MDC,MSC,MCGRD), COMPDA(MCGRD,MCMVAR), EPS
   INTEGER, INTENT(IN) :: KGRPNT(MXC,MYC)
   LOGICAL, INTENT(IN) :: HAVE_AC1, HOT1(MCGRD), HOT2(MCGRD)
   INTEGER :: K, JX, JY, IP, IDIR

   CALM_STENCIL = .FALSE.
   IF (IWIND.GT.0) THEN
      IF (VARWI) THEN
         IP = KGRPNT(IX,IY)
         IF (COMPDA(IP,JWX2).NE.0. .OR. COMPDA(IP,JWY2).NE.0.) RETURN
      ELSE
         IF (U10.NE.0.) RETURN
      END IF
   END IF
   DO IDIR = 1, 2
      DO K = -1, 3
         IF (IDIR.EQ.2 .AND. K.EQ.0) CYCLE
         IF (IDIR.EQ.1) THEN
            JX = IX + K*KSX
            JY = IY
            IF (KREPTX.GT.0) JX = 1 + MODULO(JX-1, MXC)
         ELSE
            JX = IX
            JY = IY + K*KSY
         END IF
         IF (JX.LT.1 .OR. JX.GT.MXC .OR. JY.LT.1 .OR. JY.GT.MYC) CYCLE
         IP = KGRPNT(JX,JY)
         IF (IP.LE.1) CYCLE
         IF (HAVE_AC1) THEN
            IF (HOT1(IP)) RETURN
            IF (K.LT.0) CYCLE
         END IF
         IF (JX.LT.IXI1 .OR. JX.GT.IXI2 .OR. JY.LT.IYI1 .OR. JY.GT.IYI2) THEN
            IF (ANY(ABS(AC2(:,:,IP)).GT.EPS)) RETURN
         ELSE
            IF (HOT2(IP)) RETURN
         END IF
      END DO
   END DO
   CALM_STENCIL = .TRUE.
END FUNCTION CALM_STENCIL

!****************************************************************

SUBROUTINE SWPRSET (SPCSIG,SPCDIR,TCOLL)

!****************************************************************

   USE swan_service_interfaces, ONLY: STRACE
   USE swan_diagnostics_level
   USE swan_io_units
   USE swan_computational_grid_kind
   USE swan_run_mode
   USE swan_physics_selection
   USE swan_numerics
   USE swan_physical_settings
   USE swan_computational_grid
   USE swan_spectral_grid
   USE swan_math_constants
   USE swan_propagation_scheme
   USE SwanIEM, only: ntf, dfiem, sflog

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
!     40.80: Marcel Zijlema
!
!  1. Updates
!
!     40.80, Oct. 07: New subroutine
!
!  2. Purpose
!
!     Print all the settings used in SWAN run
!
!  4. Argument variables
!
!     SPCDIR: (*,1); spectral directions (radians)
!             (*,2); cosine of spectral directions
!             (*,3); sine of spectral directions
!             (*,4); cosine^2 of spectral directions
!             (*,5); cosine*sine of spectral directions
!             (*,6); sine^2 of spectral directions
!     SPCSIG: Relative frequencies in computational domain in sigma-space
!     TCOLL : true if the triad interactions use the collinear
!             approximation, false if noncollinear effects are included

   LOGICAL, INTENT(IN) :: TCOLL
   REAL SPCSIG(MSC), SPCDIR(MDC,6)

!  6. Local variables
!
!     ICMX  :     stencil size
!     IENT  :     number of entries in this subroutine
!     IS    :     loop counter

   INTEGER, SAVE :: IENT = 0
   INTEGER ICMX, IS
   INTEGER II ! dummy variable

   REAL QMAX

!  9. Subroutines calling
!
!     SWCOMP
!
! 13. Source text

   IF (LTRACE) CALL STRACE (IENT,'SWPRSET')

   WRITE(PRINTF,"(/, '----------------------------------------------------------------' ,/,&
         & '                  COMPUTATIONAL PART OF ', A ,/,&
         & '----------------------------------------------------------------' ,/)") 'SWAN'

   IF ( ONED ) THEN
      WRITE(PRINTF,*) 'One-dimensional mode of SWAN is activated'
   ENDIF

   IF (OPTG.NE.5) THEN
      WRITE(PRINTF,"(' Gridresolution       : MXC    ',I12 ,' MYC   ',I12)") MXC,MYC
      WRITE(PRINTF,"('                      : MCGRD  ',I12)") MCGRD
      WRITE(PRINTF,"('                      : MSC    ',I12 ,' MDC   ',I12)") MSC,MDC
   ELSE
      WRITE(PRINTF,"(' Gridresolution       : MSC    ',I12 ,' MDC   ',I12)") MSC,MDC
   ENDIF
   WRITE(PRINTF,"('                      : MTC    ',I12)") MTC
   WRITE(PRINTF,"('                      : NSTATC ',I12 ,' ITERMX',I12)") NSTATC, ITERMX
   WRITE(PRINTF,"(' Propagation flags    : ITFRE  ',I12 ,' IREFR ',I12)") ITFRE,IREFR
   WRITE(PRINTF,"(' Source term flags    : IBOT   ',I12 ,' ISURF ',I12)") IBOT,ISURF
   WRITE(PRINTF,"('                      : IWCAP  ',I12 ,' IWIND ',I12)") IWCAP,IWIND
   WRITE(PRINTF,"('                      : ITRIAD ',I12 ,' IQUAD ',I12)") ITRIAD,IQUAD
   WRITE(PRINTF,"('                      : IBRAG  ',I12 ,' IQCM  ',I12)") IBRAG,IQCM
   WRITE(PRINTF,"('                      : IVEG   ',I12 ,' ITURBV',I12)") IVEG, ITURBV
   WRITE(PRINTF,"('                      : IMUD   ',I12 ,' IICE  ',I12)") IMUD, IICE
   IF (OPTG.NE.5) WRITE(PRINTF,"(' Spatial step         : DX     ',E12.4,' DY    ',E12.4)") DX,DY
   IF ( LSRFB .AND. ntf.GT.0 .AND. .NOT.sflog ) THEN
      WRITE(PRINTF,"(' Spectral bin         : df     ',E12.4,' DDIR  ',E12.4)") dfiem, DDIR/DEGRAD
   ELSE
      WRITE(PRINTF,"(' Spectral bin         : df/f   ',E12.4,' DDIR  ',E12.4)") EXP(ALOG(SHIG/SLOW)/REAL(MSC-1))-1.,DDIR/DEGRAD
   ENDIF
   WRITE(PRINTF,"(' Physical constants   : GRAV   ',E12.4,' RHO   ',E12.4)") GRAV, RHO
   WRITE(PRINTF,"(' Wind input           : WSPEED ',E12.4,' DIR   ',E12.4)") U10 , WDIC/DEGRAD
   WRITE(PRINTF,'(A,F5.2)')'                      : ICEWIND ',ICEWIND
   WRITE(PRINTF,"(' Tail parameters      : E(f)   ',E12.4,' E(k)  ',E12.4)") PWTAIL(1),PWTAIL(2)
   WRITE(PRINTF,"('                      : A(f)   ',E12.4,' A(k)  ',E12.4)") PWTAIL(3),PWTAIL(4)
   WRITE(PRINTF,"(' Accuracy parameters  : DREL   ',E12.4,' NPNTS ',E12.4)") PNUMS(PNUMS_DREL), PNUMS(PNUMS_NPNTS)
   IF (PNUMS(PNUMS_STOPTY).EQ.0.) THEN
      WRITE(PRINTF,"('                      : DHOVAL ',E12.4,' DTOVAL',E12.4)") PNUMS(PNUMS_TOLHS),PNUMS(PNUMS_TOLTM)
   ELSE IF (PNUMS(PNUMS_STOPTY).EQ.1.) THEN
      WRITE(PRINTF,"('                      : DHABS  ',E12.4,' CURVAT',E12.4)") PNUMS(PNUMS_DABS),PNUMS(PNUMS_TOLHS)
   END IF
   WRITE(PRINTF,"('                      : GRWMX  ',E12.4)") PNUMS(PNUMS_LIMGRW)
   WRITE(PRINTF,"(' Drying/flooding      : LEVEL  ',E12.4,' DEPMIN',E12.4)") WLEV, DEPMIN
   IF (BNAUT) THEN
      WRITE (PRINTF,"(' The ',A9, ' convention for wind and wave directions is used')") 'nautical '
   ELSE
      WRITE (PRINTF,"(' The ',A9, ' convention for wind and wave directions is used')") 'Cartesian'
   ENDIF
   IF (OPTG.EQ.5) THEN
      WRITE(PRINTF,"(' Scheme for geographic propagation is ',A6)") 'BSBT  '
   ELSEIF (PROPSC.EQ.3) THEN
      WRITE(PRINTF,"(' Scheme for geographic propagation is ',A6)") 'S&L   '
      ICMX = 13
   ELSEIF (PROPSC.EQ.2) THEN
      WRITE(PRINTF,"(' Scheme for geographic propagation is ',A6)") 'SORDUP'
      ICMX = 7
   ELSE
      WRITE(PRINTF,"(' Scheme for geographic propagation is ',A6)") 'BSBT  '
      ICMX = 5
   ENDIF
   IF (OPTG.NE.5) WRITE(PRINTF,"(' Scheme geogr. space  : PROPSC ',I12 ,' ICMAX ',I12)") PROPSC, ICMX
   WRITE(PRINTF,"(' Scheme spectral space: CSS    ',E12.4,' CDD   ',E12.4)") PNUMS(PNUMS_CSS), PNUMS(PNUMS_CDD)

   IF ( (DYNDEP .OR. ICUR.EQ.1) .AND. INT(PNUMS(PNUMS_SCHEMEFR)).EQ.1 ) THEN
      WRITE(PRINTF,*) 'Solver is SIP'
      WRITE(PRINTF,"('                      : EPS2   ',E12.4,' OUTPUT',I12)") PNUMS(PNUMS_EPS2), INT(PNUMS(PNUMS_SIPPRN))
      WRITE(PRINTF,"('                      : NITER  ',I12)") INT(PNUMS(PNUMS_SIPMAX))
   ENDIF

   IF (ICUR.GT.0) THEN
      WRITE (PRINTF,"(' Current is ', A3)") 'on'
   ELSE
      WRITE (PRINTF,"(' Current is ', A3)") 'off'
   ENDIF

   IF (IQUAD.GT.0) THEN
      WRITE(PRINTF,"(' Quadruplets          : IQUAD  ',I12)") IQUAD
      IF (IQUAD.LE.3 .OR. IQUAD.EQ.8) THEN
         WRITE(PRINTF,"('                      : LAMBDA ',E12.4, ' CNL4  ',E12.4)") PQUAD(1), PQUAD(2)
         WRITE(PRINTF,"('                      : CSH1   ',E12.4, ' CSH2  ',E12.4)") PQUAD(3), PQUAD(4)
         WRITE(PRINTF,"('                      : CSH3   ',E12.4)") PQUAD(5)
      ENDIF
      WRITE(PRINTF,"(' Maximum Ursell nr for Snl4 :  ',E12.4)") PTRIAD(3)
   ELSEIF (IGEN.LT.4) THEN
      WRITE (PRINTF, *) 'Quadruplets is off'
   ENDIF
   IF (ITRIAD.GT.0) THEN
      WRITE(PRINTF,"(' Triads               : ITRIAD ',I12 , ' TRFAC ',E12.4)") ITRIAD, PTRIAD(1)
      IF (IBIPH.EQ.1) THEN
         IF (ITRIAD.EQ.1 .OR. ITRIAD.EQ.11) THEN
            WRITE(PRINTF,"('                      : CUTFR  ',E12.4, ' URCRI ',E12.4)") PTRIAD(2), PTRIAD(4)
         ELSEIF (ITRIAD.EQ.3) THEN
            WRITE(PRINTF,"('                      : URCRI  ',E12.4)") PTRIAD(4)
         ELSEIF (ITRIAD.EQ.5) THEN
            WRITE(PRINTF,"('                      : POWER  ',E12.4, ' URCRI ',E12.4)") PTRIAD(2), PTRIAD(4)
         ENDIF
      ELSE IF (IBIPH.EQ.3) THEN
         IF (ITRIAD.EQ.1 .OR. ITRIAD.EQ.11) THEN
            WRITE(PRINTF,"('                      : CUTFR  ',E12.4, ' LPAR  ',E12.4)") PTRIAD(2), PTRIAD(9)
         ELSEIF (ITRIAD.EQ.3) THEN
            WRITE(PRINTF,"('                      : LPAR   ',E12.4)") PTRIAD(9)
         ELSEIF (ITRIAD.EQ.5) THEN
            WRITE(PRINTF,"('                      : POWER  ',E12.4, ' LPAR  ',E12.4)") PTRIAD(2), PTRIAD(9)
         ENDIF
      ELSE
         IF (ITRIAD.EQ.1 .OR. ITRIAD.EQ.11) THEN
            WRITE(PRINTF,"('                      : CUTFR  ',E12.4)") PTRIAD(2)
         ELSEIF (ITRIAD.EQ.5) THEN
            WRITE(PRINTF,"('                      : POWER  ',E12.4)") PTRIAD(2)
         ENDIF
      ENDIF
      WRITE(PRINTF,"(' Minimum Ursell nr for Snl3 :  ',E12.4)") PTRIAD(5)
      IF (ITRIAD.EQ.1) THEN
         WRITE (PRINTF,*) 'extended LTA is employed'
      ELSE IF (ITRIAD.EQ.2) THEN
         WRITE (PRINTF,*) 'SPB (Becq-Girard et al, 1999) is employed'
      ELSE IF (ITRIAD.EQ.3) THEN
         WRITE (PRINTF,*) 'FTIM is employed with parametrized biphase'
      ELSE IF (ITRIAD.EQ.5) THEN
         WRITE (PRINTF,*) 'DCTA (Booij et al, 2009) is employed'
      ELSE IF (ITRIAD.EQ.11) THEN
         WRITE (PRINTF,*) 'LTA (Eldeberky, 1996) is employed'
      ENDIF
      IF (ITRIAD.NE.5) THEN
         IF (.NOT.PTRIAD(8).NE.-1.) THEN
            IF (FULCIR) THEN
               WRITE(PRINTF,"(' Directional integration width:',E12.4)") 360.
            ELSE
               WRITE(PRINTF,"(' Directional integration width:',E12.4)") (SPCDIR(MDC,1)-SPCDIR(1,1))/DEGRAD
            ENDIF
         ELSEIF (PTRIAD(8).NE.0.) THEN
            WRITE(PRINTF,"(' Directional integration width:',E12.4)") PTRIAD(8)
         ELSE
            WRITE(PRINTF,*)'Original collinear approximation is used'
         ENDIF
      ELSE IF (.NOT.TCOLL) THEN
         WRITE(PRINTF,*) 'Noncollinear effects are included'
      ENDIF
   ELSE
      WRITE (PRINTF, *) 'Triads is off'
   ENDIF
   IF (ITRIAD.NE.2) THEN
      IF (IBIPH.EQ.1) THEN
         WRITE (PRINTF,*) 'Biphase based on Eldeberky (1996)'
      ELSEIF (IBIPH.EQ.2) THEN
         WRITE (PRINTF,*) 'Biphase based on Saprykina et al. (2017)'
      ELSEIF (IBIPH.EQ.3) THEN
         WRITE (PRINTF,*) 'Biphase based on De Wit (2022)'
      ENDIF
   ENDIF
   IF (ITRIAD.NE.5) THEN
      IF (PTRIAD(10).EQ.1.) THEN
         WRITE(PRINTF,"(' Transfer function based on Freilich and Guza (1984)')")
      ELSEIF (PTRIAD(10).EQ.2.) THEN
         WRITE(PRINTF,"(' Transfer function based on Madsen and Sorensen (1993)')")
      ELSEIF (PTRIAD(10).EQ.3.) THEN
         WRITE(PRINTF,"(' Transfer function based on Bredmose et al (2005)')")
      ELSEIF (PTRIAD(10).EQ.4.) THEN
         WRITE(PRINTF,"(' Transfer function based on Akrish et al (2024)')")
      ENDIF
   ENDIF
   IF (IBRAG.GT.0) THEN
      WRITE(PRINTF,"(' Bragg scattering     : IBRAG  ',I12 , ' CUTOFF',E12.4)") IBRAG, PBRAG(2)
   ELSE
      WRITE (PRINTF, *) 'Bragg scattering is off'
   ENDIF
   IF (IQCM.GT.0) THEN
      IF (IQCM.EQ.1) THEN
         WRITE(PRINTF,*) 'QC scattering due to medium variations'
      ELSEIF (IQCM.EQ.2) THEN
         WRITE(PRINTF,*) 'Wave-current interaction'
      ENDIF
      QMAX = MIN(PSCAT(1),PSCAT(2))
      WRITE(PRINTF,"(' QC source term       : QMAX   ',E12.4)") QMAX
   ELSE
      WRITE (PRINTF, *) 'QC scattering is off'
   ENDIF
   IF (LSRFB) THEN
      IF (ntf.LT.0) THEN
         WRITE(PRINTF,"(' Surfbeat (bound)     : DF     ',E12.4)") dfiem
      ELSE
         WRITE(PRINTF,"(' Surfbeat (reflected) : DF     ',E12.4, ' NTF   ',I12)") dfiem, ntf
      ENDIF
   ELSE
      WRITE (PRINTF, *) 'Surfbeat (IEM) is off'
   ENDIF
   IF (IBOT.EQ.2) THEN
      WRITE(PRINTF,"(' Collins (`72)        : CFW    ',E12.4,' CFC   ',E12.4)") PBOT(2), PBOT(1)
   ELSEIF (IBOT.EQ.3) THEN
      WRITE(PRINTF,"(' Madsen et al. (`84)  : MF     ',E12.4,' KN    ',E12.4)") PBOT(4), PBOT(5)
   ELSEIF (IBOT.EQ.1) THEN
      WRITE(PRINTF,"(' JONSWAP (`73)        : GAMMA  ',E12.4)") PBOT(3)
   ELSEIF (IBOT.EQ.4) THEN
      WRITE(PRINTF,"(' JONSWAP (`73)        : GAMMA1 ',E12.4,' GAMMA2',E12.4)") PBOT(6), PBOT(7)
      WRITE(PRINTF,"('                      : DSPR1  ',E12.4,' DSPR2 ',E12.4)") PBOT(8), PBOT(9)
   ELSEIF (IBOT.EQ.5) THEN
      WRITE(PRINTF,"(' RIPPLES (`07)        : CF     ',E12.4)") PBOT(6)
   ELSE
      WRITE (PRINTF, *) 'Bottom friction is off'
   ENDIF

   IF (IVEG.EQ.1) THEN
      WRITE(PRINTF,"(' Vegetation due to Dalrymple (1984)')")
   ELSEIF (IVEG.EQ.2) THEN
      WRITE(PRINTF,"(' Vegetation due to Jacobsen et al. (2019)')")
   ELSE
      WRITE (PRINTF, *) 'Vegetation is off'
   ENDIF

   IF (ITURBV.EQ.1) THEN
      WRITE(PRINTF,"(' Turbulent viscosity  : CTB    ',E12.4,' TBCUR ',E12.4)") PTURBV(1), PTURBV(2)
   ELSE
      WRITE (PRINTF, *) 'Turbulence is off'
   ENDIF

   IF (IMUD.EQ.1) THEN
      WRITE(PRINTF,"(' Mud Ng (2000)        : RHOM   ',E12.4,' KINVIS',E12.4)") PMUD(2), PMUD(3)
   ELSE
      WRITE (PRINTF, *) 'Fluid mud is off'
   ENDIF

   IF (IICE.EQ.1) THEN
      WRITE(PRINTF,'(A)')'Sea ice: CTGA with CICE'
   ELSEIF (IICE.EQ.2) THEN
      WRITE(PRINTF,'(A)')'Sea ice: CTGA with CICE ADCICE'
   ELSEIF (IICE.EQ.3) THEN
      WRITE(PRINTF,'(A)')'Sea ice: R19 with parameters:'
      DO II=2,8 ! C0 is PSICE(2) etc.
         WRITE(PRINTF,'(A,I1,A,E12.4)')'     C',II-2,' :: ',PSICE(II)
      END DO
   ELSEIF (IICE.EQ.4) THEN
      WRITE(PRINTF,'(A)')'Sea ice: D15 with parameter:'
      WRITE(PRINTF,'(A,E12.4)')' Chf=    ',PSICE(1)
   ELSEIF (IICE.EQ.5) THEN
      WRITE(PRINTF,'(A)')'Sea ice: M18 with parameter:'
      WRITE(PRINTF,'(A,E12.4)')' Chf=    ',PSICE(1)
   ELSEIF (IICE.EQ.6) THEN
      WRITE(PRINTF,'(A)')'Sea ice: R21B with parameters:'
      WRITE(PRINTF,'(A,E12.4)')' Chf=    ',PSICE(1)
      WRITE(PRINTF,'(A,E12.4)')' npf=    ',PSICE(2)
   ELSE
      WRITE (PRINTF, *) 'Dissipation by sea ice is off'
   ENDIF

   IF (IWCAP.EQ.1) THEN
      WRITE(PRINTF,'(2A,E12.4)')' W-cap Komen (`84)    : ', &
         'EMPCOF (CDS2): ',PWCAP(1)
      WRITE(PRINTF,'(2A,E12.4)')' W-cap Komen (`84)    : ', &
         'APM (STPM)   : ',PWCAP(2)
      WRITE(PRINTF,'(2A,E12.4)')' W-cap Komen (`84)    : ', &
         'POWST        : ',PWCAP(9)
      WRITE(PRINTF,'(2A,E12.4)')' W-cap Komen (`84)    : ', &
         'DELTA        : ',PWCAP(10)
      WRITE(PRINTF,'(2A,E12.4)')' W-cap Komen (`84)    : ', &
         'POWK         : ',PWCAP(11)
   ELSEIF (IWCAP.EQ.2) THEN
      WRITE(PRINTF,"(' W-cap Janssen (`90)  : CFJANS ',E12.4, ' DELTA ',E12.4)") PWCAP(3),PWCAP(4)
   ELSEIF (IWCAP.EQ.3) THEN
      WRITE(PRINTF,"(' W-cap Longuet-Higgins: CFLHIG ',E12.4)") PWCAP(5)
   ELSEIF (IWCAP.EQ.4) THEN
      WRITE(PRINTF,"(' W-cap Battjes/Janssen: BJSTP  ',E12.4, ' BJALF ',E12.4)") PWCAP(6), PWCAP(7)
   ELSEIF (IWCAP.EQ.5) THEN
      WRITE(PRINTF,"(' W-cap Battjes/Janssen: BJSTP  ',E12.4, ' BJALF ',E12.4)") PWCAP(6), PWCAP(7)
      WRITE(PRINTF,"('                      : KCONV  ',E12.4)") PWCAP(8)
   ELSEIF (IWCAP.EQ.7) THEN
      WRITE(PRINTF,"(' W-cap Alves-Banner   : CDS2   ', E12.4,' BR    ',E12.4)") PWCAP(1), PWCAP(12)
      IF (IWCCUR.EQ.1) THEN
         WRITE(PRINTF,"(' current-induced W-cap: CDS3   ',E12.4)") PWCAP(14)
      ENDIF
   ELSEIF (IWCAP.EQ.8) THEN
      WRITE(PRINTF,"(' W-cap Babanin        : A1     ', E12.4,' A2    ',E12.4)") A1SDS    , A2SDS
      WRITE(PRINTF,"('                      : P1     ', E12.4,' P2    ',E12.4)") P1SDS    , P2SDS
      WRITE(PRINTF,"('                      : CDSV   ', E12.4)") CDSV
      WRITE(PRINTF,"(' Babanin Sds:  concave up behavior   : ', L3 )") UPWARDS
      WRITE(PRINTF,"(' DBYB Sin: tau calculated from vector: ', L3 )") VECTOR_TAU
      WRITE(PRINTF,"(' DBYB Sin: true U10 used             : ', L3 )") TRUE_U10
      WRITE(PRINTF,"(' DBYB Sin: U10PROXY = ',F6.1,' * Ustar' )") WNDSCL
      WRITE(PRINTF,"(' DBYB Sin: factor on Cdrag to counter wind bias:',F6.3)") CDFAC
   ELSEIF (IGEN.LT.4) THEN
      WRITE (PRINTF, *) 'Whitecapping is off'
   ENDIF

   IF (IWIND.GT.0) THEN
      IF (IDRAG.EQ.1) THEN
         WRITE(PRINTF, *) 'Wind drag is Wu'
      ELSE IF (IDRAG.EQ.2) THEN
         WRITE(PRINTF, *) 'Wind drag is fit'
      ELSE IF (IDRAG.EQ.3) THEN
         WRITE(PRINTF, *) 'Wind drag is swell'
      ELSE IF (IDRAG.EQ.4) THEN
         WRITE(PRINTF, *) 'Wind drag is Hwang'
      ELSE IF (IDRAG.EQ.5) THEN
         WRITE(PRINTF, *) 'Wind drag is Fan'
      ELSE IF (IDRAG.EQ.6) THEN
         WRITE(PRINTF, *) 'Wind drag is ECMWF'
      ENDIF
   ENDIF

   IF (IWIND.EQ.3) THEN
      WRITE (PRINTF, *) 'Snyder/Komen wind input'
   ELSEIF (IWIND.EQ.4) THEN
      WRITE (PRINTF, *) 'Janssen wind input'
   ELSEIF (IWIND.EQ.5) THEN
      WRITE (PRINTF, *) 'Yan/Westhuysen wind input'
   ELSEIF (IWIND.EQ.8) THEN
      WRITE (PRINTF, *) 'DBYB/Tsagareli/Rogers wind input'
   ENDIF

   IF (ISURF.EQ.1) THEN
      WRITE(PRINTF,"(' Battjes&Janssen (`78): ALPHA  ',E12.4, ' GAMMA ',E12.4)") PSURF(1),PSURF(2)
   ELSEIF (ISURF.EQ.2) THEN
      WRITE(PRINTF,"(' Nelson (`94)         : ALPHA  ',E12.4, ' GAMmin',E12.4)") PSURF(1), PSURF(4)
      WRITE(PRINTF,"('                        GAMmax ',E12.4)") PSURF(5)
   ELSEIF (ISURF.EQ.3) THEN
      WRITE(PRINTF,"(' Ruessink et al (2003): ALPHA  ',E12.4, ' A     ',E12.4)") PSURF(1), PSURF(4)
      WRITE(PRINTF,"('                        B      ',E12.4)") PSURF(5)
   ELSEIF (ISURF.EQ.4) THEN
      WRITE(PRINTF,"(' Thornton&Guza (`83)  : ALPHA  ',E12.4, ' GAMMA ',E12.4)") PSURF(1), PSURF(4)
      WRITE(PRINTF,"('                        N      ',E12.4)") PSURF(5)
   ELSEIF (ISURF.EQ.6) THEN
      WRITE(PRINTF,"(' beta-kd (2013)       : ALPHA  ',E12.4, ' GAMMA0',E12.4)") PSURF(1), PSURF(4)
      WRITE(PRINTF,"('                        A1     ',E12.4, ' A2    ',E12.4)") PSURF(5), PSURF(6)
      WRITE(PRINTF,"('                        A3     ',E12.4)") PSURF(7)
   ELSEIF (ISURF.EQ.7) THEN
      WRITE(PRINTF,"(' Surf asymmetry       : ALPHA  ',E12.4, ' GAMMA0',E12.4)") PSURF(1), PSURF(4)
      WRITE(PRINTF,"('                        A      ',E12.4)") PSURF(5)
   ELSE
      WRITE (PRINTF, *) 'Surf breaking is off'
   ENDIF

   IF (LSETUP.GT.0) THEN
      WRITE(PRINTF,"(' Set-up               : SUPCOR ',E12.4)") PSETUP(2)
   ELSEIF (IGEN.LT.4) THEN
      WRITE (PRINTF, *) 'Set-up is off'
   ENDIF

   IF (IDIFFR.EQ.1) THEN
      WRITE(PRINTF,"(' Diffraction          : SMPAR  ',E12.4, ' SMNUM ',I12)") PDIFFR(1), NINT(PDIFFR(2))
   ELSEIF (IGEN.LT.4) THEN
      WRITE (PRINTF, *) 'Diffraction is off'
   ENDIF

   IF ( IGEN.LT.4 ) THEN
      WRITE(PRINTF,"(' Janssen (`89,`90)    : ALPHA  ',E12.4, ' KAPPA ',E12.4)") PWIND(14), PWIND(15)
      WRITE(PRINTF,"(' Janssen (`89,`90)    : RHOA   ',E12.4, ' RHOW  ',E12.4)") PWIND(16), PWIND(17)
      WRITE(PRINTF,*)
      WRITE(PRINTF,"(' 1st and 2nd gen. wind: CF10   ',E12.4, ' CF20  ',E12.4)") PWIND(1), PWIND(2)
      WRITE(PRINTF,"('                      : CF30   ',E12.4, ' CF40  ',E12.4)") PWIND(3), PWIND(4)
      WRITE(PRINTF,"('                      : CF50   ',E12.4, ' CF60  ',E12.4)") PWIND(5), PWIND(6)
      WRITE(PRINTF,"('                      : CF70   ',E12.4, ' CF80  ',E12.4)") PWIND(7), PWIND(8)
      WRITE(PRINTF,"('                      : RHOAW  ',E12.4, ' EDMLPM',E12.4)") PWIND(9), PWIND(10)
      WRITE(PRINTF,"('                      : CDRAG  ',E12.4, ' UMIN  ',E12.4)") PWIND(11), PWIND(12)
      WRITE(PRINTF,"('                      : LIM_PM ',E12.4)") PWIND(13)
   ENDIF

   WRITE(PRINTF,*)
   IF ( ITEST .GT. 2 )  THEN
      DO IS = 1, MSC
         WRITE(PRINTF,*)' IS and SPCSIG(IS)    :',IS,SPCSIG(IS)
      ENDDO
      WRITE(PRINTF,*)
   ENDIF

   RETURN
end subroutine SWPRSET
!****************************************************************

SUBROUTINE SACCUR (DEP2       ,KGRPNT     , &
   XYTST      , &
   AC2        ,SPCSIG     ,ACCUR      , &
   HSACC1     ,HSACC2     ,SACC1      , &
   SACC2      ,DELHS      ,DELTM      , &
   I1MYC      ,I2MYC      ,TESTFL     )

!****************************************************************

   USE swan_mpi_backend, ONLY: mpi_backend_enabled
   USE swan_service_interfaces, ONLY: STRACE, EQREAL, STPNOW
   USE swan_diagnostics_level
   USE swan_io_units
   USE swan_numerics
   USE swan_physical_settings
   USE swan_computational_grid
   USE swan_spectral_grid
   USE swan_math_constants
   USE swan_test_output
   USE M_PARALL
   USE M_CONVERGENCE_SHARED, ONLY: &
      HSMN2 => SACCUR_HSMN2, SMN2 => SACCUR_SMN2, &
      NINDX => SACCUR_NINDX, WETGRD => SACCUR_WETGRD, &
      IACCUR => SACCUR_IACCUR

   IMPLICIT NONE(TYPE, EXTERNAL)

!   --|-----------------------------------------------------------|--
!     | Delft University of Technology                            |
!     | Faculty of Civil Engineering                              |
!     | Fluid Mechanics Section                                   |
!     | P.O. Box 5048, 2600 GA  Delft, The Netherlands            |
!     |                                                           |
!     | Programmer(s): R.C. Ris                                   |
!     |                Modified by R. Padilla and N. Booij        |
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
!     40.03: Nico Booij
!     40.22: John Cazes and Tim Campbell
!     40.30: Marcel Zijlema
!     40.31: Tim Campbell and John Cazes
!     40.41: Marcel Zijlema
!
!  1. Update
!
!     30.72, Nov. 97: Declaration of DDIR, PI and PI2 removed because
!                     they are common and already declared in the
!                     INCLUDE file
!     30.72, Feb. 98: Introduced generic names XCGRID, YCGRID and SPCSIG for SWAN
!     30.82, Aug. 99: Introduced a new overall measure for checking accuracy
!     30.82, Aug. 99: Changed all variables INDEX to INDX, since INDEX is reserved
!     40.03, Feb. 00: test level of message changed
!     40.22, Sep. 01: Added initialization of SACC1 and HSACC1 elements   40.22
!                     that are not wet points.                            40.22
!     40.30, Mar. 03: introduction distributed-memory approach using MPI
!     40.31, Jul. 03: some improvements and corrections w.r.t. OpenMP
!     40.41, Aug. 04: add some test output for checking accuracy
!     40.41, Oct. 04: common blocks replaced by modules, include files removed
!
!  2. Purpose
!
!     To check the accuracy of the final computation. If a certain
!     accuracy has been reached then terminate the iteration process
!
!  3. Method
!
!     ---
!
!  4. Argument variables
!
!     AC2         action density
!     ACCUR       indicates percentage of grid points in
!                 which accuracy is reached
!     DELHS       difference in Hs between last 2 iterations
!     DELTM       difference in Tm01 between last 2 iterations
!     DEP2        depth
!     HSACC1      significant wave height at iter-1
!     HSACC2      significant wave height at iter
!     I1MYC       lower index for thread loop over y-grid row
!     I2MYC       upper index for thread loop over y-grid row
!     KGRPNT      indirect addressing
!     SACC1       mean wave frequency at iter-1
!     SACC2       mean wave frequency at iter
!     SPCSIG      relative frequencies in computational domain
!                 in sigma-space                                          30.72
!     XYTST       coordinates of test points

!     TESTFL : whether the grid point that the calling thread computed
!              last (in SWOMPU) is a test point; if so, the test output
!              below is written for every grid point of the thread
   LOGICAL, INTENT(IN) :: TESTFL
   INTEGER I1MYC, I2MYC
   REAL    ACCUR
   INTEGER KGRPNT(MXC,MYC)
   INTEGER XYTST(2*NPTST)
   REAL    AC2(MDC,MSC,MCGRD)   , &
      DEP2(MCGRD)          , &
      HSACC1(MCGRD)        , &
      HSACC2(MCGRD)        , &
      SACC1(MCGRD)         , &
      SACC2(MCGRD)         , &
      DELHS(MCGRD)         , &
      DELTM(MCGRD)
   REAL    SPCSIG(MSC)

!  6. Local variables

   INTEGER  IS    ,ID    ,IX,IY,IX1,IX2,IY1,IY2
   INTEGER  IYA, IYB ! first and last grid row of this subdomain without its halo, for all threads together
   INTEGER  WETGRDt, IACCURt

!     INDX  : counter                                                     30.82
!     NINDX : number of gridpoints to average over                        30.82

   INTEGER INDX
   INTEGER NINDXt

   REAL    SME_T ,SME_B , &
      TMREL ,HSREL ,TMABS ,HSABS
   REAL    ARR(2)

!     HSMN2 : mean Hs over space at current iteration level               30.82
!     HSOVAL: Overall accuracy measure for Hs                             30.82
!     SMN2  : mean Tm over space at current iteration level               30.82
!     TMOVAL: Overall accuracy measure for Tm                             30.82

   REAL    HSOVAL, TMOVAL
   REAL    HSMN2t, SMN2t

!     LHEAD : logical indicating to write header                          40.41
!     TSTFL : indicates whether grid point is a test point                40.41

   LOGICAL LHEAD, TSTFL

   INTEGER, SAVE :: IENT = 0
   INTEGER II
   REAL  ACS2, ACSUM, SIG2, FAC_SD

!  7. Common blocks used
!
!     Module variables above are shared by all OpenMP threads.
!
!  8. Subroutines used
!
!     EQREAL           Boolean function which compares two REAL values
!     STRACE           Tracing routine for debugging
!     STPNOW           Logical indicating whether program must
!                      terminated or not
!     SWREDUCE         Performs a global reduction

!
!  9. Subroutines calling
!
!     SWCOMP (in SWANCOM1)
!
! 12. Structure
!
!   ---------------------------------------------------------------
!   If not the first iteration, the do
!     Set old values in dummy array
!   ---------------------------------------------------------------
!   Do for every x and y
!     Compute the mean action density frequency SACC1 and the
!     and the significant waveheight HSACC1
!   ---------------------------------------------------------------
!   If relative error for mean frequency or significant wave height
!      > certain given value then increase variable with one and
!      compute the relative number of gridpoints in where the accuracy
!      has not been reached
!   ---------------------------------------------------------------
!   End of the subroutine SACCUR
!   ----------------------------------------------------------------
!
! 13. Source text

   IF (LTRACE) CALL STRACE (IENT,'SACCUR')

   !$OMP MASTER
!     Master thread initialize the shared variables                       40.31
   HSMN2  = 0.
   SMN2  = 0.
   NINDX  = 0
   WETGRD = 0
   IACCUR = 0
   !$OMP END MASTER
   !$OMP BARRIER

   IF ( LMXF ) THEN
      IX1 = 1
   ELSE
      IX1 = 1+IHALOX
   END IF
   IF ( LMXL ) THEN
      IX2 = MXC
   ELSE
      IX2 = MXC-IHALOX
   END IF
   IF ( LMYF ) THEN
      IY1 = I1MYC
   ELSE
      IY1 = MAX(I1MYC, 1+IHALOY)
   END IF
   IF ( LMYL ) THEN
      IY2 = I2MYC
   ELSE
      IY2 = MIN(I2MYC, MYC-IHALOY)
   END IF

!     *** If the computation is non steady : check the gridpoints ***
!     *** at the different "timesteps" if they are still the same ***
!     *** then WETGRD is the same. If not: change this subroutine ***
!     ***                                                         ***
!     ***   +++++++++++++++++++     +++++++++++++++++++++         ***
!     ***   +++++++++++++++++++     +++++++++++++++++++++         ***
!     ***   ++++++++     ++++++     +++++++++      ++++++         ***
!     ***   +                 +     ++++                +         ***
!     ***   +                 +     +++                 +         ***
!     ***   +                 +     ++                  +         ***
!     ***   +                 +     +                   +         ***
!     ***   +       t=0       +     +      t=t+1        +         ***
!     ***   +                 +     +                   +         ***
!     ***   +++++++++++++++++++     +++++++++++++++++++++         ***
!     ***                                                         ***

!     Fuse the old/new save, spectral moment integration and wet-grid
!     averages into a single column-major (IY outer, IX inner) pass so
!     KGRPNT and DEP2 are read once in cache order and the direction sum
!     vectorizes with SPCSIG(IS)**2 factored out.
   WETGRDt = 0
   IACCURt = 0
   NINDXt  = 0
   FAC_SD  = FRINTF * DDIR

   do IY = IY1, IY2
      do IX = IX1, IX2
         INDX = KGRPNT(IX,IY)
         IF (DEP2(INDX) .GT. DEPMIN) THEN
            HSACC1(INDX) = MAX( 1.E-20 , HSACC2(INDX) )
            SACC1(INDX)  = MAX( 1.E-20 , SACC2(INDX)  )
            WETGRDt = WETGRDt + 1

            SME_T = 0.
            SME_B = 0.
            do IS = 1, MSC
               ACSUM = 0.
               !$OMP SIMD REDUCTION(+:ACSUM)
               do ID = 1, MDC
                  ACSUM = ACSUM + AC2(ID,IS,INDX)
               end do
               SIG2  = SPCSIG(IS) * SPCSIG(IS)
               ACS2  = SIG2 * ACSUM
               SME_B = SME_B + ACS2
               SME_T = SME_T + SPCSIG(IS) * ACS2
            end do
            SME_B = SME_B * FAC_SD
            SME_T = SME_T * FAC_SD

            IF ( SME_B .LE. 0. ) THEN
               SME_B = 1.E-20
               SACC2(INDX) = 1.E-20
               HSACC2(INDX) = 1.E-20
            ELSE
               SACC2(INDX) = MAX ( 1.E-20 , (SME_T / SME_B) )
               HSACC2(INDX) = MAX ( 1.E-20 , (4. * SQRT(SME_B)) )
            END IF

            NINDXt = NINDXt + 1
         ELSE IF (INDX .GT. 1) THEN
            HSACC1(INDX) = 0.
            SACC1(INDX)  = 0.
         END IF
      end do
   end do

!     Global sum of NINDX                                                 40.31
   !$OMP ATOMIC
   NINDX = NINDX + NINDXt

   !$OMP BARRIER
   !$OMP MASTER
!     The means of Hs and Tm over the wet points are summed here by one
!     thread, in the order of the grid. Upstream lets every thread sum its
!     own rows and adds those sums as they arrive, so the last bits of the
!     means depend on the number of threads; a point that is just at the
!     limit of the overall accuracy measure can then count as converged
!     with one thread count and not with another. The sum below gives the
!     same means at every thread count, and the same as one thread gave.
   IF ( LMYF ) THEN
      IYA = 1
   ELSE
      IYA = 1+IHALOY
   END IF
   IF ( LMYL ) THEN
      IYB = MYC
   ELSE
      IYB = MYC-IHALOY
   END IF
   HSMN2t = 0.
   SMN2t  = 0.
   do IY = IYA, IYB
      do IX = IX1, IX2
         INDX = KGRPNT(IX,IY)
         IF (DEP2(INDX) .GT. DEPMIN) THEN
            HSMN2t = HSMN2t + HSACC2(INDX)
            SMN2t  =  SMN2t +  SACC2(INDX)
         END IF
      end do
   end do
   ARR(1) = HSMN2t
   ARR(2) = SMN2t
   CALL SWREDUCE( ARR, 2, SWSUM )
   CALL SWREDUCE( NINDX, 1, SWSUM )
   IF (mpi_backend_enabled) THEN
      IF (STPNOW()) SWCOMP_STOP_REQUESTED = .TRUE.
   END IF
   HSMN2 = ARR(1) / REAL(NINDX)
   SMN2 = ARR(2) / REAL(NINDX)
   !$OMP END MASTER
   !$OMP BARRIER
!
!     Calculate a set of accuracy parameters based on relative, absolute
!     and overall accuracy measures for Hs and Tm

   LHEAD=.TRUE.
   IF (NPTST.EQ.0 .AND. ITEST.LT.30) THEN
      do IY = IY1, IY2
         do IX = IX1, IX2
            INDX = KGRPNT(IX,IY)
            IF ( DEP2(INDX) .GT. DEPMIN ) THEN
               TMREL  = ABS ( SACC2(INDX) - SACC1(INDX) ) / SACC1(INDX)
               TMABS  = ABS ( ( PI2/SACC2(INDX)) - (PI2/SACC1(INDX)) )
               TMOVAL = ABS ( SACC2(INDX) - SACC1(INDX) ) / SMN2

               HSREL  = ABS ( HSACC2(INDX) - HSACC1(INDX) ) / HSACC1(INDX)
               HSABS  = ABS ( HSACC2(INDX) - HSACC1(INDX) )
               HSOVAL = ABS ( HSACC2(INDX) - HSACC1(INDX) ) / HSMN2

               IF (EQREAL(SACC1(INDX),1.E-20) .OR. EQREAL(SACC2(INDX),1.E-20)) THEN
                  DELTM(INDX) = 0.
               ELSE
                  DELTM(INDX) = TMABS
               END IF
               DELHS(INDX) = HSABS

               IF ( (TMREL .LE. PNUMS(PNUMS_DREL) .OR. TMOVAL .LE. PNUMS(PNUMS_TOLTM)) .AND. &
                  (HSREL .LE. PNUMS(PNUMS_DREL) .OR. HSOVAL .LE. PNUMS(PNUMS_TOLHS)) ) THEN
                  IACCURt = IACCURt + 1
               END IF
            ELSE IF (INDX .GT. 1) THEN
               DELTM(INDX) = 0.0
               DELHS(INDX) = 0.0
            END IF
         end do
      end do
   ELSE
      do IX = IX1, IX2
         do IY = IY1, IY2
            INDX = KGRPNT(IX,IY)

!       --- determine whether the point is a test point                   40.41

            TSTFL = .FALSE.
            IF (NPTST.GT.0) THEN
               do II = 1, NPTST
                  IF (IX.EQ.XYTST(2*II-1) .AND. &
                     IY.EQ.XYTST(2*II)) TSTFL = .TRUE.
               end do
            END IF

            IF ( DEP2(INDX) .GT. DEPMIN ) THEN
               TMREL  = ABS ( SACC2(INDX) - SACC1(INDX) ) / &
                  SACC1(INDX)
               TMABS  = ABS ( ( PI2/SACC2(INDX)) - (PI2/SACC1(INDX)) )
               TMOVAL = ABS ( SACC2(INDX) - SACC1(INDX) ) / SMN2

               HSREL  = ABS ( HSACC2(INDX) - HSACC1(INDX) ) / &
                  HSACC1(INDX)
               HSABS  = ABS ( HSACC2(INDX) - HSACC1(INDX) )
               HSOVAL = ABS ( HSACC2(INDX) - HSACC1(INDX) ) / HSMN2

               IF (EQREAL(SACC1(INDX),1.E-20) .OR. &
                  EQREAL(SACC2(INDX),1.E-20) ) THEN
                  DELTM(INDX) = 0.
               ELSE
                  DELTM(INDX) = TMABS
               END IF
               DELHS(INDX) = HSABS

!         *** gridpoint in which mean period and wave height ***
!         *** have reached required accuracy                 ***

               IF ( ITEST .GE. 30 .AND. TESTFL) THEN
                  WRITE(PRINTF,"(' SACCUR: SA2 SA1 HSA2 HSA1       :',4E12.4)") SACC2(INDX), SACC1(INDX),HSACC2(INDX), HSACC1(INDX)
                  WRITE(PRINTF,"(' SACCUR: TMREL HSREL TMABS HSABS :',4E12.4)") TMREL, HSREL, TMABS, HSABS
               ENDIF

               IF ( (TMREL .LE. PNUMS(PNUMS_DREL) .OR. TMOVAL .LE. PNUMS(PNUMS_TOLTM)) .AND. &
                  (HSREL .LE. PNUMS(PNUMS_DREL) .OR. HSOVAL .LE. PNUMS(PNUMS_TOLHS)) ) THEN
                  IACCURt = IACCURt + 1
               END IF

               IF (TSTFL) THEN
                  IF (LHEAD) WRITE(PRINTF,"(25X,'dHrel          ','dHoval         ', 'dTm01rel       ','dTm01oval ')")
                  WRITE(PRINTF, &
                        "(1X,SS,'(IX,IY)=(',I5,',',I5,')','  ', 1PE13.6E2,'  ',1PE13.6E2,'  ',1PE13.6E2,'  ', 1PE13.6E2)") &
                        IX+MXF-2, IY+MYF-2, HSREL, HSOVAL,TMREL, TMOVAL
                  LHEAD=.FALSE.
               END IF
            ELSE IF (INDX .GT. 1) THEN
!         *** otherwise set arrays equal 0 ***
               DELTM(INDX) = 0.0
               DELHS(INDX) = 0.0
            END IF

!       Test output at test points

            IF ( ITEST .GE. 30 .AND. TESTFL) THEN
               WRITE(PRINTF,"(' SACCUR: TMREL, TMABS, TMOVAL  :',3E12.4)") TMREL, TMABS, TMOVAL
               WRITE(PRINTF,"(' SACCUR: HSREL, HSABS, HSOVAL  :',3E12.4)") HSREL, HSABS, HSOVAL
            END IF

         end do
      end do
   END IF

!     Global sum of IACCUR and WETGRD                                     40.31
   !$OMP ATOMIC
   IACCUR = IACCUR + IACCURt
   !$OMP ATOMIC
   WETGRD = WETGRD + WETGRDt

   !$OMP BARRIER
   !$OMP MASTER

   CALL SWREDUCE ( IACCUR, 1, SWSUM )
   IF (mpi_backend_enabled) THEN
      IF (STPNOW()) SWCOMP_STOP_REQUESTED = .TRUE.
   END IF
   ACCUR  = REAL(IACCUR) * 100. / REAL(NINDX)
   !$OMP END MASTER
   !$OMP BARRIER
!
!     *** test output ***
!
   !$OMP MASTER
   IF ( ITEST .GE. 30 ) THEN
      WRITE(PRINTF,"(' SACCUR: PNUMS(1) DHABS DTABS  :',3E12.4)") PNUMS(PNUMS_DREL), PNUMS(PNUMS_DABS), PNUMS(PNUMS_DTABS)
      WRITE(PRINTF,"(' SACCUR: WETGRD IACCUR ACCUR   :',2I8,E12.4)") NINDX,IACCUR,ACCUR
   END IF
   !$OMP END MASTER
!
!     End of the subroutine SACCUR
   RETURN
end subroutine SACCUR

!****************************************************************

SUBROUTINE INSAC (AC2      ,SPCSIG   ,DEP2     , &
   HSACC2   ,SACC2    ,KGRPNT   , &
   I1MYC    ,I2MYC              )

!****************************************************************

   USE swan_service_interfaces, ONLY: STRACE
   USE swan_diagnostics_level
   USE swan_physical_settings
   USE swan_computational_grid
   USE swan_spectral_grid
   USE M_PARALL

!   --|-----------------------------------------------------------|--
!     | Delft University of Technology                            |
!     | Faculty of Civil Engineering                              |
!     | Fluid Mechanics Section                                   |
!     | P.O. Box 5048, 2600 GA  Delft, The Netherlands            |
!     |                                                           |
!     | Programmer(s): R.C. Ris                                   |
!     |                Modified by R. Padilla and N. Booij        |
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
!     40.30: Marcel Zijlema
!     40.31: Tim Campbell and John Cazes
!     40.41: Marcel Zijlema
!
!  1. Update
!
!     30.72, Nov. 97: Declartion of DDIR removed because it is a common
!                     and already declared in the INCLUDE file
!     30.72, Feb. 98: Introduced generic names XCGRID, YCGRID and SPCSIG for SWAN
!     40.30, Mar. 03: introduction distributed-memory approach using MPI
!     40.31, Jul. 03: some improvements and corrections w.r.t. OpenMP
!     40.41, Oct. 04: common blocks replaced by modules, include files removed
!
!  2. Purpose
!
!     To check the accuracy of the final computation. If a certain
!     accuracy has been reached then quit the iteration process
!
!  3. Method
!
!     ---
!
!  4. Argument variables
!
!     SPCSIG: Relative frequencies in computational domain in sigma-space

   REAL    SPCSIG(MSC)

!        IX          Counter of gridpoints in x-direction
!        IY          Counter of gridpoints in y-direction
!        IS          Counter of relative frequency band
!        ID          Counter of the spectral direction
!        ICMAX       Maximum counter for the points of the molecul
!        ITER        Number of iteration i.e. number of full sweeps
!        MXC         Maximum counter of gridppoints in x-direction
!        MYC         Maximum counter of gridppoints in y-direction
!        MSC         Maximum counter of relative frequency
!        MDC         Maximum counter of directional distribution
!
!        REALS:
!        ---------
!
!        DDIR        Spectral direction band width
!        DS          Width of the frequency band
!
!        one and more dimensional arrays:
!        ---------------------------------
!
!        AC2       4D    Action density as function of D,S,X,Y at time T
!        DEP2      2D    Depth
!        HSACC2    2D    Dummy array for the significant wave height
!                        (old value)
!        SACC2     2D    Dummy array for the mean frequency (old value)
!
!     5. SUBROUTINES CALLING
!
!        SWOMPU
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
!   ---------------------------------------------------------------
!   If the first iteration, the do
!     Set old values in dummy array
!   ---------------------------------------------------------------
!   End of the subroutine INSAC
!   ----------------------------------------------------------------
!
!     10. SOURCE
!
!************************************************************************

   INTEGER  IS    ,ID, IND, IX, IY, IX1, IX2, IY1, IY2
   INTEGER  I1MYC, I2MYC

   INTEGER  KGRPNT(MXC,MYC)
   REAL     ACS2, ACS3, SME_T, SME_B

   REAL     AC2(MDC,MSC,MCGRD)   , &
      DEP2(MCGRD)          , &
      HSACC2(MCGRD)        , &
      SACC2(MCGRD)

   INTEGER, SAVE :: IENT = 0

   IF (LTRACE) CALL STRACE (IENT,'INSAC')

   IF ( LMXF ) THEN
      IX1 = 1
   ELSE
      IX1 = 1+IHALOX
   END IF
   IF ( LMXL ) THEN
      IX2 = MXC
   ELSE
      IX2 = MXC-IHALOX
   END IF
   IF ( LMYF ) THEN
      IY1 = I1MYC
   ELSE
      IY1 = MAX(I1MYC, 1+IHALOY)
   END IF
   IF ( LMYL ) THEN
      IY2 = I2MYC
   ELSE
      IY2 = MIN(I2MYC, MYC-IHALOY)
   END IF

   do IX = IX1, IX2
      do IY = IY1, IY2

!       *** Compute the mean ENERGY DENSITY frequency SACC2  ***
!       *** and the wavenumber HSACC2 average over the full  ***
!       *** spectrum per gridpoint                           ***

         IND = KGRPNT(IX,IY)
         IF (DEP2(IND) .GT. DEPMIN ) THEN
            SME_T  = 0.
            SME_B  = 0.
            do IS = 1, MSC
               do ID = 1, MDC
                  ACS2 = SPCSIG(IS)**2 * AC2(ID,IS,IND)
                  ACS3 = SPCSIG(IS) * ACS2
                  SME_B = SME_B + ACS2
                  SME_T = SME_T + ACS3
               end do
            end do
            SME_B = SME_B * FRINTF * DDIR
            SME_T = SME_T * FRINTF * DDIR

!         *** mean frequency and significant wave height ***
!         *** per gridpoint                               ***

            IF ( SME_B .LE. 0. ) THEN
               SACC2(IND)  = 1.E-20
               HSACC2(IND) = 1.E-20
            ELSE
               SACC2(IND)  = MAX ( 1.E-20 , (SME_T / SME_B) )
               HSACC2(IND) = MAX ( 1.E-20 , (4. * SQRT(SME_B)) )
            END IF
         ELSE
            SACC2(IND)  = 0.
            HSACC2(IND) = 0.
         END IF
      end do
   end do

!     End of the subroutine INSAC
   RETURN
end subroutine INSAC

!****************************************************************

SUBROUTINE ACTION (WINDOW, SPCSIG, AC2, CAX, CAY, CAS, CAD, SYSTEM_MATRIX, ANYBLK, ANYBIN, LEAKC1, &
      AC1, DYNDEP, RDX, RDY, SWPDIR, IX, IY, KSX, KSY, XCGRID, YCGRID, ITER, KGRPNT, OBREDF, CAX1, &
      CAY1, SPCDIR, CGO, CGO1, UX1, UY1, UX2, UY2, TRAC0, TRAC1, IGP, st_kc, st_cos, st_n, TESTFL, &
      PROPSL, HAS_OBS, USE_CACHE, USE_OLD_CACHE, USE_REFR_CACHE, IS_REFR_MAX, ZERO_REFR_TAIL, &
      CAS_1D, HAS_SHEAR, FULL_IS, DIFFR, DIFFR_ALL5)

!****************************************************************

   USE swan_service_interfaces, ONLY: STRACE
   USE swan_propagation, ONLY: SANDL, SORDUP, STRSD, STRSD_CACHED, STRSSB, STRSSI, STRSXY, SWFLXD, BUDGET_USE
   USE swan_stencil, ONLY: MICMAX
   USE swan_physics_selection
   USE swan_numerics
   USE swan_computational_grid
   USE swan_spectral_grid
   USE swan_propagation_scheme
   USE swan_diagnostics_level
   USE swan_io_units

!  Stencil context passed explicitly by SWOMPU; forwarded to the STRS kernels.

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
!     30.74: IJsbrand Haagsma (Include version)
!     33.08: W. Erick Rogers (some S&L scheme-related changes)
!     33.09: Nico Booij and Erick Rogers
!     33.10: Nico Booij and Erick Rogers
!     40.03: Nico Booij
!     40.08: Erick Rogers
!     40.09: Annette Kieftenburg
!     40.22: John Cazes and Tim Campbell
!     40.23: Marcel Zijlema
!     40.28: Annette Kieftenburg
!     40.41: Marcel Zijlema
!     40.85: Marcel Zijlema
!
!  1. Updates
!
!     30.74, Nov. 97: Prepared for version with INCLUDE statements
!     30.72, Feb. 98: Introduced generic names XCGRID, YCGRID and SPCSIG for SWAN
!     30.70, Mar. 98: water level (WLEV2) and wave height (CHS) in comp. grid
!                     added as arguments (needed for SWTRCF)
!                     Call SWTRCF modified
!     33.08, July 98: some S&L scheme-related changes
!     33.09, Sept 99: changes re: the spherical coordinates
!     33.10, Jan. 00: changes re: the SORDUP scheme
!     40.09, May  00: Argument list SWTRCF modified
!     40.03, Apr. 00: integers LINK1 and LINK2 replaced by array LINK(1:MICMAX)
!     40.22, Sep. 01: Removed WAREA array.                                40.22
!     40.22, Sep. 01: Changed array definitions to use the parameter      40.22
!                     MICMAX instead of ICMAX.                            40.22
!     40.28, Dec. 01: Argument list SWTRCF modified                       40.28
!     40.23, Aug. 02: Print of CPU times added
!     40.23, Nov. 02: call to SWFLXD added
!     40.08, Mar. 03: Dimensioning of RDX, RDX changed to be consistent   40.08
!                     with other subroutines
!     40.41, Aug. 04: call to SWTRCF removed because superfluous
!     40.41, Oct. 04: common blocks replaced by modules, include files removed
!     40.85, Aug. 08: add transport for output purposes
!
!  2. Purpose
!
!     to determine the transport, refraction and the source terms
!     of the action balance equation
!
!  3. Method
!
!     ---
!
!  4. Argument variables
!
!     SPCSIG: Relative frequencies in computational domain in sigma-space
!     XCGRID: Coordinates of computational grid in x-direction            30.72
!     YCGRID: Coordinates of computational grid in y-direction            30.72

!     TESTFL : whether the grid point is a test point
!     PROPSL : propagation scheme that SWOMPU chose for this grid point
!              (1=BSBT, 2=SORDUP, 3=S&L)
   LOGICAL, INTENT(IN) :: TESTFL
   INTEGER, INTENT(IN) :: PROPSL
   LOGICAL, INTENT(IN), OPTIONAL :: HAS_OBS, USE_CACHE, USE_OLD_CACHE
   LOGICAL, INTENT(IN), OPTIONAL :: USE_REFR_CACHE, ZERO_REFR_TAIL, CAS_1D, HAS_SHEAR, FULL_IS, DIFFR_ALL5
   INTEGER, INTENT(IN), OPTIONAL :: IS_REFR_MAX
   TYPE(diffraction_state_t), INTENT(IN), OPTIONAL :: DIFFR
   TYPE(system_matrix_t) :: SYSTEM_MATRIX
   INTEGER, INTENT(IN) :: IGP
   REAL, INTENT(IN) :: st_cos(MICMAX)
   INTEGER, INTENT(IN) :: st_kc(MICMAX), st_n
   REAL    SPCSIG(MSC)
   REAL    XCGRID(MXC,MYC),    YCGRID(MXC,MYC)

!     IX          Counter of gridpoints in x-direction
!     IY          Counter of gridpoints in y-direction
!     ICMAX       Maximum counter for the points of the molecul
!     MXC         Maximum counter of gridppoints in x-direction
!     MYC         Maximum counter of gridppoints in y-direction
!     MSC         Maximum counter of relative frequency
!     MDC         Maximum counter of directional distribution
!     KSX         Dummy variable to get the right sign in the
!                 numerical difference scheme in X-direction
!                 depending on the sweep direction, KSX = -1 or +1
!     KSY         Dummy variable to get the right sign in the
!                 numerical difference scheme in Y-direction
!                 depending on the sweep direction, KSY = -1 or +1
!     IDTOT,ISTOT Maximum range between the counters in directional
!                 space and frequency space respectively
!     IGP         Index of the present grid point in the computational
!                 grid
!     ST_KC       Index in the computational grid of each point of the
!                 stencil
!     ST_N        Number of points in the stencil
!
!
!     REALS:
!     ---------
!
!     DX,DY       Step size in x-direction and y-direction
!     DDX         Same as DX but with correct sign depending of the
!                 direction of the sweep
!     DDY         Same as DY but with correct sign depending of the
!                 direction of the sweep
!     ST_COS      Cosine of the latitude in each point of the stencil
!                 (used in spherical coordinates)
!
!     one and more dimensional arrays:
!     ---------------------------------
!
!     AC2       4D    Action density as function of D,S,X,Y at time T
!     CAD       3D    Wave transport velocity in spectral direction as
!                     function of (ID,IS,IC)
!     CAS       3D    Wave transport velocity in frequency-direction as
!                     as function of (ID,IS,IC)
!     CAX       3D    Wave transport velocity in X-dirction as function of
!                     (ID,IS,IC)
!     CAY       3D    Wave transport velocity in Y-dirction as function of
!                     (ID,IS,IC)
!
!     derived types:
!     ---------------------------------
!
!     SYSTEM_MATRIX   Matrix and right-hand side of the system in this grid
!                     point, each an array (ID,IS):
!                     IMATDA  Coefficients of main diagonal of matrix
!                     IMATLA  Coefficients of lower diagonal of matrix
!                     IMATUA  Coefficients of upper diagonal of matrix
!                     IMATRA  Coefficients of right hand side
!                     IMAT5L  coefficient of lower diagonal in presence of
!                             a current (see routine SWSIP)
!                     IMAT6U  coefficient of upper diagonal in presence of
!                             a current (see routine SWSIP)
!                     IMATDA and IMATRA already hold the source terms;
!                     the propagation terms are added here
!     WINDOW          Directional and frequency window of the sweep in this
!                     grid point: IDCMIN, IDCMAX per frequency, ISCMIN,
!                     ISCMAX per direction, IDDLOW and IDDTOP (minimum and
!                     maximum directional counter of the sweep taken over all
!                     frequencies) and ISSTOP (maximum frequency counter of
!                     the sweep)
!
!  7. Common blocks used
!
!
!  8. Subroutines used
!
!     STRSXY
!     SORDUP
!     SANDL
!     STRSSI
!     STRSSB
!     STRSD
!     SWFLXD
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
!     -------------------------------------------------------------------
!     *** transport in geographical space ***
!     Call STRSX to compute the propagation terms in X-direction
!     Call STRSY to compute the propagation terms in Y-direction
!     -------------------------------------------------------------------
!     *** transport in frequency space ***
!     If implicit scheme in frequency space then
!     ---
!       Call STRSSI  to compute the propagation terms in S-direction
!     ---
!     else if explicit scheme in frequency space and the energy near
!          the blocking point is removed from the spectrum then
!     ---
!       Call STRSSB to compute the propagation terms in S-direction
!     ---
!     endif
!     -------------------------------------------------------------------
!     IF no flux-limiting DO
!       Call STRSD to compute the propagation terms in directional domain
!     ELSE IF flux-limiting DO
!       Call SWFLXD
!     ---------------------------------------------------------
!     End of subroutine ACTION
!     ---------------------------------------------------------
!
!  13. Source text

   TYPE(spectral_window_t), INTENT(IN) :: WINDOW
   INTEGER  ID, IDC, IDDUM, IS, ISC
   INTEGER  SWPDIR, ITER, IX, IY, KSX, KSY

   LOGICAL           DYNDEP

   INTEGER :: KGRPNT(MXC,MYC)

   REAL  :: AC2(MDC,MSC,MCGRD)  ,AC1(MDC,MSC,MCGRD)
   REAL  :: CAX(MDC,MSC,MICMAX)  ,CAY(MDC,MSC,MICMAX)
   REAL  :: CAX1(MDC,MSC,MICMAX) ,CAY1(MDC,MSC,MICMAX)
   REAL  :: CGO(MSC,MICMAX), CGO1(MSC,MICMAX)
   REAL  :: UX1(MCGRD), UY1(MCGRD), UX2(MCGRD), UY2(MCGRD)
   REAL  :: CAS(MDC,MSC,MICMAX) ,CAD(MDC,MSC,MICMAX)
   REAL :: LEAKC1(MDC,MSC)
   REAL  :: RDX(MICMAX)         ,RDY(MICMAX)         , &
      OBREDF(MDC,MSC,2)   , &
      SPCDIR(MDC,6)
   REAL  :: TRAC0 (1:MDC,1:MSC,1:MTRNP)
   REAL  :: TRAC1 (1:MDC,1:MSC,1:MTRNP)

   LOGICAL  ANYBLK(MDC,MSC)     ,ANYBIN(MDC,MSC)

!     which parts of the budget ADDDIS reads (see BUDGET_USE)
   INTEGER :: NDISP
   LOGICAL :: WANT_GENR, WANT_REDS, WANT_TRAN, WANT_RADS
   LOGICAL :: OVERWRITE_D, OVERWRITE_S, DO_REFR_CACHE, DO_ZERO_TAIL
   LOGICAL :: DO_CAS_1D, DO_SHEAR, IS_FULL_IS
   INTEGER :: IS_REFR_HI

   INTEGER, SAVE :: IENT = 0

   IF (LTRACE) CALL STRACE (IENT,'ACTION')

!     Only ADDDIS reads the leak and the transport coefficients, and it
!     runs only when an output quantity asks for it (LADDS); the transport
!     coefficients it reads only for an output quantity that needs them or
!     for the radiation stress (see BUDGET_USE). Without such output they
!     are not cleared, which saves writing seven spectra at every point
!     visit. They then start from the zero that SWCOMP gives them after
!     allocating them, and hold sums over earlier points that nothing
!     reads, as the dissipation budget does (see SOURCE).

   WANT_TRAN = .FALSE.
   IF (BUDGET_AT(IGP)) THEN
      IF (.NOT.FULCIR .AND. IREFR.NE.0) CALL CLEAR_BUDGET(LEAKC1, SIZE(LEAKC1))

!     *** set all transport coeff at 0 ***

      CALL BUDGET_USE(NDISP, WANT_GENR, WANT_REDS, WANT_TRAN, WANT_RADS)
      IF (WANT_TRAN) THEN
         CALL CLEAR_BUDGET(TRAC0, SIZE(TRAC0))
         CALL CLEAR_BUDGET(TRAC1, SIZE(TRAC1))
      END IF
   END IF

!     *** set the coefficients in the arrays 0 ***
!
!     When STRSD or STRSSI overwrites every bin of the active sector
!     directly (zero current, exact sector, no budget output), skip
!     clearing the full (MDC, MSC) arrays beforehand.

   DO_CAS_1D = .FALSE.
   IF (PRESENT(CAS_1D)) DO_CAS_1D = CAS_1D
   DO_SHEAR = .FALSE.
   IF (PRESENT(HAS_SHEAR)) DO_SHEAR = HAS_SHEAR
   IS_FULL_IS = WINDOW%same_range
   IF (PRESENT(FULL_IS)) IS_FULL_IS = IS_FULL_IS .OR. FULL_IS

   OVERWRITE_D = IREFR.NE.0 .AND. PROPFL.EQ.0 .AND. FULCIR .AND. WINDOW%exact_sector .AND. &
      .NOT.WANT_TRAN .AND. .NOT.BUDGET_AT(IGP) .AND. MDC.LE.256 .AND. &
      (ICUR.EQ.0 .OR. IS_FULL_IS)
   OVERWRITE_S = (DYNDEP .OR. ICUR.EQ.1) .AND. ITFRE.NE.0 .AND. &
      INT(PNUMS(PNUMS_SCHEMEFR)).EQ.1 .AND. &
      ((ICUR.EQ.0 .AND. INT(PNUMS(PNUMS_LCSON)).NE.1) .OR. &
       (ICUR.EQ.1 .AND. IS_FULL_IS)) .AND. &
      WINDOW%exact_sector .AND. .NOT.WANT_TRAN .AND. .NOT.BUDGET_AT(IGP) .AND. &
      WINDOW%ISSTOP.EQ.MSC .AND. MSC.GE.2 .AND. WINDOW%IDCMIN(1).LE.WINDOW%IDCMAX(1)

   IF (IREFR.NE.0 .AND. .NOT.OVERWRITE_D) THEN
      CALL CLEAR_BUDGET(SYSTEM_MATRIX%imatla, SIZE(SYSTEM_MATRIX%imatla))
      CALL CLEAR_BUDGET(SYSTEM_MATRIX%imatua, SIZE(SYSTEM_MATRIX%imatua))
   END IF
   IF ((DYNDEP .OR. ICUR.EQ.1) .AND. ITFRE.NE.0 .AND. &
      INT(PNUMS(PNUMS_SCHEMEFR)).EQ.1 .AND. .NOT.OVERWRITE_S) THEN
      CALL CLEAR_BUDGET(SYSTEM_MATRIX%imat5l, SIZE(SYSTEM_MATRIX%imat5l))
      CALL CLEAR_BUDGET(SYSTEM_MATRIX%imat6u, SIZE(SYSTEM_MATRIX%imat6u))
   END IF

   IF (timing_enabled) CALL SWTSTA(140)
!
!     *** Call propagation module in X-Y space  ***
!
!     --- depending on PROPSL, call STRSXY or other scheme                33.10
   IF (PROPSL.EQ.3) THEN ! use S&L scheme
      CALL SANDL(WINDOW   ,CGO     ,CAX    , &
         CAY      ,AC2      ,AC1      ,SYSTEM_MATRIX%imatra  ,SYSTEM_MATRIX%imatda , &
         RDX      ,RDY      ,CAX1     ,CAY1    ,SPCDIR , &
         TRAC0    ,TRAC1    ,st_kc    ,st_cos, TESTFL, STORE_TRAN=WANT_TRAN, &
         CGO1=CGO1, UX1=UX1, UY1=UY1, UX2=UX2, UY2=UY2, USE_CACHE=USE_CACHE, USE_OLD_CACHE=USE_OLD_CACHE)
   ELSE IF (PROPSL.EQ.2) THEN ! use SORDUP scheme
      CALL SORDUP(WINDOW   ,CAX      , &
         CAY      ,AC2      ,SYSTEM_MATRIX%imatra   ,SYSTEM_MATRIX%imatda   , &
         RDX      ,RDY      ,TRAC0    ,TRAC1    ,st_kc,st_cos, TESTFL, STORE_TRAN=WANT_TRAN, &
         CGO=CGO, ECOS=SPCDIR(1,2), ESIN=SPCDIR(1,3), USE_CACHE=USE_CACHE, UX2=UX2, UY2=UY2, DIFFR=DIFFR)
   ELSE ! use BSBT scheme
      CALL STRSXY(WINDOW   ,CAX      , &
         CAY      ,AC2      ,AC1      ,SYSTEM_MATRIX%imatra   ,SYSTEM_MATRIX%imatda   , &
         RDX      ,RDY      , &
         OBREDF   ,TRAC0    ,TRAC1    ,st_kc    ,st_cos, TESTFL, STORE_TRAN=WANT_TRAN, &
         CGO=CGO, ECOS=SPCDIR(1,2), ESIN=SPCDIR(1,3), UX2=UX2, UY2=UY2, HAS_OBS=HAS_OBS, USE_CACHE=USE_CACHE, &
         DIFFR=DIFFR)

   END IF
   IF (timing_enabled) CALL SWTSTO(140)
!
!     *** test output ***

   IF ( TESTFL .AND. ITEST .GE. 120 ) THEN
      WRITE(PRINTF,"(' ACTION POINT  :',I5)") IGP
      WRITE(PRINTF,*)
      WRITE(PRINTF,*) ' matrix coefficients in action after strs(x-y)'
      WRITE(PRINTF,*)
      WRITE(PRINTF,*) &
         '   IS   ID    IMAT5L       IMATDA       IMAT6U    IMATRA    CAS'
      DO IDDUM = WINDOW%IDDLOW, WINDOW%IDDTOP
         ID = IDDUM
         IF (ID.LT.1) ID = ID + MDC
         IF (ID.GT.MDC) ID = ID - MDC
         IF (WINDOW%ISCMIN(ID).GT.0) THEN
            DO IS = WINDOW%ISCMIN(ID), WINDOW%ISCMAX(ID)
               WRITE(PRINTF,"(1X,2I4,4X,4E12.4,E10.2)") IS, ID, SYSTEM_MATRIX%imat5l(ID,IS),SYSTEM_MATRIX%imatda(ID,IS), &
                  SYSTEM_MATRIX%imat6u(ID,IS),SYSTEM_MATRIX%imatra(ID,IS),CAS(ID,IS,1)
            ENDDO
         ENDIF
      ENDDO
   END IF

   IF (timing_enabled) CALL SWTSTA(141)
   IF ( (DYNDEP .OR. ICUR.EQ.1) .AND. ITFRE.NE.0 ) THEN

!       *** call propagation module in S-direction ***

      IF ( INT(PNUMS(PNUMS_SCHEMEFR)) .EQ. 1 ) THEN

!         *** use implicit scheme for the integration in frequency ***
!         *** space (no a priori assumptions)                      ***

         CALL STRSSI (SPCSIG  , &
            CAS     ,SYSTEM_MATRIX%imat5l  ,SYSTEM_MATRIX%imatda  ,SYSTEM_MATRIX%imat6u  ,ANYBIN  , &
            SYSTEM_MATRIX%imatra  ,AC2     ,WINDOW  , &
            TRAC0   ,TRAC1   ,st_kc(1),st_n, TESTFL, STORE_TRAN=WANT_TRAN, OVERWRITE=OVERWRITE_S, &
            CAS_1D=DO_CAS_1D)

      ELSE IF ( INT(PNUMS(PNUMS_SCHEMEFR)) .EQ. 2 ) THEN

!         *** Explicit numerical scheme in frequency space    ***
!         *** based on flux transport of action across        ***
!         *** boundaries. Energy is removed from the spectrum ***
!         *** based on a CFL criterion                        ***

         CALL STRSSB (WINDOW  ,CAX     ,CAY     , &
            CAS     ,AC2     ,SPCSIG  ,SYSTEM_MATRIX%imatra  , &
            ANYBLK  ,RDX     ,RDY     ,TRAC0   ,st_kc(1),st_n, TESTFL)

      END IF
   END IF
   IF (timing_enabled) CALL SWTSTO(141)
!
!     *** call propagation module in D-direction ***
!
   IF (timing_enabled) CALL SWTSTA(142)
   IF ( IREFR.NE.0 ) THEN
      DO_REFR_CACHE = .FALSE.
      IF (PRESENT(USE_REFR_CACHE)) DO_REFR_CACHE = USE_REFR_CACHE
!     When the sweep cache skipped SPROSD and DSPHER, assemble the
!     refraction matrix directly from swp_refr up to IS_REFR_HI; higher
!     frequencies have zero refraction and are solved diagonally in SOLMAT
!     (with off-diagonals cleared when SWSIP or balance-residual tracking is on).
      IF ( PROPFL.EQ.0 .AND. DO_REFR_CACHE .AND. OVERWRITE_D ) THEN
         IS_REFR_HI = MSC
         IF (PRESENT(IS_REFR_MAX)) IS_REFR_HI = IS_REFR_MAX
         DO_ZERO_TAIL = .FALSE.
         IF (PRESENT(ZERO_REFR_TAIL)) DO_ZERO_TAIL = ZERO_REFR_TAIL
         IF (ICUR.EQ.1) THEN
            CALL STRSD_CACHED (DDIR, WINDOW, &
               SYSTEM_MATRIX%imatla, SYSTEM_MATRIX%imatda, SYSTEM_MATRIX%imatua, &
               SYSTEM_MATRIX%imatra, AC2, SPCDIR(1,2), SPCDIR(1,3), RDX, RDY, &
               KSX, KSY, st_kc(1), IS_REFR_HI, DO_ZERO_TAIL, &
               COSCOS=SPCDIR(1,4), SINCOS=SPCDIR(1,5), SINSIN=SPCDIR(1,6), &
               UX2=UX2, UY2=UY2, HAS_SHEAR=DO_SHEAR)
         ELSE
            CALL STRSD_CACHED (DDIR, WINDOW, &
               SYSTEM_MATRIX%imatla, SYSTEM_MATRIX%imatda, SYSTEM_MATRIX%imatua, &
               SYSTEM_MATRIX%imatra, AC2, SPCDIR(1,2), SPCDIR(1,3), RDX, RDY, &
               KSX, KSY, st_kc(1), IS_REFR_HI, DO_ZERO_TAIL, DIFFR=DIFFR, DIFFR_ALL5=DIFFR_ALL5)
         END IF
      ELSE IF ( PROPFL.EQ.0 ) THEN
         CALL STRSD (DDIR    ,WINDOW  , &
            CAD     ,SYSTEM_MATRIX%imatla  ,SYSTEM_MATRIX%imatda  ,SYSTEM_MATRIX%imatua  , &
            SYSTEM_MATRIX%imatra  ,AC2     , &
            ANYBIN  ,LEAKC1  ,TRAC0   ,TRAC1   ,st_kc(1),st_n, TESTFL, STORE_TRAN=WANT_TRAN, &
            OVERWRITE=OVERWRITE_D)
      ELSE IF ( PROPFL.EQ.1 ) THEN
         CALL SWFLXD (CAD, SYSTEM_MATRIX%imatla, SYSTEM_MATRIX%imatda, SYSTEM_MATRIX%imatua, SYSTEM_MATRIX%imatra, &
            AC2, DDIR, ANYBIN, LEAKC1, WINDOW, &
            st_kc(1), st_n, TESTFL)
      END IF
   END IF
   IF (timing_enabled) CALL SWTSTO(142)
!
!     *** test; remove on vector computer ***

   IF ( TESTFL .AND. ITEST .GE. 70 ) THEN
      WRITE(PRINTF,*) ' *** Values at end of subroutine action ***'
      WRITE (PRINTF,"(' ACTION: POINT MCGRD MSC MDC   : ',4I5)") IGP, MCGRD, MSC, MDC
      WRITE (PRINTF,"(' ACTION: IDLW IDTP ISTOP : ',3I4)") WINDOW%IDDLOW, WINDOW%IDDTOP, WINDOW%ISSTOP
      WRITE (PRINTF,"(' ACTION:RDX(1) RDX(2) RDY(1) RDY(2) : ',4E12.4)") RDX(1), RDX(2), RDY(1), RDY(2)
      IF (ITEST.GE.210) THEN
         DO IS = 1, MSC
            WRITE(PRINTF,"(' ACTION: SPCSIG IDCMIN IDCMAX     : ',F8.4,2I6)") SPCSIG(IS),WINDOW%IDCMIN(IS),WINDOW%IDCMAX(IS)
         ENDDO
         DO IS = 1, MSC
            WRITE(PRINTF,*) 'IS ',IS
            DO ID = 1, MDC
               WRITE(PRINTF,"(' ACTION: ID CAX CAY CAS CAD AC2:',I3,5E12.4)") ID, CAX(ID,IS,1), CAY(ID,IS,1), &
                  CAS(ID,IS,1), CAD(ID,IS,1), AC2(ID,IS,IGP)
            ENDDO
         ENDDO
      ENDIF
      WRITE(PRINTF,*) ' *** end of subr ACTION *** '
   END IF
!     End of subroutine ACTION
   RETURN
end subroutine ACTION
!****************************************************************

SUBROUTINE SINTGRL(SPCDIR, KWAVE, AC2, DEP2, POINT_INTEGRALS, RDX, RDY, AC2TOT, QB, TMBOT, BOTLV, &
      GAMBR, SWPDIR, URMSTOP, WINDOW, TRIADS, SIGPOW, WCAP_WORKSPACE, IGP, KGRD2, KGRD3, IXCG, IYCG, &
      TESTFL, HAS_ACTION_SUM, OLD_SPECTRUM)

!****************************************************************

   USE swan_service_interfaces, ONLY: STRACE
   USE swan_nonlinear_interactions, ONLY: PEREXC, SWBIDW
   USE swan_dissipation, ONLY: BRKPAR, FRABRE
   USE swan_diagnostics_level
   USE swan_io_units
   USE swan_stencil, ONLY: MICMAX
   USE m_propcache, ONLY: prop_sinh2, prop_tanh2, bottom_motion_factors
   USE swan_physics_selection
   USE swan_numerics
   USE swan_physical_settings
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
!     40.02: IJsbrand Haagsma
!     40.08: Erick Rogers
!     40.13: Nico Booij
!     40.16: IJsbrand Haagsma
!     40.22: John Cazes and Tim Campbell
!     40.41: Marcel Zijlema
!     40.51: Marcel Zijlema
!     41.38: James Salmon
!     41.96: Marcel Zijlema
!     41.97: Marcel Zijlema
!
!  1. Updates
!
!     40.02, Jan. 00: New, based on the old SDISPA subroutine
!     40.02, Oct. 00: KWAVE removed in call BRKPAR
!     40.13, Aug. 01: reduction of spectrum not for Mode Noupdate
!     40.22, Sep. 01: Changed array definitions to use the parameter      40.22
!                     MICMAX instead of ICMAX.                            40.22
!     40.22, Sep. 01: Changed allocated arrays to static arrays to fix    40.22
!                     OpenMP problems with arrays allocated in parallel   40.22
!                     regions.                                            40.22
!     40.22, Oct. 01: PSURF(2) is no longer used as a variable
!     40.16, Dec. 01: Implemented limiter switches
!     40.08, Mar. 03: Dimensioning of RDX, RDX changed to be consistent   40.08
!                     with other subroutines
!     40.41, Oct. 04: common blocks replaced by modules, include files removed
!     40.51, Feb. 05: near bottom wave period added
!     41.38, Apr. 12: extension to nkd scaling
!     41.96, Aug. 22: store BKD-computed breaker index (e.g. for output)
!     41.97, Sep. 22: add alternative biphase formulations
!
!  2. Purpose
!
!     To compute several integrals used in SWAN and some general parameters
!
!  3. Method
!
!     The total energy ETOT is calculate as the following integral
!
!     ETOT = Integrate [ AC2(theta,sigma) sigma dsigma dtheta ]
!
!     To avoid too high dissipation by breaking, ETOT is maximised by a maximum
!     total energy EMAX based on the maximum wave height HM:
!
!     HM    = PSURF(2) * depth
!
!                      2
!     EMAX  = 0.25 * HM
!
!     When EMAX > ETOT, then the action density AC2 is reduced by EMAX/ETOT
!
!     In the physicaly unrealistic case that ETOT <= 0, the integrals and other parameters
!     get values that represent a steady sea-state with wind close to zero.
!
!     The following integrals are calculated:
!
!                                                       2
!     AB2   = Integrate [ (AC2(theta,sigma) sigma / Sinh [ K(sigma) depth ]) dsigma dtheta ]
!
!     ACTOT = Integrate [ AC2(theta,sigma) dsigma dtheta ]
!
!     EDRKTOT=Integrate [ (AC2(theta,sigma) sigma / Sqrt [ K(sigma) ]) dsigma dtheta ]
!
!     EKTOT = Integrate [ AC2(theta,sigma) K(sigma) sigma dsigma dtheta ]
!
!                                               2
!     ETOT1 = Integrate [ AC2(theta,sigma) sigma dsigma dtheta ]
!
!                                               3
!     ETOT2 = Integrate [ AC2(theta,sigma) sigma dsigma dtheta ]
!
!                                               5
!     ETOT4 = Integrate [ AC2(theta,sigma) sigma dsigma dtheta ]
!
!                                                3      2
!     UB2   = Integrate [ (AC2(theta,sigma) sigma / Sinh [ K(sigma) depth ]) dsigma dtheta ]
!
!     For reasons of ??, in the calculation of UB2, AB2, ETOTM2, ETOTM4, the high frequency
!     tail is ignored.
!
!     Based on these integrals the following parameters are calculated:
!
!     ABRBOT  = Sqrt [ 2 AB2 ]
!     HS      = 4 Sqrt [ ETOT ]
!                               2
!     KM_WAM  = (ETOT / EDRKTOT)
!     QB      : computed in the subroutine FRABRE
!     SIGM01  = ETOT1 / ETOT
!     SIGM_10 = ETOT  / ACTOT
!     UBOT    = Sqrt [ UB2 ]             NOTE: THIS IS THE ROOT MEAN SQUARE OF THE ORBITAL MOTION NEAR THE BOTTOM!!!
!     TMBOT   = 2 PI Sqrt [ AB2 / UB2 ]
!
!  4. Argument variables
!
!     AC2   : Action density as function of ID, IS, IX and IY
!     AC2TOT: Total action density per gridpoint
!     BOTLV : Bottom depth
!     DEP2  : Water depth
!     GAMBR : breaker parameter as function of IX and IY
!     IGP   : index of the grid point in the computational grid
!     IXCG  : x-index of the grid point
!     IYCG  : y-index of the grid point
!     KGRD2 : index in the computational grid of the neighbouring point
!             in x-direction (second point of the stencil)
!     KGRD3 : index in the computational grid of the neighbouring point
!             in y-direction (third point of the stencil)
!     KWAVE : Wavenumber
!     POINT_INTEGRALS: wave parameters of the grid point, computed here:
!             near bottom excursion (ABRBOT), total wave energy density
!             (ETOT), maximum wave height (HM), significant wave height
!             (HS), mean average wavenumber according to the
!             WAM-formulation (KMESPC), mean frequency according to first
!             order moment (SMEBRK), number of directional partitions
!             (KTETA), fraction of breaking waves at current grid-point
!             (QBLOC), and as function of IX and IY the near bottom
!             velocity (UBOT), the Ursell number (URSELL) and the
!             biphase (BIPHAS)
!     QB    : Fraction of breaking waves
!     SIGPOW: powers 1 to 6 of the relative frequencies
!     SWPDIR: Number of current sweep direction                           40.16
!     TMBOT : near bottom wave period                                     40.51
!     TRIADS: data of the triad interactions; with the biphase of De Wit
!             (2022) the biphase of the grid point is stored here before
!             it is spatially averaged
!     WCAP_WORKSPACE: mean wave parameters of the grid point used by the
!             whitecapping (total action, moments of the energy density,
!             mean wavenumbers and mean frequencies), computed here
!     WINDOW: spectral window of the grid point; only passed on to BRKPAR

!     TESTFL : whether the grid point is a test point
   LOGICAL, INTENT(IN) :: TESTFL
   LOGICAL, INTENT(IN), OPTIONAL :: HAS_ACTION_SUM
!     NEED_UB : whether something reads the orbital motion near the bottom
   LOGICAL :: NEED_UB, REUSE_ACTION_SUM
   TYPE(point_integrals_t) :: POINT_INTEGRALS
   TYPE(spectral_window_t) :: WINDOW
   INTEGER, INTENT(IN) :: IGP, KGRD2, KGRD3, IXCG, IYCG
   TYPE(triad_state_t), INTENT(INOUT) :: TRIADS
   REAL, INTENT(IN) :: SIGPOW(:,:)
   TYPE(wcap_workspace_t), INTENT(INOUT), TARGET :: WCAP_WORKSPACE
!     the columns of WCAP_WORKSPACE%integral_terms, see below
   REAL, POINTER, CONTIGUOUS :: ETOT_DSIG(:), ACTOT_DSIG(:), ETOT_DSHKD2_DSIG(:), ETOT_DRK_DSIG(:), &
      ETOT_SIG2_DSIG(:), ETOT_K_DSIG(:), ETOT_SIG_DSIG(:), ETOT_SIG2_DSHKD2_DSIG(:), &
      ETOT_SIG2_DTHKD2_DSIG(:), ETOT_SIG4_DSIG(:), SINH_K_X_DEP_2(:), TANH_K_X_DEP_2(:), ETOT_SIG_2_DSIG(:)
   INTEGER, INTENT(IN)  :: SWPDIR

   REAL, INTENT(IN)     :: DEP2(MCGRD), BOTLV(MCGRD)
   REAL, INTENT(INOUT)  :: GAMBR(MCGRD)
!     Changed ICMAX to MICMAX, since MICMAX doesn't vary over gridpoint   40.22
   REAL, INTENT(IN)     :: KWAVE(MSC,MICMAX)
!  RDX/RDY assumed-size: SINTGRL only forwards them; the unstructured caller
!  passes a 2-element array and the callees read RDX(1:2). See swanser.
   REAL, INTENT(IN)     :: RDX(*), RDY(*)
   REAL, INTENT(IN)     :: SPCDIR(MDC,6)

   REAL, INTENT(IN OUT) :: AC2(MDC,MSC,MCGRD)
!     When requested, save the point's spectrum after any breaking cap.
   REAL, INTENT(OUT), OPTIONAL :: OLD_SPECTRUM(MDC,MSC)
   REAL, INTENT(IN OUT) :: QB(MCGRD)
   REAL, INTENT(IN OUT) :: URMSTOP(MCGRD)
   REAL, INTENT(IN OUT) :: TMBOT(MCGRD)

   REAL, INTENT(OUT) :: AC2TOT

!  6. Local variables
!
!     IENT  : Number of entries in this subroutine
!     IS    : Counter for the relative frequency band

   INTEGER, SAVE :: IENT = 0

!     Breaker index that switches surf breaking off for one point. HM = BRCOEF
!     * DEP2 then exceeds any attainable wave height, which is the same intent
!     as the HM = 100 of the branch below that disables breaking altogether.
!     Encoding "no breaking" as BRCOEF = 0 gives HM = 0 instead, which does the
!     exact opposite. Not through FRABRE -- that returns QB = 0 for HM = 0 --
!     but through SSURF: BB = 8*ETOT/(KTETA*HM**2) becomes infinite, and its
!     BB >= 1 branch sets WS = (PSURF(1)/PI)*FMEAN, the saturated dissipation.
   REAL, PARAMETER :: SURF_OFF_BREAKER_INDEX = 100.

!     AB2                : Sum of E_DSHKD2_DS_DD
!     ACTOT_DSIG         : Integration term for calculating ACTOT
!     BIPH               : parameterized biphase of the spectrum
!     EDRKTOT_SWELL      : Swell-part of EDRKTOT
!     EMAX               : Maximum energy according calculated HM
!     ETOT_DRK_DSIG      : Integration term for calculating EDRKTOT
!     ETOT_K_DSIG        : Integration term for calculating EKTOT
!     ETOT_DSHKD2_DSIG   : Integration term for calculating AB2
!     ETOT_DSIG          : Integration term for calculating ETOT
!     ETOT_SIG_DSIG      : Integration term for calculating ETOT1
!     ETOT_SIG2_DSIG     : Integration term for calculating ETOT2
!     ETOT_SIG2_DSHKD2_DSIG: Integration term for calculating UB2
!     ETOT_SIG4_DSIG     : Integration term for calculating ETOT4
!     ETOT_SIG_2_DSIG    : Integration term for calculating ETOT_2
!     ETOT_2             : (negative) second moment of the energy density
!     FRINT_X_DDIR       : FRINTF * DDIR
!     SINH_K_X_DEP_2     : SINH(KWAVE*DEP2)**2
!     UB2                : Sum of ETOT_SIG2_DSHKD2_DSIG
!     WH                 : fraction of breaking waves

   REAL              :: AB2, EMAX, UB2, ACT_MSC
   REAL              :: WH
   REAL              :: BIPH
   REAL              :: FRINTF_X_DDIR
   REAL              :: BRCOEF ! variable breaking coefficient (calc. in BRKPAR)
   REAL              :: UT2
   REAL              :: DELL ! delta l for estimating biphase

!     9. STRUCTURE
!
!   ----------------------------------------------------------
!   Determine ETOT
!   If energy level is too large compared with depth
!   Then reduce action densities
!   ------------------------------------------------------
!   For all spectral frequencies do
!       determine wavenumber K and K*depth
!       For every spectral direction do
!           add AC2 to sum of action densities
!       --------------------------------------------------
!       add contributions to various moments of energy density
!   ---------------------------------------------------------
!   add tail contributions
!   determine average frequency and wavenumber
!   ----------------------------------------------------------
!   If B&J surf breaking is used
!   Then call FRABRE to compute fraction of breaking waves
!   ----------------------------------------------------------
!   determine orbital motion near the bottom
!   ----------------------------------------------------------
!
! 13. Source text:

!     Each thread visits many points with the same number of frequencies.
!     Keep the integrands in its workspace to avoid allocating them at
!     every visit. All columns are filled before they are used.
   IF (ALLOCATED(WCAP_WORKSPACE%integral_terms)) THEN
      IF (SIZE(WCAP_WORKSPACE%integral_terms,1).NE.MSC) DEALLOCATE(WCAP_WORKSPACE%integral_terms)
   END IF
   IF (.NOT.ALLOCATED(WCAP_WORKSPACE%integral_terms)) ALLOCATE(WCAP_WORKSPACE%integral_terms(MSC,13))

!     The columns of the integrands are named by pointers, not in the
!     ASSOCIATE below: ifx 2026.2 gives the associate names of these array
!     sections a wrong lower bound, and the program then fails in SINTGRL.
   ETOT_DSIG              => WCAP_WORKSPACE%integral_terms(:,1)
   ACTOT_DSIG             => WCAP_WORKSPACE%integral_terms(:,2)
   ETOT_DSHKD2_DSIG       => WCAP_WORKSPACE%integral_terms(:,3)
   ETOT_DRK_DSIG          => WCAP_WORKSPACE%integral_terms(:,4)
   ETOT_SIG2_DSIG         => WCAP_WORKSPACE%integral_terms(:,5)
   ETOT_K_DSIG            => WCAP_WORKSPACE%integral_terms(:,6)
   ETOT_SIG_DSIG          => WCAP_WORKSPACE%integral_terms(:,7)
   ETOT_SIG2_DSHKD2_DSIG  => WCAP_WORKSPACE%integral_terms(:,8)
   ETOT_SIG2_DTHKD2_DSIG  => WCAP_WORKSPACE%integral_terms(:,9)
   ETOT_SIG4_DSIG         => WCAP_WORKSPACE%integral_terms(:,10)
   SINH_K_X_DEP_2         => WCAP_WORKSPACE%integral_terms(:,11)
   TANH_K_X_DEP_2         => WCAP_WORKSPACE%integral_terms(:,12)
   ETOT_SIG_2_DSIG        => WCAP_WORKSPACE%integral_terms(:,13)

   ASSOCIATE(ACTOT => WCAP_WORKSPACE%total_action, &
      EDRKTOT => WCAP_WORKSPACE%energy_over_root_wavenumber, &
      EKTOT => WCAP_WORKSPACE%energy_times_wavenumber, &
      ETOT1 => WCAP_WORKSPACE%first_energy_moment, &
      ETOT2 => WCAP_WORKSPACE%second_energy_moment, &
      ETOT4 => WCAP_WORKSPACE%fourth_energy_moment, &
      KM_WAM => WCAP_WORKSPACE%mean_wavenumber_wam, &
      KM01 => WCAP_WORKSPACE%mean_wavenumber_01, &
      SIGM_WAM => WCAP_WORKSPACE%mean_frequency_wam, &
      SIGM_10 => WCAP_WORKSPACE%mean_frequency_10, &
      SIGM01 => WCAP_WORKSPACE%mean_frequency_01)

      IF (LTRACE) CALL STRACE (IENT,'SINTGRL')

!     --- initialisation

      CALL WCAP_WORKSPACE%BEGIN_POINT()

      POINT_INTEGRALS%hs      = 0.
      POINT_INTEGRALS%hm      = 0.1

      QB(IGP)   = 0.
      POINT_INTEGRALS%abrbot         = 0.001
      POINT_INTEGRALS%ubot(IGP) = 0.
      URMSTOP(IGP) = 0.
      TMBOT(IGP)= 0.

!     --- calculate total spectral energy

      FRINTF_X_DDIR = FRINTF * DDIR
      REUSE_ACTION_SUM = .FALSE.
      IF (PRESENT(HAS_ACTION_SUM)) REUSE_ACTION_SUM = HAS_ACTION_SUM
!     ACTOT_DSIG first holds the action density summed over the
!     directions. When WINDP1_SWELL_FAST already accumulated that exact
!     8-partial-sum vector during its IDRAG=3 pass over AC2, reuse it
!     directly instead of scanning AC2 a second time.
      BLOCK
         INTEGER :: IS, ID, ID8
         REAL :: ACTION_SUM, PART(8), BINS(8)

         IF (REUSE_ACTION_SUM) THEN
            IF (PRESENT(OLD_SPECTRUM)) OLD_SPECTRUM = AC2(:,:,IGP)
            !$OMP SIMD
            DO IS = 1, MSC
               ETOT_DSIG(IS) = ACTOT_DSIG(IS) * SIGPOW(IS,2) * FRINTF_X_DDIR
            END DO
         ELSE IF (PRESENT(OLD_SPECTRUM)) THEN
!           Use the same eight partial sums while saving each group of bins.
            ID8 = 8 * (MDC / 8)
            DO IS = 1, MSC
               PART = 0.
               DO ID = 1, ID8, 8
                  BINS = AC2(ID:ID+7,IS,IGP)
                  OLD_SPECTRUM(ID:ID+7,IS) = BINS
                  PART = PART + BINS
               END DO
               DO ID = ID8 + 1, MDC
                  OLD_SPECTRUM(ID,IS) = AC2(ID,IS,IGP)
                  PART(ID-ID8) = PART(ID-ID8) + OLD_SPECTRUM(ID,IS)
               END DO
               ACTION_SUM = ((PART(1) + PART(5)) + (PART(2) + PART(6))) + &
                  ((PART(3) + PART(7)) + (PART(4) + PART(8)))
               ACTOT_DSIG(IS) = ACTION_SUM
               ETOT_DSIG(IS) = ACTION_SUM * SIGPOW(IS,2) * FRINTF_X_DDIR
            END DO
         ELSE
!           One sum over the directions per frequency, in eight partial sums:
!           the directions are contiguous in AC2, and an ordered scalar sum
!           waits for every addition before the next can start. The order of
!           the additions is written out here, not left to a SIMD reduction,
!           so that serial, OpenMP and MPI builds give the same sum.
            ID8 = 8 * (MDC / 8)
            DO IS = 1, MSC
               PART = 0.
               DO ID = 1, ID8, 8
                  PART = PART + AC2(ID:ID+7,IS,IGP)
               END DO
               DO ID = ID8 + 1, MDC
                  PART(ID-ID8) = PART(ID-ID8) + AC2(ID,IS,IGP)
               END DO
               ACTION_SUM = ((PART(1) + PART(5)) + (PART(2) + PART(6))) + &
                  ((PART(3) + PART(7)) + (PART(4) + PART(8)))
               ACTOT_DSIG(IS) = ACTION_SUM
               ETOT_DSIG(IS) = ACTION_SUM * SIGPOW(IS,2) * FRINTF_X_DDIR
            END DO
         END IF
      END BLOCK
      POINT_INTEGRALS%etot          = SUM(ETOT_DSIG)

!     --- add high frequency tail

      POINT_INTEGRALS%etot = POINT_INTEGRALS%etot + ETOT_DSIG(MSC) * PWTAIL(6) / FRINTF

!     --- compute maximum energy based on maximum wave height

      EMAX = 0.25 * ( PSURF(2) * DEP2(IGP) )**2

!     --- reduce action density if necessary

      IF (ACUPDA .AND. POINT_INTEGRALS%etot .GT. EMAX .AND. ISURF .GE. 1 &
         .AND. IQCM .EQ. 0) THEN
         AC2(:,:,IGP) = MAX(0.,(EMAX/POINT_INTEGRALS%etot)*AC2(:,:,IGP))
         IF (PRESENT(OLD_SPECTRUM)) OLD_SPECTRUM = AC2(:,:,IGP)
         ACTOT_DSIG(:) = SUM(AC2(:,:,IGP),DIM=1)

         IF (TESTFL.AND.ITEST.GE.80) &
            WRITE (PRTEST,"(' energy is reduced in SINTGRL', 4(1x, e12.4))") DEP2(IGP), EMAX, POINT_INTEGRALS%etot

!        --- correct value for ETOT

         POINT_INTEGRALS%etot = EMAX

      ENDIF

      IF ( POINT_INTEGRALS%etot .GT. 0. ) THEN

!       --- calculate all other integrals in a single frequency pass

!       The orbital motion near the bottom (AB2, UB2) is read only by the
!       bottom friction of Collins, Madsen and the ripples (IBOT 2 and up),
!       by the output of UBOT, URMS and TMBOT (LBOTMO), and in a test
!       point; otherwise its two sums are left out (see NEED_UB below).
         NEED_UB = IBOT.GE.2 .OR. LBOTMO .OR. TESTFL
         IF (.NOT.(ALLOCATED(prop_sinh2) .AND. DEP2(IGP).GT.DEPMIN) .AND. &
            (NEED_UB .OR. IWCAP.EQ.8 .OR. MSC.GT.256)) THEN
            CALL bottom_motion_factors(MSC, KWAVE(:,1), DEP2(IGP), SINH_K_X_DEP_2, TANH_K_X_DEP_2)
         END IF
         BLOCK
            INTEGER :: IS_INT
            REAL :: ACT_IS, ETOT_IS, SIG2_IS, SH2_IS
            REAL :: S_ACT, S_E1, S_E2, S_E4, S_EDRK, S_EK, S_AB2, S_UB2
            REAL :: T_ACT(256), T_E1(256), T_E2(256), T_E4(256)
            REAL :: T_EDRK(256), T_EK(256), T_AB2(256), T_UB2(256)
            LOGICAL :: USE_PROP_CACHE, NEED_ST6_SWELL
            USE_PROP_CACHE = ALLOCATED(prop_sinh2) .AND. DEP2(IGP).GT.DEPMIN
            NEED_ST6_SWELL = IWCAP.EQ.8
            S_ACT  = 0.
            S_E1   = 0.
            S_E2   = 0.
            S_E4   = 0.
            S_EDRK = 0.
            S_EK   = 0.
            S_UB2  = 0.
            UT2    = 0.
            S_AB2  = 0.
            IF (.NOT.NEED_ST6_SWELL .AND. MSC.LE.256) THEN
               !$OMP SIMD PRIVATE(ACT_IS, ETOT_IS, SIG2_IS)
               DO IS_INT = 1, MSC
                  ACT_IS         = ACTOT_DSIG(IS_INT) * SIGPOW(IS_INT,1) * FRINTF_X_DDIR
                  ETOT_IS        = ETOT_DSIG(IS_INT)
                  SIG2_IS        = ACT_IS * SIGPOW(IS_INT,3)
                  T_ACT(IS_INT)  = ACT_IS
                  T_E1(IS_INT)   = ACT_IS * SIGPOW(IS_INT,2)
                  T_E2(IS_INT)   = SIG2_IS
                  T_E4(IS_INT)   = ACT_IS * SIGPOW(IS_INT,5)
                  T_EDRK(IS_INT) = ETOT_IS / SQRT(KWAVE(IS_INT,1))
                  T_EK(IS_INT)   = ETOT_IS * KWAVE(IS_INT,1)
               END DO
               DO IS_INT = 1, MSC
                  S_ACT  = S_ACT  + T_ACT(IS_INT)
                  S_E1   = S_E1   + T_E1(IS_INT)
                  S_E2   = S_E2   + T_E2(IS_INT)
                  S_E4   = S_E4   + T_E4(IS_INT)
                  S_EDRK = S_EDRK + T_EDRK(IS_INT)
                  S_EK   = S_EK   + T_EK(IS_INT)
               END DO
               IF (NEED_UB) THEN
                  IF (USE_PROP_CACHE) THEN
                     !$OMP SIMD
                     DO IS_INT = 1, MSC
                        T_AB2(IS_INT) = ETOT_DSIG(IS_INT) / prop_sinh2(IS_INT, IGP)
                        T_UB2(IS_INT) = T_E2(IS_INT) / prop_sinh2(IS_INT, IGP)
                     END DO
                  ELSE
                     !$OMP SIMD
                     DO IS_INT = 1, MSC
                        T_AB2(IS_INT) = ETOT_DSIG(IS_INT) / SINH_K_X_DEP_2(IS_INT)
                        T_UB2(IS_INT) = T_E2(IS_INT) / SINH_K_X_DEP_2(IS_INT)
                     END DO
                  END IF
                  DO IS_INT = 1, MSC
                     S_AB2 = S_AB2 + T_AB2(IS_INT)
                     S_UB2 = S_UB2 + T_UB2(IS_INT)
                  END DO
               END IF
            ELSE
               DO IS_INT = 1, MSC
                  ACT_IS  = ACTOT_DSIG(IS_INT) * SIGPOW(IS_INT,1) * FRINTF_X_DDIR
                  ETOT_IS = ETOT_DSIG(IS_INT)
                  SIG2_IS = ACT_IS * SIGPOW(IS_INT,3)
                  IF (USE_PROP_CACHE) THEN
                     SH2_IS = prop_sinh2(IS_INT, IGP)
                     IF (NEED_ST6_SWELL) UT2 = UT2 + SIG2_IS / prop_tanh2(IS_INT, IGP)
                  ELSE
                     SH2_IS = SINH_K_X_DEP_2(IS_INT)
                     IF (NEED_ST6_SWELL) UT2 = UT2 + SIG2_IS / TANH_K_X_DEP_2(IS_INT)
                  END IF
                  S_ACT   = S_ACT  + ACT_IS
                  S_E1    = S_E1   + ACT_IS * SIGPOW(IS_INT,2)
                  S_E2    = S_E2   + SIG2_IS
                  S_E4    = S_E4   + ACT_IS * SIGPOW(IS_INT,5)
                  S_EDRK  = S_EDRK + ETOT_IS / SQRT(KWAVE(IS_INT,1))
                  S_EK    = S_EK   + ETOT_IS * KWAVE(IS_INT,1)
                  S_AB2   = S_AB2  + ETOT_IS / SH2_IS
                  S_UB2   = S_UB2  + SIG2_IS / SH2_IS
               END DO
            END IF
            ACTOT   = S_ACT
            ETOT1   = S_E1
            ETOT2   = S_E2
            ETOT4   = S_E4
            EDRKTOT = S_EDRK
            EKTOT   = S_EK
            AB2     = S_AB2
            UB2     = S_UB2
!           Keep ACTOT_DSIG(1:MSC) as the raw directional action sums (after
!           any EMAX breaker rescaling above) by putting the scaled top-bin
!           value in ACT_MSC. SWCAP (IWCAP=7) reuses this array through
!           WCAP_WORKSPACE%integral_terms(:,2) instead of re-summing AC2.
            ACT_MSC = ACTOT_DSIG(MSC) * SIGPOW(MSC,1) * FRINTF_X_DDIR
         END BLOCK

!       --- add high frequency tails

         ACTOT       = ACTOT + PWTAIL(5) * ACT_MSC / FRINTF
         ETOT1       = ETOT1 + PWTAIL(7) * ETOT_DSIG(MSC) * &
            SIGPOW(MSC,1) / FRINTF
         EDRKTOT     = EDRKTOT + PWTAIL(5) * ETOT_DSIG(MSC) / &
            (SQRT(KWAVE(MSC,1)) * FRINTF)
         EKTOT       = EKTOT + PWTAIL(8) * ETOT_DSIG(MSC) * &
            KWAVE(MSC,1) / FRINTF

!       --- calculate the mean frequencies SIGM01 and SIGM_10,
!           mean wavenumbers KM_WAM, KM01 and significant waveheight HS

         IF (ETOT1  .GT. 0.) SIGM01  = ETOT1 / POINT_INTEGRALS%etot
         IF (EKTOT  .GT. 0.) KM01    = EKTOT / POINT_INTEGRALS%etot
         IF (ACTOT  .GT. 0.) SIGM_10 = POINT_INTEGRALS%etot / ACTOT
         IF (EDRKTOT .GT. 0. ) THEN
            KM_WAM  = ( POINT_INTEGRALS%etot / EDRKTOT )**2
            SIGM_WAM = SQRT(GRAV*KM_WAM*TANH(KM_WAM*DEP2(IGP)))
         ENDIF
         IF ( POINT_INTEGRALS%etot .GT. 1.E-20 ) THEN
            POINT_INTEGRALS%hs       = 4. * SQRT (POINT_INTEGRALS%etot)
         END IF

!       --- calculate the orbital velocity UBOT, orbital excursion ABRBOT
!           and near bottom wave period TMBOT                             40.51

         IF ( UB2 .GT. 0.) POINT_INTEGRALS%ubot(IGP) = SQRT ( UB2 )
         IF ( AB2 .GT. 0.) POINT_INTEGRALS%abrbot = SQRT (2. *  AB2)
         IF ( UB2 .GT. 0. .AND. AB2 .GT. 0. ) &
            TMBOT(IGP) = PI2*SQRT(AB2/UB2)
         IF ( UT2 .GT. 0.) URMSTOP(IGP) = SQRT ( 2. * UT2 )

      ENDIF

!     --- calculate Ursell number and biphase                             41.97
!     --- update only for first encounter in a sweep                      40.16

      IF ( ITRIAD.GT.0 &
         .OR. ISURF.EQ.7 &
         ) THEN
         IF (( SWPDIR .EQ. 1) .OR. &
            ( SWPDIR .EQ. 2 .AND. IXCG .EQ. 1) .OR. &
            ( SWPDIR .EQ. 3 .AND. IYCG .EQ. 1) .OR. &
            ( SWPDIR .EQ. 4 .AND. &
            (IXCG.EQ.MXC .AND. IYCG.EQ.1) )) THEN
!          --- Ursell number
            POINT_INTEGRALS%ursell(IGP) = (GRAV*POINT_INTEGRALS%hs) / &
               (2.*SQRT(2.)*SIGM01**2*DEP2(IGP)**2)
!          --- biphase                                                    41.97
            IF ( IBIPH.EQ.1 ) THEN
!             Eldeberky (1996)                                            41.97
               POINT_INTEGRALS%biphas(IGP) = 0.5*PI * &
                  (TANH(PTRIAD(4)/POINT_INTEGRALS%ursell(IGP))-1.)
            ELSEIF ( IBIPH.EQ.2 ) THEN
!             Saprykina et al. (2017)                                     41.97
               CALL PEREXC ( DELL, DEP2, AC2, SIGPOW(:,1), RDX, RDY, &
                  BOTLV, IGP, KGRD2, KGRD3 )
               POINT_INTEGRALS%biphas(IGP) = 0.5*PI * (MIN(1.,DELL/PTRIAD(9)) - 1.)
            ELSEIF ( IBIPH.EQ.3 ) THEN
!             De Wit (2022)                                               41.97
               CALL SWBIDW ( BIPH, AC2, SIGPOW(:,1), RDX, RDY, BOTLV, &
                  SPCDIR(1,2), SPCDIR(1,3), IGP, KGRD2, KGRD3 )
!             --- scale biphase                                           41.97
               BIPH = SQRT(TANH(POINT_INTEGRALS%ursell(IGP))) * BIPH
!             --- in between -90 and 90 deg                               41.97
               TRIADS%biphase_unfiltered(IGP) = &
                  MIN(0.5*PI, MAX(-0.5*PI, BIPH))
!             note: this biphase will be spatially averaged at the        41.97
!                   start of next iteration (see routine SWCOMP)          41.97
            ENDIF
         ENDIF
      ELSE
         POINT_INTEGRALS%ursell(IGP) = 0.
         POINT_INTEGRALS%biphas(IGP) = 0.
      END IF

!     --- compute actual maximum wave height based on breaking model

      IF ( ISURF.GT.0 ) THEN
!        compute some parameters for breaker models
         CALL BRKPAR (BRCOEF, SPCDIR(1,2), SPCDIR(1,3), AC2, SIGPOW(:,1), DEP2, BOTLV, RDX, RDY, &
               KWAVE, WINDOW, SPCDIR(1,1), POINT_INTEGRALS%kteta, WCAP_WORKSPACE%mean_wavenumber_wam, IGP, KGRD2, KGRD3, TESTFL)

         IF (ISURF.EQ.6) THEN
!           in case of BKD store breaker index                            41.96
            IF (MODGAM) THEN
               IF (( SWPDIR .EQ. 1) .OR. &
                  ( SWPDIR .EQ. 2 .AND. IXCG .EQ. 1) .OR. &
                  ( SWPDIR .EQ. 3 .AND. IYCG .EQ. 1) .OR. &
                  ( SWPDIR .EQ. 4 .AND. &
                  (IXCG.EQ.MXC .AND. IYCG.EQ.1) )) THEN
                  GAMBR(IGP) = BRCOEF
               ENDIF
            ENDIF
            POINT_INTEGRALS%hm = GAMBR(IGP) * DEP2(IGP)

         ELSEIF ( ISURF.EQ.7 ) THEN
!           compute breaker index based on the asymmetry                  41.97
!           of breaking waves (Saprykina et al., 2017)                    41.97
            IF (( SWPDIR .EQ. 1) .OR. &
               ( SWPDIR .EQ. 2 .AND. IXCG .EQ. 1) .OR. &
               ( SWPDIR .EQ. 3 .AND. IYCG .EQ. 1) .OR. &
               ( SWPDIR .EQ. 4 .AND. &
               (IXCG.EQ.MXC .AND. IYCG.EQ.1) )) THEN
!              see also routine BRKPAR, which passes BRCOEF = -1 here when
!              the second harmonic carries less than 35% of the energy.
!
!              Saprykina et al. (2017) give the breaker index in two regimes.
!              Above that 35% share the waves spill, are nearly symmetric
!              about the vertical, and the index is the constant PSURF(4) =
!              0.6, which BRKPAR assigns directly. Below it the waves plunge
!              and the index RISES above that constant with the vertical
!              asymmetry, which the biphase measures. The index is therefore
!              bounded below by PSURF(4) over the whole model; it is never
!              small and never zero.
!
!              The biphase of both Eldeberky and Saprykina is non-positive by
!              construction, so this expression yields BRCOEF >= PSURF(4) and
!              reaches exactly PSURF(4), the spilling constant, at BIPH = 0.
!              Testing BIPH .LT. 0. rather than .LE. therefore cuts a
!              discontinuity into a continuous curve at its physically
!              meaningful endpoint. Three routes reach it. Eldeberky: 0.5*PI*
!              (TANH(URCRIT/UR)-1) underflows to exactly zero in single
!              precision once the Ursell number reaches 0.06992 or less for
!              the default URCRIT = PTRIAD(4) = 0.63 -- TANH saturates once
!              1 - TANH(x) falls under half an ulp of 1.0, i.e. once
!              x > 13*ln(2) = 9.0109, so UR <= 0.63/9.0109 = 0.0699152 --
!              so every point seaward of the shoaling zone lands on it, and
!              UR = 0 gives TANH(Inf) = 1 outright.
!              Saprykina: 0.5*PI*(MIN(1.,DELL/PTRIAD(9))-1.) is exactly zero
!              over the entire regime DELL >= PTRIAD(9), not merely at an edge.
               IF ( BRCOEF.LT.0. ) THEN
                  BIPH = POINT_INTEGRALS%biphas(IGP)
                  IF ( BIPH.LE.0. ) THEN
                     BRCOEF = PSURF(4) - 0.3 * PSURF(5) * BIPH
                  ELSE
!                    A positive biphase is outside the parameterisation --
!                    only De Wit's formulation produces one -- so switch surf
!                    breaking off for this point rather than extrapolate.
!                    Encoding that as BRCOEF = 0 would set HM = 0, which drives
!                    BB in SSURF to infinity and hence into its saturated
!                    branch: every wave breaks, the opposite of the intent.
                     BRCOEF = SURF_OFF_BREAKER_INDEX
                  ENDIF
               ENDIF
               GAMBR(IGP) = BRCOEF
            ENDIF
            POINT_INTEGRALS%hm = GAMBR(IGP) * DEP2(IGP)
         ELSE
            POINT_INTEGRALS%hm = BRCOEF * DEP2(IGP)
         ENDIF
      ELSE
!        breaking disabled, assign very high value to Hmax
         POINT_INTEGRALS%hm = 100.
!        and a directional spreading factor: BRKPAR sets it only when
!        breaking is on, but FRABRE below still divides by it, and an
!        undefined value gave a random fraction of breakers
         POINT_INTEGRALS%kteta = 1.
      ENDIF

!     --- calculate fraction of breakers

      IF ( POINT_INTEGRALS%etot .GT. 0. ) THEN

!       --- calculate Qb when BJ78 breaker is activated

         IF ( ISURF.NE.4 &
            ) THEN
            CALL FRABRE (POINT_INTEGRALS%hm, POINT_INTEGRALS%etot, QB(IGP), POINT_INTEGRALS%kteta, TESTFL)

!       --- calculate Qb when TG83 breaker is activated                   41.03

         ELSEIF (ISURF.EQ.4) THEN
            WH = (2.*SQRT(2.*POINT_INTEGRALS%etot)/POINT_INTEGRALS%hm)**PSURF(5)
            WH = MIN(1.,WH)
            QB(IGP) = WH
         ENDIF

      ENDIF

      POINT_INTEGRALS%qbloc = QB(IGP)

!     *** test output ***

      IF (TESTFL .AND. ITEST.GE.60) THEN
         WRITE(PRTEST, "(' SINTGRL: ETOT Hs Sigma K Aorb', 5(1X, E11.4))") POINT_INTEGRALS%etot, &
               POINT_INTEGRALS%hs, SIGM_10, KM_WAM, POINT_INTEGRALS%abrbot
      END IF

!     Set variables used outside the whitecapping scope

      AC2TOT = ACTOT
      POINT_INTEGRALS%kmespc = KM_WAM
      POINT_INTEGRALS%smebrk = SIGM01

   END ASSOCIATE
   RETURN

end subroutine SINTGRL

!****************************************************************

SUBROUTINE SOLPRE (AC2, AC2OLD, SYSTEM_MATRIX, WINDOW, ANYBIN, IDTOT, ISTOT, SPCSIG, IGP, TESTFL, &
      SECTOR_ONLY, SIP_NEXT, AC2OLD_READY)

!****************************************************************

   USE swan_service_interfaces, ONLY: STRACE
   USE swan_run_mode
   USE swan_physics_selection
   USE swan_numerics
   USE swan_computational_grid
   USE swan_spectral_grid
   USE swan_diagnostics_level
   USE swan_io_units
   USE M_PARALL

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
!     40.23: Marcel Zijlema
!     40.30: Marcel Zijlema
!     40.41: Marcel Zijlema
!
!  1. Updates
!
!     40.00, Feb. 99: New subroutine common tasks before solution of linear
!                     system (software moved from SOLBAND, SOLMAT and SOLMT1)
!     40.23, Aug. 02: implementation of under-relaxation technique
!     40.30, Mar. 03: correcting indices of test point with offsets MXF, MYF
!     40.41, Aug. 04: code optimized
!     40.41, Oct. 04: common blocks replaced by modules, include files removed
!
!  2. Purpose
!
!     Copy local spectrum to array AC2OLD before solving system,
!     apply under-relaxation approach in active bins, fill matrix
!     arrays for non-active bins and write test output
!
!  3. Method
!
!     ---
!
!  4. Argument variables
!
!        one and more dimensional arrays:
!        ---------------------------------
!        AC2       4D    Action density as function of D,S,X,Y and T
!        AC2OLD    2D    Values of action density at previous iteration
!        SPCSIG    1D    Relative frequencies in sigma-space
!
!        derived types:
!        ---------------------------------
!        SYSTEM_MATRIX   coefficients of the system of equations, each an
!                        array (ID,IS): diagonal (IMATDA), lower and upper
!                        diagonal (IMATLA, IMATUA), right hand side
!                        (IMATRA), and lower and upper diagonal for
!                        implicit calculation in frequency space (IMAT5L,
!                        IMAT6U)
!        WINDOW          directional and frequency window of the sweep:
!                        minimum and maximum directional counter per
!                        frequency (IDCMIN, IDCMAX) and the highest
!                        frequency counter of the sweep (ISSTOP)
!
!        IGP             index of the grid point in the computational grid

!     TESTFL : whether the grid point is a test point
   LOGICAL, INTENT(IN) :: TESTFL
   LOGICAL, INTENT(IN), OPTIONAL :: SECTOR_ONLY
!     SIP_NEXT : SWSIP solves the system next
   LOGICAL, INTENT(IN), OPTIONAL :: SIP_NEXT
!     AC2OLD_READY : SINTGRL has already saved the spectrum at this point
   LOGICAL, INTENT(IN), OPTIONAL :: AC2OLD_READY
   TYPE(system_matrix_t) :: SYSTEM_MATRIX
   TYPE(spectral_window_t) :: WINDOW
   INTEGER, INTENT(IN) :: IGP
   REAL :: AC2(MDC,MSC,MCGRD), AC2OLD(MDC,MSC), SPCSIG(MSC)

!        ANYBIN    2D    Logical array. if a certain bin is enclosed
!                        in a sweep then ANYBIN is TRUE . array is
!                        used to determine whether some coefficients
!                        in the array have to be changed

   LOGICAL  ANYBIN(MDC,MSC)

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
!
!     10. SOURCE
!
!************************************************************************

   INTEGER, SAVE :: IENT = 0
   INTEGER :: IS, ID, IDDUM, ID_MIN, ID_MAX, IDTOT, ISTOT
   LOGICAL :: COPY_SECTOR, NEED_OUTSIDE, DO_ALFA, SAVED
   REAL     ALFA

   IF (LTRACE) CALL STRACE (IENT,'SOLPRE')

   ALFA = PNUMS(PNUMS_ALFA)
   DO_ALFA = ALFA.GT.0. .AND. NSTATC.EQ.0

!     --- when ambient currents are involved or when the spectral space
!         is not a circular one (use SECTOR instead of CIRCLE in command
!         CGRID), some bins do not fall within the current sweep (in
!         particular, when SECTOR = 0 or 4 i.c. ICUR=1 or SECTOR = 4 i.c.
!         FULCIR=.FALSE., see routine SWPSEL for meaning of SECTOR). For
!         such bins, the corresponding rows in the matrix are reset such
!         that the solution AC2 does not change: the main diagonal is set
!         to 1, the off-diagonals are set to 0 and the righ-hand side is
!         set to AC2.

   NEED_OUTSIDE = .NOT.FULCIR
   IF (.NOT.NEED_OUTSIDE .AND. ICUR.EQ.1) THEN
      IF (.NOT.WINDOW%exact_sector .OR. WINDOW%ISSTOP.LT.MSC) THEN
         NEED_OUTSIDE = .TRUE.
      ELSE IF (.NOT.WINDOW%same_range) THEN
         DO IS = 1, MSC
            IF (WINDOW%IDCMIN(IS).NE.WINDOW%IDDLOW .OR. &
                WINDOW%IDCMAX(IS).NE.WINDOW%IDDTOP) THEN
               NEED_OUTSIDE = .TRUE.
               EXIT
            END IF
         END DO
      END IF
   END IF
!     SWSIP reads the matrix only inside the range of each frequency, and
!     PHILIM, HJLIM and ADDDIS only the active bins, which SOLPRE_OUTSIDE
!     leaves as they are. When the active bins are exactly those ranges,
!     the bins outside them need no equation before SWSIP. ACTION and
!     SwanTranspAc clear the matrix at the next point.
   IF (NEED_OUTSIDE .AND. PRESENT(SIP_NEXT)) THEN
      IF (SIP_NEXT .AND. WINDOW%exact_sector) NEED_OUTSIDE = .FALSE.
   END IF

   COPY_SECTOR = .FALSE.
   IF (PRESENT(SECTOR_ONLY)) COPY_SECTOR = SECTOR_ONLY .AND. .NOT.NEED_OUTSIDE

!     Apply under-relaxation and copy AC2OLD through explicit-shape views so
!     the inner direction loops vectorise without derived-type pointer overhead.
   SAVED = .FALSE.
   IF (PRESENT(AC2OLD_READY)) SAVED = AC2OLD_READY .AND. .NOT.DO_ALFA
   IF (.NOT.SAVED) CALL SOLPRE_ALFA_COPY(WINDOW, AC2(1,1,IGP), AC2OLD, SPCSIG, &
      SYSTEM_MATRIX%imatda, SYSTEM_MATRIX%imatra, ALFA, DO_ALFA, COPY_SECTOR)

   IF (NEED_OUTSIDE) THEN
      CALL SOLPRE_OUTSIDE (MDC*MSC, ANYBIN, AC2(1,1,IGP), SYSTEM_MATRIX%imatla, SYSTEM_MATRIX%imatda, &
         SYSTEM_MATRIX%imatua, SYSTEM_MATRIX%imatra, SYSTEM_MATRIX%imat5l, SYSTEM_MATRIX%imat6u)
   END IF

!     *** test output ***

   IF ( TESTFL .AND. ITEST .GE. 70 ) THEN
      WRITE (PRINTF,"(' SOLPRE: Matrix values for grid point:', I8)") IGP
      WRITE (PRINTF,"('  bin     diagonal     r.h.s.        ID-1        ID+1', '         IS-1         IS+1')")

      DO IS = 1, WINDOW%ISSTOP
         ID_MIN = WINDOW%IDCMIN(IS)
         ID_MAX = WINDOW%IDCMAX(IS)
         DO IDDUM = ID_MIN, ID_MAX
            ID = MOD(IDDUM-1 + MDC, MDC) + 1
            IF ( DYNDEP .OR. ICUR .EQ. 1 ) THEN
               WRITE(PRINTF,"(2I3,6(1X,E12.4))") ID, IS, SYSTEM_MATRIX%imatda(ID,IS), SYSTEM_MATRIX%imatra(ID,IS), &
                  SYSTEM_MATRIX%imatla(ID,IS), SYSTEM_MATRIX%imatua(ID,IS), SYSTEM_MATRIX%imat5l(ID,IS), SYSTEM_MATRIX%imat6u(ID,IS)
            ELSE
               WRITE(PRINTF,"(2I3,6(1X,E12.4))") ID, IS, SYSTEM_MATRIX%imatda(ID,IS), SYSTEM_MATRIX%imatra(ID,IS), &
                  SYSTEM_MATRIX%imatla(ID,IS), SYSTEM_MATRIX%imatua(ID,IS)
            ENDIF
         ENDDO
      ENDDO
   END IF

   RETURN
end subroutine SOLPRE

!****************************************************************

SUBROUTINE SOLMAT (WINDOW, AC2, SYSTEM_MATRIX, IGP, TESTFL, IS_REFR_MAX, NEG_MASK)

!****************************************************************

   USE, INTRINSIC :: ISO_FORTRAN_ENV, ONLY: INT64
   USE swan_service_interfaces, ONLY: STRACE
   USE swan_computational_grid
   USE swan_spectral_grid
   USE swan_diagnostics_level
   USE swan_io_units
   USE M_PARALL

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
!     40.30: Marcel Zijlema
!     40.41: Marcel Zijlema
!
!  1. Updates
!
!     30.72, Feb. 98: Introduced generic names XCGRID, YCGRID and SPCSIG for SWAN
!     40.00, Feb. 99: swcomm3 introduced
!     40.30, Mar. 03: correcting indices of test point with offsets MXF, MYF
!     40.41, Oct. 04: common blocks replaced by modules, include files removed
!
!  2. Purpose
!
!     SUBROUTINE to solve the linear system which is filled in the
!     subroutine ACTION. The solution give the values for the
!     wave action for every frequency and every direction.
!     The system is solved by means of the Thomas sweep algorithm
!     in the spectral direction only.
!
!  3. Method
!
!     Solver for tri-diagonal matrix:
!
!
!        / 2  3          \ /   \
!        | 1  2  3       | |   |
!        |    1  2  3    | | N | =  RHS
!        |       1  2  3 | |   |
!        \          1  2 / \   /
!
!
!     This method consists of forward and backward sweeps.
!
!  4. Argument variables
!
!
!     IX          Counter of gridpoints in x-direction
!     IY          Counter of gridpoints in y-direction
!     IS          Counter of relative frequency band
!     ID          Counter of directional distribution
!     J           Dummy counter
!     MXC         Maximum counter of gridppoints in x-direction
!     MYC         Maximum counter of gridppoints in y-direction
!     MSC         Maximum counter of relative frequency
!     MDC         Maximum counter of directional distribution
!
!     REALS:
!     ---------
!
!     SP          Dummy variable
!     TEMP        Dummy variable
!
!     one and more dimensional arrays:
!     ---------------------------------
!     AC2       4D    Action density as function of D,S,X,Y and T
!     IGP             index of the grid point in the computational grid
!     SYSTEM_MATRIX   coefficients of the system of equations, each an
!                     array (ID,IS): diagonal (IMATDA), lower and upper
!                     diagonal (IMATLA, IMATUA) and right hand side (IMATRA)
!     WINDOW          spectral window of the grid point: minimum and
!                     maximum direction counter per frequency (IDCMIN,
!                     IDCMAX)
!
!     TESTFL : whether the grid point is a test point
   LOGICAL, INTENT(IN) :: TESTFL
   TYPE(system_matrix_t) :: SYSTEM_MATRIX
   TYPE(spectral_window_t) :: WINDOW
   INTEGER, INTENT(IN) :: IGP
   INTEGER, INTENT(IN), OPTIONAL :: IS_REFR_MAX
!     NEG_MASK: bit IS-1 is set when frequency IS received a negative value
!               (0 when none did, -1 when MSC > 63 and some frequency did)
   INTEGER(INT64), INTENT(OUT), OPTIONAL :: NEG_MASK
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
!     -------------------------------------------------------------
!     For every D-direction within the sector do
!       Eliminate the lower diagonal
!     -------------------------------------------------------------
!     For every D-direction within the sector do
!       Solve the linear equation to get the wave action for every
!       direction (ID)
!     -------------------------------------------------------------
!     Set all the values in the arrays to zero:
!     IMATRA(MDC,MSC),IMATLA(MDC,MSC),IMATDA(MDC,MSC),IMATUA(MDC,MSC)
!     ------------------------------------------------------------
!
! 13. Source text

   INTEGER, SAVE :: IENT = 0

   REAL :: AC2(MDC,MSC,MCGRD)

   IF (LTRACE) CALL STRACE (IENT,'SOLMAT')

!     The arithmetic runs on explicit-shape views of the four coefficient
!     arrays. Through the pointer components of SYSTEM_MATRIX the elimination
!     took twice the instructions it did before the arguments were bundled.
   CALL SOLMAT_KERNEL (WINDOW, AC2, IGP, SYSTEM_MATRIX%imatla, SYSTEM_MATRIX%imatda, &
         SYSTEM_MATRIX%imatua, SYSTEM_MATRIX%imatra, TESTFL, IS_REFR_MAX=IS_REFR_MAX, &
         NEG_MASK=NEG_MASK)

   RETURN
end subroutine SOLMAT

SUBROUTINE SOLMAT_KERNEL (WINDOW, AC2, IGP, IMATLA, IMATDA, IMATUA, IMATRA, TESTFL, IS_REFR_MAX, NEG_MASK)
   USE, INTRINSIC :: ISO_FORTRAN_ENV, ONLY: INT64
   USE swan_computational_grid
   USE swan_spectral_grid
   USE swan_diagnostics_level
   USE swan_io_units
!     TESTFL : whether the grid point is a test point
   LOGICAL, INTENT(IN) :: TESTFL
   TYPE(spectral_window_t), INTENT(IN) :: WINDOW
   INTEGER, INTENT(IN) :: IGP
   INTEGER, INTENT(IN), OPTIONAL :: IS_REFR_MAX
!     NEG_MASK: bit IS-1 is set when frequency IS received a negative value
   INTEGER(INT64), INTENT(OUT), OPTIONAL :: NEG_MASK
   REAL :: AC2(MDC,MSC,MCGRD)
   REAL :: IMATLA(MDC,MSC), IMATDA(MDC,MSC), IMATUA(MDC,MSC), IMATRA(MDC,MSC)
   INTEGER  IS, ID, J, ID_MIN, ID_MAX, IDDUM, IDM1, IDP1, IS_TRI
   INTEGER  NSEG, ISEG, IDFIRST(2), IDLAST(2)
   REAL     SP, TEMP, XMIN, MIN_IS(MSC)
   INTEGER(INT64) :: MASK_L
   LOGICAL  SAME_RANGE, ANY_NEG

!     **** 17/JAN   IN MOD (  , ) ;   + MDC WAS ADDED ****

!     Without a current every frequency has the same range of directions
!     (see SWPSEL, cached in WINDOW%same_range, avoiding a per-call scan of
!     IDCMIN/IDCMAX). With IS in the inner loop the processor pipelines all
!     frequencies side by side; each system gets the same operations in the
!     same order as in the scalar loop below.
!     When the stationary refraction cache reports that frequencies above
!     IS_REFR_MAX have zero Ctheta (and thus zero IMATLA/IMATUA), those
!     frequencies decouple into a pure SIMD diagonal division.

   MASK_L = 0_INT64
   ANY_NEG = .FALSE.
   IS_TRI = MSC
   IF (PRESENT(IS_REFR_MAX)) IS_TRI = MIN(MAX(IS_REFR_MAX, 0), MSC)

   ID_MIN = WINDOW%IDCMIN(1)
   ID_MAX = WINDOW%IDCMAX(1)
   IF (WINDOW%same_range) THEN
      SAME_RANGE = .NOT.(ITEST .GE. 120 .AND. TESTFL)
   ELSE
      SAME_RANGE = .NOT.(ITEST .GE. 120 .AND. TESTFL)
      DO IS = 2, MSC
         IF (WINDOW%IDCMIN(IS).NE.ID_MIN .OR. WINDOW%IDCMAX(IS).NE.ID_MAX) THEN
            SAME_RANGE = .FALSE.
            EXIT
         END IF
      ENDDO
   END IF

   IF (SAME_RANGE) THEN

      IF (IS_TRI.GT.0) THEN
!       *** elimination of the lower diagonal ***

         ID = MOD(ID_MIN-1+MDC, MDC) + 1
         do IDDUM = (ID_MIN+1), ID_MAX
            IDM1 = ID
            ID   = ID + 1
            IF (ID.GT.MDC) ID = 1
            do IS = 1, IS_TRI
               SP   = IMATDA(IDM1,IS)
               TEMP = IMATLA(ID,IS) / MERGE(SIGN(1.E-20, SP), SP, ABS(SP).LE.1.E-20)
               IMATDA(ID,IS) = IMATDA(ID,IS) - TEMP * IMATUA(IDM1,IS)
               IMATRA(ID,IS) = IMATRA(ID,IS) - TEMP * IMATRA(IDM1,IS)
            end do
         end do

!       *** wave action for ID_MAX, then for the others ***

         ID   = MOD(ID_MAX-1+MDC, MDC) + 1
         do IS = 1, IS_TRI
            SP = IMATDA(ID,IS)
            TEMP = IMATRA(ID,IS) / MERGE(SIGN(1.E-20, SP), SP, ABS(SP).LE.1.E-20)
            AC2(ID,IS,IGP) = TEMP
            MIN_IS(IS) = MIN(0., TEMP)
         end do

         do J = 1, (ID_MAX-ID_MIN)
            IDP1 = ID
            ID   = ID - 1
            IF (ID.LT.1) ID = MDC
            do IS = 1, IS_TRI
               SP = IMATDA(ID,IS)
               TEMP = ( IMATRA(ID,IS) - IMATUA(ID,IS) * &
                  AC2(IDP1,IS,IGP) ) / MERGE(SIGN(1.E-20, SP), SP, ABS(SP).LE.1.E-20)
               AC2(ID,IS,IGP) = TEMP
               MIN_IS(IS) = MIN(MIN_IS(IS), TEMP)
            end do
         end do

         IF (MSC.LE.63) THEN
            DO IS = 1, IS_TRI
               IF (MIN_IS(IS).LT.0.) MASK_L = IBSET(MASK_L, IS - 1)
            END DO
         ELSE
            ANY_NEG = ANY_NEG .OR. ANY(MIN_IS(1:IS_TRI).LT.0.)
         END IF
      END IF

      IF (IS_TRI.LT.MSC) THEN
!        Frequencies above IS_TRI have zero refraction (IMATLA=IMATUA=0),
!        so every direction solves independently with a vector division
!        that matches the Thomas sweep bit for bit.
         IF (WINDOW%same_range) THEN
            NSEG = WINDOW%nseg
            IDFIRST = WINDOW%seg_first
            IDLAST = WINDOW%seg_last
         ELSE
            CALL direction_segments(ID_MIN, ID_MAX, NSEG, IDFIRST, IDLAST)
         END IF
         DO IS = IS_TRI + 1, MSC
            XMIN = 0.
            DO ISEG = 1, NSEG
               !$OMP SIMD PRIVATE(SP, TEMP) REDUCTION(MIN:XMIN)
               DO ID = IDFIRST(ISEG), IDLAST(ISEG)
                  SP = IMATDA(ID,IS)
                  TEMP = IMATRA(ID,IS) / MERGE(SIGN(1.E-20, SP), SP, ABS(SP).LE.1.E-20)
                  AC2(ID,IS,IGP) = TEMP
                  XMIN = MIN(XMIN, TEMP)
               END DO
            END DO
            IF (XMIN.LT.0.) THEN
               IF (MSC.LE.63) THEN
                  MASK_L = IBSET(MASK_L, IS - 1)
               ELSE
                  ANY_NEG = .TRUE.
               END IF
            END IF
         END DO
      END IF

   ELSE

      do IS = 1, MSC
         ID_MIN = WINDOW%IDCMIN(IS)
         ID_MAX = WINDOW%IDCMAX(IS)

!       *** elimination of the lower diagonal of the first matrix ***

!     ID and IDM1 follow IDDUM around the circle: one step up, and from
!     MDC back to 1. That gives the same counters as MOD for every IDDUM,
!     without a division for each bin.

         ID = MOD(ID_MIN-1+MDC, MDC) + 1
         do IDDUM = (ID_MIN+1), ID_MAX
            IDM1 = ID
            ID   = ID + 1
            IF (ID.GT.MDC) ID = 1
            SP   = IMATDA(IDM1,IS)
            TEMP = IMATLA(ID,IS) / MERGE(SIGN(1.E-20, SP), SP, ABS(SP).LE.1.E-20)
            IMATDA(ID,IS) = IMATDA(ID,IS) - TEMP * IMATUA(IDM1,IS)
            IMATRA(ID,IS) = IMATRA(ID,IS) - TEMP * IMATRA(IDM1,IS)
         end do

!       *** solving of the linear equations for the wave action ***
!
!       *** first for ID_MAX, then for the others ***

         ID   = MOD(ID_MAX-1+MDC, MDC) + 1
         SP = IMATDA(ID,IS)

!       *** wave action for ID_MAX ***

         TEMP = IMATRA(ID,IS) / MERGE(SIGN(1.E-20, SP), SP, ABS(SP).LE.1.E-20)
         AC2(ID,IS,IGP) = TEMP
         XMIN = MIN(0., TEMP)

         do J = 1, (ID_MAX-ID_MIN)
            IDP1 = ID
            ID   = ID - 1
            IF (ID.LT.1) ID = MDC
            SP = IMATDA(ID,IS)
            TEMP = ( IMATRA(ID,IS) - IMATUA(ID,IS) * &
               AC2(IDP1,IS,IGP) ) / MERGE(SIGN(1.E-20, SP), SP, ABS(SP).LE.1.E-20)
            AC2(ID,IS,IGP) = TEMP
            XMIN = MIN(XMIN, TEMP)

         end do

         IF (XMIN.LT.0.) THEN
            IF (MSC.LE.63) THEN
               MASK_L = IBSET(MASK_L, IS - 1)
            ELSE
               ANY_NEG = .TRUE.
            END IF
         END IF

         IF ( ITEST .GE. 120 .AND. TESTFL ) THEN
            WRITE(PRINTF,"(' SOLMAT: POINT ID_MIN ID_MAX :',3I5)") IGP,ID_MIN,ID_MAX
            do IDDUM = ID_MIN, ID_MAX
               ID = MOD(IDDUM-1+MDC, MDC) + 1
               WRITE (PRINTF,"(' IS ID AC2()         :',2I5,2X,E12.4)") IS,ID,AC2(ID,IS,IGP)
            end do
         END IF

      end do

   END IF

!     IMATRA and IMATDA are cleared at the start of the next point by
!     SOURCE, QCSOURCE or SwanTranspAc, so clearing them again here is
!     redundant.

   IF (PRESENT(NEG_MASK)) THEN
      IF (MSC.LE.63) THEN
         NEG_MASK = MASK_L
      ELSE
         NEG_MASK = MERGE(-1_INT64, 0_INT64, ANY_NEG)
      END IF
   END IF

   IF ( TESTFL .AND. ITEST.GE. 40 ) THEN
      WRITE (PRINTF,"(' SOLMAT: grid point:',I8)") IGP
      WRITE(PRINTF,*)
   END IF

!     End of the subroutine SOLMAT

end subroutine SOLMAT_KERNEL

!****************************************************************

SUBROUTINE SOLMT1 (WINDOW, AC2, SYSTEM_MATRIX, ANYBLK, IGP, TESTFL)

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
!  0. Authors
!
!     30.72: IJsbrand Haagsma
!     40.41: Marcel Zijlema
!
!  1. Updates
!
!     30.72, Feb. 98: Introduced generic names XCGRID, YCGRID and SPCSIG for SWAN
!     40.00, Feb. 99: swcomm3 introduced
!     40.41, Aug. 04: array SECTOR removed and some corrections if SECTOR=0
!     40.41, Oct. 04: common blocks replaced by modules, include files removed
!
!  2. Purpose
!
!     subroutine to solve the linear system which is filled in the
!     subroutines ACTION and SOURCE. The solution give the values
!     for the wave action for every frequency and every direction.
!     Ambient currents are involved and the propagation term in           40.41
!     frequency space is discretized explicitly.                          40.41
!     The system is solved by means of the Thomas sweep algorithm
!     in the spectral direction only.
!
!  3. Method
!
!     Solver for tridiagonal matrix with a possible coefficient
!     at the bottom left position and top right position due
!     to periodicity in theta-space:
!
!
!        / 2  3        1 \ /   \
!        | 1  2  3       | |   |
!        |    1  2  3    | | N | =  RHS
!        |       1  2  3 | |   |
!        \ 3        1  2 / \   /
!
!
!     This method consists of forward and backward sweeps.
!
!  4. Argument variables
!
!
!        IX          Counter of gridpoints in x-direction
!        IY          Counter of gridpoints in y-direction
!        IS          Counter of relative frequency band
!        ID          Counter of directional distribution
!        J           Dummy counter
!        MXC         Maximum counter of gridppoints in x-direction
!        MYC         Maximum counter of gridppoints in y-direction
!        MSC         Maximum counter of relative frequency
!        MDC         Maximum counter of directional distribution
!
!        REALS:
!        ---------
!
!        SP          Dummy variable
!        TEMP        Dummy variable
!
!        one and more dimensional arrays:
!        ---------------------------------
!        AC2       4D    Action density as function of D,S,X,Y and T
!        IGP             index of the grid point in the computational grid
!        SYSTEM_MATRIX   coefficients of the system of equations, each an
!                        array (ID,IS): diagonal (IMATDA), lower and upper
!                        diagonal (IMATLA, IMATUA) and right hand side
!                        (IMATRA)
!        WINDOW          spectral window of the grid point: minimum and
!                        maximum direction counter per frequency (IDCMIN,
!                        IDCMAX), the minimum and maximum direction counter
!                        of the sweep over all frequencies (IDDLOW, IDDTOP)
!                        and the highest frequency that is propagated
!                        (ISSTOP)
!        ICOLU2    1D    In presence of a current the spectral direction can
!                        be circular and closed. Matrix coefficients appear in
!                        the top right and bottom left corner of the matrix
!                        After pivoting --> coefficients are stored in ICOLU2
!                        space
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
!   -------------------------------------------------------------
!   For every D-direction within the sector do
!     Eliminate the lower diagonal
!   -------------------------------------------------------------
!   For every D-direction within the sector do
!     Solve the linear equation to get the wave action for every
!     direction (ID)
!   -------------------------------------------------------------
!   Set all the values in the arrays to zero:
!   IMATRA(MDC,MSC),IMATLA(MDC,MSC),IMATDA(MDC,MSC),IMATUA(MDC,MSC)
!   ------------------------------------------------------------
!   End of SOLMT1
!   ------------------------------------------------------------
!
!     10. SOURCE
!
!************************************************************************

!     TESTFL : whether the grid point is a test point
   LOGICAL, INTENT(IN) :: TESTFL
   TYPE(system_matrix_t) :: SYSTEM_MATRIX

   TYPE(spectral_window_t) :: WINDOW

   INTEGER, INTENT(IN) :: IGP
   INTEGER, SAVE :: IENT = 0
   INTEGER  IS, ID, J, IDDUM, IIDM, IIDP
   INTEGER :: IDLOW, IDTOP

   REAL     SP     ,TEMP   ,CORMAT ,TEMP1

   REAL :: AC2(MDC,MSC,MCGRD), ICOLU2(MDC)

   LOGICAL  ANYBLK(MDC,MSC)

   IF (LTRACE) CALL STRACE (IENT,'SOLMT1')

!     *** since explicit scheme is used and when CFL exceeds CFL max ***
!     *** then bin should not be propagated within the current sweep ***

   DO IS = 1, WINDOW%ISSTOP
      DO IDDUM = WINDOW%IDDLOW, WINDOW%IDDTOP
         ID = IDDUM
         IF (ID.LT.1) ID = ID + MDC
         IF (ID.GT.MDC) ID = ID - MDC
         IF ( ANYBLK(ID,IS) ) THEN
            SYSTEM_MATRIX%imatla(ID,IS) = 0.
            SYSTEM_MATRIX%imatda(ID,IS) = 1.
            SYSTEM_MATRIX%imatua(ID,IS) = 0.
            SYSTEM_MATRIX%imatra(ID,IS) = 0.
         END IF
      ENDDO
   ENDDO

!     *** start process of elimination ***

   do IS = 1, MSC

!         *** set values in auxiliary array for last ***
!         *** column equal zero                      ***

      DO ID = 1, MDC
         ICOLU2(ID) = 0.
      ENDDO

      IF ( WINDOW%IDCMIN(IS).LE.WINDOW%IDCMAX(IS) ) THEN
         IDLOW = WINDOW%IDCMIN(IS)
         IDTOP = WINDOW%IDCMAX(IS)
      ELSE
         IDLOW = 1
         IDTOP = MDC
      END IF

!         *** set values in coefficients in left bottom element ***
!         *** and right top element. Situation only occurs if   ***
!         *** the matrix is solved for all directions           ***

      IF ( IDLOW .EQ. 1  .AND.  IDTOP .EQ. MDC ) THEN
         CORMAT    = SYSTEM_MATRIX%imatua(MDC,IS)
         ICOLU2(1) = SYSTEM_MATRIX%imatla(1,IS)
      ELSE
         CORMAT    = 0.
         ICOLU2(1) = 0.
      END IF

!         *** elimination of the lower diagonal of the first matrix ***

      do IDDUM = (IDLOW+1 ), IDTOP
         ID = MOD ( IDDUM - 1 + MDC , MDC ) + 1
         IIDM = MOD ( IDDUM - 2 + MDC , MDC ) + 1
         SP = SYSTEM_MATRIX%imatda(IIDM,IS)
         IF ( ABS(SP) .LE. 1.E-20 ) THEN
            TEMP = SYSTEM_MATRIX%imatla(ID,IS) / SIGN( 1.E-20 , SP)
            TEMP1 = CORMAT / SIGN(1.E-20 , SP)
         ELSE
            TEMP = SYSTEM_MATRIX%imatla(ID,IS) / SP
            TEMP1 = CORMAT / SP
         END IF
         SYSTEM_MATRIX%imatda(ID,IS)  = SYSTEM_MATRIX%imatda(ID,IS)  - TEMP * SYSTEM_MATRIX%imatua(IIDM,IS)
         SYSTEM_MATRIX%imatra(ID,IS)  = SYSTEM_MATRIX%imatra(ID,IS)  - TEMP * SYSTEM_MATRIX%imatra(IIDM,IS)
         SYSTEM_MATRIX%imatra(IDTOP,IS) = SYSTEM_MATRIX%imatra(IDTOP,IS) - TEMP1 * &
            SYSTEM_MATRIX%imatra(IIDM,IS)
         CORMAT = 0. - TEMP1 * SYSTEM_MATRIX%imatua(IIDM,IS)

         IF ( IDDUM .LT. (IDTOP-1) ) THEN
            ICOLU2(ID) =  - TEMP * ICOLU2(IIDM)
         ELSE
            SYSTEM_MATRIX%imatua(ID,IS) = SYSTEM_MATRIX%imatua(ID,IS) - TEMP * ICOLU2(IIDM)
         END IF
         IF ( IDDUM .LT. IDTOP ) THEN
            SYSTEM_MATRIX%imatda(IDTOP,IS) = SYSTEM_MATRIX%imatda(IDTOP,IS) - TEMP1 * &
               ICOLU2(IIDM)
         ELSE
            SYSTEM_MATRIX%imatda(IDTOP,IS) = SYSTEM_MATRIX%imatda(IDTOP,IS) - TEMP1 * &
               SYSTEM_MATRIX%imatua(IIDM,IS)
         END IF

      end do

!         *** solving of the linear equations for the wave action ***
!
!         *** first for IDTOP, then for the others ***

      SP = SYSTEM_MATRIX%imatda(IDTOP,IS)
      IF ( ABS(SP) .LE. 1.E-20 ) THEN
         TEMP = SIGN (1.E-20 , SP)
      ELSE
         TEMP = SP
      END IF

!         *** wave action for IDCMAX ***

      AC2(IDTOP,IS,IGP) = SYSTEM_MATRIX%imatra(IDTOP,IS) / TEMP

      do J = 1, (IDTOP-IDLOW)
         IDDUM = IDTOP - J
         ID = MOD ( IDDUM - 1 + MDC , MDC ) + 1
         IIDP = MOD ( IDDUM + MDC , MDC ) + 1
         SP = SYSTEM_MATRIX%imatda(ID,IS)
         IF ( ABS(SP) .LE. 1.E-20 ) THEN
            TEMP = SIGN (1.E-20 , SP)
         ELSE
            TEMP = SP
         END IF
         AC2(ID,IS,IGP) = ( SYSTEM_MATRIX%imatra(ID,IS) - SYSTEM_MATRIX%imatua(ID,IS) * &
            AC2(IIDP,IS,IGP) - ICOLU2(ID)  * &
            AC2(IDTOP,IS,IGP) ) / TEMP
      end do

!         *** extended info for SOLMT1 ***

      IF ( ITEST .GE. 13 .AND. TESTFL ) THEN
         WRITE(PRINTF,*) 'SOLMT1'
         WRITE(PRINTF,*) ' matrix coefficients after pivoting '
         WRITE(PRINTF,*)
         WRITE(PRINTF,*) &
            'ID IDDUM IMATLA      IMATDA      IMATUA     ICOLU2    IMATRA'
         do IDDUM = IDLOW, IDTOP
            ID = MOD ( IDDUM - 1 + MDC , MDC ) + 1
            WRITE(PRINTF,"(2I3,5E12.4)") ID, IDDUM,SYSTEM_MATRIX%imatla(ID,IS),SYSTEM_MATRIX%imatda(ID,IS), &
               SYSTEM_MATRIX%imatua(ID,IS),ICOLU2(ID),SYSTEM_MATRIX%imatra(ID,IS)
         end do
         WRITE(PRINTF,*)
         do IDDUM = IDLOW, IDTOP
            ID = MOD ( IDDUM - 1 + MDC , MDC ) + 1
            WRITE (PRINTF,"(' IS ID and resolved vector  :',2I5,2X,E12.4)") IS,ID,AC2(ID,IS,IGP)
         end do
         WRITE(PRINTF,*)
      END IF
   end do

!     *** set all the coefficients in the arrays 0 ***

   DO IS = 1, MSC
      DO ID = 1, MDC
         SYSTEM_MATRIX%imatra(ID,IS) = 0.
         SYSTEM_MATRIX%imatda(ID,IS) = 0.
         ICOLU2(ID)    = 0.
      ENDDO
   ENDDO

!     End of the subroutine SOLMT1

   RETURN
end subroutine SOLMT1

!****************************************************************

SUBROUTINE SOURCE (ITER, IX, IY, SWPDIR, KWAVE, SPCSIG, ECOS, ESIN, AC2, DEP2, IMATDA, IMATRA, &
      POINT_INTEGRALS, UFRIC, UX2, UY2, WINDOW, TEST_OUTPUT, THETAW, GROWW, ALIMW, DIA_WORKSPACE, &
      MEMNL4, CGO, SPCDIR, ANYWND, DMW, FBD, MEMBRG, CAS, QTL1, QTL2, MEMSINA, MEMSINB, &
      SOURCE_BUDGET, XIS, FRCOEF, IT, NPLA2, TURBV2, MUDL2, AICE2, HICE2, ANYBIN, REFLSO, URMSTOP, &
      TRIADS, SNL4, SPECTRAL_POWERS, WCAP_WORKSPACE, IGP, st_kc, st_n, TESTFL, IPTST, RDFSIN, &
      HAS_REFL)

!****************************************************************

   USE swan_service_interfaces, ONLY: MSGERR, STRACE
   USE swan_nonlinear_interactions, ONLY: FILNL3, RANGE4, SWDCTA, SWDNCTA, SWFTIM, SWINTFXNL, SWLTA, &
         SWSNL1, SWSNL2, SWSNL3, SWSNL4, SWSNL8
   USE swan_dissipation, ONLY: SBOT, SICE, SMUD, SSURF, STURBV, SVEG, SWCAP, SWCAP8
   USE swan_wind_source, ONLY: WNDPAR, SWIND0, SWIND3, SWIND4, SWIND5
   USE swan_diagnostics_level
   USE swan_io_units
   USE swan_computational_grid_kind
   USE swan_input_grids
   USE swan_stencil, ONLY: MICMAX
   USE swan_physics_selection
   USE swan_numerics
   USE swan_propagation, ONLY: BUDGET_USE
   USE swan_physical_settings
   USE swan_computational_grid
   USE swan_spectral_grid
   USE SdsBabanin
   USE SwanBraggScat

   IMPLICIT NONE(TYPE, EXTERNAL)

!  Stencil addresses and width passed explicitly by both solvers.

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
!  0. Authors
!
!     30.72: IJsbrand Haagsma
!     30.81: Annette Kieftenburg
!     30.82: IJsbrand Haagsma
!     32.06: Roeland Ris
!     40.02: IJsbrand Haagsma
!     40.03: Nico Booij
!     40.12: IJsbrand Haagsma
!     40.17: IJsbrand Haagsma
!     40.22: John Cazes and Tim Campbell
!     40.23: Marcel Zijlema
!     40.35: Nico Booij
!     40.41: Andre van der Westhuysen
!     40.41: Marcel Zijlema
!     40.55: Marcel Zijlema
!     40.59: Erick Rogers
!     40.61: Marcel Zijlema
!     40.85: Marcel Zijlema
!     41.75: Erick Rogers
!     41.80: Dirk Rijnsdorp and Ad Reniers
!
!  1. Updates
!
!     20.72, Jan. 96: Common introduced
!     30.72, Feb. 98: Introduced generic names XCGRID, YCGRID and SPCSIG for SWAN
!     30.82, Oct. 98: Updated description several variables
!     32.06, June 99: Updated argument list of WNDPAR
!     30.81, Sep. 99: Updated argument list of SSURF
!     40.03, Apr. 00: array Ursell added in argument list
!     40.02, Sep. 00: Replaced SWCAP1-5 by SWCAP
!     40.02, Oct. 00: References to CDRAGP and TAUWP removed
!     40.12, Nov. 00: Added WCAP to dissipation output (bug fix 40.11 A)
!     40.22, Sep. 01: Removed WAREA array.                                40.22
!     40.22, Sep. 01: Changed array definitions to use the parameter      40.22
!                     MICMAX instead of ICMAX.                            40.22
!     40.17, Dec. 01: Implemented Multiple DIA                            40.17
!     40.23, Aug. 02: Print of CPU times added
!     40.23, Aug. 02: Parameter list of SWSNL2 and FILNL3 changed
!     40.35, Jun. 04: add turbulent viscosity model
!     40.41, May  04: Implementation of XNL (WRT) interface
!     40.41, Aug. 04: contribution due to reflection added to right-hand
!                     side of the system of equations
!     40.41, Oct. 04: common blocks replaced by modules, include files removed
!     40.55, Dec. 05: introducing vegetation model
!     40.59, Aug. 07: introducing fluid mud-induced dissipation model
!     40.61, Sep. 06: introduction of all separate dissipation coefficients
!                     for output purposes
!     40.85, Aug. 08: add generation and redistribition for output purposes
!     41.75, Jan. 19: add dissipation by sea ice
!     41.80, Sep. 21: adding Bragg scattering
!
!  2. Purpose
!
!     to compute the source terms, i.e., bottom friction,
!     wave breaking, wind input, white capping and non linear
!     wave wave interactions
!
!  3. Method
!
!     ---
!
!  4. Argument variables
!
! i   ECOS  : =SPCDIR(*,2); cosine of spectral directions
! i   ESIN  : =SPCDIR(*,3); sine of spectral directions
! i   SPCDIR: (*,1); spectral directions (radians)                        30.82
!             (*,2); cosine of spectral directions                        30.82
!             (*,3); sine of spectral directions                          30.82
!             (*,4); cosine^2 of spectral directions                      30.82
!             (*,5); cosine*sine of spectral directions                   30.82
!             (*,6); sine^2 of spectral directions                        30.82
! i   SPCSIG: Relative frequencies in computational domain in sigma-space
! i/o POINT_INTEGRALS: wave and wind parameters of the grid point, mostly
!             computed before by SINTGRL and WINDP1: among them the near
!             bottom excursion amplitude (ABRBOT), the total energy density
!             (ETOT), the maximum wave height (HM), the mean average
!             wavenumber and frequency over full spectrum (KMESPC, SMESPC),
!             the fraction of breaking waves (QBLOC), and as function of IX
!             and IY the absolute orbital velocity (UBOT) and, for the
!             Janssen (1989,1990) wind input, the friction velocity (USTAR)
!             and roughness length (ZELEN) at previous iteration, which are
!             updated here; with first or second generation wind the total
!             energy of the wind sea spectrum (ETOTW) is computed here
! i   WINDOW: spectral window of the grid point: the direction range per
!             frequency (IDCMIN, IDCMAX), the direction ranges of the sweep
!             (IDDLOW, IDDTOP) and of the wind (IDWMIN, IDWMAX), and the
!             max frequency that is propagated within a sweep (ISSTOP)
! o   TEST_OUTPUT: values of the separate source terms in the test points
!             (PLWNDS, PLWNDD, PLWCAP, ..., PLTRI)
! i/o DIA_WORKSPACE: scratch and coefficient tables of the DIA quadruplet
!             interactions (scratch of this thread)
! o   SOURCE_BUDGET: explicit and implicit parts of the dissipation,
!             generation and redistribution of each bin, meant for output
!             (DISSC0, DISSC1, GENC0, GENC1, REDC0, REDC1)
! i   TRIADS: frequency- and depth-dependent data of the triad interactions
! i   SNL4:   precomputed tables of the quadruplet interactions
! i   SPECTRAL_POWERS: powers 1 to 6 of the relative frequencies
! i/o WCAP_WORKSPACE: mean wave parameters of the grid point used by the
!             whitecapping, computed by SINTGRL (scratch of this thread)
! i   IGP:    index of the grid point in the computational grid
! i   ST_KC:  index in the computational grid of each point of the stencil
! i   ST_N:   number of points in the stencil

!     TESTFL : whether the grid point is a test point
!     IPTST  : sequence number of that test point
!     RDFSIN : reduction factor per frequency for the ST6 wind input of
!              the thread that calls; SWIND_DBYB computes it
   LOGICAL, INTENT(IN) :: TESTFL
   LOGICAL, INTENT(IN), OPTIONAL :: HAS_REFL
   INTEGER, INTENT(IN) :: IPTST
   REAL, INTENT(INOUT) :: RDFSIN(MSC+100)
   TYPE(point_integrals_t) :: POINT_INTEGRALS
   TYPE(test_output_t) :: TEST_OUTPUT
   TYPE(source_budget_t) :: SOURCE_BUDGET
   TYPE(spectral_window_t) :: WINDOW
   INTEGER, INTENT(IN) :: IGP
   INTEGER, INTENT(IN) :: st_kc(MICMAX), st_n
   TYPE(triad_state_t), INTENT(IN) :: TRIADS
   TYPE(snl4_tables_t), INTENT(IN) :: SNL4
   TYPE(spectral_powers_t), INTENT(IN) :: SPECTRAL_POWERS
   TYPE(wcap_workspace_t), INTENT(INOUT) :: WCAP_WORKSPACE
   TYPE(dia_workspace_t), INTENT(INOUT) :: DIA_WORKSPACE
   REAL    ECOS(MDC)
   REAL    ESIN(MDC)
   REAL    SPCDIR(MDC,6)
   REAL    SPCSIG(MSC)

!     INTEGERS:
!     --------------------------------------------------------------
!     IS       Counter of relative frequency band
!     IBOT     Indicator for bottom friction
!     ICUR     Indicator for current
!     ISURF    Indicator for wave breaking
!     ITRIAD   Indicator for nonlinear triad interactions
!     IQUAD    Indicator for nonlinear quadruplet interactions
!     IWCAP    Indicator for wave capping
!     IWIND    Indicator for which wind generation model is used
!     ICMAX    Maximum array size for the points of the molecul
!     MSC      Maximum counter of relative frequency in
!              computational model
!     MDC      Maximum counter of directional distribution in
!              computational model (2PI / DDIR + 1)
!     MTC      Maximum counter of the time, i.e.:
!              (total time in proto type) / (time step)
!     MBOT     Maximum array size for PBOT
!     MSURF    Maximum array size for PSSURF
!     MTRIAD   Maximum array size for PTRIAD
!     MWCAP    Maximum array size for PWCAP
!     MWIND    Maximum array size for PWIND
!
!     REALS:
!     --------
!
!     DS          Width of frequency band (is not constant because
!                 of the logharitmic distribution of the frequency
!                 direction of the sweep (+1. OR -1. ) no input
!     GRAV        Gravitational acceleration
!     EMAX        Maximum energy according to the depth and the
!                 breaker parameter
!     GRAV        Gravitational acceleration
!
!     one and more dimensional arrays:
!     ---------------------------------
!
!     AC2       4D    (Nonstationary case) action density as function
!                     of D,S,X,Y at time T+DT
!     DEP2      2D    (Nonstationary case) depth as function of X and Y
!                     at time T+DIT
!     ECOS      1D    Represent the values of cos(d) of each spectral
!                     direction
!     ESIN      1D    Represent the values of sin(d) of each spectral
!                     direction
!     ALIMW     1D    Maximum energy by wind growth.
!     IMATDA    2D    coefficients of main diagonal
!     IMATRA    2D    right-hand side
!     KWAVE     2D    wavenumber as function of the relative frequency S
!                     and position IC(ix,iy)
!     PBOT      1D    Coefficient for the bottom friction models
!     PSURF     1D    Coefficient for the wave breaking model
!     PTRIAD    1D    Coefficient for the triad interaction model
!     PWCAP     1D    Coefficient for the white capping model
!     PWIND     1D    Coefficient for the wind growth model
!     UX2       2D    (Nonstationary case) X-component of current velocity
!                     in (X,Y) at time T+DIT
!     UY2       2D    (Nonstationary case) Y-component of current velocity
!                     in (X,Y) at time T+DIT
!
!     Coefficients for the arrays:
!     -----------------------------
!                         default
!                         value:
!
!     PBOT(1)   = CFC      0.005    (Putnam and Collins equation)
!     PBOT(2)   = CFW      0.01     (Putnam and Collins equation)
!     PBOT(3)   = GAMJNS   0.038    (Jonswap formulation)
!     note: this lower friction value combined with second order polynomial wind drag
!     PBOT(4)   = MF      -0.08     (Madsen et al. equation)
!     PBOT(5)   = KN       0.05     (Madsen et al. bottom roughness)
!
!     PSURF(1)  = ALFA     1.0      (Battjes & Janssen, 1978)
!     PSURF(2)  = GAMMA    0.73     (breaking criterium)
!
!     PWCAP(1)  = ALFAWC   2.36e-5  (Emperical coefficient)
!     PWCAP(2)  = ALFAPM   3.02E-3  (Alpha of Pierson Moskowitz frequency)
!     PWCAP(3)  = CFJANS   4.5
!     PWCAP(4)  = DELTA    0.5
!     PWCAP(5)  = CFLHIG   1.
!     PWCAP(6)  = GAMBTJ   0.88     (Steepness limited wave breaking )
!
!     PWIND(1)  = CF10     188.0    (second generation wind growth model)
!     PWIND(2)  = CF20     0.59     (second generation wind growth model)
!     PWIND(3)  = CF30     0.12     (second generation wind growth model)
!     PWIND(4)  = CF40     250.0    (second generation wind growth model)
!     PWIND(5)  = CF50     0.0023   (second generation wind growth model)
!     PWIND(6)  = CF60    -0.2233   (second generation wind growth model)
!     PWIND(7)  = CF70     0.       (second generation wind growth model)
!     PWIND(8)  = CF80    -0.56     (second generation wind growth model)
!     PWIND(9)  = RHOAW    0.00125  (density air / density water)
!     PWIND(10) = EDMLPM   0.0036   (limit energy Pierson Moskowitz)
!     PWIND(11) = CDRAG    0.0012   (drag coefficient)
!     PWIND(12) = UMIN     1.0      (minimum wind velocity)
!     PWIND(13) = PMLM     0.13     (  )
!
!     arrays for Janssen (`89)
!     -----------
!     PWIND(14) 1D    alfa (which is tuned at 0.01)
!     PWIND(15) 1D    Kappa ( 0.41)
!     PWIND(16) 1D    Rho air (1.28)
!     PWIND(17) 1D    Rho water (1025)
!
!  6. Local variables
!
!     IT    : Number of the time-step                                     40.17
!
!     IQERR : Error indicator for SWINTFXNL interface                     40.41
   INTEGER IQERR

   INTEGER, SAVE :: IENT = 0
   INTEGER           :: ID, IDIA, IS, IT

!     local copies of the interaction coefficients of one quadruplet
!     of the MDIA; the dummy arguments must not be written to here,
!     since they may be shared between threads
   INTEGER           :: WWINT4(24)
   INTEGER           :: WWINTL(24)
   REAL              :: WWAWG4(8)
   REAL              :: DAL14, DAL24, DAL34

!  7. Common blocks used
!
!     8. REMARKS
!
!   On setting the AICELOC and HICELOC variables:
!    * PICE(1) and PICE(2) are read in together, but their usage depends
!       on value of VARAICE, VARHICE:
!    * PICE(1) will be used for AICELOC *only* if VARAICE is false.
!    * PICE(2) will be used for HICELOC *only* if VARHICE is false.
!    * We check for case of IICE>6 as a reminder to update this subroutine
!      if/when new S_ice routines are added.
!
!     9. STRUCTURE
!
!   ------------------------------------------------------------
!   If SBOT is on (IBOT > 0 ) then,
!     Call SBOT  to compute the source term due to bottom friction
!      according to Hasselmann et al. (1974), Putnam and Jonsson (1949),
!      Madsen et al. (1991) or Smith et al. (2011)
!   ------------------------------------------------------------
!   If SVEG is on (IVEG > 0 ) then,
!     Call SVEG  to compute the source term due to vegetation
!      dissipation according to Dalrymple (1984) or Jacobsen et al. (2019)
!   ------------------------------------------------------------
!   If STURBV is on (ITURBV > 0 ) then,
!     Call STURBV  to compute the source term due to turbulence
!      dissipation according to Tolman (1961)
!   ------------------------------------------------------------
!   If SMUD is on (IMUD > 0 ) then,
!     Call SMUD  to compute the source term due to fluid mud
!      dissipation according to Ng (2000)
!   ------------------------------------------------------------
!   If SICE is on (IICE > 2 ) then,
!     Call SICE to compute the source term due to dissipation by sea ice.
!     For IICE=3, use method R19 : Rogers (2019)
!                                  - polynomial parametric function
!     For IICE=4, use method D15 : Doble et al. (2015)
!     For IICE=5, use method M18 : Meylan et al. (2018)
!                                  - model with O(3) power law
!     For IICE=6, use method R21B : Rogers et al. (2021B)
!   ------------------------------------------------------------
!   If SSURF is on (ISURF > 0 ) then,
!     Call SSURF to compute the source term due to wave breaking
!   ------------------------------------------------------------
!   IF IWIND =1 OR IWIND =2 THEN
!     Call WNDPAR (WINDOW)
!
!   else if IWIND = 3 then
!     input source term according to Snyder (1981)
!     Call SWIND3
!   else if IWIND = 4 then
!     input source term according to Janssen (1989,1991)
!     Call SWIND4
!   else if IWIND = 5 then
!     input source term according to Yan (1989) [reduces to Snyder form
!     for low frequencies and to Plant's (1982) form for high freq.
!     Call SWIND5
!   else if IWIND = 8 then
!     input source term according to Rogers et al. (JTECH 2012)
!     based on work of Donelan, Babanin, Tsagareli and others
!     Call SWIND_DBYB
!   ------------------------------------------------------------
!   If IWCAP > 1 then
!     Call SWCAP to compute the source term for white capping             40.02
!   ---------------------------------------------------------------------
!   If ITRIAD > 0 then                                                    30.80
!      Call SWLTA to compute the nonlinear 3 wave-wave interactions
!      based on the LTA technique (Eldeberky, 1996)
!   ---------------------------------------------------------------------
!   If Ursell < Urmax
!   Then If IQUAD = 1
!        Then Call SWSNL1 to compute the nonlinear 4-wave interactions
!             semi-implicit per sweep direction
!        Else if IQUAD = 2
!        Then Call SWSNL2 to compute the nonlinear 4-wave interactions
!             fully explicit per sweep direction
!        Else if IQUAD = 3
!        Then Call SWSNL3 to compute the nonlinear 4-wave interactions
!             fully explicit per iteration
!             Call FILNL3 to get values for interactions from array
!             for full circle
!   ---------------------------------------------------------------------
!
!     10. SOURCE
!
!************************************************************************

   INTEGER :: ITER, SWPDIR, IX, IY

   REAL :: THETAW, FACHFR, UFRIC, XIS, AICELOC, HICELOC, DISBK

   REAL  :: AC2(MDC,MSC,MCGRD)
   REAL  :: DEP2(MCGRD)
   REAL  :: ALIMW(MDC,MSC)
   REAL  :: IMATDA(MDC,MSC)
   REAL  :: IMATRA(MDC,MSC)
!     Changed ICMAX to MICMAX, since MICMAX doesn't vary over gridpoint   40.22
   REAL  :: KWAVE(MSC,MICMAX)
   REAL  :: DMW(MSC,MICMAX)
   REAL  :: UX2(MCGRD)
   REAL  :: UY2(MCGRD)
   REAL  :: MEMNL4(MDC,MSC,MCGRD)
   REAL  :: MEMBRG(MDC,MSC,MCGRD)
   REAL  :: MEMSINA(MDC,MSC,MCGRD)
   REAL  :: MEMSINB(MDC,MSC,MCGRD)
   REAL  :: CGO(MSC,MICMAX)
   REAL  :: CAS(MDC,MSC,MICMAX)
   REAL  :: FRCOEF(MCGRD)
   REAL  :: NPLA2(MCGRD)
   REAL  :: TURBV2(MCGRD)
   REAL  :: MUDL2(MCGRD)
   REAL  :: QTL1(:,:), QTL2(:,:)
   REAL, INTENT(IN)  :: AICE2(MCGRD)
   REAL, INTENT(IN)  :: HICE2(MCGRD)
   REAL  :: REFLSO(MDC,MSC)
   REAL  :: FBD(MDC,MDC,MSC)
   REAL  :: URMSTOP(MCGRD)

   LOGICAL  GROWW(MDC,MSC) , &
      ANYBIN(MDC,MSC), &
      ANYWND(MDC)

!     which parts of the budget ADDDIS reads (see BUDGET_USE)
   INTEGER :: NDISP
   LOGICAL :: WANT_GENR, WANT_REDS, WANT_TRAN, WANT_RADS, DO_REFL

   IF (LTRACE) CALL STRACE (IENT,'SOURCE')

!     *** set relevant matrix elements to 0 ***

!     (each as one block, see CLEAR_BUDGET)

   IF (OPTG.NE.5) THEN
      CALL CLEAR_BUDGET(IMATRA, SIZE(IMATRA))
      CALL CLEAR_BUDGET(IMATDA, SIZE(IMATDA))
   ENDIF

!     *** set all dissipation, generation and redistribution coeff at 0 ***
!
!     The whole budget is cleared, as upstream does, through an explicit-shape
!     view so that it compiles to a block clear. Clearing only the sweep
!     sector writes a quarter of the bytes, but through the pointer components
!     it costs about six instructions per element in short strided runs, and
!     it leaves the bins outside the sector holding values of earlier points.
!     WINDP1 hands GENC0 to SURF_ROUGH_ECMWF before SOURCE fills it, and that
!     routine sums over the full spectrum; the ST6 example with DRAG ECMWF
!     gives identical output either way, so that difference stayed latent.
!     Measured on Voordelta: the sector version and its
!     containment check (SWEEP_WINDOW_COVERS_ACTIVE_BINS) together cost 6% of
!     the run.
!
!     The source terms only add to the dissipation and redistribution
!     budget; no source term reads it back. Only ADDDIS reads it, and only
!     when an output quantity asks for it (LADDS). Without such output the
!     budget is not cleared, which saves writing 24 full spectra at every
!     point visit. On the sphys test model (the so-rp physics) the run is
!     3% faster on one thread and 4% on four. The budget then starts from
!     the zero that SWCOMP or SwanCompUnstruc gives it after allocating it,
!     and holds sums over earlier points that nothing reads. The
!     generation budget is still cleared at every visit, because WINDP1
!     reads GENC0 at the next point (see above).

!
!     With such output, only the part that ADDDIS reads is cleared (see
!     BUDGET_USE): the dissipation terms up to the last one whose physics
!     is switched on, and the redistribution terms only when an output
!     quantity or the radiation stress needs them. With the usual physics
!     and only the dissipation asked for, as in the so-rp deck, that is 8
!     spectra at every point visit instead of 24. The budget is stored
!     term after term, so the first NDISP terms are one block.

   WANT_GENR = .FALSE.
   WANT_REDS = .FALSE.
   IF (BUDGET_AT(IGP)) THEN
      CALL BUDGET_USE(NDISP, WANT_GENR, WANT_REDS, WANT_TRAN, WANT_RADS)
      IF (IWCAP.EQ.4 .OR. IWCAP.EQ.5) CALL CLEAR_BUDGET(SOURCE_BUDGET%dissc0(:,:,1), MDC*MSC)
      IF (ISURF.GE.1) CALL CLEAR_BUDGET(SOURCE_BUDGET%dissc0(:,:,2), MDC*MSC)
      CALL CLEAR_BUDGET(SOURCE_BUDGET%dissc1, MDC*MSC*NDISP)
      IF (WANT_REDS) THEN
         CALL CLEAR_BUDGET(SOURCE_BUDGET%redc0, SIZE(SOURCE_BUDGET%redc0))
         CALL CLEAR_BUDGET(SOURCE_BUDGET%redc1, SIZE(SOURCE_BUDGET%redc1))
      END IF
   END IF
!     Only ADDDIS (with WANT_GENR) reads GENC1; GENC0 is read there and
!     by SURF_ROUGH_ECMWF (IDRAG=6) in WINDP1 at the next point.
   IF (WANT_GENR .OR. (IWIND.GE.1 .AND. IDRAG.EQ.6)) THEN
      CALL CLEAR_BUDGET(SOURCE_BUDGET%genc0, SIZE(SOURCE_BUDGET%genc0))
   END IF
   IF (WANT_GENR) THEN
      CALL CLEAR_BUDGET(SOURCE_BUDGET%genc1, SIZE(SOURCE_BUDGET%genc1))
   END IF

!     *** set local ice concentration ***                                 41.75
!     (see Remarks)                                                       41.75

   AICELOC = 0.
   IF ( VARAICE ) THEN
      AICELOC = AICE2(IGP)
   ELSEIF ( IICE.GE.3 ) THEN
      AICELOC = PICE(1)
   ELSEIF ( IICE.GT.6 ) THEN
      CALL MSGERR (3,'invalid IICE option')
   ENDIF

!     *** set local ice thickness ***                                     41.81
!     (see Remarks)                                                       41.81

   HICELOC = 0.
   IF ( VARHICE ) THEN
      HICELOC = HICE2(IGP)
   ELSE
      HICELOC = PICE(2)
   ENDIF

   IF (timing_enabled) CALL SWTSTA(130)
   IF (IBOT .GE. 1) THEN

!       *** wave-bottom interactions ***

      CALL SBOT (POINT_INTEGRALS%abrbot, DEP2, ECOS, ESIN, AC2, IMATDA, KWAVE, SPCSIG, &
            POINT_INTEGRALS%ubot, UX2, UY2, WINDOW, IT, ITER, SWPDIR, TEST_OUTPUT%plbtfr, &
            SOURCE_BUDGET%dissc1, VARFR, FRCOEF, IGP, IX, IY, TESTFL, IPTST)
   END IF
   IF (timing_enabled) CALL SWTSTO(130)
!
   IF (timing_enabled) CALL SWTSTA(138)
   IF ( IMUD.GE.1 ) THEN

!     *** wave-mud interactions ***                                       40.59
!
!        *** energy dissipation according to Ng (2000)                    40.59

      CALL SMUD (DEP2, IMATDA, KWAVE, CGO, DMW, WINDOW, SOURCE_BUDGET%dissc1, TEST_OUTPUT%plmud, IGP, st_n, TESTFL, IPTST)
   END IF
   IF (timing_enabled) CALL SWTSTO(138)
!
   IF (timing_enabled) CALL SWTSTA(139)
   IF ( IVEG.GE.1 ) THEN

!     *** wave-vegetation interactions ***                                40.55

      CALL SVEG (DEP2, IMATDA, POINT_INTEGRALS%etot, POINT_INTEGRALS%smebrk, KWAVE, &
            POINT_INTEGRALS%kmespc, TEST_OUTPUT%plvegt, WINDOW, SOURCE_BUDGET%dissc1, NPLA2, IGP, TESTFL, IPTST)
   END IF
   IF (timing_enabled) CALL SWTSTO(139)
!
   IF (timing_enabled) CALL SWTSTA(143)
   IF ( ITURBV.GE.1 ) THEN

!        *** dissipation due to turbulent viscosity ***                   40.35

      CALL STURBV (TURBV2, DEP2, IMATDA, WINDOW, KWAVE, SOURCE_BUDGET%dissc1, TEST_OUTPUT%plturb, &
            SPECTRAL_POWERS%value, IGP, IX, IY, st_n, TESTFL, IPTST)
   END IF
   IF (timing_enabled) CALL SWTSTO(143)
!
   IF (timing_enabled) CALL SWTSTA(144)
   IF ( IICE.GT.2 ) THEN

!        *** dissipation by sea ice ***                                   41.75

      CALL SICE   (IMATDA, WINDOW, SOURCE_BUDGET%dissc1, TEST_OUTPUT%plice, AICELOC, HICELOC, SPCSIG, CGO, TESTFL, IPTST)

   END IF
   IF (timing_enabled) CALL SWTSTO(144)
!
   IF (timing_enabled) CALL SWTSTA(131)
   IF (ISURF .GE. 1) THEN

!         *** calculate surf breaking source term (5 formulations) ***    41.03

      CALL SSURF (POINT_INTEGRALS%etot, POINT_INTEGRALS%hm, POINT_INTEGRALS%qbloc, &
            POINT_INTEGRALS%smebrk, POINT_INTEGRALS%kteta, POINT_INTEGRALS%kmespc, SPCSIG, AC2, &
            IMATRA, IMATDA, WINDOW, TEST_OUTPUT%plwbrk, SOURCE_BUDGET%dissc0, SOURCE_BUDGET%dissc1, &
            DISBK, ITER, WCAP_WORKSPACE%mean_frequency_wam, IGP, TESTFL, IPTST)

   END IF
   IF (timing_enabled) CALL SWTSTO(131)
!
   IF (timing_enabled) CALL SWTSTA(132)
   IF ( IWIND .GE. 3 .AND. IWIND .NE. 8 ) THEN

!       *** linear wind input according to Cavaleri and Malanotte ***
!       *** Rizolli (1981) for a third generation mode of SWAN    ***

      IF (PWIND(31) .GT. 1.E-20) THEN
         CALL SWIND0 (WINDOW, SPCSIG, THETAW, ANYWND, UFRIC, POINT_INTEGRALS%fpm, &
               TEST_OUTPUT%plwnds, IMATRA, SPCDIR, SOURCE_BUDGET%genc0, KWAVE, AICELOC, IGP, TESTFL, IPTST)
      ENDIF
   ENDIF

   IF ( IWIND .EQ. 1 .OR. IWIND .EQ. 2 ) THEN

      CALL WNDPAR (WINDOW, DEP2, POINT_INTEGRALS%wind10, SOURCE_BUDGET%genc0, SOURCE_BUDGET%genc1, &
            THETAW, AC2, KWAVE, IMATRA, IMATDA, SPCSIG, CGO, ALIMW, GROWW, POINT_INTEGRALS%etotw, &
            TEST_OUTPUT%plwnds, TEST_OUTPUT%plwndd, SPCDIR, ITER, AICELOC, IGP, TESTFL, IPTST)

   ELSE IF ( IWIND .EQ. 3 ) THEN

!       *** Wind input according to Snyder et al (1981) ***

      CALL SWIND3 (SPCSIG, THETAW, KWAVE, IMATRA, SOURCE_BUDGET%genc0, WINDOW, AC2, UFRIC, &
            POINT_INTEGRALS%fpm, TEST_OUTPUT%plwnds, SPCDIR, ANYWND, AICELOC, IGP, TESTFL, IPTST)

   ELSE IF ( IWIND .EQ. 4 ) THEN

!       *** Wind input according to Janssen (1989,1991) ***

      CALL SWIND4  (WINDOW, SPCSIG, POINT_INTEGRALS%wind10, THETAW, XIS, DDIR, KWAVE, IMATRA, &
            SOURCE_BUDGET%genc0, AC2, UFRIC, TEST_OUTPUT%plwnds, ITER, POINT_INTEGRALS%ustar, &
            POINT_INTEGRALS%zelen, SPCDIR, ANYWND, IT, POINT_INTEGRALS%tauwv, AICELOC, IGP, TESTFL, IPTST)

   ELSE IF ( IWIND .EQ. 5 ) THEN

!       *** Wind input according to Yan (1989) ***

      CALL SWIND5 (SPCSIG, THETAW, WINDOW, UFRIC, KWAVE, IMATRA, AC2, ANYWND, TEST_OUTPUT%plwnds, &
            SPCDIR, SOURCE_BUDGET%genc0, AICELOC, IGP, TESTFL, IPTST)

   ELSE IF ( IWIND .EQ. 8 ) THEN

!       *** wind according to Rogers et al. (JTECH 2012)
!           based on work of Donelan, Babanin, Tsagareli and others
!       *** Linear wind input (SWIND0_NRL) and exponential wind input
!           (SWIND_DBYB) are computed together on the same sweep condition,
!           merged into MEMSINB, and applied once per sweep by FILSIN.

      BLOCK
         REAL :: SINA_LOC(MDC,MSC), TAUX_LIN, TAUY_LIN
         LOGICAL :: HAS_SINA, DO_ST6_WIND

         DO_ST6_WIND = ( SWPDIR .EQ. 1 .OR. &
            (SWPDIR .EQ. 2 .AND. IX .EQ. 1) .OR. &
            (SWPDIR .EQ. 3 .AND. IY .EQ. 1) .OR. &
            (SWPDIR .EQ. 4 .AND. (IX.EQ.MXC .AND. IY.EQ.1)) )
         IF (DO_ST6_WIND) THEN
            HAS_SINA = (PWIND(31) .GT. 1.E-20)
            IF (HAS_SINA) THEN
               CALL SWIND0_NRL (SPCSIG, THETAW, ANYWND, UFRIC, &
                  POINT_INTEGRALS%fpm, SINA_LOC, TAUX_LIN, TAUY_LIN, &
                  SPCDIR, KWAVE, IGP, TESTFL)
            ELSE
               TAUX_LIN = 0.0
               TAUY_LIN = 0.0
            END IF
            CALL SWIND_DBYB (SPCSIG, THETAW, KWAVE, SINA_LOC, HAS_SINA, &
               TAUX_LIN, TAUY_LIN, MEMSINB, AC2, UFRIC, &
               POINT_INTEGRALS%wind10, SPCDIR, ANYWND, CGO, &
               POINT_INTEGRALS%zelen, IGP, st_n, TESTFL, RDFSIN)
         END IF

         CALL FILSIN(MEMSINB, WINDOW, IMATRA, ANYWND, TEST_OUTPUT%plwnds, SOURCE_BUDGET%genc0, AICELOC, IGP, TESTFL, IPTST)
      END BLOCK

   END IF
   IF (timing_enabled) CALL SWTSTO(132)
!
!     Calculate whitecapping source term (multiple formulations)          40.31 40.02
!
   IF (timing_enabled) CALL SWTSTA(133)
   IF (IWCAP.GE.1) THEN
      IF (IWCAP.LE.7) CALL SWCAP (SPCDIR, SPCSIG, KWAVE, AC2, WINDOW, POINT_INTEGRALS%etot, IMATDA, &
            IMATRA, TEST_OUTPUT%plwcap, CGO, UFRIC, CAS, DEP2, SOURCE_BUDGET%dissc1, &
                  SOURCE_BUDGET%dissc0, WCAP_WORKSPACE, IGP, TESTFL, IPTST)
      IF (IWCAP.EQ.8) CALL SWCAP8 (SPCDIR, SPCSIG, KWAVE, AC2, WINDOW, POINT_INTEGRALS%etot, IMATDA, &
            IMATRA, TEST_OUTPUT%plwcap, CGO, UFRIC, DEP2, SOURCE_BUDGET%dissc1, &
                  SOURCE_BUDGET%dissc0, WCAP_WORKSPACE, IGP, TESTFL, IPTST)
   END IF

!     For now, we only call SSWELL if Babanin physics are in use
   IF (IWCAP.EQ.8) THEN
      IF (ZIEGER) THEN
         CALL SSWELL_ZIEGER (SPCSIG, KWAVE, AC2, CGO, WINDOW, MDC, SOURCE_BUDGET%dissc1, IMATDA, &
               TESTFL, IPTST, TEST_OUTPUT%plswel, IGP)
      ELSE IF (ROGERS) THEN
         CALL SSWELL_ROGERS (SPCSIG, KWAVE, WINDOW, SOURCE_BUDGET%dissc1, POINT_INTEGRALS%etot, &
               IMATDA, URMSTOP(IGP), GRAV, PWIND(9), MDC, TESTFL, IPTST, TEST_OUTPUT%plswel, CGO, CDSV, FESWELL, IGP)
      ELSE IF (ARDHUIN) THEN
         CALL SSWELL_ARDHUIN (SPCSIG, THETAW, KWAVE, WINDOW, SOURCE_BUDGET%dissc1, &
               POINT_INTEGRALS%etot, IMATDA, SPCDIR, UFRIC, URMSTOP(IGP), GRAV, PWIND(9), TESTFL, &
               IPTST, TEST_OUTPUT%plswel, MDC, CGO, CDSV, IGP)
      ELSE
         CALL MSGERR(4,' Sswell must be defined! ')
!           note that CGO is for diagnostic purposes only, may be omitted
!           excluded : SPCDIR AC2 DEP2 IMATRA
      END IF
   END IF
   IF (timing_enabled) CALL SWTSTO(133)
!
!     compute nonlinear interactions, starting with triads                 NB!
!
   IF (timing_enabled) CALL SWTSTA(134)
   IF (ITRIAD .GT. 0) THEN

!       *** compute the 3 wave-wave interactions if in each ***            NB!
!       *** geographical gridpoint a continuous spectrum    ***
!       *** is present, i.e., after first iteration         ***

      IF ( ICUR .EQ. 0 .OR. ITER .GT. 1 ) THEN

         IF (ITRIAD.EQ.1.OR.ITRIAD.EQ.11) THEN
!             LTA
            CALL SWLTA (AC2, DEP2, CGO, SPCSIG, IMATRA, IMATDA, SOURCE_BUDGET%redc0, &
                  SOURCE_BUDGET%redc1, WINDOW, POINT_INTEGRALS%smebrk, TEST_OUTPUT%pltri, &
                  POINT_INTEGRALS%ursell, POINT_INTEGRALS%biphas, TRIADS, IGP, TESTFL, IPTST)
         ELSEIF (ITRIAD.EQ.2 .OR. ITRIAD.EQ.3) THEN
!             SPB or FTIM
            IF (.NOT. POINT_INTEGRALS%ursell(IGP).LT.PTRIAD(5)) THEN
               CALL SWFTIM (AC2, SPCSIG, IMATRA, IMATDA, SOURCE_BUDGET%redc0, SOURCE_BUDGET%redc1, &
                     WINDOW, TEST_OUTPUT%pltri, POINT_INTEGRALS%ursell, POINT_INTEGRALS%biphas, TRIADS, &
                     IGP, TESTFL, IPTST, STORE_REDS=WANT_REDS)
            ENDIF
         ELSEIF (ITRIAD.EQ.5) THEN
!             DCTA
            IF ( TRIADS%collinear ) THEN
               CALL SWDCTA (AC2, DEP2, CGO, SPCSIG, IMATRA, IMATDA, SOURCE_BUDGET%redc0, &
                     SOURCE_BUDGET%redc1, WINDOW, POINT_INTEGRALS%smebrk, TEST_OUTPUT%pltri, &
                     POINT_INTEGRALS%ursell, POINT_INTEGRALS%biphas, QTL1, QTL2, IGP, TESTFL, IPTST)
            ELSE
               CALL SWDNCTA (AC2, DEP2, CGO, SPCSIG, SPCDIR, KWAVE, IMATRA, IMATDA, &
                     SOURCE_BUDGET%redc0, SOURCE_BUDGET%redc1, WINDOW, POINT_INTEGRALS%etot, &
                     POINT_INTEGRALS%smebrk, TEST_OUTPUT%pltri, POINT_INTEGRALS%ursell, &
                           POINT_INTEGRALS%biphas, QTL1, QTL2, IGP, TESTFL, IPTST)
            ENDIF
         ENDIF

      ENDIF

   ENDIF
   IF (timing_enabled) CALL SWTSTO(134)
!
!     --- compute quadruplet interactions if Ursell number < Urmax        40.41
!
   IF (timing_enabled) CALL SWTSTA(135)
   IF (POINT_INTEGRALS%ursell(IGP).LT.PTRIAD(3)) THEN

!       *** compute the counters for the nonlinear four ***
!       *** wave-wave interactions in spectral space    ***
!       *** and high frequency factor                   ***

      IF ( IQUAD .GE. 1 ) THEN
!          RANGE4 updates elements 13 and 14. Keep those per-gridpoint
!          values local in WWINTL so the per-thread workspace coefficient
!          table stays read-only (see swan_source_workspaces). IQUAD=4
!          uses its cached per-quadruplet copy below.
         IF ( IQUAD .NE. 4 ) THEN
            WWINTL(1:24) = DIA_WORKSPACE%WWINT(1:24)
            CALL RANGE4 (WWINTL, WINDOW, IX, IY, TESTFL)
         ENDIF
         FACHFR = 1. / XIS ** PWTAIL(1)
      ENDIF

      IF (IQUAD .EQ. 1) THEN

!       *** semi-implicit calculation for all the bins that fall ***
!       *** within a sweep. No additional array is required      ***

         CALL SWSNL1 (DIA_WORKSPACE, WINDOW, WWINTL, SPCSIG, POINT_INTEGRALS%kmespc, FACHFR, DEP2, &
               AC2, IMATDA, IMATRA, TEST_OUTPUT%plnl4s, TEST_OUTPUT%plnl4d, SOURCE_BUDGET%redc0, &
               SOURCE_BUDGET%redc1, SNL4%frequency_power_11, IGP, TESTFL, IPTST)

      ELSE IF ( IQUAD .EQ. 2) THEN

!         *** fully explicit calculation for all the bins that fall ***
!         *** within a sweep. No additional array is required       ***

         CALL SWSNL2 (WINDOW, WWINTL, DIA_WORKSPACE%WWAWG, DIA_WORKSPACE%UE, DIA_WORKSPACE%SA1, &
               DIA_WORKSPACE%SA2, SPCSIG, DIA_WORKSPACE%SNLC1, DIA_WORKSPACE%DAL1, &
               DIA_WORKSPACE%DAL2, DIA_WORKSPACE%DAL3, DIA_WORKSPACE%SFNL, DEP2, AC2, &
               POINT_INTEGRALS%kmespc, SOURCE_BUDGET%redc0, SOURCE_BUDGET%redc1, IMATDA, IMATRA, &
               FACHFR, TEST_OUTPUT%plnl4s, SNL4%frequency_power_11, IGP, TESTFL, IPTST, &
               STORE_REDS=WANT_REDS, UP_BUF=DIA_WORKSPACE%up, UM_BUF=DIA_WORKSPACE%um)

      ELSE IF ( IQUAD .EQ. 3) THEN

!         *** fully explicit calculation of the 4 wave-wave inter-  ***
!         *** actions for the full circle (1 -> MDC). An additional ***
!         *** array is required in which the values are stored prior***
!         *** to every iteration                                    ***

         IF ( ITER .EQ. 1 ) THEN

!           *** calculate the interactions every sweep in each grid ***
!           *** point for the first iteration to ensure stable      ***
!           *** behaviour of the model                              ***

            CALL SWSNL3 (                  WWINTL  ,DIA_WORKSPACE%WWAWG   , &
               DIA_WORKSPACE%UE      ,DIA_WORKSPACE%SA1     ,DIA_WORKSPACE%SA2     ,SPCSIG  ,DIA_WORKSPACE%SNLC1   , &
               DIA_WORKSPACE%DAL1    ,DIA_WORKSPACE%DAL2    ,DIA_WORKSPACE%DAL3    ,DIA_WORKSPACE%SFNL    ,DEP2    , &
               AC2     ,POINT_INTEGRALS%kmespc  ,MEMNL4  ,FACHFR, SNL4%frequency_power_11 , IGP, TESTFL)

         ELSE IF ( ITER .GT. 1 .AND. ( SWPDIR .EQ. 1 .OR. &
            ( SWPDIR .EQ. 2 .AND. IX .EQ. 1) .OR. &
            ( SWPDIR .EQ. 3 .AND. IY .EQ. 1) .OR. &
            ( SWPDIR .EQ. 4 .AND. (IX.EQ.MXC .AND. IY.EQ.1)) )) THEN

            CALL SWSNL3 (                  WWINTL  ,DIA_WORKSPACE%WWAWG   , &
               DIA_WORKSPACE%UE      ,DIA_WORKSPACE%SA1     ,DIA_WORKSPACE%SA2     ,SPCSIG  ,DIA_WORKSPACE%SNLC1   , &
               DIA_WORKSPACE%DAL1    ,DIA_WORKSPACE%DAL2    ,DIA_WORKSPACE%DAL3    ,DIA_WORKSPACE%SFNL    ,DEP2    , &
               AC2     ,POINT_INTEGRALS%kmespc  ,MEMNL4  ,FACHFR, SNL4%frequency_power_11 , IGP, TESTFL)

         ENDIF

!         *** Get source term value of additional array for the bin   ***
!         *** that fall within a sweep and store in right hand vector ***

         CALL FILNL3 (WINDOW, IMATRA, IMATDA, AC2, MEMNL4, TEST_OUTPUT%plnl4s, SOURCE_BUDGET%redc0, &
               SOURCE_BUDGET%redc1, IGP, TESTFL, IPTST, STORE_REDS=WANT_REDS)

      ELSE IF (IQUAD .EQ. 4) THEN

!         Multiple DIA according to Hashimoto (1999)                      40.17

         IF ((ITER.EQ.1).OR.( ITER .GT. 1 .AND. ( SWPDIR .EQ. 1 .OR. &
            ( SWPDIR .EQ. 2 .AND. IX .EQ. 1) .OR. &
            ( SWPDIR .EQ. 3 .AND. IY .EQ. 1) .OR. &
            ( SWPDIR .EQ. 4 .AND. (IX.EQ.MXC .AND. IY.EQ.1))))) THEN
            DO IDIA=1,SNL4%quadruplet_count
!             --- restore the coefficients of this quadruplet from the
!                 cache filled by SWPRE4W into thread-local copies;
!                 FACHFR is set above and does not depend on the
!                 quadruplet
               WWINT4(1:24) = SNL4%cached_indices(1:24,IDIA)
               WWAWG4(1:8) = SNL4%cached_angular_weights(1:8,IDIA)
               DAL14 = SNL4%cached_dal1(IDIA)
               DAL24 = SNL4%cached_dal2(IDIA)
               DAL34 = SNL4%cached_dal3(IDIA)
               CALL RANGE4 (WWINT4, WINDOW, IX, IY, TESTFL)
               CALL SWSNL4 (WWINT4  ,WWAWG4  , &
                  SPCSIG  ,DIA_WORKSPACE%SNLC1   , &
                  DAL14   ,DAL24   ,DAL34   ,DEP2    , &
                  AC2     ,POINT_INTEGRALS%kmespc  ,MEMNL4  ,FACHFR  , &
                  IDIA    ,ITER    ,DIA_WORKSPACE%UE      ,DIA_WORKSPACE%SA1     , &
                  DIA_WORKSPACE%SA2     ,DIA_WORKSPACE%SFNL    ,SNL4%frequency_power_11, SNL4%coefficient_1, &
                  SNL4%coefficient_2, IGP, TESTFL)
            END DO
         ENDIF

!         Fill the matrix per sweep even though the quadruplets are calculated
!         only once per iteration

         CALL FILNL3 (WINDOW, IMATRA, IMATDA, AC2, MEMNL4, TEST_OUTPUT%plnl4s, SOURCE_BUDGET%redc0, &
               SOURCE_BUDGET%redc1, IGP, TESTFL, IPTST, STORE_REDS=WANT_REDS)

      ELSE IF ( IQUAD .EQ. 8) THEN

!         --- fully explicit calculation of the 4 wave-wave
!             interactions for the full circle. The interactions
!             in neighbouring bins are interpolated in piecewise
!             constant manner. An additional array is required in
!             which the values are stored prior to every iteration

         IF ( ITER .EQ. 1 ) THEN

!           *** calculate the interactions every sweep in each grid ***
!           *** point for the first iteration to ensure stable      ***
!           *** behaviour of the model                              ***

            CALL SWSNL8 (WWINTL  ,DIA_WORKSPACE%UE      ,DIA_WORKSPACE%SA1     ,DIA_WORKSPACE%SA2     ,SPCSIG  , &
               DIA_WORKSPACE%SNLC1   ,DIA_WORKSPACE%DAL1    ,DIA_WORKSPACE%DAL2    ,DIA_WORKSPACE%DAL3    ,DIA_WORKSPACE%SFNL    , &
               DEP2    ,AC2     ,POINT_INTEGRALS%kmespc  ,MEMNL4  ,FACHFR, SNL4%frequency_power_11 , IGP, TESTFL)

         ELSE IF ( ITER .GT. 1 .AND. ( SWPDIR .EQ. 1 .OR. &
            ( SWPDIR .EQ. 2 .AND. IX .EQ. 1) .OR. &
            ( SWPDIR .EQ. 3 .AND. IY .EQ. 1) .OR. &
            ( SWPDIR .EQ. 4 .AND. (IX.EQ.MXC .AND. IY.EQ.1)) )) THEN

            CALL SWSNL8 (WWINTL  ,DIA_WORKSPACE%UE      ,DIA_WORKSPACE%SA1     ,DIA_WORKSPACE%SA2     ,SPCSIG  , &
               DIA_WORKSPACE%SNLC1   ,DIA_WORKSPACE%DAL1    ,DIA_WORKSPACE%DAL2    ,DIA_WORKSPACE%DAL3    ,DIA_WORKSPACE%SFNL    , &
               DEP2    ,AC2     ,POINT_INTEGRALS%kmespc  ,MEMNL4  ,FACHFR, SNL4%frequency_power_11 , IGP, TESTFL)

         ENDIF

!         *** get source term value of additional array for the bin   ***
!         *** that fall within a sweep and store in right hand vector ***

         CALL FILNL3 (WINDOW, IMATRA, IMATDA, AC2, MEMNL4, TEST_OUTPUT%plnl4s, SOURCE_BUDGET%redc0, &
               SOURCE_BUDGET%redc1, IGP, TESTFL, IPTST, STORE_REDS=WANT_REDS)

      ELSEIF ((IQUAD.EQ.51).OR.(IQUAD.EQ.52).OR.(IQUAD.EQ.53)) THEN

!         Calculate the quadruplets using the XNL interface of            40.41
!         G. van Vledder                                                  40.41
!
!         Avoid calculation of the quadruplets in more than one sweep     40.41

         IF ((ITER .GE. 1) .AND. &
            ( (SWPDIR.EQ.1)                                 .OR. &
            ((SWPDIR.EQ.2).AND.(IX.EQ.1)                  ).OR. &
            ((SWPDIR.EQ.3).AND.(IY.EQ.1)  .AND.(.NOT.ONED)).OR. &
            ((SWPDIR.EQ.4).AND.(IX.EQ.MXC).AND.(IY.EQ.1) &
            .AND.(.NOT.ONED)) ) &
            ) THEN

            IF (ITEST.GE.30) WRITE(PRINTF,'(A,4I6,F12.2)') &
               'SOURCE XNL: iter, swpdir, kcgrd(1), iquad, depth:', &
               ITER, SWPDIR, IGP, IQUAD, DEP2(IGP)

            CALL SWINTFXNL(AC2,SPCSIG,SPCDIR,MDC,MSC,MCGRD, &
               DEP2,IQUAD,MEMNL4,st_kc,st_n,IQERR,IGP)

         ENDIF

         IF (ITEST.GE.30) THEN
            WRITE (PRTEST,*) '+SOURCE: IX, IY, SWPDIR: ', &
               IX, IY, SWPDIR
         ENDIF
         IF (TESTFL.AND.ITEST.GE.100) THEN
            DO IS=1, MSC
               DO ID = 1, MDC
                  WRITE(PRINTF,"(' SOURCE: IS ID MEMNL(): ',2I6,E12.4)") IS,ID,MEMNL4(ID,IS,IGP)
               ENDDO
            ENDDO
         ENDIF

         CALL FILNL3 (WINDOW, IMATRA, IMATDA, AC2, MEMNL4, TEST_OUTPUT%plnl4s, SOURCE_BUDGET%redc0, &
               SOURCE_BUDGET%redc1, IGP, TESTFL, IPTST, STORE_REDS=WANT_REDS)

         IF (ITEST.GE.30) THEN
            WRITE (PRTEST,*) '+SOURCE: ITER, IQUAD, SWPDIR, IQERR: ', &
               ITER, IQUAD, SWPDIR, IQERR
         ENDIF

      ENDIF
   ENDIF
   IF (timing_enabled) CALL SWTSTO(135)
!
   IF (timing_enabled) CALL SWTSTA(145)
   IF ( IBRAG.EQ.1 ) THEN

!        *** calculation for all the bins that fall within a sweep ***
!
!        *** Bragg scattering ***                                         41.80

      CALL SWBRAGG1 (IMATRA, AC2, DEP2, KWAVE, CGO, SPCSIG, WINDOW, ECOS, ESIN, TEST_OUTPUT%plbrag, &
            SOURCE_BUDGET%redc0, IGP, TESTFL, IPTST)

   ELSE IF ( IBRAG.EQ.2 ) THEN

!        *** calculation for all the bins that fall within a sweep ***
!
!        *** bed elevation spectrum at wave number difference ***

      CALL SWFB( FBD, DEP2, KWAVE, ECOS, ESIN , IGP)

!        *** Bragg scattering ***                                         41.80

      CALL SWBRAGG2 (IMATRA, AC2, DEP2, KWAVE, CGO, FBD, SPCSIG, WINDOW, ECOS, ESIN, &
            TEST_OUTPUT%plbrag, SOURCE_BUDGET%redc0, IGP, TESTFL, IPTST)

   ELSE IF ( IBRAG.EQ.3 ) THEN

!        *** calculation of the Bragg scattering for the full circle ***

      IF ( SWPDIR .EQ. 1 .OR. &
         ( SWPDIR .EQ. 2 .AND. IX .EQ. 1) .OR. &
         ( SWPDIR .EQ. 3 .AND. IY .EQ. 1) .OR. &
         ( SWPDIR .EQ. 4 .AND. (IX.EQ.MXC .AND. IY.EQ.1)) ) THEN

!           *** bed elevation spectrum at wave number difference ***

         CALL SWFB( FBD, DEP2, KWAVE, ECOS, ESIN , IGP)

!           *** Bragg scattering ***                                      41.80

         CALL SWBRAGG3 ( MEMBRG, AC2   , DEP2, KWAVE, CGO   , &
            FBD   , SPCSIG, ECOS, ESIN , IGP)

      ENDIF

!        *** get source term value for the bin that fall within ***
!        *** a sweep and store in right hand vector             ***

      CALL FILBRG (IMATRA, WINDOW, MEMBRG, TEST_OUTPUT%plbrag, SOURCE_BUDGET%redc0, IGP, TESTFL, IPTST)

   ELSE IF ( IBRAG.EQ.4 ) THEN

!        *** implicit integration according to      ***
!            Ardhuin and Herbers (2002), see pg. 22 ***

   ENDIF
   IF (timing_enabled) CALL SWTSTO(145)
!
!     --- add contribution due to reflection of obstacles
!
   IF (timing_enabled) CALL SWTSTA(136)
   DO_REFL = NUMOBS.NE.0
   IF (PRESENT(HAS_REFL)) DO_REFL = DO_REFL .AND. HAS_REFL
   IF (DO_REFL) THEN
!        MERGE gives every bin a value, so the loop has no branch; a bin
!        outside the sweep gets its own value back. When HAS_REFL is
!        false, REFLSO is zero everywhere and the loop is skipped.
      DO IS = 1, MSC
         DO ID = 1, MDC
            IMATRA(ID,IS) = MERGE(IMATRA(ID,IS) + REFLSO(ID,IS), IMATRA(ID,IS), ANYBIN(ID,IS))
         END DO
      END DO
   END IF
   IF (timing_enabled) CALL SWTSTO(136)
!
!     End of the subroutine SOURCE
   RETURN
end subroutine SOURCE

!     Clears one source-term budget. The explicit-shape dummy lets the
!     compiler treat it as the contiguous block it is; see SOURCE.
SUBROUTINE CLEAR_BUDGET(A, N)
   INTEGER, INTENT(IN) :: N
   REAL, INTENT(OUT) :: A(N)
   A = 0.
END SUBROUTINE CLEAR_BUDGET

!     Gives every element of an array the same value, as one block (see
!     CLEAR_BUDGET).
SUBROUTINE FILL_BLOCK(A, N, VALUE)
   INTEGER, INTENT(IN) :: N
   REAL, INTENT(OUT) :: A(N)
   REAL, INTENT(IN) :: VALUE
   A = VALUE
END SUBROUTINE FILL_BLOCK

!****************************************************************

SUBROUTINE SOLPRE_OUTSIDE(N, ANYBIN, AC2, IMATLA, IMATDA, IMATUA, IMATRA, IMAT5L, IMAT6U)

!     For the bins outside the sweep, make the equation say that the
!     action density keeps its value: main diagonal 1, the other
!     coefficients 0 and the right-hand side equal to AC2 (see SOLPRE).
!
!     The six arrays of the caller are pointer components, which the
!     compiler must assume to overlap, so there it writes them one element
!     at a time behind a test. Here they are separate arrays of known
!     length. MERGE gives every element a value, so the loop has no branch:
!     a bin inside the sweep gets its own value written back, bit for bit.

   INTEGER, INTENT(IN) :: N
   LOGICAL, INTENT(IN) :: ANYBIN(N)
   REAL, INTENT(IN) :: AC2(N)
   REAL, INTENT(INOUT) :: IMATLA(N), IMATDA(N), IMATUA(N), IMATRA(N), IMAT5L(N), IMAT6U(N)
   INTEGER :: I

   DO I = 1, N
      IMATLA(I) = MERGE(IMATLA(I), 0., ANYBIN(I))
      IMATDA(I) = MERGE(IMATDA(I), 1., ANYBIN(I))
      IMATUA(I) = MERGE(IMATUA(I), 0., ANYBIN(I))
      IMATRA(I) = MERGE(IMATRA(I), AC2(I), ANYBIN(I))
      IMAT5L(I) = MERGE(IMAT5L(I), 0., ANYBIN(I))
      IMAT6U(I) = MERGE(IMAT6U(I), 0., ANYBIN(I))
   END DO
END SUBROUTINE SOLPRE_OUTSIDE

!****************************************************************

SUBROUTINE SOLPRE_ALFA_COPY(WINDOW, AC2, AC2OLD, SPCSIG, IMATDA, IMATRA, ALFA, DO_ALFA, COPY_SECTOR)

!     Apply stationary under-relaxation (ALFA) and save AC2 into AC2OLD
!     through explicit-shape arrays. In SOLPRE itself IMATDA and IMATRA are
!     pointer components of SYSTEM_MATRIX, which keeps the compiler from
!     vectorising the ALFA loop; passing them here as separate explicit-shape
!     arrays removes pointer aliasing and lets us fuse the ALFA update and
!     the AC2OLD copy into one SIMD pass over the contiguous direction
!     segments (cached in WINDOW%seg_first/seg_last when same_range holds).

   USE swan_spectral_grid, ONLY: MDC, MSC, spectral_window_t, direction_segments

   TYPE(spectral_window_t), INTENT(IN) :: WINDOW
   REAL, INTENT(IN) :: AC2(MDC,MSC), SPCSIG(MSC), ALFA
   REAL, INTENT(OUT) :: AC2OLD(MDC,MSC)
   REAL, INTENT(INOUT) :: IMATDA(MDC,MSC), IMATRA(MDC,MSC)
   LOGICAL, INTENT(IN) :: DO_ALFA, COPY_SECTOR

   INTEGER :: IS, ID, ISEG, NSEG, IDFIRST(2), IDLAST(2), ID_MIN, ID_MAX
   REAL :: ASIG, AVAL

   IF (COPY_SECTOR) THEN
      IF (WINDOW%same_range) THEN
         NSEG = WINDOW%nseg
         IDFIRST = WINDOW%seg_first
         IDLAST = WINDOW%seg_last
         IF (DO_ALFA) THEN
            DO ISEG = 1, NSEG
               DO IS = 1, MSC
                  ASIG = ALFA * SPCSIG(IS)
                  !$OMP SIMD PRIVATE(AVAL)
                  DO ID = IDFIRST(ISEG), IDLAST(ISEG)
                     AVAL = AC2(ID, IS)
                     AC2OLD(ID, IS) = AVAL
                     IMATDA(ID, IS) = IMATDA(ID, IS) + ASIG
                     IMATRA(ID, IS) = IMATRA(ID, IS) + ASIG * AVAL
                  END DO
               END DO
            END DO
         ELSE
            DO ISEG = 1, NSEG
               DO IS = 1, MSC
                  !$OMP SIMD
                  DO ID = IDFIRST(ISEG), IDLAST(ISEG)
                     AC2OLD(ID, IS) = AC2(ID, IS)
                  END DO
               END DO
            END DO
         END IF
      ELSE
         DO IS = 1, MSC
            ID_MIN = WINDOW%IDCMIN(IS)
            ID_MAX = WINDOW%IDCMAX(IS)
            IF (ID_MAX.LT.ID_MIN) CYCLE
            IF (ID_MAX - ID_MIN + 1 .GE. MDC) THEN
               NSEG = 1
               IDFIRST(1) = 1
               IDLAST(1) = MDC
            ELSE IF (ID_MIN.GE.1 .AND. ID_MAX.LE.MDC) THEN
               NSEG = 1
               IDFIRST(1) = ID_MIN
               IDLAST(1) = ID_MAX
            ELSE
               CALL direction_segments(ID_MIN, ID_MAX, NSEG, IDFIRST, IDLAST)
            END IF
            IF (DO_ALFA .AND. IS.LE.WINDOW%ISSTOP) THEN
               ASIG = ALFA * SPCSIG(IS)
               DO ISEG = 1, NSEG
                  !$OMP SIMD PRIVATE(AVAL)
                  DO ID = IDFIRST(ISEG), IDLAST(ISEG)
                     AVAL = AC2(ID, IS)
                     AC2OLD(ID, IS) = AVAL
                     IMATDA(ID, IS) = IMATDA(ID, IS) + ASIG
                     IMATRA(ID, IS) = IMATRA(ID, IS) + ASIG * AVAL
                  END DO
               END DO
            ELSE
               DO ISEG = 1, NSEG
                  !$OMP SIMD
                  DO ID = IDFIRST(ISEG), IDLAST(ISEG)
                     AC2OLD(ID, IS) = AC2(ID, IS)
                  END DO
               END DO
            END IF
         END DO
      END IF
   ELSE
      IF (DO_ALFA) THEN
         IF (WINDOW%same_range) THEN
            NSEG = WINDOW%nseg
            IDFIRST = WINDOW%seg_first
            IDLAST = WINDOW%seg_last
            DO IS = 1, WINDOW%ISSTOP
               ASIG = ALFA * SPCSIG(IS)
               DO ISEG = 1, NSEG
                  !$OMP SIMD
                  DO ID = IDFIRST(ISEG), IDLAST(ISEG)
                     IMATDA(ID, IS) = IMATDA(ID, IS) + ASIG
                     IMATRA(ID, IS) = IMATRA(ID, IS) + ASIG * AC2(ID, IS)
                  END DO
               END DO
            END DO
         ELSE
            DO IS = 1, WINDOW%ISSTOP
               ID_MIN = WINDOW%IDCMIN(IS)
               ID_MAX = WINDOW%IDCMAX(IS)
               IF (ID_MAX.LT.ID_MIN) CYCLE
               CALL direction_segments(ID_MIN, ID_MAX, NSEG, IDFIRST, IDLAST)
               ASIG = ALFA * SPCSIG(IS)
               DO ISEG = 1, NSEG
                  !$OMP SIMD
                  DO ID = IDFIRST(ISEG), IDLAST(ISEG)
                     IMATDA(ID, IS) = IMATDA(ID, IS) + ASIG
                     IMATRA(ID, IS) = IMATRA(ID, IS) + ASIG * AC2(ID, IS)
                  END DO
               END DO
            END DO
         END IF
      END IF
      DO IS = 1, MSC
         !$OMP SIMD
         DO ID = 1, MDC
            AC2OLD(ID, IS) = AC2(ID, IS)
         END DO
      END DO
   END IF
END SUBROUTINE SOLPRE_ALFA_COPY

!************************************************************************

SUBROUTINE PHILIM(AC2,AC2OLD,CGO,KWAVE,SPCSIG,ANYBIN,ISLMIN,NFLIM, &
   QB_LOC,IGP,WINDOW)

!************************************************************************

   USE swan_diagnostics_level, ONLY: ITEST
   USE swan_stencil, ONLY: MICMAX
   USE swan_numerics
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
!     30.82: IJsbrand Haagsma
!     40.16: IJsbrand Haagsma
!     40.23: Marcel Zijlema
!     40.41: Marcel Zijlema
!
!  1. Updates
!
!     30.82, Feb. 99: New subroutine
!     40.16, Dec. 01: Implemented limiter switch
!     40.23, Aug. 02: Store number of frequency use of limiter
!     40.41, Oct. 04: common blocks replaced by modules, include files removed
!
!  2. Purpose
!
!     Limits the change in action density between two iterations to a
!     certain percentage of the (directionally independent) Phillips
!     equilibrium level
!
!  3. Method
!
!     The maximum change of energy density per bin is related to
!     the (directionally independent) Phillips equilibrium level.
!     This change is estimated as:
!
!     |D E(s)| = factor * alpha_PM * g^2 / (s^5)
!
!     in which the Phillips' constant for a Pierson-Moskowitz
!     spectrum (alpha_PM) is taken to be 0.0081. Note that this
!     is a measure for a 1D spectrum. In SWAN, factor = 0.1
!     (stored in PNUMS(20)).
!
!     In terms of action density, we have
!
!     |D N(s)| = factor * alpha_PM * g^2 / (s^6)
!
!     Expressing in wave number k, this becomes with a deep
!     water approach of s^2 = gk:
!
!     |D N(s)| = factor * alpha_PM / (s^2 k^2)
!
!     Furthermore, with s = 2*k*c_g (deep water), we finally
!     have (Ris, 1997, p.36):
!
!                          alpha_PM
!     |D N(s,t)| = factor -----------
!                         2 s k^3 c_g
!
!     In cases where waves are breaking the dissipation of energy
!     is not limited. This is assumed to be the case when the
!     fraction of breaking waves Qb is more than 1.e-5.
!
!  4. Argument variables

   LOGICAL ANYBIN(MDC,MSC)

!     ISLMIN: Lowest sigma-index occured in applying limiter
!     NFLIM : Number of frequency use of limiter
!     QB_LOC: Local value of Qb (fraction of breaking waves)

   INTEGER ISLMIN(MCGRD), NFLIM(MCGRD)
!     COUNT_LIMITS: whether the limited bins are counted (the condition of
!     the report in SWCOMP, where IDEBUG is 0)
   LOGICAL :: COUNT_LIMITS
!     IGP   : grid address of the point being computed. The caller says
!             which point this is; upstream reads it from KCGRD(1) in
!             SWCOMM3.
   INTEGER, INTENT(IN) :: IGP
!     WINDOW: the directions of the sweep for each frequency (SWPSEL)
   TYPE(spectral_window_t), INTENT(IN) :: WINDOW
   REAL    QB_LOC
   REAL    AC2(MDC,MSC,MCGRD)
   REAL    AC2OLD(MDC,MSC)
   REAL    CGO(MSC,MICMAX)
   REAL    KWAVE(MSC,MICMAX)
   REAL    SPCSIG(MSC)

!  6. Local variables
!
!     ID    : Counter for directional (theta) space
!     IS    : Counter for frequency (sigma) space

   INTEGER ID,IS,NLIMIT
!     NSEG, ISEG, IDFIRST, IDLAST: the directions of the sweep as one or
!             two runs of bins (direction_segments)
   INTEGER NSEG,ISEG,IDFIRST(2),IDLAST(2)

!     DAC2MX: Maximum deviation of action density AC2 between iterations

   REAL    DAC2MX, LIM_NUM, DAC2_V(MSC)

! 13. Source text

   COUNT_LIMITS = ITEST.GE.30
   IF (MSC.GT.3) THEN
!     Vectorise the per-frequency limiter bound across IS = 1..MSC once,
!     and hoist the cached direction segments when all frequencies share
!     the same sweep sector (WINDOW%same_range).
      LIM_NUM = PNUMS(PNUMS_LIMGRW) * 0.0081
      !$OMP SIMD
      DO IS = 1, MSC
         DAC2_V(IS) = ABS(LIM_NUM / (2. * SPCSIG(IS) * (KWAVE(IS,1)**3) * CGO(IS,1)))
      END DO
      IF (WINDOW%exact_sector .AND. WINDOW%same_range .AND. .NOT.COUNT_LIMITS) THEN
         NSEG = WINDOW%nseg
         IDFIRST = WINDOW%seg_first
         IDLAST = WINDOW%seg_last
         IF (QB_LOC.LT.PNUMS(PNUMS_QBCOEF)) THEN
            DO ISEG = 1, NSEG
               DO IS = 1, MSC
                  DAC2MX = DAC2_V(IS)
                  !$OMP SIMD
                  DO ID = IDFIRST(ISEG), IDLAST(ISEG)
                     AC2(ID,IS,IGP) = MIN(MAX(AC2(ID,IS,IGP), AC2OLD(ID,IS) - DAC2MX), &
                        AC2OLD(ID,IS) + DAC2MX)
                  END DO
               END DO
            END DO
         ELSE
            DO ISEG = 1, NSEG
               DO IS = 1, MSC
                  DAC2MX = DAC2_V(IS)
                  !$OMP SIMD
                  DO ID = IDFIRST(ISEG), IDLAST(ISEG)
                     AC2(ID,IS,IGP) = MIN(AC2(ID,IS,IGP), AC2OLD(ID,IS) + DAC2MX)
                  END DO
               END DO
            END DO
         END IF
         RETURN
      END IF
      DO IS=1,MSC
         DAC2MX = DAC2_V(IS)
         NLIMIT=0
         IF (WINDOW%exact_sector) THEN
!           The bins of the sweep are exactly the directions IDCMIN(IS)
!           to IDCMAX(IS). Split inline on the common non-wrapping case and
!           clamp branchlessly so the inner loop vectorises.
            BLOCK
               INTEGER :: DLO, DHI
               REAL :: OLD_V, NEW_V, HI_V, LO_V
               DLO = WINDOW%IDCMIN(IS)
               DHI = WINDOW%IDCMAX(IS)
               IF (DHI.LT.DLO) THEN
                  NSEG = 0
               ELSE IF (DHI - DLO + 1 .GE. MDC) THEN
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
!              The number of limited bins (NFLIM, ISLMIN) is read only
!              for the report of ITEST >= 30 or IDEBUG = 1 in SWCOMP;
!              otherwise the bins are limited without counting them.
               IF (.NOT.COUNT_LIMITS) THEN
                  IF (QB_LOC.LT.PNUMS(PNUMS_QBCOEF)) THEN
                     DO ISEG=1,NSEG
                        !$OMP SIMD
                        DO ID=IDFIRST(ISEG),IDLAST(ISEG)
                           AC2(ID,IS,IGP) = MIN(MAX(AC2(ID,IS,IGP), AC2OLD(ID,IS) - DAC2MX), &
                              AC2OLD(ID,IS) + DAC2MX)
                        END DO
                     END DO
                  ELSE
                     DO ISEG=1,NSEG
                        !$OMP SIMD
                        DO ID=IDFIRST(ISEG),IDLAST(ISEG)
                           AC2(ID,IS,IGP) = MIN(AC2(ID,IS,IGP), AC2OLD(ID,IS) + DAC2MX)
                        END DO
                     END DO
                  END IF
               ELSE IF (QB_LOC.LT.PNUMS(PNUMS_QBCOEF)) THEN
                  DO ISEG=1,NSEG
                     !$OMP SIMD PRIVATE(OLD_V, HI_V, LO_V, NEW_V) REDUCTION(+:NLIMIT)
                     DO ID=IDFIRST(ISEG),IDLAST(ISEG)
                        OLD_V = AC2(ID,IS,IGP)
                        HI_V  = AC2OLD(ID,IS) + DAC2MX
                        LO_V  = AC2OLD(ID,IS) - DAC2MX
                        NEW_V = MIN(MAX(OLD_V, LO_V), HI_V)
                        AC2(ID,IS,IGP) = NEW_V
                        NLIMIT = NLIMIT + MERGE(1, 0, NEW_V.NE.OLD_V)
                     END DO
                  END DO
               ELSE
                  DO ISEG=1,NSEG
                     !$OMP SIMD PRIVATE(OLD_V, HI_V, NEW_V) REDUCTION(+:NLIMIT)
                     DO ID=IDFIRST(ISEG),IDLAST(ISEG)
                        OLD_V = AC2(ID,IS,IGP)
                        HI_V  = AC2OLD(ID,IS) + DAC2MX
                        NEW_V = MIN(OLD_V, HI_V)
                        AC2(ID,IS,IGP) = NEW_V
                        NLIMIT = NLIMIT + MERGE(1, 0, NEW_V.NE.OLD_V)
                     END DO
                  END DO
               END IF
            END BLOCK
         ELSE IF (QB_LOC.LT.PNUMS(PNUMS_QBCOEF)) THEN
            DO ID=1,MDC
               IF (ANYBIN(ID,IS)) THEN
                  IF (AC2(ID,IS,IGP).GT.AC2OLD(ID,IS)+DAC2MX) THEN
                     AC2(ID,IS,IGP)=AC2OLD(ID,IS)+DAC2MX
                     NLIMIT=NLIMIT+1
                  ELSE IF (AC2(ID,IS,IGP).LT.AC2OLD(ID,IS)-DAC2MX) THEN
                     AC2(ID,IS,IGP)=AC2OLD(ID,IS)-DAC2MX
                     NLIMIT=NLIMIT+1
                  END IF
               END IF
            END DO
         ELSE
            DO ID=1,MDC
               IF (ANYBIN(ID,IS) .AND. &
                  AC2(ID,IS,IGP).GT.AC2OLD(ID,IS)+DAC2MX) THEN
                  AC2(ID,IS,IGP)=AC2OLD(ID,IS)+DAC2MX
                  NLIMIT=NLIMIT+1
               END IF
            END DO
         END IF
         IF (NLIMIT.GT.0) THEN
            NFLIM(IGP) = NFLIM(IGP) + NLIMIT
            ISLMIN(IGP) = MIN(IS,ISLMIN(IGP))
         END IF
      END DO
   END IF
   RETURN
end subroutine PHILIM
!************************************************************************

SUBROUTINE HJLIM(AC2,AC2OLD,CGO,KWAVE,SPCSIG,ANYBIN,ISLMIN,NFLIM, &
   QB_LOC,USTAR,IGP,WINDOW)

!************************************************************************

   USE swan_stencil, ONLY: MICMAX
   USE swan_numerics
   USE swan_physical_settings
   USE swan_computational_grid
   USE swan_spectral_grid
   USE swan_math_constants
   USE swan_time, ONLY: default_time_context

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
!     40.61: Roop Lalbeharry
!
!  1. Updates
!
!     40.61, Nov. 06: New subroutine
!
!  2. Purpose
!
!     Limits the change in action density between two iterations to
!     the (directionally independent) Hersbach and Janssen (1999) limiter
!
!  3. Method
!
!     The maximum change of energy density per bin is related to
!     the (directionally independent) Hersbach and Janssen (1999) limiter
!     This change is estimated in terms of frequency and energy density as:
!
!     |D E(f,t)| = 3.0 * 1.0E-7 * g * u* * f_c * dt/ (f^4)
!
!     in which f_c is the model's cut off frequency and u* the
!     friction velocity and dt integration time step (sec)
!
!     In terms of action density and angular frequency and for deep water,
!     we have:
!
!     |D N(s,t)| = C_HJ * u* / (s^3 * k)
!
!     where C_HJ = (2.0 * PI)^2 * 3.0 * 1.0E-7 * s_c * dt and
!     u* = max(u*, g*s*_pm/s); s*_pm = 2.*PI*f*_pm; f*_pm = 5.6 * 1.0E-3
!
!     Compare with Ris's(1997, p.36) formulation for deep water:
!
!                          alpha_PM
!     |D N(s,t)| = factor ----------- ; factor = 0.1, alpha_PM = 0.0081
!                         2 s k^3 c_g
!
!     In cases where waves are breaking the dissipation of energy
!     is not limited. This is assumed to be the case when the
!     fraction of breaking waves Qb is more than 1.e-5.
!
!  4. Argument variables

   LOGICAL ANYBIN(MDC,MSC)

!     ISLMIN: Lowest sigma-index occured in applying limiter
!     NFLIM : Number of frequency use of limiter
!     QB_LOC: Local value of Qb (fraction of breaking waves)

   INTEGER ISLMIN(MCGRD), NFLIM(MCGRD)
!     IGP   : grid address of the point being computed. The caller says
!             which point this is; upstream reads it from KCGRD(1) in
!             SWCOMM3.
   INTEGER, INTENT(IN) :: IGP
   REAL    QB_LOC
   REAL    AC2(MDC,MSC,MCGRD)
   REAL    AC2OLD(MDC,MSC)
   REAL    CGO(MSC,MICMAX)
   REAL    KWAVE(MSC,MICMAX)
   REAL    SPCSIG(MSC)
   REAL    USTAR(MCGRD)

!  6. Local variables
!
!     ID    : Counter for directional (theta) space
!     IS    : Counter for frequency (sigma) space

   INTEGER ID,IS, NSEG, ISEG, IDFIRST(2), IDLAST(2), DLO, DHI
   TYPE(spectral_window_t), INTENT(IN), OPTIONAL :: WINDOW
   LOGICAL :: USE_WINDOW

!     DAC2MX: Maximum deviation of action density AC2 between iterations

   REAL    DAC2MX, UFRIC_VEL, C_HJ, SPM_NOND

! 13. Source text

   USE_WINDOW = .FALSE.
   IF (PRESENT(WINDOW)) USE_WINDOW = WINDOW%exact_sector

   C_HJ = PI2**2*3.0*1.0E-7*default_time_context%DT*SPCSIG(MSC)
   SPM_NOND = PI2 * 5.6 * 1.0E-3
   IF (MSC.GT.3) THEN
      DO IS=1,MSC
         UFRIC_VEL = MAX(USTAR(IGP), GRAV*SPM_NOND/SPCSIG(IS))
         DAC2MX=ABS((C_HJ*UFRIC_VEL)/ &
            (SPCSIG(IS)**3*KWAVE(IS,1)))
         IF (USE_WINDOW) THEN
            DLO = WINDOW%IDCMIN(IS)
            DHI = WINDOW%IDCMAX(IS)
            IF (DHI.LT.DLO) CYCLE
            CALL direction_segments(DLO, DHI, NSEG, IDFIRST, IDLAST)
            DO ISEG = 1, NSEG
               DO ID = IDFIRST(ISEG), IDLAST(ISEG)
                  IF (AC2(ID,IS,IGP).GT.AC2OLD(ID,IS)+DAC2MX) THEN
                     AC2(ID,IS,IGP)=AC2OLD(ID,IS)+DAC2MX
                     NFLIM(IGP) = NFLIM(IGP) + 1
                     ISLMIN(IGP) = MIN(IS,ISLMIN(IGP))
                  END IF
               END DO
            END DO
            IF (QB_LOC.LT.PNUMS(PNUMS_QBCOEF)) THEN
               DO ISEG = 1, NSEG
                  DO ID = IDFIRST(ISEG), IDLAST(ISEG)
                     IF (AC2(ID,IS,IGP).LT.AC2OLD(ID,IS)-DAC2MX) THEN
                        AC2(ID,IS,IGP)=AC2OLD(ID,IS)-DAC2MX
                        NFLIM(IGP) = NFLIM(IGP) + 1
                        ISLMIN(IGP) = MIN(IS,ISLMIN(IGP))
                     END IF
                  END DO
               END DO
            END IF
         ELSE
            DO ID=1,MDC
               IF (ANYBIN(ID,IS) .AND. &
                  AC2(ID,IS,IGP).GT.AC2OLD(ID,IS)+DAC2MX) THEN
                  AC2(ID,IS,IGP)=AC2OLD(ID,IS)+DAC2MX
                  NFLIM(IGP) = NFLIM(IGP) + 1
                  ISLMIN(IGP) = MIN(IS,ISLMIN(IGP))
               END IF
            END DO
            IF (QB_LOC.LT.PNUMS(PNUMS_QBCOEF)) THEN
               DO ID=1,MDC
                  IF (ANYBIN(ID,IS) .AND. &
                     AC2(ID,IS,IGP).LT.AC2OLD(ID,IS)-DAC2MX) THEN
                     AC2(ID,IS,IGP)=AC2OLD(ID,IS)-DAC2MX
                     NFLIM(IGP) = NFLIM(IGP) + 1
                     ISLMIN(IGP) = MIN(IS,ISLMIN(IGP))
                  END IF
               END DO
            END IF
         END IF
      END DO
   END IF
   RETURN
end subroutine HJLIM
!****************************************************************

SUBROUTINE RESCALE (AC2, WINDOW, NRSCAL, IGP, TESTFL, NEG_MASK)

!****************************************************************

   USE, INTRINSIC :: ISO_FORTRAN_ENV, ONLY: INT64
   USE swan_service_interfaces, ONLY: STRACE
   USE swan_computational_grid
   USE swan_spectral_grid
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
!  0. Authors
!
!     40.00: Nico Booij
!     40.23: Marcel Zijlema
!     40.30: Marcel Zijlema
!     40.41: Marcel Zijlema
!
!  1. Updates
!
!     40.00, Feb. 99: New subroutine (software moved from subroutines
!                     SOLBAND, SOLMT1 and SOLMAT
!     40.23, Aug. 02: Store number of frequency use of rescaling
!     40.30, Mar. 03: correcting indices of test point with offsets MXF, MYF
!     40.41, Oct. 04: common blocks replaced by modules, include files removed
!
!  2. Purpose
!
!     Remove negative values from a computed action density spectrum
!
!  3. Method
!
!     Make negative action densities 0 at the expense of other action densities
!     for the frequency
!
!  4. Argument variables
!
!     AC2         action densities
!     IGP         index of the grid point in the computational grid
!     WINDOW      spectral window of the grid point: maximum frequency
!                 counter in this sweep (ISSTOP) and, per frequency, the
!                 minimum and maximum counter of directions (IDCMIN,
!                 IDCMAX)

!     TESTFL : whether the grid point is a test point
   LOGICAL, INTENT(IN) :: TESTFL
   TYPE(spectral_window_t) :: WINDOW
   INTEGER, INTENT(IN) :: IGP
   REAL        AC2(MDC,MSC,MCGRD)

!     NRSCAL      Number of frequency use of rescaling

   INTEGER     NRSCAL(MCGRD)
   INTEGER(INT64), INTENT(IN), OPTIONAL :: NEG_MASK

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
!        ---
!
!     9. STRUCTURE
!
!   -------------------------------------------------------------
!   For all frequencies do
!       Make ATOT equal to integral of action density over direction
!       Make ATOTP equal to integral of positive action density
!       Determine FACTOR
!       If negative values do occur
!       Then for all directions do
!            If action density is negative
!            Then make action density =0
!            Else multiply action density by FACTOR
!   ------------------------------------------------------------
!
!     10. SOURCE
!
!************************************************************************
!
!         local variables
!
!         IS         counter of frequency
!         ID         counter of direction
!         IDDUM      uncorrected counter of direction

   INTEGER, SAVE :: IENT = 0
   INTEGER  IS      ,ID      ,IDDUM
   INTEGER :: FIRST, LAST, ISEG, NSEG, IDFIRST(2), IDLAST(2), NNEG
   INTEGER(INT64) :: MASK_L
   LOGICAL :: USE_MASK

!         ATOT       integral of action density for one frequency
!         ATOTP      integral of positive action density for one frequency
!         FACTOR

   REAL     ATOT    ,ATOTP   ,FACTOR, AVAL

!         NEGVAL      if True, there are negative values in the spectrum

   LOGICAL  NEGVAL

   IF (LTRACE) CALL STRACE (IENT,'RESCALE')

!     *** if negative action density occur rescale with a factor ***
!     *** only the sector computed is rescaled !!                ***

   USE_MASK = .FALSE.
   MASK_L = -1_INT64
   IF (PRESENT(NEG_MASK)) THEN
      IF (NEG_MASK.EQ.0_INT64) RETURN
      IF (NEG_MASK.GT.0_INT64 .AND. WINDOW%ISSTOP.LE.63) THEN
         USE_MASK = .TRUE.
         MASK_L = NEG_MASK
      END IF
   END IF

   IF (WINDOW%same_range) THEN
!     Fast path when all frequencies share one direction range: reuse the
!     cached contiguous segments (in exact sweep order, so ATOT and ATOTP
!     sum in the same order as the scalar loop below), accumulate NRSCAL
!     in a local counter, and vectorise the rescaling pass with branchless
!     MAX(0., AC2). When NEG_MASK is given, visit only the frequencies that
!     received a negative value.
      NSEG = WINDOW%nseg
      IDFIRST = WINDOW%seg_first
      IDLAST = WINDOW%seg_last
      NNEG = 0
      IF (USE_MASK) THEN
         DO WHILE (MASK_L.NE.0_INT64)
            IS = TRAILZ(MASK_L) + 1
            MASK_L = IAND(MASK_L, MASK_L - 1_INT64)
            IF (IS.GT.WINDOW%ISSTOP) EXIT

            ATOT   = 0.
            ATOTP  = 0.
            NEGVAL = .FALSE.
            DO ISEG = 1, NSEG
               DO ID = IDFIRST(ISEG), IDLAST(ISEG)
                  AVAL = AC2(ID,IS,IGP)
                  ATOT = ATOT + AVAL
                  IF (AVAL.LT.0.) THEN
                     NNEG = NNEG + 1
                     NEGVAL = .TRUE.
                  ELSE
                     ATOTP = ATOTP + AVAL
                  END IF
               END DO
            END DO

            IF (NEGVAL) THEN
               IF (ATOTP.LT.1.E-15) ATOTP = 1.E-15
               FACTOR = ATOT / ATOTP
               IF (FACTOR.GE.0.) THEN
                  DO ISEG = 1, NSEG
                     !$OMP SIMD
                     DO ID = IDFIRST(ISEG), IDLAST(ISEG)
                        AC2(ID,IS,IGP) = FACTOR * MAX(0., AC2(ID,IS,IGP))
                     END DO
                  END DO
               ELSE
                  DO ISEG = 1, NSEG
                     !$OMP SIMD
                     DO ID = IDFIRST(ISEG), IDLAST(ISEG)
                        AC2(ID,IS,IGP) = MAX(0., AC2(ID,IS,IGP))
                     END DO
                  END DO
               END IF

               IF (ITEST.GE.120 .AND. TESTFL) &
                  WRITE (PRINTF, "(' Rescale at point, Isig, Factor, ATOT, ATOTP:', 2I8, 3(1X,E11.4))") IGP, IS, &
                  FACTOR, ATOT, ATOTP
            END IF
         END DO
      ELSE
         DO IS = 1, WINDOW%ISSTOP
            IF (.NOT.ANY(AC2(IDFIRST(1):IDLAST(1),IS,IGP).LT.0.)) THEN
               IF (NSEG.EQ.1) CYCLE
               IF (.NOT.ANY(AC2(IDFIRST(2):IDLAST(2),IS,IGP).LT.0.)) CYCLE
            END IF

            ATOT   = 0.
            ATOTP  = 0.
            NEGVAL = .FALSE.
            DO ISEG = 1, NSEG
               DO ID = IDFIRST(ISEG), IDLAST(ISEG)
                  AVAL = AC2(ID,IS,IGP)
                  ATOT = ATOT + AVAL
                  IF (AVAL.LT.0.) THEN
                     NNEG = NNEG + 1
                     NEGVAL = .TRUE.
                  ELSE
                     ATOTP = ATOTP + AVAL
                  END IF
               END DO
            END DO

            IF (NEGVAL) THEN
               IF (ATOTP.LT.1.E-15) ATOTP = 1.E-15
               FACTOR = ATOT / ATOTP
               IF (FACTOR.GE.0.) THEN
                  DO ISEG = 1, NSEG
                     !$OMP SIMD
                     DO ID = IDFIRST(ISEG), IDLAST(ISEG)
                        AC2(ID,IS,IGP) = FACTOR * MAX(0., AC2(ID,IS,IGP))
                     END DO
                  END DO
               ELSE
                  DO ISEG = 1, NSEG
                     !$OMP SIMD
                     DO ID = IDFIRST(ISEG), IDLAST(ISEG)
                        AC2(ID,IS,IGP) = MAX(0., AC2(ID,IS,IGP))
                     END DO
                  END DO
               END IF

               IF (ITEST.GE.120 .AND. TESTFL) &
                  WRITE (PRINTF, "(' Rescale at point, Isig, Factor, ATOT, ATOTP:', 2I8, 3(1X,E11.4))") IGP, IS, &
                  FACTOR, ATOT, ATOTP
            END IF
         END DO
      END IF
      IF (NNEG.GT.0) NRSCAL(IGP) = NRSCAL(IGP) + NNEG
      RETURN
   END IF

   do IS = 1 , WINDOW%ISSTOP
      IF (USE_MASK) THEN
         IF (.NOT.BTEST(MASK_L, IS - 1)) CYCLE
      END IF
      FIRST = WINDOW%IDCMIN(IS)
      LAST = WINDOW%IDCMAX(IS)
      IF (FIRST.GT.LAST) CYCLE

!     The sums are only used when there is a negative bin. Check the sign
!     on each contiguous part of the sector first. If rescaling is needed,
!     sum in the original sweep order.
      IF (.NOT.USE_MASK) THEN
         IF (.NOT.ANY(AC2(MAX(1,FIRST):LAST,IS,IGP).LT.0.)) THEN
            IF (FIRST.GE.1) CYCLE
            IF (.NOT.ANY(AC2(FIRST+MDC:MDC,IS,IGP).LT.0.)) CYCLE
         END IF
      END IF

      ATOT   = 0.
      ATOTP  = 0.
      FACTOR = 0.
      NEGVAL = .FALSE.
      do IDDUM = WINDOW%IDCMIN(IS), WINDOW%IDCMAX(IS)
         ID = IDDUM
         IF (ID.LT.1) ID = ID + MDC
         IF (ID.GT.MDC) ID = ID - MDC
         ATOT = ATOT + AC2(ID,IS,IGP)
         IF ( AC2(ID,IS,IGP) .LT. 0. ) THEN
            NRSCAL(IGP) = NRSCAL(IGP) + 1
            NEGVAL = .TRUE.
         ELSE
            ATOTP = ATOTP + AC2(ID,IS,IGP)
         END IF
      end do
      IF (NEGVAL) THEN
         IF ( ATOTP .LT. 1.E-15 ) ATOTP = 1.E-15
         FACTOR = ATOT / ATOTP

!         *** rescale ***

         do IDDUM = WINDOW%IDCMIN(IS), WINDOW%IDCMAX(IS)
            ID = IDDUM
            IF (ID.LT.1) ID = ID + MDC
            IF (ID.GT.MDC) ID = ID - MDC
            IF ( AC2(ID,IS,IGP) .LT. 0.) THEN
               AC2(ID,IS,IGP) = 0.
            END IF
            IF ( FACTOR .GE. 0. ) THEN
               AC2(ID,IS,IGP) = FACTOR * AC2(ID,IS,IGP)
            ENDIF
         end do

         IF ( ITEST .GE. 120 .AND. TESTFL ) &
            WRITE (PRINTF, "(' Rescale at point, Isig, Factor, ATOT, ATOTP:', 2I8, 3(1X,E11.4))") IGP, IS, &
            FACTOR , ATOT, ATOTP
      ENDIF
   end do
   RETURN
end subroutine RESCALE
!****************************************************************

SUBROUTINE SWSIP_WORKSPACE

!  Makes the work arrays of SWSIP, one set for every OpenMP thread, once
!  for the run. SWSIP solves a system at every visit of a grid point that
!  has a current or a time-varying depth; with arrays of its own (automatic
!  arrays) every visit takes them from the heap, and under Windows all
!  threads of a program wait for one lock there. SWCOMP and SwanCompUnstruc
!  call this before their parallel region.

   USE swan_spectral_grid

   IMPLICIT NONE(TYPE, EXTERNAL)

   INTEGER :: NT, PACK_LEN
   !$ INTEGER, EXTERNAL :: OMP_GET_MAX_THREADS

   NT = 1
   !$ NT = OMP_GET_MAX_THREADS()
   PACK_LEN = 11 * (MDC + 2) * (MSC + 2)
   IF (ALLOCATED(SIP_WORK)) THEN
      IF (SIZE(SIP_WORK,1).EQ.MDC .AND. SIZE(SIP_WORK,2).EQ.MSC .AND. &
         SIZE(SIP_WORK,4).GE.NT .AND. ALLOCATED(SIP_PACK)) THEN
         IF (SIZE(SIP_PACK,1).GE.PACK_LEN .AND. SIZE(SIP_PACK,2).GE.NT) RETURN
      END IF
      DEALLOCATE(SIP_WORK, SIP_ROWS, SIP_BOUNDS)
      IF (ALLOCATED(SIP_PACK)) DEALLOCATE(SIP_PACK)
   END IF
   ALLOCATE(SIP_WORK(MDC,MSC,4,NT), SIP_ROWS(MSC,2,NT), SIP_BOUNDS(MSC,2,NT), &
      SIP_PACK(PACK_LEN,NT))

end subroutine SWSIP_WORKSPACE

!************************************************************************

SUBROUTINE CLEAR_SWSIP_WORKSPACE

!  Releases the work arrays of SWSIP with the rest of the run state
!  (SWCLME), so that a second run in the same program starts clean.

   IMPLICIT NONE(TYPE, EXTERNAL)

   IF (ALLOCATED(SIP_WORK)) DEALLOCATE(SIP_WORK)
   IF (ALLOCATED(SIP_ROWS)) DEALLOCATE(SIP_ROWS)
   IF (ALLOCATED(SIP_BOUNDS)) DEALLOCATE(SIP_BOUNDS)
   IF (ALLOCATED(SIP_PACK)) DEALLOCATE(SIP_PACK)

end subroutine CLEAR_SWSIP_WORKSPACE

!************************************************************************

LOGICAL FUNCTION SWSIP_WORKSPACE_IS_CLEAR ()

!  Whether the work arrays of SWSIP are released (see CLEAR_SWSIP_WORKSPACE)

   IMPLICIT NONE(TYPE, EXTERNAL)

   SWSIP_WORKSPACE_IS_CLEAR = .NOT.ALLOCATED(SIP_WORK) .AND. .NOT.ALLOCATED(SIP_ROWS) .AND. &
      .NOT.ALLOCATED(SIP_BOUNDS) .AND. .NOT.ALLOCATED(SIP_PACK)

end function SWSIP_WORKSPACE_IS_CLEAR

!************************************************************************

SUBROUTINE SWSIP (AC2, SYSTEM_MATRIX, AC2OLD, REPS, MAXIT, IAMOUT, INOCNV, WINDOW, IGP, st_ix1, st_iy1, &
      TESTFL, NEG_MASK)

!  Hands SWSIP_SOLVE, the SIP solver, explicit-shape views of the six
!  matrix arrays (avoiding pointer-descriptor aliasing and reloads, as in
!  SOLMAT_KERNEL) and the work arrays of the calling thread.

   USE, INTRINSIC :: ISO_FORTRAN_ENV, ONLY: INT64
   USE swan_computational_grid
   USE swan_spectral_grid

   IMPLICIT NONE(TYPE, EXTERNAL)

   LOGICAL, INTENT(IN) :: TESTFL
   INTEGER(INT64), INTENT(OUT), OPTIONAL :: NEG_MASK
   TYPE(system_matrix_t) :: SYSTEM_MATRIX
   TYPE(spectral_window_t) :: WINDOW
   INTEGER, INTENT(IN) :: IGP
   INTEGER, INTENT(IN) :: st_ix1, st_iy1
   INTEGER :: IAMOUT, INOCNV, MAXIT
   REAL    REPS
   REAL :: AC2(MDC,MSC,MCGRD), AC2OLD(MDC,MSC)
   INTEGER :: T
   !$ INTEGER, EXTERNAL :: OMP_GET_THREAD_NUM

   T = 1
   !$ T = OMP_GET_THREAD_NUM() + 1
   IF (ALLOCATED(SIP_WORK) .AND. ALLOCATED(SIP_PACK)) THEN
      IF (T.LE.SIZE(SIP_WORK,4) .AND. SIZE(SIP_WORK,1).EQ.MDC .AND. SIZE(SIP_WORK,2).EQ.MSC) THEN
         CALL SWSIP_SOLVE (AC2, SYSTEM_MATRIX%imatla, SYSTEM_MATRIX%imatda, &
            SYSTEM_MATRIX%imatua, SYSTEM_MATRIX%imatra, SYSTEM_MATRIX%imat5l, &
            SYSTEM_MATRIX%imat6u, AC2OLD, REPS, MAXIT, IAMOUT, INOCNV, WINDOW, IGP, &
            st_ix1, st_iy1, TESTFL, SIP_WORK(:,:,1,T), SIP_WORK(:,:,2,T), &
            SIP_WORK(:,:,3,T), SIP_WORK(:,:,4,T), SIP_ROWS(:,1,T), SIP_ROWS(:,2,T), &
            SIP_BOUNDS(:,1,T), SIP_BOUNDS(:,2,T), SIP_PACK(:,T), NEG_MASK=NEG_MASK)
         RETURN
      END IF
   END IF
   BLOCK
      REAL :: W(MDC,MSC,4), R(MSC,2), P(11*(MDC+2)*(MSC+2))
      INTEGER :: B(MSC,2)
      CALL SWSIP_SOLVE (AC2, SYSTEM_MATRIX%imatla, SYSTEM_MATRIX%imatda, &
         SYSTEM_MATRIX%imatua, SYSTEM_MATRIX%imatra, SYSTEM_MATRIX%imat5l, &
         SYSTEM_MATRIX%imat6u, AC2OLD, REPS, MAXIT, IAMOUT, INOCNV, WINDOW, IGP, &
         st_ix1, st_iy1, TESTFL, W(:,:,1), W(:,:,2), W(:,:,3), W(:,:,4), &
         R(:,1), R(:,2), B(:,1), B(:,2), P, NEG_MASK=NEG_MASK)
   END BLOCK

end subroutine SWSIP

!************************************************************************

SUBROUTINE SWSIP_SAME_RANGE (ND, NS, ID_MIN, ID_MAX, KLO, KHI, AC2, IMATLA, IMATDA, IMATUA, &
      IMATRA, IMAT5L, IMAT6U, REPS, MAXIT, INOCNV, IGP, &
      DA, LA, UA, L5, U6, RA, X, CD, CU, C6, R, UNIFORM_RANGE, FREQ_1D, NEG_MASK)

!  Fast path of SWSIP for a non-periodic spectral window. ID_MIN..ID_MAX
!  covers the directions of all frequencies 1..NS; frequency S has its own
!  range, the packed columns KLO(S)..KHI(S) of the ND columns. Without a
!  current every frequency has the whole range (UNIFORM_RANGE) and, without a
!  Courant limiter on Csigma, IMAT5L and IMAT6U do not depend on direction
!  (FREQ_1D), so only five 2D arrays and two 1D frequency vectors are packed.
!  With a current, a column outside the range of its frequency is packed as
!  the row x = AC2 with no coupling.
!
!  Packs the active ND x NS sector transposed into (0:NS+1, 0:ND+1) arrays
!  so that the frequency index S is stride-1 (SIMD-friendly) with a one-element
!  zero halo that eliminates all boundary branches.
!
!  First tries a SIMD-vectorized line-Jacobi solver (exact Thomas along theta,
!  vectorized across S = 1..NS), checking the exact 5-point residual against
!  EPSLIN and the 1E8 blow-up ceiling. Whenever convergence is slow, falls
!  back to exact ALFA=0 ILU(0) SIP on the same packed buffers.

   USE, INTRINSIC :: ISO_FORTRAN_ENV, ONLY: INT64
   USE swan_avx2_kernels, ONLY: avx2_enabled, swsip_same_range_avx2
   USE swan_computational_grid, ONLY: MCGRD
   USE swan_spectral_grid, ONLY: MDC, MSC, direction_segments

   IMPLICIT NONE(TYPE, EXTERNAL)

   INTEGER, INTENT(IN) :: ND, NS, ID_MIN, ID_MAX, MAXIT, IGP
   INTEGER, INTENT(IN) :: KLO(NS), KHI(NS)
   REAL, INTENT(IN) :: REPS
   INTEGER, INTENT(INOUT) :: INOCNV
   REAL, INTENT(INOUT) :: AC2(MDC,MSC,MCGRD)
   REAL, INTENT(IN) :: IMATLA(MDC,MSC), IMATDA(MDC,MSC), IMATUA(MDC,MSC), &
      IMATRA(MDC,MSC), IMAT5L(MDC,MSC), IMAT6U(MDC,MSC)
   REAL, INTENT(OUT) :: DA(0:NS+1,0:ND+1), LA(0:NS+1,0:ND+1), UA(0:NS+1,0:ND+1), &
      L5(0:NS+1,0:ND+1), U6(0:NS+1,0:ND+1), RA(0:NS+1,0:ND+1), &
      X(0:NS+1,0:ND+1), CD(0:NS+1,0:ND+1), CU(0:NS+1,0:ND+1), &
      C6(0:NS+1,0:ND+1), R(0:NS+1,0:ND+1)
   LOGICAL, INTENT(IN) :: UNIFORM_RANGE, FREQ_1D
   INTEGER(INT64), INTENT(OUT), OPTIONAL :: NEG_MASK

   REAL, PARAMETER :: SMALL = 1.E-15, UNDFLW = 1.E-15
   INTEGER :: NSEG, ISEG, IDFIRST(2), IDLAST(2), OFF(2), SEG_LEN(2)
   INTEGER :: S, K, K1, K2, W, IT, ICONV, ID, KK
   REAL :: BNORM, EPSLIN, UEPS, RNORM, RNORM_PREV, P3, CD_VAL, RV, SIG_MAX, CD_MAX, DX_MAX, DX_SUM, XMIN
   REAL :: L5_1D(NS), U6_1D(NS)
   INTEGER(INT64) :: MASK_L
   LOGICAL :: LINE_OK, ABORTED, CONVERGED, VERIFIED_RES, ANY_NEG

   IF (ID_MIN.GE.1 .AND. ID_MAX.LE.MDC) THEN
      NSEG = 1
      IDFIRST(1) = ID_MIN
      IDLAST(1) = ID_MAX
      OFF(1) = 0
      SEG_LEN(1) = ND
   ELSE
      CALL direction_segments(ID_MIN, ID_MAX, NSEG, IDFIRST, IDLAST)
      OFF(1) = 0
      SEG_LEN(1) = IDLAST(1) - IDFIRST(1) + 1
      IF (NSEG.EQ.2) THEN
         OFF(2) = SEG_LEN(1)
         SEG_LEN(2) = IDLAST(2) - IDFIRST(2) + 1
      END IF
   END IF

   IF (avx2_enabled .AND. NS.LE.64) THEN
      CALL swsip_same_range_avx2(MDC, MSC, MCGRD, ND, NS, NSEG, IDFIRST, IDLAST, OFF, SEG_LEN, &
         KLO, KHI, AC2, IMATLA, IMATDA, IMATUA, IMATRA, IMAT5L, IMAT6U, &
         REPS, MAXIT, INOCNV, IGP, UNIFORM_RANGE, FREQ_1D, &
         X, R, DA, LA, UA, L5, U6, RA, CD, CU, C6, PRESENT(NEG_MASK), MASK_L)
      IF (PRESENT(NEG_MASK)) NEG_MASK = MASK_L
      RETURN
   END IF

!     Zero only the one-element boundary halos that stencils read.
   X(0, 1:ND)    = 0.
   X(NS+1, 1:ND) = 0.
   X(1:NS, 0)    = 0.
   X(1:NS, ND+1) = 0.

   BNORM = 0.
   SIG_MAX = 0.
   IF (UNIFORM_RANGE .AND. FREQ_1D) THEN
      ID = IDFIRST(1)
      !$OMP SIMD REDUCTION(MAX:SIG_MAX)
      DO S = 1, NS
         L5_1D(S) = IMAT5L(ID, S)
         U6_1D(S) = IMAT6U(ID, S)
         SIG_MAX = MAX(SIG_MAX, ABS(L5_1D(S)), ABS(U6_1D(S)))
      END DO
      L5_1D(1)  = 0.
      U6_1D(NS) = 0.
      IF (NSEG.EQ.1) THEN
         ID = IDFIRST(1) - 1
         DO K = 1, ND - 3, 4
            !$OMP SIMD
            DO S = 1, NS
               X(S,K)    = AC2(ID+K,S,IGP);   X(S,K+1)  = AC2(ID+K+1,S,IGP)
               X(S,K+2)  = AC2(ID+K+2,S,IGP); X(S,K+3)  = AC2(ID+K+3,S,IGP)
               DA(S,K)   = IMATDA(ID+K,S);    DA(S,K+1) = IMATDA(ID+K+1,S)
               DA(S,K+2) = IMATDA(ID+K+2,S);  DA(S,K+3) = IMATDA(ID+K+3,S)
               LA(S,K)   = IMATLA(ID+K,S);    LA(S,K+1) = IMATLA(ID+K+1,S)
               LA(S,K+2) = IMATLA(ID+K+2,S);  LA(S,K+3) = IMATLA(ID+K+3,S)
               UA(S,K)   = IMATUA(ID+K,S);    UA(S,K+1) = IMATUA(ID+K+1,S)
               UA(S,K+2) = IMATUA(ID+K+2,S);  UA(S,K+3) = IMATUA(ID+K+3,S)
               RA(S,K) = IMATRA(ID+K,S)
               RA(S,K+1) = IMATRA(ID+K+1,S)
               RA(S,K+2) = IMATRA(ID+K+2,S)
               RA(S,K+3) = IMATRA(ID+K+3,S)
            END DO
         END DO
         DO K = 4 * (ND / 4) + 1, ND
            !$OMP SIMD
            DO S = 1, NS
               X(S,K)  = AC2(ID+K,S,IGP)
               DA(S,K) = IMATDA(ID+K,S)
               LA(S,K) = IMATLA(ID+K,S)
               UA(S,K) = IMATUA(ID+K,S)
               RA(S,K) = IMATRA(ID+K,S)
            END DO
         END DO
      ELSE
         DO ISEG = 1, NSEG
            ID = IDFIRST(ISEG) - 1
            DO K = 1, SEG_LEN(ISEG)
               KK = OFF(ISEG) + K
               !$OMP SIMD
               DO S = 1, NS
                  X(S,KK)  = AC2(ID+K,S,IGP)
                  DA(S,KK) = IMATDA(ID+K,S)
                  LA(S,KK) = IMATLA(ID+K,S)
                  UA(S,KK) = IMATUA(ID+K,S)
                  RA(S,KK) = IMATRA(ID+K,S)
               END DO
            END DO
         END DO
      END IF
      LA(1:NS, 1)  = 0.
      UA(1:NS, ND) = 0.
   ELSE IF (UNIFORM_RANGE) THEN
      IF (NSEG.EQ.1) THEN
         ID = IDFIRST(1) - 1
         DO K = 1, ND - 3, 4
            !$OMP SIMD REDUCTION(MAX:SIG_MAX)
            DO S = 1, NS
               X(S,K)    = AC2(ID+K,S,IGP);   X(S,K+1)  = AC2(ID+K+1,S,IGP)
               X(S,K+2)  = AC2(ID+K+2,S,IGP); X(S,K+3)  = AC2(ID+K+3,S,IGP)
               DA(S,K)   = IMATDA(ID+K,S);    DA(S,K+1) = IMATDA(ID+K+1,S)
               DA(S,K+2) = IMATDA(ID+K+2,S);  DA(S,K+3) = IMATDA(ID+K+3,S)
               LA(S,K)   = IMATLA(ID+K,S);    LA(S,K+1) = IMATLA(ID+K+1,S)
               LA(S,K+2) = IMATLA(ID+K+2,S);  LA(S,K+3) = IMATLA(ID+K+3,S)
               UA(S,K)   = IMATUA(ID+K,S);    UA(S,K+1) = IMATUA(ID+K+1,S)
               UA(S,K+2) = IMATUA(ID+K+2,S);  UA(S,K+3) = IMATUA(ID+K+3,S)
               L5(S,K)   = IMAT5L(ID+K,S);    L5(S,K+1) = IMAT5L(ID+K+1,S)
               L5(S,K+2) = IMAT5L(ID+K+2,S);  L5(S,K+3) = IMAT5L(ID+K+3,S)
               U6(S,K)   = IMAT6U(ID+K,S);    U6(S,K+1) = IMAT6U(ID+K+1,S)
               U6(S,K+2) = IMAT6U(ID+K+2,S);  U6(S,K+3) = IMAT6U(ID+K+3,S)
               RA(S,K)   = IMATRA(ID+K,S);    RA(S,K+1) = IMATRA(ID+K+1,S)
               RA(S,K+2) = IMATRA(ID+K+2,S);  RA(S,K+3) = IMATRA(ID+K+3,S)
               SIG_MAX = MAX(SIG_MAX, ABS(L5(S,K)), ABS(U6(S,K)), &
                  ABS(L5(S,K+1)), ABS(U6(S,K+1)), &
                  ABS(L5(S,K+2)), ABS(U6(S,K+2)), &
                  ABS(L5(S,K+3)), ABS(U6(S,K+3)))
            END DO
         END DO
         DO K = 4 * (ND / 4) + 1, ND
            !$OMP SIMD REDUCTION(MAX:SIG_MAX)
            DO S = 1, NS
               X(S,K)  = AC2(ID+K,S,IGP)
               DA(S,K) = IMATDA(ID+K,S)
               LA(S,K) = IMATLA(ID+K,S)
               UA(S,K) = IMATUA(ID+K,S)
               L5(S,K) = IMAT5L(ID+K,S)
               U6(S,K) = IMAT6U(ID+K,S)
               RA(S,K) = IMATRA(ID+K,S)
               SIG_MAX = MAX(SIG_MAX, ABS(L5(S,K)), ABS(U6(S,K)))
            END DO
         END DO
      ELSE
         DO ISEG = 1, NSEG
            ID = IDFIRST(ISEG) - 1
            DO K = 1, SEG_LEN(ISEG)
               KK = OFF(ISEG) + K
               !$OMP SIMD REDUCTION(MAX:SIG_MAX)
               DO S = 1, NS
                  X(S,KK)  = AC2(ID+K,S,IGP)
                  DA(S,KK) = IMATDA(ID+K,S)
                  LA(S,KK) = IMATLA(ID+K,S)
                  UA(S,KK) = IMATUA(ID+K,S)
                  L5(S,KK) = IMAT5L(ID+K,S)
                  U6(S,KK) = IMAT6U(ID+K,S)
                  RA(S,KK) = IMATRA(ID+K,S)
                  SIG_MAX = MAX(SIG_MAX, ABS(L5(S,KK)), ABS(U6(S,KK)))
               END DO
            END DO
         END DO
      END IF
      LA(1:NS, 1)  = 0.
      UA(1:NS, ND) = 0.
      L5(1, 1:ND)  = 0.
      U6(NS, 1:ND) = 0.
   ELSE
      IF (NSEG.EQ.1) THEN
         ID = IDFIRST(1) - 1
         DO K = 1, ND - 3, 4
            !$OMP SIMD
            DO S = 1, NS
               X(S,K)    = AC2(ID+K,S,IGP);   X(S,K+1)  = AC2(ID+K+1,S,IGP)
               X(S,K+2)  = AC2(ID+K+2,S,IGP); X(S,K+3)  = AC2(ID+K+3,S,IGP)
               DA(S,K)   = IMATDA(ID+K,S);    DA(S,K+1) = IMATDA(ID+K+1,S)
               DA(S,K+2) = IMATDA(ID+K+2,S);  DA(S,K+3) = IMATDA(ID+K+3,S)
               LA(S,K)   = IMATLA(ID+K,S);    LA(S,K+1) = IMATLA(ID+K+1,S)
               LA(S,K+2) = IMATLA(ID+K+2,S);  LA(S,K+3) = IMATLA(ID+K+3,S)
               UA(S,K)   = IMATUA(ID+K,S);    UA(S,K+1) = IMATUA(ID+K+1,S)
               UA(S,K+2) = IMATUA(ID+K+2,S);  UA(S,K+3) = IMATUA(ID+K+3,S)
               L5(S,K)   = IMAT5L(ID+K,S);    L5(S,K+1) = IMAT5L(ID+K+1,S)
               L5(S,K+2) = IMAT5L(ID+K+2,S);  L5(S,K+3) = IMAT5L(ID+K+3,S)
               U6(S,K)   = IMAT6U(ID+K,S);    U6(S,K+1) = IMAT6U(ID+K+1,S)
               U6(S,K+2) = IMAT6U(ID+K+2,S);  U6(S,K+3) = IMAT6U(ID+K+3,S)
               RA(S,K)   = IMATRA(ID+K,S);    RA(S,K+1) = IMATRA(ID+K+1,S)
               RA(S,K+2) = IMATRA(ID+K+2,S);  RA(S,K+3) = IMATRA(ID+K+3,S)
            END DO
         END DO
         DO K = 4 * (ND / 4) + 1, ND
            !$OMP SIMD
            DO S = 1, NS
               X(S,K)  = AC2(ID+K,S,IGP)
               DA(S,K) = IMATDA(ID+K,S)
               LA(S,K) = IMATLA(ID+K,S)
               UA(S,K) = IMATUA(ID+K,S)
               L5(S,K) = IMAT5L(ID+K,S)
               U6(S,K) = IMAT6U(ID+K,S)
               RA(S,K) = IMATRA(ID+K,S)
            END DO
         END DO
      ELSE
         DO ISEG = 1, NSEG
            ID = IDFIRST(ISEG) - 1
            DO K = 1, SEG_LEN(ISEG)
               KK = OFF(ISEG) + K
               !$OMP SIMD
               DO S = 1, NS
                  X(S,KK)  = AC2(ID+K,S,IGP)
                  DA(S,KK) = IMATDA(ID+K,S)
                  LA(S,KK) = IMATLA(ID+K,S)
                  UA(S,KK) = IMATUA(ID+K,S)
                  L5(S,KK) = IMAT5L(ID+K,S)
                  U6(S,KK) = IMAT6U(ID+K,S)
                  RA(S,KK) = IMATRA(ID+K,S)
               END DO
            END DO
         END DO
      END IF
      DO S = 1, NS
         DO K = 1, KLO(S) - 1
            DA(S,K) = 1.
            LA(S,K) = 0.
            UA(S,K) = 0.
            L5(S,K) = 0.
            U6(S,K) = 0.
            RA(S,K) = 0.
         END DO
         DO K = KHI(S) + 1, ND
            DA(S,K) = 1.
            LA(S,K) = 0.
            UA(S,K) = 0.
            L5(S,K) = 0.
            U6(S,K) = 0.
            RA(S,K) = 0.
         END DO
         LA(S,KLO(S)) = 0.
         UA(S,KHI(S)) = 0.
      END DO
      L5(1, 1:ND)  = 0.
      U6(NS, 1:ND) = 0.
      DO K = 1, ND
         !$OMP SIMD REDUCTION(+:BNORM) REDUCTION(MAX:SIG_MAX)
         DO S = 1, NS
            BNORM   = BNORM + RA(S,K)*RA(S,K)
            SIG_MAX = MAX(SIG_MAX, ABS(L5(S,K)), ABS(U6(S,K)))
         END DO
      END DO
      DO S = 1, NS
         DO K = 1, KLO(S) - 1
            RA(S,K) = X(S,K)
         END DO
         DO K = KHI(S) + 1, ND
            RA(S,K) = X(S,K)
         END DO
      END DO
   END IF

!     With the whole range at every frequency, BNORM is the sum over the packed
!     right-hand side, formed here in SIMD partial sums instead of a scalar sum
!     inside the transposing copy.
   IF (UNIFORM_RANGE) THEN
      DO K = 1, ND
         !$OMP SIMD REDUCTION(+:BNORM)
         DO S = 1, NS
            BNORM = BNORM + RA(S,K)*RA(S,K)
         END DO
      END DO
   END IF
   BNORM = SQRT(BNORM)
   EPSLIN = REPS * BNORM
   UEPS   = 1000. * UNDFLW * BNORM
   IF (EPSLIN.LT.UEPS .AND. BNORM.GT.0.) EPSLIN = UEPS

!     1D Thomas factorization along theta, vectorized across all S = 1..NS.
   CD_MAX = 0.
   !$OMP SIMD PRIVATE(CD_VAL) REDUCTION(MAX:CD_MAX)
   DO S = 1, NS
      CD_VAL  = 1. / (DA(S,1) + SMALL)
      CD(S,1) = CD_VAL
      CU(S,1) = UA(S,1) * CD_VAL
      CD_MAX  = MAX(CD_MAX, ABS(CD_VAL))
   END DO
   DO K = 2, ND
      !$OMP SIMD PRIVATE(CD_VAL) REDUCTION(MAX:CD_MAX)
      DO S = 1, NS
         CD_VAL  = 1. / (DA(S,K) - LA(S,K)*CU(S,K-1) + SMALL)
         CD(S,K) = CD_VAL
         CU(S,K) = UA(S,K) * CD_VAL
         CD_MAX  = MAX(CD_MAX, ABS(CD_VAL))
      END DO
   END DO

   ICONV = 0
   IF (SIG_MAX.EQ.0.) THEN
!     Purely tridiagonal in theta: check the initial residual first (as SIP
!     does on iteration 1), solve for the correction in one SIMD pass, and
!     skip the second residual pass whenever pivot and step bounds already
!     guarantee the direct Thomas update is finite, below 1E8 and within EPSLIN.
      RNORM = 0.
      !$OMP SIMD PRIVATE(RV) REDUCTION(+:RNORM)
      DO S = 1, NS
         RV = RA(S,1) - DA(S,1)*X(S,1) - UA(S,1)*X(S,2)
         R(S,1) = RV * CD(S,1)
         RNORM = RNORM + RV*RV
      END DO
      DO K = 2, ND
         !$OMP SIMD PRIVATE(RV) REDUCTION(+:RNORM)
         DO S = 1, NS
            RV = RA(S,K) - DA(S,K)*X(S,K) - LA(S,K)*X(S,K-1) - UA(S,K)*X(S,K+1)
            R(S,K) = (RV - LA(S,K)*R(S,K-1)) * CD(S,K)
            RNORM = RNORM + RV*RV
         END DO
      END DO
      IF (.NOT.(RNORM.LE.1.E8)) THEN
         ICONV = 0
         LINE_OK = .TRUE.
      ELSE
         DX_MAX = 0.
         DX_SUM = 0.
         !$OMP SIMD REDUCTION(MAX:DX_MAX) REDUCTION(+:DX_SUM)
         DO S = 1, NS
            X(S,ND) = X(S,ND) + R(S,ND)
            DX_MAX  = MAX(DX_MAX, ABS(R(S,ND)))
            DX_SUM  = DX_SUM + ABS(R(S,ND))
         END DO
         DO K = ND - 1, 1, -1
            !$OMP SIMD REDUCTION(MAX:DX_MAX) REDUCTION(+:DX_SUM)
            DO S = 1, NS
               R(S,K) = R(S,K) - CU(S,K)*R(S,K+1)
               X(S,K) = X(S,K) + R(S,K)
               DX_MAX = MAX(DX_MAX, ABS(R(S,K)))
               DX_SUM = DX_SUM + ABS(R(S,K))
            END DO
         END DO

         IF (CD_MAX.LE.1.E4 .AND. DX_MAX.LE.1.E2 .AND. DX_SUM.LE.1.E30 .AND. &
            RNORM.LE.1.E2 .AND. REPS.GE.1.E-5) THEN
            ICONV = 1
            LINE_OK = .TRUE.
         ELSE
            RNORM = 0.
            DO K = 1, ND
               !$OMP SIMD PRIVATE(RV) REDUCTION(+:RNORM)
               DO S = 1, NS
                  RV = RA(S,K) - DA(S,K)*X(S,K) - LA(S,K)*X(S,K-1) - UA(S,K)*X(S,K+1)
                  RNORM = RNORM + RV*RV
               END DO
            END DO
            IF (.NOT.(RNORM.LE.1.E8)) THEN
               ICONV = 0
               LINE_OK = .TRUE.
            ELSE
               RNORM = SQRT(RNORM)
               IF (RNORM.LE.UNDFLW**2 .OR. RNORM.LE.EPSLIN) THEN
                  ICONV = 1
                  LINE_OK = .TRUE.
               ELSE
                  LINE_OK = .FALSE.
               END IF
            END IF
         END IF
      END IF
   ELSE
!     Try SIMD line-Jacobi sweeps (solving exact theta lines for all S
!     simultaneously). On IT=1, an iterate whose residual is already within
!     EPSLIN still receives one Thomas correction (as in SIP) followed by a
!     safety check; on IT>=2, X already reflects at least one exact Thomas
!     solve and its residual has just been verified <= EPSLIN and <= 1E8, so
!     it is accepted immediately without an extra solve or residual pass.
      RNORM_PREV = HUGE(1.)
      LINE_OK = .TRUE.
      ABORTED = .FALSE.
      VERIFIED_RES = .FALSE.
      DO IT = 1, MIN(MAXIT, 6)
         RNORM = 0.
         IF (UNIFORM_RANGE .AND. FREQ_1D) THEN
            !$OMP SIMD PRIVATE(RV) REDUCTION(+:RNORM)
            DO S = 1, NS
               RV = RA(S,1) &
                  - DA(S,1)*X(S,1) &
                  - L5_1D(S)*X(S-1,1) &
                  - U6_1D(S)*X(S+1,1) &
                  - UA(S,1)*X(S,2)
               R(S,1) = RV * CD(S,1)
               RNORM = RNORM + RV*RV
            END DO
            DO K = 2, ND
               !$OMP SIMD PRIVATE(RV) REDUCTION(+:RNORM)
               DO S = 1, NS
                  RV = RA(S,K) &
                     - DA(S,K)*X(S,K) &
                     - L5_1D(S)*X(S-1,K) &
                     - U6_1D(S)*X(S+1,K) &
                     - LA(S,K)*X(S,K-1) &
                     - UA(S,K)*X(S,K+1)
                  R(S,K) = (RV - LA(S,K)*R(S,K-1)) * CD(S,K)
                  RNORM = RNORM + RV*RV
               END DO
            END DO
         ELSE
            !$OMP SIMD PRIVATE(RV) REDUCTION(+:RNORM)
            DO S = 1, NS
               RV = RA(S,1) &
                  - DA(S,1)*X(S,1) &
                  - L5(S,1)*X(S-1,1) &
                  - U6(S,1)*X(S+1,1) &
                  - UA(S,1)*X(S,2)
               R(S,1) = RV * CD(S,1)
               RNORM = RNORM + RV*RV
            END DO
            DO K = 2, ND
               !$OMP SIMD PRIVATE(RV) REDUCTION(+:RNORM)
               DO S = 1, NS
                  RV = RA(S,K) &
                     - DA(S,K)*X(S,K) &
                     - L5(S,K)*X(S-1,K) &
                     - U6(S,K)*X(S+1,K) &
                     - LA(S,K)*X(S,K-1) &
                     - UA(S,K)*X(S,K+1)
                  R(S,K) = (RV - LA(S,K)*R(S,K-1)) * CD(S,K)
                  RNORM = RNORM + RV*RV
               END DO
            END DO
         END IF

         IF (.NOT.(RNORM.LE.1.E8)) THEN
            IF (IT.EQ.1) THEN
               ABORTED = .TRUE.
               ICONV = 0
               LINE_OK = .TRUE.
            ELSE
               LINE_OK = .FALSE.
            END IF
            EXIT
         END IF
         RNORM = SQRT(RNORM)
         CONVERGED = RNORM.LE.UNDFLW**2 .OR. RNORM.LE.EPSLIN

         IF (IT.GE.2 .AND. CONVERGED) THEN
            ICONV = 1
            VERIFIED_RES = .TRUE.
            EXIT
         END IF

         IF (.NOT.CONVERGED .AND. IT.GE.2 .AND. RNORM.GT.0.25*RNORM_PREV) THEN
            LINE_OK = .FALSE.
            EXIT
         END IF
         RNORM_PREV = RNORM

!        DX_SUM is there because a vectorised MAX drops a NaN; a sum keeps it,
!        so a correction with a NaN in it still goes to the residual check.
!        Only the iteration that converges reads DX_MAX and DX_SUM, so the
!        others do the back substitution without them.
         IF (CONVERGED) THEN
            DX_MAX = 0.
            DX_SUM = 0.
            !$OMP SIMD REDUCTION(MAX:DX_MAX) REDUCTION(+:DX_SUM)
            DO S = 1, NS
               X(S,ND) = X(S,ND) + R(S,ND)
               DX_MAX  = MAX(DX_MAX, ABS(R(S,ND)))
               DX_SUM  = DX_SUM + ABS(R(S,ND))
            END DO
            DO K = ND - 1, 1, -1
               !$OMP SIMD REDUCTION(MAX:DX_MAX) REDUCTION(+:DX_SUM)
               DO S = 1, NS
                  R(S,K) = R(S,K) - CU(S,K)*R(S,K+1)
                  X(S,K) = X(S,K) + R(S,K)
                  DX_MAX = MAX(DX_MAX, ABS(R(S,K)))
                  DX_SUM = DX_SUM + ABS(R(S,K))
               END DO
            END DO
         ELSE
            !$OMP SIMD
            DO S = 1, NS
               X(S,ND) = X(S,ND) + R(S,ND)
            END DO
            DO K = ND - 1, 1, -1
               !$OMP SIMD
               DO S = 1, NS
                  R(S,K) = R(S,K) - CU(S,K)*R(S,K+1)
                  X(S,K) = X(S,K) + R(S,K)
               END DO
            END DO
         END IF

         IF (CONVERGED) THEN
            ICONV = 1
            IF (CD_MAX.LE.1.E4 .AND. DX_MAX.LE.1.E2 .AND. DX_SUM.LE.1.E30 .AND. &
               SIG_MAX*DX_MAX*REAL(NS*ND).LE.1.E2 .AND. RNORM.LE.1.E2) THEN
               VERIFIED_RES = .TRUE.
            END IF
            EXIT
         END IF
      END DO
      IF (.NOT.ABORTED .AND. ICONV.EQ.0) LINE_OK = .FALSE.
!     Only needed when pivot/step bounds do not already guarantee RNORM <= 1E8.
      IF (ICONV.EQ.1 .AND. .NOT.VERIFIED_RES) THEN
         CALL SAME_RANGE_RESIDUAL(RNORM)
         IF (.NOT.(RNORM.LE.1.E8)) THEN
            ICONV = 0
            LINE_OK = .FALSE.
         END IF
      END IF
   END IF

   IF (.NOT.LINE_OK) THEN
!     Restore initial X (and expand 1D L5/U6 if needed) and run exact 2D
!     ILU(0) SIP (ALFA = 0) along anti-diagonals on the same packed buffers.
!     Only the SIP sweeps below read the border cells of R.
      R(0, 1:ND)    = 0.
      R(NS+1, 1:ND) = 0.
      R(1:NS, 0)    = 0.
      R(1:NS, ND+1) = 0.
      IF (UNIFORM_RANGE .AND. FREQ_1D) THEN
         DO K = 1, ND
            L5(1:NS, K) = L5_1D(1:NS)
            U6(1:NS, K) = U6_1D(1:NS)
         END DO
      END IF
      IF (NSEG.EQ.1) THEN
         ID = IDFIRST(1) - 1
         DO K = 1, ND
            DO S = 1, NS
               X(S,K) = AC2(ID+K,S,IGP)
            END DO
         END DO
      ELSE
         DO ISEG = 1, NSEG
            ID = IDFIRST(ISEG) - 1
            DO K = 1, SEG_LEN(ISEG)
               KK = OFF(ISEG) + K
               DO S = 1, NS
                  X(S,KK) = AC2(ID+K,S,IGP)
               END DO
            END DO
         END DO
      END IF
      CU(1:NS, 0) = 0.
      C6(0, 1:ND) = 0.
      DO W = 2, ND + NS
         K1 = MAX(1, W - NS)
         K2 = MIN(ND, W - 1)
         DO K = K1, K2
            S = W - K
            P3 = DA(S,K) - L5(S,K)*C6(S-1,K) - LA(S,K)*CU(S,K-1) + SMALL
            CD_VAL = 1. / P3
            CD(S,K) = CD_VAL
            C6(S,K) = U6(S,K) * CD_VAL
            CU(S,K) = UA(S,K) * CD_VAL
         END DO
      END DO

      IT = 0
      ICONV = 0
      DO WHILE (ICONV.EQ.0 .AND. IT.LT.MAXIT)
         IT = IT + 1
         ICONV = 1
         RNORM = 0.
         DO K = 1, ND
            !$OMP SIMD PRIVATE(RV) REDUCTION(+:RNORM)
            DO S = 1, NS
               RV = RA(S,K) &
                  - DA(S,K)*X(S,K) &
                  - L5(S,K)*X(S-1,K) &
                  - U6(S,K)*X(S+1,K) &
                  - LA(S,K)*X(S,K-1) &
                  - UA(S,K)*X(S,K+1)
               R(S,K) = RV
               RNORM = RNORM + RV*RV
            END DO
         END DO

         IF (.NOT.(RNORM.LE.1.E8)) THEN
            IT = MAXIT + 1
            ICONV = 0
            EXIT
         END IF
         RNORM = SQRT(RNORM)

         DO W = 2, ND + NS
            K1 = MAX(1, W - NS)
            K2 = MIN(ND, W - 1)
            DO K = K1, K2
               S = W - K
               R(S,K) = (R(S,K) - L5(S,K)*R(S-1,K) - LA(S,K)*R(S,K-1)) * CD(S,K)
            END DO
         END DO

         DO W = ND + NS, 2, -1
            K1 = MAX(1, W - NS)
            K2 = MIN(ND, W - 1)
            DO K = K1, K2
               S = W - K
               R(S,K) = R(S,K) - C6(S,K)*R(S+1,K) - CU(S,K)*R(S,K+1)
               X(S,K) = X(S,K) + R(S,K)
            END DO
         END DO

         IF (.NOT.(RNORM.LE.UNDFLW**2 .OR. RNORM.LE.EPSLIN)) ICONV = 0
      END DO
!     The same check on the last correction of SIP: a blown-up result
!     keeps the old action density.
      IF (ICONV.EQ.1) THEN
         CALL SAME_RANGE_RESIDUAL(RNORM)
         IF (.NOT.(RNORM.LE.1.E8)) ICONV = 0
      END IF
   END IF

   MASK_L = 0_INT64
   ANY_NEG = .FALSE.
   IF (ICONV.EQ.0) THEN
      INOCNV = INOCNV + 1
      MASK_L = -1_INT64
      ANY_NEG = .TRUE.
   ELSE IF (UNIFORM_RANGE) THEN
      IF (NSEG.EQ.1) THEN
         ID = IDFIRST(1) - 1
         DO S = 1, NS
            XMIN = 0.
            DO K = 1, ND - 3, 4
               AC2(ID+K,S,IGP)   = X(S,K)
               AC2(ID+K+1,S,IGP) = X(S,K+1)
               AC2(ID+K+2,S,IGP) = X(S,K+2)
               AC2(ID+K+3,S,IGP) = X(S,K+3)
               XMIN = MIN(XMIN, MIN(X(S,K), X(S,K+1)), MIN(X(S,K+2), X(S,K+3)))
            END DO
            DO K = 4 * (ND / 4) + 1, ND
               AC2(ID+K,S,IGP) = X(S,K)
               XMIN = MIN(XMIN, X(S,K))
            END DO
            IF (XMIN.LT.0.) THEN
               IF (NS.LE.63) THEN
                  MASK_L = IBSET(MASK_L, S - 1)
               ELSE
                  ANY_NEG = .TRUE.
               END IF
            END IF
         END DO
      ELSE
         DO S = 1, NS
            XMIN = 0.
            DO ISEG = 1, NSEG
               ID = IDFIRST(ISEG) - 1
               DO K = 1, SEG_LEN(ISEG)
                  AC2(ID+K,S,IGP) = X(S,OFF(ISEG)+K)
                  XMIN = MIN(XMIN, X(S,OFF(ISEG)+K))
               END DO
            END DO
            IF (XMIN.LT.0.) THEN
               IF (NS.LE.63) THEN
                  MASK_L = IBSET(MASK_L, S - 1)
               ELSE
                  ANY_NEG = .TRUE.
               END IF
            END IF
         END DO
      END IF
   ELSE IF (NSEG.EQ.1) THEN
      ID = IDFIRST(1) - 1
      DO S = 1, NS
         XMIN = 0.
         DO K = KLO(S), KHI(S)
            AC2(ID+K,S,IGP) = X(S,K)
            XMIN = MIN(XMIN, X(S,K))
         END DO
         IF (XMIN.LT.0.) THEN
            IF (NS.LE.63) THEN
               MASK_L = IBSET(MASK_L, S - 1)
            ELSE
               ANY_NEG = .TRUE.
            END IF
         END IF
      END DO
   ELSE
      DO S = 1, NS
         XMIN = 0.
         DO ISEG = 1, NSEG
            ID = IDFIRST(ISEG) - 1
            DO K = MAX(1, KLO(S) - OFF(ISEG)), MIN(SEG_LEN(ISEG), KHI(S) - OFF(ISEG))
               AC2(ID+K,S,IGP) = X(S,OFF(ISEG)+K)
               XMIN = MIN(XMIN, X(S,OFF(ISEG)+K))
            END DO
         END DO
         IF (XMIN.LT.0.) THEN
            IF (NS.LE.63) THEN
               MASK_L = IBSET(MASK_L, S - 1)
            ELSE
               ANY_NEG = .TRUE.
            END IF
         END IF
      END DO
   END IF
   IF (PRESENT(NEG_MASK)) THEN
      IF (NS.LE.63) THEN
         NEG_MASK = MASK_L
      ELSE
         NEG_MASK = MERGE(-1_INT64, 0_INT64, ANY_NEG)
      END IF
   END IF

contains

!  Sum of squares of the residual of the five-point system for X.
subroutine SAME_RANGE_RESIDUAL(SUMSQ)
   REAL, INTENT(OUT) :: SUMSQ
   INTEGER :: S_, K_
   REAL :: RV_
   SUMSQ = 0.
   IF (UNIFORM_RANGE .AND. FREQ_1D .AND. LINE_OK) THEN
      DO K_ = 1, ND
         !$OMP SIMD PRIVATE(RV_) REDUCTION(+:SUMSQ)
         DO S_ = 1, NS
            RV_ = RA(S_,K_) &
               - DA(S_,K_)*X(S_,K_) &
               - L5_1D(S_)*X(S_-1,K_) &
               - U6_1D(S_)*X(S_+1,K_) &
               - LA(S_,K_)*X(S_,K_-1) &
               - UA(S_,K_)*X(S_,K_+1)
            SUMSQ = SUMSQ + RV_*RV_
         END DO
      END DO
   ELSE
      DO K_ = 1, ND
         !$OMP SIMD PRIVATE(RV_) REDUCTION(+:SUMSQ)
         DO S_ = 1, NS
            RV_ = RA(S_,K_) &
               - DA(S_,K_)*X(S_,K_) &
               - L5(S_,K_)*X(S_-1,K_) &
               - U6(S_,K_)*X(S_+1,K_) &
               - LA(S_,K_)*X(S_,K_-1) &
               - UA(S_,K_)*X(S_,K_+1)
            SUMSQ = SUMSQ + RV_*RV_
         END DO
      END DO
   END IF
end subroutine SAME_RANGE_RESIDUAL

end subroutine SWSIP_SAME_RANGE

!************************************************************************

SUBROUTINE SWSIP_SOLVE (AC2, IMATLA, IMATDA, IMATUA, IMATRA, IMAT5L, IMAT6U, AC2OLD, REPS, MAXIT, &
      IAMOUT, INOCNV, WINDOW, IGP, st_ix1, st_iy1, TESTFL, RES, CMATDA, CMAT6U, CMATUA, LOPERI, &
      UPPERI, IDMIN, IDMAX, PACK_BUF, NEG_MASK)

!****************************************************************

   USE, INTRINSIC :: ISO_FORTRAN_ENV, ONLY: INT64
   USE swan_service_interfaces, ONLY: STRACE
   USE swan_computational_grid
   USE swan_spectral_grid
   USE swan_physics_selection, ONLY: ICUR
   USE swan_numerics, ONLY: PNUMS, PNUMS_LCSON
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
!     40.30: Marcel Zijlema
!     40.41: Marcel Zijlema
!
!  1. Updates
!
!     40.23, Oct. 02: New subroutine
!     40.30, Mar. 03: introduction distributed-memory approach using MPI
!     40.41, Mar. 04: parameter ALFA set to 0.0, extra test output
!                     and some corrections if SECTOR=0
!     40.41, Oct. 04: common blocks replaced by modules, include files removed
!
!  2. Purpose
!
!     Solves penta-diagonal system of equations in
!     spectral space by means of Stone's SIP solver
!
!  4. Argument variables
!
!     AC2         action density
!     AC2OLD      action density at previous iteration
!     IAMOUT      control parameter indicating the amount of
!                 output required
!                 0: no output
!                 1: only fatal errors will be printed
!                 2: gives output concerning the iteration process
!                 3: additional information about the iteration
!                    is printed
!     IGP         index of the grid point in the computational grid
!     INOCNV      integer indicating number of grid points in which
!                 solver does not converged
!     MAXIT       the maximum number of iterations to be performed in
!                 the linear solver
!     REPS        accuracy with respect to the right-hand side used
!                 in the following termination criterion:
!
!                 ||b-Ax || < reps*||b||
!                       k
!     ST_IX1      x-index of the grid point (for messages)
!     ST_IY1      y-index of the grid point (for messages)
!     SYSTEM_MATRIX  coefficients of the system of equations, each an
!                 array (ID,IS): main diagonal (IMATDA), lower and upper
!                 diagonal in theta-space (IMATLA, IMATUA), lower and
!                 upper diagonal in sigma-space (IMAT5L, IMAT6U) and
!                 right-hand side (IMATRA)
!     WINDOW      spectral window of the grid point: minimum and maximum
!                 counter in directional space (IDCMIN, IDCMAX), minimum
!                 and maximum direction that is propagated within a sweep
!                 (IDDLOW, IDDTOP) and maximum frequency counter in a
!                 sweep (ISSTOP)

!     TESTFL : whether the grid point is a test point
   LOGICAL, INTENT(IN) :: TESTFL
   INTEGER(INT64), INTENT(OUT), OPTIONAL :: NEG_MASK
   REAL, INTENT(IN) :: IMATLA(MDC,MSC), IMATDA(MDC,MSC), IMATUA(MDC,MSC), &
      IMATRA(MDC,MSC), IMAT5L(MDC,MSC), IMAT6U(MDC,MSC)
   TYPE(spectral_window_t) :: WINDOW
   INTEGER, INTENT(IN) :: IGP
   INTEGER, INTENT(IN) :: st_ix1, st_iy1
   INTEGER :: IAMOUT, INOCNV, MAXIT
   REAL    REPS
   REAL :: AC2(MDC,MSC,MCGRD), AC2OLD(MDC,MSC)
   REAL :: PACK_BUF(:)

!  5. Parameter variables
!
!     SMALL :     a small number
!     UNDFLW :    smallest number the accuracy test may rely on

   REAL, PARAMETER :: SMALL=1.E-15
   REAL, PARAMETER :: UNDFLW=1.E-15

!  6. Local variables
!
!     BNORM :     2-norm of right-hand side vector
!     CMAT6U:     coefficients of upper diagonal in sigma-space
!                 obtained by an incomplete lower-upper factorization
!     CMATDA:     coefficients of main diagonal obtained by an
!                 incomplete lower-upper factorization
!     CMATUA:     coefficients of upper diagonal in theta-space
!                 obtained by an incomplete lower-upper factorization
!     EPSLIN:     required accuracy in the linear solver
!     ICONV :     indicator for convergence (1=yes, 0=no)
!     ID    :     loop counter
!     IDDL  :     minimum counter in theta-space of modulo MDC
!     IDDT  :     maximum counter in theta-space of modulo MDC
!     IDDUM :     loop counter
!     IDM   :     index of point ID-1
!     IDMAX :     local array of maximum counter in theta-space
!     IDMIN :     local array of minimum counter in theta-space
!     IDP   :     index of point ID+1
!     IENT  :     number of entries
!     IS    :     loop counter
!     ISM   :     index of point IS-1
!     ISP   :     index of point IS+1
!     IT    :     iteration count
!     LOPERI:     auxiliary vector meant for computation in
!                 periodic theta-space
!     P3    :     auxiliary factor
!     RES   :     the residual vector
!     RNORM :     2-norm of residual vector
!     RNRM0 :     2-norm of initial residual vector
!     UEPS  :     minimal accuracy based on machine precision
!     UPPERI:     auxiliary vector meant for computation in
!                 periodic theta-space

   INTEGER, SAVE :: IENT = 0
   INTEGER ICONV, ID, IDDL, IDDT, IDDUM, IDM, IDP, &
      IS, ISM, ISP, IT, NS, ND, ID_MIN, ID_MAX, STRIDE, SHIFT, CREF
   LOGICAL :: ANY_PERIODIC, SAME_RANGE, UNIFORM_RANGE, FREQ_1D
!     IDMIN, IDMAX, RES, CMATDA, CMAT6U, CMATUA, LOPERI and UPPERI are
!     work arrays of the calling thread (see SWSIP)
   INTEGER IDMIN(MSC), IDMAX(MSC)
   REAL    BNORM, EPSLIN, P3, RNORM, RNRM0, UEPS, CD_VAL
   REAL    RES(MDC,MSC)   , CMATDA(MDC,MSC), &
      CMAT6U(MDC,MSC), CMATUA(MDC,MSC), &
      LOPERI(MSC)    , UPPERI(MSC)

!  7. Common blocks used
!
!
!  8. Subroutines used
!
!     STRACE           Tracing routine for debugging
!
!  9. Subroutines calling
!
!     SWOMPU  (in SWANCOM1)
!
! 12. Structure
!
!     The system of equations is solved using an incomplete
!     factorization technique called Strongly Implicit Procedure
!     (SIP) as described in
!
!     H.L. Stone
!     Iterative solution of implicit approximations of
!     multidimensional partial differential equations
!     SIAM J. of Numer. Anal., vol. 5, 530-558, 1968
!
!     This method constructs an incomplete lower-upper factorization
!     that has the same sparsity as the original matrix. Hereby, a
!     parameter alfa is used, which is 0.0 in SWAN (40.41), so the
!     lower factors equal IMAT5L and IMATLA directly.
!
!     Afterward, the resulting system is solved in an iterative manner
!     by forward and backward substitutions.
!
! 13. Source text

   IF (LTRACE) CALL STRACE (IENT,'SWSIP')

   IF (PRESENT(NEG_MASK)) NEG_MASK = -1_INT64

   NS = WINDOW%ISSTOP
!     Fast path when every frequency shares the same non-periodic direction
!     range (always true without a current, and common with one): avoid the
!     NINT/division wrap-shift loops and pass UNIFORM_RANGE to SWSIP_SAME_RANGE.
   ID_MIN = WINDOW%IDCMIN(1)
   ID_MAX = WINDOW%IDCMAX(1)
   ND = ID_MAX - ID_MIN + 1
   UNIFORM_RANGE = NS.GE.2 .AND. MAXIT.GE.1 .AND. IAMOUT.EQ.0 .AND. &
      .NOT.(TESTFL .AND. ITEST.GE.120) .AND. &
      ND.GE.2 .AND. ND.LT.MDC .AND. .NOT.(ID_MIN.EQ.1 .AND. ID_MAX.EQ.MDC)
   IF (UNIFORM_RANGE .AND. .NOT.WINDOW%same_range) THEN
      DO IS = 2, NS
         IF (WINDOW%IDCMIN(IS).NE.ID_MIN .OR. WINDOW%IDCMAX(IS).NE.ID_MAX) THEN
            UNIFORM_RANGE = .FALSE.
            EXIT
         END IF
      END DO
   END IF
   IF (UNIFORM_RANGE) THEN
      FREQ_1D = ICUR.EQ.0 .AND. INT(PNUMS(PNUMS_LCSON)).NE.1 .AND. &
         WINDOW%exact_sector .AND. NS.EQ.MSC
      STRIDE = (ND + 2) * (NS + 2)
      CALL SWSIP_SAME_RANGE (ND, NS, ID_MIN, ID_MAX, IDMIN, IDMAX, AC2, IMATLA, IMATDA, &
         IMATUA, IMATRA, IMAT5L, IMAT6U, REPS, MAXIT, INOCNV, IGP, &
         PACK_BUF(1           :  STRIDE), &
         PACK_BUF(STRIDE+1    :2*STRIDE), &
         PACK_BUF(2*STRIDE+1  :3*STRIDE), &
         PACK_BUF(3*STRIDE+1  :4*STRIDE), &
         PACK_BUF(4*STRIDE+1  :5*STRIDE), &
         PACK_BUF(5*STRIDE+1  :6*STRIDE), &
         PACK_BUF(6*STRIDE+1  :7*STRIDE), &
         PACK_BUF(7*STRIDE+1  :8*STRIDE), &
         PACK_BUF(8*STRIDE+1  :9*STRIDE), &
         PACK_BUF(9*STRIDE+1  :10*STRIDE), &
         PACK_BUF(10*STRIDE+1 :11*STRIDE), &
         .TRUE., FREQ_1D, NEG_MASK=NEG_MASK)
      RETURN
   END IF

   ANY_PERIODIC = .FALSE.
   DO IS = 1, NS
      IF ( WINDOW%IDCMIN(IS).EQ.1 .AND. WINDOW%IDCMAX(IS).EQ.MDC ) THEN
         UPPERI(IS) = IMATLA(  1,IS)
         LOPERI(IS) = IMATUA(MDC,IS)
         ANY_PERIODIC = .TRUE.
      ELSE
         UPPERI(IS) = 0.
         LOPERI(IS) = 0.
      END IF
      IF ( WINDOW%IDCMIN(IS).LE.WINDOW%IDCMAX(IS) ) THEN
         IDMIN(IS) = WINDOW%IDCMIN(IS)
         IDMAX(IS) = WINDOW%IDCMAX(IS)
      ELSE
         IDMIN(IS) = 1
         IDMAX(IS) = MDC
      END IF
   END DO

!     The packed solver takes every system whose frequencies each have a
!     range of at least two directions, none of them the full circle, and
!     whose ranges together cover less than the circle.
   SAME_RANGE = (.NOT.ANY_PERIODIC) .AND. NS.GE.2 .AND. MAXIT.GE.1 .AND. &
      IAMOUT.EQ.0 .AND. .NOT.(TESTFL .AND. ITEST.GE.120)
   ID_MIN = IDMIN(1)
   ID_MAX = IDMAX(1)
   CREF = IDMIN(1) + IDMAX(1)
   IF (SAME_RANGE) THEN
      DO IS = 1, NS
         IF (WINDOW%IDCMIN(IS).GE.WINDOW%IDCMAX(IS)) THEN
            SAME_RANGE = .FALSE.
            EXIT
         END IF
         SHIFT = IDMIN(IS) + IDMAX(IS) - CREF
         IF (SHIFT.GE.MDC) THEN
            SHIFT = MDC
         ELSE IF (SHIFT.LE.-MDC) THEN
            SHIFT = -MDC
         ELSE
            SHIFT = 0
         END IF
         ID_MIN = MIN(ID_MIN, IDMIN(IS) - SHIFT)
         ID_MAX = MAX(ID_MAX, IDMAX(IS) - SHIFT)
      END DO
   END IF
   ND = ID_MAX - ID_MIN + 1
   IF (SAME_RANGE) SAME_RANGE = ND.GE.2 .AND. ND.LT.MDC

   IF (SAME_RANGE) THEN
!     From here IDMIN and IDMAX hold the first and last packed column of
!     each frequency.
      DO IS = 1, NS
         SHIFT = IDMIN(IS) + IDMAX(IS) - CREF
         IF (SHIFT.GE.MDC) THEN
            SHIFT = MDC
         ELSE IF (SHIFT.LE.-MDC) THEN
            SHIFT = -MDC
         ELSE
            SHIFT = 0
         END IF
         IDMAX(IS) = IDMAX(IS) - SHIFT - ID_MIN + 1
         IDMIN(IS) = IDMIN(IS) - SHIFT - ID_MIN + 1
      END DO
      STRIDE = (ND + 2) * (NS + 2)
      CALL SWSIP_SAME_RANGE (ND, NS, ID_MIN, ID_MAX, IDMIN, IDMAX, AC2, IMATLA, IMATDA, &
         IMATUA, IMATRA, IMAT5L, IMAT6U, REPS, MAXIT, INOCNV, IGP, &
         PACK_BUF(1           :  STRIDE), &
         PACK_BUF(STRIDE+1    :2*STRIDE), &
         PACK_BUF(2*STRIDE+1  :3*STRIDE), &
         PACK_BUF(3*STRIDE+1  :4*STRIDE), &
         PACK_BUF(4*STRIDE+1  :5*STRIDE), &
         PACK_BUF(5*STRIDE+1  :6*STRIDE), &
         PACK_BUF(6*STRIDE+1  :7*STRIDE), &
         PACK_BUF(7*STRIDE+1  :8*STRIDE), &
         PACK_BUF(8*STRIDE+1  :9*STRIDE), &
         PACK_BUF(9*STRIDE+1  :10*STRIDE), &
         PACK_BUF(10*STRIDE+1 :11*STRIDE), &
         .FALSE., .FALSE., NEG_MASK=NEG_MASK)
      RETURN
   END IF

!     --- general path (varying direction range per frequency, periodic
!         circle, diagnostic printout, or tiny 1-bin dimension).
!         Only RES and CMAT6U can be read across adjacent frequencies
!         outside the other frequency's range, so only those two need zeroing.

   RES(:,1:NS)    = 0.
   CMAT6U(:,1:NS) = 0.

   IT    = 0
   ICONV = 0

!     --- construct L and U matrices (ALFA = 0: L uses IMAT5L, IMATLA directly)

   BNORM = 0.

   IS = 1
   ID = MOD ( IDMIN(IS) - 1 + MDC , MDC ) + 1
   CD_VAL = 1. / (IMATDA(ID,IS) + SMALL)
   CMATDA(ID,IS) = CD_VAL
   CMAT6U(ID,IS) = IMAT6U(ID,IS) * CD_VAL
   CMATUA(ID,IS) = IMATUA(ID,IS) * CD_VAL
   BNORM = BNORM + IMATRA(ID,IS) * IMATRA(ID,IS)

   DO IDDUM = IDMIN(IS)+1, IDMAX(IS)
      IDM = ID
      ID  = ID + 1
      IF (ID.GT.MDC) ID = 1

      P3 = IMATDA(ID,IS) - IMATLA(ID,IS)*CMATUA(IDM,IS) + SMALL
      CD_VAL = 1. / P3
      CMATDA(ID,IS) = CD_VAL
      CMAT6U(ID,IS) = IMAT6U(ID,IS) * CD_VAL
      CMATUA(ID,IS) = IMATUA(ID,IS) * CD_VAL
      BNORM = BNORM + IMATRA(ID,IS) * IMATRA(ID,IS)
   END DO

   DO IS = 2, NS
      ISM = IS - 1

      ID = MOD ( IDMIN(IS) - 1 + MDC , MDC ) + 1
      P3 = IMATDA(ID,IS) - IMAT5L(ID,IS)*CMAT6U(ID,ISM) + SMALL
      CD_VAL = 1. / P3
      CMATDA(ID,IS) = CD_VAL
      CMAT6U(ID,IS) = IMAT6U(ID,IS) * CD_VAL
      CMATUA(ID,IS) = IMATUA(ID,IS) * CD_VAL
      BNORM = BNORM + IMATRA(ID,IS) * IMATRA(ID,IS)

      DO IDDUM = IDMIN(IS)+1, IDMAX(IS)
         IDM = ID
         ID  = ID + 1
         IF (ID.GT.MDC) ID = 1

         P3 = IMATDA(ID,IS) - IMAT5L(ID,IS)*CMAT6U(ID,ISM) &
            - IMATLA(ID,IS)*CMATUA(IDM,IS) + SMALL
         CD_VAL = 1. / P3
         CMATDA(ID,IS) = CD_VAL
         CMAT6U(ID,IS) = IMAT6U(ID,IS) * CD_VAL
         CMATUA(ID,IS) = IMATUA(ID,IS) * CD_VAL
         BNORM = BNORM + IMATRA(ID,IS) * IMATRA(ID,IS)
      END DO
   END DO
   BNORM = SQRT(BNORM)

   EPSLIN = REPS*BNORM
   UEPS   = 1000.*UNDFLW*BNORM
   IF ( EPSLIN.LT.UEPS .AND. BNORM.GT.0. ) THEN
      IF ( IAMOUT.GE.1 ) THEN
         WRITE (PRINTF,'(A)') &
            ' ++ SWSIP: the required accuracy is too small'
         WRITE (PRINTF,*) &
            '           required accuracy    = ',EPSLIN
         WRITE (PRINTF,*) &
            '           appropriate accuracy = ',UEPS
      END IF
      EPSLIN = UEPS
   END IF

!     --- solve the system by forward and backward substitutions
!         in an iterative manner

   sip_iterations: DO WHILE ( ICONV.EQ.0 .AND. IT.LT.MAXIT )

      IT    = IT + 1
      ICONV = 1
      RNORM = 0.

      IS  = 1
      ISP = IS + 1

      IDDL = MOD ( IDMIN(IS) - 1 + MDC , MDC ) + 1
      IDDT = MOD ( IDMAX(IS) - 1 + MDC , MDC ) + 1
      ID   = IDDL
      IDP  = ID + 1
      IF (IDP.GT.MDC) IDP = 1

      RES(ID,IS) = IMATRA(ID,IS) &
         - IMATDA(ID,IS)*AC2(ID ,IS ,IGP) &
         - IMAT6U(ID,IS)*AC2(ID ,ISP,IGP) &
         - IMATUA(ID,IS)*AC2(IDP,IS ,IGP) &
         - UPPERI(IS)*AC2(IDDT,IS,IGP)
      RNORM = RNORM + RES(ID,IS)*RES(ID,IS)
      RES(ID,IS) = RES(ID,IS)*CMATDA(ID,IS)

      DO IDDUM = IDMIN(IS)+1, IDMAX(IS)-1
         IDM = ID
         ID  = IDP
         IDP = ID + 1
         IF (IDP.GT.MDC) IDP = 1

         RES(ID,IS) = IMATRA(ID,IS) &
            - IMATDA(ID,IS)*AC2(ID ,IS ,IGP) &
            - IMAT6U(ID,IS)*AC2(ID ,ISP,IGP) &
            - IMATLA(ID,IS)*AC2(IDM,IS ,IGP) &
            - IMATUA(ID,IS)*AC2(IDP,IS ,IGP)
         RNORM = RNORM + RES(ID,IS)*RES(ID,IS)
         RES(ID,IS) = (RES(ID,IS) - IMATLA(ID,IS)*RES(IDM,IS))*CMATDA(ID,IS)
      END DO

      IDM = ID
!        A row of one bin: upstream works it out again here, with the bin
!        below it as lower neighbour, and counts its residual twice.
      IF (IDMAX(IS).EQ.IDMIN(IS)) IDM = MOD ( ID - 2 + MDC , MDC ) + 1
      ID  = IDDT
      RES(ID,IS) = IMATRA(ID,IS) &
         - IMATDA(ID,IS)*AC2(ID ,IS ,IGP) &
         - IMAT6U(ID,IS)*AC2(ID ,ISP,IGP) &
         - IMATLA(ID,IS)*AC2(IDM,IS ,IGP) &
         - LOPERI(IS)*AC2(IDDL,IS,IGP)
      RNORM = RNORM + RES(ID,IS)*RES(ID,IS)
      RES(ID,IS) = (RES(ID,IS) - IMATLA(ID,IS)*RES(IDM,IS))*CMATDA(ID,IS)

      DO IS = 2, NS-1
         ISM = IS - 1
         ISP = IS + 1

         IDDL = MOD ( IDMIN(IS) - 1 + MDC , MDC ) + 1
         IDDT = MOD ( IDMAX(IS) - 1 + MDC , MDC ) + 1
         ID   = IDDL
         IDP  = ID + 1
         IF (IDP.GT.MDC) IDP = 1

         RES(ID,IS) = IMATRA(ID,IS) &
            - IMATDA(ID,IS)*AC2(ID ,IS ,IGP) &
            - IMAT5L(ID,IS)*AC2(ID ,ISM,IGP) &
            - IMAT6U(ID,IS)*AC2(ID ,ISP,IGP) &
            - IMATUA(ID,IS)*AC2(IDP,IS ,IGP) &
            - UPPERI(IS)*AC2(IDDT,IS,IGP)
         RNORM = RNORM + RES(ID,IS)*RES(ID,IS)
         RES(ID,IS) = (RES(ID,IS) - IMAT5L(ID,IS)*RES(ID,ISM))*CMATDA(ID,IS)

         DO IDDUM = IDMIN(IS)+1, IDMAX(IS)-1
            IDM = ID
            ID  = IDP
            IDP = ID + 1
            IF (IDP.GT.MDC) IDP = 1

            RES(ID,IS) = IMATRA(ID,IS) &
               - IMATDA(ID,IS)*AC2(ID ,IS ,IGP) &
               - IMAT5L(ID,IS)*AC2(ID ,ISM,IGP) &
               - IMAT6U(ID,IS)*AC2(ID ,ISP,IGP) &
               - IMATLA(ID,IS)*AC2(IDM,IS ,IGP) &
               - IMATUA(ID,IS)*AC2(IDP,IS ,IGP)
            RNORM = RNORM + RES(ID,IS)*RES(ID,IS)
            RES(ID,IS) = (RES(ID,IS) - IMAT5L(ID,IS)*RES(ID ,ISM) &
               - IMATLA(ID,IS)*RES(IDM,IS ))*CMATDA(ID,IS)
         END DO

         IDM = ID
!        A row of one bin: upstream works it out again here, with the bin
!        below it as lower neighbour, and counts its residual twice.
         IF (IDMAX(IS).EQ.IDMIN(IS)) IDM = MOD ( ID - 2 + MDC , MDC ) + 1
         ID  = IDDT
         RES(ID,IS) = IMATRA(ID,IS) &
            - IMATDA(ID,IS)*AC2(ID ,IS ,IGP) &
            - IMAT5L(ID,IS)*AC2(ID ,ISM,IGP) &
            - IMAT6U(ID,IS)*AC2(ID ,ISP,IGP) &
            - IMATLA(ID,IS)*AC2(IDM,IS ,IGP) &
            - LOPERI(IS)*AC2(IDDL,IS,IGP)
         RNORM = RNORM + RES(ID,IS)*RES(ID,IS)
         RES(ID,IS) = (RES(ID,IS) - IMAT5L(ID,IS)*RES(ID ,ISM) &
            - IMATLA(ID,IS)*RES(IDM,IS ))*CMATDA(ID,IS)

      END DO

      IS  = NS
      ISM = IS - 1

      IDDL = MOD ( IDMIN(IS) - 1 + MDC , MDC ) + 1
      IDDT = MOD ( IDMAX(IS) - 1 + MDC , MDC ) + 1
      ID   = IDDL
      IDP  = ID + 1
      IF (IDP.GT.MDC) IDP = 1

      RES(ID,IS) = IMATRA(ID,IS) &
         - IMATDA(ID,IS)*AC2(ID ,IS ,IGP) &
         - IMAT5L(ID,IS)*AC2(ID ,ISM,IGP) &
         - IMATUA(ID,IS)*AC2(IDP,IS ,IGP) &
         - UPPERI(IS)*AC2(IDDT,IS,IGP)
      RNORM = RNORM + RES(ID,IS)*RES(ID,IS)
      RES(ID,IS) = (RES(ID,IS) - IMAT5L(ID,IS)*RES(ID,ISM))*CMATDA(ID,IS)

      DO IDDUM = IDMIN(IS)+1, IDMAX(IS)-1
         IDM = ID
         ID  = IDP
         IDP = ID + 1
         IF (IDP.GT.MDC) IDP = 1

         RES(ID,IS) = IMATRA(ID,IS) &
            - IMATDA(ID,IS)*AC2(ID ,IS ,IGP) &
            - IMAT5L(ID,IS)*AC2(ID ,ISM,IGP) &
            - IMATLA(ID,IS)*AC2(IDM,IS ,IGP) &
            - IMATUA(ID,IS)*AC2(IDP,IS ,IGP)
         RNORM = RNORM + RES(ID,IS)*RES(ID,IS)
         RES(ID,IS) = (RES(ID,IS) - IMAT5L(ID,IS)*RES(ID ,ISM) &
            - IMATLA(ID,IS)*RES(IDM,IS ))*CMATDA(ID,IS)
      END DO

      IDM = ID
!        A row of one bin: upstream works it out again here, with the bin
!        below it as lower neighbour, and counts its residual twice.
      IF (IDMAX(IS).EQ.IDMIN(IS)) IDM = MOD ( ID - 2 + MDC , MDC ) + 1
      ID  = IDDT
      RES(ID,IS) = IMATRA(ID,IS) &
         - IMATDA(ID,IS)*AC2(ID ,IS ,IGP) &
         - IMAT5L(ID,IS)*AC2(ID ,ISM,IGP) &
         - IMATLA(ID,IS)*AC2(IDM,IS ,IGP) &
         - LOPERI(IS)*AC2(IDDL,IS,IGP)
      RNORM = RNORM + RES(ID,IS)*RES(ID,IS)
      RES(ID,IS) = (RES(ID,IS) - IMAT5L(ID,IS)*RES(ID ,ISM) &
         - IMATLA(ID,IS)*RES(IDM,IS ))*CMATDA(ID,IS)

      IF ( .NOT.(RNORM.LE.1.E8) ) THEN
         IT = MAXIT + 1
         ICONV = 0
         CYCLE sip_iterations
      END IF
      RNORM=SQRT(RNORM)
      IF ( IAMOUT.EQ.3 .AND. IT.EQ.1 ) RNRM0 = RNORM

      IF ( IAMOUT.EQ.2 ) THEN
         WRITE (PRINTF,'(A,I3,A,E12.6)') &
            ' ++ SWSIP: iter = ',IT,'    res = ',RNORM
      END IF

      IS = NS
      ID = MOD ( IDMAX(IS) - 1 + MDC , MDC ) + 1
      AC2(ID,IS,IGP) = AC2(ID,IS,IGP) + RES(ID,IS)

      DO IDDUM = IDMAX(IS)-1, IDMIN(IS), -1
         IDP = ID
         ID  = ID - 1
         IF (ID.LT.1) ID = MDC

         RES(ID,IS) = RES(ID,IS) - CMATUA(ID,IS)*RES(IDP,IS)
         AC2(ID,IS,IGP) = AC2(ID,IS,IGP) + RES(ID,IS)
      END DO

      DO IS = NS-1, 1, -1
         ISP = IS + 1

         ID = MOD ( IDMAX(IS) - 1 + MDC , MDC ) + 1
         RES(ID,IS) = RES(ID,IS) - CMAT6U(ID,IS)*RES(ID,ISP)
         AC2(ID,IS,IGP) = AC2(ID,IS,IGP) + RES(ID,IS)

         DO IDDUM = IDMAX(IS)-1, IDMIN(IS), -1
            IDP = ID
            ID  = ID - 1
            IF (ID.LT.1) ID = MDC

            RES(ID,IS) = RES(ID,IS) - CMAT6U(ID,IS)*RES(ID ,ISP) &
               - CMATUA(ID,IS)*RES(IDP,IS )
            AC2(ID,IS,IGP) = AC2(ID,IS,IGP) + RES(ID,IS)
         END DO
      END DO

      IF ( .NOT.(RNORM.LE.UNDFLW**2 .OR. RNORM.LE.EPSLIN) ) ICONV = 0
   END DO sip_iterations

!     --- investigate the reason to stop

   IF ( ICONV.EQ.0 ) THEN
      DO IS = 1, NS
         DO IDDUM = IDMIN(IS), IDMAX(IS)
            ID = MOD ( IDDUM - 1 + MDC , MDC ) + 1
            AC2(ID,IS,IGP) = AC2OLD(ID,IS)
         END DO
      END DO
      INOCNV = INOCNV + 1
   END IF
   IF ( ICONV.EQ.0 .AND. IAMOUT.GE.1 ) THEN
      IF (ERRPTS.GT.0.AND.IAMMASTER) THEN
         WRITE(ERRPTS,"(I4,1X,I4,1X,I2)") st_ix1+MXF-1, st_iy1+MYF-1, 2
      END IF
      WRITE (PRINTF,'(A,I5,A,I5,A)') &
         ' ++ SWSIP: no convergence in grid point (', &
         st_ix1+MXF-1,',',st_iy1+MYF-1,')'
      WRITE (PRINTF,'(A,I3)') &
         '           total number of iterations     = ',IT
      WRITE (PRINTF,'(A,E12.6)') &
         '           2-norm of the residual         = ',RNORM
      WRITE (PRINTF,'(A,E12.6)') &
         '           required accuracy              = ',EPSLIN
   ELSE IF ( IAMOUT.EQ.3 ) THEN
      WRITE (PRINTF,'(A,E12.6)') &
         ' ++ SWSIP: 2-norm of the initial residual = ',RNRM0
      WRITE (PRINTF,'(A,I3)') &
         '           total number of iterations     = ',IT
      WRITE (PRINTF,'(A,E12.6)') &
         '           2-norm of the residual         = ',RNORM
   END IF

!     --- test output

   IF ( TESTFL .AND. ITEST.GE.120 ) THEN
      WRITE(PRTEST,*)
      WRITE(PRTEST,*) '  Subroutine SWSIP'
      WRITE(PRTEST,*)
      WRITE(PRTEST,"(' SWSIP : POINT MDC MSC              :',3I5)") IGP, MDC, MSC
      WRITE(PRTEST,"(' SWSIP : IDDLOW IDDTOP ISSTOP       :',3I4)") WINDOW%IDDLOW, WINDOW%IDDTOP, WINDOW%ISSTOP
      WRITE(PRTEST,*)
      WRITE(PRTEST,*) ' coefficients of matrix and rhs  '
      WRITE(PRTEST,*)
      WRITE(PRTEST,'(A111)') &
         ' IS ID         IMATLA         IMATDA'// &
         '         IMATUA         IMATRA         IMAT5L'// &
         '         IMAT6U            AC2'
      DO IDDUM = WINDOW%IDDLOW, WINDOW%IDDTOP
         ID = IDDUM
         IF (ID.LT.1) ID = ID + MDC
         IF (ID.GT.MDC) ID = ID - MDC
         DO IS = 1, WINDOW%ISSTOP
            WRITE(PRTEST,"(2I3,7E15.7)") IS, ID, &
               IMATLA(ID,IS), IMATDA(ID,IS), &
               IMATUA(ID,IS), IMATRA(ID,IS), &
               IMAT5L(ID,IS), IMAT6U(ID,IS), &
               AC2(ID,IS,IGP)
         END DO
      END DO
      WRITE(PRTEST,*)
      WRITE(PRTEST,*)'IS ID      LPER          UPER '
      DO IDDUM = WINDOW%IDDLOW, WINDOW%IDDTOP
         ID = IDDUM
         IF (ID.LT.1) ID = ID + MDC
         IF (ID.GT.MDC) ID = ID - MDC
         IF ( ID.EQ.1 .OR. ID.EQ.MDC ) THEN
            DO IS = 1, WINDOW%ISSTOP
               WRITE(PRTEST,"(2I3,2E15.7)") IS, ID, LOPERI(IS), UPPERI(IS)
            END DO
         END IF
      END DO
   END IF

!     IMATDA and IMATRA are cleared at the start of the next point by
!     SOURCE, QCSOURCE, or SwanTranspAc (as in SOLMAT).

   RETURN
end subroutine SWSIP_SOLVE

SUBROUTINE SWMTLB ( N1, N2, M1, M2 )

!****************************************************************

   USE swan_service_interfaces, ONLY: STRACE
   USE swan_diagnostics_level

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
!     40.31: Tim Campbell and John Cazes
!     40.41: Marcel Zijlema
!
!  1. Updates
!
!     40.31, Jul. 03: New subroutine
!     40.41, Oct. 04: common blocks replaced by modules, include files removed
!
!  2. Purpose
!
!     Given global loop bounds N1 and N2, compute loop bounds
!     M1 and M2 for calling thread
!
!  4. Argument variables
!
!     M1          lower index of thread loop
!     M2          upper index of thread loop
!     N1          lower index of global loop
!     N2          upper index of global loop

   INTEGER N1, N2, M1, M2

!  6. Local variables
!
!     ID    :     thread number
!     IENT  :     number of entries
!     NCH   :     auxiliary integer
!     NTH   :     number of threads

   INTEGER, SAVE :: IENT = 0
   INTEGER ID, NTH, NCH
   !$ INTEGER OMP_GET_NUM_THREADS, OMP_GET_THREAD_NUM
   !$ EXTERNAL OMP_GET_NUM_THREADS, OMP_GET_THREAD_NUM
!
!  8. Subroutines used
!
!     ---
!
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
!     Description of the pseudo code
!
! 13. Source text

   IF (LTRACE) CALL STRACE (IENT,'SWMTLB')

   NTH = 1
   ID  = 0
   !$ NTH = OMP_GET_NUM_THREADS()
   !$ ID  = OMP_GET_THREAD_NUM()
   NCH = (N2-N1+1)/NTH
   M1  = ID*NCH+N1
   M2  = (ID+1)*NCH+N1-1
   IF(ID.EQ.NTH-1) M2 = N2

   RETURN
end subroutine SWMTLB
!****************************************************************

SUBROUTINE SWSTPC ( HSACC0, HSACC1, HSACC2, SACC0 , SACC1, &
   SACC2 , HSDIFC, TMDIFC, DELHS , DELTM, &
   DEP2  , ACCUR , I1MYC , I2MYC )

!****************************************************************

   USE swan_mpi_backend, ONLY: mpi_backend_enabled
   USE swan_service_interfaces, ONLY: STRACE, EQREAL, STPNOW
   USE swan_diagnostics_level
   USE swan_io_units
   USE swan_physics_selection
   USE swan_numerics
   USE swan_physical_settings
   USE swan_computational_grid
   USE swan_spectral_grid
   USE swan_math_constants
   USE swan_test_output
   USE M_GENARR
   USE M_PARALL
   USE M_CONVERGENCE_SHARED, ONLY: &
      WETGRD => SWSTPC_WETGRD, IACCUR => SWSTPC_IACCUR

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
!     40.41: Andre van der Westhuysen
!     40.41: Marcel Zijlema
!     40.93: Andre van der Westhuysen
!     41.90: Marcel Zijlema
!
!  1. Updates
!
!     40.41, Jun. 04: New subroutine
!     40.41, Oct. 04: common blocks replaced by modules, include files removed
!     40.93, Sep. 08: extended with curvature of Tm
!     41.90, Dec. 21: adapted to QCM
!
!  2. Purpose
!
!     Check convergence based on the relative, absolute
!     and curvature values of wave height and period
!
!  3. Method
!
!     In case of QC modelling, stopping criterion based on absolute and
!     relative changes in wave height only
!     Also note that the curvature criterion is risky because of inherent
!     rapid changes in Hs due to scattering and/or surf breaking
!
!  4. Argument variables
!
!     ACCUR       indicates percentage of grid points in
!                 which accuracy is reached
!     DELHS       difference in Hs between last 2 iterations
!     DELTM       difference in Tm between last 2 iterations
!     DEP2        depth
!     HSACC0      significant wave height at iter-2
!     HSACC1      significant wave height at iter-1
!     HSACC2      significant wave height at iter
!     HSDIFC      difference of Hs(i) - Hs(i-2) meant for
!                 computation of curvature of Hs
!     I1MYC       lower index for thread loop over y-grid row
!     I2MYC       upper index for thread loop over y-grid row
!     SACC0       mean wave frequency at iter-2
!     SACC1       mean wave frequency at iter-1
!     SACC2       mean wave frequency at iter
!     TMDIFC      difference of Tm(i) - Tm(i-2) meant for
!                 computation of curvature of Tm

   INTEGER I1MYC, I2MYC
   REAL    ACCUR
   REAL    DEP2(MCGRD)          , &
      HSACC0(MCGRD)        , &
      HSACC1(MCGRD)        , &
      HSACC2(MCGRD)        , &
      SACC0(MCGRD)         , &
      SACC1(MCGRD)         , &
      SACC2(MCGRD)         , &
      DELHS(MCGRD)         , &
      DELTM(MCGRD)         , &
      HSDIFC(MCGRD)        , &
      TMDIFC(MCGRD)

!  6. Local variables
!
!     ACS2  :     auxiliary variable
!     ACS3  :     auxiliary variable
!     HSABS :     absolute value of Hs
!     HSCURV:     curvature value of Hs
!     HSDIFO:     previous value of HSDIFC
!     HSREL :     relative value of Hs
!     IACCUR:     indicates number of grid points in which
!                 accuracy is reached
!     IARR  :     auxiliary array meant for global reduction
!     ID    :     counter of direction
!     IENT  :     number of entries
!     II    :     loop variable
!     INDX  :     index for indirect address
!     IS    :     counter of frequency
!     IX    :     loop counter
!     IX1   :     lower index in x-direction
!     IX2   :     upper index in x-direction
!     IY    :     loop counter
!     IY1   :     lower index in y-direction
!     IY2   :     upper index in y-direction
!     LCONV :     logical indicating convergence
!     LHEAD :     logical indicating to write header
!     TMABS :     absolute value of Tm
!     TMCURV:     curvature value of Tm
!     TMDIFO:     previous value of TMDIFC
!     TMREL :     relative value of Tm
!     TSTFL :     indicates whether grid point is a test point
!     WETGRD:     number of wet grid points
!     XMOM0 :     zeroth moment
!     XMOM1 :     first moment

   INTEGER, SAVE :: IENT = 0
   INTEGER ID, IS, II, INDX, IX, IY, IX1, IX2, IY1, IY2
   INTEGER IACCURt, WETGRDt, IARR(2)
   REAL    ACS2, ACS3, HSREL ,HSABS, HSCURV, HSDIFO, TMABS, &
      TMREL, TMCURV, TMDIFO, XMOM0, XMOM1
!     WETLIST : the wet points of one grid line; PK the group of four
!     summed at once, XM0 and XM1 their moments
   INTEGER, ALLOCATABLE :: WETLIST(:)
   INTEGER :: NWET, IW, NK, K, PK(4)
   REAL    :: SIG1, SIG2, XM0(4), XM1(4)
   LOGICAL LCONV, LHEAD, TSTFL

!  7. Common blocks used
!
!     Module variables WETGRD and IACCUR are shared by OpenMP threads.
!
!  8. Subroutines used
!
!     EQREAL           Boolean function which compares two REAL values
!     STRACE           Tracing routine for debugging
!     STPNOW           Logical indicating whether program must
!                      terminated or not
!     SWREDUCE         Performs a global reduction

!
!  9. Subroutines calling
!
!     SWCOMP (in SWANCOM1)
!
! 12. Structure
!
!     master thread initialize the shared variables
!     store Hs and Tm as old values and count number of wet grid points
!     compute new values of Hs and Tm
!     calculate a set of accuracy parameters based on relative,
!         absolute and curvature values of Hs, Tm and check accuracy
!     global sum of IACCUR and WETGRD
!     carry out reductions across all nodes
!
! 13. Source text

   IF (LTRACE) CALL STRACE (IENT,'SWSTPC')

!     --- master thread initialize the shared variables
   !$OMP MASTER
   WETGRD = 0
   IACCUR = 0
   !$OMP END MASTER
   !$OMP BARRIER

   IF ( LMXF ) THEN
      IX1 = 1
   ELSE
      IX1 = 1+IHALOX
   END IF
   IF ( LMXL ) THEN
      IX2 = MXC
   ELSE
      IX2 = MXC-IHALOX
   END IF
   IF ( LMYF ) THEN
      IY1 = I1MYC
   ELSE
      IY1 = MAX(I1MYC, 1+IHALOY)
   END IF
   IF ( LMYL ) THEN
      IY2 = I2MYC
   ELSE
      IY2 = MIN(I2MYC, MYC-IHALOY)
   END IF

!     --- store Hs and Tm as old values and count number of wet grid points

   WETGRDt = 0
   DO IX = IX1, IX2
      DO IY = IY1, IY2
         INDX = KGRPNT(IX,IY)
         IF ( DEP2(INDX).GT.DEPMIN ) THEN
            HSACC0(INDX) = MAX( 1.E-20 , HSACC1(INDX) )
            HSACC1(INDX) = MAX( 1.E-20 , HSACC2(INDX) )
            SACC0 (INDX) = MAX( 1.E-20 , SACC1 (INDX) )
            SACC1 (INDX) = MAX( 1.E-20 , SACC2 (INDX) )
            WETGRDt = WETGRDt + 1
         ELSE
            HSACC0(INDX) = 0.
            HSACC1(INDX) = 0.
            SACC0 (INDX) = 0.
            SACC1 (INDX) = 0.
         END IF
      END DO
   END DO

!     --- compute new values of Hs and Tm

!     Each moment is one long sum over the spectrum, in which every
!     addition waits for the one before it. Four wet points are summed at
!     once, each in its own sum and in the same order as one point alone,
!     so that the processor can do the four additions side by side and
!     every point gets the same value, bit for bit. On so-rp this loop took
!     2% of the run.

   ALLOCATE(WETLIST(MAX(1,IY2-IY1+1)))
   DO IX = IX1, IX2
      NWET = 0
      DO IY = IY1, IY2
         INDX = KGRPNT(IX,IY)
         IF ( DEP2(INDX).GT.DEPMIN ) THEN
            NWET = NWET + 1
            WETLIST(NWET) = INDX
         END IF
      END DO

      DO IW = 1, NWET, 4
         NK = MIN(4, NWET-IW+1)
!        a group of fewer than four repeats its first point
         PK(:) = WETLIST(IW)
         PK(1:NK) = WETLIST(IW:IW+NK-1)
         XM0(:) = 0.
         XM1(:) = 0.
         DO IS = 1, MSC
            SIG1 = SPCSIG(IS)
            SIG2 = SPCSIG(IS)**2
            DO ID = 1, MDC
               DO K = 1, 4
                  ACS2   = SIG2 * AC2(ID,IS,PK(K))
                  ACS3   = SIG1 * ACS2
                  XM0(K) = XM0(K) + ACS2
                  XM1(K) = XM1(K) + ACS3
               END DO
            END DO
         END DO

         DO K = 1, NK
            INDX  = PK(K)
            XMOM0 = XM0(K) * FRINTF * DDIR
            XMOM1 = XM1(K) * FRINTF * DDIR

            IF ( XMOM0.GT.0. ) THEN
               HSACC2(INDX) = MAX ( 1.E-20 , 4.*SQRT(XMOM0) )
               SACC2 (INDX) = MAX ( 1.E-20 , (XMOM1/XMOM0) )
            ELSEIF ( IQCM.NE.0 .AND. XMOM0.LT.0. ) THEN
               HSACC2(INDX) = -1.
               WETGRDt = WETGRDt - 1
            ELSE
               HSACC2(INDX) = 1.E-20
               SACC2 (INDX) = 1.E-20
            END IF
         END DO
      END DO
   END DO
   DEALLOCATE(WETLIST)

   IACCURt = 0

!     --- calculate a set of accuracy parameters based on relative,
!         absolute and curvature values of Hs and check accuracy

   LHEAD=.TRUE.
   DO IX = IX1, IX2
      DO IY = IY1, IY2
         INDX = KGRPNT(IX,IY)

!           --- determine whether the point is a test point

         TSTFL = .FALSE.
         IF (NPTST.GT.0) THEN
            do II = 1, NPTST
               IF (IX.EQ.XYTST(2*II-1) .AND. &
                  IY.EQ.XYTST(2*II)) TSTFL = .TRUE.
            end do
         END IF

         DELHS(INDX) = 0.0
         DELTM(INDX) = 0.0
         IF ( DEP2(INDX).GT.DEPMIN ) THEN

            HSABS = ABS ( HSACC2(INDX) - HSACC1(INDX) )
            HSREL = HSABS / HSACC2(INDX)
            TMABS = ABS ( (PI2/SACC2(INDX)) - (PI2/SACC1(INDX)) )
            TMREL = TMABS / SACC2(INDX)

            HSDIFO       = HSDIFC(INDX)
            HSDIFC(INDX) = 0.5*( HSACC2(INDX) - HSACC0(INDX) )
            HSCURV       = ABS(HSDIFC(INDX) - HSDIFO)/HSACC2(INDX)

            TMDIFO       = TMDIFC(INDX)
            TMDIFC(INDX) = 0.5*( SACC2(INDX) - SACC0(INDX) )
            TMCURV       = ABS(TMDIFC(INDX) - TMDIFO)/SACC2(INDX)

            DELHS(INDX) = HSABS
            IF (EQREAL(SACC1(INDX),1.E-20) .OR. &
               EQREAL(SACC2(INDX),1.E-20) ) THEN
               DELTM(INDX) = 0.
            ELSE
               DELTM(INDX) = TMABS
            END IF

            IF ( IQCM.EQ.0 ) THEN
               LCONV = ( HSABS.LE.PNUMS(PNUMS_DABS) .OR. &
                  (HSREL.LE.PNUMS(PNUMS_DREL).AND.HSCURV.LE.PNUMS(PNUMS_TOLHS)) ) &
                  .AND. &
                  ( TMCURV.LE.PNUMS(PNUMS_TOLTM) .AND. &
                  (TMREL.LE.PNUMS(PNUMS_DREL) .OR. TMABS.LE.PNUMS(PNUMS_DTABS)) )
            ELSE
               IF ( HSACC1(INDX).NE.1.E-20 .AND. &
                  HSACC2(INDX).NE.-1.          ) THEN
                  LCONV = HSREL.LE.PNUMS(PNUMS_DREL) .OR. HSABS.LE.PNUMS(PNUMS_DABS)
               ELSE
                  LCONV = .FALSE.
               ENDIF
            ENDIF

!              --- add gridpoint in which wave parameters have
!                  reached required accuracy

            IF ( LCONV ) IACCURt = IACCURt + 1

            IF (TSTFL.AND.IQCM.EQ.0) THEN
               IF (LHEAD) WRITE(PRINTF, &
                     "(25X,'dHabs          ','dHrel          ', 'Curvature H    ',&
                     & 'dTabs          ','dTrel          ', 'Curvature T    ')")
               WRITE(PRINTF, &
                     "(1X,SS,'(IX,IY)=(',I5,',',I5,')','  ', 1PE13.6E2,'  ',1PE13.6E2,'  ',&
                     &1PE13.6E2,'  ', 1PE13.6E2,'  ',1PE13.6E2,'  ',1PE13.6E2)") IX+MXF-2, IY+MYF-2, &
                     HSABS, HSREL,HSCURV, TMABS, TMREL, TMCURV
               LHEAD=.FALSE.
            END IF

         END IF

      END DO
   END DO

!     --- global sum of IACCUR and WETGRD
   !$OMP ATOMIC
   IACCUR = IACCUR + IACCURt
   !$OMP ATOMIC
   WETGRD = WETGRD + WETGRDt

!     --- carry out reductions across all nodes
!
   !$OMP BARRIER
   !$OMP MASTER
   IARR(1) = IACCUR
   IARR(2) = WETGRD
   CALL SWREDUCE ( IARR, 2, SWSUM )
   IF (mpi_backend_enabled) THEN
      IF (STPNOW()) SWCOMP_STOP_REQUESTED = .TRUE.
   END IF
   IACCUR = IARR(1)
   WETGRD = IARR(2)
   ACCUR  = CEILING(REAL(IACCUR) * 10000. / REAL(WETGRD))/100.
   !$OMP END MASTER
   !$OMP BARRIER
!
!     --- test output
!
   !$OMP MASTER
   IF ( ITEST.GE.30 ) THEN
      WRITE(PRINTF,"(' SWSTPC: DHREL DHABS CURV      :',3E12.4)") PNUMS(PNUMS_DREL), PNUMS(PNUMS_DABS), PNUMS(PNUMS_TOLHS)
      WRITE(PRINTF,"(' SWSTPC: WETGRD IACCUR ACCUR   :',2I8,E12.4)") WETGRD,IACCUR,ACCUR
   END IF
   !$OMP END MASTER

   RETURN
end subroutine SWSTPC

!************************************************************************
!  A NaN water depth is wet where a routine tests DEP.LE.DEPMIN and dry
!  where it tests DEP.GT.DEPMIN, and the result silently depends on which
!  one is met first. Input fields no longer bring a NaN (BF-59), but a
!  depth from fort.14, a coupled model or a diverging set-up still can.
!  Stop with a message instead (BF-61). It runs after each update of the
!  input fields and after each set-up update in SWCOMP. All processes
!  count together, so that they stop together.
SUBROUTINE SWDEPCHK ( COMPDA, FOUND )
   USE, INTRINSIC :: IEEE_ARITHMETIC, ONLY: IEEE_IS_NAN
   USE swan_service_interfaces, ONLY: MSGERR
   USE swan_io_units
   USE swan_computational_grid
   USE M_GENARR, ONLY: KGRPNT
   USE swan_computational_grid_kind, ONLY: OPTG
   USE swan_metis_partition_backend, ONLY: metis_enabled, metis_vertex_is_resident
   USE swan_compda_layout
   USE M_PARALL
   REAL    COMPDA(MCGRD,MCMVAR)
!  FOUND: true if a NaN depth was found. STPNOW cannot tell this inside an
!  OpenMP parallel region, where it always returns false.
   LOGICAL, OPTIONAL, INTENT(OUT) :: FOUND
   INTEGER INDX, NNAN, IX, IY, IX1, IX2, IY1, IY2
   NNAN = 0
   IF (OPTG.EQ.5) THEN
      DO INDX = 1, MCGRD
         IF (metis_enabled .AND. PARLL) THEN
            IF (.NOT.metis_vertex_is_resident(INDX)) CYCLE
         ENDIF
         IF (IEEE_IS_NAN(COMPDA(INDX,JDP2))) NNAN = NNAN + 1
      ENDDO
   ELSE
      IX1 = 1
      IX2 = MXC
      IY1 = 1
      IY2 = MYC
      IF (.NOT.LMXF) IX1 = 1 + IHALOX
      IF (.NOT.LMXL) IX2 = MXC - IHALOX
      IF (.NOT.LMYF) IY1 = 1 + IHALOY
      IF (.NOT.LMYL) IY2 = MYC - IHALOY
      DO IY = IY1, IY2
         DO IX = IX1, IX2
            INDX = KGRPNT(IX,IY)
            IF (INDX.LE.1) CYCLE
            IF (IEEE_IS_NAN(COMPDA(INDX,JDP2))) NNAN = NNAN + 1
         ENDDO
      ENDDO
   ENDIF
   CALL SWREDUCE (NNAN, 1, SWSUM)
   IF (PRESENT(FOUND)) FOUND = NNAN.GT.0
   IF (NNAN.GT.0) THEN
      CALL MSGERR (4, 'water depth is NaN')
      WRITE (PRINTF, "(1X, I0, ' grid points with a NaN water depth')") NNAN
   ENDIF
end subroutine SWDEPCHK
end module swan_computation
