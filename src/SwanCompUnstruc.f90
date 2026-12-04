module swan_comp_unstruc
   use swan_build_config, only: timing_enabled
   use swan_triad_state, only: triad_state_t
   use swan_snl4_tables, only: snl4_tables_t
   use swan_spectral_powers, only: spectral_powers_t
   use swan_source_workspaces, only: thread_workspaces_t, point_integrals_t, &
      test_output_t, source_budget_t, system_matrix_t
   use swan_conv_accur, only: SwanConvAccur
   use swan_conv_stopc, only: SwanConvStopc
   use swan_balance_residual, only: balance_residual_t, &
      balance_residual_summary_t, accumulate_balance_defect, &
      summarize_balance_residual, write_balance_residual, &
      balance_residual_reached, balance_defect_system, DEFECT_NONE
   use swan_diff_par, only: SwanDiffPar
   use swan_disp_parm, only: SwanDispParm
   use, intrinsic :: iso_fortran_env, only: real64
   use swan_grad_depthor_k, only: SwanGradDepthorK
   use swan_grad_vel, only: SwanGradVel
   use swan_front_scheduling_backend, only: front_bounds, front_count, &
      scheduled_vertices, dag_scheduling_enabled, dag_indeg, dag_head, &
      dag_nbr, dag_max_outdeg, flist, fptr
   use swan_propvel_s, only: SwanPropvelS
   use swan_propvel_x, only: SwanPropvelX
   use swan_sweep_sel, only: SwanSweepSel
   use swan_transp_ac, only: SwanTranspAc
   use swan_time, only: CHTIME, prepare_thread_timers
   implicit none(type, external)
   private
   public :: SwanCompUnstruc
contains

subroutine SwanCompUnstruc ( ac2, ac1, compda, spcsig, spcdir, xytst, cross, it, &
                             diffr, triads, snl4, spectral_powers, thread_workspaces )
   USE swan_service_interfaces, ONLY: MSGERR, STRACE, SWTSTA, SWTSTO, internal_error
   use swan_diffraction_state, only: diffraction_state_t
   use swan_computation, only: SWPRSET, SINTGRL, SOLPRE, SOLMAT, SOLMT1, SOURCE, PHILIM, RESCALE, SWSIP, &
      SWSIP_WORKSPACE
   use swan_services, only: SWTRCF, SWACC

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
!   40.85: Marcel Zijlema
!   40.95: Marcel Zijlema
!   41.02: Marcel Zijlema
!   41.07: Marcel Zijlema
!   41.10: Marcel Zijlema
!   41.20: Casey Dietrich
!   41.60: Marcel Zijlema
!   41.63: Marcel Zijlema
!   41.67: Marcel Zijlema
!   41.68: Marcel Zijlema
!   41.80: Dirk Rijnsdorp and Ad Reniers
!   41.90: Gal Akrish, Pieter Smit and Marcel Zijlema
!   41.91: Marcel Zijlema
!   43.05: Marcel Zijlema
!
!   Updates
!
!   40.80,     July 2007: New subroutine
!   40.85,   August 2008: add propagation, generation and redistribution terms for output purposes
!   40.95,     June 2008: parallelization of unSWAN
!   41.02, February 2009: implementation of diffraction
!   41.07,   August 2009: bug fix: never-ending sweep is prevented
!   41.10,   August 2009: parallelization using OpenMP directives
!   41.20,     June 2010: extension to tightly coupled ADCIRC+SWAN model
!   41.60,     July 2015: more accurate computation of gradients of depth or wave number for turning rate
!   41.63,   August 2015: efficiency UnSWAN algorithm improved; one sweep per iteration instead of undetermined number of sweeps
!   41.68,   August 2015: introduction of a fixed number of sweeps per iteration
!   41.67,   August 2017: more accurate computation of gradients of ambient currents for transport velocities
!   41.80,September 2021: adding Bragg scattering
!   41.90,  October 2021: adding QC scattering
!   41.91, February 2022: adding QC surf breaking
!   43.05,  January 2023: wavefront scheduling in OpenMP
!
!   Purpose
!
!   Performs one time step for solution of wave action equation on unstructured grid
!
!   Method
!
!   A vertex-based algorithm is employed in which the variables are stored at the vertices of the mesh
!   The equation is solved in each vertex assuming a constant spectral grid resolution in all vertices
!   The propagation terms in both geographic and spectral spaces are integrated implicitly
!   Sources are treated explicitly and sinks implicitly
!   The calculation of the source terms is carried out in the original SWAN routines, e.g., SOURCE
!
!   The wave action equation is solved iteratively
!   A number of iterations are carried out until convergence is reached
!   In each iteration, a fixed number of sweeps are carried out
!   Per sweep direction, a loop over ordered vertices is executed
!   The solution of each vertex must be updated geographically before proceeding to the next one
!   Per vertex, a loop over cells is executed
!   The solution of each cell (partly) enclosed by the present sweep must be updated
!   The two upwave faces connecting the vertex to be updated enclose those wave directions that can be processed in the spectral space
!
!   Modules used

   use swan_diagnostics_level
   use swan_io_units
   use swan_wind_source, only: WINDP1, WINDP3
   use swan_dissipation, only: PLTSRC
   use swan_nonlinear_interactions, only: FAC3WW, FAC4WW, SWBIPM, SWPRE4W
   use swan_propagation, only: SPREDT, ADDDIS, SWAPRE, BUDGET_USE
   use m_propcache, only: prop_cache_reset, prop_cache_valid, prop_kwave, &
      prop_cgo, prop_dmw, prop_sinh2kd
   use swan_coordinate_offset
   use swan_run_mode
   use swan_stencil, only: MICMAX, RDFSIN_MASTER
   use, intrinsic :: ieee_arithmetic, only: ieee_support_underflow_control, ieee_set_underflow_mode, &
      ieee_get_underflow_mode
   use swan_physics_selection
   use swan_numerics
   use swan_physical_settings
   use swan_spectral_grid
   use swan_compda_layout
   use swan_math_constants
   use swan_test_output
   use swan_propagation_scheme
   use swan_spherical_geometry
   use swan_avx2_kernels, only: init_avx2_kernels
   use SwanGriddata
   use SwanGridobjects
   use SwanCompdata
   use SwanQCM
   use m_parall
   use swan_fftw_compat, only: cfft2i
   use swan_metis_partition_backend, only: metis_exchange_real, &
      metis_exchange_real_3d, metis_exchange_real_2d

   implicit none(type, external)
!  Thread-local stencil scratch. This solver runs inside an OpenMP region,
!  so one thread's vertex must never be visible to another through module
!  storage. Every consumer below receives these explicitly.
   integer :: st_ix(MICMAX), st_iy(MICMAX), st_kc(MICMAX)
   integer :: st_nm
   real :: st_co(MICMAX)

!   Argument variables

   integer, dimension(nfaces), intent(in)         :: cross ! contains sequence number of obstacles for each face
                                                            ! where they crossing or zero if no crossing
   integer, intent(in)                            :: it ! counter in time space
   integer, dimension(NPTST), intent(in)          :: xytst ! test points for output purposes

   real, dimension(MDC,MSC,nverts), intent(in)    :: ac1 ! action density at previous time level
   real, dimension(MDC,MSC,nverts), intent(inout) :: ac2 ! action density at current time level
   real, dimension(nverts,MCMVAR), intent(inout), target :: compda ! array containing space-dependent info (e.g. depth)
   real, dimension(MDC,6), intent(in)             :: spcdir ! (*,1): spectral direction bins (radians)
                                                            ! (*,2): cosine of spectral directions
                                                            ! (*,3): sine of spectral directions
                                                            ! (*,4): cosine^2 of spectral directions
                                                            ! (*,5): cosine*sine of spectral directions
                                                            ! (*,6): sine^2 of spectral directions
   real, dimension(MSC), intent(in)               :: spcsig ! relative frequency bins
   type(diffraction_state_t), intent(inout)       :: diffr ! diffraction parameter and its derivatives
   type(triad_state_t), intent(inout)              :: triads
   type(snl4_tables_t), intent(inout)              :: snl4
   type(spectral_powers_t), intent(in)              :: spectral_powers
   type(thread_workspaces_t), intent(inout)         :: thread_workspaces

!   Parameter variables

   integer, parameter                    :: itswp = 4 ! the number of iterations needed prior to switch to a lower number of sweeps

!   Local variables

   integer                               :: icell ! cell index / loop counter
   integer                               :: id ! loop counter over direction bins
   integer                               :: iddum ! counter in directional space for considered sweep
   integer, parameter                    :: idebug=0 ! level of debug output:
                                                      ! 0 = no output
                                                      ! 1 = print extra output for debug purposes
   integer                               :: idtot ! maximum number of bins in directional space for considered sweep
   integer, save                         :: ient = 0 ! number of entries in this subroutine
   integer                               :: ierror ! error indicator
   integer                               :: iface ! face index
   integer                               :: ifront ! loop counter over wavefronts
   integer                               :: first_front_vertex
   integer                               :: last_front_vertex
   integer                               :: inocnt ! inocnv counter for calling thread
   integer                               :: inocnv ! integer indicating number of vertices in which solver does not converged
   integer                               :: is ! loop counter over frequency bins
   integer                               :: isslow ! minimum frequency that is propagated within a sweep
   integer                               :: istat ! indicate status of allocation
   integer                               :: istot ! maximum number of bins in frequency space for considered sweep
   integer                               :: idummy ! integer dummy for structured-grid arguments
   integer                               :: iter ! iteration counter
   integer                               :: ivert ! vertex index
   integer                               :: j ! loop counter
   integer                               :: jc ! loop counter
   integer                               :: k ! loop counter
   integer                               :: kvert ! loop counter over vertices
   integer, dimension(2)                 :: link ! local face connected to considered vertex where an obstacle crossed
   integer                               :: mnisl ! minimum sigma-index occured in applying limiter
   integer                               :: mxnfl ! maximum number of use of limiter in spectral space
   integer                               :: mxnfr ! maximum number of use of rescaling in spectral space
   integer                               :: n ! actual number of sweeps (during the iteration process)
   integer                               :: npfl ! number of vertices in which limiter is used
   integer                               :: npfr ! number of vertices in which rescaling is used
   integer                               :: swpdir ! sweep counter
   integer                               :: swpnr ! sweep number
   integer                               :: tid ! thread number
   integer                               :: tid0 ! 0-based thread id inside parallel region
   integer                               :: nth ! active thread count inside parallel region
   integer                               :: thread_count
   integer                               :: n_outer_fronts, k_lo, k_hi, n_front_verts, chunk_base, chunk_rem
   integer                               :: total_vc, vc, e, m, rem, nready, next_vert
   integer                               :: cur_head, cur_tail, cur_done, q_head, q_tail, done_count
   integer                               :: nroots, cell_is_refr_max, seg, ndisp_run
   integer, dimension(3)                 :: v ! vertices in present cell
   integer                               :: vb ! vertex of begin of present face
   integer                               :: ve ! vertex of end of present face
   integer, dimension(2)                 :: vu ! upwave vertices in present cell

   integer, dimension(:), allocatable    :: dag_rem ! remaining unsatisfied upwave dependencies per vertex
   integer, dimension(:), allocatable    :: ready_q ! shared ready queue for dynamic DAG sweep execution
   integer, dimension(:), allocatable    :: local_ready ! thread-local buffer for newly ready downwave vertices
   integer, dimension(:), allocatable    :: vc_head ! CSR row pointers for per-vertex cell cache
   integer, dimension(:), allocatable    :: vc_icell ! cached cell id per (ivert, jc)
   integer, dimension(:,:), allocatable  :: vc_vu ! cached upwave vertices vu(1:2) per (ivert, jc)
   integer, dimension(:), allocatable    :: vc_idmin ! cached IDCMIN(1) per (ivert, jc) when ICUR==0, IDIFFR==0
   integer, dimension(:), allocatable    :: vc_idmax ! cached IDCMAX(1) per (ivert, jc) when ICUR==0, IDIFFR==0
   integer, dimension(:), allocatable    :: vc_idtot ! cached idtot per (ivert, jc) when ICUR==0, IDIFFR==0
   integer, dimension(:), allocatable    :: vc_nseg ! cached WINDOW%nseg per (ivert, jc)
   integer, dimension(:,:), allocatable  :: vc_slo, vc_shi ! cached direction segments per (ivert, jc)
   integer, dimension(:), allocatable    :: vert_is_refr_max ! highest frequency index with nonzero rank-1 refraction per vertex
   real(real64), dimension(4)            :: conv_sums ! shared reduction scratch for parallel convergence checks

   integer, dimension(:), allocatable, target :: idcmax ! maximum frequency-dependent counter in directional space
   integer, dimension(:), allocatable, target :: idcmin ! minimum frequency-dependent counter in directional space
   integer, dimension(:), allocatable, target :: iscmax ! maximum direction-dependent counter in frequency space
   integer, dimension(:), allocatable, target :: iscmin ! minimum direction-dependent counter in frequency space
   type(point_integrals_t)                    :: point_integrals
   type(test_output_t)                        :: test_output
   type(source_budget_t)                      :: source_budget
   type(system_matrix_t)                      :: system_matrix
   integer, dimension(:), allocatable    :: islmin ! lowest sigma-index occured in applying limiter
   integer, dimension(:), allocatable    :: nflim ! number of frequency use of limiter in each vertex
   integer, dimension(:), allocatable    :: nrscal ! number of frequency use of rescaling in each vertex
   logical                               :: obst_dirty

   real                                  :: accur ! percentage of active vertices in which required accuracy has been reached
   real                                  :: acnrmo ! norm of difference of previous iteration
   real, dimension(2)                    :: acnrms ! array containing infinity norms
   real                                  :: dhdx ! derivative of depth in x-direction
   real                                  :: dhdy ! derivative of depth in y-direction
   real, target                          :: dummy ! scratch for SWAN routine arguments that are not used here;
                                                      ! private per thread, because SINTGRL and WINDP2 write it (BF-17)
   real, target                          :: abrbot, etot, fpm, hm, hs
   real, target                          :: kmespc, kteta, qbloc, smebrk, wind10
   real                                  :: duxdx ! derivative of ux2 to x
   real                                  :: duxdy ! derivative of ux2 to y
   real                                  :: duydx ! derivative of uy2 to x
   real                                  :: duydy ! derivative of uy2 to y
   real                                  :: frac ! fraction of total active vertices
   real                                  :: nwetp ! total number of active vertices
   real, dimension(2)                    :: rdx ! first component of contravariant base vector rdx(b) = a^(b)_1
   real, dimension(2)                    :: rdy ! second component of contravariant base vector rdy(b) = a^(b)_2
   real                                  :: rhof ! asymptotic convergence factor
   real                                  :: rval1 ! a dummy value
   real                                  :: rval2 ! a dummy value
   real                                  :: sdir ! sweep direction
   real                                  :: stopcr ! stopping criterion for stationary solution
   real                                  :: th1 ! direction of one face pointing to present vertex
   real                                  :: th2 ! direction of another face pointing to present vertex
   real                                  :: thmax ! maximum direction of present sweep
   real                                  :: thmin ! minimum direction of present sweep
   real                                  :: thetaw ! mean direction of the wind speed vector with respect to ambient current
   real                                  :: ufric ! wind friction velocity
   real, dimension(nverts)               :: urmstop
   real, dimension(5)                    :: usrset ! auxiliary array to store user-defined settings of 3rd generation mode
   real                                  :: xis ! difference between succeeding frequencies for computing 4 wave-wave interactions

   real, dimension(:,:), allocatable     :: ac2old ! array to store action density before solving system of equations
   real, dimension(:,:), allocatable     :: alimw ! maximum energy by wind growth
                                                      ! this auxiliary array is used because the maximum value has to be checked
                                                      ! direct after solving the action balance equation
   real, dimension(:,:,:), allocatable, target :: amat ! coefficient matrix of system of equations in spectral space
   real, dimension(:,:), allocatable, target :: rhs ! right-hand side of system of equations in spectral space
   real, dimension(:,:), allocatable     :: cad ! wave transport velocity in theta-direction
   real, dimension(:,:), allocatable     :: cas ! wave transport velocity in sigma-direction
   real, dimension(:,:,:), allocatable   :: cax ! wave transport velocity in x-direction
   real, dimension(:,:,:), allocatable   :: cay ! wave transport velocity in y-direction
   real, dimension(:,:), allocatable     :: cgo ! group velocity
   real, dimension(:,:,:), allocatable, target :: disc0 ! explicit part of dissipation in present vertex for output purposes
   real, dimension(:,:,:), allocatable, target :: disc1 ! implicit part of dissipation in present vertex for output purposes
   real, dimension(:), allocatable       :: dkdx ! derivative of wave number in x-direction
   real, dimension(:), allocatable       :: dkdy ! derivative of wave number in y-direction
   real, dimension(:,:), allocatable     :: dmw ! mud dissipation rate
   real, dimension(:,:,:), allocatable   :: fbd ! bottom spectrum for Bragg scattering
   real, dimension(:,:,:), allocatable, target :: genc0 ! explicit part of generation in present vertex for output purposes
   real, dimension(:,:,:), allocatable, target :: genc1 ! implicit part of generation in present vertex for output purposes
   real, dimension(:), allocatable       :: hscurr ! wave height at current iteration level
   real, dimension(:), allocatable       :: hsdifc ! difference in wave height of current and one before previous iteration
   real, dimension(:), allocatable       :: hsprev ! wave height at previous iteration level
   real, dimension(:,:), allocatable     :: kwave ! wave number
   real, dimension(:,:), allocatable     :: leakcf ! leak coefficient in present vertex for output purposes
   real, dimension(:,:,:), allocatable   :: membrg ! auxiliary array to store results of Bragg scattering in full spectral space
   ! auxiliary array to store results of 4 wave-wave interactions in full spectral space
   real, dimension(:,:,:), allocatable   :: memnl4
   real, dimension(:,:,:), allocatable   :: memqcb ! auxiliary array to store results of QC surf breaking in full spectral space
   real, dimension(:,:,:), allocatable   :: memqcm ! auxiliary array to store results of QC scattering in full spectral space
   real, dimension(:,:,:), allocatable   :: memsina ! auxiliary array to store results of linear wind input in full spectral space
   ! auxiliary array to store results of exponential wind input in full spectral space
   real, dimension(:,:,:), allocatable   :: memsinb
   real, dimension(:,:,:), allocatable   :: obredf ! action reduction coefficient based on transmission
   real, dimension(:,:), allocatable     :: qtl1 ! local interpolation factors for triads
   real, dimension(:,:), allocatable     :: qtl2 ! local scaling factors for triads
   real, dimension(:,:,:), allocatable, target :: redc0 ! explicit part of redistribution in present vertex for output purposes
   real, dimension(:,:,:), allocatable, target :: redc1 ! implicit part of redistribution in present vertex for output purposes
   real, dimension(:,:), allocatable     :: reflso ! contribution to the source term due to reflection
   real, dimension(:,:,:,:), allocatable, target :: swtsda ! several source terms computed at test points
   real, dimension(:), allocatable       :: tmcurr ! mean period at current iteration level
   real, dimension(:), allocatable       :: tmdifc ! difference in mean period of current and one before previous iteration
   real, dimension(:), allocatable       :: tmprev ! mean period at previous iteration level
   real, dimension(:,:,:), allocatable   :: trac0 ! explicit part of propagation in present vertex for output purposes
   real, dimension(:,:,:), allocatable   :: trac1 ! implicit part of propagation in present vertex for output purposes

   real, dimension(:), allocatable       :: vert_dhdx, vert_dhdy ! cached depth gradient per vertex across iterations
   real, dimension(:), allocatable       :: vert_duxdx, vert_duxdy, vert_duydx, vert_duydy ! cached current gradients
   real, dimension(:), allocatable       :: vert_coslat ! cached cos(lat) per vertex when KSPHER > 0
   real, dimension(:,:), allocatable     :: vert_rx, vert_ry ! cached rank-1 refraction vectors per vertex
   real, dimension(:,:), allocatable     :: vc_rdx, vc_rdy ! cached contravariant base vectors per (ivert, jc)
   real, dimension(:), allocatable       :: vc_th1, vc_th2 ! cached normalized face directions per (ivert, jc)
   real                                  :: frlim_loc, pp_loc, tan_lat_r, sinh2kd_loc, cd1_loc, lcton_fac(MSC)
   logical, dimension(:), allocatable    :: vc_all_wet ! true when ivert, vu(1) and vu(2) are all wet
   logical, dimension(:), allocatable    :: vc_exact ! true when cached SwanSweepSel sector is exact

   logical                               :: fguess ! indicate whether first guess need to be applied or not
   logical                               :: lpredt ! indicate whether action density in first iteration need to be estimated or not
   logical                               :: iter_lpredt ! whether first-iteration prediction pass runs in this iteration
   logical                               :: initial_prediction_pass
   logical                               :: underflow_was_gradual ! underflow mode of the thread on entry
   logical                               :: vert_disp_done ! whether IC=1 dispersion and velocities are ready for ivert
   logical                               :: vert_cax_done ! whether IC=1 cax/cay are ready for ivert
   logical                               :: vert_any_updated ! whether any cell of ivert has already been updated this iteration
   logical                               :: use_dag ! true when sweep runs on dynamic DAG ready-queue
   logical                               :: want_genr_run, want_reds_run, want_tran_run, want_rads_run
   logical                               :: can_rank1_xy ! true when cax=cgo*ecos, cay=cgo*esin
   logical                               :: can_rank1_refr ! true when rank-1 STRSD_RANK1 can replace SwanPropvelS+STRSD
   logical                               :: cache_sweep_sel ! true when SwanSweepSel result is cached per (ivert, jc)
   logical                               :: need_cax_base ! true when any active feature requires 2D cax/cay
   logical                               :: need_cax_cell ! true when current cell requires 2D cax/cay
   logical                               :: need_anybin ! true when current cell requires 2D anybin
   logical                               :: use_rank1_refr_cell ! true when current cell uses STRSD_RANK1
   logical                               :: cell_has_obst ! true when current cell has an active obstacle crossing
   logical                               :: fast_prop_copy ! true when prop_cache_valid holds kwave/cgo without mud
   logical                               :: fast_sector_solpre ! true when SOLPRE can copy only the active sector
   logical                               :: use_sinh_cache_loc ! true when prop_sinh2kd is available
   logical                               :: in_bin_loc(MDC), lowbin_loc, hghbin_loc
   integer                               :: id_loc, idsum_loc, idclow_loc, idchgh_loc, nlow_loc, idtot_loc
   real                                  :: cax_loc, cay_loc

   ! What a thread keeps from one vertex to the next. Each thread has its own
   ! copy. TESTFL and RDFSIN start with the value of the first thread before
   ! the parallel region (TESTFL_MASTER, RDFSIN_MASTER); at the end the first
   ! thread puts its copy back there.
   logical                               :: TESTFL ! whether the present vertex is a test point
   integer                               :: IPTST ! sequence number of that test point
   real, allocatable                     :: RDFSIN(:) ! reduction factor per frequency for the ST6 wind input;
                                                   ! SWIND_DBYB computes it in a vertex and
                                                   ! SURF_ROUGH_ECMWF reads it in the next

   type(balance_residual_t)              :: balance_residual ! defect of the action balance per vertex, this iteration
   type(balance_residual_summary_t)      :: residual_summary ! its reduction over the active vertices
   logical, dimension(:), allocatable    :: residual_counted ! vertices that take part in the reduction
   logical                               :: residual_supported ! whether the solver path has a defect to report
   logical                               :: residual_reached ! whether the residual lets the iteration stop

   logical, dimension(:,:), allocatable  :: anybin ! true if bin is active in considered sweep
   logical, dimension(:,:), allocatable  :: anyblk ! true if bin is blocked by a counter current based on a CFL criterion
   logical, dimension(:), allocatable    :: anywnd ! true if wind input is active in considered bin
   logical, dimension(:,:), allocatable  :: groww ! check for each frequency whether the waves are growing or not
                                                      ! in a spectral direction

   character(80)                         :: msgstr ! string to pass message

   type(celltype), dimension(:), pointer :: cell ! datastructure for cells with their attributes
   type(verttype), dimension(:), pointer :: vert ! datastructure for vertices with their attributes
   type(spectral_window_t)               :: spectral_window

       ! help arrays for FFT in relation to QC scattering

       ! help arrays for FFT in relation to QC surf breaking

   !$ integer, external :: omp_get_num_threads ! number of OpenMP threads being used
   !$ integer, external :: omp_get_thread_num ! get thread number
   !$ integer, external :: omp_get_max_threads
!
!   Structure
!
!   Description of the pseudo code
!
!   Source text

   if (ltrace) call strace (ient,'SwanCompUnstruc')

   ! point to vertex and cell objects

   vert => gridobject%vert_grid
   cell => gridobject%cell_grid

   ! some initializations

   st_nm  = 3 ! stencil size
   idummy = 0 ! structured-grid arguments are unused for OPTG=5

   st_ix(1) = -9999 ! to be used in routines SINTGRL and SOURCE so that Ursell number and
   st_iy(1) = -9999 ! quadruplets are calculated once in each vertex during an iteration

   tid   = 0
   thread_count = 1
   !$ thread_count = omp_get_max_threads()
   call thread_workspaces%ensure_unstructured(thread_count)
   call SWSIP_WORKSPACE
   ! every thread of the parallel region below needs its own timers
   if (timing_enabled) call prepare_thread_timers()

   ! print all the settings used in SWAN run

   if ( it == 1 .and. ITEST > 0 ) call SWPRSET (spcsig, spcdir, &
                                                 triads%collinear)

   ! print test points

   if ( NPTST > 0 ) then
      do j = 1, NPTST
         write (PRINTF,"(' Test points :',2i7)") j, xytst(j)
      enddo
   endif

   ! allocation of shared arrays

   IF (timing_enabled) CALL SWTSTA(101)
   allocate(islmin(nverts))
   allocate( nflim(nverts))
   allocate(nrscal(nverts))

   allocate(hscurr(nverts))
   allocate(hsprev(nverts))
   allocate(hsdifc(nverts))
   allocate(tmcurr(nverts))
   allocate(tmprev(nverts))
   allocate(tmdifc(nverts))

   allocate(swtsda(MDC,MSC,NPTSTA,MTSVAR))

   if ( IQUAD > 2 ) then
      allocate(memnl4(MDC,MSC,nverts), stat = istat)
      if ( istat /= 0 ) then
         call msgerr ( 4, 'Allocation problem in SwanCompUnstruc: array memnl4 ' )
         return
      endif
   else
      allocate(memnl4(0,0,0))
   endif

   if ( IBRAG == 3 ) then
      allocate(membrg(MDC,MSC,nverts), stat = istat)
      if ( istat /= 0 ) then
         call msgerr ( 4, 'Allocation problem in SwanCompUnstruc: array membrg ' )
         return
      endif
   else
      allocate(membrg(0,0,0))
   endif

   if ( IQCM > 0 ) then
      allocate(memqcm(MDC,MSC,nverts), stat = istat)
      if ( istat /= 0 ) then
         call msgerr ( 4, 'Allocation problem in SwanCompUnstruc: array memqcm ' )
         return
      endif
   else
      allocate(memqcm(0,0,0))
   endif

   if ( ISURF > 0 .and. IGEN == 4 ) then
      allocate(memqcb(MDC,MSC,nverts), stat = istat)
      if ( istat /= 0 ) then
         call msgerr ( 4, 'Allocation problem in SwanCompUnstruc: array memqcb ' )
         return
      endif
   else
      allocate(memqcb(0,0,0))
   endif

   if ( IWIND == 8 ) then
      istat = 0
      allocate(memsina(0,0,0))
      allocate(memsinb(MDC,MSC,nverts), stat = istat)
      if ( istat /= 0 ) then
         call msgerr ( 4, 'Allocation problem in SwanCompUnstruc: array memsin ' )
         return
      endif
   else
      allocate(memsina(0,0,0))
      allocate(memsinb(0,0,0))
   endif

   ! a residual threshold the solver cannot honour must stop the run:
   ! an ignored stopping criterion looks exactly like a satisfied one

   residual_supported = balance_defect_system() /= DEFECT_NONE
   if ( PNUMS(PNUMS_RESTOL) > 0. .and. .not.residual_supported ) then
      call msgerr ( 4, 'NUMERIC RESIDUAL is not available with a current or time-varying depth and a scheme in frequency space' )
      return
   endif
   ! The extrapolated stopping test exists for regular and curvilinear
   ! grids only. Ignoring it would look exactly like a satisfied criterion.
   if ( PNUMS(PNUMS_EXTRAP) > 0. ) then
      call msgerr ( 4, 'NUMERIC EXTRAP is not available on an unstructured grid' )
      return
   endif
   residual_reached = .true.
   if ( PNUMS(PNUMS_RESTOL) >= 0. ) then
      call balance_residual%start(nverts)
      allocate(residual_counted(nverts))
   endif

   IF (timing_enabled) CALL SWTSTO(101)

   ! initialization of shared arrays

   hscurr = 0.
   hsprev = 99999.
   hsdifc = 0.
   tmcurr = 0.
   tmprev = 0.
   tmdifc = 0.

   swtsda = 0.

   ! every thread starts with the test flag and the reduction factor of the
   ! wind input that the previous computation left
   !
   TESTFL = TESTFL_MASTER
   allocate(RDFSIN(MSC+100))
   RDFSIN = 0.
   if (allocated(RDFSIN_MASTER)) then
      RDFSIN(1:min(size(RDFSIN),size(RDFSIN_MASTER))) = &
         RDFSIN_MASTER(1:min(size(RDFSIN),size(RDFSIN_MASTER)))
   end if
   !
   ! wave number, group velocity and mud dissipation depend only on the depth:
   ! store them once per vertex when the depth is fixed during this computation
   ! (the same conditions as in SWCOMP). Without this, the dispersion relation
   ! is solved again for every cell around every vertex in every sweep.

   if ( LSETUP == 0 ) then
      call SWAPRE ( compda(1,JDP2), compda(1,JMUDL2), spcsig )
   else
      call prop_cache_reset()
   endif

   ! Decide which fast unstructured paths apply for this time step. Depth,
   ! mud, currents and mesh geometry remain fixed across all iterations of
   ! iterloop, so per-vertex gradients, rank-1 refraction vectors, per-cell
   ! geometry and zero-current sweep windows are precomputed once below.

   want_tran_run = .false.
   if ( LADDS ) call BUDGET_USE(ndisp_run, want_genr_run, want_reds_run, want_tran_run, want_rads_run)
   fast_prop_copy  = prop_cache_valid .and. IMUD == 0
   can_rank1_xy    = ( ICUR == 0 .and. IDIFFR == 0 )
   cache_sweep_sel = can_rank1_xy
   can_rank1_refr  = ( IREFR /= 0 .and. ICUR == 0 .and. IDIFFR == 0 .and. &
                       int(PNUMS(PNUMS_LCTCON)) == 0 .and. FULCIR .and. &
                       .not.want_tran_run .and. prop_cache_valid )
   need_cax_base   = ( ICUR /= 0 ) .or. ( IDIFFR /= 0 ) .or. ( NUMOBS > 0 ) .or. &
                     ( (DYNDEP .or. ICUR /= 0) .and. ITFRE /= 0 .and. int(PNUMS(PNUMS_SCHEMEFR)) == 2 ) .or. &
                     ( (DYNDEP .or. ICUR /= 0) .and. ITFRE /= 0 .and. int(PNUMS(PNUMS_LCSON)) == 1 ) .or. &
                     ( IREFR /= 0 .and. int(PNUMS(PNUMS_LCTCON)) == 1 )
   use_sinh_cache_loc = prop_cache_valid .and. allocated(prop_sinh2kd)

   if ( int(PNUMS(PNUMS_LCTON)) == 1 ) then
      frlim_loc = PI2 * PNUMS(PNUMS_LCTFRQ)
      pp_loc    =       PNUMS(PNUMS_LCTPP)
      do is = 1, MSC
         lcton_fac(is) = min(1., (spcsig(is)/frlim_loc)**pp_loc)
      enddo
   else
      lcton_fac = 1.
   endif

   ! Shared DAG ready-queue buffers (allocated only when multi-threaded DAG
   ! scheduling is available).
   if ( thread_count > 1 .and. dag_scheduling_enabled .and. allocated(dag_indeg) ) then
      allocate(dag_rem(nverts), ready_q(nverts))
   else
      allocate(dag_rem(0), ready_q(0))
   endif

   ! Shared CSR cell-incidence cache and per-vertex gradient/refraction cache.
   allocate(vc_head(nverts + 1))
   vc_head(1) = 1
   do kvert = 1, nverts
      vc_head(kvert + 1) = vc_head(kvert) + vert(kvert)%noc
   enddo
   total_vc = vc_head(nverts + 1) - 1
   allocate(vc_icell(max(1, total_vc)), vc_vu(2, max(1, total_vc)))
   allocate(vc_rdx(2, max(1, total_vc)), vc_rdy(2, max(1, total_vc)))
   allocate(vc_th1(max(1, total_vc)), vc_th2(max(1, total_vc)))
   allocate(vc_all_wet(max(1, total_vc)))
   if ( cache_sweep_sel ) then
      allocate(vc_idmin(max(1, total_vc)), vc_idmax(max(1, total_vc)), vc_idtot(max(1, total_vc)))
      allocate(vc_nseg(max(1, total_vc)), vc_slo(2, max(1, total_vc)), vc_shi(2, max(1, total_vc)))
      allocate(vc_exact(max(1, total_vc)))
   else
      allocate(vc_idmin(0), vc_idmax(0), vc_idtot(0), vc_nseg(0), vc_slo(2,0), vc_shi(2,0), vc_exact(0))
   endif

   allocate(vert_dhdx(nverts), vert_dhdy(nverts))
   if ( ICUR /= 0 ) then
      allocate(vert_duxdx(nverts), vert_duxdy(nverts), vert_duydx(nverts), vert_duydy(nverts))
   else
      allocate(vert_duxdx(0), vert_duxdy(0), vert_duydx(0), vert_duydy(0))
   endif
   if ( KSPHER > 0 ) then
      allocate(vert_coslat(nverts))
      ! Compute cos(lat) once sequentially so libmvec chunk alignment cannot
      ! shift spherical coordinates by 1 ULP across OpenMP thread counts.
      do kvert = 1, nverts
         vert_coslat(kvert) = cos(DEGRAD * (vert(kvert)%attr(VERTY) + YOFFS))
      enddo
   else
      allocate(vert_coslat(0))
   endif
   if ( can_rank1_refr ) then
      allocate(vert_rx(MSC, nverts), vert_ry(MSC, nverts), vert_is_refr_max(nverts))
   else
      allocate(vert_rx(0,0), vert_ry(0,0), vert_is_refr_max(0))
   endif

   call init_avx2_kernels()

   ! spawn a parallel region
   !
   !$omp parallel default(shared) &
      !$omp private(cad, cas, cax, cay, cgo, kwave, dmw) &
      !$omp private(idcmin, idcmax, iscmin, iscmax, anybin) &
      !$omp private(amat, rhs, ac2old) &
      !$omp private(anywnd, obredf, reflso, obst_dirty, alimw, groww, anyblk, fbd) &
      !$omp private(disc0, disc1, genc0, genc1, redc0, redc1, trac0, trac1, leakcf) &
      !$omp private(qtl1, qtl2, local_ready) &
      !$omp private(tid, tid0, nth, iter, kvert, ifront, first_front_vertex, last_front_vertex) &
      !$omp private(n_outer_fronts, k_lo, k_hi, n_front_verts, chunk_base, chunk_rem) &
      !$omp private(vc, e, m, rem, nready, next_vert, cur_head, cur_tail, cur_done, seg) &
      !$omp private(cell_is_refr_max, use_dag, iter_lpredt, need_cax_cell, need_anybin) &
      !$omp private(use_rank1_refr_cell, cell_has_obst, fast_sector_solpre) &
      !$omp private(in_bin_loc, lowbin_loc, hghbin_loc, id_loc, idsum_loc, idclow_loc, idchgh_loc, nlow_loc, idtot_loc) &
      !$omp private(cax_loc, cay_loc, tan_lat_r, sinh2kd_loc, cd1_loc) &
      !$omp private(underflow_was_gradual) &
      !$omp private(dummy, id, is, iddum, rval1, rval2) &
      !$omp private(ivert, jc, k, j, icell, n, v, vu, swpnr, swpdir, sdir, rdx, rdy, lpredt, initial_prediction_pass, vert_disp_done, vert_cax_done, vert_any_updated, vb, ve, iface, link, inocnt, thmin, thmax, th1, th2) &

      !$omp private(idtot, isslow, istot, spectral_window) &
      !$omp private(point_integrals, test_output, source_budget, system_matrix) &
      !$omp private(abrbot, kmespc, hs, etot, qbloc, ufric, fpm, thetaw, hm, wind10, smebrk, kteta) &
      !$omp private(dhdx, dhdy, dkdx, dkdy, duxdx, duxdy, duydx, duydy) &
      !$omp private(st_ix, st_iy, st_kc, st_co) &
      !$omp private(IPTST) &
      !$omp firstprivate(st_nm, TESTFL, RDFSIN)
   !
   ! every thread has its own floating-point modes; give each of them
   ! abrupt underflow, so that all threads compute alike (see SWMAIN).
   ! The threads can belong to the program that called SWAN, so each
   ! remembers the mode it came with and puts it back at the end
   !
   if ( ieee_support_underflow_control(1.) ) then
      call ieee_get_underflow_mode(underflow_was_gradual)
      call ieee_set_underflow_mode(gradual=.false.)
   endif
   !
   ! print number of threads set by environment
   !
   !$omp master
   !$ if ( it == 1 .and. ITEST >= 10 ) &
      !$ write (SCREEN,'(a,i2/)') ' Number of threads during execution of parallel region = ', omp_get_num_threads()
   !$omp end master
   !
   ! get thread number and active team size
   !
   tid0 = 0
   nth  = 1
   !$ tid0 = omp_get_thread_num()
   !$ nth  = omp_get_num_threads()
   tid = tid0
   use_dag = ( nth > 1 .and. dag_scheduling_enabled .and. size(dag_rem) == nverts )
!   Seed the never-rewritten index scratch with the documented -9999 sentinel.
!   The serial code set IXCGRD(1)/IYCGRD(1) to -9999 so SINTGRL/SOURCE treat
!   every vertex uniformly (all sweep-boundary comparisons false). Workers
!   never inherited that value through the unseeded module storage, so pin it
!   explicitly instead of inheriting stack leftovers. Seeding with
!   undefined/0/-9999 gives mutually bit-identical output. Because the fronts
!   order on both stencil neighbours (BF-15) and every thread writes its own
!   scratch (BF-17, both in doc/bug-fixes-vs-tu-delft-41.51.md), the result
!   does not depend on the number of threads.
   st_ix = -9999
   st_iy = -9999
   tid = tid + 1

   ! allocation of private arrays

   IF (timing_enabled) CALL SWTSTA(101)
   allocate(local_ready(max(1, dag_max_outdeg)))
   allocate(   cad(MDC,MSC      ))
   allocate(   cas(MDC,MSC      ))
!  SwanPropvelS clears each of them only when it writes it (see there)
   cad = 0.
   cas = 0.
   allocate(   cax(MDC,MSC,st_nm))
   allocate(   cay(MDC,MSC,st_nm))
   allocate (  cgo(    MSC,st_nm))
   allocate (kwave(    MSC,st_nm))
   allocate (  dmw(    MSC,st_nm))
   dmw = 0.

   allocate(idcmax(    MSC))
   allocate(idcmin(    MSC))
   allocate(iscmax(MDC    ))
   allocate(iscmin(MDC    ))
   allocate(anybin(MDC,MSC))

   spectral_window%idcmin => idcmin
   spectral_window%idcmax => idcmax
   spectral_window%iscmin => iscmin
   spectral_window%iscmax => iscmax

   point_integrals%abrbot => abrbot
   point_integrals%kmespc => kmespc
   point_integrals%smespc => dummy
   point_integrals%hs => hs
   point_integrals%etot => etot
   point_integrals%qbloc => qbloc
   point_integrals%hm => hm
   point_integrals%fpm => fpm
   point_integrals%wind10 => wind10
   point_integrals%etotw => dummy
   point_integrals%smebrk => smebrk
   point_integrals%kteta => kteta
   point_integrals%ubot => compda(:,JUBOT)
   point_integrals%ustar => compda(:,JUSTAR)
   point_integrals%zelen => compda(:,JZEL)
   point_integrals%ursell => compda(:,JURSEL)
   point_integrals%tauwv => compda(:,JTAUW)
   point_integrals%biphas => compda(:,JBIPH)

   test_output%plwnds => swtsda(:,:,:,JPWNDS)
   test_output%plwndd => swtsda(:,:,:,JPWNDD)
   test_output%plwcap => swtsda(:,:,:,JPWCAP)
   test_output%plbtfr => swtsda(:,:,:,JPBTFR)
   test_output%plswel => swtsda(:,:,:,JPSWEL)
   test_output%plwbrk => swtsda(:,:,:,JPWBRK)
   test_output%plnl4s => swtsda(:,:,:,JP4S)
   test_output%plnl4d => swtsda(:,:,:,JP4D)
   test_output%plvegt => swtsda(:,:,:,JPVEGT)
   test_output%plturb => swtsda(:,:,:,JPTURB)
   test_output%plmud => swtsda(:,:,:,JPMUD)
   test_output%plice => swtsda(:,:,:,JPICE)
   test_output%plbrag => swtsda(:,:,:,JPBRAG)
   test_output%pltri => swtsda(:,:,:,JPTRI)
   allocate(  amat(MDC,MSC,5))
   allocate(   rhs(MDC,MSC  ))
   allocate(ac2old(MDC,MSC  ))
   amat = 0.
   rhs  = 0.
   system_matrix%imatla => amat(:,:,4)
   system_matrix%imatda => amat(:,:,1)
   system_matrix%imatua => amat(:,:,5)
   system_matrix%imatra => rhs
   system_matrix%imat5l => amat(:,:,2)
   system_matrix%imat6u => amat(:,:,3)

   allocate(anywnd(MDC))
   allocate(obredf(MDC,MSC,2))
   allocate(reflso(MDC,MSC))
   obredf = 1.
   reflso = 0.
   obst_dirty = .false.
   allocate( alimw(MDC,MSC))
   allocate( groww(MDC,MSC))
   allocate(anyblk(MDC,MSC))

   allocate( disc0(MDC,MSC,MDISP))
   allocate( disc1(MDC,MSC,MDISP))
   allocate( genc0(MDC,MSC,MGENR))
   allocate( genc1(MDC,MSC,MGENR))
   allocate( redc0(MDC,MSC,MREDS))
   allocate( redc1(MDC,MSC,MREDS))
   ! SOURCE clears the dissipation and redistribution budget only when an
   ! output quantity needs it (LADDS), so give it a defined start here, as
   ! SWMATR = 0 does on the structured path.
   disc0 = 0.
   disc1 = 0.
   genc0 = 0.
   genc1 = 0.
   redc0 = 0.
   redc1 = 0.
   source_budget%dissc0 => disc0
   source_budget%dissc1 => disc1
   source_budget%genc0 => genc0
   source_budget%genc1 => genc1
   source_budget%redc0 => redc0
   source_budget%redc1 => redc1
   allocate( trac0(MDC,MSC,MTRNP))
   allocate( trac1(MDC,MSC,MTRNP))
   allocate(leakcf(MDC,MSC      ))
   trac0  = 0.
   trac1  = 0.
   leakcf = 0.

   allocate(dkdx(MSC))
   allocate(dkdy(MSC))

   if ( IBRAG > 1 ) then
      allocate(fbd(MDC,MDC,MSC))
   else
      allocate(fbd(0,0,0))
   endif

   if ( IQCM > 0 ) then

      ! allocate work arrays for FFT

      allocate(thread_workspaces%unstructured(tid)%source%fft%rft(ncoz,ncoz))
      allocate(thread_workspaces%unstructured(tid)%source%fft%sft(ncoz,ncoz))
      allocate(thread_workspaces%unstructured(tid)%source%fft%cft(ncoz,ncoz))

      allocate(thread_workspaces%unstructured(tid)%source%fft%wft  (lenwft))
      allocate(thread_workspaces%unstructured(tid)%source%fft%wsave(lensav))

      ! initialization FFT

      call cfft2i ( ncoz, ncoz, thread_workspaces%unstructured(tid)%source%fft%wsave, lensav, ierror )
      if ( ierror /= 0 ) then
         write (msgstr, '(a,i6)') 'something went wrong with the FFT initialization - return code is ',ierror
         call msgerr ( 4, trim(msgstr) )
      endif

      ! allocate and initialize Fourier-transformed modulations of relative frequency, group velocity and ambient current

      allocate(thread_workspaces%unstructured(tid)%source%fft%sigft(ncoz,ncoz,MSC))
      allocate(thread_workspaces%unstructured(tid)%source%fft%cgft (ncoz,ncoz,MSC))
      allocate(thread_workspaces%unstructured(tid)%source%fft%uxft (ncoz,ncoz)    )
      allocate(thread_workspaces%unstructured(tid)%source%fft%uyft (ncoz,ncoz)    )

      thread_workspaces%unstructured(tid)%source%fft%sigft = 0.
      thread_workspaces%unstructured(tid)%source%fft%cgft  = 0.
      thread_workspaces%unstructured(tid)%source%fft%uxft  = (0.,0.)
      thread_workspaces%unstructured(tid)%source%fft%uyft  = (0.,0.)

   else
      allocate(thread_workspaces%unstructured(tid)%source%fft%rft  (0,0))
      allocate(thread_workspaces%unstructured(tid)%source%fft%sft  (0,0))
      allocate(thread_workspaces%unstructured(tid)%source%fft%cft  (0,0))
      allocate(thread_workspaces%unstructured(tid)%source%fft%wft  (0))
      allocate(thread_workspaces%unstructured(tid)%source%fft%wsave(0))
      allocate(thread_workspaces%unstructured(tid)%source%fft%sigft(0,0,0))
      allocate(thread_workspaces%unstructured(tid)%source%fft%cgft (0,0,0))
      allocate(thread_workspaces%unstructured(tid)%source%fft%uxft (0,0))
      allocate(thread_workspaces%unstructured(tid)%source%fft%uyft (0,0))
   endif

   if ( ISURF > 0 .and. IGEN == 4 ) then

      ! allocate work arrays for FFT

      allocate(thread_workspaces%unstructured(tid)%source%fft%cfd(myd,mxd))

      allocate(thread_workspaces%unstructured(tid)%source%fft%wfd  (lenwfd))
      allocate(thread_workspaces%unstructured(tid)%source%fft%wsavd(lensvd))

      ! initialization FFT

      call cfft2i ( myd, mxd, thread_workspaces%unstructured(tid)%source%fft%wsavd, lensvd, ierror )
      if ( ierror /= 0 ) then
         write (msgstr, '(a,i6)') 'something went wrong with the FFT initialization - return code is ',ierror
         call msgerr ( 4, trim(msgstr) )
      endif

   else
      allocate(thread_workspaces%unstructured(tid)%source%fft%cfd  (0,0))
      allocate(thread_workspaces%unstructured(tid)%source%fft%wfd  (0))
      allocate(thread_workspaces%unstructured(tid)%source%fft%wsavd(0))
   endif

   ! calculate ranges of spectral space for arrays related to 4 wave-wave interactions
   !
   !$omp single
   IF (timing_enabled) CALL SWTSTA(135)
   if ( IQUAD > 0 ) then
      ! cache the DIA coefficients once in every thread workspace.  The tables
      ! are read-only inside the region (SOURCE works on its own WWINTL/WWINT4
      ! copies), so filling all workspaces sequentially preserves the single
      ! shared calculation bit for bit.
      do jc = 1, thread_count
         if ( IQUAD == 4 ) then
            ! cache the MDIA coefficients once and set the widest spectral range over all quadruplets
            call SWPRE4W (xis, thread_workspaces%unstructured(jc)%source%dia%snlc1, &
                          thread_workspaces%unstructured(jc)%source%dia%dal1, &
                          thread_workspaces%unstructured(jc)%source%dia%dal2, &
                          thread_workspaces%unstructured(jc)%source%dia%dal3, spcsig, &
                          thread_workspaces%unstructured(jc)%source%dia%wwint, &
                          thread_workspaces%unstructured(jc)%source%dia%wwawg, &
                          thread_workspaces%unstructured(jc)%source%dia%wwswg, snl4)
         else
            call FAC4WW (xis, thread_workspaces%unstructured(jc)%source%dia%snlc1, &
                         thread_workspaces%unstructured(jc)%source%dia%dal1, &
                         thread_workspaces%unstructured(jc)%source%dia%dal2, &
                         thread_workspaces%unstructured(jc)%source%dia%dal3, spcsig, &
                         thread_workspaces%unstructured(jc)%source%dia%wwint, &
                         thread_workspaces%unstructured(jc)%source%dia%wwawg, &
                         thread_workspaces%unstructured(jc)%source%dia%wwswg, snl4)
         endif
      end do
   endif
   IF (timing_enabled) CALL SWTSTO(135)
   !$omp end single
   !
   ! store frequency- and space-dependent data for triads
   !
   !$omp single
   IF (timing_enabled) CALL SWTSTA(134)
   if ( ITRIAD > 0 ) then
      if ( it == 1 .or. DYNDEP ) call FAC3WW (compda(1,JDP2), spcsig, &
                                               triads)
   endif
   IF (timing_enabled) CALL SWTSTO(134)
   !$omp end single

   if ( IQUAD > 0 ) then
      allocate(  thread_workspaces%unstructured(tid)%source%dia%ue(MSC4MI:MSC4MA,MDC4MI:MDC4MA))
      allocate( thread_workspaces%unstructured(tid)%source%dia%sa1(MSC4MI:MSC4MA,MDC4MI:MDC4MA))
      allocate( thread_workspaces%unstructured(tid)%source%dia%sa2(MSC4MI:MSC4MA,MDC4MI:MDC4MA))
      allocate(thread_workspaces%unstructured(tid)%source%dia%sfnl(MSC4MI:MSC4MA,MDC4MI:MDC4MA))
      thread_workspaces%unstructured(tid)%source%dia%ue   = 0.
      thread_workspaces%unstructured(tid)%source%dia%sa1  = 0.
      thread_workspaces%unstructured(tid)%source%dia%sa2  = 0.
      thread_workspaces%unstructured(tid)%source%dia%sfnl = 0.
      if ( IQUAD == 1 ) then
         allocate(thread_workspaces%unstructured(tid)%source%dia%da1c(MSC4MI:MSC4MA,MDC4MI:MDC4MA))
         allocate(thread_workspaces%unstructured(tid)%source%dia%da1p(MSC4MI:MSC4MA,MDC4MI:MDC4MA))
         allocate(thread_workspaces%unstructured(tid)%source%dia%da1m(MSC4MI:MSC4MA,MDC4MI:MDC4MA))
         allocate(thread_workspaces%unstructured(tid)%source%dia%da2c(MSC4MI:MSC4MA,MDC4MI:MDC4MA))
         allocate(thread_workspaces%unstructured(tid)%source%dia%da2p(MSC4MI:MSC4MA,MDC4MI:MDC4MA))
         allocate(thread_workspaces%unstructured(tid)%source%dia%da2m(MSC4MI:MSC4MA,MDC4MI:MDC4MA))
         allocate(thread_workspaces%unstructured(tid)%source%dia%dsnl(MSC4MI:MSC4MA,MDC4MI:MDC4MA))
      else
         allocate(thread_workspaces%unstructured(tid)%source%dia%da1c(0,0))
         allocate(thread_workspaces%unstructured(tid)%source%dia%da1p(0,0))
         allocate(thread_workspaces%unstructured(tid)%source%dia%da1m(0,0))
         allocate(thread_workspaces%unstructured(tid)%source%dia%da2c(0,0))
         allocate(thread_workspaces%unstructured(tid)%source%dia%da2p(0,0))
         allocate(thread_workspaces%unstructured(tid)%source%dia%da2m(0,0))
         allocate(thread_workspaces%unstructured(tid)%source%dia%dsnl(0,0))
      endif
   else
      allocate(  thread_workspaces%unstructured(tid)%source%dia%ue(0,0))
      allocate( thread_workspaces%unstructured(tid)%source%dia%sa1(0,0))
      allocate( thread_workspaces%unstructured(tid)%source%dia%sa2(0,0))
      allocate(thread_workspaces%unstructured(tid)%source%dia%sfnl(0,0))
      allocate(thread_workspaces%unstructured(tid)%source%dia%da1c(0,0))
      allocate(thread_workspaces%unstructured(tid)%source%dia%da1p(0,0))
      allocate(thread_workspaces%unstructured(tid)%source%dia%da1m(0,0))
      allocate(thread_workspaces%unstructured(tid)%source%dia%da2c(0,0))
      allocate(thread_workspaces%unstructured(tid)%source%dia%da2p(0,0))
      allocate(thread_workspaces%unstructured(tid)%source%dia%da2m(0,0))
      allocate(thread_workspaces%unstructured(tid)%source%dia%dsnl(0,0))
   endif

   if ( ITRIAD > 0 ) then
      if (ITRIAD == 1 .or. ITRIAD == 11) then
         allocate(qtl1(  0,0))
         allocate(qtl2(MSC,2))
      else if (ITRIAD == 2 .or. ITRIAD == 3) then
         allocate(qtl1(triads%frequency_dimension,2))
         allocate(qtl2(triads%frequency_dimension,4))
      else if (ITRIAD == 5) then
         allocate(qtl1(triads%frequency_dimension,2))
         allocate(qtl2(triads%frequency_dimension,2))
      endif
   else
      allocate(qtl1(0,0))
      allocate(qtl2(0,0))
   endif
   IF (timing_enabled) CALL SWTSTO(101)

   ! marks vertices active and non-active
   !
   !$omp single
   nwetp = 0.
   do kvert = 1, nverts
      if ( compda(kvert,JDP2) > DEPMIN ) then
         vert(kvert)%active = .true.
         nwetp = nwetp +1.
      else
         vert(kvert)%active = .false.
      endif
   enddo
   if ( it == 1 .and. ITEST > 0 ) write (PRINTF, &
         "(' Number of active points = ',i6,' (fillings-degree: ',f6.2,' %)')") nint(nwetp), nwetp*100./real(nverts)

   ! First guess of action density will be applied if 3rd generation mode is employed and wind is active (IWIND > 2)
   ! Note: this first guess is not used in nonstationary run (NSTATC > 0) or hotstart (ICOND = 4)

   if ( IWIND > 2 .and. NSTATC == 0 .and. ICOND /= 4 ) then
      fguess = .true.
   else
      fguess = .false.
   endif
   !$omp end single

   ! Precompute iteration-invariant per-vertex and per-cell tables once in
   ! parallel before iterloop:
   ! - depth and current gradients per active vertex,
   ! - rank-1 refraction vectors vert_rx/vert_ry and active frequency cutoff
   !   vert_is_refr_max per active vertex (when can_rank1_refr holds),
   ! - compact CSR cell geometry (vu, scaled rdx/rdy, normalized th1/th2,
   !   all-wet flag) and zero-current SwanSweepSel sector bounds.

   !$omp do schedule(static)
   do kvert = 1, nverts

      if ( vert(kvert)%active ) then

         call SwanGradDepthorK ( compda(1,JDP2), compda(1,JMUDL2), spcsig, dhdx, dhdy, dkdx, dkdy, kvert )
         vert_dhdx(kvert) = dhdx
         vert_dhdy(kvert) = dhdy

         if ( ICUR /= 0 ) then
            call SwanGradVel ( compda(1,JDP2), compda(1,JVX2), compda(1,JVY2), &
                               duxdx, duxdy, duydx, duydy, kvert )
            vert_duxdx(kvert) = duxdx
            vert_duxdy(kvert) = duxdy
            vert_duydx(kvert) = duydx
            vert_duydy(kvert) = duydy
         endif

         if ( can_rank1_refr ) then
            tan_lat_r = 0.
            if ( KSPHER > 0 ) tan_lat_r = tan(DEGRAD * (vert(kvert)%attr(VERTY) + YOFFS)) / REARTH
            do is = 1, MSC
               if ( int(PNUMS(PNUMS_GRADK)) == 0 ) then
                  if ( use_sinh_cache_loc ) then
                     sinh2kd_loc = prop_sinh2kd(is, kvert)
                  else
                     sinh2kd_loc = sinh(2. * min(30., prop_kwave(is, kvert) * compda(kvert, JDP2)))
                  endif
                  cd1_loc = spcsig(is) / sinh2kd_loc
                  vert_rx(is, kvert) = cd1_loc * dhdx
                  vert_ry(is, kvert) = cd1_loc * dhdy
               else
                  cd1_loc = -prop_cgo(is, kvert) / prop_kwave(is, kvert)
                  vert_rx(is, kvert) = cd1_loc * dkdx(is)
                  vert_ry(is, kvert) = cd1_loc * dkdy(is)
               endif
               if ( KSPHER > 0 ) vert_ry(is, kvert) = vert_ry(is, kvert) + tan_lat_r * prop_cgo(is, kvert)
               if ( int(PNUMS(PNUMS_LCTON)) == 1 ) then
                  vert_rx(is, kvert) = lcton_fac(is) * vert_rx(is, kvert)
                  vert_ry(is, kvert) = lcton_fac(is) * vert_ry(is, kvert)
               endif
            enddo
            vert_is_refr_max(kvert) = 0
            do is = MSC, 1, -1
               if ( abs(vert_rx(is, kvert)) > 1.e-15 .or. abs(vert_ry(is, kvert)) > 1.e-15 ) then
                  vert_is_refr_max(kvert) = is
                  exit
               endif
            enddo
         endif

         do jc = 1, vert(kvert)%noc
            vc    = vc_head(kvert) + jc - 1
            icell = vert(kvert)%cell(jc)%atti(CELLID)
            vc_icell(vc) = icell

            v(1) = cell(icell)%atti(CELLV1)
            v(2) = cell(icell)%atti(CELLV2)
            v(3) = cell(icell)%atti(CELLV3)
            do k = 1, 3
               if ( v(k) == kvert ) then
                  vu(1)  = v(mod(k  ,3)+1)
                  vu(2)  = v(mod(k+1,3)+1)
                  rdx(1) = cell(icell)%geom(k)%rdx1
                  rdx(2) = cell(icell)%geom(k)%rdx2
                  rdy(1) = cell(icell)%geom(k)%rdy1
                  rdy(2) = cell(icell)%geom(k)%rdy2
                  th1    = cell(icell)%geom(k)%th1
                  th2    = cell(icell)%geom(k)%th2
                  exit
               endif
            enddo
            if ( k > 3 ) call internal_error('SWANCOMPUNSTRUC', 'vertex not found in its own cell')

            if ( th1 < asort .and. th2 < asort ) then
               th1 = th1 + PI2
               th2 = th2 + PI2
            endif
            if ( th1 > asort+PI2 .and. th2 > asort+PI2 ) then
               th1 = th1 - PI2
               th2 = th2 - PI2
            endif

            if ( KSPHER > 0 ) then
               rdx(1) = rdx(1) / (vert_coslat(kvert) * LENDEG)
               rdx(2) = rdx(2) / (vert_coslat(kvert) * LENDEG)
               rdy(1) = rdy(1) / LENDEG
               rdy(2) = rdy(2) / LENDEG
            endif

            vc_vu(1, vc)  = vu(1)
            vc_vu(2, vc)  = vu(2)
            vc_rdx(1, vc) = rdx(1)
            vc_rdx(2, vc) = rdx(2)
            vc_rdy(1, vc) = rdy(1)
            vc_rdy(2, vc) = rdy(2)
            vc_th1(vc)    = th1
            vc_th2(vc)    = th2
            vc_all_wet(vc) = ( compda(vu(1), JDP2) > DEPMIN .and. compda(vu(2), JDP2) > DEPMIN )

            if ( cache_sweep_sel ) then
               idsum_loc = 0
               do id_loc = 1, MDC
                  cax_loc = spcdir(id_loc, 2)*rdx(1) + spcdir(id_loc, 3)*rdy(1)
                  cay_loc = spcdir(id_loc, 2)*rdx(2) + spcdir(id_loc, 3)*rdy(2)
                  in_bin_loc(id_loc) = ( cax_loc >= 0. .and. cay_loc >= 0. )
                  if ( in_bin_loc(id_loc) ) idsum_loc = idsum_loc + 1
               enddo

               if ( idsum_loc == 0 ) then
                  vc_idmin(vc) =  9
                  vc_idmax(vc) = -9
                  vc_idtot(vc) =  0
                  vc_nseg(vc)  =  0
                  vc_slo(:, vc) = 1
                  vc_shi(:, vc) = 0
                  vc_exact(vc) = .true.
               else
                  vc_exact(vc) = .true.
                  if ( idsum_loc == MDC ) then
                     idclow_loc = 1
                     idchgh_loc = MDC
                  else
                     idclow_loc = 0
                     idchgh_loc = 0
                     nlow_loc   = 0
                     do id_loc = 1, MDC
                        if ( in_bin_loc(id_loc) ) then
                           if ( id_loc == 1 ) then
                              lowbin_loc = (.not.FULCIR) .or. (.not.in_bin_loc(MDC))
                           else
                              lowbin_loc = .not.in_bin_loc(max(1, id_loc - 1))
                           endif
                           if ( id_loc == MDC ) then
                              hghbin_loc = (.not.FULCIR) .or. (.not.in_bin_loc(1))
                           else
                              hghbin_loc = .not.in_bin_loc(min(MDC, id_loc + 1))
                           endif
                           if ( lowbin_loc ) then
                              idclow_loc = id_loc
                              nlow_loc   = nlow_loc + 1
                           endif
                           if ( hghbin_loc ) idchgh_loc = id_loc
                        endif
                     enddo
                     if ( idclow_loc > idchgh_loc ) idclow_loc = idclow_loc - MDC
                     if ( nlow_loc /= 1 .or. idchgh_loc - idclow_loc + 1 /= idsum_loc ) vc_exact(vc) = .false.
                  endif
                  idtot_loc = idchgh_loc - idclow_loc + 1
                  if ( idtot_loc > MDC ) then
                     idclow_loc = 1
                     idchgh_loc = MDC
                     idtot_loc  = MDC
                     vc_exact(vc) = .false.
                  endif
                  vc_idmin(vc) = idclow_loc
                  vc_idmax(vc) = idchgh_loc
                  vc_idtot(vc) = idtot_loc
                  call direction_segments(idclow_loc, idchgh_loc, vc_nseg(vc), vc_slo(:, vc), vc_shi(:, vc))
               endif
            endif
         enddo

      else

         vert_dhdx(kvert) = 0.
         vert_dhdy(kvert) = 0.
         if ( ICUR /= 0 ) then
            vert_duxdx(kvert) = 0.
            vert_duxdy(kvert) = 0.
            vert_duydx(kvert) = 0.
            vert_duydy(kvert) = 0.
         endif
         if ( can_rank1_refr ) then
            vert_rx(:, kvert) = 0.
            vert_ry(:, kvert) = 0.
            vert_is_refr_max(kvert) = 0
         endif

      endif

   enddo
   !$omp end do

   IF (timing_enabled) CALL SWTSTA(103)
   iterloop: do iter = 1, ITERMX

      ! some initializations (distributed across threads)

      !$omp do schedule(static)
      do kvert = 1, nverts
         if ( IQUAD  > 2 ) memnl4(1:MDC,1:MSC,kvert) = 0.
         if ( IBRAG == 3 ) membrg(1:MDC,1:MSC,kvert) = 0.
         if ( IQCM   > 0 ) memqcm(1:MDC,1:MSC,kvert) = 0.
         if ( IWIND == 8 ) then
            memsinb(1:MDC,1:MSC,kvert) = 0.
         endif
         if ( ISURF > 0 .and. IGEN == 4 ) memqcb(1:MDC,1:MSC,kvert) = 0.
         if ( ITRIAD > 0 .or. ISURF == 7 ) then
            compda(kvert,JURSEL) = 0.
            compda(kvert,JBIPH ) = 0.
         endif
         compda(kvert,JDISS) = 0.
         compda(kvert,JLEAK) = 0.
         compda(kvert,JDSXB) = 0.
         compda(kvert,JDSXS) = 0.
         compda(kvert,JDSXW) = 0.
         compda(kvert,JDSXM) = 0.
         compda(kvert,JDSXI) = 0.
         compda(kvert,JDSXV) = 0.
         compda(kvert,JDSXT) = 0.
         compda(kvert,JDSXL) = 0.
         compda(kvert,JGENR) = 0.
         compda(kvert,JGSXW) = 0.
         compda(kvert,JREDS) = 0.
         compda(kvert,JRSXQ) = 0.
         compda(kvert,JRSXT) = 0.
         compda(kvert,JRSXB) = 0.
         compda(kvert,JRSXC) = 0.
         compda(kvert,JTRAN) = 0.
         compda(kvert,JTSXG) = 0.
         compda(kvert,JTSXT) = 0.
         compda(kvert,JTSXS) = 0.
         compda(kvert,JRADS) = 0.
         compda(kvert,JQB  ) = 0.
      enddo
      !$omp end do

      inocnt = 0
      !
      !$omp single
      inocnv = 0

      islmin = 9999
      nflim  = 0
      nrscal = 0

      acnrms = -9999.

      ! During first iteration, first guess of action density is based on 2nd generation mode
      ! After first iteration, user-defined settings are re-used

      if ( fguess ) then

         if ( iter == 1 )then

            ! save user-defined settings of 3rd generation mode
            ! Note: surf breaking, bottom friction and triads may be still active

            usrset(1) = IWIND
            usrset(2) = IWCAP
            usrset(3) = IQUAD
            usrset(4) = PNUMS(PNUMS_LIMGRW)
            usrset(5) = PNUMS(PNUMS_ALFA)

            ! first guess settings

            IWIND = IWIND_GEN2 ! if first guess should be based on 1st generation mode, set IWIND = 1
            IWCAP = IWCAP_OFF
            IQUAD = IQUAD_OFF
            PNUMS(PNUMS_LIMGRW) = 1.E22 ! no limiter
            PNUMS(PNUMS_ALFA) = 0. ! no under-relaxation

            write (PRINTF,"(// ' Settings of 2nd generation mode as first guess are used:')")

         elseif ( iter == 2 ) then

            ! re-activate user-defined settings of 3rd generation mode

            IWIND     = usrset(1)
            IWCAP     = usrset(2)
            IQUAD     = usrset(3)
            PNUMS(PNUMS_LIMGRW) = usrset(4)
            PNUMS(PNUMS_ALFA) = usrset(5)

            write (PRINTF,"(// ' User-defined settings of 3rd generation mode is re-used:')")

         endif

         ! print info

         if ( iter < 3 ) then
            write (PRINTF,"(' ITER  ',i4,'    GRWMX ',e12.4,'    ALFA   ',e12.4)") iter, PNUMS(PNUMS_LIMGRW), PNUMS(PNUMS_ALFA)
            write (PRINTF,"(' IWIND ',i4,'    IWCAP ',i4 ,'            IQUAD  ',i4)") IWIND, IWCAP, IQUAD
            write (PRINTF,"(' ISURF ',i4,'    IBOT  ',i4 ,'            ITRIAD ',i4)") ISURF, IBOT , ITRIAD
            write (PRINTF, &
                  "(' IVEG  ',i4,'    ITURBV',i4 ,'            IMUD   ',i4/ ' IICE  ',i4,'    IBRAG ',i4 )") &
                  IVEG , ITURBV, IMUD, IICE, IBRAG
         endif

      endif

      ! calculate diffraction parameter and its derivatives

      if ( IDIFFR /= 0 ) call SwanDiffPar ( ac2, compda(1,JDP2), spcsig, diffr )

      ! spatially filter the De Wit's biphase to prevent abrupt changes
      ! note: just copy the unfiltered one to array BIPHAS

      if ( IBIPH == 3 ) call SWBIPM (compda(1,JBIPH), compda(1,JDP2), &
                                     compda(1,JHSIBC), &
                                     triads%biphase_unfiltered)

      ! all vertices are set untagged except non-active ones
      !$omp end single

      !$omp do schedule(static)
      do kvert = 1, nverts
         if ( vert(kvert)%active ) then
            do jc = 1, vert(kvert)%noc ! all cells around vertex
               vert(kvert)%updated(jc) = 0
            enddo
         else
            ! in case of non-active vertex set action density equal to zero
            do jc = 1, vert(kvert)%noc
               icell = vert(kvert)%cell(jc)%atti(CELLID)
               vert(kvert)%updated(jc) = icell
            enddo
            ac2(:,:,kvert) = 0.
         endif
      enddo
      !$omp end do
      !
      !$omp master
      if ( SCREEN /= PRINTF ) then
         if ( NSTATC == 1 ) then
            if ( IAMMASTER ) write (SCREEN,"('+time ', a18, ', step ',i6, '; iteration ',i4)") CHTIME, it, iter
         else
            write (PRINTF,"(' iteration ', i4)") iter
            if ( IAMMASTER ) write (SCREEN,"(' iteration ', i4)") iter
         endif
      endif
      !$omp end master
      !
      ! loop over a fixed number of sweeps through grid

      if ( iter < itswp ) then
         n = nsweep
      elseif ( .not.FULCIR ) then
         n = nsweep
      else
         n = 1
      endif

      sdir = asort + PI/real(n)
      iter_lpredt = ( iter == 1 .and. ICOND /= 4 .and. NSTATC == 0 )

      sweeploop: do swpdir = 1, n

         if ( use_dag ) then
            !$omp do schedule(static)
            do kvert = 1, nverts
               dag_rem(kvert) = dag_indeg(kvert, swpdir)
            enddo
            !$omp end do
            !$omp single
            nroots = fptr(2, swpdir) - fptr(1, swpdir)
            if ( nroots > 0 ) ready_q(1:nroots) = flist(fptr(1, swpdir):fptr(2, swpdir)-1, swpdir)
            q_head = 1
            q_tail = nroots
            done_count = 0
            !$omp end single
            n_outer_fronts = 1
            next_vert = 0
         elseif ( nth == 1 ) then
            n_outer_fronts = 1
         else
            n_outer_fronts = front_count(swpdir)
         endif

         ! loop over wavefronts (1 unified DAG/serial pass when use_dag or 1T;
         ! fixed fronts with static thread split when FFRO is enabled).

         frontloop: do ifront = 1, n_outer_fronts

            if ( .not.use_dag ) then
               if ( nth == 1 ) then
                  k_lo = 1
                  k_hi = nverts
               else
                  call front_bounds(ifront, swpdir, first_front_vertex, last_front_vertex)
                  n_front_verts = last_front_vertex - first_front_vertex + 1
                  chunk_base = n_front_verts / nth
                  chunk_rem  = mod(n_front_verts, nth)
                  k_lo = first_front_vertex + tid0 * chunk_base + min(tid0, chunk_rem)
                  k_hi = k_lo + chunk_base - 1
                  if ( tid0 < chunk_rem ) k_hi = k_hi + 1
               endif
               kvert = k_lo
            endif

            vertloop: do

               if ( use_dag ) then
                  if ( next_vert > 0 ) then
                     ivert = next_vert
                     next_vert = 0
                  else
                     do
                        !$omp atomic read
                        cur_head = q_head
                        !$omp atomic read
                        cur_tail = q_tail
                        if ( cur_head <= cur_tail ) then
                           !$omp critical(unstruc_dag_q)
                           if ( q_head <= q_tail ) then
                              ivert = ready_q(q_head)
                              !$omp atomic update
                              q_head = q_head + 1
                           else
                              ivert = 0
                           endif
                           !$omp end critical(unstruc_dag_q)
                           if ( ivert > 0 ) exit
                        else
                           !$omp atomic read
                           cur_done = done_count
                           if ( cur_done >= nverts ) then
                              ivert = 0
                              exit
                           endif
                        endif
                     enddo
                     if ( ivert == 0 ) exit vertloop
                  endif
               else
                  if ( kvert > k_hi ) exit vertloop
                  ivert = scheduled_vertices(kvert, swpdir)
                  kvert = kvert + 1
               endif

               if ( vert(ivert)%active ) then ! this active vertex needs to be updated

                  ! determine whether the present vertex is a test point

                  IPTST  = 0
                  TESTFL = .false.
                  if ( NPTST > 0 ) then
                     do j = 1, NPTST
                        if ( ivert /= xytst(j) ) cycle
                        IPTST  = j
                        TESTFL = .true.
                     enddo
                  endif

                  ! Read cached depth/current gradients; only compute dkdx/dkdy on
                  ! the spot when GRADK /= 0 and rank-1 refraction is not active.

                  dhdx = vert_dhdx(ivert)
                  dhdy = vert_dhdy(ivert)
                  if ( int(PNUMS(PNUMS_GRADK)) /= 0 .and. (.not.can_rank1_refr .or. TESTFL) ) then
                     call SwanGradDepthorK ( compda(1,JDP2), compda(1,JMUDL2), spcsig, dhdx, dhdy, dkdx, dkdy, ivert )
                  endif

                  if ( ICUR /= 0 ) then
                     duxdx = vert_duxdx(ivert)
                     duxdy = vert_duxdy(ivert)
                     duydx = vert_duydx(ivert)
                     duydy = vert_duydy(ivert)
                  endif

                  st_kc(1)         = ivert
                  vert_disp_done   = .false.
                  vert_cax_done    = .false.
                  vert_any_updated = any(vert(ivert)%updated(1:vert(ivert)%noc) /= 0)

                  celloop: do jc = 1, vert(ivert)%noc

                     vc    = vc_head(ivert) + jc - 1
                     icell = vc_icell(vc)
                     th1   = vc_th1(vc)
                     th2   = vc_th2(vc)

                     ! compute bounds of present sweep

                     thmin = sdir - PI/real(n)
                     thmax = sdir + PI/real(n)

                     if ( th1 < asort .and. swpdir == n ) then
                        thmin = thmin - PI2
                        thmax = thmax - PI2
                     endif

                     if ( th2 > asort+PI2 .and. swpdir == 1 ) then
                        thmin = thmin + PI2
                        thmax = thmax + PI2
                     endif

                     ! in case no intersection of present cell and sweep, cycle to next cell

                     if ( ( thmin < th1 .and. thmax < th1 ) .or. &
                          ( thmin > th2 .and. thmax > th2 )      ) cycle celloop

                     vu(1)  = vc_vu(1, vc)
                     vu(2)  = vc_vu(2, vc)
                     rdx(1) = vc_rdx(1, vc)
                     rdx(2) = vc_rdx(2, vc)
                     rdy(1) = vc_rdy(1, vc)
                     rdy(2) = vc_rdy(2, vc)

                     ! stores vertices of computational stencil

                     st_kc(2) = vu(1)
                     st_kc(3) = vu(2)

                     if ( KSPHER > 0 ) then
                        st_co(1) = vert_coslat(ivert)
                        st_co(2) = vert_coslat(vu(1))
                        st_co(3) = vert_coslat(vu(2))
                     endif

                     ! Load dispersion parameters for ivert (IC=1) once across its cells

                     if ( .not.vert_disp_done ) then
                        IF (timing_enabled) CALL SWTSTA(110)
                        if ( fast_prop_copy ) then
                           kwave(1:MSC, 1) = prop_kwave(1:MSC, ivert)
                           cgo  (1:MSC, 1) = prop_cgo  (1:MSC, ivert)
                        else
                           call SwanDispParm ( kwave, cgo, dmw, compda(1,JDP2), compda(1,JMUDL2), spcsig, &
                                               st_kc, st_nm, ic_first=1, ic_last=1 )
                        endif
                        IF (timing_enabled) CALL SWTSTO(110)
                        vert_disp_done = .true.
                     endif

                     ! Determine active spectral window for this cell. On the zero-current,
                     ! no-diffraction path, the sector bounds are already cached per cell.

                     if ( cache_sweep_sel .and. vc_exact(vc) ) then
                        idtot = vc_idtot(vc)
                        if ( idtot > 0 ) then
                           SPECTRAL_WINDOW%IDDLOW       = vc_idmin(vc)
                           SPECTRAL_WINDOW%IDDTOP       = vc_idmax(vc)
                           SPECTRAL_WINDOW%IDCMIN(1:MSC)= vc_idmin(vc)
                           SPECTRAL_WINDOW%IDCMAX(1:MSC)= vc_idmax(vc)
                           SPECTRAL_WINDOW%ISSTOP       = MSC
                           SPECTRAL_WINDOW%exact_sector = .true.
                           SPECTRAL_WINDOW%same_range   = .true.
                           SPECTRAL_WINDOW%nseg         = vc_nseg(vc)
                           SPECTRAL_WINDOW%seg_first    = vc_slo(:, vc)
                           SPECTRAL_WINDOW%seg_last     = vc_shi(:, vc)
                           isslow = 1
                           istot  = MSC
                        endif
                     else
                        if ( (ICUR /= 0 .or. IDIFFR /= 0) .and. .not.vert_cax_done ) then
                           IF (timing_enabled) CALL SWTSTA(111)
                           call SwanPropvelX ( cax, cay, compda(1,JVX2), compda(1,JVY2), cgo, spcdir(1,2), spcdir(1,3), &
                                               diffr, st_kc, st_nm, ic_first=1, ic_last=1 )
                           IF (timing_enabled) CALL SWTSTO(111)
                           vert_cax_done = .true.
                        endif
                        IF (timing_enabled) CALL SWTSTA(112)
                        call SwanSweepSel (SPECTRAL_WINDOW, anybin, idtot, isslow, istot, cax, cay, rdx, rdy, spcsig, st_nm, &
                                           ecos=spcdir(:,2), esin=spcdir(:,3))
                        IF (timing_enabled) CALL SWTSTO(112)
                     endif

                     if ( idtot > 0 ) then

                        use_rank1_refr_cell = can_rank1_refr .and. .not.TESTFL .and. &
                                              SPECTRAL_WINDOW%exact_sector .and. SPECTRAL_WINDOW%same_range
                        need_cax_cell = need_cax_base .or. iter_lpredt .or. &
                                        ( IREFR /= 0 .and. KSPHER > 0 .and. .not.use_rank1_refr_cell )

                        if ( cache_sweep_sel .and. vc_exact(vc) ) then
                           need_anybin = iter_lpredt .or. (NUMOBS > 0) .or. LADDS .or. (.not.FULCIR) .or. &
                                         (IREFR /= 0 .and. .not.use_rank1_refr_cell) .or. &
                                         (DYNDEP .and. ITFRE /= 0)
                           if ( need_anybin ) then
                              anybin = .false.
                              do seg = 1, SPECTRAL_WINDOW%nseg
                                 anybin(SPECTRAL_WINDOW%seg_first(seg):SPECTRAL_WINDOW%seg_last(seg), 1:MSC) = .true.
                              enddo
                              if ( DYNDEP .and. ITFRE /= 0 ) then
                                 SPECTRAL_WINDOW%ISCMIN(1:MDC) = 0
                                 SPECTRAL_WINDOW%ISCMAX(1:MDC) = 0
                                 do seg = 1, SPECTRAL_WINDOW%nseg
                                    SPECTRAL_WINDOW%ISCMIN(SPECTRAL_WINDOW%seg_first(seg):SPECTRAL_WINDOW%seg_last(seg)) = 1
                                    SPECTRAL_WINDOW%ISCMAX(SPECTRAL_WINDOW%seg_first(seg):SPECTRAL_WINDOW%seg_last(seg)) = MSC
                                 enddo
                              endif
                           endif
                        endif

                        ! this trick assures to calculate Ursell number and quadruplets only
                        ! once in each vertex during an iteration
                        swpnr = 0
                        if ( .not.vert_any_updated ) swpnr = 1

                        ! fill dispersion for the two upwave stencil vertices (IC=2,3)

                        IF (timing_enabled) CALL SWTSTA(110)
                        if ( fast_prop_copy ) then
                           kwave(1:MSC, 2) = prop_kwave(1:MSC, vu(1))
                           cgo  (1:MSC, 2) = prop_cgo  (1:MSC, vu(1))
                           kwave(1:MSC, 3) = prop_kwave(1:MSC, vu(2))
                           cgo  (1:MSC, 3) = prop_cgo  (1:MSC, vu(2))
                        else
                           call SwanDispParm ( kwave, cgo, dmw, compda(1,JDP2), compda(1,JMUDL2), spcsig, &
                                               st_kc, st_nm, ic_first=2, ic_last=3 )
                        endif
                        IF (timing_enabled) CALL SWTSTO(110)

                        ! Only materialize 2D cax/cay when a downstream routine actually reads them.

                        if ( need_cax_cell ) then
                           IF (timing_enabled) CALL SWTSTA(111)
                           if ( .not.vert_cax_done ) then
                              call SwanPropvelX ( cax, cay, compda(1,JVX2), compda(1,JVY2), cgo, spcdir(1,2), spcdir(1,3), &
                                                  diffr, st_kc, st_nm, ic_first=1, ic_last=1 )
                              vert_cax_done = .true.
                           endif
                           call SwanPropvelX ( cax, cay, compda(1,JVX2), compda(1,JVY2), cgo, spcdir(1,2), spcdir(1,3), &
                                               diffr, st_kc, st_nm, ic_first=2, ic_last=3, &
                                               is_first=isslow, is_last=SPECTRAL_WINDOW%ISSTOP, &
                                               id_lo=SPECTRAL_WINDOW%IDDLOW, id_hi=SPECTRAL_WINDOW%IDDTOP )
                           IF (timing_enabled) CALL SWTSTO(111)
                        endif

                        ! compute propagation velocities in spectral space; skip cad (or the whole
                        ! call) when rank-1 STRSD_RANK1 handles refraction directly from vert_rx/ry.

                        if ( .not.use_rank1_refr_cell .or. (ITFRE /= 0 .and. (DYNDEP .or. ICUR /= 0)) ) then
                           IF (timing_enabled) CALL SWTSTA(113)
                           call SwanPropvelS (cad, cas, compda(1,JVX2), compda(1,JVY2), compda(1,JDP1), &
                                 compda(1,JDP2), cax, cay, kwave, cgo, spcsig, SPECTRAL_WINDOW, &
                                 spcdir(1,2), spcdir(1,3), spcdir(1,4), spcdir(1,5), spcdir(1,6), rdx, &
                                 rdy, dhdx, dhdy, dkdx, dkdy, duxdx, duxdy, duydx, duydy, diffr, st_kc, st_nm, &
                                 skip_cad=use_rank1_refr_cell)
                           IF (timing_enabled) CALL SWTSTO(113)
                        endif

                        ! estimate action density in case of first iteration at cold start in stationary mode
                        ! (since it is zero in first stationary run)

                        lpredt = iter_lpredt
                        initial_prediction_pass = lpredt
                        cell_has_obst = .false.
                        prediction_loop: do
                           if ( initial_prediction_pass ) then
                              compda(ivert,JHS) = 0.
                              initial_prediction_pass = .false.
                           else
                              if ( lpredt ) then
                                 ! XCGRID/YCGRID omitted: only used on the OPTG==3 branch, never for unstructured.
                                 call SPREDT (swpnr , ac2   , cax  , cay  , spectral_window, &
                                              anybin, rdx=rdx, rdy=rdy, obredf=obredf, IGP=st_kc(1), &
                                              st_ix1=st_ix(1), st_iy1=st_iy(1), st_ix2=st_ix(2), st_iy2=st_iy(2), &
                                              st_ix3=st_ix(3), st_iy3=st_iy(3), st_kc2=st_kc(2), st_kc3=st_kc(3), TESTFL=TESTFL)
                                 lpredt = .false.
                              endif

                              ! calculate various integral parameters

                              IF (timing_enabled) CALL SWTSTA(116)
                              call SINTGRL (spcdir, kwave, ac2, compda(1,JDP2), POINT_INTEGRALS, &
                                    rdx, rdy, dummy, compda(1,JQB), compda(1,JPBOT), compda(1, &
                                    JBOTLV), compda(1,JGAMMA), swpnr, urmstop, SPECTRAL_WINDOW, &
                                    triads, spectral_powers%value, &
                                    thread_workspaces%unstructured(tid)%source%wcap, st_kc(1), &
                                    st_kc(2), st_kc(3), st_ix(1), st_iy(1), TESTFL)
                              IF (timing_enabled) CALL SWTSTO(116)

                              compda(ivert,JHS) = POINT_INTEGRALS%hs
                           endif

                           ! compute transmission and/or reflection if obstacle is present in computational stencil

                           IF (timing_enabled) CALL SWTSTA(136)
                           if ( NUMOBS > 0 ) then
                              if ( obst_dirty ) then
                                 obredf = 1.
                                 reflso = 0.
                                 obst_dirty = .false.
                              endif

                              ! determine obstacle for the link(s) in the computational stencil

                              do j = 1, cell(icell)%nof

                                 ! determine vertices of the local face

                                 vb = cell(icell)%face(j)%atti(FACEV1)
                                 ve = cell(icell)%face(j)%atti(FACEV2)

                                 if ( vb==ivert .or. ve==ivert ) then

                                    if ( vb==vu(1) .or. ve==vu(1) ) then

                                       iface = cell(icell)%face(j)%atti(FACEID)
                                       link(1) = cross(iface)

                                    elseif ( vb==vu(2) .or. ve==vu(2) ) then

                                       iface = cell(icell)%face(j)%atti(FACEID)
                                       link(2) = cross(iface)

                                    endif

                                 endif

                              enddo

                              if ( link(1)/=0 .or. link(2)/=0 ) then
                                 obst_dirty = .true.
                                 cell_has_obst = .true.

                                 ! KGRPNT/XCGRID/YCGRID omitted: only used on the OPTG/=5 branch, never for unstructured.
                                 call SWTRCF ( compda(1,JDP2), compda(1,JWLV2), compda(1,JHS)  , link, obredf    , ac2, reflso, &
                                               cax=cax       , cay=cay        , rdx=rdx        , rdy=rdy         , anybin=anybin, &
                                               spcsig=spcsig , spcdir=spcdir  , cgo=cgo        , kwave=kwave     , &
                                               hss2=compda(1,JHSS2), tss2=compda(1,JTSS2), dss2=compda(1,JDSS2), &
                                               kcgrd=st_kc, ixcgrd=st_ix, iycgrd=st_iy, TESTFL=TESTFL )

                              endif

                           endif
                           IF (timing_enabled) CALL SWTSTO(136)
                           if (.not.lpredt) exit prediction_loop
                        enddo prediction_loop

                        ! compute the transport part of the action balance equation

                        IF (timing_enabled) CALL SWTSTA(118)
                        if ( use_rank1_refr_cell ) then
                           if ( vc_all_wet(vc) ) then
                              cell_is_refr_max = vert_is_refr_max(ivert)
                           else
                              cell_is_refr_max = 0
                           endif
                           call SwanTranspAc ( amat  , rhs   , leakcf, ac2   , ac1   , &
                                               cgo   , cax   , cay   , cad   , cas   , &
                                               anybin, rdx   , rdy   , spcsig, spcdir, &
                                               obredf, spectral_window, isslow, anyblk, &
                                               trac0 , trac1 , st_kc, st_co, st_nm, TESTFL, &
                                               use_rank1_xy=can_rank1_xy, no_obst=(.not.cell_has_obst), &
                                               use_rank1_refr=.true., rx_refr=vert_rx(:,ivert), ry_refr=vert_ry(:,ivert), &
                                               is_refr_max=cell_is_refr_max, &
                                               zero_high_refr=(balance_residual%enabled .or. DYNDEP) )
                        else
                           call SwanTranspAc ( amat  , rhs   , leakcf, ac2   , ac1   , &
                                               cgo   , cax   , cay   , cad   , cas   , &
                                               anybin, rdx   , rdy   , spcsig, spcdir, &
                                               obredf, spectral_window, isslow, anyblk, &
                                               trac0 , trac1 , st_kc, st_co, st_nm, TESTFL, &
                                               use_rank1_xy=can_rank1_xy, no_obst=(.not.cell_has_obst) )
                        endif
                        IF (timing_enabled) CALL SWTSTO(118)

                        ! compute the source part of the action balance equation

                        if ( .not.OFFSRC ) then

                           ! initialize wind friction velocity and Pierson Moskowitz frequency

                           ufric = 1.e-15
                           POINT_INTEGRALS%fpm   = 1.e-15

                           ! compute the wind speed, mean wind direction, the PM frequency,
                           ! wind friction velocity and the minimum and maximum counters for
                           ! active wind input

                           IF (timing_enabled) CALL SWTSTA(115)
                           if ( IWIND > 0 ) call WINDP1 (POINT_INTEGRALS%wind10, thetaw, &
                                 SPECTRAL_WINDOW, POINT_INTEGRALS%fpm, ufric, compda(1,JWX2), &
                                 compda(1,JWY2), anywnd, spcdir, compda(1,JVX2), compda(1,JVY2), &
                                 spcsig, ac2, genc0, kwave, st_kc(1), st_nm, TESTFL, RDFSIN)
                           IF (timing_enabled) CALL SWTSTO(115)
                           if ( IWIND > 0 .and. IWIND /= 4 ) compda(ivert,JUSTAR) = ufric

                           ! fill in the triad interpolation and scaling factors for current grid point

                           if (ITRIAD == 1 .or. ITRIAD == 11) then
                              qtl2(:,1) = triads%scaling(:,st_kc(1),1)
                              qtl2(:,2) = triads%scaling(:,st_kc(1),2)
                           else if (ITRIAD == 2 .or. ITRIAD == 3) then
                              qtl1(:,1) = triads%interpolation(:,1)
                              qtl1(:,2) = triads%interpolation(:,2)
                              qtl2(:,1) = triads%scaling(:,st_kc(1),1)
                              qtl2(:,2) = triads%scaling(:,st_kc(1),2)
                              qtl2(:,3) = triads%scaling(:,st_kc(1),3)
                              qtl2(:,4) = triads%scaling(:,st_kc(1),4)
                           else if (ITRIAD == 5) then
                              qtl1(:,1) = triads%interpolation(:,1)
                              qtl1(:,2) = triads%interpolation(:,2)
                              qtl2(:,1) = triads%scaling(:,st_kc(1),1)
                              qtl2(:,2) = triads%scaling(:,st_kc(1),2)
                           endif

                           ! compute the source terms

                           IF (timing_enabled) CALL SWTSTA(117)
                           if ( IGEN /= 4 ) then
                              call SOURCE (iter, st_ix(1), st_iy(1), swpnr, kwave, spcsig, spcdir(1, &
                                    2), spcdir(1,3), ac2, compda(1,JDP2), amat(1,1,1), rhs, &
                                    POINT_INTEGRALS, ufric, compda(1,JVX2), compda(1,JVY2), &
                                    SPECTRAL_WINDOW, TEST_OUTPUT, thetaw, groww, alimw, &
                                    thread_workspaces%unstructured(tid)%source%dia, memnl4, cgo, &
                                    spcdir, anywnd, dmw, fbd, membrg, cas, qtl1, qtl2, memsina, &
                                    memsinb, SOURCE_BUDGET, xis, compda(1,JFRC2), it, compda(1, &
                                    JNPLA2), compda(1,JTURB2), compda(1,JMUDL2), compda(1,JAICE2), &
                                    compda(1,JHICE2), anybin, reflso, urmstop, triads, snl4, &
                                    spectral_powers, &
                                          thread_workspaces%unstructured(tid)%source%wcap, st_kc(1), st_kc, st_nm, TESTFL, IPTST, &
                                          RDFSIN)
                           endif
                           if ( IQCM > 0 .or. IGEN == 4 ) then
                              call QCSOURCE (rhs, amat(1,1,1), iter, ac2, compda(1,JDP2), compda(1, &
                                    JVX2), compda(1,JVY2), swpnr, st_ix(1), st_iy(1), rdx, rdy, &
                                    kwave, cgo, thread_workspaces%unstructured(tid)%source%fft, &
                                    memqcm, memqcb, swtsda(1,1,1,JPQCS), swtsda(1,1,1,JPWBRK), &
                                    SOURCE_BUDGET, spcsig, spcdir, SPECTRAL_WINDOW, spcdir(1,2), &
                                    spcdir(1,3), POINT_INTEGRALS%etot, POINT_INTEGRALS%hm, &
                                    POINT_INTEGRALS%qbloc, POINT_INTEGRALS%smebrk, &
                                    POINT_INTEGRALS%kteta, POINT_INTEGRALS%kmespc, &
                                    thread_workspaces%unstructured(tid)%source%wcap%mean_frequency_wam, &
                                          st_kc(1), st_kc, TESTFL, IPTST, PROPSC)
                           endif
                           IF (timing_enabled) CALL SWTSTO(117)

                        endif

                        ! update action density by means of solving the action balance equation

                        if ( ACUPDA ) then

                           ! defect of the balance at the current spectrum, before relaxation
                           ! and limiting can make it look smaller

                           if ( balance_residual%enabled ) call &
                                 accumulate_balance_defect(balance_residual, st_kc(1), &
                                 spectral_window, ac2(1,1,st_kc(1)), spcsig, amat(1,1,4), amat(1,1, &
                                 1), amat(1,1,5), rhs, amat(1,1,2), amat(1,1,3), anyblk)

                           ! preparatory steps before solving system of equations

                           IF (timing_enabled) CALL SWTSTA(119)
                           fast_sector_solpre = .not.DYNDEP .and. ICUR == 0 .and. FULCIR .and. &
                                                SPECTRAL_WINDOW%exact_sector .and. SPECTRAL_WINDOW%same_range .and. &
                                                .not.TESTFL
                           call SOLPRE(ac2, ac2old, SYSTEM_MATRIX, SPECTRAL_WINDOW, anybin, idtot, istot, spcsig, st_kc(1), &
                                       TESTFL, SECTOR_ONLY=fast_sector_solpre)
                           IF (timing_enabled) CALL SWTSTO(119)

                           if ( IREFR == 0 .and. ITFRE == 0 ) then

                              ! no refraction and no frequency shift
                              ! no need to solve a system, just update solution

                              IF (timing_enabled) CALL SWTSTA(120)
                              do is = 1, MSC
                                 do iddum = idcmin(is), idcmax(is)
                                    id = mod(iddum-1+MDC, MDC) + 1
                                    rval1 = amat(id,is,1)
                                    if ( abs(rval1) > 1.e-20 ) then
                                       rval2 = rval1
                                    else
                                       rval2 = sign(1.e-20,rval1)
                                    endif
                                    ac2(id,is,ivert) = rhs(id,is) / rval2
                                 enddo
                              enddo

                              ! set system to zero

                              amat(:,:,1) = 0.
                              rhs         = 0.
                              IF (timing_enabled) CALL SWTSTO(120)

                           elseif ( .not.DYNDEP .and. ICUR == 0 .or. int(PNUMS(PNUMS_SCHEMEFR)) == 0 ) then

                              ! propagation in theta space only
                              ! solve tridiagonal system of equations using Thomas' algorithm

                              IF (timing_enabled) CALL SWTSTA(120)
                              if ( use_rank1_refr_cell ) then
                                 call SOLMAT (SPECTRAL_WINDOW, ac2, SYSTEM_MATRIX, st_kc(1), TESTFL, &
                                              IS_REFR_MAX=cell_is_refr_max)
                              else
                                 call SOLMAT (SPECTRAL_WINDOW, ac2, SYSTEM_MATRIX, st_kc(1), TESTFL)
                              endif
                              IF (timing_enabled) CALL SWTSTO(120)

                           else

                              ! propagation in both sigma and theta spaces

                              if ( int(PNUMS(PNUMS_SCHEMEFR)) == 1 ) then

                                 ! implicit scheme in sigma space
                                 ! solve pentadiagonal system of equations using SIP solver

                                 IF (timing_enabled) CALL SWTSTA(120)
                                 call SWSIP (ac2, SYSTEM_MATRIX, ac2old, PNUMS(PNUMS_EPS2), &
                                       nint(PNUMS(PNUMS_SIPMAX)), nint(PNUMS(PNUMS_SIPPRN)), inocnt, &
                                       SPECTRAL_WINDOW, st_kc(1), st_ix(1), st_iy(1), TESTFL)
                                 IF (timing_enabled) CALL SWTSTO(120)

                              elseif (int(PNUMS(PNUMS_SCHEMEFR)) == 2 ) then

                                 ! explicit scheme in sigma space
                                 ! solve tridiagonal system of equations using Thomas' algorithm

                                 IF (timing_enabled) CALL SWTSTA(120)
                                 call SOLMT1  (SPECTRAL_WINDOW, ac2, SYSTEM_MATRIX, anyblk, st_kc(1), TESTFL)
                                 IF (timing_enabled) CALL SWTSTO(120)

                              endif

                           endif

                           ! if negative action density occur rescale with a factor

                           IF (timing_enabled) CALL SWTSTA(121)
                           if ( BRESCL ) call RESCALE (ac2, SPECTRAL_WINDOW, nrscal, st_kc(1), TESTFL)
                           IF (timing_enabled) CALL SWTSTO(121)

                           ! store propagation, generation, dissipation, redistribution, leak and radiation stress in present vertex

                           IF (timing_enabled) CALL SWTSTA(124)
                           if ( LADDS ) &
                              call ADDDIS ( compda(1,JDISS), compda(1,JLEAK), ac2   , anybin , &
                                            disc0          , disc1          , &
                                            genc0          , genc1          , &
                                            redc0          , redc1          , &
                                            trac0          , trac1          , &
                                            amat(1,1,4)    , amat(1,1,5)    , &
                                            amat(1,1,2)    , amat(1,1,3)    , &
                                            compda(1,JDSXB), compda(1,JDSXS), compda(1,JDSXW), &
                                            compda(1,JDSXV), compda(1,JDSXT), compda(1,JDSXM), &
                                            compda(1,JDSXI), &
                                            compda(1,JDSXL), &
                                            compda(1,JGSXW), compda(1,JGENR), &
                                            compda(1,JRSXQ), compda(1,JRSXT), compda(1,JRSXB), &
                                            compda(1,JRSXC), compda(1,JREDS), &
                                            compda(1,JTSXG), compda(1,JTSXT), &
                                            compda(1,JTSXS), compda(1,JTRAN), &
                                            leakcf         , compda(1,JRADS), spcsig           , st_kc(1), SPECTRAL_WINDOW)
                           IF (timing_enabled) CALL SWTSTO(124)

                           ! limit the change of the spectrum

                           IF (timing_enabled) CALL SWTSTA(122)
                           if ( PNUMS(PNUMS_LIMGRW) < 100. ) call PHILIM ( ac2, ac2old, cgo, kwave, &
                                 spcsig, anybin, islmin, nflim, POINT_INTEGRALS%qbloc, st_kc(1), SPECTRAL_WINDOW )
                           IF (timing_enabled) CALL SWTSTO(122)

                           ! reduce the computed energy density if the value is larger then the limit value
                           ! as computed in SOURCE in case of first or second generation mode

                           IF (timing_enabled) CALL SWTSTA(123)
                           if ( IWIND == 1 .or. IWIND == 2 ) call WINDP3 (SPECTRAL_WINDOW, alimw, ac2, groww, st_kc(1), TESTFL)
                           IF (timing_enabled) CALL SWTSTO(123)

                           ! store some infinity norms meant for convergence check

                           if ( PNUMS(PNUMS_STOPTY) == 2. ) call SWACC (ac2, ac2old, acnrms, SPECTRAL_WINDOW, st_kc(1))

                        endif

                     endif

                     ! tag updated vertex in present cell

                     vert(ivert)%updated(jc) = icell
                     vert_any_updated        = .true.

                  enddo celloop

               endif

               if ( use_dag ) then
                  ! Release fence: make writes to ac2(:,:,ivert) and compda(ivert,:)
                  ! visible before notifying downwave neighbours.
                  !$omp flush
                  nready = 0
                  do e = dag_head(ivert, swpdir), dag_head(ivert + 1, swpdir) - 1
                     m = dag_nbr(e, swpdir)
                     !$omp atomic capture
                     dag_rem(m) = dag_rem(m) - 1
                     rem = dag_rem(m)
                     !$omp end atomic
                     if ( rem == 0 ) then
                        nready = nready + 1
                        local_ready(nready) = m
                     endif
                  enddo
                  if ( nready > 0 ) then
                     ! Acquire fence so a local handoff sees writes from every upwave parent.
                     !$omp flush
                     !$omp atomic read
                     cur_head = q_head
                     !$omp atomic read
                     cur_tail = q_tail
                     if ( cur_tail - cur_head >= nth ) then
                        next_vert = local_ready(1)
                        if ( nready > 1 ) then
                           !$omp critical(unstruc_dag_q)
                           ready_q(q_tail+1:q_tail+nready-1) = local_ready(2:nready)
                           !$omp flush(ready_q)
                           !$omp atomic update
                           q_tail = q_tail + nready - 1
                           !$omp end critical(unstruc_dag_q)
                        endif
                     else
                        !$omp critical(unstruc_dag_q)
                        ready_q(q_tail+1:q_tail+nready) = local_ready(1:nready)
                        !$omp flush(ready_q)
                        !$omp atomic update
                        q_tail = q_tail + nready
                        !$omp end critical(unstruc_dag_q)
                     endif
                  endif
                  !$omp atomic
                  done_count = done_count + 1
               endif

            enddo vertloop

            if ( .not.use_dag .and. nth > 1 ) then
               !$omp barrier
            endif

         enddo frontloop

         sdir = sdir + PI2/real(n)

         ! synchronize threads before starting next sweep
         !$omp barrier

      enddo sweeploop

      ! global sum to inocnv counter
      !
      !$omp atomic
      inocnv = inocnv + inocnt

      ! synchronize threads before checking stop criterion
      !$omp barrier
      !
      ! exchange action densities with neighbours in parallel run (one batched
      ! MPI round for all MDC*MSC spectral bins per vertex).

      if ( ACUPDA .and. PARLL ) then
         !$omp single
         IF (timing_enabled) CALL SWTSTA(213)
         call metis_exchange_real_3d(ac2)
         IF (timing_enabled) CALL SWTSTO(213)
         !$omp end single
      endif

      ! store the source terms assembled in test points per iteration in the files IFPAR, IFS1D and IFS2D
      !
      !$omp master
      IF (timing_enabled) CALL SWTSTA(105)
      if ( NPTST > 0 .and. NSTATM == 0 ) then
         if ( IFPAR > 0 ) write (IFPAR,"(i4, t41, 'iteration')") iter
         if ( IFS1D > 0 ) write (IFS1D,"(i4, t41, 'iteration')") iter
         if ( IFS2D > 0 ) write (IFS2D,"(i4, t41, 'iteration')") iter
         ! KGRPNT is omitted: unstructured (OPTG=5) never uses it (see PLTSRC decl).
         call PLTSRC ( swtsda(1,1,1,JPWNDS), swtsda(1,1,1,JPWNDD), swtsda(1,1,1,JPWCAP), swtsda(1,1,1,JPBTFR), &
                       swtsda(1,1,1,JPWBRK), swtsda(1,1,1,JP4S)  , swtsda(1,1,1,JP4D)  , swtsda(1,1,1,JPTRI) , &
                       swtsda(1,1,1,JPVEGT), swtsda(1,1,1,JPTURB), swtsda(1,1,1,JPMUD) , swtsda(1,1,1,JPICE) , &
                       swtsda(1,1,1,JPBRAG), swtsda(1,1,1,JPQCS) , &
                       swtsda(1,1,1,JPSWEL), &
                       ac2                 , spcsig              , compda(1,JDP2)      , xytst               )
      endif
      IF (timing_enabled) CALL SWTSTO(105)

      ! indicate number of vertices in which rescaling has taken place
      ! (only for debug purposes)

      if ( ITEST >= 30 .or. idebug == 1 ) then

         nwetp = 0.
         do ivert = 1, nverts
            if ( vert(ivert)%active ) nwetp = nwetp +1.
         enddo
         call SWREDUCE( nwetp, 1, SWSUM )

         mxnfr = maxval(nrscal)
         npfr  = count(mask=nrscal>0)

         ! perform global reductions in parallel run

         call SWREDUCE( npfr , 1, SWSUM )
         call SWREDUCE( mxnfr, 1, SWMAX )

         frac = real(npfr)*100./nwetp
         if ( npfr > 0 ) write (PRINTF, &
               "(1x,'use of ',a9,' in ',f6.2,' % of active vertices with maximum in spectral space = ',i4)") &
               'rescaling', frac, mxnfr
         if ( NSTATC == 0 .and. npfr > 0 .and. IAMMASTER ) write (SCREEN, &
               "(1x,'use of ',a9,' in ',f6.2,' % of active vertices with maximum in spectral space = ',i4)") &
               'rescaling', frac, mxnfr

      endif

      ! indicate number of vertices in which limiter has taken place
      ! (only for debug purposes)

      if ( ITEST >= 30 .or. idebug == 1 ) then

         nwetp = 0.
         do ivert = 1, nverts
            if ( vert(ivert)%active ) nwetp = nwetp +1.
         enddo
         call SWREDUCE( nwetp, 1, SWSUM )

         mxnfl = maxval(nflim)
         npfl  = count(mask=nflim>0)

         ! perform global reductions in parallel run

         call SWREDUCE( npfl , 1, SWSUM )
         call SWREDUCE( mxnfl, 1, SWMAX )

         frac = real(npfl)*100./nwetp
         if ( npfl > 0 ) write (PRINTF, &
               "(1x,'use of ',a9,' in ',f6.2,' % of active vertices with maximum in spectral space = ',i4)") 'limiter', frac, mxnfl
         if ( NSTATC == 0 .and. npfl > 0 .and. IAMMASTER ) write (SCREEN, &
               "(1x,'use of ',a9,' in ',f6.2,' % of active vertices with maximum in spectral space = ',i4)") 'limiter', frac, mxnfl

         mnisl = minval(islmin)

         call SWREDUCE( mnisl, 1, SWMIN )

         if ( npfl > 0 ) write (PRINTF, &
               "(1x,'lowest frequency occured above which limiter is applied = ',f7.4,' Hz')") spcsig(mnisl)/PI2
         if ( NSTATC == 0 .and. npfl > 0 .and. IAMMASTER ) write (SCREEN, &
               "(1x,'lowest frequency occured above which limiter is applied = ',f7.4,' Hz')") spcsig(mnisl)/PI2

      endif

      ! indicate number of vertices in which the SIP solver did not converged
      ! (only for debug purposes)

      if ( ITEST >= 30 .or. idebug == 1 ) then
         call SWREDUCE( inocnv , 1, SWSUM )
         if ( (DYNDEP .or. ICUR /= 0) .and. inocnv /= 0 ) then
            write (PRINTF,"(2x,'SIP solver: no convergence in ',i4,' vertices')") inocnv
         endif
      endif
      !$omp end master
      !$omp barrier
      !
      ! exchange array COMPDA with neighbours in parallel run (one batched
      ! MPI round for all MCMVAR columns).

      if ( PARLL ) then
         !$omp single
         IF (timing_enabled) CALL SWTSTA(213)
         call metis_exchange_real_2d(compda)
         IF (timing_enabled) CALL SWTSTO(213)
         !$omp end single
      endif

      ! store QC bulk dissipation to previous iteration

      if ( ISURF > 0 .and. IGEN == 4 ) then
         !$omp single
         disbk0 = disbk1
         if ( PARLL ) call metis_exchange_real(disbk0)
         !$omp end single
      endif

      ! defect of the action balance over the active vertices, counted
      ! as the accuracy check counts them; the single's barrier makes
      ! residual_reached visible to every thread before the exit tests

      if ( balance_residual%enabled ) then
         !$omp single
         do ivert = 1, nverts
            residual_counted(ivert) = vert(ivert)%active
         enddo
         call summarize_balance_residual(balance_residual, residual_counted, residual_supported, residual_summary)
         residual_reached = balance_residual_reached(residual_summary, PNUMS(PNUMS_RESTOL))
         !$omp end single
      endif

      ! info regarding the iteration process and the accuracy

      if ( PNUMS(PNUMS_STOPTY) <= 1. ) then

         IF (timing_enabled) CALL SWTSTA(102)
         if ( PNUMS(PNUMS_STOPTY) == 0. ) then

            call SwanConvAccurPar ( accur, hscurr, tmcurr, compda(1,JDHS), compda(1,JDTM), xytst, spcsig, ac2, &
               conv_sums )

         else

            call SwanConvStopc ( accur, hscurr, hsprev, hsdifc, tmcurr, tmprev, tmdifc, compda(1, &
                  JDHS), compda(1,JDTM), xytst, spcsig, ac2, conv_sums=conv_sums )

         endif

         !$omp master
         if ( iter == 1 ) then
            accur = -9999.
            write (PRINTF,"('       not possible to compute accuracy, first iteration',/)")
            if ( NSTATC == 0 .and. IAMMASTER ) write (SCREEN,"('       not possible to compute accuracy, first iteration',/)")
         else
            write (PRINTF,"(' accuracy OK in ',f6.2,' % of wet grid points (',f6.2,' % required)',/ )") accur, PNUMS(PNUMS_NPNTS)
            if ( NSTATC == 0 .and. IAMMASTER ) write (SCREEN, &
                  "(' accuracy OK in ',f6.2,' % of wet grid points (',f6.2,' % required)',/ )") accur, PNUMS(PNUMS_NPNTS)
         endif
         if ( balance_residual%enabled ) call write_balance_residual(PRINTF, residual_summary, PNUMS(PNUMS_RESTOL))
         if ( balance_residual%enabled .and. NSTATC == 0 .and. IAMMASTER ) call &
               write_balance_residual(SCREEN, residual_summary, PNUMS(PNUMS_RESTOL))
         !$omp end master
         IF (timing_enabled) CALL SWTSTO(102)
         ! every thread must see accur as the master leaves it before deciding
         !$omp barrier

         ! if accuracy has been reached then terminates iteration process

         if ( accur >= PNUMS(PNUMS_NPNTS) .and. residual_reached ) exit iterloop

      elseif ( PNUMS(PNUMS_STOPTY) == 2. ) then

         !$omp master
         IF (timing_enabled) CALL SWTSTA(102)
         write (PRINTF,"(7x,'Rho            ','Maxnorm   ','  Stoppingcrit.')")
         if ( NSTATC == 0 .and. IAMMASTER ) write (SCREEN,"(7x,'Rho            ','Maxnorm   ','  Stoppingcrit.')")
         if ( iter == 1 ) then
            stopcr = -9999.
            write (PRINTF,"('       not possible to compute accuracy, first iteration',/)")
            if ( NSTATC == 0 .and. IAMMASTER ) write (SCREEN,"('       not possible to compute accuracy, first iteration',/)")
         else
            if ( acnrms(1) < 1.e-20 .or. acnrmo < 1.e-20 ) then
               write (PRINTF,"('       norm less then 1e-20, no stopping criterion',/)")
               if ( NSTATC == 0 .and. IAMMASTER ) write (SCREEN,"('       norm less then 1e-20, no stopping criterion',/)")
            else
               rhof   = acnrms(1)/acnrmo
               stopcr = PNUMS(PNUMS_DREL)*acnrms(2)*(1.-rhof)/rhof
               write (PRINTF,"(1x,ss,'  ',1pe13.6e2,'  ',1pe13.6e2,'  ',1pe13.6e2,/)") rhof, acnrms(1), stopcr
               if ( NSTATC == 0 .and. IAMMASTER ) write (SCREEN, &
                     "(1x,ss,'  ',1pe13.6e2,'  ',1pe13.6e2,'  ',1pe13.6e2,/)") rhof, acnrms(1), stopcr
            endif
         endif
         acnrmo = acnrms(1)
         if ( balance_residual%enabled ) call write_balance_residual(PRINTF, residual_summary, PNUMS(PNUMS_RESTOL))
         if ( balance_residual%enabled .and. NSTATC == 0 .and. IAMMASTER ) call &
               write_balance_residual(SCREEN, residual_summary, PNUMS(PNUMS_RESTOL))
         IF (timing_enabled) CALL SWTSTO(102)
         !$omp end master
         ! every thread must see stopcr as the master leaves it before deciding
         !$omp barrier
         !
         ! if accuracy has been reached then terminates iteration process

         if ( acnrms(1) < stopcr .and. residual_reached ) exit iterloop

      endif

   enddo iterloop
   IF (timing_enabled) CALL SWTSTO(103)

   ! deallocation of private arrays

   IF (timing_enabled) CALL SWTSTA(101)
   deallocate(local_ready)
   deallocate(  cad)
   deallocate(  cas)
   deallocate(  cax)
   deallocate(  cay)
   deallocate(  cgo)
   deallocate(kwave)
   deallocate(  dmw)

   deallocate(idcmax)
   deallocate(idcmin)
   deallocate(iscmax)
   deallocate(iscmin)
   deallocate(anybin)

   deallocate(  amat)
   deallocate(   rhs)
   deallocate(ac2old)

   deallocate(anywnd)
   deallocate(obredf)
   deallocate(reflso)
   deallocate( alimw)
   deallocate( groww)
   deallocate(anyblk)

   deallocate( disc0)
   deallocate( disc1)
   deallocate( genc0)
   deallocate( genc1)
   deallocate( redc0)
   deallocate( redc1)
   deallocate( trac0)
   deallocate( trac1)
   deallocate(leakcf)

   deallocate(dkdx)
   deallocate(dkdy)

   deallocate(fbd)

   call thread_workspaces%unstructured(tid)%source%fft%release()

   call thread_workspaces%unstructured(tid)%source%dia%release()

   deallocate(qtl1)
   deallocate(qtl2)
   IF (timing_enabled) CALL SWTSTO(101)

   ! give the thread the underflow mode back that it came with
   !
   if ( ieee_support_underflow_control(1.) ) call ieee_set_underflow_mode(underflow_was_gradual)
   !
   ! the first thread leaves its test flag and its reduction factor of the
   ! wind input for the part of the program that follows
   !
   !$omp master
   TESTFL_MASTER = TESTFL
   RDFSIN_MASTER = RDFSIN
   !$omp end master
   !
   ! end of parallel region
   !
   !$omp end parallel

   !
   ! store the source terms assembled in test points per time step in the files IFPAR, IFS1D and IFS2D

   IF (timing_enabled) CALL SWTSTA(105)
   if ( NPTST > 0 .and. NSTATM == 1 ) then
      if ( IFPAR > 0 ) write (IFPAR,"(a , t41, 'date-time')") CHTIME
      if ( IFS1D > 0 ) write (IFS1D,"(a , t41, 'date-time')") CHTIME
      if ( IFS2D > 0 ) write (IFS2D,"(a , t41, 'date-time')") CHTIME
      ! KGRPNT is omitted: unstructured (OPTG=5) never uses it (see PLTSRC decl).
      call PLTSRC ( swtsda(1,1,1,JPWNDS), swtsda(1,1,1,JPWNDD), swtsda(1,1,1,JPWCAP), swtsda(1,1,1,JPBTFR), &
                    swtsda(1,1,1,JPWBRK), swtsda(1,1,1,JP4S)  , swtsda(1,1,1,JP4D)  , swtsda(1,1,1,JPTRI) , &
                    swtsda(1,1,1,JPVEGT), swtsda(1,1,1,JPTURB), swtsda(1,1,1,JPMUD) , swtsda(1,1,1,JPICE) , &
                    swtsda(1,1,1,JPBRAG), swtsda(1,1,1,JPQCS) , &
                    swtsda(1,1,1,JPSWEL), &
                    ac2                 , spcsig              , compda(1,JDP2)      , xytst               )
   endif
   IF (timing_enabled) CALL SWTSTO(105)

   ! deallocation of shared arrays

   IF (timing_enabled) CALL SWTSTA(101)
   deallocate(islmin)
   deallocate( nflim)
   deallocate(nrscal)

   deallocate(hscurr)
   deallocate(hsprev)
   deallocate(hsdifc)
   deallocate(tmcurr)
   deallocate(tmprev)
   deallocate(tmdifc)

   call balance_residual%finish()
   if ( allocated(residual_counted) ) deallocate(residual_counted)

   deallocate(dag_rem, ready_q)
   deallocate(vc_head, vc_icell, vc_vu, vc_rdx, vc_rdy, vc_th1, vc_th2, vc_all_wet)
   deallocate(vc_idmin, vc_idmax, vc_idtot, vc_nseg, vc_slo, vc_shi, vc_exact)
   deallocate(vert_dhdx, vert_dhdy, vert_duxdx, vert_duxdy, vert_duydx, vert_duydy)
   deallocate(vert_coslat, vert_rx, vert_ry, vert_is_refr_max)

   deallocate(swtsda)

   deallocate(memnl4)
   deallocate(membrg)
   deallocate(memqcm)
   deallocate(memsina)
   deallocate(memsinb)
   deallocate(memqcb)

   IF (timing_enabled) CALL SWTSTO(101)

end subroutine SwanCompUnstruc

subroutine SwanConvAccurPar ( accur, hscurr, tmcurr, delhs, deltm, xytst, spcsig, ac2, conv_sums )
!  OpenMP-parallel companion to SwanConvAccur, called by all threads inside
!  SwanCompUnstruc's active parallel region. Distributes the spectral-moment
!  loop across threads with deterministic mean reductions while keeping
!  SwanConvAccur's upstream procedure untouched.
   use, intrinsic :: iso_fortran_env, only: real64
   use swan_service_interfaces, only: STRACE
   use swan_diagnostics_level
   use swan_numerics
   use swan_spectral_grid
   use swan_math_constants
   use swan_test_output
   use m_parall
   use SwanGriddata
   use SwanGridobjects

   implicit none(type, external)

   integer, dimension(NPTST), intent(in)       :: xytst
   real, intent(out)                           :: accur
   real, dimension(MDC,MSC,nverts), intent(in) :: ac2
   real, dimension(nverts), intent(out)        :: delhs
   real, dimension(nverts), intent(out)        :: deltm
   real, dimension(nverts), intent(inout)      :: hscurr
   real, dimension(nverts), intent(inout)      :: tmcurr
   real, dimension(MSC), intent(in)            :: spcsig
   real(real64), dimension(4), intent(inout)   :: conv_sums

   integer, save :: ient = 0
   integer :: id, is, ivert, npacc_loc
   real :: ddir_fr, fact, hsabs, hsoval, hsprev, hsrel, hsmean
   real :: m0, m1, npacc, nwetp, s_sum, sig2(MSC), tmmean, tmabs, tmoval, tmprev, tmrel
   type(verttype), dimension(:), pointer :: vert

   if (NPTST > 0) then
      !$omp single
      call SwanConvAccur ( accur, hscurr, tmcurr, delhs, deltm, xytst, spcsig, ac2 )
      !$omp end single
      return
   endif

   !$omp single
   if (ltrace) call strace (ient,'SwanConvAccurPar')
   !$omp end single nowait

   vert => gridobject%vert_grid
   do is = 1, MSC
      sig2(is) = spcsig(is)**2
   enddo
   ddir_fr = FRINTF * DDIR

   !$omp single
   nwetp  = 0.
   hsmean = 0.
   tmmean = 0.
   do ivert = 1, nverts
      if ( vert(ivert)%active ) then
         nwetp  = nwetp  + 1.
         hsmean = hsmean + hscurr(ivert)
         tmmean = tmmean + tmcurr(ivert)
      endif
   enddo
   call SWREDUCE(  nwetp, 1, SWSUM )
   call SWREDUCE( hsmean, 1, SWSUM )
   call SWREDUCE( tmmean, 1, SWSUM )
   conv_sums(1) = real(nwetp, real64)
   conv_sums(2) = real(hsmean/nwetp, real64)
   conv_sums(3) = real(tmmean/nwetp, real64)
   conv_sums(4) = 0.0_real64
   !$omp end single

   hsmean = real(conv_sums(2))
   tmmean = real(conv_sums(3))
   hsoval = PNUMS(PNUMS_TOLHS) * hsmean
   tmoval = PNUMS(PNUMS_TOLTM) * tmmean
   npacc_loc = 0

   !$omp do schedule(static)
   do ivert = 1, nverts
      if ( vert(ivert)%active ) then
         hsprev = max( 1.e-20, hscurr(ivert) )
         tmprev = max( 1.e-20, tmcurr(ivert) )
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
         else
            hscurr(ivert) = 1.e-20
         endif
         if ( m1 > 0. ) then
            tmcurr(ivert) = max ( 1.e-20, PI2*(m0/m1) )
         else
            tmcurr(ivert) = 1.e-20
         endif

         hsabs = abs ( hscurr(ivert) - hsprev )
         tmabs = abs ( tmcurr(ivert) - tmprev )
         delhs(ivert) = hsabs
         deltm(ivert) = tmabs

         hsrel = PNUMS(PNUMS_DREL) * hsprev
         tmrel = PNUMS(PNUMS_DREL) * tmprev
         if ( hsabs <= max(hsrel,hsoval) .and. tmabs <= max(tmrel,tmoval) ) npacc_loc = npacc_loc + 1
      else
         delhs(ivert)  = 0.
         deltm(ivert)  = 0.
         hscurr(ivert) = 1.e-20
         tmcurr(ivert) = 1.e-20
      endif
   enddo
   !$omp end do nowait

   !$omp atomic
   conv_sums(4) = conv_sums(4) + real(npacc_loc, real64)
   !$omp barrier

   !$omp single
   nwetp = real(conv_sums(1))
   npacc = real(conv_sums(4))
   call SWREDUCE( npacc, 1, SWSUM )
   if ( nwetp > 0. ) accur = ceiling(npacc*10000./nwetp)/100.
   !$omp end single

end subroutine SwanConvAccurPar

end module swan_comp_unstruc
