module swan_source_workspaces
!
!     Per-thread source-term state.  The two solver workspaces stay distinct
!     because their remaining scratch and seed state have different lifetimes;
!     only the source workspace is shared structurally.
!
   use swan_kinds, only: swan_real
   implicit none(type, external)
   private

   public :: wcap_workspace_t, dia_workspace_t, fft_workspace_t
   public :: point_integrals_t, test_output_t, source_budget_t
   public :: iteration_cache_t, system_matrix_t
   public :: source_workspace_t
   public :: structured_thread_workspace_t, unstructured_thread_workspace_t
   public :: thread_workspaces_t

   type :: wcap_workspace_t
      real(swan_real) :: total_action
      real(swan_real) :: energy_over_root_wavenumber
      real(swan_real) :: energy_times_wavenumber
      real(swan_real) :: first_energy_moment
      real(swan_real) :: second_energy_moment
      real(swan_real) :: fourth_energy_moment
      real(swan_real) :: mean_wavenumber_wam
      real(swan_real) :: mean_wavenumber_01
      real(swan_real) :: mean_frequency_wam
      real(swan_real) :: mean_frequency_10
      real(swan_real) :: mean_frequency_01
!     SINTGRL fills these temporary frequency integrands at each point.
      real(swan_real), allocatable :: integral_terms(:,:)
!     ST6/Babanin per-thread scratch (allocated lazily once per thread when
!     ST6 wind input is active, avoiding both per-point heap allocations and
!     large >4 KB stack frames on Windows).
      real, allocatable :: st6_sina(:,:), st6_sin(:,:), st6_lfac(:,:)
      real, allocatable :: st6_fbuf(:,:), st6_dbuf(:)
   contains
   procedure :: begin_point => begin_wcap_point
   procedure :: ensure_st6 => ensure_wcap_st6
   end type wcap_workspace_t

   type :: dia_workspace_t
!     Scratch of the DIA quadruplet calculation plus the coefficient tables
!     it shares with the explicit quadruplet routines.  The allocatable
!     members keep the caller-chosen bounds (MSC4MI:MSC4MA, MDC4MI:MDC4MA);
!     the fixed-size members carry the FAC4WW/SWPRE4W output.  Deliberately
!     without default initialization: FAC4WW/SWPRE4W define every member
!     that is ever read (they are unused when IQUAD < 1, exactly as the
!     stack locals they replace were).
      real, dimension(:,:), allocatable :: ue, sa1, sa2, sfnl, dsnl
      real, dimension(:,:), allocatable :: da1c, da1p, da1m, da2c, da2p, da2m
      real :: up(64, 64), um(64, 64)
!     Lazy per-thread scratch for triads (SWLTA/SWDCTA/SWFTIM) and full-circle
!     quadruplets (SWSNL3/SWSNL4), avoiding 18..114 KB stack probing on Windows.
      real, dimension(:,:), allocatable :: tri_b1, tri_b2, tri_b3
      real, dimension(:,:), allocatable :: snl3_up, snl3_um
      real, dimension(:,:), allocatable :: snl3_sp1, snl3_sp2, snl3_sm1, snl3_sm2
      integer :: wwint(24)
      real :: wwawg(8), wwswg(8)
      real :: snlc1, dal1, dal2, dal3
   contains
   procedure :: ensure_triad => ensure_dia_triad
   procedure :: ensure_snl3 => ensure_dia_snl3
   procedure :: release => release_dia_workspace
   end type dia_workspace_t

   type :: fft_workspace_t
!     Fourier workspace of the quasi-coherent framework: transformed
!     modulations, coefficients and the FFTPACK work arrays.  Kinds mirror
!     the previous explicit declarations of the per-thread allocatables.
      real, dimension(:,:,:), allocatable :: cgft, sigft
      complex, dimension(:,:), allocatable :: uxft, uyft
      complex(kind=8), dimension(:,:), allocatable :: cft
      real(kind=8), dimension(:,:), allocatable :: rft, sft
      real(kind=8), dimension(:), allocatable :: wft, wsave
      complex(kind=8), dimension(:,:), allocatable :: cfd
      real(kind=8), dimension(:), allocatable :: wfd, wsavd
   contains
   procedure :: release => release_fft_workspace
   end type fft_workspace_t

!  Values produced once per geographical point and consumed together by the
!  source-term dispatcher.  Scalar members intentionally have no default
!  initialization: several legacy paths preserve the preceding thread-local
!  value, and bundling must not change that numerical contract.
   type :: point_integrals_t
      real, pointer :: abrbot => null(), kmespc => null(), smespc => null()
      real, pointer :: hs => null(), etot => null(), qbloc => null(), hm => null()
      real, pointer :: fpm => null(), wind10 => null(), etotw => null()
      real, pointer :: smebrk => null(), kteta => null()
      real, pointer, contiguous :: ubot(:) => null()
      real, pointer, contiguous :: ustar(:) => null()
      real, pointer, contiguous :: zelen(:) => null()
      real, pointer, contiguous :: ursell(:) => null()
      real, pointer, contiguous :: tauwv(:) => null()
      real, pointer, contiguous :: biphas(:) => null()
   end type point_integrals_t

!  Non-owning views on the source-term test arrays.  They only travel across
!  the solver-to-SOURCE hop; individual kernels continue to receive exactly
!  the one output array they used before.
!
!  TESTFL and IPTST (whether the grid point is a test point, and which one)
!  are deliberately not members.  This view is bound once per loop, while
!  the two change with every grid point.  The solver works them out per
!  point and passes them as arguments of their own to every routine that
!  writes test output.
   type :: test_output_t
      real, pointer, contiguous :: plwnds(:,:,:) => null()
      real, pointer, contiguous :: plwndd(:,:,:) => null()
      real, pointer, contiguous :: plwcap(:,:,:) => null()
      real, pointer, contiguous :: plbtfr(:,:,:) => null()
      real, pointer, contiguous :: plswel(:,:,:) => null()
      real, pointer, contiguous :: plwbrk(:,:,:) => null()
      real, pointer, contiguous :: plnl4s(:,:,:) => null()
      real, pointer, contiguous :: plnl4d(:,:,:) => null()
      real, pointer, contiguous :: plvegt(:,:,:) => null()
      real, pointer, contiguous :: plturb(:,:,:) => null()
      real, pointer, contiguous :: plmud(:,:,:) => null()
      real, pointer, contiguous :: plice(:,:,:) => null()
      real, pointer, contiguous :: plbrag(:,:,:) => null()
      real, pointer, contiguous :: pltri(:,:,:) => null()
   end type test_output_t

!  Explicit/implicit source accounting.  SOURCE and QCSOURCE receive the
!  complete set, then unpack only the member required by each leaf kernel.
   type :: source_budget_t
      real, pointer, contiguous :: dissc0(:,:,:) => null()
      real, pointer, contiguous :: dissc1(:,:,:) => null()
      real, pointer, contiguous :: genc0(:,:,:) => null()
      real, pointer, contiguous :: genc1(:,:,:) => null()
      real, pointer, contiguous :: redc0(:,:,:) => null()
      real, pointer, contiguous :: redc1(:,:,:) => null()
   end type source_budget_t

!  Full-spectrum iteration caches owned by the solvers.  Only SWOMPU receives
!  the complete view; SOURCE/QCSOURCE and leaf routines get their former
!  subsets unpacked at the call site (the no-broadening rule).
   type :: iteration_cache_t
      real, pointer, contiguous :: memnl4(:,:,:) => null()
      real, pointer, contiguous :: membrg(:,:,:) => null()
      real, pointer, contiguous :: memqcm(:,:,:) => null()
      real, pointer, contiguous :: memqcb(:,:,:) => null()
      real, pointer, contiguous :: memsina(:,:,:) => null()
      real, pointer, contiguous :: memsinb(:,:,:) => null()
      logical, pointer, contiguous :: st6_done(:) => null()
!     The wind of WINDP1 where it is the same at every grid point (see
!     SWOMPU): speed, direction, PM frequency, friction velocity and the
!     first and last direction with wind input, and the wind physics
!     (IWIND, IDRAG) it was worked out with: the first iteration of a
!     stationary run uses second-generation wind (see SWCOMP).
      logical :: wind_valid = .false., wind_vec_valid = .false., sw_ns_valid = .false.
      logical :: xnl_s1_done = .false.
      real :: wind10 = 0., thetaw = 0., fpm = 0., ufric = 0.
      real :: sw_ufric_ns = 0., sw_log_utl1 = 0., sw_log_utl2 = 0.
      real :: wx = 0., wy = 0., ux = 0., uy = 0.
      integer :: idwmin = 0, idwmax = 0, iwind = -1, idrag = -1
   end type iteration_cache_t

!  The directional/frequency system assembled for one point.  SOURCE keeps
!  its diagonal and right-hand-side outputs separate; this complete view is
!  restricted to ACTION and the solver family.
   type :: system_matrix_t
      real, pointer, contiguous :: imatla(:,:) => null()
      real, pointer, contiguous :: imatda(:,:) => null()
      real, pointer, contiguous :: imatua(:,:) => null()
      real, pointer, contiguous :: imatra(:,:) => null()
      real, pointer, contiguous :: imat5l(:,:) => null()
      real, pointer, contiguous :: imat6u(:,:) => null()
   end type system_matrix_t

   type :: source_workspace_t
      type(wcap_workspace_t) :: wcap
      type(dia_workspace_t) :: dia
      type(fft_workspace_t) :: fft
   end type source_workspace_t

   type :: structured_thread_workspace_t
      type(source_workspace_t) :: source
!     Persistent per-thread sweep scratch reused across nonstationary time
!     steps so SWCOMP avoids repeated allocation and page faults per step.
      real, allocatable :: cax(:,:,:), cay(:,:,:), cax1(:,:,:), cay1(:,:,:)
      real, allocatable :: cas(:,:,:), cad(:,:,:)
      real, allocatable :: cgo(:,:), cgo1(:,:), kwave(:,:), dmw(:,:)
      real, allocatable :: urmstop(:)
      real, allocatable :: swmatr(:,:,:), alimw(:,:), obredf(:,:,:), reflso(:,:)
      logical, allocatable :: lswmat(:,:,:), groww(:), anywnd(:)
   contains
   procedure :: ensure_sweep => ensure_structured_sweep
   end type structured_thread_workspace_t

   type :: unstructured_thread_workspace_t
      type(source_workspace_t) :: source
   end type unstructured_thread_workspace_t

   type :: thread_workspaces_t
      type(structured_thread_workspace_t), allocatable :: structured(:)
      type(unstructured_thread_workspace_t), allocatable :: unstructured(:)
   contains
   procedure :: ensure_structured
   procedure :: ensure_unstructured
   procedure :: clear => clear_thread_workspaces
   end type thread_workspaces_t

contains

subroutine begin_wcap_point(self)
!
!     Preserve the legacy zero-energy contract exactly.  Four quantities had
!     an unconditional entry value; the other seven carried their thread's
!     prior value when ETOT <= 0 and therefore must not be initialized here.
!
   class(wcap_workspace_t), intent(inout) :: self

   self%mean_wavenumber_wam = 10.0_swan_real
   self%mean_wavenumber_01 = 10.0_swan_real
   self%mean_frequency_01 = 10.0_swan_real
   self%mean_frequency_10 = 10.0_swan_real
end subroutine begin_wcap_point

subroutine ensure_wcap_st6(self, mdc, msc)
   class(wcap_workspace_t), intent(inout) :: self
   integer, intent(in) :: mdc, msc
   integer :: nf_max

   nf_max = msc + 100
   if (allocated(self%st6_sina)) then
      if (size(self%st6_sina, 1) == mdc .and. size(self%st6_sina, 2) == msc .and. &
         size(self%st6_lfac, 1) >= nf_max) return
      deallocate(self%st6_sina, self%st6_sin, self%st6_lfac, self%st6_fbuf, self%st6_dbuf)
   end if
   allocate(self%st6_sina(mdc, msc), self%st6_sin(mdc, msc), self%st6_lfac(nf_max, 8), &
      self%st6_fbuf(msc, 2), self%st6_dbuf(mdc))
end subroutine ensure_wcap_st6

subroutine ensure_structured(self, count)
   class(thread_workspaces_t), intent(inout) :: self
   integer, intent(in) :: count

   if (allocated(self%structured)) then
      if (size(self%structured) == count) return
      deallocate(self%structured)
   end if
   allocate(self%structured(count))
end subroutine ensure_structured

subroutine ensure_structured_sweep(self, mdc, msc, mcgrd, micmax, mswmatr, mlswmat)
   class(structured_thread_workspace_t), intent(inout) :: self
   integer, intent(in) :: mdc, msc, mcgrd, micmax, mswmatr, mlswmat
   logical :: same

   same = allocated(self%cax) .and. allocated(self%urmstop) .and. allocated(self%swmatr)
   if (same) then
      same = size(self%cax,1) == mdc .and. size(self%cax,2) == msc .and. &
         size(self%cax,3) == micmax .and. size(self%urmstop) == mcgrd .and. &
         size(self%swmatr,3) == mswmatr .and. size(self%lswmat,3) == mlswmat
   end if
   if (same) return

   if (allocated(self%cax))     deallocate(self%cax)
   if (allocated(self%cay))     deallocate(self%cay)
   if (allocated(self%cax1))    deallocate(self%cax1)
   if (allocated(self%cay1))    deallocate(self%cay1)
   if (allocated(self%cas))     deallocate(self%cas)
   if (allocated(self%cad))     deallocate(self%cad)
   if (allocated(self%cgo))     deallocate(self%cgo)
   if (allocated(self%cgo1))    deallocate(self%cgo1)
   if (allocated(self%kwave))   deallocate(self%kwave)
   if (allocated(self%dmw))     deallocate(self%dmw)
   if (allocated(self%urmstop)) deallocate(self%urmstop)
   if (allocated(self%swmatr))  deallocate(self%swmatr)
   if (allocated(self%lswmat))  deallocate(self%lswmat)
   if (allocated(self%alimw))   deallocate(self%alimw)
   if (allocated(self%groww))   deallocate(self%groww)
   if (allocated(self%anywnd))  deallocate(self%anywnd)
   if (allocated(self%obredf))  deallocate(self%obredf)
   if (allocated(self%reflso))  deallocate(self%reflso)

   allocate(self%cax(mdc,msc,micmax), self%cay(mdc,msc,micmax))
   allocate(self%cax1(mdc,msc,micmax), self%cay1(mdc,msc,micmax))
   allocate(self%cas(mdc,msc,micmax), self%cad(mdc,msc,micmax))
   allocate(self%cgo(msc,micmax), self%cgo1(msc,micmax))
   allocate(self%kwave(msc,micmax), self%dmw(msc,micmax))
   allocate(self%urmstop(mcgrd))
   allocate(self%swmatr(mdc,msc,mswmatr), self%lswmat(mdc,msc,mlswmat))
   allocate(self%alimw(mdc,msc), self%groww(mdc*msc), self%anywnd(mdc))
   allocate(self%obredf(mdc,msc,2), self%reflso(mdc,msc))
end subroutine ensure_structured_sweep

subroutine ensure_dia_triad(self, n1, n2)
   class(dia_workspace_t), intent(inout) :: self
   integer, intent(in) :: n1, n2

   if (allocated(self%tri_b1)) then
      if (size(self%tri_b1, 1) >= n1 .and. size(self%tri_b1, 2) >= n2) return
      deallocate(self%tri_b1, self%tri_b2, self%tri_b3)
   end if
   allocate(self%tri_b1(n1, n2), self%tri_b2(n1, n2), self%tri_b3(n1, n2))
end subroutine ensure_dia_triad

subroutine ensure_dia_snl3(self)
   class(dia_workspace_t), intent(inout) :: self

   if (allocated(self%snl3_up)) return
   allocate(self%snl3_up(64, 96), self%snl3_um(64, 96), &
      self%snl3_sp1(64, 64), self%snl3_sp2(64, 64), &
      self%snl3_sm1(64, 64), self%snl3_sm2(64, 64))
end subroutine ensure_dia_snl3

subroutine release_dia_workspace(self)
!     Mirror of the per-thread DEALLOCATE block that SWCOMP and
!     SwanCompUnstruc used to spell out member by member.
   class(dia_workspace_t), intent(inout) :: self

   if (allocated(self%ue)) deallocate(self%ue)
   if (allocated(self%sa1)) deallocate(self%sa1)
   if (allocated(self%sa2)) deallocate(self%sa2)
   if (allocated(self%sfnl)) deallocate(self%sfnl)
   if (allocated(self%dsnl)) deallocate(self%dsnl)
   if (allocated(self%da1c)) deallocate(self%da1c)
   if (allocated(self%da1p)) deallocate(self%da1p)
   if (allocated(self%da1m)) deallocate(self%da1m)
   if (allocated(self%da2c)) deallocate(self%da2c)
   if (allocated(self%da2p)) deallocate(self%da2p)
   if (allocated(self%da2m)) deallocate(self%da2m)
   if (allocated(self%tri_b1)) deallocate(self%tri_b1, self%tri_b2, self%tri_b3)
   if (allocated(self%snl3_up)) deallocate(self%snl3_up, self%snl3_um, &
      self%snl3_sp1, self%snl3_sp2, self%snl3_sm1, self%snl3_sm2)
end subroutine release_dia_workspace

subroutine release_fft_workspace(self)
   class(fft_workspace_t), intent(inout) :: self

   if (allocated(self%sigft)) deallocate(self%sigft)
   if (allocated(self%cgft)) deallocate(self%cgft)
   if (allocated(self%uxft)) deallocate(self%uxft)
   if (allocated(self%uyft)) deallocate(self%uyft)
   if (allocated(self%cft)) deallocate(self%cft)
   if (allocated(self%rft)) deallocate(self%rft)
   if (allocated(self%sft)) deallocate(self%sft)
   if (allocated(self%wft)) deallocate(self%wft)
   if (allocated(self%wsave)) deallocate(self%wsave)
   if (allocated(self%cfd)) deallocate(self%cfd)
   if (allocated(self%wfd)) deallocate(self%wfd)
   if (allocated(self%wsavd)) deallocate(self%wsavd)
end subroutine release_fft_workspace

subroutine ensure_unstructured(self, count)
   class(thread_workspaces_t), intent(inout) :: self
   integer, intent(in) :: count

   if (allocated(self%unstructured)) then
      if (size(self%unstructured) == count) return
      deallocate(self%unstructured)
   end if
   allocate(self%unstructured(count))
end subroutine ensure_unstructured

subroutine clear_thread_workspaces(self)
   class(thread_workspaces_t), intent(inout) :: self

   if (allocated(self%structured)) deallocate(self%structured)
   if (allocated(self%unstructured)) deallocate(self%unstructured)
end subroutine clear_thread_workspaces

end module swan_source_workspaces
