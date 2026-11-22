module swan_anderson
!
!     Anderson acceleration (Walker & Ni, 2011, Type-II difference form) for
!     SWAN's stationary fixed-point sweeps (NUMERIC ANDERSON [m] [beta]).
!
!     One stationary iteration of SWAN applies four directional sweeps to
!     produce g_k = G(x_k) from x_k = AC2, with fixed-point residual
!     f_k = g_k - x_k. When enabled, this module stores the m most recent
!     secant pairs (dx_j, df_j) over the wet grid points owned by this
!     process, solves the small m-by-m least-squares problem in double
!     precision to minimise ||W^{1/2} (f_k - sum_j gamma_j df_j)||_2, and forms
!
!        x_{k+1} = max(0, x_k + beta * f_k - sum_j gamma_j * (dx_j + beta * df_j)).
!
!     The inner product weights each spectral bin by SPCSIG(IS) and scales
!     each grid point by the inverse of its local spectrum scale so that
!     shallow sheltered areas contribute alongside energetic offshore points.
!
!     The stopping criteria (SACCUR, SWSTPC, BALANCE_RESIDUAL, EXTRAP) always
!     evaluate the true sweep output g_k before Anderson overwrites AC2 with
!     x_{k+1}. Dry points and MPI halo points are excluded from the inner
!     products so serial, OpenMP and MPI runs compute the same weights.
!     Boundary points keep f_k = 0 on every sweep and are therefore preserved.
!     If the residual norm spikes after an extrapolated step, or if the
!     extrapolation weights grow beyond a safe bound, the history is cleared
!     and the iteration falls back to the plain sweep g_k.

   use swan_computational_grid, only: MXC, MYC
   use swan_spectral_grid, only: MDC, MSC
   use swan_physical_settings, only: DEPMIN
   use swan_mpi_backend, only: mpi_backend_enabled
   use M_PARALL, only: PARLL, SWREDUCE, SWSUM, IHALOX, IHALOY, LMXF, LMXL, LMYF, LMYL
   !$ use omp_lib, only: omp_get_thread_num, omp_get_num_threads
   implicit none(type, external)
   private

   public :: anderson_t

   integer, parameter :: MAX_DEPTH = 10
   real(kind=8), parameter :: TIKHONOV_REG = 1.0d-10
   real(kind=8), parameter :: SAFEGUARD_RATIO = 3.0d0
   real(kind=8), parameter :: MAX_GAMMA = 1.0d3

   type :: anderson_t
      logical :: enabled = .false.
      integer :: m = 0 ! history depth (1..MAX_DEPTH)
      real :: beta = 1.0 ! mixing/damping factor (0 < beta <= 1)
      integer :: nwet = 0 ! owned wet points on this process
      integer, allocatable :: wet_ip(:) ! grid-point indices into AC2(:,:,ip)

      real, allocatable :: x_in(:,:,:) ! input spectrum of the current sweep
      real, allocatable :: f_prev(:,:,:) ! fixed-point residual of previous sweep
      real, allocatable :: dx(:,:,:,:) ! secant input differences x_j - x_{j-1}
      real, allocatable :: df(:,:,:,:) ! secant residual differences f_j - f_{j-1}

      logical :: have_x = .false.
      logical :: have_f = .false.
      logical :: did_aa_prev = .false.
      logical :: applied = .false. ! whether the last step modified AC2
      integer :: m_cur = 0 ! active secant columns (0..m)
      integer :: head = 1 ! ring slot for the incoming secant pair
      integer :: next_head = 1
      integer :: steps = 0 ! number of Anderson updates applied
      integer :: restarts = 0 ! number of safeguard resets

      real(kind=8) :: fnorm_prev = 0.0d0
      ! Shared scratch updated inside SINGLE / CRITICAL during an OpenMP step.
      real(kind=8) :: fnorm_acc = 0.0d0
      real(kind=8) :: fnorm_cur = 0.0d0
      real(kind=8) :: gram_acc(MAX_DEPTH, MAX_DEPTH) = 0.0d0
      real(kind=8) :: rhs_acc(MAX_DEPTH) = 0.0d0
      real(kind=8) :: gamma(MAX_DEPTH) = 0.0d0
      logical :: do_restart = .false.
      logical :: apply_aa = .false.
      integer :: new_m_cur = 0
   contains
   procedure :: start => anderson_start
   procedure :: step => anderson_step
   procedure :: write_summary => anderson_write_summary
   procedure :: release => anderson_release
   end type anderson_t

contains

subroutine anderson_start(self, m, beta, depth, kgrpnt)
   class(anderson_t), intent(inout) :: self
   integer, intent(in) :: m
   real, intent(in) :: beta
   real, intent(in) :: depth(:)
   integer, intent(in) :: kgrpnt(:,:)

   integer :: ix, iy, ip, ix1, ix2, iy1, iy2, count_wet, k

   call self%release()
   if (m < 1) return

   self%m = min(max(m, 1), MAX_DEPTH)
   self%beta = min(max(beta, 1.0e-3), 1.0)

   ix1 = 1
   if (.not. LMXF) ix1 = 1 + IHALOX
   ix2 = MXC
   if (.not. LMXL) ix2 = MXC - IHALOX
   iy1 = 1
   if (.not. LMYF) iy1 = 1 + IHALOY
   iy2 = MYC
   if (.not. LMYL) iy2 = MYC - IHALOY

   count_wet = 0
   do iy = iy1, iy2
      do ix = ix1, ix2
         ip = kgrpnt(ix, iy)
         if (ip > 1) then
            if (depth(ip) > DEPMIN) count_wet = count_wet + 1
         end if
      end do
   end do

   self%nwet = count_wet
   allocate(self%wet_ip(max(1, count_wet)))
   k = 0
   do iy = iy1, iy2
      do ix = ix1, ix2
         ip = kgrpnt(ix, iy)
         if (ip > 1) then
            if (depth(ip) > DEPMIN) then
               k = k + 1
               self%wet_ip(k) = ip
            end if
         end if
      end do
   end do

   allocate(self%x_in(MDC, MSC, max(1, count_wet)))
   allocate(self%f_prev(MDC, MSC, max(1, count_wet)))
   allocate(self%dx(MDC, MSC, max(1, count_wet), self%m))
   allocate(self%df(MDC, MSC, max(1, count_wet), self%m))

   self%enabled = .true.
   self%have_x = .false.
   self%have_f = .false.
   self%did_aa_prev = .false.
   self%applied = .false.
   self%m_cur = 0
   self%head = 1
   self%next_head = 1
   self%steps = 0
   self%restarts = 0
   self%fnorm_prev = 0.0d0
end subroutine anderson_start

subroutine anderson_release(self)
   class(anderson_t), intent(inout) :: self

   self%enabled = .false.
   self%m = 0
   self%nwet = 0
   self%have_x = .false.
   self%have_f = .false.
   self%did_aa_prev = .false.
   self%applied = .false.
   self%m_cur = 0
   if (allocated(self%wet_ip)) deallocate(self%wet_ip)
   if (allocated(self%x_in)) deallocate(self%x_in)
   if (allocated(self%f_prev)) deallocate(self%f_prev)
   if (allocated(self%dx)) deallocate(self%dx)
   if (allocated(self%df)) deallocate(self%df)
end subroutine anderson_release

!  Called once per stationary iteration from inside the OpenMP parallel region
!  of SWCOMP (or from a single thread in unit tests), after the stopping
!  criteria have evaluated the true sweep output in AC2.
subroutine anderson_step(self, ac2)
   class(anderson_t), intent(inout) :: self
   real, intent(inout) :: ac2(:,:,:)

   integer :: tid, nthr, ip_lo, ip_hi, chunk, rem
   integer :: i, ip, is, id, j, col, slot, nm, nbuf, k
   real :: f_val, x_new, beta_r
   real :: gamma_r(MAX_DEPTH), gamma_b(MAX_DEPTH)
   real(kind=8) :: fnorm2_loc, f_d, w_d
   real(kind=8) :: gram_loc(MAX_DEPTH, MAX_DEPTH), rhs_loc(MAX_DEPTH)
   real(kind=8) :: buf(MAX_DEPTH*(MAX_DEPTH + 1)/2 + MAX_DEPTH + 1)
   real(kind=8) :: fbuf(1)
   logical :: ok

   if (.not. self%enabled) return

   tid = 0
   nthr = 1
   !$ tid = omp_get_thread_num()
   !$ nthr = omp_get_num_threads()

   chunk = self%nwet / nthr
   rem = mod(self%nwet, nthr)
   if (tid < rem) then
      ip_lo = tid * (chunk + 1) + 1
      ip_hi = ip_lo + chunk
   else
      ip_lo = rem * (chunk + 1) + (tid - rem) * chunk + 1
      ip_hi = ip_lo + chunk - 1
   end if

   !  Phase 0: seed x_0 from the output of the first iteration (after PRECOR).
   if (.not. self%have_x) then
      do i = ip_lo, ip_hi
         ip = self%wet_ip(i)
         self%x_in(:,:,i) = ac2(:,:,ip)
      end do
      !$OMP BARRIER
      !$OMP SINGLE
      self%have_x = .true.
      self%have_f = .false.
      self%did_aa_prev = .false.
      self%applied = .false.
      self%m_cur = 0
      self%head = 1
      !$OMP END SINGLE
      return
   end if

   !  Phase 1: first real fixed-point evaluation g_0 = G(x_0); keep x_1 = g_0.
   if (.not. self%have_f) then
      !$OMP SINGLE
      self%fnorm_acc = 0.0d0
      !$OMP END SINGLE
      fnorm2_loc = 0.0d0
      do i = ip_lo, ip_hi
         ip = self%wet_ip(i)
         do is = 1, MSC
            !$OMP SIMD PRIVATE(f_val) REDUCTION(+:fnorm2_loc)
            do id = 1, MDC
               f_val = ac2(id, is, ip) - self%x_in(id, is, i)
               self%f_prev(id, is, i) = f_val
               self%dx(id, is, i, 1) = f_val
               self%x_in(id, is, i) = ac2(id, is, ip)
               fnorm2_loc = fnorm2_loc + dble(f_val) * dble(f_val)
            end do
         end do
      end do
      !$OMP CRITICAL(ANDERSON_RED)
      self%fnorm_acc = self%fnorm_acc + fnorm2_loc
      !$OMP END CRITICAL(ANDERSON_RED)
      !$OMP BARRIER
      !$OMP SINGLE
      if (mpi_backend_enabled .and. PARLL) then
         fbuf(1) = self%fnorm_acc
         call SWREDUCE(fbuf, 1, SWSUM)
         self%fnorm_acc = fbuf(1)
      end if
      self%fnorm_prev = sqrt(self%fnorm_acc)
      self%have_f = .true.
      self%head = 1
      self%did_aa_prev = .false.
      self%applied = .false.
      !$OMP END SINGLE
      return
   end if

   !  Phase 2a (fused): compute df_k, ||f_k||_2, Gram matrix and RHS in one
   !  memory pass, with per-point normalisation so shallow sheltered points
   !  contribute alongside deep energetic points.
   !$OMP SINGLE
   self%new_m_cur = min(self%m_cur + 1, self%m)
   self%fnorm_acc = 0.0d0
   self%gram_acc(1:self%new_m_cur, 1:self%new_m_cur) = 0.0d0
   self%rhs_acc(1:self%new_m_cur) = 0.0d0
   !$OMP END SINGLE

   slot = self%head
   nm = self%new_m_cur
   fnorm2_loc = 0.0d0
   gram_loc(1:nm, 1:nm) = 0.0d0
   rhs_loc(1:nm) = 0.0d0

   do i = ip_lo, ip_hi
      ip = self%wet_ip(i)
      do is = 1, MSC
         !$OMP SIMD PRIVATE(f_val) REDUCTION(+:fnorm2_loc)
         do id = 1, MDC
            f_val = ac2(id, is, ip) - self%x_in(id, is, i)
            self%df(id, is, i, slot) = f_val - self%f_prev(id, is, i)
            fnorm2_loc = fnorm2_loc + dble(f_val) * dble(f_val)
         end do
         do col = 1, nm
            f_d = 0.0d0
            !$OMP SIMD REDUCTION(+:f_d)
            do id = 1, MDC
               f_d = f_d + dble(self%df(id, is, i, col)) * &
                  dble(ac2(id, is, ip) - self%x_in(id, is, i))
            end do
            rhs_loc(col) = rhs_loc(col) + f_d
            do j = col, nm
               w_d = 0.0d0
               !$OMP SIMD REDUCTION(+:w_d)
               do id = 1, MDC
                  w_d = w_d + dble(self%df(id, is, i, col)) * dble(self%df(id, is, i, j))
               end do
               gram_loc(col, j) = gram_loc(col, j) + w_d
            end do
         end do
      end do
   end do

   !$OMP CRITICAL(ANDERSON_RED)
   self%fnorm_acc = self%fnorm_acc + fnorm2_loc
   do col = 1, nm
      self%rhs_acc(col) = self%rhs_acc(col) + rhs_loc(col)
      do j = col, nm
         self%gram_acc(col, j) = self%gram_acc(col, j) + gram_loc(col, j)
      end do
   end do
   !$OMP END CRITICAL(ANDERSON_RED)
   !$OMP BARRIER

   !$OMP SINGLE
   if (mpi_backend_enabled .and. PARLL) then
      nbuf = 1
      buf(1) = self%fnorm_acc
      do col = 1, nm
         nbuf = nbuf + 1
         buf(nbuf) = self%rhs_acc(col)
         do j = col, nm
            nbuf = nbuf + 1
            buf(nbuf) = self%gram_acc(col, j)
         end do
      end do
      call SWREDUCE(buf, nbuf, SWSUM)
      self%fnorm_acc = buf(1)
      k = 1
      do col = 1, nm
         k = k + 1
         self%rhs_acc(col) = buf(k)
         do j = col, nm
            k = k + 1
            self%gram_acc(col, j) = buf(k)
         end do
      end do
   end if

   self%fnorm_cur = sqrt(self%fnorm_acc)
   self%do_restart = .false.
   if (self%fnorm_cur <= 0.0d0 .or. self%fnorm_cur /= self%fnorm_cur) then
      self%do_restart = .true.
   else if (self%did_aa_prev .and. self%fnorm_prev > 0.0d0 .and. &
      self%fnorm_cur > SAFEGUARD_RATIO * self%fnorm_prev) then
      self%do_restart = .true.
      self%restarts = self%restarts + 1
   end if

   if (self%do_restart) then
      self%apply_aa = .false.
      self%m_cur = 0
      self%head = 1
   else
      do col = 1, nm
         do j = col + 1, nm
            self%gram_acc(j, col) = self%gram_acc(col, j)
         end do
      end do

      call solve_regularised_ls(nm, self%gram_acc(1:nm, 1:nm), self%rhs_acc(1:nm), &
         self%gamma(1:nm), ok)
      if (ok) then
         if (maxval(abs(self%gamma(1:nm))) > MAX_GAMMA) ok = .false.
      end if

      if (ok) then
         self%apply_aa = .true.
         self%m_cur = nm
         self%next_head = mod(slot, self%m) + 1
         self%steps = self%steps + 1
      else
         self%apply_aa = .false.
         self%m_cur = 0
         self%head = 1
         self%restarts = self%restarts + 1
      end if
   end if
   !$OMP END SINGLE

   !  Phase 2b: form the clamped Anderson iterate x_{k+1} and record the actual
   !  clamped step dx = x_{k+1} - x_k for the next iteration.
   if (self%apply_aa) then
      beta_r = self%beta
      do col = 1, nm
         gamma_r(col) = real(self%gamma(col))
         gamma_b(col) = gamma_r(col) * beta_r
      end do
      do i = ip_lo, ip_hi
         ip = self%wet_ip(i)
         do is = 1, MSC
            !$OMP SIMD PRIVATE(f_val, x_new, col)
            do id = 1, MDC
               f_val = ac2(id, is, ip) - self%x_in(id, is, i)
               x_new = self%x_in(id, is, i) + beta_r * f_val
               do col = 1, nm
                  x_new = x_new - gamma_r(col) * self%dx(id, is, i, col) - &
                     gamma_b(col) * self%df(id, is, i, col)
               end do
               if (x_new < 0.0) x_new = 0.0
               self%dx(id, is, i, self%next_head) = x_new - self%x_in(id, is, i)
               self%f_prev(id, is, i) = f_val
               self%x_in(id, is, i) = x_new
               ac2(id, is, ip) = x_new
            end do
         end do
      end do
   else
      do i = ip_lo, ip_hi
         ip = self%wet_ip(i)
         do is = 1, MSC
            !$OMP SIMD PRIVATE(f_val)
            do id = 1, MDC
               f_val = ac2(id, is, ip) - self%x_in(id, is, i)
               self%f_prev(id, is, i) = f_val
               self%dx(id, is, i, 1) = f_val
               self%x_in(id, is, i) = ac2(id, is, ip)
            end do
         end do
      end do
   end if

   !$OMP BARRIER
   !$OMP SINGLE
   self%fnorm_prev = self%fnorm_cur
   if (self%apply_aa) then
      self%head = self%next_head
      self%did_aa_prev = .true.
      self%applied = .true.
   else
      self%did_aa_prev = .false.
      self%applied = .false.
   end if
   !$OMP END SINGLE
end subroutine anderson_step

!  Diagonally preconditioned Tikhonov-regularised normal equations solver in
!  double precision using Gaussian elimination with partial pivoting.
pure subroutine solve_regularised_ls(n, gram, rhs, sol, ok)
   integer, intent(in) :: n
   real(kind=8), intent(in) :: gram(n, n), rhs(n)
   real(kind=8), intent(out) :: sol(n)
   logical, intent(out) :: ok

   real(kind=8) :: scale(n), a(n, n), b(n), piv, factor, tmp
   integer :: i, j, k, piv_row

   sol = 0.0d0
   ok = .false.
   if (n < 1) return

   do i = 1, n
      if (gram(i, i) > 1.0d-60) then
         scale(i) = sqrt(gram(i, i))
      else
         scale(i) = 0.0d0
      end if
   end do

   a = 0.0d0
   b = 0.0d0
   do i = 1, n
      if (scale(i) > 0.0d0) then
         b(i) = rhs(i) / scale(i)
         do j = 1, n
            if (scale(j) > 0.0d0) a(i, j) = gram(i, j) / (scale(i) * scale(j))
         end do
         a(i, i) = a(i, i) + TIKHONOV_REG
      else
         a(i, i) = 1.0d0
         b(i) = 0.0d0
      end if
   end do

   do k = 1, n
      piv_row = k
      piv = abs(a(k, k))
      do i = k + 1, n
         if (abs(a(i, k)) > piv) then
            piv = abs(a(i, k))
            piv_row = i
         end if
      end do
      if (piv < 1.0d-14 .or. piv /= piv) return
      if (piv_row /= k) then
         do j = k, n
            tmp = a(k, j)
            a(k, j) = a(piv_row, j)
            a(piv_row, j) = tmp
         end do
         tmp = b(k)
         b(k) = b(piv_row)
         b(piv_row) = tmp
      end if
      do i = k + 1, n
         factor = a(i, k) / a(k, k)
         a(i, k) = 0.0d0
         do j = k + 1, n
            a(i, j) = a(i, j) - factor * a(k, j)
         end do
         b(i) = b(i) - factor * b(k)
      end do
   end do

   do i = n, 1, -1
      tmp = b(i)
      do j = i + 1, n
         tmp = tmp - a(i, j) * sol(j)
      end do
      sol(i) = tmp / a(i, i)
      if (sol(i) /= sol(i)) return
   end do

   do i = 1, n
      if (scale(i) > 0.0d0) then
         sol(i) = sol(i) / scale(i)
      else
         sol(i) = 0.0d0
      end if
   end do
   ok = .true.
end subroutine solve_regularised_ls

subroutine anderson_write_summary(self, unit)
   class(anderson_t), intent(in) :: self
   integer, intent(in) :: unit

   if (.not. self%enabled) return
   write (unit, '(a,i0,a,f4.2,a,i0,a,i0,a)') &
      ' Anderson acceleration (m=', self%m, ', beta=', self%beta, '): ', &
      self%steps, ' steps applied, ', self%restarts, ' safeguard restart(s)'
end subroutine anderson_write_summary

end module swan_anderson
