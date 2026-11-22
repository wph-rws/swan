program test_anderson
   use swan_parallel, only: SWINITMPI, SWEXITMPI
   use swan_anderson, only: anderson_t
   use swan_computational_grid, only: MXC, MYC
   use swan_spectral_grid, only: MSC, MDC
   use swan_physical_settings, only: DEPMIN
   use M_PARALL, only: LMXF, LMXL, LMYF, LMYL
   implicit none(type, external)

   type(anderson_t) :: aa
   integer, allocatable :: kgrpnt(:,:)
   real, allocatable :: depth(:), ac(:,:,:), ac_picard(:,:,:), target_ac(:,:,:)
   integer :: ix, iy, ip, iter, picard_iters, aa_iters
   real :: err_aa, err_pic, r_spike

   call SWINITMPI()

   MXC = 5
   MYC = 4
   MDC = 4
   MSC = 3
   DEPMIN = 0.05
   LMXF = .true.
   LMXL = .true.
   LMYF = .true.
   LMYL = .true.

   allocate(kgrpnt(MXC, MYC), depth(MXC*MYC + 1))
   allocate(ac(MDC, MSC, MXC*MYC + 1), ac_picard(MDC, MSC, MXC*MYC + 1))
   allocate(target_ac(MDC, MSC, MXC*MYC + 1))

   depth = 0.0
   kgrpnt = 1
   ip = 1
   do iy = 1, MYC
      do ix = 1, MXC
         ip = ip + 1
         kgrpnt(ix, iy) = ip
         ! Leave one dry point (ix=1, iy=1) to verify dry points stay untouched.
         if (ix == 1 .and. iy == 1) then
            depth(ip) = 0.0
         else
            depth(ip) = 5.0
         end if
      end do
   end do

   ! Target fixed point with boundary point ip=3 held fixed at 2.5 and dry point at -1.0.
   target_ac = 0.0
   do ip = 2, MXC*MYC + 1
      if (depth(ip) > DEPMIN) then
         target_ac(:,:,ip) = 0.5 + 0.05 * real(ip)
      end if
   end do
   target_ac(:,:,3) = 2.5

   ! 1. Plain slow Picard contraction G(x) = 0.85*x + 0.15*target (except boundary ip=3).
   ac_picard = 0.0
   ac_picard(:,:,2) = 0.0
   ac_picard(:,:,3) = 2.5
   picard_iters = 0
   do iter = 1, 100
      call fixed_point_sweep(ac_picard, target_ac, depth)
      err_pic = maxval(abs(ac_picard(:,:,4:) - target_ac(:,:,4:)))
      if (err_pic < 1.0e-5) then
         picard_iters = iter
         exit
      end if
   end do
   if (picard_iters == 0) picard_iters = 100

   ! 2. Anderson acceleration (m=3, beta=1.0) on the exact same contraction.
   call aa%start(3, 1.0, depth, kgrpnt)
   if (.not. aa%enabled) error stop 'anderson did not enable'
   if (aa%nwet /= MXC*MYC - 1) error stop 'unexpected wet point count'

   ac = 0.0
   ac(:,:,2) = -1.0 ! sentinel on dry point, must never change
   ac(:,:,3) = 2.5 ! fixed boundary point, must never change
   aa_iters = 0
   do iter = 1, 50
      call fixed_point_sweep(ac, target_ac, depth)
      err_aa = maxval(abs(ac(:,:,4:) - target_ac(:,:,4:)))
      if (err_aa < 1.0e-5) then
         aa_iters = iter
         exit
      end if
      call aa%step(ac)
      if (any(ac(:,:,3:) < 0.0)) error stop 'negative action density after Anderson step'
      if (any(abs(ac(:,:,2) - (-1.0)) > 0.0)) error stop 'dry point was modified'
      if (any(abs(ac(:,:,3) - 2.5) > 1.0e-6)) error stop 'boundary point drifted'
   end do

   if (aa_iters == 0 .or. aa_iters >= picard_iters / 3) then
      error stop 'Anderson did not substantially accelerate linear contraction'
   end if
   if (aa%steps < 1) error stop 'Anderson did not apply any steps'

   ! 3. Safeguard restart check: inject a large residual spike after an AA step.
   call aa%start(3, 1.0, depth, kgrpnt)
   ac = 0.1
   ac(:,:,2) = 0.0
   ac(:,:,3) = 2.5
   do iter = 1, 4
      call fixed_point_sweep(ac, target_ac, depth)
      call aa%step(ac)
   end do
   if (.not. aa%applied) error stop 'expected an AA step before spike test'
   ! Artificially spike AC2 as if the sweep blew up.
   r_spike = 100.0
   ac(:,:,4:) = ac(:,:,4:) + r_spike
   call aa%step(ac)
   if (aa%restarts < 1) error stop 'safeguard did not trigger restart on residual spike'
   if (aa%applied) error stop 'safeguard should fall back to plain sweep on spike'

   call aa%release()
   call SWEXITMPI()

contains

subroutine fixed_point_sweep(x, target_x, dep)
   real, intent(inout) :: x(:,:,:)
   real, intent(in) :: target_x(:,:,:), dep(:)
   integer :: p, is_i, id_i
   real :: omega

   do p = 4, size(dep)
      if (dep(p) > DEPMIN) then
         ! Slightly distinct contraction rates per frequency so multiple modes exist.
         do is_i = 1, MSC
            omega = 0.80 + 0.04 * real(is_i)
            do id_i = 1, MDC
               x(id_i, is_i, p) = omega * x(id_i, is_i, p) + (1.0 - omega) * target_x(id_i, is_i, p)
            end do
         end do
      end if
   end do
end subroutine fixed_point_sweep

end program test_anderson
