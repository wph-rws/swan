!     Shared body of swsip_same_range_avx2 and swsip_same_range_sse2.
!     Compiled twice from this single source: once with baseline SSE2
!     (swan_sse2_kernels.f90) and once with 256-bit AVX2 without FMA
!     (swan_avx2_kernels.f90).
   integer, intent(in) :: mdc, msc, mcgrd, nd, ns, nseg
   integer, intent(in) :: idfirst(2), idlast(2), off(2), seg_len(2)
   integer, intent(in) :: klo(ns), khi(ns), maxit, igp
   logical, intent(in) :: uniform_range, freq_1d, has_neg_mask
   real, intent(in) :: reps
   real, intent(inout) :: ac2(mdc, msc, mcgrd)
   real, intent(in) :: imatla(mdc, msc), imatda(mdc, msc), imatua(mdc, msc)
   real, intent(in) :: imatra(mdc, msc), imat5l(mdc, msc), imat6u(mdc, msc)
   integer, intent(inout) :: inocnv
   real, intent(inout) :: x(0:ns + 1, 0:nd + 1), r(0:ns + 1, 0:nd + 1)
   real, intent(inout) :: da(0:ns + 1, 0:nd + 1), la(0:ns + 1, 0:nd + 1), ua(0:ns + 1, 0:nd + 1)
   real, intent(inout) :: l5(0:ns + 1, 0:nd + 1), u6(0:ns + 1, 0:nd + 1), ra(0:ns + 1, 0:nd + 1)
   real, intent(inout) :: cd(0:ns + 1, 0:nd + 1), cu(0:ns + 1, 0:nd + 1), c6(0:ns + 1, 0:nd + 1)
   integer(int64), intent(out) :: neg_mask

   real, parameter :: small = 1.e-15, undflw = 1.e-15
   integer :: iseg, s, k, k1, k2, w, it, iconv, id, kk, k_lo4, k_hi4, k_end4
   real :: bnorm, epslin, ueps, rnorm, rnorm_prev, p3, cd_val, rv, sig_max, cd_max, dx_max, dx_sum, xmin
   real :: xmin0, xmin1, xmin2, xmin3, t0, t1, t2, t3
   real :: l5_1d(64), u6_1d(64)
   real :: rsum_v(64), smax_v(64), dxmax_v(64), dxsum_v(64)
   integer(int64) :: mask_l
   logical :: line_ok, aborted, converged, verified_res, any_neg, use_freq_1d, use_vec, any_pad

   x(0, 1:nd) = 0.
   x(ns + 1, 1:nd) = 0.
   x(1:ns, 0) = 0.
   x(1:ns, nd + 1) = 0.

   bnorm = 0.
   sig_max = 0.
   use_vec = ns .le. 64
   use_freq_1d = uniform_range .and. freq_1d .and. use_vec
   if (use_freq_1d) then
      id = idfirst(1)
      !$omp simd reduction(max:sig_max)
      do s = 1, ns
         l5_1d(s) = imat5l(id, s)
         u6_1d(s) = imat6u(id, s)
         sig_max = max(sig_max, abs(l5_1d(s)), abs(u6_1d(s)))
         rsum_v(s) = 0.
      end do
      l5_1d(1) = 0.
      u6_1d(ns) = 0.
      if (nseg .eq. 1) then
         id = idfirst(1) - 1
         do k = 1, nd - 3, 4
            !$omp simd private(t0, t1, t2, t3)
            do s = 1, ns
               x(s, k)     = ac2(id + k, s, igp);     x(s, k + 1)  = ac2(id + k + 1, s, igp)
               x(s, k + 2) = ac2(id + k + 2, s, igp); x(s, k + 3)  = ac2(id + k + 3, s, igp)
               da(s, k)    = imatda(id + k, s);       da(s, k + 1) = imatda(id + k + 1, s)
               da(s, k + 2) = imatda(id + k + 2, s);  da(s, k + 3) = imatda(id + k + 3, s)
               la(s, k)    = imatla(id + k, s);       la(s, k + 1) = imatla(id + k + 1, s)
               la(s, k + 2) = imatla(id + k + 2, s);  la(s, k + 3) = imatla(id + k + 3, s)
               ua(s, k)    = imatua(id + k, s);       ua(s, k + 1) = imatua(id + k + 1, s)
               ua(s, k + 2) = imatua(id + k + 2, s);  ua(s, k + 3) = imatua(id + k + 3, s)
               t0 = imatra(id + k, s);     t1 = imatra(id + k + 1, s)
               t2 = imatra(id + k + 2, s); t3 = imatra(id + k + 3, s)
               ra(s, k) = t0; ra(s, k + 1) = t1; ra(s, k + 2) = t2; ra(s, k + 3) = t3
               rsum_v(s) = rsum_v(s) + (t0 * t0 + t1 * t1) + (t2 * t2 + t3 * t3)
            end do
         end do
         do k = 4 * (nd / 4) + 1, nd
            !$omp simd private(t0)
            do s = 1, ns
               x(s, k)  = ac2(id + k, s, igp)
               da(s, k) = imatda(id + k, s)
               la(s, k) = imatla(id + k, s)
               ua(s, k) = imatua(id + k, s)
               t0 = imatra(id + k, s)
               ra(s, k) = t0
               rsum_v(s) = rsum_v(s) + t0 * t0
            end do
         end do
      else
         do iseg = 1, nseg
            id = idfirst(iseg) - 1
            do k = 1, seg_len(iseg)
               kk = off(iseg) + k
               !$omp simd private(t0)
               do s = 1, ns
                  x(s, kk)  = ac2(id + k, s, igp)
                  da(s, kk) = imatda(id + k, s)
                  la(s, kk) = imatla(id + k, s)
                  ua(s, kk) = imatua(id + k, s)
                  t0 = imatra(id + k, s)
                  ra(s, kk) = t0
                  rsum_v(s) = rsum_v(s) + t0 * t0
               end do
            end do
         end do
      end if
      la(1:ns, 1) = 0.
      ua(1:ns, nd) = 0.
      !$omp simd reduction(+:bnorm)
      do s = 1, ns
         bnorm = bnorm + rsum_v(s)
      end do
   else if (uniform_range) then
      if (use_vec) then
         !$omp simd
         do s = 1, ns
            rsum_v(s) = 0.
            smax_v(s) = 0.
         end do
      end if
      if (nseg .eq. 1) then
         id = idfirst(1) - 1
         if (use_vec) then
            do k = 1, nd - 3, 4
               !$omp simd private(t0, t1, t2, t3)
               do s = 1, ns
                  x(s, k)      = ac2(id + k, s, igp);     x(s, k + 1)  = ac2(id + k + 1, s, igp)
                  x(s, k + 2)  = ac2(id + k + 2, s, igp); x(s, k + 3)  = ac2(id + k + 3, s, igp)
                  da(s, k)     = imatda(id + k, s);       da(s, k + 1) = imatda(id + k + 1, s)
                  da(s, k + 2) = imatda(id + k + 2, s);   da(s, k + 3) = imatda(id + k + 3, s)
                  la(s, k)     = imatla(id + k, s);       la(s, k + 1) = imatla(id + k + 1, s)
                  la(s, k + 2) = imatla(id + k + 2, s);   la(s, k + 3) = imatla(id + k + 3, s)
                  ua(s, k)     = imatua(id + k, s);       ua(s, k + 1) = imatua(id + k + 1, s)
                  ua(s, k + 2) = imatua(id + k + 2, s);   ua(s, k + 3) = imatua(id + k + 3, s)
                  l5(s, k)     = imat5l(id + k, s);       l5(s, k + 1) = imat5l(id + k + 1, s)
                  l5(s, k + 2) = imat5l(id + k + 2, s);   l5(s, k + 3) = imat5l(id + k + 3, s)
                  u6(s, k)     = imat6u(id + k, s);       u6(s, k + 1) = imat6u(id + k + 1, s)
                  u6(s, k + 2) = imat6u(id + k + 2, s);   u6(s, k + 3) = imat6u(id + k + 3, s)
                  t0 = imatra(id + k, s);     t1 = imatra(id + k + 1, s)
                  t2 = imatra(id + k + 2, s); t3 = imatra(id + k + 3, s)
                  ra(s, k) = t0; ra(s, k + 1) = t1; ra(s, k + 2) = t2; ra(s, k + 3) = t3
                  rsum_v(s) = rsum_v(s) + (t0 * t0 + t1 * t1) + (t2 * t2 + t3 * t3)
                  smax_v(s) = max(smax_v(s), &
                     max(abs(l5(s, k)), abs(u6(s, k))), &
                     max(abs(l5(s, k + 1)), abs(u6(s, k + 1))), &
                     max(abs(l5(s, k + 2)), abs(u6(s, k + 2))), &
                     max(abs(l5(s, k + 3)), abs(u6(s, k + 3))))
               end do
            end do
            do k = 4 * (nd / 4) + 1, nd
               !$omp simd private(t0)
               do s = 1, ns
                  x(s, k)  = ac2(id + k, s, igp)
                  da(s, k) = imatda(id + k, s)
                  la(s, k) = imatla(id + k, s)
                  ua(s, k) = imatua(id + k, s)
                  l5(s, k) = imat5l(id + k, s)
                  u6(s, k) = imat6u(id + k, s)
                  t0 = imatra(id + k, s)
                  ra(s, k) = t0
                  rsum_v(s) = rsum_v(s) + t0 * t0
                  smax_v(s) = max(smax_v(s), abs(l5(s, k)), abs(u6(s, k)))
               end do
            end do
         else
            do k = 1, nd - 3, 4
               !$omp simd reduction(max:sig_max) reduction(+:bnorm) private(t0, t1, t2, t3)
               do s = 1, ns
                  x(s, k)      = ac2(id + k, s, igp);     x(s, k + 1)  = ac2(id + k + 1, s, igp)
                  x(s, k + 2)  = ac2(id + k + 2, s, igp); x(s, k + 3)  = ac2(id + k + 3, s, igp)
                  da(s, k)     = imatda(id + k, s);       da(s, k + 1) = imatda(id + k + 1, s)
                  da(s, k + 2) = imatda(id + k + 2, s);   da(s, k + 3) = imatda(id + k + 3, s)
                  la(s, k)     = imatla(id + k, s);       la(s, k + 1) = imatla(id + k + 1, s)
                  la(s, k + 2) = imatla(id + k + 2, s);   la(s, k + 3) = imatla(id + k + 3, s)
                  ua(s, k)     = imatua(id + k, s);       ua(s, k + 1) = imatua(id + k + 1, s)
                  ua(s, k + 2) = imatua(id + k + 2, s);   ua(s, k + 3) = imatua(id + k + 3, s)
                  l5(s, k)     = imat5l(id + k, s);       l5(s, k + 1) = imat5l(id + k + 1, s)
                  l5(s, k + 2) = imat5l(id + k + 2, s);   l5(s, k + 3) = imat5l(id + k + 3, s)
                  u6(s, k)     = imat6u(id + k, s);       u6(s, k + 1) = imat6u(id + k + 1, s)
                  u6(s, k + 2) = imat6u(id + k + 2, s);   u6(s, k + 3) = imat6u(id + k + 3, s)
                  t0 = imatra(id + k, s);     t1 = imatra(id + k + 1, s)
                  t2 = imatra(id + k + 2, s); t3 = imatra(id + k + 3, s)
                  ra(s, k) = t0; ra(s, k + 1) = t1; ra(s, k + 2) = t2; ra(s, k + 3) = t3
                  bnorm = bnorm + (t0 * t0 + t1 * t1) + (t2 * t2 + t3 * t3)
                  sig_max = max(sig_max, abs(l5(s, k)), abs(u6(s, k)), &
                     abs(l5(s, k + 1)), abs(u6(s, k + 1)), &
                     abs(l5(s, k + 2)), abs(u6(s, k + 2)), &
                     abs(l5(s, k + 3)), abs(u6(s, k + 3)))
               end do
            end do
            do k = 4 * (nd / 4) + 1, nd
               !$omp simd reduction(max:sig_max) reduction(+:bnorm) private(t0)
               do s = 1, ns
                  x(s, k)  = ac2(id + k, s, igp)
                  da(s, k) = imatda(id + k, s)
                  la(s, k) = imatla(id + k, s)
                  ua(s, k) = imatua(id + k, s)
                  l5(s, k) = imat5l(id + k, s)
                  u6(s, k) = imat6u(id + k, s)
                  t0 = imatra(id + k, s)
                  ra(s, k) = t0
                  bnorm = bnorm + t0 * t0
                  sig_max = max(sig_max, abs(l5(s, k)), abs(u6(s, k)))
               end do
            end do
         end if
      else
         if (use_vec) then
            do iseg = 1, nseg
               id = idfirst(iseg) - 1
               do k = 1, seg_len(iseg)
                  kk = off(iseg) + k
                  !$omp simd private(t0)
                  do s = 1, ns
                     x(s, kk)  = ac2(id + k, s, igp)
                     da(s, kk) = imatda(id + k, s)
                     la(s, kk) = imatla(id + k, s)
                     ua(s, kk) = imatua(id + k, s)
                     l5(s, kk) = imat5l(id + k, s)
                     u6(s, kk) = imat6u(id + k, s)
                     t0 = imatra(id + k, s)
                     ra(s, kk) = t0
                     rsum_v(s) = rsum_v(s) + t0 * t0
                     smax_v(s) = max(smax_v(s), abs(l5(s, kk)), abs(u6(s, kk)))
                  end do
               end do
            end do
         else
            do iseg = 1, nseg
               id = idfirst(iseg) - 1
               do k = 1, seg_len(iseg)
                  kk = off(iseg) + k
                  !$omp simd reduction(max:sig_max) reduction(+:bnorm) private(t0)
                  do s = 1, ns
                     x(s, kk)  = ac2(id + k, s, igp)
                     da(s, kk) = imatda(id + k, s)
                     la(s, kk) = imatla(id + k, s)
                     ua(s, kk) = imatua(id + k, s)
                     l5(s, kk) = imat5l(id + k, s)
                     u6(s, kk) = imat6u(id + k, s)
                     t0 = imatra(id + k, s)
                     ra(s, kk) = t0
                     bnorm = bnorm + t0 * t0
                     sig_max = max(sig_max, abs(l5(s, kk)), abs(u6(s, kk)))
                  end do
               end do
            end do
         end if
      end if
      la(1:ns, 1) = 0.
      ua(1:ns, nd) = 0.
      l5(1, 1:nd) = 0.
      u6(ns, 1:nd) = 0.
      if (use_vec) then
         !$omp simd reduction(+:bnorm) reduction(max:sig_max)
         do s = 1, ns
            bnorm = bnorm + rsum_v(s)
            sig_max = max(sig_max, smax_v(s))
         end do
      end if
   else
      if (nseg .eq. 1) then
         id = idfirst(1) - 1
         do k = 1, nd - 3, 4
            !$omp simd
            do s = 1, ns
               x(s, k)      = ac2(id + k, s, igp);     x(s, k + 1)  = ac2(id + k + 1, s, igp)
               x(s, k + 2)  = ac2(id + k + 2, s, igp); x(s, k + 3)  = ac2(id + k + 3, s, igp)
               da(s, k)     = imatda(id + k, s);       da(s, k + 1) = imatda(id + k + 1, s)
               da(s, k + 2) = imatda(id + k + 2, s);   da(s, k + 3) = imatda(id + k + 3, s)
               la(s, k)     = imatla(id + k, s);       la(s, k + 1) = imatla(id + k + 1, s)
               la(s, k + 2) = imatla(id + k + 2, s);   la(s, k + 3) = imatla(id + k + 3, s)
               ua(s, k)     = imatua(id + k, s);       ua(s, k + 1) = imatua(id + k + 1, s)
               ua(s, k + 2) = imatua(id + k + 2, s);   ua(s, k + 3) = imatua(id + k + 3, s)
               l5(s, k)     = imat5l(id + k, s);       l5(s, k + 1) = imat5l(id + k + 1, s)
               l5(s, k + 2) = imat5l(id + k + 2, s);   l5(s, k + 3) = imat5l(id + k + 3, s)
               u6(s, k)     = imat6u(id + k, s);       u6(s, k + 1) = imat6u(id + k + 1, s)
               u6(s, k + 2) = imat6u(id + k + 2, s);   u6(s, k + 3) = imat6u(id + k + 3, s)
               ra(s, k)     = imatra(id + k, s);       ra(s, k + 1) = imatra(id + k + 1, s)
               ra(s, k + 2) = imatra(id + k + 2, s);   ra(s, k + 3) = imatra(id + k + 3, s)
            end do
         end do
         do k = 4 * (nd / 4) + 1, nd
            !$omp simd
            do s = 1, ns
               x(s, k)  = ac2(id + k, s, igp)
               da(s, k) = imatda(id + k, s)
               la(s, k) = imatla(id + k, s)
               ua(s, k) = imatua(id + k, s)
               l5(s, k) = imat5l(id + k, s)
               u6(s, k) = imat6u(id + k, s)
               ra(s, k) = imatra(id + k, s)
            end do
         end do
      else
         do iseg = 1, nseg
            id = idfirst(iseg) - 1
            do k = 1, seg_len(iseg)
               kk = off(iseg) + k
               !$omp simd
               do s = 1, ns
                  x(s, kk)  = ac2(id + k, s, igp)
                  da(s, kk) = imatda(id + k, s)
                  la(s, kk) = imatla(id + k, s)
                  ua(s, kk) = imatua(id + k, s)
                  l5(s, kk) = imat5l(id + k, s)
                  u6(s, kk) = imat6u(id + k, s)
                  ra(s, kk) = imatra(id + k, s)
               end do
            end do
         end do
      end if
      any_pad = .false.
      do s = 1, ns
         if (klo(s) .gt. 1) then
            any_pad = .true.
            do k = 1, klo(s) - 1
               da(s, k) = 1.
               la(s, k) = 0.
               ua(s, k) = 0.
               l5(s, k) = 0.
               u6(s, k) = 0.
               ra(s, k) = 0.
            end do
         end if
         if (khi(s) .lt. nd) then
            any_pad = .true.
            do k = khi(s) + 1, nd
               da(s, k) = 1.
               la(s, k) = 0.
               ua(s, k) = 0.
               l5(s, k) = 0.
               u6(s, k) = 0.
               ra(s, k) = 0.
            end do
         end if
         la(s, klo(s)) = 0.
         ua(s, khi(s)) = 0.
      end do
      l5(1, 1:nd) = 0.
      u6(ns, 1:nd) = 0.
      if (use_vec) then
         !$omp simd
         do s = 1, ns
            rsum_v(s) = ra(s, 1) * ra(s, 1)
            smax_v(s) = max(abs(l5(s, 1)), abs(u6(s, 1)))
         end do
         do k = 2, nd
            !$omp simd
            do s = 1, ns
               rsum_v(s) = rsum_v(s) + ra(s, k) * ra(s, k)
               smax_v(s) = max(smax_v(s), abs(l5(s, k)), abs(u6(s, k)))
            end do
         end do
         !$omp simd reduction(+:bnorm) reduction(max:sig_max)
         do s = 1, ns
            bnorm = bnorm + rsum_v(s)
            sig_max = max(sig_max, smax_v(s))
         end do
      else
         do k = 1, nd
            !$omp simd reduction(+:bnorm) reduction(max:sig_max)
            do s = 1, ns
               bnorm = bnorm + ra(s, k) * ra(s, k)
               sig_max = max(sig_max, abs(l5(s, k)), abs(u6(s, k)))
            end do
         end do
      end if
      if (any_pad) then
         do s = 1, ns
            do k = 1, klo(s) - 1
               ra(s, k) = x(s, k)
            end do
            do k = khi(s) + 1, nd
               ra(s, k) = x(s, k)
            end do
         end do
      end if
   end if

   bnorm = sqrt(bnorm)
   epslin = reps * bnorm
   ueps = 1000. * undflw * bnorm
   if (epslin .lt. ueps .and. bnorm .gt. 0.) epslin = ueps

   cd_max = 0.
   if (use_vec) then
      !$omp simd private(cd_val)
      do s = 1, ns
         cd_val = 1. / (da(s, 1) + small)
         cd(s, 1) = cd_val
         cu(s, 1) = ua(s, 1) * cd_val
         smax_v(s) = abs(cd_val)
      end do
      do k = 2, nd
         !$omp simd private(cd_val)
         do s = 1, ns
            cd_val = 1. / (da(s, k) - la(s, k) * cu(s, k - 1) + small)
            cd(s, k) = cd_val
            cu(s, k) = ua(s, k) * cd_val
            smax_v(s) = max(smax_v(s), abs(cd_val))
         end do
      end do
      !$omp simd reduction(max:cd_max)
      do s = 1, ns
         cd_max = max(cd_max, smax_v(s))
      end do
   else
      !$omp simd private(cd_val) reduction(max:cd_max)
      do s = 1, ns
         cd_val = 1. / (da(s, 1) + small)
         cd(s, 1) = cd_val
         cu(s, 1) = ua(s, 1) * cd_val
         cd_max = max(cd_max, abs(cd_val))
      end do
      do k = 2, nd
         !$omp simd private(cd_val) reduction(max:cd_max)
         do s = 1, ns
            cd_val = 1. / (da(s, k) - la(s, k) * cu(s, k - 1) + small)
            cd(s, k) = cd_val
            cu(s, k) = ua(s, k) * cd_val
            cd_max = max(cd_max, abs(cd_val))
         end do
      end do
   end if

   iconv = 0
   if (sig_max .le. 0.) then
      rnorm = 0.
      if (use_vec) then
         !$omp simd private(rv)
         do s = 1, ns
            rv = ra(s, 1) - da(s, 1) * x(s, 1) - ua(s, 1) * x(s, 2)
            r(s, 1) = rv * cd(s, 1)
            rsum_v(s) = rv * rv
         end do
         do k = 2, nd
            !$omp simd private(rv)
            do s = 1, ns
               rv = ra(s, k) - da(s, k) * x(s, k) - la(s, k) * x(s, k - 1) - ua(s, k) * x(s, k + 1)
               r(s, k) = (rv - la(s, k) * r(s, k - 1)) * cd(s, k)
               rsum_v(s) = rsum_v(s) + rv * rv
            end do
         end do
         !$omp simd reduction(+:rnorm)
         do s = 1, ns
            rnorm = rnorm + rsum_v(s)
         end do
      else
         !$omp simd private(rv) reduction(+:rnorm)
         do s = 1, ns
            rv = ra(s, 1) - da(s, 1) * x(s, 1) - ua(s, 1) * x(s, 2)
            r(s, 1) = rv * cd(s, 1)
            rnorm = rnorm + rv * rv
         end do
         do k = 2, nd
            !$omp simd private(rv) reduction(+:rnorm)
            do s = 1, ns
               rv = ra(s, k) - da(s, k) * x(s, k) - la(s, k) * x(s, k - 1) - ua(s, k) * x(s, k + 1)
               r(s, k) = (rv - la(s, k) * r(s, k - 1)) * cd(s, k)
               rnorm = rnorm + rv * rv
            end do
         end do
      end if
      if (.not. (rnorm .le. 1.e8)) then
         iconv = 0
         line_ok = .true.
      else
         dx_max = 0.
         dx_sum = 0.
         if (use_vec) then
            !$omp simd private(rv)
            do s = 1, ns
               x(s, nd) = x(s, nd) + r(s, nd)
               rv = abs(r(s, nd))
               dxmax_v(s) = rv
               dxsum_v(s) = rv
            end do
            do k = nd - 1, 1, -1
               !$omp simd private(rv)
               do s = 1, ns
                  r(s, k) = r(s, k) - cu(s, k) * r(s, k + 1)
                  x(s, k) = x(s, k) + r(s, k)
                  rv = abs(r(s, k))
                  dxmax_v(s) = max(dxmax_v(s), rv)
                  dxsum_v(s) = dxsum_v(s) + rv
               end do
            end do
            !$omp simd reduction(max:dx_max) reduction(+:dx_sum)
            do s = 1, ns
               dx_max = max(dx_max, dxmax_v(s))
               dx_sum = dx_sum + dxsum_v(s)
            end do
         else
            !$omp simd reduction(max:dx_max) reduction(+:dx_sum)
            do s = 1, ns
               x(s, nd) = x(s, nd) + r(s, nd)
               dx_max = max(dx_max, abs(r(s, nd)))
               dx_sum = dx_sum + abs(r(s, nd))
            end do
            do k = nd - 1, 1, -1
               !$omp simd reduction(max:dx_max) reduction(+:dx_sum)
               do s = 1, ns
                  r(s, k) = r(s, k) - cu(s, k) * r(s, k + 1)
                  x(s, k) = x(s, k) + r(s, k)
                  dx_max = max(dx_max, abs(r(s, k)))
                  dx_sum = dx_sum + abs(r(s, k))
               end do
            end do
         end if

         if (cd_max .le. 1.e4 .and. dx_max .le. 1.e2 .and. dx_sum .le. 1.e30 .and. &
            rnorm .le. 1.e2 .and. reps .ge. 1.e-5) then
            iconv = 1
            line_ok = .true.
         else
            rnorm = 0.
            if (use_vec) then
               !$omp simd
               do s = 1, ns
                  rsum_v(s) = 0.
               end do
               do k = 1, nd
                  !$omp simd private(rv)
                  do s = 1, ns
                     rv = ra(s, k) - da(s, k) * x(s, k) - la(s, k) * x(s, k - 1) - ua(s, k) * x(s, k + 1)
                     rsum_v(s) = rsum_v(s) + rv * rv
                  end do
               end do
               !$omp simd reduction(+:rnorm)
               do s = 1, ns
                  rnorm = rnorm + rsum_v(s)
               end do
            else
               do k = 1, nd
                  !$omp simd private(rv) reduction(+:rnorm)
                  do s = 1, ns
                     rv = ra(s, k) - da(s, k) * x(s, k) - la(s, k) * x(s, k - 1) - ua(s, k) * x(s, k + 1)
                     rnorm = rnorm + rv * rv
                  end do
               end do
            end if
            if (.not. (rnorm .le. 1.e8)) then
               iconv = 0
               line_ok = .true.
            else
               rnorm = sqrt(rnorm)
               if (rnorm .le. undflw**2 .or. rnorm .le. epslin) then
                  iconv = 1
                  line_ok = .true.
               else
                  line_ok = .false.
               end if
            end if
         end if
      end if
   else
      rnorm_prev = huge(1.)
      line_ok = .true.
      aborted = .false.
      verified_res = .false.
      do it = 1, min(maxit, 6)
         rnorm = 0.
         if (use_freq_1d) then
            !$omp simd private(rv)
            do s = 1, ns
               rv = ra(s, 1) - da(s, 1) * x(s, 1) - l5_1d(s) * x(s - 1, 1) - &
                  u6_1d(s) * x(s + 1, 1) - ua(s, 1) * x(s, 2)
               r(s, 1) = rv * cd(s, 1)
               rsum_v(s) = rv * rv
            end do
            do k = 2, nd
               !$omp simd private(rv)
               do s = 1, ns
                  rv = ra(s, k) - da(s, k) * x(s, k) - l5_1d(s) * x(s - 1, k) - &
                     u6_1d(s) * x(s + 1, k) - la(s, k) * x(s, k - 1) - ua(s, k) * x(s, k + 1)
                  r(s, k) = (rv - la(s, k) * r(s, k - 1)) * cd(s, k)
                  rsum_v(s) = rsum_v(s) + rv * rv
               end do
            end do
            !$omp simd reduction(+:rnorm)
            do s = 1, ns
               rnorm = rnorm + rsum_v(s)
            end do
         else if (use_vec) then
            !$omp simd private(rv)
            do s = 1, ns
               rv = ra(s, 1) - da(s, 1) * x(s, 1) - l5(s, 1) * x(s - 1, 1) - &
                  u6(s, 1) * x(s + 1, 1) - ua(s, 1) * x(s, 2)
               r(s, 1) = rv * cd(s, 1)
               rsum_v(s) = rv * rv
            end do
            do k = 2, nd
               !$omp simd private(rv)
               do s = 1, ns
                  rv = ra(s, k) - da(s, k) * x(s, k) - l5(s, k) * x(s - 1, k) - &
                     u6(s, k) * x(s + 1, k) - la(s, k) * x(s, k - 1) - ua(s, k) * x(s, k + 1)
                  r(s, k) = (rv - la(s, k) * r(s, k - 1)) * cd(s, k)
                  rsum_v(s) = rsum_v(s) + rv * rv
               end do
            end do
            !$omp simd reduction(+:rnorm)
            do s = 1, ns
               rnorm = rnorm + rsum_v(s)
            end do
         else
            !$omp simd private(rv) reduction(+:rnorm)
            do s = 1, ns
               rv = ra(s, 1) - da(s, 1) * x(s, 1) - l5(s, 1) * x(s - 1, 1) - &
                  u6(s, 1) * x(s + 1, 1) - ua(s, 1) * x(s, 2)
               r(s, 1) = rv * cd(s, 1)
               rnorm = rnorm + rv * rv
            end do
            do k = 2, nd
               !$omp simd private(rv) reduction(+:rnorm)
               do s = 1, ns
                  rv = ra(s, k) - da(s, k) * x(s, k) - l5(s, k) * x(s - 1, k) - &
                     u6(s, k) * x(s + 1, k) - la(s, k) * x(s, k - 1) - ua(s, k) * x(s, k + 1)
                  r(s, k) = (rv - la(s, k) * r(s, k - 1)) * cd(s, k)
                  rnorm = rnorm + rv * rv
               end do
            end do
         end if

         if (.not. (rnorm .le. 1.e8)) then
            if (it .eq. 1) then
               aborted = .true.
               iconv = 0
               line_ok = .true.
            else
               line_ok = .false.
            end if
            exit
         end if
         rnorm = sqrt(rnorm)
         converged = rnorm .le. undflw**2 .or. rnorm .le. epslin

         if (it .ge. 2 .and. converged) then
            iconv = 1
            verified_res = .true.
            exit
         end if

         if (.not. converged .and. it .ge. 2 .and. rnorm .gt. 0.25 * rnorm_prev) then
            line_ok = .false.
            exit
         end if
         rnorm_prev = rnorm

         if (converged) then
            dx_max = 0.
            dx_sum = 0.
            if (use_vec) then
               !$omp simd private(rv)
               do s = 1, ns
                  x(s, nd) = x(s, nd) + r(s, nd)
                  rv = abs(r(s, nd))
                  dxmax_v(s) = rv
                  dxsum_v(s) = rv
               end do
               do k = nd - 1, 1, -1
                  !$omp simd private(rv)
                  do s = 1, ns
                     r(s, k) = r(s, k) - cu(s, k) * r(s, k + 1)
                     x(s, k) = x(s, k) + r(s, k)
                     rv = abs(r(s, k))
                     dxmax_v(s) = max(dxmax_v(s), rv)
                     dxsum_v(s) = dxsum_v(s) + rv
                  end do
               end do
               !$omp simd reduction(max:dx_max) reduction(+:dx_sum)
               do s = 1, ns
                  dx_max = max(dx_max, dxmax_v(s))
                  dx_sum = dx_sum + dxsum_v(s)
               end do
            else
               !$omp simd reduction(max:dx_max) reduction(+:dx_sum)
               do s = 1, ns
                  x(s, nd) = x(s, nd) + r(s, nd)
                  dx_max = max(dx_max, abs(r(s, nd)))
                  dx_sum = dx_sum + abs(r(s, nd))
               end do
               do k = nd - 1, 1, -1
                  !$omp simd reduction(max:dx_max) reduction(+:dx_sum)
                  do s = 1, ns
                     r(s, k) = r(s, k) - cu(s, k) * r(s, k + 1)
                     x(s, k) = x(s, k) + r(s, k)
                     dx_max = max(dx_max, abs(r(s, k)))
                     dx_sum = dx_sum + abs(r(s, k))
                  end do
               end do
            end if
         else
            !$omp simd
            do s = 1, ns
               x(s, nd) = x(s, nd) + r(s, nd)
            end do
            do k = nd - 1, 1, -1
               !$omp simd
               do s = 1, ns
                  r(s, k) = r(s, k) - cu(s, k) * r(s, k + 1)
                  x(s, k) = x(s, k) + r(s, k)
               end do
            end do
         end if

         if (converged) then
            iconv = 1
            if (cd_max .le. 1.e4 .and. dx_max .le. 1.e2 .and. dx_sum .le. 1.e30 .and. &
               sig_max * dx_max * real(ns * nd) .le. 1.e2 .and. rnorm .le. 1.e2) then
               verified_res = .true.
            end if
            exit
         end if
      end do
      if (.not. aborted .and. iconv .eq. 0) line_ok = .false.
      if (iconv .eq. 1 .and. .not. verified_res) then
         call same_range_residual(rnorm)
         if (.not. (rnorm .le. 1.e8)) then
            iconv = 0
            line_ok = .false.
         end if
      end if
   end if

   if (.not. line_ok) then
      r(0, 1:nd) = 0.
      r(ns + 1, 1:nd) = 0.
      r(1:ns, 0) = 0.
      r(1:ns, nd + 1) = 0.
      if (use_freq_1d) then
         do k = 1, nd
            l5(1:ns, k) = l5_1d(1:ns)
            u6(1:ns, k) = u6_1d(1:ns)
         end do
      end if
      if (nseg .eq. 1) then
         id = idfirst(1) - 1
         do k = 1, nd
            do s = 1, ns
               x(s, k) = ac2(id + k, s, igp)
            end do
         end do
      else
         do iseg = 1, nseg
            id = idfirst(iseg) - 1
            do k = 1, seg_len(iseg)
               kk = off(iseg) + k
               do s = 1, ns
                  x(s, kk) = ac2(id + k, s, igp)
               end do
            end do
         end do
      end if
      cu(1:ns, 0) = 0.
      c6(0, 1:nd) = 0.
      do w = 2, nd + ns
         k1 = max(1, w - ns)
         k2 = min(nd, w - 1)
         do k = k1, k2
            s = w - k
            p3 = da(s, k) - l5(s, k) * c6(s - 1, k) - la(s, k) * cu(s, k - 1) + small
            cd_val = 1. / p3
            cd(s, k) = cd_val
            c6(s, k) = u6(s, k) * cd_val
            cu(s, k) = ua(s, k) * cd_val
         end do
      end do

      it = 0
      iconv = 0
      do while (iconv .eq. 0 .and. it .lt. maxit)
         it = it + 1
         iconv = 1
         rnorm = 0.
         if (use_vec) then
            !$omp simd
            do s = 1, ns
               rsum_v(s) = 0.
            end do
            do k = 1, nd
               !$omp simd private(rv)
               do s = 1, ns
                  rv = ra(s, k) - da(s, k) * x(s, k) - l5(s, k) * x(s - 1, k) - &
                     u6(s, k) * x(s + 1, k) - la(s, k) * x(s, k - 1) - ua(s, k) * x(s, k + 1)
                  r(s, k) = rv
                  rsum_v(s) = rsum_v(s) + rv * rv
               end do
            end do
            !$omp simd reduction(+:rnorm)
            do s = 1, ns
               rnorm = rnorm + rsum_v(s)
            end do
         else
            do k = 1, nd
               !$omp simd private(rv) reduction(+:rnorm)
               do s = 1, ns
                  rv = ra(s, k) - da(s, k) * x(s, k) - l5(s, k) * x(s - 1, k) - &
                     u6(s, k) * x(s + 1, k) - la(s, k) * x(s, k - 1) - ua(s, k) * x(s, k + 1)
                  r(s, k) = rv
                  rnorm = rnorm + rv * rv
               end do
            end do
         end if

         if (.not. (rnorm .le. 1.e8)) then
            it = maxit + 1
            iconv = 0
            exit
         end if
         rnorm = sqrt(rnorm)

         do w = 2, nd + ns
            k1 = max(1, w - ns)
            k2 = min(nd, w - 1)
            do k = k1, k2
               s = w - k
               r(s, k) = (r(s, k) - l5(s, k) * r(s - 1, k) - la(s, k) * r(s, k - 1)) * cd(s, k)
            end do
         end do

         do w = nd + ns, 2, -1
            k1 = max(1, w - ns)
            k2 = min(nd, w - 1)
            do k = k1, k2
               s = w - k
               r(s, k) = r(s, k) - c6(s, k) * r(s + 1, k) - cu(s, k) * r(s, k + 1)
               x(s, k) = x(s, k) + r(s, k)
            end do
         end do

         if (.not. (rnorm .le. undflw**2 .or. rnorm .le. epslin)) iconv = 0
      end do
      if (iconv .eq. 1) then
         call same_range_residual(rnorm)
         if (.not. (rnorm .le. 1.e8)) iconv = 0
      end if
   end if

   mask_l = 0_int64
   any_neg = .false.
   if (iconv .eq. 0) then
      inocnv = inocnv + 1
      mask_l = -1_int64
      any_neg = .true.
   else if (uniform_range) then
      if (nseg .eq. 1) then
         id = idfirst(1) - 1
         k_end4 = 4 * (nd / 4)
         do s = 1, ns - 3, 4
            xmin0 = 0.; xmin1 = 0.; xmin2 = 0.; xmin3 = 0.
            do k = 1, k_end4, 4
               ac2(id + k,     s,     igp) = x(s,     k)
               ac2(id + k + 1, s,     igp) = x(s,     k + 1)
               ac2(id + k + 2, s,     igp) = x(s,     k + 2)
               ac2(id + k + 3, s,     igp) = x(s,     k + 3)
               xmin0 = min(xmin0, min(x(s, k), x(s, k + 1)), min(x(s, k + 2), x(s, k + 3)))
               ac2(id + k,     s + 1, igp) = x(s + 1, k)
               ac2(id + k + 1, s + 1, igp) = x(s + 1, k + 1)
               ac2(id + k + 2, s + 1, igp) = x(s + 1, k + 2)
               ac2(id + k + 3, s + 1, igp) = x(s + 1, k + 3)
               xmin1 = min(xmin1, min(x(s + 1, k), x(s + 1, k + 1)), min(x(s + 1, k + 2), x(s + 1, k + 3)))
               ac2(id + k,     s + 2, igp) = x(s + 2, k)
               ac2(id + k + 1, s + 2, igp) = x(s + 2, k + 1)
               ac2(id + k + 2, s + 2, igp) = x(s + 2, k + 2)
               ac2(id + k + 3, s + 2, igp) = x(s + 2, k + 3)
               xmin2 = min(xmin2, min(x(s + 2, k), x(s + 2, k + 1)), min(x(s + 2, k + 2), x(s + 2, k + 3)))
               ac2(id + k,     s + 3, igp) = x(s + 3, k)
               ac2(id + k + 1, s + 3, igp) = x(s + 3, k + 1)
               ac2(id + k + 2, s + 3, igp) = x(s + 3, k + 2)
               ac2(id + k + 3, s + 3, igp) = x(s + 3, k + 3)
               xmin3 = min(xmin3, min(x(s + 3, k), x(s + 3, k + 1)), min(x(s + 3, k + 2), x(s + 3, k + 3)))
            end do
            do k = k_end4 + 1, nd
               ac2(id + k, s,     igp) = x(s,     k); xmin0 = min(xmin0, x(s,     k))
               ac2(id + k, s + 1, igp) = x(s + 1, k); xmin1 = min(xmin1, x(s + 1, k))
               ac2(id + k, s + 2, igp) = x(s + 2, k); xmin2 = min(xmin2, x(s + 2, k))
               ac2(id + k, s + 3, igp) = x(s + 3, k); xmin3 = min(xmin3, x(s + 3, k))
            end do
            if (ns .le. 63) then
               if (xmin0 .lt. 0.) mask_l = ibset(mask_l, s - 1)
               if (xmin1 .lt. 0.) mask_l = ibset(mask_l, s)
               if (xmin2 .lt. 0.) mask_l = ibset(mask_l, s + 1)
               if (xmin3 .lt. 0.) mask_l = ibset(mask_l, s + 2)
            else if (min(min(xmin0, xmin1), min(xmin2, xmin3)) .lt. 0.) then
               any_neg = .true.
            end if
         end do
         do s = 4 * (ns / 4) + 1, ns
            xmin = 0.
            do k = 1, k_end4, 4
               ac2(id + k,     s, igp) = x(s, k)
               ac2(id + k + 1, s, igp) = x(s, k + 1)
               ac2(id + k + 2, s, igp) = x(s, k + 2)
               ac2(id + k + 3, s, igp) = x(s, k + 3)
               xmin = min(xmin, min(x(s, k), x(s, k + 1)), min(x(s, k + 2), x(s, k + 3)))
            end do
            do k = k_end4 + 1, nd
               ac2(id + k, s, igp) = x(s, k)
               xmin = min(xmin, x(s, k))
            end do
            if (xmin .lt. 0.) then
               if (ns .le. 63) then
                  mask_l = ibset(mask_l, s - 1)
               else
                  any_neg = .true.
               end if
            end if
         end do
      else
         do s = 1, ns - 3, 4
            xmin0 = 0.; xmin1 = 0.; xmin2 = 0.; xmin3 = 0.
            do iseg = 1, nseg
               id = idfirst(iseg) - 1
               k_end4 = 4 * (seg_len(iseg) / 4)
               do k = 1, k_end4, 4
                  kk = off(iseg) + k
                  ac2(id + k,     s,     igp) = x(s,     kk)
                  ac2(id + k + 1, s,     igp) = x(s,     kk + 1)
                  ac2(id + k + 2, s,     igp) = x(s,     kk + 2)
                  ac2(id + k + 3, s,     igp) = x(s,     kk + 3)
                  xmin0 = min(xmin0, min(x(s, kk), x(s, kk + 1)), min(x(s, kk + 2), x(s, kk + 3)))
                  ac2(id + k,     s + 1, igp) = x(s + 1, kk)
                  ac2(id + k + 1, s + 1, igp) = x(s + 1, kk + 1)
                  ac2(id + k + 2, s + 1, igp) = x(s + 1, kk + 2)
                  ac2(id + k + 3, s + 1, igp) = x(s + 1, kk + 3)
                  xmin1 = min(xmin1, min(x(s + 1, kk), x(s + 1, kk + 1)), min(x(s + 1, kk + 2), x(s + 1, kk + 3)))
                  ac2(id + k,     s + 2, igp) = x(s + 2, kk)
                  ac2(id + k + 1, s + 2, igp) = x(s + 2, kk + 1)
                  ac2(id + k + 2, s + 2, igp) = x(s + 2, kk + 2)
                  ac2(id + k + 3, s + 2, igp) = x(s + 2, kk + 3)
                  xmin2 = min(xmin2, min(x(s + 2, kk), x(s + 2, kk + 1)), min(x(s + 2, kk + 2), x(s + 2, kk + 3)))
                  ac2(id + k,     s + 3, igp) = x(s + 3, kk)
                  ac2(id + k + 1, s + 3, igp) = x(s + 3, kk + 1)
                  ac2(id + k + 2, s + 3, igp) = x(s + 3, kk + 2)
                  ac2(id + k + 3, s + 3, igp) = x(s + 3, kk + 3)
                  xmin3 = min(xmin3, min(x(s + 3, kk), x(s + 3, kk + 1)), min(x(s + 3, kk + 2), x(s + 3, kk + 3)))
               end do
               do k = k_end4 + 1, seg_len(iseg)
                  kk = off(iseg) + k
                  ac2(id + k, s,     igp) = x(s,     kk); xmin0 = min(xmin0, x(s,     kk))
                  ac2(id + k, s + 1, igp) = x(s + 1, kk); xmin1 = min(xmin1, x(s + 1, kk))
                  ac2(id + k, s + 2, igp) = x(s + 2, kk); xmin2 = min(xmin2, x(s + 2, kk))
                  ac2(id + k, s + 3, igp) = x(s + 3, kk); xmin3 = min(xmin3, x(s + 3, kk))
               end do
            end do
            if (ns .le. 63) then
               if (xmin0 .lt. 0.) mask_l = ibset(mask_l, s - 1)
               if (xmin1 .lt. 0.) mask_l = ibset(mask_l, s)
               if (xmin2 .lt. 0.) mask_l = ibset(mask_l, s + 1)
               if (xmin3 .lt. 0.) mask_l = ibset(mask_l, s + 2)
            else if (min(min(xmin0, xmin1), min(xmin2, xmin3)) .lt. 0.) then
               any_neg = .true.
            end if
         end do
         do s = 4 * (ns / 4) + 1, ns
            xmin = 0.
            do iseg = 1, nseg
               id = idfirst(iseg) - 1
               do k = 1, seg_len(iseg)
                  ac2(id + k, s, igp) = x(s, off(iseg) + k)
                  xmin = min(xmin, x(s, off(iseg) + k))
               end do
            end do
            if (xmin .lt. 0.) then
               if (ns .le. 63) then
                  mask_l = ibset(mask_l, s - 1)
               else
                  any_neg = .true.
               end if
            end if
         end do
      end if
   else if (nseg .eq. 1) then
      id = idfirst(1) - 1
      do s = 1, ns - 3, 4
         k_lo4 = max(klo(s), klo(s + 1), klo(s + 2), klo(s + 3))
         k_hi4 = min(khi(s), khi(s + 1), khi(s + 2), khi(s + 3))
         xmin0 = 0.; xmin1 = 0.; xmin2 = 0.; xmin3 = 0.
         if (k_hi4 - k_lo4 .ge. 3) then
            do k = klo(s), k_lo4 - 1
               ac2(id + k, s, igp) = x(s, k); xmin0 = min(xmin0, x(s, k))
            end do
            do k = klo(s + 1), k_lo4 - 1
               ac2(id + k, s + 1, igp) = x(s + 1, k); xmin1 = min(xmin1, x(s + 1, k))
            end do
            do k = klo(s + 2), k_lo4 - 1
               ac2(id + k, s + 2, igp) = x(s + 2, k); xmin2 = min(xmin2, x(s + 2, k))
            end do
            do k = klo(s + 3), k_lo4 - 1
               ac2(id + k, s + 3, igp) = x(s + 3, k); xmin3 = min(xmin3, x(s + 3, k))
            end do
            k_end4 = k_lo4 + 4 * ((k_hi4 - k_lo4 + 1) / 4) - 1
            do k = k_lo4, k_end4, 4
               ac2(id + k,     s,     igp) = x(s,     k)
               ac2(id + k + 1, s,     igp) = x(s,     k + 1)
               ac2(id + k + 2, s,     igp) = x(s,     k + 2)
               ac2(id + k + 3, s,     igp) = x(s,     k + 3)
               xmin0 = min(xmin0, min(x(s, k), x(s, k + 1)), min(x(s, k + 2), x(s, k + 3)))
               ac2(id + k,     s + 1, igp) = x(s + 1, k)
               ac2(id + k + 1, s + 1, igp) = x(s + 1, k + 1)
               ac2(id + k + 2, s + 1, igp) = x(s + 1, k + 2)
               ac2(id + k + 3, s + 1, igp) = x(s + 1, k + 3)
               xmin1 = min(xmin1, min(x(s + 1, k), x(s + 1, k + 1)), min(x(s + 1, k + 2), x(s + 1, k + 3)))
               ac2(id + k,     s + 2, igp) = x(s + 2, k)
               ac2(id + k + 1, s + 2, igp) = x(s + 2, k + 1)
               ac2(id + k + 2, s + 2, igp) = x(s + 2, k + 2)
               ac2(id + k + 3, s + 2, igp) = x(s + 2, k + 3)
               xmin2 = min(xmin2, min(x(s + 2, k), x(s + 2, k + 1)), min(x(s + 2, k + 2), x(s + 2, k + 3)))
               ac2(id + k,     s + 3, igp) = x(s + 3, k)
               ac2(id + k + 1, s + 3, igp) = x(s + 3, k + 1)
               ac2(id + k + 2, s + 3, igp) = x(s + 3, k + 2)
               ac2(id + k + 3, s + 3, igp) = x(s + 3, k + 3)
               xmin3 = min(xmin3, min(x(s + 3, k), x(s + 3, k + 1)), min(x(s + 3, k + 2), x(s + 3, k + 3)))
            end do
            do k = k_end4 + 1, khi(s)
               ac2(id + k, s, igp) = x(s, k); xmin0 = min(xmin0, x(s, k))
            end do
            do k = k_end4 + 1, khi(s + 1)
               ac2(id + k, s + 1, igp) = x(s + 1, k); xmin1 = min(xmin1, x(s + 1, k))
            end do
            do k = k_end4 + 1, khi(s + 2)
               ac2(id + k, s + 2, igp) = x(s + 2, k); xmin2 = min(xmin2, x(s + 2, k))
            end do
            do k = k_end4 + 1, khi(s + 3)
               ac2(id + k, s + 3, igp) = x(s + 3, k); xmin3 = min(xmin3, x(s + 3, k))
            end do
         else
            do k = klo(s), khi(s)
               ac2(id + k, s, igp) = x(s, k); xmin0 = min(xmin0, x(s, k))
            end do
            do k = klo(s + 1), khi(s + 1)
               ac2(id + k, s + 1, igp) = x(s + 1, k); xmin1 = min(xmin1, x(s + 1, k))
            end do
            do k = klo(s + 2), khi(s + 2)
               ac2(id + k, s + 2, igp) = x(s + 2, k); xmin2 = min(xmin2, x(s + 2, k))
            end do
            do k = klo(s + 3), khi(s + 3)
               ac2(id + k, s + 3, igp) = x(s + 3, k); xmin3 = min(xmin3, x(s + 3, k))
            end do
         end if
         if (ns .le. 63) then
            if (xmin0 .lt. 0.) mask_l = ibset(mask_l, s - 1)
            if (xmin1 .lt. 0.) mask_l = ibset(mask_l, s)
            if (xmin2 .lt. 0.) mask_l = ibset(mask_l, s + 1)
            if (xmin3 .lt. 0.) mask_l = ibset(mask_l, s + 2)
         else if (min(min(xmin0, xmin1), min(xmin2, xmin3)) .lt. 0.) then
            any_neg = .true.
         end if
      end do
      do s = 4 * (ns / 4) + 1, ns
         xmin = 0.
         do k = klo(s), khi(s)
            ac2(id + k, s, igp) = x(s, k)
            xmin = min(xmin, x(s, k))
         end do
         if (xmin .lt. 0.) then
            if (ns .le. 63) then
               mask_l = ibset(mask_l, s - 1)
            else
               any_neg = .true.
            end if
         end if
      end do
   else
      do s = 1, ns
         xmin = 0.
         do iseg = 1, nseg
            id = idfirst(iseg) - 1
            do k = max(1, klo(s) - off(iseg)), min(seg_len(iseg), khi(s) - off(iseg))
               ac2(id + k, s, igp) = x(s, off(iseg) + k)
               xmin = min(xmin, x(s, off(iseg) + k))
            end do
         end do
         if (xmin .lt. 0.) then
            if (ns .le. 63) then
               mask_l = ibset(mask_l, s - 1)
            else
               any_neg = .true.
            end if
         end if
      end do
   end if

   if (has_neg_mask) then
      if (ns .le. 63) then
         neg_mask = mask_l
      else
         neg_mask = merge(-1_int64, 0_int64, any_neg)
      end if
   else
      neg_mask = 0_int64
   end if

contains

subroutine same_range_residual(sumsq)
   real, intent(out) :: sumsq
   integer :: s_, k_
   real :: rv_, rsv_(64)
   sumsq = 0.
   if (use_freq_1d .and. line_ok) then
      !$omp simd
      do s_ = 1, ns
         rsv_(s_) = 0.
      end do
      do k_ = 1, nd
         !$omp simd private(rv_)
         do s_ = 1, ns
            rv_ = ra(s_, k_) - da(s_, k_) * x(s_, k_) - l5_1d(s_) * x(s_ - 1, k_) - &
               u6_1d(s_) * x(s_ + 1, k_) - la(s_, k_) * x(s_, k_ - 1) - ua(s_, k_) * x(s_, k_ + 1)
            rsv_(s_) = rsv_(s_) + rv_ * rv_
         end do
      end do
      !$omp simd reduction(+:sumsq)
      do s_ = 1, ns
         sumsq = sumsq + rsv_(s_)
      end do
   else if (use_vec) then
      !$omp simd
      do s_ = 1, ns
         rsv_(s_) = 0.
      end do
      do k_ = 1, nd
         !$omp simd private(rv_)
         do s_ = 1, ns
            rv_ = ra(s_, k_) - da(s_, k_) * x(s_, k_) - l5(s_, k_) * x(s_ - 1, k_) - &
               u6(s_, k_) * x(s_ + 1, k_) - la(s_, k_) * x(s_, k_ - 1) - ua(s_, k_) * x(s_, k_ + 1)
            rsv_(s_) = rsv_(s_) + rv_ * rv_
         end do
      end do
      !$omp simd reduction(+:sumsq)
      do s_ = 1, ns
         sumsq = sumsq + rsv_(s_)
      end do
   else
      do k_ = 1, nd
         !$omp simd private(rv_) reduction(+:sumsq)
         do s_ = 1, ns
            rv_ = ra(s_, k_) - da(s_, k_) * x(s_, k_) - l5(s_, k_) * x(s_ - 1, k_) - &
               u6(s_, k_) * x(s_ + 1, k_) - la(s_, k_) * x(s_, k_ - 1) - ua(s_, k_) * x(s_, k_ + 1)
            sumsq = sumsq + rv_ * rv_
         end do
      end do
   end if
end subroutine same_range_residual

