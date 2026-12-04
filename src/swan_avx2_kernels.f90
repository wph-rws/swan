module swan_avx2_kernels
!
!     Portable runtime-dispatched 256-bit AVX2 leaf kernels for SWAN's
!     compute-bound spectral loops.
!
!     This file is compiled as a separate static library with
!     -mavx2 -mno-fma -ffp-contract=off and without LTO, so the main
!     binary stays baseline x86-64 SSE2 and runs on any x86-64 processor.
!     init_avx2_kernels() queries CPUID once before OpenMP parallel
!     regions and sets avx2_enabled; callers dispatch only when true.
!     Disabling FMA keeps individual operations rounded identically to
!     SSE2.
!
   use, intrinsic :: iso_c_binding, only: c_int
   use, intrinsic :: iso_fortran_env, only: int64
   implicit none
   private
   public :: avx2_enabled, init_avx2_kernels
   public :: swsnl2_fast_avx2, swsip_same_range_avx2

   logical, protected :: avx2_enabled = .false.

   interface
      integer(c_int) function c_cpu_has_avx2() bind(c, name='swan_cpu_has_avx2')
         import :: c_int
      end function c_cpu_has_avx2
   end interface

contains

subroutine init_avx2_kernels()
   avx2_enabled = (c_cpu_has_avx2() .ne. 0_c_int)
end subroutine init_avx2_kernels

subroutine swsnl2_fast_avx2( &
   mdc, msc, mcgrd, igp, msc4mi, msc4ma, mdc4mi, mdc4ma, &
   j_lo, j_hi, iddlow, iddtop, idclow, idchgh, idhgh, &
   isclw, ischg_t, ishgh_t, isstop, n_is, &
   tight_range, percir, do_patankar, same_range, &
   j1_lo, j1_hi, j2_lo, j2_hi, j_both_lo, j_both_hi, &
   jp_lo, jp_hi, jm_lo, jm_hi, dp_max, dm_max, &
   isp, isp1, ism, ism1, idp, idp1, idm, idm1, &
   nseg, idfirst, idlast, &
   cons_pq, dal1, dal2, dal3, jacobi, fachfr, &
   awg1, awg2, awg3, awg4, awg5, awg6, awg7, awg8, &
   af11, spcsig, ac2, ue, sa1, sa2, sfnl, imatra, imatda, up, um)

   integer, intent(in) :: mdc, msc, mcgrd, igp, msc4mi, msc4ma, mdc4mi, mdc4ma
   integer, intent(in) :: j_lo, j_hi, iddlow, iddtop, idclow, idchgh, idhgh
   integer, intent(in) :: isclw, ischg_t, ishgh_t, isstop, n_is
   logical, intent(in) :: tight_range, percir, do_patankar, same_range
   integer, intent(in) :: j1_lo, j1_hi, j2_lo, j2_hi, j_both_lo, j_both_hi
   integer, intent(in) :: jp_lo, jp_hi, jm_lo, jm_hi, dp_max, dm_max
   integer, intent(in) :: isp, isp1, ism, ism1, idp, idp1, idm, idm1
   integer, intent(in) :: nseg, idfirst(2), idlast(2)
   real, intent(in) :: cons_pq, dal1, dal2, dal3, jacobi, fachfr
   real, intent(in) :: awg1, awg2, awg3, awg4, awg5, awg6, awg7, awg8
   real, intent(in) :: af11(msc4mi:msc4ma), spcsig(msc), ac2(mdc, msc, mcgrd)
   real, intent(inout) :: ue(msc4mi:msc4ma, mdc4mi:mdc4ma)
   real, intent(inout) :: sa1(msc4mi:msc4ma, mdc4mi:mdc4ma)
   real, intent(inout) :: sa2(msc4mi:msc4ma, mdc4mi:mdc4ma)
   real, intent(inout) :: sfnl(msc4mi:msc4ma, mdc4mi:mdc4ma)
   real, intent(inout) :: imatra(mdc, msc), imatda(mdc, msc)
   real, intent(inout) :: up(64, 64), um(64, 64)

   integer :: j, is, id, id0, i, k, k_off, id_shift, ntail, first_id, last_j
   integer :: jp_l, jp_h, jm_l, jm_h, iseg
   real :: tail_fac(64), fac_is(64), sigpi_a(64), inv_sigpi_a(64)
   real :: wisp, wisp1, widp, widp1, wism, wism1, widm, widm1, u_top
   real :: e00, ep1, em1, ep2, em2, factor, sa1a, sa1b, sa2a, sa2b
   real :: sigpi, inv_sigpi, sf_v, gain, loss

   ntail = ishgh_t - msc
   if (j_hi .ge. j_lo .and. (j_hi - j_lo + 1) .le. 96 .and. msc .le. 64) then
      !$omp simd
      do is = 1, msc
         fac_is(is) = spcsig(is) * jacobi
      end do
      j = j_lo
      first_id = modulo(j_lo - 1, mdc) + 1
      do while (j .le. j_hi)
         last_j = min(j_hi, j + mdc - first_id)
         do while (j + 3 .le. last_j)
            !$omp simd
            do is = 1, msc
               ue(is, j)     = ac2(first_id,     is, igp) * fac_is(is)
               ue(is, j + 1) = ac2(first_id + 1, is, igp) * fac_is(is)
               ue(is, j + 2) = ac2(first_id + 2, is, igp) * fac_is(is)
               ue(is, j + 3) = ac2(first_id + 3, is, igp) * fac_is(is)
            end do
            j = j + 4
            first_id = first_id + 4
         end do
         do while (j .le. last_j)
            !$omp simd
            do is = 1, msc
               ue(is, j) = ac2(first_id, is, igp) * fac_is(is)
            end do
            j = j + 1
            first_id = first_id + 1
         end do
         first_id = 1
      end do
   else
      do j = j_lo, j_hi
         id = mod(j - 1 + mdc, mdc) + 1
         !$omp simd
         do is = 1, msc
            ue(is, j) = ac2(id, is, igp) * spcsig(is) * jacobi
         end do
      end do
   end if

   if (ntail .ge. 1 .and. ntail .le. 64) then
      tail_fac(1) = fachfr
      do k = 2, ntail
         tail_fac(k) = tail_fac(k - 1) * fachfr
      end do
      do id = j_lo, j_hi
         u_top = ue(msc, id)
         !$omp simd
         do k = 1, ntail
            ue(msc + k, id) = u_top * tail_fac(k)
         end do
      end do
   else if (ntail .ge. 1) then
      do id = j_lo, j_hi
         do is = msc + 1, ishgh_t
            ue(is, id) = ue(is - 1, id) * fachfr
         end do
      end do
   end if

   wisp  = awg1 + awg2
   wisp1 = awg3 + awg4
   widp  = awg1 + awg3
   widp1 = awg2 + awg4
   wism  = awg5 + awg6
   wism1 = awg7 + awg8
   widm  = awg5 + awg7
   widm1 = awg6 + awg8
   k_off = isclw - 1
   id_shift = 1 - j_lo
   !$omp simd
   do k = 1, n_is
      fac_is(k) = cons_pq * af11(k_off + k)
   end do

   if (tight_range) then
      do id = jp_lo, jp_hi
         !$omp simd
         do k = 1, n_is
            up(k, id + id_shift) = wisp * ue(k_off + k + isp1, id) + &
               wisp1 * ue(k_off + k + isp, id)
         end do
      end do
      do id = jm_lo, jm_hi
         !$omp simd
         do k = 1, n_is
            um(k, id + id_shift) = wism * ue(k_off + k + ism1, id) + &
               wism1 * ue(k_off + k + ism, id)
         end do
      end do
      do id = j2_lo, j_both_lo - 1
         !$omp simd private(e00, ep2, em2, factor, sa2a, sa2b)
         do k = 1, n_is
            e00 = ue(k_off + k, id)
            ep2 = widp * up(k, id - idp1 + id_shift) + widp1 * up(k, id - idp + id_shift)
            em2 = widm * um(k, id + idm1 + id_shift) + widm1 * um(k, id + idm + id_shift)
            factor = fac_is(k) * e00
            sa2a = e00 * (ep2 * dal1 + em2 * dal2)
            sa2b = sa2a - ep2 * em2 * dal3
            sa2(k_off + k, id) = factor * sa2b
         end do
      end do
      do id = j1_lo, j_both_lo - 1
         !$omp simd private(e00, ep1, em1, factor, sa1a, sa1b)
         do k = 1, n_is
            e00 = ue(k_off + k, id)
            ep1 = widp * up(k, id + idp1 + id_shift) + widp1 * up(k, id + idp + id_shift)
            em1 = widm * um(k, id - idm1 + id_shift) + widm1 * um(k, id - idm + id_shift)
            factor = fac_is(k) * e00
            sa1a = e00 * (ep1 * dal1 + em1 * dal2)
            sa1b = sa1a - ep1 * em1 * dal3
            sa1(k_off + k, id) = factor * sa1b
         end do
      end do
      do id = j_both_lo, j_both_hi
         !$omp simd private(e00, ep1, em1, ep2, em2, factor, sa1a, sa1b, sa2a, sa2b)
         do k = 1, n_is
            e00 = ue(k_off + k, id)
            ep1 = widp * up(k, id + idp1 + id_shift) + widp1 * up(k, id + idp + id_shift)
            em1 = widm * um(k, id - idm1 + id_shift) + widm1 * um(k, id - idm + id_shift)
            ep2 = widp * up(k, id - idp1 + id_shift) + widp1 * up(k, id - idp + id_shift)
            em2 = widm * um(k, id + idm1 + id_shift) + widm1 * um(k, id + idm + id_shift)
            factor = fac_is(k) * e00
            sa1a = e00 * (ep1 * dal1 + em1 * dal2)
            sa1b = sa1a - ep1 * em1 * dal3
            sa2a = e00 * (ep2 * dal1 + em2 * dal2)
            sa2b = sa2a - ep2 * em2 * dal3
            sa1(k_off + k, id) = factor * sa1b
            sa2(k_off + k, id) = factor * sa2b
         end do
      end do
      do id = j_both_hi + 1, j1_hi
         !$omp simd private(e00, ep1, em1, factor, sa1a, sa1b)
         do k = 1, n_is
            e00 = ue(k_off + k, id)
            ep1 = widp * up(k, id + idp1 + id_shift) + widp1 * up(k, id + idp + id_shift)
            em1 = widm * um(k, id - idm1 + id_shift) + widm1 * um(k, id - idm + id_shift)
            factor = fac_is(k) * e00
            sa1a = e00 * (ep1 * dal1 + em1 * dal2)
            sa1b = sa1a - ep1 * em1 * dal3
            sa1(k_off + k, id) = factor * sa1b
         end do
      end do
      do id = j_both_hi + 1, j2_hi
         !$omp simd private(e00, ep2, em2, factor, sa2a, sa2b)
         do k = 1, n_is
            e00 = ue(k_off + k, id)
            ep2 = widp * up(k, id - idp1 + id_shift) + widp1 * up(k, id - idp + id_shift)
            em2 = widm * um(k, id + idm1 + id_shift) + widm1 * um(k, id + idm + id_shift)
            factor = fac_is(k) * e00
            sa2a = e00 * (ep2 * dal1 + em2 * dal2)
            sa2b = sa2a - ep2 * em2 * dal3
            sa2(k_off + k, id) = factor * sa2b
         end do
      end do
   else
      jp_l = idclow - dp_max
      jp_h = idchgh + dp_max
      do id = jp_l, jp_h
         !$omp simd
         do k = 1, n_is
            up(k, id + id_shift) = wisp * ue(k_off + k + isp1, id) + &
               wisp1 * ue(k_off + k + isp, id)
         end do
      end do
      jm_l = idclow - dm_max
      jm_h = idchgh + dm_max
      do id = jm_l, jm_h
         !$omp simd
         do k = 1, n_is
            um(k, id + id_shift) = wism * ue(k_off + k + ism1, id) + &
               wism1 * ue(k_off + k + ism, id)
         end do
      end do
      do id = idclow, idchgh
         !$omp simd private(e00, ep1, em1, ep2, em2, factor, sa1a, sa1b, sa2a, sa2b)
         do k = 1, n_is
            e00 = ue(k_off + k, id)
            ep1 = widp * up(k, id + idp1 + id_shift) + widp1 * up(k, id + idp + id_shift)
            em1 = widm * um(k, id - idm1 + id_shift) + widm1 * um(k, id - idm + id_shift)
            ep2 = widp * up(k, id - idp1 + id_shift) + widp1 * up(k, id - idp + id_shift)
            em2 = widm * um(k, id + idm1 + id_shift) + widm1 * um(k, id + idm + id_shift)
            factor = fac_is(k) * e00
            sa1a = e00 * (ep1 * dal1 + em1 * dal2)
            sa1b = sa1a - ep1 * em1 * dal3
            sa2a = e00 * (ep2 * dal1 + em2 * dal2)
            sa2b = sa2a - ep2 * em2 * dal3
            sa1(k_off + k, id) = factor * sa1b
            sa2(k_off + k, id) = factor * sa2b
         end do
      end do
   end if

   if (percir) then
      do id = 1, idhgh - mdc
         id0 = 1 - id
         !$omp simd
         do is = isclw, ischg_t
            sa1(is, mdc + id) = sa1(is, id)
            sa2(is, mdc + id) = sa2(is, id)
            sa1(is, id0) = sa1(is, mdc + id0)
            sa2(is, id0) = sa2(is, mdc + id0)
         end do
      end do
   end if

   do j = iddlow, iddtop
      id = j
      if (id .lt. 1) id = id + mdc
      if (id .gt. mdc) id = id - mdc
      !$omp simd
      do i = 1, isstop
         sfnl(i, id) = -2. * (sa1(i, j) + sa2(i, j)) &
            + awg1 * (sa1(i - isp1, j - idp1) + sa2(i - isp1, j + idp1)) &
            + awg2 * (sa1(i - isp1, j - idp)  + sa2(i - isp1, j + idp)) &
            + awg3 * (sa1(i - isp,  j - idp1) + sa2(i - isp,  j + idp1)) &
            + awg4 * (sa1(i - isp,  j - idp)  + sa2(i - isp,  j + idp)) &
            + awg5 * (sa1(i - ism1, j + idm1) + sa2(i - ism1, j - idm1)) &
            + awg6 * (sa1(i - ism1, j + idm)  + sa2(i - ism1, j - idm)) &
            + awg7 * (sa1(i - ism,  j + idm1) + sa2(i - ism,  j - idm1)) &
            + awg8 * (sa1(i - ism,  j + idm)  + sa2(i - ism,  j - idm))
      end do
   end do

   if (do_patankar .and. same_range .and. isstop .le. 64) then
      !$omp simd
      do i = 1, isstop
         sigpi_a(i) = spcsig(i) * jacobi
         inv_sigpi_a(i) = 1. / sigpi_a(i)
      end do
      do iseg = 1, nseg
         do i = 1, isstop
            sigpi = sigpi_a(i)
            inv_sigpi = inv_sigpi_a(i)
            !$omp simd private(sf_v, gain, loss)
            do id = idfirst(iseg), idlast(iseg)
               sf_v = sfnl(i, id)
               gain = imatra(id, i) + sf_v * inv_sigpi
               loss = imatda(id, i) - sf_v / max(1.e-18, ac2(id, i, igp) * sigpi)
               imatra(id, i) = merge(gain, imatra(id, i), sf_v .gt. 0.)
               imatda(id, i) = merge(imatda(id, i), loss, sf_v .gt. 0.)
            end do
         end do
      end do
   end if

end subroutine swsnl2_fast_avx2

subroutine swsip_same_range_avx2( &
   mdc, msc, mcgrd, nd, ns, nseg, idfirst, idlast, off, seg_len, &
   klo, khi, ac2, imatla, imatda, imatua, imatra, imat5l, imat6u, &
   reps, maxit, inocnv, igp, uniform_range, freq_1d, &
   x, r, da, la, ua, l5, u6, ra, cd, cu, c6, has_neg_mask, neg_mask)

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
   integer :: iseg, s, k, k1, k2, w, it, iconv, id, kk
   real :: bnorm, epslin, ueps, rnorm, rnorm_prev, p3, cd_val, rv, sig_max, cd_max, dx_max, dx_sum, xmin
   real :: l5_1d(64), u6_1d(64)
   integer(int64) :: mask_l
   logical :: line_ok, aborted, converged, verified_res, any_neg

   x(0, 1:nd) = 0.
   x(ns + 1, 1:nd) = 0.
   x(1:ns, 0) = 0.
   x(1:ns, nd + 1) = 0.

   bnorm = 0.
   sig_max = 0.
   if (uniform_range .and. freq_1d) then
      id = idfirst(1)
      !$omp simd reduction(max:sig_max)
      do s = 1, ns
         l5_1d(s) = imat5l(id, s)
         u6_1d(s) = imat6u(id, s)
         sig_max = max(sig_max, abs(l5_1d(s)), abs(u6_1d(s)))
      end do
      l5_1d(1) = 0.
      u6_1d(ns) = 0.
      if (nseg .eq. 1) then
         id = idfirst(1) - 1
         do k = 1, nd - 3, 4
            !$omp simd
            do s = 1, ns
               x(s, k)     = ac2(id + k, s, igp);     x(s, k + 1)  = ac2(id + k + 1, s, igp)
               x(s, k + 2) = ac2(id + k + 2, s, igp); x(s, k + 3)  = ac2(id + k + 3, s, igp)
               da(s, k)    = imatda(id + k, s);       da(s, k + 1) = imatda(id + k + 1, s)
               da(s, k + 2) = imatda(id + k + 2, s);  da(s, k + 3) = imatda(id + k + 3, s)
               la(s, k)    = imatla(id + k, s);       la(s, k + 1) = imatla(id + k + 1, s)
               la(s, k + 2) = imatla(id + k + 2, s);  la(s, k + 3) = imatla(id + k + 3, s)
               ua(s, k)    = imatua(id + k, s);       ua(s, k + 1) = imatua(id + k + 1, s)
               ua(s, k + 2) = imatua(id + k + 2, s);  ua(s, k + 3) = imatua(id + k + 3, s)
               ra(s, k)    = imatra(id + k, s);       ra(s, k + 1) = imatra(id + k + 1, s)
               ra(s, k + 2) = imatra(id + k + 2, s);  ra(s, k + 3) = imatra(id + k + 3, s)
            end do
         end do
         do k = 4 * (nd / 4) + 1, nd
            !$omp simd
            do s = 1, ns
               x(s, k)  = ac2(id + k, s, igp)
               da(s, k) = imatda(id + k, s)
               la(s, k) = imatla(id + k, s)
               ua(s, k) = imatua(id + k, s)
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
                  ra(s, kk) = imatra(id + k, s)
               end do
            end do
         end do
      end if
      la(1:ns, 1) = 0.
      ua(1:ns, nd) = 0.
   else if (uniform_range) then
      if (nseg .eq. 1) then
         id = idfirst(1) - 1
         do k = 1, nd - 3, 4
            !$omp simd reduction(max:sig_max)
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
               sig_max = max(sig_max, abs(l5(s, k)), abs(u6(s, k)), &
                  abs(l5(s, k + 1)), abs(u6(s, k + 1)), &
                  abs(l5(s, k + 2)), abs(u6(s, k + 2)), &
                  abs(l5(s, k + 3)), abs(u6(s, k + 3)))
            end do
         end do
         do k = 4 * (nd / 4) + 1, nd
            !$omp simd reduction(max:sig_max)
            do s = 1, ns
               x(s, k)  = ac2(id + k, s, igp)
               da(s, k) = imatda(id + k, s)
               la(s, k) = imatla(id + k, s)
               ua(s, k) = imatua(id + k, s)
               l5(s, k) = imat5l(id + k, s)
               u6(s, k) = imat6u(id + k, s)
               ra(s, k) = imatra(id + k, s)
               sig_max = max(sig_max, abs(l5(s, k)), abs(u6(s, k)))
            end do
         end do
      else
         do iseg = 1, nseg
            id = idfirst(iseg) - 1
            do k = 1, seg_len(iseg)
               kk = off(iseg) + k
               !$omp simd reduction(max:sig_max)
               do s = 1, ns
                  x(s, kk)  = ac2(id + k, s, igp)
                  da(s, kk) = imatda(id + k, s)
                  la(s, kk) = imatla(id + k, s)
                  ua(s, kk) = imatua(id + k, s)
                  l5(s, kk) = imat5l(id + k, s)
                  u6(s, kk) = imat6u(id + k, s)
                  ra(s, kk) = imatra(id + k, s)
                  sig_max = max(sig_max, abs(l5(s, kk)), abs(u6(s, kk)))
               end do
            end do
         end do
      end if
      la(1:ns, 1) = 0.
      ua(1:ns, nd) = 0.
      l5(1, 1:nd) = 0.
      u6(ns, 1:nd) = 0.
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
      do s = 1, ns
         do k = 1, klo(s) - 1
            da(s, k) = 1.
            la(s, k) = 0.
            ua(s, k) = 0.
            l5(s, k) = 0.
            u6(s, k) = 0.
            ra(s, k) = 0.
         end do
         do k = khi(s) + 1, nd
            da(s, k) = 1.
            la(s, k) = 0.
            ua(s, k) = 0.
            l5(s, k) = 0.
            u6(s, k) = 0.
            ra(s, k) = 0.
         end do
         la(s, klo(s)) = 0.
         ua(s, khi(s)) = 0.
      end do
      l5(1, 1:nd) = 0.
      u6(ns, 1:nd) = 0.
      do k = 1, nd
         !$omp simd reduction(+:bnorm) reduction(max:sig_max)
         do s = 1, ns
            bnorm = bnorm + ra(s, k) * ra(s, k)
            sig_max = max(sig_max, abs(l5(s, k)), abs(u6(s, k)))
         end do
      end do
      do s = 1, ns
         do k = 1, klo(s) - 1
            ra(s, k) = x(s, k)
         end do
         do k = khi(s) + 1, nd
            ra(s, k) = x(s, k)
         end do
      end do
   end if

   if (uniform_range) then
      do k = 1, nd
         !$omp simd reduction(+:bnorm)
         do s = 1, ns
            bnorm = bnorm + ra(s, k) * ra(s, k)
         end do
      end do
   end if
   bnorm = sqrt(bnorm)
   epslin = reps * bnorm
   ueps = 1000. * undflw * bnorm
   if (epslin .lt. ueps .and. bnorm .gt. 0.) epslin = ueps

   cd_max = 0.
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

   iconv = 0
   if (sig_max .eq. 0.) then
      rnorm = 0.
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
      if (.not. (rnorm .le. 1.e8)) then
         iconv = 0
         line_ok = .true.
      else
         dx_max = 0.
         dx_sum = 0.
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

         if (cd_max .le. 1.e4 .and. dx_max .le. 1.e2 .and. dx_sum .le. 1.e30 .and. &
            rnorm .le. 1.e2 .and. reps .ge. 1.e-5) then
            iconv = 1
            line_ok = .true.
         else
            rnorm = 0.
            do k = 1, nd
               !$omp simd private(rv) reduction(+:rnorm)
               do s = 1, ns
                  rv = ra(s, k) - da(s, k) * x(s, k) - la(s, k) * x(s, k - 1) - ua(s, k) * x(s, k + 1)
                  rnorm = rnorm + rv * rv
               end do
            end do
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
         if (uniform_range .and. freq_1d) then
            !$omp simd private(rv) reduction(+:rnorm)
            do s = 1, ns
               rv = ra(s, 1) - da(s, 1) * x(s, 1) - l5_1d(s) * x(s - 1, 1) - &
                  u6_1d(s) * x(s + 1, 1) - ua(s, 1) * x(s, 2)
               r(s, 1) = rv * cd(s, 1)
               rnorm = rnorm + rv * rv
            end do
            do k = 2, nd
               !$omp simd private(rv) reduction(+:rnorm)
               do s = 1, ns
                  rv = ra(s, k) - da(s, k) * x(s, k) - l5_1d(s) * x(s - 1, k) - &
                     u6_1d(s) * x(s + 1, k) - la(s, k) * x(s, k - 1) - ua(s, k) * x(s, k + 1)
                  r(s, k) = (rv - la(s, k) * r(s, k - 1)) * cd(s, k)
                  rnorm = rnorm + rv * rv
               end do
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
         call residual_avx2(rnorm)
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
      if (uniform_range .and. freq_1d) then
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
         do k = 1, nd
            !$omp simd private(rv) reduction(+:rnorm)
            do s = 1, ns
               rv = ra(s, k) - da(s, k) * x(s, k) - l5(s, k) * x(s - 1, k) - &
                  u6(s, k) * x(s + 1, k) - la(s, k) * x(s, k - 1) - ua(s, k) * x(s, k + 1)
               r(s, k) = rv
               rnorm = rnorm + rv * rv
            end do
         end do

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
         call residual_avx2(rnorm)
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
         do s = 1, ns
            xmin = 0.
            do k = 1, nd - 3, 4
               ac2(id + k, s, igp)     = x(s, k)
               ac2(id + k + 1, s, igp) = x(s, k + 1)
               ac2(id + k + 2, s, igp) = x(s, k + 2)
               ac2(id + k + 3, s, igp) = x(s, k + 3)
               xmin = min(xmin, min(x(s, k), x(s, k + 1)), min(x(s, k + 2), x(s, k + 3)))
            end do
            do k = 4 * (nd / 4) + 1, nd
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
      do s = 1, ns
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

subroutine residual_avx2(sumsq)
   real, intent(out) :: sumsq
   integer :: s_, k_
   real :: rv_
   sumsq = 0.
   if (uniform_range .and. freq_1d .and. line_ok) then
      do k_ = 1, nd
         !$omp simd private(rv_) reduction(+:sumsq)
         do s_ = 1, ns
            rv_ = ra(s_, k_) - da(s_, k_) * x(s_, k_) - l5_1d(s_) * x(s_ - 1, k_) - &
               u6_1d(s_) * x(s_ + 1, k_) - la(s_, k_) * x(s_, k_ - 1) - ua(s_, k_) * x(s_, k_ + 1)
            sumsq = sumsq + rv_ * rv_
         end do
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
end subroutine residual_avx2

end subroutine swsip_same_range_avx2

end module swan_avx2_kernels
