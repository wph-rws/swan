!     Shared body of swsnl3_fast_avx2 and swsnl3_fast_sse2.
!     Compiled twice from this single source: once with baseline SSE2
!     (swan_sse2_kernels.f90) and once with 256-bit AVX2 without FMA
!     (swan_avx2_kernels.f90).
   integer, intent(in) :: mdc, msc, mcgrd, igp, msc4mi, msc4ma, mdc4mi, mdc4ma
   integer, intent(in) :: idlow, idhgh, isclw, ischg, ishgh, n_is
   integer, intent(in) :: isp, isp1, ism, ism1, idp, idp1, idm, idm1
   real, intent(in) :: cons_pq, dal1, dal2, dal3, jacobi, fachfr
   real, intent(in) :: awg1, awg2, awg3, awg4, awg5, awg6, awg7, awg8
   real, intent(in) :: af11(msc4mi:msc4ma), spcsig(msc), ac2(mdc, msc, mcgrd)
   real, intent(inout) :: ue(msc4mi:msc4ma, mdc4mi:mdc4ma)
   real, intent(inout) :: sa1(msc4mi:msc4ma, mdc4mi:mdc4ma)
   real, intent(inout) :: sa2(msc4mi:msc4ma, mdc4mi:mdc4ma)
   real, intent(inout) :: sfnl(msc4mi:msc4ma, mdc4mi:mdc4ma)
   real, intent(inout) :: memnl4(mdc, msc, mcgrd)

   integer :: is, id, id0, i, j, k, ntail, k_off, id_shift
   integer :: jp_lo, jp_hi, jm_lo, jm_hi
   integer :: j_mp1, j_mp, j_pp1, j_pp, j_pm1, j_pm, j_mm1, j_mm
   real :: wisp, wisp1, widp, widp1, wism, wism1, widm, widm1
   real :: sig_j, u_top, inv_si
   real :: e00, ep1, em1, ep2, em2, factor, sa1a, sa1b, sa2a, sa2b
   real :: tail_fac(64), fac_is(64), inv_sigpi(64)
   real :: up(64, 96), um(64, 96)
   real :: sp1(64, 64), sp2(64, 64), sm1(64, 64), sm2(64, 64)

   k_off = isclw - 1
   id_shift = 1 - idlow
   ntail = ishgh - msc

!     Zero only the low-frequency halo rows read before assignment.
   do id = idlow, idhgh
      !$omp simd
      do is = msc4mi, 0
         ue(is, id) = 0.
      end do
   end do
   do id = 1, mdc
      !$omp simd
      do is = msc4mi, 0
         sa1(is, id) = 0.
         sa2(is, id) = 0.
      end do
   end do

!     Copy the interior spectrum with 4-direction unrolling, then fill the
!     periodic directional halos from contiguous UE columns instead of
!     strided gathers from AC2.
   do is = 1, msc
      sig_j = spcsig(is) * jacobi
      do id = 1, mdc - 3, 4
         ue(is, id)     = ac2(id,     is, igp) * sig_j
         ue(is, id + 1) = ac2(id + 1, is, igp) * sig_j
         ue(is, id + 2) = ac2(id + 2, is, igp) * sig_j
         ue(is, id + 3) = ac2(id + 3, is, igp) * sig_j
      end do
      do id = 4 * (mdc / 4) + 1, mdc
         ue(is, id) = ac2(id, is, igp) * sig_j
      end do
   end do

   do id = idlow, 0
      id0 = modulo(id - 1, mdc) + 1
      !$omp simd
      do is = 1, msc
         ue(is, id) = ue(is, id0)
      end do
   end do
   do id = mdc + 1, idhgh
      id0 = modulo(id - 1, mdc) + 1
      !$omp simd
      do is = 1, msc
         ue(is, id) = ue(is, id0)
      end do
   end do

   if (ntail .ge. 1 .and. ntail .le. 64) then
      tail_fac(1) = fachfr
      do k = 2, ntail
         tail_fac(k) = tail_fac(k - 1) * fachfr
      end do
      do id = idlow, idhgh
         u_top = ue(msc, id)
         !$omp simd
         do k = 1, ntail
            ue(msc + k, id) = u_top * tail_fac(k)
         end do
      end do
   else
      do id = idlow, idhgh
         do is = msc + 1, ishgh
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

   !$omp simd
   do k = 1, n_is
      fac_is(k) = cons_pq * af11(k_off + k)
   end do

   jp_lo = 1 - max(idp, idp1)
   jp_hi = mdc + max(idp, idp1)
   do id = jp_lo, jp_hi
      !$omp simd
      do k = 1, n_is
         up(k, id + id_shift) = wisp * ue(k_off + k + isp1, id) + &
            wisp1 * ue(k_off + k + isp, id)
      end do
   end do

   jm_lo = 1 - max(idm, idm1)
   jm_hi = mdc + max(idm, idm1)
   do id = jm_lo, jm_hi
      !$omp simd
      do k = 1, n_is
         um(k, id + id_shift) = wism * ue(k_off + k + ism1, id) + &
            wism1 * ue(k_off + k + ism, id)
      end do
   end do

   do id = 1, mdc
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

   do j = 1, mdc
      !$omp simd
      do i = 1, msc
         sp1(i, j) = wisp * sa1(i - isp1, j) + wisp1 * sa1(i - isp, j)
         sp2(i, j) = wisp * sa2(i - isp1, j) + wisp1 * sa2(i - isp, j)
         sm1(i, j) = wism * sa1(i - ism1, j) + wism1 * sa1(i - ism, j)
         sm2(i, j) = wism * sa2(i - ism1, j) + wism1 * sa2(i - ism, j)
      end do
   end do

   !$omp simd
   do i = 1, msc
      inv_sigpi(i) = 1. / (spcsig(i) * jacobi)
   end do

   do j = 1, mdc
      j_mp1 = modulo(j - idp1 - 1, mdc) + 1
      j_mp  = modulo(j - idp  - 1, mdc) + 1
      j_pp1 = modulo(j + idp1 - 1, mdc) + 1
      j_pp  = modulo(j + idp  - 1, mdc) + 1
      j_pm1 = modulo(j + idm1 - 1, mdc) + 1
      j_pm  = modulo(j + idm  - 1, mdc) + 1
      j_mm1 = modulo(j - idm1 - 1, mdc) + 1
      j_mm  = modulo(j - idm  - 1, mdc) + 1
      !$omp simd
      do i = 1, msc
         sfnl(i, j) = -2. * (sa1(i, j) + sa2(i, j)) &
            + widp  * (sp1(i, j_mp1) + sp2(i, j_pp1)) &
            + widp1 * (sp1(i, j_mp ) + sp2(i, j_pp )) &
            + widm  * (sm1(i, j_pm1) + sm2(i, j_mm1)) &
            + widm1 * (sm1(i, j_pm ) + sm2(i, j_mm ))
      end do
   end do

!     4x4 tiled transpose into MEMNL4(J, I, IGP) with unit-stride writes.
   do i = 1, msc - 3, 4
      inv_si = inv_sigpi(i)
      do j = 1, mdc - 3, 4
         memnl4(j,     i,     igp) = sfnl(i,     j    ) * inv_si
         memnl4(j + 1, i,     igp) = sfnl(i,     j + 1) * inv_si
         memnl4(j + 2, i,     igp) = sfnl(i,     j + 2) * inv_si
         memnl4(j + 3, i,     igp) = sfnl(i,     j + 3) * inv_si
         memnl4(j,     i + 1, igp) = sfnl(i + 1, j    ) * inv_sigpi(i + 1)
         memnl4(j + 1, i + 1, igp) = sfnl(i + 1, j + 1) * inv_sigpi(i + 1)
         memnl4(j + 2, i + 1, igp) = sfnl(i + 1, j + 2) * inv_sigpi(i + 1)
         memnl4(j + 3, i + 1, igp) = sfnl(i + 1, j + 3) * inv_sigpi(i + 1)
         memnl4(j,     i + 2, igp) = sfnl(i + 2, j    ) * inv_sigpi(i + 2)
         memnl4(j + 1, i + 2, igp) = sfnl(i + 2, j + 1) * inv_sigpi(i + 2)
         memnl4(j + 2, i + 2, igp) = sfnl(i + 2, j + 2) * inv_sigpi(i + 2)
         memnl4(j + 3, i + 2, igp) = sfnl(i + 2, j + 3) * inv_sigpi(i + 2)
         memnl4(j,     i + 3, igp) = sfnl(i + 3, j    ) * inv_sigpi(i + 3)
         memnl4(j + 1, i + 3, igp) = sfnl(i + 3, j + 1) * inv_sigpi(i + 3)
         memnl4(j + 2, i + 3, igp) = sfnl(i + 3, j + 2) * inv_sigpi(i + 3)
         memnl4(j + 3, i + 3, igp) = sfnl(i + 3, j + 3) * inv_sigpi(i + 3)
      end do
      do j = 4 * (mdc / 4) + 1, mdc
         memnl4(j, i,     igp) = sfnl(i,     j) * inv_si
         memnl4(j, i + 1, igp) = sfnl(i + 1, j) * inv_sigpi(i + 1)
         memnl4(j, i + 2, igp) = sfnl(i + 2, j) * inv_sigpi(i + 2)
         memnl4(j, i + 3, igp) = sfnl(i + 3, j) * inv_sigpi(i + 3)
      end do
   end do
   do i = 4 * (msc / 4) + 1, msc
      inv_si = inv_sigpi(i)
      do j = 1, mdc
         memnl4(j, i, igp) = sfnl(i, j) * inv_si
      end do
   end do
