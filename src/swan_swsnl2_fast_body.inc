!     Shared body of swsnl2_fast_avx2 and swsnl2_fast_sse2.
!     Compiled twice from this single source: once with baseline SSE2
!     (swan_sse2_kernels.f90) and once with 256-bit AVX2 without FMA
!     (swan_avx2_kernels.f90).
   integer, intent(in) :: mdc, msc, mcgrd, igp, msc4mi, msc4ma, mdc4mi, mdc4ma
   integer, intent(in) :: j_lo, j_hi, iddlow, iddtop, idclow, idchgh, idhgh
   integer, intent(in) :: isclw, ischg_t, ishgh_t, isstop, n_is
   logical, intent(in) :: tight_range, percir, do_patankar, same_range
   integer, intent(in) :: j1_lo, j1_hi, j2_lo, j2_hi, j_both_lo, j_both_hi
   integer, intent(in) :: jp_lo, jp_hi, jm_lo, jm_hi, dp_max, dm_max
   integer, intent(in) :: isp, isp1, ism, ism1, idp, idp1, idm, idm1
   integer, intent(in) :: nseg, idfirst(2), idlast(2), idcmin(msc), idcmax(msc)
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
   integer :: jp_l, jp_h, jm_l, jm_h, iseg, dlo, dhi, prev_dlo, prev_dhi, nseg_i, lo_i(2), hi_i(2), lo_m, hi_m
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

   if (do_patankar .and. isstop .le. 64) then
      !$omp simd
      do i = 1, isstop
         sigpi_a(i) = spcsig(i) * jacobi
         inv_sigpi_a(i) = 1. / sigpi_a(i)
      end do
      if (same_range) then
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
      else
         prev_dlo = 99999
         prev_dhi = -99999
         nseg_i = 0
         lo_i = 1
         hi_i = 0
         do i = 1, isstop
            dlo = idcmin(i)
            dhi = idcmax(i)
            if (dhi .lt. dlo) cycle
            if (dlo .ne. prev_dlo .or. dhi .ne. prev_dhi) then
               prev_dlo = dlo
               prev_dhi = dhi
               if (dhi - dlo + 1 .ge. mdc) then
                  nseg_i = 1
                  lo_i(1) = 1
                  hi_i(1) = mdc
               else if (dlo .ge. 1 .and. dhi .le. mdc) then
                  nseg_i = 1
                  lo_i(1) = dlo
                  hi_i(1) = dhi
               else
                  lo_m = modulo(dlo - 1, mdc) + 1
                  hi_m = modulo(dhi - 1, mdc) + 1
                  if (lo_m .le. hi_m) then
                     nseg_i = 1
                     lo_i(1) = lo_m
                     hi_i(1) = hi_m
                  else
                     nseg_i = 2
                     lo_i(1) = lo_m
                     hi_i(1) = mdc
                     lo_i(2) = 1
                     hi_i(2) = hi_m
                  end if
               end if
            end if
            sigpi = sigpi_a(i)
            inv_sigpi = inv_sigpi_a(i)
            do iseg = 1, nseg_i
               !$omp simd private(sf_v, gain, loss)
               do id = lo_i(iseg), hi_i(iseg)
                  sf_v = sfnl(i, id)
                  gain = imatra(id, i) + sf_v * inv_sigpi
                  loss = imatda(id, i) - sf_v / max(1.e-18, ac2(id, i, igp) * sigpi)
                  imatra(id, i) = merge(gain, imatra(id, i), sf_v .gt. 0.)
                  imatda(id, i) = merge(imatda(id, i), loss, sf_v .gt. 0.)
               end do
            end do
         end do
      end if
   end if
