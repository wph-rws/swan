!     Shared body of sandl_cart_cur_avx2 and sandl_cart_cur_sse2.
!     Compiled twice from this single source: once with baseline SSE2
!     (swan_sse2_kernels.f90) and once with 256-bit AVX2 without FMA
!     (swan_avx2_kernels.f90).
   integer, intent(in) :: mdc, msc, mcgrd, isstop
   logical, intent(in) :: use_same_seg
   integer, intent(in) :: nseg_in, seg_lo_in(2), seg_hi_in(2)
   integer, intent(in) :: idcmin(msc), idcmax(msc)
   integer, intent(in) :: ind1, ind2, ind3, ind4, ind5, ind6, ind7, ind8, ind9
   real, intent(in) :: rdtim_s
   real, intent(in) :: u1_p, u2_p, u3_p, u6_p, u7_p, u8_p, u9_p
   real, intent(in) :: vo2_p, vo3_p, vo4_p, vo5_p
   real, intent(in) :: cgo_cur(msc, mcgrd), cgo_old(msc, mcgrd)
   real, intent(in) :: ex1(mdc), ex2(mdc), e12(mdc)
   real, intent(in) :: ac1(mdc, msc, mcgrd), ac2(mdc, msc, mcgrd), ac_self(mdc, msc, mcgrd)
   real, intent(inout) :: imatra(mdc, msc), imatda(mdc, msc)

   integer :: is, iseg, id, nseg_is, seg_lo_is(2), seg_hi_is(2)
   integer :: prev_dlo, prev_dhi, dlo_is, dhi_is
   real :: c1, c2_e, c3_e, c6_e, c7_e, c8_e, c9_e, o2_e, o3_e, o4_e, o5_e
   real :: t2, t6, t8, s2, s5, t3, t7, t9, s3, s4
   real :: fx1_a, fx2_a, fu_a, fxy1, fxy2
   real :: tmp_fxy2(256)

   nseg_is = 0
   seg_lo_is = 1
   seg_hi_is = 0
   if (use_same_seg) then
      nseg_is = nseg_in
      seg_lo_is(1:nseg_in) = seg_lo_in(1:nseg_in)
      seg_hi_is(1:nseg_in) = seg_hi_in(1:nseg_in)
   end if
   prev_dlo = 99999
   prev_dhi = -99999

   do is = 1, isstop
      if (.not. use_same_seg) then
         dlo_is = idcmin(is)
         dhi_is = idcmax(is)
         if (dlo_is .gt. dhi_is) cycle
         if (dlo_is .ne. prev_dlo .or. dhi_is .ne. prev_dhi) then
            if (dhi_is - dlo_is + 1 .ge. mdc) then
               nseg_is = 1; seg_lo_is(1) = 1; seg_hi_is(1) = mdc
            else if (dlo_is .ge. 1 .and. dhi_is .le. mdc) then
               nseg_is = 1; seg_lo_is(1) = dlo_is; seg_hi_is(1) = dhi_is
            else if (dlo_is .lt. 1) then
               nseg_is = 2; seg_lo_is(1) = dlo_is + mdc; seg_hi_is(1) = mdc
               seg_lo_is(2) = 1; seg_hi_is(2) = dhi_is
            else
               nseg_is = 2; seg_lo_is(1) = dlo_is; seg_hi_is(1) = mdc
               seg_lo_is(2) = 1; seg_hi_is(2) = dhi_is - mdc
            end if
            prev_dlo = dlo_is
            prev_dhi = dhi_is
         end if
      end if

      c1   = cgo_cur(is, ind1)
      c2_e = 1.25 * cgo_cur(is, ind2)
      c3_e = 1.25 * cgo_cur(is, ind3)
      c6_e = 0.5  * cgo_cur(is, ind6)
      c7_e = 0.5  * cgo_cur(is, ind7)
      c8_e = 0.08333 * cgo_cur(is, ind8)
      c9_e = 0.08333 * cgo_cur(is, ind9)
      o2_e = 0.25 * cgo_old(is, ind2)
      o3_e = 0.25 * cgo_old(is, ind3)
      o4_e = 0.25 * cgo_old(is, ind4)
      o5_e = 0.25 * cgo_old(is, ind5)

      do iseg = 1, nseg_is
         !$omp simd private(t2, t6, t8, s2, s5, fx1_a, fu_a)
         do id = seg_lo_is(iseg), seg_hi_is(iseg)
            t2 = ac2(id, is, ind2)
            t6 = ac2(id, is, ind6)
            t8 = ac2(id, is, ind8)
            s2 = ac1(id, is, ind2)
            s5 = ac1(id, is, ind5)
            fx1_a = c2_e * t2 - c6_e * t6 + c8_e * t8 + o2_e * s2 - o5_e * s5
            fu_a  = u2_p * t2 - u6_p * t6 + u8_p * t8 + vo2_p * s2 - vo5_p * s5
            tmp_fxy2(id) = fx1_a * ex1(id) + fu_a
         end do
         !$omp simd private(t3, t7, t9, s3, s4, fx2_a, fu_a, fxy2)
         do id = seg_lo_is(iseg), seg_hi_is(iseg)
            t3 = ac2(id, is, ind3)
            t7 = ac2(id, is, ind7)
            t9 = ac2(id, is, ind9)
            s3 = ac1(id, is, ind3)
            s4 = ac1(id, is, ind4)
            fx2_a = c3_e * t3 - c7_e * t7 + c9_e * t9 + o3_e * s3 - o4_e * s4
            fu_a  = u3_p * t3 - u7_p * t7 + u9_p * t9 + vo3_p * s3 - vo4_p * s4
            fxy2  = tmp_fxy2(id) + (fx2_a * ex2(id) + fu_a)
            imatra(id, is) = (imatra(id, is) + fxy2) + ac_self(id, is, ind1) * rdtim_s
         end do
         !$omp simd private(fxy1)
         do id = seg_lo_is(iseg), seg_hi_is(iseg)
            fxy1 = c1 * e12(id) + u1_p
            imatda(id, is) = (imatda(id, is) + fxy1) + rdtim_s
         end do
      end do
   end do
