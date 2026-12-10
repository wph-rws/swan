!     Shared body of sandl_cart_no_cur_avx2 and sandl_cart_no_cur_sse2.
!     Compiled twice from this single source: once with baseline SSE2
!     (swan_sse2_kernels.f90) and once with 256-bit AVX2 without FMA
!     (swan_avx2_kernels.f90).
   integer, intent(in) :: mdc, msc, mcgrd, isstop, nseg, seg_lo(2), seg_hi(2)
   integer, intent(in) :: ind1, ind2, ind3, ind4, ind5, ind6, ind7, ind8, ind9
   real, intent(in) :: rdtim_s
   real, intent(in) :: cgo_cur(msc, mcgrd), cgo_old(msc, mcgrd)
   real, intent(in) :: ex1(mdc), ex2(mdc), e12(mdc)
   real, intent(in) :: ac1(mdc, msc, mcgrd), ac2(mdc, msc, mcgrd), ac_self(mdc, msc, mcgrd)
   real, intent(inout) :: imatra(mdc, msc), imatda(mdc, msc)

   integer :: is, iseg, id
   real :: c1, c2_e, c3_e, c6_e, c7_e, c8_e, c9_e, o2_e, o3_e, o4_e, o5_e
   real :: fx1_a, fx2_a, fxy1, fxy2

   do is = 1, isstop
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
      do iseg = 1, nseg
         !$omp simd private(fx1_a, fx2_a, fxy1, fxy2)
         do id = seg_lo(iseg), seg_hi(iseg)
            fx1_a = c2_e * ac2(id, is, ind2) - c6_e * ac2(id, is, ind6) + c8_e * ac2(id, is, ind8) &
               + o2_e * ac1(id, is, ind2) - o5_e * ac1(id, is, ind5)
            fx2_a = c3_e * ac2(id, is, ind3) - c7_e * ac2(id, is, ind7) + c9_e * ac2(id, is, ind9) &
               + o3_e * ac1(id, is, ind3) - o4_e * ac1(id, is, ind4)
            fxy1 = c1 * e12(id)
            fxy2 = fx1_a * ex1(id) + fx2_a * ex2(id)
            imatra(id, is) = (imatra(id, is) + fxy2) + ac_self(id, is, ind1) * rdtim_s
            imatda(id, is) = (imatda(id, is) + fxy1) + rdtim_s
         end do
      end do
   end do
