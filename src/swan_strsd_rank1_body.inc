!     Shared body of strsd_rank1_avx2 and strsd_rank1_sse2.
!     Compiled twice from this single source: once with baseline SSE2
!     (swan_sse2_kernels.f90) and once with 256-bit AVX2 without FMA
!     (swan_avx2_kernels.f90).
   integer, intent(in) :: mdc, msc, mcgrd, nd, is_max, isstop, nseg, idfirst(2), idlast(2)
   integer, intent(in) :: st_kc1, iidm, iidp
   logical, intent(in) :: full_sect, zero_high
   real, intent(in) :: pn1, pn2, pnh
   real, intent(in) :: ecos_loc(0:nd + 1), esin_loc(0:nd + 1), rx(msc), ry(msc)
   real, intent(in) :: ac2(mdc, msc, mcgrd)
   real, intent(inout) :: imatla(mdc, msc), imatda(mdc, msc), imatua(mdc, msc), imatra(mdc, msc)

   integer :: is, k, iseg, len_seg, id, off
   real :: rxi, ryi, c1, c2
   real :: c_loc(0:257), f1(0:257), f2(0:257)
   logical :: pos, neg

   if (is_max .gt. 0) then
      do is = 1, is_max
         rxi = rx(is)
         ryi = ry(is)

         !$omp simd
         do k = 0, nd + 1
            c_loc(k) = esin_loc(k) * rxi - ecos_loc(k) * ryi
         end do

         !$omp simd private(c1, c2, pos, neg)
         do k = 0, nd
            c1 = c_loc(k)
            c2 = c_loc(k + 1)
            pos = min(c1, c2) .gt. 1.e-8
            neg = max(c1, c2) .lt. -1.e-8
            f1(k) = merge(pn2, merge(pn1, pnh, neg), pos) * c1
            f2(k) = merge(pn1, merge(pn2, pnh, neg), pos) * c2
         end do

         off = 0
         do iseg = 1, nseg
            len_seg = idlast(iseg) - idfirst(iseg) + 1
            id = idfirst(iseg) - 1
            !$omp simd
            do k = 1, len_seg
               imatla(id + k, is) = -f1(off + k - 1)
               imatua(id + k, is) =  f2(off + k)
               imatda(id + k, is) = imatda(id + k, is) + (-f2(off + k - 1)) + f1(off + k)
            end do
            off = off + len_seg
         end do

         if (.not. full_sect) then
            imatla(idfirst(1), is) = 0.
            imatua(idlast(nseg), is) = 0.
            imatra(idfirst(1), is) = imatra(idfirst(1), is) + f1(0) * ac2(iidm, is, st_kc1)
            imatra(idlast(nseg), is) = imatra(idlast(nseg), is) - f2(nd) * ac2(iidp, is, st_kc1)
         end if
      end do
   end if

   if (zero_high .and. is_max .lt. isstop) then
      do is = max(1, is_max + 1), isstop
         do iseg = 1, nseg
            !$omp simd
            do id = idfirst(iseg), idlast(iseg)
               imatla(id, is) = 0.
               imatua(id, is) = 0.
            end do
         end do
      end do
   end if
