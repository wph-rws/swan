!     Shared body of strsd_cached_same_range_avx2 and
!     strsd_cached_same_range_sse2.
!     Compiled twice from this single source: once with baseline SSE2
!     (swan_sse2_kernels.f90) and once with 256-bit AVX2 without FMA
!     (swan_avx2_kernels.f90).
   integer, intent(in) :: mdc, msc, mcgrd, nd, is_max, nseg, idfirst(2), idlast(2)
   integer, intent(in) :: ksx, ksy, st_kc1, iidm, iidp, kspher
   logical, intent(in) :: full_sect
   real, intent(in) :: rdx1_h, rdx2_h, rdy1_h, rdy2_h, pn1, pn2, pnh, tanr
   real, intent(in) :: ecos_loc(0:nd + 1), esin_loc(0:nd + 1)
   real, intent(in) :: swp_refr(3, msc, mcgrd), prop_cgo(msc, mcgrd), ac2(mdc, msc, mcgrd)
   real, intent(inout) :: imatla(mdc, msc), imatda(mdc, msc), imatua(mdc, msc), imatra(mdc, msc)

   integer :: is, is0, is1, ib, k, iseg, len_seg, id, off
   real :: dxi, deta, rc, rx, ry, cg_tanr, c1, c2
   real :: f1_2d(0:31, 4), f2_2d(0:31, 4)
   logical :: pos, neg

!  Strip-tiled 4-frequency two-pass path for nd <= 31 (covers up to MDC = 120
!  per quadrant). Total stack is 1.0 KB (< 4 KB Windows stack-probe limit),
!  c1/c2 are read directly from read-only ecos_loc/esin_loc with exact
!  upstream rounding, and Pass 2 reads f1_2d/f2_2d after 4 frequencies of
!  stores have retired, avoiding 4-byte-shifted store-to-load forwarding stalls.
   if (nd .le. 31) then
      do is0 = 1, is_max, 4
         is1 = min(is_max, is0 + 3)
         if (kspher .gt. 0) then
            do is = is0, is1
               ib = is - is0 + 1
               dxi  = merge(swp_refr(1, is, st_kc1), -swp_refr(1, is, st_kc1), ksx .lt. 0)
               deta = merge(swp_refr(2, is, st_kc1), -swp_refr(2, is, st_kc1), ksy .lt. 0)
               rc   = swp_refr(3, is, st_kc1)
               rx   = rdx1_h * dxi + rdx2_h * deta
               ry   = rdy1_h * dxi + rdy2_h * deta
               cg_tanr = prop_cgo(is, st_kc1) * tanr
               !$omp simd private(c1, c2, pos, neg)
               do k = 0, nd
                  c1 = rc * (esin_loc(k)     * rx - ecos_loc(k)     * ry) - cg_tanr * ecos_loc(k)
                  c2 = rc * (esin_loc(k + 1) * rx - ecos_loc(k + 1) * ry) - cg_tanr * ecos_loc(k + 1)
                  pos = min(c1, c2) .gt. 1.e-8
                  neg = max(c1, c2) .lt. -1.e-8
                  f1_2d(k, ib) = merge(pn2, merge(pn1, pnh, neg), pos) * c1
                  f2_2d(k, ib) = merge(pn1, merge(pn2, pnh, neg), pos) * c2
               end do
            end do
         else
            do is = is0, is1
               ib = is - is0 + 1
               dxi  = merge(swp_refr(1, is, st_kc1), -swp_refr(1, is, st_kc1), ksx .lt. 0)
               deta = merge(swp_refr(2, is, st_kc1), -swp_refr(2, is, st_kc1), ksy .lt. 0)
               rc   = swp_refr(3, is, st_kc1)
               rx   = rdx1_h * dxi + rdx2_h * deta
               ry   = rdy1_h * dxi + rdy2_h * deta
               !$omp simd private(c1, c2, pos, neg)
               do k = 0, nd
                  c1 = rc * (esin_loc(k)     * rx - ecos_loc(k)     * ry)
                  c2 = rc * (esin_loc(k + 1) * rx - ecos_loc(k + 1) * ry)
                  pos = min(c1, c2) .gt. 1.e-8
                  neg = max(c1, c2) .lt. -1.e-8
                  f1_2d(k, ib) = merge(pn2, merge(pn1, pnh, neg), pos) * c1
                  f2_2d(k, ib) = merge(pn1, merge(pn2, pnh, neg), pos) * c2
               end do
            end do
         end if

         do is = is0, is1
            ib = is - is0 + 1
            off = 0
            do iseg = 1, nseg
               len_seg = idlast(iseg) - idfirst(iseg) + 1
               id = idfirst(iseg) - 1
               !$omp simd
               do k = 1, len_seg
                  imatla(id + k, is) = -f1_2d(off + k - 1, ib)
                  imatua(id + k, is) =  f2_2d(off + k, ib)
                  imatda(id + k, is) = imatda(id + k, is) + (-f2_2d(off + k - 1, ib)) + f1_2d(off + k, ib)
               end do
               off = off + len_seg
            end do

            if (.not. full_sect) then
               imatla(idfirst(1), is) = 0.
               imatua(idlast(nseg), is) = 0.
               imatra(idfirst(1), is) = imatra(idfirst(1), is) + f1_2d(0, ib) * ac2(iidm, is, st_kc1)
               imatra(idlast(nseg), is) = imatra(idlast(nseg), is) - f2_2d(nd, ib) * ac2(iidp, is, st_kc1)
            end if
         end do
      end do
      return
   end if

   block
      real :: f1(0:nd), f2(0:nd)
      do is = 1, is_max
         dxi  = merge(swp_refr(1, is, st_kc1), -swp_refr(1, is, st_kc1), ksx .lt. 0)
         deta = merge(swp_refr(2, is, st_kc1), -swp_refr(2, is, st_kc1), ksy .lt. 0)
         rc   = swp_refr(3, is, st_kc1)
         rx   = rdx1_h * dxi + rdx2_h * deta
         ry   = rdy1_h * dxi + rdy2_h * deta

         if (kspher .gt. 0) then
            cg_tanr = prop_cgo(is, st_kc1) * tanr
            !$omp simd private(c1, c2, pos, neg)
            do k = 0, nd
               c1 = rc * (esin_loc(k)     * rx - ecos_loc(k)     * ry) - cg_tanr * ecos_loc(k)
               c2 = rc * (esin_loc(k + 1) * rx - ecos_loc(k + 1) * ry) - cg_tanr * ecos_loc(k + 1)
               pos = min(c1, c2) .gt. 1.e-8
               neg = max(c1, c2) .lt. -1.e-8
               f1(k) = merge(pn2, merge(pn1, pnh, neg), pos) * c1
               f2(k) = merge(pn1, merge(pn2, pnh, neg), pos) * c2
            end do
         else
            !$omp simd private(c1, c2, pos, neg)
            do k = 0, nd
               c1 = rc * (esin_loc(k)     * rx - ecos_loc(k)     * ry)
               c2 = rc * (esin_loc(k + 1) * rx - ecos_loc(k + 1) * ry)
               pos = min(c1, c2) .gt. 1.e-8
               neg = max(c1, c2) .lt. -1.e-8
               f1(k) = merge(pn2, merge(pn1, pnh, neg), pos) * c1
               f2(k) = merge(pn1, merge(pn2, pnh, neg), pos) * c2
            end do
         end if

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
   end block
