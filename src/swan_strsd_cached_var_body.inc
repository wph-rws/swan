!     Shared body of strsd_cached_var_avx2 and strsd_cached_var_sse2.
!     Compiled twice from this single source: once with baseline SSE2
!     (swan_sse2_kernels.f90) and once with 256-bit AVX2 without FMA
!     (swan_avx2_kernels.f90).
   integer, intent(in) :: mdc, msc, mcgrd, is_max
   integer, intent(in) :: idcmin(msc), idcmax(msc)
   integer, intent(in) :: ksx, ksy, st_kc1, kspher
   logical, intent(in) :: do_shear, use_cur_cad
   real, intent(in) :: rdx1_h, rdx2_h, rdy1_h, rdy2_h, pn1, pn2, pnh, tanr
   real, intent(in) :: ecos(mdc), esin(mdc)
   real, intent(in) :: cura_full(mdc), curb_full(mdc), curc_full(mdc), curs_full(mdc)
   real, intent(in) :: swp_refr(3, msc, mcgrd), prop_cgo(msc, mcgrd), ac2(mdc, msc, mcgrd)
   real, intent(inout) :: imatla(mdc, msc), imatda(mdc, msc), imatua(mdc, msc), imatra(mdc, msc)

   integer :: is, dlo, dhi, lo, hi, prev_dlo, prev_dhi, nd, nseg, iseg, len_seg, id, off, k
   integer :: idfirst(2), idlast(2), iidm, iidp
   logical :: full_sect, pos, neg
   real :: dxi, deta, rc, rx, ry, cg_tanr, c1, c2
   real :: ecos_loc(0:73), esin_loc(0:73)
   real :: cura_loc(0:73), curb_loc(0:73), curc_loc(0:73), curs_loc(0:73)
   real :: f1(0:73), f2(0:73)

   prev_dlo = 99999
   prev_dhi = -99999
   nd = 0; nseg = 0; idfirst = 1; idlast = 0; iidm = 1; iidp = 1; full_sect = .false.

   do is = 1, is_max
      dlo = idcmin(is)
      dhi = idcmax(is)
      if (dlo .gt. dhi) cycle
      if (dlo .ne. prev_dlo .or. dhi .ne. prev_dhi) then
         nd = dhi - dlo + 1
         full_sect = (nd .eq. mdc)
         if (nd .ge. mdc) then
            nseg = 1; idfirst(1) = 1; idlast(1) = mdc
         else if (dlo .ge. 1 .and. dhi .le. mdc) then
            nseg = 1; idfirst(1) = dlo; idlast(1) = dhi
         else
            lo = dlo
            if (lo .lt. 1 .or. lo .gt. mdc) lo = modulo(dlo - 1, mdc) + 1
            hi = dhi
            if (hi .lt. 1 .or. hi .gt. mdc) hi = modulo(dhi - 1, mdc) + 1
            if (lo .le. hi) then
               nseg = 1; idfirst(1) = lo; idlast(1) = hi
            else
               nseg = 2; idfirst(1) = lo; idlast(1) = mdc
               idfirst(2) = 1; idlast(2) = hi
            end if
         end if
         iidm = idfirst(1) - 1
         if (iidm .lt. 1) iidm = mdc
         iidp = idlast(nseg) + 1
         if (iidp .gt. mdc) iidp = 1

         ecos_loc(0) = ecos(iidm)
         esin_loc(0) = esin(iidm)
         off = 0
         do iseg = 1, nseg
            len_seg = idlast(iseg) - idfirst(iseg) + 1
            ecos_loc(off + 1:off + len_seg) = ecos(idfirst(iseg):idlast(iseg))
            esin_loc(off + 1:off + len_seg) = esin(idfirst(iseg):idlast(iseg))
            off = off + len_seg
         end do
         ecos_loc(nd + 1) = ecos(iidp)
         esin_loc(nd + 1) = esin(iidp)

         if (do_shear) then
            cura_loc(0) = cura_full(iidm)
            curb_loc(0) = curb_full(iidm)
            curc_loc(0) = curc_full(iidm)
            off = 0
            do iseg = 1, nseg
               len_seg = idlast(iseg) - idfirst(iseg) + 1
               cura_loc(off + 1:off + len_seg) = cura_full(idfirst(iseg):idlast(iseg))
               curb_loc(off + 1:off + len_seg) = curb_full(idfirst(iseg):idlast(iseg))
               curc_loc(off + 1:off + len_seg) = curc_full(idfirst(iseg):idlast(iseg))
               off = off + len_seg
            end do
            cura_loc(nd + 1) = cura_full(iidp)
            curb_loc(nd + 1) = curb_full(iidp)
            curc_loc(nd + 1) = curc_full(iidp)
         end if
         if (use_cur_cad) then
            curs_loc(0) = curs_full(iidm)
            off = 0
            do iseg = 1, nseg
               len_seg = idlast(iseg) - idfirst(iseg) + 1
               curs_loc(off + 1:off + len_seg) = curs_full(idfirst(iseg):idlast(iseg))
               off = off + len_seg
            end do
            curs_loc(nd + 1) = curs_full(iidp)
         end if
         prev_dlo = dlo
         prev_dhi = dhi
      end if

      dxi  = merge(swp_refr(1, is, st_kc1), -swp_refr(1, is, st_kc1), ksx .lt. 0)
      deta = merge(swp_refr(2, is, st_kc1), -swp_refr(2, is, st_kc1), ksy .lt. 0)
      rc   = swp_refr(3, is, st_kc1)
      rx   = rdx1_h * dxi + rdx2_h * deta
      ry   = rdy1_h * dxi + rdy2_h * deta

      if (kspher .gt. 0) then
         cg_tanr = prop_cgo(is, st_kc1)
         if (do_shear) then
            !$omp simd private(c1, c2, pos, neg)
            do k = 0, nd
               c1 = rc * (esin_loc(k) * rx - ecos_loc(k) * ry) + &
                  cura_loc(k) + curb_loc(k) - curc_loc(k) - &
                  (cg_tanr + curs_loc(k)) * (ecos_loc(k) * tanr)
               c2 = rc * (esin_loc(k + 1) * rx - ecos_loc(k + 1) * ry) + &
                  cura_loc(k + 1) + curb_loc(k + 1) - curc_loc(k + 1) - &
                  (cg_tanr + curs_loc(k + 1)) * (ecos_loc(k + 1) * tanr)
               pos = min(c1, c2) .gt. 1.e-8
               neg = max(c1, c2) .lt. -1.e-8
               f1(k) = merge(pn2, merge(pn1, pnh, neg), pos) * c1
               f2(k) = merge(pn1, merge(pn2, pnh, neg), pos) * c2
            end do
         else if (use_cur_cad) then
            !$omp simd private(c1, c2, pos, neg)
            do k = 0, nd
               c1 = rc * (esin_loc(k) * rx - ecos_loc(k) * ry) - &
                  (cg_tanr + curs_loc(k)) * (ecos_loc(k) * tanr)
               c2 = rc * (esin_loc(k + 1) * rx - ecos_loc(k + 1) * ry) - &
                  (cg_tanr + curs_loc(k + 1)) * (ecos_loc(k + 1) * tanr)
               pos = min(c1, c2) .gt. 1.e-8
               neg = max(c1, c2) .lt. -1.e-8
               f1(k) = merge(pn2, merge(pn1, pnh, neg), pos) * c1
               f2(k) = merge(pn1, merge(pn2, pnh, neg), pos) * c2
            end do
         else
            cg_tanr = cg_tanr * tanr
            !$omp simd private(c1, c2, pos, neg)
            do k = 0, nd
               c1 = rc * (esin_loc(k) * rx - ecos_loc(k) * ry) - cg_tanr * ecos_loc(k)
               c2 = rc * (esin_loc(k + 1) * rx - ecos_loc(k + 1) * ry) - cg_tanr * ecos_loc(k + 1)
               pos = min(c1, c2) .gt. 1.e-8
               neg = max(c1, c2) .lt. -1.e-8
               f1(k) = merge(pn2, merge(pn1, pnh, neg), pos) * c1
               f2(k) = merge(pn1, merge(pn2, pnh, neg), pos) * c2
            end do
         end if
      else if (do_shear) then
         !$omp simd private(c1, c2, pos, neg)
         do k = 0, nd
            c1 = rc * (esin_loc(k) * rx - ecos_loc(k) * ry) + &
               cura_loc(k) + curb_loc(k) - curc_loc(k)
            c2 = rc * (esin_loc(k + 1) * rx - ecos_loc(k + 1) * ry) + &
               cura_loc(k + 1) + curb_loc(k + 1) - curc_loc(k + 1)
            pos = min(c1, c2) .gt. 1.e-8
            neg = max(c1, c2) .lt. -1.e-8
            f1(k) = merge(pn2, merge(pn1, pnh, neg), pos) * c1
            f2(k) = merge(pn1, merge(pn2, pnh, neg), pos) * c2
         end do
      else
         !$omp simd private(c1, c2, pos, neg)
         do k = 0, nd
            c1 = rc * (esin_loc(k) * rx - ecos_loc(k) * ry)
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
