!     Shared body of swlta_fast_avx2 and swlta_fast_sse2.
!     Compiled twice from this single source: once with baseline SSE2
!     (swan_sse2_kernels.f90) and once with 256-bit AVX2 without FMA
!     (swan_avx2_kernels.f90).
   integer, intent(in) :: mdc, msc, mcgrd, n_scale, igp, isstop, ismax
   integer, intent(in) :: iddlow, iddtop, idw, first_full
   logical, intent(in) :: fulcir, same_range, do_budget, do_third, lta_conserve
   integer, intent(in) :: nseg_in, idfirst_in(2), idlast_in(2)
   integer, intent(in) :: idcmin(msc), idcmax(msc)
   integer, intent(in) :: ism(3, 2), ism1(3, 2), isp(3), isp1(3), ish, ish1
   real, intent(in) :: wism(3, 2), wism1(3, 2), wisp(3), wisp1(3), wish, wish1
   real, intent(in) :: pi_val, ddir, sinbph
   real, intent(in) :: spcsig(msc), cgo1(msc), tri_s1(n_scale), tri_s2(n_scale)
   real, intent(in) :: ac2(mdc, msc, mcgrd)
   real, intent(inout) :: imatra(mdc, msc), imatda(mdc, msc)
   real, intent(inout) :: redc0(mdc, msc), redc1(mdc, msc)
   integer, intent(in) :: sa_ld
   real, intent(inout) :: sa_l(sa_ld, mdc), sa3_l(sa_ld, mdc)

   real :: e_l(64), ed_l(64)
   real :: e0, ed0, em, edm, epm, edpm, ft, ee1, ee2, ee3
   real :: sigpi, cg, stri, str_g, str_l, den_s, s_ac
   integer :: ns2, ns3, is, ii, id, id1, id2, iddum, idd, band, first, last
   integer :: nseg_l, iseg_l, idfirst_l(2), idlast_l(2), dlo, dhi, id_s

   ns2 = msc + isp1(2)
   ns3 = msc + isp1(3)
   cg = 1.

   if (idw .eq. -1) then
      do is = 1, msc
         s_ac = 0.
         !$omp simd reduction(+:s_ac)
         do id = 1, mdc
            s_ac = s_ac + ac2(id, is, igp)
         end do
         ed_l(is) = s_ac * 2. * pi_val * spcsig(is) * ddir
      end do
   end if

   do ii = iddlow, iddtop
      id = mod(ii - 1 + mdc, mdc) + 1
      !$omp simd
      do is = 1, msc
         e_l(is) = ac2(id, is, igp) * 2. * pi_val * spcsig(is)
      end do
      if (idw .ne. -1) then
         id1 = ii - idw
         id2 = ii + idw
         if (.not. fulcir) then
            id1 = max(id1, 1)
            id2 = min(id2, mdc)
         end if
         ed_l(1:msc) = 0.
         do iddum = id1, id2
            idd = mod(iddum - 1 + mdc, mdc) + 1
            !$omp simd
            do is = 1, msc
               ed_l(is) = ed_l(is) + ac2(idd, is, igp)
            end do
         end do
         !$omp simd
         do is = 1, msc
            ed_l(is) = ed_l(is) * 2. * pi_val * spcsig(is)
         end do
         if (idw .ne. 0) then
            !$omp simd
            do is = 1, msc
               ed_l(is) = ed_l(is) * ddir
            end do
         end if
      end if

      if (ismax .lt. ns2) sa_l(ismax + 1:ns2, id) = 0.
      if (do_third .and. ismax .lt. ns3) sa3_l(ismax + 1:ns3, id) = 0.

      if (.not. do_third) then
         do band = 1, 2
            if (band .eq. 1) then
               first = 1
               last = min(ismax, first_full - 1)
            else
               first = first_full
               last = ismax
            end if
            !$omp simd private(e0, ed0, em, edm, ft)
            do is = first, last
               e0 = e_l(is)
               ed0 = ed_l(is)
               if (band .eq. 2 .or. is .gt. -ism1(2, 1)) then
                  em = wism(2, 1) * e_l(is + ism1(2, 1)) + wism1(2, 1) * e_l(is + ism(2, 1))
                  edm = wism(2, 1) * ed_l(is + ism1(2, 1)) + wism1(2, 1) * ed_l(is + ism(2, 1))
               else
                  em = 0.
                  edm = 0.
               end if
               ft = tri_s1(is) * sinbph
               sa_l(is, id) = max(0., ft * (edm * (em - e0) - ed0 * em))
            end do
         end do
      else
         do band = 1, 2
            if (band .eq. 1) then
               first = 1
               last = min(ismax, first_full - 1)
            else
               first = first_full
               last = ismax
            end if
            !$omp simd private(e0, ed0, em, edm, epm, edpm, ft, ee1, ee2, ee3)
            do is = first, last
               e0 = e_l(is)
               ed0 = ed_l(is)
               if (band .eq. 2 .or. is .gt. -ism1(2, 1)) then
                  em = wism(2, 1) * e_l(is + ism1(2, 1)) + wism1(2, 1) * e_l(is + ism(2, 1))
                  edm = wism(2, 1) * ed_l(is + ism1(2, 1)) + wism1(2, 1) * ed_l(is + ism(2, 1))
               else
                  em = 0.
                  edm = 0.
               end if
               ft = tri_s1(is) * sinbph
               sa_l(is, id) = max(0., ft * (edm * (em - e0) - ed0 * em))
               if (band .eq. 2 .or. is .gt. -ism1(3, 1)) then
                  epm = wism(3, 1) * e_l(is + ism1(3, 1)) + wism1(3, 1) * e_l(is + ism(3, 1))
                  edpm = wism(3, 1) * ed_l(is + ism1(3, 1)) + wism1(3, 1) * ed_l(is + ism(3, 1))
               else
                  epm = 0.
                  edpm = 0.
               end if
               if (band .eq. 2 .or. is .gt. -ism1(3, 2)) then
                  em = wism(3, 2) * e_l(is + ism1(3, 2)) + wism1(3, 2) * e_l(is + ism(3, 2))
                  edm = wism(3, 2) * ed_l(is + ism1(3, 2)) + wism1(3, 2) * ed_l(is + ism(3, 2))
               else
                  em = 0.
                  edm = 0.
               end if
               ee1 = 0.5 * (em * edpm + edm * epm)
               ee2 = 0.5 * (e0 * edpm + ed0 * epm)
               ee3 = 0.5 * (em * ed0 + edm * e0)
               ft = tri_s2(is) * sinbph
               sa3_l(is, id) = max(0., ft * (ee1 - ee2 - ee3))
            end do
         end do
      end if
   end do

   do is = 1, isstop
      sigpi = spcsig(is) * 2. * pi_val
      if (do_third) cg = cgo1(is)
      if (same_range) then
         nseg_l = nseg_in
         idfirst_l = idfirst_in
         idlast_l = idlast_in
      else
         dlo = idcmin(is)
         dhi = idcmax(is)
         if (dhi .lt. dlo) cycle
         if (dhi - dlo + 1 .ge. mdc) then
            nseg_l = 1; idfirst_l(1) = 1; idlast_l(1) = mdc
         else if (dlo .ge. 1 .and. dhi .le. mdc) then
            nseg_l = 1; idfirst_l(1) = dlo; idlast_l(1) = dhi
         else if (dlo .lt. 1) then
            nseg_l = 2; idfirst_l(1) = dlo + mdc; idlast_l(1) = mdc
            idfirst_l(2) = 1; idlast_l(2) = dhi
         else
            nseg_l = 2; idfirst_l(1) = dlo; idlast_l(1) = mdc
            idfirst_l(2) = 1; idlast_l(2) = dhi - mdc
         end if
      end if
      do iseg_l = 1, nseg_l
         !$omp simd private(stri, str_g, str_l, den_s)
         do id_s = idfirst_l(iseg_l), idlast_l(iseg_l)
            stri = sa_l(is, id_s) - 2. * (wisp(2) * sa_l(is + isp1(2), id_s) + &
               wisp1(2) * sa_l(is + isp(2), id_s))
            if (do_third) then
               if (lta_conserve) then
                  stri = stri + sa3_l(is, id_s) &
                     - (wisp(3) * sa3_l(is + isp1(3), id_s) + wisp1(3) * sa3_l(is + isp(3), id_s)) &
                     - (wish * sa3_l(is + ish1, id_s) + wish1 * sa3_l(is + ish, id_s))
               else
                  stri = stri + sa3_l(is, id_s) &
                     - 2. * (wisp(3) * sa3_l(is + isp1(3), id_s) + wisp1(3) * sa3_l(is + isp(3), id_s))
               end if
            end if
            stri = cg * stri
            den_s = max(1.e-18, ac2(id_s, is, igp) * sigpi)
            str_g = merge(stri / sigpi, 0., stri .gt. 0.)
            str_l = merge(0., stri / den_s, stri .gt. 0.)
            imatra(id_s, is) = imatra(id_s, is) + str_g
            imatda(id_s, is) = imatda(id_s, is) - str_l
            if (do_budget) then
               redc0(id_s, is) = redc0(id_s, is) + str_g
               redc1(id_s, is) = redc1(id_s, is) + str_l
            end if
         end do
      end do
   end do
