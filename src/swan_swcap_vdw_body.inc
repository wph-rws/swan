!     Shared body of swcap_vdw_avx2 and swcap_vdw_sse2.
!     Compiled twice from this single source: once with baseline SSE2
!     (swan_sse2_kernels.f90) and once with 256-bit AVX2 without FMA
!     (swan_avx2_kernels.f90).
   integer, intent(in) :: mdc, msc, isstop
   logical, intent(in) :: same_range, do_budget, do_wccur
   integer, intent(in) :: nseg_in, seg_lo_in(2), seg_hi_in(2)
   integer, intent(in) :: idcmin(msc), idcmax(msc)
   real, intent(in) :: grav, ufric, c_k_fac, b_scale, pw1, pw14
   real, intent(in) :: kwave(msc), spcsig(msc), cgo(msc), act_int(msc)
   real, intent(in) :: cas(mdc, msc)
   real, intent(inout) :: imatda(mdc, msc), dissc1(mdc, msc)

   real :: wcap_v(64), fac1_v(64), b_rat_v(64)
   real :: k_act(64), sig_act(64), b_act(64), w_act(64)
   integer :: act_is(64), nact, ia, is, iseg, id
   integer :: nseg, idfirst(2), idlast(2), dlo, dhi
   real :: k_is, sig_is, b_rat, fbr_l, p_half, fac1_l, fac2_l, wcap_is, fac1, wccur_val

   if (.not. do_wccur) then
      !$omp simd private(k_is, sig_is)
      do is = 1, isstop
         k_is = kwave(is)
         sig_is = spcsig(is)
         b_rat_v(is) = (cgo(is) * (k_is * k_is * k_is) * act_int(is) * sig_is) * b_scale
         wcap_v(is) = c_k_fac * k_is
      end do
      nact = 0
      do is = 1, isstop
         if (b_rat_v(is) .gt. 0.01) then
            nact = nact + 1
            act_is(nact) = is
            k_act(nact) = kwave(is)
            sig_act(nact) = spcsig(is)
            b_act(nact) = b_rat_v(is)
         end if
      end do
      if (nact .gt. 0) then
         !$omp simd private(k_is, sig_is, b_rat, fbr_l, p_half, fac2_l)
         do ia = 1, nact
            k_is = k_act(ia)
            sig_is = sig_act(ia)
            b_rat = b_act(ia)
            fbr_l = 0.5 * (1. + tanh(10. * (sqrt(b_rat) - 1.)))
            p_half = 0.5 * (3. + tanh(25.76 * (ufric * k_is / sig_is - 0.1)))
            fac2_l = sqrt(grav * k_is)
            w_act(ia) = fbr_l * pw1 * ((b_rat * (fac2_l / sig_is))**p_half) * sig_is + &
               (1. - fbr_l) * c_k_fac * k_is
         end do
         do ia = 1, nact
            wcap_v(act_is(ia)) = w_act(ia)
         end do
      end if
   else
      !$omp simd private(k_is, sig_is, b_rat, fbr_l, p_half, fac1_l, fac2_l)
      do is = 1, isstop
         k_is = kwave(is)
         sig_is = spcsig(is)
         b_rat = (cgo(is) * (k_is * k_is * k_is) * act_int(is) * sig_is) * b_scale
         fbr_l = 0.5 * (1. + tanh(10. * (sqrt(b_rat) - 1.)))
         p_half = 0.5 * (3. + tanh(25.76 * (ufric * k_is / sig_is - 0.1)))
         fac1_l = b_rat**p_half
         fac2_l = sqrt(grav * k_is)
         fac1_v(is) = fac1_l
         wcap_v(is) = fbr_l * pw1 * fac1_l * ((fac2_l / sig_is)**(p_half - 1.)) * fac2_l + &
            (1. - fbr_l) * c_k_fac * k_is
      end do
   end if

   if (same_range .and. .not. do_wccur) then
      if (do_budget) then
         do iseg = 1, nseg_in
            do is = 1, isstop
               wcap_is = wcap_v(is)
               !$omp simd
               do id = seg_lo_in(iseg), seg_hi_in(iseg)
                  imatda(id, is) = imatda(id, is) + wcap_is
                  dissc1(id, is) = dissc1(id, is) + wcap_is
               end do
            end do
         end do
      else
         do iseg = 1, nseg_in
            do is = 1, isstop
               wcap_is = wcap_v(is)
               !$omp simd
               do id = seg_lo_in(iseg), seg_hi_in(iseg)
                  imatda(id, is) = imatda(id, is) + wcap_is
               end do
            end do
         end do
      end if
   else
      do is = 1, isstop
         wcap_is = wcap_v(is)
         if (same_range) then
            nseg = nseg_in
            idfirst = seg_lo_in
            idlast = seg_hi_in
         else
            dlo = idcmin(is)
            dhi = idcmax(is)
            if (dhi .lt. dlo) cycle
            if (dhi - dlo + 1 .ge. mdc) then
               nseg = 1; idfirst(1) = 1; idlast(1) = mdc
            else if (dlo .ge. 1 .and. dhi .le. mdc) then
               nseg = 1; idfirst(1) = dlo; idlast(1) = dhi
            else if (dlo .lt. 1) then
               nseg = 2; idfirst(1) = dlo + mdc; idlast(1) = mdc
               idfirst(2) = 1; idlast(2) = dhi
            else
               nseg = 2; idfirst(1) = dlo; idlast(1) = mdc
               idfirst(2) = 1; idlast(2) = dhi - mdc
            end if
         end if
         if (do_wccur) then
            fac1 = pw14 * fac1_v(is)
            sig_is = spcsig(is)
            if (do_budget) then
               do iseg = 1, nseg
                  !$omp simd private(wccur_val)
                  do id = idfirst(iseg), idlast(iseg)
                     wccur_val = fac1 * max(cas(id, is) / sig_is, 0.)
                     imatda(id, is) = imatda(id, is) + wcap_is + wccur_val
                     dissc1(id, is) = dissc1(id, is) + wcap_is + wccur_val
                  end do
               end do
            else
               do iseg = 1, nseg
                  !$omp simd private(wccur_val)
                  do id = idfirst(iseg), idlast(iseg)
                     wccur_val = fac1 * max(cas(id, is) / sig_is, 0.)
                     imatda(id, is) = imatda(id, is) + wcap_is + wccur_val
                  end do
               end do
            end if
         else if (do_budget) then
            do iseg = 1, nseg
               !$omp simd
               do id = idfirst(iseg), idlast(iseg)
                  imatda(id, is) = imatda(id, is) + wcap_is
                  dissc1(id, is) = dissc1(id, is) + wcap_is
               end do
            end do
         else
            do iseg = 1, nseg
               !$omp simd
               do id = idfirst(iseg), idlast(iseg)
                  imatda(id, is) = imatda(id, is) + wcap_is
               end do
            end do
         end if
      end do
   end if
