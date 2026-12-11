module swan_sse2_kernels
!
!     Baseline (SSE2 / portable) counterparts of the spectral leaf
!     kernels in swan_avx2_kernels.f90, compiled from the same shared
!     include bodies so both target widths stay identical by construction.
!
   use, intrinsic :: iso_fortran_env, only: int64
   implicit none
   private
   public :: swsnl2_fast_sse2, swsnl3_fast_sse2, swsip_same_range_sse2
   public :: sandl_cart_no_cur_sse2, strsd_cached_same_range_sse2
   public :: strsd_rank1_sse2
   public :: sandl_cart_cur_sse2, strsd_cached_var_sse2
   public :: swcap_vdw_sse2, sprosd_fast_sse2
   public :: swdcta_fast_sse2, swlta_fast_sse2

contains

subroutine swsnl2_fast_sse2( &
   mdc, msc, mcgrd, igp, msc4mi, msc4ma, mdc4mi, mdc4ma, &
   j_lo, j_hi, iddlow, iddtop, idclow, idchgh, idhgh, &
   isclw, ischg_t, ishgh_t, isstop, n_is, &
   tight_range, percir, do_patankar, same_range, &
   j1_lo, j1_hi, j2_lo, j2_hi, j_both_lo, j_both_hi, &
   jp_lo, jp_hi, jm_lo, jm_hi, dp_max, dm_max, &
   isp, isp1, ism, ism1, idp, idp1, idm, idm1, &
   nseg, idfirst, idlast, idcmin, idcmax, &
   cons_pq, dal1, dal2, dal3, jacobi, fachfr, &
   awg1, awg2, awg3, awg4, awg5, awg6, awg7, awg8, &
   af11, spcsig, ac2, ue, sa1, sa2, sfnl, imatra, imatda, up, um)

   include 'swan_swsnl2_fast_body.inc'

end subroutine swsnl2_fast_sse2

subroutine swsnl3_fast_sse2( &
   mdc, msc, mcgrd, igp, msc4mi, msc4ma, mdc4mi, mdc4ma, &
   idlow, idhgh, isclw, ischg, ishgh, n_is, &
   isp, isp1, ism, ism1, idp, idp1, idm, idm1, &
   cons_pq, dal1, dal2, dal3, jacobi, fachfr, &
   awg1, awg2, awg3, awg4, awg5, awg6, awg7, awg8, &
   af11, spcsig, ac2, ue, sa1, sa2, sfnl, memnl4, &
   up, um, sp1, sp2, sm1, sm2)

   include 'swan_swsnl3_fast_body.inc'

end subroutine swsnl3_fast_sse2

subroutine swsip_same_range_sse2( &
   mdc, msc, mcgrd, nd, ns, ns_ld, nseg, idfirst, idlast, off, seg_len, &
   klo, khi, ac2, imatla, imatda, imatua, imatra, imat5l, imat6u, &
   reps, maxit, inocnv, igp, uniform_range, freq_1d, &
   x, r, da, la, ua, l5, u6, ra, cd, cu, c6, has_neg_mask, neg_mask)

   include 'swan_swsip_same_range_body.inc'

end subroutine swsip_same_range_sse2

subroutine sandl_cart_no_cur_sse2( &
   mdc, msc, mcgrd, isstop, nseg, seg_lo, seg_hi, &
   ind1, ind2, ind3, ind4, ind5, ind6, ind7, ind8, ind9, &
   rdtim_s, cgo_cur, cgo_old, ex1, ex2, e12, ac1, ac2, ac_self, imatra, imatda)

   include 'swan_sandl_cart_body.inc'

end subroutine sandl_cart_no_cur_sse2

subroutine strsd_cached_same_range_sse2( &
   mdc, msc, mcgrd, nd, is_max, nseg, idfirst, idlast, &
   ksx, ksy, st_kc1, iidm, iidp, kspher, full_sect, &
   rdx1_h, rdx2_h, rdy1_h, rdy2_h, pn1, pn2, pnh, tanr, &
   ecos_loc, esin_loc, swp_refr, prop_cgo, ac2, imatla, imatda, imatua, imatra)

   include 'swan_strsd_cached_body.inc'

end subroutine strsd_cached_same_range_sse2

subroutine strsd_rank1_sse2( &
   mdc, msc, mcgrd, nd, is_max, isstop, nseg, idfirst, idlast, &
   st_kc1, iidm, iidp, full_sect, zero_high, pn1, pn2, pnh, &
   ecos_loc, esin_loc, rx, ry, ac2, imatla, imatda, imatua, imatra)

   include 'swan_strsd_rank1_body.inc'

end subroutine strsd_rank1_sse2

subroutine sandl_cart_cur_sse2( &
   mdc, msc, mcgrd, isstop, use_same_seg, nseg_in, seg_lo_in, seg_hi_in, &
   idcmin, idcmax, ind1, ind2, ind3, ind4, ind5, ind6, ind7, ind8, ind9, &
   rdtim_s, u1_p, u2_p, u3_p, u6_p, u7_p, u8_p, u9_p, vo2_p, vo3_p, vo4_p, vo5_p, &
   cgo_cur, cgo_old, ex1, ex2, e12, ac1, ac2, ac_self, imatra, imatda)

   include 'swan_sandl_cart_cur_body.inc'

end subroutine sandl_cart_cur_sse2

subroutine strsd_cached_var_sse2( &
   mdc, msc, mcgrd, is_max, idcmin, idcmax, ksx, ksy, st_kc1, kspher, &
   do_shear, use_cur_cad, rdx1_h, rdx2_h, rdy1_h, rdy2_h, pn1, pn2, pnh, tanr, &
   ecos, esin, cura_full, curb_full, curc_full, curs_full, &
   swp_refr, prop_cgo, ac2, imatla, imatda, imatua, imatra)

   include 'swan_strsd_cached_var_body.inc'

end subroutine strsd_cached_var_sse2

subroutine swcap_vdw_sse2( &
   mdc, msc, isstop, same_range, do_budget, do_wccur, &
   nseg_in, seg_lo_in, seg_hi_in, idcmin, idcmax, &
   grav, ufric, c_k_fac, b_scale, pw1, pw14, &
   kwave, spcsig, cgo, act_int, cas, imatda, dissc1)

   include 'swan_swcap_vdw_body.inc'

end subroutine swcap_vdw_sse2

subroutine sprosd_fast_sse2( &
   mdc, msc, nkw, idfirst, idlast, ik1, ik2, ik3, ik4, ik5, &
   fast_gradk, do_cur, need_cast1, use_sinh_cache, &
   dloc1, rdx1_h, rdx2_h, rdy1_h, rdy2_h, cast2, cast_sum, &
   spcsig, kwave_arr, cgo1, sinh2_v, ecos, esin, &
   dir_refr, dir_cur_s, dir_cur_a, dir_cur_b, dir_cur_c, cas, cad)

   include 'swan_sprosd_fast_body.inc'

end subroutine sprosd_fast_sse2

subroutine swdcta_fast_sse2( &
   mdc, msc, mcgrd, n_pairs, igp, isstop, iddlow, iddtop, e_ld, idcmin, idcmax, &
   beta, frintf, spcsig, cgo1, tri_interp, tri_q1, tri_q2, ac2, imatra, imatda, &
   e, san, sap)

   include 'swan_swdcta_fast_body.inc'

end subroutine swdcta_fast_sse2

subroutine swlta_fast_sse2( &
   mdc, msc, mcgrd, n_scale, igp, isstop, ismax, iddlow, iddtop, idw, first_full, &
   fulcir, same_range, do_budget, do_third, lta_conserve, &
   nseg_in, idfirst_in, idlast_in, idcmin, idcmax, &
   ism, ism1, isp, isp1, ish, ish1, wism, wism1, wisp, wisp1, wish, wish1, &
   pi_val, ddir, sinbph, spcsig, cgo1, tri_s1, tri_s2, ac2, imatra, imatda, redc0, redc1, &
   sa_ld, sa_l, sa3_l)

   include 'swan_swlta_fast_body.inc'

end subroutine swlta_fast_sse2

subroutine kern_transpose_f32(src, src_ld, dst, dst_ld, n_rows, n_cols)
   integer, value :: src_ld, dst_ld, n_rows, n_cols
   real, intent(in) :: src(*)
   real, intent(inout) :: dst(*)
   integer :: r, c
   do r = 1, n_rows
      do c = 1, n_cols
         dst(c + (r - 1) * dst_ld) = src(r + (c - 1) * src_ld)
      end do
   end do
end subroutine kern_transpose_f32

subroutine kern_swsip_gather5(mdc, ns, ns_ld, nseg, idfirst, off, seg_len, &
   ac2, imatda, imatla, imatua, imatra, x1, da1, la1, ua1, ra1, rsum_v)
   integer, value :: mdc, ns, ns_ld, nseg
   integer, intent(in) :: idfirst(2), off(2), seg_len(2)
   real, intent(in) :: ac2(mdc, ns), imatda(mdc, ns), imatla(mdc, ns), imatua(mdc, ns), imatra(mdc, ns)
   real, intent(inout) :: x1(ns_ld, *), da1(ns_ld, *), la1(ns_ld, *), ua1(ns_ld, *), ra1(ns_ld, *), rsum_v(ns)
   integer :: iseg, id, k, kk, s
   real :: v
   do iseg = 1, nseg
      id = idfirst(iseg) - 1
      do k = 1, seg_len(iseg)
         kk = off(iseg) + k
         do s = 1, ns
            x1(s, kk) = ac2(id + k, s)
            da1(s, kk) = imatda(id + k, s)
            la1(s, kk) = imatla(id + k, s)
            ua1(s, kk) = imatua(id + k, s)
            v = imatra(id + k, s)
            ra1(s, kk) = v
            rsum_v(s) = rsum_v(s) + v * v
         end do
      end do
   end do
end subroutine kern_swsip_gather5

subroutine kern_swsip_gather7(mdc, ns, ns_ld, nseg, do_rsum, idfirst, off, seg_len, &
   ac2, imatda, imatla, imatua, imat5l, imat6u, imatra, &
   x1, da1, la1, ua1, l51, u61, ra1, rsum_v)
   integer, value :: mdc, ns, ns_ld, nseg, do_rsum
   integer, intent(in) :: idfirst(2), off(2), seg_len(2)
   real, intent(in) :: ac2(mdc, ns), imatda(mdc, ns), imatla(mdc, ns), imatua(mdc, ns)
   real, intent(in) :: imat5l(mdc, ns), imat6u(mdc, ns), imatra(mdc, ns)
   real, intent(inout) :: x1(ns_ld, *), da1(ns_ld, *), la1(ns_ld, *), ua1(ns_ld, *)
   real, intent(inout) :: l51(ns_ld, *), u61(ns_ld, *), ra1(ns_ld, *), rsum_v(ns)
   integer :: iseg, id, k, kk, s
   real :: v
   do iseg = 1, nseg
      id = idfirst(iseg) - 1
      do k = 1, seg_len(iseg)
         kk = off(iseg) + k
         do s = 1, ns
            x1(s, kk) = ac2(id + k, s)
            da1(s, kk) = imatda(id + k, s)
            la1(s, kk) = imatla(id + k, s)
            ua1(s, kk) = imatua(id + k, s)
            l51(s, kk) = imat5l(id + k, s)
            u61(s, kk) = imat6u(id + k, s)
            v = imatra(id + k, s)
            ra1(s, kk) = v
            if (do_rsum .ne. 0) rsum_v(s) = rsum_v(s) + v * v
         end do
      end do
   end do
end subroutine kern_swsip_gather7

subroutine kern_scatter_min(x1, x_ld, ac2, mdc, ns, nseg, idfirst, off, seg_len, xmin_v)
   integer, value :: x_ld, mdc, ns, nseg
   integer, intent(in) :: idfirst(2), off(2), seg_len(2)
   real, intent(in) :: x1(x_ld, *)
   real, intent(inout) :: ac2(mdc, ns), xmin_v(ns)
   integer :: iseg, id, s, k
   real :: v, xm
   do iseg = 1, nseg
      id = idfirst(iseg) - 1
      do s = 1, ns
         xm = xmin_v(s)
         do k = 1, seg_len(iseg)
            v = x1(s, off(iseg) + k)
            ac2(id + k, s) = v
            xm = min(xm, v)
         end do
         xmin_v(s) = xm
      end do
   end do
end subroutine kern_scatter_min

end module swan_sse2_kernels
