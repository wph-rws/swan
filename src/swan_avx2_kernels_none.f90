module swan_avx2_kernels
!
!     Stub for builds without GNU x86-64 AVX2 kernel compilation.
!     avx2_enabled stays false so the callers always use their baseline path.
!
   use, intrinsic :: iso_fortran_env, only: int64
   implicit none
   private
   public :: avx2_enabled, init_avx2_kernels
   public :: swsnl2_fast_avx2, swsnl3_fast_avx2, swsip_same_range_avx2
   public :: sandl_cart_no_cur_avx2, strsd_cached_same_range_avx2
   public :: strsd_rank1_avx2
   public :: sandl_cart_cur_avx2, strsd_cached_var_avx2
   public :: swcap_vdw_avx2, sprosd_fast_avx2
   public :: swdcta_fast_avx2, swlta_fast_avx2

   logical, protected :: avx2_enabled = .false.

contains

subroutine init_avx2_kernels()
   avx2_enabled = .false.
end subroutine init_avx2_kernels

subroutine swsnl2_fast_avx2( &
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
   real, intent(inout) :: ue(msc4mi:msc4ma, mdc4mi:mdc4ma), sa1(msc4mi:msc4ma, mdc4mi:mdc4ma)
   real, intent(inout) :: sa2(msc4mi:msc4ma, mdc4mi:mdc4ma), sfnl(msc4mi:msc4ma, mdc4mi:mdc4ma)
   real, intent(inout) :: imatra(mdc, msc), imatda(mdc, msc), up(64, 64), um(64, 64)
   error stop 'swsnl2_fast_avx2 called without AVX2 support'
end subroutine swsnl2_fast_avx2

subroutine swsnl3_fast_avx2( &
   mdc, msc, mcgrd, igp, msc4mi, msc4ma, mdc4mi, mdc4ma, &
   idlow, idhgh, isclw, ischg, ishgh, n_is, &
   isp, isp1, ism, ism1, idp, idp1, idm, idm1, &
   cons_pq, dal1, dal2, dal3, jacobi, fachfr, &
   awg1, awg2, awg3, awg4, awg5, awg6, awg7, awg8, &
   af11, spcsig, ac2, ue, sa1, sa2, sfnl, memnl4, &
   up, um, sp1, sp2, sm1, sm2)
   integer, intent(in) :: mdc, msc, mcgrd, igp, msc4mi, msc4ma, mdc4mi, mdc4ma
   integer, intent(in) :: idlow, idhgh, isclw, ischg, ishgh, n_is
   integer, intent(in) :: isp, isp1, ism, ism1, idp, idp1, idm, idm1
   real, intent(in) :: cons_pq, dal1, dal2, dal3, jacobi, fachfr
   real, intent(in) :: awg1, awg2, awg3, awg4, awg5, awg6, awg7, awg8
   real, intent(in) :: af11(msc4mi:msc4ma), spcsig(msc), ac2(mdc, msc, mcgrd)
   real, intent(inout) :: ue(msc4mi:msc4ma, mdc4mi:mdc4ma), sa1(msc4mi:msc4ma, mdc4mi:mdc4ma)
   real, intent(inout) :: sa2(msc4mi:msc4ma, mdc4mi:mdc4ma), sfnl(msc4mi:msc4ma, mdc4mi:mdc4ma)
   real, intent(inout) :: memnl4(mdc, msc, mcgrd)
   real, intent(inout) :: up(64, 96), um(64, 96)
   real, intent(inout) :: sp1(64, 64), sp2(64, 64), sm1(64, 64), sm2(64, 64)
   error stop 'swsnl3_fast_avx2 called without AVX2 support'
end subroutine swsnl3_fast_avx2

subroutine swsip_same_range_avx2( &
   mdc, msc, mcgrd, nd, ns, ns_ld, nseg, idfirst, idlast, off, seg_len, &
   klo, khi, ac2, imatla, imatda, imatua, imatra, imat5l, imat6u, &
   reps, maxit, inocnv, igp, uniform_range, freq_1d, &
   x, r, da, la, ua, l5, u6, ra, cd, cu, c6, has_neg_mask, neg_mask)
   integer, intent(in) :: mdc, msc, mcgrd, nd, ns, ns_ld, nseg
   integer, intent(in) :: idfirst(2), idlast(2), off(2), seg_len(2)
   integer, intent(in) :: klo(ns), khi(ns), maxit, igp
   logical, intent(in) :: uniform_range, freq_1d, has_neg_mask
   real, intent(in) :: reps
   real, intent(inout) :: ac2(mdc, msc, mcgrd)
   real, intent(in) :: imatla(mdc, msc), imatda(mdc, msc), imatua(mdc, msc)
   real, intent(in) :: imatra(mdc, msc), imat5l(mdc, msc), imat6u(mdc, msc)
   integer, intent(inout) :: inocnv
   real, intent(inout) :: x(0:ns_ld - 1, 0:nd + 1), r(0:ns_ld - 1, 0:nd + 1)
   real, intent(inout) :: da(0:ns_ld - 1, 0:nd + 1), la(0:ns_ld - 1, 0:nd + 1), ua(0:ns_ld - 1, 0:nd + 1)
   real, intent(inout) :: l5(0:ns_ld - 1, 0:nd + 1), u6(0:ns_ld - 1, 0:nd + 1), ra(0:ns_ld - 1, 0:nd + 1)
   real, intent(inout) :: cd(0:ns_ld - 1, 0:nd + 1), cu(0:ns_ld - 1, 0:nd + 1), c6(0:ns_ld - 1, 0:nd + 1)
   integer(int64), intent(out) :: neg_mask
   neg_mask = 0_int64
   error stop 'swsip_same_range_avx2 called without AVX2 support'
end subroutine swsip_same_range_avx2

subroutine sandl_cart_no_cur_avx2( &
   mdc, msc, mcgrd, isstop, nseg, seg_lo, seg_hi, &
   ind1, ind2, ind3, ind4, ind5, ind6, ind7, ind8, ind9, &
   rdtim_s, cgo_cur, cgo_old, ex1, ex2, e12, ac1, ac2, ac_self, imatra, imatda)
   integer, intent(in) :: mdc, msc, mcgrd, isstop, nseg, seg_lo(2), seg_hi(2)
   integer, intent(in) :: ind1, ind2, ind3, ind4, ind5, ind6, ind7, ind8, ind9
   real, intent(in) :: rdtim_s, cgo_cur(msc, mcgrd), cgo_old(msc, mcgrd)
   real, intent(in) :: ex1(mdc), ex2(mdc), e12(mdc)
   real, intent(in) :: ac1(mdc, msc, mcgrd), ac2(mdc, msc, mcgrd), ac_self(mdc, msc)
   real, intent(inout) :: imatra(mdc, msc), imatda(mdc, msc)
   error stop 'sandl_cart_no_cur_avx2 called without AVX2 support'
end subroutine sandl_cart_no_cur_avx2

subroutine strsd_cached_same_range_avx2( &
   mdc, msc, mcgrd, nd, is_max, nseg, idfirst, idlast, &
   ksx, ksy, st_kc1, iidm, iidp, kspher, full_sect, &
   rdx1_h, rdx2_h, rdy1_h, rdy2_h, pn1, pn2, pnh, tanr, &
   ecos_loc, esin_loc, swp_refr, prop_cgo, ac2, imatla, imatda, imatua, imatra)
   integer, intent(in) :: mdc, msc, mcgrd, nd, is_max, nseg, idfirst(2), idlast(2)
   integer, intent(in) :: ksx, ksy, st_kc1, iidm, iidp, kspher
   logical, intent(in) :: full_sect
   real, intent(in) :: rdx1_h, rdx2_h, rdy1_h, rdy2_h, pn1, pn2, pnh, tanr
   real, intent(in) :: ecos_loc(0:nd + 1), esin_loc(0:nd + 1)
   real, intent(in) :: swp_refr(3, msc, mcgrd), prop_cgo(msc, mcgrd), ac2(mdc, msc, mcgrd)
   real, intent(inout) :: imatla(mdc, msc), imatda(mdc, msc), imatua(mdc, msc), imatra(mdc, msc)
   error stop 'strsd_cached_same_range_avx2 called without AVX2 support'
end subroutine strsd_cached_same_range_avx2

subroutine strsd_rank1_avx2( &
   mdc, msc, mcgrd, nd, is_max, isstop, nseg, idfirst, idlast, &
   st_kc1, iidm, iidp, full_sect, zero_high, pn1, pn2, pnh, &
   ecos_loc, esin_loc, rx, ry, ac2, imatla, imatda, imatua, imatra)
   integer, intent(in) :: mdc, msc, mcgrd, nd, is_max, isstop, nseg, idfirst(2), idlast(2)
   integer, intent(in) :: st_kc1, iidm, iidp
   logical, intent(in) :: full_sect, zero_high
   real, intent(in) :: pn1, pn2, pnh, ecos_loc(0:nd + 1), esin_loc(0:nd + 1)
   real, intent(in) :: rx(msc), ry(msc), ac2(mdc, msc, mcgrd)
   real, intent(inout) :: imatla(mdc, msc), imatda(mdc, msc), imatua(mdc, msc), imatra(mdc, msc)
   error stop 'strsd_rank1_avx2 called without AVX2 support'
end subroutine strsd_rank1_avx2

subroutine sandl_cart_cur_avx2( &
   mdc, msc, mcgrd, isstop, use_same_seg, nseg_in, seg_lo_in, seg_hi_in, &
   idcmin, idcmax, ind1, ind2, ind3, ind4, ind5, ind6, ind7, ind8, ind9, &
   rdtim_s, u1_p, u2_p, u3_p, u6_p, u7_p, u8_p, u9_p, vo2_p, vo3_p, vo4_p, vo5_p, &
   cgo_cur, cgo_old, ex1, ex2, e12, ac1, ac2, ac_self, imatra, imatda)
   integer, intent(in) :: mdc, msc, mcgrd, isstop, nseg_in, seg_lo_in(2), seg_hi_in(2)
   integer, intent(in) :: idcmin(msc), idcmax(msc)
   integer, intent(in) :: ind1, ind2, ind3, ind4, ind5, ind6, ind7, ind8, ind9
   logical, intent(in) :: use_same_seg
   real, intent(in) :: rdtim_s, u1_p, u2_p, u3_p, u6_p, u7_p, u8_p, u9_p
   real, intent(in) :: vo2_p, vo3_p, vo4_p, vo5_p
   real, intent(in) :: cgo_cur(msc, mcgrd), cgo_old(msc, mcgrd)
   real, intent(in) :: ex1(mdc), ex2(mdc), e12(mdc)
   real, intent(in) :: ac1(mdc, msc, mcgrd), ac2(mdc, msc, mcgrd), ac_self(mdc, msc)
   real, intent(inout) :: imatra(mdc, msc), imatda(mdc, msc)
   error stop 'sandl_cart_cur_avx2 called without AVX2 support'
end subroutine sandl_cart_cur_avx2

subroutine strsd_cached_var_avx2( &
   mdc, msc, mcgrd, is_max, idcmin, idcmax, ksx, ksy, st_kc1, kspher, &
   do_shear, use_cur_cad, rdx1_h, rdx2_h, rdy1_h, rdy2_h, pn1, pn2, pnh, tanr, &
   ecos, esin, cura_full, curb_full, curc_full, curs_full, &
   swp_refr, prop_cgo, ac2, imatla, imatda, imatua, imatra)
   integer, intent(in) :: mdc, msc, mcgrd, is_max, idcmin(msc), idcmax(msc)
   integer, intent(in) :: ksx, ksy, st_kc1, kspher
   logical, intent(in) :: do_shear, use_cur_cad
   real, intent(in) :: rdx1_h, rdx2_h, rdy1_h, rdy2_h, pn1, pn2, pnh, tanr
   real, intent(in) :: ecos(mdc), esin(mdc)
   real, intent(in) :: cura_full(mdc), curb_full(mdc), curc_full(mdc), curs_full(mdc)
   real, intent(in) :: swp_refr(3, msc, mcgrd), prop_cgo(msc, mcgrd), ac2(mdc, msc, mcgrd)
   real, intent(inout) :: imatla(mdc, msc), imatda(mdc, msc), imatua(mdc, msc), imatra(mdc, msc)
   error stop 'strsd_cached_var_avx2 called without AVX2 support'
end subroutine strsd_cached_var_avx2

subroutine swcap_vdw_avx2( &
   mdc, msc, isstop, same_range, do_budget, do_wccur, &
   nseg_in, seg_lo_in, seg_hi_in, idcmin, idcmax, &
   grav, ufric, c_k_fac, b_scale, pw1, pw14, &
   kwave, spcsig, cgo, act_int, cas, imatda, dissc1)
   integer, intent(in) :: mdc, msc, isstop, nseg_in, seg_lo_in(2), seg_hi_in(2)
   integer, intent(in) :: idcmin(msc), idcmax(msc)
   logical, intent(in) :: same_range, do_budget, do_wccur
   real, intent(in) :: grav, ufric, c_k_fac, b_scale, pw1, pw14
   real, intent(in) :: kwave(msc), spcsig(msc), cgo(msc), act_int(msc), cas(mdc, msc)
   real, intent(inout) :: imatda(mdc, msc), dissc1(mdc, msc)
   error stop 'swcap_vdw_avx2 called without AVX2 support'
end subroutine swcap_vdw_avx2

subroutine sprosd_fast_avx2( &
   mdc, msc, nkw, idfirst, idlast, ik1, ik2, ik3, ik4, ik5, &
   fast_gradk, do_cur, need_cast1, use_sinh_cache, &
   dloc1, rdx1_h, rdx2_h, rdy1_h, rdy2_h, cast2, cast_sum, &
   spcsig, kwave_arr, cgo1, sinh2_v, ecos, esin, &
   dir_refr, dir_cur_s, dir_cur_a, dir_cur_b, dir_cur_c, cas, cad)
   integer, intent(in) :: mdc, msc, nkw, idfirst, idlast, ik1, ik2, ik3, ik4, ik5
   logical, intent(in) :: fast_gradk, do_cur, need_cast1, use_sinh_cache
   real, intent(in) :: dloc1, rdx1_h, rdx2_h, rdy1_h, rdy2_h, cast2, cast_sum
   real, intent(in) :: spcsig(msc), kwave_arr(msc, nkw), cgo1(msc), sinh2_v(msc)
   real, intent(in) :: ecos(mdc), esin(mdc), dir_refr(mdc)
   real, intent(in) :: dir_cur_s(mdc), dir_cur_a(mdc), dir_cur_b(mdc), dir_cur_c(mdc)
   real, intent(inout) :: cas(mdc, msc), cad(mdc, msc)
   error stop 'sprosd_fast_avx2 called without AVX2 support'
end subroutine sprosd_fast_avx2

subroutine swdcta_fast_avx2( &
   mdc, msc, mcgrd, n_pairs, igp, isstop, iddlow, iddtop, e_ld, idcmin, idcmax, &
   beta, frintf, spcsig, cgo1, tri_interp, tri_q1, tri_q2, ac2, imatra, imatda, &
   e, san, sap)
   integer, intent(in) :: mdc, msc, mcgrd, n_pairs, igp, isstop, iddlow, iddtop, e_ld
   integer, intent(in) :: idcmin(msc), idcmax(msc)
   real, intent(in) :: beta, frintf, spcsig(msc), cgo1(msc)
   real, intent(in) :: tri_interp(n_pairs, 2), tri_q1(n_pairs), tri_q2(n_pairs)
   real, intent(in) :: ac2(mdc, msc, mcgrd)
   real, intent(inout) :: imatra(mdc, msc), imatda(mdc, msc)
   real, intent(inout) :: e(e_ld, msc), san(e_ld, msc), sap(e_ld, msc)
   error stop 'swdcta_fast_avx2 called without AVX2 support'
end subroutine swdcta_fast_avx2

subroutine swlta_fast_avx2( &
   mdc, msc, mcgrd, n_scale, igp, isstop, ismax, iddlow, iddtop, idw, first_full, &
   fulcir, same_range, do_budget, do_third, lta_conserve, &
   nseg_in, idfirst_in, idlast_in, idcmin, idcmax, &
   ism, ism1, isp, isp1, ish, ish1, wism, wism1, wisp, wisp1, wish, wish1, &
   pi_val, ddir, sinbph, spcsig, cgo1, tri_s1, tri_s2, ac2, imatra, imatda, redc0, redc1, &
   sa_ld, sa_l, sa3_l)
   integer, intent(in) :: mdc, msc, mcgrd, n_scale, igp, isstop, ismax, sa_ld
   integer, intent(in) :: iddlow, iddtop, idw, first_full
   logical, intent(in) :: fulcir, same_range, do_budget, do_third, lta_conserve
   integer, intent(in) :: nseg_in, idfirst_in(2), idlast_in(2), idcmin(msc), idcmax(msc)
   integer, intent(in) :: ism(3, 2), ism1(3, 2), isp(3), isp1(3), ish, ish1
   real, intent(in) :: wism(3, 2), wism1(3, 2), wisp(3), wisp1(3), wish, wish1
   real, intent(in) :: pi_val, ddir, sinbph, spcsig(msc), cgo1(msc)
   real, intent(in) :: tri_s1(n_scale), tri_s2(n_scale), ac2(mdc, msc, mcgrd)
   real, intent(inout) :: imatra(mdc, msc), imatda(mdc, msc), redc0(mdc, msc), redc1(mdc, msc)
   real, intent(inout) :: sa_l(sa_ld, mdc), sa3_l(sa_ld, mdc)
   error stop 'swlta_fast_avx2 called without AVX2 support'
end subroutine swlta_fast_avx2

end module swan_avx2_kernels
