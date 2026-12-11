module swan_avx2_kernels
!
!     Portable runtime-dispatched 256-bit AVX2 leaf kernels for SWAN's
!     compute-bound spectral loops.
!
!     This file is compiled as a separate static library with
!     -mavx2 -mno-fma -ffp-contract=off and without LTO, so the main
!     binary stays baseline x86-64 SSE2 and runs on any x86-64 processor.
!     init_avx2_kernels() queries CPUID once before OpenMP parallel
!     regions and sets avx2_enabled; callers dispatch only when true.
!     Disabling FMA keeps individual operations rounded identically to
!     SSE2. The kernel bodies are shared with swan_sse2_kernels.f90.
!
   use, intrinsic :: iso_c_binding, only: c_int, c_float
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

   interface
      integer(c_int) function c_cpu_has_avx2() bind(c, name='swan_cpu_has_avx2')
         import :: c_int
      end function c_cpu_has_avx2

      subroutine kern_transpose_f32(src, src_ld, dst, dst_ld, n_rows, n_cols) &
         bind(c, name='swan_transpose_f32_avx2')
         import :: c_int, c_float
         real(c_float), intent(in) :: src(*)
         real(c_float), intent(inout) :: dst(*)
         integer(c_int), value :: src_ld, dst_ld, n_rows, n_cols
      end subroutine kern_transpose_f32

      subroutine kern_swsip_gather5(mdc, ns, ns_ld, nseg, idfirst, off, seg_len, &
         ac2, imatda, imatla, imatua, imatra, x1, da1, la1, ua1, ra1, rsum_v) &
         bind(c, name='swan_swsip_gather5_avx2')
         import :: c_int, c_float
         integer(c_int), value :: mdc, ns, ns_ld, nseg
         integer(c_int), intent(in) :: idfirst(*), off(*), seg_len(*)
         real(c_float), intent(in) :: ac2(*), imatda(*), imatla(*), imatua(*), imatra(*)
         real(c_float), intent(inout) :: x1(*), da1(*), la1(*), ua1(*), ra1(*), rsum_v(*)
      end subroutine kern_swsip_gather5

      subroutine kern_swsip_gather7(mdc, ns, ns_ld, nseg, do_rsum, idfirst, off, seg_len, &
         ac2, imatda, imatla, imatua, imat5l, imat6u, imatra, &
         x1, da1, la1, ua1, l51, u61, ra1, rsum_v) &
         bind(c, name='swan_swsip_gather7_avx2')
         import :: c_int, c_float
         integer(c_int), value :: mdc, ns, ns_ld, nseg, do_rsum
         integer(c_int), intent(in) :: idfirst(*), off(*), seg_len(*)
         real(c_float), intent(in) :: ac2(*), imatda(*), imatla(*), imatua(*)
         real(c_float), intent(in) :: imat5l(*), imat6u(*), imatra(*)
         real(c_float), intent(inout) :: x1(*), da1(*), la1(*), ua1(*), l51(*), u61(*), ra1(*), rsum_v(*)
      end subroutine kern_swsip_gather7

      subroutine kern_scatter_min(x1, x_ld, ac2, mdc, ns, nseg, idfirst, off, seg_len, xmin_v) &
         bind(c, name='swan_scatter_min_avx2')
         import :: c_int, c_float
         real(c_float), intent(in) :: x1(*)
         real(c_float), intent(inout) :: ac2(*), xmin_v(*)
         integer(c_int), value :: x_ld, mdc, ns, nseg
         integer(c_int), intent(in) :: idfirst(*), off(*), seg_len(*)
      end subroutine kern_scatter_min
   end interface

contains

subroutine init_avx2_kernels()
   avx2_enabled = (c_cpu_has_avx2() .ne. 0_c_int)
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

   include 'swan_swsnl2_fast_body.inc'

end subroutine swsnl2_fast_avx2

subroutine swsnl3_fast_avx2( &
   mdc, msc, mcgrd, igp, msc4mi, msc4ma, mdc4mi, mdc4ma, &
   idlow, idhgh, isclw, ischg, ishgh, n_is, &
   isp, isp1, ism, ism1, idp, idp1, idm, idm1, &
   cons_pq, dal1, dal2, dal3, jacobi, fachfr, &
   awg1, awg2, awg3, awg4, awg5, awg6, awg7, awg8, &
   af11, spcsig, ac2, ue, sa1, sa2, sfnl, memnl4, &
   up, um, sp1, sp2, sm1, sm2)

   include 'swan_swsnl3_fast_body.inc'

end subroutine swsnl3_fast_avx2

subroutine swsip_same_range_avx2( &
   mdc, msc, mcgrd, nd, ns, ns_ld, nseg, idfirst, idlast, off, seg_len, &
   klo, khi, ac2, imatla, imatda, imatua, imatra, imat5l, imat6u, &
   reps, maxit, inocnv, igp, uniform_range, freq_1d, &
   x, r, da, la, ua, l5, u6, ra, cd, cu, c6, has_neg_mask, neg_mask)

   include 'swan_swsip_same_range_body.inc'

end subroutine swsip_same_range_avx2

subroutine sandl_cart_no_cur_avx2( &
   mdc, msc, mcgrd, isstop, nseg, seg_lo, seg_hi, &
   ind1, ind2, ind3, ind4, ind5, ind6, ind7, ind8, ind9, &
   rdtim_s, cgo_cur, cgo_old, ex1, ex2, e12, ac1, ac2, ac_self, imatra, imatda)

   include 'swan_sandl_cart_body.inc'

end subroutine sandl_cart_no_cur_avx2

subroutine strsd_cached_same_range_avx2( &
   mdc, msc, mcgrd, nd, is_max, nseg, idfirst, idlast, &
   ksx, ksy, st_kc1, iidm, iidp, kspher, full_sect, &
   rdx1_h, rdx2_h, rdy1_h, rdy2_h, pn1, pn2, pnh, tanr, &
   ecos_loc, esin_loc, swp_refr, prop_cgo, ac2, imatla, imatda, imatua, imatra)

   include 'swan_strsd_cached_body.inc'

end subroutine strsd_cached_same_range_avx2

subroutine strsd_rank1_avx2( &
   mdc, msc, mcgrd, nd, is_max, isstop, nseg, idfirst, idlast, &
   st_kc1, iidm, iidp, full_sect, zero_high, pn1, pn2, pnh, &
   ecos_loc, esin_loc, rx, ry, ac2, imatla, imatda, imatua, imatra)

   include 'swan_strsd_rank1_body.inc'

end subroutine strsd_rank1_avx2

subroutine sandl_cart_cur_avx2( &
   mdc, msc, mcgrd, isstop, use_same_seg, nseg_in, seg_lo_in, seg_hi_in, &
   idcmin, idcmax, ind1, ind2, ind3, ind4, ind5, ind6, ind7, ind8, ind9, &
   rdtim_s, u1_p, u2_p, u3_p, u6_p, u7_p, u8_p, u9_p, vo2_p, vo3_p, vo4_p, vo5_p, &
   cgo_cur, cgo_old, ex1, ex2, e12, ac1, ac2, ac_self, imatra, imatda)

   include 'swan_sandl_cart_cur_body.inc'

end subroutine sandl_cart_cur_avx2

subroutine strsd_cached_var_avx2( &
   mdc, msc, mcgrd, is_max, idcmin, idcmax, ksx, ksy, st_kc1, kspher, &
   do_shear, use_cur_cad, rdx1_h, rdx2_h, rdy1_h, rdy2_h, pn1, pn2, pnh, tanr, &
   ecos, esin, cura_full, curb_full, curc_full, curs_full, &
   swp_refr, prop_cgo, ac2, imatla, imatda, imatua, imatra)

   include 'swan_strsd_cached_var_body.inc'

end subroutine strsd_cached_var_avx2

subroutine swcap_vdw_avx2( &
   mdc, msc, isstop, same_range, do_budget, do_wccur, &
   nseg_in, seg_lo_in, seg_hi_in, idcmin, idcmax, &
   grav, ufric, c_k_fac, b_scale, pw1, pw14, &
   kwave, spcsig, cgo, act_int, cas, imatda, dissc1)

   include 'swan_swcap_vdw_body.inc'

end subroutine swcap_vdw_avx2

subroutine sprosd_fast_avx2( &
   mdc, msc, nkw, idfirst, idlast, ik1, ik2, ik3, ik4, ik5, &
   fast_gradk, do_cur, need_cast1, use_sinh_cache, &
   dloc1, rdx1_h, rdx2_h, rdy1_h, rdy2_h, cast2, cast_sum, &
   spcsig, kwave_arr, cgo1, sinh2_v, ecos, esin, &
   dir_refr, dir_cur_s, dir_cur_a, dir_cur_b, dir_cur_c, cas, cad)

   include 'swan_sprosd_fast_body.inc'

end subroutine sprosd_fast_avx2

subroutine swdcta_fast_avx2( &
   mdc, msc, mcgrd, n_pairs, igp, isstop, iddlow, iddtop, e_ld, idcmin, idcmax, &
   beta, frintf, spcsig, cgo1, tri_interp, tri_q1, tri_q2, ac2, imatra, imatda, &
   e, san, sap)

   include 'swan_swdcta_fast_body.inc'

end subroutine swdcta_fast_avx2

subroutine swlta_fast_avx2( &
   mdc, msc, mcgrd, n_scale, igp, isstop, ismax, iddlow, iddtop, idw, first_full, &
   fulcir, same_range, do_budget, do_third, lta_conserve, &
   nseg_in, idfirst_in, idlast_in, idcmin, idcmax, &
   ism, ism1, isp, isp1, ish, ish1, wism, wism1, wisp, wisp1, wish, wish1, &
   pi_val, ddir, sinbph, spcsig, cgo1, tri_s1, tri_s2, ac2, imatra, imatda, redc0, redc1, &
   sa_ld, sa_l, sa3_l)

   include 'swan_swlta_fast_body.inc'

end subroutine swlta_fast_avx2

end module swan_avx2_kernels
