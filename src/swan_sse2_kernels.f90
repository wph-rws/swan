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
   af11, spcsig, ac2, ue, sa1, sa2, sfnl, memnl4)

   include 'swan_swsnl3_fast_body.inc'

end subroutine swsnl3_fast_sse2

subroutine swsip_same_range_sse2( &
   mdc, msc, mcgrd, nd, ns, nseg, idfirst, idlast, off, seg_len, &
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

end module swan_sse2_kernels
