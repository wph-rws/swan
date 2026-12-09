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
   real, intent(inout) :: ue(msc4mi:msc4ma, mdc4mi:mdc4ma)
   real, intent(inout) :: sa1(msc4mi:msc4ma, mdc4mi:mdc4ma)
   real, intent(inout) :: sa2(msc4mi:msc4ma, mdc4mi:mdc4ma)
   real, intent(inout) :: sfnl(msc4mi:msc4ma, mdc4mi:mdc4ma)
   real, intent(inout) :: imatra(mdc, msc), imatda(mdc, msc)
   real, intent(inout) :: up(64, 64), um(64, 64)
   error stop 'swsnl2_fast_avx2 called without AVX2 support'
end subroutine swsnl2_fast_avx2

subroutine swsnl3_fast_avx2( &
   mdc, msc, mcgrd, igp, msc4mi, msc4ma, mdc4mi, mdc4ma, &
   idlow, idhgh, isclw, ischg, ishgh, n_is, &
   isp, isp1, ism, ism1, idp, idp1, idm, idm1, &
   cons_pq, dal1, dal2, dal3, jacobi, fachfr, &
   awg1, awg2, awg3, awg4, awg5, awg6, awg7, awg8, &
   af11, spcsig, ac2, ue, sa1, sa2, sfnl, memnl4)
   integer, intent(in) :: mdc, msc, mcgrd, igp, msc4mi, msc4ma, mdc4mi, mdc4ma
   integer, intent(in) :: idlow, idhgh, isclw, ischg, ishgh, n_is
   integer, intent(in) :: isp, isp1, ism, ism1, idp, idp1, idm, idm1
   real, intent(in) :: cons_pq, dal1, dal2, dal3, jacobi, fachfr
   real, intent(in) :: awg1, awg2, awg3, awg4, awg5, awg6, awg7, awg8
   real, intent(in) :: af11(msc4mi:msc4ma), spcsig(msc), ac2(mdc, msc, mcgrd)
   real, intent(inout) :: ue(msc4mi:msc4ma, mdc4mi:mdc4ma)
   real, intent(inout) :: sa1(msc4mi:msc4ma, mdc4mi:mdc4ma)
   real, intent(inout) :: sa2(msc4mi:msc4ma, mdc4mi:mdc4ma)
   real, intent(inout) :: sfnl(msc4mi:msc4ma, mdc4mi:mdc4ma)
   real, intent(inout) :: memnl4(mdc, msc, mcgrd)
   error stop 'swsnl3_fast_avx2 called without AVX2 support'
end subroutine swsnl3_fast_avx2

subroutine swsip_same_range_avx2( &
   mdc, msc, mcgrd, nd, ns, nseg, idfirst, idlast, off, seg_len, &
   klo, khi, ac2, imatla, imatda, imatua, imatra, imat5l, imat6u, &
   reps, maxit, inocnv, igp, uniform_range, freq_1d, &
   x, r, da, la, ua, l5, u6, ra, cd, cu, c6, has_neg_mask, neg_mask)
   integer, intent(in) :: mdc, msc, mcgrd, nd, ns, nseg
   integer, intent(in) :: idfirst(2), idlast(2), off(2), seg_len(2)
   integer, intent(in) :: klo(ns), khi(ns), maxit, igp
   logical, intent(in) :: uniform_range, freq_1d, has_neg_mask
   real, intent(in) :: reps
   real, intent(inout) :: ac2(mdc, msc, mcgrd)
   real, intent(in) :: imatla(mdc, msc), imatda(mdc, msc), imatua(mdc, msc)
   real, intent(in) :: imatra(mdc, msc), imat5l(mdc, msc), imat6u(mdc, msc)
   integer, intent(inout) :: inocnv
   real, intent(inout) :: x(0:ns + 1, 0:nd + 1), r(0:ns + 1, 0:nd + 1)
   real, intent(inout) :: da(0:ns + 1, 0:nd + 1), la(0:ns + 1, 0:nd + 1), ua(0:ns + 1, 0:nd + 1)
   real, intent(inout) :: l5(0:ns + 1, 0:nd + 1), u6(0:ns + 1, 0:nd + 1), ra(0:ns + 1, 0:nd + 1)
   real, intent(inout) :: cd(0:ns + 1, 0:nd + 1), cu(0:ns + 1, 0:nd + 1), c6(0:ns + 1, 0:nd + 1)
   integer(int64), intent(out) :: neg_mask
   neg_mask = 0_int64
   error stop 'swsip_same_range_avx2 called without AVX2 support'
end subroutine swsip_same_range_avx2

end module swan_avx2_kernels
