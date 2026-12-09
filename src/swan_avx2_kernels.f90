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
!     SSE2. The kernel bodies are shared with swan_sse2_kernels.f90 via
!     swan_swsnl2_fast_body.inc and swan_swsip_same_range_body.inc.
!
   use, intrinsic :: iso_c_binding, only: c_int
   use, intrinsic :: iso_fortran_env, only: int64
   implicit none
   private
   public :: avx2_enabled, init_avx2_kernels
   public :: swsnl2_fast_avx2, swsnl3_fast_avx2, swsip_same_range_avx2

   logical, protected :: avx2_enabled = .false.

   interface
      integer(c_int) function c_cpu_has_avx2() bind(c, name='swan_cpu_has_avx2')
         import :: c_int
      end function c_cpu_has_avx2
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
   af11, spcsig, ac2, ue, sa1, sa2, sfnl, memnl4)

   include 'swan_swsnl3_fast_body.inc'

end subroutine swsnl3_fast_avx2

subroutine swsip_same_range_avx2( &
   mdc, msc, mcgrd, nd, ns, nseg, idfirst, idlast, off, seg_len, &
   klo, khi, ac2, imatla, imatda, imatua, imatra, imat5l, imat6u, &
   reps, maxit, inocnv, igp, uniform_range, freq_1d, &
   x, r, da, la, ua, l5, u6, ra, cd, cu, c6, has_neg_mask, neg_mask)

   include 'swan_swsip_same_range_body.inc'

end subroutine swsip_same_range_avx2

end module swan_avx2_kernels
