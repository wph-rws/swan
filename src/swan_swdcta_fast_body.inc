!     Shared body of swdcta_fast_avx2 and swdcta_fast_sse2.
!     Compiled twice from this single source: once with baseline SSE2
!     (swan_sse2_kernels.f90) and once with 256-bit AVX2 without FMA
!     (swan_avx2_kernels.f90).
   integer, intent(in) :: mdc, msc, mcgrd, n_pairs, igp, isstop, iddlow, iddtop, e_ld
   integer, intent(in) :: idcmin(msc), idcmax(msc)
   real, intent(in) :: beta, frintf
   real, intent(in) :: spcsig(msc), cgo1(msc)
   real, intent(in) :: tri_interp(n_pairs, 2), tri_q1(n_pairs), tri_q2(n_pairs)
   real, intent(in) :: ac2(mdc, msc, mcgrd)
   real, intent(inout) :: imatra(mdc, msc), imatda(mdc, msc)
   real, intent(inout) :: e(e_ld, msc), san(e_ld, msc), sap(e_ld, msc)

   integer :: iddum, idfirst, idlast, is, is1, is2, is3, id, j
   real :: sig1, sig2, sig3, fsig1, fsig2, wis, omw, q1, q2
   real :: e1, e2, e3, stri1, stri2, bcg

   iddum = iddlow
   do while (iddum .le. iddtop)
      idfirst = modulo(iddum - 1, mdc) + 1
      idlast = min(mdc, idfirst + (iddtop - iddum))

      do is = 1, msc
         !$omp simd
         do id = idfirst, idlast
            e(id, is) = ac2(id, is, igp) * spcsig(is)
            san(id, is) = 0.
            sap(id, is) = 0.
         end do
      end do

      j = 0
      do is1 = 1, msc
         sig1 = spcsig(is1)
         fsig1 = frintf * sig1
         do is2 = is1 + 1, msc
            sig2 = spcsig(is2)
            sig3 = sig2 - sig1
            j = j + 1
            if (sig3 .gt. spcsig(1)) then
               wis = tri_interp(j, 1)
               omw = 1. - wis
               is3 = int(tri_interp(j, 2))
               q1 = tri_q1(j)
               q2 = tri_q2(j)
               fsig2 = frintf * sig2
               !$omp simd private(e1, e2, e3, stri1, stri2)
               do id = idfirst, idlast
                  e1 = e(id, is1)
                  e2 = e(id, is2)
                  e3 = omw * e(id, is3) + wis * e(id, is3 + 1)
                  stri1 = (q1 * e3) * e1
                  stri2 = (q2 * e3) * e2

                  san(id, is1) = san(id, is1) + stri1 * fsig2
                  sap(id, is1) = sap(id, is1) + stri2 * fsig2
                  san(id, is2) = san(id, is2) + stri2 * fsig1
                  sap(id, is2) = sap(id, is2) + stri1 * fsig1
               end do
            end if
         end do
      end do
      iddum = iddum + (idlast - idfirst + 1)
   end do

   do is = 1, isstop
      bcg = beta * cgo1(is)
      iddum = idcmin(is)
      do while (iddum .le. idcmax(is))
         idfirst = modulo(iddum - 1, mdc) + 1
         idlast = min(mdc, idfirst + (idcmax(is) - iddum))
         !$omp simd
         do id = idfirst, idlast
            imatra(id, is) = imatra(id, is) + bcg * sap(id, is)
            imatda(id, is) = imatda(id, is) + bcg * san(id, is) / max(1.e-18, ac2(id, is, igp))
         end do
         iddum = iddum + (idlast - idfirst + 1)
      end do
   end do
