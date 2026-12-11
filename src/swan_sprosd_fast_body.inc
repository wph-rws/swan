!     Shared body of sprosd_fast_avx2 and sprosd_fast_sse2.
!     Compiled twice from this single source: once with baseline SSE2
!     (swan_sse2_kernels.f90) and once with 256-bit AVX2 without FMA
!     (swan_avx2_kernels.f90).
   integer, intent(in) :: mdc, msc, nkw, idfirst, idlast
   integer, intent(in) :: ik1, ik2, ik3, ik4, ik5
   logical, intent(in) :: fast_gradk, do_cur, need_cast1, use_sinh_cache
   real, intent(in) :: dloc1, rdx1_h, rdx2_h, rdy1_h, rdy2_h, cast2, cast_sum
   real, intent(in) :: spcsig(msc), kwave_arr(msc, nkw), cgo1(msc), sinh2_v(msc)
   real, intent(in) :: ecos(mdc), esin(mdc)
   real, intent(in) :: dir_refr(mdc), dir_cur_s(mdc), dir_cur_a(mdc), dir_cur_b(mdc), dir_cur_c(mdc)
   real, intent(inout) :: cas(mdc, msc), cad(mdc, msc)

   real :: cast1_v(64), dcdx_v(64), dcdy_v(64), refr_coef_v(64), cast5_v(64)
   integer :: is, id, id1, id2, id_wrap
   real :: vlsinh, kd1, refr_coef, kloc1, kloc2, kloc3, kloc4, kloc5
   real :: cloc1, cloc2, cloc3, cloc4, cloc5
   real :: refr_dx, refr_dy, cas_val, cas_base, cast5, cast1

   id1 = idfirst
   id2 = min(idlast, mdc)
   id_wrap = max(0, idlast - mdc)

   if (fast_gradk) then
      if (need_cast1) then
         if (use_sinh_cache) then
            !$omp simd private(vlsinh, refr_coef)
            do is = 1, msc
               vlsinh = sinh2_v(is)
               refr_coef = spcsig(is) / vlsinh
               cast1_v(is) = kwave_arr(is, ik1) * refr_coef
            end do
         else
            do is = 1, msc
               kd1 = min(30., kwave_arr(is, ik1) * dloc1)
               vlsinh = sinh(2. * kd1)
               refr_coef = spcsig(is) / vlsinh
               cast1_v(is) = kwave_arr(is, ik1) * refr_coef
            end do
         end if
      else
         cast1_v(1:msc) = 0.
      end if
      !$omp simd private(kloc1, kloc2, kloc3, kloc4, kloc5, cloc1, cloc2, cloc3, cloc4, cloc5)
      do is = 1, msc
         kloc1 = kwave_arr(is, ik1)
         kloc2 = kwave_arr(is, ik2)
         kloc3 = kwave_arr(is, ik3)
         kloc4 = kwave_arr(is, ik4)
         kloc5 = kwave_arr(is, ik5)
         cloc1 = spcsig(is) / kloc1
         cloc2 = spcsig(is) / kloc2
         cloc3 = spcsig(is) / kloc3
         cloc4 = spcsig(is) / kloc4
         cloc5 = spcsig(is) / kloc5
         dcdx_v(is) = rdx1_h * (cloc5 - cloc2) + rdx2_h * (cloc4 - cloc3)
         dcdy_v(is) = rdy1_h * (cloc5 - cloc2) + rdy2_h * (cloc4 - cloc3)
         refr_coef_v(is) = cgo1(is) / cloc1
         cast5_v(is) = cgo1(is) * kloc1
      end do
      if (.not. do_cur) then
         do is = 1, msc
            refr_coef = refr_coef_v(is)
            refr_dx = dcdx_v(is)
            refr_dy = dcdy_v(is)
            cas_val = cast1_v(is) * cast2
            !$omp simd
            do id = id1, id2
               cad(id, is) = refr_coef * (esin(id) * refr_dx - ecos(id) * refr_dy)
               cas(id, is) = cas_val
            end do
            if (id_wrap .gt. 0) then
               !$omp simd
               do id = 1, id_wrap
                  cad(id, is) = refr_coef * (esin(id) * refr_dx - ecos(id) * refr_dy)
                  cas(id, is) = cas_val
               end do
            end if
         end do
      else
         do is = 1, msc
            refr_coef = refr_coef_v(is)
            refr_dx = dcdx_v(is)
            refr_dy = dcdy_v(is)
            cas_base = cast1_v(is) * cast_sum
            cast5 = cast5_v(is)
            !$omp simd
            do id = id1, id2
               cas(id, is) = cas_base - cast5 * dir_cur_s(id)
               cad(id, is) = refr_coef * (esin(id) * refr_dx - ecos(id) * refr_dy) + &
                  dir_cur_a(id) + dir_cur_b(id) - dir_cur_c(id)
            end do
            if (id_wrap .gt. 0) then
               !$omp simd
               do id = 1, id_wrap
                  cas(id, is) = cas_base - cast5 * dir_cur_s(id)
                  cad(id, is) = refr_coef * (esin(id) * refr_dx - ecos(id) * refr_dy) + &
                     dir_cur_a(id) + dir_cur_b(id) - dir_cur_c(id)
               end do
            end if
         end do
      end if
   else
      if (use_sinh_cache) then
         !$omp simd private(vlsinh)
         do is = 1, msc
            vlsinh = sinh2_v(is)
            refr_coef_v(is) = spcsig(is) / vlsinh
            cast1_v(is) = kwave_arr(is, ik1) * refr_coef_v(is)
            cast5_v(is) = cgo1(is) * kwave_arr(is, ik1)
         end do
      else
         do is = 1, msc
            kd1 = min(30., kwave_arr(is, ik1) * dloc1)
            vlsinh = sinh(2. * kd1)
            refr_coef_v(is) = spcsig(is) / vlsinh
            cast1_v(is) = kwave_arr(is, ik1) * refr_coef_v(is)
            cast5_v(is) = cgo1(is) * kwave_arr(is, ik1)
         end do
      end if
      if (.not. do_cur) then
         do is = 1, msc
            refr_coef = refr_coef_v(is)
            cast1 = cast1_v(is)
            cas_val = cast1 * cast2
            !$omp simd
            do id = id1, id2
               cad(id, is) = refr_coef * dir_refr(id)
               cas(id, is) = cas_val
            end do
            if (id_wrap .gt. 0) then
               !$omp simd
               do id = 1, id_wrap
                  cad(id, is) = refr_coef * dir_refr(id)
                  cas(id, is) = cas_val
               end do
            end if
         end do
      else
         do is = 1, msc
            refr_coef = refr_coef_v(is)
            cas_base = cast1_v(is) * cast_sum
            cast5 = cast5_v(is)
            !$omp simd
            do id = id1, id2
               cas(id, is) = cas_base - cast5 * dir_cur_s(id)
               cad(id, is) = refr_coef * dir_refr(id) + dir_cur_a(id) + dir_cur_b(id) - dir_cur_c(id)
            end do
            if (id_wrap .gt. 0) then
               !$omp simd
               do id = 1, id_wrap
                  cas(id, is) = cas_base - cast5 * dir_cur_s(id)
                  cad(id, is) = refr_coef * dir_refr(id) + dir_cur_a(id) + dir_cur_b(id) - dir_cur_c(id)
               end do
            end if
         end do
      end if
   end if
