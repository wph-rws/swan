/*
 * 8x4 and 4x4 in-register AVX2 transpose helpers for SWAN's AVX2 leaf kernels.
 *
 * Compiled as a standalone static C library with -mavx2 -mno-fma
 * -ffp-contract=off (and only called behind avx2_enabled). Replaces
 * gfortran's 4-column strided SIMD gather loops that lower to 16x vpermd
 * on Port 5 with unpack/shuffle register transposes (zero vpermd).
 * Multi-matrix SWSIP gathers are fused into one call to amortise Windows x64
 * ABI XMM6..XMM15 callee-save overhead and vzeroupper.
 */
#include <immintrin.h>
#include <stddef.h>

static inline void transpose_8x4_f32(
    __m256 r0, __m256 r1, __m256 r2, __m256 r3,
    __m128 *c0, __m128 *c1, __m128 *c2, __m128 *c3,
    __m128 *c4, __m128 *c5, __m128 *c6, __m128 *c7)
{
    __m256 t0 = _mm256_unpacklo_ps(r0, r1);
    __m256 t1 = _mm256_unpackhi_ps(r0, r1);
    __m256 t2 = _mm256_unpacklo_ps(r2, r3);
    __m256 t3 = _mm256_unpackhi_ps(r2, r3);
    __m256 q0 = _mm256_shuffle_ps(t0, t2, 0x44);
    __m256 q1 = _mm256_shuffle_ps(t0, t2, 0xEE);
    __m256 q2 = _mm256_shuffle_ps(t1, t3, 0x44);
    __m256 q3 = _mm256_shuffle_ps(t1, t3, 0xEE);
    *c0 = _mm256_castps256_ps128(q0);
    *c1 = _mm256_castps256_ps128(q1);
    *c2 = _mm256_castps256_ps128(q2);
    *c3 = _mm256_castps256_ps128(q3);
    *c4 = _mm256_extractf128_ps(q0, 1);
    *c5 = _mm256_extractf128_ps(q1, 1);
    *c6 = _mm256_extractf128_ps(q2, 1);
    *c7 = _mm256_extractf128_ps(q3, 1);
}

static inline void transpose_4x4_f32(
    __m128 r0, __m128 r1, __m128 r2, __m128 r3,
    __m128 *c0, __m128 *c1, __m128 *c2, __m128 *c3)
{
    __m128 t0 = _mm_unpacklo_ps(r0, r1);
    __m128 t1 = _mm_unpackhi_ps(r0, r1);
    __m128 t2 = _mm_unpacklo_ps(r2, r3);
    __m128 t3 = _mm_unpackhi_ps(r2, r3);
    *c0 = _mm_movelh_ps(t0, t2);
    *c1 = _mm_movehl_ps(t2, t0);
    *c2 = _mm_movelh_ps(t1, t3);
    *c3 = _mm_movehl_ps(t3, t1);
}

static inline __attribute__((always_inline)) void transpose_one_avx2(
    const float *restrict src, int src_ld,
    float *restrict dst, int dst_ld,
    int n_rows, int n_cols)
{
    int r = 0;
    for (; r + 8 <= n_rows; r += 8) {
        const float *s = src + r;
        float *d = dst + (size_t)r * (size_t)dst_ld;
        int c = 0;
        for (; c + 4 <= n_cols; c += 4) {
            __m256 r0 = _mm256_loadu_ps(s + (size_t)(c + 0) * src_ld);
            __m256 r1 = _mm256_loadu_ps(s + (size_t)(c + 1) * src_ld);
            __m256 r2 = _mm256_loadu_ps(s + (size_t)(c + 2) * src_ld);
            __m256 r3 = _mm256_loadu_ps(s + (size_t)(c + 3) * src_ld);
            __m128 c0, c1, c2, c3, c4, c5, c6, c7;
            transpose_8x4_f32(r0, r1, r2, r3, &c0, &c1, &c2, &c3, &c4, &c5, &c6, &c7);
            _mm_storeu_ps(d + (size_t)0 * dst_ld + c, c0);
            _mm_storeu_ps(d + (size_t)1 * dst_ld + c, c1);
            _mm_storeu_ps(d + (size_t)2 * dst_ld + c, c2);
            _mm_storeu_ps(d + (size_t)3 * dst_ld + c, c3);
            _mm_storeu_ps(d + (size_t)4 * dst_ld + c, c4);
            _mm_storeu_ps(d + (size_t)5 * dst_ld + c, c5);
            _mm_storeu_ps(d + (size_t)6 * dst_ld + c, c6);
            _mm_storeu_ps(d + (size_t)7 * dst_ld + c, c7);
        }
        for (; c < n_cols; c++) {
            const float *sr = s + (size_t)c * src_ld;
            for (int k = 0; k < 8; k++) d[(size_t)k * dst_ld + c] = sr[k];
        }
    }
    for (; r + 4 <= n_rows; r += 4) {
        const float *s = src + r;
        float *d = dst + (size_t)r * (size_t)dst_ld;
        int c = 0;
        for (; c + 4 <= n_cols; c += 4) {
            __m128 r0 = _mm_loadu_ps(s + (size_t)(c + 0) * src_ld);
            __m128 r1 = _mm_loadu_ps(s + (size_t)(c + 1) * src_ld);
            __m128 r2 = _mm_loadu_ps(s + (size_t)(c + 2) * src_ld);
            __m128 r3 = _mm_loadu_ps(s + (size_t)(c + 3) * src_ld);
            __m128 c0, c1, c2, c3;
            transpose_4x4_f32(r0, r1, r2, r3, &c0, &c1, &c2, &c3);
            _mm_storeu_ps(d + (size_t)0 * dst_ld + c, c0);
            _mm_storeu_ps(d + (size_t)1 * dst_ld + c, c1);
            _mm_storeu_ps(d + (size_t)2 * dst_ld + c, c2);
            _mm_storeu_ps(d + (size_t)3 * dst_ld + c, c3);
        }
        for (; c < n_cols; c++) {
            const float *sr = s + (size_t)c * src_ld;
            for (int k = 0; k < 4; k++) d[(size_t)k * dst_ld + c] = sr[k];
        }
    }
    for (; r < n_rows; r++) {
        const float *s = src + r;
        float *d = dst + (size_t)r * (size_t)dst_ld;
        for (int c = 0; c < n_cols; c++) {
            d[c] = s[(size_t)c * src_ld];
        }
    }
}

static inline __attribute__((always_inline)) void transpose_rsum_one_avx2(
    const float *restrict src, int src_ld,
    float *restrict dst, int dst_ld,
    int n_rows, int n_cols,
    float *restrict rsum_v)
{
    int r = 0;
    for (; r + 8 <= n_rows; r += 8) {
        const float *s = src + r;
        float *d = dst + (size_t)r * (size_t)dst_ld;
        int c = 0;
        for (; c + 4 <= n_cols; c += 4) {
            __m256 r0 = _mm256_loadu_ps(s + (size_t)(c + 0) * src_ld);
            __m256 r1 = _mm256_loadu_ps(s + (size_t)(c + 1) * src_ld);
            __m256 r2 = _mm256_loadu_ps(s + (size_t)(c + 2) * src_ld);
            __m256 r3 = _mm256_loadu_ps(s + (size_t)(c + 3) * src_ld);
            __m128 c0, c1, c2, c3, c4, c5, c6, c7;
            transpose_8x4_f32(r0, r1, r2, r3, &c0, &c1, &c2, &c3, &c4, &c5, &c6, &c7);
            _mm_storeu_ps(d + (size_t)0 * dst_ld + c, c0);
            _mm_storeu_ps(d + (size_t)1 * dst_ld + c, c1);
            _mm_storeu_ps(d + (size_t)2 * dst_ld + c, c2);
            _mm_storeu_ps(d + (size_t)3 * dst_ld + c, c3);
            _mm_storeu_ps(d + (size_t)4 * dst_ld + c, c4);
            _mm_storeu_ps(d + (size_t)5 * dst_ld + c, c5);
            _mm_storeu_ps(d + (size_t)6 * dst_ld + c, c6);
            _mm_storeu_ps(d + (size_t)7 * dst_ld + c, c7);
            __m128 acc = _mm_loadu_ps(rsum_v + c);
            acc = _mm_add_ps(acc, _mm_mul_ps(c0, c0));
            acc = _mm_add_ps(acc, _mm_mul_ps(c1, c1));
            acc = _mm_add_ps(acc, _mm_mul_ps(c2, c2));
            acc = _mm_add_ps(acc, _mm_mul_ps(c3, c3));
            acc = _mm_add_ps(acc, _mm_mul_ps(c4, c4));
            acc = _mm_add_ps(acc, _mm_mul_ps(c5, c5));
            acc = _mm_add_ps(acc, _mm_mul_ps(c6, c6));
            acc = _mm_add_ps(acc, _mm_mul_ps(c7, c7));
            _mm_storeu_ps(rsum_v + c, acc);
        }
        for (; c < n_cols; c++) {
            const float *sr = s + (size_t)c * src_ld;
            float acc = rsum_v[c];
            for (int k = 0; k < 8; k++) {
                float v = sr[k];
                d[(size_t)k * dst_ld + c] = v;
                acc += v * v;
            }
            rsum_v[c] = acc;
        }
    }
    for (; r + 4 <= n_rows; r += 4) {
        const float *s = src + r;
        float *d = dst + (size_t)r * (size_t)dst_ld;
        int c = 0;
        for (; c + 4 <= n_cols; c += 4) {
            __m128 r0 = _mm_loadu_ps(s + (size_t)(c + 0) * src_ld);
            __m128 r1 = _mm_loadu_ps(s + (size_t)(c + 1) * src_ld);
            __m128 r2 = _mm_loadu_ps(s + (size_t)(c + 2) * src_ld);
            __m128 r3 = _mm_loadu_ps(s + (size_t)(c + 3) * src_ld);
            __m128 c0, c1, c2, c3;
            transpose_4x4_f32(r0, r1, r2, r3, &c0, &c1, &c2, &c3);
            _mm_storeu_ps(d + (size_t)0 * dst_ld + c, c0);
            _mm_storeu_ps(d + (size_t)1 * dst_ld + c, c1);
            _mm_storeu_ps(d + (size_t)2 * dst_ld + c, c2);
            _mm_storeu_ps(d + (size_t)3 * dst_ld + c, c3);
            __m128 acc = _mm_loadu_ps(rsum_v + c);
            acc = _mm_add_ps(acc, _mm_mul_ps(c0, c0));
            acc = _mm_add_ps(acc, _mm_mul_ps(c1, c1));
            acc = _mm_add_ps(acc, _mm_mul_ps(c2, c2));
            acc = _mm_add_ps(acc, _mm_mul_ps(c3, c3));
            _mm_storeu_ps(rsum_v + c, acc);
        }
        for (; c < n_cols; c++) {
            const float *sr = s + (size_t)c * src_ld;
            float acc = rsum_v[c];
            for (int k = 0; k < 4; k++) {
                float v = sr[k];
                d[(size_t)k * dst_ld + c] = v;
                acc += v * v;
            }
            rsum_v[c] = acc;
        }
    }
    for (; r < n_rows; r++) {
        const float *s = src + r;
        float *d = dst + (size_t)r * (size_t)dst_ld;
        for (int c = 0; c < n_cols; c++) {
            float v = s[(size_t)c * src_ld];
            d[c] = v;
            rsum_v[c] += v * v;
        }
    }
}

void swan_transpose_f32_avx2(
    const float *restrict src, int src_ld,
    float *restrict dst, int dst_ld,
    int n_rows, int n_cols)
{
    transpose_one_avx2(src, src_ld, dst, dst_ld, n_rows, n_cols);
}

void swan_swsip_gather5_avx2(
    int mdc, int ns, int ns_ld, int nseg,
    const int *restrict idfirst, const int *restrict off, const int *restrict seg_len,
    const float *restrict ac2, const float *restrict imatda,
    const float *restrict imatla, const float *restrict imatua, const float *restrict imatra,
    float *restrict x1, float *restrict da1, float *restrict la1,
    float *restrict ua1, float *restrict ra1, float *restrict rsum_v)
{
    for (int iseg = 0; iseg < nseg; iseg++) {
        int id0 = idfirst[iseg] - 1;
        size_t k0 = (size_t)off[iseg] * (size_t)ns_ld;
        int slen = seg_len[iseg];
        transpose_one_avx2(ac2 + id0, mdc, x1 + k0, ns_ld, slen, ns);
        transpose_one_avx2(imatda + id0, mdc, da1 + k0, ns_ld, slen, ns);
        transpose_one_avx2(imatla + id0, mdc, la1 + k0, ns_ld, slen, ns);
        transpose_one_avx2(imatua + id0, mdc, ua1 + k0, ns_ld, slen, ns);
        transpose_rsum_one_avx2(imatra + id0, mdc, ra1 + k0, ns_ld, slen, ns, rsum_v);
    }
}

void swan_swsip_gather7_avx2(
    int mdc, int ns, int ns_ld, int nseg, int do_rsum,
    const int *restrict idfirst, const int *restrict off, const int *restrict seg_len,
    const float *restrict ac2, const float *restrict imatda,
    const float *restrict imatla, const float *restrict imatua,
    const float *restrict imat5l, const float *restrict imat6u, const float *restrict imatra,
    float *restrict x1, float *restrict da1, float *restrict la1, float *restrict ua1,
    float *restrict l51, float *restrict u61, float *restrict ra1, float *restrict rsum_v)
{
    for (int iseg = 0; iseg < nseg; iseg++) {
        int id0 = idfirst[iseg] - 1;
        size_t k0 = (size_t)off[iseg] * (size_t)ns_ld;
        int slen = seg_len[iseg];
        transpose_one_avx2(ac2 + id0, mdc, x1 + k0, ns_ld, slen, ns);
        transpose_one_avx2(imatda + id0, mdc, da1 + k0, ns_ld, slen, ns);
        transpose_one_avx2(imatla + id0, mdc, la1 + k0, ns_ld, slen, ns);
        transpose_one_avx2(imatua + id0, mdc, ua1 + k0, ns_ld, slen, ns);
        transpose_one_avx2(imat5l + id0, mdc, l51 + k0, ns_ld, slen, ns);
        transpose_one_avx2(imat6u + id0, mdc, u61 + k0, ns_ld, slen, ns);
        if (do_rsum) {
            transpose_rsum_one_avx2(imatra + id0, mdc, ra1 + k0, ns_ld, slen, ns, rsum_v);
        } else {
            transpose_one_avx2(imatra + id0, mdc, ra1 + k0, ns_ld, slen, ns);
        }
    }
}

void swan_scatter_min_avx2(
    const float *restrict x1, int x_ld,
    float *restrict ac2, int mdc,
    int ns, int nseg,
    const int *restrict idfirst, const int *restrict off, const int *restrict seg_len,
    float *restrict xmin_v)
{
    for (int iseg = 0; iseg < nseg; iseg++) {
        const float *x = x1 + (size_t)off[iseg] * (size_t)x_ld;
        float *ac = ac2 + (idfirst[iseg] - 1);
        int slen = seg_len[iseg];
        int s = 0;
        for (; s + 8 <= ns; s += 8) {
            __m256 vmin = _mm256_loadu_ps(xmin_v + s);
            float *d = ac + (size_t)s * (size_t)mdc;
            int k = 0;
            for (; k + 4 <= slen; k += 4) {
                __m256 r0 = _mm256_loadu_ps(x + (size_t)(k + 0) * x_ld + s);
                __m256 r1 = _mm256_loadu_ps(x + (size_t)(k + 1) * x_ld + s);
                __m256 r2 = _mm256_loadu_ps(x + (size_t)(k + 2) * x_ld + s);
                __m256 r3 = _mm256_loadu_ps(x + (size_t)(k + 3) * x_ld + s);
                vmin = _mm256_min_ps(vmin, _mm256_min_ps(_mm256_min_ps(r0, r1), _mm256_min_ps(r2, r3)));
                __m128 c0, c1, c2, c3, c4, c5, c6, c7;
                transpose_8x4_f32(r0, r1, r2, r3, &c0, &c1, &c2, &c3, &c4, &c5, &c6, &c7);
                _mm_storeu_ps(d + (size_t)0 * mdc + k, c0);
                _mm_storeu_ps(d + (size_t)1 * mdc + k, c1);
                _mm_storeu_ps(d + (size_t)2 * mdc + k, c2);
                _mm_storeu_ps(d + (size_t)3 * mdc + k, c3);
                _mm_storeu_ps(d + (size_t)4 * mdc + k, c4);
                _mm_storeu_ps(d + (size_t)5 * mdc + k, c5);
                _mm_storeu_ps(d + (size_t)6 * mdc + k, c6);
                _mm_storeu_ps(d + (size_t)7 * mdc + k, c7);
            }
            for (; k < slen; k++) {
                const float *xr = x + (size_t)k * x_ld + s;
                __m256 rv = _mm256_loadu_ps(xr);
                vmin = _mm256_min_ps(vmin, rv);
                for (int i = 0; i < 8; i++) d[(size_t)i * mdc + k] = xr[i];
            }
            _mm256_storeu_ps(xmin_v + s, vmin);
        }
        for (; s + 4 <= ns; s += 4) {
            __m128 vmin = _mm_loadu_ps(xmin_v + s);
            float *d = ac + (size_t)s * (size_t)mdc;
            int k = 0;
            for (; k + 4 <= slen; k += 4) {
                __m128 r0 = _mm_loadu_ps(x + (size_t)(k + 0) * x_ld + s);
                __m128 r1 = _mm_loadu_ps(x + (size_t)(k + 1) * x_ld + s);
                __m128 r2 = _mm_loadu_ps(x + (size_t)(k + 2) * x_ld + s);
                __m128 r3 = _mm_loadu_ps(x + (size_t)(k + 3) * x_ld + s);
                vmin = _mm_min_ps(vmin, _mm_min_ps(_mm_min_ps(r0, r1), _mm_min_ps(r2, r3)));
                __m128 c0, c1, c2, c3;
                transpose_4x4_f32(r0, r1, r2, r3, &c0, &c1, &c2, &c3);
                _mm_storeu_ps(d + (size_t)0 * mdc + k, c0);
                _mm_storeu_ps(d + (size_t)1 * mdc + k, c1);
                _mm_storeu_ps(d + (size_t)2 * mdc + k, c2);
                _mm_storeu_ps(d + (size_t)3 * mdc + k, c3);
            }
            for (; k < slen; k++) {
                const float *xr = x + (size_t)k * x_ld + s;
                __m128 rv = _mm_loadu_ps(xr);
                vmin = _mm_min_ps(vmin, rv);
                for (int i = 0; i < 4; i++) d[(size_t)i * mdc + k] = xr[i];
            }
            _mm_storeu_ps(xmin_v + s, vmin);
        }
        for (; s < ns; s++) {
            float vmin = xmin_v[s];
            float *d = ac + (size_t)s * (size_t)mdc;
            for (int k = 0; k < slen; k++) {
                float v = x[(size_t)k * x_ld + s];
                d[k] = v;
                if (v < vmin) vmin = v;
            }
            xmin_v[s] = vmin;
        }
    }
}
