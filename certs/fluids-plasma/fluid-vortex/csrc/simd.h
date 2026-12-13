/* Private to fluid.c. Keep ISA-specific operations inside targeted functions
 * so baseline code can check CPU and OS support before entering them. */
#include <immintrin.h>

#define AVX2 __attribute__((target("avx2")))
#define AVX512 __attribute__((target("avx512f")))

static inline AVX2 __m256i load4(const int32_t *p)
{
    return _mm256_cvtepi32_epi64(_mm_loadu_si128((const __m128i_u *)p));
}

static inline AVX2 void store4(int64_t *p, __m256i v)
{
    _mm256_storeu_si256((__m256i_u *)p, v);
}

static inline AVX512 __m512i load8(const int32_t *p)
{
    return _mm512_cvtepi32_epi64(_mm256_loadu_si256((const __m256i_u *)p));
}

/* Only interior columns have contiguous left and right neighbors.
 * Return the first unprocessed index to the scalar tail. */
static AVX2 size_t grid_avx2(size_t w, const int32_t *u, const int32_t *v,
                            const int32_t *below, const int32_t *above,
                            int64_t *div, int64_t *curl)
{
    size_t i = 1;
    for (; i + 4 < w; i += 4) {
        __m256i a = load4(u + i), b = load4(v + i);
        __m256i ux = _mm256_sub_epi64(load4(u + i + 1), a);
        __m256i vy = _mm256_sub_epi64(load4(above + i), b);
        __m256i vx = _mm256_sub_epi64(b, load4(v + i - 1));
        __m256i uy = _mm256_sub_epi64(a, load4(below + i));
        store4(div + i, _mm256_add_epi64(ux, vy));
        store4(curl + i, _mm256_sub_epi64(vx, uy));
    }
    return i;
}

static AVX512 size_t grid_avx512(size_t w, const int32_t *u, const int32_t *v,
                                const int32_t *below, const int32_t *above,
                                int64_t *div, int64_t *curl)
{
    size_t i = 1;
    for (; i + 8 < w; i += 8) {
        __m512i a = load8(u + i), b = load8(v + i);
        __m512i ux = _mm512_sub_epi64(load8(u + i + 1), a);
        __m512i vy = _mm512_sub_epi64(load8(above + i), b);
        __m512i vx = _mm512_sub_epi64(b, load8(v + i - 1));
        __m512i uy = _mm512_sub_epi64(a, load8(below + i));
        _mm512_storeu_si512(div + i, _mm512_add_epi64(ux, vy));
        _mm512_storeu_si512(curl + i, _mm512_sub_epi64(vx, uy));
    }
    return i;
}

/* Each 64-bit lane contains a sign-extended 32-bit operand. Signed
 * widening multiplication reads its low 32 bits. Stop before a block
 * with invalid data so the scalar loop diagnoses the first bad index. */
static AVX2 size_t pairs_avx2(size_t n, int32_t tx, int32_t ty,
                              const int32_t *x, const int32_t *y, const int32_t *gamma,
                              int64_t *num_x, int64_t *num_y, int64_t *den)
{
    const __m256i a = _mm256_set1_epi64x(tx), b = _mm256_set1_epi64x(ty);
    const __m256i hi = _mm256_set1_epi64x(FV_COORD_MAX);
    const __m256i lo = _mm256_set1_epi64x(-FV_COORD_MAX);
    size_t i = 0;
    for (; i + 4 <= n; i += 4) {
        __m256i s = load4(x + i), t = load4(y + i);
        __m256i dx = _mm256_sub_epi64(a, s), minus_dy = _mm256_sub_epi64(t, b);
        __m256i high = _mm256_or_si256(_mm256_cmpgt_epi64(s, hi), _mm256_cmpgt_epi64(t, hi));
        __m256i low = _mm256_or_si256(_mm256_cmpgt_epi64(lo, s), _mm256_cmpgt_epi64(lo, t));
        __m256i hit = _mm256_cmpeq_epi64(_mm256_or_si256(dx, minus_dy), _mm256_setzero_si256());
        __m256i bad = _mm256_or_si256(hit, _mm256_or_si256(high, low));
        if (!_mm256_testz_si256(bad, bad))
            break;
        __m256i g = load4(gamma + i);
        __m256i xx = _mm256_mul_epi32(dx, dx), yy = _mm256_mul_epi32(minus_dy, minus_dy);
        store4(den + i, _mm256_add_epi64(xx, yy));
        store4(num_x + i, _mm256_mul_epi32(g, minus_dy));
        store4(num_y + i, _mm256_mul_epi32(g, dx));
    }
    return i;
}

static AVX512 size_t pairs_avx512(size_t n, int32_t tx, int32_t ty,
                                  const int32_t *x, const int32_t *y, const int32_t *gamma,
                                  int64_t *num_x, int64_t *num_y, int64_t *den)
{
    const __m512i a = _mm512_set1_epi64(tx), b = _mm512_set1_epi64(ty);
    const __m512i hi = _mm512_set1_epi64(FV_COORD_MAX);
    const __m512i lo = _mm512_set1_epi64(-FV_COORD_MAX);
    size_t i = 0;
    for (; i + 8 <= n; i += 8) {
        __m512i s = load8(x + i), t = load8(y + i);
        __m512i dx = _mm512_sub_epi64(a, s), minus_dy = _mm512_sub_epi64(t, b);
        __mmask8 high = _mm512_cmpgt_epi64_mask(s, hi) | _mm512_cmpgt_epi64_mask(t, hi);
        __mmask8 low = _mm512_cmpgt_epi64_mask(lo, s) | _mm512_cmpgt_epi64_mask(lo, t);
        __mmask8 hit = _mm512_cmpeq_epi64_mask(_mm512_or_si512(dx, minus_dy), _mm512_setzero_si512());
        if (high | low | hit)
            break;
        __m512i g = load8(gamma + i);
        __m512i xx = _mm512_mul_epi32(dx, dx), yy = _mm512_mul_epi32(minus_dy, minus_dy);
        _mm512_storeu_si512(den + i, _mm512_add_epi64(xx, yy));
        _mm512_storeu_si512(num_x + i, _mm512_mul_epi32(g, minus_dy));
        _mm512_storeu_si512(num_y + i, _mm512_mul_epi32(g, dx));
    }
    return i;
}
