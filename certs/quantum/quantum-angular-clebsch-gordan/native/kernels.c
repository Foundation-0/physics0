#include "engine.h"

static int bad_projection(int64_t j, int64_t m)
{
    return m < -j || m > j || (j - m) % 2 != 0;
}

static void scalar_from(const Batch *batch, int64_t *dst, size_t i)
{
    int64_t *const *v = batch->col;
    if (batch->terms == 0) {
        for (; i < batch->n; ++i) {
            const int64_t a = v[0][i], m = v[1][i], b = v[2][i];
            const int64_t n = v[3][i], c = v[4][i], p = v[5][i];
            const int64_t d = a >= b ? a - b : b - a;
            const int triangle = c < d || c > a + b;
            const int invalid = bad_projection(a, m) || bad_projection(b, n)
                || bad_projection(c, p);
            dst[i] = triangle | (m + n != p) * 2 | ((a + b + c) % 2) * 4
                | invalid * 8;
        }
    } else {
        for (; i < batch->n; ++i) {
            int64_t sum = 0;
            for (int k = 0; k < 2 * batch->terms; k += 2)
                sum += v[k][i] * v[k+1][i];
            dst[i] = sum;
        }
    }
}

static void scalar(const Batch *batch, int64_t *dst)
{
    scalar_from(batch, dst, 0);
}

#if defined(__x86_64__) || defined(__i386__)
#include <immintrin.h>

#define AVX2 __attribute__((target("avx2")))
#define AVX512F __attribute__((target("avx512f")))

AVX2 static inline __m256i load4(const int64_t *p)
{
    return _mm256_loadu_si256((const __m256i_u *)p);
}

/* A negative (j +/- m) has its high bit set. Both have the same low bit.
   Combining all six differences therefore needs only one range test and
   one parity test to obtain the complete local obstruction bit. */
AVX2 static inline __m256i bounds4(__m256i j, __m256i m)
{
    return _mm256_or_si256(_mm256_sub_epi64(j, m), _mm256_add_epi64(j, m));
}

AVX2 static inline __m256i classify4(int64_t *const *v, size_t i)
{
    const __m256i a = load4(v[0]+i), m = load4(v[1]+i);
    const __m256i b = load4(v[2]+i), n = load4(v[3]+i);
    const __m256i c = load4(v[4]+i), p = load4(v[5]+i);
    const __m256i ab = _mm256_add_epi64(a, b);
    const __m256i triangle = _mm256_or_si256(_mm256_cmpgt_epi64(c, ab),
        _mm256_or_si256(_mm256_cmpgt_epi64(a, _mm256_add_epi64(b, c)),
                        _mm256_cmpgt_epi64(b, _mm256_add_epi64(a, c))));
    const __m256i ok = _mm256_cmpeq_epi64(_mm256_add_epi64(m, n), p);
    const __m256i total = _mm256_add_epi64(ab, c);
    const __m256i local = _mm256_or_si256(bounds4(a, m),
        _mm256_or_si256(bounds4(b, n), bounds4(c, p)));
    const __m256i invalid = _mm256_or_si256(_mm256_srli_epi64(local, 63), local);
    const __m256i low = _mm256_or_si256(
        _mm256_and_si256(triangle, _mm256_set1_epi64x(1)),
        _mm256_andnot_si256(ok, _mm256_set1_epi64x(2)));
    const __m256i high = _mm256_or_si256(
        _mm256_and_si256(_mm256_slli_epi64(total, 2), _mm256_set1_epi64x(4)),
        _mm256_and_si256(_mm256_slli_epi64(invalid, 3), _mm256_set1_epi64x(8)));
    return _mm256_or_si256(low, high);
}

/* For x = x0 + 2^32 x1 and y = y0 + 2^32 y1 with unsigned limbs,
   xy = x0*y0 + 2^32 (x0*y1 + x1*y0) mod 2^64. This also gives the
   signed product's bits. The parser proves that each signed product and
   partial sum fits. Narrow batches use a single signed widening multiply. */
AVX2 static inline __m256i multiply4(__m256i x, __m256i y)
{
    const __m256i cross = _mm256_add_epi64(
        _mm256_mul_epu32(_mm256_srli_epi64(x, 32), y),
        _mm256_mul_epu32(x, _mm256_srli_epi64(y, 32)));
    return _mm256_add_epi64(_mm256_mul_epu32(x, y), _mm256_slli_epi64(cross, 32));
}

AVX2 static void avx2(const Batch *batch, int64_t *dst)
{
    int64_t *const *v = batch->col;
    size_t i = 0;
    if (batch->terms == 0) {
        for (; i + 4 <= batch->n; i += 4)
            _mm256_storeu_si256((__m256i_u *)(dst+i), classify4(v, i));
    } else if (batch->wide) {
        for (; i + 4 <= batch->n; i += 4) {
            __m256i sum = _mm256_setzero_si256();
            for (int k = 0; k < 2 * batch->terms; k += 2)
                sum = _mm256_add_epi64(sum,
                    multiply4(load4(v[k]+i), load4(v[k+1]+i)));
            _mm256_storeu_si256((__m256i_u *)(dst+i), sum);
        }
    } else {
        for (; i + 4 <= batch->n; i += 4) {
            __m256i sum = _mm256_setzero_si256();
            for (int k = 0; k < 2 * batch->terms; k += 2)
                sum = _mm256_add_epi64(sum,
                    _mm256_mul_epi32(load4(v[k]+i), load4(v[k+1]+i)));
            _mm256_storeu_si256((__m256i_u *)(dst+i), sum);
        }
    }
    scalar_from(batch, dst, i);
}

AVX512F static inline __m512i classify8(int64_t *const *v, size_t i)
{
    const __m512i a = _mm512_loadu_si512(v[0]+i), m = _mm512_loadu_si512(v[1]+i);
    const __m512i b = _mm512_loadu_si512(v[2]+i), n = _mm512_loadu_si512(v[3]+i);
    const __m512i c = _mm512_loadu_si512(v[4]+i), p = _mm512_loadu_si512(v[5]+i);
    const __m512i ab = _mm512_add_epi64(a, b);
    const __mmask8 triangle = _mm512_cmpgt_epi64_mask(c, ab)
        | _mm512_cmpgt_epi64_mask(_mm512_abs_epi64(_mm512_sub_epi64(a, b)), c);
    const __mmask8 projection = _mm512_cmpneq_epi64_mask(_mm512_add_epi64(m, n), p);
    const __m512i total = _mm512_add_epi64(ab, c);
    const __m512i parity = _mm512_or_si512(_mm512_xor_si512(a, m),
        _mm512_or_si512(_mm512_xor_si512(b, n), _mm512_xor_si512(c, p)));
    const __mmask8 invalid = _mm512_cmpgt_epi64_mask(_mm512_abs_epi64(m), a)
        | _mm512_cmpgt_epi64_mask(_mm512_abs_epi64(n), b)
        | _mm512_cmpgt_epi64_mask(_mm512_abs_epi64(p), c)
        | _mm512_test_epi64_mask(parity, _mm512_set1_epi64(1));
    const __m512i low = _mm512_or_si512(_mm512_maskz_set1_epi64(triangle, 1),
                                         _mm512_maskz_set1_epi64(projection, 2));
    const __m512i high = _mm512_or_si512(_mm512_maskz_set1_epi64(invalid, 8),
        _mm512_and_si512(_mm512_slli_epi64(total, 2), _mm512_set1_epi64(4)));
    return _mm512_or_si512(low, high);
}

AVX512F static inline __m512i multiply8(__m512i x, __m512i y)
{
    const __m512i cross = _mm512_add_epi64(
        _mm512_mul_epu32(_mm512_srli_epi64(x, 32), y),
        _mm512_mul_epu32(x, _mm512_srli_epi64(y, 32)));
    return _mm512_add_epi64(_mm512_mul_epu32(x, y), _mm512_slli_epi64(cross, 32));
}

AVX512F static void avx512f(const Batch *batch, int64_t *dst)
{
    int64_t *const *v = batch->col;
    size_t i = 0;
    if (batch->terms == 0) {
        for (; i + 8 <= batch->n; i += 8)
            _mm512_storeu_si512(dst+i, classify8(v, i));
    } else if (batch->wide) {
        for (; i + 8 <= batch->n; i += 8) {
            __m512i sum = _mm512_setzero_si512();
            for (int k = 0; k < 2 * batch->terms; k += 2)
                sum = _mm512_add_epi64(sum, multiply8(
                    _mm512_loadu_si512(v[k]+i), _mm512_loadu_si512(v[k+1]+i)));
            _mm512_storeu_si512(dst+i, sum);
        }
    } else {
        for (; i + 8 <= batch->n; i += 8) {
            __m512i sum = _mm512_setzero_si512();
            for (int k = 0; k < 2 * batch->terms; k += 2)
                sum = _mm512_add_epi64(sum, _mm512_mul_epi32(
                    _mm512_loadu_si512(v[k]+i), _mm512_loadu_si512(v[k+1]+i)));
            _mm512_storeu_si512(dst+i, sum);
        }
    }
    scalar_from(batch, dst, i);
}
#endif

/* Return all usable backends in increasing preference order. */
size_t dispatch(Engine engines[3])
{
    size_t n = 0;
    engines[n++] = (Engine){"scalar", scalar};
#if defined(__x86_64__) || defined(__i386__)
    __builtin_cpu_init();
    if (__builtin_cpu_supports("avx2"))
        engines[n++] = (Engine){"avx2", avx2};
    if (__builtin_cpu_supports("avx512f"))
        engines[n++] = (Engine){"avx512f", avx512f};
#endif
    return n;
}
