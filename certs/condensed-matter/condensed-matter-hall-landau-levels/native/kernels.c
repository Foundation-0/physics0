#include "kernels.h"

static uint64_t gap_row(const Table *a, size_t i)
{
    int64_t p = a->col[P][i], q = a->col[Q][i], r = a->col[R][i];
    int64_t s = a->col[S][i], t = a->col[T][i];
    return (r == s*q + t*p && -q < 2*t && 2*t < q && t + a->col[MIRROR][i] == 0)
        ? UINT64_MAX : 0;
}

static uint64_t hall_row(const Table *a, size_t i)
{
    int64_t u = a->col[U][i], v = a->col[V][i], d = a->col[D][i];
    int64_t x = a->col[X][i], y = a->col[Y][i];
    return (a->col[H][i] > 0 && d > 0 && u*u + v*v == d &&
            u*x - v*y == d && u*y + v*x == 0)
        ? UINT64_MAX : 0;
}

static void scalar_gaps(const Table *a, size_t n, uint64_t *out)
{
    for (size_t i = 0; i < n; ++i)
        out[i] = gap_row(a, i);
}

static void scalar_hall(const Table *a, size_t n, uint64_t *out)
{
    for (size_t i = 0; i < n; ++i)
        out[i] = hall_row(a, i);
}

#if (defined(__x86_64__) || defined(__i386__)) && (defined(__GNUC__) || defined(__clang__))
#define HAVE_TARGETS 1
#include <immintrin.h>

#define AVX2 __attribute__((target("avx2")))
#define AVX512F __attribute__((target("avx512f")))

/* Signed widening multiplication uses the low half of each 64-bit lane.
   The largest absolute sum of two products is 2*10^12. */
static AVX2 __m256i four(const int64_t *p)
{
    return _mm256_loadu_si256((const __m256i *)(const void *)p);
}

static AVX2 void avx2_gaps(const Table *a, size_t n, uint64_t *out)
{
    const __m256i zero = _mm256_setzero_si256();
    size_t i = 0;
    for (; i + 4 <= n; i += 4) {
        __m256i p = four(a->col[P]+i), q = four(a->col[Q]+i);
        __m256i r = four(a->col[R]+i), s = four(a->col[S]+i);
        __m256i t = four(a->col[T]+i), m = four(a->col[MIRROR]+i);
        __m256i sum = _mm256_add_epi64(_mm256_mul_epi32(s,q), _mm256_mul_epi32(t,p));
        __m256i twice = _mm256_add_epi64(t, t);
        __m256i ok = _mm256_cmpeq_epi64(r, sum);
        ok = _mm256_and_si256(ok, _mm256_cmpgt_epi64(q, twice));
        ok = _mm256_and_si256(ok, _mm256_cmpgt_epi64(twice, _mm256_sub_epi64(zero,q)));
        ok = _mm256_and_si256(ok, _mm256_cmpeq_epi64(_mm256_add_epi64(t,m), zero));
        _mm256_storeu_si256((__m256i *)(void *)(out+i), ok);
    }
    for (; i < n; ++i)
        out[i] = gap_row(a, i);
}

static AVX2 void avx2_hall(const Table *a, size_t n, uint64_t *out)
{
    const __m256i zero = _mm256_setzero_si256();
    size_t i = 0;
    for (; i + 4 <= n; i += 4) {
        __m256i u = four(a->col[U]+i), v = four(a->col[V]+i);
        __m256i x = four(a->col[X]+i), y = four(a->col[Y]+i);
        __m256i h = four(a->col[H]+i), d = four(a->col[D]+i);
        __m256i diag = _mm256_sub_epi64(_mm256_mul_epi32(u,x), _mm256_mul_epi32(v,y));
        __m256i off = _mm256_add_epi64(_mm256_mul_epi32(u,y), _mm256_mul_epi32(v,x));
        __m256i det = _mm256_add_epi64(_mm256_mul_epi32(u,u), _mm256_mul_epi32(v,v));
        __m256i ok = _mm256_and_si256(_mm256_cmpgt_epi64(d,zero), _mm256_cmpgt_epi64(h,zero));
        ok = _mm256_and_si256(ok, _mm256_cmpeq_epi64(det,d));
        ok = _mm256_and_si256(ok, _mm256_cmpeq_epi64(diag,d));
        ok = _mm256_and_si256(ok, _mm256_cmpeq_epi64(off,zero));
        _mm256_storeu_si256((__m256i *)(void *)(out+i), ok);
    }
    for (; i < n; ++i)
        out[i] = hall_row(a, i);
}

static AVX512F void avx512_gaps(const Table *a, size_t n, uint64_t *out)
{
    const __m512i zero = _mm512_setzero_si512();
    size_t i = 0;
    for (; i + 8 <= n; i += 8) {
        __m512i p = _mm512_loadu_si512(a->col[P]+i), q = _mm512_loadu_si512(a->col[Q]+i);
        __m512i r = _mm512_loadu_si512(a->col[R]+i), s = _mm512_loadu_si512(a->col[S]+i);
        __m512i t = _mm512_loadu_si512(a->col[T]+i), m = _mm512_loadu_si512(a->col[MIRROR]+i);
        __m512i sum = _mm512_add_epi64(_mm512_mul_epi32(t,p), _mm512_mul_epi32(s,q));
        __m512i twice = _mm512_add_epi64(t,t);
        __mmask8 ok = _mm512_cmpeq_epi64_mask(sum,r);
        ok &= _mm512_cmpgt_epi64_mask(q,twice);
        ok &= _mm512_cmpgt_epi64_mask(twice,_mm512_sub_epi64(zero,q));
        ok &= _mm512_cmpeq_epi64_mask(_mm512_add_epi64(t,m), zero);
        _mm512_storeu_si512(out+i, _mm512_maskz_set1_epi64(ok, -1));
    }
    for (; i < n; ++i)
        out[i] = gap_row(a, i);
}

static AVX512F void avx512_hall(const Table *a, size_t n, uint64_t *out)
{
    const __m512i zero = _mm512_setzero_si512();
    size_t i = 0;
    for (; i + 8 <= n; i += 8) {
        __m512i u = _mm512_loadu_si512(a->col[U]+i), v = _mm512_loadu_si512(a->col[V]+i);
        __m512i x = _mm512_loadu_si512(a->col[X]+i), y = _mm512_loadu_si512(a->col[Y]+i);
        __m512i h = _mm512_loadu_si512(a->col[H]+i), d = _mm512_loadu_si512(a->col[D]+i);
        __m512i det = _mm512_add_epi64(_mm512_mul_epi32(u,u), _mm512_mul_epi32(v,v));
        __m512i diag = _mm512_sub_epi64(_mm512_mul_epi32(u,x), _mm512_mul_epi32(v,y));
        __m512i off = _mm512_add_epi64(_mm512_mul_epi32(u,y), _mm512_mul_epi32(v,x));
        __mmask8 ok = _mm512_cmpgt_epi64_mask(h,zero) & _mm512_cmpgt_epi64_mask(d,zero);
        ok &= _mm512_cmpeq_epi64_mask(det,d);
        ok &= _mm512_cmpeq_epi64_mask(diag,d);
        ok &= _mm512_cmpeq_epi64_mask(off,zero);
        _mm512_storeu_si512(out+i, _mm512_maskz_set1_epi64(ok, -1));
    }
    for (; i < n; ++i)
        out[i] = hall_row(a, i);
}
#endif

size_t detect_engines(Engine engines[MAX_ENGINES])
{
    size_t count = 0;
    engines[count++] = (Engine){"scalar", scalar_gaps, scalar_hall};
#ifdef HAVE_TARGETS
    __builtin_cpu_init();
    if (__builtin_cpu_supports("avx2"))
        engines[count++] = (Engine){"AVX2", avx2_gaps, avx2_hall};
    if (__builtin_cpu_supports("avx512f"))
        engines[count++] = (Engine){"AVX-512F", avx512_gaps, avx512_hall};
#endif
    return count;
}
