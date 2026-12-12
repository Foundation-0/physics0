#include "yee.h"

#if !defined(YEE_SCALAR_ONLY) && (defined(__x86_64__) || defined(__i386__)) && \
    (defined(__GNUC__) || defined(__clang__))
#define HAVE_VECTOR_PATHS
#include <immintrin.h>
#endif

/* Every expression for twice the next field fits comfortably in int64_t.
 * Test before narrowing, even in a scalar tail of a vectorized row. */
static inline int store_half(int32_t *dst, int64_t twice)
{
    if (twice % 2 || twice < 2LL * INT32_MIN || twice > 2LL * INT32_MAX)
        return 1;
    *dst = (int32_t)(twice / 2);
    return 0;
}

#define TARGET
#define PATH(name) scalar_##name
#include "stencil.inc"

#ifdef HAVE_VECTOR_PATHS
/* For signed twice-value z, exactly representable results have
 * z + 2^32 in {0, 2, ..., 2^33 - 2}. OR biased values across a step.
 * Bit zero and every bit above bit 32 must be clear in every lane.
 * Only the low 32 bits of each shifted lane are written back. */
#define BIAS (1LL << 32)
#define INVALID_BITS (~((1LL << 33) - 2))

#define TARGET __attribute__((target("avx2")))
#define PATH(name) avx2_##name
#define LANES 4
#define VEC __m256i
#define ZERO _mm256_setzero_si256

static TARGET inline VEC avx2_read(const int32_t *p)
{
    return _mm256_cvtepi32_epi64(_mm_loadu_si128((const __m128i_u *)p));
}

static TARGET inline VEC avx2_half(int32_t *p, VEC twice)
{
    VEC shifted = _mm256_srli_epi64(twice, 1);
    VEC order = _mm256_setr_epi32(0, 2, 4, 6, 0, 0, 0, 0);
    VEC narrow = _mm256_permutevar8x32_epi32(shifted, order);
    _mm_storeu_si128((__m128i_u *)p, _mm256_castsi256_si128(narrow));
    return twice + _mm256_set1_epi64x(BIAS);
}

static TARGET inline int avx2_invalid(VEC flags)
{
    return !_mm256_testz_si256(flags, _mm256_set1_epi64x(INVALID_BITS));
}

static TARGET inline void avx2_write(int64_t *p, VEC value)
{
    _mm256_storeu_si256((__m256i_u *)p, value);
}

#include "stencil.inc"

#define TARGET __attribute__((target("avx512f")))
#define PATH(name) avx512_##name
#define LANES 8
#define VEC __m512i
#define ZERO _mm512_setzero_si512

static TARGET inline VEC avx512_read(const int32_t *p)
{
    return _mm512_cvtepi32_epi64(_mm256_loadu_si256((const __m256i_u *)p));
}

static TARGET inline VEC avx512_half(int32_t *p, VEC twice)
{
    __m256i narrow = _mm512_cvtepi64_epi32(_mm512_srli_epi64(twice, 1));
    _mm256_storeu_si256((__m256i_u *)p, narrow);
    return twice + _mm512_set1_epi64(BIAS);
}

static TARGET inline int avx512_invalid(VEC flags)
{
    return _mm512_test_epi64_mask(flags, _mm512_set1_epi64(INVALID_BITS)) != 0;
}

static TARGET inline void avx512_write(int64_t *p, VEC value)
{
    _mm512_storeu_si512(p, value);
}

#include "stencil.inc"
#endif

unsigned yee_supported(void)
{
    unsigned paths = YEE_SCALAR;
#ifdef HAVE_VECTOR_PATHS
    if (__builtin_cpu_supports("avx2"))
        paths |= YEE_AVX2;
    if (__builtin_cpu_supports("avx512f"))
        paths |= YEE_AVX512F;
#endif
    return paths;
}

static int check(unsigned isa, size_t nx, size_t ny)
{
    if (!nx || !ny || nx > PTRDIFF_MAX / sizeof(int64_t) / ny)
        return YEE_INVALID;
    if (!(isa & yee_supported()) || (isa & (isa - 1)))
        return YEE_UNSUPPORTED;
    return YEE_OK;
}

int yee_run(unsigned isa, size_t nx, size_t ny, size_t steps,
            int32_t *hx, int32_t *hy, int32_t *ez)
{
    if (!hx || !hy || !ez || hx == hy || hx == ez || hy == ez)
        return YEE_INVALID;
    int status = check(isa, nx, ny);
    if (status)
        return status;
#ifdef HAVE_VECTOR_PATHS
    if (isa == YEE_AVX512F)
        return avx512_run(nx, nx * ny, steps, hx, hy, ez);
    if (isa == YEE_AVX2)
        return avx2_run(nx, nx * ny, steps, hx, hy, ez);
#endif
    return scalar_run(nx, nx * ny, steps, hx, hy, ez);
}

int yee_div(unsigned isa, size_t nx, size_t ny,
            const int32_t *hx, const int32_t *hy, int64_t *out)
{
    if (!hx || !hy || !out || (const void *)out == hx || (const void *)out == hy)
        return YEE_INVALID;
    int status = check(isa, nx, ny);
    if (status)
        return status;
#ifdef HAVE_VECTOR_PATHS
    if (isa == YEE_AVX512F)
        return avx512_div(nx, nx * ny, hx, hy, out);
    if (isa == YEE_AVX2)
        return avx2_div(nx, nx * ny, hx, hy, out);
#endif
    return scalar_div(nx, nx * ny, hx, hy, out);
}
