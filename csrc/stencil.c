#include "stencil.h"

#include <stddef.h>

#if !defined(TC_SCALAR_ONLY) && (defined(__x86_64__) || defined(__i386__)) && \
    (defined(__GNUC__) || defined(__clang__))
#define TC_SIMD 1
#include <immintrin.h>
#else
#define TC_SIMD 0
#endif

int tc_supported(int isa)
{
    switch (isa) {
    case TC_SCALAR: return 1;
#if TC_SIMD
    case TC_AVX2: return __builtin_cpu_supports("avx2") != 0;
    case TC_AVX512F: return __builtin_cpu_supports("avx512f") != 0;
#endif
    default: return 0;
    }
}

static int valid_shape(int w, int h)
{
    return w > 0 && h > 0 && w <= TC_MAX_CELLS / h;
}

static int overlap(const void *p, size_t np, const void *q, size_t nq)
{
    uintptr_t a = (uintptr_t)p, b = (uintptr_t)q;
    return a <= b ? b - a < np : a - b < nq;
}

static inline int bounded(int n, const int32_t *u, const int32_t *v)
{
    /* TC_LIMIT is a low-bit mask. Unsigned magnitudes handle INT32_MIN.
       Include both operands to catch even a wrapped sum of magnitudes. */
    uint32_t bits = 0;
    for (int i = 0; i < n; i++) {
        uint32_t a = u[i] < 0 ? 0u - (uint32_t)u[i] : (uint32_t)u[i];
        uint32_t b = v[i] < 0 ? 0u - (uint32_t)v[i] : (uint32_t)v[i];
        bits |= a | b | (a + b);
    }
    return bits <= TC_LIMIT;
}

/*
 * Each undirected edge transports the sum and difference modes with
 * truncation toward zero. Reversing the edge negates both integer fluxes.
 * Each mode updates by a convex combination of its old neighbors and self,
 * since the weights are symmetric and at most 1/8 and 1/16 respectively.
 * Hence max(|u+v|,|u-v|) = |u|+|v| stays bounded. Differences are at most
 * 2*TC_LIMIT and combining four fluxes with a cell fits easily in int32_t.
 */
static inline void cell(int x, int row, int north, int south, int w,
                        const int32_t *u, const int32_t *v,
                        int32_t *out_u, int32_t *out_v)
{
    int i = row + x;
    int adjacent[4] = {x ? i - 1 : row + w - 1, x + 1 < w ? i + 1 : row,
                       north + x, south + x};
    int32_t a = 0, b = 0;
    for (int k = 0; k < 4; k++) {
        int j = adjacent[k];
        int32_t du = u[j] - u[i], dv = v[j] - v[i];
        a += (du + dv) / 16;
        b += (du - dv) / 32;
    }
    out_u[i] = u[i] + a + b;
    out_v[i] = v[i] + a - b;
}

static void scalar(int w, int h, const int32_t *u, const int32_t *v,
                   int32_t *out_u, int32_t *out_v)
{
    for (int row = 0; row < h*w; row += w) {
        int north = row ? row - w : (h - 1)*w;
        int south = row + w < h*w ? row + w : 0;
        for (int x = 0; x < w; x++)
            cell(x, row, north, south, w, u, v, out_u, out_v);
    }
}

#if TC_SIMD
/*
 * Instantiate the same vector algorithm at both lane widths. Signed right
 * shifts round down. Biasing negative differences by divisor - 1 gives
 * truncation toward zero, including at exact negative multiples.
 * Only full interior vectors are loaded, with scalar wrap cells and tail.
 */
#define DEFINE_KERNEL(NAME, ISA, V, LANES, LOAD, STORE, SPLAT, ADD, SUB, AND, SHR) \
__attribute__((target(ISA)))                                                     \
static inline void NAME##_edge(const int32_t *u, const int32_t *v, int j,         \
                               V plus, V minus, V *a, V *b)                       \
{                                                                                 \
    V x = LOAD((const void *)(u + j)), y = LOAD((const void *)(v + j));           \
    V dp = SUB(ADD(x, y), plus), dm = SUB(SUB(x, y), minus);                      \
    V bp = AND(SHR(dp, 31), SPLAT(15)), bm = AND(SHR(dm, 31), SPLAT(31));         \
    *a = ADD(*a, SHR(ADD(dp, bp), 4));                                            \
    *b = ADD(*b, SHR(ADD(dm, bm), 5));                                            \
}                                                                                 \
                                                                                  \
__attribute__((target(ISA)))                                                     \
static void NAME(int w, int h, const int32_t *u, const int32_t *v,                \
                 int32_t *out_u, int32_t *out_v)                                  \
{                                                                                 \
    for (int row = 0; row < h*w; row += w) {                                      \
        int north = row ? row - w : (h - 1)*w;                                    \
        int south = row + w < h*w ? row + w : 0;                                  \
        cell(0, row, north, south, w, u, v, out_u, out_v);                         \
        int x = 1;                                                                \
        for (; x + LANES < w; x += LANES) {                                       \
            int i = row + x;                                                      \
            V f = LOAD((const void *)(u + i)), g = LOAD((const void *)(v + i));   \
            V p = ADD(f, g), m = SUB(f, g), a = SPLAT(0), b = SPLAT(0);            \
            NAME##_edge(u, v, i - 1, p, m, &a, &b);                               \
            NAME##_edge(u, v, i + 1, p, m, &a, &b);                               \
            NAME##_edge(u, v, north + x, p, m, &a, &b);                           \
            NAME##_edge(u, v, south + x, p, m, &a, &b);                           \
            STORE((void *)(out_u + i), ADD(f, ADD(a, b)));                        \
            STORE((void *)(out_v + i), ADD(g, SUB(a, b)));                        \
        }                                                                         \
        for (; x < w; x++)                                                        \
            cell(x, row, north, south, w, u, v, out_u, out_v);                     \
    }                                                                             \
}

DEFINE_KERNEL(avx2, "avx2", __m256i, 8, _mm256_loadu_si256, _mm256_storeu_si256,
              _mm256_set1_epi32, _mm256_add_epi32, _mm256_sub_epi32,
              _mm256_and_si256, _mm256_srai_epi32)

DEFINE_KERNEL(avx512f, "avx512f", __m512i, 16, _mm512_loadu_si512, _mm512_storeu_si512,
              _mm512_set1_epi32, _mm512_add_epi32, _mm512_sub_epi32,
              _mm512_and_si512, _mm512_srai_epi32)
#undef DEFINE_KERNEL
#endif

int tc_step(int isa, int w, int h, const int32_t *u, const int32_t *v,
            int32_t *out_u, int32_t *out_v)
{
    if (!valid_shape(w, h) || !u || !v || !out_u || !out_v)
        return TC_ARGUMENT;
    size_t bytes = (size_t)(w*h) * sizeof(*u);
    if (overlap(out_u, bytes, out_v, bytes) ||
        overlap(out_u, bytes, u, bytes) || overlap(out_u, bytes, v, bytes) ||
        overlap(out_v, bytes, u, bytes) || overlap(out_v, bytes, v, bytes))
        return TC_ARGUMENT;
    if (!tc_supported(isa))
        return TC_UNSUPPORTED;
    if (!bounded(w*h, u, v))
        return TC_RANGE;

    switch (isa) {
#if TC_SIMD
    case TC_AVX2: avx2(w, h, u, v, out_u, out_v); break;
    case TC_AVX512F: avx512f(w, h, u, v, out_u, out_v); break;
#endif
    default: scalar(w, h, u, v, out_u, out_v); break;
    }
    return TC_OK;
}

int tc_verify(int w, int h, const int32_t *u, const int32_t *v,
              const int32_t *out_u, const int32_t *out_v, int64_t delta[3])
{
    if (!valid_shape(w, h) || !u || !v || !out_u || !out_v || !delta)
        return TC_ARGUMENT;
    int n = w*h;
    size_t bytes = (size_t)n * sizeof(*u);
    if (overlap(delta, 3*sizeof(*delta), u, bytes) ||
        overlap(delta, 3*sizeof(*delta), v, bytes) ||
        overlap(delta, 3*sizeof(*delta), out_u, bytes) ||
        overlap(delta, 3*sizeof(*delta), out_v, bytes))
        return TC_ARGUMENT;
    if (!bounded(n, u, v) || !bounded(n, out_u, out_v))
        return TC_RANGE;

    /* Each sum of squares is at most 2^22 * (2^20 - 1)^2 < 2^62. */
    int64_t du = 0, dv = 0, gain = 0;
    for (int i = 0; i < n; i++) {
        int64_t a = u[i], b = v[i], c = out_u[i], d = out_v[i];
        du += c - a;
        dv += d - b;
        gain += a*a + b*b - c*c - d*d;
    }
    delta[0] = du;
    delta[1] = dv;
    delta[2] = gain;
    if (du || dv)
        return TC_DRIFT;
    return gain < 0 ? TC_ENTROPY : TC_OK;
}

int tc_check_step(int w, int h, const int32_t *u, const int32_t *v,
                  const int32_t *out_u, const int32_t *out_v, int64_t delta[3])
{
    int status = tc_verify(w, h, u, v, out_u, out_v, delta);
    if (status != TC_OK)
        return status;

    /* Check both mode balances directly, independently of the kernels. */
    for (int i = 0; i < w*h; i++) {
        int r = i / w, c = i % w;
        int neighbors[4] = {r*w + (c + 1) % w, r*w + (c + w - 1) % w,
                            ((r + 1) % h)*w + c, ((r + h - 1) % h)*w + c};
        for (int s = -1; s <= 1; s += 2) {
            int64_t initial = u[i] + s*v[i], final = out_u[i] + s*out_v[i];
            int64_t outgoing = 0;
            for (int k = 0; k < 4; k++) {
                int j = neighbors[k];
                int64_t other = u[j] + s*v[j];
                outgoing += (initial - other) / (s > 0 ? 16 : 32);
            }
            if (initial - final != 2*outgoing)
                return TC_MISMATCH;
        }
    }
    return TC_OK;
}
