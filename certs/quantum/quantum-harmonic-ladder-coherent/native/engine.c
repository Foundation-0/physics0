#include "engine.h"

static void hermite(const struct grid *g, struct result *r)
{
    const int64_t n = g->degree;
    for (size_t i = 0; i < g->count; ++i) {
        int64_t older = 0, prev = 0, h = 1;
        const int64_t a = 2 * g->p[i], b = 2 * g->q[i] * g->q[i];
        for (int64_t k = 0; k < n; ++k) {
            older = prev;
            prev = h;
            h = a * prev - k * b * older;
        }
        r->x[i] = h;
        r->y[i] = 2 * n * prev;
        r->z[i] = 4 * n * (n - 1) * older;
    }
}

static void trace(const struct grid *g, struct result *r)
{
    for (size_t i = 0; i < g->count; ++i) {
        const int64_t d = g->p[i];
        int64_t sum = 0, top = 0, error = 0;
        for (int64_t level = 0; level < d; ++level) {
            const int64_t ab = level + 1 < d ? level + 1 : 0;
            const int64_t ba = level;
            const int64_t diagonal = ab - ba;
            sum += diagonal;
            if (level + 1 < d)
                error |= diagonal - 1;
            else
                top = diagonal;
        }
        r->x[i] = sum;
        r->y[i] = top;
        r->z[i] = error;
    }
}

static void squeeze(const struct grid *g, struct result *r)
{
    for (size_t i = 0; i < g->count; ++i) {
        const int64_t p2 = g->p[i] * g->p[i], q2 = g->q[i] * g->q[i];
        const int64_t plus = p2 + q2, minus = p2 - q2;
        r->x[i] = plus * plus - minus * minus;
        r->y[i] = 4 * p2 * q2;
        r->z[i] = plus * plus;
    }
}

#if (defined(__x86_64__) || defined(__i386__)) && defined(__GNUC__)
#include <immintrin.h>

#define LANES 4
#define V __m256i
#define ISA __attribute__((target("avx2")))
#define FN(name) name##_avx2
#define OP(name) _mm256_##name
#define SET _mm256_set1_epi64x
#define XOR _mm256_xor_si256
#define LOAD(p) _mm256_loadu_si256((const __m256i *)(p))
#define STORE(p, x) _mm256_storeu_si256((__m256i *)(p), (x))
#define AND _mm256_and_si256
#define OR _mm256_or_si256
#define GT _mm256_cmpgt_epi64
#include "packed.h"

#define LANES 8
#define V __m512i
#define ISA __attribute__((target("avx512f")))
#define FN(name) name##_avx512f
#define OP(name) _mm512_##name
#define SET _mm512_set1_epi64
#define XOR _mm512_xor_si512
#define LOAD(p) _mm512_loadu_si512(p)
#define STORE(p, x) _mm512_storeu_si512((p), (x))
#define AND _mm512_and_si512
#define OR _mm512_or_si512
#define GT(a, b) _mm512_maskz_set1_epi64(_mm512_cmpgt_epi64_mask((a), (b)), -1)
#include "packed.h"
#endif

size_t available(struct engine engines[MAX_ENGINES])
{
    size_t count = 0;
    engines[count++] = (struct engine){"scalar", {hermite, trace, squeeze}};
#if (defined(__x86_64__) || defined(__i386__)) && defined(__GNUC__)
    __builtin_cpu_init();
    if (__builtin_cpu_supports("avx2"))
        engines[count++] = (struct engine){"avx2",
            {hermite_avx2, trace_avx2, squeeze_avx2}};
    if (__builtin_cpu_supports("avx512f"))
        engines[count++] = (struct engine){"avx512f",
            {hermite_avx512f, trace_avx512f, squeeze_avx512f}};
#endif
    return count;
}
