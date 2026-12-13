#include "kernel.h"

#if defined(__GNUC__) && !defined(__clang__)
#define SCALAR __attribute__((optimize("no-tree-vectorize")))
#else
#define SCALAR
#endif

static void SCALAR eos_scalar(const struct fractions *in, struct values *out, size_t end)
{
    for (size_t i = 0; i < end; ++i) {
        int64_t p = in->p[i], q = in->q[i], n = in->n[i];
        int64_t a = q*q, b = p*q, c = p*p;
        out->cs[i] = 3 * (q*a + p*a + q*c - p*c);
        out->py[i] = 2*q*(a+b+c) + (q-p)*(a+2*b+3*c);
        /* Multiply the CS numerator by the coefficients of (1-x)^-3.
           The final two terms also give zero for negative indices at n=2. */
        out->series[i] = (n*(n+1) + (n-1)*n + (n-2)*(n-1) - (n-3)*(n-2)) / 2;
        out->formula[i] = n*n + n - 2;
    }
}

static void SCALAR graph_scalar(const struct cuts *cuts, const uint32_t *bits,
                                uint32_t *classes, size_t count)
{
    for (size_t i = 0; i < count; ++i) {
        uint32_t pass = 1;
        size_t k = 0;
        for (; k < cuts->intact; ++k)
            pass &= (bits[i] & cuts->mask[k]) != 0;
        uint32_t connected = pass;
        for (; k < cuts->total; ++k)
            pass &= (bits[i] & cuts->mask[k]) != 0;
        classes[i] = connected + pass;
    }
}

#if defined(__x86_64__) || defined(__i386__)
#include <immintrin.h>

#define AVX2 __attribute__((target("avx2")))
#define AVX512 __attribute__((target("avx512f")))

/* Each signed low dword product widens to a qword. Both factors fit
   since 6*q^2 <= 6*2^28 and n+1 <= 2^30+1. No packed 64x64 multiply.
   On a short final block, repeat lanes to keep the whole vector in bounds. */
static void AVX2 eos_256(const struct fractions *in, struct values *out, size_t end)
{
    const __m256i one = _mm256_set1_epi64x(1), two = one + one;
    if (end < 4) {
        eos_scalar(in, out, end);
        return;
    }
    for (size_t i = 0; i < end; i += 4) {
        if (i + 4 > end)
            i = end - 4;
        __m256i p = _mm256_loadu_si256((const __m256i *)(in->p + i));
        __m256i q = _mm256_loadu_si256((const __m256i *)(in->q + i));
        __m256i n = _mm256_loadu_si256((const __m256i *)(in->n + i));
        __m256i a = _mm256_mul_epi32(q, q);
        __m256i b = _mm256_mul_epi32(p, q);
        __m256i c = _mm256_mul_epi32(p, p);
        __m256i sc = _mm256_mul_epi32(q + p, a) + _mm256_mul_epi32(q - p, c);
        __m256i vc = _mm256_mul_epi32(q - p, a + b + b + c + c + c);
        __m256i py = _mm256_mul_epi32(q + q, a + b + c) + vc;
        __m256i sum = _mm256_mul_epi32(n + one, n) + _mm256_mul_epi32(n, n - one)
                    + _mm256_mul_epi32(n - one, n - two)
                    - _mm256_mul_epi32(n - two, n - two - one);
        _mm256_storeu_si256((__m256i *)(out->cs + i), sc + sc + sc);
        _mm256_storeu_si256((__m256i *)(out->py + i), py);
        _mm256_storeu_si256((__m256i *)(out->series + i), _mm256_srli_epi64(sum, 1));
        _mm256_storeu_si256((__m256i *)(out->formula + i), _mm256_mul_epi32(n, n) + n - two);
    }
}

static void AVX512 eos_512(const struct fractions *in, struct values *out, size_t end)
{
    const __m512i one = _mm512_set1_epi64(1), two = one + one;
    if (end < 8) {
        eos_scalar(in, out, end);
        return;
    }
    for (size_t i = 0; i < end; i += 8) {
        if (i + 8 > end)
            i = end - 8;
        __m512i p = _mm512_loadu_si512(in->p + i);
        __m512i q = _mm512_loadu_si512(in->q + i);
        __m512i n = _mm512_loadu_si512(in->n + i);
        __m512i a = _mm512_mul_epi32(q, q);
        __m512i b = _mm512_mul_epi32(p, q);
        __m512i c = _mm512_mul_epi32(p, p);
        __m512i sc = _mm512_mul_epi32(q, a) + _mm512_mul_epi32(p, a + b - c);
        __m512i u = a + b + c;
        __m512i py = _mm512_mul_epi32(q + q, u) + _mm512_mul_epi32(q - p, u + b + c + c);
        __m512i sum = _mm512_mul_epi32(n, n + one) + _mm512_mul_epi32(n - one, n)
                    + _mm512_mul_epi32(n - two, n - one)
                    - _mm512_mul_epi32(n - two - one, n - two);
        _mm512_storeu_si512(out->cs + i, sc + sc + sc);
        _mm512_storeu_si512(out->py + i, py);
        _mm512_storeu_si512(out->series + i, _mm512_srli_epi64(sum, 1));
        _mm512_storeu_si512(out->formula + i, _mm512_mul_epi32(n, n) + n - two);
    }
}

static void AVX2 graph_256(const struct cuts *cuts, const uint32_t *bits,
                           uint32_t *classes, size_t count)
{
    const __m256i zero = _mm256_setzero_si256();
    size_t i = 0;
    for (; i + 8 <= count; i += 8) {
        __m256i g = _mm256_loadu_si256((const __m256i *)(bits + i));
        __m256i pass = _mm256_set1_epi32(1);
        __m256i connected = zero;
        size_t k = 0;
        for (int stage = 0; stage < 2; ++stage) {
            size_t bound = stage == 0 ? cuts->intact : cuts->total;
            for (; k < bound; ++k) {
                __m256i cut = _mm256_set1_epi32((int)cuts->mask[k]);
                __m256i misses = _mm256_cmpeq_epi32(_mm256_and_si256(g, cut), zero);
                pass = _mm256_andnot_si256(misses, pass);
            }
            if (stage == 0)
                connected = pass;
        }
        _mm256_storeu_si256((__m256i *)(classes + i), _mm256_add_epi32(connected, pass));
    }
    graph_scalar(cuts, bits+i, classes+i, count-i);
}

static void AVX512 graph_512(const struct cuts *cuts, const uint32_t *bits,
                             uint32_t *classes, size_t count)
{
    const __m512i one = _mm512_set1_epi32(1);
    size_t i = 0;
    for (; i + 16 <= count; i += 16) {
        __m512i g = _mm512_loadu_si512(bits + i);
        __mmask16 pass = UINT16_MAX;
        size_t k = 0;
        for (; k < cuts->intact; ++k)
            pass &= _mm512_test_epi32_mask(g, _mm512_set1_epi32((int)cuts->mask[k]));
        __m512i connected = _mm512_maskz_mov_epi32(pass, one);
        for (; k < cuts->total; ++k)
            pass &= _mm512_test_epi32_mask(g, _mm512_set1_epi32((int)cuts->mask[k]));
        _mm512_storeu_si512(classes + i, _mm512_mask_add_epi32(connected, pass, connected, one));
    }
    graph_scalar(cuts, bits+i, classes+i, count-i);
}
#endif

size_t available(struct engine list[3])
{
    list[0] = (struct engine){"scalar", eos_scalar, graph_scalar};
    size_t count = 1;
#if defined(__x86_64__) || defined(__i386__)
    __builtin_cpu_init();
    if (__builtin_cpu_supports("avx2"))
        list[count++] = (struct engine){"avx2", eos_256, graph_256};
    if (__builtin_cpu_supports("avx512f"))
        list[count++] = (struct engine){"avx512f", eos_512, graph_512};
#endif
    return count;
}
