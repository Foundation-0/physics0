#include "kernel.h"

static void spectrum_scalar(const Spectra *s, Result *r)
{
    for (int i = 0; i < ROWS; ++i) {
        int64_t low = s->lo[i], high = s->hi[i];
        int64_t mq = s->m[i] * s->q[i], delta = mq - s->p[i];
        r->a[i] = low - (high - SCALE);
        r->b[i] = s->q[i] * (low - SCALE) - s->p[i] * SCALE;
        r->c[i] = delta * low - mq * SCALE;
        r->d[i] = delta * high - mq * SCALE;
        r->bits[i] = (low > SCALE ? POSITIVE : 0)
                   | (high > low ? ORDERED : 0)
                   | (r->a[i] > 0 ? WIEN : 0)
                   | (r->b[i] > 0 ? CLASSICAL : 0)
                   | (r->c[i] > 0 ? RISING : 0)
                   | (r->d[i] < 0 ? FALLING : 0);
    }
}

static int64_t volume_t3(int64_t v, int64_t t)
{
    return v * t * t * t;
}

static void gas_scalar(const States *g, Result *r)
{
    for (int i = 0; i < ROWS; ++i) {
        int64_t ts = g->temp[i] * g->entropy[i];
        r->a[i] = 3 * g->pressure[i] - g->density[i];
        r->b[i] = 3 * ts - 4 * g->energy[i];
        r->c[i] = g->energy[i] + g->pressure[i] * g->volume[i] - ts;
        r->d[i] = volume_t3(g->volume[i], g->temp[i])
                - volume_t3(g->volume2[i], g->temp2[i]);
        r->bits[i] = (r->a[i] == 0 ? DENSITY : 0)
                   | (r->b[i] == 0 ? ENTROPY : 0)
                   | (r->c[i] == 0 ? GIBBS : 0)
                   | (r->d[i] == 0 ? ADIABAT : 0);
    }
}

#if defined(__x86_64__) || defined(__i386__)
#include <immintrin.h>

/* Factors fit signed low words. Products, differences and comparisons
   use the entire signed 64-bit lane. Each implementation returns all four
   margins so the differential check covers magnitudes as well as signs. */
_Static_assert(ROWS % 8 == 0, "complete vectors required");

#define AVX2 __attribute__((target("avx2")))

static AVX2 __m256i load4(const int64_t *p)
{
    return _mm256_loadu_si256((const __m256i *)p);
}

static AVX2 void store4(int64_t *p, __m256i value)
{
    _mm256_storeu_si256((__m256i *)p, value);
}

static AVX2 __m256i flag4(__m256i mask, int bit)
{
    return _mm256_and_si256(mask, _mm256_set1_epi64x(bit));
}

static AVX2 void spectrum_avx2(const Spectra *s, Result *r)
{
    const __m256i unit = _mm256_set1_epi64x(SCALE), zero = _mm256_setzero_si256();
    for (int i = 0; i < ROWS; i += 4) {
        __m256i p = load4(s->p + i), q = load4(s->q + i);
        __m256i low = load4(s->lo + i), high = load4(s->hi + i);
        __m256i mq = _mm256_mul_epi32(q, load4(s->m + i));
        __m256i delta = _mm256_sub_epi64(mq, p);
        __m256i target = _mm256_mul_epi32(mq, unit);
        __m256i a = _mm256_sub_epi64(_mm256_add_epi64(unit, low), high);
        __m256i b = _mm256_sub_epi64(_mm256_mul_epi32(q, _mm256_sub_epi64(low, unit)),
                                     _mm256_mul_epi32(p, unit));
        __m256i c = _mm256_sub_epi64(_mm256_mul_epi32(delta, low), target);
        __m256i d = _mm256_sub_epi64(_mm256_mul_epi32(delta, high), target);
        __m256i valid = _mm256_or_si256(flag4(_mm256_cmpgt_epi64(low, unit), POSITIVE),
                                        flag4(_mm256_cmpgt_epi64(high, low), ORDERED));
        __m256i bounds = _mm256_or_si256(flag4(_mm256_cmpgt_epi64(a, zero), WIEN),
                                         flag4(_mm256_cmpgt_epi64(b, zero), CLASSICAL));
        __m256i sides = _mm256_or_si256(flag4(_mm256_cmpgt_epi64(c, zero), RISING),
                                        flag4(_mm256_cmpgt_epi64(zero, d), FALLING));
        store4(r->a + i, a);
        store4(r->b + i, b);
        store4(r->c + i, c);
        store4(r->d + i, d);
        store4(r->bits + i, _mm256_or_si256(_mm256_or_si256(valid, bounds), sides));
    }
}

static AVX2 void gas_avx2(const States *g, Result *r)
{
    const __m256i zero = _mm256_setzero_si256(), three = _mm256_set1_epi64x(3);
    for (int i = 0; i < ROWS; i += 4) {
        __m256i p = load4(g->pressure + i), u = load4(g->energy + i);
        __m256i v = load4(g->volume + i), w = load4(g->volume2 + i);
        __m256i t = load4(g->temp + i), z = load4(g->temp2 + i);
        __m256i ts = _mm256_mul_epi32(t, load4(g->entropy + i));
        __m256i a = _mm256_sub_epi64(_mm256_mul_epi32(three, p), load4(g->density + i));
        __m256i b = _mm256_sub_epi64(_mm256_add_epi64(ts, _mm256_slli_epi64(ts, 1)),
                                     _mm256_slli_epi64(u, 2));
        __m256i c = _mm256_add_epi64(_mm256_sub_epi64(u, ts), _mm256_mul_epi32(p, v));
        __m256i vt3 = _mm256_mul_epi32(_mm256_mul_epi32(v, t), _mm256_mul_epi32(t, t));
        __m256i wz3 = _mm256_mul_epi32(_mm256_mul_epi32(w, z), _mm256_mul_epi32(z, z));
        __m256i d = _mm256_sub_epi64(vt3, wz3);
        __m256i first = _mm256_or_si256(flag4(_mm256_cmpeq_epi64(a, zero), DENSITY),
                                        flag4(_mm256_cmpeq_epi64(b, zero), ENTROPY));
        __m256i second = _mm256_or_si256(flag4(_mm256_cmpeq_epi64(c, zero), GIBBS),
                                         flag4(_mm256_cmpeq_epi64(d, zero), ADIABAT));
        store4(r->a + i, a);
        store4(r->b + i, b);
        store4(r->c + i, c);
        store4(r->d + i, d);
        store4(r->bits + i, _mm256_or_si256(first, second));
    }
}

#define AVX512F __attribute__((target("avx512f")))

static AVX512F void spectrum_avx512f(const Spectra *s, Result *r)
{
    const __m512i unit = _mm512_set1_epi64(SCALE), zero = _mm512_setzero_si512();
    for (int i = 0; i < ROWS; i += 8) {
        __m512i p = _mm512_loadu_si512(s->p + i), q = _mm512_loadu_si512(s->q + i);
        __m512i l = _mm512_loadu_si512(s->lo + i), h = _mm512_loadu_si512(s->hi + i);
        __m512i mq = _mm512_mul_epi32(q, _mm512_loadu_si512(s->m + i));
        __m512i ld = _mm512_sub_epi64(l, unit), hd = _mm512_sub_epi64(h, unit);
        __m512i a = _mm512_sub_epi64(l, hd);
        __m512i b = _mm512_sub_epi64(_mm512_mul_epi32(q, l),
                                     _mm512_mul_epi32(_mm512_add_epi64(q, p), unit));
        /* Distribute (mq-p)L - mqD as mq(L-D) - pL, likewise for H. */
        __m512i c = _mm512_sub_epi64(_mm512_mul_epi32(mq, ld), _mm512_mul_epi32(p, l));
        __m512i d = _mm512_sub_epi64(_mm512_mul_epi32(mq, hd), _mm512_mul_epi32(p, h));
        __m512i valid = _mm512_maskz_set1_epi64(_mm512_cmpgt_epi64_mask(ld, zero), POSITIVE);
        __m512i order = _mm512_maskz_set1_epi64(_mm512_cmplt_epi64_mask(l, h), ORDERED);
        __m512i wien = _mm512_maskz_set1_epi64(_mm512_cmpgt_epi64_mask(a, zero), WIEN);
        __m512i rj = _mm512_maskz_set1_epi64(_mm512_cmpgt_epi64_mask(b, zero), CLASSICAL);
        __m512i up = _mm512_maskz_set1_epi64(_mm512_cmpgt_epi64_mask(c, zero), RISING);
        __m512i down = _mm512_maskz_set1_epi64(_mm512_cmplt_epi64_mask(d, zero), FALLING);
        __m512i tests = _mm512_ternarylogic_epi64(valid, order, wien, 0xfe);
        __m512i signs = _mm512_ternarylogic_epi64(rj, up, down, 0xfe);
        _mm512_storeu_si512(r->a + i, a);
        _mm512_storeu_si512(r->b + i, b);
        _mm512_storeu_si512(r->c + i, c);
        _mm512_storeu_si512(r->d + i, d);
        _mm512_storeu_si512(r->bits + i, _mm512_or_si512(tests, signs));
    }
}

static AVX512F void gas_avx512f(const States *g, Result *r)
{
    const __m512i zero = _mm512_setzero_si512();
    for (int i = 0; i < ROWS; i += 8) {
        __m512i p = _mm512_loadu_si512(g->pressure + i);
        __m512i u = _mm512_loadu_si512(g->energy + i);
        __m512i v = _mm512_loadu_si512(g->volume + i), w = _mm512_loadu_si512(g->volume2 + i);
        __m512i t = _mm512_loadu_si512(g->temp + i), z = _mm512_loadu_si512(g->temp2 + i);
        __m512i ts = _mm512_mul_epi32(t, _mm512_loadu_si512(g->entropy + i));
        __m512i a = _mm512_sub_epi64(_mm512_add_epi64(_mm512_add_epi64(p, p), p),
                                     _mm512_loadu_si512(g->density + i));
        __m512i twice = _mm512_add_epi64(u, u);
        __m512i b = _mm512_sub_epi64(_mm512_add_epi64(_mm512_add_epi64(ts, ts), ts),
                                     _mm512_add_epi64(twice, twice));
        __m512i c = _mm512_sub_epi64(_mm512_add_epi64(u, _mm512_mul_epi32(v, p)), ts);
        __m512i t3 = _mm512_mul_epi32(t, _mm512_mul_epi32(t, t));
        __m512i z3 = _mm512_mul_epi32(z, _mm512_mul_epi32(z, z));
        __m512i d = _mm512_sub_epi64(_mm512_mul_epi32(v, t3), _mm512_mul_epi32(w, z3));
        __m512i density = _mm512_maskz_set1_epi64(_mm512_cmpeq_epi64_mask(a, zero), DENSITY);
        __m512i entropy = _mm512_maskz_set1_epi64(_mm512_cmpeq_epi64_mask(b, zero), ENTROPY);
        __m512i gibbs = _mm512_maskz_set1_epi64(_mm512_cmpeq_epi64_mask(c, zero), GIBBS);
        __m512i adiabat = _mm512_maskz_set1_epi64(_mm512_cmpeq_epi64_mask(d, zero), ADIABAT);
        __m512i local = _mm512_add_epi64(density, entropy);
        __m512i global = _mm512_add_epi64(gibbs, adiabat);
        _mm512_storeu_si512(r->a + i, a);
        _mm512_storeu_si512(r->b + i, b);
        _mm512_storeu_si512(r->c + i, c);
        _mm512_storeu_si512(r->d + i, d);
        _mm512_storeu_si512(r->bits + i, _mm512_add_epi64(local, global));
    }
}
#endif

int available(Engine engines[MAX_ENGINES])
{
    int count = 0;
    engines[count++] = (Engine){"scalar", spectrum_scalar, gas_scalar};
#if defined(__x86_64__) || defined(__i386__)
    __builtin_cpu_init();
    if (__builtin_cpu_supports("avx2"))
        engines[count++] = (Engine){"avx2", spectrum_avx2, gas_avx2};
    if (__builtin_cpu_supports("avx512f"))
        engines[count++] = (Engine){"avx512f", spectrum_avx512f, gas_avx512f};
#endif
    return count;
}
