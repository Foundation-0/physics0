#include "plasma.h"

#if defined(__x86_64__) || defined(__i386__)
#include <immintrin.h>
#endif

/* A charge term has magnitude <= 2^44 + 2^45. Even the sum of CAP
   absolute values fits below 2^58. The stencil adds at most 2^42. */
bool ring_valid(size_t n, const Ring *r)
{
    const int64_t p = INT64_C(1) << 40, q = INT64_C(1) << 45;
    if (n == 0 || n > CAP || r->alpha < 1 || r->alpha > 16)
        return false;
    for (size_t i = 0; i < n; ++i)
        if (r->phi[i] < -p || r->phi[i] > p || r->rhs[i] < -q || r->rhs[i] > q)
            return false;
    return true;
}

/* Inputs are 64-bit integers. In the wave kernels each multiplicand fits
   a signed 32-bit lane, including a = k^2 u <= 2^26, w-a and w+a.
   Widening products and their sums have magnitude below 2^57. */
bool waves_valid(size_t n, const Waves *x)
{
    static const int powers[INPUTS] = {25, 12, 25, 25, 27, 20, 14};
    if (n == 0 || n > CAP)
        return false;
    for (size_t j = 0; j < INPUTS; ++j) {
        int64_t min = (j == W || j == K2) ? 0 : 1;
        int64_t max = INT64_C(1) << powers[j];
        for (size_t i = 0; i < n; ++i)
            if (x->v[j][i] < min || x->v[j][i] > max)
                return false;
    }
    return true;
}

static int64_t point(size_t n, const Ring *r, int64_t *residual, size_t i)
{
    int64_t phi = r->phi[i];
    int64_t charge = r->alpha * phi - r->rhs[i];
    residual[i] = charge + 2 * phi - r->phi[i ? i - 1 : n - 1]
                                  - r->phi[i + 1 < n ? i + 1 : 0];
    return charge;
}

static int64_t scalar_stencil(size_t n, const Ring *r, int64_t *residual)
{
    int64_t sum = 0;
    for (size_t i = 0; i < n; ++i)
        sum += point(n, r, residual, i);
    return sum;
}

static int64_t sign_of(int64_t value)
{
    return (value > 0) - (value < 0);
}

static void wave_point(const Waves *x, Results *y, size_t i)
{
    int64_t b = x->v[B][i], k2 = x->v[K2][i], w = x->v[W][i], h = x->v[H][i];
    int64_t a = k2 * x->v[U][i], p = 2 * b;
    y->v[BG][i] = p + 3 * k2 * x->v[T][i];
    y->v[EM][i] = p + k2 * x->v[C2][i];
    y->v[GAP][i] = w - p;
    y->v[CUT][i] = sign_of(w - p);
    y->v[UH][i] = p + h * h;
    y->v[SUM][i] = 2 * (a + b);
    y->v[PRODUCT][i] = a * (a - p);
    y->v[DISC][i] = 4 * b * (b + 4 * a);
    y->v[LOWER][i] = sign_of(y->v[PRODUCT][i]);
    y->v[POLY][i] = (w - a) * (w - a) - p * (w + a);
}

static void scalar_waves(size_t n, const Waves *x, Results *y)
{
    for (size_t i = 0; i < n; ++i)
        wave_point(x, y, i);
}

#if defined(__x86_64__) || defined(__i386__)
#define AVX2 __attribute__((target("avx2")))
#define AVX512F __attribute__((target("avx512f")))

static AVX2 __m256i load4(const int64_t *p)
{
    return _mm256_loadu_si256((const __m256i_u *)p);
}

static AVX2 void store4(int64_t *p, __m256i value)
{
    _mm256_storeu_si256((__m256i_u *)p, value);
}

/* alpha is positive and small. Split each two's-complement potential into
   32-bit halves and reconstruct the low 64 bits of alpha*phi. Range checks
   guarantee these bits encode the complete signed product. */
static AVX2 int64_t avx2_stencil(size_t n, const Ring *r, int64_t *residual)
{
    __m256i alpha = _mm256_set1_epi64x(r->alpha);
    __m256i sums = _mm256_setzero_si256();
    size_t i = 1;
    for (; i + 4 < n; i += 4) {
        __m256i phi = load4(&r->phi[i]);
        __m256i left = load4(&r->phi[i - 1]);
        __m256i right = load4(&r->phi[i + 1]);
        __m256i rhs = load4(&r->rhs[i]);
        __m256i lo = _mm256_mul_epu32(alpha, phi);
        __m256i hi = _mm256_mul_epu32(alpha, _mm256_srli_epi64(phi, 32));
        __m256i product = _mm256_add_epi64(lo, _mm256_slli_epi64(hi, 32));
        __m256i charge = _mm256_sub_epi64(product, rhs);
        __m256i lap = _mm256_sub_epi64(_mm256_add_epi64(left, right),
                                       _mm256_add_epi64(phi, phi));
        store4(&residual[i], _mm256_sub_epi64(charge, lap));
        sums = _mm256_add_epi64(sums, charge);
    }
    int64_t lanes[4];
    store4(lanes, sums);
    int64_t sum = point(n, r, residual, 0);
    for (size_t j = 0; j < 4; ++j)
        sum += lanes[j];
    for (; i < n; ++i)
        sum += point(n, r, residual, i);
    return sum;
}

static AVX512F int64_t avx512_stencil(size_t n, const Ring *r, int64_t *residual)
{
    __m512i alpha = _mm512_set1_epi64(r->alpha);
    __m512i sums = _mm512_setzero_si512();
    size_t i = 1;
    for (; i + 8 < n; i += 8) {
        __m512i phi = _mm512_loadu_si512(&r->phi[i]);
        __m512i left = _mm512_loadu_si512(&r->phi[i - 1]);
        __m512i right = _mm512_loadu_si512(&r->phi[i + 1]);
        __m512i rhs = _mm512_loadu_si512(&r->rhs[i]);
        __m512i lo = _mm512_mul_epu32(alpha, phi);
        __m512i hi = _mm512_mul_epu32(alpha, _mm512_srli_epi64(phi, 32));
        __m512i product = _mm512_add_epi64(lo, _mm512_slli_epi64(hi, 32));
        __m512i charge = _mm512_sub_epi64(product, rhs);
        __m512i lap = _mm512_sub_epi64(_mm512_add_epi64(left, right),
                                       _mm512_add_epi64(phi, phi));
        _mm512_storeu_si512(&residual[i], _mm512_sub_epi64(charge, lap));
        sums = _mm512_add_epi64(sums, charge);
    }
    int64_t lanes[8];
    _mm512_storeu_si512(lanes, sums);
    int64_t sum = point(n, r, residual, 0);
    for (size_t j = 0; j < 8; ++j)
        sum += lanes[j];
    for (; i < n; ++i)
        sum += point(n, r, residual, i);
    return sum;
}

static AVX2 __m256i sign4(__m256i x)
{
    __m256i zero = _mm256_setzero_si256();
    return _mm256_sub_epi64(_mm256_cmpgt_epi64(zero, x), _mm256_cmpgt_epi64(x, zero));
}

static AVX2 void avx2_waves(size_t n, const Waves *x, Results *y)
{
    size_t i = 0;
    for (; i + 4 <= n; i += 4) {
        __m256i b = load4(&x->v[B][i]);
        __m256i k2 = load4(&x->v[K2][i]);
        __m256i t = load4(&x->v[T][i]);
        __m256i c2 = load4(&x->v[C2][i]);
        __m256i w = load4(&x->v[W][i]);
        __m256i h = load4(&x->v[H][i]);
        __m256i u = load4(&x->v[U][i]);
        __m256i p = _mm256_add_epi64(b, b);
        __m256i a = _mm256_mul_epi32(k2, u);
        __m256i heat = _mm256_mul_epi32(k2, t);
        __m256i bg = _mm256_add_epi64(p, _mm256_add_epi64(heat, _mm256_slli_epi64(heat, 1)));
        __m256i gap = _mm256_sub_epi64(w, p);
        __m256i sum = _mm256_slli_epi64(_mm256_add_epi64(a, b), 1);
        __m256i product = _mm256_mul_epi32(a, _mm256_sub_epi64(a, p));
        __m256i disc = _mm256_mul_epi32(_mm256_slli_epi64(b, 2),
                                        _mm256_add_epi64(b, _mm256_slli_epi64(a, 2)));
        __m256i d = _mm256_sub_epi64(w, a);
        __m256i poly = _mm256_sub_epi64(_mm256_mul_epi32(d, d),
                                        _mm256_mul_epi32(p, _mm256_add_epi64(w, a)));
        store4(&y->v[BG][i], bg);
        store4(&y->v[EM][i], _mm256_add_epi64(p, _mm256_mul_epi32(k2, c2)));
        store4(&y->v[GAP][i], gap);
        store4(&y->v[CUT][i], sign4(gap));
        store4(&y->v[UH][i], _mm256_add_epi64(p, _mm256_mul_epi32(h, h)));
        store4(&y->v[SUM][i], sum);
        store4(&y->v[PRODUCT][i], product);
        store4(&y->v[DISC][i], disc);
        store4(&y->v[LOWER][i], sign4(product));
        store4(&y->v[POLY][i], poly);
    }
    for (; i < n; ++i)
        wave_point(x, y, i);
}

static AVX512F __m512i sign8(__m512i x)
{
    __m512i zero = _mm512_setzero_si512();
    __m512i positives = _mm512_maskz_set1_epi64(_mm512_cmpgt_epi64_mask(x, zero), 1);
    return _mm512_mask_set1_epi64(positives, _mm512_cmpgt_epi64_mask(zero, x), -1);
}

static AVX512F void avx512_waves(size_t n, const Waves *x, Results *y)
{
    size_t i = 0;
    for (; i + 8 <= n; i += 8) {
        __m512i b = _mm512_loadu_si512(&x->v[B][i]);
        __m512i k2 = _mm512_loadu_si512(&x->v[K2][i]);
        __m512i t = _mm512_loadu_si512(&x->v[T][i]);
        __m512i c2 = _mm512_loadu_si512(&x->v[C2][i]);
        __m512i w = _mm512_loadu_si512(&x->v[W][i]);
        __m512i h = _mm512_loadu_si512(&x->v[H][i]);
        __m512i u = _mm512_loadu_si512(&x->v[U][i]);
        __m512i p = _mm512_add_epi64(b, b);
        __m512i a = _mm512_mul_epi32(k2, u);
        __m512i heat = _mm512_mul_epi32(k2, t);
        __m512i bg = _mm512_add_epi64(p, _mm512_add_epi64(heat, _mm512_slli_epi64(heat, 1)));
        __m512i gap = _mm512_sub_epi64(w, p);
        __m512i sum = _mm512_slli_epi64(_mm512_add_epi64(a, b), 1);
        __m512i product = _mm512_mul_epi32(a, _mm512_sub_epi64(a, p));
        __m512i disc = _mm512_mul_epi32(_mm512_slli_epi64(b, 2),
                                        _mm512_add_epi64(b, _mm512_slli_epi64(a, 2)));
        __m512i d = _mm512_sub_epi64(w, a);
        __m512i poly = _mm512_sub_epi64(_mm512_mul_epi32(d, d),
                                        _mm512_mul_epi32(p, _mm512_add_epi64(w, a)));
        _mm512_storeu_si512(&y->v[BG][i], bg);
        _mm512_storeu_si512(&y->v[EM][i], _mm512_add_epi64(p, _mm512_mul_epi32(k2, c2)));
        _mm512_storeu_si512(&y->v[GAP][i], gap);
        _mm512_storeu_si512(&y->v[CUT][i], sign8(gap));
        _mm512_storeu_si512(&y->v[UH][i], _mm512_add_epi64(p, _mm512_mul_epi32(h, h)));
        _mm512_storeu_si512(&y->v[SUM][i], sum);
        _mm512_storeu_si512(&y->v[PRODUCT][i], product);
        _mm512_storeu_si512(&y->v[DISC][i], disc);
        _mm512_storeu_si512(&y->v[LOWER][i], sign8(product));
        _mm512_storeu_si512(&y->v[POLY][i], poly);
    }
    for (; i < n; ++i)
        wave_point(x, y, i);
}
#endif

size_t detect(Engine engines[3])
{
    size_t count = 0;
    engines[count++] = (Engine){"scalar", scalar_stencil, scalar_waves};
#if defined(__x86_64__) || defined(__i386__)
    __builtin_cpu_init();
    if (__builtin_cpu_supports("avx2"))
        engines[count++] = (Engine){"avx2", avx2_stencil, avx2_waves};
    if (__builtin_cpu_supports("avx512f"))
        engines[count++] = (Engine){"avx512f", avx512_stencil, avx512_waves};
#endif
    return count;
}
