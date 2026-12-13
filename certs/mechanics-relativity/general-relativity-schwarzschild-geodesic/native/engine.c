#include "engine.h"

static int64_t signum(int64_t x)
{
    return (x > 0) - (x < 0);
}

static void scalar_range(const Samples *x, Results *y, size_t start, size_t n)
{
    for (size_t i = start; i < n; ++i) {
        const int64_t m = x->a[M][i], r = x->a[R][i], k = x->a[K][i];
        const int64_t l = x->a[LN][i], d = x->a[LD][i];
        const int64_t em = x->a[EM][i], obs = x->a[OBS][i];
        const int64_t h = x->a[H][i], j = x->a[J][i];

        /* Scale V' and V'' by d*r^4/2 and d*r^5/2 respectively. */
        const int64_t a = k*m*r*r*d;
        y->a[D1][i] = signum(a - r*l + 3*m*l);
        y->a[D2][i] = signum(-2*a + 3*r*l - 12*m*l);

        /* Independent timelike circular and null impact probes. */
        y->a[L_OK][i] = r > 3*m && (r - 3*m)*l == m*r*r*d;
        y->a[E_OK][i] = r > 3*m && r*(r - 3*m)*x->a[EN][i] ==
                                         (r - 2*m)*(r - 2*m)*x->a[ED][i];
        y->a[CAPTURE][i] = signum(27*m*m*x->a[BD][i] - x->a[BN][i]);
        y->a[NORM][i] = signum(2*m - r);
        y->a[DET_OK][i] = -(r - 2*m)*h - r*j*j == -r;
        y->a[Z_OK][i] = x->a[ZN][i]*obs*(em - 2*m) == x->a[ZD][i]*em*(obs - 2*m);
    }
}

static void scalar(const Samples *x, Results *y, size_t n)
{
    scalar_range(x, y, 0, n);
}

#if defined(__x86_64__) || defined(__i386__)
#include <immintrin.h>

/* Signed 32 x 32 -> 64 within each 64-bit lane. The input contract limits
   every multiplicand (including intermediates) to magnitude <= 3,000,000.
   Wide products are only compared, added or subtracted, never truncated. */
#define AVX2 __attribute__((target("avx2")))
#define AVX512 __attribute__((target("avx512f")))

AVX2 static inline __m256i sign4(__m256i x)
{
    const __m256i zero = _mm256_setzero_si256();
    return _mm256_sub_epi64(_mm256_cmpgt_epi64(zero, x), _mm256_cmpgt_epi64(x, zero));
}

AVX2 static void avx2(const Samples *x, Results *y, size_t n)
{
#define GET(c) _mm256_load_si256((const __m256i *)&x->a[c][i])
#define PUT(c, v) _mm256_store_si256((__m256i *)&y->a[c][i], (v))
#define ADD _mm256_add_epi64
#define SUB _mm256_sub_epi64
#define MUL _mm256_mul_epi32
#define EQ _mm256_cmpeq_epi64
#define AND _mm256_and_si256
    size_t i = 0;
    const __m256i one = _mm256_set1_epi64x(1);
    for (; i + 4 <= n; i += 4) {
        const __m256i m = GET(M), r = GET(R), l = GET(LN);
        const __m256i m2 = ADD(m, m), u = SUB(r, m2), t = SUB(u, m);
        const __m256i orbit = AND(one, _mm256_cmpgt_epi64(t, _mm256_setzero_si256()));
        const __m256i mr2d = MUL(MUL(m, MUL(r, r)), GET(LD));
        const __m256i a = AND(mr2d, EQ(GET(K), one)), tl = MUL(t, l);
        const __m256i b = MUL(MUL(_mm256_set1_epi64x(3), SUB(t, m)), l);
        PUT(D1, sign4(SUB(a, tl)));
        PUT(D2, sign4(SUB(b, ADD(a, a))));
        PUT(L_OK, AND(orbit, EQ(mr2d, tl)));
        PUT(E_OK, AND(orbit, EQ(MUL(MUL(t, r), GET(EN)), MUL(MUL(u, u), GET(ED)))));

        const __m256i critical = MUL(MUL(_mm256_set1_epi64x(27), MUL(m, m)), GET(BD));
        PUT(CAPTURE, sign4(SUB(critical, GET(BN))));
        PUT(NORM, sign4(SUB(m2, r)));
        const __m256i det = ADD(MUL(u, GET(H)), MUL(r, MUL(GET(J), GET(J))));
        PUT(DET_OK, AND(one, EQ(det, r)));
        const __m256i em = GET(EM), obs = GET(OBS);
        const __m256i left = MUL(MUL(obs, SUB(em, m2)), GET(ZN));
        const __m256i right = MUL(MUL(em, SUB(obs, m2)), GET(ZD));
        PUT(Z_OK, AND(one, EQ(left, right)));
    }
    scalar_range(x, y, i, n);
#undef GET
#undef PUT
#undef ADD
#undef SUB
#undef MUL
#undef EQ
#undef AND
}

AVX512 static inline __m512i sign8(__m512i x)
{
    const __m512i zero = _mm512_setzero_si512();
    const __mmask8 pos = _mm512_cmpgt_epi64_mask(x, zero);
    const __mmask8 neg = _mm512_cmpgt_epi64_mask(zero, x);
    return _mm512_mask_set1_epi64(_mm512_maskz_set1_epi64(pos, 1), neg, -1);
}

AVX512 static void avx512f(const Samples *x, Results *y, size_t n)
{
#define GET(c) _mm512_load_si512(&x->a[c][i])
#define PUT(c, v) _mm512_store_si512(&y->a[c][i], (v))
#define ADD _mm512_add_epi64
#define SUB _mm512_sub_epi64
#define MUL _mm512_mul_epi32
#define EQ _mm512_cmpeq_epi64_mask
#define FLAG(mask) _mm512_maskz_set1_epi64((mask), 1)
    size_t i = 0;
    const __m512i zero = _mm512_setzero_si512();
    for (; i + 8 <= n; i += 8) {
        const __m512i m = GET(M), r = GET(R), l = GET(LN);
        const __m512i m2 = ADD(m, m), m3 = ADD(m2, m);
        const __m512i u = SUB(r, m2), t = SUB(r, m3);
        const __mmask8 orbit = _mm512_cmpgt_epi64_mask(r, m3);
        const __m512i mr2d = MUL(MUL(m, MUL(r, r)), GET(LD));
        const __m512i a = _mm512_maskz_mov_epi64(_mm512_cmpgt_epi64_mask(GET(K), zero), mr2d);
        const __m512i tl = MUL(t, l), b = MUL(SUB(r, ADD(m2, m2)), l);
        PUT(D1, sign8(SUB(a, tl)));
        PUT(D2, sign8(SUB(ADD(ADD(b, b), b), ADD(a, a))));
        PUT(L_OK, FLAG(orbit & EQ(mr2d, tl)));
        PUT(E_OK, FLAG(orbit & EQ(MUL(MUL(t, r), GET(EN)), MUL(MUL(u, u), GET(ED)))));

        const __m512i critical = MUL(MUL(_mm512_set1_epi64(27), MUL(m, m)), GET(BD));
        PUT(CAPTURE, sign8(SUB(critical, GET(BN))));
        PUT(NORM, sign8(SUB(zero, u)));
        const __m512i det = MUL(r, SUB(_mm512_set1_epi64(1), MUL(GET(J), GET(J))));
        PUT(DET_OK, FLAG(EQ(det, MUL(u, GET(H)))));
        const __m512i em = GET(EM), obs = GET(OBS);
        const __m512i left = MUL(MUL(obs, SUB(em, m2)), GET(ZN));
        const __m512i right = MUL(MUL(em, SUB(obs, m2)), GET(ZD));
        PUT(Z_OK, FLAG(EQ(left, right)));
    }
    scalar_range(x, y, i, n);
#undef GET
#undef PUT
#undef ADD
#undef SUB
#undef MUL
#undef EQ
#undef FLAG
}
#endif

Engine dispatch(Engine out[MAX_ENGINES], size_t *count)
{
    size_t n = 0;
    out[n++] = (Engine){"scalar", scalar};
#if defined(__x86_64__) || defined(__i386__)
    __builtin_cpu_init();
    if (__builtin_cpu_supports("avx2"))
        out[n++] = (Engine){"avx2", avx2};
    if (__builtin_cpu_supports("avx512f"))
        out[n++] = (Engine){"avx512f", avx512f};
#endif
    *count = n;
    return out[n - 1];
}
