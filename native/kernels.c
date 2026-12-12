#include "engine.h"

static void scalar_slab(const Slab *s, Faces *f, int b)
{
    int64_t m = s->m[b], x = s->incident[b], y = x, p = 1, q = 1;
    for (int i = 0; i < CELLS; ++i) {
        int64_t t = s->t[i][b], src = s->source[i][b];
        x = (2*m - t)*x + (2*t*src)*p;
        p *= 2*m + t;
        y = m*y + (t*src)*q;
        q *= m + t;
        f->dd[i][b] = x;
        f->dden[i][b] = p;
        f->step[i][b] = y;
        f->sden[i][b] = q;
        f->negative[i][b] = x < 0;
    }
}

static void scalar_sweep(const Slab *s, Faces *f)
{
    for (int b = 0; b < LANES; ++b)
        scalar_slab(s, f, b);
}

static void scalar_box(const Box *x, Balance *y, int n, int b)
{
    int64_t net = 0;
    for (int i = 0; i < n; ++i) {
        int64_t dot = 0;
        for (int j = 0; j < n; ++j)
            dot += x->g[i][j][b] * x->j[j][b];
        int64_t aj = x->area[i][b] * x->j[i][b];
        y->q[i][b] = aj - dot;
        net += y->q[i][b];
        y->residual[i][b] = (1 + x->r[i][b])*aj - x->r[i][b]*dot - x->eb[i][b];
    }
    y->net[b] = net;
}

static void scalar_balance(const Box *x, Balance *y, int n)
{
    for (int b = 0; b < LANES; ++b)
        scalar_box(x, y, n, b);
}

#if defined(__x86_64__) || defined(__i386__)
#include <immintrin.h>

/* Signed widening multiplication. Every multiplicand fits 32 bits, even
   though some face numerators and matrix products require 64 bits. */
#define TARGET __attribute__((target("avx2")))
#define SWEEP sweep256
#define BALANCE balance256
#define WIDTH 4
#define V __m256i
#define READ(x) _mm256_loadu_si256((const __m256i *)(const void *)&(x)[b])
#define WRITE(x, value) _mm256_storeu_si256((__m256i *)(void *)&(x)[b], value)
#define CONST _mm256_set1_epi64x
#define ADD _mm256_add_epi64
#define SUB _mm256_sub_epi64
#define MUL _mm256_mul_epi32
#define SIGNBIT(x) _mm256_srli_epi64(x, 63)
#include "vectors.inc"

#define TARGET __attribute__((target("avx512f")))
#define SWEEP sweep512
#define BALANCE balance512
#define WIDTH 8
#define V __m512i
#define READ(x) _mm512_loadu_si512(&(x)[b])
#define WRITE(x, value) _mm512_storeu_si512(&(x)[b], value)
#define CONST _mm512_set1_epi64
#define ADD _mm512_add_epi64
#define SUB _mm512_sub_epi64
#define MUL _mm512_mul_epi32
#define SIGNBIT(x) _mm512_srli_epi64(x, 63)
#include "vectors.inc"
#endif

int dispatch(Engine engines[3])
{
    int count = 0;
    engines[count++] = (Engine){"scalar", scalar_sweep, scalar_balance};
#if defined(__x86_64__) || defined(__i386__)
    if (__builtin_cpu_supports("avx2"))
        engines[count++] = (Engine){"avx2", sweep256, balance256};
    if (__builtin_cpu_supports("avx512f"))
        engines[count++] = (Engine){"avx512f", sweep512, balance512};
#endif
    return count;
}
