#include "engine.h"

static void scalar_jump(const Inputs *restrict in, Results *restrict out,
                        size_t begin, size_t end)
{
    for (size_t i = begin; i < end; ++i) {
        const int64_t a = in->x[H1][i], b = in->x[H2][i];
        const int64_t q = in->x[Q][i], g = in->x[G][i], d = b - a;
        out->y[BELANGER][i] = 2*q*q - g*a*b*(a+b);
        out->y[SUPER][i] = q*q - g*a*a*a;
        out->y[SUB][i] = g*b*b*b - q*q;
        out->y[CUBE][i] = d*d*d;
        /* 4 g a^2 b^2 times the specific-head residual. */
        out->y[HEAD][i] = 4*g*a*a*b*b*(a-b) + 2*q*q*(b*b-a*a) - g*a*b*d*d*d;
    }
}

static void scalar_wave(const Inputs *restrict in, Results *restrict out,
                        size_t begin, size_t end)
{
    for (size_t i = begin; i < end; ++i) {
        const int64_t k = in->x[K1][i], l = in->x[K2][i];
        out->y[NUM][i] = (k-l)*(k-l);
        out->y[DEN][i] = (k+l)*(k+l);
        out->y[AMP1][i] = 2*k*k;
        out->y[SPEED1][i] = 4*k*k;
        out->y[AMP2][i] = 2*l*l;
        out->y[SPEED2][i] = 4*l*l;

        const int64_t v = in->x[V][i], x = in->x[VX][i], xx = in->x[VXX][i];
        const int64_t xxx = in->x[VXXX][i], xxxx = in->x[VXXXX][i];
        const int64_t t = in->x[VT][i], tx = in->x[VTX][i];
        const int64_t u = v*v + x, ux = 2*v*x + xx, ut = 2*v*t + tx;
        const int64_t uxxx = 2*v*xxx + 6*x*xx + xxxx;
        const int64_t m = t - 6*v*v*x + xxx;
        const int64_t mx = tx - 12*v*x*x - 6*v*v*xx + xxxx;
        out->y[KDV][i] = ut - 6*u*ux + uxxx;
        out->y[MIURA][i] = 2*v*m + mx;
    }
}

#if (defined(__x86_64__) || defined(__i386__)) && defined(__GNUC__)
#include <immintrin.h>
#include <string.h>

#define VECTOR __m256i
#define TARGET __attribute__((target("avx2")))
#define JUMP avx2_jump
#define WAVE avx2_wave
#define MUL _mm256_mul_epi32
#define SPLAT _mm256_set1_epi64x
#include "lanes.inc"

#define VECTOR __m512i
#define TARGET __attribute__((target("avx512f")))
#define JUMP avx512_jump
#define WAVE avx512_wave
#define MUL _mm512_mul_epi32
#define SPLAT _mm512_set1_epi64
#include "lanes.inc"
#endif

size_t available_engines(Engine engines[3])
{
    size_t n = 0;
    engines[n++] = (Engine){"scalar", scalar_jump, scalar_wave};
#if (defined(__x86_64__) || defined(__i386__)) && defined(__GNUC__)
    /* The feature tests include OS support for the vector register state. */
    __builtin_cpu_init();
    if (__builtin_cpu_supports("avx2"))
        engines[n++] = (Engine){"AVX2", avx2_jump, avx2_wave};
    if (__builtin_cpu_supports("avx512f"))
        engines[n++] = (Engine){"AVX-512F", avx512_jump, avx512_wave};
#endif
    return n;
}
