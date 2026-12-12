#include "engine.h"

/* Every operand of a SIMD multiply fits signed 32 bits:
   |A p|_max <= 4 * 1024 * 250000 = 1024000000, |D p|_max <= 256000000,
   |r1 +/- rj|_max <= 500000000. Every partial sum fits signed 64 bits:
   |interval residual| <= 4 (1024000000^2 + 256000000^2) < 4.46e18,
   |sum-rule residual| <= 12 (5e8)^2 + 16 (2.5e8)^2 = 4e18. */
bool in_range(const Batch *b, size_t n)
{
    if (n > BATCH)
        return false;
    for (int f = 0; f < INPUTS; ++f) {
        int64_t hi = f < P ? MATRIX_MAX : f < R ? VECTOR_MAX : MOMENTUM_MAX;
        int64_t lo = f == D ? 1 : -hi;
        for (size_t i = 0; i < n; ++i)
            if (b->f[f][i] < lo || b->f[f][i] > hi)
                return false;
    }
    return true;
}

static int64_t inner(const int64_t a[4], const int64_t b[4])
{
    return a[0]*b[0] - a[1]*b[1] - a[2]*b[2] - a[3]*b[3];
}

static void scalar_range(const Batch *b, Results *out, size_t i, size_t n)
{
    for (; i < n; ++i) {
        int64_t p[4], q[4], ap[4], r[4][4];
        for (int k = 0; k < 4; ++k) {
            p[k] = b->f[P+k][i];
            q[k] = b->f[Q+k][i];
            for (int j = 0; j < 4; ++j)
                r[j][k] = b->f[R+4*j+k][i];
        }
        out->f[DOT][i] = inner(p, q);
        for (int j = 0; j < 4; ++j) {
            ap[j] = 0;
            for (int k = 0; k < 4; ++k)
                ap[j] += b->f[A+4*j+k][i] * p[k];
            out->f[AP+j][i] = ap[j];
        }
        int64_t d = b->f[D][i];
        out->f[INTERVAL][i] = inner(ap, ap) - d*d*inner(p, p);
        int64_t residual = -inner(r[0], r[0]);
        for (int j = 1; j < 4; ++j) {
            int64_t delta[4];
            for (int k = 0; k < 4; ++k)
                delta[k] = r[0][k] + (j == 1 ? r[j][k] : -r[j][k]);
            out->f[S+j-1][i] = inner(delta, delta);
            residual += out->f[S+j-1][i] - inner(r[j], r[j]);
        }
        out->f[RULE][i] = residual;
    }
}

static void scalar(const Batch *b, Results *out, size_t n)
{
    scalar_range(b, out, 0, n);
}

#if defined(__x86_64__) || defined(__i386__)
#include <immintrin.h>

#define TARGET __attribute__((target("avx2")))
#define RUN avx2
#define V __m256i
#define LOAD(field) _mm256_loadu_si256((const __m256i *)&b->f[(field)][i])
#define STORE(field,x) _mm256_storeu_si256((__m256i *)&out->f[(field)][i], (x))
#define ADD _mm256_add_epi64
#define SUB _mm256_sub_epi64
#define MUL _mm256_mul_epi32
#include "simd.inc"

#define TARGET __attribute__((target("avx512f")))
#define RUN avx512f
#define V __m512i
#define LOAD(field) _mm512_loadu_si512(&b->f[(field)][i])
#define STORE(field,x) _mm512_storeu_si512(&out->f[(field)][i], (x))
#define ADD _mm512_add_epi64
#define SUB _mm512_sub_epi64
#define MUL _mm512_mul_epi32
#include "simd.inc"
#endif

size_t available(Kernel kernels[MAX_KERNELS])
{
    size_t count = 0;
    kernels[count++] = (Kernel){"scalar", scalar};
#if defined(__x86_64__) || defined(__i386__)
    __builtin_cpu_init();
    if (__builtin_cpu_supports("avx2"))
        kernels[count++] = (Kernel){"AVX2", avx2};
    if (__builtin_cpu_supports("avx512f"))
        kernels[count++] = (Kernel){"AVX-512F", avx512f};
#endif
    return count;
}
