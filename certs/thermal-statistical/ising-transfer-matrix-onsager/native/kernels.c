#include "kernels.h"

/* Instantiate the same bit algorithms for each ISA. The verifier uses separate
   per-vertex and spectral formulas, independent of this template. */
#define NAME(f) scalar_##f
#define ATTR
#define WORD int64_t
#define LANES 1
#define SPLAT(x) ((int64_t)(x))
#define LOAD(p) (*(p))
#define STORE(p,x) (*(p) = (x))
#define SHR(x,n) ((x) >> (n))
#define MUL32(a,b) ((a) * (b))
#include "kernels.inc"

#if defined(__x86_64__) || defined(__i386__)
#include <immintrin.h>
#define NAME(f) avx2_##f
#define ATTR __attribute__((target("avx2")))
#define WORD __m256i
#define LANES 4
#define SPLAT(x) _mm256_set1_epi64x(x)
#define LOAD(p) _mm256_loadu_si256((const __m256i *)(p))
#define STORE(p,x) _mm256_storeu_si256((__m256i *)(p), (x))
#define SHR(x,n) _mm256_srli_epi64((x),(n))
#define MUL32(a,b) _mm256_mul_epu32((a),(b))
#include "kernels.inc"

#define NAME(f) avx512_##f
#define ATTR __attribute__((target("avx512f")))
#define WORD __m512i
#define LANES 8
#define SPLAT(x) _mm512_set1_epi64(x)
#define LOAD(p) _mm512_loadu_si512(p)
#define STORE(p,x) _mm512_storeu_si512((p),(x))
#define SHR(x,n) _mm512_srli_epi64((x),(n))
#define MUL32(a,b) _mm512_mul_epu32((a),(b))
#include "kernels.inc"
#endif

size_t available(const engine **list)
{
    static const engine base = {"scalar", scalar_spins, scalar_loops, scalar_algebra};
    size_t count = 0;
    list[count++] = &base;
#if defined(__x86_64__) || defined(__i386__)
    static const engine v2 = {"AVX2", avx2_spins, avx2_loops, avx2_algebra};
    static const engine v5 = {"AVX-512F", avx512_spins, avx512_loops, avx512_algebra};
    __builtin_cpu_init();
    if (__builtin_cpu_supports("avx2"))
        list[count++] = &v2;
    if (__builtin_cpu_supports("avx512f"))
        list[count++] = &v5;
#endif
    return count;
}
