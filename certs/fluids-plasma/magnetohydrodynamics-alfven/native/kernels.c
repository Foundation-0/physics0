#include "mhd.h"

#if defined(__x86_64__) || defined(__i386__)
#include <immintrin.h>
#endif

/* Specialize the same stencil for one, four and eight int64_t lanes.
   The scalar tail also handles grids narrower than one register. */
#define TAG scalar
#define TARGET
#define WIDTH 1
#define V int64_t
#define LOAD(p) (*(p))
#define STORE(p, x) (*(p) = (x))
#define ADD(x, y) ((x) + (y))
#define SUB(x, y) ((x) - (y))
#define MUL(x, y) ((x) * (y))
#define HALF(x) ((x) / 2)
#define ZERO 0
#include "loops.h"

#if defined(__x86_64__) || defined(__i386__)
/* Signed 32 x 32 -> 64 is sufficient for every multiplicand in the
   checked domain. No packed 64 x 64 instruction is required. */
#define TAG avx2
#define TARGET __attribute__((target("avx2")))
#define WIDTH 4
#define V __m256i
#define LOAD(p) _mm256_loadu_si256((const __m256i_u *)(p))
#define STORE(p, x) _mm256_storeu_si256((__m256i_u *)(p), (x))
#define ADD _mm256_add_epi64
#define SUB _mm256_sub_epi64
#define MUL _mm256_mul_epi32
#define HALF(x) _mm256_srli_epi64((x), 1)
#define ZERO _mm256_setzero_si256()
#include "loops.h"

#define TAG avx512f
#define TARGET __attribute__((target("avx512f")))
#define WIDTH 8
#define V __m512i
#define LOAD _mm512_loadu_si512
#define STORE _mm512_storeu_si512
#define ADD _mm512_add_epi64
#define SUB _mm512_sub_epi64
#define MUL _mm512_mul_epi32
#define HALF(x) _mm512_srli_epi64((x), 1)
#define ZERO _mm512_setzero_si512()
#include "loops.h"
#endif

size_t dispatch(Engine engines[MAX_ENGINES])
{
    size_t n = 0;
    engines[n++] = (Engine){"scalar", advance_scalar, evaluate_scalar};
#if defined(__x86_64__) || defined(__i386__)
    __builtin_cpu_init();
    if (__builtin_cpu_supports("avx2"))
        engines[n++] = (Engine){"avx2", advance_avx2, evaluate_avx2};
    if (__builtin_cpu_supports("avx512f"))
        engines[n++] = (Engine){"avx512f", advance_avx512f, evaluate_avx512f};
#endif
    return n;
}
