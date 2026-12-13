#ifndef BELL_LANES_H
#define BELL_LANES_H

#include "kernel.h"
#include <string.h>

/* Each translation unit uses just one instruction set. */
#if defined(USE_AVX512F)
#include <immintrin.h>
#define BACKEND(name) name##_avx512f
typedef __m512i word;
typedef __mmask16 mask;
#define add _mm512_add_epi32
#define sub _mm512_sub_epi32
#define mul _mm512_mullo_epi32
#define equal _mm512_cmpeq_epi32_mask
#define positive(x) _mm512_cmpgt_epi32_mask((x), _mm512_setzero_si512())
#define nonnegative(x) _mm512_cmpge_epi32_mask((x), _mm512_setzero_si512())
#define flag(x) _mm512_maskz_set1_epi32((x), 1)

#elif defined(USE_AVX2)
#include <immintrin.h>
#define BACKEND(name) name##_avx2
typedef __m256i word;
typedef __m256i mask;
#define add _mm256_add_epi32
#define sub _mm256_sub_epi32
#define mul _mm256_mullo_epi32
#define equal _mm256_cmpeq_epi32
#define positive(x) _mm256_cmpgt_epi32((x), _mm256_setzero_si256())
#define nonnegative(x) _mm256_cmpgt_epi32((x), _mm256_set1_epi32(-1))
#define flag(x) _mm256_and_si256((x), _mm256_set1_epi32(1))

#else
#define BACKEND(name) name##_scalar
typedef int32_t word;
typedef int32_t mask;
#define add(x,y) ((x) + (y))
#define sub(x,y) ((x) - (y))
#define mul(x,y) ((x) * (y))
#define equal(x,y) ((x) == (y))
#define positive(x) ((x) > 0)
#define nonnegative(x) ((x) >= 0)
#define flag(x) (x)
#endif

#define WIDTH (sizeof(word) / sizeof(int32_t))

/* Unaligned loads and stores with no pointer punning. */
static inline word load(const int32_t *p)
{
    word v;
    memcpy(&v, p, sizeof v);
    return v;
}

static inline void store(int32_t *p, word v)
{
    memcpy(p, &v, sizeof v);
}

static inline word square(word x) { return mul(x, x); }
static inline word twice(word x) { return add(x, x); }

/* Three equal diagonal entries d and off-diagonal entries x, y and z. */
static inline word det3(word d, word x, word y, word z)
{
    word gap = sub(square(d), add(square(x), add(square(y), square(z))));
    return add(mul(d, gap), twice(mul(x, mul(y, z))));
}

#endif
