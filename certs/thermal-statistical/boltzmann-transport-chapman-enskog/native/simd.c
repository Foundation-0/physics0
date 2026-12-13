#include "kinetic.h"

#ifdef X86_SIMD
#include <immintrin.h>
#include <string.h>

/* The same lane arithmetic is compiled twice. Target attributes keep baseline
   code usable on machines without vector support. */
#define WIDTH 32
#define TARGET __attribute__((target("avx2")))
#define LATTICE avx2_lattice
#define RATES avx2_rates
#define PRODUCT(x,y) ((V)_mm256_mul_epu32((__m256i)(x), (__m256i)(y)))
#include "packed.inc"
#undef WIDTH
#undef TARGET
#undef LATTICE
#undef RATES
#undef PRODUCT

#define WIDTH 64
#define TARGET __attribute__((target("avx512f")))
#define LATTICE avx512_lattice
#define RATES avx512_rates
#define PRODUCT(x,y) ((V)_mm512_mul_epu32((__m512i)(x), (__m512i)(y)))
#include "packed.inc"
#endif
