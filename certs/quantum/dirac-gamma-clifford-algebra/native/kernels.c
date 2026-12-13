#include "batch.h"

void scalar(const Batch *a, const Batch *b, Batch *out)
{
    for (int lane = 0; lane < LANES; ++lane) {
        for (int i = 0; i < DIM; ++i) {
            for (int j = 0; j < DIM; ++j) {
                int64_t re = 0, im = 0;
                for (int k = 0; k < DIM; ++k) {
                    const Entry *x = &a->at[i][k], *y = &b->at[k][j];
                    re += x->re[lane] * y->re[lane] - x->im[lane] * y->im[lane];
                    im += x->re[lane] * y->im[lane] + x->im[lane] * y->re[lane];
                }
                out->at[i][j].re[lane] = re;
                out->at[i][j].im[lane] = im;
            }
        }
    }
}

#if defined(__x86_64__) || defined(__i386__)
#include <immintrin.h>

/* No global vector flags. The two instantiations use only their target ISA. */
#define TARGET __attribute__((target("avx2")))
#define VECTOR __m256i
#define OP(x) _mm256_ ## x
#define ZERO _mm256_setzero_si256()
#define LOAD(p) _mm256_load_si256((const __m256i *)(p))
#define STORE(p,v) _mm256_store_si256((__m256i *)(p), (v))
#define PRODUCT product256
#define KERNEL avx2
#include "vector.h"

#define TARGET __attribute__((target("avx512f")))
#define VECTOR __m512i
#define OP(x) _mm512_ ## x
#define ZERO _mm512_setzero_si512()
#define LOAD(p) _mm512_load_si512(p)
#define STORE(p,v) _mm512_store_si512((p), (v))
#define PRODUCT product512
#define KERNEL avx512f
#include "vector.h"

#endif

int available(Engine engines[MAX_ENGINES])
{
    int count = 0;
    engines[count++] = (Engine){"scalar", scalar};
#if defined(__x86_64__) || defined(__i386__)
    __builtin_cpu_init();
    if (__builtin_cpu_supports("avx2"))
        engines[count++] = (Engine){"avx2", avx2};
    if (__builtin_cpu_supports("avx512f"))
        engines[count++] = (Engine){"avx512f", avx512f};
#endif
    return count;
}
