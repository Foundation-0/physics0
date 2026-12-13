#include "engine.h"

static void product_scalar(const Inputs *x, Batch *restrict z, size_t begin, size_t end)
{
    const Batch *a = &x->left, *b = &x->right;
    for (size_t j = begin; j < end; ++j) {
        for (int row = 0; row < 2; ++row) {
            for (int col = 0; col < 2; ++col) {
                int64_t re = 0, im = 0;
                for (int k = 0; k < 2; ++k) {
                    int i = 4 * row + 2 * k, h = 4 * k + 2 * col;
                    re += a->col[i][j] * b->col[h][j] - a->col[i+1][j] * b->col[h+1][j];
                    im += a->col[i][j] * b->col[h+1][j] + a->col[i+1][j] * b->col[h][j];
                }
                int pos = 4 * row + 2 * col;
                z->col[pos][j] = re;
                z->col[pos+1][j] = im;
            }
        }
        int64_t den = a->col[DEN][j] * b->col[DEN][j];
        z->col[DEN][j] = den;
        z->col[DEF_RE][j] = z->col[AR][j] * z->col[DR][j] - z->col[AI][j] * z->col[DI][j]
                          - z->col[BR][j] * z->col[CR][j] + z->col[BI][j] * z->col[CI][j]
                          - den * den;
        z->col[DEF_IM][j] = z->col[AR][j] * z->col[DI][j] + z->col[AI][j] * z->col[DR][j]
                          - z->col[BR][j] * z->col[CI][j] - z->col[BI][j] * z->col[CR][j];
    }
}

static void bloch_scalar(const Inputs *x, Batch *restrict z, size_t begin, size_t end)
{
    for (size_t j = begin; j < end; ++j) {
        int64_t t = x->trace[j], d2 = x->scale[j] * x->scale[j];
        int64_t disc = 4 * d2 - t * t;
        int64_t prev = 0, cur = 1;
        for (unsigned k = 0; k < x->degree; ++k) {
            int64_t next = t * cur - d2 * prev;
            prev = cur;
            cur = next;
        }
        z->col[POLY][j] = cur;
        z->col[DISC][j] = disc;
        z->col[BAND][j] = (disc > 0) - (disc < 0);
    }
}

#if defined(__x86_64__) || defined(__i386__)
#include <immintrin.h>

#define TARGET __attribute__((target("avx2")))
#define NAME(fn) fn##_avx2
#define V __m256i
#define LOAD(p) _mm256_loadu_si256((const __m256i *)(p))
#define STORE(p,v) _mm256_storeu_si256((__m256i *)(p), (v))
#define ZERO _mm256_setzero_si256()
#define ONE _mm256_set1_epi64x(1)
#define ADD _mm256_add_epi64
#define SUB _mm256_sub_epi64
#define MUL _mm256_mul_epi32
#define NEGATIVE(v) _mm256_srli_epi64((v), 63)
#include "lanes.h"

#define TARGET __attribute__((target("avx512f")))
#define NAME(fn) fn##_avx512f
#define V __m512i
#define LOAD(p) _mm512_loadu_si512(p)
#define STORE(p,v) _mm512_storeu_si512((p), (v))
#define ZERO _mm512_setzero_si512()
#define ONE _mm512_set1_epi64(1)
#define ADD _mm512_add_epi64
#define SUB _mm512_sub_epi64
#define MUL _mm512_mul_epi32
#define NEGATIVE(v) _mm512_srli_epi64((v), 63)
#include "lanes.h"
#endif

size_t available_backends(Backend backends[MAX_BACKENDS])
{
    size_t count = 0;
    backends[count++] = (Backend){"scalar", product_scalar, bloch_scalar};
#if defined(__x86_64__) || defined(__i386__)
    __builtin_cpu_init();
    if (__builtin_cpu_supports("avx2"))
        backends[count++] = (Backend){"avx2", product_avx2, bloch_avx2};
    if (__builtin_cpu_supports("avx512f"))
        backends[count++] = (Backend){"avx512f", product_avx512f, bloch_avx512f};
#endif
    return count;
}
