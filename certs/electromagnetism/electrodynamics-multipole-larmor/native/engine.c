#include "engine.h"

/* Upper triangle with the diagonal first. */
static const int row[] = {0, 1, 2, 0, 0, 1};
static const int col[] = {0, 1, 2, 1, 2, 2};

/* |charge| <= 8192, |position_i|, |d_i| <= 1024. Even after translation,
   |position_i| <= 2048. The dipole is bounded by 2^26 before translation
   and the raw second moments by 2^38 afterwards. All projected entries
   are below 2^41 in magnitude. */
static void moments(const struct input *restrict in, struct output *restrict out,
                    size_t first, size_t end)
{
    for (size_t n = first; n < end; ++n) {
        int64_t d[] = {in->d[0][n], in->d[1][n], in->d[2][n]};
        int64_t a[COMPONENTS] = {0}, b[COMPONENTS] = {0}, change[COMPONENTS];
        int64_t q = 0, p[3] = {0};
        for (int k = 0; k < POINTS; ++k) {
            int64_t w = in->point[k].charge[n], r[3], moved[3];
            q += w;
            for (int i = 0; i < 3; ++i) {
                r[i] = in->point[k].position[i][n];
                moved[i] = r[i] - d[i];
                p[i] += w * r[i];
            }
            for (int h = 0; h < COMPONENTS; ++h) {
                int i = row[h], j = col[h];
                a[h] += w * r[i] * r[j];
                b[h] += w * moved[i] * moved[j];
            }
        }
        for (int h = 0; h < COMPONENTS; ++h) {
            int i = row[h], j = col[h];
            change[h] = q * d[i] * d[j] - p[i] * d[j] - d[i] * p[j];
        }
        int64_t ta = a[XX] + a[YY] + a[ZZ];
        int64_t tb = b[XX] + b[YY] + b[ZZ];
        int64_t tc = change[XX] + change[YY] + change[ZZ];
        for (int h = 0; h < COMPONENTS; ++h) {
            out->base.v[h][n] = 3 * a[h] - (h < 3 ? ta : 0);
            out->shifted.v[h][n] = 3 * b[h] - (h < 3 ? tb : 0);
            out->predicted.v[h][n] = out->base.v[h][n] + 3 * change[h] - (h < 3 ? tc : 0);
        }
    }
}

/* 1 <= p < q <= 21, 0 <= s <= t <= 16. Both factors on either side of
   t(q^2-p^2)^3 num = q^4(q^2 t-p^2 s) den are <= 16 * 21^6 < 2^31. */
static void power(const struct input *restrict in, struct output *restrict out,
                  size_t first, size_t end)
{
    for (size_t n = first; n < end; ++n) {
        int64_t p2 = in->p[n] * in->p[n], q2 = in->q[n] * in->q[n];
        int64_t delta = q2 - p2;
        out->left[n] = in->t[n] * delta * delta * delta * in->num[n];
        out->right[n] = q2 * q2 * (q2 * in->t[n] - p2 * in->s[n]) * in->den[n];
    }
}

#if defined(__x86_64__) || defined(__i386__)
#include <immintrin.h>

#define WIDTH 4
#define TARGET __attribute__((target("avx2")))
#define MOMENTS moments_avx2
#define POWER power_avx2
#define V __m256i
#define LOAD(p) _mm256_loadu_si256((const void *)(p))
#define STORE(p,v) _mm256_storeu_si256((void *)(p), (v))
#define ADD _mm256_add_epi64
#define SUB _mm256_sub_epi64
#define MUL _mm256_mul_epi32
#define ZERO _mm256_setzero_si256
#include "lanes.h"

#define WIDTH 8
#define TARGET __attribute__((target("avx512f")))
#define MOMENTS moments_avx512f
#define POWER power_avx512f
#define V __m512i
#define LOAD(p) _mm512_loadu_si512((const void *)(p))
#define STORE(p,v) _mm512_storeu_si512((void *)(p), (v))
#define ADD _mm512_add_epi64
#define SUB _mm512_sub_epi64
#define MUL _mm512_mul_epi32
#define ZERO _mm512_setzero_si512
#include "lanes.h"
#endif

/* Increasing preference. The runtime feature tests include OS vector state. */
size_t available(struct engine engines[MAX_ENGINES])
{
    size_t count = 0;
    engines[count++] = (struct engine){"scalar", moments, power};
#if defined(__x86_64__) || defined(__i386__)
    __builtin_cpu_init();
    if (__builtin_cpu_supports("avx2"))
        engines[count++] = (struct engine){"avx2", moments_avx2, power_avx2};
    if (__builtin_cpu_supports("avx512f"))
        engines[count++] = (struct engine){"avx512f", moments_avx512f, power_avx512f};
#endif
    return count;
}
