#include "engine.h"

static void mac_range(const Grid *g, GridResult *r, int first, int n)
{
    for (int j = 0; j < NY; ++j) {
        int top = (j + 1) % NY, bottom = (j + NY - 1) % NY;
        for (int i = 0; i < NX; ++i) {
            int right = (i + 1) % NX, left = (i + NX - 1) % NX;
            for (int k = first; k < n; ++k) {
                int64_t x = g->sx[k], y = g->sy[k];
                int64_t u = g->u[j][i][k], v = g->v[j][i][k], p = g->p[j][i][k];
                int64_t div = x * (u - g->u[j][left][k]) + y * (v - g->v[bottom][i][k]);
                int64_t gx = x * (g->p[j][right][k] - p);
                int64_t gy = y * (g->p[top][i][k] - p);
                r->div[j][i][k] = div;
                r->curl[j][i][k] = x * (g->v[j][right][k] - v) - y * (g->u[top][i][k] - u);
                r->adjoint[j][i][k] = u * gx + v * gy + p * div;
            }
        }
    }
}

static void flow_range(const Profile *f, ProfileResult *r, int first, int n)
{
    for (int j = 0; j < N; ++j) {
        for (int k = first; k < n; ++k) {
            int64_t previous = j ? r->flux[j-1][k] : 0;
            int64_t slope = f->u[j+1][k] - f->u[j][k];
            int64_t flux = f->conductivity[j][k] * slope;
            r->flux[j][k] = flux;
            r->momentum[j][k] = flux - previous + f->source[j][k];
            r->loss[j][k] = flux * slope;
            r->work[j][k] = f->source[j][k] * f->u[j][k];
        }
    }
}

static void mac_scalar(const Grid *g, GridResult *r, int n)
{
    mac_range(g, r, 0, n);
}

static void flow_scalar(const Profile *f, ProfileResult *r, int n)
{
    flow_range(f, r, 0, n);
}

#if defined(__x86_64__) || defined(__i386__)
#include <immintrin.h>

#define V __m256i
#define WIDTH 4
#define MAC mac_avx2
#define FLOW flow_avx2
#define TARGET __attribute__((target("avx2")))
#define LOAD(a) _mm256_loadu_si256((const __m256i *)&(a)[k])
#define STORE(a, v) _mm256_storeu_si256((__m256i *)&(a)[k], (v))
#define ADD _mm256_add_epi64
#define SUB _mm256_sub_epi64
#define MUL _mm256_mul_epi32
#define ZERO _mm256_setzero_si256
#include "vectors.inc"

#define V __m512i
#define WIDTH 8
#define MAC mac_avx512f
#define FLOW flow_avx512f
#define TARGET __attribute__((target("avx512f")))
#define LOAD(a) _mm512_loadu_si512(&(a)[k])
#define STORE(a, v) _mm512_storeu_si512(&(a)[k], (v))
#define ADD _mm512_add_epi64
#define SUB _mm512_sub_epi64
#define MUL _mm512_mul_epi32
#define ZERO _mm512_setzero_si512
#include "vectors.inc"
#endif

int available_engines(Engine engines[MAX_ENGINES])
{
    int n = 0;
    engines[n++] = (Engine){"scalar", mac_scalar, flow_scalar};
#if defined(__x86_64__) || defined(__i386__)
    __builtin_cpu_init();
    if (__builtin_cpu_supports("avx2"))
        engines[n++] = (Engine){"avx2", mac_avx2, flow_avx2};
    if (__builtin_cpu_supports("avx512f"))
        engines[n++] = (Engine){"avx512f", mac_avx512f, flow_avx512f};
#endif
    return n;
}
