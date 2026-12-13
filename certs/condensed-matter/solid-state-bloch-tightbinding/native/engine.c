#include "engine.h"

#if defined(__x86_64__) || defined(__i386__)
#include <immintrin.h>
#define VECTOR_KERNELS
#endif

/* Gather from the opposite sublattice. B sees the forward displacements
   in the honeycomb unit cell convention, A sees their inverses. */
typedef struct {
    int p, q, r, s;
} stencil;

static stencil neighbors(enum kind kind, int site)
{
    int x = site % NX, y = (site % SITES) / NX;
    int base = site < SITES ? SITES : 0;
    int here = base + x + NX * y;
    int east = base + (x + 1) % NX + NX * y;
    int west = base + (x + NX - 1) % NX + NX * y;
    int north = base + x + NX * ((y + 1) % NY);
    int south = base + x + NX * ((y + NY - 1) % NY);
    if (kind == SQUARE)
        return (stencil){east, west, north, south};
    if (site < SITES)
        return (stencil){here, west, south, -1};
    return (stencil){here, east, north, -1};
}

static void scalar(const batch *in, result *out, enum kind kind, int begin, int end)
{
    if (kind == SSH) {
        for (int i = begin; i < end; ++i) {
            int64_t v = in->v[i], w = in->w[i];
            int64_t x = v * in->d[i] + w * in->a[i], y = w * in->b[i];
            out->value[ENERGY][i] = x * x + y * y;
            out->value[PHASE][i] = (w > v) - (w < v);
        }
        for (int m = 0; m < CELLS; ++m) {
            for (int i = begin; i < end; ++i) {
                int64_t v = in->v[i], w = in->w[i];
                int64_t a = v * in->edge[CELLS + m][i];
                int64_t b = v * in->edge[m][i];
                if (m > 0)
                    a += w * in->edge[CELLS + m - 1][i];
                if (m + 1 < CELLS)
                    b += w * in->edge[m + 1][i];
                out->value[EDGE + m][i] = a;
                out->value[EDGE + CELLS + m][i] = b;
            }
        }
        return;
    }

    for (int j = 0; j < 2 * SITES; ++j) {
        stencil n = neighbors(kind, j);
        for (int i = begin; i < end; ++i) {
            int64_t a = in->psi[n.p][i] + in->psi[n.q][i] + in->psi[n.r][i];
            int64_t b = in->gamma_psi[n.p][i] + in->gamma_psi[n.q][i]
                      + in->gamma_psi[n.r][i];
            if (n.s >= 0) {
                a += in->psi[n.s][i];
                b += in->gamma_psi[n.s][i];
            }
            int64_t hpsi = in->h[i] * a;
            out->value[ACTION + j][i] = hpsi;
            out->value[ANTI + j][i] = in->h[i] * b + (j < SITES ? hpsi : -hpsi);
        }
    }
}

#ifdef VECTOR_KERNELS
#define V4 __attribute__((target("avx2")))
#define V8 __attribute__((target("avx512f")))

static inline V4 __m256i read4(const int64_t *p)
{
    return _mm256_loadu_si256((const __m256i_u *)p);
}

static inline V4 void write4(int64_t *p, __m256i x)
{
    _mm256_storeu_si256((__m256i_u *)p, x);
}

static inline V4 __m256i sum4(const row *field, stencil n, int i)
{
    __m256i pq = _mm256_add_epi64(read4(field[n.p] + i), read4(field[n.q] + i));
    __m256i rs = read4(field[n.r] + i);
    if (n.s >= 0)
        rs = _mm256_add_epi64(rs, read4(field[n.s] + i));
    return _mm256_add_epi64(pq, rs);
}

static V4 void avx2(const batch *in, result *out, enum kind kind, int begin, int end)
{
    int stop = end - (end - begin) % 4;
    if (kind == SSH) {
        for (int i = begin; i < stop; i += 4) {
            __m256i v = read4(in->v + i), w = read4(in->w + i);
            __m256i x = _mm256_add_epi64(_mm256_mul_epi32(v, read4(in->d + i)),
                                         _mm256_mul_epi32(w, read4(in->a + i)));
            __m256i y = _mm256_mul_epi32(w, read4(in->b + i));
            write4(out->value[ENERGY] + i,
                   _mm256_add_epi64(_mm256_mul_epi32(x, x), _mm256_mul_epi32(y, y)));
            /* A true comparison lane is all ones, i.e. -1. */
            write4(out->value[PHASE] + i,
                   _mm256_sub_epi64(_mm256_cmpgt_epi64(v, w), _mm256_cmpgt_epi64(w, v)));
        }
        for (int m = 0; m < CELLS; ++m) {
            for (int i = begin; i < stop; i += 4) {
                __m256i v = read4(in->v + i), w = read4(in->w + i);
                __m256i a = _mm256_mul_epi32(v, read4(in->edge[CELLS + m] + i));
                __m256i b = _mm256_mul_epi32(v, read4(in->edge[m] + i));
                if (m > 0)
                    a = _mm256_add_epi64(a, _mm256_mul_epi32(w, read4(in->edge[CELLS + m - 1] + i)));
                if (m + 1 < CELLS)
                    b = _mm256_add_epi64(b, _mm256_mul_epi32(w, read4(in->edge[m + 1] + i)));
                write4(out->value[EDGE + m] + i, a);
                write4(out->value[EDGE + CELLS + m] + i, b);
            }
        }
    } else {
        for (int j = 0; j < 2 * SITES; ++j) {
            stencil n = neighbors(kind, j);
            for (int i = begin; i < stop; i += 4) {
                __m256i h = read4(in->h + i);
                __m256i a = _mm256_mul_epi32(h, sum4(in->psi, n, i));
                __m256i b = _mm256_mul_epi32(h, sum4(in->gamma_psi, n, i));
                write4(out->value[ACTION + j] + i, a);
                write4(out->value[ANTI + j] + i,
                       j < SITES ? _mm256_add_epi64(b, a) : _mm256_sub_epi64(b, a));
            }
        }
    }
    if (stop != end)
        scalar(in, out, kind, stop, end);
}

static inline V8 __m512i sum8(const row *field, stencil n, int i)
{
    __m512i x = _mm512_loadu_si512(field[n.p] + i);
    __m512i y = _mm512_loadu_si512(field[n.q] + i);
    __m512i z = _mm512_loadu_si512(field[n.r] + i);
    if (n.s >= 0)
        z = _mm512_add_epi64(z, _mm512_loadu_si512(field[n.s] + i));
    return _mm512_add_epi64(_mm512_add_epi64(x, y), z);
}

static V8 void avx512f(const batch *in, result *out, enum kind kind, int begin, int end)
{
    int stop = end - (end - begin) % 8;
    if (kind == SSH) {
        for (int i = begin; i < stop; i += 8) {
            __m512i v = _mm512_loadu_si512(in->v + i);
            __m512i w = _mm512_loadu_si512(in->w + i);
            __m512i x = _mm512_add_epi64(_mm512_mul_epi32(v, _mm512_loadu_si512(in->d + i)),
                                         _mm512_mul_epi32(w, _mm512_loadu_si512(in->a + i)));
            __m512i y = _mm512_mul_epi32(w, _mm512_loadu_si512(in->b + i));
            __m512i e = _mm512_add_epi64(_mm512_mul_epi32(x, x), _mm512_mul_epi32(y, y));
            __m512i phase = _mm512_maskz_set1_epi64(_mm512_cmpgt_epi64_mask(w, v), 1);
            phase = _mm512_mask_set1_epi64(phase, _mm512_cmpgt_epi64_mask(v, w), -1);
            _mm512_storeu_si512(out->value[ENERGY] + i, e);
            _mm512_storeu_si512(out->value[PHASE] + i, phase);
        }
        for (int m = 0; m < CELLS; ++m) {
            for (int i = begin; i < stop; i += 8) {
                __m512i v = _mm512_loadu_si512(in->v + i);
                __m512i w = _mm512_loadu_si512(in->w + i);
                __m512i a = _mm512_mul_epi32(v, _mm512_loadu_si512(in->edge[CELLS + m] + i));
                __m512i b = _mm512_mul_epi32(v, _mm512_loadu_si512(in->edge[m] + i));
                if (m > 0) {
                    __m512i prev = _mm512_loadu_si512(in->edge[CELLS + m - 1] + i);
                    a = _mm512_add_epi64(a, _mm512_mul_epi32(w, prev));
                }
                if (m + 1 < CELLS) {
                    __m512i next = _mm512_loadu_si512(in->edge[m + 1] + i);
                    b = _mm512_add_epi64(b, _mm512_mul_epi32(w, next));
                }
                _mm512_storeu_si512(out->value[EDGE + m] + i, a);
                _mm512_storeu_si512(out->value[EDGE + CELLS + m] + i, b);
            }
        }
    } else {
        for (int j = 0; j < 2 * SITES; ++j) {
            stencil n = neighbors(kind, j);
            for (int i = begin; i < stop; i += 8) {
                __m512i h = _mm512_loadu_si512(in->h + i);
                __m512i a = _mm512_mul_epi32(h, sum8(in->psi, n, i));
                __m512i b = _mm512_mul_epi32(h, sum8(in->gamma_psi, n, i));
                __m512i anti = j < SITES ? _mm512_add_epi64(b, a) : _mm512_sub_epi64(b, a);
                _mm512_storeu_si512(out->value[ACTION + j] + i, a);
                _mm512_storeu_si512(out->value[ANTI + j] + i, anti);
            }
        }
    }
    if (stop != end)
        scalar(in, out, kind, stop, end);
}
#endif

int engines(engine enabled[3])
{
    int count = 0;
    enabled[count++] = (engine){0, "scalar", scalar};
#ifdef VECTOR_KERNELS
    /* Compiler CPUID dispatch also checks OS support for vector state. */
    __builtin_cpu_init();
    if (__builtin_cpu_supports("avx2"))
        enabled[count++] = (engine){1, "avx2", avx2};
    if (__builtin_cpu_supports("avx512f"))
        enabled[count++] = (engine){2, "avx512f", avx512f};
#endif
    return count;
}
