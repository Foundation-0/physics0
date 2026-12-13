#include "kernels.h"

static void lrl_tail(const Table *in, Table *out, size_t start, size_t n)
{
    for (size_t i = start; i < n; ++i) {
        int64_t x = in->col[RX][i], y = in->col[RY][i], z = in->col[RZ][i];
        int64_t u = in->col[PX][i], v = in->col[PY][i], w = in->col[PZ][i];
        int64_t d = in->col[RHO][i], mk = in->col[MASS][i] * in->col[COUPLING][i];
        int64_t lx = y * w - z * v, ly = z * u - x * w, lz = x * v - y * u;
        int64_t bx = d * (v * lz - w * ly) - mk * x;
        int64_t by = d * (w * lx - u * lz) - mk * y;
        int64_t bz = d * (u * ly - v * lx) - mk * z;
        int64_t q = d * (u * u + v * v + w * w) - 2 * mk;
        out->col[LX][i] = lx;
        out->col[LY][i] = ly;
        out->col[LZ][i] = lz;
        out->col[BX][i] = bx;
        out->col[BY][i] = by;
        out->col[BZ][i] = bz;
        out->col[DOT][i] = bx * lx + by * ly + bz * lz;
        out->col[B_SQUARED][i] = bx * bx + by * by + bz * bz;
        out->col[ENERGY_SIDE][i] = (mk * d) * (mk * d)
            + d * q * (lx * lx + ly * ly + lz * lz);
    }
}

static void ritz_tail(const Table *in, Table *out, size_t start, size_t n)
{
    for (size_t i = start; i < n; ++i) {
        int64_t a = in->col[LOW][i], b = in->col[MID][i], c = in->col[HIGH][i];
        int64_t aa = a * a, bb = b * b, cc = c * c;
        out->col[N_AB][i] = bb - aa;
        out->col[D_AB][i] = aa * bb;
        out->col[N_BC][i] = cc - bb;
        out->col[D_BC][i] = bb * cc;
        out->col[N_AC][i] = cc - aa;
        out->col[D_AC][i] = aa * cc;
        out->col[RITZ_SUM][i] = (bb - aa) * cc + (cc - bb) * aa;
        out->col[RITZ_DIRECT][i] = (cc - aa) * bb;
    }
}

static void scalar_lrl(const Table *in, Table *out, size_t n)
{
    lrl_tail(in, out, 0, n);
}

static void scalar_ritz(const Table *in, Table *out, size_t n)
{
    ritz_tail(in, out, 0, n);
}

#if defined(__x86_64__) || defined(__i386__)
#include <immintrin.h>

#define TARGET __attribute__((target("avx2")))
#define LANES 4
#define LRL_FN avx2_lrl
#define RITZ_FN avx2_ritz
#define V __m256i
#define LOAD _mm256_loadu_si256
#define STORE _mm256_storeu_si256
#define ADD _mm256_add_epi64
#define SUB _mm256_sub_epi64
#define MUL _mm256_mul_epi32
#include "packed.inc"

#define TARGET __attribute__((target("avx512f")))
#define LANES 8
#define LRL_FN avx512_lrl
#define RITZ_FN avx512_ritz
#define V __m512i
#define LOAD _mm512_loadu_si512
#define STORE _mm512_storeu_si512
#define ADD _mm512_add_epi64
#define SUB _mm512_sub_epi64
#define MUL _mm512_mul_epi32
#include "packed.inc"
#endif

size_t available_engines(Engine engines[MAX_ENGINES])
{
    size_t n = 0;
#if defined(__x86_64__) || defined(__i386__)
    __builtin_cpu_init();
    if (__builtin_cpu_supports("avx512f"))
        engines[n++] = (Engine){"AVX-512F", avx512_lrl, avx512_ritz};
    if (__builtin_cpu_supports("avx2"))
        engines[n++] = (Engine){"AVX2", avx2_lrl, avx2_ritz};
#endif
    engines[n++] = (Engine){"scalar", scalar_lrl, scalar_ritz};
    return n;
}
