#include "engine.h"
#include <stdbool.h>

/*
 * Private bounded batches supplied by the harness, including its mutations.
 * A,Z <= 65, mass < 70 million, binding <= 100001. Incoming and outgoing
 * sums fit signed 32 bits and their squares fit signed 64 bits.
 * Rates 1..6, 0 <= p,d <= 1001, w <= 101. The decay products are grouped so
 * every multiplier fits signed 32 bits. Even 2*w*d^3 < 2^38.
 */
static void reaction_row(const Column *src, Column *dst, size_t i)
{
    int64_t da = 0, dz = 0, qb = 0;
    bool ok = true;
    for (int j = 0; j < 4; ++j) {
        int sign = j < 2 ? 1 : -1;
        int64_t a = src[A+j].row[i], z = src[Z+j].row[i];
        int64_t m = src[MASS+j].row[i], b = src[BIND+j].row[i];
        da += sign * a;
        dz += sign * z;
        qb -= sign * b;
        ok &= a > 0 && z >= 0 && z <= a && m > 0;
        ok &= m + b == 1000003 * a - 11 * z;
    }

    int64_t ma = src[MASS].row[i], mx = src[MASS+1].row[i];
    int64_t in = ma + mx, out = src[MASS+2].row[i] + src[MASS+3].row[i];
    int64_t gap = out - in;
    int64_t nr = 2 * gap * in, rel = out * out - in * in;
    int64_t loss = gap * ma;
    ok &= da == 0 && dz == 0 && gap > 0 && qb == -gap && src[Q].row[i] == qb;
    ok &= rel > nr && nr > 2 * gap * mx && rel - nr == gap * gap;
    ok &= nr - 2 * gap * mx == 2 * loss && loss > 0;
    ok &= src[NR].row[i] == nr && src[REL].row[i] == rel;

    dst[DELTA_A].row[i] = da;
    dst[DELTA_Z].row[i] = dz;
    dst[MASS_Q].row[i] = -gap;
    dst[BIND_Q].row[i] = qb;
    dst[NR_NUM].row[i] = nr;
    dst[REL_NUM].row[i] = rel;
    dst[LOSS_NUM].row[i] = loss;
    dst[REACTION_OK].row[i] = ok;
}

/* Factored Bateman polynomials for any permutation of (1,2,3), then 0. */
static void chain_row(const Column *src, Column *dst, size_t i)
{
    int64_t a = src[RATE1].row[i], b = src[RATE2].row[i], c = src[RATE3].row[i];
    int64_t p = src[P].row[i], d = src[D].row[i], w = src[W].row[i], h = d - p;
    int64_t first = a == 1 ? d*d : (a == 2 ? d*p : p*p);
    int64_t n1 = (2*w*p) * first;
    int64_t n2 = (w*a*p*h) * ((c-1)*d + (3-c)*p);
    int64_t n3 = (w*a*b*p) * (h*h);
    int64_t n4 = (2*w*h) * (h*h);
    int64_t total = n1 + n2 + n3 + n4;
    bool ok = a+b+c == 6 && a*b*c == 6 && w > 0 && p > 0 && p <= d;
    ok &= n1 == src[N1].row[i] && n2 == src[N2].row[i];
    ok &= n3 == src[N3].row[i] && n4 == src[N4].row[i];
    ok &= total == src[INITIAL].row[i] && total == (2*w*d) * (d*d);
    dst[POP1].row[i] = n1;
    dst[POP2].row[i] = n2;
    dst[POP3].row[i] = n3;
    dst[POP4].row[i] = n4;
    dst[TOTAL].row[i] = total;
    dst[CHAIN_OK].row[i] = ok;
}

static void scalar_reaction(const Column *src, Column *dst, size_t n)
{
    for (size_t i = 0; i < n; ++i)
        reaction_row(src, dst, i);
}

static void scalar_chain(const Column *src, Column *dst, size_t n)
{
    for (size_t i = 0; i < n; ++i)
        chain_row(src, dst, i);
}

#if (defined(__x86_64__) || defined(__i386__)) && (defined(__GNUC__) || defined(__clang__))
#define HAS_TARGETS
#include <immintrin.h>
#define LANES 4
#include "vector.h"
#undef LANES
#define LANES 8
#include "vector.h"
#undef LANES
#endif

size_t available(Engine engines[MAX_ENGINES])
{
    size_t n = 0;
    engines[n++] = (Engine){"scalar", {scalar_reaction, scalar_chain}};
#ifdef HAS_TARGETS
    __builtin_cpu_init();
    if (__builtin_cpu_supports("avx2"))
        engines[n++] = (Engine){"avx2", {avx2_reaction, avx2_chain}};
    if (__builtin_cpu_supports("avx512f"))
        engines[n++] = (Engine){"avx512f", {avx512_reaction, avx512_chain}};
#endif
    return n;
}
