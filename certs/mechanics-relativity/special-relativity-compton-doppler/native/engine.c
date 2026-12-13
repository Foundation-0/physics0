#include "engine.h"

static int64_t sq(int64_t x)
{
    return x * x;
}

static int64_t norm(int64_t e, int64_t x, int64_t y, int64_t z)
{
    return sq(e) - sq(x) - sq(y) - sq(z);
}

static void scalar_row(const Input *in, Output *out, size_t i)
{
    const int64_t a = in->a[i], b = in->b[i], c = in->c[i], d = in->d[i];
    const int64_t e = in->energy[i], x = in->x[i];
    const int64_t y = in->y[i], z = in->z[i];

    /* Apply the boost along the two null directions. */
    const int64_t plus = sq(b + a), minus = sq(b - a);
    const int64_t g = (plus + minus) / 2, k = (plus - minus) / 2;
    const int64_t l = in->boost_scale[i];
    const int64_t ep = in->boosted[i];
    const int64_t xp = (minus * (e + x) - plus * (e - x)) / 2;
    const int64_t invariant = norm(ep, xp, l * y, l * z);
    out->v[BOOSTED_X][i] = xp;
    out->v[MINKOWSKI][i] = invariant;
    out->v[R_GAMMA][i] = sq(g) - sq(k) - sq(l);
    out->v[R_ENERGY][i] = ep - (minus * (e + x) + plus * (e - x)) / 2;
    out->v[R_NORM][i] = invariant - sq(l) * norm(e, x, y, z);

    const int64_t n = in->composed[i], h = b * d + a * c;
    const int64_t gap = sq(h) - sq(n);
    const int64_t product = (h + n) * (b - a) * (d - c);
    out->v[DENOMINATOR][i] = h;
    out->v[GAP][i] = gap;
    out->v[DOPPLER_PRODUCT][i] = product;
    out->v[R_COMPOSITION][i] = n - (a * d + b * c);
    out->v[R_CLOSURE][i] = gap - l * (sq(d) - sq(c));
    out->v[R_DOPPLER][i] = product - (h - n) * (b + a) * (d + c);

    /* Multiply all four-vectors by q, the scattered photon's denominator. */
    const int64_t m = in->mass[i], w = in->omega[i], q = in->denom[i];
    const int64_t l0 = in->scale[i], cx = in->cosine[i], sy = in->sine[i];
    const int64_t rest = m * q, beam = w * q;
    const int64_t f = m * w * l0, fx = m * w * cx, fy = m * w * sy;
    const int64_t s = norm(rest + beam, beam, 0, 0);
    const int64_t t = norm(beam - f, beam - fx, -fy, 0);
    const int64_t u = norm(rest - f, -fx, -fy, 0);
    out->v[SCATTERED_ENERGY][i] = f;
    out->v[MANDELSTAM_S][i] = s;
    out->v[MANDELSTAM_T][i] = t;
    out->v[MANDELSTAM_U][i] = u;
    out->v[R_CIRCLE][i] = sq(l0) - sq(cx) - sq(sy);
    out->v[R_SHIFT][i] = m * (beam - f) - m * sq(w) * (l0 - cx);
    out->v[R_RECOIL][i] = norm(rest + beam - f, beam - fx, -fy, 0) - sq(rest);
    out->v[R_MANDELSTAM][i] = s + t + u - 2 * sq(rest);
}

static void scalar(const Input *in, Output *out, size_t count)
{
    for (size_t i = 0; i < count; ++i)
        scalar_row(in, out, i);
}

#if defined(__x86_64__) || defined(__i386__)
#include <immintrin.h>

#define AVX_WIDTH 256
#include "simd.h"
#undef AVX_WIDTH
#define AVX_WIDTH 512
#include "simd.h"
#undef AVX_WIDTH
#endif

size_t discover(Backend available[MAX_BACKENDS])
{
    size_t n = 0;
    available[n++] = (Backend){"scalar", scalar};
#if defined(__x86_64__) || defined(__i386__)
    /* Feature tests include OS support for saving extended registers. */
    __builtin_cpu_init();
    if (__builtin_cpu_supports("avx2"))
        available[n++] = (Backend){"avx2", avx2};
    if (__builtin_cpu_supports("avx512f"))
        available[n++] = (Backend){"avx512f", avx512f};
#endif
    return n;
}
