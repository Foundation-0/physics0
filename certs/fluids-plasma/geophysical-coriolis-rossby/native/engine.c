#include "engine.h"
#include <string.h>

void wrap(Field f, int h, int w)
{
    int p = PITCH;
    f += FIRST - 1; /* Move the origin to the southwest halo corner. */
    for (int i = p; i <= h * p; i += p) {
        f[i] = f[i + w];
        f[i + w + 1] = f[i + 1];
    }
    memcpy(f, f + h * p, sizeof *f * (w+2));
    memcpy(f + (h + 1) * p, f + p, sizeof *f * (w+2));
}

static inline int64_t lap(const int64_t *a, int p)
{
    return a[1] + a[-1] + a[p] + a[-p] - 4 * a[0];
}

/* Index i is the center. Increasing row number points north. */
static inline void cell(const Grid *in, Output *out, int i, int p)
{
    const int64_t *a = in->psi + i, *b = out->zeta + i;
    int64_t u = (a[1] - a[-1]) * (b[p] - b[-p])
              - (a[p] - a[-p]) * (b[1] - b[-1]);
    int64_t v = a[1] * (b[1+p] - b[1-p]) - a[-1] * (b[-1+p] - b[-1-p])
              - a[p] * (b[p+1] - b[p-1]) + a[-p] * (b[-p+1] - b[-p-1]);
    int64_t w = b[p] * (a[p+1] - a[p-1]) - b[-p] * (a[-p+1] - a[-p-1])
              - b[1] * (a[1+p] - a[1-p]) + b[-1] * (a[-1+p] - a[-1-p]);
    int64_t t = u + v + w;
    out->jac[PP][i] = u;
    out->jac[PX][i] = v;
    out->jac[XP][i] = w;
    out->jac[AVG][i] = t;
    out->sum[MASS] += t;
    out->sum[ENERGY] += *a * t;
    out->sum[ENSTROPHY] += *b * t;
}

static void scalar_grid(const Grid *in, Output *out)
{
    int h = in->height, w = in->width, p = PITCH;
    for (int y = 1; y <= h; ++y)
        for (int i = row_start(y); i < row_start(y) + w; ++i)
            out->zeta[i] = lap(in->psi + i, p);
    wrap(out->zeta, h, w);
    memset(out->sum, 0, sizeof out->sum);
    for (int y = 1; y <= h; ++y)
        for (int i = row_start(y); i < row_start(y) + w; ++i)
            cell(in, out, i, p);
}

static inline void wave(size_t i, const Waves *in, Dispersion *out)
{
    int64_t x = in->x[i], y = in->y[i], d = x*x + y*y + in->g[i];
    int64_t gn = in->b[i] * in->l[i] * (x*x - y*y - in->g[i]);
    out->wn[i] = -in->b[i] * x;
    out->wd[i] = d;
    out->gn[i] = gn;
    out->gd[i] = d*d;
    out->sign[i] = (gn > 0) - (gn < 0);
}

static void scalar_waves(size_t n, const Waves *in, Dispersion *out)
{
    for (size_t i = 0; i < n; ++i)
        wave(i, in, out);
}

#if !defined(SCALAR_ONLY) && (defined(__x86_64__) || defined(__i386__)) && \
    (defined(__GNUC__) || defined(__clang__))
#define HAVE_VECTORS
#include <immintrin.h>

#include "vector.inc"
#define WIDE
#include "vector.inc"
#endif

/* The CPU query includes the operating system's enabled vector state. */
size_t engines(Engine list[3])
{
    size_t n = 0;
    list[n++] = (Engine){"scalar", scalar_grid, scalar_waves};
#ifdef HAVE_VECTORS
    if (__builtin_cpu_supports("avx2"))
        list[n++] = (Engine){"AVX2", grid256, waves256};
    if (__builtin_cpu_supports("avx512f"))
        list[n++] = (Engine){"AVX-512F", grid512, waves512};
#endif
    return n;
}
