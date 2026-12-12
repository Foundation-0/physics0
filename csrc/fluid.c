#include "fluid.h"

#if !defined(FV_SCALAR_ONLY) && (defined(__i386__) || defined(__x86_64__)) && \
    (defined(__GNUC__) || defined(__clang__))
#define FV_SIMD 1
#include "simd.h"
#else
#define FV_SIMD 0
#endif

int fv_supported(int isa)
{
    switch (isa) {
    case FV_AUTO:
    case FV_SCALAR:
        return 1;
#if FV_SIMD
    case FV_AVX2:
        return __builtin_cpu_supports("avx2") != 0;
    case FV_AVX512F:
        return __builtin_cpu_supports("avx512f") != 0;
#endif
    default:
        return 0;
    }
}

static int select_isa(int isa)
{
    if (isa != FV_AUTO)
        return isa;
    if (fv_supported(FV_AVX512F))
        return FV_AVX512F;
    return fv_supported(FV_AVX2) ? FV_AVX2 : FV_SCALAR;
}

static int valid_length(size_t n)
{
    return n && n <= INT32_MAX && n <= SIZE_MAX / sizeof(int64_t);
}

static int valid_grid(size_t w, size_t h, const int32_t *u, const int32_t *v)
{
    return u && v && w && h <= SIZE_MAX / w && valid_length(w * h);
}

static inline void grid_one(size_t i, size_t left, size_t right,
                            const int32_t *u, const int32_t *v,
                            const int32_t *below, const int32_t *above,
                            int64_t *div, int64_t *curl)
{
    div[i] = ((int64_t)u[right] - u[i]) + ((int64_t)above[i] - v[i]);
    curl[i] = ((int64_t)v[i] - v[left]) - ((int64_t)u[i] - below[i]);
}

int fv_grid(int isa, size_t w, size_t h, const int32_t *u, const int32_t *v,
            int64_t *div, int64_t *curl)
{
    if (!valid_grid(w, h, u, v) || !div || !curl)
        return FV_INVALID;
    isa = select_isa(isa);
    if (!fv_supported(isa))
        return FV_UNSUPPORTED;

    for (size_t j = 0; j < h; ++j) {
        const int32_t *ur = u + j * w, *vr = v + j * w;
        const int32_t *below = u + (j ? j - 1 : h - 1) * w;
        const int32_t *above = v + (j + 1 == h ? 0 : j + 1) * w;
        int64_t *d = div + j * w, *c = curl + j * w;
        grid_one(0, w - 1, w == 1 ? 0 : 1, ur, vr, below, above, d, c);
        size_t i = 1;
#if FV_SIMD
        if (isa == FV_AVX512F)
            i = grid_avx512(w, ur, vr, below, above, d, c);
        else if (isa == FV_AVX2)
            i = grid_avx2(w, ur, vr, below, above, d, c);
#endif
        for (; i < w; ++i)
            grid_one(i, i - 1, i + 1 == w ? 0 : i + 1, ur, vr, below, above, d, c);
    }
    return FV_OK;
}

int fv_verify_grid(size_t w, size_t h, const int32_t *u, const int32_t *v,
                   const int64_t *div, const int64_t *curl)
{
    if (!valid_grid(w, h, u, v) || !div || !curl)
        return FV_INVALID;

    for (size_t j = 0; j < h; ++j) {
        for (size_t i = 0; i < w; ++i) {
            size_t k = j * w + i;
            int64_t out = (int64_t)u[j * w + (i + 1) % w] + v[((j + 1) % h) * w + i];
            int64_t in = (int64_t)u[k] + v[k];
            int64_t loop = (int64_t)u[((j + h - 1) % h) * w + i] + v[k]
                           - u[k] - v[j * w + (i + w - 1) % w];
            if (out - in != div[k] || loop != curl[k])
                return FV_MISMATCH;
        }
    }
    return FV_OK;
}

int fv_stokes(size_t w, size_t h, const int32_t *u, const int32_t *v,
              size_t x, size_t y, size_t nx, size_t ny, int64_t *boundary)
{
    if (!valid_grid(w, h, u, v) || !boundary || x >= w || y >= h ||
        !nx || nx > w || !ny || ny > h)
        return FV_INVALID;

    /* nx+ny <= w*h+1 <= 2^31. Each difference has magnitude < 2^32. */
    const size_t bottom = (y + h - 1) % h, top = (y + ny - 1) % h;
    const size_t left = (x + w - 1) % w, right = (x + nx - 1) % w;
    int64_t sum = 0;
    for (size_t i = 0; i < nx; ++i) {
        size_t col = (x + i) % w;
        sum += (int64_t)u[bottom * w + col] - u[top * w + col];
    }
    for (size_t j = 0; j < ny; ++j) {
        size_t row = ((y + j) % h) * w;
        sum += (int64_t)v[row + right] - v[row + left];
    }
    *boundary = sum;
    return FV_OK;
}

static int valid_point(int32_t x, int32_t y)
{
    return x >= -FV_COORD_MAX && x <= FV_COORD_MAX &&
           y >= -FV_COORD_MAX && y <= FV_COORD_MAX;
}

int fv_pairs(int isa, size_t n, int32_t tx, int32_t ty,
             const int32_t *x, const int32_t *y, const int32_t *gamma,
             int64_t *num_x, int64_t *num_y, int64_t *den)
{
    if (!valid_length(n) || !valid_point(tx, ty) || !x || !y || !gamma ||
        !num_x || !num_y || !den)
        return FV_INVALID;
    isa = select_isa(isa);
    if (!fv_supported(isa))
        return FV_UNSUPPORTED;

    size_t i = 0;
#if FV_SIMD
    if (isa == FV_AVX512F)
        i = pairs_avx512(n, tx, ty, x, y, gamma, num_x, num_y, den);
    else if (isa == FV_AVX2)
        i = pairs_avx2(n, tx, ty, x, y, gamma, num_x, num_y, den);
#endif
    for (; i < n; ++i) {
        if (!valid_point(x[i], y[i]))
            return FV_INVALID;
        int64_t dx = (int64_t)tx - x[i], dy = (int64_t)ty - y[i];
        if (!dx && !dy)
            return FV_COLLISION;
        /* |dx|, |dy| < 2^31 bound the squared norm strictly below 2^63. */
        den[i] = dx * dx + dy * dy;
        num_x[i] = -dy * gamma[i];
        num_y[i] = dx * gamma[i];
    }
    return FV_OK;
}

int fv_verify_pairs(size_t n, int32_t tx, int32_t ty,
                    const int32_t *x, const int32_t *y, const int32_t *gamma,
                    const int64_t *num_x, const int64_t *num_y, const int64_t *den)
{
    if (!valid_length(n) || !valid_point(tx, ty) || !x || !y || !gamma ||
        !num_x || !num_y || !den)
        return FV_INVALID;
    for (size_t i = 0; i < n; ++i) {
        if (!valid_point(x[i], y[i]))
            return FV_INVALID;
        int64_t a = (int64_t)y[i] - ty, b = (int64_t)tx - x[i];
        if (a == 0 && b == 0)
            return FV_COLLISION;
        if (num_x[i] != gamma[i] * a || num_y[i] != gamma[i] * b ||
            den[i] != a * a + b * b)
            return FV_MISMATCH;
    }
    return FV_OK;
}
