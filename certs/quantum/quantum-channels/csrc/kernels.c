#include "kernels.h"

#include <stddef.h>

#if !defined(QC_SCALAR_ONLY) && (defined(__x86_64__) || defined(__i386__)) && \
    (defined(__GNUC__) || defined(__clang__))
#define QC_SIMD 1
#include <immintrin.h>
#else
#define QC_SIMD 0
#endif

int qc_supported(int isa)
{
    switch (isa) {
    case QC_SCALAR: return 1;
#if QC_SIMD
    case QC_AVX2: return !!__builtin_cpu_supports("avx2");
    case QC_AVX512F: return !!__builtin_cpu_supports("avx512f");
#endif
    default: return 0;
    }
}

/* Instantiate the arithmetic on batches of 1, 4 or 8 independent inputs. */
#define WIDTH 1
#include "lanes.inc"
#if QC_SIMD
#define WIDTH 4
#include "lanes.inc"
#define WIDTH 8
#include "lanes.inc"
#endif

static int overlap(const void *x, size_t nx, const void *y, size_t ny)
{
    uintptr_t a = (uintptr_t)x, b = (uintptr_t)y;
    return a <= b ? b - a < nx : a - b < ny;
}

static uint64_t max_abs(const int32_t *s, size_t len)
{
    uint64_t bound = 0;
    for (size_t j = 0; j < len; j++) {
        int64_t x = s[j];
        uint64_t mag = (uint64_t)(x < 0 ? -x : x);
        if (mag > bound)
            bound = mag;
    }
    return bound;
}

static int valid_size(int n, int batch)
{
    return n >= 1 && n <= QC_MAX_N && batch >= 1 && batch <= QC_MAX_BATCH;
}

int qc_apply(int isa, int n, int nk, int batch, const int32_t *ks,
             const int32_t *rho, int64_t *out)
{
    if (!qc_supported(isa))
        return QC_UNSUPPORTED;
    if (!valid_size(n, batch) || nk < 1 || nk > QC_MAX_K || !ks || !rho || !out)
        return QC_INVALID;

    size_t k_len = (size_t)(2 * n * n * nk), len = (size_t)(2 * n * n * batch);
    if (overlap(ks, k_len * sizeof(*ks), out, len * sizeof(*out)) ||
        overlap(rho, len * sizeof(*rho), out, len * sizeof(*out)))
        return QC_INVALID;

    /* Each check divides before multiplying by the accumulation length.
     * Both products on the left are bounded by 2^62, including INT32_MIN. */
    uint64_t k = max_abs(ks, k_len), r = max_abs(rho, len);
    uint64_t terms = (uint64_t)(2 * n);
    if (k * r > (uint64_t)INT32_MAX / terms)
        return QC_RANGE;
    uint64_t left = k * r * terms;
    if (k * left > (uint64_t)INT64_MAX / (terms * (uint64_t)nk))
        return QC_RANGE;

    int done = 0;
#if QC_SIMD
    if (isa == QC_AVX512F)
        done = apply_8(n, nk, batch, ks, rho, out, 0);
    else if (isa == QC_AVX2)
        done = apply_4(n, nk, batch, ks, rho, out, 0);
#endif
    if (done < batch)
        apply_1(n, nk, batch, ks, rho, out, done);
    return QC_OK;
}

int qc_pt(int isa, int a, int b, int batch, const int64_t *in, int64_t *out)
{
    if (!qc_supported(isa))
        return QC_UNSUPPORTED;
    if (a < 1 || a > QC_MAX_N || b < 1 || b > QC_MAX_N)
        return QC_INVALID;
    int n = a * b;
    if (!valid_size(n, batch) || !in || !out)
        return QC_INVALID;
    size_t bytes = (size_t)(2 * n * n * batch) * sizeof(*in);
    if (overlap(in, bytes, out, bytes))
        return QC_INVALID;

    int done = 0;
#if QC_SIMD
    if (isa == QC_AVX512F)
        done = pt_8(n, b, batch, in, out, 0);
    else if (isa == QC_AVX2)
        done = pt_4(n, b, batch, in, out, 0);
#endif
    if (done < 2 * batch)
        pt_1(n, b, batch, in, out, done);
    return QC_OK;
}

int qc_trace(int isa, int n, int batch, const int64_t *in, int64_t expected)
{
    if (!qc_supported(isa))
        return QC_UNSUPPORTED;
    if (!valid_size(n, batch) || !in)
        return QC_INVALID;
    int64_t limit = INT64_MAX / n;
    for (int i = 0; i < n; i++) {
        const int64_t *d = in + 2 * (i * n + i) * batch;
        for (int t = 0; t < 2 * batch; t++)
            if (d[t] < -limit || d[t] > limit)
                return QC_RANGE;
    }

    int done = 0;
#if QC_SIMD
    if (isa == QC_AVX512F)
        done = trace_8(n, batch, in, expected, 0);
    else if (isa == QC_AVX2)
        done = trace_4(n, batch, in, expected, 0);
#endif
    if (done < 0)
        return QC_MISMATCH;
    if (done < batch && trace_1(n, batch, in, expected, done) < 0)
        return QC_MISMATCH;
    return QC_OK;
}
