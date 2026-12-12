#include "kernels.h"

#include <stdio.h>
#include <string.h>

static unsigned checks;

#define CHECK(expr) do { \
    checks++; \
    if (!(expr)) { \
        fprintf(stderr, "native check failed at line %d: %s\n", __LINE__, #expr); \
        return 1; \
    } \
} while (0)

enum { BATCH = 17, K = 3, COMPONENTS = 2 * QC_MAX_N * QC_MAX_N };

/* Direct four-index contraction on small, deliberately nonsymmetric inputs.
 * Form K[i,p] conj(K[j,q]) first. No kernel arithmetic is used here. */
static void contract(int n, int batch, const int32_t *ks,
                     const int32_t *x, int64_t *reference)
{
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            int dst = (i * n + j) * 2 * batch;
            for (int t = 0; t < batch; t++) {
                int64_t re = 0, im = 0;
                for (int h = 0; h < K; h++) {
                    for (int p = 0; p < n; p++) {
                        const int32_t *u = ks + ((h * n + i) * n + p) * 2;
                        for (int q = 0; q < n; q++) {
                            const int32_t *v = ks + ((h * n + j) * n + q) * 2;
                            int a = u[0] * v[0] + u[1] * v[1];
                            int b = u[1] * v[0] - u[0] * v[1];
                            int src = (p * n + q) * 2 * batch + t;
                            re += a * x[src] - b * x[src + batch];
                            im += b * x[src] + a * x[src + batch];
                        }
                    }
                }
                reference[dst + t] = re;
                reference[dst + t + batch] = im;
            }
        }
    }
}

static int matrices(int isa, int n, int batch)
{
    int32_t ks[K * COMPONENTS], x[BATCH * COMPONENTS];
    int64_t ref[BATCH * COMPONENTS], y[BATCH * COMPONENTS], pt[BATCH * COMPONENTS];
    int len = 2 * n * n * batch;
    for (int i = 0; i < 2 * n * n * K; i++)
        ks[i] = (i * i + 7 * i + 4) % 41 - 20;
    for (int i = 0; i < len; i++)
        x[i] = (11 * i * i + i + 31) % 79 - 39;
    contract(n, batch, ks, x, ref);
    CHECK(qc_apply(isa, n, K, batch, ks, x, y) == QC_OK);
    CHECK(memcmp(ref, y, (size_t)len * sizeof(*y)) == 0);

    for (int a = 1; a <= n; a++) {
        if (n % a)
            continue;
        int b = n / a;
        CHECK(qc_pt(isa, a, b, batch, y, pt) == QC_OK);
        for (int r = 0; r < n; r++) {
            for (int c = 0; c < n; c++) {
                int row = (r / b) * b + c % b;
                int col = (c / b) * b + r % b;
                int src = (r * n + c) * 2 * batch;
                int dst = (row * n + col) * 2 * batch;
                CHECK(memcmp(pt + dst, y + src, (size_t)(2 * batch) * sizeof(*y)) == 0);
            }
        }
    }

    int last = 2 * (n * n - 1) * batch;
    for (int t = 0; t < batch; t++) {
        int64_t re = 0, im = 0;
        for (int i = 0; i < n - 1; i++) {
            int pos = (n + 1) * i * 2 * batch + t;
            re += y[pos];
            im += y[pos + batch];
        }
        y[last + t] = 53 - re;
        y[last + t + batch] = -im;
    }
    CHECK(qc_trace(isa, n, batch, y, 53) == QC_OK);
    for (int i = 0; i < 2 * batch; i++) {
        y[last + i]++;
        CHECK(qc_trace(isa, n, batch, y, 53) == QC_MISMATCH);
        y[last + i]--;
    }
    return 0;
}

static int limits(int isa)
{
    int32_t k[K * 2], x[BATCH * 2];
    int64_t y[BATCH * 2 + 1];
    const int64_t m = INT32_MAX / 2;
    for (int i = 0; i < K * 2; i++)
        k[i] = (int32_t)m;
    for (int i = 0; i < BATCH * 2; i++)
        x[i] = 1;
    CHECK(qc_apply(isa, 1, 2, BATCH, k, x, y) == QC_OK);
    for (int i = 0; i < 2 * BATCH; i++)
        CHECK(y[i] == 4 * m * m);
    CHECK(qc_apply(isa, 1, 3, BATCH, k, x, y) == QC_RANGE);
    k[0]++;
    CHECK(qc_apply(isa, 1, 1, BATCH, k, x, y) == QC_RANGE);
    CHECK(y[0] == 4 * m * m);
    k[0] = INT32_MIN;
    CHECK(qc_apply(isa, 1, 1, BATCH, k, x, y) == QC_RANGE);
    memset(x, 0, sizeof(x));
    CHECK(qc_apply(isa, 1, 1, BATCH, k, x, y) == QC_OK);
    CHECK(qc_trace(isa, 1, BATCH, y, 0) == QC_OK);
    y[0] = INT64_MIN;
    CHECK(qc_trace(isa, 1, BATCH, y, 0) == QC_RANGE);
    CHECK(qc_pt(isa, 1, 1, BATCH, y, y + 1) == QC_INVALID);
    CHECK(qc_pt(isa, 1, 1, BATCH, y + 1, y) == QC_INVALID);
    CHECK(qc_pt(isa, 3, 4, BATCH, y, y) == QC_INVALID);
    CHECK(qc_apply(isa, 1, 1, BATCH, NULL, x, y) == QC_INVALID);
    CHECK(qc_trace(isa, 1, QC_MAX_BATCH + 1, y, 0) == QC_INVALID);
    return 0;
}

int main(void)
{
    unsigned paths = 0;
    CHECK(qc_supported(QC_SCALAR));
    CHECK(!qc_supported(-1));
    CHECK(qc_trace(-1, 1, 1, NULL, 0) == QC_UNSUPPORTED);
    for (int isa = QC_SCALAR; isa <= QC_AVX512F; isa++) {
        if (!qc_supported(isa))
            continue;
        paths++;
        CHECK(limits(isa) == 0);
        for (int n = 1; n <= QC_MAX_N; n++)
            CHECK(matrices(isa, n, BATCH) == 0);
        for (int batch = 1; batch < BATCH; batch++)
            CHECK(matrices(isa, 2, batch) == 0);
    }
    printf("native checks=%u paths=%u\n", checks, paths);
    return 0;
}
