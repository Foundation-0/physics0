#include "kernel.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static size_t checks;
#define CHECK(condition) do {                                                   \
    ++checks;                                                                   \
    if (!(condition)) {                                                         \
        fprintf(stderr, "kernel test line %d failed (%s)\n", __LINE__,          \
                #condition);                                                    \
        exit(EXIT_FAILURE);                                                     \
    }                                                                           \
} while (0)

static const qo_abcd m = {1, 3, -1, 1, 2};
static const qo_layer layers[] = {{0, 2, 5}, {1, 1, 13}};
static const qo_pair pairs[] = {{3, 4}, {-4, 3}, {5, -12}};

static void geometry(int isa, size_t n)
{
    /* A different length per call covers every possible vector tail. */
    int64_t x[4 * 19], y[4 * 19], scale;
    for (size_t i = 0; i < 4 * n; ++i)
        x[i] = (int64_t)(i * 17 % 47) - 23;
    memcpy(y, x, 4 * n * sizeof(*y));
    CHECK(qo_mesh(isa, y, 4, n, layers, 2, pairs, 3, &scale) == QO_OK);
    CHECK(scale == 65);
    for (size_t j = 0; j < n; ++j) {
        int64_t norm = 0, output = 0;
        for (size_t i = j; i < 4 * n; i += n) {
            norm += x[i] * x[i];
            output += y[i] * y[i];
        }
        CHECK(output == scale * scale * norm);
        CHECK(y[j] == 13 * (3 * x[j] + 4 * x[n + j]));
        CHECK(y[3 * n + j] == 13 * (-3 * x[2 * n + j] - 4 * x[3 * n + j]));
    }

    memcpy(y, x, 2 * n * sizeof(*y));
    CHECK(qo_cavity(isa, y, n, &m, 5, &scale) == QO_OK);
    CHECK(scale == 32);
    for (size_t j = 0; j < n; ++j) {
        const size_t k = (j + 1) % n;
        const int64_t area = x[j] * x[n + k] - x[k] * x[n + j];
        CHECK(y[j] * y[n + k] - y[k] * y[n + j] == area * scale * scale);
    }
}

static void wide(int isa)
{
    enum { N = 17 };
    int64_t x[4 * N], y[4 * N], scale;
    for (int i = 0; i < 4 * N; ++i) {
        const int64_t high = (INT64_C(1) << 44) + INT64_C(2147483647) + i % 3;
        x[i] = i % 2 ? -high : high;
    }
    memcpy(y, x, sizeof(y));
    CHECK(qo_mesh(isa, y, 4, N, layers, 2, pairs, 3, &scale) == QO_OK);
    CHECK(scale == 65);
    for (int i = 0; i < N; ++i) {
        const int64_t u = x[i], v = x[i + N], w = x[i + 2 * N], z = x[i + 3 * N];
        CHECK(y[i] == 39 * u + 52 * v);
        CHECK(y[i + N] == -20 * u + 15 * v + 48 * w - 36 * z);
        CHECK(y[i + 2 * N] == -48 * u + 36 * v - 20 * w + 15 * z);
        CHECK(y[i + 3 * N] == -39 * w - 52 * z);
    }
    const qo_abcd rotation = {0, -1, 1, 0, 1};
    x[0] = INT64_MAX;
    x[N] = -INT64_MAX;
    memcpy(y, x, sizeof(y));
    CHECK(qo_cavity(isa, y, N, &rotation, 1, &scale) == QO_OK);
    for (int i = 0; i < N; ++i) {
        CHECK(y[i] == -x[i + N]);
        CHECK(y[i + N] == x[i]);
    }
    const qo_abcd shear = {1, INT32_MIN, 0, 1, 1};
    for (int i = 0; i < 2 * N; ++i)
        x[i] = i % 2 ? INT64_C(2147483648) : -INT64_C(2147483648);
    memcpy(y, x, sizeof(y));
    CHECK(qo_cavity(isa, y, N, &shear, 1, &scale) == QO_OK);
    for (int i = 0; i < N; ++i)
        CHECK(y[i] == x[i] + INT32_MIN * x[i + N]);
}

static void errors(int isa)
{
    int64_t x[] = {2, 3, 5, 7}, saved[4], scale = -1;
    memcpy(saved, x, sizeof(x));
    const qo_abcd bad = {INT32_MIN, INT32_MIN, INT32_MAX, INT32_MIN, 1};
    const qo_abcd neg = {1, 0, 0, 1, -1};
    const qo_pair forged[] = {{3, 4}, {-4, 3}, {INT32_MIN, INT32_MIN}};
    const qo_layer malformed[] = {{-1, 1, 5}, {1, 2, 5}, {0, 0, 5},
                                  {0, -1, 5}, {0, 2, -5}, {0, 2, 0}};
    CHECK(qo_cavity(isa, x, 2, &bad, 1, &scale) == QO_INVALID);
    CHECK(qo_cavity(isa, x, 2, &neg, 1, &scale) == QO_INVALID);
    CHECK(qo_cavity(isa, NULL, 2, &m, 1, &scale) == QO_INVALID);
    CHECK(qo_cavity(isa, x, 2, NULL, 1, &scale) == QO_INVALID);
    CHECK(qo_cavity(isa, x, 2, &m, 1, NULL) == QO_INVALID);
    CHECK(qo_cavity(isa, x, SIZE_MAX, &m, 1, &scale) == QO_INVALID);
    CHECK(qo_cavity(isa, x, 0, &m, 1, &scale) == QO_INVALID);
    CHECK(qo_cavity(isa, x, 2, &m, QO_MAX_DEPTH + 1, &scale) == QO_INVALID);
    CHECK(qo_cavity(isa, x, 2, &m, 31, &scale) == QO_OVERFLOW);
    CHECK(qo_mesh(isa, x, 4, 1, layers, 2, forged, 3, &scale) == QO_INVALID);
    CHECK(qo_mesh(isa, x, 4, 1, layers, 2, pairs, 2, &scale) == QO_INVALID);
    CHECK(qo_mesh(isa, x, 4, 1, layers, 1, pairs, 3, &scale) == QO_INVALID);
    CHECK(qo_mesh(isa, x, 4, 1, NULL, 1, pairs, 2, &scale) == QO_INVALID);
    CHECK(qo_mesh(isa, x, 4, 1, layers, 1, NULL, 2, &scale) == QO_INVALID);
    CHECK(qo_mesh(isa, x, 1, 1, layers, 1, pairs, 2, &scale) == QO_INVALID);
    CHECK(qo_mesh(isa, x, 4, 1, layers, 1, pairs, SIZE_MAX, &scale) == QO_INVALID);
    for (size_t i = 0; i < sizeof(malformed) / sizeof(*malformed); ++i)
        CHECK(qo_mesh(isa, x, 4, 1, malformed + i, 1, pairs, 2, &scale) == QO_INVALID);
    CHECK(memcmp(x, saved, sizeof(x)) == 0 && scale == -1);
    x[3] = INT64_MAX / 8;
    CHECK(qo_mesh(isa, x, 4, 1, layers, 2, pairs, 3, &scale) == QO_OVERFLOW);
    CHECK(x[0] == 2 && x[3] == INT64_MAX / 8 && scale == -1);
    x[2] = INT64_MIN;
    CHECK(qo_cavity(isa, x, 2, &m, 1, &scale) == QO_OVERFLOW);
    memset(x, 0, sizeof(x));
    CHECK(qo_cavity(isa, x, 2, &m, 63, &scale) == QO_OVERFLOW);
    CHECK(scale == -1);
    CHECK(qo_mesh(isa, x, 4, 1, NULL, 0, NULL, 0, &scale) == QO_OK && scale == 1);
    CHECK(qo_cavity(isa, x, 2, &m, 0, &scale) == QO_OK && scale == 1);
}

int main(void)
{
    int best = QO_SCALAR;
    CHECK(qo_supported(QO_AUTO) && qo_supported(QO_SCALAR));
    CHECK(!qo_supported(42));
    CHECK(qo_cavity(42, NULL, 0, NULL, 0, NULL) == QO_UNSUPPORTED);
    CHECK(qo_mesh(42, NULL, 0, 0, NULL, 0, NULL, 0, NULL) == QO_UNSUPPORTED);
    for (int isa = QO_AUTO; isa <= QO_AVX512F; ++isa) {
        if (!qo_supported(isa))
            continue;
        best = isa;
        for (size_t n = 1; n <= 19; ++n)
            geometry(isa, n);
        wide(isa);
        errors(isa);
    }
    CHECK(qo_dispatch() == best);
    printf("native kernel checks=%zu\n", checks);
    return EXIT_SUCCESS;
}
