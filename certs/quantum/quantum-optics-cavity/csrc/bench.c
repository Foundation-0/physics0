/* Single-thread CPU time, including input restoration and all safety checks. */
#include "kernel.h"

#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

enum {
    MODES = 16, BATCH = 256, DEPTH = 12, TRIPS = 16, SIZE = MODES * BATCH,
    TRIALS = 7, REPEATS = 512
};
static const char *const names[] = {"auto", "scalar", "avx2", "avx512f"};
static qo_layer layers[DEPTH];
static qo_pair pairs[DEPTH * (MODES / 2)];
static size_t pair_count;
static const qo_abcd matrix = {1, 3, -1, 1, 2};

static void setup(int64_t *data)
{
    for (int i = 0; i < SIZE; ++i)
        data[i] = ((37 * i + i / 17) % 63) - 31;
    for (int i = 0; i < DEPTH; ++i) {
        const int first = i % 2;
        layers[i] = (qo_layer){first, MODES / 2 - first, 5};
        for (int j = 0; j < layers[i].count; ++j)
            pairs[pair_count++] = (qo_pair){3, (i + j) % 3 ? 4 : -4};
    }
}

static int64_t run(int mesh, int isa, const int64_t *input, int64_t *data)
{
    memcpy(data, input, SIZE * sizeof(*data));
    int64_t scale;
    int rc = mesh ? qo_mesh(isa, data, MODES, BATCH, layers, DEPTH, pairs,
                            pair_count, &scale)
                  : qo_cavity(isa, data, SIZE / 2, &matrix, TRIPS, &scale);
    if (rc != QO_OK) {
        fprintf(stderr, "kernel returned %d\n", rc);
        exit(EXIT_FAILURE);
    }
    return scale;
}

static int compare(const void *left, const void *right)
{
    const double a = *(const double *)left, b = *(const double *)right;
    return (a > b) - (a < b);
}

static uint64_t fingerprint(const int64_t *data, int64_t scale)
{
    uint64_t hash = (uint64_t)scale;
    for (int i = 0; i < SIZE; ++i)
        hash = (hash ^ (uint64_t)data[i]) * UINT64_C(1099511628211);
    return hash;
}

static int measure(int mesh, const int64_t *input)
{
    static int64_t expected[SIZE], data[SIZE];
    const int64_t scale = run(mesh, QO_SCALAR, input, expected);
    const size_t updates = mesh ? pair_count * BATCH : TRIPS * (SIZE / 2);
    uint64_t checksum[QO_AVX512F + 1] = {0};
    double seconds[QO_AVX512F + 1][TRIALS] = {{0}};
    for (int t = 0; t < TRIALS; ++t) {
        for (int i = 0; i < QO_AVX512F; ++i) {
            const int isa = QO_SCALAR + (t + i) % QO_AVX512F;
            if (!qo_supported(isa))
                continue;
            int64_t last = run(mesh, isa, input, data);
            const clock_t start = clock();
            for (int j = 0; j < REPEATS; ++j)
                last = run(mesh, isa, input, data);
            const clock_t stop = clock();
            if (start == (clock_t)-1 || stop == (clock_t)-1 || stop <= start) {
                fputs("CPU clock unavailable or insufficient resolution\n", stderr);
                return EXIT_FAILURE;
            }
            if (scale != last || memcmp(data, expected, sizeof(data))) {
                fprintf(stderr, "%s differs from scalar\n", names[isa]);
                return EXIT_FAILURE;
            }
            checksum[isa] = fingerprint(data, last);
            seconds[isa][t] = (double)(stop - start) / CLOCKS_PER_SEC;
        }
    }
    double baseline = 0;
    for (int isa = QO_SCALAR; isa <= QO_AVX512F; ++isa) {
        if (!qo_supported(isa))
            continue;
        qsort(seconds[isa], TRIALS, sizeof(double), compare);
        const double elapsed = seconds[isa][TRIALS / 2];
        if (isa == QO_SCALAR)
            baseline = elapsed;
        printf("%-6s %-7s %8.2f Mpair/s  %5.2fx  checksum=%016" PRIx64 "\n",
               mesh ? "mesh" : "cavity", names[isa],
               (double)updates * REPEATS * 1e-6 / elapsed,
               baseline / elapsed, checksum[isa]);
    }
    return EXIT_SUCCESS;
}

int main(void)
{
    static int64_t input[SIZE];
    setup(input);
    printf("CPU median of %d x %d calls including reset and checks\n", TRIALS, REPEATS);
    printf("mesh modes=%d batch=%d layers=%d pairs=%zu, cavity batch=%d trips=%d\n",
           MODES, BATCH, DEPTH, pair_count, SIZE / 2, TRIPS);
    if (measure(1, input) != EXIT_SUCCESS)
        return EXIT_FAILURE;
    return measure(0, input);
}
