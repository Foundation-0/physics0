#define _POSIX_C_SOURCE 200809L
#include "engine.h"

#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

enum { MAX_DEN = 17, SPEEDS = MAX_DEN * MAX_DEN, ROWS = SPEEDS * SPEEDS };
_Alignas(64) static Input inputs;
_Alignas(64) static Output reference, actual;

static void fraction(size_t index, int64_t *a, int64_t *b)
{
    /* There are b^2 representations with denominator at most b. */
    int64_t den = 1;
    while ((size_t)(den * den) <= index)
        ++den;
    *b = den;
    *a = (int64_t)index - den * (den - 1);
}

static void generate(size_t first, size_t count, size_t stride)
{
    for (size_t i = 0; i < count; ++i) {
        const size_t j = first + i * stride;
        int64_t a, b, c, d;
        fraction(j % SPEEDS, &a, &b);
        fraction(j / SPEEDS, &c, &d);
        inputs.a[i] = a;
        inputs.b[i] = b;
        inputs.c[i] = c;
        inputs.d[i] = d;
        const int64_t plus = (b + a) * (d + c), minus = (b - a) * (d - c);
        inputs.composed[i] = (plus - minus) / 2;

        int64_t e = (int64_t)((j * 271) % 8193) - 4096;
        int64_t x = (int64_t)((j * 631) % 8193) - 4096;
        int64_t y = (int64_t)((j * 997) % 8193) - 4096;
        int64_t z = (int64_t)((j * 43) % 8193) - 4096;
        if (j % 8 == 0) {
            e = 4096;
            x = y = z = 0;
        } else if (j % 8 == 1) {
            e = x = 4096;
            y = z = 0;
        }
        inputs.energy[i] = e;
        inputs.x[i] = x;
        inputs.y[i] = y;
        inputs.z[i] = z;
        inputs.boost_scale[i] = b * b - a * a;
        inputs.boosted[i] = (b * b + a * a) * e - 2 * a * b * x;

        /* Cycle through the nonzero pairs in [-7,7]^2, including
           the two collinear rays and both transverse directions. */
        int64_t p = (int64_t)(j % 224);
        if (p >= 112)
            ++p;
        const int64_t r = p / 15 - 7, v = p % 15 - 7;
        const int64_t m = (int64_t)(j % 31) + 1;
        const int64_t w = (int64_t)((j / 31) % 31) + 1;
        inputs.mass[i] = m;
        inputs.omega[i] = w;
        inputs.cosine[i] = r * r - v * v;
        inputs.sine[i] = 2 * r * v;
        inputs.scale[i] = r * r + v * v;
        inputs.denom[i] = m * r * r + (m + 2 * w) * v * v;
    }
}

#define FLAG(col) (1u << (col))
static unsigned failures(const Output *out, size_t i)
{
    unsigned mask = 0;
    for (int col = R_GAMMA; col < COLUMNS; ++col)
        if (out->v[col][i] != 0)
            mask |= FLAG(col);
    if (out->v[DENOMINATOR][i] <= 0) mask |= FLAG(DENOMINATOR);
    if (out->v[GAP][i] <= 0) mask |= FLAG(GAP);
    if (out->v[DOPPLER_PRODUCT][i] <= 0) mask |= FLAG(DOPPLER_PRODUCT);
    if (out->v[SCATTERED_ENERGY][i] <= 0) mask |= FLAG(SCATTERED_ENERGY);
    if (out->v[MANDELSTAM_S][i] <= 0) mask |= FLAG(MANDELSTAM_S);
    if (out->v[MANDELSTAM_T][i] > 0) mask |= FLAG(MANDELSTAM_T);
    return mask;
}

static int matches(void)
{
    return memcmp(&reference, &actual, sizeof actual) == 0;
}

static void compare(Backend backend, size_t first)
{
    if (!matches()) {
        for (int col = 0; col < COLUMNS; ++col) {
            for (size_t i = 0; i < PITCH; ++i) {
                if (reference.v[col][i] != actual.v[col][i]) {
                    fprintf(stderr, "%s row %zu column %d: %" PRId64
                            " expected %" PRId64 "\n", backend.name, first + i,
                            col, actual.v[col][i], reference.v[col][i]);
                    exit(EXIT_FAILURE);
                }
            }
        }
        exit(EXIT_FAILURE);
    }
}

static void check_block(const Backend *backends, size_t n, size_t first, size_t count)
{
    generate(first, count, 1);
    memset(&reference, 0xa5, sizeof reference);
    backends[0].run(&inputs, &reference, count);
    for (size_t i = 0; i < count; ++i) {
        const unsigned mask = failures(&reference, i);
        if (mask != 0) {
            fprintf(stderr, "row %zu failed checks 0x%x\n", first + i, mask);
            exit(EXIT_FAILURE);
        }
    }
    /* Check every untouched byte including the padding after full blocks. */
    for (int col = 0; col < COLUMNS; ++col) {
        const unsigned char *suffix = (const unsigned char *)(reference.v[col] + count);
        for (size_t k = 0; k < (PITCH - count) * sizeof(int64_t); ++k) {
            if (suffix[k] != 0xa5) {
                fprintf(stderr, "scalar wrote past row count %zu in column %d\n", count, col);
                exit(EXIT_FAILURE);
            }
        }
    }
    for (size_t b = n; b-- > 1;) {
        memset(&actual, 0xa5, sizeof actual);
        backends[b].run(&inputs, &actual, count);
        compare(backends[b], first);
    }
}

static void mutations(Backend backend, Kernel oracle)
{
    enum { COUNT = 15 };
    const struct {
        int64_t *field;
        unsigned expected;
    } faults[] = {
        {inputs.boost_scale, FLAG(R_GAMMA) | FLAG(R_CLOSURE)},
        {inputs.boosted, FLAG(R_ENERGY) | FLAG(R_NORM)},
        {inputs.composed, FLAG(R_COMPOSITION) | FLAG(R_CLOSURE) | FLAG(R_DOPPLER)},
        {inputs.denom, FLAG(R_SHIFT) | FLAG(R_RECOIL) | FLAG(R_MANDELSTAM)},
        {inputs.sine, FLAG(R_CIRCLE) | FLAG(R_RECOIL) | FLAG(R_MANDELSTAM)}
    };
    generate(0, COUNT, (ROWS - 1) / (COUNT - 1));
    memset(&reference, 0xa5, sizeof reference);
    size_t rejected = 0, flips = 0;
    for (size_t f = 0; f < sizeof faults / sizeof *faults; ++f) {
        for (size_t i = 0; i < COUNT; ++i) {
            ++faults[f].field[i];
            memset(&actual, 0xa5, sizeof actual);
            oracle(&inputs, &reference, COUNT);
            backend.run(&inputs, &actual, COUNT);
            --faults[f].field[i];
            if ((failures(&actual, i) & faults[f].expected) != faults[f].expected) {
                fprintf(stderr, "%s missed input fault %zu lane %zu\n",
                        backend.name, f, i);
                exit(EXIT_FAILURE);
            }
            compare(backend, 0);
            ++rejected;
        }
    }
    oracle(&inputs, &reference, COUNT);
    backend.run(&inputs, &actual, COUNT);
    compare(backend, 0);
    for (int col = 0; col < COLUMNS; ++col) {
        for (unsigned bit = 0; bit < 64; ++bit) {
            const size_t i = bit % COUNT;
            unsigned char *bytes = (unsigned char *)&actual.v[col][i];
            bytes[bit / 8] ^= 1u << (bit % 8);
            if (matches() || (col >= R_GAMMA && failures(&actual, i) == 0)) {
                fprintf(stderr, "%s missed output fault %d bit %u\n",
                        backend.name, col, bit);
                exit(EXIT_FAILURE);
            }
            actual.v[col][i] = reference.v[col][i];
            ++flips;
        }
    }
    printf("%s rejected %zu input mutations and %zu output bit flips\n",
           backend.name, rejected, flips);
}

static int64_t now(void)
{
    struct timespec ts;
    if (clock_gettime(CLOCK_MONOTONIC, &ts) != 0) {
        perror("clock_gettime");
        exit(EXIT_FAILURE);
    }
    return INT64_C(1000000000) * ts.tv_sec + ts.tv_nsec;
}

static int order(const void *pa, const void *pb)
{
    const int64_t a = *(const int64_t *)pa, b = *(const int64_t *)pb;
    return (a > b) - (a < b);
}

static void benchmark(const Backend *backends, size_t n)
{
    enum { ROUNDS = 9, REPEATS = 512 };
    int64_t elapsed[MAX_BACKENDS][ROUNDS];
    for (size_t r = 0; r < ROUNDS; ++r) {
        const size_t first = (ROWS - BLOCK) * r / (ROUNDS - 1);
        generate(first, BLOCK, 1);
        backends[0].run(&inputs, &reference, BLOCK);
        for (size_t j = 0; j < n; ++j) {
            const size_t b = (j + r) % n;
            const Backend backend = backends[b];
            backend.run(&inputs, &actual, BLOCK);
            const int64_t start = now();
            for (int rep = 0; rep < REPEATS; ++rep)
                backend.run(&inputs, &actual, BLOCK);
            elapsed[b][r] = now() - start;
            compare(backend, first);
        }
    }
    printf("kernel median of %d rounds, %d x %d rows per round\n",
           ROUNDS, REPEATS, BLOCK);
    for (size_t b = 0; b < n; ++b) {
        qsort(elapsed[b], ROUNDS, sizeof(int64_t), order);
        const double ns = (double)elapsed[b][ROUNDS / 2];
        printf("%s %.3f ns/row %.2fx scalar\n", backends[b].name,
               ns / (REPEATS * BLOCK), elapsed[0][ROUNDS / 2] / ns);
    }
}

static void samples(Kernel run)
{
    enum { COUNT = 256, STRIDE = 327 };
    generate(0, COUNT, STRIDE);
    run(&inputs, &actual, COUNT);
    for (size_t i = 0; i < COUNT; ++i) {
        printf("%zu", i * STRIDE);
        for (int col = 0; col < COLUMNS; ++col)
            printf(" %" PRId64, actual.v[col][i]);
        putchar('\n');
    }
}

int main(int argc, char **argv)
{
    Backend backends[MAX_BACKENDS];
    const size_t n = discover(backends);
    if (argc == 2 && strcmp(argv[1], "--samples") == 0) {
        samples(backends[n - 1].run);
        return EXIT_SUCCESS;
    }
    if (argc > 2 || (argc == 2 && strcmp(argv[1], "--bench") != 0)) {
        fprintf(stderr, "usage: %s [--bench|--samples]\n", argv[0]);
        return EXIT_FAILURE;
    }
    printf("native dispatch=%s backends=%zu\n", backends[n - 1].name, n);
    for (size_t first = 0; first < ROWS; first += BLOCK)
        check_block(backends, n, first, ROWS - first < BLOCK ? ROWS - first : BLOCK);
    for (size_t count = 0; count <= 15; ++count)
        check_block(backends, n, 0, count);
    printf("native rows=%d columns=%d tails=0..15 residuals=0 differing_bits=0\n",
           ROWS, COLUMNS);
    for (size_t b = 0; b < n; ++b)
        mutations(backends[b], backends[0].run);
    if (argc == 2)
        benchmark(backends, n);
    return EXIT_SUCCESS;
}
