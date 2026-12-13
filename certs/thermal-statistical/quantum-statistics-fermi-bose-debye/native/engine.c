#define _POSIX_C_SOURCE 200809L
#include <inttypes.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

/* Each batch fixes p and N. All other quantities vary by lane.
 * Inputs are internal bounded witnesses. See the construction below. */
enum { LIMIT = 1023, PERIOD = 16 };
enum {
    ORDER = 1, HALF = 2, PAULI = 4, VAR_F = 8, VAR_M = 16, VAR_B = 32,
    COUNTS = 64, ENERGY = 128
};

typedef struct {
    uint64_t p;
    unsigned n;
    uint64_t q[LIMIT], a[LIMIT], b[LIMIT], c[LIMIT];
    uint64_t second_f[LIMIT], second_m[LIMIT], second_b[LIMIT];
    uint64_t u[LIMIT], v[LIMIT];
    uint64_t g[LIMIT], left[LIMIT], center[LIMIT], right[LIMIT];
    uint64_t d[LIMIT], mean[LIMIT], edge[LIMIT];
} Batch;

typedef struct {
    uint64_t vf[LIMIT], vm[LIMIT], vb[LIMIT];
    uint64_t fall[LIMIT], power[LIMIT], rise[LIMIT];
    uint64_t energy[LIMIT], errors[LIMIT];
} Result;

typedef void (*Kernel)(const Batch *, Result *, size_t);

static uint64_t gcd(uint64_t a, uint64_t b)
{
    while (b) {
        uint64_t t = a % b;
        a = b;
        b = t;
    }
    return a;
}

static uint64_t int_power(uint64_t x, unsigned n)
{
    uint64_t value = 1;
    while (n) {
        if (n & 1u)
            value *= x;
        n >>= 1;
        if (n)
            x *= x;
    }
    return value;
}

static void prepare(Batch *x, unsigned p)
{
    /* Pascal's triangle is independent of the product kernels. */
    uint64_t choose[27][PERIOD] = {{1}};
    for (unsigned j = 1; j < 27; ++j) {
        choose[j][0] = 1;
        for (unsigned k = 1; k < PERIOD; ++k)
            choose[j][k] = choose[j - 1][k - 1] + choose[j - 1][k];
    }
    const unsigned n = p % PERIOD;
    uint64_t factorial = 1;
    for (unsigned k = 2; k <= n; ++k)
        factorial *= k;
    x->p = p;
    x->n = n;
    for (unsigned i = 0; i < p - 1; ++i) {
        const uint64_t q = i + 1, scale = (p - q) * p * (p + q);
        const uint64_t f = scale / (p + q), m = scale / p, b = scale / (p - q);
        x->q[i] = q;
        x->a[i] = q * f;
        x->b[i] = q * m;
        x->c[i] = q * b;

        /* Raw second moments from the three probability laws have the
         * same numerator q(p+q) over (p+q)^2, p^2, (p-q)^2 respectively. */
        uint64_t raw = q * (p + q);
        x->second_f[i] = raw * f * f;
        x->second_m[i] = raw * m * m;
        x->second_b[i] = raw * b * b;

        /* Extra positive grid w' = (p-q)/q, including w' <= 1. */
        uint64_t divisor = gcd(q, p);
        x->u[i] = q / divisor;
        x->v[i] = p / divisor;

        unsigned g = 1 + i % 12;
        x->g[i] = g;
        x->left[i] = choose[g][n] * factorial;
        x->center[i] = int_power(g, n);
        x->right[i] = choose[g + n - 1][n] * factorial;

        uint64_t d = 1 + i % 64;
        uint64_t edge = (d + 2) * (p - q) * 32768;
        x->d[i] = d;
        x->edge[i] = edge;
        x->mean[i] = edge * d / (d + 2);
    }
}

static void scalar_rows(const Batch *x, Result *r, size_t start, size_t len)
{
    const uint64_t p = x->p;
    for (size_t i = start; i < len; ++i) {
        const uint64_t q = x->q[i], scale = p * (p * p - q * q);
        const uint64_t a = x->a[i], b = x->b[i], c = x->c[i];
        const uint64_t target = q * scale;
        uint64_t errors = 0;
        if (!(q && p > q && a < b && b < c &&
              a * (p + q) == target && b * p == target && c * (p - q) == target &&
              b - a == q * q * (p - q) && c - b == q * q * (p + q)))
            errors |= ORDER;
        if (!(a && 2 * a < scale))
            errors |= HALF;
        if (!(x->u[i] && x->u[i] < x->v[i] && x->u[i] * p == x->v[i] * q))
            errors |= PAULI;

        r->vf[i] = a * (scale - a);
        r->vm[i] = b * scale;
        r->vb[i] = c * (scale + c);
        if (r->vf[i] + a * a != x->second_f[i])
            errors |= VAR_F;
        if (r->vm[i] + b * b != x->second_m[i])
            errors |= VAR_M;
        if (r->vb[i] + c * c != x->second_b[i])
            errors |= VAR_B;

        const uint64_t g = x->g[i];
        uint64_t fall = 1, power = 1, rise = 1;
        for (unsigned j = 0; j < x->n; ++j) {
            fall *= g > j ? g - j : 0;
            power *= g;
            rise *= g + j;
        }
        r->fall[i] = fall;
        r->power[i] = power;
        r->rise[i] = rise;
        bool order = x->n < 2 ? fall == power && power == rise :
                                 fall < power && power < rise;
        if (!order || (fall == 0) != (x->n > g) ||
            fall != x->left[i] || power != x->center[i] || rise != x->right[i])
            errors |= COUNTS;
        r->energy[i] = (x->d[i] + 2) * x->mean[i];
        if (!x->mean[i] || r->energy[i] != x->d[i] * x->edge[i])
            errors |= ENERGY;
        r->errors[i] = errors;
    }
}

static void scalar(const Batch *x, Result *r, size_t len)
{
    scalar_rows(x, r, 0, len);
}

#if defined(__x86_64__) || defined(__i386__)
#include <immintrin.h>
#define LANES 4
#include "simd.h"
#undef LANES
#define LANES 8
#include "simd.h"
#undef LANES
#endif

typedef struct {
    const char *name;
    Kernel run;
} Backend;

static size_t dispatch(Backend list[3])
{
    size_t count = 0;
    list[count++] = (Backend){"scalar", scalar};
#if defined(__x86_64__) || defined(__i386__)
    __builtin_cpu_init();
    if (__builtin_cpu_supports("avx2"))
        list[count++] = (Backend){"avx2", avx2};
    if (__builtin_cpu_supports("avx512f"))
        list[count++] = (Backend){"avx512f", avx512f};
#endif
    return count;
}

/* Rotate the fault across vector positions. A control lane separates
 * successive cycles. Keep derived factors in their original word sizes. */
enum { CYCLE = 18 };

static uint64_t corrupt(Batch *x, size_t i)
{
    uint64_t p = x->p, q = x->q[i];
    switch ((p + i) % CYCLE) {
    case 0:  x->q[i] = 0; return ORDER | PAULI | VAR_F | VAR_M | VAR_B;
    case 1:  x->a[i] = 0; return ORDER | HALF | VAR_F;
    case 2:  x->a[i] = p * (p - q) * (p + q); return ORDER | HALF | VAR_F;
    case 3:  x->b[i] = x->c[i]; return ORDER | VAR_M;
    case 4:  x->c[i] = x->b[i]; return ORDER | VAR_B;
    case 5:  x->second_f[i] ^= 1; return VAR_F;
    case 6:  x->second_m[i] ^= 1; return VAR_M;
    case 7:  x->second_b[i] ^= 1; return VAR_B;
    case 8:  x->u[i] = 0; return PAULI;
    case 9:  x->v[i] = x->u[i]; return PAULI;
    case 10: x->left[i] ^= 1; return COUNTS;
    case 11: x->center[i] ^= 1; return COUNTS;
    case 12: x->right[i] ^= UINT64_C(1) << 63; return COUNTS;
    case 13:
        /* All g have the same vacuum counts. Leave these lanes valid. */
        if (!x->n)
            return 0;
        x->g[i] = x->g[i] % 12 + 1;
        return COUNTS;
    case 14: ++x->d[i]; return ENERGY;
    case 15: x->mean[i] = 0; return ENERGY;
    case 16: ++x->edge[i]; return ENERGY;
    default: return 0;
    }
}

static bool identical(const Result *a, const Result *b, size_t len)
{
    const size_t size = len * sizeof(uint64_t);
    return memcmp(a->vf, b->vf, size) == 0 && memcmp(a->vm, b->vm, size) == 0
        && memcmp(a->vb, b->vb, size) == 0 && memcmp(a->fall, b->fall, size) == 0
        && memcmp(a->power, b->power, size) == 0 && memcmp(a->rise, b->rise, size) == 0
        && memcmp(a->energy, b->energy, size) == 0 && memcmp(a->errors, b->errors, size) == 0;
}

static bool verify(const Backend *list, size_t count)
{
    Batch x;
    Result reference, actual;
    size_t rows = 0, faults = 0;
    for (unsigned p = 2; p <= LIMIT; ++p) {
        const size_t len = p - 1;
        prepare(&x, p);
        rows += len;
        for (int inject = 0; inject <= 1; ++inject) {
            uint64_t required[LIMIT];
            for (size_t i = 0; i < len; ++i) {
                required[i] = inject ? corrupt(&x, i) : 0;
                faults += required[i] != 0;
            }
            memset(&reference, 0xff, sizeof reference);
            list[0].run(&x, &reference, len);
            for (size_t i = 0; i < len; ++i) {
                uint64_t want = required[i], got = reference.errors[i];
                if (want != got) {
                    fprintf(stderr, "p=%u lane=%zu required=%" PRIu64 " got=%" PRIu64 "\n",
                            p, i, want, got);
                    return false;
                }
            }
            for (size_t k = 1; k < count; ++k) {
                /* Make missing writes visible even after another backend. */
                memset(&actual, 0xfe, sizeof actual);
                list[k].run(&x, &actual, len);
                if (!identical(&reference, &actual, len)) {
                    fprintf(stderr, "%s differs at p=%u inject=%d\n", list[k].name, p, inject);
                    return false;
                }
            }
        }
    }
    printf("native rows=%zu mutations=%zu/%zu backends=", rows, faults, faults);
    for (size_t k = 0; k < count; ++k)
        printf("%s%s", k ? "," : "", list[k].name);
    printf(" selected=%s different_bits=0\n", list[count - 1].name);
    return true;
}

static double now(void)
{
    struct timespec t;
    if (clock_gettime(CLOCK_MONOTONIC, &t) != 0) {
        perror("clock_gettime");
        exit(EXIT_FAILURE);
    }
    return (double)t.tv_sec + (double)t.tv_nsec / 1e9;
}

static int compare_time(const void *a, const void *b)
{
    double x = *(const double *)a, y = *(const double *)b;
    return (x > y) - (x < y);
}

static void benchmark(const Backend *list, size_t count)
{
    enum { SAMPLES = 9, REPEATS = 128 };
    static Batch inputs[PERIOD];
    Result output;
    size_t rows = 0;
    for (unsigned j = 0; j < PERIOD; ++j) {
        unsigned p = LIMIT + 1 - PERIOD + j;
        prepare(inputs + j, p);
        rows += p - 1;
        for (size_t k = 0; k < count; ++k)
            list[k].run(inputs + j, &output, p - 1);
    }

    /* Rotate backend order and consume a changing lane after each call. */
    double samples[3][SAMPLES];
    volatile uint64_t sink = 0;
    for (unsigned s = 0; s < SAMPLES; ++s) {
        for (size_t t = 0; t < count; ++t) {
            size_t k = (s + t) % count;
            double start = now();
            for (unsigned rep = 0; rep < REPEATS; ++rep) {
                for (unsigned j = 0; j < PERIOD; ++j) {
                    list[k].run(inputs + j, &output, inputs[j].p - 1);
                    sink += output.rise[rep] ^ output.vm[rep] ^ output.errors[rep];
                }
            }
            samples[k][s] = now() - start;
        }
    }
    printf("benchmark rows/sample=%zu samples=%d checksum=%016" PRIx64 "\n",
           rows * REPEATS, SAMPLES, sink);
    for (size_t k = 0; k < count; ++k) {
        qsort(samples[k], SAMPLES, sizeof(double), compare_time);
        double median = samples[k][SAMPLES / 2];
        printf("%-8s median %.3f ns/row  speedup %.3fx\n", list[k].name,
               median * 1e9 / (rows * REPEATS), samples[0][SAMPLES / 2] / median);
    }
}

int main(int argc, char **argv)
{
    if (argc > 2 || (argc == 2 && strcmp(argv[1], "--bench") != 0)) {
        fputs("usage: engine [--bench]\n", stderr);
        return EXIT_FAILURE;
    }
    Backend list[3];
    size_t count = dispatch(list);
    if (!verify(list, count))
        return EXIT_FAILURE;
    if (argc == 2)
        benchmark(list, count);
    return EXIT_SUCCESS;
}
