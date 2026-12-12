#define _POSIX_C_SOURCE 200809L
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#include "engine.h"

static struct input data;
static struct output reference, result;

static void require(int ok, const char *what, size_t index)
{
    if (!ok) {
        fprintf(stderr, "FAIL %s at %zu\n", what, index);
        exit(EXIT_FAILURE);
    }
}

static int64_t sample(uint32_t bound)
{
    static uint32_t state = UINT32_C(314159265);
    state = state * UINT32_C(1664525) + UINT32_C(1013904223);
    return (int64_t)(state % (2 * bound + 1)) - bound;
}

/* The oracle projects each point separately in a full 3 x 3 matrix.
   The kernels instead accumulate raw moments and project once per row. */
static void add_point(int64_t m[3][3], int64_t w, const int64_t r[3])
{
    int64_t r2 = r[0]*r[0] + r[1]*r[1] + r[2]*r[2];
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            m[i][j] += w * (3 * r[i] * r[j] - (i == j ? r2 : 0));
}

static void tensor_case(size_t n)
{
    static const int component[3][3] = {{XX, XY, XZ}, {XY, YY, YZ}, {XZ, YZ, ZZ}};
    static const int64_t neutral[2][POINTS] = {{1, -1}, {1, -2, 1}};
    static const int64_t extreme[3] = {1024, -1024, 0};
    int64_t a[3][3] = {{0}}, b[3][3] = {{0}}, p[3] = {0}, d[3], q = 0;
    for (int i = 0; i < 3; ++i) {
        d[i] = n == 0 ? -extreme[i] : sample(1024);
        if (n == 1)
            d[i] = 0;
        data.d[i][n] = d[i];
    }
    for (int k = 0; k < POINTS; ++k) {
        int64_t w = n == 0 ? 8192 : sample(8192);
        int64_t r[3], moved[3];
        /* Include a neutral dipole and a neutral, dipole-free quadrupole. */
        if (n == 2 || n == 3)
            w = neutral[n - 2][k];
        q += w;
        data.point[k].charge[n] = w;
        for (int i = 0; i < 3; ++i) {
            r[i] = n == 0 ? extreme[i] : sample(1024);
            if (n == 2 || n == 3)
                r[i] = i == 0 ? k - 1 : 0;
            data.point[k].position[i][n] = r[i];
            moved[i] = r[i] - d[i];
            p[i] += w * r[i];
        }
        add_point(a, w, r);
        add_point(b, w, moved);
    }
    int64_t dp = 0, dd = 0;
    for (int i = 0; i < 3; ++i) {
        dp += d[i] * p[i];
        dd += d[i] * d[i];
    }
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            int h = component[i][j];
            int64_t predicted = a[i][j] - 3 * (d[i]*p[j] + d[j]*p[i])
                              + 3 * q * d[i]*d[j] + (i == j ? 2*dp - q*dd : 0);
            require(b[i][j] == predicted, "oracle translation", n);
            reference.base.v[h][n] = a[i][j];
            reference.shifted.v[h][n] = b[i][j];
            reference.predicted.v[h][n] = predicted;
        }
    }
}

static int64_t gcd(int64_t a, int64_t b)
{
    while (b) {
        int64_t r = a % b;
        a = b;
        b = r;
    }
    return a;
}

/* Derive each reduced fraction from sin^2 gamma^4 + cos^2 gamma^6.
   The verifier checks the distinct 1 - beta^2 sin^2 form. */
static void ratio_grid(void)
{
    size_t n = 0;
    for (int64_t q = 2; q <= 21; ++q)
        for (int64_t p = 1; p < q; ++p)
            for (int64_t t = 1; t <= 16; ++t)
                for (int64_t s = 0; s <= t; ++s) {
                    require(n < RATIOS, "grid extent", n);
                    int64_t gap = (q-p) * (q+p);
                    int64_t a = s * q*q*q*q * gap + (t-s) * q*q*q*q*q*q;
                    int64_t b = t * gap*gap*gap;
                    int64_t g = gcd(a, b);
                    data.p[n] = p;
                    data.q[n] = q;
                    data.s[n] = s;
                    data.t[n] = t;
                    data.num[n] = a / g;
                    data.den[n] = b / g;
                    reference.left[n] = reference.right[n] = a * (b / g);
                    ++n;
                }
    require(n == RATIOS, "grid count", n);
}

static int tensor_ok(const struct tensor *got, const struct tensor *want, size_t n)
{
    if (got->v[XX][n] + got->v[YY][n] + got->v[ZZ][n] != 0)
        return 0;
    for (int h = 0; h < COMPONENTS; ++h)
        if (got->v[h][n] != want->v[h][n])
            return 0;
    return 1;
}

static int moments_ok(size_t n, const struct output *want)
{
    for (int h = 0; h < COMPONENTS; ++h)
        if (result.shifted.v[h][n] != result.predicted.v[h][n])
            return 0;
    return tensor_ok(&result.base, &want->base, n)
        && tensor_ok(&result.shifted, &want->shifted, n)
        && tensor_ok(&result.predicted, &want->predicted, n);
}

static int power_ok(size_t n, const struct output *want)
{
    return result.left[n] == result.right[n] && result.left[n] == want->left[n];
}

static void validate(void)
{
    for (size_t n = 0; n < CASES; ++n)
        require(moments_ok(n, &reference), "tensor", n);
    for (size_t n = 0; n < RATIOS; ++n)
        require(power_ok(n, &reference), "power", n);
}

/* Exercise unaligned starts, all remainders, and guard rows. */
static void tails(const struct engine *e)
{
    static const struct output zero;
    for (size_t end = 17; end <= 24; ++end) {
        memset(&result, 0, sizeof result);
        e->moments(&data, &result, 1, end);
        e->power(&data, &result, 1, end);
        for (size_t n = 0; n < 32; ++n) {
            const struct output *want = n >= 1 && n < end ? &reference : &zero;
            require(moments_ok(n, want) && power_ok(n, want), "range", n);
        }
    }
}

/* Test every output field across the first eight lanes and a one-row tail.
   Paired faults preserve the equality being checked, testing the oracle too. */
static unsigned mutations(const struct engine *e)
{
    struct tensor *fields[] = {&result.base, &result.shifted, &result.predicted};
    int64_t *sides[] = {result.left, result.right};
    unsigned killed = 0;
    e->moments(&data, &result, 0, 17);
    e->power(&data, &result, 0, 17);
    for (size_t lane = 0; lane <= 8; ++lane) {
        size_t n = lane < 8 ? lane : 16;
        require(moments_ok(n, &reference) && power_ok(n, &reference), "control", n);
        for (int k = 0; k < 3; ++k) {
            for (int h = 0; h < COMPONENTS; ++h) {
                fields[k]->v[h][n] ^= INT64_C(1) << 35;
                require(!moments_ok(n, &reference), "undetected tensor fault", n);
                fields[k]->v[h][n] ^= INT64_C(1) << 35;
                ++killed;
            }
        }
        for (int k = 0; k < 2; ++k) {
            sides[k][n] ^= 1;
            require(!power_ok(n, &reference), "undetected power fault", n);
            sides[k][n] ^= 1;
            ++killed;
        }
        result.shifted.v[XY][n] ^= 1;
        result.predicted.v[XY][n] ^= 1;
        require(!moments_ok(n, &reference), "paired tensor fault", n);
        result.shifted.v[XY][n] ^= 1;
        result.predicted.v[XY][n] ^= 1;
        result.left[n] ^= INT64_C(1) << 40;
        result.right[n] ^= INT64_C(1) << 40;
        require(!power_ok(n, &reference), "paired power fault", n);
        result.left[n] ^= INT64_C(1) << 40;
        result.right[n] ^= INT64_C(1) << 40;
        killed += 2;
    }
    /* Rerun kernels on corrupted inputs, including a false ratio certificate. */
    --data.point[0].charge[0];
    e->moments(&data, &result, 0, 17);
    require(!moments_ok(0, &reference), "changed charge", 0);
    ++data.point[0].charge[0];
    int64_t *parts[] = {data.num, data.den};
    for (int k = 0; k < 2; ++k) {
        --parts[k][0];
        e->power(&data, &result, 0, 17);
        require(result.left[0] != result.right[0], "changed fraction", 0);
        ++parts[k][0];
    }
    return killed + 3;
}

static double now(void)
{
    struct timespec t;
    require(clock_gettime(CLOCK_MONOTONIC, &t) == 0, "timer", 0);
    return (double)t.tv_sec + 1e-9 * (double)t.tv_nsec;
}

static int order(const void *a, const void *b)
{
    double x = *(const double *)a, y = *(const double *)b;
    return (x > y) - (x < y);
}

/* Warm cache, rotate the order across trials, verify after each timed batch. */
static void benchmark(const struct engine *engines, size_t count, int radiation)
{
    enum { TRIALS = 7 };
    size_t rows = radiation ? 4096 : 1024, repeats = radiation ? 2048 : 512;
    double times[MAX_ENGINES][TRIALS];
    for (size_t trial = 0; trial < TRIALS; ++trial) {
        for (size_t i = 0; i < count; ++i) {
            size_t k = (i + trial) % count;
            kernel *run = radiation ? engines[k].power : engines[k].moments;
            run(&data, &result, 0, rows);
            double start = now();
            for (size_t j = 0; j < repeats; ++j)
                run(&data, &result, 0, rows);
            times[k][trial] = (now() - start) * 1e9 / (double)(rows * repeats);
            require(times[k][trial] > 0, "elapsed", trial);
            validate();
        }
    }
    for (size_t k = 0; k < count; ++k) {
        qsort(times[k], TRIALS, sizeof(double), order);
        double median = times[k][TRIALS / 2];
        printf("%s %s median=%.3f ns/row speedup=%.3fx\n",
               radiation ? "lienard" : "quadrupole", engines[k].name, median,
               times[0][TRIALS / 2] / median);
    }
}

int main(int argc, char **argv)
{
    if (argc > 2 || (argc == 2 && strcmp(argv[1], "--bench") != 0)) {
        fputs("usage: verify [--bench]\n", stderr);
        return EXIT_FAILURE;
    }
    for (size_t n = 0; n < CASES; ++n)
        tensor_case(n);
    ratio_grid();
    require(reference.shifted.v[XY][0] == -INT64_C(824633720832), "wide tensor", 0);
    require(reference.left[RATIOS-2] > INT32_MAX, "wide power", RATIOS-2);
    struct engine engines[MAX_ENGINES];
    size_t count = available(engines);
    const struct engine *selected = &engines[count - 1];
    static struct output dispatched;
    selected->moments(&data, &dispatched, 0, CASES);
    selected->power(&data, &dispatched, 0, RATIOS);

    unsigned killed = 0;
    for (size_t k = 0; k < count; ++k) {
        const struct engine *e = &engines[k];
        tails(e);
        killed += mutations(e);
        memset(&result, 0, sizeof result);
        e->moments(&data, &result, 0, CASES);
        e->power(&data, &result, 0, RATIOS);
        validate();
        require(memcmp(&dispatched, &result, sizeof result) == 0, "dispatch mismatch", k);
        printf("PASS %s tensors=%d ratios=%d differing_bits=0\n", e->name, CASES, RATIOS);
    }
    printf("dispatch=%s mutations_rejected=%u\n", selected->name, killed);
    if (argc == 2) {
        benchmark(engines, count, 0);
        benchmark(engines, count, 1);
    }
    return EXIT_SUCCESS;
}
