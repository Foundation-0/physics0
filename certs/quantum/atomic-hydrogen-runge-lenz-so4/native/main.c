#define _POSIX_C_SOURCE 200809L
#include "kernels.h"

#include <float.h>
#include <inttypes.h>
#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

/* Keep the independent oracle, input and kernel output in separate storage. */
_Alignas(64) static Table input, expected, actual;
static Engine engines[MAX_ENGINES];
static size_t engine_count;

typedef enum { LRL, RITZ } Problem;

static void fail(const char *message)
{
    fprintf(stderr, "FAIL %s\n", message);
    exit(EXIT_FAILURE);
}

static int64_t square(int64_t x)
{
    return x * x;
}

/* Test all bounds before doing arithmetic, including on corrupted inputs. */
static bool phase_oracle(const Table *in, Table *out, size_t i)
{
    int64_t d = in->col[RHO][i], m = in->col[MASS][i], k = in->col[COUPLING][i];
    if (d < 1 || d > 32 || !((m == 1 && k == 1) || (m == 2 && k == 3)))
        return false;
    int64_t r[3], p[3], r2 = 0, p2 = 0, rp = 0;
    for (int j = 0; j < 3; ++j) {
        r[j] = in->col[RX + j][i];
        p[j] = in->col[PX + j][i];
        if (r[j] < -d || r[j] > d || p[j] < -4 || p[j] > 4)
            return false;
        r2 += square(r[j]);
        p2 += square(p[j]);
        rp += r[j] * p[j];
    }
    if (r2 != square(d))
        return false;

    /* Use the vector triple product and Gram determinant here. */
    int64_t dot = 0, l2 = 0, b2 = 0;
    for (int j = 0; j < 3; ++j) {
        int a = (j + 1) % 3, b = (j + 2) % 3;
        int64_t l = r[a] * p[b] - r[b] * p[a];
        int64_t v = (d * p2 - m * k) * r[j] - d * rp * p[j];
        out->col[LX + j][i] = l;
        out->col[BX + j][i] = v;
        l2 += square(l);
        dot += v * l;
        b2 += square(v);
    }
    int64_t gram = r2 * p2 - square(rp);
    int64_t rhs = square(m * k * d) + (r2 * p2 - 2 * d * m * k) * gram;
    out->col[DOT][i] = dot;
    out->col[B_SQUARED][i] = b2;
    out->col[ENERGY_SIDE][i] = rhs;
    return l2 == gram && dot == 0 && b2 == rhs;
}

static bool ritz_oracle(const Table *in, Table *out, size_t i)
{
    int64_t a = in->col[LOW][i], b = in->col[MID][i], c = in->col[HIGH][i];
    if (!(1 <= a && a < b && b < c && c <= 1000))
        return false;

    /* Factor the numerators and lift all lines to D=(abc)^2 <= 10^18. */
    int64_t ab = (b - a) * (b + a), bc = (c - b) * (c + b);
    int64_t ac = (c - a) * (c + a);
    int64_t dab = square(a * b), dbc = square(b * c), dac = square(a * c);
    int64_t denominator = square(a * b * c);
    int64_t sum = ab * (denominator / dab) + bc * (denominator / dbc);
    int64_t direct = ac * (denominator / dac);
    out->col[N_AB][i] = ab;
    out->col[D_AB][i] = dab;
    out->col[N_BC][i] = bc;
    out->col[D_BC][i] = dbc;
    out->col[N_AC][i] = ac;
    out->col[D_AC][i] = dac;
    out->col[RITZ_SUM][i] = sum;
    out->col[RITZ_DIRECT][i] = direct;
    return !(denominator % dab || denominator % dbc || denominator % dac)
        && sum == direct && direct > 0;
}

static bool oracle(Problem kind, size_t i)
{
    return kind == LRL ? phase_oracle(&input, &expected, i)
                       : ritz_oracle(&input, &expected, i);
}

static Kernel *kernel(Problem kind, size_t engine)
{
    return kind == LRL ? engines[engine].lrl : engines[engine].ritz;
}

static bool equal_bits(void)
{
    return memcmp(actual.col, expected.col, sizeof actual.col) == 0;
}

static void check_batch(Problem kind, size_t n)
{
    if (n > BATCH)
        fail("batch too large");
    /* Compare untouched suffixes and unused columns as well as the results. */
    memset(&expected, 0xa5, sizeof expected);
    for (size_t i = 0; i < n; ++i)
        if (!oracle(kind, i))
            fail("invalid input or inconsistent reference certificate");
    for (size_t e = 0; e < engine_count; ++e) {
        memset(&actual, 0xa5, sizeof actual);
        kernel(kind, e)(&input, &actual, n);
        if (!equal_bits()) {
            for (int j = 0; j < FIELDS; ++j)
                for (size_t i = 0; i < BATCH; ++i)
                    if (actual.col[j][i] != expected.col[j][i]) {
                        fprintf(stderr, "%s %s field=%d lane=%zu got=%" PRId64
                                " expected=%" PRId64 "\n", engines[e].name,
                                kind == LRL ? "LRL" : "Ritz", j, i,
                                actual.col[j][i], expected.col[j][i]);
                        fail("kernel mismatch");
                    }
            fail("table mismatch");
        }
    }
}

static void phase(size_t i, int x, int y, int z, int d, int u, int v, int w, int m)
{
    input.col[RX][i] = x;
    input.col[RY][i] = y;
    input.col[RZ][i] = z;
    input.col[RHO][i] = d;
    input.col[PX][i] = u;
    input.col[PY][i] = v;
    input.col[PZ][i] = w;
    input.col[MASS][i] = m;
    input.col[COUPLING][i] = 2 * m - 1;
}

static void levels(size_t i, int a, int b, int c)
{
    input.col[LOW][i] = a;
    input.col[MID][i] = b;
    input.col[HIGH][i] = c;
}

static void enumerate_phases(void)
{
    size_t states = 0, positions = 0;
    for (int d = 1; d <= 32; ++d)
        for (int x = -d; x <= d; ++x)
            for (int y = -d; y <= d; ++y)
                for (int z = -d; z <= d; ++z) {
                    if (x * x + y * y + z * z != d * d)
                        continue;
                    ++positions;
                    for (int u = -4; u <= 4; ++u)
                        for (int v = -4; v <= 4; ++v)
                            for (int w = -4; w <= 4; ++w)
                                for (int m = 1; m <= 2; ++m) {
                                    phase(states % BATCH, x, y, z, d, u, v, w, m);
                                    if (++states % BATCH == 0)
                                        check_batch(LRL, BATCH);
                                }
                }
    check_batch(LRL, states % BATCH);
    if (positions != 2712 || states != 3954096)
        fail("incomplete phase enumeration");
    printf("LRL positions=%zu states=%zu differing_bits=0\n", positions, states);
}

static void enumerate_triples(void)
{
    size_t count = 0;
    for (int a = 1; a <= 190; ++a)
        for (int b = a + 1; b <= 191; ++b)
            for (int c = b + 1; c <= 192; ++c) {
                levels(count % BATCH, a, b, c);
                if (++count % BATCH == 0)
                    check_batch(RITZ, BATCH);
            }
    for (int a = 191; a <= 998; ++a) {
        levels(count % BATCH, a, a + 1, a + 2);
        if (++count % BATCH == 0)
            check_batch(RITZ, BATCH);
    }
    check_batch(RITZ, count % BATCH);
    if (count != 1162088)
        fail("incomplete Ritz enumeration");
    printf("Ritz triples=%zu differing_bits=0\n", count);
}

/* A repeatable mix covering zero, signs, unequal magnitudes and upper bounds. */
static void fixtures(Problem kind)
{
    for (int i = 0; i < BATCH; ++i) {
        if (kind == LRL) {
            const int r[][4] = {{0, 0, 32, 32}, {2, 3, -6, 7},
                                {-22, 6, 21, 31}, {1, 0, 0, 1}};
            const int *q = r[i % 4];
            phase(i, q[0], q[1], q[2], q[3],
                  i % 9 - 4, (i / 9) % 9 - 4, (i / 81) % 9 - 4, 1 + (i / 4) % 2);
        } else {
            int a = 1 + i % 998;
            levels(i, a, a + 1, 1000);
        }
    }
}

static size_t mutations(Problem kind)
{
    enum { N = 17 };
    size_t killed = 0;
    int inputs = kind == LRL ? PHASE_FIELDS : LEVEL_FIELDS;
    int outputs = kind == LRL ? LRL_FIELDS : RITZ_FIELDS;
    fixtures(kind);
    for (size_t n = 0; n <= N; ++n)
        check_batch(kind, n);
    for (int j = 0; j < inputs; ++j)
        for (size_t i = 0; i < N; ++i) {
            int64_t saved = input.col[j][i];
            for (int high = 0; high <= 1; ++high) {
                input.col[j][i] = high ? INT64_MAX : INT64_MIN;
                if (oracle(kind, i))
                    fail("invalid input reached kernel boundary");
                ++killed;
            }
            input.col[j][i] = saved;
        }
    if (kind == LRL)
        input.col[RHO][1] = 8;  /* In range, wrong norm. */
    else
        input.col[LOW][1] = input.col[MID][1];  /* Zero line. */
    if (oracle(kind, 1))
        fail("malformed certificate accepted");
    ++killed;

    fixtures(kind);
    check_batch(kind, N);
    for (size_t e = 0; e < engine_count; ++e) {
        kernel(kind, e)(&input, &actual, N);
        for (int j = 0; j < outputs; ++j)
            for (size_t i = 0; i < N; ++i)
                for (int bit = 0; bit <= 47; bit += 47) {
                    actual.col[j][i] ^= INT64_C(1) << bit;
                    if (equal_bits())
                        fail("corrupt kernel output accepted");
                    ++killed;
                    actual.col[j][i] ^= INT64_C(1) << bit;
                }
        if (!equal_bits())
            fail("failed to restore mutation");
    }
    return killed;
}

/* Check the rounded reciprocals themselves, including the pair that
 * coincides despite distinct rounded denominators. All squares fit int64_t. */
static uint32_t encoding(float x)
{
    _Static_assert(sizeof(float) == sizeof(uint32_t) && FLT_RADIX == 2
                   && FLT_MANT_DIG == 24 && FLT_MAX_EXP == 128, "binary32 required");
    uint32_t bits;
    memcpy(&bits, &x, sizeof bits);
    return bits;
}

static void check_binary32(void)
{
    const uint32_t cases[][4] = {
        {200,      0x37d1b717, 0x37cfa238, 0x348537c0},
        {500,      0x368637bd, 0x3685aeb6, 0x32890700},
        {10000,    0x322bcc77, 0x322bc3ac, 0x2c0cb000},
        {100000,   0x2edbe6ff, 0x2edbe5df, 0x27100000},
        {1000000,  0x2b8cbccc, 0x2b8cbcb9, 0x22180000},
        {10000000, 0x283424dc, 0x283424da, 0x1d000000},
        {22500000, 0x270e5603, 0x270e5603, 0x00000000}
    };
    size_t count = sizeof cases / sizeof cases[0];
    for (size_t i = 0; i < count; ++i) {
        int64_t n = cases[i][0];
        volatile float a = (float)square(n), b = (float)square(n + 1);
        volatile float u = 1.0f / a, v = 1.0f / b;
        if (!(a < b) || encoding(u) != cases[i][1] || encoding(v) != cases[i][2]
            || encoding(u - v) != cases[i][3])
            fail("binary32 mismatch");
    }
    printf("binary32 witnesses=%zu\n", count);
}

static double seconds(void)
{
    struct timespec t;
    if (clock_gettime(CLOCK_MONOTONIC, &t) != 0)
        fail("monotonic clock unavailable");
    return (double)t.tv_sec + (double)t.tv_nsec * 1e-9;
}

static void benchmark(Problem kind)
{
    enum { RUNS = 7, REPEATS = 32768 };
    double timings[MAX_ENGINES][RUNS];
    fixtures(kind);
    check_batch(kind, BATCH);
    for (size_t r = 0; r < RUNS; ++r)
        for (size_t j = 0; j < engine_count; ++j) {
            size_t e = (r + j) % engine_count;
            Kernel *run = kernel(kind, e);
            run(&input, &actual, BATCH);
            double start = seconds();
            for (size_t i = 0; i < REPEATS; ++i)
                run(&input, &actual, BATCH);
            double duration = seconds() - start;
            if (duration <= 0 || !equal_bits())
                fail("invalid benchmark sample");
            size_t pos = r;
            while (pos && timings[e][pos - 1] > duration) {
                timings[e][pos] = timings[e][pos - 1];
                --pos;
            }
            timings[e][pos] = duration;
        }
    for (size_t j = engine_count; j > 0; --j) {
        double median = timings[j - 1][RUNS / 2];
        printf("%s %-8s %8.3f ns/row speedup=%.3fx\n",
               kind == LRL ? "LRL " : "Ritz", engines[j - 1].name,
               1e9 * median / (BATCH * REPEATS), timings[engine_count - 1][RUNS / 2] / median);
    }
}

int main(int argc, char **argv)
{
    engine_count = available_engines(engines);
    printf("dispatch=%s engines=", engines[0].name);
    for (size_t e = 0; e < engine_count; ++e)
        printf("%s%s", e ? "," : "", engines[e].name);
    putchar('\n');
    if (argc == 2 && strcmp(argv[1], "--bench") == 0) {
        puts("Kernel medians over 7 samples of 32768 batches of 256 rows");
        benchmark(LRL);
        benchmark(RITZ);
        return EXIT_SUCCESS;
    }
    if (argc != 1)
        fail("usage: verifier [--bench]");
    enumerate_phases();
    enumerate_triples();
    check_binary32();
    size_t phase_kills = mutations(LRL), line_kills = mutations(RITZ);
    printf("Native PASS mutations_rejected=%zu LRL=%zu Ritz=%zu\n",
           phase_kills + line_kills, phase_kills, line_kills);
    return EXIT_SUCCESS;
}
