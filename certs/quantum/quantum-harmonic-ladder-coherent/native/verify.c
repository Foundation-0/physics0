#define _POSIX_C_SOURCE 200809L
#include "engine.h"

#include <inttypes.h>
#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

enum { DEGREES = 21, BATCHES = DEGREES + 2, ROWS = 1418 + 31 + 1024,
       MUTATIONS = 64 * 3 * ROWS };
struct batch {
    enum task task;
    struct grid g;
    struct result expected;
};

static struct batch batches[BATCHES];
static struct result output;

static void fail(const char *message)
{
    fprintf(stderr, "native failure: %s\n", message);
    exit(EXIT_FAILURE);
}

static int64_t factorial(int n)
{
    int64_t f = 1;
    for (int k = 2; k <= n; ++k)
        f *= k;
    return f;
}

static int64_t power(int64_t x, int n)
{
    int64_t y = 1;
    for (int i = 0; i < n; ++i)
        y *= x;
    return y;
}

/* Independent finite sum for q^n H_n(p/q), differentiated term by term.
   The largest factorial is 20!. For absolute-term bounds replace the
   minus by plus in the recurrence, obtaining P_n. Then
       q^2 P''_n + 2|p| P'_n = 2n P_n.
   Over the three rectangles below max(2n P_n) = 8798305145650675712.
   This bounds both sides of the differential check, including partial
   sums evaluated at |p| replaced by its grid maximum. */
static void polynomial(struct batch *b, size_t i)
{
    const int n = b->g.degree;
    const int64_t p = b->g.p[i], q = b->g.q[i];
    int64_t h = 0, first = 0, second = 0;
    for (int j = 0; 2 * j <= n; ++j) {
        const int e = n - 2 * j;
        const int64_t c = factorial(n) / (factorial(j) * factorial(e));
        const int64_t term = (j % 2 ? -c : c) * power(2, e) * power(q, 2 * j);
        h += term * power(p, e);
        if (e >= 1)
            first += e * term * power(p, e - 1);
        if (e >= 2)
            second += e * (e - 1) * term * power(p, e - 2);
    }
    if (q * q * second - 2 * p * first != -2 * n * h)
        fail("Hermite differential equation");
    b->expected.x[i] = h;
    b->expected.y[i] = first;
    b->expected.z[i] = second;
}

static size_t append(struct batch *b, int64_t p, int64_t q)
{
    if (b->g.count >= CAPACITY)
        fail("grid exceeds capacity");
    size_t i = b->g.count++;
    b->g.p[i] = p;
    b->g.q[i] = q;
    return i;
}

static void prepare(void)
{
    for (int n = 0; n < DEGREES; ++n) {
        struct batch *b = &batches[n];
        b->task = HERMITE;
        b->g.degree = n;
        const int radius = n <= 12 ? 8 : n <= 16 ? 4 : 2;
        const int denominators = n <= 12 ? 6 : n <= 16 ? 2 : 1;
        for (int q = 1; q <= denominators; ++q)
            for (int p = -radius; p <= radius; ++p)
                polynomial(b, append(b, p, q));
    }

    struct batch *t = &batches[DEGREES];
    t->task = TRACE;
    for (int d = 2; d <= 32; ++d) {
        size_t i = append(t, d, 0);
        t->expected.x[i] = 0;
        t->expected.y[i] = 1 - d;
        t->expected.z[i] = 0;
    }

    struct batch *s = &batches[DEGREES + 1];
    s->task = SQUEEZE;
    for (int64_t p = 1; p <= 32; ++p) {
        for (int64_t q = 1; q <= 32; ++q) {
            size_t i = append(s, p, q);
            int64_t twice = 2 * p * q;
            s->expected.x[i] = twice * twice;
            s->expected.y[i] = twice * twice;
            s->expected.z[i] = power(p, 4) + 2 * power(p * q, 2) + power(q, 4);
        }
    }

    size_t total = 0;
    for (int k = 0; k < BATCHES; ++k)
        total += batches[k].g.count;
    if (total != ROWS)
        fail("wrong grid size");
}

static bool matches(const struct result *expected, size_t i)
{
    const volatile struct result *actual = &output;
    return actual->x[i] == expected->x[i] && actual->y[i] == expected->y[i]
        && actual->z[i] == expected->z[i];
}

static void dump_row(const struct batch *b, size_t i)
{
    const struct grid *g = &b->g;
    if (b->task == HERMITE)
        printf("H %d %" PRId64 " %" PRId64 " %" PRId64 " %" PRId64 " %" PRId64 "\n",
               g->degree, g->p[i], g->q[i], output.x[i], output.y[i], output.z[i]);
    else if (b->task == TRACE)
        printf("T %" PRId64 " %" PRId64 " %" PRId64 "\n",
               g->p[i], output.x[i], output.y[i]);
    else
        printf("B %" PRId64 " %" PRId64 " %" PRId64 " %" PRId64 "\n",
               g->p[i], g->q[i], output.x[i], output.y[i]);
}

static void verify(const struct engine *e, bool dump)
{
    volatile int64_t *fields[3] = {output.x, output.y, output.z};
    size_t rejected = 0;
    for (int k = 0; k < BATCHES; ++k) {
        const struct batch *b = &batches[k];
        /* Prevent stale results from hiding a skipped store. */
        memset(&output, 0xa5, sizeof output);
        e->run[b->task](&b->g, &output);
        for (size_t i = 0; i < b->g.count; ++i) {
            if (!matches(&b->expected, i)) {
                fprintf(stderr, "%s batch=%d row=%zu\n", e->name, k, i);
                fail("oracle mismatch");
            }
            for (size_t j = 0; j < 3; ++j) {
                /* Use the sign mask directly. Shifting a signed 1 into
                   the sign bit would exceed its representable range. */
                const int64_t original = fields[j][i];
                for (int pos = 0; pos < 64; ++pos) {
                    const int64_t mask = pos == 63 ? INT64_MIN : INT64_C(1) << pos;
                    fields[j][i] = original ^ mask;
                    if (matches(&b->expected, i))
                        fail("undetected bit flip");
                    ++rejected;
                    fields[j][i] = original;
                    if (fields[j][i] != original)
                        fail("failure to restore output");
                }
            }
            if (dump)
                dump_row(b, i);
        }
    }
    if (rejected != MUTATIONS)
        fail("incomplete mutation sweep");
}

static double seconds(void)
{
    struct timespec t;
    if (clock_gettime(CLOCK_MONOTONIC, &t) != 0)
        fail("clock_gettime");
    return (double)t.tv_sec + (double)t.tv_nsec * 1e-9;
}

static void sweep(const struct engine *e)
{
    for (int k = 0; k < BATCHES; ++k) {
        const struct batch *b = &batches[k];
        e->run[b->task](&b->g, &output);
    }
}

static int compare_time(const void *a, const void *b)
{
    const double x = *(const double *)a, y = *(const double *)b;
    return (x > y) - (x < y);
}

static void benchmark(const struct engine *engines, size_t count)
{
    enum { SAMPLES = 7, REPEATS = 1024 };
    double elapsed[MAX_ENGINES][SAMPLES];
    for (size_t i = 0; i < count; ++i)
        sweep(&engines[i]);

    for (size_t round = 0; round < SAMPLES; ++round) {
        for (size_t order = 0; order < count; ++order) {
            const size_t i = (order + round) % count;
            double start = seconds();
            for (int rep = 0; rep < REPEATS; ++rep)
                sweep(&engines[i]);
            elapsed[i][round] = seconds() - start;
            if (elapsed[i][round] <= 0)
                fail("interval below clock resolution");
            if (!matches(&batches[BATCHES - 1].expected, CAPACITY - 1))
                fail("benchmark output mismatch");
        }
    }
    printf("benchmark median of %d samples, %d sweeps x %d rows/sample\n",
           SAMPLES, REPEATS, ROWS);
    for (size_t i = 0; i < count; ++i) {
        qsort(elapsed[i], SAMPLES, sizeof(double), compare_time);
        double median = elapsed[i][SAMPLES / 2];
        printf("%s %.3f ns/row %.3fx scalar\n", engines[i].name,
               1e9 * median / (REPEATS * ROWS), elapsed[0][SAMPLES / 2] / median);
    }
}

int main(int argc, char **argv)
{
    bool dump = argc == 2 && strcmp(argv[1], "--dump") == 0;
    bool bench = argc == 2 && strcmp(argv[1], "--bench") == 0;
    if (argc != 1 && !dump && !bench)
        fail("expected no arguments, --dump or --bench");

    struct engine engines[MAX_ENGINES];
    size_t count = available(engines);
    prepare();
    for (size_t i = 0; i < count; ++i) {
        verify(&engines[i], dump && i + 1 == count);
        if (!dump)
            printf("%s PASS rows=%d differing_bits=0 mutations_rejected=%d\n",
                   engines[i].name, ROWS, MUTATIONS);
    }
    if (!dump)
        printf("dispatch=%s\n", engines[count - 1].name);
    if (bench)
        benchmark(engines, count);
    if (fflush(stdout) != 0 || ferror(stdout))
        fail("output error");
    return EXIT_SUCCESS;
}
