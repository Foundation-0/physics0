/* SPDX-License-Identifier: Apache-2.0 */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

enum { CAP = 2055, TRIALS = 1027 };
enum { EOS, SPIN, CUBIC, ERROR, SIGN, LAWS, FIELDS };

typedef struct {
    int64_t n[CAP], d[CAP], h[CAP], k[CAP], u[CAP], w[CAP];
    int64_t x[CAP], y[CAP];
    int64_t a[CAP], b[CAP], g[CAP], z[CAP], q[CAP];
} Samples;
typedef struct { int64_t field[FIELDS][CAP]; } Results;
typedef void Kernel(const Samples *, Results *, size_t);
typedef struct { const char *name; Kernel *run; } Engine;

static int64_t direction(int64_t v)
{
    return (v > 0) - (v < 0);
}

static void scalar_range(const Samples *s, Results *out, size_t i, size_t count)
{
    for (; i < count; i++) {
        const int64_t n = s->n[i], d = s->d[i], h = s->h[i], k = s->k[i];
        const int64_t u = s->u[i], w = s->w[i], gap = 3*n - d;
        out->field[EOS][i] = (u*n*n + 3*w*d*d)*gap*k - 8*h*w*n*n*d;
        out->field[SPIN][i] = direction(gap*gap*d*k - 4*h*n*n*n);

        const int64_t x = s->x[i], y = s->y[i], diff = x-y;
        const int64_t num = 8*y*x*x - (3*y*y + x*x)*(3*x - y);
        out->field[CUBIC][i] = num;
        out->field[ERROR][i] = num + 3*diff*diff*diff;
        out->field[SIGN][i] = direction(num);

        const int64_t a = s->a[i], b = s->b[i], g = s->g[i];
        const int64_t z = s->z[i], q = s->q[i];
        out->field[LAWS][i] = (a != 0) + 2*(2*b != q) + 4*(g != q)
            + 8*(z != 3*q) + 16*(a + 2*b + g != 2*q) + 32*(g*q != b*(z-q));
    }
}

static void scalar(const Samples *s, Results *out, size_t count)
{
    scalar_range(s, out, 0, count);
}

#if defined(__x86_64__) || defined(__i386__)
#include <immintrin.h>
#define LANES 4
#include "kernels.h"
#undef LANES
#define LANES 8
#include "kernels.h"
#undef LANES
#endif

static Engine engines[3] = {{"scalar", scalar}};
static size_t enabled = 1;

static void detect(void)
{
#if defined(__x86_64__) || defined(__i386__)
    __builtin_cpu_init();
    if (__builtin_cpu_supports("avx2"))
        engines[enabled++] = (Engine){"AVX2", avx2};
    if (__builtin_cpu_supports("avx512f"))
        engines[enabled++] = (Engine){"AVX-512F", avx512f};
#endif
    printf("runtime dispatch=%s\n", engines[enabled-1].name);
}

static Samples batch;
static Results expected, actual;

static void fail(const Engine *e, const char *reason, size_t index)
{
    fprintf(stderr, "%s failed at %zu (%s)\n", e->name, index, reason);
    exit(EXIT_FAILURE);
}

/* Predict from the known perturbation, the spinodal pressure, the factored
   cubic and a truth table. No calls to a verification kernel. */
static void row(size_t i, int64_t n, int64_t d, int trial, size_t id, int corrupt)
{
    const int64_t gap = 3*n - d;
    const int64_t k = trial < 3 ? 4*n*n*n : 1 + (trial-3)/32;
    const int64_t h = trial < 3 ? d*gap*gap + trial-1 : 1 + (trial-3)%32;
    const int64_t w = k*n*n*gap;
    const int64_t pressure = 8*h*n*n*d - 3*k*gap*d*d;
    const int64_t du = corrupt ? (id%2 == 0 ? 1 : -1) : 0;
    batch.n[i] = n;
    batch.d[i] = d;
    batch.h[i] = h;
    batch.k[i] = k;
    batch.u[i] = pressure + du;
    batch.w[i] = w;
    expected.field[EOS][i] = w*du;
    /* At fixed volume p grows strictly with t. Compare unperturbed
       pressure to the spinodal pressure, independently of the slope. */
    const int64_t lhs = (3*n - 2*d)*d*d*w, rhs = pressure*n*n*n;
    expected.field[SPIN][i] = (lhs > rhs) - (lhs < rhs);

    int64_t y = 1 + (int64_t)((id*79)%1000);
    int64_t x = y/3 + 1 + (int64_t)((id*97)%(size_t)(1001-y/3));
    switch (id%16) {
    case 0: y = 1000; x = 1001; break;
    case 1: y = 1000; x = 999; break;
    case 2: x = y; break;
    case 3: y = 1; x = 1001; break;
    }
    batch.x[i] = x;
    batch.y[i] = y;
    expected.field[CUBIC][i] = 3*(y-x)*(y-x)*(y-x);
    expected.field[ERROR][i] = 0;
    expected.field[SIGN][i] = (y > x) - (y < x);

    const int64_t q = 2 + 2*(int64_t)(id%32);
    batch.q[i] = q;
    batch.a[i] = 0;
    batch.b[i] = q/2;
    batch.g[i] = q;
    batch.z[i] = 3*q;
    const size_t change = corrupt ? 1 + id%5 : 0;
    switch (change) {
    case 1: batch.a[i]++; break;
    case 2: batch.b[i]--; break;
    case 3: batch.g[i]++; break;
    case 4: batch.z[i]--; break;
    case 5: /* Both scaling laws hold, but three exponents are wrong. */
        batch.a[i] = -q;
        batch.b[i] = q;
        batch.z[i] = 2*q;
        break;
    }
    static const int masks[] = {0, 17, 50, 52, 40, 11};
    expected.field[LAWS][i] = masks[change];
}

static uint64_t differing_bits(size_t count)
{
    uint64_t total = 0;
    for (size_t f = 0; f < FIELDS; f++) {
        for (size_t i = 0; i < count; i++) {
            uint64_t diff = (uint64_t)expected.field[f][i] ^ (uint64_t)actual.field[f][i];
            while (diff != 0) {
                diff &= diff - 1;
                total++;
            }
        }
    }
    return total;
}

static void verify_batch(size_t count, size_t offset)
{
    for (size_t j = 0; j < enabled; j++) {
        const Engine *e = &engines[j];
        memset(&actual, 0x5a, sizeof actual);
        e->run(&batch, &actual, count);
        if (differing_bits(count) != 0)
            fail(e, "oracle mismatch in batch", offset);
        for (size_t f = 0; f < FIELDS; f++)
            for (size_t i = count; i < CAP; i++)
                if (actual.field[f][i] != INT64_C(0x5a5a5a5a5a5a5a5a))
                    fail(e, "write past active rows", i);
    }
}

static void grid(void)
{
    size_t id = 0, used = 0;
    size_t signs[3] = {0};
    for (int trial = 0; trial < TRIALS; trial++) {
        for (int d = 1; d <= 12; d++) {
            for (int n = d/3 + 1; n <= 12; n++) {
                for (int bad = 0; bad <= 1; bad++) {
                    row(used, n, d, trial, id, bad);
                    signs[1 + expected.field[SPIN][used]]++;
                    if (++used == CAP) {
                        verify_batch(used, 2*id + (size_t)bad + 1 - used);
                        used = 0;
                    }
                }
                id++;
            }
        }
    }
    verify_batch(used, 2*id-used);
    if (id != 122*TRIALS || !signs[0] || !signs[1] || !signs[2])
        fail(engines, "incomplete grid", id);
    printf("native rows=%zu valid=%zu corrupted=%zu stable=%zu spinodal=%zu unstable=%zu\n",
           2*id, id, id, signs[0], signs[1], signs[2]);
}

/* Exercise both a vector lane and a scalar remainder. A single bit change
   in any returned word must give exactly one differing bit. */
static void mutations(void)
{
    for (size_t i = 0; i < 16; i++)
        row(i, 1, 1, 1, 2, 0);
    for (size_t n = 0; n <= 16; n++)
        verify_batch(n, 0);
    int64_t *columns[] = {batch.n, batch.d, batch.h, batch.k, batch.u, batch.w,
                          batch.x, batch.y, batch.a, batch.b, batch.g, batch.z, batch.q};
    const size_t count = 11;
    for (size_t j = 0; j < enabled; j++) {
        const Engine *e = &engines[j];
        size_t killed = 0;
        for (size_t i = 1; i < count; i += 9) {
            for (size_t c = 0; c < sizeof columns/sizeof columns[0]; c++) {
                columns[c][i]++;
                e->run(&batch, &actual, count);
                columns[c][i]--;
                if (!differing_bits(count))
                    fail(e, "input fault escaped", c);
                killed++;
            }
            e->run(&batch, &actual, count);
            if (differing_bits(count))
                fail(e, "failed to recover", i);
            for (size_t f = 0; f < FIELDS; f++) {
                unsigned char *word = (unsigned char *)&actual.field[f][i];
                for (size_t bit = 0; bit < 64; bit++) {
                    unsigned char mask = (unsigned char)(1u << (bit%8));
                    word[bit/8] ^= mask;
                    if (differing_bits(count) != 1)
                        fail(e, "output fault escaped", bit);
                    word[bit/8] ^= mask;
                    killed++;
                }
            }
        }
        printf("%s differing_bits=0 mutations_detected=%zu\n", e->name, killed);
    }
}

enum { REPEATS = 1024, RUNS = 7 };
static Kernel *volatile selected;

static double measure(const Engine *e)
{
    selected = e->run;
    selected(&batch, &actual, CAP);
    const clock_t start = clock();
    for (unsigned i = 0; i < REPEATS; i++)
        selected(&batch, &actual, CAP);
    const clock_t stop = clock();
    if (start == (clock_t)-1 || stop == (clock_t)-1 || stop <= start)
        fail(e, "process clock unavailable", 0);
    if (differing_bits(CAP))
        fail(e, "timed batch mismatch", 0);
    return (double)(stop-start)*1e9 / ((double)CLOCKS_PER_SEC*REPEATS*CAP);
}

static int compare(const void *a, const void *b)
{
    const double x = *(const double *)a, y = *(const double *)b;
    return (x > y) - (x < y);
}

static void benchmark(void)
{
    for (size_t i = 0; i < CAP; i++)
        row(i, 5 + (int64_t)(i%8), 1 + (int64_t)(i%12),
            (int)((71*i)%TRIALS), i, (int)(i%2));
    double times[3][RUNS];
    for (size_t r = 0; r < RUNS; r++) {
        for (size_t j = 0; j < enabled; j++) {
            const size_t which = (r+j)%enabled;
            times[which][r] = measure(&engines[which]);
        }
    }
    for (size_t j = 0; j < enabled; j++) {
        qsort(times[j], RUNS, sizeof(double), compare);
        printf("%s median=%.3f ns/row speedup=%.3fx\n",
               engines[j].name, times[j][RUNS/2], times[0][RUNS/2]/times[j][RUNS/2]);
    }
}

int main(int argc, char **argv)
{
    if (argc > 2 || (argc == 2 && strcmp(argv[1], "--bench") != 0)) {
        fputs("usage: verify [--bench]\n", stderr);
        return EXIT_FAILURE;
    }
    detect();
    grid();
    mutations();
    if (argc == 2)
        benchmark();
    return EXIT_SUCCESS;
}
