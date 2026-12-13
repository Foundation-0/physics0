#include "kernel.h"

#include <ctype.h>
#include <errno.h>
#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

enum { ROWS = 8195, STRIDE = 8208, TRIALS = 7, REPEATS = 256 };
_Alignas(64) static int32_t samples[INPUTS * STRIDE];
_Alignas(64) static int32_t expected[OUTPUTS * STRIDE];
_Alignas(64) static int32_t baseline[OUTPUTS * STRIDE];
_Alignas(64) static int32_t results[OUTPUTS * STRIDE];

struct engine {
    const char *name;
    kernel *run;
    const struct mutant *mutants;
};

static const struct engine engines[] = {
    {"scalar", run_scalar, mutants_scalar},
    {"AVX2", run_avx2, mutants_avx2},
    {"AVX-512F", run_avx512f, mutants_avx512f}
};
#define ENGINES (sizeof engines / sizeof engines[0])

static void fail(const char *reason)
{
    fprintf(stderr, "%s\n", reason);
    exit(EXIT_FAILURE);
}

static void check_bounds(const int32_t *r)
{
    int32_t d = r[SCALE];
    if (d < 1 || d > 64)
        fail("scale outside 1..64");
    for (size_t j = PROB; j < A01; ++j)
        if (r[j] < 0 || r[j] > d)
            fail("probability count outside 0..d");
    for (size_t j = PROB; j < A01; j += 4) {
        int32_t e = r[j] - r[j+1] - r[j+2] + r[j+3];
        if (e < -d || e > d)
            fail("cross correlator outside -d..d");
    }
    for (size_t j = A01; j < INPUTS; ++j)
        if (r[j] < -d || r[j] > d)
            fail("correlator outside -d..d");
}

static void read_fixtures(void)
{
    char line[1024];
    int32_t row[INPUTS + OUTPUTS];
    for (size_t i = 0; i < ROWS; ++i) {
        if (!fgets(line, sizeof line, stdin) || !strchr(line, '\n'))
            fail("missing or truncated fixture row");
        char *p = line;
        for (size_t j = 0; j < INPUTS + OUTPUTS; ++j) {
            char *end;
            errno = 0;
            long n = strtol(p, &end, 10);
            if (errno || end == p || !isspace((unsigned char)*end) ||
                n < INT32_MIN || n > INT32_MAX)
                fail("bad decimal integer in fixture");
            row[j] = (int32_t)n;
            p = end;
        }
        while (isspace((unsigned char)*p))
            ++p;
        if (*p)
            fail("trailing fields in fixture");
        check_bounds(row);
        for (size_t j = 0; j < INPUTS; ++j)
            samples[j * STRIDE + i] = row[j];
        for (size_t j = 0; j < OUTPUTS; ++j)
            expected[j * STRIDE + i] = row[INPUTS + j];
    }
    if (getc(stdin) != EOF || ferror(stdin))
        fail("extra row or input error");
}

static size_t differing_bits(const int32_t *reference)
{
    size_t bits = 0;
    for (size_t j = 0; j < OUTPUTS; ++j) {
        size_t start = j * STRIDE;
        if (memcmp(reference + start, results + start, ROWS * sizeof *results) == 0)
            continue;
        for (size_t i = start; i < start + ROWS; ++i) {
            uint32_t x = (uint32_t)reference[i] ^ (uint32_t)results[i];
            while (x) {
                x &= x - 1;
                ++bits;
            }
        }
    }
    return bits;
}

/* Exercise all possible tail lengths on unaligned input and output.
 * Check the guards as well, including the empty call. */
static void tails(kernel *run)
{
    const int32_t guard = INT32_C(0x55555555);
    for (size_t n = 0; n < 32; ++n) {
        memset(results, 0x55, sizeof results);
        run(samples + 1, results + 1, STRIDE, n);
        for (size_t j = 0; j < OUTPUTS; ++j) {
            size_t start = j * STRIDE;
            for (size_t i = 0; i < STRIDE; ++i) {
                int32_t want = i && i <= n ? expected[start + i] : guard;
                if (results[start + i] != want)
                    fail("tail or guard mismatch");
            }
        }
    }
}

static void verify(void)
{
    size_t compiled = 0, flipped = 0;
    for (size_t k = 0; k < ENGINES; ++k) {
        const struct engine *engine = &engines[k];
        tails(engine->run);
        memset(results, 0x55, sizeof results);
        engine->run(samples, results, STRIDE, ROWS);
        if (k == 0)
            memcpy(baseline, results, sizeof results);
        size_t bits = differing_bits(expected);
        size_t delta = differing_bits(baseline);
        printf("%s: %d rows x %d words, differing bits vs oracle %zu, vs scalar %zu\n",
               engine->name, ROWS, OUTPUTS, bits, delta);
        if (bits || delta)
            fail("kernel mismatch");

        for (size_t j = 0; j < OUTPUTS; ++j) {
            size_t i = j * STRIDE + (j == PD ? ROWS - 1 : j);
            int32_t bit = j == PD ? INT32_MIN : INT32_C(1) << j;
            results[i] ^= bit;
            if (differing_bits(expected) != 1)
                fail("undetected single-bit mutation");
            results[i] ^= bit;
            ++flipped;
        }
        for (const struct mutant *m = engine->mutants; m->run; ++m) {
            /* Start at the correct answer so an unwritten slot cannot kill a mutant. */
            memcpy(results, expected, sizeof results);
            m->run(samples, results, STRIDE, ROWS);
            if (differing_bits(expected) == 0) {
                fprintf(stderr, "%s survived on %s\n", m->name, engine->name);
                exit(EXIT_FAILURE);
            }
            ++compiled;
        }
    }
    if (compiled != 17 * ENGINES || flipped != 20 * ENGINES || ENGINES != 3)
        fail("incomplete native mutation coverage");
    printf("Native mutations killed: %zu/%zu source, %zu/%zu single-bit\n",
           compiled, compiled, flipped, flipped);
}

static int compare_ticks(const void *x, const void *y)
{
    clock_t a = *(const clock_t *)x;
    clock_t b = *(const clock_t *)y;
    return (a > b) - (a < b);
}

static void benchmark(void)
{
    clock_t ticks[ENGINES][TRIALS];
    for (size_t k = 0; k < ENGINES; ++k)
        engines[k].run(samples, results, STRIDE, ROWS);
    for (size_t trial = 0; trial < TRIALS; ++trial) {
        for (size_t slot = 0; slot < ENGINES; ++slot) {
            size_t k = (trial + slot) % ENGINES;
            clock_t start = clock();
            for (size_t r = 0; r < REPEATS; ++r)
                engines[k].run(samples, results, STRIDE, ROWS);
            clock_t stop = clock();
            if (start == (clock_t)-1 || stop == (clock_t)-1 || stop <= start)
                fail("invalid CPU time");
            ticks[k][trial] = stop - start;
            if (differing_bits(expected))
                fail("incorrect benchmark output");
        }
    }
    printf("CPU medians, %d trials of %d x %d tables\n", TRIALS, REPEATS, ROWS);
    for (size_t k = 0; k < ENGINES; ++k) {
        qsort(ticks[k], TRIALS, sizeof(clock_t), compare_ticks);
        uint64_t t = (uint64_t)ticks[k][TRIALS/2];
        uint64_t speed = (100 * (uint64_t)ticks[0][TRIALS/2] + t/2) / t;
        uint64_t us = t * 1000000 / (uint64_t)CLOCKS_PER_SEC;
        printf("%s: %" PRIu64 " us, %" PRIu64 ".%02" PRIu64 "x\n",
               engines[k].name, us, speed / 100, speed % 100);
    }
}

int main(int argc, char **argv)
{
    if (!__builtin_cpu_supports("avx2") || !__builtin_cpu_supports("avx512f"))
        fail("verification requires AVX2 and AVX-512F");
    read_fixtures();
    if (argc == 1)
        verify();
    else if (argc == 2 && strcmp(argv[1], "--bench") == 0)
        benchmark();
    else
        fail("expected no argument or --bench");
    return EXIT_SUCCESS;
}
