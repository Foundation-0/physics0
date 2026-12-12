#define _POSIX_C_SOURCE 200809L
#include <ctype.h>
#include <errno.h>
#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#include "engine.h"

static Samples samples;
static Results expected, actual;
enum { FIELDS = INPUTS + OUTPUTS };

static int valid(const int64_t row[FIELDS])
{
    static const int64_t limits[FIELDS][2] = {
        {1, 32}, {1, 256}, {0, 1},
        {0, 3000000}, {1, 100000}, {0, 3000000}, {1, 100000},
        {0, 3000000}, {1, 100000}, {1, 256}, {1, 256},
        {0, 3000000}, {1, 100000}, {-8, 8}, {-8, 8},
        {-1, 1}, {-1, 1}, {0, 1}, {0, 1}, {-1, 1}, {-1, 1}, {0, 1}, {0, 1}
    };
    for (size_t c = 0; c < FIELDS; ++c)
        if (row[c] < limits[c][0] || row[c] > limits[c][1])
            return 0;
    return row[EM] > 2*row[M] && row[OBS] > 2*row[M];
}

static void append(size_t i, const int64_t row[FIELDS])
{
    for (size_t c = 0; c < INPUTS; ++c)
        samples.a[c][i] = row[c];
    for (size_t c = 0; c < OUTPUTS; ++c)
        expected.a[c][i] = row[INPUTS + c];
}

static int parse(char *p, int64_t row[FIELDS])
{
    for (size_t c = 0; c < FIELDS; ++c) {
        char *end;
        errno = 0;
        const intmax_t value = strtoimax(p, &end, 10);
        if (end == p || errno || value < INT64_MIN || value > INT64_MAX ||
            (*end && !isspace((unsigned char)*end)))
            return 0;
        row[c] = value;
        p = end;
    }
    while (isspace((unsigned char)*p))
        ++p;
    return !*p && valid(row);
}

static size_t load(FILE *f)
{
    char line[512];
    int64_t row[FIELDS];
    size_t n = 0;
    for (;;) {
        int ch;
        size_t used = 0;
        while ((ch = fgetc(f)) != EOF && ch != '\n') {
            if (ch == 0 || used == sizeof line - 1)
                goto invalid;
            line[used++] = (char)ch;
        }
        if (!used && ch == EOF)
            break;
        line[used] = '\0';
        if (n == CAPACITY || !parse(line, row))
            goto invalid;
        append(n++, row);
    }
    if (!ferror(f) && n)
        return n;
invalid:
    fprintf(stderr, "invalid batch at row %zu\n", n + 1);
    return 0;
}

/* Full-width comparison against the independent integer answers. */
static size_t differing_bits(size_t n, const char *name)
{
    size_t count = 0;
    for (size_t c = 0; c < OUTPUTS; ++c) {
        for (size_t i = 0; i < n; ++i) {
            uint64_t bits = (uint64_t)actual.a[c][i] ^ (uint64_t)expected.a[c][i];
            if (bits && name && !count)
                fprintf(stderr, "%s row %zu output %zu xor %016" PRIx64 "\n",
                        name, i + 1, c + 1, bits);
            while (bits) {
                bits &= bits - 1;
                ++count;
            }
        }
    }
    return count;
}

static int verify(Engine e, size_t n, int report)
{
    /* Poison every result and the first eight slots beyond the tail. */
    for (size_t c = 0; c < OUTPUTS; ++c)
        for (size_t i = 0; i < n + 8; ++i)
            actual.a[c][i] = INT64_MAX;
    e.run(&samples, &actual, n);
    for (size_t c = 0; c < OUTPUTS; ++c)
        for (size_t i = n; i < n + 8; ++i)
            if (actual.a[c][i] != INT64_MAX)
                return 0;
    const size_t errors = differing_bits(n, e.name);
    if (report)
        printf("%s differing_bits=%zu input_mutations=%d bit_faults=%d\n",
               e.name, errors, INPUTS, OUTPUTS * 8 * 64);
    return !errors;
}

/* Change one field at a time on an ISCO, critical-impact, static-clock row.
   Each mutation must invalidate the original answers. */
static int fault_tests(Engine e)
{
    const int64_t base[FIELDS] = {
        2, 12, 1, 48, 1, 8, 9, 108, 1, 8, 12, 4, 3, 0, 1,
        0, 0, 1, 1, 0, -1, 1, 1
    };
    const int64_t wide[FIELDS] = {
        32, 256, 1, 3000000, 100000, 3000000, 100000, 3000000, 100000,
        256, 256, 3000000, 100000, -8, 8, 1, -1, 0, 0, 1, -1, 0, 0
    };
    for (size_t i = 0; i < 16; ++i)
        append(i, i % 2 ? wide : base);
    for (size_t n = 0; n <= 16; ++n)
        if (!verify(e, n, 0))
            return 0;
    for (size_t c = 0; c < INPUTS; ++c) {
        int64_t row[FIELDS];
        memcpy(row, base, sizeof row);
        row[c] += c == K ? -1 : 1;
        if (!valid(row))
            return 0;
        append(0, row);
        e.run(&samples, &actual, 16);
        if (!differing_bits(16, NULL))
            return 0;
    }
    append(0, base);
    if (!verify(e, 16, 0))
        return 0;
    /* Every single-bit output fault on eight consecutive lanes. */
    for (size_t c = 0; c < OUTPUTS; ++c) {
        for (size_t i = 0; i < 8; ++i) {
            for (int b = 0; b < 64; ++b) {
                const int64_t bit = b == 63 ? INT64_MIN : INT64_C(1) << b;
                actual.a[c][i] ^= bit;
                if (differing_bits(8, NULL) != 1)
                    return 0;
                actual.a[c][i] ^= bit;
            }
        }
    }
    return 1;
}

static double now(void)
{
    struct timespec t;
    if (clock_gettime(CLOCK_MONOTONIC, &t)) {
        perror("clock_gettime");
        exit(EXIT_FAILURE);
    }
    return (double)t.tv_sec + (double)t.tv_nsec * 1e-9;
}

static int compare_time(const void *a, const void *b)
{
    const double x = *(const double *)a, y = *(const double *)b;
    return (x > y) - (x < y);
}

static int benchmark(const Engine *engine, size_t count, size_t n)
{
    enum { ROUNDS = 9 };
    double ns[MAX_ENGINES][ROUNDS];
    const size_t repeats = (1000000 + n - 1) / n;
    for (size_t round = 0; round < ROUNDS; ++round) {
        for (size_t k = 0; k < count; ++k) {
            const size_t id = (k + round) % count;
            const Engine e = engine[id];
            e.run(&samples, &actual, n);
            const double start = now();
            for (size_t j = 0; j < repeats; ++j)
                e.run(&samples, &actual, n);
            const double elapsed = now() - start;
            if (elapsed <= 0 || differing_bits(n, e.name))
                return 0;
            ns[id][round] = elapsed * 1e9 / (double)(n * repeats);
        }
    }
    printf("benchmark rounds=%d rows_per_round=%zu\n", ROUNDS, n * repeats);
    for (size_t id = 0; id < count; ++id) {
        qsort(ns[id], ROUNDS, sizeof(double), compare_time);
        const double median = ns[id][ROUNDS / 2];
        printf("%s median_ns_per_row=%.3f speedup=%.3fx\n", engine[id].name,
               median, ns[0][ROUNDS / 2] / median);
    }
    return 1;
}

int main(int argc, char **argv)
{
    if (argc < 2 || argc > 3 || (argc == 3 && strcmp(argv[2], "--bench"))) {
        fprintf(stderr, "usage: %s BATCH [--bench]\n", argv[0]);
        return EXIT_FAILURE;
    }

    Engine engine[MAX_ENGINES];
    size_t count;
    const Engine selected = dispatch(engine, &count);
    for (size_t id = 0; id < count; ++id) {
        if (!fault_tests(engine[id])) {
            fprintf(stderr, "%s failed fault or tail tests\n", engine[id].name);
            return EXIT_FAILURE;
        }
    }
    FILE *f = fopen(argv[1], "r");
    if (!f) {
        perror("batch");
        return EXIT_FAILURE;
    }
    const size_t n = load(f);
    if (fclose(f) || !n)
        return EXIT_FAILURE;
    printf("native rows=%zu outputs=%d dispatch=%s\n", n, OUTPUTS, selected.name);
    if (!verify(selected, n, 1))
        return EXIT_FAILURE;
    for (size_t id = 0; id < count; ++id) {
        if (engine[id].run != selected.run && !verify(engine[id], n, 1))
            return EXIT_FAILURE;
    }
    if (argc == 3 && !benchmark(engine, count, n))
        return EXIT_FAILURE;
    return EXIT_SUCCESS;
}
