#define _POSIX_C_SOURCE 200809L
#include "engine.h"

#include <ctype.h>
#include <errno.h>
#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

enum { KINDS = 4, SAMPLES = 5 };
static const int64_t label_limit = INT64_C(1) << 60;
static const char *const labels[KINDS] = { "selection", "norm", "cg-dot", "6j-dot" };
typedef struct {
    Batch groups[TERMS+1];
    size_t count;
} Suite;

typedef struct {
    int kind, terms;
    int64_t x[FIELDS], expected;
} Record;

/* Conversion precedes negation so INT64_MIN has magnitude 2^63. */
static uint64_t magnitude(int64_t x)
{
    return x < 0 ? -(uint64_t)x : (uint64_t)x;
}

static int parse(const char *p, Record *r)
{
    int64_t words[FIELDS+3];
    int n = 0;
    for (;;) {
        while (isspace((unsigned char)*p))
            ++p;
        if (!*p)
            break;
        if (n == FIELDS+3)
            return 0;
        char *end;
        errno = 0;
        intmax_t x = strtoimax(p, &end, 10);
        if (errno || p == end || x < INT64_MIN || x > INT64_MAX ||
            (*end && !isspace((unsigned char)*end)))
            return 0;
        words[n++] = x;
        p = end;
    }
    if (n < 3 || words[0] < 0 || words[0] >= KINDS)
        return 0;
    r->kind = (int)words[0];
    if (!r->kind) {
        if (n != 8 || words[1] < 0 || words[3] < 0 || words[5] < 0 ||
            words[7] < 0 || words[7] > 15)
            return 0;
        r->terms = 0;
        r->expected = words[7];
    } else {
        if (words[1] < 1 || words[1] > TERMS || n != 3 + 2 * words[1])
            return 0;
        r->terms = (int)words[1];
        r->expected = words[2];
        if (r->expected < 0 || (r->kind == 1 && !r->expected)
            || (r->kind == 2 && r->expected))
            return 0;
    }
    for (int i = 0; i < (r->kind ? 2*r->terms : 6); ++i) {
        int64_t x = words[(r->kind ? 3 : 1) + i];
        if (!r->kind && (x < -label_limit || x > label_limit))
            return 0;
        r->x[i] = x;
    }
    /* Bound the sum of absolute products before multiplying. Cancellation
       cannot hide an overflowing intermediate, regardless of term order. */
    uint64_t left = INT64_MAX;
    for (int i = 0; i < 2*r->terms; i += 2) {
        if (r->kind == 1 && (r->x[i] < 0 || r->x[i+1] != 1))
            return 0;
        uint64_t x = magnitude(r->x[i]), y = magnitude(r->x[i+1]);
        if (x && y > left / x)
            return 0;
        left -= x * y;
        if (r->kind == 3 && r->expected > 0 && x && y &&
            ((r->x[i] < 0) != (r->x[i+1] < 0)))
            return 0;
    }
    return 1;
}

static int reserve(int64_t **p, size_t n)
{
    int64_t *v = realloc(*p, n * sizeof(*v));
    if (v)
        *p = v;
    return v != NULL;
}

static int append(Suite *suite, const Record *r)
{
    Batch *b = &suite->groups[r->terms];
    int width = r->kind ? 2*r->terms : 6;
    if (b->capacity == b->n) {
        if (b->n > SIZE_MAX / sizeof(int64_t) / 2)
            return 0;
        size_t cap = b->n ? 2*b->n : 32;
        for (int i = 0; i < width; ++i)
            if (!reserve(&b->col[i], cap))
                return 0;
        if (!reserve(&b->expected, cap) || !reserve(&b->reference, cap)
            || !reserve(&b->out, cap))
            return 0;
        b->capacity = cap;
        b->terms = r->terms;
    }
    for (int i = 0; i < width; ++i) {
        b->col[i][b->n] = r->x[i];
        if (r->terms && (r->x[i] < INT32_MIN || r->x[i] > INT32_MAX))
            b->wide = 1;
    }
    b->expected[b->n++] = r->expected;
    ++suite->count;
    return 1;
}

static void release(Suite *suites)
{
    for (int kind = 0; kind < KINDS; ++kind) {
        for (int t = 0; t <= TERMS; ++t) {
            Batch *b = &suites[kind].groups[t];
            for (int i = 0; i < FIELDS; ++i)
                free(b->col[i]);
            free(b->out);
            free(b->reference);
            free(b->expected);
        }
    }
}

static int read_jobs(FILE *file, Suite *suites)
{
    char line[512];
    size_t row = 1;
    for (;;) {
        int ch;
        size_t n = 0;
        while ((ch = fgetc(file)) != EOF && ch != '\n') {
            if (!ch || n == sizeof(line)-1) {
                fprintf(stderr, "invalid row %zu\n", row);
                return 0;
            }
            line[n++] = (char)ch;
        }
        if (ch == EOF && !n)
            break;
        line[n] = '\0';
        Record job;
        if (!parse(line, &job) || !append(&suites[job.kind], &job)) {
            fprintf(stderr, "cannot load row %zu\n", row);
            return 0;
        }
        ++row;
    }
    for (int k = 0; k < KINDS; ++k) {
        if (!suites[k].count) {
            fprintf(stderr, "missing %s jobs\n", labels[k]);
            return 0;
        }
    }
    return !ferror(file);
}

/* Compare full words, including high halves and the sign bit. */
static size_t first_difference(size_t n, const int64_t *x, const int64_t *y)
{
    for (size_t i = 0; i < n; ++i)
        if (x[i] != y[i])
            return i;
    return n;
}

static int verify(Suite *suites, const Engine *engines, size_t count)
{
    for (int k = 0; k < KINDS; ++k) {
        for (int t = 0; t <= TERMS; ++t) {
            Batch *b = &suites[k].groups[t];
            if (!b->n)
                continue;
            for (size_t e = 0; e < count; ++e) {
                int64_t *dst = e ? b->out : b->reference;
                const int64_t *want = e ? b->reference : b->expected;
                for (size_t i = 0; i < b->n; ++i)
                    dst[i] = ~want[i];
                engines[e].run(b, dst);
                size_t i = first_difference(b->n, dst, want);
                if (i < b->n) {
                    fprintf(stderr, "%s %s terms=%d lane=%zu got=%" PRId64
                            " expected=%" PRId64 "\n",
                            engines[e].name, labels[k], t, i, dst[i], want[i]);
                    return 0;
                }
            }
        }
    }
    return 1;
}

static int mutations(const Engine *engine)
{
    /* Exercise all tails and both halves of a 64-bit result. Mutate one
       input lane at a time, then corrupt a computed output bit. */
    enum { N = 15 };
    int64_t data[FIELDS][N], truth[N], out[N];
    Batch b = {0};
    for (int j = 0; j < FIELDS; ++j)
        b.col[j] = data[j];
    for (int t = 0; t <= TERMS; ++t) {
        b.terms = t;
        for (int i = 0; i < N; ++i) {
            truth[i] = 0;
            if (t == 0) {
                data[0][i] = data[2][i] = label_limit;
                data[1][i] = label_limit;
                data[3][i] = -label_limit;
                data[4][i] = 2;
                data[5][i] = 0;
            } else {
                for (int k = 0; k < 2*t; k += 2) {
                    data[k][i] = k == 0 ? INT32_MIN : i+k;
                    data[k+1][i] = k == 0 ? INT32_MAX : -i-1;
                    truth[i] += data[k][i] * data[k+1][i];
                }
            }
        }
        for (b.n = 1; b.n <= N; ++b.n) {
            engine->run(&b, out);
            if (first_difference(b.n, out, truth) != b.n)
                return 0;
        }
        b.n = N;
        for (size_t i = 0; i < N; ++i) {
            int column = t ? 0 : 5;
            data[column][i] += 1;
            engine->run(&b, out);
            data[column][i] -= 1;
            if (first_difference(N, out, truth) != i)
                return 0;
            engine->run(&b, out);
            out[i] ^= INT64_MIN;
            if (first_difference(N, out, truth) != i)
                return 0;
        }
    }
    return 2*N*(TERMS+1);
}

/* One input corruption per real certificate and backend. Different lanes
   are independent, so corrupt a whole window in a single pass. */
static size_t corrupt_jobs(const Batch *b, const Engine *engines, size_t count)
{
    enum { WINDOW = 127 };
    int64_t fields[FIELDS][WINDOW], out[WINDOW];
    Batch mutant = {.terms = b->terms, .wide = b->wide};
    int width = b->terms ? 2*b->terms : 6;
    for (int j = 0; j < width; ++j)
        mutant.col[j] = fields[j];
    for (size_t base = 0; base < b->n; base += WINDOW) {
        mutant.n = b->n - base < WINDOW ? b->n - base : WINDOW;
        for (int j = 0; j < width; ++j)
            memcpy(fields[j], b->col[j] + base, mutant.n * sizeof(int64_t));
        for (size_t i = 0; i < mutant.n; ++i) {
            if (!b->terms) {
                /* Toggle projection equality. Widened m+n is always safe. */
                int64_t sum = fields[1][i] + fields[3][i];
                fields[5][i] = fields[5][i] == sum ? !sum : sum;
            } else {
                /* Erase one nonzero term. For disjoint support, insert 1.
                   Neither change can cause a partial-sum overflow. */
                int j = 0;
                while (j < width && (!fields[j][i] || !fields[j+1][i]))
                    j += 2;
                if (j == width)
                    fields[0][i] = fields[1][i] = 1;
                else
                    fields[j][i] = 0;
            }
        }
        for (size_t e = 0; e < count; ++e) {
            memcpy(out, b->expected + base, mutant.n * sizeof(int64_t));
            engines[e].run(&mutant, out);
            for (size_t i = 0; i < mutant.n; ++i)
                if (first_difference(1, out+i, b->expected+base+i) != 0)
                    return 0;
        }
    }
    return b->n * count;
}

/* Parse a mixed-width batch. Check both cross terms, two's-complement
   signs, a maximal absolute sum, zero times INT64_MIN and scalar tails. */
static size_t wide_controls(const Engine *engines, size_t count)
{
    const char *const rows[] = {
        "3 2 5 1 1 2 2",
        "3 2 4294967304 4294967297 1 7 1",
        "3 2 4294967304 -1 -4294967297 1 7",
        "3 2 9223372036854775807 2147483648 4294967295 2147483647 1",
        "3 2 9223372036854775807 -2147483648 -4294967295 -2147483647 -1",
        "3 2 9223372036854775807 1 9223372036854775807 -9223372036854775808 0",
        "3 2 9223372036854775807 -9223372036854775807 -1 0 -9223372036854775808",
        "3 2 0 -4294967297 3 12884901891 1"
    };
    Suite probes[KINDS] = {0};
    size_t detected = 0;
    for (int i = 0; i < 15; ++i) {
        Record r;
        if (!parse(rows[i % 8], &r) || !append(&probes[r.kind], &r))
            goto done;
    }
    Batch *b = &probes[3].groups[2];
    if (b->wide && verify(probes, engines, count))
        detected = corrupt_jobs(b, engines, count);
done:
    release(probes);
    return detected;
}

static int test(const Suite *suites, const Engine *engines, size_t count)
{
    const char *const bad[] = {
        "", "0 2 0 -1 1 1 1 0", "0 2 0 2 0 0 0 16", "4 1 1 1 1",
        "1 0 0", "1 9 1 1 1", "3 1 1 1", "2 1 1 1 1 1", "2 1 0 0x1 0",
        "0 1152921504606846977 0 1 1 1 1 0",
        "0 1 -1152921504606846977 1 1 1 1 0",
        "1 1 9223372036854775808 1 1", "2 1 0 -9223372036854775809 0",
        "2 1 0 1 -9223372036854775808", "2 1 0 -9223372036854775808 -1",
        "2 1 0 -9223372036854775808 -9223372036854775808",
        "2 2 0 9223372036854775807 1 1 1",
        "2 2 0 4294967296 1073741824 -4294967296 1073741824",
        "2 1 1 1 1", "1 1 0 0 1", "1 1 2 1 2", "1 2 1 -1 1 2 1",
        "3 1 -1 -1 1", "3 2 1 -1 1 2 1",
        "2 2 0 -2147483648 -2147483648 -2147483648 -2147483648"
    };
    Record record;
    size_t detected = sizeof(bad)/sizeof(bad[0]);
    for (size_t i = 0; i < detected; ++i)
        if (parse(bad[i], &record))
            return 0;
    size_t wide = wide_controls(engines, count);
    if (!wide)
        return 0;
    detected += wide;
    for (size_t e = 0; e < count; ++e) {
        int n = mutations(&engines[e]);
        if (!n)
            return 0;
        detected += (size_t)n;
    }
    size_t real = 0;
    for (int k = 0; k < KINDS; ++k) {
        for (int t = 0; t <= TERMS; ++t) {
            const Batch *b = &suites[k].groups[t];
            if (b->n) {
                size_t n = corrupt_jobs(b, engines, count);
                if (!n)
                    return 0;
                real += n;
            }
        }
    }
    printf("native mutations=%zu detected (job faults=%zu, controls=%zu)\n",
           real + detected, real, detected);
    return 1;
}

static double now(void)
{
    struct timespec ts;
    if (clock_gettime(CLOCK_MONOTONIC, &ts) != 0) {
        perror("clock_gettime");
        exit(EXIT_FAILURE);
    }
    return (double)ts.tv_sec + (double)ts.tv_nsec * 1e-9;
}

static double bench(const Suite *suite, const Engine *engine)
{
    const size_t reps = 1 + 5000000/suite->count;
    double times[SAMPLES];
    for (int t = 0; t <= TERMS; ++t) {
        const Batch *b = &suite->groups[t];
        if (b->n)
            engine->run(b, b->out);
    }
    for (int s = 0; s < SAMPLES; ++s) {
        double start = now();
        for (size_t r = 0; r < reps; ++r) {
            for (int t = 0; t <= TERMS; ++t) {
                const Batch *b = &suite->groups[t];
                if (b->n)
                    engine->run(b, b->out);
            }
        }
        double elapsed = now() - start;
        for (int t = 0; t <= TERMS; ++t) {
            const Batch *b = &suite->groups[t];
            if (first_difference(b->n, b->out, b->expected) != b->n)
                return -1;
        }
        int j = s;
        while (j && times[j-1] > elapsed) {
            times[j] = times[j-1];
            --j;
        }
        times[j] = elapsed;
    }
    return times[SAMPLES/2] * 1e9 / ((double)reps * (double)suite->count);
}

static int run(FILE *file, int benchmark)
{
    Suite suites[KINDS] = {0};
    Engine engines[3];
    size_t count = dispatch(engines);
    int ok = 0;
    if (!read_jobs(file, suites) || !verify(suites, engines, count))
        goto done;
    if (!test(suites, engines, count)) {
        fputs("native fault test failed\n", stderr);
        goto done;
    }
    printf("native dispatch=%s tested=", engines[count-1].name);
    for (size_t e = 0; e < count; ++e)
        printf("%s%s", e ? "," : "", engines[e].name);
    for (int k = 0; k < KINDS; ++k)
        printf(" %s=%zu", labels[k], suites[k].count);
    puts(" differing_bits=0");
    if (benchmark) {
        for (int k = 0; k < KINDS; ++k) {
            double baseline = 0;
            printf("%s ns/job", labels[k]);
            for (size_t e = 0; e < count; ++e) {
                double time = bench(&suites[k], &engines[e]);
                if (time <= 0)
                    goto done;
                if (!e)
                    baseline = time;
                printf(" %s=%.3f (%.2fx)", engines[e].name, time, baseline/time);
            }
            putchar('\n');
        }
    }
    ok = 1;
done:
    release(suites);
    return ok;
}

int main(int argc, char **argv)
{
    if (argc < 2 || argc > 3 || (argc == 3 && strcmp(argv[2], "--bench"))) {
        fprintf(stderr, "usage: %s JOBS [--bench]\n", argv[0]);
        return EXIT_FAILURE;
    }
    FILE *file = fopen(argv[1], "rb");
    if (!file) {
        perror(argv[1]);
        return EXIT_FAILURE;
    }
    int ok = run(file, argc == 3);
    return fclose(file) == 0 && ok ? EXIT_SUCCESS : EXIT_FAILURE;
}
