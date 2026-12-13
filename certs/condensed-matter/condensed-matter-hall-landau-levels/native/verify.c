#define _POSIX_C_SOURCE 200809L
#include "kernels.h"

#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

enum { GAPS = 5004, HALLS = 12408, LIMIT = 1000000, SAMPLES = 7 };

static Engine engines[MAX_ENGINES];
static size_t available;

static void fail(const char *reason, size_t row)
{
    fprintf(stderr, "native verification failed at row %zu (%s)\n", row + 1, reason);
    exit(EXIT_FAILURE);
}

/* Accept exactly the canonical JSONL representation. Check the bound
   after every digit so even an excessively long number cannot overflow. */
static bool parse(const char *p, const char *keys, int64_t *values)
{
    if (*p++ != '{')
        return false;
    for (size_t j = 0; keys[j]; ++j) {
        if ((j && *p++ != ',') || *p++ != '"' || *p++ != keys[j] ||
            *p++ != '"' || *p++ != ':')
            return false;
        bool negative = *p == '-';
        p += negative;
        if (*p < '0' || *p > '9' || (*p == '0' && (negative || (p[1] >= '0' && p[1] <= '9'))))
            return false;
        int64_t limit = keys[j] == 'D' ? 2 * (int64_t)LIMIT * LIMIT : LIMIT;
        int64_t value = 0;
        do {
            value = value * 10 + (*p++ - '0');
            if (value > limit)
                return false;
        } while (*p >= '0' && *p <= '9');
        values[j] = negative ? -value : value;
    }
    return strcmp(p, "}\n") == 0;
}

static void read_rows(Table *a, const char *file, const char *keys, size_t n)
{
    FILE *in = fopen(file, "rb");
    if (!in) {
        perror(file);
        exit(EXIT_FAILURE);
    }
    for (size_t i = 0; i < n; ++i) {
        char line[160];
        int64_t values[COLUMNS];
        if (!fgets(line, sizeof line, in) || !parse(line, keys, values))
            fail(file, i);
        for (size_t j = 0; keys[j]; ++j)
            a->col[j][i] = values[j];
    }
    if (fgetc(in) != EOF || ferror(in) || fclose(in) != 0)
        fail(file, n);
}

static int64_t gcd(int64_t a, int64_t b)
{
    while (b != 0) {
        int64_t rem = a % b;
        a = b;
        b = rem;
    }
    return a;
}

static void load_gaps(Table *a)
{
    read_rows(a, "data/gaps.jsonl", "pqrst", GAPS);
    size_t n = 0;
    for (int q = 2; q <= 29; ++q) {
        for (int p = 1; p < q; ++p) {
            if (gcd(q,p) != 1)
                continue;
            size_t begin = n;
            for (int r = 1; r < q; ++r) {
                if (r * 2 == q)
                    continue;
                if (n >= GAPS || a->col[P][n] != p || a->col[Q][n] != q || a->col[R][n] != r)
                    fail("gap coverage", n);
                ++n;
            }
            for (size_t j = 0; j < n - begin; ++j)
                a->col[MIRROR][begin+j] = a->col[T][n-1-j];
        }
    }
    if (n != GAPS)
        fail("gap count", n);
}

/* Test membership without constructing the expected list. */
static bool hall_input(int64_t u, int64_t v, int64_t h)
{
    int64_t k = v < 0 ? -v : v;
    if (u < 0 || h < 1 || (u == 0 && k == 0))
        return false;
    if (u <= 24 && k <= 32 && h <= 9 && gcd(gcd(u,k),h) == 1)
        return true;
    if (u == 0 && k <= 8) {
        for (int m = 1; m <= 4; ++m)
            if (h - 2*m*k == 1 || h - 2*m*k == -1)
                return true;
    }
    if (u == 1 && h >= 10 && (k == h || k == 0)) {
        while (h % 10 == 0)
            h /= 10;
        return h == 1;
    }
    return u == LIMIT && v == 1-LIMIT && h == 1;
}

static void load_hall(Table *a)
{
    read_rows(a, "data/hall.jsonl", "uvhxyD", HALLS);
    for (size_t i = 0; i < HALLS; ++i) {
        int64_t u = a->col[U][i], v = a->col[V][i], h = a->col[H][i];
        if (!hall_input(u,v,h))
            fail("Hall domain", i);
        if (i > 0 && (u < a->col[U][i-1] ||
            (u == a->col[U][i-1] && (v < a->col[V][i-1] ||
            (v == a->col[V][i-1] && h <= a->col[H][i-1])))))
            fail("Hall order or duplicate", i);
    }
}

static Kernel select_kernel(size_t index, bool hall)
{
    return hall ? engines[index].hall : engines[index].gaps;
}

/* Compare every bit to the expected verdict, including the scalar path.
   Two sentinels catch writes across either boundary, even at length zero. */
static void compare(const Table *a, size_t n, bool hall, size_t bad)
{
    static uint64_t out[HALLS+2];
    for (size_t j = 0; j < available; ++j) {
        memset(out, 0x5a, (n+2)*sizeof *out);
        select_kernel(j,hall)(a,n,out+1);
        if (out[0] != UINT64_C(0x5a5a5a5a5a5a5a5a) || out[n+1] != out[0])
            fail("mask guard", n);
        for (size_t i = 0; i < n; ++i) {
            uint64_t expected = i == bad ? 0 : UINT64_MAX;
            if ((out[i+1] ^ expected) != 0)
                fail(engines[j].name, i);
        }
    }
}

/* Mutate every field individually. All neighboring rows must still pass.
   q=1 and h=0 force failures even if s or u vanishes. */
static size_t mutate(Table *a, size_t n, bool hall)
{
    size_t count = 0;
    for (size_t base = 0; base < n; base += 8) {
        Table block;
        size_t len = n - base < 8 ? n - base : 8;
        for (size_t j = 0; j < COLUMNS; ++j)
            block.col[j] = a->col[j] + base;
        for (size_t i = 0; i < len; ++i) {
            for (size_t j = 0; j < COLUMNS; ++j) {
                int64_t old = block.col[j][i];
                int64_t changed = old + (old >= LIMIT ? -1 : 1);
                if (hall && j == H)
                    changed = 0;
                if (!hall && j == Q)
                    changed = 1;
                block.col[j][i] = changed;
                compare(&block,len,hall,i);
                block.col[j][i] = old;
                ++count;
            }
        }
    }
    return count;
}

static size_t boundaries(bool hall)
{
    /* The first two gap rows obey the equation at opposite forbidden
       endpoints. Some Hall defects disappear under 32-bit wrapping. */
    static const int64_t gaps[][COLUMNS] = {
        {1,2,1,0,1,-1}, {1,2,1,1,-1,1}, {1,3,1,-1,4,-4}, {1,3,1,1,-2,2}
    };
    static const int64_t tensors[][COLUMNS] = {
        {0,0,1,0,0,0}, {1,0,1,2,0,2}, {1,0,1,2,0,1}, {1,0,1,1,1,1},
        {65536,0,1,0,0,INT64_C(4294967296)}, {65536,0,1,65536,65536,INT64_C(4294967296)}
    };
    const int64_t (*faults)[COLUMNS] = hall ? tensors : gaps;
    size_t cases = hall ? sizeof tensors / sizeof *tensors : sizeof gaps / sizeof *gaps;
    const int64_t good_hall[COLUMNS] = {65536,0,1,65536,0,INT64_C(4294967296)};
    const int64_t good_gap[COLUMNS] = {1,3,1,0,1,-1};
    const int64_t *good = hall ? good_hall : good_gap;
    int64_t storage[COLUMNS][18];
    Table test;
    for (size_t j = 0; j < COLUMNS; ++j) {
        test.col[j] = storage[j]+1;
        for (size_t i = 0; i < 17; ++i)
            test.col[j][i] = good[j];
    }
    size_t count = 0;
    for (size_t n = 0; n <= 17; ++n) {
        compare(&test,n,hall,n);
        for (size_t k = 0; k < cases; ++k) {
            for (size_t i = 0; i < n; ++i) {
                for (size_t j = 0; j < COLUMNS; ++j)
                    test.col[j][i] = faults[k][j];
                compare(&test,n,hall,i);
                for (size_t j = 0; j < COLUMNS; ++j)
                    test.col[j][i] = good[j];
                ++count;
            }
        }
    }
    return count;
}

static void parser_tests(void)
{
    static const char *const invalid[] = {
        "{\"u\":1000001}\n", "{\"u\":-1000001}\n", "{\"u\":987654321012345678901}\n",
        "{\"u\":-0}\n", "{\"u\":01}\n", "{\"u\":+3}\n", "{\"u\":2.5}\n",
        "{\"u\":true}\n", "{\"u\":0,\"u\":1}\n", "{\"u\":3}", "{\"U\":0}\n"
    };
    int64_t value;
    for (size_t i = 0; i < sizeof invalid / sizeof *invalid; ++i)
        if (parse(invalid[i], "u", &value))
            fail("malformed input accepted", i);
    if (parse("{\"D\":2000000000001}\n", "D", &value))
        fail("oversized determinant accepted", 0);
}

static double now(void)
{
    struct timespec t;
    if (clock_gettime(CLOCK_MONOTONIC, &t) != 0)
        fail("clock", 0);
    return (double)t.tv_sec + 1e-9 * (double)t.tv_nsec;
}

static int order(const void *left, const void *right)
{
    double x = *(const double *)left, y = *(const double *)right;
    return (x > y) - (x < y);
}

static void benchmark(const Table *a, size_t n, bool hall)
{
    static uint64_t result[HALLS];
    double times[MAX_ENGINES][SAMPLES];
    size_t repeats = 4000000 / n + 1;
    for (size_t k = 0; k < SAMPLES; ++k) {
        for (size_t z = 0; z < available; ++z) {
            size_t j = (z+k) % available;
            Kernel run = select_kernel(j,hall);
            run(a,n,result);
            double start = now();
            for (size_t i = 0; i < repeats; ++i)
                run(a,n,result);
            times[j][k] = (now() - start) * 1e9 / (double)(repeats*n);
            if (times[j][k] <= 0)
                fail("nonpositive time", j);
            for (size_t i = 0; i < n; ++i)
                if (result[i] != UINT64_MAX)
                    fail("benchmark result", i);
        }
    }
    for (size_t j = 0; j < available; ++j) {
        qsort(times[j], SAMPLES, sizeof(double), order);
        printf("bench %s %s %.3f ns/row speedup=%.3fx\n",
               hall ? "hall" : "gaps", engines[j].name, times[j][SAMPLES/2],
               times[0][SAMPLES/2] / times[j][SAMPLES/2]);
    }
}

static void verify(bool hall, bool bench)
{
    static int64_t backing[COLUMNS][HALLS];
    Table a;
    for (size_t j = 0; j < COLUMNS; ++j)
        a.col[j] = backing[j];
    size_t n = hall ? HALLS : GAPS;
    if (hall)
        load_hall(&a);
    else
        load_gaps(&a);
    compare(&a,n,hall,n);
    size_t mutations = mutate(&a,n,hall);
    size_t edges = boundaries(hall);
    compare(&a,n,hall,n);
    printf("native %s rows=%zu field_faults=%zu edge_faults=%zu differing_bits=0\n",
           hall ? "hall" : "gaps", n, mutations, edges);
    if (bench)
        benchmark(&a,n,hall);
}

int main(int argc, char **argv)
{
    if (argc > 2 || (argc == 2 && strcmp(argv[1], "--bench") != 0)) {
        fputs("usage: verify [--bench]\n", stderr);
        return EXIT_FAILURE;
    }
    available = detect_engines(engines);
    printf("native engines");
    for (size_t i = 0; i < available; ++i)
        printf(" %s", engines[i].name);
    printf(" (dispatch=%s)\n", engines[available-1].name);
    parser_tests();
    verify(false, argc == 2);
    verify(true, argc == 2);
    return EXIT_SUCCESS;
}
