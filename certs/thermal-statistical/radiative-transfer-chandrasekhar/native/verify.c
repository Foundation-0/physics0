#define _POSIX_C_SOURCE 200809L
#include "engine.h"

#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define CHECK(test) do { if (!(test)) { \
    fprintf(stderr, "failed at line %d: %s\n", __LINE__, #test); \
    exit(EXIT_FAILURE); \
} } while (0)

enum { SIZES = MAX_N - MIN_N + 1 };
_Alignas(64) static Slab slab;
_Alignas(64) static Box boxes[SIZES];
_Alignas(64) static Faces faces, reference_faces;
_Alignas(64) static Balance balance, reference_balance[SIZES];

static void generate(void)
{
    for (int b = 0; b < LANES; ++b) {
        int m = 1 + b % 5;
        slab.m[b] = m;
        slab.incident[b] = 1 + 73*b % 100;
        for (int i = 0; i < CELLS; ++i) {
            int t = 1 + (b*7 + i*5 + b/11) % 12;
            int s = (b*37 + i*29 + b/5) % 101;
            if (b % 4 != 3) {
                s = 0;
                if (i == 0)
                    t = 2*m + b % 4 - 1;
            }
            slab.t[i][b] = t;
            slab.source[i][b] = s;
        }
    }
    /* Exercise the last widening multiply with a face above INT32_MAX. */
    slab.m[3] = 5;
    slab.incident[3] = 100;
    for (int i = 0; i < CELLS; ++i) {
        slab.t[i][3] = 12;
        slab.source[i][3] = 100;
    }

    for (int n = MIN_N; n <= MAX_N; ++n) {
        Box *x = &boxes[n - MIN_N];
        for (int b = 0; b < LANES; ++b) {
            for (int i = 0; i < n; ++i) {
                x->j[i][b] = 1000000 + (b*3 + i*7 + n) % 10;
                x->r[i][b] = i == 0 ? 0 : i == 1 ? 99999 : (b*19 + i*23) % 67;
                int area = 0;
                for (int j = 0; j < n; ++j) {
                    int g = i == j ? (b + i) % 31 :
                        1 + (b*17 + (i+j)*7 + i*j*5 + b/13) % 31;
                    x->g[i][j][b] = b == 1 ? 31 : g;
                    area += (int)x->g[i][j][b];
                }
                x->area[i][b] = area;
            }
            /* Manufacture Eb from J; no floating-point linear solve. */
            for (int i = 0; i < n; ++i) {
                int64_t rhs = (1 + x->r[i][b])*x->area[i][b]*x->j[i][b];
                for (int j = 0; j < n; ++j)
                    rhs -= x->r[i][b]*x->g[i][j][b]*x->j[j][b];
                x->eb[i][b] = rhs;
            }
        }
    }
}

static int valid_slab(int b)
{
    if (slab.m[b] < 1 || slab.m[b] > 5 ||
        slab.incident[b] < 1 || slab.incident[b] > 100)
        return 0;
    for (int i = 0; i < CELLS; ++i)
        if (slab.t[i][b] < 1 || slab.t[i][b] > 12 ||
            slab.source[i][b] < 0 || slab.source[i][b] > 100)
            return 0;
    return 1;
}

/* Independent local balances after clearing denominators. The DD centre
   value is the face average. Step uses the outgoing face as centre value. */
static int valid_faces(const Faces *f, int b)
{
    int64_t m = slab.m[b], x = slab.incident[b], y = x, p = 1, q = 1;
    int64_t bound = 200;
    for (int i = 0; i < CELLS; ++i) {
        int64_t t = slab.t[i][b], s = slab.source[i][b];
        int64_t u = f->dd[i][b], v = f->step[i][b];
        p *= 2*m + t;
        q *= m + t;
        bound *= 22;
        if (p != f->dden[i][b] || q != f->sden[i][b] ||
            u < -bound || u > bound || v <= 0 || v > 100*q ||
            f->negative[i][b] != (u < 0))
            return 0;
        int64_t old_dd = x*(2*m + t), old_step = y*(m + t);
        if (2*m*(u - old_dd) + t*(old_dd + u - 2*s*p) != 0 ||
            m*(v - old_step) + t*(v - s*q) != 0)
            return 0;
        if (s == 0 && x > 0 && ((u < 0) != (t > 2*m) || (u == 0) != (t == 2*m)))
            return 0;
        x = u;
        y = v;
    }
    return 1;
}

static int valid_box(const Box *x, int n, int b)
{
    for (int i = 0; i < n; ++i) {
        int64_t sum = 0;
        for (int j = 0; j < n; ++j) {
            int64_t g = x->g[i][j][b];
            if (g < 0 || g > 31 || g != x->g[j][i][b])
                return 0;
            sum += g;
        }
        if (sum < 1 || sum != x->area[i][b] ||
            x->r[i][b] < 0 || x->r[i][b] > 99999 ||
            x->j[i][b] < 1000000 || x->j[i][b] > 1100000 ||
            x->eb[i][b] < 0 || x->eb[i][b] > 472000000)
            return 0;
    }
    return 1;
}

/* Reconstruct pairwise exchange first, independently of the dot products. */
static int valid_balance(const Box *x, const Balance *y, int n, int b)
{
    int64_t sum = 0;
    for (int i = 0; i < n; ++i) {
        int64_t q = 0;
        for (int j = 0; j < n; ++j)
            q += x->g[i][j][b] * (x->j[i][b] - x->j[j][b]);
        int64_t res = x->area[i][b]*x->j[i][b] - x->eb[i][b] + x->r[i][b]*q;
        if (y->q[i][b] != q || y->residual[i][b] != res || res != 0)
            return 0;
        sum += q;
    }
    return sum == 0 && y->net[b] == sum;
}

static int mutate_slab(const Engine *e, int b)
{
    int k = CELLS - 1;
    int64_t *fields[] = { &faces.dd[k][b], &faces.dden[k][b], &faces.step[k][b],
                          &faces.sden[k][b], &faces.negative[k][b] };
    int count = 0;
    for (size_t i = 0; i < sizeof fields / sizeof *fields; ++i) {
        *fields[i] ^= 1;
        CHECK(!valid_faces(&faces, b));
        *fields[i] ^= 1;
        ++count;
    }
    int64_t saved = slab.t[0][b];
    slab.t[0][b] = 0;
    CHECK(!valid_slab(b));
    slab.t[0][b] = saved;
    ++count;

    /* Flip the first coefficient across the DD sign boundary. */
    int64_t old_source = slab.source[0][b];
    slab.source[0][b] = 0;
    slab.t[0][b] = 2*slab.m[b] + (faces.negative[0][b] ? -1 : 1);
    CHECK(valid_slab(b) && !valid_faces(&faces, b));
    e->sweep(&slab, &faces);
    CHECK(valid_faces(&faces, b));
    CHECK(faces.negative[0][b] != reference_faces.negative[0][b]);
    slab.t[0][b] = saved;
    slab.source[0][b] = old_source;
    e->sweep(&slab, &faces);
    CHECK(memcmp(&faces, &reference_faces, sizeof faces) == 0);
    return count + 1;
}

static int mutate_box(const Engine *e, Box *x, int n, int b)
{
    int64_t *fields[] = { &balance.q[0][b], &balance.residual[1][b], &balance.net[b] };
    int count = 0;
    for (size_t i = 0; i < sizeof fields / sizeof *fields; ++i) {
        *fields[i] ^= 1;
        CHECK(!valid_balance(x, &balance, n, b));
        *fields[i] ^= 1;
        ++count;
    }

    ++x->area[0][b];
    CHECK(!valid_box(x, n, b));
    --x->area[0][b];
    ++count;

    ++x->eb[1][b];
    CHECK(valid_box(x, n, b));
    e->balance(x, &balance, n);
    CHECK(!valid_balance(x, &balance, n, b));
    CHECK(balance.residual[1][b] == -1 && balance.net[b] == 0);
    --x->eb[1][b];
    ++count;

    /* Test the high bits of the matrix product. The unperturbed inputs
       span 1000000..1000009. Even here A*J <= 248*1100000 < 2^31. */
    int64_t saved = x->j[1][b];
    x->j[1][b] = 1100000;
    CHECK(valid_box(x, n, b));
    e->balance(x, &balance, n);
    int64_t off_diag = x->area[1][b] - x->g[1][1][b];
    int64_t expected = (1100000 - saved)*(x->area[1][b] + x->r[1][b]*off_diag);
    CHECK(expected > INT32_MAX && balance.residual[1][b] == expected);
    CHECK(balance.net[b] == 0 && !valid_balance(x, &balance, n, b));
    x->j[1][b] = saved;
    ++count;

    /* Move one unit to the diagonal on a black row. Row sums and the
       radiosity equation survive. Only reciprocity and net balance fail. */
    ++x->g[0][0][b];
    --x->g[0][1][b];
    CHECK(!valid_box(x, n, b));
    e->balance(x, &balance, n);
    CHECK(!valid_balance(x, &balance, n, b));
    CHECK(balance.residual[0][b] == 0 && balance.net[b] != 0);
    CHECK(balance.net[b] == x->j[1][b] - x->j[0][b]);
    --x->g[0][0][b];
    ++x->g[0][1][b];
    e->balance(x, &balance, n);
    CHECK(valid_balance(x, &balance, n, b));
    return count + 1;
}

static void verify(const Engine *e, int first, int quiet)
{
    memset(&faces, 0xa5, sizeof faces);
    e->sweep(&slab, &faces);
    int negatives = 0;
    for (int b = 0; b < LANES; ++b) {
        CHECK(valid_faces(&faces, b));
        for (int i = 0; i < CELLS; ++i)
            negatives += (int)faces.negative[i][b];
    }
    CHECK(negatives > 0 && faces.dd[CELLS - 1][3] > INT32_MAX);
    if (first)
        reference_faces = faces;
    CHECK(memcmp(&faces, &reference_faces, sizeof faces) == 0);
    int mutations = mutate_slab(e, 7);
    mutations += mutate_slab(e, LANES - 1);
    for (int k = 0; k < SIZES; ++k) {
        int n = k + MIN_N;
        Box *x = &boxes[k];
        memset(&balance, 0xa5, sizeof balance);
        e->balance(x, &balance, n);
        for (int b = 0; b < LANES; ++b)
            CHECK(valid_balance(x, &balance, n, b));
        if (first)
            reference_balance[k] = balance;
        CHECK(memcmp(&balance, &reference_balance[k], sizeof balance) == 0);
        mutations += mutate_box(e, x, n, 7);
        mutations += mutate_box(e, x, n, LANES - 1);
        CHECK(memcmp(&balance, &reference_balance[k], sizeof balance) == 0);
    }
    if (!quiet)
        printf("%s slabs=%d cells=%d dd_negative=%d step_positive=%d "
               "boxes=%d mutations_rejected=%d differing_bits=0\n",
               e->name, LANES, LANES*CELLS, negatives, LANES*CELLS,
               LANES*SIZES, mutations);
}

static void column(Batch *v, int n, int b)
{
    putchar('[');
    for (int i = 0; i < n; ++i)
        printf("%s%" PRId64, i ? "," : "", v[i][b]);
    putchar(']');
}

static void ratios(Batch *num, Batch *den, int b)
{
    putchar('[');
    for (int i = 0; i < CELLS; ++i)
        printf("%s[%" PRId64 ",%" PRId64 "]", i ? "," : "", num[i][b], den[i][b]);
    putchar(']');
}

static void dump(void)
{
    for (int b = 0; b < LANES; ++b) {
        printf("{\"kind\":\"slab\",\"m\":%" PRId64 ",\"in\":%" PRId64 ",\"t\":",
               slab.m[b], slab.incident[b]);
        column(slab.t, CELLS, b);
        printf(",\"s\":");
        column(slab.source, CELLS, b);
        printf(",\"dd\":");
        ratios(faces.dd, faces.dden, b);
        printf(",\"step\":");
        ratios(faces.step, faces.sden, b);
        printf(",\"negative\":");
        column(faces.negative, CELLS, b);
        puts("}");
    }
    for (int k = 0; k < SIZES; ++k) {
        int n = MIN_N + k;
        Box *x = &boxes[k];
        Balance *y = &reference_balance[k];
        for (int b = 0; b < LANES; ++b) {
            printf("{\"kind\":\"box\",\"g\":[");
            for (int i = 0; i < n; ++i) {
                if (i)
                    putchar(',');
                column(x->g[i], n, b);
            }
            printf("],\"a\":");
            column(x->area, n, b);
            printf(",\"r\":");
            column(x->r, n, b);
            printf(",\"eb\":");
            column(x->eb, n, b);
            printf(",\"j\":");
            column(x->j, n, b);
            printf(",\"residual\":");
            column(y->residual, n, b);
            printf(",\"q\":");
            column(y->q, n, b);
            printf(",\"net\":%" PRId64 "}\n", y->net[b]);
        }
    }
    CHECK(!ferror(stdout));
}

enum { TRIALS = 9, REPEATS = 128 };
static volatile int64_t sink;

static double now(void)
{
    struct timespec t;
    CHECK(clock_gettime(CLOCK_MONOTONIC, &t) == 0);
    return (double)t.tv_sec + 1e-9*(double)t.tv_nsec;
}

static double trial(const Engine *e, int test_boxes)
{
    double begin = now();
    if (test_boxes) {
        for (int k = 0; k < SIZES; ++k) {
            for (int r = 0; r < REPEATS; ++r) {
                e->balance(&boxes[k], &balance, MIN_N + k);
                sink ^= balance.q[r % MIN_N][r % LANES];
            }
        }
    } else {
        for (int r = 0; r < REPEATS; ++r) {
            e->sweep(&slab, &faces);
            sink ^= faces.dd[r % CELLS][r % LANES];
        }
    }
    double elapsed = now() - begin;
    CHECK(elapsed > 0);
    return 1e6*elapsed / REPEATS;
}

static double median(double times[TRIALS])
{
    for (int i = 1; i < TRIALS; ++i) {
        double t = times[i];
        int j = i;
        while (j && times[j-1] > t) {
            times[j] = times[j-1];
            --j;
        }
        times[j] = t;
    }
    return times[TRIALS/2];
}

static void bench(const Engine *engines, int count)
{
    printf("median microseconds per batch, trials=%d repeats=%d\n", TRIALS, REPEATS);
    for (int boxes_only = 0; boxes_only <= 1; ++boxes_only) {
        double times[3][TRIALS];
        for (int k = 0; k < count; ++k)
            (void)trial(&engines[k], boxes_only);
        for (int t = 0; t < TRIALS; ++t)
            for (int k = 0; k < count; ++k) {
                int index = (k + t) % count;
                times[index][t] = trial(&engines[index], boxes_only);
            }
        double scalar = median(times[0]);
        for (int k = 0; k < count; ++k) {
            double value = median(times[k]);
            printf("%s %s %.3f us %.3fx\n", boxes_only ? "enclosure" : "sweep",
                   engines[k].name, value, scalar / value);
        }
    }
}

int main(int argc, char **argv)
{
    int timed = argc == 2 && strcmp(argv[1], "--bench") == 0;
    int samples = argc == 2 && strcmp(argv[1], "--dump") == 0;
    if (argc > 1 && !timed && !samples) {
        fputs("usage: verifier [--bench | --dump]\n", stderr);
        return EXIT_FAILURE;
    }
    generate();
    for (int b = 0; b < LANES; ++b) {
        CHECK(valid_slab(b));
        for (int k = 0; k < SIZES; ++k)
            CHECK(valid_box(&boxes[k], MIN_N + k, b));
    }
    Engine engines[3];
    int count = dispatch(engines);
    for (int k = 0; k < count; ++k)
        verify(&engines[k], k == 0, samples);
    if (samples)
        dump();
    else
        printf("preferred=%s\n", engines[count-1].name);
    if (timed)
        bench(engines, count);
    return EXIT_SUCCESS;
}
