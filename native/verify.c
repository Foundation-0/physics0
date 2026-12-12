#include "engine.h"

#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static _Alignas(64) batch input;
static _Alignas(64) result expected, actual;
static const char *const names[] = {"ssh", "square", "honeycomb"};
enum { SAMPLE = 11, TAIL_TESTS = 17 };

static void require(int condition, const char *message)
{
    if (!condition) {
        fprintf(stderr, "native verification failed: %s\n", message);
        exit(EXIT_FAILURE);
    }
}

static int rows(enum kind kind)
{
    return kind == SSH ? CHAIN_ROWS : GRID_ROWS;
}

static uint32_t draw(void)
{
    static uint32_t state = UINT32_C(314159);
    state = state * UINT32_C(1664525) + UINT32_C(1013904223);
    return state;
}

static int64_t power(int64_t value, int n)
{
    int64_t product = 1;
    for (int j = 0; j < n; ++j)
        product *= value;
    return product;
}

static int left_edge(int i)
{
    return i < SAMPLE || i % 2 == 0;
}

static void generate(void)
{
    /* (v,w,p,q) with tan(k/2)=p/q. q=0 supplies the zone boundary. */
    static const int special[SAMPLE][4] = {
        {1,7,1,0}, {7,1,1,0}, {7,7,1,0}, {7,7,0,8191},
        {2,3,-1,1}, {3,2,1,1}, {4,5,-4,3}, {6,5,3,4},
        {5,5,8191,8191}, {2,1,-31,7}, {1,2,23,17}
    };
    /* d < 2^27, so |vd + wa|, |wb| <= 14d < 2^31.
       Even the expanded energy fits, since (14d)^2 < 2^62.
       Edge factors <= 7^11 < 2^31, each residual <= 2*7^12.
       Grid factors <= 4*2^28, each anticommutator <= 2*7*2^30. */
    for (int i = 0; i < CAPACITY; ++i) {
        int64_t v = i < SAMPLE ? special[i][0] : 1 + (int)(draw() % 7);
        int64_t w = i < SAMPLE ? special[i][1] : 1 + (int)(draw() % 7);
        int64_t p = i < SAMPLE ? special[i][2] : (int)(draw() % 16383) - 8191;
        int64_t q = i < SAMPLE ? special[i][3] : 1 + (int)(draw() % 8191);
        require(v > 0 && v <= 7 && w > 0 && w <= 7, "hopping bound");
        require(p > -8192 && p < 8192 && q >= 0 && q < 8192, "angle bound");
        input.v[i] = v;
        input.w[i] = w;
        int64_t a = input.a[i] = q*q - p*p;
        int64_t b = input.b[i] = 2*p*q;
        int64_t d = input.d[i] = q*q + p*p;
        require(d > 0 && a*a + b*b == d*d, "invalid circle point");
        for (int m = 0; m < CELLS; ++m) {
            int site = left_edge(i) ? m : 2 * CELLS - 1 - m;
            input.edge[site][i] = power(-v, m) * power(w, CELLS - 1 - m);
        }
        input.h[i] = i == 0 ? 7 : 1 + (int)(draw() % 7);
        for (int j = 0; j < 2 * SITES; ++j) {
            int64_t value = (int64_t)(draw() >> 3) - (1 << 28);
            if (i == 0 && j < SITES)
                value = 1 << 28;
            input.psi[j][i] = value;
            input.gamma_psi[j][i] = j < SITES ? value : -value;
        }
    }
}

/* Scatter once along each undirected bond. No kernel gather table enters
   this calculation. Bipartiteness makes every exact anti row zero. */
static void bond(int a, int b)
{
    for (int i = 0; i < CAPACITY; ++i) {
        expected.value[a][i] += input.h[i] * input.psi[SITES + b][i];
        expected.value[SITES + b][i] += input.h[i] * input.psi[a][i];
    }
}

static void reference(enum kind kind)
{
    memset(&expected, 0, sizeof expected);
    if (kind == SSH) {
        for (int i = 0; i < CAPACITY; ++i) {
            int64_t v = input.v[i], w = input.w[i], d = input.d[i];
            expected.value[ENERGY][i] = (v*v + w*w)*d*d + 2*v*w*d*input.a[i];
            /* Oriented area of the top and left radius endpoints. */
            int64_t area = -w * (v - w);
            expected.value[PHASE][i] = area < 0 ? -1 : (area > 0);
            int far = left_edge(i) ? 2 * CELLS - 1 : 0;
            expected.value[EDGE + far][i] = v * power(-v, CELLS - 1);
        }
    } else {
        for (int b = 0; b < SITES; ++b) {
            int right = b % NX == NX - 1 ? b - NX + 1 : b + 1;
            int up = b + NX < SITES ? b + NX : b + NX - SITES;
            bond(right, b);
            bond(up, b);
            if (kind == HONEYCOMB) {
                bond(b, b);
            } else {
                bond(b % NX == 0 ? b + NX - 1 : b - 1, b);
                bond(b < NX ? b + SITES - NX : b - NX, b);
            }
        }
    }
}

static int matches(enum kind kind, int count)
{
    for (int j = 0; j < rows(kind); ++j)
        if (memcmp(expected.value[j], actual.value[j], (size_t)count * sizeof(int64_t)))
            return 0;
    return 1;
}

static void check(engine e, enum kind kind, int count)
{
    int limit = count + 8 < STRIDE ? count + 8 : STRIDE;
    for (int j = 0; j < rows(kind); ++j)
        for (int i = 0; i < limit; ++i)
            actual.value[j][i] = INT64_MIN;
    e.run(&input, &actual, kind, 0, count);
    if (!matches(kind, count)) {
        fprintf(stderr, "%s %s count=%d\n", e.name, names[kind], count);
        require(0, "wrong output bits");
    }
    for (int j = 0; j < rows(kind); ++j)
        for (int i = count; i < limit; ++i)
            require(actual.value[j][i] == INT64_MIN, "tail overwrite");
}

static void perturb(engine e, enum kind kind, int64_t *source, int64_t replacement,
                    int target, int lane)
{
    int64_t saved = *source;
    *source = replacement;
    e.run(&input, &actual, kind, 0, SAMPLE);
    *source = saved;
    require(actual.value[target][lane] != expected.value[target][lane] &&
            !matches(kind, SAMPLE), "input fault escaped");
}

static int mutations(engine e, enum kind kind)
{
    check(e, kind, SAMPLE);
    int killed = 0;
    /* Flip every bit of every sampled output, including the scalar tail. */
    for (int j = 0; j < rows(kind); ++j) {
        for (int i = 0; i < SAMPLE; ++i) {
            for (int bit = 0; bit < 64; ++bit) {
                uint64_t changed = (uint64_t)expected.value[j][i] ^ (UINT64_C(1) << bit);
                memcpy(&actual.value[j][i], &changed, sizeof changed);
                require(!matches(kind, SAMPLE), "bit flip escaped");
                actual.value[j][i] = expected.value[j][i];
                ++killed;
            }
        }
    }
    if (kind == SSH) {
        perturb(e, kind, &input.a[0], 0, ENERGY, 0);
        perturb(e, kind, &input.w[0], 1, PHASE, 0);
        perturb(e, kind, &input.edge[1][3], 0, EDGE + CELLS, 3);
        perturb(e, kind, &input.edge[CELLS][10], 1, EDGE + 1, 10);
        killed += 4;
    } else {
        int j = SITES + (kind == SQUARE ? 1 : 0);
        perturb(e, kind, &input.psi[0][0], 0, ACTION + j, 0);
        perturb(e, kind, &input.gamma_psi[0][0], -input.psi[0][0], ANTI + j, 0);
        killed += 2;
    }
    check(e, kind, SAMPLE);
    return killed;
}

static void emit(engine e, enum kind kind)
{
    for (int i = 0; i < SAMPLE; ++i) {
        printf("%d %d %d", e.id, kind, i);
        if (kind == SSH) {
            printf(" %" PRId64 " %" PRId64 " %" PRId64 " %" PRId64 " %" PRId64
                   " %" PRId64 " %" PRId64, input.v[i], input.w[i], input.a[i],
                   input.b[i], input.d[i], actual.value[ENERGY][i], actual.value[PHASE][i]);
            for (int j = 0; j < 2 * CELLS; ++j)
                printf(" %" PRId64, input.edge[j][i]);
        } else {
            printf(" %" PRId64, input.h[i]);
            for (int j = 0; j < 2 * SITES; ++j)
                printf(" %" PRId64, input.psi[j][i]);
        }
        for (int j = kind == SSH ? EDGE : ACTION; j < rows(kind); ++j)
            printf(" %" PRId64, actual.value[j][i]);
        putchar('\n');
    }
}

static void benchmark(const engine *available, int count, enum kind kind)
{
    enum { LANES = 256, REPEATS = 512, ROUNDS = 9 };
    double times[3][ROUNDS];
    for (int epoch = 0; epoch < ROUNDS; ++epoch) {
        for (int offset = 0; offset < count; ++offset) {
            int k = (offset + epoch) % count;
            kernel run = available[k].run;
            run(&input, &actual, kind, 0, LANES);
            clock_t start = clock();
            for (int rep = 0; rep < REPEATS; ++rep)
                run(&input, &actual, kind, 0, LANES);
            clock_t stop = clock();
            require(start != (clock_t)-1 && stop > start, "timer unavailable");
            require(matches(kind, LANES), "benchmark corruption");
            double ns = 1e9 * (stop - start) / CLOCKS_PER_SEC / REPEATS / LANES;
            int pos = epoch;
            while (pos > 0 && times[k][pos - 1] > ns) {
                times[k][pos] = times[k][pos - 1];
                --pos;
            }
            times[k][pos] = ns;
        }
    }
    printf("bench %s median CPU ns/system", names[kind]);
    for (int k = 0; k < count; ++k) {
        double median = times[k][ROUNDS / 2];
        printf(" %s=%.2f", available[k].name, median);
        if (k)
            printf(" (%.2fx)", times[0][ROUNDS / 2] / median);
    }
    putchar('\n');
}

int main(int argc, char **argv)
{
    int bench = argc == 2 && strcmp(argv[1], "--bench") == 0;
    int exporting = argc == 2 && strcmp(argv[1], "--export") == 0;
    int automatic = argc == 2 && strcmp(argv[1], "--auto") == 0;
    if (argc != 1 && !bench && !exporting && !automatic) {
        fprintf(stderr, "usage: %s [--bench|--export|--auto]\n", argv[0]);
        return EXIT_FAILURE;
    }
    engine available[3];
    int count = engines(available);
    if (automatic) {
        available[0] = available[count - 1];
        count = 1;
    }
    int words = 0, killed = 0;
    generate();
    for (enum kind kind = SSH; kind < KINDS; ++kind) {
        reference(kind);
        for (int k = 0; k < count; ++k) {
            engine e = available[k];
            if (exporting) {
                check(e, kind, SAMPLE);
                emit(e, kind);
                continue;
            }
            for (int n = 0; n <= TAIL_TESTS; ++n)
                check(e, kind, n);
            check(e, kind, CAPACITY);
            words += rows(kind) * (CAPACITY + TAIL_TESTS * (TAIL_TESTS + 1) / 2);
            killed += mutations(e, kind);
        }
        if (bench)
            benchmark(available, count, kind);
    }
    if (!exporting) {
        printf("native PASS dispatch=%s tested=", available[count - 1].name);
        for (int k = 0; k < count; ++k)
            printf("%s%s", k ? "," : "", available[k].name);
        printf(" systems/kernel=%d words=%d differing_bits=0 mutations_rejected=%d\n",
               CAPACITY, words, killed);
    }
    return fflush(stdout) == 0 ? EXIT_SUCCESS : EXIT_FAILURE;
}
