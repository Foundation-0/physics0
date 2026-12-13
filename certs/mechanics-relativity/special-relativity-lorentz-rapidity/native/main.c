#include "engine.h"

#include <ctype.h>
#include <errno.h>
#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static Kernel kernels[MAX_KERNELS];
static size_t count;
static _Alignas(64) Batch input;
static _Alignas(64) Results answers[MAX_KERNELS], reference;

static void require(bool ok, const char *reason)
{
    if (!ok) {
        fprintf(stderr, "verification failed: %s\n", reason);
        exit(EXIT_FAILURE);
    }
}

static bool equal(const Results *a, const Results *b, size_t n)
{
    for (int f = 0; f < OUTPUTS; ++f)
        if (memcmp(a->f[f], b->f[f], n * sizeof(int64_t)) != 0)
            return false;
    return true;
}

/* Compute the requested result via runtime dispatch and cross-check all
   available implementations, including the scalar tail and output bounds. */
static const Results *checked(size_t n, const Results *expected)
{
    require(in_range(&input, n), "input out of range");
    for (size_t k = 0; k < count; ++k) {
        Results *out = &answers[k];
        memset(out, (int)k + 1, sizeof *out);
        for (int f = 0; f < OUTPUTS; ++f)
            out->f[f][n] = INT64_MIN;
        kernels[k].run(&input, out, n);
        for (int f = 0; f < OUTPUTS; ++f)
            require(out->f[f][n] == INT64_MIN, "store past tail");
        if (!equal(out, expected ? expected : answers, n)) {
            fprintf(stderr, "result mismatch in %s\n", kernels[k].name);
            exit(EXIT_FAILURE);
        }
    }
    return &answers[count-1];
}

static bool conserved(size_t i)
{
    for (int k = 0; k < 4; ++k)
        if (input.f[R+k][i] + input.f[R+4+k][i] !=
            input.f[R+8+k][i] + input.f[R+12+k][i])
            return false;
    return true;
}

static int64_t square(int64_t x)
{
    return x*x;
}

/* Half-rapidity vector h/d. An independent rank-one expression supplies
   the transformed vector while the kernels see only matrix coefficients. */
static void physical(size_t i, int d, int x, int y, int z, size_t serial)
{
    int h[] = {x, y, z};
    int h2 = x*x + y*y + z*z;
    int den = d*d - h2;
    input.f[D][i] = den;
    input.f[A][i] = d*d + h2;
    for (int j = 0; j < 3; ++j) {
        input.f[A+1+j][i] = input.f[A+4*(j+1)][i] = 2*d*h[j];
        for (int k = 0; k < 3; ++k)
            input.f[A+4*(j+1)+k+1][i] = (j == k ? den : 0) + 2*h[j]*h[k];
    }

    /* Spatial length 13 gives timelike, null and spacelike probes. */
    const int time_component[] = {17, 13, 7};
    int64_t a = 1 + serial % 14000;
    int64_t p[] = {a*time_component[serial%3], 3*a, 4*a, 12*a};
    int64_t q[] = {-7*a, 5*a, -3*a, 11*a};
    for (int k = 0; k < 4; ++k) {
        input.f[P+k][i] = p[k];
        input.f[Q+k][i] = q[k];
    }
    int64_t twice = 2*(d*p[0] + x*p[1] + y*p[2] + z*p[3]);
    reference.f[DOT][i] = -a*(7*p[0] + 135*a);
    reference.f[AP][i] = d*twice - den*p[0];
    for (int k = 0; k < 3; ++k)
        reference.f[AP+1+k][i] = den*p[k+1] + h[k]*twice;
    reference.f[INTERVAL][i] = 0;

    /* CM energies 325 and momenta 80 -> 80 or 125, with masses
       315 -> 315 or 300. Apply a z boost (gamma=5/3), then scale by 3w.
       Compute s,t,u directly from the unboosted CM geometry. */
    int64_t w = 1 + serial % 60000;
    int64_t e = 325*w, r = 80*w, b = (serial%2 ? 25 : 16)*w;
    int64_t px[] = {r, -r, 3*b, -3*b}, py[] = {0, 0, 4*b, -4*b};
    for (int j = 0; j < 4; ++j) {
        input.f[R+4*j][i]   = 5*e;
        input.f[R+4*j+1][i] = 3*px[j];
        input.f[R+4*j+2][i] = 3*py[j];
        input.f[R+4*j+3][i] = 4*e;
    }
    require(conserved(i), "four-momentum imbalance");
    reference.f[S][i] = square(6*e);
    reference.f[T][i] = -9*(square(r-3*b) + square(4*b));
    reference.f[U][i] = -9*(square(r+3*b) + square(4*b));
    reference.f[RULE][i] = 0;
}

static size_t sweep(void)
{
    size_t total = 0, n = 0;
    for (int d = 1; d <= 22; ++d)
        for (int x = 1-d; x < d; ++x)
            for (int y = 1-d; y < d; ++y)
                for (int z = 1-d; z < d; ++z) {
                    if (x*x + y*y + z*z >= d*d)
                        continue;
                    physical(n++, d, x, y, z, total++);
                    if (n == BATCH) {
                        checked(n, &reference);
                        n = 0;
                    }
                }
    checked(n, &reference);
    return total;
}

static void adversarial(size_t n)
{
    /* Alternating extrema and interior values, without conservation or
       symmetry constraints. Both residuals must exercise both signs. */
    static uint32_t state = 1234567;
    for (int f = 0; f < INPUTS; ++f) {
        int64_t hi = f < P ? MATRIX_MAX : f < R ? VECTOR_MAX : MOMENTUM_MAX;
        int64_t lo = f == D ? 1 : -hi;
        for (size_t i = 0; i < n; ++i) {
            state = state*1664525u + 1013904223u;
            input.f[f][i] = i%3 ? lo + state % (hi - lo + 1)
                                : (state >> 31 ? hi : lo);
        }
    }
    const Results *r = checked(n, NULL);
    if (n == BATCH) {
        const int residual[] = {INTERVAL, RULE};
        for (int j = 0; j < 2; ++j) {
            bool pos = false, neg = false;
            for (size_t i = 0; i < n; ++i) {
                pos |= r->f[residual[j]][i] > INT32_MAX;
                neg |= r->f[residual[j]][i] < INT32_MIN;
            }
            require(pos && neg, "insufficient residual coverage");
        }
    }
}

static void mutations(void)
{
    enum { N = 11 };
    for (size_t i = 0; i < N; ++i)
        physical(i, 4, 1, -2, 2, i);
    checked(N, &reference);
    for (int f = 0; f < INPUTS; ++f) {
        int64_t saved = input.f[f][0];
        input.f[f][0] = INT64_MAX;
        require(!in_range(&input, N), "accepted high overflow");
        input.f[f][0] = f == D ? 0 : INT64_MIN;
        require(!in_range(&input, N), "accepted low overflow");
        input.f[f][0] = saved + 1;
        const Results *r = checked(N, NULL);
        require(!equal(r, &reference, N), "undetected input change");
        if (f < P)
            require(r->f[INTERVAL][0] != 0, "undetected boost fault");
        if (f >= R) {
            require(!conserved(0), "missed momentum fault");
            /* The sum-rule residual is 2 r1 . (r1+r2-r3-r4).
               An imbalance orthogonal to r1 survives this test alone. */
            bool orthogonal = f >= R+4 && (f-R)%4 == 2;
            require((r->f[RULE][0] == 0) == orthogonal, "sum-rule fault");
        }
        input.f[f][0] = saved;
    }
    checked(N, &reference);
    size_t flips = 0;
    for (size_t k = 0; k < count; ++k)
        for (int f = 0; f < OUTPUTS; ++f)
            for (size_t i = 0; i < N; i += N-1)
                for (int bit = 0; bit < 64; ++bit) {
                    int64_t *word = &answers[k].f[f][i];
                    uint64_t changed = (uint64_t)*word ^ (UINT64_C(1) << bit);
                    memcpy(word, &changed, sizeof changed);
                    require(!equal(&answers[k], &reference, N), "missed bit flip");
                    *word = reference.f[f][i];
                    ++flips;
                }
    printf("native mutations rejected: inputs=%d bounds=%d output_bits=%zu\n",
           INPUTS, 2*INPUTS, flips);
}

static void verify(void)
{
    size_t physical_rows = sweep(), stress_rows = 0;
    require(physical_rows == 266200, "incomplete boost sweep");
    for (size_t n = 0; n <= 17; ++n) {
        adversarial(n);
        stress_rows += n;
    }
    adversarial(BATCH-1);
    adversarial(BATCH);
    stress_rows += 2*BATCH-1;
    mutations();
    printf("native PASS physical=%zu stress=%zu differing_bits=0 dispatch=%s tested=",
           physical_rows, stress_rows, kernels[count-1].name);
    for (size_t k = 0; k < count; ++k)
        printf("%s%s", k ? "," : "", kernels[k].name);
    putchar('\n');
}

static bool read_row(char *line, size_t i)
{
    for (int f = 0; f < INPUTS; ++f) {
        char *end;
        errno = 0;
        intmax_t value = strtoimax(line, &end, 10);
        if (errno || value < INT64_MIN || value > INT64_MAX || end == line ||
            (*end && !isspace((unsigned char)*end)))
            return false;
        input.f[f][i] = value;
        line = end;
    }
    while (isspace((unsigned char)*line))
        ++line;
    return *line == '\0';
}

static void emit(size_t n)
{
    const Results *r = checked(n, NULL);
    for (size_t i = 0; i < n; ++i)
        for (int f = 0; f < OUTPUTS; ++f)
            printf("%" PRId64 "%c", r->f[f][i], f+1 == OUTPUTS ? '\n' : ' ');
}

static void oracle(void)
{
    char line[4096];
    size_t n = 0, len = 0;
    bool any = false;
    int c;
    while ((c = getchar()) != EOF || len) {
        if (c == '\n' || c == EOF) {
            line[len] = '\0';
            require(read_row(line, n), "expected 41 decimal integers");
            len = 0;
            any = true;
            if (++n == BATCH) {
                emit(n);
                n = 0;
            }
        } else {
            require(c && len+1 < sizeof line, "invalid oracle line");
            line[len++] = (char)c;
        }
    }
    require(any && !ferror(stdin), "missing oracle rows or read error");
    if (n)
        emit(n);
    require(fflush(stdout) == 0 && !ferror(stdout), "write error");
}

static void benchmark(void)
{
    enum { ROUNDS = 7, REPEAT = 8192 };
    double times[MAX_KERNELS][ROUNDS];
    for (size_t i = 0; i < BATCH; ++i)
        physical(i, 16, (int)(i%17)-8, 3, -4, i+1000);
    checked(BATCH, &reference);
    for (size_t round = 0; round < ROUNDS; ++round)
        for (size_t j = 0; j < count; ++j) {
            size_t k = (round+j) % count;
            clock_t start = clock();
            for (int step = 0; step < REPEAT; ++step)
                kernels[k].run(&input, &answers[k], BATCH);
            clock_t stop = clock();
            require(start != (clock_t)-1 && stop > start, "clock error");
            require(equal(&answers[k], &reference, BATCH), "benchmark mismatch");
            double elapsed = (double)(stop-start) / CLOCKS_PER_SEC;
            size_t pos = round;
            while (pos && times[k][pos-1] > elapsed) {
                times[k][pos] = times[k][pos-1];
                --pos;
            }
            times[k][pos] = elapsed;
        }
    printf("single-thread hot batch=%d repetitions=%d median of %d CPU times\n",
           BATCH, REPEAT, ROUNDS);
    for (size_t k = 0; k < count; ++k) {
        double med = times[k][ROUNDS/2];
        printf("%-8s %8.2f Mrows/s  %.2fx scalar\n", kernels[k].name,
               BATCH*REPEAT/(1e6*med), times[0][ROUNDS/2]/med);
    }
}

int main(int argc, char **argv)
{
    count = available(kernels);
    if (argc == 1)
        verify();
    else if (argc == 2 && !strcmp(argv[1], "--oracle"))
        oracle();
    else if (argc == 2 && !strcmp(argv[1], "--bench"))
        benchmark();
    else {
        fputs("usage: relativity [--oracle | --bench]\n", stderr);
        return EXIT_FAILURE;
    }
    return EXIT_SUCCESS;
}
