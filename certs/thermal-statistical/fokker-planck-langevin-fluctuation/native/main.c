#include "checks.h"

#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

typedef struct {
    const char *name;
    Kernel *run;
} Backend;

static Backend cpu[3] = { { "scalar", scalar } };
static size_t available = 1;
enum { DRIVE = 12 };

static void dispatch(void)
{
#ifdef X86_KERNELS
    __builtin_cpu_init();
    if (__builtin_cpu_supports("avx2"))
        cpu[available++] = (Backend){ "avx2", avx2 };
    if (__builtin_cpu_supports("avx512f"))
        cpu[available++] = (Backend){ "avx512f", avx512f };
#endif
    printf("native dispatch=%s tested=", cpu[available - 1].name);
    for (size_t k = 0; k < available; ++k)
        printf("%s%s", k ? "," : "", cpu[k].name);
    puts("");
}

static void fail(const char *what)
{
    fprintf(stderr, "native failure: %s\n", what);
    exit(EXIT_FAILURE);
}

static uint32_t draw(uint32_t count)
{
    static uint32_t state = UINT32_C(314159265);
    state ^= state << 13;
    state ^= state >> 17;
    state ^= state << 5;
    return state % count;
}

/* Independent arithmetic for reference values and injected faults. */
static void reference(const Batch *x, size_t i, unsigned n, Report *r)
{
#define V(f) x->v[f][i]
    const int64_t a[2][2] = { { V(A00), V(A01) }, { V(A10), V(A11) } };
    const int64_t s[2][2] = { { V(S00), V(S01) }, { V(S01), V(S11) } };
    for (int j = 0; j < 2; ++j) {
        for (int k = j; k < 2; ++k) {
            int64_t elem = -V(D00 + j + k);
            for (int m = 0; m < 2; ++m)
                elem += a[j][m] * s[m][k] + s[j][m] * a[k][m];
            r->v[R00 + j + k][i] = elem;
        }
    }

    /* Iterate the OU recurrence using the stationary innovation variance.
       The supplied QNUM has its own, separate consistency check. */
    const int64_t q = V(DEN) * V(VINF) * V(DEN) - V(NUM) * V(VINF) * V(NUM);
    int64_t var = V(V0), scale = 1;
    for (unsigned step = 0; step < n; ++step) {
        var = V(NUM) * var * V(NUM) + scale * q;
        scale *= V(DEN) * V(DEN);
    }
    r->v[NOISE][i] = q - V(QNUM);
    r->v[RELAX][i] = var - V(VNUM);

    int64_t f = 1, b = 1, laplace[3] = { 0 };
    for (int j = 0; j < 3; ++j) {
        f *= V(F2 - j);
        b *= V(B2 - j);
        const int k = (j + 1) % 3;
        const int64_t flux = V(W0 + j) * (V(U0 + j) - V(U0 + k));
        laplace[j] += flux;
        laplace[k] -= flux;
    }
    r->v[CYCLE][i] = f - b;
    r->v[ENERGY][i] = 0;
    for (int j = 0; j < 3; ++j)
        r->v[ENERGY][i] += V(U0 + j) * laplace[j];
#undef V
}

/* Construct the data, with the expected flag bits specified by construction. */
static void generate(Batch *x, unsigned n, Report *r)
{
    memset(x, 0, sizeof *x);
    for (size_t i = 0; i < ROWS; ++i) {
#define V(f) x->v[f][i]
        V(A00) = 60000 + draw(30001);
        V(A11) = 60000 + draw(30001);
        V(A01) = (int64_t)draw(20001) - 10000;
        V(A10) = (int64_t)draw(20001) - 10000;
        V(S00) = 50000 + draw(40001);
        V(S11) = 50000 + draw(40001);
        V(S01) = (int64_t)draw(10001) - 5000;
        V(DEN) = 2 + draw(4);
        V(NUM) = draw((uint32_t)(2 * V(DEN) - 1)) + 1 - V(DEN);
        V(V0) = draw(1u << 22);
        V(VINF) = 1 + draw(1u << 22);

        /* Reversible rates c_j m_j and c_j m_{j+1}, with pi_j proportional
           to 1/m_j. Perturb one directed rate in half of the rings. */
        int64_t m[3] = { 199, 193, 181 }, c[3] = { 198, 189, 176 };
        if (i >= 2) {
            for (int j = 0; j < 3; ++j) {
                m[j] = 1 + draw(200);
                c[j] = 1 + draw(200);
            }
        }
        for (int j = 0; j < 3; ++j) {
            V(F0 + j) = c[j] * m[j];
            V(B0 + j) = c[j] * m[(j + 1) % 3];
            V(W0 + j) = c[j] * 10000;
            V(U0 + j) = 1 + draw(40000);
        }
        if (i == 1) {
            /* The two triple products differ only above the low 32 bits. */
            V(F0) = V(B0) = 1000;
            V(F1) = V(B1) = V(F2) = V(B2) = 32768;
        }
        if (i % 4 == 1)
            V(F0) += DRIVE;
        if (i % 4 == 3)
            V(B0) += DRIVE;
        if (i % 8 == 2)
            V(U1) = V(U2) = V(U0);
        if (!i) {
            /* Fixed interior point for all single-field mutations. */
            V(NUM) = -3;
            V(DEN) = 5;
            V(V0) = 100;
            V(VINF) = 1 << 20;
            V(U0) = 1000;
            V(U1) = 39000;
            V(U2) = 8000;
        }

        reference(x, i, n, r);
        for (int j = 0; j < 3; ++j) {
            V(D00 + j) = r->v[R00 + j][i];
            r->v[R00 + j][i] = 0;
        }
        V(QNUM) = r->v[NOISE][i];
        V(VNUM) = r->v[RELAX][i];
        r->v[NOISE][i] = r->v[RELAX][i] = 0;
        r->v[FLAGS][i] = i % 2 ? DRIVEN : 0;
        const int64_t drive = i % 4 == 1 ? DRIVE * V(F1) * V(F2)
                            : i % 4 == 3 ? -DRIVE * V(B1) * V(B2) : 0;
        if (r->v[CYCLE][i] != drive || r->v[ENERGY][i] < 0 ||
            ((r->v[ENERGY][i] == 0) != (V(U0) == V(U1) && V(U1) == V(U2))))
            fail("ring construction");
#undef V
    }
}

static int equal(const Report *x, const Report *y)
{
    return memcmp(x->v, y->v, sizeof x->v) == 0;
}

static void compare(const Backend *impl, const Report *r, const Report *expected)
{
    if (equal(r, expected))
        return;
    for (int j = 0; j < OUTPUTS; ++j) {
        for (size_t i = 0; i < ROWS; ++i) {
            if (r->v[j][i] != expected->v[j][i]) {
                fprintf(stderr, "%s field %d lane %zu: %" PRId64 " expected %" PRId64 "\n",
                        impl->name, j, i, r->v[j][i], expected->v[j][i]);
                fail("different output bits");
            }
        }
    }
    fail("report mismatch");
}

static void verify_all(const Batch *x, const Report *expected, size_t first, size_t end, unsigned n)
{
    Report actual;
    for (size_t j = 0; j < available; ++j) {
        memset(&actual, 0xa5, sizeof actual);
        cpu[j].run(x, &actual, first, end, n);
        compare(&cpu[j], &actual, expected);
    }
}

static void test_ranges(const Batch *x, const Report *expected)
{
    Report padded;
    /* Check every remainder, including empty ranges and a misaligned start.
       Guard words outside each requested slice must remain unchanged. */
    for (size_t len = 0; len < 16; ++len) {
        memset(&padded, 0xa5, sizeof padded);
        for (int k = 0; k < OUTPUTS; ++k)
            memcpy(padded.v[k] + 1, expected->v[k] + 1, len * sizeof(int64_t));
        verify_all(x, &padded, 1, 1 + len, MAX_N);
    }
}

static int mutation_flags(int field)
{
    if (field <= D11)
        return BAD_LYAP;
    if (field == QNUM)
        return BAD_NOISE;
    if (field == V0 || field == VNUM)
        return BAD_RELAX;
    if (field <= VNUM)
        return BAD_NOISE | BAD_RELAX;
    if (field <= B2)
        return DRIVEN;
    return field == INPUTS ? NEGATIVE : 0;
}

static void test_corruption(const Batch *x, const Report *expected)
{
    static Batch corrupted;
    Report r;
    for (int field = 0; field <= INPUTS; ++field) {
        corrupted = *x;
        for (size_t i = 0; i < ROWS; ++i) {
            /* Start from reversible rings with distinct potentials. Use an OU
               control with nonzero alpha and a nonstationary initial value. */
            if (i % 4 == 1)
                corrupted.v[F0][i] -= DRIVE;
            if (i % 4 == 3)
                corrupted.v[B0][i] -= DRIVE;
            for (int j = NUM; j <= VNUM; ++j)
                corrupted.v[j][i] = x->v[j][0];
            for (int j = U0; j <= U2; ++j)
                corrupted.v[j][i] = x->v[j][0] + (int64_t)i / 2;
            reference(&corrupted, i, MAX_N, &r);
            const int64_t initial_energy = r.v[ENERGY][i];
            if (field == INPUTS) {
                for (int j = 0; j < 3; ++j)
                    corrupted.v[W0 + j][i] *= -1;
            } else {
                int64_t change = i % 2 ? -1 : 1;
                if ((field >= D00 && field <= D11) || field == VNUM)
                    change *= INT64_C(1) << 40;
                if (field == DEN)
                    change = -1;
                corrupted.v[field][i] += change;
            }
            reference(&corrupted, i, MAX_N, &r);
            r.v[FLAGS][i] = mutation_flags(field);
            if (field >= W0 && r.v[ENERGY][i] == initial_energy)
                fail("insensitive Dirichlet input");
        }
        verify_all(&corrupted, &r, 0, ROWS, MAX_N);
    }

    /* Every output bit, including sign bits, must affect the comparison. */
    for (int j = 0; j < OUTPUTS; ++j) {
        for (unsigned bit = 0; bit < 64; ++bit) {
            r = *expected;
            uint64_t u = (uint64_t)r.v[j][bit] ^ (UINT64_C(1) << bit);
            memcpy(&r.v[j][bit], &u, sizeof u);
            if (equal(&r, expected))
                fail("missed output corruption");
        }
    }
}

enum { SAMPLES = 9, REPEATS = 2048 };

static int by_time(const void *p, const void *q)
{
    const double a = *(const double *)p, b = *(const double *)q;
    return (a > b) - (a < b);
}

static void benchmark(const Batch *x, const Report *expected)
{
    Report r;
    double times[3][SAMPLES];
    for (size_t t = 0; t < SAMPLES; ++t) {
        for (size_t k = 0; k < available; ++k) {
            const size_t j = (k + t) % available;
            cpu[j].run(x, &r, 0, ROWS, MAX_N);
            const clock_t start = clock();
            for (unsigned rep = 0; rep < REPEATS; ++rep)
                cpu[j].run(x, &r, 0, ROWS, MAX_N);
            const clock_t stop = clock();
            if (start == (clock_t)-1 || stop == (clock_t)-1 || stop <= start)
                fail("process timer");
            compare(&cpu[j], &r, expected);
            times[j][t] = 1e9 * (double)(stop - start) / CLOCKS_PER_SEC / ROWS / REPEATS;
        }
    }
    printf("combined benchmark n=%d rows=%d repeats=%d samples=%d\n",
           MAX_N, ROWS, REPEATS, SAMPLES);
    for (size_t j = 0; j < available; ++j) {
        qsort(times[j], SAMPLES, sizeof(double), by_time);
        printf("%s %.3f ns/row %.3fx\n", cpu[j].name, times[j][SAMPLES / 2],
               times[0][SAMPLES / 2] / times[j][SAMPLES / 2]);
    }
}

int main(int argc, char **argv)
{
    if (argc > 2 || (argc == 2 && strcmp(argv[1], "--bench")))
        fail("expected no options or --bench");
    static Batch x;
    static Report expected;
    dispatch();
    for (unsigned n = 0; n <= MAX_N; ++n) {
        generate(&x, n, &expected);
        verify_all(&x, &expected, 0, ROWS, n);
    }
    test_ranges(&x, &expected);
    test_corruption(&x, &expected);
    printf("native PASS rows=%d ranges=16 input_mutants=%d output_bit_flips=%d differing_bits=0\n",
           (MAX_N + 1) * ROWS, (INPUTS + 1) * ROWS, OUTPUTS * 64);
    if (argc == 2)
        benchmark(&x, &expected);
    return EXIT_SUCCESS;
}
