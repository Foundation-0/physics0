// SPDX-License-Identifier: Apache-2.0
#include <inttypes.h>
#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#if (defined(__x86_64__) || defined(__i386__)) && defined(__GNUC__)
#include <immintrin.h>
#define X86_TARGETS 1
#else
#define X86_TARGETS 0
#endif

enum { ROWS = 8195, PREFIXES = 18, REPEATS = 256, ROUNDS = 9 };
enum { A, B, C, X, Y, Z, SPIN, INPUTS };
enum { GAP1, GAP2, GAP3, LOW, HIGH, DE, DC, N1, N2, N3, SEP, OUTPUTS };

typedef struct { int64_t col[INPUTS][ROWS]; } Inputs;
typedef struct { int64_t col[OUTPUTS][ROWS]; } Outputs;
typedef void (*Kernel)(const Inputs *, Outputs *, size_t);
typedef struct {
    const char *name;
    Kernel run;
    double times[ROUNDS];
} Engine;

static Inputs inputs;
static Outputs expected, reference, result;

/*
 * The reader enforces 1 <= a < b < c <= 1000 and |w_i|, |spin| <= 1000.
 * |L_i| <= 10^6, |(L x w)_i| = |I_j-I_k| |w_j w_k| <= 10^9.
 * Both dot products have absolute partial sums <= 3*10^15.
 * Energy, momentum, spin numerators and separatrix terms fit in 64 bits.
 * Every vector multiply takes signed low 32-bit factors and produces a
 * full 64-bit product. Its largest factor is 10^9. Never narrow total 2T.
 */
static void scalar(const Inputs *in, Outputs *out, size_t count)
{
    for (size_t i = 0; i < count; ++i) {
        const int64_t a = in->col[A][i], b = in->col[B][i], c = in->col[C][i];
        const int64_t x = in->col[X][i], y = in->col[Y][i], z = in->col[Z][i];
        const int64_t spin = in->col[SPIN][i], s = spin * spin;
        const int64_t u = a * x, v = b * y, w = c * z;
        const int64_t p = v * z - w * y, q = w * x - u * z, r = u * y - v * x;
        const int64_t energy = x * u + y * v + z * w;
        const int64_t norm = u * u + v * v + w * w;
        out->col[GAP1][i] = b + c - a;
        out->col[GAP2][i] = a + c - b;
        out->col[GAP3][i] = a + b - c;
        out->col[LOW][i] = norm - a * energy;
        out->col[HIGH][i] = c * energy - norm;
        out->col[DE][i] = x * p + y * q + z * r;
        out->col[DC][i] = u * p + v * q + w * r;
        out->col[N1][i] = -s * (b - a) * (c - a);
        out->col[N2][i] = s * (b - a) * (c - b);
        out->col[N3][i] = -s * (c - a) * (c - b);
        out->col[SEP][i] = a * (b - a) * x * x - c * (c - b) * z * z;
    }
}

#if X86_TARGETS
// Four lanes. Factor torque and the two nonnegative energy gaps.
__attribute__((target("avx2")))
static void avx2(const Inputs *in, Outputs *out, size_t count)
{
#define ADD _mm256_add_epi64
#define SUB _mm256_sub_epi64
#define MUL _mm256_mul_epi32
#define READ(k) _mm256_maskload_epi64((const long long *)&in->col[k][i], mask)
#define WRITE(k, value) _mm256_maskstore_epi64((long long *)&out->col[k][i], mask, value)
    for (size_t i = 0; i < count; i += 4) {
        const __m256i mask = _mm256_cmpgt_epi64(_mm256_set1_epi64x((long long)(count - i)),
                                                _mm256_setr_epi64x(0, 1, 2, 3));
        const __m256i a = READ(A), b = READ(B), c = READ(C), spin = READ(SPIN);
        const __m256i x = READ(X), y = READ(Y), z = READ(Z);
        const __m256i d = SUB(b, a), e = SUB(c, b), f = SUB(c, a);
        const __m256i t1 = MUL(a, MUL(x, x)), t2 = MUL(b, MUL(y, y)), t3 = MUL(c, MUL(z, z));
        const __m256i p = MUL(SUB(b, c), MUL(y, z));
        const __m256i q = MUL(f, MUL(z, x));
        const __m256i r = MUL(SUB(a, b), MUL(x, y));
        const __m256i s = MUL(spin, spin);
        WRITE(GAP1, ADD(d, c));
        WRITE(GAP2, ADD(e, a));
        WRITE(GAP3, SUB(a, e));
        WRITE(LOW, ADD(MUL(d, t2), MUL(f, t3)));
        WRITE(HIGH, ADD(MUL(f, t1), MUL(e, t2)));
        WRITE(DE, ADD(ADD(MUL(x, p), MUL(y, q)), MUL(z, r)));
        WRITE(DC, ADD(ADD(MUL(MUL(a, x), p), MUL(MUL(b, y), q)), MUL(MUL(c, z), r)));
        WRITE(N1, MUL(s, MUL(d, SUB(a, c))));
        WRITE(N2, MUL(s, MUL(d, e)));
        WRITE(N3, MUL(s, MUL(f, SUB(b, c))));
        WRITE(SEP, SUB(MUL(d, t1), MUL(e, t3)));
    }
#undef ADD
#undef SUB
#undef MUL
#undef READ
#undef WRITE
}

// Eight lanes. Build the angular momentum and evaluate the cross product.
__attribute__((target("avx512f")))
static void avx512f(const Inputs *in, Outputs *out, size_t count)
{
#define ADD _mm512_add_epi64
#define SUB _mm512_sub_epi64
#define MUL _mm512_mul_epi32
#define READ(k) _mm512_maskz_loadu_epi64(mask, &in->col[k][i])
#define WRITE(k, value) _mm512_mask_storeu_epi64(&out->col[k][i], mask, value)
    for (size_t i = 0; i < count; i += 8) {
        const size_t left = count - i;
        const __mmask8 mask = (__mmask8)(left >= 8 ? 255u : (1u << left) - 1u);
        const __m512i a = READ(A), b = READ(B), c = READ(C), spin = READ(SPIN);
        const __m512i x = READ(X), y = READ(Y), z = READ(Z);
        const __m512i u = MUL(a, x), v = MUL(b, y), w = MUL(c, z);
        const __m512i p = SUB(MUL(v, z), MUL(w, y));
        const __m512i q = SUB(MUL(w, x), MUL(u, z));
        const __m512i r = SUB(MUL(u, y), MUL(v, x));
        const __m512i t1 = MUL(x, u), t2 = MUL(y, v), t3 = MUL(z, w);
        const __m512i norm = ADD(ADD(MUL(u, u), MUL(v, v)), MUL(w, w));
        const __m512i d = SUB(b, a), e = SUB(c, b), f = SUB(a, c);
        const __m512i ds = MUL(d, spin), es = MUL(e, spin), fs = MUL(f, spin);
        WRITE(GAP1, SUB(ADD(b, c), a));
        WRITE(GAP2, SUB(ADD(a, c), b));
        WRITE(GAP3, SUB(ADD(a, b), c));
        WRITE(LOW, SUB(norm, ADD(ADD(MUL(a, t1), MUL(a, t2)), MUL(a, t3))));
        WRITE(HIGH, SUB(ADD(ADD(MUL(c, t1), MUL(c, t2)), MUL(c, t3)), norm));
        WRITE(DE, ADD(ADD(MUL(x, p), MUL(y, q)), MUL(z, r)));
        WRITE(DC, ADD(ADD(MUL(u, p), MUL(v, q)), MUL(w, r)));
        WRITE(N1, MUL(ds, fs));
        WRITE(N2, MUL(ds, es));
        WRITE(N3, MUL(es, fs));
        WRITE(SEP, SUB(MUL(d, t1), MUL(e, t3)));
    }
#undef ADD
#undef SUB
#undef MUL
#undef READ
#undef WRITE
}
#endif

// Accept exactly one canonical JSON array of bounded decimal integers per line.
static bool parse_row(const char *s, int64_t *row)
{
    for (int j = 0; j < INPUTS + OUTPUTS; ++j) {
        if (*s++ != (j ? ',' : '[')) return false;
        const bool negative = *s == '-';
        if (negative) ++s;
        if (*s < '0' || *s > '9') return false;
        if (*s == '0' && (negative || (s[1] >= '0' && s[1] <= '9'))) return false;
        int64_t value = 0;
        while (*s >= '0' && *s <= '9') {
            const int digit = *s++ - '0';
            if (value > (INT64_MAX - digit) / 10) return false;
            value = value * 10 + digit;
        }
        row[j] = negative ? -value : value;
    }
    if (*s != ']' || s[1] != '\0') return false;
    if (!(1 <= row[A] && row[A] < row[B] && row[B] < row[C] && row[C] <= 1000))
        return false;
    for (int j = X; j <= SPIN; ++j)
        if (row[j] < -1000 || row[j] > 1000) return false;
    return row[SPIN] != 0;
}

static bool read_data(FILE *file)
{
    for (size_t i = 0; i < ROWS; ++i) {
        char line[512];
        size_t len = 0;
        int c;
        while ((c = fgetc(file)) != '\n') {
            if (c == EOF || c == 0 || len >= sizeof line - 1) return false;
            line[len++] = (char)c;
        }
        line[len] = '\0';
        int64_t row[INPUTS + OUTPUTS];
        if (!parse_row(line, row)) {
            fprintf(stderr, "Invalid input on line %zu\n", i + 1);
            return false;
        }
        for (int j = 0; j < INPUTS; ++j) inputs.col[j][i] = row[j];
        for (int j = 0; j < OUTPUTS; ++j) expected.col[j][i] = row[INPUTS + j];
    }
    return fgetc(file) == EOF && !ferror(file);
}

static int parser_mutations(void)
{
    const char *bad[] = {
        "0,5,6,1,-2,1,1", "3,3,6,1,-2,1,1", "3,5,5,1,-2,1,1", "3,5,1001,1,-2,1,1",
        "3,5,6,1001,-2,1,1", "3,5,6,1,-1001,1,1", "3,5,6,1,-2,1001,1",
        "3,5,6,1,-2,1,0", "3,5,6,1,-2,1,-1001", "3,5,6,1,-2,1,9223372036854775808",
        "3,5,6,01,-2,1,1", "3,5,6,-0,-2,1,1", "3,5,6,1.0,-2,1,1",
        "3,5,6,1,-2,1", "3,5,6,1,-2,1,1,0"
    };
    int64_t row[INPUTS + OUTPUTS];
    const int n = (int)(sizeof bad / sizeof *bad);
    for (int i = 0; i < n; ++i) {
        char line[128];
        const int len = snprintf(line, sizeof line, "[%s,8,4,2,58,29,0,0,-6,2,-3,0]", bad[i]);
        if (len < 0 || (size_t)len >= sizeof line || parse_row(line, row)) return -1;
    }
    return n;
}

static bool compare(const Outputs *truth, const Outputs *got, size_t first,
                    size_t end, const char *name)
{
    for (int j = 0; j < OUTPUTS; ++j) {
        for (size_t i = first; i < end; ++i) {
            if (truth->col[j][i] != got->col[j][i]) {
                if (name) fprintf(stderr, "%s line %zu output %d: expected %" PRId64
                                  ", got %" PRId64 "\n", name, i + 1, j + 1,
                                  truth->col[j][i], got->col[j][i]);
                return false;
            }
        }
    }
    return true;
}

// Check the laws separately from agreement with the fixture.
static bool check_laws(const Outputs *o)
{
    int invalid = 0, planar = 0, low = 0, high = 0, sep[3] = {0};
    for (size_t i = 0; i < ROWS; ++i) {
        const int64_t gap = o->col[GAP3][i], residual = o->col[SEP][i];
        const bool x = inputs.col[X][i] != 0, y = inputs.col[Y][i] != 0;
        const bool z = inputs.col[Z][i] != 0;
        if (o->col[GAP1][i] <= 0 || o->col[GAP2][i] <= 0 ||
            (gap < 0) != (inputs.col[A][i] + inputs.col[B][i] < inputs.col[C][i]) ||
            o->col[LOW][i] < 0 || o->col[HIGH][i] < 0 ||
            (o->col[LOW][i] == 0) != (!y && !z) || (o->col[HIGH][i] == 0) != (!x && !y) ||
            o->col[DE][i] || o->col[DC][i] ||
            o->col[N1][i] >= 0 || o->col[N2][i] <= 0 || o->col[N3][i] >= 0) {
            fprintf(stderr, "Law failed on line %zu\n", i + 1);
            return false;
        }
        invalid += gap < 0;
        planar += gap == 0;
        low += x && !y && !z;
        high += !x && !y && z;
        if (x || z) ++sep[(residual > 0) - (residual < 0) + 1];
    }
    printf("native rows=%d triangle(strict/equal/invalid)=%d/%d/%d "
           "off-axis-2 sep(-/0/+)=%d/%d/%d\n", ROWS, ROWS - planar - invalid,
           planar, invalid, sep[0], sep[1], sep[2]);
    return invalid && planar && invalid + planar < ROWS && low && high &&
           sep[0] && sep[1] && sep[2];
}

// Check every possible tail length, including empty input and a full block.
static bool check_tails(const Engine *engine)
{
    for (size_t count = 0; count < PREFIXES; ++count) {
        for (int j = 0; j < OUTPUTS; ++j)
            for (size_t i = 0; i < count + 8; ++i) result.col[j][i] = INT64_MAX;
        engine->run(&inputs, &result, count);
        if (!compare(&expected, &result, 0, count, engine->name)) return false;
        for (int j = 0; j < OUTPUTS; ++j)
            for (size_t i = count; i < count + 8; ++i)
                if (result.col[j][i] != INT64_MAX) return false;
    }
    return true;
}

// Flip every bit of each field in every full-width lane and in the final tail.
static int inject_faults(const Outputs *truth, Outputs *got)
{
    int faults = 0;
    const size_t rows[] = {0, 1, 2, 3, 4, 5, 6, 7, ROWS - 3, ROWS - 2, ROWS - 1};
    for (size_t k = 0; k < sizeof rows / sizeof *rows; ++k) {
        const size_t i = rows[k];
        for (int j = 0; j < OUTPUTS; ++j) {
            for (int bit = 0; bit < 64; ++bit) {
                const int64_t mask = bit == 63 ? INT64_MIN : INT64_C(1) << bit;
                got->col[j][i] ^= mask;
                if (compare(truth, got, i, i + 1, NULL)) return -1;
                got->col[j][i] ^= mask;
                ++faults;
            }
        }
    }
    return faults;
}

static int by_time(const void *a, const void *b)
{
    const double x = *(const double *)a, y = *(const double *)b;
    return (x > y) - (x < y);
}

// Process CPU time per row, excluding parsing and comparison. Rotate test order.
static bool benchmark(Engine *engines, int n)
{
    for (int round = 0; round < ROUNDS; ++round) {
        for (int j = 0; j < n; ++j) {
            Engine *e = &engines[(j + round) % n];
            Kernel volatile invoke = e->run;
            invoke(&inputs, &result, ROWS);
            const clock_t start = clock();
            for (int k = 0; k < REPEATS; ++k) invoke(&inputs, &result, ROWS);
            const clock_t end = clock();
            if (start == (clock_t)-1 || end == (clock_t)-1 || end <= start) return false;
            e->times[round] = 1e9 * (double)(end - start) / CLOCKS_PER_SEC / REPEATS / ROWS;
            if (!compare(&expected, &result, 0, ROWS, e->name)) return false;
        }
    }
    printf("benchmark median of %d rounds, %d batches/round, %d rows/batch\n",
           ROUNDS, REPEATS, ROWS);
    for (int j = 0; j < n; ++j) {
        qsort(engines[j].times, ROUNDS, sizeof(double), by_time);
        const double ns = engines[j].times[ROUNDS / 2];
        printf("%-8s %7.3f ns/row %8.2f Mrows/s speedup=%.3fx\n",
               engines[j].name, ns, 1000.0 / ns, engines[0].times[ROUNDS / 2] / ns);
    }
    return true;
}

int main(int argc, char **argv)
{
    if (argc != 2 && !(argc == 3 && strcmp(argv[2], "--bench") == 0)) {
        fprintf(stderr, "usage: %s data/native.jsonl [--bench]\n", argv[0]);
        return EXIT_FAILURE;
    }
    FILE *file = fopen(argv[1], "rb");
    if (!file) {
        perror(argv[1]);
        return EXIT_FAILURE;
    }
    const bool loaded = read_data(file);
    if (fclose(file) || !loaded) {
        fprintf(stderr, "Expected %d newline-terminated arrays\n", ROWS);
        return EXIT_FAILURE;
    }
    Engine engines[3] = {{"scalar", scalar, {0}}};
    int n = 1;
#if X86_TARGETS
    __builtin_cpu_init();
    if (__builtin_cpu_supports("avx2")) engines[n++] = (Engine){"AVX2", avx2, {0}};
    if (__builtin_cpu_supports("avx512f")) engines[n++] = (Engine){"AVX-512F", avx512f, {0}};
#endif
    const int malformed = parser_mutations();
    if (malformed < 0) {
        fputs("Malformed input accepted\n", stderr);
        return EXIT_FAILURE;
    }
    printf("native dispatch=%s engines=%d parser_mutations=%d\n", engines[n - 1].name, n, malformed);
    for (int j = 0; j < n; ++j) {
        const char *name = engines[j].name;
        const Outputs *truth = j == 0 ? &expected : &reference;
        if (!check_tails(&engines[j])) {
            fprintf(stderr, "%s failed a tail check\n", name);
            return EXIT_FAILURE;
        }
        memset(&result, 0xa5, sizeof result);
        engines[j].run(&inputs, &result, ROWS);
        if (!compare(truth, &result, 0, ROWS, name)) return EXIT_FAILURE;
        if (j == 0) {
            if (!check_laws(&result)) return EXIT_FAILURE;
            reference = result;
        }
        const int faults = inject_faults(truth, &result);
        if (faults < 0) {
            fprintf(stderr, "%s missed an output mutation\n", name);
            return EXIT_FAILURE;
        }
        printf("%-8s outputs=%d differing_bits=0 prefix_tests=%d mutations_rejected=%d\n",
               name, OUTPUTS * ROWS, PREFIXES, faults);
    }
    if (argc == 3 && !benchmark(engines, n)) return EXIT_FAILURE;
    return EXIT_SUCCESS;
}
