#include "kernels.h"

#include <float.h>
#include <inttypes.h>
#include <math.h>
#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

enum { PATTERNS = 1 << 16, BINS = 33 };
static int64_t bits[PATTERNS];
static couplings batches[N_MAX + 1];
static size_t valid[N_MAX + 1];
static const engine *engines[3];
static size_t engines_count;
static int mutations;
static bool dump;

static void require(bool condition, const char *message)
{
    if (!condition) {
        fprintf(stderr, "FAIL %s\n", message);
        exit(EXIT_FAILURE);
    }
}

/* Bound the scaled integer trace by 2(p^2+q^2)^n before any product.
   A batch tail repeats the last admissible pair only for vector alignment. */
static bool fits(int a, int n)
{
    int64_t bound = INT64_MAX / 2;
    while (n-- > 0)
        bound /= a;
    return bound >= 1;
}

static void prepare(void)
{
    for (int i = 0; i < PATTERNS; ++i)
        bits[i] = i;
    for (int n = 2; n <= N_MAX; ++n) {
        couplings *x = &batches[n];
        for (int p = 2; p <= P_MAX; ++p)
            for (int q = 1; q < p; ++q)
                if (fits(p * p + q * q, n)) {
                    require(x->count < BLOCK, "coupling capacity");
                    x->p[x->count] = p;
                    x->q[x->count++] = q;
                }
        valid[n] = x->count;
        require(valid[n] != 0, "empty batch");
        while (x->count % 8 != 0) {
            x->p[x->count] = x->p[valid[n] - 1];
            x->q[x->count] = x->q[valid[n] - 1];
            ++x->count;
        }
    }
}

/* Poison with a negative value outside every result range before each
   kernel call so a missed store cannot inherit a previous valid output. */
static bool equal(const results *a, const results *b, size_t size, int fields)
{
    for (int k = 0; k < fields; ++k)
        if (memcmp(a->field[k], b->field[k], size * sizeof(int64_t)))
            return false;
    return true;
}

static void compare(const results *ref, results *out, size_t count, int fields,
                    bool inject, const char *backend, const char *kernel)
{
    if (!equal(ref, out, count, fields)) {
        fprintf(stderr, "FAIL %s %s output mismatch\n", backend, kernel);
        exit(EXIT_FAILURE);
    }
    if (inject) {
        for (int k = 0; k < fields; ++k) {
            int64_t *word = &out->field[k][count - 1];
            *word ^= INT64_C(1) << (k * 10);
            require(!equal(ref, out, count, fields), "mutation escaped");
            ++mutations;
            *word ^= INT64_C(1) << (k * 10);
        }
    }
}

static int spin(int state, int site)
{
    return 1 - 2 * ((state >> site) & 1);
}

/* Independent row-by-row scalar oracles. */
static void spin_oracle(int width, int start, results *ref)
{
    for (int i = 0; i < BLOCK; ++i) {
        int state = start + i, energy = 0, mag = 0;
        for (int row = 0; row < 4; ++row) {
            for (int col = 0; col < width; ++col) {
                int s = spin(state, row * width + col);
                mag += s;
                energy -= s * spin(state, row * width + (col + 1) % width);
                energy -= s * spin(state, (row + 1) % 4 * width + col);
            }
        }
        ref->field[0][i] = energy;
        ref->field[1][i] = mag;
    }
}

static void loop_oracle(int width, int start, int seam, results *ref)
{
    for (int i = 0; i < BLOCK; ++i) {
        int h = start + i, odd = 0, count = 0;
        for (int col = 0; col < width; ++col) {
            int above = (seam >> col) & 1;
            for (int row = 0; row < 4; ++row) {
                int site = row * width + col;
                int right = (h >> site) & 1;
                int left = (h >> (row * width + (col + width - 1) % width)) & 1;
                int incident = left + right + above;
                int down = row == 3 ? (seam >> col) & 1 : incident % 2;
                odd += ((incident + down) % 2) << site;
                count += right + down;
                above = down;
            }
        }
        ref->field[0][i] = odd;
        ref->field[1][i] = count;
    }
}

/* Coefficients of (1+t)^(2n-k) (1-t)^k. The absolute convolution
   sum is at most 2^(n+1) 2^(2n) <= 2^49. */
static bool expansion(int n, const int64_t spins[BINS], const int64_t loops[BINS])
{
    int64_t choose[BINS][BINS] = {{1}};
    for (int i = 1; i <= 2 * n; ++i) {
        choose[i][0] = 1;
        for (int j = 1; j <= i; ++j)
            choose[i][j] = choose[i - 1][j - 1] + choose[i - 1][j];
    }
    int64_t coeff[BINS] = {0};
    for (int k = 0; k <= 2 * n; ++k)
        for (int i = 0; i <= k; ++i)
            for (int j = 0; j <= 2 * n - k; ++j)
                coeff[i + j] += (i % 2 ? -1 : 1) * loops[k] * choose[k][i]
                              * choose[2 * n - k][j];
    for (int h = 0; h <= 2 * n; ++h)
        if (coeff[h] != spins[h] * (1 << n))
            return false;
    return true;
}

static void verify_torus(int width)
{
    int n = width * 4, states = 1 << n, seams = 1 << width, even = 0;
    int64_t spins[BINS] = {0}, loops[BINS] = {0};
    results ref, out;
    for (int start = 0; start < states; start += BLOCK) {
        spin_oracle(width, start, &ref);
        for (size_t j = 0; j < engines_count; ++j) {
            memset(&out, 0xa5, sizeof out);
            engines[j]->spins(width, bits + start, &out);
            compare(&ref, &out, BLOCK, 2, start == 0, engines[j]->name, "spins");
        }
        for (int i = 0; i < BLOCK; ++i)
            ++spins[n + out.field[0][i] / 2];
        for (int s = 0; s < seams; ++s) {
            loop_oracle(width, start, s, &ref);
            for (size_t j = 0; j < engines_count; ++j) {
                memset(&out, 0xa5, sizeof out);
                engines[j]->loops(width, bits + start, s, &out);
                compare(&ref, &out, BLOCK, 2, start == 0 && s == 0,
                        engines[j]->name, "loops");
            }
            for (int i = 0; i < BLOCK; ++i) {
                if (out.field[0][i] == 0) {
                    ++even;
                    ++loops[out.field[1][i]];
                }
            }
        }
    }
    require(even == 2 * states, "cycle space dimension");
    require(expansion(n, spins, loops), "Laurent coefficients");
    ++loops[4];
    require(!expansion(n, spins, loops), "loop coefficient mutation escaped");
    ++mutations;
    --loops[4];
    if (dump) {
        for (int k = 0; k <= 2 * n; ++k)
            printf("hist %d %d %" PRId64 " %" PRId64 "\n", n, k, spins[k], loops[k]);
    } else {
        printf("torus=%dx4 spins=%d candidates=%d cycles=%d coefficient_residual=0\n",
               width, states, states * seams, even);
    }
}

static int64_t power(int64_t x, int n)
{
    int64_t z = 1;
    for (; n > 0; n /= 2) {
        if (n % 2)
            z *= x;
        if (n > 1)
            x *= x;
    }
    return z;
}

static void verify_algebra(void)
{
    size_t checked = 0;
    results ref, out;
    for (int n = 2; n <= N_MAX; ++n) {
        const couplings *x = &batches[n];
        for (int r = 0; r <= n; ++r) {
            for (size_t i = 0; i < x->count; ++i) {
                int64_t d = power(x->p[i], 2), f = power(x->q[i], 2);
                int64_t a = d + f, b = d - f;
                ref.field[OPEN_Z][i] = power(a, r);
                ref.field[OPEN_PAIR][i] = power(b, r);
                ref.field[PARTITION][i] = power(a, n) + power(b, n);
                ref.field[CORRELATION][i] = power(a, n - r) * power(b, r)
                                          + power(b, n - r) * power(a, r);
                ref.field[DUAL][i] = 4 * d * f * (d * d - f * f);
                ref.field[RESIDUAL][i] = 0;
            }
            for (size_t j = 0; j < engines_count; ++j) {
                memset(&out, 0xa5, sizeof out);
                engines[j]->algebra(x, n, r, &out);
                compare(&ref, &out, x->count, CHANNELS, n == 2 && r == 1,
                        engines[j]->name, "algebra");
            }
            checked += valid[n];
        }
    }
    if (!dump)
        printf("algebra=%zu residual=0\n", checked);
}

static void overflow_witness(void)
{
    require(FLT_RADIX == 2 && FLT_MANT_DIG == 24 && FLT_MAX_EXP == 128 &&
            sizeof(float) == 4, "requires binary32");
    volatile float plus = 3.0f + 1.0f / 3.0f, minus = 3.0f - 1.0f / 3.0f;
    volatile float p = 1.0f, m = 1.0f;
    for (int i = 0; i < 99; ++i) {
        p *= plus;
        m *= minus;
    }
    volatile float z = p * plus + m * minus, pair = p * minus + m * plus;
    volatile float ratio = pair / z;
    require(isinf(z) && z > 0 && isinf(pair) && pair > 0 && isnan(ratio),
            "binary32 overflow witness");
    if (!dump)
        puts("binary32 x=3 n=100 Z=+inf pair(r=1)=+inf correlation=NaN");
}

static volatile int64_t sink;

enum kernel { SPINS, LOOPS, ALGEBRA };

static void sweep(const engine *e, enum kernel which)
{
    results out;
    if (which == ALGEBRA) {
        for (int n = 2; n <= N_MAX; ++n)
            for (int r = 0; r <= n; ++r) {
                e->algebra(&batches[n], n, r, &out);
                sink ^= out.field[PARTITION][0] ^ out.field[RESIDUAL][0];
            }
        return;
    }
    for (int w = 3; w <= 4; ++w)
        for (int start = 0; start < (1 << (4 * w)); start += BLOCK)
            if (which == SPINS) {
                e->spins(w, bits + start, &out);
                sink ^= out.field[0][0];
            } else {
                for (int s = 0; s < (1 << w); ++s) {
                    e->loops(w, bits + start, s, &out);
                    sink ^= out.field[1][0];
                }
            }
}

static double elapsed(const engine *e, enum kernel which, int repetitions)
{
    clock_t begin = clock();
    for (int i = 0; i < repetitions; ++i)
        sweep(e, which);
    clock_t end = clock();
    require(begin != (clock_t)-1 && end >= begin, "process clock");
    return (double)(end - begin) / CLOCKS_PER_SEC;
}

static void benchmark(enum kernel which, const char *label)
{
    enum { ROUNDS = 7 };
    double seconds[3][ROUNDS];
    int reps[3];
    for (size_t i = 0; i < engines_count; ++i) {
        reps[i] = 1;
        while (elapsed(engines[i], which, reps[i]) < 0.02) {
            require(reps[i] < 1000000, "clock resolution");
            reps[i] *= 2;
        }
    }
    for (int sample = 0; sample < ROUNDS; ++sample) {
        for (size_t i = 0; i < engines_count; ++i) {
            double t = elapsed(engines[i], which, reps[i]) / reps[i];
            require(t > 0, "zero duration");
            int k = sample;
            while (k > 0 && seconds[i][k - 1] > t) {
                seconds[i][k] = seconds[i][k - 1];
                --k;
            }
            seconds[i][k] = t;
        }
    }
    for (size_t i = 0; i < engines_count; ++i) {
        double median = seconds[i][ROUNDS / 2];
        printf("bench %s %s median_us=%.2f speedup=%.2fx\n",
               label, engines[i]->name, 1e6 * median, seconds[0][ROUNDS / 2] / median);
    }
}

int main(int argc, char **argv)
{
    dump = argc == 2 && strcmp(argv[1], "--dump") == 0;
    bool bench = argc == 2 && strcmp(argv[1], "--bench") == 0;
    require(argc == 1 || dump || bench, "usage: ising [--dump|--bench]");
    engines_count = available(engines);
    prepare();
    verify_torus(3);
    verify_torus(4);
    verify_algebra();
    overflow_witness();
    require(mutations == 2 + 14 * (int)engines_count, "mutation coverage");
    if (!dump) {
        for (size_t i = 0; i < engines_count; ++i)
            printf("%s differing_bits=0\n", engines[i]->name);
        printf("native PASS mutations=%d\n", mutations);
    }
    if (bench) {
        benchmark(SPINS, "spins");
        benchmark(LOOPS, "loops");
        benchmark(ALGEBRA, "algebra");
    }
    return EXIT_SUCCESS;
}
