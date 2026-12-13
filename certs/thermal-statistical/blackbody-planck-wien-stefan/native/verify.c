#define _POSIX_C_SOURCE 200809L
#include "kernel.h"

#include <gmp.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

enum { GRID = ROWS - 4, DEGREE = 32 };
static const int64_t peak_left[] = {28214393, 49651142};

static Spectra spectra;
static States states;
static Result reference, candidate;
static Engine engines[MAX_ENGINES];
static int count;

static void require(int ok, const char *test, int row)
{
    if (!ok) {
        fprintf(stderr, "FAIL %s (row %d)\n", test, row);
        exit(EXIT_FAILURE);
    }
}

static void ratio(mpq_t x, unsigned long p, unsigned long q)
{
    mpq_set_ui(x, p, q);
    mpq_canonicalize(x);
}

/* Bound exp(p/q) before reducing to fixed-denominator intervals. */
static void enclose(int i)
{
    unsigned long p = (unsigned long)spectra.p[i];
    unsigned long q = (unsigned long)spectra.q[i];
    unsigned long den = q * (DEGREE + 2);
    require(p > 0 && p < den, "Taylor domain", i);

    mpq_t sum, term, factor;
    mpz_t z;
    mpq_inits(sum, term, factor, NULL);
    mpz_init(z);
    ratio(sum, 1, 1);
    ratio(term, 1, 1);
    for (int k = 1; k <= DEGREE; ++k) {
        ratio(factor, p, k * q);
        mpq_mul(term, term, factor);
        mpq_add(sum, sum, term);
    }

    mpz_mul_ui(z, mpq_numref(sum), SCALE);
    mpz_fdiv_q(z, z, mpq_denref(sum));
    require(mpz_fits_sint_p(z), "low bound width", i);
    spectra.lo[i] = mpz_get_si(z);

    ratio(factor, p, (DEGREE + 1) * q);
    mpq_mul(term, term, factor);
    ratio(factor, den, den - p);
    mpq_mul(term, term, factor);
    mpq_add(sum, sum, term);

    mpz_mul_ui(z, mpq_numref(sum), SCALE);
    mpz_cdiv_q(z, z, mpq_denref(sum));
    require(mpz_fits_sint_p(z), "high bound width", i);
    spectra.hi[i] = mpz_get_si(z);
    require(spectra.hi[i] <= INT32_MAX - SCALE, "mutation headroom", i);
    mpq_clears(sum, term, factor, NULL);
    mpz_clear(z);
}

static int64_t cube(int64_t t)
{
    return t * t * t;
}

static void prepare(void)
{
    for (int i = 0; i < ROWS; ++i) {
        if (i < GRID) {
            spectra.p[i] = i + 1;
            spectra.q[i] = 820;
            spectra.m[i] = (i % 2 == 0 && i + 1 <= 3 * 820) ? 3 : 5;
        } else {
            int j = i - GRID;
            spectra.p[i] = peak_left[j / 2] + j % 2;
            spectra.q[i] = SCALE;
            spectra.m[i] = 3 + 2 * (j / 2);
        }
        require(spectra.m[i] * spectra.q[i] >= spectra.p[i], "peak sign domain", i);
        enclose(i);

        /* Cartesian product of T1, T2, volume scale and a/3. */
        int64_t t = i % 16 + 1, z = i / 16 % 16 + 1;
        int64_t scale = i / 256 % 4 + 1, b = i / 1024 + 1;
        int64_t v = scale * cube(z);
        states.temp[i] = t;
        states.temp2[i] = z;
        states.volume[i] = v;
        states.volume2[i] = scale * cube(t);
        states.pressure[i] = b * t * cube(t);
        states.density[i] = 3 * b * t * cube(t);
        states.energy[i] = states.density[i] * v;
        states.entropy[i] = 4 * b * v * cube(t);
        require(states.entropy[i] < INT32_MAX, "entropy headroom", i);
    }
}

static int side(int i)
{
    int64_t left = peak_left[(spectra.m[i] - 3) / 2];
    int64_t x = spectra.p[i] * SCALE;
    if (x <= spectra.q[i] * left)
        return RISING;
    require(x >= spectra.q[i] * (left + 1), "sample inside bracket", i);
    return FALLING;
}

static void compare(int gas)
{
    _Static_assert(sizeof(Result) == 5 * ROWS * sizeof(int64_t), "dense results");
    memset(&reference, 0, sizeof reference);
    if (gas)
        engines[0].gas(&states, &reference);
    else
        engines[0].spectrum(&spectra, &reference);
    for (int k = 1; k < count; ++k) {
        memset(&candidate, 0xff, sizeof candidate);
        if (gas)
            engines[k].gas(&states, &candidate);
        else
            engines[k].spectrum(&spectra, &candidate);
        if (memcmp(&candidate, &reference, sizeof reference)) {
            fprintf(stderr, "FAIL %s %s bit mismatch\n", engines[k].name,
                    gas ? "gas" : "spectrum");
            exit(EXIT_FAILURE);
        }
    }
}

static int test_spectra(void)
{
    compare(0);
    for (int i = 0; i < ROWS; ++i)
        require(reference.bits[i] == (SANDWICH | side(i)), "sandwich and peak", i);

    /* Strictness at equality, one predicate per fault class. */
    Spectra clean = spectra;
    const int fail[] = {POSITIVE, ORDERED, WIEN, CLASSICAL};
    int rejects = 0;
    for (int j = 0; j < 4; ++j) {
        for (int i = 0; i < ROWS; ++i) {
            switch (fail[j]) {
            case POSITIVE:  spectra.lo[i] = SCALE; break;
            case ORDERED:   spectra.hi[i] = spectra.lo[i]; break;
            case WIEN:      spectra.hi[i] = spectra.lo[i] + SCALE; break;
            case CLASSICAL: spectra.lo[i] = SCALE + SCALE * spectra.p[i] / spectra.q[i]; break;
            }
        }
        compare(0);
        for (int i = 0; i < ROWS; ++i) {
            require(!(reference.bits[i] & fail[j]), "missed spectral fault", i);
            ++rejects;
        }
        spectra = clean;
    }

    /* Shift both bounds by 0.001 in the direction that reverses the
       derivative. All four sandwich predicates should still hold. */
    for (int i = GRID; i < ROWS; ++i) {
        int shift = side(i) == RISING ? -SCALE / 1000 : SCALE / 1000;
        spectra.lo[i] += shift;
        spectra.hi[i] += shift;
    }
    compare(0);
    spectra = clean;
    for (int i = GRID; i < ROWS; ++i) {
        int opposite = side(i) == RISING ? FALLING : RISING;
        require(reference.bits[i] == (SANDWICH | opposite), "missed endpoint fault", i);
        ++rejects;
    }

    /* A zero margin at either endpoint cannot certify a derivative sign.
       Set x = m - 1/2 and put exactly 2m on one edge of the interval. */
    for (int i = GRID; i < ROWS; ++i) {
        spectra.q[i] = 2;
        spectra.p[i] = 2 * spectra.m[i] - 1;
        spectra.lo[i] = 2 * spectra.m[i] * SCALE - (i % 2);
        spectra.hi[i] = spectra.lo[i] + 1;
    }
    compare(0);
    spectra = clean;
    for (int i = GRID; i < ROWS; ++i) {
        require(reference.bits[i] == SANDWICH, "non-strict derivative", i);
        ++rejects;
    }
    return rejects;
}

static int test_gas(void)
{
    compare(1);
    for (int i = 0; i < ROWS; ++i)
        require(reference.bits[i] == THERMO, "thermodynamic residual", i);

    const struct {
        int64_t *field;
        int broken;
    } faults[] = {
        {states.pressure, DENSITY | GIBBS},
        {states.density, DENSITY},
        {states.energy, ENTROPY | GIBBS},
        {states.entropy, ENTROPY | GIBBS},
        {states.volume, GIBBS | ADIABAT},
        {states.temp, ENTROPY | GIBBS | ADIABAT},
        {states.volume2, ADIABAT},
        {states.temp2, ADIABAT}
    };
    int rejects = 0;
    for (size_t j = 0; j < sizeof faults / sizeof faults[0]; ++j) {
        for (int i = 0; i < ROWS; ++i)
            ++faults[j].field[i];
        compare(1);
        for (int i = 0; i < ROWS; ++i) {
            require(reference.bits[i] == (THERMO ^ faults[j].broken),
                    "wrong gas fault signature", i);
            --faults[j].field[i];
            ++rejects;
        }
    }
    return rejects;
}

static double now(void)
{
    struct timespec t;
    require(clock_gettime(CLOCK_MONOTONIC, &t) == 0, "clock", -1);
    return t.tv_sec + 1e-9 * t.tv_nsec;
}

static int ascending(const void *a, const void *b)
{
    double x = *(const double *)a, y = *(const double *)b;
    return (x > y) - (x < y);
}

static void benchmark(int gas)
{
    enum { SAMPLES = 9, REPEATS = 512 };
    double elapsed[MAX_ENGINES][SAMPLES];
    compare(gas);
    for (int j = 0; j < SAMPLES; ++j) {
        for (int t = 0; t < count; ++t) {
            int k = (t + j) % count;
            double start = now();
            if (gas) {
                for (int n = 0; n < REPEATS; ++n)
                    engines[k].gas(&states, &candidate);
            } else {
                for (int n = 0; n < REPEATS; ++n)
                    engines[k].spectrum(&spectra, &candidate);
            }
            elapsed[k][j] = (now() - start) * 1e9 / (ROWS * REPEATS);
            require(!memcmp(&reference, &candidate, sizeof reference), "timed results", -1);
        }
    }
    for (int k = 0; k < count; ++k) {
        qsort(elapsed[k], SAMPLES, sizeof(double), ascending);
        double median = elapsed[k][SAMPLES / 2];
        printf("bench %-8s %-7s %.3f ns/row speedup=%.2fx\n",
               gas ? "gas" : "spectrum", engines[k].name, median,
               elapsed[0][SAMPLES / 2] / median);
    }
}

int main(int argc, char **argv)
{
    if (argc > 2 || (argc == 2 && strcmp(argv[1], "--bench"))) {
        fprintf(stderr, "usage: %s [--bench]\n", argv[0]);
        return EXIT_FAILURE;
    }
    count = available(engines);
    prepare();
    int spectral = test_spectra();
    int gas = test_gas();
    printf("native PASS spectra=%d peak_endpoints=4 states=%d rejected=%d engines=",
           ROWS, ROWS, spectral + gas);
    for (int k = 0; k < count; ++k)
        printf("%s%s", k ? "," : "", engines[k].name);
    printf(" differing_bits=%s\n", count > 1 ? "0" : "n/a");
    if (argc == 2) {
        benchmark(0);
        benchmark(1);
    }
    return EXIT_SUCCESS;
}
