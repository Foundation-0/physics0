#define _POSIX_C_SOURCE 200809L
#include "dense.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

enum { BLOCKS = DENSE_CASES / LANES, SAMPLES = 7, REPEATS = 512 };
static Batch left[BLOCKS], right[BLOCKS], reference[BLOCKS], result[BLOCKS];

static int64_t draw(uint64_t *seed, int bits)
{
    *seed = *seed * UINT64_C(6364136223846793005) + 1;
    return (int64_t)(*seed >> (63 - bits)) - (INT64_C(1) << bits);
}

static void prepare(void)
{
    uint64_t seed = 97;
    for (int n = 0; n < BLOCKS; ++n) {
        for (int i = 0; i < DIM; ++i) {
            for (int j = 0; j < DIM; ++j) {
                Entry *a = &left[n].at[i][j], *b = &right[n].at[i][j];
                for (int l = 0; l < LANES; ++l) {
                    int bits = (l % 2 == 0) ? 42 : 15;
                    a->re[l] = draw(&seed, bits);
                    a->im[l] = draw(&seed, bits);
                    b->re[l] = draw(&seed, 57 - bits);
                    b->im[l] = draw(&seed, 57 - bits);
                }
            }
        }
    }

    /* Independent three-multiply formula for each outer product.
       |ac|, |bd| <= 2^57, |(a+b)(c+d)| <= 2^59. */
    memset(reference, 0, sizeof reference);
    for (int n = 0; n < BLOCKS; ++n) {
        for (int k = 0; k < DIM; ++k) {
            for (int i = 0; i < DIM; ++i) {
                for (int j = 0; j < DIM; ++j) {
                    Entry *x = &left[n].at[i][k], *y = &right[n].at[k][j];
                    Entry *z = &reference[n].at[i][j];
                    for (int l = 0; l < LANES; ++l) {
                        int64_t a = x->re[l], b = x->im[l], c = y->re[l], d = y->im[l];
                        int64_t ac = a * c, bd = b * d;
                        z->re[l] += ac - bd;
                        z->im[l] += (a + b) * (c + d) - ac - bd;
                    }
                }
            }
        }
    }
}

static void sweep(Multiply multiply)
{
    for (int n = 0; n < BLOCKS; ++n)
        multiply(&left[n], &right[n], &result[n]);
}

bool dense(Multiply multiply, bool inject)
{
    prepare();
    memset(result, 0xa5, sizeof result);
    sweep(multiply);
    if (inject)
        result[BLOCKS - 1].at[2][3].im[LANES - 1] ^= INT64_C(1) << 47;
    return memcmp(result, reference, sizeof result) == 0;
}

static uint64_t now_ns(void)
{
    struct timespec ts;
    if (clock_gettime(CLOCK_MONOTONIC, &ts) != 0) {
        perror("clock_gettime");
        exit(EXIT_FAILURE);
    }
    return (uint64_t)ts.tv_sec * UINT64_C(1000000000) + (uint64_t)ts.tv_nsec;
}

static int compare_time(const void *a, const void *b)
{
    uint64_t x = *(const uint64_t *)a, y = *(const uint64_t *)b;
    return (x > y) - (x < y);
}

bool benchmark(const Engine engines[], int count)
{
    uint64_t times[MAX_ENGINES][SAMPLES];
    prepare();
    for (int e = 0; e < count; ++e)
        sweep(engines[e].mul);

    /* Rotate the order. Read the function pointer through volatile to keep
       repeated sweeps observable even with whole-program optimization. */
    for (int s = 0; s < SAMPLES; ++s) {
        for (int t = 0; t < count; ++t) {
            int e = (t + s) % count;
            Multiply volatile multiply = engines[e].mul;
            uint64_t start = now_ns();
            for (int n = 0; n < REPEATS; ++n)
                sweep(multiply);
            times[e][s] = now_ns() - start;
            if (times[e][s] == 0 || memcmp(result, reference, sizeof result) != 0)
                return false;
        }
    }
    printf("dense benchmark: %d samples of %d matrices\n", SAMPLES, REPEATS * DENSE_CASES);
    for (int e = 0; e < count; ++e) {
        qsort(times[e], SAMPLES, sizeof(uint64_t), compare_time);
        double median = (double)times[e][SAMPLES / 2];
        printf("%s median=%.2f ns/matrix speedup=%.3fx\n", engines[e].name,
               median / (REPEATS * DENSE_CASES), times[0][SAMPLES / 2] / median);
    }
    return true;
}
