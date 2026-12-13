#include "engine.h"

#include <inttypes.h>
#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static Inputs data;
static Results expected, observed;

enum {
    MAX_H = 64, MAX_Q = 1 << 21, MAX_G = 1 << 24, MAX_K = 1 << 20,
    MAX_JET = 256, MAX_T = 1 << 27, MAX_TX = 1 << 29
};
static const int64_t lower[INPUTS] = {
    1, 1, 1, 1, 1, 1, -MAX_JET, -MAX_JET, -MAX_JET, -MAX_JET, -MAX_JET, -MAX_T, -MAX_TX
};
static const int64_t upper[INPUTS] = {
    MAX_H, MAX_H, MAX_Q, MAX_G, MAX_K, MAX_K,
    MAX_JET, MAX_JET, MAX_JET, MAX_JET, MAX_JET, MAX_T, MAX_TX
};

static void reject(const char *message)
{
    fprintf(stderr, "native failure: %s\n", message);
    exit(EXIT_FAILURE);
}

/* Validate before arithmetic, including for non-solutions in the fault tests. */
static bool in_range(size_t n)
{
    if (n > ROWS)
        return false;
    for (int j = 0; j < INPUTS; ++j)
        for (size_t i = 0; i < n; ++i)
            if (data.x[j][i] < lower[j] || data.x[j][i] > upper[j])
                return false;
    return true;
}

static int64_t draw(uint32_t limit)
{
    static uint32_t state = UINT32_C(0x2c17b5e9);
    state ^= state << 13;
    state ^= state >> 17;
    state ^= state << 5;
    return state % limit;
}

/* Distinct depths with integer velocities q/a, q/b and integer gravity. */
static void generate(void)
{
    for (size_t i = 0; i < ROWS; ++i) {
        int64_t a = 1 + draw(MAX_H - 1);
        int64_t b = a + 1 + draw(MAX_H - a);
        int64_t scale = 1 + draw(4);
        int64_t l = 1 + draw(MAX_K - 1);
        int64_t k = l + 1 + draw(MAX_K - l);
        if (i < 4 || i == ROWS - 1) {
            a = i % 2 ? 1 : MAX_H - 1;
            b = MAX_H;
            scale = 4;
            k = MAX_K;
            l = i % 2 ? 1 : MAX_K - 1;
        }
        data.x[H1][i] = a;
        data.x[H2][i] = b;
        data.x[Q][i] = scale*a*b*(a+b);
        data.x[G][i] = 2*scale*data.x[Q][i];
        data.x[K1][i] = k;
        data.x[K2][i] = l;
        for (int j = V; j <= VXXXX; ++j)
            data.x[j][i] = i < 4 ? (i < 2 ? MAX_JET : -MAX_JET)
                                  : draw(2*MAX_JET+1) - MAX_JET;
        if (i % 2 == 0) {
            const int64_t v = data.x[V][i], x = data.x[VX][i];
            data.x[VT][i] = 6*v*v*x - data.x[VXXX][i];
            data.x[VTX][i] = 6*(2*v*x*x + v*v*data.x[VXX][i]) - data.x[VXXXX][i];
        } else {
            data.x[VT][i] = i < 4 ? (i == 1 ? -MAX_T : MAX_T) : draw(2*MAX_T+1) - MAX_T;
            data.x[VTX][i] = i < 4 ? (i == 1 ? MAX_TX : -MAX_TX) : draw(2*MAX_TX+1) - MAX_TX;
        }
    }
}

/* Reference via the difference of momentum fluxes and factored Froude
   margins. Expand the interaction and the common Miura polynomial directly. */
static void oracle(size_t n)
{
    if (!in_range(n))
        reject("out-of-range input");
    for (size_t i = 0; i < n; ++i) {
        const int64_t a = data.x[H1][i], b = data.x[H2][i], d = b-a;
        const int64_t q = data.x[Q][i], g = data.x[G][i];
        const int64_t flux = b*(2*q*q + g*a*a*a) - a*(2*q*q + g*b*b*b);
        const int64_t r = d ? flux/d : 2*(q*q - g*a*a*a);
        expected.y[BELANGER][i] = r;
        expected.y[SUPER][i] = (g*a*d*(2*a+b) + r)/2;
        expected.y[SUB][i] = (g*b*d*(a+2*b) - r)/2;
        expected.y[CUBE][i] = b*b*b - 3*a*b*b + 3*a*a*b - a*a*a;
        expected.y[HEAD][i] = (b*b - a*a)*r;

        const int64_t k = data.x[K1][i], l = data.x[K2][i];
        const int64_t s = k*k + l*l;
        expected.y[NUM][i] = s - 2*k*l;
        expected.y[DEN][i] = s + 2*k*l;
        expected.y[AMP1][i] = 2*(k*k);
        expected.y[AMP2][i] = 2*(l*l);
        expected.y[SPEED1][i] = 2*expected.y[AMP1][i];
        expected.y[SPEED2][i] = 2*expected.y[AMP2][i];

        const int64_t v = data.x[V][i], x = data.x[VX][i], xx = data.x[VXX][i];
        const int64_t rate = 2*v*(data.x[VT][i] + data.x[VXXX][i])
                           + data.x[VTX][i] + data.x[VXXXX][i]
                           - 12*v*v*v*x - 6*v*v*xx - 12*v*x*x;
        expected.y[KDV][i] = rate;
        expected.y[MIURA][i] = rate;
    }
}

static bool certified(const Results *r, size_t i)
{
    const int64_t k = data.x[K1][i], l = data.x[K2][i];
    return r->y[BELANGER][i] == 0 && r->y[HEAD][i] == 0
        && r->y[SUPER][i] > 0 && r->y[SUB][i] > 0 && r->y[CUBE][i] > 0
        && r->y[NUM][i] > 0 && r->y[NUM][i] < r->y[DEN][i]
        && r->y[SPEED1][i] > r->y[SPEED2][i]
        && r->y[SPEED1][i] == 2*r->y[AMP1][i]
        && r->y[SPEED2][i] == 2*r->y[AMP2][i]
        && k*r->y[SPEED1][i] == 4*k*k*k
        && l*r->y[SPEED2][i] == 4*l*l*l
        && r->y[KDV][i] == r->y[MIURA][i]
        && (i % 2 || r->y[MIURA][i] == 0);
}

static bool identical(size_t begin, size_t end)
{
    for (int j = 0; j < OUTPUTS; ++j)
        if (memcmp(&observed.y[j][begin], &expected.y[j][begin],
                   (end-begin)*sizeof(int64_t)) != 0)
            return false;
    return true;
}

static void verify(const Engine *engine, size_t begin, size_t end, bool valid)
{
    const int64_t guard = INT64_C(0x5a5a5a5a5a5a5a5a);
    for (int j = 0; j < OUTPUTS; ++j)
        memset(observed.y[j], 0x5a, (end + 8)*sizeof(int64_t));
    engine->jump(&data, &observed, begin, end);
    engine->wave(&data, &observed, begin, end);
    if (!identical(begin, end)) {
        for (int j = 0; j < OUTPUTS; ++j)
            for (size_t i = begin; i < end; ++i)
                if (observed.y[j][i] != expected.y[j][i]) {
                    fprintf(stderr, "%s field=%d row=%zu expected=%" PRId64
                            " got=%" PRId64 "\n", engine->name, j, i,
                            expected.y[j][i], observed.y[j][i]);
                    exit(EXIT_FAILURE);
                }
        reject("bit comparison");
    }
    for (int j = 0; j < OUTPUTS; ++j) {
        for (size_t i = 0; i < begin; ++i)
            if (observed.y[j][i] != guard)
                reject("write before range");
        for (size_t i = end; i < end + 8; ++i)
            if (observed.y[j][i] != guard)
                reject("write past range");
    }
    for (size_t i = begin; i < end; ++i)
        if (certified(&observed, i) != valid)
            reject(valid ? "valid certificate rejected" : "invalid certificate accepted");
}

/* Corrupt all bit positions of every result type in a vector lane and a tail. */
static size_t bit_faults(void)
{
    size_t count = 0;
    for (size_t i = 7; i <= 8; ++i)
        for (int j = 0; j < OUTPUTS; ++j)
            for (int bit = 0; bit < 64; ++bit) {
                uint64_t word;
                memcpy(&word, &observed.y[j][i], sizeof(word));
                word ^= UINT64_C(1) << bit;
                memcpy(&observed.y[j][i], &word, sizeof(word));
                if (identical(0, 9))
                    reject("undetected output bit flip");
                observed.y[j][i] = expected.y[j][i];
                ++count;
            }
    return count;
}

static size_t range_faults(void)
{
    size_t count = 0;
    for (int j = 0; j < INPUTS; ++j) {
        const int64_t value = data.x[j][0];
        const int64_t bad[] = {INT64_MIN, lower[j]-1, upper[j]+1, INT64_MAX};
        for (size_t b = 0; b < sizeof(bad)/sizeof(bad[0]); ++b) {
            data.x[j][0] = bad[b];
            if (in_range(1))
                reject("undetected input range error");
            ++count;
        }
        data.x[j][0] = value;
    }
    return count;
}

static void inject(size_t n)
{
    for (size_t i = 0; i < n; ++i) {
        int64_t tmp;
        switch (i % 8) {
        case 0: ++data.x[Q][i]; break;
        case 1: ++data.x[G][i]; break;
        case 2: ++data.x[VTX][i]; break;
        case 3: data.x[H2][i] = data.x[H1][i]; break;
        case 4:
            tmp = data.x[H1][i];
            data.x[H1][i] = data.x[H2][i];
            data.x[H2][i] = tmp;
            break;
        case 5: data.x[K2][i] = data.x[K1][i]; break;
        case 6: --data.x[VTX][i]; break;
        case 7:
            tmp = data.x[K1][i];
            data.x[K1][i] = data.x[K2][i];
            data.x[K2][i] = tmp;
            break;
        }
    }
    oracle(n);
}

static void test(const Engine engines[], size_t count)
{
    size_t flips = 0;
    for (size_t e = 0; e < count; ++e) {
        verify(&engines[e], 0, ROWS, true);
        verify(&engines[e], 1, 1, true);
        for (size_t tail = 0; tail < 8; ++tail)
            verify(&engines[e], 1, 9 + tail, true);
        verify(&engines[e], 0, 9, true);
        flips += bit_faults();
        printf("native %s rows=%d fields=%d differing_bits=0 tails=0..7\n",
               engines[e].name, ROWS, OUTPUTS);
    }
    const size_t bounds = range_faults();
    const size_t invalid = 17;
    inject(invalid);
    for (size_t e = 0; e < count; ++e)
        verify(&engines[e], 0, invalid, false);
    printf("native rejected range=%zu invalid_rows=%zu output_bits=%zu total=%zu\n",
           bounds, invalid*count, flips, bounds + invalid*count + flips);
}

static double median_ns(Kernel kernel)
{
    enum { BLOCK = 1024, REPEATS = 4096, TRIALS = 7 };
    double runs[TRIALS];
    Kernel volatile run = kernel;
    run(&data, &observed, 0, BLOCK);
    for (int t = 0; t < TRIALS; ++t) {
        const clock_t start = clock();
        for (int r = 0; r < REPEATS; ++r)
            run(&data, &observed, 0, BLOCK);
        const clock_t end = clock();
        if (start == (clock_t)-1 || end == (clock_t)-1 || end <= start)
            reject("clock unavailable or too coarse");
        const double ns = 1e9*(double)(end-start)/CLOCKS_PER_SEC/BLOCK/REPEATS;
        int j = t;
        while (j > 0 && runs[j-1] > ns) {
            runs[j] = runs[j-1];
            --j;
        }
        runs[j] = ns;
    }
    return runs[TRIALS/2];
}

static void benchmark(const Engine engines[], size_t count)
{
    double base_jump = 0, base_wave = 0;
    for (size_t e = 0; e < count; ++e) {
        verify(&engines[e], 0, ROWS, true);
        const double jump = median_ns(engines[e].jump);
        const double wave = median_ns(engines[e].wave);
        if (!identical(0, ROWS))
            reject("benchmark result");
        if (e == 0) {
            base_jump = jump;
            base_wave = wave;
        }
        printf("bench %-8s jump %.3f ns/row %.2fx   wave %.3f ns/row %.2fx\n",
               engines[e].name, jump, base_jump/jump, wave, base_wave/wave);
    }
}

int main(int argc, char **argv)
{
    if (argc > 2 || (argc == 2 && strcmp(argv[1], "--bench") != 0))
        reject("expected no arguments or --bench");
    Engine engines[3];
    const size_t count = available_engines(engines);
    printf("native dispatch=%s available=%zu\n", engines[count-1].name, count);
    generate();
    oracle(ROWS);
    if (argc == 2)
        benchmark(engines, count);
    else
        test(engines, count);
    return EXIT_SUCCESS;
}
