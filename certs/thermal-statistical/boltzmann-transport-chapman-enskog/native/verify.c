#define _POSIX_C_SOURCE 200809L
#include "kinetic.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

typedef struct {
    const char *name;
    LatticeKernel *lattice;
    RateKernel *rates;
} Engine;

static Lattice lattice;
static Rates rates;
static Moments expected_m, got_m;
static Signs expected_s, got_s;

static void fail(const char *reason)
{
    fprintf(stderr, "native verification failed (%s)\n", reason);
    exit(EXIT_FAILURE);
}

/* Exhaustive grid. The supplied f comes from the 1D product law
   (7-x,2,7+x)/16 times its y analogue, scaled by rho and SCALE.
   Moment targets follow directly from macroscopic identities. */
static void lattice_case(size_t i, int rho, int x, int y, int t)
{
    lattice.rho[i] = rho;
    lattice.x[i] = x;
    lattice.y[i] = y;
    lattice.t[i] = t;
    const int fx[] = {7-x, 2, 7+x}, fy[] = {7-y, 2, 7+y};
    const int weight[] = {1,4,1,4,16,4,1,4,1};
    const int m = SCALE*rho;
    expected_m.v[MASS][i] = expected_m.v[IN_MASS][i] = m;
    expected_m.v[MX][i] = expected_m.v[IN_X][i] = m*x/Q;
    expected_m.v[MY][i] = expected_m.v[IN_Y][i] = m*y/Q;
    expected_m.v[XX][i] = m/3 + 72*rho*x*x;
    expected_m.v[XY][i] = 72*rho*x*y;
    expected_m.v[YY][i] = m/3 + 72*rho*y*y;
    expected_m.v[OUT_MASS][i] = t*m;
    expected_m.v[OUT_X][i] = t*m*x/Q;
    expected_m.v[OUT_Y][i] = t*m*y/Q;
    for (int j = 0; j < 9; ++j) {
        const int f = 18*rho*fx[j%3]*fy[j/3];
        lattice.f[j][i] = f;
        /* Complete the square for the independent positivity oracle. */
        const int r = Q + 3*((j%3-1)*x + (j/3-1)*y);
        const int e = rho*weight[j]*(r*r + Q*Q - 3*(x*x+y*y));
        const int z = t*e + (t-4)*(f-e);
        expected_m.v[EQ_NEG][i] |= (e < 0) << j;
        expected_m.v[EQ_ZERO][i] |= (e == 0) << j;
        expected_m.v[OUT_NEG][i] |= (z < 0) << j;
        expected_m.v[OUT_ZERO][i] |= (z == 0) << j;
    }
}

static uint64_t sample(void)
{
    static uint64_t state = UINT64_C(0x34ae120bde51383);
    state ^= state << 13;
    state ^= state >> 7;
    state ^= state << 17;
    return state;
}

static void rate_case(size_t i)
{
    const int64_t limit = INT64_C(1) << 58;
    int64_t p = 1 + (int64_t)(sample() % limit);
    int64_t q = 1 + (int64_t)(sample() % limit);
    switch (i%12) {
    case 0: p = 1; q = limit; break;
    case 1: p = limit; q = 1; break;
    case 2: p = 1; q = 2; break;
    case 3: p = q; break;
    case 4: p = limit/2-1; q = 2*p-1; break;
    case 5: p = limit/2-1; q = 2*p; break;
    case 6: p = limit/2-1; q = 2*p+1; break;
    }
    rates.p[i] = p;
    rates.q[i] = q;
    for (int j = 0; j < 4; ++j)
        rates.f[j][i] = 1 + (int64_t)(sample() % 55000);
    if (i%7 < 2) {
        rates.f[0][i] = rates.f[1][i] = i%7 ? 1 : 55000;
        rates.f[2][i] = rates.f[3][i] = i%7 ? 55000 : 1;
    } else if (i%7 == 2) {
        rates.f[2][i] = rates.f[1][i];
        rates.f[3][i] = rates.f[0][i];
    } else if (i%7 == 3) {
        rates.f[0][i] = 6;
        rates.f[1][i] = 35;
        rates.f[2][i] = 14;
        rates.f[3][i] = 15;
    }

    const int64_t a = rates.f[0][i]*rates.f[1][i];
    const int64_t b = rates.f[2][i]*rates.f[3][i];
    const int64_t lo = a < b ? a : b, hi = a+b-lo;
    expected_s.v[GAIN_NUM][i] = p-q;
    expected_s.v[NU_NUM][i] = 2*p-q;
    expected_s.v[NU_DEN][i] = 6*q;
    expected_s.v[STABLE][i] = p > q/2;
    expected_s.v[GROWING][i] = p < (q+1)/2;
    expected_s.v[VISCOUS][i] = p > q/2;
    expected_s.v[DIFF][i] = b-a;
    expected_s.v[LOG_SIGN][i] = a == b ? 0 : (a == lo ? 1 : -1);
    expected_s.v[H_NUM][i] = a*(b-a) + b*(a-b);
    expected_s.v[H_LO_DEN][i] = lo;
    expected_s.v[H_HI_DEN][i] = hi;
    expected_s.v[BALANCED][i] = lo == hi;
    expected_s.v[H_NEG][i] = lo != hi;
}

static void generate(void)
{
    size_t n = 0, negative = 0, post_negative = 0, balanced = 0, neutral = 0;
    for (int rho = 1; rho <= 16; ++rho)
        for (int x = -7; x <= 7; ++x)
            for (int y = -7; y <= 7; ++y)
                for (int t = 1; t <= 12; ++t)
                    lattice_case(n++, rho, x, y, t);
    if (n != NODES)
        fail("grid size");
    for (size_t i = 0; i < n; ++i) {
        rate_case(i);
        negative += expected_m.v[EQ_NEG][i] != 0;
        post_negative += expected_m.v[OUT_NEG][i] != 0;
        balanced += expected_s.v[BALANCED][i];
        neutral += !expected_s.v[STABLE][i] && !expected_s.v[GROWING][i];
    }
    printf("D2Q9 nodes=%zu eq_negative=%zu post_negative=%zu "
           "rates=%zu neutral=%zu balanced=%zu\n",
           n, negative, post_negative, n, neutral, balanced);
}

/* Compare every output bit against the same closed-form targets for each
   backend. One extra element per field is a write barrier on short batches. */
static int moment_match(size_t n)
{
    for (int k = 0; k < LATTICE_FIELDS; ++k)
        if (memcmp(got_m.v[k], expected_m.v[k], n*sizeof(int32_t)) != 0)
            return 0;
    return 1;
}

static int sign_match(size_t n)
{
    for (int k = 0; k < RATE_FIELDS; ++k)
        if (memcmp(got_s.v[k], expected_s.v[k], n*sizeof(int64_t)) != 0)
            return 0;
    return 1;
}

static void verify(Engine engine, size_t n)
{
    for (int k = 0; k < LATTICE_FIELDS; ++k)
        memset(got_m.v[k], 0xa5, (n + (n < NODES))*sizeof(int32_t));
    for (int k = 0; k < RATE_FIELDS; ++k)
        memset(got_s.v[k], 0xa5, (n + (n < NODES))*sizeof(int64_t));
    engine.lattice(&lattice, &got_m, 0, n);
    engine.rates(&rates, &got_s, 0, n);
    if (!moment_match(n))
        fail("D2Q9 field mismatch");
    if (!sign_match(n))
        fail("rate field mismatch");
    if (n == NODES)
        return;
    for (int k = 0; k < LATTICE_FIELDS; ++k)
        if ((uint32_t)got_m.v[k][n] != UINT32_C(0xa5a5a5a5))
            fail("D2Q9 tail overwrite");
    for (int k = 0; k < RATE_FIELDS; ++k)
        if ((uint64_t)got_s.v[k][n] != UINT64_C(0xa5a5a5a5a5a5a5a5))
            fail("rate tail overwrite");
}

static unsigned mutate(Engine engine)
{
    enum { COUNT = 31 };
    unsigned killed = 0;
    /* Exercise both a packed lane and the scalar cleanup lane. Change each
       input separately, then flip one significant bit in every output field. */
    for (size_t i = 0; i < COUNT; i += COUNT-1) {
        int32_t *vars[] = {lattice.rho, lattice.x, lattice.y, lattice.t,
                           lattice.f[0], lattice.f[1], lattice.f[2],
                           lattice.f[3], lattice.f[4], lattice.f[5],
                           lattice.f[6], lattice.f[7], lattice.f[8]};
        int64_t *pars[] = {rates.p, rates.q, rates.f[0], rates.f[1],
                           rates.f[2], rates.f[3]};
        for (size_t j = 0; j < sizeof(vars)/sizeof(vars[0]); ++j) {
            ++vars[j][i];
            engine.lattice(&lattice, &got_m, 0, COUNT);
            --vars[j][i];
            if (moment_match(COUNT))
                fail("undetected lattice input corruption");
            ++killed;
        }
        for (size_t j = 0; j < sizeof(pars)/sizeof(pars[0]); ++j) {
            const int64_t old = pars[j][i];
            pars[j][i] = old == 1 ? 2 : old-1;
            engine.rates(&rates, &got_s, 0, COUNT);
            pars[j][i] = old;
            if (sign_match(COUNT))
                fail("undetected rate input corruption");
            ++killed;
        }
        verify(engine, COUNT);
        for (int k = 0; k < LATTICE_FIELDS; ++k) {
            got_m.v[k][i] ^= INT32_C(1) << 30;
            if (moment_match(COUNT))
                fail("undetected lattice output corruption");
            got_m.v[k][i] ^= INT32_C(1) << 30;
            ++killed;
        }
        for (int k = 0; k < RATE_FIELDS; ++k) {
            got_s.v[k][i] ^= INT64_C(1) << 62;
            if (sign_match(COUNT))
                fail("undetected rate output corruption");
            got_s.v[k][i] ^= INT64_C(1) << 62;
            ++killed;
        }
    }
    return killed;
}

static double now(void)
{
    struct timespec t;
    if (clock_gettime(CLOCK_MONOTONIC, &t) != 0)
        fail("clock_gettime");
    return (double)t.tv_sec + 1e-9*t.tv_nsec;
}

enum { BATCH = 2048, REPEATS = 512, SAMPLES = 5 };
static volatile uint64_t sink;

static double measure(Engine engine, int rate_test)
{
    double elapsed[SAMPLES];
    verify(engine, BATCH);
    for (int j = 0; j < SAMPLES; ++j) {
        const double start = now();
        for (int k = 0; k < REPEATS; ++k) {
            if (rate_test) {
                engine.rates(&rates, &got_s, 0, BATCH);
                sink ^= (uint64_t)got_s.v[H_NUM][k%BATCH];
            } else {
                engine.lattice(&lattice, &got_m, 0, BATCH);
                sink ^= (uint64_t)got_m.v[OUT_X][k%BATCH];
            }
        }
        const double delta = now()-start;
        if (delta <= 0 || !moment_match(BATCH) || !sign_match(BATCH))
            fail("benchmark");
        int k = j;
        while (k > 0 && elapsed[k-1] > delta) {
            elapsed[k] = elapsed[k-1];
            --k;
        }
        elapsed[k] = delta;
    }
    return 1e9*elapsed[SAMPLES/2]/(BATCH*REPEATS);
}

int main(int argc, char **argv)
{
    if (argc > 2 || (argc == 2 && strcmp(argv[1], "--bench") != 0)) {
        fputs("usage: verifier [--bench]\n", stderr);
        return EXIT_FAILURE;
    }
    Engine engines[3] = {{"scalar", scalar_lattice, scalar_rates}};
    int count = 1;
#ifdef X86_SIMD
    __builtin_cpu_init();
    if (__builtin_cpu_supports("avx2"))
        engines[count++] = (Engine){"AVX2", avx2_lattice, avx2_rates};
    else
        puts("AVX2 unavailable");
    if (__builtin_cpu_supports("avx512f"))
        engines[count++] = (Engine){"AVX-512F", avx512_lattice, avx512_rates};
    else
        puts("AVX-512F unavailable");
#else
    puts("scalar build, x86 SIMD unavailable");
#endif
    generate();
    for (int j = 0; j < count; ++j) {
        for (size_t n = 0; n < 32; ++n)
            verify(engines[j], n);
        unsigned killed = mutate(engines[j]);
        verify(engines[j], NODES);
        printf("%s fields=%d+%d differing_bits=0 short_lengths=32 "
               "mutations_rejected=%u\n",
               engines[j].name, LATTICE_FIELDS, RATE_FIELDS, killed);
    }
    if (argc == 2) {
        printf("median of %d samples, %d calls x %d nodes per sample\n",
               SAMPLES, REPEATS, BATCH);
        for (int type = 0; type < 2; ++type) {
            double baseline = 0;
            for (int j = 0; j < count; ++j) {
                const double ns = measure(engines[j], type);
                if (j == 0)
                    baseline = ns;
                printf("%s %s %.3f ns/node %.2fx\n", type ? "rates" : "D2Q9",
                       engines[j].name, ns, baseline/ns);
            }
        }
    }
    return EXIT_SUCCESS;
}
