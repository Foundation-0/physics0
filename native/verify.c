#define _POSIX_C_SOURCE 200809L

#include "plasma.h"

#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

enum { DUMP_WAVES = 257, BATCH = 256, REPEATS = 20000, ROUNDS = 9 };
static Ring ring;
static Waves waves;
static Results expected, actual;
static int64_t residual[CAP], oracle[CAP];
static size_t faults, guards;

static void require(bool ok, const char *message)
{
    if (!ok) {
        fprintf(stderr, "FAIL %s\n", message);
        exit(EXIT_FAILURE);
    }
}

static void rejected(bool invalid)
{
    require(invalid, "invalid batch passed range checks");
    ++guards;
}

static void detected(bool mismatch)
{
    require(mismatch, "undetected corruption");
    ++faults;
}

/* Start at the point farthest from the source and march toward zero.
   For even n the neighbors there coincide by symmetry. For odd n the
   two most distant sites have equal potential. Fix the source from
   neutrality alone, then test every site including the source. */
static void point_source(size_t n, int64_t alpha, int64_t sign)
{
    size_t m = n / 2;
    ring.alpha = alpha;
    ring.phi[m] = sign * (n % 2 ? 1 : 2);
    if (m > 0)
        ring.phi[m - 1] = sign * (n % 2 ? alpha + 1 : alpha + 2);
    for (size_t j = m; j > 1; --j)
        ring.phi[j - 2] = (alpha + 2) * ring.phi[j - 1] - ring.phi[j];
    int64_t total = 0;
    for (size_t i = 0; i < n; ++i) {
        if (i > m)
            ring.phi[i] = ring.phi[n - i];
        total += ring.phi[i];
        ring.rhs[i] = 0;
    }
    ring.rhs[0] = alpha * total;
}

static int64_t flux(size_t n, size_t i)
{
    return ring.phi[(i + 1) % n] - ring.phi[i];
}

static void dense_ring(size_t n)
{
    ring.alpha = 16;
    for (size_t i = 0; i < n; ++i)
        ring.phi[i] = ((int64_t)((1193 * i) % 1021) - 510) * INT64_C(2100000001);
    for (size_t i = 0; i < n; ++i)
        ring.rhs[i] = ring.alpha * ring.phi[i] + flux(n, (i + n - 1) % n) - flux(n, i);
}

/* The sum of independent site residuals must agree with the charge
   reduction, even for faults that break neutrality. */
static bool ring_matches(size_t n, int64_t charge)
{
    int64_t total = 0;
    for (size_t i = 0; i < n; ++i) {
        oracle[i] = flux(n, (i + n - 1) % n) - flux(n, i)
                    + ring.alpha * ring.phi[i] - ring.rhs[i];
        total += oracle[i];
    }
    return charge == total && memcmp(residual, oracle, n * sizeof(*oracle)) == 0;
}

static int64_t run_stencil(const Engine *e, size_t n)
{
    require(ring_valid(n, &ring), "stencil domain");
    for (size_t i = 0; i < CAP; ++i)
        residual[i] = INT64_MAX;
    int64_t charge = e->stencil(n, &ring, residual);
    require(n == CAP || residual[n] == INT64_MAX, "stencil overrun");
    require(ring_matches(n, charge), e->name);
    return charge;
}

static void check_ring(const Engine *e, size_t n)
{
    int64_t charge = run_stencil(e, n);
    require(charge == 0, "non-neutral source");
    for (size_t i = 0; i < n; ++i)
        require(residual[i] == 0, "nonzero stencil residual");

    size_t j = n / 2;
    residual[j] ^= INT64_C(1) << 43;
    detected(!ring_matches(n, charge));
    residual[j] ^= INT64_C(1) << 43;
    detected(!ring_matches(n, charge + 1));

    ring.phi[j] += 1;
    detected(run_stencil(e, n) == ring.alpha && residual[j] != 0);
    ring.phi[j] -= 1;
    ring.rhs[0] += 1;
    detected(run_stencil(e, n) == -1 && residual[0] == -1);
    if (n > 1) {
        /* Neutrality alone misses a displaced unit of source charge. */
        ring.rhs[j] -= 1;
        detected(run_stencil(e, n) == 0 && residual[0] == -1 && residual[j] == 1);
        ring.rhs[j] += 1;
    }
    ring.rhs[0] -= 1;
}

static void make_waves(size_t n)
{
    for (size_t i = 0; i < n; ++i) {
        int64_t j = (int64_t)i + 2;
        int64_t b = 1 + (j * 143257) % (1 << 25);
        int64_t k = 1 + (j * 467) % (1 << 12);
        int64_t u = 1 + (j * 7121) % (1 << 14);
        switch (i % 8) {
        case 0: k = 0; break;
        case 1: b = 4 * j; k = 3; u = j; break;  /* peak growth */
        case 2: b = 2 * j; k = 4; u = j; break;  /* threshold */
        case 3: b = 2 * j; k = 4; u = j + 1; break;
        case 4: b = 2 * j; k = 4; u = j - 1; break;
        default: break;
        }
        waves.v[B][i] = b;
        waves.v[K2][i] = k;
        waves.v[T][i] = 1 + (j * 555001) % (1 << 25);
        waves.v[C2][i] = 1 + (j * 722009) % (1 << 25);
        waves.v[W][i] = 2 * b + j % 3 - 1;
        waves.v[H][i] = 1 + (j * 6719) % (1 << 20);
        waves.v[U][i] = u;
    }
    /* Include simultaneous maxima, a zero trial, and both exact roots
       of the stable case b=1, a=6. */
    static const int64_t maxima[INPUTS] = {
        1 << 25, 1 << 12, 1 << 25, 1 << 25, 1 << 27, 1 << 20, 1 << 14
    };
    for (size_t j = 0; j < INPUTS; ++j)
        waves.v[j][0] = maxima[j];
    if (n > 1)
        waves.v[W][1] = 0;
    for (size_t i = 5; i < n && i <= 6; ++i) {
        waves.v[B][i] = 1;
        waves.v[K2][i] = 2;
        waves.v[U][i] = 3;
        waves.v[W][i] = i == 5 ? 2 : 12;
    }
}

/* Build the polynomial in expanded form. Determine the sign of its
   smaller root directly from the instability interval. */
static void reference(size_t n)
{
    for (size_t i = 0; i < n; ++i) {
        int64_t p = waves.v[B][i] * 2, w = waves.v[W][i];
        int64_t k = waves.v[K2][i], h = waves.v[H][i], a = k * waves.v[U][i];
        int64_t sum = a + a + p, prod = a * a - p * a;
        expected.v[BG][i] = (k + k + k) * waves.v[T][i] + p;
        expected.v[EM][i] = waves.v[C2][i] * k + p;
        expected.v[GAP][i] = w - p;
        expected.v[CUT][i] = w == p ? 0 : (w < p ? -1 : 1);
        expected.v[UH][i] = h * h + p;
        expected.v[SUM][i] = sum;
        expected.v[PRODUCT][i] = prod;
        expected.v[DISC][i] = sum * sum - 4 * prod;
        expected.v[LOWER][i] = a == 0 || a == p ? 0 : (a < p ? -1 : 1);
        expected.v[POLY][i] = w * (w - sum) + prod;
    }
}

static bool waves_match(size_t n)
{
    for (size_t j = 0; j < OUTPUTS; ++j)
        if (memcmp(actual.v[j], expected.v[j], n * sizeof(int64_t)) != 0)
            return false;
    return true;
}

static void run_waves(const Engine *e, size_t n)
{
    require(waves_valid(n, &waves), "wave domain");
    reference(n);
    memset(&actual, 0x55, sizeof(actual));
    e->waves(n, &waves, &actual);
    require(waves_match(n), e->name);
    if (n < CAP)
        for (size_t j = 0; j < OUTPUTS; ++j)
            require(actual.v[j][n] == INT64_C(0x5555555555555555), "wave overrun");
}

static void check_waves(const Engine *e, size_t n)
{
    make_waves(n);
    run_waves(e, n);
    for (size_t j = 0; j < OUTPUTS; ++j) {
        int64_t fault = INT64_C(1) << ((n + 7 * j) % 63);
        actual.v[j][n - 1] ^= fault;
        detected(!waves_match(n));
        actual.v[j][n - 1] ^= fault;
    }
    /* Preserve the expected columns and perturb each input in turn.
       Lane 0 uses all maxima, so no input is multiplied by zero. */
    for (size_t j = 0; j < INPUTS; ++j) {
        --waves.v[j][0];
        require(waves_valid(n, &waves), "wave mutation domain");
        e->waves(n, &waves, &actual);
        detected(!waves_match(n));
        ++waves.v[j][0];
    }
}

static void check_guards(void)
{
    point_source(3, 1, 1);
    rejected(!ring_valid(0, &ring));
    rejected(!ring_valid(CAP + 1, &ring));
    for (int i = 0; i < 2; ++i) {
        ring.alpha = i ? 17 : 0;
        rejected(!ring_valid(3, &ring));
        ring.alpha = 1;
        ring.phi[2] = i ? INT64_MIN : INT64_MAX;
        rejected(!ring_valid(3, &ring));
        ring.phi[2] = 1;
        ring.rhs[2] = i ? INT64_MIN : INT64_MAX;
        rejected(!ring_valid(3, &ring));
        ring.rhs[2] = 0;
    }
    make_waves(1);
    rejected(!waves_valid(0, &waves));
    rejected(!waves_valid(CAP + 1, &waves));
    for (size_t j = 0; j < INPUTS; ++j) {
        int64_t max = waves.v[j][0];
        waves.v[j][0] = max + 1;
        rejected(!waves_valid(1, &waves));
        waves.v[j][0] = (j == W || j == K2) ? -1 : 0;
        rejected(!waves_valid(1, &waves));
        waves.v[j][0] = max;
    }
}

static void check_engine(const Engine *e)
{
    size_t rings = 0, rows = 0;
    faults = 0;
    for (size_t n = 1; n <= 30; ++n)
        for (int alpha = 1; alpha <= 4; ++alpha)
            for (int sign = -1; sign <= 1; sign += 2) {
                point_source(n, alpha, sign);
                check_ring(e, n);
                ++rings;
            }
    dense_ring(CAP);
    check_ring(e, CAP);
    /* Saturate both domain boundaries. This is a deliberately invalid
       solution with large residuals and a large nonzero charge. */
    for (size_t i = 0; i < CAP; ++i) {
        ring.phi[i] = (i % 4 ? 1 : -1) * (INT64_C(1) << 40);
        ring.rhs[i] = (i % 4 ? -1 : 1) * (INT64_C(1) << 45);
    }
    detected(run_stencil(e, CAP) > 0);
    for (size_t n = 1; n <= 16; ++n) {
        check_waves(e, n);
        rows += n;
    }
    check_waves(e, DUMP_WAVES);
    check_waves(e, CAP);
    rows += DUMP_WAVES + CAP;
    printf("PASS %s point_sources=%zu dense=1 wave_rows=%zu differing_bits=0 faults=%zu\n",
           e->name, rings, rows, faults);
}

static void print_array(const int64_t *a, size_t n)
{
    putchar('[');
    for (size_t i = 0; i < n; ++i)
        printf("%s%" PRId64, i ? "," : "", a[i]);
    putchar(']');
}

static void dump(const Engine *e)
{
    for (size_t n = 1; n <= 30; ++n)
        for (int alpha = 1; alpha <= 4; ++alpha)
            for (int sign = -1; sign <= 1; sign += 2) {
                point_source(n, alpha, sign);
                int64_t charge = run_stencil(e, n);
                printf("{\"alpha\":%d,\"phi\":", alpha);
                print_array(ring.phi, n);
                printf(",\"rhs\":");
                print_array(ring.rhs, n);
                printf(",\"residual\":");
                print_array(residual, n);
                printf(",\"neutrality\":%" PRId64 "}\n", charge);
            }
    static const char *const inputs[INPUTS] = {"b", "k2", "t", "c2", "w", "h", "u"};
    static const char *const outputs[OUTPUTS] = {
        "bg", "em", "gap", "cut", "uh", "sum", "product", "disc", "lower", "poly"
    };
    make_waves(DUMP_WAVES);
    run_waves(e, DUMP_WAVES);
    for (size_t i = 0; i < DUMP_WAVES; ++i) {
        putchar('{');
        for (size_t j = 0; j < INPUTS; ++j)
            printf("\"%s\":%" PRId64 ",", inputs[j], waves.v[j][i]);
        for (size_t j = 0; j < OUTPUTS; ++j)
            printf("\"%s\":%" PRId64 "%s", outputs[j], actual.v[j][i],
                   j + 1 == OUTPUTS ? "}\n" : ",");
    }
}

static double seconds(void)
{
    struct timespec t;
    require(clock_gettime(CLOCK_MONOTONIC, &t) == 0, "clock");
    return (double)t.tv_sec + 1e-9 * (double)t.tv_nsec;
}

static double median(double times[ROUNDS])
{
    for (size_t i = 1; i < ROUNDS; ++i) {
        double v = times[i];
        size_t j = i;
        while (j > 0 && times[j - 1] > v) {
            times[j] = times[j - 1];
            --j;
        }
        times[j] = v;
    }
    return times[ROUNDS / 2];
}

static void benchmark(const Engine *engines, size_t count)
{
    double st[3][ROUNDS], wt[3][ROUNDS];
    dense_ring(BATCH);
    make_waves(BATCH);
    for (size_t i = 0; i < count; ++i) {
        require(run_stencil(&engines[i], BATCH) == 0, "benchmark ring");
        run_waves(&engines[i], BATCH);
    }
    /* Rotate order across rounds. The kernels live in a separate
       translation unit. Consume the sums and verify both final buffers. */
    for (size_t r = 0; r < ROUNDS; ++r)
        for (size_t j = 0; j < count; ++j) {
            size_t i = (r + j) % count;
            const Engine *e = &engines[i];
            uint64_t bits = 0;
            double start = seconds();
            for (int k = 0; k < REPEATS; ++k)
                bits |= (uint64_t)e->stencil(BATCH, &ring, residual);
            st[i][r] = seconds() - start;
            require(bits == 0 && ring_matches(BATCH, 0), "timed stencil");
            start = seconds();
            for (int k = 0; k < REPEATS; ++k)
                e->waves(BATCH, &waves, &actual);
            wt[i][r] = seconds() - start;
            require(waves_match(BATCH), "timed waves");
        }
    printf("median rounds=%d batch=%d repeats=%d\n", ROUNDS, BATCH, REPEATS);
    double reference_s = median(st[0]), reference_w = median(wt[0]);
    for (size_t i = 0; i < count; ++i) {
        double s = median(st[i]), w = median(wt[i]);
        double scale = 1e9 / (BATCH * REPEATS);
        require(s > 0 && w > 0, "timer resolution");
        printf("%s stencil=%.3f ns/site %.2fx waves=%.3f ns/row %.2fx\n",
               engines[i].name, s * scale, reference_s / s, w * scale, reference_w / w);
    }
}

int main(int argc, char **argv)
{
    Engine engines[3];
    size_t count = detect(engines);
    if (argc == 2 && strcmp(argv[1], "--dump") == 0) {
        dump(&engines[count - 1]);
        return fflush(stdout) == 0 && !ferror(stdout) ? EXIT_SUCCESS : EXIT_FAILURE;
    }
    if (argc > 2 || (argc == 2 && strcmp(argv[1], "--bench") != 0)) {
        fprintf(stderr, "usage: %s [--bench | --dump]\n", argv[0]);
        return EXIT_FAILURE;
    }
    check_guards();
    printf("dispatch=%s domain_rejections=%zu\n", engines[count - 1].name, guards);
    for (size_t i = 0; i < count; ++i)
        check_engine(&engines[i]);
    if (argc == 2)
        benchmark(engines, count);
    return EXIT_SUCCESS;
}
