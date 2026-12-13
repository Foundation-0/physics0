#include "engine.h"
#include <ctype.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static Grid grid;
static Output reference, result;
static Waves waves;
static Dispersion truth, computed;
static Engine impl[3];
static size_t count;

static void check(int condition, const char *message)
{
    if (!condition) {
        fprintf(stderr, "native verification failed (%s)\n", message);
        exit(EXIT_FAILURE);
    }
}

/* Bounded conversion also rejects short records, embedded NUL and
 * integers too large for the destination type. */
static int64_t read_number(int64_t lo, int64_t hi)
{
    int c;
    do {
        c = getchar();
    } while (isspace(c));
    int neg = c == '-';
    if (neg || c == '+')
        c = getchar();
    check(isdigit(c), "expected decimal integer");
    int64_t v = 0;
    do {
        v = 10*v + (c - '0');
        check(v <= INT32_MAX, "oversized token");
        c = getchar();
    } while (isdigit(c));
    check(isspace(c) || c == EOF, "nondecimal token");
    if (neg)
        v = -v;
    check(lo <= v && v <= hi, "out of range");
    return v;
}

static void read_field(Field f, int bound)
{
    for (int y = 1; y <= grid.height; ++y)
        for (int x = 0; x < grid.width; ++x)
            f[row_start(y) + x] = read_number(-bound, bound);
}

static void read_grid(void)
{
    grid.height = (int)read_number(3, SIDE);
    grid.width = (int)read_number(3, SIDE);
    read_field(grid.psi, 100);
    read_field(reference.zeta, 800);
    for (int j = 0; j < FORMS; ++j)
        read_field(reference.jac[j], j == AVG ? 1920000 : 640000);
    memset(reference.sum, 0, sizeof reference.sum);
}

static void read_waves(size_t n)
{
    for (size_t i = 0; i < n; ++i) {
        waves.x[i] = read_number(-100, 100);
        check(waves.x[i] != 0, "zonal wavenumber zero");
        waves.y[i] = read_number(-100, 100);
        waves.b[i] = read_number(1, 100);
        waves.g[i] = read_number(0, 10000);
        waves.l[i] = read_number(1, 100);
        truth.wn[i] = read_number(-10000, 10000);
        truth.wd[i] = read_number(1, 30000);
        truth.gn[i] = read_number(-200000000, 200000000);
        truth.gd[i] = read_number(1, 900000000);
        truth.sign[i] = read_number(-1, 1);
    }
}

static int same_field(const Field a, const Field b)
{
    for (int y = 1; y <= grid.height; ++y) {
        int i = row_start(y);
        if (memcmp(a+i, b+i, sizeof *a * grid.width))
            return 0;
    }
    return 1;
}

static int same_grid(void)
{
    if (!same_field(reference.zeta, result.zeta))
        return 0;
    for (int j = 0; j < FORMS; ++j)
        if (!same_field(reference.jac[j], result.jac[j]))
            return 0;
    return !memcmp(reference.sum, result.sum, sizeof result.sum);
}

static int same_waves(size_t n)
{
    size_t bytes = n * sizeof(int64_t);
    return !memcmp(truth.wn, computed.wn, bytes)
        && !memcmp(truth.wd, computed.wd, bytes)
        && !memcmp(truth.gn, computed.gn, bytes)
        && !memcmp(truth.gd, computed.gd, bytes)
        && !memcmp(truth.sign, computed.sign, bytes);
}

/* Reduce all four fields separately, independently of the kernel sums.
 * At most 4096 terms of absolute value 800 * 1920000 per moment. */
static int conserved(void)
{
    int64_t total[FORMS] = {0}, energy[FORMS] = {0}, enstrophy[FORMS] = {0};
    int p = PITCH;
    for (int y = 1; y <= grid.height; ++y) {
        for (int x = 0; x < grid.width; ++x) {
            int i = row_start(y) + x;
            const int64_t *a = grid.psi + i;
            int64_t b = result.zeta[i];
            if (b != (a[-p] - a[0]) + (a[p] - a[0])
                   + (a[-1] - a[0]) + (a[1] - a[0]))
                return 0;
            for (int j = 0; j < FORMS; ++j) {
                int64_t v = result.jac[j][i];
                if (v < -1920000 || v > 1920000)
                    return 0;
                total[j] += v;
                energy[j] += v * *a;
                enstrophy[j] += v * b;
            }
            if (result.jac[AVG][i] != result.jac[PP][i] +
                    result.jac[PX][i] + result.jac[XP][i])
                return 0;
        }
    }
    for (int j = 0; j < FORMS; ++j)
        if (total[j])
            return 0;
    return !energy[XP] && !enstrophy[PX] && !energy[AVG] && !enstrophy[AVG]
        && !result.sum[MASS] && !result.sum[ENERGY] && !result.sum[ENSTROPHY];
}

/* Differentiate wd * wn/wd = -b*x by the product rule. */
static int dispersion_ok(size_t n)
{
    for (size_t i = 0; i < n; ++i) {
        int64_t x = waves.x[i], y = waves.y[i], b = waves.b[i];
        int64_t d = x*x + y*y + waves.g[i];
        int64_t freq = computed.wn[i];
        int sign = (2*x*x > d) - (2*x*x < d);
        if (freq != -b*x || freq*x >= 0 || computed.wd[i] != d ||
            computed.gd[i] != d*d || computed.sign[i] != sign ||
            computed.gn[i] != -waves.l[i] * (b*d + 2*x*freq))
            return 0;
    }
    return 1;
}

static void verify_grid(int external)
{
    wrap(grid.psi, grid.height, grid.width);
    if (!external)
        impl[0].grid(&grid, &reference);
    for (size_t k = 0; k < count; ++k) {
        memset(&result, 0x5a, sizeof result);
        impl[k].grid(&grid, &result);
        check(same_grid(), "grid bit mismatch");
        check(conserved(), "grid invariant");
    }
}

static void verify_waves(size_t n, int external)
{
    if (!external)
        impl[0].waves(n, &waves, &truth);
    for (size_t k = 0; k < count; ++k) {
        memset(&computed, 0x5a, sizeof computed);
        impl[k].waves(n, &waves, &computed);
        check(same_waves(n), "wave bit mismatch");
        check(dispersion_ok(n), "dispersion invariant");
    }
}

static void cross_check(void)
{
    int grids = (int)read_number(1, 4096);
    size_t n = (size_t)read_number(1, WAVES);
    for (int i = 0; i < grids; ++i) {
        read_grid();
        verify_grid(1);
    }
    read_waves(n);
    int c;
    do {
        c = getchar();
    } while (isspace(c));
    check(c == EOF && !ferror(stdin), "unexpected trailing input or stream error");
    verify_waves(n, 1);
    printf("cross-check grids=%d waves=%zu engines=%zu differing_bits=0\n",
           grids, n, count);
}

static uint32_t state = 72931;
static uint32_t sample(void)
{
    state ^= state << 13;
    state ^= state >> 17;
    state ^= state << 5;
    return state;
}

static void fill_grid(int h, int w)
{
    grid.height = h;
    grid.width = w;
    for (int y = 1; y <= h; ++y)
        for (int x = 0; x < w; ++x)
            grid.psi[row_start(y) + x] = (int)(sample() % 201) - 100;
}

static void fill_waves(size_t n)
{
    for (size_t i = 0; i < n; ++i) {
        int x = (int)(sample() % 100) + 1;
        waves.x[i] = i % 2 ? x : -x;
        waves.y[i] = (int)(sample() % 201) - 100;
        waves.b[i] = sample() % 100 + 1;
        waves.g[i] = sample() % 10001;
        waves.l[i] = sample() % 100 + 1;
        switch (i % 5) {
        case 0: /* exact group boundary */
            waves.y[i] = x / 2;
            waves.g[i] = x*x - (x/2)*(x/2);
            break;
        case 1:
            waves.g[i] = 0;
            break;
        case 2:
            waves.x[i] = waves.y[i] = waves.b[i] = waves.l[i] = 100;
            waves.g[i] = 10000;
            break;
        default:
            break;
        }
    }
}

/* Independently exercise the bit comparator and the equation checks. */
static size_t mutations(size_t n)
{
    size_t killed = 0;
    for (size_t k = 0; k < count; ++k) {
        impl[k].grid(&grid, &result);
        int i = row_start(grid.height) + grid.width - 1;
        int64_t *fields[] = { &result.zeta[i], &result.jac[PP][i],
            &result.jac[PX][i], &result.jac[XP][i], &result.jac[AVG][i],
            &result.sum[MASS], &result.sum[ENERGY], &result.sum[ENSTROPHY] };
        for (size_t j = 0; j < sizeof fields / sizeof *fields; ++j) {
            *fields[j] ^= 1;
            check(!same_grid() && !conserved(), "undetected grid fault");
            *fields[j] ^= 1;
            ++killed;
        }
        check(same_grid() && conserved(), "grid restoration");
        impl[k].waves(n, &waves, &computed);
        int64_t *columns[] = { computed.wn, computed.wd, computed.gn,
            computed.gd, computed.sign };
        for (size_t j = 0; j < sizeof columns / sizeof *columns; ++j) {
            columns[j][n-1] ^= 1;
            check(!same_waves(n) && !dispersion_ok(n), "undetected wave fault");
            columns[j][n-1] ^= 1;
            ++killed;
        }
        check(same_waves(n) && dispersion_ok(n), "wave restoration");
    }
    return killed;
}

static void self_test(void)
{
    size_t cells = 0, wave_count = 0;
    unsigned grids = 0;
    for (int w = 3; w <= SIDE; ++w) {
        int h = 3 + (37 * (w-3)) % (SIDE-2);
        fill_grid(h, w);
        verify_grid(0);
        cells += h*w;
        ++grids;
    }
    fill_grid(SIDE, SIDE);
    verify_grid(0);
    cells += SIDE*SIDE;
    ++grids;
    for (size_t n = 1; n <= 16; ++n) {
        fill_waves(n);
        verify_waves(n, 0);
        wave_count += n;
    }
    fill_waves(WAVES);
    verify_waves(WAVES, 0);
    wave_count += WAVES;
    size_t killed = mutations(WAVES);
    printf("native");
    for (size_t i = 0; i < count; ++i)
        printf(" %s", impl[i].name);
    printf(" grids=%u cells=%zu waves=%zu differing_bits=0 mutations=%zu/%zu\n",
           grids, cells, wave_count, killed, count*13);
}

static double timing(const Engine *e, int is_grid)
{
    enum { SAMPLES = 5, N = 1024 };
    const int reps = is_grid ? 1024 : 4096;
    double times[SAMPLES];
    for (int t = 0; t < SAMPLES; ++t) {
        clock_t start = clock();
        if (is_grid) {
            for (int i = 0; i < reps; ++i)
                e->grid(&grid, &result);
        } else {
            for (int i = 0; i < reps; ++i)
                e->waves(N, &waves, &computed);
        }
        clock_t end = clock();
        check(start != (clock_t)-1 && end > start, "unavailable clock");
        check(is_grid ? same_grid() : same_waves(N), "benchmark mismatch");
        double elapsed = (double)(end - start) / CLOCKS_PER_SEC;
        int k = t;
        while (k && elapsed < times[k-1]) {
            times[k] = times[k-1];
            --k;
        }
        times[k] = elapsed;
    }
    return reps * (is_grid ? SIDE*SIDE : N) / (times[SAMPLES/2] * 1e6);
}

static void benchmark(void)
{
    fill_grid(SIDE, SIDE);
    fill_waves(1024);
    verify_grid(0);
    verify_waves(1024, 0);
    double base_grid = 0, base_wave = 0;
    for (size_t i = 0; i < count; ++i) {
        double cells = timing(impl+i, 1), modes = timing(impl+i, 0);
        if (!i) {
            base_grid = cells;
            base_wave = modes;
        }
        printf("%-8s grid %.2f Mcell/s (%.3fx)  waves %.2f Mmode/s (%.3fx)\n",
               impl[i].name, cells, cells/base_grid, modes, modes/base_wave);
    }
}

int main(int argc, char **argv)
{
    count = engines(impl);
    if (argc == 1)
        self_test();
    else if (argc == 2 && !strcmp(argv[1], "--cross"))
        cross_check();
    else if (argc == 2 && !strcmp(argv[1], "--bench"))
        benchmark();
    else
        check(0, "expected no option, --cross or --bench");
    return EXIT_SUCCESS;
}
