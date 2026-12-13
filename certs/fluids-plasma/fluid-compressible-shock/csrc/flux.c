/*
 * Integer finite volumes with a single quantized transfer per face.
 * All state and flux components have 16 fractional bits. Only a valid
 * state can enter a step, so every product is smaller than 2^37 in
 * magnitude in the scalar algorithm.
 */
#include <errno.h>
#include <inttypes.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

enum { Q = 65536, MAX_CELLS = 1048576, MAX_STEPS = 1048576 };

typedef struct {
    size_t n;
    int dim;
    bool periodic;
    int64_t *u[3], *f[3], *storage;
} Grid;

typedef bool (*Step)(Grid *);

static bool allocate(Grid *g, size_t n, int dim, bool periodic)
{
    /* Ghost entries at -1 and n avoid modulo operations in the hot loop. */
    size_t stride = n + 2;
    *g = (Grid){ .n = n, .dim = dim, .periodic = periodic };
    g->storage = calloc(2 * dim * stride, sizeof(int64_t));
    if (!g->storage)
        return false;
    for (int k = 0; k < dim; ++k) {
        g->u[k] = g->storage + k * stride + 1;
        g->f[k] = g->u[k] + dim * stride;
    }
    return true;
}

static bool valid(const Grid *g, size_t i)
{
    int64_t r = g->u[0][i];
    if (g->dim == 1)
        return -4 * Q <= r && r <= 4 * Q;
    int64_t m = g->u[1][i], e = g->u[2][i];
    return Q <= r && r <= 2 * Q && -r <= m && m <= r &&
           0 < e && e <= 2 * Q && 2 * r * e > m * m;
}

static inline int64_t floor_div(int64_t x, int64_t d)
{
    /* Division truncates toward zero in C11. The denominator is positive. */
    return x / d - (x % d < 0);
}

static inline void physical(Grid *g, size_t i)
{
    int64_t r = g->u[0][i];
    if (g->dim == 1) {
        g->f[0][i] = r * r / (2 * Q);
    } else {
        /* Euler with gamma = 2 and kinetic energy K. */
        int64_t m = g->u[1][i], e = g->u[2][i];
        int64_t v = floor_div(m * Q, r);
        int64_t kinetic = m * v / (2 * Q);
        g->f[0][i] = m;
        g->f[1][i] = e + kinetic;
        g->f[2][i] = floor_div((2 * e - kinetic) * v, Q);
    }
}

static inline int64_t transfer(const int64_t *u, const int64_t *f, size_t i)
{
    return floor_div(f[i] + f[i + 1] + 4 * (u[i] - u[i + 1]), 16);
}

static inline void close_faces(Grid *g, int64_t *f)
{
    if (!g->periodic)
        f[g->n - 1] = 0;
    f[-1] = f[g->n - 1];
}

static bool scalar(Grid *g)
{
    size_t n = g->n;
    for (size_t i = 0; i < n; ++i)
        physical(g, i);
    for (int k = 0; k < g->dim; ++k) {
        int64_t *u = g->u[k], *f = g->f[k];
        u[n] = u[0];
        f[n] = f[0];
        for (size_t i = 0; i < n; ++i)
            f[i] = transfer(u, f, i);
        close_faces(g, f);
        for (size_t i = 0; i < n; ++i)
            u[i] += (f - 1)[i] - f[i];
    }
    for (size_t i = 0; i < n; ++i)
        if (!valid(g, i))
            return false;
    return true;
}

#if (defined(__x86_64__) || defined(__i386__)) && (defined(__GNUC__) || defined(__clang__))
#define X86_SIMD
#include <immintrin.h>

#define VECTOR_BITS 256
#include "flux_vec.h"
#undef VECTOR_BITS

#define VECTOR_BITS 512
#include "flux_vec.h"
#undef VECTOR_BITS
#endif

typedef struct {
    const char *name;
    Step step;
} Kernel;

static Kernel kernels[3] = { { "scalar", scalar } };
static int count = 1;

static void dispatch(void)
{
#ifdef X86_SIMD
    if (__builtin_cpu_supports("avx2"))
        kernels[count++] = (Kernel){ "avx2", avx2 };
    if (__builtin_cpu_supports("avx512f"))
        kernels[count++] = (Kernel){ "avx512f", avx512f };
#endif
}

static int64_t total(const Grid *g, int k)
{
    int64_t sum = 0;
    for (size_t i = 0; i < g->n; ++i)
        sum += g->u[k][i];
    return sum;
}

/* Compare all cells and all conserved totals at every step. */
static bool exercise(size_t n, int dim, bool periodic, int steps)
{
    Grid grids[3] = {0};
    int64_t initial[3] = {0};
    bool ok = false;
    for (int a = 0; a < count; ++a) {
        Grid *g = &grids[a];
        if (!allocate(g, n, dim, periodic))
            goto done;
        for (size_t i = 0; i < n; ++i) {
            int64_t j = (int64_t)i;
            if (dim == 1) {
                g->u[0][i] = j * 20471 % (4 * Q) - 2 * Q;
            } else {
                g->u[0][i] = 5 * Q / 4 + j * 2593 % (Q / 2);
                g->u[1][i] = j * 307 % (Q / 4) - Q / 8;
                g->u[2][i] = Q / 2 + j * 1177 % (Q / 4);
            }
        }
    }
    for (int k = 0; k < dim; ++k)
        initial[k] = total(&grids[0], k);
    for (int t = 0; t < steps; ++t) {
        for (int a = 0; a < count; ++a) {
            if (!kernels[a].step(&grids[a]))
                goto done;
            for (int k = 0; k < dim; ++k) {
                if (total(&grids[a], k) != initial[k] ||
                    memcmp(grids[0].u[k], grids[a].u[k], n * sizeof(int64_t)))
                    goto done;
            }
        }
    }
    ok = true;
done:
    for (int a = 0; a < count; ++a)
        free(grids[a].storage);
    return ok;
}

static int selftest(void)
{
    for (int d = 1; d <= 3; d += 2) {
        for (size_t n = 1; n <= 17; ++n)
            if (!exercise(n, d, false, 3) || !exercise(n, d, true, 19))
                return EXIT_FAILURE;
        if (!exercise(2053, d, true, 2048))
            return EXIT_FAILURE;
    }
    puts("70 native trajectories verified");
    return EXIT_SUCCESS;
}

static size_t number(const char *arg, size_t limit)
{
    char *end;
    errno = 0;
    unsigned long v = strtoul(arg, &end, 10);
    if (!*arg || *arg < '1' || *arg > '9' || *end || errno || v > limit)
        return 0;
    return (size_t)v;
}

static int solve(Step step, int dim, bool periodic, size_t n, size_t steps, size_t repeats)
{
    Grid g;
    int result = EXIT_FAILURE;
    size_t bytes = n * sizeof(int64_t);
    if (!allocate(&g, n, dim, periodic))
        return result;
    int64_t *input = malloc(dim * bytes);
    if (!input || fread(input, bytes, dim, stdin) != (size_t)dim ||
        fgetc(stdin) != EOF || ferror(stdin)) {
        fputs("expected exactly N signed 64-bit words per component\n", stderr);
        goto done;
    }
    for (size_t trial = 0; trial < repeats; ++trial) {
        for (int k = 0; k < dim; ++k)
            memcpy(g.u[k], &input[k * n], bytes);
        for (size_t i = 0; i < n; ++i) {
            if (!valid(&g, i)) {
                fprintf(stderr, "invalid state in cell %zu\n", i);
                goto done;
            }
        }
        clock_t start = clock();
        for (size_t t = 0; t < steps; ++t) {
            if (!step(&g)) {
                fprintf(stderr, "state left the domain at step %zu\n", t + 1);
                goto done;
            }
        }
        clock_t end = clock();
        if (repeats > 1) {
            if (start == (clock_t)-1 || end <= start)
                goto done;
            fprintf(stderr, "%.9f\n", (double)(end - start) / CLOCKS_PER_SEC);
        }
    }
    for (int k = 0; k < dim; ++k)
        if (fwrite(g.u[k], bytes, 1, stdout) != 1)
            goto done;
    if (fflush(stdout) == 0)
        result = EXIT_SUCCESS;
done:
    free(input);
    free(g.storage);
    return result;
}

int main(int argc, char **argv)
{
    dispatch();
    if (argc == 2 && !strcmp(argv[1], "selftest"))
        return selftest();
    if (argc == 2 && !strcmp(argv[1], "list")) {
        for (int a = 0; a < count; ++a)
            puts(kernels[a].name);
        return EXIT_SUCCESS;
    }
    if (argc == 6 || argc == 7) {
        Step step = !strcmp(argv[1], "auto") ? kernels[count - 1].step : NULL;
        for (int a = 0; a < count; ++a)
            if (!strcmp(argv[1], kernels[a].name))
                step = kernels[a].step;
        int dim = !strcmp(argv[2], "euler") ? 3 : !strcmp(argv[2], "burgers") ? 1 : 0;
        bool periodic = !strcmp(argv[3], "periodic");
        size_t n = number(argv[4], MAX_CELLS);
        size_t steps = number(argv[5], MAX_STEPS);
        size_t repeats = argc == 7 ? number(argv[6], 100) : 1;
        if (step && dim && (periodic || !strcmp(argv[3], "zero")) && n && steps && repeats)
            return solve(step, dim, periodic, n, steps, repeats);
    }
    fputs("usage: flux list | selftest | ISA {burgers|euler} {periodic|zero} N STEPS [REPEATS]\n", stderr);
    return EXIT_FAILURE;
}
