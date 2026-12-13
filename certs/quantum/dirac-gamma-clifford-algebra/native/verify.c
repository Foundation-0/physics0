#include "batch.h"
#include "dense.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

enum { BASES = 3, TUPLES = 256, CASES = 4096 };
_Static_assert(TUPLES % LANES == 0 && CASES % LANES == 0, "partial batch");

typedef enum {
    OK, DENSE, DIFFERENCE, CLIFFORD, FOUR_TRACE, AXIAL_TRACE,
    SLASH_TRACE, DISPERSION, CONTRACTION, PROJECTOR, CHECK_COUNT
} Check;

static const char *const names[CHECK_COUNT] = {
    "ok", "dense", "product bits", "Clifford", "four trace", "axial trace",
    "slash trace", "dispersion", "contraction", "projector"
};

typedef struct {
    Multiply mul;
    Check inject;
    int basis, offset;
} Run;

/* Each row has one entry, encoded by its signed one-based column.
   Each generator is either purely real or purely imaginary. */
typedef struct {
    int column[DIM];
    bool imaginary;
} Generator;

static const Generator table[BASES][DIM] = {
    { /* Dirac */
        {{1, 2, -3, -4}, false}, {{4, 3, -2, -1}, false},
        {{-4, 3, 2, -1}, true}, {{3, -4, -1, 2}, false}
    },
    { /* Weyl */
        {{3, 4, 1, 2}, false}, {{-4, -3, 2, 1}, false},
        {{4, -3, -2, 1}, true}, {{-3, 4, 1, -2}, false}
    },
    { /* Majorana */
        {{-4, 3, -2, 1}, true}, {{1, -2, 3, -4}, true},
        {{4, -3, -2, 1}, true}, {{-2, -1, -4, -3}, true}
    }
};

static const int sign[DIM] = {1, -1, -1, -1};

static int metric(int i, int j)
{
    return i == j ? sign[i] : 0;
}

static int epsilon(const int u[DIM])
{
    int parity = 1;
    for (int i = 0; i < DIM; ++i) {
        for (int j = i + 1; j < DIM; ++j) {
            if (u[i] == u[j])
                return 0;
            if (u[i] > u[j])
                parity = -parity;
        }
    }
    return parity;
}

static void insert(Batch *out, int lane, Generator g)
{
    for (int row = 0; row < DIM; ++row) {
        int col = g.column[row];
        Entry *e = &out->at[row][abs(col) - 1];
        (g.imaginary ? e->im : e->re)[lane] = col > 0 ? 1 : -1;
    }
}

static void add(Batch *a, const Batch *b, int lane, int64_t factor)
{
    for (int i = 0; i < DIM; ++i) {
        for (int j = 0; j < DIM; ++j) {
            a->at[i][j].re[lane] += factor * b->at[i][j].re[lane];
            a->at[i][j].im[lane] += factor * b->at[i][j].im[lane];
        }
    }
}

static void diagonal(Batch *a, int lane, int64_t value)
{
    for (int i = 0; i < DIM; ++i)
        a->at[i][i].re[lane] += value;
}

static bool product(const Run *run, const Batch *a, const Batch *b, Batch *out)
{
    Batch reference;
    scalar(a, b, &reference);
    memset(out, 0xa5, sizeof *out);
    run->mul(a, b, out);
    if (run->inject == DIFFERENCE)
        out->at[3][0].im[LANES - 1] ^= 1;
    return memcmp(&reference, out, sizeof reference) == 0;
}

static Check clifford(Run *run, Batch g[DIM])
{
    for (int mu = 0; mu < DIM; ++mu)
        for (int l = 0; l < LANES; ++l)
            insert(&g[mu], l, table[run->basis][mu]);

    if (run->inject == CLIFFORD)
        g[0].at[0][0].re[1] += 1;

    for (int mu = 0; mu < DIM; ++mu) {
        for (int nu = 0; nu < DIM; ++nu) {
            run->offset = DIM * mu + nu;
            Batch ab, ba, expected = {0};
            if (!product(run, &g[mu], &g[nu], &ab) || !product(run, &g[nu], &g[mu], &ba))
                return DIFFERENCE;
            for (int l = 0; l < LANES; ++l) {
                add(&ab, &ba, l, 1);
                diagonal(&expected, l, 2 * metric(mu, nu));
            }
            if (memcmp(&ab, &expected, sizeof ab) != 0)
                return CLIFFORD;
        }
    }
    return OK;
}

static bool trace_is(const Batch *a, int l, int64_t re, int64_t im)
{
    int64_t x = 0, y = 0;
    for (int i = 0; i < DIM; ++i) {
        x += a->at[i][i].re[l];
        y += a->at[i][i].im[l];
    }
    return x == re && y == im;
}

static Check traces(Run *run, const Batch g[DIM])
{
    Batch ab, cd, five;
    if (!product(run, &g[0], &g[1], &ab) || !product(run, &g[2], &g[3], &cd)
        || !product(run, &ab, &cd, &five))
        return DIFFERENCE;
    for (int i = 0; i < DIM; ++i) {
        for (int j = 0; j < DIM; ++j) {
            Entry *e = &five.at[i][j];
            for (int l = 0; l < LANES; ++l) {
                int64_t temp = e->re[l];
                e->re[l] = -e->im[l];
                e->im[l] = temp;
            }
        }
    }

    for (int n = 0; n < TUPLES; n += LANES) {
        run->offset = n;
        Batch word[DIM] = {0}, ordinary, axial;
        int expected[LANES], oriented[LANES];
        for (int l = 0; l < LANES; ++l) {
            int u[DIM];
            for (int k = 0; k < DIM; ++k) {
                u[k] = ((n + l) >> (2 * (3 - k))) & 3;
                insert(&word[k], l, table[run->basis][u[k]]);
            }
            int a = u[0], b = u[1], c = u[2], d = u[3];
            expected[l] = 4 * (metric(a, b) * metric(c, d) - metric(a, c) * metric(b, d)
                               + metric(a, d) * metric(b, c));
            oriented[l] = -4 * epsilon(u);
        }
        if (!product(run, &word[0], &word[1], &ab) || !product(run, &word[2], &word[3], &cd)
            || !product(run, &ab, &cd, &ordinary) || !product(run, &five, &ordinary, &axial))
            return DIFFERENCE;
        if (run->inject == FOUR_TRACE)
            ordinary.at[2][2].im[LANES - 1] += 1;
        for (int l = 0; l < LANES; ++l) {
            if (!trace_is(&ordinary, l, expected[l], 0))
                return FOUR_TRACE;
            if (run->inject == AXIAL_TRACE)
                oriented[l] = -oriented[l];
            if (!trace_is(&axial, l, 0, oriented[l]))
                return AXIAL_TRACE;
        }
    }
    return OK;
}

typedef struct {
    int64_t v[DIM];
} Momentum;

static int64_t dot(Momentum a, Momentum b)
{
    return a.v[0] * b.v[0] - a.v[1] * b.v[1] - a.v[2] * b.v[2] - a.v[3] * b.v[3];
}

static void slash(Batch *out, const Batch g[DIM], int lane, Momentum p)
{
    for (int k = 0; k < DIM; ++k)
        add(out, &g[k], lane, sign[k] * p.v[k]);
}

static Momentum sample(uint32_t *seed)
{
    Momentum p;
    for (int k = 0; k < DIM; ++k) {
        *seed = *seed * UINT32_C(1664525) + UINT32_C(1013904223);
        p.v[k] = (int64_t)((*seed >> 16) % 255) - 127;
    }
    return p;
}

static Check momenta(Run *run, const Batch g[DIM])
{
    uint32_t seed = 41;
    for (int n = 0; n < CASES; n += LANES) {
        run->offset = n;
        Batch a = {0}, b = {0}, norm = {0}, rhs = {0}, lhs = {0}, aa, ab;
        Momentum input[LANES];
        /* Components <= 127 in magnitude. Slash entries <= 508,
           each product component <= 8*508^2 and each sum <= 32*508^2. */
        for (int l = 0; l < LANES; ++l) {
            Momentum p = sample(&seed), q = sample(&seed);
            if (n + l == 0)
                p = (Momentum){{0, 0, 0, 0}};
            if (n + l == 1)
                p = (Momentum){{5, 0, 3, -4}};
            input[l] = p;
            slash(&a, g, l, p);
            slash(&b, g, l, q);
            if (run->inject == SLASH_TRACE) {
                for (int k = 1; k < DIM; ++k) {
                    add(&a, &g[k], l, 2 * p.v[k]);
                    add(&b, &g[k], l, 2 * q.v[k]);
                }
            }
            diagonal(&norm, l, dot(p, p));
            diagonal(&rhs, l, 4 * dot(p, q));
        }
        /* Reversing every spatial sign preserves p^2 and p.q. This linear
           test recovers each original contravariant component separately. */
        for (int mu = 0; mu < DIM; ++mu) {
            Batch projected;
            if (!product(run, &g[mu], &a, &projected))
                return DIFFERENCE;
            for (int l = 0; l < LANES; ++l)
                if (!trace_is(&projected, l, 4 * input[l].v[mu], 0))
                    return SLASH_TRACE;
        }
        if (run->inject == DISPERSION) {
            a.at[1][2].re[0] += 1;
            a.at[2][1].re[0] += 1;
        }
        if (!product(run, &a, &a, &aa) || !product(run, &a, &b, &ab))
            return DIFFERENCE;
        if (memcmp(&norm, &aa, sizeof aa) != 0)
            return DISPERSION;

        for (int k = 0; k < DIM; ++k) {
            Batch tmp, term;
            if (!product(run, &g[k], &ab, &tmp) || !product(run, &tmp, &g[k], &term))
                return DIFFERENCE;
            int factor = run->inject == CONTRACTION && k == 2 ? 1 : sign[k];
            for (int l = 0; l < LANES; ++l)
                add(&lhs, &term, l, factor);
        }
        if (memcmp(&lhs, &rhs, sizeof lhs) != 0)
            return CONTRACTION;
    }
    return OK;
}

static Check projectors(Run *run, const Batch g[DIM])
{
    for (int n = 0; n < CASES; n += LANES) {
        run->offset = n;
        Batch numerator = {0}, expected = {0}, square;
        for (int l = 0; l < LANES; ++l) {
            /* |x|,|y|,|z| <= 8. E <= 1216, 832 <= m <= 1024.
               The numerator has components <= 3776 and 8*3776^2 < 2^27. */
            int x = ((n + l) >> 8) - 8;
            int y = (((n + l) >> 4) & 15) - 8;
            int z = ((n + l) & 15) - 8;
            int r2 = x * x + y * y + z * z;
            Momentum p = {{1024 + r2, 64 * x, 64 * y, 64 * z}};
            int64_t m = 1024 - r2;
            if (m <= 0 || dot(p, p) != m * m)
                return PROJECTOR;
            slash(&numerator, g, l, p);
            diagonal(&numerator, l, m);
            add(&expected, &numerator, l, 2 * m);
        }
        if (run->inject == PROJECTOR)
            diagonal(&numerator, LANES - 1, 1);
        if (!product(run, &numerator, &numerator, &square))
            return DIFFERENCE;
        if (memcmp(&square, &expected, sizeof square) != 0)
            return PROJECTOR;
    }
    return OK;
}

static Check verify(Run *run)
{
    if (!dense(run->mul, run->inject == DENSE))
        return DENSE;
    for (run->basis = 0; run->basis < BASES; ++run->basis) {
        Batch g[DIM] = {0};
        Check status = clifford(run, g);
        if (status == OK)
            status = traces(run, g);
        if (status == OK)
            status = momenta(run, g);
        if (status == OK)
            status = projectors(run, g);
        if (status != OK)
            return status;
    }
    return OK;
}

int main(int argc, char **argv)
{
    if (argc > 2 || (argc == 2 && strcmp(argv[1], "--bench") != 0)) {
        fprintf(stderr, "usage: %s [--bench]\n", argv[0]);
        return EXIT_FAILURE;
    }

    Engine engines[MAX_ENGINES];
    int count = available(engines);
    for (int i = 0; i < count; ++i) {
        for (Check check = OK; check < CHECK_COUNT; ++check) {
            Run run = {engines[i].mul, check, 0, 0};
            Check found = verify(&run);
            if (found != check) {
                fprintf(stderr, "%s basis=%d batch=%d expected=%s observed=%s\n",
                        engines[i].name, run.basis, run.offset, names[check], names[found]);
                return EXIT_FAILURE;
            }
        }
        printf("%s PASS dense=%d bases=%d pairs=%d trace4=%d trace5x4=%d "
               "slash_trace=%d slash=%d contraction=%d projector=%d differing_bits=0 "
               "mutations=%d/%d\n",
               engines[i].name, DENSE_CASES, BASES, BASES * DIM * DIM, BASES * TUPLES,
               BASES * TUPLES, BASES * DIM * CASES, BASES * CASES, BASES * CASES, BASES * CASES,
               CHECK_COUNT - 1, CHECK_COUNT - 1);
    }
    if (argc == 2 && !benchmark(engines, count)) {
        fputs("benchmark validation failed\n", stderr);
        return EXIT_FAILURE;
    }
    return EXIT_SUCCESS;
}
