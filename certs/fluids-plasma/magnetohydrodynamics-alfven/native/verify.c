#include "mhd.h"

#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

enum { STEPS = 16, TRIALS = 7, REPEATS = 1024, EMF_LIMIT = 1000000 };
#define GUIDE INT64_C(1000000000000)

/* Four signed edge contributions per face, six faces per cell. Include
   the warmup in the longest run. Input sizes and step counts are fixed. */
_Static_assert(STEPS + 2 <= REPEATS + 1, "invalid run limit");
_Static_assert(6 * (GUIDE + 1 + 4LL * EMF_LIMIT * (REPEATS + 1)) < INT64_MAX,
               "face or net flux could overflow");

static void require(int condition, const char *message)
{
    if (!condition) {
        fprintf(stderr, "native verification failed: %s\n", message);
        exit(EXIT_FAILURE);
    }
}

static int64_t *allocate(size_t n)
{
    int64_t *p = calloc(n, sizeof(*p));
    require(p != NULL, "allocation");
    return p;
}

#define SEED UINT64_C(0x5ae8db3459012761)
static uint64_t state = SEED;

static int64_t draw(int64_t low, int64_t high)
{
    state = state * UINT64_C(6364136223846793005) + UINT64_C(1442695040888963407);
    return low + (int64_t)((state >> 24) % (uint64_t)(high - low + 1));
}

static Batch create_batch(size_t n)
{
    require(n >= 8, "batch too small for boundary cases");
    Batch b = {.n = n};
    for (int j = 0; j < INPUTS; ++j)
        b.in[j] = allocate(n);
    for (int j = 0; j < OUTPUTS; ++j)
        b.out[j] = allocate(n);

    static const int angles[][3] = {
        {1, 0, 1}, {0, -1, 1}, {-3, 4, 5}, {12, -5, 13},
        {-7, -24, 25}, {20, 21, 29}, {63, -16, 65}, {16, 63, 65}
    };
    for (size_t i = 0; i < n; ++i) {
        b.in[M][i] = draw(1, 255);
        for (int j = VX; j <= BZ; ++j)
            b.in[j][i] = draw(-10000, 10000);
        b.in[A2][i] = draw(1, 100000);
        b.in[B2][i] = draw(1, 100000);
        const int *angle = angles[i % (sizeof(angles) / sizeof(angles[0]))];
        for (int j = 0; j < 3; ++j)
            b.in[COS + j][i] = angle[j];
    }
    /* Equality in both directions, a repeated root, and large products. */
    b.in[A2][0] = b.in[B2][0];
    for (int j = 0; j < 3; ++j) {
        b.in[M][j] = j == 2 ? 255 : 1;
        for (int k = 0; k < 3; ++k) {
            if (j == 2)
                b.in[VX + k][j] = 10000;
            b.in[BX + k][j] = (j == 0 ? -1 : 1) * b.in[VX + k][j];
        }
    }
    b.in[A2][7] = b.in[B2][7] = 100000;
    return b;
}

static void free_batch(Batch *b)
{
    for (int j = 0; j < INPUTS; ++j)
        free(b->in[j]);
    for (int j = 0; j < OUTPUTS; ++j)
        free(b->out[j]);
}

/* First check every range, then multiply. |mv +/- B| <= 2,560,000,
   d |a2-b2|, |a2 s|, |b2 s| <= 6,500,000. Each factor fits signed
   32 bits. All sums, including the expanded oracle, fit signed 64 bits. */
static int admissible(const Batch *b)
{
    for (size_t i = 0; i < b->n; ++i) {
        for (int j = 0; j < INPUTS; ++j) {
            static const int lo[] = {1, -10000, -10000, -10000, -10000, -10000,
                                     -10000, 1, 1, -65, -65, 1};
            static const int hi[] = {255, 10000, 10000, 10000, 10000, 10000,
                                     10000, 100000, 100000, 65, 65, 65};
            if (b->in[j][i] < lo[j] || b->in[j][i] > hi[j])
                return 0;
        }
        int64_t c = b->in[COS][i], s = b->in[SIN][i], d = b->in[DEN][i];
        if (c * c + s * s != d * d)
            return 0;
    }
    return 1;
}

static int valid_certificates(const Batch *b)
{
    for (size_t i = 0; i < b->n; ++i) {
        int64_t m = b->in[M][i], v2 = 0, h = 0, mag = 0;
        for (int j = 0; j < 3; ++j) {
            int64_t v = b->in[VX + j][i], field = b->in[BX + j][i];
            v2 += v * v;
            h += v * field;
            mag += field * field;
        }
        int64_t energy = m * m * v2 + mag;
        int64_t a = b->in[A2][i], t = b->in[B2][i];
        int64_t d = b->in[DEN][i], c = b->in[COS][i];
        int64_t delta = (a + t) * (a + t) * d * d - 4 * a * t * c * c;
        if (b->out[PLUS][i] != energy + 2 * m * h ||
            b->out[MINUS][i] != energy - 2 * m * h ||
            b->out[ENERGY2][i] != energy || b->out[HC][i] != h ||
            b->out[DELTA][i] != delta)
            return 0;
    }
    return 1;
}

static void dump_batch(const Batch *b)
{
    for (size_t i = 0; i < b->n; ++i) {
        printf("{\"kind\":\"algebra\",\"m\":%" PRId64, b->in[M][i]);
        for (int j = VX; j <= BX; j += 3)
            printf(",\"%s\":[%" PRId64 ",%" PRId64 ",%" PRId64 "]",
                   j == VX ? "v" : "b", b->in[j][i], b->in[j+1][i], b->in[j+2][i]);
        static const char *names[] = {"a2", "b2", "c", "s", "d",
                                      "plus", "minus", "energy2", "hc", "delta"};
        for (int j = A2; j < INPUTS + OUTPUTS; ++j) {
            const int64_t *p = j < INPUTS ? b->in[j] : b->out[j-INPUTS];
            printf(",\"%s\":%" PRId64, names[j-A2], p[i]);
        }
        puts("}");
    }
}

static size_t storage(const Grid *g)
{
    return (g->nx + 1) * g->ny * g->nz;
}

static Grid grid(size_t nx, size_t ny, size_t nz)
{
    Grid g = {.nx = nx, .ny = ny, .nz = nz};
    for (int j = 0; j < 3; ++j)
        g.e[j] = allocate(storage(&g));
    return g;
}

static void set_emf(const Grid *g)
{
    for (int j = 0; j < 3; ++j) {
        for (size_t i = 0; i < storage(g); i += g->nx + 1) {
            for (size_t x = 0; x < g->nx; ++x)
                g->e[j][i+x] = draw(-EMF_LIMIT, EMF_LIMIT);
            g->e[j][i + g->nx] = g->e[j][i];
        }
    }
}

static void free_grid(Grid *g)
{
    for (int j = 0; j < 3; ++j)
        free(g->e[j]);
}

static Faces initial(const Grid *g)
{
    Faces f = {.div = allocate(storage(g))};
    for (int j = 0; j < 3; ++j)
        f.b[j] = allocate(storage(g));
    for (size_t i = 0; i < storage(g); ++i) {
        f.b[0][i] = GUIDE;
        f.b[1][i] = -GUIDE / 2;
        f.b[2][i] = GUIDE / 4;
    }
    return f;
}

static void free_faces(Faces *f)
{
    for (int j = 0; j < 3; ++j)
        free(f->b[j]);
    free(f->div);
}

/* Independent incidence oracle. Scatter each edge onto its four oriented
   faces. Then distribute each face flux to the two incident cells. */
static void reference(const Grid *g, Faces *f, int repeats)
{
    size_t row = g->nx + 1, slab = row * g->ny;
    memset(f->div, 0, storage(g) * sizeof(int64_t));
    for (int pass = 0; pass < 2; ++pass) {
        for (size_t i = 0; i < storage(g); ++i) {
            if (i % row == g->nx)
                continue;
            size_t prev[] = {
                i % row ? i - 1 : i + g->nx - 1,
                (i / row) % g->ny ? i - row : i + slab - row,
                i >= slab ? i - slab : i + storage(g) - slab
            };
            for (int j = 0; j < 3; ++j) {
                if (pass == 0) {
                    int a = (j + 1) % 3, b = (j + 2) % 3;
                    int64_t e = repeats * g->e[j][i];
                    f->b[a][i] += e;
                    f->b[a][prev[b]] -= e;
                    f->b[b][i] -= e;
                    f->b[b][prev[a]] += e;
                } else {
                    f->div[i] -= f->b[j][i];
                    f->div[prev[j]] += f->b[j][i];
                }
            }
        }
    }
    for (size_t i = g->nx; i < storage(g); i += row)
        f->b[0][i] = f->b[0][i - g->nx];
}

static int same(const Grid *g, const Faces *a, const Faces *b)
{
    size_t bytes = storage(g) * sizeof(int64_t);
    for (int j = 0; j < 3; ++j)
        if (memcmp(a->b[j], b->b[j], bytes))
            return 0;
    return memcmp(a->div, b->div, bytes) == 0;
}

static void dump_array(const Grid *g, const int64_t *p)
{
    putchar('[');
    for (size_t i = 0; i < storage(g); ++i) {
        if (i % (g->nx + 1) != g->nx)
            printf("%s%" PRId64, i ? "," : "", p[i]);
    }
    putchar(']');
}

static void dump_field(const Grid *g, const char *name, int64_t *const *field)
{
    printf(",\"%s\":[", name);
    for (int j = 0; j < 3; ++j) {
        if (j)
            putchar(',');
        dump_array(g, field[j]);
    }
    putchar(']');
}

static size_t faults;

static size_t verify_batch(const Engine *engine, const Engine *scalar, size_t n, int dump)
{
    Batch b = create_batch(n);
    require(admissible(&b), "batch outside arithmetic domain");
    engine->evaluate(&b);
    require(valid_certificates(&b), "certificate differs from expansion");
    if (engine != scalar) {
        Batch control = b;
        for (int j = 0; j < OUTPUTS; ++j)
            control.out[j] = allocate(n);
        scalar->evaluate(&control);
        for (int j = 0; j < OUTPUTS; ++j) {
            require(!memcmp(control.out[j], b.out[j], n * sizeof(int64_t)),
                    "certificate bits differ from scalar");
            free(control.out[j]);
        }
    }
    if (dump)
        dump_batch(&b);
    for (int j = 0; j < OUTPUTS; ++j) {
        for (size_t i = 0; i < 2; ++i) {
            size_t lane = i ? n - 1 : 0;
            b.out[j][lane] ^= INT64_C(1) << 37;
            require(!valid_certificates(&b), "corrupt certificate accepted");
            b.out[j][lane] ^= INT64_C(1) << 37;
            ++faults;
        }
    }
    for (int j = 0; j < INPUTS; ++j) {
        int64_t saved = b.in[j][0];
        b.in[j][0] = INT64_MAX;
        require(!admissible(&b), "out-of-range factor accepted");
        b.in[j][0] = saved;
        ++faults;
    }
    b.in[SIN][0] = 1;
    require(!admissible(&b), "non-unit angle accepted");
    ++faults;
    free_batch(&b);
    return n;
}

static size_t verify_grid(const Engine *engine, const Engine *scalar, Grid g, int dump)
{
    Faces f = initial(&g), ref = initial(&g), control = initial(&g);
    int steps = dump ? 3 : STEPS;
    for (int t = 1; t <= steps; ++t) {
        set_emf(&g);
        if (dump) {
            printf("{\"kind\":\"ct\",\"shape\":[%zu,%zu,%zu],\"step\":%d",
                   g.nx, g.ny, g.nz, t);
            dump_field(&g, "before", f.b);
            dump_field(&g, "emf", g.e);
        }
        engine->advance(&g, &f);
        reference(&g, &ref, 1);
        require(same(&g, &f, &ref), "field or flux mismatch");
        if (engine != scalar) {
            scalar->advance(&g, &control);
            require(same(&g, &f, &control), "CT bits differ from scalar");
        }
        for (size_t i = 0; i < storage(&g); ++i)
            require(!f.div[i], "monopole generated by induction");
        if (dump) {
            dump_field(&g, "after", f.b);
            printf(",\"div\":");
            dump_array(&g, f.div);
            puts("}");
        }
    }
    /* Catch a damaged tail value on each output plane. */
    for (int j = 0; j <= 3; ++j) {
        int64_t *p = j < 3 ? f.b[j] : f.div;
        p[g.nx - 1] ^= 1;
        require(!same(&g, &f, &ref), "corrupt field accepted");
        p[g.nx - 1] ^= 1;
        ++faults;
    }
    /* Alter one edge in the actual update only. Its curl still has zero
       divergence, so this exercises the individual face comparisons. */
    reference(&g, &ref, 1);
    g.e[2][1] = g.e[2][1] > 0 ? g.e[2][1] - 1 : g.e[2][1] + 1;
    engine->advance(&g, &f);
    require(!same(&g, &f, &ref), "wrong curl accepted");
    require(!memcmp(f.div, ref.div, storage(&g) * sizeof(int64_t)),
            "an edge mutation alone changed divergence");
    ++faults;
    /* A bad face must appear as opposite charges even across the seam.
       This also detects a divergence implementation returning all zeros. */
    f.b[0][0] += 1;
    engine->advance(&g, &f);
    ref.div[0] = -1;
    ref.div[g.nx-1] = 1;
    require(!memcmp(f.div, ref.div, storage(&g) * sizeof(int64_t)),
            "incorrect monopole pair");
    ++faults;
    free_faces(&f);
    free_faces(&ref);
    free_faces(&control);
    free_grid(&g);
    return g.nx * g.ny * g.nz * (size_t)steps;
}

static double elapsed_per_item(clock_t start, clock_t end, size_t n)
{
    require(start != (clock_t)-1 && end > start, "clock failed or too coarse");
    return (double)(end - start) * 1e9 / CLOCKS_PER_SEC / n / REPEATS;
}

static double measure_grid(const Engine *engine, Grid g)
{
    Faces f = initial(&g), ref = initial(&g);
    set_emf(&g);
    engine->advance(&g, &f);
    clock_t start = clock();
    for (int t = 0; t < REPEATS; ++t)
        engine->advance(&g, &f);
    clock_t end = clock();
    reference(&g, &ref, REPEATS + 1);
    require(same(&g, &f, &ref), "benchmark field or flux mismatch");
    free_faces(&f);
    free_faces(&ref);
    free_grid(&g);
    return elapsed_per_item(start, end, g.nx * g.ny * g.nz);
}

static double measure_batch(const Engine *engine)
{
    Batch b = create_batch(2048);
    require(admissible(&b), "benchmark input range");
    engine->evaluate(&b);
    clock_t start = clock();
    for (int t = 0; t < REPEATS; ++t)
        engine->evaluate(&b);
    clock_t end = clock();
    require(valid_certificates(&b), "benchmark certificate mismatch");
    free_batch(&b);
    return elapsed_per_item(start, end, b.n);
}

static double median(double values[TRIALS])
{
    for (int i = 1; i < TRIALS; ++i) {
        for (int j = i; j > 0 && values[j] < values[j-1]; --j) {
            double tmp = values[j];
            values[j] = values[j-1];
            values[j-1] = tmp;
        }
    }
    return values[TRIALS / 2];
}

static void benchmark(const Engine *engines, size_t count)
{
    printf("median CPU ns/item over %d trials of %d passes, scalar speed ratios\n",
           TRIALS, REPEATS);
    const char *names[] = {"ct2d", "ct3d", "algebra"};
    for (int task = 0; task < 3; ++task) {
        double times[MAX_ENGINES][TRIALS];
        for (int trial = 0; trial < TRIALS; ++trial) {
            for (size_t k = 0; k < count; ++k) {
                size_t i = (k + trial) % count;
                state = SEED + (uint64_t)trial;
                if (task == 2)
                    times[i][trial] = measure_batch(&engines[i]);
                else
                    times[i][trial] = measure_grid(&engines[i], task == 0 ?
                                                   grid(128, 32, 1) : grid(64, 8, 8));
            }
        }
        double scalar = median(times[0]);
        printf("%s scalar=%.3f", names[task], scalar);
        for (size_t i = 1; i < count; ++i) {
            double simd = median(times[i]);
            printf(" %s=%.3f (%.2fx)", engines[i].name, simd, scalar / simd);
        }
        putchar('\n');
    }
}

int main(int argc, char **argv)
{
    Engine engines[MAX_ENGINES];
    size_t count = dispatch(engines);
    if (argc == 2 && !strcmp(argv[1], "--dump")) {
        const Engine *chosen = &engines[count - 1];
        verify_batch(chosen, engines, 19, 1);
        verify_grid(chosen, engines, grid(11, 4, 1), 1);
        verify_grid(chosen, engines, grid(11, 4, 3), 1);
        return 0;
    }
    if (argc == 2 && !strcmp(argv[1], "--bench")) {
        benchmark(engines, count);
        return 0;
    }
    if (argc != 1) {
        fprintf(stderr, "usage: %s [--bench|--dump]\n", argv[0]);
        return EXIT_FAILURE;
    }
    printf("native dispatch=%s\n", engines[count - 1].name);
    for (size_t i = 0; i < count; ++i) {
        state = SEED;
        const Engine *engine = &engines[i];
        size_t cells = 0, grids = 0;
        size_t lanes = verify_batch(engine, engines, 19, 0);
        lanes += verify_batch(engine, engines, 8191, 0);
        for (size_t width = 2; width <= 9; ++width) {
            cells += verify_grid(engine, engines, grid(width, 5, 1), 0);
            cells += verify_grid(engine, engines, grid(width, 5, 3), 0);
            grids += 2;
        }
        cells += verify_grid(engine, engines, grid(131, 69, 1), 0);
        cells += verify_grid(engine, engines, grid(67, 31, 13), 0);
        grids += 2;
        printf("%s certificates=%zu grids=%zu cell_steps=%zu differing_bits=0 "
               "max_abs_div=0\n", engine->name, lanes, grids, cells);
    }
    printf("native mutations rejected=%zu\n", faults);
    return 0;
}
