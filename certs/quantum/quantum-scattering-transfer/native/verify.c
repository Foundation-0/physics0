#include "engine.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static Inputs inputs;
static Batch reference, baseline, result;
static Backend engines[MAX_BACKENDS];
static size_t count, mutations;

static void require(int ok, const char *message)
{
    if (!ok) {
        fprintf(stderr, "native check failed: %s\n", message);
        exit(EXIT_FAILURE);
    }
}

typedef struct { int64_t p, q, c, s, h; } Cell;
typedef struct { int64_t xr, xi, yr, yi; } Waves;

/* Enumerate g = p/q and (c + i s)/h. Each component of D(g)P
   after clearing denominators is bounded by (7 + 6) * 50 = 650.
   Even allowing a bit-0 fault, product components are <= 4*651^2,
   denominators <= 301^2 and determinant defects < 2^44. */
static Cell cell(size_t index)
{
    int64_t a = 1 + (int64_t)(index % 5);
    index /= 5;
    int64_t b = (int64_t)(index % 11) - 5;
    index /= 11;
    int64_t q = 1 + (int64_t)(index % 6);
    int64_t p = (int64_t)(index / 6) - 7;
    return (Cell){p, q, a*a - b*b, 2*a*b, a*a + b*b};
}

static void encode(Batch *m, size_t j, Cell z)
{
    m->col[AR][j] = z.q*z.c + z.p*z.s;
    m->col[AI][j] = z.p*z.c - z.q*z.s;
    m->col[BR][j] = -z.p*z.s;
    m->col[BI][j] = z.p*z.c;
    m->col[CR][j] = m->col[BR][j];
    m->col[CI][j] = -m->col[BI][j];
    m->col[DR][j] = m->col[AR][j];
    m->col[DI][j] = -m->col[AI][j];
    m->col[DEN][j] = z.q*z.h;
    int64_t d = m->col[DEN][j];
    int64_t re = m->col[AR][j], im = m->col[AI][j];
    int64_t u = m->col[BR][j], v = m->col[BI][j];
    require(re*re + im*im - u*u - v*v == d*d, "input determinant");
}

/* Independent oracle: propagate both waves, then apply the derivative
   jump by adding/subtracting i p times their sum. */
static Waves apply(Cell z, Waves w)
{
    int64_t xr = z.c*w.xr + z.s*w.xi, xi = z.c*w.xi - z.s*w.xr;
    int64_t yr = z.c*w.yr - z.s*w.yi, yi = z.c*w.yi + z.s*w.yr;
    int64_t u = z.p*(xr + yr), v = z.p*(xi + yi);
    return (Waves){z.q*xr - v, z.q*xi + u, z.q*yr + v, z.q*yi - u};
}

static void products(void)
{
    for (size_t j = 0; j < PAIRS; ++j) {
        /* Both strides are coprime to PAIRS. Pair zero has d^2 = 90,000^2. */
        Cell a = cell((53*j + PAIRS - 1) % PAIRS), b = cell((101*j + 329) % PAIRS);
        encode(&inputs.left, j, a);
        encode(&inputs.right, j, b);
        Waves u = apply(a, apply(b, (Waves){1, 0, 0, 0}));
        Waves v = apply(a, apply(b, (Waves){0, 0, 1, 0}));
        int64_t d = a.h*b.h*a.q*b.q;
        require(u.xr == v.yr && u.xi == -v.yi && u.yr == v.xr && u.yi == -v.xi,
                "conjugate structure");
        require(u.xr*u.xr + u.xi*u.xi - u.yr*u.yr - u.yi*u.yi == d*d, "flux");
        int64_t row[MATRIX_FIELDS] = {u.xr, u.xi, v.xr, v.xi, u.yr, u.yi,
                                     v.yr, v.yi, d, 0, 0};
        for (int f = 0; f < MATRIX_FIELDS; ++f)
            reference.col[f][j] = row[f];
    }
}

/* |t| <= 16, d <= 8. The recurrence gives |d^n U_n| <= 20^n
   by induction (16*20 + 64 <= 20^2). The last multiplication
   consumes at most 20^7 < 2^31 and the absolute output is < 2^35. */
static void traces(unsigned degree)
{
    inputs.degree = degree;
    for (size_t j = 0; j < TRACES; ++j) {
        int64_t t = (int64_t)(j % 33) - 16, d = 1 + (int64_t)(j / 33);
        inputs.trace[j] = t;
        inputs.scale[j] = d;
        /* First column of [[t,-d],[d,0]]^degree. */
        int64_t x = 1, y = 0;
        for (unsigned k = 0; k < degree; ++k) {
            int64_t first = t*x - d*y;
            y = d*x;
            x = first;
        }
        reference.col[POLY][j] = x;
        reference.col[DISC][j] = (2*d - t)*(2*d + t);
        reference.col[BAND][j] = llabs(t) > 2*d ? -1 : llabs(t) < 2*d;
    }
}

static size_t differing_bits(const Batch *expected, size_t n, int fields)
{
    size_t total = 0;
    for (int f = 0; f < fields; ++f) {
        for (size_t j = 0; j < n; ++j) {
            uint64_t bits = (uint64_t)expected->col[f][j] ^ (uint64_t)result.col[f][j];
            while (bits) {
                ++total;
                bits &= bits - 1;
            }
        }
    }
    return total;
}

static void validate(Kernel fn, size_t n, int fields, int scalar)
{
    /* Every possible tail length, including empty and unaligned subranges. */
    const int64_t guard = INT64_C(1) << 50;
    for (size_t end = 1; end <= 17; ++end) {
        for (int f = 0; f < fields; ++f)
            for (size_t j = 0; j <= 17; ++j)
                result.col[f][j] = guard;
        fn(&inputs, &result, 1, end);
        for (int f = 0; f < fields; ++f) {
            for (size_t j = 0; j <= 17; ++j) {
                int64_t expected = j > 0 && j < end ? reference.col[f][j] : guard;
                require(result.col[f][j] == expected, "tail or guard");
            }
        }
    }
    for (int f = 0; f < fields; ++f)
        for (size_t j = 0; j < n; ++j)
            result.col[f][j] = guard;
    fn(&inputs, &result, 0, n);
    require(differing_bits(&reference, n, fields) == 0, "oracle disagreement");
    if (scalar)
        baseline = result;
    else
        require(differing_bits(&baseline, n, fields) == 0, "scalar disagreement");
}

static void corrupt_outputs(size_t n, int fields)
{
    for (int f = 0; f < fields; ++f) {
        result.col[f][f] ^= INT64_C(1) << 40;
        require(differing_bits(&reference, n, fields) == 1, "missed high bit");
        result.col[f][f] ^= INT64_C(1) << 40;
        ++mutations;
    }
}

static void corrupt_matrices(Kernel fn)
{
    Batch *operands[] = {&inputs.left, &inputs.right};
    for (int side = 0; side < 2; ++side) {
        for (int f = AR; f <= DEN; ++f) {
            for (size_t j = 0; j < PAIRS; j += PAIRS - 1) {
                int64_t original = operands[side]->col[f][j];
                int wide = f == DEN && j == 0;
                operands[side]->col[f][j] = wide ? 1 : original ^ 1;
                fn(&inputs, &result, 0, PAIRS);
                operands[side]->col[f][j] = original;
                int64_t a = result.col[AR][j], b = result.col[AI][j];
                int64_t c = result.col[BR][j], d = result.col[BI][j];
                int64_t e = result.col[CR][j], g = result.col[CI][j];
                int64_t h = result.col[DR][j], k = result.col[DI][j];
                int64_t den = result.col[DEN][j];
                int64_t re = a*h - b*k - c*e + d*g - den*den;
                int64_t im = a*k + b*h - c*g - d*e;
                require((re || im) && re == result.col[DEF_RE][j] &&
                        im == result.col[DEF_IM][j], "missed determinant defect");
                if (wide)
                    require(re > UINT32_MAX, "truncated determinant defect");
                ++mutations;
            }
        }
    }
}

static void corrupt_traces(Kernel fn)
{
    for (size_t j = 0; j < TRACES; j += TRACES - 1) {
        int64_t t = inputs.trace[j], d = inputs.scale[j];
        inputs.trace[j] = 0;
        fn(&inputs, &result, 0, TRACES);
        inputs.trace[j] = t;
        require(result.col[BAND][j] != reference.col[BAND][j] &&
                result.col[POLY][j] != reference.col[POLY][j], "missed trace fault");
        inputs.scale[j] = 4;
        fn(&inputs, &result, 0, TRACES);
        inputs.scale[j] = d;
        require(result.col[DISC][j] != reference.col[DISC][j] &&
                result.col[POLY][j] != reference.col[POLY][j], "missed scale fault");
        mutations += 2;
    }
}

static void verify(void)
{
    products();
    for (size_t i = 0; i < count; ++i) {
        validate(engines[i].product, PAIRS, MATRIX_FIELDS, i == 0);
        corrupt_outputs(PAIRS, MATRIX_FIELDS);
        corrupt_matrices(engines[i].product);
    }
    for (unsigned n = 0; n <= MAX_DEGREE; ++n) {
        traces(n);
        for (size_t i = 0; i < count; ++i) {
            validate(engines[i].bloch, TRACES, BLOCH_FIELDS, i == 0);
            if (n == MAX_DEGREE) {
                corrupt_outputs(TRACES, BLOCH_FIELDS);
                corrupt_traces(engines[i].bloch);
            }
        }
    }
    printf("native products=%d bloch=%d differing_bits=0 mutations=%zu backends=",
           PAIRS, TRACES*(MAX_DEGREE+1), mutations);
    for (size_t i = 0; i < count; ++i)
        printf("%s%s", i ? "," : "", engines[i].name);
    printf(" preferred=%s\n", engines[count-1].name);
}

static int compare(const void *a, const void *b)
{
    double x = *(const double *)a, y = *(const double *)b;
    return (x > y) - (x < y);
}

static void benchmark(int bloch)
{
    enum { SAMPLES = 7, ROWS = 256 };
    const int repetitions = bloch ? 8000 : 3000;
    double elapsed[MAX_BACKENDS][SAMPLES];
    if (bloch)
        traces(MAX_DEGREE);
    else
        products();
    for (size_t s = 0; s < SAMPLES; ++s) {
        for (size_t step = 0; step < count; ++step) {
            size_t i = (s + step) % count;
            Kernel fn = bloch ? engines[i].bloch : engines[i].product;
            fn(&inputs, &result, 0, ROWS);
            clock_t start = clock();
            for (int j = 0; j < repetitions; ++j)
                fn(&inputs, &result, 0, ROWS);
            clock_t end = clock();
            require(start != (clock_t)-1 && end > start, "timer resolution");
            elapsed[i][s] = (double)(end - start) * 1e9 / CLOCKS_PER_SEC / ROWS / repetitions;
            require(!differing_bits(&reference, ROWS, bloch ? BLOCH_FIELDS : MATRIX_FIELDS),
                    "timed result");
        }
    }
    for (size_t i = 0; i < count; ++i) {
        qsort(elapsed[i], SAMPLES, sizeof(double), compare);
        double median = elapsed[i][SAMPLES/2];
        printf("bench %s %s %.3f ns/row speedup=%.2fx\n", bloch ? "bloch" : "product",
               engines[i].name, median, elapsed[0][SAMPLES/2] / median);
    }
}

int main(int argc, char **argv)
{
    if (argc > 2 || (argc == 2 && strcmp(argv[1], "--bench"))) {
        fprintf(stderr, "usage: %s [--bench]\n", argv[0]);
        return EXIT_FAILURE;
    }
    count = available_backends(engines);
    verify();
    if (argc == 2) {
        benchmark(0);
        benchmark(1);
    }
    return EXIT_SUCCESS;
}
