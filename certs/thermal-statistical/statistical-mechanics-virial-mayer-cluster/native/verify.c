#define _POSIX_C_SOURCE 200809L
#include "kernel.h"

#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

struct graphs {
    struct cuts cuts;
    size_t count;
    uint32_t bits[GRAPHS], expected[GRAPHS], actual[GRAPHS];
};

static struct graphs graphs[2];
static struct fractions inputs;
static struct values actual;
static size_t mutations;

static void require(int good, const char *message)
{
    if (!good) {
        fprintf(stderr, "native verification failed: %s\n", message);
        exit(EXIT_FAILURE);
    }
}

static void make_inputs(void)
{
    size_t i = 0;
    for (int q = 1; q <= 127; ++q) {
        for (int p = 0; p < q; ++p) {
            inputs.p[i] = p;
            inputs.q[i] = q;
            inputs.n[i] = 2 + i % 29;
            ++i;
        }
    }
    static const int64_t p[] = {0, 1, 8192, 16382, 16383};
    static const int64_t n[] = {2, 30, 31, 65537, INT64_C(1) << 30};
    for (int j = 0; j < 5; ++j, ++i) {
        inputs.p[i] = p[j];
        inputs.q[i] = 16384;
        inputs.n[i] = n[j];
    }
    require(i == ROWS, "EOS row count");
}

/* Check the widening multiply contract before dispatch. */
static int valid_inputs(void)
{
    for (size_t i = 0; i < ROWS; ++i) {
        if (inputs.p[i] < 0 || inputs.q[i] < 1 || inputs.q[i] > 16384 ||
            inputs.p[i] >= inputs.q[i] || inputs.n[i] < 2 ||
            inputs.n[i] > (INT64_C(1) << 30))
            return 0;
    }
    return 1;
}

static void verify_input_bounds(void)
{
    int64_t *fields[] = {inputs.p, inputs.p, inputs.q, inputs.q, inputs.n, inputs.n};
    int64_t bad[] = {-1, inputs.q[0], 0, 16385, 1, (INT64_C(1) << 30) + 1};
    require(valid_inputs(), "EOS domain");
    for (size_t i = 0; i < sizeof bad / sizeof bad[0]; ++i) {
        int64_t saved = *fields[i];
        *fields[i] = bad[i];
        require(!valid_inputs(), "surviving EOS domain mutation");
        ++mutations;
        *fields[i] = saved;
    }
    require(valid_inputs(), "EOS domain restore");
}

/* Check both sides against a third evaluation, including common-mode errors. */
static int valid_row(size_t i)
{
    int64_t q = inputs.q[i], p = inputs.p[i], n = inputs.n[i];
    int64_t cubic = 3 * (q*(q*q+p*q+p*p) - p*p*p);
    int64_t coefficient = (n-1)*(n+2);
    return actual.cs[i] == cubic && actual.py[i] == cubic &&
           actual.series[i] == coefficient && actual.formula[i] == coefficient;
}

static int valid_eos(size_t count)
{
    for (size_t i = 0; i < count; ++i)
        if (!valid_row(i))
            return 0;
    return 1;
}

static void verify_eos(const struct engine *engine)
{
    verify_input_bounds();
    for (size_t j = 0; j < 16; ++j) {
        size_t end = j < 8 ? j : ROWS - 15 + j;
        memset(&actual, 0, sizeof actual);
        engine->eos(&inputs, &actual, end);
        require(valid_eos(end), "EOS output");
        if (end < ROWS)
            require(!actual.cs[end] && !actual.py[end] && !actual.formula[end]
                    && !actual.series[end], "EOS write past end");
    }

    /* Every bit of each column, then common-mode errors in every subset
       of two or more columns. Exercise every row. */
    int64_t *columns[] = {actual.cs, actual.py, actual.series, actual.formula};
    for (size_t row = 0; row < ROWS; ++row) {
        for (int col = 0; col < 4; ++col) {
            for (int shift = 0; shift < 64; ++shift) {
                int64_t bit = shift == 63 ? INT64_MIN : INT64_C(1) << shift;
                columns[col][row] ^= bit;
                require(!valid_row(row), "surviving EOS bit flip");
                ++mutations;
                columns[col][row] ^= bit;
            }
        }
        for (int subset = 1; subset < 16; ++subset) {
            if (!(subset & (subset-1)))
                continue;
            for (int col = 0; col < 4; ++col)
                if (subset & (1 << col))
                    columns[col][row] ^= 1;
            require(!valid_row(row), "surviving common EOS mutation");
            ++mutations;
            for (int col = 0; col < 4; ++col)
                if (subset & (1 << col))
                    columns[col][row] ^= 1;
        }
    }
    require(valid_eos(ROWS), "EOS restore");
}

/* Enumerate unordered nonempty bipartitions. Each crossing mask uses the
   lexicographically indexed upper triangle of the adjacency matrix. */
static void add_cuts(struct cuts *cuts, unsigned n, uint32_t live)
{
    for (uint32_t a = live; a; a = (a-1) & live) {
        uint32_t b = live ^ a;
        if (a >= b)
            continue;
        uint32_t mask = 0, edge = 1;
        for (unsigned i = 0; i < n; ++i) {
            for (unsigned j = i+1; j < n; ++j, edge <<= 1) {
                if (((a >> i) & (b >> j) & 1) || ((a >> j) & (b >> i) & 1))
                    mask |= edge;
            }
        }
        require(cuts->total < CUTS && mask, "invalid cut");
        cuts->mask[cuts->total++] = mask;
    }
}

/* Independent reference by reachability, with no cut tables. */
static int connected(const uint32_t adj[5], unsigned n, uint32_t live)
{
    uint32_t seen = live & (0u-live);
    uint32_t previous;
    do {
        previous = seen;
        for (unsigned i = 0; i < n; ++i)
            if (seen & (1u << i))
                seen |= adj[i] & live;
    } while (seen != previous);
    return seen == live;
}

static uint32_t reference(unsigned n, uint32_t bits)
{
    uint32_t adj[5] = {0}, live = (1u << n) - 1;
    for (unsigned i = 0; i < n; ++i) {
        for (unsigned j = i+1; j < n; ++j, bits >>= 1) {
            if (bits & 1) {
                adj[i] |= 1u << j;
                adj[j] |= 1u << i;
            }
        }
    }
    if (!connected(adj, n, live))
        return 0;
    for (unsigned i = 0; i < n; ++i)
        if (!connected(adj, n, live ^ (1u << i)))
            return 1;
    return 2;
}

static void make_graphs(struct graphs *batch, unsigned n)
{
    require(n == 4 || n == 5, "graph order");
    uint32_t all = (1u << n) - 1;
    add_cuts(&batch->cuts, n, all);
    batch->cuts.intact = batch->cuts.total;
    for (unsigned i = 0; i < n; ++i)
        add_cuts(&batch->cuts, n, all ^ (1u << i));
    require(batch->cuts.intact == (n == 4 ? 7u : 15u) &&
            batch->cuts.total == (n == 4 ? 19u : 50u), "cut counts");
    batch->count = 1u << (n*(n-1)/2);
    size_t count[3] = {0};
    for (size_t i = 0; i < batch->count; ++i) {
        batch->bits[i] = (uint32_t)i;
        batch->expected[i] = reference(n, (uint32_t)i);
        ++count[batch->expected[i]];
    }
    require(count[1] + count[2] == (n == 4 ? 38u : 728u) &&
            count[2] == (n == 4 ? 10u : 238u), "graph counts");
}

static int valid_masks(const struct graphs *batch)
{
    if (batch->count != 64 && batch->count != GRAPHS)
        return 0;
    for (size_t i = 0; i < batch->count; ++i)
        if (batch->bits[i] >= batch->count)
            return 0;
    return 1;
}

static int valid_graphs(const struct graphs *batch, size_t start, size_t count)
{
    return memcmp(batch->actual + start, batch->expected + start,
                  count * sizeof(uint32_t)) == 0;
}

static void verify_graphs(const struct engine *engine, struct graphs *batch)
{
    require(valid_masks(batch), "graph domain");
    size_t count = batch->count;
    batch->bits[0] = (uint32_t)count;
    require(!valid_masks(batch), "surviving graph domain mutation");
    ++mutations;
    batch->bits[0] = 0;
    require(valid_masks(batch), "graph domain restore");
    for (size_t end = count - 15; end <= count; ++end) {
        memset(batch->actual, 0xff, sizeof batch->actual);
        engine->classify(&batch->cuts, batch->bits, batch->actual, end);
        require(valid_graphs(batch, 0, end), "graph classes");
        if (end < count)
            require(batch->actual[end] == UINT32_MAX, "graph write past end");
    }
    for (size_t i = 0; i < count; ++i) {
        for (int shift = 0; shift < 32; ++shift) {
            batch->actual[i] ^= UINT32_C(1) << shift;
            require(!valid_graphs(batch, i, 1), "surviving graph bit flip");
            ++mutations;
            batch->actual[i] ^= UINT32_C(1) << shift;
        }
    }
    /* Swap empty and complete graphs. Totals alone would miss this error. */
    batch->actual[0] = 2;
    batch->actual[count-1] = 0;
    require(!valid_graphs(batch, 0, count), "surviving graph swap");
    ++mutations;
    /* Break one cut in each stage of the classification itself. */
    for (int stage = 0; stage < 2; ++stage) {
        struct cuts bad = batch->cuts;
        memcpy(batch->actual, batch->expected, count * sizeof(uint32_t));
        bad.mask[stage ? bad.intact : 0] = 1;
        engine->classify(&bad, batch->bits, batch->actual, count);
        require(!valid_graphs(batch, 0, count), "surviving cut mutation");
        ++mutations;
    }
    engine->classify(&batch->cuts, batch->bits, batch->actual, count);
    require(valid_graphs(batch, 0, count), "graph restore");
}

static int64_t now_ns(void)
{
    struct timespec stamp;
    require(clock_gettime(CLOCK_MONOTONIC, &stamp) == 0, "clock");
    return stamp.tv_sec * INT64_C(1000000000) + stamp.tv_nsec;
}

static double measure(const struct engine *engine, int graph)
{
    enum { SAMPLES = 7, REPEATS = 500 };
    require(valid_inputs() && valid_masks(graphs) && valid_masks(graphs+1),
            "benchmark domain");
    int64_t ns[SAMPLES];
    size_t count = graph ? graphs[0].count + graphs[1].count : ROWS;
    for (size_t j = 0; j < SAMPLES; ++j) {
        int64_t start = now_ns();
        for (int k = 0; k < REPEATS; ++k) {
            if (graph) {
                for (int i = 0; i < 2; ++i) {
                    struct graphs *b = graphs+i;
                    engine->classify(&b->cuts, b->bits, b->actual, b->count);
                }
            } else {
                engine->eos(&inputs, &actual, ROWS);
            }
        }
        int64_t elapsed = now_ns() - start;
        require(elapsed > 0, "clock resolution");
        size_t pos = j;
        while (pos && ns[pos-1] > elapsed) {
            ns[pos] = ns[pos-1];
            --pos;
        }
        ns[pos] = elapsed;
        require(valid_eos(ROWS) && valid_graphs(graphs, 0, graphs[0].count)
                && valid_graphs(graphs+1, 0, graphs[1].count), "benchmark outputs");
    }
    return (double)ns[SAMPLES/2] / (REPEATS * count);
}

static void benchmark(const struct engine *list, size_t engines)
{
    for (int graph = 0; graph < 2; ++graph) {
        double baseline = 0;
        for (size_t j = 0; j < engines; ++j) {
            double cost = measure(list+j, graph);
            if (j == 0)
                baseline = cost;
            printf("%s %-7s %7.3f ns/row  %5.2fx\n",
                   graph ? "graphs" : "eos   ", list[j].name, cost, baseline / cost);
        }
    }
}

int main(int argc, char **argv)
{
    int dump = argc == 2 && !strcmp(argv[1], "--dump");
    int eos = argc == 2 && !strcmp(argv[1], "--dump-eos");
    int bench = argc == 2 && !strcmp(argv[1], "--bench");
    if (argc != 1 && !dump && !eos && !bench) {
        fprintf(stderr, "usage: %s [--dump|--dump-eos|--bench]\n", argv[0]);
        return EXIT_FAILURE;
    }
    make_inputs();
    make_graphs(graphs, 4);
    make_graphs(graphs+1, 5);
    struct engine list[3];
    size_t count = available(list);
    for (size_t i = 0; i < count; ++i) {
        verify_eos(list+i);
        verify_graphs(list+i, graphs);
        verify_graphs(list+i, graphs+1);
        if (!dump && !eos)
            printf("native %s: %d EOS, 1088 graphs, 0 differing bits\n", list[i].name, ROWS);
    }
    /* Pin coverage independently of the control flow in the mutation loops. */
    require(mutations == count * (6 + ROWS*(4*64 + 11) + 1088*32 + 2*4),
            "mutation coverage");
    /* The highest supported backend ran last. Export its verified outputs. */
    if (dump) {
        for (unsigned n = 4; n <= 5; ++n)
            for (size_t i = 0; i < graphs[n-4].count; ++i)
                printf("%u %zu %" PRIu32 "\n", n, i, graphs[n-4].actual[i]);
    } else if (eos) {
        for (size_t i = 0; i < ROWS; ++i)
            printf("%" PRId64 " %" PRId64 " %" PRId64 " %" PRId64
                   " %" PRId64 " %" PRId64 " %" PRId64 "\n",
                   inputs.p[i], inputs.q[i], inputs.n[i], actual.cs[i], actual.py[i],
                   actual.series[i], actual.formula[i]);
    } else {
        printf("native PASS dispatch=%s c4/b4=38/10 c5/b5=728/238 mutations=%zu\n",
               list[count-1].name, mutations);
        if (bench)
            benchmark(list, count);
    }
    return EXIT_SUCCESS;
}
