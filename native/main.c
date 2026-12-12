#include "engine.h"
#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

/* The scalar and SIMD kernels receive identical synthetic, bounded batches.
 * These references use independent constructions for both families. */
static Column reactions[REACTION_FIELDS], chains[CHAIN_FIELDS];
static Column expected_r[REACTION_RESULTS], expected_c[CHAIN_RESULTS];
static Column output[REACTION_RESULTS], baseline[REACTION_RESULTS];
_Static_assert(REACTION_RESULTS >= (int)CHAIN_RESULTS, "output capacity");

typedef struct {
    const char *name;
    Column *src, *expected;
    int fields, results;
} Batch;

static const Batch batches[TASKS] = {
    {"reaction", reactions, expected_r, REACTION_FIELDS, REACTION_RESULTS},
    {"bateman", chains, expected_c, CHAIN_FIELDS, CHAIN_RESULTS}
};

static void require(int condition, const char *message)
{
    if (!condition) {
        fprintf(stderr, "native failure: %s\n", message);
        exit(EXIT_FAILURE);
    }
}

static int64_t sample(uint32_t bound)
{
    static uint32_t state = 17413;
    state ^= state << 13;
    state ^= state >> 17;
    state ^= state << 5;
    return state % bound;
}

static void make_reaction(size_t i)
{
    int64_t baryons = 4 + sample(61), charge = sample(baryons+1);
    int64_t deficit = 0;
    for (int j = 0; j < 4; j += 2) {
        int64_t first = 1 + sample(baryons-1), second = baryons-first;
        int64_t low = charge > second ? charge-second : 0;
        int64_t high = charge < first ? charge : first;
        int64_t z = low + sample(high-low+1);
        for (int k = j; k <= j+1; ++k) {
            int64_t a = k == j ? first : second;
            int64_t protons = k == j ? z : charge-z;
            int64_t binding = a * (j == 0 ? 601+sample(400) : 100+sample(500));
            int64_t mass = 999992*protons + 1000003*(a-protons) - binding;
            require(0 <= protons && protons <= a && 0 < mass && mass < 70000000,
                    "reaction domain");
            reactions[A+k].row[i] = a;
            reactions[Z+k].row[i] = protons;
            reactions[MASS+k].row[i] = mass;
            reactions[BIND+k].row[i] = binding;
            deficit += j == 0 ? binding : -binding;
        }
    }

    /* Denominator 2 m_X for both thresholds. Derive NR from the CM loss
     * and the invariant threshold from the sum of all four masses. */
    int64_t sum = 0;
    for (int k = 0; k < 4; ++k)
        sum += reactions[MASS+k].row[i];
    int64_t loss = deficit * reactions[MASS].row[i];
    int64_t nr = 2 * (loss + deficit * reactions[MASS+1].row[i]);
    int64_t rel = deficit * sum;
    require(deficit > 0 && nr < rel, "reference thresholds");
    expected_r[DELTA_A].row[i] = expected_r[DELTA_Z].row[i] = 0;
    expected_r[BIND_Q].row[i] = expected_r[MASS_Q].row[i] = reactions[Q].row[i] = -deficit;
    expected_r[NR_NUM].row[i] = reactions[NR].row[i] = nr;
    expected_r[REL_NUM].row[i] = reactions[REL].row[i] = rel;
    expected_r[LOSS_NUM].row[i] = loss;
    expected_r[REACTION_OK].row[i] = 1;
}

static void make_chain(size_t i)
{
    static const int rates[6][4] = {
        {1,2,3,0}, {1,3,2,0}, {2,1,3,0}, {2,3,1,0}, {3,1,2,0}, {3,2,1,0}
    };
    const int *rate = rates[i%6];
    int64_t d = i%17 ? 2+sample(999) : 1000;
    int64_t p = i%17 ? 1+sample(d-1) : d;
    int64_t w = i%17 ? 1+sample(100) : 100;
    for (int j = 0; j < 3; ++j)
        chains[RATE1+j].row[i] = rate[j];
    chains[P].row[i] = p;
    chains[D].row[i] = d;
    chains[W].row[i] = w;

    /* Evaluate every pole separately, including the terminal zero pole.
     * With N0=2wd^3, each residue times its power is integral. */
    int64_t total = 0, product = 1;
    for (int k = 0; k < 4; ++k) {
        int64_t population = 0;
        for (int j = 0; j <= k; ++j) {
            int64_t num = 2*w*product, den = 1;
            for (int e = 0; e < 3; ++e)
                num *= e < rate[j] ? p : d;
            for (int l = 0; l <= k; ++l)
                if (l != j)
                    den *= rate[l] - rate[j];
            require(den != 0 && num % den == 0, "nonintegral residue");
            population += num / den;
        }
        require(population >= 0, "negative reference population");
        expected_c[POP1+k].row[i] = chains[N1+k].row[i] = population;
        total += population;
        product *= rate[k];
    }
    require(total == 2*w*d*d*d, "reference chain total");
    expected_c[TOTAL].row[i] = chains[INITIAL].row[i] = total;
    expected_c[CHAIN_OK].row[i] = 1;
}

static uint64_t differences(const Column *expected, int results, size_t n)
{
    uint64_t bits = 0;
    for (int j = 0; j < results; ++j)
        for (size_t i = 0; i < n; ++i)
            bits |= (uint64_t)expected[j].row[i] ^ (uint64_t)output[j].row[i];
    return bits;
}

static void verify(Kernel *run, const Batch *batch)
{
    /* Check every tail width, including an empty batch and boundary canary. */
    for (size_t n = 0; n <= 16; ++n) {
        for (int j = 0; j < batch->results; ++j)
            for (size_t i = 0; i < 24; ++i)
                output[j].row[i] = INT64_MIN;
        run(batch->src, output, n);
        require(!differences(batch->expected, batch->results, n), "tail mismatch");
        for (int j = 0; j < batch->results; ++j)
            for (size_t i = n; i < 24; ++i)
                require(output[j].row[i] == INT64_MIN, "tail overwrite");
    }
    run(batch->src, output, CAPACITY);
    require(!differences(batch->expected, batch->results, CAPACITY), "oracle mismatch");
}

enum { PROBE = 15 };

static void reject_one(Kernel *run, Kernel *scalar, const Batch *batch, size_t i)
{
    scalar(batch->src, baseline, PROBE);
    run(batch->src, output, PROBE);
    require(!differences(baseline, batch->results, PROBE), "mutation result bits");
    for (size_t l = 0; l < PROBE; ++l)
        require(output[batch->results-1].row[l] == (l != i), "mutation status");
}

/* Preserve the claimed identities while leaving their physical domain. */
static size_t boundaries(Kernel *run, Kernel *scalar, const Batch *batch, int task)
{
    Column *src = batch->src;
    if (task == REACTION) {
        int64_t saved[REACTION_FIELDS];
        for (int j = 0; j < REACTION_FIELDS; ++j)
            saved[j] = src[j].row[0];
        for (int64_t q = 0; q <= 1; ++q) {
            int64_t shift = q - saved[Q];
            src[BIND+2].row[0] = saved[BIND+2] + shift;
            src[MASS+2].row[0] = saved[MASS+2] - shift;
            src[Q].row[0] = q;
            src[NR].row[0] = -2*q*(saved[MASS]+saved[MASS+1]);
            src[REL].row[0] = src[NR].row[0] + q*q;
            reject_one(run, scalar, batch, 0);
        }
        for (int j = 0; j < REACTION_FIELDS; ++j)
            src[j].row[0] = saved[j];
        /* Transfer charge between products, preserving both rest masses,
         * both binding sums and all four mass-defect equations. */
        int64_t transfer = saved[A+2] - saved[Z+2] + 1;
        src[Z+2].row[0] += transfer;
        src[Z+3].row[0] -= transfer;
        src[BIND+2].row[0] -= 11 * transfer;
        src[BIND+3].row[0] += 11 * transfer;
        reject_one(run, scalar, batch, 0);
        for (int j = 0; j < REACTION_FIELDS; ++j)
            src[j].row[0] = saved[j];
        return 3;
    }

    /* At t=0 every rate triple gives the same populations. Break the
     * permutation test once for each symmetric invariant. */
    src[RATE1].row[0] = src[RATE3].row[0] = 2;
    reject_one(run, scalar, batch, 0);
    src[RATE1].row[0] = src[RATE2].row[0] = 1;
    src[RATE3].row[0] = 6;
    reject_one(run, scalar, batch, 0);
    make_chain(0);  /* fixed boundary fixture, no sample consumption */
    src[P].row[0] = src[N1].row[0] = 0;
    src[N4].row[0] = src[INITIAL].row[0];
    reject_one(run, scalar, batch, 0);
    make_chain(0);
    int64_t d = src[D].row[0], u = 2*src[W].row[0];
    src[P].row[0] = d+1;
    src[N1].row[0] = u*(d+1)*d*d;
    src[N2].row[0] = -u*(d+1)*d;
    src[N3].row[0] = u*(d+1);
    src[N4].row[0] = -u;
    reject_one(run, scalar, batch, 0);
    make_chain(0);
    src[W].row[0] = src[INITIAL].row[0] = src[N1].row[0] = 0;
    reject_one(run, scalar, batch, 0);
    make_chain(0);
    return 5;
}

static size_t mutate(Kernel *run, Kernel *scalar, const Batch *batch, int task)
{
    size_t killed = 0;
    Column *src = batch->src;
    /* Every field in every lane, then paired changes preserving Q or total.
     * Keep the other lanes valid to expose mask leakage. */
    for (size_t i = 0; i < PROBE; ++i) {
        for (int j = 0; j <= batch->fields; ++j) {
            int paired = j == batch->fields;
            int first = paired ? (task == REACTION ? MASS : N1) : j;
            int second = task == REACTION ? MASS+2 : N2;
            int delta = task == REACTION ? 1 : -1;
            src[first].row[i] += 1;
            if (paired)
                src[second].row[i] += delta;
            reject_one(run, scalar, batch, i);
            src[first].row[i] -= 1;
            if (paired)
                src[second].row[i] -= delta;
            ++killed;
        }
    }

    /* Flip a high bit in each result column. */
    run(src, output, PROBE);
    for (int j = 0; j < batch->results; ++j) {
        output[j].row[j] ^= INT64_C(1) << 51;
        require(differences(batch->expected, batch->results, PROBE) == (UINT64_C(1) << 51),
                "lost high bit");
        output[j].row[j] ^= INT64_C(1) << 51;
        ++killed;
    }
    return killed + boundaries(run, scalar, batch, task);
}

static double benchmark(Kernel *run, const Batch *batch)
{
    enum { ROWS = 512, REPEATS = 2048, SAMPLES = 7 };
    double samples[SAMPLES];
    run(batch->src, output, ROWS);
    for (int j = 0; j < SAMPLES; ++j) {
        clock_t start = clock();
        for (int k = 0; k < REPEATS; ++k)
            run(batch->src, output, ROWS);
        clock_t end = clock();
        require(start != (clock_t)-1 && end > start, "CPU timer");
        require(!differences(batch->expected, batch->results, ROWS), "timed batch");
        double time = (double)(end-start)*1e9 / CLOCKS_PER_SEC / (ROWS*REPEATS);
        int k = j;
        while (k > 0 && samples[k-1] > time) {
            samples[k] = samples[k-1];
            --k;
        }
        samples[k] = time;
    }
    return samples[SAMPLES/2];
}

int main(int argc, char **argv)
{
    require(argc == 1 || (argc == 2 && strcmp(argv[1], "--bench") == 0),
            "expected no arguments or --bench");
    Engine engines[MAX_ENGINES];
    size_t count = available(engines);
    for (size_t i = 0; i < CAPACITY; ++i) {
        make_reaction(i);
        make_chain(i);
    }
    require(expected_c[POP1].row[0] > INT32_MAX && expected_r[REL_NUM].row[0] > INT32_MAX,
            "missing wide results");
    printf("native dispatch=%s engines=%zu rows_per_task=%d\n",
           engines[count-1].name, count, CAPACITY);
    for (size_t e = 0; e < count; ++e) {
        size_t killed = 0;
        for (int t = 0; t < TASKS; ++t) {
            Kernel *run = engines[e].run[t];
            verify(run, &batches[t]);
            killed += mutate(run, engines[0].run[t], &batches[t], t);
        }
        printf("native %s differing_bits=0 mutations_rejected=%zu\n", engines[e].name, killed);
    }
    if (argc == 2) {
        for (int t = 0; t < TASKS; ++t) {
            double scalar = 0;
            for (size_t e = 0; e < count; ++e) {
                double ns = benchmark(engines[e].run[t], &batches[t]);
                if (e == 0)
                    scalar = ns;
                printf("%s %s median_ns_per_row=%.3f speedup=%.3fx\n",
                       batches[t].name, engines[e].name, ns, scalar/ns);
            }
        }
    }
    return EXIT_SUCCESS;
}
