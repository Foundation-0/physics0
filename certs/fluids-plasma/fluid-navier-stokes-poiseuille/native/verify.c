#include "engine.h"

#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

enum { BATCHES = 4 };
static Grid grid;
static GridResult expected_grid, got_grid;
static Profile profile;
static ProfileResult expected_flow, got_flow;

/* u(r) = a(N^2-r^2) in a pipe, u(y) = a y(N-y) + b y in a channel. */
typedef struct {
    int pipe;
    int64_t a, b, mu;
} Parameters;
static Parameters param[CAP];

static void fail(const Engine *e, int n, const char *message)
{
    fprintf(stderr, "FAIL %s n=%d %s\n", e->name, n, message);
    exit(EXIT_FAILURE);
}

static int64_t sample(int limit)
{
    static uint32_t state = 1;
    state = state * UINT32_C(1664525) + UINT32_C(1013904223);
    return (int64_t)(state % (2 * limit + 1)) - limit;
}

enum { GENERAL, STREAM, POTENTIAL, CHECKER };
enum { CHANNEL, PIPE, MIXED, COUETTE };

static void make_batch(void)
{
    for (int k = 0; k < CAP; ++k) {
        int64_t x = grid.sx[k] = 7 + sample(6);
        int64_t y = grid.sy[k] = 7 + sample(6);
        int64_t psi[NY][NX];
        for (int j = 0; j < NY; ++j) {
            for (int i = 0; i < NX; ++i) {
                psi[j][i] = sample(999999);
                grid.p[j][i][k] = k % 4 == CHECKER ?
                    ((i + j) % 2 ? -999999 : 999999) : sample(999999);
            }
        }
        for (int j = 0; j < NY; ++j) {
            for (int i = 0; i < NX; ++i) {
                int64_t p = grid.p[j][i][k];
                switch (k % 4) {
                case GENERAL:
                    grid.u[j][i][k] = sample(999999);
                    grid.v[j][i][k] = sample(999999);
                    break;
                case STREAM:
                    grid.u[j][i][k] = y * (psi[j][i] - psi[(j + NY - 1) % NY][i]);
                    grid.v[j][i][k] = x * (psi[j][(i + NX - 1) % NX] - psi[j][i]);
                    break;
                default:
                    grid.u[j][i][k] = x * (grid.p[j][(i + 1) % NX][k] - p);
                    grid.v[j][i][k] = y * (grid.p[(j + 1) % NY][i][k] - p);
                }
            }
        }

        int pipe = k % 4 == PIPE;
        int64_t mu = 16 + sample(15);
        int64_t a = k % 4 == COUETTE ? 0 : sample(32766);
        int64_t b = k % 4 == MIXED || k % 4 == COUETTE ? sample(32766) : 0;
        int64_t pressure = (pipe ? 4 : 2) * mu * a;
        param[k] = (Parameters){pipe, a, b, mu};
        for (int j = 0; j <= N; ++j)
            profile.u[j][k] = pipe ? a * (N-j) * (N+j) : j * (a * (N-j) + b);
        for (int j = 0; j < N; ++j) {
            profile.conductivity[j][k] = pipe ? mu * (2*j+1) : mu;
            profile.source[j][k] = pipe ? (j ? 2*j * pressure : pressure/4)
                                         : (j ? pressure : 0);
        }
    }
}

/* Scatter each face once. The local adjoint residual telescopes into
 * differences of face flux times pressure in the receiving cell. */
static void scatter_faces(int n)
{
    GridResult *r = &expected_grid;
    memset(r, 0xa5, sizeof *r);
    for (int j = 0; j < NY; ++j) {
        for (int i = 0; i < NX; ++i) {
            memset(r->div[j][i], 0, n * sizeof(int64_t));
            memset(r->curl[j][i], 0, n * sizeof(int64_t));
            memset(r->adjoint[j][i], 0, n * sizeof(int64_t));
        }
    }
    for (int k = 0; k < n; ++k) {
        int64_t x = grid.sx[k], y = grid.sy[k];
        for (int j = 0; j < NY; ++j) {
            int north = j == NY-1 ? 0 : j+1, south = j ? j-1 : NY-1;
            for (int i = 0; i < NX; ++i) {
                int east = i == NX-1 ? 0 : i+1, west = i ? i-1 : NX-1;
                int64_t u = grid.u[j][i][k], v = grid.v[j][i][k];
                r->div[j][i][k] += x*u + y*v;
                r->div[j][east][k] -= x*u;
                r->div[north][i][k] -= y*v;
                r->curl[j][i][k] += y*u - x*v;
                r->curl[j][west][k] += x*v;
                r->curl[south][i][k] -= y*u;
                int64_t px = grid.p[j][east][k] * x*u;
                int64_t py = grid.p[north][i][k] * y*v;
                r->adjoint[j][i][k] += px + py;
                r->adjoint[j][east][k] -= px;
                r->adjoint[north][i][k] -= py;
            }
        }
    }
}

/* Evaluate the polynomial's slope at the midpoint of each edge. */
static void exact_profiles(int n)
{
    ProfileResult *r = &expected_flow;
    memset(r, 0xa5, sizeof *r);
    for (int k = 0; k < n; ++k) {
        Parameters q = param[k];
        for (int j = 0; j < N; ++j) {
            int m = 2*j+1;
            int64_t slope = q.pipe ? -q.a * m : q.a * (N-m) + q.b;
            int64_t value = q.pipe ? q.a * (N*N - j*j) : (N*q.a + q.b)*j - q.a*j*j;
            int64_t force = q.mu * q.a * (q.pipe ? (j ? 8*j : 1) : (j ? 2 : 0));
            r->flux[j][k] = q.mu * slope * (q.pipe ? m : 1);
            r->momentum[j][k] = j || q.pipe ? 0 : q.mu * (q.a * (N-1) + q.b);
            r->loss[j][k] = q.mu * slope * slope * (q.pipe ? m : 1);
            r->work[j][k] = force * value;
        }
    }
}

static int grid_matches(void)
{
    return memcmp(&got_grid, &expected_grid, sizeof got_grid) == 0;
}

static int flow_matches(void)
{
    return memcmp(&got_flow, &expected_flow, sizeof got_flow) == 0;
}

static void check_laws(const Engine *e, int n)
{
    for (int k = 0; k < n; ++k) {
        int64_t adj = 0, div = 0, curl = 0;
        for (int j = 0; j < NY; ++j) {
            for (int i = 0; i < NX; ++i) {
                int64_t d = got_grid.div[j][i][k], c = got_grid.curl[j][i][k];
                if ((k % 4 == STREAM && d != 0) ||
                    (k % 4 >= POTENTIAL && c != 0) ||
                    (k % 4 == CHECKER && grid.p[j][i][k] * d >= 0))
                    fail(e, n, "MAC differential identity");
                adj += got_grid.adjoint[j][i][k];
                div += d;
                curl += c;
            }
        }
        if (adj || div || curl)
            fail(e, n, "periodic flux, circulation or adjoint sum");

        int64_t force = 0, loss = 0, work = 0;
        for (int j = 0; j < N; ++j) {
            force += profile.source[j][k];
            loss += got_flow.loss[j][k];
            work += got_flow.work[j][k];
        }
        int64_t top = got_flow.flux[N-1][k];
        if (force + top != got_flow.momentum[0][k])
            fail(e, n, "shear balance");
        if (work + top * profile.u[N][k] != loss)
            fail(e, n, "mechanical energy");
    }
}

/* Compare to the unmodified reference after each single-bit change. */
static int inject_faults(const Engine *e, int n, int k)
{
    int count = 0;
    int64_t *outputs[] = {
        &got_grid.div[1][2][k], &got_grid.curl[1][2][k], &got_grid.adjoint[1][2][k],
        &got_flow.flux[3][k], &got_flow.momentum[3][k],
        &got_flow.loss[3][k], &got_flow.work[3][k]
    };
    for (size_t i = 0; i < sizeof outputs / sizeof *outputs; ++i) {
        for (int bit = 0; bit <= 40; bit += 40) {
            *outputs[i] ^= INT64_C(1) << bit;
            if (grid_matches() && flow_matches())
                fail(e, n, "undetected output corruption");
            *outputs[i] ^= INT64_C(1) << bit;
            ++count;
        }
    }

    int64_t *faces[] = {
        &grid.u[1][2][k], &grid.v[1][2][k], &grid.p[1][2][k], &grid.sx[k], &grid.sy[k]
    };
    for (size_t i = 0; i < sizeof faces / sizeof *faces; ++i) {
        *faces[i] ^= 1;
        e->mac(&grid, &got_grid, n);
        if (grid_matches())
            fail(e, n, "undetected MAC input corruption");
        *faces[i] ^= 1;
        ++count;
    }
    e->mac(&grid, &got_grid, n);

    int64_t *terms[] = {
        &profile.u[3][k], &profile.conductivity[3][k], &profile.source[3][k]
    };
    for (size_t i = 0; i < sizeof terms / sizeof *terms; ++i) {
        int64_t before = *terms[i];
        *terms[i] ^= 1;
        e->flow(&profile, &got_flow, n);
        if (flow_matches())
            fail(e, n, "undetected profile input corruption");
        if (i == 0) {
            /* A bad velocity must excite exactly the three adjacent equations. */
            int64_t delta = profile.u[3][k] - before;
            int64_t left = delta * profile.conductivity[2][k];
            int64_t right = delta * profile.conductivity[3][k];
            for (int j = 1; j < N; ++j) {
                int64_t response = j == 2 ? left : j == 3 ? -left-right : j == 4 ? right : 0;
                if (got_flow.momentum[j][k] != response)
                    fail(e, n, "wrong momentum defect");
            }
            int64_t balance = -got_flow.flux[N-1][k] * profile.u[N][k];
            for (int j = 0; j < N; ++j)
                balance += got_flow.loss[j][k] - got_flow.work[j][k];
            if (balance != delta * (left + right + profile.source[3][k]))
                fail(e, n, "wrong energy defect");
        }
        *terms[i] ^= 1;
        ++count;
    }
    e->flow(&profile, &got_flow, n);
    if (!grid_matches() || !flow_matches())
        fail(e, n, "corruption recovery");
    return count;
}

static void verify(const Engine *engines, int count)
{
    int mutations = 0;
    for (int batch = 0; batch < BATCHES; ++batch) {
        make_batch();
        for (int n = 1; n <= CAP; ++n) {
            scatter_faces(n);
            exact_profiles(n);
            for (int i = 0; i < count; ++i) {
                const Engine *e = &engines[i];
                memset(&got_grid, 0xa5, sizeof got_grid);
                memset(&got_flow, 0xa5, sizeof got_flow);
                e->mac(&grid, &got_grid, n);
                e->flow(&profile, &got_flow, n);
                if (!grid_matches())
                    fail(e, n, "MAC scatter comparison or tail overwrite");
                if (!flow_matches())
                    fail(e, n, "polynomial comparison or tail overwrite");
                check_laws(e, n);
                if (batch == BATCHES - 1 && n == CAP - 1) {
                    for (int k = 0; k < 4; ++k) {
                        mutations += inject_faults(e, n, k);
                        mutations += inject_faults(e, n, n-4+k);
                    }
                }
            }
        }
    }
    int lanes = BATCHES * CAP * (CAP + 1) / 2;
    printf("native PASS engines=");
    for (int i = 0; i < count; ++i)
        printf("%s%s", i ? "," : "", engines[i].name);
    printf(" selected=%s per_engine_mac_cells=%d per_engine_profile_nodes=%d"
           " differing_bits=0 mutations_rejected=%d\n",
           engines[count-1].name, lanes * NX * NY, lanes * N, mutations);
}

static void dump(const Engine *scalar)
{
    make_batch();
    scalar->mac(&grid, &got_grid, CAP);
    scalar->flow(&profile, &got_flow, CAP);
    for (int k = 0; k < CAP; ++k)
        for (int j = 0; j < NY; ++j)
            for (int i = 0; i < NX; ++i)
                printf("g %d %d %d %" PRId64 " %" PRId64 " %" PRId64 "\n",
                       k, i, j, got_grid.div[j][i][k], got_grid.curl[j][i][k],
                       got_grid.adjoint[j][i][k]);
    for (int k = 0; k < CAP; ++k)
        for (int j = 0; j < N; ++j)
            printf("f %d %d %" PRId64 " %" PRId64 " %" PRId64 " %" PRId64 "\n",
                   k, j, got_flow.flux[j][k], got_flow.momentum[j][k],
                   got_flow.loss[j][k], got_flow.work[j][k]);
}

enum { SAMPLES = 7 };

static double median(double values[SAMPLES])
{
    for (int i = 1; i < SAMPLES; ++i) {
        double value = values[i];
        int j = i;
        while (j > 0 && values[j-1] > value) {
            values[j] = values[j-1];
            --j;
        }
        values[j] = value;
    }
    return values[SAMPLES / 2];
}

/* Every timed iteration calls a separately compiled kernel via dispatch.
 * Rotate the order between samples. Check the full batch after each sample. */
static void benchmark(const Engine *engines, int count, int flow)
{
    const int repeats = flow ? 16384 : 4096;
    const int items = CAP * (flow ? N : NX * NY);
    double times[MAX_ENGINES][SAMPLES];
    for (int s = 0; s < SAMPLES; ++s) {
        for (int step = 0; step < count; ++step) {
            int i = (step + s) % count;
            const Engine *e = &engines[i];
            clock_t start = clock();
            if (flow) {
                for (int run = 0; run < repeats; ++run)
                    e->flow(&profile, &got_flow, CAP);
            } else {
                for (int run = 0; run < repeats; ++run)
                    e->mac(&grid, &got_grid, CAP);
            }
            clock_t end = clock();
            if (start == (clock_t)-1 || end == (clock_t)-1 || end <= start)
                fail(e, CAP, "unusable process timer");
            if (!grid_matches() || !flow_matches())
                fail(e, CAP, "benchmark comparison");
            times[i][s] = 1e9 * (double)(end - start) / CLOCKS_PER_SEC / repeats / items;
        }
    }
    double baseline = 0;
    printf("bench %s median_ns_per_%s samples=%d iterations=%d",
           flow ? "flow" : "mac", flow ? "node" : "cell", SAMPLES, repeats);
    for (int i = 0; i < count; ++i) {
        double t = median(times[i]);
        if (i == 0)
            baseline = t;
        printf(" %s=%.3f(%.2fx)", engines[i].name, t, baseline/t);
    }
    putchar('\n');
}

int main(int argc, char **argv)
{
    Engine engines[MAX_ENGINES];
    int count = available_engines(engines);
    if (argc == 2 && strcmp(argv[1], "--dump") == 0) {
        dump(&engines[0]);
        return fflush(stdout) == 0 && !ferror(stdout) ? EXIT_SUCCESS : EXIT_FAILURE;
    }
    if (argc != 2 || (strcmp(argv[1], "--check") && strcmp(argv[1], "--bench"))) {
        fprintf(stderr, "usage: %s --check | --bench | --dump\n", argv[0]);
        return EXIT_FAILURE;
    }
    verify(engines, count);
    if (strcmp(argv[1], "--bench") == 0) {
        benchmark(engines, count, 0);
        benchmark(engines, count, 1);
    }
    return EXIT_SUCCESS;
}
