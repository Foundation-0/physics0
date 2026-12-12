#include "stencil.h"

#include <limits.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define CHECK(expr) do {                                                     \
    if (!(expr)) {                                                           \
        fprintf(stderr, "Native check failed at line %d (%s)\n",             \
                __LINE__, #expr);                                            \
        exit(EXIT_FAILURE);                                                  \
    }                                                                        \
} while (0)

static void edge_cases(void)
{
    int32_t u[4] = {63}, v[4] = {0}, a[4] = {0}, b[4] = {0};
    int64_t d[3];
    CHECK(tc_supported(TC_SCALAR) && !tc_supported(-1) && !tc_supported(3));
#ifdef TC_SCALAR_ONLY
    CHECK(!tc_supported(TC_AVX2) && !tc_supported(TC_AVX512F));
#endif
    CHECK(tc_step(0, 0, 1, u, v, a, b) == TC_ARGUMENT);
    CHECK(tc_step(0, INT_MAX, INT_MAX, u, v, a, b) == TC_ARGUMENT);
    CHECK(tc_step(0, 2, 1, u, NULL, a, b) == TC_ARGUMENT);
    CHECK(tc_step(0, 2, 1, u, v, u + 1, b) == TC_ARGUMENT);
    CHECK(tc_step(0, 2, 1, u, v, a, a + 1) == TC_ARGUMENT);
    CHECK(tc_verify(2, 1, u, v, a, b, NULL) == TC_ARGUMENT);
    CHECK(tc_step(3, 2, 1, u, v, a, b) == TC_UNSUPPORTED);

    /* Two parallel periodic edges. Both negative quotients truncate up. */
    CHECK(tc_step(0, 2, 1, u, v, a, b) == TC_OK);
    CHECK(a[0] == 55 && a[1] == 8 && b[0] == -4 && b[1] == 4);
    CHECK(tc_check_step(2, 1, u, v, a, b, d) == TC_OK && d[2] == 848);
    CHECK(tc_check_step(2, 1, a, b, u, v, d) == TC_ENTROPY && d[2] == -848);
    CHECK(tc_check_step(2, 1, u, v, u, v, d) == TC_MISMATCH && !d[2]);
    a[0]++;
    CHECK(tc_check_step(2, 1, u, v, a, b, d) == TC_DRIFT && d[0] == 1);
    u[0] = v[0] = INT32_MIN;
    CHECK(tc_step(0, 2, 1, u, v, a, b) == TC_RANGE);
    u[0] = -1;
    v[0] = TC_LIMIT;
    CHECK(tc_step(0, 2, 1, u, v, a, b) == TC_RANGE);
    CHECK(tc_verify(2, 1, a, b, u, v, d) == TC_RANGE);
    CHECK(a[0] == 56 && b[0] == -4);
}

static int32_t draw(int32_t bound)
{
    static uint32_t state = 0;
    state = state * 1664525u + 1013904223u;
    return (int32_t)(state % (uint32_t)(2*bound + 1)) - bound;
}

static void rollouts(void)
{
    enum { MAX_W = 67, MAX_H = 9, N = MAX_W * MAX_H };
    int32_t u[N], v[N], a[N], b[N], c[N], e[N];
    int64_t d[3];
    int steps = 0;
    for (int w = 1; w <= MAX_W; w++) {
        for (int h = 1; h <= MAX_H; h++) {
            size_t bytes = (size_t)(w*h) * sizeof(*u);
            for (int i = 0; i < w*h; i++) {
                u[i] = draw(i % 2 ? TC_LIMIT : 100);
                v[i] = draw(i % 2 ? TC_LIMIT - abs(u[i]) : 100);
            }
            for (int t = 0; t < 4; t++, steps++) {
                CHECK(tc_step(TC_SCALAR, w, h, u, v, a, b) == TC_OK);
                CHECK(tc_check_step(w, h, u, v, a, b, d) == TC_OK);
                CHECK(!d[0] && !d[1] && d[2] >= 0);
                for (int isa = TC_AVX2; isa <= TC_AVX512F; isa++) {
                    int status = tc_step(isa, w, h, u, v, c, e);
                    if (tc_supported(isa)) {
                        CHECK(status == TC_OK);
                        CHECK(!memcmp(a, c, bytes) && !memcmp(b, e, bytes));
                    } else {
                        CHECK(status == TC_UNSUPPORTED);
                    }
                }
                memcpy(u, a, bytes);
                memcpy(v, b, bytes);
            }
        }
    }
    printf("%d periodic grids, %d steps\n", MAX_W * MAX_H, steps);
}

static void full_range(void)
{
    const int n = TC_MAX_CELLS;
    const int64_t energy = (int64_t)n * TC_LIMIT * TC_LIMIT;
    int32_t *u = calloc(4, (size_t)n * sizeof(*u));
    CHECK(u != NULL);
    int32_t *v = u + n, *a = v + n, *b = a + n;
    int64_t d[3];
    for (int i = 0; i < n; i++)
        u[i] = i % 2 ? TC_LIMIT : -TC_LIMIT;
    CHECK(tc_verify(1, n, u, v, a, b, (int64_t *)u) == TC_ARGUMENT);
    CHECK(tc_verify(1, n, u, v, a, b, d) == TC_OK && d[2] == energy);
    CHECK(tc_verify(1, n, a, b, u, v, d) == TC_ENTROPY && d[2] == -energy);
    for (int isa = TC_SCALAR; isa <= TC_AVX512F; isa++) {
        if (!tc_supported(isa))
            continue;
        CHECK(tc_step(isa, n, 1, u, v, a, b) == TC_OK);
        CHECK(tc_check_step(n, 1, u, v, a, b, d) == TC_OK);
        CHECK(tc_step(isa, 1, n, u, v, a, b) == TC_OK);
        CHECK(tc_check_step(1, n, u, v, a, b, d) == TC_OK);
    }
    free(u);
}

int main(void)
{
    edge_cases();
    rollouts();
    full_range();
    puts("Native boundaries and full-range checks passed");
    return 0;
}
