/* Deliberately lossy control experiment. No solver uses floating-point states. */
#include <float.h>
#include <inttypes.h>
#include <stdint.h>
#include <stdio.h>

#if FLT_RADIX != 2 || FLT_MANT_DIG != 24 || FLT_MAX_EXP != 128 || FLT_MIN_EXP != -125
#error "binary32 float required for the finite-precision contrast"
#endif

enum { CELLS = 64, STEPS = 1024 };

/* Exact reduction in units of the input bin's last place. */
static int64_t total(const float *u)
{
    int64_t sum = 0;
    for (int j = 0; j < CELLS; ++j)
        sum += (int64_t)(u[j] * 0x1p23f);
    return sum;
}

int main(void)
{
    volatile double exact = 1.0 + 0x1p-25;
    volatile float mach = (float)exact;
    volatile float square = mach * mach;
    if (mach != 1.0f || square - 1.0f != 0.0f)
        return 1;

    float u[CELLS];
    volatile float faces[CELLS];
    for (int j = 0; j < CELLS; ++j)
        u[j] = 1.0f + (17 * j % 31) / 32.0f;
    int64_t before = total(u);
    for (int step = 0; step < STEPS; ++step) {
        for (int j = 0; j < CELLS; ++j)
            faces[j] = u[j] * u[j] * 0.5f;
        for (int j = 0; j < CELLS; ++j) {
            volatile float diff = faces[j] - faces[(j + CELLS - 1) % CELLS];
            volatile float next = u[j] - 0.25f * diff;
            if (!(1.0f <= next && next < 2.0f))
                return 1;
            u[j] = next;
        }
    }
    int64_t drift = total(u) - before;
    printf("%" PRId64 "/8388608\n", drift);
    return drift == 0;
}
