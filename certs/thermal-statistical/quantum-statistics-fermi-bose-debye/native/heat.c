/* Isolate the deliberately overflowing calculation from the integer engine. */
#include <fenv.h>
#include <float.h>
#include <inttypes.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

#if FLT_RADIX != 2 || FLT_MANT_DIG != 24 || FLT_MAX_EXP != 128 || FLT_MIN_EXP != -125
#error "The overflow witness needs IEEE binary32"
#endif

struct observation {
    float exponential, numerator, denominator, naive, reciprocal, shifted;
};

static struct observation measure(float x) {
    volatile float large = expf(x);
    volatile float small = expf(-x);
    volatile float a = x * x * large;
    volatile float b = (large - 1.0f) * (large - 1.0f);
    volatile float naive = a / b;
    volatile float shifted = x * x * small / ((1.0f - small) * (1.0f - small));
    return (struct observation){large, a, b, naive, small, shifted};
}

static int positive_inf(float x) {
    return isinf(x) && x > 0.0f;
}

static int valid(struct observation y) {
    return positive_inf(y.exponential) && positive_inf(y.numerator)
        && positive_inf(y.denominator) && isnan(y.naive)
        && fpclassify(y.reciprocal) == FP_SUBNORMAL && y.reciprocal > 0.0f
        && isfinite(y.shifted) && y.shifted > 0.0f && y.shifted < 1.0f;
}

static uint32_t bits(float x) {
    uint32_t word;
    memcpy(&word, &x, sizeof word);
    return word;
}

int main(void) {
    if (sizeof(float) != sizeof(uint32_t) || fegetround() != FE_TONEAREST) {
        fputs("Expected binary32 and round-to-nearest\n", stderr);
        return 1;
    }
    volatile float x = 90.0f;
    struct observation y = measure(x);
    if (!valid(y)) {
        fputs("Unexpected overflow witness. Check gradual underflow and math flags.\n", stderr);
        return 1;
    }
    struct observation fault = y;
    float *fields[] = {&fault.exponential, &fault.numerator, &fault.denominator,
                       &fault.naive, &fault.reciprocal, &fault.shifted};
    for (size_t i = 0; i < sizeof fields / sizeof *fields; ++i) {
        fault = y;
        *fields[i] = 0.0f;
        if (valid(fault)) {
            fputs("Undetected binary32 mutation\n", stderr);
            return 1;
        }
    }
    printf("%08" PRIx32 " %08" PRIx32 "\n", bits(y.reciprocal), bits(y.shifted));
    return 0;
}
