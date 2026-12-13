#ifndef MULTIPOLE_ENGINE_H
#define MULTIPOLE_ENGINE_H

#include <stddef.h>
#include <stdint.h>

enum {
    POINTS = 8, CASES = 8195, RATIOS = 31920, MAX_ENGINES = 3,
    XX = 0, YY, ZZ, XY, XZ, YZ, COMPONENTS
};

struct input {
    struct {
        int64_t charge[CASES], position[3][CASES];
    } point[POINTS];
    int64_t d[3][CASES];
    /* beta = p/q, sin^2(theta) = s/t, reduced power ratio = num/den. */
    int64_t p[RATIOS], q[RATIOS], s[RATIOS], t[RATIOS], num[RATIOS], den[RATIOS];
};

struct tensor {
    int64_t v[COMPONENTS][CASES];
};

struct output {
    struct tensor base, shifted, predicted;
    int64_t left[RATIOS], right[RATIOS];
};

/* Compute a half-open range. The fixture generator enforces the bounds in engine.c.
   Each SIMD lane holds one independent configuration or power ratio. */
typedef void kernel(const struct input *, struct output *, size_t, size_t);

struct engine {
    const char *name;
    kernel *moments, *power;
};

size_t available(struct engine engines[MAX_ENGINES]);

#endif
