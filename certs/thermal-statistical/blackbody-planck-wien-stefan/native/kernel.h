#ifndef RADIATION_KERNEL_H
#define RADIATION_KERNEL_H

#include <stdint.h>

enum { ROWS = 4096, SCALE = 10000000 };

/* x = p/q, lo/SCALE < exp(x) < hi/SCALE. */
typedef struct {
    int64_t p[ROWS], q[ROWS], m[ROWS], lo[ROWS], hi[ROWS];
} Spectra;

typedef struct {
    int64_t pressure[ROWS], density[ROWS], energy[ROWS], entropy[ROWS];
    int64_t volume[ROWS], temp[ROWS], volume2[ROWS], temp2[ROWS];
} States;

/* Compare the full margins and residuals as well as the decision bits. */
typedef struct {
    int64_t a[ROWS], b[ROWS], c[ROWS], d[ROWS], bits[ROWS];
} Result;

enum {
    POSITIVE = 1, ORDERED = 2, WIEN = 4, CLASSICAL = 8,
    RISING = 16, FALLING = 32,
    SANDWICH = POSITIVE | ORDERED | WIEN | CLASSICAL
};

enum {
    DENSITY = 1, ENTROPY = 2, GIBBS = 4, ADIABAT = 8,
    THERMO = DENSITY | ENTROPY | GIBBS | ADIABAT
};

typedef struct {
    const char *name;
    void (*spectrum)(const Spectra *, Result *);
    void (*gas)(const States *, Result *);
} Engine;

enum { MAX_ENGINES = 3 };
int available(Engine engines[MAX_ENGINES]);

#endif
