#ifndef SCATTER_ENGINE_H
#define SCATTER_ENGINE_H

#include <stddef.h>
#include <stdint.h>

enum {
    PAIRS = 15 * 6 * 5 * 11,
    TRACES = 33 * 8,
    MAX_DEGREE = 8,
    STRIDE = (PAIRS + 7) / 8 * 8
};

/* Transfer columns hold row-major complex entries, denominator, then
   real and imaginary parts of det(numerator) - denominator^2. */
enum { AR, AI, BR, BI, CR, CI, DR, DI, DEN, DEF_RE, DEF_IM, MATRIX_FIELDS };
enum { POLY, DISC, BAND, BLOCH_FIELDS };

typedef struct {
    _Alignas(64) int64_t col[MATRIX_FIELDS][STRIDE];
} Batch;

typedef struct {
    Batch left, right;
    int64_t trace[TRACES], scale[TRACES];
    unsigned degree;
} Inputs;

/* Kernels consume only the bounded fixtures in verify.c, on [begin, end).
   No alias between the read-only inputs and the output is allowed. */
typedef void (*Kernel)(const Inputs *, Batch *, size_t begin, size_t end);

typedef struct {
    const char *name;
    Kernel product;
    Kernel bloch;
} Backend;

enum { MAX_BACKENDS = 3 };
size_t available_backends(Backend backends[MAX_BACKENDS]);

#endif
