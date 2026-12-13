#ifndef PLASMA_H
#define PLASMA_H

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

/* Keep successive columns at different cache offsets. */
enum { CAP = 4109 };
typedef struct {
    int64_t alpha;
    int64_t phi[CAP], rhs[CAP];
} Ring;

enum { B, K2, T, C2, W, H, U, INPUTS };
enum { BG, EM, GAP, CUT, UH, SUM, PRODUCT, DISC, LOWER, POLY, OUTPUTS };
typedef struct { int64_t v[INPUTS][CAP]; } Waves;
typedef struct { int64_t v[OUTPUTS][CAP]; } Results;

/* Validate each batch once, before calling any kernel on that batch. */
bool ring_valid(size_t n, const Ring *r);
bool waves_valid(size_t n, const Waves *x);

typedef struct {
    const char *name;
    int64_t (*stencil)(size_t n, const Ring *r, int64_t *residual);
    void (*waves)(size_t n, const Waves *x, Results *out);
} Engine;

/* Ordered by preference, with the fastest supported ISA last. */
size_t detect(Engine engines[3]);

#endif
