#ifndef RADIATIVE_ENGINE_H
#define RADIATIVE_ENGINE_H

#include <stdint.h>

/* Internal batch layout. The driver validates the bounded inputs before use. */
enum { LANES = 1027, CELLS = 6, MIN_N = 3, MAX_N = 8 };

/* A row stride divisible by 64 bytes leaves room for canaries past the three-lane tail. */
typedef int64_t Batch[(LANES + 7) / 8 * 8];

typedef struct {
    Batch m, incident, t[CELLS], source[CELLS];
} Slab;

typedef struct {
    Batch dd[CELLS], dden[CELLS], step[CELLS], sden[CELLS], negative[CELLS];
} Faces;

typedef struct {
    Batch area[MAX_N], r[MAX_N], eb[MAX_N], j[MAX_N], g[MAX_N][MAX_N];
} Box;

typedef struct {
    Batch residual[MAX_N], q[MAX_N], net;
} Balance;

typedef struct {
    const char *name;
    void (*sweep)(const Slab *, Faces *);
    void (*balance)(const Box *, Balance *, int);
} Engine;

/* Return supported implementations in increasing order of preference. */
int dispatch(Engine engines[3]);

#endif
