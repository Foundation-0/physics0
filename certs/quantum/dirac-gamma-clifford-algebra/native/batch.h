#ifndef BATCH_H
#define BATCH_H

#include <stdint.h>

enum { DIM = 4, LANES = 8 };

typedef struct {
    _Alignas(64) int64_t re[LANES], im[LANES];
} Entry;

typedef struct {
    Entry at[DIM][DIM];
} Batch;

_Static_assert(sizeof(Batch) == 2 * DIM * DIM * LANES * sizeof(int64_t),
               "bitwise comparisons require packed batches");

typedef void (*Multiply)(const Batch *, const Batch *, Batch *);

typedef struct {
    const char *name;
    Multiply mul;
} Engine;

enum { MAX_ENGINES = 3 };

/* The output of a product must be distinct from both inputs. */
void scalar(const Batch *a, const Batch *b, Batch *out);
int available(Engine engines[MAX_ENGINES]);

#endif
