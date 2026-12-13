#ifndef ENGINE_H
#define ENGINE_H

#include <stddef.h>
#include <stdint.h>

enum { TERMS = 8, FIELDS = 2 * TERMS };

/* Each column contains n signed 64-bit lanes. A zero term count selects
   (a,m,b,n,c,p); otherwise columns alternate left and right dot factors. */
typedef struct {
    size_t n, capacity;
    int terms, wide;
    int64_t *col[FIELDS];
    int64_t *expected, *reference, *out;
} Batch;

typedef struct {
    const char *name;
    void (*run)(const Batch *batch, int64_t *dst);
} Engine;

size_t dispatch(Engine engines[3]);

#endif
