#ifndef GEODESIC_ENGINE_H
#define GEODESIC_ENGINE_H

#include <stddef.h>
#include <stdint.h>

enum { M, R, K, LN, LD, EN, ED, BN, BD, EM, OBS, ZN, ZD, H, J, INPUTS };
enum { D1, D2, L_OK, E_OK, CAPTURE, NORM, DET_OK, Z_OK, OUTPUTS };
enum { CAPACITY = 65536, MAX_ENGINES = 3 };

/* The extra cache line offsets successive columns in the cache. */
typedef struct {
    _Alignas(64) int64_t a[INPUTS][CAPACITY + 8];
} Samples;

typedef struct {
    _Alignas(64) int64_t a[OUTPUTS][CAPACITY + 8];
} Results;

typedef struct {
    const char *name;
    void (*run)(const Samples *, Results *, size_t);
} Engine;

/* Select the widest supported ISA and list the available kernels for testing.
   All inputs must first pass the range checks. */
Engine dispatch(Engine out[MAX_ENGINES], size_t *count);

#endif
