#ifndef RELATIVITY_ENGINE_H
#define RELATIVITY_ENGINE_H

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

/* Each column represents a different problem. Vectors use (t,x,y,z) order.
   A / D acts on p; the four r vectors are independent scattering input. */
/* One cache line of padding avoids a 4096-byte stride between fields. */
enum { BATCH = 512, STRIDE = BATCH + 8, MAX_KERNELS = 3 };
enum { D, A, P = A + 16, Q = P + 4, R = Q + 4, INPUTS = R + 16 };
enum { DOT, AP, INTERVAL = AP + 4, S, T, U, RULE, OUTPUTS };
enum { MATRIX_MAX = 1024, VECTOR_MAX = 250000, MOMENTUM_MAX = 250000000 };
typedef struct { int64_t f[INPUTS][STRIDE]; } Batch;
typedef struct { int64_t f[OUTPUTS][STRIDE]; } Results;
typedef struct {
    const char *name;
    void (*run)(const Batch *, Results *, size_t);
} Kernel;

/* Call in_range before dispatch. available returns scalar first, preferred last. */
bool in_range(const Batch *b, size_t n);
size_t available(Kernel kernels[MAX_KERNELS]);

#endif
