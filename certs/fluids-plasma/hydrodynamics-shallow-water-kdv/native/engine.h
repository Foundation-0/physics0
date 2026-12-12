#ifndef ENGINE_H
#define ENGINE_H

#include <stddef.h>
#include <stdint.h>

/* The padded stride leaves space to check for writes past the active lanes. */
enum { ROWS = 65539, STRIDE = ROWS + 61 };
enum { H1, H2, Q, G, K1, K2, V, VX, VXX, VXXX, VXXXX, VT, VTX, INPUTS };
enum { BELANGER, SUPER, SUB, CUBE, HEAD,
       NUM, DEN, AMP1, SPEED1, AMP2, SPEED2, KDV, MIURA, OUTPUTS };
typedef struct { int64_t x[INPUTS][STRIDE]; } Inputs;
typedef struct { int64_t y[OUTPUTS][STRIDE]; } Results;

/* Internal kernels require validated inputs and 0 <= begin <= end <= ROWS. */
typedef void (*Kernel)(const Inputs *, Results *, size_t begin, size_t end);
typedef struct {
    const char *name;
    Kernel jump;
    Kernel wave;
} Engine;

size_t available_engines(Engine engines[3]);

#endif
