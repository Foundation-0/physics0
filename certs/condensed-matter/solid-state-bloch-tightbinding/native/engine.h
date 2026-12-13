#ifndef BLOCH_ENGINE_H
#define BLOCH_ENGINE_H

#include <stdint.h>

/* A lane holds one entire physical system. Each row spans independent lanes. */
enum { CELLS = 12, NX = 5, NY = 3, SITES = NX * NY, CAPACITY = 4099 };
enum kind { SSH, SQUARE, HONEYCOMB, KINDS };
enum { ENERGY, PHASE, EDGE, CHAIN_ROWS = EDGE + 2 * CELLS };
enum { ACTION = 0, ANTI = 2 * SITES, GRID_ROWS = 4 * SITES };

/* Pad each row to a whole number of cache lines, keeping adjacent lanes
   contiguous while avoiding split 64-byte loads in the main loop. */
enum { STRIDE = (CAPACITY + 7) / 8 * 8 };
typedef int64_t row[STRIDE];
typedef struct {
    row v, w, a, b, d;  /* positive integer hops and cos = a/d, sin = b/d */
    row edge[2 * CELLS]; /* all A amplitudes, then all B amplitudes */
    row h, psi[2 * SITES], gamma_psi[2 * SITES];
} batch;

typedef struct {
    row value[GRID_ROWS];
} result;

/* Only the bounded fixtures in verify.c enter these kernels. The 32-bit
   signed factors multiply to 64-bit products even on the baseline SIMD ISA. */
typedef void (*kernel)(const batch *, result *, enum kind, int begin, int end);
typedef struct {
    int id;
    const char *name;
    kernel run;
} engine;

/* Sorted by priority. The last entry is the automatic dispatch choice. */
int engines(engine enabled[3]);

#endif
