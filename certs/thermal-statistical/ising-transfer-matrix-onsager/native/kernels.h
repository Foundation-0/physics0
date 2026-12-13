#ifndef ISING_KERNELS_H
#define ISING_KERNELS_H

#include <stdint.h>
#include <stddef.h>

/* All calls have a positive multiple of eight lanes. */
enum { BLOCK = 512, N_MAX = 16, P_MAX = 31 };
enum { OPEN_Z, OPEN_PAIR, PARTITION, CORRELATION, DUAL, RESIDUAL, CHANNELS };

typedef struct {
    int64_t field[CHANNELS][BLOCK];
} results;

typedef struct {
    size_t count;
    int64_t p[BLOCK], q[BLOCK];
} couplings;

typedef struct {
    const char *name;
    void (*spins)(int width, const int64_t *bits, results *out);
    void (*loops)(int width, const int64_t *horizontal, int seam, results *out);
    void (*algebra)(const couplings *x, int n, int r, results *out);
} engine;

size_t available(const engine **list);

#endif
