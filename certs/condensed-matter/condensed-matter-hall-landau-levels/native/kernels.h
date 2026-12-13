#ifndef HALL_KERNELS_H
#define HALL_KERNELS_H

#include <stddef.h>
#include <stdint.h>

enum { P, Q, R, S, T, MIRROR };
enum { U, V, H, X, Y, D };
enum { COLUMNS = 6, MAX_ENGINES = 3 };

typedef struct {
    int64_t *col[COLUMNS];
} Table;

/* The loader bounds all multiplicands to +/- 10^6. D may use 41 bits.
   Each kernel writes one full-width accept mask per row. */
typedef void (*Kernel)(const Table *, size_t, uint64_t *);

typedef struct {
    const char *name;
    Kernel gaps;
    Kernel hall;
} Engine;

size_t detect_engines(Engine engines[MAX_ENGINES]);

#endif
