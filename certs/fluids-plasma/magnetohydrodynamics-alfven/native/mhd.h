#ifndef MHD_H
#define MHD_H

#include <stddef.h>
#include <stdint.h>

/* Unit lattice. A row holds nx physical entries and one periodic x copy. */
typedef struct {
    size_t nx, ny, nz;
    int64_t *e[3];
} Grid;

typedef struct {
    int64_t *b[3], *div;
} Faces;

enum { M, VX, VY, VZ, BX, BY, BZ, A2, B2, COS, SIN, DEN, INPUTS };
enum { PLUS, MINUS, ENERGY2, HC, DELTA, OUTPUTS };

typedef struct {
    size_t n;
    int64_t *in[INPUTS], *out[OUTPUTS];
} Batch;

typedef struct {
    const char *name;
    void (*advance)(const Grid *, Faces *);
    void (*evaluate)(Batch *);
} Engine;

/* Available engines in increasing vector width. */
enum { MAX_ENGINES = 3 };
size_t dispatch(Engine engines[MAX_ENGINES]);

#endif
