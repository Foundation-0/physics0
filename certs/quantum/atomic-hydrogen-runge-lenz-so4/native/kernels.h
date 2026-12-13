#ifndef KERNELS_H
#define KERNELS_H

#include <stddef.h>
#include <stdint.h>

/* Each field is contiguous across lanes. Only validated batches enter a kernel. */
enum { RX, RY, RZ, PX, PY, PZ, RHO, MASS, COUPLING, PHASE_FIELDS };
enum { LX, LY, LZ, BX, BY, BZ, DOT, B_SQUARED, ENERGY_SIDE, LRL_FIELDS };
enum { LOW, MID, HIGH, LEVEL_FIELDS };
enum { N_AB, D_AB, N_BC, D_BC, N_AC, D_AC, RITZ_SUM, RITZ_DIRECT, RITZ_FIELDS };
enum { BATCH = 256, FIELDS = 9, MAX_ENGINES = 3 };

_Static_assert(PHASE_FIELDS <= (int)FIELDS && LRL_FIELDS <= (int)FIELDS &&
               LEVEL_FIELDS <= (int)FIELDS && RITZ_FIELDS <= (int)FIELDS,
               "Insufficient space for a table");

typedef struct {
    int64_t col[FIELDS][BATCH];
} Table;

typedef void Kernel(const Table *in, Table *out, size_t n);
typedef struct {
    const char *name;
    Kernel *lrl;
    Kernel *ritz;
} Engine;

/* Return supported engines in dispatch preference order, fastest ISA first. */
size_t available_engines(Engine engines[MAX_ENGINES]);

#endif
