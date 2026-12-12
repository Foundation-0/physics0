#ifndef MAXWELL_YEE_H
#define MAXWELL_YEE_H

#include <stddef.h>
#include <stdint.h>

enum yee_isa { YEE_SCALAR = 1, YEE_AVX2 = 2, YEE_AVX512F = 4 };
enum yee_status { YEE_OK, YEE_INVALID, YEE_UNSUPPORTED, YEE_NUMERIC };

/* A mask of the individual paths present in this build and usable at runtime. */
unsigned yee_supported(void);

/*
 * Select exactly one path. All planes have nx * ny consecutive entries with
 * x varying fastest. Writable buffers must be disjoint from all other buffers.
 * The lattice is periodic with unit mesh, unit wave speed and time step 1/2.
 * A numeric failure means a half-integral or out-of-range update. Discard
 * all three working planes after this error. Other errors leave them intact.
 */
int yee_run(unsigned isa, size_t nx, size_t ny, size_t steps,
            int32_t *hx, int32_t *hy, int32_t *ez);

/* Forward divergence per cell in the same fixed-point scale as the input. */
int yee_div(unsigned isa, size_t nx, size_t ny,
            const int32_t *hx, const int32_t *hy, int64_t *out);

#endif
