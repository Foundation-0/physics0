#ifndef MAXWELL_VERIFY_H
#define MAXWELL_VERIFY_H

#include <stdint.h>
#include <stddef.h>

/* Verify a whole periodic step and its reported divergence. Each array has
 * nx * ny entries. Return 0 on success, 1 on bad input, 2 on a discrepancy. */
int verify_step(size_t nx, size_t ny,
                const int32_t *x0, const int32_t *y0, const int32_t *e0,
                const int32_t *x1, const int32_t *y1, const int32_t *e1,
                const int64_t *div);

#endif
