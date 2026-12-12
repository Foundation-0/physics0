#ifndef QO_KERNEL_H
#define QO_KERNEL_H

#include <stddef.h>
#include <stdint.h>

enum qo_isa { QO_AUTO, QO_SCALAR, QO_AVX2, QO_AVX512F };
enum qo_status { QO_OK, QO_INVALID, QO_OVERFLOW, QO_UNSUPPORTED };
enum { QO_MAX_DEPTH = 65536 };

typedef struct { int32_t first, count, den; } qo_layer;
typedef struct { int32_t p, q; } qo_pair;
typedef struct { int32_t a, b, c, d, den; } qo_abcd;

int qo_supported(int isa);  /* Boolean, including automatic selection. */
int qo_dispatch(void);      /* Best supported concrete ISA. */

/*
 * Buffers are disjoint. Each mode occupies 'batch' consecutive int64_t
 * samples. Transform data in place and return the product of all positive
 * denominators in *scale. Multiply the input denominator by this factor
 * to interpret the output. Failure leaves data and scale unchanged.
 *
 * Both kernels reject empty batches, depths above QO_MAX_DEPTH, scale
 * overflow, and input bounds that cannot certify every intermediate in
 * [-INT64_MAX, INT64_MAX]. A zero depth performs the identity.
 *
 * A layer has count > 0 pairs starting at modes first, first+2, ... .
 * Read pairs consecutively across layers. Each applies [p q; -q p]/den
 * with p^2 + q^2 = den^2. Idle modes keep their physical amplitudes.
 * The layer list encodes rectangular or triangular schedules directly.
 */
int qo_mesh(int isa, int64_t *data, size_t modes, size_t batch,
            const qo_layer *layers, size_t depth,
            const qo_pair *pairs, size_t count, int64_t *scale);

/* Two modes, ordered (position, slope). Require ad - bc = den^2. */
int qo_cavity(int isa, int64_t *data, size_t batch,
              const qo_abcd *matrix, size_t trips, int64_t *scale);

#endif
