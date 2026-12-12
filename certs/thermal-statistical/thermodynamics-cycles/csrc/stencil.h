#ifndef THERMOCERT_STENCIL_H
#define THERMOCERT_STENCIL_H

#include <stdint.h>

enum tc_isa { TC_SCALAR, TC_AVX2, TC_AVX512F };
enum tc_status {
    TC_OK = 0,
    TC_ARGUMENT = -1,
    TC_UNSUPPORTED = -2,
    TC_RANGE = -3,
    TC_DRIFT = -4,
    TC_ENTROPY = -5,
    TC_MISMATCH = -6
};

enum { TC_MAX_CELLS = 4194304, TC_LIMIT = 1048575 };

/* Return 1 if a path is compiled in and usable, otherwise 0. */
int tc_supported(int isa);

/*
 * All grids are contiguous, row-major w by h arrays. Both dimensions must
 * be positive, w*h <= TC_MAX_CELLS and abs(u)+abs(v) <= TC_LIMIT per cell.
 * Supply valid aligned buffers of the indicated types and lengths.
 * Every writable buffer must be disjoint from all other arguments.
 * On a nonzero return from tc_step the two outputs are unchanged.
 */
int tc_step(int isa, int w, int h, const int32_t *u, const int32_t *v,
            int32_t *out_u, int32_t *out_v);

/*
 * The global audit writes the changes in sum(u), sum(v), -sum(u^2+v^2)
 * to delta[0..2] if arguments and values are in range. It accepts any
 * conservative transition with nondecreasing quadratic entropy.
 */
int tc_verify(int w, int h, const int32_t *u, const int32_t *v,
              const int32_t *out_u, const int32_t *out_v, int64_t delta[3]);

/* As above, also checking the two local flux balances at every cell. */
int tc_check_step(int w, int h, const int32_t *u, const int32_t *v,
                  const int32_t *out_u, const int32_t *out_v, int64_t delta[3]);

#endif
