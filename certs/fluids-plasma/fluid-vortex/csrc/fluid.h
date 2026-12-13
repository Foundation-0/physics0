#ifndef FV_FLUID_H
#define FV_FLUID_H

#include <stddef.h>
#include <stdint.h>

enum fv_isa {
    FV_AUTO = -1,
    FV_SCALAR = 0,
    FV_AVX2 = 1,
    FV_AVX512F = 2
};

enum fv_status {
    FV_OK = 0,
    FV_INVALID = 1,
    FV_UNSUPPORTED = 2,
    FV_COLLISION = 3,
    FV_MISMATCH = 4
};

#define FV_COORD_MAX INT32_C(1073741823)

/* Returns one for an available implementation and zero otherwise.
 * FV_AUTO selects the widest available implementation. */
int fv_supported(int isa);

/* All other calls return an fv_status. Arrays must have the indicated
 * lengths. Write buffers must be disjoint from each other and all inputs.
 * On error discard every write buffer. Lengths must be in 1..INT32_MAX
 * and each array must fit in a size_t byte count. */

/* Periodic unit MAC mesh, w*h entries per array, row-major.
 * u and v live on the left and bottom faces. At index (x,y) we return
 * divergence at the cell center and CCW unit-loop circulation (curl)
 * around its lower left vertex. */
int fv_grid(int isa, size_t w, size_t h, const int32_t *u, const int32_t *v,
            int64_t *div, int64_t *curl);
int fv_verify_grid(size_t w, size_t h, const int32_t *u, const int32_t *v,
                   const int64_t *div, const int64_t *curl);

/* Direct boundary integral of a rectangular union of dual cells.
 * First curl index (x,y) must be in the mesh. Positive lengths nx,ny
 * may wrap once and cannot exceed w,h respectively. */
int fv_stokes(size_t w, size_t h, const int32_t *u, const int32_t *v,
              size_t x, size_t y, size_t nx, size_t ny, int64_t *boundary);

/* One target and n sources, n entries per array. Coordinates have
 * magnitude <= FV_COORD_MAX. Strengths use the full int32_t range.
 * For displacement (dx,dy) from source to target the exact velocity in
 * units suppressing 1/(2*pi) has numerators (-gamma*dy,gamma*dx)
 * with common denominator dx*dx+dy*dy, unreduced. Omit self-pairs. */
int fv_pairs(int isa, size_t n, int32_t tx, int32_t ty,
             const int32_t *x, const int32_t *y, const int32_t *gamma,
             int64_t *num_x, int64_t *num_y, int64_t *den);
int fv_verify_pairs(size_t n, int32_t tx, int32_t ty,
                    const int32_t *x, const int32_t *y, const int32_t *gamma,
                    const int64_t *num_x, const int64_t *num_y, const int64_t *den);

#endif
