#ifndef KINETIC_H
#define KINETIC_H

#include <stddef.h>
#include <stdint.h>

enum { Q = 8, SCALE = 72*Q*Q, NODES = 16*15*15*12 };
enum {
    MASS, MX, MY, XX, XY, YY, EQ_NEG, EQ_ZERO,
    IN_MASS, IN_X, IN_Y, OUT_MASS, OUT_X, OUT_Y, OUT_NEG, OUT_ZERO,
    LATTICE_FIELDS
};
enum {
    GAIN_NUM, NU_NUM, NU_DEN, STABLE, GROWING, VISCOUS,
    DIFF, LOG_SIGN, H_NUM, H_LO_DEN, H_HI_DEN, BALANCED, H_NEG,
    RATE_FIELDS
};

/* Internal buffers. Only the bounded generator in verify.c supplies inputs.
   The direction index is 3*(cy+1) + (cx+1). Masks use the same bit order. */
typedef struct {
    int32_t rho[NODES], x[NODES], y[NODES], t[NODES], f[9][NODES];
} Lattice;
typedef struct { int32_t v[LATTICE_FIELDS][NODES]; } Moments;
typedef struct {
    int64_t p[NODES], q[NODES], f[4][NODES];
} Rates;
typedef struct { int64_t v[RATE_FIELDS][NODES]; } Signs;

typedef void LatticeKernel(const Lattice *, Moments *, size_t, size_t);
typedef void RateKernel(const Rates *, Signs *, size_t, size_t);

LatticeKernel scalar_lattice;
RateKernel scalar_rates;

#if (defined(__x86_64__) || defined(__i386__)) && (defined(__GNUC__) || defined(__clang__))
#define X86_SIMD 1
LatticeKernel avx2_lattice, avx512_lattice;
RateKernel avx2_rates, avx512_rates;
#endif
#endif
