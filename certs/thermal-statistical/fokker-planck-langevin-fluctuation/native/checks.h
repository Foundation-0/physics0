#ifndef CHECKS_H
#define CHECKS_H

#include <stddef.h>
#include <stdint.h>

/* Fixed, bounded test domain. D00, D01 and D11 contain twice the diffusion. */
enum { ROWS = 1031, MAX_N = 6 };
enum {
    A00, A01, A10, A11, S00, S01, S11, D00, D01, D11,
    NUM, DEN, V0, VINF, QNUM, VNUM,
    F0, F1, F2, B0, B1, B2, W0, W1, W2, U0, U1, U2, INPUTS
};
enum { R00, R01, R11, NOISE, RELAX, CYCLE, ENERGY, FLAGS, OUTPUTS };
enum { BAD_LYAP = 1, BAD_NOISE = 2, BAD_RELAX = 4, DRIVEN = 8, NEGATIVE = 16 };

typedef struct { int64_t v[INPUTS][ROWS]; } Batch;
typedef struct { int64_t v[OUTPUTS][ROWS]; } Report;

typedef void Kernel(const Batch *, Report *, size_t begin, size_t end, unsigned n);
Kernel scalar;
#if defined(__i386__) || defined(__x86_64__)
#define X86_KERNELS
Kernel avx2;
Kernel avx512f;
#endif

#endif
