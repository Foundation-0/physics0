#ifndef QCERT_KERNELS_H
#define QCERT_KERNELS_H

#include <stdint.h>

enum qc_isa { QC_SCALAR = 0, QC_AVX2 = 1, QC_AVX512F = 2 };
enum qc_result {
    QC_OK = 0,
    QC_INVALID = -1,
    QC_UNSUPPORTED = -2,
    QC_RANGE = -3,
    QC_MISMATCH = -4
};

enum { QC_MAX_N = 9, QC_MAX_K = 64, QC_MAX_BATCH = 1048576 };

/* Returns exactly 0 or 1. Requesting an unavailable ISA is an error. */
int qc_supported(int isa);

/* All shapes use C order. Complex components are real then imaginary.
 * Matrices have shape [n][n][2][batch], ks has shape [nk][n][n][2].
 * All pointers must address complete, naturally aligned arrays.
 * Output must be disjoint from the inputs. See README.md for scale and bounds. */
int qc_apply(int isa, int n, int nk, int batch, const int32_t *ks,
             const int32_t *rho, int64_t *out);

/* Apply transpose on the second factor, n = a*b. */
int qc_pt(int isa, int a, int b, int batch, const int64_t *in, int64_t *out);

/* Check all traces against expected + 0i in the input's units. */
int qc_trace(int isa, int n, int batch, const int64_t *in, int64_t expected);

#endif
