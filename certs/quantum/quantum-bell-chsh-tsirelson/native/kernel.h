#ifndef BELL_KERNEL_H
#define BELL_KERNEL_H

#include <stddef.h>
#include <stdint.h>

/*
 * Columns of count rows separated by stride >= count words.
 * The input and output buffers are disjoint. Each row has scale d in [1,64].
 * The 16 probability counts (00,01,10,11 each in --,-+,+-,++ order)
 * lie in [0,d]. Every correlator, including those obtained from the counts,
 * lies in [-d,d]. The caller checks these bounds before entering a kernel.
 */
enum input {
    SCALE, PROB, A01 = PROB + 16, B01, XYY, YXY, YYX, XXX, INPUTS
};

/*
 * S and M have scale d. The 15 principal minors occur in subset mask order
 * (low bit first: A0,A1,B0,B1), with scale d^order. NS means normalised
 * and non-signalling. PSD and PD apply to the supplied completion only.
 */
enum output {
    CHSH, MERMIN, NS, MINORS, PSD = MINORS + 15, PD, OUTPUTS
};

typedef void kernel(const int32_t *restrict input, int32_t *restrict output,
                    size_t stride, size_t count);

extern kernel run_scalar, run_avx2, run_avx512f;

struct mutant {
    const char *name;
    kernel *run;
};

extern const struct mutant mutants_scalar[], mutants_avx2[], mutants_avx512f[];

#endif
