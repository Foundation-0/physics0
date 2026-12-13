#include "checks.h"

#ifdef X86_KERNELS
#include <immintrin.h>

/* Signed even-dword products yield full 64-bit lanes. All multiplicands,
   including intermediate products, fit in 32 bits as shown in README.md. */
__attribute__((target("avx2")))
void avx2(const Batch *x, Report *out, size_t i, size_t end, unsigned n)
{
#define LOAD(f) _mm256_loadu_si256((const __m256i_u *)(x->v[f] + i))
#define SAVE(f, r) _mm256_storeu_si256((__m256i_u *)(out->v[f] + i), (r))
    const __m256i zero = _mm256_setzero_si256(), one = _mm256_set1_epi64x(1);
    for (; i + 4 <= end; i += 4) {
        const __m256i s = LOAD(S01);
        __m256i p = _mm256_add_epi64(_mm256_mul_epi32(LOAD(A00), LOAD(S00)),
                                     _mm256_mul_epi32(LOAD(A01), s));
        __m256i q = _mm256_add_epi64(_mm256_mul_epi32(LOAD(A10), s),
                                     _mm256_mul_epi32(LOAD(A11), LOAD(S11)));
        __m256i off = _mm256_add_epi64(_mm256_mul_epi32(LOAD(A01), LOAD(S11)),
                                       _mm256_mul_epi32(LOAD(A10), LOAD(S00)));
        off = _mm256_add_epi64(off, _mm256_mul_epi32(_mm256_add_epi64(LOAD(A00), LOAD(A11)), s));
        p = _mm256_sub_epi64(_mm256_add_epi64(p, p), LOAD(D00));
        q = _mm256_sub_epi64(_mm256_add_epi64(q, q), LOAD(D11));
        off = _mm256_sub_epi64(off, LOAD(D01));
        SAVE(R00, p);
        SAVE(R01, off);
        SAVE(R11, q);
        const __m256i any = _mm256_or_si256(off, _mm256_or_si256(p, q));
        __m256i flags = _mm256_andnot_si256(_mm256_cmpeq_epi64(any, zero),
                                            _mm256_set1_epi64x(BAD_LYAP));

        const __m256i a2 = _mm256_mul_epi32(LOAD(NUM), LOAD(NUM));
        const __m256i b2 = _mm256_mul_epi32(LOAD(DEN), LOAD(DEN));
        __m256i an = one, bn = one;
        for (unsigned k = 0; k < n; ++k) {
            an = _mm256_mul_epi32(an, a2);
            bn = _mm256_mul_epi32(bn, b2);
        }
        const __m256i vn = _mm256_add_epi64(_mm256_mul_epi32(bn, LOAD(VINF)),
            _mm256_mul_epi32(an, _mm256_sub_epi64(LOAD(V0), LOAD(VINF))));
        const __m256i noise = _mm256_sub_epi64(
            _mm256_mul_epi32(_mm256_sub_epi64(b2, a2), LOAD(VINF)), LOAD(QNUM));
        const __m256i relax = _mm256_sub_epi64(vn, LOAD(VNUM));
        SAVE(NOISE, noise);
        SAVE(RELAX, relax);
        flags = _mm256_or_si256(flags, _mm256_andnot_si256(_mm256_cmpeq_epi64(noise, zero),
                                                           _mm256_set1_epi64x(BAD_NOISE)));
        flags = _mm256_or_si256(flags, _mm256_andnot_si256(_mm256_cmpeq_epi64(relax, zero),
                                                           _mm256_set1_epi64x(BAD_RELAX)));

        const __m256i fwd = _mm256_mul_epi32(_mm256_mul_epi32(LOAD(F0), LOAD(F1)), LOAD(F2));
        const __m256i bwd = _mm256_mul_epi32(_mm256_mul_epi32(LOAD(B0), LOAD(B1)), LOAD(B2));
        SAVE(CYCLE, _mm256_sub_epi64(fwd, bwd));
        flags = _mm256_or_si256(flags, _mm256_andnot_si256(_mm256_cmpeq_epi64(fwd, bwd),
                                                           _mm256_set1_epi64x(DRIVEN)));

        const __m256i u = _mm256_sub_epi64(LOAD(U0), LOAD(U1));
        const __m256i v = _mm256_sub_epi64(LOAD(U1), LOAD(U2));
        const __m256i w = _mm256_sub_epi64(LOAD(U2), LOAD(U0));
        const __m256i e0 = _mm256_mul_epi32(LOAD(W0), _mm256_mul_epi32(u, u));
        const __m256i e1 = _mm256_mul_epi32(LOAD(W1), _mm256_mul_epi32(v, v));
        const __m256i e2 = _mm256_mul_epi32(LOAD(W2), _mm256_mul_epi32(w, w));
        const __m256i sum = _mm256_add_epi64(e0, _mm256_add_epi64(e1, e2));
        SAVE(ENERGY, sum);
        SAVE(FLAGS, _mm256_or_si256(flags, _mm256_and_si256(_mm256_cmpgt_epi64(zero, sum),
                                                             _mm256_set1_epi64x(NEGATIVE))));
    }
    scalar(x, out, i, end, n);
#undef LOAD
#undef SAVE
}

__attribute__((target("avx512f")))
void avx512f(const Batch *x, Report *out, size_t i, size_t end, unsigned n)
{
#define LOAD(f) _mm512_loadu_si512(x->v[f] + i)
#define SAVE(f, r) _mm512_storeu_si512(out->v[f] + i, (r))
    const __m512i zero = _mm512_setzero_si512(), one = _mm512_set1_epi64(1);
    for (; i + 8 <= end; i += 8) {
        const __m512i trace = _mm512_add_epi64(LOAD(A00), LOAD(A11));
        const __m512i d0 = _mm512_add_epi64(_mm512_mul_epi32(LOAD(A00), LOAD(S00)),
                                            _mm512_mul_epi32(LOAD(A01), LOAD(S01)));
        const __m512i d1 = _mm512_add_epi64(_mm512_mul_epi32(LOAD(A11), LOAD(S11)),
                                            _mm512_mul_epi32(LOAD(A10), LOAD(S01)));
        const __m512i cross = _mm512_add_epi64(_mm512_mul_epi32(LOAD(A10), LOAD(S00)),
                                               _mm512_mul_epi32(LOAD(A01), LOAD(S11)));
        const __m512i r0 = _mm512_sub_epi64(_mm512_slli_epi64(d0, 1), LOAD(D00));
        const __m512i r1 = _mm512_sub_epi64(_mm512_slli_epi64(d1, 1), LOAD(D11));
        const __m512i rs = _mm512_sub_epi64(
            _mm512_add_epi64(cross, _mm512_mul_epi32(trace, LOAD(S01))), LOAD(D01));
        SAVE(R00, r0);
        SAVE(R01, rs);
        SAVE(R11, r1);
        const __m512i any = _mm512_or_si512(rs, _mm512_or_si512(r0, r1));
        __m512i flags = _mm512_maskz_mov_epi64(_mm512_cmpneq_epi64_mask(any, zero),
                                               _mm512_set1_epi64(BAD_LYAP));

        const __m512i a2 = _mm512_mul_epi32(LOAD(NUM), LOAD(NUM));
        const __m512i b2 = _mm512_mul_epi32(LOAD(DEN), LOAD(DEN));
        __m512i an = one, bn = one;
        for (unsigned k = 0; k < n; ++k) {
            an = _mm512_mul_epi32(an, a2);
            bn = _mm512_mul_epi32(bn, b2);
        }
        const __m512i noise = _mm512_sub_epi64(
            _mm512_mul_epi32(_mm512_sub_epi64(b2, a2), LOAD(VINF)), LOAD(QNUM));
        const __m512i transient = _mm512_mul_epi32(an, _mm512_sub_epi64(LOAD(V0), LOAD(VINF)));
        const __m512i relax = _mm512_add_epi64(transient,
            _mm512_sub_epi64(_mm512_mul_epi32(bn, LOAD(VINF)), LOAD(VNUM)));
        SAVE(NOISE, noise);
        SAVE(RELAX, relax);
        flags = _mm512_mask_or_epi64(flags, _mm512_cmpneq_epi64_mask(noise, zero),
                                     flags, _mm512_set1_epi64(BAD_NOISE));
        flags = _mm512_mask_or_epi64(flags, _mm512_cmpneq_epi64_mask(relax, zero),
                                     flags, _mm512_set1_epi64(BAD_RELAX));

        const __m512i fwd = _mm512_mul_epi32(LOAD(F0), _mm512_mul_epi32(LOAD(F1), LOAD(F2)));
        const __m512i bwd = _mm512_mul_epi32(LOAD(B0), _mm512_mul_epi32(LOAD(B1), LOAD(B2)));
        SAVE(CYCLE, _mm512_sub_epi64(fwd, bwd));
        flags = _mm512_mask_or_epi64(flags, _mm512_cmpneq_epi64_mask(fwd, bwd),
                                     flags, _mm512_set1_epi64(DRIVEN));

        __m512i sum = zero;
        for (unsigned k = 0; k < 3; ++k) {
            const __m512i diff = _mm512_sub_epi64(LOAD(U0 + k), LOAD(U0 + (k + 1) % 3));
            sum = _mm512_add_epi64(sum, _mm512_mul_epi32(_mm512_mul_epi32(diff, diff),
                                                         LOAD(W0 + k)));
        }
        SAVE(ENERGY, sum);
        SAVE(FLAGS, _mm512_mask_or_epi64(flags, _mm512_cmplt_epi64_mask(sum, zero),
                                         flags, _mm512_set1_epi64(NEGATIVE)));
    }
    scalar(x, out, i, end, n);
#undef LOAD
#undef SAVE
}
#endif
