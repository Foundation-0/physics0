/* Included once per vector width. For a = a0 + 2^32 a1, b = b0 + 2^32 b1,
   ab mod 2^64 = a0 b0 + 2^32 (a1 b0 + a0 b1). This works for either sign
   in two's complement. The verifier bounds all signed results before use. */
static inline TARGET VECTOR PRODUCT(VECTOR a, VECTOR b)
{
    VECTOR lo = OP(mul_epu32)(a, b);
    VECTOR ab = OP(mul_epu32)(a, OP(srli_epi64)(b, 32));
    VECTOR ba = OP(mul_epu32)(b, OP(srli_epi64)(a, 32));
    return OP(add_epi64)(lo, OP(slli_epi64)(OP(add_epi64)(ab, ba), 32));
}

static TARGET void KERNEL(const Batch *a, const Batch *b, Batch *out)
{
    enum { WIDTH = sizeof(VECTOR) / sizeof(int64_t) };
    _Static_assert(LANES % WIDTH == 0, "incomplete SIMD batch");
    for (int lane = 0; lane < LANES; lane += WIDTH) {
        for (int i = 0; i < DIM; ++i) {
            for (int j = 0; j < DIM; ++j) {
                VECTOR re = ZERO;
                VECTOR im = re;
                for (int k = 0; k < DIM; ++k) {
                    const Entry *x = &a->at[i][k], *y = &b->at[k][j];
                    VECTOR xr = LOAD(x->re + lane), xi = LOAD(x->im + lane);
                    VECTOR yr = LOAD(y->re + lane), yi = LOAD(y->im + lane);
                    re = OP(add_epi64)(re, OP(sub_epi64)(PRODUCT(xr, yr), PRODUCT(xi, yi)));
                    im = OP(add_epi64)(im, OP(add_epi64)(PRODUCT(xr, yi), PRODUCT(xi, yr)));
                }
                STORE(out->at[i][j].re + lane, re);
                STORE(out->at[i][j].im + lane, im);
            }
        }
    }
}

#undef TARGET
#undef VECTOR
#undef OP
#undef ZERO
#undef LOAD
#undef STORE
#undef PRODUCT
#undef KERNEL
