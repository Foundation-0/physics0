#include "lanes.h"

#define READ(col) load(input + (col) * stride + i)
#define WRITE(col, x) store(output + (col) * stride + i, (x))

void BACKEND(run)(const int32_t *restrict input, int32_t *restrict output,
                  size_t stride, size_t count)
{
    size_t i = 0;
    for (; count - i >= WIDTH; i += WIDTH) {
        word d = READ(SCALE);
        word corr[4], alice[4], bob[4];
        mask valid = equal(d, d);
        for (size_t j = 0; j < 4; ++j) {
            size_t first = PROB + 4 * j;
            word mm = READ(first);
            word mp = READ(first + 1);
            word pm = READ(first + 2);
            word pp = READ(first + 3);
            word total = add(add(pp, pm), add(mp, mm));
            valid &= equal(total, d);
            alice[j] = add(mm, mp);
            bob[j] = add(mm, pm);
            corr[j] = sub(add(mm, pp), add(mp, pm));
        }
        /* Once normalised, the plus marginals follow by subtraction. */
        valid &= equal(alice[0], alice[1]);
        valid &= equal(alice[2], alice[3]);
        valid &= equal(bob[0], bob[2]);
        valid &= equal(bob[1], bob[3]);
        WRITE(NS, flag(valid));

        word a = READ(A01), g = READ(B01);
        word b = corr[0], c = corr[1], e = corr[2], f = corr[3];
        WRITE(CHSH, add(add(b, c), sub(e, f)));
        word mixed = add(READ(XYY), add(READ(YXY), READ(YYX)));
        WRITE(MERMIN, sub(READ(XXX), mixed));

        /*
         * Symmetric Gram matrix         d a b c
         *                               a d e f
         *                               b e d g
         *                               c f g d
         * The complete quartic expansion has 24 terms, each bounded by
         * 64^4. All intermediates stay within 24 * 64^4 = 402653184.
         */
        word m[16];
        word dd = square(d);
        m[1] = m[2] = m[4] = m[8] = d;
        m[3] = sub(dd, square(a));
        m[5] = sub(dd, square(b));
        m[6] = sub(dd, square(e));
        m[9] = sub(dd, square(c));
        m[10] = sub(dd, square(f));
        m[12] = sub(dd, square(g));
        m[7] = det3(d, a, b, e);
        m[11] = det3(d, a, c, f);
        m[13] = det3(d, b, c, g);
        m[14] = det3(d, e, f, g);

        /* Group the 24 signed products by permutation cycles. */
        word bf = mul(b, f), ce = mul(c, e);
        word pairs = add(mul(m[3], m[12]), square(sub(bf, ce)));
        word crosses = add(add(square(b), square(c)), add(square(e), square(f)));
        word triangles = add(mul(a, add(mul(b, e), mul(c, f))),
                             mul(g, add(mul(b, c), mul(e, f))));
        word cycles = mul(mul(a, g), add(bf, ce));
        m[15] = add(sub(pairs, mul(dd, crosses)), twice(sub(mul(d, triangles), cycles)));

        mask psd = nonnegative(m[15]);
        for (size_t j = 1; j < 15; ++j) {
            psd &= nonnegative(m[j]);
            WRITE(MINORS + j - 1, m[j]);
        }
        WRITE(MINORS + 14, m[15]);
        mask pd = positive(m[1]) & positive(m[3]) & positive(m[7]) & positive(m[15]);
        WRITE(PSD, flag(psd));
        WRITE(PD, flag(pd));
    }
#if defined(USE_AVX2) || defined(USE_AVX512F)
    if (i < count)
        run_scalar(input + i, output + i, stride, count - i);
#endif
}
