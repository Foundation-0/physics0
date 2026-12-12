#include "checks.h"

void scalar(const Batch *x, Report *out, size_t begin, size_t end, unsigned n)
{
    for (size_t i = begin; i < end; ++i) {
#define X(j) x->v[j][i]
#define R(j) out->v[j][i]
        R(R00) = 2 * (X(A00) * X(S00) + X(A01) * X(S01)) - X(D00);
        R(R01) = X(A00) * X(S01) + X(A01) * X(S11)
               + X(A10) * X(S00) + X(A11) * X(S01) - X(D01);
        R(R11) = 2 * (X(A10) * X(S01) + X(A11) * X(S11)) - X(D11);

        const int64_t a2 = X(NUM) * X(NUM), b2 = X(DEN) * X(DEN);
        int64_t an = 1, bn = 1;
        for (unsigned k = 0; k < n; ++k) {
            an *= a2;
            bn *= b2;
        }
        R(NOISE) = (b2 - a2) * X(VINF) - X(QNUM);
        R(RELAX) = bn * X(VINF) + an * (X(V0) - X(VINF)) - X(VNUM);

        R(CYCLE) = X(F0) * X(F1) * X(F2) - X(B0) * X(B1) * X(B2);
        const int64_t d0 = X(U0) - X(U1), d1 = X(U1) - X(U2), d2 = X(U2) - X(U0);
        R(ENERGY) = X(W0) * d0 * d0 + X(W1) * d1 * d1 + X(W2) * d2 * d2;

        R(FLAGS) = (R(R00) || R(R01) || R(R11) ? BAD_LYAP : 0)
                 | (R(NOISE) ? BAD_NOISE : 0) | (R(RELAX) ? BAD_RELAX : 0)
                 | (R(CYCLE) ? DRIVEN : 0) | (R(ENERGY) < 0 ? NEGATIVE : 0);
#undef X
#undef R
    }
}
