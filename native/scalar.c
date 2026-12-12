#include "kinetic.h"

/* Each lane has |c.u|*Q <= 14, |E| <= 256*(128+672+1764+294),
   0 <= F <= 4608*16. Even nine post-collision absolute values
   sum to less than 32 million, safely inside int32_t. */
void scalar_lattice(const Lattice *s, Moments *out, size_t start, size_t n)
{
    for (size_t i = start; i < n; ++i) {
        int32_t a[LATTICE_FIELDS] = {0};
        const int32_t x = s->x[i], y = s->y[i];
#pragma GCC unroll 9
        for (int j = 0; j < 9; ++j) {
            const int cx = j%3-1, cy = j/3-1;
            const int h = (cx == 0 ? 4 : 1) * (cy == 0 ? 4 : 1);
            const int32_t d = cx*x + cy*y;
            const int32_t e = h*s->rho[i]*(2*Q*Q + 6*Q*d + 9*d*d - 3*(x*x+y*y));
            const int32_t f = s->f[j][i], z = s->t[i]*f + 4*(e-f);
            a[MASS] += e;
            a[MX] += cx*e;
            a[MY] += cy*e;
            a[XX] += cx*cx*e;
            a[XY] += cx*cy*e;
            a[YY] += cy*cy*e;
            a[EQ_NEG] |= (e < 0) << j;
            a[EQ_ZERO] |= (e == 0) << j;
            a[IN_MASS] += f;
            a[IN_X] += cx*f;
            a[IN_Y] += cy*f;
            a[OUT_MASS] += z;
            a[OUT_X] += cx*z;
            a[OUT_Y] += cy*z;
            a[OUT_NEG] |= (z < 0) << j;
            a[OUT_ZERO] |= (z == 0) << j;
        }
        for (int k = 0; k < LATTICE_FIELDS; ++k)
            out->v[k][i] = a[k];
    }
}

void scalar_rates(const Rates *s, Signs *out, size_t start, size_t n)
{
    for (size_t i = start; i < n; ++i) {
        const int64_t p = s->p[i], q = s->q[i], g = p-q;
        const int64_t mag = g < 0 ? -g : g;
        const int64_t a = s->f[0][i]*s->f[1][i], b = s->f[2][i]*s->f[3][i];
        const int64_t d = b-a, log_sign = (b > a) - (b < a);
        out->v[GAIN_NUM][i] = g;
        out->v[NU_NUM][i] = 2*p-q;
        out->v[NU_DEN][i] = 6*q;
        out->v[STABLE][i] = mag < p;
        out->v[GROWING][i] = mag > p;
        out->v[VISCOUS][i] = (2*p-q) > 0;
        out->v[DIFF][i] = d;
        out->v[LOG_SIGN][i] = log_sign;
        out->v[H_NUM][i] = -d*d;
        out->v[H_LO_DEN][i] = a < b ? a : b;
        out->v[H_HI_DEN][i] = a < b ? b : a;
        out->v[BALANCED][i] = a == b;
        out->v[H_NEG][i] = d*log_sign > 0;
    }
}
