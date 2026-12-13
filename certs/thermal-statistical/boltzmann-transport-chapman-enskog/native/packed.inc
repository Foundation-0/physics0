/* GCC-compatible vector types allow direct lane algebra. Fixed-size memcpy
   works for unaligned arrays without violating the C aliasing rules.
   Comparisons give all ones in true lanes and zero in false lanes. */
TARGET void LATTICE(const Lattice *s, Moments *out, size_t i, size_t n)
{
    typedef int32_t V __attribute__((vector_size(WIDTH)));
    enum { LANES = WIDTH/4 };
    for (; i + LANES <= n; i += LANES) {
        V rho, x, y, t, f[9], z[9], a[LATTICE_FIELDS];
        memcpy(&rho, s->rho+i, WIDTH);
        memcpy(&x, s->x+i, WIDTH);
        memcpy(&y, s->y+i, WIDTH);
        memcpy(&t, s->t+i, WIDTH);
        const V base = rho*(2*Q*Q - 3*(x*x + y*y));
        const V lx = rho*x*(6*Q), ly = rho*y*(6*Q);
        const V xx = 9*rho*x*x, yy = 9*rho*y*y, xy = 18*rho*x*y;
        const V diag = base + xx + yy;
        const V e[9] = {
            diag+xy-lx-ly, 4*(base+yy-ly), diag-xy+lx-ly,
            4*(base+xx-lx), 16*base, 4*(base+xx+lx),
            diag-xy-lx+ly, 4*(base+yy+ly), diag+xy+lx+ly
        };
        V neg = {0}, zero = {0}, zneg = {0}, zzero = {0};
#pragma GCC unroll 9
        for (int j = 0; j < 9; ++j) {
            memcpy(&f[j], s->f[j]+i, WIDTH);
            z[j] = 4*e[j] + (t-4)*f[j];
            neg |= (e[j] < 0) & (1 << j);
            zero |= (e[j] == 0) & (1 << j);
            zneg |= (z[j] < 0) & (1 << j);
            zzero |= (z[j] == 0) & (1 << j);
        }
        a[EQ_NEG] = neg;
        a[EQ_ZERO] = zero;
        a[OUT_NEG] = zneg;
        a[OUT_ZERO] = zzero;
        const V left = e[0]+e[3]+e[6], right = e[2]+e[5]+e[8];
        const V low = e[0]+e[1]+e[2], high = e[6]+e[7]+e[8];
        a[MASS] = low + high + e[3]+e[4]+e[5];
        a[MX] = right-left;
        a[MY] = high-low;
        a[XX] = right+left;
        a[XY] = e[0]-e[2]-e[6]+e[8];
        a[YY] = low+high;
        a[IN_MASS] = f[0]+f[1]+f[2]+f[3]+f[4]+f[5]+f[6]+f[7]+f[8];
        a[IN_X] = f[2]+f[5]+f[8] - (f[0]+f[3]+f[6]);
        a[IN_Y] = f[6]+f[7]+f[8] - (f[0]+f[1]+f[2]);
        a[OUT_MASS] = z[0]+z[1]+z[2]+z[3]+z[4]+z[5]+z[6]+z[7]+z[8];
        a[OUT_X] = z[2]+z[5]+z[8] - (z[0]+z[3]+z[6]);
        a[OUT_Y] = z[6]+z[7]+z[8] - (z[0]+z[1]+z[2]);
        for (int k = 0; k < LATTICE_FIELDS; ++k)
            memcpy(out->v[k]+i, &a[k], WIDTH);
    }
    scalar_lattice(s, out, i, n);
}

/* Unsigned low words suffice for the widening products only.
   0 < A,B <= 55000^2 < 2^32, so |B-A|^2 < 55000^4 < 2^63.
   p,q and the gain and viscosity calculations use full signed 64-bit lanes. */
TARGET void RATES(const Rates *s, Signs *out, size_t i, size_t n)
{
    typedef int64_t V __attribute__((vector_size(WIDTH)));
    enum { LANES = WIDTH/8 };
    for (; i + LANES <= n; i += LANES) {
        V p, q, f[4], r[RATE_FIELDS];
        memcpy(&p, s->p+i, WIDTH);
        memcpy(&q, s->q+i, WIDTH);
        for (int j = 0; j < 4; ++j)
            memcpy(&f[j], s->f[j]+i, WIDTH);
        const V g = p-q, mag = (g ^ (g < 0)) - (g < 0);
        const V a = PRODUCT(f[0], f[1]), b = PRODUCT(f[2], f[3]);
        const V d = b-a, log_sign = (a > b) - (a < b);
        const V span = (d ^ (d < 0)) - (d < 0);
        r[GAIN_NUM] = g;
        r[NU_NUM] = p+g;
        r[NU_DEN] = 6*q;
        r[STABLE] = -(mag < p);
        r[GROWING] = -(mag > p);
        r[VISCOUS] = -(p+g > 0);
        r[DIFF] = d;
        r[LOG_SIGN] = log_sign;
        r[H_NUM] = -PRODUCT(span, span);
        r[H_LO_DEN] = a + (d & (d < 0));
        r[H_HI_DEN] = a + (d & (d > 0));
        r[BALANCED] = -(d == 0);
        r[H_NEG] = -(((d > 0) & (log_sign > 0)) | ((d < 0) & (log_sign < 0)));
        for (int k = 0; k < RATE_FIELDS; ++k)
            memcpy(out->v[k]+i, &r[k], WIDTH);
    }
    scalar_rates(s, out, i, n);
}
