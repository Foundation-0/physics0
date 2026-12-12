/* Two instantiations. Each multiplication uses the signed low 32 bits of each
   64-bit lane and returns the full signed product. See README for bounds. */
#define WIDTH (sizeof(VECTOR) / sizeof(int64_t))
#define READ(var, field) VECTOR var; memcpy(&var, &in->x[field][i], sizeof(var))
#define WRITE(field, expr) do { \
    const VECTOR value = (expr); \
    memcpy(&out->y[field][i], &value, sizeof(value)); \
} while (0)

static TARGET void JUMP(const Inputs *restrict in, Results *restrict out,
                        size_t begin, size_t end)
{
    size_t i = begin;
    for (; i + WIDTH <= end; i += WIDTH) {
        READ(a, H1);
        READ(b, H2);
        READ(q, Q);
        READ(g, G);
        const VECTOR d = b - a, s = b + a, ab = MUL(a, b);
        const VECTOR gd = MUL(g, d), dd = MUL(d, d);
        const VECTOR qq = MUL(q, q), abab = MUL(ab, ab);
        const VECTOR cross = MUL(MUL(q, d), MUL(q, s));
        WRITE(BELANGER, qq + qq - MUL(g, MUL(ab, s)));
        WRITE(SUPER, qq - MUL(g, MUL(MUL(a, a), a)));
        WRITE(SUB, MUL(g, MUL(MUL(b, b), b)) - qq);
        WRITE(CUBE, MUL(dd, d));
        WRITE(HEAD, cross + cross - MUL(gd, MUL(SPLAT(4), abab)) - MUL(gd, MUL(ab, dd)));
    }
    scalar_jump(in, out, i, end);
}

static TARGET void WAVE(const Inputs *restrict in, Results *restrict out,
                        size_t begin, size_t end)
{
    const VECTOR six = SPLAT(6);
    size_t i = begin;
    for (; i + WIDTH <= end; i += WIDTH) {
        READ(k, K1);
        READ(l, K2);
        WRITE(NUM, MUL(k-l, k-l));
        WRITE(DEN, MUL(k+l, k+l));
        WRITE(AMP1, MUL(k+k, k));
        WRITE(SPEED1, MUL(k+k, k+k));
        WRITE(AMP2, MUL(l+l, l));
        WRITE(SPEED2, MUL(l+l, l+l));

        READ(v, V);
        READ(x, VX);
        READ(xx, VXX);
        READ(xxx, VXXX);
        READ(xxxx, VXXXX);
        READ(t, VT);
        READ(tx, VTX);
        const VECTOR twice = v + v, vv = MUL(v, v);
        const VECTOR u = vv + x, ux = MUL(twice, x) + xx;
        const VECTOR ut = MUL(twice, t) + tx;
        const VECTOR uxxx = MUL(twice, xxx) + MUL(MUL(six, x), xx) + xxxx;
        const VECTOR m = t - MUL(MUL(six, vv), x) + xxx;
        const VECTOR mx = tx - MUL(six, MUL(twice, MUL(x, x)) + MUL(vv, xx)) + xxxx;
        WRITE(KDV, ut - MUL(MUL(six, u), ux) + uxxx);
        WRITE(MIURA, MUL(twice, m) + mx);
    }
    scalar_wave(in, out, i, end);
}

#undef WIDTH
#undef READ
#undef WRITE
#undef VECTOR
#undef TARGET
#undef JUMP
#undef WAVE
#undef MUL
#undef SPLAT
