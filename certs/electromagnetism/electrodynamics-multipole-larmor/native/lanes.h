/* Instantiate once per width. MUL reads the signed low word of each
   64-bit lane and returns its full 64-bit product. At each MUL, each
   operand fits in 32 bits. In particular w*x and w*(x-d) are at most
   2^24 in magnitude, q*d is at most 2^26 and |p_i| <= 2^26.
   Keep all sums wide and triple second moments by addition. */
#define THREE(x) ADD(ADD((x), (x)), (x))
#define TRACE(x) ADD(ADD((x)[XX], (x)[YY]), (x)[ZZ])

static TARGET void MOMENTS(const struct input *restrict in, struct output *restrict out,
                           size_t n, size_t end)
{
    for (; end - n >= WIDTH; n += WIDTH) {
        V zero = ZERO(), q = zero, p[3] = {zero, zero, zero};
        V d[3] = {LOAD(&in->d[0][n]), LOAD(&in->d[1][n]), LOAD(&in->d[2][n])};
        V a[COMPONENTS] = {zero}, b[COMPONENTS] = {zero}, change[COMPONENTS];
        for (int k = 0; k < POINTS; ++k) {
            V w = LOAD(&in->point[k].charge[n]), r[3], moved[3], wr[3], wm[3];
            q = ADD(q, w);
            for (int i = 0; i < 3; ++i) {
                r[i] = LOAD(&in->point[k].position[i][n]);
                moved[i] = SUB(r[i], d[i]);
                wr[i] = MUL(w, r[i]);
                wm[i] = MUL(w, moved[i]);
                p[i] = ADD(p[i], wr[i]);
            }
            for (int h = 0; h < COMPONENTS; ++h) {
                int i = row[h], j = col[h];
                a[h] = ADD(a[h], MUL(wr[i], r[j]));
                b[h] = ADD(b[h], MUL(wm[i], moved[j]));
            }
        }
        for (int h = 0; h < COMPONENTS; ++h) {
            int i = row[h], j = col[h];
            change[h] = SUB(MUL(MUL(q, d[i]), d[j]), ADD(MUL(p[i], d[j]), MUL(d[i], p[j])));
        }
        V ta = TRACE(a), tb = TRACE(b), tc = TRACE(change);
        for (int h = 0; h < COMPONENTS; ++h) {
            V base = SUB(THREE(a[h]), h < 3 ? ta : zero);
            STORE(&out->base.v[h][n], base);
            STORE(&out->shifted.v[h][n], SUB(THREE(b[h]), h < 3 ? tb : zero));
            STORE(&out->predicted.v[h][n], ADD(base, SUB(THREE(change[h]), h < 3 ? tc : zero)));
        }
    }
    moments(in, out, n, end);
}

static TARGET void POWER(const struct input *restrict in, struct output *restrict out,
                         size_t n, size_t end)
{
    for (; end - n >= WIDTH; n += WIDTH) {
        V p = LOAD(&in->p[n]), q = LOAD(&in->q[n]);
        V s = LOAD(&in->s[n]), t = LOAD(&in->t[n]);
        V pp = MUL(p, p), qq = MUL(q, q), delta = SUB(qq, pp);
        V lhs = MUL(MUL(delta, delta), MUL(t, delta));
        V rhs = MUL(MUL(qq, qq), SUB(MUL(qq, t), MUL(pp, s)));
        STORE(&out->left[n], MUL(lhs, LOAD(&in->num[n])));
        STORE(&out->right[n], MUL(rhs, LOAD(&in->den[n])));
    }
    power(in, out, n, end);
}

#undef WIDTH
#undef TARGET
#undef MOMENTS
#undef POWER
#undef V
#undef LOAD
#undef STORE
#undef ADD
#undef SUB
#undef MUL
#undef ZERO
#undef THREE
#undef TRACE
