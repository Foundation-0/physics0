/* Specialize for four or eight 64-bit lanes. Each widening signed multiply
   uses the low 32 bits of each lane. The checked bounds make this exact. */
#define SQ(x) MUL((x), (x))
#define NORM(x) SUB(SUB(SQ(x[0]), SQ(x[1])), ADD(SQ(x[2]), SQ(x[3])))
TARGET static void RUN(const Batch *b, Results *out, size_t n)
{
    const size_t lanes = sizeof(V) / sizeof(int64_t);
    size_t i = 0;
    for (; i + lanes <= n; i += lanes) {
        V p[4], ap[4], dp[4], pq[4], d = LOAD(D);
        for (int k = 0; k < 4; ++k) {
            p[k] = LOAD(P+k);
            pq[k] = MUL(p[k], LOAD(Q+k));
            dp[k] = MUL(d, p[k]);
        }
        STORE(DOT, SUB(SUB(pq[0], pq[1]), ADD(pq[2], pq[3])));
        for (int j = 0; j < 4; ++j) {
            int row = A + 4*j;
            V lo = ADD(MUL(LOAD(row), p[0]), MUL(LOAD(row+1), p[1]));
            V hi = ADD(MUL(LOAD(row+2), p[2]), MUL(LOAD(row+3), p[3]));
            ap[j] = ADD(lo, hi);
            STORE(AP+j, ap[j]);
        }
        STORE(INTERVAL, SUB(NORM(ap), NORM(dp)));

        V rs[4], rt[4], ru[4], masses[4];
        for (int k = 0; k < 4; ++k) {
            V a = LOAD(R+k), b2 = LOAD(R+4+k);
            V c = LOAD(R+8+k), e = LOAD(R+12+k);
            rs[k] = ADD(a, b2);
            rt[k] = SUB(a, c);
            ru[k] = SUB(a, e);
            masses[k] = ADD(ADD(SQ(a), SQ(b2)), ADD(SQ(c), SQ(e)));
        }
        V s = NORM(rs), t = NORM(rt), u = NORM(ru);
        V total = SUB(SUB(masses[0], masses[1]), ADD(masses[2], masses[3]));
        STORE(S, s);
        STORE(T, t);
        STORE(U, u);
        STORE(RULE, SUB(ADD(ADD(s, t), u), total));
    }
    scalar_range(b, out, i, n);
}
#undef NORM
#undef SQ
#undef MUL
#undef SUB
#undef ADD
#undef STORE
#undef LOAD
#undef V
#undef RUN
#undef TARGET
