/* Instantiated twice by engine.c. Signed low-word products widen to 64 bits.
 * No 64 x 64 SIMD multiply or instruction set above the stated target. */
#if LANES == 4
#define TARGET __attribute__((target("avx2")))
#define REACT avx2_reaction
#define DECAY avx2_chain
#define VEC __m256i
#define MASK __m256i
#define GET(j) _mm256_loadu_si256((const __m256i *)&src[j].row[i])
#define PUT(j, x) _mm256_storeu_si256((__m256i *)&dst[j].row[i], x)
#define SET _mm256_set1_epi64x
#define ADD _mm256_add_epi64
#define SUB _mm256_sub_epi64
#define MUL _mm256_mul_epi32
#define EQ _mm256_cmpeq_epi64
#define GT _mm256_cmpgt_epi64
#define BOTH _mm256_and_si256
#define CHOOSE(m, x, y) _mm256_blendv_epi8(y, x, m)
#elif LANES == 8
#define TARGET __attribute__((target("avx512f")))
#define REACT avx512_reaction
#define DECAY avx512_chain
#define VEC __m512i
#define MASK __mmask8
#define GET(j) _mm512_loadu_si512((const void *)&src[j].row[i])
#define PUT(j, x) _mm512_storeu_si512((void *)&dst[j].row[i], x)
#define SET _mm512_set1_epi64
#define ADD _mm512_add_epi64
#define SUB _mm512_sub_epi64
#define MUL _mm512_mul_epi32
#define EQ _mm512_cmpeq_epi64_mask
#define GT _mm512_cmpgt_epi64_mask
#define BOTH(x, y) ((x) & (y))
#define CHOOSE(m, x, y) _mm512_mask_blend_epi64(m, y, x)
#else
#error Unsupported lane count
#endif

TARGET static void REACT(const Column *src, Column *dst, size_t n)
{
    const VEC zero = SET(0);
    size_t i = 0;
    for (; i + LANES <= n; i += LANES) {
        VEC da = SUB(ADD(GET(A), GET(A+1)), ADD(GET(A+2), GET(A+3)));
        VEC dz = SUB(ADD(GET(Z), GET(Z+1)), ADD(GET(Z+2), GET(Z+3)));
        VEC qb = SUB(ADD(GET(BIND+2), GET(BIND+3)), ADD(GET(BIND), GET(BIND+1)));
        MASK ok = BOTH(EQ(da, zero), EQ(dz, zero));
        for (int j = 0; j < 4; ++j) {
            VEC a = GET(A+j), z = GET(Z+j), m = GET(MASS+j);
            VEC base = SUB(MUL(SET(1000003), a), MUL(SET(11), z));
            ok = BOTH(ok, BOTH(GT(a, zero), GT(m, zero)));
            ok = BOTH(ok, BOTH(GT(z, SET(-1)), GT(ADD(a, SET(1)), z)));
            ok = BOTH(ok, EQ(ADD(m, GET(BIND+j)), base));
        }
        VEC ma = GET(MASS), mx = GET(MASS+1);
        VEC in = ADD(ma, mx), out = ADD(GET(MASS+2), GET(MASS+3));
        VEC gap = SUB(out, in), qm = SUB(in, out), twice = ADD(gap, gap);
        VEC nr = MUL(twice, in), rel = SUB(MUL(out, out), MUL(in, in));
        VEC floor_q = MUL(twice, mx), loss = MUL(gap, ma);
        ok = BOTH(ok, GT(gap, zero));
        ok = BOTH(ok, BOTH(EQ(qb, qm), EQ(GET(Q), qm)));
        ok = BOTH(ok, BOTH(GT(rel, nr), GT(nr, floor_q)));
        ok = BOTH(ok, EQ(SUB(rel, nr), MUL(gap, gap)));
        ok = BOTH(ok, BOTH(EQ(SUB(nr, floor_q), ADD(loss, loss)), GT(loss, zero)));
        ok = BOTH(ok, BOTH(EQ(GET(NR), nr), EQ(GET(REL), rel)));
        PUT(DELTA_A, da);
        PUT(DELTA_Z, dz);
        PUT(MASS_Q, qm);
        PUT(BIND_Q, qb);
        PUT(NR_NUM, nr);
        PUT(REL_NUM, rel);
        PUT(LOSS_NUM, loss);
        PUT(REACTION_OK, CHOOSE(ok, SET(1), zero));
    }
    for (; i < n; ++i)
        reaction_row(src, dst, i);
}

TARGET static void DECAY(const Column *src, Column *dst, size_t n)
{
    const VEC zero = SET(0), one = SET(1);
    size_t i = 0;
    for (; i + LANES <= n; i += LANES) {
        VEC a = GET(RATE1), b = GET(RATE2), c = GET(RATE3);
        VEC p = GET(P), d = GET(D), w = GET(W), h = SUB(d, p);
        VEC d2 = MUL(d, d), h2 = MUL(h, h), twice = ADD(w, w);
        VEC first = CHOOSE(EQ(a, one), d2, CHOOSE(EQ(a, SET(2)), MUL(d, p), MUL(p, p)));
        VEC n1 = MUL(MUL(twice, p), first);
        VEC wap = MUL(MUL(w, a), p);
        VEC mix = ADD(MUL(SUB(c, one), d), MUL(SUB(SET(3), c), p));
        VEC n2 = MUL(MUL(wap, h), mix);
        VEC n3 = MUL(MUL(wap, b), h2);
        VEC n4 = MUL(MUL(twice, h), h2);
        VEC total = ADD(ADD(n1, n2), ADD(n3, n4));
        MASK ok = BOTH(EQ(ADD(ADD(a, b), c), SET(6)), EQ(MUL(MUL(a, b), c), SET(6)));
        ok = BOTH(ok, GT(w, zero));
        ok = BOTH(ok, BOTH(GT(p, zero), GT(ADD(d, one), p)));
        ok = BOTH(ok, BOTH(EQ(n1, GET(N1)), EQ(n2, GET(N2))));
        ok = BOTH(ok, BOTH(EQ(n3, GET(N3)), EQ(n4, GET(N4))));
        ok = BOTH(ok, BOTH(EQ(total, GET(INITIAL)), EQ(total, MUL(MUL(twice, d), d2))));
        PUT(POP1, n1);
        PUT(POP2, n2);
        PUT(POP3, n3);
        PUT(POP4, n4);
        PUT(TOTAL, total);
        PUT(CHAIN_OK, CHOOSE(ok, one, zero));
    }
    for (; i < n; ++i)
        chain_row(src, dst, i);
}

#undef TARGET
#undef REACT
#undef DECAY
#undef VEC
#undef MASK
#undef GET
#undef PUT
#undef SET
#undef ADD
#undef SUB
#undef MUL
#undef EQ
#undef GT
#undef BOTH
#undef CHOOSE
