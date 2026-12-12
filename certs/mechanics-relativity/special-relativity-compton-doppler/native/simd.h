/* Instantiate twice. The signed widening multiply reads the low 32 bits
   of each 64-bit lane. Every multiplicand fits, including in fault tests. */
#if AVX_WIDTH == 256
#define V __m256i
#define LOAD(name) _mm256_loadu_si256((const V *)(in->name + i))
#define SAVE(col, value) _mm256_storeu_si256((V *)(out->v[col] + i), value)
#define ADD _mm256_add_epi64
#define SUB _mm256_sub_epi64
#define MUL _mm256_mul_epi32
__attribute__((target("avx2")))
static void avx2(const Input *in, Output *out, size_t count)
#elif AVX_WIDTH == 512
#define V __m512i
#define LOAD(name) _mm512_loadu_si512(in->name + i)
#define SAVE(col, value) _mm512_storeu_si512(out->v[col] + i, value)
#define ADD _mm512_add_epi64
#define SUB _mm512_sub_epi64
#define MUL _mm512_mul_epi32
__attribute__((target("avx512f")))
static void avx512f(const Input *in, Output *out, size_t count)
#endif
#define SQ(x) MUL(x, x)
{
    enum { WIDTH = AVX_WIDTH / 64 };
    size_t i = 0;
    for (; i + WIDTH <= count; i += WIDTH) {
        const V a = LOAD(a), b = LOAD(b), c = LOAD(c), d = LOAD(d);
        const V e = LOAD(energy), x = LOAD(x), y = LOAD(y), z = LOAD(z);
        const V g = ADD(SQ(b), SQ(a)), k = MUL(ADD(a, a), b);
        const V l = LOAD(boost_scale), ep = LOAD(boosted);
        const V xp = SUB(MUL(g, x), MUL(k, e));
        const V yp = MUL(l, y), zp = MUL(l, z);
        const V initial = SUB(SUB(SQ(e), SQ(x)), ADD(SQ(y), SQ(z)));
        const V final = SUB(SUB(SQ(ep), SQ(xp)), ADD(SQ(yp), SQ(zp)));
        SAVE(BOOSTED_X, xp);
        SAVE(MINKOWSKI, final);
        SAVE(R_GAMMA, SUB(SUB(SQ(g), SQ(k)), SQ(l)));
        SAVE(R_ENERGY, SUB(ep, SUB(MUL(g, e), MUL(k, x))));
        SAVE(R_NORM, SUB(final, MUL(SQ(l), initial)));

        const V n = LOAD(composed), h = ADD(MUL(b, d), MUL(a, c));
        const V gap = MUL(ADD(h, n), SUB(h, n));
        const V left = MUL(ADD(h, n), MUL(SUB(b, a), SUB(d, c)));
        const V right = MUL(SUB(h, n), MUL(ADD(b, a), ADD(d, c)));
        SAVE(DENOMINATOR, h);
        SAVE(GAP, gap);
        SAVE(DOPPLER_PRODUCT, left);
        SAVE(R_COMPOSITION, SUB(n, ADD(MUL(a, d), MUL(b, c))));
        SAVE(R_CLOSURE, SUB(gap, MUL(l, SUB(SQ(d), SQ(c)))));
        SAVE(R_DOPPLER, SUB(left, right));

        const V m = LOAD(mass), w = LOAD(omega), q = LOAD(denom);
        const V l0 = LOAD(scale), cx = LOAD(cosine), sy = LOAD(sine);
        const V mw = MUL(m, w), rest = MUL(m, q), beam = MUL(w, q);
        const V f = MUL(mw, l0), fx = MUL(mw, cx), fy = MUL(mw, sy);
        const V de = SUB(beam, f), dx = SUB(beam, fx);
        const V dp2 = ADD(SQ(dx), SQ(fy));
        const V s = MUL(rest, ADD(rest, ADD(beam, beam)));
        const V t = SUB(SQ(de), dp2);
        const V u = SUB(SQ(SUB(rest, f)), ADD(SQ(fx), SQ(fy)));
        SAVE(SCATTERED_ENERGY, f);
        SAVE(MANDELSTAM_S, s);
        SAVE(MANDELSTAM_T, t);
        SAVE(MANDELSTAM_U, u);
        SAVE(R_CIRCLE, SUB(SQ(l0), ADD(SQ(cx), SQ(sy))));
        SAVE(R_SHIFT, SUB(MUL(m, de), MUL(MUL(mw, w), SUB(l0, cx))));
        SAVE(R_RECOIL, SUB(MUL(de, ADD(de, ADD(rest, rest))), dp2));
        SAVE(R_MANDELSTAM, SUB(ADD(ADD(s, t), u), ADD(SQ(rest), SQ(rest))));
    }
    for (; i < count; ++i)
        scalar_row(in, out, i);
}
#undef SQ
#undef V
#undef LOAD
#undef SAVE
#undef ADD
#undef SUB
#undef MUL
