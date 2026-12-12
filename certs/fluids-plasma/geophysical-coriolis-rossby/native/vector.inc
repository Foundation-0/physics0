/* Two explicit target instantiations. Each low signed 32-bit operand is
 * the exact value of its 64-bit lane. Products widen to 64 bits, including
 * the energy and enstrophy terms that are accumulated across the grid. */
#ifdef WIDE
#define TARGET __attribute__((target("avx512f")))
#define GRID grid512
#define BATCH waves512
#define V __m512i
#define LANES 8
#define LOAD(x) _mm512_loadu_si512(x)
#define SAVE(x,t) _mm512_storeu_si512(x,t)
#define ZERO _mm512_setzero_si512()
#define ADD _mm512_add_epi64
#define SUB _mm512_sub_epi64
#define MUL _mm512_mul_epi32
#define POS(x) _mm512_maskz_set1_epi64(_mm512_cmpgt_epi64_mask(x,ZERO),1)
#define SIGN(x) SUB(POS(x),POS(SUB(ZERO,x)))
#else
#define TARGET __attribute__((target("avx2")))
#define GRID grid256
#define BATCH waves256
#define V __m256i
#define LANES 4
#define LOAD(x) _mm256_loadu_si256((const void *)(x))
#define SAVE(x,t) _mm256_storeu_si256((void *)(x),t)
#define ZERO _mm256_setzero_si256()
#define ADD _mm256_add_epi64
#define SUB _mm256_sub_epi64
#define MUL _mm256_mul_epi32
#define SIGN(x) SUB(_mm256_cmpgt_epi64(ZERO,x),_mm256_cmpgt_epi64(x,ZERO))
#endif

static TARGET void GRID(const Grid *in, Output *out)
{
    int h = in->height, w = in->width, p = PITCH;
    for (int y = 1; y <= h; ++y) {
        int i = row_start(y), end = i + w;
        for (; i + LANES <= end; i += LANES) {
            const int64_t *a = in->psi + i;
            V twice = ADD(LOAD(a), LOAD(a));
            V x = ADD(LOAD(a+1), LOAD(a-1));
            V z = ADD(LOAD(a+p), LOAD(a-p));
            SAVE(out->zeta+i, SUB(ADD(x,z), ADD(twice,twice)));
        }
        for (; i < end; ++i)
            out->zeta[i] = lap(in->psi + i, p);
    }
    wrap(out->zeta, h, w);

    V mass = ZERO, energy = ZERO, enstrophy = ZERO;
    memset(out->sum, 0, sizeof out->sum);
    for (int y = 1; y <= h; ++y) {
        int i = row_start(y), end = i + w;
        for (; i + LANES <= end; i += LANES) {
            const int64_t *a = in->psi + i, *b = out->zeta + i;
            V ae = LOAD(a+1), aw = LOAD(a-1), an = LOAD(a+p), as = LOAD(a-p);
            V be = LOAD(b+1), bw = LOAD(b-1), bn = LOAD(b+p), bs = LOAD(b-p);
            V u = SUB(MUL(SUB(ae,aw), SUB(bn,bs)), MUL(SUB(an,as), SUB(be,bw)));

            /* Group diagonal terms by corner, in cyclic order. */
            V v = ADD(ADD(MUL(LOAD(b+p+1), SUB(ae,an)), MUL(LOAD(b+p-1), SUB(an,aw))),
                      ADD(MUL(LOAD(b-p-1), SUB(aw,as)), MUL(LOAD(b-p+1), SUB(as,ae))));
            V t = ADD(ADD(MUL(LOAD(a+p+1), SUB(bn,be)), MUL(LOAD(a+p-1), SUB(bw,bn))),
                      ADD(MUL(LOAD(a-p-1), SUB(bs,bw)), MUL(LOAD(a-p+1), SUB(be,bs))));
            V avg = ADD(u, ADD(v,t));
            SAVE(out->jac[PP]+i, u);
            SAVE(out->jac[PX]+i, v);
            SAVE(out->jac[XP]+i, t);
            SAVE(out->jac[AVG]+i, avg);
            mass = ADD(mass, avg);
            energy = ADD(energy, MUL(LOAD(a), avg));
            enstrophy = ADD(enstrophy, MUL(LOAD(b), avg));
        }
        for (; i < end; ++i)
            cell(in, out, i, p);
    }
    int64_t partial[MOMENTS][LANES];
    SAVE(partial[MASS], mass);
    SAVE(partial[ENERGY], energy);
    SAVE(partial[ENSTROPHY], enstrophy);
    for (int j = 0; j < MOMENTS; ++j)
        for (int k = 0; k < LANES; ++k)
            out->sum[j] += partial[j][k];
}

static TARGET void BATCH(size_t n, const Waves *in, Dispersion *out)
{
    size_t i = 0;
    for (; i + LANES <= n; i += LANES) {
        V x = LOAD(in->x+i), y = LOAD(in->y+i), b = LOAD(in->b+i);
        V xx = MUL(x,x), c = ADD(MUL(y,y), LOAD(in->g+i));
        V d = ADD(xx,c);
        V g = MUL(MUL(b,LOAD(in->l+i)), SUB(xx,c));
        SAVE(out->wn+i, SUB(ZERO,MUL(b,x)));
        SAVE(out->wd+i, d);
        SAVE(out->gn+i, g);
        SAVE(out->gd+i, MUL(d,d));
        SAVE(out->sign+i, SIGN(g));
    }
    for (; i < n; ++i)
        wave(i, in, out);
}
#undef TARGET
#undef GRID
#undef BATCH
#undef V
#undef LANES
#undef LOAD
#undef SAVE
#undef ZERO
#undef ADD
#undef SUB
#undef MUL
#undef POS
#undef SIGN
