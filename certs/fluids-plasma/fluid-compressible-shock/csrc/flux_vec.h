/*
 * Included once per ISA from flux.c. No integer division or floating
 * point conversion in the vector loops. MUL widens signed low words
 * from 32 to 64 bits. Its operands are bounded by the state contract.
 */
#if VECTOR_BITS == 256
#define V __m256i
#define LOAD(p) _mm256_loadu_si256((const __m256i_u *)(p))
#define STORE(p, x) _mm256_storeu_si256((__m256i_u *)(p), x)
#define C(x) _mm256_set1_epi64x(x)
#define ADD _mm256_add_epi64
#define SUB _mm256_sub_epi64
#define MUL _mm256_mul_epi32
#define SHL _mm256_slli_epi64
#define SHR _mm256_srli_epi64
#define LT(x, y) _mm256_cmpgt_epi64(y, x)
#define OR _mm256_or_si256
#define ANY(x) (!_mm256_testz_si256(x, x))
/* Bias before a logical shift to implement floor division for signed
 * inputs with magnitude below 2^48. */
#define FLOOR(x, b) SUB(SHR(ADD(x, C(INT64_C(1) << 48)), b), C(INT64_C(1) << (48 - (b))))
__attribute__((target("avx2")))
static bool avx2(Grid *g)
#else
#define V __m512i
#define LOAD(p) _mm512_loadu_si512(p)
#define STORE(p, x) _mm512_storeu_si512(p, x)
#define C(x) _mm512_set1_epi64(x)
#define ADD _mm512_add_epi64
#define SUB _mm512_sub_epi64
#define MUL _mm512_mul_epi32
#define SHL _mm512_slli_epi64
#define SHR _mm512_srli_epi64
#define LT(x, y) _mm512_maskz_set1_epi64(_mm512_cmplt_epi64_mask(x, y), -1)
#define OR _mm512_or_si512
#define ANY(x) _mm512_test_epi64_mask(x, x)
#define FLOOR _mm512_srai_epi64
__attribute__((target("avx512f")))
static bool avx512f(Grid *g)
#endif
{
    enum { lanes = VECTOR_BITS / 64 };
    size_t n = g->n, end = n - n % lanes;
    if (g->dim == 1) {
        for (size_t i = 0; i < end; i += lanes) {
            V u = LOAD(&g->u[0][i]);
            STORE(&g->f[0][i], SHR(MUL(u, u), 17));
        }
    } else {
        for (size_t i = 0; i < end; i += lanes) {
            V r = LOAD(&g->u[0][i]);
            V m = LOAD(&g->u[1][i]);
            V e = LOAD(&g->u[2][i]);

            /* Reciprocal of d = r/Q in [1,2], scaled by B = 2^30.
             * x0 = (3-d)/2 has |1-d*x0| <= 1/8. Each Newton
             * iteration squares the residual with at most 4/B
             * additional error from truncation. After three iterations
             * the residual is below 2^-23, so |m/r| <= 1 guarantees
             * the integer quotient is at most one unit off.
             */
            V x = SUB(C(3 << 29), SHL(r, 13));
            for (int j = 0; j < 3; ++j) {
                V correction = SUB(C(INT64_C(2) << 30), SHR(MUL(r, x), 16));
                x = SHR(MUL(x, correction), 30);
            }
            V v = FLOOR(MUL(m, x), 30);
            V rem = SUB(SHL(m, 16), MUL(v, r));
            /* True comparisons are all ones, i.e. signed -1. */
            v = ADD(v, LT(rem, C(0)));
            v = SUB(v, LT(SUB(r, C(1)), rem));

            V kinetic = SHR(MUL(m, v), 17);
            V enthalpy = SUB(ADD(e, e), kinetic);
            STORE(&g->f[0][i], m);
            STORE(&g->f[1][i], ADD(e, kinetic));
            STORE(&g->f[2][i], FLOOR(MUL(enthalpy, v), 16));
        }
    }
    for (size_t i = end; i < n; ++i)
        physical(g, i);

    for (int k = 0; k < g->dim; ++k) {
        int64_t *u = g->u[k], *f = g->f[k];
        u[n] = u[0];
        f[n] = f[0];
        for (size_t i = 0; i < end; i += lanes) {
            V jump = SUB(LOAD(u + i), LOAD(u + i + 1));
            V sum = ADD(LOAD(f + i), LOAD(f + i + 1));
            STORE(f + i, FLOOR(ADD(sum, SHL(jump, 2)), 4));
        }
        for (size_t i = end; i < n; ++i)
            f[i] = transfer(u, f, i);
        close_faces(g, f);
        for (size_t i = 0; i < end; i += lanes) {
            V net = SUB(LOAD(f + i - 1), LOAD(f + i));
            STORE(u + i, ADD(LOAD(u + i), net));
        }
        for (size_t i = end; i < n; ++i)
            u[i] += (f - 1)[i] - f[i];
    }

    V bad = C(0);
    for (size_t i = 0; i < end; i += lanes) {
        V r = LOAD(&g->u[0][i]);
        if (g->dim == 1) {
            bad = OR(bad, OR(LT(r, C(-4 * Q)), LT(C(4 * Q), r)));
        } else {
            V m = LOAD(&g->u[1][i]), e = LOAD(&g->u[2][i]);
            bad = OR(bad, OR(LT(r, C(Q)), LT(C(2 * Q), r)));
            bad = OR(bad, OR(LT(m, SUB(C(0), r)), LT(r, m)));
            bad = OR(bad, OR(LT(e, C(1)), LT(C(2 * Q), e)));
            V twice_r_e = SHL(MUL(r, e), 1);
            bad = OR(bad, LT(SUB(twice_r_e, C(1)), MUL(m, m)));
        }
    }
    if (ANY(bad))
        return false;
    for (size_t i = end; i < n; ++i)
        if (!valid(g, i))
            return false;
    return true;
}
#undef V
#undef LOAD
#undef STORE
#undef C
#undef ADD
#undef SUB
#undef MUL
#undef SHL
#undef SHR
#undef LT
#undef OR
#undef ANY
#undef FLOOR
