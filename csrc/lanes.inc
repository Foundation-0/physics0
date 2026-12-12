/* One schedule for all widths. MUL uses signed low 32-bit operands and
 * a full 64-bit product. The preflight bounds in qc_apply make this exact. */
#if WIDTH == 8
#define TARGET __attribute__((target("avx512f")))
#define NAME(f) f##_8
#define V __m512i
#define LOAD32(p) _mm512_cvtepi32_epi64(_mm256_loadu_si256((const __m256i_u *)(p)))
#define LOAD64(p) _mm512_loadu_si512(p)
#define STORE(p, x) _mm512_storeu_si512(p, x)
#define SPLAT _mm512_set1_epi64
#define ADD _mm512_add_epi64
#define SUB _mm512_sub_epi64
#define MUL _mm512_mul_epi32
#define SAME(x, y) (_mm512_cmpeq_epi64_mask(x, y) == 255)
#elif WIDTH == 4
#define TARGET __attribute__((target("avx2")))
#define NAME(f) f##_4
#define V __m256i
#define LOAD32(p) _mm256_cvtepi32_epi64(_mm_loadu_si128((const __m128i_u *)(p)))
#define LOAD64(p) _mm256_loadu_si256((const __m256i_u *)(p))
#define STORE(p, x) _mm256_storeu_si256((__m256i_u *)(p), x)
#define SPLAT _mm256_set1_epi64x
#define ADD _mm256_add_epi64
#define SUB _mm256_sub_epi64
#define MUL _mm256_mul_epi32
#define SAME(x, y) (_mm256_movemask_epi8(_mm256_cmpeq_epi64(x, y)) == -1)
#else
#if defined(__GNUC__) && !defined(__clang__)
#define TARGET __attribute__((optimize("no-tree-vectorize,no-tree-loop-distribute-patterns")))
#else
#define TARGET
#endif
#define NAME(f) f##_1
#define V int64_t
#define LOAD32(p) ((int64_t)*(p))
#define LOAD64(p) (*(p))
#define STORE(p, x) (*(p) = (x))
#define SPLAT(x) ((int64_t)(x))
#define ADD(x, y) ((x) + (y))
#define SUB(x, y) ((x) - (y))
#define MUL(x, y) ((x) * (y))
#define SAME(x, y) ((x) == (y))
#endif

/* Compute one row at a time. All temporaries have constant, bounded size.
 * Return the first unprocessed batch index for scalar tail handling. */
static TARGET int NAME(apply)(int n, int nk, int batch, const int32_t *ks,
                              const int32_t *rho, int64_t *out, int t)
{
    for (; t <= batch - WIDTH; t += WIDTH) {
        for (int i = 0; i < n; i++) {
            V yr[QC_MAX_N], yi[QC_MAX_N];
            for (int j = 0; j < n; j++) {
                yr[j] = SPLAT(0);
                yi[j] = SPLAT(0);
            }
            for (int h = 0; h < nk; h++) {
                const int32_t *k = ks + 2 * h * n * n;
                V xr[QC_MAX_N], xi[QC_MAX_N];
                /* X = K rho */
                for (int c = 0; c < n; c++) {
                    V r = SPLAT(0), s = SPLAT(0);
                    for (int l = 0; l < n; l++) {
                        const int32_t *p = rho + 2 * (l * n + c) * batch + t;
                        V a = SPLAT(k[2 * (i * n + l)]);
                        V b = SPLAT(k[2 * (i * n + l) + 1]);
                        V u = LOAD32(p), v = LOAD32(p + batch);
                        r = ADD(r, SUB(MUL(a, u), MUL(b, v)));
                        s = ADD(s, ADD(MUL(a, v), MUL(b, u)));
                    }
                    xr[c] = r;
                    xi[c] = s;
                }
                /* Y += X K^dagger */
                for (int j = 0; j < n; j++) {
                    V r = yr[j], s = yi[j];
                    for (int c = 0; c < n; c++) {
                        V a = SPLAT(k[2 * (j * n + c)]);
                        V b = SPLAT(k[2 * (j * n + c) + 1]);
                        r = ADD(r, ADD(MUL(xr[c], a), MUL(xi[c], b)));
                        s = ADD(s, SUB(MUL(xi[c], a), MUL(xr[c], b)));
                    }
                    yr[j] = r;
                    yi[j] = s;
                }
            }
            for (int j = 0; j < n; j++) {
                int64_t *p = out + 2 * (i * n + j) * batch + t;
                STORE(p, yr[j]);
                STORE(p + batch, yi[j]);
            }
        }
    }
    return t;
}

/* Complex components move together. No conjugation is needed. */
static TARGET int NAME(pt)(int n, int b, int batch,
                           const int64_t *in, int64_t *out, int start)
{
    int end = start + (2 * batch - start) / WIDTH * WIDTH;
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            int delta = j % b - i % b;
            int src = 2 * ((i + delta) * n + (j - delta)) * batch;
            int dst = 2 * (i * n + j) * batch;
            for (int t = start; t < end; t += WIDTH)
                STORE(out + dst + t, LOAD64(in + src + t));
        }
    }
    return end;
}

static TARGET int NAME(trace)(int n, int batch, const int64_t *in,
                              int64_t expected, int t)
{
    for (; t <= batch - WIDTH; t += WIDTH) {
        V r = SPLAT(0), s = SPLAT(0);
        for (int i = 0; i < n; i++) {
            const int64_t *p = in + 2 * (i * n + i) * batch + t;
            r = ADD(r, LOAD64(p));
            s = ADD(s, LOAD64(p + batch));
        }
        if (!SAME(r, SPLAT(expected)) || !SAME(s, SPLAT(0)))
            return QC_MISMATCH;
    }
    return t;
}

#undef WIDTH
#undef NAME
#undef TARGET
#undef V
#undef LOAD32
#undef LOAD64
#undef STORE
#undef SPLAT
#undef ADD
#undef SUB
#undef MUL
#undef SAME
