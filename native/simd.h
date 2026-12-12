/* Instantiate the vector kernel for four or eight 64-bit lanes.
 * MUL widens two unsigned 32-bit factors. The microstate products need
 * 64 by 32 bits, so accumulate both halves explicitly, without AVX-512DQ. */
#if LANES == 4
#define TARGET __attribute__((target("avx2")))
#define KERNEL avx2
#define WIDE wide4
#define V __m256i
#define MASK __m256i
#define SET(n) _mm256_set1_epi64x(n)
#define LOAD(field) _mm256_loadu_si256((const V *)(x->field + i))
#define SAVE(field, val) _mm256_storeu_si256((V *)(r->field + i), val)
#define ADD _mm256_add_epi64
#define SUB _mm256_sub_epi64
#define MAX32 _mm256_max_epu32
#define MUL _mm256_mul_epu32
#define SHR _mm256_srli_epi64
#define SHL _mm256_slli_epi64
#define EQ _mm256_cmpeq_epi64
#define GT(a,b) _mm256_cmpgt_epi64(_mm256_xor_si256((a), SET(INT64_MIN)), \
                                    _mm256_xor_si256((b), SET(INT64_MIN)))
#define FAIL(valid,bit) _mm256_andnot_si256((valid), SET(bit))
#elif LANES == 8
#define TARGET __attribute__((target("avx512f")))
#define KERNEL avx512f
#define WIDE wide8
#define V __m512i
#define MASK __mmask8
#define SET(n) _mm512_set1_epi64(n)
#define LOAD(field) _mm512_loadu_si512(x->field + i)
#define SAVE(field, val) _mm512_storeu_si512(r->field + i, val)
#define ADD _mm512_add_epi64
#define SUB _mm512_sub_epi64
#define MAX32 _mm512_max_epu32
#define MUL _mm512_mul_epu32
#define SHR _mm512_srli_epi64
#define SHL _mm512_slli_epi64
#define EQ _mm512_cmpeq_epi64_mask
#define GT _mm512_cmpgt_epu64_mask
#define FAIL(valid,bit) _mm512_maskz_set1_epi64((__mmask8)~(valid), bit)
#endif

TARGET static inline V WIDE(V x, V factor)
{
    return ADD(MUL(x, factor), SHL(MUL(SHR(x, 32), factor), 32));
}

TARGET static void KERNEL(const Batch *x, Result *r, size_t len)
{
    const V p = SET(x->p), n = SET(x->n), zero = SET(0), one = SET(1);
    size_t i = 0;
    for (; i + LANES <= len; i += LANES) {
        const V q = LOAD(q), plus = ADD(p, q), minus = SUB(p, q);
        const V scale = MUL(MUL(plus, minus), p);
        const V target = MUL(q, scale), q2 = MUL(q, q);
        const V a = LOAD(a), b = LOAD(b), c = LOAD(c);
        MASK ordered = GT(q, zero) & GT(p, q) & GT(b, a) & GT(c, b)
                     & EQ(MUL(a, plus), target) & EQ(MUL(b, p), target)
                     & EQ(MUL(c, minus), target)
                     & EQ(ADD(a, MUL(q2, minus)), b)
                     & EQ(ADD(b, MUL(q2, plus)), c);
        V errors = FAIL(ordered, ORDER);
        errors |= FAIL(GT(a, zero) & GT(scale, ADD(a, a)), HALF);
        const V u = LOAD(u), v = LOAD(v);
        errors |= FAIL(GT(u, zero) & GT(v, u) & EQ(MUL(p, u), MUL(q, v)), PAULI);

        const V vf = MUL(a, SUB(scale, a));
        const V vm = MUL(b, scale);
        const V vb = MUL(c, ADD(scale, c));
        SAVE(vf, vf);
        SAVE(vm, vm);
        SAVE(vb, vb);
        errors |= FAIL(EQ(ADD(vf, MUL(a, a)), LOAD(second_f)), VAR_F);
        errors |= FAIL(EQ(ADD(vm, MUL(b, b)), LOAD(second_m)), VAR_M);
        errors |= FAIL(EQ(ADD(vb, MUL(c, c)), LOAD(second_b)), VAR_B);

        const V g = LOAD(g);
        V fall = one, power = one, rise = one;
        for (unsigned j = 0; j < x->n; ++j) {
            /* Clamp each falling factor at zero. g and j fit in low words. */
            fall = WIDE(fall, SUB(MAX32(g, SET(j)), SET(j)));
            power = WIDE(power, g);
            rise = WIDE(rise, ADD(g, SET(j)));
        }
        SAVE(fall, fall);
        SAVE(power, power);
        SAVE(rise, rise);
        MASK bounds = x->n < 2 ? EQ(power, fall) & EQ(rise, power)
                                : GT(power, fall) & GT(rise, power);
        MASK wrong_zero = GT(n, g) ^ EQ(fall, zero);
        MASK counts = EQ(fall, LOAD(left)) & EQ(power, LOAD(center))
                    & EQ(rise, LOAD(right)) & bounds & ~wrong_zero;
        errors |= FAIL(counts, COUNTS);
        const V d = LOAD(d), mean = LOAD(mean);
        const V energy = MUL(ADD(d, SET(2)), mean);
        SAVE(energy, energy);
        errors |= FAIL(GT(mean, zero) & EQ(energy, MUL(d, LOAD(edge))), ENERGY);
        SAVE(errors, errors);
    }
    scalar_rows(x, r, i, len);
}

#undef TARGET
#undef KERNEL
#undef WIDE
#undef V
#undef MASK
#undef SET
#undef LOAD
#undef SAVE
#undef ADD
#undef SUB
#undef MAX32
#undef MUL
#undef SHR
#undef SHL
#undef EQ
#undef GT
#undef FAIL
