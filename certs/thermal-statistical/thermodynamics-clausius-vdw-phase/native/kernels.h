/* SPDX-License-Identifier: Apache-2.0 */
/* Included once per vector width. Each signed 64-bit lane holds a
   sign-extended 32-bit factor or the full 64-bit product. */
#if LANES == 4
#define ATTR __attribute__((target("avx2")))
#define NAME avx2
#define V __m256i
#define C _mm256_set1_epi64x
#define LOAD(col) _mm256_loadu_si256((const void *)(s->col+i))
#define STORE(f,v) _mm256_storeu_si256((void *)(out->field[f]+i), v)
#define ADD _mm256_add_epi64
#define SUB _mm256_sub_epi64
#define MUL _mm256_mul_epi32
#define FLAG(x,y,bit) _mm256_andnot_si256(_mm256_cmpeq_epi64(x,y), C(bit))
#define SGN(x) SUB(_mm256_cmpgt_epi64(C(0),x), _mm256_cmpgt_epi64(x,C(0)))
#elif LANES == 8
#define ATTR __attribute__((target("avx512f")))
#define NAME avx512f
#define V __m512i
#define C _mm512_set1_epi64
#define LOAD(col) _mm512_loadu_si512(s->col+i)
#define STORE(f,v) _mm512_storeu_si512(out->field[f]+i, v)
#define ADD _mm512_add_epi64
#define SUB _mm512_sub_epi64
#define MUL _mm512_mul_epi32
#define FLAG(x,y,bit) _mm512_maskz_set1_epi64(_mm512_cmpneq_epi64_mask(x,y), bit)
#define SGN(x) SUB(_mm512_maskz_set1_epi64(_mm512_cmpgt_epi64_mask(x,C(0)),1), \
                   _mm512_maskz_set1_epi64(_mm512_cmpgt_epi64_mask(C(0),x),1))
#else
#error Invalid lane count
#endif

static ATTR void NAME(const Samples *s, Results *out, size_t count)
{
    size_t i = 0;
    for (; i + LANES <= count; i += LANES) {
        const V n = LOAD(n), d = LOAD(d), h = LOAD(h), k = LOAD(k);
        const V gap = SUB(MUL(C(3),n),d), nn = MUL(n,n);
        const V den = MUL(MUL(gap,k),nn);
        const V repulsion = MUL(MUL(MUL(C(8),h),d),nn);
        const V attraction = MUL(MUL(C(3),gap),MUL(k,MUL(d,d)));
        STORE(EOS, SUB(MUL(LOAD(u),den),MUL(LOAD(w),SUB(repulsion,attraction))));
        const V left = MUL(MUL(gap,gap),MUL(d,k));
        const V right = MUL(MUL(C(4),h),MUL(n,nn));
        const V slope = SUB(left,right);
        STORE(SPIN, SGN(slope));

        const V x = LOAD(x), y = LOAD(y), diff = SUB(x,y);
        const V three_x = MUL(C(3),x);
        const V num = SUB(MUL(MUL(x,x),SUB(MUL(C(9),y),three_x)),
                          MUL(MUL(MUL(C(3),y),y),SUB(three_x,y)));
        STORE(CUBIC, num);
        STORE(ERROR, ADD(num,MUL(MUL(C(3),diff),MUL(diff,diff))));
        STORE(SIGN, SGN(num));

        const V a = LOAD(a), b = LOAD(b), g = LOAD(g), z = LOAD(z), q = LOAD(q);
        const V twice_b = ADD(b,b);
        const V ab = ADD(FLAG(a,C(0),1),FLAG(twice_b,q,2));
        const V gz = ADD(FLAG(g,q,4),FLAG(z,MUL(C(3),q),8));
        const V rushbrooke = FLAG(ADD(ADD(a,g),twice_b),ADD(q,q),16);
        const V widom = FLAG(MUL(g,q),MUL(b,SUB(z,q)),32);
        STORE(LAWS, ADD(ADD(ab,gz),ADD(rushbrooke,widom)));
    }
    scalar_range(s, out, i, count);
}

#undef SGN
#undef FLAG
#undef MUL
#undef SUB
#undef ADD
#undef STORE
#undef LOAD
#undef C
#undef V
#undef NAME
#undef ATTR
