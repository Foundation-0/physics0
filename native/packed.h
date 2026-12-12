/* Instantiated once per supported register width in engine.c. */
#define ADD OP(add_epi64)
#define SUB OP(sub_epi64)
#define SHL OP(slli_epi64)
#define SHR OP(srli_epi64)
#define MUL32 OP(mul_epi32)
#define UMUL32 OP(mul_epu32)

/* Neither target requires a 64-bit lane multiply. For a = a0 + 2^32 a1
   and unsigned b < 2^32 the two partial products give a*b modulo 2^64.
   The proven signed range makes that bit pattern exact even for a < 0. */
static inline ISA V FN(scale)(V a, V b)
{
    return ADD(UMUL32(a, b), SHL(UMUL32(SHR(a, 32), b), 32));
}

static inline ISA V FN(conditional_negate)(V a, V mask)
{
    return SUB(XOR(a, mask), mask);
}

static ISA void FN(hermite)(const struct grid *g, struct result *r)
{
    const int64_t n = g->degree;
    const V zero = SET(0);
    for (size_t i = 0; i < g->count; i += LANES) {
        const V p = LOAD(g->p + i), q = LOAD(g->q + i);
        const V negative = GT(zero, p);
        const V a = SHL(FN(conditional_negate)(p, negative), 1);
        const V step = SHL(MUL32(q, q), 1);
        V older = zero, prev = zero, h = SET(1), b = zero;
        for (int64_t k = 0; k < n; ++k) {
            older = prev;
            prev = h;
            h = SUB(FN(scale)(prev, a), FN(scale)(older, b));
            b = ADD(b, step);
        }
        /* Parity restores the signs for negative p. Differentiation flips
           the parity, and a second differentiation restores it. */
        const V odd = n % 2 ? negative : zero;
        const V even = n % 2 ? zero : negative;
        const V first = FN(scale)(prev, SET(2 * n));
        const V second = FN(scale)(older, SET(4 * n * (n - 1)));
        STORE(r->x + i, FN(conditional_negate)(h, odd));
        STORE(r->y + i, FN(conditional_negate)(first, even));
        STORE(r->z + i, FN(conditional_negate)(second, odd));
    }
}

static ISA void FN(trace)(const struct grid *g, struct result *r)
{
    const V zero = SET(0), one = SET(1);
    for (size_t i = 0; i < g->count; i += LANES) {
        const V d = LOAD(g->p + i);
        V ba = zero, sum = zero, top = zero, error = zero;
        for (int k = 1; k <= 32; ++k) {
            /* k = level + 1. The lower product is the previous upper
               product. Both vanish beyond a lane's truncation. */
            const V interior = GT(d, SET(k));
            const V ab = AND(interior, SET(k));
            const V diagonal = SUB(ab, ba);
            sum = ADD(sum, diagonal);
            top = OR(top, AND(GT(zero, diagonal), diagonal));
            error = OR(error, AND(interior, SUB(diagonal, one)));
            ba = ab;
        }
        STORE(r->x + i, sum);
        STORE(r->y + i, top);
        STORE(r->z + i, error);
    }
}

static ISA void FN(squeeze)(const struct grid *g, struct result *r)
{
    for (size_t i = 0; i < g->count; i += LANES) {
        const V p = LOAD(g->p + i), q = LOAD(g->q + i);
        const V p2 = MUL32(p, p), q2 = MUL32(q, q);
        const V plus = ADD(p2, q2), minus = SUB(p2, q2);
        const V square = MUL32(plus, plus);
        STORE(r->x + i, SUB(square, MUL32(minus, minus)));
        STORE(r->y + i, SHL(MUL32(p2, q2), 2));
        STORE(r->z + i, square);
    }
}

#undef ADD
#undef SUB
#undef SET
#undef XOR
#undef SHL
#undef SHR
#undef MUL32
#undef UMUL32
#undef LANES
#undef V
#undef ISA
#undef FN
#undef OP
#undef LOAD
#undef STORE
#undef AND
#undef OR
#undef GT
