/* A lane holds one pattern with at most sixteen active bits. */
static ATTR inline WORD NAME(pop16)(WORD x)
{
    x -= SHR(x, 1) & SPLAT(0x5555);
    x = (x & SPLAT(0x3333)) + (SHR(x, 2) & SPLAT(0x3333));
    x = (x + SHR(x, 4)) & SPLAT(0x0f0f);
    return (x + SHR(x, 8)) & SPLAT(31);
}

/* Rotate the width-bit rows independently and mark disagreements. */
static ATTR inline WORD NAME(across)(WORD x, WORD first, WORD mask, int width)
{
    WORD left = ((x << 1) & (mask ^ first)) | (SHR(x, width - 1) & first);
    return x ^ left;
}

static ATTR void NAME(spins)(int width, const int64_t *bits, results *out)
{
    int sites = 4 * width, mask = (1 << sites) - 1;
    WORD first = SPLAT(mask / ((1 << width) - 1));
    for (size_t i = 0; i < BLOCK; i += LANES) {
        WORD x = LOAD(bits + i);
        WORD dx = NAME(across)(x, first, SPLAT(mask), width);
        WORD dy = x ^ (((x << width) & SPLAT(mask)) | SHR(x, 3 * width));
        WORD broken = NAME(pop16)(dx) + NAME(pop16)(dy);
        STORE(out->field[0] + i, (broken << 1) - SPLAT(2 * sites));
        STORE(out->field[1] + i, SPLAT(sites) - (NAME(pop16)(x) << 1));
    }
}

static ATTR void NAME(loops)(int width, const int64_t *horizontal, int seam, results *out)
{
    int mask = (1 << (4 * width)) - 1;
    WORD first = SPLAT(mask / ((1 << width) - 1));
    for (size_t i = 0; i < BLOCK; i += LANES) {
        WORD h = LOAD(horizontal + i);
        WORD s = NAME(across)(h, first, SPLAT(mask), width);
        /* Vertical edge bits must solve v[row] = s[row] XOR v[row-1].
           Parallel prefix XOR forces the first three rows. The chosen seam
           is the fourth row, so the last parity constraint remains a test. */
        WORD v = s ^ SPLAT(seam);
        v ^= v << width;
        v ^= v << (2 * width);
        v = (v & SPLAT((1 << (3 * width)) - 1)) | SPLAT(seam << (3 * width));
        WORD above = ((v << width) & SPLAT(mask)) ^ SPLAT(seam);
        STORE(out->field[0] + i, s ^ v ^ above);
        STORE(out->field[1] + i, NAME(pop16)(h) + NAME(pop16)(v));
    }
}

/* Unsigned partial products avoid requiring 64-bit vector multiply.
   All final products are nonnegative and fit signed 64-bit. */
static ATTR inline WORD NAME(small)(WORD x, WORD c)
{
#if LANES == 1
    return x * c;
#else
    return MUL32(x, c) + (MUL32(SHR(x, 32), c) << 32);
#endif
}

static ATTR inline WORD NAME(product)(WORD x, WORD y)
{
#if LANES == 1
    return x * y;
#else
    return NAME(small)(x, y) + (MUL32(x, SHR(y, 32)) << 32);
#endif
}

typedef struct {
    WORD diag, off, plus, minus;
} NAME(power);

static ATTR inline NAME(power) NAME(raise)(WORD d, WORD f, int n)
{
    NAME(power) t = {SPLAT(1), SPLAT(0), SPLAT(1), SPLAT(1)};
    for (int j = 0; j < n; ++j) {
        WORD diag = NAME(small)(t.diag, d) + NAME(small)(t.off, f);
        t.off = NAME(small)(t.diag, f) + NAME(small)(t.off, d);
        t.diag = diag;
        t.plus = NAME(small)(t.plus, d + f);
        t.minus = NAME(small)(t.minus, d - f);
    }
    return t;
}

static ATTR void NAME(algebra)(const couplings *x, int n, int r, results *out)
{
    for (size_t i = 0; i < x->count; i += LANES) {
        WORD p = LOAD(x->p + i), q = LOAD(x->q + i);
        /* Multiply T by pq to clear all denominators. */
        WORD d = MUL32(p, p), f = MUL32(q, q);
        NAME(power) a = NAME(raise)(d, f, r), b = NAME(raise)(d, f, n - r);
        WORD u = NAME(product)(a.diag, b.diag), v = NAME(product)(a.off, b.off);
        WORD z = (u + v) << 1, pair = (u - v) << 1;
        WORD z_spec = NAME(product)(a.plus, b.plus) + NAME(product)(a.minus, b.minus);
        WORD c_spec = NAME(product)(a.minus, b.plus) + NAME(product)(a.plus, b.minus);

        /* v=(d-f)/(d+f), w=v*=f/d. Clear the denominators of
           [2v/(1-v^2)] [2w/(1-w^2)] = 1. Both final factors fit
           32 bits since d,f < 1024, so their product uses MUL32. */
        WORD sum = d + f, diff = d - f;
        WORD lhs = MUL32(MUL32(sum, diff), MUL32(d, f)) << 2;
        WORD rhs = MUL32(MUL32(sum, sum) - MUL32(diff, diff), MUL32(d, d) - MUL32(f, f));
        WORD err = ((a.diag + a.off) ^ a.plus) | ((a.diag - a.off) ^ a.minus)
                 | ((b.diag + b.off) ^ b.plus) | ((b.diag - b.off) ^ b.minus)
                 | (z ^ z_spec) | (pair ^ c_spec) | (lhs ^ rhs);
        STORE(out->field[OPEN_Z] + i, a.diag + a.off);
        STORE(out->field[OPEN_PAIR] + i, a.diag - a.off);
        STORE(out->field[PARTITION] + i, z);
        STORE(out->field[CORRELATION] + i, pair);
        STORE(out->field[DUAL] + i, lhs);
        STORE(out->field[RESIDUAL] + i, err);
    }
}

#undef NAME
#undef ATTR
#undef WORD
#undef LANES
#undef SPLAT
#undef LOAD
#undef STORE
#undef SHR
#undef MUL32
