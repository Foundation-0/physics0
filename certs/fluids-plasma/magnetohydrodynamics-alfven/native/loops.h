/* Included once per instruction set by kernels.c. i is the lower corner,
   j and k are the periodic +y and +z neighbors. */
#define JOIN(a, b) a ## _ ## b
#define SUFFIX(a, b) JOIN(a, b)
#define FN(a) SUFFIX(a, TAG)
#define DIFF(f, n) SUB(LOAD((f) + (n)), LOAD((f) + i))

static TARGET inline void FN(induce)(const Grid *g, Faces *f,
                                     size_t i, size_t j, size_t k)
{
    V x = SUB(LOAD(f->b[0] + i), DIFF(g->e[2], j));
    V y = ADD(LOAD(f->b[1] + i), DIFF(g->e[2], i + 1));
    if (g->nz > 1) {
        x = ADD(x, DIFF(g->e[1], k));
        y = SUB(y, DIFF(g->e[0], k));
    }
    V z = ADD(LOAD(f->b[2] + i), DIFF(g->e[0], j));
    STORE(f->b[2] + i, SUB(z, DIFF(g->e[1], i + 1)));
    STORE(f->b[0] + i, x);
    STORE(f->b[1] + i, y);
}

static TARGET inline void FN(flux)(const Grid *g, Faces *f,
                                   size_t i, size_t j, size_t k)
{
    V net = ADD(DIFF(f->b[0], i + 1), DIFF(f->b[1], j));
    if (g->nz > 1)
        net = ADD(net, DIFF(f->b[2], k));
    STORE(f->div + i, net);
}

static TARGET void FN(advance)(const Grid *g, Faces *f)
{
    const size_t row = g->nx + 1, slab = g->ny * row;
    /* Finish all face updates before measuring any net flux. */
    for (int stage = 0; stage < 2; ++stage) {
        for (size_t z = 0; z < g->nz; ++z) {
            for (size_t y = 0; y < g->ny; ++y) {
                size_t i = z * slab + y * row;
                size_t j = y + 1 < g->ny ? i + row : z * slab;
                size_t k = z + 1 < g->nz ? i + slab : y * row;
                const size_t end = i + g->nx;
                for (; i + WIDTH <= end; i += WIDTH, j += WIDTH, k += WIDTH) {
                    if (stage == 0)
                        FN(induce)(g, f, i, j, k);
                    else
                        FN(flux)(g, f, i, j, k);
                }
#if WIDTH > 1
                for (; i < end; ++i, ++j, ++k) {
                    if (stage == 0)
                        induce_scalar(g, f, i, j, k);
                    else
                        flux_scalar(g, f, i, j, k);
                }
#endif
                if (stage == 0)
                    f->b[0][end] = f->b[0][end - g->nx];
            }
        }
    }
}

static TARGET inline void FN(certify)(Batch *batch, size_t i)
{
    V m = LOAD(batch->in[M] + i);
    V plus = ZERO, minus = ZERO, hc = ZERO;
    for (int axis = 0; axis < 3; ++axis) {
        V v = LOAD(batch->in[VX + axis] + i);
        V b = LOAD(batch->in[BX + axis] + i);
        V mv = MUL(m, v);
        V p = ADD(mv, b), q = SUB(mv, b);
        plus = ADD(plus, MUL(p, p));
        minus = ADD(minus, MUL(q, q));
        hc = ADD(hc, MUL(v, b));
    }
    STORE(batch->out[PLUS] + i, plus);
    STORE(batch->out[MINUS] + i, minus);
    STORE(batch->out[ENERGY2] + i, HALF(ADD(plus, minus)));
    STORE(batch->out[HC] + i, hc);

    V a = LOAD(batch->in[A2] + i), b = LOAD(batch->in[B2] + i);
    V s = LOAD(batch->in[SIN] + i), d = LOAD(batch->in[DEN] + i);
    V gap = MUL(SUB(a, b), d);
    V term = MUL(MUL(a, s), MUL(b, s));
    V twice = ADD(term, term);
    STORE(batch->out[DELTA] + i, ADD(MUL(gap, gap), ADD(twice, twice)));
}

static TARGET void FN(evaluate)(Batch *batch)
{
    size_t i = 0;
    for (; i + WIDTH <= batch->n; i += WIDTH)
        FN(certify)(batch, i);
#if WIDTH > 1
    for (; i < batch->n; ++i)
        certify_scalar(batch, i);
#endif
}

#undef FN
#undef JOIN
#undef SUFFIX
#undef DIFF
#undef TAG
#undef TARGET
#undef WIDTH
#undef V
#undef LOAD
#undef STORE
#undef ADD
#undef SUB
#undef MUL
#undef HALF
#undef ZERO
