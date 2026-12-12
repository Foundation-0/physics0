/* Instantiated for each vector width. Each lane carries a whole independent
   slab or enclosure. Reduce neither fractions nor precision between cells. */
static TARGET void SWEEP(const Slab *s, Faces *f)
{
    int b = 0;
    for (; b + WIDTH <= LANES; b += WIDTH) {
        V m = READ(s->m), twice = ADD(m, m), x = READ(s->incident), y = x;
        V p = CONST(1), q = p;
        for (int i = 0; i < CELLS; ++i) {
            V t = READ(s->t[i]), ts = MUL(t, READ(s->source[i]));
            x = ADD(MUL(SUB(twice, t), x), MUL(ADD(ts, ts), p));
            y = ADD(MUL(m, y), MUL(ts, q));
            p = MUL(p, ADD(twice, t));
            q = MUL(q, ADD(m, t));
            WRITE(f->dd[i], x);
            WRITE(f->step[i], y);
            WRITE(f->dden[i], p);
            WRITE(f->sden[i], q);
            WRITE(f->negative[i], SIGNBIT(x));
        }
    }
    for (; b < LANES; ++b)
        scalar_slab(s, f, b);
}

static TARGET void BALANCE(const Box *x, Balance *y, int n)
{
    int b = 0;
    for (; b + WIDTH <= LANES; b += WIDTH) {
        V net = CONST(0);
        for (int i = 0; i < n; ++i) {
            V dot = CONST(0);
            for (int j = 0; j < n; ++j)
                dot = ADD(dot, MUL(READ(x->g[i][j]), READ(x->j[j])));
            V aj = MUL(READ(x->area[i]), READ(x->j[i]));
            V r = READ(x->r[i]);
            V mj = SUB(MUL(ADD(r, CONST(1)), aj), MUL(r, dot));
            V q = SUB(aj, dot);
            net = ADD(net, q);
            WRITE(y->q[i], q);
            WRITE(y->residual[i], SUB(mj, READ(x->eb[i])));
        }
        WRITE(y->net, net);
    }
    for (; b < LANES; ++b)
        scalar_box(x, y, n, b);
}

#undef TARGET
#undef SWEEP
#undef BALANCE
#undef WIDTH
#undef V
#undef READ
#undef WRITE
#undef CONST
#undef ADD
#undef SUB
#undef MUL
#undef SIGNBIT
