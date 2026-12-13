/*
 * Generate both instruction widths from one stencil. MUL widens signed
 * low halves to exact 64-bit products. See README.md for operand bounds.
 */
TARGET static void MAC(const Grid *g, GridResult *r, int n)
{
    int stop = n - n % WIDTH;
    for (int j = 0; j < NY; ++j) {
        int top = (j + 1) % NY, bottom = (j + NY - 1) % NY;
        for (int i = 0; i < NX; ++i) {
            int right = (i + 1) % NX, left = (i + NX - 1) % NX;
            for (int k = 0; k < stop; k += WIDTH) {
                V x = LOAD(g->sx), y = LOAD(g->sy);
                V u = LOAD(g->u[j][i]), v = LOAD(g->v[j][i]), p = LOAD(g->p[j][i]);
                V div = ADD(MUL(x, SUB(u, LOAD(g->u[j][left]))),
                            MUL(y, SUB(v, LOAD(g->v[bottom][i]))));
                V curl = SUB(MUL(x, SUB(LOAD(g->v[j][right]), v)),
                             MUL(y, SUB(LOAD(g->u[top][i]), u)));
                V gx = MUL(x, SUB(LOAD(g->p[j][right]), p));
                V gy = MUL(y, SUB(LOAD(g->p[top][i]), p));
                V adj = ADD(ADD(MUL(u, gx), MUL(v, gy)), MUL(p, div));
                STORE(r->div[j][i], div);
                STORE(r->curl[j][i], curl);
                STORE(r->adjoint[j][i], adj);
            }
        }
    }
    if (stop < n)
        mac_range(g, r, stop, n);
}

TARGET static void FLOW(const Profile *f, ProfileResult *r, int n)
{
    int stop = n - n % WIDTH;
    for (int j = 0; j < N; ++j) {
        for (int k = 0; k < stop; k += WIDTH) {
            V previous = j ? LOAD(r->flux[j-1]) : ZERO();
            V u = LOAD(f->u[j]);
            V next = LOAD(f->u[j+1]);
            V slope = SUB(next, u), source = LOAD(f->source[j]);
            V flux = MUL(LOAD(f->conductivity[j]), slope);
            STORE(r->flux[j], flux);
            STORE(r->momentum[j], ADD(SUB(flux, previous), source));
            STORE(r->loss[j], MUL(flux, slope));
            STORE(r->work[j], MUL(source, u));
        }
    }
    if (stop < n)
        flow_range(f, r, stop, n);
}

#undef V
#undef WIDTH
#undef MAC
#undef FLOW
#undef TARGET
#undef LOAD
#undef STORE
#undef ADD
#undef SUB
#undef MUL
#undef ZERO
