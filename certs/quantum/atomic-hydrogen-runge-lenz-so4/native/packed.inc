/*
 * Instantiate once per instruction set. MUL multiplies signed low halves
 * of 64-bit lanes to full 64-bit products. For d<=32, |p_i|<=4, mk<=6,
 * |L_i|<=256, |B_i|<=65728, L^2<=196608, |d Q|<=49152. For levels
 * <=1000, squares and their differences are <=10^6. Thus every MUL
 * operand fits int32_t. Final products and sums stay in int64_t.
 */
#define READ(field) LOAD((const void *)&in->col[field][i])
#define WRITE(field, value) STORE((void *)&out->col[field][i], (value))
#define DOT3(x, y, z, u, v, w) ADD(ADD(MUL(x, u), MUL(y, v)), MUL(z, w))

TARGET static void LRL_FN(const Table *in, Table *out, size_t n)
{
    size_t i = 0;
    for (; i + LANES <= n; i += LANES) {
        V x = READ(RX), y = READ(RY), z = READ(RZ);
        V u = READ(PX), v = READ(PY), w = READ(PZ);
        V d = READ(RHO), mk = MUL(READ(MASS), READ(COUPLING));
        V lx = SUB(MUL(y, w), MUL(z, v));
        V ly = SUB(MUL(z, u), MUL(x, w));
        V lz = SUB(MUL(x, v), MUL(y, u));
        V bx = SUB(MUL(d, SUB(MUL(v, lz), MUL(w, ly))), MUL(mk, x));
        V by = SUB(MUL(d, SUB(MUL(w, lx), MUL(u, lz))), MUL(mk, y));
        V bz = SUB(MUL(d, SUB(MUL(u, ly), MUL(v, lx))), MUL(mk, z));
        V q = SUB(MUL(d, DOT3(u, v, w, u, v, w)), ADD(mk, mk));
        V l2 = DOT3(lx, ly, lz, lx, ly, lz), scale = MUL(d, mk);
        WRITE(LX, lx);
        WRITE(LY, ly);
        WRITE(LZ, lz);
        WRITE(BX, bx);
        WRITE(BY, by);
        WRITE(BZ, bz);
        WRITE(DOT, DOT3(bx, by, bz, lx, ly, lz));
        WRITE(B_SQUARED, DOT3(bx, by, bz, bx, by, bz));
        WRITE(ENERGY_SIDE, ADD(MUL(scale, scale), MUL(MUL(d, q), l2)));
    }
    lrl_tail(in, out, i, n);
}

TARGET static void RITZ_FN(const Table *in, Table *out, size_t n)
{
    size_t i = 0;
    for (; i + LANES <= n; i += LANES) {
        V a = READ(LOW), b = READ(MID), c = READ(HIGH);
        V aa = MUL(a, a), bb = MUL(b, b), cc = MUL(c, c);
        V ab = SUB(bb, aa), bc = SUB(cc, bb), ac = SUB(cc, aa);
        WRITE(N_AB, ab);
        WRITE(D_AB, MUL(aa, bb));
        WRITE(N_BC, bc);
        WRITE(D_BC, MUL(bb, cc));
        WRITE(N_AC, ac);
        WRITE(D_AC, MUL(aa, cc));
        WRITE(RITZ_SUM, ADD(MUL(ab, cc), MUL(bc, aa)));
        WRITE(RITZ_DIRECT, MUL(ac, bb));
    }
    ritz_tail(in, out, i, n);
}

#undef READ
#undef WRITE
#undef DOT3
#undef TARGET
#undef LANES
#undef LRL_FN
#undef RITZ_FN
#undef V
#undef LOAD
#undef STORE
#undef ADD
#undef SUB
#undef MUL
