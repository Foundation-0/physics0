/* Instantiate once per vector width. MUL forms a signed 64-bit product
   of two signed low halves. The input bounds in verify.c apply at every
   multiplication, including the determinant and final recurrence step. */
static TARGET void NAME(product)(const Inputs *x, Batch *restrict z, size_t j, size_t end)
{
    const size_t width = sizeof(V) / sizeof(int64_t);
    for (; j + width <= end; j += width) {
        V a[8], b[8], c[8];
        for (int k = 0; k < 8; ++k) {
            a[k] = LOAD(x->left.col[k] + j);
            b[k] = LOAD(x->right.col[k] + j);
        }
        for (int r = 0; r <= 4; r += 4) {
            for (int s = 0; s <= 2; s += 2) {
                c[r+s] = ADD(SUB(MUL(a[r], b[s]), MUL(a[r+1], b[s+1])),
                             SUB(MUL(a[r+2], b[s+4]), MUL(a[r+3], b[s+5])));
                c[r+s+1] = ADD(ADD(MUL(a[r], b[s+1]), MUL(a[r+1], b[s])),
                               ADD(MUL(a[r+2], b[s+5]), MUL(a[r+3], b[s+4])));
            }
        }
        V d = MUL(LOAD(x->left.col[DEN] + j), LOAD(x->right.col[DEN] + j));
        V re = SUB(SUB(MUL(c[AR], c[DR]), MUL(c[AI], c[DI])),
                   SUB(MUL(c[BR], c[CR]), MUL(c[BI], c[CI])));
        V im = SUB(ADD(MUL(c[AR], c[DI]), MUL(c[AI], c[DR])),
                   ADD(MUL(c[BR], c[CI]), MUL(c[BI], c[CR])));
        for (int k = 0; k < 8; ++k)
            STORE(z->col[k] + j, c[k]);
        STORE(z->col[DEN] + j, d);
        STORE(z->col[DEF_RE] + j, SUB(re, MUL(d, d)));
        STORE(z->col[DEF_IM] + j, im);
    }
    if (j < end)
        product_scalar(x, z, j, end);
}

static TARGET void NAME(bloch)(const Inputs *x, Batch *restrict z, size_t j, size_t end)
{
    const size_t width = sizeof(V) / sizeof(int64_t);
    for (; j + width <= end; j += width) {
        V t = LOAD(x->trace + j), d = LOAD(x->scale + j);
        V d2 = MUL(d, d), twice = ADD(d2, d2);
        V disc = SUB(ADD(twice, twice), MUL(t, t));
        V prev = ZERO, cur = ONE;
        for (unsigned k = 0; k < x->degree; ++k) {
            V next = SUB(MUL(t, cur), MUL(d2, prev));
            prev = cur;
            cur = next;
        }
        STORE(z->col[POLY] + j, cur);
        STORE(z->col[DISC] + j, disc);
        STORE(z->col[BAND] + j, SUB(NEGATIVE(SUB(ZERO, disc)), NEGATIVE(disc)));
    }
    if (j < end)
        bloch_scalar(x, z, j, end);
}

#undef TARGET
#undef NAME
#undef V
#undef LOAD
#undef STORE
#undef ZERO
#undef ONE
#undef ADD
#undef SUB
#undef MUL
#undef NEGATIVE
