#include "relations.h"

const char *field(const record *r, const char *name)
{
    for (size_t i = 0; i < r->count; ++i)
        if (!strcmp(r->names[i], name))
            return r->values[i];
    return "";
}

/* Twice the cross term coefficient is b+c, even for a nonreciprocal L. */
static rat form(rat a, rat sum, rat d, rat x, rat y)
{
    rat diagonal = qadd(qmul(qmul(a, x), x), qmul(qmul(d, y), y));
    return qadd(diagonal, qmul(sum, qmul(x, y)));
}

static int check_transport(const record *r)
{
    rat a = IN(l11), b = IN(l12), c = IN(l21), d = IN(l22);
    rat x = IN(x1), y = IN(x2), sum = qadd(b, c);
    rat h = OUT(symmetric_offdiag), det = OUT(symmetric_det);
    rat zero = qi(0), two = qi(2);
    int reciprocal = EQ(b, c);

    if (IS(casimir)) {
        REQUIRE(qvalid(IN(field)) && !EQ(IN(field), zero));
        REQUIRE(qvalid(IN(m11)) && qvalid(IN(m12)) && qvalid(IN(m21)) && qvalid(IN(m22)));
        reciprocal = EQ(a, IN(m11)) && EQ(c, IN(m12)) && EQ(b, IN(m21)) && EQ(d, IN(m22));
    }
    REQUIRE(!strcmp(field(r, "out.reciprocal"), reciprocal ? "yes" : "no"));
    REQUIRE(EQ(qmul(two, h), sum));
    REQUIRE(EQ(qmul(qi(4), qsub(qmul(a, d), det)), qmul(sum, sum)));
    REQUIRE(EQ(OUT(j1), qadd(qmul(a, x), qmul(b, y))));
    REQUIRE(EQ(OUT(j2), qadd(qmul(c, x), qmul(d, y))));
    REQUIRE(EQ(OUT(sigma), form(a, sum, d, x, y)));

    /* Reconstruct the symmetric matrix from the claimed factors. */
    if (!EQ(a, zero) || EQ(h, zero)) {
        rat first = OUT(d1), second = OUT(d2), ell = OUT(ell);
        REQUIRE(EQ(first, a) && EQ(qmul(first, ell), h));
        REQUIRE(EQ(qadd(second, qmul(ell, h)), d));
        if (EQ(a, zero))
            REQUIRE(EQ(ell, zero));
    }
    int negative = LT(a, zero) || LT(d, zero) || LT(det, zero);
    int strict = !negative && GT(det, zero);
    if (negative) {
        rat u = OUT(witness_x1), v = OUT(witness_x2), w = OUT(witness_sigma);
        REQUIRE(LT(w, zero) && EQ(w, form(a, sum, d, u, v)));
    } else {
        REQUIRE(!LT(OUT(sigma), zero));
    }
    if (!reciprocal)
        return STATUS(reciprocity_violation);
    if (negative)
        return STATUS(negative_production);
    if (!strict)
        return STATUS(semidefinite);

    if (EQ(b, c)) {
        rat coupling = OUT(coupling_squared), zt = OUT(zt);
        REQUIRE(LT(coupling, qi(1)));
        REQUIRE(EQ(qmul(coupling, qmul(a, d)), qmul(b, b)));
        REQUIRE(EQ(qmul(zt, det), qmul(b, b)));
    }
    return STATUS(positive_definite);
}

int tc_relations(const char *kind, size_t count,
                 const char *const *names, const char *const *values)
{
    REQUIRE(kind && count && count <= 64 && names && values);
    for (size_t i = 0; i < count; i++) {
        REQUIRE(names[i] && values[i]);
        for (size_t j = 0; j < i; j++)
            REQUIRE(strcmp(names[i], names[j]) != 0);
    }
    const record row = {kind, count, names, values};
    const record *r = &row;
    if (IS(onsager) || IS(casimir))
        return check_transport(r);
    if (IS(van_der_waals) || IS(ideal_gas) || IS(regular_solution))
        return check_stability(r);
    return check_cycles(r);
}
