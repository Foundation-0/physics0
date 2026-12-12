#include "relations.h"

static rat power(rat x, int degree)
{
    rat result = qi(1);
    for (int i = 0; i < degree; ++i)
        result = qmul(result, x);
    return result;
}

/* A positive scale is unique once its integer power has been checked. */
static int gas_cycle(const record *r)
{
    rat g = IN(gamma), scale = OUT(scale), ratio = IN(ratio);
    rat cap = IS(otto) ? IN(cv) : IN(cp);
    rat t2 = OUT(t2), t4 = OUT(t4), recovered = OUT(recovered);
    int p, q;
    if (EQ(qmul(g, qi(3)), qi(5))) {
        p = 5;
        q = 3;
    } else if (EQ(qmul(g, qi(5)), qi(7))) {
        p = 7;
        q = 5;
    } else {
        REQUIRE(EQ(qmul(g, qi(3)), qi(4)));
        p = 4;
        q = 3;
    }
    REQUIRE(GT(scale, qi(1)) && GT(ratio, qi(1)) && GT(cap, qi(0)));
    REQUIRE(EQ(power(scale, IS(otto) ? q : p), power(ratio, p - q)));
    REQUIRE(EQ(t2, qmul(IN(tc), scale)) && EQ(qmul(t4, scale), IN(th)));
    REQUIRE(LT(t2, IN(th)));
    if (IS(regenerative)) {
        REQUIRE(GT(t4, t2));
        REQUIRE(EQ(recovered, qmul(qmul(cap, IN(effectiveness)), qsub(t4, t2))));
    } else {
        REQUIRE(EQ(recovered, qi(0)));
        REQUIRE(EQ(qmul(scale, qsub(qi(1), OUT(eta))), qi(1)));
    }
    REQUIRE(EQ(qadd(OUT(qh), recovered), qmul(cap, qsub(IN(th), t2))));
    REQUIRE(EQ(qadd(OUT(qc), recovered), qmul(cap, qsub(t4, IN(tc)))));
    return 1;
}

static int cycle_model(const record *r)
{
    if (IS(engine) || IS(refrigerator))
        return EQ(OUT(qh), IN(qh)) && EQ(OUT(qc), IN(qc)) && EQ(OUT(work), IN(work));

    if (IS(regenerative) || IS(stirling) || IS(ericsson)) {
        rat e = IN(effectiveness);
        REQUIRE((GT(e, qi(0)) || EQ(e, qi(0))) && (LT(e, qi(1)) || EQ(e, qi(1))));
    }
    if (IS(otto) || IS(brayton) || IS(regenerative))
        return gas_cycle(r);

    REQUIRE(IS(carnot) || IS(stirling) || IS(ericsson));
    rat extra = qi(0), swing = IN(swing);
    REQUIRE(GT(swing, qi(0)));
    if (!IS(carnot)) {
        rat cap = IS(stirling) ? IN(cv) : IN(cp);
        rat load = qmul(cap, qsub(IN(th), IN(tc)));
        REQUIRE(GT(cap, qi(0)));
        REQUIRE(EQ(OUT(recovered), qmul(load, IN(effectiveness))));
        extra = OUT(external);
        REQUIRE(EQ(qadd(extra, OUT(recovered)), load));
    }
    REQUIRE(EQ(qsub(OUT(qh), extra), qmul(swing, IN(th))));
    REQUIRE(EQ(qsub(OUT(qc), extra), qmul(swing, IN(tc))));
    return 1;
}

static int flow(const record *r)
{
    REQUIRE(EQ(OUT(enthalpy_balance), qi(0)));
    if (IS(throttle)) {
        REQUIRE(GT(IN(p_in), IN(p_out)) && GT(IN(p_out), qi(0)));
        REQUIRE(EQ(IN(h_in), IN(h_out)));
        return EQ(qadd(IN(s_in), OUT(s_gen)), IN(s_out));
    }
    rat a = IN(m_a), b = IN(m_b), m = IN(m_out);
    REQUIRE(GT(a, qi(0)) && GT(b, qi(0)) && EQ(qadd(a, b), m));
    REQUIRE(EQ(qadd(qmul(a, IN(h_a)), qmul(b, IN(h_b))), qmul(m, IN(h_out))));
    rat incoming = qadd(qmul(a, IN(s_a)), qmul(b, IN(s_b)));
    return EQ(qadd(incoming, OUT(s_gen)), qmul(m, IN(s_out)));
}

int check_cycles(const record *r)
{
    rat zero = qi(0), s = OUT(s_gen);
    REQUIRE(GT(IN(t0), zero));
    REQUIRE(EQ(OUT(lost_work), qmul(IN(t0), s)));
    REQUIRE(EQ(OUT(exergy_drop), OUT(lost_work)));
    REQUIRE((STATUS(obstruction) && LT(s, zero)) ||
            (STATUS(irreversible) && GT(s, zero)) ||
            (STATUS(reversible) && EQ(s, zero)));

    if (IS(throttle) || IS(mixer))
        return flow(r);

    rat th = IN(th), tc = IN(tc), span = qsub(th, tc);
    REQUIRE(GT(th, tc) && GT(tc, zero));
    /* Clear the denominators in the reservoir entropy balance. */
    rat scaled_entropy = qmul(qmul(th, tc), s);
    if (IS(exchanger))
        return GT(IN(heat), zero) && EQ(scaled_entropy, qmul(IN(heat), span));

    rat hot = OUT(qh), cold = OUT(qc), w = OUT(work), gap = OUT(gap);
    REQUIRE(GT(w, zero) && (GT(cold, zero) || (IS(engine) && EQ(cold, zero))));
    REQUIRE(EQ(hot, qadd(cold, w)) && EQ(OUT(delta_u), zero));
    REQUIRE(EQ(OUT(clausius), qneg(s)) && cycle_model(r));
    rat imbalance = qsub(qmul(th, cold), qmul(tc, hot));
    if (IS(refrigerator)) {
        REQUIRE(EQ(scaled_entropy, qneg(imbalance)));
        REQUIRE(EQ(qmul(OUT(cop), w), cold) && EQ(qmul(OUT(carnot_cop), span), tc));
        REQUIRE(EQ(qadd(gap, OUT(cop)), OUT(carnot_cop)));
        return EQ(qmul(qmul(gap, w), span), scaled_entropy);
    }
    REQUIRE(EQ(scaled_entropy, imbalance));
    REQUIRE(EQ(qmul(OUT(eta), hot), w) && EQ(qmul(OUT(carnot_eta), th), span));
    REQUIRE(EQ(qadd(gap, OUT(eta)), OUT(carnot_eta)));
    return EQ(qmul(gap, hot), qmul(tc, s));
}
