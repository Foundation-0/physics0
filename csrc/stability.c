#include "relations.h"

static rat square(rat x)
{
    return qmul(x, x);
}

static rat times(int factor, rat x)
{
    return qmul(qi(factor), x);
}

/* The sign of the second variation distinguishes strict local stability
   from instability. A vanishing third derivative separates the critical
   point from an ordinary spinodal for the equations checked below. */
static int classification(const record *r, rat curvature, rat third)
{
    switch (qcmp(curvature, qi(0))) {
    case 1:  return STATUS(stable);
    case -1: return STATUS(unstable);
    case 0:
        REQUIRE(qvalid(third));
        return EQ(third, qi(0)) ? STATUS(critical) : STATUS(spinodal);
    default: return 0;
    }
}

static int solution(const record *r)
{
    rat x = IN(x), y = qsub(qi(1), x), rt = qmul(IN(r), IN(t));
    rat xy = qmul(x, y), curvature = OUT(g_xx);
    REQUIRE(GT(x, qi(0)) && GT(y, qi(0)) && GT(IN(r), qi(0)));

    /* Clear powers of x(1-x) in the composition derivatives. */
    REQUIRE(EQ(qmul(xy, qadd(curvature, times(2, IN(omega)))), rt));
    REQUIRE(EQ(qmul(square(xy), OUT(g_xxx)), qmul(rt, qsub(x, y))));
    REQUIRE(EQ(qmul(qmul(square(xy), xy), OUT(g_xxxx)),
               qmul(times(2, rt), qsub(qi(1), times(3, xy)))));
    REQUIRE(GT(OUT(g_xxxx), qi(0)));
    REQUIRE(classification(r, curvature, OUT(g_xxx)));

    /* At unit total amount, the null vector (x,y) and projection along
       (1,-1) determine all three entries of the symmetric amount Hessian. */
    rat a = OUT(g_11), b = OUT(g_12), c = OUT(g_22);
    REQUIRE(EQ(b, OUT(g_21)));
    REQUIRE(EQ(qadd(qmul(x, a), qmul(y, b)), qi(0)));
    REQUIRE(EQ(qadd(qmul(x, b), qmul(y, c)), qi(0)));
    REQUIRE(EQ(qsub(qadd(a, c), times(2, b)), curvature));
    REQUIRE(EQ(OUT(g_det), qsub(qmul(a, c), square(b))));
    REQUIRE(EQ(OUT(g_det), qi(0)));
    return 1;
}

static int pressure(const record *r)
{
    /* Check D(v) p(v,T) = N(v,T) and three successive derivatives
       by the product rule. D is positive throughout the allowed domain. */
    rat v = IN(v), t = IN(t);
    rat d, d1, d2, d3, n, n1, n2, nt;
    if (IS(ideal_gas)) {
        REQUIRE(GT(IN(r), qi(0)));
        d = v;
        d1 = qi(1);
        d2 = d3 = n1 = n2 = qi(0);
        nt = IN(r);
        n = qmul(nt, t);
    } else {
        /* D = 3v^3 - v^2, N = 8Tv^2 - 9v + 3. */
        rat gap = qsub(times(3, v), qi(1));
        REQUIRE(GT(gap, qi(0)));
        d = qmul(gap, square(v));
        d1 = qmul(v, qsub(times(9, v), qi(2)));
        d2 = qsub(times(18, v), qi(2));
        d3 = qi(18);
        nt = times(8, square(v));
        n = qsub(qmul(nt, t), times(3, gap));
        n1 = qsub(times(16, qmul(t, v)), qi(9));
        n2 = times(16, t);
    }
    rat p = OUT(p), p1 = OUT(dp_dv), p2 = OUT(d2p_dv2), p3 = OUT(d3p_dv3);
    REQUIRE(EQ(qmul(d, p), n));
    REQUIRE(EQ(qadd(qmul(d, p1), qmul(d1, p)), n1));
    REQUIRE(EQ(qadd(qmul(d, p2), times(2, qmul(d1, p1))), qsub(n2, qmul(d2, p))));
    REQUIRE(EQ(qadd(qmul(d, p3), qmul(d3, p)),
               times(-3, qadd(qmul(d1, p2), qmul(d2, p1)))));
    REQUIRE(EQ(qmul(d, OUT(dp_dt)), nt));
    REQUIRE(EQ(OUT(ds_dv), OUT(dp_dt)));
    if (STATUS(critical)) {
        REQUIRE(EQ(t, qi(1)) && EQ(v, qi(1)) && EQ(p, qi(1)));
        REQUIRE(EQ(p3, qi(-9)));
    }
    return 1;
}

static int responses(const record *r)
{
    rat t = IN(t), v = IN(v), cv = IN(cv), cp = OUT(cp);
    rat kt = OUT(kappa_t), ks = OUT(kappa_s), vt = OUT(dv_dt_p);
    rat a = OUT(u_ss), b = OUT(u_sv), c = OUT(u_vv), det = OUT(u_det);
    REQUIRE(GT(c, qi(0)) && GT(det, qi(0)));
    REQUIRE(GT(cp, cv) && GT(kt, ks) && GT(ks, qi(0)));
    REQUIRE(EQ(qmul(vt, OUT(dp_dv)), qneg(OUT(dp_dt))));
    REQUIRE(EQ(OUT(ds_dp_t), qneg(vt)));
    REQUIRE(EQ(qmul(OUT(dt_dp_s), cp), qmul(t, vt)));
    REQUIRE(EQ(OUT(dt_dp_s), OUT(dv_ds_p)));
    REQUIRE(EQ(qmul(OUT(dv_ds_p), c), qneg(b)));

    REQUIRE(EQ(qmul(OUT(schur_s), c), det));
    REQUIRE(EQ(qmul(OUT(schur_s), cp), t));
    REQUIRE(EQ(OUT(cp_minus_cv), qsub(cp, cv)));
    REQUIRE(EQ(OUT(cp_minus_cv), qmul(qmul(t, vt), OUT(ds_dv))));
    if (IS(ideal_gas))
        REQUIRE(EQ(OUT(cp_minus_cv), IN(r)));
    REQUIRE(EQ(qmul(qmul(v, kt), OUT(dp_dv)), qi(-1)));
    REQUIRE(EQ(qmul(qmul(v, ks), c), qi(1)));
    REQUIRE(EQ(qmul(cv, kt), qmul(cp, ks)));

    /* Verify H(U) diag(1,-1) H(G) = diag(-1,1). */
    rat f = OUT(g_tt), g = OUT(g_tp), h = OUT(g_pp);
    REQUIRE(LT(f, qi(0)) && LT(h, qi(0)) && GT(OUT(g_det), qi(0)));
    REQUIRE(EQ(qsub(qmul(a, f), qmul(b, g)), qi(-1)));
    REQUIRE(EQ(qmul(a, g), qmul(b, h)));
    REQUIRE(EQ(qmul(b, f), qmul(c, g)));
    REQUIRE(EQ(qsub(qmul(b, g), qmul(c, h)), qi(1)));
    REQUIRE(EQ(OUT(g_det), qsub(qmul(f, h), square(g))));
    REQUIRE(EQ(qmul(OUT(g_det), det), qi(1)));
    return 1;
}

int check_stability(const record *r)
{
    REQUIRE(GT(IN(t), qi(0)));
    if (IS(regular_solution))
        return solution(r);
    REQUIRE(IS(ideal_gas) || IS(van_der_waals));
    REQUIRE(GT(IN(cv), qi(0)) && GT(IN(v), qi(0)));
    REQUIRE(pressure(r));

    rat a = OUT(u_ss), b = OUT(u_sv), c = OUT(u_vv), det = OUT(u_det);
    rat curvature = OUT(schur_v);
    REQUIRE(GT(a, qi(0)) && EQ(qmul(a, IN(cv)), IN(t)));
    REQUIRE(EQ(b, qneg(qmul(a, OUT(ds_dv)))));
    REQUIRE(EQ(det, qsub(qmul(a, c), square(b))));
    REQUIRE(EQ(qmul(curvature, a), det));
    REQUIRE(EQ(curvature, qneg(OUT(dp_dv))));
    REQUIRE(classification(r, curvature, qneg(OUT(d2p_dv2))));
    if (STATUS(stable))
        return responses(r);

    /* The reported direction must annihilate the first Hessian row
       and attain the Schur complement at unit volume displacement. */
    rat s = OUT(direction_s), v = OUT(direction_v);
    REQUIRE(EQ(v, qi(1)) && EQ(qmul(s, a), qneg(b)));
    REQUIRE(EQ(OUT(variation), qadd(qmul(b, s), qmul(c, v))));
    REQUIRE(EQ(OUT(variation), curvature));
    return 1;
}
