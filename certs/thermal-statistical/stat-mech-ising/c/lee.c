#include "exact.h"

enum { MAX_N = 9 };
typedef struct {
    int deg;
    I c[MAX_N + 1];
} Poly;

typedef struct {
    const char *name;
    enum { COMPLETE, RING, BIPARTITE, TORUS } kind;
    int n, m, width;
} Graph;

static const Graph cases[] = {
    {"K2", COMPLETE, 2, 1, 0}, {"K3", COMPLETE, 3, 3, 0},
    {"K4", COMPLETE, 4, 6, 0}, {"C4", RING, 4, 4, 0},
    {"C5", RING, 5, 5, 0}, {"C6", RING, 6, 6, 0},
    {"K23", BIPARTITE, 5, 6, 0}, {"T2x2", TORUS, 4, 8, 2},
    {"T2x3", TORUS, 6, 12, 2}, {"T3x3", TORUS, 9, 18, 3},
};

static int bit(int spins, int v) {
    return (spins >> v) & 1;
}

static int cut(Graph g, int spins, int k) {
    if (g.kind == COMPLETE)
        return k * (g.n - k);
    if (g.kind == BIPARTITE) {
        int left = bit(spins, 0) + bit(spins, 1);
        int right = k - left;
        return left * (3 - right) + (2 - left) * right;
    }
    int width = g.kind == RING ? g.n : g.width;
    int count = 0;
    for (int v = 0; v < g.n; ++v) {
        int next = (v + 1) % width == 0 ? v + 1 - width : v + 1;
        count += bit(spins, v) ^ bit(spins, next);
        if (g.kind == TORUS)
            count += bit(spins, v) ^ bit(spins, (v + width) % g.n);
    }
    return count;
}

/* The first bond joins sites 0 and 1 on every graph except K23,
   whose first bond joins 0 and 2. Each uncut bond contributes its
   denominator and each cut bond its numerator. */
static Poly fugacity(Graph g, R first, R rest) {
    require(g.n >= 2 && g.n <= MAX_N, "Lee-Yang graph order");
    Poly p = {.deg = g.n};
    for (int spins = 0; spins < (1 << g.n); ++spins) {
        int k = 0;
        for (int v = 0; v < g.n; ++v) k += bit(spins, v);
        int one = bit(spins, 0) ^ bit(spins, g.kind == BIPARTITE ? 2 : 1);
        int other = cut(g, spins, k) - one;
        require(other >= 0 && other < g.m, "Lee-Yang cut size");
        I w = mul(power(rest.n, other), power(rest.d, g.m - 1 - other));
        p.c[k] = add(p.c[k], mul(w, one ? first.n : first.d));
    }
    for (int j = 0; j <= g.n; ++j)
        require(p.c[j] > 0 && p.c[j] == p.c[g.n - j], "Lee-Yang coefficients");
    return p;
}

static Poly cayley(Poly p, int *infinity) {
    I at_minus_one = 0;
    for (int j = p.deg; j >= 0; --j) at_minus_one = sub(p.c[j], at_minus_one);
    *infinity = (at_minus_one == 0);
    if (*infinity) {
        I carry = p.c[p.deg];
        for (int j = p.deg - 1; j >= 0; --j) {
            I next = sub(p.c[j], carry);
            p.c[j] = carry;
            carry = next;
        }
        require(carry == 0, "division by z+1");
        --p.deg;
    }

    /* Multiply by k copies of (1+y) and d-k of (1-y), then set y=i*s. */
    Poly q = {.deg = p.deg};
    for (int k = 0; k <= p.deg; ++k) {
        I term[MAX_N + 1] = {p.c[k]};
        for (int f = 0; f < p.deg; ++f) {
            for (int j = f + 1; j >= 1; --j)
                term[j] = f < k ? add(term[j], term[j-1]) : sub(term[j], term[j-1]);
        }
        for (int j = 0; j <= p.deg; ++j) q.c[j] = add(q.c[j], term[j]);
    }
    for (int j = 0; j <= q.deg; ++j) {
        if (j & 1) require(q.c[j] == 0, "imaginary Cayley term");
        if (j & 2) q.c[j] = neg(q.c[j]);
    }
    require(q.deg > 0 && q.c[q.deg] != 0, "Cayley degree");
    return q;
}

/* Divide out positive content only. Flipping the sign would invalidate Sturm. */
static void primitive(Poly *p) {
    I g = 0;
    for (int j = 0; j <= p->deg; ++j) g = gcd_i(g, p->c[j]);
    require(g > 0, "nonconstant gcd in Sturm sequence");
    for (int j = 0; j <= p->deg; ++j) p->c[j] /= g;
}

/* A positive multiple of the rational negative remainder. Cancelling
   the leading gcd before every step limits intermediate products. */
static Poly next_sturm(Poly a, const Poly *b) {
    I lead = b->c[b->deg];
    while (a.deg >= b->deg) {
        I top = a.c[a.deg], g = gcd_i(top, lead);
        I scale = (lead < 0 ? neg(lead) : lead) / g;
        I factor = (lead < 0 ? neg(top) : top) / g;
        int shift = a.deg - b->deg;
        for (int j = 0; j <= a.deg; ++j) {
            I t = j < shift ? 0 : mul(factor, b->c[j - shift]);
            a.c[j] = sub(mul(scale, a.c[j]), t);
        }
        require(a.c[a.deg] == 0, "Sturm division");
        while (a.deg > 0 && a.c[a.deg] == 0) --a.deg;
        primitive(&a);
    }
    for (int j = 0; j <= a.deg; ++j) a.c[j] = neg(a.c[j]);
    return a;
}

static int variations(const char *s) {
    int v = 0;
    for (int j = 1; s[j]; ++j) v += s[j] != s[j-1];
    return v;
}

static void sturm(Poly q, char *minus, char *plus) {
    Poly seq[MAX_N + 1] = {q};
    primitive(&seq[0]);
    seq[1].deg = q.deg - 1;
    for (int j = 1; j <= q.deg; ++j) seq[1].c[j-1] = mul(j, seq[0].c[j]);
    primitive(&seq[1]);
    int len = 2;
    while (seq[len - 1].deg > 0) {
        require(len <= MAX_N, "Sturm sequence length");
        seq[len] = next_sturm(seq[len - 2], &seq[len - 1]);
        ++len;
    }
    for (int j = 0; j < len; ++j) {
        int d = seq[j].deg;
        bool positive = seq[j].c[d] > 0;
        plus[j] = positive ? '+' : '-';
        minus[j] = positive != (bool)(d & 1) ? '+' : '-';
    }
    minus[len] = plus[len] = '\0';
}

static void put_poly(Poly p) {
    for (int j = 0; j <= p.deg; ++j) {
        put_str(j ? "," : " ");
        put_int(p.c[j]);
    }
}

static void certify(Graph g, R first, R rest, bool control) {
    require(first.n > 0 && rest.n > 0 && (g.m == 1 || rest.n < rest.d),
            "invalid bond weights");
    require(control ? first.n > first.d : first.n < first.d, "bond regime");
    Poly p = fugacity(g, first, rest);
    int infinity;
    Poly q = cayley(p, &infinity);
    char minus[MAX_N + 2], plus[MAX_N + 2];
    sturm(q, minus, plus);
    int low = variations(minus), high = variations(plus);
    int finite = low - high;
    require(q.deg + infinity == g.n && finite >= 0 && finite <= q.deg,
            "Sturm root count");
    require(control ? finite < q.deg : finite == q.deg, "Lee-Yang verdict");

    put_str("LY "); put_str(g.name);
    put_str(" "); put_rat(first);
    put_str(" "); put_rat(rest);
    put_poly(p); put_poly(q);
    put_str(" "); put_int(infinity);
    put_str(" "); put_str(minus);
    put_str(" "); put_str(plus);
    put_str(" "); put_int(low);
    put_str(" "); put_int(high);
    put_str(" "); put_int(finite);
    end_record();
}

void lee_records(void) {
    const R bonds[] = {{1, 2}, {1, 3}, {2, 3}, {3, 5}};
    for (size_t i = 0; i < sizeof cases / sizeof *cases; ++i)
        for (size_t j = 0; j < sizeof bonds / sizeof *bonds; ++j)
            certify(cases[i], bonds[j], bonds[j], false);
    certify(cases[0], ri(2), ri(2), true);
    certify(cases[1], rat(3, 2), rat(4, 5), true);
}
