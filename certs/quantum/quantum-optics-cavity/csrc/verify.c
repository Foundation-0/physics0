#include "verify.h"
#include "rational.h"

#include <string.h>

#define LENGTH(a) (sizeof(a) / sizeof((a)[0]))

static int match(const q *received, size_t n, const q *expected, size_t count)
{
    if (n != count) return 0;
    for (size_t i = 0; i < n; ++i)
        if (!eq(received[i], expected[i])) return 0;
    return 1;
}

/* Use homogeneous integer coordinates on the unit circle. */
static void circle(q x, q *c, q *s)
{
    int64_t a = x.d * x.d, b = x.n * x.n;
    *c = reduce(a - b, a + b);
    *s = reduce(2 * x.n * x.d, a + b);
}

static int splitter(const q *x, size_t n)
{
    if (n < 2 || !small(x[0], 16) || !small(x[1], 16) ||
        magnitude(x[0].n) > x[0].d) return 0;
    q r, t, a, b;
    circle(x[0], &r, &t);
    circle(x[1], &a, &b);
    q ur = mul(a, r), ui = mul(b, r), vr = mul(a, t), vi = mul(b, t);
    /* U = diag(z, 1) B. Check both columns and their complex overlap. */
    if (!eq(add(sq(r), sq(t)), one) || !eq(add(sq(a), sq(b)), one) ||
        !eq(add(add(sq(ur), sq(ui)), sq(t)), one) ||
        !eq(add(add(sq(vr), sq(vi)), sq(r)), one) ||
        !eq(add(mul(ur, vr), mul(ui, vi)), mul(t, r)) ||
        !eq(mul(ur, vi), mul(ui, vr))) return 0;

    q m = add(mul(r, ur), sq(t)), j = mul(r, ui);
    q k = sub(mul(r, vr), mul(t, r)), l = mul(r, vi);
    q f = add(mul(t, vr), sq(r)), h = mul(t, vi);
    q power = mul(two, mul(mul(sq(r), sq(t)), sub(one, a)));
    if (!eq(add(sq(m), sq(j)), sub(one, power)) ||
        !eq(add(sq(k), sq(l)), power)) return 0;
    q y[] = {r, t, a, b, ur, ui, vr, vi, m, j, k, l, f, h, sub(one, power), power};
    return match(x + 2, n - 2, y, LENGTH(y));
}

static int hom(const q *x, size_t n)
{
    if (n < 2) return 0;
    for (size_t i = 0; i < 2; ++i)
        if (!small(x[i], 64) || x[i].n < 0 || x[i].n > x[i].d) return 0;
    q r = x[0], overlap = x[1], t = sub(one, r), amp = sub(r, t);
    q cross = mul(two, mul(r, t)), classical = sub(one, cross);
    q p11 = sub(classical, mul(overlap, cross));
    q side = divide(sub(one, p11), two);
    q y[] = {t, amp, classical, side, p11, side, divide(cross, classical)};
    return match(x + 2, n - 2, y, LENGTH(y));
}

static int cavity(const q *x, size_t n)
{
    if (n < 3 || !small(x[0], 16) || !small(x[1], 16) ||
        !small(x[2], 16) || x[0].n <= 0) return 0;
    q length = x[0], u = mul(two, x[1]), v = mul(two, x[2]);
    q g1 = sub(one, mul(length, x[1])), g2 = sub(one, mul(length, x[2]));
    q product = mul(g1, g2);
    q a = sub(one, mul(length, v)), b = mul(length, add(one, a));
    q c = neg(add(v, mul(u, a))), d = sub(a, mul(u, b));
    q det = sub(mul(a, d), mul(b, c)), tr = add(a, d);
    if (!eq(det, one) || !eq(tr, sub(mul(num(4), product), two))) return 0;
    int stable = product.n >= 0 && product.n <= product.d;
    q growth = divide(absq(tr), two);
    if (stable != (growth.n <= growth.d)) return 0;
    q y[] = {g1, g2, product, a, b, c, d, det, tr, num(stable), stable ? one : growth};
    return match(x + 3, n - 3, y, LENGTH(y));
}

static int jc(const q *x, size_t n)
{
    if (n < 5 || !integer(x[1], 0, 1024)) return 0;
    for (size_t i = 0; i < 5; ++i)
        if (i != 1 && !small(x[i], 16)) return 0;
    q g = x[0], kappa = x[3], gamma = x[4];
    if (g.n < 0 || kappa.n <= 0 || gamma.n <= 0) return 0;
    q disc = add(sq(x[2]), mul(sq(mul(two, g)), add(x[1], one)));
    q coop = mul(divide(g, kappa), divide(g, gamma));
    q gap = sub(mul(num(4), g), absq(sub(kappa, gamma)));
    q y[] = {disc, coop, gap, num(gap.n > 0)};
    return match(x + 5, n - 5, y, LENGTH(y));
}

/* Extract floor(10^6 sqrt(h)), 0 < h < 1. Scale h two decimal places
 * at a time, keeping the remainder bounded by the denominator. */
static int64_t root_floor(q h)
{
    int64_t a = 0, rem = h.n;
    for (int i = 0; i < 6; ++i) {
        rem *= 100;
        a = 100 * a + rem / h.d;
        rem %= h.d;
    }
    int64_t lo = 0, hi = 1000000;
    while (hi - lo > 1) {
        int64_t m = (lo + hi) / 2;
        if (m * m <= a) lo = m;
        else hi = m;
    }
    return lo;
}

static int airy(const q *x, size_t n)
{
    if (n < 2 || !small(x[0], 10000) || !small(x[1], 10000)) return 0;
    int64_t p = x[0].n, d = x[0].d;
    if (4*p < d || p >= d || x[1].n < 0 || x[1].n > x[1].d) return 0;
    q h = reduce((d-p)*(d-p), 4*p*d), coeff = divide(one, h);
    q trans = divide(h, add(h, x[1]));
    int64_t floor = root_floor(h);
    q lo = reduce(floor, 1000000), hi = reduce(floor + 1, 1000000);
    q lower = mul(two, lo), upper = divide(mul(two, hi), sub(one, h));
    q y[] = {coeff, one, trans, h, lo, hi, lower, upper,
             divide(reduce(333, 106), upper), divide(reduce(355, 113), lower)};
    return match(x + 2, n - 2, y, LENGTH(y));
}

static int fock(const q *x, size_t n)
{
    if (n < 2 || !integer(x[0], 1, 1024) || !integer(x[1], 0, x[0].n)) return 0;
    q defect = eq(x[0], x[1]) ? neg(add(x[0], one)) : zero;
    q comm = add(one, defect);
    q y[] = {add(x[1], comm), x[1], comm, defect};
    return match(x + 2, n - 2, y, LENGTH(y));
}

static int squeeze(const q *x, size_t n)
{
    if (n < 1 || !small(x[0], 16) || x[0].n <= 0) return 0;
    q s = x[0], u = divide(add(s, divide(one, s)), two), v = sub(s, u);
    q a = divide(one, sq(mul(two, s))), b = sq(divide(s, two));
    q sym = sub(sq(u), sq(v)), det = mul(a, b);
    if (!eq(sym, one) || !eq(det, reduce(1, 16))) return 0;
    q y[] = {u, v, sym, a, b, zero, det};
    return match(x + 1, n - 1, y, LENGTH(y));
}

/* Integer emulation of one correctly rounded normal-range operation.
 * Scale to [1, 2), then decide ties from the quotient and remainder. */
static q rounded(q x, int precision)
{
    if (!x.n) return x;
    q scale = num(INT64_C(1) << (precision - 1)), a = absq(x);
    while (a.d && a.n < a.d) {
        a = mul(a, two);
        scale = mul(scale, two);
    }
    while (a.d && a.n / a.d >= 2) {
        a = divide(a, two);
        scale = divide(scale, two);
    }
    q significand = mul(absq(x), scale);
    if (!significand.d) return bad;
    int64_t k = significand.n / significand.d, r = significand.n % significand.d;
    if (r > significand.d - r || (r == significand.d - r && k % 2)) ++k;
    return divide(num(x.n < 0 ? -k : k), scale);
}

static int drift(const q *x, size_t n)
{
    if (n < 4 || !(eq(x[0], num(8)) || eq(x[0], num(24)))) return 0;
    for (size_t i = 1; i < 4; ++i)
        if (!small(x[i], 10000)) return 0;
    q r = x[1], u = x[2], v = x[3];
    if (100*r.n < 99*r.d || r.n >= r.d ||
        u.n <= u.d || u.n >= 3*u.d || v.n <= v.d || v.n >= 3*v.d) return 0;
    q coeff = divide(mul(num(4), r), sq(sub(one, r)));
    q tr = sub(mul(num(4), mul(sub(one, u), sub(one, v))), two);
    if (!tr.d || sub(absq(tr), two).n >= 0) return 0;

    /* Apply travel, reflection, travel, reflection to both basis rays. */
    int bits = (int)x[0].n;
    q curvature[] = {v, u};
    q a = one, b = zero, c = zero, d = one;
    for (int i = 0; i < 2; ++i) {
        q kick = mul(num(-2), rounded(curvature[i], bits));
        a = rounded(add(a, c), bits);
        b = rounded(add(b, d), bits);
        c = rounded(add(c, rounded(mul(kick, a), bits)), bits);
        d = rounded(add(d, rounded(mul(kick, b), bits)), bits);
    }
    q trace = rounded(add(a, d), bits), det = sub(mul(a, d), mul(b, c));
    q residual = sub(add(one, det), add(a, d));
    if (sub(trace, two).n <= 0 || eq(det, one) || residual.n >= 0) return 0;
    q y[] = {coeff, tr, one, a, b, c, d, trace, det, residual};
    return match(x + 4, n - 4, y, LENGTH(y));
}

/* ASCII only, no locale, implicit signs, overflow or alternate spellings. */
static int decimal(const char **p, const char *end, int64_t *out)
{
    const char *s = *p;
    int64_t n = 0;
    while (*p != end && **p >= '0' && **p <= '9') {
        int digit = **p - '0';
        if (n > (INT64_MAX - digit) / 10) return 0;
        n = n * 10 + digit;
        ++*p;
    }
    if (*p == s || (*p - s > 1 && *s == '0')) return 0;
    *out = n;
    return 1;
}

static int rational(const char **p, const char *end, q *out)
{
    int negative = *p != end && **p == '-';
    if (negative) ++*p;
    int64_t n, d = 1;
    if (!decimal(p, end,&n) || (negative && !n)) return 0;
    if (*p != end && **p == '/') {
        ++*p;
        if (!decimal(p, end,&d) || d <= 1 || gcd(n, d) != 1) return 0;
    }
    *out = (q){negative ? -n : n, d};
    return 1;
}

int qo_verify_record(const char *data, size_t size)
{
    static const struct {
        const char *name;
        int (*check)(const q *, size_t);
    } families[] = {
        {"splitter", splitter}, {"hom", hom}, {"cavity", cavity}, {"jc", jc},
        {"airy", airy}, {"fock", fock}, {"squeeze", squeeze}, {"drift", drift}
    };
    if (!data || size < 2 || size > QO_LINE_LIMIT || data[size-1] != '\n') return 0;
    const char *end = data + size - 1;
    const char *p = memchr(data, ' ', size - 1);
    if (!p) return 0;
    size_t length = (size_t)(p - data);
    q x[18];
    size_t n = 0;
    while (p < end) {
        if (*p++ != ' ' || n == LENGTH(x) || !rational(&p, end,&x[n])) return 0;
        ++n;
    }
    for (size_t i = 0; i < LENGTH(families); ++i)
        if (length == strlen(families[i].name) &&
            !memcmp(families[i].name, data, length))
            return families[i].check(x, n);
    return 0;
}
