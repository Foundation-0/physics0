#ifndef QO_RATIONAL_H
#define QO_RATIONAL_H

#include <stdint.h>

/* Symmetric range [-INT64_MAX, INT64_MAX]. The sentinel {0,0} propagates
 * through arithmetic and never compares equal, even to itself. */
typedef struct { int64_t n, d; } q;
static const q bad = {0, 0}, zero = {0, 1}, one = {1, 1}, two = {2, 1};

static int64_t magnitude(int64_t n)
{
    return n < 0 ? -n : n;
}

static int64_t gcd(int64_t a, int64_t b)
{
    while (b) {
        int64_t r = a % b;
        a = b;
        b = r;
    }
    return a;
}

static q reduce(int64_t n, int64_t d)
{
    if (!d) return bad;
    int64_t f = gcd(magnitude(n), magnitude(d));
    if (d < 0) f = -f;
    return (q){n / f, d / f};
}

static q num(int64_t n) { return (q){n, 1}; }
static q neg(q a) { return (q){-a.n, a.d}; }
static q absq(q a) { return (q){magnitude(a.n), a.d}; }
static int eq(q a, q b) { return a.d && a.n == b.n && a.d == b.d; }

static int fits(int64_t x, int64_t y)
{
    return !y || magnitude(x) <= INT64_MAX / magnitude(y);
}

static q add(q a, q b)
{
    if (!a.d || !b.d) return bad;
    int64_t g = gcd(a.d, b.d);
    int64_t l = b.d / g, r = a.d / g;
    if (!fits(a.n, l) || !fits(b.n, r) || !fits(a.d, l)) return bad;
    int64_t u = a.n * l, v = b.n * r;
    if ((v > 0 && u > INT64_MAX - v) || (v < 0 && u < -INT64_MAX - v))
        return bad;
    return reduce(u + v, a.d * l);
}

static q sub(q a, q b) { return add(a, neg(b)); }

static q mul(q a, q b)
{
    if (!a.d || !b.d) return bad;
    int64_t g = gcd(magnitude(a.n), b.d), h = gcd(magnitude(b.n), a.d);
    int64_t x = a.n / g, y = b.n / h, u = a.d / h, v = b.d / g;
    if (!fits(x, y) || !fits(u, v)) return bad;
    return (q){x * y, u * v};
}

static q sq(q a) { return mul(a, a); }
static q divide(q a, q b)
{
    return b.d ? mul(a, reduce(b.d, b.n)) : bad;
}

static int small(q a, int64_t bound)
{
    return a.d && a.d <= bound && magnitude(a.n) <= bound;
}

static int integer(q a, int64_t lo, int64_t hi)
{
    return a.d == 1 && lo <= a.n && a.n <= hi;
}

#endif
