/* Standalone verifier for the rational shock and nozzle record stream. */
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

typedef struct {
    int64_t n, d;
} field;

static int64_t gcd(int64_t a, int64_t b)
{
    while (b) {
        int64_t r = a % b;
        a = b;
        b = r;
    }
    return a;
}

static bool decimal(const char **cursor, int64_t *out)
{
    const char *p = *cursor;
    int64_t v = 0;
    while (*p >= '0' && *p <= '9') {
        int digit = *p++ - '0';
        if (v > (INT64_MAX - digit) / 10)
            return false;
        v = v * 10 + digit;
    }
    if (p == *cursor || (**cursor == '0' && p - *cursor > 1))
        return false;
    *out = v;
    *cursor = p;
    return true;
}

/* Exactly one separating space, no signs on zero, reduced denominators. */
static bool parse_fields(const char *p, field *f, int count)
{
    for (int i = 0; i < count; ++i) {
        if (*p++ != ' ')
            return false;
        bool neg = *p == '-';
        p += neg;
        int64_t n, d;
        if (!decimal(&p, &n) || *p++ != '/' || !decimal(&p, &d) ||
            !d || (neg && !n) || gcd(n, d) != 1)
            return false;
        f[i] = (field){neg ? -n : n, d};
    }
    return !*p;
}

/*
 * Unreduced nonnegative rationals keep the identities division-free.
 * Entropy needs up to (63 + 3)*5 + 63*7 bits per cross product. A zero
 * limb count signals overflow, distinct from the one-limb number zero.
 */
enum { LIMBS = 32 };
typedef struct {
    unsigned len;
    uint32_t v[LIMBS];
} natural;

static natural number(uint64_t a)
{
    return (natural){a >> 32 ? 2u : 1u, {(uint32_t)a, (uint32_t)(a >> 32)}};
}

static natural sum(natural a, natural b)
{
    if (!a.len || !b.len)
        return (natural){0};
    natural out = {0};
    out.len = a.len > b.len ? a.len : b.len;
    uint64_t carry = 0;
    for (unsigned i = 0; i < out.len; ++i) {
        uint64_t x = carry + a.v[i] + b.v[i];
        out.v[i] = (uint32_t)x;
        carry = x >> 32;
    }
    if (carry) {
        if (out.len == LIMBS)
            return (natural){0};
        out.v[out.len++] = (uint32_t)carry;
    }
    return out;
}

static natural product(natural a, natural b)
{
    if (!a.len || !b.len || a.len + b.len > LIMBS + 1)
        return (natural){0};
    natural out = {0};
    out.len = a.len + b.len - 1;
    for (unsigned i = 0; i < a.len; ++i) {
        uint64_t carry = 0;
        for (unsigned j = 0; j < b.len; ++j) {
            /* (2^32 - 1)^2 + 2*(2^32 - 1) fits exactly in 64 bits. */
            uint64_t x = (uint64_t)a.v[i] * b.v[j] + out.v[i + j] + carry;
            out.v[i + j] = (uint32_t)x;
            carry = x >> 32;
        }
        if (carry) {
            if (i + b.len == LIMBS)
                return (natural){0};
            out.v[i + b.len] = (uint32_t)carry;
            if (i + b.len == out.len)
                ++out.len;
        }
    }
    while (out.len > 1 && out.v[out.len - 1] == 0)
        --out.len;
    return out;
}

typedef struct {
    natural n, d;
} rational;

static rational ratio(uint64_t a, uint64_t b)
{
    return (rational){number(a), number(b)};
}

static rational magnitude(field x)
{
    return ratio(x.n < 0 ? -x.n : x.n, x.d);
}

static rational add(rational a, rational b)
{
    return (rational){sum(product(a.n, b.d), product(b.n, a.d)), product(a.d, b.d)};
}

static rational mul(rational a, rational b)
{
    return (rational){product(a.n, b.n), product(a.d, b.d)};
}

static rational power(rational x, int exponent)
{
    rational p = ratio(1, 1);
    for (int i = 0; i < exponent; ++i)
        p = mul(p, x);
    return p;
}

/* Every caller compares with a specific ordering so overflow fails closed. */
enum { LESS = -1, EQUAL = 0, GREATER = 1, INVALID = 2 };
static int order(rational x, rational y)
{
    natural a = product(x.n, y.d), b = product(y.n, x.d);
    if (!a.len || !b.len)
        return INVALID;
    if (a.len != b.len)
        return a.len > b.len ? GREATER : LESS;
    for (unsigned i = a.len; i-- > 0;)
        if (a.v[i] != b.v[i])
            return a.v[i] > b.v[i] ? GREATER : LESS;
    return EQUAL;
}

static bool eq(rational x, rational y)
{
    return order(x, y) == EQUAL;
}

static bool nozzle(field *f)
{
    field g = f[0];
    if (f[1].n <= 0 || f[2].n <= 0 || f[3].n <= 0)
        return false;
    rational one = ratio(1, 1);
    rational m2 = power(magnitude(f[1]), 2), t = magnitude(f[2]), a2 = magnitude(f[3]);
    rational half = ratio(g.n - g.d, 2 * g.d);
    rational base = mul(t, ratio(2 * g.d, g.n + g.d));
    int exponent = (int)((g.n + g.d) / (g.n - g.d));
    return eq(t, add(one, mul(half, m2))) &&
           eq(mul(a2, m2), power(base, exponent)) &&
           order(a2, one) == (eq(m2, one) ? EQUAL : GREATER);
}

/* The only signed fields are lab speed and shock speed. Check lab = d + w
 * where w = m / rho2 is the positive relative speed implied by mass flux. */
static bool mass(field lab, field d, rational w)
{
    rational u = magnitude(lab), speed = magnitude(d);
    if (d.n >= 0)
        return lab.n >= 0 && eq(u, add(speed, w));
    if (lab.n < 0)
        return eq(add(u, w), speed);
    return eq(add(u, speed), w);
}

static bool shock(field *f, bool expansion)
{
    field gas = f[0];
    if (f[1].n <= 0 || f[3].n < 0 || f[4].n <= 0 || f[5].n <= 0 ||
        f[7].n <= 0 || f[8].n <= 0 || f[9].n <= 0 || f[10].n <= 0 ||
        f[11].n < 0 || f[12].n <= 0)
        return false;
    if (expansion && (gas.n != 7 || gas.d != 5 || f[1].n != 1 ||
                      f[1].d != 2 || f[2].n || f[3].n))
        return false;

    rational one = ratio(1, 1), two = ratio(2, 1);
    rational g = magnitude(gas), gm = ratio(gas.n - gas.d, gas.d);
    rational gp = add(g, one), p1 = ratio(gas.d, gas.n);
    rational m = magnitude(f[1]), q = magnitude(f[3]), r = magnitude(f[4]);
    rational p2 = magnitude(f[5]), p = mul(g, p2), t = magnitude(f[7]);
    rational normal = magnitude(f[8]), total1 = magnitude(f[9]), total2 = magnitude(f[10]);
    rational turn = magnitude(f[11]), star = magnitude(f[12]);
    rational w = mul(m, ratio(f[4].d, f[4].n)), v = mul(m, q);
    rational m2 = mul(m, m), w2 = mul(w, w), v2 = mul(v, v);
    int direction = expansion ? LESS : GREATER;

    /* Lax crossing, strict density ceiling and exact entropy direction. */
    if (order(m, one) != direction || order(one, normal) != direction ||
        order(r, one) != direction || order(p, one) != direction ||
        order(t, one) != direction || order(mul(gm, r), gp) != LESS ||
        order(power(p, (int)gas.d), power(r, (int)gas.n)) != direction)
        return false;

    /* Shock frame. The common tangential kinetic term cancels in energy. */
    if (!mass(f[6], f[2], w) ||
        !eq(add(p1, m2), add(p2, mul(r, w2))) ||
        !eq(add(mul(gm, m2), two), add(mul(gm, w2), mul(two, t))) ||
        !eq(mul(t, r), p) || !eq(mul(normal, t), w2))
        return false;

    /* The deflection and both Mach squares must use the same tangent v.
     * turn = (v - q*w)/(w + q*v), with w > 0. */
    if (!eq(add(mul(turn, add(w, mul(q, v))), mul(q, w)), v) ||
        !eq(total1, add(m2, v2)) || !eq(mul(total2, t), add(w2, v2)))
        return false;

    rational h = add(mul(gm, m2), two);
    rational pressure_num = mul(p, gp);
    return eq(add(pressure_num, gm), mul(two, mul(g, m2))) &&
           eq(mul(r, h), mul(gp, m2)) && eq(mul(normal, pressure_num), h) &&
           /* Prandtl velocity product and critical normal sound speed. */
           eq(mul(m, w), star) && eq(mul(star, gp), h) &&
           /* Hugoniot adiabat with all terms moved to positive sums. */
           eq(add(pressure_num, gm), mul(r, add(gp, mul(p, gm))));
}

static bool verify(const char *line)
{
    field f[13];
    char tag = line[0];
    if (tag != 'S' && tag != 'X' && tag != 'I')
        return false;
    if (!parse_fields(line + 1, f, tag == 'I' ? 4 : 13))
        return false;
    field g = f[0];
    if (!((g.n == 7 && g.d == 5) || (g.n == 5 && g.d == 3) ||
          (g.n == 2 && g.d == 1) || (tag != 'I' && g.n == 4 && g.d == 3)))
        return false;
    return tag == 'I' ? nozzle(f) : shock(f, tag == 'X');
}

int main(int argc, char **argv)
{
    bool batch = argc == 2 && strcmp(argv[1], "--batch") == 0;
    if (argc != 1 && !batch) {
        fputs("usage: verify [--batch] < records\n", stderr);
        return 2;
    }

    size_t count = 0;
    /* At most one tag and thirteen fields of the form ' -<19>/<19>'. */
    char line[1 + 13 * 41 + 1];
    for (;;) {
        size_t used = 0;
        int c;
        bool bad = false;
        while ((c = getchar()) != EOF && c != '\n') {
            if (!c || used + 1 == sizeof line)
                bad = true;
            else
                line[used++] = (char)c;
        }
        if (ferror(stdin))
            return 1;
        if (c == EOF && !used && !bad)
            break;
        line[used] = '\0';
        bool valid = !bad && c == '\n' && verify(line);
        if (count == SIZE_MAX)
            return 1;
        ++count;
        if (batch) {
            if (puts(valid ? "1" : "0") < 0)
                return 1;
        } else if (!valid) {
            fprintf(stderr, "invalid record %zu\n", count);
            return 1;
        }
    }
    if (!count)
        return 1;
    if (!batch && printf("%zu\n", count) < 0)
        return 1;
    return fflush(stdout) == EOF ? 1 : 0;
}
