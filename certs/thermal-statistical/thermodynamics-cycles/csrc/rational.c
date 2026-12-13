#include "rational.h"

#define BASE UINT32_C(1000000000)

static int size(const qinteger *x)
{
    return x->used < 0 ? -x->used : x->used;
}

static int well_formed(const qinteger *x)
{
    if (x->used < -Q_LIMBS || x->used > Q_LIMBS)
        return 0;
    int n = size(x);
    for (int i = 0; i < n; i++)
        if (x->limb[i] >= BASE)
            return 0;
    return !n || x->limb[n-1] != 0;
}

int qvalid(rat a)
{
    return a.den.used > 0 && well_formed(&a.num) && well_formed(&a.den);
}

rat qi(int x)
{
    rat r = {.den = {.used = 1, .limb = {1}}};
    uintmax_t magnitude = x < 0 ? (uintmax_t)(-(x + 1)) + 1 : (uintmax_t)x;
    while (magnitude) {
        r.num.limb[r.num.used++] = (uint32_t)(magnitude % BASE);
        magnitude /= BASE;
    }
    if (x < 0)
        r.num.used = -r.num.used;
    return r;
}

static int parse_unsigned(const char **cursor, qinteger *x)
{
    const char *s = *cursor;
    int n = 0;
    while (s[n] >= '0' && s[n] <= '9')
        if (++n > Q_PARSE_DIGITS)
            return 0;
    if (!n || (s[0] == '0' && n > 1))
        return 0;
    *cursor += n;
    if (*s == '0')
        return 1;
    while (n) {
        int start = n > 9 ? n - 9 : 0;
        uint32_t limb = 0;
        for (int j = start; j < n; j++)
            limb = limb * 10 + (uint32_t)(s[j] - '0');
        x->limb[x->used++] = limb;
        n = start;
    }
    return 1;
}

rat qparse(const char *s)
{
    if (!s)
        return (rat){0};
    rat r = {0};
    int negative = *s == '-';
    s += negative;
    if (!parse_unsigned(&s, &r.num) || (negative && !r.num.used))
        return (rat){0};
    if (negative)
        r.num.used = -r.num.used;
    if (*s == '/') {
        s++;
        if (!parse_unsigned(&s, &r.den) || !r.den.used)
            return (rat){0};
    } else {
        r.den.used = 1;
        r.den.limb[0] = 1;
    }
    return *s ? (rat){0} : r;
}

static int compare_abs(const qinteger *a, const qinteger *b)
{
    if (size(a) != size(b))
        return size(a) < size(b) ? -1 : 1;
    for (int i = size(a) - 1; i >= 0; i--)
        if (a->limb[i] != b->limb[i])
            return a->limb[i] < b->limb[i] ? -1 : 1;
    return 0;
}

/* All operations below write into fresh zero-initialized destinations. */
static int product(qinteger *z, const qinteger *a, const qinteger *b)
{
    int m = size(a), n = size(b);
    if (!m || !n)
        return 1;
    if (m + n > Q_LIMBS + 1)
        return 0;
    for (int i = 0; i < m; i++) {
        uint64_t carry = 0;
        for (int j = 0; j < n; j++) {
            /* At most (BASE - 1)^2 + 2*(BASE - 1) = BASE^2 - 1. */
            uint64_t t = (uint64_t)a->limb[i] * b->limb[j] + z->limb[i+j] + carry;
            z->limb[i+j] = (uint32_t)(t % BASE);
            carry = t / BASE;
        }
        if (carry) {
            if (i + n == Q_LIMBS)
                return 0;
            z->limb[i+n] = (uint32_t)carry;
        }
    }
    int length = m + n;
    if (length > Q_LIMBS || !z->limb[length-1])
        length--;
    z->used = (a->used < 0) == (b->used < 0) ? length : -length;
    return 1;
}

static int sum(qinteger *z, const qinteger *a, const qinteger *b)
{
    if (compare_abs(a, b) < 0)
        return sum(z, b, a);
    int subtract = (a->used < 0) != (b->used < 0);
    int n = size(a);
    int64_t carry = 0;
    for (int i = 0; i < n; i++) {
        int64_t y = i < size(b) ? b->limb[i] : 0;
        int64_t t = a->limb[i] + carry + (subtract ? -y : y);
        carry = (t >= BASE) - (t < 0);
        z->limb[i] = (uint32_t)(t - carry * BASE);
    }
    if (carry) {
        if (n == Q_LIMBS)
            return 0;
        z->limb[n++] = 1;
    }
    while (n && !z->limb[n-1])
        n--;
    z->used = a->used < 0 ? -n : n;
    return 1;
}

rat qneg(rat a)
{
    if (!qvalid(a))
        return (rat){0};
    a.num.used = -a.num.used;
    return a;
}

rat qadd(rat a, rat b)
{
    rat r = {0};
    qinteger left = {0}, right = {0};
    if (!qvalid(a) || !qvalid(b) ||
        !product(&left, &a.num, &b.den) || !product(&right, &b.num, &a.den) ||
        !sum(&r.num, &left, &right) || !product(&r.den, &a.den, &b.den))
        return (rat){0};
    return r;
}

rat qsub(rat a, rat b)
{
    return qadd(a, qneg(b));
}

rat qmul(rat a, rat b)
{
    rat r = {0};
    if (!qvalid(a) || !qvalid(b) ||
        !product(&r.num, &a.num, &b.num) || !product(&r.den, &a.den, &b.den))
        return (rat){0};
    return r;
}

rat qdiv(rat a, rat b)
{
    if (!qvalid(b) || !b.num.used)
        return (rat){0};
    rat inverse = {.num = b.den, .den = b.num};
    if (inverse.den.used < 0) {
        inverse.num.used = -inverse.num.used;
        inverse.den.used = -inverse.den.used;
    }
    return qmul(a, inverse);
}

int qcmp(rat a, rat b)
{
    qinteger left = {0}, right = {0};
    if (!qvalid(a) || !qvalid(b) ||
        !product(&left, &a.num, &b.den) || !product(&right, &b.num, &a.den))
        return 2;
    if ((left.used < 0) != (right.used < 0))
        return left.used < 0 ? -1 : 1;
    int order = compare_abs(&left, &right);
    return left.used < 0 ? -order : order;
}
