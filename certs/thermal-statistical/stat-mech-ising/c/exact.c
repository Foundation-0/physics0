#include "exact.h"
#include <stdio.h>
#include <stdlib.h>

void require(bool condition, const char *message) {
    if (!condition) {
        fprintf(stderr, "verification failed: %s\n", message);
        exit(EXIT_FAILURE);
    }
}

I add(I a, I b) {
    I result;
    require(!__builtin_add_overflow(a, b, &result), "addition overflow");
    return result;
}

I sub(I a, I b) {
    I result;
    require(!__builtin_sub_overflow(a, b, &result), "subtraction overflow");
    return result;
}

I mul(I a, I b) {
    I result;
    require(!__builtin_mul_overflow(a, b, &result), "multiplication overflow");
    return result;
}

I neg(I a) { return sub(0, a); }

I power(I base, unsigned exp) {
    I r = 1;
    while (exp) {
        if (exp & 1u) r = mul(r, base);
        exp >>= 1;
        if (exp) base = mul(base, base);
    }
    return r;
}

/* Reject an unrepresentable magnitude before taking a remainder. */
I gcd_i(I a, I b) {
    if (a < 0) a = neg(a);
    if (b < 0) b = neg(b);
    while (b) {
        I r = a % b;
        a = b;
        b = r;
    }
    return a;
}

R rat(I n, I d) {
    require(d != 0, "zero denominator");
    if (d < 0) {
        n = neg(n);
        d = neg(d);
    }
    I g = gcd_i(n, d);
    return (R){n / g, d / g};
}

R ri(I n) { return (R){n, 1}; }

R radd(R a, R b) {
    I g = gcd_i(a.d, b.d);
    I left = b.d / g, right = a.d / g;
    return rat(add(mul(a.n, left), mul(b.n, right)), mul(a.d, left));
}

R rneg(R a) { return (R){neg(a.n), a.d}; }
R rsub(R a, R b) { return radd(a, rneg(b)); }

R rmul(R a, R b) {
    I p = gcd_i(a.n, b.d), q = gcd_i(b.n, a.d);
    return (R){mul(a.n / p, b.n / q), mul(a.d / q, b.d / p)};
}

R rdiv(R a, R b) {
    require(b.n != 0, "division by zero");
    return rmul(a, rat(b.d, b.n));
}

bool req(R a, R b) { return a.n == b.n && a.d == b.d; }
