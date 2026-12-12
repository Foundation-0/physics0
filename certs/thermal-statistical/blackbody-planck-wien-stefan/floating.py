"""Observed floating-point operations checked against exact rational intervals."""

import math
import struct
from fractions import Fraction as Q


class InvalidWitness(ValueError):
    pass


def require(ok, label):
    if not ok:
        raise InvalidWitness(label)


def exponential(t, degree):
    """Evaluate the lower Taylor polynomial by Horner's rule."""
    require(0 < t < degree + 2, "geometric remainder domain")
    lower = Q(1)
    for k in range(degree, 0, -1):
        lower = 1 + lower * t / k
    omitted = t ** (degree + 1) / math.factorial(degree + 1)
    return lower, lower + omitted / (1 - t / (degree + 2))


def check_small(denominator, direct, stable, eighth):
    require(Q(math.exp(1e-8)) - 1 == Q(denominator), "exact subtraction")
    # Account separately for decimal input and binary64 input rounding.
    for t in (Q(1, 10**8), Q(1e-8)):
        lo, hi = exponential(t, 15)
        series = t**2 * (1 - t/2 + t**2/12 - t**4/720 + t**6/30240 + eighth*t**8)
        # Each signed relative error is monotonic across the interval.
        direction = 1 if Q(denominator) < lo - 1 else -1
        for d in (lo - 1, hi - 1):
            y = t**3 / d
            require(abs(Q(denominator) - d) < Q(1, 2**52), "exp within one ulp")
            require(Q(1, 10**8) < direction * (1 - Q(denominator)/d) < Q(12, 10**9),
                    "cancellation in exp(x) - 1")
            require(Q(1, 10**8) < direction * (Q(direct)/y - 1) < Q(12, 10**9),
                    "binary64 direct error")
            require(abs(Q(stable)/y - 1) < Q(5, 10**16), "binary64 expm1 error")
            require(0 < 1 - series/y < Q(1, 10**87), "Bernoulli error")


def single(value):
    """Round each operation to binary32, mapping positive overflow to infinity."""
    try:
        return struct.unpack(">f", struct.pack(">f", value))[0]
    except OverflowError:
        require(value > 0, "unexpected negative overflow")
        return math.inf


def bits(value):
    return struct.unpack(">I", struct.pack(">f", value))[0]


def decode(word):
    return struct.unpack(">f", struct.pack(">I", word))[0]


def check_round(value, lo, hi):
    """Prove the whole interval rounds to one positive binary32. No ties."""
    word = bits(value)
    require(0 < word < 0x7f7fffff and decode(word) == value, "finite binary32")
    a, b, c = (Q(decode(i)) for i in (word - 1, word, word + 1))
    require((a + b)/2 < lo <= hi < (b + c)/2, "binary32 rounding cell")


def check_large(forward, direct, inverse, denominator, stable):
    lo, hi = exponential(Q(90), 230)
    # Midpoint between the largest finite single and the next power of two.
    require(lo > 2**128 - 2**103 and forward == math.inf, "positive overflow")
    require(direct == 0 and bits(direct) == 0, "positive zero quotient")
    check_round(inverse, 1/hi, 1/lo)
    require(0 < Q(inverse) < Q(1, 2**126), "subnormal exp(-90)")
    difference = 1 - Q(inverse)
    check_round(denominator, difference, difference)
    require(denominator == 1, "binary32 denominator")
    # 90^3 is exact, and division by one preserves the rounded product.
    product = 90**3 * Q(inverse)
    check_round(stable, product, product)
    lower, upper = 90**3 / (hi - 1), 90**3 / (lo - 1)
    check_round(decode(bits(stable) + 6), lower, upper)
    require(Q(4, 10**7) < 1 - Q(stable)/lower < 1 - Q(stable)/upper < Q(5, 10**7),
            "binary32 stable error")


def reject_mutations(check, observed, changes):
    for index, replacement in changes:
        altered = list(observed)
        altered[index] = replacement
        try:
            check(*altered)
        except InvalidWitness:
            continue
        raise RuntimeError(f"undetected mutation in {check.__name__} field {index}")
    return len(changes)


def main():
    x = 1e-8
    d = math.exp(x) - 1
    naive = x**3 / d
    stable = x**3 / math.expm1(x)
    small = (d, naive, stable, Q(-1, 1209600))
    check_small(*small)
    rejected = reject_mutations(check_small, small, [
        (0, math.expm1(x)), (1, stable), (2, naive), (3, -small[3]),
    ])
    print(f"binary64 x=1e-8 direct={naive:.17g} expm1={stable:.17g}")

    cube = single(90**3)
    forward = single(math.exp(90))
    direct = single(cube / single(forward - 1))
    inverse = single(math.exp(-90))
    denominator = single(1 - inverse)
    stable = single(single(cube * inverse) / denominator)
    large = (forward, direct, inverse, denominator, stable)
    check_large(*large)
    rejected += reject_mutations(check_large, large, [
        (0, decode(0x7f7fffff)), (1, -0.0), (1, stable), (2, 0.0),
        (2, decode(bits(inverse) + 1)), (3, decode(bits(1) - 1)),
        (4, 0.0), (4, decode(bits(stable) + 1)),
    ])
    print(f"binary32 x=90 exp={forward} direct={direct:+g} exp(-90)=0x{bits(inverse):08x}"
          f" stable={stable:.9g} (0x{bits(stable):08x})")
    print(f"floating PASS mutations_rejected={rejected}")


if __name__ == "__main__":
    main()
