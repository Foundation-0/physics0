"""Independent checks of Ritz lines, angular E1 matrix elements and binary32 gaps."""

from fractions import Fraction as F
from functools import cache
from itertools import combinations, product
from math import comb, factorial


def require(condition, label):
    if not condition:
        raise ValueError(label)


def reject(label, check, *args):
    try:
        check(*args)
    except ValueError as exc:
        if str(exc) == label:
            return 1
        raise
    raise ValueError(f"undetected corruption: {label}")


def record(actual, expected, label):
    require(actual == expected and all(type(actual[k]) is type(v) for k, v in expected.items()),
            label)


def ritz(lines):
    count = 0
    for i, j, k in combinations(range(1, 65), 3):
        require(lines[i, j] + lines[j, k] == lines[i, k], "Ritz sum")
        count += 1
    return count


def check_lines(rows):
    names = {1: "Lyman", 2: "Balmer", 3: "Paschen", 4: "Brackett", 5: "Pfund"}
    gaps = {}
    for (i, j), row in zip(combinations(range(1, 65), 2), rows, strict=True):
        gap = F(1, i**2) - F(1, j**2)
        record(row, dict(lower=i, upper=j, series=names.get(i), nu=str(gap)), "line")
        gaps[i, j] = F(row["nu"])
        require(0 < gaps[i, j] < F(1, i*i), "series limit")
    triples = ritz(gaps)
    require(gaps[2, 3] == F(5, 36) and gaps[1, 2] == F(3, 4), "reference lines")
    gaps[1, 3] += F(1, 10**30)
    return dict(lines=len(gaps), triples=triples, named=sum(i in names for i, _ in gaps),
                mutations=reject("Ritz sum", ritz, gaps))


@cache
def legendre(l, order):
    """Polynomial d^order P_l(t) from Rodrigues' formula."""
    return tuple((2*i-l-order, F((-1)**(l-i)*comb(l, i)*factorial(2*i),
                                2**l*factorial(l)*factorial(2*i-l-order)))
                 for i in range(l+1) if 2*i >= l+order)


def angular_square(l, m, lp, mp, q):
    # Azimuthal integration of exp(i (m+q-m') phi).
    if m + q != mp:
        return F(0)
    a, b, c = abs(m), abs(mp), abs(q)
    require((a+b+c) % 2 == 0, "non-polynomial polar integral")
    power = (a+b+c)//2
    # Polar integral in t=cos(theta). C^1_0 contributes t, C^1_±1
    # contributes sqrt(1-t²)/sqrt(2). Phases drop out of the square.
    integral = F(0)
    for (i, x), (j, y) in product(legendre(l, a), legendre(lp, b)):
        degree = i + j + 1 - c
        if degree % 2 == 0:
            for k in range(power+1):
                integral += x*y*F(2*(-1)**k*comb(power, k), degree + 2*k + 1)
    norm = F((2*l+1)*(2*lp+1)*factorial(l-a)*factorial(lp-b),
             4*(1+c)*factorial(l+a)*factorial(lp+b))
    return norm*integral**2


def check_dipoles(rows):
    states = [(l, m) for l in range(6) for m in range(-l, l+1)]
    labels = product(states, states, range(-1, 2))
    total = allowed = same_l = 0
    strengths = {state: F(0) for state in states}
    for ((l, m), (lp, mp), q), row in zip(labels, rows, strict=True):
        square = angular_square(l, m, lp, mp, q)
        record(row, dict(l=l, m=m, lp=lp, mp=mp, q=q, square=str(square)), "dipole")
        require((square > 0) == (abs(lp-l) == 1 and mp-m == q), "E1 support")
        strengths[l, m] += square
        total += 1
        allowed += square > 0
        if l == lp:
            require(square == 0, "same-parity transition")
            same_l += 1
    # For l=5 the target l'=6 is outside the angular grid.
    require(all(v == 1 for (l, _), v in strengths.items() if l < 5), "E1 sum rule")
    return dict(elements=total, allowed=allowed, forbidden=total-allowed, same_l_zero=same_l)


def binary32(value):
    """Nearest-even encoding for zero and positive normal inputs, using integers."""
    if not value:
        return "00000000", F(0)
    require(value > 0, "negative binary32 input")
    p, q = value.numerator, value.denominator
    exponent = p.bit_length() - q.bit_length()
    if (p << max(-exponent, 0)) < (q << max(exponent, 0)):
        exponent -= 1
    p <<= max(23 - exponent, 0)
    q <<= max(exponent - 23, 0)
    significand, rem = divmod(p, q)
    if 2*rem > q or (2*rem == q and significand % 2):
        significand += 1
    if significand == 1 << 24:
        significand >>= 1
        exponent += 1
    require(-126 <= exponent <= 127 and 2**23 <= significand < 2**24, "binary32 domain")
    bits = ((exponent+127) << 23) | (significand - 2**23)
    return f"{bits:08x}", significand * F(2)**(exponent-23)


def check_radio(rows):
    require(binary32(1+F(1, 2**24))[1] == 1 and
            binary32(1+F(3, 2**24))[1] == 1+F(1, 2**22), "ties to even")
    levels = [200, 500, 10**4, 10**5, 10**6, 10**7, 22500000]
    errors = []
    for n, row in zip(levels, rows, strict=True):
        # Squares in signed 64-bit arithmetic, then independently round the
        # casts, both quotients and the subtraction, in that order.
        a, b = (binary32(t*t)[1] for t in (n, n+1))
        require(a < b and (n+1)**2 < 2**63, "denominator collision")
        left, u = binary32(1/a)
        right, v = binary32(1/b)
        naive, gap = binary32(u-v)
        exact = F(1, n**2) - F(1, (n+1)**2)
        require(exact*(n*(n+1))**2 == 2*n+1, "factored gap")
        rounded, best = binary32(exact)
        error = abs(gap-exact)/exact
        require(gap == u-v and 0 < abs(best-exact)/exact <= F(1, 2**24) < error,
                "cancellation witness")
        record(row, dict(n=n, left=left, right=right, exact=str(exact), naive=naive,
                         rounded=rounded, relative_error=str(error)), "binary32")
        errors.append(error)
    require(errors[-1] == 1 and gap == 0 and best > 0, "missing collapse")
    require(errors[-2] > F(1, 10), "missing large error")
    return dict(witnesses=len(errors), collapses=errors.count(1))


def verify(lines, angular, radio):
    radio = list(radio)
    counts = check_lines(lines) | check_dipoles(angular) | check_radio(radio)
    bad = dict(l=0, m=0, lp=0, mp=0, q=0, square="1/3")
    # Supply the first unchanged polarization, then a forbidden s→s element.
    prefix = [dict(bad, q=-1, square="0"), bad]
    counts["mutations"] += reject("dipole", check_dipoles, prefix)
    counts["mutations"] += reject("line", check_lines, [dict(lower=1, upper=2, series="Balmer", nu="3/4")])
    for index in (0, -1):
        altered = radio.copy()
        altered[index] = dict(radio[index], naive=radio[index]["rounded"])
        counts["mutations"] += reject("binary32", check_radio, altered)
    return counts
