"""Condon–Shortley CG coefficients from the alternating factorial sum.

Arguments are doubled. A signed square (s, q) denotes s times the positive
root of q. The zero convention is unique, including forbidden entries.
"""

from fractions import Fraction
from functools import cache
from math import factorial, prod

ZERO = 0, Fraction(0)
TRIANGLE, PROJECTION, PARITY, WEIGHT = 1, 2, 4, 8


def obstruction(a, m, b, n, c, p):
    """Return every failed selection rule as a bit mask."""
    mask = 0
    if not abs(a - b) <= c <= a + b:
        mask |= TRIANGLE
    if m + n != p:
        mask |= PROJECTION
    if (a + b + c) % 2:
        mask |= PARITY
    if any(abs(z) > j or (j - z) % 2 for j, z in ((a, m), (b, n), (c, p))):
        mask |= WEIGHT
    return mask


def expansion(a, m, b, n, c, p):
    """Return prefactor squared, lower summation bound and signed terms."""
    if obstruction(a, m, b, n, c, p):
        raise ValueError("no Racah expansion for forbidden weights")
    s = (a + b + c) // 2
    u, v, w = s - c, (a - m) // 2, (b + n) // 2
    x, y = (c - b + m) // 2, (c - a - n) // 2
    factors = (u, s - a, s - b, v, a - v, w, b - w, (c + p) // 2, (c - p) // 2)
    prefactor = Fraction((c + 1) * prod(map(factorial, factors)), factorial(s + 1))
    lo, hi = max(0, -x, -y), min(u, v, w)
    terms = tuple(
        Fraction((-1) ** k, prod(map(factorial, (k, u-k, v-k, w-k, x+k, y+k))))
        for k in range(lo, hi + 1)
    )
    if not terms:
        raise ArithmeticError("empty admissible sum")
    return prefactor, lo, terms


@cache
def _allowed(a, m, b, n, c, p):
    prefactor, _, terms = expansion(a, m, b, n, c, p)
    total = sum(terms)
    return (total > 0) - (total < 0), prefactor * total**2


def cg(a, m, b, n, c, p):
    if obstruction(a, m, b, n, c, p):
        return ZERO
    return _allowed(a, m, b, n, c, p)


def threej(a, m, b, n, c, r):
    """Columns (a,m), (b,n), (c,r) with m + n + r = 0."""
    sign, square = cg(a, m, b, n, c, -r)
    phase = -1 if ((a - b - r) // 2) % 2 else 1
    return phase * sign, square / (c + 1) if sign else ZERO[1]
