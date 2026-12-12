"""Exact inner products and their bounded integer images for native replay."""

from fractions import Fraction
from functools import cache
from math import gcd, isqrt, lcm


@cache
def split(square):
    """Factor sqrt(q) = t sqrt(r), t rational and r square-free, for small q."""
    rest = square.numerator * square.denominator
    factor, d = 1, 2
    while d*d <= rest:
        while rest % (d*d) == 0:
            rest //= d*d
            factor *= d
        d += 1
    return Fraction(factor, square.denominator), rest


def integers(xs):
    scale = lcm(*(v.denominator for v in xs))
    return [v.numerator * (scale // v.denominator) for v in xs], scale


def check_inner(left, right, target):
    """Divide by a common radical, verifying rational ratios by squaring."""
    if len(left) != len(right) or not 1 <= len(left) <= 8 or target not in (0, 1):
        raise ValueError("invalid inner product shape or target")
    anchor = Fraction(1) if target else None
    total = Fraction(0)
    for (s, u), (t, v) in zip(left, right):
        for sign, q in ((s, u), (t, v)):
            if (sign not in (-1, 0, 1) or not isinstance(q, (int, Fraction))
                    or not 0 <= q <= 1 or (sign == 0) != (q == 0)):
                raise ValueError("invalid signed square")
        if not s*t:
            continue
        anchor = anchor or Fraction(u*v)
        ratio = Fraction(u*v) / anchor
        root = Fraction(isqrt(ratio.numerator), isqrt(ratio.denominator))
        if root**2 != ratio:
            raise ValueError("incommensurate radicals")
        total += s*t*root
    if total != target:
        raise ValueError(f"nonzero scaled inner product residual {total - target}")


def job(kind, left, right, target):
    """Return kind, count, scaled target and interleaved integer factors."""
    check_inner(left, right, target)
    if kind == 1:
        if left != right or target != 1:
            raise ValueError("expected a normalization")
        xs, scale = integers([q for _, q in left])
        ys = [1] * len(xs)
    elif kind in (2, 3):
        # Independent reduction for the native computation. If the two
        # square-free parts are r and w, sqrt(r*w)=g*sqrt((r/g)*(w/g)).
        common = 1 if target else None
        x, y = [], []
        for (s, u), (t, v) in zip(left, right):
            if not s*t:
                x.append(0)
                y.append(0)
                continue
            a, r = split(u)
            b, w = split(v)
            g = gcd(r, w)
            radical = (r // g) * (w // g)
            common = common or radical
            if radical != common:
                raise ValueError("no common radical for native replay")
            x.append(s*a*g)
            y.append(t*b)
        xs, dx = integers(x)
        ys, dy = integers(y)
        scale = dx*dy
    else:
        raise ValueError("invalid job kind")
    terms = [a*b for a, b in zip(xs, ys)]
    if (max(map(abs, xs + ys)) >= 2**63 or sum(map(abs, terms)) >= 2**63
            or sum(terms) != target * scale):
        raise ArithmeticError("unsafe or inconsistent integer reduction")
    return (kind, len(terms), target * scale, *(z for pair in zip(xs, ys) for z in pair))
