"""Independent polynomial realization of the two-spin representation.

All arguments are doubled labels. In the basis e[r,s] = |m,n>/sqrt(w),
m = a-2r, n = b-2s and w = binom(a,r) binom(b,s). The metric is 1/w.
Consequently both total ladder operators have integer matrices.
"""

from fractions import Fraction
from functools import lru_cache
from math import comb, isqrt


def _weight(a, b, r, s):
    return comb(a, r) * comb(b, s)


def _add(out, key, value):
    if value:
        out[key] = out.get(key, 0) + value
        if not out[key]:
            del out[key]


def _down(a, b, vector):
    out = {}
    for (r, s), x in vector.items():
        _add(out, (r + 1, s), (a - r) * x)
        _add(out, (r, s + 1), (b - s) * x)
    return out


@lru_cache(maxsize=512)
def _multiplet(a, b, c):
    # The highest weight lies on r+s=k. J+ v = 0 gives
    # (r+1)v[r+1] = -(k-r)v[r]. Choose v[0] positive.
    k = (a + b - c) // 2
    vector = {(r, k - r): (-1)**r * comb(k, r) for r in range(k + 1)}
    table = {}
    for t in range(c + 1):
        norm2 = sum(Fraction(x*x, _weight(a, b, r, s))
                    for (r, s), x in vector.items())
        for (r, s), x in vector.items():
            square = Fraction(x*x, _weight(a, b, r, s)) / norm2
            table[a - 2*r, b - 2*s, c - 2*t] = (1 if x > 0 else -1, square)
        vector = _down(a, b, vector)
    return table


def cg(a, m, b, n, c, p):
    """Return the Condon–Shortley sign and exact square for doubled labels."""
    if a < 0 or b < 0 or c < abs(a - b) or c > a + b or (a + b - c) % 2:
        return 0, Fraction(0)
    # Absent coordinates include forbidden projections and internal zeros.
    return _multiplet(a, b, c).get((m, n, p), (0, Fraction(0)))


def _up(vector):
    out = {}
    for (r, s), x in vector.items():
        _add(out, (r - 1, s), r * x)
        _add(out, (r, s - 1), s * x)
    return out


def _z2(a, b, vector):
    return {key: z for key, x in vector.items()
            if (z := (a + b - 2*sum(key)) * x)}


def _casimir4(a, b, vector):
    # Expand 4(J1+J2)^2 directly on the product basis.
    out = {}
    for (r, s), x in vector.items():
        diagonal = a*(a + 2) + b*(b + 2) + 2*(a - 2*r)*(b - 2*s)
        _add(out, (r, s), diagonal * x)
        _add(out, (r - 1, s + 1), 4 * r * (b - s) * x)
        _add(out, (r + 1, s - 1), 4 * (a - r) * s * x)
    return out


def _scaled(factor, vector):
    return {k: factor*x for k, x in vector.items()} if factor else {}


def _difference(left, right):
    result = left.copy()
    for key, x in right.items():
        _add(result, key, -x)
    return result


def _check(left, right, identity, labels):
    if left != right:
        raise ValueError(f"{identity} failed at {labels}: {left} != {right}")


def _basis_column(a, b, r, s):
    labels = (a, b, r, s)
    e = {(r, s): 1}
    up, down, z = _up(e), _down(a, b, e), _z2(a, b, e)
    down_up = _down(a, b, up)
    _check(_difference(_up(down), down_up), z, "[J+,J-]", labels)
    _check(_difference(_z2(a, b, up), _up(z)), _scaled(2, up), "[2Jz,J+]", labels)
    _check(_difference(_z2(a, b, down), _down(a, b, z)), _scaled(-2, down),
           "[2Jz,J-]", labels)
    lhs = _difference(_casimir4(a, b, e), _z2(a, b, z))
    _check(_difference(lhs, _scaled(2, z)), _scaled(4, down_up),
           "4J² - (2Jz)² - 4Jz = 4J-J+", labels)


def _lift(a, b, c, p, norm2, coefficient):
    """Recover the input vector times sqrt(norm2) by exact square tests."""
    degree = (a + b - p) // 2
    out = {}
    mass = Fraction(0)
    for r in range(max(0, degree - b), min(degree, a) + 1):
        s = degree - r
        labels = (a, a - 2*r, b, b - 2*s, c, p)
        sign, square = coefficient(*labels)
        if (sign not in (-1, 0, 1) or (sign == 0) != (square == 0)
                or not isinstance(square, (Fraction, int)) or square < 0):
            raise ValueError(f"invalid signed square at {labels}")
        mass += square
        x2 = square * norm2 * _weight(a, b, r, s)
        x = isqrt(x2.numerator)
        _check(x*x, x2, "integer coordinate square", labels)
        _add(out, (r, s), sign*x)
    _check(mass, 1, "coupled norm", (a, b, c, p))
    return out


def _check_chain(a, b, c, coefficient):
    k = (a + b - c) // 2
    # Fix the scale of the supplied highest vector by v[0,k] = +1.
    # The norm of J- v determines the next scale without using the oracle.
    sign, square = coefficient(a, a, b, b - 2*k, c, c)
    if sign != 1 or not isinstance(square, (Fraction, int)) or square <= 0:
        raise ValueError(f"highest-weight phase failed at {(a, b, c)}")
    norm2 = Fraction(1, _weight(a, b, 0, k)) / square
    previous = {}
    for t in range(c + 1):
        p = c - 2*t
        labels = a, b, c, p
        step = t * (c - t + 1)
        if t:
            norm2 *= step
        vector = _lift(a, b, c, p, norm2, coefficient)
        _check(_casimir4(a, b, vector), _scaled(c*(c + 2), vector), "4J²", labels)
        _check(_up(vector), _scaled(step, previous), "J+", labels)
        if t:
            _check(_down(a, b, previous), vector, "J-", labels)
        previous = vector
    _check(_down(a, b, previous), {}, "lowest weight", (a, b, c))


def certify(a, b, coefficient):
    """Check every product-basis column and every supplied coupled vector."""
    if min(a, b) < 0:
        raise ValueError("negative doubled spin")
    for r in range(a + 1):
        for s in range(b + 1):
            _basis_column(a, b, r, s)
    states = 0
    for c in range(abs(a - b), a + b + 1, 2):
        _check_chain(a, b, c, coefficient)
        states += c + 1
    dimension = (a + 1)*(b + 1)
    _check(states, dimension, "dimension", (a, b))
    return {
        "commutator_columns": dimension,
        "z_commutator_columns": 2*dimension,
        "casimir_columns": dimension,
        "casimir_eigenvectors": states,
        "coupled_ladder_steps": 2*states,
    }
