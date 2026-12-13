"""Exact chain identities, first by coefficients and then by rational evaluation."""

from collections import Counter, defaultdict
from fractions import Fraction
from math import comb

COUPLINGS = (Fraction(5, 4), Fraction(3, 2), Fraction(2), Fraction(3))
FIELDS = (Fraction(2, 3), Fraction(1), Fraction(5, 3))


def _equal(actual, expected, name):
    if actual != expected:
        raise ValueError(f"chain {name} mismatch")


def _enumerate(n):
    """Sum over bit strings, with a set bit representing a positive spin."""
    joint = Counter()
    free = defaultdict(lambda: [0] * n)
    ring = defaultdict(lambda: [0] * n)
    for state in range(1 << n):
        flips = (state ^ (state >> 1)) & ((1 << (n - 1)) - 1)
        path = n - 1 - 2 * flips.bit_count()
        # Bit r records disagreement with site 0. The closing bond is
        # distinct even for n = 2, where the ring has two parallel bonds.
        disagree = ~state if state & 1 else state
        cycle = path + 1 - 2 * ((disagree >> (n - 1)) & 1)
        joint[cycle, 2 * state.bit_count() - n] += 1
        f, p = free[path], ring[cycle]
        for r in range(n):
            sign = 1 - 2 * ((disagree >> r) & 1)
            f[r] += sign
            p[r] += sign
    return joint, free, ring


def _trace_polynomial(n):
    """Multiply the two rows of the identity by the Laurent matrix n times."""
    monomials = (((1, 1), (-1, 0)), ((-1, 0), (1, -1)))
    trace = Counter()
    for start in (0, 1):
        row = [Counter(), Counter()]
        row[start][0, 0] = 1
        for _ in range(n):
            out = [Counter(), Counter()]
            for i in (0, 1):
                for j in (0, 1):
                    de, dm = monomials[i][j]
                    for (e, m), count in row[i].items():
                        out[j][e + de, m + dm] += count
            row = out
        trace.update(row[start])
    return trace


def _binomial(bonds, r):
    """Coefficients of (x + 1/x)^(bonds-r) (x - 1/x)^r."""
    poly = Counter()
    for i in range(r + 1):
        for j in range(bonds - r + 1):
            poly[bonds - 2 * (i + j)] += (-1)**i * comb(r, i) * comb(bonds - r, j)
    return poly


def _coefficients(n, joint, free, ring):
    _equal(sum(joint.values()), 1 << n, "state count")
    _equal(joint, _trace_polynomial(n), "joint trace")
    for r in range(n):
        f = _binomial(n - 1, r)
        p = _binomial(n, r)
        p.update(_binomial(n, n - r))
        # Some exchange exponents have zero multiplicity on a ring.
        _equal({e: row[r] for e, row in free.items() if row[r]},
               {e: 2 * c for e, c in f.items() if c}, "open coefficients")
        _equal({e: row[r] for e, row in ring.items() if row[r]},
               {e: c for e, c in p.items() if c}, "ring coefficients")


def _multiply(a, b):
    return tuple(tuple(row[0] * b[0][j] + row[1] * b[1][j] for j in (0, 1))
                 for row in a)


def _powers(matrix, n):
    powers = [((1, 0), (0, 1))]
    for _ in range(n):
        powers.append(_multiply(powers[-1], matrix))
    return powers


def _trace(a):
    return a[0][0] + a[1][1]


def _total(a):
    return sum(a[0]) + sum(a[1])


def _zero_field(n, x, powers, free, ring, plus, minus):
    t = powers[1]
    for sign, value in ((1, plus), (-1, minus)):
        image = tuple(a + sign * b for a, b in t)
        _equal(image, (value, sign * value), "eigenvector")
    ratio = (x*x - 1) / (x*x + 1)
    _equal(plus - minus, 2 / x, "gap")
    _equal(minus / plus, ratio, "decay ratio")
    z_ring, z_open = plus**n + minus**n, 2 * plus**(n - 1)
    _equal(_trace(powers[n]), z_ring, "ring partition")
    _equal(_total(powers[n - 1]), z_open, "open partition")

    def brute(histogram, r):
        return sum(row[r] * x**e for e, row in histogram.items())

    periodic, opened = [], []
    for r in range(n):
        a, b = powers[r]
        spin_pair = ((a[0], -a[1]), (-b[0], b[1]))  # S T^r S, S = diag(1, -1)
        cp = (plus**(n-r) * minus**r + minus**(n-r) * plus**r) / z_ring
        cf = ratio**r
        _equal(brute(ring, r) / z_ring, cp, "ring expectation")
        _equal(brute(free, r) / z_open, cf, "open expectation")
        _equal(_trace(_multiply(spin_pair, powers[n-r])) / z_ring, cp, "ring insertion")
        _equal(_total(_multiply(spin_pair, powers[n-1-r])) / z_open, cf, "open insertion")
        periodic.append(str(cp))
        opened.append(str(cf))
    return {
        "lambda_plus": str(plus), "lambda_minus": str(minus),
        "cosh": str(plus / 2), "sinh": str(minus / 2), "tanh": str(ratio),
        "z_open": str(z_open), "correlation_open": opened, "correlation_ring": periodic,
    }


def _evaluate(n, x, y, joint, free, ring, matrix):
    powers = _powers(matrix, n)
    z = sum(count * x**e * y**m for (e, m), count in joint.items())
    _equal(_trace(powers[n]), z, "rational trace")
    result = {"n": n, "x": str(x), "y": str(y), "z_ring": str(z),
              "states": 1 << n, "joint_terms": len(joint)}
    if y == 1:
        result.update(_zero_field(n, x, powers, free, ring, x + 1/x, x - 1/x))
    return result


def records():
    for n in range(2, 17):
        counts = _enumerate(n)
        _coefficients(n, *counts)
        for x in COUPLINGS:
            for y in FIELDS:
                t = ((x*y, 1/x), (1/x, x/y))
                yield _evaluate(n, x, y, *counts, t)


def mutations():
    n, x, y = 5, Fraction(3, 2), Fraction(2, 3)
    joint, free, ring = _enumerate(n)
    _coefficients(n, joint, free, ring)
    bad_joint = joint.copy()
    bad_joint[n, n] -= 1
    bad_joint[n, -n] += 1
    bad_free = {e: list(row) for e, row in free.items()}
    bad_free[n - 1][1] *= -1
    bad_ring = {e: list(row) for e, row in ring.items()}
    bad_ring[n][n - 1] += 1
    bad_field = ((x*y, 1/x), (1/x, x*y))
    t = ((x, 1/x), (1/x, x))
    faults = (
        lambda: _coefficients(n, bad_joint, free, ring),
        lambda: _coefficients(n, joint, bad_free, ring),
        lambda: _coefficients(n, joint, free, bad_ring),
        lambda: _evaluate(n, x, y, joint, free, ring, bad_field),
        lambda: _evaluate(n, x, Fraction(1), joint, bad_free, ring, t),
        lambda: _evaluate(n, x, Fraction(1), joint, free, bad_ring, t),
        lambda: _zero_field(n, x, _powers(t, n), free, ring, x + 1/x, x + 1/x),
    )
    for fault in faults:
        try:
            fault()
        except ValueError:
            continue
        raise ValueError("undetected chain mutation")
    return len(faults)
