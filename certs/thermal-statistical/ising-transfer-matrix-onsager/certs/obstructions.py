"""Uniform finite-temperature gap, frustrated cycles and an overflow bound."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import comb


# Sparse polynomials in x and y with exponent pairs as keys.
def _sum(*polynomials):
    result = Counter()
    for poly in polynomials:
        result.update(poly)
    return {ij: c for ij, c in result.items() if c}


def _multiply(p, q):
    result = Counter()
    for (i, j), a in p.items():
        for (k, l), b in q.items():
            result[i+k, j+l] += a*b
    return _sum(result)


def _scale(factor, p):
    return {ij: factor*c for ij, c in p.items()}


def _delta(p):
    """Apply y times the derivative with respect to y."""
    return {(i, j): c*j for (i, j), c in p.items() if j}


def _shift(p):
    """Set y = 1 and x = 1 + t. Return coefficients in ascending powers of t."""
    result = Counter()
    for (i, _), c in p.items():
        for k in range(i + 1):
            result[k] += c * comb(i, k)
    return [result[k] for k in range(max(result, default=0) + 1)]


def _spectrum(a, d, b):
    """2xy T has diagonal A ± D, off-diagonal B and eigenvalues A ± R."""
    if (_sum(a, d) != {(2, 2): 2} or _sum(a, _scale(-1, d)) != {(2, 0): 2}
            or b != {(0, 1): 2}):
        raise ValueError("incorrect scaled matrix")
    r2 = _sum(_multiply(d, d), _multiply(b, b))
    determinant = _sum(_multiply(a, a), _scale(-1, r2))
    if determinant != {(4, 2): 4, (0, 2): -4}:
        raise ValueError("incorrect determinant")

    # These identities give delta(log((A+R)/(2xy))) = D/R. The positive
    # B^2 term keeps R strictly positive, including at D = 0.
    if _delta(a) != _sum(a, d) or _delta(r2) != _scale(2, _sum(r2, _multiply(a, d))):
        raise ValueError("incorrect eigenvalue derivative")
    d0, r20 = _shift(d), _shift(r2)
    if any(d0) or any(r20[1:]) or r20[0] != 4:
        raise ValueError("nonzero spontaneous magnetization or singular limit")

    # For all t > 0 the smaller polynomial is positive and the difference
    # is the positive constant 4. Dividing by 2x gives the gap 2/x.
    plus = _shift(_sum(a, {(0, 0): 2}))
    minus = _shift(_sum(a, {(0, 0): -2}))
    gap = [p - q for p, q in zip(plus, minus, strict=True)]
    if minus != [0, 4, 2] or gap != [4, 0, 0]:
        raise ValueError("failed gap certificate")
    return {
        "kind": "perron", "twice_x_lambda_plus_in_t": plus,
        "twice_x_lambda_minus_in_t": minus, "twice_x_gap_in_t": gap,
        "magnetization_numerator_at_y1": d0, "radicand_at_y1": r20,
    }


def _cycle_states(n):
    for s in product((-1, 1), repeat=n):
        edges = list(zip(s, s[1:] + s[:1]))
        yield sum(a*b for a, b in edges), sum(a != b for a, b in edges)


def _plaquette(n, states):
    # A closed cycle has an even number of spin flips.
    for energy, satisfied in states:
        if satisfied % 2 or energy != n - 2*satisfied:
            raise ValueError("invalid antiferromagnetic bond count")
    histogram = Counter(energy for energy, _ in states)
    target = {-1: 6, 3: 2} if n == 3 else {-4: 2, 0: 12, 4: 2}
    if len(states) != 1 << n or histogram != target:
        raise ValueError("invalid plaquette spectrum")
    return {
        "kind": "antiferromagnet", "sites": n,
        "energies": [e for e, _ in states],
        "satisfied": [s for _, s in states],
        "max_satisfied": max(s for _, s in states),
        "ground_energy": min(histogram), "degeneracy": histogram[min(histogram)],
    }


def _overflow(n, x, ratio):
    a, b = x + 1/x, x - 1/x
    z = a**n + b**n
    numerator = a**(n-1)*b + b**(n-1)*a
    largest = ((1 << 24) - 1) << 104
    midpoint = largest + (1 << 103)  # round-to-nearest overflow threshold
    if min(a**n, b**n, numerator, z) <= midpoint:
        raise ValueError("missing binary32 overflow")
    scaled_z = 1 + ratio**n
    correlation = (ratio + ratio**(n-1)) / scaled_z
    if z != a**n * scaled_z or correlation != numerator / z or not 0 < correlation < 1:
        raise ValueError("incorrect normalized correlation")
    return {
        "kind": "binary32", "n": n, "x": str(x), "max_finite": largest,
        "overflow_midpoint": midpoint, "z": str(z), "scaled_z": str(scaled_z),
        "ratio": str(ratio), "correlation_ring_r1": str(correlation),
    }


def records():
    yield _spectrum({(2, 2): 1, (2, 0): 1}, {(2, 2): 1, (2, 0): -1}, {(0, 1): 2})
    for n in (3, 4):
        yield _plaquette(n, list(_cycle_states(n)))
    yield _overflow(100, Fraction(3), Fraction(4, 5))


def mutations():
    a, d, b = {(2, 2): 1, (2, 0): 1}, {(2, 2): 1, (2, 0): -1}, {(0, 1): 2}
    triangle = list(_cycle_states(3))
    triangle[1] = (-3, 3)
    square = list(_cycle_states(4))
    square[square.index((-4, 4))] = (0, 2)
    faults = (
        lambda: _spectrum(a, d, {}),
        lambda: _spectrum(a, a, b),
        lambda: _plaquette(3, triangle),
        lambda: _plaquette(4, square),
        lambda: _overflow(10, Fraction(3), Fraction(4, 5)),
        lambda: _overflow(100, Fraction(3), Fraction(5, 4)),
    )
    for fault in faults:
        try:
            fault()
        except ValueError:
            continue
        raise ValueError("undetected obstruction mutation")
    return len(faults)
