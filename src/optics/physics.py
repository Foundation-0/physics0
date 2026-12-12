"""Exact optical certificates in units where [X, P] = i/2."""

from fractions import Fraction as Q
from itertools import product
from math import isqrt
from typing import NamedTuple


SCHEMA = {
    "splitter": (
        ("p", "q"),
        ("r", "t", "a", "b", "ur", "ui", "vr", "vi", "m00r", "m00i",
         "m01r", "m01i", "m11r", "m11i", "p0", "p1"),
    ),
    "hom": (
        ("R", "w"),
        ("T", "amp", "dist", "p20", "p11", "p02", "visibility"),
    ),
    "cavity": (
        ("L", "c1", "c2"),
        ("g1", "g2", "product", "A", "B", "C", "D", "det", "trace", "stable", "growth"),
    ),
    "jc": (
        ("g", "n", "delta", "kappa", "gamma"),
        ("disc", "cooperativity", "gap", "strong"),
    ),
    "airy": (
        ("R", "x"),
        ("coefficient", "peak", "T", "h", "lo", "hi", "phase_min", "phase_max",
         "fmin", "fmax"),
    ),
    "fock": (
        ("N", "n"),
        ("aa_dag", "a_dag_a", "commutator", "defect"),
    ),
    "squeeze": (
        ("s",),
        ("u", "v", "symplectic", "xvar", "pvar", "xp", "det"),
    ),
}


def _require(condition, message):
    if not condition:
        raise ValueError(message)


def _rational(value):
    _require(type(value) in (int, Q), "expected an integer or Fraction")
    return Q(value)


class _Complex(NamedTuple):
    real: Q
    imag: Q = Q(0)

    def __add__(self, other):
        return _Complex(self.real + other.real, self.imag + other.imag)

    def __sub__(self, other):
        return _Complex(self.real - other.real, self.imag - other.imag)

    def __mul__(self, other):
        return _Complex(self.real * other.real - self.imag * other.imag,
                        self.real * other.imag + self.imag * other.real)

    def conjugate(self):
        return _Complex(self.real, -self.imag)

    def norm2(self):
        return self.real**2 + self.imag**2


def _multiply(left, right):
    return tuple(tuple(row[0] * col[0] + row[1] * col[1]
                       for col in zip(*right)) for row in left)


def _det(m):
    return m[0][0] * m[1][1] - m[0][1] * m[1][0]


def _dagger(matrix):
    return tuple(tuple(x.conjugate() for x in col) for col in zip(*matrix))


def _unit_circle(x):
    return (1 - x*x) / (1 + x*x), 2*x / (1 + x*x)


def _splitter(p, q):
    _require(abs(p) <= 1, "splitter parameter outside [-1,1]")
    r, t = _unit_circle(p)
    z = _Complex(*_unit_circle(q))
    zero, one = _Complex(Q(0)), _Complex(Q(1))
    identity = ((one, zero), (zero, one))
    splitter = ((_Complex(r), _Complex(t)), (_Complex(-t), _Complex(r)))
    phased = _multiply(((z, zero), (zero, one)), splitter)
    mzi = _multiply(_dagger(splitter), phased)
    for matrix, determinant in ((splitter, one), (phased, z), (mzi, z)):
        _require(_multiply(_dagger(matrix), matrix) == identity, "nonunitary matrix")
        _require(_det(matrix) == determinant, "incorrect phase determinant")
    _require(mzi[1][0] == mzi[0][1], "asymmetric transfer")
    return (r, t, *z, *phased[0][0], *phased[0][1],
            *mzi[0][0], *mzi[0][1], *mzi[1][1],
            mzi[0][0].norm2(), mzi[1][0].norm2())


def _hom(R, w):
    """Interpolate incoherently between orthogonal and parallel polarizations."""
    _require(0 <= R <= 1 and 0 <= w <= 1, "invalid power or squared overlap")
    T = 1 - R
    amplitude = R - T
    distinguishable = R**2 + T**2
    p11 = distinguishable - 2*R*T*w
    p20 = w * (2 * R * T) + (1 - w) * R * T
    visibility = 2*R*T / distinguishable
    _require(2*p20 + p11 == 1, "two-photon normalization failed")
    return T, amplitude, distinguishable, p20, p11, p20, visibility


def _cavity(L, c1, c2):
    """Signed mirror curvatures, sampled immediately after reflection at mirror 1."""
    _require(L > 0, "cavity length must be positive")
    travel = ((1, L), (0, 1))
    mirror1 = ((1, 0), (-2*c1, 1))
    mirror2 = ((1, 0), (-2*c2, 1))
    matrix = _multiply(_multiply(mirror1, travel), _multiply(mirror2, travel))
    (A, B), (C, D) = matrix
    det, trace = _det(matrix), A + D
    g1, g2 = 1 - L*c1, 1 - L*c2
    _require(det == 1 and trace == 4*g1*g2 - 2, "invalid cavity identity")
    # The inclusive trace test alone does not exclude a Jordan block.
    stable = int(0 <= g1*g2 <= 1)
    # At least one eigenvalue has modulus >= |trace|/2. Their product is 1.
    growth = max(1, abs(trace) / 2)
    return g1, g2, g1*g2, A, B, C, D, det, trace, stable, growth


def _jc(g, n, delta, kappa, gamma):
    _require(g >= 0 and kappa > 0 and gamma > 0, "invalid rate")
    _require(n.denominator == 1 and 0 <= n <= 1024, "invalid excitation number")
    # Rescale one basis vector to absorb sqrt(n+1) into the off-diagonal entries.
    block = ((delta / 2, g*(n + 1)), (g, -delta / 2))
    trace = block[0][0] + block[1][1]
    discriminant = trace**2 - 4*_det(block)
    gap = 4*g - abs(kappa - gamma)
    return discriminant, g**2 / (kappa * gamma), gap, int(gap > 0)


def half_power_bracket(h, lo, hi):
    """Does [lo, hi) enclose sqrt(h) in the physical phase domain?"""
    h, lo, hi = map(_rational, (h, lo, hi))
    return 0 <= lo < hi <= 1 and lo**2 <= h < hi**2


def _airy(R, x):
    """Lossless equal mirrors. R is power reflectivity, x = sin²(phase/2)."""
    _require(Q(1, 4) <= R < 1 and 0 <= x <= 1, "invalid Airy parameters")
    coefficient = 4*R / (1 - R)**2

    def transmission(y):
        return 1 / (1 + coefficient*y)

    h = 1 / coefficient
    scale = 10**6
    lo = Q(isqrt((h.numerator * scale**2) // h.denominator), scale)
    hi = lo + Q(1, scale)
    _require(half_power_bracket(h, lo, hi) and transmission(h) == Q(1, 2),
             "invalid half-power bracket")
    # Integrate 1/sqrt(1-t²) between 0 and y to bound asin(y) by y and y/(1-y²).
    phase_min, phase_max = 2*lo, 2*hi / (1 - h)
    fmin = Q(333, 106) / phase_max
    fmax = Q(355, 113) / phase_min
    return coefficient, transmission(0), transmission(x), h, lo, hi, phase_min, phase_max, fmin, fmax


def _fock(N, n):
    _require(N.denominator == n.denominator == 1 and 1 <= N <= 1024 and 0 <= n <= N,
             "invalid Fock state or cutoff")
    # On (a†)^j |0>, creation has weight 1 and annihilation has weight j.
    # An absent intermediate state makes that entire operator path vanish.
    aa_dag = n + 1 if n < N else 0
    a_dag_a = n if n > 0 else 0
    commutator = aa_dag - a_dag_a
    return aa_dag, a_dag_a, commutator, commutator - 1


def covariance_det(xvar, pvar, xp):
    """Check a one-mode physical covariance, returning its determinant."""
    xvar, pvar, xp = map(_rational, (xvar, pvar, xp))
    det = xvar*pvar - xp**2
    _require(xvar > 0 and pvar > 0 and det >= Q(1, 16), "unphysical covariance")
    return det


def _squeeze(s):
    _require(s > 0, "squeeze scale must be positive")
    u, v = (s + 1/s) / 2, (s - 1/s) / 2
    symplectic = _det(((u, -v), (-v, u)))
    xvar, pvar = (u - v)**2 / 4, (u + v)**2 / 4
    det = covariance_det(xvar, pvar, 0)
    _require(symplectic == 1 and det == Q(1, 16), "invalid pure squeeze")
    return u, v, symplectic, xvar, pvar, 0, det


_COMPUTE = {
    "splitter": _splitter, "hom": _hom, "cavity": _cavity, "jc": _jc,
    "airy": _airy, "fock": _fock, "squeeze": _squeeze,
}


def compute(kind, *inputs):
    """Return ordered exact outputs for a bounded input tuple in SCHEMA."""
    _require(kind in SCHEMA and len(inputs) == len(SCHEMA[kind][0]), "invalid family or arity")
    values = tuple(map(_rational, inputs))
    limit = {"hom": 64, "airy": 10000, "fock": 1024}.get(kind, 16)
    for field, value in zip(SCHEMA[kind][0], values):
        bound = 1024 if field == "n" else limit
        _require(abs(value.numerator) <= bound and value.denominator <= bound,
                 "input exceeds certificate limits")
    return _COMPUTE[kind](*values)


def cases():
    """Deterministic examples spanning generic, limiting and obstructed cases."""
    for pair in product((-1, Q(-2, 3), Q(-1, 2), Q(-1, 3), 0, Q(1, 3), Q(1, 2), Q(2, 3), 1),
                        (-2, -1, Q(-1, 2), 0, Q(1, 2), 1, 2)):
        yield "splitter", pair

    powers = (0, Q(1, 16), Q(1, 4), Q(9, 25), Q(1, 2), Q(16, 25),
              Q(3, 4), Q(15, 16), Q(63, 64), 1)
    for pair in product(powers, (0, Q(1, 2), 1)):
        yield "hom", pair

    half = Q(1, 2)
    for L in (Q(1), Q(2), Q(3, 2), Q(1, 3)):
        for left, right in ((0, 0), (1, 1), (2, 2), (0, 1), (1, 0), (3, 3),
                            (0, 2), (half, half), (half, Q(1, 4)), (3*half, 3*half),
                            (0, half), (-1, -half)):
            yield "cavity", (L, left / L, right / L)

    for n in (0, 1, 3, 24, 1024):
        for g, delta, kappa, gamma in (
            (0, 0, 1, 1), (0, 2, 1, 3), (1, 0, 1, 1), (1, 3, 5, 1),
            (half, -3, 1, 5), (2, 0, 5, 1), (Q(3, 5), half, Q(1, 4), Q(5, 2)),
            (Q(1, 16), Q(-1, 8), 1, Q(5, 4)),
        ):
            yield "jc", (g, n, delta, kappa, gamma)

    for R in (Q(1, 4), half, Q(9, 10), Q(99, 100), Q(999, 1000), Q(9999, 10000)):
        for x in (0, Q(1, 10000), half, 1):
            yield "airy", (R, x)
        h = (1 - R)**2 / (4*R)
        if h.denominator <= 10000:
            yield "airy", (R, h)

    for N in (1, 2, 4, 7, 15, 32):
        for n in range(N + 1):
            yield "fock", (N, n)
    for n in (0, 1, 512, 1023, 1024):
        yield "fock", (1024, n)

    for s in (Q(1, 16), Q(1, 8), Q(1, 4), Q(1, 3), half, Q(2, 3), Q(3, 4),
              1, Q(4, 3), Q(3, 2), 2, 3, 4, 8, 16):
        yield "squeeze", (s,)
