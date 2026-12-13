"""Check the line recurrence, periodization, exact factorization and null mode."""

from fractions import Fraction
from math import isqrt


_BASE = {
    "period", "h", "eps", "q", "n0", "kBT", "Q", "kappa2", "lower",
    "pivots", "phi", "rho_ind", "periodic_charge", "coulomb_projection",
}
_LINE = {"r", "line_phi0", "line_rho0", "line_tail_charge", "line_charge"}


def _require(condition, name):
    if not condition:
        raise ValueError(name)


def _rational(value):
    _require(type(value) is str, "expected rational string")
    try:
        x = Fraction(value)
    except ZeroDivisionError as exc:
        raise ValueError("zero denominator") from exc
    _require(str(x) == value, "noncanonical rational")
    return x


def _vector(values, n):
    _require(type(values) is list and len(values) == n, "vector length")
    return [_rational(value) for value in values]


def _check_matrix(row, n, h, kappa2, b):
    pivots = _vector(row["pivots"], n)
    _require(min(pivots) > 0, "nonpositive pivot")
    packed = iter(_vector(row["lower"], n * (n - 1) // 2))
    lower = [[next(packed) for _ in range(i)] + [1] for i in range(n)]

    # A symmetric stencil has the same left and right constant mode.
    inv_h2 = 1 / h**2
    for i in range(n):
        lap = [Fraction(0)] * n
        lap[i] = 2 * inv_h2
        lap[i - 1] -= inv_h2
        lap[(i + 1) % n] -= inv_h2
        _require(sum(lap) == 0, "Coulomb constant mode")
        lap[i] += kappa2
        gap = lap[i] - sum(abs(x) for j, x in enumerate(lap) if j != i)
        _require(gap == kappa2 > 0, "strict dominance")
        # It suffices to match the lower triangle of the symmetric matrices.
        # Form row i of LD once. Include every supplied nonzero, even
        # outside the expected band of the factor.
        weighted = [(k, x * pivots[k]) for k, x in enumerate(lower[i]) if x]
        for j in range(i + 1):
            entry = sum(w * lower[j][k] for k, w in weighted if k <= j and lower[j][k])
            _require(entry == lap[j], "LDL transpose residual")
    projection = _rational(row["coulomb_projection"])
    _require(projection == h * sum(b) != 0, "unscreened incompatibility")


def _check_line(row, h, eps, kappa2, charge, phi):
    r = _rational(row["r"])
    f = _rational(row["line_phi0"])
    rho = _rational(row["line_rho0"])
    _require(0 < r < 1, "decaying branch")
    # At |j| >= 1 the scaled residual is f*r**(|j|-1) times this polynomial.
    _require((2 + h*h*kappa2) * r - 1 - r*r == 0, "line recurrence")
    _require(eps * (2*f*(1-r) + h*h*kappa2*f) == charge*h, "point jump")
    _require(rho == -eps * kappa2 * f, "induced amplitude")

    # The one-sided tail starts at j=1. Convergence and the shift equation
    # determine its charge uniquely.
    tail = _rational(row["line_tail_charge"])
    _require(tail == r * (rho*h + tail), "tail recurrence")
    _require(_rational(row["line_charge"]) == rho*h + 2*tail == -charge,
             "line neutrality")
    n = len(phi)
    for j, value in enumerate(phi):
        _require(value * (1 - r**n) == f * (r**j + r**(n-j)), "image sum")


def verify(row):
    """Raise ValueError if a rational certificate or its encoding is invalid."""
    _require(type(row) is dict and set(row) in (_BASE, _BASE | _LINE), "fields")
    n = row["period"]
    _require(type(n) is int and n > 0, "period")
    h, eps, q, n0, thermal, kappa2 = (
        _rational(row[name]) for name in ("h", "eps", "q", "n0", "kBT", "kappa2")
    )
    charge = _rational(row["Q"])
    _require(min(h, eps, q, n0, thermal, kappa2) > 0 and charge != 0, "inputs")
    _require(kappa2 * eps * thermal == n0 * q**2, "Debye scale")
    phi = _vector(row["phi"], n)
    induced = _vector(row["rho_ind"], n)
    b = [charge / (h * eps)] + [Fraction(0)] * (n - 1)

    flux = [(phi[j - 1] - phi[j]) / h for j in range(n)]
    for j in range(n):
        div = (flux[(j + 1) % n] - flux[j]) / h
        _require(div + kappa2 * phi[j] == b[j], "periodic stencil")
        _require(induced[j] + eps * kappa2 * phi[j] == 0, "induced density")
    _require(_rational(row["periodic_charge"]) == h * sum(induced) == -charge,
             "periodic neutrality")

    disc = (2 + h**2 * kappa2)**2 - 4
    split = all(isqrt(x)**2 == x for x in (disc.numerator, disc.denominator))
    _require(split == ("r" in row), "missing or inapplicable line certificate")
    if split:
        _check_line(row, h, eps, kappa2, charge, phi)
    _check_matrix(row, n, h, kappa2, b)


def check_corpus(rows):
    """Check coverage after individual row verification."""
    cases = [(row["period"], row["Q"].startswith("-"), row.get("r")) for row in rows]
    required = {
        (size, negative, root)
        for size in (1, 2, 3, 4, 5, 7, 8, 12, 17)
        for negative in (False, True)
        for root in ("1/32", "1/3", "1/2", "2/3", "9/10", "63/64", None)
    }
    _require(len(cases) == len(required) and set(cases) == required, "shield coverage")
