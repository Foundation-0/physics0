"""Exact fluid certificates in dimensionless units and binary32 counterexamples."""

from fractions import Fraction as Q
from math import comb, factorial, isqrt


def _lagrange():
    """p = x/(1-x), t = p exp(p), with x = sigma rho and t = sigma z."""
    rows, terms = [], {}
    for n in range(1, 21):
        for k in range(1, n + 1):
            # [x^n] t^k = [x^n] p^k exp(k p).
            power = sum(Q(k**j * comb(n - 1, k + j - 1), factorial(j))
                        for j in range(n - k + 1))
            terms[n, k] = Q((-k)**(k - 1), factorial(k)) * power
        row = {
            "n": n, "b": str(terms[n, n]), "t": str(terms[n, 1]),
            "B": str(sum(terms[n, k] for k in range(1, n + 1))),
            "density": str(sum(k * terms[n, k] for k in range(1, n + 1))),
        }
        if n > 1:
            # [x^(n-1)] log(x/t) from log(1-x) - x/(1-x).
            row["beta"] = str(-1 - Q(1, n - 1))
        rows.append(row)
    return rows, terms


def _atan_bounds(x):
    """Successive alternating partial sums for 0 < x < 1."""
    lo = sum((-1)**k * x**(2*k + 1) / (2*k + 1) for k in range(16))
    return lo, lo + x**33 / 33


def _spheres():
    # Unit diameter. Divide sphere volumes by pi before taking ratios.
    v = Q(1, 6)
    b2 = Q(4, 3) / (2 * v)
    # Integral of r^2 times the unit-ball overlap (4+r)(2-r)^2/12.
    radial = sum(Q(c, j + 3) for j, c in enumerate([16, -12, 0, 1])) / 12
    b3 = 4 * radial / (3 * v**2)

    # Eq. (16), https://arxiv.org/pdf/cond-mat/0410080#page=3.
    # acos(1/3) = pi/2 - atan(sqrt(2)/4). Use Machin's formula for pi.
    a, b = _atan_bounds(Q(1, 5))
    c, d = _atan_bounds(Q(1, 239))
    pi_lo, pi_hi = 16*a - 4*d, 16*b - 4*c
    scale = 10**12
    root = Q(isqrt(2 * scale**2), scale)
    upper = root + Q(1, scale)
    lo = (Q(1283, 2) + (438*root + 4131*_atan_bounds(root/4)[0]) / pi_hi) / 70
    hi = (Q(1283, 2) + (438*upper + 4131*_atan_bounds(upper/4)[1]) / pi_lo) / 70
    if pi_hi >= Q(22, 7):
        raise ValueError("pi upper bound failed")
    grid = Q(1, 10**6)
    return [{
        "B2": str(b2), "B3": str(b3), "B3_over_B2_squared": str(b3 / b2**2),
        "B4_lo": str(grid * (lo // grid)), "B4_hi": str(-grid * (-hi // grid)),
        "fcc_squared_upper": str(Q(22, 7)**2 / 18),
    }]


def _divide(numerator, pole):
    """Ordinary power series division by (1-eta)^pole."""
    coefficients = []
    for i in range(30):
        value = numerator[i] if i < len(numerator) else 0
        for j in range(1, min(i, pole) + 1):
            value -= (-1)**j * comb(pole, j) * coefficients[i-j]
        coefficients.append(value)
    return coefficients


def _round32(q):
    """Exact nearest-even rounding in the normal range of these examples."""
    if not q:
        return Q(0)
    e = q.numerator.bit_length() - q.denominator.bit_length()
    if abs(q) < Q(2)**e:
        e -= 1
    if not -126 <= e < 127:
        raise ValueError("outside witness range")
    step = Q(2)**(e - 23)
    return round(q / step) * step


def _alternating(items):
    acc = Q(0)
    for item in items:
        acc = _round32(acc + _round32(item))
    return {"exact": str(sum(items)), "binary32": str(acc)}


def generate():
    """Generate all tables without reading saved certificates."""
    rods, terms = _lagrange()
    compressibility = _divide([1, 1, 1], 3)
    virial = _divide([1, 2, 3], 2)
    cs = _divide([1, 1, 1, -1], 3)
    eos = [{"n": i + 1, "py_c": c, "py_v": v, "cs": s}
           for i, (c, v, s) in enumerate(zip(compressibility, virial, cs))]

    examples = []
    for m, x in [(16, Q(3, 4)), (20, Q(15, 16))]:
        items = [sum(terms[n, k] * x**n for n in range(k, m + 1))
                 for k in range(1, m + 1)]
        examples.append({"kind": "reversion", "x": str(x), "m": m,
                         **_alternating(items)})
    for shift in (10, 13, 26):
        x = 1 - Q(1, 2**shift)
        items = [comb(3, k) * (-x)**k for k in range(4)]
        gap = _round32(1 - _round32(x))
        examples.append({"kind": "cube", "eta": str(x), **_alternating(items),
                         "factored": str(_round32(_round32(gap*gap) * gap))})
    return {"tonks": rods, "sphere": _spheres(), "eos": eos, "binary32": examples}
