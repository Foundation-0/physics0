"""Kramers-Wannier change of variables and its unique physical fixed point."""

from dataclasses import dataclass
from fractions import Fraction as F


@dataclass(frozen=True)
class Quadratic:
    """a + b sqrt(2) in the positive real embedding."""
    a: F
    b: F = F(0)

    def __add__(self, other):
        return Quadratic(self.a + other.a, self.b + other.b)

    def __sub__(self, other):
        return Quadratic(self.a - other.a, self.b - other.b)

    def __mul__(self, other):
        return Quadratic(self.a * other.a + 2 * self.b * other.b,
                         self.a * other.b + self.b * other.a)

    def __truediv__(self, other):
        norm = other.a**2 - 2 * other.b**2
        num = self * Quadratic(other.a, -other.b)
        return Quadratic(F(num.a, norm), F(num.b, norm))

    def positive(self):
        if self.a >= 0 and self.b >= 0:
            return bool(self.a or self.b)
        if self.a < 0:
            return self.b > 0 and 2 * self.b**2 > self.a**2
        return self.a**2 > 2 * self.b**2

    def pair(self):
        return [str(self.a), str(self.b)]


ONE = Quadratic(F(1))
TWO = ONE + ONE
ROOT = Quadratic(F(0), F(1))
VC = ROOT - ONE


def fixed_point(v):
    other = Quadratic(F(-1), F(-1))
    if not v.positive() or not (ONE - v).positive() or other.positive():
        raise ValueError("wrong real embedding or nonphysical root")
    exponential = (ONE + v) / (ONE - v)
    double_sinh = (exponential - ONE / exponential) / TWO
    checks = {
        "root": ROOT * ROOT - TWO,
        "quadratic": v * v + TWO * v - ONE,
        "conjugate": other * other + TWO * other - ONE,
        "fixed": (ONE - v) / (ONE + v) - v,
        "exp_positive": exponential - (ONE + ROOT),
        "exp_negative": ONE / exponential - v,
        "sinh_double": double_sinh - ONE,
        "sinh_rational": TWO * v / (ONE - v * v) - ONE,
    }
    if any(d != Quadratic(F(0)) for d in checks.values()):
        raise ValueError("fixed-point residual")
    return {"basis": ["1", "sqrt(2)"], "v_c": v.pair(), "exp_2Kc": exponential.pair(),
            "sinh_2Kc": double_sinh.pair(),
            "residuals": {k: d.pair() for k, d in checks.items()}}


def map_check(x, v, dual):
    x, v, dual = F(x), F(v), F(dual)
    if not (x > 1 and 0 < v < 1 and 0 < dual < 1):
        raise ValueError("nonphysical coupling")
    p, q = 1 - v, 1 + v
    # Cleared rational identities in v. Each residual has degree at most four.
    if (q - p != v * (q + p) or
            4 * v * p * q != (1 - v*v) * (q*q - p*p)):
        raise ValueError("involution or product polynomial")
    s = (x*x - x**-2) / 2
    star = 2 * dual / (1 - dual**2)
    if (v * (x*x + 1) != x*x - 1 or dual != p / q or
            (1 - dual) / (1 + dual) != v or dual != x**-2 or s * star != 1):
        raise ValueError("dual parameter mismatch")
    return {"x": str(x), "v": str(v), "v_star": str(dual),
            "exp_minus_2K_star": str((1 - dual) / (1 + dual)),
            "sinh_2K": str(s), "sinh_2K_star": str(star)}


def records():
    yield fixed_point(VC)
    points = set()
    for x in (F(5, 4), F(4, 3), F(3, 2), F(2), F(3)):
        v = (x*x - 1) / (x*x + 1)
        points.add(v)
        yield map_check(x, v, (1 - v) / (1 + v))
    if len(points) < 5:
        raise ValueError("insufficient interpolation nodes")


def torus_check(row):
    """For a square grid on a torus, Z_00 is the untwisted dual Z_00."""
    e = row["bonds"]
    sectors = row["dual_sectors"]
    for k, count in enumerate(sectors["00"]):
        if row["laurent"].get(str(e - 2*k), 0) != 2 * count:
            raise ValueError("untwisted torus normalization")
    # At the fixed point (1+v)^2 = 2, so H(v) = 2 H_00(v).
    residual = Quadratic(F(0))
    for k in reversed(range(e + 1)):
        signed = row["even_by_size"][k] - 2 * sectors["00"][k]
        residual = residual * VC + Quadratic(F(signed))
    if residual != Quadratic(F(0)):
        raise ValueError("self-dual torus sector sum")


def mutations():
    row = {"bonds": 2, "dual_sectors": {"00": [1, 0, 0]}, "laurent": {"2": 2},
           "even_by_size": [1, 2, 1]}
    torus_check(row)
    faults = (
        lambda: fixed_point(ONE - ROOT),
        lambda: fixed_point(ONE / TWO),
        lambda: map_check(F(2), F(3, 5), F(3, 5)),
        lambda: map_check(F(2), F(1, 2), F(1, 3)),
        lambda: torus_check(dict(row, laurent={"2": 1})),
        lambda: torus_check(dict(row, even_by_size=[1, 1, 1])),
    )
    for fault in faults:
        try:
            fault()
        except ValueError:
            continue
        raise ValueError("undetected duality mutation")
    return len(faults)
