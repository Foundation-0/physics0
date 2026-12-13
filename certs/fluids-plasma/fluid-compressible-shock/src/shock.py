"""Rational perfect-gas jump and choking certificates.

Set the upstream density and sound speed to unity. Both Mach numbers and
flow deflection refer to the shock frame. Stored normal velocities include
the front speed d. Tangential velocities are unchanged by this translation.
"""

from fractions import Fraction as Q
from itertools import product

GASES = (Q(5, 3), Q(7, 5), Q(4, 3), Q(2))
AREA_POWERS = {Q(5, 3): 4, Q(7, 5): 6, Q(2): 3}
MACH = (Q(17, 16), Q(9, 8), Q(6, 5), Q(4, 3), Q(3, 2), Q(2),
        Q(5, 2), Q(3), Q(5), Q(10), Q(32))
SPEEDS = (Q(0), Q(-2, 3), Q(3, 5))
SLOPES = (Q(0), Q(3, 4), Q(4, 3))
NOZZLE_MACH = (Q(1, 8), Q(1, 3), Q(1, 2), Q(4, 5), Q(15, 16), Q(1)) + MACH


def _check(condition, reason):
    if not condition:
        raise ValueError(reason)


def _exact(value):
    _check(type(value) in (int, Q), "expected an integer or Fraction")
    return Q(value)


def _jump(tag, g, m, d, q):
    # Solve the normal energy balance using Prandtl's critical velocity.
    star = (2 + (g - 1) * m**2) / (g + 1)
    w = star / m
    rho = m / w
    p = 1 / g + m * (m - w)
    t = g * p / rho
    v = m * q
    turn = v * (m - w) / (m * w + v**2)
    return (tag, g, m, d, q, rho, p, d + w, t, w**2 / t, m**2 + v**2,
            (w**2 + v**2) / t, turn, star)


def shock(g, m, d=0, q=0):
    """Construct a compression with front speed d and upstream slope q."""
    g, m, d, q = map(_exact, (g, m, d, q))
    _check(g in GASES and m > 1 and q >= 0, "invalid compression inputs")
    return _jump("S", g, m, d, q)


def expansion():
    """Return the designated entropy-decreasing counterexample."""
    return _jump("X", Q(7, 5), Q(1, 2), Q(0), Q(0))


def entropy_ratio_power(g, p2, rho2):
    """Return ((p2/p1)/(rho2/rho1)^g)^b exactly for reduced g=a/b."""
    g, p2, rho2 = map(_exact, (g, p2, rho2))
    _check(g in GASES and p2 > 0 and rho2 > 0, "invalid entropy inputs")
    return (g * p2)**g.denominator / rho2**g.numerator


def residuals(row):
    """Return downstream minus upstream balances for a jump certificate."""
    _check(type(row) is tuple and len(row) == 14 and row[0] in ("S", "X")
           and all(type(x) is Q for x in row[1:]), "expected an exact jump")
    _, g, m, d, q, rho, p, u, _, _, _, _, turn, _ = row
    w, v1 = u - d, m * q
    _check(g > 1 and rho > 0 and 1 - q * turn > 0, "invalid jump geometry")
    # Recover the downstream tangent independently from the claimed turn.
    v2 = w * (q + turn) / (1 - q * turn)
    p1, u1 = 1 / g, m + d
    h1 = g * p1 / (g - 1) + (m**2 + v1**2) / 2
    h2 = g * p / ((g - 1) * rho) + (w**2 + v2**2) / 2
    e1 = p1 / (g - 1) + (u1**2 + v1**2) / 2
    e2 = p / (g - 1) + rho * (u**2 + v2**2) / 2
    # The moving-front flux in lab coordinates is F(U) - d U.
    return {
        "mass": rho * w - m,
        "normal momentum": p + rho * w**2 - p1 - m**2,
        "tangential momentum": rho * w * v2 - m * v1,
        "total enthalpy": h2 - h1,
        "lab momentum": rho * w * u + p - m * u1 - p1,
        "lab energy": w * e2 + p * u - m * e1 - p1 * u1,
    }


def _verify_jump(row):
    tag, g, m, d, q, rho, p, u, t, n2, total1, total2, turn, star = row
    _check(g in GASES and m > 0 and q >= 0, "invalid upstream state")
    _check(rho > 0 and p > 0 and u > d and t > 0, "invalid downstream state")
    _check(rho < (g + 1) / (g - 1), "strong-shock density ceiling")
    x, r, w = m**2, g * p, u - d
    if tag == "S":
        _check(m > 1 and 0 < n2 < 1 and rho > 1 and r > 1, "Lax compression")
        _check(entropy_ratio_power(g, p, rho) > 1, "entropy must increase")
    else:
        _check((g, m, d, q) == (Q(7, 5), Q(1, 2), 0, 0), "unknown expansion")
        _check(n2 > 1 and rho < 1 and r < 1, "expected a Lax violation")
        _check(entropy_ratio_power(g, p, rho) < 1, "expected entropy decrease")

    for name, error in residuals(row).items():
        _check(error == 0, f"nonzero {name} residual")
    _check((r - 1) * (g + 1) == 2 * g * (x - 1), "pressure ratio")
    _check(rho * ((g - 1) * x + 2) == (g + 1) * x, "density ratio")
    _check(t * rho == r, "temperature ratio")
    _check(n2 * t == w**2, "downstream normal Mach")
    _check(n2 * (2 * g * x - g + 1) == (g - 1) * x + 2, "normal Mach ratio")
    _check(total1 == x * (1 + q**2), "upstream total Mach")
    _check(total2 * t == w**2 + x * q**2, "downstream total Mach")
    _check(turn * (1 + rho * q**2) == q * (rho - 1), "flow deflection")
    _check(star == m * w, "Prandtl product")
    _check((g + 1) * star == 2 + (g - 1) * x, "critical normal speed")
    _check(r * (g + 1 - (g - 1) * rho) == (g + 1) * rho - (g - 1),
           "Hugoniot adiabat")


def isentropic(g, m):
    """Construct exact stagnation temperature and squared area ratios."""
    g, m = map(_exact, (g, m))
    _check(g in AREA_POWERS and m > 0, "invalid isentropic inputs")
    t0 = 1 + (g - 1) * m**2 / 2
    k = (g + 1) / (g - 1)
    area_sq = (2 * t0 / (g + 1))**int(k) / m**2
    return ("I", g, m, t0, area_sq)


def _verify_isentropic(row):
    _, g, m, t0, area_sq = row
    _check(g in AREA_POWERS and m > 0, "invalid isentropic inputs")
    k, x = AREA_POWERS[g], m**2
    _check((k - 1) * (t0 - 1) == x, "stagnation temperature")
    # For y=(x+k-1)/k, y^k - x = (y-1)^2 times a positive polynomial.
    # This proves strict minimality at x=1 for every x>0, including k=3.
    y = (x + k - 1) / k
    positive = sum((k - 1 - j) * y**j for j in range(k - 1))
    _check(x * (area_sq - 1) == (y - 1)**2 * positive, "squared area ratio")
    _check(area_sq == 1 if m == 1 else area_sq > 1, "sonic minimum")


def verify(row):
    """Validate a supplied certificate. X denotes an inadmissible jump."""
    _check(type(row) is tuple and row and type(row[0]) is str, "invalid row")
    _check(row[0] in ("S", "X", "I"), "invalid tag")
    _check(len(row) == (5 if row[0] == "I" else 14), "invalid field count")
    _check(all(type(value) is Q for value in row[1:]), "expected Fraction fields")
    if row[0] == "I":
        _verify_isentropic(row)
    else:
        _verify_jump(row)


def rows():
    """Yield the deterministic reference grid."""
    for values in product(GASES, MACH, SPEEDS, SLOPES):
        yield shock(*values)
    yield expansion()
    for values in product(AREA_POWERS, NOZZLE_MACH):
        yield isentropic(*values)


if __name__ == "__main__":
    count = 0
    for record in rows():
        verify(record)
        count += 1
    print(f"Certified {count} jump and nozzle records")
