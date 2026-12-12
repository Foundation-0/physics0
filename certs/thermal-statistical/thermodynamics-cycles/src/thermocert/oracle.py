"""Reference step by pairwise exchange on right and down periodic edges."""

from fractions import Fraction


def _truncate(value: int, divisor: int) -> int:
    return value // divisor if value >= 0 else -((-value) // divisor)


def step(width: int, height: int, u, v) -> tuple[list[int], list[int]]:
    """Advance two integer fields simultaneously, with no native calls."""
    n = width * height
    if (type(width) is not int or type(height) is not int or
            min(width, height) < 1 or len(u) != n or len(v) != n):
        raise ValueError("invalid shape")
    if any(type(a) is not int or type(b) is not int for a, b in zip(u, v)):
        raise ValueError("expected integers")
    heat, charge = list(u), list(v)
    for i in range(n):
        right = i + 1 if (i + 1) % width else i + 1 - width
        for j in (right, (i + width) % n):
            du, dv = u[j] - u[i], v[j] - v[i]
            common = _truncate(du + dv, 16)
            difference = _truncate(du - dv, 32)
            q, e = common + difference, common - difference
            heat[i] += q
            charge[i] += e
            heat[j] -= q
            charge[j] -= e
    return heat, charge


def totals(u, v, unit: Fraction = Fraction(1)):
    """Return global heat, charge and concave entropy in the given field unit."""
    if type(unit) is not Fraction or unit <= 0:
        raise ValueError("expected a positive rational unit")
    heat = charge = entropy = 0
    for a, b in zip(u, v, strict=True):
        if type(a) is not int or type(b) is not int:
            raise ValueError("expected integers")
        heat += a
        charge += b
        entropy -= a * a + b * b
    return heat * unit, charge * unit, entropy * unit**2


def initial(width, height):
    """Deterministic signed fields with broad gradients and small residuals."""
    n = width * height
    heat = [((7919 * i + 71 * i**2) % 524287) - 262143 for i in range(n)]
    charge = [((104729 * i + 1009 * (i // width)) % 524287) - 262143 for i in range(n)]
    return heat, charge
