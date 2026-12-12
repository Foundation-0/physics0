"""Isolate summation error by scaling each exact Racah series before rounding."""

from fractions import Fraction
from struct import pack, unpack

import coupling
import lowering
from racah import ZERO, cg, expansion

# For each j1 = 20, ..., 40, a pair (j2, J) in physical spin units.
PARTNERS = (
    (22, 25), (22, 26), (23, 26), (24, 26), (26, 27), (26, 28), (29, 30),
    (28, 32), (33, 34), (32, 34), (33, 34), (34, 36), (34, 35), (38, 40),
    (39, 40), (38, 40), (38, 39), (38, 40), (37, 40), (36, 38), (37, 38),
)


def nearest(q, bits):
    """Round a rational to nearest, ties to even. Require normal values or zero."""
    if not q:
        return Fraction(0)
    exponent = abs(q.numerator).bit_length() - q.denominator.bit_length()
    if abs(q) < Fraction(2)**exponent:
        exponent -= 1
    limit = {24: 127, 53: 1023}[bits]
    if not 1 - limit <= exponent < limit:
        raise ArithmeticError("outside normal rounding domain")
    step = Fraction(2)**(exponent + 1 - bits)
    return round(q / step) * step


def binary32(number):
    return unpack(">f", pack(">f", number))[0]


def accumulate(terms, bits):
    """Compare actual operations with a rational replay after every addition."""
    cast = {24: binary32, 53: float}[bits]
    measured, exact = 0.0, Fraction(0)
    for term in terms:
        rounded = nearest(term, bits)
        summand = cast(term)
        exact = nearest(exact + rounded, bits)
        measured = cast(measured + summand)
        if rounded != summand or exact != measured:
            raise ArithmeticError(f"unexpected rounding at precision {bits}")
    return exact


def certify(record):
    for j, (b, c) in enumerate(PARTNERS, 20):
        total = j + b + c
        # Regge array rows (S-2j_i) and (j_i-m_i) coincide, S odd.
        m, n, r = (3*t - total for t in (j, b, c))
        labels = (2*j, 2*m, 2*b, 2*n, 2*c, -2*r)
        prefactor, lo, terms = expansion(*labels)
        if (not total % 2 or not m*n*r or len({j, b, c}) != 3 or
                sum(terms) != 0 or cg(*labels) != ZERO or lowering.cg(*labels) != ZERO):
            raise ValueError(f"invalid exact zero at {labels}")
        fixed = coupling.regge(2*j, 2*m, 2*b, 2*n, 2*c, 2*r)
        if any(fixed[1::2]) or sum(fixed[::2]) != 2*total:
            raise ValueError("expected a Regge image fixed by reflection")
        coupling.reflection_zero(*fixed[::2])
        scale = max(map(abs, terms))
        ratios = [t / scale for t in terms]
        entry = {"labels": labels, "first_k": lo, "count": len(terms),
                 "exact_sum": 0, "regge": fixed, "factor_squared": prefactor * scale**2}
        for bits, width in ((24, 32), (53, 64)):
            residue = accumulate(ratios, bits)
            if not residue:
                raise ValueError(f"missing binary{width} witness at {labels}")
            # Undo the scale and square exactly to isolate only the sum's error.
            entry[f"binary{width}"] = {
                "sum": residue,
                "false_square": entry["factor_squared"] * residue**2,
            }
        record("drift", entry)
    return {"drift_per_format": len(PARTNERS)}
