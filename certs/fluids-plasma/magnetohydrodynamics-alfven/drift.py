"""A single edge pulse on a periodic 3 x 3 grid, repeated for eight unit steps.

Initially B = (10^6, 0). The first exact update gives the two adjacent
x-faces 10^6 + 1/100 and 10^6 - 1/100, and two y-faces opposite increments.
The integer run stores hundredths. The two floating runs round each operation.
"""

from fractions import Fraction
from struct import pack, unpack

GUIDE = 10**6
STEPS = 8
CELLS = range(9)
RIGHT = (1, 2, 0, 4, 5, 3, 7, 8, 6)
UP = (3, 4, 5, 6, 7, 8, 0, 1, 2)


def binary32(x):
    return unpack(">f", pack(">f", x))[0]


def nearest(x, precision):
    """Round a rational to the nearest normal value, breaking ties to even.

    All nonzero operands in this experiment lie between 2^-40 and 2^21
    in magnitude. No subnormal or overflow handling is needed.
    """
    if x == 0:
        return Fraction(0)
    exponent = x.numerator.bit_length() - x.denominator.bit_length()
    if abs(x) < Fraction(2) ** exponent:
        exponent -= 1
    spacing = Fraction(2) ** (exponent + 1 - precision)
    return round(x / spacing) * spacing


def advance(bx, by, emf, cast):
    return (
        [cast(bx[i] - cast(emf[UP[i]] - emf[i])) for i in CELLS],
        [cast(by[i] + cast(emf[RIGHT[i]] - emf[i])) for i in CELLS],
    )


def divergence(bx, by, cast):
    return [cast(cast(bx[RIGHT[i]] - bx[i]) + cast(by[UP[i]] - by[i]))
            for i in CELLS]


def reference(step, precision):
    """Direct pulse incidence, independent of the difference stencils."""
    scale = 1 if precision else 100
    base = Fraction(GUIDE * scale)
    plus, minus, transverse = base, base, Fraction(0)
    for _ in range(step):
        if precision:
            delta = nearest(Fraction(1, 100), precision)
            plus = nearest(plus + delta, precision)
            minus = nearest(minus - delta, precision)
            transverse = nearest(transverse + delta, precision)
        else:
            plus, minus, transverse = plus + 1, minus - 1, transverse + 1
    bx, by = [base] * 9, [0] * 9
    bx[4], bx[1] = plus, minus
    by[3], by[4] = transverse, -transverse
    return bx, by


def certify(bx, by, div, expected):
    if (bx, by) != expected:
        raise ValueError("incorrect stored magnetic face")
    # Recompute from the stored values as exact dyadics. This also rules out
    # a spurious residual introduced only by the divergence diagnostic.
    exact = [Fraction(bx[3*y + (x+1) % 3]) - Fraction(bx[3*y+x])
             + Fraction(by[3*((y+1) % 3)+x]) - Fraction(by[3*y+x])
             for y in range(3) for x in range(3)]
    if div != exact:
        raise ValueError("incorrect reported divergence")
    return exact


def mutations(snapshot, expected, fmt):
    """Flip the low bit of each face and reported cell divergence in turn."""
    rejected = 0
    for field in range(3):
        for i in CELLS:
            altered = [row.copy() for row in snapshot]
            bits = bytearray(pack(fmt, altered[field][i]))
            bits[-1] ^= 1
            altered[field][i] = unpack(fmt, bits)[0]
            try:
                certify(*altered, expected)
            except ValueError:
                rejected += 1
            else:
                raise RuntimeError(f"undetected corruption at {field}, {i}")
    return rejected


def witness(name, cast, precision, fmt):
    scale = 1 if precision else 100
    bx, by = [cast(GUIDE * scale)] * 9, [cast(0)] * 9
    emf = [cast(0)] * 9
    emf[4] = cast(Fraction(scale, 100))
    residuals = []
    rejected = 0
    for step in range(STEPS + 1):
        if step:
            bx, by = advance(bx, by, emf, cast)
        div = divergence(bx, by, cast)
        expected = reference(step, precision)
        exact = certify(bx, by, div, expected)
        if step and precision:
            r = exact[4]
            if not r or exact != [r, -r, 0, -r, r, 0, 0, 0, 0]:
                raise ValueError("missing four-cell drift pattern")
            residuals.append(r)
        elif any(exact):
            raise ValueError("nonzero initial or integer divergence")
        if step:
            rejected += mutations((bx, by, div), expected, fmt)
    print(f"{name} steps={STEPS} nonzero_cell_steps={4 * len(residuals)} "
          f"first={residuals[0] if residuals else 0} "
          f"last={residuals[-1] if residuals else 0} rejected={rejected}")


if __name__ == "__main__":
    witness("integer", int, None, ">q")
    witness("binary32", binary32, 24, ">f")
    witness("binary64", float, 53, ">d")
