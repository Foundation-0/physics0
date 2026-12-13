"""Exact binary32 counterexamples for three geodesic sign tests and the lapse."""

from fractions import Fraction as Q
from struct import pack, unpack


def binary32(value):
    """Round a rational once, nearest with ties to even. Only normal values and zero occur."""
    x = Q(value)
    if not x:
        return Q(0)
    exponent = abs(x.numerator).bit_length() - x.denominator.bit_length()
    if abs(x) < Q(2) ** exponent:
        exponent -= 1
    if not -126 <= exponent <= 127:
        raise ArithmeticError("outside the normal binary32 range")
    step = Q(2) ** (exponent - 23)
    # Fraction.__round__ with no ndigits uses integer arithmetic and ties to even.
    rounded = round(x / step) * step
    # Check each conversion and operation against a separate binary32 pack.
    # A disagreement, including double rounding through binary64, fails this test.
    if rounded != Q(unpack(">f", pack(">f", float(x)))[0]):
        raise ArithmeticError("binary32 rounding mismatch")
    return rounded


def radial(m, r, l2, e2, cast):
    """Compute E² − (1 − 2M/r)(1 + L²/r²) with no fused operations."""
    m, r, l2, e2 = map(cast, (m, r, l2, e2))
    f = cast(1 - cast(cast(2 * m) / r))
    angular = cast(1 + cast(l2 / cast(r * r)))
    return cast(e2 - cast(f * angular))


def curvature(m, r, l2, cast):
    """Expanded r^5 V'' at fixed angular momentum, evaluated at circular data."""
    m, r, l2 = map(cast, (m, r, l2))
    a = cast(cast(6 * l2) * r)
    b = cast(cast(4 * m) * cast(r * r))
    c = cast(cast(24 * m) * l2)
    return cast(cast(a - b) - c)


def lapse(m, r, cast):
    return cast(1 - cast(cast(2 * cast(m)) / cast(r)))


def witnesses():
    for side in (-1, 1):
        # Energy and angular momentum stay fixed at their ISCO values.
        m = 115
        r = 6 * m * (1 + Q(side, 100000))
        exact = -((r - 6 * m) / r) ** 3 / 9
        yield "ISCO radial", radial, (m, r, 12 * m**2, Q(8, 9)), exact, Q(side, 2**24)

    for m, side in ((129, -1), (131, 1)):
        r = 6 * m + Q(side, 2**14)
        l2 = m * r**2 / (r - 3 * m)
        exact = 2 * m * r**2 * (r - 6 * m) / (r - 3 * m)
        yield "circular curvature", curvature, (m, r, l2), exact, Q(-64 * side)

    for a, t in ((1, 1), (3, 31)):
        # Exactly representable exterior radius and E², zero angular momentum.
        r = 2 * (1 + Q(a, 2**14))
        e2 = Q(a, 2**14) - Q(t, 2**29)
        exact = e2 - Q(a, 2**14 + a)
        yield "horizon radial", radial, (1, r, 0, e2), exact, Q(a - 2, 2**29)

    for side in (-1, 1):
        r = 2 * (1 + Q(side, 10**8))
        yield "lapse", lapse, (1, r), Q(side, 10**8 + side), Q(0)


def verify(evaluate, inputs, exact, rounded):
    if evaluate(*inputs, Q) != exact or evaluate(*inputs, binary32) != rounded:
        raise ValueError("incorrect witness output")
    # Separate errors in the input representation from errors in the arithmetic.
    stored = tuple(map(binary32, inputs))
    if evaluate is lapse:
        if stored != (1, 2) or rounded != 0 or exact == 0:
            raise ValueError("lapse sign did not collapse on input")
    else:
        if exact * rounded >= 0:
            raise ValueError("expected a sign reversal")
        if evaluate is curvature and (
            stored[1] != inputs[1] or evaluate(*stored, Q) * exact <= 0
        ):
            raise ValueError("curvature sign already lost on input")
        if evaluate is radial and inputs[2] == 0 and stored != inputs:
            raise ValueError("inexact radial input")


def corruptions(inputs, exact, rounded):
    for i, x in enumerate(inputs):
        yield inputs[:i] + (x + 1,) + inputs[i + 1:], exact, rounded
    yield inputs, -exact, rounded
    yield inputs, exact, -rounded if rounded else Q(1)


def main():
    count = rejected = 0
    for name, evaluate, inputs, exact, rounded in witnesses():
        verify(evaluate, inputs, exact, rounded)
        print(f"{name} M={inputs[0]} r={inputs[1]} exact={exact} binary32={rounded}")
        count += 1
        for wrong in corruptions(inputs, exact, rounded):
            try:
                verify(evaluate, *wrong)
            except ValueError:
                rejected += 1
            else:
                raise RuntimeError("undetected witness mutation")
    if (count, rejected) != (8, 42):
        raise RuntimeError("incomplete binary32 witnesses")
    print(f"binary32 witnesses={count} mutations_rejected={rejected}")


if __name__ == "__main__":
    main()
