"""Trace individual rounding operations in a unit-length two-mirror cavity."""

from fractions import Fraction as Q

SCHEMA = {
    "drift": (
        ("precision", "R", "c1", "c2"),
        ("coefficient", "trace", "det", "a", "b", "c", "d",
         "rounded_trace", "stored_det", "poly_at_one"),
    )
}


def rounded(x, precision):
    """Nearest binary value with ties to even, for normal-range rationals here."""
    if not x:
        return Q(0)
    e = abs(x.numerator).bit_length() - x.denominator.bit_length()
    if abs(x) < Q(2)**e:
        e -= 1
    ulp = Q(2)**(e + 1 - precision)
    return round(x / ulp) * ulp


def compute(kind, *inputs):
    """Require an elliptic exact map and a real expanding rounded map."""
    if any(type(x) not in (int, Q) for x in inputs):
        raise ValueError("expected integers or fractions")
    inputs = tuple(map(Q, inputs))
    precision, reflectivity, c1, c2 = inputs
    if (kind != "drift" or precision not in (8, 24)
            or not Q(99, 100) <= reflectivity < 1
            or not (1 < c1 < 3 and 1 < c2 < 3)
            or any(max(abs(x.numerator), x.denominator) > 10000 for x in inputs)):
        raise ValueError("outside the high-reflectivity witness domain")

    def ray_matrix(quantize):
        # Each operation, including input conversion, rounds separately.
        u, v = (quantize(-2 * quantize(x)) for x in (c1, c2))
        a = quantize(1 + v)
        b = quantize(1 + a)
        c = quantize(quantize(u * a) + v)
        d = quantize(quantize(u * b) + a)
        return a, b, c, d

    def fl(x):
        return rounded(x, int(precision))

    A, B, C, D = ray_matrix(Q)
    det, trace = A * D - B * C, A + D
    a, b, c, d = ray_matrix(fl)
    stored_det = a * d - b * c
    residual = 1 - (a + d) + stored_det
    if not (det == 1 and abs(trace) < 2 and fl(a + d) > 2
            and stored_det != 1 and residual < 0):
        raise ValueError("no verified stability reversal")
    coefficient = 4 * reflectivity / (1 - reflectivity)**2
    return coefficient, trace, det, a, b, c, d, fl(a + d), stored_det, residual


def cases():
    for c1, c2 in (
        (Q(9227, 4000), Q(8851, 5014)),
        (Q(9291, 4000), Q(9730, 5541)),
        (Q(9387, 4000), Q(8629, 4952)),
        (Q(9869, 4000), Q(9304, 5533)),
    ):
        for precision in (24, 8):
            yield "drift", (Q(precision), Q(9999, 10000), c1, c2)
