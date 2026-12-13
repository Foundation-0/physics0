"""Physicists' Hermite polynomials, Gaussian inner products and rounding witnesses."""

from fractions import Fraction
from math import factorial
from struct import pack, unpack

from .rodrigues import rodrigues


MAX_DEGREE = 20
GRAM_DEGREE = 16
WITNESSES = (
    (16, Fraction(3331325, 1048576)),
    (20, Fraction(219405, 65536)),
    (16, Fraction(160)),
    (20, Fraction(48)),
)


def coefficients(n: int) -> list[int]:
    """Dense ascending coefficients from the three-term recurrence."""
    if n < 0:
        raise ValueError("negative Hermite degree")
    previous, current = [], [1]
    for k in range(n):
        following = [0] + [2 * c for c in current]
        for j, c in enumerate(previous):
            following[j] -= 2 * k * c
        previous, current = current, following
    return current


def recurrence(n: int, x: Fraction) -> Fraction:
    """Evaluate at x without constructing the coefficient vector."""
    if n < 0:
        raise ValueError("negative Hermite degree")
    previous, current = Fraction(0), Fraction(1)
    for k in range(n):
        previous, current = current, 2 * x * current - 2 * k * previous
    return current


def integer_horner(coeffs: list[int], x: Fraction) -> Fraction:
    """For x=p/q, carry q^k times each partial Horner value as an integer."""
    numerator, denominator = coeffs[-1], 1
    for c in reversed(coeffs[:-1]):
        denominator *= x.denominator
        numerator = x.numerator * numerator + denominator * c
    return Fraction(numerator, denominator)


def _derivative(poly):
    return [j * poly[j] for j in range(1, len(poly))]


def _verify_polynomial(n, poly, lower):
    if poly != rodrigues(n) or poly != coefficients(n):
        raise ValueError(f"H_{n} construction mismatch")
    if any(c and (k - n) % 2 for k, c in enumerate(poly)):
        raise ValueError(f"H_{n} parity")
    first = _derivative(poly)
    if first != [2 * n * c for c in lower]:
        raise ValueError(f"H_{n} Appell identity")
    second = _derivative(first) + [0, 0]
    for k, (c, x_derivative) in enumerate(zip(poly, [0] + first, strict=True)):
        if second[k] - 2 * x_derivative + 2 * n * c:
            raise ValueError(f"H_{n} differential equation at degree {k}")


def _gram(polys):
    # Integration by parts gives M_(2k) = (2k-1) M_(2k-2) / 2.
    moments = [Fraction(1)]
    for k in range(1, GRAM_DEGREE + 1):
        moments.extend((Fraction(0), moments[-1] * (2 * k - 1) / 2))
    for m in range(GRAM_DEGREE + 1):
        for n in range(GRAM_DEGREE + 1):
            value = sum(a * b * moments[i + j]
                        for i, a in enumerate(polys[m]) if a
                        for j, b in enumerate(polys[n]) if b)
            yield {"m": m, "n": n, "integral": str(value)}


def _binary32(value):
    """Round one exact dyadic to nearest, ties to even. Check the packed result."""
    z = Fraction(value)
    if z.denominator & (z.denominator - 1):
        raise ValueError("non-dyadic operand")
    exponent = abs(z.numerator).bit_length() - z.denominator.bit_length()
    ulp = Fraction(2) ** max(exponent - 23, -149)
    rounded = round(z / ulp) * ulp
    try:
        packed, = unpack(">f", pack(">f", float(z)))
    except OverflowError:
        if abs(rounded) < 2**128:
            raise ValueError("unexpected binary32 overflow") from None
        raise
    if Fraction(packed) != rounded:
        raise ValueError("binary32 packing disagrees with exact dyadic rounding")
    return rounded


def _witness(poly, n, x):
    exact = recurrence(n, x)
    if exact != integer_horner(poly, x) or _binary32(x) != x:
        raise ValueError(f"H_{n}({x}) evaluation or input mismatch")
    row = {"n": n, "x": str(x), "exact": str(exact)}
    # Ascending expanded monomials. Round powers, coefficients, products
    # and partial sums separately, without fused multiplication and addition.
    power, total = Fraction(1), Fraction(0)
    for k, coefficient in enumerate(poly):
        if k:
            power = _binary32(power * x)
        try:
            term = _binary32(_binary32(coefficient) * power)
        except OverflowError:
            if k != n or exact < 2**128:
                raise ValueError("unexpected overflowing term") from None
            return {**row, "binary32": "overflow"}
        total = _binary32(total + term)
    if total * exact >= 0:
        raise ValueError("expected a sign reversal")
    error = abs((total - exact) / exact)
    if error <= 100:
        raise ValueError("insufficient cancellation")
    return {**row, "binary32": str(total), "relative_error": str(error)}


def generate() -> dict[str, list[dict]]:
    polys = [coefficients(n) for n in range(MAX_DEGREE + 1)]
    return {
        "hermite": [{"n": n, "coefficients": c} for n, c in enumerate(polys)],
        "gram": list(_gram(polys)),
        "binary32": [_witness(polys[n], n, x) for n, x in WITNESSES],
    }


def verify(datasets):
    polys = []
    for n, row in zip(range(MAX_DEGREE + 1), datasets["hermite"], strict=True):
        if row.keys() != {"n", "coefficients"} or row["n"] != n:
            raise ValueError(f"expected H_{n}")
        poly = row["coefficients"]
        _verify_polynomial(n, poly, polys[-1] if n else [])
        polys.append(poly)
    for row, actual in zip(datasets["gram"], _gram(polys), strict=True):
        m, n = actual["m"], actual["n"]
        target = (2**n) * factorial(n) if n == m else 0
        if actual != row or Fraction(row["integral"]) != target:
            raise ValueError(f"Gaussian inner product ({m}, {n})")
    for row, (n, x) in zip(datasets["binary32"], WITNESSES, strict=True):
        if row != _witness(polys[n], n, x):
            raise ValueError(f"binary32 witness H_{n}({x})")


def mutations():
    yield "hermite", 0, "coefficients", [0]
    yield "hermite", 3, "coefficients", [1, -12, 0, 8]
    yield "hermite", 20, "coefficients", coefficients(20)[:-1] + [2**20 - 1]
    yield "gram", 2, "integral", "1/2"
    yield "gram", -1, "integral", str(factorial(16))
    yield "binary32", 0, "binary32", "-14155776"
    yield "binary32", 1, "relative_error", "0"
    yield "binary32", 1, "exact", "57982058496"
    yield "binary32", 2, "binary32", "0"
