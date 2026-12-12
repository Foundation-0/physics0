"""Cross-check every native grid point using the audited Python certificates."""

import subprocess
from fractions import Fraction


def _hermite_rows(polys):
    for n, row in enumerate(polys):
        pmax, qmax = (8, 6) if n <= 12 else (4, 2) if n <= 16 else (2, 1)
        coeffs = row["coefficients"]
        # Bound every partial sum even if the terms all have the same sign.
        majorant = sum(abs(c) * pmax**k * qmax**(n-k)
                       for k, c in enumerate(coeffs))
        if max(1, 2 * n) * majorant >= 2**63:
            raise ValueError(f"unsafe native range for H_{n}")
        for q in range(1, qmax + 1):
            for p in range(-pmax, pmax + 1):
                # Differentiate the exact homogeneous polynomial with respect
                # to p. This also works at p=0 and for orders above the degree.
                value = first = second = 0
                for k, c in enumerate(coeffs):
                    term = c * q**(n-k)
                    value += term * p**k
                    if k:
                        first += k * term * p**(k-1)
                    if k > 1:
                        second += k * (k - 1) * term * p**(k-2)
                if q*q * second - 2*p * first + 2*n * value:
                    raise ValueError("scaled differential equation")
                yield f"H {n} {p} {q} {value} {first} {second}"


def _expected(datasets):
    yield from _hermite_rows(datasets["hermite"])
    for row in datasets["boundary"]:
        diagonal = row["diagonal"]
        yield f"T {row['d']} {sum(diagonal)} {diagonal[-1]}"
    for p in range(1, 33):
        for q in range(1, 33):
            s = Fraction(p, q)
            c, h = (s + 1/s) / 2, (s - 1/s) / 2
            rhs = (2*p*q)**2
            lhs = rhs * (c*c - h*h)
            yield f"B {p} {q} {lhs} {rhs}"


def _compare(lines, expected):
    if len(lines) != len(expected):
        raise ValueError("wrong native grid size")
    for i, (actual, target) in enumerate(zip(lines, expected), 1):
        if actual != target:
            raise ValueError(f"native row {i} expected {target}, got {actual}")


def verify(binary, datasets):
    expected = list(_expected(datasets))
    lines = subprocess.check_output([binary, "--dump"], text=True).splitlines()
    _compare(lines, expected)
    for family in "HTB":
        index = next(i for i, line in enumerate(lines) if line.startswith(family))
        prefix, value = lines[index].rsplit(" ", 1)
        bad = lines.copy()
        bad[index] = f"{prefix} {int(value) ^ 1}"
        try:
            _compare(bad, expected)
        except ValueError:
            continue
        raise ValueError(f"undetected native {family} bit flip")
    return len(lines)
