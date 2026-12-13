"""Generate exact tables, or compare their bytes with the checked-in files."""

import argparse
import json
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from math import comb
from pathlib import Path

AXES = range(3)
DATA = Path(__file__).resolve().parent / "data"


def rational_sequence():
    """Fixed modular sequence, independent of library sampling algorithms."""
    state = 17
    while True:
        state = (48271 * state) % 2147483647
        yield F(state % 17 - 8, 1 + (state // 17) % 7)


def configurations():
    d = (1, 2, -1)
    yield "nonneutral", [(2, 1, 0, 0)], d
    yield "dipole", [(1, 1, 0, 0), (-1, -1, 0, 0)], d
    yield "linear", [(1, -1, 0, 0), (-2, 0, 0, 0), (1, 1, 0, 0)], d
    signs = (-1, 1)
    yield "square", [(x*y, x, y, 0) for x, y in product(signs, repeat=2)], d
    yield "octupole", [(x*y*z, x, y, z) for x, y, z in product(signs, repeat=3)], d
    pairs = [(F(2, 3), F(1, 2), -2, F(5, 7)), (F(-3, 5), 1, F(2, 3), 0)]
    yield "inversion", [(q, s*x, s*y, s*z) for q, x, y, z in pairs for s in signs], d
    yield "monopole", [(1, 0, 0, 0)], d
    yield "coincident", [(1, 3, -1, 2), (-1, 3, -1, 2)], (0, 0, 0)

    stream = rational_sequence()
    for index in range(1, 57):
        charges = []
        for _ in range(2 + index % 7):
            q = next(value for value in stream if value)
            charges.append((q, next(stream), next(stream), next(stream)))
        if index % 2 == 0:
            net = sum(row[0] for row in charges)
            if net:
                charges.append((-net, 0, 0, 0))
        yield f"rational-{index:02d}", charges, tuple(next(stream) for _ in AXES)

    # The order fixes the sequence of rounded additions in the cancellation tests.
    dipole = [(-2048, -1), (-4095, F(1, 2)), (2048, 1), (4095, F(-1, 2))]
    yield "cancel-dipole", [(q, x, 0, 0) for q, x in dipole], d
    yield "cancel-quad", [(5, -1, 0, 0), (-10, 0, 0, 0), (5, 1, 0, 0)], d


def tensors(charges, origin):
    points = []
    for q, *position in charges:
        r = [position[i] - origin[i] for i in AXES]
        points.append((q, r, sum(t*t for t in r)))

    p = [sum(q*r[i] for q, r, _ in points) for i in AXES]
    quad = []
    octupole = []
    for i, j in product(AXES, repeat=2):
        quad.append(sum(q * (3*r[i]*r[j] - rr*(i == j)) for q, r, rr in points))
        for k in AXES:
            octupole.append(sum(
                q * (5*r[i]*r[j]*r[k] - rr*((i == j)*r[k] + (j == k)*r[i] + (k == i)*r[j]))
                for q, r, rr in points
            ))
    return dict(q=str(sum(q for q, _, _ in points)), p=list(map(str, p)),
                quad=list(map(str, quad)), oct=list(map(str, octupole)))


def moments():
    for name, charges, shift in configurations():
        yield dict(name=name, charges=[list(map(str, row)) for row in charges],
                   shift=list(map(str, shift)), original=tensors(charges, (0, 0, 0)),
                   translated=tensors(charges, shift))


def rodrigues(degree):
    """Differentiate the binomial expansion of (u^2 - 1)^degree."""
    coeffs = [F(0)] * (degree + 1)
    for j in range((degree + 1) // 2, degree + 1):
        sign = (-1) ** (degree - j)
        coeffs[2*j - degree] = F(sign * comb(degree, j) * comb(2*j, degree), 2**degree)
    return coeffs


def solid(coeffs):
    """Expand z^k (x^2 + y^2 + z^2)^((degree - k)/2) by the multinomial theorem."""
    terms = defaultdict(F)
    for k, scale in enumerate(coeffs):
        if not scale:
            continue
        n = (len(coeffs) - 1 - k) // 2
        for i in range(n + 1):
            for j in range(n - i + 1):
                exponent = (2*i, 2*j, k + 2*(n - i - j))
                terms[exponent] += scale * comb(n, i) * comb(n - i, j)
    return [[*exp, str(value)] for exp, value in sorted(terms.items()) if value]


def harmonics():
    polys = [rodrigues(degree) for degree in range(5)]
    for degree, coeffs in enumerate(polys):
        gram = [sum(a * b * F(2, i + j + 1)
                    for i, a in enumerate(coeffs) for j, b in enumerate(other)
                    if (i + j) % 2 == 0)
                for other in polys]
        yield dict(l=degree, legendre=list(map(str, coeffs)), solid=solid(coeffs),
                   gram=list(map(str, gram)))


def powers():
    speeds = {F(a, b) for b in range(2, 9) for a in range(1, b)}
    speeds.add(F(9999, 10000))
    angles = [0, F(1, 9), F(1, 4), F(1, 3), F(9, 25), F(1, 2), F(16, 25),
              F(3, 4), F(8, 9), 1]
    for beta in sorted(speeds):
        g2 = 1 / (1 - beta**2)
        longitudinal = g2**3
        transverse = longitudinal * (1 - beta**2)
        # At equal force, squared accelerations scale as 1/gamma^2 and 1/gamma^6.
        force_ratio = (transverse / g2) / (longitudinal / g2**3)
        for c2 in angles:
            ratio = longitudinal * (1 - beta**2 * (1 - c2))
            yield dict(beta=str(beta), cos2=str(c2), gamma2=str(g2), ratio=str(ratio),
                       transverse=str(transverse), longitudinal=str(longitudinal),
                       force_ratio=str(force_ratio))


def laws():
    # Evaluate the odd antiderivatives at +1 and use parity.
    dipole_mean = 1 - F(1, 3)
    quadrupole_integral = 2 * (F(1, 3) - F(1, 5))
    self_force = []
    for mass, tau in [(F(1), F(1)), (F(3, 2), F(1, 7)), (F(5), F(2, 3))]:
        self_force.append(dict(mass=str(mass), tau=str(tau), root=str(1 / tau),
                               rate=str(-1 / tau), weight=str(1 / (mass * tau))))
    yield dict(dipole_mean=str(dipole_mean), quadrupole_integral=str(quadrupole_integral),
               self_force=self_force)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="replace the tables")
    args = parser.parse_args()
    if args.write:
        DATA.mkdir(exist_ok=True)
    for table in (moments, harmonics, powers, laws):
        path = DATA / (table.__name__ + ".jsonl")
        rows = [json.dumps(row, sort_keys=True, separators=(",", ":")) for row in table()]
        payload = ("\n".join(rows) + "\n").encode("ascii")
        if args.write:
            path.write_bytes(payload)
        elif path.read_bytes() != payload:
            raise SystemExit(f"{path.name} differs from regenerated bytes")
        print(f"{path.name} {len(rows)} records")


if __name__ == "__main__":
    main()
