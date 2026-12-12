"""Check exact certificates directly from the published JSONL and test rejection."""

from fractions import Fraction as F
from inspect import signature
from itertools import product, zip_longest
import json
from math import gcd
from pathlib import Path
import re
import sys


class Invalid(ValueError):
    """An input, witness, or serialization fails a certificate condition."""


def check(condition, message):
    if not condition:
        raise Invalid(message)


def square(p):
    e, x, y, z = p
    return (e - x) * (e + x) - y * y - z * z


def add(p, q):
    return tuple(a + b for a, b in zip(p, q))


def subtract(p, q):
    return tuple(a - b for a, b in zip(p, q))


def scale(t):
    check(-1 < t < 1, "generator outside (-1,1)")
    return (1 + t) / (1 - t)


def check_speed(v, doppler2):
    check(-1 < v < 1, "speed outside (-1,1)")
    check(doppler2 * (1 - v) == 1 + v, "squared Doppler ratio")


def light_cone(p, out, d):
    # A passive x boost scales E-x by d and E+x by its reciprocal.
    check(out[0] - out[1] == d * (p[0] - p[1]), "E-x")
    check(d * (out[0] + out[1]) == p[0] + p[1], "E+x")
    check(out[2:] == p[2:], "transverse components")


def boosts(t, p, beta, gamma, gb, D, out, norm):
    check(D == scale(t), "boost scale")
    check_speed(beta, D * D)
    check(gamma - gb == 1 / D and gamma + gb == D, "boost coefficients")
    check(gb == gamma * beta and gamma**2 - gb**2 == 1, "boost determinant")
    light_cone(p, out, D)
    check(square(out) == norm == square(p), "Minkowski square")
    return t, p


def velocities(a, b, v, gap, A, B, C):
    for speed, ratio in ((a, A), (b, B), (v, C)):
        check_speed(speed, ratio)
    den = 1 + a * b
    check(den > 0 and v * den == a + b, "velocity composition")
    check(gap == 1 - v * v and gap > 0, "subluminal gap")
    check(gap * den**2 == (1 - a * a) * (1 - b * b), "gap factorization")
    check(C == A * B, "squared Doppler composition")
    return a, b


def rapidity(t, r, h, a, b, v, D1, D2, D12):
    for param, speed, d in ((t, a, D1), (r, b, D2), (h, v, D12)):
        check(d == scale(param), "positive Doppler factor")
        check_speed(speed, d * d)
    check(h * (1 + t * r) == t + r, "generator composition")
    check(v * (1 + a * b) == a + b, "speed from composed boost")
    check(D12 == D1 * D2, "additive rapidity in exponential coordinates")
    return t, r


def direction(x, y):
    check(x * x + y * y == 1, "unit direction")


def photons(t, x, y, X, Y, f, J):
    direction(x, y)
    direction(X, Y)
    d = scale(t)
    gamma = (d + 1 / d) / 2
    beta = (d - 1 / d) / (2 * gamma)
    check(f > 0, "photon frequency")
    light_cone((1, x, y, 0), (f, f * X, f * Y, 0), d)
    den = 1 - beta * x
    check(f == gamma * den and X * den == x - beta, "Doppler and aberration")
    # Differentiate X(1-beta*x) = x-beta at fixed beta.
    check(J * den == 1 + beta * X and J * f * f == 1, "solid angle change")
    if beta and abs(x) < 1:
        check((x - X) * beta > 0, "headlight direction")
    if X == 0:
        check(x == beta and f * gamma == 1, "transverse frequency")
        check(f < 1 if t else f == 1, "transverse shift")
    return t, (x, y)


def compton(m, w, x, y, q, recoil, T, shift, edge, s, t, u):
    direction(x, y)
    energy = q[0]
    check(m > 0 and w > 0 and energy > 0, "Compton mass and energies")
    p, k = (m, 0, 0, 0), (w, w, 0, 0)
    check(q[1:] == (energy * x, energy * y, 0), "outgoing photon direction")
    check(square(q) == 0 and square(recoil) == m * m, "outgoing shells")
    check(add(p, k) == add(recoil, q), "four-momentum balance")
    check((m + w * (1 - x)) * energy == m * w, "photon energy")
    check(shift == 1 / energy - 1 / w and m * shift == 1 - x, "wavelength shift")
    check(T == w - energy == recoil[0] - m, "recoil energy")
    check(0 <= T <= edge < w and (m + 2 * w) * edge == 2 * w * w, "Compton edge")
    check((T == 0) == (x == 1) and (T == edge) == (x == -1), "endpoint equality")
    check(s == square(add(k, p)), "Mandelstam s")
    check(t == square(subtract(k, q)), "Mandelstam t")
    check(u == square(subtract(k, recoil)), "Mandelstam u")
    check(s + t + u == 2 * m * m, "Mandelstam sum")
    return m, w, (x, y)


def thresholds(m, M, pair, excess, lab, kinetic, beam):
    check(m > 0 and M > 0, "threshold masses")
    # With a stationary target the invariant grows linearly in incident energy.
    check(M * (M + 2 * pair) == (M + 2 * m)**2, "pair threshold")
    check(excess == pair - 2 * m and excess * M == 2 * m * m > 0, "recoil cost")
    check((pair == 4 * m) == (M == m), "electron target")
    check(2 * m * (m + lab) == (4 * m)**2 == (2 * beam)**2, "four-body threshold")
    check(lab - m == kinetic == 6 * m, "fixed-target kinetic energy")
    check(beam - m == m, "collider kinetic energy per beam")
    return m, M


def forbidden(t, r, m, w, x, y, p, k, other, absorb, emit, pair):
    direction(x, y)
    check(m > 0 and w > 0, "mass and frequency")
    for parameter, particle in ((t, p), (r, other)):
        light_cone((m, 0, 0, 0), particle, scale(parameter))
        check(particle[0] > 0 and square(particle) == m * m, "future mass shell")
    check(k == (w, w * x, w * y, 0) and square(k) == 0, "real photon")
    dot = p[0] * k[0] - sum(a * b for a, b in zip(p[1:], k[1:]))
    check(absorb == square(add(p, k)) - m * m == 2 * dot > 0, "absorption")
    check(emit == square(subtract(p, k)) - m * m == -2 * dot < 0, "emission")
    difference = square(subtract(p, other))
    check(difference <= 0 and (difference == 0) == (p == other), "relative motion")
    check(pair == square(add(p, other)) == 4 * m * m - difference > 0, "pair mass")
    return t, r, m, w, (x, y)


def circle(u):
    """Map a reduced rational slope to integer homogeneous coordinates."""
    a, b = u.as_integer_ratio()
    den = a * a + b * b
    return F(b * b - a * a, den), F(2 * a * b, den)


def domains():
    """Independent ordered coverage, including the omitted point at infinity."""
    speeds = sorted(F(i, j) for j in range(1, 8) for i in range(1 - j, j)
                    if gcd(i, j) == 1)
    slopes = sorted(F(i, j) for j in range(1, 6) for i in range(-7, 8)
                    if gcd(i, j) == 1)
    angles = list(map(circle, slopes)) + [(-1, 0)]
    # At X=0, the incident half-angle tangent for positive y is 1/D.
    angles.extend(circle(1 / scale(t)) for t in speeds if 1 / scale(t) not in slopes)
    check(len(speeds) == 35 and len(angles) == len(set(angles)) == 68, "grid size")
    vectors = (
        (0, 0, 0, 0), (1, 0, 0, 0), (1, 1, 0, 0), (1, -1, 0, 0),
        (5, 1, 2, 4), (0, -2, 3, 1), (-7, 4, -5, 1),
        (F(7, 13), F(-8, 9), F(1, 97), F(5, 3)), (10**12, 10**12 - 1, -1, 2),
    )
    masses = (F(1, 97), F(1, 3), 1, F(5, 2), 13, 10**6)
    rays = ((1, 0), (-1, 0), (F(3, 5), F(4, 5)))
    scaled = [(t, masses[i % len(masses)]) for i, t in enumerate(speeds)]
    yield boosts, product(speeds, vectors)
    yield velocities, product(speeds, repeat=2)
    yield rapidity, product(speeds, repeat=2)
    yield photons, product(speeds, angles)
    yield compton, product(masses, masses, angles)
    yield thresholds, product(masses, repeat=2)
    yield forbidden, ((t, r, m, w, ray)
                      for (t, m), (r, w), ray in product(scaled, scaled, rays))


def canonical(row):
    return json.dumps(row, sort_keys=True, separators=(",", ":")).encode("ascii") + b"\n"


def rational(value):
    # Reject exponent notation before Fraction can expand a huge power of ten.
    check(isinstance(value, str) and re.fullmatch(r"-?[0-9]+(?:/[0-9]+)?", value),
          "fraction syntax")
    try:
        result = F(value)
    except (ValueError, ZeroDivisionError) as error:
        raise Invalid("invalid fraction") from error
    check(value == str(result), "noncanonical fraction")
    return result


def decode(raw, fields):
    try:
        row = json.loads(raw.decode("ascii"))
    except (UnicodeDecodeError, ValueError) as error:
        raise Invalid("invalid JSON") from error
    check(isinstance(row, dict) and row.keys() == fields, "field set")
    check(canonical(row) == raw, "noncanonical JSON or duplicate key")
    for name, value in row.items():
        if name in {"p", "out", "q", "recoil", "k", "other"}:
            check(isinstance(value, list) and len(value) == 4, "four-vector shape")
            row[name] = tuple(map(rational, value))
        else:
            row[name] = rational(value)
    return row


def verify(test, lines, expected):
    fields = signature(test).parameters.keys()
    count = 0
    for number, (raw, key) in enumerate(zip_longest(lines, expected), start=1):
        try:
            check(raw is not None and key is not None, "record count")
            inputs = test(**decode(raw, fields))
            check(inputs == key, "input grid or order")
        except Invalid as error:
            raise Invalid(f"{test.__name__}.jsonl line {number}: {error}") from error
        count += 1
    return count


def corruptions(raw):
    """Perturb each rational separately and challenge the schema and encoding."""
    row = json.loads(raw)
    yield b"{\n"
    yield b"[]\n"
    yield raw.rstrip()
    yield canonical(dict(row, extra="1"))
    scalar = next(k for k, v in row.items() if isinstance(v, str))
    yield b'{"' + scalar.encode("ascii") + b'":"0",' + raw[1:]
    for invalid in ("1/0", "2/4", "2/1", "0.5", "+1", "1/-3", 1, True, None, []):
        yield canonical({**row, scalar: invalid})
    for name, value in row.items():
        yield canonical({k: v for k, v in row.items() if k != name})
        if isinstance(value, list):
            yield canonical({**row, name: value[:3]})
            yield canonical({**row, name: "0"})
            for i, entry in enumerate(value):
                vector = value.copy()
                vector[i] = str(F(entry) + F(1, 1009))
                yield canonical({**row, name: vector})
        else:
            yield canonical({**row, name: str(F(value) + F(1, 1009))})
        if name in {"t", "r", "a", "b", "v", "beta", "h"}:
            for boundary in ("-1", "1"):
                yield canonical({**row, name: boundary})
        if name in {"m", "M", "w", "f"}:
            for boundary in ("0", "-1"):
                yield canonical({**row, name: boundary})


def mutations(test, lines, expected):
    # Run row-level faults without hashes or a grid, so a changed input must
    # also fail its algebraic or domain checks. Test coverage separately.
    fields = signature(test).parameters.keys()
    rejected = 0
    for raw in corruptions(lines[4]):
        try:
            test(**decode(raw, fields))
        except Invalid:
            rejected += 1
        else:
            raise Invalid(f"accepted altered {test.__name__} row {raw!r}")
    a, b = lines[:2]
    for bad in ((a,), (a, b, a), (b, a), (a, a)):
        try:
            verify(test, bad, expected[:2])
        except Invalid:
            rejected += 1
        else:
            raise Invalid(f"accepted altered {test.__name__} coverage")
    return rejected


def main():
    directory = Path(__file__).resolve().parent / "data"
    total = rejected = 0
    for test, grid in domains():
        path = directory / f"{test.__name__}.jsonl"
        lines = path.read_bytes().splitlines(keepends=True)
        expected = list(grid)
        count = verify(test, lines, expected)
        faults = mutations(test, lines, expected)
        print(f"{test.__name__} rows={count} rejected={faults}")
        total += count
        rejected += faults
    print(f"PASS exact rows={total} rejected_mutations={rejected}")


if __name__ == "__main__":
    try:
        main()
    except (Invalid, OSError) as error:
        sys.exit(f"FAIL {error}")
