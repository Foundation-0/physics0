"""Produce exact certificates from real state maps on (psi, psi')."""

import argparse
import hashlib
import json
from fractions import Fraction as Q
from pathlib import Path


ROOT = Path(__file__).resolve().parent
IDENTITY = (Q(1), Q(0), Q(0), Q(1))
POWERS = (1, 2, 3, 4, 5, 6, 8, 12, 16, 32)


def delta(strength):
    return ("delta", Q(strength))


def wave(q, a, b):
    return ("wave", Q(q), a, b)


def decay(kappa, h):
    return ("decay", Q(kappa), Q(h))


def state(layer):
    # Each layer maps its right endpoint to its left endpoint. Both
    # components are continuous at an ordinary potential step.
    kind, q, *parameters = layer
    if kind == "delta":
        return Q(1), Q(0), -2 * q, Q(1)
    if kind == "wave":
        a, b = parameters
        norm = a*a + b*b
        c, s = Q(a*a - b*b, norm), Q(2*a*b, norm)
        return c, -s / q, q * s, c
    if kind == "decay":
        h, = parameters
        ch, sh = (h + 1/h) / 2, (h - 1/h) / 2
        return ch, -sh / q, -q * sh, ch
    raise ValueError(kind)


def product(left, right):
    a, b, c, d = left
    e, f, g, h = right
    return a*e + b*g, a*f + b*h, c*e + d*g, c*f + d*h


def field(layers):
    matrix = IDENTITY
    for layer in layers:
        matrix = product(matrix, state(layer))
    return matrix


def probabilities(k, matrix):
    # Match to equal exterior wavevectors just once, at the two endpoints.
    # x + i y is twice the incoming coefficient for unit outgoing amplitude.
    a, b, c, d = matrix
    x, y = a + d, k*b - c/k
    u, v = a - d, k*b + c/k
    norm = x*x + y*y
    left = ((u*x + v*y) / norm, (v*x - u*y) / norm)
    right = ((-u*x + v*y) / norm, (v*x + u*y) / norm)
    through = (2*x / norm, -2*y / norm)
    return (left, through, right, through), 4 / norm


def scattering_cases():
    for k in (Q(1, 3), Q(1), Q(3, 2), Q(5, 7), Q(17, 4)):
        for omega in (-5, Q(-2, 3), Q(-1, 11), 0, Q(2, 5), 3, 41):
            yield "delta", k, [delta(omega)]
        for ratio, a, b in ((Q(1, 2), 3, 2), (Q(2, 3), 4, 1),
                            (Q(7, 3), 2, 5), (4, 1, 1)):
            yield "step", k, [wave(ratio*k, a, b)]
        for scale, h in ((Q(3, 5), Q(8, 7)), (2, 64)):
            yield "decay", k, [decay(scale*k, h)]

        p = wave(k, 2, 1)
        well = wave(3*k, 4, 3)
        slow = wave(k/2, 1, 3)
        opaque = decay(2*k, Q(25, 2))
        kick = delta(Q(-3, 5))
        barrier = delta(7*k)
        for layers in ([slow, well, kick], [barrier, p, opaque, well],
                       [opaque, slow, well, kick, p, barrier],
                       [well, kick, slow, opaque, p, well, slow],
                       [kick, well, slow, opaque, p, barrier] * 3):
            yield "stack", k, layers

        for b in (21, 201, 2001):
            mirror = delta(k * Q(b*b - 1, 2*b))
            yield "delta-on", k, [mirror, wave(k, 1, b), mirror]
            yield "delta-off", k, [mirror, wave(k, 1, 1), mirror]

    k = Q(1)
    for m in range(2, 17):
        mirror = decay(k, 2**m)
        yield "decay-on", k, [mirror, wave(k, 1, 1), mirror]
        yield "decay-off", k, [mirror, wave(k, 0, 1), mirror]


def band_cases():
    k = Q(3, 2)
    # Vary the strength at two different spacings to sample both trace signs.
    for a, b in ((2, 1), (3, 4)):
        for target in (0, Q(1, 2), Q(-1, 2), Q(2, 3), Q(-2, 3),
                       1, -1, Q(5, 4), Q(-5, 4)):
            g = (Q(target) * (a*a + b*b) - (a*a - b*b)) / (2*a*b)
            yield "comb", k, [delta(k*g), wave(k, a, b)]
    for a, b in ((1, 0), (0, 1)):
        yield "comb", k, [delta(0), wave(k, a, b)]

    # Bilayers with tau = 0, 1/2 and -1/2, respectively.
    for ratio, a, b, m, n in ((13, 1, 9, 4, 13), (Q(8, 3), 1, 13, 3, -4),
                              (Q(8, 3), 1, 13, 4, 3)):
        yield "layered", k, [wave(ratio, a, b), wave(1, m, n)]
    for sign in (-1, 1):
        for b in (3, 2, 1):
            yield "layered", k, [wave(2, 1, 1), wave(1, 1, sign*b)]
        for h in (2, 4, 16):
            yield "layered", k, [decay(3, h), wave(1, 2, sign)]
        yield "layered", k, [wave(1, 1, sign), wave(3, 3, 1), wave(2, 4, 3)]


def scattering_records():
    for index, (kind, k, layers) in enumerate(scattering_cases(), 1):
        matrix = field(layers)
        amplitudes, transmission = probabilities(k, matrix)
        yield dict(id=f"s{index:03d}", kind=kind, k=k, layers=layers,
                   field=matrix, amplitudes=amplitudes, transmission=transmission)


def band_records():
    for index, (kind, k, layers) in enumerate(band_cases(), 1):
        cell = field(layers)
        tau = (cell[0] + cell[3]) / 2
        band = "pass" if abs(tau) < 1 else "gap" if abs(tau) > 1 else "edge"
        powers = []
        matrix = IDENTITY
        for n in range(1, max(POWERS) + 1):
            matrix = product(matrix, cell)
            if n in POWERS:
                _, transmission = probabilities(k, matrix)
                powers.append((n, matrix, transmission))
        yield dict(id=f"b{index:03d}", kind=kind, k=k, layers=layers,
                   field=cell, tau=tau, band=band, powers=powers)


def encode(records):
    # Only Fractions need a custom encoding. Phase parameters and cell
    # counts stay JSON integers.
    return b"".join((json.dumps(row, default=str, sort_keys=True,
                                separators=(",", ":")) + "\n").encode("ascii")
                    for row in records)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true",
                        help="replace the data files instead of comparing them")
    args = parser.parse_args()
    tables = {"data/bands.jsonl": encode(band_records()),
              "data/scattering.jsonl": encode(scattering_records())}
    counts = [f"{Path(name).stem}={len(data.splitlines())}" for name, data in tables.items()]
    tables["data/SHA256SUMS"] = "".join(
        f"{hashlib.sha256(data).hexdigest()}  {name}\n"
        for name, data in tables.items()
    ).encode("ascii")
    if args.write:
        (ROOT / "data").mkdir(exist_ok=True)
    for name, data in tables.items():
        path = ROOT / name
        if args.write:
            path.write_bytes(data)
        elif not path.is_file() or path.read_bytes() != data:
            raise SystemExit(f"{name} differs from deterministic generation")
    print("generated" if args.write else "regeneration PASS", *counts)


if __name__ == "__main__":
    main()
