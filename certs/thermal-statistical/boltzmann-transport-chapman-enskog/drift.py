"""Produce two D2Q9 collision traces with binary32 rounding after each operation."""

import argparse
import json
import struct
from fractions import Fraction
from itertools import product
from pathlib import Path

VELOCITIES = tuple(product((-1, 0, 1), repeat=2))
WEIGHTS36 = tuple(4 ** (2 - abs(x) - abs(y)) for x, y in VELOCITIES)
BINARY32 = struct.Struct(">f")


def single(value):
    return BINARY32.unpack(BINARY32.pack(float(value)))[0]


def accumulate(values):
    total = 0.0
    for value in values:
        total = single(total + value)
    return total


def collide(population, tau):
    density = accumulate(population)

    def velocity(axis):
        momentum = accumulate(c[axis] * f for c, f in zip(VELOCITIES, population))
        return single(momentum / density)

    ux, uy = velocity(0), velocity(1)
    speed2 = single(single(ux * ux) + single(uy * uy))
    omega = single(1 / single(tau))
    for (x, y), weight, f in zip(VELOCITIES, WEIGHTS36, population):
        projection = single(x * ux + y * uy)
        linear = single(1 + single(3 * projection))
        quadratic = single(4.5 * single(projection * projection))
        shape = single(single(linear + quadratic) - single(1.5 * speed2))
        equilibrium = single(single(single(weight / 36) * density) * shape)
        yield single(f + single(omega * single(equilibrium - f)))


def witness(case, inputs, tau):
    before = tuple(map(single, inputs))
    if before != inputs:
        raise ValueError("inexact input population")
    after = tuple(collide(before, tau))
    delta = [Fraction(a) - Fraction(b) for a, b in zip(after, before)]
    drift = [Fraction(accumulate(after)) - Fraction(accumulate(before)), sum(delta)]
    for axis in (0, 1):
        drift.append(sum(c[axis] * d for c, d in zip(VELOCITIES, delta)))
    return {
        "case": case,
        "f": list(map(str, inputs)),
        "tau": str(tau),
        "post32": [str(Fraction(f)) for f in after],
        "drift32": list(map(str, drift)),
    }


def examples():
    # Add one unit on the (+1,+1) diagonal to an equilibrium at rest.
    perturbed = (*WEIGHTS36[:-1], WEIGHTS36[-1] + 1)
    yield witness("nonequilibrium", tuple(Fraction(i, 32) for i in perturbed), Fraction(3, 4))

    # u = (p/q, p/q), rho = 36 q^2 / 2^27. This clears both velocity
    # denominators and keeps all nine initial populations exactly representable.
    p, q = 4, 1839
    fixed = []
    for (x, y), weight in zip(VELOCITIES, WEIGHTS36):
        r = (x + y) * p
        numerator = 2 * q * q + 6 * q * r + 9 * r * r - 6 * p * p
        fixed.append(Fraction(weight * numerator, 2**28))
    yield witness("fixed_point", tuple(fixed), Fraction(5, 8))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    directory = parser.parse_args().directory
    directory.mkdir(parents=True, exist_ok=True)
    with (directory / "drift.jsonl").open("w", encoding="ascii", newline="\n") as stream:
        for row in examples():
            print(json.dumps(row, sort_keys=True, separators=(",", ":")), file=stream)


if __name__ == "__main__":
    main()
