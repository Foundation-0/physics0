"""Record floating-point witnesses with explicit rounding after every operation."""

import json
import struct
import sys
from fractions import Fraction as F
from pathlib import Path


def witness(bits, case, energy, momentum, nx, ny):
    code = {32: ">f", 64: ">d"}[bits]

    def rounded(value):
        return struct.unpack(code, struct.pack(code, float(value)))[0]

    beta = momentum / energy
    vector = (energy, nx * momentum, ny * momentum, F(0))
    b = rounded(beta)
    four = tuple(map(rounded, vector))
    e2, x2, y2, _ = (rounded(a * a) for a in four)
    return {
        "case": case,
        "bits": str(bits),
        "beta": str(beta),
        "gap": str(1 - beta**2),
        "p": list(map(str, vector)),
        "mass2": str(energy**2 - momentum**2),
        "rounded_beta": str(F(b)),
        "rounded_gap": str(F(rounded(1 - rounded(b * b)))),
        "rounded_p": [str(F(a)) for a in four],
        "left_mass2": str(F(rounded(rounded(e2 - x2) - y2))),
        "grouped_mass2": str(F(rounded(e2 - rounded(x2 + y2)))),
    }


def records():
    for bits, power in ((32, 13), (64, 28)):
        # The exact midpoint example has non-unit mass at this energy.
        yield witness(bits, "midpoint", F(4096), 4096 * (1 - F(1, 2**25)), 1, 0)
        d = F(2**power)
        energy, momentum = (d + 1 / d) / 2, (d - 1 / d) / 2
        yield witness(bits, "axial", energy, momentum, 1, 0)
        yield witness(bits, "split", energy, momentum, F(45, 53), F(28, 53))


if __name__ == "__main__":
    target = Path(sys.argv[1]) / "drift.jsonl"
    with target.open("w", encoding="ascii", newline="\n") as out:
        for row in records():
            print(json.dumps(row, sort_keys=True, separators=(",", ":")), file=out)
