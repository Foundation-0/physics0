"""Generate deterministic Bateman certificates by Laplace residues."""

import argparse
from fractions import Fraction as F
import json
from math import factorial, prod
from pathlib import Path
import struct


def distinct(steps, scale, source, r):
    """The last rate is zero. Each row is a separate partial fraction sum."""
    rates = [scale * step for step in steps] + [F(0)]
    coeff = []
    values = []
    exponentials = [r**n for n in steps] + [F(1)]
    for k in range(len(rates)):
        numerator = source * prod(rates[:k])
        residues = [
            numerator / prod(b - a for b in rates[:k + 1] if b != a)
            for a in rates[:k + 1]
        ]
        coeff.append(list(map(str, residues)))
        values.append(sum(c * e for c, e in zip(residues, exponentials)))

    activity = [x * y for x, y in zip(rates, values)]
    ratio = None
    if len(steps) >= 2:
        a, b = steps[:2]
        regime = "inverse" if a > b else "transient"
        if b >= 1001 * a:
            regime = "secular"
        ratio = {
            "regime": regime,
            "now": str(activity[1] / activity[0]),
            "limit": str(F(b, b - a)) if a < b else "infinity",
        }
    return {
        "kind": "chain", "steps": steps, "scale": str(scale), "r": str(r),
        "source": str(source), "residues": coeff, "population": list(map(str, values)),
        "activity": list(map(str, activity)), "ratio": ratio,
    }


def principal_part(prefix, pole, source):
    """Expand H(s)=(s+pole)^d L(s) about -pole to degree d-1."""
    degree = prefix.count(pole)
    taylor = [source * prod(prefix[:-1])] + [F(0)] * (degree - 1)
    for other in prefix:
        if other == pole:
            continue
        # Divide the truncated series by (other - pole) + x.
        for j in range(degree):
            lower = taylor[j - 1] if j else F(0)
            taylor[j] = (taylor[j] - lower) / (other - pole)
    # 1/(s+pole)^(j+1) inverts to t^j exp(-pole*t)/j!.
    return [str(term / factorial(j)) for j, term in enumerate(reversed(taylor))]


def repeated(rates, source):
    modes = []
    chain = rates + [F(0)]
    for size in range(1, len(chain) + 1):
        prefix = chain[:size]
        modes.append({str(x): principal_part(prefix, x, source) for x in set(prefix)})
    first = next(i for i, x in enumerate(rates) if x in rates[:i])
    return {
        "kind": "pole", "rates": list(map(str, rates)), "source": str(source),
        "collision": [rates.index(rates[first]), first], "modes": modes,
    }


def binary32(value):
    return struct.unpack(">f", struct.pack(">f", float(value)))[0]


def word(value):
    return struct.pack(">f", value).hex()


def drift(c, r):
    """Round exact exponentials once, then round each operation separately."""
    x = binary32(r**c)
    y = binary32(r**(c + 1))
    child = binary32(c * binary32(x - y))
    terminal = binary32(binary32(1 - binary32((c + 1) * x)) + binary32(c * y))
    total = binary32(binary32(x + child) + terminal)
    return {
        "kind": "binary32", "c": c, "r": str(r), "exponentials": [word(x), word(y)],
        "population": list(map(word, (x, child, terminal))), "total": word(total),
    }


def records():
    profiles = (
        [1], [1, 2], [2, 1], [1, 1001], [5, 4, 2], [1, 5, 4],
        [3, 7, 2, 11], [11, 2, 7, 3], [5, 3, 8, 9, 2], [1, 4, 9, 2, 3, 7],
        [1, 3, 5, 7, 9, 11, 13], [16, 9, 1, 4, 5, 12, 7, 2],
    )
    for i, steps in enumerate(profiles, 1):
        for r in (F(1), F(2, 3), F(1, 2), F(1, 4), F(1, 8)):
            yield distinct(steps, F(i, i + 1), F(i * i + 1, 5), r)
    for i, steps in enumerate(([1, 1], [4, 4, 4], [1, 3, 1], [2, 7, 7],
                               [3, 5, 3, 5], [2, 3, 2, 2, 3, 7]), 1):
        yield repeated([F(x, i + 1) for x in steps], F(3 * i, 2))
    for n in range(7, 11):
        yield drift(2**n, 1 - F(3, 2**(n + 13)))
    for c in (512, 1024):
        yield drift(c, F(2047, 2048))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="compare bytes without writing")
    args = parser.parse_args()
    path = Path(__file__).resolve().parent / "data" / "decay.jsonl"
    content = "".join(json.dumps(row, sort_keys=True, separators=(",", ":")) + "\n"
                      for row in records()).encode("ascii")
    if args.check:
        if content != path.read_bytes():
            raise SystemExit("decay.jsonl differs from regeneration")
        print("decay.jsonl reproducible")
    else:
        path.parent.mkdir(exist_ok=True)
        path.write_bytes(content)


if __name__ == "__main__":
    main()
