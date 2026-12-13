"""Construct rational target-at-rest and spontaneous-decay certificates."""

import argparse
from fractions import Fraction as F
from itertools import product
import json
from pathlib import Path


def scattering(a, x, loss, share, c2):
    total = a + x
    final = total * (1 + loss)
    q = (total - final) * c2
    gap = max(-q, F(0))
    nr = gap * (1 + a / x)
    rel = gap * (total + final) / (2 * x)
    cm = gap * x / total
    rest = (total * c2) ** 2
    return {
        "incoming": [str(a), str(x)],
        "outgoing": [str(final * share), str(final * (1 - share))],
        "c2": str(c2),
        "q": str(q),
        "status": "endothermic" if q < 0 else "exothermic" if q > 0 else "neutral",
        "rest_s": str(rest),
        "minimum_s": str((final * c2) ** 2),
        "nr": str(nr),
        "rel": str(rel),
        "excess": str(rel - nr),
        "cm_at_gap": str(cm),
        "recoil_at_gap": str(gap - cm),
        "s_at_gap": str(rest + 2 * x * c2 * gap),
        "s_at_nr": str(rest + 2 * x * c2 * nr),
    }


def decay(parent, loss, partition, c2):
    final = parent * (1 + loss)
    masses = [final * w / sum(partition) for w in partition]
    rest = (parent * c2) ** 2
    minimum = (final * c2) ** 2
    row = {
        "incoming": [str(parent)],
        "outgoing": list(map(str, masses)),
        "c2": str(c2),
        "q": str(-parent * loss * c2),
        "status": "forbidden" if loss > 0 else "open" if loss < 0 else "boundary",
        "rest_s": str(rest),
        "minimum_s": str(minimum),
        "s_deficit": str(minimum - rest),
    }
    if loss <= 0:
        # Put any third product at rest. The other two have opposite momenta.
        w2 = ((parent - sum(masses[2:])) * c2) ** 2
        u, v = masses[0] * c2, masses[1] * c2
        row["pc_squared"] = str((w2 - (u + v) ** 2) * (w2 - (u - v) ** 2) / (4 * w2))
    return row


def records():
    losses = (F(-1, 3), F(0), F(1, 2**32), F(3, 10), F(2))
    for c2 in (F(1), F(9, 4), F(4, 9)):
        masses = (F(1, 17), F(1), F(31, 5))
        targets = (F(1, 11), F(1), F(25, 7))
        shares = (F(1, 7), F(1, 2), F(5, 6))
        for args in product(masses, targets, losses, shares):
            yield scattering(*args, c2)
        partitions = ((1, 1), (1, 6), (1, 1, 1), (1, 5, 7))
        for args in product(masses, losses, partitions):
            yield decay(*args, c2)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="compare without writing")
    args = parser.parse_args()
    path = Path(__file__).resolve().parent / "data" / "threshold.jsonl"
    lines = sorted(json.dumps(r, sort_keys=True, separators=(",", ":")) + "\n" for r in records())
    data = "".join(lines).encode("ascii")
    if args.check:
        if path.read_bytes() != data:
            raise SystemExit("threshold.jsonl differs from deterministic generation")
    else:
        path.write_bytes(data)
    print(f"threshold.jsonl {len(lines)} rows, {len(data)} bytes")


if __name__ == "__main__":
    main()
