"""Adversarial replay of altered records, independently of the checksum file."""

from collections import Counter
from fractions import Fraction as Q
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import certificates as cert


def edits(obj):
    """Change each scalar leaf exactly once, retaining valid JSON and field types."""
    if isinstance(obj, list):
        for i, item in enumerate(obj):
            for altered in edits(item):
                yield obj[:i] + [altered] + obj[i+1:]
    elif isinstance(obj, dict):
        for key, item in obj.items():
            for altered in edits(item):
                yield {**obj, key: altered}
    elif type(obj) is int:
        yield obj ^ 1
    elif isinstance(obj, str) and "/" in obj:
        yield str(Q(obj) + 1)
    elif isinstance(obj, str):
        swaps = {"collapse": "expansion", "expansion": "collapse", "obstructed": "collapse",
                 "marginal": "stable", "unstable": "stable", "stable": "unstable",
                 "no_growing_mode": "necessary_condition_met",
                 "necessary_condition_met": "no_growing_mode"}
        yield swaps[obj]
    else:
        raise TypeError("missing edit for value")


def corruptions(raw):
    record = json.loads(raw)
    for changed in edits(record["result"]):
        yield "value", cert.encode({**record, "result": changed})
    for field in record["result"]:
        short = record["result"].copy()
        del short[field]
        yield "missing", cert.encode({**record, "result": short})
    yield "extra", cert.encode({**record, "input": {**record["input"], "padding": 0}})
    yield "duplicate", b'{"kind":"flow",' + raw[1:]
    yield "truncated", raw[:-2]
    yield "nonfinite", b'{"result":NaN,' + raw[1:]


def main():
    counts = Counter()
    seen = set()
    for number, line in enumerate(cert.DATA.read_bytes().splitlines(True), 1):
        cert.verify_line(line)
        for tag, raw in corruptions(line):
            if raw in seen or raw == line:
                raise RuntimeError("duplicate or empty corruption")
            seen.add(raw)
            try:
                cert.verify_line(raw)
            except cert.Rejected:
                counts[tag] += 1
            else:
                raise RuntimeError(f"line {number} accepted a {tag} corruption")
    if counts["value"] < 500:
        raise RuntimeError("insufficient distinct semantic corruptions")
    print(f"corruptions rejected {len(seen)}/{len(seen)}", dict(counts))


if __name__ == "__main__":
    main()
