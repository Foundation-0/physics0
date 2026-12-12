"""Replay canonical data independently, then challenge the same validation path."""

from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))

import blocks
import fluids


class Discrepancy(ValueError):
    """A difference between the supplied data and the independent solution."""


def check_row(row, expected, label):
    # Canonical encoding also distinguishes false, 0 and 0.0, even in lists.
    if row != expected or json.dumps(row, sort_keys=True) != json.dumps(expected, sort_keys=True):
        raise Discrepancy(f"{label}: expected {expected}, received {row}")


def check_table(payload, expected, name):
    lines = payload.splitlines(keepends=True)
    if len(lines) != len(expected):
        raise Discrepancy(f"{name}: incorrect record count")
    rows = []
    for index, (raw, wanted) in enumerate(zip(lines, expected), 1):
        row = json.loads(raw)
        label = f"{name} line {index}"
        check_row(row, wanted, label)
        canonical = json.dumps(row, sort_keys=True, separators=(",", ":")) + "\n"
        if canonical.encode("ascii") != raw:
            raise Discrepancy(f"{label}: noncanonical encoding")
        rows.append(row)
    return rows


def read(root, expected):
    paths = sorted((root / "data").glob("*.jsonl"))
    if [p.name for p in paths] != sorted(f"{k}.jsonl" for k in expected):
        raise Discrepancy("wrong set of JSONL files")
    blobs = {p: p.read_bytes() for p in paths}
    manifest = "".join(f"{sha256(b).hexdigest()}  data/{p.name}\n" for p, b in blobs.items())
    if (root / "SHA256SUMS").read_bytes() != manifest.encode("ascii"):
        raise Discrepancy("wrong digest or manifest")
    return {p.stem: check_table(b, expected[p.stem], p.name) for p, b in blobs.items()}


def corrupt(value):
    """Enumerate single-leaf changes without touching the source records."""
    if isinstance(value, dict):
        for key, item in value.items():
            for bad in corrupt(item):
                yield {**value, key: bad}
    elif isinstance(value, list):
        for i, item in enumerate(value):
            for bad in corrupt(item):
                yield value[:i] + [bad] + value[i+1:]
    elif type(value) is int:
        yield value ^ 1
    elif isinstance(value, str):
        try:
            number = Fraction(value)
        except ValueError:
            yield value + "?"
        else:
            yield str(number + 1)
    else:
        raise TypeError(type(value))


def rejected(function, *args):
    try:
        function(*args)
    except Discrepancy:
        return 1
    raise RuntimeError(f"mutation survived in {function.__name__}")


def challenge(tables, expected):
    fields = structure = 0
    for name, rows in tables.items():
        reference = expected[name]
        for row, target in zip(rows, reference):
            for mutant in corrupt(row):
                fields += rejected(check_row, mutant, target, name)
            truncated = row.copy()
            truncated.pop(next(iter(truncated)))
            structure += rejected(check_row, truncated, target, name)
            structure += rejected(check_row, dict(row, extra=0), target, name)
        lines = (ROOT / "data" / f"{name}.jsonl").read_bytes().splitlines(keepends=True)
        for bad in (lines[1:], lines + lines[:1], [b" " + lines[0]] + lines[1:]):
            structure += rejected(check_table, b"".join(bad), reference, name)
        if len(lines) > 1:
            structure += rejected(check_table, b"".join(reversed(lines)), reference, name)

    # Changes that preserve graph counts or both pressure and density totals.
    path = next(g for g in tables["graphs"] if g["n"] == 3 and g["class"] == 1)
    structure += rejected(check_row, dict(path, terms=["0", "0", "0"]), path, "erased path")
    structure += rejected(check_row, {**path, "class": True}, path, "bool alias")
    structure += rejected(check_row, dict(path, blocks=[1.0, 2]), path, "numeric alias")
    return fields, structure


def reference():
    return {**blocks.reference(), **fluids.reference()}


if __name__ == "__main__":
    solution = reference()
    data = read(ROOT, solution)
    field_count, other_count = challenge(data, solution)
    if (field_count, other_count) != (12940, 2342):
        raise RuntimeError("unexpected mutation coverage")
    print("Verified", sum(map(len, data.values())), "records in", len(data), "tables")
    for r in data["virial"]:
        print(f"n={r['n']} connected={r['connected']} reducible={r['reducible']} stars={r['star']}")
    print("Graph, density, Tonks (1..20) and PY/CS (1..30) residuals zero")
    print(f"Rejected {field_count} field mutations and {other_count} structural or paired faults")
