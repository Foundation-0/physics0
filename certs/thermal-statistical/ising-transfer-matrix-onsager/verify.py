"""Rebuild all mathematical evidence in memory and compare canonical bytes."""

import argparse
import hashlib
import json
from fractions import Fraction
from math import comb
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))  # Use this checkout even in isolated mode.
from certs import chain, duality, lee_yang, obstructions, strip

MODULES = (chain, duality, lee_yang, obstructions, strip)


def require(condition, name):
    if not condition:
        raise ValueError(name)


def field_sum(row, x, y):
    """Undo the field normalization and evaluate the bivariate polynomial."""
    t = x*x - 1
    z = 1 / y**2
    n = len(row["field"]) - 1
    value = sum(a * t**j * z**i for i, c in enumerate(row["field"])
                for j, a in enumerate(c))
    return value * y**n / x**row["bonds"]


def cross_check(data):
    """Require full coverage and compare independent overlapping calculations."""
    fields = {(tuple(r["shape"]), r["boundary"]): r for r in data["lee_yang"]}
    require(len(fields) == 28 and sum(r["unit_roots"] for r in fields.values()) == 176,
            "field graph or root count")
    for (shape, _), row in fields.items():
        n = shape[0] if len(shape) == 1 else shape[0] * shape[1]
        require(row["unit_roots"] == n and len(row["field"]) == n + 1, "field degree")
        require([c[0] if c else 0 for c in row["field"]] ==
                [comb(n, i) for i in range(n + 1)], "uncoupled spins")
    checks = 0
    require(len(data["chain"]) == 180, "chain coverage")
    for r in data["chain"]:
        n = r["n"]
        if n > 12:
            continue
        x, y = Fraction(r["x"]), Fraction(r["y"])
        require(field_sum(fields[(n,), "ring"], x, y) == Fraction(r["z_ring"]),
                "ring field specialization")
        checks += 1
        if y == 1:
            require(field_sum(fields[(n,), "open"], x, y) == Fraction(r["z_open"]),
                    "open field specialization")
            checks += 1
    require(len(data["strip"]) == 10, "strip coverage")
    for r in data["strip"]:
        if r["boundary"] == "torus":
            duality.torus_check(r)
        if r["rows"] == 2:
            e = r["bonds"]
            f = fields[(2, r["columns"]), r["boundary"]]
            require(f["bonds"] == e, "field graph edge count")
            # At z=1, substitute t = x^2-1 and compare every coefficient of x^e Z.
            for k in range(e + 1):
                coefficient = sum(a * comb(j, k) * (-1)**(j-k)
                                  for c in f["field"] for j, a in enumerate(c) if j >= k)
                require(coefficient == r["laurent"].get(str(2*k-e), 0),
                        "strip field specialization")
            checks += 1
    require(checks == 180, "field specialization coverage")
    return checks


def native_table(strips):
    lines = []
    for row in strips:
        if row["boundary"] == "torus" and row["rows"] >= 3 and row["columns"] == 4:
            n = row["rows"] * row["columns"]
            for k, loops in enumerate(row["even_by_size"]):
                spins = row["laurent"].get(str(2*n - 2*k), 0)
                lines.append(f"hist {n} {k} {spins} {loops}\n")
    require(len(lines) == 58, "native histogram coverage")
    return "".join(lines).encode("ascii")


def canonical(rows):
    return b"".join((json.dumps(row, sort_keys=True, separators=(",", ":"), allow_nan=False)
                     + "\n").encode("ascii") for row in rows)


def manifest(files):
    return "".join(f"{hashlib.sha256(content).hexdigest()}  {path}\n"
                   for path, content in sorted(files.items())).encode("ascii")


def compare_files(expected, actual, sums):
    require(expected.keys() == actual.keys(), "unexpected or missing data file")
    for name in expected:
        require(actual[name] == expected[name], f"recomputation differs for {name}")
    require(sums == manifest(actual), "SHA256SUMS differs")


def mutations(data, files):
    killed = {m.__name__.split(".")[-1]: m.mutations() for m in MODULES}
    damaged = dict(files)
    damaged["data/strip.jsonl"] = damaged["data/strip.jsonl"].replace(b'"00"', b'"01"', 1)
    changed = dict(data, chain=[dict(data["chain"][0], z_ring="1")] + data["chain"][1:])
    faults = (
        lambda: compare_files(files, {}, manifest(files)),
        lambda: compare_files(files, files, manifest(files)[:-1]),
        lambda: compare_files(files, damaged, manifest(damaged)),
        lambda: cross_check(changed),
    )
    for fault in faults:
        try:
            fault()
        except ValueError:
            continue
        raise ValueError("undetected integration mutation")
    killed["integration"] = len(faults)
    return killed


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="regenerate JSONL and SHA256SUMS")
    parser.add_argument("--native", type=Path, help="cross-check a compiled verifier")
    args = parser.parse_args()
    data = {m.__name__.split(".")[-1]: list(m.records()) for m in MODULES}
    overlaps = cross_check(data)
    files = {f"data/{key}.jsonl": canonical(rows) for key, rows in data.items()}
    killed = mutations(data, files)
    if args.native:
        output = subprocess.check_output([args.native.resolve(), "--dump"])
        require(output == native_table(data["strip"]), "native spin or loop histogram")
        print("native agreement: 58 histogram rows")
    if args.write:
        (ROOT / "data").mkdir(exist_ok=True)
        for path, content in files.items():
            (ROOT / path).write_bytes(content)
        (ROOT / "SHA256SUMS").write_bytes(manifest(files))
    actual = {p.relative_to(ROOT).as_posix(): p.read_bytes()
              for p in (ROOT / "data").glob("*.jsonl")}
    compare_files(files, actual, (ROOT / "SHA256SUMS").read_bytes())
    rows = sum(map(len, data.values()))
    print(f"PASS {rows} records, {overlaps} field specializations, zero residuals")
    print(f"mutations killed: {sum(killed.values())} {killed}")


if __name__ == "__main__":
    main()
