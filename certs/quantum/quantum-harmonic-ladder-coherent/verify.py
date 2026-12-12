"""Regenerate, validate and fault-test the exact oscillator certificates."""

import argparse
import hashlib
import json
import sys
from fractions import Fraction
from pathlib import Path


ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))  # Load only from the checkout under -I.
from certs import hermite, ladder, native, states


SUITES = ladder, hermite, states


def encode(datasets):
    return {
        f"data/{stem}.jsonl": b"".join(
            (json.dumps(row, sort_keys=True, separators=(",", ":"), allow_nan=False)
             + "\n").encode("ascii") for row in rows)
        for stem, rows in datasets.items()
    }


def manifest(payload):
    return "".join(f"{hashlib.sha256(payload[name]).hexdigest()}  {name}\n"
                   for name in sorted(payload)).encode("ascii")


def check_files(actual, sums, expected):
    if actual.keys() != expected.keys():
        raise ValueError("unexpected dataset inventory")
    if manifest(actual) != sums:
        raise ValueError("SHA256SUMS mismatch")
    for name in expected:
        if actual[name] != expected[name]:
            raise ValueError(f"{name} differs from deterministic regeneration")


def read_checked(expected):
    actual = {f"data/{p.name}": p.read_bytes() for p in (ROOT / "data").iterdir()}
    sums = (ROOT / "SHA256SUMS").read_bytes()
    check_files(actual, sums, expected)
    return {Path(name).stem: [json.loads(line) for line in data.splitlines()]
            for name, data in actual.items()}


def reject(label, check, *args):
    try:
        check(*args)
    except ValueError:
        return
    raise ValueError(f"mutation survived: {label}")


def perturb(value):
    if isinstance(value, list):
        return [perturb(value[0]), *value[1:]]
    if isinstance(value, int):
        return value ^ 1
    try:
        return str(Fraction(value) + 1)
    except ValueError:
        return "invalid"


def mutants(suite, datasets):
    # Supplement physically motivated faults with an edit to each field
    # that no explicit case touched, including inputs and index labels.
    covered = set()
    for stem, index, field, value in suite.mutations():
        covered.add((stem, field))
        yield stem, index, field, value
    for stem in sorted({stem for stem, _ in covered}):
        for index, row in enumerate(datasets[stem]):
            for field, value in row.items():
                if (stem, field) not in covered:
                    covered.add((stem, field))
                    yield stem, index, field, perturb(value)


def test_mutations(datasets, payload):
    # Semantic tests bypass the manifest and byte comparison deliberately.
    semantic = 0
    for suite in SUITES:
        for stem, index, field, value in mutants(suite, datasets):
            rows = datasets[stem].copy()
            if value == rows[index][field]:
                raise ValueError("ineffective mutation")
            rows[index] = {**rows[index], field: value}
            reject(f"{stem}[{index}].{field}", suite.verify, {**datasets, stem: rows})
            semantic += 1

    reject("vacuum Mandel parameter", states.statistics, "fock", 0)
    reject("fractional Fock level", states.statistics, "fock", Fraction(3, 2))
    reject("negative intensity", states.statistics, "coherent", -1)
    reject("zero scale", states.squeezing, 0)
    reject("inexact scale", states.squeezing, 1.0)
    reject("saturating pair", states.subheisenberg, Fraction(1, 2), Fraction(1, 2))

    sums = manifest(payload)
    reject("damaged manifest", check_files, payload, sums[:-1], payload)
    for name, body in payload.items():
        damaged = {**payload, name: body[:-2] + bytes([body[-2] ^ 1]) + body[-1:]}
        reject(name, check_files, damaged, sums, payload)
        # An attacker or a broken generator might also rewrite the checksum.
        short = {**payload, name: body[body.index(b"\n") + 1:]}
        reject(f"resealed {name}", check_files, short, manifest(short), payload)
    return semantic, 2 * len(payload) + 1


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="replace generated files")
    parser.add_argument("--native", action="store_true", help="check build/verify output")
    args = parser.parse_args()

    generated = {}
    for suite in SUITES:
        records = suite.generate()
        if generated.keys() & records.keys():
            raise ValueError("duplicate dataset name")
        generated.update(records)
    expected = encode(generated)
    if args.write:
        for suite in SUITES:
            suite.verify(generated)
        (ROOT / "data").mkdir(exist_ok=True)
        for name, body in expected.items():
            (ROOT / name).write_bytes(body)
        (ROOT / "SHA256SUMS").write_bytes(manifest(expected))

    records = read_checked(expected)
    for suite in SUITES:
        suite.verify(records)
    semantic, integrity = test_mutations(records, expected)
    counts = " ".join(f"{k}={len(records[k])}" for k in sorted(records))
    print(f"Python PASS {counts} rows={sum(map(len, records.values()))}")
    print(f"Mutations rejected: algebra={semantic} storage={integrity} domain=6")
    if args.native:
        rows = native.verify(ROOT / "build" / "verify", records)
        print(f"Native cross-check PASS rows={rows} bit_flips_rejected=3")


if __name__ == "__main__":
    main()
