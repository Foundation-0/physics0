"""Regenerate in memory, compare bytes, replay, and require all faults to fail."""

import argparse
import hashlib
import json
import sys
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))

import jets
import replay
import water
import waves

PRODUCERS = {"jets": jets, "water": water, "waves": waves}


def digest(data):
    return hashlib.sha256(data).hexdigest()


def manifest(files):
    return "".join(f"{digest(files[name])}  {name}\n" for name in sorted(files)).encode()


def compare(expected, actual, sums):
    if expected.keys() != actual.keys():
        raise ValueError("unexpected or missing JSONL file")
    if manifest(actual) != sums:
        raise ValueError("SHA256SUMS mismatch")
    for name in expected:
        if expected[name] != actual[name]:
            raise ValueError(f"regeneration mismatch in {name}")


def integrity_faults(files):
    count = 0
    sums = manifest(files)
    for name, payload in files.items():
        damaged = {**files, name: payload[:-1]}
        missing = {k: v for k, v in files.items() if k != name}
        # Test both a stale manifest and corruption followed by rehashing.
        for proposal, hashes in ((damaged, sums), (damaged, manifest(damaged)),
                                 (missing, manifest(missing))):
            try:
                compare(files, proposal, hashes)
            except ValueError:
                count += 1
            else:
                raise RuntimeError(f"integrity fault survived for {name}")
    return count


def run(write):
    files = {}
    counts = Counter()
    for name, producer in PRODUCERS.items():
        rows = producer.records()
        counts.update(row["kind"] for row in rows)
        files[f"data/{name}.jsonl"] = b"".join(
            (json.dumps(row, sort_keys=True, separators=(",", ":"),
                        allow_nan=False) + "\n").encode("ascii") for row in rows)
    if write:
        (ROOT / "data").mkdir(exist_ok=True)
        for name, data in files.items():
            (ROOT / name).write_bytes(data)
        (ROOT / "SHA256SUMS").write_bytes(manifest(files))

    actual = {path.relative_to(ROOT).as_posix(): path.read_bytes()
              for path in (ROOT / "data").glob("*.jsonl")}
    compare(files, actual, (ROOT / "SHA256SUMS").read_bytes())
    print(f"records={sum(counts.values())}", *(f"{k}={v}" for k, v in sorted(counts.items())))
    rejected = {name: p.mutations() for name, p in PRODUCERS.items()}
    rejected["integrity"] = integrity_faults(actual)
    print("producer rejected", *(f"{k}={v}" for k, v in rejected.items()))
    total = sum(rejected.values()) + replay.run()
    if total != 5503:
        raise RuntimeError(f"unexpected fault coverage: {total}")
    print(f"python PASS  rejected={total}  SHA256SUMS=OK  regenerated=identical")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="replace the generated files")
    run(parser.parse_args().write)
