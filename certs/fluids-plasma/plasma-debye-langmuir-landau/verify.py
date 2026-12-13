"""Validate the committed certificates without loading any producer."""

import argparse
import hashlib
import json
import runpy
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parent
FAMILIES = ("rounding", "shield", "waves")


def decode(body):
    rows = []
    seen = set()
    for line in body.splitlines(keepends=True):
        row = json.loads(line)
        canonical = json.dumps(row, allow_nan=False, sort_keys=True, separators=(",", ":"))
        if type(row) is not dict or line != (canonical + "\n").encode("ascii") or line in seen:
            raise ValueError("noncanonical or repeated certificate")
        rows.append(row)
        seen.add(line)
    if not rows:
        raise ValueError("empty dataset")
    return rows


def check_sums(files, manifest):
    expected = [hashlib.sha256(body).hexdigest() + "  " + name for name, body in files.items()]
    if manifest != ("\n".join(expected) + "\n").encode("ascii"):
        raise ValueError("SHA256SUMS mismatch")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--native", type=Path, help="also verify the C engine's --dump output")
    args = parser.parse_args()
    files = {f"data/{key}.jsonl": (ROOT / "data" / f"{key}.jsonl").read_bytes()
             for key in FAMILIES}
    if {str(p.relative_to(ROOT)) for p in (ROOT / "data").glob("*.jsonl")} != files.keys():
        raise ValueError("unexpected JSONL dataset")
    manifest = (ROOT / "SHA256SUMS").read_bytes()
    check_sums(files, manifest)
    mutations = runpy.run_path(str(ROOT / "mutations.py"))
    total = rejected = 0
    for family in FAMILIES:
        path = f"data/{family}.jsonl"
        body = files[path]
        rows = decode(body)
        module = runpy.run_path(str(ROOT / f"verify_{family}.py"))
        verify, coverage = module["verify"], module["check_corpus"]
        for i, row in enumerate(rows, 1):
            try:
                verify(row)
            except ValueError as exc:
                raise ValueError(f"{path} line {i} failed: {exc}") from exc
        coverage(rows)
        counts = Counter(r.get("kind", family) for r in rows)
        print(" ".join(f"{name}={n}" for name, n in counts.items()))
        if family == "shield":
            print(f"line={sum('r' in r for r in rows)} sites={sum(r['period'] for r in rows)}")
        total += len(rows)
        rejected += mutations["exercise"](family, rows, verify, coverage)
        damaged = {**files, path: body[1:]}
        mutations["reject"](lambda bad: check_sums(bad, manifest), damaged, "file hash")
        rejected += 1

    for bad in (b"", b"{}\n{}\n", b'{"k":1,"k":2}\n', b"{}", b"{}\r\n", b"[]\n"):
        mutations["reject"](decode, bad, "JSONL framing")
        rejected += 1
    print(f"Python passed {total} certificates and rejected {rejected} mutations")
    if args.native:
        runpy.run_path(str(ROOT / "verify_native.py"))["cross_check"](args.native.resolve())


if __name__ == "__main__":
    main()
