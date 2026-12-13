"""Serialize the three independent witness families and their SHA-256 manifest."""

import argparse
import hashlib
import json
import runpy
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def products():
    sums = []
    for name in ("drift", "flows", "mac"):
        source = ROOT / "scripts" / f"generate_{name}.py"
        records = runpy.run_path(str(source))["rows"]()
        lines = (json.dumps(row, sort_keys=True, separators=(",", ":"), allow_nan=False)
                 for row in records)
        content = "".join(line + "\n" for line in lines).encode("ascii")
        path = f"data/{name}.jsonl"
        sums.append(f"{hashlib.sha256(content).hexdigest()}  {path}\n")
        yield ROOT / path, content
    yield ROOT / "SHA256SUMS", "".join(sums).encode("ascii")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="replace the generated files")
    args = parser.parse_args()
    for path, expected in products():
        if args.write:
            path.parent.mkdir(exist_ok=True)
            path.write_bytes(expected)
        elif path.read_bytes() != expected:
            raise SystemExit(f"regeneration mismatch in {path.name}")
    print("dataset written" if args.write else "byte-for-byte regeneration PASS")


if __name__ == "__main__":
    main()
