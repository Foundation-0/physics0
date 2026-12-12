"""Write the certificate files, or compare a fresh generation byte for byte."""

import argparse
import hashlib
import json
import runpy
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def emit(name, content, check):
    target = ROOT / name
    if check:
        if content != target.read_bytes():
            raise ValueError(f"generation mismatch in {name}")
    else:
        target.write_bytes(content)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="leave all files untouched")
    check = parser.parse_args().check
    if not check:
        (ROOT / "data").mkdir(exist_ok=True)
    sums = []
    for family in ("rounding", "shield", "waves"):
        producer = runpy.run_path(str(ROOT / f"produce_{family}.py"))
        body = "".join(json.dumps(row, sort_keys=True, separators=(",", ":"), allow_nan=False)
                        + "\n" for row in producer["rows"]()).encode("ascii")
        name = f"data/{family}.jsonl"
        emit(name, body, check)
        sums.append(f"{hashlib.sha256(body).hexdigest()}  {name}\n")
    emit("SHA256SUMS", "".join(sums).encode("ascii"), check)
    print("Generation matched" if check else "Wrote datasets and SHA256SUMS")


if __name__ == "__main__":
    main()
