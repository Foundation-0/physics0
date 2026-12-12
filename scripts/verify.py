"""Verify the committed corpus without loading any generator code."""

import argparse
import hashlib
import json
import runpy
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
FAMILIES = ("drift", "flows", "mac")


def decode(raw):
    if not raw or not raw.endswith(b"\n"):
        raise ValueError("empty or unterminated dataset")
    result = []
    for line in raw[:-1].decode("ascii").split("\n"):
        obj = json.loads(line)
        if type(obj) is not dict or line != json.dumps(
                obj, separators=(",", ":"), sort_keys=True, allow_nan=False):
            raise ValueError("expected one canonical object per line")
        result.append(obj)
    return result


def authenticate(files, manifest):
    if sorted(files) != [f"{name}.jsonl" for name in FAMILIES]:
        raise ValueError("unexpected dataset inventory")
    for name in sorted(files):
        digest = hashlib.sha256(files[name]).hexdigest()
        entry = (digest + "  data/" + name + "\n").encode("ascii")
        if not manifest.startswith(entry):
            raise ValueError(f"checksum or manifest mismatch for {name}")
        manifest = manifest[len(entry):]
    if manifest:
        raise ValueError("unexpected manifest entry")


def rejection(label, fn, *args):
    try:
        fn(*args)
    except ValueError:
        return 1
    raise RuntimeError(f"accepted mutation {label}")


def corrupt_serialization(files, manifest):
    changed = dict(files)
    changed["mac.jsonl"] += b" "
    count = rejection("checksum", authenticate, changed, manifest)
    count += rejection("manifest", authenticate, files, manifest * 2)
    changed.pop("flows.jsonl")
    count += rejection("missing file", authenticate, changed, manifest)
    for bad in (b"", b"{}\n\n", b"[]\n", b"{}", b"{}\r\n", b'{"a":0,"a":1}\n',
                b'{"a":NaN}\n', b'{"b":2,"a":3}\n', b'{"a": 1}\n'):
        count += rejection(repr(bad), decode, bad)
    return count


def corrupt_records(validator, rows):
    # Mutate decoded records directly, bypassing all file and checksum checks.
    count = 0
    verify = validator["verify"]
    for label, bad in validator["mutations"](rows):
        if json.dumps(bad, sort_keys=True) == json.dumps(rows, sort_keys=True):
            raise RuntimeError(f"ineffective mutation {label}")
        count += rejection(label, verify, bad)
    if count < 10:
        raise RuntimeError("missing targeted mutations")
    count += rejection("truncated", verify, rows[:-1])
    count += rejection("duplicate", verify, rows[:1] + rows)
    count += rejection("order", verify, rows[1:] + rows[:1])
    count += rejection("extra field", verify, [dict(rows[0], extra=0)] + rows[1:])
    return count


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mutations", action="store_true")
    parser.add_argument("--native", type=Path, help="also compare an independent C batch")
    args = parser.parse_args()
    files = {p.name: p.read_bytes() for p in (ROOT / "data").iterdir()}
    manifest = (ROOT / "SHA256SUMS").read_bytes()
    authenticate(files, manifest)
    count = corrupt_serialization(files, manifest) if args.mutations else 0
    total = 0
    for family in FAMILIES:
        validator = runpy.run_path(str(ROOT / "scripts" / f"verify_{family}.py"))
        rows = decode(files[f"{family}.jsonl"])
        print(f"{family} PASS — {validator['verify'](rows)}")
        total += len(rows)
        if args.mutations:
            count += corrupt_records(validator, rows)
    if args.native:
        bridge = runpy.run_path(str(ROOT / "scripts" / "verify_native.py"))
        count += bridge["check"](args.native.resolve(), args.mutations)
    print(f"PASS {total} records and manifest")
    if args.mutations:
        print(f"PASS {count} rejected Python mutations")


if __name__ == "__main__":
    main()
