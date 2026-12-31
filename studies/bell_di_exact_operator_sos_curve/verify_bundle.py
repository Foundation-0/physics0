"""Check the complete bundle or regenerate its deterministic receipt and seal."""

import argparse
from hashlib import sha256
import json
import os
from pathlib import Path
import stat
import subprocess
import sys
import tempfile


INPUTS = ("README.md", "MANUSCRIPT.md", "verify_bell_sos.py", "independent_oracle.py",
          "mutate_bell_sos.py", "verify_bundle.py", "CERTIFICATES.json")
RECEIPT = "BUNDLE_RECEIPT.json"
MANIFEST = "SHA256SUMS.txt"
GENERATED = (RECEIPT, MANIFEST)


class InvalidBundle(Exception):
    pass


def require(test, message):
    if not test:
        raise InvalidBundle(message)


def root_directory(argument):
    path = Path(argument)
    if not path.is_absolute():
        path = Path.cwd().joinpath(path)
    current = Path(path.anchor)
    for component in path.parts[1:]:
        current = current.parent if component == ".." else current.joinpath(component)
        require(stat.S_ISDIR(os.lstat(current).st_mode), "root components must be real directories")
    return current.resolve()


def inside_root(candidate, root):
    path = Path(candidate)
    if not path.is_absolute():
        path = Path.cwd().joinpath(path)
    if Path(os.path.normpath(path)).is_relative_to(root):
        return True
    try:
        return path.resolve().is_relative_to(root)
    except (OSError, RuntimeError):
        return True


def temporary_location(root):
    for variable in ("TMPDIR", "TEMP", "TMP"):
        configured = os.environ.get(variable)
        if configured:
            require(not inside_root(configured, root), f"{variable} is inside the root")


def read_inventory(root, writing):
    entries = {item.name: item for item in root.iterdir()}
    expected = set(INPUTS + GENERATED)
    require(entries.keys() <= expected, "unlisted entries: " + ", ".join(sorted(entries.keys() - expected)))
    required = set(INPUTS) if writing else expected
    require(required <= entries.keys(), "missing entries: " + ", ".join(sorted(required - entries.keys())))
    payloads = {}
    for name, path in entries.items():
        require(stat.S_ISREG(os.lstat(path).st_mode), f"not a regular file: {name}")
        data = path.read_bytes()
        require(b"\r" not in data, f"carriage return in {name}")
        payloads[name] = data
    return payloads


def manifest_bytes(payloads):
    return "".join(f"{sha256(payloads[name]).hexdigest()}  {name}\n"
                   for name in sorted(INPUTS + (RECEIPT,))).encode("ascii")


def run(root, name, *options):
    flags = ["-I", "-B", "-W", "error", *(["-O"] * sys.flags.optimize)]
    command = [sys.executable, *flags, str(root.joinpath(name)), "--root", str(root)]
    result = subprocess.run([*command, *options], capture_output=True, timeout=900, check=False)
    detail = result.stderr.decode("utf-8", errors="replace").strip()
    require(result.returncode == 0 and not result.stderr, f"{name} exited {result.returncode}: {detail}")
    return result.stdout


def live_receipt(root):
    engines = {"verify_bell_sos.py": "word reduction", "independent_oracle.py": "Laurent matrices"}
    for name, method in engines.items():
        expected = f"PASS {method} | 9 curve witnesses | Hardy constraints\n".encode("ascii")
        require(run(root, name) == expected, f"unexpected verifier result: {name}")
    trials = json.loads(run(root, "mutate_bell_sos.py"))
    require(trials["semantic_pairs"] >= 20 and trials["semantic_singles"] >= 2
            and trials["semantic_mutants"] == 2*trials["semantic_pairs"] + trials["semantic_singles"],
            "semantic mutation coverage")
    require(trials["certificate_mutants"] >= 10
            and trials["certificate_rejections"] == 2*trials["certificate_mutants"], "certificate coverage")
    require(trials["crash_controls"] >= 12
            and trials["crash_classified"] == trials["crash_controls"] - trials["crash_as_kill"]
            and trials["crash_as_kill"] == 0, "crash coverage")
    require(trials["exactness_controls"] >= 40 and trials["guard_controls"] >= 19,
            "control coverage")
    return {"schema": 1, "files": sorted(INPUTS + GENERATED), "manifest_entries": len(INPUTS)+1,
            "operator_identity": "verified", "representations": list(engines.values()),
            "curve_witnesses": 9, "hardy_zero_projectors": 3, "trials": trials}


def write_generated(root, artifacts):
    # Stage on the same filesystem so each publication is an atomic rename.
    with tempfile.TemporaryDirectory(dir=root) as work:
        stage = Path(work)
        for name, data in artifacts.items():
            stage.joinpath(name).write_bytes(data)
        for name in artifacts:
            os.replace(stage.joinpath(name), root.joinpath(name))


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    mode = cli.add_mutually_exclusive_group(required=True)
    mode.add_argument("--write", action="store_true")
    mode.add_argument("--check", action="store_true")
    cli.add_argument("--root", default=Path(__file__).parent)
    args = cli.parse_args()
    if os.name != "posix" or sys.version_info[:2] < (3, 10):
        print("POSIX and Python 3.10 or later are required", file=sys.stderr)
        return 2
    try:
        root = root_directory(args.root)
        temporary_location(root)
        payloads = read_inventory(root, args.write)
        if args.check:
            require(payloads[MANIFEST] == manifest_bytes(payloads), "manifest mismatch")
        receipt = live_receipt(root)
        receipt_bytes = (json.dumps(receipt, sort_keys=True, indent=2) + "\n").encode("ascii")
        final = {**payloads, RECEIPT: receipt_bytes}
        seal = manifest_bytes(final)
        require(read_inventory(root, args.write) == payloads, "bundle changed during verification")
        if args.write:
            write_generated(root, {RECEIPT: receipt_bytes, MANIFEST: seal})
            require(read_inventory(root, False) == {**final, MANIFEST: seal}, "generated files mismatch")
        else:
            require(payloads[RECEIPT] == receipt_bytes, "receipt mismatch")
    except (InvalidBundle, OSError, RuntimeError, ValueError, KeyError, TypeError, subprocess.TimeoutExpired) as issue:
        print(f"BUNDLE REJECT {issue}", file=sys.stderr)
        return 1
    trials = receipt["trials"]
    print("PASS exact Bell SOS | 2 engines | 9 curve witnesses | 3 Hardy zero projectors")
    print(f"PASS {trials['semantic_mutants']} semantic mutations | {trials['certificate_mutants']} certificate edits"
          f" | {trials['crash_controls']} crash controls | {trials['crash_as_kill']} crashes counted as kills")
    print(f"PASS {trials['exactness_controls']} exactness controls | {trials['guard_controls']} guard controls"
          f" | {len(INPUTS)+1} SHA-256 entries")
    return 0


if __name__ == "__main__":
    sys.exit(main())
