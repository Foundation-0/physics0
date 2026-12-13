"""Verify published certificates without importing or running their producer."""

import argparse
import ast
import hashlib
import json
import runpy
from pathlib import Path

ROOT = Path(__file__).resolve().parent
DATA = ("enclosures", "rounding", "transport")


def load_data():
    paths = [ROOT / "data" / (name + ".jsonl") for name in DATA]
    if set(paths) != set((ROOT / "data").iterdir()):
        raise ValueError("unexpected dataset contents")
    manifest = ""
    result = {}
    for name, path in zip(DATA, paths):
        payload = path.read_bytes()
        manifest += f"{hashlib.sha256(payload).hexdigest()}  data/{path.name}\n"
        rows = [json.loads(line) for line in payload.splitlines()]
        normalized = "".join(json.dumps(row, sort_keys=True, separators=(",", ":")) + "\n"
                             for row in rows)
        if payload != normalized.encode("ascii"):
            raise ValueError(f"noncanonical JSON or duplicate keys in {name}")
        result[name] = rows
    if manifest.encode("ascii") != (ROOT / "SHA256SUMS").read_bytes():
        raise ValueError("dataset digest or manifest coverage mismatch")
    return result


def module(name):
    return runpy.run_path(str(ROOT / "certs" / f"{name}.py"))


def report(values):
    print(" ".join(f"{key}={value}" for key, value in values.items()), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--native", type=Path, help="also check the C engine's JSONL output")
    args = parser.parse_args()
    for path in [*ROOT.glob("*.py"), *(ROOT / "certs").glob("*.py")]:
        if any(isinstance(node, ast.Assert) for node in ast.walk(ast.parse(path.read_bytes()))):
            raise ValueError(f"optimisation-sensitive check in {path.name}")

    data = load_data()
    rejected = {}
    for name, rows, extra in (("enclosure", data["enclosures"], []),
                              ("transport", data["transport"], []),
                              ("rounding", data["rounding"], [data["enclosures"][0]])):
        checker = module(name)
        report(checker["verify"](rows, *extra))
        rejected[name] = checker["mutations"](rows)
    report({**{k+"_mutations": v for k, v in rejected.items()},
            "python_mutations_rejected": sum(rejected.values())})
    if args.native:
        report(module("native")["verify"](args.native.resolve()))
    print("Python verification PASS")


if __name__ == "__main__":
    main()
