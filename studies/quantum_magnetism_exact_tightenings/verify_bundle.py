#!/usr/bin/env python3
"""Verify the exact arithmetic bundle and its sealed file inventory."""

import argparse
import ast
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
import os
from pathlib import Path
import stat
import subprocess
import sys


MANIFEST = "SHA256SUMS.txt"
RECEIPT = "BUNDLE_RECEIPT.json"
PROGRAMS = ("verify_quantum_magnetism.py", "independent_oracle.py", "mutate_quantum_magnetism.py")
FILES = frozenset((*PROGRAMS, "verify_bundle.py", "README.md", "MANUSCRIPT.md",
                   "CERTIFICATES.json", RECEIPT, MANIFEST))
MODES = (("-I", "-B"), ("-I", "-O", "-B"), ("-I", "-B", "-W", "error"))

IMPORTS = {
    "argparse": {"ArgumentParser"}, "ast": set(), "collections": {"Counter", "defaultdict"},
    "concurrent.futures": {"ThreadPoolExecutor"},
    "fractions": {"Fraction"}, "hashlib": {"sha256"}, "itertools": {"combinations", "product"},
    "json": set(), "math": {"isqrt"}, "multiprocessing": {"get_context"}, "operator": {"mul"},
    "os": set(), "pathlib": {"Path"}, "stat": set(), "subprocess": set(), "sys": set(),
    "types": set(),
}
INEXACT = frozenset({
    "float", "complex", "Decimal", "sqrt", "pow", "round", "truediv", "itruediv", "__truediv__",
    "__rtruediv__", "__itruediv__", "__pow__", "__rpow__", "__ipow__", "fmean", "fsum", "hypot",
    "exp", "log", "log10", "log2", "sin", "cos", "tan", "atan", "atan2", "ulp", "nextafter",
    "eval", "__import__", "getattr", "vars", "globals", "locals", "__float__",
    "__getattribute__", "__dict__", "__class__",
})


class BundleRefusal(Exception):
    """The bundle failed an integrity or replay requirement."""


def require(condition, reason):
    if not condition:
        raise BundleRefusal(reason)


def digest(raw):
    return sha256(raw).hexdigest()


def local_root(raw):
    path = Path(raw)
    if not path.is_absolute():
        path = Path.cwd().joinpath(path)
    prefix = Path(path.anchor)
    for name in path.parts[1:]:
        prefix = prefix.joinpath(name)
        mode = os.lstat(prefix).st_mode
        require(not stat.S_ISLNK(mode), "symlinked --root")
        require(stat.S_ISDIR(mode), "--root must be a directory")
    root = path.resolve(strict=True)
    for name in ("TMPDIR", "TEMP", "TMP"):
        value = os.environ.get(name)
        if value:
            temp = Path(value)
            require(temp.is_absolute(), f"{name} must be an absolute path")
            temp = temp.resolve()
            require(temp != root and root not in temp.parents, f"{name} is inside the bundle")
    return root


def inventory(root, write=False):
    entries = {entry.name: entry.lstat() for entry in root.iterdir()}
    require(all(stat.S_ISREG(record.st_mode) for record in entries.values()),
            "bundle contains a directory, symlink or other nonregular entry")
    required = FILES - {RECEIPT, MANIFEST} if write else FILES
    require(required <= entries.keys() <= FILES, "unexpected or missing bundle files")
    return entries


def marks(root):
    entries = inventory(root, write=True)
    return (root.stat().st_mtime_ns,
            {name: (info.st_mtime_ns, info.st_size, digest(root.joinpath(name).read_bytes()))
             for name, info in entries.items()})


def manifest(root):
    return b"".join(f"{digest(root.joinpath(name).read_bytes())}  {name}\n".encode("ascii")
                    for name in sorted(FILES - {MANIFEST}))


def scan_source(filename, source):
    tree = ast.parse(source, filename=filename)
    for node in ast.walk(tree):
        explanation = f"exact arithmetic check at {filename}:{getattr_line(node)}"
        if isinstance(node, ast.Constant):
            require(type(node.value).__name__ not in ("float", "complex"), explanation)
        elif isinstance(node, ast.Assert):
            raise BundleRefusal(f"optimization-sensitive assertion at {filename}:{node.lineno}")
        elif isinstance(node, (ast.BinOp, ast.AugAssign)):
            require(not isinstance(node.op, ast.Div), explanation)
            if isinstance(node.op, ast.Pow):
                exponent = node.right if isinstance(node, ast.BinOp) else node.value
                require(isinstance(exponent, ast.Constant) and type(exponent.value) is int
                        and exponent.value >= 0, explanation)
        elif isinstance(node, ast.Import):
            require(all(alias.name in IMPORTS and alias.name != "math" for alias in node.names),
                    explanation)
        elif isinstance(node, ast.ImportFrom):
            require(node.level == 0 and node.module in IMPORTS
                    and all(alias.name in IMPORTS[node.module] for alias in node.names),
                    explanation)
        elif isinstance(node, ast.Name):
            require(node.id not in INEXACT and (node.id != "exec"
                    or filename == "mutate_quantum_magnetism.py"), explanation)
        elif isinstance(node, ast.Attribute):
            require(node.attr not in INEXACT, explanation)


def getattr_line(node):
    # Operator and context nodes carry no source location.
    return node.lineno if hasattr(node, "lineno") else 0


def scan_selftest():
    forbidden = (
        "value = 1.5\n",
        "value = 1j\n",
        "value = 1 / 2\n",
        "value = 2 ** other\n",
        "assert value\n",
        "value = float(1)\n",
        "value = (1).__float__()\n",
        "value = vars(int)\n",
        "import math\n",
        "from math import sqrt\n",
    )
    for source in forbidden:
        try:
            scan_source("selftest.py", source)
        except BundleRefusal:
            continue
        raise BundleRefusal("exactness scanner accepted a forbidden source")
    scan_source("selftest.py", "value = 1 + 2\n")


def scan_tree(root):
    scripts = sorted(p for p in root.iterdir() if p.suffix == ".py")
    for path in scripts:
        scan_source(path.name, path.read_bytes())
    return len(scripts)


def process(root, program, mode, *args):
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1")
    run = subprocess.run([sys.executable, *mode, program, *args], cwd=root, env=env,
                         stdout=subprocess.PIPE, stderr=subprocess.PIPE, check=False, timeout=240)
    if run.returncode or run.stderr:
        detail = run.stderr.decode("utf-8", errors="replace").strip()
        if not detail:
            detail = run.stdout.decode("utf-8", errors="replace").strip()[-2500:]
        raise BundleRefusal(f"{program} failed under {' '.join(mode)}: {detail}")
    return run.stdout


def replay_mode(root, mode):
    return {program: process(root, program, mode) for program in PROGRAMS}


def replay(root, scripts):
    start = marks(root)
    with ThreadPoolExecutor(max_workers=len(MODES)) as pool:
        runs = [pool.submit(replay_mode, root, mode) for mode in MODES]
        baseline, *other_modes = [run.result() for run in runs]
    for output in other_modes:
        for program in PROGRAMS:
            require(output[program] == baseline[program], f"stdout differs by mode for {program}")
    require(marks(root) == start, "proof replay modified the file inventory or metadata")
    primary, oracle, mutation = (json.loads(baseline[name]) for name in PROGRAMS)
    require(primary["results"] == oracle["results"], "the exact proofs disagree")
    require(primary["checks"] > 0 and oracle["checks"] > 0, "missing live proof checks")
    require(mutation["semantic_mutants"] >= 38 and mutation["certificate_mutants"] >= 14
            and mutation["input_mutants"] >= 3 and mutation["crash_controls"] >= 36
            and mutation["crash_as_kill"] == 0 and not mutation["failures"],
            "mutation suite was incomplete")
    return {
        "python_modes": [" ".join(mode) for mode in MODES],
        "stdout_sha256": {program: digest(baseline[program]) for program in PROGRAMS},
        "checks": {"primary": primary["checks"], "oracle": oracle["checks"]},
        "mutations": {name: mutation[name] for name in
                      ("semantic_mutants", "certificate_mutants", "input_mutants",
                       "crash_controls", "crash_as_kill")},
        "python_files_scanned": scripts,
        "files": sorted(FILES),
    }


def receipt_bytes(data):
    return (json.dumps(data, sort_keys=True, indent=2) + "\n").encode("ascii")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--check", action="store_true", help="verify without writing (default)")
    mode.add_argument("--write", action="store_true", help="recompute and seal the bundle")
    parser.add_argument("--root", default=str(Path(__file__).absolute().parent))
    args = parser.parse_args()
    try:
        root = local_root(args.root)
        inventory(root, write=args.write)
        scan_selftest()
        scripts = scan_tree(root)
        if args.write:
            process(root, PROGRAMS[0], MODES[0], "--write")
        else:
            require(root.joinpath(MANIFEST).read_bytes() == manifest(root), "manifest byte mismatch")
        receipt = receipt_bytes(replay(root, scripts))
        if args.write:
            root.joinpath(RECEIPT).write_bytes(receipt)
            root.joinpath(MANIFEST).write_bytes(manifest(root))
        else:
            require(root.joinpath(RECEIPT).read_bytes() == receipt, "bundle receipt byte mismatch")
        inventory(root)
        print(receipt.decode("ascii"), end="")
    except (BundleRefusal, OSError, ValueError, SyntaxError, subprocess.TimeoutExpired) as error:
        parser.exit(1, f"Bundle refused: {error}\n")


if __name__ == "__main__":
    main()
