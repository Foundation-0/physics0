"""Run single-fault source mutations in a disposable copy of the project."""

import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent
NATIVE = ["make", "-B", "native"]
CHECK = [sys.executable, "-I", "-O", "-B", "-W", "error", "verify.py"]
GENERATE = [sys.executable, "-I", "-B", "-W", "error", "generate.py", "--write"]


def run(root, command, expected=None):
    result = subprocess.run(command, cwd=root, text=True, stdout=subprocess.PIPE,
                            stderr=subprocess.STDOUT, env={**os.environ, "LC_ALL": "C"})
    if expected is None:
        if result.returncode:
            raise SystemExit(f"control failed {command}\n{result.stdout}")
    elif result.returncode == 0 or expected not in result.stdout:
        raise SystemExit(f"expected rejection containing {expected!r}\n{result.stdout}")
    return result.stdout


def fault(root, name, old, new, expected):
    path = root / name
    original = path.read_text(encoding="utf-8")
    if original.count(old) != 1:
        raise SystemExit(f"mutation site must be unique in {name}: {old!r}")
    path.write_text(original.replace(old, new), encoding="utf-8")
    try:
        if name == "generate.py":
            run(root, GENERATE)
        # An unrelated failure, including a build error, cannot kill a mutant.
        run(root, NATIVE if name.startswith("native/") else CHECK, expected)
    finally:
        path.write_text(original, encoding="utf-8")
        if name == "generate.py":
            run(root, GENERATE)


def main():
    with tempfile.TemporaryDirectory(prefix="multipoles-") as tmp:
        root = Path(tmp)
        for name in ("Makefile", "verify.py", "generate.py"):
            shutil.copyfile(ROOT / name, root / name)
        for name in ("data", "native"):
            shutil.copytree(ROOT / name, root / name)
        run(root, CHECK)
        available = run(root, NATIVE)
        tests = [
            ("generate.py", "5*r[i]*r[j]*r[k]", "4*r[i]*r[j]*r[k]", "Invalid: octupole trace"),
            ("verify.py", "-6 * du * p", "-5 * du * p", "Invalid: polynomial identity"),
            ("verify.py", "k = 2*n + 1", "k = 2*n + 3", "Invalid: exterior Laplacian"),
            ("verify.py", "F(3, 4) / b**4", "F(3, 4) / b**3", "Invalid: integrated Lienard"),
            ("verify.py", "1 + tau*rate", "1 - tau*rate", "Invalid: bulk cancellation"),
            ("native/engine.c", "3 * change[h]", "2 * change[h]", "FAIL range"),
            ("native/engine.c", "delta = q2 - p2", "delta = q2", "FAIL range"),
        ]
        if "PASS avx" in available:
            tests.extend([
                ("native/lanes.h", "SUB(r[i], d[i])", "ADD(r[i], d[i])", "FAIL dispatch mismatch"),
                ("native/lanes.h", "MUL(pp, s)", "MUL(qq, s)", "FAIL dispatch mismatch"),
            ])
        for test in tests:
            fault(root, *test)
        print(f"PASS source_mutations_rejected={len(tests)}")


if __name__ == "__main__":
    main()
