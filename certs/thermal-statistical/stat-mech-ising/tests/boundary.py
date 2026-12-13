"""Check exact arithmetic limits, SHA padding, and nonsimple root rejection."""

import hashlib
import os
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "python"))
from exact import require
from lee import cayley, sturm


def check(test, data=b"", expected=b"", error=None):
    result = subprocess.run([".build/boundary", test], input=data, capture_output=True)
    stderr = b"" if error is None else f"verification failed: {error}\n".encode()
    require((result.returncode, result.stdout, result.stderr)
            == (int(error is not None), expected, stderr), f"{test} failed, {result}")


def main():
    os.chdir(ROOT)
    temp = ROOT / ".build" / "tmp"
    temp.mkdir(parents=True, exist_ok=True)
    os.environ["TMPDIR"] = str(temp)
    subprocess.run([
        "cc", "-std=c11", "-O1", "-Wall", "-Wextra", "-Werror", "-g",
        "-fsanitize=address,undefined", "-fno-omit-frame-pointer",
        "-fno-sanitize-recover=all", "-no-pie", "-Ic", "tests/boundary.c",
        "c/exact.c", "c/sha256.c", "-o", ".build/boundary",
    ], check=True)
    check("valid")
    guards = {
        "add": "addition overflow", "sub": "subtraction overflow",
        "mul": "multiplication overflow", "neg": "subtraction overflow",
        "power": "multiplication overflow", "gcd": "subtraction overflow",
        "den": "zero denominator", "div": "division by zero",
        "length": "SHA-256 message length",
    }
    for case, message in guards.items():
        check(case, error=message)

    sizes = (0, 1, 55, 56, 57, 63, 64, 65, 119, 120, 121, 127, 128, 129)
    vectors = [bytes(range(n)) for n in sizes] + [b"abc", bytes(range(256)) * 17]
    for data in vectors:
        check("sha", data, hashlib.sha256(data).hexdigest().encode() + b"\n")

    repeats = (
        (cayley, [1, 2, 1], "repeated root at infinity"),
        (sturm, [1, 0, -2, 0, 1], "multiple finite Lee-Yang root"),
    )
    for func, poly, message in repeats:
        try:
            func(poly)
        except ValueError as exc:
            require(str(exc) == message, f"unexpected error {exc}")
        else:
            raise ValueError(f"{func.__name__} accepted a repeated root")
    print(f"boundary checks passed | arithmetic 12 | guards {len(guards)} | "
          f"SHA-256 {len(vectors)} | repeated roots {len(repeats)}")


if __name__ == "__main__":
    main()
