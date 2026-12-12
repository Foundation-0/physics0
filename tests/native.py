"""Build the required local executable when running a test directly."""

from functools import lru_cache
import os
from pathlib import Path
import subprocess

ROOT = Path(__file__).resolve().parents[1]


@lru_cache(maxsize=None)
def binary(name):
    if name not in ("flux", "verify", "contrast"):
        raise ValueError("unknown native target")
    target = "build/" + name + ("-san" if os.getenv("SANITIZED") == "1" else "")
    subprocess.run(["make", "-s", "--no-print-directory", target], cwd=ROOT, check=True)
    return ROOT / target
