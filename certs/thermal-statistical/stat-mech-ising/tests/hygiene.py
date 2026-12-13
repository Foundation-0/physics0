"""Check manifest coverage, the fixed suite size, and source-level rules."""
import ast
from collections import Counter
from pathlib import Path
import re
import subprocess

C_INEXACT = re.compile(
    r"\b(?:double|float|_Complex)\b|(?<![\w.])(?:\d+\.\d*|\.\d+|\d+[Ee][+-]?\d+"
    r"|0[xX][\da-fA-F.]+[pP][+-]?\d+)"
)


def check_python(path, text):
    for node in ast.walk(ast.parse(text)):
        if isinstance(node, ast.Assert):
            raise ValueError(f"removable check in {path} line {node.lineno}")
        if isinstance(node, ast.Constant) and type(node.value) in (float, complex):
            raise ValueError(f"inexact literal in {path} line {node.lineno}")
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Name):
            if node.func.id in ("float", "complex"):
                raise ValueError(f"inexact conversion in {path} line {node.lineno}")


def main():
    files = subprocess.check_output(["git", "ls-files", "-z"]).decode().split("\0")[:-1]
    listed = [line.split("  ", 1)[1] for line in Path("SHA256SUMS").read_text().splitlines()]
    if listed != sorted(set(files) - {"SHA256SUMS"}):
        raise ValueError("manifest must cover all other tracked files exactly once")
    for name in files:
        path = Path(name)
        text = path.read_text(encoding="utf-8")
        if "/" + "home/" in text:
            raise ValueError(f"machine-specific path in {name}")
        if path.suffix == ".py":
            check_python(path, text)
        if path.suffix in (".c", ".h"):
            code = re.sub(r"/\*.*?\*/|//[^\n]*", " ", text, flags=re.S)
            if C_INEXACT.search(code):
                raise ValueError(f"inexact C token in {path}")

    records = Path("corpus/certificates.txt").read_text().splitlines()
    counts = Counter(line.split()[0] for line in records)
    expected = dict(TM=4, CHAIN=1, RING=14, TORUS=6, KW=7, FK=7, LY=42, DRIVE=5)
    if counts != expected or len(set(records)) != len(records):
        raise ValueError(f"suite coverage changed: {counts}")
    print(f"{len(files)} tracked files | {len(records)} unique records | source checks passed")


if __name__ == "__main__":
    main()
