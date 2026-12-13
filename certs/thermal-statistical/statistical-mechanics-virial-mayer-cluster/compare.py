"""Cross-check every emitted native integer with the exact Python certificates."""

from fractions import Fraction as Q
import json
from math import comb
from pathlib import Path
import subprocess

ROOT = Path(__file__).resolve().parent


def graph_rows():
    for line in (ROOT / "data" / "graphs.jsonl").read_bytes().splitlines():
        row = json.loads(line)
        if row["n"] >= 4:
            yield row["n"], row["mask"], row["class"]


def points():
    for q in range(1, 128):
        for p in range(q):
            yield p, q, 2 + (comb(q, 2) + p) % 29
    for p, n in [(0, 2), (1, 30), (8192, 31), (16382, 65537), (16383, 2**30)]:
        yield p, 2**14, n


def eos_rows():
    coefficients = {r["n"]: r["cs"] for r in map(
        json.loads, (ROOT / "data" / "eos.jsonl").read_bytes().splitlines())}
    for p, q, n in points():
        x = Q(p, q)
        zc = (1 + x + x**2) / (1 - x)**3
        zv = (1 + 2*x + 3*x**2) / (1 - x)**2
        cs = (1 + x + x**2 - x**3) / (1 - x)**3
        scale = (q - p)**3
        # Use the PY coefficient mixture for the large orders beyond the table.
        coefficient = coefficients.get(n, Q(2*(1 + 3*comb(n, 2)) + 6*n - 8, 3))
        yield p, q, n, 3*scale*cs, scale*(2*zc + zv), coefficient, coefficient


def compare(option, expected):
    output = subprocess.check_output([ROOT / "build" / "virial", option], text=True)
    actual = [tuple(map(int, line.split())) for line in output.splitlines()]
    if len(actual) != len(expected):
        raise ValueError(f"{option} count mismatch")
    for i, (got, want) in enumerate(zip(actual, expected)):
        if got != want:
            raise ValueError(f"{option} row {i} expected {want}, received {got}")
    print(f"{option} matched {len(actual)} native rows")


if __name__ == "__main__":
    compare("--dump", list(graph_rows()))
    compare("--dump-eos", list(eos_rows()))
