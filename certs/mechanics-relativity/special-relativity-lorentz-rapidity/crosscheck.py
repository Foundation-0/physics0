"""Compare native decimal output against independent, unbounded arithmetic."""

import json
import math
import subprocess
import sys
from fractions import Fraction as Q
from pathlib import Path

ROOT = Path(__file__).resolve().parent
LIMITS = (1024,) * 17 + (250000,) * 8 + (250000000,) * 16


def records(name):
    path = ROOT / "data" / (name + ".jsonl")
    with path.open(encoding="ascii") as stream:
        for line in stream:
            yield json.loads(line)


def integers(matrix):
    entries = [Q(value) for row in matrix for value in row]
    factor = math.lcm(*(v.denominator for v in entries))
    return factor, tuple(int(v * factor) for v in entries)


def physical():
    boosts = []
    for row in records("boosts"):
        d, a = integers(row["matrix"])
        if max(d, *map(abs, a)) <= 1024:
            boosts.append((d, *a))
    if len(boosts) != 78:
        raise ValueError("scaled boost coverage")
    for i, event in enumerate(records("scattering")):
        for j, frame in enumerate(("cm", "lab")):
            factor, momenta = integers(event[frame])
            index = 2 * i + j
            k = 1000 + index
            p = (17 * k, 3 * k, -4 * k, 12 * k)
            q = (-k, 75000, index, 100 - index)
            inputs = (*boosts[index % len(boosts)], *p, *q, *momenta)
            answer = evaluate(inputs)
            stu = tuple(Q(value) * factor**2 for value in event["stu"])
            if answer[6:9] != stu or answer[5] or answer[9]:
                raise ValueError(f"scaled event {i} failed in {frame}")
            yield inputs


def inner(v, w):
    return 2 * v[0] * w[0] - sum(a * b for a, b in zip(v, w, strict=True))


def evaluate(row):
    d, p, q = row[0], row[17:21], row[21:25]
    ap = tuple(sum(row[1 + 4*i + j] * x for j, x in enumerate(p)) for i in range(4))
    r = [row[i:i+4] for i in range(25, 41, 4)]
    masses = [inner(v, v) for v in r]
    stu = tuple(masses[0] + masses[i] + sign * 2 * inner(r[0], r[i])
                for i, sign in enumerate((1, -1, -1), 1))
    defect = tuple(a + b - c - e for a, b, c, e in zip(*r))
    return (inner(p, q), *ap, inner(ap, ap) - d**2 * inner(p, p), *stu,
            2 * inner(r[0], defect))


def adversarial():
    # Wide signed operands and nonphysical matrices exercise nonzero residuals.
    for i in range(513):
        values = [1 + i % 1024]
        for j, limit in enumerate(LIMITS[1:], 1):
            value = (i * 65537 + j**5 + 31) % (2 * limit + 1) - limit
            if i % 3 == 0:
                value = limit if (i + j*j) % 7 < 4 else -limit
            values.append(value)
        yield tuple(values)


def encode(row):
    return " ".join(map(str, row)) + "\n"


def invalid(sample):
    for index, limit in enumerate(LIMITS):
        for value in (limit + 1, 0 if index == 0 else -limit - 1):
            yield encode(sample[:index] + (value,) + sample[index+1:])
    yield from ("", "\n", "x\n", encode(sample[:-1]), encode((*sample, 1)),
                encode((2**70, *sample[1:])), encode(sample).replace(" ", "\0", 1))


def main(binary):
    command = [binary, "--oracle"]
    rows = list(physical()) + list(adversarial())
    result = subprocess.run(command, input="".join(map(encode, rows)), text=True,
                            capture_output=True, check=True)
    if result.stderr:
        raise ValueError(result.stderr)
    for i, (row, line) in enumerate(zip(rows, result.stdout.splitlines(), strict=True)):
        if tuple(map(int, line.split())) != evaluate(row):
            raise ValueError(f"native mismatch on row {i}")
    bad = list(invalid(rows[0]))
    for i, sample in enumerate(bad):
        result = subprocess.run(command, input=sample, text=True, capture_output=True)
        if (result.returncode != 1 or result.stdout or
                not result.stderr.startswith("verification failed:")):
            raise ValueError(f"invalid input {i} did not fail cleanly: {result.stderr}")
    print(f"Native cross-check PASS ({len(rows)} rows, {len(bad)} invalid streams rejected)")


if __name__ == "__main__":
    main(sys.argv[1])
