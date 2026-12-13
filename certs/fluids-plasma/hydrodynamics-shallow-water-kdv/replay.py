"""Check the saved mathematics without loading any certificate generators."""

import json
import sys
from collections import Counter
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import replay_jets
import replay_water
import replay_waves


def reject(check, case, label):
    try:
        check(case)
    except ValueError:
        return 1
    raise RuntimeError(f"undetected corruption of {label}")


def scalar_rows(name, check, counts):
    rejected = 0
    rows = load(name, counts)
    for row in rows:
        check(row)
        for field, value in row.items():
            if field == "kind":
                continue
            if field in ("entropy", "regime"):
                changed = "invalid"
            else:
                changed = str(Fraction(value) + Fraction(1, 97))
            rejected += reject(check, {**row, field: changed}, field)
    return rejected


def jets():
    rows = load("jets", {"kdv": 5, "mkdv": 5, "lax": 1, "miura": 1})
    replay_jets.check(rows)
    rejected = 0
    for row in rows:
        for field, value in row.items():
            if field in ("kind", "n"):
                continue
            polys = value if field == "pl_minus_lp" else [value]
            for poly in polys:
                if not poly:
                    poly.append(["1", [0]])
                    rejected += reject(replay_jets.check, rows, field)
                    poly.clear()
                for term in poly:
                    saved = term[0]
                    term[0] = str(Fraction(saved) + Fraction(1, 97))
                    rejected += reject(replay_jets.check, rows, field)
                    term[0] = saved
    return rejected


def load(name, counts):
    lines = (ROOT / "data" / f"{name}.jsonl").read_bytes().splitlines()
    rows = [json.loads(line) for line in lines]
    if Counter(row["kind"] for row in rows) != counts or len(set(lines)) != len(rows):
        raise ValueError(f"{name} count or duplicate")
    return rows


def run():
    water = scalar_rows("water", replay_water.check, {
        "characteristic": 105, "jump": 120, "binary32": 2})
    waves = scalar_rows("waves", replay_waves.check, {
        "single": 8, "pair": 28, "shock": 36})
    polynomials = jets()
    print(f"independent replay PASS  rejected water={water} waves={waves} jets={polynomials}")
    return water + waves + polynomials


if __name__ == "__main__":
    run()
