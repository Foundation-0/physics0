"""Check the target-at-rest equations, invariant bounds and control channels."""

from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
import json
from math import prod
from pathlib import Path
import re


class Invalid(ValueError):
    """A malformed record or a failed certificate."""


def require(ok, message):
    if not ok:
        raise Invalid(message)


@lru_cache(maxsize=4096)
def parse(text):
    require(re.fullmatch(r"-?[0-9]{1,80}(/[1-9][0-9]{0,79})?", text), "bad fraction")
    value = Fraction(text)
    require(str(value) == text, "noncanonical fraction")
    return value


def number(text):
    require(type(text) is str, "expected a rational string")
    return parse(text)


def check_lab(r, a, x):
    # a and x are projectile and target rest energies. The lab invariant
    # increases by 2 x T. The NR relative kinetic energy increases by x T/(a+x).
    q, s0, limit = r["q"], r["rest_s"], r["minimum_s"]
    nr, rel = r["nr"], r["rel"]
    cm, recoil = r["cm_at_gap"], r["recoil_at_gap"]
    gap = -q if q < 0 else 0
    require((a + x) * cm == x * gap and (a + x) * recoil == a * gap, "CM split")
    require(cm + recoil == gap and nr * x == (a + x) * gap, "NR threshold")
    require(r["s_at_gap"] - s0 == 2 * x * gap, "invariant at gap")
    require(r["s_at_nr"] - s0 == 2 * x * nr, "invariant at NR threshold")
    require(r["excess"] == rel - nr, "threshold difference")
    if q < 0:
        require(s0 + 2 * x * rel == limit, "threshold invariant")
        require(2 * x * r["excess"] == q**2, "relativistic correction")
        require(limit - r["s_at_nr"] == q**2, "invariant shortfall")
        require(r["s_at_gap"] < r["s_at_nr"] < limit, "invariant ordering")
        require(rel > nr > gap > cm > 0 and recoil > 0, "kinetic ordering")
        return "endothermic"
    require(nr == rel == 0 and s0 >= limit, "zero-threshold control")
    return "neutral" if s0 == limit else "exothermic"


def check_decay(r, energy, products):
    # Each outgoing energy is bounded below by its rest energy. Their sum
    # cannot exceed the fixed parent energy in the parent rest frame.
    lower = sum(products)
    deficit = r["s_deficit"]
    require(deficit == (lower + energy) * (lower - energy), "invariant factorization")
    require(deficit == r["minimum_s"] - r["rest_s"], "invariant difference")
    if deficit > 0:
        require(energy < lower and r["q"] < 0, "rest energy obstruction")
        return "forbidden"

    # Independently recover the energies from energy and momentum conservation.
    pair = energy - sum(products[2:])
    u, v = products[:2]
    require(pair >= u + v, "insufficient pair energy")
    e1 = (pair + (u**2 - v**2) / pair) / 2
    e2 = pair - e1
    require(e1 >= u and e2 >= v, "negative kinetic energy")
    pc2 = r["pc_squared"]
    require(e1**2 - u**2 == pc2 == e2**2 - v**2, "mass shells")
    require((pc2 == 0) == (r["q"] == 0), "boundary momentum")
    return "open" if pc2 > 0 else "boundary"


def check(row):
    base = {"incoming", "outgoing", "c2", "q", "rest_s", "minimum_s", "status"}
    require(type(row) is dict and base <= row.keys(), "missing fields")
    left, right = row["incoming"], row["outgoing"]
    require(type(left) is list and type(right) is list, "mass vectors")
    shape = len(left), len(right)
    require(shape in {(2, 2), (1, 2), (1, 3)}, "channel arity")
    c2 = number(row["c2"])
    masses = tuple(map(number, left + right))
    require(c2 > 0 and min(masses) > 0, "nonpositive input")
    energies = [m * c2 for m in masses]
    incident, products = energies[:len(left)], energies[len(left):]
    initial, final = sum(incident), sum(products)
    if len(left) == 2:
        fields = {"nr", "rel", "excess", "cm_at_gap", "recoil_at_gap", "s_at_gap", "s_at_nr"}
    else:
        fields = {"s_deficit"}
        if initial >= final:
            fields.add("pc_squared")
    require(row.keys() == base | fields, "wrong certificate fields")
    r = {k: number(v) for k, v in row.items() if k not in {"incoming", "outgoing", "status"}}
    require(final + r["q"] == initial, "mass deficit")
    require(r["rest_s"] == initial**2 and r["minimum_s"] == final**2, "rest invariants")
    if len(left) == 2:
        status = check_lab(r, *incident)
    else:
        status = check_decay(r, initial, products)
    require(row["status"] == status, "channel decision")
    # Normalize away the total outgoing mass to recover the grid axes.
    split = tuple(e / final for e in products)
    return shape, (c2, *masses[:len(left)], (final - initial) / initial, split)


def check_grid(rows):
    # Check complete Cartesian coverage and uniqueness without regenerating rows.
    grids = defaultdict(set)
    for n, row in enumerate(rows, 1):
        try:
            shape, point = check(row)
        except Invalid as exc:
            raise Invalid(f"line {n} failed on {exc}") from exc
        require(point not in grids[shape], "repeated input")
        grids[shape].add(point)
    dimensions = {(2, 2): (3, 3, 3, 5, 3), (1, 2): (3, 3, 5, 2), (1, 3): (3, 3, 5, 2)}
    require(grids.keys() == dimensions.keys(), "missing channel")
    for shape, sizes in dimensions.items():
        axes = [set(axis) for axis in zip(*grids[shape])]
        require(tuple(map(len, axes)) == sizes and len(grids[shape]) == prod(sizes), "grid holes")
        gaps = axes[-2]
        require(min(gaps) < 0 < max(gaps) and 0 in gaps, "missing controls")
        require(any(0 < g < Fraction(1, 10**9) for g in gaps), "missing near-threshold case")
        require(len([g for g in gaps if g > 0]) == 3, "deficit coverage")


def corruptions(row):
    # Perturb every numeric leaf by a valid rational. Change the decision to
    # a different valid label in the same channel family.
    for key, value in row.items():
        if type(value) is list:
            for i, item in enumerate(value):
                altered = value.copy()
                altered[i] = str(number(item) + Fraction(1, 37))
                yield {**row, key: altered}
        elif key == "status":
            labels = ("open", "forbidden") if len(row["incoming"]) == 1 else ("neutral", "endothermic")
            yield {**row, key: labels[value == labels[0]]}
        else:
            yield {**row, key: str(number(value) + Fraction(1, 37))}


def rejected(test, sample):
    try:
        test(sample)
    except Invalid:
        return 1
    raise RuntimeError(f"undetected threshold mutation {sample!r}")


def main():
    path = Path(__file__).resolve().parent / "data" / "threshold.jsonl"
    data = path.read_bytes()
    rows = [json.loads(line) for line in data.splitlines()]
    check_grid(rows)
    canonical = sorted(json.dumps(row, separators=(",", ":"), sort_keys=True) for row in rows)
    require(data == ("\n".join(canonical) + "\n").encode("ascii"), "noncanonical file")
    kills = sum(rejected(check, fault) for row in rows for fault in corruptions(row))
    sample = rows[0]
    for fault in ({"c2": "2/2"}, {"c2": True}, {"outgoing": []}, {"extra": "0"},
                  {"incoming": ["0", "1"]}, {"q": "1/0"}):
        kills += rejected(check, {**sample, **fault})
    kills += rejected(check, {k: v for k, v in sample.items() if k != "q"})
    kills += rejected(check_grid, rows[1:])
    kills += rejected(check_grid, [sample, sample])
    counts = Counter(row["status"] for row in rows)
    print(f"threshold PASS rows={len(rows)} endothermic={counts['endothermic']} "
          f"forbidden={counts['forbidden']} mutations={kills}")


if __name__ == "__main__":
    main()
