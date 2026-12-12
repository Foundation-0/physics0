"""Produce the public tables. All paths are relative to this file."""

from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations, combinations_with_replacement
import json
from math import comb, factorial
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))

import graphs
import physics


def lagrange(n):
    """[x^n]P(z(x)) = [z^(n-1)]P'(z)^(1-n) / n."""
    answer = {}
    for k in range(1, n):
        for factors in combinations_with_replacement(range(2, n + 1), k):
            if sum(factors) - k != n - 1:
                continue
            coefficient = Q((-1)**k * comb(n + k - 2, k) * factorial(k), n)
            for j, count in Counter(factors).items():
                coefficient *= Q(j**count, factorial(count))
            answer["*".join(f"b{j}" for j in factors)] = str(coefficient)
    return answer


def virial(rows):
    connected = [0, 1]
    for n in range(2, 6):
        edges = list(combinations(range(n), 2))
        group = [g for g in rows if g["n"] == n]
        counts = Counter(g["class"] for g in group)
        # Choose the component containing vertex zero.
        connected.append((1 << len(edges)) - sum(
            comb(n - 1, k - 1) * connected[k] * 2**comb(n - k, 2)
            for k in range(1, n)
        ))
        trees = Counter()
        stars = Counter()
        contribution = 0
        for g in group:
            if g["class"] == 2:
                stars[str(g["mask"].bit_count())] += 1
            if g["class"] == 1 and g["mask"].bit_count() == n - 1:
                degree = [0] * n
                for i, (a, b) in enumerate(edges):
                    if g["mask"] & (1 << i):
                        degree[a] += 1
                        degree[b] += 1
                trees["".join(map(str, sorted(degree)))] += 1
                contribution += sum(map(int, g["terms"]))
        scale = Q(2**(n - 1), factorial(n))  # each edge has weight 2 b_2
        tree_term = sum(trees.values()) * scale
        yield {
            "n": n, "all": len(group), "connected": counts[1] + counts[2],
            "log_egf": connected[n], "reducible": counts[1], "star": counts[2],
            "stars_by_edges": dict(stars), "virial": lagrange(n),
            "beta_factor": str(Q(1 - n, n)), "reducible_trees": dict(trees),
            "tree_in_cluster": str(tree_term),
            "tree_if_all_connected": str((1 - n) * tree_term),
            "tree_after_inversion": str(contribution * scale),
        }


def files():
    tables = graphs.generate()
    tables["virial"] = list(virial(tables["graphs"]))
    tables.update(physics.generate())
    output = {}
    for name, rows in sorted(tables.items()):
        encoded = "".join(json.dumps(r, sort_keys=True, separators=(",", ":"),
                                     allow_nan=False) + "\n" for r in rows)
        output[f"data/{name}.jsonl"] = encoded.encode("ascii")
    output["SHA256SUMS"] = "".join(
        f"{sha256(body).hexdigest()}  {name}\n" for name, body in output.items()
    ).encode("ascii")
    return output


if __name__ == "__main__":
    if sys.argv[1:] not in ([], ["--write"]):
        raise SystemExit("usage: generate.py [--write]")
    for filename, content in files().items():
        path = ROOT / filename
        if sys.argv[1:]:
            path.parent.mkdir(exist_ok=True)
            path.write_bytes(content)
        elif path.read_bytes() != content:
            raise SystemExit(f"regeneration mismatch in {filename}")
    print("Wrote certificates" if sys.argv[1:] else "Byte-identical regeneration PASS")
