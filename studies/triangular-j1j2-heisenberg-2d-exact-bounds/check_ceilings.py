"""Independent finite quotient upper tests for this specific proof family."""

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from fractions import Fraction as F
from itertools import combinations
from math import comb
from verify_handoff import need, read_json
import triangular as T


def index(p, n):
    x, y = p
    return (x - 4 * y) % 21 if n == 21 else x % 4 + 4 * (y % 4)


def graph(n):
    need(
        all(len({index(p, n) for p in pts}) == 16 for pts in T.FORMS),
        "quotient collision",
    )
    sites = [(i, 0) if n == 21 else (i % 4, i // 4) for i in range(n)]
    edges = []
    for i, (x, y) in enumerate(sites):
        for a, b in sorted(T.NN | T.NNN):
            j = index((x + a, y + b), n)
            edges.append(((1 << i) | (1 << j), int((a, b) in T.NNN)))
    need(
        len(set(m for m, k in edges)) == 6 * n
        and all(m.bit_count() == 2 for m, k in edges),
        "quotient graph",
    )
    return edges


def basis(n, step, parity):
    # Cyclic shift by step and inversion on 21. Translations on 4 x 4.
    seen = set()
    out = []
    for bits in combinations(range(n), n // 2):
        s = sum(1 << i for i in bits)
        if s in seen:
            continue
        if n == 21:
            states = [
                (sum(1 << ((a * i + j) % n) for i in bits), 1 if a == 1 else parity)
                for a in (1, -1)
                for j in range(0, n, step)
            ]
        else:
            states = [
                (sum(1 << index((i % 4 + x, i // 4 + y), n) for i in bits), 1)
                for x, y in T.SITES
            ]
        v = dict(states)
        seen.update(v)
        if all(v[t] == u for t, u in states):
            out.append(v)
    need(len(seen) == comb(n, n // 2), "quotient enumeration")
    return out


def rayleigh(c):
    n, g = c["n"], c["g16"]
    edges = graph(n)
    bs = basis(n, c["step"], c["parity"])
    need(len(c["v"]) == len(bs), "trial vector length")
    v = {s: x * a for x, w in zip(c["v"], bs) for s, a in w.items()}
    norm = sum(t * t for t in v.values())
    need(norm > 0, "null state")
    z = 0
    # Direct expectation on every nonzero computational-basis amplitude.
    for s, t in v.items():
        if t:
            u = 0
            for m, k in edges:
                w = g if k else 16
                u += w * (t if s & m in (0, m) else 2 * v.get(s ^ m, 0) - t)
            z += u * t
    return F(z, 64 * n * norm)


if __name__ == "__main__":
    cases = read_json(Path(__file__).with_name("ceilings.json").read_bytes())
    need(len(cases) == 3, "trial coverage")
    for c, (n, g, b) in zip(
        cases, [(16, 2, -534581942), (16, 3, -538274766), (21, 0, -560995738)]
    ):
        need((c["n"], c["g16"]) == (n, g), "quotient label")
        x = rayleigh(c)
        need(x < F(b, 10**9), "quotient threshold")
        print(
            c["n"],
            "sites g",
            F(c["g16"], 16),
            "trial quotient",
            x,
            "ceiling billionths",
            -((-x.numerator * 10**9) // x.denominator),
        )
