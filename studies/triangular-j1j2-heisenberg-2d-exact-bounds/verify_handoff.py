"""Self-contained seven-spin proof, all 128 states. No SU(2) lemma needed."""

from fractions import Fraction
from pathlib import Path
import json
import sys


def need(ok, why):
    if not ok:
        raise ValueError(why)


def reject(x):
    raise ValueError("noninteger literal")


def unique(items):
    d = dict(items)
    need(len(d) == len(items), "duplicate key")
    return d


def read_json(raw):
    def audit(v):
        if type(v) is dict:
            for x in v.values():
                audit(x)
        elif type(v) is list:
            for x in v:
                audit(x)
        else:
            need(type(v) in (int, str), "integer or string required")

    data = json.loads(
        raw, object_pairs_hook=unique, parse_float=reject, parse_constant=reject
    )
    audit(data)
    return data


SITES = [[0, 0], [1, 0], [0, 1], [-1, 1], [-1, 0], [0, -1], [1, -1]]
SCALE = 100000
# g numerator over 8, rim fraction numerator, energy numerator over SCALE
CLAIMS = [(0, 23607, -63198), (1, 22268, -58300)]


def edges(g, rim):
    bonds = []
    count = {}
    for i in range(6):
        for j, w in [
            (0, SCALE - rim),
            (1 + (i + 1) % 6, rim),
            (1 + (i + 2) % 6, g * (SCALE // 8)),
        ]:
            bonds.append([1 + i, j, w])
            x, y = SITES[1 + i]
            a, b = SITES[j]
            d = max((x - a, y - b), (a - x, b - y))
            count[d] = count.get(d, 0) + w
    need(
        count
        == {
            (1, 0): 2 * SCALE,
            (0, 1): 2 * SCALE,
            (1, -1): 2 * SCALE,
            (1, 1): g * (SCALE // 4),
            (2, -1): g * (SCALE // 4),
            (1, -2): g * (SCALE // 4),
        },
        "seven-site bond sums",
    )
    return bonds


def basis():
    # Simultaneous eigenspaces of the half-turn and a reflection.
    for m in range(8):
        for a in (1, -1):
            for b in (1, -1):
                seen = set()
                vs = []
                for s in range(128):
                    if s.bit_count() != m or s in seen:
                        continue
                    v = {}
                    for h, r, t in [(0, 1, 1), (3, 1, a), (0, -1, b), (3, -1, a * b)]:
                        u = (s & 1) + sum(
                            ((s >> (k + 1)) & 1) << (1 + (h + r * k) % 6)
                            for k in range(6)
                        )
                        v[u] = v.get(u, 0) + t
                    seen.update(v)
                    if v[s]:
                        vs.append({u: x // v[s] for u, x in v.items()})
                if vs:
                    yield [m, a, b], vs


def multiply(v, bonds, shift):
    out = {}
    for s, t in v.items():
        d = -8 * shift
        for a, b, w in bonds:
            mask = (1 << a) | (1 << b)
            if s & mask in (0, mask):
                d += w
            else:
                d -= w
                u = s ^ mask
                out[u] = out.get(u, 0) + 2 * t * w
        out[s] = out.get(s, 0) + d * t
    return out


def dot(v, w):
    return sum(t * w.get(s, 0) for s, t in v.items())


def vec(v):
    return [[s, t] for s, t in sorted(v.items())]


def check(c):
    need(
        set(c) == {"sites", "scale", "cases"}
        and c["sites"] == SITES
        and c["scale"] == SCALE
        and len(c["cases"]) == len(CLAIMS),
        "handoff header",
    )
    bs = list(basis())
    V = [v for k, vs in bs for v in vs]
    need(
        len(V) == 128
        and all(
            dot(v, v) > 0 and all(not dot(v, w) for w in V[:i]) for i, v in enumerate(V)
        ),
        "basis Gram",
    )
    for case, (g, r, bound) in zip(c["cases"], CLAIMS):
        E = edges(g, r)
        need(
            set(case) == {"g8", "rim", "bound", "edges", "blocks"}
            and [case["g8"], case["rim"], case["bound"], case["edges"]]
            == [g, r, bound, E],
            "claim or bonds",
        )
        need(len(case["blocks"]) == len(bs), "block coverage")
        for (key, vs), rec in zip(bs, case["blocks"]):
            need(
                set(rec) == {"sector", "basis", "M", "L", "D"}
                and rec["sector"] == key
                and rec["basis"] == list(map(vec, vs)),
                "basis",
            )
            W = [multiply(v, E, bound) for v in vs]
            need(
                all(
                    not dot(w, u)
                    for w in W
                    for k, other in bs
                    if k != key
                    for u in other
                ),
                "off-sector term",
            )
            M, L, D = [rec[k] for k in ("M", "L", "D")]
            need(
                M == [[dot(v, w) for w in W] for v in vs]
                and len(L) == len(D) == len(vs),
                "matrix",
            )
            for i, row in enumerate(L):
                need(
                    len(row) == i + 1
                    and row[i] > 0
                    and D[i] == row[i] * (L[i - 1][-1] if i else 1),
                    "pivot",
                )
                for j in range(i + 1):
                    need(
                        M[i][j]
                        == M[j][i]
                        == sum(Fraction(row[t] * x, D[t]) for t, x in enumerate(L[j])),
                        "integer LDL identity",
                    )
        print(
            "7 spins",
            len(bs),
            "blocks 128 pivots  g =",
            Fraction(g, 8),
            " lower =",
            Fraction(bound, SCALE),
        )
    print("PASS all magnetizations, L >= 4")


if __name__ == "__main__":
    need(len(sys.argv) <= 2, "usage: verify_handoff.py [path]")
    check(
        read_json(
            (
                Path(sys.argv[1])
                if len(sys.argv) == 2
                else Path(__file__).with_name("lean_handoff.json")
            ).read_bytes()
        )
    )
