"""Integer-only SOS handoff for the 12-site star. No SU(2) machinery needed."""

import json
import sys
from fractions import Fraction
from pathlib import Path
from collections import defaultdict
from math import isqrt, gcd

R = [(1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1)]
C = R + [(x + a, y + b) for (x, y), (a, b) in zip(R, R[1:] + R[:1])]
SIZE = 1 << 12
SCALE = 1 << 48
OUT = Path(__file__).resolve().with_name("lean_handoff_kagome.json")


def need(x, m):
    if not x:
        raise RuntimeError(m)


def bad(x):
    raise RuntimeError("invalid number")


def move(p, h):
    a, b = p
    if h >= 6:
        a, b = a + b, -b
    for _ in range(h % 6):
        a, b = -b, a + b
    return a, b


def canonical(w):
    L = []
    for h in range(12):
        y = [[move(C[j], h) for j in z] for z in w]
        a, b = min(sum(y, []))
        L.append(
            tuple(
                sorted(
                    tuple(sorted((x - 2 * (a // 2), z - 2 * (b // 2)) for x, z in p))
                    for p in y
                )
            )
        )
    return min(L)


def topology(d):
    need(
        [tuple(p) for p in d["sites"]] == C
        and d["scale"] == 120000000
        and d["lower"] > -4781 * d["scale"] // 10000,
        "geometry/claim",
    )
    weights = defaultdict(int)
    for a, w in d["terms"]:
        need(
            type(a) is int and len(w) in (1, 2) and all(len(p) == 2 for p in w), "word"
        )
        need(
            all(type(i) is int and 0 <= i < 12 for p in w for i in p)
            and len(set(sum(w, []))) == 2 * len(w),
            "indices",
        )
        weights[canonical(w)] += a
    need(
        {w: a for w, a in weights.items() if a} == {canonical([[0, 1]]): d["scale"]},
        "orbit cancellation",
    )
    return len(weights)


def action(x, w):
    for a, b in w:
        if (x >> a ^ x >> b) & 1:
            x ^= (1 << a) | (1 << b)
    return x


def vectors(k):
    # Only for generation. Project computational states within short
    # dihedral orbits and integer-orthogonalize the surviving vectors.
    perms = [[C.index(move(p, h)) for p in C] for h in range(12)]

    def maps(x):
        return [sum((x >> j & 1) << a for j, a in enumerate(p)) for p in perms]

    todo = {i for i in range(SIZE) if i.bit_count() == k}
    orbits = []
    while todo:
        s = min(todo)
        o = set(maps(s))
        if k == 6:
            o.update([4095 - x for x in o])
        todo -= o
        orbits.append(sorted(o))
    for flip in (1, -1) if k == 6 else (1,):
        for a in (1, -1):
            for b in (1, -1):
                for t in (1, -1):
                    basis = []
                    for orb in orbits:
                        pos = {x: i for i, x in enumerate(orb)}
                        curr = []
                        for s in orb:
                            v = [0] * len(orb)
                            for h, x in enumerate(maps(s)):
                                c = (
                                    a ** (h % 6)
                                    * b ** (h // 6)
                                    * (1 if t == 1 else 2 if h % 3 == 0 else -1)
                                )
                                v[pos[x]] += c
                                if k == 6:
                                    v[pos[4095 - x]] += c * flip
                            for u in curr:
                                p = sum(x * y for x, y in zip(v, u))
                                q = sum(x * x for x in u)
                                if p:
                                    v = [q * x - p * y for x, y in zip(v, u)]
                            g = gcd(*v)
                            if g:
                                u = [x // g for x in v]
                                curr.append(u)
                                basis.append([[i, x] for i, x in zip(orb, u) if x])
                    if basis:
                        yield basis


def matrix(d, k, blocks):
    # No dependence on the projector construction. Check square, full
    # orthogonal basis and exact absence of all inter-block entries.
    states = [x for x in range(SIZE) if x.bit_count() == k]
    ids = set(states)
    h = defaultdict(list)
    for b, block in enumerate(blocks):
        for i, col in enumerate(block["basis"]):
            need(col and len(dict(col)) == len(col), "column support")
            for x, u in col:
                need(x in ids and type(u) is int and u != 0, "column")
                h[x].append((b, i, u))
    need(sum(len(t["basis"]) for t in blocks) == len(states), "spanning")
    A = {}
    for x in states:
        v = defaultdict(int)
        v[x] -= d["scale"] // 2 + d["lower"]
        for a, w in d["terms"]:
            v[action(x, w)] += a
        A[x] = v
    for b, block in enumerate(blocks):
        M = []
        for i, col in enumerate(block["basis"]):
            z = defaultdict(int)
            a = defaultdict(int)
            for x, u in col:
                for y, v in A[x].items():
                    z[y] += u * v
                for c, j, v in h[x]:
                    a[c, j] += u * v
            need(
                a[b, i] > 0 and all(q == (b, i) or v == 0 for q, v in a.items()),
                "orthogonality",
            )
            row = defaultdict(int)
            for x, u in z.items():
                if u:
                    for c, j, v in h[x]:
                        row[c, j] += u * v
            need(all(c == b or not v for (c, _), v in row.items()), "cross term")
            M.append([row[b, j] for j in range(len(block["basis"]))])
        yield block, M


def factor(M):
    n = len(M)
    A = [[v * SCALE for v in row] for row in M]
    for i in range(n):
        A[i][i] -= 1 << 52
    L = [[] for _ in M]
    for k in range(n):
        l = isqrt(A[k][k])
        need(l > 0, "pivot")
        L[k].append(l)
        for i in range(k + 1, n):
            L[i].append((A[i][k] + l // 2) // l)
        for i in range(k + 1, n):
            for j in range(k + 1, i + 1):
                A[i][j] -= L[i][k] * L[j][k]
    return L


def check(M, L):
    n = len(M)
    need(
        len(L) == n
        and all(len(row) == i + 1 and row[-1] > 0 for i, row in enumerate(L)),
        "factor dimensions",
    )
    for i in range(n):
        r = [
            SCALE * x - sum(a * b for a, b in zip(L[i], L[j]))
            for j, x in enumerate(M[i])
        ]
        need(
            r[i] > sum(abs(x) for j, x in enumerate(r) if j != i),
            "Gram diagonal dominance",
        )


def main():
    write = sys.argv[1:] == ["--generate"]
    if write:
        d = json.loads(Path(".work/star.json").read_bytes())
        d["gram_scale"] = SCALE
        d["sectors"] = [[dict(basis=b) for b in vectors(k)] for k in range(7)]
    else:
        d = json.loads(OUT.read_bytes(), parse_float=bad, parse_constant=bad)
    orbits = topology(d)
    need(len(d["sectors"]) == 7 and d["gram_scale"] == SCALE, "sectors")
    rows = []
    for k, blocks in enumerate(d["sectors"]):
        for block, M in matrix(d, k, blocks):
            if write:
                block["factor"] = factor(M)
            check(M, block["factor"])
            rows.append(len(M))
    if write:
        OUT.write_text(json.dumps(d, separators=(",", ":")) + "\n")
    print("Star sites 12, words", len(d["terms"]), "congruence classes", orbits)
    print(
        "Checked Gram blocks",
        len(rows),
        "largest",
        max(rows),
        "columns",
        sum(rows),
        "other states covered by complement",
        SIZE - sum(rows),
    )
    print("SOS e0 >=", Fraction(d["lower"], d["scale"]))
    print("PASS")


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print("FAIL", str(exc))
        sys.exit(1)
