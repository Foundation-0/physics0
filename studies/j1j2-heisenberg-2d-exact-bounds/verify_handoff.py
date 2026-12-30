"""D4 or D2 orbit decompositions on a square, a diamond and a small rectangle."""

from collections import defaultdict
from math import comb
from itertools import product


def need(x, s):
    if not x:
        raise RuntimeError(s)


def geom(n):
    w, h = 4, 2 if n == 8 else 4
    sites = [
        (x, y)
        for x in range(w)
        for y in range(h)
        if n != 12 or (x in (1, 2) or y in (1, 2))
    ]
    G = []
    for a, b, c in product(range(2), range(2), range(1 + (h == w))):
        g = []
        for x, y in sites:
            if c:
                x, y = y, x
            g.append(sites.index((w - 1 - x if a else x, h - 1 - y if b else y)))
        G.append(g)
    groups = defaultdict(set)
    for i, (x, y) in enumerate(sites):
        for j, (u, v) in enumerate(sites[:i]):
            typ = tuple(sorted((abs(x - u), abs(y - v)), reverse=True))
            groups[typ].add(tuple(sorted({tuple(sorted((g[i], g[j]))) for g in G})))
    pairs = [(k, r) for k, v in sorted(groups.items()) for r in sorted(v)]
    need(sum(len(r) for k, r in pairs) == n * (n - 1) // 2, "pair coverage")
    return sites, G, pairs


def spaces(n, weight=None):
    # commuting pair of reflections and spin reversal, followed by axis exchange
    sites, G, pairs = geom(n)
    if weight is None:
        weight = n // 2
    full = (1 << n) - 1
    S = [s for s in range(1 << n) if s.bit_count() == weight]

    def perm(g, s):
        return sum(1 << g[j] for j in range(n) if s >> j & 1)

    maps = [[perm(g, s) for s in S] for g in G]
    for a, b, c in product((1, -1), repeat=3):
        if weight != n // 2 and c < 0:
            continue
        if n != 8 and a < b:
            continue
        for d in (1, -1) if n != 8 and a == b else (1,):
            seen = set()
            base = []
            for i, s in enumerate(S):
                if s in seen:
                    continue
                v = defaultdict(int)
                for m, g in enumerate(maps):
                    x, y, z = (
                        (m // 4, m // 2 % 2, m % 2) if n != 8 else (m // 2, m % 2, 0)
                    )
                    if a != b and z:
                        continue
                    t = g[i]
                    u = a**x * b**y * d**z
                    v[t] += u
                    if weight == n // 2:
                        v[full ^ t] += u * c
                seen.update(v)
                if v[s]:
                    need(all(abs(t) == v[s] for t in v.values()), "stabilizer")
                    base.append({t: q // v[s] for t, q in v.items()})
                else:
                    need(not any(v.values()), "stabilizer sign")
            if base:
                yield (a, b, c, d), base


def element(v, edges, index, r):
    # column in an unnormalized character basis for 4 H
    s = next(iter(v))
    row = defaultdict(int)
    d = 0
    for (a, b), x in edges:
        m = (1 << a) | (1 << b)
        if s & m in (0, m):
            d += x
        else:
            d -= x
            k = index.get(s ^ m)
            if k is not None:
                row[k[0]] += 2 * x * k[1]
    row[r] += d
    return {j: t * len(v) for j, t in row.items() if t}


def cluster_edges(n, coeff, den, s):
    # coeff has one entry per D4 (D2) orbit, giving half its total exchange.
    sites, group, pairs = geom(n)
    need(len(coeff) == len(pairs) and den > 0 and 0 <= s <= den, "local data")
    edges = []
    for (typ, r), v in zip(pairs, coeff):
        need((8 * v) % len(r) == 0, "weight denominator")
        edges.extend((e, 8 * v // len(r)) for e in r)
    # Orient a displacement modulo simultaneous negation. Average the two placements.
    counts = defaultdict(int)
    for (i, j), x in edges:
        a, b = sites[i]
        c, d = sites[j]
        for u, v in [(a - c, b - d), (d - b, a - c)]:
            if u < 0 or (not u and v < 0):
                u, v = -u, -v
            counts[u, v] += x
    t = 4 * s + (0 if n == 8 else 8 * den // 10)
    need(n == 8 or den % 10 == 0, "endpoint scale")
    expect = {(1, 0): 8 * s, (0, 1): 8 * s, (1, 1): t, (1, -1): t}
    need({k: v for k, v in counts.items() if v} == expect, "translation sums")
    need(n != 8 or s == den, "handoff weight")
    E = dict(edges)
    for g in group:
        for (i, j), v in edges:
            need(E[tuple(sorted((g[i], g[j])))] == v, "coupling symmetry")
    return edges


def block(vs, edges, shift):
    ix = {s: (i, t) for i, v in enumerate(vs) for s, t in v.items()}
    need(len(ix) == sum(map(len, vs)), "orbit disjointness")
    rows = [element(v, edges, ix, i) for i, v in enumerate(vs)]
    for i, (r, v) in enumerate(zip(rows, vs)):
        need(all(rows[j].get(i, 0) == x for j, x in r.items()), "block symmetry")
        r[i] = r.get(i, 0) - 16 * shift * len(v)
    return rows


from fractions import Fraction as F
from pathlib import Path
import json
import sys


def reject(s):
    raise RuntimeError("non-integer JSON number")


def pairs_unique(kv):
    d = dict(kv)
    need(len(kv) == len(d), "duplicate key")
    return d


def types(v):
    if type(v) is dict:
        for x in v.values():
            types(x)
    elif type(v) is list:
        for x in v:
            types(x)
    else:
        need(type(v) in (int, str), "integer or text required")


def read_json(raw):
    v = json.loads(
        raw, parse_float=reject, parse_constant=reject, object_pairs_hook=pairs_unique
    )
    types(v)
    return v


def vec(v):
    return [[s, x] for s, x in sorted(v.items())]


def audit_basis(n, weight, blocks):
    # Complete all symmetry partners. Test the Gram matrix on disjoint orbits.
    sites = geom(n)[0]
    where = defaultdict(list)
    for (a, b, c, d), vs in blocks:
        for v in vs:
            where[tuple(sorted(v))].append(v)
            if n != 8 and a != b:

                def rot(s):
                    return sum(
                        1 << sites.index((y, x))
                        for j, (x, y) in enumerate(sites)
                        if s >> j & 1
                    )

                w = {rot(s): x for s, x in v.items()}
                where[tuple(sorted(w))].append(w)
    # Some D4 vectors cross distinct D2 orbits. Test all intersecting pairs explicitly.
    incident = defaultdict(list)
    cnt = 0
    for key, vs in where.items():
        for v in vs:
            hit = {}
            for s in v:
                need(0 <= s < 1 << n and s.bit_count() == weight, "basis sector")
                for i, u in incident[s]:
                    hit[i] = u
                incident[s].append((cnt, v))
            need(
                all(
                    sum(x * u.get(s, 0) for s, x in v.items()) == 0
                    for u in hit.values()
                ),
                "basis orthogonality",
            )
            need(sum(x * x for x in v.values()) == len(v) > 0, "basis norm")
            cnt += 1
    need(cnt == len(incident) == comb(n, weight), "basis dimension")


def check_handoff(c):
    need(
        set(c) == set("n coeff den s shift sites edges blocks".split()),
        "handoff schema",
    )
    need(
        [c["n"], c["s"], c["den"], c["shift"]] == [8, 2000, 2000, -1260],
        "handoff claim",
    )
    need(c["sites"] == list(map(list, geom(8)[0])), "handoff sites")
    edges = cluster_edges(8, c["coeff"], 2000, 2000)
    need(c["edges"] == [[i, j, w] for (i, j), w in edges], "handoff bonds")
    count = ptr = 0
    for weight in range(9):
        bs = list(spaces(8, weight))
        audit_basis(8, weight, bs)
        for sig, vs in bs:
            b = c["blocks"][ptr]
            ptr += 1
            need(
                set(b) == set("sector basis M L D".split())
                and b["sector"] == [weight, *sig],
                "handoff label",
            )
            need(b["basis"] == list(map(vec, vs)), "handoff basis")
            rows = block(vs, edges, c["shift"])
            n = len(rows)
            M, L, D = [b[k] for k in ("M", "L", "D")]
            need(M == [[r.get(j, 0) for j in range(n)] for r in rows], "handoff matrix")
            need(len(L) == len(D) == n, "handoff block size")
            for i, r in enumerate(L):
                need(
                    len(r) == i + 1
                    and r[i] > 0
                    and D[i] == r[i] * (L[i - 1][-1] if i else 1),
                    "handoff pivot",
                )
                for j in range(i + 1):
                    need(
                        sum(F(r[t] * x, D[t]) for t, x in enumerate(L[j])) == M[i][j],
                        "handoff LDL",
                    )
            count += n
    need(ptr == len(c["blocks"]) and count == 256, "handoff completeness")
    return ptr, count


if __name__ == "__main__":
    need(len(sys.argv) <= 2, "usage: verify_handoff.py [certificate.json]")
    path = (
        Path(sys.argv[1])
        if len(sys.argv) == 2
        else Path(__file__).with_name("lean_handoff.json")
    )
    b, p = check_handoff(read_json(path.read_bytes()))
    print("8 spins", b, "blocks", p, "positive integer pivots, all magnetizations")
    print("PASS  g=1/2  e >= -63/100  L >= 4")
