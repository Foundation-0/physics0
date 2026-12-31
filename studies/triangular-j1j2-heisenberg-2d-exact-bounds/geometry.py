"""Integer triangular coordinates, isometries and symmetry bases."""

from collections import defaultdict
from itertools import combinations, product
from math import gcd
from functools import cache


def need(ok, msg):
    if not ok:
        raise ValueError(msg)


def move(p, k):
    x, y = p
    if k >= 6:
        x, y = x + y, -y
    for _ in range(k % 6):
        x, y = -y, x + y
    return x, y


def shape(n):
    if n in (7, 13, 19, 18):
        return [
            (x, y)
            for x, y in product(range(-2, 3), repeat=2)
            if int(n == 18) <= x * x + x * y + y * y <= {7: 1, 13: 3, 19: 4, 18: 4}[n]
        ]
    if n == 16:
        return list(product(range(4), repeat=2))
    if n == 15:
        return [(x, y) for x in range(5) for y in range(5 - x)]
    if n == 12:
        return [
            (x, y)
            for x in range(4)
            for y in range(4)
            if 1 <= x + y <= 4 and (x, y) != (0, 3)
        ]
    if n == 17:
        return [p for p in shape(19) if p not in ((-2, 0), (2, 0))]
    raise ValueError("size")


def normalize(w):
    # Matchings, modulo translation.
    a, b = min(p for e in w for p in e)
    return tuple(sorted(tuple(sorted((x - a, y - b) for x, y in e)) for e in w))


@cache
def kind(n, w):
    pts = shape(n)
    return min(normalize([[move(pts[i], k) for i in e] for e in w]) for k in range(12))


@cache
def group(n):
    pts = shape(n)
    need(len(set(pts)) == n, "sites")
    a, b = min(pts)
    out = {}
    for k in range(12):
        ps = [move(p, k) for p in pts]
        x, y = min(ps)
        ps = [(u - x + a, v - y + b) for u, v in ps]
        if sorted(ps) == sorted(pts):
            out[k] = tuple(pts.index(p) for p in ps)
    return out


def perm(w, g):
    return tuple(sorted(tuple(sorted((g[a], g[b]))) for a, b in w))


@cache
def terms(n, deg):
    need(n in (7, 13, 15, 16, 17, 18, 19), "cluster size")
    pairs = list(combinations(range(n), 2))
    words = [(p,) for p in pairs]
    if deg >= 2:
        words.extend((e, f) for e, f in combinations(pairs, 2) if len(set(e + f)) == 4)
    if deg >= 3:
        P = shape(n)

        def dist(i, j):
            x, y = P[i]
            a, b = P[j]
            return (x - a) ** 2 + (y - b) ** 2 + (x - a) * (y - b)

        def match(s):
            if not s:
                yield ()
                return
            for j in range(1, len(s)):
                for w in match(s[1:j] + s[j + 1 :]):
                    yield ((s[0], s[j]),) + w

        for u in combinations(range(n), 6):
            diam = max(dist(i, j) for i, j in combinations(u, 2))
            if diam <= 7 or (deg >= 21 and diam <= 9) or (deg >= 40 and diam <= 13):
                words.extend(
                    w
                    for w in match(u)
                    if diam <= 4
                    or sum(dist(i, j) for i, j in w)
                    <= (deg + 1 if diam <= 7 else deg - 16)
                )
        if deg >= 30:

            def localmatch(s, budget):
                if not s:
                    yield ()
                    return
                for j in range(1, len(s)):
                    b = budget - dist(s[0], s[j])
                    if b >= len(s) // 2 - 1:
                        for w in localmatch(s[1:j] + s[j + 1 :], b):
                            yield ((s[0], s[j]),) + w

            for u in combinations(range(n), 8):
                diam = max(dist(i, j) for i, j in combinations(u, 2))
                if diam <= 9:
                    words.extend(localmatch(u, 8 if diam <= 7 else 6))
    seen = set()
    groups = defaultdict(list)
    for w in words:
        if w not in seen:
            orb = tuple(sorted({perm(w, g) for g in group(n).values()}))
            seen.update(orb)
            groups[kind(n, w)].append(orb)
    return [(k, v) for k, v in sorted(groups.items()) if len(v) > 1 or k in (NN, NNN)]


NN = (((0, 0), (0, 1)),)
NNN = (((0, 0), (1, -2)),)


def add(u, v, a, b):
    z = {t: a * x for t, x in u.items()}
    for t, x in v.items():
        z[t] = z.get(t, 0) + b * x
    h = gcd(*z.values())
    return {i: x // h for i, x in z.items() if x}


def inner(u, v):
    return sum(x * v.get(t, 0) for t, x in u.items())


def states(n, m):
    return sorted(sum(1 << i for i in r) for r in combinations(range(n), m))


def transform(s, p):
    return sum(1 << j for i, j in enumerate(p) if (s >> i) & 1)


def spaces(n, m=None):
    if m is None:
        m = n // 2
    flip = n == 2 * m
    G = group(n)
    rot = 2 in G
    ref = min(k for k in G if k >= 6)
    inv = 3 in G
    need(len(G) == 2 * (1 + inv) * (3 if rot else 1), "group size")
    full = (1 << n) - 1
    blocks = defaultdict(list)
    seen = set()
    for s in states(n, m):
        if s in seen:
            continue
        images = {}
        for k in G:
            t = transform(s, G[k])
            for f in range(1 + flip):
                images[k, f] = full ^ t if f else t
        seen.update(images.values())
        for a, b, c, d in product(
            (1, -1) if inv else (1,),
            (1, -1),
            (1, -1) if flip else (1,),
            (1, -1) if rot else (1,),
        ):
            if d < 0 and b < 0:
                continue
            vs = []
            for t in sorted(set(images.values())):
                v = defaultdict(int)
                for (k, f), u in images.items():
                    # project a column of the orbit representation, via group multiplication below
                    if u == t:
                        h = k
                        e = f
                        break
                for (k, f), u in images.items():
                    # element g maps s to u, h maps s to t. g h^{-1} maps t to u.
                    flipref = (k // 6) ^ (h // 6)
                    i = (k - (-1 if flipref else 1) * h - (ref if flipref else 0)) % 6
                    v[u] += (
                        a ** (i % 2)
                        * b**flipref
                        * c ** (e ^ f)
                        * (1 if d == 1 else (2 if i % 3 == 0 else -1))
                    )
                v = {i: x for i, x in v.items() if x}
                for w in vs:
                    v = add(v, w, inner(w, w), -inner(v, w))
                if v:
                    vs.append(add(v, {}, 1, 0))
                if d == 1 or len(vs) == 2:
                    break
            blocks[a, b, c, d].extend(vs)
    return [(k, v) for k, v in blocks.items() if v]
