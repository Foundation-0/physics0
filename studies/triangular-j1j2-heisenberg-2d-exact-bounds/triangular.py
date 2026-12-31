"""Exact D2 × spin reversal blocks, translations and integer Gram test."""

from collections import defaultdict
from itertools import product
from math import comb
from hashlib import sha256
from struct import iter_unpack, unpack_from
from verify_handoff import need

SITES = tuple(product(range(4), repeat=2))
DEN = 64 * 10**9
SHIFT_BITS = 40
L0 = 4
NN = {(1, 0), (0, 1), (1, -1)}
NNN = {(1, 1), (2, -1), (1, -2)}
SIGNS = list(product((1, -1), repeat=3))


def move(p, k):
    x, y = p
    if k >= 6:
        x, y = x + y, -y
    for _ in range(k % 6):
        x, y = -y, x + y
    return x, y


def permutation(a, b):
    def perm(p):
        x, y = p
        if a:
            x, y = y, x
        if b:
            x, y = 3 - x, 3 - y
        return SITES.index((x, y))

    return tuple(map(perm, SITES))


GROUP = [permutation(a, b) for a, b in product(range(2), repeat=2)]
FORMS = [tuple(move(p, k) for p in SITES) for k in range(12)]


def check_geometry():
    need(
        len(set(GROUP)) == 4 and all(sorted(p) == list(range(16)) for p in GROUP),
        "point group",
    )
    need(
        all(
            tuple(p[q[i]] for i in range(16)) == GROUP[a ^ b]
            for a, p in enumerate(GROUP)
            for b, q in enumerate(GROUP)
        ),
        "group law",
    )
    for pts in FORMS:
        (a, b), (c, d) = pts[4], pts[1]
        need(
            abs(a * d - b * c) == 1
            and len(set(pts)) == 16
            and all(
                (a * x + c * y, b * x + d * y) == p for (x, y), p in zip(SITES, pts)
            ),
            "unimodular embedding",
        )
        for a, b in zip(SITES, pts):
            x, y = a
            u, v = b
            need(x * x + x * y + y * y == u * u + u * v + v * v, "metric")
    need(len(set(FORMS)) == 12, "D6")
    need(max(max(p) for p in SITES) < L0, "axial coordinate range")
    dirs = {(s * x, s * y) for x, y in NN | NNN for s in (-1, 1)}
    need(
        len({(x % 4, y % 4) for x, y in dirs} | {(0, 0)}) == 13
        and max(max(map(abs, d)) for d in dirs) <= 2,
        "physical directions",
    )


def orbit(w):
    return sorted(
        {tuple(sorted(tuple(sorted((p[a], p[b]))) for a, b in w)) for p in GROUP}
    )


def unpack_terms(terms):
    E = {}
    for x, indices in terms:
        need(
            0 < abs(x) < DEN
            and len(indices) in (2, 4, 6, 8)
            and len(set(indices)) == len(indices)
            and all(0 <= i < 16 for i in indices),
            "word format",
        )
        w = tuple(zip(indices[::2], indices[1::2]))
        images = orbit(w)
        need(w == images[0] and w not in E, "canonical orbit")
        for r in images:
            E[r] = x
    audit_symmetry(E)
    return E


def audit_symmetry(E):
    need(all(E.get(v) == x for w, x in E.items() for v in orbit(w)), "word symmetry")


def displacement(p, q):
    x, y = p[0] - q[0], p[1] - q[1]
    return max((x, y), (-x, -y))


def translated(pts, w):
    # Canonicalize by translation only. Absolute orientation and pair partition survive.
    a, b = min(pts[i] for pair in w for i in pair)
    return tuple(
        sorted(
            tuple(sorted((pts[i][0] - a, pts[i][1] - b) for i in pair)) for pair in w
        )
    )


def conservation(E, g):
    pairs = defaultdict(int)
    products = defaultdict(int)
    for w, x in E.items():
        if len(w) == 1:
            ((i, j),) = w
            for pts in FORMS:
                pairs[displacement(pts[i], pts[j])] += x
        else:
            for pts in FORMS:
                products[translated(pts, w)] += x
    need(all(pairs[d] == 6 * DEN for d in NN), "J1 drift")
    need(all(pairs[d] == 6 * DEN * g // 16 for d in NNN), "J2 drift")
    need(all(t == 0 for d, t in pairs.items() if d not in NN | NNN), "long-range drift")
    need(all(t == 0 for t in products.values()), "exchange product drift")
    need(
        sum(x for w, x in E.items() if len(w) == 1) == 3 * DEN * (16 + g) // 32,
        "constant shift",
    )
    return [len(pairs) - 6, len(products)]


def action(s, p):
    return sum(1 << j for i, j in enumerate(p) if (s >> i) & 1)


def spaces():
    bs = [[] for k in SIGNS]
    seen = set()
    for s in range(1 << 16):
        if s.bit_count() != 8 or s in seen:
            continue
        states = [action(s, p) for p in GROUP]
        states += [65535 ^ u for u in states]
        seen.update(states)
        for vs, (a, b, c) in zip(bs, SIGNS):
            v = defaultdict(int)
            for u, t in zip(states, [1, b, a, a * b, c, b * c, a * c, a * b * c]):
                v[u] += t
            if v[s]:
                need(all(abs(t) == v[s] for t in v.values()), "stabilizer")
                vs.append({u: t // v[s] for u, t in v.items()})
            else:
                need(not any(v.values()), "forbidden stabilizer")
    return bs


def audit_basis(bs):
    count = 0
    incident = defaultdict(list)
    need(len(bs) == 8, "sector coverage")
    for vs, (a, b, c) in zip(bs, SIGNS):
        seen = set()
        for v in vs:
            need(
                v and next(iter(v.values())) == 1 and seen.isdisjoint(v), "orbit basis"
            )
            seen.update(v)
            touched = {}
            for s, t in v.items():
                need(
                    0 <= s < 65536 and s.bit_count() == 8 and abs(t) == 1, "basis range"
                )
                for i, w in incident[s]:
                    touched[i] = w
                incident[s].append((count, v))
            need(
                all(
                    sum(x * w.get(s, 0) for s, x in v.items()) == 0
                    for w in touched.values()
                ),
                "basis orthogonality",
            )
            for s, t in v.items():
                need(
                    v.get(action(s, GROUP[2])) == a * t
                    and v.get(action(s, GROUP[1])) == b * t
                    and v.get(65535 ^ s) == c * t,
                    "character",
                )
            count += 1
    need(count == len(incident) == comb(16, 8), "basis completeness")


def basis_hash(vs):
    return sha256(repr([sorted(v.items()) for v in vs]).encode("ascii")).hexdigest()


def prepare(E):
    # Each 16-bit lane describes the image of a one-bit computational state
    # under one matching. Disjointness makes the action a bit permutation.
    maps = []
    for w in E:
        p = list(range(16))
        for a, b in w:
            p[a], p[b] = p[b], p[a]
        maps.append(p)
    columns = [
        int.from_bytes(b"".join((1 << k).to_bytes(2, "little") for k in js), "little")
        for js in zip(*maps)
    ]
    return columns, list(E.values())


def images(s, columns, n):
    out = 0
    for i, m in enumerate(columns):
        if s >> i & 1:
            out |= m
    return (u for (u,) in iter_unpack("<H", out.to_bytes(n * 2, "little")))


def matrix(vs, E, g, billionths):
    # Lower triangle of V^T DEN (K - b I) V.
    columns, weights = prepare(E)
    index = [-1] * 65536
    sign = [0] * 65536
    for i, v in enumerate(vs):
        for s, t in v.items():
            index[s] = i
            sign[s] = t
    z = 3 * DEN * (16 + g) // 64 + 64 * billionths
    for i, v in enumerate(vs):
        s = next(iter(v))
        r = [0] * (len(vs) + 1)
        for x, u in zip(weights, images(s, columns, len(weights))):
            r[index[u]] += x * sign[u]
        r[i] -= z
        yield [x * len(v) for x in r[: i + 1]]


BITS = 96
BIAS = 1 << (BITS - 1)
MASK = (1 << BITS) - 1


def pack(row):
    return int.from_bytes(
        b"".join((x + BIAS).to_bytes(12, "little") for x in row), "little"
    ) - bias(len(row))


def bias(n):
    return (((1 << (BITS * n)) - 1) // MASK) * BIAS


def gram(raw, n):
    need(len(raw) == 4 * n * (n + 1), "block length")
    need(1 <= n <= 2048, "block dimension")
    A = [0] * n
    data = iter_unpack("<q", raw)
    least = 1 << 63
    for j in range(n):
        col = [next(data)[0] for _ in range(j + 1)]
        need(col[-1] > 0, "nonpositive pivot")
        need(max(map(abs, col)) < 1 << 41, "factor range")
        least = min(least, col[-1])
        # Reuse a prefix for 32 rows. Extra high digits are discarded only
        # after summation. No truncation of lower digits or products.
        v = 0
        for lo in range(0, j + 1, 32):
            chunk = col[lo : lo + 32]
            v += pack(chunk) << (BITS * lo)
            for i, x in enumerate(chunk, lo):
                if x:
                    A[i] += x * v
    return least, A


def check_factor(raw, n, rows):
    least, A = gram(raw, n)
    off = [0] * n
    diag = []
    roots_ok = divisions_ok = True
    for i, r in enumerate(rows):
        need(i < n and len(r) == i + 1 and max(map(abs, r)) < 1 << 44, "matrix range")
        k = 12 * (i + 1)
        z = ((pack(r) << SHIFT_BITS) - A[i] + bias(i + 1)) & ((1 << (8 * k)) - 1)
        data = z.to_bytes(k, "little")
        # Also check the generator's reverse integer Cholesky recurrence.
        # Column i was computed after subtracting all columns to its right.
        col = unpack_from("<" + str(i + 1) + "q", raw, 4 * i * (i + 1))
        root = col[i]
        for j in range(i):
            rem = int.from_bytes(data[12 * j : 12 * j + 12], "little") - BIAS
            t = abs(rem)
            # Truncation toward zero has a signed remainder of magnitude < root.
            if t >= root or (rem < 0 < col[j]) or (rem > 0 > col[j]):
                divisions_ok = False
            off[i] += t
            off[j] += t
        diag.append(int.from_bytes(data[-12:], "little") - BIAS)
        # Pre-root pivot = root**2 + diag[-1] - 2**52.
        if not 0 <= diag[-1] - (1 << 52) <= 2 * root:
            roots_ok = False
    need(len(diag) == n, "row count")
    m = min(x - y for x, y in zip(diag, off))
    need(m > 0, "Cholesky residual not strictly diagonally dominant")
    need(roots_ok, "integer Cholesky pivot recurrence")
    need(divisions_ok, "integer Cholesky division recurrence")
    return least, m


def batch_setup(bs, E):
    # Each orbit representative is shared by all its surviving characters.
    anchors = {next(iter(v)): [] for v in bs[0]}
    for h, vs in enumerate(bs):
        for i, v in enumerate(vs):
            s = next(iter(v))
            need(s in anchors, "common representative")
            anchors[s].append((h, i, len(v)))
    signs = [
        [
            (
                tuple(s for s, x in v.items() if x > 0),
                tuple(s for s, x in v.items() if x < 0),
            )
            for v in vs
        ]
        for vs in bs
    ]
    return list(anchors.items()), signs, prepare(E)


def batch_rows(cache, lo, hi, g, billionths):
    from array import array

    anchors, signs, (columns, weights) = cache
    z = 3 * DEN * (16 + g) // 64 + 64 * billionths
    out = [array("q") for _ in SIGNS]
    for s, entries in anchors[lo:hi]:
        H = [0] * 65536
        for x, u in zip(weights, images(s, columns, len(weights))):
            H[u] += x
        H[s] -= z
        get = H.__getitem__
        for h, i, m in entries:
            out[h].extend(
                m * (sum(map(get, a)) - sum(map(get, b))) for a, b in signs[h][: i + 1]
            )
    return [r.tobytes() for r in out]


def decode(raw, n):
    vals = memoryview(raw).cast("q")
    need(len(vals) == n * (n + 1) // 2, "batch triangle length")
    for i in range(n):
        yield vals[i * (i + 1) // 2 : (i + 1) * (i + 2) // 2]
