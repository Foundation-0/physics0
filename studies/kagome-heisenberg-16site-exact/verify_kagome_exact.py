"""Deterministic integer verification, with the analytic proof in the report.
Run python3 -I -B verify_kagome_exact.py [certificate-directory].
All certificate files are data. No solver, BLAS, or floating-point error model.
"""

import sys
import json
import hashlib
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
from functools import lru_cache
from multiprocessing import get_context
from operator import mul
from tempfile import TemporaryDirectory

# Radix for packed signed rows. See report for lane bounds.
W = 128
P, VP, GP, EP = 48, 45, 40, 66
Q, VU, GU, EU = 1 << P, 1 << VP, 1 << GP, 1 << EP
HALF = 1 << (W - 1)
MASK = (1 << W) - 1
N = 16
PAIRS = (0, 2, 4, 6, 8, 10, 14)
STEPS = ((1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1))
C0 = [
    (4, -3),
    (3, -1),
    (3, -3),
    (2, -1),
    (2, -3),
    (1, -1),
    (1, -3),
    (0, -1),
    (5, -4),
    (3, 0),
    (5, -3),
    (4, -1),
    (1, -2),
    (3, -2),
    (3, -4),
    (1, 0),
]
REG = [[i for i in range(N) if i not in drop] for drop in ((9, 11), (6, 7, 12))]
DEN = 10**9


def need(ok, reason):
    if not ok:
        raise RuntimeError(reason)


def reject(x):
    raise RuntimeError("forbidden JSON number")


def unique(pairs):
    obj = dict(pairs)
    need(len(obj) == len(pairs), "duplicate key")
    return obj


def types(x):
    if type(x) is list:
        for z in x:
            types(z)
    elif type(x) is dict:
        for z in x.values():
            types(z)
    else:
        need(type(x) in (str, int), "noninteger or unsupported type")


def transform(p, k):
    u, v = p
    if k >= 6:
        u, v = u + v, -v
    for _ in range(k % 6):
        u, v = -v, u + v
    return u, v


def isometry(A, B):
    need(len(set(A)) == len(A) == len(B) == len(set(B)), "isometry domain")
    for k in range(12):
        R = [transform(x, k) for x in A]
        a, b = B[0][0] - R[0][0], B[0][1] - R[0][1]
        if a % 2 == b % 2 == 0 and [(x + a, y + b) for x, y in R] == B:
            return
    raise RuntimeError("not a lattice isometry")


def word(order):
    cur = list(range(len(order)))
    moves = []
    for t, i in enumerate(order):
        j = cur.index(i)
        while j > t:
            cur[j - 1], cur[j] = cur[j], cur[j - 1]
            moves.append(j - 1)
            j -= 1
    need(cur == order, "permutation")
    return moves


def geom(c):
    sites = [tuple(p) for p in c["sites"]]
    need(
        sites == C0 and len(set(sites)) == N and all(u % 2 or v % 2 for u, v in sites),
        "cluster sites",
    )
    # Nearest-neighbour graph on the three residue classes, one bond orbit.
    unit = [(0, 1), (1, 0), (1, 1)]
    for x, y in unit:
        nb = [(x + i, y + j) for i, j in STEPS if (x + i) % 2 or (y + j) % 2]
        need(len(nb) == 4, "degree")
        for p in nb:
            edge_orbit((x, y), p)
    (a, b) = sites[-1]
    other = [(2 * a - x, 2 * b - y) for x, y in sites[:-1]]
    isometry(sites, other + [sites[-1]])
    need(not set(other) & set(sites), "weak monotonicity disjointness")
    need(c["cut"] == 15 and c["half_turn"] == [2 * a, 2 * b], "entropy cut")
    for v in zip(*(sites + other)):
        need(max(v) - min(v) < 12, "torus injectivity for L >= 6")
    mir = list(range(N))
    for i in PAIRS:
        mir[i], mir[i + 1] = i + 1, i
    need(c["mirror"] == mir, "mirror pairs")
    isometry(sites, [sites[i] for i in mir])
    edges = [
        [i, j]
        for i, (x, y) in enumerate(sites)
        for j, (u, v) in enumerate(sites)
        if i < j and (u - x, v - y) in STEPS
    ]
    need(len(edges) == 24 and c["bonds"] == edges, "bond topology")
    weights = [F(a, b) for a, b in c["weights"]]
    need(len(weights) == 24 and sum(weights) == 2, "bond weight sum")
    need(all(t == F(1, 12) for t in weights), "bond weights")
    mapped = []
    for i, j in edges:
        if i not in REG[0] or j not in REG[0]:
            i, j = mir[i], mir[j]
        mapped.append((REG[0].index(i), REG[0].index(j)))
    need(len(c["overlaps"]) == 2, "overlap count")
    moves = []
    for (p, q), R in zip(c["overlaps"], REG):
        need(p == R and sorted(q) == R, "overlap support")
        isometry([sites[i] for i in p], [sites[i] for i in q])
        h = [p.index(i) for i in q]
        need(all(h[h[i]] == i for i in h), "overlap involution")
        w = word(h)
        need(len(w) <= 64, "overlap length")
        moves.append(w)
    return mapped, moves


def edge_orbit(a, b):
    for k in range(12):
        A = transform(a, k)
        B = transform(b, k)
        for (x, y), (u, v) in ((A, B), (B, A)):
            if x % 2 == 0 and y % 2 and (u - x, v - y) == (1, 0):
                return
    raise RuntimeError("bond orbit")


@lru_cache(None)
def paths(n):
    s = {0: [(0,)]}
    for _ in range(n):
        t = {}
        for j in sorted(s):
            for r in (j - 1, j + 1):
                if r >= 0:
                    t.setdefault(r, []).extend(p + (r,) for p in s[j])
        s = t
    need(sum((j + 1) * len(v) for j, v in s.items()) == 1 << n, "SU(2) dimensions")
    return s


def groups(S):
    idx = [[], []]
    for i, p in enumerate(paths(N)[S]):
        k = sum(p[j + 2] == p[j] < p[j + 1] for j in PAIRS)
        idx[k % 2].append(i)
    return [v for v in idx if v]


def name(side, s, k=0):
    return f"{side}{s}_{k}"


def records():
    d = {}
    for j, r in enumerate(REG):
        for s, p in paths(len(r)).items():
            d[name("X", s, j)] = len(p)
    for s, p in paths(15).items():
        d[name("B", s)] = len(p)
    for s in paths(16):
        for k, v in enumerate(groups(s)):
            d[name("C", s, k)] = len(v)
    return d


def audit(root):
    c = json.loads(
        (root / "meta.json").read_bytes(),
        parse_float=reject,
        parse_constant=reject,
        object_pairs_hook=unique,
    )
    types(c)
    need(
        set(c)
        == set(
            "sites cut half_turn mirror bonds weights overlaps beta24 shift claim records".split()
        ),
        "metadata keys",
    )
    edges, moves = geom(c)
    beta = F(24 * c["beta24"], Q)
    need(23 < beta < 24 and -11 * Q < c["shift"] < -10 * Q, "beta or shift")
    bound = F(c["shift"] - (1 << (P - 20)), Q) / beta
    need(
        c["claim"] == [bound.numerator * DEN // bound.denominator, DEN],
        "claim rounding",
    )
    claim = F(*c["claim"])
    need(
        F(-446080, 10**6) < claim <= bound < F(-4391, 10000) < F(-4332, 10000),
        "energy range",
    )
    dims = records()
    need(set(c["records"]) == set(dims), "missing or extra symmetry block")
    for key, n in dims.items():
        d, h = c["records"][key]
        need(d == n, "block size")
        raw = (root / (key + ".bin")).read_bytes()
        need(
            len(raw) == (4 * n * (n + 1) if key[0] == "X" else 8 * n + 6 * n * n),
            "file length " + key,
        )
        need(hashlib.sha256(raw).hexdigest() == h, "block digest " + key)
    return c, edges, moves


# Exact signed radix arithmetic. A packed row is the integer sum of x_j 2^(128 j).
@lru_cache(128)
def rep(n):
    return ((1 << (W * n)) - 1) // MASK


def pack(v):
    return int.from_bytes(
        b"".join((x + HALF).to_bytes(16, "little") for x in v), "little"
    ) - (rep(len(v)) << 127)


def unpack(x, n):
    b = (x + (rep(n) << 127)).to_bytes(n * 16, "little")
    read = int.from_bytes
    return [read(b[i : i + 16], "little") - HALF for i in range(0, n * 16, 16)]


def sqrt_sum(A):
    z = sum(x * x for row in A for x in row)
    return isqrt(z) + 1


def shifter(n, q):
    a = rep(n)
    bias = a << 127
    m = a * ((1 << (128 - q)) - 1)
    off = a << (127 - q)
    return lambda x: (((x + bias) >> q) & m) - off


def transpose(A):
    # Transpose the biased fields by swapping each row-index bit with
    # the corresponding column-index bit. Zero padding is discarded.
    n = len(A)
    b = rep(n) << 127
    R = [x + b for x in A]
    size = 1 << (n - 1).bit_length()
    R.extend([0] * (size - n))
    d = 1
    while d < n:
        h = W * d
        m = ((1 << (W * (2 * d * ((n + 2 * d - 1) // (2 * d))))) - 1) // ((1 << h) + 1)
        for start in range(0, size, 2 * d):
            for i in range(start, start + d):
                j = i + d
                t = ((R[i] >> h) ^ R[j]) & m
                R[i] ^= t << h
                R[j] ^= t
        d *= 2
    return [x - b for x in R[:n]]


def complete(rows):
    # Add transpose excluding diagonal. Input rows carry just columns 0..i.
    off = [
        ((x + (1 << (W * i - 1))) & ((1 << (W * i)) - 1)) - (1 << (W * i - 1))
        if i
        else 0
        for i, x in enumerate(rows)
    ]
    return [x + y for x, y in zip(rows, transpose(off))]


def encode(A, n):
    b = rep(n) << 127
    return b"".join((x + b).to_bytes(16 * n, "little") for x in A)


def dump(fn, A):
    n = len(A)
    with (work / fn).open("wb") as f:
        for i in range(0, n, 128):
            f.write(encode(A[i : i + 128], n))


def read(fn, n):
    b = rep(n) << 127
    with (work / fn).open("rb") as f:
        R = [int.from_bytes(f.read(16 * n), "little") - b for _ in range(n)]
        need(f.tell() == 16 * n * n and not f.read(1), "temporary dimensions")
        return R


def apply(A, ps, moves, bits=P):
    # (i,sign) is a singlet/triplet rotation (+1) or its transpose (-1).
    ix = {p: i for i, p in enumerate(ps)}
    q = 1 << bits
    down = shifter(len(ps), bits)
    cache = {}
    for op in moves:
        j, t = (op, 0) if type(op) is int else op
        if op not in cache:
            rows = []
            for i, p in enumerate(ps):
                if p[j + 2] != p[j] or p[j + 1] < p[j]:
                    continue
                d = p[j] + 1
                if d == 1:
                    if t == 0:
                        rows.append((i, -1, 0, 0, 0, 0))
                    continue
                k = ix[p[: j + 1] + (p[j] - 1,) + p[j + 2 :]]
                if t:
                    a = isqrt((d + 1) * q * q // (2 * d))
                    b = isqrt((d - 1) * q * q // (2 * d))
                    rows.append((i, k, a, -t * b, t * b, a))
                else:
                    a = q // d
                    b = isqrt((d * d - 1) * q * q) // d
                    rows.append((i, k, -a, b, b, a))
            cache[op] = rows
        for i, k, a, b, c, d in cache[op]:
            if k < 0:
                A[i] = -A[i]
            else:
                x, y = A[i], A[k]
                A[i] = down(a * x + b * y)
                A[k] = down(c * x + d * y)
    return A


def both(A, ps, moves, bits=P):
    return apply(transpose(apply(A, ps, moves, bits)), ps, moves, bits)


def slices(S, k):
    cur = 0
    ps = paths(16)[S]
    while cur < len(ps):
        r = ps[cur][k]
        sub = paths(k)[r]
        end = cur + len(sub)
        need(
            [p[: k + 1] for p in ps[cur:end]] == sub and ps[cur][k:] == ps[end - 1][k:],
            "prefix and suffix",
        )
        yield r, cur, end
        cur = end


def embed(S, k, j=0):
    rows = []
    cache = {}
    for r, a, b in slices(S, k):
        if r not in cache:
            cache[r] = read(name("Y" if k < 15 else "L", r, j), b - a)
        rows.extend(x << (W * a) for x in cache[r])
    return rows


def overlap(job):
    j, r = job
    R = REG[j]
    ps = paths(len(R))[r]
    n = len(ps)
    raw = (root / (name("X", r, j) + ".bin")).read_bytes()
    vals = memoryview(raw).cast("q")
    A = [[0] * n for _ in ps]
    for i in range(n):
        for k in range(i + 1):
            A[i][k] = A[k][i] = vals[i * (i + 1) // 2 + k]
    need(sqrt_sum(A) < 256 * Q, "overlap norm")
    X = [pack(v) for v in A]
    del A
    Z = both(X.copy(), ps, moves[j])
    Y = [x - z for x, z in zip(X, Z)]
    if j == 0:
        # -beta/24 times each transposition, plus beta/2 I.
        for a, b in edges:
            a, b = sorted((a, b))
            seq = list(range(a, b - 1)) + [b - 1] + list(range(b - 2, a - 1, -1))
            need(len(seq) <= 25, "transposition length")
            T = apply([Q << (W * i) for i in range(n)], ps, seq)
            down = shifter(n, P)
            Y = [x - down(t * meta["beta24"]) for x, t in zip(Y, T)]
        Y = [x + ((12 * meta["beta24"]) << (W * i)) for i, x in enumerate(Y)]
    dump(name("Y", r, j), Y)
    return job


def build(S):
    ps = paths(16)[S]
    n = len(ps)
    A = both(embed(S, 15), ps, [(14, 1)])
    for j, R in enumerate(REG):
        order = R + [i for i in range(N) if i not in R]
        ops = word(order)[::-1] + [(i, 1) for i in PAIRS]
        need(len(ops) <= 24, "placement length")
        M = both(embed(S, len(R), j), ps, ops)
        A = [x + y for x, y in zip(A, M)]
        del M
    for k, ids in enumerate(groups(S)):
        # The mirror average keeps only the two equal-parity submatrices.
        B = []
        for i in ids:
            v = unpack(A[i], n)
            B.append(pack([v[j] + (meta["shift"] if i == j else 0) for j in ids]))
        dump(name("H", S, k), B)
    return S


def scalar(g):
    # Alternating series at g/(256 GU), then eight outward squarings.
    need(-64 * GU <= g <= 0, "spectrum range")
    unit = 1 << 100
    t = s = F(1)
    for i in range(1, 19):
        t *= F(g, 256 * GU * i)
        s += t
    a = (s - t) * unit
    b = s * unit
    lo = a.numerator // a.denominator
    hi = -(-b.numerator // b.denominator)
    need(0 < lo <= hi <= unit, "Taylor enclosure")
    for _ in range(8):
        lo = (lo * lo) >> 100
        hi = -((-hi * hi) >> 100)
    v = lo >> 30
    need(0 <= v <= 1 << 70 and hi <= (v + 2) << 30, "scalar error")
    return v


def grams(V, g):
    # One stripe of V^T at a time. All products are exact packed dot
    # products after a specified floor on the weighted factor.
    n = len(g)
    p = list(map(scalar, g))
    A = [[0] * n for _ in range(3)]
    for start in range(0, n, 160):
        stop = min(start + 160, n)
        m = stop - start
        cols = [pack(col) for col in zip(*V[start:stop])]
        for h in range(3):
            if h == 0:
                B = cols
                down = shifter(m, 2 * VP - P)
            elif h == 1:
                adj = shifter(m, VP + GP - 61)
                B = [adj(x * y) for x, y in zip(cols, g)]
                down = shifter(m, VP + 61 - P)
            else:
                adj = shifter(m, VP + 70 - 68)
                B = [adj(x * y) for x, y in zip(cols, p)]
                down = shifter(m, VP + 68 - EP)
            for i in range(start, n):
                t = down(sum(map(mul, V[i], B)))
                if i < stop - 1:
                    bit = W * (i - start + 1)
                    t = ((t + (1 << (bit - 1))) & ((1 << bit) - 1)) - (1 << (bit - 1))
                A[h][i] += t << (W * start)
    return [complete(M) for M in A]


def dist(A):
    n = len(A)
    return isqrt(sum(x * x for r in A for x in unpack(r, n))) + 1


def cholesky(A, scale, key):
    # Lower triangle is authoritative. Eliminate in reverse order, so
    # packed prefixes are obtained by exact subtraction. The Schur remainder
    # after integer square roots is dominated by the removed diagonal.
    n = len(A)
    shift = 1 << 73
    R = []
    for i, x in enumerate(A):
        v = unpack(x, n)[: i + 1]
        need(max(map(abs, v)) <= 64 << scale, "Cholesky input range")
        R.append((pack(v) << (116 - scale)) - (shift << (W * i)))
    sums = [0] * n
    least = 1 << 100
    greatest = 0
    for i in reversed(range(n)):
        a = unpack(R[i], i + 1)
        t = a.pop()
        need(t > 0, "nonpositive pivot " + key + " " + str(i))
        l = isqrt(t)
        least = min(least, l)
        greatest = max(greatest, l)
        c = [v // l for v in a]
        for j, x in enumerate(c):
            sums[j] += x * x
            need(sums[j] < 1 << 123, "column energy")
        pc = pack(c)
        for j in range(i - 1, -1, -1):
            if c[j]:
                R[j] -= c[j] * pc
            pc -= c[j] << (W * j)
    need((n + 1) * greatest <= shift, "Cholesky residual " + key)
    return n, least


def spectral(job):
    side, s, k = job
    key = name(side, s, k)
    n = meta["records"][key][0]
    need(n <= 2002, "spectral dimension")
    data = (root / (key + ".bin")).read_bytes()
    g = list(memoryview(data[: 8 * n]).cast("q"))
    readint = int.from_bytes
    V = [
        [
            readint(data[i : i + 6], "little", signed=True)
            for i in range(j, j + 6 * n, 6)
        ]
        for j in range(8 * n, len(data), 6 * n)
    ]
    need(max(abs(x) for r in V for x in r) <= VU, "vector entry range")
    del data
    A, L, E = grams(V, g)
    del V
    d = dist([x - (Q << (W * i)) for i, x in enumerate(A)])
    need(d + n <= Q >> 34, "orthogonality " + key)
    del A
    dump(name("E" + side, s, k), E)
    if side == "B":
        dump(name("L", s), L)
        return key, d, 0, 0
    dump(name("M", s, k), L)
    return key, d, 0, 0


def check_cluster(job):
    s, k = job
    key = name("C", s, k)
    n = meta["records"][key][0]
    L = read(name("M", s, k), n)
    H = read(name("H", s, k), n)
    D = [x - y + ((Q >> 23) << (W * i)) for i, (x, y) in enumerate(zip(L, H))]
    cnt, least = cholesky(D, P, key)
    return s, k, cnt, least


def trace(S):
    ps = paths(N)[S]
    n = len(ps)
    A = [0] * n
    for k, ids in enumerate(groups(S)):
        M = read(name("EC", S, k), len(ids))
        for i, x in zip(ids, M):
            row = [0] * n
            for j, v in zip(ids, unpack(x, len(ids))):
                row[j] = v
            A[i] = pack(row)
        del M
    A = both(A, ps, [(14, -1)], 57)
    for r, a, b in slices(S, 15):
        m = (1 << (W * (b - a))) - 1
        bias = rep(b - a) << 127
        dump(
            name("T", S, r),
            [((((x + (rep(n) << 127)) >> (W * a)) & m) - bias) for x in A[a:b]],
        )
    return S


def gap(r):
    n = len(paths(15)[r])
    B = read(name("EB", r), n)
    T = read(name("T", r - 1, r), n)
    U = read(name("T", r + 1, r), n)
    # Scale 2^(EP+20), and clear the denominator r+1 of the partial trace.
    D = [
        (r + 1) * ((b << 20) - (1 << (EP + 20 - 42 + W * i)))
        - ((1 << 20) + 3) * (r * x + (r + 2) * y)
        for i, (b, x, y) in enumerate(zip(B, T, U))
    ]
    return r, cholesky(D, EP + 20, "gap " + str(r))


def do(job):
    f, x = job
    return f(x)


def batch(tasks, workers):
    # No BLAS and no caches from previous runs. The private files here
    # are intermediate matrices freshly constructed in this pass.
    with get_context("fork").Pool(workers) as pool:
        return pool.map(do, tasks, chunksize=1)


def verify():
    global root, work, meta, edges, moves
    need(sys.byteorder == "little", "requires little-endian host")
    need(len(sys.argv) <= 2, "usage: verify_kagome_exact.py [certificate-directory]")
    root = (
        Path(sys.argv[1])
        if len(sys.argv) == 2
        else Path(__file__).resolve().parent / "certificate"
    )
    meta, edges, moves = audit(root)
    beta = F(24 * meta["beta24"], Q)
    claim = F(*meta["claim"])
    print("Kagome J=1   16 spins   24 bonds   weight 2   torus periods 2L, L >= 6")
    print("Half-turn cut 15   mirror pairs", PAIRS, "  overlaps 14, 13")
    print(
        "beta", beta, "shift", F(meta["shift"], Q), "exponent allowance", F(1, 1 << 20)
    )
    print(
        "metadata SHA-256",
        hashlib.sha256((root / "meta.json").read_bytes()).hexdigest(),
        flush=True,
    )
    cs = [(s, k) for s in paths(16) for k in range(len(groups(s)))]
    bs = sorted(paths(15), key=lambda s: -len(paths(15)[s]))
    ss = sorted(paths(16), key=lambda s: -len(paths(16)[s]))
    spec = [("B", r, 0) for r in bs] + [("C", s, k) for s, k in cs]
    spec.sort(key=lambda a: -meta["records"][name(*a)][0])
    ov = [(j, r) for j, R in enumerate(REG) for r in paths(len(R))]
    with TemporaryDirectory(prefix="kagome-") as td:
        work = Path(td)
        # Fast semantic rejection on the top-spin sectors, even for
        # deliberately re-hashed records. Full batches below include them.
        for j, r in ov:
            if r >= len(REG[j]) - 2:
                overlap((j, r))
        for a in spec:
            if a[1] >= 13:
                spectral(a)
        for s in (16, 14):
            build(s)
            trace(s)
            for k in range(len(groups(s))):
                check_cluster((s, k))
        gap(15)
        first = batch([(spectral, x) for x in spec] + [(overlap, x) for x in ov], 8)
        ds = sorted(first[: len(spec)])
        need(
            [k for k, _, _, _ in ds] == sorted(name(*a) for a in spec)
            and first[len(spec) :] == ov,
            "spectral/overlap completeness",
        )
        print(
            "Certified spectral blocks",
            len(ds),
            "maximum orthogonality test numerator",
            max(d for _, d, _, _ in ds),
            "scale",
            Q,
            flush=True,
        )
        need(
            batch([(build, s) for s in ss] + [(trace, s) for s in ss], 5) == ss + ss,
            "assembly completeness",
        )
        print("Hamiltonian and weighted partial trace reconstructed", flush=True)
        cs.sort(key=lambda a: -meta["records"][name("C", *a)][0])
        last = batch([(gap, r) for r in bs] + [(check_cluster, a) for a in cs], 8)
        B = sorted(last[: len(bs)])
        C = sorted(last[len(bs) :])
    need(
        [r for r, _ in B] == sorted(bs) and [(s, k) for s, k, _, _ in C] == sorted(cs),
        "pivot coverage",
    )
    need(all(d == len(paths(15)[r]) and p > 0 for r, (d, p) in B), "B pivots")
    need(all(d == len(groups(s)[k]) and p > 0 for s, k, d, p in C), "C pivots")
    print("Cluster residuals (2S, parity, pivots, minimum root)", C)
    print("Trace gaps (2S, (pivots, minimum root))", B)
    print(
        "Strictly positive integer Cholesky pivots",
        sum(d for _, _, d, _ in C) + sum(d for _, (d, _) in B),
    )
    print("CERTIFIED e0 >=", claim, "= -0." + str(-meta["claim"][0]).zfill(9))
    print("PASS")


def main():
    try:
        verify()
    except RuntimeError:
        raise
    except Exception as exc:
        raise RuntimeError(str(exc)) from exc


if __name__ == "__main__":
    try:
        main()
    except RuntimeError as exc:
        print("FAIL", str(exc))
        sys.exit(1)
