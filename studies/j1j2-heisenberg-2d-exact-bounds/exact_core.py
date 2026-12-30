"""Integer Gram and cone tests. Expanded derivations and bounds are in the report."""

import hashlib
from functools import lru_cache
from operator import mul
from multiprocessing import get_context
from angular import need, prepare, check_basis, matrices, dim
from fractions import Fraction as F
from math import isqrt

BITS = 112
SIGN = 1 << (BITS - 1)
MASK = 2 * SIGN - 1
PREC = 46
SCALE = 30
LP = 34
RAD = 1 << PREC
UNIT = 1 << SCALE
CASES = {
    "half": (5, -503815, 1000000),
    "square": (0, -678873, 1000000),
    "left": (4, -52975, 100000),
}


@lru_cache(512)
def rep(n):
    return ((1 << (BITS * n)) - 1) // MASK


def pack(v):
    return int.from_bytes(
        b"".join((SIGN + x).to_bytes(14, "little") for x in v), "little"
    ) - SIGN * rep(len(v))


def down(n, s):
    # Floor each signed coefficient by 2^s.
    r = rep(n)
    bias = r << (BITS - 1)
    mask = r * ((1 << (BITS - s)) - 1)
    off = bias >> s
    return lambda v: (((v + bias) >> s) & mask) - off


@lru_cache(128)
def stripe(n, d):
    a = BITS * d
    mask = (1 << a) - 1
    length = 2 * d
    while length < n:
        mask |= mask << (BITS * length)
        length *= 2
    return mask


def transpose(X, n):
    m = len(X)
    b = rep(n) << (BITS - 1)
    sz = 1 << (max(n, m) - 1).bit_length()
    R = [x + b for x in X] + [0] * (sz - m)
    d = 1
    while d < sz:
        h = BITS * d
        mask = stripe(n, d)
        for start in range(0, m, 2 * d):
            for i in range(start, start + min(n, d)):
                j = i + d
                t = ((R[i] >> h) ^ R[j]) & mask
                R[i] ^= t << h
                R[j] ^= t
        d *= 2
    b = rep(m) << (BITS - 1)
    return [x - b for x in R[:n]]


def triangle(raw, n, limit):
    need(len(raw) == 4 * n * (n + 1), "triangle byte count")
    data = memoryview(raw).cast("q")
    tr = sum(t * t for t in data)
    need(tr <= limit, "Gram trace")
    A = [0] * n
    bias = [rep(j + 1) << (BITS - 1) for j in range(n)]
    mask = [(1 << (BITS * (j + 1))) - 1 for j in range(n)]
    least = 1 << 63
    for j in range(n):
        c = list(data[j * (j + 1) // 2 : (j + 1) * (j + 2) // 2])
        need(c[-1] > 0, "nonpositive pivot")
        least = min(least, c[-1])
        v = pack(c) + bias[j]
        for i, x in enumerate(c):
            if x:
                A[i] += x * ((v & mask[i]) - bias[i])
    return A, tr, least


def gram(raw, n):
    A, tr, least = triangle(raw, n, 1 << (2 * LP + 22))
    H = hashlib.sha256()
    diag = 0
    diag2 = 0
    off = []
    for i, x in enumerate(A):
        z = x + (rep(i + 1) << (BITS - 1))
        H.update(z.to_bytes(14 * (i + 1), "little"))
        t = (z >> (BITS * i)) - SIGN
        diag += t
        diag2 += t * t
        off.append(x - (t << (BITS * i)))
    need(diag == tr, "Gram trace identity")
    floor = down(n, 2 * LP - SCALE)
    return (
        tr,
        least,
        H.hexdigest(),
        diag2,
        [floor(x + y) for x, y in zip(A, transpose(off, n))],
    )


def gram_job(key):
    r = records[key]
    raw = (base / (key + ".bin")).read_bytes()
    need(hashlib.sha256(raw).hexdigest() == r["sha256"], "factor digest")
    tr, p, h, diag2, Y = gram(raw, r["n"])
    need([tr, p, h] == [r["trace"], r["min"], r["gram"]], "exact Gram identity")
    return key, p, diag2, Y


def rowprod(a, X):
    return sum(map(mul, a.values(), map(X.__getitem__, a.keys())))


def tensor(T, X):
    m = len(X)
    floor = down(m, PREC)
    y = transpose([floor(rowprod(a, X)) for a in T], m)
    return [rowprod(a, y) for a in T]


def round1(x):
    return (x + (1 << (95 - PREC))) >> (96 - PREC)


def check_sector(i):
    n = len(ops[-2][i])
    W = M[i]
    h = [{} for _ in range(n)]
    Y = None
    count = 0
    for _, l, k, T in matrices(ops, i):
        if k <= 4:
            for a, b in zip(h, T):
                for j, x in b.items():
                    a[j] = a.get(j, 0) + coeff[k] * x
        else:
            f = coeff[k - 4]
            if not f:
                continue
            if Y is None:
                for a in h:
                    for j, x in a.items():
                        a[j] = round1(x // 10)
                for r, a in enumerate(h):
                    need(sum(map(abs, a.values())) < 512 * RAD, "inner row bound")
                    need(
                        all(abs(h[j].get(r, 0) - x) <= 1 for j, x in a.items()),
                        "inner adjoint",
                    )
                D = [rowprod(a, W) for a in h]
                Y = [20 * (x + y - shift * w) for x, y, w in zip(D, transpose(D, n), W)]
            for a in T:
                for j, x in a.items():
                    a[j] = round1(x)
                need(sum(map(abs, a.values())) < 256 * RAD, "tensor row bound")
            Z = tensor(T, M[l])
            Y = [x - f * y for x, y in zip(Y, Z)]
            count += 1
    need(Y is not None and count <= 48, "Kraus count")
    # Exact Frobenius norm of the dyadic residual after subtracting I.
    factor = 20 * RAD * UNIT
    bias = rep(n) << (BITS - 1)
    worst = 0
    read = int.from_bytes
    for j, x in enumerate(Y):
        r = (x + bias - (factor << (BITS * j))).to_bytes(n * 14, "little")
        s = sum(
            (read(r[t : t + 14], "little") - SIGN) ** 2 for t in range(0, n * 14, 14)
        )
        worst += s
    worst = isqrt(worst) + 1
    need(4 * worst < 3 * factor, "cone gap " + str(i) + " " + str(F(worst, factor)))
    return i, worst, count


def label(name, i):
    return name + "_" + "_".join(map(str, i))


def verify_case(path, name, rec, workers=4):
    global ops, records, base, M, coeff, shift
    base = path
    records = rec
    ops = prepare()
    check_basis(ops)
    bs = ops[-2]
    g, a, d = CASES[name]
    coeff = (10, 10 + 2 * g, 10 - 2 * g, 10 - g, 10 + g)
    shift = (36 * a * RAD) // d
    M = {}
    keys = sorted(bs, key=lambda i: -len(bs[i]))
    tags = {label(name, i): i for i in keys}
    need(set(tags) == set(records), "factor coverage")
    with get_context("fork").Pool(workers) as pool:
        piv = []
        diag2 = 0
        for key, p, lower, y in pool.imap_unordered(gram_job, list(tags), chunksize=1):
            diag2 += dim(tags[key]) * lower
            piv.append(p)
            M[tags[key]] = y
    need(set(M) == set(keys), "Gram coverage")
    print(
        name,
        "integer pivots",
        sum(map(len, M.values())),
        "minimum root",
        min(piv),
        flush=True,
    )
    with get_context("fork").Pool(workers) as pool:
        out = pool.map(check_sector, keys, chunksize=1)
    need([i for i, w, c in out] == keys, "cone coverage")
    print(
        name,
        "maximum Frobenius error bound",
        F(max(w for i, w, c in out), 20 * RAD * UNIT),
        "channels",
        sum(c for i, w, c in out),
        "bound",
        F(a, d),
        flush=True,
    )
    # Only a ceiling for the auxiliary periodic cluster. The infinite direction is opposite.
    tr = sum(dim(tags[k]) * r["trace"] for k, r in records.items())
    cap = F(a, d) + F(2 * tr * (1 << (2 * LP)), 36 * diag2)
    ceiling = -((-cap.numerator * 10**9) // cap.denominator)
    print(name, "6x6 auxiliary energy upper", F(ceiling, 10**9), flush=True)
    if name in ("half", "square"):
        need(
            cap < (F(-503, 1000) if name == "half" else F(-678, 1000)),
            "auxiliary ceiling",
        )
    M.clear()


def check_local_factor(raw, rows):
    n = len(rows)
    A, tr, least = triangle(raw, n, 1 << 110)
    off = [0] * n
    diag = []
    for i, (r, x) in enumerate(zip(rows, A)):
        need(all(abs(t) < 1 << 40 for t in r.values()), "local matrix range")
        z = (
            (pack([r.get(j, 0) for j in range(i + 1)]) << 64)
            - x
            + (rep(i + 1) << (BITS - 1))
        ).to_bytes(14 * (i + 1), "little")
        for j in range(i):
            t = abs(int.from_bytes(z[14 * j : 14 * j + 14], "little") - SIGN)
            off[i] += t
            off[j] += t
        diag.append(int.from_bytes(z[-14:], "little") - SIGN)
    margin = min(a - b for a, b in zip(diag, off))
    need(margin > 0, "local Cholesky residual")
    return n, least, margin


def local_job(i):
    import verify_handoff as hand

    sig, vs = local_bs[i]
    key = "local" + str(i)
    rec = local_meta["records"][key]
    need(list(sig) == rec["sector"] and len(vs) == rec["n"], "local labels")
    rows = hand.block(vs, local_edges, local_meta["shift"])
    raw = (base / (key + ".bin")).read_bytes()
    need(hashlib.sha256(raw).hexdigest() == rec["sha256"], "local digest")
    return check_local_factor(raw, rows)


def verify_local(path, c, workers=4):
    import verify_handoff as hand

    global local_bs, local_edges, local_meta, base
    base = path
    local_bs = list(hand.spaces(16))
    hand.audit_basis(16, 8, local_bs)
    local_edges = hand.cluster_edges(16, c["coeff"], c["den"], c["s"])
    local_meta = c
    order = sorted(range(len(local_bs)), key=lambda i: -len(local_bs[i][1]))
    with get_context("fork").Pool(workers) as pool:
        out = pool.map(local_job, order, chunksize=1)
    print(
        "D4 pivots",
        sum(n for n, l, m in out),
        "minimum root",
        min(l for n, l, m in out),
        "minimum DD margin",
        min(m for n, l, m in out),
        flush=True,
    )
