from math import comb, gcd, isqrt
from functools import cache
from collections import defaultdict
from itertools import product

Q = 1 << 96
A, B, E = -1, -2, -3


def need(test, msg):
    if not test:
        raise RuntimeError(msg)


def root(x, n, d=1):
    need(n >= 0 and d > 0, "root domain")
    return (1 if x >= 0 else -1) * isqrt(x * x * Q * Q * n // d)


@cache
def fuse(a, b):
    if a >= 0:
        return tuple(range(abs(a - b), a + b + 1))
    if A in (a, b):
        return (a if b == A else b,)
    if a == b == E:
        return (A, B, E)
    return (A if a == b else E,)


@cache
def weights(j):
    return (
        ((1, 3) if j == E else (1,))
        if j < 0
        else tuple(comb(2 * j, i) for i in range(2 * j + 1))
    )


def inner(x, y, w):
    return sum(t * y.get(i, 0) * w[i] for i, t in x.items())


def primitive(x):
    g = gcd(*x.values())
    return {i: v // g for i, v in x.items() if v}


@cache
def cg(a, b, c):
    need(c in fuse(a, b), "triangle")
    if a >= 0:
        h = a + b - c
        v = {(0, h): 1}
        for i in range(h):
            x = -v[i, h - i] * (2 * b - h + i + 1)
            v = {k: t * (2 * a - i) for k, t in v.items()}
            v[i + 1, h - i - 1] = x
        out = [primitive(v)]
        for t in range(1, 2 * c + 1):
            v = defaultdict(int)
            for (i, j), x in out[-1].items():
                if i < 2 * a:
                    v[i + 1, j] += x * (i + 1)
                if j < 2 * b:
                    v[i, j + 1] += x * (j + 1)
            need(all(x % t == 0 for x in v.values()), "lowering")
            out.append({k: x // t for k, x in v.items() if x})
    elif a == b == E:
        out = {
            A: [{(0, 0): 3, (1, 1): 1}],
            B: [{(0, 1): 1, (1, 0): -1}],
            E: [{(0, 0): 3, (1, 1): -1}, {(0, 1): -3, (1, 0): -3}],
        }[c]
    elif c == E:
        inds = [(i, 0) if a == E else (0, i) for i in range(2)]
        out = (
            [{inds[0]: 1}, {inds[1]: 1}]
            if A in (a, b)
            else [{inds[1]: 1}, {inds[0]: -3}]
        )
    else:
        out = [{(0, 0): 1}]
    w = {
        (i, j): u * v
        for i, u in enumerate(weights(a))
        for j, v in enumerate(weights(b))
    }
    n = inner(out[0], out[0], w)
    need(
        n > 0
        and len(out) == len(weights(c))
        and all(inner(x, x, w) == n * s for x, s in zip(out, weights(c))),
        "CG norm",
    )
    return out, n


@cache
def swap(a, b, c):
    return (-1) ** (a + b - c) if a >= 0 else (-1 if a == b == E and c == B else 1)


@cache
def rec(k, a, b, c, i, l):
    # first factor of (b,c) -> (a,c) with tensor k
    t, nt = cg(k, l, i)
    (p, r), v = next(iter(t[0].items()))
    o, no = cg(a, c, i)
    z, nz = cg(b, c, l)
    y, ny = cg(k, b, a)
    s = 0
    for (u, w), x in o[0].items():
        for (f, h), j in z[r].items():
            if w == h:
                s += x * j * y[u].get((p, f), 0) * weights(b)[f] * weights(c)[w]
    return root(s * (1 if v > 0 else -1), nt, no * nz * ny * (weights(l)[r] * v) ** 2)


@cache
def scalar(k, a, b, c, d, i):
    # tensor k on both factors of (b,d) -> (a,c)
    o, no = cg(a, c, i)
    z, nz = cg(b, d, i)
    y, ny = cg(k, b, a)
    h, nh = cg(k, d, c)
    s = 0
    for (u, w), x in o[0].items():
        for (f, g), j in z[0].items():
            for (p, r), v in y[u].items():
                if r != f:
                    continue
                t, sg = (2 - p, 1 if p == 1 else -1) if k == 1 else (p, 1)
                s += (
                    x
                    * j
                    * v
                    * h[w].get((t, g), 0)
                    * weights(b)[f]
                    * weights(d)[g]
                    * weights(k)[p]
                    * sg
                )
    return root(s, 1, no * nz * ny * nh)


def act(x, sign, t):
    return {
        sum(1 << ((sign * j + t) % 6) for j in range(6) if s >> j & 1): v
        for s, v in x.items()
    }


def add(*terms):
    d = defaultdict(int)
    for a, v in terms:
        for i, t in v.items():
            d[i] += a * t
    return {i: t for i, t in d.items() if t}


def lower(x):
    v = defaultdict(int)
    for s, t in x.items():
        for j in range(6):
            if s >> j & 1:
                v[s ^ (1 << j)] += t
    return {s: t for s, t in v.items() if t}


def ring():
    w = [1] * 64
    bases = []
    allrows = [[] for _ in range(7)]
    for j in range(3, -1, -1):
        z = allrows[3 + j]
        for d, p in product((A, B, E), (1, -1)):
            for s in range(64):
                if s.bit_count() != 3 + j:
                    continue
                x = {s: 1}
                x = add((1, x), (p, act(x, 1, 3)))
                x = add((1, x), (-1 if d == B else 1, act(x, -1, 0)))
                a, b = (2, -1) if d == E else (1, 1)
                x = add((a, x), (b, act(x, 1, 2)), (b, act(x, 1, 4)))
                for y in z:
                    t = inner(x, y, w)
                    if t:
                        x = primitive(add((inner(y, y, w), x), (-t, y)))
                if not x:
                    continue
                x = primitive(x)
                n = inner(x, x, w)
                need(not lower_raise(x), "highest weight")
                vec = {}
                for m in range(2 * j + 1):
                    if m:
                        x = lower(x)
                        need(all(v % m == 0 for v in x.values()), "divided power")
                        x = {s: v // m for s, v in x.items()}
                    vec[m, 0] = x
                    if d == E:
                        vec[m, 1] = add((1, act(x, 1, 2)), (-1, act(x, 1, 4)))
                    for f, t in enumerate(weights(d)):
                        v = vec[m, f]
                        need(inner(v, v, w) == n * weights(j)[m] * t, "ring norm")
                        allrows[3 + j - m].append(v)
                bases.append(((j, d, p), n, vec))
    for m, rows in enumerate(allrows):
        need(
            len(rows) == comb(6, m)
            and all(not inner(v, u, w) for i, v in enumerate(rows) for u in rows[:i]),
            "ring completeness",
        )
    return bases


def lower_raise(x):
    return {63 - s: t for s, t in lower({63 - s: t for s, t in x.items()}).items()}


def test_ring(bases):
    for (j, d, p), n, vec in bases:
        for m in range(2 * j + 1):
            u = vec[m, 0]
            need(
                act(u, 1, 3) == add((p, u))
                and act(u, -1, 0) == add((-1 if d == B else 1, u)),
                "symmetry generators",
            )
            if d == E:
                v = vec[m, 1]
                need(
                    add((2, act(u, 1, 2))) == add((-1, u), (1, v))
                    and add((2, act(v, 1, 2))) == add((-3, u), (-1, v)),
                    "standard representation",
                )
            else:
                need(act(u, 1, 2) == u, "trivial rotation")


def channels():
    return list(product((A, E), (1, -1)))


def ring_ops(bases):
    ops = defaultdict(dict)
    H = {}
    for a, ((j, t, p), n, X) in enumerate(bases):
        for b, ((l, r, q), m, Y) in enumerate(bases):
            if (j, t, p) == (l, r, q):
                u, v = X[0, 0], Y[0, 0]
                s = 0
                for y, x in v.items():
                    for i in range(6):
                        mask = (1 << i) | (1 << ((i + 1) % 6))
                        s += x * (
                            u.get(y, 0)
                            if y & mask in (0, mask)
                            else 2 * u.get(y ^ mask, 0) - u.get(y, 0)
                        )
                if s:
                    H[a, b] = root(s, 1, 16 * n * m)
            if j not in fuse(1, l):
                continue
            for d in (A, E):
                if t not in fuse(d, r):
                    continue
                Z, nz = cg(1, l, j)
                V, nv = cg(d, r, t)
                (h, i), z = next(iter(Z[0].items()))
                (f, k), v = next(iter(V[0].items()))
                s = 0
                for y, x in Y[i, k].items():
                    for o in range(6):
                        g = (p * q) ** o * (
                            1 if d == A else ((2, -1, -1), (0, -3, 3))[f][o % 3]
                        )
                        up = y >> o & 1
                        u = X[0, 0]
                        val = (
                            (2 * up - 1) * u.get(y, 0)
                            if h == 1
                            else (up if h == 2 else up - 1) * u.get(y ^ (1 << o), 0)
                        )
                        s += g * x * val
                if s:
                    den = 2 * (6 if d == A else 12) * n * m
                    den *= (
                        weights(1)[h]
                        * weights(l)[i]
                        * weights(d)[f]
                        * weights(r)[k]
                        * z
                        * v
                    ) ** 2
                    ops[d, p * q][a, b] = root(
                        s * (1 if z * v > 0 else -1), nz * nv, den
                    )
    return H, ops


def join(u, v):
    j, d, p = u[:3]
    l, e, q = v[:3]
    for i, t in product(fuse(j, l), fuse(d, e)):
        yield (i, t, p * q)


def phase(u, v, w):
    return swap(u[0], v[0], w[0]) * swap(u[1], v[1], w[1])


def prolong(k, u, v, w, i, l):
    return (
        rec(1, u[0], v[0], w[0], i[0], l[0]) * rec(k, u[1], v[1], w[1], i[1], l[1])
    ) >> 96


def prepare():
    bases = ring()
    test_ring(bases)
    R = [u for u, n, v in bases]
    H, T = ring_ops(bases)
    P = []
    proj = defaultdict(list)
    for a, u in enumerate(R):
        for b in range(a, len(R)):
            v = R[b]
            for w in join(u, v):
                s = phase(u, v, w)
                for e in (1, -1) if a != b else (s,):
                    m = len(P)
                    P.append(w + (e,))
                    if a == b:
                        proj[a, b].append((m, Q))
                    else:
                        q = root(1, 1, 2)
                        proj[a, b].append((m, q))
                        proj[b, a].append((m, s * e * q))
    need(
        sum((2 * j + 1) * len(weights(d)) for j, d, p, e in P) == 4096, "pair dimension"
    )
    V = defaultdict(lambda: defaultdict(int))
    D = defaultdict(int)
    for (a, b), out in proj.items():
        for c in range(len(R)):
            for m, x in out:
                j, t, p, e = P[m]
                for n, y in proj[c, b]:
                    l, r, q, f = P[n]
                    if P[m] == P[n] and (a, c) in H:
                        D[m, n] += 2 * x * y * H[a, c] >> 192
                    if j not in fuse(1, l):
                        continue
                    for k in (A, E):
                        z = T[k, p * q].get((a, c))
                        if z and t in fuse(k, r):
                            w = prolong(k, R[a], R[c], R[b], P[m], P[n])
                            V[k, p * q, e * f][m, n] += 2 * x * y * z * w >> 288
    V = {
        k: {(a, b): v for (a, b), v in t.items() if abs(v) > 1024} for k, t in V.items()
    }
    blocks = defaultdict(list)
    idx = {}
    for a, u in enumerate(P):
        for b, v in enumerate(R):
            for i in join(u, v):
                k = i + (u[3],)
                idx[k, a, b] = len(blocks[k])
                blocks[k].append((a, b))
    need(
        sum(
            (2 * j + 1) * len(weights(d)) * len(w) for (j, d, p, e), w in blocks.items()
        )
        == 1 << 18,
        "half dimension",
    )
    return R, H, T, P, D, V, dict(sorted(blocks.items())), idx


def byrow(M):
    y = defaultdict(list)
    for (a, b), x in M.items():
        if x:
            y[a].append((b, x))
    return y


def matrices(data, only=None):
    R, H, T, P, D, V, bs, ix = data
    hr = byrow(H)
    dr = byrow(D)
    tr = {k: byrow(v) for k, v in T.items()}
    vr = {k: byrow(v) for k, v in V.items()}
    for i, rows in bs.items():
        if only is not None and i != only:
            continue
        h = []
        for a, c in rows:
            y = defaultdict(int)
            for b, x in dr[a]:
                y[ix[i, b, c]] += x
            for d, x in hr[c]:
                y[ix[i, a, d]] += x
            h.append(y)
        yield i, i, 0, h
        for m, (k, p) in enumerate(channels(), 1):
            h = []
            for a, c in rows:
                y = {}
                for b, x in vr[k, p, 1][a]:
                    for d, z in tr[k, p][c]:
                        w = ix.get((i, b, d))
                        if w is not None:
                            s = scalar(1, P[a][0], P[b][0], R[c][0], R[d][0], i[0])
                            if s:
                                t = scalar(k, P[a][1], P[b][1], R[c][1], R[d][1], i[1])
                                if t:
                                    y[w] = (x * z * s * t) >> 288
                h.append(y)
            yield i, i, m, h
        for l, cols in bs.items():
            if i[0] not in fuse(1, l[0]):
                continue
            for m, (k, p) in enumerate(channels(), 1):
                if i[2] != p * l[2] or i[1] not in fuse(k, l[1]):
                    continue
                h = []
                v = vr[k, p, i[3] * l[3]]
                for a, c in rows:
                    y = {}
                    for b, x in v[a]:
                        w = ix.get((l, b, c))
                        if w is not None:
                            z = prolong(k, P[a], P[b], R[c], i, l)
                            if z:
                                y[w] = x * z >> 96
                    h.append(y)
                yield i, l, 4 + m, h


def dim(i):
    return (2 * i[0] + 1) * len(weights(i[1]))


def cg_check(a, b):
    # Verify orthogonality, completeness, interchange and the generator actions.
    w = {
        (i, j): x * y
        for i, x in enumerate(weights(a))
        for j, y in enumerate(weights(b))
    }
    cols = []
    for c in fuse(a, b):
        vs, n = cg(a, b, c)
        us, m = cg(b, a, c)
        s = phase((a, A), (b, A), (c, A)) if a >= 0 else swap(a, b, c)
        for v, u in zip(vs, us):
            need(
                n == m and v == {(j, i): s * t for (i, j), t in u.items()},
                "interchange phase",
            )
            need(all(inner(v, h, w) == 0 for h in cols), "CG orthogonality")
            cols.append(v)
        if a >= 0:
            for r, v in enumerate(vs):
                for sg in (1, -1):
                    x = defaultdict(int)
                    for (i, j), t in v.items():
                        if 0 <= i + sg <= 2 * a:
                            x[i + sg, j] += t * (i + 1 if sg == 1 else 2 * a - i + 1)
                        if 0 <= j + sg <= 2 * b:
                            x[i, j + sg] += t * (j + 1 if sg == 1 else 2 * b - j + 1)
                    y = vs[r + sg] if 0 <= r + sg <= 2 * c else {}
                    need(
                        add((1, x)) == add((r + 1 if sg == 1 else 2 * c - r + 1, y)),
                        "spin intertwiner",
                    )
        else:

            def action(j, i, rot):
                if rot:
                    if j == E:
                        return ((-1, 1), (-3, -1))[i]
                    return (2,)
                return ((2, 0), (0, -2))[i] if j == E else ((-2,) if j == B else (2,))

            for rot in (0, 1):
                for r, v in enumerate(vs):
                    x = defaultdict(int)
                    for (i, j), t in v.items():
                        for f, q in enumerate(action(a, i, rot)):
                            for h, p in enumerate(action(b, j, rot)):
                                x[f, h] += p * q * t
                    need(
                        add((1, x))
                        == add(*[(2 * t, y) for t, y in zip(action(c, r, rot), vs)]),
                        "spatial intertwiner",
                    )
    need(len(cols) == len(w), "CG completeness")


def check_basis(data):
    R, H, T, P, D, V, bs, ix = data
    for j, k in [(6, 3), (3, 3), (1, 9)]:
        for a in range(j + 1):
            for b in range(k + 1):
                cg_check(a, b)
    for a, b in product((A, B, E), repeat=2):
        cg_check(a, b)
    for m in range(10):
        need(
            sum(len(r) * len(weights(t)) for (j, t, p, e), r in bs.items() if j >= m)
            == comb(18, 9 + m),
            "Sz completeness",
        )
    # Y-axis pi rotation on m=0 has eigenvalue (-1)^j, global bit flip adds (-1)^9.
    for s in (-1, 1):
        need(
            sum(
                len(r) * len(weights(t))
                for (j, t, p, e), r in bs.items()
                if (-1) ** (9 + j) == s
            )
            * 2
            == comb(18, 9),
            "spin flip completeness",
        )
    check_local(R, H, T)


def check_local(R, H, T):
    bases = ring()
    # Check every ring bond action and every reduced component by expansion.
    for b, ((l, r, q), m, Y) in enumerate(bases):
        for (i, k), v in Y.items():
            h = defaultdict(int)
            for s, t in v.items():
                for o in range(6):
                    mask = 1 << o | 1 << ((o + 1) % 6)
                    h[s] += t if s & mask in (0, mask) else -t
                    if s & mask not in (0, mask):
                        h[s ^ mask] += 2 * t
            for a, ((j, e, p), n, X) in enumerate(bases):
                for (x, y), u in X.items():
                    if j - x != l - i:
                        continue
                    z = inner(u, h, [1] * 64)
                    expected = H.get((a, b), 0) if (x, y) == (i, k) else 0
                    need(
                        expected
                        == root(
                            z, 1, 16 * n * m * weights(l)[i] ** 2 * weights(r)[k] ** 2
                        ),
                        "ring scalar",
                    )
            for d, par in channels():
                for f, h in product(range(len(weights(d))), range(3)):
                    res = defaultdict(int)
                    for s, t in v.items():
                        for o in range(6):
                            g = par**o * (
                                1 if d == A else ((2, -1, -1), (0, -3, 3))[f][o % 3]
                            )
                            bit = s >> o & 1
                            if h == 1:
                                res[s] += t * g * (2 * bit - 1)
                            else:
                                res[s ^ (1 << o)] += (
                                    t * g * (bit if h == 2 else bit - 1)
                                )
                    for a, ((j, e, p), n, X) in enumerate(bases):
                        x = j - (l - i + 1 - h)
                        if not 0 <= x <= 2 * j:
                            continue
                        for y in range(len(weights(e))):
                            u = X[x, y]
                            z = inner(u, res, [1] * 64)
                            t = T[d, par].get((a, b), 0)
                            if not t:
                                need(z == 0, "forbidden local transition")
                                continue
                            S, ns = cg(1, l, j)
                            G, ng = cg(d, r, e)
                            c = S[x].get((h, i), 0) * G[y].get((f, k), 0)
                            den = 2 * (6 if d == A else 12) * n * m
                            den *= (
                                weights(1)[h]
                                * weights(l)[i]
                                * weights(d)[f]
                                * weights(r)[k]
                            ) ** 2
                            need(
                                abs(root(z, ns * ng, den) - c * t) <= abs(c),
                                "tensor reconstruction",
                            )
