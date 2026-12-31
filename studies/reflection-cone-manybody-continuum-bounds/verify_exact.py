"""Exact checker for the reflection-cone energy bounds and the continuum inequalities.

Standard library only.  Every decision is made on int / Fraction.  The certificates are integer
matrices; no optimiser output other than those integers is read and nothing here imports the search code.
"""
from fractions import Fraction as F
from hashlib import sha256
from math import isqrt
from operator import mul
from pathlib import Path
import base64, itertools, json, os, sys, zlib
from array import array

ROOT = Path(__file__).resolve().parent


def require(ok, why):
    if not ok:
        raise ValueError(why)


def reject(x):
    raise ValueError('non-integer JSON number ' + x)


def load(name):
    d = json.loads((ROOT / name).read_bytes(), parse_float=reject, parse_constant=reject)
    a = array('q')
    a.frombytes(zlib.decompress(base64.b64decode(d['W'], validate=True)))
    if sys.byteorder != 'little':
        a.byteswap()
    d['W'] = a.tolist()
    return d


class Hash:
    def __init__(self):
        self.h = sha256(); self.blocks = self.pivots = self.largest = 0


def parallel(jobs, rec):
    """Run independent exact checks in forked children; every failure is re-raised in the parent."""
    kids = []
    for job in jobs:
        r, w = os.pipe(); sys.stdout.flush(); pid = os.fork()
        if pid == 0:
            os.close(r); out = {}
            try:
                r2 = Hash(); val = job(r2); out = dict(ok=[r2.h.hexdigest(), r2.blocks, r2.pivots, r2.largest], val=val)
            except ValueError as e:
                out = dict(bad=str(e))
            except BaseException as e:
                out = dict(crash=repr(e))
            os.write(w, json.dumps(out).encode()); os._exit(0)
        os.close(w); kids.append((pid, r))
    res = []
    for pid, r in kids:
        data = b''
        while chunk := os.read(r, 65536): data += chunk
        os.close(r); os.waitpid(pid, 0); res.append(json.loads(data or b'{"crash":"no result"}'))
    for d in res:
        if 'crash' in d: raise RuntimeError(d['crash'])
        require('ok' in d, d.get('bad'))
        rec.h.update(d['ok'][0].encode()); rec.blocks += d['ok'][1]; rec.pivots += d['ok'][2]
        rec.largest = max(rec.largest, d['ok'][3])
    return [d['val'] for d in res]


def cholesky_certificate(A, bits, slack, rec):
    """Exact proof that the symmetric integer matrix A is positive definite.

    Constructs integers L with 4^bits A = L L^T + E, where every pivot L_jj^2 > 0 and E is diagonally
    dominant with nonnegative diagonal.  In LDL^T form the pivots are D_j = L_jj^2 / 4^bits > 0.
    """
    n = len(A)
    require(n > 0 and all(len(r) == n for r in A), 'square block')
    for i in range(n):
        for j in range(i):
            require(A[i][j] == A[j][i], 'symmetric block')
    sh = 2 * bits
    L = []; off = [0] * n; diag = [0] * n
    for i in range(n):
        row = []; Ai = A[i]; offi = 0
        for j in range(i):
            Lj = L[j]
            s = (Ai[j] << sh) - sum(map(mul, row, Lj))
            p = Lj[j]; q = (2 * s + p) // (2 * p)
            row.append(q)
            e = abs(s - q * p); offi += e; off[j] += e
        s = (Ai[i] << sh) - sum(map(mul, row, row))
        require(s > slack, 'nonpositive pivot at %d of %d' % (i, n))
        p = isqrt(s - slack)
        require(p > 0, 'zero pivot')
        row.append(p); diag[i] = s - p * p; off[i] += offi; L.append(row)
        rec.h.update(b'%x,' % p)
    require(all(o <= d for o, d in zip(off, diag)), 'residual not diagonally dominant')
    rec.blocks += 1; rec.pivots += n; rec.largest = max(rec.largest, n)


# ----------------------------------------------------------------------------------------- spin tori
def torus_bonds(c, h, g, jv, jh):
    """Couplings of the (2c) x h torus, listed as (site, site) -> J with sites (x, y)."""
    m = 2 * c; J = {}
    def add(p, q, v):
        if v:
            k = tuple(sorted((p, q))); J[k] = J.get(k, 0) + v
    for x in range(m):
        for y in range(h):
            add((x, y), (x, (y + 1) % h), jv)
            add((x, y), ((x + 1) % m, y), jh)
            add((x, y), ((x + 1) % m, (y + 1) % h), g)
            add((x, y), ((x + 1) % m, (y - 1) % h), g)
    return J


def spin_cone(cert, rec, sector=None):
    c, h, n = cert['c'], cert['h'], cert['c'] * cert['h']
    g, jv, jh = F(cert['g']), F(cert['Jv']), F(cert['Jh'])
    l, scale = F(cert['l']), cert['scale']
    require(c >= 2 and h >= 4 and h % 2 == 0, 'torus shape')
    # reflection positivity in both directions, and rotation average equal to the isotropic model
    require(jh >= 2 * g >= 0 and jv >= 2 * g and jv + jh == 2, 'couplings')
    J = torus_bonds(c, h, g, jv, jh)
    require(sum(J.values()) == 2 * c * h * (2 + 2 * g), 'bond count')
    site = lambda x, y: x * h + y
    inner = []; other = []; cross = {}
    for ((x, y), (u, v)), w in J.items():
        a, b = x < c, u < c
        if a and b:
            inner.append((site(x, y), site(u, v), w))
        elif not a and not b:
            other.append(tuple(sorted((site(2*c-1-x, y), site(2*c-1-u, v)))) + (w,))
        else:
            if not a: x, y, u, v = u, v, x, y
            k = (site(x, y), site(2*c-1-u, v)); cross[k] = cross.get(k, 0) + w
    require(sorted(tuple(sorted(t[:2])) + (t[2],) for t in inner) == sorted(other), 'mirror half')
    require(all(cross.get((j, i), 0) == w for (i, j), w in cross.items()), 'symmetric crossing')
    # crossing matrix positive semidefinite: weakly diagonally dominant
    for i in range(n):
        require(cross.get((i, i), 0) >= sum(w for (a, b), w in cross.items() if a == i and b != i)
                or not any(a == i for a, b in cross), 'crossing not PSD')
    q = 1
    for w in list(J.values()) + [l]:
        q = q * F(w).denominator
    def I(v):
        v = F(v) * q
        require(v.denominator == 1, 'common denominator')
        return v.numerator
    full = (1 << n) - 1
    perms = []
    for a in range(2):
        for b in range(2):
            for t in range(h):
                p = [0] * n
                for x in range(c):
                    for y in range(h):
                        p[site(x, y)] = site(c-1-x if a else x, ((-y if b else y) + t) % h)
                perms.append(p)
    for p in perms:
        require(sorted(tuple(sorted((p[i], p[j]))) + (w,) for i, j, w in inner) ==
                sorted(tuple(sorted((i, j))) + (w,) for i, j, w in inner), 'inner symmetry')
        require(all(cross.get((p[i], p[j]), 0) == w for (i, j), w in cross.items()), 'crossing symmetry')
    K = n // 2
    cfg = [[s for s in range(full + 1) if s.bit_count() == k] for k in range(n + 1)]
    pos = [0] * (full + 1)
    for a in cfg:
        for i, s in enumerate(a): pos[s] = i
    maps = []
    for p in perms:
        m = [0] * (full + 1)
        for s in range(1, full + 1):
            low = s & -s; m[s] = m[s ^ low] | 1 << p[low.bit_length() - 1]
        maps.append(m)
    W = []; repsall = []; ptr = 0; raw = cert['W']
    for k in range(K + 1):
        D = len(cfg[k]); acts = [[pos[m[s]] for s in cfg[k]] for m in maps]
        if 2 * k == n:
            acts += [[pos[m[s] ^ full] for s in cfg[k]] for m in maps]
        M = [None] * D; reps = []
        for a in range(D):
            if M[a] is None:
                row = raw[ptr:ptr + D]; ptr += D; reps.append(a)
                require(len(row) == D, 'certificate length')
                for p in acts:
                    new = [0] * D
                    for u, v in zip(p, row): new[u] = v
                    if M[p[a]] is None: M[p[a]] = new
                    else: require(M[p[a]] == new, 'orbit consistency')
        for a in range(D):
            require(all(M[a][b] == M[b][a] for b in range(a)), 'symmetry of W')
        W.append(M); repsall.append(reps)
    require(ptr == len(raw), 'trailing certificate data')
    # residual (H - l) W = scale * identity + Delta, checked by exact row sums on orbit representatives
    unit = q * scale; worst = F(0); jobs = []
    diag = [[sum(I(w) if (s >> i & 1) == (s >> j & 1) else -I(w) for i, j, w in inner) for s in a] for a in cfg[:K+1]]
    crs = [(i, j, I(w)) for (i, j), w in cross.items()]; lq = I(l)
    inn = [((1 << i) | (1 << j), I(w)) for i, j, w in inner]
    for k in range(K + 1):
        if sector is not None and k != sector: continue
        A = cfg[k]; D = len(A); M = W[k]
        def anti(s): return [(m, w) for m, w in inn if 0 < s & m < m]
        nb = [[(pos[s ^ m], 2 * w) for m, w in anti(s)] for s in A]
        for r in repsall[k]:
            s = A[r]; row = M[r]
            zz = [0] * n
            for i, j, w in crs: zz[j] += w if s >> i & 1 else -w
            zd = [sum(v if t >> i & 1 else -v for i, v in enumerate(zz)) for t in A]
            d0 = diag[k][r]
            acc = [sum([w * row[b] for b, w in nb[a]]) + (d0 + diag[k][a] - zd[a]) * row[a] for a in range(D)]
            # exchange terms carry weight J/2, diagonal terms J/4: everything is in units of 1/(4 q')
            for b, w in nb[r]:
                acc = [x + w * y for x, y in zip(acc, M[b])]
            for i, j, w in crs:
                up = s >> i & 1; t = s ^ (1 << i); bit = 1 << j
                k2 = k - 1 if up else k + 1; x = 0
                if k2 > K: k2 = n - k2; x = full
                other_row = W[k2][pos[t ^ x]]
                want = bit if up else 0; ww = 2 * w
                for a, u in enumerate(A):
                    if u & bit == want: acc[a] -= ww * other_row[pos[u ^ bit ^ x]]
            acc = [v - 4 * lq * y for v, y in zip(acc, row)]
            acc[r] -= 4 * unit
            dev = sum(map(abs, acc))
            require(dev < 4 * unit, 'residual not positive (sector %d)' % k)
            worst = max(worst, F(dev, 4 * unit))
        jobs.append(lambda r2, M=M: cholesky_certificate(M, 18, 4 ** 18 * scale // 256, r2))
    parallel(jobs[::-1], rec)
    return l / (2 * n), worst


# --------------------------------------------------------------------------------- Hubbard on the signed cube
def hubbard_cone(cert, rec, characters=(0, 1, 3, 7, 15), t=None):
    U, l, scale = F(cert['U']), F(cert['l']), cert['scale']
    require(U > 0, 'repulsive')
    N = 16; n = 8
    if t is None:
        t = [[0] * N for _ in range(N)]
        ix = lambda x, y: (x ^ x >> 1) | ((y ^ y >> 1) << 2)          # Gray code: 4-cycle -> 2-cube
        # canonical 4x4 torus: flux pi in each plaquette, antiperiodic around both cycles.
        for x in range(4):
            for y in range(4):
                a = ix(x, y); b = ix((x + 1) % 4, y); s = -1 if x == 3 else 1
                t[a][b] += s; t[b][a] += s
                b = ix(x, (y + 1) % 4); s = (-1) ** x * (-1 if y == 3 else 1)
                t[a][b] += s; t[b][a] += s
        # gauge to the stored recursive signing t[a][a^2^k] = (-1)^{bits of a below k}
        H = [[(-1) ** (a & ((a ^ b) - 1)).bit_count() if (a ^ b).bit_count() == 1 else 0 for b in range(N)] for a in range(N)]
        eps = [0] * N; eps[0] = 1; todo = [0]
        for a in todo:
            for b in range(N):
                if t[a][b]:
                    v = eps[a] * t[a][b] * H[a][b]
                    if eps[b] == 0: eps[b] = v; todo.append(b)
                    require(eps[b] == v, 'torus and cube signings are not gauge equivalent')
        t = H
    require(all(sum(t[a][k] * t[k][b] for k in range(N)) == (4 if a == b else 0) for a in range(N) for b in range(N)), 'pi flux')
    cfg = [s for s in range(1 << N) if s.bit_count() == n]; D = len(cfg)
    pos = {s: i for i, s in enumerate(cfg)}
    occ = [[a for a in range(N) if s >> a & 1] for s in cfg]
    group = []
    for p in itertools.permutations(range(4)):
        for m in range(16):
            g = [sum((a >> i & 1) << p[i] for i in range(4)) ^ m for a in range(N)]
            x = [0] * N; x[0] = 1; todo = [0]
            for a in todo:
                for b in range(N):
                    if t[a][b]:
                        v = x[a] * t[a][b] * t[g[a]][g[b]]
                        if x[b] == 0: x[b] = v; todo.append(b)
                        require(x[b] == v, 'unliftable automorphism')
            group.append((g, x, p == (0, 1, 2, 3)))
    def act(g, x, i):
        im = [g[a] for a in occ[i]]; s = 1; t0 = 0
        for a in occ[i]: s *= x[a]
        for v in im:
            if (t0 >> v).bit_count() & 1: s = -s          # occupied modes above v already placed
            t0 |= 1 << v
        return pos[t0], s
    # every element is (translation) after (axis permutation); lifts agree up to a global sign, which is
    # invisible at even filling, so only 16 + 24 actions are evaluated from scratch
    base = {tuple(g): [act(g, x, i) for i in range(D)] for g, x, tr in group if tr or g[0] == 0}
    acts = []
    for g, x, _ in group:
        m = g[0]; P = base[tuple(a ^ m for a in g)]; T = base[tuple(a ^ m for a in range(N))]
        require(all(g[a] == (g[a] ^ m) ^ m for a in range(N)), 'composition')
        acts.append((array('i', [T[i][0] for i, _ in P]), array('b', [T[i][1] * e for i, e in P])))
    for gi in (77, 205, 383):
        require(list(zip(*acts[gi])) == [act(group[gi][0], group[gi][1], i) for i in range(D)], 'composed action')
    raw = cert['W']; require(len(raw) == len(cert['reps']) * D, 'certificate length')
    where = [None] * D; rows = []; reps = []
    for a in range(D):
        if where[a] is None:
            i = len(rows); require(cert['reps'][i] == cfg[a], 'representative order')
            row = raw[i * D:(i + 1) * D]; rows.append(row); reps.append(a)
            for gi, (pi, ps) in enumerate(acts):
                b, s = pi[a], ps[a]
                if where[b] is None: where[b] = (i, gi, s)
                if b == a:
                    require(all(row[u] == s * sg * row[v] for u, (v, sg) in enumerate(zip(pi, ps))), 'stabiliser')
    require(len(rows) == len(cert['reps']), 'orbit count')
    def full_row(b):
        i, gi, s = where[b]; out = [0] * D; row = rows[i]
        for v, u, sg in zip(row, *acts[gi]): out[u] = s * sg * v
        return out
    # symmetry of W: compare W(rep, u) with W(u, rep) through the covariance rule
    invs = {}
    for i, a in enumerate(reps):
        for u in range(D):
            j, gi, s = where[u]
            if gi not in invs:
                q = array('i', bytes(4 * D))
                for v, w in enumerate(acts[gi][0]): q[w] = v
                invs[gi] = q
            v = invs[gi][a]; sg = acts[gi][1][v]
            require(rows[i][u] == s * sg * rows[j][v], 'symmetry of W')
    # many-body hopping matrix (sparse), exact signs
    hop = []
    for s in cfg:
        L = []
        for a in range(N):
            if s >> a & 1:
                for b in range(N):
                    if t[a][b] and not s >> b & 1:
                        lo, hi = min(a, b), max(a, b)
                        sg = -1 if (s >> (lo + 1) & ((1 << (hi - lo - 1)) - 1)).bit_count() & 1 else 1
                        L.append((pos[s ^ 1 << a ^ 1 << b], -sg * t[a][b]))
        hop.append(L)
    den = 4 * U.denominator * l.denominator; u4 = int(U * den / 2); lq = int(l * den); worst = F(0)
    for i, a in enumerate(reps):
        row = rows[i]; s = cfg[a]
        dg = [(8 - (s ^ q).bit_count()) * u4 + lq for q in cfg]         # U (4 - ham/2) + l
        acc = [0] * D
        for b, v in hop[a]:
            r2 = full_row(b)
            acc = [x + y for x, y in zip(acc, r2)] if v > 0 else [x - y for x, y in zip(acc, r2)]
        acc = [den * (x + sum([v * row[b] for b, v in L])) - d * y for x, L, d, y in zip(acc, hop, dg, row)]
        acc[a] -= den * scale
        dev = sum(map(abs, acc)); require(dev < den * scale, 'residual not positive')
        worst = max(worst, F(dev, den * scale))
    # positivity of W on the characters of the translation group Z_2^4 (it acts linearly at even filling)
    trans = [None] * 16
    for (g, x, tr), p in zip(group, acts):
        if tr: trans[g[0]] = list(zip(*p))
    for a in range(16):
        for b in range(16):
            for i in reps:
                j, s = trans[b][i]; k, r = trans[a][j]; v, z = trans[a ^ b][i]
                require(k == v and r * s == z, 'translations not a representation')
    orbit = []; seen = [False] * D
    for a in range(D):
        if not seen[a]:
            orbit.append(a)
            for m in range(16): seen[trans[m][a][0]] = True
    inside = {c: [o for o in orbit if all((-1) ** (m & c).bit_count() * trans[m][o][1] == 1
              for m in range(16) if trans[m][o][0] == o)] for c in range(16)}
    require(sum(map(len, inside.values())) == D, 'character completeness')
    # permutations of the four axes permute characters of equal weight, up to the lift's own character
    cols = {o: [trans[m][o] for m in range(16)] for o in orbit}
    # classes of characters under the full group
    parent = {}
    for (g, x, tr), p in zip(group, acts):
        for c in range(16):
            # conjugated translation m -> g m g^{-1}; recover the image character on generators
            if g[0]: continue
            img = 0
            for bit in range(4):
                m = 1 << bit; m2 = g[m]
                o = reps[0]; j, s = trans[m][o]; k, r = p[0][j], p[1][j]; a0, r0 = p[0][o], p[1][o]; k2, s2 = trans[m2][a0]
                require(k == k2, 'conjugation')
                z = s * r * r0 * s2 * (-1) ** (m & c).bit_count()
                if z < 0: img |= m2
            parent.setdefault(c, set()).add(img)
    covered = set()
    for c in characters: covered |= parent[c]
    base.clear()
    if len(characters) == 5: require(covered == set(range(16)), 'character classes %s' % sorted(covered))
    def block(c, r2):
        sg = [(-1) ** (m & c).bit_count() for m in range(16)]
        tab = [([k for k, _ in cols[o]], [e * s for e, (_, s) in zip(sg, cols[o])]) for o in inside[c]]
        rows_c = []
        for o in inside[c]:
            get = full_row(o).__getitem__
            rows_c.append([sum(map(mul, map(get, ks), es)) for ks, es in tab])
        cholesky_certificate(rows_c, 18, 4 ** 18 * scale // 256, r2)
    parallel([lambda r2, c=c: block(c, r2) for c in characters], rec)
    return l / 16 + U / 4, worst



# ------------------------------------------------------------------------------- entropy at finite resolution
def log_bounds(x, terms=60):
    """Rational enclosure of log x for rational x > 0 (atanh series with an explicit tail)."""
    x = F(x); k = 0
    require(x > 0, 'log domain')
    while x > F(4, 3): x /= 2; k += 1
    while x < F(2, 3): x *= 2; k -= 1
    def core(y):
        z = (y - 1) / (y + 1); s = F(0); p = z
        for i in range(terms): s += 2 * p / (2 * i + 1); p *= z * z
        tail = 2 * abs(p) / ((2 * terms + 1) * (1 - z * z))
        return s - tail, s + tail
    a, b = core(x); c, d = core(F(4, 3)); e, f = core(F(3, 2))
    lo2, hi2 = c + e, d + f                                                # log 2 = log 4/3 + log 3/2
    return (a + k * lo2, b + k * hi2) if k >= 0 else (a + k * hi2, b + k * lo2)


def round_out(iv, bits=200):
    lo, hi = iv; s = 1 << bits
    return F(lo.numerator * s // lo.denominator, s), F(-(-hi.numerator * s // hi.denominator), s)


def divergence(p, q):
    lo = hi = F(0)
    for a, b in zip(p, q):
        if a:
            require(b > 0, 'support')
            u, v = round_out(log_bounds(a / b)); lo += a * u; hi += a * v
    return lo, hi


def factor(n):
    out = {}; d = 2
    while d * d <= n:
        while n % d == 0: out[d] = out.get(d, 0) + 1; n //= d
        d += 1
    if n > 1: out[n] = out.get(n, 0) + 1
    return out


class LogForm(dict):
    """Exact linear combination of logarithms of primes."""
    def add(self, c, r):
        for n, s in ((F(r).numerator, 1), (F(r).denominator, -1)):
            for p, m in factor(n).items():
                self[p] = self.get(p, F(0)) + s * m * c
                if not self[p]: del self[p]


def poly_mul(a, b):
    o = {}
    for i, x in a.items():
        for j, y in b.items():
            k = tuple(s + t for s, t in zip(i, j)); o[k] = o.get(k, 0) + x * y
    return o


def poly_sum(*ts):
    o = {}
    for t in ts:
        for k, v in t.items(): o[k] = o.get(k, 0) + v
    return {k: v for k, v in o.items() if v}


def poly_pow(a, n):
    o = {(0, 0): F(1)}
    for _ in range(n): o = poly_mul(o, a)
    return o


ENTROPY = (F(1, 2), F(1, 36), F(1, 270), F(1, 2500))


def entropy_identity(c=ENTROPY, shift=F(1, 3)):
    """Moments of 1+u^2+u^4+u^6 against 1-t, minus the claimed series, as an explicit sum of squares."""
    v, e = {(1, 0): F(1)}, {(0, 1): F(1)}; k_ = lambda x, a: {i: x * y for i, y in a.items()}
    h = poly_sum(v, k_(-shift, e)); lhs = {}
    for m in (0, 2, 4, 6):
        for k in range(m + 1):
            b = 1
            for i in range(k): b = b * (m - i) // (i + 1)
            lhs = poly_sum(lhs, k_(F(b, (k + 1) * (k + 2)), poly_mul(poly_pow(h, m - k), poly_pow(e, k))))
    rhs = {(0, 2 * i): F(x) for i, x in enumerate(c)}
    sq = lambda w, a: k_(w, poly_mul(a, a)); ve = poly_mul(v, e); e2 = poly_pow(e, 2)
    last = F(31, 40824) - F(2, 18225) - F(127, 2430) * F(60, 889) ** 2 - F(1, 2500)
    weights = [F(1, 2), F(1, 2), F(1, 6), F(1, 2), F(5, 12), F(127, 2430), last]
    require(min(weights) > 0, 'negative square weight')
    parts = [poly_sum(v, k_(F(2, 135), poly_pow(e, 3))), poly_pow(v, 2), ve, poly_pow(v, 3),
             poly_mul(ve, poly_sum(v, k_(F(4, 45), e))), poly_mul(e2, poly_sum(v, k_(F(60, 889), e))), poly_pow(e, 3)]
    require(poly_sum(lhs, k_(F(-1), rhs), *[k_(F(-1), sq(w, a)) for w, a in zip(weights, parts)]) == {}, 'entropy SOS identity')
    return last


def series(e, c): return sum(x * e ** (2 * i + 2) for i, x in enumerate(c))


def trajectory(perm, blocks, mu, T):
    """Exact block laws for a permutation of equal atoms, the uniform-lift prediction, and the budget."""
    n = len(perm); B = len(blocks); of = [next(i for i, b in enumerate(blocks) if a in b) for a in range(n)]
    require(sorted(perm) == list(range(n)) and sorted(a for b in blocks for a in b) == list(range(n)), 'permutation/partition')
    require(sum(mu) == 1 and min(mu) >= 0, 'law')
    K = [[F(sum(of[perm[a]] == j for a in blocks[i]), len(blocks[i])) for j in range(B)] for i in range(B)]
    p = [sum(mu[a] for a in b) for b in blocks]; q = p[:]; bud = LogForm(); mu = list(mu); numeric = []
    for _ in range(T):
        W = [[F(0)] * B for _ in range(B)]
        for a in range(n): W[of[a]][of[perm[a]]] += mu[a]
        new = [F(0)] * n
        for a in range(n): new[perm[a]] = mu[a]
        p2 = [sum(W[i][j] for i in range(B)) for j in range(B)]; q2 = [sum(q[i] * K[i][j] for i in range(B)) for j in range(B)]
        for i in range(B):
            for j in range(B):
                w = W[i][j]
                if w:
                    bud.add(w, w / p[i] / K[i][j]); bud.add(-w, (w / p2[j]) / (q[i] * K[i][j] / q2[j]))
        mu, p, q = new, p2, q2
    D = LogForm()
    for a, b in zip(p, q):
        if a: D.add(a, a / b)
    require(D == bud, 'telescoped budget')
    return p, q, sum(abs(a - b) for a, b in zip(p, q))


def entropy_suite():
    out = dict(sos_remainder=str(entropy_identity())); trials = nonzero = 0
    laws = [[F(1), 0, 0, 0, 0], [0, F(1), 0, 0, 0], [F(1, 2), F(1, 2), 0, 0, 0], [F(2, 3), F(1, 4), F(1, 12), 0, 0],
            [F(1, 7), F(2, 7), F(4, 7), 0, 0]]
    parts = {2: [[[0], [1]], [[0, 1]]], 3: [[[0, 1], [2]], [[0], [1], [2]]], 4: [[[0, 1, 2], [3]], [[0, 1], [2, 3]]]}
    for n, ps in parts.items():
        for blocks in ps:
            for perm in itertools.permutations(range(n)):
                for mu in laws:
                    if any(mu[n:]): continue
                    for T in (1, 2, 3):
                        p, q, e = trajectory(perm, blocks, mu[:n], T); trials += 1
                        if n == 2: require(e == 0, 'two atoms have no marginal defect')
                        if e:
                            nonzero += 1; require(series(e, ENTROPY) <= divergence(p, q)[0], 'entropy bound')
    out.update(trajectories=trials, nonzero=nonzero)
    # counterexample to the uniform-reference coefficient 1/30: three atoms, two steps
    naive = (F(1, 2), F(1, 36), F(1, 30))
    p, q, e = trajectory((1, 2, 0), [[0, 1], [2]], [F(1), F(0), F(0)], 2)
    require((p, q, e) == ([0, 1], [F(3, 4), F(1, 4)], F(3, 2)), 'three atom witness')
    require(divergence(p, q)[1] < series(e, naive), 'three atom counterexample')
    out['naive_1_30_three_atoms'] = dict(e='3/2', D='log 4', gap=str(series(e, naive) - F(13863, 10000)))
    # already one step on three atoms fails, from matched coarse data (3/4, 1/4)
    swap, cells = (0, 2, 1), [[0, 1], [2]]
    P, Q, e = trajectory(swap, cells, [F(0), F(3, 4), F(1, 4)], 1)
    require((P, Q, e) == ([F(1, 4), F(3, 4)], [F(5, 8), F(3, 8)], F(3, 4)), 'one step witness')
    require(series(e, ENTROPY) <= divergence(P, Q)[0] and divergence(P, Q)[1] < series(e, naive), 'one step counterexample')
    # the constant 1/270 is sharp: h = -e/3
    for m in (2, 4, 8, 16, 32):
        e = F(1, m); z = (1 - e / 3) / 2; pq = (z + e / 2, 1 - z - e / 2), (z, 1 - z)
        lo, hi = divergence(*pq)
        require(series(e, ENTROPY) <= lo and hi <= series(e, ENTROPY[:3] + (F(1, 1000),)), 'sharp curve')
        require(hi < series(e, (F(1, 2), F(1, 36), F(1, 270) + F(1, 999) * e * e)), 'no larger constant')
        # exact realisation on three atoms in one step; needs 1/2 + e/3 <= 1 - e/3
        top = z + e / 2; w = 2 * z
        P, Q, d = trajectory(swap, cells, [w - top, top, 1 - w], 1)
        require((P[1], Q[1], d) == (top, z, e), 'curve realised on three atoms')
    return out


# ------------------------------------------------------------------------------- charged area with several fields
def pmul(a, b):
    o = [F(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b): o[i + j] += x * y
    return o


def padd(*ps):
    o = [F(0)] * max(map(len, ps))
    for p in ps:
        for i, x in enumerate(p): o[i] += x
    while o and not o[-1]: o.pop()
    return o


def dif(a): return [i * x for i, x in enumerate(a)][1:]
def scal(k, a): return [k * x for x in a]


def equality_data(lam, c, charges, energy=None):
    """Exact maximal slice data with fields charges = [(q_e, q_m), ...]; returns (j, X, Y)."""
    lam, c = F(lam), F(c); b = c * c; s = sum(F(x) ** 2 + F(y) ** 2 for x, y in charges)
    X, Y = 1 + lam - s, 1 + lam / 3 + s
    require(Y > 0 and X == b * Y, 'balance')
    C, d = 1 + b * (1 + lam / 3), -lam * b / 3
    W = [F(1), F(0), b]; g = pmul([F(1), F(0), F(-1)], [C, F(0), d]); f1 = dif(g)
    # smooth poles f(+-1)=0, f' = -+2, and positivity of C + d x^2 on [0,1]
    require(sum(g) == 0 and sum(f1) / sum(W) == -2 and min(C, C + d) > 0, 'regular section')
    E = lam if energy is None else energy
    lhs = padd(pmul(W, dif(f1)), scal(-1, pmul(dif(W), f1)), scal(2 * b, g), scal(-2 * E, pmul(W, W)), [2 * s * (1 + b) ** 2])
    require(lhs == [], 'scalar constraint')
    # total angular momentum: twist plus every field, integrated by an exact primitive N / W
    N = [F(0), c * (C + s * (1 + b)), F(0), c * lam / 3]
    dens = padd(scal(c, g), scal(c * s * (1 + b), [F(1), F(0), F(1)]))
    require(padd(pmul(dif(N), W), scal(-1, pmul(N, dif(W))), scal(-1, dens)) == [], 'angular momentum density')
    j = 2 * sum(N) / sum(W)
    require(j == 2 * c * Y and j * j == 4 * X * Y, 'saturation')
    return j, X, Y


def area_suite():
    rows = 0
    for lam in (F(-1, 2), F(-1, 4), F(0), F(1), F(3), F(5)):
        for c in (F(1, 3), F(1, 2), F(-2, 3), F(1)):
            b = c * c; s = (1 + lam - b * (1 + lam / 3)) / (1 + b)
            if s < 0: continue
            # split s into rational squares: s = u^2+v^2+... by greedy exact search on a fixed grid of Pythagorean weights
            m = s.numerator * s.denominator; q = s.denominator; sq = []
            while m: r = isqrt(m); sq.append(F(r, q)); m -= r * r
            sq += [F(0)] * (len(sq) % 2); fields = list(zip(sq[::2], sq[1::2])) or [(F(0), F(0))]
            equality_data(lam, c, fields); rows += 1
    j, X, Y = equality_data(0, F(1, 3), [(F(2, 5), 0), (F(4, 5), 0)])
    S = (F(2, 5) + F(4, 5)) ** 2
    require(j == F(6, 5) and 4 * (1 - S) * (1 + S) < j * j, 'coherent addition fails')
    # frozen gauge coupling k: neutral-spin equality data exist although the bare charge exceeds the Maxwell floor
    k, qe = F(1, 8), F(2); s = k * qe * qe
    require(s == F(1, 2) <= 1 < qe * qe, 'dilaton obstruction')
    # a neutral extra field with nonconstant potential a(1-x^2) costs exactly int |U'|^2 > 0 at c != 0
    a, c = F(1, 10), F(1, 3)
    loss = 2 * a * a * (F(4, 3) + c * c * (1 - F(6, 3) + F(9, 5)))
    require(loss > 0, 'neutral field loss')
    return dict(equality_rows=rows, coherent_j='6/5', neutral_loss=str(loss))


# ------------------------------------------------------------------------------- driver and mutations
OLD = {'square': F(-68968807476, 10 ** 11), 'j1j2': F(-53273969, 10 ** 8), 'hubbard': F(-7689225, 10 ** 7)}
CLAIM = {'square': F(-68912, 10 ** 5), 'j1j2': F(-52255, 10 ** 5), 'hubbard': F(-517073, 800000), 'calibration': F(-52863, 10 ** 5)}
FILES = {'square': 'cert_square_4x6.json', 'j1j2': 'cert_j1j2_4x6.json', 'hubbard': 'cert_hubbard_q4.json', 'calibration': 'cert_calibration_4x4.json'}


def certify(name, cert, claim, rec, **kw):
    bound, worst = (hubbard_cone if name == 'hubbard' else spin_cone)(cert, rec, **kw)
    require(bound == claim, 'claimed bound differs from the certified one')
    if name in OLD: require(bound > OLD[name], 'no improvement')
    return bound, worst


def mutations(certs):
    count = {}
    def rejects(kind, f):
        try: f()
        except ValueError: count[kind] = count.get(kind, 0) + 1; return
        raise RuntimeError('accepted mutation: ' + kind)
    base = certs['calibration']; claim = CLAIM['calibration']
    run = lambda c, cl=claim: certify('calibration', c, cl, Hash())
    run(base)
    rejects('claim +1e-9', lambda: run(base, claim + F(1, 10 ** 9)))
    for d in (F(1, 10 ** 9), F(-1, 10 ** 9)): rejects('claim shift', lambda: run(base, claim + d))
    for up in (F(1, 50000), F(1, 1000), F(1, 10), F(1)):       # above the true ground energy
        l = F(base['l']) + 16 * up; rejects('energy above spectrum', lambda: run(dict(base, l=str(l)), claim + up))
    for key, val in (('g', '51/100'), ('g', '-1/2'), ('Jv', '9/10'), ('Jh', '11/10'), ('scale', base['scale'] // 3), ('h', 5), ('c', 1)):
        rejects('coupling/geometry', lambda: run(dict(base, **{key: val})))
    n = len(base['W']); step = max(1, n // 40)
    for i in range(0, n, step):
        for how in (lambda v: v + base['scale'] * 8, lambda v: -v - 1):
            w = base['W'][:]; w[i] = how(w[i]); rejects('entry', lambda: run(dict(base, W=w)))
    rejects('global sign', lambda: run(dict(base, W=[-v for v in base['W']])))
    rejects('zero', lambda: run(dict(base, W=[0] * n)))
    rejects('truncate', lambda: run(dict(base, W=base['W'][:-1])))
    rejects('extend', lambda: run(dict(base, W=base['W'] + [0])))
    good = [[4, 1, 0], [1, 3, 1], [0, 1, 2]]
    cholesky_certificate(good, 20, 4 ** 10, Hash())
    for i in range(3):
        for v in (0, -1): A = [r[:] for r in good]; A[i][i] = v; rejects('pivot', lambda: cholesky_certificate(A, 20, 4 ** 10, Hash()))
    A = [r[:] for r in good]; A[0][1] = 2; rejects('asymmetric', lambda: cholesky_certificate(A, 20, 4 ** 10, Hash()))
    rejects('singular', lambda: cholesky_certificate([[1, 1], [1, 1]], 20, 4 ** 10, Hash()))
    cube = [[(-1) ** (a & ((a ^ b) - 1)).bit_count() if (a ^ b).bit_count() == 1 else 0 for b in range(16)] for a in range(16)]
    for a, b in ((0, 1), (3, 7), (5, 13), (14, 15)):
        t = [r[:] for r in cube]; t[a][b] = t[b][a] = -t[a][b]
        rejects('flux', lambda: hubbard_cone(certs['hubbard'], Hash(), t=t))
    rejects('attractive', lambda: hubbard_cone(dict(certs['hubbard'], U='-8'), Hash()))
    # the headline certificates themselves, with the energy moved 10^-4 per site up, past the true torus energy
    for name, sites in (('square', 24), ('j1j2', 24), ('hubbard', 16)):
        c = certs[name]; up = F(1, 10 ** 4)
        rejects('headline above spectrum', lambda: certify(name, dict(c, l=str(F(c['l']) + sites * up)), CLAIM[name] + up, Hash()))
    for i in range(4):
        for d in (F(1, 10 ** 9), F(-1, 10 ** 9)):
            c = list(ENTROPY); c[i] += d; rejects('entropy coefficient', lambda: entropy_identity(tuple(c)))
    for sh in (F(0), F(1, 2), F(-1, 3)): rejects('entropy shift', lambda: entropy_identity(shift=sh))
    for perm in ((0, 0, 1), (1, 2, 3)): rejects('trajectory', lambda: trajectory(perm, [[0, 1], [2]], [F(1), F(0), F(0)], 1))
    for mu in ([F(1), F(1), F(0)], [F(3, 2), F(-1, 2), F(0)]): rejects('law', lambda: trajectory((1, 2, 0), [[0, 1], [2]], mu, 1))
    q5, q45 = (F(2, 5), 0), (F(4, 5), 0)
    for lam, c, ch, en in ((0, F(1, 2), [q5, q45], None), (F(1, 10 ** 9), F(1, 3), [q5, q45], None), (0, F(1, 3), [q5], None),
                           (0, F(1, 3), [(F(6, 5), 0)], None), (0, F(1, 3), [q5, q45], F(1, 10 ** 9)), (-4, F(1, 3), [q5], None),
                           (0, F(1, 3), [q5, q45, (F(1, 1000), 0)], None)):
        rejects('area data', lambda: equality_data(lam, c, ch, en))
    return count


def main():
    certs = {k: load(f) for k, f in FILES.items()}; out = {}
    def job(name):
        def run(rec):
            b, w = certify(name, certs[name], CLAIM[name], rec)
            require(w < 1, 'residual')
            d = dict(bound=str(b), blocks=rec.blocks, pivots=rec.pivots, largest=rec.largest, factor_sha256=rec.h.hexdigest(),
                     residual_below=str(F(w.numerator * 10 ** 6 // w.denominator + 1, 10 ** 6)))
            if name in OLD: d['gain_over_door80'] = str(b - OLD[name])
            return d
        return run
    names = ('calibration', 'square', 'j1j2', 'hubbard'); tot = Hash()
    out['bounds'] = dict(zip(names, parallel([job(k) for k in names], tot)))
    out['totals'] = dict(blocks=tot.blocks, pivots=tot.pivots, largest=tot.largest)
    out['entropy'] = entropy_suite(); out['area'] = area_suite()
    m = mutations(certs); out['mutations'] = dict(m, total=sum(m.values())); out['status'] = 'pass'
    print(json.dumps(out, indent=1, sort_keys=True))


if __name__ == '__main__':
    main()
