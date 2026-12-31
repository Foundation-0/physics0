#!/usr/bin/env python3
"""Independent exact-rational recheck of the 20 Kagome / Kitaev-Heisenberg enclosures.

Pure standard library. No floating point anywhere in the certificate path, no assert
statements, no import of candidate code. All operators are expanded into the Pauli
basis (linearly independent), so the plane identity is checked as an exact operator
identity per translation class. Positivity is certified by Fraction LDL^T on symmetry
blocks that this script derives and validates itself.

Only the Kitaev-integral cross-check (section K) uses decimal arithmetic; it is a
high-precision numerical comparison, not part of any certificate.
"""
import json
import sys
from decimal import Decimal, getcontext
from fractions import Fraction as F
from itertools import combinations, product
from multiprocessing import get_context
from pathlib import Path

SNAP = Path(__file__).resolve().parent / "certificates"


class AuditError(Exception):
    pass


def need(cond, msg):
    if not cond:
        raise AuditError(msg)


# ---------------------------------------------------------------- geometry
# Triangular coordinates, |(x, y)|^2 = x^2 + x y + y^2.
def norm2(p):
    return p[0] * p[0] + p[0] * p[1] + p[1] * p[1]


def rot60(p):
    return (-p[1], p[0] + p[1])


def refl(p):
    return (p[1], p[0])


def point_group():
    """12 isometries fixing the origin: R^k and R^k o M, as functions on Z^2."""
    ops = []
    for m in (False, True):
        for k in range(6):
            def g(p, k=k, m=m):
                q = refl(p) if m else p
                for _ in range(k):
                    q = rot60(q)
                return q
            ops.append(g)
    return ops


G12 = point_group()
for _g in G12:
    for _v in ((1, 0), (0, 1), (2, -1), (3, 5)):
        need(norm2(_g(_v)) == norm2(_v), "point group isometry")
need(len({tuple(g(v) for v in ((1, 0), (0, 1))) for g in G12}) == 12, "12 distinct ops")


def is_kagome_site(p):
    return p[0] % 2 == 1 or p[1] % 2 == 1


def is_honey_site(p):
    return (p[0] - p[1]) % 3 != 0


def kagome_canon_shift(p):
    return (-2 * (p[0] // 2), -2 * (p[1] // 2))


def honey_canon_shift(p):
    # translations are exactly {t : t_x = t_y mod 3}; send p to ((x-y) mod 3, 0)
    r = (p[0] - p[1]) % 3
    t = (r - p[0], -p[1])
    need((t[0] - t[1]) % 3 == 0, "honeycomb translation")
    return t


SHELL1 = [d for d in product(range(-3, 4), repeat=2) if norm2(d) == 1]
SHELL3 = [d for d in product(range(-3, 4), repeat=2) if norm2(d) == 3]
need(len(SHELL1) == 6 and len(SHELL3) == 6, "shell sizes")


def half(shell):
    return [d for d in shell if d > (0, 0)]


HONEY_AXIS_DIRS = {(1, 0): 0, (0, -1): 1, (-1, 1): 2}  # x, y, z bonds from A sites


def honey_axis_of_line(d):
    for v, a in HONEY_AXIS_DIRS.items():
        if d == v or d == (-v[0], -v[1]):
            return a
    raise AuditError("not a honeycomb bond direction")


def honey_axis_perm(g):
    perm = tuple(honey_axis_of_line(g(v)) for v, a in sorted(HONEY_AXIS_DIRS.items(), key=lambda t: t[1]))
    need(sorted(perm) == [0, 1, 2], "axis permutation")
    return perm


# ------------------------------------------------------------ Pauli algebra
# A Pauli word is a sorted tuple of (site, axis) with distinct sites, axis 0,1,2 = X,Y,Z.
def add_to(dic, key, val):
    if val:
        v = dic.get(key, 0) + val
        if v:
            dic[key] = v
        else:
            dic.pop(key, None)


def word_mul_disjoint(a, b):
    need(not ({s for s, _ in a} & {s for s, _ in b}), "disjoint product")
    return tuple(sorted(a + b))


def swap_pauli(i, j):
    """P_ij = (I + XX + YY + ZZ)/2 as {word: coeff}."""
    out = {(): F(1, 2)}
    for a in range(3):
        out[tuple(sorted(((i, a), (j, a))))] = F(1, 2)
    return out


def op_mul_disjoint(A, B):
    out = {}
    for wa, ca in A.items():
        for wb, cb in B.items():
            add_to(out, word_mul_disjoint(wa, wb), ca * cb)
    return out


# --------------------------------------------------------- certificate I/O
def strict_load(path):
    def hook(pairs):
        d = {}
        for k, v in pairs:
            need(k not in d, "duplicate key")
            d[k] = v
        return d

    def bad(tok):
        raise AuditError("non-integer token " + tok)

    return json.loads(path.read_bytes(), object_pairs_hook=hook, parse_float=bad, parse_constant=bad)


def as_int(x):
    need(type(x) is int, "integer expected")
    return x


def as_frac(pair):
    need(type(pair) is list and len(pair) == 2, "fraction pair")
    p, q = as_int(pair[0]), as_int(pair[1])
    need(q > 0, "positive denominator")
    return F(p, q)


TARGETS = ([("kagome", F(1), F(k, 20)) for k in (-2, 0, 1, 2, 3, 4, 5)]
           + [("kh", F(1), F(k)) for k in (-16, -8, -4, -3, -2, -1, 0, 2, 4, 8, 16)]
           + [("kh", F(0), F(k)) for k in (-1, 1)])


def fname(t):
    lat, a, b = t
    return "%s_%d_%d_%d.json" % (lat, a, b.numerator, b.denominator)


# ------------------------------------------------------------ patch model
def patch_group_perms(sites, name):
    """Patch expansion group per the stated format: inversion about the centroid and,
    for star/bow/halo, the mirror (x, y) -> (x + y, -y) about the centroid."""
    n = len(sites)
    cx = sum(F(p[0]) for p in sites) / n
    cy = sum(F(p[1]) for p in sites) / n
    idx = {p: i for i, p in enumerate(sites)}

    def perm_of(f):
        out = []
        for p in sites:
            q = f(p)
            need(q in idx, "patch map leaves patch")
            out.append(idx[q])
        return tuple(out)

    def inv(p):
        q = (2 * cx - p[0], 2 * cy - p[1])
        need(q[0].denominator == 1 and q[1].denominator == 1, "integral inversion")
        return (int(q[0]), int(q[1]))

    def mir(p):
        # mirror (u, v) -> (u + v, -v) in coordinates relative to centroid
        u, v = p[0] - cx, p[1] - cy
        q = (u + v + cx, -v + cy)
        need(q[0].denominator == 1 and q[1].denominator == 1, "integral mirror")
        return (int(q[0]), int(q[1]))

    gens = [perm_of(inv)]
    if name in ("star", "bow", "halo"):
        gens.append(perm_of(mir))
    group = {tuple(range(n))}
    frontier = list(group)
    while frontier:
        new = []
        for p in frontier:
            for g in gens:
                q = tuple(g[p[i]] for i in range(n))
                if q not in group:
                    group.add(q)
                    new.append(q)
        frontier = new
    return sorted(group)


def build_patch(lat, raw):
    """Return (name, sites, floor, T as Pauli dict over local indices, raw words)."""
    need(type(raw) is dict and set(raw) == {"name", "sites", "floor", "terms", "blocks"}, "patch fields")
    name = raw["name"]
    sites = []
    for p in raw["sites"]:
        need(type(p) is list and len(p) == 2, "site")
        sites.append((as_int(p[0]), as_int(p[1])))
    need(len(set(sites)) == len(sites), "distinct sites")
    ok = is_kagome_site if lat == "kagome" else is_honey_site
    need(all(ok(p) for p in sites), "sites on lattice")
    floor = as_int(raw["floor"])
    group = patch_group_perms(sites, name)
    n = len(sites)
    T = {}
    seen = set()
    for item in raw["terms"]:
        need(type(item) is list and len(item) == 2, "term")
        c = as_int(item[0])
        need(c != 0, "nonzero coefficient")
        word = item[1]
        if lat == "kagome":
            pairs = []
            for e in word:
                need(type(e) is list and len(e) == 2, "swap")
                i, j = as_int(e[0]), as_int(e[1])
                need(0 <= i < n and 0 <= j < n and i != j, "swap index")
                pairs.append((min(i, j), max(i, j)))
            need(1 <= len(pairs) <= 2, "1 or 2 swaps")
            flat = [k for pr in pairs for k in pr]
            need(len(set(flat)) == len(flat), "disjoint swaps")
            images = {tuple(sorted(tuple(sorted((g[i], g[j]))) for i, j in pairs)) for g in group}
            for im in images:
                need(im not in seen, "repeated image")
                seen.add(im)
                op = {(): F(1)}
                for i, j in im:
                    op = op_mul_disjoint(op, swap_pauli(i, j))
                for w, v in op.items():
                    add_to(T, w, c * v)
        else:
            w = []
            for e in word:
                need(type(e) is list and len(e) == 2, "pauli factor")
                s, a = as_int(e[0]), as_int(e[1])
                need(0 <= s < n and 0 <= a < 3, "pauli index")
                w.append((s, a))
            need(len({s for s, _ in w}) == len(w), "distinct sites in word")
            images = {tuple(sorted((g[s], a) for s, a in w)) for g in group}
            for im in images:
                need(im not in seen, "repeated image")
                seen.add(im)
                add_to(T, im, F(c))
    return name, sites, floor, T


# ---------------------------------------------------------- plane identity
def plane_identity(lat, J1, J2, sites_T_list, C, D):
    ncell = 3 if lat == "kagome" else 2
    canon_shift = kagome_canon_shift if lat == "kagome" else honey_canon_shift

    def canon(word):
        if not word:
            return ()
        p0 = min(s for s, _ in word)
        t = canon_shift(p0)
        return tuple(sorted(((s[0] + t[0], s[1] + t[1]), a) for s, a in word))

    lhs = {}
    for sites, T in sites_T_list:
        for g in G12:
            perm = honey_axis_perm(g) if lat == "kh" else (0, 1, 2)
            pos = [g(p) for p in sites]
            for w, c in T.items():
                lw = canon(tuple((pos[s], perm[a]) for s, a in w))
                add_to(lhs, lw, F(ncell, 12) * c)
    add_to(lhs, (), F(ncell) * C)
    rhs = {}
    if lat == "kagome":
        basis = [(1, 0), (0, 1), (1, 1)]
        nb = [0, 0]
        for p in basis:
            for k, shell in enumerate((SHELL1, SHELL3)):
                for d in half(shell):
                    q = (p[0] + d[0], p[1] + d[1])
                    if not is_kagome_site(q):
                        continue
                    nb[k] += 1
                    coup = J1 if k == 0 else J2
                    for a in range(3):
                        add_to(rhs, canon(tuple(sorted(((p, a), (q, a))))), D * coup / 4)
        need(nb == [6, 6], "kagome bond count per cell")
    else:
        p = (1, 0)
        for d, gamma in HONEY_AXIS_DIRS.items():
            q = (p[0] + d[0], p[1] + d[1])
            need(is_honey_site(q) and (q[0] - q[1]) % 3 == 2, "A-B bond")
            for a in range(3):
                add_to(rhs, canon(tuple(sorted(((p, a), (q, a))))),
                       D * (J1 + (J2 if a == gamma else 0)) / 4)
    keys = set(lhs) | set(rhs)
    bad = [k for k in keys if lhs.get(k, 0) != rhs.get(k, 0)]
    need(not bad, "plane identity residual on %d classes" % len(bad))
    return len(lhs)


# ------------------------------------------------------------- positivity
def apply_word(lat_word, z):
    """Pauli word (local indices) on basis state z: returns (z', sign); bit 1 = spin down."""
    flip = 0
    sgn = 1
    ny = 0
    for s, a in lat_word:
        b = (z >> s) & 1
        if a == 0:
            flip |= 1 << s
        elif a == 1:
            flip |= 1 << s
            ny += 1
            if b:
                sgn = -sgn
        else:
            if b:
                sgn = -sgn
    need(ny % 2 == 0, "odd Y count gives non-real entries")
    if ny % 4 == 2:
        sgn = -sgn
    return z ^ flip, sgn


def commutes_su2(T):
    """[T, sum X_i] = 0 and [T, sum Z_i] = 0 checked symbolically in the Pauli basis."""
    # sigma_a sigma_b = delta + i eps_abc sigma_c ; [P, Q_k] for single-site Q.
    eps = {(0, 1): (2, 1), (1, 0): (2, -1), (1, 2): (0, 1), (2, 1): (0, -1), (2, 0): (1, 1), (0, 2): (1, -1)}
    for gen in (0, 2):
        out = {}
        for w, c in T.items():
            for idx, (s, a) in enumerate(w):
                if a == gen:
                    continue
                # [sigma_a, sigma_gen] = 2 i eps_{a gen c} sigma_c ; track 2*eps as integer weight
                cc, sg = eps[(a, gen)]
                nw = w[:idx] + ((s, cc),) + w[idx + 1:]
                add_to(out, nw, 2 * sg * c)
        if out:
            return False
    return True


def ldl_psd(M):
    """Exact Fraction LDL^T on symmetric M (upper triangle used). Returns (psd, rank)."""
    n = len(M)
    for i in range(n):
        for j in range(i):
            need(M[i][j] == M[j][i], "symmetric block")
    A = [[F(x) for x in row] for row in M]
    rank = 0
    for k in range(n):
        p = A[k][k]
        if p < 0:
            return False, rank
        rk = A[k]
        if p == 0:
            if any(rk[j] != 0 for j in range(k + 1, n)):
                return False, rank
            continue
        rank += 1
        for i in range(k + 1, n):
            l = rk[i]
            if not l:
                continue
            l = l / p
            Ai = A[i]
            for j in range(i, n):
                x = rk[j]
                if x:
                    Ai[j] -= l * x
    return True, rank


def blocks_for_patch(lat, name, sites, T, floor):
    """Return list of integer symmetric matrices (M - floor*Gram) covering the spectrum."""
    n = len(sites)
    iso = lat == "kagome" or name == "halo"
    if iso:
        need(commutes_su2(T), "SU(2) invariance")
    # global spin-flip symmetries: prod X always commutes (each word has even #Y+#Z),
    # prod Z commutes (even #X+#Y).  Check per word.
    for w in T:
        cnt = [0, 0, 0]
        for _, a in w:
            cnt[a] += 1
        need((cnt[1] + cnt[2]) % 2 == 0 and (cnt[0] + cnt[1]) % 2 == 0, "global flips commute")
    ops = [(w, c) for w, c in T.items() if w != ()]
    ident = T.get((), F(0))
    # exact common scale (swap products carry 1/2, 1/4 in the Pauli basis); PSD is scale-free
    scale = 1
    for c in [c for _, c in ops] + [ident]:
        while (c * scale).denominator != 1:
            scale *= 2
    need(scale in (1, 2, 4), "unexpected denominators")
    ops = [(w, int(c * scale)) for w, c in ops]
    ident = int(ident * scale)
    floor = floor * scale
    # spatial symmetries: patch permutations under which T is invariant (pure relabel)
    group = patch_group_perms(sites, name)
    inv_perms = []
    for g in group:
        img = {}
        for w, c in T.items():
            add_to(img, tuple(sorted((g[s], a) for s, a in w)), c)
        if img == T:
            inv_perms.append(g)
    need(len(inv_perms) == len(group), "T invariant under its expansion group")
    full = (1 << n) - 1
    use_flip = n % 2 == 0
    gens = [g for g in group if g != tuple(range(n))]
    # minimal generating set of the elementary abelian group
    chosen = []
    span = {tuple(range(n))}
    for g in gens:
        need(all(g[g[i]] == i for i in range(n)), "involution")
        if g in span:
            continue
        chosen.append(("perm", g))
        span = span | {tuple(g[h[i]] for i in range(n)) for h in span}
    for (_, a) in chosen:
        for (_, b) in chosen:
            need(all(a[b[i]] == b[a[i]] for i in range(n)), "commuting generators")
    if use_flip:
        chosen.append(("flip", None))
    k = len(chosen)

    def act(gen, z):
        kind, g = gen
        if kind == "flip":
            return z ^ full
        out = 0
        for i in range(n):
            if (z >> i) & 1:
                out |= 1 << g[i]
        return out

    elems = []
    for bitsel in range(1 << k):
        elems.append(bitsel)

    def act_elem(e, z):
        for t in range(k):
            if (e >> t) & 1:
                z = act(chosen[t], z)
        return z

    if iso:
        subspaces = [[z for z in range(1 << n) if bin(z).count("1") == n // 2]]
    else:
        subspaces = [[z for z in range(1 << n) if bin(z).count("1") % 2 == par] for par in (0, 1)]
    out = []
    total = 0
    for S in subspaces:
        Sset = set(S)
        orbit_of = {}
        orbits = []
        for z in S:
            if z in orbit_of:
                continue
            imgs = {}
            for e in elems:
                y = act_elem(e, z)
                need(y in Sset, "subspace closed under group")
                imgs.setdefault(y, []).append(e)
            oid = len(orbits)
            orbits.append((z, imgs))
            for y in imgs:
                orbit_of[y] = oid
        for chi in range(1 << k):
            def ch(e):
                return -1 if bin(e & chi).count("1") % 2 else 1
            vecs = []
            for z, imgs in orbits:
                stab = imgs[z]
                if any(ch(e) == -1 for e in stab):
                    continue
                vec = {}
                for y, es in imgs.items():
                    sg = {ch(e) for e in es}
                    need(len(sg) == 1, "consistent character")
                    vec[y] = sg.pop()
                vecs.append((z, vec))
            if not vecs:
                continue
            idx = {z: i for i, (z, _) in enumerate(vecs)}
            m = len(vecs)
            M = [[0] * m for _ in range(m)]
            for b, (zb, vb) in enumerate(vecs):
                w = {}
                for s, sb in vb.items():
                    for word, c in ops:
                        y, sg = apply_word(word, s)
                        w[y] = w.get(y, 0) + c * sg * sb
                    w[s] = w.get(s, 0) + ident * sb - floor * sb
                # T v_b must lie in the chi-isotypic span: check every coordinate
                for y, val in w.items():
                    if not val:
                        continue
                    need(y in orbit_of, "image inside subspace")
                    zr = orbits[orbit_of[y]][0]
                    need(zr in idx, "component on annihilated orbit")
                    a = idx[zr]
                    need(vecs[a][1][y] * val == w.get(zr, 0), "isotypic consistency")
                for a, (za, va) in enumerate(vecs):
                    M[a][b] = len(va) * w.get(za, 0)
            out.append(M)
            total += m
    need(total == sum(len(S) for S in subspaces), "blocks cover the subspace")
    return out


def psd_job(args):
    key, M = args
    ok, rank = ldl_psd(M)
    return key, ok, rank, len(M)


# --------------------------------------------------------------- tiles (U)
def tile_energy(lat, tile):
    """Return (E1, E2) per spin with H = J1*H1 + J2*H2 (kagome) or J*H_J + K*H_K (kh)."""
    need(type(tile) is dict and set(tile) == {"period", "sites", "parity", "amplitudes"}, "tile fields")
    lx, ly = as_int(tile["period"][0]), as_int(tile["period"][1])
    need(lx > 0 and ly > 0, "periods")
    sites = [(as_int(p[0]), as_int(p[1])) for p in tile["sites"]]
    nb = 3 if lat == "kagome" else 2
    n = nb * lx * ly
    need(len(sites) == n and len(set(sites)) == n, "tile size")
    par = as_int(tile["parity"])
    need(par in (0, 1), "parity")
    amps = tile["amplitudes"]
    need(type(amps) is list and all(type(a) is int for a in amps), "integer amplitudes")

    def resid(p):
        if lat == "kagome":
            need(is_kagome_site(p), "kagome site")
            b = (p[0] % 2, p[1] % 2)
            i, j = (p[0] - b[0]) // 2, (p[1] - b[1]) // 2
            return (i % lx, j % ly, b)
        need(is_honey_site(p), "honeycomb site")
        base = (1, 0) if (p[0] - p[1]) % 3 == 1 else (-1, 0)
        dx, dy = p[0] - base[0], p[1] - base[1]
        need((dy - dx) % 3 == 0, "cell")
        j = (dy - dx) // 3
        i = dx + j
        return (i % lx, j % ly, base)

    res = {}
    for k, p in enumerate(sites):
        r = resid(p)
        need(r not in res, "tile transversal")
        res[r] = k
    full = (1 << n) - 1
    psi = {}
    if lat == "kagome":
        states = [z for z in range(1 << n) if bin(z).count("1") == n // 2]
        half_n = len(states) // 2
        need(len(amps) == half_n, "kagome amplitude count")
        need(par == (n // 2) % 2, "kagome parity convention")
        for kk in range(half_n):
            z = states[kk]
            need(states[len(states) - 1 - kk] == full ^ z, "complement ordering")
            psi[z] = amps[kk]
            psi[full ^ z] = (-1) ** par * amps[kk]
    else:
        states = [z for z in range(1 << n) if bin(z).count("1") % 2 == par]
        need(len(amps) == len(states), "kh amplitude count")
        for z, a in zip(states, amps):
            psi[z] = a
    psi = {z: a for z, a in psi.items() if a}
    B = sum(a * a for a in psi.values())
    need(B > 0, "nonzero state")
    # single-site moments <X>, <Y>, <Z> times B
    mx, my, mz = [0] * n, [0] * n, [0] * n
    for i in range(n):
        m = 1 << i
        for z, a in psi.items():
            b = psi.get(z ^ m, 0)
            mx[i] += a * b
            # <psi|Y_i|psi> = sum conj(c_{z^m}) c_z i (-1)^{z_i}; real states -> imaginary part only
            my[i] += a * b * (1 if (z >> i) & 1 == 0 else -1)
            mz[i] += a * a * (1 if (z >> i) & 1 == 0 else -1)
        need(mx[i] == 0, "X moment vanishes")
        # Y moment is i * my / B; for a real state it must vanish to be Hermitian-consistent
        need(my[i] == 0, "Y moment vanishes")

    def corr(i, j):
        m = (1 << i) | (1 << j)
        xx = yy = zz = 0
        for z, a in psi.items():
            s = 1 if (((z >> i) ^ (z >> j)) & 1) == 0 else -1
            b = psi.get(z ^ m, 0)
            xx += a * b
            yy += -s * a * b
            zz += s * a * a
        return (F(xx, B), F(yy, B), F(zz, B))

    E = [F(0), F(0)]
    nbonds = [0, 0, 0, 0]
    for k, p in enumerate(sites):
        if lat == "kagome":
            dirs = [(d, 0) for d in half(SHELL1)] + [(d, 1) for d in half(SHELL3)]
        else:
            if (p[0] - p[1]) % 3 != 1:
                continue
            dirs = [(d, g) for d, g in HONEY_AXIS_DIRS.items()]
        for d, typ in dirs:
            q = (p[0] + d[0], p[1] + d[1])
            if lat == "kagome" and not is_kagome_site(q):
                continue
            k2 = res[resid(q)]
            if sites[k2] == q:
                c = corr(k, k2)
                nbonds[0] += 1
            else:
                c = (F(0), F(0), F(mz[k] * mz[k2], B * B))
                nbonds[1] += 1
            if lat == "kagome":
                E[typ] += sum(c) / 4
            else:
                E[0] += sum(c) / 4
                E[1] += c[typ] / 4
    expect = 12 * lx * ly if lat == "kagome" else 3 * lx * ly
    need(nbonds[0] + nbonds[1] == expect, "tile bond count")
    return E[0] / n, E[1] / n, nbonds[0], nbonds[1]


# ------------------------------------------------------- Klein transformation
def klein_check():
    """Rotation Z^i X^h (pi rotations = Pauli conjugations) on cell (i, h). On every
    bond in a window: gamma component keeps sign, the other two flip."""
    def cell_of(p):
        base = (1, 0) if (p[0] - p[1]) % 3 == 1 else (-1, 0)
        dx, dy = p[0] - base[0], p[1] - base[1]
        j = (dy - dx) // 3
        return dx + j, j

    def rot(p):
        i, h = cell_of(p)
        return {(0, 0): None, (1, 0): 2, (0, 1): 0, (1, 1): 1}[(i % 2, h % 2)]  # Z^i X^h; ZX = Y

    def sign(r, a):
        return 1 if r is None or r == a else -1

    checked = 0
    for i, h in product(range(-4, 5), repeat=2):
        p = (1 + i - h, 0 + i + 2 * h)
        need((p[0] - p[1]) % 3 == 1, "A site")
        for d, gam in HONEY_AXIS_DIRS.items():
            q = (p[0] + d[0], p[1] + d[1])
            for a in range(3):
                s = sign(rot(p), a) * sign(rot(q), a)
                need(s == (1 if a == gam else -1), "Klein sign pattern")
            checked += 1
    # Consequence: J S.S + K S^g S^g -> -J S.S + (K + 2J) S^g S^g on every bond.
    for J, K in ((F(1), F(-2)), (F(3, 7), F(5)), (F(-2), F(1, 3))):
        for gam in range(3):
            before = [J + (K if a == gam else 0) for a in range(3)]
            after = [(1 if a == gam else -1) * before[a] for a in range(3)]
            Jp, Kp = -J, K + 2 * J
            need(after == [Jp + (Kp if a == gam else 0) for a in range(3)], "Klein map")
    return checked


# ------------------------------------------------- Kitaev integral (numeric)
def kitaev_numeric(prec=60):
    """e* = -(1/8) * mean |1 + e^{iu} + e^{iv}| by elliptic-E (AGM) inner average and
    tanh-sinh outer quadrature split at the kink t = pi/3. Decimal, not a proof."""
    getcontext().prec = prec + 20
    one = Decimal(1)

    eps0 = Decimal(10) ** (-(prec + 15))

    def pi_dec():
        # Machin
        def arctan_inv(x):
            x = Decimal(x)
            s, t, k, x2 = Decimal(0), one / x, 0, x * x
            while True:
                term = t / (2 * k + 1)
                if abs(term) < eps0:
                    break
                s += term if k % 2 == 0 else -term
                t /= x2
                k += 1
            return s
        return 16 * arctan_inv(5) - 4 * arctan_inv(239)

    PI = pi_dec()
    eps = Decimal(10) ** (-(prec + 10))

    def cos(x):
        s, t, k = Decimal(0), one, 0
        while abs(t) > eps:
            s += t
            k += 2
            t = -t * x * x / ((k - 1) * k)
        return s

    def sinh_cosh(x):
        ex = x.exp()
        return (ex - 1 / ex) / 2, (ex + 1 / ex) / 2

    def ellE_mean(r):
        # mean over v of |r + e^{iv}| = (2/pi)(1+r) E(k), k = 2 sqrt(r)/(1+r)
        if r == 0:
            return one
        k = 2 * r.sqrt() / (1 + r)
        kp = abs(1 - r) / (1 + r)
        a, b = one, kp
        csum = k * k / 2
        pw = Decimal("0.5")
        while abs(a - b) > eps:
            c = (a - b) / 2
            a, b = (a + b) / 2, (a * b).sqrt()
            pw *= 2
            csum += pw * c * c
        K = PI / (2 * a)
        E = K * (1 - csum)
        return 2 / PI * (1 + r) * E

    def f(t):
        return ellE_mean(abs(2 * cos(t)))

    def tanh_sinh(lo, hi, level):
        h = Decimal(1) / (2 ** level)
        mid, rad = (lo + hi) / 2, (hi - lo) / 2
        total = Decimal(0)
        kk = 0
        while True:
            x = kk * h
            sh, chh = sinh_cosh(x)
            u = PI / 2 * sh
            su, cu = sinh_cosh(u)
            th = su / cu
            w = PI / 2 * chh / (cu * cu)
            if w < eps:
                break
            for sgn in ((1,) if kk == 0 else (1, -1)):
                total += w * f(mid + sgn * rad * th)
            kk += 1
        return total * h * rad

    vals = []
    for level in (5, 6, 7):
        I = tanh_sinh(Decimal(0), PI / 3, level) + tanh_sinh(PI / 3, PI / 2, level)
        vals.append(-(I * 2 / PI) / 8)
    return vals


# ------------------------------------------------------------------- main
def certificate(target):
    lat, a, b = target
    obj = strict_load(SNAP / fname(target))
    need(set(obj) == {"model", "exchange", "scale", "constant", "lower", "upper", "patches", "tile"}, "fields")
    need(obj["model"] == lat, "model")
    labels = ("J1", "J2") if lat == "kagome" else ("J", "K")
    need(set(obj["exchange"]) == set(labels), "exchange labels")
    need((as_frac(obj["exchange"][labels[0]]), as_frac(obj["exchange"][labels[1]])) == (a, b), "exchange")
    D = as_int(obj["scale"])
    need(D == 10 ** 7, "scale")
    C = F(as_int(obj["constant"]))
    L = as_frac(obj["lower"])
    U = as_frac(obj["upper"])
    patches = [build_patch(lat, p) for p in obj["patches"]]
    need(L == (C + sum(p[2] for p in patches)) / D, "L = (C + sum floors)/D")
    classes = plane_identity(lat, a, b, [(p[1], p[3]) for p in patches], C, D)
    E1, E2, intra, cross = tile_energy(lat, obj["tile"])
    Ucalc = a * E1 + b * E2
    need(Ucalc == U, "recomputed U equals stored upper")
    need(L <= U, "L <= U")
    mats = []
    for pi_, (name, sites, floor, T) in enumerate(patches):
        for bi, M in enumerate(blocks_for_patch(lat, name, sites, T, floor)):
            mats.append(((fname(target), pi_, name, bi), M))
    return {"file": fname(target), "L": L, "U": U, "E": (E1, E2), "classes": classes,
            "patches": [(p[0], len(p[1]), p[2], len(p[3])) for p in patches],
            "tile_bonds": (intra, cross)}, mats


def dec(q, places):
    s = -1 if q < 0 else 1
    m = abs(q) * 10 ** places
    r = (m.numerator * 2 + m.denominator) // (2 * m.denominator)  # nearest, ties away
    v = s * r
    return ("-" if v < 0 else "") + str(abs(v) // 10 ** places) + "." + str(abs(v) % 10 ** places).zfill(places)


def main():
    ctx = get_context("fork")
    with ctx.Pool(14) as pool:
        res = pool.map(certificate, TARGETS, chunksize=1)
        jobs = [m for _, ms in res for m in ms]
        jobs.sort(key=lambda t: -len(t[1]))
        psd = pool.map(psd_job, jobs, chunksize=1)
    rank_by_file = {}
    for key, ok, rank, dim in psd:
        need(ok, "PSD failure in %r" % (key,))
        r = rank_by_file.setdefault(key[0], [0, 0, 0])
        r[0] += 1
        r[1] += rank
        r[2] += dim
    print("INDEPENDENT RECHECK (Pauli-basis plane identity, Fraction LDL^T, exact tile U)")
    rows = {}
    for (info, _), t in zip(res, TARGETS):
        nb, rk, dm = rank_by_file[info["file"]]
        rows[t] = info
        print("PASS %-20s L=%s U=%s width=%s classes=%d blocks=%d rank=%d/%d tile_bonds=%d+%d patches=%s"
              % (info["file"], info["L"], info["U"], info["U"] - info["L"], info["classes"], nb, rk, dm,
                 info["tile_bonds"][0], info["tile_bonds"][1],
                 ",".join("%s:%d:%d" % (p[0], p[1], p[2]) for p in info["patches"])))
        print("     L~%s U~%s E=(%s, %s)" % (dec(info["L"], 9), dec(info["U"], 9), info["E"][0], info["E"][1]))
    print("PSD blocks certified: %d (all PSD)" % len(psd))
    klein = rows[("kh", F(1), F(-2))]
    need(klein["L"] == klein["U"] == F(-3, 8), "Klein equality")
    print("PASS Klein point (1,-2): L = U = -3/8 exactly; bond sign pattern on %d bonds" % klein_check())
    vals = kitaev_numeric()
    print("Kitaev e* (tanh-sinh levels 5,6,7):")
    for v in vals:
        print("   %s" % format(v, ".40f"))
    need(abs(vals[-1] - vals[-2]) < Decimal(10) ** -35, "quadrature convergence")
    estar = F(str(+vals[-1].quantize(Decimal(10) ** -40)))
    need(F(-1968246546939868, 10 ** 16) <= estar <= F(-1968246546939867, 10 ** 16), "Kitaev interval")
    for t in (("kh", F(0), F(-1)), ("kh", F(0), F(1))):
        need(rows[t]["L"] <= estar <= rows[t]["U"], "pure Kitaev bracket")
    print("PASS Kitaev value inside [-0.1968246546939868, -0.1968246546939867] and inside both pure-point enclosures")
    # (1,-1) margin against 2 e*
    m = rows[("kh", F(1), F(-1))]["L"] - 2 * estar
    print("(1,-1) margin L - 2e* = %s" % dec(m, 10))
    # Kagome split-shell baseline B(q) with anchor A, and per-point tie anchors
    A = F(-445996, 10 ** 6)
    for t in TARGETS[:7]:
        q = t[2]
        Bq = A * (1 + q) if q >= 0 else A + q / 2
        L = rows[t]["L"]
        tie = (L / (1 + q)) if q >= 0 else L - q / 2
        print("kagome q=%s B=%s L-B=%s tie_anchor=%s" % (q, dec(Bq, 9), dec(L - Bq, 9), dec(tie, 9)))
    # continuous interval maxima
    print("Continuous-enclosure maximum widths (exact, shown to 9 places):")
    kag = [t for t in TARGETS if t[0] == "kagome"]
    kh1 = sorted([t for t in TARGETS if t[0] == "kh" and t[1] == 1], key=lambda t: t[2])
    lines_k = [rows[t]["E"] for t in kag]
    lines_h = [rows[t]["E"] for t in TARGETS if t[0] == "kh"]

    def maxgap(r, s, Lr, Ls, lines):
        # lines: list of (a, b) giving a + b x; envelope min; check endpoints & intersections
        knots = {r, s}
        for (a1, b1), (a2, b2) in combinations(lines, 2):
            if b1 != b2:
                x = (a2 - a1) / (b1 - b2)
                if r < x < s:
                    knots.add(x)
        best = None
        for x in sorted(knots):
            up = min(a_ + b_ * x for a_, b_ in lines)
            lo = ((s - x) * Lr + (x - r) * Ls) / (s - r)
            need(lo <= up, "interval enclosure nonempty")
            if best is None or up - lo > best[0]:
                best = (up - lo, x)
        return best

    for seq, lines, label in ((sorted(kag, key=lambda t: t[2]), lines_k, "kagome q"), (kh1, lines_h, "KH K")):
        for t1, t2 in zip(seq, seq[1:]):
            g, x = maxgap(t1[2], t2[2], rows[t1]["L"], rows[t2]["L"], lines)
            print("  %s [%s, %s]: max width %s at %s" % (label, t1[2], t2[2], dec(g, 9), dec(x, 6)))
    for sgn in (1, -1):
        p0 = rows[("kh", F(0), F(sgn))]["L"]
        p16 = rows[("kh", F(1), F(16 * sgn))]["L"] / 16
        chart = [(sgn * b_, a_) for a_, b_ in lines_h]
        g, x = maxgap(F(0), F(1, 16), p0, p16, chart)
        print("  KH J at K=%+d [0, 1/16]: max width %s at %s" % (sgn, dec(g, 9), dec(x, 6)))
    print("DONE independent recheck: 20/20 certificates")


if __name__ == "__main__":
    try:
        main()
    except AuditError as e:
        print("FAIL", e)
        sys.exit(1)
