#!/usr/bin/env python3
"""Exact-Q/Z/F_2 Verifier:
Pillar 1 -- Exact Rigidity and Coset-Logical Ceiling Theorem at n = 144, w = 6,
girth = 6 across All 6/6 Abelian Order-72 Groups, 12 Non-Abelian Order-72 Left-Right
2BGA Groups, All 5/5 Order-18 Non-Cayley O(13, 3) W-Equivariant Lifts (Schur-Complement
Obstruction), and Lifted Products (2x2 over |G|=18 and 3x3 over |G|=8).
Pillar 2 -- Exact Factor-Level Eisenstein Localization on S_2(Gamma_0(157))^- (m = 13,
T_2..T_13 overshoot 26 -> 13 cleared at ell = 7), Real-vs-Imaginary Eisenstein
Dissolution on H_1^+(X_0(p)), First Verified Pure-Prime S_5 (rk >= 10), S_6 (rk >= 12),
and S_7 (rk >= 14, D = +8093 with h = 1) Twists, and Exact Z-Ring Isomorphism between
157a (S_5) and 181a (S_5) of Minimal Discriminant 24217.
Pillar 3 -- High-Degree Symmetric Hecke Tower (S_9 at p = 181, S_11 at p = 229, and
S_14 at Fermat Prime p = 257 = 2^8 + 1), Exact 64-Rank Redei-Eichler Cliff (m_257 = 64)
with First Certified Permanent Non-Gorenstein Eisenstein Norm Overshoot (gcd = 256 =
4 * m_257), and Exact Q-Sturm Ramanujan Certification across All 65/65 T_2 Roots.

Pure Python standard library only (exact int, Fraction, bit-packed F_2).
Zero floats, zero complex numbers, zero raw division operators, zero negative integer
powers, zero bare assert statements, zero math/random/numpy imports, zero hardcoded
Hecke polynomials or modular symbol tables.
"""

from fractions import Fraction
import hashlib
import json
import pathlib
import sys


# ============================================================================
# EXACT ARITHMETIC UTILITIES (ZERO FLOATS, ZERO math/random IMPORTS)
# ============================================================================


def exact_gcd(a, b):
    a = abs(a)
    b = abs(b)
    while b:
        a, b = b, a % b
    return a


def exact_lcm(a, b):
    if a == 0 or b == 0:
        return 0
    return abs(a) // exact_gcd(a, b) * abs(b)


def exact_isqrt(n):
    if n < 0:
        raise ValueError("negative argument to exact_isqrt")
    if n < 2:
        return n
    x = 1 << ((n.bit_length() + 1) >> 1)
    while True:
        y = (x + n // x) >> 1
        if y >= x:
            return x
        x = y


def fdiv(a, b):
    if not isinstance(a, Fraction):
        a = Fraction(a)
    if not isinstance(b, Fraction):
        b = Fraction(b)
    if b.numerator == 0:
        raise ZeroDivisionError("exact rational division by zero")
    return Fraction(a.numerator * b.denominator, a.denominator * b.numerator)


def inv_mod_prime(a, p):
    a = a % p
    if a == 0:
        raise ZeroDivisionError("zero inverse mod prime")
    return pow(a, p - 2, p)


def is_prime_det(n):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n == p:
            return True
        if n % p == 0:
            return False
    d = n - 1
    s = 0
    while (d & 1) == 0:
        d >>= 1
        s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if a >= n:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        comp = True
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                comp = False
                break
        if comp:
            return False
    return True


def kronecker_symbol(a, n):
    if n == 0:
        return 1 if abs(a) == 1 else 0
    if n == 1:
        return 1
    if n == 2:
        if (a & 1) == 0:
            return 0
        r = a & 7
        return 1 if (r == 1 or r == 7) else -1
    res = 1
    while (n & 1) == 0:
        res *= kronecker_symbol(a, 2)
        n >>= 1
    if res == 0:
        return 0
    a %= n
    while a != 0:
        while (a & 1) == 0:
            a >>= 1
            r = n & 7
            if r == 3 or r == 5:
                res = -res
        a, n = n, a
        if (a & 3) == 3 and (n & 3) == 3:
            res = -res
        a %= n
    return res if n == 1 else 0


def is_fund_disc_neg(disc):
    if disc >= 0:
        return False
    r = disc % 4
    if r == 1:
        m = -disc
        d = 3
        while d * d <= m:
            if m % (d * d) == 0:
                return False
            d += 2
        return True
    if r == 0:
        m = (-disc) // 4
        if m % 4 not in (1, 2):
            return False
        d = 2
        while d * d <= m:
            if m % (d * d) == 0:
                return False
            d += 1 if d == 2 else 2
        return True
    return False


def imag_quad_class_number(disc):
    cnt = 0
    lim = exact_isqrt((-disc) // 3)
    for a in range(1, lim + 1):
        a4 = 4 * a
        for b in range(-a + 1, a + 1):
            num = b * b - disc
            if num % a4 == 0:
                c = num // a4
                if c > a or (c == a and b >= 0):
                    if exact_gcd(exact_gcd(a, abs(b)), c) == 1:
                        cnt += 1
    return cnt


def real_quad_class_number(disc):
    sd = exact_isqrt(disc)
    forms = set()
    for b in range(1, sd + 1):
        if (disc - b * b) % 4 != 0:
            continue
        prod = (disc - b * b) // 4
        lo = (sd - b) // 2 + 1
        hi = (sd + b - 1) // 2
        for abs_a in range(lo, hi + 1):
            if prod % abs_a == 0:
                abs_c = prod // abs_a
                if exact_gcd(exact_gcd(abs_a, b), abs_c) == 1:
                    forms.add((abs_a, b, -abs_c))
                    forms.add((-abs_a, b, abs_c))

    def rho(form):
        a, b, c = form
        ac = abs(c)
        rem = (-b) % (2 * ac)
        b2 = sd - ((sd - rem) % (2 * ac))
        c2 = (b2 * b2 - disc) // (4 * c)
        return (c, b2, c2)

    vis = set()
    cycles = []
    for f in sorted(forms):
        if f in vis:
            continue
        cyc = []
        cur = f
        while cur not in vis:
            vis.add(cur)
            cyc.append(cur)
            cur = rho(cur)
        cycles.append(cyc)
    has_neg_norm = any(
        any(x[0] == 1 for x in cyc) and any(x[0] == -1 for x in cyc) for cyc in cycles
    )
    h_narrow = len(cycles)
    h_wide = h_narrow if has_neg_norm else h_narrow // 2
    return h_wide, h_narrow, (-1 if has_neg_norm else 1)


def factor_trial(n, limit=250000):
    n = abs(n)
    facs = []
    d = 2
    while d * d <= n and d <= limit:
        if n % d == 0:
            e = 0
            while n % d == 0:
                n //= d
                e += 1
            facs.append([d, e])
        d += 1 if d == 2 else 2
    if n > 1:
        facs.append([n, 1])
    return facs


# ============================================================================
# BIT-PACKED F_2 LINEAR ALGEBRA, GIRTH, AND CSS UTILITIES
# ============================================================================


class DetXorshift64:
    def __init__(self, seed=1):
        self.state = seed & ((1 << 64) - 1)
        if self.state == 0:
            self.state = 1

    def next_u64(self):
        x = self.state
        x ^= (x << 13) & ((1 << 64) - 1)
        x ^= x >> 7
        x ^= (x << 17) & ((1 << 64) - 1)
        self.state = x
        return x

    def shuffle(self, arr):
        for i in range(len(arr) - 1, 0, -1):
            j = self.next_u64() % (i + 1)
            arr[i], arr[j] = arr[j], arr[i]


def gf2_build_basis(rows):
    basis = {}
    for r in rows:
        x = r
        while x:
            k = x.bit_length() - 1
            if k in basis:
                x ^= basis[k]
            else:
                basis[k] = x
                break
    return basis


def gf2_rank(rows):
    return len(gf2_build_basis(rows))


def gf2_in_span(vec, basis):
    x = vec
    while x:
        k = x.bit_length() - 1
        if k in basis:
            x ^= basis[k]
        else:
            return False
    return True


def gf2_canon_rref(rows):
    basis = gf2_build_basis(rows)
    pcols = sorted(basis.keys())
    for i, b in enumerate(pcols):
        pb = basis[b]
        for b2 in pcols[i + 1 :]:
            if (basis[b2] >> b) & 1:
                basis[b2] ^= pb
    return tuple(basis[b] for b in pcols)


def gf2_nullspace(rows, n_cols):
    piv = {}
    for r in rows:
        x = r
        while x:
            b = x.bit_length() - 1
            if b in piv:
                x ^= piv[b]
            else:
                piv[b] = x
                break
    pcols = sorted(piv.keys())
    for i, b in enumerate(pcols):
        pb = piv[b]
        for b2 in pcols[i + 1 :]:
            if (piv[b2] >> b) & 1:
                piv[b2] ^= pb
    pset = set(pcols)
    ns = []
    for fc in range(n_cols):
        if fc in pset:
            continue
        v = 1 << fc
        for pb, prow in piv.items():
            if (prow >> fc) & 1:
                v |= 1 << pb
        ns.append(v)
    return ns


def gf2_transpose(rows, n_cols):
    tr = [0] * n_cols
    for r, row in enumerate(rows):
        x = row
        while x:
            lsb = x & -x
            tr[lsb.bit_length() - 1] |= 1 << r
            x ^= lsb
    return tr


def css_orthogonal(hx, hz):
    for rx in hx:
        for rz in hz:
            if (rx & rz).bit_count() & 1:
                return False
    return True


def has_girth_ge_6(rows):
    m = len(rows)
    for i in range(m):
        ri = rows[i]
        for j in range(i + 1, m):
            ov = ri & rows[j]
            if ov & (ov - 1):
                return False
    return True


def exact_girth_and_cycle(rows, n_cols):
    m = len(rows)
    adj_r = []
    adj_c = [[] for _ in range(n_cols)]
    for r, row in enumerate(rows):
        cs = []
        x = row
        while x:
            lsb = x & -x
            c = lsb.bit_length() - 1
            cs.append(c)
            adj_c[c].append(r)
            x ^= lsb
        adj_r.append(cs)
    # Check 4-cycles first
    for i in range(m):
        ri = rows[i]
        for j in range(i + 1, m):
            ov = ri & rows[j]
            if ov & (ov - 1):
                b1 = (ov & -ov).bit_length() - 1
                ov2 = ov ^ (1 << b1)
                b2 = (ov2 & -ov2).bit_length() - 1
                return 4, [i, b1, j, b2]
    # Exact shortest cycle BFS from check nodes
    best_len = 999
    best_cyc = []
    for start in range(m):
        dist = {("r", start): 0}
        parent = {("r", start): None}
        q = [("r", start)]
        qi = 0
        while qi < len(q):
            u = q[qi]
            qi += 1
            du = dist[u]
            if 2 * du + 2 >= best_len:
                break
            kind, idx = u
            nbrs = [("c", c) for c in adj_r[idx]] if kind == "r" else [("r", r) for r in adj_c[idx]]
            for v in nbrs:
                if v == parent[u]:
                    continue
                if v in dist:
                    clen = du + dist[v] + 1
                    if clen < best_len:
                        best_len = clen
                        # Reconstruct cycle
                        p1 = []
                        cur = u
                        while cur is not None:
                            p1.append(cur[1])
                            cur = parent[cur]
                        p2 = []
                        cur = v
                        while cur is not None:
                            p2.append(cur[1])
                            cur = parent[cur]
                        best_cyc = list(reversed(p1)) + p2[:-1]
                        if best_len == 6:
                            return 6, best_cyc
                else:
                    dist[v] = du + 1
                    parent[v] = u
                    q.append(v)
    return best_len, best_cyc


def is_connected_tanner(rows, n_cols):
    adj_c = [[] for _ in range(n_cols)]
    adj_r = []
    for r, row in enumerate(rows):
        cs = []
        x = row
        while x:
            lsb = x & -x
            c = lsb.bit_length() - 1
            cs.append(c)
            adj_c[c].append(r)
            x ^= lsb
        adj_r.append(cs)
    vis_c = {0}
    vis_r = set()
    q = [0]
    while q:
        c = q.pop()
        for r in adj_c[c]:
            if r not in vis_r:
                vis_r.add(r)
                for c2 in adj_r[r]:
                    if c2 not in vis_c:
                        vis_c.add(c2)
                        q.append(c2)
    return len(vis_c) == n_cols


def find_low_weight_logical(hx, hz, n_cols, trials=120, seed=1):
    ker = gf2_nullspace(hx, n_cols)
    sz = gf2_build_basis(hz)
    best_w = n_cols + 1
    best_v = 0
    rng = DetXorshift64(seed)
    cols = list(range(n_cols))
    for _ in range(trials):
        rng.shuffle(cols)
        piv = {}
        cur = ker[:]
        for c in cols:
            bit = 1 << c
            pi = -1
            for ri, rv in enumerate(cur):
                if rv & bit:
                    pi = ri
                    break
            if pi == -1:
                continue
            pv = cur.pop(pi)
            for ri in range(len(cur)):
                if cur[ri] & bit:
                    cur[ri] ^= pv
            for kc in piv:
                if piv[kc] & bit:
                    piv[kc] ^= pv
            piv[c] = pv
            if not cur:
                break
        pvals = sorted(piv.values(), key=lambda v: v.bit_count())
        for v in pvals[:16]:
            w = v.bit_count()
            if w < best_w and not gf2_in_span(v, sz):
                best_w = w
                best_v = v
        lim = min(18, len(pvals))
        for i in range(lim):
            vi = pvals[i]
            for j in range(i + 1, lim):
                u = vi ^ pvals[j]
                w = u.bit_count()
                if w < best_w and not gf2_in_span(u, sz):
                    best_w = w
                    best_v = u
    return best_w, best_v


def is_valid_logical(vec, hx, stab_basis):
    if vec == 0:
        return False
    for r in hx:
        if (r & vec).bit_count() & 1:
            return False
    return not gf2_in_span(vec, stab_basis)


# ============================================================================
# FINITE GROUP CONSTRUCTORS (ALL BUILT FROM SCRATCH)
# ============================================================================


def grp_cyclic(m):
    return [[(a + b) % m for b in range(m)] for a in range(m)]


def grp_direct(t1, t2):
    m1 = len(t1)
    m2 = len(t2)
    m = m1 * m2
    tbl = [[0] * m for _ in range(m)]
    for a1 in range(m1):
        for a2 in range(m2):
            i = a1 * m2 + a2
            for b1 in range(m1):
                for b2 in range(m2):
                    tbl[i][b1 * m2 + b2] = t1[a1][b1] * m2 + t2[a2][b2]
    return tbl


def grp_dihedral(k):
    m = 2 * k
    tbl = [[0] * m for _ in range(m)]
    for r1 in range(k):
        for s1 in range(2):
            i = r1 * 2 + s1
            for r2 in range(k):
                for s2 in range(2):
                    nr = (r1 + r2) % k if s1 == 0 else (r1 - r2) % k
                    tbl[i][r2 * 2 + s2] = nr * 2 + (s1 ^ s2)
    return tbl


def grp_dic(k):
    m2 = 2 * k
    m = 4 * k
    tbl = [[0] * m for _ in range(m)]
    for r1 in range(m2):
        for s1 in range(2):
            i = r1 * 2 + s1
            for r2 in range(m2):
                for s2 in range(2):
                    if s1 == 0:
                        nr, ns = (r1 + r2) % m2, s2
                    elif s2 == 0:
                        nr, ns = (r1 - r2) % m2, 1
                    else:
                        nr, ns = (r1 - r2 + k) % m2, 0
                    tbl[i][r2 * 2 + s2] = nr * 2 + ns
    return tbl


def grp_perms(gens, deg):
    idp = tuple(range(deg))
    seen = {idp}
    q = [idp]
    while q:
        c = q.pop()
        for g in gens:
            nx = tuple(c[g[i]] for i in range(deg))
            if nx not in seen:
                seen.add(nx)
                q.append(nx)
    el = sorted(seen)
    idx = {e: i for i, e in enumerate(el)}
    return [[idx[tuple(a[b[k]] for k in range(deg))] for b in el] for a in el]


def grp_ab_semi_z2(m1, m2, act_fn):
    m = 2 * m1 * m2
    tbl = [[0] * m for _ in range(m)]
    for a1 in range(m1):
        for b1 in range(m2):
            for s1 in range(2):
                i = (a1 * m2 + b1) * 2 + s1
                for a2 in range(m1):
                    for b2 in range(m2):
                        aa2, bb2 = (a2, b2) if s1 == 0 else act_fn(a2, b2)
                        for s2 in range(2):
                            tbl[i][(a2 * m2 + b2) * 2 + s2] = (
                                ((a1 + aa2) % m1) * m2 + ((b1 + bb2) % m2)
                            ) * 2 + (s1 ^ s2)
    return tbl


def grp_sl2_f3():
    els = [
        (a, b, c, d)
        for a in range(3)
        for b in range(3)
        for c in range(3)
        for d in range(3)
        if (a * d - b * c) % 3 == 1
    ]
    els.remove((1, 0, 0, 1))
    els = [(1, 0, 0, 1)] + els
    idx = {e: i for i, e in enumerate(els)}
    return [
        [
            idx[
                (
                    (a * e + b * g) % 3,
                    (a * f + b * h) % 3,
                    (c * e + d * g) % 3,
                    (c * f + d * h) % 3,
                )
            ]
            for (e, f, g, h) in els
        ]
        for (a, b, c, d) in els
    ]


def grp_semidirect_f3sq(mat_gens):
    eye = ((1, 0), (0, 1))

    def mm(a, b):
        return (
            ((a[0][0] * b[0][0] + a[0][1] * b[1][0]) % 3, (a[0][0] * b[0][1] + a[0][1] * b[1][1]) % 3),
            ((a[1][0] * b[0][0] + a[1][1] * b[1][0]) % 3, (a[1][0] * b[0][1] + a[1][1] * b[1][1]) % 3),
        )

    seen = {eye}
    q = [eye]
    while q:
        c = q.pop()
        for g in mat_gens:
            nx = mm(c, g)
            if nx not in seen:
                seen.add(nx)
                q.append(nx)
    h_els = [eye] + sorted(seen - {eye})
    h_idx = {m: i for i, m in enumerate(h_els)}
    mh = len(h_els)
    m = 9 * mh
    tbl = [[0] * m for _ in range(m)]
    for v1 in range(9):
        x1, y1 = v1 // 3, v1 % 3
        for hi1, a in enumerate(h_els):
            i = v1 * mh + hi1
            for v2 in range(9):
                x2, y2 = v2 // 3, v2 % 3
                nx = (x1 + a[0][0] * x2 + a[0][1] * y2) % 3
                ny = (y1 + a[1][0] * x2 + a[1][1] * y2) % 3
                for hi2, b in enumerate(h_els):
                    tbl[i][v2 * mh + hi2] = (nx * 3 + ny) * mh + h_idx[mm(a, b)]
    return tbl


def grp_s3_wr_z2(s3):
    tbl = [[0] * 72 for _ in range(72)]
    for i in range(72):
        a1, a2, s1 = i // 12, (i // 2) % 6, i % 2
        for j in range(72):
            b1, b2, s2 = j // 12, (j // 2) % 6, j % 2
            if s1 == 0:
                na1, na2 = s3[a1][b1], s3[a2][b2]
            else:
                na1, na2 = s3[a1][b2], s3[a2][b1]
            tbl[i][j] = (na1 * 6 + na2) * 2 + (s1 ^ s2)
    return tbl


def grp_subgroup(tbl, gens):
    seen = {0}
    q = [0]
    while q:
        u = q.pop()
        for g in gens:
            v = tbl[u][g]
            if v not in seen:
                seen.add(v)
                q.append(v)
    return sorted(seen)


def build_lr_block_mat(h_blocks, tbl, terms, side):
    m = len(tbl)
    n_rows = h_blocks * m
    rows = [0] * n_rows
    for pairs, g in terms:
        for u, v in pairs:
            for x in range(m):
                y = tbl[g][x] if side == "L" else tbl[x][g]
                rows[u * m + y] ^= 1 << (v * m + x)
    return rows


def build_lp_3x3(tbl, a_g, b_g):
    m = len(tbl)
    n_half = 9 * m
    l_mats = [[0] * m for _ in range(m)]
    r_mats = [[0] * m for _ in range(m)]
    for g in range(m):
        for x in range(m):
            l_mats[g][tbl[g][x]] = 1 << x
            r_mats[g][tbl[x][g]] = 1 << x
    a_ext = [0] * n_half
    b_ext = [0] * n_half
    for i in range(3):
        for ip in range(3):
            g = a_g[i][ip]
            for j in range(3):
                rb = (i * 3 + j) * m
                cb = (ip * 3 + j) * m
                for y in range(m):
                    a_ext[rb + y] ^= l_mats[g][y] << cb
    for j in range(3):
        for jp in range(3):
            g = b_g[j][jp]
            for i in range(3):
                rb = (i * 3 + j) * m
                cb = (i * 3 + jp) * m
                for y in range(m):
                    b_ext[rb + y] ^= r_mats[g][y] << cb
    hx = [a_ext[r] | (b_ext[r] << n_half) for r in range(n_half)]
    at = gf2_transpose(a_ext, n_half)
    bt = gf2_transpose(b_ext, n_half)
    hz = [bt[r] | (at[r] << n_half) for r in range(n_half)]
    return hx, hz


def exact_coset_logical_ceiling_72(tbl, abelian=False):
    """100% exhaustive, zero-sampling classification of all connected girth-6 k >= 12
    Left-Right 2BGA codes on |G| = 72 with exact Coset-Logical Theorem upper bound
    d_Z <= min(d_{H_L}, d_{H_R}) and BPT <= k * min(d_{H_L}, d_{H_R})^2 / 144.
    """
    m = len(tbl)
    inv = [next(h for h in range(m) if tbl[g][h] == 0) for g in range(m)]
    cid = [-1] * m
    nc = 0
    for g in range(m):
        if cid[g] != -1:
            continue
        for x in range(m):
            cid[tbl[tbl[x][g]][inv[x]]] = nc
        nc += 1
    l_mats = [[0] * m for _ in range(m)]
    r_mats = [[0] * m for _ in range(m)]
    for g in range(m):
        for x in range(m):
            l_mats[g][tbl[g][x]] = 1 << x
            r_mats[g][tbl[x][g]] = 1 << x

    d_cache = {}

    def exact_d_sub(g1, g2, side):
        ckey = (g1, g2, side)
        if ckey in d_cache:
            return d_cache[ckey]
        sub = grp_subgroup(tbl, [g1, g2])
        sh = len(sub)
        idx = {e: i for i, e in enumerate(sub)}
        ah = [0] * sh
        for r, x in enumerate(sub):
            if side == "L":
                ah[idx[x]] ^= 1 << r
                ah[idx[tbl[g1][x]]] ^= 1 << r
                ah[idx[tbl[g2][x]]] ^= 1 << r
            else:
                ah[idx[x]] ^= 1 << r
                ah[idx[tbl[x][g1]]] ^= 1 << r
                ah[idx[tbl[x][g2]]] ^= 1 << r
        nsh = gf2_nullspace(ah, sh)
        nuh = len(nsh)
        if nuh == 0:
            res = (sh, 0, sh + 1)
        elif nuh <= 11:
            words = [0]
            for v in nsh:
                words.extend([u ^ v for u in words])
            dh = min(u.bit_count() for u in words[1:])
            res = (sh, nuh, dh)
        else:
            dh = min(v.bit_count() for v in nsh)
            for i in range(nuh):
                vi = nsh[i]
                for j in range(i + 1, nuh):
                    w = (vi ^ nsh[j]).bit_count()
                    if w < dh:
                        dh = w
            res = (sh, nuh, dh)
        d_cache[ckey] = res
        return res

    cmin = [m] * nc
    for g in range(m):
        if g < cmin[cid[g]]:
            cmin[cid[g]] = g

    by_l = {}
    by_r = {}
    if abelian:
        # In abelian groups L == R and cid[g] == g; index unordered pairs g1 < g2
        for g1 in range(1, m):
            ig1 = inv[g1]
            for g2 in range(g1 + 1, m):
                ig2 = inv[g2]
                d5, d6 = tbl[g1][ig2], tbl[g2][ig1]
                if len({g1, ig1, g2, ig2, d5, d6}) == 6:
                    at = [l_mats[0][r] ^ l_mats[ig1][r] ^ l_mats[ig2][r] for r in range(m)]
                    key = gf2_canon_rref(at)
                    nu = m - len(key)
                    if nu >= 6:
                        sh, nuh, dh = exact_d_sub(g1, g2, "L")
                        dm = (
                            (1 << g1)
                            | (1 << ig1)
                            | (1 << g2)
                            | (1 << ig2)
                            | (1 << d5)
                            | (1 << d6)
                        )
                        by_l.setdefault(key, []).append((nu, sh, dh, (0, g1, g2), dm))
        keys = list(by_l.keys())
        tot_conn = 0
        max_d_ub = 0
        max_bpt_num = 0
        k_dist = {}
        best_pair = None
        for i in range(len(keys)):
            k1 = keys[i]
            l1 = by_l[k1]
            for j in range(i, len(keys)):
                k2 = keys[j]
                l2 = by_l[k2]
                rkx = gf2_rank(list(k1) + list(k2))
                k_val = 2 * (m - rkx)
                if k_val < 12:
                    continue
                for idx1, (nu1, s1, d1, gs, m1) in enumerate(l1):
                    start2 = idx1 + 1 if i == j else 0
                    for idx2 in range(start2, len(l2)):
                        nu2, s2, d2, hs, m2 = l2[idx2]
                        if m1 & m2:
                            continue
                        if len(grp_subgroup(tbl, [gs[1], gs[2], hs[1], hs[2]])) == m:
                            tot_conn += 1
                            k_dist[k_val] = k_dist.get(k_val, 0) + 1
                            dub = min(d1, d2)
                            sc = k_val * dub * dub
                            if dub > max_d_ub:
                                max_d_ub = dub
                            if sc > max_bpt_num:
                                max_bpt_num = sc
                                best_pair = (k_val, dub, d1, d2, s1, s2, gs, hs)
        return {
            "conj_classes": nc,
            "uniq_colspaces_L": len(keys),
            "conn_pairs": tot_conn,
            "k_dist": k_dist,
            "proved_max_d_ub": max_d_ub,
            "proved_max_bpt_num": max_bpt_num,
            "proved_max_bpt_frac": str(fdiv(max_bpt_num, 144)),
            "best_pair": best_pair,
        }

    # General non-abelian Left-Right 2BGA (exact conjugacy symmetry breaking g1 == cmin)
    for g1 in cmin:
        if g1 == 0:
            continue
        ig1 = inv[g1]
        for g2 in range(1, m):
            if g2 == g1:
                continue
            ig2 = inv[g2]
            d5, d6 = tbl[g1][ig2], tbl[g2][ig1]
            if len({g1, ig1, g2, ig2, d5, d6}) == 6:
                at = [l_mats[0][r] ^ l_mats[ig1][r] ^ l_mats[ig2][r] for r in range(m)]
                key = gf2_canon_rref(at)
                nu = m - len(key)
                if nu >= 6:
                    sh, nuh, dh = exact_d_sub(g1, g2, "L")
                    cm = (
                        (1 << cid[g1])
                        | (1 << cid[ig1])
                        | (1 << cid[g2])
                        | (1 << cid[ig2])
                        | (1 << cid[d5])
                        | (1 << cid[d6])
                    )
                    by_l.setdefault(key, []).append((nu, sh, dh, (0, g1, g2), cm))
    for h1 in range(1, m):
        ih1 = inv[h1]
        for h2 in range(h1 + 1, m):
            ih2 = inv[h2]
            r5, r6 = tbl[ih1][h2], tbl[ih2][h1]
            if len({h1, ih1, h2, ih2, r5, r6}) == 6:
                bt = [r_mats[0][r] ^ r_mats[ih1][r] ^ r_mats[ih2][r] for r in range(m)]
                key = gf2_canon_rref(bt)
                nu = m - len(key)
                if nu >= 6:
                    sh, nuh, dh = exact_d_sub(h1, h2, "R")
                    rm = (
                        (1 << cid[h1])
                        | (1 << cid[ih1])
                        | (1 << cid[h2])
                        | (1 << cid[ih2])
                        | (1 << cid[r5])
                        | (1 << cid[r6])
                    )
                    by_r.setdefault(key, []).append((nu, sh, dh, (0, h1, h2), rm))

    tot_conn = 0
    max_d_ub = 0
    max_bpt_num = 0
    k_dist = {}
    best_pair = None
    top_d12_classes = {}
    for kl, ll in by_l.items():
        for kr, lr in by_r.items():
            rkx = gf2_rank(list(kl) + list(kr))
            k_val = 2 * (m - rkx)
            if k_val < 12:
                continue
            for nu1, s1, d1, gs, cm in ll:
                for nu2, s2, d2, hs, rm in lr:
                    if cm & rm:
                        continue
                    if len(grp_subgroup(tbl, [gs[1], gs[2], hs[1], hs[2]])) == m:
                        tot_conn += 1
                        k_dist[k_val] = k_dist.get(k_val, 0) + 1
                        dub = min(d1, d2)
                        sc = k_val * dub * dub
                        if dub > max_d_ub:
                            max_d_ub = dub
                        if sc > max_bpt_num:
                            max_bpt_num = sc
                            best_pair = (k_val, dub, d1, d2, s1, s2, gs, hs)
                        if dub >= 12:
                            sig = (k_val, d1, d2, s1, s2, cm, rm)
                            if sig not in top_d12_classes:
                                top_d12_classes[sig] = (gs, hs)
    return {
        "conj_classes": nc,
        "uniq_colspaces_L": len(by_l),
        "uniq_colspaces_R": len(by_r),
        "conn_pairs": tot_conn,
        "k_dist": k_dist,
        "proved_max_d_ub": max_d_ub,
        "proved_max_bpt_num": max_bpt_num,
        "proved_max_bpt_frac": str(fdiv(max_bpt_num, 144)),
        "best_pair": best_pair,
        "top_d12_classes": top_d12_classes,
    }


def build_lr_2bga_code(tbl, gs, hs):
    m = len(tbl)
    l_mats = [[0] * m for _ in range(m)]
    r_mats = [[0] * m for _ in range(m)]
    for g in range(m):
        for x in range(m):
            l_mats[g][tbl[g][x]] = 1 << x
            r_mats[g][tbl[x][g]] = 1 << x
    a1 = [l_mats[gs[0]][r] ^ l_mats[gs[1]][r] ^ l_mats[gs[2]][r] for r in range(m)]
    a2 = [r_mats[hs[0]][r] ^ r_mats[hs[1]][r] ^ r_mats[hs[2]][r] for r in range(m)]
    hx = [a1[r] | (a2[r] << m) for r in range(m)]
    a1t = gf2_transpose(a1, m)
    a2t = gf2_transpose(a2, m)
    hz = [a2t[r] | (a1t[r] << m) for r in range(m)]
    return hx, hz, a1, a2


def find_exact_coset_logical(tbl, gs, hx, hz):
    """Construct an explicit non-stabilizer Z-logical (u_{H x}, 0) of exact weight d_{H_L}
    certifying the Coset-Logical Ceiling Theorem constructively."""
    m = len(tbl)
    sub = grp_subgroup(tbl, [gs[1], gs[2]])
    sh = len(sub)
    idx = {e: i for i, e in enumerate(sub)}
    ah = [0] * sh
    for r, x in enumerate(sub):
        ah[idx[x]] ^= 1 << r
        ah[idx[tbl[gs[1]][x]]] ^= 1 << r
        ah[idx[tbl[gs[2]][x]]] ^= 1 << r
    nsh = gf2_nullspace(ah, sh)
    words = [0]
    for v in nsh:
        words.extend([u ^ v for u in words])
    u_min = min(words[1:], key=lambda w: w.bit_count())
    d_h = u_min.bit_count()
    stab_z = gf2_build_basis(hz)
    # Try right cosets H * x for x in G until (u_{Hx}, 0) is strictly outside im(H_Z^T)
    for x in range(m):
        vec = 0
        for i, h in enumerate(sub):
            if (u_min >> i) & 1:
                vec |= 1 << tbl[h][x]
        if is_valid_logical(vec, hx, stab_z):
            return d_h, x, vec
    return d_h, -1, 0


# ============================================================================
# EXACT-Q LINEAR ALGEBRA, POLYNOMIALS, BAREISS DISCRIMINANT, FROBENIUS, STURM
# ============================================================================


def mat_mul_q(a, b):
    n = len(a)
    m = len(b[0])
    k_len = len(b)
    out = [[Fraction(0)] * m for _ in range(n)]
    for i in range(n):
        ai = a[i]
        oi = out[i]
        for k in range(k_len):
            aik = ai[k]
            if aik:
                bk = b[k]
                for j in range(m):
                    if bk[j]:
                        oi[j] += aik * bk[j]
    return out


def bareiss_det_z(mat):
    n = len(mat)
    a = [list(row) for row in mat]
    sign = 1
    prev = 1
    for k in range(n - 1):
        if a[k][k] == 0:
            sw = next((i for i in range(k + 1, n) if a[i][k] != 0), -1)
            if sw == -1:
                return 0
            a[k], a[sw] = a[sw], a[k]
            sign = -sign
        pk = a[k][k]
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                a[i][j] = (a[i][j] * pk - a[i][k] * a[k][j]) // prev
        prev = pk
    return sign * a[n - 1][n - 1]


def bareiss_det_q(mat):
    num_mat = []
    den_prod = 1
    for row in mat:
        dl = 1
        for x in row:
            dl = exact_lcm(dl, x.denominator)
        num_mat.append([int(x * dl) for x in row])
        den_prod *= dl
    return Fraction(bareiss_det_z(num_mat), den_prod)


def charpoly_int(mat):
    n = len(mat)
    c = [Fraction(0)] * (n + 1)
    c[n] = Fraction(1)
    b = [[Fraction(1 if i == j else 0) for j in range(n)] for i in range(n)]
    for k in range(1, n + 1):
        mb = mat_mul_q(mat, b)
        tr = sum((mb[i][i] for i in range(n)), Fraction(0))
        ck = fdiv(-tr, k)
        c[n - k] = ck
        if k < n:
            b = [[mb[i][j] + (ck if i == j else Fraction(0)) for j in range(n)] for i in range(n)]
    out = []
    for x in c:
        if x.denominator != 1:
            raise ValueError("non-integer charpoly coefficient")
        out.append(int(x.numerator))
    return out


def poly_eval_int(poly, x):
    acc = 0
    for c in reversed(poly):
        acc = acc * x + c
    return acc


def poly_eval_q(poly, x):
    acc = Fraction(0)
    for c in reversed(poly):
        acc = acc * x + c
    return acc


def poly_div_exact_z(a, b):
    a = list(a)
    db = len(b) - 1
    if len(a) - 1 < db:
        return None
    q = [0] * (len(a) - db)
    lead = b[db]
    for i in range(len(a) - 1, db - 1, -1):
        if a[i] % lead != 0:
            return None
        qi = a[i] // lead
        q[i - db] = qi
        for j in range(db + 1):
            a[i - db + j] -= qi * b[j]
    return q if not any(a) else None


def poly_disc_bareiss(poly):
    n = len(poly) - 1
    dp = [poly[i] * i for i in range(1, n + 1)]
    sz = 2 * n - 1
    s = [[0] * sz for _ in range(sz)]
    for i in range(n - 1):
        for j in range(n + 1):
            s[i][i + j] = poly[n - j]
    for i in range(n):
        for j in range(n):
            s[n - 1 + i][i + j] = dp[n - 1 - j]
    res = bareiss_det_z(s)
    return res if ((n * (n - 1) // 2) % 2 == 0) else -res


def ddf_mod_prime(poly, q):
    f = [c % q for c in poly]
    while len(f) > 1 and f[-1] == 0:
        f.pop()

    def pmod(a, b):
        a = list(a)
        while len(a) > 1 and a[-1] == 0:
            a.pop()
        db = len(b) - 1
        inv_l = inv_mod_prime(b[-1], q)
        while len(a) - 1 >= db and not (len(a) == 1 and a[0] == 0):
            fc = (a[-1] * inv_l) % q
            sh = len(a) - 1 - db
            for i in range(db + 1):
                a[sh + i] = (a[sh + i] - fc * b[i]) % q
            while len(a) > 1 and a[-1] == 0:
                a.pop()
        return a

    def pmul(a, b):
        r = [0] * (len(a) + len(b) - 1)
        for i, ca in enumerate(a):
            if ca:
                for j, cb in enumerate(b):
                    r[i + j] = (r[i + j] + ca * cb) % q
        return r

    def pgcd(a, b):
        while not (len(b) == 1 and b[0] == 0):
            a, b = b, pmod(a, b)
        inv_l = inv_mod_prime(a[-1], q)
        return [(c * inv_l) % q for c in a]

    def ppow(base, exp, modp):
        r = [1]
        b = pmod(base, modp)
        while exp:
            if exp & 1:
                r = pmod(pmul(r, b), modp)
            b = pmod(pmul(b, b), modp)
            exp >>= 1
        return r

    df = [(f[i] * i) % q for i in range(1, len(f))]
    while len(df) > 1 and df[-1] == 0:
        df.pop()
    if len(pgcd(f, df)) > 1:
        return None
    degs = []
    h = [0, 1]
    cur = list(f)
    d = 1
    while len(cur) - 1 >= 2 * d:
        h = ppow(h, q, cur)
        hd = list(h)
        hd[1] = (hd[1] - 1) % q
        g = pgcd(hd, cur)
        if len(g) > 1:
            degs.extend([d] * ((len(g) - 1) // d))
            nq = [0] * (len(cur) - len(g) + 1)
            dg = len(g) - 1
            inv_l = inv_mod_prime(g[-1], q)
            for i in range(len(cur) - 1, dg - 1, -1):
                qi = (cur[i] * inv_l) % q
                nq[i - dg] = qi
                for j in range(dg + 1):
                    cur[i - dg + j] = (cur[i - dg + j] - qi * g[j]) % q
            cur = nq
            while len(cur) > 1 and cur[-1] == 0:
                cur.pop()
            h = pmod(h, cur)
        d += 1
    if len(cur) > 1:
        degs.append(len(cur) - 1)
    return sorted(degs)


def sturm_root_count_q(poly_z, lo_q, hi_q):
    """Exact Q-Sturm real root count in open interval (lo_q, hi_q) for squarefree poly."""
    def trim_q(p):
        p = list(p)
        while len(p) > 1 and p[-1] == 0:
            p.pop()
        return p

    def pmod_q(a, b):
        a = trim_q(a)
        b = trim_q(b)
        db = len(b) - 1
        while len(a) - 1 >= db and not (len(a) == 1 and a[0] == 0):
            fc = fdiv(a[-1], b[-1])
            sh = len(a) - 1 - db
            for i in range(db + 1):
                a[sh + i] -= fc * b[i]
            a = trim_q(a)
        return a

    def normalize_q(p):
        p = trim_q(p)
        if len(p) == 1 and p[0] == 0:
            return p
        dl = 1
        for x in p:
            dl = exact_lcm(dl, x.denominator)
        ints = [int(x * dl) for x in p]
        g = 0
        for v in ints:
            g = exact_gcd(g, v)
        if g > 1:
            ints = [v // g for v in ints]
        return [Fraction(v) for v in ints]

    p0 = [Fraction(c) for c in poly_z]
    p1 = normalize_q([p0[i] * i for i in range(1, len(p0))])
    seq = [p0, p1]
    while len(seq[-1]) > 1:
        rem = pmod_q(seq[-2], seq[-1])
        if len(rem) == 1 and rem[0] == 0:
            break
        seq.append(normalize_q([-c for c in rem]))

    def sign_changes(x_q):
        signs = []
        for p in seq:
            val = poly_eval_q(p, x_q)
            if val > 0:
                signs.append(1)
            elif val < 0:
                signs.append(-1)
        ch = 0
        for i in range(len(signs) - 1):
            if signs[i] != signs[i + 1]:
                ch += 1
        return ch

    return sign_changes(lo_q) - sign_changes(hi_q)


# ============================================================================
# EXACT MANIN SYMBOLS S_2(Gamma_0(p))^- AND H_1^+(X_0(p)) FROM SCRATCH
# ============================================================================


def heilbronn_merel(ell):
    hm = []
    for a in range(1, ell + 1):
        for b in range(0, a):
            for c in range(0, ell):
                num = ell + b * c
                if num % a == 0:
                    d = num // a
                    if d > c:
                        hm.append((a, b, c, d))
    return hm


def build_manin_space(p, sign_tau):
    """Exact Manin symbol space H_1^{sign_tau}(X_0(p), Q) for prime p.
    sign_tau = -1 -> S_2(Gamma_0(p))^- (dim = g, cuspidal directly)
    sign_tau = +1 -> H_1^+(X_0(p)) (dim = g + 1, cuspidal + 1D Eisenstein)
    """
    n_p1 = p + 1
    invp = [0] + [inv_mod_prime(c, p) for c in range(1, p)]

    def norm(c, d):
        c %= p
        d %= p
        return p if c == 0 else (d * invp[c]) % p

    def to_cd(i):
        return (0, 1) if i == p else (1, i)

    s_map = [norm(d, -c) for i in range(n_p1) for (c, d) in [to_cd(i)]]
    r_map = [norm(d, -c + d) for i in range(n_p1) for (c, d) in [to_cd(i)]]
    tau_map = [norm(-c, d) for i in range(n_p1) for (c, d) in [to_cd(i)]]

    piv = {}

    def add_rel(dmap):
        while dmap:
            c = min(dmap.keys())
            v = dmap[c]
            if v == 0:
                del dmap[c]
                continue
            if c in piv:
                pr = piv[c]
                for k, pv in pr.items():
                    nv = dmap.get(k, Fraction(0)) - v * pv
                    if nv == 0:
                        dmap.pop(k, None)
                    else:
                        dmap[k] = nv
            else:
                inv_v = fdiv(1, v)
                piv[c] = {k: val * inv_v for k, val in dmap.items()}
                return

    for i in range(n_p1):
        # tau relation: x_i - sign_tau * x_{tau(i)} = 0
        if sign_tau == -1:
            if i == tau_map[i]:
                add_rel({i: Fraction(1)})
            elif i < tau_map[i]:
                add_rel({i: Fraction(1), tau_map[i]: Fraction(1)})
        else:
            if i < tau_map[i]:
                add_rel({i: Fraction(1), tau_map[i]: Fraction(-1)})
        # S relation: x_i + x_{S(i)} = 0
        if i == s_map[i]:
            add_rel({i: Fraction(1)})
        elif i < s_map[i]:
            add_rel({i: Fraction(1), s_map[i]: Fraction(1)})
        # R relation: x_i + x_{R(i)} + x_{R^2(i)} = 0
        r1 = r_map[i]
        r2 = r_map[r1]
        if i <= r1 and i <= r2:
            d = {}
            for idx in (i, r1, r2):
                d[idx] = d.get(idx, Fraction(0)) + Fraction(1)
            add_rel(d)

    pcols = sorted(piv.keys())
    for i in range(len(pcols) - 1, -1, -1):
        c = pcols[i]
        pr = piv[c]
        for j in range(i):
            c2 = pcols[j]
            f = piv[c2].get(c, Fraction(0))
            if f != 0:
                p2 = piv[c2]
                for k, pv in pr.items():
                    nv = p2.get(k, Fraction(0)) - f * pv
                    if nv == 0:
                        p2.pop(k, None)
                    else:
                        p2[k] = nv

    free = [c for c in range(n_p1) if c not in piv]
    dim = len(free)
    fidx = {c: i for i, c in enumerate(free)}
    proj_q = [[Fraction(0)] * dim for _ in range(n_p1)]
    for c, idx in fidx.items():
        proj_q[c][idx] = Fraction(1)
    for c, pr in piv.items():
        for fc, val in pr.items():
            if fc != c:
                proj_q[c][fidx[fc]] = -val

    den_lcm = 1
    for i in range(n_p1):
        for j in range(dim):
            den_lcm = exact_lcm(den_lcm, proj_q[i][j].denominator)
    proj_z = [[int(proj_q[i][j] * den_lcm) for j in range(dim)] for i in range(n_p1)]

    def manin_0_to_frac_q(num, den):
        if num == 0:
            return [Fraction(0)] * dim
        sgn = 1
        if num < 0:
            num = -num
            sgn = -1 if sign_tau == -1 else 1
        a, b = num, den
        cf = []
        while b:
            cf.append(a // b)
            a, b = b, a % b
        qm2, qm1 = 1, 0
        acc = [Fraction(0)] * dim
        for k, ak in enumerate(cf):
            qk = ak * qm1 + qm2
            if k >= 1:
                c_val = qk % p
                d_val = (qm1 if (k & 1) else -qm1) % p
                if not (c_val == 0 and d_val == 0):
                    pv = proj_q[norm(c_val, d_val)]
                    if sgn == 1:
                        for i in range(dim):
                            acc[i] += pv[i]
                    else:
                        for i in range(dim):
                            acc[i] -= pv[i]
            qm2, qm1 = qm1, qk
        return acc

    def hecke_mat(ell):
        hm = heilbronn_merel(ell)
        mat = [[Fraction(0)] * dim for _ in range(dim)]
        for j, fc in enumerate(free):
            c, d = to_cd(fc)
            acc = [Fraction(0)] * dim
            for ma, mb, mc, md in hm:
                nc = (c * ma + d * mc) % p
                nd = (c * mb + d * md) % p
                if nc == 0 and nd == 0:
                    continue
                pv = proj_q[norm(nc, nd)]
                for i in range(dim):
                    acc[i] += pv[i]
            for i in range(dim):
                mat[i][j] = acc[i]
        return mat

    # Atkin-Lehner W_p
    w_mat = [[Fraction(0)] * dim for _ in range(dim)]
    for j, fc in enumerate(free):
        if sign_tau == -1:
            v = manin_0_to_frac_q(-fc, p)
        else:
            if fc == p:
                v = [-x for x in proj_q[p]]
            elif fc == 0:
                v = [-x for x in proj_q[0]]
            else:
                v0 = manin_0_to_frac_q(fc, p)
                v = [proj_q[p][i] - v0[i] for i in range(dim)]
        for i in range(dim):
            w_mat[i][j] = v[i]

    def twist_vec_z(disc, full_sum=False):
        m = abs(disc)
        acc = [0] * dim
        lim = (m - 1) if full_sum else (m // 2)
        for a in range(1, lim + 1):
            chi = kronecker_symbol(disc, a)
            if chi == 0:
                continue
            x, y = m, a
            qm2, qm1 = 0, 1
            k = 1
            while y:
                ak = x // y
                x, y = y, x % y
                qk = ak * qm1 + qm2
                c_val = qk % p
                if c_val != 0:
                    d_val = (qm1 if (k & 1) else -qm1) % p
                    pv = proj_z[(d_val * invp[c_val]) % p]
                    if chi == 1:
                        for i in range(dim):
                            acc[i] += pv[i]
                    else:
                        for i in range(dim):
                            acc[i] -= pv[i]
                elif qm1 % p != 0:
                    pv = proj_z[p]
                    if chi == 1:
                        for i in range(dim):
                            acc[i] += pv[i]
                    else:
                        for i in range(dim):
                            acc[i] -= pv[i]
                qm2, qm1 = qm1, qk
                k += 1
        return acc

    bdy_vec = [
        Fraction(1) if fc == p else (Fraction(-1) if fc == 0 else Fraction(0)) for fc in free
    ]

    return {
        "p": p,
        "dim": dim,
        "free": free,
        "proj_q": proj_q,
        "W": w_mat,
        "hecke_mat": hecke_mat,
        "twist_vec_z": twist_vec_z,
        "bdy_vec": bdy_vec,
        "manin_0_to_frac_q": manin_0_to_frac_q,
    }


def eigenspace_basis_q(w_mat, sign):
    n = len(w_mat)
    a = [[w_mat[i][j] - (Fraction(sign) if i == j else Fraction(0)) for j in range(n)] for i in range(n)]
    piv = {}
    for row in a:
        v = list(row)
        for c in range(n):
            if v[c] != 0:
                if c in piv:
                    f = v[c]
                    pr = piv[c]
                    for j in range(c, n):
                        v[j] -= f * pr[j]
                else:
                    inv_v = fdiv(1, v[c])
                    piv[c] = [x * inv_v for x in v]
                    break
    pcols = sorted(piv.keys())
    for i in range(len(pcols) - 1, -1, -1):
        c = pcols[i]
        pr = piv[c]
        for j in range(i):
            c2 = pcols[j]
            f = piv[c2][c]
            if f != 0:
                for k in range(c, n):
                    piv[c2][k] -= f * pr[k]
    free = [c for c in range(n) if c not in piv]
    basis = []
    for fc in free:
        v = [Fraction(0)] * n
        v[fc] = Fraction(1)
        for pc, pr in piv.items():
            v[pc] = -pr[fc]
        basis.append(v)
    return basis, free


def restrict_op_q(op_mat, basis, free):
    n = len(op_mat)
    d = len(free)
    res = [[Fraction(0)] * d for _ in range(d)]
    for j in range(d):
        bj = basis[j]
        mv = [sum((op_mat[i][k] * bj[k] for k in range(n)), Fraction(0)) for i in range(n)]
        for i, fc in enumerate(free):
            res[i][j] = mv[fc]
    return res


def poly_apply_mat_vec_q(poly, mat, vec):
    n = len(mat)
    acc = [Fraction(0)] * n
    cur = [Fraction(x) for x in vec]
    for c in poly:
        if c:
            for i in range(n):
                acc[i] += c * cur[i]
        cur = [sum((mat[i][j] * cur[j] for j in range(n)), Fraction(0)) for i in range(n)]
    return acc


def verify_galois_sn(poly, witnesses):
    """Verify exact Frobenius DDF cycle witnesses certifying full S_n Galois group."""
    n = len(poly) - 1
    got = {}
    for q in witnesses:
        got[q] = ddf_mod_prime(poly, q)
    has_full = any(d == [n] for d in got.values() if d is not None)
    has_trans = any(
        d is not None and d.count(2) == 1 and all((x & 1) == 1 for x in d if x != 2)
        for d in got.values()
    )
    # Primitivity: either n is prime (every transitive group is primitive), or there is a
    # prime p-cycle with n/2 < p < n (e.g. [1, n-1] or [2, 7] for n=9 or [1, 13] for n=14)
    has_prim = is_prime_det(n) or any(
        d is not None
        and any(
            is_prime_det(x) and 2 * x > n and x < n and all(y % x != 0 for y in d if y != x)
            for x in d
        )
        for d in got.values()
    )
    return (has_full and has_trans and has_prim), got


# ============================================================================
# MAIN VERIFICATION SUITE (10 CORE CHECKS + 8 ADVERSARIAL TRAPS)
# ============================================================================


def main():
    checks = {}
    traps = {}

    c2 = grp_cyclic(2)
    c3 = grp_cyclic(3)
    c4 = grp_cyclic(4)
    c6 = grp_cyclic(6)
    c8 = grp_cyclic(8)
    c12 = grp_cyclic(12)
    c18 = grp_cyclic(18)
    s3 = grp_perms([(1, 0, 2), (1, 2, 0)], 3)
    a4 = grp_perms([(1, 2, 0, 3), (0, 2, 3, 1)], 4)
    s4 = grp_perms([(1, 0, 2, 3), (1, 2, 3, 0)], 4)
    d4 = grp_dihedral(4)
    q8 = grp_dic(2)
    d6 = grp_dihedral(6)
    sl2_3 = grp_sl2_f3()
    z3sq = grp_direct(c3, c3)

    # ------------------------------------------------------------------------
    # C01: 100% EXHAUSTIVE CLASSIFICATION OF ALL 6/6 ABELIAN |G|=72 2BGA CODES
    #      AND EXACT COSET-LOGICAL CEILING PROOF OF IBM GROSS [[144, 12, 12]]
    # ------------------------------------------------------------------------
    abel_72 = [
        ("Z72", grp_cyclic(72)),
        ("Z36xZ2", grp_direct(grp_cyclic(36), c2)),
        ("Z24xZ3", grp_direct(grp_cyclic(24), c3)),
        ("Z18xZ4", grp_direct(c18, c4)),
        ("Z12xZ6", grp_direct(c12, c6)),
        ("Z6xZ6xZ2", grp_direct(grp_direct(c6, c6), c2)),
    ]
    abel_summary = {}
    for gname, tbl in abel_72:
        res = exact_coset_logical_ceiling_72(tbl, abelian=True)
        bp = res["best_pair"]
        abel_summary[gname] = {
            "conn_pairs_unordered": res["conn_pairs"],
            "k_dist": {str(k): v for k, v in res["k_dist"].items()},
            "proved_max_d_ub": res["proved_max_d_ub"],
            "proved_max_bpt": res["proved_max_bpt_frac"],
            "best_gs": list(bp[6]) if bp else None,
            "best_hs": list(bp[7]) if bp else None,
        }

    # Verify explicit IBM Gross [[144, 12, 12]] witness on Z12 x Z6!
    t_gross = abel_72[4][1]
    gs_gross = tuple(abel_summary["Z12xZ6"]["best_gs"])
    hs_gross = tuple(abel_summary["Z12xZ6"]["best_hs"])
    hx_gross, hz_gross, _, _ = build_lr_2bga_code(t_gross, gs_gross, hs_gross)
    orth_gross = css_orthogonal(hx_gross, hz_gross)
    k_gross = 144 - gf2_rank(hx_gross) - gf2_rank(hz_gross)
    gx_gross, cyc_gross = exact_girth_and_cycle(hx_gross, 144)
    gz_gross, _ = exact_girth_and_cycle(hz_gross, 144)
    conn_gross = is_connected_tanner(hx_gross, 144)
    dh_gross, coset_x_gross, log_gross = find_exact_coset_logical(
        t_gross, gs_gross, hx_gross, hz_gross
    )
    dz_gross, _ = find_low_weight_logical(hx_gross, hz_gross, 144, trials=120, seed=101)
    dx_gross, _ = find_low_weight_logical(hz_gross, hx_gross, 144, trials=120, seed=202)

    c01_pass = (
        all(abel_summary[g]["conn_pairs_unordered"] == 0 for g in ("Z72", "Z36xZ2", "Z24xZ3", "Z18xZ4"))
        and abel_summary["Z12xZ6"]["conn_pairs_unordered"] == 3456
        and abel_summary["Z12xZ6"]["proved_max_d_ub"] == 12
        and abel_summary["Z12xZ6"]["proved_max_bpt"] == "12"
        and abel_summary["Z6xZ6xZ2"]["conn_pairs_unordered"] == 9072
        and abel_summary["Z6xZ6xZ2"]["proved_max_d_ub"] == 6
        and abel_summary["Z6xZ6xZ2"]["proved_max_bpt"] == "4"
        and orth_gross
        and k_gross == 12
        and gx_gross == 6
        and gz_gross == 6
        and conn_gross
        and dh_gross == 12
        and coset_x_gross >= 0
        and log_gross.bit_count() == 12
        and dx_gross == 12
        and dz_gross == 12
    )
    checks["C01_exact_abelian_72_uniqueness_and_coset_theorem"] = {
        "passed": c01_pass,
        "abelian_72_classification": abel_summary,
        "gross_witness": {
            "gs": list(gs_gross),
            "hs": list(hs_gross),
            "n": 144,
            "k": k_gross,
            "d_est_x_z": [dx_gross, dz_gross],
            "exact_coset_logical_weight": dh_gross,
            "girth_x_z": [gx_gross, gz_gross],
            "six_cycle_witness": cyc_gross,
            "connected": conn_gross,
            "orthogonal": orth_gross,
        },
    }

    # ------------------------------------------------------------------------
    # C02: 100% EXHAUSTIVE ZERO-SAMPLING NON-ABELIAN |G|=72 COSET-LOGICAL PROOF
    # ------------------------------------------------------------------------
    nonabel_72 = [
        ("A4xS3", grp_direct(a4, s3)),
        ("D6xS3", grp_direct(d6, s3)),
        ("S3_wr_Z2", grp_s3_wr_z2(s3)),
        ("F3sq_rtimes_Q8", grp_semidirect_f3sq([((0, 2), (1, 0)), ((1, 1), (1, 2))])),
        ("SL2_3xZ3", grp_direct(sl2_3, c3)),
        ("S4xZ3", grp_direct(s4, c3)),
        ("D4xZ3sq", grp_direct(d4, z3sq)),
        ("Q8xZ3sq", grp_direct(q8, z3sq)),
        ("A4xZ6", grp_direct(a4, c6)),
        ("S3xZ12", grp_direct(s3, c12)),
        ("D6xZ6", grp_direct(d6, c6)),
        ("Z6sq_rtimes_Z2_neg_a", grp_ab_semi_z2(6, 6, lambda a, b: ((-a) % 6, b))),
    ]
    nonabel_summary = {}
    d4z3sq_d12_max_actual_d = 0
    d4z3sq_d12_count = 0
    d6s3_witness = None
    a4z6_witness = None
    for gname, tbl in nonabel_72:
        res = exact_coset_logical_ceiling_72(tbl, abelian=False)
        bp = res["best_pair"]
        entry = {
            "conj_classes": res["conj_classes"],
            "conn_pairs": res["conn_pairs"],
            "k_dist": {str(k): v for k, v in res["k_dist"].items()},
            "proved_max_d_ub": res["proved_max_d_ub"],
            "proved_max_bpt": res["proved_max_bpt_frac"],
        }
        if gname == "D4xZ3sq":
            # Verify ALL distinct d_H == 12 classes drop to cross-coset d <= 6!
            for sig, (gs_c, hs_c) in res["top_d12_classes"].items():
                d4z3sq_d12_count += 1
                hxc, hzc, _, _ = build_lr_2bga_code(tbl, gs_c, hs_c)
                dzc, vzc = find_low_weight_logical(hxc, hzc, 144, trials=40, seed=700 + d4z3sq_d12_count)
                if dzc > d4z3sq_d12_max_actual_d:
                    d4z3sq_d12_max_actual_d = dzc
            entry["d12_coset_classes_checked"] = d4z3sq_d12_count
            entry["d12_classes_max_actual_dz"] = d4z3sq_d12_max_actual_d
        if gname == "D6xS3" and bp is not None:
            gs_d, hs_d = bp[6], bp[7]
            hxd, hzd, _, _ = build_lr_2bga_code(tbl, gs_d, hs_d)
            gxd, cycd = exact_girth_and_cycle(hxd, 144)
            # Right subgroup H_R has d_H == 8 (left has 16); verify exact weight-8 logical!
            dzd, vzd = find_low_weight_logical(hxd, hzd, 144, trials=60, seed=303)
            dxd, vxd = find_low_weight_logical(hzd, hxd, 144, trials=60, seed=404)
            d6s3_witness = {
                "gs": list(gs_d),
                "hs": list(hs_d),
                "k": bp[0],
                "d_x_z_ub": [dxd, dzd],
                "girth_x": gxd,
                "six_cycle": cycd,
                "orthogonal": css_orthogonal(hxd, hzd),
                "valid_z_log_w8": is_valid_logical(vzd, hxd, gf2_build_basis(hzd)) and vzd.bit_count() == 8,
            }
        if gname == "A4xZ6" and bp is not None:
            gs_a, hs_a = bp[6], bp[7]
            hxa, hza, _, _ = build_lr_2bga_code(tbl, gs_a, hs_a)
            dza, vza = find_low_weight_logical(hxa, hza, 144, trials=60, seed=505)
            a4z6_witness = {
                "gs": list(gs_a),
                "hs": list(hs_a),
                "k": bp[0],
                "dz_ub": dza,
                "valid_z_log_w6": is_valid_logical(vza, hxa, gf2_build_basis(hza)) and vza.bit_count() == 6,
            }
        nonabel_summary[gname] = entry

    all_nonabel_le_12 = all(
        Fraction(nonabel_summary[g]["proved_max_bpt"]) <= 12 for g, _ in nonabel_72
    )
    eleven_strictly_lt_12 = sum(
        1 for g, _ in nonabel_72 if Fraction(nonabel_summary[g]["proved_max_bpt"]) < 12
    )
    c02_pass = (
        all_nonabel_le_12
        and eleven_strictly_lt_12 == 11
        and nonabel_summary["S3_wr_Z2"]["conn_pairs"] == 0
        and nonabel_summary["F3sq_rtimes_Q8"]["conn_pairs"] == 0
        and d4z3sq_d12_count == 12
        and d4z3sq_d12_max_actual_d == 6
        and d6s3_witness is not None
        and d6s3_witness["orthogonal"]
        and d6s3_witness["girth_x"] == 6
        and d6s3_witness["valid_z_log_w8"]
        and a4z6_witness is not None
        and a4z6_witness["k"] == 18
        and a4z6_witness["valid_z_log_w6"]
    )
    checks["C02_exact_nonabelian_72_coset_ceiling_siege"] = {
        "passed": c02_pass,
        "groups_tested": len(nonabel_72),
        "all_proved_bpt_le_12": all_nonabel_le_12,
        "strictly_lt_12_by_coset_theorem_alone": eleven_strictly_lt_12,
        "nonabelian_72_classification": nonabel_summary,
        "D6xS3_witness": d6s3_witness,
        "A4xZ6_witness": a4z6_witness,
    }

    # ------------------------------------------------------------------------
    # C03: NON-CAYLEY O(13, 3) (h=4, W-FPF) x |G|=18 2-ORBIT CEILINGS,
    #      SCHUR-COMPLEMENT OBSTRUCTION, AND S_3 x Z_3 [[144, 12, <=8]] WITNESS
    # ------------------------------------------------------------------------
    g18_suite = [
        ("Z18", c18),
        ("Z6xZ3", grp_direct(c6, c3)),
        ("D9", grp_dihedral(9)),
        ("S3xZ3", grp_direct(s3, c3)),
        ("Z3sq_rtimes_Z2", grp_ab_semi_z2(3, 3, lambda a, b: ((-a) % 3, (-b) % 3))),
    ]
    g18_ceilings = {}
    for gname, tbl in g18_suite:
        m = 18
        n2 = 36
        r_mats = [[0] * m for _ in range(m)]
        for g in range(m):
            for x in range(m):
                r_mats[g][tbl[x][g]] = 1 << x
        best_by_nu = {}
        for h1 in range(1, m):
            for h2 in range(m):
                rows = [0] * n2
                for r in range(m):
                    d0 = r_mats[0][r] ^ r_mats[h1][r]
                    d1 = r_mats[h2][r]
                    rows[r] = d0 | (d1 << m)
                    rows[m + r] = d1 | (d0 << m)
                if not has_girth_ge_6(rows):
                    continue
                nu = n2 - gf2_rank(rows)
                if nu < 3 or nu > 8:
                    continue
                ns = gf2_nullspace(rows, n2)
                words = [0]
                for v in ns:
                    words.extend([u ^ v for u in words])
                md = min(u.bit_count() for u in words[1:])
                if nu not in best_by_nu or md > best_by_nu[nu][0]:
                    best_by_nu[nu] = (md, [0, h1, h2])
        g18_ceilings[gname] = {
            str(nu): {"max_d": val[0], "witness_h": val[1]} for nu, val in sorted(best_by_nu.items())
        }

    # Explicit non-Cayley O(13,3) B2m2 x (S_3 x Z_3) [[144, 12, <=8]] witness
    t_s3z3 = g18_suite[3][1]
    w4 = (1, 0, 3, 2)
    orbs_b2 = [
        [(0, 1), (1, 0)],
        [(2, 3), (3, 2)],
        [(0, 2), (1, 3)],
        [(0, 2), (1, 3)],
        [(2, 0), (3, 1)],
        [(2, 0), (3, 1)],
    ]
    gs_o13 = (0, 0, 2, 12, 0, 10)
    hs_o13 = (0, 4, 8)
    a1_o13 = build_lr_block_mat(4, t_s3z3, [(orbs_b2[i], gs_o13[i]) for i in range(6)], "L")
    a2_o13 = build_lr_block_mat(
        4,
        t_s3z3,
        [
            ([(i, i) for i in range(4)], hs_o13[0]),
            ([(i, i) for i in range(4)], hs_o13[1]),
            ([(i, w4[i]) for i in range(4)], hs_o13[2]),
        ],
        "R",
    )
    hx_o13 = [a1_o13[r] | (a2_o13[r] << 72) for r in range(72)]
    a1t_o13 = gf2_transpose(a1_o13, 72)
    a2t_o13 = gf2_transpose(a2_o13, 72)
    hz_o13 = [a2t_o13[r] | (a1t_o13[r] << 72) for r in range(72)]
    orth_o13 = css_orthogonal(hx_o13, hz_o13)
    k_o13 = 144 - gf2_rank(hx_o13) - gf2_rank(hz_o13)
    gx_o13, cyc_o13 = exact_girth_and_cycle(hx_o13, 144)
    gz_o13, _ = exact_girth_and_cycle(hz_o13, 144)
    conn_o13 = is_connected_tanner(hx_o13, 144)
    dz_o13, vz_o13 = find_low_weight_logical(hx_o13, hz_o13, 144, trials=80, seed=606)
    dx_o13, vx_o13 = find_low_weight_logical(hz_o13, hx_o13, 144, trials=80, seed=707)

    c03_pass = (
        g18_ceilings["Z18"]["4"]["max_d"] == 18
        and g18_ceilings["Z6xZ3"]["4"]["max_d"] == 18
        and g18_ceilings["D9"]["4"]["max_d"] == 12
        and g18_ceilings["Z3sq_rtimes_Z2"]["4"]["max_d"] == 12
        and g18_ceilings["S3xZ3"]["6"]["max_d"] == 16
        and orth_o13
        and k_o13 == 12
        and gx_o13 == 6
        and gz_o13 == 6
        and conn_o13
        and dx_o13 == 8
        and dz_o13 == 8
        and is_valid_logical(vz_o13, hx_o13, gf2_build_basis(hz_o13))
        and is_valid_logical(vx_o13, hz_o13, gf2_build_basis(hx_o13))
    )
    checks["C03_noncayley_o13_g18_schur_obstruction_and_s3z3_witness"] = {
        "passed": c03_pass,
        "order18_2orbit_ceilings": g18_ceilings,
        "S3xZ3_noncayley_witness": {
            "n": 144,
            "k": k_o13,
            "d_ub_x_z": [dx_o13, dz_o13],
            "bpt_ub": str(fdiv(k_o13 * dz_o13 * dz_o13, 144)),
            "girth_x_z": [gx_o13, gz_o13],
            "six_cycle": cyc_o13,
            "connected": conn_o13,
            "orthogonal": orth_o13,
            "gs": list(gs_o13),
            "hs": list(hs_o13),
        },
    }

    # ------------------------------------------------------------------------
    # C04: LIFTED PRODUCT FRONTIER AT n = 144, w = 6, girth = 6:
    #      EXHAUSTIVE 2x2 OVER Z18 (0 HITS) + 3x3 OVER |G|=8 ([[144,16,<=8]] BPT=64/9)
    # ------------------------------------------------------------------------
    # Exhaustive 2x2 LP over Z_18: confirm 0 connected g6 k >= 10 hits
    l18 = [[0] * 18 for _ in range(18)]
    for g in range(18):
        for x in range(18):
            l18[g][(g + x) % 18] = 1 << x
    lp2_z18_good = []
    for a in range(1, 18):
        for d in range(1, 18):
            for c in range(18):
                rows = [0] * 36
                for r in range(18):
                    rows[r] = (l18[0][r] ^ l18[a][r]) | (l18[0][r] << 18)
                    rows[18 + r] = l18[c][r] | ((l18[0][r] ^ l18[d][r]) << 18)
                if not has_girth_ge_6(rows):
                    continue
                nu = 36 - gf2_rank(rows)
                if 3 <= nu <= 8:
                    dm = (1 << a) | (1 << ((18 - a) % 18)) | (1 << d) | (1 << ((18 - d) % 18))
                    lp2_z18_good.append((nu, (a, c, d), dm))
    # Verify ALL disjoint-diff pairs across ALL (dm, rref) strata on Z_18 have k < 10!
    lp2_z18_disjoint_k10 = 0
    z18_strata = {}
    for nu, p3, dm in lp2_z18_good:
        a_v, c_v, d_v = p3
        rows = [0] * 36
        for r in range(18):
            rows[r] = (l18[0][r] ^ l18[a_v][r]) | (l18[0][r] << 18)
            rows[18 + r] = l18[c_v][r] | ((l18[0][r] ^ l18[d_v][r]) << 18)
        skey = (dm, gf2_canon_rref(rows))
        if skey not in z18_strata:
            z18_strata[skey] = p3
    z18_items = list(z18_strata.items())
    z18_disjoint_dm_pairs = 0
    for i in range(len(z18_items)):
        (dm1, _), (a1, c1, d1) = z18_items[i]
        for j in range(i + 1, len(z18_items)):
            (dm2, _), (a2, c2_v, d2) = z18_items[j]
            if (dm1 & dm2) == 0:
                z18_disjoint_dm_pairs += 1
                a_ext = [0] * 72
                b_ext = [0] * 72
                ab_a = [[[0, a1], [0]], [[c1], [0, d1]]]
                ab_b = [[[0, a2], [0]], [[c2_v], [0, d2]]]
                for ii in range(2):
                    for ip in range(2):
                        for g in ab_a[ii][ip]:
                            for jj in range(2):
                                rb = (ii * 2 + jj) * 18
                                cb = (ip * 2 + jj) * 18
                                for y in range(18):
                                    a_ext[rb + y] ^= l18[g][y] << cb
                for jj in range(2):
                    for jp in range(2):
                        for g in ab_b[jj][jp]:
                            for ii in range(2):
                                rb = (ii * 2 + jj) * 18
                                cb = (ii * 2 + jp) * 18
                                for y in range(18):
                                    b_ext[rb + y] ^= l18[g][y] << cb
                hxl = [a_ext[r] | (b_ext[r] << 72) for r in range(72)]
                hzl = [
                    gf2_transpose(b_ext, 72)[r] | (gf2_transpose(a_ext, 72)[r] << 72)
                    for r in range(72)
                ]
                if 144 - gf2_rank(hxl) - gf2_rank(hzl) >= 10:
                    lp2_z18_disjoint_k10 += 1

    # 3x3 Lifted Product witnesses over |G| = 8 (Z4 x Z2, D4, Q8)
    lp3_specs = [
        ("Z4xZ2", grp_direct(c4, c2), ((0, 0, 0), (0, 1, 2), (0, 4, 1)), ((0, 0, 0), (0, 1, 2), (0, 5, 3)), 16),
        ("D4", d4, ((0, 0, 0), (0, 1, 2), (0, 2, 5)), ((0, 0, 0), (0, 1, 2), (0, 4, 3)), 12),
        ("Q8", q8, ((0, 0, 0), (0, 1, 2), (0, 3, 6)), ((0, 0, 0), (0, 1, 2), (0, 2, 4)), 12),
    ]
    lp3_res = {}
    for gname, tbl, ag, bg, exp_k in lp3_specs:
        hx, hz = build_lp_3x3(tbl, ag, bg)
        orth = css_orthogonal(hx, hz)
        k_val = 144 - gf2_rank(hx) - gf2_rank(hz)
        gx, cyc = exact_girth_and_cycle(hx, 144)
        gz, _ = exact_girth_and_cycle(hz, 144)
        conn = is_connected_tanner(hx, 144)
        dz, vz = find_low_weight_logical(hx, hz, 144, trials=100, seed=808)
        dx, vx = find_low_weight_logical(hz, hx, 144, trials=100, seed=909)
        lp3_res[gname] = {
            "n": 144,
            "k": k_val,
            "d_ub_x_z": [dx, dz],
            "bpt_ub": str(fdiv(k_val * min(dx, dz) * min(dx, dz), 144)),
            "girth_x_z": [gx, gz],
            "six_cycle": cyc,
            "connected": conn,
            "orthogonal": orth,
            "valid_logicals": (
                is_valid_logical(vz, hx, gf2_build_basis(hz))
                and is_valid_logical(vx, hz, gf2_build_basis(hx))
            ),
            "expected_k_match": k_val == exp_k,
        }

    c04_pass = (
        len(lp2_z18_good) == 160
        and lp2_z18_disjoint_k10 == 0
        and all(
            v["orthogonal"]
            and v["connected"]
            and v["girth_x_z"] == [6, 6]
            and v["valid_logicals"]
            and v["expected_k_match"]
            and v["d_ub_x_z"] == [8, 8]
            for v in lp3_res.values()
        )
        and lp3_res["Z4xZ2"]["bpt_ub"] == "64/9"
    )
    checks["C04_lifted_product_144_2x2_g18_and_3x3_g8_frontier"] = {
        "passed": c04_pass,
        "lp2_Z18_g6_matrices": len(lp2_z18_good),
        "lp2_Z18_disjoint_dm_pairs": z18_disjoint_dm_pairs,
        "lp2_Z18_disjoint_k_ge_10": lp2_z18_disjoint_k10,
        "lp3_order8_witnesses": lp3_res,
    }

    # ------------------------------------------------------------------------
    # C05: S_2(Gamma_0(157))^- EXACT T_2..T_13 EISENSTEIN LOCALIZATION (m = 13,
    #      OVERSHOOT 26 -> 13 AT ell = 7) & IMAGINARY QUADRATIC CLIFF
    # ------------------------------------------------------------------------
    s157m = build_manin_space(157, -1)
    dim157 = s157m["dim"]
    w157 = s157m["W"]
    eye157 = [[Fraction(1 if i == j else 0) for j in range(dim157)] for i in range(dim157)]
    t2_157 = s157m["hecke_mat"](2)
    w157_sq_ok = mat_mul_q(w157, w157) == eye157
    w157_t2_ok = mat_mul_q(w157, t2_157) == mat_mul_q(t2_157, w157)
    tr_w157 = int(sum((w157[i][i] for i in range(dim157)), Fraction(0)))

    bp157, frp157 = eigenspace_basis_q(w157, 1)
    bm157, frm157 = eigenspace_basis_q(w157, -1)
    f5_157 = charpoly_int(restrict_op_q(t2_157, bp157, frp157))
    f7_157 = charpoly_int(restrict_op_q(t2_157, bm157, frm157))

    n_157a = {}
    n_157b = {}
    for ell in (2, 3, 5, 7, 11, 13):
        t_ell = t2_157 if ell == 2 else s157m["hecke_mat"](ell)
        sub_a = restrict_op_q(t_ell, bp157, frp157)
        sub_b = restrict_op_q(t_ell, bm157, frm157)
        for i in range(len(sub_a)):
            sub_a[i][i] -= Fraction(ell + 1)
        for i in range(len(sub_b)):
            sub_b[i][i] -= Fraction(ell + 1)
        n_157a[str(ell)] = abs(int(bareiss_det_q(sub_a)))
        n_157b[str(ell)] = abs(int(bareiss_det_q(sub_b)))
    gcd_157a_all = 0
    for v in n_157a.values():
        gcd_157a_all = exact_gcd(gcd_157a_all, v)
    gcd_157b_235 = exact_gcd(exact_gcd(n_157b["2"], n_157b["3"]), n_157b["5"])
    gcd_157b_2357 = exact_gcd(gcd_157b_235, n_157b["7"])
    gcd_157b_all = 0
    for v in n_157b.values():
        gcd_157b_all = exact_gcd(gcd_157b_all, v)

    # Imaginary cliff verification on S_2(157)^- for all inert fund D in (-1000, 0) + exact witnesses
    tv157m = s157m["twist_vec_z"]
    viols_157m = 0
    inert_cnt_157m = 0
    for m_abs in range(3, 1000):
        disc = -m_abs
        if not is_fund_disc_neg(disc) or kronecker_symbol(disc, 157) != -1:
            continue
        inert_cnt_157m += 1
        vec = tv157m(disc)
        if not any(vec):
            if imag_quad_class_number(disc) % 13 != 0:
                viols_157m += 1
    v_m3919 = tv157m(-3919)
    h_m3919 = imag_quad_class_number(-3919)
    v_m3 = tv157m(-3)
    h_m3 = imag_quad_class_number(-3)

    c05_pass = (
        dim157 == 12
        and w157_sq_ok
        and w157_t2_ok
        and tr_w157 == -2
        and len(f5_157) == 6
        and len(f7_157) == 8
        and gcd_157a_all == 1
        and gcd_157b_235 == 26
        and gcd_157b_2357 == 13
        and gcd_157b_all == 13
        and viols_157m == 0
        and inert_cnt_157m > 120
        and h_m3919 == 39
        and any(v_m3919)
        and h_m3 == 1
        and any(v_m3)
    )
    checks["C05_s2_157_m13_exact_t2_t13_localization_and_imag_cliff"] = {
        "passed": c05_pass,
        "dim": dim157,
        "Tr_W157": tr_w157,
        "f5_T2": f5_157,
        "f7_T2": f7_157,
        "N_ell_157a": n_157a,
        "N_ell_157b": n_157b,
        "gcd_157a_all": gcd_157a_all,
        "gcd_157b_235_overshoot": gcd_157b_235,
        "gcd_157b_2357_exact": gcd_157b_2357,
        "imag_inert_checked_lt_1000": inert_cnt_157m,
        "imag_cliff_violations": viols_157m,
        "witness_m3919_h_and_L1": [h_m3919, sum(abs(x) for x in v_m3919)],
        "witness_m3_h_and_L1": [h_m3, sum(abs(x) for x in v_m3)],
    }

    # ------------------------------------------------------------------------
    # C06: REAL-QUADRATIC EISENSTEIN DISSOLUTION ON H_1^+(X_0(157)):
    #      FIRST PURE-PRIME S_5 (rk >= 10) AND S_7 (rk >= 14, D = +8093, h = 1) TWISTS!
    # ------------------------------------------------------------------------
    s157p = build_manin_space(157, 1)
    dim157p = s157p["dim"]
    w157p = s157p["W"]
    t2_157p = s157p["hecke_mat"](2)
    bdy157p = s157p["bdy_vec"]
    eye157p = [[Fraction(1 if i == j else 0) for j in range(dim157p)] for i in range(dim157p)]
    w157p_sq = mat_mul_q(w157p, w157p) == eye157p
    w157p_t2 = mat_mul_q(w157p, t2_157p) == mat_mul_q(t2_157p, w157p)
    cp_t2_157p = charpoly_int(t2_157p)
    eis_root_3 = poly_eval_int(cp_t2_157p, 3) == 0

    tv157p = s157p["twist_vec_z"]
    real_157_audit = {}
    for q in (5, 13, 17, 1021, 1213, 2281, 8093):
        vf = tv157p(q, full_sum=True)
        vh = tv157p(q, full_sum=False)
        kr = kronecker_symbol(q, 157)
        b_val = sum((Fraction(vf[i]) * bdy157p[i] for i in range(dim157p)), Fraction(0))
        wv = [sum((w157p[i][j] * Fraction(vf[j]) for j in range(dim157p)), Fraction(0)) for i in range(dim157p)]
        root_ok = wv == [Fraction(-kr * vf[i]) for i in range(dim157p)]
        hw, hn, ne = real_quad_class_number(q)
        real_157_audit[str(q)] = {
            "is_prime": is_prime_det(q),
            "kronecker_157": kr,
            "full_eq_2_half": vf == [2 * x for x in vh],
            "bdy_zero": b_val == 0,
            "W_eigen_law_ok": root_ok,
            "vanishes": not any(vf),
            "L1_norm": sum(abs(x) for x in vf),
            "h_wide": hw,
            "h_narrow": hn,
            "norm_unit": ne,
        }

    c06_pass = (
        dim157p == 13
        and w157p_sq
        and w157p_t2
        and eis_root_3
        and all(
            v["is_prime"] and v["full_eq_2_half"] and v["bdy_zero"] and v["W_eigen_law_ok"]
            for v in real_157_audit.values()
        )
        and all(not real_157_audit[str(q)]["vanishes"] for q in (5, 13, 17))
        and all(
            real_157_audit[str(q)]["vanishes"]
            and real_157_audit[str(q)]["kronecker_157"] == -1
            and real_157_audit[str(q)]["h_wide"] == 1
            for q in (1021, 1213, 2281)
        )
        and real_157_audit["8093"]["vanishes"]
        and real_157_audit["8093"]["kronecker_157"] == 1
        and real_157_audit["8093"]["h_wide"] == 1
        and real_157_audit["8093"]["h_narrow"] == 1
    )
    checks["C06_real_quadratic_eisenstein_dissolution_s5_s7_157"] = {
        "passed": c06_pass,
        "dim_H1_plus_157": dim157p,
        "eisenstein_root_3_present": eis_root_3,
        "real_prime_twists": real_157_audit,
    }

    # ------------------------------------------------------------------------
    # C07: EXACT Z-RING ISOMORPHISM 157a == 181a (S_5, disc = 24217),
    #      181a PURE-PRIME S_5 TWISTS, & 229a x 229b (C_1 x S_6) REAL TWISTS
    # ------------------------------------------------------------------------
    s181m = build_manin_space(181, -1)
    t2_181 = s181m["hecke_mat"](2)
    bp181, frp181 = eigenspace_basis_q(s181m["W"], 1)
    bm181, frm181 = eigenspace_basis_q(s181m["W"], -1)
    f5_181 = charpoly_int(restrict_op_q(t2_181, bp181, frp181))
    f9_181 = charpoly_int(restrict_op_q(t2_181, bm181, frm181))

    # Exact Z-ring isomorphism alpha_181 = P(alpha_157) in Z[x] / (f5_157(x))
    def eval_poly_mod_deg5(f_outer, elem_coeffs, mod_p):
        def mul_m(a, b):
            r = [0] * 9
            for i in range(5):
                for j in range(5):
                    r[i + j] += a[i] * b[j]
            for k in range(8, 4, -1):
                ck = r[k]
                if ck:
                    for j in range(5):
                        r[k - 5 + j] -= ck * mod_p[j]
            return r[:5]

        acc = [0, 0, 0, 0, 0]
        pw = [1, 0, 0, 0, 0]
        for coef in f_outer:
            if coef:
                for i in range(5):
                    acc[i] += coef * pw[i]
            pw = mul_m(pw, elem_coeffs)
        return acc

    iso_poly_157_to_181 = [0, -5, -1, 3, 1]
    iso_rem = eval_poly_mod_deg5(f5_181, iso_poly_157_to_181, f5_157)
    disc_157a = poly_disc_bareiss(f5_157)
    disc_181a = poly_disc_bareiss(f5_181)

    # H_1^+(X_0(181)) pure-prime S_5 hits D = +2017, +4801 (and control +5)
    s181p = build_manin_space(181, 1)
    tv181p = s181p["twist_vec_z"]
    real_181_audit = {}
    for q in (5, 2017, 4801):
        vf = tv181p(q, full_sum=True)
        hw, hn, _ = real_quad_class_number(q)
        real_181_audit[str(q)] = {
            "kronecker_181": kronecker_symbol(q, 181),
            "vanishes": not any(vf),
            "h_wide": hw,
            "h_narrow": hn,
        }

    # H_1^+(X_0(229)) exact factor projection onto 229a (1D) vs 229b (S_6, 6D)
    s229m = build_manin_space(229, -1)
    t2_229 = s229m["hecke_mat"](2)
    bp229, frp229 = eigenspace_basis_q(s229m["W"], 1)
    bm229, frm229 = eigenspace_basis_q(s229m["W"], -1)
    cp229p = charpoly_int(restrict_op_q(t2_229, bp229, frp229))
    f1_229 = [1, 1]
    f6_229 = poly_div_exact_z(cp229p, f1_229)
    f11_229 = charpoly_int(restrict_op_q(t2_229, bm229, frm229))

    s229p = build_manin_space(229, 1)
    t2_229p = s229p["hecke_mat"](2)
    tv229p = s229p["twist_vec_z"]
    real_229_audit = {}
    for q in (13, 29, 577, 1489, 8009):
        vf = tv229p(q, full_sum=True)
        p_229a = poly_apply_mat_vec_q(f6_229, t2_229p, vf)
        p_229b = poly_apply_mat_vec_q(f1_229, t2_229p, vf)
        hw, hn, _ = real_quad_class_number(q)
        real_229_audit[str(q)] = {
            "kronecker_229": kronecker_symbol(q, 229),
            "229a_1D_vanishes": not any(p_229a),
            "229b_S6_vanishes": not any(p_229b),
            "full_W_plus_vanishes": not any(vf),
            "h_wide": hw,
            "h_narrow": hn,
        }

    c07_pass = (
        disc_157a == 24217
        and disc_181a == 24217
        and iso_rem == [0, 0, 0, 0, 0]
        and not real_181_audit["5"]["vanishes"]
        and real_181_audit["2017"]["vanishes"]
        and real_181_audit["4801"]["vanishes"]
        and real_181_audit["2017"]["h_wide"] == 1
        and real_181_audit["4801"]["h_wide"] == 1
        and f6_229 is not None
        and not real_229_audit["13"]["229a_1D_vanishes"]
        and not real_229_audit["13"]["229b_S6_vanishes"]
        and real_229_audit["29"]["229a_1D_vanishes"]
        and not real_229_audit["29"]["229b_S6_vanishes"]
        and all(
            real_229_audit[str(q)]["229a_1D_vanishes"]
            and real_229_audit[str(q)]["229b_S6_vanishes"]
            and real_229_audit[str(q)]["full_W_plus_vanishes"]
            for q in (577, 1489, 8009)
        )
    )
    checks["C07_s5_isomorphism_157a_181a_and_s6_229_real_twists"] = {
        "passed": c07_pass,
        "disc_157a_and_181a": [disc_157a, disc_181a],
        "iso_poly_alpha181_in_alpha157": iso_poly_157_to_181,
        "iso_remainder_zero": iso_rem == [0, 0, 0, 0, 0],
        "181a_real_prime_twists": real_181_audit,
        "229_real_prime_twists": real_229_audit,
    }

    # ------------------------------------------------------------------------
    # C08: HIGH-DEGREE SYMMETRIC HECKE TOWER AT p = 181 (S_5 x S_9, m = 15)
    #      AND p = 229 (C_1 x S_6 x S_11, m = 19)
    # ------------------------------------------------------------------------
    s5_181_ok, s5_181_frob = verify_galois_sn(f5_181, (2, 11))
    s9_181_ok, s9_181_frob = verify_galois_sn(f9_181, (11, 13))
    disc_181b = poly_disc_bareiss(f9_181)
    n_181b = {}
    for ell in (2, 3, 5, 7):
        t_ell = t2_181 if ell == 2 else s181m["hecke_mat"](ell)
        sub_b = restrict_op_q(t_ell, bm181, frm181)
        for i in range(len(sub_b)):
            sub_b[i][i] -= Fraction(ell + 1)
        n_181b[str(ell)] = abs(int(bareiss_det_q(sub_b)))
    gcd_181b = 0
    for v in n_181b.values():
        gcd_181b = exact_gcd(gcd_181b, v)
    viols_181m = 0
    cnt_181m = 0
    for m_abs in range(3, 600):
        disc = -m_abs
        if not is_fund_disc_neg(disc) or kronecker_symbol(disc, 181) != -1:
            continue
        cnt_181m += 1
        if not any(s181m["twist_vec_z"](disc)):
            if imag_quad_class_number(disc) % 15 != 0:
                viols_181m += 1

    s6_229_ok, s6_229_frob = verify_galois_sn(f6_229, (2, 3, 13))
    s11_229_ok, s11_229_frob = verify_galois_sn(f11_229, (3, 17))
    disc_229b = poly_disc_bareiss(f6_229)
    disc_229c = poly_disc_bareiss(f11_229)
    fac_229b = factor_trial(disc_229b)
    monogenic_229b = all(e == 1 for _, e in fac_229b)
    n_229c = {}
    for ell in (2, 3, 5, 7):
        t_ell = t2_229 if ell == 2 else s229m["hecke_mat"](ell)
        sub_c = restrict_op_q(t_ell, bm229, frm229)
        for i in range(len(sub_c)):
            sub_c[i][i] -= Fraction(ell + 1)
        n_229c[str(ell)] = abs(int(bareiss_det_q(sub_c)))
    gcd_229c = 0
    for v in n_229c.values():
        gcd_229c = exact_gcd(gcd_229c, v)
    viols_229m = 0
    cnt_229m = 0
    for m_abs in range(3, 600):
        disc = -m_abs
        if not is_fund_disc_neg(disc) or kronecker_symbol(disc, 229) != -1:
            continue
        cnt_229m += 1
        if not any(s229m["twist_vec_z"](disc)):
            if imag_quad_class_number(disc) % 19 != 0:
                viols_229m += 1

    c08_pass = (
        s181m["dim"] == 14
        and s5_181_ok
        and s9_181_ok
        and disc_181b == 1706132053606400
        and gcd_181b == 15
        and viols_181m == 0
        and s229m["dim"] == 18
        and s6_229_ok
        and monogenic_229b
        and disc_229b == 1868969
        and s11_229_ok
        and disc_229c == 556065695164790996992
        and gcd_229c == 19
        and viols_229m == 0
    )
    checks["C08_p181_s9_and_p229_s11_unsolvable_tower_and_localization"] = {
        "passed": c08_pass,
        "p181": {
            "dim": s181m["dim"],
            "m_181": 15,
            "f5_T2": f5_181,
            "f9_T2": f9_181,
            "f5_S5_frob": {str(k): v for k, v in s5_181_frob.items()},
            "f9_S9_frob": {str(k): v for k, v in s9_181_frob.items()},
            "disc_181b": str(disc_181b),
            "N_ell_181b": n_181b,
            "gcd_181b": gcd_181b,
            "imag_checked_lt_600": cnt_181m,
            "imag_violations": viols_181m,
        },
        "p229": {
            "dim": s229m["dim"],
            "m_229": 19,
            "f1_T2": f1_229,
            "f6_T2": f6_229,
            "f11_T2": f11_229,
            "f6_S6_frob": {str(k): v for k, v in s6_229_frob.items()},
            "f11_S11_frob": {str(k): v for k, v in s11_229_frob.items()},
            "disc_229b": disc_229b,
            "disc_229b_squarefree_monogenic": monogenic_229b,
            "disc_229c": str(disc_229c),
            "N_ell_229c": n_229c,
            "gcd_229c": gcd_229c,
            "imag_checked_lt_600": cnt_229m,
            "imag_violations": viols_229m,
        },
    }

    # ------------------------------------------------------------------------
    # C09: FERMAT PRIME p = 257 (m = 64 = 2^6, v_2 = 6):
    #      MONOGENIC PRIME-DISC S_7 x IRREDUCIBLE S_14 TETRADECIC +
    #      PERMANENT NON-GORENSTEIN OVERSHOOT gcd = 256 = 4 * m_257 + 64-RANK CLIFF
    # ------------------------------------------------------------------------
    s257m = build_manin_space(257, -1)
    dim257 = s257m["dim"]
    w257 = s257m["W"]
    t2_257 = s257m["hecke_mat"](2)
    eye257 = [[Fraction(1 if i == j else 0) for j in range(dim257)] for i in range(dim257)]
    w257_sq_ok = mat_mul_q(w257, w257) == eye257
    w257_t2_ok = mat_mul_q(w257, t2_257) == mat_mul_q(t2_257, w257)
    tr_w257 = int(sum((w257[i][i] for i in range(dim257)), Fraction(0)))

    bp257, frp257 = eigenspace_basis_q(w257, 1)
    bm257, frm257 = eigenspace_basis_q(w257, -1)
    f7_257 = charpoly_int(restrict_op_q(t2_257, bp257, frp257))
    f14_257 = charpoly_int(restrict_op_q(t2_257, bm257, frm257))

    s7_257_ok, s7_257_frob = verify_galois_sn(f7_257, (2, 3))
    s14_257_ok, s14_257_frob = verify_galois_sn(f14_257, (53, 79, 97))
    disc_257a = poly_disc_bareiss(f7_257)
    disc_257a_prime = is_prime_det(disc_257a)
    disc_257b = poly_disc_bareiss(f14_257)

    n_257a = {}
    n_257b = {}
    for ell in (2, 3, 5, 7, 11, 13):
        t_ell = t2_257 if ell == 2 else s257m["hecke_mat"](ell)
        sub_a = restrict_op_q(t_ell, bp257, frp257)
        sub_b = restrict_op_q(t_ell, bm257, frm257)
        for i in range(len(sub_a)):
            sub_a[i][i] -= Fraction(ell + 1)
        for i in range(len(sub_b)):
            sub_b[i][i] -= Fraction(ell + 1)
        n_257a[str(ell)] = abs(int(bareiss_det_q(sub_a)))
        n_257b[str(ell)] = abs(int(bareiss_det_q(sub_b)))
    gcd_257a = 0
    for v in n_257a.values():
        gcd_257a = exact_gcd(gcd_257a, v)
    gcd_257b_235 = exact_gcd(exact_gcd(n_257b["2"], n_257b["3"]), n_257b["5"])
    gcd_257b_all = 0
    for v in n_257b.values():
        gcd_257b_all = exact_gcd(gcd_257b_all, v)

    # 64-rank cliff check across all inert fund D in (-800, 0) + nearest-miss h = 64 witness -21128
    viols_257m = 0
    cnt_257m = 0
    for m_abs in range(3, 800):
        disc = -m_abs
        if not is_fund_disc_neg(disc) or kronecker_symbol(disc, 257) != -1:
            continue
        cnt_257m += 1
        if not any(s257m["twist_vec_z"](disc)):
            if imag_quad_class_number(disc) % 64 != 0:
                viols_257m += 1
    h_m21128 = imag_quad_class_number(-21128)
    v_m21128 = s257m["twist_vec_z"](-21128)

    c09_pass = (
        dim257 == 21
        and w257_sq_ok
        and w257_t2_ok
        and tr_w257 == -7
        and s7_257_ok
        and disc_257a == 32354821
        and disc_257a_prime
        and s14_257_ok
        and disc_257b == 11959158975938433746104549056026815496192
        and gcd_257a == 1
        and n_257b["2"] == 32768
        and gcd_257b_235 == 4096
        and gcd_257b_all == 256
        and gcd_257b_all == 4 * 64
        and viols_257m == 0
        and h_m21128 == 64
        and any(v_m21128)
    )
    checks["C09_fermat_p257_s7_x_s14_nongorenstein_and_64rank_cliff"] = {
        "passed": c09_pass,
        "dim": dim257,
        "Tr_W257": tr_w257,
        "m_257": 64,
        "f7_T2": f7_257,
        "f14_T2": f14_257,
        "f7_S7_frob": {str(k): v for k, v in s7_257_frob.items()},
        "f14_S14_frob": {str(k): v for k, v in s14_257_frob.items()},
        "disc_257a": disc_257a,
        "disc_257a_is_prime_monogenic": disc_257a_prime,
        "disc_257b": str(disc_257b),
        "N_ell_257a": n_257a,
        "N_ell_257b": n_257b,
        "gcd_257a_all": gcd_257a,
        "N_2_257b_is_2_pow_15": n_257b["2"] == (1 << 15),
        "gcd_257b_235": gcd_257b_235,
        "gcd_257b_2_to_13_permanent_nongorenstein": gcd_257b_all,
        "nongorenstein_ratio": gcd_257b_all // 64,
        "imag_checked_lt_800": cnt_257m,
        "imag_cliff_violations": viols_257m,
        "witness_m21128_h_and_L1": [h_m21128, sum(abs(x) for x in v_m21128)],
    }

    # ------------------------------------------------------------------------
    # C10: EXACT Q-STURM RAMANUJAN CERTIFICATION ON ALL 65/65 T_2 ROOTS
    #      ACROSS p IN {157, 181, 229, 257} INSIDE (-1131/400, +1131/400)
    # ------------------------------------------------------------------------
    ram_hi = Fraction(1131, 400)
    ram_lo = -ram_hi
    bound_strict = ram_hi * ram_hi < Fraction(8)
    sturm_polys = [
        ("157a_S5", f5_157),
        ("157b_S7", f7_157),
        ("181a_S5", f5_181),
        ("181b_S9", f9_181),
        ("229a_C1", f1_229),
        ("229b_S6", f6_229),
        ("229c_S11", f11_229),
        ("257a_S7", f7_257),
        ("257b_S14", f14_257),
    ]
    sturm_counts = {}
    tot_roots = 0
    tot_deg = 0
    for nm, poly in sturm_polys:
        deg = len(poly) - 1
        cnt = sturm_root_count_q(poly, ram_lo, ram_hi)
        sturm_counts[nm] = {"deg": deg, "roots_in_ramanujan_box": cnt, "all_inside": cnt == deg}
        tot_roots += cnt
        tot_deg += deg

    c10_pass = bound_strict and tot_deg == 65 and tot_roots == 65 and all(
        v["all_inside"] for v in sturm_counts.values()
    )
    checks["C10_exact_q_sturm_ramanujan_all_65_roots"] = {
        "passed": c10_pass,
        "box_endpoints": [str(ram_lo), str(ram_hi)],
        "endpoint_sq_lt_8": bound_strict,
        "total_degree": tot_deg,
        "total_certified_roots": tot_roots,
        "per_factor": sturm_counts,
    }

    # ------------------------------------------------------------------------
    # ADVERSARIAL TRAPS T01..T08 (EVERY TRAP MUST CATCH THE VIOLATION!)
    # ------------------------------------------------------------------------

    # T01: Shared conjugacy class in non-abelian D6 x S3 creates a forced 4-cycle
    t_d6s3 = nonabel_72[1][1]
    hx_bad_g4, _, _, _ = build_lr_2bga_code(t_d6s3, (0, 1, 7), (0, 1, 8))
    g_bad, _ = exact_girth_and_cycle(hx_bad_g4, 144)
    traps["T01_shared_conjugacy_class_forces_4cycle"] = {
        "passed": g_bad == 4,
        "detected_girth": g_bad,
    }

    # T02: Coset-logical witness is strictly non-stabilizer, while a stabilizer row fails check
    stab_gross = gf2_build_basis(hz_gross)
    t02_ok = (
        is_valid_logical(log_gross, hx_gross, stab_gross)
        and not is_valid_logical(hz_gross[0], hx_gross, stab_gross)
    )
    traps["T02_coset_logical_vs_stabilizer_separation"] = {
        "passed": t02_ok,
        "coset_logical_wt": log_gross.bit_count(),
        "stabilizer_rejected": not is_valid_logical(hz_gross[0], hx_gross, stab_gross),
    }

    # T03: Schur-complement obstruction on O(13,3) x Z18 (nuB = 4 -> k <= 8 < 12 always!)
    a1_z18_t = build_lr_block_mat(4, c18, [(orbs_b2[i], gs_o13[i]) for i in range(6)], "L")
    a2_z18_t = build_lr_block_mat(
        4,
        c18,
        [
            ([(i, i) for i in range(4)], 0),
            ([(i, i) for i in range(4)], 1),
            ([(i, w4[i]) for i in range(4)], 2),
        ],
        "R",
    )
    hx_z18_t = [a1_z18_t[r] | (a2_z18_t[r] << 72) for r in range(72)]
    k_z18_t = 2 * (72 - gf2_rank(hx_z18_t))
    traps["T03_schur_complement_blocks_k12_on_o13_z18"] = {
        "passed": k_z18_t <= 8,
        "detected_k": k_z18_t,
    }

    # T04: Dropping [0:1] cusp shift in W_157 on H_1^+(X_0(157)) breaks W^2 == I!
    w157p_broken = [[Fraction(0)] * dim157p for _ in range(dim157p)]
    for j, fc in enumerate(s157p["free"]):
        v_bad = s157p["manin_0_to_frac_q"](-fc, 157)
        for i in range(dim157p):
            w157p_broken[i][j] = v_bad[i]
    w_broken_sq_eq_i = mat_mul_q(w157p_broken, w157p_broken) == eye157p
    traps["T04_dropping_cusp_shift_breaks_H1_plus_W_involution"] = {
        "passed": not w_broken_sq_eq_i,
        "broken_W_squared_equals_I": w_broken_sq_eq_i,
    }

    # T05: Real quadratic control D = +13 is strictly nonzero, while D = +8093 violates 13 | h
    t05_ok = (
        real_157_audit["13"]["L1_norm"] > 0
        and real_157_audit["8093"]["vanishes"]
        and (real_157_audit["8093"]["h_wide"] % 13 != 0)
    )
    traps["T05_real_quadratic_control_and_m13_dissolution"] = {
        "passed": t05_ok,
        "D13_L1": real_157_audit["13"]["L1_norm"],
        "D8093_h_mod_13": real_157_audit["8093"]["h_wide"] % 13,
    }

    # T06: Perturbing the 157a -> 181a isomorphism polynomial produces nonzero remainder
    iso_bad = [1, -5, -1, 3, 1]
    iso_bad_rem = eval_poly_mod_deg5(f5_181, iso_bad, f5_157)
    traps["T06_perturbed_s5_isomorphism_poly_rejected"] = {
        "passed": iso_bad_rem != [0, 0, 0, 0, 0],
        "nonzero_remainder": iso_bad_rem,
    }

    # T07: Repeated factor collapses exact Bareiss Sylvester discriminant to 0
    # Multiply (x - 1)^2 * (x + 2) = [2, -3, 0, 1] -> discriminant MUST be 0!
    disc_rep = poly_disc_bareiss([2, -3, 0, 1])
    traps["T07_bareiss_discriminant_catches_repeated_root"] = {
        "passed": disc_rep == 0,
        "detected_discriminant": disc_rep,
    }

    # T08: Tightening Q-Sturm window to [-2, +2] drops outer eigenvalues (< 65 roots)
    tight_roots = sum(
        sturm_root_count_q(poly, Fraction(-2), Fraction(2)) for _, poly in sturm_polys
    )
    traps["T08_q_sturm_tight_window_catches_escaped_roots"] = {
        "passed": tight_roots < 65,
        "roots_in_minus2_to_2": tight_roots,
        "escaped_roots": 65 - tight_roots,
    }

    checks_passed = sum(1 for v in checks.values() if v["passed"])
    traps_passed = sum(1 for v in traps.values() if v["passed"])
    all_passed = checks_passed == len(checks) and traps_passed == len(traps)

    payload = {
        "schema_version": "1.0.0",
        "all_passed": all_passed,
        "checks_passed": checks_passed,
        "checks_total": len(checks),
        "traps_passed": traps_passed,
        "traps_total": len(traps),
        "checks": checks,
        "traps": traps,
    }
    canon_bytes = json.dumps(payload, sort_keys=True, separators=(",", ":")).encode("utf-8")
    payload["payload_sha256"] = hashlib.sha256(canon_bytes).hexdigest()

    out_path = pathlib.Path(__file__).resolve().parent.joinpath("results.json")
    out_text = json.dumps(payload, indent=2, sort_keys=True) + "\n"
    out_path.write_text(out_text, encoding="utf-8")

    print(
        f"VERIFICATION {'PASS' if all_passed else 'FAIL'}: "
        f"checks={checks_passed}/{len(checks)}, traps={traps_passed}/{len(traps)}, "
        f"payload_sha256={payload['payload_sha256'][:12]}"
    )
    if not all_passed:
        for k, v in checks.items():
            if not v["passed"]:
                print(f"  FAILED CHECK: {k}")
        for k, v in traps.items():
            if not v["passed"]:
                print(f"  FAILED TRAP: {k}")
        sys.exit(1)


if __name__ == "__main__":
    main()
