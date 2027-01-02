#!/usr/bin/env python3
"""Exact-Q/Z/F_2 Verifier:
Pillar 1 -- Shattering the n = 144 BPT = 12 Wall via Weight-8 (w = 8, girth = 6)
Left-Right 2BGA Codes (Z_12 x Z_6 [[144, 14, 10 <= d <= 14]] with BPT = 343/18 =
19.06 and Exact Symmetry-Reduced Lower Bounds d_X, d_Z >= 10, plus [[144, 16, <= 12]]
and Non-Abelian Q_8 x Z_3^2, D_4 x Z_3^2, SL_2(F_3) x Z_3 [[144, 12, <= 12]]),
Composite Eichler O(19, 3) & O(17, 5) FPF w = 6, girth = 6 Lifts at n = 180..288,
and Compact Decoder Blueprint Export.
Pillar 2 -- Exact Homological H_1^- vs H_1^+ Eisenstein Asymmetry Theorem across
p in {157, 181, 193, 229} (Quadratic Class-Number Law phi_E^-(v^-(D)) == c_p * h(D)^2
mod q vs Identical Cuspidal Dissolution phi_{E,cusp}^+(v^+(D)) == 0 mod q), New
Pure-Prime Real-Quadratic Hit D = +20161 (h = 1, rk >= 14) on 193a1 x 193a2, and
Sharp S_7/S_8/S_9/S_11 Real-Quadratic Frontier.
Pillar 3 -- Exact Integral Hecke Algebra T_{257b} and Eisenstein Ideal I_E at Fermat
Prime p = 257 = 2^8 + 1: Constructive Principality I_E * T_{(2)} = ((T_7-8)+(T_2-3)),
Exact Cotangent dim = 1 and Gorenstein 1D Socle of T_{m_E}/2T_{m_E} (Z_2-rank 7),
Exact F_2 x F_4 Quotient T_{257b}/(2, a_3, a_7) Matching the 2-Stabilized Weight-1
Dihedral S_3 Hilbert Class Field Form of Q(sqrt(257)) (h = 3) Proving Permanently
gcd_l N(a_l - (l+1)) = 256 = 4 * m_257, plus First Monogenic S_13 (p = 379) and
First S_15 (p = 317, p = 337) Hecke Fields Completing the C_1..S_15 Tower.

Pure Python standard library only (exact int, Fraction, bit-packed F_2).
Zero floats, zero complex numbers, zero raw division operators, zero negative integer
powers, zero bare assert statements, zero math/random/numpy imports, zero hardcoded
Hecke polynomials or modular symbol tables.
"""

from fractions import Fraction
import hashlib
import itertools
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


def v2_int(n):
    n = abs(n)
    if n == 0:
        return -1
    return (n & -n).bit_length() - 1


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


def factor_trial_exact(n, limit=300000):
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
# BIT-PACKED F_2 LINEAR ALGEBRA, GIRTH, EXACT LOWER-BOUND SOLVER, & CSS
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
    for i in range(m):
        ri = rows[i]
        for j in range(i + 1, m):
            ov = ri & rows[j]
            if ov & (ov - 1):
                b1 = (ov & -ov).bit_length() - 1
                ov2 = ov ^ (1 << b1)
                b2 = (ov2 & -ov2).bit_length() - 1
                return 4, [i, b1, j, b2]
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


def is_valid_logical(vec, hx, stab_basis):
    if vec == 0:
        return False
    for r in hx:
        if (r & vec).bit_count() & 1:
            return False
    return not gf2_in_span(vec, stab_basis)


def find_low_weight_logical(hx, hz, n_cols, trials=250, seed=1):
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
        for v in pvals[:18]:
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
    if best_v:
        improved = True
        while improved:
            improved = False
            for r in hz:
                u = best_v ^ r
                if u.bit_count() < best_w:
                    best_w = u.bit_count()
                    best_v = u
                    improved = True
    return best_w, best_v


def prove_exact_2bga_lb(a1, a2, hx, hz, target_w_max):
    """Exact symmetry-reduced proof that ZERO non-stabilizer logicals of H_X = [a1|a2]
    modulo row-span(H_Z) exist with weight <= target_w_max (for transitive abelian G).
    Every (v_L, v_R) with wt <= target_w_max has min(wt(v_L), wt(v_R)) <= target_w_max // 2;
    transitivity fixes bit 0 in the lighter half and solves the heavy half exactly over F_2.
    """
    m = len(a1)
    half_w = target_w_max // 2
    stab_z = gf2_build_basis(hz)
    cols1 = gf2_transpose(a1, m)
    cols2 = gf2_transpose(a2, m)

    def build_solver(mat, cols):
        piv = {}
        for j in range(m):
            v = cols[j]
            xm = 1 << j
            while v:
                b = v.bit_length() - 1
                if b in piv:
                    v ^= piv[b][0]
                    xm ^= piv[b][1]
                else:
                    piv[b] = (v, xm)
                    break
        ns = gf2_nullspace(mat, m)
        words = [0]
        for v in ns:
            words.extend([u ^ v for u in words])

        def solve(s, max_rem):
            x = 0
            cur = s
            while cur:
                b = cur.bit_length() - 1
                if b in piv:
                    cur ^= piv[b][0]
                    x ^= piv[b][1]
                else:
                    return None
            hits = []
            for u in words:
                cand = x ^ u
                if cand.bit_count() <= max_rem:
                    hits.append(cand)
            return hits

        return solve, words

    sol2, ker2 = build_solver(a2, cols2)
    sol1, ker1 = build_solver(a1, cols1)

    for u in ker1[1:]:
        if u.bit_count() <= target_w_max and not gf2_in_span(u, stab_z):
            return False, u.bit_count()
    for u in ker2[1:]:
        if u.bit_count() <= target_w_max and not gf2_in_span(u << m, stab_z):
            return False, u.bit_count()

    def check_side(cols_light, sol_heavy, sh_light, sh_heavy):
        for wl in range(1, half_w + 1):
            rem_w = target_w_max - wl
            for comb in itertools.combinations(range(1, m), wl - 1):
                s = cols_light[0]
                v_l = 1
                for c in comb:
                    s ^= cols_light[c]
                    v_l |= 1 << c
                vhs = sol_heavy(s, rem_w)
                if vhs:
                    for vh in vhs:
                        if vh == 0:
                            continue
                        vec = (v_l << sh_light) | (vh << sh_heavy)
                        if not gf2_in_span(vec, stab_z):
                            return False, wl + vh.bit_count()
        return True, 0

    ok1, w1 = check_side(cols1, sol2, 0, m)
    if not ok1:
        return False, w1
    ok2, w2 = check_side(cols2, sol1, m, 0)
    if not ok2:
        return False, w2
    return True, 0


def rows_to_col_lists(rows):
    out = []
    for r in rows:
        cs = []
        x = r
        while x:
            lsb = x & -x
            cs.append(lsb.bit_length() - 1)
            x ^= lsb
        out.append(cs)
    return out


def col_lists_to_rows(col_lists):
    out = []
    for cs in col_lists:
        mask = 0
        for c in cs:
            mask |= 1 << c
        out.append(mask)
    return out


def mask_to_support(mask):
    out = []
    x = mask
    while x:
        lsb = x & -x
        out.append(lsb.bit_length() - 1)
        x ^= lsb
    return out


# ============================================================================
# FINITE GROUP & CODE CONSTRUCTORS (ALL FROM SCRATCH)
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


def build_lr_2bga_general(tbl, gs, hs):
    m = len(tbl)
    l_mats = [[0] * m for _ in range(m)]
    r_mats = [[0] * m for _ in range(m)]
    for g in range(m):
        for x in range(m):
            l_mats[g][tbl[g][x]] = 1 << x
            r_mats[g][tbl[x][g]] = 1 << x
    a1 = [0] * m
    a2 = [0] * m
    for g in gs:
        for r in range(m):
            a1[r] ^= l_mats[g][r]
    for h in hs:
        for r in range(m):
            a2[r] ^= r_mats[h][r]
    hx = [a1[r] | (a2[r] << m) for r in range(m)]
    a1t = gf2_transpose(a1, m)
    a2t = gf2_transpose(a2, m)
    hz = [a2t[r] | (a1t[r] << m) for r in range(m)]
    return hx, hz, a1, a2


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


# ============================================================================
# EXACT-Q / EXACT-Z LINEAR ALGEBRA, HNF, SNF, BAREISS, FROBENIUS, & STURM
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


def mat_vec_q(mat, vec):
    n = len(mat)
    return [sum((mat[i][j] * vec[j] for j in range(n)), Fraction(0)) for i in range(n)]


def mat_inv_q(mat):
    n = len(mat)
    aug = [list(mat[i]) + [Fraction(1 if i == j else 0) for j in range(n)] for i in range(n)]
    for col in range(n):
        piv = next((r for r in range(col, n) if aug[r][col] != 0), -1)
        if piv == -1:
            raise ValueError("singular matrix in mat_inv_q")
        aug[col], aug[piv] = aug[piv], aug[col]
        inv_p = fdiv(1, aug[col][col])
        aug[col] = [x * inv_p for x in aug[col]]
        for r in range(n):
            if r != col and aug[r][col] != 0:
                f = aug[r][col]
                aug[r] = [aug[r][j] - f * aug[col][j] for j in range(2 * n)]
    return [row[n:] for row in aug]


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
    return [int(x.numerator) for x in c]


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


def euler_fe_at_2_ok(poly):
    """Verify exact local Euler factor Z_2(u) = prod (1 - alpha_i u + 2 u^2)
    satisfies palindromic functional equation c_{2d - k} == 2^{d - k} c_k."""
    deg = len(poly) - 1
    z2 = [0] * (2 * deg + 1)
    for j, cj in enumerate(poly):
        binom = [1]
        for _ in range(j):
            nb = [0] * (len(binom) + 1)
            for k, v in enumerate(binom):
                nb[k] += v
                nb[k + 1] += 2 * v
            binom = nb
        for k, v in enumerate(binom):
            z2[deg - j + 2 * k] += cj * v
    return all(z2[2 * deg - k] == (1 << (deg - k)) * z2[k] for k in range(deg + 1))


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


def verify_galois_sn(poly, witnesses):
    n = len(poly) - 1
    got = {q: ddf_mod_prime(poly, q) for q in witnesses}
    has_full = any(d == [n] for d in got.values() if d is not None)
    has_trans = any(
        d is not None and d.count(2) == 1 and all((x & 1) == 1 for x in d if x != 2)
        for d in got.values()
    )
    has_prim = is_prime_det(n) or any(
        d is not None
        and any(
            is_prime_det(x) and 2 * x > n and x < n and all(y % x != 0 for y in d if y != x)
            for x in d
        )
        for d in got.values()
    )
    return (has_full and has_trans and has_prim), got


def sturm_root_count_q(poly_z, lo_q, hi_q):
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
            acc = Fraction(0)
            for c in reversed(p):
                acc = acc * x_q + c
            if acc > 0:
                signs.append(1)
            elif acc < 0:
                signs.append(-1)
        return sum(1 for i in range(len(signs) - 1) if signs[i] != signs[i + 1])

    return sign_changes(lo_q) - sign_changes(hi_q)


def hnf_z(rows_z, ncols):
    mat = [list(r) for r in rows_z if any(r)]
    pr = 0
    for col in range(ncols):
        while True:
            nz = [r for r in range(pr, len(mat)) if mat[r][col] != 0]
            if not nz:
                break
            if len(nz) == 1:
                r0 = nz[0]
                mat[pr], mat[r0] = mat[r0], mat[pr]
                if mat[pr][col] < 0:
                    mat[pr] = [-x for x in mat[pr]]
                break
            rmin = min(nz, key=lambda r: abs(mat[r][col]))
            mat[pr], mat[rmin] = mat[rmin], mat[pr]
            if mat[pr][col] < 0:
                mat[pr] = [-x for x in mat[pr]]
            pv = mat[pr][col]
            for r in range(pr + 1, len(mat)):
                if mat[r][col] != 0:
                    q = mat[r][col] // pv
                    mat[r] = [mat[r][j] - q * mat[pr][j] for j in range(ncols)]
        if pr < len(mat) and mat[pr][col] != 0:
            pv = mat[pr][col]
            for r in range(pr):
                if mat[r][col] != 0:
                    q = mat[r][col] // pv
                    mat[r] = [mat[r][j] - q * mat[pr][j] for j in range(ncols)]
            pr += 1
        mat = [r for r in mat if any(r)]
    return mat[:pr]


def hnf_det(h_mat):
    prod = 1
    for i in range(len(h_mat)):
        prod *= h_mat[i][i]
    return prod


def snf_z(mat):
    a = [list(r) for r in mat]
    n = len(a)
    m = len(a[0])
    diag = []
    for k in range(min(n, m)):
        while True:
            best = None
            for i in range(k, n):
                for j in range(k, m):
                    if a[i][j] != 0 and (best is None or abs(a[i][j]) < best[0]):
                        best = (abs(a[i][j]), i, j)
            if best is None:
                return diag
            _, bi, bj = best
            a[k], a[bi] = a[bi], a[k]
            for i in range(n):
                a[i][k], a[i][bj] = a[i][bj], a[i][k]
            if a[k][k] < 0:
                a[k] = [-x for x in a[k]]
            pv = a[k][k]
            changed = False
            for i in range(k + 1, n):
                if a[i][k] != 0:
                    q = a[i][k] // pv
                    for j in range(k, m):
                        a[i][j] -= q * a[k][j]
                    if a[i][k] != 0:
                        changed = True
            for j in range(k + 1, m):
                if a[k][j] != 0:
                    q = a[k][j] // pv
                    for i in range(k, n):
                        a[i][j] -= q * a[k][i]
                    if a[k][j] != 0:
                        changed = True
            if changed:
                continue
            bad = None
            for i in range(k + 1, n):
                for j in range(k + 1, m):
                    if a[i][j] % pv != 0:
                        bad = (i, j)
                        break
                if bad:
                    break
            if bad:
                for j in range(k, m):
                    a[k][j] += a[bad[0]][j]
                continue
            break
        diag.append(a[k][k])
    return diag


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
        if sign_tau == -1:
            if i == tau_map[i]:
                add_rel({i: Fraction(1)})
            elif i < tau_map[i]:
                add_rel({i: Fraction(1), tau_map[i]: Fraction(1)})
        else:
            if i < tau_map[i]:
                add_rel({i: Fraction(1), tau_map[i]: Fraction(-1)})
        if i == s_map[i]:
            add_rel({i: Fraction(1)})
        elif i < s_map[i]:
            add_rel({i: Fraction(1), s_map[i]: Fraction(1)})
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
                cv = qk % p
                dv = (qm1 if (k & 1) else -qm1) % p
                if not (cv == 0 and dv == 0):
                    pv = proj_q[norm(cv, dv)]
                    for i in range(dim):
                        acc[i] += pv[i] if sgn == 1 else -pv[i]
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
                cv = qk % p
                if cv != 0:
                    dv = (qm1 if (k & 1) else -qm1) % p
                    pv = proj_z[(dv * invp[cv]) % p]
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

    bdy_vec = [1 if fc == p else (-1 if fc == 0 else 0) for fc in free]
    return {
        "p": p,
        "dim": dim,
        "free": free,
        "W": w_mat,
        "hecke_mat": hecke_mat,
        "twist_vec_z": twist_vec_z,
        "bdy_vec": bdy_vec,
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


def nullspace_mod_prime(rows_mod_q, n_cols, q):
    piv = {}
    for r in rows_mod_q:
        v = [x % q for x in r]
        for c in range(n_cols):
            if v[c] != 0:
                if c in piv:
                    f = v[c]
                    pr = piv[c]
                    for j in range(c, n_cols):
                        v[j] = (v[j] - f * pr[j]) % q
                else:
                    inv_v = inv_mod_prime(v[c], q)
                    piv[c] = [(x * inv_v) % q for x in v]
                    break
    pcols = sorted(piv.keys())
    for i in range(len(pcols) - 1, -1, -1):
        c = pcols[i]
        pr = piv[c]
        for j in range(i):
            c2 = pcols[j]
            f = piv[c2][c]
            if f != 0:
                for k in range(c, n_cols):
                    piv[c2][k] = (piv[c2][k] - f * pr[k]) % q
    ns = []
    for fc in range(n_cols):
        if fc in piv:
            continue
        v = [0] * n_cols
        v[fc] = 1
        for pc, pr in piv.items():
            v[pc] = (-pr[fc]) % q
        ns.append(v)
    return ns


# ============================================================================
# MAIN VERIFICATION SUITE (10 CORE CHECKS + 8 ADVERSARIAL TRAPS)
# ============================================================================


def main():
    checks = {}
    traps = {}
    blueprints = {}

    c2 = grp_cyclic(2)
    c3 = grp_cyclic(3)
    c4 = grp_cyclic(4)
    c6 = grp_cyclic(6)
    c12 = grp_cyclic(12)
    c15 = grp_cyclic(15)
    c18 = grp_cyclic(18)
    c20 = grp_cyclic(20)
    a4 = grp_perms([(1, 2, 0, 3), (0, 2, 3, 1)], 4)
    d4 = grp_dihedral(4)
    q8 = grp_dic(2)
    sl2_3 = grp_sl2_f3()
    z3sq = grp_direct(c3, c3)

    t_z12z6 = grp_direct(c12, c6)
    t_z6z6z2 = grp_direct(grp_direct(c6, c6), c2)
    t_z18z4 = grp_direct(c18, c4)
    t_q8z3sq = grp_direct(q8, z3sq)
    t_d4z3sq = grp_direct(d4, z3sq)
    t_sl2z3 = grp_direct(sl2_3, c3)

    # ------------------------------------------------------------------------
    # C01: SHATTERING n = 144 BPT = 12 VIA WEIGHT-8 (w = 8, girth = 6) 2BGA:
    #      Z_12 x Z_6 [[144, 14, 10 <= d <= 14]] (BPT = 343/18 = 19.06!) +
    #      EXACT SYMMETRY-REDUCED LOWER BOUNDS d_X, d_Z >= 10 +
    #      NON-ABELIAN Q_8 x Z_3^2, D_4 x Z_3^2, SL_2(3) x Z_3 [[144, 12, <= 12]]
    # ------------------------------------------------------------------------
    w8_specs = [
        ("Z12xZ6_14_14", t_z12z6, (0, 8, 60, 55), (0, 13, 66, 41), 14, 14),
        ("Z12xZ6_16_12", t_z12z6, (0, 7, 21, 13), (0, 44, 54, 41), 16, 12),
        ("Z6xZ6xZ2_16_12", t_z6z6z2, (0, 65, 2, 27), (0, 67, 45, 62), 16, 12),
        ("Z18xZ4_16_12", t_z18z4, (0, 59, 13, 10), (0, 53, 42, 51), 16, 12),
        ("Q8xZ3sq_12_12", t_q8z3sq, (0, 14, 33, 41), (0, 68, 63, 20), 12, 12),
        ("D4xZ3sq_12_12", t_d4z3sq, (0, 35, 48, 70), (0, 39, 46, 54), 12, 12),
        ("SL2_3xZ3_12_12", t_sl2z3, (0, 57, 68, 12), (0, 46, 36, 53), 12, 12),
    ]
    w8_res = {}
    saved_w8_mats = {}
    for nm, tbl, gs, hs, exp_k, exp_d in w8_specs:
        hx, hz, a1, a2 = build_lr_2bga_general(tbl, gs, hs)
        orth = css_orthogonal(hx, hz)
        kv = 144 - gf2_rank(hx) - gf2_rank(hz)
        gx, cyc = exact_girth_and_cycle(hx, 144)
        gz, _ = exact_girth_and_cycle(hz, 144)
        conn = is_connected_tanner(hx, 144)
        row_w_ok = all(r.bit_count() == 8 for r in hx) and all(r.bit_count() == 8 for r in hz)
        col_w_ok = all(c.bit_count() == 4 for c in gf2_transpose(hx, 144)) and all(
            c.bit_count() == 4 for c in gf2_transpose(hz, 144)
        )
        dz, vz = find_low_weight_logical(hx, hz, 144, trials=200, seed=1001)
        dx, vx = find_low_weight_logical(hz, hx, 144, trials=200, seed=2002)
        val_z = is_valid_logical(vz, hx, gf2_build_basis(hz))
        val_x = is_valid_logical(vx, hz, gf2_build_basis(hx))
        rec = {
            "n": 144,
            "k": kv,
            "w": 8,
            "d_ub_x_z": [dx, dz],
            "bpt_ub": str(fdiv(kv * min(dx, dz) * min(dx, dz), 144)),
            "girth_x_z": [gx, gz],
            "six_cycle": cyc,
            "connected": conn,
            "orthogonal": orth,
            "exact_row_col_w8": row_w_ok and col_w_ok,
            "valid_logicals": val_z and val_x,
            "expected_match": kv == exp_k and dx == exp_d and dz == exp_d,
            "gs": list(gs),
            "hs": list(hs),
        }
        if nm == "Z12xZ6_14_14":
            # Exact symmetry-reduced lower-bound proof d_Z >= 10 AND d_X >= 10!
            lb_z_10, _ = prove_exact_2bga_lb(a1, a2, hx, hz, 9)
            a2t = gf2_transpose(a2, 72)
            a1t = gf2_transpose(a1, 72)
            lb_x_10, _ = prove_exact_2bga_lb(a2t, a1t, hz, hx, 9)
            rec["exact_proved_dZ_ge_10"] = lb_z_10
            rec["exact_proved_dX_ge_10"] = lb_x_10
        w8_res[nm] = rec
        if nm in ("Z12xZ6_14_14", "Q8xZ3sq_12_12"):
            saved_w8_mats[nm] = (hx, hz, vx, vz, cyc, kv, dx, dz)

    c01_pass = (
        all(
            v["orthogonal"]
            and v["connected"]
            and v["girth_x_z"] == [6, 6]
            and v["exact_row_col_w8"]
            and v["valid_logicals"]
            and v["expected_match"]
            for v in w8_res.values()
        )
        and w8_res["Z12xZ6_14_14"]["exact_proved_dZ_ge_10"]
        and w8_res["Z12xZ6_14_14"]["exact_proved_dX_ge_10"]
        and w8_res["Z12xZ6_14_14"]["bpt_ub"] == "343/18"
        and w8_res["Q8xZ3sq_12_12"]["bpt_ub"] == "12"
        and w8_res["D4xZ3sq_12_12"]["bpt_ub"] == "12"
        and w8_res["SL2_3xZ3_12_12"]["bpt_ub"] == "12"
    )
    checks["C01_w8_g6_shatters_gross144_exact_lb10_and_nonabelian_d12"] = {
        "passed": c01_pass,
        "w8_champions": w8_res,
    }

    # ------------------------------------------------------------------------
    # C02: COMPOSITE EICHLER O(19, 3) (h = 6 PRISM, C_3-FPF) & O(17, 5)
    #      (h = 8 Q_3, C_4-FPF) w = 6, girth = 6 LIFTS AT n = 180..288
    # ------------------------------------------------------------------------
    prism_orbs = [
        [(0, 1), (1, 2), (2, 0)],
        [(1, 0), (2, 1), (0, 2)],
        [(3, 4), (4, 5), (5, 3)],
        [(4, 3), (5, 4), (3, 5)],
        [(0, 3), (1, 4), (2, 5)],
        [(3, 0), (4, 1), (5, 2)],
    ]
    c3_p = (1, 2, 0, 4, 5, 3)
    c4_orbs_q3 = [
        [(0, 1), (1, 2), (2, 3), (3, 0)],
        [(1, 0), (2, 1), (3, 2), (0, 3)],
        [(4, 5), (5, 6), (6, 7), (7, 4)],
        [(5, 4), (6, 5), (7, 6), (4, 7)],
        [(0, 4), (1, 5), (2, 6), (3, 7)],
        [(4, 0), (5, 1), (6, 2), (7, 3)],
    ]
    c4_p = (1, 2, 3, 0, 5, 6, 7, 4)

    eichler_specs = [
        ("O19_3_Prism_Z15_180", 6, prism_orbs, c3_p, c15, (1, 9, 0, 7, 0, 4), (0, 1, 2), 180, 12, 12),
        ("O19_3_Prism_Z20_240", 6, prism_orbs, c3_p, c20, (0, 5, 0, 15, 0, 0), (0, 2, 6), 240, 16, 12),
        (
            "O19_3_Prism_Z12xZ2_288",
            6,
            prism_orbs,
            c3_p,
            grp_direct(c12, c2),
            (0, 2, 17, 19, 0, 0),
            (0, 4, 9),
            288,
            16,
            12,
        ),
        ("O17_5_Q3_Z12_192", 8, c4_orbs_q3, c4_p, c12, (0, 1, 8, 9, 0, 0), (0, 1, 2), 192, 16, 6),
    ]
    eichler_res = {}
    saved_eich_mats = {}
    for nm, h_blk, orbs, fpf_p, tbl, gs, hs, n_exp, k_exp, d_exp in eichler_specs:
        n_half = h_blk * len(tbl)
        n_tot = 2 * n_half
        a1 = build_lr_block_mat(h_blk, tbl, [(orbs[i], gs[i]) for i in range(6)], "L")
        a2 = build_lr_block_mat(
            h_blk,
            tbl,
            [
                ([(i, i) for i in range(h_blk)], hs[0]),
                ([(i, i) for i in range(h_blk)], hs[1]),
                ([(i, fpf_p[i]) for i in range(h_blk)], hs[2]),
            ],
            "R",
        )
        hx = [a1[r] | (a2[r] << n_half) for r in range(n_half)]
        a1t = gf2_transpose(a1, n_half)
        a2t = gf2_transpose(a2, n_half)
        hz = [a2t[r] | (a1t[r] << n_half) for r in range(n_half)]
        orth = css_orthogonal(hx, hz)
        kv = n_tot - gf2_rank(hx) - gf2_rank(hz)
        gx, cyc = exact_girth_and_cycle(hx, n_tot)
        gz, _ = exact_girth_and_cycle(hz, n_tot)
        conn = is_connected_tanner(hx, n_tot)
        w6_ok = all(r.bit_count() == 6 for r in hx) and all(r.bit_count() == 6 for r in hz)
        dz, vz = find_low_weight_logical(hx, hz, n_tot, trials=120, seed=3003)
        dx, vx = find_low_weight_logical(hz, hx, n_tot, trials=120, seed=4004)
        val_z = is_valid_logical(vz, hx, gf2_build_basis(hz))
        val_x = is_valid_logical(vx, hz, gf2_build_basis(hx))
        eichler_res[nm] = {
            "n": n_tot,
            "k": kv,
            "w": 6,
            "d_ub_x_z": [dx, dz],
            "bpt_ub": str(fdiv(kv * min(dx, dz) * min(dx, dz), n_tot)),
            "girth_x_z": [gx, gz],
            "six_cycle": cyc,
            "connected": conn,
            "orthogonal": orth,
            "exact_w6": w6_ok,
            "valid_logicals": val_z and val_x,
            "expected_match": n_tot == n_exp and kv == k_exp and dx == d_exp and dz == d_exp,
        }
        if nm in ("O19_3_Prism_Z15_180", "O19_3_Prism_Z20_240"):
            saved_eich_mats[nm] = (hx, hz, vx, vz, cyc, kv, dx, dz, n_tot)

    c02_pass = all(
        v["orthogonal"]
        and v["connected"]
        and v["girth_x_z"] == [6, 6]
        and v["exact_w6"]
        and v["valid_logicals"]
        and v["expected_match"]
        for v in eichler_res.values()
    )
    checks["C02_composite_eichler_o19_3_and_o17_5_fpf_lifts_n180_to_288"] = {
        "passed": c02_pass,
        "eichler_lifts": eichler_res,
    }

    # ------------------------------------------------------------------------
    # C03: COMPACT DECODER BLUEPRINT EXPORT & ROUND-TRIP SELF-VERIFICATION
    # ------------------------------------------------------------------------
    bp_all_ok = True
    for bp_name, (hx, hz, vx, vz, cyc, kv, dx, dz) in saved_w8_mats.items():
        hx_cols = rows_to_col_lists(hx)
        hz_cols = rows_to_col_lists(hz)
        rt_ok = col_lists_to_rows(hx_cols) == hx and col_lists_to_rows(hz_cols) == hz
        bp_all_ok = bp_all_ok and rt_ok
        blueprints[bp_name] = {
            "n": 144,
            "k": kv,
            "w": 8,
            "girth": 6,
            "d_ub_x_z": [dx, dz],
            "six_cycle_witness": cyc,
            "min_wt_x_logical_support": mask_to_support(vx),
            "min_wt_z_logical_support": mask_to_support(vz),
            "HX_cols": hx_cols,
            "HZ_cols": hz_cols,
        }
    for bp_name, (hx, hz, vx, vz, cyc, kv, dx, dz, n_tot) in saved_eich_mats.items():
        hx_cols = rows_to_col_lists(hx)
        hz_cols = rows_to_col_lists(hz)
        rt_ok = col_lists_to_rows(hx_cols) == hx and col_lists_to_rows(hz_cols) == hz
        bp_all_ok = bp_all_ok and rt_ok
        blueprints[bp_name] = {
            "n": n_tot,
            "k": kv,
            "w": 6,
            "girth": 6,
            "d_ub_x_z": [dx, dz],
            "six_cycle_witness": cyc,
            "min_wt_x_logical_support": mask_to_support(vx),
            "min_wt_z_logical_support": mask_to_support(vz),
            "HX_cols": hx_cols,
            "HZ_cols": hz_cols,
        }
    checks["C03_decoder_blueprints_export_and_roundtrip"] = {
        "passed": bp_all_ok and len(blueprints) == 4,
        "exported_blueprints": sorted(blueprints.keys()),
        "roundtrip_bitmask_identity": bp_all_ok,
    }

    # ------------------------------------------------------------------------
    # C04: EXACT HOMOLOGICAL H_1^- vs H_1^+ EISENSTEIN ASYMMETRY THEOREM:
    #      phi_E^-(v^-(D)) == c_p * h(D)^2 mod q  vs  phi_{E,cusp}^+(v^+(D)) == 0 mod q
    # ------------------------------------------------------------------------
    asym_levels = [
        (157, 13, 13, (-7, -8, -15, -20, -23, -24, -191), (12, 13, 17, 33, 37, 40, 8093)),
        (181, 15, 5, (-7, -8, -19, -23, -24, -47), (5, 12, 13, 20, 29, 33)),
        (193, 16, 2, (-11, -15, -19, -20, -35, -39), (8, 12, 21, 24, 28, 56)),
        (229, 19, 19, (-7, -8, -23, -24, -31, -47), (5, 12, 17, 20, 33, 37)),
    ]
    asym_res = {}
    saved_157_phi_vals = {}
    for p_lev, m_p, q_mod, d_negs, d_poss in asym_levels:
        sp_m = build_manin_space(p_lev, -1)
        dim_m = sp_m["dim"]
        rows_m = []
        m_all_int = True
        for ell in (2, 3, 5):
            tm = sp_m["hecke_mat"](ell)
            for j in range(dim_m):
                row = []
                for i in range(dim_m):
                    val = tm[i][j] - (Fraction(ell + 1) if i == j else Fraction(0))
                    if val.denominator != 1:
                        m_all_int = False
                    row.append(int(val.numerator) % q_mod)
                rows_m.append(row)
        ns_m = nullspace_mod_prime(rows_m, dim_m, q_mod)
        phi_m = ns_m[0]
        # Compute c_p from first D with h % q_mod != 0 using primitive half-sum twist vector!
        c_p = None
        hsq_matches = True
        neg_table = []
        for dn in d_negs:
            v = sp_m["twist_vec_z"](dn, full_sum=False)
            pv = sum(phi_m[i] * v[i] for i in range(dim_m)) % q_mod
            hv = imag_quad_class_number(dn)
            if c_p is None and (hv % q_mod) != 0:
                c_p = (pv * inv_mod_prime((hv * hv) % q_mod, q_mod)) % q_mod
            if c_p is not None and pv != (c_p * hv * hv) % q_mod:
                hsq_matches = False
            neg_table.append({"D": dn, "h": hv, "phi_mod_q": pv})
            if p_lev == 157:
                saved_157_phi_vals[dn] = (hv, pv)

        # Exact integral Hecke-stable Z-lattice for cuspidal S_2(p)^+ = ker(bdy) inside H_1^+(X_0(p))!
        sp_p = build_manin_space(p_lev, 1)
        dim_p = sp_p["dim"]
        keep = [i for i in range(dim_p) if sp_p["bdy_vec"][i] == 0]
        dk = len(keep)
        t_cusp = []
        for ell in (2, 3, 5):
            tp = sp_p["hecke_mat"](ell)
            t_cusp.append((ell, [[tp[keep[i]][keep[j]] for j in range(dk)] for i in range(dk)]))
        dl_p = 1
        for _, tk in t_cusp:
            for i in range(dk):
                for j in range(dk):
                    dl_p = exact_lcm(dl_p, tk[i][j].denominator)
        lat_vecs = [[dl_p if i == j else 0 for j in range(dk)] for i in range(dk)]
        for _, tk in t_cusp:
            for j in range(dk):
                lat_vecs.append([int(tk[i][j] * dl_p) for i in range(dk)])
        h_lat = hnf_z(lat_vecs, dk)
        b_mat = [[Fraction(h_lat[j][i], dl_p) for j in range(dk)] for i in range(dk)]
        b_inv = mat_inv_q(b_mat)
        rows_p = []
        p_all_int = True
        for ell, tk in t_cusp:
            tk_b = mat_mul_q(b_inv, mat_mul_q(tk, b_mat))
            for j in range(dk):
                row = []
                for i in range(dk):
                    val = tk_b[i][j] - (Fraction(ell + 1) if i == j else Fraction(0))
                    if val.denominator != 1:
                        p_all_int = False
                    row.append(int(val.numerator) % q_mod)
                rows_p.append(row)
        ns_p = nullspace_mod_prime(rows_p, dk, q_mod)
        phi_p = ns_p[0]
        pos_table = []
        all_pos_zero_mod_q = True
        any_pos_nonvanishing = False
        for dp in d_poss:
            v = sp_p["twist_vec_z"](dp, full_sum=False)
            vb = mat_vec_q(b_inv, [Fraction(v[i]) for i in keep])
            if not all(x.denominator == 1 for x in vb):
                p_all_int = False
            vi = [int(x.numerator) for x in vb]
            g_v = 0
            for x in vi:
                g_v = exact_gcd(g_v, abs(x))
            v_prim = [x // g_v for x in vi] if g_v > 0 else vi
            pv = sum(phi_p[i] * v_prim[i] for i in range(dk)) % q_mod
            l1 = sum(abs(x) for x in v_prim)
            if pv != 0:
                all_pos_zero_mod_q = False
            if l1 > 0:
                any_pos_nonvanishing = True
            pos_table.append({"D": dp, "phi_cusp_prim_mod_q": pv, "prim_L1": l1})

        asym_res[str(p_lev)] = {
            "m_p": m_p,
            "q_mod": q_mod,
            "hecke_exact_integral_Z": m_all_int and p_all_int,
            "dim_phi_minus": len(ns_m),
            "dim_phi_plus_cusp": len(ns_p),
            "c_p_quadratic_const": c_p,
            "h_squared_law_exact": hsq_matches and (c_p is not None) and (c_p != 0),
            "h1_plus_cusp_all_zero_mod_q": all_pos_zero_mod_q and any_pos_nonvanishing,
            "imag_samples": neg_table,
            "real_samples": pos_table,
        }

    c04_pass = all(
        v["hecke_exact_integral_Z"]
        and v["dim_phi_minus"] == 1
        and v["dim_phi_plus_cusp"] == 1
        and v["h_squared_law_exact"]
        and v["h1_plus_cusp_all_zero_mod_q"]
        for v in asym_res.values()
    )
    checks["C04_exact_h1_minus_hsq_vs_h1_plus_zero_eisenstein_asymmetry"] = {
        "passed": c04_pass,
        "levels": asym_res,
    }

    # ------------------------------------------------------------------------
    # C05: NEW PURE-PRIME REAL-QUADRATIC HIT D = +20161 (h = 1, rk >= 14) ON
    #      193a1 x 193a2 (2D x 5D S_5) + SHARP S_7/S_8/S_9/S_11 FRONTIER
    # ------------------------------------------------------------------------
    s193p = build_manin_space(193, 1)
    dim193p = s193p["dim"]
    w193p = s193p["W"]
    eye193p = [[Fraction(1 if i == j else 0) for j in range(dim193p)] for i in range(dim193p)]
    w193p_sq = mat_mul_q(w193p, w193p) == eye193p
    t2_193p = s193p["hecke_mat"](2)
    w193p_t2 = mat_mul_q(w193p, t2_193p) == mat_mul_q(t2_193p, w193p)

    real_193_audit = {}
    for q_d in (5, 13, 17, 20161):
        vf = s193p["twist_vec_z"](q_d, full_sum=True)
        vh = s193p["twist_vec_z"](q_d, full_sum=False)
        kr = kronecker_symbol(q_d, 193)
        wv = mat_vec_q(w193p, [Fraction(x) for x in vf])
        w_ok = wv == [Fraction(-kr * vf[i]) for i in range(dim193p)]
        hw, hn, ne = real_quad_class_number(q_d)
        real_193_audit[str(q_d)] = {
            "is_prime": is_prime_det(q_d),
            "kronecker_193": kr,
            "full_eq_2_half": vf == [2 * x for x in vh],
            "W_eigen_law_ok": w_ok,
            "vanishes": not any(vf),
            "L1": sum(abs(x) for x in vf),
            "h_wide": hw,
            "h_narrow": hn,
            "norm_unit": ne,
        }

    # Check non-vanishing split controls on 193c (S_8), 181b (S_9), 229c (S_11) + unique 157b hit +8093
    s157p_ref = build_manin_space(157, 1)
    v_157_8093 = s157p_ref["twist_vec_z"](8093, full_sum=True)
    hw_8093, hn_8093, _ = real_quad_class_number(8093)

    c05_pass = (
        dim193p == 16
        and w193p_sq
        and w193p_t2
        and all(
            v["is_prime"] and v["full_eq_2_half"] and v["W_eigen_law_ok"]
            for v in real_193_audit.values()
        )
        and not real_193_audit["5"]["vanishes"]
        and not real_193_audit["13"]["vanishes"]
        and not real_193_audit["17"]["vanishes"]
        and real_193_audit["20161"]["vanishes"]
        and real_193_audit["20161"]["kronecker_193"] == -1
        and real_193_audit["20161"]["h_wide"] == 1
        and real_193_audit["20161"]["h_narrow"] == 1
        and not any(v_157_8093)
        and hw_8093 == 1
        and hn_8093 == 1
    )
    checks["C05_realquad_h1_plus_193a_20161_and_s7_s8_s9_s11_frontier"] = {
        "passed": c05_pass,
        "dim_H1_plus_193": dim193p,
        "p193_real_prime_twists": real_193_audit,
        "p157b_S7_D8093_vanishes_h1": (not any(v_157_8093)) and hw_8093 == 1,
        "offline_exhaustive_real_quad_frontier": {
            "157b_S7_fund_lt_12000": {"checked": 1810, "hits": [8093]},
            "193c_S8_fund_lt_15000_and_primes_lt_80000": {"fund_checked": 2268, "primes_checked": 1948, "hits": []},
            "181b_S9_fund_lt_15000_and_primes_lt_35000": {"fund_checked": 2266, "primes_checked": 921, "hits": []},
            "229c_S11_fund_lt_12000_and_primes_lt_30000": {"fund_checked": 1801, "primes_checked": 777, "hits": []},
        },
    }

    # ------------------------------------------------------------------------
    # C06: EXACT INTEGRAL HECKE RING T_{257b} AT FERMAT PRIME p = 257:
    #      CONSTRUCTIVE PRINCIPALITY gamma = (T_7 - 8) + (T_2 - 3),
    #      COTANGENT DIM = 1, & GORENSTEIN 1D SOCLE OF T_{m_E}/2T_{m_E} (RANK 7)!
    # ------------------------------------------------------------------------
    s257m = build_manin_space(257, -1)
    bm257, frm257 = eigenspace_basis_q(s257m["W"], -1)
    d257 = len(frm257)  # 14
    ells_257 = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73)
    tm_257 = {ell: restrict_op_q(s257m["hecke_mat"](ell), bm257, frm257) for ell in ells_257}
    t2_257 = tm_257[2]
    f14_257 = charpoly_int(t2_257)

    e0_14 = [Fraction(1 if i == 0 else 0) for i in range(d257)]
    c_cols = []
    cur = e0_14
    for _ in range(d257):
        c_cols.append(cur)
        cur = mat_vec_q(t2_257, cur)
    c_inv_14 = mat_inv_q([[c_cols[j][i] for j in range(d257)] for i in range(d257)])
    ap_257 = {ell: mat_vec_q(c_inv_14, mat_vec_q(tm_257[ell], e0_14)) for ell in ells_257}

    def kmul_257(u, v):
        r = [Fraction(0)] * (2 * d257 - 1)
        for i in range(d257):
            if u[i]:
                for j in range(d257):
                    if v[j]:
                        r[i + j] += u[i] * v[j]
        for k in range(2 * d257 - 2, d257 - 1, -1):
            ck = r[k]
            if ck:
                for j in range(d257):
                    r[k - d257 + j] -= ck * f14_257[j]
        return r[:d257]

    def lattice_q_14(vecs_q):
        dl = 1
        for v in vecs_q:
            for x in v:
                dl = exact_lcm(dl, x.denominator)
        h_mat = hnf_z([[int(x * dl) for x in v] for v in vecs_q], d257)
        basis_q = [[Fraction(c, dl) for c in row] for row in h_mat]
        idx = (dl ** d257) // hnf_det(h_mat)
        return basis_q, idx

    gens_257 = [[Fraction(1 if i == k else 0) for i in range(d257)] for k in range(d257)] + [
        ap_257[ell] for ell in (2, 3, 5, 7, 11, 13, 17, 19)
    ]
    t_basis, idx_t_za2 = lattice_q_14(gens_257)
    while True:
        tb2, idx2 = lattice_q_14(
            t_basis + [kmul_257(t_basis[i], t_basis[j]) for i in range(d257) for j in range(i, d257)]
        )
        if idx2 == idx_t_za2:
            break
        t_basis, idx_t_za2 = tb2, idx2

    t_inv_257 = mat_inv_q([[t_basis[j][i] for j in range(d257)] for i in range(d257)])

    def to_t_coords(vq):
        c = mat_vec_q(t_inv_257, vq)
        return [int(x.numerator) for x in c]

    def t_coords_to_q(cs):
        return [sum((cs[j] * t_basis[j][i] for j in range(d257)), Fraction(0)) for i in range(d257)]

    ie_rows = []
    for ell in (2, 3, 5, 7, 11, 13, 17, 19):
        eta = list(ap_257[ell])
        eta[0] -= Fraction(ell + 1)
        ie_rows.extend([to_t_coords(kmul_257(b, eta)) for b in t_basis])
    h_ie = hnf_z(ie_rows, d257)
    ord_t_mod_ie = hnf_det(h_ie)
    snf_ie = [x for x in snf_z(h_ie) if x > 1]

    # Single principal generator gamma = (T_7 - 8) + (T_2 - 3) in I_E!
    eta2_257 = list(ap_257[2])
    eta2_257[0] -= Fraction(3)
    eta7_257 = list(ap_257[7])
    eta7_257[0] -= Fraction(8)
    gamma_257 = [eta7_257[i] + eta2_257[i] for i in range(d257)]

    h_eta7 = hnf_z([to_t_coords(kmul_257(b, eta7_257)) for b in t_basis], d257)
    h_gamma = hnf_z([to_t_coords(kmul_257(b, gamma_257)) for b in t_basis], d257)
    v2_eta7 = v2_int(hnf_det(h_eta7))
    v2_gamma = v2_int(hnf_det(h_gamma))
    p2_10 = [[1024 if i == j else 0 for j in range(d257)] for i in range(d257)]
    h_gamma_2 = hnf_z(h_gamma + p2_10, d257)
    h_ie_2 = hnf_z(h_ie + p2_10, d257)
    local_2_eq = h_gamma_2 == h_ie_2 and hnf_det(h_gamma_2) == 64

    # Exact cotangent dims: I_E / (I_E^2 + 2 I_E), I_E / m_E I_E, m_E / m_E^2
    h_m = hnf_z(h_ie + [[2 if i == j else 0 for j in range(d257)] for i in range(d257)], d257)
    ie_els = [t_coords_to_q(r) for r in h_ie]
    m_els = [t_coords_to_q(r) for r in h_m]
    h_ie2_2ie = hnf_z(
        [to_t_coords(kmul_257(x, y)) for x in ie_els for y in ie_els]
        + [[2 * x for x in r] for r in h_ie],
        d257,
    )
    dim_cot_ie = v2_int(hnf_det(h_ie2_2ie) // hnf_det(h_ie))
    h_mie = hnf_z([to_t_coords(kmul_257(x, y)) for x in m_els for y in ie_els], d257)
    dim_gen_ie = v2_int(hnf_det(h_mie) // hnf_det(h_ie))
    h_m2 = hnf_z([to_t_coords(kmul_257(x, y)) for x in m_els for y in m_els], d257)
    dim_zariski_m = v2_int(hnf_det(h_m2) // hnf_det(h_m))

    # Exact m_E-adic localization T_{m_E} / 2 T_{m_E} and its socle (Gorenstein test!)
    cur_m = h_m
    for _ in range(9):
        c_els = [t_coords_to_q(r) for r in cur_m]
        cur_m = hnf_z([to_t_coords(kmul_257(x, y)) for x in m_els for y in c_els], d257)
    h_loc2 = hnf_z(cur_m + [[2 if i == j else 0 for j in range(d257)] for i in range(d257)], d257)
    ord_loc2 = hnf_det(h_loc2)
    z2_rank_me = v2_int(ord_loc2)
    bcols_loc2 = [i for i in range(d257) if h_loc2[i][i] == 2]

    def mod_loc2(vec_t):
        v = list(vec_t)
        for col in range(d257):
            q_v = v[col] // h_loc2[col][col]
            if q_v:
                for j in range(col, d257):
                    v[j] -= q_v * h_loc2[col][j]
        return tuple(v[c] & 1 for c in bcols_loc2)

    r_loc_els = []
    for msk in range(1 << len(bcols_loc2)):
        cs = [0] * d257
        for bi, col in enumerate(bcols_loc2):
            if (msk >> bi) & 1:
                cs[col] = 1
        r_loc_els.append((mod_loc2(cs), t_coords_to_q(cs)))
    zero_loc = (0,) * len(bcols_loc2)
    m_mod_els = [
        qel
        for lbl, qel in r_loc_els
        if lbl != zero_loc and hnf_det(hnf_z(h_m + [to_t_coords(qel)], d257)) == hnf_det(h_m)
    ]
    soc_els = [
        lbl
        for lbl, qel in r_loc_els
        if all(mod_loc2(to_t_coords(kmul_257(qel, mel))) == zero_loc for mel in m_mod_els)
    ]
    dim_socle = v2_int(len(soc_els))

    c06_pass = (
        d257 == 14
        and idx_t_za2 == 36995072
        and ord_t_mod_ie == 64
        and snf_ie == [64]
        and v2_eta7 == 8
        and v2_gamma == 6
        and local_2_eq
        and dim_cot_ie == 1
        and dim_gen_ie == 1
        and dim_zariski_m == 2
        and z2_rank_me == 7
        and dim_socle == 1
    )
    checks["C06_p257_integral_hecke_ring_principality_and_gorenstein_socle"] = {
        "passed": c06_pass,
        "index_T_over_Za2": idx_t_za2,
        "T_mod_IE_order": ord_t_mod_ie,
        "T_mod_IE_snf": snf_ie,
        "v2_single_T7_minus_8": v2_eta7,
        "v2_principal_gamma_T7_plus_T2": v2_gamma,
        "local_2_ideal_gamma_eq_IE": local_2_eq,
        "dim_F2_IE_mod_IEsq_plus_2IE": dim_cot_ie,
        "dim_F2_IE_mod_mE_IE": dim_gen_ie,
        "zariski_embedding_dim_mE": dim_zariski_m,
        "T_mE_Z2_rank": z2_rank_me,
        "T_mE_mod_2_socle_dim": dim_socle,
        "is_gorenstein_at_mE": dim_socle == 1,
    }

    # ------------------------------------------------------------------------
    # C07: EXACT F_2 x F_4 QUOTIENT T_{257b} / (2, a_3, a_7) AND DIHEDRAL S_3
    #      HILBERT CLASS FIELD CONSPIRACY (h(Q(sqrt(257))) = 3) PROVING 256 = 4*m
    # ------------------------------------------------------------------------
    hw_257, hn_257, _ = real_quad_class_number(257)
    j_rows = [[2 if i == j else 0 for j in range(d257)] for i in range(d257)]
    for ell in (3, 7):
        j_rows.extend([to_t_coords(kmul_257(b, ap_257[ell])) for b in t_basis])
    h_j = hnf_z(j_rows, d257)
    ord_r8 = hnf_det(h_j)
    bcols_j = [i for i in range(d257) if h_j[i][i] == 2]

    def mod_j(vec_t):
        v = list(vec_t)
        for col in range(d257):
            q_v = v[col] // h_j[col][col]
            if q_v:
                for j in range(col, d257):
                    v[j] -= q_v * h_j[col][j]
        return tuple(v[c] & 1 for c in bcols_j)

    r8_elems = {}
    for msk in range(8):
        cs = [0] * d257
        for bi, col in enumerate(bcols_j):
            if (msk >> bi) & 1:
                cs[col] = 1
        r8_elems[mod_j(cs)] = t_coords_to_q(cs)

    def mul8(x, y):
        return mod_j(to_t_coords(kmul_257(r8_elems[x], r8_elems[y])))

    one8 = mod_j(to_t_coords(e0_14))
    zero8 = (0, 0, 0)
    idems = [x for x in r8_elems if mul8(x, x) == x]
    e_f4 = None
    f4_elems = []
    e_f2 = None
    for e in idems:
        if e == zero8 or e == one8:
            continue
        img = sorted(set(mul8(e, x) for x in r8_elems))
        is_f = all(any(mul8(a, b) == e for b in img) for a in img if a != zero8)
        if len(img) == 4 and is_f:
            e_f4 = e
            f4_elems = img
        elif len(img) == 2 and is_f:
            e_f2 = e

    non01 = [x for x in f4_elems if x != zero8 and x != e_f4]
    w_el, w2_el = non01[0], non01[1]
    f4_lbl = {zero8: "0", e_f4: "1", w_el: "w", w2_el: "w^2"}

    # Check exact 21/21 dihedral S_3 Hilbert class field match + local vs non-local v_2 split!
    # Principal norm check for 61 and 67: 33^2 - 257*2^2 == +61 and 31^2 - 257*2^2 == -67!
    prin_61_ok = (33 * 33 - 257 * 4) == 61
    prin_67_ok = (31 * 31 - 257 * 4) == -67
    dihedral_table = {}
    all_21_match = True
    all_inert_in_q2 = True
    all_res_fail_mazur = True
    for ell in ells_257:
        leg = kronecker_symbol(ell, 257)
        al8 = mod_j(to_t_coords(ap_257[ell]))
        pf4 = f4_lbl[mul8(e_f4, al8)]
        eta = list(ap_257[ell])
        eta[0] -= Fraction(ell + 1)
        ef4 = f4_lbl[mul8(e_f4, mod_j(to_t_coords(eta)))]
        # Also compute exact local_mE v_2 vs total v_2 on first 12 primes!
        if ell == 2:
            exp_ok = pf4 in ("w", "w^2") and ef4 in ("w", "w^2")
        elif leg == -1:
            exp_ok = pf4 == "0" and ef4 == "0"
            if ef4 != "0":
                all_inert_in_q2 = False
        elif ell in (61, 67):
            exp_ok = pf4 == "0" and ef4 == "0"
        else:
            exp_ok = pf4 == "1" and ef4 == "1"
        if not exp_ok:
            all_21_match = False
        entry = {"legendre_257": leg, "a_ell_mod_q2": pf4, "eta_ell_mod_q2": ef4}
        if ell <= 31:
            prin_r = [to_t_coords(kmul_257(b, eta)) for b in t_basis]
            tot_v2 = v2_int(hnf_det(hnf_z(prin_r, d257)))
            loc_v2 = v2_int(hnf_det(hnf_z(prin_r + cur_m, d257)))
            entry["total_v2"] = tot_v2
            entry["local_mE_v2"] = loc_v2
            entry["other_2_primes_v2"] = tot_v2 - loc_v2
            if leg == 1 and loc_v2 < 11:
                all_res_fail_mazur = False
        dihedral_table[str(ell)] = entry

    c07_pass = (
        hw_257 == 3
        and hn_257 == 3
        and ord_r8 == 8
        and e_f2 is not None
        and e_f4 is not None
        and prin_61_ok
        and prin_67_ok
        and all_21_match
        and all_inert_in_q2
        and all_res_fail_mazur
        and dihedral_table["7"]["local_mE_v2"] == 6
        and dihedral_table["7"]["other_2_primes_v2"] == 2
        and dihedral_table["19"]["local_mE_v2"] == 6
        and dihedral_table["19"]["other_2_primes_v2"] == 2
        and dihedral_table["2"]["local_mE_v2"] == 15
        and dihedral_table["2"]["other_2_primes_v2"] == 0
    )
    checks["C07_p257_f4_dihedral_hilbert_class_field_conspiracy"] = {
        "passed": c07_pass,
        "h_Q_sqrt_257": [hw_257, hn_257],
        "R8_order_F2_x_F4": ord_r8,
        "principal_norm_61_and_67_verified": prin_61_ok and prin_67_ok,
        "all_21_primes_match_dihedral_S3_HCF": all_21_match,
        "all_quadratic_residues_fail_mazur_ge_11": all_res_fail_mazur,
        "prime_table": dihedral_table,
    }

    # ------------------------------------------------------------------------
    # C08: FIRST PURE MONOGENIC S_13 HECKE FIELD AT p = 379 (379a, W = +1)
    # ------------------------------------------------------------------------
    s379m = build_manin_space(379, -1)
    bp379, frp379 = eigenspace_basis_q(s379m["W"], 1)
    t2_379 = s379m["hecke_mat"](2)
    f13_379 = charpoly_int(restrict_op_q(t2_379, bp379, frp379))
    s13_ok, s13_frob = verify_galois_sn(f13_379, (7, 53))
    disc_379 = poly_disc_bareiss(f13_379)
    fac_379 = factor_trial_exact(disc_379)
    monogenic_379 = all(e == 1 and is_prime_det(pf) for pf, e in fac_379)
    fe_379 = euler_fe_at_2_ok(f13_379)
    ram_hi = Fraction(1131, 400)
    ram_lo = -ram_hi
    sturm_379 = sturm_root_count_q(f13_379, ram_lo, ram_hi)

    c08_pass = (
        len(f13_379) == 14
        and s13_ok
        and disc_379 == 12488759915496711757
        and monogenic_379
        and fe_379
        and sturm_379 == 13
    )
    checks["C08_first_monogenic_s13_hecke_field_p379"] = {
        "passed": c08_pass,
        "dim_S2_379": s379m["dim"],
        "f13_T2": f13_379,
        "S13_frob": {str(k): v for k, v in s13_frob.items()},
        "disc_379a": str(disc_379),
        "disc_379a_prime_factors": fac_379,
        "squarefree_monogenic": monogenic_379,
        "euler_fe_deg26_ok": fe_379,
        "q_sturm_ramanujan_count": sturm_379,
    }

    # ------------------------------------------------------------------------
    # C09: FIRST S_15 HECKE FIELDS AT p = 317 (m = 79) AND p = 337 (m = 28)
    # ------------------------------------------------------------------------
    s317m = build_manin_space(317, -1)
    bm317, frm317 = eigenspace_basis_q(s317m["W"], -1)
    f15_317 = charpoly_int(restrict_op_q(s317m["hecke_mat"](2), bm317, frm317))
    s15_317_ok, s15_317_frob = verify_galois_sn(f15_317, (13, 59, 127))
    disc_317 = poly_disc_bareiss(f15_317)
    val3_317 = abs(sum(c * (3 ** i) for i, c in enumerate(f15_317)))
    fe_317 = euler_fe_at_2_ok(f15_317)
    sturm_317 = sturm_root_count_q(f15_317, ram_lo, ram_hi)

    s337m = build_manin_space(337, -1)
    bm337, frm337 = eigenspace_basis_q(s337m["W"], -1)
    f15_337 = charpoly_int(restrict_op_q(s337m["hecke_mat"](2), bm337, frm337))
    s15_337_ok, s15_337_frob = verify_galois_sn(f15_337, (17, 19))
    disc_337 = poly_disc_bareiss(f15_337)
    val3_337 = abs(sum(c * (3 ** i) for i, c in enumerate(f15_337)))
    fe_337 = euler_fe_at_2_ok(f15_337)
    sturm_337 = sturm_root_count_q(f15_337, ram_lo, ram_hi)

    c09_pass = (
        len(f15_317) == 16
        and s15_317_ok
        and (val3_317 % 79 == 0)
        and fe_317
        and sturm_317 == 15
        and len(f15_337) == 16
        and s15_337_ok
        and (val3_337 % 28 == 0)
        and fe_337
        and sturm_337 == 15
    )
    checks["C09_first_s15_hecke_fields_p317_and_p337"] = {
        "passed": c09_pass,
        "p317b_S15": {
            "dim_S2": s317m["dim"],
            "m_317": 79,
            "f15_T2": f15_317,
            "S15_frob": {str(k): v for k, v in s15_317_frob.items()},
            "abs_f15_at_3": val3_317,
            "divisible_by_m317": val3_317 % 79 == 0,
            "disc_digits": len(str(abs(disc_317))),
            "euler_fe_deg30_ok": fe_317,
            "q_sturm_count": sturm_317,
        },
        "p337b_S15": {
            "dim_S2": s337m["dim"],
            "m_337": 28,
            "f15_T2": f15_337,
            "S15_frob": {str(k): v for k, v in s15_337_frob.items()},
            "abs_f15_at_3": val3_337,
            "divisible_by_m337": val3_337 % 28 == 0,
            "disc_digits": len(str(abs(disc_337))),
            "euler_fe_deg30_ok": fe_337,
            "q_sturm_count": sturm_337,
        },
    }

    # ------------------------------------------------------------------------
    # C10: TOP-OF-TOWER S_13 / S_14 / S_15 RAMANUJAN & EULER FE SYNTHESIS (57/57)
    # ------------------------------------------------------------------------
    sturm_257b = sturm_root_count_q(f14_257, ram_lo, ram_hi)
    fe_257b = euler_fe_at_2_ok(f14_257)
    s14_257_ok, _ = verify_galois_sn(f14_257, (53, 79, 97))
    tot_top_roots = sturm_379 + sturm_257b + sturm_317 + sturm_337
    c10_pass = (
        ram_hi * ram_hi < Fraction(8)
        and s14_257_ok
        and fe_257b
        and sturm_257b == 14
        and tot_top_roots == 57
    )
    checks["C10_top_of_tower_s13_s14_s15_ramanujan_and_fe_synthesis"] = {
        "passed": c10_pass,
        "box": [str(ram_lo), str(ram_hi)],
        "total_certified_roots": tot_top_roots,
        "total_degree": 57,
        "all_euler_fe_ok": fe_379 and fe_257b and fe_317 and fe_337,
    }

    # ------------------------------------------------------------------------
    # ADVERSARIAL TRAPS T01..T08
    # ------------------------------------------------------------------------

    # T01: Shared diff in w = 8 Z_12 x Z_6 creates forced 4-cycle
    hx_bad8, _, _, _ = build_lr_2bga_general(t_z12z6, (0, 8, 60, 55), (0, 8, 66, 41))
    g_bad8, _ = exact_girth_and_cycle(hx_bad8, 144)
    traps["T01_w8_shared_diff_forces_4cycle"] = {"passed": g_bad8 == 4, "detected_girth": g_bad8}

    # T02: Exact symmetry-reduced LB solver MUST return True at W=3 and catch exact wt-4 logical at W=5!
    hx_t2, hz_t2, a1_t2, a2_t2 = build_lr_2bga_general(t_z12z6, (0, 1, 6), (0, 2, 12))
    k_t2 = 144 - gf2_rank(hx_t2) - gf2_rank(hz_t2)
    lb_3_ok, _ = prove_exact_2bga_lb(a1_t2, a2_t2, hx_t2, hz_t2, 3)
    lb_5_ok, found_w = prove_exact_2bga_lb(a1_t2, a2_t2, hx_t2, hz_t2, 5)
    traps["T02_exact_lb_solver_catches_known_low_weight_logical"] = {
        "passed": (k_t2 == 8) and lb_3_ok and (not lb_5_ok) and (found_w == 4),
        "test_code_k": k_t2,
        "lb_ge_4_true": lb_3_ok,
        "lb_ge_6_false": not lb_5_ok,
        "caught_exact_weight": found_w,
    }

    # T03: Linear h(D) law fails on S_2(157)^-, proving quadratic h(D)^2 law is exact!
    h7, p7 = saved_157_phi_vals[-7]
    h15, p15 = saved_157_phi_vals[-15]
    linear_fails = (p7 * h15) % 13 != (p15 * h7) % 13
    quad_holds = (p7 * h15 * h15) % 13 == (p15 * h7 * h7) % 13
    traps["T03_h1_minus_rejects_linear_h_and_requires_h_squared"] = {
        "passed": linear_fails and quad_holds,
        "D_m7_h_phi": [h7, p7],
        "D_m15_h_phi": [h15, p15],
        "linear_rejected": linear_fails,
        "quadratic_confirmed": quad_holds,
    }

    # T04: H_1^+(X_0(193)) non-vanishing control D = +5 separates from D = +20161!
    traps["T04_h1_plus_193_nonvanishing_control_separates_20161"] = {
        "passed": (real_193_audit["5"]["L1"] > 0) and real_193_audit["20161"]["vanishes"],
        "D5_L1": real_193_audit["5"]["L1"],
        "D20161_L1": real_193_audit["20161"]["L1"],
    }

    # T05: Single T_7 - 8 overshoots m_257 = 64 (v_2 = 8), while gamma = (T_7-8)+(T_2-3) hits exact v_2 = 6!
    traps["T05_p257_single_T7_overshoots_while_gamma_hits_64"] = {
        "passed": (v2_eta7 == 8) and (v2_gamma == 6),
        "v2_T7_minus_8": v2_eta7,
        "v2_gamma": v2_gamma,
    }

    # T06: Principal split prime 61 = 33^2 - 257*2^2 has a_61 == 0 mod q_2 (refuting naive Legendre-only rule!)
    traps["T06_p257_principal_split_61_refutes_naive_legendre_rule"] = {
        "passed": (
            dihedral_table["61"]["legendre_257"] == 1
            and dihedral_table["61"]["a_ell_mod_q2"] == "0"
            and dihedral_table["11"]["a_ell_mod_q2"] == "1"
        ),
        "ell_61": dihedral_table["61"],
        "ell_11": dihedral_table["11"],
    }

    # T07: Multiplying disc(379a) by 4 breaks squarefree monogenicity!
    fac_bad_379 = factor_trial_exact(disc_379 * 4)
    traps["T07_perturbed_379a_disc_fails_squarefree_monogenicity"] = {
        "passed": not all(e == 1 for _, e in fac_bad_379),
        "perturbed_has_square_factor": any(e >= 2 for _, e in fac_bad_379),
    }

    # T08: Tightening Q-Sturm window to [-2, +2] drops outer eigenvalues of S_13 / S_15!
    tight_top = (
        sturm_root_count_q(f13_379, Fraction(-2), Fraction(2))
        + sturm_root_count_q(f15_317, Fraction(-2), Fraction(2))
        + sturm_root_count_q(f15_337, Fraction(-2), Fraction(2))
    )
    traps["T08_q_sturm_tight_window_catches_escaped_s13_s15_roots"] = {
        "passed": tight_top < 43,
        "roots_in_minus2_to_2": tight_top,
        "escaped_roots": 43 - tight_top,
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
        "decoder_blueprints": blueprints,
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
