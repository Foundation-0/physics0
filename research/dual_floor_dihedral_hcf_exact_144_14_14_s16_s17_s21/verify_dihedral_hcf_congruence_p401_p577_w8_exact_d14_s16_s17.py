#!/usr/bin/env python3
"""Exact stdlib verification suite for:
  1. Universal Dual-Floor Dihedral Hilbert Class Field (HCF) Mod-2 Congruence &
     Eisenstein Collision Theorem across p in {229 (h=3, m=19 odd control),
     257 (h=3, m=64, F_4), 401 (h=5, m=100, F_16, 16x inert vs 4x split-41), and
     577 (h=7, m=48, F_8 x F_8, 64x inert vs 4x split-2)}, with
     exact constructive 2-local principal generators gamma, exact HNF equality
     (gamma * M)_2 == (I_E * M)_2, and exact Nakayama-Faithfulness Gorenstein
     1D-socle proofs on H_1(X_0(p), Z)^-_{W=-1}.
  2. Exact Meet-in-the-Middle + Pigeonhole Multi-Index Hashing (MIH) distance
     closure for weight-8 girth-6 Z_12 x Z_6 [[144, 14, 14]] (d_X = d_Z = 14,
     BPT = 343/18) and [[144, 16, 12]] (d_X = d_Z = 12, BPT = 16), plus exact
     2-orbit Pigeonhole-MIH distance closure [[180, 12, 12]] and Orbit-Stabilizer
     Tanner automorphism taxonomy for composite Eichler O(19, 3) Prism lifts
     (180 strictly non-2BGA, 240 strictly non-abelian-BB, 288 accidental abelian-BB).
  3. Completing the unbroken C_1..S_17 symmetric Hecke tower via first S_16
     (p = 463a) and first S_17 (p = 349b, 373b) Hecke fields + bonus S_21
     (p = 401b), certified with exact Jordan/Dedekind Frobenius witnesses,
     Bareiss discriminants, local Euler FEs at 2, and 71/71 exact Q-Sturm
     Ramanujan roots inside (-1131/400, +1131/400).

Pure Python stdlib exact arithmetic (int / Fraction / bit-packed F_2).
Zero floats, zero bare asserts, zero external dependencies, deterministic.
"""

from fractions import Fraction
import hashlib
from itertools import permutations, product
import json
import pathlib
import sys


# ============================================================================
# EXACT INTEGER & RATIONAL PRIMITIVES
# ============================================================================


def fdiv(a, b):
    fa = a if isinstance(a, Fraction) else Fraction(a)
    fb = b if isinstance(b, Fraction) else Fraction(b)
    if fb == 0:
        raise ZeroDivisionError("division by zero")
    return Fraction(fa.numerator * fb.denominator, fa.denominator * fb.numerator)


def exact_gcd(a, b):
    a = abs(a)
    b = abs(b)
    while b:
        a, b = b, a % b
    return a


def exact_lcm(a, b):
    if a == 0 or b == 0:
        return 0
    return abs(a // exact_gcd(a, b) * b)


def isqrt_exact(n):
    if n < 0:
        raise ValueError("negative integer square root")
    if n < 2:
        return n
    x = 1 << ((n.bit_length() + 1) >> 1)
    while True:
        y = (x + n // x) >> 1
        if y >= x:
            return x
        x = y


def v2_int(n):
    if n == 0:
        return -1
    n = abs(n)
    return (n & -n).bit_length() - 1


def inv_mod_prime(a, p):
    a %= p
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
    if n < 0:
        return -kronecker_symbol(a, -n) if a < 0 else kronecker_symbol(a, -n)
    if (n & 1) == 0:
        if (a & 1) == 0:
            return 0
        s = 1
        while (n & 1) == 0:
            n >>= 1
            if (a & 7) in (3, 5):
                s = -s
        return s * kronecker_symbol(a, n)
    a %= n
    res = 1
    while a != 0:
        while (a & 1) == 0:
            a >>= 1
            if (n & 7) in (3, 5):
                res = -res
        a, n = n, a
        if (a & 3) == 3 and (n & 3) == 3:
            res = -res
        a %= n
    return res if n == 1 else 0


class DetXorshift64:
    def __init__(self, seed):
        self.state = (seed & ((1 << 64) - 1)) or 1

    def next_u64(self):
        x = self.state
        x ^= (x << 13) & ((1 << 64) - 1)
        x ^= x >> 7
        x ^= (x << 17) & ((1 << 64) - 1)
        self.state = x
        return x

    def shuffle(self, lst):
        for i in range(len(lst) - 1, 0, -1):
            j = self.next_u64() % (i + 1)
            lst[i], lst[j] = lst[j], lst[i]


# ============================================================================
# EXACT REAL-QUADRATIC CLASS GROUP Cl(Q(sqrt(p))) VIA BINARY QUADRATIC FORMS
# ============================================================================


def real_quad_class_number(disc):
    """Exact wide and narrow class numbers of real quadratic discriminant disc == 1 mod 4."""
    s = isqrt_exact(disc)
    forms = []
    for a in range(1, s + 1):
        for b in range(s, 0, -1):
            if ((b - disc) & 1) != 0:
                continue
            if not (s - b < 2 * a < s + b):
                continue
            num = disc - b * b
            if num <= 0 or (num % (4 * a)) != 0:
                continue
            forms.append((a, b, -(num // (4 * a))))
            forms.append((-a, b, num // (4 * a)))
    fset = set(forms)
    vis = set()
    cycles = []
    for f in sorted(fset):
        if f in vis:
            continue
        cyc = []
        cur = f
        while cur not in vis:
            vis.add(cur)
            cyc.append(cur)
            a, b, c = cur
            ac = abs(c)
            q = (s + b) // (2 * ac)
            b2 = 2 * ac * q - b
            c2 = (b2 * b2 - disc) // (4 * c)
            cur = (c, b2, c2)
        cycles.append(cyc)
    prin_pos = (1, s if ((s - disc) & 1) == 0 else (s - 1), 0)
    prin_pos = (prin_pos[0], prin_pos[1], (prin_pos[1] * prin_pos[1] - disc) // 4)
    prin_neg = (-prin_pos[0], prin_pos[1], -prin_pos[2])
    norm_neg = False
    for cyc in cycles:
        if prin_pos in cyc and prin_neg in cyc:
            norm_neg = True
            break
    h_narrow = len(cycles)
    h_wide = h_narrow if norm_neg else (h_narrow // 2)
    return h_wide, h_narrow, norm_neg


def build_real_quad_class_group(p):
    """Exact indefinite binary quadratic form class group Cl(Q(sqrt(p))) for prime p == 1 mod 4."""
    s = isqrt_exact(p)

    def xgcd(x, y):
        ox, x = x, y
        os, sv = 1, 0
        ot, tv = 0, 1
        while x:
            q = ox // x
            ox, x = x, ox - q * x
            os, sv = sv, os - q * sv
            ot, tv = tv, ot - q * tv
        if ox < 0:
            ox, os, ot = -ox, -os, -ot
        return ox, os, ot

    def reduce_form(a, b, c):
        while True:
            if 0 < b <= s and s - b < 2 * abs(a) < s + b:
                return (a, b, c)
            ac = abs(c)
            if ac > s:
                rem = (-b) % (2 * ac)
                if rem > ac:
                    rem -= 2 * ac
                r = rem
            else:
                rem = (s - (-b)) % (2 * ac)
                r = s - rem
            a, b, c = c, r, (r * r - p) // (4 * c)

    def rho(f):
        a, b, c = f
        ac = abs(c)
        rem = (s - (-b)) % (2 * ac)
        r = s - rem
        return (c, r, (r * r - p) // (4 * c))

    def cycle_rep_pos(f):
        f = reduce_form(f[0], f[1], f[2])
        seen = []
        cur = f
        while cur not in seen:
            seen.append(cur)
            cur = rho(cur)
        return min(x for x in seen if x[0] > 0)

    def compose_pos(f1, f2):
        a1, b1, _ = f1
        a2, b2, c2 = f2
        g, _, v2 = xgcd(a1, a2)
        d, u, w = xgcd(g, (b1 + b2) // 2)
        a3 = (a1 * a2) // (d * d)
        ma = 2 * a3
        bv = (b2 + 2 * (a2 // d) * (u * v2 * ((b1 - b2) // 2) - w * c2)) % ma
        if (bv * bv - p) % (4 * a3) != 0:
            bv = (bv + a3) % ma
        c3 = (bv * bv - p) // (4 * a3)
        return cycle_rep_pos((a3, bv, c3))

    id_form = cycle_rep_pos((1, 1, (1 - p) // 4))

    def prime_class(ell):
        if kronecker_symbol(ell, p) != 1:
            return None
        for b in range(1, 2 * ell, 2):
            if (b * b - p) % (4 * ell) == 0:
                return cycle_rep_pos((ell, b, (b * b - p) // (4 * ell)))
        return None

    def class_order(f):
        cur = f
        k = 1
        while cur != id_form:
            cur = compose_pos(cur, f)
            k += 1
        return k

    return id_form, prime_class, class_order, compose_pos


# ============================================================================
# EXACT BIT-PACKED F_2 LINEAR ALGEBRA, GROUPS, 2BGA / PRISM CODES, & MIH SOLVER
# ============================================================================


def gf2_rank(rows):
    piv = {}
    for r in rows:
        v = r
        while v:
            b = v.bit_length() - 1
            if b in piv:
                v ^= piv[b]
            else:
                piv[b] = v
                break
    return len(piv)


def gf2_build_basis(rows):
    piv = {}
    for r in rows:
        v = r
        while v:
            b = v.bit_length() - 1
            if b in piv:
                v ^= piv[b]
            else:
                piv[b] = v
                break
    return piv


def gf2_in_span(vec, basis):
    v = vec
    while v:
        b = v.bit_length() - 1
        if b in basis:
            v ^= basis[b]
        else:
            return False
    return True


def gf2_transpose(rows, n_cols):
    cols = [0] * n_cols
    for r_idx, r in enumerate(rows):
        x = r
        bit = 1 << r_idx
        while x:
            lsb = x & -x
            cols[lsb.bit_length() - 1] |= bit
            x ^= lsb
    return cols


def gf2_nullspace(rows, n_cols):
    piv = {}
    for r in rows:
        v = r
        while v:
            b = v.bit_length() - 1
            if b in piv:
                v ^= piv[b]
            else:
                piv[b] = v
                break
    pcols = sorted(piv.keys())
    for i in range(len(pcols)):
        c = pcols[i]
        pc = piv[c]
        for j in range(i + 1, len(pcols)):
            c2 = pcols[j]
            if (piv[c2] >> c) & 1:
                piv[c2] ^= pc
    ns = []
    for fc in range(n_cols):
        if fc in piv:
            continue
        vec = 1 << fc
        for pc, prow in piv.items():
            if (prow >> fc) & 1:
                vec |= 1 << pc
        ns.append(vec)
    return ns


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
    for i, r in enumerate(rows):
        cs = []
        x = r
        while x:
            lsb = x & -x
            c = lsb.bit_length() - 1
            cs.append(c)
            adj_c[c].append(i)
            x ^= lsb
        adj_r.append(cs)
    for i in range(m):
        ri = rows[i]
        for j in range(i + 1, m):
            ov = ri & rows[j]
            if ov.bit_count() >= 2:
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


def prove_exact_lb_pigeonhole_mih(a1, a2, hx, hz, target_w_max, orbit_specs):
    """100% sound Meet-in-the-Middle + Pigeonhole Multi-Index Hashing (MIH) exact
    lower-bound solver for CSS codes H_X = [a1 | a2] with known qubit orbit specs
    [(rep_bit, start_idx), ...] covering every nonempty light-half support!
    - For transitive 2BGA (1 orbit on L, 1 on R): orbit_specs = [(0, 1)].
    - For 2-orbit C_3 x Z_15 O(19,3) Prism (orbits 0..44 and 45..89): [(0, 1), (45, 46)].
    Soundness of MIH: partitioning n_half bits into B disjoint blocks guarantees by
    the Pigeonhole Principle that any word w with wt(x0 ^ w) <= 2*B - 1 differs from
    x0 in <= 1 bit on at least one block!
    """
    n_half = len(a1)
    half_w = target_w_max // 2
    stab_z = gf2_build_basis(hz)
    cols1 = gf2_transpose(a1, n_half)
    cols2 = gf2_transpose(a2, n_half)

    def make_blocks(nb):
        base = n_half // nb
        rem_b = n_half % nb
        specs = []
        sh = 0
        for i in range(nb):
            bw = base + (1 if i < rem_b else 0)
            specs.append((sh, bw))
            sh += bw
        return specs

    def build_solver(mat, cols):
        piv = {}
        for j in range(n_half):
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
        ns = gf2_nullspace(mat, n_half)
        words = [0]
        for v in ns:
            words.extend([u ^ v for u in words])
        mih4 = []
        for sh, bw in make_blocks(4):
            msk = (1 << bw) - 1
            tbl = {}
            for w in words:
                ch = (w >> sh) & msk
                tbl.setdefault(ch, []).append(w)
                for b in range(bw):
                    tbl.setdefault(ch ^ (1 << b), []).append(w)
            mih4.append((sh, msk, tbl))
        mih5 = []
        for sh, bw in make_blocks(5):
            msk = (1 << bw) - 1
            tbl = {}
            for w in words:
                ch = (w >> sh) & msk
                tbl.setdefault(ch, []).append(w)
                for b in range(bw):
                    tbl.setdefault(ch ^ (1 << b), []).append(w)
            mih5.append((sh, msk, tbl))
        return piv, words, mih4, mih5

    s1 = build_solver(a1, cols1)
    s2 = build_solver(a2, cols2)

    def check_side(light_cols, solver_h, side_flag):
        piv_h, words_h, mih4, mih5 = solver_h
        rem = [0] * n_half
        xm_col = [0] * n_half
        for j in range(n_half):
            cur = light_cols[j]
            xm = 0
            while cur:
                b = cur.bit_length() - 1
                if b in piv_h:
                    cur ^= piv_h[b][0]
                    xm ^= piv_h[b][1]
                else:
                    rem[j] |= 1 << b
                    cur ^= 1 << b
            xm_col[j] = xm

        def test_x0(l_mask, l_wt, x0):
            rem_w = target_w_max - l_wt
            mih = mih4 if rem_w <= 7 else (mih5 if rem_w <= 9 else None)
            if mih is not None:
                for sh, msk, tbl in mih:
                    ws = tbl.get((x0 >> sh) & msk)
                    if ws:
                        for w in ws:
                            cand = x0 ^ w
                            cw = cand.bit_count()
                            if cw <= rem_w:
                                full = (l_mask | (cand << n_half)) if side_flag == 0 else (cand | (l_mask << n_half))
                                if full and not gf2_in_span(full, stab_z):
                                    return l_wt + cw
                return 0
            for w in words_h:
                cand = x0 ^ w
                cw = cand.bit_count()
                if cw <= rem_w:
                    full = (l_mask | (cand << n_half)) if side_flag == 0 else (cand | (l_mask << n_half))
                    if full and not gf2_in_span(full, stab_z):
                        return l_wt + cw
            return 0

        # w_light == 0:
        for w in words_h:
            if 0 < w.bit_count() <= target_w_max:
                full = (w << n_half) if side_flag == 0 else w
                if not gf2_in_span(full, stab_z):
                    return w.bit_count()

        for rep, start_idx in orbit_specs:
            r0 = rem[rep]
            x0 = xm_col[rep]
            m0 = 1 << rep
            if half_w >= 1 and r0 == 0:
                fw = test_x0(m0, 1, x0)
                if fw:
                    return fw
            if half_w >= 2:
                for i in range(start_idx, n_half):
                    if (r0 ^ rem[i]) == 0:
                        fw = test_x0(m0 | (1 << i), 2, x0 ^ xm_col[i])
                        if fw:
                            return fw
            if half_w >= 3:
                for i in range(start_idx, n_half):
                    ri = r0 ^ rem[i]
                    xi = x0 ^ xm_col[i]
                    mi = m0 | (1 << i)
                    for j in range(i + 1, n_half):
                        if (ri ^ rem[j]) == 0:
                            fw = test_x0(mi | (1 << j), 3, xi ^ xm_col[j])
                            if fw:
                                return fw
            singles = {}
            for k in range(start_idx, n_half):
                singles.setdefault(rem[k], []).append(k)
            pairs_by_j = {}
            for j in range(start_idx + 1, n_half):
                rj = rem[j]
                xj = xm_col[j]
                mj = 1 << j
                for i in range(start_idx, j):
                    pairs_by_j.setdefault(rem[i] ^ rj, []).append((j, (1 << i) | mj, xm_col[i] ^ xj))
            if half_w >= 4:
                for i in range(start_idx, n_half):
                    ri = r0 ^ rem[i]
                    xi = x0 ^ xm_col[i]
                    mi = m0 | (1 << i)
                    for j in range(i + 1, n_half):
                        ks = singles.get(ri ^ rem[j])
                        if ks:
                            xij = xi ^ xm_col[j]
                            mij = mi | (1 << j)
                            for k in ks:
                                if k > j:
                                    fw = test_x0(mij | (1 << k), 4, xij ^ xm_col[k])
                                    if fw:
                                        return fw
            if half_w >= 5:
                for k in range(start_idx + 2, n_half):
                    rk = r0 ^ rem[k]
                    xk = x0 ^ xm_col[k]
                    mk = m0 | (1 << k)
                    for l in range(k + 1, n_half):
                        ps = pairs_by_j.get(rk ^ rem[l])
                        if ps:
                            xkl = xk ^ xm_col[l]
                            mkl = mk | (1 << l)
                            for j, mij, xij in ps:
                                if j < k:
                                    fw = test_x0(mkl | mij, 5, xkl ^ xij)
                                    if fw:
                                        return fw
                                else:
                                    break
            if half_w >= 6:
                for k in range(start_idx + 2, n_half):
                    rk = r0 ^ rem[k]
                    xk = x0 ^ xm_col[k]
                    mk = m0 | (1 << k)
                    for l in range(k + 1, n_half):
                        rkl = rk ^ rem[l]
                        xkl = xk ^ xm_col[l]
                        mkl = mk | (1 << l)
                        for r in range(l + 1, n_half):
                            ps = pairs_by_j.get(rkl ^ rem[r])
                            if ps:
                                xklr = xkl ^ xm_col[r]
                                mklr = mkl | (1 << r)
                                for j, mij, xij in ps:
                                    if j < k:
                                        fw = test_x0(mklr | mij, 6, xklr ^ xij)
                                        if fw:
                                            return fw
                                    else:
                                        break
        return 0

    fw0 = check_side(cols1, s2, 0)
    if fw0:
        return False, fw0
    fw1 = check_side(cols2, s1, 1)
    if fw1:
        return False, fw1
    return True, 0


def grp_cyclic(n):
    return [[(i + j) % n for j in range(n)] for i in range(n)]


def grp_direct(t1, t2):
    n1 = len(t1)
    n2 = len(t2)
    n = n1 * n2
    out = [[0] * n for _ in range(n)]
    for a1 in range(n1):
        for a2 in range(n2):
            i = a1 * n2 + a2
            for b1 in range(n1):
                for b2 in range(n2):
                    out[i][b1 * n2 + b2] = t1[a1][b1] * n2 + t2[a2][b2]
    return out


def build_lr_2bga_general(tbl, gs, hs):
    m = len(tbl)
    a1 = [0] * m
    a2 = [0] * m
    for x in range(m):
        r1 = 0
        for g in gs:
            r1 |= 1 << tbl[g][x]
        a1[x] = r1
        r2 = 0
        for h in hs:
            r2 |= 1 << tbl[x][h]
        a2[x] = r2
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


def exact_tanner_aut_orbit_stabilizer(hx, n_tot, sample_tgts):
    """Exact Tanner graph automorphism group Aut(T(H_X)) via girth-6 forced
    backtracking + Orbit-Stabilizer certification:
      1. Compute exact Stab(check 0) by exhaustive backtrack on check 0 -> check 0.
      2. Compute exact morphisms check 0 -> t for sample_tgts and close under
         group composition to obtain a verified subgroup H <= Aut(T(H_X)).
      3. When |H| == n_checks * |Stab(0)|, Orbit-Stabilizer proves H == Aut(T(H_X))!
      4. When checks have non-uniform 6-cycle incidence, compute exact counts too.
    """
    nh = len(hx)
    adj_r = [[c for c in range(n_tot) if (hx[r] >> c) & 1] for r in range(nh)]
    adj_c = [[r for r in range(nh) if (hx[r] >> c) & 1] for c in range(n_tot)]

    cyc6_r = []
    for r in range(nh):
        cnt = 0
        ar = adj_r[r]
        for i1 in range(len(ar)):
            c1 = ar[i1]
            for i2 in range(i1 + 1, len(ar)):
                c3 = ar[i2]
                for r1 in adj_c[c1]:
                    if r1 == r:
                        continue
                    for r2 in adj_c[c3]:
                        if r2 == r or r2 == r1:
                            continue
                        ov = hx[r1] & hx[r2] & ~(1 << c1) & ~(1 << c3)
                        cnt += ov.bit_count()
        cyc6_r.append(cnt)

    cyc6_c = []
    for c in range(n_tot):
        cnt = 0
        ac = adj_c[c]
        for i1 in range(len(ac)):
            r1 = ac[i1]
            for i2 in range(i1 + 1, len(ac)):
                r3 = ac[i2]
                for c1 in adj_r[r1]:
                    if c1 == c:
                        continue
                    for c2 in adj_r[r3]:
                        if c2 == c or c2 == c1:
                            continue
                        for r2 in adj_c[c1]:
                            if r2 != r1 and r2 != r3 and ((hx[r2] >> c2) & 1):
                                cnt += 1
        cyc6_c.append(cnt)

    qnbrs = [set() for _ in range(n_tot)]
    for r in range(nh):
        cs = adj_r[r]
        for i in range(len(cs)):
            for j in range(i + 1, len(cs)):
                qnbrs[cs[i]].add(cs[j])
                qnbrs[cs[j]].add(cs[i])
    q_col = [tuple(sorted(len(qnbrs[c] & qnbrs[u]) for u in qnbrs[c])) for c in range(n_tot)]

    def find_auts_to(target_r):
        if cyc6_r[target_r] != cyc6_r[0]:
            return []
        q0 = adj_r[0]
        qt = adj_r[target_r]
        c0_g = {}
        ct_g = {}
        for c in q0:
            c0_g.setdefault(q_col[c], []).append(c)
        for c in qt:
            ct_g.setdefault(q_col[c], []).append(c)
        if set(c0_g) != set(ct_g) or any(len(c0_g[k]) != len(ct_g[k]) for k in c0_g):
            return []
        keys = sorted(c0_g)
        results = set()

        def bt(rm, ri, cm, ci):
            ch = True
            while ch:
                ch = False
                for r in range(nh):
                    if r in rm:
                        continue
                    mqs = [cm[c] for c in adj_r[r] if c in cm]
                    if len(mqs) >= 2:
                        cand = set(adj_c[mqs[0]])
                        for mq in mqs[1:]:
                            cand &= set(adj_c[mq])
                        cand = [u for u in cand if u not in ri and cyc6_r[u] == cyc6_r[r]]
                        if not cand:
                            return
                        if len(cand) == 1:
                            u = cand[0]
                            rm[r] = u
                            ri[u] = r
                            ch = True
                for c in range(n_tot):
                    if c in cm:
                        continue
                    mrs = [rm[r] for r in adj_c[c] if r in rm]
                    if len(mrs) >= 2:
                        cand = set(adj_r[mrs[0]])
                        for mr in mrs[1:]:
                            cand &= set(adj_r[mr])
                        cand = [u for u in cand if u not in ci and q_col[u] == q_col[c]]
                        if not cand:
                            return
                        if len(cand) == 1:
                            u = cand[0]
                            cm[c] = u
                            ci[u] = c
                            ch = True
                for r, ur in list(rm.items()):
                    unm = [c for c in adj_r[r] if c not in cm]
                    if len(unm) == 1:
                        uu = [u for u in adj_r[ur] if u not in ci]
                        if len(uu) != 1 or q_col[uu[0]] != q_col[unm[0]]:
                            return
                        cm[unm[0]] = uu[0]
                        ci[uu[0]] = unm[0]
                        ch = True
                for c, uc in list(cm.items()):
                    unm = [r for r in adj_c[c] if r not in rm]
                    if len(unm) == 1:
                        uu = [u for u in adj_c[uc] if u not in ri]
                        if len(uu) != 1 or cyc6_r[uu[0]] != cyc6_r[unm[0]]:
                            return
                        rm[unm[0]] = uu[0]
                        ri[uu[0]] = unm[0]
                        ch = True
            if len(rm) == nh and len(cm) == n_tot:
                for r in range(nh):
                    if {cm[c] for c in adj_r[r]} != set(adj_r[rm[r]]):
                        return
                results.add(tuple(rm[i] for i in range(nh)))
                return
            best_kind = None
            best_v = None
            best_cand = None
            for r in range(nh):
                if r in rm:
                    continue
                mqs = [cm[c] for c in adj_r[r] if c in cm]
                if mqs:
                    cand = set(adj_c[mqs[0]])
                    for mq in mqs[1:]:
                        cand &= set(adj_c[mq])
                    cand = [u for u in cand if u not in ri and cyc6_r[u] == cyc6_r[r]]
                    if not cand:
                        return
                    if best_cand is None or len(cand) < len(best_cand):
                        best_kind, best_v, best_cand = "r", r, cand
            for c in range(n_tot):
                if c in cm:
                    continue
                mrs = [rm[r] for r in adj_c[c] if r in rm]
                if mrs:
                    cand = set(adj_r[mrs[0]])
                    for mr in mrs[1:]:
                        cand &= set(adj_r[mr])
                    cand = [u for u in cand if u not in ci and q_col[u] == q_col[c]]
                    if not cand:
                        return
                    if best_cand is None or len(cand) < len(best_cand):
                        best_kind, best_v, best_cand = "c", c, cand
            if best_cand is None:
                return
            for u in best_cand:
                rm2 = dict(rm)
                ri2 = dict(ri)
                cm2 = dict(cm)
                ci2 = dict(ci)
                if best_kind == "r":
                    rm2[best_v] = u
                    ri2[u] = best_v
                else:
                    cm2[best_v] = u
                    ci2[u] = best_v
                bt(rm2, ri2, cm2, ci2)

        for choice in product(*[list(permutations(ct_g[k])) for k in keys]):
            rm = {0: target_r}
            ri = {target_r: 0}
            cm = {}
            ci = {}
            for k, perm in zip(keys, choice):
                for c, u in zip(c0_g[k], perm):
                    cm[c] = u
                    ci[u] = c
            bt(rm, ri, cm, ci)
        return sorted(results)

    stab0 = find_auts_to(0)
    gens = list(stab0)
    for tgt in sample_tgts:
        gens.extend(find_auts_to(tgt))

    def comp(p, q):
        return tuple(p[q[i]] for i in range(nh))

    grp = set(gens)
    while True:
        ng = set(grp)
        for a in list(grp):
            for b in gens:
                ng.add(comp(a, b))
        if len(ng) == len(grp):
            break
        grp = ng
    grp_list = sorted(grp)
    orb0 = len({g[0] for g in grp_list})
    row_c6_hist = {str(v): cyc6_r.count(v) for v in sorted(set(cyc6_r))}
    col_c6_hist = {str(v): cyc6_c.count(v) for v in sorted(set(cyc6_c))}
    is_ab = all(comp(a, b) == comp(b, a) for a in gens for b in gens)
    center_sz = sum(1 for a in grp_list if all(comp(a, b) == comp(b, a) for b in gens))
    return {
        "row_cyc6_hist": row_c6_hist,
        "col_cyc6_hist": col_c6_hist,
        "stab0_size": len(stab0),
        "subgroup_size": len(grp_list),
        "orbit0_size": orb0,
        "upper_bound_aut": nh * len(stab0),
        "exact_full_aut_certified": len(grp_list) == nh * len(stab0),
        "is_abelian": is_ab,
        "center_size": center_sz,
        "group_elements": grp_list,
    }


# ============================================================================
# EXACT-Q / EXACT-Z LINEAR ALGEBRA, HNF, BAREISS, JORDAN S_n, & STURM
# ============================================================================


def mat_mul_q(a, b):
    n = len(a)
    m = len(b[0])
    kl = len(b)
    out = [[Fraction(0)] * m for _ in range(n)]
    for i in range(n):
        ai = a[i]
        oi = out[i]
        for k in range(kl):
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
    if len(cur) - 1 > 0:
        degs.append(len(cur) - 1)
    degs.sort()
    return degs


def verify_galois_sn_jordan(poly, primes):
    """Exact Jordan/Dedekind S_n proof over Q:
      1. Irreducible mod some q_1 -> contains an n-cycle (transitive).
      2. Contains either [1, n-1] (2-transitive -> primitive) or a prime cycle
         p_cyc with n/2 < p_cyc < n (primitive by Jordan's theorem).
      3. Contains a single 2-cycle with all remaining cycles odd -> odd power is
         a transposition; any primitive subgroup of S_n with a transposition is S_n.
    """
    n = len(poly) - 1
    frob = {}
    has_full = False
    has_prim = False
    has_trans = False
    for q in primes:
        degs = ddf_mod_prime(poly, q)
        if degs is None:
            return False, {}
        frob[q] = degs
        if degs == [n]:
            has_full = True
        if degs == [1, n - 1] or any((n // 2) < d < n and is_prime_det(d) for d in degs):
            has_prim = True
        if degs.count(2) == 1 and all((d & 1) == 1 for d in degs if d != 2):
            has_trans = True
    return has_full and has_prim and has_trans, frob


def sturm_root_count_q(poly, a_q, b_q):
    def ptrim(p):
        p = list(p)
        while len(p) > 1 and p[-1] == 0:
            p.pop()
        return p

    def prem_q(u, v):
        u = list(u)
        dv = len(v) - 1
        lv = v[-1]
        while len(u) - 1 >= dv and not (len(u) == 1 and u[0] == 0):
            fc = fdiv(u[-1], lv)
            sh = len(u) - 1 - dv
            for i in range(dv + 1):
                u[sh + i] -= fc * v[i]
            u = ptrim(u)
        return u

    def pprim(p):
        dl = 1
        for x in p:
            dl = exact_lcm(dl, x.denominator)
        ints = [int(x * dl) for x in p]
        g = 0
        for v in ints:
            g = exact_gcd(g, abs(v))
        if g == 0:
            return [Fraction(0)]
        return [Fraction(v // g) for v in ints]

    seq = [pprim([Fraction(c) for c in poly])]
    seq.append(pprim([Fraction(poly[i] * i) for i in range(1, len(poly))]))
    while len(seq[-1]) > 1:
        r = prem_q(seq[-2], seq[-1])
        if len(r) == 1 and r[0] == 0:
            break
        seq.append(pprim([-x for x in r]))

    def peval(p, x):
        acc = Fraction(0)
        for c in reversed(p):
            acc = acc * x + c
        return acc

    def vcount(x):
        sgns = []
        for p in seq:
            v = peval(p, x)
            if v > 0:
                sgns.append(1)
            elif v < 0:
                sgns.append(-1)
        return sum(1 for i in range(len(sgns) - 1) if sgns[i] != sgns[i + 1])

    return vcount(a_q) - vcount(b_q)


def hnf_z(rows, n_cols):
    h = [[0] * n_cols for _ in range(n_cols)]
    for raw in rows:
        v = list(raw)
        for col in range(n_cols):
            if v[col] == 0:
                continue
            if h[col][col] == 0:
                if v[col] < 0:
                    v = [-x for x in v]
                h[col] = v
                break
            a = h[col][col]
            b = v[col]
            oa, ob = a, b
            s0, s1 = 1, 0
            t0, t1 = 0, 1
            while ob:
                q = oa // ob
                oa, ob = ob, oa - q * ob
                s0, s1 = s1, s0 - q * s1
                t0, t1 = t1, t0 - q * t1
            if oa < 0:
                oa, s0, t0 = -oa, -s0, -t0
            g = oa
            row_a = h[col]
            new_h = [s0 * row_a[j] + t0 * v[j] for j in range(n_cols)]
            ca = b // g
            cb = a // g
            new_v = [-ca * row_a[j] + cb * v[j] for j in range(n_cols)]
            h[col] = new_h
            v = new_v
        for c in range(n_cols - 1, -1, -1):
            d = h[c][c]
            if d == 0:
                continue
            for r in range(c):
                if h[r][c] != 0:
                    q = h[r][c] // d
                    if q:
                        for j in range(c, n_cols):
                            h[r][j] -= q * h[c][j]
    return h


def hnf_det(h):
    p = 1
    for i in range(len(h)):
        p *= h[i][i]
    return p


# ============================================================================
# EXACT MANIN SYMBOLS, HEILBRONN-MEREL HECKE OPERATORS, & ATKIN-LEHNER W_p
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

    def to_cd(idx):
        return (0, 1) if idx == p else (1, idx)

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

    return {"p": p, "dim": dim, "free": free, "W": w_mat, "hecke_mat": hecke_mat}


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


def nakayama_gorenstein_and_ie_audit(tm_int, d, ells_gen, gamma_spec):
    """Exact Nakayama-Faithfulness Gorenstein & 2-local I_E principality proof on
    M = H_1(X_0(p), Z)^-_{W=-1} where every T_ell in tm_int is exact integral d x d:
      1. dim_{F_2} ker(m_E) (socle) and dim_{F_2} ker(m_E^T) == 1 (cyclic -> M_{m_E} == T_{m_E}).
      2. Stabilized im(m_E^k) dims give exact Z_2-rank of T_{m_E} and cotangent dim.
      3. Exact HNF of I_E * M gives |M / I_E M| and exact 2-local ideal equality
         (gamma * M)_2 == (I_E * M)_2!
    """
    e_mats = []
    for ell in ells_gen:
        m_mat = tm_int[ell]
        rows = []
        for i in range(d):
            r = 0
            for j in range(d):
                if (m_mat[i][j] - ((ell + 1) if i == j else 0)) & 1:
                    r |= 1 << j
            rows.append(r)
        e_mats.append(rows)

    def apply2(rows, vec):
        out = 0
        for i in range(d):
            if (rows[i] & vec).bit_count() & 1:
                out |= 1 << i
        return out

    ns_me = gf2_nullspace([r for em in e_mats for r in em], d)
    ns_me_t = gf2_nullspace([c for em in e_mats for c in gf2_transpose(em, d)], d)

    basis = [1 << i for i in range(d)]
    dims = [d]
    for _ in range(25):
        imgs = [apply2(em, v) for v in basis for em in e_mats]
        nb = list(gf2_build_basis(imgs).values())
        dims.append(len(nb))
        if len(nb) == len(basis):
            break
        basis = nb
    rk_me = d - dims[-1]
    cot_mod2 = (dims[1] - dims[2]) if len(dims) > 2 else 0

    ie_cols = []
    dets_by_ell = {}
    g_det = 0
    for ell in ells_gen:
        m_mat = tm_int[ell]
        em = [[m_mat[i][j] - ((ell + 1) if i == j else 0) for j in range(d)] for i in range(d)]
        dv = abs(bareiss_det_z(em))
        g_det = exact_gcd(g_det, dv)
        dets_by_ell[ell] = (dv, v2_int(dv))
        for j in range(d):
            ie_cols.append([em[i][j] for i in range(d)])
    h_ie = hnf_z(ie_cols, d)
    ord_m_mod_ie = hnf_det(h_ie)

    gmat = [[0] * d for _ in range(d)]
    for ell, cf in gamma_spec:
        m_mat = tm_int[ell]
        for i in range(d):
            for j in range(d):
                gmat[i][j] += cf * (m_mat[i][j] - ((ell + 1) if i == j else 0))
    det_gamma = abs(bareiss_det_z(gmat))
    g_cols = [[gmat[i][j] for i in range(d)] for j in range(d)]
    p2_10 = [[1024 if i == j else 0 for j in range(d)] for i in range(d)]
    h_g2 = hnf_z(g_cols + p2_10, d)
    h_ie2 = hnf_z(h_ie + p2_10, d)

    return {
        "socle_dim_ker_mE": len(ns_me),
        "cyclic_dim_ker_mE_T": len(ns_me_t),
        "is_gorenstein_at_mE": len(ns_me) == 1 and len(ns_me_t) == 1,
        "im_mE_k_dims": dims,
        "Z2_rank_T_mE": rk_me,
        "cotangent_dim_mE_mod_mEsq_plus_2": cot_mod2,
        "ord_M_mod_IE": ord_m_mod_ie,
        "gcd_single_prime_det": g_det,
        "dets_by_ell_v2": {str(k): v[1] for k, v in dets_by_ell.items()},
        "v2_gamma_det": v2_int(det_gamma),
        "det_gamma_mod_ord": det_gamma % ord_m_mod_ie,
        "local_2_ideal_gamma_eq_IE": h_g2 == h_ie2,
        "local_2_ideal_det": hnf_det(h_g2),
    }


def class_group_prime_labels(p, ells):
    hw, hn, _ = real_quad_class_number(p)
    idf, pc, co, comp = build_real_quad_class_group(p)
    gen = None
    raw = {}
    for ell in ells:
        f = pc(ell)
        if f is None:
            raw[ell] = (-1, None)
        else:
            if gen is None and co(f) == hw:
                gen = f
            raw[ell] = (1, f)
    pow_map = {idf: 0}
    if gen is not None:
        cur = idf
        for k in range(1, hw):
            cur = comp(cur, gen)
            pow_map[cur] = min(k, hw - k)
    out = {}
    for ell in ells:
        lg, f = raw[ell]
        out[ell] = (lg, -1 if lg == -1 else pow_map[f])
    return hw, hn, out


def f2_mat_mul(a, b, d):
    return [[sum(a[i][k] & b[k][j] for k in range(d)) & 1 for j in range(d)] for i in range(d)]


def f2_mat_add(a, b, d):
    return [[a[i][j] ^ b[i][j] for j in range(d)] for i in range(d)]


def f2_apply(mat, vec, d):
    out = 0
    for i in range(d):
        r = sum((mat[i][j] << j) for j in range(d))
        if (r & vec).bit_count() & 1:
            out |= 1 << i
    return out


# ============================================================================
# MAIN VERIFICATION SUITE (10 CORE CHECKS + 8 ADVERSARIAL TRAPS)
# ============================================================================


def main():
    checks = {}
    traps = {}
    ells_21 = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73)
    ells_11 = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31)
    ram_hi = Fraction(1131, 400)
    ram_lo = -ram_hi

    # ------------------------------------------------------------------------
    # C01: p = 229 (h = 3, 2 inert, m = 19 ODD CONTROL): F_2 DIHEDRAL S_3 HCF
    #      PRIME STILL EXISTS MOD 2 (21/21 PRIMES!) WITH ZERO EISENSTEIN COLLISION
    # ------------------------------------------------------------------------
    hw_229, hn_229, cl_229 = class_group_prime_labels(229, ells_21)
    sp_229 = build_manin_space(229, -1)
    bm_229, frm_229 = eigenspace_basis_q(sp_229["W"], -1)
    d229 = len(frm_229)
    tm_229 = {ell: restrict_op_q(sp_229["hecke_mat"](ell), bm_229, frm_229) for ell in ells_21}
    f11_229 = charpoly_int(tm_229[2])
    e0_11 = [Fraction(1 if i == 0 else 0) for i in range(d229)]
    c_cols_11 = []
    cur_11 = e0_11
    for _ in range(d229):
        c_cols_11.append(cur_11)
        cur_11 = mat_vec_q(tm_229[2], cur_11)
    cinv_11 = mat_inv_q([[c_cols_11[j][i] for j in range(d229)] for i in range(d229)])
    ap_229 = {ell: mat_vec_q(cinv_11, mat_vec_q(tm_229[ell], e0_11)) for ell in ells_21}

    def kmul_229(u, v):
        r = [Fraction(0)] * (2 * d229 - 1)
        for i in range(d229):
            if u[i]:
                for j in range(d229):
                    if v[j]:
                        r[i + j] += u[i] * v[j]
        for k in range(2 * d229 - 2, d229 - 1, -1):
            ck = r[k]
            if ck:
                for j in range(d229):
                    r[k - d229 + j] -= ck * f11_229[j]
        return r[:d229]

    def lat_11(vecs):
        dl = 1
        for v in vecs:
            for x in v:
                dl = exact_lcm(dl, x.denominator)
        h_m = hnf_z([[int(x * dl) for x in v] for v in vecs], d229)
        return [[Fraction(c, dl) for c in row] for row in h_m], (dl ** d229) // hnf_det(h_m)

    gens_229 = [[Fraction(1 if i == k else 0) for i in range(d229)] for k in range(d229)] + [
        ap_229[ell] for ell in (2, 3, 5, 7, 11, 13, 17, 19)
    ]
    tb_229, idx_229 = lat_11(gens_229)
    while True:
        tb2, idx2 = lat_11(tb_229 + [kmul_229(tb_229[i], tb_229[j]) for i in range(d229) for j in range(i, d229)])
        if idx2 == idx_229:
            break
        tb_229, idx_229 = tb2, idx2
    tinv_229 = mat_inv_q([[tb_229[j][i] for j in range(d229)] for i in range(d229)])

    def to_t229(vq):
        return [int(x.numerator) for x in mat_vec_q(tinv_229, vq)]

    a2m1_229 = list(ap_229[2])
    a2m1_229[0] -= Fraction(1)
    jrows_229 = [[2 if i == j else 0 for j in range(d229)] for i in range(d229)]
    for g_el in (a2m1_229, ap_229[7], ap_229[13], ap_229[37], ap_229[53]):
        jrows_229.extend([to_t229(kmul_229(b, g_el)) for b in tb_229])
    hj_229 = hnf_z(jrows_229, d229)
    ord_q2_229 = hnf_det(hj_229)
    p229_table = {}
    p229_all_21 = True
    for ell in ells_21:
        lg, cls_k = cl_229[ell]
        in_q = hnf_det(hnf_z(hj_229 + [to_t229(ap_229[ell])], d229)) == 2
        val_mod_q2 = 0 if in_q else 1
        exp_val = 1 if (ell == 2 or (lg == 1 and cls_k != 0)) else 0
        if val_mod_q2 != exp_val:
            p229_all_21 = False
        p229_table[str(ell)] = {"legendre": lg, "class_k": cls_k, "a_ell_mod_q2": val_mod_q2}
    g_det_229 = 0
    for ell in ells_11:
        mat_e = tm_229[ell]
        dl = 1
        for i in range(d229):
            for j in range(d229):
                dl = exact_lcm(dl, mat_e[i][j].denominator)
        mi = [[int((mat_e[i][j] - (Fraction(ell + 1) if i == j else 0)) * dl) for j in range(d229)] for i in range(d229)]
        dv = abs(bareiss_det_z(mi)) // (dl ** d229)
        g_det_229 = exact_gcd(g_det_229, dv)

    c01_pass = (
        hw_229 == 3
        and hn_229 == 3
        and d229 == 11
        and idx_229 == 64
        and ord_q2_229 == 2
        and p229_all_21
        and g_det_229 == 19
    )
    checks["C01_p229_control_f2_hcf_no_eisenstein_collision"] = {
        "passed": c01_pass,
        "h_Q_sqrt_229": [hw_229, hn_229],
        "m_229": 19,
        "index_T_over_Za2": idx_229,
        "ord_T_mod_q2_F2": ord_q2_229,
        "all_21_primes_match_Cl_229": p229_all_21,
        "gcd_single_prime_det": g_det_229,
        "overshoot_ratio": str(fdiv(g_det_229, 19)),
        "prime_table": p229_table,
    }

    # ------------------------------------------------------------------------
    # C02: p = 401 (h = 5, m = 100, v_2(m) = 2, 401b PURE 21D S_21):
    #      F_16 DIHEDRAL D_5 HCF (21/21!), DUAL-FLOOR SPLIT ESCAPE AT ell = 41
    #      (v_2 = 4 = 4*m, REFUTING NAIVE 16x WHILE INERT HITS EXACT 16x v_2 = 6!),
    #      CONSTRUCTIVE gamma = (T_19 - 20) + (T_5 - 6), & SMOOTH DVR GORENSTEIN!
    # ------------------------------------------------------------------------
    hw_401, hn_401, cl_401 = class_group_prime_labels(401, ells_21)
    sp_401 = build_manin_space(401, -1)
    bm_401, frm_401 = eigenspace_basis_q(sp_401["W"], -1)
    d401 = len(frm_401)
    tm_401_q = {ell: restrict_op_q(sp_401["hecke_mat"](ell), bm_401, frm_401) for ell in ells_21}
    p401_all_int = all(
        tm_401_q[ell][i][j].denominator == 1 for ell in ells_21 for i in range(d401) for j in range(d401)
    )
    tm_401_z = {ell: [[int(tm_401_q[ell][i][j].numerator) for j in range(d401)] for i in range(d401)] for ell in ells_21}
    f21_401 = charpoly_int(tm_401_q[2])
    s21_401_ok, s21_401_frob = verify_galois_sn_jordan(f21_401, (3, 7, 31))
    ells_401_audit = ells_11 + (41,)
    gor_401 = nakayama_gorenstein_and_ie_audit(tm_401_z, d401, ells_401_audit, ((19, 1), (5, 1)))

    # Exact local_mE vs other_2primes v_2 split on p = 401 via G^6 projector (mod 2^12):
    g401_m = [
        [(tm_401_z[19][i][j] - (20 if i == j else 0)) + (tm_401_z[5][i][j] - (6 if i == j else 0)) for j in range(d401)]
        for i in range(d401)
    ]
    mod12 = 1 << 12
    gpow_401 = g401_m
    for _ in range(5):
        gpow_401 = [[sum(gpow_401[i][k] * g401_m[k][j] for k in range(d401)) % mod12 for j in range(d401)] for i in range(d401)]
    h_comp_401 = hnf_z(
        [[gpow_401[i][j] for i in range(d401)] for j in range(d401)]
        + [[mod12 if i == j else 0 for j in range(d401)] for i in range(d401)],
        d401,
    )
    p401_local_split = {}
    for ell in (2, 3, 5, 19, 23, 41):
        em = [[tm_401_z[ell][i][j] - ((ell + 1) if i == j else 0) for j in range(d401)] for i in range(d401)]
        tv2 = gor_401["dets_by_ell_v2"][str(ell)]
        lv2 = v2_int(hnf_det(hnf_z([[em[i][j] for i in range(d401)] for j in range(d401)] + h_comp_401, d401)))
        p401_local_split[str(ell)] = {"total_v2": tv2, "local_mE_v2": lv2, "other_2primes_v2": tv2 - lv2}

    # Exact 4D F_16 module ker(Phi_5(T_2) mod 2):
    i2_401 = [[1 if i == j else 0 for j in range(d401)] for i in range(d401)]
    t2_401_m2 = [[tm_401_z[2][i][j] & 1 for j in range(d401)] for i in range(d401)]
    pw_m = i2_401
    phi5_m = i2_401
    for _ in range(4):
        pw_m = f2_mat_mul(pw_m, t2_401_m2, d401)
        phi5_m = f2_mat_add(phi5_m, pw_m, d401)
    ns_phi5 = gf2_nullspace([sum((phi5_m[i][j] << j) for j in range(d401)) for i in range(d401)], d401)
    v0_401 = ns_phi5[0]
    v1_401 = f2_apply(t2_401_m2, v0_401, d401)
    v2_401 = f2_apply(t2_401_m2, v1_401, d401)
    v3_401 = f2_apply(t2_401_m2, v2_401, d401)
    f16_map = {}
    for msk in range(16):
        vec = 0
        if msk & 1:
            vec ^= v0_401
        if msk & 2:
            vec ^= v1_401
        if msk & 4:
            vec ^= v2_401
        if msk & 8:
            vec ^= v3_401
        f16_map[vec] = msk
    # In F_16 = F_2[z]/(1+z+z^2+z^3+z^4): z -> 2, z+z^4 = 1+z^2+z^3 -> 13, z^2+z^3 -> 12
    f16_lbl = {0: "0", 1: "1", 2: "z", 12: "z^2+z^3", 13: "z+z^4"}
    p401_table = {}
    p401_all_21 = True
    for ell in ells_21:
        lg, cls_k = cl_401[ell]
        te_m2 = [[tm_401_z[ell][i][j] & 1 for j in range(d401)] for i in range(d401)]
        code = f16_map.get(f2_apply(te_m2, v0_401, d401), -1)
        if ell == 2:
            exp_code = 2
        elif lg == -1 or cls_k == 0:
            exp_code = 0
        elif cls_k == 1:
            exp_code = 13
        else:
            exp_code = 12
        if code != exp_code:
            p401_all_21 = False
        p401_table[str(ell)] = {"legendre": lg, "class_k": cls_k, "a_ell_F16": f16_lbl.get(code, str(code))}

    c02_pass = (
        hw_401 == 5
        and hn_401 == 5
        and d401 == 21
        and p401_all_int
        and s21_401_ok
        and gor_401["is_gorenstein_at_mE"]
        and gor_401["Z2_rank_T_mE"] == 1
        and gor_401["cotangent_dim_mE_mod_mEsq_plus_2"] == 0
        and gor_401["ord_M_mod_IE"] == 100
        and gor_401["gcd_single_prime_det"] == 400
        and gor_401["dets_by_ell_v2"]["3"] == 6
        and gor_401["dets_by_ell_v2"]["41"] == 4
        and hnf_det(h_comp_401) == 4096
        and p401_local_split["3"] == {"total_v2": 6, "local_mE_v2": 2, "other_2primes_v2": 4}
        and p401_local_split["19"] == {"total_v2": 6, "local_mE_v2": 2, "other_2primes_v2": 4}
        and p401_local_split["41"] == {"total_v2": 4, "local_mE_v2": 4, "other_2primes_v2": 0}
        and p401_local_split["5"] == {"total_v2": 7, "local_mE_v2": 7, "other_2primes_v2": 0}
        and gor_401["v2_gamma_det"] == 2
        and gor_401["det_gamma_mod_ord"] == 0
        and gor_401["local_2_ideal_gamma_eq_IE"]
        and gor_401["local_2_ideal_det"] == 4
        and len(ns_phi5) == 4
        and len(f16_map) == 16
        and p401_all_21
    )
    checks["C02_p401_f16_dihedral_d5_hcf_dual_floor_split41_and_dvr_gorenstein"] = {
        "passed": c02_pass,
        "h_Q_sqrt_401": [hw_401, hn_401],
        "m_401": 100,
        "dim_W_minus": d401,
        "pure_S21_frob": {str(k): v for k, v in s21_401_frob.items()},
        "all_matrices_integral_Z": p401_all_int,
        "inert_floor_ratio": "16",
        "true_global_overshoot_ratio_with_ell41": str(fdiv(gor_401["gcd_single_prime_det"], 100)),
        "local_mE_vs_other_2primes": p401_local_split,
        "nakayama_gorenstein_and_ie": gor_401,
        "dim_ker_Phi5_F16": len(ns_phi5),
        "all_21_primes_match_D5_HCF": p401_all_21,
        "prime_table": p401_table,
    }

    # ------------------------------------------------------------------------
    # C03: p = 577 (h = 7, m = 48, v_2(m) = 4, W=-1 25D): DUAL-FLOOR CROSSOVER
    #      (INERT 64x v_2=10 vs SPLIT MAZUR-FAIL 4x v_2=6 -> gcd = 192 = 4*m!),
    #      CONJUGATE F_8 x F_8 DIHEDRAL D_7 HCF (21/21 ON BOTH!), gamma=(T7-8)+(T3-4),
    #      & GORENSTEIN Z_2-RANK 3 1D SOCLE!
    # ------------------------------------------------------------------------
    hw_577, hn_577, cl_577 = class_group_prime_labels(577, ells_21)
    sp_577 = build_manin_space(577, -1)
    bm_577, frm_577 = eigenspace_basis_q(sp_577["W"], -1)
    d577 = len(frm_577)
    tm_577_q = {ell: restrict_op_q(sp_577["hecke_mat"](ell), bm_577, frm_577) for ell in ells_21}
    p577_all_int = all(
        tm_577_q[ell][i][j].denominator == 1 for ell in ells_21 for i in range(d577) for j in range(d577)
    )
    tm_577_z = {ell: [[int(tm_577_q[ell][i][j].numerator) for j in range(d577)] for i in range(d577)] for ell in ells_21}
    f25_577 = charpoly_int(tm_577_q[2])
    gor_577 = nakayama_gorenstein_and_ie_audit(tm_577_z, d577, ells_11, ((7, 1), (3, 1)))

    # Exact conjugate F_8 x F_8 modules ker(1 + T_2 + T_2^3) and ker(1 + T_2^2 + T_2^3) (product Phi_7)!
    i2_577 = [[1 if i == j else 0 for j in range(d577)] for i in range(d577)]
    t2_577_m2 = [[tm_577_z[2][i][j] & 1 for j in range(d577)] for i in range(d577)]
    t2_sq = f2_mat_mul(t2_577_m2, t2_577_m2, d577)
    t2_cu = f2_mat_mul(t2_sq, t2_577_m2, d577)
    f8a_m = f2_mat_add(f2_mat_add(i2_577, t2_577_m2, d577), t2_cu, d577)
    f8b_m = f2_mat_add(f2_mat_add(i2_577, t2_sq, d577), t2_cu, d577)
    ns_f8a = gf2_nullspace([sum((f8a_m[i][j] << j) for j in range(d577)) for i in range(d577)], d577)
    ns_f8b = gf2_nullspace([sum((f8b_m[i][j] << j) for j in range(d577)) for i in range(d577)], d577)

    def eval_f8_module(ns_f8, exp_map_by_k):
        v0 = ns_f8[0]
        v1 = f2_apply(t2_577_m2, v0, d577)
        v2 = f2_apply(t2_577_m2, v1, d577)
        f8_map = {}
        for msk in range(8):
            vec = 0
            if msk & 1:
                vec ^= v0
            if msk & 2:
                vec ^= v1
            if msk & 4:
                vec ^= v2
            f8_map[vec] = msk
        tbl = {}
        ok = len(f8_map) == 8
        for ell in ells_21:
            lg, cls_k = cl_577[ell]
            te_m2 = [[tm_577_z[ell][i][j] & 1 for j in range(d577)] for i in range(d577)]
            code = f8_map.get(f2_apply(te_m2, v0, d577), -1)
            exp_c = 2 if ell == 2 else (0 if (lg == -1 or cls_k == 0) else exp_map_by_k[cls_k])
            if code != exp_c:
                ok = False
            tbl[str(ell)] = {"legendre": lg, "class_k": cls_k, "F8_mask": code}
        return ok, tbl

    # For F8a (z^3 = 1 + z): k=1 -> z+z^6 = 1+z+z^2 (7), k=2 -> z^2+z^5 = 1+z (3), k=3 -> z^3+z^4 = 1+z^2 (5)
    # For F8b (w^3 = 1 + w^2): k=1 -> w+w^6 = w^2 (4), k=2 -> w^2+w^5 = 1+w+w^2 (7), k=3 -> w^3+w^4 = w (2)
    f8a_ok, f8a_tbl = eval_f8_module(ns_f8a, {1: 7, 2: 3, 3: 5})
    f8b_ok, f8b_tbl = eval_f8_module(ns_f8b, {1: 4, 2: 7, 3: 2})

    c03_pass = (
        hw_577 == 7
        and hn_577 == 7
        and d577 == 25
        and p577_all_int
        and gor_577["is_gorenstein_at_mE"]
        and gor_577["Z2_rank_T_mE"] == 3
        and gor_577["cotangent_dim_mE_mod_mEsq_plus_2"] == 1
        and gor_577["ord_M_mod_IE"] == 48
        and gor_577["gcd_single_prime_det"] == 192
        and gor_577["dets_by_ell_v2"]["7"] == 10
        and gor_577["dets_by_ell_v2"]["2"] == 6
        and gor_577["v2_gamma_det"] == 4
        and gor_577["det_gamma_mod_ord"] == 0
        and gor_577["local_2_ideal_gamma_eq_IE"]
        and gor_577["local_2_ideal_det"] == 16
        and len(ns_f8a) == 3
        and len(ns_f8b) == 3
        and f8a_ok
        and f8b_ok
    )
    checks["C03_p577_f8xf8_dihedral_d7_hcf_dual_floor_crossover_and_gorenstein"] = {
        "passed": c03_pass,
        "h_Q_sqrt_577": [hw_577, hn_577],
        "m_577": 48,
        "dim_W_minus": d577,
        "all_matrices_integral_Z": p577_all_int,
        "overshoot_ratio": str(fdiv(gor_577["gcd_single_prime_det"], 48)),
        "inert_v2_at_7_equals_v2m_plus_phi7": gor_577["dets_by_ell_v2"]["7"] == 10,
        "split_v2_at_2_equals_v2m_plus_2": gor_577["dets_by_ell_v2"]["2"] == 6,
        "nakayama_gorenstein_and_ie": gor_577,
        "dim_ker_F8a_and_F8b": [len(ns_f8a), len(ns_f8b)],
        "all_21_primes_match_both_F8_modules": f8a_ok and f8b_ok,
        "F8a_table": f8a_tbl,
        "F8b_table": f8b_tbl,
    }

    # ------------------------------------------------------------------------
    # C04: UNIFIED DUAL-FLOOR DIHEDRAL HCF COLLISION LAW ACROSS p = 229, 257, 401, 577
    #      overshoot_2(p) == 2^{min(phi(r), Delta_Mazur(p))}!
    # ------------------------------------------------------------------------
    sp_257 = build_manin_space(257, -1)
    bm_257, frm_257 = eigenspace_basis_q(sp_257["W"], -1)
    d257 = len(frm_257)
    tm_257_z = {}
    for ell in ells_11:
        mq = restrict_op_q(sp_257["hecke_mat"](ell), bm_257, frm_257)
        tm_257_z[ell] = [[int(mq[i][j].numerator) for j in range(d257)] for i in range(d257)]
    gor_257 = nakayama_gorenstein_and_ie_audit(tm_257_z, d257, ells_11, ((7, 1), (2, 1)))

    # Verify exact dual-floor law on all three colliding primes 257 (r=3), 401 (r=5), 577 (r=7):
    dual_law = {}
    for p_v, r_v, mp_v, gor_v, e_list in (
        (257, 3, 64, gor_257, ells_11),
        (401, 5, 100, gor_401, ells_401_audit),
        (577, 7, 48, gor_577, ells_11),
    ):
        v2m = v2_int(mp_v)
        inert_min = min(gor_v["dets_by_ell_v2"][str(e)] for e in e_list if kronecker_symbol(e, p_v) == -1)
        split_min = min(gor_v["dets_by_ell_v2"][str(e)] for e in e_list if kronecker_symbol(e, p_v) == 1)
        phi_r = r_v - 1
        delta_inert = inert_min - v2m
        delta_mazur = split_min - v2m
        pred_ov = 1 << min(phi_r, delta_mazur)
        obs_ov = gor_v["gcd_single_prime_det"] // mp_v
        dual_law[str(p_v)] = {
            "r_odd_h": r_v,
            "phi_r": phi_r,
            "v2_m": v2m,
            "delta_inert": delta_inert,
            "delta_mazur_split": delta_mazur,
            "predicted_overshoot": pred_ov,
            "observed_overshoot": obs_ov,
            "exact_match": (delta_inert == phi_r) and (obs_ov == pred_ov),
            "Z2_rank_T_mE": gor_v["Z2_rank_T_mE"],
            "gorenstein": gor_v["is_gorenstein_at_mE"],
            "gamma_2local_principal": gor_v["local_2_ideal_gamma_eq_IE"],
        }

    c04_pass = (
        gor_257["is_gorenstein_at_mE"]
        and gor_257["Z2_rank_T_mE"] == 7
        and gor_257["ord_M_mod_IE"] == 64
        and gor_257["gcd_single_prime_det"] == 256
        and gor_257["local_2_ideal_gamma_eq_IE"]
        and all(v["exact_match"] and v["gorenstein"] and v["gamma_2local_principal"] for v in dual_law.values())
        and c01_pass
    )
    checks["C04_unified_dual_floor_collision_law_p257_401_577_229"] = {
        "passed": c04_pass,
        "p229_odd_m_control_overshoot": 1,
        "colliding_primes": dual_law,
    }

    # ------------------------------------------------------------------------
    # C05: EXACT DISTANCE CLOSURE VIA 100% SOUND PIGEONHOLE-MIH:
    #      Z_12 x Z_6 [[144, 14, 14]] (d_X = d_Z = 14, BPT = 343/18 = 19.06!)
    #      & [[144, 16, 12]] (d_X = d_Z = 12, BPT = 16.00) + Z_24 x Z_3 [[144, 16, <= 12]]
    # ------------------------------------------------------------------------
    c2 = grp_cyclic(2)
    c3 = grp_cyclic(3)
    c6 = grp_cyclic(6)
    c12 = grp_cyclic(12)
    c15 = grp_cyclic(15)
    c20 = grp_cyclic(20)
    c24 = grp_cyclic(24)
    t_z12z6 = grp_direct(c12, c6)
    t_z24z3 = grp_direct(c24, c3)

    hx14, hz14, a1_14, a2_14 = build_lr_2bga_general(t_z12z6, (0, 8, 60, 55), (0, 13, 66, 41))
    rkx14 = gf2_rank(hx14)
    rkz14 = gf2_rank(hz14)
    k14 = 144 - rkx14 - rkz14
    gx14, _ = exact_girth_and_cycle(hx14, 144)
    gz14, _ = exact_girth_and_cycle(hz14, 144)
    dz14, vz14 = find_low_weight_logical(hx14, hz14, 144, trials=250, seed=101)
    dx14, vx14 = find_low_weight_logical(hz14, hx14, 144, trials=250, seed=202)
    a1t_14 = gf2_transpose(a1_14, 72)
    a2t_14 = gf2_transpose(a2_14, 72)
    lb_z14_ok, fw_z14 = prove_exact_lb_pigeonhole_mih(a1_14, a2_14, hx14, hz14, 13, ((0, 1),))
    lb_x14_ok, fw_x14 = prove_exact_lb_pigeonhole_mih(a2t_14, a1t_14, hz14, hx14, 13, ((0, 1),))

    hx16, hz16, a1_16, a2_16 = build_lr_2bga_general(t_z12z6, (0, 7, 21, 13), (0, 44, 54, 41))
    rkx16 = gf2_rank(hx16)
    rkz16 = gf2_rank(hz16)
    k16 = 144 - rkx16 - rkz16
    gx16, _ = exact_girth_and_cycle(hx16, 144)
    gz16, _ = exact_girth_and_cycle(hz16, 144)
    dz16, vz16 = find_low_weight_logical(hx16, hz16, 144, trials=200, seed=303)
    dx16, vx16 = find_low_weight_logical(hz16, hx16, 144, trials=200, seed=404)
    a1t_16 = gf2_transpose(a1_16, 72)
    a2t_16 = gf2_transpose(a2_16, 72)
    lb_z16_ok, fw_z16 = prove_exact_lb_pigeonhole_mih(a1_16, a2_16, hx16, hz16, 11, ((0, 1),))
    lb_x16_ok, fw_x16 = prove_exact_lb_pigeonhole_mih(a2t_16, a1t_16, hz16, hx16, 11, ((0, 1),))

    hx24, hz24, _, _ = build_lr_2bga_general(t_z24z3, (0, 10, 40, 48), (0, 2, 6, 62))
    k24 = 144 - gf2_rank(hx24) - gf2_rank(hz24)
    gx24, _ = exact_girth_and_cycle(hx24, 144)
    dz24, vz24 = find_low_weight_logical(hx24, hz24, 144, trials=150, seed=505)
    dx24, vx24 = find_low_weight_logical(hz24, hx24, 144, trials=150, seed=606)

    c05_pass = (
        css_orthogonal(hx14, hz14)
        and is_connected_tanner(hx14, 144)
        and k14 == 14
        and gx14 == 6
        and gz14 == 6
        and dx14 == 14
        and dz14 == 14
        and is_valid_logical(vz14, hx14, gf2_build_basis(hz14))
        and is_valid_logical(vx14, hz14, gf2_build_basis(hx14))
        and lb_z14_ok
        and lb_x14_ok
        and fw_z14 == 0
        and fw_x14 == 0
        and css_orthogonal(hx16, hz16)
        and is_connected_tanner(hx16, 144)
        and k16 == 16
        and gx16 == 6
        and gz16 == 6
        and dx16 == 12
        and dz16 == 12
        and is_valid_logical(vz16, hx16, gf2_build_basis(hz16))
        and is_valid_logical(vx16, hz16, gf2_build_basis(hx16))
        and lb_z16_ok
        and lb_x16_ok
        and css_orthogonal(hx24, hz24)
        and k24 == 16
        and gx24 == 6
        and dx24 == 12
        and dz24 == 12
    )
    checks["C05_exact_w8_z12xz6_144_14_14_and_144_16_12_pigeonhole_mih"] = {
        "passed": c05_pass,
        "Z12xZ6_144_14_14": {
            "n": 144,
            "k": k14,
            "rank_HX_HZ": [rkx14, rkz14],
            "exact_dX_dZ": [dx14, dz14],
            "exact_proved_dZ_ge_14": lb_z14_ok,
            "exact_proved_dX_ge_14": lb_x14_ok,
            "exact_BPT": str(fdiv(k14 * 14 * 14, 144)),
            "girth_X_Z": [gx14, gz14],
        },
        "Z12xZ6_144_16_12": {
            "n": 144,
            "k": k16,
            "rank_HX_HZ": [rkx16, rkz16],
            "exact_dX_dZ": [dx16, dz16],
            "exact_proved_dZ_ge_12": lb_z16_ok,
            "exact_proved_dX_ge_12": lb_x16_ok,
            "exact_BPT": str(fdiv(k16 * 12 * 12, 144)),
            "girth_X_Z": [gx16, gz16],
        },
        "Z24xZ3_144_16_le12": {
            "n": 144,
            "k": k24,
            "d_ub_X_Z": [dx24, dz24],
            "bpt_ub": str(fdiv(k24 * 12 * 12, 144)),
            "girth": gx24,
        },
    }

    # ------------------------------------------------------------------------
    # C06: COMPOSITE EICHLER O(19, 3) x Z_15: EXACT [[180, 12, 12]] VIA 2-ORBIT
    #      PIGEONHOLE-MIH + STRICT NON-2BGA PROOF (NON-TRANSITIVE |Aut| = 45 < 90!)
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

    def build_o19_prism(tbl, gs_e, hs_e):
        nh = 6 * len(tbl)
        a1e = build_lr_block_mat(6, tbl, [(prism_orbs[i], gs_e[i]) for i in range(6)], "L")
        a2e = build_lr_block_mat(
            6,
            tbl,
            [
                ([(i, i) for i in range(6)], hs_e[0]),
                ([(i, i) for i in range(6)], hs_e[1]),
                ([(i, c3_p[i]) for i in range(6)], hs_e[2]),
            ],
            "R",
        )
        hxe = [a1e[r] | (a2e[r] << nh) for r in range(nh)]
        a1et = gf2_transpose(a1e, nh)
        a2et = gf2_transpose(a2e, nh)
        hze = [a2et[r] | (a1et[r] << nh) for r in range(nh)]
        return hxe, hze, a1e, a2e, a1et, a2et

    hx180, hz180, a1_180, a2_180, a1t_180, a2t_180 = build_o19_prism(c15, (1, 9, 0, 7, 0, 4), (0, 1, 2))
    rkx180 = gf2_rank(hx180)
    rkz180 = gf2_rank(hz180)
    k180 = 180 - rkx180 - rkz180
    dz180, vz180 = find_low_weight_logical(hx180, hz180, 180, trials=200, seed=707)
    dx180, vx180 = find_low_weight_logical(hz180, hx180, 180, trials=200, seed=808)
    lb_z180_ok, fw_z180 = prove_exact_lb_pigeonhole_mih(a1_180, a2_180, hx180, hz180, 11, ((0, 1), (45, 46)))
    lb_x180_ok, fw_x180 = prove_exact_lb_pigeonhole_mih(a2t_180, a1t_180, hz180, hx180, 11, ((0, 1), (45, 46)))
    aut_180 = exact_tanner_aut_orbit_stabilizer(hx180, 180, (1, 15))
    # Verify C_3 x Z_15 (order 45) acts with exact 2 orbits of size 45 on checks (0..44 and 45..89)!
    c06_pass = (
        css_orthogonal(hx180, hz180)
        and is_connected_tanner(hx180, 180)
        and k180 == 12
        and dx180 == 12
        and dz180 == 12
        and is_valid_logical(vz180, hx180, gf2_build_basis(hz180))
        and is_valid_logical(vx180, hz180, gf2_build_basis(hx180))
        and lb_z180_ok
        and lb_x180_ok
        and fw_z180 == 0
        and fw_x180 == 0
        and aut_180["row_cyc6_hist"] == {"3": 45, "6": 45}
        and aut_180["col_cyc6_hist"] == {"0": 45, "2": 45, "3": 45, "4": 45}
        and aut_180["stab0_size"] == 1
        and aut_180["orbit0_size"] == 45
        and aut_180["subgroup_size"] == 45
    )
    checks["C06_o19_3_prism_180_exact_d12_and_strict_non_2bga_proof"] = {
        "passed": c06_pass,
        "n": 180,
        "k": k180,
        "rank_HX_HZ": [rkx180, rkz180],
        "exact_dX_dZ": [dx180, dz180],
        "exact_proved_dZ_ge_12": lb_z180_ok,
        "exact_proved_dX_ge_12": lb_x180_ok,
        "exact_BPT": str(fdiv(k180 * 12 * 12, 180)),
        "row_cyc6_hist": aut_180["row_cyc6_hist"],
        "col_cyc6_hist": aut_180["col_cyc6_hist"],
        "stab0_size": aut_180["stab0_size"],
        "orbit0_size": aut_180["orbit0_size"],
        "strictly_non_2BGA": aut_180["row_cyc6_hist"] == {"3": 45, "6": 45},
    }

    # ------------------------------------------------------------------------
    # C07: EXACT ORBIT-STABILIZER AUT(T(H_X)) TAXONOMY FOR O(19, 3) AT n=240 & 288:
    #      240 IS STRICTLY NON-ABELIAN-BB (|Aut| = 120, NON-ABELIAN, |Z| = 30),
    #      288 HAS ACCIDENTAL REGULAR ABELIAN SUBGROUP OF ORDER 144 IN |Aut| = 288!
    # ------------------------------------------------------------------------
    hx240, hz240, _, _, _, _ = build_o19_prism(c20, (0, 5, 0, 15, 0, 0), (0, 2, 6))
    k240 = 240 - gf2_rank(hx240) - gf2_rank(hz240)
    dz240, _ = find_low_weight_logical(hx240, hz240, 240, trials=200, seed=909)
    dx240, _ = find_low_weight_logical(hz240, hx240, 240, trials=200, seed=1010)
    aut_240 = exact_tanner_aut_orbit_stabilizer(hx240, 240, (1, 20, 60))

    t_z12z2 = grp_direct(c12, c2)
    hx288, hz288, _, _, _, _ = build_o19_prism(t_z12z2, (0, 2, 17, 19, 0, 0), (0, 4, 9))
    k288 = 288 - gf2_rank(hx288) - gf2_rank(hz288)
    dz288, _ = find_low_weight_logical(hx288, hz288, 288, trials=200, seed=1111)
    dx288, _ = find_low_weight_logical(hz288, hx288, 288, trials=200, seed=1212)
    aut_288 = exact_tanner_aut_orbit_stabilizer(hx288, 288, (1, 2, 24, 72))

    # Check exact regular abelian subgroup existence inside Aut(288) via integer multiplication table!
    g288 = aut_288["group_elements"]
    g288_idx = {p: idx for idx, p in enumerate(g288)}
    n288 = len(g288)
    mtab = [[0] * n288 for _ in range(n288)]
    for i, pi in enumerate(g288):
        for j, pj in enumerate(g288):
            mtab[i][j] = g288_idx[tuple(pi[pj[k]] for k in range(144))]
    id144_idx = g288_idx[tuple(range(144))]
    is_fpf = [all(p[k] != k for k in range(144)) for p in g288]
    reg_ab_288_cnt = 0
    seen_cents = set()
    for i in range(n288):
        cent = tuple(j for j in range(n288) if mtab[i][j] == mtab[j][i])
        if len(cent) == 144 and cent not in seen_cents:
            seen_cents.add(cent)
            is_ab = all(mtab[x][y] == mtab[y][x] for x in cent for y in cent)
            reg = len({g288[x][0] for x in cent}) == 144 and all(is_fpf[x] for x in cent if x != id144_idx)
            if is_ab and reg:
                reg_ab_288_cnt += 1

    c07_pass = (
        k240 == 16
        and dx240 == 12
        and dz240 == 12
        and aut_240["exact_full_aut_certified"]
        and aut_240["subgroup_size"] == 120
        and aut_240["stab0_size"] == 1
        and (not aut_240["is_abelian"])
        and aut_240["center_size"] == 30
        and k288 == 16
        and dx288 == 12
        and dz288 == 12
        and aut_288["exact_full_aut_certified"]
        and aut_288["subgroup_size"] == 288
        and aut_288["stab0_size"] == 2
        and (not aut_288["is_abelian"])
        and reg_ab_288_cnt == 1
    )
    checks["C07_o19_3_prism_240_non_abelian_bb_and_288_abelian_bb_taxonomy"] = {
        "passed": c07_pass,
        "O19_3_Z20_240": {
            "n": 240,
            "k": k240,
            "d_ub_X_Z": [dx240, dz240],
            "exact_full_aut_order": aut_240["subgroup_size"],
            "stab0_size": aut_240["stab0_size"],
            "is_abelian": aut_240["is_abelian"],
            "center_size": aut_240["center_size"],
            "strictly_non_abelian_BB": aut_240["exact_full_aut_certified"] and (not aut_240["is_abelian"]),
        },
        "O19_3_Z12xZ2_288": {
            "n": 288,
            "k": k288,
            "d_ub_X_Z": [dx288, dz288],
            "exact_full_aut_order": aut_288["subgroup_size"],
            "stab0_size": aut_288["stab0_size"],
            "is_abelian": aut_288["is_abelian"],
            "regular_abelian_order144_subgroups": reg_ab_288_cnt,
            "accidental_abelian_BB_equivalent": reg_ab_288_cnt >= 1,
        },
    }

    # ------------------------------------------------------------------------
    # C08: FIRST S_16 HECKE FIELD AT p = 463 (463a, W = +1, dim = 16)
    # ------------------------------------------------------------------------
    sp_463 = build_manin_space(463, -1)
    bp_463, frp_463 = eigenspace_basis_q(sp_463["W"], 1)
    f16_463 = charpoly_int(restrict_op_q(sp_463["hecke_mat"](2), bp_463, frp_463))
    s16_ok, s16_frob = verify_galois_sn_jordan(f16_463, (5, 23, 103))
    disc_463 = poly_disc_bareiss(f16_463)
    fe_463 = euler_fe_at_2_ok(f16_463)
    st_463 = sturm_root_count_q(f16_463, ram_lo, ram_hi)

    c08_pass = len(f16_463) == 17 and s16_ok and fe_463 and st_463 == 16 and len(str(abs(disc_463))) == 35
    checks["C08_first_s16_hecke_field_p463a"] = {
        "passed": c08_pass,
        "dim_S2_463": sp_463["dim"],
        "f16_T2": f16_463,
        "S16_jordan_frob": {str(k): v for k, v in s16_frob.items()},
        "disc_digits": len(str(abs(disc_463))),
        "euler_fe_deg32_ok": fe_463,
        "q_sturm_ramanujan_count": st_463,
    }

    # ------------------------------------------------------------------------
    # C09: FIRST S_17 HECKE FIELDS AT p = 349 (349b, m = 29) AND p = 373 (373b, m = 31)
    # ------------------------------------------------------------------------
    sp_349 = build_manin_space(349, -1)
    bm_349, frm_349 = eigenspace_basis_q(sp_349["W"], -1)
    f17_349 = charpoly_int(restrict_op_q(sp_349["hecke_mat"](2), bm_349, frm_349))
    s17_349_ok, s17_349_frob = verify_galois_sn_jordan(f17_349, (7, 13, 23))
    disc_349 = poly_disc_bareiss(f17_349)
    val3_349 = abs(sum(c * (3 ** i) for i, c in enumerate(f17_349)))
    fe_349 = euler_fe_at_2_ok(f17_349)
    st_349 = sturm_root_count_q(f17_349, ram_lo, ram_hi)

    sp_373 = build_manin_space(373, -1)
    bm_373, frm_373 = eigenspace_basis_q(sp_373["W"], -1)
    f17_373 = charpoly_int(restrict_op_q(sp_373["hecke_mat"](2), bm_373, frm_373))
    s17_373_ok, s17_373_frob = verify_galois_sn_jordan(f17_373, (7, 19, 71))
    disc_373 = poly_disc_bareiss(f17_373)
    val3_373 = abs(sum(c * (3 ** i) for i, c in enumerate(f17_373)))
    fe_373 = euler_fe_at_2_ok(f17_373)
    st_373 = sturm_root_count_q(f17_373, ram_lo, ram_hi)

    c09_pass = (
        len(f17_349) == 18
        and s17_349_ok
        and (val3_349 % 29 == 0)
        and fe_349
        and st_349 == 17
        and len(f17_373) == 18
        and s17_373_ok
        and (val3_373 % 31 == 0)
        and fe_373
        and st_373 == 17
    )
    checks["C09_first_s17_hecke_fields_p349b_and_p373b"] = {
        "passed": c09_pass,
        "p349b_S17": {
            "dim_S2": sp_349["dim"],
            "m_349": 29,
            "f17_T2": f17_349,
            "S17_jordan_frob": {str(k): v for k, v in s17_349_frob.items()},
            "abs_f17_at_3": val3_349,
            "divisible_by_m349": val3_349 % 29 == 0,
            "disc_digits": len(str(abs(disc_349))),
            "euler_fe_deg34_ok": fe_349,
            "q_sturm_count": st_349,
        },
        "p373b_S17": {
            "dim_S2": sp_373["dim"],
            "m_373": 31,
            "f17_T2": f17_373,
            "S17_jordan_frob": {str(k): v for k, v in s17_373_frob.items()},
            "abs_f17_at_3": val3_373,
            "divisible_by_m373": val3_373 % 31 == 0,
            "disc_digits": len(str(abs(disc_373))),
            "euler_fe_deg34_ok": fe_373,
            "q_sturm_count": st_373,
        },
    }

    # ------------------------------------------------------------------------
    # C10: TOP-OF-TOWER S_16 / S_17 / S_21 RAMANUJAN & EULER FE SYNTHESIS (71/71)
    # ------------------------------------------------------------------------
    fe_401 = euler_fe_at_2_ok(f21_401)
    st_401 = sturm_root_count_q(f21_401, ram_lo, ram_hi)
    val3_401 = abs(sum(c * (3 ** i) for i, c in enumerate(f21_401)))
    tot_roots = st_463 + st_349 + st_373 + st_401
    c10_pass = (
        ram_hi * ram_hi < Fraction(8)
        and s21_401_ok
        and (val3_401 % 100 == 0)
        and fe_401
        and st_401 == 21
        and tot_roots == 71
    )
    checks["C10_top_of_tower_s16_s17_s21_ramanujan_and_fe_synthesis"] = {
        "passed": c10_pass,
        "box": [str(ram_lo), str(ram_hi)],
        "total_certified_roots": tot_roots,
        "total_degree": 71,
        "p401b_S21_divisible_by_m401": val3_401 % 100 == 0,
        "all_euler_fe_ok": fe_463 and fe_349 and fe_373 and fe_401,
    }

    # ------------------------------------------------------------------------
    # ADVERSARIAL TRAPS T01..T08
    # ------------------------------------------------------------------------

    # T01: At p = 401, inert T_3 - 4 hits 16x (v_2=6 = 2+4), non-principal split T_41 - 42 dodges F_16
    #      to hit 4x (v_2=4 = 4+0, refuting naive 16x!), while gamma=(T_19-20)+(T_5-6) hits exact v_2=2!
    traps["T01_p401_three_tier_inert16x_split41_4x_gamma_exact_v2_2"] = {
        "passed": (
            gor_401["dets_by_ell_v2"]["3"] == 6
            and gor_401["dets_by_ell_v2"]["41"] == 4
            and p401_local_split["41"]["other_2primes_v2"] == 0
            and gor_401["v2_gamma_det"] == 2
        ),
        "v2_inert_T3_minus_4": gor_401["dets_by_ell_v2"]["3"],
        "v2_split_T41_minus_42": gor_401["dets_by_ell_v2"]["41"],
        "other_2primes_v2_at_41": p401_local_split["41"]["other_2primes_v2"],
        "v2_gamma_401": gor_401["v2_gamma_det"],
    }

    # T02: At p = 577, inert T_7 - 8 hits 64x (v_2 = 10) and split T_2 - 3 hits 4x (v_2 = 6), while gamma hits exact v_2 = 4!
    traps["T02_p577_inert_T7_hits_64x_split_T2_hits_4x_gamma_hits_m"] = {
        "passed": (
            gor_577["dets_by_ell_v2"]["7"] == 10
            and gor_577["dets_by_ell_v2"]["2"] == 6
            and gor_577["v2_gamma_det"] == 4
        ),
        "v2_T7_minus_8": gor_577["dets_by_ell_v2"]["7"],
        "v2_T2_minus_3": gor_577["dets_by_ell_v2"]["2"],
        "v2_gamma_577": gor_577["v2_gamma_det"],
    }

    # T03: At p = 229, principal split primes 37 and 53 have a_ell == 0 mod q_2 (refuting naive Legendre-only rule!)
    traps["T03_p229_principal_split_37_53_refutes_naive_legendre_rule"] = {
        "passed": (
            p229_table["37"]["legendre"] == 1
            and p229_table["37"]["a_ell_mod_q2"] == 0
            and p229_table["53"]["legendre"] == 1
            and p229_table["53"]["a_ell_mod_q2"] == 0
            and p229_table["3"]["a_ell_mod_q2"] == 1
        ),
        "ell_37": p229_table["37"],
        "ell_53": p229_table["53"],
        "ell_3": p229_table["3"],
    }

    # T04: Pigeonhole-MIH solver catches exact wt-12 logical on Z_12 x Z_6 [[144, 16, 12]] at W <= 12!
    trap_ok12, trap_fw12 = prove_exact_lb_pigeonhole_mih(a1_16, a2_16, hx16, hz16, 12, ((0, 1),))
    traps["T04_pigeonhole_mih_catches_exact_d12_on_z12xz6_16_12"] = {
        "passed": lb_z16_ok and (not trap_ok12) and (trap_fw12 == 12),
        "W11_true": lb_z16_ok,
        "W12_false": not trap_ok12,
        "caught_weight": trap_fw12,
    }

    # T05: 2-orbit Pigeonhole-MIH catches exact wt-12 logical on O(19, 3) x Z_15 [[180, 12, 12]] at W <= 12 on BOTH X and Z!
    t_z180_ok, t_z180_fw = prove_exact_lb_pigeonhole_mih(a1_180, a2_180, hx180, hz180, 12, ((0, 1), (45, 46)))
    t_x180_ok, t_x180_fw = prove_exact_lb_pigeonhole_mih(a2t_180, a1t_180, hz180, hx180, 12, ((0, 1), (45, 46)))
    traps["T05_pigeonhole_mih_catches_exact_d12_on_o19_3_180"] = {
        "passed": (not t_z180_ok) and (t_z180_fw == 12) and (not t_x180_ok) and (t_x180_fw == 12),
        "caught_Z_weight": t_z180_fw,
        "caught_X_weight": t_x180_fw,
    }

    # T06: Exact Orbit-Stabilizer Aut classifier separates non-abelian-BB O19_3_Z20_240 from abelian-BB O19_3_Z12xZ2_288!
    traps["T06_aut_classifier_separates_non_abelian_bb_240_from_abelian_288"] = {
        "passed": (not aut_240["is_abelian"]) and aut_240["subgroup_size"] == 120 and reg_ab_288_cnt == 1,
        "n240_non_abelian_full_aut": (not aut_240["is_abelian"]) and aut_240["exact_full_aut_certified"],
        "n288_regular_abelian_subgroups": reg_ab_288_cnt,
    }

    # T07: Jordan S_n certifier rejects reducible 25D charpoly of p = 577 (divisible by x^2 * (x^2 - 3x + 1))!
    s25_577_ok, _ = verify_galois_sn_jordan(f25_577, (7, 11, 13))
    traps["T07_jordan_sn_rejects_reducible_p577_charpoly"] = {
        "passed": (not s25_577_ok) and (f25_577[0] == 0) and (f25_577[1] == 0),
        "rejected_as_not_S25": not s25_577_ok,
        "divisible_by_x_squared": (f25_577[0] == 0) and (f25_577[1] == 0),
    }

    # T08: Tightening Q-Sturm window to [-2, +2] drops outer eigenvalues across S_16 / S_17 / S_21!
    tight_roots = (
        sturm_root_count_q(f16_463, Fraction(-2), Fraction(2))
        + sturm_root_count_q(f17_349, Fraction(-2), Fraction(2))
        + sturm_root_count_q(f17_373, Fraction(-2), Fraction(2))
        + sturm_root_count_q(f21_401, Fraction(-2), Fraction(2))
    )
    traps["T08_q_sturm_tight_window_catches_escaped_s16_s17_s21_roots"] = {
        "passed": tight_roots < 71,
        "roots_in_minus2_to_2": tight_roots,
        "escaped_roots": 71 - tight_roots,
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
