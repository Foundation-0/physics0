#!/usr/bin/env python3
"""Exact stdlib verification suite for:
  1. Non-Abelian BPT = 36 qLDPC Breakthrough & Double Exact-Certified Weight-6
     Cyclotomic/Mersenne Frontier Beating BPT = 13.5:
     - Strictly non-abelian left-right 2BGA Q_8 x Z_4 x Z_4 [[256, 36, 16]]
       (w = 8, g = 6, col_wt = 4, exact d_Z = 16 and d_X = 16 proved
       independently via 5-stage central Z_2 binary lifting [2, 1, 8, 4, 16]
       with orbits [44, 683, 62123, 67324, 1104, 13] -> 0 nontrivial logicals
       of weight <= 15 plus explicit weight-16 Z and X witnesses; exact
       BPT = 36/1 = 36; joint X-Z check-overlap profile partition [64, 64]
       unconditionally excludes all abelian 2BGA/BB presentations even though
       single-side H_X and H_Z triangle profiles are uniform [128]).
     - Weight-6 Abelian cyclotomic cyclic Z_85 x Z_2 (= Z_170) [[340, 16, 18]]
       (w = 6, g = 6, col_wt = 3, 85 = 5 * 17 | 2^8 - 1; exact d_X = d_Z = 18
       proved via pair-map rem=3 branch-and-bound at max_w = 16 excluding all
       even weights <= 16 across 13,635,379 nodes plus explicit weight-18
       logical witnesses and entrywise H_X <-> H_Z isometry; exact
       BPT = 1296/85 > 27/2 = 13.5).
     - Weight-6 Mersenne-prime cyclic Z_127 [[254, 14, 16]] (127 = 2^7 - 1,
       w = 6, g = 6, col_wt = 3; exact d_X = d_Z = 16 proved via pair-map
       branch-and-bound at max_w = 14 across 1,528,698 nodes plus explicit
       weight-16 logical witnesses and H_X <-> H_Z isometry; exact
       BPT = 1792/127 > 27/2 = 13.5 with 34 fewer qubits and +2 logicals than
       [[288, 12, 18]]).
     - Complete verified H_X and H_Z parity-check row supports and logical
       witnesses exported for downstream GPU BP+OSD circuit-noise benchmarking,
       including five additional verified frontier handoff codes tagged
       explicitly by exact_certified vs upper_bound_only status (incl. girth-8
       non-abelian D_6 x Z_16 [[384, 12, <=20]] and double-cover
       Z_32 x Z_4 x Z_2 [[512, 32, <=32]]).
  2. Extended q = 3 Eisenstein Dissection (First 27x & First q^2 | m_p
     Overshoots + Delayed-Uniformizer Trap) & q^2 | num((p-1)/12) Non-DVR
     Census (First q = 5 Non-DVR at p = 401):
     - p = 7057 (dim W^- = 302, v_3(m) = 1, soc = 1): first 27x q = 3
       overshoot (min_v = 4 on Mazur-good primes; 8 F_3-eigenblocks on
       (2, 3, 5, 7, 11) with zero chi_{-3}-dihedral blocks since common kernel
       of (T_2, T_5, T_11, T_17) has dim 1; ell = 7 == 1 mod 3 gives v_3 = 2;
       exact 2-term cure (T_5 - 6) + (T_7 - 8) hits nul_3 = 1, v_3 = 1).
     - p = 7669 (dim W^- = 336, m = 639 = 9 * 71, v_3(m) = 2, soc = 1): first
       q^2 | m_p overshoot (9x, min_v = 4 at ell = 5, 11, 59; 5 F_3-eigenblocks
       with zero chi_{-3}-dihedral blocks; exact 2-term cure
       (T_3 - 4) + 2*(T_5 - 6) hits nul_3 = 1, v_3 = 2).
     - p = 8731 (dim W^- = 380, v_3(m) = 1, soc = 1): delayed-uniformizer
       level (all Mazur-good primes <= 101 give v_3 >= 2; cured to exact 1x
       by single Mazur-good prime ell = 113 and by (T_2 - 3) + 2*(T_3 - 4)).
     - Local Eisenstein ring census across all prime levels with
       q^2 | num((p-1)/12): q = 3 (p <= 2500: 10 Gorenstein non-DVRs
       271, 487, 541, 919, 1297 [rk=3], 1621, 1999, 2161, 2269, 2377 vs
       10 DVRs), q = 5 (p <= 2500: 4 Gorenstein non-DVRs 401 [first!], 701,
       751 [v_5=3], 2351, all loc_rk = 2, soc = 1, dim(T/5) = 2 vs 14 DVRs),
       and q = 7 (p <= 2000: 6/6 DVRs), plus exact 1x stability for q = 11, 13
       (p <= 1500: 23/23 and 20/20).
  3. First Two Minimal-Level Primitive Non-S_d Weight-2 Hecke Galois Groups
     (F_20, F_42), First Prime-Level C_4 (p = 1069+), Complete 241-Factor
     p <= 1200 Non-CM Dichotomy, & First 3 | i(K) Prime-Level Hecke Field:
     - S_2(Gamma_0(47^2 = 2209)) (dim H_1^- = 188, h(-47) = 5 minimal): exact
       5D kernel of f_2209(T_2) = D_5(T_2, 2) - 9 verified mod 10007 and 10009
       with CM annihilation T_5 = T_11 = 0; exact Dickson identity
       u^5 f(u + 2/u) == u^10 - 9 u^5 + 32, non-square disc = 5^5 * 47^2, and
       Frobenius [5] & [1, 4] algebraically prove Gal == F_20 = AGL_1(F_5).
     - S_2(Gamma_0(71^2 = 5041)) (dim H_1^- = 426, h(-71) = 7 minimal): exact
       7D kernel of f_5041(T_2) = D_7(T_2, 2) + 21 verified mod 10007 with CM
       annihilation T_7 = T_11 = 0; exact Dickson identity
       u^7 f(u + 2/u) == u^14 + 21 u^7 + 128, disc = 7^7 * 71^3, and Frobenius
       [7] & [1, 6] algebraically prove Gal == F_42 = AGL_1(F_7).
     - First prime-level cyclic quartic C_4 in S_2(Gamma_0(p)) at p = 1069
       W = +1 (dim 37, f_4 = x^4 - 5 x^2 + 5, Ferrari resolvent proof
       disc = 2000, y_0 = -5, s_2 * disc = 100^2) contrasted against D_4 at
       p = 1229 W = +1, composite C_4 at N = 121, and composite V_4 at N = 169;
       complete prime-level scan 11 <= p <= 1200 (all ambient dimensions,
       4 <= d <= 32) certifies all 241 factors = 231 S_d + 9 wreaths + 1 C_4
       with 0 proper primitive non-S_d factors.
     - First 3 | i(K) prime-level weight-2 Hecke field at p = 859 W = +1
       (S_29, Round-2 idx_3 = 729, O_K / 3 O_K degrees [2, 2, 2, 2, 13],
       n_2(3) = 4 > N_3(2) = 3 -> unconditionally non-monogenic at q = 3), plus
       complete 2 | i(K) census across all 6 prime-level fields
       (347-, 401-, 499-, 577+, 761+, 887+ with minimal idx_2 = 2 at 887+).

Pure Python stdlib exact arithmetic (int / Fraction / bit-packed F_2).
Zero floats, zero bare asserts, zero external dependencies, deterministic.
"""

from fractions import Fraction
import hashlib
import json
import pathlib
import sys


# ============================================================================
# EXACT INTEGER, RATIONAL, & POCKLINGTON PRIMALITY PRIMITIVES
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


def extgcd(x, y):
    oa, ob = x, y
    s0, s1 = 1, 0
    t0, t1 = 0, 1
    while ob:
        q = oa // ob
        oa, ob = ob, oa - q * ob
        s0, s1 = s1, s0 - q * s1
        t0, t1 = t1, t0 - q * t1
    if oa < 0:
        return -oa, -s0, -t0
    return oa, s0, t0


def inv_mod_prime(a, p):
    a %= p
    if a == 0:
        raise ZeroDivisionError("zero inverse mod prime")
    return pow(a, p - 2, p)


def inv_mod_m(a, m):
    a %= m
    if a == 0:
        raise ZeroDivisionError("zero inverse mod m")
    g, s0, _ = extgcd(a, m)
    if g != 1:
        raise ZeroDivisionError("non-unit mod m")
    return s0 % m


def vq_int(n, q):
    if n == 0:
        return -1
    n = abs(n)
    c = 0
    while n % q == 0:
        n //= q
        c += 1
    return c


def isqrt_exact(n):
    if n < 0:
        raise ValueError("negative isqrt")
    if n < 2:
        return n
    x = 1 << ((n.bit_length() + 1) >> 1)
    while True:
        y = (x + n // x) >> 1
        if y >= x:
            return x
        x = y


def is_prime_det(n):
    """Deterministic primality test (exact for all n < 3.317 * 10^24 via 12-base MR)."""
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


def verify_pocklington_prime(p, f_primes, base):
    """Unconditional Pocklington primality certificate for p:
    Each q in f_primes is < 2^56 (certified prime by deterministic 12-base MR),
    F = prod(f_primes) divides p - 1 with F^2 > p, base^(p-1) == 1 mod p, and
    gcd(base^((p-1)//q) - 1, p) == 1 for all q in f_primes."""
    if p < 3:
        return False
    f_prod = 1
    for q in f_primes:
        if q >= (1 << 56) or not is_prime_det(q):
            return False
        f_prod *= q
    if f_prod * f_prod <= p:
        return False
    if (p - 1) % f_prod != 0:
        return False
    if pow(base, p - 1, p) != 1:
        return False
    for q in f_primes:
        if exact_gcd(pow(base, (p - 1) // q, p) - 1, p) != 1:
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


def comb_indices(items, r):
    """Pure stdlib deterministic k-subset generator."""
    n = len(items)
    if r == 0:
        yield ()
        return
    if r > n:
        return
    idx = list(range(r))
    yield tuple(items[i] for i in idx)
    while True:
        pos = r - 1
        while pos >= 0 and idx[pos] == pos + n - r:
            pos -= 1
        if pos < 0:
            return
        idx[pos] += 1
        for j in range(pos + 1, r):
            idx[j] = idx[j - 1] + 1
        yield tuple(items[i] for i in idx)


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
# EXACT BIT-PACKED F_2 LINEAR ALGEBRA, GROUPS, 2BGA, EICHLER O(13,3), LIFTER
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


def find_low_weight_logical(hx, hz, n_cols, trials=200, seed=1):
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


def grp_cyclic(n):
    return [[(i + j) % n for j in range(n)] for i in range(n)]


def grp_dihedral(n):
    out = [[0] * (2 * n) for _ in range(2 * n)]
    for i in range(2 * n):
        si, ri = i // n, i % n
        for j in range(2 * n):
            sj, rj = j // n, j % n
            out[i][j] = (sj * n + ((ri + rj) % n)) if si == 0 else ((1 - sj) * n + ((ri - rj) % n))
    return out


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


def verify_central_symmetry(tbl, center_elts, hx, hz):
    m = len(tbl)
    for z in center_elts:
        for r in range(m):
            zr = tbl[z][r]
            img_x = 0
            img_z = 0
            for c in range(m):
                zc = tbl[z][c]
                if (hx[r] >> c) & 1:
                    img_x |= 1 << zc
                if (hx[r] >> (m + c)) & 1:
                    img_x |= 1 << (m + zc)
                if (hz[r] >> c) & 1:
                    img_z |= 1 << zc
                if (hz[r] >> (m + c)) & 1:
                    img_z |= 1 << (m + zc)
            if img_x != hx[zr] or img_z != hz[zr]:
                return False
    return True


def verify_abelian3_hx_hz_isometry(a, b, c, hx, hz):
    """Entrywise Hamming-weight-preserving isometry swapping blocks and
    inverting (x, y, z) -> (-x mod a, -y mod b, -z mod c) mapping H_X to H_Z."""
    m = a * b * c
    bc = b * c
    for x in range(a):
        for y in range(b):
            for z in range(c):
                r = x * bc + y * c + z
                r_inv = ((-x) % a) * bc + ((-y) % b) * c + ((-z) % c)
                img = 0
                row = hx[r]
                while row:
                    lb = row & -row
                    q = lb.bit_length() - 1
                    row ^= lb
                    blk, pos = divmod(q, m)
                    px, rem = divmod(pos, bc)
                    py, pz = divmod(rem, c)
                    npos = ((-px) % a) * bc + ((-py) % b) * c + ((-pz) % c)
                    img |= 1 << ((1 - blk) * m + npos)
                if img != hz[r_inv]:
                    return False
    return True


def tanner_check_and_qubit_invariants(hx, n_tot):
    nh = len(hx)
    adj_r = [[c for c in range(n_tot) if (hx[r] >> c) & 1] for r in range(nh)]
    adj_c = [[r for r in range(nh) if (hx[r] >> c) & 1] for c in range(n_tot)]
    nbrs = [set() for _ in range(nh)]
    for c in range(n_tot):
        rs = adj_c[c]
        for i in range(len(rs)):
            for j in range(i + 1, len(rs)):
                nbrs[rs[i]].add(rs[j])
                nbrs[rs[j]].add(rs[i])
    tri_r = [tuple(sorted(len(nbrs[r] & nbrs[u]) for u in nbrs[r])) for r in range(nh)]
    qnbrs = [set() for _ in range(n_tot)]
    for r in range(nh):
        cs = adj_r[r]
        for i in range(len(cs)):
            for j in range(i + 1, len(cs)):
                qnbrs[cs[i]].add(cs[j])
                qnbrs[cs[j]].add(cs[i])
    tri_q = [tuple(sorted(len(qnbrs[c] & qnbrs[u]) for u in qnbrs[c])) for c in range(n_tot)]
    return {
        "row_tri_orbit_sizes": sorted(tri_r.count(x) for x in set(tri_r)),
        "qubit_tri_orbit_sizes": sorted(tri_q.count(x) for x in set(tri_q)),
    }


def make_central_canon(tbl, center_elts):
    m = len(tbl)
    perms = [[tbl[z][x] for x in range(m)] for z in center_elts]
    mask_m = (1 << m) - 1

    def canon(vec):
        if vec == 0:
            return 0
        bits0 = []
        bits1 = []
        v0 = vec & mask_m
        v1 = vec >> m
        while v0:
            lb = v0 & -v0
            bits0.append(lb.bit_length() - 1)
            v0 ^= lb
        while v1:
            lb = v1 & -v1
            bits1.append(lb.bit_length() - 1)
            v1 ^= lb
        best = None
        for p in perms:
            s0 = 0
            for b in bits0:
                s0 |= 1 << p[b]
            s1 = 0
            for b in bits1:
                s1 |= 1 << p[b]
            c = s0 | (s1 << m)
            if best is None or c < best:
                best = c
        return best

    return canon


def binary_lift_step(reps_small, hx_big, hx_small, copy0, copy1, row0, row1, canon_big, max_w):
    """Exact fiber-lifting step: given canonical orbit reps of ALL words w in
    ker(H_small) of weight <= max_w, returns canonical orbit reps of ALL words
    W in ker(H_big) of weight <= max_w via exact meet-in-the-middle."""
    m_s = len(hx_small)
    n_s = 2 * m_s
    n_b = 2 * len(hx_big)
    cols_s = gf2_transpose(hx_small, n_s)
    cols_b = gf2_transpose(hx_big, n_b)

    def proj_rows(col_mask, rlist):
        out = 0
        for i, r in enumerate(rlist):
            if (col_mask >> r) & 1:
                out |= 1 << i
        return out

    cols_b_r0 = [0] * n_s
    for i in range(n_s):
        diff = cols_b[copy0[i]] ^ cols_b[copy1[i]]
        p0 = proj_rows(diff, row0)
        p1 = proj_rows(diff, row1)
        if p0 != p1 or p0 != cols_s[i]:
            raise RuntimeError("central fiber identity mismatch")
        cols_b_r0[i] = proj_rows(cols_b[copy0[i]], row0)

    lifted = set()
    for w in reps_small:
        wt_w = w.bit_count()
        max_cost = (max_w - wt_w) // 2
        if max_cost < 0:
            continue
        if w == 0:
            for u in reps_small:
                if 0 < u.bit_count() <= max_cost:
                    w_big = 0
                    tu = u
                    while tu:
                        lb = tu & -tu
                        ci = lb.bit_length() - 1
                        w_big |= (1 << copy0[ci]) | (1 << copy1[ci])
                        tu ^= lb
                    lifted.add(canon_big(w_big))
            continue

        syn0 = 0
        supp_w = []
        t = w
        while t:
            lb = t & -t
            idx = lb.bit_length() - 1
            supp_w.append(idx)
            syn0 ^= cols_b_r0[idx]
            t ^= lb
        non_supp = [i for i in range(n_s) if not ((w >> i) & 1)]

        piv_s = {}
        free_s = []
        for col_idx in supp_w:
            v = cols_s[col_idx]
            xm = 1 << col_idx
            while v:
                b_bit = v.bit_length() - 1
                if b_bit in piv_s:
                    v ^= piv_s[b_bit][0]
                    xm ^= piv_s[b_bit][1]
                else:
                    piv_s[b_bit] = (v, xm)
                    break
            else:
                free_s.append(xm)
        null_masks = [0]
        for fm in free_s:
            null_masks.extend([nm ^ fm for nm in null_masks])

        r_syn = 0
        x_syn = 0
        cur = syn0
        while cur:
            b_bit = cur.bit_length() - 1
            if b_bit in piv_s:
                cur ^= piv_s[b_bit][0]
                x_syn ^= piv_s[b_bit][1]
            else:
                r_syn |= 1 << b_bit
                cur ^= 1 << b_bit

        m_ns = len(non_supp)
        rem_ns = [0] * m_ns
        xm_ns = [0] * m_ns
        for k_i, col_idx in enumerate(non_supp):
            cur = cols_s[col_idx]
            xm = 1 << col_idx
            while cur:
                b_bit = cur.bit_length() - 1
                if b_bit in piv_s:
                    cur ^= piv_s[b_bit][0]
                    xm ^= piv_s[b_bit][1]
                else:
                    rem_ns[k_i] |= 1 << b_bit
                    cur ^= 1 << b_bit
            xm_ns[k_i] = xm

        def emit_u(u_mask):
            for nm in null_masks:
                u_tot = u_mask ^ nm
                w_big = 0
                for ci in supp_w:
                    w_big |= 1 << (copy1[ci] if ((u_tot >> ci) & 1) else copy0[ci])
                extra = u_tot & ~w
                while extra:
                    lb = extra & -extra
                    ci = lb.bit_length() - 1
                    w_big |= (1 << copy0[ci]) | (1 << copy1[ci])
                    extra ^= lb
                lifted.add(canon_big(w_big))

        if r_syn == 0:
            emit_u(x_syn)
        if max_cost == 0:
            continue

        c_l = max_cost // 2
        c_r = max_cost - c_l
        if c_l > 3 or c_r > 4:
            raise RuntimeError("cost bound exceeded MITM split depth")
        left_exact = {}
        if c_l >= 1:
            for i in range(m_ns):
                ri = rem_ns[i]
                xi = xm_ns[i]
                if ri == r_syn:
                    emit_u(x_syn ^ xi)
                if c_l == 1:
                    left_exact.setdefault(ri, []).append((i, xi))
        if c_l >= 2:
            for j in range(1, m_ns):
                rj = rem_ns[j]
                xj = xm_ns[j]
                for i in range(j):
                    rij = rem_ns[i] ^ rj
                    xij = xm_ns[i] ^ xj
                    if rij == r_syn:
                        emit_u(x_syn ^ xij)
                    if c_l == 2:
                        left_exact.setdefault(rij, []).append((j, xij))
        if c_l >= 3:
            for k in range(2, m_ns):
                rk = rem_ns[k]
                xk = xm_ns[k]
                for j in range(1, k):
                    rjk = rem_ns[j] ^ rk
                    xjk = xm_ns[j] ^ xk
                    for i in range(j):
                        rijk = rem_ns[i] ^ rjk
                        xijk = xm_ns[i] ^ xjk
                        if rijk == r_syn:
                            emit_u(x_syn ^ xijk)
                        if c_l == 3:
                            left_exact.setdefault(rijk, []).append((k, xijk))
        if c_l == 0:
            for i in range(m_ns):
                if rem_ns[i] == r_syn:
                    emit_u(x_syn ^ xm_ns[i])
            continue
        lget = left_exact.get
        if c_r >= 1:
            for i1 in range(c_l, m_ns):
                lst = lget(r_syn ^ rem_ns[i1])
                if lst:
                    x1 = x_syn ^ xm_ns[i1]
                    for pl, xl in lst:
                        if pl < i1:
                            emit_u(x1 ^ xl)
                        else:
                            break
        if c_r >= 2:
            for i1 in range(c_l, m_ns - 1):
                r1 = r_syn ^ rem_ns[i1]
                x1 = x_syn ^ xm_ns[i1]
                for i2 in range(i1 + 1, m_ns):
                    lst = lget(r1 ^ rem_ns[i2])
                    if lst:
                        x12 = x1 ^ xm_ns[i2]
                        for pl, xl in lst:
                            if pl < i1:
                                emit_u(x12 ^ xl)
                            else:
                                break
        if c_r >= 3:
            for i1 in range(c_l, m_ns - 2):
                r1 = r_syn ^ rem_ns[i1]
                x1 = x_syn ^ xm_ns[i1]
                for i2 in range(i1 + 1, m_ns - 1):
                    r12 = r1 ^ rem_ns[i2]
                    x12 = x1 ^ xm_ns[i2]
                    for i3 in range(i2 + 1, m_ns):
                        lst = lget(r12 ^ rem_ns[i3])
                        if lst:
                            x123 = x12 ^ xm_ns[i3]
                            for pl, xl in lst:
                                if pl < i1:
                                    emit_u(x123 ^ xl)
                                else:
                                    break
        if c_r >= 4:
            for i1 in range(c_l, m_ns - 3):
                r1 = r_syn ^ rem_ns[i1]
                x1 = x_syn ^ xm_ns[i1]
                for i2 in range(i1 + 1, m_ns - 2):
                    r12 = r1 ^ rem_ns[i2]
                    x12 = x1 ^ xm_ns[i2]
                    for i3 in range(i2 + 1, m_ns - 1):
                        r123 = r12 ^ rem_ns[i3]
                        x123 = x12 ^ xm_ns[i3]
                        for i4 in range(i3 + 1, m_ns):
                            lst = lget(r123 ^ rem_ns[i4])
                            if lst:
                                x1234 = x123 ^ xm_ns[i4]
                                for pl, xl in lst:
                                    if pl < i1:
                                        emit_u(x1234 ^ xl)
                                    else:
                                        break
    lifted.add(0)
    return lifted


def row_supports(mat):
    out = []
    for row in mat:
        supp = []
        x = row
        while x:
            lb = x & -x
            supp.append(lb.bit_length() - 1)
            x ^= lb
        out.append(supp)
    return out


def vec_support(vec):
    supp = []
    x = vec
    while x:
        lb = x & -x
        supp.append(lb.bit_length() - 1)
        x ^= lb
    return supp


# Canonical Eichler Order O(13, 3) construction (exact Q arithmetic)
def inv_q(mat):
    n = len(mat)
    aug = [
        [Fraction(mat[r][c]) for c in range(n)]
        + [Fraction(1 if r == c else 0) for c in range(n)]
        for r in range(n)
    ]
    for c in range(n):
        piv = None
        for r in range(c, n):
            if aug[r][c] != 0:
                piv = r
                break
        if piv is None:
            raise ValueError("singular matrix in inv_q")
        aug[c], aug[piv] = aug[piv], aug[c]
        inv_p = fdiv(1, aug[c][c])
        for j in range(c, 2 * n):
            aug[c][j] *= inv_p
        for r in range(n):
            if r != c and aug[r][c] != 0:
                fac = aug[r][c]
                for j in range(c, 2 * n):
                    aug[r][j] -= fac * aug[c][j]
    return [row[n:] for row in aug]



# ============================================================================
# EXACT HEILBRONN-MEREL, MODULAR MANIN SPACES, & F_q LINEAR ALGEBRA
# ============================================================================


HM_CACHE = {}


def get_hm(ell):
    if ell in HM_CACHE:
        return HM_CACHE[ell]
    hm = []
    for a in range(1, ell + 1):
        if ell % a == 0:
            dv = ell // a
            for c in range(dv):
                hm.append((a, 0, c, dv))
        for b in range(1, a):
            c_max = (ell - 1) // (a - b)
            g = exact_gcd(b, a)
            if ell % g != 0:
                continue
            ag = a // g
            bg = b // g
            eg = ell // g
            c0 = (-eg * inv_mod_m(bg, ag)) % ag
            for c in range(c0, c_max + 1, ag):
                hm.append((a, b, c, (ell + b * c) // a))
    HM_CACHE[ell] = hm
    return hm


def det_vq_mod_qe(mat, q, e):
    """Exact v_q(det(mat)) capped at e via p-adic Gaussian elimination mod q^e."""
    n = len(mat)
    mod_m = q ** e
    a = [[x % mod_m for x in row] for row in mat]
    total_v = 0
    for col in range(n):
        best_r = -1
        best_v = e + 1
        for r in range(col, n):
            x = a[r][col]
            v = e if x == 0 else vq_int(x, q)
            if v < best_v:
                best_v = v
                best_r = r
                if v == 0:
                    break
        if best_r == -1 or best_v >= e:
            return e
        total_v += best_v
        if total_v >= e:
            return e
        if best_r != col:
            a[col], a[best_r] = a[best_r], a[col]
        piv = a[col][col]
        qpow = (q ** best_v) if best_v > 0 else 1
        u = piv // qpow
        inv_u = inv_mod_m(u, mod_m)
        row_c = a[col]
        for r in range(col + 1, n):
            val = a[r][col]
            if val == 0:
                continue
            mult = ((val // qpow) * inv_u) % mod_m
            row_r = a[r]
            for j in range(col + 1, n):
                row_r[j] = (row_r[j] - mult * row_c[j]) % mod_m
            row_r[col] = 0
    return total_v


def rank_mod_q(rows, n_cols, q):
    m = [[x % q for x in row] for row in rows]
    nr = len(m)
    r = 0
    for c in range(n_cols):
        piv = -1
        for i in range(r, nr):
            if m[i][c]:
                piv = i
                break
        if piv == -1:
            continue
        if piv != r:
            m[r], m[piv] = m[piv], m[r]
        inv_p = inv_mod_prime(m[r][c], q)
        if inv_p != 1:
            m[r] = [(x * inv_p) % q for x in m[r]]
        mr = m[r]
        for i in range(r + 1, nr):
            f = m[i][c]
            if f:
                mi = m[i]
                for j in range(c, n_cols):
                    mi[j] = (mi[j] - f * mr[j]) % q
        r += 1
    return r


def nullspace_mod_q(rows, n_cols, q):
    m = [[x % q for x in row] for row in rows]
    nr = len(m)
    pivs = []
    r = 0
    for c in range(n_cols):
        piv = -1
        for i in range(r, nr):
            if m[i][c]:
                piv = i
                break
        if piv == -1:
            continue
        if piv != r:
            m[r], m[piv] = m[piv], m[r]
        inv_p = inv_mod_prime(m[r][c], q)
        if inv_p != 1:
            m[r] = [(x * inv_p) % q for x in m[r]]
        mr = m[r]
        for i in range(nr):
            if i != r and m[i][c]:
                f = m[i][c]
                mi = m[i]
                for j in range(c, n_cols):
                    mi[j] = (mi[j] - f * mr[j]) % q
        pivs.append((r, c))
        r += 1
    pcols = {c for _, c in pivs}
    ns = []
    for fc in range(n_cols):
        if fc in pcols:
            continue
        v = [0] * n_cols
        v[fc] = 1
        for pr, pc in pivs:
            v[pc] = (-m[pr][fc]) % q
        ns.append(v)
    return ns


def build_manin_minus_mod_qe(p, q, e):
    """Exact W = -1 Hecke representation mod M = q^e (q odd)."""
    mod_m = q ** e
    invp = [0] + [pow(c, p - 2, p) for c in range(1, p)]
    n_p1 = p + 1

    def norm(c, d):
        c %= p
        d %= p
        return p if c == 0 else (d * invp[c]) % p

    def to_cd(idx):
        return (0, 1) if idx == p else (1, idx)

    s_map = [norm(d, -c) for i in range(n_p1) for (c, d) in [to_cd(i)]]
    r_map = [norm(d, -c + d) for i in range(n_p1) for (c, d) in [to_cd(i)]]
    tau_map = [norm(-c, d) for i in range(n_p1) for (c, d) in [to_cd(i)]]

    parent = list(range(n_p1))
    sgn = [1] * n_p1

    def find(x):
        if sgn[x] == 0:
            return x, 0
        path = []
        while parent[x] != x:
            path.append(x)
            x = parent[x]
        if sgn[x] == 0:
            for u in path:
                parent[u] = x
                sgn[u] = 0
            return x, 0
        acc = 1
        for u in reversed(path):
            acc *= sgn[u]
            parent[u] = x
            sgn[u] = acc
        return x, acc

    def add_sum_zero(i, j):
        ri, si = find(i)
        rj, sj = find(j)
        if si == 0 and sj == 0:
            return
        if si == 0:
            sgn[rj] = 0
            return
        if sj == 0:
            sgn[ri] = 0
            return
        if ri == rj:
            if si == sj:
                sgn[ri] = 0
            return
        parent[rj] = ri
        sgn[rj] = -si * sj

    for i in range(n_p1):
        add_sum_zero(i, tau_map[i])
        add_sum_zero(i, s_map[i])

    reps = {}
    for i in range(n_p1):
        r, s = find(i)
        if s != 0 and r not in reps:
            reps[r] = len(reps)
    nv = len(reps)

    piv = {}

    def add_rel(dmap):
        while dmap:
            dmap = {k: v % mod_m for k, v in dmap.items() if v % mod_m != 0}
            if not dmap:
                return
            unit_cols = [k for k, v in dmap.items() if v % q != 0]
            if not unit_cols:
                dmap = {k: (v // q) for k, v in dmap.items() if (v // q) != 0}
                continue
            c = min(dmap.keys())
            if c in piv:
                v = dmap[c]
                pr = piv[c]
                for k, pv in pr.items():
                    nvc = (dmap.get(k, 0) - v * pv) % mod_m
                    if nvc == 0:
                        dmap.pop(k, None)
                    else:
                        dmap[k] = nvc
                continue
            uc = min(unit_cols)
            if uc in piv:
                v = dmap[uc]
                pr = piv[uc]
                for k, pv in pr.items():
                    nvc = (dmap.get(k, 0) - v * pv) % mod_m
                    if nvc == 0:
                        dmap.pop(k, None)
                    else:
                        dmap[k] = nvc
                continue
            inv_v = inv_mod_m(dmap[uc], mod_m)
            piv[uc] = {k: (val * inv_v) % mod_m for k, val in dmap.items()}
            return

    for i in range(n_p1):
        r1 = r_map[i]
        r2 = r_map[r1]
        if i <= r1 and i <= r2:
            d = {}
            for idx in (i, r1, r2):
                ri, si = find(idx)
                if si != 0:
                    v = reps[ri]
                    d[v] = d.get(v, 0) + si
            d = {k: val for k, val in d.items() if val != 0}
            if d:
                g = 0
                for val in d.values():
                    g = exact_gcd(g, val)
                if g > 1:
                    d = {k: val // g for k, val in d.items()}
                add_rel({k: val % mod_m for k, val in d.items()})

    pcols = sorted(piv.keys())
    for i in range(len(pcols) - 1, -1, -1):
        c = pcols[i]
        pr = piv[c]
        for j in range(i):
            c2 = pcols[j]
            f = piv[c2].get(c, 0)
            if f:
                p2 = piv[c2]
                for k, pv in pr.items():
                    nvc = (p2.get(k, 0) - f * pv) % mod_m
                    if nvc == 0:
                        p2.pop(k, None)
                    else:
                        p2[k] = nvc

    free_v = [c for c in range(nv) if c not in piv]
    dim = len(free_v)
    fidx = {c: i for i, c in enumerate(free_v)}
    v_proj = [[0] * dim for _ in range(nv)]
    for c, idx in fidx.items():
        v_proj[c][idx] = 1
    for c, pr in piv.items():
        for fc, val in pr.items():
            if fc != c:
                v_proj[c][fidx[fc]] = (-val) % mod_m

    proj = []
    free_sym = [None] * dim
    for i in range(n_p1):
        r, s = find(i)
        if s == 0:
            proj.append([])
        else:
            v = reps[r]
            if v in fidx and free_sym[fidx[v]] is None:
                free_sym[fidx[v]] = (i, s)
            proj.append([(j, (val if s == 1 else -val) % mod_m) for j, val in enumerate(v_proj[v]) if val])

    def manin_0_to_neg(fc):
        a, b = fc, p
        cf = []
        while b:
            cf.append(a // b)
            a, b = b, a % b
        qm2, qm1 = 1, 0
        acc = [0] * dim
        for k, ak in enumerate(cf):
            qk = ak * qm1 + qm2
            if k >= 1:
                cv = qk % p
                dv = (qm1 if (k & 1) else -qm1) % p
                if not (cv == 0 and dv == 0):
                    for j, val in proj[norm(cv, dv)]:
                        acc[j] = (acc[j] - val) % mod_m
            qm2, qm1 = qm1, qk
        return acc

    w_mat = [[0] * dim for _ in range(dim)]
    for j in range(dim):
        fc, s = free_sym[j]
        v = manin_0_to_neg(fc)
        if s == -1:
            v = [(-x) % mod_m for x in v]
        for i in range(dim):
            w_mat[i][j] = v[i]

    inv2 = inv_mod_m(2, mod_m)
    p_minus = [[(((1 if i == j else 0) - w_mat[i][j]) * inv2) % mod_m for j in range(dim)] for i in range(dim)]
    basis_cols = []
    piv_b = {}
    for j in range(dim):
        col_v = [p_minus[i][j] for i in range(dim)]
        orig = col_v[:]
        for r in range(dim):
            if col_v[r] % q != 0:
                if r in piv_b:
                    f = col_v[r]
                    pr = piv_b[r]
                    for k in range(r, dim):
                        col_v[k] = (col_v[k] - f * pr[k]) % mod_m
                else:
                    inv_v = inv_mod_m(col_v[r], mod_m)
                    piv_b[r] = [(x * inv_v) % mod_m for x in col_v]
                    basis_cols.append(orig)
                    break

    d_m = len(basis_cols)
    b_mat = [[basis_cols[j][i] for j in range(d_m)] for i in range(dim)]
    aug = [b_mat[i][:] + [i] for i in range(dim)]
    piv_rows = []
    for c in range(d_m):
        pr = next(r for r in range(c, dim) if aug[r][c] % q != 0)
        aug[c], aug[pr] = aug[pr], aug[c]
        piv_rows.append(aug[c][d_m])
        inv_v = inv_mod_m(aug[c][c], mod_m)
        for j in range(c, d_m):
            aug[c][j] = (aug[c][j] * inv_v) % mod_m
        for r in range(c + 1, dim):
            f = aug[r][c]
            if f:
                for j in range(c, d_m):
                    aug[r][j] = (aug[r][j] - f * aug[c][j]) % mod_m

    sub = [b_mat[r][:] + [1 if i == j else 0 for j in range(d_m)] for i, r in enumerate(piv_rows)]
    for c in range(d_m):
        pr = next(r for r in range(c, d_m) if sub[r][c] % q != 0)
        sub[c], sub[pr] = sub[pr], sub[c]
        inv_v = inv_mod_m(sub[c][c], mod_m)
        sub[c] = [(x * inv_v) % mod_m for x in sub[c]]
        for r in range(d_m):
            if r != c and sub[r][c]:
                f = sub[r][c]
                sub[r] = [(sub[r][k] - f * sub[c][k]) % mod_m for k in range(2 * d_m)]
    b_inv = [row[d_m:] for row in sub]

    def hecke_w_minus(ell):
        hm = get_hm(ell)
        t_full = [[0] * dim for _ in range(dim)]
        for j in range(dim):
            fc, s = free_sym[j]
            c0, d0 = to_cd(fc)
            acc = [0] * dim
            for ma, mb, mc, md in hm:
                nc = (c0 * ma + d0 * mc) % p
                nd = (c0 * mb + d0 * md) % p
                if nc == 0 and nd == 0:
                    continue
                for r_i, val in proj[norm(nc, nd)]:
                    acc[r_i] = (acc[r_i] + val) % mod_m
            if s == -1:
                acc = [(-x) % mod_m for x in acc]
            for i in range(dim):
                t_full[i][j] = acc[i]
        tb_sub = [[sum(t_full[r][k] * b_mat[k][j] for k in range(dim)) % mod_m for j in range(d_m)] for r in piv_rows]
        return [[sum(b_inv[i][k] * tb_sub[k][j] for k in range(d_m)) % mod_m for j in range(d_m)] for i in range(d_m)]

    return dim, d_m, hecke_w_minus



BIGP = (1 << 127) - 1
HM2 = ((1, 0, 0, 2), (1, 0, 1, 2), (2, 0, 0, 1), (2, 1, 0, 1))


def build_t2_charpoly_exact(p, w_sign):
    """Exact charpoly of T_2 on W = w_sign of S_2(Gamma_0(p))^- via 127-bit
    Hessenberg reduction with independent Cayley-Hamilton verification."""
    mod_p = BIGP
    invp = [0] + [pow(c, p - 2, p) for c in range(1, p)]
    n_p1 = p + 1

    def norm(c, d):
        c %= p
        d %= p
        return p if c == 0 else (d * invp[c]) % p

    def to_cd(idx):
        return (0, 1) if idx == p else (1, idx)

    s_map = [norm(d, -c) for i in range(n_p1) for (c, d) in [to_cd(i)]]
    r_map = [norm(d, -c + d) for i in range(n_p1) for (c, d) in [to_cd(i)]]
    tau_map = [norm(-c, d) for i in range(n_p1) for (c, d) in [to_cd(i)]]

    parent = list(range(n_p1))
    sgn = [1] * n_p1

    def find(x):
        if sgn[x] == 0:
            return x, 0
        path = []
        while parent[x] != x:
            path.append(x)
            x = parent[x]
        if sgn[x] == 0:
            for u in path:
                parent[u] = x
                sgn[u] = 0
            return x, 0
        acc = 1
        for u in reversed(path):
            acc *= sgn[u]
            parent[u] = x
            sgn[u] = acc
        return x, acc

    def add_sum_zero(i, j):
        ri, si = find(i)
        rj, sj = find(j)
        if si == 0 and sj == 0:
            return
        if si == 0:
            sgn[rj] = 0
            return
        if sj == 0:
            sgn[ri] = 0
            return
        if ri == rj:
            if si == sj:
                sgn[ri] = 0
            return
        parent[rj] = ri
        sgn[rj] = -si * sj

    for i in range(n_p1):
        add_sum_zero(i, tau_map[i])
        add_sum_zero(i, s_map[i])

    reps = {}
    for i in range(n_p1):
        r, s = find(i)
        if s != 0 and r not in reps:
            reps[r] = len(reps)
    nv = len(reps)

    piv = {}
    for i in range(n_p1):
        r1 = r_map[i]
        r2 = r_map[r1]
        if i <= r1 and i <= r2:
            d = {}
            for idx in (i, r1, r2):
                ri, si = find(idx)
                if si != 0:
                    v = reps[ri]
                    d[v] = (d.get(v, 0) + si) % mod_p
            d = {k: v for k, v in d.items() if v}
            while d:
                c = min(d.keys())
                v = d[c] % mod_p
                if v == 0:
                    del d[c]
                    continue
                if c in piv:
                    pr = piv[c]
                    for k, pv in pr.items():
                        nvc = (d.get(k, 0) - v * pv) % mod_p
                        if nvc == 0:
                            d.pop(k, None)
                        else:
                            d[k] = nvc
                else:
                    inv_v = pow(v, mod_p - 2, mod_p)
                    piv[c] = {k: (val * inv_v) % mod_p for k, val in d.items()}
                    break

    pcols = sorted(piv.keys())
    for i in range(len(pcols) - 1, -1, -1):
        c = pcols[i]
        pr = piv[c]
        for j in range(i):
            c2 = pcols[j]
            f = piv[c2].get(c, 0)
            if f:
                p2 = piv[c2]
                for k, pv in pr.items():
                    nvc = (p2.get(k, 0) - f * pv) % mod_p
                    if nvc == 0:
                        p2.pop(k, None)
                    else:
                        p2[k] = nvc

    free_v = [c for c in range(nv) if c not in piv]
    dim = len(free_v)
    fidx = {c: i for i, c in enumerate(free_v)}
    v_proj = [[0] * dim for _ in range(nv)]
    for c, idx in fidx.items():
        v_proj[c][idx] = 1
    for c, pr in piv.items():
        for fc, val in pr.items():
            if fc != c:
                v_proj[c][fidx[fc]] = (-val) % mod_p

    proj = []
    free_sym = [None] * dim
    for i in range(n_p1):
        r, s = find(i)
        if s == 0:
            proj.append([])
        else:
            v = reps[r]
            if v in fidx and free_sym[fidx[v]] is None:
                free_sym[fidx[v]] = (i, s)
            proj.append([(j, (val if s == 1 else -val) % mod_p) for j, val in enumerate(v_proj[v]) if val])

    def manin_0_to_neg(fc):
        a, b = fc, p
        cf = []
        while b:
            cf.append(a // b)
            a, b = b, a % b
        qm2, qm1 = 1, 0
        acc = [0] * dim
        for k, ak in enumerate(cf):
            qk = ak * qm1 + qm2
            if k >= 1:
                cv = qk % p
                dv = (qm1 if (k & 1) else -qm1) % p
                if not (cv == 0 and dv == 0):
                    for j, val in proj[norm(cv, dv)]:
                        acc[j] = (acc[j] - val) % mod_p
            qm2, qm1 = qm1, qk
        return acc

    w_mat = [[0] * dim for _ in range(dim)]
    t2 = [[0] * dim for _ in range(dim)]
    for j in range(dim):
        fc, s = free_sym[j]
        vw = manin_0_to_neg(fc)
        if s == -1:
            vw = [(-x) % mod_p for x in vw]
        for i in range(dim):
            w_mat[i][j] = vw[i]
        c0, d0 = to_cd(fc)
        acc = [0] * dim
        for ma, mb, mc, md in HM2:
            nc = (c0 * ma + d0 * mc) % p
            nd = (c0 * mb + d0 * md) % p
            if nc == 0 and nd == 0:
                continue
            for r_i, val in proj[norm(nc, nd)]:
                acc[r_i] = (acc[r_i] + val) % mod_p
        if s == -1:
            acc = [(-x) % mod_p for x in acc]
        for i in range(dim):
            t2[i][j] = acc[i]

    piv_w = {}
    for i in range(dim):
        v = [(w_mat[i][j] - (w_sign if i == j else 0)) % mod_p for j in range(dim)]
        for c in range(dim):
            if v[c]:
                if c in piv_w:
                    f = v[c]
                    pr = piv_w[c]
                    for k in range(c, dim):
                        v[k] = (v[k] - f * pr[k]) % mod_p
                else:
                    inv_v = pow(v[c], mod_p - 2, mod_p)
                    piv_w[c] = [(x * inv_v) % mod_p for x in v]
                    break
    pcs = sorted(piv_w.keys())
    for i in range(len(pcs) - 1, -1, -1):
        c = pcs[i]
        pr = piv_w[c]
        for j in range(i):
            c2 = pcs[j]
            f = piv_w[c2][c]
            if f:
                for k in range(c, dim):
                    piv_w[c2][k] = (piv_w[c2][k] - f * pr[k]) % mod_p
    fr = [c for c in range(dim) if c not in piv_w]
    d = len(fr)
    if d == 0:
        return [1]
    basis = []
    for fc in fr:
        v = [0] * dim
        v[fc] = 1
        for pc, pr in piv_w.items():
            v[pc] = (-pr[fc]) % mod_p
        basis.append(v)
    a_sub = [[sum(t2[fc_i][k] * basis[j][k] for k in range(dim)) % mod_p for j in range(d)] for fc_i in fr]

    h_mat = [row[:] for row in a_sub]
    for k in range(d - 2):
        piv_r = next((r for r in range(k + 1, d) if h_mat[r][k]), -1)
        if piv_r == -1:
            continue
        if piv_r != k + 1:
            h_mat[k + 1], h_mat[piv_r] = h_mat[piv_r], h_mat[k + 1]
            for r in range(d):
                h_mat[r][k + 1], h_mat[r][piv_r] = h_mat[r][piv_r], h_mat[r][k + 1]
        inv_h = pow(h_mat[k + 1][k], mod_p - 2, mod_p)
        for r in range(k + 2, d):
            if h_mat[r][k]:
                f = (h_mat[r][k] * inv_h) % mod_p
                for j in range(k, d):
                    h_mat[r][j] = (h_mat[r][j] - f * h_mat[k + 1][j]) % mod_p
                for i in range(d):
                    h_mat[i][k + 1] = (h_mat[i][k + 1] + f * h_mat[i][r]) % mod_p
    ps = [[1]]
    for k in range(1, d + 1):
        pk = [0] * (k + 1)
        pm = ps[k - 1]
        hkk = h_mat[k - 1][k - 1]
        for j in range(k):
            pk[j + 1] = (pk[j + 1] + pm[j]) % mod_p
            pk[j] = (pk[j] - hkk * pm[j]) % mod_p
        prod = 1
        for i in range(k - 1, 0, -1):
            prod = (prod * h_mat[i][i - 1]) % mod_p
            if prod == 0:
                break
            coef = (prod * h_mat[i - 1][k - 1]) % mod_p
            if coef:
                pi = ps[i - 1]
                for j in range(len(pi)):
                    pk[j] = (pk[j] - coef * pi[j]) % mod_p
        ps.append(pk)
    half = mod_p >> 1
    poly = [c - mod_p if c > half else c for c in ps[d]]

    v_cur = [1 if i == 0 else 0 for i in range(d)]
    acc_ch = [(poly[0] * v_cur[i]) % mod_p for i in range(d)]
    for k in range(1, d + 1):
        v_cur = [sum(a_sub[i][j] * v_cur[j] for j in range(d)) % mod_p for i in range(d)]
        ck = poly[k] % mod_p
        for i in range(d):
            acc_ch[i] = (acc_ch[i] + ck * v_cur[i]) % mod_p
    if any(x != 0 for x in acc_ch):
        raise RuntimeError("Cayley-Hamilton check failed")
    return poly


def poly_divmod_z(a, b):
    a = list(a)
    db = len(b) - 1
    if len(a) - 1 < db:
        return [0], a
    q = [0] * (len(a) - db)
    for i in range(len(a) - 1, db - 1, -1):
        c = a[i]
        q[i - db] = c
        for j in range(db + 1):
            a[i - db + j] -= c * b[j]
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    return q, a


def strip_lin_quad(poly):
    cur = list(poly)
    for r in range(-8, 9):
        while len(cur) > 1:
            qd, rm = poly_divmod_z(cur, [-r, 1])
            if rm == [0]:
                cur = qd
            else:
                break
    for b in range(-6, 7):
        for c in range(-12, 13):
            if b * b - 4 * c <= 0:
                continue
            while len(cur) > 2:
                qd, rm = poly_divmod_z(cur, [c, b, 1])
                if rm == [0]:
                    cur = qd
                else:
                    break
    return cur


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


def dedekind_q_maximal(poly, q):
    def trim(a):
        a = list(a)
        while len(a) > 1 and a[-1] == 0:
            a.pop()
        return a

    def pmod(a, b):
        a = trim([c % q for c in a])
        b = trim([c % q for c in b])
        db = len(b) - 1
        inv_l = inv_mod_prime(b[-1], q)
        while len(a) - 1 >= db and not (len(a) == 1 and a[0] == 0):
            fc = (a[-1] * inv_l) % q
            sh = len(a) - 1 - db
            for i in range(db + 1):
                a[sh + i] = (a[sh + i] - fc * b[i]) % q
            a = trim(a)
        return a

    def pdiv(a, b):
        a = trim([c % q for c in a])
        b = trim([c % q for c in b])
        db = len(b) - 1
        inv_l = inv_mod_prime(b[-1], q)
        quot = [0] * max(1, len(a) - db)
        while len(a) - 1 >= db and not (len(a) == 1 and a[0] == 0):
            fc = (a[-1] * inv_l) % q
            sh = len(a) - 1 - db
            quot[sh] = fc
            for i in range(db + 1):
                a[sh + i] = (a[sh + i] - fc * b[i]) % q
            a = trim(a)
        return trim(quot)

    def pmul_z(a, b):
        r = [0] * (len(a) + len(b) - 1)
        for i, ca in enumerate(a):
            for j, cb in enumerate(b):
                r[i + j] += ca * cb
        return r

    def pgcd(a, b):
        a = trim([c % q for c in a])
        b = trim([c % q for c in b])
        while not (len(b) == 1 and b[0] == 0):
            a, b = b, pmod(a, b)
        inv_l = inv_mod_prime(a[-1], q)
        return [(c * inv_l) % q for c in a]

    def radical(a):
        a = trim([c % q for c in a])
        if len(a) <= 1:
            return [1]
        da = trim([(a[i] * i) % q for i in range(1, len(a))])
        if len(da) == 1 and da[0] == 0:
            rt = [a[q * i] for i in range(0, (len(a) - 1) // q + 1)]
            return radical(rt)
        g = pgcd(a, da)
        w = pdiv(a, g)
        rad_g = radical(g)
        extra = pdiv(rad_g, pgcd(rad_g, w))
        return trim([c % q for c in pmul_z(w, extra)])

    fq = trim([c % q for c in poly])
    g = radical(fq)
    h = pdiv(fq, g)
    gh_z = pmul_z(g, h)
    gh_z += [0] * (len(poly) - len(gh_z))
    r = [((poly[i] - gh_z[i]) // q) % q for i in range(len(poly))]
    d1 = pgcd(g, h)
    d2 = pgcd(d1, r)
    return len(d2) == 1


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


def exact_hnf_rows(rows, d):
    m = [r[:] for r in rows]
    nr = len(m)
    r = 0
    for c in range(d):
        while True:
            nz = [i for i in range(r, nr) if m[i][c] != 0]
            if not nz:
                break
            if len(nz) == 1:
                piv = nz[0]
                if piv != r:
                    m[r], m[piv] = m[piv], m[r]
                if m[r][c] < 0:
                    m[r] = [-x for x in m[r]]
                break
            piv = min(nz, key=lambda i: abs(m[i][c]))
            if piv != r:
                m[r], m[piv] = m[piv], m[r]
            if m[r][c] < 0:
                m[r] = [-x for x in m[r]]
            p_val = m[r][c]
            for i in range(r + 1, nr):
                if m[i][c] != 0:
                    q_val = m[i][c] // p_val
                    for j in range(c, d):
                        m[i][j] -= q_val * m[r][j]
        if r < nr and m[r][c] != 0:
            p_val = m[r][c]
            for i in range(r):
                q_val = m[i][c] // p_val
                if q_val:
                    for j in range(c, d):
                        m[i][j] -= q_val * m[r][j]
            r += 1
    return m[:d]


def round2_q_maximal_and_splitting(f, q):
    """Exact Zassenhaus Round-2 q-maximal overorder O_{K,q} plus exact Berlekamp
    idempotent splitting of (O_K / q O_K) / rad into prime residue degrees."""
    d = len(f) - 1
    cur = [1] + [0] * (d - 1)
    pows = []
    for _ in range(2 * d):
        pows.append(cur)
        nxt = [0] + cur[:-1]
        top = cur[-1]
        if top:
            for j in range(d):
                nxt[j] -= top * f[j]
        cur = nxt

    def mul_q_field(u, v):
        res = [Fraction(0)] * d
        for i, a in enumerate(u):
            if a:
                for j, b in enumerate(v):
                    if b:
                        ab = a * b
                        pw = pows[i + j]
                        for k in range(d):
                            if pw[k]:
                                res[k] += ab * pw[k]
        return res

    b_mat = [[Fraction(1 if i == j else 0) for j in range(d)] for i in range(d)]
    total_index_q = 1

    while True:
        b_inv = inv_q(b_mat)
        m_ex = []
        m_mod = []
        for i in range(d):
            mi_e = []
            mi_m = []
            for j in range(d):
                prod = mul_q_field(b_mat[i], b_mat[j])
                coords_e = []
                coords_m = []
                for k in range(d):
                    s_val = sum((prod[t] * b_inv[t][k] for t in range(d)), Fraction(0))
                    if s_val.denominator != 1:
                        raise RuntimeError("non-integral order multiplication table")
                    coords_e.append(s_val.numerator)
                    coords_m.append(s_val.numerator % q)
                mi_e.append(coords_e)
                mi_m.append(coords_m)
            m_ex.append(mi_e)
            m_mod.append(mi_m)

        one_b = [int(b_inv[0][k]) % q for k in range(d)]

        def mul_v(u, v):
            out = [0] * d
            for i in range(d):
                ui = u[i]
                if not ui:
                    continue
                mi = m_mod[i]
                for j in range(d):
                    vj = v[j]
                    if not vj:
                        continue
                    uv = (ui * vj) % q
                    mij = mi[j]
                    for k in range(d):
                        if mij[k]:
                            out[k] = (out[k] + uv * mij[k]) % q
            return out

        def pow_v(u, e):
            r = one_b[:]
            b = u[:]
            while e:
                if e & 1:
                    r = mul_v(r, b)
                b = mul_v(b, b)
                e >>= 1
            return r

        qr = q
        while qr < d:
            qr *= q
        f_rows = [[0] * d for _ in range(d)]
        for i in range(d):
            v = [0] * d
            v[i] = 1
            pv = pow_v(v, qr)
            for r in range(d):
                f_rows[r][i] = pv[r]
        iq_basis = nullspace_mod_q(f_rows, d, q)
        if not iq_basis:
            break

        rmat = [v[:] for v in iq_basis]
        k_iq = len(rmat)
        piv_c = []
        r_idx = 0
        for c in range(d):
            piv = -1
            for i in range(r_idx, k_iq):
                if rmat[i][c]:
                    piv = i
                    break
            if piv == -1:
                continue
            rmat[r_idx], rmat[piv] = rmat[piv], rmat[r_idx]
            inv_c = inv_mod_prime(rmat[r_idx][c], q)
            rmat[r_idx] = [(x * inv_c) % q for x in rmat[r_idx]]
            for i in range(k_iq):
                if i != r_idx and rmat[i][c]:
                    fc = rmat[i][c]
                    rmat[i] = [(rmat[i][j] - fc * rmat[r_idx][j]) % q for j in range(d)]
            piv_c.append(c)
            r_idx += 1
        piv_set = set(piv_c)
        comp_cols = [c for c in range(d) if c not in piv_set]
        u_b = rmat + [[q if j == c else 0 for j in range(d)] for c in comp_cols]
        u_b_inv = inv_q([[Fraction(x) for x in row] for row in u_b])
        eqs = []
        for m_idx in range(d):
            um = u_b[m_idx]
            cols_i = []
            for i in range(d):
                vb = [sum(um[j] * m_ex[i][j][k] for j in range(d)) for k in range(d)]
                vu = []
                for k in range(d):
                    s_val = sum((Fraction(vb[t]) * u_b_inv[t][k] for t in range(d)), Fraction(0))
                    if s_val.denominator != 1:
                        raise RuntimeError("non-ideal multiplier check")
                    vu.append(s_val.numerator % q)
                cols_i.append(vu)
            for k in range(d):
                row = [cols_i[i][k] for i in range(d)]
                if any(row):
                    eqs.append(row)
        y_basis = nullspace_mod_q(eqs, d, q)
        if not y_basis:
            break
        new_vecs = b_mat[:]
        for y in y_basis:
            v = [sum((Fraction(y[i], q) * b_mat[i][j] for i in range(d)), Fraction(0)) for j in range(d)]
            new_vecs.append(v)
        den = 1
        for v in new_vecs:
            for x in v:
                den = exact_lcm(den, x.denominator)
        hnf = exact_hnf_rows([[int(x * den) for x in v] for v in new_vecs], d)
        b_new = [[Fraction(x, den) for x in row] for row in hnf]
        det_old = Fraction(1)
        det_new = Fraction(1)
        for i in range(d):
            det_old *= b_mat[i][i]
            det_new *= b_new[i][i]
        gain_f = fdiv(det_old, det_new)
        if gain_f.denominator != 1:
            raise RuntimeError("non-integral index gain")
        gain = gain_f.numerator
        if gain == 1:
            break
        total_index_q *= gain
        b_mat = b_new

    # Exact Berlekamp idempotent splitting of A_red = (O_K / q O_K) / rad
    b_inv = inv_q(b_mat)
    m_mod = []
    for i in range(d):
        mi = []
        for j in range(d):
            prod = mul_q_field(b_mat[i], b_mat[j])
            mi.append([int(sum((prod[t] * b_inv[t][k] for t in range(d)), Fraction(0)).numerator) % q for k in range(d)])
        m_mod.append(mi)
    one_b = [int(b_inv[0][k]) % q for k in range(d)]

    def mul_v_f(u, v):
        out = [0] * d
        for i in range(d):
            if not u[i]:
                continue
            for j in range(d):
                if not v[j]:
                    continue
                uv = (u[i] * v[j]) % q
                mij = m_mod[i][j]
                for k in range(d):
                    if mij[k]:
                        out[k] = (out[k] + uv * mij[k]) % q
        return out

    def pow_v_f(u, e):
        r = one_b[:]
        b = u[:]
        while e:
            if e & 1:
                r = mul_v_f(r, b)
            b = mul_v_f(b, b)
            e >>= 1
        return r

    qr = q
    while qr < d:
        qr *= q
    fr_mat = [[0] * d for _ in range(d)]
    for i in range(d):
        v = [0] * d
        v[i] = 1
        pv = pow_v_f(v, qr)
        for r in range(d):
            fr_mat[r][i] = pv[r]
    rad_basis = nullspace_mod_q(fr_mat, d, q)

    rmat = [v[:] for v in rad_basis]
    piv_c = []
    r_idx = 0
    for c in range(d):
        piv = -1
        for i in range(r_idx, len(rmat)):
            if rmat[i][c]:
                piv = i
                break
        if piv == -1:
            continue
        rmat[r_idx], rmat[piv] = rmat[piv], rmat[r_idx]
        inv_c = inv_mod_prime(rmat[r_idx][c], q)
        rmat[r_idx] = [(x * inv_c) % q for x in rmat[r_idx]]
        for i in range(len(rmat)):
            if i != r_idx and rmat[i][c]:
                fc = rmat[i][c]
                rmat[i] = [(rmat[i][j] - fc * rmat[r_idx][j]) % q for j in range(d)]
        piv_c.append(c)
        r_idx += 1
    piv_set = set(piv_c)
    comp = [c for c in range(d) if c not in piv_set]
    m_red = len(comp)

    def proj(v):
        w = v[:]
        for row_i, pc in enumerate(piv_c):
            if w[pc]:
                fc = w[pc]
                for j in range(d):
                    w[j] = (w[j] - fc * rmat[row_i][j]) % q
        return [w[c] for c in comp]

    def lift(u):
        v = [0] * d
        for idx_c, c in enumerate(comp):
            v[c] = u[idx_c]
        return v

    f_red = [[0] * m_red for _ in range(m_red)]
    for i in range(m_red):
        u = [0] * m_red
        u[i] = 1
        pu = proj(pow_v_f(lift(u), q))
        for r in range(m_red):
            f_red[r][i] = pu[r]
    fi_mat = [[(f_red[i][j] - (1 if i == j else 0)) % q for j in range(m_red)] for i in range(m_red)]
    fix_basis = nullspace_mod_q(fi_mat, m_red, q)

    spaces = [[[1 if i == j else 0 for j in range(m_red)] for i in range(m_red)]]
    for u in fix_basis:
        mu = [[0] * m_red for _ in range(m_red)]
        for j in range(m_red):
            ej = [0] * m_red
            ej[j] = 1
            col = proj(mul_v_f(lift(u), lift(ej)))
            for i in range(m_red):
                mu[i][j] = col[i]
        new_spaces = []
        for sp_b in spaces:
            if len(sp_b) == 1:
                new_spaces.append(sp_b)
                continue
            for c in range(q):
                eq = [
                    [sum(((mu[ri][j] - (c if ri == j else 0)) * v[j]) for j in range(m_red)) % q for v in sp_b]
                    for ri in range(m_red)
                ]
                co = nullspace_mod_q(eq, len(sp_b), q)
                if co:
                    sub = [[sum(cf[k] * sp_b[k][j] for k in range(len(sp_b))) % q for j in range(m_red)] for cf in co]
                    new_spaces.append(sub)
        spaces = new_spaces
    f_degs = sorted(len(sp_b) for sp_b in spaces)
    if len(f_degs) != len(fix_basis) or sum(f_degs) != m_red:
        raise RuntimeError("Berlekamp splitting invariant failed")

    def num_irreds(q0, r0):
        divs = [k for k in range(1, r0 + 1) if r0 % k == 0]
        total = 0
        for k in divs:
            n_val = r0 // k
            mu_v = 1
            t = n_val
            p0 = 2
            while p0 * p0 <= t:
                if t % p0 == 0:
                    t //= p0
                    if t % p0 == 0:
                        mu_v = 0
                        break
                    mu_v = -mu_v
                p0 += 1
            if mu_v != 0 and t > 1:
                mu_v = -mu_v
            total += mu_v * (q0 ** k)
        return total // r0

    obs = []
    for r0 in sorted(set(f_degs)):
        c0 = f_degs.count(r0)
        ni = num_irreds(q, r0)
        if c0 > ni:
            obs.append([r0, c0, ni])
    return {
        "index_q": total_index_q,
        "dim_red": m_red,
        "num_primes_above_q": len(fix_basis),
        "residue_degrees": f_degs,
        "dedekind_obstructions": obs,
    }


def factor_z_monic_sqfree(f):
    """Exact pure-stdlib factorization of monic squarefree f in Z[x] via
    Cantor-Zassenhaus mod q + Hensel quadratic lifting + subset recombination."""
    deg = len(f) - 1
    if deg <= 1:
        return [f]

    def pmod_q(a, q):
        r = [c % q for c in a]
        while len(r) > 1 and r[-1] == 0:
            r.pop()
        return r

    def pmul_q(a, b, q):
        r = [0] * (len(a) + len(b) - 1)
        for i, ca in enumerate(a):
            if ca:
                for j, cb in enumerate(b):
                    r[i + j] = (r[i + j] + ca * cb) % q
        while len(r) > 1 and r[-1] == 0:
            r.pop()
        return r

    def pdivmod_q(a, b, q):
        a = pmod_q(a, q)
        b = pmod_q(b, q)
        db = len(b) - 1
        inv_l = inv_mod_prime(b[-1], q)
        if len(a) - 1 < db:
            return [0], a
        quot = [0] * (len(a) - db)
        while len(a) - 1 >= db and not (len(a) == 1 and a[0] == 0):
            fc = (a[-1] * inv_l) % q
            sh = len(a) - 1 - db
            quot[sh] = fc
            for i in range(db + 1):
                a[sh + i] = (a[sh + i] - fc * b[i]) % q
            while len(a) > 1 and a[-1] == 0:
                a.pop()
        while len(quot) > 1 and quot[-1] == 0:
            quot.pop()
        return quot, a

    def pgcd_q(a, b, q):
        a = pmod_q(a, q)
        b = pmod_q(b, q)
        while not (len(b) == 1 and b[0] == 0):
            _, r = pdivmod_q(a, b, q)
            a, b = b, r
        inv_l = inv_mod_prime(a[-1], q)
        return [(c * inv_l) % q for c in a]

    def ppow_q(base, exp, modp, q):
        r = [1]
        _, b = pdivmod_q(base, modp, q)
        while exp:
            if exp & 1:
                _, r = pdivmod_q(pmul_q(r, b, q), modp, q)
            _, b = pdivmod_q(pmul_q(b, b, q), modp, q)
            exp >>= 1
        return r

    def factor_mod_q(poly, q):
        fq = pmod_q(poly, q)
        ddf = []
        h = [0, 1]
        cur = list(fq)
        d_cur = 1
        while len(cur) - 1 >= 2 * d_cur:
            h = ppow_q(h, q, cur, q)
            hd = list(h)
            if len(hd) < 2:
                hd += [0] * (2 - len(hd))
            hd[1] = (hd[1] - 1) % q
            g = pgcd_q(hd, cur, q)
            if len(g) > 1:
                ddf.append((g, d_cur))
                cur, _ = pdivmod_q(cur, g, q)
                _, h = pdivmod_q(h, cur, q)
            d_cur += 1
        if len(cur) - 1 > 0:
            ddf.append((cur, len(cur) - 1))
        rng = DetXorshift64(12345 + q)
        irreds = []
        for g, d_cur in ddf:
            stack = [g]
            while stack:
                u = stack.pop()
                if len(u) - 1 == d_cur:
                    irreds.append(u)
                    continue
                while True:
                    a = pmod_q([int(rng.next_u64() % q) for _ in range(len(u) - 1)], q)
                    if len(a) <= 1:
                        continue
                    g1 = pgcd_q(a, u, q)
                    if 1 < len(g1) < len(u):
                        q1, _ = pdivmod_q(u, g1, q)
                        stack.append(g1)
                        stack.append(q1)
                        break
                    exp = ((q ** d_cur) - 1) // 2
                    ap = ppow_q(a, exp, u, q)
                    ap[0] = (ap[0] - 1) % q
                    g2 = pgcd_q(ap, u, q)
                    if 1 < len(g2) < len(u):
                        q2, _ = pdivmod_q(u, g2, q)
                        stack.append(g2)
                        stack.append(q2)
                        break
        return irreds

    def pextgcd_q(a, b, q):
        if len(b) == 1 and b[0] == 0:
            inv_l = inv_mod_prime(a[-1], q)
            return [(c * inv_l) % q for c in a], [inv_l], [0]
        quot, rem = pdivmod_q(a, b, q)
        g, x1, y1 = pextgcd_q(b, rem, q)
        qy = pmul_q(quot, y1, q)
        mlen = max(len(x1), len(qy))
        y = [((x1[i] if i < len(x1) else 0) - (qy[i] if i < len(qy) else 0)) % q for i in range(mlen)]
        while len(y) > 1 and y[-1] == 0:
            y.pop()
        return g, y1, y

    def hensel_lift_pair(fp, g0, h0, q, k_steps):
        _, s, t = pextgcd_q(g0, h0, q)
        g = list(g0)
        h = list(h0)
        mod = q

        def pmul_m(a, b, m):
            r = [0] * (len(a) + len(b) - 1)
            for i, ca in enumerate(a):
                for j, cb in enumerate(b):
                    r[i + j] = (r[i + j] + ca * cb) % m
            while len(r) > 1 and r[-1] == 0:
                r.pop()
            return r

        def psub_m(a, b, m):
            ml = max(len(a), len(b))
            r = [((a[i] if i < len(a) else 0) - (b[i] if i < len(b) else 0)) % m for i in range(ml)]
            while len(r) > 1 and r[-1] == 0:
                r.pop()
            return r

        def padd_m(a, b, m):
            ml = max(len(a), len(b))
            r = [((a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0)) % m for i in range(ml)]
            while len(r) > 1 and r[-1] == 0:
                r.pop()
            return r

        def pdivmod_monic_m(a, b, m):
            a = [c % m for c in a]
            while len(a) > 1 and a[-1] == 0:
                a.pop()
            db = len(b) - 1
            if len(a) - 1 < db:
                return [0], a
            quot = [0] * (len(a) - db)
            while len(a) - 1 >= db and not (len(a) == 1 and a[0] == 0):
                fc = a[-1] % m
                sh = len(a) - 1 - db
                quot[sh] = fc
                for i in range(db + 1):
                    a[sh + i] = (a[sh + i] - fc * b[i]) % m
                while len(a) > 1 and a[-1] == 0:
                    a.pop()
            while len(quot) > 1 and quot[-1] == 0:
                quot.pop()
            return quot, a

        for _ in range(k_steps):
            mod2 = mod * mod
            e = psub_m(fp, pmul_m(g, h, mod2), mod2)
            q_e, r_e = pdivmod_monic_m(pmul_m(s, e, mod2), h, mod2)
            g = padd_m(g, padd_m(pmul_m(t, e, mod2), pmul_m(q_e, g, mod2), mod2), mod2)
            h = padd_m(h, r_e, mod2)
            b_err = psub_m(padd_m(pmul_m(s, g, mod2), pmul_m(t, h, mod2), mod2), [1], mod2)
            q_b, r_b = pdivmod_monic_m(pmul_m(s, b_err, mod2), h, mod2)
            s = psub_m(s, r_b, mod2)
            t = psub_m(t, padd_m(pmul_m(t, b_err, mod2), pmul_m(q_b, g, mod2), mod2), mod2)
            mod = mod2
        return g, h, mod

    best_q = None
    best_facs = None
    for q in range(5, 300):
        if not is_prime_det(q):
            continue
        df = [(f[i] * i) % q for i in range(1, len(f))]
        while len(df) > 1 and df[-1] == 0:
            df.pop()
        if len(pgcd_q(f, df, q)) > 1:
            continue
        facs = factor_mod_q(f, q)
        if len(facs) == 1:
            return [f]
        if best_facs is None or len(facs) < len(best_facs):
            best_q = q
            best_facs = facs
            if len(facs) <= 4:
                break

    bound = 2 * (6 ** deg) * max(1, max(abs(c) for c in f))
    k_steps = 1
    while best_q ** (1 << k_steps) <= bound:
        k_steps += 1
    lifted = []
    rem_f = list(f)
    rem_mod_facs = list(best_facs)
    mod_val = best_q ** (1 << k_steps)
    while len(rem_mod_facs) > 1:
        g0 = rem_mod_facs.pop()
        h0 = [1]
        for u in rem_mod_facs:
            h0 = pmul_q(h0, u, best_q)
        g_l, h_l, mod_val = hensel_lift_pair(rem_f, g0, h0, best_q, k_steps)
        lifted.append(g_l)
        rem_f = h_l
    lifted.append(rem_f)

    def pmul_mod(a, b, m):
        r = [0] * (len(a) + len(b) - 1)
        for i, ca in enumerate(a):
            for j, cb in enumerate(b):
                r[i + j] = (r[i + j] + ca * cb) % m
        return r

    out = []
    cur = list(f)
    avail = list(range(len(lifted)))
    s_sz = 1
    half = mod_val >> 1
    while 2 * s_sz <= len(avail):
        found = False
        for comb in comb_indices(avail, s_sz):
            prod = [1]
            for idx in comb:
                prod = pmul_mod(prod, lifted[idx], mod_val)
            cand = [c - mod_val if c > half else c for c in prod]
            while len(cand) > 1 and cand[-1] == 0:
                cand.pop()
            q_div, rem_div = poly_divmod_z(cur, cand)
            if rem_div == [0]:
                out.append(cand)
                cur = q_div
                for idx in comb:
                    avail.remove(idx)
                found = True
                break
        if not found:
            s_sz += 1
    if len(cur) > 1:
        out.append(cur)
    return out



# ============================================================================
# NEW EXACT PRIMITIVES: Q_8, PAIRMAP w=6 BnB, LOCAL EISENSTEIN, X_0(p^2) CM
# ============================================================================


def grp_q8():
    """Cayley table of the quaternion group Q_8: 0:1, 1:-1, 2:i, 3:-i, 4:j, 5:-j, 6:k, 7:-k."""
    return [
        [0, 1, 2, 3, 4, 5, 6, 7],
        [1, 0, 3, 2, 5, 4, 7, 6],
        [2, 3, 1, 0, 6, 7, 5, 4],
        [3, 2, 0, 1, 7, 6, 4, 5],
        [4, 5, 7, 6, 1, 0, 2, 3],
        [5, 4, 6, 7, 0, 1, 3, 2],
        [6, 7, 4, 5, 3, 2, 1, 0],
        [7, 6, 5, 4, 2, 3, 0, 1],
    ]


def grp_direct_list(dims):
    t = grp_cyclic(dims[0])
    for d in dims[1:]:
        t = grp_direct(t, grp_cyclic(d))
    return t


def make_block_2bga(tbl, shifts, side):
    m = len(tbl)
    rows = [0] * m
    if side == "L":
        for x in range(m):
            r = 0
            for g in shifts:
                r ^= 1 << tbl[g][x]
            rows[x] = r
    else:
        for x in range(m):
            r = 0
            for h in shifts:
                r ^= 1 << tbl[x][h]
            rows[x] = r
    return rows


def build_2bga_css(tbl, gs, hs):
    m = len(tbl)
    a1 = make_block_2bga(tbl, gs, "L")
    a2 = make_block_2bga(tbl, hs, "R")
    a1t = gf2_transpose(a1, m)
    a2t = gf2_transpose(a2, m)
    hx = [a1[r] | (a2[r] << m) for r in range(m)]
    hz = [a2t[r] | (a1t[r] << m) for r in range(m)]
    return hx, hz


def joint_xz_check_profile_sizes(hx, hz):
    """Joint CSS (H_X, H_Z) check-overlap-pairing profile partition sizes on X-checks.
    In any abelian 2BGA / BB code, G acts regularly on X-checks preserving both H_X and H_Z,
    forcing a single uniform profile [m]. Any non-trivial partition excludes abelian 2BGA."""
    m = len(hx)
    profs = {}
    for i in range(m):
        zs = [j for j in range(len(hz)) if (hx[i] & hz[j])]
        ov = tuple(sorted((hx[i] & hz[j]).bit_count() for j in zs))
        p2 = tuple(sorted(sum(1 for z2 in zs if z2 != z1 and (hz[z1] & hz[z2])) for z1 in zs))
        sig = (ov, p2)
        profs[sig] = profs.get(sig, 0) + 1
    return sorted(profs.values())


def verify_abelian_hx_hz_isometry(tbl, hx, hz):
    """Verify exact entrywise CSS isometry H_X <-> H_Z via qubit map (b, x) -> (1 - b, -x)
    and check map r -> -r for an abelian group Cayley table tbl."""
    m = len(tbl)
    inv = [0] * m
    for x in range(m):
        for y in range(m):
            if tbl[x][y] == 0:
                inv[x] = y
                break
    for r in range(m):
        img = 0
        row = hx[r]
        while row:
            lb = row & -row
            q = lb.bit_length() - 1
            row ^= lb
            half, x = divmod(q, m)
            img |= 1 << ((1 - half) * m + inv[x])
        if img != hz[inv[r]]:
            return False
    return True


def central_z2_lift_exact(tbl_top, gs_top, hs_top, z_order, max_w):
    """Exact multi-stage central Z_2 binary lifting along z_order on both Z and X sides."""
    m_top = len(tbl_top)
    chain = [(tbl_top, [[x] for x in range(m_top)])]
    for z_orig in z_order:
        ptbl, pcos = chain[-1]
        mp = len(ptbl)
        z = -1
        for i, c in enumerate(pcos):
            if z_orig in c:
                z = i
                break
        if z == -1:
            raise RuntimeError("central involution not found in quotient")
        for x in range(mp):
            if ptbl[z][x] != ptbl[x][z]:
                raise RuntimeError("quotient generator is not central")
        if ptbl[z][z] != 0 or z == 0:
            raise RuntimeError("quotient generator is not order 2")
        seen = [-1] * mp
        pairs = []
        for x in range(mp):
            if seen[x] == -1:
                y = ptbl[x][z]
                cid = len(pairs)
                seen[x] = cid
                seen[y] = cid
                pairs.append((x, y))
        mq = len(pairs)
        qtbl = [[seen[ptbl[pairs[i][0]][pairs[j][0]]] for j in range(mq)] for i in range(mq)]
        qcos = [pcos[x] + pcos[y] for x, y in pairs]
        chain.append((qtbl, qcos))
    chain.reverse()

    def build_level(ltbl, lcos):
        ml = len(ltbl)
        gsl = tuple(next(i for i, c in enumerate(lcos) if g in c) for g in gs_top)
        hsl = tuple(next(i for i, c in enumerate(lcos) if h in c) for h in hs_top)
        hx, hz = build_2bga_css(ltbl, gsl, hsl)
        z_elts = [z for z in range(ml) if all(ltbl[z][x] == ltbl[x][z] for x in range(ml))]
        return hx, hz, z_elts, make_central_canon(ltbl, z_elts)

    results = {}
    for side in ("Z", "X"):
        ltbl0, lcos0 = chain[0]
        hx0, hz0, _, canon0 = build_level(ltbl0, lcos0)
        h0 = hx0 if side == "Z" else hz0
        ns0 = gf2_nullspace(h0, 2 * len(ltbl0))
        reps = {0}
        cur = 0
        for step in range(1, 1 << len(ns0)):
            cur ^= ns0[(step & -step).bit_length() - 1]
            if cur.bit_count() <= max_w:
                reps.add(canon0(cur))
        orbs = [len(reps)]
        prev_h = h0
        prev_cos = lcos0
        prev_m = len(ltbl0)
        hxl = hx0
        hzl = hz0
        for li in range(1, len(chain)):
            ltbl, lcos = chain[li]
            ml = len(ltbl)
            hxl, hzl, _, canonl = build_level(ltbl, lcos)
            hl = hxl if side == "Z" else hzl
            fibs = [[] for _ in range(prev_m)]
            for i, c in enumerate(lcos):
                j = next(jj for jj, pc in enumerate(prev_cos) if c[0] in pc)
                fibs[j].append(i)
            row0 = [fibs[j][0] for j in range(prev_m)]
            row1 = [fibs[j][1] for j in range(prev_m)]
            copy0 = row0 + [ml + x for x in row0]
            copy1 = row1 + [ml + x for x in row1]
            reps = binary_lift_step(reps, hl, prev_h, copy0, copy1, row0, row1, canonl, max_w)
            orbs.append(len(reps))
            prev_h = hl
            prev_cos = lcos
            prev_m = ml
        sb = gf2_build_basis(hzl if side == "Z" else hxl)
        nontriv = [v for v in reps if v != 0 and not gf2_in_span(v, sb)]
        results[side] = (orbs, len(nontriv))
    return results


def pairmap_bnb_w6_abelian(hx, hz, max_w):
    """Exact 2-orbit branch-and-bound for abelian w = 6 (col_wt = 3) 2BGA codes.
    Uses exact O(1) 2-column XOR pair_map at rem == 3 (with full collision fallback)
    and exact stabilizer-half pruning (m1, m2, m3) on all weight-6 Z-stabilizers.
    Because every column of hx has odd weight 3, every codeword in ker(hx) has even
    weight, so max_w even covers all weights <= max_w + 1."""
    m = len(hx)
    n = 2 * m
    cols_x = gf2_transpose(hx, n)
    cols_z = gf2_transpose(hz, n)
    if not all(c.bit_count() == 3 for c in cols_x):
        raise RuntimeError("expected col_wt == 3 for w = 6 code")
    if not all(r.bit_count() == 6 for r in hz):
        raise RuntimeError("expected row_wt == 6 for stabilizer-half pruning")
    if max_w & 1:
        max_w -= 1
    stab = gf2_build_basis(hz)
    in_span = gf2_in_span
    b2r = {1 << r: hx[r] for r in range(m)}
    b2x = {1 << c: cols_x[c] for c in range(n)}
    b2z = {1 << c: cols_z[c] for c in range(n)}
    b2hz = {1 << r: hz[r] for r in range(len(hz))}
    pm = {}
    pm_multi = {}
    for c1 in range(n):
        s1 = cols_x[c1]
        b1 = 1 << c1
        for c2 in range(c1 + 1, n):
            s = s1 ^ cols_x[c2]
            mk = b1 | (1 << c2)
            if s in pm_multi:
                pm_multi[s].append(mk)
            elif s in pm:
                pm_multi[s] = [pm.pop(s), mk]
            else:
                pm[s] = mk
    pm_get = pm.get
    pmm_get = pm_multi.get
    has_multi = bool(pm_multi)
    nodes = [0]
    found = [0]

    def dfs(syn, rem, word, forbid, m1, m2, m3):
        nodes[0] += 1
        best_av = 0
        best_l = 99
        nf = ~forbid
        t = syn
        while t:
            lb = t & -t
            t ^= lb
            av = b2r[lb] & nf
            lo = av.bit_count()
            if lo == 0:
                return False
            if lo < best_l:
                best_l = lo
                best_av = av
                if lo == 1:
                    break
        fm = forbid
        av = best_av
        if rem == 3:
            while av:
                lb = av & -av
                av ^= lb
                fm |= lb
                if b2z[lb] & m3:
                    continue
                nsyn = syn ^ b2x[lb]
                if nsyn == 0:
                    if not in_span(word | lb, stab):
                        found[0] = word | lb
                        return True
                    continue
                if nsyn.bit_count() <= 6:
                    mk = pm_get(nsyn)
                    if mk is not None:
                        if not (mk & fm) and not in_span(word | lb | mk, stab):
                            found[0] = word | lb | mk
                            return True
                    elif has_multi:
                        lst = pmm_get(nsyn)
                        if lst:
                            for mk in lst:
                                if not (mk & fm) and not in_span(word | lb | mk, stab):
                                    found[0] = word | lb | mk
                                    return True
            return False
        rem1 = rem - 1
        lim = 3 * rem1
        while av:
            lb = av & -av
            av ^= lb
            fm |= lb
            zc = b2z[lb]
            if zc & m3:
                continue
            nsyn = syn ^ b2x[lb]
            if nsyn == 0:
                if not in_span(word | lb, stab):
                    found[0] = word | lb
                    return True
                continue
            if nsyn.bit_count() <= lim:
                new3 = zc & m2
                nfm = fm
                if new3:
                    t3 = new3
                    while t3:
                        l3 = t3 & -t3
                        t3 ^= l3
                        nfm |= b2hz[l3]
                if dfs(nsyn, rem1, word | lb, nfm, m1 | zc, m2 | (zc & m1), m3 | new3):
                    return True
        return False

    # Orbit 1: rep = 0 (covers every codeword with >= 1 qubit in Block 0 via G-transitivity)
    if dfs(cols_x[0], max_w - 1, 1, 1, cols_z[0], 0, 0):
        return False, found[0], nodes[0], len(pm_multi)
    # Orbit 2: rep = m with all of Block 0 forbidden (covers pure Block-1 codewords)
    b0 = (1 << m) - 1
    if dfs(cols_x[m], max_w - 1, 1 << m, b0 | (1 << m), cols_z[m], 0, 0):
        return False, found[0], nodes[0], len(pm_multi)
    return True, 0, nodes[0], len(pm_multi)


def find_f3_eigenblocks(ms, dm, ells):
    """Find all simultaneous F_3-rational Hecke eigenblocks on the prime tuple ells."""
    def rec(idx, basis, vals):
        if idx == len(ells):
            return [(list(vals), len(basis))]
        ell = ells[idx]
        m_ell = ms[ell]
        k = len(basis)
        out = []
        for a in range(3):
            rows = [
                [sum(((m_ell[i][j] - (a if i == j else 0)) * v[j]) for j in range(dm)) % 3 for v in basis]
                for i in range(dm)
            ]
            co = nullspace_mod_q(rows, k, 3)
            if co:
                nb = [[sum(c[t] * basis[t][j] for t in range(k)) % 3 for j in range(dm)] for c in co]
                out.extend(rec(idx + 1, nb, vals + (a,)))
        return out

    idb = [[1 if i == j else 0 for j in range(dm)] for i in range(dm)]
    return rec(0, idb, ())


def common_ker_dim_mod_q(mats, dm, q):
    """Dimension of the common kernel over F_q of a list of dm x dm matrices."""
    basis = [[1 if i == j else 0 for j in range(dm)] for i in range(dm)]
    for mat in mats:
        k = len(basis)
        if k == 0:
            return 0
        rows = [[sum(mat[i][j] * v[j] for j in range(dm)) % q for v in basis] for i in range(dm)]
        co = nullspace_mod_q(rows, k, q)
        basis = [[sum(c[t] * basis[t][j] for t in range(k)) % q for j in range(dm)] for c in co]
    return len(basis)


def analyze_eisenstein_local_ring(p, q):
    """Exact local Eisenstein ring invariants (v_q(m), loc_rk, soc, dim(T/q), modq_cotang)
    on W^-(X_0(p); F_q)."""
    mp = (p - 1) // exact_gcd(p - 1, 12)
    vqm = vq_int(mp, q)
    _, dm, hfn = build_manin_minus_mod_qe(p, q, 1)
    gens = []
    for ell in (2, 3, 5, 7, 11):
        if ell == p:
            continue
        m_ell = hfn(ell)
        gens.append([[(m_ell[i][j] - ((ell + 1) if i == j else 0)) % q for j in range(dm)] for i in range(dm)])
    soc = dm - rank_mod_q([row for g in gens for row in g], dm, q)

    def mat_mul_q(a_m, b_m):
        sz = len(a_m)
        return [[sum(a_m[i][t] * b_m[t][j] for t in range(sz)) % q for j in range(sz)] for i in range(sz)]

    def mat_pow_q(a_m, exp):
        sz = len(a_m)
        r_m = [[1 if i == j else 0 for j in range(sz)] for i in range(sz)]
        p_m = a_m
        while exp:
            if exp & 1:
                r_m = mat_mul_q(r_m, p_m)
            p_m = mat_mul_q(p_m, p_m)
            exp >>= 1
        return r_m

    def restrict_basis_inv(cur_bas):
        k = len(cur_bas)
        m_sub = [[cur_bas[j][i] for j in range(k)] for i in range(dm)]
        piv_r = []
        aug = [m_sub[i][:] + [i] for i in range(dm)]
        rk = 0
        for c in range(k):
            pr = next(r for r in range(rk, dm) if aug[r][c] % q != 0)
            aug[rk], aug[pr] = aug[pr], aug[rk]
            piv_r.append(aug[rk][k])
            iv = inv_mod_prime(aug[rk][c], q)
            aug[rk] = [(x * iv) % q if j < k else x for j, x in enumerate(aug[rk])]
            for r in range(rk + 1, dm):
                fac = aug[r][c]
                if fac:
                    for j in range(c, k):
                        aug[r][j] = (aug[r][j] - fac * aug[rk][j]) % q
            rk += 1
        sub = [m_sub[r][:] + [1 if i == j else 0 for j in range(k)] for i, r in enumerate(piv_r)]
        for c in range(k):
            pr = next(r for r in range(c, k) if sub[r][c] % q != 0)
            sub[c], sub[pr] = sub[pr], sub[c]
            iv = inv_mod_prime(sub[c][c], q)
            sub[c] = [(x * iv) % q for x in sub[c]]
            for r in range(k):
                if r != c and sub[r][c]:
                    fac = sub[r][c]
                    sub[r] = [(sub[r][j] - fac * sub[c][j]) % q for j in range(2 * k)]
        return m_sub, piv_r, [row[k:] for row in sub]

    cur = [[1 if i == j else 0 for j in range(dm)] for i in range(dm)]
    for g in gens[:4]:
        k = len(cur)
        if k == 0:
            break
        if k == dm:
            gp = mat_pow_q(g, 16)
            cur = nullspace_mod_q(gp, dm, q)
        else:
            m_sub, piv_r, sub_inv = restrict_basis_inv(cur)
            gm = [[sum(g[r][t] * m_sub[t][j] for t in range(dm)) % q for j in range(k)] for r in piv_r]
            g_res = [[sum(sub_inv[i][t] * gm[t][j] for t in range(k)) % q for j in range(k)] for i in range(k)]
            gp = mat_pow_q(g_res, k)
            co = nullspace_mod_q(gp, k, q)
            cur = [[sum(cv[t] * cur[t][j] for t in range(k)) % q for j in range(dm)] for cv in co]

    loc_rk = len(cur)
    if loc_rk == 1:
        return {"p": p, "v_q_m": vqm, "loc_rk": 1, "soc": soc, "dim_T_mod_q": 1, "modq_cotang": 0}
    m_sub, piv_r, sub_inv = restrict_basis_inv(cur)
    nils = []
    for ell in (2, 3, 5, 7, 11, 13, 17, 19):
        if ell == p:
            continue
        m_ell = hfn(ell)
        g = [[(m_ell[i][j] - ((ell + 1) if i == j else 0)) % q for j in range(dm)] for i in range(dm)]
        gm = [[sum(g[r][t] * m_sub[t][j] for t in range(dm)) % q for j in range(loc_rk)] for r in piv_r]
        gr = [[sum(sub_inv[i][t] * gm[t][j] for t in range(loc_rk)) % q for j in range(loc_rk)] for i in range(loc_rk)]
        nils.append(gr)

    def flat(a_m):
        return [a_m[i][j] for i in range(loc_rk) for j in range(loc_rk)]

    ideal = list(nils)
    while True:
        old_rk = rank_mod_q([flat(a_m) for a_m in ideal], loc_rk * loc_rk, q)
        new_mats = [mat_mul_q(a_m, b_m) for a_m in ideal for b_m in nils]
        cand = ideal + new_mats
        if rank_mod_q([flat(a_m) for a_m in cand], loc_rk * loc_rk, q) == old_rk:
            break
        ideal = cand
    basis_i = []
    for a_m in ideal:
        fl = flat(a_m)
        if rank_mod_q([flat(b_m) for b_m in basis_i] + [fl], loc_rk * loc_rk, q) > len(basis_i):
            basis_i.append(a_m)
    prods = [mat_mul_q(a_m, b_m) for a_m in basis_i for b_m in basis_i]
    dim_i = len(basis_i)
    dim_i2 = rank_mod_q([flat(a_m) for a_m in prods], loc_rk * loc_rk, q) if prods else 0
    return {
        "p": p,
        "v_q_m": vqm,
        "loc_rk": loc_rk,
        "soc": soc,
        "dim_T_mod_q": dim_i + 1,
        "modq_cotang": dim_i - dim_i2,
    }


def build_manin_prime_sq_mod_q(p_lvl, q):
    """Exact sparse Manin-symbol builder for H_1^-(X_0(p_lvl^2); F_q)."""
    n_lvl = p_lvl * p_lvl
    n_p1 = n_lvl + p_lvl
    inv_n = [0] * n_lvl
    for c in range(1, n_lvl):
        if c % p_lvl != 0:
            inv_n[c] = pow(c, -1, n_lvl)

    def canon(c, d):
        c %= n_lvl
        d %= n_lvl
        if c % p_lvl != 0:
            return (d * inv_n[c]) % n_lvl
        return n_lvl + (((c * inv_n[d]) % n_lvl) // p_lvl)

    cd = [(1, d) for d in range(n_lvl)] + [(p_lvl * c, 1) for c in range(p_lvl)]
    parent = list(range(n_p1))
    sgn = [1] * n_p1
    zero = [False] * n_p1

    def find(x):
        s = 1
        while parent[x] != x:
            s *= sgn[x]
            x = parent[x]
        return x, s

    def union_rel(x, y, rel):
        rx, sx = find(x)
        ry, sy = find(y)
        if rx == ry:
            if sx != rel * sy:
                zero[rx] = True
            return
        if zero[rx] or zero[ry]:
            zero[rx] = True
            zero[ry] = True
        parent[rx] = ry
        sgn[rx] = rel * sx * sy

    for x in range(n_p1):
        c, d = cd[x]
        union_rel(x, canon(d, -c), -1)
        union_rel(x, canon(-c, d), -1)

    rep_id = {}
    reps = []
    for x in range(n_p1):
        rx, _ = find(x)
        if zero[rx]:
            continue
        if rx not in rep_id:
            rep_id[rx] = len(reps)
            reps.append(rx)
    nvars = len(reps)
    xmap = [None] * n_p1
    for x in range(n_p1):
        rx, sx = find(x)
        if not zero[rx]:
            xmap[x] = (rep_id[rx], sx)

    rel_rows = []
    seen_u = set()
    for x in range(n_p1):
        if x in seen_u:
            continue
        c1, d1 = cd[x]
        y = canon(d1, -c1 - d1)
        c2, d2 = cd[y]
        z = canon(d2, -c2 - d2)
        seen_u.add(x)
        seen_u.add(y)
        seen_u.add(z)
        row = {}
        for t in (x, y, z):
            xm = xmap[t]
            if xm is not None:
                v, s = xm
                row[v] = (row.get(v, 0) + s) % q
        row = {v: val for v, val in row.items() if val != 0}
        if row:
            rel_rows.append(row)

    piv_row = {}
    for row in rel_rows:
        while row:
            c = min(row.keys())
            if c in piv_row:
                fac = row[c]
                pr = piv_row[c]
                for k2, v2 in pr.items():
                    nv = (row.get(k2, 0) - fac * v2) % q
                    if nv:
                        row[k2] = nv
                    elif k2 in row:
                        del row[k2]
            else:
                iv = inv_mod_prime(row[c], q)
                piv_row[c] = {k2: (v2 * iv) % q for k2, v2 in row.items()}
                break

    for c in sorted(piv_row.keys(), reverse=True):
        pr = piv_row[c]
        new_pr = {c: 1}
        for k2, v2 in pr.items():
            if k2 == c:
                continue
            if k2 in piv_row:
                for k3, v3 in piv_row[k2].items():
                    if k3 == k2:
                        continue
                    nv = (new_pr.get(k3, 0) - v2 * v3) % q
                    if nv:
                        new_pr[k3] = nv
                    elif k3 in new_pr:
                        del new_pr[k3]
            else:
                nv = (new_pr.get(k2, 0) + v2) % q
                if nv:
                    new_pr[k2] = nv
                elif k2 in new_pr:
                    del new_pr[k2]
        piv_row[c] = new_pr

    free_vars = [v for v in range(nvars) if v not in piv_row]
    f_idx = {v: i for i, v in enumerate(free_vars)}
    dim = len(free_vars)
    var_to_free = [None] * nvars
    for v in range(nvars):
        if v in f_idx:
            var_to_free[v] = {f_idx[v]: 1}
        else:
            var_to_free[v] = {f_idx[k2]: (-val) % q for k2, val in piv_row[v].items() if k2 != v}
    free_to_x = [reps[v] for v in free_vars]

    def build_hecke(ell):
        hm = get_hm(ell)
        mat = [[0] * dim for _ in range(dim)]
        for col, x in enumerate(free_to_x):
            c, d = cd[x]
            for ma, mb, mc, md in hm:
                nc = (ma * c + mc * d) % n_lvl
                nd = (mb * c + md * d) % n_lvl
                if nc % p_lvl == 0 and nd % p_lvl == 0:
                    continue
                xm = xmap[canon(nc, nd)]
                if xm is not None:
                    v, s = xm
                    for row_i, val in var_to_free[v].items():
                        mat[row_i][col] = (mat[row_i][col] + s * val) % q
        return mat

    return dim, build_hecke


def eval_odd_poly_mat_mod_q(mat, coeffs, q):
    """Evaluate monic odd-degree polynomial (deg 5 or 7 with even-power coeffs == 0) on mat mod q."""
    n = len(mat)

    def mm(a_m, b_m):
        bt = [[b_m[r][c] for r in range(n)] for c in range(n)]
        res = [[0] * n for _ in range(n)]
        for i in range(n):
            ai = a_m[i]
            ri = res[i]
            for j in range(n):
                bj = bt[j]
                s = 0
                for k in range(n):
                    if ai[k] and bj[k]:
                        s += ai[k] * bj[k]
                ri[j] = s % q
        return res

    m2 = mm(mat, mat)
    m3 = mm(m2, mat)
    m5 = mm(m3, m2)
    if len(coeffs) == 6:
        return [
            [(m5[i][j] + coeffs[3] * m3[i][j] + coeffs[1] * mat[i][j] + (coeffs[0] if i == j else 0)) % q for j in range(n)]
            for i in range(n)
        ]
    if len(coeffs) == 8:
        m7 = mm(m5, m2)
        return [
            [
                (m7[i][j] + coeffs[5] * m5[i][j] + coeffs[3] * m3[i][j] + coeffs[1] * mat[i][j] + (coeffs[0] if i == j else 0)) % q
                for j in range(n)
            ]
            for i in range(n)
        ]
    raise RuntimeError("unsupported degree in eval_odd_poly_mat_mod_q")


def poly_mul_z(a, b):
    res = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                res[i + j] += x * y
    while len(res) > 1 and res[-1] == 0:
        res.pop()
    return res


def verify_dickson_cm_identity(f_coeffs, expected_const_c):
    """Exact polynomial verification that u^l * f(u + 2/u) == u^{2l} + c * u^l + 2^l in Z[u]."""
    deg_l = len(f_coeffs) - 1
    # Expand sum_{k=0}^l f[k] * (u^2 + 2)^k * u^{l - k}
    acc = [0] * (2 * deg_l + 1)
    p_u2_2 = [1]
    for k in range(deg_l + 1):
        ck = f_coeffs[k]
        if ck:
            sh = deg_l - k
            for idx, val in enumerate(p_u2_2):
                acc[sh + idx] += ck * val
        p_u2_2 = poly_mul_z(p_u2_2, [2, 0, 1])
    target = [0] * (2 * deg_l + 1)
    target[0] = 1 << deg_l
    target[deg_l] = expected_const_c
    target[2 * deg_l] = 1
    return acc == target, acc


def classify_quartic_galois(f):
    """Exact Ferrari cubic resolvent classification of an irreducible monic quartic over Q."""
    d, c, b, a, lead = f
    if lead != 1:
        raise RuntimeError("quartic must be monic")
    disc = poly_disc_bareiss(f)
    is_sq = disc > 0 and isqrt_exact(disc) ** 2 == disc
    rc0 = -(a * a * d - 4 * b * d + c * c)
    rc1 = a * c - 4 * d
    rc2 = -b
    res_poly = [rc0, rc1, rc2, 1]
    roots = []
    if rc0 == 0:
        roots.append(0)
        dd = rc2 * rc2 - 4 * rc1
        if dd >= 0 and isqrt_exact(dd) ** 2 == dd:
            sd = isqrt_exact(dd)
            for num in (-rc2 + sd, -rc2 - sd):
                if num % 2 == 0 and (num // 2) not in roots:
                    roots.append(num // 2)
    else:
        for y in range(-500, 501):
            if y * y * y + rc2 * y * y + rc1 * y + rc0 == 0:
                roots.append(y)
    roots.sort()
    s1 = None
    s2 = None
    sq1 = None
    sq2 = None
    if len(roots) == 3 and is_sq:
        gal = "V_4"
    elif len(roots) == 0:
        gal = "A_4" if is_sq else "S_4"
    elif len(roots) == 1:
        y0 = roots[0]
        s1 = a * a - 4 * b + 4 * y0
        s2 = y0 * y0 - 4 * d
        sq1 = (s1 * disc > 0 and isqrt_exact(s1 * disc) ** 2 == s1 * disc) if s1 != 0 else None
        sq2 = (s2 * disc > 0 and isqrt_exact(s2 * disc) ** 2 == s2 * disc) if s2 != 0 else None
        gal = "C_4" if ((s1 != 0 and sq1) or (s1 == 0 and s2 != 0 and sq2)) else "D_4"
    else:
        raise RuntimeError("unexpected resolvent root count")
    return {
        "galois_group": gal,
        "disc": disc,
        "disc_is_square": is_sq,
        "cubic_resolvent": res_poly,
        "rational_resolvent_roots": roots,
        "s1": s1,
        "s2": s2,
        "s1_times_disc_square": sq1,
        "s2_times_disc_square": sq2,
    }


def sqfree_part_z_exact(poly):
    if len(poly) <= 2:
        return poly
    f = [c % BIGP for c in poly]
    df = [(f[i] * i) % BIGP for i in range(1, len(f))]
    a_g, b_g = f[:], df[:]
    while not (len(b_g) == 1 and b_g[0] == 0):
        while len(a_g) > 1 and a_g[-1] == 0:
            a_g.pop()
        db = len(b_g) - 1
        inv_l = pow(b_g[-1], BIGP - 2, BIGP)
        while len(a_g) - 1 >= db and not (len(a_g) == 1 and a_g[0] == 0):
            fc = (a_g[-1] * inv_l) % BIGP
            sh = len(a_g) - 1 - db
            for i in range(db + 1):
                a_g[sh + i] = (a_g[sh + i] - fc * b_g[i]) % BIGP
            while len(a_g) > 1 and a_g[-1] == 0:
                a_g.pop()
        a_g, b_g = b_g, a_g
    if len(a_g) == 1:
        return poly
    inv_l = pow(a_g[-1], BIGP - 2, BIGP)
    half_b = BIGP >> 1
    g_z = [((c * inv_l) % BIGP) - BIGP if ((c * inv_l) % BIGP) > half_b else ((c * inv_l) % BIGP) for c in a_g]
    q_z, r_z = poly_divmod_z(poly, g_z)
    if r_z != [0]:
        raise RuntimeError("squarefree extraction failed")
    return q_z


# ============================================================================
# MASTER VERIFICATION SUITE (10 CHECKS + 10 ADVERSARIAL TRAPS)
# ============================================================================


def run_all():
    checks = {}
    traps = {}
    gpu_handoff = {}

    # ------------------------------------------------------------------------
    # C01: NON-ABELIAN BPT = 36 BREAKTHROUGH: Q_8 x Z_4 x Z_4 [[256, 36, 16]]
    # ------------------------------------------------------------------------
    t_q8_4_4 = grp_direct(grp_direct(grp_q8(), grp_cyclic(4)), grp_cyclic(4))
    gs_c1 = (0, 59, 85, 98)
    hs_c1 = (0, 48, 71, 115)
    hx_c1, hz_c1 = build_2bga_css(t_q8_4_4, gs_c1, hs_c1)
    rkx_c1 = gf2_rank(hx_c1)
    rkz_c1 = gf2_rank(hz_c1)
    k_c1 = 256 - rkx_c1 - rkz_c1
    orth_c1 = css_orthogonal(hx_c1, hz_c1)
    conn_c1 = is_connected_tanner(hx_c1, 256) and is_connected_tanner(hz_c1, 256)
    gx_c1, _ = exact_girth_and_cycle(hx_c1, 256)
    gz_c1, _ = exact_girth_and_cycle(hz_c1, 256)
    rw_c1 = sorted(set(r.bit_count() for r in hx_c1))
    cw_c1 = sorted(set(c.bit_count() for c in gf2_transpose(hx_c1, 256)))
    z_c1 = [z for z in range(128) if all(t_q8_4_4[z][x] == t_q8_4_4[x][z] for x in range(128))]
    sym_c1 = verify_central_symmetry(t_q8_4_4, z_c1, hx_c1, hz_c1)
    single_hx_prof_c1 = tanner_check_and_qubit_invariants(hx_c1, 256)["row_tri_orbit_sizes"]
    single_hz_prof_c1 = tanner_check_and_qubit_invariants(hz_c1, 256)["row_tri_orbit_sizes"]
    joint_xz_prof_c1 = joint_xz_check_profile_sizes(hx_c1, hz_c1)
    lift_c1 = central_z2_lift_exact(t_q8_4_4, gs_c1, hs_c1, [2, 1, 8, 4, 16], 15)
    orbs_z_c1, ns_z_c1 = lift_c1["Z"]
    orbs_x_c1, ns_x_c1 = lift_c1["X"]
    vz_c1 = 0x4242000000000000000000000909000000000000000000004040080808080404
    vx_c1 = 0x800008220000000014000040000000141000004200000000820000200040000
    vz_ok_c1 = is_valid_logical(vz_c1, hx_c1, gf2_build_basis(hz_c1)) and vz_c1.bit_count() == 16
    vx_ok_c1 = is_valid_logical(vx_c1, hz_c1, gf2_build_basis(hx_c1)) and vx_c1.bit_count() == 16
    bpt_c1 = Fraction(k_c1 * 16 * 16, 256)
    c01_ok = (
        k_c1 == 36 and rkx_c1 == 110 and rkz_c1 == 110 and orth_c1 and conn_c1
        and gx_c1 == 6 and gz_c1 == 6 and rw_c1 == [8] and cw_c1 == [4]
        and len(z_c1) == 32 and sym_c1 and joint_xz_prof_c1 == [64, 64]
        and ns_z_c1 == 0 and ns_x_c1 == 0 and vz_ok_c1 and vx_ok_c1
        and bpt_c1 == Fraction(36, 1)
    )
    checks["C01_nonabelian_bpt36_q8xz4xz4_256_36_16_exact"] = {
        "pass": c01_ok,
        "group": "Q_8 x Z_4 x Z_4 (left-right 2BGA)",
        "params": [256, k_c1, 16],
        "ranks": [rkx_c1, rkz_c1],
        "girth_X_Z": [gx_c1, gz_c1],
        "row_weights": rw_c1,
        "col_weights": cw_c1,
        "central_symmetry_order": len(z_c1),
        "single_side_check_tri_profiles_X_Z": [single_hx_prof_c1, single_hz_prof_c1],
        "joint_xz_check_profile_sizes": joint_xz_prof_c1,
        "excludes_abelian_2bga": len(joint_xz_prof_c1) > 1,
        "z_lift_orbit_counts": orbs_z_c1,
        "x_lift_orbit_counts": orbs_x_c1,
        "wt_le_15_nontriv_Z_X": [ns_z_c1, ns_x_c1],
        "exact_dX_dZ": [16, 16],
        "bpt_exact": f"{bpt_c1.numerator}/{bpt_c1.denominator}",
    }
    gpu_handoff["Q8xZ4xZ4_256_36_16"] = {
        "distance_status": "exact_certified",
        "params": [256, 36, 16],
        "w": 8,
        "g": 6,
        "gs": list(gs_c1),
        "hs": list(hs_c1),
        "hx_rows": row_supports(hx_c1),
        "hz_rows": row_supports(hz_c1),
        "z_logical_wt16": vec_support(vz_c1),
        "x_logical_wt16": vec_support(vx_c1),
    }

    # ------------------------------------------------------------------------
    # C02: CYCLOTOMIC w = 6 FRONTIER: Z_85 x Z_2 (= Z_170) [[340, 16, 18]]
    # ------------------------------------------------------------------------
    t_85_2 = grp_direct(grp_cyclic(85), grp_cyclic(2))
    gs_c2 = (0, 42, 51)
    hs_c2 = (0, 139, 140)
    hx_c2, hz_c2 = build_2bga_css(t_85_2, gs_c2, hs_c2)
    rkx_c2 = gf2_rank(hx_c2)
    rkz_c2 = gf2_rank(hz_c2)
    k_c2 = 340 - rkx_c2 - rkz_c2
    orth_c2 = css_orthogonal(hx_c2, hz_c2)
    conn_c2 = is_connected_tanner(hx_c2, 340)
    gx_c2, _ = exact_girth_and_cycle(hx_c2, 340)
    rw_c2 = sorted(set(r.bit_count() for r in hx_c2))
    cw_c2 = sorted(set(c.bit_count() for c in gf2_transpose(hx_c2, 340)))
    iso_c2 = verify_abelian_hx_hz_isometry(t_85_2, hx_c2, hz_c2)
    ok_c2, _, nodes_c2, mult_c2 = pairmap_bnb_w6_abelian(hx_c2, hz_c2, 16)
    vz_c2 = 0x800000060000000800000180080002000190000002000201000000000A010000000000000000020000000
    vx_c2 = 0x1028000000001020000000000800000000000000000008000000240000008800000064000800020024
    vz_ok_c2 = is_valid_logical(vz_c2, hx_c2, gf2_build_basis(hz_c2)) and vz_c2.bit_count() == 18
    vx_ok_c2 = is_valid_logical(vx_c2, hz_c2, gf2_build_basis(hx_c2)) and vx_c2.bit_count() == 18
    bpt_c2 = Fraction(k_c2 * 18 * 18, 340)
    c02_ok = (
        k_c2 == 16 and rkx_c2 == 162 and rkz_c2 == 162 and orth_c2 and conn_c2
        and gx_c2 == 6 and rw_c2 == [6] and cw_c2 == [3] and iso_c2 and ok_c2
        and vz_ok_c2 and vx_ok_c2 and bpt_c2 == Fraction(1296, 85)
        and bpt_c2 > Fraction(27, 2)
    )
    checks["C02_cyclotomic_w6_z85xz2_340_16_18_exact"] = {
        "pass": c02_ok,
        "group": "Z_85 x Z_2 (= Z_170 cyclic)",
        "params": [340, k_c2, 18],
        "ranks": [rkx_c2, rkz_c2],
        "girth": gx_c2,
        "row_weights": rw_c2,
        "col_weights": cw_c2,
        "hx_hz_isometry": iso_c2,
        "exact_bnb_no_wt_le_16": ok_c2,
        "exact_bnb_nodes": nodes_c2,
        "pairmap_collisions": mult_c2,
        "exact_dX_dZ": [18, 18],
        "bpt_exact": f"{bpt_c2.numerator}/{bpt_c2.denominator}",
        "beats_288_12_18_bpt_27_over_2": bpt_c2 > Fraction(27, 2),
    }
    gpu_handoff["Z85xZ2_340_16_18_w6"] = {
        "distance_status": "exact_certified",
        "params": [340, 16, 18],
        "w": 6,
        "g": 6,
        "gs": list(gs_c2),
        "hs": list(hs_c2),
        "hx_rows": row_supports(hx_c2),
        "hz_rows": row_supports(hz_c2),
        "z_logical_wt18": vec_support(vz_c2),
        "x_logical_wt18": vec_support(vx_c2),
    }

    # ------------------------------------------------------------------------
    # C03: MERSENNE PRIME w = 6 FRONTIER: Z_127 [[254, 14, 16]] (127 = 2^7 - 1)
    # ------------------------------------------------------------------------
    t_127 = grp_cyclic(127)
    gs_c3 = (0, 47, 55)
    hs_c3 = (0, 22, 37)
    hx_c3, hz_c3 = build_2bga_css(t_127, gs_c3, hs_c3)
    rkx_c3 = gf2_rank(hx_c3)
    rkz_c3 = gf2_rank(hz_c3)
    k_c3 = 254 - rkx_c3 - rkz_c3
    orth_c3 = css_orthogonal(hx_c3, hz_c3)
    conn_c3 = is_connected_tanner(hx_c3, 254)
    gx_c3, _ = exact_girth_and_cycle(hx_c3, 254)
    rw_c3 = sorted(set(r.bit_count() for r in hx_c3))
    cw_c3 = sorted(set(c.bit_count() for c in gf2_transpose(hx_c3, 254)))
    iso_c3 = verify_abelian_hx_hz_isometry(t_127, hx_c3, hz_c3)
    ok_c3, _, nodes_c3, mult_c3 = pairmap_bnb_w6_abelian(hx_c3, hz_c3, 14)
    vz_c3 = 0x803002004400800000000400001000210000002000100000000040202000000
    vx_c3 = 0x40020001000000808000021200010000000000000000240048800020020000
    vz_ok_c3 = is_valid_logical(vz_c3, hx_c3, gf2_build_basis(hz_c3)) and vz_c3.bit_count() == 16
    vx_ok_c3 = is_valid_logical(vx_c3, hz_c3, gf2_build_basis(hx_c3)) and vx_c3.bit_count() == 16
    bpt_c3 = Fraction(k_c3 * 16 * 16, 254)
    c03_ok = (
        k_c3 == 14 and rkx_c3 == 120 and rkz_c3 == 120 and orth_c3 and conn_c3
        and gx_c3 == 6 and rw_c3 == [6] and cw_c3 == [3] and iso_c3 and ok_c3
        and vz_ok_c3 and vx_ok_c3 and bpt_c3 == Fraction(1792, 127)
        and bpt_c3 > Fraction(27, 2)
    )
    checks["C03_mersenne_w6_z127_254_14_16_exact"] = {
        "pass": c03_ok,
        "group": "Z_127 (Mersenne prime 2^7 - 1 cyclic GB)",
        "params": [254, k_c3, 16],
        "ranks": [rkx_c3, rkz_c3],
        "girth": gx_c3,
        "row_weights": rw_c3,
        "col_weights": cw_c3,
        "hx_hz_isometry": iso_c3,
        "exact_bnb_no_wt_le_14": ok_c3,
        "exact_bnb_nodes": nodes_c3,
        "pairmap_collisions": mult_c3,
        "exact_dX_dZ": [16, 16],
        "bpt_exact": f"{bpt_c3.numerator}/{bpt_c3.denominator}",
        "beats_288_12_18_bpt_27_over_2": bpt_c3 > Fraction(27, 2),
    }
    gpu_handoff["Z127_254_14_16_w6"] = {
        "distance_status": "exact_certified",
        "params": [254, 14, 16],
        "w": 6,
        "g": 6,
        "gs": list(gs_c3),
        "hs": list(hs_c3),
        "hx_rows": row_supports(hx_c3),
        "hz_rows": row_supports(hz_c3),
        "z_logical_wt16": vec_support(vz_c3),
        "x_logical_wt16": vec_support(vx_c3),
    }

    # ------------------------------------------------------------------------
    # C04: VERIFIED FRONTIER GPU HANDOFF CODES (EXPLICIT UPPER-BOUND STATUS)
    # ------------------------------------------------------------------------
    ho_specs = [
        (
            "Z16xZ12_384_12_w6",
            grp_direct_list((16, 12)),
            (0, 44, 73),
            (0, 145, 182),
            6,
            6,
            12,
            0x501400000080200800012000000001004000010A0000000010000000000000480009000004080000200005000,
            0x10212000106000010200000000010006004000604204000280000001142004008223000000000000000000409000020,
        ),
        (
            "D6xZ16_384_12_w6_girth8",
            grp_direct(grp_dihedral(6), grp_cyclic(16)),
            (0, 102, 114),
            (0, 97, 163),
            6,
            8,
            12,
            0x8000000020008002002000010000000000010000800400501415100000000004046000000004014110491110000,
            0x130013A000081020000088000CA00484000400010000400000100000280004000000002400018080900008034000,
        ),
        (
            "Z32xZ4xZ2_512_32_w8",
            grp_direct_list((32, 4, 2)),
            (0, 21, 105, 123),
            (0, 78, 241, 252),
            8,
            6,
            32,
            0x8008100000100310000000000080000080081000001003100000000000800000600019004000001000000000001000006000190040000010000000000010,
            0x840020080000000000800C00204A0080840020080000000000800C00204A0080000100000000000000000400480000000001000000000000000004004800000,
        ),
        (
            "Z40xZ4_320_24_w8",
            grp_direct_list((40, 4)),
            (0, 115, 135, 141),
            (0, 101, 125, 147),
            8,
            6,
            24,
            0x80000A0080A002080000400005001050040100008000080000020000200040000100000400004,
            0x200024000000000000000000020E0800C002080004100000000030000000060001080084000090,
        ),
        (
            "D4xZ6xZ4_384_26_w8",
            grp_direct(grp_direct(grp_dihedral(4), grp_cyclic(6)), grp_cyclic(4)),
            (0, 32, 49, 79),
            (0, 86, 119, 125),
            8,
            6,
            26,
            0x100000004400000001000000880000000020082000800000000080000400000004000200804000000140000041400200,
            0x80800002820000008000000802800020001440402080000000880400020026008000000400000000000400000000,
        ),
    ]
    ho_summary = {}
    c04_ok = True
    hx_512 = None
    hz_512 = None
    for name, tbl, gs, hs, exp_w, exp_g, exp_k, vz_w, vx_w in ho_specs:
        m_h = len(tbl)
        n_h = 2 * m_h
        hx_h, hz_h = build_2bga_css(tbl, gs, hs)
        if name == "Z32xZ4xZ2_512_32_w8":
            hx_512, hz_512 = hx_h, hz_h
        rkx_h = gf2_rank(hx_h)
        rkz_h = gf2_rank(hz_h)
        k_h = n_h - rkx_h - rkz_h
        orth_h = css_orthogonal(hx_h, hz_h)
        conn_h = is_connected_tanner(hx_h, n_h)
        gx_h, _ = exact_girth_and_cycle(hx_h, n_h)
        gz_h, _ = exact_girth_and_cycle(hz_h, n_h)
        rw_h = sorted(set(r.bit_count() for r in hx_h))
        ok_vz = is_valid_logical(vz_w, hx_h, gf2_build_basis(hz_h))
        ok_vx = is_valid_logical(vx_w, hz_h, gf2_build_basis(hx_h))
        item_ok = (
            k_h == exp_k and orth_h and conn_h and gx_h == exp_g and gz_h == exp_g
            and rw_h == [exp_w] and ok_vz and ok_vx
        )
        c04_ok = c04_ok and item_ok
        ho_summary[name] = {
            "pass": item_ok,
            "distance_status": "upper_bound_only",
            "n": n_h,
            "k": k_h,
            "w": exp_w,
            "girth_X_Z": [gx_h, gz_h],
            "witness_wt_Z_X": [vz_w.bit_count(), vx_w.bit_count()],
        }
        gpu_handoff[name] = {
            "distance_status": "upper_bound_only",
            "params_ub": [n_h, k_h, min(vz_w.bit_count(), vx_w.bit_count())],
            "w": exp_w,
            "g": exp_g,
            "gs": list(gs),
            "hs": list(hs),
            "hx_rows": row_supports(hx_h),
            "hz_rows": row_supports(hz_h),
            "z_logical_witness": vec_support(vz_w),
            "x_logical_witness": vec_support(vx_w),
        }
    checks["C04_gpu_handoff_frontier_codes_verified"] = {
        "pass": c04_ok,
        "codes_verified": len(ho_summary),
        "codes": ho_summary,
    }

    # ------------------------------------------------------------------------
    # C05: q = 3 ANOMALIES IN (4500, 9000]: p = 7057 (FIRST 27x), p = 7669
    #      (FIRST q^2 | m_p 9x), AND p = 8731 (DELAYED UNIFORMIZER ell = 113)
    # ------------------------------------------------------------------------
    # p = 7057 (dim 302, v_3(m) = 1)
    _, dm_7057, h_7057 = build_manin_minus_mod_qe(7057, 3, 4)
    mod3_4 = 3 ** 4
    ms_7057_e = {ell: h_7057(ell) for ell in (2, 3, 5, 7, 11, 17, 29)}
    ms_7057_3 = {ell: [[x % 3 for x in r] for r in mat] for ell, mat in ms_7057_e.items()}
    ebs_7057 = find_f3_eigenblocks(ms_7057_3, dm_7057, (2, 3, 5, 7, 11))
    soc_7057 = next(sd for ev, sd in ebs_7057 if ev == [0, 1, 0, 2, 0])
    # Zero chi_{-3}-dihedral blocks: common ker of (T_2, T_5, T_11, T_17) mod 3 has dim == 1!
    cker_7057_2m3 = common_ker_dim_mod_q([ms_7057_3[2], ms_7057_3[5], ms_7057_3[11], ms_7057_3[17]], dm_7057, 3)
    # Check Mazur-good primes (3, 5, 11, 17, 29) all give nul_3 >= 3 and v_3 >= 4 (27x)
    good_v3_7057 = {}
    for ell in (3, 5, 11, 17, 29):
        mat = ms_7057_e[ell]
        am = [[(mat[i][j] - ((ell + 1) if i == j else 0)) % mod3_4 for j in range(dm_7057)] for i in range(dm_7057)]
        nul = dm_7057 - rank_mod_q(am, dm_7057, 3)
        vq = det_vq_mod_qe(am, 3, 4)
        good_v3_7057[str(ell)] = [nul, vq]
    # ell = 7 == 1 mod 3 gives nul_3 = 1, v_3 = 2 (3x)
    m7_7057 = ms_7057_e[7]
    a7_7057 = [[(m7_7057[i][j] - (8 if i == j else 0)) % mod3_4 for j in range(dm_7057)] for i in range(dm_7057)]
    nul7_7057 = dm_7057 - rank_mod_q(a7_7057, dm_7057, 3)
    v7_7057 = det_vq_mod_qe(a7_7057, 3, 4)
    # Exact 2-term cure (T_5 - 6) + (T_7 - 8) -> nul_3 = 1, v_3 = 1 (1x!)
    m5_7057 = ms_7057_e[5]
    cure_7057_m = [[(m5_7057[i][j] + m7_7057[i][j] - (14 if i == j else 0)) % mod3_4 for j in range(dm_7057)] for i in range(dm_7057)]
    cure_7057_nul = dm_7057 - rank_mod_q(cure_7057_m, dm_7057, 3)
    cure_7057_v3 = det_vq_mod_qe(cure_7057_m, 3, 4)

    # p = 7669 (dim 336, m = 639 = 9 * 71, v_3(m) = 2)
    _, dm_7669, h_7669 = build_manin_minus_mod_qe(7669, 3, 5)
    mod3_5 = 3 ** 5
    ms_7669_e = {ell: h_7669(ell) for ell in (2, 3, 5, 7, 11, 59)}
    ms_7669_3 = {ell: [[x % 3 for x in r] for r in mat] for ell, mat in ms_7669_e.items()}
    ebs_7669 = find_f3_eigenblocks(ms_7669_3, dm_7669, (2, 3, 5, 7, 11))
    soc_7669 = next(sd for ev, sd in ebs_7669 if ev == [0, 1, 0, 2, 0])
    cker_7669_2m3 = common_ker_dim_mod_q([ms_7669_3[2], ms_7669_3[5], ms_7669_3[11]], dm_7669, 3)
    good_v3_7669 = {}
    for ell in (2, 5, 11, 59):
        mat = ms_7669_e[ell]
        am = [[(mat[i][j] - ((ell + 1) if i == j else 0)) % mod3_5 for j in range(dm_7669)] for i in range(dm_7669)]
        nul = dm_7669 - rank_mod_q(am, dm_7669, 3)
        vq = det_vq_mod_qe(am, 3, 5)
        good_v3_7669[str(ell)] = [nul, vq]
    # Exact 2-term cure (T_3 - 4) + 2*(T_5 - 6) -> nul_3 = 1, v_3 = 2 (1x!)
    m3_7669 = ms_7669_e[3]
    m5_7669 = ms_7669_e[5]
    cure_7669_m = [[(m3_7669[i][j] + 2 * m5_7669[i][j] - (16 if i == j else 0)) % mod3_5 for j in range(dm_7669)] for i in range(dm_7669)]
    cure_7669_nul = dm_7669 - rank_mod_q(cure_7669_m, dm_7669, 3)
    cure_7669_v3 = det_vq_mod_qe(cure_7669_m, 3, 5)

    # p = 8731 (dim 380, v_3(m) = 1): delayed Mazur-good uniformizer at ell = 113
    _, dm_8731, h_8731 = build_manin_minus_mod_qe(8731, 3, 3)
    mod3_3 = 3 ** 3
    m2_8731 = h_8731(2)
    m3_8731 = h_8731(3)
    m29_8731 = h_8731(29)
    m113_8731 = h_8731(113)
    a29_8731 = [[(m29_8731[i][j] - (30 if i == j else 0)) % mod3_3 for j in range(dm_8731)] for i in range(dm_8731)]
    v29_8731 = det_vq_mod_qe(a29_8731, 3, 3)
    a113_8731 = [[(m113_8731[i][j] - (114 if i == j else 0)) % mod3_3 for j in range(dm_8731)] for i in range(dm_8731)]
    nul113_8731 = dm_8731 - rank_mod_q(a113_8731, dm_8731, 3)
    v113_8731 = det_vq_mod_qe(a113_8731, 3, 3)
    cure_8731_m = [[(m2_8731[i][j] + 2 * m3_8731[i][j] - (11 if i == j else 0)) % mod3_3 for j in range(dm_8731)] for i in range(dm_8731)]
    cure_8731_v3 = det_vq_mod_qe(cure_8731_m, 3, 3)

    c05_ok = (
        dm_7057 == 302 and len(ebs_7057) == 8 and soc_7057 == 1 and cker_7057_2m3 == 1
        and all(v[0] >= 3 and v[1] >= 4 for v in good_v3_7057.values())
        and nul7_7057 == 1 and v7_7057 == 2 and cure_7057_nul == 1 and cure_7057_v3 == 1
        and dm_7669 == 336 and len(ebs_7669) == 5 and soc_7669 == 1 and cker_7669_2m3 == 1
        and good_v3_7669["5"][1] == 4 and good_v3_7669["11"][1] == 4 and good_v3_7669["59"][1] == 4
        and cure_7669_nul == 1 and cure_7669_v3 == 2
        and dm_8731 == 380 and v29_8731 == 2 and nul113_8731 == 1 and v113_8731 == 1
        and cure_8731_v3 == 1 and pow(113, (8731 - 1) // 3, 8731) != 1
    )
    checks["C05_q3_p7057_27x_p7669_q2_9x_p8731_delayed_dissection"] = {
        "pass": c05_ok,
        "p7057": {
            "dim_W_minus": dm_7057,
            "v_3_m": 1,
            "soc": soc_7057,
            "f3_eigenblocks_count": len(ebs_7057),
            "common_ker_2mod3_dim": cker_7057_2m3,
            "mazur_good_nul3_v3": good_v3_7057,
            "ell7_1mod3_nul3_v3": [nul7_7057, v7_7057],
            "cure_T5_plus_T7_nul3_v3": [cure_7057_nul, cure_7057_v3],
        },
        "p7669": {
            "dim_W_minus": dm_7669,
            "v_3_m": 2,
            "soc": soc_7669,
            "f3_eigenblocks_count": len(ebs_7669),
            "common_ker_2mod3_dim": cker_7669_2m3,
            "mazur_good_nul3_v3": good_v3_7669,
            "cure_T3_plus_2T5_nul3_v3": [cure_7669_nul, cure_7669_v3],
        },
        "p8731": {
            "dim_W_minus": dm_8731,
            "v_3_m": 1,
            "ell29_v3": v29_8731,
            "ell113_mazur_good_nul3_v3": [nul113_8731, v113_8731],
            "cure_T2_plus_2T3_v3": cure_8731_v3,
        },
    }

    # ------------------------------------------------------------------------
    # C06: q^2 | num((p-1)/12) GORENSTEIN NON-DVR CENSUS (q=3, 5, 7) + q=11,13
    # ------------------------------------------------------------------------
    nondvr_by_q = {}
    dvr_by_q = {}
    for q_c, lim_c in ((3, 2500), (5, 2500), (7, 2000)):
        ndv = []
        dv = []
        for p in range(q_c * q_c + 1, lim_c + 1, q_c * q_c):
            if not is_prime_det(p):
                continue
            mp = (p - 1) // exact_gcd(p - 1, 12)
            if mp % (q_c * q_c) != 0:
                continue
            info = analyze_eisenstein_local_ring(p, q_c)
            if info["loc_rk"] >= 2:
                ndv.append(info)
            else:
                dv.append(info)
        nondvr_by_q[str(q_c)] = ndv
        dvr_by_q[str(q_c)] = dv

    # Verify q = 11, 13 (p <= 1500) exact 1x and Gorenstein soc = 1
    q11_13_stats = {}
    for q_c, ells_c in ((11, (2, 3, 5, 7, 13, 17, 19)), (13, (2, 3, 5, 7, 11, 17, 19))):
        cnt = 0
        gor = 0
        ok1 = 0
        for p in range(2 * q_c + 1, 1501, 2 * q_c):
            if not is_prime_det(p):
                continue
            mp = (p - 1) // exact_gcd(p - 1, 12)
            vqm = vq_int(mp, q_c)
            if vqm == 0:
                continue
            cnt += 1
            ep = vqm + 2
            mm = q_c ** ep
            _, dm_c, tf_c = build_manin_minus_mod_qe(p, q_c, ep)
            m2c = tf_c(2)
            m3c = tf_c(3)
            st = [[(m2c[i][j] - (3 if i == j else 0)) % q_c for j in range(dm_c)] for i in range(dm_c)] + [
                [(m3c[i][j] - (4 if i == j else 0)) % q_c for j in range(dm_c)] for i in range(dm_c)
            ]
            soc_c = dm_c - rank_mod_q(st, dm_c, q_c)
            if soc_c != 1:
                m5c = tf_c(5)
                st.extend([[(m5c[i][j] - (6 if i == j else 0)) % q_c for j in range(dm_c)] for i in range(dm_c)])
                soc_c = dm_c - rank_mod_q(st, dm_c, q_c)
            if soc_c == 1:
                gor += 1
            hit = False
            for ell in ells_c:
                if ell == p or ((ell - 1) % q_c == 0) or (pow(ell, (p - 1) // q_c, p) == 1):
                    continue
                mat = m2c if ell == 2 else (m3c if ell == 3 else tf_c(ell))
                am = [[(mat[i][j] - ((ell + 1) if i == j else 0)) % mm for j in range(dm_c)] for i in range(dm_c)]
                if det_vq_mod_qe(am, q_c, ep) == vqm:
                    hit = True
                    break
            if hit:
                ok1 += 1
        q11_13_stats[str(q_c)] = {"levels": cnt, "gor_soc1": gor, "exact_1x": ok1}

    q3_ndv_ps = [x["p"] for x in nondvr_by_q["3"]]
    q5_ndv_ps = [x["p"] for x in nondvr_by_q["5"]]
    q7_ndv_ps = [x["p"] for x in nondvr_by_q["7"]]
    p1297_info = next(x for x in nondvr_by_q["3"] if x["p"] == 1297)
    p401_info = next(x for x in nondvr_by_q["5"] if x["p"] == 401)
    p751_info = next(x for x in nondvr_by_q["5"] if x["p"] == 751)
    p2351_info = next(x for x in nondvr_by_q["5"] if x["p"] == 2351)
    c06_ok = (
        q3_ndv_ps == [271, 487, 541, 919, 1297, 1621, 1999, 2161, 2269, 2377]
        and len(dvr_by_q["3"]) == 10
        and p1297_info["loc_rk"] == 3 and p1297_info["soc"] == 1
        and q5_ndv_ps == [401, 701, 751, 2351] and len(dvr_by_q["5"]) == 14
        and p401_info["loc_rk"] == 2 and p401_info["soc"] == 1 and p401_info["dim_T_mod_q"] == 2
        and p751_info["v_q_m"] == 3 and p751_info["loc_rk"] == 2 and p751_info["soc"] == 1
        and p2351_info["loc_rk"] == 2 and p2351_info["soc"] == 1 and p2351_info["dim_T_mod_q"] == 2
        and q7_ndv_ps == [] and len(dvr_by_q["7"]) == 6
        and all(x["soc"] == 1 for lst in nondvr_by_q.values() for x in lst)
        and all(x["soc"] == 1 for lst in dvr_by_q.values() for x in lst)
        and q11_13_stats["11"]["levels"] == 23
        and q11_13_stats["11"]["levels"] == q11_13_stats["11"]["exact_1x"]
        and q11_13_stats["11"]["levels"] == q11_13_stats["11"]["gor_soc1"]
        and q11_13_stats["13"]["levels"] == 20
        and q11_13_stats["13"]["levels"] == q11_13_stats["13"]["exact_1x"]
        and q11_13_stats["13"]["levels"] == q11_13_stats["13"]["gor_soc1"]
    )
    checks["C06_q2_div_m_nondvr_census_and_first_q5_p401"] = {
        "pass": c06_ok,
        "q3_p_le_2500_nondvr_primes": q3_ndv_ps,
        "q3_p_le_2500_dvr_primes": [x["p"] for x in dvr_by_q["3"]],
        "q3_p1297_local": p1297_info,
        "q5_p_le_2500_nondvr_primes": q5_ndv_ps,
        "q5_p_le_2500_dvr_primes": [x["p"] for x in dvr_by_q["5"]],
        "q5_p401_first_nondvr_local": p401_info,
        "q5_p751_v5eq3_nondvr_local": p751_info,
        "q5_p2351_nondvr_local": p2351_info,
        "q7_p_le_2000_nondvr_primes": q7_ndv_ps,
        "q7_p_le_2000_dvr_primes": [x["p"] for x in dvr_by_q["7"]],
        "q11_q13_p_le_1500_exact_1x": q11_13_stats,
    }

    # ------------------------------------------------------------------------
    # C07: FIRST PRIMITIVE NON-S_d HECKE GALOIS GROUP: F_20 IN S_2(Gamma_0(47^2))
    # ------------------------------------------------------------------------
    f_2209 = [-9, 20, 0, -10, 0, 1]
    dick_47_ok, _ = verify_dickson_cm_identity(f_2209, -9)
    disc_47 = poly_disc_bareiss(f_2209)
    disc_47_sq = disc_47 > 0 and isqrt_exact(disc_47) ** 2 == disc_47
    frob_47_19 = ddf_mod_prime(f_2209, 19)
    frob_47_3 = ddf_mod_prime(f_2209, 3)
    dim_47_a, h47_a = build_manin_prime_sq_mod_q(47, 10007)
    t2_47_a = h47_a(2)
    r47_a = eval_odd_poly_mat_mod_q(t2_47_a, f_2209, 10007)
    ns47_a = nullspace_mod_q(r47_a, dim_47_a, 10007)
    # CM check on 5D kernel: 5 and 11 are inert in Q(sqrt(-47)) -> T_5 == T_11 == 0!
    cm_47_inert_zero = {}
    for ell in (3, 5, 11):
        te = h47_a(ell)
        imgs = [[sum(te[i][j] * v[j] for j in range(dim_47_a)) % 10007 for i in range(dim_47_a)] for v in ns47_a]
        cm_47_inert_zero[str(ell)] = [kronecker_symbol(-47, ell), all(all(x == 0 for x in w) for w in imgs)]
    # Second independent prime q = 10009
    dim_47_b, h47_b = build_manin_prime_sq_mod_q(47, 10009)
    r47_b = eval_odd_poly_mat_mod_q(h47_b(2), f_2209, 10009)
    nul47_b = dim_47_b - rank_mod_q(r47_b, dim_47_b, 10009)
    c07_ok = (
        dim_47_a == 188 and len(ns47_a) == 5 and nul47_b == 5
        and cm_47_inert_zero["5"] == [-1, True] and cm_47_inert_zero["11"] == [-1, True]
        and cm_47_inert_zero["3"] == [1, False]
        and dick_47_ok and (9 * 9 - 4 * 32 == -47)
        and disc_47 == (5 ** 5) * (47 ** 2) and (not disc_47_sq)
        and frob_47_19 == [5] and frob_47_3 == [1, 4]
    )
    checks["C07_first_primitive_non_sd_hecke_f20_x0_2209"] = {
        "pass": c07_ok,
        "level": 2209,
        "cm_discriminant": -47,
        "class_number": 5,
        "dim_H1_minus": dim_47_a,
        "f_T2": f_2209,
        "ker_dim_mod_10007_10009": [len(ns47_a), nul47_b],
        "cm_hecke_annihilation_kronecker_iszero": cm_47_inert_zero,
        "dickson_identity_u5_f_u_plus_2_over_u_verified": dick_47_ok,
        "discriminant": disc_47,
        "disc_is_square": disc_47_sq,
        "frobenius_mod_19_and_3": [frob_47_19, frob_47_3],
        "certified_galois_group": "F_20 = AGL_1(F_5) (primitive, order 20)",
    }

    # ------------------------------------------------------------------------
    # C08: SECOND PRIMITIVE NON-S_d HECKE GALOIS GROUP: F_42 IN S_2(Gamma_0(71^2))
    # ------------------------------------------------------------------------
    f_5041 = [21, -56, 0, 56, 0, -14, 0, 1]
    dick_71_ok, _ = verify_dickson_cm_identity(f_5041, 21)
    disc_71 = poly_disc_bareiss(f_5041)
    disc_71_sq = disc_71 > 0 and isqrt_exact(disc_71) ** 2 == disc_71
    frob_71_13 = ddf_mod_prime(f_5041, 13)
    frob_71_3 = ddf_mod_prime(f_5041, 3)
    dim_71, h71 = build_manin_prime_sq_mod_q(71, 10007)
    r71 = eval_odd_poly_mat_mod_q(h71(2), f_5041, 10007)
    ns71 = nullspace_mod_q(r71, dim_71, 10007)
    cm_71_inert_zero = {}
    for ell in (3, 7, 11):
        te = h71(ell)
        imgs = [[sum(te[i][j] * v[j] for j in range(dim_71)) % 10007 for i in range(dim_71)] for v in ns71]
        cm_71_inert_zero[str(ell)] = [kronecker_symbol(-71, ell), all(all(x == 0 for x in w) for w in imgs)]
    c08_ok = (
        dim_71 == 426 and len(ns71) == 7
        and cm_71_inert_zero["7"] == [-1, True] and cm_71_inert_zero["11"] == [-1, True]
        and cm_71_inert_zero["3"] == [1, False]
        and dick_71_ok and (21 * 21 - 4 * 128 == -71)
        and disc_71 == (7 ** 7) * (71 ** 3) and (not disc_71_sq)
        and frob_71_13 == [7] and frob_71_3 == [1, 6]
    )
    checks["C08_second_primitive_non_sd_hecke_f42_x0_5041"] = {
        "pass": c08_ok,
        "level": 5041,
        "cm_discriminant": -71,
        "class_number": 7,
        "dim_H1_minus": dim_71,
        "f_T2": f_5041,
        "ker_dim_mod_10007": len(ns71),
        "cm_hecke_annihilation_kronecker_iszero": cm_71_inert_zero,
        "dickson_identity_u7_f_u_plus_2_over_u_verified": dick_71_ok,
        "discriminant": disc_71,
        "disc_is_square": disc_71_sq,
        "frobenius_mod_13_and_3": [frob_71_13, frob_71_3],
        "certified_galois_group": "F_42 = AGL_1(F_7) (primitive, order 42)",
    }

    # ------------------------------------------------------------------------
    # C09: FIRST PRIME-LEVEL C_4 (p = 1069+) + COMPLETE 241-FACTOR 11<=p<=1200
    #      NON-CM DICHOTOMY (NO dim<=32 FILTER!) + p=1229+ D_4 + N=121/169
    # ------------------------------------------------------------------------
    ps_sub = [q for q in range(3, 180) if is_prime_det(q)]
    ps_fast = [q for q in range(3, 500) if is_prime_det(q)]
    ps_ext = [q for q in range(3, 2800) if is_prime_det(q)]

    def is_full_sn(poly, plist):
        n_d = len(poly) - 1
        hf = False
        hp = False
        ht = False
        for q in plist:
            ds = ddf_mod_prime(poly, q)
            if ds is None:
                continue
            if ds == [n_d]:
                hf = True
            if ds == [1, n_d - 1] or any((n_d // 2) < x < n_d and is_prime_det(x) for x in ds):
                hp = True
            if ds.count(2) == 1 and all((x & 1) == 1 for x in ds if x != 2):
                ht = True
            if hf and hp and ht:
                return True
        return False

    def possible_deg_4_32(poly):
        d = len(poly) - 1
        poss = set(range(4, min(33, d)))
        for q in ps_sub:
            ds = ddf_mod_prime(poly, q)
            if ds is None:
                continue
            s = 1
            for x in ds:
                s |= s << x
            poss &= {k for k in poss if (s >> k) & 1}
            if not poss:
                return []
        return sorted(poss)

    # Exact quartic resolvent classifications: p = 1069+ (C_4), p = 1229+ (D_4), N = 121 (C_4), N = 169 (V_4)
    f_1069_c4 = [5, 0, -5, 0, 1]
    cp_1069 = build_t2_charpoly_exact(1069, 1)
    q_1069, r_1069 = poly_divmod_z(strip_lin_quad(cp_1069), f_1069_c4)
    q1069_cls = classify_quartic_galois(f_1069_c4)
    q1069_comp_sn = (r_1069 == [0]) and (len(q_1069) - 1 == 31) and is_full_sn(q_1069, ps_ext)

    f_1229_d4 = [1, -2, -3, 2, 1]
    cp_1229 = build_t2_charpoly_exact(1229, 1)
    q_1229, r_1229 = poly_divmod_z(strip_lin_quad(cp_1229), f_1229_d4)
    q1229_cls = classify_quartic_galois(f_1229_d4)
    q1229_ok = (r_1229 == [0]) and (q1229_cls["galois_group"] == "D_4")

    # Verify p = 1667 W = +1 full S_57
    cp_1667 = strip_lin_quad(build_t2_charpoly_exact(1667, 1))
    p1667_sn = (len(cp_1667) - 1 == 57) and is_full_sn(cp_1667, ps_ext)

    # Verify composite N = 121 (C_4) and N = 169 (V_4) via sparse Manin symbols
    dim_121, h121 = build_manin_prime_sq_mod_q(11, 10007)
    t2_121 = h121(2)
    f_121_c4 = [11, 3, -1, -3, 1]
    # Evaluate f_121(T_2) mod 10007 via Horner
    def eval_poly_horner_mod(mat, poly, q):
        sz = len(mat)
        cur = [[(poly[-1] if i == j else 0) % q for j in range(sz)] for i in range(sz)]
        for coeff in reversed(poly[:-1]):
            nxt = [[sum(cur[i][k] * mat[k][j] for k in range(sz)) % q for j in range(sz)] for i in range(sz)]
            cm = coeff % q
            if cm:
                for i in range(sz):
                    nxt[i][i] = (nxt[i][i] + cm) % q
            cur = nxt
        return cur

    nul_121 = dim_121 - rank_mod_q(eval_poly_horner_mod(t2_121, f_121_c4, 10007), dim_121, 10007)
    q121_cls = classify_quartic_galois(f_121_c4)

    dim_169, h169 = build_manin_prime_sq_mod_q(13, 10007)
    t2_169 = h169(2)
    f_169_v4 = [49, 0, -13, 0, 1]
    nul_169 = dim_169 - rank_mod_q(eval_poly_horner_mod(t2_169, f_169_v4, 10007), dim_169, 10007)
    q169_cls = classify_quartic_galois(f_169_v4)

    # Complete 11 <= p <= 1200 scan (ALL ambient dims, ALL factors 4 <= d <= 32!)
    wreath_expected = {
        (137, 1, 4): "D_4",
        (173, 1, 4): "D_4",
        (199, 1, 4): "D_4",
        (293, 1, 8): "C_2 wr S_4",
        (311, 1, 4): "D_4",
        (389, 1, 6): "S_3 wr C_2",
        (431, 1, 4): "D_4",
        (491, 1, 10): "S_5 wr C_2",
        (571, 1, 6): "C_2 wr C_3",
    }
    f997_a = [-8, 14, 2, -8, 0, 1]
    f997_b = [1, -5, -9, 1, 4, 1]
    tot_4_32 = 0
    sn_4_32 = 0
    wreath_found = []
    c4_found = []
    proper_prim_found = []
    for p in range(11, 1201):
        if not is_prime_det(p):
            continue
        for w_sign in (1, -1):
            cp = build_t2_charpoly_exact(p, w_sign)
            if len(cp) - 1 < 4:
                continue
            rem = sqfree_part_z_exact(strip_lin_quad(cp))
            d_rem = len(rem) - 1
            if d_rem < 4:
                continue
            if d_rem > 32:
                poss = possible_deg_4_32(rem)
                if not poss:
                    continue
                if p == 997 and w_sign == 1:
                    q1, r1 = poly_divmod_z(rem, f997_a)
                    q2, r2 = poly_divmod_z(q1, f997_b)
                    if r1 != [0] or r2 != [0]:
                        raise RuntimeError("p=997+ exact factorization failed")
                    for fac in (f997_a, f997_b, q2):
                        tot_4_32 += 1
                        if is_full_sn(fac, ps_ext):
                            sn_4_32 += 1
                        else:
                            proper_prim_found.append([p, w_sign, len(fac) - 1])
                    continue
                if p == 1069 and w_sign == 1:
                    q1, r1 = poly_divmod_z(rem, f_1069_c4)
                    if r1 != [0]:
                        raise RuntimeError("p=1069+ exact factorization failed")
                    tot_4_32 += 2
                    c4_found.append([1069, 1, 4, "C_4"])
                    if is_full_sn(q1, ps_ext):
                        sn_4_32 += 1
                    else:
                        proper_prim_found.append([1069, 1, len(q1) - 1])
                    continue
                raise RuntimeError(f"unexpected big reducible space {(p, w_sign, d_rem, poss)}")
            if is_full_sn(rem, ps_fast):
                tot_4_32 += 1
                sn_4_32 += 1
                continue
            facs = factor_z_monic_sqfree(rem)
            for fac in facs:
                df = len(fac) - 1
                if 4 <= df <= 32:
                    tot_4_32 += 1
                    if is_full_sn(fac, ps_ext):
                        sn_4_32 += 1
                    elif (p, w_sign, df) in wreath_expected:
                        wreath_found.append([p, w_sign, df, wreath_expected[(p, w_sign, df)]])
                    else:
                        proper_prim_found.append([p, w_sign, df])

    c09_ok = (
        tot_4_32 == 241 and sn_4_32 == 231 and len(wreath_found) == 9
        and c4_found == [[1069, 1, 4, "C_4"]] and proper_prim_found == []
        and q1069_cls["galois_group"] == "C_4" and q1069_comp_sn
        and q1229_ok and p1667_sn
        and nul_121 == 4 and q121_cls["galois_group"] == "C_4"
        and nul_169 == 4 and q169_cls["galois_group"] == "V_4"
    )
    checks["C09_first_prime_c4_p1069_and_complete_241_dichotomy"] = {
        "pass": c09_ok,
        "p_le_1200_all_ambient_dims_4_to_32": {
            "total_factors": tot_4_32,
            "full_S_d": sn_4_32,
            "imprimitive_wreaths": wreath_found,
            "cyclic_quartics": c4_found,
            "proper_primitive_non_Sd": proper_prim_found,
        },
        "p1069_plus_C4": q1069_cls,
        "p1229_plus_D4": q1229_cls,
        "p1667_plus_S57": p1667_sn,
        "composite_N121_C4": {"dim_H1_minus": dim_121, "ker_dim": nul_121, "resolvent": q121_cls},
        "composite_N169_V4": {"dim_H1_minus": dim_169, "ker_dim": nul_169, "resolvent": q169_cls},
    }

    # ------------------------------------------------------------------------
    # C10: FIRST 3 | i(K) PRIME-LEVEL HECKE FIELD (p = 859+) & ALL SIX 2 | i(K)
    # ------------------------------------------------------------------------
    f_859 = strip_lin_quad(build_t2_charpoly_exact(859, 1))
    r3_859 = round2_q_maximal_and_splitting(f_859, 3)
    s29_859 = (len(f_859) - 1 == 29) and is_full_sn(f_859, ps_ext)

    div2_census = []
    for p2, w2 in ((347, -1), (401, -1), (499, -1), (577, 1), (761, 1), (887, 1)):
        f2 = strip_lin_quad(build_t2_charpoly_exact(p2, w2))
        r2 = round2_q_maximal_and_splitting(f2, 2)
        div2_census.append({
            "p": p2,
            "w": w2,
            "deg": len(f2) - 1,
            "index_2": r2["index_q"],
            "residue_degrees": r2["residue_degrees"],
            "obstructions": r2["dedekind_obstructions"],
        })
    p887_rec = next(x for x in div2_census if x["p"] == 887)
    c10_ok = (
        s29_859 and r3_859["index_q"] == 729
        and r3_859["residue_degrees"] == [2, 2, 2, 2, 13]
        and r3_859["dedekind_obstructions"] == [[2, 4, 3]]
        and len(div2_census) == 6
        and all(x["obstructions"] == [[2, 2, 1]] for x in div2_census)
        and p887_rec["index_2"] == 2 and p887_rec["residue_degrees"] == [2, 2, 17]
    )
    checks["C10_first_3_div_ik_p859_and_complete_2_div_ik_census"] = {
        "pass": c10_ok,
        "p859_plus_first_3_div_iK": {
            "deg": len(f_859) - 1,
            "full_S_29": s29_859,
            "index_3": r3_859["index_q"],
            "residue_degrees_mod_3": r3_859["residue_degrees"],
            "dedekind_obstructions": r3_859["dedekind_obstructions"],
        },
        "all_six_2_div_iK_prime_levels": div2_census,
    }

    # ========================================================================
    # 10 ADVERSARIAL TRAPS (T01..T10)
    # ========================================================================
    # T01: Single-side Tanner profiles on Q_8 x Z_4 x Z_4 are uniform [128] (cannot
    #      exclude abelian BB), while joint X-Z splits [64, 64] & left-left breaks CSS!
    a1_t1 = make_block_2bga(t_q8_4_4, gs_c1, "L")
    a2l_t1 = make_block_2bga(t_q8_4_4, hs_c1, "L")
    hx_ll_t1 = [a1_t1[r] | (a2l_t1[r] << 128) for r in range(128)]
    hz_ll_t1 = [gf2_transpose(a2l_t1, 128)[r] | (gf2_transpose(a1_t1, 128)[r] << 128) for r in range(128)]
    bad_ll_t1 = sum(1 for rx in hx_ll_t1 for rz in hz_ll_t1 if (rx & rz).bit_count() & 1)
    traps["T01_q8_single_side_uniform_vs_joint_xz_split"] = {
        "pass": (
            single_hx_prof_c1 == [128] and single_hz_prof_c1 == [128]
            and joint_xz_prof_c1 == [64, 64] and bad_ll_t1 == 1536
        ),
        "single_side_X_Z": [single_hx_prof_c1, single_hz_prof_c1],
        "joint_xz_split": joint_xz_prof_c1,
        "left_left_css_violations": bad_ll_t1,
    }

    # T02: F_2[2-group] odd-weight unit trap: every weight-3 shift on Z_16 x Z_8 has dk = 0
    t_16_8 = grp_direct(grp_cyclic(16), grp_cyclic(8))
    sample_rks_t2 = [gf2_rank(make_block_2bga(t_16_8, s, "L")) for s in ((0, 1, 2), (0, 3, 17), (0, 8, 25), (0, 19, 77))]
    traps["T02_f2_2group_odd_weight_unit_trap"] = {
        "pass": all(rk == 128 for rk in sample_rks_t2),
        "group": "Z_16 x Z_8 (|G| = 128 = 2^7)",
        "weight3_block_ranks": sample_rks_t2,
    }

    # T03: Sheet-doubled wt-32 logical in Z_32 x Z_4 x Z_2 vs naive 40-trial upper bound overestimate
    dz_naive_512, _ = find_low_weight_logical(hx_512, hz_512, 512, trials=40, seed=7)
    traps["T03_n512_sheet_doubled_wt32_vs_naive_ub"] = {
        "pass": (dz_naive_512 > 32 and ho_summary["Z32xZ4xZ2_512_32_w8"]["witness_wt_Z_X"] == [32, 32]),
        "naive_40trial_ub": dz_naive_512,
        "sheet_doubled_true_ub": 32,
    }

    # T04: p = 8011 4-prime (2, 3, 5, 7) fake soc = 3 trap vs T_17 - 18 hitting exact v_3 = 1
    _, dm_8011, h_8011 = build_manin_minus_mod_qe(8011, 3, 3)
    st_8011 = []
    for ell in (2, 3, 5, 7):
        ml = h_8011(ell)
        st_8011.extend([[(ml[i][j] - ((ell + 1) if i == j else 0)) % 3 for j in range(dm_8011)] for i in range(dm_8011)])
    fake_soc_8011 = dm_8011 - rank_mod_q(st_8011, dm_8011, 3)
    m17_8011 = h_8011(17)
    a17_8011 = [[(m17_8011[i][j] - (18 if i == j else 0)) % 27 for j in range(dm_8011)] for i in range(dm_8011)]
    nul17_8011 = dm_8011 - rank_mod_q(a17_8011, dm_8011, 3)
    v17_8011 = det_vq_mod_qe(a17_8011, 3, 3)
    traps["T04_p8011_4prime_fake_soc3_trap"] = {
        "pass": (dm_8011 == 358 and fake_soc_8011 == 3 and nul17_8011 == 1 and v17_8011 == 1),
        "dim_W_minus": dm_8011,
        "apparent_soc_on_2_3_5_7": fake_soc_8011,
        "T17_minus_18_nul3_v3": [nul17_8011, v17_8011],
    }

    # T05: p = 7057 bad 2-term combo (T_7 - 8) + (T_2 - 3) still v_3 = 4 + Block #1 non-dihedral trap
    m2_7057 = ms_7057_e[2]
    bad_7057_m = [[(m7_7057[i][j] + m2_7057[i][j] - (11 if i == j else 0)) % mod3_4 for j in range(dm_7057)] for i in range(dm_7057)]
    bad_7057_v3 = det_vq_mod_qe(bad_7057_m, 3, 4)
    # Extract Block #1 = (0, 2, 0, 0, 0) (dim 2) and verify T_17 != 0 mod 3 on it!
    st_b1 = []
    for ell, ev in ((2, 0), (3, 2), (5, 0), (7, 0), (11, 0)):
        ml = ms_7057_3[ell]
        st_b1.extend([[(ml[i][j] - (ev if i == j else 0)) % 3 for j in range(dm_7057)] for i in range(dm_7057)])
    b1_ns = nullspace_mod_q(st_b1, dm_7057, 3)
    m17_7057_3 = ms_7057_3[17]
    b1_t17_nonzero = any(
        any(sum(m17_7057_3[i][j] * v[j] for j in range(dm_7057)) % 3 != 0 for i in range(dm_7057))
        for v in b1_ns
    )
    traps["T05_p7057_bad_combo_and_nondihedral_block1_trap"] = {
        "pass": (bad_7057_v3 == 4 and len(b1_ns) == 2 and b1_t17_nonzero and cure_7057_v3 == 1),
        "bad_T7_plus_T2_v3": bad_7057_v3,
        "good_T5_plus_T7_v3": cure_7057_v3,
        "block1_soc_dim": len(b1_ns),
        "block1_T17_nonzero_mod3": b1_t17_nonzero,
    }

    # T06: p = 8731 ell<=101 cap false-overshoot & (T_2-3)+(T_3-4) nul3=1 yet v_3=2 trap
    bad_8731_m = [[(m2_8731[i][j] + m3_8731[i][j] - (7 if i == j else 0)) % mod3_3 for j in range(dm_8731)] for i in range(dm_8731)]
    bad_8731_nul = dm_8731 - rank_mod_q(bad_8731_m, dm_8731, 3)
    bad_8731_v3 = det_vq_mod_qe(bad_8731_m, 3, 3)
    traps["T06_p8731_ell101_cap_and_combo_cancellation_trap"] = {
        "pass": (v29_8731 == 2 and bad_8731_nul == 1 and bad_8731_v3 == 2 and v113_8731 == 1 and cure_8731_v3 == 1),
        "ell29_v3": v29_8731,
        "bad_T2_plus_T3_nul3_v3": [bad_8731_nul, bad_8731_v3],
        "ell113_v3": v113_8731,
        "good_T2_plus_2T3_v3": cure_8731_v3,
    }

    # T07: q = 5 non-DVR (p = 401, first, loc_rk = 2) vs DVR (p = 101, loc_rk = 1), both 25 | m_p
    p101_info = next(x for x in dvr_by_q["5"] if x["p"] == 101)
    traps["T07_q5_p401_nondvr_vs_p101_dvr_trap"] = {
        "pass": (
            p401_info["v_q_m"] == 2 and p401_info["loc_rk"] == 2
            and p101_info["v_q_m"] == 2 and p101_info["loc_rk"] == 1
        ),
        "p401_first_nondvr": p401_info,
        "p101_dvr": p101_info,
    }

    # T08: Quartic resolvent C_4 (p = 1069+) vs D_4 (p = 1229+) separation trap
    traps["T08_quartic_c4_vs_d4_resolvent_trap"] = {
        "pass": (
            (not q1069_cls["disc_is_square"]) and (not q1229_cls["disc_is_square"])
            and q1069_cls["s2_times_disc_square"] is True
            and q1229_cls["s1_times_disc_square"] is False
            and q1069_cls["galois_group"] == "C_4" and q1229_cls["galois_group"] == "D_4"
        ),
        "p1069_s2_disc_square": q1069_cls["s2_times_disc_square"],
        "p1229_s1_disc_square": q1229_cls["s1_times_disc_square"],
    }

    # T09: N = 169 square-discriminant V_4 (imprimitive) vs A_4 (primitive) trap
    pats_169 = sorted({
        tuple(ddf_mod_prime(f_169_v4, q))
        for q in ps_sub[:25]
        if ddf_mod_prime(f_169_v4, q) is not None
    })
    traps["T09_n169_square_disc_v4_vs_a4_trap"] = {
        "pass": (
            q169_cls["disc"] == 756 * 756 and q169_cls["disc_is_square"]
            and q169_cls["rational_resolvent_roots"] == [-14, -13, 14]
            and pats_169 == [(1, 1, 1, 1), (2, 2)]
        ),
        "disc_sqrt": 756,
        "resolvent_roots": q169_cls["rational_resolvent_roots"],
        "frobenius_patterns": [list(x) for x in pats_169],
    }

    # T10: 3 | i(K) at p = 859+ vs ordinary 3-index (3 not dividing i(K)) at p = 557+
    f_557 = strip_lin_quad(build_t2_charpoly_exact(557, 1))
    r3_557 = round2_q_maximal_and_splitting(f_557, 3)
    traps["T10_p859_3_div_ik_vs_p557_ordinary_3_index_trap"] = {
        "pass": (
            r3_557["index_q"] == 27 and r3_557["residue_degrees"] == [2, 6, 10]
            and r3_557["dedekind_obstructions"] == []
            and r3_859["index_q"] == 729 and r3_859["dedekind_obstructions"] == [[2, 4, 3]]
        ),
        "p557_idx3_degs_obs": [r3_557["index_q"], r3_557["residue_degrees"], r3_557["dedekind_obstructions"]],
        "p859_idx3_degs_obs": [r3_859["index_q"], r3_859["residue_degrees"], r3_859["dedekind_obstructions"]],
    }

    c_pass = sum(1 for v in checks.values() if v["pass"])
    t_pass = sum(1 for v in traps.values() if v["pass"])
    all_ok = (c_pass == len(checks)) and (t_pass == len(traps))

    payload = {
        "suite": "bpt36_q8_w6_q3_p9000_nondvr_f20_f42_cid3",
        "exact_arithmetic": "pure_stdlib_int_Fraction_F2",
        "summary": {
            "checks_passed": c_pass,
            "checks_total": len(checks),
            "traps_passed": t_pass,
            "traps_total": len(traps),
            "all_passed": all_ok,
        },
        "checks": checks,
        "traps": traps,
        "gpu_handoff_codes": gpu_handoff,
    }
    raw_json = json.dumps(payload, sort_keys=True, indent=2) + "\n"
    payload_sha = hashlib.sha256(raw_json.encode("ascii")).hexdigest()
    payload["payload_sha256"] = payload_sha
    final_json = json.dumps(payload, sort_keys=True, indent=2) + "\n"

    out_path = pathlib.Path(__file__).resolve().parent.joinpath("results.json")
    out_path.write_text(final_json, encoding="ascii")

    print(f"SUITE: {payload['suite']}")
    print(f"CHECKS: {c_pass}/{len(checks)} PASS | TRAPS: {t_pass}/{len(traps)} PASS | ALL_PASSED={all_ok}")
    for k in sorted(checks.keys()):
        print(f"  [{('PASS' if checks[k]['pass'] else 'FAIL')}] {k}")
    for k in sorted(traps.keys()):
        print(f"  [{('PASS' if traps[k]['pass'] else 'FAIL')}] {k}")
    print(f"PAYLOAD_SHA256: {payload_sha}")
    if not all_ok:
        sys.exit(1)


if __name__ == "__main__":
    run_all()
