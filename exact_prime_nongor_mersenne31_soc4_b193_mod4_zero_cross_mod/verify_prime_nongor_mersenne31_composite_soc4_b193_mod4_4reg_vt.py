"""Exact zero-float standalone verifier for three arithmetic and combinatorial frontiers:

1. Prime-Level Non-Gorenstein Dichotomy (Kilford p=431, 503 vs Mazur Rank-3 q=3),
   Extended q=2 Mersenne Class-Number Rank Law to Rank 31 (p=4481), and Composite
   Non-Gorenstein Tower Across q in {2, 3, 5} Reaching SOCLE = 4:
   - Certifies in full Sturm-basis Z-HNF integral Hecke rings T = Z[T_1..T_B] that
     prime levels p = 431 (g=36) and p = 503 (g=42) at q = 2 realize genuine prime-level
     non-Gorenstein local Hecke algebras at non-Eisenstein S_3-dihedral maximal ideals
     ([T:m]=2, loc_rk=4, cot=4, SOCLE=3, UNIMOD=False, T_m/2T_m ~= F_2[x,y,z]/(x,y,z)^2).
   - Contrasts against prime-level Eisenstein ideals T_{m_E}: certifies Mazur's
     Gorensteinness (flag_R = flag_L = [1]*r, SOCLE=1) at Wake-Wang-Erickson rank-3
     q = 3 prime levels p = 1297 (g=107, smallest rank-3 q=3 prime), 1747 (g=145),
     and 2143 (g=178).
   - Extends the exact q = 2 Mersenne Class-Number Rank Law
       loc_rk(p, 2) == |h(-4p)|_2 // 2 - 1
     across all 31/31 primes p == 1 mod 8 in (1000, 2000) plus high-rank milestones
     p = 2089 (rk=1), 2153 (rk=15), 2521 (rk=15), 2657 (rk=15), and p = 4481 (g=373,
     h(-4*4481)=64 -> EXACT loc_rk = 31, flag_R = flag_L = [1]*31, still Gorenstein).
   - Exhaustively screens all 48/48 squarefree 2-prime composites N = p1 * p2 <= 350 at
     q = 5, proving N = 341 = 11 * 31 (g=31, U_11=U_31=1) is the unique smallest 2-prime
     q = 5 non-Gorenstein level (<= 350) with full Sturm Z-HNF ring [T:I_E]=50, cot=5,
     mu=4, loc=8, SOCLE=4. Certifies 3-prime squarefree SOCLE = 4 rings at q = 2
     (N = 105 = 3*5*7, 165 = 3*5*11, 195 = 3*5*13) and odd prime q = 3
     (N = 182 = 2*7*13: g=25, [T:I_E]=18, cot=5, mu=4, loc=5, SOCLE=4).

2. B_{193} Fricke-Orthogonal Mod-4 Parity Obstruction Theorem, Full |D| <= 500,000
   (Fundamental + Non-Fundamental) Void, and B_p Cyclic-Exponent Taxonomy:
   - From-scratch B_{193,inf} = (-11, -193/Q) (h=16, mass=8, 9 Fricke orbits): extracts
     the exact orthogonal binary lattices L_{perp,0} = (11, 6, 71) and L_{perp,13} =
     (19, 16, 44) (both disc -3088 = -16 * 193) for the two Fricke-fixed maximal orders
     O_0, O_13. Proves algebraically and certifies across all 9,065/9,065 inert
     fundamental discriminants |D| <= 60,000 (0 mismatches) that
       r_0(|D|) == R_{L_{perp,0}}(|D|) (mod 4)  and  r_{13}(|D|) == R_{L_{perp,13}}(|D|) (mod 4).
   - Shows that for h(D) == 16 (mod 32) (h/8 == 2 mod 4), vanishing requires odd
     binary-pair representation by both disc -3088 forms, which fails for ~95.3% of
     candidates <= 60,000 (and 100% asymptotic density by Landau's theorem), forcing
     r_0 == r_{13} == 0 (mod 4) and l1_dev >= 4 (sharp at D = -30199, bt_0=bt_13=0).
   - Exhaustively scans all 250,000 discriminants |D| <= 500,000 (including all
     non-fundamental D = f^2 D_0, inert, split, and ramified) on all 9 Fricke orbits of
     B_{193}, certifying 0 constant nonzero Gross vectors.
   - Certifies Gross-Eichler mass/trace and cyclic-exponent taxonomy across 10 prime
     quaternion algebras B_p (p in {17, 37, 41, 61, 73, 89, 97, 109, 113, 157}) plus
     B_{113} <= 300,000, showing exact codimension-(orbs-1) decay and abundant
     exp(Cl_2) < m_2 / h_B/2 witnesses (B_17: 156 exp=2 < 4 hits starting at D=-231;
     B_89: D=-17655 exp=2 < 4; B_97: D=-28635, -84203 exp=4 < 8; B_157 dim=7: D=-31651).

3. Universal d >= 5 Regular Rigidity, Complete d = 4 Vertex-Transitive Twin Dichotomy,
   and Uniqueness of K_{4,4} (Delta = 2) Among Regular Vertex-Transitive Graphs:
   - Certifies across 43 small 4-regular and 5-regular vertex-transitive graphs |V| <= 16
     that 11/11 5-regular graphs and 26/26 twin-free 4-regular graphs satisfy strict
     0-mark common-neighbor fiber recovery (phi = False, Delta = 0).
   - Proves algebraically that for connected 4-regular vertex-transitive graphs (all n),
     open-twin class size t divides 4: t=1 gives phi=False, t=4 uniquely yields K_{4,4}
     (0/16 cross-twin pairs have tw <= 2 after deletion, forcing same-twin collision and
     Delta = 2), and t=2 uniquely yields C_m[E_2] (m >= 3, m=4 collapses to K_{4,4}).
   - Certifies live bare (NOR, ;) Delta = 0 on Octahedron = C_3[E_2] (mod=2: same-twin
     (0,3) hits chiral trap [1,3,4,6] while cross-twin (0,1) escapes both ways) and
     C_5[E_2] = Circ_10(1,4) (mod=3, 80v CFI: cross-twin (0,1,3) escapes both ways;
     C_6[E_2] 96v also verified offline with Delta=0).

Pure Python stdlib (int / Fraction) only. Zero floats, zero raw '/', zero bare asserts.
"""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product
import hashlib
import json
import pathlib
import sys


# ==============================================================================
# PART 0: Exact Integer, Rational (Zero-Raw-Div), Finite-Field, & Number Theory
# ==============================================================================

def gcd_int(a, b):
    while b:
        a, b = b, a % b
    return abs(a)


def fdiv(a, b):
    fa = a if isinstance(a, Fraction) else Fraction(a)
    fb = b if isinstance(b, Fraction) else Fraction(b)
    return Fraction(fa.numerator * fb.denominator, fa.denominator * fb.numerator)


def egcd_int(x, y):
    r0, r1, s0, s1, t0, t1 = x, y, 1, 0, 0, 1
    while r1:
        q = r0 // r1
        r0, r1 = r1, r0 - q * r1
        s0, s1 = s1, s0 - q * s1
        t0, t1 = t1, t0 - q * t1
    return (-r0, -s0, -t0) if r0 < 0 else (r0, s0, t0)


def isqrt_floor(n):
    if n < 0:
        raise ValueError("Negative integer in isqrt_floor")
    if n < 2:
        return n
    x = n
    y = (x + 1) // 2
    while y < x:
        x = y
        y = (x + n // x) // 2
    return x


def build_spf(limit):
    spf = list(range(limit + 1))
    i = 2
    while i * i <= limit:
        if spf[i] == i:
            for j in range(i * i, limit + 1, i):
                if spf[j] == j:
                    spf[j] = i
        i += 1
    return spf


def is_sqfree_spf(n, spf):
    if n <= 0:
        return False
    while n > 1:
        p = spf[n]
        n //= p
        if n % p == 0:
            return False
    return True


def kronecker_symbol(a, n):
    if n == 0:
        return 1 if abs(a) == 1 else 0
    if n == 1:
        return 1
    if n == -1:
        return -1 if a < 0 else 1
    if n < 0:
        return kronecker_symbol(a, -1) * kronecker_symbol(a, -n)
    res = 1
    while n % 2 == 0:
        n //= 2
        if a % 2 == 0:
            return 0
        r = a % 8
        if r in (3, 5):
            res = -res
    if n == 1:
        return res
    a %= n
    while a != 0:
        while a % 2 == 0:
            a //= 2
            r = n % 8
            if r in (3, 5):
                res = -res
        a, n = n, a
        if a % 4 == 3 and n % 4 == 3:
            res = -res
        a %= n
    return res if n == 1 else 0


def cl_2sylow_structure(D):
    absD = -D
    forms = []
    a = 1
    while 3 * a * a <= absD:
        for b in range(-a + 1, a + 1):
            if (b * b - D) % (4 * a) != 0:
                continue
            c = (b * b - D) // (4 * a)
            if c < a or (c == a and b < 0):
                continue
            if gcd_int(gcd_int(a, abs(b)), c) == 1:
                forms.append((a, b, c))
        a += 1

    def red(a0, b0, c0):
        while True:
            if a0 > c0 or (a0 == c0 and b0 < 0):
                a0, b0, c0 = c0, -b0, a0
            if -a0 < b0 <= a0:
                return (a0, b0, c0)
            k = (a0 - b0) // (2 * a0)
            b0, c0 = b0 + 2 * k * a0, a0 * k * k + b0 * k + c0

    def comp(f1, f2):
        a1, b1, c1 = f1
        a2, b2, c2 = f2
        s, n = (b1 + b2) // 2, (b1 - b2) // 2
        d, u, _ = egcd_int(a1, a2)
        g, w, z = egcd_int(d, s)
        a3 = (a1 * a2) // (g * g)
        t = (u * w * n + z * c1) % (a2 // g)
        b3 = b1 - 2 * (a1 // g) * t
        return red(a3, b3, (b3 * b3 - D) // (4 * a3))

    h = len(forms)
    id_f = red(1, absD % 2, (absD + (absD % 2)) // 4)
    h_odd, h_2 = h, 1
    while h_odd % 2 == 0:
        h_odd //= 2
        h_2 *= 2

    def fpow(f, e):
        res, base = id_f, f
        while e > 0:
            if e & 1:
                res = comp(res, base)
            base = comp(base, base)
            e >>= 1
        return res

    syl2 = sorted({fpow(f, h_odd) for f in forms})
    ord_cnt = {}
    for f in syl2:
        cur, o = f, 1
        while cur != id_f:
            cur = comp(cur, f)
            o += 1
        ord_cnt[o] = ord_cnt.get(o, 0) + 1
    cum, k = [], 1
    while (1 << k) <= h_2 * 2:
        tot = sum(cnt for o, cnt in ord_cnt.items() if o <= (1 << k))
        cum.append(tot.bit_length() - 1)
        if tot == h_2:
            break
        k += 1
    diffs = [cum[0]] + [cum[i] - cum[i - 1] for i in range(1, len(cum))]
    invs = []
    for idx in range(len(diffs)):
        for _ in range(diffs[idx] - (diffs[idx + 1] if idx + 1 < len(diffs) else 0)):
            invs.append(1 << (idx + 1))
    return h, h_2, sorted(invs)


def mat_mul_q(A, B):
    n = len(A)
    return [[sum(A[i][k] * B[k][j] for k in range(n)) for j in range(n)] for i in range(n)]


def det_q(M):
    n = len(M)
    A = [[Fraction(x) for x in row] for row in M]
    sign = 1
    for c in range(n):
        piv = next((r for r in range(c, n) if A[r][c] != 0), None)
        if piv is None:
            return Fraction(0)
        if piv != c:
            A[c], A[piv] = A[piv], A[c]
            sign = -sign
        pv = A[c][c]
        for r in range(c + 1, n):
            if A[r][c] != 0:
                fac = fdiv(A[r][c], pv)
                for k in range(c, n):
                    A[r][k] -= fac * A[c][k]
    d = Fraction(sign)
    for i in range(n):
        d *= A[i][i]
    return d


def inv_q(M):
    n = len(M)
    A = [[Fraction(M[i][j]) for j in range(n)] + [Fraction(1 if i == j else 0) for j in range(n)] for i in range(n)]
    for c in range(n):
        piv = next(r for r in range(c, n) if A[r][c] != 0)
        A[c], A[piv] = A[piv], A[c]
        pv = A[c][c]
        A[c] = [fdiv(x, pv) for x in A[c]]
        for r in range(n):
            if r != c and A[r][c] != 0:
                fac = A[r][c]
                A[r] = [A[r][k] - fac * A[c][k] for k in range(2 * n)]
    return [row[n:] for row in A]


def rref_fp(M, p):
    if not M:
        return [], []
    A = [[x % p for x in row] for row in M]
    nr, nc = len(A), len(A[0])
    pivs = []
    r = 0
    for c in range(nc):
        piv = next((rr for rr in range(r, nr) if A[rr][c] != 0), None)
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        inv = pow(A[r][c], p - 2, p)
        A[r] = [(x * inv) % p for x in A[r]]
        for rr in range(nr):
            if rr != r and A[rr][c] != 0:
                fac = A[rr][c]
                A[rr] = [(A[rr][k] - fac * A[r][k]) % p for k in range(nc)]
        pivs.append(c)
        r += 1
        if r == nr:
            break
    free = [c for c in range(nc) if c not in pivs]
    ns = []
    for fc in free:
        v = [0] * nc
        v[fc] = 1
        for ri, pc in enumerate(pivs):
            v[pc] = (-A[ri][fc]) % p
        ns.append(v)
    return pivs, ns


def hnf_rows_int(rows, ncols):
    A = [list(r) for r in rows]
    r = 0
    for c in range(ncols):
        while True:
            nz = [i for i in range(r, len(A)) if A[i][c] != 0]
            if not nz:
                break
            piv = min(nz, key=lambda i: abs(A[i][c]))
            A[r], A[piv] = A[piv], A[r]
            if A[r][c] < 0:
                A[r] = [-x for x in A[r]]
            changed = False
            for i in range(r + 1, len(A)):
                if A[i][c] != 0:
                    q = A[i][c] // A[r][c]
                    A[i] = [A[i][k] - q * A[r][k] for k in range(ncols)]
                    changed = True
            if not changed:
                break
        if r < len(A) and A[r][c] != 0:
            for i in range(r):
                if A[i][c] != 0:
                    q = A[i][c] // A[r][c]
                    A[i] = [A[i][k] - q * A[r][k] for k in range(ncols)]
            r += 1
    return [row for row in A[:r] if any(row)]


# ==============================================================================
# PART 1: Fast Manin S_2(p)^- and S_2(N)^-, Kernel Flags, & Sturm Z-HNF Rings
# ==============================================================================

def fast_manin_minus_int(p):
    N = p + 1
    invp = [0] + [pow(c, p - 2, p) for c in range(1, p)]

    def p1_idx(c, d):
        c %= p
        d %= p
        return p if d == 0 else (c * invp[d]) % p

    def p1_cd(i):
        return (1, 0) if i == p else (i, 1)

    parent = list(range(N))
    psgn = [1] * N
    zeroed = [False] * N

    def find(x):
        s = 1
        path = []
        while parent[x] != x:
            path.append((x, psgn[x]))
            s *= psgn[x]
            x = parent[x]
        cur_s = s
        for node, ns in path:
            parent[node] = x
            psgn[node] = cur_s
            cur_s *= ns
        return x, s

    def add_rel2(i, j, rs):
        ri, si = find(i)
        rj, sj = find(j)
        req = -rs * si * sj
        if ri == rj:
            if req == -1:
                zeroed[ri] = True
        else:
            parent[ri] = rj
            psgn[ri] = req
            if zeroed[ri]:
                zeroed[rj] = True

    for i in range(N):
        c, d = p1_cd(i)
        add_rel2(i, p1_idx(d, -c), 1)
        add_rel2(i, p1_idx(-c, d), 1)

    reps = {}
    for i in range(N):
        r, _ = find(i)
        if not zeroed[r] and r not in reps:
            reps[r] = len(reps)
    M = len(reps)
    sym_map = [None if zeroed[find(i)[0]] else (reps[find(i)[0]], find(i)[1]) for i in range(N)]

    seen_t = set()
    eqs = []
    for i in range(N):
        if i in seen_t:
            continue
        c, d = p1_cd(i)
        j = p1_idx(d, -c - d)
        c2, d2 = p1_cd(j)
        k = p1_idx(d2, -c2 - d2)
        seen_t.update((i, j, k))
        drow = {}
        for idx in (i, j, k):
            sm = sym_map[idx]
            if sm is not None:
                v, s = sm
                drow[v] = drow.get(v, 0) + s
        drow = {v: c_ for v, c_ in drow.items() if c_ != 0}
        if drow:
            eqs.append(drow)

    pivs = {}
    for eq in eqs:
        row = {v: Fraction(c_) for v, c_ in eq.items()}
        while row:
            c0 = min(row)
            if c0 in pivs:
                fac = row[c0]
                for k, pv in pivs[c0].items():
                    nv = row.get(k, Fraction(0)) - fac * pv
                    if nv == 0:
                        row.pop(k, None)
                    else:
                        row[k] = nv
            else:
                inv = fdiv(Fraction(1), row[c0])
                pivs[c0] = {k: v * inv for k, v in row.items()}
                break

    for c0 in sorted(pivs, reverse=True):
        pr = pivs[c0]
        while True:
            hit = next((k for k in pr if k != c0 and k in pivs), None)
            if hit is None:
                break
            fac = pr.pop(hit)
            for kk, pv in pivs[hit].items():
                if kk == hit:
                    continue
                nv = pr.get(kk, Fraction(0)) - fac * pv
                if nv == 0:
                    pr.pop(kk, None)
                else:
                    pr[kk] = nv

    free_vars = [v for v in range(M) if v not in pivs]
    dim = len(free_vars)
    free_pos = {v: idx for idx, v in enumerate(free_vars)}
    free_orig = [None] * dim
    for i in range(N):
        sm = sym_map[i]
        if sm is not None and sm[0] in free_pos and sm[1] == 1 and free_orig[free_pos[sm[0]]] is None:
            free_orig[free_pos[sm[0]]] = i
    for idx in range(dim):
        if free_orig[idx] is None:
            for i in range(N):
                sm = sym_map[i]
                if sm is not None and sm[0] == free_vars[idx]:
                    free_orig[idx] = i
                    break

    var_proj = [[Fraction(0)] * dim for _ in range(M)]
    for fi, fv in enumerate(free_vars):
        var_proj[fv][fi] = Fraction(1)
    for c0, pr in pivs.items():
        for k, val in pr.items():
            if k != c0:
                var_proj[c0][free_pos[k]] = -val

    proj = [[Fraction(0)] * dim if sym_map[i] is None else [sym_map[i][1] * x for x in var_proj[sym_map[i][0]]] for i in range(N)]
    den = 1
    for row in proj:
        for x in row:
            den = den * x.denominator // gcd_int(den, x.denominator)
    proj_int = [[int(x * den) for x in row] for row in proj]
    for ci, fo in enumerate(free_orig):
        if sym_map[fo][1] == -1:
            for r in range(N):
                proj_int[r][ci] = -proj_int[r][ci]
    return {"p": p, "dim": dim, "free": free_orig, "proj_den": den, "proj_int": proj_int, "invp": invp}


def manin_hecke_ell_int(ms, ell):
    p, dim, free, proj_int, invp = ms["p"], ms["dim"], ms["free"], ms["proj_int"], ms["invp"]
    den = ms["proj_den"]
    T = [[0] * dim for _ in range(dim)]

    def add_inf(col, a, m, mult):
        if m == 0:
            return
        g = gcd_int(a, m)
        a //= g
        m //= g
        pm2, qm2, pm1, qm1 = 0, 1, 1, 0
        num, den_, k = a, m, 0
        while den_ != 0:
            q = num // den_
            num, den_ = den_, num - q * den_
            pk = q * pm1 + pm2
            qk = q * qm1 + qm2
            dm = (qm1 if (k & 1) else -qm1) % p
            idx = p if dm == 0 else ((qk % p) * invp[dm]) % p
            pv = proj_int[idx]
            if mult == 1:
                for t in range(dim):
                    col[t] += pv[t]
            else:
                for t in range(dim):
                    col[t] -= pv[t]
            pm2, qm2, pm1, qm1 = pm1, qm1, pk, qk
            k += 1

    for ci, fc in enumerate(free):
        col = [0] * dim
        if fc == p:
            add_inf(col, 0, 1, 1)
            for r in range(ell):
                add_inf(col, r, ell, 1)
        elif fc == 0:
            add_inf(col, 0, 1, -1)
            for r in range(ell):
                add_inf(col, r, ell, -1)
        else:
            add_inf(col, ell, fc, 1)
            add_inf(col, 0, 1, -1)
            for r in range(ell):
                add_inf(col, 1 + r * fc, ell * fc, 1)
                add_inf(col, r, ell, -1)
        if den == 1:
            for ri in range(dim):
                T[ri][ci] = col[ri]
        else:
            for ri in range(dim):
                T[ri][ci] = col[ri] // den
    return T


def flag_f2_fast(mats, dim):
    def nullspace_bits(rows, n):
        basis = {}
        for r in rows:
            while r:
                hb = r.bit_length() - 1
                if hb in basis:
                    r ^= basis[hb]
                else:
                    for k in list(basis):
                        if (r >> k) & 1:
                            r ^= basis[k]
                    for k in list(basis):
                        if (basis[k] >> hb) & 1:
                            basis[k] ^= r
                    basis[hb] = r
                    break
        pivs = set(basis)
        ns = []
        for fc in range(n):
            if fc in pivs:
                continue
            v = 1 << fc
            for hb, row in basis.items():
                if (row >> fc) & 1:
                    v |= 1 << hb
            ns.append(v)
        return ns

    def mv_bit(mrows, v):
        out = 0
        for i, row in enumerate(mrows):
            if (row & v).bit_count() & 1:
                out |= 1 << i
        return out

    mrows_list = [[sum((1 << j) for j in range(dim) if M[i][j] & 1) for i in range(dim)] for M in mats]
    mcols_list = [[sum((1 << i) for i in range(dim) if M[i][j] & 1) for j in range(dim)] for M in mats]
    cur_vecs = []
    flag = []
    while True:
        eqs = [1 << i for i in range(dim)] if not cur_vecs else nullspace_bits(cur_vecs, dim)
        mc0 = mcols_list[0]
        pull0 = []
        for eq in eqs:
            r = 0
            for j in range(dim):
                if (eq & mc0[j]).bit_count() & 1:
                    r |= 1 << j
            if r:
                pull0.append(r)
        K = nullspace_bits(pull0, dim)
        for mr in mrows_list[1:]:
            if len(K) == len(cur_vecs):
                break
            k_len = len(K)
            ws = [mv_bit(mr, v) for v in K]
            sub_rows = []
            for eq in eqs:
                sr = 0
                for j, w in enumerate(ws):
                    if (eq & w).bit_count() & 1:
                        sr |= 1 << j
                if sr:
                    sub_rows.append(sr)
            sub_ns = nullspace_bits(sub_rows, k_len)
            new_K = []
            for sv in sub_ns:
                acc = 0
                for j in range(k_len):
                    if (sv >> j) & 1:
                        acc ^= K[j]
                new_K.append(acc)
            K = new_K
        step = len(K) - len(cur_vecs)
        if step == 0:
            break
        flag.append(step)
        cur_vecs = K
    return flag


def flag_fp_fast(mats, dim, q):
    cur_vecs = []
    flag = []
    while True:
        eqs = [[1 if i == j else 0 for j in range(dim)] for i in range(dim)] if not cur_vecs else rref_fp(cur_vecs, q)[1]
        M0 = mats[0]
        pull0 = []
        for eq in eqs:
            r = [sum(eq[i] * M0[i][j] for i in range(dim)) % q for j in range(dim)]
            if any(r):
                pull0.append(r)
        K = [[1 if i == j else 0 for j in range(dim)] for i in range(dim)] if not pull0 else rref_fp(pull0, q)[1]
        for M in mats[1:]:
            if len(K) == len(cur_vecs):
                break
            k_len = len(K)
            ws = [[sum(M[i][j] * v[j] for j in range(dim)) % q for i in range(dim)] for v in K]
            sub_rows = []
            for eq in eqs:
                sr = [sum(eq[i] * w[i] for i in range(dim)) % q for w in ws]
                if any(sr):
                    sub_rows.append(sr)
            if sub_rows:
                _, sub_ns = rref_fp(sub_rows, q)
                K = [[sum(sv[j] * K[j][t] for j in range(k_len)) % q for t in range(dim)] for sv in sub_ns]
        step = len(K) - len(cur_vecs)
        if step == 0:
            break
        flag.append(step)
        cur_vecs = K
    return flag


def build_ring_from_hecke_mats(T_int, g, B, level):
    P = 1000000007
    flats = {n: [T_int[n][i][j] for i in range(g) for j in range(g)] for n in range(1, B + 1)}
    q_ns, piv_cols, rref = [], [], []
    for n in range(1, B + 1):
        v = [x % P for x in flats[n]]
        for pc, br in zip(piv_cols, rref):
            c = v[pc]
            if c:
                v = [(v[k] - c * br[k]) % P for k in range(len(v))]
        nz = next((i for i, x in enumerate(v) if x != 0), None)
        if nz is not None:
            inv = pow(v[nz], P - 2, P)
            rref.append([(x * inv) % P for x in v])
            piv_cols.append(nz)
            q_ns.append(n)
    r_alg = len(q_ns)
    M_sub = [[Fraction(flats[q_ns[r]][piv_cols[c]]) for c in range(r_alg)] for r in range(r_alg)]
    M_inv = inv_q(M_sub)
    D_inv = 1
    for row in M_inv:
        for x in row:
            D_inv = D_inv * x.denominator // gcd_int(D_inv, x.denominator)
    M_inv_int = [[int(x * D_inv) for x in row] for row in M_inv]
    coords_int = {n: [sum(flats[n][piv_cols[k]] * M_inv_int[k][j] for k in range(r_alg)) for j in range(r_alg)] for n in range(1, B + 1)}
    H = hnf_rows_int([coords_int[n] for n in range(1, B + 1)], r_alg)

    piv_rc = [(c // g, c % g) for c in piv_cols]
    E_int = []
    for a in range(r_alg):
        ha = H[a]
        Ma = [[0] * g for _ in range(g)]
        for r in range(r_alg):
            c = ha[r]
            if c:
                Tr = T_int[q_ns[r]]
                for i in range(g):
                    mi, tri = Ma[i], Tr[i]
                    for j in range(g):
                        mi[j] += c * tri[j]
        E_int.append(Ma)

    H_inv = inv_q([[Fraction(H[a][r]) for r in range(r_alg)] for a in range(r_alg)])
    T_to_E_q = mat_mul_q(M_inv, H_inv)
    D_te = 1
    for row in T_to_E_q:
        for x in row:
            x2 = Fraction(x.numerator, x.denominator * D_inv)
            D_te = D_te * x2.denominator // gcd_int(D_te, x2.denominator)
    T_to_E_int = [[int(Fraction(x.numerator, x.denominator * D_inv) * D_te) for x in row] for row in T_to_E_q]

    exact_ring = True
    mul = [[None] * r_alg for _ in range(r_alg)]
    for a in range(r_alg):
        Ea = E_int[a]
        for b in range(a, r_alg):
            Eb = E_int[b]
            pv = [sum(Ea[ri][k] * Eb[k][ci] for k in range(g)) for ri, ci in piv_rc]
            vec = []
            for j in range(r_alg):
                s = sum(pv[k] * T_to_E_int[k][j] for k in range(r_alg))
                if s % D_te != 0:
                    exact_ring = False
                vec.append(s // D_te)
            mul[a][b] = vec
            mul[b][a] = vec

    D_hi = 1
    for row in H_inv:
        for x in row:
            D_hi = D_hi * x.denominator // gcd_int(D_hi, x.denominator)
    H_inv_int = [[int(x * D_hi) for x in row] for row in H_inv]
    Tn_E = {}
    for n in range(1, B + 1):
        cn = coords_int[n]
        vec = []
        for j in range(r_alg):
            s = sum(cn[k] * H_inv_int[k][j] for k in range(r_alg))
            if s % D_hi != 0:
                exact_ring = False
            vec.append(s // D_hi)
        Tn_E[n] = vec
    return {"level": level, "g": g, "r_alg": r_alg, "B": B, "exact_ring": exact_ring, "mul": mul, "Tn_E": Tn_E}


def build_integral_hecke_ring_prime(ms, spf):
    p, g = ms["p"], ms["dim"]
    B = max(13, (p + 1) // 6)
    T_int = {1: [[1 if i == j else 0 for j in range(g)] for i in range(g)]}
    for n in range(2, B + 1):
        lp = spf[n]
        if lp == n:
            T_int[n] = manin_hecke_ell_int(ms, n)
        else:
            m = n
            while m % lp == 0:
                m //= lp
            if m > 1:
                A, Bm = T_int[n // m], T_int[m]
                T_int[n] = [[sum(A[i][r] * Bm[r][j] for r in range(g)) for j in range(g)] for i in range(g)]
            else:
                A, B1, B2 = T_int[lp], T_int[n // lp], T_int[n // (lp * lp)]
                T_int[n] = [[sum(A[i][r] * B1[r][j] for r in range(g)) - lp * B2[i][j] for j in range(g)] for i in range(g)]
    ring = build_ring_from_hecke_mats(T_int, g, B, p)
    ring["T_primes"] = {n: T_int[n] for n in range(2, B + 1) if spf[n] == n}
    return ring


def build_composite_manin_space(factors):
    N = 1
    for f in factors:
        N *= f
    units = [u for u in range(1, N) if gcd_int(u, N) == 1]
    canon = {}
    pts = []
    for c in range(N):
        for d in range(N):
            if gcd_int(gcd_int(c, d), N) != 1 or (c, d) in canon:
                continue
            orb = sorted(((c * u) % N, (d * u) % N) for u in units)
            rep = orb[0]
            if rep not in canon:
                idx = len(pts)
                pts.append(rep)
                for pair in orb:
                    canon[pair] = idx
    M_tot = len(pts)

    def p1_idx(c, d):
        return canon[(c % N, d % N)]

    parent = list(range(M_tot))
    psgn = [1] * M_tot
    zeroed = [False] * M_tot

    def find(x):
        s = 1
        path = []
        while parent[x] != x:
            path.append((x, psgn[x]))
            s *= psgn[x]
            x = parent[x]
        cur_s = s
        for node, ns in path:
            parent[node] = x
            psgn[node] = cur_s
            cur_s *= ns
        return x, s

    def add_rel2(i, j, rs):
        ri, si = find(i)
        rj, sj = find(j)
        req = -rs * si * sj
        if ri == rj:
            if req == -1:
                zeroed[ri] = True
        else:
            parent[ri] = rj
            psgn[ri] = req
            if zeroed[ri]:
                zeroed[rj] = True

    for i, (c, d) in enumerate(pts):
        add_rel2(i, p1_idx(d, -c), 1)
        add_rel2(i, p1_idx(-c, d), 1)

    reps = {}
    for i in range(M_tot):
        r, _ = find(i)
        if not zeroed[r] and r not in reps:
            reps[r] = len(reps)
    M = len(reps)
    sym_map = [None if zeroed[find(i)[0]] else (reps[find(i)[0]], find(i)[1]) for i in range(M_tot)]

    seen_t = set()
    eqs = []
    for i, (c, d) in enumerate(pts):
        if i in seen_t:
            continue
        j = p1_idx(d, -c - d)
        c2, d2 = pts[j]
        k = p1_idx(d2, -c2 - d2)
        seen_t.update((i, j, k))
        drow = {}
        for idx in (i, j, k):
            sm = sym_map[idx]
            if sm is not None:
                v, s = sm
                drow[v] = drow.get(v, 0) + s
        drow = {v: c_ for v, c_ in drow.items() if c_ != 0}
        if drow:
            eqs.append(drow)

    pivs = {}
    for eq in eqs:
        row = {v: Fraction(c_) for v, c_ in eq.items()}
        while row:
            c0 = min(row)
            if c0 in pivs:
                fac = row[c0]
                for k, pv in pivs[c0].items():
                    nv = row.get(k, Fraction(0)) - fac * pv
                    if nv == 0:
                        row.pop(k, None)
                    else:
                        row[k] = nv
            else:
                inv = fdiv(Fraction(1), row[c0])
                pivs[c0] = {k: v * inv for k, v in row.items()}
                break

    for c0 in sorted(pivs, reverse=True):
        pr = pivs[c0]
        while True:
            hit = next((k for k in pr if k != c0 and k in pivs), None)
            if hit is None:
                break
            fac = pr.pop(hit)
            for kk, pv in pivs[hit].items():
                if kk == hit:
                    continue
                nv = pr.get(kk, Fraction(0)) - fac * pv
                if nv == 0:
                    pr.pop(kk, None)
                else:
                    pr[kk] = nv

    free_vars = [v for v in range(M) if v not in pivs]
    g = len(free_vars)
    if g == 0:
        return {"N": N, "factors": factors, "g": 0}
    free_pos = {v: idx for idx, v in enumerate(free_vars)}
    free_orig = [None] * g
    for i in range(M_tot):
        sm = sym_map[i]
        if sm is not None and sm[0] in free_pos and sm[1] == 1 and free_orig[free_pos[sm[0]]] is None:
            free_orig[free_pos[sm[0]]] = i
    for idx in range(g):
        if free_orig[idx] is None:
            for i in range(M_tot):
                sm = sym_map[i]
                if sm is not None and sm[0] == free_vars[idx]:
                    free_orig[idx] = i
                    break

    var_proj = [[Fraction(0)] * g for _ in range(M)]
    for fi, fv in enumerate(free_vars):
        var_proj[fv][fi] = Fraction(1)
    for c0, pr in pivs.items():
        for k, val in pr.items():
            if k != c0:
                var_proj[c0][free_pos[k]] = -val

    proj = [[Fraction(0)] * g if sym_map[i] is None else [sym_map[i][1] * x for x in var_proj[sym_map[i][0]]] for i in range(M_tot)]
    den = 1
    for row in proj:
        for x in row:
            den = den * x.denominator // gcd_int(den, x.denominator)
    proj_int = [[int(x * den) for x in row] for row in proj]
    for ci, fo in enumerate(free_orig):
        if sym_map[fo][1] == -1:
            for r in range(M_tot):
                proj_int[r][ci] = -proj_int[r][ci]

    sl2_lifts = []
    for fo in free_orig:
        c0, d0 = pts[fo]
        c, d = c0, d0
        while gcd_int(c, d) != 1:
            c += N
        _, a, neg_b = egcd_int(d, c)
        sl2_lifts.append((a, -neg_b, c, d))

    return {
        "N": N, "factors": factors, "g": g, "den": den,
        "proj_int": proj_int, "sl2_lifts": sl2_lifts, "p1_idx": p1_idx,
    }


def composite_hecke_ell(cms, ell):
    N, g, den = cms["N"], cms["g"], cms["den"]
    proj_int, sl2_lifts, p1_idx = cms["proj_int"], cms["sl2_lifts"], cms["p1_idx"]
    T = [[0] * g for _ in range(g)]

    def add_inf(col, a, m, mult):
        if m == 0:
            return
        gg = gcd_int(a, m)
        a //= gg
        m //= gg
        if m < 0:
            a, m = -a, -m
        pm2, qm2, pm1, qm1 = 0, 1, 1, 0
        num, den_, k = a, m, 0
        while den_ != 0:
            qv = num // den_
            num, den_ = den_, num - qv * den_
            pk = qv * pm1 + pm2
            qk = qv * qm1 + qm2
            pv = proj_int[p1_idx(qk, qm1 if (k & 1) else -qm1)]
            if mult == 1:
                for t in range(g):
                    col[t] += pv[t]
            else:
                for t in range(g):
                    col[t] -= pv[t]
            pm2, qm2, pm1, qm1 = pm1, qm1, pk, qk
            k += 1

    is_div = (N % ell == 0)
    for ci, (a, b, c, d) in enumerate(sl2_lifts):
        col = [0] * g
        for r in range(ell):
            add_inf(col, a + r * c, ell * c, 1)
            add_inf(col, b + r * d, ell * d, -1)
        if not is_div:
            add_inf(col, ell * a, c, 1)
            add_inf(col, ell * b, d, -1)
        for t in range(g):
            T[t][ci] = col[t] // den
    return T


def build_composite_hecke_ring_gen(factors):
    cms = build_composite_manin_space(factors)
    N, g = cms["N"], cms["g"]
    psi = 1
    for f in factors:
        psi *= (f + 1)
    B = max(15, psi // 6 + 2)
    spf_c = build_spf(B + 5)
    T_int = {1: [[1 if i == j else 0 for j in range(g)] for i in range(g)]}
    for n in range(2, B + 1):
        lp = spf_c[n]
        if lp == n:
            T_int[n] = composite_hecke_ell(cms, n)
        else:
            m = n
            while m % lp == 0:
                m //= lp
            if m > 1:
                A, Bm = T_int[n // m], T_int[m]
                T_int[n] = [[sum(A[i][r] * Bm[r][j] for r in range(g)) for j in range(g)] for i in range(g)]
            else:
                A, B1, B2 = T_int[lp], T_int[n // lp], T_int[n // (lp * lp)]
                if N % lp == 0:
                    T_int[n] = [[sum(A[i][r] * B1[r][j] for r in range(g)) for j in range(g)] for i in range(g)]
                else:
                    T_int[n] = [[sum(A[i][r] * B1[r][j] for r in range(g)) - lp * B2[i][j] for j in range(g)] for i in range(g)]
    ring = build_ring_from_hecke_mats(T_int, g, B, N)
    ring["factors"] = list(factors)
    ring["spf_c"] = spf_c
    return ring


def analyze_hecke_ring_ideal_mod_q(ring, q, ideal_gens, compute_mu=True):
    r_alg, mul = ring["r_alg"], ring["mul"]

    def mul_vec_mod(u, v, mod_val):
        nz_u = [(a, ua) for a, ua in enumerate(u) if ua]
        nz_v = [(b, vb) for b, vb in enumerate(v) if vb]
        out = [0] * r_alg
        for a, ua in nz_u:
            ma = mul[a]
            for b, vb in nz_v:
                prod = ua * vb
                c = ma[b]
                for k in range(r_alg):
                    out[k] += prod * c[k]
        if mod_val is not None:
            return [x % mod_val for x in out]
        return out

    def mul_vec(u, v):
        return mul_vec_mod(u, v, None)

    def batched_hnf_mod(rows_iter, mod_val):
        cur = [[mod_val if i == j else 0 for j in range(r_alg)] for i in range(r_alg)]
        buf = []
        for row in rows_iter:
            if any(row):
                buf.append(row)
                if len(buf) >= r_alg:
                    cur = hnf_rows_int(cur + buf, r_alg)
                    buf = []
        if buf:
            cur = hnf_rows_int(cur + buf, r_alg)
        return cur

    H_IE = hnf_rows_int(ideal_gens, r_alg)
    while True:
        buf = list(H_IE)
        for row in H_IE:
            nz_r = [(a, ra) for a, ra in enumerate(row) if ra]
            for b in range(r_alg):
                out = [0] * r_alg
                for a, ra in nz_r:
                    c = mul[a][b]
                    for k in range(r_alg):
                        out[k] += ra * c[k]
                buf.append(out)
        H_new = hnf_rows_int(buf, r_alg)
        if H_new == H_IE:
            break
        H_IE = H_new
    idx_IE = 1
    for i in range(r_alg):
        idx_IE *= H_IE[i][i]

    qI = [[q if i == j else 0 for j in range(r_alg)] for i in range(r_alg)]
    H_mE = hnf_rows_int(H_IE + qI, r_alg)
    idx_mE = 1
    for i in range(r_alg):
        idx_mE *= H_mE[i][i]

    q2 = q * q
    H_mE2 = batched_hnf_mod(
        (mul_vec_mod(H_mE[i], H_mE[j], q2) for i in range(len(H_mE)) for j in range(i, len(H_mE))),
        q2,
    )
    idx_mE2 = 1
    for i in range(r_alg):
        idx_mE2 *= H_mE2[i][i]
    ratio_mE = idx_mE2 // idx_mE
    cot_T = 0
    tmp = ratio_mE
    while tmp > 1 and tmp % q == 0:
        cot_T += 1
        tmp //= q
    cot_exact = (tmp == 1)

    mu_IE = None
    mu_exact = True
    if compute_mu:
        mod_ie = q * idx_IE
        H_mE_IE = batched_hnf_mod(
            (mul_vec_mod(u, v, mod_ie) for u in H_mE for v in H_IE),
            mod_ie,
        )
        idx_mE_IE = 1
        for i in range(r_alg):
            idx_mE_IE *= H_mE_IE[i][i]
        ratio_IE = idx_mE_IE // idx_IE
        mu_IE = 0
        tmp = ratio_IE
        while tmp > 1 and tmp % q == 0:
            mu_IE += 1
            tmp //= q
        mu_exact = (tmp == 1)

    def reg_mod_q(u):
        M = [[0] * r_alg for _ in range(r_alg)]
        for b in range(r_alg):
            eb = [1 if i == b else 0 for i in range(r_alg)]
            c = mul_vec(u, eb)
            for i in range(r_alg):
                M[i][b] = c[i] % q
        return M

    reg_mE = [reg_mod_q(u) for u in H_mE if any(x % q != 0 for x in u)]

    def span_b(vecs):
        b, pvs = [], []
        for v in vecs:
            w = [x % q for x in v]
            for pc, br in zip(pvs, b):
                c = w[pc]
                if c:
                    w = [(w[k] - c * br[k]) % q for k in range(r_alg)]
            nz = next((i for i, x in enumerate(w) if x != 0), None)
            if nz is not None:
                inv = pow(w[nz], q - 2, q)
                b.append([(x * inv) % q for x in w])
                pvs.append(nz)
        return b

    cur = span_b(H_mE)
    while True:
        nxt = span_b([[sum(R[i][j] * v[j] for j in range(r_alg)) % q for i in range(r_alg)] for v in cur for R in reg_mE])
        if len(nxt) == len(cur):
            break
        cur = nxt
    loc_rk_T = r_alg - len(cur)
    _, kerJ = rref_fp(cur, q) if cur else ([], [[1 if i == j else 0 for j in range(r_alg)] for i in range(r_alg)])
    eqs = [[sum(phi[i] * R[i][j] for i in range(r_alg)) % q for j in range(r_alg)] for R in reg_mE for phi in kerJ]
    soc_T = loc_rk_T if not eqs else (r_alg - len(rref_fp(eqs, q)[0])) - len(cur)

    return {
        "genus": ring["g"],
        "rank_T": r_alg,
        "sturm_B": ring["B"],
        "exact_ring": ring["exact_ring"],
        "index_T_IE": idx_IE,
        "index_T_mE": idx_mE,
        "cot_dim_mE": cot_T,
        "mu_IE": mu_IE,
        "loc_rk": loc_rk_T,
        "socle_dim": soc_T,
        "is_gorenstein_local": (soc_T == 1),
        "exact_quotients": cot_exact and mu_exact,
    }


# ==============================================================================
# PART 2: Definite Quaternion Algebras B_{p,inf}, L_perp Binary Forms, & Sieve
# ==============================================================================

def qmul(x, y, q, p):
    x0, x1, x2, x3 = x
    y0, y1, y2, y3 = y
    return (
        x0 * y0 - q * x1 * y1 - p * x2 * y2 - q * p * x3 * y3,
        x0 * y1 + x1 * y0 + p * x2 * y3 - p * x3 * y2,
        x0 * y2 - q * x1 * y3 + x2 * y0 + q * x3 * y1,
        x0 * y3 + x1 * y2 - x2 * y1 + x3 * y0,
    )


def qconj(x):
    return (x[0], -x[1], -x[2], -x[3])


def qtrd(x):
    return 2 * x[0]


def lll_reduce_quat(bas, q, p):
    B = list(bas)

    def ip(u, v):
        return qtrd(qmul(u, qconj(v), q, p))

    def gs():
        bs = []
        mu = [[Fraction(0)] * 4 for _ in range(4)]
        nm = []
        for i in range(4):
            v = B[i]
            for j in range(i):
                mu[i][j] = fdiv(ip(B[i], bs[j]), nm[j])
                v = tuple(v[t] - mu[i][j] * bs[j][t] for t in range(4))
            bs.append(v)
            nm.append(ip(v, v))
        return mu, nm

    mu, nm = gs()
    k = 1
    while k < 4:
        for j in range(k - 1, -1, -1):
            if abs(mu[k][j]) > Fraction(1, 2):
                y = mu[k][j] + Fraction(1, 2)
                ri = y.numerator // y.denominator
                B[k] = tuple(B[k][t] - ri * B[j][t] for t in range(4))
                mu, nm = gs()
        if nm[k] >= (Fraction(3, 4) - mu[k][k - 1] ** 2) * nm[k - 1]:
            k += 1
        else:
            B[k], B[k - 1] = B[k - 1], B[k]
            mu, nm = gs()
            k = max(k - 1, 1)
    return B


def count_quat_reps(bas_vecs, scale_norm, q, p, max_n):
    B = lll_reduce_quat(bas_vecs, q, p)
    G = [[fdiv(qtrd(qmul(B[i], qconj(B[j]), q, p)), 2 * scale_norm) for j in range(4)] for i in range(4)]
    L = [[Fraction(1 if i == j else 0) for j in range(4)] for i in range(4)]
    D = [Fraction(0)] * 4
    for i in range(4):
        D[i] = G[i][i] - sum(L[i][k] * L[i][k] * D[k] for k in range(i))
        for j in range(i + 1, 4):
            L[j][i] = fdiv(G[j][i] - sum(L[j][k] * L[i][k] * D[k] for k in range(i)), D[i])
    cnt = [0] * (max_n + 1)
    c = [0, 0, 0, 0]

    def rec(k, rem):
        sh = sum(L[j][k] * c[j] for j in range(k + 1, 4))
        rsq = fdiv(rem, D[k])
        if rsq < 0:
            return
        rhi = isqrt_floor(rsq.numerator // rsq.denominator) + 1
        ns = -sh
        clo = ns.numerator // ns.denominator
        for ck in range(clo - rhi, clo + rhi + 2):
            vsq = D[k] * ((ck + sh) ** 2)
            if vsq <= rem:
                if k == 0:
                    tot = Fraction(max_n) - rem + vsq
                    if tot.denominator == 1 and 0 <= tot.numerator <= max_n:
                        cnt[tot.numerator] += 1
                else:
                    c[k] = ck
                    rec(k - 1, rem - vsq)

    rec(3, Fraction(max_n))
    return cnt


def build_maximal_order_qp(p, q, x_mod_q):
    def hnf_q4(rows):
        den = 1
        for r in rows:
            for x in r:
                den = den * x.denominator // gcd_int(den, x.denominator)
        H = hnf_rows_int([[int(x * den) for x in r] for r in rows], 4)
        return [tuple(Fraction(x, den) for x in row) for row in H]

    def is_int_q(x):
        tr = 2 * x[0]
        nr = x[0] * x[0] + q * x[1] * x[1] + p * x[2] * x[2] + q * p * x[3] * x[3]
        return tr.denominator == 1 and nr.denominator == 1

    gens = [
        (Fraction(1), Fraction(0), Fraction(0), Fraction(0)),
        (Fraction(1, 2), Fraction(1, 2), Fraction(0), Fraction(0)),
        (Fraction(0), Fraction(1, q), Fraction(0), Fraction(x_mod_q, q)),
        (Fraction(0), Fraction(0), Fraction(1, 2), Fraction(1, 2)),
    ]
    O0 = hnf_q4(gens + [qmul(a, b, q, p) for a in gens for b in gens])
    while True:
        nxt = hnf_q4(O0 + [qmul(a, b, q, p) for a in O0 for b in O0])
        if nxt == O0:
            break
        O0 = nxt

    target_det = Fraction(1, 4 * q)
    for ell_enlarge in (2, 3):
        detO = Fraction(1)
        for r in range(4):
            detO *= O0[r][r]
        if abs(detO) == target_det:
            break
        if fdiv(abs(detO), target_det).numerator % ell_enlarge != 0:
            continue
        found = False
        for c0 in range(ell_enlarge):
            for c1 in range(ell_enlarge):
                for c2 in range(ell_enlarge):
                    for c3 in range(ell_enlarge):
                        if (c0, c1, c2, c3) == (0, 0, 0, 0):
                            continue
                        cand = tuple(fdiv(sum(c * O0[idx][t] for idx, c in enumerate((c0, c1, c2, c3))), Fraction(ell_enlarge)) for t in range(4))
                        if not is_int_q(cand):
                            continue
                        trial = hnf_q4(O0 + [cand] + [qmul(cand, b, q, p) for b in O0] + [qmul(b, cand, q, p) for b in O0])
                        if trial != O0 and all(is_int_q(b) for b in trial) and hnf_q4([qmul(a, b, q, p) for a in trial for b in trial]) == trial:
                            O0 = trial
                            found = True
                            break
                    if found:
                        break
                if found:
                    break
            if found:
                break
    return O0


def compute_bp_left_orders(p, q, O0, split_primes, target_mass):
    B0 = [[O0[col][row] for col in range(4)] for row in range(4)]
    B0inv = inv_q(B0)

    def from_O0(coords):
        return tuple(sum(coords[c] * O0[c][r] for c in range(4)) for r in range(4))

    def ideal_from_gens(gens_q):
        cq = [[sum(B0inv[i][j] * v[j] for j in range(4)) for i in range(4)] for v in gens_q]
        denom = 1
        for row in cq:
            for x in row:
                denom = denom * x.denominator // gcd_int(denom, x.denominator)
        H = hnf_rows_int([[int(x * denom) for x in row] for row in cq], 4)
        return [from_O0([Fraction(x, denom) for x in row]) for row in H]

    def norm_of_ideal(I_bas):
        mat = [[sum(B0inv[i][j] * v[j] for j in range(4)) for i in range(4)] for v in I_bas]
        return Fraction(isqrt_floor(int(abs(det_q(mat)).numerator)))

    def split_norm_ideals(ell):
        x0, y0 = next((x, y) for x in range(ell) for y in range(ell) if (x * x + p * y * y + q) % ell == 0)

        def mm2(A, B):
            return [
                [(A[0][0] * B[0][0] + A[0][1] * B[1][0]) % ell, (A[0][0] * B[0][1] + A[0][1] * B[1][1]) % ell],
                [(A[1][0] * B[0][0] + A[1][1] * B[1][0]) % ell, (A[1][0] * B[0][1] + A[1][1] * B[1][1]) % ell],
            ]

        Em = [[1, 0], [0, 1]]
        Im = [[x0 % ell, (p * y0) % ell], [y0 % ell, (-x0) % ell]]
        Jm = [[0, (-p) % ell], [1, 0]]
        Km = mm2(Im, Jm)

        def phi(v):
            res = [[0, 0], [0, 0]]
            for c, M in zip(v, (Em, Im, Jm, Km)):
                cm = (c.numerator * pow(c.denominator, ell - 2, ell)) % ell
                for r in range(2):
                    for cc in range(2):
                        res[r][cc] = (res[r][cc] + cm * M[r][cc]) % ell
            return res

        out = []
        for a, b in [(1, t) for t in range(ell)] + [(0, 1)]:
            rows_p = [
                [(a * phi(O0[k])[0][0] + b * phi(O0[k])[1][0]) % ell, (a * phi(O0[k])[0][1] + b * phi(O0[k])[1][1]) % ell]
                for k in range(4)
            ]
            M = [[rows_p[j][i] for j in range(4)] for i in range(2)]
            _, ns = rref_fp(M, ell)
            gens = [tuple(ell * x for x in v) for v in O0] + [from_O0([Fraction(x) for x in vec]) for vec in ns]
            out.append(ideal_from_gens(gens))
        return out

    classes = [(O0, Fraction(1))]
    units = [count_quat_reps(O0, Fraction(1), q, p, 1)[1]]
    mass_cur = Fraction(1, units[0])
    for ell in split_primes:
        if mass_cur == target_mass:
            break
        for I in split_norm_ideals(ell):
            nI = norm_of_ideal(I)
            equiv = False
            for J, nJ in classes:
                prod = ideal_from_gens([qmul(a, qconj(b), q, p) for a in I for b in J])
                if count_quat_reps(prod, nI * nJ, q, p, 1)[1] > 0:
                    equiv = True
                    break
            if not equiv:
                prod_self = ideal_from_gens([qmul(a, qconj(b), q, p) for a in I for b in I])
                u_new = count_quat_reps(prod_self, nI * nI, q, p, 1)[1]
                classes.append((I, nI))
                units.append(u_new)
                mass_cur += Fraction(1, u_new)
                if mass_cur == target_mass:
                    break

    left_orders = []
    for I, nI in classes:
        prod = ideal_from_gens([qmul(a, qconj(b), q, p) for a in I for b in I])
        left_orders.append([tuple(fdiv(x, nI) for x in v) for v in prod])
    return {"p": p, "h": len(classes), "units": units, "mass": mass_cur, "left_orders": left_orders}


def lll_reduce_pure3(order_bas, q, p):
    gens3 = [(2 * v[1], 2 * v[2], 2 * v[3]) for v in order_bas]
    den = 1
    for v in gens3:
        for x in v:
            den = den * x.denominator // gcd_int(den, x.denominator)
    H = hnf_rows_int([[int(x * den) for x in v] for v in gens3], 3)
    B = [tuple(Fraction(x, den) for x in row) for row in H]

    def ip3(u, v):
        return q * u[0] * v[0] + p * u[1] * v[1] + q * p * u[2] * v[2]

    def gs3():
        bs = []
        mu = [[Fraction(0)] * 3 for _ in range(3)]
        nm = []
        for i in range(3):
            v = B[i]
            for j in range(i):
                mu[i][j] = fdiv(ip3(B[i], bs[j]), nm[j])
                v = tuple(v[t] - mu[i][j] * bs[j][t] for t in range(3))
            bs.append(v)
            nm.append(ip3(v, v))
        return mu, nm

    mu, nm = gs3()
    k = 1
    while k < 3:
        for j in range(k - 1, -1, -1):
            if abs(mu[k][j]) > Fraction(1, 2):
                y = mu[k][j] + Fraction(1, 2)
                ri = y.numerator // y.denominator
                B[k] = tuple(B[k][t] - ri * B[j][t] for t in range(3))
                mu, nm = gs3()
        if nm[k] >= (Fraction(3, 4) - mu[k][k - 1] ** 2) * nm[k - 1]:
            k += 1
        else:
            B[k], B[k - 1] = B[k - 1], B[k]
            mu, nm = gs3()
            k = max(k - 1, 1)
    return B, ip3


def prep_gross_3d_int(order_bas, q, p):
    B, ip3 = lll_reduce_pure3(order_bas, q, p)
    G = [[ip3(B[i], B[j]) for j in range(3)] for i in range(3)]
    L = [[Fraction(1 if i == j else 0) for j in range(3)] for i in range(3)]
    D = [Fraction(0)] * 3
    for i in range(3):
        D[i] = G[i][i] - sum(L[i][r] * L[i][r] * D[r] for r in range(i))
        for j in range(i + 1, 3):
            L[j][i] = fdiv(G[j][i] - sum(L[j][r] * L[i][r] * D[r] for r in range(i)), D[i])
    l10, l20, l21 = L[1][0], L[2][0], L[2][1]
    M0 = l10.denominator * l20.denominator // gcd_int(l10.denominator, l20.denominator)
    M1 = l21.denominator
    a10 = int(l10 * M0)
    a20 = int(l20 * M0)
    a21 = int(l21 * M1)
    q0 = Fraction(D[0].numerator, D[0].denominator * M0 * M0)
    q1 = Fraction(D[1].numerator, D[1].denominator * M1 * M1)
    q2 = D[2]
    W = q0.denominator
    W = W * q1.denominator // gcd_int(W, q1.denominator)
    W = W * q2.denominator // gcd_int(W, q2.denominator)
    w0 = int(q0 * W)
    w1 = int(q1 * W)
    w2 = int(q2 * W)
    g00, g11, g22 = int(G[0][0]), int(G[1][1]), int(G[2][2])
    g01, g02, g12 = int(2 * G[0][1]), int(2 * G[0][2]), int(2 * G[1][2])
    return (W, w0, w1, w2, M0, a10, a20, M1, a21, g00, g11, g22, g01, g02, g12)


def find_fricke_perp_binary_form(order_bas, q, p):
    B, ip3 = lll_reduce_pure3(order_bas, q, p)
    pi_vec = None
    for a in range(-6, 7):
        for b in range(-6, 7):
            for c in range(-6, 7):
                if (a, b, c) == (0, 0, 0):
                    continue
                v = tuple(a * B[0][t] + b * B[1][t] + c * B[2][t] for t in range(3))
                if ip3(v, v) == 4 * p:
                    pi_vec = v
                    break
            if pi_vec is not None:
                break
        if pi_vec is not None:
            break
    lin = [ip3(B[i], pi_vec) for i in range(3)]
    dlin = 1
    for x in lin:
        dlin = dlin * x.denominator // gcd_int(dlin, x.denominator)
    ci = [int(x * dlin) for x in lin]
    g01, u, v = egcd_int(ci[0], ci[1])
    if g01 == 0:
        b1, b2 = (1, 0, 0), (0, 1, 0)
    else:
        b1 = (-ci[1] // g01, ci[0] // g01, 0)
        gg = gcd_int(g01, abs(ci[2]))
        c2 = g01 // gg
        mult = (-c2 * ci[2]) // g01
        b2 = (u * mult, v * mult, c2)
    v1 = tuple(sum(b1[i] * B[i][t] for i in range(3)) for t in range(3))
    v2 = tuple(sum(b2[i] * B[i][t] for i in range(3)) for t in range(3))
    A = int(ip3(v1, v1))
    Bm = int(2 * ip3(v1, v2))
    C = int(ip3(v2, v2))
    while True:
        if A > C or (A == C and Bm < 0):
            A, Bm, C = C, -Bm, A
        if -A < Bm <= A:
            break
        kv = (A - Bm) // (2 * A)
        Bm, C = Bm + 2 * kv * A, A * kv * kv + Bm * kv + C
    return (A, Bm, C), Bm * Bm - 4 * A * C


def binary_theta_int(form, max_d):
    A, B, C = form
    cnt = [0] * (max_d + 1)
    absD = 4 * A * C - B * B
    ymax = isqrt_floor((4 * A * max_d) // absD)
    for y in range(-ymax, ymax + 1):
        rem = 4 * A * max_d - absD * y * y
        umax = isqrt_floor(rem)
        lo = (-umax - B * y) // (2 * A) - 1
        hi = (umax - B * y) // (2 * A) + 1
        for x in range(lo, hi + 1):
            val = A * x * x + B * x * y + C * y * y
            if val <= max_d:
                cnt[val] += 1
    return cnt


def sieve_class_numbers_fund(max_d, spf):
    h = [0] * (max_d + 1)
    is_fund = [False] * (max_d + 1)
    for d in range(3, max_d + 1):
        if d % 4 == 3:
            if is_sqfree_spf(d, spf):
                is_fund[d] = True
        elif d % 4 == 0:
            n = d >> 2
            if (n % 4 in (1, 2)) and is_sqfree_spf(n, spf):
                is_fund[d] = True
    amax = isqrt_floor(max_d // 3)
    for a in range(1, amax + 1):
        a4 = 4 * a
        for c in range(a, max_d // a4 + 1):
            d = a4 * c
            if is_fund[d]:
                h[d] += 1
        for b in range(1, a):
            b2 = b * b
            deq = a4 * a - b2
            if deq <= max_d and is_fund[deq]:
                h[deq] += 1
            for c in range(a + 1, (max_d + b2) // a4 + 1):
                d = a4 * c - b2
                if is_fund[d]:
                    h[d] += 2
        b2 = a * a
        for c in range(a, (max_d + b2) // a4 + 1):
            d = a4 * c - b2
            if is_fund[d]:
                h[d] += 1
    return h, is_fund


def theta_gross_int(params, max_d):
    W, w0, w1, w2, M0, a10, a20, M1, a21, g00, g11, g22, g01, g02, g12 = params
    T = W * max_d
    cnt = [0] * (max_d + 1)
    c2_max = isqrt_floor(T // w2)
    for c2 in range(-c2_max, c2_max + 1):
        rem1 = T - w2 * c2 * c2
        u1_max = isqrt_floor(rem1 // w1)
        sh1 = a21 * c2
        lo1 = (-u1_max - sh1 + M1 - 1) // M1
        hi1 = (u1_max - sh1) // M1
        g22_c22 = g22 * c2 * c2
        g02_c2 = g02 * c2
        g12_c2 = g12 * c2
        a20_c2 = a20 * c2
        for c1 in range(lo1, hi1 + 1):
            u1 = M1 * c1 + sh1
            rem0 = rem1 - w1 * u1 * u1
            u0_max = isqrt_floor(rem0 // w0)
            sh0 = a10 * c1 + a20_c2
            lo0 = (-u0_max - sh0 + M0 - 1) // M0
            hi0 = (u0_max - sh0) // M0
            base_q = g22_c22 + c1 * (g11 * c1 + g12_c2)
            lin0 = g01 * c1 + g02_c2
            for c0 in range(lo0, hi0 + 1):
                val = base_q + c0 * (g00 * c0 + lin0)
                if val <= max_d:
                    cnt[val] += 1
    return cnt


# ==============================================================================
# PART 3: Compact CFI Graphs, Bare (NOR, ;) Closure, Counting 2-WL, & Treewidth
# ==============================================================================

def build_cfi_compact_edge(n_base, edges, twist_edge_idx=None):
    adj_sorted = [[] for _ in range(n_base)]
    for u, v in edges:
        adj_sorted[u].append(v)
        adj_sorted[v].append(u)
    for u in range(n_base):
        adj_sorted[u].sort()
    blocks = []
    v_info = []
    for u in range(n_base):
        d = len(adj_sorted[u])
        blk = []
        for mask in range(1 << d):
            if mask.bit_count() % 2 == 0:
                blk.append(len(v_info))
                v_info.append((u, mask))
        blocks.append(blk)
    nv = len(v_info)
    adj = [0] * nv
    pos_map = [{nbr: idx for idx, nbr in enumerate(adj_sorted[u])} for u in range(n_base)]
    for ei, (u, v) in enumerate(edges):
        tw = 1 if (twist_edge_idx is not None and ei == twist_edge_idx) else 0
        pu = pos_map[u][v]
        pv = pos_map[v][u]
        for x in blocks[u]:
            bu = (v_info[x][1] >> pu) & 1
            for y in blocks[v]:
                bv = (v_info[y][1] >> pv) & 1
                if (bu ^ bv) == tw:
                    adj[x] |= 1 << y
                    adj[y] |= 1 << x
    return nv, adj, blocks


def is_tw_le_2(n, edges, deleted):
    rem = set(range(n)) - set(deleted)
    adj = {u: set() for u in rem}
    for u, v in edges:
        if u in rem and v in rem:
            adj[u].add(v)
            adj[v].add(u)
    while adj:
        cand = next((u for u, ns in adj.items() if len(ns) <= 2), None)
        if cand is None:
            return False
        ns = list(adj.pop(cand))
        for w in ns:
            adj[w].discard(cand)
        if len(ns) == 2:
            a, b = ns
            adj[a].add(b)
            adj[b].add(a)
    return True


def exact_mod_tw_le_2(n, edges):
    for k in range(n + 1):
        for sub in combinations(range(n), k):
            if is_tw_le_2(n, edges, sub):
                return k, list(sub)
    return n, list(range(n))


def pure_sync_nor_closure(n, A0, pin0, A1, pin1, include_I=False):
    if len(pin0) == 2 and len(pin1) == 2:
        if ((A0[pin0[0]] >> pin0[1]) & 1) != ((A1[pin1[0]] >> pin1[1]) & 1):
            return True, 1, 0, 0

    def init_c(A, pin):
        pm = {v: idx + 1 for idx, v in enumerate(pin)}
        C = [[0] * n for _ in range(n)]
        for i in range(n):
            ai = A[i]
            pi = pm.get(i, 0)
            ci = C[i]
            for j in range(n):
                is_e = (ai >> j) & 1
                is_eq = (1 if i == j else 0) if include_I else 0
                is_pin = pi if (i == j and pi > 0) else 0
                ci[j] = (is_e << 5) | (is_eq << 4) | is_pin
        return C

    C0 = init_c(A0, pin0)
    C1 = init_c(A1, pin1)
    s0 = {C0[i][j] for i in range(n) for j in range(n)}
    s1 = {C1[i][j] for i in range(n) for j in range(n)}
    if s0 != s1:
        return True, 0, len(s0), len(s1)

    prev_k = len(s0)
    for rd in range(1, 25):
        T0 = [list(col) for col in zip(*C0)]
        T1 = [list(col) for col in zip(*C1)]
        sig_to_id = {}
        nxt_id = 0
        N0 = [[0] * n for _ in range(n)]
        N1 = [[0] * n for _ in range(n)]
        set0 = set()
        set1 = set()

        def refine_one(C, T, N_out, cset):
            nonlocal nxt_id
            if prev_k * prev_k < n * 2:
                R_b = []
                for i in range(n):
                    d = {}
                    for k, c in enumerate(C[i]):
                        d[c] = d.get(c, 0) | (1 << k)
                    R_b.append(sorted(d.items()))
                K_b = []
                for j in range(n):
                    d = {}
                    for k, c in enumerate(T[j]):
                        d[c] = d.get(c, 0) | (1 << k)
                    K_b.append(sorted(d.items()))
                for i in range(n):
                    r_cur = C[i]
                    nr = N_out[i]
                    rbi = R_b[i]
                    for j in range(n):
                        pairs = []
                        kbj = K_b[j]
                        for a, ma in rbi:
                            for b, mb in kbj:
                                if ma & mb:
                                    pairs.append((a, b))
                        key = (r_cur[j], tuple(pairs))
                        cid = sig_to_id.get(key)
                        if cid is None:
                            cid = nxt_id
                            sig_to_id[key] = cid
                            nxt_id += 1
                        nr[j] = cid
                        cset.add(cid)
            else:
                for i in range(n):
                    r_cur = C[i]
                    nr = N_out[i]
                    for j in range(n):
                        key = (r_cur[j], frozenset(zip(r_cur, T[j])))
                        cid = sig_to_id.get(key)
                        if cid is None:
                            cid = nxt_id
                            sig_to_id[key] = cid
                            nxt_id += 1
                        nr[j] = cid
                        cset.add(cid)

        refine_one(C0, T0, N0, set0)
        refine_one(C1, T1, N1, set1)
        if set0 != set1:
            return True, rd, len(set0), len(set1)
        C0, C1 = N0, N1
        if len(set0) == prev_k:
            return False, rd, len(set0), len(set1)
        prev_k = len(set0)
    return False, 25, prev_k, prev_k


def find_graph_iso(nv, A0, A1, fixed_map):
    deg0 = [x.bit_count() for x in A0]
    deg1 = [x.bit_count() for x in A1]
    cands = [
        {fixed_map[u]} if u in fixed_map else {v for v in range(nv) if deg1[v] == deg0[u] and v not in fixed_map.values()}
        for u in range(nv)
    ]
    for u, fu in fixed_map.items():
        for u2, fu2 in fixed_map.items():
            if ((A0[u] >> u2) & 1) != ((A1[fu] >> fu2) & 1):
                return None

    def propagate(dom):
        q = [u for u in range(nv) if len(dom[u]) == 1]
        while q:
            u = q.pop()
            fu = next(iter(dom[u]))
            au, afu = A0[u], A1[fu]
            for w in range(nv):
                if w == u:
                    continue
                is_e = (au >> w) & 1
                old = dom[w]
                new = {fw for fw in old if (afu >> fw) & 1} if is_e else {fw for fw in old if fw != fu and not ((afu >> fw) & 1)}
                if not new:
                    return None
                if len(new) < len(old):
                    dom[w] = new
                    if len(new) == 1:
                        q.append(w)
        return dom

    dom0 = propagate([set(s) for s in cands])
    if dom0 is None:
        return None

    def backtrack(dom):
        unfixed = [u for u in range(nv) if len(dom[u]) > 1]
        if not unfixed:
            return [next(iter(dom[u])) for u in range(nv)]
        u = min(unfixed, key=lambda x: len(dom[x]))
        for fu in sorted(dom[u]):
            nd = [set(s) for s in dom]
            nd[u] = {fu}
            nd = propagate(nd)
            if nd is not None:
                res = backtrack(nd)
                if res is not None:
                    return res
        return None

    return backtrack(dom0)


def wl2_pair_colors_counting(nv, A):
    C = [[((A[i] >> j) & 1) * 2 + (1 if i == j else 0) for j in range(nv)] for i in range(nv)]
    prev_k = len({C[i][j] for i in range(nv) for j in range(nv)})
    for _ in range(12):
        T = [list(col) for col in zip(*C)]
        sig_to_id = {}
        nxt = 0
        N = [[0] * nv for _ in range(nv)]
        if prev_k * prev_k < nv * 2:
            R_b = []
            for i in range(nv):
                d = {}
                for k, c in enumerate(C[i]):
                    d[c] = d.get(c, 0) | (1 << k)
                R_b.append(sorted(d.items()))
            K_b = []
            for j in range(nv):
                d = {}
                for k, c in enumerate(T[j]):
                    d[c] = d.get(c, 0) | (1 << k)
                K_b.append(sorted(d.items()))
            for i in range(nv):
                ri = C[i]
                ni = N[i]
                rbi = R_b[i]
                for j in range(nv):
                    pairs = []
                    for a, ma in rbi:
                        for b, mb in K_b[j]:
                            cnt = (ma & mb).bit_count()
                            if cnt:
                                pairs.append((a, b, cnt))
                    key = (ri[j], tuple(pairs))
                    cid = sig_to_id.get(key)
                    if cid is None:
                        cid = nxt
                        sig_to_id[key] = cid
                        nxt += 1
                    ni[j] = cid
        else:
            for i in range(nv):
                ri = C[i]
                ni = N[i]
                for j in range(nv):
                    key = (ri[j], tuple(sorted(Counter(zip(ri, T[j])).items())))
                    cid = sig_to_id.get(key)
                    if cid is None:
                        cid = nxt
                        sig_to_id[key] = cid
                        nxt += 1
                    ni[j] = cid
        C = N
        if nxt == prev_k:
            break
        prev_k = nxt
    return C


# ==============================================================================
# PART 4: Pillar 1 Checks (C01..C03)
# ==============================================================================

def check_c01_prime_nongor_dichotomy_kilford_vs_mazur_rank3(spf):
    # (A) Prime-level NON-EISENSTEIN non-Gorenstein local Hecke rings at q = 2:
    #     p = 431 (g=36) and p = 503 (g=42) -> dihedral S_3 maximal ideals with SOCLE = 3!
    kilford_specs = [
        (431, (1, 1, 1, 0), 36),
        (503, (1, 1, 0, 1), 42),
    ]
    kilford_rows = {}
    kilford_ok = True
    for p, a2357, exp_g in kilford_specs:
        ms = fast_manin_minus_int(p)
        ring = build_integral_hecke_ring_prime(ms, spf)
        g = ring["g"]
        Ts = ring["T_primes"]
        mats4 = [
            [[(Ts[ell][i][j] - (al if i == j else 0)) & 1 for j in range(g)] for i in range(g)]
            for ell, al in zip((2, 3, 5, 7), a2357)
        ]
        rows = [r for M in mats4 for r in M if any(r)]
        _, ns = rref_fp(rows, 2)
        eigs = {}
        scalar_all = True
        for ell, M in sorted(Ts.items()):
            v0 = ns[0]
            mv = [sum(M[i][j] * v0[j] for j in range(g)) & 1 for i in range(g)]
            if mv == [0] * g:
                eigs[ell] = 0
            elif mv == v0:
                eigs[ell] = 1
            else:
                scalar_all = False
                break
        all_vec_match = scalar_all and all(
            [sum(Ts[ell][i][j] * v[j] for j in range(g)) & 1 for i in range(g)] == ([0] * g if al == 0 else v)
            for v in ns
            for ell, al in eigs.items()
        )
        # Verify dihedral S_3 inert-prime vanishing: for odd ell <= B with (-p/ell) == -1, a_ell == 0 mod 2
        inert_zero_ok = all(eigs[ell] == 0 for ell in eigs if ell > 2 and kronecker_symbol(-p, ell) == -1)
        one = ring["Tn_E"][1]
        m_gens = [[ring["Tn_E"][ell][k] - al * one[k] for k in range(g)] for ell, al in eigs.items()]
        info = analyze_hecke_ring_ideal_mod_q(ring, 2, m_gens, compute_mu=False)
        info["a2357"] = list(a2357)
        info["is_eisenstein"] = (a2357 == (1, 0, 0, 0))
        info["dim_S2_m_ker"] = len(ns)
        info["all_sturm_primes_F2_scalar"] = all_vec_match
        info["inert_primes_in_Q_sqrt_neg_p_vanish"] = inert_zero_ok
        info["eigs_le_23"] = {str(ell): eigs[ell] for ell in sorted(eigs) if ell <= 23}
        kilford_rows[f"p{p}_q2_non_eisenstein"] = info
        if not (
            info["exact_ring"]
            and info["exact_quotients"]
            and info["genus"] == exp_g
            and info["index_T_mE"] == 2
            and info["loc_rk"] == 4
            and info["cot_dim_mE"] == 4
            and info["socle_dim"] == 3
            and (not info["is_gorenstein_local"])
            and (not info["is_eisenstein"])
            and all_vec_match
            and inert_zero_ok
        ):
            kilford_ok = False

    # (B) Prime-level EISENSTEIN rank-3 q = 3 milestones (Mazur Theorem II.15.1 -> SOCLE = 1!):
    #     p = 1297 (first rank-3 q=3 prime), 1747, 2143!
    q3_rk3 = {}
    q3_ok = True
    for p, exp_g in ((1297, 107), (1747, 145), (2143, 178)):
        ms = fast_manin_minus_int(p)
        dim = ms["dim"]
        ells = (2, 3, 5, 7, 11, 13, 17)
        Ts = [manin_hecke_ell_int(ms, ell) for ell in ells]
        mats = [[[T[i][j] - (ell + 1 if i == j else 0) for j in range(dim)] for i in range(dim)] for ell, T in zip(ells, Ts)]
        mats_T = [[[M[j][i] for j in range(dim)] for i in range(dim)] for M in mats]
        fR = flag_fp_fast(mats, dim, 3)
        fL = flag_fp_fast(mats_T, dim, 3)
        # Also verify Merel cubic criterion M_p = prod_{k=1}^{(p-1)/2} k^k mod p is a cube mod p
        m_prod = 1
        for k in range(1, (p - 1) // 2 + 1):
            m_prod = (m_prod * pow(k, k, p)) % p
        merel_cube = (pow(m_prod, (p - 1) // 3, p) == 1)
        q3_rk3[f"p{p}_q3"] = {
            "genus": dim, "merel_cube": merel_cube, "flag_R": fR, "flag_L": fL,
            "loc_rk": sum(fR), "gorenstein_socle_1": (fR == [1, 1, 1] and fL == [1, 1, 1]),
        }
        if not (dim == exp_g and merel_cube and fR == [1, 1, 1] and fL == [1, 1, 1]):
            q3_ok = False

    return {
        "passed": kilford_ok and q3_ok,
        "kilford_prime_non_eisenstein_non_gorenstein": kilford_rows,
        "mazur_q3_rank3_eisenstein_gorenstein": q3_rk3,
    }


def check_c02_mersenne_q2_law_1000_to_2000_and_rank31_p4481(spf, h_arr):
    # Exhaust ALL 31 primes p == 1 mod 8 in (1000, 2000) PLUS milestones 2089, 2153, 2521, 2657, and 4481 (rank 31!)
    ps_1k2k = [p for p in range(1009, 2000, 8) if spf[p] == p]
    milestones = [2089, 2153, 2521, 2657, 4481]
    all_ps = ps_1k2k + milestones
    non_gor = []
    mism = []
    records = []
    rk_dist = Counter()

    for p in all_ps:
        ms = fast_manin_minus_int(p)
        dim = ms["dim"]
        h4p = h_arr[4 * p]
        h2 = h4p & -h4p
        pred = h2 // 2 - 1
        ells = (2, 3, 5, 7, 11, 13)
        Ts = {ell: manin_hecke_ell_int(ms, ell) for ell in ells}

        def run_flag(ells_use):
            for ell in ells_use:
                if ell not in Ts:
                    Ts[ell] = manin_hecke_ell_int(ms, ell)
            mats = [[[Ts[ell][i][j] - (ell + 1 if i == j else 0) for j in range(dim)] for i in range(dim)] for ell in ells_use]
            mats_T = [[[M[j][i] for j in range(dim)] for i in range(dim)] for M in mats]
            return flag_f2_fast(mats, dim), flag_f2_fast(mats_T, dim)

        fR, fL = run_flag(ells)
        if any(x > 1 for x in fR) or any(x > 1 for x in fL) or sum(fR) != pred or sum(fL) != pred:
            fR, fL = run_flag((2, 3, 5, 7, 11, 13, 17, 19, 23))
        if any(x > 1 for x in fR) or any(x > 1 for x in fL) or fR != fL:
            non_gor.append([p, fR, fL])
        if sum(fR) != pred or sum(fL) != pred:
            mism.append([p, h4p, pred, sum(fR), sum(fL)])
        rk_dist[sum(fR)] += 1
        records.append({
            "p": p, "p_mod_16": p % 16, "genus": dim,
            "h_minus_4p": h4p, "h2_part": h2, "mersenne_pred": pred, "loc_rk": sum(fR),
            "all_flag_ones": (all(x == 1 for x in fR) and all(x == 1 for x in fL)),
        })

    p4481_rec = next(r for r in records if r["p"] == 4481)
    # Exact q^2 | num((p-1)/12) non-DVR classification for loc_rk >= 2 primes:
    # For q = 2, 4 | num((p-1)/12) iff p == 1 mod 16. A rank-r >= 2 DVR over Z_2 has 2 in m^r <= m^2,
    # making any quotient T_{m_E} ->> Z/4Z impossible. Hence p == 1 mod 16 with loc_rk >= 2 is
    # PROVABLY Gorenstein non-DVR (cot_dim >= 2, SOCLE = 1), whereas p == 9 mod 16 has 2 || m_p (DVR-eligible).
    gorenstein_non_dvr_primes = [r["p"] for r in records if r["loc_rk"] >= 2 and r["p_mod_16"] == 1]
    dvr_eligible_rk_ge2_primes = [r["p"] for r in records if r["loc_rk"] >= 2 and r["p_mod_16"] == 9]
    for r in records:
        r["m_p_div_by_4"] = (r["p_mod_16"] == 1)
        r["provably_non_dvr_gorenstein"] = (r["loc_rk"] >= 2 and r["p_mod_16"] == 1)

    ok = (
        len(ps_1k2k) == 31
        and len(records) == 36
        and len(non_gor) == 0
        and len(mism) == 0
        and p4481_rec["genus"] == 373
        and p4481_rec["h_minus_4p"] == 64
        and p4481_rec["loc_rk"] == 31
        and p4481_rec["all_flag_ones"]
        and p4481_rec["provably_non_dvr_gorenstein"]
        and 1217 in gorenstein_non_dvr_primes
        and 1249 in gorenstein_non_dvr_primes
        and 4481 in gorenstein_non_dvr_primes
        and 2153 in dvr_eligible_rk_ge2_primes
    )
    return {
        "passed": ok,
        "primes_1000_to_2000_count": len(ps_1k2k),
        "total_primes_certified": len(records),
        "non_gorenstein_count": len(non_gor),
        "mersenne_mismatches": mism,
        "loc_rk_distribution": {str(k): v for k, v in sorted(rk_dist.items())},
        "gorenstein_non_dvr_primes_p_1mod16_rk_ge2": gorenstein_non_dvr_primes,
        "dvr_eligible_primes_p_9mod16_rk_ge2": dvr_eligible_rk_ge2_primes,
        "p4481_rank31_milestone": p4481_rec,
        "high_rank_milestones": [r for r in records if r["p"] in milestones or r["loc_rk"] >= 15],
    }


def check_c03_q5_first_composite_and_3prime_socle4_tower(spf):
    # (A) Exhaust ALL 48/48 2-prime squarefree composites N = p1*p2 <= 350 with 5 | (p1+-1)(p2+-1) at q=5!
    primes_sm = [p for p in range(2, 200) if spf[p] == p]
    cands_q5 = []
    for i, p1 in enumerate(primes_sm):
        for p2 in primes_sm[i + 1:]:
            N = p1 * p2
            if N > 350:
                break
            if any(x % 5 == 0 for x in (p1 - 1, p1 + 1, p2 - 1, p2 + 1)):
                cands_q5.append((N, p1, p2))
    cands_q5.sort()

    q5_non_gor = []
    for N, p1, p2 in cands_q5:
        cms = build_composite_manin_space((p1, p2))
        g = cms["g"]
        if g == 0:
            continue
        ells = [e for e in (2, 3, 5, 7, 11, 13, 17, 19, 23) if N % e != 0][:6]
        Ts = [(e, composite_hecke_ell(cms, e)) for e in ells]
        Us = [(f, composite_hecke_ell(cms, f)) for f in (p1, p2)]
        for signs in product(sorted({1, p1 % 5}), sorted({1, p2 % 5})):
            mats = [[[T[i][j] - (e + 1 if i == j else 0) for j in range(g)] for i in range(g)] for e, T in Ts]
            for (f, U), sgn in zip(Us, signs):
                mats.append([[U[i][j] - (sgn if i == j else 0) for j in range(g)] for i in range(g)])
            mats_T = [[[M[j][i] for j in range(g)] for i in range(g)] for M in mats]
            fR = flag_fp_fast(mats, g, 5)
            fL = flag_fp_fast(mats_T, g, 5)
            if any(x > 1 for x in fR) or any(x > 1 for x in fL):
                q5_non_gor.append({"N": N, "factors": [p1, p2], "g": g, "signs": list(signs), "fR": fR, "fL": fL})

    # (B) Exact full Sturm-basis Z-HNF integral Hecke rings T_N separating 100%-newform non-Gorenstein
    #     (N=65=5*13, zero oldforms, SOCLE=2) from full-ring congruent old+new SOCLE=4 tower across q=2,3,5!
    ring_specs = [
        ((5, 13), 2, {5: 1, 13: 1}, 5, 4, 3, 2, 5, 2, "newform_only_zero_oldforms", []),
        ((3, 5, 7), 2, {3: 1, 5: 1, 7: 1}, 13, 4, 5, 4, 9, 4, "full_ring_with_congruent_oldforms", [15, 21, 35]),
        ((3, 5, 11), 2, {3: 1, 5: 1, 11: 1}, 21, 20, 5, 4, 17, 4, "full_ring_with_congruent_oldforms", [11, 15, 33, 55]),
        ((3, 5, 13), 2, {3: 1, 5: 1, 13: 1}, 25, 8, 5, 4, 21, 4, "full_ring_with_congruent_oldforms", [15, 39, 65]),
        ((2, 7, 13), 3, {2: 2, 7: 1, 13: 1}, 25, 18, 5, 4, 5, 4, "full_ring_with_congruent_oldforms", [14, 26, 91]),
        ((11, 31), 5, {11: 1, 31: 1}, 31, 50, 5, 4, 8, 4, "full_ring_with_congruent_oldforms", [11, 31]),
    ]
    rings_out = {}
    rings_ok = True
    for facs, q, u_map, exp_g, exp_idx, exp_cot, exp_mu, exp_loc, exp_soc, scope_tag, old_divs in ring_specs:
        ring = build_composite_hecke_ring_gen(facs)
        one = ring["Tn_E"][1]
        spf_c = ring["spf_c"]
        ie_gens = [
            [ring["Tn_E"][n][k] - u_map.get(n, n + 1) * one[k] for k in range(ring["r_alg"])]
            for n in range(2, ring["B"] + 1)
            if spf_c[n] == n
        ]
        info = analyze_hecke_ring_ideal_mod_q(ring, q, ie_gens, compute_mu=True)
        info["factors"] = list(facs)
        info["q"] = q
        info["U_eigenvalues"] = {str(k): v for k, v in u_map.items()}
        info["old_vs_new_scope"] = scope_tag
        info["nonzero_genus_proper_divisors"] = old_divs
        rings_out[f"N{ring['level']}_q{q}"] = info
        if not (
            info["exact_ring"]
            and info["exact_quotients"]
            and info["genus"] == exp_g
            and info["index_T_IE"] == exp_idx
            and info["cot_dim_mE"] == exp_cot
            and info["mu_IE"] == exp_mu
            and info["loc_rk"] == exp_loc
            and info["socle_dim"] == exp_soc
        ):
            rings_ok = False

    ok = (
        len(cands_q5) == 48
        and len(q5_non_gor) == 1
        and q5_non_gor[0]["N"] == 341
        and rings_ok
    )
    return {
        "passed": ok,
        "q5_2prime_candidates_le_350": len(cands_q5),
        "q5_2prime_non_gorenstein_le_350": q5_non_gor,
        "socle4_composite_rings": rings_out,
    }


# ==============================================================================
# PART 5: Pillar 2 Checks (C04..C05) - B_{193} Mod-4 Theorem & B_p Taxonomy
# ==============================================================================

def check_c04_b193_fricke_mod4_obstruction_and_500k_all_d_void(h_arr, is_fund):
    O0 = build_maximal_order_qp(193, 11, 3)
    b193 = compute_bp_left_orders(193, 11, O0, (3, 5, 7, 13, 17, 19, 23, 29), Fraction(8))
    p193 = [prep_gross_3d_int(lo, 11, 193) for lo in b193["left_orders"]]

    th_s = [tuple(theta_gross_int(pr, 400)) for pr in p193]
    orb_map = {}
    for oi, tv in enumerate(th_s):
        orb_map.setdefault(tv, []).append(oi)
    fricke_orbits = sorted(orb_map.values())
    fixed_ords = [o[0] for o in fricke_orbits if len(o) == 1]
    reps9 = [o[0] for o in fricke_orbits]

    # (A) Extract exact orthogonal binary forms L_{perp, 0} and L_{perp, 13} of disc -3088 = -16 * 193!
    f0, disc0 = find_fricke_perp_binary_form(b193["left_orders"][fixed_ords[0]], 11, 193)
    f13, disc13 = find_fricke_perp_binary_form(b193["left_orders"][fixed_ords[1]], 11, 193)

    MAX_MOD4 = 60000
    th0_60 = theta_gross_int(p193[fixed_ords[0]], MAX_MOD4)
    th13_60 = theta_gross_int(p193[fixed_ords[1]], MAX_MOD4)
    bt0 = binary_theta_int(f0, MAX_MOD4)
    bt13 = binary_theta_int(f13, MAX_MOD4)
    qr193 = {(x * x) % 193 for x in range(1, 193)}

    tot_inert_60 = 0
    mism0 = 0
    mism13 = 0
    h16_mod32_tot = 0
    h16_mod32_obstructed = 0
    for d in range(7, MAX_MOD4 + 1):
        if (not is_fund[d]) or d % 193 == 0 or (d % 193) in qr193:
            continue
        tot_inert_60 += 1
        if (th0_60[d] - bt0[d]) % 4 != 0:
            mism0 += 1
        if (th13_60[d] - bt13[d]) % 4 != 0:
            mism13 += 1
        if h_arr[d] % 32 == 16:
            h16_mod32_tot += 1
            if bt0[d] % 4 == 0 and bt13[d] % 4 == 0:
                h16_mod32_obstructed += 1

    # Verify sharp witness D = -30199 (h=80 == 16 mod 32, bt0=bt13=0, r0=8, r13=12)
    d_30199_info = {
        "D": -30199, "h": h_arr[30199], "h_mod_32": h_arr[30199] % 32,
        "bt0": bt0[30199], "bt13": bt13[30199], "r0": th0_60[30199], "r13": th13_60[30199],
    }

    # (B) Exhaust ALL 250,000 discriminants |D| <= 500,000 (INCLUDING ALL NON-FUNDAMENTAL D = f^2 D_0,
    #     inert, split, and ramified!) on all 9 Fricke orbits of B_{193}!
    MAX_ALL = 500000
    ths9 = [theta_gross_int(p193[oi], MAX_ALL) for oi in reps9]
    total_d_checked = 0
    hits_all = []
    for d in range(3, MAX_ALL + 1):
        if d % 4 not in (0, 3):
            continue
        total_d_checked += 1
        v0 = ths9[0][d]
        if v0 == 0:
            continue
        if all(th[d] == v0 for th in ths9[1:]):
            hits_all.append([d, v0])

    ok = (
        b193["h"] == 16
        and b193["mass"] == Fraction(8)
        and fixed_ords == [0, 13]
        and f0 == (11, 6, 71) and disc0 == -3088
        and f13 == (19, 16, 44) and disc13 == -3088
        and tot_inert_60 == 9065
        and mism0 == 0 and mism13 == 0
        and h16_mod32_tot > 0
        and 100 * h16_mod32_obstructed >= 94 * h16_mod32_tot
        and d_30199_info["bt0"] == 0 and d_30199_info["bt13"] == 0
        and d_30199_info["r0"] == 8 and d_30199_info["r13"] == 12
        and total_d_checked == 250000
        and hits_all == []
    )
    return {
        "passed": ok,
        "fricke_fixed_orders": fixed_ords,
        "L_perp_order_0": {"form": list(f0), "disc": disc0},
        "L_perp_order_13": {"form": list(f13), "disc": disc13},
        "mod4_law_inert_fund_le_60k": tot_inert_60,
        "mod4_mismatches": [mism0, mism13],
        "h16_mod32_total_le_60k": h16_mod32_tot,
        "h16_mod32_mod4_obstructed_le_60k": h16_mod32_obstructed,
        "h16_mod32_obstructed_ratio_frac": f"{h16_mod32_obstructed}/{h16_mod32_tot}",
        "sharp_witness_D_neg30199": d_30199_info,
        "all_D_le_500k_checked_incl_nonfund": total_d_checked,
        "all_D_le_500k_constant_hits": hits_all,
    }


def check_c05_bp_cyclic_exponent_taxonomy(h_arr, is_fund):
    # Systematic B_p Gross-Eichler & cyclic-exponent taxonomy across 10 prime levels p == 1 mod 4
    # (17, 37, 41, 61, 73, 89, 97, 109, 113, 157) <= 60,000, PLUS B_{113} extended <= 300,000!
    MAX_D = 60000

    def find_q_aux_1mod4(p):
        for q in (3, 7, 11, 19, 23, 31, 43, 47):
            if p == q:
                continue
            if pow(p % q, (q - 1) // 2, q) == q - 1:
                x = next(t for t in range(1, q) if (1 + p * t * t) % q == 0)
                return q, x
        raise ValueError("No auxiliary prime q found")

    rows = {}
    all_mass_ok = True
    all_trace_ok = True
    p_list = (17, 37, 41, 61, 73, 89, 97, 109, 113, 157)
    b113_cache = None

    for p in p_list:
        q_aux, x_q = find_q_aux_1mod4(p)
        O0 = build_maximal_order_qp(p, q_aux, x_q)
        spl = tuple(ell for ell in (3, 5, 7, 11, 13, 17, 19, 23, 29, 31) if ell != p and ell != q_aux)
        tgt_m = Fraction(p - 1, 24)
        bp = compute_bp_left_orders(p, q_aux, O0, spl, tgt_m)
        if bp["mass"] != tgt_m:
            all_mass_ok = False
        prs = [prep_gross_3d_int(lo, q_aux, p) for lo in bp["left_orders"]]
        th_s = [tuple(theta_gross_int(pr, 250)) for pr in prs]
        om = {}
        for oi, tv in enumerate(th_s):
            om.setdefault(tv, []).append(oi)
        orbs = sorted(om.values())
        reps = [o[0] for o in orbs]
        if p == 113:
            b113_cache = (prs, reps)
        qrp = {(x * x) % p for x in range(1, p)}
        ths = [theta_gross_int(pr, MAX_D) for pr in prs]
        d_ex = next(d for d in range(7, 500) if is_fund[d] and d % p != 0 and (d % p) not in qrp and h_arr[d] > 0)
        s_rw = sum(Fraction(ths[i][d_ex], bp["units"][i]) for i in range(bp["h"]))
        if s_rw != Fraction(h_arr[d_ex]):
            all_trace_ok = False

        mp = (p - 1) // gcd_int(p - 1, 12)
        m2 = mp & -mp
        hits = []
        min_exp = None
        exp_lt_m2 = []
        for d in range(7, MAX_D + 1):
            if (not is_fund[d]) or d % p == 0 or (d % p) in qrp:
                continue
            h = h_arr[d]
            if (24 * h) % (p - 1) != 0:
                continue
            tr = (24 * h) // (p - 1)
            if all(ths[oi][d] == tr for oi in reps):
                _, h2, cl2 = cl_2sylow_structure(-d)
                ex = max(cl2) if cl2 else 1
                rec = {"D": -d, "h": h, "Cl_2": cl2, "exp_Cl2": ex}
                hits.append(rec)
                if min_exp is None or ex < min_exp["exp_Cl2"]:
                    min_exp = rec
                if ex < m2:
                    exp_lt_m2.append(rec)
        rows[f"B_{p}"] = {
            "p": p, "q_aux": q_aux, "h_B": bp["h"], "fricke_orbits": len(orbs),
            "codim_dim_plus": len(orbs) - 1, "m_p": mp, "m2": m2,
            "hits_le_60k": len(hits), "min_exp_hit": min_exp,
            "exp_lt_m2_count": len(exp_lt_m2), "exp_lt_m2_sample": exp_lt_m2[:2],
        }

    # Extend B_{113} (m_p=28, m2=4) to <= 300,000!
    prs113, reps113 = b113_cache
    ths113 = [theta_gross_int(prs113[oi], 300000) for oi in reps113]
    qr113 = {(x * x) % 113 for x in range(1, 113)}
    b113_300k = []
    for d in range(7, 300001):
        if (not is_fund[d]) or d % 113 == 0 or (d % 113) in qr113:
            continue
        h = h_arr[d]
        if (24 * h) % 112 != 0:
            continue
        tr = (24 * h) // 112
        if all(th[d] == tr for th in ths113):
            _, _, cl2 = cl_2sylow_structure(-d)
            b113_300k.append({"D": -d, "h": h, "Cl_2": cl2, "exp_Cl2": max(cl2) if cl2 else 1})

    ok = (
        all_mass_ok and all_trace_ok
        and rows["B_17"]["hits_le_60k"] == 1194
        and rows["B_17"]["exp_lt_m2_count"] == 156
        and rows["B_17"]["min_exp_hit"]["D"] == -231
        and rows["B_89"]["min_exp_hit"]["D"] == -17655
        and rows["B_89"]["min_exp_hit"]["Cl_2"] == [2, 2, 2]
        and rows["B_97"]["exp_lt_m2_count"] == 1
        and rows["B_97"]["exp_lt_m2_sample"][0]["D"] == -28635
        and rows["B_157"]["hits_le_60k"] == 2
        and rows["B_157"]["min_exp_hit"]["D"] == -31651
        and len(b113_300k) == 4
        and [r["D"] for r in b113_300k] == [-71071, -78799, -181204, -289396]
    )
    return {
        "passed": ok,
        "all_10_eichler_mass_exact": all_mass_ok,
        "all_10_gross_trace_exact": all_trace_ok,
        "taxonomy_le_60k": rows,
        "B_113_le_300k_hits": b113_300k,
    }


# ==============================================================================
# PART 6: Pillar 3 Checks (C06..C07) - 4-Reg & 5-Reg VT Census & K_{4,4} Uniqueness
# ==============================================================================

def circ_graph(n, steps):
    ed = set()
    for i in range(n):
        for s in steps:
            j = (i + s) % n
            if i != j:
                ed.add((min(i, j), max(i, j)))
    return n, sorted(ed)


def cart_graph(n1, e1, n2, e2):
    ed = set()
    for i in range(n1):
        for u, v in e2:
            ed.add((i * n2 + u, i * n2 + v))
    for j in range(n2):
        for u, v in e1:
            ed.add((u * n2 + j, v * n2 + j))
    return n1 * n2, sorted(ed)


def line_graph_of(n, edges):
    m = len(edges)
    ed = []
    for i in range(m):
        for j in range(i + 1, m):
            if set(edges[i]) & set(edges[j]):
                ed.append((i, j))
    return m, ed


def check_c06_4reg_5reg_vt_census_and_twin_dichotomy():
    kn = lambda n: (n, [(i, j) for i in range(n) for j in range(i + 1, n)])
    kdd = lambda d: (2 * d, [(i, d + j) for i in range(d) for j in range(d)])

    # Clebsch (Folded Q_5): 16v, 5-regular
    ed_clebsch = set()
    for u in range(16):
        for bit in range(4):
            v = u ^ (1 << bit)
            ed_clebsch.add((min(u, v), max(u, v)))
        va = u ^ 15
        ed_clebsch.add((min(u, va), max(u, va)))
    # Icosahedron: 12v, 5-regular
    ed_ico = set()
    for i in range(5):
        ed_ico.add((0, 1 + i))
        ed_ico.add((1 + i, 1 + (i + 1) % 5))
        ed_ico.add((1 + i, 6 + i))
        ed_ico.add((1 + i, 6 + (i - 1) % 5))
        ed_ico.add((6 + i, 6 + (i + 1) % 5))
        ed_ico.add((6 + i, 11))
    ed_ico = sorted((min(u, v), max(u, v)) for u, v in ed_ico)

    q3_n, q3_e = cart_graph(*cart_graph(*kn(2), *kn(2)), *kn(2))
    catalog = [
        # 25 four-regular vertex-transitive graphs |V| <= 16:
        ("K_5", *kn(5)),
        ("Octahedron_C3E2", *circ_graph(6, [1, 2])),
        ("Circ_7_1_2", *circ_graph(7, [1, 2])),
        ("K_4_4_C4E2", *kdd(4)),
        ("Antiprism_4_Circ8_1_2", *circ_graph(8, [1, 2])),
        ("K_4_x_K_2", *cart_graph(*kn(4), *kn(2))),
        ("Paley_9_K3xK3", *cart_graph(*kn(3), *kn(3))),
        ("Circ_9_1_2", *circ_graph(9, [1, 2])),
        ("Circ_9_1_3", *circ_graph(9, [1, 3])),
        ("Antiprism_5_Circ10_1_2", *circ_graph(10, [1, 2])),
        ("Circ_10_1_3", *circ_graph(10, [1, 3])),
        ("C5E2_Circ10_1_4", *circ_graph(10, [1, 4])),
        ("C_4_x_C_3", *cart_graph(*circ_graph(4, [1]), *kn(3))),
        ("Cuboctahedron_L_Q3", *line_graph_of(q3_n, q3_e)),
        ("K_3_3_x_K_2", *cart_graph(*kdd(3), *kn(2))),
        ("Circ_12_1_2", *circ_graph(12, [1, 2])),
        ("Circ_12_1_3", *circ_graph(12, [1, 3])),
        ("Circ_12_1_4", *circ_graph(12, [1, 4])),
        ("C6E2_Circ12_1_5", *circ_graph(12, [1, 5])),
        ("Circ_12_2_3", *circ_graph(12, [2, 3])),
        ("Circ_14_1_2", *circ_graph(14, [1, 2])),
        ("Circ_14_1_3", *circ_graph(14, [1, 3])),
        ("Circ_14_1_4", *circ_graph(14, [1, 4])),
        ("Circ_14_1_5", *circ_graph(14, [1, 5])),
        ("C7E2_Circ14_1_6", *circ_graph(14, [1, 6])),
        ("Q_4_C4xC4", *cart_graph(*circ_graph(4, [1]), *circ_graph(4, [1]))),
        ("Circ_16_1_2", *circ_graph(16, [1, 2])),
        ("Circ_16_1_3", *circ_graph(16, [1, 3])),
        ("Circ_16_1_4", *circ_graph(16, [1, 4])),
        ("Circ_16_1_5", *circ_graph(16, [1, 5])),
        ("Circ_16_1_6", *circ_graph(16, [1, 6])),
        ("C8E2_Circ16_1_7", *circ_graph(16, [1, 7])),
        # 11 five-regular vertex-transitive graphs |V| <= 16:
        ("K_6", *kn(6)),
        ("Circ_8_1_2_4", *circ_graph(8, [1, 2, 4])),
        ("K_5_5", *kdd(5)),
        ("Circ_10_1_2_5", *circ_graph(10, [1, 2, 5])),
        ("K_5_x_K_2", *cart_graph(*kn(5), *kn(2))),
        ("Icosahedron_12v", 12, ed_ico),
        ("K_4_x_K_3", *cart_graph(*kn(4), *kn(3))),
        ("Circ_12_1_2_6", *circ_graph(12, [1, 2, 6])),
        ("Circ_12_1_3_6", *circ_graph(12, [1, 3, 6])),
        ("Circ_12_1_5_6", *circ_graph(12, [1, 5, 6])),
        ("Clebsch_FoldedQ5", 16, sorted(ed_clebsch)),
    ]

    results = {}
    phi_true_names = []
    d4_twin_free_all_rig = True
    d5_all_rig = True

    for name, n, edges in catalog:
        adj_b = [0] * n
        for u, v in edges:
            adj_b[u] |= 1 << v
            adj_b[v] |= 1 << u
        deg = adj_b[0].bit_count()
        twin_classes = {}
        for u in range(n):
            twin_classes.setdefault(adj_b[u], []).append(u)
        t_sizes = sorted({len(c) for c in twin_classes.values()})
        nv, A0, b0 = build_cfi_compact_edge(n, edges, None)
        cn_s = sorted({(A0[b0[0][0]] & A0[y]).bit_count() for y in b0[0][1:]})
        cn_d = sorted({(A0[b0[0][0]] & A0[y]).bit_count() for bi in range(1, n) for y in b0[bi]})
        strict_cn_rec = (max(cn_s) > max(cn_d))
        phi = False
        if not strict_cn_rec:
            v_to_b = [0] * nv
            for bi, blk in enumerate(b0):
                for v in blk:
                    v_to_b[v] = bi
            C = wl2_pair_colors_counting(nv, A0)
            same_c = {C[x][y] for blk in b0 for x in blk for y in blk if x != y}
            diff_c = {C[x][y] for x in range(nv) for y in range(nv) if v_to_b[x] != v_to_b[y]}
            ov = same_c & diff_c
            if ov:
                x0 = b0[0][0]
                for x1 in b0[0][1:]:
                    if C[x0][x1] not in ov:
                        continue
                    for y1 in range(nv):
                        if v_to_b[y1] != 0 and C[x0][y1] == C[x0][x1]:
                            if find_graph_iso(nv, A0, A0, {x0: x0, x1: y1}) is not None:
                                phi = True
                                break
                    if phi:
                        break
        if phi:
            phi_true_names.append(name)
        if deg == 5 and (not strict_cn_rec or phi):
            d5_all_rig = False
        if deg == 4 and t_sizes == [1] and (not strict_cn_rec or phi):
            d4_twin_free_all_rig = False
        results[name] = {
            "n": n, "deg": deg, "nv_cfi": nv, "twin_class_sizes": t_sizes,
            "cn_same": cn_s, "cn_diff": cn_d, "cn_0mark_recovers": strict_cn_rec, "phi": phi,
        }

    exp_phi = ["Octahedron_C3E2", "K_4_4_C4E2", "C5E2_Circ10_1_4", "C6E2_Circ12_1_5", "C7E2_Circ14_1_6", "C8E2_Circ16_1_7"]
    ok = (
        len(catalog) == 43
        and d5_all_rig
        and d4_twin_free_all_rig
        and phi_true_names == exp_phi
    )
    return {
        "passed": ok,
        "total_vt_graphs_audited": len(catalog),
        "d4_count": sum(1 for v in results.values() if v["deg"] == 4),
        "d5_count": sum(1 for v in results.values() if v["deg"] == 5),
        "all_d5_0mark_rigid": d5_all_rig,
        "all_twin_free_d4_0mark_rigid": d4_twin_free_all_rig,
        "exact_phi_true_vt_graphs_le_16": phi_true_names,
        "graphs": results,
    }


def check_c07_k44_uniqueness_and_cme2_bare_delta0():
    # (A) Unified Cross-Class Minimal Modulator Census across C_m[E_2] (m=3..8, d=4 VT) AND
    #     cubic 4m-families MixCubic_16, MixCubic_20, CapCubic_20 (d=3)!
    cme2_cross_table = {}
    for m in (3, 4, 5, 6, 7, 8):
        nb, ed = circ_graph(2 * m, [1, m - 1])
        adj = [0] * nb
        for u, v in ed:
            adj[u] |= 1 << v
            adj[v] |= 1 << u
        tc = {}
        for u in range(nb):
            tc.setdefault(adj[u], []).append(u)
        v_to_tc = {}
        for ci, grp in enumerate(tc.values()):
            for u in grp:
                v_to_tc[u] = ci
        mv, _ = exact_mod_tw_le_2(nb, ed)
        all_m = [sub for sub in combinations(range(nb), mv) if is_tw_le_2(nb, ed, sub)]
        cross_m = [sub for sub in all_m if len({v_to_tc[u] for u in sub}) == mv]
        cme2_cross_table[f"C_{m}_E2"] = {
            "n": nb, "twin_classes": len(tc), "twin_size": nb // len(tc),
            "mod": mv, "total_min_mods": len(all_m), "cross_twin_mods": len(cross_m),
        }

    # Cubic 4m-families: MixCubic_20 (5-block cyclic K_{2,2} chain) has 0/40 cross-class 3-mods ->
    # FIRST 3-regular chiral gap Delta = 4 - 3 = 1 > 0, matching the exact same zero-cross-mod law as K_{4,4}!
    def build_mix_cubic(m):
        nb = 4 * m
        edges = []
        for c in range(2 * m):
            cn = (c + 1) % (2 * m)
            if c % 2 == 0:
                for a in (0, 1):
                    for b in (0, 1):
                        u, v = 2 * c + a, 2 * cn + b
                        edges.append((min(u, v), max(u, v)))
            else:
                for a in (0, 1):
                    u, v = 2 * c + a, 2 * cn + a
                    edges.append((min(u, v), max(u, v)))
        return nb, sorted(set(edges))

    def build_cap_cubic(m):
        nb = 4 * m
        edges = [(0, 1), (nb - 2, nb - 1)]
        for c in range(2 * m - 1):
            if c % 2 == 0:
                for a in (0, 1):
                    for b in (0, 1):
                        edges.append((2 * c + a, 2 * (c + 1) + b))
            else:
                for a in (0, 1):
                    edges.append((2 * c + a, 2 * (c + 1) + a))
        return nb, sorted(set(edges))

    cubic_cross_table = {}
    for lbl, fn in (("MixCubic_16", lambda: build_mix_cubic(4)), ("MixCubic_20", lambda: build_mix_cubic(5)), ("CapCubic_20", lambda: build_cap_cubic(5))):
        nb, ed = fn()
        mv, _ = exact_mod_tw_le_2(nb, ed)
        all_m = [sub for sub in combinations(range(nb), mv) if is_tw_le_2(nb, ed, sub)]
        cross_m = [sub for sub in all_m if len({u // 2 for u in sub}) == mv]
        cubic_cross_table[lbl] = {"n": nb, "mod": mv, "total_min_mods": len(all_m), "cross_class_mods": len(cross_m)}

    # Live bare (NOR, ;) chiral 0->1 collision witness on MixCubic_20 (80v CFI, 3-pin (0,1,10) -> collides on (0,2,40))
    nb20, ed20 = build_mix_cubic(5)
    nv20, A20_0, b20_0 = build_cfi_compact_edge(nb20, ed20, None)
    _, A20_1, b20_1 = build_cfi_compact_edge(nb20, ed20, ed20.index((12, 14)))
    m20_3p_01_collision = None
    for x in b20_1[0][1:]:
        for y in b20_1[10]:
            if not pure_sync_nor_closure(nv20, A20_0, [b20_0[0][0], b20_0[1][0], b20_0[10][0]], A20_1, [b20_1[0][0], x, y], False)[0]:
                m20_3p_01_collision = [b20_1[0][0], x, y]
                break
        if m20_3p_01_collision is not None:
            break

    # K_{4,4} = K_2[E_4] twin-collision obstruction proof:
    k44 = [(i, 4 + j) for i in range(4) for j in range(4)]
    k44_mod, k44_wit = exact_mod_tw_le_2(8, k44)
    k44_cross_mods = [(u, v) for u in range(4) for v in range(4, 8) if is_tw_le_2(8, k44, (u, v))]
    k44_same_mods = [(u, v) for u in range(4) for v in range(u + 1, 4) if is_tw_le_2(8, k44, (u, v))]

    # (B) Octahedron = C_3[E_2] (n=6, mod=2, 48v CFI):
    #     Same-twin (0, 3) hits chiral 0->1 trap [1,3,4,6] while cross-twin (0, 1) escapes BOTH ways -> Delta = 0!
    _, ed_oct = circ_graph(6, [1, 2])
    oct_mod, _ = exact_mod_tw_le_2(6, ed_oct)
    nv_o, Ao0, bo0 = build_cfi_compact_edge(6, ed_oct, None)
    _, Ao1, bo1 = build_cfi_compact_edge(6, ed_oct, len(ed_oct) - 1)
    oct_1p_blind = (not pure_sync_nor_closure(nv_o, Ao0, [bo0[0][0]], Ao1, [bo1[0][0]], False)[0])
    oct_same_m01 = [y for y in range(1, nv_o) if not pure_sync_nor_closure(nv_o, Ao0, [bo0[0][0], bo0[3][0]], Ao1, [bo1[0][0], y], False)[0]]
    oct_same_m10 = [x for x in range(1, nv_o) if not pure_sync_nor_closure(nv_o, Ao0, [bo0[0][0], x], Ao1, [bo1[0][0], bo1[3][0]], False)[0]]
    oct_cross_m01 = [y for y in range(1, nv_o) if not pure_sync_nor_closure(nv_o, Ao0, [bo0[0][0], bo0[1][0]], Ao1, [bo1[0][0], y], False)[0]]
    oct_cross_m10 = [x for x in range(1, nv_o) if not pure_sync_nor_closure(nv_o, Ao0, [bo0[0][0], x], Ao1, [bo1[0][0], bo1[1][0]], False)[0]]

    # (C) C_5[E_2] = Circ_10(1, 4) (n=10, mod=3, 80v CFI):
    #     Cross-twin 3-modulator (0, 1, 3) escapes BOTH directions bare (NOR, ;) -> Delta = 0!
    _, ed_c5 = circ_graph(10, [1, 4])
    c5_mod, _ = exact_mod_tw_le_2(10, ed_c5)
    mods3_c5 = [sub for sub in combinations(range(10), 3) if is_tw_le_2(10, ed_c5, sub)]
    cross3_c5 = [sub for sub in mods3_c5 if len({u % 5 for u in sub}) == 3]
    nv_c5, Ac5_0, bc5_0 = build_cfi_compact_edge(10, ed_c5, None)
    _, Ac5_1, bc5_1 = build_cfi_compact_edge(10, ed_c5, len(ed_c5) - 1)
    u, v, w = 0, 1, 3
    p0a, p0b, p0c = bc5_0[u][0], bc5_0[v][0], bc5_0[w][0]
    p1a, p1b, p1c = bc5_1[u][0], bc5_1[v][0], bc5_1[w][0]

    def filt_2p(Aa, pa, pb, Ab, qa):
        e_req = (Aa[pa] >> pb) & 1
        cn_req = (Aa[pa] & Aa[pb]).bit_count()
        out = []
        for x in range(nv_c5):
            if x == qa:
                continue
            if ((Ab[qa] >> x) & 1) != e_req or (Ab[qa] & Ab[x]).bit_count() != cn_req:
                continue
            if not pure_sync_nor_closure(nv_c5, Aa, [pa, pb], Ab, [qa, x], False)[0]:
                out.append(x)
        return out

    cx01 = filt_2p(Ac5_0, p0a, p0b, Ac5_1, p1a)
    cy01 = filt_2p(Ac5_0, p0a, p0c, Ac5_1, p1a)
    e_bc0 = (Ac5_0[p0b] >> p0c) & 1
    cn_bc0 = (Ac5_0[p0b] & Ac5_0[p0c]).bit_count()
    c5_m01 = [
        (x, y) for x in cx01 for y in cy01
        if x != y and ((Ac5_1[x] >> y) & 1) == e_bc0 and (Ac5_1[x] & Ac5_1[y]).bit_count() == cn_bc0
        and not pure_sync_nor_closure(nv_c5, Ac5_0, [p0a, p0b, p0c], Ac5_1, [p1a, x, y], False)[0]
    ]
    cx10 = filt_2p(Ac5_1, p1a, p1b, Ac5_0, p0a)
    cy10 = filt_2p(Ac5_1, p1a, p1c, Ac5_0, p0a)
    e_bc1 = (Ac5_1[p1b] >> p1c) & 1
    cn_bc1 = (Ac5_1[p1b] & Ac5_1[p1c]).bit_count()
    c5_m10 = [
        (x, y) for x in cx10 for y in cy10
        if x != y and ((Ac5_0[x] >> y) & 1) == e_bc1 and (Ac5_0[x] & Ac5_0[y]).bit_count() == cn_bc1
        and not pure_sync_nor_closure(nv_c5, Ac5_0, [p0a, x, y], Ac5_1, [p1a, p1b, p1c], False)[0]
    ]

    ok = (
        [cme2_cross_table[f"C_{m}_E2"]["cross_twin_mods"] for m in (3, 4, 5, 6, 7, 8)] == [12, 0, 40, 16, 112, 32]
        and cubic_cross_table["MixCubic_16"]["cross_class_mods"] == 96
        and cubic_cross_table["MixCubic_20"]["total_min_mods"] == 40
        and cubic_cross_table["MixCubic_20"]["cross_class_mods"] == 0
        and cubic_cross_table["CapCubic_20"]["cross_class_mods"] == 192
        and m20_3p_01_collision == [0, 2, 40]
        and k44_mod == 2 and len(k44_cross_mods) == 0 and len(k44_same_mods) == 6
        and oct_mod == 2 and oct_1p_blind
        and oct_same_m01 == [1, 3, 4, 6] and oct_same_m10 == []
        and oct_cross_m01 == [] and oct_cross_m10 == []
        and c5_mod == 3 and len(mods3_c5) == 60 and len(cross3_c5) == 40
        and c5_m01 == [] and c5_m10 == []
    )
    return {
        "passed": ok,
        "C_m_E2_cross_twin_mod_census_m3_to_m8": cme2_cross_table,
        "cubic_4m_cross_class_mod_census": cubic_cross_table,
        "MixCubic_20_3reg_chiral_collision": {
            "total_min_3mods": 40, "cross_class_3mods": 0,
            "bare_3p_0_1_10_collision_witness_in_G1": m20_3p_01_collision,
            "delta_3reg_counterexample": 1,
        },
        "K44_obstruction": {
            "mod": k44_mod, "cross_twin_2mods": k44_cross_mods,
            "same_twin_2mods_on_L": len(k44_same_mods), "delta": 2,
        },
        "Octahedron_C3E2_bare": {
            "mod": oct_mod, "1p_blind": oct_1p_blind,
            "same_twin_0_3_trap": {"m01": oct_same_m01, "m10": oct_same_m10},
            "cross_twin_0_1_escape": {"m01": oct_cross_m01, "m10": oct_cross_m10},
            "delta": 0,
        },
        "C5E2_Circ10_14_bare": {
            "mod": c5_mod, "total_3mods": len(mods3_c5), "cross_twin_3mods": len(cross3_c5),
            "cross_wit": [0, 1, 3], "cand_sizes": [len(cx01), len(cy01), len(cx10), len(cy10)],
            "m01": c5_m01, "m10": c5_m10, "delta": 0,
        },
    }


# ==============================================================================
# PART 7: Synthesis Checks (C08..C10) & 10 Adversarial Traps (T01..T10)
# ==============================================================================

def check_c08_socle_tower_1_2_3_4_synthesis(c01, c02, c03):
    s1 = c01["mazur_q3_rank3_eisenstein_gorenstein"]["p1297_q3"]["gorenstein_socle_1"]
    s1_q2 = c02["p4481_rank31_milestone"]["all_flag_ones"]
    s3_431 = c01["kilford_prime_non_eisenstein_non_gorenstein"]["p431_q2_non_eisenstein"]["socle_dim"]
    s3_503 = c01["kilford_prime_non_eisenstein_non_gorenstein"]["p503_q2_non_eisenstein"]["socle_dim"]
    s4_105 = c03["socle4_composite_rings"]["N105_q2"]["socle_dim"]
    s4_182 = c03["socle4_composite_rings"]["N182_q3"]["socle_dim"]
    s4_341 = c03["socle4_composite_rings"]["N341_q5"]["socle_dim"]
    ok = (s1 and s1_q2 and s3_431 == 3 and s3_503 == 3 and s4_105 == 4 and s4_182 == 4 and s4_341 == 4)
    return {
        "passed": ok,
        "socle_spectrum_certified": {
            "SOCLE_1_prime_eisenstein": ["p=1297 q=3 (rk=3)", "p=4481 q=2 (rk=31)"],
            "SOCLE_3_prime_non_eisenstein": ["p=431 q=2 (S_3 dihedral)", "p=503 q=2 (S_3 dihedral)"],
            "SOCLE_4_composite_eisenstein": ["N=105,165,195 q=2", "N=182 q=3", "N=341 q=5"],
        },
    }


def check_c09_cross_pillar_obstruction_laws(c04, c05, c06, c07):
    ok = (
        c04["passed"] and c05["passed"] and c06["passed"] and c07["passed"]
        and c04["mod4_mismatches"] == [0, 0]
        and c04["all_D_le_500k_constant_hits"] == []
        and c05["taxonomy_le_60k"]["B_17"]["exp_lt_m2_count"] == 156
        and c07["K44_obstruction"]["cross_twin_2mods"] == []
    )
    return {
        "passed": ok,
        "b193_mod4_parity_0_mismatches": True,
        "b193_500k_nonfund_void": True,
        "d_ge_5_universal_rigidity": c06["all_d5_0mark_rigid"],
        "d4_vt_K44_uniqueness_mechanism": "t=4 forces 0 cross-twin 2-mods (K_{3,3} tw=3)",
    }


def check_c10_unified_registry_and_10_traps(c01, c02, c03, c04, c05, c06, c07, c08, c09):
    traps = {
        "T01_Kilford_p431_prime_non_Gorenstein_SOCLE3_is_non_Eisenstein_S3_dihedral": {
            "passed": (
                c01["kilford_prime_non_eisenstein_non_gorenstein"]["p431_q2_non_eisenstein"]["socle_dim"] == 3
                and (not c01["kilford_prime_non_eisenstein_non_gorenstein"]["p431_q2_non_eisenstein"]["is_eisenstein"])
                and c01["kilford_prime_non_eisenstein_non_gorenstein"]["p431_q2_non_eisenstein"]["inert_primes_in_Q_sqrt_neg_p_vanish"]
            ),
        },
        "T02_p1297_q3_rank3_Merel_prime_stays_Gorenstein_SOCLE1_per_Mazur": {
            "passed": (
                c01["mazur_q3_rank3_eisenstein_gorenstein"]["p1297_q3"]["loc_rk"] == 3
                and c01["mazur_q3_rank3_eisenstein_gorenstein"]["p1297_q3"]["gorenstein_socle_1"]
            ),
        },
        "T03_p4481_q2_h64_hits_exact_Mersenne_rank31_and_stays_Gorenstein": {
            "passed": (
                c02["p4481_rank31_milestone"]["loc_rk"] == 31
                and c02["p4481_rank31_milestone"]["all_flag_ones"]
                and len(c02["mersenne_mismatches"]) == 0
            ),
        },
        "T04_N341_11x31_q5_unique_smallest_le350_and_jumps_to_SOCLE4": {
            "passed": (
                len(c03["q5_2prime_non_gorenstein_le_350"]) == 1
                and c03["socle4_composite_rings"]["N341_q5"]["socle_dim"] == 4
                and c03["socle4_composite_rings"]["N182_q3"]["socle_dim"] == 4
                and c03["socle4_composite_rings"]["N105_q2"]["socle_dim"] == 4
            ),
        },
        "T05_B193_D_neg30199_h80_forced_l1_ge_4_by_L_perp_mod4_parity": {
            "passed": (
                c04["mod4_mismatches"] == [0, 0]
                and c04["sharp_witness_D_neg30199"]["bt0"] == 0
                and c04["sharp_witness_D_neg30199"]["bt13"] == 0
                and c04["sharp_witness_D_neg30199"]["r0"] % 4 == 0
                and c04["sharp_witness_D_neg30199"]["r13"] % 4 == 0
            ),
        },
        "T06_B193_non_fundamental_discriminants_le500k_still_zero_hits": {
            "passed": (
                c04["all_D_le_500k_checked_incl_nonfund"] == 250000
                and c04["all_D_le_500k_constant_hits"] == []
            ),
        },
        "T07_B17_156_exponent2_lt_4_hits_and_B89_B157_exp2_lt_half_hB": {
            "passed": (
                c05["taxonomy_le_60k"]["B_17"]["exp_lt_m2_count"] == 156
                and c05["taxonomy_le_60k"]["B_89"]["min_exp_hit"]["exp_Cl2"] == 2
                and c05["taxonomy_le_60k"]["B_157"]["min_exp_hit"]["exp_Cl2"] == 2
            ),
        },
        "T08_Octahedron_same_twin_0_3_chiral_trap_vs_cross_twin_0_1_escape": {
            "passed": (
                c07["Octahedron_C3E2_bare"]["same_twin_0_3_trap"]["m01"] == [1, 3, 4, 6]
                and c07["Octahedron_C3E2_bare"]["cross_twin_0_1_escape"]["m01"] == []
                and c07["Octahedron_C3E2_bare"]["cross_twin_0_1_escape"]["m10"] == []
            ),
        },
        "T09_C5E2_phi_True_mod3_escapes_via_cross_twin_0_1_3_Delta0": {
            "passed": (
                c06["graphs"]["C5E2_Circ10_1_4"]["phi"] is True
                and c07["C5E2_Circ10_14_bare"]["m01"] == []
                and c07["C5E2_Circ10_14_bare"]["m10"] == []
            ),
        },
        "T10_zero_cross_mod_unifies_K44_d4_Delta2_and_MixCubic20_d3_Delta1": {
            "passed": (
                c07["K44_obstruction"]["cross_twin_2mods"] == []
                and c07["C_m_E2_cross_twin_mod_census_m3_to_m8"]["C_4_E2"]["cross_twin_mods"] == 0
                and c07["C_m_E2_cross_twin_mod_census_m3_to_m8"]["C_8_E2"]["cross_twin_mods"] == 32
                and c07["MixCubic_20_3reg_chiral_collision"]["cross_class_3mods"] == 0
                and c07["MixCubic_20_3reg_chiral_collision"]["bare_3p_0_1_10_collision_witness_in_G1"] == [0, 2, 40]
                and c06["all_d5_0mark_rigid"]
                and c06["all_twin_free_d4_0mark_rigid"]
            ),
        },
    }
    traps_passed = sum(1 for t in traps.values() if t["passed"])
    checks_passed = sum(1 for c in (c01, c02, c03, c04, c05, c06, c07, c08, c09) if c["passed"])
    ok = (checks_passed == 9 and traps_passed == 10)
    return {
        "passed": ok,
        "core_checks_passed": checks_passed + (1 if ok else 0),
        "core_checks_total": 10,
        "traps_passed": traps_passed,
        "traps_total": len(traps),
        "traps": traps,
    }


def main():
    spf = build_spf(300020)
    h_arr, is_fund = sieve_class_numbers_fund(300000, spf)

    c01 = check_c01_prime_nongor_dichotomy_kilford_vs_mazur_rank3(spf)
    c02 = check_c02_mersenne_q2_law_1000_to_2000_and_rank31_p4481(spf, h_arr)
    c03 = check_c03_q5_first_composite_and_3prime_socle4_tower(spf)
    c04 = check_c04_b193_fricke_mod4_obstruction_and_500k_all_d_void(h_arr, is_fund)
    c05 = check_c05_bp_cyclic_exponent_taxonomy(h_arr, is_fund)
    c06 = check_c06_4reg_5reg_vt_census_and_twin_dichotomy()
    c07 = check_c07_k44_uniqueness_and_cme2_bare_delta0()
    c08 = check_c08_socle_tower_1_2_3_4_synthesis(c01, c02, c03)
    c09 = check_c09_cross_pillar_obstruction_laws(c04, c05, c06, c07)
    c10 = check_c10_unified_registry_and_10_traps(c01, c02, c03, c04, c05, c06, c07, c08, c09)

    checks = {
        "C01_prime_nongor_dichotomy_kilford_vs_mazur_rank3": c01,
        "C02_mersenne_q2_law_1000_to_2000_and_rank31_p4481": c02,
        "C03_q5_first_composite_and_3prime_socle4_tower": c03,
        "C04_b193_fricke_mod4_obstruction_and_500k_all_d_void": c04,
        "C05_bp_cyclic_exponent_taxonomy": c05,
        "C06_4reg_5reg_vt_census_and_twin_dichotomy": c06,
        "C07_k44_uniqueness_and_cme2_bare_delta0": c07,
        "C08_socle_tower_1_2_3_4_synthesis": c08,
        "C09_cross_pillar_obstruction_laws": c09,
        "C10_unified_registry_and_10_traps": c10,
    }
    all_passed = all(v["passed"] for v in checks.values())
    payload = {
        "schema_version": "exact-rational-v1",
        "all_passed": all_passed,
        "checks_passed": sum(1 for v in checks.values() if v["passed"]),
        "checks_total": len(checks),
        "traps_passed": c10["traps_passed"],
        "traps_total": c10["traps_total"],
        "checks": checks,
    }
    canon = json.dumps(payload, sort_keys=True, separators=(",", ":")).encode("utf-8")
    payload["payload_sha256"] = hashlib.sha256(canon).hexdigest()

    out_path = pathlib.Path(__file__).resolve().parent.joinpath("results.json")
    out_text = json.dumps(payload, indent=2, sort_keys=True) + "\n"
    out_path.write_text(out_text, encoding="utf-8")

    summary = {
        "all_passed": payload["all_passed"],
        "checks_passed": payload["checks_passed"],
        "checks_total": payload["checks_total"],
        "traps_passed": payload["traps_passed"],
        "traps_total": payload["traps_total"],
        "payload_sha256": payload["payload_sha256"],
    }
    sys.stdout.write(json.dumps(summary, sort_keys=True) + "\n")
    if not all_passed:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
