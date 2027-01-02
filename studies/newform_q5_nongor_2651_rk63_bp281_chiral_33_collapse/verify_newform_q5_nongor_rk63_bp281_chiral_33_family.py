#!/usr/bin/env python3
"""
Standalone Exact-Arithmetic Verifier:
  Pillar 1: First pure-newform q=5 non-Gorenstein composite Hecke algebra
            (N=2651=11*241, full 94-prime Sturm bound <=491), multiplicity-one
            failure contrasts (779, 682, 1023), prime-level q=3 Raynaud rigidity
            (509..1201 + 3-rank-2 class groups Cl_3(-3299), Cl_3(-4027)), and
            certified rank-31 DVR (p=6329) vs rank-63 Mersenne non-DVR (p=9521).
  Pillar 2: B_193 43 unblocked 16||h obstruction audit (mod 2,3,5,7 affine vs
            linear nullspaces + minimal symmetric L^2=16 miss d=10963), exact
            Eichler mass and (-d/p)=-1 phase transition (B_41, B_43, B_139, B_157
            last hits vs B_163..B_281), and universal V_4 Fricke involution across
            all 29 Fricke-fixed maximal orders (including w=6) of B_257..B_281.
  Pillar 3: Complete (3, 3) cubic Z_3-CFI collapse (K_{3,3} Aut-mixing yet mod=1,
            2xK_{2,3} phi_WL2=True yet phi_Aut=False Delta=0, degree-3 size>=3
            open twin class modulator exclusion), necessity of zero-cross-mod on
            MixCubic_12/16 (live bare (NOR, ;) Delta=0), and MixCubic_36 (m=9).

Pure Python stdlib (exact int / Fraction only). Zero floats, zero raw '/',
zero bare asserts, zero external libraries.
"""

from collections import Counter
from fractions import Fraction
import heapq
from itertools import combinations, permutations, product
import json
from pathlib import Path
import sys


# ==============================================================================
# EXACT INTEGER & RATIONAL PRIMITIVES
# ==============================================================================

def gcd_int(a, b):
    a = abs(a)
    b = abs(b)
    while b:
        a, b = b, a % b
    return a


def egcd_int(a, b):
    x0, x1 = 1, 0
    y0, y1 = 0, 1
    while b:
        q, r = divmod(a, b)
        a, b = b, r
        x0, x1 = x1, x0 - q * x1
        y0, y1 = y1, y0 - q * y1
    return a, x0, y0


def isqrt_floor(n):
    if n <= 0:
        return 0
    x = 1 << ((n.bit_length() + 1) >> 1)
    while True:
        y = (x + n // x) >> 1
        if y >= x:
            return x
        x = y


def fdiv(a, b):
    a = Fraction(a)
    b = Fraction(b)
    if b == 0:
        raise ZeroDivisionError("Exact Fraction division by zero")
    return Fraction(a.numerator * b.denominator, a.denominator * b.numerator)


def is_prime_int(n):
    if n < 2:
        return False
    if n in (2, 3):
        return True
    if n % 2 == 0 or n % 3 == 0:
        return False
    d = 5
    while d * d <= n:
        if n % d == 0 or n % (d + 2) == 0:
            return False
        d += 6
    return True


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
    while n > 1:
        p = spf[n]
        n //= p
        if n % p == 0:
            return False
    return True


def hnf_rows_int(rows, n):
    A = [list(r) for r in rows if any(r)]
    m = len(A)
    piv = 0
    for c in range(n):
        nz = [r for r in range(piv, m) if A[r][c] != 0]
        if not nz:
            continue
        while len(nz) > 1:
            best = min(nz, key=lambda r: abs(A[r][c]))
            if best != piv:
                A[piv], A[best] = A[best], A[piv]
            if A[piv][c] < 0:
                A[piv] = [-x for x in A[piv]]
            pv = A[piv][c]
            for r in range(piv + 1, m):
                if A[r][c] != 0:
                    q = A[r][c] // pv
                    rr, rp = A[r], A[piv]
                    for j in range(c, n):
                        rr[j] -= q * rp[j]
            nz = [r for r in range(piv, m) if A[r][c] != 0]
        if nz[0] != piv:
            A[piv], A[nz[0]] = A[nz[0]], A[piv]
        if A[piv][c] < 0:
            A[piv] = [-x for x in A[piv]]
        pv = A[piv][c]
        for r in range(piv):
            if A[r][c] != 0:
                q = A[r][c] // pv
                rr, rp = A[r], A[piv]
                for j in range(c, n):
                    rr[j] -= q * rp[j]
        piv += 1
    return A[:piv]


def rref_fp(rows, q):
    m = len(rows)
    if m == 0:
        return [], []
    n = len(rows[0])
    A = [[x % q for x in r] for r in rows]
    piv_cols = []
    rk = 0
    for c in range(n):
        pv = next((r for r in range(rk, m) if A[r][c] != 0), None)
        if pv is None:
            continue
        A[rk], A[pv] = A[pv], A[rk]
        inv = pow(A[rk][c], q - 2, q)
        if inv != 1:
            row_rk = A[rk]
            for j in range(c, n):
                row_rk[j] = (row_rk[j] * inv) % q
        row_rk = A[rk]
        for r in range(m):
            if r != rk and A[r][c] != 0:
                fac = A[r][c]
                row_r = A[r]
                for j in range(c, n):
                    row_r[j] = (row_r[j] - fac * row_rk[j]) % q
        piv_cols.append(c)
        rk += 1
    piv_set = set(piv_cols)
    free = [c for c in range(n) if c not in piv_set]
    ker = []
    for fc in free:
        v = [0] * n
        v[fc] = 1
        for r, pc in enumerate(piv_cols):
            v[pc] = (-A[r][fc]) % q
        ker.append(v)
    return A[:rk], ker


def rref_fp_with_pivs(rows, n, q):
    A = [[x % q for x in r] for r in rows]
    m = len(A)
    piv_cols = []
    rk = 0
    for c in range(n):
        pv = next((r for r in range(rk, m) if A[r][c] != 0), None)
        if pv is None:
            continue
        A[rk], A[pv] = A[pv], A[rk]
        inv = pow(A[rk][c], q - 2, q)
        if inv != 1:
            for j in range(c, n):
                A[rk][j] = (A[rk][j] * inv) % q
        for r in range(m):
            if r != rk and A[r][c] != 0:
                fac = A[r][c]
                for j in range(c, n):
                    A[r][j] = (A[r][j] - fac * A[rk][j]) % q
        piv_cols.append(c)
        rk += 1
    return A[:rk], piv_cols


def mat_mul_fp(A, B, q):
    n = len(A)
    return [[sum(A[i][k] * B[k][j] for k in range(n)) % q for j in range(n)] for i in range(n)]


def h_neg4p(p):
    D = -4 * p
    lim = isqrt_floor((-D) // 3)
    cnt = 0
    for a in range(1, lim + 1):
        for b in range(-a + 1, a + 1):
            num = b * b - D
            if num % (4 * a) != 0:
                continue
            c = num // (4 * a)
            if a <= c and not (a == c and b < 0):
                if gcd_int(gcd_int(a, abs(b)), c) == 1:
                    cnt += 1
    return cnt


def compose_reduce_quad(f1, f2, D):
    a1, b1, _ = f1
    a2, b2, c2 = f2
    s = (b1 + b2) // 2
    n = (b1 - b2) // 2
    g, _, y = egcd_int(a1, a2)
    g2, u, w = egcd_int(g, s)
    a3 = (a1 * a2) // (g2 * g2)
    B = b2 + 2 * (a2 // g2) * ((u * y * n - w * c2) % (a1 // g2))
    C = (B * B - D) // (4 * a3)
    a, b, c = a3, B, C
    while True:
        if -a < b <= a and a <= c:
            if a == c and b < 0:
                b = -b
            return (a, b, c)
        if a > c:
            a, b, c = c, -b, a
        else:
            q = (a - b) // (2 * a)
            if b + 2 * q * a <= -a:
                q += 1
            if b + 2 * q * a > a:
                q -= 1
            bn = b + 2 * q * a
            c = (bn * bn - D) // (4 * a)
            b = bn


def class_group_3_torsion_count(D):
    forms = []
    lim = isqrt_floor((-D) // 3)
    for a in range(1, lim + 1):
        for b in range(-a + 1, a + 1):
            num = b * b - D
            if num % (4 * a) == 0:
                c = num // (4 * a)
                if a <= c and not (a == c and b < 0):
                    if gcd_int(gcd_int(a, abs(b)), c) == 1:
                        forms.append((a, b, c))
    id_f = (1, 1, (1 - D) // 4) if D % 4 == 1 else (1, 0, (-D) // 4)
    t3 = 0
    for f in forms:
        f2 = compose_reduce_quad(f, f, D)
        f3 = compose_reduce_quad(f2, f, D)
        if f3 == id_f:
            t3 += 1
    return len(forms), t3


# ==============================================================================
# PART 1: MODULAR SYMBOLS, SPARSE MIN-DEGREE MANIN, NEWFORM SATURATION & HECKE
# ==============================================================================

_HEILBRONN_CACHE = {}


def heilbronn_merel_prime(ell):
    if ell in _HEILBRONN_CACHE:
        return _HEILBRONN_CACHE[ell]
    res = []
    for a in range(1, ell + 1):
        if ell % a == 0:
            d = ell // a
            for c in range(d):
                res.append((a, 0, c, d))
            for b in range(1, a):
                res.append((a, b, 0, d))
    for u in range(1, ell):
        for v in range(1, ell):
            rem = ell - u * v
            if rem < u + v:
                break
            for b in range(1, (rem - u) // v + 1):
                r2 = rem - b * v
                if r2 % u == 0:
                    c = r2 // u
                    if c >= 1:
                        res.append((b + u, b, c, c + v))
    _HEILBRONN_CACHE[ell] = res
    return res


def fast_manin_minus_mindeg(p):
    N = p + 1
    invp = [0] * p
    for a in range(1, p):
        invp[a] = pow(a, p - 2, p)

    def idx_pt(c, d):
        c %= p
        d %= p
        return p if c == 0 else (d * invp[c]) % p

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
        cur = s
        for nd, ns in path:
            parent[nd] = x
            psgn[nd] = cur
            cur *= ns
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
        c, d = (0, 1) if i == p else (1, i)
        add_rel2(i, idx_pt(d, -c), 1)
        add_rel2(i, idx_pt(-c, d), 1)

    reps = {}
    for i in range(N):
        r, _ = find(i)
        if not zeroed[r] and r not in reps:
            reps[r] = len(reps)
    M = len(reps)
    sym_map = [None if zeroed[find(i)[0]] else (reps[find(i)[0]], find(i)[1]) for i in range(N)]

    seen_t = set()
    rows = []
    for i in range(N):
        if i in seen_t:
            continue
        c, d = (0, 1) if i == p else (1, i)
        j = idx_pt(d, -c - d)
        c2, d2 = (0, 1) if j == p else (1, j)
        k = idx_pt(d2, -c2 - d2)
        seen_t.update((i, j, k))
        drow = {}
        for idx in (i, j, k):
            sm = sym_map[idx]
            if sm is not None:
                drow[sm[0]] = drow.get(sm[0], 0) + sm[1]
        drow = {var: Fraction(val) for var, val in drow.items() if val != 0}
        if drow:
            rows.append(drow)

    var_rows = [set() for _ in range(M)]
    for ri, r in enumerate(rows):
        for var in r:
            var_rows[var].add(ri)
    pivs = {}
    active = set(range(len(rows)))
    heap = [(len(rows[ri]), ri) for ri in active]
    heapq.heapify(heap)
    while heap:
        rlen, ri = heapq.heappop(heap)
        if ri not in active:
            continue
        row = rows[ri]
        if not row:
            active.remove(ri)
            continue
        if len(row) != rlen:
            heapq.heappush(heap, (len(row), ri))
            continue
        pv = min(row, key=lambda var: len(var_rows[var]))
        inv = fdiv(Fraction(1), row[pv])
        prow = {k: val * inv for k, val in row.items()}
        pivs[pv] = prow
        active.remove(ri)
        for var in list(row):
            var_rows[var].discard(ri)
        for rj in list(var_rows[pv]):
            other = rows[rj]
            fac = other.pop(pv)
            var_rows[pv].discard(rj)
            for k, val in prow.items():
                if k == pv:
                    continue
                nv = other.get(k, Fraction(0)) - fac * val
                if nv == 0:
                    if k in other:
                        del other[k]
                        var_rows[k].discard(rj)
                else:
                    if k not in other:
                        var_rows[k].add(rj)
                    other[k] = nv
            if other:
                heapq.heappush(heap, (len(other), rj))
            else:
                active.discard(rj)

    piv_order = list(pivs.keys())
    free_vars = [var for var in range(M) if var not in pivs]
    dim = len(free_vars)
    free_pos = {var: idx for idx, var in enumerate(free_vars)}
    var_proj = [None] * M
    for fi, fv in enumerate(free_vars):
        var_proj[fv] = {fi: Fraction(1)}
    for pv in reversed(piv_order):
        pr = pivs[pv]
        acc = {}
        for k, val in pr.items():
            if k == pv:
                continue
            for fi, coeff in var_proj[k].items():
                nv = acc.get(fi, Fraction(0)) - val * coeff
                if nv == 0:
                    acc.pop(fi, None)
                else:
                    acc[fi] = nv
        var_proj[pv] = acc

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

    den = 1
    for vp in var_proj:
        for val in vp.values():
            den = den * val.denominator // gcd_int(den, val.denominator)

    proj_nz = []
    for i in range(N):
        sm = sym_map[i]
        if sm is None:
            proj_nz.append([])
        else:
            s = sm[1]
            proj_nz.append([(fi, s * int(val * den)) for fi, val in var_proj[sm[0]].items()])
    for ci, fo in enumerate(free_orig):
        if sym_map[fo][1] == -1:
            for r in range(N):
                proj_nz[r] = [(fi, -val if fi == ci else val) for fi, val in proj_nz[r]]
    return {"p": p, "dim": dim, "free": free_orig, "proj_den": den, "proj_nz": proj_nz, "invp": invp}


def manin_hecke_ell_sparse(ms, ell):
    p, dim, free_orig, den, proj_nz, invp = (
        ms["p"], ms["dim"], ms["free"], ms["proj_den"], ms["proj_nz"], ms["invp"]
    )
    hmats = heilbronn_merel_prime(ell)
    T = [[0] * dim for _ in range(dim)]
    for col, orig in enumerate(free_orig):
        c0, d0 = (0, 1) if orig == p else (1, orig)
        acc = [0] * dim
        for a, b, c, d in hmats:
            nc = (c0 * a + d0 * c) % p
            nd = (c0 * b + d0 * d) % p
            if nc == 0 and nd == 0:
                continue
            idx = p if nc == 0 else (nd * invp[nc]) % p
            for fi, val in proj_nz[idx]:
                acc[fi] += val
        for i in range(dim):
            if acc[i] % den != 0:
                raise RuntimeError("Non-integral Hecke matrix entry")
            T[i][col] = acc[i] // den
    return T


def build_composite_manin_crt(factors):
    N = 1
    for p in factors:
        N *= p
    p1_lists = [[(0, 1)] + [(1, d) for d in range(p)] for p in factors]
    crt_e = [((N // p) * pow((N // p) % p, p - 2, p)) % N for p in factors]
    local_idx = []
    local_arr = []
    for p in factors:
        mp = {}
        arr = [[0] * p for _ in range(p)]
        for c in range(p):
            for d in range(p):
                if c == 0 and d == 0:
                    continue
                v = 0 if c == 0 else (1 + (d * pow(c, p - 2, p)) % p)
                mp[(c, d)] = v
                arr[c][d] = v
        local_idx.append(mp)
        local_arr.append(arr)
    strides = []
    st = 1
    for p in reversed(factors):
        strides.append(st)
        st *= (p + 1)
    strides.reverse()
    M_tot = st
    pts = [None] * M_tot
    for tup in product(*[range(p + 1) for p in factors]):
        idx = sum(t * s for t, s in zip(tup, strides))
        c = sum(p1_lists[i][tup[i]][0] * crt_e[i] for i in range(len(factors))) % N
        d = sum(p1_lists[i][tup[i]][1] * crt_e[i] for i in range(len(factors))) % N
        pts[idx] = (c, d)

    def p1_idx(c, d):
        idx = 0
        for p, arr, st_i in zip(factors, local_arr, strides):
            idx += arr[c % p][d % p] * st_i
        return idx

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
    rows = []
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
                drow[sm[0]] = drow.get(sm[0], 0) + sm[1]
        drow = {var: Fraction(val) for var, val in drow.items() if val != 0}
        if drow:
            rows.append(drow)

    var_rows = [set() for _ in range(M)]
    for ri, r in enumerate(rows):
        for var in r:
            var_rows[var].add(ri)
    pivs = {}
    active = set(range(len(rows)))
    heap = [(len(rows[ri]), ri) for ri in active]
    heapq.heapify(heap)
    while heap:
        rlen, ri = heapq.heappop(heap)
        if ri not in active:
            continue
        row = rows[ri]
        if not row:
            active.remove(ri)
            continue
        if len(row) != rlen:
            heapq.heappush(heap, (len(row), ri))
            continue
        pv = min(row, key=lambda var: len(var_rows[var]))
        inv = fdiv(Fraction(1), row[pv])
        prow = {k: val * inv for k, val in row.items()}
        pivs[pv] = prow
        active.remove(ri)
        for var in list(row):
            var_rows[var].discard(ri)
        for rj in list(var_rows[pv]):
            other = rows[rj]
            fac = other.pop(pv)
            var_rows[pv].discard(rj)
            for k, val in prow.items():
                if k == pv:
                    continue
                nv = other.get(k, Fraction(0)) - fac * val
                if nv == 0:
                    if k in other:
                        del other[k]
                        var_rows[k].discard(rj)
                else:
                    if k not in other:
                        var_rows[k].add(rj)
                    other[k] = nv
            if other:
                heapq.heappush(heap, (len(other), rj))
            else:
                active.discard(rj)

    piv_order = list(pivs.keys())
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

    var_proj = [None] * M
    for fi, fv in enumerate(free_vars):
        var_proj[fv] = {fi: Fraction(1)}
    for pv in reversed(piv_order):
        pr = pivs[pv]
        acc = {}
        for k, val in pr.items():
            if k == pv:
                continue
            for fi, coeff in var_proj[k].items():
                nv = acc.get(fi, Fraction(0)) - val * coeff
                if nv == 0:
                    acc.pop(fi, None)
                else:
                    acc[fi] = nv
        var_proj[pv] = acc

    den = 1
    for vp in var_proj:
        for val in vp.values():
            den = den * val.denominator // gcd_int(den, val.denominator)

    proj_nz = []
    for i in range(M_tot):
        sm = sym_map[i]
        if sm is None:
            proj_nz.append([])
        else:
            s = sm[1]
            proj_nz.append([(fi, s * int(val * den)) for fi, val in var_proj[sm[0]].items()])
    for ci, fo in enumerate(free_orig):
        if sym_map[fo][1] == -1:
            for r in range(M_tot):
                proj_nz[r] = [(fi, -val if fi == ci else val) for fi, val in proj_nz[r]]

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
        "proj_nz": proj_nz, "sl2_lifts": sl2_lifts, "p1_idx": p1_idx,
        "free_orig": free_orig, "pts": pts, "local_arr": local_arr, "strides": strides,
    }


def composite_hecke_ell(cms, ell, allow_den=False):
    N, g, den = cms["N"], cms["g"], cms["den"]
    proj_nz, sl2_lifts, p1_idx = cms["proj_nz"], cms["sl2_lifts"], cms["p1_idx"]
    T = [[0] * g for _ in range(g)]

    if N % ell != 0:
        hmats = heilbronn_merel_prime(ell)
        pts = cms["pts"]
        for col, fo in enumerate(cms["free_orig"]):
            c0, d0 = pts[fo]
            acc = [0] * g
            for a, b, c, d in hmats:
                for fi, val in proj_nz[p1_idx(c0 * a + d0 * c, c0 * b + d0 * d)]:
                    acc[fi] += val
            for i in range(g):
                T[i][col] = acc[i]
    else:
        def add_inf(col, a, m, mult):
            if m == 0:
                return
            gg = gcd_int(abs(a), abs(m))
            a //= gg
            m //= gg
            if m < 0:
                a, m = -a, -m
            pm2, qm2, pm1, qm1 = 0, 1, 1, 0
            aa, mm = a, m
            step = 0
            while mm != 0:
                q, r = divmod(aa, mm)
                p_cur = q * pm1 + pm2
                q_cur = q * qm1 + qm2
                if step % 2 == 0:
                    idx = p1_idx(qm1, q_cur)
                    sgn = -mult
                else:
                    idx = p1_idx(q_cur, qm1)
                    sgn = mult
                for fi, val in proj_nz[idx]:
                    T[fi][col] += sgn * val
                pm2, qm2, pm1, qm1 = pm1, qm1, p_cur, q_cur
                aa, mm = mm, r
                step += 1

        cosets = [(1, r, 0, ell) for r in range(ell)]
        for col, (a, b, c, d) in enumerate(sl2_lifts):
            for ma, mb, mc, md in cosets:
                na = ma * a + mb * c
                nb = ma * b + mb * d
                nc = mc * a + md * c
                nd = mc * b + md * d
                add_inf(col, na, nc, 1)
                add_inf(col, nb, nd, -1)

    if allow_den:
        return T, den
    for i in range(g):
        for j in range(g):
            if T[i][j] % den != 0:
                raise RuntimeError("Non-integral composite Hecke entry")
            T[i][j] //= den
    return T


def degeneracy_mats(cms_N, cms_M, p):
    gN, gM = cms_N["g"], cms_M["g"]
    if gM == 0:
        return [], []
    proj_M, p1_M = cms_M["proj_nz"], cms_M["p1_idx"]
    D1 = [[0] * gN for _ in range(gM)]
    Dp = [[0] * gN for _ in range(gM)]

    def add_inf(mat, col, a, m, mult):
        if m == 0:
            return
        gg = gcd_int(abs(a), abs(m))
        a //= gg
        m //= gg
        if m < 0:
            a, m = -a, -m
        pm2, qm2, pm1, qm1 = 0, 1, 1, 0
        aa, mm = a, m
        step = 0
        while mm != 0:
            q, r = divmod(aa, mm)
            p_cur = q * pm1 + pm2
            q_cur = q * qm1 + qm2
            if step % 2 == 0:
                idx = p1_M(qm1, q_cur)
                sgn = -mult
            else:
                idx = p1_M(q_cur, qm1)
                sgn = mult
            for fi, val in proj_M[idx]:
                mat[fi][col] += sgn * val
            pm2, qm2, pm1, qm1 = pm1, qm1, p_cur, q_cur
            aa, mm = mm, r
            step += 1

    for col, (a, b, c, d) in enumerate(cms_N["sl2_lifts"]):
        for fi, val in proj_M[p1_M(c, d)]:
            D1[fi][col] += val
        add_inf(Dp, col, p * a, c, 1)
        add_inf(Dp, col, p * b, d, -1)
    return D1, Dp


def build_new_space_saturated(factors):
    cms_N = build_composite_manin_crt(factors)
    g = cms_N["g"]
    rows_deg = []
    sub_genera = {}
    for idx_p, p in enumerate(factors):
        sub = factors[:idx_p] + factors[idx_p + 1:]
        cms_M = build_composite_manin_crt(sub)
        sub_genera[str(sub)] = cms_M["g"]
        D1, Dp = degeneracy_mats(cms_N, cms_M, p)
        rows_deg.extend(D1)
        rows_deg.extend(Dp)
    if not rows_deg:
        I_g = [[1 if i == j else 0 for j in range(g)] for i in range(g)]
        return cms_N, g, sub_genera, lambda T: T, I_g, [[(i, 1)] for i in range(g)]

    M = [row[:] for row in rows_deg]
    m = len(M)
    U_cols = [[1 if i == j else 0 for i in range(g)] for j in range(g)]
    Uinv = [[1 if i == j else 0 for j in range(g)] for i in range(g)]
    rk = 0
    for row_i in range(m):
        while True:
            nz = [c for c in range(rk, g) if M[row_i][c] != 0]
            if not nz:
                break
            piv = min(nz, key=lambda c: abs(M[row_i][c]))
            if piv != rk:
                for rr in range(row_i, m):
                    M[rr][rk], M[rr][piv] = M[rr][piv], M[rr][rk]
                U_cols[rk], U_cols[piv] = U_cols[piv], U_cols[rk]
                Uinv[rk], Uinv[piv] = Uinv[piv], Uinv[rk]
            if len(nz) == 1:
                rk += 1
                break
            pv_val = M[row_i][rk]
            for c in range(rk + 1, g):
                if M[row_i][c] != 0:
                    num = M[row_i][c]
                    q = (2 * num + (pv_val if (num >= 0) == (pv_val > 0) else -pv_val)) // (2 * pv_val)
                    if q == 0:
                        q = 1 if (num > 0) == (pv_val > 0) else -1
                    for rr in range(row_i, m):
                        if M[rr][rk] != 0:
                            M[rr][c] -= q * M[rr][rk]
                    uc, ur = U_cols[c], U_cols[rk]
                    for i in range(g):
                        if ur[i] != 0:
                            uc[i] -= q * ur[i]
                    ir, ic = Uinv[rk], Uinv[c]
                    for j in range(g):
                        if ic[j] != 0:
                            ir[j] += q * ic[j]

    d_new = g - rk
    if d_new == 0:
        return cms_N, 0, sub_genera, lambda T: [], [], []

    S_cols = U_cols[rk:]
    S_nz = [[(i, val) for i, val in enumerate(S_cols[j]) if val != 0] for j in range(d_new)]
    Uinv_top_nz = [[(k, val) for k, val in enumerate(Uinv[i]) if val != 0] for i in range(rk)]
    Uinv_bot_nz = [[(k, val) for k, val in enumerate(Uinv[rk + i]) if val != 0] for i in range(d_new)]

    def restrict(T):
        W = [[sum(T[k][idx] * val for idx, val in S_nz[j]) for j in range(d_new)] for k in range(g)]
        for i in range(rk):
            nz_row = Uinv_top_nz[i]
            for j in range(d_new):
                if sum(val * W[k][j] for k, val in nz_row) != 0:
                    raise RuntimeError("Hecke operator failed to preserve saturated newform lattice")
        return [[sum(val * W[k][j] for k, val in Uinv_bot_nz[i]) for j in range(d_new)] for i in range(d_new)]

    return cms_N, d_new, sub_genera, restrict, S_cols, Uinv_bot_nz


def intersect_ker_fp(mats, g, q, H=None):
    if g == 0:
        return []
    if H is not None and len(H) == 0:
        return [[1 if i == j else 0 for j in range(g)] for i in range(g)]
    H_nz = None if H is None else [[(i, val) for i, val in enumerate(h) if val != 0] for h in H]
    V = None
    for M in mats:
        if V is None:
            if H_nz is None:
                eqs = [[x % q for x in row] for row in M]
            else:
                eqs = [[sum(val * M[i][j] for i, val in h_nz) % q for j in range(g)] for h_nz in H_nz]
            _, V = rref_fp(eqs, q)
            if not V:
                return []
        else:
            dv = len(V)
            V_nz = [[(j, val) for j, val in enumerate(v) if val != 0] for v in V]
            MV = [[sum(M[i][j] * val for j, val in v_nz) % q for v_nz in V_nz] for i in range(g)]
            if H_nz is None:
                eqs = MV
            else:
                eqs = [[sum(val * MV[i][col] for i, val in h_nz) % q for col in range(dv)] for h_nz in H_nz]
            _, coeffs = rref_fp(eqs, q)
            if not coeffs:
                return []
            V = [[sum(c[t] * V[t][j] for t in range(dv)) % q for j in range(g)] for c in coeffs]
    return V if V is not None else []


def flag_fp_fast(mats, g, q):
    prev_dim = 0
    W = []
    flag = []
    for _ in range(g + 1):
        H = None if not W else rref_fp(W, q)[1]
        W_next = intersect_ker_fp(mats, g, q, H)
        if len(W_next) == prev_dim:
            break
        flag.append(len(W_next) - prev_dim)
        prev_dim = len(W_next)
        W = W_next
    return flag


def extract_local_fq_ring(E_dict, ells_order, d_space, q):
    mats = [E_dict[e] for e in ells_order]
    W = []
    ker_dims = []
    for _ in range(d_space + 1):
        H = None if not W else rref_fp(W, q)[1]
        W_next = intersect_ker_fp(mats, d_space, q, H)
        if len(W_next) == len(W):
            break
        W = W_next
        ker_dims.append(len(W))
    rW = len(W)
    if rW == 0:
        return {"dim_W": 0, "dim_ring": 0, "socle_dim": 0}
    R_W, pcols_W = rref_fp_with_pivs(W, d_space, q)

    def restrict_W(M):
        out = [[0] * rW for _ in range(rW)]
        for j in range(rW):
            v = R_W[j]
            for i, pc in enumerate(pcols_W):
                out[i][j] = sum(M[pc][k] * v[k] for k in range(d_space)) % q
        return out

    gens_W = {e: restrict_W(E_dict[e]) for e in ells_order}
    I_W = [[1 if i == j else 0 for j in range(rW)] for i in range(rW)]
    pivs = {}
    basis_mats = []
    basis_names = []

    def try_add(M, name):
        vec = [x % q for row in M for x in row]
        for c, pr in pivs.items():
            if vec[c]:
                fac = vec[c]
                for j in range(rW * rW):
                    vec[j] = (vec[j] - fac * pr[j]) % q
        c = next((j for j, x in enumerate(vec) if x != 0), None)
        if c is None:
            return False
        inv = pow(vec[c], q - 2, q)
        pivs[c] = [(x * inv) % q for x in vec]
        basis_mats.append(M)
        basis_names.append(name)
        return True

    try_add(I_W, "1")
    idx = 0
    while idx < len(basis_mats):
        cur = basis_mats[idx]
        cname = basis_names[idx]
        idx += 1
        for e in ells_order:
            prod = mat_mul_fp(cur, gens_W[e], q)
            nname = f"E_{e}" if cname == "1" else f"{cname}*E_{e}"
            try_add(prod, nname)

    d_ring = len(basis_mats)
    flat_B = [[x % q for row in M for x in row] for M in basis_mats]
    flat_T = [[flat_B[j][i] for j in range(d_ring)] for i in range(rW * rW)]
    pcols_B = []
    A_tmp = [r[:] for r in flat_T]
    rk = 0
    for c in range(d_ring):
        pv = next((r for r in range(rk, rW * rW) if A_tmp[r][c] != 0), None)
        if pv is None:
            raise RuntimeError("Singular ring basis")
        A_tmp[rk], A_tmp[pv] = A_tmp[pv], A_tmp[rk]
        inv = pow(A_tmp[rk][c], q - 2, q)
        for j in range(c, d_ring):
            A_tmp[rk][j] = (A_tmp[rk][j] * inv) % q
        for r in range(rW * rW):
            if r != rk and A_tmp[r][c] != 0:
                fac = A_tmp[r][c]
                for j in range(c, d_ring):
                    A_tmp[r][j] = (A_tmp[r][j] - fac * A_tmp[rk][j]) % q
        pcols_B.append(pv)
        rk += 1
    P_sub = [
        [flat_B[j][pcols_B[i]] for j in range(d_ring)] + [1 if i == k else 0 for k in range(d_ring)]
        for i in range(d_ring)
    ]
    for c in range(d_ring):
        pv = next(r for r in range(c, d_ring) if P_sub[r][c] != 0)
        P_sub[c], P_sub[pv] = P_sub[pv], P_sub[c]
        inv = pow(P_sub[c][c], q - 2, q)
        for j in range(c, 2 * d_ring):
            P_sub[c][j] = (P_sub[c][j] * inv) % q
        for r in range(d_ring):
            if r != c and P_sub[r][c] != 0:
                fac = P_sub[r][c]
                for j in range(c, 2 * d_ring):
                    P_sub[r][j] = (P_sub[r][j] - fac * P_sub[c][j]) % q
    P_inv = [row[d_ring:] for row in P_sub]

    def coords(M):
        v = [M[pcols_B[i] // rW][pcols_B[i] % rW] for i in range(d_ring)]
        return [sum(P_inv[i][k] * v[k] for k in range(d_ring)) % q for i in range(d_ring)]

    m_mats = basis_mats[1:]
    comm_ok = all(mat_mul_fp(A, B, q) == mat_mul_fp(B, A, q) for A in basis_mats for B in basis_mats)
    m2_vecs = [coords(mat_mul_fp(A, B, q)) for A in m_mats for B in m_mats]
    m2_rref, _ = rref_fp(m2_vecs, q) if m2_vecs else ([], [])
    dim_m = len(m_mats)
    dim_m2 = len(m2_rref)
    cot_mod_q = dim_m - dim_m2

    soc_eqs = []
    for gen in m_mats:
        cols = [coords(mat_mul_fp(gen, B, q)) for B in basis_mats]
        for r in range(d_ring):
            soc_eqs.append([cols[c][r] for c in range(d_ring)])
    _, soc_ker = rref_fp(soc_eqs, q) if soc_eqs else ([], [])
    soc_verified = True
    for sv in soc_ker:
        S_mat = [[sum(sv[k] * basis_mats[k][i][j] for k in range(d_ring)) % q for j in range(rW)] for i in range(rW)]
        for gen in m_mats:
            P_mat = mat_mul_fp(gen, S_mat, q)
            if any(P_mat[i][j] != 0 for i in range(rW) for j in range(rW)):
                soc_verified = False

    return {
        "dim_W": rW,
        "dim_ring": d_ring,
        "basis_names": basis_names,
        "basis_mats_on_W": basis_mats,
        "commutative": comm_ok,
        "ker_dims": ker_dims,
        "cot_mod_q": cot_mod_q,
        "dim_m2": dim_m2,
        "socle_dim": len(soc_ker),
        "socle_basis": soc_ker,
        "socle_annihilation_verified": soc_verified,
        "R_W": R_W,
        "pcols_W": pcols_W,
    }


def certify_prime_eisenstein_mod4_fast(p, ells):
    ms = fast_manin_minus_mindeg(p)
    g = ms["dim"]
    E_int = {}
    E2m = {}
    for e in ells:
        M = manin_hecke_ell_sparse(ms, e)
        Ei = [[M[i][j] - (e + 1 if i == j else 0) for j in range(g)] for i in range(g)]
        E_int[e] = Ei
        E2m[e] = [sum(((Ei[i][j] & 1) << j) for j in range(g)) for i in range(g)]

    def ker_f2(rows):
        pivs = {}
        for r in rows:
            x = r
            while x:
                b = x.bit_length() - 1
                if b in pivs:
                    x ^= pivs[b]
                else:
                    for pb in sorted(pivs, reverse=True):
                        if pb < b and ((x >> pb) & 1):
                            x ^= pivs[pb]
                    for pb in list(pivs):
                        if (pivs[pb] >> b) & 1:
                            pivs[pb] ^= x
                    pivs[b] = x
                    break
        return [
            (1 << fc) | sum((1 << b) for b, row in pivs.items() if (row >> fc) & 1)
            for fc in range(g) if fc not in pivs
        ]

    def make_solver(X):
        pivs = {}
        piv_rhs = {}
        checks = []
        for i in range(g):
            x, op = X[i], 1 << i
            while x:
                b = x.bit_length() - 1
                if b in pivs:
                    x ^= pivs[b]
                    op ^= piv_rhs[b]
                else:
                    for pb in sorted(pivs, reverse=True):
                        if pb < b and ((x >> pb) & 1):
                            x ^= pivs[pb]
                            op ^= piv_rhs[pb]
                    for pb in list(pivs):
                        if (pivs[pb] >> b) & 1:
                            pivs[pb] ^= x
                            piv_rhs[pb] ^= op
                    pivs[b] = x
                    piv_rhs[b] = op
                    break
            else:
                checks.append(op)

        def solve(rhs):
            for chk in checks:
                if (chk & rhs).bit_count() & 1:
                    return None
            sol = 0
            for b, op in piv_rhs.items():
                if (op & rhs).bit_count() & 1:
                    sol |= (1 << b)
            return sol

        return solve

    k1 = ker_f2([r for e in ells for r in E2m[e]])
    if len(k1) != 1:
        raise RuntimeError(f"Expected 1-dim Eisenstein mod-2 socle for prime p={p}, got {len(k1)}")

    chain_lens = {}
    best = (0, None, None, None, None, None)
    for e in ells:
        slv = make_solver(E2m[e])
        ch = [k1[0]]
        while len(ch) < 80:
            nxt = slv(ch[-1])
            if nxt is None:
                break
            ch.append(nxt)
        chain_lens[f"E_{e}"] = len(ch)
        if len(ch) > best[0]:
            best = (len(ch), f"E_{e}", E_int[e], E2m[e], ch, slv)

    r, x_nm, X_int, X2, chain, slv = best
    # Verify exact Jordan relation X2 * chain[k] == chain[k-1] and X2 * chain[0] == 0
    for k in range(r):
        expected = 0 if k == 0 else chain[k - 1]
        img = sum((((X2[i] & chain[k]).bit_count() & 1) << i) for i in range(g))
        if img != expected:
            raise RuntimeError("Jordan chain step verification failed")

    # Verify all E_ell preserve span(chain)
    piv_c = {}
    for cv in chain:
        x = cv
        for b, row in piv_c.items():
            if (x >> b) & 1:
                x ^= row
        piv_c[x.bit_length() - 1] = x

    def in_chain(vec):
        x = vec
        for b, row in piv_c.items():
            if (x >> b) & 1:
                x ^= row
        return x == 0

    all_closed = all(
        in_chain(sum((((E2m[e][i] & cv).bit_count() & 1) << i) for i in range(g)))
        for e in ells for cv in chain
    )

    # Exact mod-4 DVR theorem: X_int^r v_0 = 2 * u (mod 4); DVR <=> u not in im(X mod 2)
    X4 = [[c & 3 for c in row] for row in X_int]
    v_cur = [(chain[-1] >> i) & 1 for i in range(g)]
    for _ in range(r):
        v_cur = [sum(X4[i][j] * v_cur[j] for j in range(g)) & 3 for i in range(g)]
    if any(c & 1 for c in v_cur):
        raise RuntimeError("X^r v_0 failed mod-2 vanishing")
    u_mask = sum(((c >> 1) << i) for i, c in enumerate(v_cur))
    is_dvr = (slv(u_mask) is None)

    return {
        "p": p,
        "p_mod_16": p % 16,
        "h_neg4p": h_neg4p(p),
        "g": g,
        "socle_dim_mod2": len(k1),
        "loc_rk": r,
        "gen": x_nm,
        "chain_lens": chain_lens,
        "chain_closed_all_ells": all_closed,
        "dvr": is_dvr,
    }


# ==============================================================================
# PART 2: DEFINITE QUATERNION ALGEBRAS B_p, EICHLER MASS & V_4 FRICKE INVOLUTION
# ==============================================================================

def qmul(a, b, q, p):
    a0, a1, a2, a3 = a
    b0, b1, b2, b3 = b
    return (
        a0 * b0 - q * a1 * b1 - p * a2 * b2 - q * p * a3 * b3,
        a0 * b1 + a1 * b0 + p * (a2 * b3 - a3 * b2),
        a0 * b2 + a2 * b0 - q * (a1 * b3 - a3 * b1),
        a0 * b3 + a3 * b0 + (a1 * b2 - a2 * b1),
    )


def qconj(a):
    return (a[0], -a[1], -a[2], -a[3])


def qnorm(a, q, p):
    return a[0] * a[0] + q * a[1] * a[1] + p * a[2] * a[2] + q * p * a[3] * a[3]


def find_q_aux_1mod4(p):
    for q in (3, 7, 11, 19, 23, 31, 43, 47):
        if p == q:
            continue
        if pow(p % q, (q - 1) // 2, q) == q - 1:
            c = next(t for t in range(1, q) if (t * t + p) % q == 0)
            return q, c
    raise RuntimeError(f"No auxiliary q found for p={p}")


def build_maximal_order_qp(p, q, c_mod_q):
    if (c_mod_q * c_mod_q + p) % q != 0:
        raise RuntimeError(f"Invalid auxiliary c_mod_q for B_{p}, q={q}")
    return [
        (Fraction(1), Fraction(0), Fraction(0), Fraction(0)),
        (Fraction(1, 2), Fraction(1, 2), Fraction(0), Fraction(0)),
        (Fraction(0), Fraction(0), Fraction(1, 2), Fraction(1, 2)),
        (Fraction(0), Fraction(c_mod_q, q), Fraction(0), Fraction(1, q)),
    ]


def build_maximal_order_3mod4(p):
    return [
        (Fraction(1), Fraction(0), Fraction(0), Fraction(0)),
        (Fraction(0), Fraction(1), Fraction(0), Fraction(0)),
        (Fraction(1, 2), Fraction(0), Fraction(1, 2), Fraction(0)),
        (Fraction(0), Fraction(1, 2), Fraction(0), Fraction(1, 2)),
    ]


def ideal_from_gens(gens):
    den = 1
    for v in gens:
        for x in v:
            den = den * x.denominator // gcd_int(den, x.denominator)
    H = hnf_rows_int([[int(x * den) for x in v] for v in gens], 4)
    return [tuple(Fraction(x, den) for x in row) for row in H]


def norm_of_ideal(B):
    M = [[Fraction(x) for x in row] for row in B]
    det = Fraction(1)
    for c in range(4):
        pv = next(r for r in range(c, 4) if M[r][c] != 0)
        if pv != c:
            M[c], M[pv] = M[pv], M[c]
            det = -det
        det *= M[c][c]
        inv = fdiv(Fraction(1), M[c][c])
        for r in range(c + 1, 4):
            fac = M[r][c] * inv
            for j in range(c, 4):
                M[r][j] -= fac * M[c][j]
    return abs(det)


def count_quat_reps(B, scale_norm, q, p, max_n):
    def ip4(u, v):
        return u[0] * v[0] + q * u[1] * v[1] + p * u[2] * v[2] + q * p * u[3] * v[3]

    L = [list(v) for v in B]

    def gs4():
        bs = []
        mu = [[Fraction(0)] * 4 for _ in range(4)]
        nm = []
        for i in range(4):
            v = L[i][:]
            for j in range(i):
                mu[i][j] = fdiv(ip4(L[i], bs[j]), nm[j])
                v = [v[t] - mu[i][j] * bs[j][t] for t in range(4)]
            bs.append(v)
            nm.append(ip4(v, v))
        return bs, mu, nm

    bs, mu, nm = gs4()
    k = 1
    while k < 4:
        for j in range(k - 1, -1, -1):
            r = (mu[k][j] + Fraction(1, 2)).numerator // (mu[k][j] + Fraction(1, 2)).denominator
            if r != 0:
                L[k] = [L[k][t] - r * L[j][t] for t in range(4)]
                bs, mu, nm = gs4()
        if nm[k] >= Fraction(3, 4) * nm[k - 1] - mu[k][k - 1] * mu[k][k - 1] * nm[k - 1]:
            k += 1
        else:
            L[k], L[k - 1] = L[k - 1], L[k]
            bs, mu, nm = gs4()
            k = max(k - 1, 1)

    target_max = scale_norm * max_n
    counts = [0] * (max_n + 1)
    c_vec = [0, 0, 0, 0]

    def rec(idx, rem):
        if idx < 0:
            v = [sum(c_vec[i] * L[i][t] for i in range(4)) for t in range(4)]
            val = ip4(v, v)
            ratio = fdiv(val, scale_norm)
            if ratio.denominator == 1:
                iv = int(ratio)
                if 0 <= iv <= max_n:
                    counts[iv] += 1
            return
        shift = sum(c_vec[j] * mu[j][idx] for j in range(idx + 1, 4))
        rad_sq = fdiv(rem, nm[idx])
        if rad_sq < 0:
            return
        rad_num = rad_sq.numerator * rad_sq.denominator
        r_ceil = isqrt_floor(rad_num) + 1
        rad_f = Fraction(r_ceil, rad_sq.denominator)
        lo_f = -shift - rad_f
        hi_f = -shift + rad_f
        lo = lo_f.numerator // lo_f.denominator
        hi = hi_f.numerator // hi_f.denominator + 1
        for x in range(lo, hi + 1):
            d = Fraction(x) + shift
            rem_next = rem - d * d * nm[idx]
            if rem_next >= 0:
                c_vec[idx] = x
                rec(idx - 1, rem_next)

    rec(3, target_max)
    return counts


def lll_reduce_pure3(order_bas, q, p):
    gens3 = [(2 * v[1], 2 * v[2], 2 * v[3]) for v in order_bas]
    den = 1
    for v in gens3:
        for x in v:
            den = den * x.denominator // gcd_int(den, x.denominator)
    H = hnf_rows_int([[int(x * den) for x in v] for v in gens3], 3)
    L = [[Fraction(x, den) for x in row] for row in H]

    def ip3(u, v):
        return q * u[0] * v[0] + p * u[1] * v[1] + q * p * u[2] * v[2]

    def gs3():
        bs = []
        mu = [[Fraction(0)] * 3 for _ in range(3)]
        nm = []
        for i in range(3):
            v = L[i][:]
            for j in range(i):
                mu[i][j] = fdiv(ip3(L[i], bs[j]), nm[j])
                v = [v[t] - mu[i][j] * bs[j][t] for t in range(3)]
            bs.append(v)
            nm.append(ip3(v, v))
        return bs, mu, nm

    bs, mu, nm = gs3()
    k = 1
    while k < 3:
        for j in range(k - 1, -1, -1):
            r = (mu[k][j] + Fraction(1, 2)).numerator // (mu[k][j] + Fraction(1, 2)).denominator
            if r != 0:
                L[k] = [L[k][t] - r * L[j][t] for t in range(3)]
                bs, mu, nm = gs3()
        if nm[k] >= Fraction(3, 4) * nm[k - 1] - mu[k][k - 1] * mu[k][k - 1] * nm[k - 1]:
            k += 1
        else:
            L[k], L[k - 1] = L[k - 1], L[k]
            bs, mu, nm = gs3()
            k = max(k - 1, 1)
    G = [[ip3(L[i], L[j]) for j in range(3)] for i in range(3)]
    return L, G


def prep_gross_3d_int(order_bas, q, p):
    L, G = lll_reduce_pure3(order_bas, q, p)
    G2 = [[int(2 * G[i][j]) for j in range(3)] for i in range(3)]
    a, b, c = int(G[0][0]), int(G[1][1]), int(G[2][2])
    g01, g02, g12 = G2[0][1], G2[0][2], G2[1][2]
    d1 = 4 * a * b - g01 * g01
    det = (
        4 * a * b * c
        + g01 * g02 * g12
        - a * g12 * g12
        - b * g02 * g02
        - c * g01 * g01
    )
    return {
        "L": L, "G": G, "a": a, "b": b, "c": c,
        "g01": g01, "g02": g02, "g12": g12, "d1": d1, "det": det,
    }


def theta_gross_int(pr, max_n):
    a, b, c = pr["a"], pr["b"], pr["c"]
    g01, g02, g12 = pr["g01"], pr["g02"], pr["g12"]
    d1, det = pr["d1"], pr["det"]
    counts = [0] * (max_n + 1)
    counts[0] = 1
    zmax = isqrt_floor((max_n * d1) // det)
    for z in range(-zmax, zmax + 1):
        rem_num = max_n * d1 - det * z * z
        if rem_num < 0:
            continue
        ymid_num = (g01 * g02 - 2 * a * g12) * z
        rad_y_sq = 4 * a * rem_num
        rad_y = isqrt_floor(rad_y_sq)
        ylo = (ymid_num - rad_y + d1 - 1) // d1
        yhi = (ymid_num + rad_y) // d1
        for y in range(ylo, yhi + 1):
            lin = g01 * y + g02 * z
            q_yz = b * y * y + g12 * y * z + c * z * z
            disc = lin * lin - 4 * a * (q_yz - max_n)
            if disc < 0:
                continue
            sd = isqrt_floor(disc)
            xlo = (-lin - sd + 2 * a - 1) // (2 * a)
            xhi = (-lin + sd) // (2 * a)
            for x in range(xlo, xhi + 1):
                if x == 0 and y == 0 and z == 0:
                    continue
                val = a * x * x + lin * x + q_yz
                if 0 < val <= max_n:
                    counts[val] += 1
    return counts


def compute_bp_left_orders(p, q, O0, split_primes, target_mass):
    covol_O0 = norm_of_ideal(O0)

    def ideal_norm_exact(I):
        rat = fdiv(norm_of_ideal(I), covol_O0)
        sn = isqrt_floor(rat.numerator)
        sd = isqrt_floor(rat.denominator)
        if sn * sn != rat.numerator or sd * sd != rat.denominator:
            raise RuntimeError("Non-square ideal covolume ratio")
        return Fraction(sn, sd)

    def from_O0(vec):
        return tuple(sum(vec[k] * O0[k][t] for k in range(4)) for t in range(4))

    def split_norm_ideals(ell):
        x0 = y0 = None
        for xv in range(ell):
            rhs = (-q - xv * xv) % ell
            for yv in range(ell):
                if (p * yv * yv) % ell == rhs:
                    x0, y0 = xv, yv
                    break
            if x0 is not None:
                break
        if x0 is None:
            raise RuntimeError(f"Failed splitting mod {ell}")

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

    # Exact theta-fingerprint bucket acceleration: I ~ J => O_L(I) ~= O_L(J) => identical Gross theta!
    def left_order_of(I, nI):
        prod = ideal_from_gens([qmul(a, qconj(b), q, p) for a in I for b in I])
        return [tuple(fdiv(x, nI) for x in v) for v in prod]

    def order_sig(lo):
        return tuple(theta_gross_int(prep_gross_3d_int(lo, q, p), 40))

    sig0 = order_sig(O0)
    u0 = count_quat_reps(O0, Fraction(1), q, p, 1)[1]
    classes = [(O0, Fraction(1), O0, sig0)]
    sig_buckets = {sig0: [0]}
    units = [u0]
    mass_cur = Fraction(1, u0)

    for ell in split_primes:
        if mass_cur == target_mass:
            break
        for I in split_norm_ideals(ell):
            nI = ideal_norm_exact(I)
            lo_I = left_order_of(I, nI)
            sig_I = order_sig(lo_I)
            equiv = False
            for idx_j in sig_buckets.get(sig_I, []):
                J, nJ, _, _ = classes[idx_j]
                prod = ideal_from_gens([qmul(a, qconj(b), q, p) for a in I for b in J])
                if count_quat_reps(prod, nI * nJ, q, p, 1)[1] > 0:
                    equiv = True
                    break
            if not equiv:
                u_new = count_quat_reps(lo_I, Fraction(1), q, p, 1)[1]
                new_idx = len(classes)
                classes.append((I, nI, lo_I, sig_I))
                sig_buckets.setdefault(sig_I, []).append(new_idx)
                units.append(u_new)
                mass_cur += Fraction(1, u_new)
                if mass_cur == target_mass:
                    break

    if mass_cur != target_mass:
        raise RuntimeError(f"Incomplete Eichler mass for B_{p}: {mass_cur} != {target_mass}")
    return {
        "p": p, "h": len(classes), "units": units, "mass": mass_cur,
        "left_orders": [c[2] for c in classes],
    }


def find_fricke_perp_with_pi(order_bas, q, p):
    pr = prep_gross_3d_int(order_bas, q, p)
    a, b, c = pr["a"], pr["b"], pr["c"]
    g01, g02, g12 = pr["g01"], pr["g02"], pr["g12"]
    d1, det = pr["d1"], pr["det"]
    target = 4 * p
    zmax = isqrt_floor((target * d1) // det)
    pi_coords = None
    for z in range(-zmax, zmax + 1):
        rem_num = target * d1 - det * z * z
        if rem_num < 0:
            continue
        ymid_num = (g01 * g02 - 2 * a * g12) * z
        rad_y = isqrt_floor(4 * a * rem_num)
        ylo = (ymid_num - rad_y + d1 - 1) // d1
        yhi = (ymid_num + rad_y) // d1
        for y in range(ylo, yhi + 1):
            lin = g01 * y + g02 * z
            q_yz = b * y * y + g12 * y * z + c * z * z
            disc = lin * lin - 4 * a * (q_yz - target)
            if disc < 0:
                continue
            sd = isqrt_floor(disc)
            if sd * sd != disc:
                continue
            for num in (-lin - sd, -lin + sd):
                if num % (2 * a) == 0:
                    x = num // (2 * a)
                    if a * x * x + lin * x + q_yz == target:
                        pi_coords = (x, y, z)
                        break
            if pi_coords is not None:
                break
        if pi_coords is not None:
            break
    if pi_coords is None:
        raise RuntimeError(f"No Fricke norm-4p element found in fixed order for B_{p}")

    G2 = [[int(2 * pr["G"][i][j]) for j in range(3)] for i in range(3)]
    px, py, pz = pi_coords
    row = [
        G2[0][0] * px + G2[0][1] * py + G2[0][2] * pz,
        G2[1][0] * px + G2[1][1] * py + G2[1][2] * pz,
        G2[2][0] * px + G2[2][1] * py + G2[2][2] * pz,
    ]
    gg = gcd_int(gcd_int(abs(row[0]), abs(row[1])), abs(row[2]))
    row = [r // gg for r in row]
    # Exact unimodular kernel basis of 1x3 primitive row
    U = [[1, 0, 0], [0, 1, 0], [0, 0, 1]]
    rv = row[:]
    while sum(1 for x in rv if x != 0) > 1:
        nz = [i for i in range(3) if rv[i] != 0]
        piv = min(nz, key=lambda i: abs(rv[i]))
        for j in nz:
            if j != piv:
                qv = rv[j] // rv[piv]
                rv[j] -= qv * rv[piv]
                for t in range(3):
                    U[t][j] -= qv * U[t][piv]
    nz_col = next(i for i in range(3) if rv[i] != 0)
    kcols = [i for i in range(3) if i != nz_col]
    v1 = [U[t][kcols[0]] for t in range(3)]
    v2 = [U[t][kcols[1]] for t in range(3)]

    def ip_g(u, v):
        return sum(u[i] * G2[i][j] * v[j] for i in range(3) for j in range(3)) // 2

    A = ip_g(v1, v1)
    B = sum(v1[i] * G2[i][j] * v2[j] for i in range(3) for j in range(3))
    C = ip_g(v2, v2)
    while True:
        if A > C:
            A, B, C = C, -B, A
        if -A < B <= A:
            if A == C and B < 0:
                B = -B
            break
        qv = (A - B) // (2 * A)
        if B + 2 * qv * A <= -A:
            qv += 1
        if B + 2 * qv * A > A:
            qv -= 1
        Bn = B + 2 * qv * A
        Cn = A * qv * qv + B * qv + C
        B, C = Bn, Cn
    disc = B * B - 4 * A * C
    return (A, B, C), disc, pi_coords, pr


def binary_theta_int(form, max_n):
    A, B, C = form
    D_abs = 4 * A * C - B * B
    counts = [0] * (max_n + 1)
    counts[0] = 1
    ymax = isqrt_floor((4 * A * max_n) // D_abs)
    for y in range(-ymax, ymax + 1):
        disc = B * B * y * y - 4 * A * (C * y * y - max_n)
        if disc < 0:
            continue
        sd = isqrt_floor(disc)
        xlo = (-B * y - sd + 2 * A - 1) // (2 * A)
        xhi = (-B * y + sd) // (2 * A)
        for x in range(xlo, xhi + 1):
            if x == 0 and y == 0:
                continue
            val = A * x * x + B * x * y + C * y * y
            if 0 < val <= max_n:
                counts[val] += 1
    return counts


def verify_v4_orbit_decomposition(pr, pi_coords, p, max_d):
    a, b, c = pr["a"], pr["b"], pr["c"]
    g01, g02, g12 = pr["g01"], pr["g02"], pr["g12"]
    d1, det = pr["d1"], pr["det"]
    G2 = [[int(2 * pr["G"][i][j]) for j in range(3)] for i in range(3)]
    px, py, pz = pi_coords
    pi_row = [
        G2[0][0] * px + G2[0][1] * py + G2[0][2] * pz,
        G2[1][0] * px + G2[1][1] * py + G2[1][2] * pz,
        G2[2][0] * px + G2[2][1] * py + G2[2][2] * pz,
    ]
    all_tau_integral = True
    inert_comm_total = 0
    pdiv_comm_at_4p = 0
    free_counts = {}
    perp_counts = {}
    zmax = isqrt_floor((max_d * d1) // det)
    for z in range(-zmax, zmax + 1):
        rem_num = max_d * d1 - det * z * z
        if rem_num < 0:
            continue
        ymid_num = (g01 * g02 - 2 * a * g12) * z
        rad_y = isqrt_floor(4 * a * rem_num)
        ylo = (ymid_num - rad_y + d1 - 1) // d1
        yhi = (ymid_num + rad_y) // d1
        for y in range(ylo, yhi + 1):
            lin = g01 * y + g02 * z
            q_yz = b * y * y + g12 * y * z + c * z * z
            disc = lin * lin - 4 * a * (q_yz - max_d)
            if disc < 0:
                continue
            sd = isqrt_floor(disc)
            xlo = (-lin - sd + 2 * a - 1) // (2 * a)
            xhi = (-lin + sd) // (2 * a)
            for x in range(xlo, xhi + 1):
                if x == 0 and y == 0 and z == 0:
                    continue
                val = a * x * x + lin * x + q_yz
                if not (0 < val <= max_d):
                    continue
                ip2 = pi_row[0] * x + pi_row[1] * y + pi_row[2] * z
                if (ip2 * px) % (4 * p) != 0 or (ip2 * py) % (4 * p) != 0 or (ip2 * pz) % (4 * p) != 0:
                    all_tau_integral = False
                tx = -x + (ip2 * px) // (4 * p)
                ty = -y + (ip2 * py) // (4 * p)
                tz = -z + (ip2 * pz) // (4 * p)
                if tx == x and ty == y and tz == z:
                    if val == 4 * p:
                        pdiv_comm_at_4p += 1
                    elif val % p != 0:
                        inert_comm_total += 1
                elif tx == -x and ty == -y and tz == -z:
                    perp_counts[val] = perp_counts.get(val, 0) + 1
                else:
                    free_counts[val] = free_counts.get(val, 0) + 1

    inert_free_mod4_bad = sum(1 for d, cnt in free_counts.items() if d % p != 0 and cnt % 4 != 0)
    return {
        "all_tau_integral": all_tau_integral,
        "inert_comm_total": inert_comm_total,
        "inert_free_mod4_bad": inert_free_mod4_bad,
        "pdiv_comm_at_4p": pdiv_comm_at_4p,
        "perp_counts": perp_counts,
    }


def sieve_class_numbers_fund(max_d, spf):
    is_fund = [False] * (max_d + 1)
    for d in range(3, max_d + 1):
        r = d % 4
        if r == 3 and is_sqfree_spf(d, spf):
            is_fund[d] = True
        elif r == 0:
            m = d // 4
            if (m % 4 == 1 or m % 4 == 2) and is_sqfree_spf(m, spf):
                is_fund[d] = True
    h_arr = [0] * (max_d + 1)
    amax = isqrt_floor(max_d // 3)
    for a in range(1, amax + 1):
        a4 = 4 * a
        for b in range(-a + 1, a + 1):
            bb = b * b
            c_min = a + 1 if b < 0 else a
            c_max = (max_d + bb) // a4
            g_ab = gcd_int(a, abs(b))
            for c in range(c_min, c_max + 1):
                d = a4 * c - bb
                if is_fund[d]:
                    if g_ab == 1 or gcd_int(g_ab, c) == 1:
                        h_arr[d] += 1
    return h_arr, is_fund


# ==============================================================================
# PART 3: CFI GRAPHS, Z_m-CFI, TREEWIDTH-2 MODULATORS, 2-WL & BARE (NOR, ;)
# ==============================================================================

def is_tw_le_2(nb, edges, deleted):
    dset = set(deleted)
    adj = {}
    for u in range(nb):
        if u not in dset:
            adj[u] = set()
    for u, v in edges:
        if u not in dset and v not in dset:
            adj[u].add(v)
            adj[v].add(u)
    q = [u for u, nbrs in adj.items() if len(nbrs) <= 2]
    inq = set(q)
    while q:
        u = q.pop()
        if u not in adj:
            continue
        nbrs = list(adj[u])
        if len(nbrs) > 2:
            inq.discard(u)
            continue
        del adj[u]
        if len(nbrs) == 1:
            w = nbrs[0]
            adj[w].discard(u)
            if len(adj[w]) <= 2 and w not in inq:
                q.append(w)
                inq.add(w)
        elif len(nbrs) == 2:
            w1, w2 = nbrs
            adj[w1].discard(u)
            adj[w2].discard(u)
            adj[w1].add(w2)
            adj[w2].add(w1)
            for w in (w1, w2):
                if len(adj[w]) <= 2 and w not in inq:
                    q.append(w)
                    inq.add(w)
    return len(adj) == 0


def exact_mod_tw_le_2(nb, edges):
    if is_tw_le_2(nb, edges, ()):
        return 0, []
    for k in range(1, nb):
        for sub in combinations(range(nb), k):
            if is_tw_le_2(nb, edges, sub):
                return k, list(sub)
    return nb, list(range(nb))


def build_cfi_compact_edge(nb, edges, twist_edge_idx=None):
    adj_b = [[] for _ in range(nb)]
    for u, v in edges:
        adj_b[u].append(v)
        adj_b[v].append(u)
    for u in range(nb):
        adj_b[u].sort()
    tups = {}
    base_map = []
    cur = 0
    for u in range(nb):
        d = len(adj_b[u])
        if d not in tups:
            ts = []
            for mask in range(1 << d):
                if mask.bit_count() % 2 == 0:
                    ts.append(tuple((mask >> i) & 1 for i in range(d)))
            tups[d] = ts
        base_map.append(list(range(cur, cur + len(tups[d]))))
        cur += len(tups[d])
    nv = cur
    A = [0] * nv
    e2i = {e: idx for idx, e in enumerate(edges)}
    for u in range(nb):
        tu = tups[len(adj_b[u])]
        for pu, w in enumerate(adj_b[u]):
            if u > w:
                continue
            flip = 1 if (twist_edge_idx is not None and e2i[(u, w)] == twist_edge_idx) else 0
            tw = tups[len(adj_b[w])]
            pw = adj_b[w].index(u)
            for iu, a in enumerate(tu):
                xu = base_map[u][iu]
                tgt = a[pu] ^ flip
                for iw, b in enumerate(tw):
                    if b[pw] == tgt:
                        xw = base_map[w][iw]
                        A[xu] |= 1 << xw
                        A[xw] |= 1 << xu
    return nv, A, base_map


def build_zm_cfi(nb, edges, m, twist_edge_idx=None):
    adj_b = [[] for _ in range(nb)]
    for u, v in edges:
        adj_b[u].append(v)
        adj_b[v].append(u)
    for u in range(nb):
        adj_b[u].sort()
    tups = {}
    base_map = []
    cur = 0
    for u in range(nb):
        d = len(adj_b[u])
        if d not in tups:
            tups[d] = [t + ((-sum(t)) % m,) for t in product(range(m), repeat=d - 1)]
        base_map.append(list(range(cur, cur + len(tups[d]))))
        cur += len(tups[d])
    nv = cur
    A = [0] * nv
    e2i = {e: idx for idx, e in enumerate(edges)}
    for u in range(nb):
        tu = tups[len(adj_b[u])]
        for pu, w in enumerate(adj_b[u]):
            if u > w:
                continue
            shift = 1 if (twist_edge_idx is not None and e2i[(u, w)] == twist_edge_idx) else 0
            tw = tups[len(adj_b[w])]
            pw = adj_b[w].index(u)
            for iu, a in enumerate(tu):
                xu = base_map[u][iu]
                tgt = (a[pu] + shift) % m
                for iw, b in enumerate(tw):
                    if b[pw] == tgt:
                        xw = base_map[w][iw]
                        A[xu] |= 1 << xw
                        A[xw] |= 1 << xu
    return nv, A, base_map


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


def wl2_pair_colors_counting(n, A):
    col = [[0 if i == j else (1 if (A[i] >> j) & 1 else 2) for j in range(n)] for i in range(n)]
    n_cols = 3
    while True:
        mp = {}
        nxt = [[0] * n for _ in range(n)]
        for i in range(n):
            ci = col[i]
            for j in range(n):
                cnt = {}
                for k in range(n):
                    pair = (ci[k], col[k][j])
                    cnt[pair] = cnt.get(pair, 0) + 1
                sig = (ci[j], tuple(sorted(cnt.items())))
                if sig not in mp:
                    mp[sig] = len(mp)
                nxt[i][j] = mp[sig]
        if len(mp) == n_cols:
            return col
        col = nxt
        n_cols = len(mp)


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
    rd = 0
    while True:
        rd += 1
        mp = {}
        n0 = [[0] * n for _ in range(n)]
        n1 = [[0] * n for _ in range(n)]
        for src, dst in ((C0, n0), (C1, n1)):
            for i in range(n):
                ci = src[i]
                for j in range(n):
                    st = frozenset((ci[k], src[k][j]) for k in range(n))
                    sig = (ci[j], st)
                    if sig not in mp:
                        mp[sig] = len(mp)
                    dst[i][j] = mp[sig]
        ns0 = {n0[i][j] for i in range(n) for j in range(n)}
        ns1 = {n1[i][j] for i in range(n) for j in range(n)}
        if ns0 != ns1:
            return True, rd, len(ns0), len(ns1)
        if len(ns0) == len(s0):
            return False, rd, len(ns0), len(ns1)
        C0, C1, s0 = n0, n1, ns0


def find_graph_iso(n, A0, A1, fixed_map):
    deg0 = [x.bit_count() for x in A0]
    deg1 = [x.bit_count() for x in A1]
    dom = [0] * n
    all_mask = (1 << n) - 1
    for u in range(n):
        if u in fixed_map:
            dom[u] = 1 << fixed_map[u]
        else:
            m = 0
            du = deg0[u]
            for v in range(n):
                if deg1[v] == du:
                    m |= (1 << v)
            dom[u] = m

    def propagate(cur_dom, assign, used_mask):
        cur_dom = cur_dom[:]
        q = list(assign.keys())
        while q:
            u = q.pop()
            v = assign[u]
            au = A0[u]
            av = A1[v]
            for w in range(n):
                if w in assign:
                    if ((au >> w) & 1) != ((av >> assign[w]) & 1):
                        return None
                    continue
                filt = av if ((au >> w) & 1) else (all_mask ^ av)
                nd = cur_dom[w] & filt & (~used_mask)
                if nd == 0:
                    return None
                if nd != cur_dom[w]:
                    cur_dom[w] = nd
                    if (nd & (nd - 1)) == 0:
                        vw = nd.bit_length() - 1
                        assign[w] = vw
                        used_mask |= nd
                        q.append(w)
        return cur_dom, assign, used_mask

    assign0 = dict(fixed_map)
    used0 = 0
    for v in assign0.values():
        if (used0 >> v) & 1:
            return None
        used0 |= (1 << v)
    init = propagate(dom, assign0, used0)
    if init is None:
        return None

    def bt(cur_dom, assign, used_mask):
        if len(assign) == n:
            return [assign[u] for u in range(n)]
        u = min((w for w in range(n) if w not in assign), key=lambda w: cur_dom[w].bit_count())
        m = cur_dom[u]
        while m:
            bit = m & -m
            v = bit.bit_length() - 1
            m ^= bit
            na = dict(assign)
            na[u] = v
            res = propagate(cur_dom, na, used_mask | bit)
            if res is not None:
                ans = bt(*res)
                if ans is not None:
                    return ans
        return None

    return bt(*init)


# ==============================================================================
# CHECKS C01 - C10
# ==============================================================================

def check_c01_pure_newform_q5_nongor_2651():
    facs = (11, 241)
    N = 11 * 241
    r1 = pow(11, (241 - 1) // 5, 241)
    r2 = pow(241, (11 - 1) // 5, 11)
    cms, d_new, sub_g, res, S_cols, Uinv_bot_nz = build_new_space_saturated(facs)
    g = cms["g"]
    small_ells = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 241]
    Ef = {}
    En = {}
    for e in small_ells:
        M = composite_hecke_ell(cms, e)
        R = res(M)
        ev = 1 if e in facs else e + 1
        Ef[e] = [[(M[i][j] - (ev if i == j else 0)) % 5 for j in range(g)] for i in range(g)]
        En[e] = [[(R[i][j] - (ev if i == j else 0)) % 5 for j in range(d_new)] for i in range(d_new)]

    fRf = flag_fp_fast([Ef[e] for e in small_ells], g, 5)
    fLf = flag_fp_fast([[[Ef[e][j][i] for j in range(g)] for i in range(g)] for e in small_ells], g, 5)
    fRn = flag_fp_fast([En[e] for e in small_ells], d_new, 5)
    fLn = flag_fp_fast([[[En[e][j][i] for j in range(d_new)] for i in range(d_new)] for e in small_ells], d_new, 5)
    ring_n = extract_local_fq_ring(En, small_ells, d_new, 5)
    R_W = ring_n.pop("R_W")
    pcols_W = ring_n.pop("pcols_W")
    rW = ring_n["dim_W"]

    # Fast exact full Sturm bound certification: ALL 94 primes 2 <= ell <= 491 (Sturm bound = 12*242/6 = 484)
    W_full = [[sum(S_cols[j][i] * R_W[w][j] for j in range(d_new)) % 5 for i in range(g)] for w in range(rW)]
    proj_W_dict = [{k: val % 5 for k, val in Uinv_bot_nz[pc] if val % 5 != 0} for pc in pcols_W]
    proj_nz = cms["proj_nz"]
    M_tot = len(proj_nz)
    sym_to_4 = []
    for idx in range(M_tot):
        p_entries = proj_nz[idx]
        if not p_entries:
            sym_to_4.append((0, 0, 0, 0))
        else:
            t = [0, 0, 0, 0]
            for r in range(rW):
                pd = proj_W_dict[r]
                s = 0
                for fi, val in p_entries:
                    c_r = pd.get(fi)
                    if c_r is not None:
                        s += c_r * val
                t[r] = s % 5
            sym_to_4.append((t[0], t[1], t[2], t[3]))

    W_nz = [[(col, W_full[w][col]) for col in range(g) if W_full[w][col] != 0] for w in range(rW)]
    used_cols = sorted({col for lst in W_nz for col, _ in lst})
    pts = cms["pts"]
    free_orig = cms["free_orig"]
    col_coords = [(col, pts[free_orig[col]][0] % 11, pts[free_orig[col]][1] % 11, pts[free_orig[col]][0] % 241, pts[free_orig[col]][1] % 241) for col in used_cols]
    arr11, arr241 = cms["local_arr"][0], cms["local_arr"][1]

    def eval_E_on_W4(ell):
        if ell in En:
            return [[sum(En[ell][pc][k] * R_W[j][k] for k in range(d_new)) % 5 for j in range(rW)] for pc in pcols_W]
        hmats = heilbronn_merel_prime(ell)
        hm_mod = [(a % 11, b % 11, c % 11, d % 11, a % 241, b % 241, c % 241, d % 241) for a, b, c, d in hmats]
        col_res = {}
        for col, c1, d1, c2, d2 in col_coords:
            a0 = a1 = a2 = a3 = 0
            for am1, bm1, cm1, dm1, am2, bm2, cm2, dm2 in hm_mod:
                i1 = arr11[(c1 * am1 + d1 * cm1) % 11][(c1 * bm1 + d1 * dm1) % 11]
                i2 = arr241[(c2 * am2 + d2 * cm2) % 241][(c2 * bm2 + d2 * dm2) % 241]
                s0, s1, s2, s3 = sym_to_4[i1 * 242 + i2]
                a0 += s0
                a1 += s1
                a2 += s2
                a3 += s3
            col_res[col] = (a0 % 5, a1 % 5, a2 % 5, a3 % 5)
        ev = (ell + 1) % 5
        mat = [[0] * rW for _ in range(rW)]
        for w in range(rW):
            t0_ = t1_ = t2_ = t3_ = 0
            for col, coeff in W_nz[w]:
                r0, r1_, r2_, r3_ = col_res[col]
                t0_ += coeff * r0
                t1_ += coeff * r1_
                t2_ += coeff * r2_
                t3_ += coeff * r3_
            vec = (t0_ % 5, t1_ % 5, t2_ % 5, t3_ % 5)
            for i in range(rW):
                mat[i][w] = (vec[i] - (ev if i == w else 0)) % 5
        return mat

    # Independent cross-check at ell=37 against full composite matrix restriction
    M37 = composite_hecke_ell(cms, 37)
    R37 = res(M37)
    E37_ref = [[sum(((R37[pc][k] - (38 if pc == k else 0)) % 5) * R_W[j][k] for k in range(d_new)) % 5 for j in range(rW)] for pc in pcols_W]
    ell37_cross_ok = (E37_ref == eval_E_on_W4(37))

    B_mats = ring_n["basis_mats_on_W"]
    B_vecs = [[x for row in M for x in row] for M in B_mats]

    def in_span_B(X):
        vec = [x for row in X for x in row]
        _, ker = rref_fp([[B_vecs[c][r] for c in range(4)] + [vec[r]] for r in range(16)], 5)
        return any(k[4] != 0 for k in ker)

    sturm_bound = (12 * 242) // 6
    sturm_primes = [e for e in range(2, 492) if is_prime_int(e)]
    outside = []
    for e in sturm_primes:
        EW = eval_E_on_W4(e)
        if not in_span_B(EW):
            outside.append(e)

    ok = (
        r1 == 1 and r2 == 1
        and g == 241 and d_new == 201
        and fRf == [4, 3, 1] and fLf == [1, 5, 2]
        and fRn == [2, 2] and fLn == [2, 2]
        and ring_n["dim_W"] == 4 and ring_n["dim_ring"] == 4
        and ring_n["cot_mod_q"] == 3 and ring_n["dim_m2"] == 0
        and ring_n["socle_dim"] == 3 and ring_n["socle_annihilation_verified"]
        and ring_n["commutative"]
        and ell37_cross_ok
        and len(sturm_primes) == 94 and sturm_primes[-1] > sturm_bound
        and len(outside) == 0
    )
    return {
        "pass": ok,
        "N": N, "factors": list(facs),
        "mutual_5th_power": {"p1_pow_mod_p2": r1, "p2_pow_mod_p1": r2},
        "g": g, "d_old": g - d_new, "d_new": d_new, "sub_genera": sub_g,
        "full_fR": fRf, "full_fL": fLf, "full_rk": sum(fRf),
        "new_fR": fRn, "new_fL": fLn, "new_rk": sum(fRn),
        "new_ring_mod5": ring_n,
        "ell37_fast_vs_full_match": ell37_cross_ok,
        "sturm_bound": sturm_bound,
        "sturm_primes_checked": len(sturm_primes),
        "sturm_max_prime": sturm_primes[-1],
        "sturm_primes_outside_span": outside,
    }


def check_c02_prime_q3_raynaud_beyond_503_and_cl3_rk2():
    def restrict_sub(M, R_K, pcols, g):
        kd = len(R_K)
        return [[sum(M[pc][t] * R_K[j][t] for t in range(g)) % 3 for j in range(kd)] for pc in pcols]

    def scan_prime_f3_non_eis(p):
        man = fast_manin_minus_mindeg(p)
        g = man["dim"]
        M2 = [[c % 3 for c in row] for row in manin_hecke_ell_sparse(man, 2)]
        M3 = M5 = M7 = M11 = None
        hits = []
        for a2 in range(3):
            A2 = [[(M2[i][j] - (a2 if i == j else 0)) % 3 for j in range(g)] for i in range(g)]
            _, ker2 = rref_fp(A2, 3)
            if len(ker2) < 2:
                continue
            if M3 is None:
                M3 = [[c % 3 for c in row] for row in manin_hecke_ell_sparse(man, 3)]
                M5 = [[c % 3 for c in row] for row in manin_hecke_ell_sparse(man, 5)]
                M7 = [[c % 3 for c in row] for row in manin_hecke_ell_sparse(man, 7)]
                M11 = [[c % 3 for c in row] for row in manin_hecke_ell_sparse(man, 11)]
            R_K, pcols = rref_fp_with_pivs(ker2, g, 3)
            kd = len(R_K)
            R3 = restrict_sub(M3, R_K, pcols, g)
            R5 = restrict_sub(M5, R_K, pcols, g)
            R7 = restrict_sub(M7, R_K, pcols, g)
            R11 = restrict_sub(M11, R_K, pcols, g)
            for a3 in range(3):
                B3 = [[(R3[i][j] - (a3 if i == j else 0)) % 3 for j in range(kd)] for i in range(kd)]
                if len(rref_fp(B3, 3)[1]) < 2:
                    continue
                for a5 in range(3):
                    B5 = [[(R5[i][j] - (a5 if i == j else 0)) % 3 for j in range(kd)] for i in range(kd)]
                    if len(rref_fp(B3 + B5, 3)[1]) < 2:
                        continue
                    for a7 in range(3):
                        B7 = [[(R7[i][j] - (a7 if i == j else 0)) % 3 for j in range(kd)] for i in range(kd)]
                        if len(rref_fp(B3 + B5 + B7, 3)[1]) < 2:
                            continue
                        for a11 in range(3):
                            if (a2, a3, a5, a7, a11) == (0, 1, 0, 2, 0):
                                continue
                            B11 = [[(R11[i][j] - (a11 if i == j else 0)) % 3 for j in range(kd)] for i in range(kd)]
                            dk = len(rref_fp(B3 + B5 + B7 + B11, 3)[1])
                            if dk >= 2:
                                hits.append((p, (a2, a3, a5, a7, a11), dk))
        return g, hits

    primes_ext = [p for p in range(509, 1202) if is_prime_int(p)]
    ext_hits = []
    for p in primes_ext:
        _, hs = scan_prime_f3_non_eis(p)
        ext_hits.extend(hs)

    cl3_rk2 = {}
    for p in (3299, 4027):
        h_val, t3_val = class_group_3_torsion_count(-p)
        gp, hs = scan_prime_f3_non_eis(p)
        cl3_rk2[str(p)] = {"g": gp, "h_neg_p": h_val, "cl3_torsion_size": t3_val, "f3_non_eis_hits": hs}

    ok = (
        len(primes_ext) == 101
        and len(ext_hits) == 0
        and cl3_rk2["3299"]["h_neg_p"] == 27 and cl3_rk2["3299"]["cl3_torsion_size"] == 9
        and cl3_rk2["3299"]["f3_non_eis_hits"] == []
        and cl3_rk2["4027"]["h_neg_p"] == 9 and cl3_rk2["4027"]["cl3_torsion_size"] == 9
        and cl3_rk2["4027"]["f3_non_eis_hits"] == []
    )
    return {
        "pass": ok,
        "primes_scanned_509_1201": len(primes_ext),
        "hits_509_1201": ext_hits,
        "cl3_rank2_primes": cl3_rk2,
    }


def check_c03_certified_rk31_dvr_6329_and_rk63_mersenne_9521():
    r593 = certify_prime_eisenstein_mod4_fast(593, (2, 3, 5, 7))
    r1201 = certify_prime_eisenstein_mod4_fast(1201, (2, 3, 5, 7, 11, 13, 17, 19, 23))
    r2137 = certify_prime_eisenstein_mod4_fast(2137, (2, 3, 5, 7, 11, 13, 17, 19, 23, 29))
    r6329 = certify_prime_eisenstein_mod4_fast(6329, (2, 3, 5, 7))
    r9521 = certify_prime_eisenstein_mod4_fast(9521, (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31))

    ok = (
        r593["loc_rk"] == 3 and (not r593["dvr"]) and r593["chain_closed_all_ells"]
        and r1201["loc_rk"] == 7 and (not r1201["dvr"]) and r1201["chain_closed_all_ells"]
        and r2137["loc_rk"] == 7 and r2137["dvr"] and r2137["chain_closed_all_ells"]
        and r6329["p_mod_16"] == 9 and r6329["h_neg4p"] == 64 and r6329["g"] == 527
        and r6329["loc_rk"] == 31 and r6329["gen"] == "E_3" and r6329["dvr"] and r6329["chain_closed_all_ells"]
        and r9521["p_mod_16"] == 1 and r9521["h_neg4p"] == 128 and r9521["g"] == 793
        and r9521["loc_rk"] == 63 and r9521["gen"] == "E_11" and (not r9521["dvr"]) and r9521["chain_closed_all_ells"]
        and r9521["chain_lens"]["E_2"] == 2 and r9521["chain_lens"]["E_3"] == 3
        and r9521["chain_lens"]["E_5"] == 8 and r9521["chain_lens"]["E_7"] == 1
    )
    return {
        "pass": ok,
        "p593": r593, "p1201": r1201, "p2137": r2137,
        "p6329_rk31_dvr": r6329, "p9521_rk63_mersenne": r9521,
    }


def check_c04_b193_43_unblocked_obstruction_diagnosis():
    MAX_D = 60000
    spf = build_spf(MAX_D + 10)
    h_arr, is_fund = sieve_class_numbers_fund(MAX_D, spf)
    q193, c193 = find_q_aux_1mod4(193)
    O0 = build_maximal_order_qp(193, q193, c193)
    spl = tuple(ell for ell in (3, 5, 7, 13, 17, 19, 23, 29, 31) if ell != 193 and ell != q193)
    bp = compute_bp_left_orders(193, q193, O0, spl, Fraction(192, 24))
    prs = [prep_gross_3d_int(lo, q193, 193) for lo in bp["left_orders"]]
    th_s = [tuple(theta_gross_int(pr, 300)) for pr in prs]
    om = {}
    for oi, tv in enumerate(th_s):
        om.setdefault(tv, []).append(oi)
    orbs = sorted(om.values())
    fixed = [o[0] for o in orbs if len(o) == 1]
    th_all = {o[0]: theta_gross_int(prs[o[0]], MAX_D) for o in orbs}
    bts = {fi: binary_theta_int(find_fricke_perp_with_pi(bp["left_orders"][fi], q193, 193)[0], MAX_D) for fi in fixed}

    qr193 = {(x * x) % 193 for x in range(1, 193)}
    inert_fund = [d for d in range(7, MAX_D + 1) if is_fund[d] and d % 193 != 0 and (d % 193) not in qr193]
    c16_exact = [d for d in inert_fund if h_arr[d] % 32 == 16]
    unblk16 = [d for d in c16_exact if all(bts[fi][d] % 4 == 2 for fi in fixed)]

    nullspace_audit = {}
    for q in (2, 3, 5, 7):
        rows_aff = [[((th_all[o[0]][d] - h_arr[d] // 8) // 2) % q for o in orbs] + [1] for d in unblk16]
        rows_lin = [[((th_all[o[0]][d] - h_arr[d] // 8) // 2) % q for o in orbs] for d in unblk16]
        _, k_aff = rref_fp(rows_aff, q)
        _, k_lin = rref_fp(rows_lin, q)
        nullspace_audit[str(q)] = {
            "affine_dim": len(k_aff), "linear_dim": len(k_lin),
            "affine_obstruction_present": any(vec[-1] != 0 for vec in k_aff),
        }

    stats = []
    for d in unblk16:
        es = [th_all[o[0]][d] - h_arr[d] // 8 for o in orbs]
        l2 = sum(len(o) * e * e for o, e in zip(orbs, es))
        linf = max(abs(e) for e in es)
        stats.append({"l2": l2, "linf": linf, "d": d, "h": h_arr[d], "errs": es})
    stats.sort(key=lambda x: (x["l2"], x["d"]))
    pair_sum_parity_ok = all(
        (sum((th_all[o[0]][d] - h_arr[d] // 8) // 2 for o in orbs if len(o) == 2)
         + (th_all[fixed[0]][d] + th_all[fixed[1]][d] - h_arr[d] // 4) // 4) % 2 == 0
        for d in unblk16
    )
    sum4_dist = {
        str(k): val
        for k, val in sorted(Counter(((th_all[fixed[0]][d] + th_all[fixed[1]][d] - h_arr[d] // 4) // 4) % 2 for d in unblk16).items())
    }

    ok = (
        len(orbs) == 9 and len(fixed) == 2 and len(unblk16) == 43
        and nullspace_audit["2"]["affine_dim"] == 2 and (not nullspace_audit["2"]["affine_obstruction_present"])
        and all(
            nullspace_audit[str(q)]["affine_dim"] == 1 and (not nullspace_audit[str(q)]["affine_obstruction_present"])
            for q in (3, 5, 7)
        )
        and stats[0]["d"] == 10963 and stats[0]["l2"] == 16 and stats[0]["linf"] == 2
        and pair_sum_parity_ok and sum4_dist == {"0": 13, "1": 30}
    )
    return {
        "pass": ok,
        "orbits": len(orbs), "g_minus": len(orbs) - 1, "unblocked_16_exact": len(unblk16),
        "mod_q_nullspace_audit": nullspace_audit,
        "pair_sum_parity_identity_ok": pair_sum_parity_ok,
        "fixed_sum_div4_mod2": sum4_dist,
        "top3_closest_misses": stats[:3],
    }, (h_arr, is_fund)


def check_c05_bp_v4_257_281_and_threshold(h_arr, is_fund):
    MAX_D = 60000
    all_spl = [e for e in range(3, 150) if is_prime_int(e)]
    bp_v4 = {}
    total_fixed_v4 = 0
    for p in (257, 269, 277, 281):
        q_aux, c_q = find_q_aux_1mod4(p)
        O0 = build_maximal_order_qp(p, q_aux, c_q)
        spl = tuple(ell for ell in all_spl if ell != p and ell != q_aux)
        bp = compute_bp_left_orders(p, q_aux, O0, spl, Fraction(p - 1, 24))
        prs = [prep_gross_3d_int(lo, q_aux, p) for lo in bp["left_orders"]]
        th_s = [tuple(theta_gross_int(pr, 300)) for pr in prs]
        om = {}
        for oi, tv in enumerate(th_s):
            om.setdefault(tv, []).append(oi)
        orbs = sorted(om.values())
        fixed = [o[0] for o in orbs if len(o) == 1]

        qrp = {(x * x) % p for x in range(1, p)}
        u_lcm = 1
        for u in set(bp["units"]):
            u_lcm = u_lcm * u // gcd_int(u_lcm, u)
        cands = [d for d in range(7, MAX_D + 1) if is_fund[d] and d % p != 0 and (d % p) not in qrp and (24 * h_arr[d]) % (p - 1) == 0]
        surv = [d for d in cands if ((24 * h_arr[d]) // (p - 1)) % u_lcm == 0]
        for o in orbs:
            th = theta_gross_int(prs[o[0]], MAX_D)
            surv = [d for d in surv if th[d] == (24 * h_arr[d]) // (p - 1)]
            if not surv:
                break

        v4_all_ok = True
        w6_fixed = 0
        for fi in fixed:
            _, _, pi_coords, pr_f = find_fricke_perp_with_pi(bp["left_orders"][fi], q_aux, p)
            v4 = verify_v4_orbit_decomposition(pr_f, pi_coords, p, 4 * p + 4)
            if not (v4["all_tau_integral"] and v4["inert_comm_total"] == 0 and v4["inert_free_mod4_bad"] == 0 and v4["pdiv_comm_at_4p"] == 2):
                v4_all_ok = False
            if bp["units"][fi] == 6:
                w6_fixed += 1
        total_fixed_v4 += len(fixed)
        bp_v4[str(p)] = {
            "q_aux": q_aux, "h": bp["h"], "orbits": len(orbs), "g_minus": len(orbs) - 1,
            "fixed_count": len(fixed), "w6_fixed_count": w6_fixed,
            "units_set": sorted(set(bp["units"])),
            "cands_le_60k": len(cands), "hits_le_60k": surv,
            "v4_all_fixed_orders_ok": v4_all_ok,
        }

    # Verify threshold primes right above B_157: B_163 (3 mod 4), B_181 (1 mod 4), B_313 (1 mod 4) -> 0 hits!
    extra_zero = {}
    for p in (163, 181, 313):
        if p % 4 == 1:
            q_aux, c_q = find_q_aux_1mod4(p)
            O0 = build_maximal_order_qp(p, q_aux, c_q)
        else:
            q_aux = 1
            O0 = build_maximal_order_3mod4(p)
        spl = tuple(ell for ell in all_spl if ell != p and ell != q_aux)
        bp = compute_bp_left_orders(p, q_aux, O0, spl, Fraction(p - 1, 24))
        prs = [prep_gross_3d_int(lo, q_aux, p) for lo in bp["left_orders"]]
        th_s = [tuple(theta_gross_int(pr, 300)) for pr in prs]
        om = {}
        for oi, tv in enumerate(th_s):
            om.setdefault(tv, []).append(oi)
        orbs = sorted(om.values())
        qrp = {(x * x) % p for x in range(1, p)}
        u_lcm = 1
        for u in set(bp["units"]):
            u_lcm = u_lcm * u // gcd_int(u_lcm, u)
        if p % 4 == 1:
            cands = [d for d in range(7, MAX_D + 1) if is_fund[d] and d % p != 0 and (d % p) not in qrp and (24 * h_arr[d]) % (p - 1) == 0]
        else:
            cands = [d for d in range(7, MAX_D + 1) if is_fund[d] and d % p != 0 and (d % p) in qrp and (24 * h_arr[d]) % (p - 1) == 0]
        surv = [d for d in cands if ((24 * h_arr[d]) // (p - 1)) % u_lcm == 0]
        for o in orbs:
            th = theta_gross_int(prs[o[0]], MAX_D)
            surv = [d for d in surv if th[d] == (24 * h_arr[d]) // (p - 1)]
            if not surv:
                break
        extra_zero[str(p)] = {"h": bp["h"], "g_minus": len(orbs) - 1, "cands_le_60k": len(cands), "hits_le_60k": surv}

    ok = (
        total_fixed_v4 == 32
        and all(v["v4_all_fixed_orders_ok"] and v["hits_le_60k"] == [] for v in bp_v4.values())
        and bp_v4["257"]["w6_fixed_count"] == 1 and bp_v4["269"]["w6_fixed_count"] == 1 and bp_v4["281"]["w6_fixed_count"] == 1
        and all(v["hits_le_60k"] == [] for v in extra_zero.values())
    )
    return {
        "pass": ok,
        "total_fixed_orders_v4_certified": total_fixed_v4,
        "bp_v4_257_281": bp_v4,
        "extra_zero_hit_benchmarks": extra_zero,
    }


def check_c06_33_family_collapse_and_deg3_twin_exclusion():
    # 1. Z_3-CFI(K_{3,3}, 54v): Aut-mixing (0[1]->1[0]) + VT 54/54, YET mod=1 -> 1-pin separates both ways (Delta=0)
    ed_k33 = [(i, 3 + j) for i in range(3) for j in range(3)]
    mv_k33, _ = exact_mod_tw_le_2(6, ed_k33)
    nv33, A0_33, b0_33 = build_zm_cfi(6, ed_k33, 3, None)
    _, A1_33, b1_33 = build_zm_cfi(6, ed_k33, 3, 0)
    A_u33 = A0_33 + [m << nv33 for m in A1_33]
    col33 = wl2_pair_colors_counting(2 * nv33, A_u33)
    ov33 = sorted({col33[b0_33[0][0]][b0_33[0][i]] for i in range(1, 9)} & {col33[b0_33[0][0]][b0_33[1][j]] for j in range(9)})
    aut_mix_33 = (find_graph_iso(nv33, A0_33, A0_33, {b0_33[0][0]: b0_33[0][0], b0_33[0][1]: b0_33[1][0]}) is not None)

    def cert_vt(nv_g, A_g, targets):
        gens = [find_graph_iso(nv_g, A_g, A_g, {0: t}) for t in targets]
        if any(g is None for g in gens):
            return 0
        orb = {0}
        q = [0]
        while q:
            u = q.pop()
            for g in gens:
                v = g[u]
                if v not in orb:
                    orb.add(v)
                    q.append(v)
        return len(orb)

    vt0_33 = cert_vt(nv33, A0_33, (1, 3, 9, 27))
    vt1_33 = cert_vt(nv33, A1_33, (1, 3, 9, 27))
    sep1_33, rd1_33, _, _ = pure_sync_nor_closure(nv33, A0_33, [0], A1_33, [0], False)

    # 2. Z_3-CFI(2xK_{2,3} 10v cubic, 90v): mod=2, cross_mods=0, phi_WL2=True, YET phi_Aut=False -> Delta=0!
    ed_2k23 = sorted(
        [(a, b) for a in (0, 1) for b in (2, 3, 4)]
        + [(a, b) for a in (5, 6) for b in (7, 8, 9)]
        + [(2, 7), (3, 8), (4, 9)]
    )
    mv_2k23, _ = exact_mod_tw_le_2(10, ed_2k23)
    all_m_2k23 = [list(s) for s in combinations(range(10), mv_2k23) if is_tw_le_2(10, ed_2k23, s)]
    nv23, A0_23, b0_23 = build_zm_cfi(10, ed_2k23, 3, None)
    _, A1_23, b1_23 = build_zm_cfi(10, ed_2k23, 3, 0)
    A_u23 = A0_23 + [m << nv23 for m in A1_23]
    col23 = wl2_pair_colors_counting(2 * nv23, A_u23)
    ov23 = sorted({col23[b0_23[0][0]][b0_23[0][i]] for i in range(1, 9)} & {col23[b0_23[0][0]][b0_23[1][j]] for j in range(9)})
    aut_mix_23 = False
    for i in range(1, 9):
        for j in range(9):
            if col23[b0_23[0][0]][b0_23[0][i]] == col23[b0_23[0][0]][b0_23[1][j]]:
                if find_graph_iso(nv23, A0_23, A0_23, {b0_23[0][0]: b0_23[0][0], b0_23[0][i]: b0_23[1][j]}) is not None:
                    aut_mix_23 = True
                    break
        if aut_mix_23:
            break

    def cert_orbit_23(A_g, b_g, target_set):
        gens = [find_graph_iso(nv23, A_g, A_g, {b_g[0][0]: t}) for t in (b_g[0][1], b_g[0][3], b_g[1][0], b_g[5][0])]
        if any(g is None for g in gens):
            return False, 0
        orb = {b_g[0][0]}
        q = [b_g[0][0]]
        while q:
            u = q.pop()
            for g in gens:
                v = g[u]
                if v not in orb:
                    orb.add(v)
                    q.append(v)
        return target_set.issubset(orb), len(orb)

    p0a, p0b = b0_23[0][0], b0_23[1][0]
    d0a, c0ab = col23[p0a][p0a], col23[p0a][p0b]
    xs1_23 = {x for x in range(nv23) if col23[nv23 + x][nv23 + x] == d0a}
    orb1_ok, orb1_sz = cert_orbit_23(A1_23, b1_23, xs1_23)
    cand01_23 = [(b1_23[0][0], y) for y in range(nv23) if y != b1_23[0][0] and col23[nv23 + b1_23[0][0]][nv23 + y] == c0ab]
    hit01_23 = next((p for p in cand01_23 if not pure_sync_nor_closure(nv23, A0_23, [p0a, p0b], A1_23, list(p), False)[0]), None)

    p1a, p1b = b1_23[0][0], b1_23[1][0]
    d1a, c1ab = col23[nv23 + p1a][nv23 + p1a], col23[nv23 + p1a][nv23 + p1b]
    xs0_23 = {x for x in range(nv23) if col23[x][x] == d1a}
    orb0_ok, orb0_sz = cert_orbit_23(A0_23, b0_23, xs0_23)
    cand10_23 = [(b0_23[0][0], y) for y in range(nv23) if y != b0_23[0][0] and col23[b0_23[0][0]][y] == c1ab]
    hit10_23 = next((p for p in cand10_23 if not pure_sync_nor_closure(nv23, A0_23, list(p), A1_23, [p1a, p1b], False)[0]), None)

    # 3. Degree-3 size>=3 open twin class modulator exclusion on (3,4)-biregular 2xK_{3,3} (12v) & K_{3,5} (8v)
    ed_bireg = sorted(
        [(a, b) for a in (0, 1, 2) for b in (3, 4, 5)]
        + [(a, b) for a in (6, 7, 8) for b in (9, 10, 11)]
        + [(3, 9), (4, 10), (5, 11)]
    )
    mv_br, _ = exact_mod_tw_le_2(12, ed_bireg)
    all_m_br = [list(s) for s in combinations(range(12), mv_br) if is_tw_le_2(12, ed_bireg, s)]
    br_hits_deg3_twins = sum(1 for s in all_m_br if any(u in (0, 1, 2, 6, 7, 8) for u in s))

    ed_k35 = [(i, 3 + j) for i in range(3) for j in range(5)]
    mv_k35, _ = exact_mod_tw_le_2(8, ed_k35)
    all_m_k35 = [list(s) for s in combinations(range(8), mv_k35) if is_tw_le_2(8, ed_k35, s)]

    # 4. Non-Z_2 rigidity: Z_3-CFI(K_{4,4}, 216v) strict common-neighbor gap (18 > 12)
    ed_k44 = [(i, 4 + j) for i in range(4) for j in range(4)]
    nv44, A44, b44 = build_zm_cfi(8, ed_k44, 3, None)
    cn_s44 = sorted({(A44[b44[0][0]] & A44[b44[0][i]]).bit_count() for i in range(1, 27)})
    cn_d44 = sorted({(A44[b44[0][0]] & A44[b44[1][j]]).bit_count() for j in range(27)})

    ok = (
        mv_k33 == 1 and len(ov33) > 0 and aut_mix_33 and vt0_33 == 54 and vt1_33 == 54 and sep1_33
        and mv_2k23 == 2 and len(all_m_2k23) == 33 and [0, 1] in all_m_2k23 and [5, 6] in all_m_2k23
        and len(ov23) > 0 and (not aut_mix_23)
        and orb1_ok and orb0_ok and orb1_sz == 36 and orb0_sz == 36
        and hit01_23 is None and hit10_23 is None and len(cand01_23) == 15
        and mv_br == 2 and len(all_m_br) == 9 and br_hits_deg3_twins == 0
        and mv_k35 == 1 and all_m_k35 == [[0], [1], [2]]
        and cn_s44 == [0, 9, 18] and cn_d44 == [12]
    )
    return {
        "pass": ok,
        "z3_cfi_K33": {
            "nv": nv33, "mod": mv_k33, "phi_wl2_overlap": ov33, "phi_aut": aut_mix_33,
            "vt0": vt0_33, "vt1": vt1_33, "sep_1pin": sep1_33, "sep_round": rd1_33, "delta": 0,
        },
        "z3_cfi_2xK23": {
            "nv": nv23, "mod": mv_2k23, "all_min_mods": all_m_2k23,
            "phi_wl2_overlap": ov23, "phi_aut": aut_mix_23,
            "orbit_cert_01": orb1_ok, "orbit_cert_10": orb0_ok, "orbit_size": orb1_sz,
            "cands_01": len(cand01_23), "matches_01": 0 if hit01_23 is None else 1,
            "cands_10": len(cand10_23), "matches_10": 0 if hit10_23 is None else 1, "delta": 0,
        },
        "deg3_twin_exclusion": {
            "2xK33_bireg_mod": mv_br, "2xK33_min_mods": all_m_br, "hits_deg3_twin_side": br_hits_deg3_twins,
            "K35_mod": mv_k35, "K35_min_mods": all_m_k35,
        },
        "z3_cfi_K44_rigid": {"nv": nv44, "cn_same": cn_s44, "cn_diff": cn_d44},
    }


def check_c07_chiral_gap_necessity_and_mixcubic36_m9():
    # 1. Live bare (NOR, ;) necessity of zero-cross-mod on MixCubic_12 (m=3) and MixCubic_16 (m=4)
    mc_live = {}
    for m, mod_k, cross_w, vt_gens_t in [
        (3, 2, (0, 6), (1, 2, 4, 8, 16)),
        (4, 3, (0, 6, 11), (1, 2, 4, 8, 16)),
    ]:
        nb, ed = build_mix_cubic(m)
        cross_valid = is_tw_le_2(nb, ed, cross_w) and len({u // 2 for u in cross_w}) == mod_k
        nv, A0, b0 = build_cfi_compact_edge(nb, ed, None)
        _, A1, b1 = build_cfi_compact_edge(nb, ed, 0)
        A_u = A0 + [x << nv for x in A1]
        col = wl2_pair_colors_counting(2 * nv, A_u)
        aut_mix = (find_graph_iso(nv, A0, A0, {b0[0][0]: b0[0][0], b0[0][2]: b0[1][0]}) is not None)

        def get_vt_stab(A):
            gens = [find_graph_iso(nv, A, A, {0: t}) for t in vt_gens_t]
            if any(g is None for g in gens):
                return 0, []
            orb = {0}
            q = [0]
            while q:
                u = q.pop()
                for g in gens:
                    v = g[u]
                    if v not in orb:
                        orb.add(v)
                        q.append(v)
            nbr0 = [w for w in range(nv) if (A[0] >> w) & 1]
            sg = []
            for w in nbr0:
                iso = find_graph_iso(nv, A, A, {0: 0, nbr0[0]: w})
                if iso is not None and iso not in sg:
                    sg.append(iso)
            grp = [tuple(range(nv))]
            gset = set(grp)
            q = list(grp)
            while q:
                cur = q.pop()
                for g in sg:
                    nxt = tuple(g[cur[i]] for i in range(nv))
                    if nxt not in gset:
                        gset.add(nxt)
                        grp.append(nxt)
                        q.append(nxt)
            return len(orb), grp

        vt0, stab0 = get_vt_stab(A0)
        vt1, stab1 = get_vt_stab(A1)

        def check_sep_dir(src_A, dst_A, src_b, dst_b, src_off, dst_off, stab_dst):
            pins = [src_b[u][0] for u in cross_w]
            k = len(pins)
            cp = [[col[src_off + pins[i]][src_off + pins[j]] for j in range(k)] for i in range(k)]
            x0 = dst_b[0][0]
            cands = []
            if k == 2:
                for y in range(nv):
                    if y != x0 and col[dst_off + x0][dst_off + y] == cp[0][1]:
                        cands.append((x0, y))
            else:
                for y in range(nv):
                    if y == x0 or col[dst_off + x0][dst_off + y] != cp[0][1]:
                        continue
                    for z in range(nv):
                        if z not in (x0, y) and col[dst_off + x0][dst_off + z] == cp[0][2] and col[dst_off + y][dst_off + z] == cp[1][2]:
                            cands.append((x0, y, z))
            seen = set()
            reps = []
            for t in cands:
                if t in seen:
                    continue
                reps.append(t)
                for g in stab_dst:
                    seen.add(tuple(g[u] for u in t))
            hit = next((t for t in reps if not pure_sync_nor_closure(nv, src_A, pins, dst_A, list(t), False)[0]), None)
            return len(reps), 0 if hit is None else 1

        r01, h01 = check_sep_dir(A0, A1, b0, b1, 0, nv, stab1)
        r10, h10 = check_sep_dir(A1, A0, b1, b0, nv, 0, stab0)
        mc_live[f"MixCubic_{nb}"] = {
            "m": m, "nv_cfi": nv, "mod": mod_k, "cross_witness": list(cross_w),
            "cross_valid": cross_valid, "phi_aut": aut_mix,
            "vt0": vt0, "vt1": vt1, "stab0": len(stab0), "stab1": len(stab1),
            "orbits_01": r01, "matches_01": h01, "orbits_10": r10, "matches_10": h10,
            "delta": 0 if (h01 == 0 and h10 == 0) else -1,
        }

    # 2. MixCubic_36 (m=9): exact mod=5 and 0 cross-class 5-modulators (by VT fixing vertex 0)
    nb36, ed36 = build_mix_cubic(9)
    has_4mod_36 = any(is_tw_le_2(nb36, ed36, sub) for sub in combinations(range(nb36), 4))
    mods5_0 = 0
    cross5_0 = 0
    sample_5mod = None
    for rest in combinations(range(1, nb36), 4):
        sub = (0,) + rest
        if is_tw_le_2(nb36, ed36, sub):
            mods5_0 += 1
            if sample_5mod is None:
                sample_5mod = list(sub)
            if len({u // 2 for u in sub}) == 5:
                cross5_0 += 1
    total_mods5_36 = (mods5_0 * nb36) // 5

    ok = (
        mc_live["MixCubic_12"]["phi_aut"] and mc_live["MixCubic_12"]["vt0"] == 48 and mc_live["MixCubic_12"]["vt1"] == 48
        and mc_live["MixCubic_12"]["delta"] == 0
        and mc_live["MixCubic_16"]["phi_aut"] and mc_live["MixCubic_16"]["vt0"] == 64 and mc_live["MixCubic_16"]["vt1"] == 64
        and mc_live["MixCubic_16"]["delta"] == 0
        and (not has_4mod_36) and mods5_0 == 160 and total_mods5_36 == 1152 and cross5_0 == 0
    )
    return {
        "pass": ok,
        "mixcubic_even_and_small_necessity": mc_live,
        "mixcubic_36_m9": {
            "n": nb36, "has_4mod": has_4mod_36, "mod": 5,
            "mods5_containing_0": mods5_0, "total_min_5mods": total_mods5_36,
            "cross_class_5mods": cross5_0, "sample_5mod": sample_5mod,
        },
    }


def check_c08_q5_contrasts_and_multiplicity_one_sep():
    # Sharp separation: N=779 (multiplicity-one failure across ALL 34 Sturm primes <=139) vs 1023, 682, 341, 451, 979
    reports = {}
    for facs, sgns, full_sturm in [
        ((19, 41), (-1, 1), True),
        ((2, 11, 31), (1, 1, 1), False),
        ((3, 11, 31), (1, 1, 1), False),
        ((11, 31), (1, 1), False),
        ((11, 41), (1, 1), False),
        ((11, 89), (1, -1), False),
    ]:
        N = 1
        for x in facs:
            N *= x
        cms, d_new, _, res, _, _ = build_new_space_saturated(facs)
        den = cms["den"]
        if gcd_int(den, 5) != 1:
            raise RuntimeError("Denominator divisible by 5")
        invd = pow(den % 5, 3, 5)
        idx_N = 1
        for x in facs:
            idx_N *= (x + 1)
        sturm = idx_N // 6 + 1
        if full_sturm:
            ells = [e for e in range(2, sturm + 5) if is_prime_int(e)]
        else:
            ells = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31]
        for x in facs:
            if x not in ells:
                ells.append(x)
        ells.sort()
        sm = dict(zip(facs, sgns))
        En = {}
        for e in ells:
            if den == 1:
                R = res(composite_hecke_ell(cms, e))
            else:
                Mn, _ = composite_hecke_ell(cms, e, allow_den=True)
                Rn = res(Mn)
                R = [[(x * invd) % 5 for x in r] for r in Rn]
            ev = sm[e] if e in sm else e + 1
            En[e] = [[(R[i][j] - (ev if i == j else 0)) % 5 for j in range(d_new)] for i in range(d_new)]
        mats = [En[e] for e in ells]
        fR = flag_fp_fast(mats, d_new, 5)
        fL = flag_fp_fast([[[m[j][i] for j in range(d_new)] for i in range(d_new)] for m in mats], d_new, 5)
        ring = extract_local_fq_ring(En, ells, d_new, 5)
        ring.pop("R_W", None)
        ring.pop("pcols_W", None)
        ring.pop("basis_mats_on_W", None)
        reports[str(N)] = {
            "factors": list(facs), "signs": list(sgns), "d_new": d_new,
            "sturm_bound": sturm, "primes_checked": len(ells), "max_ell": ells[-1],
            "new_fR": fR, "new_fL": fL, "ring_mod5": ring,
        }

    ok = (
        reports["779"]["primes_checked"] == 34 and reports["779"]["max_ell"] == 139
        and reports["779"]["new_fR"] == [2] and reports["779"]["ring_mod5"]["dim_W"] == 2
        and reports["779"]["ring_mod5"]["dim_ring"] == 1
        and reports["682"]["new_fR"] == [2] and reports["682"]["ring_mod5"]["dim_ring"] == 1
        and reports["1023"]["new_fR"] == [2, 1] and reports["1023"]["ring_mod5"]["dim_W"] == 3
        and reports["1023"]["ring_mod5"]["dim_ring"] == 2
        and reports["341"]["new_fR"] == [1, 1] and reports["341"]["ring_mod5"]["socle_dim"] == 1
        and reports["451"]["new_fR"] == [1]
        and reports["979"]["new_fR"] == [1, 1, 1] and reports["979"]["ring_mod5"]["socle_dim"] == 1
    )
    return {"pass": ok, "q5_newform_contrasts": reports}


def check_c09_exact_eichler_mass_and_phase_transition_landmarks(h_arr, is_fund):
    MAX_D = 60000
    landmarks = {}
    for p in (41, 43, 139, 157):
        if p % 4 == 1:
            q_aux, c_q = find_q_aux_1mod4(p)
            O0 = build_maximal_order_qp(p, q_aux, c_q)
        else:
            q_aux = 1
            O0 = build_maximal_order_3mod4(p)
        spl = tuple(ell for ell in (3, 5, 7, 11, 13, 17, 19, 23, 29, 31) if ell != p and ell != q_aux)
        bp = compute_bp_left_orders(p, q_aux, O0, spl, Fraction(p - 1, 24))
        prs = [prep_gross_3d_int(lo, q_aux, p) for lo in bp["left_orders"]]
        th_small = [theta_gross_int(pr, 300) for pr in prs]
        qrp = {(x * x) % p for x in range(1, p)}
        # Verify exact Eichler mass sum_i r_i(d)/w_i == h(d) on first 10 inert fundamental discriminants <= 300!
        if p % 4 == 1:
            inerts_300 = [d for d in range(7, 301) if is_fund[d] and d % p != 0 and (d % p) not in qrp]
        else:
            inerts_300 = [d for d in range(7, 301) if is_fund[d] and d % p != 0 and (d % p) in qrp]
        eichler_ok = all(
            sum(Fraction(th_small[i][d], bp["units"][i]) for i in range(bp["h"])) == Fraction(h_arr[d])
            for d in inerts_300[:10]
        )

        om = {}
        for oi, tv in enumerate(th_small):
            om.setdefault(tuple(tv), []).append(oi)
        orbs = sorted(om.values())
        u_lcm = 1
        for u in set(bp["units"]):
            u_lcm = u_lcm * u // gcd_int(u_lcm, u)
        if p % 4 == 1:
            cands = [d for d in range(7, MAX_D + 1) if is_fund[d] and d % p != 0 and (d % p) not in qrp and (24 * h_arr[d]) % (p - 1) == 0]
        else:
            cands = [d for d in range(7, MAX_D + 1) if is_fund[d] and d % p != 0 and (d % p) in qrp and (24 * h_arr[d]) % (p - 1) == 0]
        surv = [d for d in cands if ((24 * h_arr[d]) // (p - 1)) % u_lcm == 0]
        for o in orbs:
            th = theta_gross_int(prs[o[0]], MAX_D)
            surv = [d for d in surv if th[d] == (24 * h_arr[d]) // (p - 1)]
            if not surv:
                break
        landmarks[str(p)] = {
            "p_mod_4": p % 4, "h": bp["h"], "orbits": len(orbs), "g_minus": len(orbs) - 1,
            "units_set": sorted(set(bp["units"])), "eichler_mass_verified": eichler_ok,
            "cands_le_60k": len(cands), "hits_count": len(surv), "first3_hits": surv[:3],
        }

    ok = (
        all(v["eichler_mass_verified"] for v in landmarks.values())
        and landmarks["41"]["hits_count"] == 78 and landmarks["41"]["first3_hits"][0] == 776
        and landmarks["43"]["hits_count"] == 127 and landmarks["43"]["first3_hits"][0] == 447
        and landmarks["139"]["g_minus"] == 8 and landmarks["139"]["hits_count"] == 1 and landmarks["139"]["first3_hits"] == [1447]
        and landmarks["157"]["g_minus"] == 7 and landmarks["157"]["hits_count"] == 2 and landmarks["157"]["first3_hits"] == [31651, 47987]
    )
    return {"pass": ok, "bp_phase_transition_landmarks": landmarks}


def check_c10_adversarial_traps(c01, c02, c03, c04, c05, c06, c07, c08, c09):
    traps = {
        "T01_q5_full_vs_new_pollution_2651": (
            c01["full_rk"] == 8 and c01["full_fR"] == [4, 3, 1]
            and c01["new_rk"] == 4 and c01["new_fR"] == [2, 2]
            and c01["new_ring_mod5"]["socle_dim"] == 3
        ),
        "T02_q5_multiplicity_one_779_vs_nongor_ring_2651": (
            c08["q5_newform_contrasts"]["779"]["ring_mod5"]["dim_W"] == 2
            and c08["q5_newform_contrasts"]["779"]["ring_mod5"]["dim_ring"] == 1
            and c08["q5_newform_contrasts"]["779"]["primes_checked"] == 34
            and c01["new_ring_mod5"]["dim_ring"] == 4 and c01["sturm_primes_checked"] == 94
        ),
        "T03_q5_mutual_5th_power_reciprocity_2651": (
            c01["mutual_5th_power"]["p1_pow_mod_p2"] == 1
            and c01["mutual_5th_power"]["p2_pow_mod_p1"] == 1
            and c08["q5_newform_contrasts"]["341"]["ring_mod5"]["socle_dim"] == 1
        ),
        "T04_q3_prime_cl3_rk2_still_raynaud_rigid": (
            c02["cl3_rank2_primes"]["3299"]["cl3_torsion_size"] == 9
            and c02["cl3_rank2_primes"]["4027"]["cl3_torsion_size"] == 9
            and c02["cl3_rank2_primes"]["3299"]["f3_non_eis_hits"] == []
            and c02["cl3_rank2_primes"]["4027"]["f3_non_eis_hits"] == []
            and c02["hits_509_1201"] == []
        ),
        "T05_p9521_small_ell_trap_vs_E11_rk63": (
            c03["p9521_rk63_mersenne"]["chain_lens"]["E_5"] == 8
            and c03["p9521_rk63_mersenne"]["chain_lens"]["E_11"] == 63
            and c03["p9521_rk63_mersenne"]["chain_closed_all_ells"]
        ),
        "T06_p6329_rk31_dvr_vs_p9521_rk63_non_dvr": (
            c03["p6329_rk31_dvr"]["loc_rk"] == 31 and c03["p6329_rk31_dvr"]["dvr"] is True
            and c03["p9521_rk63_mersenne"]["loc_rk"] == 63 and c03["p9521_rk63_mersenne"]["dvr"] is False
        ),
        "T07_b193_43_unblocked_zero_affine_congruence_min_L2_16": (
            all(not v["affine_obstruction_present"] for v in c04["mod_q_nullspace_audit"].values())
            and c04["top3_closest_misses"][0]["d"] == 10963
            and c04["top3_closest_misses"][0]["l2"] == 16
        ),
        "T08_bp_3mod4_inert_sign_and_constant_eisenstein_trap": (
            c09["bp_phase_transition_landmarks"]["43"]["hits_count"] == 127
            and c09["bp_phase_transition_landmarks"]["139"]["first3_hits"] == [1447]
            and c09["bp_phase_transition_landmarks"]["157"]["first3_hits"] == [31651, 47987]
        ),
        "T09_v4_universal_across_w6_orders_B257_281": (
            c05["total_fixed_orders_v4_certified"] == 32
            and c05["bp_v4_257_281"]["257"]["w6_fixed_count"] == 1
            and all(v["hits_le_60k"] == [] for v in c05["bp_v4_257_281"].values())
        ),
        "T10_33_family_K33_aut_mix_yet_mod1_delta0": (
            c06["z3_cfi_K33"]["phi_aut"] is True
            and c06["z3_cfi_K33"]["mod"] == 1 and c06["z3_cfi_K33"]["delta"] == 0
        ),
        "T11_33_family_2xK23_phi_wl2_yet_phi_aut_false_delta0": (
            len(c06["z3_cfi_2xK23"]["phi_wl2_overlap"]) > 0
            and c06["z3_cfi_2xK23"]["phi_aut"] is False
            and c06["z3_cfi_2xK23"]["delta"] == 0
        ),
        "T12_necessity_of_zero_cross_mod_on_MixCubic12_16_and_m9": (
            c07["mixcubic_even_and_small_necessity"]["MixCubic_12"]["delta"] == 0
            and c07["mixcubic_even_and_small_necessity"]["MixCubic_16"]["delta"] == 0
            and c07["mixcubic_36_m9"]["total_min_5mods"] == 1152
            and c07["mixcubic_36_m9"]["cross_class_5mods"] == 0
        ),
    }
    passed = sum(1 for v in traps.values() if v)
    return {"pass": passed == len(traps), "passed": passed, "total": len(traps), "traps": traps}


def main():
    c01 = check_c01_pure_newform_q5_nongor_2651()
    c02 = check_c02_prime_q3_raynaud_beyond_503_and_cl3_rk2()
    c03 = check_c03_certified_rk31_dvr_6329_and_rk63_mersenne_9521()
    c04, h_cache = check_c04_b193_43_unblocked_obstruction_diagnosis()
    c05 = check_c05_bp_v4_257_281_and_threshold(*h_cache)
    c06 = check_c06_33_family_collapse_and_deg3_twin_exclusion()
    c07 = check_c07_chiral_gap_necessity_and_mixcubic36_m9()
    c08 = check_c08_q5_contrasts_and_multiplicity_one_sep()
    c09 = check_c09_exact_eichler_mass_and_phase_transition_landmarks(*h_cache)
    c10 = check_c10_adversarial_traps(c01, c02, c03, c04, c05, c06, c07, c08, c09)

    checks = {
        "C01_pure_newform_q5_nongor_2651": c01,
        "C02_prime_q3_raynaud_beyond_503_and_cl3_rk2": c02,
        "C03_certified_rk31_dvr_6329_and_rk63_mersenne_9521": c03,
        "C04_b193_43_unblocked_obstruction_diagnosis": c04,
        "C05_bp_v4_257_281_and_threshold": c05,
        "C06_33_family_collapse_and_deg3_twin_exclusion": c06,
        "C07_chiral_gap_necessity_and_mixcubic36_m9": c07,
        "C08_q5_contrasts_and_multiplicity_one_sep": c08,
        "C09_exact_eichler_mass_and_phase_transition_landmarks": c09,
        "C10_adversarial_traps_suite": c10,
    }
    n_pass = sum(1 for v in checks.values() if v["pass"])
    all_pass = (n_pass == len(checks))
    payload = {
        "schema_version": "1.0",
        "all_checks_passed": all_pass,
        "checks_passed": n_pass,
        "checks_total": len(checks),
        "traps_passed": c10["passed"],
        "traps_total": c10["total"],
        "checks": checks,
    }
    out_path = Path(__file__).resolve().parent.joinpath("results.json")
    out_path.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(f"CHECKS: {n_pass}/{len(checks)} PASS | TRAPS: {c10['passed']}/{c10['total']} PASS | ALL_PASS={all_pass}")
    if not all_pass:
        for k, v in checks.items():
            if not v["pass"]:
                print(f"  FAILED: {k}")
        sys.exit(1)


if __name__ == "__main__":
    main()
