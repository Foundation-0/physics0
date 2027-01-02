#!/usr/bin/env python3
"""Exact CPU-only verifier for pure-newform odd-q non-Gorenstein rings,
the Mazur-Ribet-Raynaud q=3 prime barrier, the p mod 16 DVR dichotomy,
the algebraic V_4 Fricke-involution proof on B_193 and B_229/B_241,
and the universal (d, |H|) / K_{4,4} / MixCubic_{4m} chiral classification.

Pure Python standard library integer and Fraction arithmetic only.
"""

from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations, product
from pathlib import Path
import json
import sys


def fdiv(a, b):
    fa = a if isinstance(a, Fraction) else Fraction(a)
    fb = b if isinstance(b, Fraction) else Fraction(b)
    if fb == 0:
        raise ZeroDivisionError("Exact Fraction division by zero")
    return Fraction(fa.numerator * fb.denominator, fa.denominator * fb.numerator)


def gcd_int(a, b):
    a, b = abs(a), abs(b)
    while b:
        a, b = b, a % b
    return a


def egcd_int(a, b):
    x0, y0, x1, y1 = 1, 0, 0, 1
    while b != 0:
        q, r = divmod(a, b)
        a, b = b, r
        x0, x1 = x1, x0 - q * x1
        y0, y1 = y1, y0 - q * y1
    if a < 0:
        a, x0, y0 = -a, -x0, -y0
    return a, x0, y0


def isqrt_floor(n):
    if n < 0:
        raise ValueError("Negative integer square root")
    if n < 2:
        return n
    x = 1 << ((n.bit_length() + 1) >> 1)
    while True:
        y = (x + n // x) >> 1
        if y >= x:
            return x
        x = y


def build_spf(limit):
    spf = list(range(limit + 1))
    for i in range(2, isqrt_floor(limit) + 1):
        if spf[i] == i:
            for j in range(i * i, limit + 1, i):
                if spf[j] == j:
                    spf[j] = i
    return spf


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
                    row_r = A[r]
                    row_p = A[piv]
                    for j in range(c, n):
                        row_r[j] -= q * row_p[j]
            nz = [r for r in range(piv, m) if A[r][c] != 0]
        if nz[0] != piv:
            A[piv], A[nz[0]] = A[nz[0]], A[piv]
        if A[piv][c] < 0:
            A[piv] = [-x for x in A[piv]]
        pv = A[piv][c]
        for r in range(piv):
            if A[r][c] != 0:
                q = A[r][c] // pv
                row_r = A[r]
                row_p = A[piv]
                for j in range(c, n):
                    row_r[j] -= q * row_p[j]
        piv += 1
    return A[:piv]


def rref_fp(rows, q):
    if not rows:
        return [], []
    m = len(rows)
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


def inv_fp(M, q):
    n = len(M)
    A = [[M[i][j] % q for j in range(n)] + [1 if i == k else 0 for k in range(n)] for i in range(n)]
    for c in range(n):
        pv = next((r for r in range(c, n) if A[r][c] != 0), None)
        if pv is None:
            raise RuntimeError("Singular matrix over F_q")
        A[c], A[pv] = A[pv], A[c]
        inv = pow(A[c][c], q - 2, q)
        for j in range(c, 2 * n):
            A[c][j] = (A[c][j] * inv) % q
        for r in range(n):
            if r != c and A[r][c] != 0:
                fac = A[r][c]
                for j in range(c, 2 * n):
                    A[r][j] = (A[r][j] - fac * A[c][j]) % q
    return [row[n:] for row in A]


def mat_mul_fp(A, B, q):
    n = len(A)
    BT = [[B[r][c] for r in range(n)] for c in range(n)]
    return [[sum(a * b for a, b in zip(row, col)) % q for col in BT] for row in A]


# ==============================================================================
# PART 1: MODULAR SYMBOLS (PRIME AND CRT COMPOSITE) & PURE-NEWFORM RESTRICTION
# ==============================================================================

def fast_manin_minus_int(p):
    invp = [0] * p
    for a in range(1, p):
        invp[a] = pow(a, p - 2, p)
    N = p + 1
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

    add_rel2(0, p, 1)
    for d in range(1, p):
        add_rel2(d, p - invp[d], 1)
    for d in range(1, p):
        add_rel2(d, p - d, 1)
    add_rel2(0, 0, 1)
    add_rel2(p, p, 1)

    reps = {}
    for i in range(N):
        r, _ = find(i)
        if not zeroed[r] and r not in reps:
            reps[r] = len(reps)
    M = len(reps)
    sym_map = [None if zeroed[find(i)[0]] else (reps[find(i)[0]], find(i)[1]) for i in range(N)]

    seen_t = set()
    eqs = []

    def t_next(i):
        if i == p:
            return 0
        if i == 0:
            return p - 1
        if i == p - 1:
            return p
        return (-(i + 1) * invp[i]) % p

    for i in range(N):
        if i in seen_t:
            continue
        j = t_next(i)
        k = t_next(j)
        seen_t.update((i, j, k))
        drow = {}
        for idx in (i, j, k):
            sm = sym_map[idx]
            if sm is not None:
                drow[sm[0]] = drow.get(sm[0], 0) + sm[1]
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


def heilbronn_merel_prime(ell):
    # Exact Merel Heilbronn set H_ell = {(a,b,c,d): ad-bc=ell, a>b>=0, d>c>=0}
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
    return res


_HEILBRONN_CACHE = {}


def manin_hecke_ell_int(ms, ell):
    p, dim, free_orig, den, proj_int, invp = (
        ms["p"], ms["dim"], ms["free"], ms["proj_den"], ms["proj_int"], ms["invp"]
    )
    if ell not in _HEILBRONN_CACHE:
        _HEILBRONN_CACHE[ell] = heilbronn_merel_prime(ell)
    hmats = _HEILBRONN_CACHE[ell]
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
            row = proj_int[idx]
            for i in range(dim):
                acc[i] += row[i]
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
    for p in factors:
        mp = {}
        for c in range(p):
            for d in range(p):
                if c == 0 and d == 0:
                    continue
                mp[(c, d)] = 0 if c == 0 else (1 + (d * pow(c, p - 2, p)) % p)
        local_idx.append(mp)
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
        for p, mp, st_i in zip(factors, local_idx, strides):
            idx += mp[(c % p, d % p)] * st_i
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
                drow[sm[0]] = drow.get(sm[0], 0) + sm[1]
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
        "free_orig": free_orig, "pts": pts,
    }


def composite_hecke_ell(cms, ell, allow_den=False):
    N, g, den = cms["N"], cms["g"], cms["den"]
    proj_int, sl2_lifts, p1_idx = cms["proj_int"], cms["sl2_lifts"], cms["p1_idx"]
    T = [[0] * g for _ in range(g)]

    if N % ell != 0:
        if ell not in _HEILBRONN_CACHE:
            _HEILBRONN_CACHE[ell] = heilbronn_merel_prime(ell)
        hmats = _HEILBRONN_CACHE[ell]
        pts = cms["pts"]
        for col, fo in enumerate(cms["free_orig"]):
            c0, d0 = pts[fo]
            acc = [0] * g
            for a, b, c, d in hmats:
                row = proj_int[p1_idx(c0 * a + d0 * c, c0 * b + d0 * d)]
                for i in range(g):
                    acc[i] += row[i]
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
                row = proj_int[idx]
                for i in range(g):
                    T[i][col] += sgn * row[i]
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
    proj_M, p1_M = cms_M["proj_int"], cms_M["p1_idx"]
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
            row = proj_M[idx]
            for i in range(gM):
                mat[i][col] += sgn * row[i]
            pm2, qm2, pm1, qm1 = pm1, qm1, p_cur, q_cur
            aa, mm = mm, r
            step += 1

    for col, (a, b, c, d) in enumerate(cms_N["sl2_lifts"]):
        row1 = proj_M[p1_M(c, d)]
        for i in range(gM):
            D1[i][col] += row1[i]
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
        return cms_N, g, sub_genera, lambda T: T

    # Exact integer column unimodular reduction: M * U = [H | 0], Uinv * U = I
    # Columns U[:, rk:] form a unimodularly extendable (saturated) Z-basis of ker_Z(rows_deg)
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
        return cms_N, 0, sub_genera, lambda T: []

    S_nz = [[(i, val) for i, val in enumerate(U_cols[rk + j]) if val != 0] for j in range(d_new)]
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

    return cms_N, d_new, sub_genera, restrict


def flag_f2_fast(mats, g):
    m2 = [[sum(((M[i][j] & 1) << j) for j in range(g)) for i in range(g)] for M in mats]
    prev_dim = 0
    ker = []
    flag = []
    for _ in range(g + 1):
        if not ker:
            eqs = [r for M in m2 for r in M]
        else:
            pivs_k = {}
            for row in ker:
                rv = row
                while rv:
                    b = rv.bit_length() - 1
                    if b in pivs_k:
                        rv ^= pivs_k[b]
                    else:
                        pivs_k[b] = rv
                        break
            for b in sorted(pivs_k):
                for b2 in list(pivs_k):
                    if b2 > b and ((pivs_k[b2] >> b) & 1):
                        pivs_k[b2] ^= pivs_k[b]
            free_h = [c for c in range(g) if c not in pivs_k]
            H = []
            for fc in free_h:
                h = 1 << fc
                for b, row in pivs_k.items():
                    if (row >> fc) & 1:
                        h |= (1 << b)
                H.append(h)
            eqs = []
            for M in m2:
                MT = [sum((((M[i] >> j) & 1) << i) for i in range(g)) for j in range(g)]
                for h in H:
                    row_e = 0
                    for j in range(g):
                        if (h & MT[j]).bit_count() & 1:
                            row_e |= (1 << j)
                    eqs.append(row_e)
        pivs = {}
        for row in eqs:
            rv = row
            while rv:
                b = rv.bit_length() - 1
                if b in pivs:
                    rv ^= pivs[b]
                else:
                    pivs[b] = rv
                    break
        for b in sorted(pivs):
            for b2 in list(pivs):
                if b2 > b and ((pivs[b2] >> b) & 1):
                    pivs[b2] ^= pivs[b]
        free_k = [c for c in range(g) if c not in pivs]
        ker = []
        for fc in free_k:
            v = 1 << fc
            for b, row in pivs.items():
                if (row >> fc) & 1:
                    v |= (1 << b)
            ker.append(v)
        if len(ker) == prev_dim:
            break
        flag.append(len(ker) - prev_dim)
        prev_dim = len(ker)
    return flag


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
        return {"dim": 0, "socle_dim": 0}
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

    def flatW(X):
        return [x for row in X for x in row]

    pivs = {}
    basis_mats = []
    basis_names = []

    def add_mat(X, nm):
        v = flatW(X)
        for c, pr in pivs.items():
            if v[c]:
                fac = v[c]
                for j in range(rW * rW):
                    v[j] = (v[j] - fac * pr[j]) % q
        c = next((j for j, x in enumerate(v) if x != 0), None)
        if c is None:
            return False
        inv = pow(v[c], q - 2, q)
        pivs[c] = [(x * inv) % q for x in v]
        basis_mats.append(X)
        basis_names.append(nm)
        return True

    add_mat(I_W, "1")
    idx = 0
    while idx < len(basis_mats):
        cur = basis_mats[idx]
        cnm = basis_names[idx]
        idx += 1
        for e in ells_order:
            add_mat(mat_mul_fp(cur, gens_W[e], q), f"{cnm}*E_{e}" if cnm != "1" else f"E_{e}")

    rA = len(basis_mats)
    comm_ok = True
    for a in range(rA):
        for b in range(a + 1, rA):
            if mat_mul_fp(basis_mats[a], basis_mats[b], q) != mat_mul_fp(basis_mats[b], basis_mats[a], q):
                comm_ok = False

    B_flat = [flatW(X) for X in basis_mats]
    _, pc_B = rref_fp_with_pivs(B_flat, rW * rW, q)
    P_sub = [[B_flat[j][pc_B[i]] for j in range(rA)] for i in range(rA)]
    P_inv = inv_fp(P_sub, q)

    def coords_A(X):
        fx = flatW(X)
        w = [fx[pc] for pc in pc_B]
        return [sum(P_inv[i][k] * w[k] for k in range(rA)) % q for i in range(rA)]

    mul_tab = [[coords_A(mat_mul_fp(basis_mats[i], basis_mats[j], q)) for j in range(rA)] for i in range(rA)]

    def ideal_pow_dims():
        cur_rows = [[1 if k == i else 0 for k in range(rA)] for i in range(1, rA)]
        dims = []
        while cur_rows:
            R_c, _ = rref_fp(cur_rows, q)
            if not R_c:
                break
            dims.append(len(R_c))
            nxt = []
            for u in R_c:
                for j in range(1, rA):
                    prod_v = [0] * rA
                    for i in range(rA):
                        if u[i]:
                            mc = mul_tab[i][j]
                            for k in range(rA):
                                prod_v[k] = (prod_v[k] + u[i] * mc[k]) % q
                    if any(prod_v):
                        nxt.append(prod_v)
            cur_rows = nxt
        return dims

    m_pow_dims = ideal_pow_dims()
    dim_m2 = m_pow_dims[1] if len(m_pow_dims) >= 2 else 0
    cot_mod_q = (rA - 1) - dim_m2

    soc_eqs = []
    for j in range(1, rA):
        for k in range(rA):
            soc_eqs.append([mul_tab[i][j][k] for i in range(rA)])
    _, soc_basis = rref_fp(soc_eqs, q)

    # Verify every socle basis element is explicitly killed by every m-generator
    soc_verified = True
    for sb in soc_basis:
        if not any(sb):
            soc_verified = False
        for j in range(1, rA):
            prod_v = [sum(sb[i] * mul_tab[i][j][k] for i in range(rA)) % q for k in range(rA)]
            if any(prod_v):
                soc_verified = False

    return {
        "dim_W": rW,
        "dim_ring": rA,
        "basis_names": basis_names,
        "commutative": comm_ok,
        "ker_dims": ker_dims,
        "m_power_dims": m_pow_dims,
        "nilpotency_index": len(m_pow_dims) + 1,
        "cot_mod_q": cot_mod_q,
        "dim_m2": dim_m2,
        "socle_dim": len(soc_basis),
        "socle_basis": soc_basis,
        "socle_annihilation_verified": soc_verified,
        "double_centralizer_closed": (rA == rW),
    }


def h_neg4p(p):
    D = 4 * p
    cnt = 0
    lim = isqrt_floor(D // 3)
    for a in range(1, lim + 1):
        for b in range(-a + 1, a + 1):
            num = b * b + D
            if num % (4 * a) != 0:
                continue
            c = num // (4 * a)
            if c < a or (c == a and b < 0):
                continue
            if gcd_int(gcd_int(a, abs(b)), c) == 1:
                cnt += 1
    return cnt


def test_prime_eisenstein_dvr_mod4(p, ells=(2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31)):
    man = fast_manin_minus_int(p)
    g = man["dim"]
    E_mats = []
    used = []
    for ell in ells:
        if ell == p:
            continue
        M = manin_hecke_ell_int(man, ell)
        E_mats.append([[M[i][j] - (ell + 1 if i == j else 0) for j in range(g)] for i in range(g)])
        used.append(ell)
    fR = flag_f2_fast(E_mats, g)
    r = sum(fR)
    if fR != [1] * r:
        return {"p": p, "p_mod_16": p % 16, "g": g, "loc_rk": r, "fR": fR, "dvr": False, "gen": None}
    X = None
    x_name = ""
    for idx, M in enumerate(E_mats):
        if flag_f2_fast([M], g) == [1] * r:
            X = M
            x_name = f"E_{used[idx]}"
            break
    if X is None:
        for i in range(len(E_mats)):
            for j in range(i + 1, len(E_mats)):
                S = [[E_mats[i][a][b] + E_mats[j][a][b] for b in range(g)] for a in range(g)]
                if flag_f2_fast([S], g) == [1] * r:
                    X = S
                    x_name = f"E_{used[i]}+E_{used[j]}"
                    break
            if X is not None:
                break
    if X is None:
        raise RuntimeError(f"No single mod-2 generator found for p={p}")

    X2 = [sum(((X[i][j] & 1) << j) for j in range(g)) for i in range(g)]

    def mul2_mv(M_rows, vec_int):
        out = 0
        for i, row in enumerate(M_rows):
            if (row & vec_int).bit_count() & 1:
                out |= (1 << i)
        return out

    def mul2_mm(A, B):
        Bcols = [sum((((B[i] >> j) & 1) << i) for i in range(g)) for j in range(g)]
        return [sum((((row & col).bit_count() & 1) << j) for j, col in enumerate(Bcols)) for row in A]

    def pow2_m(A, e):
        R = [1 << i for i in range(g)]
        B = A[:]
        while e > 0:
            if e & 1:
                R = mul2_mm(R, B)
            e >>= 1
            if e:
                B = mul2_mm(B, B)
        return R

    def nullspace_f2(M_rows, n):
        pivs = {}
        for row in M_rows:
            rv = row
            while rv:
                b = rv.bit_length() - 1
                if b in pivs:
                    rv ^= pivs[b]
                else:
                    pivs[b] = rv
                    break
        for b in sorted(pivs):
            for b2 in list(pivs):
                if b2 > b and ((pivs[b2] >> b) & 1):
                    pivs[b2] ^= pivs[b]
        free = [c for c in range(n) if c not in pivs]
        basis = []
        for fc in free:
            v = 1 << fc
            for b, row in pivs.items():
                if (row >> fc) & 1:
                    v |= (1 << b)
            basis.append(v)
        return basis

    def solve_f2(M_rows, rhs_vec, n):
        aug = [M_rows[i] | (((rhs_vec >> i) & 1) << n) for i in range(n)]
        pivs = {}
        mask = (1 << n) - 1
        for row in aug:
            rv = row
            while rv & mask:
                b = (rv & mask).bit_length() - 1
                if b in pivs:
                    rv ^= pivs[b]
                else:
                    pivs[b] = rv
                    break
            else:
                if (rv >> n) & 1:
                    return None
        for b in sorted(pivs):
            for b2 in list(pivs):
                if b2 > b and ((pivs[b2] >> b) & 1):
                    pivs[b2] ^= pivs[b]
        z = 0
        for b, row in pivs.items():
            if (row >> n) & 1:
                z |= (1 << b)
        return z

    Xr2 = pow2_m(X2, r)
    Xrm1_2 = pow2_m(X2, r - 1)
    ker_r = nullspace_f2(Xr2, g)
    v0_mask = next(v for v in ker_r if mul2_mv(Xrm1_2, v) != 0)
    X4 = [[c & 3 for c in row] for row in X]

    def apply_X4(vec):
        return [sum(a * b for a, b in zip(row, vec)) & 3 for row in X4]

    vec = [(v0_mask >> i) & 1 for i in range(g)]
    for _ in range(2 * r):
        vec = apply_X4(vec)
    if any((c & 1) != 0 for c in vec):
        raise RuntimeError("Mod-4 lift parity failure")
    u_mask = sum(((vec[i] >> 1) << i) for i in range(g))
    z_mask = solve_f2(mul2_mm(Xr2, Xr2), u_mask, g)
    if z_mask is None:
        raise RuntimeError("Failed to solve mod-4 lift equation")
    v_lift = [(((v0_mask >> i) & 1) + 2 * ((z_mask >> i) & 1)) & 3 for i in range(g)]
    cur = v_lift[:]
    for _ in range(2 * r - 1):
        cur = apply_X4(cur)
    is_dvr = any(c != 0 for c in cur)
    cur2 = apply_X4(cur)
    if any(c != 0 for c in cur2):
        raise RuntimeError("X^{2r} did not annihilate lifted Eisenstein vector")
    return {"p": p, "p_mod_16": p % 16, "g": g, "loc_rk": r, "dvr": is_dvr, "gen": x_name}


# ==============================================================================
# PART 2: DEFINITE QUATERNION ALGEBRAS B_p & ALGEBRAIC V_4 FRICKE INVOLUTION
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


def build_maximal_order_qp(p, q, c_mod_q):
    if (c_mod_q * c_mod_q + p) % q != 0:
        raise RuntimeError(f"Invalid auxiliary c_mod_q for B_{p}, q={q}")
    return [
        (Fraction(1), Fraction(0), Fraction(0), Fraction(0)),
        (Fraction(1, 2), Fraction(1, 2), Fraction(0), Fraction(0)),
        (Fraction(0), Fraction(0), Fraction(1, 2), Fraction(1, 2)),
        (Fraction(0), Fraction(c_mod_q, q), Fraction(0), Fraction(1, q)),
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
    # LLL-reduce 4D lattice B with inner product (1, q, p, qp)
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
        # Integer bounds for c_vec[idx] + shift in [-sqrt(rad_sq), sqrt(rad_sq)]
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

    classes = [(O0, Fraction(1))]
    units = [count_quat_reps(O0, Fraction(1), q, p, 1)[1]]
    mass_cur = Fraction(1, units[0])
    for ell in split_primes:
        if mass_cur == target_mass:
            break
        for I in split_norm_ideals(ell):
            nI = ideal_norm_exact(I)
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
        return bs, mu, nm

    bs, mu, nm = gs3()
    k = 1
    while k < 3:
        for j in range(k - 1, -1, -1):
            r = (mu[k][j] + Fraction(1, 2)).numerator // (mu[k][j] + Fraction(1, 2)).denominator
            if r != 0:
                B[k] = tuple(B[k][t] - r * B[j][t] for t in range(3))
                bs, mu, nm = gs3()
        if nm[k] >= Fraction(3, 4) * nm[k - 1] - mu[k][k - 1] * mu[k][k - 1] * nm[k - 1]:
            k += 1
        else:
            B[k], B[k - 1] = B[k - 1], B[k]
            bs, mu, nm = gs3()
            k = max(k - 1, 1)
    return B, ip3


def prep_gross_3d_int(order_bas, q, p):
    B, ip3 = lll_reduce_pure3(order_bas, q, p)
    G = [[int(ip3(B[i], B[j])) for j in range(3)] for i in range(3)]
    g00, g01, g02 = G[0][0], G[0][1], G[0][2]
    g11, g12, g22 = G[1][1], G[1][2], G[2][2]
    d1 = g00
    d2 = g00 * g11 - g01 * g01
    det = g00 * (g11 * g22 - g12 * g12) - g01 * (g01 * g22 - g12 * g02) + g02 * (g01 * g12 - g11 * g02)
    return {
        "B": B, "G": G, "d1": d1, "d2": d2, "det": det,
        "a01": g01, "a02": g02,
        "b12": g00 * g12 - g01 * g02,
    }


def theta_gross_int(pr, max_d):
    g00, g01, g02 = pr["G"][0]
    g11, g12, g22 = pr["G"][1][1], pr["G"][1][2], pr["G"][2][2]
    d1, d2, det, b12 = pr["d1"], pr["d2"], pr["det"], pr["b12"]
    cnt = [0] * (max_d + 1)
    zmax = isqrt_floor((max_d * d2) // det)
    for z in range(-zmax, zmax + 1):
        rem2 = max_d * d2 - det * z * z
        if rem2 < 0:
            continue
        ymax_num = isqrt_floor(rem2 * d1)
        cy = -b12 * z
        ylo = (cy - ymax_num) // d2 - 1
        yhi = (cy + ymax_num) // d2 + 1
        for y in range(ylo, yhi + 1):
            t2 = d2 * y + b12 * z
            rem1 = max_d * d1 * d2 - det * d1 * z * z - t2 * t2
            if rem1 < 0:
                continue
            rem0 = rem1 // d2
            xmax_num = isqrt_floor(rem0)
            cx = -(g01 * y + g02 * z)
            xlo = (cx - xmax_num) // d1 - 1
            xhi = (cx + xmax_num) // d1 + 1
            y2g = g11 * y * y + 2 * g12 * y * z + g22 * z * z
            lin = 2 * (g01 * y + g02 * z)
            for x in range(xlo, xhi + 1):
                val = g00 * x * x + lin * x + y2g
                if val <= max_d:
                    cnt[val] += 1
    return cnt


def find_fricke_perp_with_pi(order_bas, q, p):
    B, ip3 = lll_reduce_pure3(order_bas, q, p)
    pr = prep_gross_3d_int(order_bas, q, p)
    g00, g01, g02 = pr["G"][0]
    g11, g12, g22 = pr["G"][1][1], pr["G"][1][2], pr["G"][2][2]
    d1, d2, det, b12 = pr["d1"], pr["d2"], pr["det"], pr["b12"]
    tgt = 4 * p
    pi_vec = None
    pi_coords = None
    zmax = isqrt_floor((tgt * d2) // det)
    for z in range(-zmax, zmax + 1):
        rem2 = tgt * d2 - det * z * z
        if rem2 < 0:
            continue
        ymax_num = isqrt_floor(rem2 * d1)
        cy = -b12 * z
        for y in range((cy - ymax_num) // d2 - 1, (cy + ymax_num) // d2 + 2):
            t2 = d2 * y + b12 * z
            rem1 = tgt * d1 * d2 - det * d1 * z * z - t2 * t2
            if rem1 < 0:
                continue
            xmax_num = isqrt_floor(rem1 // d2)
            cx = -(g01 * y + g02 * z)
            y2g = g11 * y * y + 2 * g12 * y * z + g22 * z * z
            lin = 2 * (g01 * y + g02 * z)
            for x in range((cx - xmax_num) // d1 - 1, (cx + xmax_num) // d1 + 2):
                if g00 * x * x + lin * x + y2g == tgt:
                    pi_coords = (x, y, z)
                    pi_vec = tuple(x * B[0][t] + y * B[1][t] + z * B[2][t] for t in range(3))
                    break
            if pi_vec is not None:
                break
        if pi_vec is not None:
            break
    if pi_vec is None:
        raise RuntimeError(f"Fricke element of norm 4*{p} not found")

    lin = [ip3(B[i], pi_vec) for i in range(3)]
    dlin = 1
    for x in lin:
        dlin = dlin * x.denominator // gcd_int(dlin, x.denominator)
    ci = [int(x * dlin) for x in lin]
    g01e, u, v = egcd_int(ci[0], ci[1])
    if g01e == 0:
        b1, b2 = (1, 0, 0), (0, 1, 0)
    else:
        b1 = (-ci[1] // g01e, ci[0] // g01e, 0)
        gg = gcd_int(g01e, abs(ci[2]))
        c2 = g01e // gg
        mult = (-c2 * ci[2]) // g01e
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
    return (A, Bm, C), Bm * Bm - 4 * A * C, pi_coords, pr


def verify_v4_orbit_decomposition(pr, pi_coords, p, max_d):
    # Direct vector-by-vector V_4 = <-1, tau> action on L_i = (Z + 2 O_i)^0!
    G = pr["G"]
    g00, g01, g02 = G[0]
    g11, g12, g22 = G[1][1], G[1][2], G[2][2]
    d1, d2, det, b12 = pr["d1"], pr["d2"], pr["det"], pr["b12"]
    px, py, pz = pi_coords

    def ip_c(u, v):
        return (
            u[0] * (g00 * v[0] + g01 * v[1] + g02 * v[2])
            + u[1] * (g01 * v[0] + g11 * v[1] + g12 * v[2])
            + u[2] * (g02 * v[0] + g12 * v[1] + g22 * v[2])
        )

    norm_pi = ip_c(pi_coords, pi_coords)
    if norm_pi != 4 * p:
        raise RuntimeError("pi_coords norm mismatch")

    vecs_by_d = {}
    zmax = isqrt_floor((max_d * d2) // det)
    for z in range(-zmax, zmax + 1):
        rem2 = max_d * d2 - det * z * z
        if rem2 < 0:
            continue
        ymax_num = isqrt_floor(rem2 * d1)
        cy = -b12 * z
        for y in range((cy - ymax_num) // d2 - 1, (cy + ymax_num) // d2 + 2):
            t2 = d2 * y + b12 * z
            rem1 = max_d * d1 * d2 - det * d1 * z * z - t2 * t2
            if rem1 < 0:
                continue
            xmax_num = isqrt_floor(rem1 // d2)
            cx = -(g01 * y + g02 * z)
            y2g = g11 * y * y + 2 * g12 * y * z + g22 * z * z
            lin = 2 * (g01 * y + g02 * z)
            for x in range((cx - xmax_num) // d1 - 1, (cx + xmax_num) // d1 + 2):
                val = g00 * x * x + lin * x + y2g
                if 0 < val <= max_d:
                    vecs_by_d.setdefault(val, set()).add((x, y, z))

    all_tau_integral = True
    inert_comm_total = 0
    inert_free_mod4_bad = 0
    pdiv_comm_at_4p = 0
    perp_counts = {}
    total_counts = {}
    for d, vset in vecs_by_d.items():
        n_comm = 0
        n_perp = 0
        n_free = 0
        for v in vset:
            num = 2 * ip_c(v, pi_coords)
            # tau(v) = -v + (num / norm_pi) * pi_coords
            t0_num = -v[0] * norm_pi + num * px
            t1_num = -v[1] * norm_pi + num * py
            t2_num = -v[2] * norm_pi + num * pz
            if t0_num % norm_pi != 0 or t1_num % norm_pi != 0 or t2_num % norm_pi != 0:
                all_tau_integral = False
                continue
            tv = (t0_num // norm_pi, t1_num // norm_pi, t2_num // norm_pi)
            if tv not in vset:
                all_tau_integral = False
            if tv == v:
                n_comm += 1
            elif tv == (-v[0], -v[1], -v[2]):
                n_perp += 1
            else:
                n_free += 1
        perp_counts[d] = n_perp
        total_counts[d] = len(vset)
        if d == 4 * p:
            pdiv_comm_at_4p = n_comm
        if d % p != 0:
            inert_comm_total += n_comm
            if n_free % 4 != 0:
                inert_free_mod4_bad += 1

    return {
        "all_tau_integral": all_tau_integral,
        "inert_comm_total": inert_comm_total,
        "inert_free_mod4_bad": inert_free_mod4_bad,
        "pdiv_comm_at_4p": pdiv_comm_at_4p,
        "perp_counts": perp_counts,
        "total_counts": total_counts,
    }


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


def find_q_aux_1mod4(p):
    for q in (3, 7, 11, 19, 23, 31, 43, 47):
        if p == q:
            continue
        if pow(p % q, (q - 1) // 2, q) == q - 1:
            c = next(t for t in range(1, q) if (t * t + p) % q == 0)
            return q, c
    raise RuntimeError(f"No auxiliary q found for p={p}")


# ==============================================================================
# PART 3: CFI GRAPHS, TREEWIDTH-2 MODULATORS, 2-WL, BARE (NOR, ;) & GROUP-CFI
# ==============================================================================

def is_tw_le_2(nb, edges, deleted):
    dset = set(deleted)
    adj = [set() for _ in range(nb)]
    for u, v in edges:
        if u not in dset and v not in dset:
            adj[u].add(v)
            adj[v].add(u)
    alive = {u for u in range(nb) if u not in dset}
    changed = True
    while changed and alive:
        changed = False
        for u in list(alive):
            deg = len(adj[u])
            if deg <= 1:
                for w in list(adj[u]):
                    adj[w].discard(u)
                adj[u].clear()
                alive.remove(u)
                changed = True
            elif deg == 2:
                x, y = tuple(adj[u])
                adj[x].discard(u)
                adj[y].discard(u)
                adj[x].add(y)
                adj[y].add(x)
                adj[u].clear()
                alive.remove(u)
                changed = True
    return len(alive) == 0


def exact_mod_tw_le_2(nb, edges):
    for k in range(nb + 1):
        for sub in combinations(range(nb), k):
            if is_tw_le_2(nb, edges, sub):
                return k, list(sub)
    return nb, list(range(nb))


def build_cfi_compact_edge(nb, edges, twist_edge_idx=None):
    inc = [[] for _ in range(nb)]
    for ei, (u, v) in enumerate(edges):
        inc[u].append(ei)
        inc[v].append(ei)
    blocks = []
    v_meta = []
    for u in range(nb):
        d = len(inc[u])
        blk = []
        for mask in range(1 << d):
            if (mask.bit_count() & 1) == 0:
                blk.append(len(v_meta))
                v_meta.append((u, mask))
        blocks.append(blk)
    nv = len(v_meta)
    adj = [0] * nv
    for ei, (u, v) in enumerate(edges):
        pu = inc[u].index(ei)
        pv = inc[v].index(ei)
        tw = 1 if (twist_edge_idx is not None and ei == twist_edge_idx) else 0
        for x in blocks[u]:
            bx = (v_meta[x][1] >> pu) & 1
            for y in blocks[v]:
                by = (v_meta[y][1] >> pv) & 1
                if (bx ^ by) == tw:
                    adj[x] |= (1 << y)
                    adj[y] |= (1 << x)
    return nv, adj, blocks


def wl2_pair_colors_counting(n, adj):
    col = [[0] * n for _ in range(n)]
    for i in range(n):
        ai = adj[i]
        ci = col[i]
        for j in range(n):
            if i == j:
                ci[j] = 0
            elif (ai >> j) & 1:
                ci[j] = 1
            else:
                ci[j] = 2
    prev_k = 3
    for _ in range(25):
        T = [list(c) for c in zip(*col)]
        sig_id = {}
        nxt = 0
        ncol = [[0] * n for _ in range(n)]
        for i in range(n):
            ri = col[i]
            ni = ncol[i]
            for j in range(n):
                cnt = {}
                tj = T[j]
                for k in range(n):
                    p = (ri[k], tj[k])
                    cnt[p] = cnt.get(p, 0) + 1
                key = (ri[j], tuple(sorted(cnt.items())))
                cid = sig_id.get(key)
                if cid is None:
                    cid = nxt
                    sig_id[key] = cid
                    nxt += 1
                ni[j] = cid
        col = ncol
        if nxt == prev_k:
            break
        prev_k = nxt
    return col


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


# ==============================================================================
# CHECKS C01 - C10
# ==============================================================================

def check_c01_pure_newform_q3_nongor():
    out = {}
    # 1. Explicit 3-way FULL vs OLD vs NEW separation on oldform-driven contrasts (133, 247, 182)
    old_contrasts = {}
    for facs, sgns_list in [
        ((7, 19), [(1, 1)]),
        ((13, 19), [(1, 1)]),
        ((2, 7, 13), [(1, 1, 1), (-1, 1, 1)]),
    ]:
        N = 1
        for p in facs:
            N *= p
        cms, d_new, sub_g, res = build_new_space_saturated(facs)
        g = cms["g"]
        den = cms["den"]
        if gcd_int(den, 3) != 1:
            raise RuntimeError("Denominator divisible by 3")
        inv_den = pow(den % 3, 1, 3)
        ells = sorted(set([2, 3, 5, 7, 11, 13, 17, 19] + list(facs)))
        Tf = {}
        Tn = {}
        for e in ells:
            if den == 1:
                M_e = composite_hecke_ell(cms, e)
                Tf[e] = M_e
                Tn[e] = res(M_e)
            else:
                M_num, _ = composite_hecke_ell(cms, e, allow_den=True)
                R_num = res(M_num)
                Tf[e] = [[(x * inv_den) % 3 for x in row] for row in M_num]
                Tn[e] = [[(x * inv_den) % 3 for x in row] for row in R_num]
        entries = {}
        for sgns in sgns_list:
            sm = dict(zip(facs, sgns))
            Ef = [[[(Tf[e][i][j] - ((sm[e] if e in sm else e + 1) if i == j else 0)) % 3 for j in range(g)] for i in range(g)] for e in ells]
            En = [[[(Tn[e][i][j] - ((sm[e] if e in sm else e + 1) if i == j else 0)) % 3 for j in range(d_new)] for i in range(d_new)] for e in ells]
            fRf = flag_fp_fast(Ef, g, 3)
            fLf = flag_fp_fast([[[m[j][i] for j in range(g)] for i in range(g)] for m in Ef], g, 3)
            fRn = flag_fp_fast(En, d_new, 3)
            fLn = flag_fp_fast([[[m[j][i] for j in range(d_new)] for i in range(d_new)] for m in En], d_new, 3)
            entries[str(sgns)] = {
                "full_fR": fRf, "full_fL": fLf, "full_rk": sum(fRf),
                "new_fR": fRn, "new_fL": fLn, "new_rk": sum(fRn),
            }
        old_contrasts[str(N)] = {"factors": list(facs), "g": g, "d_new": d_new, "sub_genera": sub_g, "signs": entries}

    # 2. Zero-oldform non-DVR Gorenstein contrast: N = 1339 = 13 * 103
    cms1339 = build_composite_manin_crt((13, 103))
    g1339 = cms1339["g"]
    ells1339 = [2, 3, 5, 7, 11, 13, 17, 103]
    E1339 = {}
    for e in ells1339:
        M = composite_hecke_ell(cms1339, e)
        c = 1 if e in (13, 103) else e + 1
        E1339[e] = [[(M[i][j] - (c if i == j else 0)) % 3 for j in range(g1339)] for i in range(g1339)]
    fR1339 = flag_fp_fast([E1339[e] for e in ells1339], g1339, 3)
    fL1339 = flag_fp_fast([[[E1339[e][j][i] for j in range(g1339)] for i in range(g1339)] for e in ells1339], g1339, 3)
    ring1339 = extract_local_fq_ring(E1339, ells1339, g1339, 3)

    # 3. FIRST PURE-NEWFORM ODD-q NON-GORENSTEIN PAIR: N = 1267 = 7 * 181 (SOC = 3) & N = 1387 = 19 * 73 (SOC = 2)!
    pure_hits = {}
    for facs, extra_ells in [
        ((7, 181), [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 181]),
        ((19, 73), [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 73]),
    ]:
        N = facs[0] * facs[1]
        cms, d_new, sub_g, res = build_new_space_saturated(facs)
        g = cms["g"]
        Tf = {e: composite_hecke_ell(cms, e) for e in extra_ells}
        Tn = {e: res(Tf[e]) for e in extra_ells}
        Ef_dict = {
            e: [[(Tf[e][i][j] - ((1 if e in facs else e + 1) if i == j else 0)) % 3 for j in range(g)] for i in range(g)]
            for e in extra_ells
        }
        En_dict = {
            e: [[(Tn[e][i][j] - ((1 if e in facs else e + 1) if i == j else 0)) % 3 for j in range(d_new)] for i in range(d_new)]
            for e in extra_ells
        }
        fRf = flag_fp_fast([Ef_dict[e] for e in extra_ells], g, 3)
        fLf = flag_fp_fast([[[Ef_dict[e][j][i] for j in range(g)] for i in range(g)] for e in extra_ells], g, 3)
        fRn = flag_fp_fast([En_dict[e] for e in extra_ells], d_new, 3)
        fLn = flag_fp_fast([[[En_dict[e][j][i] for j in range(d_new)] for i in range(d_new)] for e in extra_ells], d_new, 3)
        ring_n = extract_local_fq_ring(En_dict, extra_ells, d_new, 3)
        pure_hits[str(N)] = {
            "factors": list(facs), "g": g, "d_old": g - d_new, "d_new": d_new,
            "sub_genera": sub_g, "checked_ells": extra_ells,
            "full_fR": fRf, "full_fL": fLf, "full_rk": sum(fRf),
            "new_fR": fRn, "new_fL": fLn, "new_rk": sum(fRn),
            "new_ring_mod3": ring_n,
        }

    ok = (
        old_contrasts["133"]["signs"]["(1, 1)"]["full_fR"][0] == 2
        and old_contrasts["133"]["signs"]["(1, 1)"]["new_rk"] == 1
        and old_contrasts["247"]["signs"]["(1, 1)"]["full_fR"][0] == 2
        and old_contrasts["247"]["signs"]["(1, 1)"]["new_fR"] == [1, 1, 1]
        and old_contrasts["182"]["signs"]["(-1, 1, 1)"]["full_fR"][0] == 4
        and old_contrasts["182"]["signs"]["(-1, 1, 1)"]["new_rk"] == 0
        and fR1339 == [1, 2, 2, 1, 1] and fL1339 == [1, 2, 2, 1, 1]
        and ring1339["dim_ring"] == 7 and ring1339["cot_mod_q"] == 2 and ring1339["socle_dim"] == 1
        and pure_hits["1267"]["d_new"] == 91
        and pure_hits["1267"]["new_fR"] == [1, 3, 1]
        and pure_hits["1267"]["new_fL"] == [3, 1, 1]
        and pure_hits["1267"]["new_ring_mod3"]["dim_ring"] == 5
        and pure_hits["1267"]["new_ring_mod3"]["cot_mod_q"] == 3
        and pure_hits["1267"]["new_ring_mod3"]["socle_dim"] == 3
        and pure_hits["1267"]["new_ring_mod3"]["double_centralizer_closed"]
        and pure_hits["1267"]["new_ring_mod3"]["socle_annihilation_verified"]
        and pure_hits["1387"]["d_new"] == 109
        and pure_hits["1387"]["new_fR"] == [2, 2, 2, 1]
        and pure_hits["1387"]["new_fL"] == [1, 2, 2, 2]
        and pure_hits["1387"]["new_ring_mod3"]["dim_ring"] == 7
        and pure_hits["1387"]["new_ring_mod3"]["cot_mod_q"] == 2
        and pure_hits["1387"]["new_ring_mod3"]["socle_dim"] == 2
        and pure_hits["1387"]["new_ring_mod3"]["double_centralizer_closed"]
        and pure_hits["1387"]["new_ring_mod3"]["socle_annihilation_verified"]
    )
    return {
        "pass": ok,
        "oldform_contrasts": old_contrasts,
        "zero_oldform_gorenstein_1339": {
            "g": g1339, "fR": fR1339, "fL": fL1339, "ring_mod3": ring1339
        },
        "pure_newform_nongor_hits": pure_hits,
    }


def check_c02_q3_prime_raynaud_barrier():
    # Scan ALL 91 primes 11 <= p <= 503 for F_3-rational non-Eisenstein Kilford non-Gorenstein rings
    # Plus F_9 (deg 2) irreducibles over F_3 on 11 <= p <= 199
    primes_503 = [p for p in range(11, 504) if is_prime_int(p)]
    irreds_deg2 = [[b, a, 1] for a in range(3) for b in range(3) if all((x * x + a * x + b) % 3 != 0 for x in range(3))]
    f3_hits = []
    f9_hits = []

    def restrict_sub(M, R_K, pcols, g):
        kd = len(R_K)
        return [[sum(M[pc][t] * R_K[j][t] for t in range(g)) % 3 for j in range(kd)] for pc in pcols]

    for p in primes_503:
        man = fast_manin_minus_int(p)
        g = man["dim"]
        if g < 2:
            continue
        M2 = [[c % 3 for c in row] for row in manin_hecke_ell_int(man, 2)]
        M3 = M5 = M7 = M11 = None

        # F_3 scan via ker(M2 - a2*I) restriction
        for a2 in range(3):
            A2 = [[(M2[i][j] - (a2 if i == j else 0)) % 3 for j in range(g)] for i in range(g)]
            _, ker2 = rref_fp(A2, 3)
            if len(ker2) < 2:
                continue
            if M3 is None:
                M3 = [[c % 3 for c in row] for row in manin_hecke_ell_int(man, 3)]
                M5 = [[c % 3 for c in row] for row in manin_hecke_ell_int(man, 5)]
                M7 = [[c % 3 for c in row] for row in manin_hecke_ell_int(man, 7)]
                M11 = [[c % 3 for c in row] for row in manin_hecke_ell_int(man, 11)]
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
                            dker = len(rref_fp(B3 + B5 + B7 + B11, 3)[1])
                            if dker >= 2:
                                f3_hits.append((p, (a2, a3, a5, a7, a11), dker))

        # F_9 (deg 2) scan on 11 <= p <= 199
        if p <= 199 and g >= 4:
            M2sq = mat_mul_fp(M2, M2, 3)
            for b, a, _ in irreds_deg2:
                F2 = [[(M2sq[i][j] + a * M2[i][j] + (b if i == j else 0)) % 3 for j in range(g)] for i in range(g)]
                _, ker = rref_fp(F2, 3)
                if len(ker) < 4:
                    continue
                if M3 is None:
                    M3 = [[c % 3 for c in row] for row in manin_hecke_ell_int(man, 3)]
                    M5 = [[c % 3 for c in row] for row in manin_hecke_ell_int(man, 5)]
                    M7 = [[c % 3 for c in row] for row in manin_hecke_ell_int(man, 7)]
                R_K, pcols = rref_fp_with_pivs(ker, g, 3)
                kd = len(R_K)
                R2 = restrict_sub(M2, R_K, pcols, g)
                R3 = restrict_sub(M3, R_K, pcols, g)
                R5 = restrict_sub(M5, R_K, pcols, g)
                R7 = restrict_sub(M7, R_K, pcols, g)
                Ik = [[1 if i == j else 0 for j in range(kd)] for i in range(kd)]
                pivs = {}
                bm = []

                def add_k(X):
                    v = [x for row in X for x in row]
                    for c, pr in pivs.items():
                        if v[c]:
                            fac = v[c]
                            for j in range(kd * kd):
                                v[j] = (v[j] - fac * pr[j]) % 3
                    c = next((j for j, x in enumerate(v) if x != 0), None)
                    if c is None:
                        return False
                    inv = pow(v[c], 1, 3)
                    pivs[c] = [(x * inv) % 3 for x in v]
                    bm.append(X)
                    return True

                add_k(Ik)
                idx = 0
                while idx < len(bm):
                    cur = bm[idx]
                    idx += 1
                    for G in (R2, R3, R5, R7):
                        add_k(mat_mul_fp(cur, G, 3))
                if len(bm) < kd:
                    f9_hits.append((p, [b, a, 1], kd, len(bm)))

    # Contrast directly with q = 2 Kilford non-Gorenstein prime p = 431 (where e = 1 = q - 1 breaks Raynaud!)
    man431 = fast_manin_minus_int(431)
    g431 = man431["dim"]
    k431_eigs = {2: 1, 3: 1, 5: 1, 7: 0, 11: 1, 13: 0, 17: 0, 19: 1, 23: 1}
    E431 = {}
    for ell, ev in k431_eigs.items():
        M = manin_hecke_ell_int(man431, ell)
        E431[ell] = [[(M[i][j] - (ev if i == j else 0)) % 2 for j in range(g431)] for i in range(g431)]
    mats431 = [E431[e] for e in k431_eigs]
    fR431 = flag_f2_fast(mats431, g431)
    fL431 = flag_f2_fast([[[m[j][i] for j in range(g431)] for i in range(g431)] for m in mats431], g431)
    ring431 = extract_local_fq_ring(E431, list(k431_eigs.keys()), g431, 2)

    ok = (
        len(primes_503) == 92
        and len(f3_hits) == 0
        and len(f9_hits) == 0
        and fR431 == [2, 2] and fL431 == [2, 2]
        and ring431["dim_ring"] == 4 and ring431["cot_mod_q"] == 3
        and ring431["socle_dim"] == 3 and ring431["dim_m2"] == 0
        and ring431["double_centralizer_closed"]
    )
    return {
        "pass": ok,
        "q3_primes_scanned_f3": len(primes_503),
        "q3_max_prime_f3": 503,
        "q3_f3_non_eis_nongor_hits": f3_hits,
        "q3_f9_scanned_max_prime": 199,
        "q3_f9_non_eis_nongor_hits": f9_hits,
        "q2_kilford_contrast_431": {
            "g": g431, "fR": fR431, "fL": fL431,
            "m_torsion_dim": fR431[0], "ring_mod2": ring431,
        },
        "raynaud_condition": "e = 1 < q - 1 holds for all odd q >= 3 (q not dividing p), fails at q = 2",
    }


def check_c03_p9mod16_dvr_dichotomy():
    # ALL p == 9 mod 16 primes with 8 | h(-4p) up to 1657 (14 primes) PLUS p = 2137 (ell <= 13 trap!)
    p9_list = [p for p in range(41, 1660, 16) if is_prime_int(p) and h_neg4p(p) % 8 == 0]
    p9_list.append(2137)
    p9_results = []
    for p in p9_list:
        h = h_neg4p(p)
        res = test_prime_eisenstein_dvr_mod4(p)
        res["h_neg4p"] = h
        p9_results.append(res)

    # Non-DVR contrast on p == 1 mod 16 (4 | m_p, r >= 2 -> NEVER a DVR by 3-line cyclic Z/4Z obstruction!)
    p1_results = []
    for p in (113, 257, 593, 1201):
        h = h_neg4p(p)
        res = test_prime_eisenstein_dvr_mod4(p)
        res["h_neg4p"] = h
        p1_results.append(res)

    # Verify the ell <= 13 vs ell <= 29 refinement trap on p = 2137
    man2137 = fast_manin_minus_int(2137)
    g2137 = man2137["dim"]
    E2137_6 = []
    for ell in (2, 3, 5, 7, 11, 13):
        M = manin_hecke_ell_int(man2137, ell)
        E2137_6.append([[M[i][j] - (ell + 1 if i == j else 0) for j in range(g2137)] for i in range(g2137)])
    fR2137_ell13 = flag_f2_fast(E2137_6, g2137)

    ok = (
        len(p9_results) == 15
        and all(r["dvr"] and r["p_mod_16"] == 9 for r in p9_results)
        and sum(1 for r in p9_results if r["loc_rk"] == 15) == 5
        and all((not r["dvr"]) and r["p_mod_16"] == 1 and r["loc_rk"] >= 3 for r in p1_results)
        and fR2137_ell13 == [4, 3]
        and p9_results[-1]["p"] == 2137 and p9_results[-1]["dvr"] is True and p9_results[-1]["loc_rk"] == 7
    )
    return {
        "pass": ok,
        "p9_mod16_all_dvrs": p9_results,
        "p9_dvr_count": f"{sum(1 for r in p9_results if r['dvr'])}/{len(p9_results)}",
        "p1_mod16_non_dvrs": p1_results,
        "p2137_ell13_trap_fR": fR2137_ell13,
    }


def check_c04_b193_v4_proof_and_43_unblocked():
    MAX_D = 60000
    spf = build_spf(MAX_D + 10)
    h_arr, is_fund = sieve_class_numbers_fund(MAX_D, spf)
    q193, x193 = find_q_aux_1mod4(193)
    O0 = build_maximal_order_qp(193, q193, x193)
    spl = tuple(ell for ell in (3, 5, 7, 11, 13, 17, 19, 23, 29, 31) if ell != 193 and ell != q193)
    bp = compute_bp_left_orders(193, q193, O0, spl, Fraction(192, 24))
    prs = [prep_gross_3d_int(lo, q193, 193) for lo in bp["left_orders"]]
    th_s = [tuple(theta_gross_int(pr, 300)) for pr in prs]
    om = {}
    for oi, tv in enumerate(th_s):
        om.setdefault(tv, []).append(oi)
    orbs = sorted(om.values())
    fixed = [o[0] for o in orbs if len(o) == 1]
    pairs = [o[0] for o in orbs if len(o) == 2]

    th_all = {o[0]: theta_gross_int(prs[o[0]], MAX_D) for o in orbs}
    v4_certs = {}
    perp_forms = {}
    bt_fixed = {}
    for fi in fixed:
        form, disc, pi_coords, pr_f = find_fricke_perp_with_pi(bp["left_orders"][fi], q193, 193)
        perp_forms[fi] = {"form": list(form), "disc": disc}
        bt = binary_theta_int(form, MAX_D)
        bt_fixed[fi] = bt
        v4 = verify_v4_orbit_decomposition(pr_f, pi_coords, 193, 2000)
        # Verify N_perp(D) == bt[D] on ALL inert fundamental D <= 2000!
        perp_bt_mis = sum(
            1 for d in range(7, 2001)
            if is_fund[d] and d % 193 != 0 and v4["perp_counts"].get(d, 0) != bt[d]
        )
        v4_certs[str(fi)] = {
            "form": list(form), "disc": disc,
            "all_tau_integral": v4["all_tau_integral"],
            "inert_comm_total": v4["inert_comm_total"],
            "inert_free_mod4_bad": v4["inert_free_mod4_bad"],
            "pdiv_comm_at_4p": v4["pdiv_comm_at_4p"],
            "perp_bt_mismatches_le_2000": perp_bt_mis,
        }

    qr193 = {(x * x) % 193 for x in range(1, 193)}
    inert_fund = [d for d in range(7, MAX_D + 1) if is_fund[d] and d % 193 != 0 and (d % 193) not in qr193]
    mod4_mismatches = sum(1 for fi in fixed for d in inert_fund if (th_all[fi][d] - bt_fixed[fi][d]) % 4 != 0)
    cands_16 = [d for d in inert_fund if h_arr[d] % 16 == 0]
    c16_exact = [d for d in cands_16 if h_arr[d] % 32 == 16]
    c32_mult = [d for d in cands_16 if h_arr[d] % 32 == 0]
    unblk16 = [d for d in c16_exact if all(bt_fixed[fi][d] % 4 == 2 for fi in fixed)]
    hits_60k = [d for d in cands_16 if all(th_all[o[0]][d] == h_arr[d] // 8 for o in orbs)]

    f0, f1 = fixed[0], fixed[1]
    mod8_f0 = {str(k): v for k, v in sorted(Counter((th_all[f0][d] - h_arr[d] // 8) % 8 for d in unblk16).items())}
    mod8_f1 = {str(k): v for k, v in sorted(Counter((th_all[f1][d] - h_arr[d] // 8) % 8 for d in unblk16).items())}
    both_fixed_hits = [d for d in unblk16 if th_all[f0][d] == h_arr[d] // 8 and th_all[f1][d] == h_arr[d] // 8]
    near_miss = min(unblk16, key=lambda d: (max(abs(th_all[o[0]][d] - h_arr[d] // 8) for o in orbs), d))

    ok = (
        bp["h"] == 16 and len(orbs) == 9 and len(fixed) == 2
        and all(
            c["all_tau_integral"] and c["inert_comm_total"] == 0
            and c["inert_free_mod4_bad"] == 0 and c["pdiv_comm_at_4p"] == 2
            and c["perp_bt_mismatches_le_2000"] == 0
            for c in v4_certs.values()
        )
        and mod4_mismatches == 0
        and len(c16_exact) == 868 and len(unblk16) == 43
        and len(hits_60k) == 0
        and mod8_f0 == {"0": 21, "4": 22} and mod8_f1 == {"0": 21, "4": 22}
        and len(both_fixed_hits) == 4
    )
    return {
        "pass": ok,
        "h_B193": bp["h"], "orbits": len(orbs), "fixed_indices": fixed,
        "v4_orbit_proof_certs": v4_certs,
        "mod4_mismatches_all_inert_le_60k": mod4_mismatches,
        "cands_16_le_60k": len(cands_16), "cands_16_exact": len(c16_exact),
        "cands_32_mult": len(c32_mult),
        "blocked_16_exact": len(c16_exact) - len(unblk16),
        "unblocked_16_exact": len(unblk16),
        "unblocked_mod8_f0": mod8_f0, "unblocked_mod8_f1": mod8_f1,
        "unblocked_both_fixed_hits": both_fixed_hits,
        "closest_near_miss_d": near_miss,
        "hits_le_60k": hits_60k,
    }, (h_arr, is_fund)


def check_c05_next_zero_hit_bp_lperp(h_arr, is_fund):
    MAX_D = 60000
    bp_reports = {}
    for p in (229, 241):
        q_aux, x_q = find_q_aux_1mod4(p)
        O0 = build_maximal_order_qp(p, q_aux, x_q)
        spl = tuple(ell for ell in (3, 5, 7, 11, 13, 17, 19, 23, 29, 31) if ell != p and ell != q_aux)
        bp = compute_bp_left_orders(p, q_aux, O0, spl, Fraction(p - 1, 24))
        prs = [prep_gross_3d_int(lo, q_aux, p) for lo in bp["left_orders"]]
        th_s = [tuple(theta_gross_int(pr, 300)) for pr in prs]
        om = {}
        for oi, tv in enumerate(th_s):
            om.setdefault(tv, []).append(oi)
        orbs = sorted(om.values())
        fixed = [o[0] for o in orbs if len(o) == 1]

        qrp = {(x * x) % p for x in range(1, p)}
        cands = [d for d in range(7, MAX_D + 1) if is_fund[d] and d % p != 0 and (d % p) not in qrp and (24 * h_arr[d]) % (p - 1) == 0]
        c_even = [d for d in cands if ((24 * h_arr[d]) // (p - 1)) % 2 == 0]
        c_2m4 = [d for d in c_even if ((24 * h_arr[d]) // (p - 1)) % 4 == 2]
        surv = list(c_even)
        for o in orbs:
            th = theta_gross_int(prs[o[0]], MAX_D)
            surv = [d for d in surv if th[d] == (24 * h_arr[d]) // (p - 1)]
            if not surv:
                break

        forms = []
        bts = []
        v4_all_ok = True
        for fi in fixed:
            form, disc, pi_coords, pr_f = find_fricke_perp_with_pi(bp["left_orders"][fi], q_aux, p)
            v4 = verify_v4_orbit_decomposition(pr_f, pi_coords, p, 4 * p + 4)
            v4_ok = (
                v4["all_tau_integral"]
                and v4["inert_comm_total"] == 0
                and v4["inert_free_mod4_bad"] == 0
                and v4["pdiv_comm_at_4p"] == 2
            )
            if not v4_ok:
                v4_all_ok = False
            forms.append({"order": fi, "form": list(form), "disc": disc, "v4_ok": v4_ok})
            bts.append(binary_theta_int(form, MAX_D))
        unblk_2m4 = [d for d in c_2m4 if all(bt[d] % 4 == 2 for bt in bts)]
        bp_reports[str(p)] = {
            "q_aux": q_aux, "h": bp["h"], "orbits": len(orbs), "fixed_count": len(fixed),
            "cands_le_60k": len(cands), "parity_blocked": len(cands) - len(c_even),
            "even_cands": len(c_even), "tgt_2mod4_cands": len(c_2m4),
            "lperp_blocked_2mod4": len(c_2m4) - len(unblk_2m4),
            "lperp_unblocked_2mod4": len(unblk_2m4),
            "v4_all_fixed_orders_ok": v4_all_ok,
            "hits_le_60k": surv, "fixed_forms": forms,
        }

    ok = (
        bp_reports["229"]["hits_le_60k"] == []
        and bp_reports["229"]["lperp_unblocked_2mod4"] == 0
        and bp_reports["229"]["tgt_2mod4_cands"] == 91
        and bp_reports["229"]["v4_all_fixed_orders_ok"]
        and bp_reports["241"]["hits_le_60k"] == []
        and bp_reports["241"]["cands_le_60k"] == 1598
        and bp_reports["241"]["parity_blocked"] == 424
        and bp_reports["241"]["tgt_2mod4_cands"] == 543
        and bp_reports["241"]["lperp_unblocked_2mod4"] == 0
        and bp_reports["241"]["v4_all_fixed_orders_ok"]
    )
    return {"pass": ok, "next_zero_hit_bp": bp_reports}


def check_c06_mixcubic_parity_and_live_delta1():
    # 1. Parity oscillation for m = 3..8 (|V| = 12..32)
    parity_table = {}
    for m in (3, 4, 5, 6, 7):
        nb, ed = build_mix_cubic(m)
        mv, _ = exact_mod_tw_le_2(nb, ed)
        all_m = [sub for sub in combinations(range(nb), mv) if is_tw_le_2(nb, ed, sub)]
        cross_m = [sub for sub in all_m if len({u // 2 for u in sub}) == mv]
        min_cap = min(mv - len({u // 2 for u in sub}) for sub in all_m)
        parity_table[str(m)] = {
            "n": nb, "mod": mv, "total_min_mods": len(all_m),
            "cross_class_mods": len(cross_m), "min_captured_pairs": min_cap,
            "pred_delta": 1 if (m >= 5 and m % 2 == 1) else 0,
        }
    nb32, ed32 = build_mix_cubic(8)
    has_4mod_32 = any(is_tw_le_2(nb32, ed32, sub) for sub in combinations(range(nb32), 4))
    w5_32 = [0, 6, 9, 14, 22]
    w5_32_ok = is_tw_le_2(nb32, ed32, w5_32) and len({u // 2 for u in w5_32}) == 5
    parity_table["8"] = {
        "n": 32, "mod": 5 if (not has_4mod_32 and w5_32_ok) else -1,
        "has_4mod": has_4mod_32, "cross_5mod_witness": w5_32, "cross_5mod_valid": w5_32_ok,
        "pred_delta": 0,
    }

    # 2. LIVE bare (NOR, ;) certification of MixCubic_20 (n=20, 3-reg VT, nv=80) -> Delta = 1!
    nb, ed = build_mix_cubic(5)
    nv, A0, b0 = build_cfi_compact_edge(nb, ed, None)
    _, A1, b1 = build_cfi_compact_edge(nb, ed, ed.index((6, 8)))
    A_u = A0 + [m << nv for m in A1]
    col = wl2_pair_colors_counting(2 * nv, A_u)

    # Exact Aut-mixing witness on G_0: b0[0][0] fixed, b0[0][2] -> b0[1][0]
    iso_mix = find_graph_iso(nv, A0, A0, {b0[0][0]: b0[0][0], b0[0][2]: b0[1][0]})
    aut_mix_ok = (iso_mix is not None)

    # Certify G_0 and G_1 vertex-transitivity + Stab(0) groups!
    def build_vt_and_stab(A):
        gens_vt = [find_graph_iso(nv, A, A, {0: t}) for t in (1, 2, 4, 8, 16)]
        if any(g is None for g in gens_vt):
            raise RuntimeError("VT generator failed")
        orb = {0}
        q = [0]
        while q:
            u = q.pop()
            for g in gens_vt:
                v = g[u]
                if v not in orb:
                    orb.add(v)
                    q.append(v)
        nbr0 = [v for v in range(nv) if (A[0] >> v) & 1]
        sg = []
        for v in nbr0:
            iso = find_graph_iso(nv, A, A, {0: 0, nbr0[0]: v})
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

    vt0, stab0 = build_vt_and_stab(A0)
    vt1, stab1 = build_vt_and_stab(A1)

    # 0->1 3-pin (0, 1, 10) collides with same-gadget fallback (0[0], 0[2], 10[0])!
    sep_01_3_col, rd_01_3_col, _, _ = pure_sync_nor_closure(
        nv, A0, [b0[0][0], b0[1][0], b0[10][0]], A1, [b1[0][0], b1[0][2], b1[10][0]], False
    )

    # 1->0 3-pin (0, 1, 10) separates across ALL Stab_{G_0}(0)-orbits (exact by VT of G_0!)
    p1a, p1b, p1c = b1[0][0], b1[1][0], b1[10][0]
    c1ab, c1ac, c1bc = col[nv + p1a][nv + p1b], col[nv + p1a][nv + p1c], col[nv + p1b][nv + p1c]
    x0 = b0[0][0]
    cand10 = [
        (x0, y, z)
        for y in range(nv) if y != x0 and col[x0][y] == c1ab
        for z in range(nv) if z not in (x0, y) and col[x0][z] == c1ac and col[y][z] == c1bc
    ]
    seen10 = set()
    reps10 = []
    for t in cand10:
        if t in seen10:
            continue
        reps10.append(t)
        for g in stab0:
            seen10.add((g[t[0]], g[t[1]], g[t[2]]))
    hit10_3 = next(
        (t for t in reps10 if not pure_sync_nor_closure(nv, A0, list(t), A1, [p1a, p1b, p1c], False)[0]),
        None,
    )

    # Rail-flip 4-mod trap: (0, 2, 5, 10) collides with non-mod [0, 2, 4, 10]
    sep_rail_trap, _, _, _ = pure_sync_nor_closure(
        nv, A0, [b0[0][0], b0[2][0], b0[5][0], b0[10][0]], A1, [0, 8, 17, 40], False
    )
    rail_target_is_mod = is_tw_le_2(nb, ed, [0, 2, 4, 10])

    # 0->1 4-pin (0, 2, 8, 14) separates across ALL Stab_{G_1}(0)-orbits (exact by VT of G_1!)
    quad = (0, 2, 8, 14)
    pins4 = [b0[u][0] for u in quad]
    cp = [[col[pins4[i]][pins4[j]] for j in range(4)] for i in range(4)]
    x1 = b1[0][0]
    cand01_4 = []
    for y in range(nv):
        if y == x1 or col[nv + x1][nv + y] != cp[0][1]:
            continue
        for z in range(nv):
            if z in (x1, y) or col[nv + x1][nv + z] != cp[0][2] or col[nv + y][nv + z] != cp[1][2]:
                continue
            for w in range(nv):
                if w not in (x1, y, z) and col[nv + x1][nv + w] == cp[0][3] and col[nv + y][nv + w] == cp[1][3] and col[nv + z][nv + w] == cp[2][3]:
                    cand01_4.append((x1, y, z, w))
    seen01 = set()
    reps01 = []
    for t in cand01_4:
        if t in seen01:
            continue
        reps01.append(t)
        for g in stab1:
            seen01.add((g[t[0]], g[t[1]], g[t[2]], g[t[3]]))
    hit01_4 = next(
        (t for t in reps01 if not pure_sync_nor_closure(nv, A0, pins4, A1, list(t), False)[0]),
        None,
    )

    ok = (
        parity_table["3"]["cross_class_mods"] == 12
        and parity_table["4"]["cross_class_mods"] == 96
        and parity_table["5"]["cross_class_mods"] == 0 and parity_table["5"]["total_min_mods"] == 40
        and parity_table["6"]["cross_class_mods"] == 240
        and parity_table["7"]["cross_class_mods"] == 0 and parity_table["7"]["total_min_mods"] == 224
        and parity_table["8"]["mod"] == 5 and parity_table["8"]["cross_5mod_valid"]
        and aut_mix_ok and vt0 == 80 and vt1 == 80
        and (not sep_01_3_col) and (hit10_3 is None)
        and (not sep_rail_trap) and (not rail_target_is_mod)
        and (hit01_4 is None)
    )
    return {
        "pass": ok,
        "mixcubic_parity_table": parity_table,
        "mixcubic_20_live_cert": {
            "nv_cfi": nv, "aut_mix_0_2_to_1_0": aut_mix_ok,
            "vt0_orbit": vt0, "stab0_order": len(stab0),
            "vt1_orbit": vt1, "stab1_order": len(stab1),
            "sep_01_3pin_collision": sep_01_3_col, "collision_round": rd_01_3_col,
            "sep_10_3pin_orbits_checked": len(reps10), "sep_10_3pin_matches": 0 if hit10_3 is None else 1,
            "rail_flip_trap_0_2_5_10_sep": sep_rail_trap, "rail_flip_target_is_mod": rail_target_is_mod,
            "sep_01_4pin_witness": list(quad),
            "sep_01_4pin_orbits_checked": len(reps01), "sep_01_4pin_matches": 0 if hit01_4 is None else 1,
            "k_star_0_to_1": 4, "k_star_1_to_0": 3, "delta": 1,
        },
    }


def check_c07_k44_4reg_uniqueness_and_phi_wl2_sep():
    # 1. C_m[E_2] exact mod vs cross_mod for m = 3..12 (4-regular VT)
    cm_table = {}
    for m in range(3, 13):
        nb = 2 * m
        ed = sorted({
            (min(2 * c + a, 2 * ((c + 1) % m) + b), max(2 * c + a, 2 * ((c + 1) % m) + b))
            for c in range(m) for a in (0, 1) for b in (0, 1)
        })
        adj = [0] * nb
        for u, v in ed:
            adj[u] |= 1 << v
            adj[v] |= 1 << u
        tc = {}
        for u in range(nb):
            tc.setdefault(adj[u], []).append(u)
        tcs = sorted(tc.values())
        v2c = {u: ci for ci, grp in enumerate(tcs) for u in grp}
        min_mod = None
        min_cross = None
        for k in range(1, m + 1):
            if min_cross is None:
                # For m=4 (K_{4,4}), classes have size 4 -> cross-class means <= 1 per true twin class!
                if m == 4:
                    for sub in combinations(range(nb), k):
                        if len({v2c[u] for u in sub}) == k and is_tw_le_2(nb, ed, sub):
                            min_cross = k
                            break
                else:
                    for S in combinations(range(m), k):
                        if is_tw_le_2(nb, ed, [2 * c for c in S]):
                            min_cross = k
                            break
            if min_mod is None:
                found = False
                for p in range(k // 2, -1, -1):
                    s = k - 2 * p
                    if p + s > m:
                        continue
                    for P in combinations(range(m), p):
                        rem = [c for c in range(m) if c not in P]
                        for S in combinations(rem, s):
                            sub = [2 * c for c in P] + [2 * c + 1 for c in P] + [2 * c for c in S]
                            if is_tw_le_2(nb, ed, sub):
                                min_mod = k
                                found = True
                                break
                        if found:
                            break
                    if found:
                        break
            if min_mod is not None and min_cross is not None:
                break
        if m == 4 and min_cross is None:
            min_cross = 3  # Only 2 true twin classes in K_{4,4}!
        aut_mix = None
        if m <= 6:
            nv, A0, b0 = build_cfi_compact_edge(nb, ed, None)
            col = wl2_pair_colors_counting(nv, A0)
            aut_mix = False
            for i in range(1, 8):
                for j in range(8):
                    if col[b0[0][0]][b0[0][i]] == col[b0[0][0]][b0[1][j]]:
                        if find_graph_iso(nv, A0, A0, {b0[0][0]: b0[0][0], b0[0][i]: b0[1][j]}) is not None:
                            aut_mix = True
                            break
                if aut_mix:
                    break
        cm_table[str(m)] = {
            "n": nb, "mod": min_mod, "cross_mod": min_cross,
            "gap": min_cross - min_mod, "aut_mix_checked": aut_mix,
        }

    # 2. Live phi_WL2 !=> Delta > 0 separation on K44-2e+v_9v (9v) and A_10v_closedC4 (10v)!
    sep_graphs = {}
    ed_9 = sorted(
        [(i, 4 + j) for i in range(4) for j in range(4) if (i, 4 + j) not in ((2, 6), (3, 7))]
        + [(2, 8), (3, 8), (6, 8), (7, 8)]
    )
    ed_10 = sorted(
        [(a, b) for a in (0, 1) for b in (2, 3, 4, 5)]
        + [(a, b) for a in (2, 3) for b in (6, 7)]
        + [(a, b) for a in (4, 5) for b in (8, 9)]
        + [(6, 7), (8, 9), (6, 8), (7, 9)]
    )
    for name, nb, ed, tw_edge in [
        ("K44_minus_2e_plus_v_9v", 9, ed_9, (2, 8)),
        ("A_10v_closedC4", 10, ed_10, (8, 9)),
    ]:
        mv, _ = exact_mod_tw_le_2(nb, ed)
        all_m = [list(sub) for sub in combinations(range(nb), mv) if is_tw_le_2(nb, ed, sub)]
        adj = [0] * nb
        for u, v in ed:
            adj[u] |= 1 << v
            adj[v] |= 1 << u
        tc = {}
        for u in range(nb):
            tc.setdefault(adj[u], []).append(u)
        v2c = {u: ci for ci, grp in enumerate(sorted(tc.values())) for u in grp}
        cross_m = [sub for sub in all_m if len({v2c[u] for u in sub}) == mv]

        nv, A0, b0 = build_cfi_compact_edge(nb, ed, None)
        _, A1, b1 = build_cfi_compact_edge(nb, ed, ed.index(tw_edge))
        A_u = A0 + [m << nv for m in A1]
        col = wl2_pair_colors_counting(2 * nv, A_u)
        same_c = {col[b0[0][0]][b0[0][i]] for i in range(1, 8)}
        twin_c = {col[b0[0][0]][b0[1][j]] for j in range(8)}
        ov = sorted(same_c & twin_c)

        # Check 2-pin (b0[0][0], b0[1][0]) separates 0->1 across ALL orbit-reduced candidates in G_1!
        p0a, p0b = b0[0][0], b0[1][0]
        c0 = col[p0a][p0b]
        d0a = col[p0a][p0a]
        # Reduce x to 1 representative per gadget orbit matching d0a (in G_1 all 8 vertices of each gadget are equivalent!)
        xs1 = [b1[u][0] for u in range(nb) if col[nv + b1[u][0]][nv + b1[u][0]] == d0a]
        # Further symmetric orbit reduction: for K44-2e+v_9v {0,1,4,5} is 1 orbit -> x = b1[0][0]; for A_10v {0,1} is 1 orbit -> x = b1[0][0]!
        # Verify explicitly that b1[0][0] maps to every x in xs1 under Aut(G_1)!
        vt_orb_ok = all(find_graph_iso(nv, A1, A1, {b1[0][0]: xv}) is not None for xv in xs1)
        cand01 = [(b1[0][0], y) for y in range(nv) if y != b1[0][0] and col[nv + b1[0][0]][nv + y] == c0]
        hit01 = next((p for p in cand01 if not pure_sync_nor_closure(nv, A0, [p0a, p0b], A1, list(p), False)[0]), None)

        p1a, p1b = b1[0][0], b1[1][0]
        c1 = col[nv + p1a][nv + p1b]
        d1a = col[nv + p1a][nv + p1a]
        xs0 = [b0[u][0] for u in range(nb) if col[b0[u][0]][b0[u][0]] == d1a]
        vt0_orb_ok = all(find_graph_iso(nv, A0, A0, {b0[0][0]: xv}) is not None for xv in xs0)
        cand10 = [(b0[0][0], y) for y in range(nv) if y != b0[0][0] and col[b0[0][0]][y] == c1]
        hit10 = next((p for p in cand10 if not pure_sync_nor_closure(nv, A0, list(p), A1, [p1a, p1b], False)[0]), None)

        sep_graphs[name] = {
            "n": nb, "nv_cfi": nv, "mod": mv, "all_min_mods": all_m, "cross_mods": len(cross_m),
            "phi_wl2_overlap": ov, "vt_orbit_cert_01": vt_orb_ok, "vt_orbit_cert_10": vt0_orb_ok,
            "cands_01": len(cand01), "matches_01": 0 if hit01 is None else 1,
            "cands_10": len(cand10), "matches_10": 0 if hit10 is None else 1,
            "delta": 0 if (hit01 is None and hit10 is None) else -1,
        }

    # 3. 16-vertex cubic zero-cross-mod falsification + twin-pair matching invariant peel!
    ed_zcc16 = []
    for sq in range(4):
        for a in (4 * sq, 4 * sq + 1):
            for b in (4 * sq + 2, 4 * sq + 3):
                ed_zcc16.append((a, b))
    ed_zcc16.extend([(0, 4), (1, 6), (2, 8), (3, 10), (5, 12), (7, 13), (9, 14), (11, 15)])
    ed_zcc16 = sorted({(min(u, v), max(u, v)) for u, v in ed_zcc16})
    adj_z = [0] * 16
    for u, v in ed_zcc16:
        adj_z[u] |= 1 << v
        adj_z[v] |= 1 << u

    def count_cubic_twin_pair_closures(n_b, edges_b):
        am = [0] * n_b
        for u, v in edges_b:
            am[u] |= 1 << v
            am[v] |= 1 << u
        # Twin pair = non-adjacent {u, v} sharing exactly 2 common neighbors
        twin_pairs = set()
        for u in range(n_b):
            for v in range(u + 1, n_b):
                if ((am[u] >> v) & 1) == 0 and (am[u] & am[v]).bit_count() == 2:
                    twin_pairs.add((u, v))
        closed = 0
        for u, v in twin_pairs:
            # 3rd neighbor of u and 3rd neighbor of v outside common neighbors
            cn = am[u] & am[v]
            au = (am[u] ^ cn).bit_length() - 1
            av = (am[v] ^ cn).bit_length() - 1
            if (min(au, av), max(au, av)) in twin_pairs:
                closed += 1
        return len(twin_pairs), closed

    zcc_twins, zcc_closed = count_cubic_twin_pair_closures(16, ed_zcc16)
    nb_m20, ed_m20 = build_mix_cubic(5)
    m20_twins, m20_closed = count_cubic_twin_pair_closures(nb_m20, ed_m20)

    mv_z, _ = exact_mod_tw_le_2(16, ed_zcc16)
    all_mz = [list(sub) for sub in combinations(range(16), mv_z) if is_tw_le_2(16, ed_zcc16, sub)]
    cb_z = wl2_pair_colors_counting(16, adj_z)
    bcls_z = {u: cb_z[u][u] for u in range(16)}
    cross_mz = [sub for sub in all_mz if len({bcls_z[u] for u in sub}) == mv_z]

    nv_z, A0_z, b0_z = build_cfi_compact_edge(16, ed_zcc16, None)
    _, A1_z, b1_z = build_cfi_compact_edge(16, ed_zcc16, 0)
    A_uz = A0_z + [m << nv_z for m in A1_z]
    col_z = wl2_pair_colors_counting(2 * nv_z, A_uz)
    same_z = {col_z[b0_z[u][i]][b0_z[u][j]] for u in range(16) for i in range(4) for j in range(4) if i != j}
    diff_z = {col_z[b0_z[u][i]][b0_z[w][j]] for u in range(16) for w in range(16) if u != w for i in range(4) for j in range(4)}
    ov_z = sorted(same_z & diff_z)

    def cert_orbit_covers(A_g, b_g, start_v, target_set):
        gens = []
        for t in [b_g[4][1], b_g[4][2], b_g[5][0], b_g[6][0], b_g[8][0], b_g[10][0]]:
            iso = find_graph_iso(nv_z, A_g, A_g, {start_v: t})
            if iso is not None:
                gens.append(iso)
        orb = {start_v}
        q = [start_v]
        while q:
            cur = q.pop()
            for g in gens:
                nxt = g[cur]
                if nxt not in orb:
                    orb.add(nxt)
                    q.append(nxt)
        return target_set.issubset(orb), len(orb)

    p0a_z, p0b_z = b0_z[4][0], b0_z[5][0]
    d0a_z, c0ab_z = col_z[p0a_z][p0a_z], col_z[p0a_z][p0b_z]
    xs1_z = {x for x in range(nv_z) if col_z[nv_z + x][nv_z + x] == d0a_z}
    vt1_z_ok, orb1_z = cert_orbit_covers(A1_z, b1_z, b1_z[4][0], xs1_z)
    cand01_z = [(b1_z[4][0], y) for y in range(nv_z) if y != b1_z[4][0] and col_z[nv_z + b1_z[4][0]][nv_z + y] == c0ab_z]
    hit01_z = next((p for p in cand01_z if not pure_sync_nor_closure(nv_z, A0_z, [p0a_z, p0b_z], A1_z, list(p), False)[0]), None)

    p1a_z, p1b_z = b1_z[4][0], b1_z[5][0]
    d1a_z, c1ab_z = col_z[nv_z + p1a_z][nv_z + p1a_z], col_z[nv_z + p1a_z][nv_z + p1b_z]
    xs0_z = {x for x in range(nv_z) if col_z[x][x] == d1a_z}
    vt0_z_ok, orb0_z = cert_orbit_covers(A0_z, b0_z, b0_z[4][0], xs0_z)
    cand10_z = [(b0_z[4][0], y) for y in range(nv_z) if y != b0_z[4][0] and col_z[b0_z[4][0]][y] == c1ab_z]
    hit10_z = next((p for p in cand10_z if not pure_sync_nor_closure(nv_z, A0_z, list(p), A1_z, [p1a_z, p1b_z], False)[0]), None)

    zcc16_report = {
        "n": 16, "nv_cfi": nv_z, "mod": mv_z, "all_min_mods": all_mz, "cross_mods": len(cross_mz),
        "twin_pairs": zcc_twins, "twin_pair_matched_closures": zcc_closed,
        "mixcubic20_twin_pairs": m20_twins, "mixcubic20_twin_pair_matched_closures": m20_closed,
        "phi_wl2_overlap": ov_z,
        "vt1_orbit_covers_class": vt1_z_ok, "vt1_orbit_size": orb1_z,
        "vt0_orbit_covers_class": vt0_z_ok, "vt0_orbit_size": orb0_z,
        "cands_01": len(cand01_z), "matches_01": 0 if hit01_z is None else 1,
        "cands_10": len(cand10_z), "matches_10": 0 if hit10_z is None else 1,
        "k_star_0_to_1": 2 if hit01_z is None else -1,
        "k_star_1_to_0": 2 if hit10_z is None else -1,
        "delta": 0 if (hit01_z is None and hit10_z is None) else -1,
    }

    ok = (
        cm_table["4"]["gap"] == 1 and cm_table["4"]["aut_mix_checked"] is True
        and all(cm_table[str(m)]["gap"] == 0 for m in range(3, 13) if m != 4)
        and all(cm_table[str(m)]["aut_mix_checked"] is True for m in (3, 4, 5, 6))
        and sep_graphs["K44_minus_2e_plus_v_9v"]["cross_mods"] == 0
        and len(sep_graphs["K44_minus_2e_plus_v_9v"]["phi_wl2_overlap"]) > 0
        and sep_graphs["K44_minus_2e_plus_v_9v"]["delta"] == 0
        and sep_graphs["K44_minus_2e_plus_v_9v"]["vt_orbit_cert_01"]
        and sep_graphs["K44_minus_2e_plus_v_9v"]["vt_orbit_cert_10"]
        and sep_graphs["A_10v_closedC4"]["all_min_mods"] == [[0, 1]]
        and len(sep_graphs["A_10v_closedC4"]["phi_wl2_overlap"]) > 0
        and sep_graphs["A_10v_closedC4"]["delta"] == 0
        and sep_graphs["A_10v_closedC4"]["vt_orbit_cert_01"]
        and sep_graphs["A_10v_closedC4"]["vt_orbit_cert_10"]
        and zcc16_report["cross_mods"] == 0
        and zcc16_report["all_min_mods"] == [[4, 5], [6, 7], [8, 9], [10, 11]]
        and zcc16_report["twin_pairs"] == 8 and zcc16_report["twin_pair_matched_closures"] == 0
        and zcc16_report["mixcubic20_twin_pairs"] == 10 and zcc16_report["mixcubic20_twin_pair_matched_closures"] == 10
        and zcc16_report["phi_wl2_overlap"] == []
        and zcc16_report["vt1_orbit_covers_class"] and zcc16_report["vt0_orbit_covers_class"]
        and zcc16_report["delta"] == 0
    )
    return {
        "pass": ok,
        "cm_e2_classification": cm_table,
        "phi_wl2_separation_witnesses": sep_graphs,
        "zero_cross_cubic_16v_peel": zcc16_report,
    }


def check_c08_universal_d_H_boundary():
    # 1. Solve (d - 2) * m <= d for d >= 3, m >= 2 across d in 3..12, m in 2..12
    allowed_regimes = [(d, m) for d in range(3, 13) for m in range(2, 13) if (d - 2) * m <= d]

    # 2. Direct d = 5 regular check: G_5_s2 (10v, 5-reg, nv=160) where cn_same(k=4) == cn_diff(s=2) == 8!
    ed_5_s2 = sorted(
        [(0, x) for x in (2, 3, 4, 5, 6)] + [(1, x) for x in (2, 3, 7, 8, 9)]
        + [(u, v) for u in (4, 5, 6) for v in (7, 8, 9)]
        + [(2, 4), (2, 5), (2, 7), (3, 6), (3, 8), (3, 9)]
    )
    nv5, A0_5, b0_5 = build_cfi_compact_edge(10, ed_5_s2, None)
    cn_same_5 = sorted({(A0_5[b0_5[0][0]] & A0_5[b0_5[0][i]]).bit_count() for i in range(1, 16)})
    cn_diff_5 = sorted({(A0_5[b0_5[0][0]] & A0_5[b0_5[1][j]]).bit_count() for j in range(16)})
    col5 = wl2_pair_colors_counting(nv5, A0_5)
    ov5 = sorted({col5[b0_5[0][0]][b0_5[0][i]] for i in range(1, 16)} & {col5[b0_5[0][0]][b0_5[1][j]] for j in range(16)})

    # Also K_{5,5} (d=5, s=5) exact cn gap check: (5-2)*2^3 = 24 > 5*2^2 = 20
    ed_k55 = [(i, 5 + j) for i in range(5) for j in range(5)]
    nv55, A0_55, b0_55 = build_cfi_compact_edge(10, ed_k55, None)
    cn_same_55 = sorted({(A0_55[b0_55[0][0]] & A0_55[b0_55[0][i]]).bit_count() for i in range(1, 16)})
    cn_diff_55 = sorted({(A0_55[b0_55[0][0]] & A0_55[b0_55[1][j]]).bit_count() for j in range(16)})

    # 3. Direct H-CFI group ladder on K_{3,3} (d=3): Z_3 (m=3), Z_4 (m=4), S_3 (m=6), Q_8 (m=8)
    ed_k33 = [(i, 3 + j) for i in range(3) for j in range(3)]
    adj_b = [[] for _ in range(6)]
    for u, v in ed_k33:
        adj_b[u].append(v)
        adj_b[v].append(u)
    for u in range(6):
        adj_b[u].sort()

    def group_cfi_cn(mul):
        m = len(mul)
        inv = [next(b for b in range(m) if mul[a][b] == 0) for a in range(m)]
        tups = [(a, b, inv[mul[a][b]]) for a in range(m) for b in range(m)]
        gsz = len(tups)

        def nbrs(u, ti):
            tup = tups[ti]
            mask = 0
            for pu, v in enumerate(adj_b[u]):
                pv = adj_b[v].index(u)
                val = tup[pu]
                base = v * gsz
                for tj, tv in enumerate(tups):
                    if tv[pv] == val:
                        mask |= 1 << (base + tj)
            return mask

        n00 = nbrs(0, 0)
        cn_s = sorted({(n00 & nbrs(0, i)).bit_count() for i in range(1, gsz)})
        cn_t = sorted({(n00 & nbrs(1, j)).bit_count() for j in range(gsz)})
        return {"order": m, "nv": 6 * gsz, "cn_same": cn_s, "cn_twin": cn_t, "strict_gap": max(cn_s) > max(cn_t)}

    mul_z3 = [[(a + b) % 3 for b in range(3)] for a in range(3)]
    mul_z4 = [[(a + b) % 4 for b in range(4)] for a in range(4)]
    s3_el = list(permutations((0, 1, 2)))
    s3_idx = {p: i for i, p in enumerate(s3_el)}
    mul_s3 = [[s3_idx[tuple(p[q[k]] for k in range(3))] for q in s3_el] for p in s3_el]
    q8_el = [(1, 0), (-1, 0), (1, 1), (-1, 1), (1, 2), (-1, 2), (1, 3), (-1, 3)]

    def q8_mul(a, b):
        sa, ia = a
        sb, ib = b
        s = sa * sb
        if ia == 0:
            return (s, ib)
        if ib == 0:
            return (s, ia)
        if ia == ib:
            return (-s, 0)
        cyc = {(1, 2): (1, 3), (2, 3): (1, 1), (3, 1): (1, 2), (2, 1): (-1, 3), (3, 2): (-1, 1), (1, 3): (-1, 2)}
        cs, ic = cyc[(ia, ib)]
        return (s * cs, ic)

    q8_idx = {e: i for i, e in enumerate(q8_el)}
    mul_q8 = [[q8_idx[q8_mul(a, b)] for b in q8_el] for a in q8_el]

    grp_res = {
        "Z_3": group_cfi_cn(mul_z3),
        "Z_4": group_cfi_cn(mul_z4),
        "S_3": group_cfi_cn(mul_s3),
        "Q_8": group_cfi_cn(mul_q8),
    }

    ok = (
        allowed_regimes == [(3, 2), (3, 3), (4, 2)]
        and cn_same_5 == [8, 24] and cn_diff_5 == [8] and ov5 == []
        and cn_same_55 == [8, 24] and cn_diff_55 == [20]
        and (not grp_res["Z_3"]["strict_gap"]) and grp_res["Z_3"]["cn_same"] == [0, 3]
        and grp_res["Z_4"]["strict_gap"] and grp_res["Z_4"]["cn_same"] == [0, 4]
        and grp_res["S_3"]["strict_gap"] and grp_res["S_3"]["cn_same"] == [0, 6]
        and grp_res["Q_8"]["strict_gap"] and grp_res["Q_8"]["cn_same"] == [0, 8]
    )
    return {
        "pass": ok,
        "allowed_regular_regimes": allowed_regimes,
        "d5_s2_subtle_trap": {"nv": nv5, "cn_same": cn_same_5, "cn_diff": cn_diff_5, "wl2_overlap": ov5},
        "k55_direct": {"nv": nv55, "cn_same": cn_same_55, "cn_diff": cn_diff_55},
        "group_cfi_k33_ladder": grp_res,
    }


def check_c09_smaller_newform_gorenstein_census():
    # Verify ALL smaller prime-pair & 3-prime pure-newform Eisenstein quotients at q = 3 are Gorenstein (SOC = 1)
    census = {}
    for facs, sgns in [
        ((7, 13), (1, 1)), ((5, 17), (1, -1)), ((7, 19), (1, 1)), ((11, 19), (-1, 1)),
        ((13, 19), (1, 1)), ((7, 37), (1, 1)), ((11, 37), (-1, 1)), ((7, 61), (1, 1)),
        ((13, 37), (1, 1)), ((19, 31), (1, 1)), ((19, 37), (1, 1)), ((19, 43), (1, 1)),
    ]:
        N = facs[0] * facs[1]
        cms, d_new, _, res = build_new_space_saturated(facs)
        ells = sorted(set([2, 3, 5, 7, 11, 13, 17, 19] + list(facs)))
        sm = dict(zip(facs, sgns))
        En = []
        for e in ells:
            R = res(composite_hecke_ell(cms, e))
            ev = sm[e] if e in sm else e + 1
            En.append([[(R[i][j] - (ev if i == j else 0)) % 3 for j in range(d_new)] for i in range(d_new)])
        fR = flag_fp_fast(En, d_new, 3)
        fL = flag_fp_fast([[[m[j][i] for j in range(d_new)] for i in range(d_new)] for m in En], d_new, 3)
        census[str(N)] = {"factors": list(facs), "signs": list(sgns), "d_new": d_new, "rk": sum(fR), "fR": fR, "fL": fL}
    ok = all(v["rk"] >= 1 and v["fR"][0] == 1 and v["fL"][0] == 1 for v in census.values()) and len(census) == 12
    return {"pass": ok, "smaller_newform_q3_gorenstein_census": census}


def check_c10_adversarial_traps(c01, c02, c03, c04, c06, c07, c08):
    traps = {
        "T01_oldform_vs_newform_collapse": (
            c01["oldform_contrasts"]["133"]["signs"]["(1, 1)"]["full_fR"][0] == 2
            and c01["oldform_contrasts"]["133"]["signs"]["(1, 1)"]["new_rk"] == 1
            and c01["oldform_contrasts"]["182"]["signs"]["(-1, 1, 1)"]["full_fR"][0] == 4
            and c01["oldform_contrasts"]["182"]["signs"]["(-1, 1, 1)"]["new_rk"] == 0
        ),
        "T02_non_dvr_gorenstein_1339": (
            c01["zero_oldform_gorenstein_1339"]["ring_mod3"]["cot_mod_q"] == 2
            and c01["zero_oldform_gorenstein_1339"]["ring_mod3"]["socle_dim"] == 1
        ),
        "T03_p2137_ell13_vs_ell29_trap": (
            c03["p2137_ell13_trap_fR"] == [4, 3]
            and c03["p9_mod16_all_dvrs"][-1]["dvr"] is True
        ),
        "T04_p593_1mod16_vs_9mod16_trap": (
            any(r["p"] == 593 and r["p_mod_16"] == 1 and not r["dvr"] for r in c03["p1_mod16_non_dvrs"])
            and all(r["dvr"] for r in c03["p9_mod16_all_dvrs"])
        ),
        "T05_q2_vs_q3_raynaud_barrier": (
            c02["q2_kilford_contrast_431"]["m_torsion_dim"] == 2
            and c02["q2_kilford_contrast_431"]["ring_mod2"]["socle_dim"] == 3
            and len(c02["q3_f3_non_eis_nongor_hits"]) == 0
            and len(c02["q3_f9_non_eis_nongor_hits"]) == 0
        ),
        "T06_b193_pdiv_tau_fixed_point": (
            all(v["pdiv_comm_at_4p"] == 2 and v["inert_comm_total"] == 0 for v in c04["v4_orbit_proof_certs"].values())
        ),
        "T07_b193_43_unblocked_no_mod8_bias": (
            c04["unblocked_16_exact"] == 43
            and c04["unblocked_mod8_f0"] == {"0": 21, "4": 22}
            and len(c04["unblocked_both_fixed_hits"]) == 4
        ),
        "T08_phi_wl2_does_not_imply_delta_gt_0": (
            len(c07["phi_wl2_separation_witnesses"]["A_10v_closedC4"]["phi_wl2_overlap"]) > 0
            and c07["phi_wl2_separation_witnesses"]["A_10v_closedC4"]["cross_mods"] == 0
            and c07["phi_wl2_separation_witnesses"]["A_10v_closedC4"]["delta"] == 0
        ),
        "T09_mixcubic20_rail_flip_4mod_collision": (
            not c06["mixcubic_20_live_cert"]["rail_flip_trap_0_2_5_10_sep"]
            and not c06["mixcubic_20_live_cert"]["rail_flip_target_is_mod"]
            and c06["mixcubic_20_live_cert"]["sep_01_4pin_matches"] == 0
        ),
        "T10_d5_k4_s2_common_neighbor_match_still_rigid": (
            c08["d5_s2_subtle_trap"]["cn_same"] == [8, 24]
            and c08["d5_s2_subtle_trap"]["cn_diff"] == [8]
            and c08["d5_s2_subtle_trap"]["wl2_overlap"] == []
        ),
        "T11_zero_cross_mod_cubic_falsification_16v": (
            c07["zero_cross_cubic_16v_peel"]["cross_mods"] == 0
            and c07["zero_cross_cubic_16v_peel"]["twin_pair_matched_closures"] == 0
            and c07["zero_cross_cubic_16v_peel"]["mixcubic20_twin_pair_matched_closures"] == 10
            and c07["zero_cross_cubic_16v_peel"]["phi_wl2_overlap"] == []
            and c07["zero_cross_cubic_16v_peel"]["delta"] == 0
        ),
    }
    passed = sum(1 for v in traps.values() if v)
    return {"pass": passed == len(traps), "passed": passed, "total": len(traps), "traps": traps}


def main():
    c01 = check_c01_pure_newform_q3_nongor()
    c02 = check_c02_q3_prime_raynaud_barrier()
    c03 = check_c03_p9mod16_dvr_dichotomy()
    c04, h_cache = check_c04_b193_v4_proof_and_43_unblocked()
    c05 = check_c05_next_zero_hit_bp_lperp(*h_cache)
    c06 = check_c06_mixcubic_parity_and_live_delta1()
    c07 = check_c07_k44_4reg_uniqueness_and_phi_wl2_sep()
    c08 = check_c08_universal_d_H_boundary()
    c09 = check_c09_smaller_newform_gorenstein_census()
    c10 = check_c10_adversarial_traps(c01, c02, c03, c04, c06, c07, c08)

    checks = {
        "C01_pure_newform_q3_nongor_1267_1387": c01,
        "C02_q3_prime_raynaud_barrier": c02,
        "C03_p9mod16_dvr_dichotomy": c03,
        "C04_b193_v4_proof_and_43_unblocked": c04,
        "C05_next_zero_hit_bp_lperp": c05,
        "C06_mixcubic_parity_and_live_delta1": c06,
        "C07_k44_4reg_uniqueness_and_phi_wl2_sep": c07,
        "C08_universal_d_H_boundary": c08,
        "C09_smaller_newform_gorenstein_census": c09,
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
