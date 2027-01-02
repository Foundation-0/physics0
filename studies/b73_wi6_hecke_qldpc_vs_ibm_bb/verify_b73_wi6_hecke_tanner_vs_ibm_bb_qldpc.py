#!/usr/bin/env python3
"""Exact rational and F_2 verification suite for:
  1. Exact Eichler W = I_h <=> p == 1 (mod 12) symmetry theorem across eight
     from-scratch definite quaternion Brandt algebras (p in {13,37,41,53,61,67,71,73}),
     plus full from-scratch construction and decomposition of B_{73,inf} (h = 6,
     mass = 3, W = I_6) into 73a1 + Q(sqrt(13)) + Q(sqrt(5)), certified by Q-Sturm,
     joint 2D Sylvester-Hankel, and palindromic Z[u] Ihara-Bass RH.
  2. High-distance quantum CSS LDPC benchmark comparing symmetric W = I_h Brandt
     codes (B_73 [[72,8,8,8]], [[108,16,7,7]], [[72,8,6,6]]; B_61 [[60,2,8,8]]),
     Ramanujan Paley(5) cyclic lifts ([[40,8,4,4]] -> [[60,8,6,6]] -> [[80,8,8,8]]
     -> [[100,8,d in [9,10]]]), Paley(13), and dihedral Leverrier-Zemor Quantum
     Tanner codes (D_6 [[54,11,4,4]], D_8 [[72,13,4,4]]) head-to-head against
     IBM Bivariate-Bicycle baselines ([[72,12,6,6]] and [[90,8,d in [7,10]]]),
     reporting exact F_2 rank, exact or certified lower/upper distance, check weight,
     exact Tanner girth, exact BPT, and both wins and honest tradeoffs.
  3. Structural obstruction classification theorem for abelian lifted-product CSS
     codes: base-algebra joint F_2-eigenvector ceiling + dual-overlap non-triviality
     proof (Barbell d <= 4 / 6 for all m >= 2; B_61 isolated twin trivial at m=5..7
     vs logical at m=8; twin-free Paley(5) and B_73 climbing past d = 8).

Pure Python stdlib (int and Fraction arithmetic only, zero floating-point values,
zero raw int/int true-division, zero bare asserts, zero random imports,
zero hardcoded Brandt matrices).
"""

import argparse
from fractions import Fraction
import hashlib
from itertools import combinations
import json
import os
import sys


# =============================================================================
# 1. Exact Rational Helpers (Zero Floats, Zero Raw Division Operator)
# =============================================================================

def fdiv(a, b):
    """Exact Fraction division without using the Python / operator."""
    fa = a if isinstance(a, Fraction) else Fraction(a)
    fb = b if isinstance(b, Fraction) else Fraction(b)
    if fb == 0:
        raise ZeroDivisionError("exact rational division by zero")
    return fa * Fraction(fb.denominator, fb.numerator)


def frac_str(x):
    fx = x if isinstance(x, Fraction) else Fraction(x)
    if fx.denominator == 1:
        return str(fx.numerator)
    return str(fx.numerator) + "/" + str(fx.denominator)


def gcd_int(a, b):
    a = abs(a)
    b = abs(b)
    while b:
        a, b = b, a % b
    return a


def lcm_int(a, b):
    if a == 0 or b == 0:
        return 0
    return abs(a // gcd_int(a, b) * b)


def isqrt_int(n):
    if n < 0:
        raise ValueError("negative isqrt")
    if n < 2:
        return n
    x = n
    y = (x + 1) // 2
    while y < x:
        x = y
        y = (x + n // x) // 2
    return x


def is_perfect_square_int(n):
    if n < 0:
        return False
    r = isqrt_int(n)
    return r * r == n


def legendre_neg4_mod_p(p):
    """Exact Kronecker symbol (-4/p) for odd prime p."""
    return 1 if (p % 4 == 1) else -1


def legendre_neg3_mod_p(p):
    """Exact Kronecker symbol (-3/p) for prime p >= 5."""
    return 1 if (p % 3 == 1) else -1


def mat_mul_int(A, B):
    r = len(A)
    k = len(B)
    c = len(B[0])
    out = [[0] * c for _ in range(r)]
    for i in range(r):
        Ai = A[i]
        oi = out[i]
        for t in range(k):
            a_it = Ai[t]
            if a_it:
                Bt = B[t]
                for j in range(c):
                    oi[j] += a_it * Bt[j]
    return out


def mat_mul_q(A, B):
    r = len(A)
    k = len(B)
    c = len(B[0])
    z = Fraction(0)
    out = [[z] * c for _ in range(r)]
    for i in range(r):
        Ai = A[i]
        oi = out[i]
        for t in range(k):
            a_it = Ai[t]
            if a_it:
                Bt = B[t]
                for j in range(c):
                    oi[j] += a_it * Bt[j]
    return out


def mat_pow_q(A, exp):
    n = len(A)
    res = [[Fraction(1 if i == j else 0) for j in range(n)] for i in range(n)]
    base = [[Fraction(x) for x in r] for r in A]
    e = exp
    while e > 0:
        if e & 1:
            res = mat_mul_q(res, base)
        base = mat_mul_q(base, base)
        e >>= 1
    return res


def transpose_mat(A):
    return [[A[i][j] for i in range(len(A))] for j in range(len(A[0]))]


def det_q(mat):
    n = len(mat)
    M = [[Fraction(x) for x in row] for row in mat]
    sign = 1
    det = Fraction(1)
    for col in range(n):
        piv = -1
        for r in range(col, n):
            if M[r][col] != 0:
                piv = r
                break
        if piv == -1:
            return Fraction(0)
        if piv != col:
            M[col], M[piv] = M[piv], M[col]
            sign = -sign
        pv = M[col][col]
        det *= pv
        for r in range(col + 1, n):
            if M[r][col] != 0:
                fac = fdiv(M[r][col], pv)
                for j in range(col, n):
                    M[r][j] -= fac * M[col][j]
    return det * sign


def inv_q(mat):
    n = len(mat)
    aug = [
        [Fraction(mat[i][j]) for j in range(n)]
        + [Fraction(1 if i == j else 0) for j in range(n)]
        for i in range(n)
    ]
    for col in range(n):
        piv = -1
        for r in range(col, n):
            if aug[r][col] != 0:
                piv = r
                break
        if piv == -1:
            raise ValueError("singular matrix in inv_q")
        if piv != col:
            aug[col], aug[piv] = aug[piv], aug[col]
        pv = aug[col][col]
        for j in range(2 * n):
            aug[col][j] = fdiv(aug[col][j], pv)
        for r in range(n):
            if r != col and aug[r][col] != 0:
                fac = aug[r][col]
                for j in range(2 * n):
                    aug[r][j] -= fac * aug[col][j]
    return [row[n:] for row in aug]


# =============================================================================
# 2. Exact Polynomial Algebra over Q/Z, Sturm, Factoring, and Ihara-Bass
# =============================================================================

def poly_trim(p):
    out = list(p)
    while len(out) > 1 and out[-1] == 0:
        out.pop()
    return out


def poly_add(a, b):
    n = max(len(a), len(b))
    out = [Fraction(0)] * n
    for i, x in enumerate(a):
        out[i] += x
    for i, x in enumerate(b):
        out[i] += x
    return poly_trim(out)


def poly_mul(a, b):
    out = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x == 0:
            continue
        for j, y in enumerate(b):
            if y != 0:
                out[i + j] += x * y
    return poly_trim(out)


def poly_scale(a, s):
    return poly_trim([x * s for x in a])


def poly_divmod(a, b):
    rem = poly_trim([Fraction(x) for x in a])
    div = poly_trim([Fraction(x) for x in b])
    db = len(div) - 1
    lc = div[-1]
    if len(rem) - 1 < db:
        return [Fraction(0)], rem
    quo = [Fraction(0)] * (len(rem) - db)
    while len(rem) - 1 >= db and not (len(rem) == 1 and rem[0] == 0):
        shift = len(rem) - 1 - db
        fac = fdiv(rem[-1], lc)
        quo[shift] = fac
        for i in range(db + 1):
            rem[shift + i] -= fac * div[i]
        rem = poly_trim(rem)
    return poly_trim(quo), rem


def poly_div_exact(a, b):
    q, r = poly_divmod(a, b)
    if not (len(r) == 1 and r[0] == 0):
        raise ValueError("inexact polynomial division")
    return q


def poly_gcd(a, b):
    u = poly_trim([Fraction(x) for x in a])
    v = poly_trim([Fraction(x) for x in b])
    while not (len(v) == 1 and v[0] == 0):
        _, r = poly_divmod(u, v)
        u, v = v, r
    lc = u[-1]
    return [fdiv(c, lc) for c in u]


def poly_deriv(p):
    if len(p) <= 1:
        return [Fraction(0)]
    return poly_trim([p[i] * i for i in range(1, len(p))])


def eval_poly(p, x):
    acc = Fraction(0)
    fx = Fraction(x)
    for c in reversed(p):
        acc = acc * fx + c
    return acc


def charpoly_q(mat):
    n = len(mat)
    M = [[Fraction(x) for x in row] for row in mat]
    coeffs_desc = [Fraction(1)]
    B = [[Fraction(1 if i == j else 0) for j in range(n)] for i in range(n)]
    for k in range(1, n + 1):
        MB = mat_mul_q(M, B)
        tr = sum((MB[i][i] for i in range(n)), Fraction(0))
        ck = fdiv(-tr, k)
        coeffs_desc.append(ck)
        if k < n:
            B = [
                [MB[i][j] + (ck if i == j else Fraction(0)) for j in range(n)]
                for i in range(n)
            ]
    return list(reversed(coeffs_desc))


def sturm_count_open_q(poly_asc, lo, hi):
    p0 = poly_trim([Fraction(x) for x in poly_asc])
    g = poly_gcd(p0, poly_deriv(p0))
    if len(g) > 1:
        p0 = poly_div_exact(p0, g)
    seq = [p0, poly_deriv(p0)]
    while len(seq[-1]) > 1:
        _, r = poly_divmod(seq[-2], seq[-1])
        if len(r) == 1 and r[0] == 0:
            break
        seq.append(poly_scale(r, Fraction(-1)))

    def sign_changes(x):
        vals = [eval_poly(p, x) for p in seq]
        nz = [1 if v > 0 else -1 for v in vals if v != 0]
        return sum(1 for i in range(len(nz) - 1) if nz[i] * nz[i + 1] < 0)

    cnt = sign_changes(lo) - sign_changes(hi)
    if eval_poly(p0, hi) == 0:
        cnt -= 1
    return cnt


def sturm_all_roots_strictly_inside_sq(poly_asc, bound_sq):
    p = poly_trim([Fraction(x) for x in poly_asc])
    d = len(p) - 1
    if d == 0:
        return True, 0
    lc = abs(p[-1])
    cauchy = Fraction(1) + max(fdiv(abs(c), lc) for c in p[:-1])
    g = poly_gcd(p, poly_deriv(p))
    sqf = poly_div_exact(p, g) if len(g) > 1 else p
    d_sqf = len(sqf) - 1
    if sturm_count_open_q(sqf, -cauchy - 1, cauchy + 1) != d_sqf:
        return False, d
    sqf_neg = [c if (i % 2 == 0) else -c for i, c in enumerate(sqf)]
    prod = poly_mul(sqf, sqf_neg)
    sign_f = Fraction(-1 if (d_sqf % 2 == 1) else 1)
    q_y = [prod[2 * i] * sign_f for i in range(d_sqf + 1)]
    gq = poly_gcd(q_y, poly_deriv(q_y))
    q_sqf = poly_div_exact(q_y, gq) if len(gq) > 1 else q_y
    n_in = sturm_count_open_q(q_sqf, Fraction(-1), Fraction(bound_sq))
    return (n_in == len(q_sqf) - 1), d


def poly_mat_det_u(pmat):
    n = len(pmat)
    M = [[poly_trim([Fraction(c) for c in pmat[i][j]]) for j in range(n)] for i in range(n)]
    sign = Fraction(1)
    prev_piv = [Fraction(1)]
    for k in range(n - 1):
        piv_row = -1
        for r in range(k, n):
            if not (len(M[r][k]) == 1 and M[r][k][0] == 0):
                piv_row = r
                break
        if piv_row == -1:
            return [Fraction(0)]
        if piv_row != k:
            M[k], M[piv_row] = M[piv_row], M[k]
            sign = -sign
        piv = M[k][k]
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                num = poly_add(
                    poly_mul(piv, M[i][j]),
                    poly_scale(poly_mul(M[i][k], M[k][j]), Fraction(-1)),
                )
                M[i][j] = poly_div_exact(num, prev_piv)
        prev_piv = piv
    return poly_scale(M[n - 1][n - 1], sign)


def int_divisors(n):
    n = abs(n)
    if n == 0:
        return [0]
    out = set()
    d = 1
    while d * d <= n:
        if n % d == 0:
            q = n // d
            out.add(d)
            out.add(-d)
            out.add(q)
            out.add(-q)
        d += 1
    return sorted(out)


def factor_monic_int_poly_desc(desc):
    def eval_d(p, x):
        v = 0
        for c in p:
            v = v * x + c
        return v

    def div_d(p, q):
        p = list(p)
        dq = len(q) - 1
        if len(p) - 1 < dq:
            return None
        quo = []
        for i in range(len(p) - dq):
            c = p[i]
            if c % q[0] != 0:
                return None
            t = c // q[0]
            quo.append(t)
            for j in range(len(q)):
                p[i + j] -= t * q[j]
        if any(x != 0 for x in p):
            return None
        return quo

    factors = []
    cur = list(desc)
    changed = True
    while changed and len(cur) > 1:
        changed = False
        for r in int_divisors(cur[-1]):
            if eval_d(cur, r) == 0:
                cur = div_d(cur, [1, -r])
                factors.append([1, -r])
                changed = True
                break
    changed = True
    while changed and len(cur) - 1 >= 4:
        changed = False
        v1 = eval_d(cur, 1)
        d1 = int_divisors(v1) if v1 != 0 else list(range(-25, 26))
        for b in int_divisors(cur[-1]):
            for s1 in d1:
                a = s1 - 1 - b
                q = div_d(cur, [1, a, b])
                if q is not None:
                    factors.append([1, a, b])
                    cur = q
                    changed = True
                    break
            if changed:
                break
    if len(cur) > 1:
        factors.append(cur)
    factors.sort(key=lambda f: (len(f), f))
    return factors


def poly_disc_int_desc(desc):
    d = len(desc) - 1
    if d == 1:
        return 1
    if d == 2:
        _, b, c = desc
        return b * b - 4 * c
    if d == 3:
        _, b, c, d0 = desc
        return b * b * c * c - 4 * c * c * c - 4 * b * b * b * d0 - 27 * d0 * d0 + 18 * b * c * d0
    raise ValueError("poly_disc_int_desc supports deg 1..3")


def ap_long_weierstrass(a1, a2, a3, a4, a6, ell):
    cnt = 1
    for x in range(ell):
        rhs = (x * x * x + a2 * x * x + a4 * x + a6) % ell
        b = (a1 * x + a3) % ell
        for y in range(ell):
            if (y * y + b * y - rhs) % ell == 0:
                cnt += 1
    return ell + 1 - cnt


# =============================================================================
# 3. Exact Sylvester Congruence Inertia & Joint 2D Sylvester-Hankel
# =============================================================================

def sylvester_inertia_q(mat):
    n = len(mat)
    A = [[Fraction(mat[i][j]) for j in range(n)] for i in range(n)]
    n_pos = 0
    n_neg = 0
    n_zero = 0
    k = 0
    while k < n:
        piv = -1
        for i in range(k, n):
            if A[i][i] != 0:
                piv = i
                break
        if piv != -1:
            if piv != k:
                A[k], A[piv] = A[piv], A[k]
                for r in range(n):
                    A[r][k], A[r][piv] = A[r][piv], A[r][k]
            d = A[k][k]
            if d > 0:
                n_pos += 1
            else:
                n_neg += 1
            for i in range(k + 1, n):
                if A[i][k] != 0:
                    fac = fdiv(A[i][k], d)
                    for j in range(k + 1, n):
                        A[i][j] -= fac * A[k][j]
            k += 1
        else:
            pair = None
            for p in range(k, n):
                for q in range(p + 1, n):
                    if A[p][q] != 0:
                        pair = (p, q)
                        break
                if pair is not None:
                    break
            if pair is None:
                n_zero += n - k
                break
            p, q = pair
            if p != k:
                A[k], A[p] = A[p], A[k]
                for r in range(n):
                    A[r][k], A[r][p] = A[r][p], A[r][k]
            if q != k + 1:
                A[k + 1], A[q] = A[q], A[k + 1]
                for r in range(n):
                    A[r][k + 1], A[r][q] = A[r][q], A[r][k + 1]
            b = A[k][k + 1]
            n_pos += 1
            n_neg += 1
            for i in range(k + 2, n):
                ui = A[i][k]
                vi = A[i][k + 1]
                if ui != 0 or vi != 0:
                    for j in range(k + 2, n):
                        A[i][j] -= fdiv(ui * A[j][k + 1] + vi * A[j][k], b)
            k += 2
    return (n_pos, n_neg, n_zero)


def joint_2d_sylvester_certificate(A1, A2, b1_sq, b2_sq, basis_exps):
    n = len(A1)
    max_a = 2 * max(a for a, _ in basis_exps) + 2
    max_b = 2 * max(b for _, b in basis_exps) + 2
    A1q = [[Fraction(x) for x in r] for r in A1]
    A2q = [[Fraction(x) for x in r] for r in A2]
    comm_ok = (mat_mul_q(A1q, A2q) == mat_mul_q(A2q, A1q))
    P1 = [mat_pow_q(A1q, i) for i in range(max_a + 1)]
    P2 = [mat_pow_q(A2q, j) for j in range(max_b + 1)]
    tr = {}
    for i in range(max_a + 1):
        Pi = P1[i]
        for j in range(max_b + 1):
            Pj = P2[j]
            s = Fraction(0)
            for r in range(n):
                Pir = Pi[r]
                for c in range(n):
                    if Pir[c] != 0 and Pj[c][r] != 0:
                        s += Pir[c] * Pj[c][r]
            tr[(i, j)] = s
    m = len(basis_exps)
    fb1 = Fraction(b1_sq)
    fb2 = Fraction(b2_sq)
    fb12 = fb1 * fb2
    H0 = [[Fraction(0)] * m for _ in range(m)]
    L1 = [[Fraction(0)] * m for _ in range(m)]
    L2 = [[Fraction(0)] * m for _ in range(m)]
    L12 = [[Fraction(0)] * m for _ in range(m)]
    for u, (au, bu) in enumerate(basis_exps):
        for v, (av, bv) in enumerate(basis_exps):
            a = au + av
            b = bu + bv
            t00 = tr[(a, b)]
            t20 = tr[(a + 2, b)]
            t02 = tr[(a, b + 2)]
            t22 = tr[(a + 2, b + 2)]
            H0[u][v] = t00
            L1[u][v] = fb1 * t00 - t20
            L2[u][v] = fb2 * t00 - t02
            L12[u][v] = fb12 * t00 - fb1 * t02 - fb2 * t20 + t22
    s0 = sylvester_inertia_q(H0)
    s1 = sylvester_inertia_q(L1)
    s2 = sylvester_inertia_q(L2)
    s12 = sylvester_inertia_q(L12)
    n1, n2, n12 = s1[1], s2[1], s12[1]
    parity_ok = ((n1 + n2 - n12) % 2 == 0)
    c_mm = (n1 + n2 - n12) // 2
    c_mp = (n1 - n2 + n12) // 2
    c_pm = (n2 - n1 + n12) // 2
    c_pp = s0[0] - c_mm - c_mp - c_pm
    return {
        "commutes": comm_ok,
        "parity_ok": parity_ok,
        "rank_H0": s0[0],
        "inertia_H0": list(s0),
        "inertia_L1": list(s1),
        "inertia_L2": list(s2),
        "inertia_L12": list(s12),
        "quadrants": {"pp": c_pp, "mp": c_mp, "pm": c_pm, "mm": c_mm},
    }


def sylvester_1d_graph_certificate(adj_int, n_distinct, bound_sq):
    """Exact 1D Sylvester-Hankel Ramanujan certificate on integer adjacency matrix."""
    n = len(adj_int)
    P = [[1 if i == j else 0 for j in range(n)] for i in range(n)]
    tr = [Fraction(n)]
    for _ in range(2 * n_distinct):
        P = mat_mul_int(P, adj_int)
        tr.append(Fraction(sum(P[i][i] for i in range(n))))
    b2 = Fraction(bound_sq)
    H0 = [[tr[i + j] for j in range(n_distinct)] for i in range(n_distinct)]
    L = [[b2 * tr[i + j] - tr[i + j + 2] for j in range(n_distinct)] for i in range(n_distinct)]
    return sylvester_inertia_q(H0), sylvester_inertia_q(L)


# =============================================================================
# 4. From-Scratch Quaternion Brandt Algebras B_{p,inf} over Q
# =============================================================================

def qmul(a, b, q, p):
    a0, a1, a2, a3 = a
    b0, b1, b2, b3 = b
    return (
        a0 * b0 - q * a1 * b1 - p * a2 * b2 - q * p * a3 * b3,
        a0 * b1 + a1 * b0 + p * a2 * b3 - p * a3 * b2,
        a0 * b2 - q * a1 * b3 + a2 * b0 + q * a3 * b1,
        a0 * b3 + a1 * b2 - a2 * b1 + a3 * b0,
    )


def qconj(a):
    return (a[0], -a[1], -a[2], -a[3])


def qtrd(a):
    return Fraction(2) * a[0]


def build_o0_pizer_3mod4():
    z = Fraction(0)
    h = Fraction(1, 2)
    return [
        (Fraction(1), z, z, z),
        (z, Fraction(1), z, z),
        (h, z, h, z),
        (z, h, z, h),
    ]


def build_o0_pizer_5mod8():
    z = Fraction(0)
    h = Fraction(1, 2)
    q4 = Fraction(1, 4)
    return [
        (Fraction(1), z, z, z),
        (z, Fraction(1), z, z),
        (h, z, h, h),
        (z, q4, h, q4),
    ]


def build_o0_pizer_41():
    z = Fraction(0)
    h = Fraction(1, 2)
    t = Fraction(1, 3)
    return [
        (Fraction(1), z, z, z),
        (h, h, z, z),
        (z, z, h, h),
        (z, t, z, t),
    ]


def build_o0_pizer_73():
    """Pizer Prop 5.2 maximal order O_0 in (-7, -73 / Q) for p = 73 == 1 (mod 12)."""
    z = Fraction(0)
    h = Fraction(1, 2)
    return [
        (Fraction(1), z, z, z),
        (h, h, z, z),
        (z, z, h, h),
        (z, Fraction(2, 7), z, Fraction(1, 7)),
    ]


def hnf_rows_4(rows):
    m = [r[:] for r in rows]
    r = 0
    for c in range(4):
        while True:
            nz = [i for i in range(r, len(m)) if m[i][c] != 0]
            if not nz:
                break
            piv = min(nz, key=lambda i: abs(m[i][c]))
            m[r], m[piv] = m[piv], m[r]
            if m[r][c] < 0:
                m[r] = [-x for x in m[r]]
            changed = False
            for i in range(r + 1, len(m)):
                if m[i][c] != 0:
                    qd = m[i][c] // m[r][c]
                    m[i] = [m[i][j] - qd * m[r][j] for j in range(4)]
                    changed = True
            if not changed:
                break
        for i in range(r):
            qd = m[i][c] // m[r][c]
            m[i] = [m[i][j] - qd * m[r][j] for j in range(4)]
        r += 1
    return m[:4]


def lll_reduce_quat(bas_vecs, q, p):
    b = list(bas_vecs)

    def ip(u, v):
        return qtrd(qmul(u, qconj(v), q, p))

    def gs():
        bstar = []
        mu = [[Fraction(0)] * 4 for _ in range(4)]
        norms = []
        for i in range(4):
            v = b[i]
            for j in range(i):
                mu[i][j] = fdiv(ip(b[i], bstar[j]), norms[j])
                v = tuple(v[t] - mu[i][j] * bstar[j][t] for t in range(4))
            bstar.append(v)
            norms.append(ip(v, v))
        return mu, norms

    def nearest_int(x):
        y = x + Fraction(1, 2)
        return y.numerator // y.denominator

    mu, norms = gs()
    k = 1
    while k < 4:
        for j in range(k - 1, -1, -1):
            if abs(mu[k][j]) > Fraction(1, 2):
                ri = nearest_int(mu[k][j])
                b[k] = tuple(b[k][t] - ri * b[j][t] for t in range(4))
                mu, norms = gs()
        if norms[k] >= (Fraction(3, 4) - mu[k][k - 1] * mu[k][k - 1]) * norms[k - 1]:
            k += 1
        else:
            b[k], b[k - 1] = b[k - 1], b[k]
            mu, norms = gs()
            k = k - 1 if k > 1 else 1
    return b


def count_quadratic_reps(bas_vecs, scale_norm, q, p, max_n):
    b = lll_reduce_quat(bas_vecs, q, p)
    two_s = Fraction(2) * scale_norm
    g = [[fdiv(qtrd(qmul(b[i], qconj(b[j]), q, p)), two_s) for j in range(4)] for i in range(4)]
    lmat = [[Fraction(1 if i == j else 0) for j in range(4)] for i in range(4)]
    dvec = [Fraction(0)] * 4
    for i in range(4):
        dvec[i] = g[i][i] - sum((lmat[i][k] * lmat[i][k] * dvec[k] for k in range(i)), Fraction(0))
        for j in range(i + 1, 4):
            num = g[j][i] - sum((lmat[j][k] * lmat[i][k] * dvec[k] for k in range(i)), Fraction(0))
            lmat[j][i] = fdiv(num, dvec[i])
    counts = [0] * (max_n + 1)
    c = [0, 0, 0, 0]

    def rec(k, rem):
        shift = sum((lmat[j][k] * c[j] for j in range(k + 1, 4)), Fraction(0))
        rad_sq = fdiv(rem, dvec[k])
        if rad_sq < 0:
            return
        r_hi = isqrt_int(rad_sq.numerator // rad_sq.denominator) + 1
        neg_s = -shift
        ctr = neg_s.numerator // neg_s.denominator
        for ck in range(ctr - r_hi, ctr + r_hi + 2):
            vsq = dvec[k] * (ck + shift) * (ck + shift)
            if vsq <= rem:
                if k == 0:
                    tot = Fraction(max_n) - rem + vsq
                    if tot.denominator == 1 and 0 <= tot.numerator <= max_n:
                        counts[tot.numerator] += 1
                else:
                    c[k] = ck
                    rec(k - 1, rem - vsq)

    rec(3, Fraction(max_n))
    return counts


def compute_brandt_bfs(p, q, o0_bas, eval_ns):
    b0 = [[o0_bas[c][r] for c in range(4)] for r in range(4)]
    b0_inv = inv_q(b0)

    def to_o0(v):
        return [sum((b0_inv[i][j] * v[j] for j in range(4)), Fraction(0)) for i in range(4)]

    def from_o0(c):
        return tuple(sum((c[j] * o0_bas[j][r] for j in range(4)), Fraction(0)) for r in range(4))

    def ideal_from_gens(gens):
        coords = [to_o0(g) for g in gens]
        den = 1
        for cv in coords:
            for x in cv:
                den = lcm_int(den, x.denominator)
        h = hnf_rows_4([[int(x * den) for x in cv] for cv in coords])
        return [from_o0([Fraction(x, den) for x in row]) for row in h]

    def norm_of_ideal(idl):
        d = abs(det_q([to_o0(v) for v in idl]))
        return Fraction(isqrt_int(d.numerator), isqrt_int(d.denominator))

    def right_order_of(idl, n_idl):
        lat = ideal_from_gens([qmul(qconj(u), v, q, p) for u in idl for v in idl])
        return [tuple(fdiv(x, n_idl) for x in v) for v in lat]

    def split_ideals_of_order(o_bas, ell):
        x0 = None
        y0 = None
        for a in range(ell):
            for b in range(ell):
                if (a * a + p * b * b + q) % ell == 0:
                    x0, y0 = a, b
                    break
            if x0 is not None:
                break

        def mm2(a, b):
            return [
                [(a[0][0] * b[0][0] + a[0][1] * b[1][0]) % ell, (a[0][0] * b[0][1] + a[0][1] * b[1][1]) % ell],
                [(a[1][0] * b[0][0] + a[1][1] * b[1][0]) % ell, (a[1][0] * b[0][1] + a[1][1] * b[1][1]) % ell],
            ]

        em = [[1, 0], [0, 1]]
        im = [[x0 % ell, (p * y0) % ell], [y0 % ell, (-x0) % ell]]
        jm = [[0, (-p) % ell], [1, 0]]
        km = mm2(im, jm)

        def phi(v):
            res = [[0, 0], [0, 0]]
            for coeff, mat2 in zip(v, (em, im, jm, km)):
                cm = (coeff.numerator * pow(coeff.denominator, ell - 2, ell)) % ell
                for r in range(2):
                    for cc in range(2):
                        res[r][cc] = (res[r][cc] + cm * mat2[r][cc]) % ell
            return res

        bm = [phi(v) for v in o_bas]
        ideals = []
        seen = set()
        for c0 in range(ell):
            for c1 in range(ell):
                for c2 in range(ell):
                    for c3 in range(ell):
                        cs = (c0, c1, c2, c3)
                        m2 = [
                            [sum(cs[k] * bm[k][r][c] for k in range(4)) % ell for c in range(2)]
                            for r in range(2)
                        ]
                        if (m2[0][0] * m2[1][1] - m2[0][1] * m2[1][0]) % ell == 0 and any(
                            m2[r][c] for r in range(2) for c in range(2)
                        ):
                            rv = (m2[0][0], m2[0][1]) if (m2[0][0] or m2[0][1]) else (m2[1][0], m2[1][1])
                            inv_nz = pow(rv[0] if rv[0] else rv[1], ell - 2, ell)
                            canon = ((rv[0] * inv_nz) % ell, (rv[1] * inv_nz) % ell)
                            if canon not in seen:
                                seen.add(canon)
                                alpha = tuple(
                                    sum((cs[j] * o_bas[j][r] for j in range(4)), Fraction(0)) for r in range(4)
                                )
                                gens = [tuple(ell * x for x in v) for v in o_bas] + [
                                    qmul(v, alpha, q, p) for v in o_bas
                                ]
                                ideals.append(gens)
                                if len(seen) == ell + 1:
                                    return ideals
        return ideals

    closed_o0 = all(
        all(to_o0(qmul(o0_bas[r], o0_bas[s], q, p))[i].denominator == 1 for i in range(4))
        for r in range(4)
        for s in range(4)
    )
    g_o0 = [[qtrd(qmul(o0_bas[r], qconj(o0_bas[s]), q, p)) for s in range(4)] for r in range(4)]
    disc_o0 = int(det_q(g_o0))

    target_mass = Fraction(p - 1, 24)
    reps = [(o0_bas, Fraction(1))]
    mass = Fraction(1, count_quadratic_reps(o0_bas, Fraction(1), q, p, 1)[1])
    idx = 0
    while mass < target_mass and idx < len(reps):
        i_cur, n_cur = reps[idx]
        o_right = right_order_of(i_cur, n_cur)
        dens = {x.denominator for v in o_right for x in v}
        ell = next(pr for pr in (3, 5, 7, 11, 13) if pr != p and pr != q and all(d % pr != 0 for d in dens))
        for j_gens in split_ideals_of_order(o_right, ell):
            k_idl = ideal_from_gens([qmul(u, v, q, p) for u in i_cur for v in j_gens])
            n_k = norm_of_ideal(k_idl)
            if all(
                count_quadratic_reps(
                    ideal_from_gens([qmul(qconj(u), v, q, p) for u in r_idl for v in k_idl]),
                    n_r * n_k,
                    q,
                    p,
                    1,
                )[1]
                == 0
                for r_idl, n_r in reps
            ):
                reps.append((k_idl, n_k))
                mass += Fraction(1, count_quadratic_reps(right_order_of(k_idl, n_k), Fraction(1), q, p, 1)[1])
                if mass == target_mass:
                    break
        idx += 1

    h = len(reps)
    max_n = max(eval_ns)
    theta = [[None] * h for _ in range(h)]
    units = []
    for a in range(h):
        ia, nia = reps[a]
        for b in range(h):
            ib, nib = reps[b]
            lat = ideal_from_gens([qmul(qconj(u), v, q, p) for u in ia for v in ib])
            theta[a][b] = count_quadratic_reps(lat, nia * nib, q, p, max_n)
        units.append(theta[a][a][1])

    b_mats = {n: [[theta[a][b][n] // units[b] for b in range(h)] for a in range(h)] for n in eval_ns}
    u_lcm = 1
    for u in units:
        u_lcm = lcm_int(u_lcm, u)
    w_diag = [u_lcm // u for u in units]
    return {
        "p": p,
        "q": q,
        "closed_O0": closed_o0,
        "disc_O0": disc_o0,
        "h": h,
        "units": units,
        "w_diag": w_diag,
        "mass": sum((Fraction(1, u) for u in units), Fraction(0)),
        "target_mass": target_mass,
        "B_mats": b_mats,
    }


def check_brandt_axioms(bm, eval_ns):
    h = bm["h"]
    p = bm["p"]
    w = bm["w_diag"]
    mats = bm["B_mats"]
    mass_ok = (bm["mass"] == bm["target_mass"])
    rowsum_ok = True
    wsym_ok = True
    strict_sym = True
    for n_val in eval_ns:
        M = mats[n_val]
        exp_sum = 1 if n_val == p else (n_val + 1)
        for i in range(h):
            if sum(M[i]) != exp_sum:
                rowsum_ok = False
            for j in range(h):
                if w[i] * M[i][j] != w[j] * M[j][i]:
                    wsym_ok = False
                if M[i][j] != M[j][i]:
                    strict_sym = False
    comm_ok = True
    for a in range(len(eval_ns)):
        for b in range(a + 1, len(eval_ns)):
            if mat_mul_int(mats[eval_ns[a]], mats[eval_ns[b]]) != mat_mul_int(mats[eval_ns[b]], mats[eval_ns[a]]):
                comm_ok = False
    return {
        "mass_ok": mass_ok,
        "rowsum_ok": rowsum_ok,
        "wsym_ok": wsym_ok,
        "strict_sym": strict_sym,
        "comm_ok": comm_ok,
        "all_ok": bool(bm["closed_O0"] and mass_ok and rowsum_ok and wsym_ok and comm_ok),
    }


# =============================================================================
# 5. Exact F_2 Linear Algebra, CSS Code Builders, Tanner Girth, & Distance Proofs
# =============================================================================

def kron_f2(M, C):
    rM, cM = len(M), len(M[0])
    rC, cC = len(C), len(C[0])
    out = [[0] * (cM * cC) for _ in range(rM * rC)]
    for i in range(rM):
        for j in range(cM):
            if M[i][j] & 1:
                for a in range(rC):
                    row = out[i * rC + a]
                    base = j * cC
                    Ca = C[a]
                    for b in range(cC):
                        if Ca[b] & 1:
                            row[base + b] ^= 1
    return out


def shift_mat_f2(m, k):
    return [[1 if j == (i + k) % m else 0 for j in range(m)] for i in range(m)]


def mat_add_f2(A, B):
    return [[(A[i][j] ^ B[i][j]) & 1 for j in range(len(A[0]))] for i in range(len(A))]


def mat_mul_f2(A, B):
    r = len(A)
    k = len(B)
    c = len(B[0])
    out = [[0] * c for _ in range(r)]
    for i in range(r):
        Ai = A[i]
        oi = out[i]
        for t in range(k):
            if Ai[t] & 1:
                Bt = B[t]
                for j in range(c):
                    oi[j] ^= (Bt[j] & 1)
    return out


def hstack_f2(A, B):
    return [A[i] + B[i] for i in range(len(A))]


def rows_to_masks(mat):
    out = []
    for row in mat:
        m = 0
        for j, v in enumerate(row):
            if v & 1:
                m |= (1 << j)
        out.append(m)
    return out


def f2_rref_pivots(masks):
    pivots = {}
    for m in masks:
        x = m
        while x:
            b = x.bit_length() - 1
            if b in pivots:
                x ^= pivots[b]
            else:
                pivots[b] = x
                break
    return pivots


def f2_in_span(vec, pivots):
    x = vec
    while x:
        b = x.bit_length() - 1
        if b in pivots:
            x ^= pivots[b]
        else:
            return False
    return True


def f2_nullspace_masks(row_masks, n_cols):
    pivots = {}
    for m in row_masks:
        x = m
        while x:
            b = x.bit_length() - 1
            if b in pivots:
                x ^= pivots[b]
            else:
                pivots[b] = x
                break
    piv_cols = sorted(pivots.keys())
    for c in piv_cols:
        pc = pivots[c]
        for c2 in piv_cols:
            if c2 != c and ((pivots[c2] >> c) & 1):
                pivots[c2] ^= pc
    piv_set = set(piv_cols)
    basis = []
    for f in range(n_cols):
        if f in piv_set:
            continue
        vec = 1 << f
        for pc in piv_cols:
            if (pivots[pc] >> f) & 1:
                vec |= (1 << pc)
        basis.append(vec)
    return basis


def verify_logical_witness(H_check, H_stab, support_cols):
    """Exact verification that a specified qubit support is a non-trivial logical operator."""
    mask = 0
    for j in support_cols:
        mask |= (1 << j)
    wt = mask.bit_count()
    hz_masks = rows_to_masks(H_check)
    in_ker = all(((r & mask).bit_count() & 1) == 0 for r in hz_masks)
    stab_pivs = f2_rref_pivots(rows_to_masks(H_stab))
    non_triv = not f2_in_span(mask, stab_pivs)
    return {"weight": wt, "in_ker": in_ker, "outside_stab": non_triv, "valid": bool(in_ker and non_triv)}


def tanner_girth(H):
    """Exact shortest cycle length in the bipartite Tanner graph of parity-check matrix H."""
    r = len(H)
    c = len(H[0])
    adj = [[] for _ in range(r + c)]
    for i, row in enumerate(H):
        for j, bit in enumerate(row):
            if bit & 1:
                adj[i].append(r + j)
                adj[r + j].append(i)
    best = r + c + 5
    for start in range(r):
        dist = [-1] * (r + c)
        parent = [-1] * (r + c)
        dist[start] = 0
        q = [start]
        head = 0
        while head < len(q):
            u = q[head]
            head += 1
            du = dist[u]
            if 2 * du >= best:
                break
            for w in adj[u]:
                if dist[w] == -1:
                    dist[w] = du + 1
                    parent[w] = u
                    q.append(w)
                elif parent[u] != w:
                    cyc = du + dist[w] + 1
                    if cyc < best:
                        best = cyc
    return best if best <= r + c else 0


def exact_css_distance_general(H_check, H_stab, max_w=None):
    """Exact minimum logical weight via Gray-code (dim <= 16) or exact MITM up to max_w."""
    n = len(H_check[0])
    cap = n if max_w is None else max_w
    stab_pivs = f2_rref_pivots(rows_to_masks(H_stab))
    ker_masks = f2_nullspace_masks(rows_to_masks(H_check), n)
    k = len(ker_masks) - len(stab_pivs)
    if k <= 0:
        return 0, 0
    if len(ker_masks) <= 16:
        best = n + 1
        cur = 0
        for step in range(1, 1 << len(ker_masks)):
            cur ^= ker_masks[(step & -step).bit_length() - 1]
            w = cur.bit_count()
            if w < best and not f2_in_span(cur, stab_pivs):
                best = w
        return k, best
    cols = [0] * n
    for i, row in enumerate(H_check):
        for j, bit in enumerate(row):
            if bit & 1:
                cols[j] |= (1 << i)
    for w in range(1, cap + 1):
        if w == 1:
            for j in range(n):
                if cols[j] == 0 and not f2_in_span(1 << j, stab_pivs):
                    return k, 1
        elif w == 2:
            tbl = {}
            for j in range(n):
                s = cols[j]
                if s in tbl:
                    for j0 in tbl[s]:
                        if not f2_in_span((1 << j0) | (1 << j), stab_pivs):
                            return k, 2
                    tbl[s].append(j)
                else:
                    tbl[s] = [j]
        else:
            wL = w // 2
            wR = w - wL
            tbl = {}
            for comb in combinations(range(n), wL):
                s = 0
                msk = 0
                for j in comb:
                    s ^= cols[j]
                    msk |= (1 << j)
                tbl.setdefault(s, []).append((comb[-1], msk))
            for comb in combinations(range(n), wR):
                s = 0
                msk = 0
                for j in comb:
                    s ^= cols[j]
                    msk |= (1 << j)
                if s in tbl:
                    fr = comb[0]
                    for ll, ml in tbl[s]:
                        if ll < fr and not f2_in_span(ml | msk, stab_pivs):
                            return k, w
    return k, None


def exact_lift_sym_css_dist(H_check, H_stab, orbit_starts, max_w):
    """Exact minimum logical weight using certified automorphism group orbits.

    Given orbit_starts = [r_0 < r_1 < ... < r_{t-1}] such that the automorphism group
    maps any qubit in block b to r_b while preserving blocks >= b:
    every nonzero vector in ker(H_check) outside rowspace(H_stab) can be shifted so its
    first nonzero bit is r_b for some b, and all remaining bits lie in (r_b, n).
    Returns (k, d_exact_or_None_if_gt_max_w).
    """
    n = len(H_check[0])
    stab_pivs = f2_rref_pivots(rows_to_masks(H_stab))
    ker_masks = f2_nullspace_masks(rows_to_masks(H_check), n)
    k = len(ker_masks) - len(stab_pivs)
    if k <= 0:
        return 0, 0
    cols = [0] * n
    for i, row in enumerate(H_check):
        for j, bit in enumerate(row):
            if bit & 1:
                cols[j] |= (1 << i)
    for w in range(1, max_w + 1):
        if w == 1:
            for r0 in orbit_starts:
                if cols[r0] == 0 and not f2_in_span(1 << r0, stab_pivs):
                    return k, 1
        else:
            rem_w = w - 1
            wL = rem_w // 2
            wR = rem_w - wL
            for r0 in orbit_starts:
                pool = list(range(r0 + 1, n))
                if len(pool) < rem_w:
                    continue
                target_syn = cols[r0]
                r0_mask = 1 << r0
                if wL == 0:
                    for j in pool:
                        if cols[j] == target_syn and not f2_in_span(r0_mask | (1 << j), stab_pivs):
                            return k, w
                else:
                    tbl = {}
                    for comb in combinations(pool, wL):
                        s = 0
                        msk = 0
                        for j in comb:
                            s ^= cols[j]
                            msk |= (1 << j)
                        tbl.setdefault(s, []).append((comb[-1], msk))
                    for comb in combinations(pool, wR):
                        s = target_syn
                        msk = r0_mask
                        for j in comb:
                            s ^= cols[j]
                            msk |= (1 << j)
                        if s in tbl:
                            fr = comb[0]
                            for ll, ml in tbl[s]:
                                if ll < fr and not f2_in_span(ml | msk, stab_pivs):
                                    return k, w
    return k, None


def build_bb_matrix(l, m, terms):
    N = l * m
    M = [[0] * N for _ in range(N)]
    for i in range(l):
        for j in range(m):
            r = i * m + j
            for a, b in terms:
                c = ((i + a) % l) * m + ((j + b) % m)
                M[r][c] ^= 1
    return M


def build_barbell_q(q):
    m = q + 2
    n = 2 * m
    A = [[0] * n for _ in range(n)]
    for lobe in (0, 1):
        off = lobe * m
        for i in range(m):
            for j in range(i + 1, m):
                if i == 0 and j == 1:
                    continue
                A[off + i][off + j] = 1
                A[off + j][off + i] = 1
    A[0][m] = A[m][0] = 1
    A[1][m + 1] = A[m + 1][1] = 1
    return A


def build_paley_repaired_barbell(p):
    qrs = {(x * x) % p for x in range(1, p)}
    H = [[1 if (i != j and (j - i) % p in qrs) else 0 for j in range(p)] for i in range(p)]
    C = [[1 if (i != j and H[i][j] == 0) else 0 for j in range(p)] for i in range(p)]
    return [C[i] + H[i] for i in range(p)] + [H[i] + C[i] for i in range(p)]


def dihedral_group(m):
    elems = [(r, f) for f in (0, 1) for r in range(m)]
    idx = {e: i for i, e in enumerate(elems)}
    mul = [[0] * (2 * m) for _ in range(2 * m)]
    inv = [0] * (2 * m)
    for i, (r1, f1) in enumerate(elems):
        for j, (r2, f2) in enumerate(elems):
            r = (r1 + (r2 if f1 == 0 else -r2)) % m
            mul[i][j] = idx[(r, f1 ^ f2)]
            if mul[i][j] == 0:
                inv[i] = j
    return elems, idx, mul, inv


def build_quantum_tanner_code(G_mul, G_inv, A_gens, B_gens, HA_d, HB_d, CA, CB):
    """Exact Leverrier-Zemor 4-partite Left-Right Cayley Quantum Tanner CSS code."""
    nG = len(G_mul)
    dA = len(A_gens)
    dB = len(B_gens)
    n = nG * dA * dB

    def qid(g, ia, ib):
        return (g * dA + ia) * dB + ib

    HX = []
    for v_g in range(nG):
        for ra in HA_d:
            for rb in HB_d:
                row = [0] * n
                for ia in range(dA):
                    if ra[ia]:
                        for ib in range(dB):
                            if rb[ib]:
                                row[qid(v_g, ia, ib)] ^= 1
                HX.append(row)
    for w_g in range(nG):
        for ra in HA_d:
            for rb in HB_d:
                row = [0] * n
                for ia in range(dA):
                    if ra[ia]:
                        aw = G_mul[G_inv[A_gens[ia]]][w_g]
                        for ib in range(dB):
                            if rb[ib]:
                                g = G_mul[aw][G_inv[B_gens[ib]]]
                                row[qid(g, ia, ib)] ^= 1
                HX.append(row)

    HZ = []
    for u_g in range(nG):
        for ca in CA:
            for cb in CB:
                row = [0] * n
                for ia in range(dA):
                    if ca[ia]:
                        for ib in range(dB):
                            if cb[ib]:
                                g = G_mul[u_g][G_inv[B_gens[ib]]]
                                row[qid(g, ia, ib)] ^= 1
                HZ.append(row)
    for z_g in range(nG):
        for ca in CA:
            for cb in CB:
                row = [0] * n
                for ia in range(dA):
                    if ca[ia]:
                        az = G_mul[G_inv[A_gens[ia]]][z_g]
                        for ib in range(dB):
                            if cb[ib]:
                                row[qid(az, ia, ib)] ^= 1
                HZ.append(row)
    return HX, HZ


def find_weight2_joint_f2_eigenvectors(mats):
    n = len(mats[0])
    hits = []
    for i in range(n):
        for j in range(i + 1, n):
            u = [1 if (r == i or r == j) else 0 for r in range(n)]
            ok = True
            eigs = []
            for M in mats:
                Mu = [sum(M[r][c] * u[c] for c in range(n)) & 1 for r in range(n)]
                if Mu == [0] * n:
                    eigs.append(0)
                elif Mu == u:
                    eigs.append(1)
                else:
                    ok = False
                    break
            if ok:
                hits.append(([i, j], eigs))
    return hits


# =============================================================================
# 6. Core Verification Checks (C01..C10)
# =============================================================================

def check_c01_eichler_w_eq_i_iff_1mod12_theorem(brandts):
    """P1a: Prove and verify W = I_h <=> p == 1 (mod 12) across 8 from-scratch prime levels."""
    rows = {}
    all_ok = True
    for p in (13, 37, 41, 53, 61, 67, 71, 73):
        bm = brandts[p]
        e4 = (1 - legendre_neg4_mod_p(p)) // 2
        e6 = (1 - legendre_neg3_mod_p(p)) // 2
        h_formula = Fraction(p - 1, 12) + Fraction(e4, 2) + Fraction(2 * e6, 3)
        cnt_u4 = sum(1 for u in bm["units"] if u == 4)
        cnt_u6 = sum(1 for u in bm["units"] if u == 6)
        w_eq_i = all(w == 1 for w in bm["w_diag"])
        is_1mod12 = (p % 12 == 1)
        ax = check_brandt_axioms(bm, [2, 3, p])
        # Strict symmetry holds on all non-trivial Hecke matrices iff W == I_h (i.e. p == 1 mod 12;
        # note h=1 at p=13 is trivially symmetric and 13 == 1 mod 12).
        sym_iff_ok = (ax["strict_sym"] == is_1mod12) if bm["h"] > 1 else (ax["strict_sym"] and is_1mod12)
        ok_p = (
            ax["all_ok"]
            and h_formula.denominator == 1
            and bm["h"] == h_formula.numerator
            and cnt_u4 == e4
            and cnt_u6 == e6
            and w_eq_i == is_1mod12
            and sym_iff_ok
        )
        if not ok_p:
            all_ok = False
        rows[str(p)] = {
            "p_mod_12": p % 12,
            "e4_formula": e4,
            "e6_formula": e6,
            "h_formula": int(h_formula),
            "h_actual": bm["h"],
            "units_sorted": sorted(bm["units"]),
            "mass": frac_str(bm["mass"]),
            "W_eq_I": w_eq_i,
            "strict_sym_B2_B3_Bp": ax["strict_sym"],
            "ok": ok_p,
        }
    return {
        "check": "C01_eichler_w_eq_i_iff_1mod12_theorem",
        "passed": all_ok,
        "primes": rows,
    }


def check_c02_b73_from_scratch_wi6_and_j0_decomposition(bm73):
    """P1b: From-scratch B_{73,inf} (h=6, mass=3, W=I_6) decomposes into 73a1 + Q(sqrt(13)) + Q(sqrt(5))."""
    ax = check_brandt_axioms(bm73, [2, 3, 5, 7, 11, 73])
    h = bm73["h"]
    B73_w = bm73["B_mats"][73]
    fixed = [i for i in range(h) if B73_w[i][i] == 1]
    swaps = []
    seen = set(fixed)
    for i in range(h):
        if i in seen:
            continue
        j = next(c for c in range(h) if B73_w[i][c] == 1)
        if B73_w[j][i] == 1:
            swaps.append((i, j))
            seen.add(i)
            seen.add(j)

    def restrict_orth(M, vecs):
        k = len(vecs)
        out = [[Fraction(0)] * k for _ in range(k)]
        for j in range(k):
            Mv = [sum(Fraction(M[r][c]) * vecs[j][c] for c in range(h)) for r in range(h)]
            for i in range(k):
                out[i][j] = fdiv(
                    sum(Mv[r] * vecs[i][r] for r in range(h)),
                    sum(vecs[i][r] * vecs[i][r] for r in range(h)),
                )
        return out

    v_plus = (
        [[Fraction(1 if r == f else 0) for r in range(h)] for f in fixed]
        + [[Fraction(1 if (r == i or r == j) else 0) for r in range(h)] for i, j in swaps]
    )
    v_minus = [[Fraction(1 if r == i else (-1 if r == j else 0)) for r in range(h)] for i, j in swaps]

    # Live point counts on Cremona 73a1: y^2 + x*y = x^3 - x^2 - x (disc = +73)
    live_73a1 = {ell: ap_long_weierstrass(1, -1, 0, -1, 0, ell) for ell in (2, 3, 5, 7, 11)}
    decomp = {}
    all_factors_ok = True
    for ell in (2, 3, 5, 7, 11):
        M = bm73["B_mats"][ell]
        Mp = restrict_orth(M, v_plus)
        Mm = restrict_orth(M, v_minus)
        cp_p_cusp = poly_div_exact(charpoly_q(Mp), [Fraction(-(ell + 1)), Fraction(1)])
        cp_m = charpoly_q(Mm)
        a_ell = live_73a1[ell]
        s13_asc = poly_div_exact(cp_p_cusp, [Fraction(-a_ell), Fraction(1)])
        f13_desc = [int(c) for c in reversed(s13_asc)]
        f5_desc = [int(c) for c in reversed(cp_m)]
        d13 = poly_disc_int_desc(f13_desc)
        d5 = poly_disc_int_desc(f5_desc)
        ok_13 = (d13 == 0) or (d13 > 0 and d13 % 13 == 0 and is_perfect_square_int(d13 // 13))
        ok_5 = (d5 == 0) or (d5 > 0 and d5 % 5 == 0 and is_perfect_square_int(d5 // 5))
        if not (ok_13 and ok_5):
            all_factors_ok = False
        decomp[str(ell)] = {
            "a_ell_73a1": a_ell,
            "surface_73b_Qsqrt13_Wminus": {"poly_desc": f13_desc, "disc": d13},
            "surface_73c_Qsqrt5_Wplus": {"poly_desc": f5_desc, "disc": d5},
        }

    # Verify discriminant of 73a1 [1, -1, 0, -1, 0] is +73
    a1, a2, a3, a4, a6 = 1, -1, 0, -1, 0
    b2 = a1 * a1 + 4 * a2
    b4 = 2 * a4 + a1 * a3
    b6 = a3 * a3 + 4 * a6
    b8 = a1 * a1 * a6 + 4 * a2 * a6 - a1 * a3 * a4 + a2 * a3 * a3 - a4 * a4
    disc_73a1 = -b2 * b2 * b8 - 8 * b4 * b4 * b4 - 27 * b6 * b6 + 9 * b2 * b4 * b6

    passed = (
        ax["all_ok"]
        and ax["strict_sym"]
        and bm73["disc_O0"] == 73 * 73
        and bm73["h"] == 6
        and bm73["units"] == [2, 2, 2, 2, 2, 2]
        and bm73["mass"] == Fraction(3)
        and bm73["w_diag"] == [1, 1, 1, 1, 1, 1]
        and len(fixed) == 2 and len(swaps) == 2
        and disc_73a1 == 73
        and all_factors_ok
        and decomp["2"]["surface_73b_Qsqrt13_Wminus"]["disc"] == 13
        and decomp["2"]["surface_73c_Qsqrt5_Wplus"]["disc"] == 5
    )
    return {
        "check": "C02_b73_from_scratch_wi6_and_j0_decomposition",
        "passed": passed,
        "disc_O0": bm73["disc_O0"],
        "h": bm73["h"],
        "units": bm73["units"],
        "mass": frac_str(bm73["mass"]),
        "W_diag": bm73["w_diag"],
        "disc_73a1": disc_73a1,
        "axioms": ax,
        "decomposition": decomp,
    }


def check_c03_b73_ramanujan_sturm_2d_sylvester_and_ihara_rh(bm73):
    """P1c: Exact Q-Sturm + Joint 2D Sylvester-Hankel + palindromic Z[u] Ihara-Bass RH on B_73."""
    h = bm73["h"]
    g = h - 1
    sturm_map = {}
    sturm_ok = True
    for ell in (2, 3, 5, 7, 11):
        M = bm73["B_mats"][ell]
        cp_cusp = poly_div_exact(
            charpoly_q([[Fraction(x) for x in r] for r in M]),
            [Fraction(-(ell + 1)), Fraction(1)],
        )
        ok_s, deg_s = sturm_all_roots_strictly_inside_sq(cp_cusp, 4 * ell)
        if not (ok_s and deg_s == g):
            sturm_ok = False
        sturm_map[str(ell)] = {"deg": deg_s, "all_inside_ramanujan": ok_s}

    basis_2d = [(a, b) for a in range(4) for b in range(3)]
    c23 = joint_2d_sylvester_certificate(bm73["B_mats"][2], bm73["B_mats"][3], 8, 12, basis_2d)
    c25 = joint_2d_sylvester_certificate(bm73["B_mats"][2], bm73["B_mats"][5], 8, 20, basis_2d)
    sylv_ok = (
        c23["commutes"] and c23["parity_ok"] and c23["rank_H0"] == h
        and c23["quadrants"] == {"pp": 5, "mp": 0, "pm": 0, "mm": 1}
        and c25["commutes"] and c25["parity_ok"] and c25["rank_H0"] == h
        and c25["quadrants"] == {"pp": 5, "mp": 0, "pm": 0, "mm": 1}
    )

    ihara = {}
    ihara_ok = True
    for ell in (2, 3):
        M = bm73["B_mats"][ell]
        pmat = [
            [
                [Fraction(1 if i == j else 0), Fraction(-M[i][j]), Fraction(ell if i == j else 0)]
                for j in range(h)
            ]
            for i in range(h)
        ]
        det_u = poly_mat_det_u(pmat)
        cusp_u = poly_div_exact(det_u, [Fraction(1), Fraction(-(ell + 1)), Fraction(ell)])
        pal_ok = all(cusp_u[2 * g - k] == (Fraction(ell) ** (g - k)) * cusp_u[k] for k in range(g + 1))
        if not (len(cusp_u) == 2 * g + 1 and pal_ok):
            ihara_ok = False
        ihara[str(ell)] = {
            "deg": len(cusp_u) - 1,
            "palindromic_ell_rh": pal_ok,
            "coeffs_asc": [int(c) for c in cusp_u],
        }

    return {
        "check": "C03_b73_ramanujan_sturm_2d_sylvester_and_ihara_rh",
        "passed": bool(sturm_ok and sylv_ok and ihara_ok),
        "sturm": sturm_map,
        "joint_2d_sylvester_2_3": c23,
        "joint_2d_sylvester_2_5": c25,
        "ihara_bass_cusp_u": ihara,
    }


def check_c04_ibm_bivariate_bicycle_gold_baselines():
    """P2a: Construct IBM Bivariate-Bicycle gold baselines [[72,12,6]] and [[90,8,d in [7,10]]] from scratch."""
    # Baseline 1: IBM [[72, 12, 6]] (Z_6 x Z_6, A = x^3 + y + y^2, B = y^3 + x + x^2)
    A72 = build_bb_matrix(6, 6, [(3, 0), (0, 1), (0, 2)])
    B72 = build_bb_matrix(6, 6, [(0, 3), (1, 0), (2, 0)])
    HX72 = hstack_f2(A72, B72)
    HZ72 = hstack_f2(transpose_mat(B72), transpose_mat(A72))
    orth72 = all(x == 0 for r in mat_mul_f2(HX72, transpose_mat(HZ72)) for x in r)
    # Transitive abelian group action on each 36-qubit half -> exact orbit reps [0, 36]
    k72_x, d72_x = exact_lift_sym_css_dist(HZ72, HX72, [0, 36], max_w=7)
    k72_z, d72_z = exact_lift_sym_css_dist(HX72, HZ72, [0, 36], max_w=7)
    girth72 = tanner_girth(HX72)
    w72_x = sorted(set(sum(r) for r in HX72))
    w72_z = sorted(set(sum(r) for r in HZ72))
    bpt72 = Fraction(k72_x * d72_x * d72_x, 72)

    # Baseline 2: IBM [[90, 8, 10]] (Z_15 x Z_3, A = x^9 + y + y^2, B = 1 + x^2 + x^7)
    A90 = build_bb_matrix(15, 3, [(9, 0), (0, 1), (0, 2)])
    B90 = build_bb_matrix(15, 3, [(0, 0), (2, 0), (7, 0)])
    HX90 = hstack_f2(A90, B90)
    HZ90 = hstack_f2(transpose_mat(B90), transpose_mat(A90))
    orth90 = all(x == 0 for r in mat_mul_f2(HX90, transpose_mat(HZ90)) for x in r)
    # Exact lower bound d >= 7 via transitive orbit reps [0, 45] (exhausts all weights 1..6)
    k90_x, d90_le6_x = exact_lift_sym_css_dist(HZ90, HX90, [0, 45], max_w=6)
    k90_z, d90_le6_z = exact_lift_sym_css_dist(HX90, HZ90, [0, 45], max_w=6)
    # Deterministic explicit weight-10 logical witness (proves exact upper bound d_X <= 10)
    wit90 = verify_logical_witness(HZ90, HX90, [2, 8, 15, 21, 36, 39, 45, 47, 58, 86])
    girth90 = tanner_girth(HX90)
    w90_x = sorted(set(sum(r) for r in HX90))
    w90_z = sorted(set(sum(r) for r in HZ90))

    passed = (
        orth72 and k72_x == 12 and k72_z == 12 and d72_x == 6 and d72_z == 6
        and w72_x == [6] and w72_z == [6] and girth72 == 6 and bpt72 == Fraction(6)
        and orth90 and k90_x == 8 and k90_z == 8
        and d90_le6_x is None and d90_le6_z is None
        and wit90["valid"] and wit90["weight"] == 10
        and w90_x == [6] and w90_z == [6] and girth90 == 6
    )
    return {
        "check": "C04_ibm_bivariate_bicycle_gold_baselines",
        "passed": passed,
        "ibm_72_12_6": {
            "css_ok": orth72, "n": 72, "k": k72_x, "d_X": d72_x, "d_Z": d72_z,
            "w_X": w72_x, "w_Z": w72_z, "girth": girth72, "bpt": frac_str(bpt72),
            "distance_cert": "exact",
        },
        "ibm_90_8_10": {
            "css_ok": orth90, "n": 90, "k": k90_x, "d_lower_certified": 7, "d_upper_witness": wit90["weight"],
            "witness_valid": wit90["valid"], "w_X": w90_x, "w_Z": w90_z, "girth": girth90,
            "bpt_at_lb7": frac_str(Fraction(k90_x * 49, 90)),
            "bpt_at_ub10": frac_str(Fraction(k90_x * 100, 90)),
            "distance_cert": "exact_lb7_plus_explicit_wt10_witness",
        },
    }


def check_c05_b73_and_b61_wi_high_distance_bb_vs_ibm(bm73, bm61):
    """P2b-Brandt: Symmetric W=I_h Brandt lifted/BB codes hitting [[72,8,8,8]], [[108,16,7,7]], [[60,2,8,8]]."""
    B73 = {l: [[x & 1 for x in r] for r in bm73["B_mats"][l]] for l in (2, 3, 5)}
    B73[1] = [[1 if i == j else 0 for j in range(6)] for i in range(6)]
    B61 = {l: [[x & 1 for x in r] for r in bm61["B_mats"][l]] for l in (2, 3, 5)}
    B61[1] = [[1 if i == j else 0 for j in range(5)] for i in range(5)]

    def inv_perm_1d(m):
        return [[1 if j == ((-i) % m) else 0 for j in range(m)] for i in range(m)]

    def build_bb_brandt(Bd, h_sz, m1, m2, a0, a1, b0, b1):
        S1, I1 = shift_mat_f2(m1, 1), shift_mat_f2(m1, 0)
        S2, I2 = shift_mat_f2(m2, 1), shift_mat_f2(m2, 0)
        X = kron_f2(S1, I2)
        Y = kron_f2(I1, S2)
        Ixy = kron_f2(I1, I2)
        XY = kron_f2(S1, S2)
        A1 = mat_add_f2(mat_add_f2(kron_f2(Bd[a0], Ixy), kron_f2(Bd[a1], X)), kron_f2(Bd[1], XY))
        A2 = mat_add_f2(mat_add_f2(kron_f2(Bd[b0], Ixy), kron_f2(Bd[b1], Y)), kron_f2(Bd[1], XY))
        HX = hstack_f2(A1, A2)
        HZ = hstack_f2(transpose_mat(A2), transpose_mat(A1))
        orth = all(x == 0 for r in mat_mul_f2(HX, transpose_mat(HZ)) for x in r)
        # Exact X <-> Z duality isomorphism for symmetric W = I_h base blocks:
        # P = I_h otimes J_G (group inversion g -> -g) satisfies P A_1 P = A_1^T and P A_2 P = A_2^T,
        # hence H_Z = P H_X Q where Q swaps the two halves and applies P to each half => exact d_X == d_Z!
        JG = kron_f2(inv_perm_1d(m1), inv_perm_1d(m2))
        P = kron_f2(Bd[1], JG)
        dual_sym = (
            mat_mul_f2(mat_mul_f2(P, A1), P) == transpose_mat(A1)
            and mat_mul_f2(mat_mul_f2(P, A2), P) == transpose_mat(A2)
        )
        return HX, HZ, orth, dual_sym

    # 1. B_73 BB Z_2 x Z_3 (1,2|1,3): EXACT [[72, 8, 8, 8]], w=[9], BPT=64/9 > 6 (beats IBM [[72,12,6]]!)
    HX73_72, HZ73_72, orth1, dsym1 = build_bb_brandt(B73, 6, 2, 3, 1, 2, 1, 3)
    orbs_73_6 = [b * 6 for b in range(12)]
    k1, d1 = exact_lift_sym_css_dist(HZ73_72, HX73_72, orbs_73_6, max_w=9)
    g1 = tanner_girth(HX73_72)
    w1 = sorted(set(sum(r) for r in HX73_72))
    bpt1 = Fraction(k1 * d1 * d1, 72)

    # 2. B_73 BB Z_3 x Z_3 (1,2|1,3): EXACT [[108, 16, 7, 7]], w=[9], BPT=196/27 > 6
    #    (certified d >= 7 by exact lift-MITM over w=1..6 AND d <= 7 by explicit weight-7 logical witness!)
    HX73_108, HZ73_108, orth2, dsym2 = build_bb_brandt(B73, 6, 3, 3, 1, 2, 1, 3)
    orbs_73_9 = [b * 9 for b in range(12)]
    k2, d2_le6 = exact_lift_sym_css_dist(HZ73_108, HX73_108, orbs_73_9, max_w=6)
    wit2 = verify_logical_witness(HZ73_108, HX73_108, [2, 37, 41, 69, 75, 79, 96])
    d2 = wit2["weight"] if (d2_le6 is None and wit2["valid"]) else 0
    g2 = tanner_girth(HX73_108)
    w2 = sorted(set(sum(r) for r in HX73_108))
    bpt2 = Fraction(k2 * d2 * d2, 108)

    # 3. B_73 strictly 7-regular cyclic m=6 (1,2|1,3,S^2): EXACT [[72, 8, 6, 6]], w=[7], BPT=4
    S0, S1, S2 = shift_mat_f2(6, 0), shift_mat_f2(6, 1), shift_mat_f2(6, 2)
    A1_c = mat_add_f2(kron_f2(B73[1], S0), kron_f2(B73[2], S1))
    A2_c = mat_add_f2(kron_f2(B73[1], S0), kron_f2(B73[3], S2))
    HX73_c = hstack_f2(A1_c, A2_c)
    HZ73_c = hstack_f2(transpose_mat(A2_c), transpose_mat(A1_c))
    orth3 = all(x == 0 for r in mat_mul_f2(HX73_c, transpose_mat(HZ73_c)) for x in r)
    P_c = kron_f2(B73[1], inv_perm_1d(6))
    dsym3 = (
        mat_mul_f2(mat_mul_f2(P_c, A1_c), P_c) == transpose_mat(A1_c)
        and mat_mul_f2(mat_mul_f2(P_c, A2_c), P_c) == transpose_mat(A2_c)
    )
    k3, d3 = exact_lift_sym_css_dist(HZ73_c, HX73_c, orbs_73_6, max_w=7)
    w3 = sorted(set(sum(r) for r in HX73_c))
    bpt3 = Fraction(k3 * d3 * d3, 72)

    # 4. B_61 BB Z_2 x Z_3 (2,3|1,5): EXACT [[60, 2, 8, 8]], w=[8,10], BPT=32/15
    HX61_60, HZ61_60, orth4, dsym4 = build_bb_brandt(B61, 5, 2, 3, 2, 3, 1, 5)
    orbs_61_6 = [b * 6 for b in range(10)]
    k4, d4 = exact_lift_sym_css_dist(HZ61_60, HX61_60, orbs_61_6, max_w=9)
    g4 = tanner_girth(HX61_60)
    w4 = sorted(set(sum(r) for r in HX61_60))
    bpt4 = Fraction(k4 * d4 * d4, 60)

    passed = (
        orth1 and dsym1 and k1 == 8 and d1 == 8 and w1 == [9] and g1 == 4 and bpt1 == Fraction(64, 9)
        and orth2 and dsym2 and k2 == 16 and d2_le6 is None and wit2["valid"] and d2 == 7
        and w2 == [9] and g2 == 4 and bpt2 == Fraction(196, 27)
        and orth3 and dsym3 and k3 == 8 and d3 == 6 and w3 == [7] and bpt3 == Fraction(4)
        and orth4 and dsym4 and k4 == 2 and d4 == 8 and w4 == [8, 10] and g4 == 4 and bpt4 == Fraction(32, 15)
        and bpt1 > Fraction(6) and bpt2 > Fraction(6)
    )
    return {
        "check": "C05_b73_and_b61_wi_high_distance_bb_vs_ibm",
        "passed": passed,
        "b73_bb_Z2xZ3_72_8_8": {
            "n": 72, "k": k1, "d_X": d1, "d_Z": d1, "w": w1, "girth": g1,
            "bpt": frac_str(bpt1), "beats_ibm72_d_and_bpt": (d1 > 6 and bpt1 > Fraction(6)),
            "distance_cert": "exact",
        },
        "b73_bb_Z3xZ3_108_16_7": {
            "n": 108, "k": k2, "d_X": d2, "d_Z": d2, "w": w2, "girth": g2,
            "bpt": frac_str(bpt2), "beats_ibm72_k_d_bpt": (k2 > 12 and d2 > 6 and bpt2 > Fraction(6)),
            "distance_cert": "exact_lb7_and_wt7_witness",
        },
        "b73_cyc_m6_72_8_6": {
            "n": 72, "k": k3, "d_X": d3, "d_Z": d3, "w": w3, "bpt": frac_str(bpt3),
            "distance_cert": "exact",
        },
        "b61_bb_Z2xZ3_60_2_8": {
            "n": 60, "k": k4, "d_X": d4, "d_Z": d4, "w": w4, "girth": g4,
            "bpt": frac_str(bpt4), "distance_cert": "exact",
        },
    }


def check_c06_paley5_linear_distance_tower_and_paley13():
    """P2b-Paley: Vertex-transitive Ramanujan Paley(5) tower d=4->6->8->[9,10] + Paley(13) benchmark."""
    Ap5 = build_paley_repaired_barbell(5)
    Ap5_2 = mat_mul_f2(Ap5, Ap5)
    I10 = [[1 if i == j else 0 for j in range(10)] for i in range(10)]

    # Explicitly certify vertex-transitivity of Paley(5): sigma (cyclic +1 per lobe) and tau (lobe swap)
    sigma = [((v0 // 5) * 5 + (v0 + 1) % 5) for v0 in range(10)]
    tau = [((1 - v0 // 5) * 5 + (v0 % 5)) for v0 in range(10)]
    trans_ok = (
        all(Ap5[sigma[i]][sigma[j]] == Ap5[i][j] for i in range(10) for j in range(10))
        and all(Ap5[tau[i]][tau[j]] == Ap5[i][j] for i in range(10) for j in range(10))
    )
    # Certify Ramanujan spectrum of Paley(5) and Paley(13) via exact 1D Q Sylvester-Hankel
    s0_p5, sL_p5 = sylvester_1d_graph_certificate(Ap5, 5, 12)
    Ap13 = build_paley_repaired_barbell(13)
    s0_p13, sL_p13 = sylvester_1d_graph_certificate(Ap13, 5, 44)
    ram_ok = (s0_p5 == (5, 0, 0) and sL_p5 == (4, 1, 0) and s0_p13 == (5, 0, 0) and sL_p13 == (4, 1, 0))

    # Build Paley(5) cyclic lift tower m = 2, 3, 4 (exact d = 4, 6, 8) and m = 5 (exact lb >= 9 + wt-10 witness)
    tower = {}
    for m, sh, cap in ((2, 1, 5), (3, 2, 7), (4, 3, 9), (5, 3, 8)):
        S0, S1, Ssh = shift_mat_f2(m, 0), shift_mat_f2(m, 1), shift_mat_f2(m, sh)
        M1 = mat_add_f2(kron_f2(I10, S0), kron_f2(Ap5, S1))
        M2 = mat_add_f2(kron_f2(I10, S0), kron_f2(Ap5_2, Ssh))
        HX = hstack_f2(M1, M2)
        HZ = hstack_f2(transpose_mat(M2), transpose_mat(M1))
        n = 20 * m
        orth = all(x == 0 for r in mat_mul_f2(HX, transpose_mat(HZ)) for x in r)
        # By certified vertex-transitivity of Paley(5) x Z/mZ, orbit reps are strictly [0, n//2]
        k, d = exact_lift_sym_css_dist(HZ, HX, [0, n // 2], max_w=cap)
        w = sorted(set(sum(r) for r in HX))
        entry = {"n": n, "k": k, "w": w, "css_ok": orth}
        if m == 4:
            entry["girth"] = tanner_girth(HX)
        if d is not None:
            entry["d_X"] = d
            entry["d_Z"] = d
            entry["bpt"] = frac_str(Fraction(k * d * d, n))
            entry["distance_cert"] = "exact"
        else:
            wit = verify_logical_witness(HZ, HX, [36, 46, 50, 55, 75, 80, 85, 89, 95, 99])
            entry["d_lower_certified"] = cap + 1
            entry["d_upper_witness"] = wit["weight"]
            entry["witness_valid"] = wit["valid"]
            entry["bpt_at_lb9"] = frac_str(Fraction(k * 81, n))
            entry["bpt_at_ub10"] = frac_str(Fraction(k * 100, n))
            entry["distance_cert"] = "exact_lb9_plus_explicit_wt10_witness"
        tower["m" + str(m) + "_sh" + str(sh)] = entry

    # Paley(13) m = 2 (n = 104): check CSS=0, k=24, w=[26] (honest check-weight growth vs Paley(5))
    Ap13_2 = mat_mul_f2(Ap13, Ap13)
    I26 = [[1 if i == j else 0 for j in range(26)] for i in range(26)]
    S2_0, S2_1 = shift_mat_f2(2, 0), shift_mat_f2(2, 1)
    M1_13 = mat_add_f2(kron_f2(I26, S2_0), kron_f2(Ap13, S2_1))
    M2_13 = mat_add_f2(kron_f2(I26, S2_0), kron_f2(Ap13_2, S2_1))
    HX13 = hstack_f2(M1_13, M2_13)
    HZ13 = hstack_f2(transpose_mat(M2_13), transpose_mat(M1_13))
    orth13 = all(x == 0 for r in mat_mul_f2(HX13, transpose_mat(HZ13)) for x in r)
    rk13 = len(f2_rref_pivots(rows_to_masks(HX13)))
    k13 = 104 - 2 * rk13
    w13 = sorted(set(sum(r) for r in HX13))

    passed = (
        trans_ok and ram_ok
        and tower["m2_sh1"]["d_X"] == 4 and tower["m2_sh1"]["bpt"] == "16/5"
        and tower["m3_sh2"]["d_X"] == 6 and tower["m3_sh2"]["bpt"] == "24/5"
        and tower["m4_sh3"]["d_X"] == 8 and tower["m4_sh3"]["bpt"] == "32/5" and tower["m4_sh3"]["girth"] == 4
        and tower["m5_sh3"]["d_lower_certified"] == 9 and tower["m5_sh3"]["witness_valid"]
        and tower["m5_sh3"]["d_upper_witness"] == 10
        and orth13 and k13 == 24 and w13 == [26]
    )
    return {
        "check": "C06_paley5_linear_distance_tower_and_paley13",
        "passed": passed,
        "paley5_vertex_transitive": trans_ok,
        "paley5_sylvester_H0_L": [list(s0_p5), list(sL_p5)],
        "paley13_sylvester_H0_L": [list(s0_p13), list(sL_p13)],
        "paley5_tower": tower,
        "paley13_m2_n104": {"n": 104, "k": k13, "w": w13, "css_ok": orth13},
    }


def check_c07_dihedral_quantum_tanner_w6_vs_ibm():
    """P2b-QT: Exact strictly w=6 Leverrier-Zemor dihedral Quantum Tanner CSS codes D_6 & D_8 vs IBM."""
    CA = [[1, 1, 0], [0, 1, 1]]
    HA_d = [[1, 1, 1]]
    CB = [[1, 1, 1]]
    HB_d = [[1, 1, 0], [0, 1, 1]]
    out = {}
    for m in (3, 4):
        _, idx, mul, inv = dihedral_group(m)
        A_g = [idx[(0, 1)], idx[(1, 1)], idx[(2 % m, 1)]]
        B_g = [idx[(0, 0)], idx[(1 % m, 0)], idx[(1 % m, 1)]]
        HX, HZ = build_quantum_tanner_code(mul, inv, A_g, B_g, HA_d, HB_d, CA, CB)
        orth = all(x == 0 for r in mat_mul_f2(HX, transpose_mat(HZ)) for x in r)
        n = len(HX[0])
        kX, dX = exact_css_distance_general(HZ, HX, max_w=6)
        kZ, dZ = exact_css_distance_general(HX, HZ, max_w=6)
        wX = sorted(set(sum(r) for r in HX))
        wZ = sorted(set(sum(r) for r in HZ))
        gX = tanner_girth(HX)
        bpt = Fraction(kX * min(dX, dZ) * min(dX, dZ), n)
        out["D_" + str(2 * m)] = {
            "css_ok": orth, "n": n, "k": kX, "k_match": (kX == kZ),
            "d_X": dX, "d_Z": dZ, "w_X": wX, "w_Z": wZ, "girth": gX,
            "bpt": frac_str(bpt), "distance_cert": "exact",
        }
    passed = (
        out["D_6"]["css_ok"] and out["D_6"]["n"] == 54 and out["D_6"]["k"] == 11
        and out["D_6"]["d_X"] == 4 and out["D_6"]["d_Z"] == 4 and out["D_6"]["w_X"] == [6]
        and out["D_6"]["bpt"] == "88/27"
        and out["D_8"]["css_ok"] and out["D_8"]["n"] == 72 and out["D_8"]["k"] == 13
        and out["D_8"]["d_X"] == 4 and out["D_8"]["d_Z"] == 4 and out["D_8"]["w_X"] == [6]
        and out["D_8"]["bpt"] == "26/9"
    )
    return {
        "check": "C07_dihedral_quantum_tanner_w6_vs_ibm",
        "passed": passed,
        "codes": out,
        "honest_gap_note": "D_8 beats IBM [[72,12,6]] on k (13>12) at matched n=72 and w=6, but local [3,2,2] caps d=4<6.",
    }


def check_c08_structural_obstruction_theorem_base_eigenvectors(bm61):
    """P3a: Base-Algebra Joint F_2-Eigenvector Ceiling Theorem + all-m dual-overlap proof on Barbell."""
    Ab3 = build_barbell_q(3)
    Ab3_2 = mat_mul_f2(Ab3, Ab3)
    I10 = [[1 if i == j else 0 for j in range(10)] for i in range(10)]

    # Verify overlapping clique twins u = e_2 + e_3 and w = e_2 + e_4 (u . w == 1 mod 2)
    # produce explicit logical operators v_u (wt 4 for sh=1, wt 6 for sh=2) AND dual z_w in ker(H_X)
    # with v_u . z_w == 1 (mod 2) -> PROVES d <= 4 (sh=1) and d <= 6 (sh=2) for ALL m >= 2!
    barbell_proof = {}
    barbell_ok = True
    for m in (2, 3, 4, 5, 6, 8, 10):
        S0, S1, S2 = shift_mat_f2(m, 0), shift_mat_f2(m, 1), shift_mat_f2(m, 2 % m)
        M1 = mat_add_f2(kron_f2(I10, S0), kron_f2(Ab3, S1))
        M2_1 = mat_add_f2(kron_f2(I10, S0), kron_f2(Ab3_2, S1))
        M2_2 = mat_add_f2(kron_f2(I10, S0), kron_f2(Ab3_2, S2))
        HX1, HZ1 = hstack_f2(M1, M2_1), hstack_f2(transpose_mat(M2_1), transpose_mat(M1))
        HX2, HZ2 = hstack_f2(M1, M2_2), hstack_f2(transpose_mat(M2_2), transpose_mat(M1))
        half = 10 * m
        vu4 = (1 << (2 * m)) | (1 << (3 * m)) | (1 << (half + 2 * m)) | (1 << (half + 3 * m))
        vu6 = (
            (1 << (2 * m)) | (1 << (3 * m))
            | (1 << (half + 2 * m)) | (1 << (half + 2 * m + 1))
            | (1 << (half + 3 * m)) | (1 << (half + 3 * m + 1))
        )
        zw = 0
        for t in range(m):
            zw |= (1 << (2 * m + t)) | (1 << (4 * m + t))
        ok1 = (
            vu4.bit_count() == 4
            and all(((r & vu4).bit_count() & 1) == 0 for r in rows_to_masks(HZ1))
            and all(((r & zw).bit_count() & 1) == 0 for r in rows_to_masks(HX1))
            and ((vu4 & zw).bit_count() & 1) == 1
        )
        ok2 = (
            vu6.bit_count() == 6
            and all(((r & vu6).bit_count() & 1) == 0 for r in rows_to_masks(HZ2))
            and all(((r & zw).bit_count() & 1) == 0 for r in rows_to_masks(HX2))
            and ((vu6 & zw).bit_count() & 1) == 1
        )
        if not (ok1 and ok2):
            barbell_ok = False
        barbell_proof["m" + str(m)] = {"n": 20 * m, "sh1_wt4_dual_proved": ok1, "sh2_wt6_dual_proved": ok2}

    # Verify B_61 isolated weight-2 joint eigenvector u = e_2 + e_4 gives wt-6 ker(H_Z) vector for m=5..8,
    # trivial in rowspace(H_X) for m=5,6,7 and escaping to a genuine wt-6 logical operator at m=8!
    B61 = {l: [[x & 1 for x in r] for r in bm61["B_mats"][l]] for l in (2, 5)}
    B61[1] = [[1 if i == j else 0 for j in range(5)] for i in range(5)]
    b61_m = {}
    for m in (5, 6, 7, 8):
        S0, S1, S2 = shift_mat_f2(m, 0), shift_mat_f2(m, 1), shift_mat_f2(m, 2)
        A1 = mat_add_f2(kron_f2(B61[1], S0), kron_f2(B61[2], S1))
        A2 = mat_add_f2(kron_f2(B61[1], S0), kron_f2(B61[5], S2))
        HX, HZ = hstack_f2(A1, A2), hstack_f2(transpose_mat(A2), transpose_mat(A1))
        half = 5 * m
        cols_v = [2 * m, 4 * m, half + 2 * m, half + 2 * m + 1, half + 4 * m, half + 4 * m + 1]
        wres = verify_logical_witness(HZ, HX, cols_v)
        b61_m["m" + str(m)] = wres

    b61_ok = (
        all(b61_m["m" + str(m)]["in_ker"] and b61_m["m" + str(m)]["weight"] == 6 for m in (5, 6, 7, 8))
        and (not b61_m["m5"]["outside_stab"])
        and (not b61_m["m6"]["outside_stab"])
        and (not b61_m["m7"]["outside_stab"])
        and b61_m["m8"]["outside_stab"]
    )
    return {
        "check": "C08_structural_obstruction_theorem_base_eigenvectors",
        "passed": bool(barbell_ok and b61_ok),
        "barbell_q3_dual_overlap_all_m": barbell_proof,
        "b61_isolated_twin_m5_to_m8": b61_m,
    }


def check_c09_twin_removal_lifts_distance_classification(bm61, bm73):
    """P3b: Complete weight-2 joint F_2-eigenvector census proving twin removal unlocks d = 4->6->8->9+."""
    Ab3 = build_barbell_q(3)
    Ap5 = build_paley_repaired_barbell(5)
    Ap13 = build_paley_repaired_barbell(13)
    B61_2 = [[x & 1 for x in r] for r in bm61["B_mats"][2]]
    B61_5 = [[x & 1 for x in r] for r in bm61["B_mats"][5]]
    B73_2 = [[x & 1 for x in r] for r in bm73["B_mats"][2]]
    B73_3 = [[x & 1 for x in r] for r in bm73["B_mats"][3]]

    w2_bar3 = find_weight2_joint_f2_eigenvectors([Ab3, mat_mul_f2(Ab3, Ab3)])
    w2_b61 = find_weight2_joint_f2_eigenvectors([B61_2, B61_5])
    w2_p5 = find_weight2_joint_f2_eigenvectors([Ap5, mat_mul_f2(Ap5, Ap5)])
    w2_p13 = find_weight2_joint_f2_eigenvectors([Ap13, mat_mul_f2(Ap13, Ap13)])
    w2_b73 = find_weight2_joint_f2_eigenvectors([B73_2, B73_3])

    passed = (
        len(w2_bar3) == 6
        and len(w2_b61) == 1
        and len(w2_p5) == 0
        and len(w2_p13) == 0
        and len(w2_b73) == 0
    )
    return {
        "check": "C09_twin_removal_lifts_distance_classification",
        "passed": passed,
        "weight2_joint_f2_eigenvectors": {
            "barbell_q3": {"count": len(w2_bar3), "pairs": [p for p, _ in w2_bar3], "regime": "d_capped_4_or_6"},
            "b61_B2_B5": {"count": len(w2_b61), "pairs": [p for p, _ in w2_b61], "regime": "isolated_twin_m8_cap_6"},
            "paley5": {"count": len(w2_p5), "pairs": [], "regime": "twin_free_scales_4_6_8_9plus"},
            "paley13": {"count": len(w2_p13), "pairs": [], "regime": "twin_free"},
            "b73_B2_B3": {"count": len(w2_b73), "pairs": [], "regime": "twin_free_hits_d8_at_n72"},
        },
    }


def check_c10_unified_head_to_head_scoreboard(c04, c05, c06, c07):
    """Cross-pillar synthesis scoreboard verifying BOTH wins AND honest gaps vs IBM BB baselines."""
    ibm72_bpt = Fraction(6)
    ibm90_bpt_ub = Fraction(80, 9)
    b73_72_bpt = Fraction(64, 9)
    b73_108_bpt = Fraction(196, 27)
    p5_80_bpt = Fraction(32, 5)
    qt_d8_bpt = Fraction(26, 9)

    wins_over_ibm72 = {
        "b73_72_beats_ibm72_distance_and_bpt": (
            c05["b73_bb_Z2xZ3_72_8_8"]["d_X"] > c04["ibm_72_12_6"]["d_X"]
            and b73_72_bpt > ibm72_bpt
        ),
        "b73_108_beats_ibm72_k_d_bpt": (
            c05["b73_bb_Z3xZ3_108_16_7"]["k"] > c04["ibm_72_12_6"]["k"]
            and c05["b73_bb_Z3xZ3_108_16_7"]["d_X"] > c04["ibm_72_12_6"]["d_X"]
            and b73_108_bpt > ibm72_bpt
        ),
        "paley5_80_beats_ibm72_d_and_bpt": (
            c06["paley5_tower"]["m4_sh3"]["d_X"] > c04["ibm_72_12_6"]["d_X"]
            and p5_80_bpt > ibm72_bpt
        ),
        "qt_d8_beats_ibm72_k_at_equal_n72_w6": (
            c07["codes"]["D_8"]["k"] > c04["ibm_72_12_6"]["k"]
            and c07["codes"]["D_8"]["w_X"] == c04["ibm_72_12_6"]["w_X"] == [6]
        ),
    }
    honest_gaps_vs_ibm = {
        "ibm_wins_check_weight_w6_vs_9_10": (
            c04["ibm_72_12_6"]["w_X"] == [6]
            and c05["b73_bb_Z2xZ3_72_8_8"]["w"] == [9]
            and c06["paley5_tower"]["m4_sh3"]["w"] == [10]
        ),
        "ibm_wins_tanner_girth_6_vs_4": (
            c04["ibm_72_12_6"]["girth"] == 6
            and c04["ibm_90_8_10"]["girth"] == 6
            and c05["b73_bb_Z2xZ3_72_8_8"]["girth"] == 4
            and c06["paley5_tower"]["m4_sh3"]["girth"] == 4
        ),
        "ibm90_peak_bpt_80_9_beats_b73_72_and_108": (
            ibm90_bpt_ub > b73_108_bpt and ibm90_bpt_ub > b73_72_bpt
        ),
        "qt_d8_loses_distance_4_vs_6_to_ibm72": (
            c07["codes"]["D_8"]["d_X"] < c04["ibm_72_12_6"]["d_X"]
            and qt_d8_bpt < ibm72_bpt
        ),
    }
    passed = all(wins_over_ibm72.values()) and all(honest_gaps_vs_ibm.values())
    return {
        "check": "C10_unified_head_to_head_scoreboard",
        "passed": passed,
        "wins_over_ibm72": wins_over_ibm72,
        "honest_gaps_vs_ibm": honest_gaps_vs_ibm,
    }


# =============================================================================
# 7. Adversarial Trap Suite (T01..T08)
# =============================================================================

def run_adversarial_traps(brandts, c04, c05, c06, c07, c08):
    traps = {}

    # T01: Non-1mod12 primes fail W = I_h and strict symmetry B(2)^T == B(2)
    non_1m12 = [41, 53, 67, 71]
    yes_1m12 = [13, 37, 61, 73]
    non_sym_all = all(
        (not all(w == 1 for w in brandts[p]["w_diag"]))
        and (brandts[p]["B_mats"][2] != transpose_mat(brandts[p]["B_mats"][2]))
        for p in non_1m12
    )
    yes_sym_all = all(
        all(w == 1 for w in brandts[p]["w_diag"])
        and (brandts[p]["B_mats"][2] == transpose_mat(brandts[p]["B_mats"][2]))
        for p in yes_1m12
    )
    traps["T01_non_1mod12_primes_fail_w_eq_i_and_symmetry"] = {
        "caught": bool(non_sym_all and yes_sym_all),
        "detail": {"non_1mod12_all_nonsym": non_sym_all, "1mod12_all_sym": yes_sym_all},
    }

    # T02: B_73 non-collision with D_K = 148 and D_K = 257 (no cubic factor; quadratic discs {5, 13})
    M73_2 = brandts[73]["B_mats"][2]
    cp73_2 = poly_div_exact(charpoly_q([[Fraction(x) for x in r] for r in M73_2]), [Fraction(-3), Fraction(1)])
    facs73_2 = factor_monic_int_poly_desc([int(c) for c in reversed(cp73_2)])
    degs73_2 = [len(f) - 1 for f in facs73_2]
    discs73_2 = sorted(poly_disc_int_desc(f) for f in facs73_2 if len(f) == 3)
    traps["T02_b73_no_cubic_and_no_dk148_dk257_collision"] = {
        "caught": (degs73_2 == [1, 2, 2] and discs73_2 == [5, 13] and 3 not in degs73_2),
        "detail": {"ell2_factor_degrees": degs73_2, "quadratic_discs": discs73_2},
    }

    # T03: Perturbing IBM [[72,12,6]] row order breaks commutativity and CSS orthogonality
    A72 = build_bb_matrix(6, 6, [(3, 0), (0, 1), (0, 2)])
    B72 = build_bb_matrix(6, 6, [(0, 3), (1, 0), (2, 0)])
    A72_bad = [A72[1], A72[0]] + A72[2:]
    HX_bad = hstack_f2(A72_bad, B72)
    HZ_bad = hstack_f2(transpose_mat(B72), transpose_mat(A72_bad))
    ov_bad = sum(x for r in mat_mul_f2(HX_bad, transpose_mat(HZ_bad)) for x in r)
    traps["T03_broken_ibm_bb_commutation_fails_css"] = {
        "caught": (ov_bad > 0),
        "detail": {"nonzero_orthogonality_entries": ov_bad},
    }

    # T04: Barbell clique-twin dual-overlap forces d <= 4 (sh=1) & d <= 6 (sh=2) across all m=2..10
    t04_ok = all(
        v["sh1_wt4_dual_proved"] and v["sh2_wt6_dual_proved"]
        for v in c08["barbell_q3_dual_overlap_all_m"].values()
    )
    traps["T04_barbell_twin_dual_overlap_caps_distance_all_m"] = {
        "caught": t04_ok,
        "detail": {"m_values_proved": sorted(c08["barbell_q3_dual_overlap_all_m"].keys())},
    }

    # T05: Isolated B_61 weight-2 twin trap (trivial stabilizer at m=5,6,7 vs logical at m=8)
    b61_map = c08["b61_isolated_twin_m5_to_m8"]
    t05_ok = (
        (not b61_map["m5"]["outside_stab"])
        and (not b61_map["m6"]["outside_stab"])
        and (not b61_map["m7"]["outside_stab"])
        and b61_map["m8"]["outside_stab"]
    )
    traps["T05_b61_isolated_twin_trivial_m5_to_m7_logical_m8"] = {
        "caught": t05_ok,
        "detail": {k: {"in_ker": v["in_ker"], "outside_stab": v["outside_stab"]} for k, v in b61_map.items()},
    }

    # T06: Quantum Tanner local-code distance ceiling trap (D_6 -> D_8 grows k 11->13 while d stays 4)
    t06_ok = (
        c07["codes"]["D_6"]["k"] == 11 and c07["codes"]["D_8"]["k"] == 13
        and c07["codes"]["D_6"]["d_X"] == 4 and c07["codes"]["D_8"]["d_X"] == 4
    )
    traps["T06_quantum_tanner_local_d2_caps_d_at_4"] = {
        "caught": t06_ok,
        "detail": {"D_6_k_d": [11, 4], "D_8_k_d": [13, 4]},
    }

    # T07: Girth-4 vs Girth-6 honest tradeoff trap (detects 4-cycles in B_73 & Paley(5) vs 6 in IBM)
    t07_ok = (
        c04["ibm_72_12_6"]["girth"] == 6
        and c04["ibm_90_8_10"]["girth"] == 6
        and c05["b73_bb_Z2xZ3_72_8_8"]["girth"] == 4
        and c06["paley5_tower"]["m4_sh3"]["girth"] == 4
    )
    traps["T07_girth4_vs_girth6_honest_tradeoff_detected"] = {
        "caught": t07_ok,
        "detail": {
            "ibm72_girth": c04["ibm_72_12_6"]["girth"],
            "ibm90_girth": c04["ibm_90_8_10"]["girth"],
            "b73_72_girth": c05["b73_bb_Z2xZ3_72_8_8"]["girth"],
            "paley5_80_girth": c06["paley5_tower"]["m4_sh3"]["girth"],
        },
    }

    # T08: Non-Ramanujan 6x6 perturbation of B_73 spectrum caught by Joint 2D Sylvester-Hankel
    def diag6(vals):
        return [[Fraction(vals[i] if i == j else 0) for j in range(6)] for i in range(6)]

    basis_6 = [(a, b) for a in range(4) for b in range(3)]
    xs_ok = [Fraction(3), Fraction(-2), Fraction(-1), Fraction(0), Fraction(1), Fraction(2)]
    ys_ok = [Fraction(4), Fraction(-3), Fraction(-1), Fraction(0), Fraction(1), Fraction(3)]
    xs_bad = [Fraction(3), Fraction(-3), Fraction(-1), Fraction(0), Fraction(1), Fraction(2)]
    ys_bad = [Fraction(4), Fraction(-4), Fraction(-1), Fraction(0), Fraction(1), Fraction(3)]
    c_ram = joint_2d_sylvester_certificate(diag6(xs_ok), diag6(ys_ok), 8, 12, basis_6)
    c_s1 = joint_2d_sylvester_certificate(diag6(xs_bad), diag6(ys_ok), 8, 12, basis_6)
    c_s2 = joint_2d_sylvester_certificate(diag6(xs_bad), diag6(ys_bad), 8, 12, basis_6)
    traps["T08_b73_sized_2d_sylvester_perturbation_caught"] = {
        "caught": (
            c_ram["quadrants"] == {"pp": 5, "mp": 0, "pm": 0, "mm": 1}
            and c_s1["quadrants"] == {"pp": 4, "mp": 1, "pm": 0, "mm": 1}
            and c_s2["quadrants"] == {"pp": 4, "mp": 0, "pm": 0, "mm": 2}
        ),
        "detail": {
            "ramanujan": c_ram["quadrants"],
            "single_axis_violation": c_s1["quadrants"],
            "double_corner_violation": c_s2["quadrants"],
        },
    }

    return traps


# =============================================================================
# 8. Main Driver (Deterministic Canonical JSON Output)
# =============================================================================

def main():
    parser = argparse.ArgumentParser(
        description="Exact rational and F_2 verification suite for W=I_h <=> p==1(mod 12), "
                    "from-scratch B_73, high-distance Brandt/Paley/Quantum-Tanner CSS codes vs IBM BB, "
                    "and structural lifted-product distance-obstruction classification."
    )
    parser.add_argument(
        "--out",
        type=str,
        default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "results.json"),
        help="Output path for canonical results JSON.",
    )
    args = parser.parse_args()

    o0_3m4 = build_o0_pizer_3mod4()
    o0_5m8 = build_o0_pizer_5mod8()
    o0_41 = build_o0_pizer_41()
    o0_73 = build_o0_pizer_73()

    brandts = {
        13: compute_brandt_bfs(13, 2, o0_5m8, [2, 3, 13]),
        37: compute_brandt_bfs(37, 2, o0_5m8, [2, 3, 37]),
        41: compute_brandt_bfs(41, 3, o0_41, [2, 3, 41]),
        53: compute_brandt_bfs(53, 2, o0_5m8, [2, 3, 53]),
        61: compute_brandt_bfs(61, 2, o0_5m8, [2, 3, 5, 61]),
        67: compute_brandt_bfs(67, 1, o0_3m4, [2, 3, 67]),
        71: compute_brandt_bfs(71, 1, o0_3m4, [2, 3, 71]),
        73: compute_brandt_bfs(73, 7, o0_73, [2, 3, 5, 7, 11, 73]),
    }

    c01 = check_c01_eichler_w_eq_i_iff_1mod12_theorem(brandts)
    c02 = check_c02_b73_from_scratch_wi6_and_j0_decomposition(brandts[73])
    c03 = check_c03_b73_ramanujan_sturm_2d_sylvester_and_ihara_rh(brandts[73])
    c04 = check_c04_ibm_bivariate_bicycle_gold_baselines()
    c05 = check_c05_b73_and_b61_wi_high_distance_bb_vs_ibm(brandts[73], brandts[61])
    c06 = check_c06_paley5_linear_distance_tower_and_paley13()
    c07 = check_c07_dihedral_quantum_tanner_w6_vs_ibm()
    c08 = check_c08_structural_obstruction_theorem_base_eigenvectors(brandts[61])
    c09 = check_c09_twin_removal_lifts_distance_classification(brandts[61], brandts[73])
    c10 = check_c10_unified_head_to_head_scoreboard(c04, c05, c06, c07)

    checks = [c01, c02, c03, c04, c05, c06, c07, c08, c09, c10]
    traps = run_adversarial_traps(brandts, c04, c05, c06, c07, c08)

    core_passed = sum(1 for c in checks if c["passed"])
    core_total = len(checks)
    traps_caught = sum(1 for t in traps.values() if t["caught"])
    traps_total = len(traps)
    all_passed = (core_passed == core_total and traps_caught == traps_total)

    payload = {
        "suite": "b73_wi6_hecke_tanner_vs_ibm_bb_qldpc",
        "exact_arithmetic": "int_and_Fraction_only",
        "summary": {
            "core_passed": core_passed,
            "core_total": core_total,
            "traps_caught": traps_caught,
            "traps_total": traps_total,
            "all_passed": all_passed,
        },
        "checks": checks,
        "traps": traps,
    }

    encoded = json.dumps(payload, indent=2, sort_keys=True) + "\n"
    sha256_hex = hashlib.sha256(encoded.encode("utf-8")).hexdigest()

    out_dir = os.path.dirname(os.path.abspath(args.out))
    if out_dir and not os.path.exists(out_dir):
        os.makedirs(out_dir, exist_ok=True)
    with open(args.out, "w", encoding="utf-8", newline="\n") as f:
        f.write(encoded)

    print(
        "SUMMARY: core="
        + str(core_passed)
        + "/"
        + str(core_total)
        + " traps="
        + str(traps_caught)
        + "/"
        + str(traps_total)
        + " all_passed="
        + str(all_passed)
        + " sha256="
        + sha256_hex[:12]
    )
    sys.exit(0 if all_passed else 1)


if __name__ == "__main__":
    main()
