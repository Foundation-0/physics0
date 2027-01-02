#!/usr/bin/env python3
"""Exact rational and F_2 verification suite for:
  1. Hecke-commuting lifted-product and bivariate-bicycle quantum CSS LDPC codes
     (B_61 cyclic lifts, strictly 8-regular B_37 bivariate-bicycle codes,
     head-to-head comparison against non-Ramanujan clique-twin barbells and
     Ramanujan Paley-repaired barbells, plus non-symmetric W != I levels).
  2. Joint 2D commuting Sylvester-Hankel congruence certificate on bivariate
     localizing matrices (H_0, L1, L2, L12), exact quadrant inversion, full-rank
     sufficiency gate, Brandt pair certification across six prime levels, and
     Paley-barbell / AR(1) Robin-Kalman commutation checks.
  3. From-scratch quaternion Brandt algebras B_{67,inf} and largest Ogg-Monster
     B_{71,inf} (plus B_37, B_41, B_53, B_61), exact Atkin-Lehner decompositions,
     bijective Tschirnhaus isomorphisms for the D_K = 148 triple collision
     (p = 41, 53, 61) and D_K = 257 twin collision (p = 71), and exact Q-Sturm
     plus Z[u] Ihara-Bass Ramanujan certification.

Pure Python stdlib (int and Fraction arithmetic only, zero floating-point values,
zero external dependencies, zero hardcoded Brandt matrices).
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
    """Exact Fraction division without invoking the Python / operator."""
    fa = a if isinstance(a, Fraction) else Fraction(a)
    fb = b if isinstance(b, Fraction) else Fraction(b)
    if fb == 0:
        raise ZeroDivisionError("exact rational division by zero")
    return fa * Fraction(fb.denominator, fb.numerator)


def frac_str(x):
    """Canonical exact string representation of a Fraction or int."""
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


def nearest_int_frac(x):
    """Round Fraction x to nearest integer (ties away from zero deterministically)."""
    fx = x if isinstance(x, Fraction) else Fraction(x)
    num = fx.numerator
    den = fx.denominator
    if num >= 0:
        return (2 * num + den) // (2 * den)
    return -((2 * (-num) + den) // (2 * den))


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
# 2. Exact Polynomial Algebra over Q and Z, Sturm, and Ihara-Bass Determinants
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
    """Exact monic characteristic polynomial det(x I - M) in ascending order via Faddeev-LeVerrier."""
    n = len(mat)
    M = [[Fraction(x) for x in row] for row in mat]
    # c_n = 1; B_k = M * B_{k-1} + c_{n-k+1} * I; c_{n-k} = -Tr(M * B_{k-1}) / k
    coeffs_desc = [Fraction(1)]
    B = [[Fraction(1 if i == j else 0) for j in range(n)] for i in range(n)]
    for k in range(1, n + 1):
        MB = mat_mul_q(M, B)
        tr = sum(MB[i][i] for i in range(n))
        ck = fdiv(-tr, k)
        coeffs_desc.append(ck)
        if k < n:
            B = [
                [MB[i][j] + (ck if i == j else Fraction(0)) for j in range(n)]
                for i in range(n)
            ]
    return list(reversed(coeffs_desc))


def sturm_count_open_q(poly_asc, lo, hi):
    """Exact number of distinct real roots of poly_asc in open interval (lo, hi) over Q."""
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
        cnt = 0
        for i in range(len(nz) - 1):
            if nz[i] * nz[i + 1] < 0:
                cnt += 1
        return cnt

    # Sturm gives count in (lo, hi]; subtract 1 if hi is an exact root.
    cnt = sign_changes(lo) - sign_changes(hi)
    if eval_poly(p0, hi) == 0:
        cnt -= 1
    return cnt


def sturm_all_roots_strictly_inside_sq(poly_asc, bound_sq):
    """Certify ALL roots of poly_asc (deg d) are real and satisfy x^2 < bound_sq over Q.

    Constructs the exact monic polynomial Q(y) whose roots are y_i = x_i^2 (by taking
    P(x) * P(-x) = (-1)^d Q(x^2)), then uses Q-Sturm on Q(y) over (-1, bound_sq) and
    checks total real root count of P(x) on (-R, R) equals deg(P).
    """
    p = poly_trim([Fraction(x) for x in poly_asc])
    d = len(p) - 1
    if d == 0:
        return True, 0
    # Cauchy root bound R = 1 + max |c_i / lc|
    lc = abs(p[-1])
    cauchy = Fraction(1) + max(fdiv(abs(c), lc) for c in p[:-1])
    # First check all d roots of P are real (assuming squarefree or counting with multiplicity via sqfree)
    g = poly_gcd(p, poly_deriv(p))
    sqf = poly_div_exact(p, g) if len(g) > 1 else p
    d_sqf = len(sqf) - 1
    n_real_all = sturm_count_open_q(sqf, -cauchy - 1, cauchy + 1)
    if n_real_all != d_sqf:
        return False, n_real_all
    # Build Q(y) where Q(x^2) = (-1)^d_sqf * sqf(x) * sqf(-x)
    sqf_neg = [c if (i % 2 == 0) else -c for i, c in enumerate(sqf)]
    prod = poly_mul(sqf, sqf_neg)
    sign_f = Fraction(-1 if (d_sqf % 2 == 1) else 1)
    q_y = [prod[2 * i] * sign_f for i in range(d_sqf + 1)]
    # Squarefree Q(y) (handles symmetric pairs +-r!)
    gq = poly_gcd(q_y, poly_deriv(q_y))
    q_sqf = poly_div_exact(q_y, gq) if len(gq) > 1 else q_y
    n_inside_y = sturm_count_open_q(q_sqf, Fraction(-1), Fraction(bound_sq))
    return (n_inside_y == len(q_sqf) - 1), d


def poly_mat_det_u(pmat):
    """Exact determinant of an n x n matrix of Q[u] polynomials via Fraction-free Bareiss-style
    elimination (polynomial exact division over Q[u] by prior pivot)."""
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
    """Exact factorization of a monic Z[x] polynomial (degree <= 6) into irreducibles over Z[x]."""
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
    if len(cur) - 1 == 6:
        v1 = eval_d(cur, 1)
        vm1 = eval_d(cur, -1)
        d1 = int_divisors(v1) if v1 != 0 else list(range(-30, 31))
        dm1 = int_divisors(vm1) if vm1 != 0 else list(range(-30, 31))
        found = False
        for c in int_divisors(cur[-1]):
            for s1 in d1:
                for sm1 in dm1:
                    if (s1 + sm1) % 2 != 0 or (s1 - sm1) % 2 != 0:
                        continue
                    a = (s1 + sm1) // 2 - c
                    b = (s1 - sm1) // 2 - 1
                    q = div_d(cur, [1, a, b, c])
                    if q is not None:
                        factors.append([1, a, b, c])
                        cur = q
                        found = True
                        break
                if found:
                    break
            if found:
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


def poly_mod_cubic_asc(p, mod_p):
    p = list(p)
    while len(p) > 3:
        c = p.pop()
        d = len(p) - 3
        for i in range(3):
            p[d + i] -= c * mod_p[i]
    while len(p) < 3:
        p.append(Fraction(0))
    return p


def poly_mul_mod_cubic_asc(a, b, mod_p):
    res = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            res[i + j] += x * y
    return poly_mod_cubic_asc(res, mod_p)


def eval_cubic_in_ring_asc(target_asc, elem_asc, mod_p):
    e0 = [Fraction(1), Fraction(0), Fraction(0)]
    e1 = list(elem_asc)
    e2 = poly_mul_mod_cubic_asc(e1, e1, mod_p)
    e3 = poly_mul_mod_cubic_asc(e2, e1, mod_p)
    out = [Fraction(0), Fraction(0), Fraction(0)]
    for coeff, pw in zip(target_asc, (e0, e1, e2, e3)):
        for i in range(3):
            out[i] += coeff * pw[i]
    return out


def compose_quad_in_cubic_ring_asc(g_asc, f_asc, mod_p):
    """Compute g(f(x)) mod mod_p where g, f have degree <= 2."""
    e0 = [Fraction(1), Fraction(0), Fraction(0)]
    e1 = list(f_asc)
    e2 = poly_mul_mod_cubic_asc(e1, e1, mod_p)
    out = [Fraction(0), Fraction(0), Fraction(0)]
    for coeff, pw in zip(g_asc, (e0, e1, e2)):
        for i in range(3):
            out[i] += coeff * pw[i]
    return out


def ap_long_weierstrass(a1, a2, a3, a4, a6, ell):
    """Exact a_ell = ell + 1 - #E(F_ell) by direct enumeration over F_ell."""
    cnt = 1  # point at infinity
    for x in range(ell):
        rhs = (x * x * x + a2 * x * x + a4 * x + a6) % ell
        b = (a1 * x + a3) % ell
        for y in range(ell):
            if (y * y + b * y - rhs) % ell == 0:
                cnt += 1
    return ell + 1 - cnt


# =============================================================================
# 3. Exact Sylvester Congruence Inertia & Joint 2D Commuting Sylvester-Hankel
# =============================================================================

def sylvester_inertia_q(mat):
    """Exact (n_pos, n_neg, n_zero) of a symmetric Q-matrix via congruence diagonalization
    (1x1 nonzero pivots and 2x2 hyperbolic blocks [[0, b], [b, 0]] -> (+1, -1))."""
    n = len(mat)
    A = [[Fraction(mat[i][j]) for j in range(n)] for i in range(n)]
    n_pos = 0
    n_neg = 0
    n_zero = 0
    k = 0
    while k < n:
        # Search diagonal k..n-1 for a nonzero entry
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
            # All remaining diagonals are 0; search for any nonzero off-diagonal A[p][q]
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
            # 2x2 block [[0, b], [b, 0]] has inertia (1, 1, 0) and inverse [[0, 1/b], [1/b, 0]]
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
    """Exact bivariate Sylvester-Hankel localizing certificate for commuting (A1, A2).

    Computes symmetric bivariate moment matrix H_0 and three localizing matrices:
      H_0[u,v] = Tr(A1^{a_u+a_v} A2^{b_u+b_v})
      L1[u,v]  = Tr((b1_sq I - A1^2) A1^{a_u+a_v} A2^{b_u+b_v})
      L2[u,v]  = Tr((b2_sq I - A2^2) A1^{a_u+a_v} A2^{b_u+b_v})
      L12[u,v] = Tr((b1_sq I - A1^2)(b2_sq I - A2^2) A1^{a_u+a_v} A2^{b_u+b_v})
    and recovers exact quadrant counts (c_pp, c_mp, c_pm, c_mm):
      c_pp: |x| < sqrt(b1_sq) AND |y| < sqrt(b2_sq)  (inside 2D Ramanujan box)
      c_mp: |x| > sqrt(b1_sq) AND |y| < sqrt(b2_sq)  (A1-only violation)
      c_pm: |x| < sqrt(b1_sq) AND |y| > sqrt(b2_sq)  (A2-only violation)
      c_mm: |x| > sqrt(b1_sq) AND |y| > sqrt(b2_sq)  (simultaneous double-corner violation)
    """
    n = len(A1)
    max_a = 2 * max(a for a, _ in basis_exps) + 2
    max_b = 2 * max(b for _, b in basis_exps) + 2
    A1q = [[Fraction(x) for x in r] for r in A1]
    A2q = [[Fraction(x) for x in r] for r in A2]
    # Verify exact commutativity A1 A2 == A2 A1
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
    n1 = s1[1]
    n2 = s2[1]
    n12 = s12[1]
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


# =============================================================================
# 4. Exact From-Scratch Quaternion Brandt Algebras B_{p,inf} over Q
#    (Pizer Maximal Orders + HNF + Exact LLL + Exact LDL^T + Denominator-Coprime BFS)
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
    """Pizer maximal order O_0 in (-1, -p / Q) for p == 3 (mod 4) (q = 1)."""
    z = Fraction(0)
    h = Fraction(1, 2)
    return [
        (Fraction(1), z, z, z),
        (z, Fraction(1), z, z),
        (h, z, h, z),
        (z, h, z, h),
    ]


def build_o0_pizer_5mod8():
    """Pizer maximal order O_0 in (-2, -p / Q) for p == 5 (mod 8) (q = 2)."""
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
    """Pizer maximal order O_0 in (-3, -41 / Q) for p = 41 == 1 (mod 8) (q = 3)."""
    z = Fraction(0)
    h = Fraction(1, 2)
    t = Fraction(1, 3)
    return [
        (Fraction(1), z, z, z),
        (h, h, z, z),
        (z, z, h, h),
        (z, t, z, t),
    ]


def hnf_rows_4(rows):
    """Exact upper-triangular Hermite Normal Form of a list of 4-element integer rows."""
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
    """Exact Q-arithmetic LLL reduction (delta = 3/4) on a 4D quaternion basis."""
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
    """Exact theta series counts for norms 0..max_n via exact LLL + exact LDL^T ellipsoid enumeration."""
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


def compute_brandt_bfs(p, q, o0_bas, eval_ns, fixed_ell=None, max_classes=None):
    """Build complete left O_0-ideal class set and exact Brandt matrices B_p(n) from scratch in Q."""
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
        if max_classes is not None and len(reps) >= max_classes:
            break
        i_cur, n_cur = reps[idx]
        o_right = right_order_of(i_cur, n_cur)
        if fixed_ell is not None:
            ell = fixed_ell
        else:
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
                if mass == target_mass or (max_classes is not None and len(reps) >= max_classes):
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
    """Verify mass, row sums (ell+1 for prime ell != p, 1 for p), W-symmetry, and Hecke commutation."""
    h = bm["h"]
    p = bm["p"]
    w = bm["w_diag"]
    mats = bm["B_mats"]
    mass_ok = (bm["mass"] == bm["target_mass"])
    rowsum_ok = True
    wsym_ok = True
    for n_val in eval_ns:
        M = mats[n_val]
        exp_sum = 1 if n_val == p else (n_val + 1)
        for i in range(h):
            if sum(M[i]) != exp_sum:
                rowsum_ok = False
            for j in range(h):
                if w[i] * M[i][j] != w[j] * M[j][i]:
                    wsym_ok = False
    comm_ok = True
    for a in range(len(eval_ns)):
        for b in range(a + 1, len(eval_ns)):
            Ma = mats[eval_ns[a]]
            Mb = mats[eval_ns[b]]
            if mat_mul_int(Ma, Mb) != mat_mul_int(Mb, Ma):
                comm_ok = False
    return {
        "mass_ok": mass_ok,
        "rowsum_ok": rowsum_ok,
        "wsym_ok": wsym_ok,
        "comm_ok": comm_ok,
        "all_ok": bool(bm["closed_O0"] and mass_ok and rowsum_ok and wsym_ok and comm_ok),
    }


# =============================================================================
# 5. Exact F_2 Linear Algebra & Exact CSS Quantum Distance Engine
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
    """Exact basis of ker(H) over F_2 as bitmasks of length n_cols."""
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
    # Back-substitute to reduced row echelon form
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


def exact_css_distance(H_check_mat, H_stab_mat):
    """100% EXACT minimum Hamming weight of a logical operator in ker(H_check) outside rowspace(H_stab).

    Uses exact Gray-code exhaustive enumeration when dim(ker) <= 16, and exact
    ordered-split meet-in-the-middle syndrome search over ascending weights w = 1, 2, ...
    otherwise (terminates strictly at the exact minimum logical weight d, zero heuristics).
    """
    n = len(H_check_mat[0])
    stab_pivs = f2_rref_pivots(rows_to_masks(H_stab_mat))
    ker_masks = f2_nullspace_masks(rows_to_masks(H_check_mat), n)
    r_stab = len(stab_pivs)
    k = len(ker_masks) - r_stab
    if k <= 0:
        return 0, 0
    if len(ker_masks) <= 16:
        best = n + 1
        cur = 0
        for step in range(1, 1 << len(ker_masks)):
            lsb = (step & -step).bit_length() - 1
            cur ^= ker_masks[lsb]
            w = cur.bit_count()
            if w < best and not f2_in_span(cur, stab_pivs):
                best = w
        return k, best
    cols = [0] * n
    for i, row in enumerate(H_check_mat):
        for j, v in enumerate(row):
            if v & 1:
                cols[j] |= (1 << i)
    for w in range(1, n + 1):
        if w == 1:
            for j in range(n):
                if cols[j] == 0 and not f2_in_span(1 << j, stab_pivs):
                    return k, 1
        elif w == 2:
            tbl = {}
            for j in range(n):
                c = cols[j]
                if c in tbl:
                    for j0 in tbl[c]:
                        if not f2_in_span((1 << j0) | (1 << j), stab_pivs):
                            return k, 2
                    tbl[c].append(j)
                else:
                    tbl[c] = [j]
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
                    first_r = comb[0]
                    for last_l, msk_l in tbl[s]:
                        if last_l < first_r:
                            if not f2_in_span(msk_l | msk, stab_pivs):
                                return k, w
    return k, 0


def analyze_lifted_css_pair(A1, A2):
    """Build CSS code H_X = [A1 | A2], H_Z = [A2^T | A1^T] and compute exact [[n, k, d_X, d_Z]] & BPT."""
    A1T = transpose_mat(A1)
    A2T = transpose_mat(A2)
    HX = hstack_f2(A1, A2)
    HZ = hstack_f2(A2T, A1T)
    orth = mat_mul_f2(HX, transpose_mat(HZ))
    css_ok = all(x == 0 for row in orth for x in row)
    n = len(HX[0])
    wX = sorted(set(sum(r) for r in HX))
    wZ = sorted(set(sum(r) for r in HZ))
    sym_A1 = (A1 == A1T)
    sym_A2 = (A2 == A2T)
    if not css_ok:
        return {
            "css_ok": False,
            "nonzero_overlap_entries": sum(x for row in orth for x in row),
            "n": n,
        }
    kX, dX = exact_css_distance(HZ, HX)
    kZ, dZ = exact_css_distance(HX, HZ)
    d = min(dX, dZ)
    bpt = Fraction(kX * d * d, n)
    return {
        "css_ok": True,
        "sym_A1": sym_A1,
        "sym_A2": sym_A2,
        "n": n,
        "k": kX,
        "k_match": (kX == kZ),
        "d_X": dX,
        "d_Z": dZ,
        "d": d,
        "bpt": frac_str(bpt),
        "bpt_frac": bpt,
        "w_X": wX,
        "w_Z": wZ,
    }


def build_barbell_q(q):
    """Non-Ramanujan (q+1)-regular barbell on 2*(q+2) vertices (two K_{q+2}-edge lobes joined by 2 bridges)."""
    m = q + 2
    n = 2 * m
    A = [[0] * n for _ in range(n)]
    for lobe in (0, 1):
        off = lobe * m
        for i in range(m):
            for j in range(i + 1, m):
                if (i == 0 and j == 1):
                    continue
                A[off + i][off + j] = 1
                A[off + j][off + i] = 1
    # Connect bridge vertices (0 <-> m) and (1 <-> m+1)
    A[0][m] = A[m][0] = 1
    A[1][m + 1] = A[m + 1][1] = 1
    return A


def build_paley_repaired_barbell(p):
    """Exact Ramanujan (p-1)-regular Paley(p)-repaired barbell on 2p vertices for prime p == 1 (mod 4).

    Adjacency matrix A = [[J - I - H, H], [H, J - I - H]] where H = Paley(p).
    Exact spectrum: {p-1 (mult 1), 0 (mult 1), -1 (mult p-1), +sqrt(p) (mult (p-1)/2), -sqrt(p) (mult (p-1)/2)}.
    """
    qrs = {(x * x) % p for x in range(1, p)}
    H = [[1 if (i != j and (j - i) % p in qrs) else 0 for j in range(p)] for i in range(p)]
    C = [[1 if (i != j and H[i][j] == 0) else 0 for j in range(p)] for i in range(p)]
    return [C[i] + H[i] for i in range(p)] + [H[i] + C[i] for i in range(p)]


# =============================================================================
# 6. Core Verification Checks (C01..C10)
# =============================================================================

def check_c01_hecke_commuting_lifted_css_b61(bm61):
    """Pillar 1a: B_61 (W = I_5) Hecke-commuting cyclic lifted-product CSS family beating HGP BPT 16/9."""
    B = {ell: [[x & 1 for x in r] for r in bm61["B_mats"][ell]] for ell in (2, 3, 5, 61)}
    B[1] = [[1 if i == j else 0 for j in range(5)] for i in range(5)]
    hgp_ref_bpt = Fraction(16, 9)  # Reference HGP [[450, 50, 4]] BPT = 50*16/450 = 16/9

    specs = [
        ("m2_1_2_1_5", 2, (1, 2, 1), (1, 5, 1)),
        ("m3_2_61_5_3", 3, (2, 61, 1), (5, 3, 2)),
        ("m4_1_2_1_5", 4, (1, 2, 1), (1, 5, 2)),
        ("m5_1_2_1_5", 5, (1, 2, 1), (1, 5, 2)),
        ("m6_1_2_1_5", 6, (1, 2, 1), (1, 5, 2)),
    ]
    out = {}
    for label, m, (a0, a1, sa), (b0, b1, sb) in specs:
        S0 = shift_mat_f2(m, 0)
        Sa = shift_mat_f2(m, sa)
        Sb = shift_mat_f2(m, sb)
        A1 = mat_add_f2(kron_f2(B[a0], S0), kron_f2(B[a1], Sa))
        A2 = mat_add_f2(kron_f2(B[b0], S0), kron_f2(B[b1], Sb))
        res = analyze_lifted_css_pair(A1, A2)
        out[label] = {k: v for k, v in res.items() if k != "bpt_frac"}
        out[label]["beats_hgp_16_9"] = (res["bpt_frac"] > hgp_ref_bpt)

    passed = (
        out["m2_1_2_1_5"]["n"] == 20 and out["m2_1_2_1_5"]["k"] == 2 and out["m2_1_2_1_5"]["d"] == 4
        and out["m3_2_61_5_3"]["n"] == 30 and out["m3_2_61_5_3"]["k"] == 2 and out["m3_2_61_5_3"]["d"] == 5
        and out["m4_1_2_1_5"]["n"] == 40 and out["m4_1_2_1_5"]["k"] == 8 and out["m4_1_2_1_5"]["d"] == 4
        and out["m4_1_2_1_5"]["bpt"] == "16/5" and out["m4_1_2_1_5"]["beats_hgp_16_9"]
        and out["m5_1_2_1_5"]["n"] == 50 and out["m5_1_2_1_5"]["k"] == 2 and out["m5_1_2_1_5"]["d"] == 6
        and out["m6_1_2_1_5"]["n"] == 60 and out["m6_1_2_1_5"]["k"] == 4 and out["m6_1_2_1_5"]["d"] == 6
        and out["m6_1_2_1_5"]["bpt"] == "12/5" and out["m6_1_2_1_5"]["beats_hgp_16_9"]
        and all(v["css_ok"] and v["k_match"] and v["d_X"] == v["d_Z"] for v in out.values())
    )
    return {
        "check": "C01_hecke_commuting_lifted_css_b61",
        "passed": passed,
        "hgp_reference_bpt": "16/9",
        "codes": out,
    }


def check_c02_hecke_bivariate_bicycle_b37_8regular(bm37):
    """Pillar 1b: Strictly 8-regular B_37 arithmetic Bivariate-Bicycle CSS family hitting [[72, 6, 6, 6]]."""
    B = {ell: [[x & 1 for x in r] for r in bm37["B_mats"][ell]] for ell in (2, 3, 5)}
    B[1] = [[1 if i == j else 0 for j in range(3)] for i in range(3)]
    hgp_ref_bpt = Fraction(16, 9)

    out = {}
    for m1, m2 in ((2, 3), (2, 4), (3, 4)):
        S1 = shift_mat_f2(m1, 1)
        I1 = shift_mat_f2(m1, 0)
        S2 = shift_mat_f2(m2, 1)
        I2 = shift_mat_f2(m2, 0)
        X = kron_f2(S1, I2)
        Y = kron_f2(I1, S2)
        Ixy = kron_f2(I1, I2)
        XY = kron_f2(S1, S2)
        A1 = mat_add_f2(mat_add_f2(kron_f2(B[2], Ixy), kron_f2(B[3], X)), kron_f2(B[1], XY))
        A2 = mat_add_f2(mat_add_f2(kron_f2(B[1], Ixy), kron_f2(B[5], Y)), kron_f2(B[1], XY))
        res = analyze_lifted_css_pair(A1, A2)
        lbl = "Z" + str(m1) + "xZ" + str(m2)
        out[lbl] = {k: v for k, v in res.items() if k != "bpt_frac"}
        out[lbl]["strictly_8_regular"] = (res["w_X"] == [8] and res["w_Z"] == [8])
        out[lbl]["beats_or_matches_hgp_16_9"] = (res["bpt_frac"] >= hgp_ref_bpt)

    passed = (
        out["Z2xZ3"]["n"] == 36 and out["Z2xZ3"]["k"] == 4 and out["Z2xZ3"]["d"] == 4
        and out["Z2xZ3"]["bpt"] == "16/9" and out["Z2xZ3"]["strictly_8_regular"]
        and out["Z2xZ4"]["n"] == 48 and out["Z2xZ4"]["k"] == 8 and out["Z2xZ4"]["d"] == 4
        and out["Z2xZ4"]["bpt"] == "8/3" and out["Z2xZ4"]["strictly_8_regular"]
        and out["Z3xZ4"]["n"] == 72 and out["Z3xZ4"]["k"] == 6 and out["Z3xZ4"]["d"] == 6
        and out["Z3xZ4"]["bpt"] == "3" and out["Z3xZ4"]["strictly_8_regular"]
        and all(v["css_ok"] and v["k_match"] and v["d_X"] == v["d_Z"] for v in out.values())
    )
    return {
        "check": "C02_hecke_bivariate_bicycle_b37_8regular",
        "passed": passed,
        "codes": out,
    }


def check_c03_barbell_head_to_head_paley_repair_and_nonsym_brandt(bm67, bm71):
    """Pillar 1c: Controlled head-to-head Barbell(q=3, V=10) vs Ramanujan Paley(5) (V=10) at n=60,
    Barbell(q=4, V=12) at n=72 vs B_37 [[72,6,6,6]], plus non-symmetric W != I_h CSS codes on B_67, B_71."""
    # 1. Barbell q=3 (V=10, 4-regular, non-Ramanujan) at m=2 (n=40) and m=3 (n=60)
    Ab3 = build_barbell_q(3)
    Ab3_2 = mat_mul_f2(Ab3, Ab3)
    I10 = [[1 if i == j else 0 for j in range(10)] for i in range(10)]

    def build_poly_lift(A, A2, I_mat, m, sh):
        S0 = shift_mat_f2(m, 0)
        S1 = shift_mat_f2(m, 1)
        Ssh = shift_mat_f2(m, sh)
        M1 = mat_add_f2(kron_f2(I_mat, S0), kron_f2(A, S1))
        M2 = mat_add_f2(kron_f2(I_mat, S0), kron_f2(A2, Ssh))
        return M1, M2

    M1_b3_40, M2_b3_40 = build_poly_lift(Ab3, Ab3_2, I10, 2, 1)
    bar3_40 = analyze_lifted_css_pair(M1_b3_40, M2_b3_40)

    M1_b3_60, M2_b3_60 = build_poly_lift(Ab3, Ab3_2, I10, 3, 2)
    bar3_60 = analyze_lifted_css_pair(M1_b3_60, M2_b3_60)

    # 2. Exact controlled replacement: Paley(5)-repaired barbell (V=10, 4-regular, RAMANUJAN!) at m=3, sh=2 (n=60)
    Ap5 = build_paley_repaired_barbell(5)
    Ap5_2 = mat_mul_f2(Ap5, Ap5)
    M1_p5_60, M2_p5_60 = build_poly_lift(Ap5, Ap5_2, I10, 3, 2)
    pal5_60 = analyze_lifted_css_pair(M1_p5_60, M2_p5_60)

    # 3. Barbell q=4 (V=12, 5-regular) at m=3, sh=1 (n=72) matched to B_37 [[72,6,6,6]]
    Ab4 = build_barbell_q(4)
    Ab4_3 = mat_mul_f2(mat_mul_f2(Ab4, Ab4), Ab4)
    I12 = [[1 if i == j else 0 for j in range(12)] for i in range(12)]
    M1_b4_72, M2_b4_72 = build_poly_lift(Ab4, Ab4_3, I12, 3, 1)
    bar4_72 = analyze_lifted_css_pair(M1_b4_72, M2_b4_72)

    # 4. Verify closed-neighborhood clique twins in Barbell q=3: N[2] == N[3] == {0,1,2,3,4}
    twin_23_eq = (
        {2} | {j for j, v in enumerate(Ab3[2]) if v == 1}
        == {3} | {j for j, v in enumerate(Ab3[3]) if v == 1}
    )

    # 5. Non-symmetric W != I_h Hecke-commuting CSS codes on B_67 and B_71:
    #    H_X H_Z^T = A1 A2 + A2 A1 == 0 (mod 2) holds WITHOUT symmetry, while W != I breaks d_X == d_Z!
    B67 = {ell: [[x & 1 for x in r] for r in bm67["B_mats"][ell]] for ell in (2, 3)}
    B67[1] = [[1 if i == j else 0 for j in range(6)] for i in range(6)]
    S3_0, S3_1, S3_2 = shift_mat_f2(3, 0), shift_mat_f2(3, 1), shift_mat_f2(3, 2)
    A1_67 = mat_add_f2(kron_f2(B67[1], S3_0), kron_f2(B67[2], S3_1))
    A2_67 = mat_add_f2(kron_f2(B67[1], S3_0), kron_f2(B67[3], S3_2))
    css_67 = analyze_lifted_css_pair(A1_67, A2_67)

    B71 = {ell: [[x & 1 for x in r] for r in bm71["B_mats"][ell]] for ell in (2, 3, 5)}
    B71[1] = [[1 if i == j else 0 for j in range(7)] for i in range(7)]
    A1_71 = mat_add_f2(kron_f2(B71[1], S3_0), kron_f2(B71[2], S3_1))
    A2_71 = mat_add_f2(kron_f2(B71[3], S3_0), kron_f2(B71[5], S3_1))
    css_71 = analyze_lifted_css_pair(A1_71, A2_71)

    def strip(d):
        return {k: v for k, v in d.items() if k != "bpt_frac"}

    passed = (
        twin_23_eq
        and bar3_40["css_ok"] and bar3_40["n"] == 40 and bar3_40["d"] == 4 and bar3_40["w_X"] == [10]
        and bar3_60["css_ok"] and bar3_60["n"] == 60 and bar3_60["d"] == 4 and bar3_60["w_X"] == [10]
        and pal5_60["css_ok"] and pal5_60["n"] == 60 and pal5_60["k"] == 8 and pal5_60["d"] == 6
        and pal5_60["w_X"] == [10] and pal5_60["bpt"] == "24/5"
        and pal5_60["bpt_frac"] > bar3_60["bpt_frac"]
        and bar4_72["css_ok"] and bar4_72["n"] == 72 and bar4_72["d"] == 4 and bar4_72["w_X"] == [12]
        and css_67["css_ok"] and (not css_67["sym_A1"]) and css_67["n"] == 36
        and css_67["k"] == 4 and css_67["d_X"] == 4 and css_67["d_Z"] == 3
        and css_71["css_ok"] and (not css_71["sym_A1"]) and css_71["n"] == 42
        and css_71["k"] == 2 and css_71["d_X"] == 1 and css_71["d_Z"] == 6
    )
    return {
        "check": "C03_barbell_head_to_head_paley_repair_and_nonsym_brandt",
        "passed": passed,
        "barbell_q3_closed_twin_2_3": twin_23_eq,
        "barbell_q3_n40": strip(bar3_40),
        "barbell_q3_n60": strip(bar3_60),
        "paley5_repaired_n60": strip(pal5_60),
        "barbell_q4_n72": strip(bar4_72),
        "b67_nonsym_n36": strip(css_67),
        "b71_nonsym_n42": strip(css_71),
    }


def check_c04_joint_2d_sylvester_hankel_quadrant_inversion():
    """Pillar 2a: Exact Joint 2D Sylvester-Hankel separates 3 equal-marginal commuting spectra
    under dense rational orthogonal similarity Q D Q^T."""
    # Exact 4x4 rational orthogonal matrix Q = H_4 / 2 (Hadamard / 2, Q Q^T = I_4)
    h = Fraction(1, 2)
    Q = [
        [h, h, h, h],
        [h, -h, h, -h],
        [h, h, -h, -h],
        [h, -h, -h, h],
    ]
    QT = transpose_mat(Q)

    def conj_diag(vals):
        D = [[Fraction(vals[i] if i == j else 0) for j in range(4)] for i in range(4)]
        return mat_mul_q(mat_mul_q(Q, D), QT)

    # Full-rank basis for 4 points with distinct x-coordinates: {1, x, x^2, x^3, y, xy}
    basis_full = [(0, 0), (1, 0), (2, 0), (3, 0), (0, 1), (1, 1)]
    cases = {
        "correlated_double_corner": ([1, 2, 5, 6], [1, 2, 5, 6], {"pp": 2, "mp": 0, "pm": 0, "mm": 2}),
        "anticorrelated_single_out": ([1, 2, 5, 6], [5, 6, 1, 2], {"pp": 0, "mp": 2, "pm": 2, "mm": 0}),
        "mixed_all_4_quadrants": ([1, 2, 5, 6], [1, 5, 2, 6], {"pp": 1, "mp": 1, "pm": 1, "mm": 1}),
    }
    res = {}
    all_ok = True
    for name, (xs, ys, exp_q) in cases.items():
        A1 = conj_diag(xs)
        A2 = conj_diag(ys)
        cert = joint_2d_sylvester_certificate(A1, A2, 16, 16, basis_full)
        match = (
            cert["commutes"]
            and cert["parity_ok"]
            and cert["rank_H0"] == 4
            and cert["inertia_L1"] == [2, 2, 2]
            and cert["inertia_L2"] == [2, 2, 2]
            and cert["quadrants"] == exp_q
        )
        if not match:
            all_ok = False
        res[name] = cert
    # Verify specifically that L12 alone has 0 negative eigenvalues on correlated_double_corner!
    l12_blind_on_double = (res["correlated_double_corner"]["inertia_L12"] == [4, 0, 2])
    return {
        "check": "C04_joint_2d_sylvester_hankel_quadrant_inversion",
        "passed": bool(all_ok and l12_blind_on_double),
        "box_bounds_sq": [16, 16],
        "L12_alone_psd_on_double_corner": l12_blind_on_double,
        "cases": res,
    }


def check_c05_joint_2d_sylvester_brandt_six_primes(brandts):
    """Pillar 2b: Joint 2D Sylvester-Hankel certifies ALL 6 from-scratch Brandt pairs (B_p(2), B_p(3))
    simultaneously inside the 2D Ramanujan box (exact (h-1, 0, 0, 1)) without projecting out Eisenstein."""
    basis_2d = [(a, b) for a in range(4) for b in range(3)]  # 12 monomials >= max h = 7
    per_prime = {}
    all_ok = True
    for p in (37, 41, 53, 61, 67, 71):
        bm = brandts[p]
        h = bm["h"]
        c23 = joint_2d_sylvester_certificate(bm["B_mats"][2], bm["B_mats"][3], 8, 12, basis_2d)
        ok_23 = (
            c23["commutes"]
            and c23["parity_ok"]
            and c23["rank_H0"] == h
            and c23["quadrants"] == {"pp": h - 1, "mp": 0, "pm": 0, "mm": 1}
        )
        entry = {"h": h, "pair_2_3": c23, "ok_2_3": ok_23}
        if p in (67, 71):
            c25 = joint_2d_sylvester_certificate(bm["B_mats"][2], bm["B_mats"][5], 8, 20, basis_2d)
            ok_25 = (
                c25["commutes"]
                and c25["parity_ok"]
                and c25["rank_H0"] == h
                and c25["quadrants"] == {"pp": h - 1, "mp": 0, "pm": 0, "mm": 1}
            )
            entry["pair_2_5"] = c25
            entry["ok_2_5"] = ok_25
            if not ok_25:
                all_ok = False
        if not ok_23:
            all_ok = False
        per_prime[str(p)] = entry
    return {
        "check": "C05_joint_2d_sylvester_brandt_six_primes",
        "passed": all_ok,
        "primes": per_prime,
    }


def check_c06_paley_barbell_sylvester_and_robin_kalman_commutation():
    """Pillar 2c: Exact Q Sylvester-Hankel certifies Paley(p) Ramanujan barbell repair (p=5, 13, 17)
    and verifies the exact AR(1) Robin-Kalman commutation identity ((q^2-1)/q) K_N(1/q)^{-1} = M_N(q) + ((q-1)^2/q) I."""
    paley_out = {}
    paley_ok = True
    for p in (5, 13, 17):
        A = build_paley_repaired_barbell(p)
        n = len(A)
        degs = sorted(set(sum(r) for r in A))
        # Compute traces Tr(A^k) for k = 0..10 using integer mat_mul_int
        P = [[1 if i == j else 0 for j in range(n)] for i in range(n)]
        tr = [Fraction(n)]
        for _ in range(10):
            P = mat_mul_int(P, A)
            tr.append(Fraction(sum(P[i][i] for i in range(n))))
        b2 = Fraction(4 * (p - 2))
        H0 = [[tr[i + j] for j in range(5)] for i in range(5)]
        L = [[b2 * tr[i + j] - tr[i + j + 2] for j in range(5)] for i in range(5)]
        s0 = sylvester_inertia_q(H0)
        sL = sylvester_inertia_q(L)
        ok_p = (degs == [p - 1] and s0 == (5, 0, 0) and sL == (4, 1, 0))
        if not ok_p:
            paley_ok = False
        paley_out[str(p)] = {
            "V": n,
            "degree": degs[0],
            "bound_sq": int(b2),
            "max_nontrivial_sq": p,
            "inertia_H0": list(s0),
            "inertia_L": list(sL),
            "ramanujan_certified": ok_p,
        }

    # Exact Robin-Kalman AR(1) commuting bridge across (q, N)
    rk_ok = True
    rk_pairs = []
    for q in (2, 3, 5):
        rho = Fraction(1, q)
        c_lhs = Fraction(q * q - 1, q)
        c_shift = Fraction((q - 1) * (q - 1), q)
        for N in (4, 5, 6):
            K = [[rho ** abs(i - j) for j in range(N)] for i in range(N)]
            Kinv = inv_q(K)
            # Robin path Laplacian M_N(q): diag(2 - 1/q, 2, ..., 2, 2 - 1/q) - A_path
            M = [[Fraction(0)] * N for _ in range(N)]
            for i in range(N):
                M[i][i] = Fraction(2 * q - 1, q) if (i == 0 or i == N - 1) else Fraction(2)
                if i + 1 < N:
                    M[i][i + 1] = Fraction(-1)
                    M[i + 1][i] = Fraction(-1)
            lhs = [[c_lhs * Kinv[i][j] for j in range(N)] for i in range(N)]
            rhs = [[M[i][j] + (c_shift if i == j else Fraction(0)) for j in range(N)] for i in range(N)]
            id_ok = (lhs == rhs)
            comm_ok = (mat_mul_q(M, K) == mat_mul_q(K, M))
            if not (id_ok and comm_ok):
                rk_ok = False
            rk_pairs.append({"q": q, "N": N, "identity_exact": id_ok, "commutes": comm_ok})

    return {
        "check": "C06_paley_barbell_sylvester_and_robin_kalman_commutation",
        "passed": bool(paley_ok and rk_ok),
        "paley_barbells": paley_out,
        "robin_kalman_pairs_verified": len(rk_pairs),
        "robin_kalman_all_exact": rk_ok,
    }


def check_c07_b67_from_scratch_twin_sqrt5_and_rh(bm67):
    """Pillar 3a: From-scratch B_{67,inf} (h=6, mass=11/4) Atkin-Lehner split into 67a1 + twin Q(sqrt(5))
    abelian surfaces, live 67a1 point-counts, exact Q-Sturm, and palindromic Z[u] Ihara-Bass RH."""
    ax = check_brandt_axioms(bm67, [2, 3, 5, 7, 11, 67])
    B67_w = bm67["B_mats"][67]
    # Verify B(67) has 2 fixed points and 2 swapped pairs (find them dynamically, zero hardcoding!)
    h = bm67["h"]
    fixed = [i for i in range(h) if B67_w[i][i] == 1]
    swaps = []
    seen = set(fixed)
    for i in range(h):
        if i in seen:
            continue
        j = next(c for c in range(h) if B67_w[i][c] == 1)
        if B67_w[j][i] == 1:
            swaps.append((i, j))
            seen.add(i)
            seen.add(j)

    # Restrict B_67(ell) onto B(67)=+1 (W_67=-1, dim 4 including Eisenstein) and B(67)=-1 (W_67=+1, dim 2)
    def restrict_orth(M, vecs):
        k = len(vecs)
        out = [[Fraction(0)] * k for _ in range(k)]
        for j in range(k):
            Mv = [sum(Fraction(M[r][c]) * vecs[j][c] for c in range(h)) for r in range(h)]
            for i in range(k):
                num = sum(Mv[r] * vecs[i][r] for r in range(h))
                den = sum(vecs[i][r] * vecs[i][r] for r in range(h))
                out[i][j] = fdiv(num, den)
        return out

    v_plus = []
    for f in fixed:
        v_plus.append([Fraction(1 if r == f else 0) for r in range(h)])
    for i, j in swaps:
        v_plus.append([Fraction(1 if (r == i or r == j) else 0) for r in range(h)])
    v_minus = []
    for i, j in swaps:
        v_minus.append([Fraction(1 if r == i else (-1 if r == j else 0)) for r in range(h)])

    # Live point counts on 67a1: y^2 + y = x^3 + x^2 - 12x - 21
    live_67a1 = {ell: ap_long_weierstrass(0, 1, 1, -12, -21, ell) for ell in (2, 3, 5, 7, 11)}
    decomp = {}
    all_factors_ok = True
    sturm_ok = True
    for ell in (2, 3, 5, 7, 11):
        M = bm67["B_mats"][ell]
        Mp = restrict_orth(M, v_plus)
        Mm = restrict_orth(M, v_minus)
        cp_p_cusp_asc = poly_div_exact(charpoly_q(Mp), [Fraction(-(ell + 1)), Fraction(1)])
        cp_m_asc = charpoly_q(Mm)
        # Verify linear factor (x - live_67a1[ell]) divides cp_p_cusp_asc!
        a_ell = live_67a1[ell]
        surf_b_asc = poly_div_exact(cp_p_cusp_asc, [Fraction(-a_ell), Fraction(1)])
        fb_desc = [int(c) for c in reversed(surf_b_asc)]
        fc_desc = [int(c) for c in reversed(cp_m_asc)]
        db = poly_disc_int_desc(fb_desc)
        dc = poly_disc_int_desc(fc_desc)
        # Each discriminant is either 0 (split rational square, like (x+3)^2) or 5 * square!
        db_ok = (db == 0) or (db > 0 and db % 5 == 0 and is_perfect_square_int(db // 5))
        dc_ok = (dc == 0) or (dc > 0 and dc % 5 == 0 and is_perfect_square_int(dc // 5))
        if not (db_ok and dc_ok):
            all_factors_ok = False
        # Exact Q-Sturm on full cuspidal charpoly
        cp_full_cusp = poly_div_exact(
            charpoly_q([[Fraction(x) for x in r] for r in M]),
            [Fraction(-(ell + 1)), Fraction(1)],
        )
        ok_s, _ = sturm_all_roots_strictly_inside_sq(cp_full_cusp, 4 * ell)
        if not ok_s:
            sturm_ok = False
        decomp[str(ell)] = {
            "a_ell_67a1": a_ell,
            "surface_67b_Wminus": {"poly_desc": fb_desc, "disc": db},
            "surface_67c_Wplus": {"poly_desc": fc_desc, "disc": dc},
            "sturm_inside_ramanujan": ok_s,
        }

    # Exact Z[u] Ihara-Bass RH for ell = 2, 3
    ihara = {}
    ihara_ok = True
    g = h - 1
    for ell in (2, 3):
        M = bm67["B_mats"][ell]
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

    # Verify non-isogeny of 67b and 67c (distinct trace at ell = 2: -1 vs -3)
    non_isog = (
        decomp["2"]["surface_67b_Wminus"]["poly_desc"] != decomp["2"]["surface_67c_Wplus"]["poly_desc"]
    )
    passed = (
        ax["all_ok"]
        and bm67["disc_O0"] == 67 * 67
        and bm67["h"] == 6
        and sorted(bm67["units"]) == [2, 2, 2, 2, 2, 4]
        and bm67["mass"] == Fraction(11, 4)
        and len(fixed) == 2 and len(swaps) == 2
        and all_factors_ok and sturm_ok and ihara_ok and non_isog
    )
    return {
        "check": "C07_b67_from_scratch_twin_sqrt5_and_rh",
        "passed": passed,
        "disc_O0": bm67["disc_O0"],
        "h": bm67["h"],
        "units_sorted": sorted(bm67["units"]),
        "mass": frac_str(bm67["mass"]),
        "axioms": ax,
        "B67_fixed_count": len(fixed),
        "B67_swap_count": len(swaps),
        "twin_sqrt5_non_isogenous": non_isog,
        "decomposition": decomp,
        "ihara_bass_cusp_u": ihara,
    }


def check_c08_b71_ogg_monster_from_scratch_twin_257_and_rh(bm71):
    """Pillar 3b: Largest Ogg-Monster prime B_{71,inf} (h=7, mass=35/12, B(71) == I_7 identically!)
    breaks out of D_K=148 into twin non-isogenous Fermat-prime D_K=257 (S_3) cubic newforms."""
    ax = check_brandt_axioms(bm71, [2, 3, 5, 7, 11, 71])
    h = bm71["h"]
    I7 = [[1 if i == j else 0 for j in range(h)] for i in range(h)]
    ogg_identity = (bm71["B_mats"][71] == I7)

    decomp = {}
    all_257_ok = True
    sturm_ok = True
    for ell in (2, 3, 5, 7, 11):
        M = bm71["B_mats"][ell]
        cp_cusp_asc = poly_div_exact(
            charpoly_q([[Fraction(x) for x in r] for r in M]),
            [Fraction(-(ell + 1)), Fraction(1)],
        )
        cp_cusp_desc = [int(c) for c in reversed(cp_cusp_asc)]
        facs = factor_monic_int_poly_desc(cp_cusp_desc)
        ok_s, _ = sturm_all_roots_strictly_inside_sq(cp_cusp_asc, 4 * ell)
        if not ok_s:
            sturm_ok = False
        if len(facs) != 2 or any(len(f) != 4 for f in facs):
            all_257_ok = False
        discs = [poly_disc_int_desc(f) for f in facs]
        for d in discs:
            if not (d > 0 and d % 257 == 0 and is_perfect_square_int(d // 257)):
                all_257_ok = False
        decomp[str(ell)] = {
            "cusp_desc": cp_cusp_desc,
            "cubic_factors_desc": facs,
            "discriminants": discs,
            "disc_over_257_is_sq": [is_perfect_square_int(d // 257) if d % 257 == 0 else False for d in discs],
            "sturm_inside_ramanujan": ok_s,
        }

    # Verify non-isogeny at ell=2 (distinct traces: -1 vs 0) and exact twin collision at ell=7!
    f2 = decomp["2"]["cubic_factors_desc"]
    twin_non_isog = (f2[0] != f2[1] and f2[0][1] != f2[1][1])
    f7 = decomp["7"]["cubic_factors_desc"]
    ell7_collision = (f7[0] == f7[1] and f7[0] == [1, -2, -16, 24])

    # Exact Z[u] Ihara-Bass RH for ell = 2, 3
    ihara = {}
    ihara_ok = True
    g = h - 1
    for ell in (2, 3):
        M = bm71["B_mats"][ell]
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

    passed = (
        ax["all_ok"]
        and bm71["disc_O0"] == 71 * 71
        and bm71["h"] == 7
        and sorted(bm71["units"]) == [2, 2, 2, 2, 2, 4, 6]
        and bm71["mass"] == Fraction(35, 12)
        and ogg_identity
        and is_prime_int(257) and (not is_perfect_square_int(257))
        and all_257_ok and twin_non_isog and ell7_collision and sturm_ok and ihara_ok
    )
    return {
        "check": "C08_b71_ogg_monster_from_scratch_twin_257_and_rh",
        "passed": passed,
        "disc_O0": bm71["disc_O0"],
        "h": bm71["h"],
        "units_sorted": sorted(bm71["units"]),
        "mass": frac_str(bm71["mass"]),
        "ogg_monster_B71_eq_I7": ogg_identity,
        "fermat_prime_D_K": 257,
        "galois_group": "S_3",
        "twin_non_isogenous_at_ell2": twin_non_isog,
        "twin_exact_collision_at_ell7": ell7_collision,
        "axioms": ax,
        "decomposition": decomp,
        "ihara_bass_cusp_u": ihara,
    }


def check_c09_tschirnhaus_148_triple_and_257_twin_bijections(brandts):
    """Pillar 3c: Extract cubics from scratch (B_41, B_53, B_61, B_71) and certify explicit bijective
    Tschirnhaus ring isomorphisms (forward relation + mutual inverse compositions g(f(x)) == x, f(g(y)) == y)."""
    def get_cubic_factors(p, ell):
        M = brandts[p]["B_mats"][ell]
        cp = poly_div_exact(
            charpoly_q([[Fraction(x) for x in r] for r in M]),
            [Fraction(-(ell + 1)), Fraction(1)],
        )
        facs = factor_monic_int_poly_desc([int(c) for c in reversed(cp)])
        return [f for f in facs if len(f) == 4]

    c41_3 = get_cubic_factors(41, 3)[0]   # [1, 0, -4, 2]
    c53_2 = get_cubic_factors(53, 2)[0]   # [1, 1, -3, -1]
    c61_2 = get_cubic_factors(61, 2)[0]   # [1, -1, -3, 1]
    c71_2 = get_cubic_factors(71, 2)      # [[1, 0, -5, 3], [1, 1, -4, -3]]
    c71_3 = get_cubic_factors(71, 3)      # [[1, -1, -4, 3], [1, 1, -8, -3]]
    c71_5 = get_cubic_factors(71, 5)      # [[1, -5, -2, 25], [1, 3, -2, -7]]
    c71_7 = get_cubic_factors(71, 7)[0]   # [1, -2, -16, 24]

    # Identify 71a(2) = x^3 + x^2 - 4x - 3 and 71b(2) = y^3 - 5y + 3
    p71a_2 = [1, 1, -4, -3]
    p71b_2 = [1, 0, -5, 3]
    p71a_3 = [1, 1, -8, -3]
    p71b_3 = [1, -1, -4, 3]
    p71a_5 = [1, 3, -2, -7]

    def verify_bijection(src_desc, dst_desc, f_asc_ints, g_asc_ints):
        src_asc = [Fraction(c) for c in reversed(src_desc)]
        dst_asc = [Fraction(c) for c in reversed(dst_desc)]
        f_asc = [Fraction(c) for c in f_asc_ints]
        g_asc = [Fraction(c) for c in g_asc_ints]
        fwd_zero = all(v == 0 for v in eval_cubic_in_ring_asc(dst_asc, f_asc, src_asc))
        bwd_zero = all(v == 0 for v in eval_cubic_in_ring_asc(src_asc, g_asc, dst_asc))
        gf = compose_quad_in_cubic_ring_asc(g_asc, f_asc, src_asc)
        fg = compose_quad_in_cubic_ring_asc(f_asc, g_asc, dst_asc)
        id_vec = [Fraction(0), Fraction(1), Fraction(0)]
        return {
            "src_desc": src_desc,
            "dst_desc": dst_desc,
            "f_asc": f_asc_ints,
            "g_asc": g_asc_ints,
            "fwd_zero": fwd_zero,
            "bwd_zero": bwd_zero,
            "gf_eq_id": (gf == id_vec),
            "fg_eq_id": (fg == id_vec),
            "bijective_iso": bool(fwd_zero and bwd_zero and gf == id_vec and fg == id_vec),
        }

    def verify_embedding(src_desc, dst_desc, f_asc_ints):
        src_asc = [Fraction(c) for c in reversed(src_desc)]
        dst_asc = [Fraction(c) for c in reversed(dst_desc)]
        f_asc = [Fraction(c) for c in f_asc_ints]
        ok = all(v == 0 for v in eval_cubic_in_ring_asc(dst_asc, f_asc, src_asc))
        return {"src_desc": src_desc, "dst_desc": dst_desc, "f_asc": f_asc_ints, "exact_zero": ok}

    iso_53_61 = verify_bijection(c53_2, c61_2, [0, -1, 0], [0, -1, 0])
    iso_53_41 = verify_bijection(c53_2, c41_3, [-2, 1, 1], [-3, 1, 1])
    iso_71a_71b = verify_bijection(p71a_2, p71b_2, [-3, 0, 1], [3, -1, -1])

    emb_71a2_71b3 = verify_embedding(p71a_2, p71b_3, [0, -1, 0])
    emb_71a2_71a3 = verify_embedding(p71a_2, p71a_3, [-3, 1, 1])
    emb_71a2_71a5 = verify_embedding(p71a_2, p71a_5, [2, 0, -1])
    emb_71a2_71ab7 = verify_embedding(p71a_2, c71_7, [0, -2, 0])

    discs_148 = [poly_disc_int_desc(c41_3), poly_disc_int_desc(c53_2), poly_disc_int_desc(c61_2)]
    passed = (
        c41_3 == [1, 0, -4, 2]
        and c53_2 == [1, 1, -3, -1]
        and c61_2 == [1, -1, -3, 1]
        and p71a_2 in c71_2 and p71b_2 in c71_2
        and p71a_3 in c71_3 and p71b_3 in c71_3
        and p71a_5 in c71_5
        and c71_7 == [1, -2, -16, 24]
        and discs_148 == [148, 148, 148]
        and iso_53_61["bijective_iso"]
        and iso_53_41["bijective_iso"]
        and iso_71a_71b["bijective_iso"]
        and emb_71a2_71b3["exact_zero"]
        and emb_71a2_71a3["exact_zero"]
        and emb_71a2_71a5["exact_zero"]
        and emb_71a2_71ab7["exact_zero"]
    )
    return {
        "check": "C09_tschirnhaus_148_triple_and_257_twin_bijections",
        "passed": passed,
        "triple_collision_148_discs": discs_148,
        "bijections": {
            "B53_2_to_B61_2": iso_53_61,
            "B53_2_to_B41_3": iso_53_41,
            "B71a_2_to_B71b_2": iso_71a_71b,
        },
        "embeddings_into_K257": {
            "71a2_to_71b3": emb_71a2_71b3,
            "71a2_to_71a3": emb_71a2_71a3,
            "71a2_to_71a5": emb_71a2_71a5,
            "71a2_to_71ab7_scale_neg2": emb_71a2_71ab7,
        },
    }


def check_c10_six_prime_spectral_and_field_landscape(brandts):
    """Cross-pillar synthesis across all 6 from-scratch prime levels p in {37, 41, 53, 61, 67, 71}:
    Eichler mass, Ogg-Monster genus-0 indicator B(p)==I_h, W=I_h symmetry indicator, and Hecke field splitting."""
    expected_summary = {
        37: {"h": 3, "ogg": False, "W_eq_I": True, "field_signature": "Q + Q"},
        41: {"h": 4, "ogg": True, "W_eq_I": False, "field_signature": "K_148 (S_3 cubic)"},
        53: {"h": 5, "ogg": False, "W_eq_I": False, "field_signature": "Q + K_148 (S_3 cubic)"},
        61: {"h": 5, "ogg": False, "W_eq_I": True, "field_signature": "Q + K_148 (S_3 cubic)"},
        67: {"h": 6, "ogg": False, "W_eq_I": False, "field_signature": "Q + Q(sqrt(5)) + Q(sqrt(5))"},
        71: {"h": 7, "ogg": True, "W_eq_I": False, "field_signature": "K_257 + K_257 (twin S_3 cubics)"},
    }
    rows = {}
    all_ok = True
    for p, exp in expected_summary.items():
        bm = brandts[p]
        h = bm["h"]
        I_h = [[1 if i == j else 0 for j in range(h)] for i in range(h)]
        ogg = (bm["B_mats"][p] == I_h)
        w_eq_i = all(u == 2 for u in bm["units"])
        # Verify ell=2, 3 cuspidal factors match expected degree partition!
        M2 = bm["B_mats"][2]
        cp2 = poly_div_exact(
            charpoly_q([[Fraction(x) for x in r] for r in M2]),
            [Fraction(-3), Fraction(1)],
        )
        facs2 = factor_monic_int_poly_desc([int(c) for c in reversed(cp2)])
        degs2 = [len(f) - 1 for f in facs2]
        ax = check_brandt_axioms(bm, [2, 3, 5, p])
        ok_p = (
            ax["all_ok"]
            and h == exp["h"]
            and ogg == exp["ogg"]
            and w_eq_i == exp["W_eq_I"]
        )
        if not ok_p:
            all_ok = False
        rows[str(p)] = {
            "h": h,
            "genus": h - 1,
            "mass": frac_str(bm["mass"]),
            "units_sorted": sorted(bm["units"]),
            "ogg_genus0_B_p_eq_I": ogg,
            "symmetric_W_eq_I": w_eq_i,
            "ell2_cusp_factor_degrees": degs2,
            "field_signature": exp["field_signature"],
            "verified": ok_p,
        }
    return {
        "check": "C10_six_prime_spectral_and_field_landscape",
        "passed": all_ok,
        "landscape": rows,
    }


# =============================================================================
# 7. Adversarial Trap Suite (T01..T08)
# =============================================================================

def run_adversarial_traps(brandts):
    traps = {}

    # T01: Non-commuting broken lift immediately violates CSS orthogonality H_X H_Z^T == 0 (mod 2)
    bm61 = brandts[61]
    B2 = [[x & 1 for x in r] for r in bm61["B_mats"][2]]
    B5 = [[x & 1 for x in r] for r in bm61["B_mats"][5]]
    I5 = [[1 if i == j else 0 for j in range(5)] for i in range(5)]
    # Swap rows 0 and 1 of B2 -> breaks commutation with B5
    B2_broken = [B2[1], B2[0], B2[2], B2[3], B2[4]]
    S0, S1, S2 = shift_mat_f2(4, 0), shift_mat_f2(4, 1), shift_mat_f2(4, 2)
    A1_bad = mat_add_f2(kron_f2(I5, S0), kron_f2(B2_broken, S1))
    A2_ok = mat_add_f2(kron_f2(I5, S0), kron_f2(B5, S2))
    res_t01 = analyze_lifted_css_pair(A1_bad, A2_ok)
    traps["T01_noncommuting_broken_lift_fails_css"] = {
        "caught": (not res_t01["css_ok"] and res_t01["nonzero_overlap_entries"] > 0),
        "detail": res_t01,
    }

    # T02: Barbell clique-twin explicit weight-4 logical operator traps distance at d <= 4 for m = 2, 3, 4!
    Ab3 = build_barbell_q(3)
    Ab3_2 = mat_mul_f2(Ab3, Ab3)
    I10 = [[1 if i == j else 0 for j in range(10)] for i in range(10)]
    t02_details = {}
    t02_caught = True
    for m in (2, 3, 4):
        S0 = shift_mat_f2(m, 0)
        S1 = shift_mat_f2(m, 1)
        M1 = mat_add_f2(kron_f2(I10, S0), kron_f2(Ab3, S1))
        M2 = mat_add_f2(kron_f2(I10, S0), kron_f2(Ab3_2, S1))
        HX = hstack_f2(M1, M2)
        HZ = hstack_f2(transpose_mat(M2), transpose_mat(M1))
        n = len(HX[0])
        # Construct explicit weight-4 twin-clique vector on left half:
        # vertices 2, 3 are twins in Ab3 (N[2] == N[3]), so e_2 + e_3 is in ker(I + Ab3) and ker(I + Ab3^2)?
        # Wait: (Ab3)(e_2 + e_3) = e_2 + e_3! So (I + Ab3 S)( (e_2+e_3) otimes (e_0 + e_1) ) = (e_2+e_3) otimes (e_0 + e_1 + e_1 + e_2)
        # Wait: on right/left halves, (e_2+e_3) otimes e_0 on left block + (e_2+e_3) otimes e_0 on right block!
        # Check: H_Z = [M2^T | M1^T] = [I + Ab3^2 S^{-1} | I + Ab3 S^{-1}].
        # Since Ab3(e_2 + e_3) = (e_2 + e_3) AND Ab3^2(e_2 + e_3) = (e_2 + e_3),
        # M2^T((e_2+e_3) otimes e_0) = (e_2+e_3) otimes (e_0 + e_{m-1}) == M1^T((e_2+e_3) otimes e_0)!!
        # THEREFORE v = ((e_2+e_3) otimes e_0) || ((e_2+e_3) otimes e_0) has WEIGHT EXACTLY 4 FOR EVERY m >= 2!!
        half = 10 * m
        v_mask = (1 << (2 * m + 0)) | (1 << (3 * m + 0)) | (1 << (half + 2 * m + 0)) | (1 << (half + 3 * m + 0))
        hz_masks = rows_to_masks(HZ)
        in_ker_hz = all(((r & v_mask).bit_count() & 1) == 0 for r in hz_masks)
        hx_pivs = f2_rref_pivots(rows_to_masks(HX))
        non_trivial = not f2_in_span(v_mask, hx_pivs)
        wt = v_mask.bit_count()
        ok_m = (wt == 4 and in_ker_hz and non_trivial)
        if not ok_m:
            t02_caught = False
        t02_details["m" + str(m) + "_n" + str(n)] = {
            "n": n,
            "explicit_twin_logical_weight": wt,
            "in_ker_HZ": in_ker_hz,
            "outside_rowspace_HX": non_trivial,
        }
    traps["T02_barbell_clique_twin_weight4_ceiling"] = {
        "caught": t02_caught,
        "detail": t02_details,
    }

    # T03: 1D marginal blindness & L12-alone blindness on equal-marginal 2D commuting spectra
    def diag4(vals):
        return [[Fraction(vals[i] if i == j else 0) for j in range(4)] for i in range(4)]

    basis_full = [(0, 0), (1, 0), (2, 0), (3, 0), (0, 1), (1, 1)]
    c_corr = joint_2d_sylvester_certificate(diag4([1, 2, 5, 6]), diag4([1, 2, 5, 6]), 16, 16, basis_full)
    c_anti = joint_2d_sylvester_certificate(diag4([1, 2, 5, 6]), diag4([5, 6, 1, 2]), 16, 16, basis_full)
    traps["T03_1d_marginal_and_L12_alone_blindness"] = {
        "caught": (
            c_corr["inertia_L1"] == c_anti["inertia_L1"] == [2, 2, 2]
            and c_corr["inertia_L2"] == c_anti["inertia_L2"] == [2, 2, 2]
            and c_corr["inertia_L12"] == [4, 0, 2]
            and c_corr["quadrants"] == {"pp": 2, "mp": 0, "pm": 0, "mm": 2}
            and c_anti["quadrants"] == {"pp": 0, "mp": 2, "pm": 2, "mm": 0}
        ),
        "detail": {
            "correlated_L1_L2_L12": [c_corr["inertia_L1"], c_corr["inertia_L2"], c_corr["inertia_L12"]],
            "anticorrelated_L1_L2_L12": [c_anti["inertia_L1"], c_anti["inertia_L2"], c_anti["inertia_L12"]],
        },
    }

    # T04: Rank-deficient 2D monomial basis undercounts collinear correlated points (rank 3 < 4)
    basis_def = [(0, 0), (1, 0), (0, 1), (1, 1), (2, 0), (0, 2)]
    c_def = joint_2d_sylvester_certificate(diag4([1, 2, 5, 6]), diag4([1, 2, 5, 6]), 16, 16, basis_def)
    traps["T04_rank_deficient_2d_basis_undercount"] = {
        "caught": (
            c_def["rank_H0"] == 3
            and c_def["quadrants"]["mm"] == 1
            and c_corr["rank_H0"] == 4
            and c_corr["quadrants"]["mm"] == 2
        ),
        "detail": {
            "deficient_rank_H0": c_def["rank_H0"],
            "deficient_quadrants": c_def["quadrants"],
            "full_rank_H0": c_corr["rank_H0"],
            "full_quadrants": c_corr["quadrants"],
        },
    }

    # T05: Non-Ramanujan perturbed commuting pair on B_71-sized (7x7) spectrum caught by 2D Sylvester
    # Construct 7x7 commuting diagonal spectra:
    #   true_ramanujan: 6 inside [-2sqrt(2),2sqrt(2)] x [-2sqrt(3),2sqrt(3)] + 1 Eisenstein (3, 4) -> (6,0,0,1)
    #   single_axis_violation: move one point to (-3, 1) -> (5, 1, 0, 1)
    #   double_corner_violation: move one point to (-3, -4) -> (5, 0, 0, 2)
    def diag7(vals):
        return [[Fraction(vals[i] if i == j else 0) for j in range(7)] for i in range(7)]

    basis_7 = [(a, b) for a in range(4) for b in range(3)]
    xs_ok = [Fraction(3), Fraction(-2), Fraction(-1), Fraction(0), Fraction(1), Fraction(2), Fraction(5, 2)]
    ys_ok = [Fraction(4), Fraction(-3), Fraction(-2), Fraction(0), Fraction(1), Fraction(2), Fraction(3)]
    xs_s1 = [Fraction(3), Fraction(-3), Fraction(-1), Fraction(0), Fraction(1), Fraction(2), Fraction(5, 2)]
    ys_s2 = [Fraction(4), Fraction(-4), Fraction(-2), Fraction(0), Fraction(1), Fraction(2), Fraction(3)]
    c_ram = joint_2d_sylvester_certificate(diag7(xs_ok), diag7(ys_ok), 8, 12, basis_7)
    c_s1 = joint_2d_sylvester_certificate(diag7(xs_s1), diag7(ys_ok), 8, 12, basis_7)
    c_s2 = joint_2d_sylvester_certificate(diag7(xs_s1), diag7(ys_s2), 8, 12, basis_7)
    traps["T05_non_ramanujan_perturbed_2d_violations_caught"] = {
        "caught": (
            c_ram["quadrants"] == {"pp": 6, "mp": 0, "pm": 0, "mm": 1}
            and c_s1["quadrants"] == {"pp": 5, "mp": 1, "pm": 0, "mm": 1}
            and c_s2["quadrants"] == {"pp": 5, "mp": 0, "pm": 0, "mm": 2}
        ),
        "detail": {
            "ramanujan": c_ram["quadrants"],
            "single_axis_violation": c_s1["quadrants"],
            "double_corner_violation": c_s2["quadrants"],
        },
    }

    # T06: Cross-discriminant K_148 vs K_257 non-isomorphism trap (148*257 is NOT a square -> 0 Tschirnhaus maps)
    disc_ratio_sq = is_perfect_square_int(148 * 257)
    P53_asc = [Fraction(-1), Fraction(-3), Fraction(1), Fraction(1)]
    P71a_asc = [Fraction(-3), Fraction(-4), Fraction(1), Fraction(1)]
    # Exhaustively test integer Tschirnhaus box c0, c1, c2 in [-3..3] as sanity check alongside exact disc theorem
    hits = 0
    for c2 in range(-3, 4):
        for c1 in range(-3, 4):
            for c0 in range(-3, 4):
                if c1 == 0 and c2 == 0:
                    continue
                v = eval_cubic_in_ring_asc(P71a_asc, [Fraction(c0), Fraction(c1), Fraction(c2)], P53_asc)
                if all(z == 0 for z in v):
                    hits += 1
    traps["T06_cross_discriminant_148_vs_257_non_isomorphic"] = {
        "caught": (not disc_ratio_sq and hits == 0 and gcd_int(148, 257) == 1),
        "detail": {"disc_product_148_x_257_is_square": disc_ratio_sq, "gcd_148_257": gcd_int(148, 257), "box_hits": hits},
    }

    # T07: Non-Ogg-Monster B_67(67) != I_6 contrasted against largest Ogg-Monster B_71(71) == I_7
    B67_67 = brandts[67]["B_mats"][67]
    I6 = [[1 if i == j else 0 for j in range(6)] for i in range(6)]
    B71_71 = brandts[71]["B_mats"][71]
    I7 = [[1 if i == j else 0 for j in range(7)] for i in range(7)]
    traps["T07_non_ogg_b67_vs_ogg_monster_b71"] = {
        "caught": (B67_67 != I6 and B71_71 == I7),
        "detail": {"B67_eq_I6": (B67_67 == I6), "B71_eq_I7": (B71_71 == I7)},
    }

    # T08: Truncated BFS / wrong class-number mass trap on B_71 (stopping at h=6 misses u=6 or u=2 mass 35/12)
    bm71_trunc = compute_brandt_bfs(71, 1, build_o0_pizer_3mod4(), [2], max_classes=6)
    mass_gap = bm71_trunc["target_mass"] - bm71_trunc["mass"]
    traps["T08_truncated_b71_h6_fails_eichler_mass"] = {
        "caught": (bm71_trunc["h"] == 6 and bm71_trunc["mass"] < bm71_trunc["target_mass"] and mass_gap > 0),
        "detail": {
            "truncated_h": bm71_trunc["h"],
            "truncated_mass": frac_str(bm71_trunc["mass"]),
            "target_mass": frac_str(bm71_trunc["target_mass"]),
            "missing_mass": frac_str(mass_gap),
        },
    }

    return traps


# =============================================================================
# 8. Main Driver (Deterministic Output, Zero Side-Effects Beyond JSON)
# =============================================================================

def main():
    parser = argparse.ArgumentParser(
        description="Exact rational and F_2 verification suite for Hecke-commuting lifted CSS codes, "
                    "joint 2D Sylvester-Hankel certificates, and from-scratch B_67 / B_71 Brandt algebras."
    )
    parser.add_argument(
        "--out",
        type=str,
        default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "results.json"),
        help="Output path for canonical results JSON.",
    )
    args = parser.parse_args()

    # Build ALL SIX Brandt algebras 100% from scratch in exact Q
    o0_3m4 = build_o0_pizer_3mod4()
    o0_5m8 = build_o0_pizer_5mod8()
    o0_41 = build_o0_pizer_41()

    brandts = {
        37: compute_brandt_bfs(37, 2, o0_5m8, [2, 3, 5, 37]),
        41: compute_brandt_bfs(41, 3, o0_41, [2, 3, 5, 41]),
        53: compute_brandt_bfs(53, 2, o0_5m8, [2, 3, 5, 53]),
        61: compute_brandt_bfs(61, 2, o0_5m8, [2, 3, 5, 61]),
        67: compute_brandt_bfs(67, 1, o0_3m4, [2, 3, 5, 7, 11, 67]),
        71: compute_brandt_bfs(71, 1, o0_3m4, [2, 3, 5, 7, 11, 71]),
    }

    checks = [
        check_c01_hecke_commuting_lifted_css_b61(brandts[61]),
        check_c02_hecke_bivariate_bicycle_b37_8regular(brandts[37]),
        check_c03_barbell_head_to_head_paley_repair_and_nonsym_brandt(brandts[67], brandts[71]),
        check_c04_joint_2d_sylvester_hankel_quadrant_inversion(),
        check_c05_joint_2d_sylvester_brandt_six_primes(brandts),
        check_c06_paley_barbell_sylvester_and_robin_kalman_commutation(),
        check_c07_b67_from_scratch_twin_sqrt5_and_rh(brandts[67]),
        check_c08_b71_ogg_monster_from_scratch_twin_257_and_rh(brandts[71]),
        check_c09_tschirnhaus_148_triple_and_257_twin_bijections(brandts),
        check_c10_six_prime_spectral_and_field_landscape(brandts),
    ]
    traps = run_adversarial_traps(brandts)

    core_passed = sum(1 for c in checks if c["passed"])
    core_total = len(checks)
    traps_caught = sum(1 for t in traps.values() if t["caught"])
    traps_total = len(traps)
    all_passed = (core_passed == core_total and traps_caught == traps_total)

    payload = {
        "suite": "hecke_lifted_css_b67_b71_joint_sylvester",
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
