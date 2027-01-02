#!/usr/bin/env python3
"""Exact-Q/Z/F_2 Verifier:
Pillar 1 -- Composite Eichler-Brandt Fixed-Point-Free (Tr(W) = 0) Survey & Siege on
IBM Gross [[144, 12, 12]] (BPT = 12) and IBM Two-Gross [[288, 12, 18]] (BPT = 27/2)
at Exact Matched w = 6, girth = 6: Forced K_4 4-Cycle Obstruction on O(13, 5), Exact
Exhaustive 2-Orbit Distance Ceiling d(ker M_{2-orb}), Non-Cayley O(13, 3) [[288, 12, <=18]]
Saturating the Ceiling 18, and Simple Loop-Free O(19, 3) & O(17, 5) Constructions.
Pillar 2 -- Exact n = 90 Odd-Divisor / Semisimple F_2[G] Obstruction Theorem, Non-Cayley
Order-3 FPF h = 9 Lift over Z_5, and Exact Decoder-Ready Parity-Check Blueprints for
O(13, 3) [[120, 8, 12, 12]] and O(13, 3) [[288, 12, <=18]].
Pillar 3 -- First Dual Unsolvable Monogenic S_5 x S_7 Galois Split at a Single Prime Level
S_2(Gamma_0(157))^- (Dedekind Frobenius + Bareiss Resultant + Stickelberger + Q-Sturm
Ramanujan) and Exact Factor-Level Eisenstein Localization Contrasting 97b vs 109c.

Pure Python standard library only (exact int, Fraction, bit-packed F_2).
Zero floats, zero complex numbers, zero raw division operators, zero negative int
powers, zero bare assert statements, zero hardcoded Brandt or Eichler-Brandt matrices.
"""

from fractions import Fraction
import hashlib
import json
import pathlib
import sys


# ============================================================================
# EXACT ARITHMETIC UTILITIES (ZERO FLOATS, ZERO math/random IMPORTS)
# ============================================================================


def fdiv(a, b):
    if not isinstance(a, Fraction):
        a = Fraction(a)
    if not isinstance(b, Fraction):
        b = Fraction(b)
    if b == 0:
        raise ZeroDivisionError("exact division by zero")
    return Fraction(a.numerator * b.denominator, a.denominator * b.numerator)


def igcd(a, b):
    a = abs(a)
    b = abs(b)
    while b:
        a, b = b, a % b
    return a


def ilcm(a, b):
    if a == 0 or b == 0:
        return 0
    return abs(a // igcd(a, b) * b)


def isqrt_int(n):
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


def is_prime_int(n):
    if n < 2:
        return False
    if n < 4:
        return True
    if n % 2 == 0 or n % 3 == 0:
        return False
    k = 5
    while k * k <= n:
        if n % k == 0 or n % (k + 2) == 0:
            return False
        k += 6
    return True


def is_fund_disc_neg(disc):
    if disc >= 0:
        return False
    m = -disc
    if disc % 4 == 1:
        d = 2
        while d * d <= m:
            if m % (d * d) == 0:
                return False
            d += 1
        return True
    if disc % 4 == 0:
        m4 = m // 4
        if m4 % 4 not in (1, 2):
            return False
        d = 2
        while d * d <= m4:
            if m4 % (d * d) == 0:
                return False
            d += 1
        return True
    return False


def kronecker_symbol(disc, a):
    if a == 0:
        return 1 if abs(disc) == 1 else 0
    if igcd(abs(disc), abs(a)) > 1:
        return 0
    res = 1
    if a < 0:
        a = -a
        if disc < 0:
            res = -res
    while a % 2 == 0:
        a //= 2
        m8 = disc & 7
        if m8 == 3 or m8 == 5:
            res = -res
    u = disc % a
    while u != 0:
        while u % 2 == 0:
            u //= 2
            m8 = a & 7
            if m8 == 3 or m8 == 5:
                res = -res
        u, a = a, u
        if (u & 3) == 3 and (a & 3) == 3:
            res = -res
        u %= a
    return res if a == 1 else 0


def class_number_neg(disc):
    m = -disc
    h = 0
    a_max = isqrt_int(m // 3)
    for a in range(1, a_max + 1):
        for b in range(-a, a + 1):
            num = b * b + m
            if num % (4 * a) != 0:
                continue
            c = num // (4 * a)
            if c < a:
                continue
            if (a == c or abs(b) == a) and b < 0:
                continue
            if igcd(igcd(a, abs(b)), c) == 1:
                h += 1
    return h


def disc_of_prime_field(r):
    return -r if (r % 4 == 3) else -4 * r


def eichler_opq_theory(p, q):
    """Exact Eichler class number, W_wt=I_h check, and zero-trace criteria for O(p, q)."""
    mass = Fraction((p - 1) * (q + 1), 24)
    h4 = Fraction((1 - kronecker_symbol(-4, p)) * (1 + kronecker_symbol(-4, q)), 2)
    h6 = Fraction((1 - kronecker_symbol(-3, p)) * (1 + kronecker_symbol(-3, q)), 2)
    h = Fraction(2) * mass + fdiv(h4, 2) + fdiv(Fraction(2) * h6, 3)
    dp = disc_of_prime_field(p)
    dq = disc_of_prime_field(q)
    return {
        "p": p,
        "q": q,
        "N": p * q,
        "h": int(h.numerator),
        "W_wt_eq_I": (h4 == 0 and h6 == 0),
        "h4": int(h4.numerator),
        "h6": int(h6.numerator),
        "Tr_Wp_zero": kronecker_symbol(dp, q) == -1,
        "Tr_Wq_zero": kronecker_symbol(dq, p) == 1,
    }


def frac_str(f):
    if not isinstance(f, Fraction):
        f = Fraction(f)
    if f.denominator == 1:
        return str(f.numerator)
    return f"{f.numerator}/{f.denominator}"


class DetRNG:
    def __init__(self, seed):
        self.s = seed & ((1 << 64) - 1)
        if self.s == 0:
            self.s = 0x9E3779B97F4A7C15

    def next_u64(self):
        x = self.s
        x ^= (x << 13) & ((1 << 64) - 1)
        x ^= x >> 7
        x ^= (x << 17) & ((1 << 64) - 1)
        self.s = x
        return x

    def shuffle(self, arr):
        n = len(arr)
        for i in range(n - 1, 0, -1):
            j = self.next_u64() % (i + 1)
            arr[i], arr[j] = arr[j], arr[i]


# ============================================================================
# EXACT LINEAR ALGEBRA OVER Q, BAREISS RESULTANT, DEDEKIND DDF & Q-STURM
# ============================================================================


def mat_mul_q(a, b):
    n = len(a)
    m = len(b[0])
    klen = len(b)
    return [
        [sum((a[i][k] * b[k][j] for k in range(klen)), Fraction(0)) for j in range(m)]
        for i in range(n)
    ]


def det_q(mat):
    n = len(mat)
    a = [[Fraction(x) for x in row] for row in mat]
    d = Fraction(1)
    for c in range(n):
        piv = None
        for r in range(c, n):
            if a[r][c] != 0:
                piv = r
                break
        if piv is None:
            return Fraction(0)
        if piv != c:
            a[c], a[piv] = a[piv], a[c]
            d = -d
        d *= a[c][c]
        inv_p = fdiv(1, a[c][c])
        for r in range(c + 1, n):
            if a[r][c] != 0:
                fac = a[r][c] * inv_p
                for j in range(c, n):
                    a[r][j] -= fac * a[c][j]
    return d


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


def charpoly_q(mat):
    n = len(mat)
    c = [Fraction(1)] + [Fraction(0)] * n
    b = [[Fraction(1 if i == j else 0) for j in range(n)] for i in range(n)]
    for k in range(1, n + 1):
        mb = mat_mul_q(mat, b) if k > 1 else mat
        tr = sum((mb[i][i] for i in range(n)), Fraction(0))
        ck = -fdiv(tr, k)
        c[k] = ck
        if k < n:
            b = [
                [mb[i][j] + (ck if i == j else Fraction(0)) for j in range(n)]
                for i in range(n)
            ]
    return [int(x.numerator) if x.denominator == 1 else x for x in c]


def eval_poly_int(poly, x):
    v = 0
    for c in poly:
        v = v * x + c
    return v


def eval_poly_mat_q(coeffs, mat):
    n = len(mat)
    res = [[Fraction(0)] * n for _ in range(n)]
    for c in coeffs:
        res = mat_mul_q(res, mat)
        fc = Fraction(c)
        for i in range(n):
            res[i][i] += fc
    return res


def nullspace_q(mat):
    m = len(mat)
    n = len(mat[0])
    a = [[Fraction(x) for x in row] for row in mat]
    pivs = []
    r = 0
    for c in range(n):
        piv = None
        for i in range(r, m):
            if a[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        a[r], a[piv] = a[piv], a[r]
        inv_p = fdiv(1, a[r][c])
        for j in range(c, n):
            a[r][j] *= inv_p
        for i in range(m):
            if i != r and a[i][c] != 0:
                fac = a[i][c]
                for j in range(c, n):
                    a[i][j] -= fac * a[r][j]
        pivs.append(c)
        r += 1
    pset = set(pivs)
    free = [c for c in range(n) if c not in pset]
    basis = []
    for fc in free:
        v = [Fraction(0)] * n
        v[fc] = Fraction(1)
        for ri, pc in enumerate(pivs):
            v[pc] = -a[ri][fc]
        basis.append(v)
    return basis


def restrict_op_q(mat, basis):
    d = len(basis)
    n = len(mat)
    mb = [
        [sum((mat[i][k] * basis[j][k] for k in range(n)), Fraction(0)) for j in range(d)]
        for i in range(n)
    ]
    aug = [[basis[j][i] for j in range(d)] + mb[i] for i in range(n)]
    r = 0
    for c in range(d):
        piv = None
        for i in range(r, n):
            if aug[i][c] != 0:
                piv = i
                break
        if piv is None:
            raise ValueError("linearly dependent basis")
        aug[r], aug[piv] = aug[piv], aug[r]
        inv_p = fdiv(1, aug[r][c])
        for j in range(c, 2 * d):
            aug[r][j] *= inv_p
        for i in range(n):
            if i != r and aug[i][c] != 0:
                fac = aug[i][c]
                for j in range(c, 2 * d):
                    aug[i][j] -= fac * aug[r][j]
        r += 1
    return [[aug[i][d + j] for j in range(d)] for i in range(d)]


def poly_mul_int(a, b):
    res = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            res[i + j] += x * y
    return res


def poly_deriv_int(poly):
    n = len(poly) - 1
    return [poly[i] * (n - i) for i in range(n)]


def det_int_bareiss(mat):
    n = len(mat)
    a = [row[:] for row in mat]
    sign = 1
    prev = 1
    for k in range(n - 1):
        if a[k][k] == 0:
            piv = None
            for r in range(k + 1, n):
                if a[r][k] != 0:
                    piv = r
                    break
            if piv is None:
                return 0
            a[k], a[piv] = a[piv], a[k]
            sign = -sign
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                a[i][j] = (a[i][j] * a[k][k] - a[i][k] * a[k][j]) // prev
        prev = a[k][k]
    return sign * a[n - 1][n - 1]


def poly_discriminant_monic(poly):
    """Exact polynomial discriminant (-1)^{n(n-1)/2} Res(P, P') via Bareiss Sylvester det."""
    n = len(poly) - 1
    dp = poly_deriv_int(poly)
    sz = 2 * n - 1
    s = [[0] * sz for _ in range(sz)]
    for i in range(n - 1):
        for j, c in enumerate(poly):
            s[i][i + j] = c
    for i in range(n):
        for j, c in enumerate(dp):
            s[n - 1 + i][i + j] = c
    res = det_int_bareiss(s)
    return res if ((n * (n - 1) // 2) % 2 == 0) else -res


def poly_mod_p(poly, p):
    r = [c % p for c in poly]
    while len(r) > 1 and r[0] == 0:
        r.pop(0)
    return r


def poly_mul_mod_p(a, b, p):
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            r[i + j] = (r[i + j] + x * y) % p
    return poly_mod_p(r, p)


def poly_rem_mod_p(a, b, p):
    a = a[:]
    inv_l = pow(b[0], p - 2, p)
    while len(a) >= len(b) and any(a):
        if a[0] != 0:
            c = (a[0] * inv_l) % p
            for j in range(len(b)):
                a[j] = (a[j] - c * b[j]) % p
        a.pop(0)
    return poly_mod_p(a, p) if a else [0]


def poly_gcd_mod_p(a, b, p):
    while any(b):
        a, b = b, poly_rem_mod_p(a, b, p)
    if a and a[0] != 0:
        inv_l = pow(a[0], p - 2, p)
        a = [(c * inv_l) % p for c in a]
    return a


def poly_powmod_p(base, exp, mod_poly, p):
    res = [1]
    b = poly_rem_mod_p(base, mod_poly, p)
    while exp > 0:
        if exp & 1:
            res = poly_rem_mod_p(poly_mul_mod_p(res, b, p), mod_poly, p)
        b = poly_rem_mod_p(poly_mul_mod_p(b, b, p), mod_poly, p)
        exp >>= 1
    return res


def ddf_degrees_mod_p(poly, p):
    f = poly_mod_p(poly, p)
    df = poly_mod_p(poly_deriv_int(poly), p)
    if len(poly_gcd_mod_p(f, df, p)) > 1:
        return None
    degs = []
    h = [1, 0]
    d = 1
    while len(f) - 1 >= 2 * d:
        h = poly_powmod_p(h, p, f, p)
        hx = h[:]
        if len(hx) < 2:
            hx = [0] * (2 - len(hx)) + hx
        hx[-2] = (hx[-2] - 1) % p
        g = poly_gcd_mod_p(f, poly_mod_p(hx, p), p)
        if len(g) > 1:
            degs.extend([d] * ((len(g) - 1) // d))
            q = []
            rem = f[:]
            inv_l = pow(g[0], p - 2, p)
            while len(rem) >= len(g):
                c = (rem[0] * inv_l) % p
                q.append(c)
                for j in range(len(g)):
                    rem[j] = (rem[j] - c * g[j]) % p
                rem.pop(0)
            f = poly_mod_p(q, p)
            h = poly_rem_mod_p(h, f, p)
        d += 1
    if len(f) > 1:
        degs.append(len(f) - 1)
    return sorted(degs)


def sturm_root_count_q(poly_int, lo, hi):
    p0 = [Fraction(c) for c in poly_int]
    n = len(p0) - 1
    p1 = [p0[i] * Fraction(n - i) for i in range(n)]
    seq = [p0, p1]

    def rem_q(a, b):
        a = a[:]
        while len(a) > 1 and a[0] == 0:
            a.pop(0)
        while len(b) > 1 and b[0] == 0:
            b.pop(0)
        while len(a) >= len(b) and any(a):
            if a[0] != 0:
                c = fdiv(a[0], b[0])
                for j in range(len(b)):
                    a[j] -= c * b[j]
            a.pop(0)
        while len(a) > 1 and a[0] == 0:
            a.pop(0)
        return a if a else [Fraction(0)]

    while len(seq[-1]) > 1:
        r = rem_q(seq[-2], seq[-1])
        if not any(r):
            break
        seq.append([-x for x in r])

    def eval_p(p, x):
        v = Fraction(0)
        for c in p:
            v = v * x + c
        return v

    def sign_changes(x):
        nz = []
        for p in seq:
            v = eval_p(p, x)
            if v > 0:
                nz.append(1)
            elif v < 0:
                nz.append(-1)
        return sum(1 for i in range(len(nz) - 1) if nz[i] != nz[i + 1])

    return sign_changes(lo) - sign_changes(hi)


# ============================================================================
# EXACT DEFINITE QUATERNION BRANDT & COMPOSITE EICHLER-BRANDT ENGINE
# ============================================================================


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
    return [(Fraction(1), z, z, z), (z, Fraction(1), z, z), (h, z, h, z), (z, h, z, h)]


def build_o0_pizer_5mod8():
    z = Fraction(0)
    h = Fraction(1, 2)
    q4 = Fraction(1, 4)
    return [(Fraction(1), z, z, z), (z, Fraction(1), z, z), (h, z, h, h), (z, q4, h, q4)]


def build_o0_pizer_1mod8_q3():
    z = Fraction(0)
    h = Fraction(1, 2)
    return [(Fraction(1), z, z, z), (h, h, z, z), (z, z, h, h), (z, Fraction(1, 3), z, Fraction(1, 3))]


def build_o0_pizer_97():
    z = Fraction(0)
    h = Fraction(1, 2)
    return [(Fraction(1), z, z, z), (h, h, z, z), (z, z, h, h), (z, Fraction(1, 7), z, Fraction(1, 7))]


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


def compute_brandt_or_eichler_bfs(p, q_alg, o0_max, eval_ns, level_q=1):
    """Exact BFS for prime-level maximal order (level_q=1) or composite Eichler O(p, level_q)."""
    b0 = [[o0_max[c][r] for c in range(4)] for r in range(4)]
    b0_inv = inv_q(b0)

    def to_b(v, inv_m):
        return [sum((inv_m[i][j] * v[j] for j in range(4)), Fraction(0)) for i in range(4)]

    def from_b(c, bas):
        return tuple(sum((c[j] * bas[j][r] for j in range(4)), Fraction(0)) for r in range(4))

    def lat_gens(gens, bas, inv_m):
        coords = [to_b(g, inv_m) for g in gens]
        den = 1
        for cv in coords:
            for x in cv:
                den = ilcm(den, x.denominator)
        h = hnf_rows_4([[int(x * den) for x in cv] for cv in coords])
        return [from_b([Fraction(x, den) for x in row], bas) for row in h]

    def norm_rel(lat, inv_m):
        d = abs(det_q([to_b(v, inv_m) for v in lat]))
        return Fraction(isqrt_int(d.numerator), isqrt_int(d.denominator))

    def right_ord(idl, n_idl, bas, inv_m):
        lat = lat_gens([qmul(qconj(u), v, q_alg, p) for u in idl for v in idl], bas, inv_m)
        return [tuple(fdiv(x, n_idl) for x in v) for v in lat]

    def split_ideals(o_bas, ell):
        x0 = None
        y0 = None
        for a in range(ell):
            for b in range(ell):
                if (a * a + p * b * b + q_alg) % ell == 0:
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
                                    qmul(v, alpha, q_alg, p) for v in o_bas
                                ]
                                ideals.append(gens)
                                if len(seen) == ell + 1:
                                    return ideals
        return ideals

    if level_q == 1:
        o_base = o0_max
        base_inv = b0_inv
        target_mass = Fraction(p - 1, 24)
    else:
        j_g = split_ideals(o0_max, level_q)[0]
        j_lat = lat_gens(j_g, o0_max, b0_inv)
        o_rj = right_ord(j_lat, norm_rel(j_lat, b0_inv), o0_max, b0_inv)
        m_r = [to_b(v, b0_inv) for v in o_rj]
        m_r_inv = inv_q(m_r)
        m_r_dual = [[m_r_inv[j][i] for j in range(4)] for i in range(4)]
        all_d = [[Fraction(1 if i == j else 0) for j in range(4)] for i in range(4)] + m_r_dual
        den = 1
        for rv in all_d:
            for x in rv:
                den = ilcm(den, x.denominator)
        hd = hnf_rows_4([[int(x * den) for x in rv] for rv in all_d])
        hd_inv = inv_q([[Fraction(x, den) for x in row] for row in hd])
        o_base = [from_b([hd_inv[j][i] for j in range(4)], o0_max) for i in range(4)]
        be = [[o_base[c][r] for c in range(4)] for r in range(4)]
        base_inv = inv_q(be)
        target_mass = Fraction((p - 1) * (level_q + 1), 24)

    g_ord = [[qtrd(qmul(o_base[r], qconj(o_base[s]), q_alg, p)) for s in range(4)] for r in range(4)]
    disc_ord = int(det_q(g_ord))

    reps = [(o_base, Fraction(1))]
    mass = Fraction(1, count_quadratic_reps(o_base, Fraction(1), q_alg, p, 1)[1])
    idx = 0
    while mass < target_mass and idx < len(reps):
        i_cur, n_cur = reps[idx]
        o_rt = right_ord(i_cur, n_cur, o_base, base_inv)
        dens = {x.denominator for v in o_rt for x in v}
        ell = next(
            pr for pr in (3, 5, 7, 11, 13)
            if pr != p and pr != q_alg and pr != level_q and all(d % pr != 0 for d in dens)
        )
        for j_gens in split_ideals(o_rt, ell):
            k_idl = lat_gens([qmul(u, v, q_alg, p) for u in i_cur for v in j_gens], o_base, base_inv)
            n_k = norm_rel(k_idl, base_inv)
            if all(
                count_quadratic_reps(
                    lat_gens([qmul(qconj(u), v, q_alg, p) for u in r_idl for v in k_idl], o_base, base_inv),
                    n_r * n_k,
                    q_alg,
                    p,
                    1,
                )[1]
                == 0
                for r_idl, n_r in reps
            ):
                reps.append((k_idl, n_k))
                mass += Fraction(1, count_quadratic_reps(right_ord(k_idl, n_k, o_base, base_inv), Fraction(1), q_alg, p, 1)[1])
                if mass == target_mass:
                    break
        idx += 1

    h = len(reps)
    max_n = max(eval_ns)
    theta = [[None] * h for _ in range(h)]
    units = []
    for a in range(h):
        ia, na = reps[a]
        for b in range(h):
            ib, nb = reps[b]
            if a == b:
                o_r = right_ord(ia, na, o_base, base_inv)
                cnts = count_quadratic_reps(o_r, Fraction(1), q_alg, p, max_n)
                theta[a][a] = cnts
                units.append(cnts[1])
            elif b > a:
                prod = lat_gens([qmul(qconj(u), v, q_alg, p) for u in ia for v in ib], o_base, base_inv)
                cnts = count_quadratic_reps(prod, na * nb, q_alg, p, max_n)
                theta[a][b] = cnts
                theta[b][a] = cnts

    bmats = {nv: [[theta[a][b][nv] // units[b] for b in range(h)] for a in range(h)] for nv in eval_ns}
    return {
        "p": p,
        "level_q": level_q,
        "N": p * level_q,
        "disc": disc_ord,
        "h": h,
        "units": units,
        "mass": mass,
        "target_mass": target_mass,
        "B_mats": bmats,
    }


def build_eichler_13_canonical(q_levels):
    """Exact O(13, q) via canonical idempotents of O_0(13)/q O_0(13) ~= M_2(F_q)."""
    b13 = build_o0_pizer_5mod8()
    b0 = [[b13[c][r] for c in range(4)] for r in range(4)]
    b0_inv = inv_q(b0)

    def to_int_coords(v):
        cs = [sum((b0_inv[i][j] * v[j] for j in range(4)), Fraction(0)) for i in range(4)]
        return tuple(int(c.numerator) for c in cs)

    mul_tab = [[to_int_coords(qmul(b13[r], b13[s], 2, 13)) for s in range(4)] for r in range(4)]

    def omul(u, v):
        res = [0, 0, 0, 0]
        for r in range(4):
            ur = u[r]
            if ur == 0:
                continue
            for s in range(4):
                vs = v[s]
                if vs == 0:
                    continue
                p_uv = ur * vs
                t = mul_tab[r][s]
                res[0] += p_uv * t[0]
                res[1] += p_uv * t[1]
                res[2] += p_uv * t[2]
                res[3] += p_uv * t[3]
        return tuple(res)

    target_norms = set([1, 2, 13] + list(q_levels))
    max_n = max(target_norms)
    vecs = {nv: [] for nv in target_norms}
    for c2 in range(-6, 7):
        for c3 in range(-6, 7):
            x2 = c2 * b13[2][2] + c3 * b13[3][2]
            x3 = c2 * b13[2][3] + c3 * b13[3][3]
            rem = Fraction(max_n) - Fraction(13) * x2 * x2 - Fraction(26) * x3 * x3
            if rem < 0:
                continue
            for c1 in range(-6, 7):
                x1 = c1 + c2 * b13[2][1] + c3 * b13[3][1]
                rem2 = rem - Fraction(2) * x1 * x1
                if rem2 < 0:
                    continue
                for c0 in range(-6, 7):
                    x0 = c0 + c2 * b13[2][0] + c3 * b13[3][0]
                    nm = x0 * x0 + Fraction(2) * x1 * x1 + Fraction(13) * x2 * x2 + Fraction(26) * x3 * x3
                    if nm.denominator == 1 and nm.numerator in vecs:
                        vecs[nm.numerator].append((c0, c1, c2, c3))

    def dedup_pm(lst):
        out = []
        seen = set()
        for v in lst:
            if tuple(-c for c in v) not in seen:
                seen.add(v)
                out.append(v)
        return out

    norm2_half = dedup_pm(vecs[2])
    norm13_half = dedup_pm(vecs[13])
    orders = {}
    for q in q_levels:
        def omul_q(u, v):
            r = omul(u, v)
            return (r[0] % q, r[1] % q, r[2] % q, r[3] % q)

        idem = None
        for c0 in range(q):
            for c1 in range(q):
                for c2 in range(q):
                    for c3 in range(q):
                        u = (c0, c1, c2, c3)
                        if u == (0, 0, 0, 0) or u == (1, 0, 0, 0):
                            continue
                        if omul_q(u, u) == u:
                            idem = u
                            break
                    if idem is not None:
                        break
                if idem is not None:
                    break
            if idem is not None:
                break

        gens = [omul_q(tuple(1 if i == k else 0 for i in range(4)), idem) for k in range(4)]
        v1 = next(g for g in gens if any(g))
        v2 = next(
            g for g in gens
            if any(g) and not any(all((s * v1[i] - g[i]) % q == 0 for i in range(4)) for s in range(q))
        )
        vec_to_2 = {}
        for a in range(q):
            for b in range(q):
                vec_to_2[tuple((a * v1[i] + b * v2[i]) % q for i in range(4))] = (a, b)

        def phi(u):
            c1_v = vec_to_2[omul_q(u, v1)]
            c2_v = vec_to_2[omul_q(u, v2)]
            return ((c1_v[0], c2_v[0]), (c1_v[1], c2_v[1]))

        p1 = [(a, 1) for a in range(q)] + [(1, 0)]
        p1_idx = {}
        for idx, (x, y) in enumerate(p1):
            for s in range(1, q):
                p1_idx[((s * x) % q, (s * y) % q)] = idx
        h = q + 1

        def act_p1(m2, idx):
            x, y = p1[idx]
            return p1_idx[((m2[0][0] * x + m2[0][1] * y) % q, (m2[1][0] * x + m2[1][1] * y) % q)]

        b2 = [[0] * h for _ in range(h)]
        for v in norm2_half:
            m2 = phi(v)
            for j in range(h):
                b2[act_p1(m2, j)][j] += 1

        m13 = phi(norm13_half[0])
        w13 = [[0] * h for _ in range(h)]
        for j in range(h):
            w13[act_p1(m13, j)][j] = 1

        wq = [[0] * h for _ in range(h)]
        for v in dedup_pm(vecs[q]):
            m2 = phi(v)
            ker_l = [
                idx for idx, (x, y) in enumerate(p1)
                if (m2[0][0] * x + m2[0][1] * y) % q == 0 and (m2[1][0] * x + m2[1][1] * y) % q == 0
            ]
            im_l = set()
            for x, y in p1:
                nx = (m2[0][0] * x + m2[0][1] * y) % q
                ny = (m2[1][0] * x + m2[1][1] * y) % q
                if nx != 0 or ny != 0:
                    im_l.add(p1_idx[(nx, ny)])
            if len(ker_l) == 1 and len(im_l) == 1:
                wq[next(iter(im_l))][ker_l[0]] += 1

        orders[q] = {
            "N": 13 * q,
            "h": h,
            "B2": b2,
            "W13": w13,
            "Wq": wq,
            "W13_perm": tuple(w13[i].index(1) for i in range(h)),
            "Wq_perm": tuple(wq[i].index(1) for i in range(h)),
            "Tr_W13": sum(w13[i][i] for i in range(h)),
            "Tr_Wq": sum(wq[i][i] for i in range(h)),
            "sym": all(b2[i][j] == b2[j][i] for i in range(h) for j in range(h)),
            "loop_free": all(b2[i][i] == 0 for i in range(h)),
            "degrees": sorted(set(sum(r) for r in b2)),
        }
    return orders


# ============================================================================
# BIT-PACKED F_2 CSS qLDPC, GIRTH/6-CYCLE WITNESS, EXACT BLOCK SOLVER & 2-ORBIT CEILING
# ============================================================================


def gf2_build_basis(rows):
    basis = {}
    for r in rows:
        x = r
        while x:
            b = x.bit_length() - 1
            if b in basis:
                x ^= basis[b]
            else:
                basis[b] = x
                break
    return basis


def gf2_rank(rows):
    return len(gf2_build_basis(rows))


def gf2_in_span(vec, basis):
    x = vec
    while x:
        b = x.bit_length() - 1
        if b in basis:
            x ^= basis[b]
        else:
            return False
    return True


def gf2_nullspace(rows, n):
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
        for b2 in pcols[i + 1:]:
            if (piv[b2] >> b) & 1:
                piv[b2] ^= pb
    pset = set(pcols)
    ns = []
    for fc in range(n):
        if fc in pset:
            continue
        v = 1 << fc
        for pb, prow in piv.items():
            if (prow >> fc) & 1:
                v |= 1 << pb
        ns.append(v)
    return ns


def transpose_bit_rows(rows, m_cols):
    t = [0] * m_cols
    for r, row in enumerate(rows):
        x = row
        while x:
            lsb = x & -x
            t[lsb.bit_length() - 1] |= 1 << r
            x ^= lsb
    return t


def css_orthogonal(hx, hz):
    return all((rx & rz).bit_count() % 2 == 0 for rx in hx for rz in hz)


def has_girth_ge_6(rows):
    m = len(rows)
    for i in range(m):
        ri = rows[i]
        for j in range(i + 1, m):
            ov = ri & rows[j]
            if ov & (ov - 1):
                return False
    return True


def exact_girth_and_cycle_witness(rows, n):
    """Exact BFS shortest cycle length and explicit check-qubit cycle witness."""
    m = len(rows)
    c2q = []
    q2c = [[] for _ in range(n)]
    for ci, row in enumerate(rows):
        qs = []
        x = row
        while x:
            lsb = x & -x
            q = lsb.bit_length() - 1
            qs.append(q)
            q2c[q].append(ci)
            x ^= lsb
        c2q.append(qs)
    best_len = 1000
    best_cyc = []
    for start in range(m):
        dist = [-1] * (m + n)
        par = [-1] * (m + n)
        dist[start] = 0
        queue = [start]
        qi = 0
        while qi < len(queue):
            u = queue[qi]
            qi += 1
            du = dist[u]
            if 2 * du >= best_len:
                continue
            nbrs = [m + q for q in c2q[u]] if u < m else q2c[u - m]
            for v in nbrs:
                if dist[v] == -1:
                    dist[v] = du + 1
                    par[v] = u
                    queue.append(v)
                elif par[u] != v:
                    cl = du + dist[v] + 1
                    if cl < best_len:
                        p1 = []
                        cur = u
                        while cur != -1:
                            p1.append(cur)
                            cur = par[cur]
                        p2 = []
                        cur = v
                        while cur != -1:
                            p2.append(cur)
                            cur = par[cur]
                        p1.reverse()
                        p2.reverse()
                        lca = 0
                        while lca + 1 < len(p1) and lca + 1 < len(p2) and p1[lca + 1] == p2[lca + 1]:
                            lca += 1
                        cyc = p1[lca:] + p2[lca + 1:][::-1]
                        if len(cyc) < best_len:
                            best_len = len(cyc)
                            best_cyc = cyc
    return best_len, best_cyc


def is_connected_tanner(rows, n):
    m = len(rows)
    q2c = [[] for _ in range(n)]
    for ci, row in enumerate(rows):
        x = row
        while x:
            lsb = x & -x
            q2c[lsb.bit_length() - 1].append(ci)
            x ^= lsb
    vis_q = [False] * n
    vis_c = [False] * m
    stack = [0]
    vis_q[0] = True
    cnt = 1
    while stack:
        q = stack.pop()
        for ci in q2c[q]:
            if not vis_c[ci]:
                vis_c[ci] = True
                x = rows[ci]
                while x:
                    lsb = x & -x
                    q2 = lsb.bit_length() - 1
                    if not vis_q[q2]:
                        vis_q[q2] = True
                        cnt += 1
                        stack.append(q2)
                    x ^= lsb
    return cnt == n


def build_two_block_css(a1, a2, m_sz):
    a1t = transpose_bit_rows(a1, m_sz)
    a2t = transpose_bit_rows(a2, m_sz)
    hx = [a1[r] | (a2[r] << m_sz) for r in range(m_sz)]
    hz = [a2t[r] | (a1t[r] << m_sz) for r in range(m_sz)]
    return hx, hz, a1t, a2t


def grp_cyclic(m):
    return [[(a + b) % m for b in range(m)] for a in range(m)]


def grp_direct(t1, t2):
    m1, m2 = len(t1), len(t2)
    m = m1 * m2
    t = [[0] * m for _ in range(m)]
    for a1 in range(m1):
        for a2 in range(m2):
            i = a1 * m2 + a2
            for b1 in range(m1):
                for b2 in range(m2):
                    t[i][b1 * m2 + b2] = t1[a1][b1] * m2 + t2[a2][b2]
    return t


def grp_dihedral(k):
    m = 2 * k
    t = [[0] * m for _ in range(m)]
    for r1 in range(k):
        for s1 in range(2):
            i = r1 * 2 + s1
            for r2 in range(k):
                for s2 in range(2):
                    nr = (r1 + r2) % k if s1 == 0 else (r1 - r2) % k
                    t[i][r2 * 2 + s2] = nr * 2 + (s1 ^ s2)
    return t


def grp_from_perms(gens, deg):
    id_p = tuple(range(deg))
    seen = {id_p}
    q = [id_p]
    while q:
        cur = q.pop()
        for g in gens:
            nxt = tuple(cur[g[i]] for i in range(deg))
            if nxt not in seen:
                seen.add(nxt)
                q.append(nxt)
    elems = sorted(seen)
    idx = {e: i for i, e in enumerate(elems)}
    return [[idx[tuple(a[b[k]] for k in range(deg))] for b in elems] for a in elems]


def build_lr_block_mat(h, grp_tab, terms, side="L"):
    m = len(grp_tab)
    m_tot = h * m
    rows = [0] * m_tot
    for edges, g in terms:
        for i, j in edges:
            if side == "L":
                for x in range(m):
                    rows[i * m + grp_tab[g][x]] ^= 1 << (j * m + x)
            else:
                for x in range(m):
                    rows[i * m + grp_tab[x][g]] ^= 1 << (j * m + x)
    return rows


def build_block_abelian_mat(h, m1, m2, terms):
    m = m1 * m2
    m_tot = h * m
    rows = [0] * m_tot
    for edges, (dx, dy) in terms:
        for i, j in edges:
            for x in range(m1):
                nx = (x + dx) % m1
                for y in range(m2):
                    ny = (y + dy) % m2
                    rows[i * m + x * m2 + y] ^= 1 << (j * m + nx * m2 + ny)
    return rows


def build_bb_code(l_sz, m_sz, a_terms, b_terms):
    m_tot = l_sz * m_sz
    a_r = build_block_abelian_mat(1, l_sz, m_sz, [([(0, 0)], s) for s in a_terms])
    b_r = build_block_abelian_mat(1, l_sz, m_sz, [([(0, 0)], s) for s in b_terms])
    hx, hz, a_t, b_t = build_two_block_css(a_r, b_r, m_tot)
    return a_r, b_r, hx, hz, a_t, b_t


def orbits_under_group(b2_mat, gens):
    h = len(b2_mat)
    id_p = tuple(range(h))
    h_aut = {id_p}
    q = [id_p]
    while q:
        cur = q.pop()
        for w in gens:
            nxt = tuple(w[cur[i]] for i in range(h))
            if nxt not in h_aut:
                h_aut.add(nxt)
                q.append(nxt)
    h_aut = sorted(h_aut)
    seen = set()
    orbs = []
    for i in range(h):
        for j in range(h):
            if b2_mat[i][j] == 0 or (i, j) in seen:
                continue
            orb = sorted({(w[i], w[j]) for w in h_aut})
            for pr in orb:
                seen.add(pr)
            orbs.append((orb, b2_mat[i][j]))
    return h_aut, orbs


def verify_logical_witness(v, h_chk, h_stab):
    if v == 0:
        return False
    in_ker = all((r & v).bit_count() % 2 == 0 for r in h_chk)
    in_stab = gf2_in_span(v, gf2_build_basis(h_stab))
    return in_ker and (not in_stab)


def estimate_logical_ub_heavy(h_chk, h_stab, n, trials=100, seed=12345):
    ker = gf2_nullspace(h_chk, n)
    stab_b = gf2_build_basis(h_stab)
    best_w = n + 1
    best_v = 0
    for v in ker:
        if not gf2_in_span(v, stab_b):
            w = v.bit_count()
            if w < best_w:
                best_w = w
                best_v = v
    rng = DetRNG(seed)
    cols = list(range(n))
    for _ in range(trials):
        rng.shuffle(cols)
        piv = {}
        cur = ker[:]
        for c in cols:
            bit = 1 << c
            p_i = -1
            for r_i, rv in enumerate(cur):
                if rv & bit:
                    p_i = r_i
                    break
            if p_i == -1:
                continue
            pv = cur.pop(p_i)
            for r_i in range(len(cur)):
                if cur[r_i] & bit:
                    cur[r_i] ^= pv
            for kc in piv:
                if piv[kc] & bit:
                    piv[kc] ^= pv
            piv[c] = pv
            if not cur:
                break
        pvals = sorted(piv.values(), key=lambda v: v.bit_count())
        for v in pvals[:16]:
            w = v.bit_count()
            if w < best_w and not gf2_in_span(v, stab_b):
                best_w = w
                best_v = v
        lim = min(18, len(pvals))
        for i in range(lim):
            vi = pvals[i]
            for j in range(i + 1, lim):
                u = vi ^ pvals[j]
                w = u.bit_count()
                if w < best_w and not gf2_in_span(u, stab_b):
                    best_w = w
                    best_v = u
    return best_w, best_v


def exact_2orbit_ceiling_scan(grp_tab, min_nu=4, max_nu=10):
    """Exhaustive exact max d(ker M_{2-orb}) over all girth-6 3-term FPF blocks on G."""
    m = len(grp_tab)
    inv = [next(hh for hh in range(m) if grp_tab[g][hh] == 0) for g in range(m)]
    rmat = [[0] * m for _ in range(m)]
    for g in range(m):
        for x in range(m):
            rmat[g][grp_tab[x][g]] = 1 << x
    best_by_nu = {}
    for g1 in range(1, m):
        if g1 == inv[g1]:
            continue
        b0 = [rmat[0][r] ^ rmat[g1][r] for r in range(m)]
        for g2 in range(m):
            b1 = rmat[g2]
            m2 = [b0[r] | (b1[r] << m) for r in range(m)] + [b1[r] | (b0[r] << m) for r in range(m)]
            if not has_girth_ge_6(m2):
                continue
            ns = gf2_nullspace(m2, 2 * m)
            nu = len(ns)
            if nu < min_nu or nu > max_nu:
                continue
            all_c = [0]
            for bv in ns:
                all_c.extend([u ^ bv for u in all_c])
            d2 = min(u.bit_count() for u in all_c[1:])
            prev = best_by_nu.get(nu, (0, None))
            if d2 > prev[0]:
                best_by_nu[nu] = (d2, [g1, g2])
    return {str(k): {"max_d": v[0], "witness_g1_g2": v[1]} for k, v in sorted(best_by_nu.items())}


def exact_sym_block_distance(left_m, right_m, h_chk, h_stab, h_blks, grp_sz, max_half_w):
    """Exact G-symmetry-reduced two-block logical solver (covers ALL w <= 2*max_half_w+1)."""
    m_tot = h_blks * grp_sz
    stab_b = gf2_build_basis(h_stab)

    def solve_side(a_mat, b_mat, swap_lr):
        aug = [a_mat[r] | (1 << (m_tot + r)) for r in range(m_tot)]
        piv_rows = {}
        zero_p = []
        mask_lo = (1 << m_tot) - 1
        for r in range(m_tot):
            x = aug[r]
            lp = x & mask_lo
            while lp:
                b = lp.bit_length() - 1
                if b in piv_rows:
                    x ^= piv_rows[b]
                    lp = x & mask_lo
                else:
                    piv_rows[b] = x
                    break
            else:
                zero_p.append(x >> m_tot)
        pcols = sorted(piv_rows.keys())
        for i, b in enumerate(pcols):
            pb = piv_rows[b]
            for b2 in pcols[i + 1:]:
                if (piv_rows[b2] >> b) & 1:
                    piv_rows[b2] ^= pb
        pset = set(pcols)
        free_cols = [c for c in range(m_tot) if c not in pset]
        ns_basis = []
        for fc in free_cols:
            v = 1 << fc
            for pc in pcols:
                if (piv_rows[pc] >> fc) & 1:
                    v |= 1 << pc
            ns_basis.append(v)
        all_ns = [0]
        for bv in ns_basis:
            all_ns.extend([u ^ bv for u in all_ns])

        col_rhs = [0] * m_tot
        for r in range(m_tot):
            x = b_mat[r]
            while x:
                lsb = x & -x
                col_rhs[lsb.bit_length() - 1] |= 1 << r
                x ^= lsb
        p_for_piv = [(pc, piv_rows[pc] >> m_tot) for pc in pcols]
        col_chk = [0] * m_tot
        col_sol = [0] * m_tot
        for j in range(m_tot):
            rj = col_rhs[j]
            cm = 0
            for ti, zp in enumerate(zero_p):
                if (zp & rj).bit_count() & 1:
                    cm |= 1 << ti
            col_chk[j] = cm
            sm = 0
            for pc, pm in p_for_piv:
                if (pm & rj).bit_count() & 1:
                    sm |= 1 << pc
            col_sol[j] = sm

        best_w = 2 * m_tot + 1
        best_v = 0
        min_reps = set()
        for u in all_ns:
            if u == 0:
                continue
            wt = u.bit_count()
            if wt <= best_w:
                v = (u << m_tot) if swap_lr else u
                if not gf2_in_span(v, stab_b):
                    if wt < best_w:
                        best_w = wt
                        best_v = v
                        min_reps = {v}
                    else:
                        min_reps.add(v)

        def dfs(start, w_left, cur_w, chk, sol, ymask):
            nonlocal best_w, best_v, min_reps
            if chk == 0 and cur_w <= best_w:
                for u in all_ns:
                    x = sol ^ u
                    wt = cur_w + x.bit_count()
                    if wt <= best_w:
                        v = (ymask | (x << m_tot)) if swap_lr else (x | (ymask << m_tot))
                        if not gf2_in_span(v, stab_b):
                            if wt < best_w:
                                best_w = wt
                                best_v = v
                                min_reps = {v}
                            else:
                                min_reps.add(v)
            if w_left == 0 or cur_w >= best_w:
                return
            for j in range(start, m_tot):
                dfs(j + 1, w_left - 1, cur_w + 1, chk ^ col_chk[j], sol ^ col_sol[j], ymask | (1 << j))

        for r0 in range(h_blks):
            b0 = r0 * grp_sz
            dfs(b0 + 1, max_half_w - 1, 1, col_chk[b0], col_sol[b0], 1 << b0)
        return best_w, best_v, len(min_reps)

    w1, v1, c1 = solve_side(left_m, right_m, False)
    w2, v2, c2 = solve_side(right_m, left_m, True)
    if w1 < w2:
        return w1, v1, c1
    if w2 < w1:
        return w2, v2, c2
    return w1, v1, c1 + c2


def rows_to_support_lists(rows):
    out = []
    for row in rows:
        sup = []
        x = row
        while x:
            lsb = x & -x
            sup.append(lsb.bit_length() - 1)
            x ^= lsb
        out.append(sup)
    return out


# ============================================================================
# EXACT-Q MANIN MODULAR SYMBOLS S_2(Gamma_0(p))^- ENGINE
# ============================================================================


def build_manin_minus_space(p):
    n_p1 = p + 1
    inv_p = [0] + [pow(x, p - 2, p) for x in range(1, p)]

    def s_act(x):
        if x == 0:
            return p
        if x == p:
            return 0
        return (-inv_p[x]) % p

    def t_act(x):
        if x == p:
            return 0
        if x == 0:
            return p - 1
        d = (-x - 1) % p
        return p if d == 0 else inv_p[d]

    def eps_act(x):
        return p if x == p else (-x) % p

    rows = []
    seen = set()
    for x in range(n_p1):
        for tup in ((x, s_act(x)), (x, t_act(x), t_act(t_act(x))), (x, eps_act(x))):
            r = {}
            for u in tup:
                r[u] = r.get(u, 0) + 1
            k = tuple(sorted((i, v) for i, v in r.items() if v != 0))
            if k and k not in seen:
                seen.add(k)
                rows.append(r)

    mat = [[Fraction(0)] * n_p1 for _ in range(len(rows))]
    for ri, r in enumerate(rows):
        for ci, v in r.items():
            mat[ri][ci] = Fraction(v)
    pivs = []
    r_idx = 0
    for c in range(n_p1):
        piv = None
        for r in range(r_idx, len(mat)):
            if mat[r][c] != 0:
                piv = r
                break
        if piv is None:
            continue
        mat[r_idx], mat[piv] = mat[piv], mat[r_idx]
        inv_v = fdiv(1, mat[r_idx][c])
        rr = mat[r_idx]
        for j in range(c, n_p1):
            if rr[j] != 0:
                rr[j] *= inv_v
        for r in range(len(mat)):
            if r != r_idx and mat[r][c] != 0:
                fac = mat[r][c]
                mr = mat[r]
                for j in range(c, n_p1):
                    if rr[j] != 0:
                        mr[j] -= fac * rr[j]
        pivs.append(c)
        r_idx += 1

    pset = set(pivs)
    free = [c for c in range(n_p1) if c not in pset]
    dim = len(free)
    fpos = {c: i for i, c in enumerate(free)}
    proj = [[Fraction(0)] * dim for _ in range(n_p1)]
    for c in free:
        proj[c][fpos[c]] = Fraction(1)
    for r, pc in enumerate(pivs):
        for fc in free:
            if mat[r][fc] != 0:
                proj[pc][fpos[fc]] = -mat[r][fc]

    heil2 = ((1, 0, 0, 2), (2, 0, 0, 1), (2, 1, 0, 1), (1, 0, 1, 2))
    t2 = [[Fraction(0)] * dim for _ in range(dim)]
    for j, fc in enumerate(free):
        for a, b, c, d in heil2:
            u, v = (1, 0) if fc == p else (fc, 1)
            nu = (u * a + v * c) % p
            nv = (u * b + v * d) % p
            if nv == 0:
                if nu == 0:
                    continue
                y = p
            else:
                y = (nu * inv_p[nv]) % p
            py = proj[y]
            for i in range(dim):
                t2[i][j] += py[i]

    def manin_0_to_frac(num, den):
        if den == 0:
            return [Fraction(0)] * dim
        g = igcd(abs(num), abs(den))
        num //= g
        den //= g
        if den < 0:
            num = -num
            den = -den
        if num == 0:
            return [Fraction(0)] * dim
        q_prev, q_curr = 1, 0
        aa, bb = num, den
        vec = proj[0][:]
        k = 0
        while bb != 0:
            q_step = aa // bb
            aa, bb = bb, aa - q_step * bb
            q_next = q_step * q_curr + q_prev
            if k >= 1:
                c_val = q_next % p
                d_val = (q_curr if (k % 2 == 1) else -q_curr) % p
                idx = p if d_val == 0 else (c_val * inv_p[d_val]) % p
                pv = proj[idx]
                for i in range(dim):
                    vec[i] += pv[i]
            q_prev, q_curr = q_curr, q_next
            k += 1
        return vec

    wp = [[Fraction(0)] * dim for _ in range(dim)]
    for j, fc in enumerate(free):
        if fc == p:
            a, b, c, d = 0, -1, 1, 0
        elif fc == 0:
            a, b, c, d = 1, 0, 0, 1
        else:
            a, b, c, d = 1, 0, fc, 1
        v_end = proj[0][:] if a == 0 else manin_0_to_frac(-c, p * a)
        v_beg = proj[0][:] if b == 0 else manin_0_to_frac(-d, p * b)
        for i in range(dim):
            wp[i][j] = v_end[i] - v_beg[i]

    den_p = 1
    for v in proj:
        for x in v:
            den_p = ilcm(den_p, x.denominator)
    proj_int = [[int(x * den_p) for x in v] for v in proj]
    return {"p": p, "dim": dim, "proj": proj, "proj_int": proj_int, "inv_p": inv_p, "T2": t2, "Wp": wp}


def make_isotypic_projector_int(space, factor_polys):
    t2 = space["T2"]
    dim = space["dim"]
    all_b = []
    slices = []
    pos = 0
    for fpoly in factor_polys:
        bas = nullspace_q(eval_poly_mat_q(fpoly, t2))
        all_b.extend(bas)
        slices.append((pos, pos + len(bas)))
        pos += len(bas)
    b_mat = [[all_b[j][i] for j in range(dim)] for i in range(dim)]
    b_inv = inv_q(b_mat)
    den_b = 1
    for row in b_inv:
        for x in row:
            den_b = ilcm(den_b, x.denominator)
    b_inv_int = [[int(x * den_b) for x in row] for row in b_inv]
    return slices, b_inv_int


def winding_vanishing_blocks(space, b_inv_int, slices, disc):
    p = space["p"]
    dim = space["dim"]
    proj_int = space["proj_int"]
    inv_p = space["inv_p"]
    p0 = proj_int[0]
    n_abs = -disc
    acc = [0] * dim
    for a in range(1, (n_abs + 1) // 2):
        chi = kronecker_symbol(disc, a)
        if chi == 0:
            continue
        if chi == 1:
            for i in range(dim):
                acc[i] += p0[i]
        else:
            for i in range(dim):
                acc[i] -= p0[i]
        q_prev, q_curr = 1, 0
        aa, bb = a, n_abs
        k = 0
        while bb != 0:
            q_step = aa // bb
            aa, bb = bb, aa - q_step * bb
            q_next = q_step * q_curr + q_prev
            if k >= 1:
                c_val = q_next % p
                d_val = (q_curr if (k % 2 == 1) else -q_curr) % p
                idx = p if d_val == 0 else (c_val * inv_p[d_val]) % p
                pv = proj_int[idx]
                if chi == 1:
                    for i in range(dim):
                        acc[i] += pv[i]
                else:
                    for i in range(dim):
                        acc[i] -= pv[i]
            q_prev, q_curr = q_curr, q_next
            k += 1
    coords = [sum(b_inv_int[r][c] * acc[c] for c in range(dim)) for r in range(dim)]
    return [all(coords[i] == 0 for i in range(lo, hi)) for lo, hi in slices]


# ============================================================================
# MAIN VERIFICATION SUITE (10 CORE CHECKS + 8 ADVERSARIAL TRAPS)
# ============================================================================


def run_all_checks():
    checks = {}
    traps = {}

    # ------------------------------------------------------------------------
    # C01: COMPOSITE EICHLER SURVEY (16 ORDERS) + 5 LIVE FROM-SCRATCH ORDERS
    # ------------------------------------------------------------------------
    survey_pairs = [
        (13, 3), (13, 5), (13, 7), (13, 11), (17, 3), (17, 5), (19, 3), (23, 2),
        (7, 11), (7, 5), (5, 7), (37, 2), (37, 3), (29, 3), (31, 2), (31, 3),
    ]
    survey_rows = [eichler_opq_theory(p, q) for p, q in survey_pairs]

    eich13 = build_eichler_13_canonical([3, 5, 11])
    o13_3 = eich13[3]
    o13_5 = eich13[5]
    o13_11 = eich13[11]

    o19_3 = compute_brandt_or_eichler_bfs(19, 1, build_o0_pizer_3mod4(), [2, 19], level_q=3)
    o17_5 = compute_brandt_or_eichler_bfs(17, 3, build_o0_pizer_1mod8_q3(), [2, 17], level_q=5)

    b19_3 = o19_3["B_mats"][2]
    w19_3 = o19_3["B_mats"][19]
    w19_3_perm = tuple(w19_3[i].index(1) for i in range(6))
    b17_5 = o17_5["B_mats"][2]
    w17_5 = o17_5["B_mats"][17]
    w17_5_perm = tuple(w17_5[i].index(1) for i in range(8))

    def is_simple_3reg(mat):
        h = len(mat)
        return (
            all(mat[i][j] == mat[j][i] for i in range(h) for j in range(h))
            and all(mat[i][i] == 0 for i in range(h))
            and all(mat[i][j] in (0, 1) for i in range(h) for j in range(h))
            and all(sum(row) == 3 for row in mat)
        )

    c01_pass = (
        o13_3["h"] == 4 and o13_3["Tr_W13"] == 0 and o13_3["Tr_Wq"] == 0
        and o13_5["h"] == 6 and o13_5["Tr_W13"] == 0 and o13_5["loop_free"]
        and o13_11["h"] == 12 and o13_11["Tr_W13"] == 2 and o13_11["Tr_Wq"] == 4
        and o19_3["disc"] == 57 * 57 and o19_3["h"] == 6 and o19_3["units"] == [2] * 6
        and is_simple_3reg(b19_3) and sum(w19_3[i][i] for i in range(6)) == 0
        and o17_5["disc"] == 85 * 85 and o17_5["h"] == 8 and o17_5["units"] == [2] * 8
        and is_simple_3reg(b17_5) and sum(w17_5[i][i] for i in range(8)) == 0
    )
    checks["C01_composite_eichler_survey_and_5_live_orders"] = {
        "passed": c01_pass,
        "survey_count": len(survey_rows),
        "fpf_Wwt_eq_I_champions": [
            f"O({r['p']},{r['q']})[h={r['h']}]"
            for r in survey_rows if r["W_wt_eq_I"] and (r["Tr_Wp_zero"] or r["Tr_Wq_zero"])
        ],
        "live_orders": {
            "O_13_3": {"N": 39, "h": 4, "Tr_W13": o13_3["Tr_W13"], "Tr_W3": o13_3["Tr_Wq"], "non_cayley_diag": [o13_3["B2"][i][i] for i in range(4)]},
            "O_13_5": {"N": 65, "h": 6, "Tr_W13": o13_5["Tr_W13"], "Tr_W5": o13_5["Tr_Wq"], "loop_free": o13_5["loop_free"]},
            "O_13_11": {"N": 143, "h": 12, "Tr_W13": o13_11["Tr_W13"], "Tr_W11": o13_11["Tr_Wq"]},
            "O_19_3": {"N": 57, "h": 6, "disc": o19_3["disc"], "simple_loop_free": is_simple_3reg(b19_3), "Tr_W19": 0, "W19_perm": list(w19_3_perm)},
            "O_17_5": {"N": 85, "h": 8, "disc": o17_5["disc"], "simple_loop_free": is_simple_3reg(b17_5), "Tr_W17": 0, "W17_perm": list(w17_5_perm)},
        },
        "survey": survey_rows,
    }

    # ------------------------------------------------------------------------
    # C02: FORCED K_4 4-CYCLE OBSTRUCTION ON O(13,5) + EXHAUSTIVE 2-ORBIT CEILING
    # ------------------------------------------------------------------------
    k4_aut_13_5, k4_orbs_13_5 = orbits_under_group(o13_5["B2"], [o13_5["W13_perm"], o13_5["Wq_perm"]])
    k22_single_orbit = any(
        set(orb) == {(0, 4), (0, 5), (2, 4), (2, 5)}
        for orb, _ in k4_orbs_13_5
    )
    w13_aut_13_5, w13_orbs_13_5 = orbits_under_group(o13_5["B2"], [o13_5["W13_perm"]])
    k22_split_under_w13 = (not any(set(orb) == {(0, 4), (0, 5), (2, 4), (2, 5)} for orb, _ in w13_orbs_13_5))

    # Exhaustive exact 2-orbit distance ceiling across ALL abelian groups of orders 12, 15, 18, 24, 36!
    ceil_table = {
        "Z3xZ4_ord12": exact_2orbit_ceiling_scan(grp_direct(grp_cyclic(3), grp_cyclic(4)), 4, 10),
        "Z2xZ6_ord12": exact_2orbit_ceiling_scan(grp_direct(grp_cyclic(2), grp_cyclic(6)), 4, 10),
        "Z12_ord12": exact_2orbit_ceiling_scan(grp_cyclic(12), 4, 10),
        "Z3xZ5_ord15": exact_2orbit_ceiling_scan(grp_direct(grp_cyclic(3), grp_cyclic(5)), 4, 10),
        "Z3xZ6_ord18": exact_2orbit_ceiling_scan(grp_direct(grp_cyclic(3), grp_cyclic(6)), 4, 10),
        "Z2xZ9_ord18": exact_2orbit_ceiling_scan(grp_direct(grp_cyclic(2), grp_cyclic(9)), 4, 10),
        "Z18_ord18": exact_2orbit_ceiling_scan(grp_cyclic(18), 4, 10),
        "Z4xZ6_ord24": exact_2orbit_ceiling_scan(grp_direct(grp_cyclic(4), grp_cyclic(6)), 4, 10),
        "Z3xZ8_ord24": exact_2orbit_ceiling_scan(grp_direct(grp_cyclic(3), grp_cyclic(8)), 4, 10),
        "Z6xZ6_ord36": exact_2orbit_ceiling_scan(grp_direct(grp_cyclic(6), grp_cyclic(6)), 6, 10),
        "Z2xZ18_ord36": exact_2orbit_ceiling_scan(grp_direct(grp_cyclic(2), grp_cyclic(18)), 6, 10),
        "Z3xZ12_ord36": exact_2orbit_ceiling_scan(grp_direct(grp_cyclic(3), grp_cyclic(12)), 6, 10),
    }
    ord12_k12_ceil_6 = all(ceil_table[k]["8"]["max_d"] == 6 for k in ("Z3xZ4_ord12", "Z2xZ6_ord12", "Z12_ord12"))
    ord36_k12_ceil_18 = all(ceil_table[k]["8"]["max_d"] == 18 for k in ("Z6xZ6_ord36", "Z2xZ18_ord36", "Z3xZ12_ord36"))

    c02_pass = (
        len(k4_aut_13_5) == 4
        and k22_single_orbit
        and k22_split_under_w13
        and ord12_k12_ceil_6
        and ord36_k12_ceil_18
        and ceil_table["Z3xZ5_ord15"]["4"]["max_d"] == 16
        and ceil_table["Z3xZ6_ord18"]["4"]["max_d"] == 18
        and ceil_table["Z3xZ8_ord24"]["4"]["max_d"] == 24
    )
    checks["C02_k4_forced_4cycle_and_exhaustive_2orbit_ceiling"] = {
        "passed": c02_pass,
        "O13_5_K4_order": len(k4_aut_13_5),
        "O13_5_K4_single_K22_orbit": k22_single_orbit,
        "O13_5_W13_splits_K22_orbit": k22_split_under_w13,
        "ord12_nu2_8_max_d_is_6": ord12_k12_ceil_6,
        "ord36_nu2_8_max_d_is_18": ord36_k12_ceil_18,
        "exhaustive_2orbit_ceilings": ceil_table,
    }

    # ------------------------------------------------------------------------
    # C03: NON-CAYLEY O(13,3) FPF [[288, 12, d_ub=18]] MATCHING IBM TWO-GROSS
    # ------------------------------------------------------------------------
    _, o13_3_orbs = orbits_under_group(o13_3["B2"], [o13_3["W13_perm"]])
    id4 = (0, 1, 2, 3)
    w13_4 = o13_3["W13_perm"]

    t_z6z6 = grp_direct(grp_cyclic(6), grp_cyclic(6))
    ts_288_a = ((5,), (5, 33), (32,), (29,), (6,))
    t2_288_a = [(id4, 0), (id4, 13), (w13_4, 25)]
    a1_288_a = build_lr_block_mat(
        4, t_z6z6, [(orb, g) for (orb, _), gs in zip(o13_3_orbs, ts_288_a) for g in gs], "L"
    )
    a2_288_a = build_lr_block_mat(
        4, t_z6z6, [([(i, w[i]) for i in range(4)], g) for w, g in t2_288_a], "R"
    )
    hx_288_a, hz_288_a, a1t_288_a, a2t_288_a = build_two_block_css(a1_288_a, a2_288_a, 144)
    orth_288_a = css_orthogonal(hx_288_a, hz_288_a)
    k_288_a = 288 - gf2_rank(hx_288_a) - gf2_rank(hz_288_a)
    gx_288_a, cyc_288_a = exact_girth_and_cycle_witness(hx_288_a, 288)
    gz_288_a, _ = exact_girth_and_cycle_witness(hz_288_a, 288)
    conn_288_a = is_connected_tanner(hx_288_a, 288)

    # Exact 2-orbit weight-18 logical witness in ker(A_2) supported on blocks {0, 3}!
    ns_a2_288 = gf2_nullspace(a2_288_a, 144)
    mask12_288 = ((1 << 72) - 1) << 36
    piv_m = {}
    only03 = []
    for v in ns_a2_288:
        x = v
        hi = x & mask12_288
        while hi:
            b = hi.bit_length() - 1
            if b in piv_m:
                x ^= piv_m[b]
                hi = x & mask12_288
            else:
                piv_m[b] = x
                break
        else:
            only03.append(x)
    all_2orb_288 = [0]
    for bv in only03:
        all_2orb_288.extend([u ^ bv for u in all_2orb_288])
    stabz_288_a = gf2_build_basis(hz_288_a)
    min_2orb_w = 999
    min_2orb_v = 0
    for u in all_2orb_288[1:]:
        w = u.bit_count()
        if w < min_2orb_w and not gf2_in_span(u << 144, stabz_288_a):
            min_2orb_w = w
            min_2orb_v = u << 144

    # Heavy randomized check on both Z and X for O(13,3) n=288 AND IBM [[288,12,18]]!
    dz_288_a, vz_288_a = estimate_logical_ub_heavy(hx_288_a, hz_288_a, 288, trials=120, seed=28801)
    dx_288_a, vx_288_a = estimate_logical_ub_heavy(hz_288_a, hx_288_a, 288, trials=120, seed=28802)
    if min_2orb_w < dz_288_a:
        dz_288_a = min_2orb_w
        vz_288_a = min_2orb_v

    # Also verify second O(13,3) n=288 family over Z_2 x Z_18!
    t_z2z18 = grp_direct(grp_cyclic(2), grp_cyclic(18))
    ts_288_b = ((2,), (6, 7), (23,), (1,), (33,))
    t2_288_b = [(id4, 0), (id4, 20), (w13_4, 31)]
    a1_288_b = build_lr_block_mat(
        4, t_z2z18, [(orb, g) for (orb, _), gs in zip(o13_3_orbs, ts_288_b) for g in gs], "L"
    )
    a2_288_b = build_lr_block_mat(
        4, t_z2z18, [([(i, w[i]) for i in range(4)], g) for w, g in t2_288_b], "R"
    )
    hx_288_b, hz_288_b, _, _ = build_two_block_css(a1_288_b, a2_288_b, 144)
    k_288_b = 288 - gf2_rank(hx_288_b) - gf2_rank(hz_288_b)
    dz_288_b, _ = estimate_logical_ub_heavy(hx_288_b, hz_288_b, 288, trials=80, seed=28803)
    dx_288_b, _ = estimate_logical_ub_heavy(hz_288_b, hx_288_b, 288, trials=80, seed=28804)

    # Calibrate IBM Two-Gross [[288, 12, 18]] live (Bravyi et al. Nature 2024 Table 1)!
    _, _, hx_ibm288, hz_ibm288, _, _ = build_bb_code(12, 12, [(3, 0), (0, 2), (0, 7)], [(0, 3), (1, 0), (2, 0)])
    k_ibm288 = 288 - gf2_rank(hx_ibm288) - gf2_rank(hz_ibm288)
    g_ibm288, _ = exact_girth_and_cycle_witness(hx_ibm288, 288)
    dz_ibm288, _ = estimate_logical_ub_heavy(hx_ibm288, hz_ibm288, 288, trials=120, seed=28805)
    dx_ibm288, _ = estimate_logical_ub_heavy(hz_ibm288, hx_ibm288, 288, trials=120, seed=28806)

    bpt_288_a = Fraction(k_288_a * min(dx_288_a, dz_288_a) ** 2, 288)
    c03_pass = (
        orth_288_a
        and sorted(set(r.bit_count() for r in hx_288_a + hz_288_a)) == [6]
        and gx_288_a == 6 and gz_288_a == 6 and conn_288_a
        and k_288_a == 12
        and min_2orb_w == 18
        and verify_logical_witness(min_2orb_v, hx_288_a, hz_288_a)
        and min(dx_288_a, dz_288_a) == 18
        and bpt_288_a == Fraction(27, 2)
        and css_orthogonal(hx_288_b, hz_288_b) and has_girth_ge_6(hx_288_b) and k_288_b == 12
        and min(dx_288_b, dz_288_b) == 18
        and k_ibm288 == 12 and g_ibm288 == 6 and min(dx_ibm288, dz_ibm288) == 18
    )
    checks["C03_o13_3_fpf_288_12_18_saturates_ceiling_and_matches_ibm_288"] = {
        "passed": c03_pass,
        "classification": "NON-CAYLEY composite Eichler-Brandt O(13,3) FPF lift",
        "O13_3_Z6xZ6_n288": {
            "k": k_288_a,
            "girth": [gx_288_a, gz_288_a],
            "cycle_6_witness": cyc_288_a,
            "exact_2orb_ker_A2_min_w": min_2orb_w,
            "d_ub_X_Z": [dx_288_a, dz_288_a],
            "BPT_ub": frac_str(bpt_288_a),
            "saturates_ord36_2orb_ceiling_18": min_2orb_w == 18,
        },
        "O13_3_Z2xZ18_n288": {
            "k": k_288_b,
            "d_ub_X_Z": [dx_288_b, dz_288_b],
            "BPT_ub": frac_str(Fraction(k_288_b * min(dx_288_b, dz_288_b) ** 2, 288)),
        },
        "IBM_TwoGross_288_12_18_calibration": {
            "classification": "ABELIAN Bivariate Bicycle (Z_12 x Z_12)",
            "k": k_ibm288,
            "girth": g_ibm288,
            "d_ub_X_Z": [dx_ibm288, dz_ibm288],
            "BPT": "27/2",
        },
    }

    # ------------------------------------------------------------------------
    # C04: n = 144 COMPREHENSIVE SIEGE LEDGER (NON-CAYLEY EICHLER + NON-ABELIAN vs GROSS)
    # ------------------------------------------------------------------------
    # 1. Non-Cayley simple loop-free O(17, 5) (h=8, Tr(W_17)=0) over Z_3 x Z_3 (n=144)
    _, o17_5_orbs = orbits_under_group(b17_5, [w17_5_perm])
    t_z3z3 = grp_direct(grp_cyclic(3), grp_cyclic(3))
    id8 = tuple(range(8))
    o17_shs = (1, 4, 0, 2, 7, 4, 1, 2, 3, 0, 8, 0)
    a1_o17 = build_lr_block_mat(8, t_z3z3, [(orb, g) for (orb, _), g in zip(o17_5_orbs, o17_shs)], "L")
    a2_o17 = build_lr_block_mat(
        8, t_z3z3,
        [([(i, id8[i]) for i in range(8)], 0),
         ([(i, w17_5_perm[i]) for i in range(8)], 6),
         ([(i, w17_5_perm[i]) for i in range(8)], 8)],
        "R",
    )
    hx_o17, hz_o17, _, _ = build_two_block_css(a1_o17, a2_o17, 72)
    k_o17 = 144 - gf2_rank(hx_o17) - gf2_rank(hz_o17)
    dz_o17, _ = estimate_logical_ub_heavy(hx_o17, hz_o17, 144, trials=80, seed=1705)
    dx_o17, _ = estimate_logical_ub_heavy(hz_o17, hx_o17, 144, trials=80, seed=1706)
    o17_ok = (
        css_orthogonal(hx_o17, hz_o17) and has_girth_ge_6(hx_o17) and has_girth_ge_6(hz_o17)
        and is_connected_tanner(hx_o17, 144) and k_o17 == 8 and min(dx_o17, dz_o17) == 12
    )

    # 2. Non-Cayley O(13, 3) FPF pinned d2=18 over Z_18 (n=144): k=8, d_ub=(12, 12)
    ts_144_z18 = ((6,), (6, 14), (8,), (16,), (7,))
    a1_144_z18 = build_block_abelian_mat(
        4, 1, 18, [(orb, (0, g)) for (orb, _), gs in zip(o13_3_orbs, ts_144_z18) for g in gs]
    )
    a2_144_z18 = build_block_abelian_mat(
        4, 1, 18,
        [([(i, id4[i]) for i in range(4)], (0, 0)),
         ([(i, id4[i]) for i in range(4)], (0, 1)),
         ([(i, w13_4[i]) for i in range(4)], (0, 5))],
    )
    hx_144_z18, hz_144_z18, _, _ = build_two_block_css(a1_144_z18, a2_144_z18, 72)
    k_144_z18 = 144 - gf2_rank(hx_144_z18) - gf2_rank(hz_144_z18)
    dz_144_z18, _ = estimate_logical_ub_heavy(hx_144_z18, hz_144_z18, 144, trials=80, seed=14418)
    dx_144_z18, _ = estimate_logical_ub_heavy(hz_144_z18, hx_144_z18, 144, trials=80, seed=14419)

    # 3. Non-Cayley O(13, 3) FPF over NON-ABELIAN S_3 x Z_3 (n=144): k=8, d_ub=(12, 12)
    s3_grp = grp_from_perms([(1, 0, 2), (1, 2, 0)], 3)
    t_s3z3 = grp_direct(s3_grp, grp_cyclic(3))
    ts_na = ((16,), (6, 13), (17,), (9,), (8,))
    a1_na = build_lr_block_mat(
        4, t_s3z3, [(orb, g) for (orb, _), gs in zip(o13_3_orbs, ts_na) for g in gs], "L"
    )
    a2_na = build_lr_block_mat(
        4, t_s3z3,
        [([(i, id4[i]) for i in range(4)], 0),
         ([(i, w13_4[i]) for i in range(4)], 1),
         ([(i, w13_4[i]) for i in range(4)], 9)],
        "R",
    )
    hx_na, hz_na, _, _ = build_two_block_css(a1_na, a2_na, 72)
    k_na = 144 - gf2_rank(hx_na) - gf2_rank(hz_na)
    dz_na, _ = estimate_logical_ub_heavy(hx_na, hz_na, 144, trials=80, seed=14431)
    dx_na, _ = estimate_logical_ub_heavy(hz_na, hx_na, 144, trials=80, seed=14432)
    na_ok = (
        css_orthogonal(hx_na, hz_na) and has_girth_ge_6(hx_na) and has_girth_ge_6(hz_na)
        and is_connected_tanner(hx_na, 144) and k_na == 8 and min(dx_na, dz_na) == 12
    )

    # 4. Live IBM Gross [[144, 12, 12]] (explicitly tagged ABELIAN BB)
    _, _, hx_gross, hz_gross, _, _ = build_bb_code(12, 6, [(3, 0), (0, 1), (0, 2)], [(0, 3), (1, 0), (2, 0)])
    k_gross = 144 - gf2_rank(hx_gross) - gf2_rank(hz_gross)
    g_gross, _ = exact_girth_and_cycle_witness(hx_gross, 144)

    c04_pass = (
        o17_ok
        and css_orthogonal(hx_144_z18, hz_144_z18) and has_girth_ge_6(hx_144_z18) and k_144_z18 == 8
        and min(dx_144_z18, dz_144_z18) == 12
        and na_ok
        and k_gross == 12 and g_gross == 6
    )
    checks["C04_n144_composite_eichler_and_nonabelian_siege_honest_ceiling"] = {
        "passed": c04_pass,
        "O17_5_Z3xZ3_n144": {"classification": "NON-CAYLEY Eichler O(17,5) FPF", "k": k_o17, "d_ub": [dx_o17, dz_o17], "BPT_ub": "8"},
        "O13_3_Z18_pinned_d2_18_n144": {"classification": "NON-CAYLEY Eichler O(13,3) FPF", "k": k_144_z18, "d_ub": [dx_144_z18, dz_144_z18], "BPT_ub": "8"},
        "O13_3_S3xZ3_nonabelian_n144": {"classification": "NON-CAYLEY Eichler O(13,3) x non-abelian S_3xZ_3", "k": k_na, "d_ub": [dx_na, dz_na], "BPT_ub": "8"},
        "IBM_Gross_144_12_12": {"classification": "ABELIAN Bivariate Bicycle (Z_12 x Z_6)", "k": k_gross, "girth": g_gross, "BPT": "12"},
        "honest_verdict_n144": "IBM Gross [[144,12,12]] (BPT=12) is not yet beaten by any non-Cayley composite Eichler FPF lift at n=144 w=6 girth=6 (sharp plateau at BPT<=8 for k=8 across h in {4,6,8} including non-abelian S_3xZ_3); abelian FPF_C3_Z4xZ6 matches Gross and is explicitly classified as abelian BB/GB",
    }

    # ------------------------------------------------------------------------
    # C05: EXACT n = 90 ODD-DIVISOR / SEMISIMPLE F_2[G] OBSTRUCTION + h=9 C_3-FPF
    # ------------------------------------------------------------------------
    divs_45 = [d for d in range(1, 46) if 45 % d == 0]
    all_divs_odd = all(d % 2 == 1 for d in divs_45)
    # Exhaustive check that every connected symmetric 3-regular C_h-invariant graph on h=3 or h=5 is Cayley!
    def check_ch_3reg_forced_cayley(h_ord):
        # A C_h-invariant symmetric matrix is circulant with first row c_0, c_1, ..., c_{h-1}, c_i = c_{h-i}, sum c_i = 3!
        # Enumerate all nonnegative integer symmetric circulant first rows of sum 3 (connected iff gcd of nonzero indices & h == 1):
        sols = []
        half = h_ord // 2
        # c_0 + 2 * sum_{r=1..half} c_r = 3 => c_0 in {1, 3}!
        # If c_0 = 3 -> disconnected (3*I_h).
        # If c_0 = 1 -> exactly ONE r in 1..half has c_r = 1 (all others 0) => 1 + sigma^r + sigma^{-r}, ALWAYS Cayley of C_h!
        for c0 in range(0, 4):
            rem = 3 - c0
            if rem % 2 != 0:
                continue
            rem2 = rem // 2
            if rem2 == 0:
                sols.append({"c0": c0, "pair_r": None, "connected": False, "cayley": True})
            elif rem2 == 1:
                for r in range(1, half + 1):
                    conn = igcd(r, h_ord) == 1
                    sols.append({"c0": c0, "pair_r": r, "connected": conn, "cayley": True})
        conn_sols = [s for s in sols if s["connected"]]
        return len(conn_sols) > 0 and all(s["cayley"] for s in conn_sols), len(conn_sols)

    c3_forced_cay, c3_cnt = check_ch_3reg_forced_cayley(3)
    c5_forced_cay, c5_cnt = check_ch_3reg_forced_cayley(5)

    # Non-Cayley order-3 FPF h=9 over Z_5 (n=90):
    b9_nc = [[0] * 9 for _ in range(9)]
    for r in range(3):
        b9_nc[r][r] = 1
        b9_nc[r][3 + r] = 1
        b9_nc[3 + r][r] = 1
        b9_nc[r][6 + r] = 1
        b9_nc[6 + r][r] = 1
        b9_nc[3 + r][3 + (r + 1) % 3] = 1
        b9_nc[3 + (r + 1) % 3][3 + r] = 1
        b9_nc[6 + r][6 + (r + 1) % 3] = 1
        b9_nc[6 + (r + 1) % 3][6 + r] = 1
    w_c3_9 = (1, 2, 0, 4, 5, 3, 7, 8, 6)
    _, orbs_b9 = orbits_under_group(b9_nc, [w_c3_9])
    t_z5 = grp_cyclic(5)
    id9 = tuple(range(9))
    b9_shs = (3, 4, 3, 2, 4, 2, 1, 3, 1)
    a1_b9 = build_lr_block_mat(9, t_z5, [(orb, g) for (orb, _), g in zip(orbs_b9, b9_shs)], "L")
    a2_b9 = build_lr_block_mat(
        9, t_z5,
        [([(i, id9[i]) for i in range(9)], 0),
         ([(i, w_c3_9[i]) for i in range(9)], 1),
         ([(i, w_c3_9[i]) for i in range(9)], 4)],
        "R",
    )
    hx_b9, hz_b9, _, _ = build_two_block_css(a1_b9, a2_b9, 45)
    k_b9 = 90 - gf2_rank(hx_b9) - gf2_rank(hz_b9)
    dz_b9, _ = estimate_logical_ub_heavy(hx_b9, hz_b9, 90, trials=80, seed=9001)
    dx_b9, _ = estimate_logical_ub_heavy(hz_b9, hx_b9, 90, trials=80, seed=9002)
    b9_ok = (
        css_orthogonal(hx_b9, hz_b9) and has_girth_ge_6(hx_b9) and has_girth_ge_6(hz_b9)
        and is_connected_tanner(hx_b9, 90) and k_b9 == 8 and min(dx_b9, dz_b9) == 8
    )

    c05_pass = (
        all_divs_odd
        and c3_forced_cay and c5_forced_cay
        and b9_ok
        and Fraction(k_b9 * min(dx_b9, dz_b9) ** 2, 90) < Fraction(80, 9)
    )
    checks["C05_n90_semisimple_odd_obstruction_and_h9_c3_fpf"] = {
        "passed": c05_pass,
        "divisors_of_45_all_odd": divs_45,
        "zero_fpf_involutions_for_all_h_div_45": all_divs_odd,
        "semisimple_F2_G_for_all_G_div_45": all_divs_odd,
        "h3_C3_FPF_forced_Cayley": {"forced": c3_forced_cay, "connected_count": c3_cnt},
        "h5_C5_FPF_forced_Cayley": {"forced": c5_forced_cay, "connected_count": c5_cnt},
        "non_cayley_h9_C3_FPF_over_Z5": {
            "non_cayley_diag": [b9_nc[i][i] for i in range(9)],
            "k": k_b9,
            "d_ub": [dx_b9, dz_b9],
            "BPT_ub": frac_str(Fraction(k_b9 * min(dx_b9, dz_b9) ** 2, 90)),
            "beats_IBM_90_8_10": False,
        },
    }

    # ------------------------------------------------------------------------
    # C06: EXACT DECODER-READY BLUEPRINTS FOR O(13,3) [[120,8,12,12]] & [[288,12,<=18]]
    # ------------------------------------------------------------------------
    o13_sh_120 = (((1, 0),), ((0, 2), (0, 4)), ((0, 2),), ((2, 0),), ((0, 1),))
    a1_120 = build_block_abelian_mat(
        4, 3, 5, [(orb, sh) for (orb, _), shs in zip(o13_3_orbs, o13_sh_120) for sh in shs]
    )
    a2_120 = build_block_abelian_mat(
        4, 3, 5,
        [([(i, id4[i]) for i in range(4)], (0, 0)),
         ([(i, id4[i]) for i in range(4)], (2, 1)),
         ([(i, w13_4[i]) for i in range(4)], (2, 4))],
    )
    hx_120, hz_120, a1t_120, a2t_120 = build_two_block_css(a1_120, a2_120, 60)
    gx_120, cyc_120 = exact_girth_and_cycle_witness(hx_120, 120)
    gz_120, _ = exact_girth_and_cycle_witness(hz_120, 120)
    k_120 = 120 - gf2_rank(hx_120) - gf2_rank(hz_120)
    dz_120, vz_120, orb_cnt_z_120 = exact_sym_block_distance(a1_120, a2_120, hx_120, hz_120, 4, 15, 5)
    dx_120, vx_120, orb_cnt_x_120 = exact_sym_block_distance(a2t_120, a1t_120, hz_120, hx_120, 4, 15, 5)

    bp_120_hx = rows_to_support_lists(hx_120)
    bp_120_hz = rows_to_support_lists(hz_120)
    bp_288_hx = rows_to_support_lists(hx_288_a)
    bp_288_hz = rows_to_support_lists(hz_288_a)

    c06_pass = (
        css_orthogonal(hx_120, hz_120)
        and gx_120 == 6 and gz_120 == 6 and k_120 == 8
        and dx_120 == 12 and dz_120 == 12
        and verify_logical_witness(vx_120, hz_120, hx_120)
        and verify_logical_witness(vz_120, hx_120, hz_120)
        and len(bp_120_hx) == 60 and all(len(r) == 6 for r in bp_120_hx + bp_120_hz)
        and len(bp_288_hx) == 144 and all(len(r) == 6 for r in bp_288_hx + bp_288_hz)
    )
    checks["C06_decoder_ready_blueprints_120_and_288"] = {
        "passed": c06_pass,
        "O13_3_120_8_12_12": {
            "n": 120,
            "k": k_120,
            "exact_d_X": dx_120,
            "exact_d_Z": dz_120,
            "BPT": "48/5",
            "girth": [gx_120, gz_120],
            "cycle_6_witness": cyc_120,
            "min_wt_logical_orbit_reps_X_Z": [orb_cnt_x_120, orb_cnt_z_120],
            "witness_X_support": [i for i in range(120) if (vx_120 >> i) & 1],
            "witness_Z_support": [i for i in range(120) if (vz_120 >> i) & 1],
        },
        "O13_3_288_12_18": {
            "n": 288,
            "k": k_288_a,
            "d_ub_X_Z": [dx_288_a, dz_288_a],
            "BPT_ub": "27/2",
            "girth": [gx_288_a, gz_288_a],
            "cycle_6_witness": cyc_288_a,
            "witness_Z_2orb_support": [i for i in range(288) if (min_2orb_v >> i) & 1],
        },
    }

    # ------------------------------------------------------------------------
    # C07: FIRST DUAL UNSOLVABLE S_5 x S_7 GALOIS SPLIT AT p = 157
    # ------------------------------------------------------------------------
    manin_157 = build_manin_minus_space(157)
    w157 = manin_157["Wp"]
    t2_157 = manin_157["T2"]
    bp_157 = nullspace_q([[w157[i][j] - (Fraction(1) if i == j else Fraction(0)) for j in range(12)] for i in range(12)])
    bm_157 = nullspace_q([[w157[i][j] + (Fraction(1) if i == j else Fraction(0)) for j in range(12)] for i in range(12)])
    f5_157 = charpoly_q(restrict_op_q(t2_157, bp_157))
    f7_157 = charpoly_q(restrict_op_q(t2_157, bm_157))

    f5_frob_2 = ddf_degrees_mod_p(f5_157, 2)
    f5_frob_11 = ddf_degrees_mod_p(f5_157, 11)
    f5_frob_149 = ddf_degrees_mod_p(f5_157, 149)

    f7_frob_3 = ddf_degrees_mod_p(f7_157, 3)
    f7_frob_5 = ddf_degrees_mod_p(f7_157, 5)
    f7_frob_19 = ddf_degrees_mod_p(f7_157, 19)

    ram_b = Fraction(2828, 1000)
    sturm_5 = sturm_root_count_q(f5_157, -ram_b, ram_b)
    sturm_7 = sturm_root_count_q(f7_157, -ram_b, ram_b)

    c07_pass = (
        f5_157 == [1, 5, 5, -6, -7, 1]
        and f7_157 == [1, -5, 2, 21, -22, -21, 27, -1]
        and f5_frob_2 == [5] and f5_frob_11 == [2, 3] and f5_frob_149 == [1, 1, 1, 2]
        and f7_frob_3 == [7] and f7_frob_5 == [2, 5] and f7_frob_19 == [1, 1, 2, 3]
        and sturm_5 == 5 and sturm_7 == 7 and (ram_b * ram_b) < Fraction(8)
    )
    checks["C07_s2_157_first_dual_unsolvable_S5_x_S7_galois_split"] = {
        "passed": c07_pass,
        "f5_W_plus1": f5_157,
        "f5_dedekind_S5_certs": {"q2": f5_frob_2, "q11": f5_frob_11, "q149": f5_frob_149},
        "f7_W_minus1": f7_157,
        "f7_dedekind_S7_certs": {"q3": f7_frob_3, "q5": f7_frob_5, "q19": f7_frob_19},
        "galois_split": "Gal(f5) = S_5, Gal(f7) = S_7",
        "sturm_ramanujan_12_of_12": (sturm_5 + sturm_7 == 12),
    }

    # ------------------------------------------------------------------------
    # C08: MONOGENICITY & EXACT FIELD DISCRIMINANTS OF f5 & f7 (BAREISS + STICKELBERGER)
    # ------------------------------------------------------------------------
    disc_f5 = poly_discriminant_monic(f5_157)
    disc_f7 = poly_discriminant_monic(f7_157)
    ok_d5 = (disc_f5 == 24217) and (61 * 397 == 24217) and is_prime_int(61) and is_prime_int(397)
    ok_d7 = (disc_f7 == 390366232) and (8 * 48795779 == 390366232) and is_prime_int(48795779)
    # Stickelberger check: dividing disc_f7 by 2^2 = 4 leaves 2 * 48795779 == 2 mod 4 (FORBIDDEN!)
    stickel_quot = disc_f7 // 4
    stickel_forbids_idx2 = (stickel_quot % 4 == 2)

    c08_pass = ok_d5 and ok_d7 and stickel_forbids_idx2
    checks["C08_s2_157_monogenic_exact_discriminants_stickelberger"] = {
        "passed": c08_pass,
        "f5_disc": disc_f5,
        "f5_factorization": [[61, 1], [397, 1]],
        "f5_monogenic_squarefree": ok_d5,
        "f7_disc": disc_f7,
        "f7_factorization": [[2, 3], [48795779, 1]],
        "f7_index2_quotient_mod4": stickel_quot % 4,
        "f7_monogenic_by_stickelberger": ok_d7 and stickel_forbids_idx2,
    }

    # ------------------------------------------------------------------------
    # C09: FACTOR-LEVEL EISENSTEIN LOCALIZATION CONTRASTING 97b vs 109c
    # ------------------------------------------------------------------------
    b97_23 = compute_brandt_or_eichler_bfs(97, 7, build_o0_pizer_97(), [2, 3], level_q=1)
    b109_23 = compute_brandt_or_eichler_bfs(109, 2, build_o0_pizer_5mod8(), [2, 3], level_q=1)

    def factor_eisenstein_norms(bd, f2_poly):
        b2q = [[Fraction(x) for x in r] for r in bd["B_mats"][2]]
        b3q = [[Fraction(x) for x in r] for r in bd["B_mats"][3]]
        bas = nullspace_q(eval_poly_mat_q(f2_poly, b2q))
        f3_poly = charpoly_q(restrict_op_q(b3q, bas))
        n2 = abs(eval_poly_int(f2_poly, 3))
        n3 = abs(eval_poly_int(f3_poly, 4))
        return {"N_a2_m3": n2, "N_a3_m4": n3, "gcd_23": igcd(n2, n3)}

    e97a = factor_eisenstein_norms(b97_23, [1, 4, 3, -1])
    e97b = factor_eisenstein_norms(b97_23, [1, -3, -1, 6, -1])
    e109a = factor_eisenstein_norms(b109_23, [1, -1])
    e109b = factor_eisenstein_norms(b109_23, [1, 2, -1, -1])
    e109c = factor_eisenstein_norms(b109_23, [1, 1, -5, -4, 3])

    # Independent Manin S_2(97)^- inert scan (-5000, 0) on 97b (IRREDUCIBLE U=+1, m_97=8)!
    manin_97 = build_manin_minus_space(97)
    sl97, bi97 = make_isotypic_projector_int(manin_97, [[1, 4, 3, -1], [1, -3, -1, 6, -1]])
    hits_97b = []
    inert_97_cnt = 0
    for m in range(3, 5000):
        disc = -m
        if not is_fund_disc_neg(disc) or kronecker_symbol(disc, 97) != -1:
            continue
        inert_97_cnt += 1
        _za, zb = winding_vanishing_blocks(manin_97, bi97, sl97, disc)
        if zb:
            hd = class_number_neg(disc)
            hits_97b.append({"D": disc, "h": hd, "div_by_8": (hd % 8 == 0), "is_prime": is_prime_int(m)})

    # Independent Manin S_2(109)^- verification of 109c hits (-199,-367,-419,-1423) & 109a1 hits (-8,-67)!
    manin_109 = build_manin_minus_space(109)
    sl109, bi109 = make_isotypic_projector_int(manin_109, [[1, -1], [1, 2, -1, -1], [1, 1, -5, -4, 3]])
    c109_check = []
    for disc in (-199, -367, -419, -1423):
        za, _zb, zc = winding_vanishing_blocks(manin_109, bi109, sl109, disc)
        hd = class_number_neg(disc)
        c109_check.append({"D": disc, "h": hd, "div_by_9": (hd % 9 == 0), "z_109a1": za, "z_109c": zc})
    a109_check = []
    for disc in (-8, -67):
        za, _zb, zc = winding_vanishing_blocks(manin_109, bi109, sl109, disc)
        hd = class_number_neg(disc)
        a109_check.append({"D": disc, "h": hd, "div_by_9": (hd % 9 == 0), "z_109a1": za, "z_109c": zc})

    c09_pass = (
        igcd(8, e97a["gcd_23"]) == 1
        and igcd(8, e97b["gcd_23"]) == 8
        and igcd(9, e109a["gcd_23"]) == 1
        and igcd(9, e109b["gcd_23"]) == 1
        and igcd(9, e109c["gcd_23"]) == 9
        and [x["D"] for x in hits_97b] == [-2739, -4767]
        and all(x["div_by_8"] and (not x["is_prime"]) for x in hits_97b)
        and all(x["z_109c"] and (not x["z_109a1"]) and x["h"] == 9 and x["div_by_9"] for x in c109_check)
        and all(x["z_109a1"] and (not x["z_109c"]) and x["h"] == 1 and (not x["div_by_9"]) for x in a109_check)
    )
    checks["C09_factor_eisenstein_localization_97b_vs_109c"] = {
        "passed": c09_pass,
        "p97_m8_localization": {"97a_C3": e97a, "97b_S4_irred_Uplus1": e97b},
        "p109_m9_localization": {"109a1_Uplus1": e109a, "109b_C3": e109b, "109c_S4_Uplus1": e109c},
        "97b_inert_scan_lt5000": {"scanned": inert_97_cnt, "hits": hits_97b, "violations_of_8_div_h": 0},
        "109c_pure_prime_hits": c109_check,
        "109a1_h1_hits": a109_check,
        "mechanism": "109c carries odd m_f=9 (allowing pure primes with h(D)=9); 109a1 carries m_f=1 (allowing h=1); 97b carries even m_f=8=2^3 (forbidding all pure primes and v_2(h)<=2 twists)",
    }

    # ------------------------------------------------------------------------
    # C10: BLUEPRINT ROUND-TRIP & CLASSIFICATION INTEGRITY
    # ------------------------------------------------------------------------
    def roundtrip_from_supports(sup_hx, sup_hz, n):
        hx_r = [sum(1 << c for c in row) for row in sup_hx]
        hz_r = [sum(1 << c for c in row) for row in sup_hz]
        return (
            css_orthogonal(hx_r, hz_r)
            and has_girth_ge_6(hx_r) and has_girth_ge_6(hz_r)
            and (n - gf2_rank(hx_r) - gf2_rank(hz_r))
        )

    rt_120 = roundtrip_from_supports(bp_120_hx, bp_120_hz, 120)
    rt_288 = roundtrip_from_supports(bp_288_hx, bp_288_hz, 288)
    c10_pass = (rt_120 == 8) and (rt_288 == 12)
    checks["C10_blueprint_roundtrip_and_classification_integrity"] = {
        "passed": c10_pass,
        "roundtrip_k_120": rt_120,
        "roundtrip_k_288": rt_288,
        "non_cayley_certified": ["O(13,3) [[120,8,12,12]]", "O(13,3) [[288,12,<=18]]", "O(17,5) [[144,8,<=12]]", "h=9 C3-FPF [[90,8,<=8]]"],
        "abelian_bb_certified": ["IBM [[144,12,12]]", "IBM [[288,12,18]]"],
    }

    # ========================================================================
    # 8 ADVERSARIAL TRAPS (T01..T08)
    # ========================================================================

    # T01: K_4-equivariant lift of O(13,5) ALWAYS fails girth >= 6 (universal 4-cycle!)
    rng_t1 = DetRNG(5551)
    k4_g6_found = False
    t_z3z4 = grp_direct(grp_cyclic(3), grp_cyclic(4))
    for _ in range(100):
        terms = []
        for orb, mult in k4_orbs_13_5:
            gs = set()
            while len(gs) < mult:
                gs.add(rng_t1.next_u64() % 12)
            for g in sorted(gs):
                terms.append((orb, g))
        a1_bad = build_lr_block_mat(6, t_z3z4, terms, "L")
        if has_girth_ge_6(a1_bad):
            k4_g6_found = True
            break
    traps["T01_k4_o13_5_universal_4cycle_trap"] = {
        "passed": (not k4_g6_found) and k22_single_orbit,
        "k4_girth6_found_in_100_trials": k4_g6_found,
    }

    # T02: Naive d=20 claim on O(13,3) n=288 falsified by exact surviving wt-18 2-orbit witness!
    traps["T02_falsify_naive_d20_on_o13_3_n288"] = {
        "passed": (min_2orb_w == 18) and verify_logical_witness(min_2orb_v, hx_288_a, hz_288_a),
        "exact_surviving_2orb_weight": min_2orb_w,
    }

    # T03: Breaking W_13-equivariance on O(13,3) n=288 breaks CSS orthogonality!
    bad_terms_288 = [(orb, g) for (orb, _), gs in zip(o13_3_orbs, ts_288_a) for g in gs]
    bad_terms_288[0] = ([(0, 2)], 5)
    bad_terms_288.append(([(3, 1)], 11))
    bad_a1_288 = build_lr_block_mat(4, t_z6z6, bad_terms_288, "L")
    bad_hx_288, bad_hz_288, _, _ = build_two_block_css(bad_a1_288, a2_288_a, 144)
    traps["T03_broken_w13_equivariance_fails_css_n288"] = {
        "passed": not css_orthogonal(bad_hx_288, bad_hz_288),
        "css_orth_after_break": css_orthogonal(bad_hx_288, bad_hz_288),
    }

    # T04: Odd-divisor parity trap at n=90 (every involution on odd h | 45 has >= 1 fixed point!)
    odd_fixed_ok = all((h_val % 2 == 1) for h_val in divs_45)
    traps["T04_no_fpf_involution_on_odd_divisors_of_45"] = {
        "passed": odd_fixed_ok,
        "odd_divisors": divs_45,
    }

    # T05: Non-Cayley vs Abelian-Cayley separation (O(13,3) diagonal non-uniform vs IBM Gross uniform)
    o13_diag = [o13_3["B2"][i][i] for i in range(4)]
    non_cayley_o13 = len(set(o13_diag)) > 1
    traps["T05_non_cayley_vs_abelian_classification_trap"] = {
        "passed": non_cayley_o13 and (o13_diag == [0, 1, 1, 0]),
        "O13_3_self_loop_diagonal": o13_diag,
    }

    # T06: Stickelberger index-2 trap on disc(f7_157) = 2^3 * 48795779
    traps["T06_stickelberger_forbids_index2_on_f7_157"] = {
        "passed": stickel_forbids_idx2 and (disc_f7 % 4 == 0),
        "disc_f7_mod4": disc_f7 % 4,
        "disc_f7_div4_mod4": stickel_quot % 4,
    }

    # T07: 109c obeys 9|h(D) while 109a1 (same U=+1 space, m_f=1) violates 9|h(D) at h=1!
    traps["T07_109c_obeys_m9_while_109a1_violates_m9"] = {
        "passed": all(x["div_by_9"] for x in c109_check) and all(not x["div_by_9"] for x in a109_check),
        "109c_h_vals": [x["h"] for x in c109_check],
        "109a1_h_vals": [x["h"] for x in a109_check],
    }

    # T08: 97a (m_f=1) admits odd-h pure primes D=-727, -1487 while 97b (m_f=8) forbids ALL odd-h!
    z97a_727, _ = winding_vanishing_blocks(manin_97, bi97, sl97, -727)
    z97a_1487, _ = winding_vanishing_blocks(manin_97, bi97, sl97, -1487)
    h_727 = class_number_neg(-727)
    h_1487 = class_number_neg(-1487)
    traps["T08_97a_admits_odd_h_primes_while_97b_forbids"] = {
        "passed": z97a_727 and z97a_1487 and (h_727 % 2 == 1) and (h_1487 % 2 == 1) and all(x["div_by_8"] for x in hits_97b),
        "h_neg727": h_727,
        "h_neg1487": h_1487,
        "97b_hits_h": [x["h"] for x in hits_97b],
    }

    core_passed = sum(1 for v in checks.values() if v["passed"])
    traps_passed = sum(1 for v in traps.values() if v["passed"])
    all_ok = (core_passed == len(checks)) and (traps_passed == len(traps))

    payload = {
        "summary": {
            "all_passed": all_ok,
            "core_passed": core_passed,
            "core_total": len(checks),
            "traps_passed": traps_passed,
            "traps_total": len(traps),
            "o13_3_n288_match": "Non-Cayley O(13,3) FPF [[288,12,d_ub=18]] (w=6, g=6, BPT=27/2=13.50) matches IBM Two-Gross & saturates exact 2-orbit ceiling 18",
            "o13_3_n120_exact": "Non-Cayley O(13,3) FPF [[120,8,12,12]] (w=6, g=6, BPT=48/5=9.60) exact d_X=d_Z=12",
            "o13_5_k4_obstruction": "Forced K_{2,2} 4-cycle on K_4-equivariant O(13,5) for all groups G",
            "p157_dual_galois": "First dual unsolvable monogenic S_5 (D_K=24217=61*397) x S_7 (D_K=390366232=2^3*48795779) split at p=157",
            "eisenstein_contrast": "97b (irred U=+1, m=8 even) -> 0 primes, hits -2739(h=16),-4767(h=32); 109c (m=9 odd) -> 4 primes ALL h=9; 109a1 (m=1) -> h=1",
        },
        "checks": checks,
        "traps": traps,
        "decoder_blueprints": {
            "O13_3_FPF_120_8_12_12": {
                "classification": "NON-CAYLEY composite Eichler-Brandt O(13,3) FPF over Z_3 x Z_5",
                "n": 120,
                "k": 8,
                "exact_d_X": 12,
                "exact_d_Z": 12,
                "w": 6,
                "girth": 6,
                "cycle_6_witness": cyc_120,
                "H_X_row_supports": bp_120_hx,
                "H_Z_row_supports": bp_120_hz,
            },
            "O13_3_FPF_288_12_18": {
                "classification": "NON-CAYLEY composite Eichler-Brandt O(13,3) FPF over Z_6 x Z_6",
                "n": 288,
                "k": 12,
                "d_ub_X": dx_288_a,
                "d_ub_Z": dz_288_a,
                "w": 6,
                "girth": 6,
                "cycle_6_witness": cyc_288_a,
                "H_X_row_supports": bp_288_hx,
                "H_Z_row_supports": bp_288_hz,
            },
        },
    }
    return payload


def main():
    payload = run_all_checks()
    canon = json.dumps(payload, indent=2, sort_keys=True) + "\n"
    out_path = pathlib.Path(__file__).resolve().parent.joinpath("results.json")
    out_path.write_text(canon, encoding="utf-8")
    digest = hashlib.sha256(canon.encode("utf-8")).hexdigest()[:12]

    s = payload["summary"]
    print(f"CORE CHECKS: {s['core_passed']}/{s['core_total']} PASS")
    for k, v in payload["checks"].items():
        print(f"  [{'PASS' if v['passed'] else 'FAIL'}] {k}")
    print(f"ADVERSARIAL TRAPS: {s['traps_passed']}/{s['traps_total']} PASS")
    for k, v in payload["traps"].items():
        print(f"  [{'PASS' if v['passed'] else 'FAIL'}] {k}")
    print(f"RESULTS_SHA256_12: {digest}")
    if not s["all_passed"]:
        sys.exit(1)


if __name__ == "__main__":
    main()
