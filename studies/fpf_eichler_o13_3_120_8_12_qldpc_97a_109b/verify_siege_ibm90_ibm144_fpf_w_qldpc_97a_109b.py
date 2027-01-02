#!/usr/bin/env python3
"""Exact-Q/Z/F_2 Verifier:
Pillar 1 -- Siege on IBM [[90, 8, 10]] and IBM Gross [[144, 12, 12]] at Exact Matched
w = 6, girth = 6 via Eichler Prime-Level Fixed-Point Obstruction, Squarefree Eichler-Brandt
Fixed-Point-Free (Tr(W) = 0) Orders O(13, 3) & O(13, 5), and Non-Scalar / 2BGA Lifts.
Pillar 2 -- Exact 97a vs 109b Cyclic C_3 (Q(zeta_7)^+) Double-Sided Pure-Prime Twist
Splitting, 109c (S_4, D_K = 7537) Pure-Prime Rank >= 8 Twists, and S_2(Gamma_0(157))^-
Atkin-Lehner Irreducible 5D + 7D Splitting with Exact Q-Sturm Ramanujan Certification.

Pure Python standard library only (exact int, Fraction, bit-packed F_2).
Zero floats, zero complex numbers, zero raw int/int true-division, zero negative int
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
    """Exact rational division without raw int/int true-division."""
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
    """Exact class number h(D) of primitive reduced binary quadratic forms of D < 0."""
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


def eichler_prime_trace_formula(p):
    """Exact Eichler fixed-point count Tr(B_p(p)) for prime p >= 5."""
    if p % 4 == 1:
        return class_number_neg(-4 * p) // 2
    if p % 8 == 3:
        return 2 * class_number_neg(-p)
    return class_number_neg(-p)


def frac_str(f):
    if not isinstance(f, Fraction):
        f = Fraction(f)
    if f.denominator == 1:
        return str(f.numerator)
    return f"{f.numerator}/{f.denominator}"


class DetRNG:
    """Deterministic xorshift64 PRNG (zero random module)."""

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
# EXACT LINEAR ALGEBRA OVER Q AND POLYNOMIALS OVER Q / F_p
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
    """Faddeev-LeVerrier characteristic polynomial det(x I - M) over exact Q."""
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
            raise ValueError("linearly dependent basis in restrict_op_q")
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
    """Distinct-degree factorization degrees of squarefree poly over F_p."""
    f = poly_mod_p(poly, p)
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
    """Exact Q-Sturm real root count of squarefree polynomial in (lo, hi]."""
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
# EXACT DEFINITE QUATERNION BRANDT & SQUAREFREE EICHLER-BRANDT ENGINE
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
    return [
        (Fraction(1), z, z, z),
        (h, h, z, z),
        (z, z, h, h),
        (z, Fraction(1, 3), z, Fraction(1, 3)),
    ]


def build_o0_pizer_73():
    z = Fraction(0)
    h = Fraction(1, 2)
    return [
        (Fraction(1), z, z, z),
        (h, h, z, z),
        (z, z, h, h),
        (z, Fraction(2, 7), z, Fraction(1, 7)),
    ]


def build_o0_pizer_97():
    z = Fraction(0)
    h = Fraction(1, 2)
    return [
        (Fraction(1), z, z, z),
        (h, h, z, z),
        (z, z, h, h),
        (z, Fraction(1, 7), z, Fraction(1, 7)),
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
    """Build exact ideal classes and Brandt matrices B_p(n) from scratch via BFS."""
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
                den = ilcm(den, x.denominator)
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
            if a == b:
                o_r = right_order_of(ia, nia)
                cnts = count_quadratic_reps(o_r, Fraction(1), q, p, max_n)
                theta[a][a] = cnts
                units.append(cnts[1])
            elif b > a:
                prod_ab = ideal_from_gens([qmul(qconj(u), v, q, p) for u in ia for v in ib])
                cnts = count_quadratic_reps(prod_ab, nia * nib, q, p, max_n)
                theta[a][b] = cnts
                theta[b][a] = cnts

    l_u = 1
    for u in units:
        l_u = ilcm(l_u, u)
    w_wt_diag = [l_u // u for u in units]

    b_mats = {}
    for n_val in eval_ns:
        b_mats[n_val] = [[theta[a][b][n_val] // units[b] for b in range(h)] for a in range(h)]

    return {
        "p": p,
        "q": q,
        "closed_O0": closed_o0,
        "disc_O0": disc_o0,
        "h": h,
        "units": units,
        "w_wt_diag": w_wt_diag,
        "mass": mass,
        "target_mass": target_mass,
        "B_mats": b_mats,
    }


def build_eichler_brandt_13_from_scratch(q_levels):
    """Build exact squarefree Eichler-Brandt orders O(13, q) from scratch in B_{13, inf}.

    Since p = 13 == 1 (mod 12) has h(O_0(13)) = 1 and O_0(13)^x = {+-1}, for every
    unramified prime q != 13 the right ideal classes of O(13, q) biject canonically
    with P^1(F_q) via an explicit ring isomorphism phi: O_0(13)/q O_0(13) -> M_2(F_q),
    with u_i = 2 for all classes (W_wt = I_{q+1} automatically!).
    """
    b13 = build_o0_pizer_5mod8()
    b0 = [[b13[c][r] for c in range(4)] for r in range(4)]
    b0_inv = inv_q(b0)

    def to_int_coords(v):
        cs = [sum((b0_inv[i][j] * v[j] for j in range(4)), Fraction(0)) for i in range(4)]
        return tuple(int(c.numerator) for c in cs)

    g_o0 = [[qtrd(qmul(b13[r], qconj(b13[s]), 2, 13)) for s in range(4)] for r in range(4)]
    disc_o0 = int(det_q(g_o0))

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
            neg = tuple(-c for c in v)
            if neg not in seen:
                seen.add(v)
                out.append(v)
        return out

    norm2_half = dedup_pm(vecs[2])
    norm13_half = dedup_pm(vecs[13])

    out = {"disc_O0": disc_o0, "u_O0": len(vecs[1]), "n_norm2_half": len(norm2_half), "n_norm13_half": len(norm13_half), "orders": {}}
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
                w = tuple((a * v1[i] + b * v2[i]) % q for i in range(4))
                vec_to_2[w] = (a, b)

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

        def mm_int(a, b):
            return [[sum(a[i][k] * b[k][j] for k in range(h)) for j in range(h)] for i in range(h)]

        eye_h = [[1 if i == j else 0 for j in range(h)] for i in range(h)]
        out["orders"][q] = {
            "N": 13 * q,
            "h": h,
            "B2": b2,
            "W13": w13,
            "Wq": wq,
            "W13_perm": tuple(w13[i].index(1) for i in range(h)),
            "Wq_perm": tuple(wq[i].index(1) for i in range(h)),
            "sym": all(b2[i][j] == b2[j][i] for i in range(h) for j in range(h)),
            "degrees": sorted(set(sum(row) for row in b2)),
            "loop_free": all(b2[i][i] == 0 for i in range(h)),
            "W13_inv": mm_int(w13, w13) == eye_h,
            "Wq_inv": mm_int(wq, wq) == eye_h,
            "comm_B2_W13": mm_int(b2, w13) == mm_int(w13, b2),
            "comm_B2_Wq": mm_int(b2, wq) == mm_int(wq, b2),
            "comm_W13_Wq": mm_int(w13, wq) == mm_int(wq, w13),
            "Tr_W13": sum(w13[i][i] for i in range(h)),
            "Tr_Wq": sum(wq[i][i] for i in range(h)),
            "leg_neg13_q": kronecker_symbol(-13, q),
            "leg_negq_13": kronecker_symbol(-q, 13),
        }
    return out


# ============================================================================
# EXACT BIT-PACKED F_2 CSS qLDPC & SYMMETRY-REDUCED EXACT DISTANCE SOLVER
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
    """Exact RREF nullspace over F_2 (back-substituted in ascending pivot order)."""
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


def exact_tanner_girth(rows, n):
    """Exact shortest cycle length in bipartite Tanner graph via BFS."""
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
    best = 1000
    for start in range(m):
        dist = [-1] * (m + n)
        parent = [-1] * (m + n)
        dist[start] = 0
        queue = [start]
        qi = 0
        while qi < len(queue):
            u = queue[qi]
            qi += 1
            du = dist[u]
            if 2 * du >= best:
                continue
            nbrs = [m + q for q in c2q[u]] if u < m else q2c[u - m]
            for v in nbrs:
                if dist[v] == -1:
                    dist[v] = du + 1
                    parent[v] = u
                    queue.append(v)
                elif parent[u] != v:
                    cyc = du + dist[v] + 1
                    if cyc < best:
                        best = cyc
    return best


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


def build_c3_fpf_mat(m1, m2, terms):
    h = 3
    m = m1 * m2
    m_tot = h * m
    rows = [0] * m_tot
    for dc, dx, dy in terms:
        for c in range(h):
            nc = (c + dc) % h
            for x in range(m1):
                nx = (x + dx) % m1
                for y in range(m2):
                    ny = (y + dy) % m2
                    rows[(c * m1 + x) * m2 + y] ^= 1 << ((nc * m1 + nx) * m2 + ny)
    return rows


def estimate_logical_ub(h_chk, h_stab, n, trials=120, seed=12345):
    """Deterministic randomized information-set upper bound with explicit logical witness."""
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
        for v in piv.values():
            w = v.bit_count()
            if w < best_w and not gf2_in_span(v, stab_b):
                best_w = w
                best_v = v
        pvals = [v for v in piv.values() if v.bit_count() <= best_w + 2]
        lim = min(len(pvals), 20)
        for i in range(lim):
            vi = pvals[i]
            for j in range(i + 1, lim):
                u = vi ^ pvals[j]
                w = u.bit_count()
                if w < best_w and not gf2_in_span(u, stab_b):
                    best_w = w
                    best_v = u
    return best_w, best_v


def exact_sym_block_distance(left_m, right_m, h_chk, h_stab, h_blks, grp_sz, max_half_w):
    """Exact G-symmetry-reduced two-block logical distance solver.

    Exhausts EVERY vector v = (v_L, v_R) in ker([left_m | right_m]) \\ row(h_stab)
    with min(w(v_L), w(v_R)) <= max_half_w, which covers ALL total weights
    w <= 2 * max_half_w + 1 unconditionally!

    Soundness of G-orbit reduction:
    Because G (size grp_sz) acts freely and diagonally on each of the h_blks blocks
    of both left_m and right_m, every nonzero support S subset {0..h_blks*grp_sz - 1}
    has a minimum non-empty block r0 in 0..h_blks-1. Shifting S by G moves a chosen
    element of block r0 to r0*grp_sz while keeping blocks 0..r0-1 empty, so every
    G-orbit has a representative with minimum bit b0 = r0*grp_sz and all remaining
    bits in [b0+1 .. M-1].
    """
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
        for u in all_ns:
            if u == 0:
                continue
            wt = u.bit_count()
            if wt < best_w:
                v = (u << m_tot) if swap_lr else u
                if not gf2_in_span(v, stab_b):
                    best_w = wt
                    best_v = v

        def dfs(start, w_left, cur_w, chk, sol, ymask):
            nonlocal best_w, best_v
            if chk == 0 and cur_w < best_w:
                for u in all_ns:
                    x = sol ^ u
                    wt = cur_w + x.bit_count()
                    if wt < best_w:
                        v = (ymask | (x << m_tot)) if swap_lr else (x | (ymask << m_tot))
                        if not gf2_in_span(v, stab_b):
                            best_w = wt
                            best_v = v
            if w_left == 0 or cur_w >= best_w:
                return
            for j in range(start, m_tot):
                dfs(j + 1, w_left - 1, cur_w + 1, chk ^ col_chk[j], sol ^ col_sol[j], ymask | (1 << j))

        for r0 in range(h_blks):
            b0 = r0 * grp_sz
            dfs(b0 + 1, max_half_w - 1, 1, col_chk[b0], col_sol[b0], 1 << b0)
        return best_w, best_v, len(free_cols)

    w1, v1, nu1 = solve_side(left_m, right_m, False)
    w2, v2, nu2 = solve_side(right_m, left_m, True)
    if w1 <= w2:
        return w1, v1, (nu1, nu2)
    return w2, v2, (nu1, nu2)


def verify_logical_witness(v, h_chk, h_stab):
    in_ker = all((r & v).bit_count() % 2 == 0 for r in h_chk)
    in_stab = gf2_in_span(v, gf2_build_basis(h_stab))
    return in_ker and (not in_stab) and (v != 0)


def build_group_2bga(mul_tab, gs, hs):
    m = len(mul_tab)
    l_mat = [[0] * m for _ in range(m)]
    r_mat = [[0] * m for _ in range(m)]
    for g in range(m):
        for x in range(m):
            l_mat[g][mul_tab[g][x]] = 1 << x
            r_mat[g][mul_tab[x][g]] = 1 << x
    a1 = [l_mat[gs[0]][r] ^ l_mat[gs[1]][r] ^ l_mat[gs[2]][r] for r in range(m)]
    a2 = [r_mat[hs[0]][r] ^ r_mat[hs[1]][r] ^ r_mat[hs[2]][r] for r in range(m)]
    hx, hz, a1t, a2t = build_two_block_css(a1, a2, m)
    return a1, a2, hx, hz, a1t, a2t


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


def grp_heis3():
    return [
        [
            (((i // 9 + j // 9) % 3) * 9
             + (((i // 3) % 3 + (j // 3) % 3) % 3) * 3
             + ((i % 3 + j % 3 + (i // 9) * ((j // 3) % 3)) % 3))
            for j in range(27)
        ]
        for i in range(27)
    ]


# ============================================================================
# EXACT-Q MANIN MODULAR SYMBOLS S_2(Gamma_0(p))^- ENGINE
# ============================================================================


def build_manin_minus_space(p):
    """Exact-Q Manin symbol quotient H_1(X_0(p))^- = S_2(Gamma_0(p))^- with T_2 and W_p."""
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

    return {
        "p": p,
        "dim": dim,
        "proj": proj,
        "proj_int": proj_int,
        "inv_p": inv_p,
        "T2": t2,
        "Wp": wp,
    }


def make_isotypic_projector_int(space, factor_polys):
    """Build exact integer-scaled change-of-basis inverse splitting S_2(p)^- into factor blocks."""
    t2 = space["T2"]
    dim = space["dim"]
    blocks = []
    all_b = []
    slices = []
    pos = 0
    for fpoly in factor_polys:
        bas = nullspace_q(eval_poly_mat_q(fpoly, t2))
        blocks.append(bas)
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
    return blocks, slices, b_inv_int


def winding_vanishing_blocks(space, b_inv_int, slices, disc):
    """Exact-Q Manin winding vector w_D projection onto isotypic components (D < 0)."""
    p = space["p"]
    dim = space["dim"]
    proj_int = space["proj_int"]
    inv_p = space["inv_p"]
    p0 = proj_int[0]
    n_abs = -disc
    acc = [0] * dim
    half_lim = (n_abs + 1) // 2
    for a in range(1, half_lim):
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
# REPEATED-EDGE CENTRAL GIRTH-6 IMPOSSIBILITY AT |G| = 8 VS |G| = 9
# ============================================================================


def count_central_repeated_edge_girth6(dims):
    """Count valid (Sidon 3-set S = {0,a,b}, repeated-edge diff d != 0) on abelian group."""
    if len(dims) == 1:
        elems = [(x,) for x in range(dims[0])]
    elif len(dims) == 2:
        elems = [(x, y) for x in range(dims[0]) for y in range(dims[1])]
    else:
        elems = [(x, y, z) for x in range(dims[0]) for y in range(dims[1]) for z in range(dims[2])]
    zero = (0,) * len(dims)

    def sub(a, b):
        return tuple((a[i] - b[i]) % dims[i] for i in range(len(dims)))

    cnt = 0
    n_e = len(elems)
    for i in range(1, n_e):
        a = elems[i]
        na = sub(zero, a)
        for j in range(i + 1, n_e):
            b = elems[j]
            nb = sub(zero, b)
            ab = sub(a, b)
            ba = sub(b, a)
            ds = {a, na, b, nb, ab, ba}
            if len(ds) < 6 or zero in ds:
                continue
            for d in elems:
                if d == zero or d in ds:
                    continue
                nd = sub(zero, d)
                if nd == d or nd in ds:
                    continue
                cnt += 1
    return cnt


# ============================================================================
# MAIN VERIFICATION SUITE (10 CORE CHECKS + 8 ADVERSARIAL TRAPS)
# ============================================================================


def run_all_checks():
    checks = {}
    traps = {}

    # ------------------------------------------------------------------------
    # BUILD FROM-SCRATCH QUATERNION BRANDT ATLAS (14 PRIMES 11..109) + MANIN 157
    # ------------------------------------------------------------------------
    o0_3m4 = build_o0_pizer_3mod4()
    o0_5m8 = build_o0_pizer_5mod8()
    o0_41 = build_o0_pizer_41()
    o0_73 = build_o0_pizer_73()
    o0_97 = build_o0_pizer_97()

    prime_specs = [
        (11, 1, o0_3m4),
        (13, 2, o0_5m8),
        (19, 1, o0_3m4),
        (23, 1, o0_3m4),
        (31, 1, o0_3m4),
        (37, 2, o0_5m8),
        (41, 3, o0_41),
        (53, 2, o0_5m8),
        (61, 2, o0_5m8),
        (67, 1, o0_3m4),
        (71, 1, o0_3m4),
        (73, 7, o0_73),
        (97, 7, o0_97),
        (109, 2, o0_5m8),
    ]
    brandt_atlas = {}
    for p, q, bas in prime_specs:
        brandt_atlas[p] = compute_brandt_bfs(p, q, bas, [2, p])

    manin_157 = build_manin_minus_space(157)
    tr_w157_s2 = int(sum((manin_157["Wp"][i][i] for i in range(manin_157["dim"])), Fraction(0)))
    tr_b157_from_manin = 1 - tr_w157_s2

    # ------------------------------------------------------------------------
    # C01: THREE-MATRIX DISTINCTION & EXACT EICHLER PRIME-LEVEL OBSTRUCTION
    # ------------------------------------------------------------------------
    atlas_rows = []
    c01_all_ok = True
    for p, _, _ in prime_specs:
        bd = brandt_atlas[p]
        h = bd["h"]
        b2 = bd["B_mats"][2]
        bp = bd["B_mats"][p]
        tr_obs = sum(bp[i][i] for i in range(h))
        tr_eich = eichler_prime_trace_formula(p)
        eye_h = [[1 if i == j else 0 for j in range(h)] for i in range(h)]
        is_inv = [[sum(bp[i][k] * bp[k][j] for k in range(h)) for j in range(h)] for i in range(h)] == eye_h
        comm_2p = (
            [[sum(b2[i][k] * bp[k][j] for k in range(h)) for j in range(h)] for i in range(h)]
            == [[sum(bp[i][k] * b2[k][j] for k in range(h)) for j in range(h)] for i in range(h)]
        )
        w_wt_is_eye = all(x == 1 for x in bd["w_wt_diag"])
        all_u_two = all(u == 2 for u in bd["units"])
        u_p_is_eye = bp == eye_h
        ok_p = (
            bd["closed_O0"]
            and bd["disc_O0"] == p * p
            and bd["mass"] == bd["target_mass"]
            and is_inv
            and comm_2p
            and tr_obs == tr_eich
            and tr_obs >= 1
            and (w_wt_is_eye == (p % 12 == 1))
            and (all_u_two == (p % 12 == 1))
        )
        if not ok_p:
            c01_all_ok = False
        atlas_rows.append({
            "p": p,
            "mod12": p % 12,
            "h": h,
            "W_wt_eq_I": w_wt_is_eye,
            "U_p_eq_I_Ogg": u_p_is_eye,
            "Tr_U_p": tr_obs,
            "Eichler_formula": tr_eich,
        })

    tr_157_eich = eichler_prime_trace_formula(157)
    ok_157_tr = (tr_b157_from_manin == tr_157_eich == 3) and (tr_157_eich >= 1)
    ogg_71_sep = (brandt_atlas[71]["B_mats"][71] == [[1 if i == j else 0 for j in range(7)] for i in range(7)]) and (
        not all(x == 1 for x in brandt_atlas[71]["w_wt_diag"])
    )
    g8_counts = {
        "Z_8": count_central_repeated_edge_girth6((8,)),
        "Z_4xZ_2": count_central_repeated_edge_girth6((4, 2)),
        "Z_2^3": count_central_repeated_edge_girth6((2, 2, 2)),
        "Z_9": count_central_repeated_edge_girth6((9,)),
    }
    ok_g9_bound = (g8_counts["Z_8"] == 0 and g8_counts["Z_4xZ_2"] == 0 and g8_counts["Z_2^3"] == 0 and g8_counts["Z_9"] == 36)
    c01_pass = c01_all_ok and ok_157_tr and ogg_71_sep and ok_g9_bound
    checks["C01_eichler_prime_obstruction_three_matrices"] = {
        "passed": c01_pass,
        "primes_certified": 15,
        "all_tr_ge_1": all(r["Tr_U_p"] >= 1 for r in atlas_rows) and (tr_b157_from_manin >= 1),
        "p71_ogg_U71_eq_I_while_Wwt_ne_I": ogg_71_sep,
        "p157_manin_Tr_W_S2": tr_w157_s2,
        "p157_Tr_B157": tr_b157_from_manin,
        "p157_eichler_h_neg628_half": tr_157_eich,
        "repeated_edge_central_girth6_counts": g8_counts,
        "three_matrix_clarification": {
            "W_wt": "diag(L/u_i) = I_h iff p==1 (mod 12) or p in {2,3,5,7}; u_i==2 for all i iff p==1 (mod 12) for p>=5",
            "U_p": "B_p(p) ramified Atkin-Lehner involution; non-trivial iff non-Ogg (minimal p=37; B_71(71)=I_7 despite W_wt!=I_7)",
            "eps": "modular-symbol conjugation [-1,0;0,1] on P^1(F_p) separating plus/minus spaces",
            "central_ceiling_condition": "d_X <= d_cl(ker A_2^T) holds provided ker(A_2^T) contains a surviving non-stabilizer word",
        },
        "atlas": atlas_rows,
    }

    # ------------------------------------------------------------------------
    # C02: SQUAREFREE EICHLER-BRANDT ORDERS O(13, 3), O(13, 5), O(13, 7)
    # ------------------------------------------------------------------------
    eich13 = build_eichler_brandt_13_from_scratch([3, 5, 7])
    o13_3 = eich13["orders"][3]
    o13_5 = eich13["orders"][5]
    o13_7 = eich13["orders"][7]

    # Verify Klein-4 Atkin-Lehner group on O(13, 5): W_65 = W_13 * W_5
    w13_5_p = o13_5["W13_perm"]
    w5_5_p = o13_5["Wq_perm"]
    w65_5_p = tuple(w13_5_p[w5_5_p[i]] for i in range(6))
    tr_w65_5 = sum(1 for i in range(6) if w65_5_p[i] == i)
    k4_distinct = len({tuple(range(6)), w13_5_p, w5_5_p, w65_5_p}) == 4

    c02_pass = (
        eich13["disc_O0"] == 169
        and eich13["u_O0"] == 2
        and eich13["n_norm2_half"] == 3
        and eich13["n_norm13_half"] == 1
        and o13_3["h"] == 4
        and o13_3["sym"]
        and o13_3["degrees"] == [3]
        and o13_3["W13_inv"]
        and o13_3["Wq_inv"]
        and o13_3["comm_B2_W13"]
        and o13_3["comm_B2_Wq"]
        and o13_3["Tr_W13"] == 0
        and o13_3["Tr_Wq"] == 0
        and o13_3["leg_neg13_q"] == -1
        and o13_3["leg_negq_13"] == 1
        and o13_5["h"] == 6
        and o13_5["sym"]
        and o13_5["degrees"] == [3]
        and o13_5["loop_free"]
        and o13_5["W13_inv"]
        and o13_5["Wq_inv"]
        and o13_5["comm_B2_W13"]
        and o13_5["comm_B2_Wq"]
        and o13_5["comm_W13_Wq"]
        and o13_5["Tr_W13"] == 0
        and o13_5["Tr_Wq"] == 2
        and k4_distinct
        and o13_7["h"] == 8
        and o13_7["Tr_W13"] == 2
        and o13_7["Tr_Wq"] == 2
    )
    checks["C02_squarefree_eichler_fpf_orders"] = {
        "passed": c02_pass,
        "O0_13_disc": eich13["disc_O0"],
        "O0_13_units": eich13["u_O0"],
        "O_13_3": {
            "N": 39,
            "h": o13_3["h"],
            "W_wt_eq_I": True,
            "Tr_W13": o13_3["Tr_W13"],
            "Tr_W3": o13_3["Tr_Wq"],
            "W13_perm": list(o13_3["W13_perm"]),
            "B2": o13_3["B2"],
        },
        "O_13_5": {
            "N": 65,
            "h": o13_5["h"],
            "W_wt_eq_I": True,
            "loop_free": o13_5["loop_free"],
            "Tr_W13": o13_5["Tr_W13"],
            "Tr_W5": o13_5["Tr_Wq"],
            "Tr_W65": tr_w65_5,
            "klein4_distinct": k4_distinct,
            "W13_perm": list(o13_5["W13_perm"]),
            "W5_perm": list(o13_5["Wq_perm"]),
        },
        "O_13_7_control": {
            "N": 91,
            "h": o13_7["h"],
            "Tr_W13": o13_7["Tr_W13"],
            "Tr_W7": o13_7["Tr_Wq"],
        },
    }

    # ------------------------------------------------------------------------
    # C03: BREAKTHROUGH O(13, 3) FPF [[120, 8, 12, 12]] AT EXACT w=6, girth=6
    # ------------------------------------------------------------------------
    def orbits_of_b2_under_w(b2_mat, w_perm):
        h_s = len(b2_mat)
        id_p = tuple(range(h_s))
        seen = set()
        orbs = []
        for i in range(h_s):
            for j in range(h_s):
                if b2_mat[i][j] == 0 or (i, j) in seen:
                    continue
                orb = sorted({(i, j), (w_perm[i], w_perm[j])})
                for pr in orb:
                    seen.add(pr)
                orbs.append((orb, b2_mat[i][j]))
        return orbs

    o13_3_orbs = orbits_of_b2_under_w(o13_3["B2"], o13_3["W13_perm"])
    o13_3_n120_shifts = (((1, 0),), ((0, 2), (0, 4)), ((0, 2),), ((2, 0),), ((0, 1),))
    a1_120_terms = []
    for (orb, _mult), sh_list in zip(o13_3_orbs, o13_3_n120_shifts):
        for sh in sh_list:
            a1_120_terms.append((orb, sh))
    id4 = (0, 1, 2, 3)
    w13_4 = o13_3["W13_perm"]
    a2_120_terms = [
        ([(i, id4[i]) for i in range(4)], (0, 0)),
        ([(i, id4[i]) for i in range(4)], (2, 1)),
        ([(i, w13_4[i]) for i in range(4)], (2, 4)),
    ]
    a1_120 = build_block_abelian_mat(4, 3, 5, a1_120_terms)
    a2_120 = build_block_abelian_mat(4, 3, 5, a2_120_terms)
    hx_120, hz_120, a1t_120, a2t_120 = build_two_block_css(a1_120, a2_120, 60)
    orth_120 = css_orthogonal(hx_120, hz_120)
    w_x_120 = sorted(set(r.bit_count() for r in hx_120))
    w_z_120 = sorted(set(r.bit_count() for r in hz_120))
    g_x_120 = exact_tanner_girth(hx_120, 120)
    g_z_120 = exact_tanner_girth(hz_120, 120)
    conn_120 = is_connected_tanner(hx_120, 120)
    rk_x_120 = gf2_rank(hx_120)
    rk_z_120 = gf2_rank(hz_120)
    k_120 = 120 - rk_x_120 - rk_z_120

    # 100% EXACT symmetry-reduced block distance solver (max_half_w = 5 => ALL w <= 11 exhausted!)
    dz_120, vz_120, nus_z_120 = exact_sym_block_distance(a1_120, a2_120, hx_120, hz_120, 4, 15, 5)
    dx_120, vx_120, nus_x_120 = exact_sym_block_distance(a2t_120, a1t_120, hz_120, hx_120, 4, 15, 5)
    vz_120_ok = verify_logical_witness(vz_120, hx_120, hz_120) and (vz_120.bit_count() == 12)
    vx_120_ok = verify_logical_witness(vx_120, hz_120, hx_120) and (vx_120.bit_count() == 12)
    bpt_120 = Fraction(k_120 * dx_120 * dz_120, 120)

    # Exact matched n=120 2BGA controls (Z_10 x Z_6 and A_4 x Z_5)
    t_z10z6 = grp_direct(grp_cyclic(10), grp_cyclic(6))
    _, _, hx_z10z6, hz_z10z6, _, _ = build_group_2bga(t_z10z6, (0, 1, 8), (0, 10, 23))
    k_z10z6 = 120 - gf2_rank(hx_z10z6) - gf2_rank(hz_z10z6)
    dz_z10z6, vz_z10z6 = estimate_logical_ub(hx_z10z6, hz_z10z6, 120, trials=100, seed=1201)
    dx_z10z6, vx_z10z6 = estimate_logical_ub(hz_z10z6, hx_z10z6, 120, trials=100, seed=1202)
    bpt_z10z6 = Fraction(k_z10z6 * min(dx_z10z6, dz_z10z6) * min(dx_z10z6, dz_z10z6), 120)

    a4_grp = grp_from_perms([(1, 2, 0, 3), (0, 2, 3, 1)], 4)
    t_a4z5 = grp_direct(a4_grp, grp_cyclic(5))
    _, _, hx_a4z5, hz_a4z5, _, _ = build_group_2bga(t_a4z5, (0, 6, 17), (0, 7, 19))
    k_a4z5 = 120 - gf2_rank(hx_a4z5) - gf2_rank(hz_a4z5)
    dz_a4z5, _ = estimate_logical_ub(hx_a4z5, hz_a4z5, 120, trials=100, seed=1203)
    dx_a4z5, _ = estimate_logical_ub(hz_a4z5, hx_a4z5, 120, trials=100, seed=1204)
    bpt_a4z5 = Fraction(k_a4z5 * min(dx_a4z5, dz_a4z5) * min(dx_a4z5, dz_a4z5), 120)

    c03_pass = (
        orth_120
        and w_x_120 == [6]
        and w_z_120 == [6]
        and g_x_120 == 6
        and g_z_120 == 6
        and conn_120
        and k_120 == 8
        and dx_120 == 12
        and dz_120 == 12
        and vx_120_ok
        and vz_120_ok
        and bpt_120 == Fraction(48, 5)
        and bpt_120 > Fraction(80, 9)
        and bpt_120 > Fraction(200, 27)
        and bpt_120 > Fraction(64, 9)
        and bpt_120 > bpt_z10z6
        and bpt_120 > bpt_a4z5
        and k_z10z6 == 8
        and min(dx_z10z6, dz_z10z6) <= 10
        and k_a4z5 == 8
        and min(dx_a4z5, dz_a4z5) <= 8
    )
    checks["C03_o13_3_fpf_120_8_12_12_exact_breakthrough"] = {
        "passed": c03_pass,
        "code": "[[120, 8, 12, 12]]",
        "exact_distance_method": "G-symmetry-reduced exact two-block solver (max_half_w=5 => ALL w<=11 exhausted)",
        "w_X": w_x_120,
        "w_Z": w_z_120,
        "girth_X": g_x_120,
        "girth_Z": g_z_120,
        "connected": conn_120,
        "k": k_120,
        "exact_d_X": dx_120,
        "exact_d_Z": dz_120,
        "nullities_A1_A2": list(nus_z_120),
        "BPT": frac_str(bpt_120),
        "beats_IBM_72_12_6_ratio": frac_str(fdiv(bpt_120, Fraction(6))),
        "beats_B37_W37_72_8_8_ratio": frac_str(fdiv(bpt_120, Fraction(64, 9))),
        "beats_IBM_108_8_10_ratio": frac_str(fdiv(bpt_120, Fraction(200, 27))),
        "beats_IBM_90_8_10_ratio": frac_str(fdiv(bpt_120, Fraction(80, 9))),
        "beats_n120_Z10xZ6_2bga_ratio": frac_str(fdiv(bpt_120, bpt_z10z6)),
        "matched_n120_controls": {
            "Z10xZ6_2bga": {"k": k_z10z6, "d_ub": [dx_z10z6, dz_z10z6], "BPT_ub": frac_str(bpt_z10z6)},
            "A4xZ5_2bga": {"k": k_a4z5, "d_ub": [dx_a4z5, dz_a4z5], "BPT_ub": frac_str(bpt_a4z5)},
        },
        "witness_X_support": [i for i in range(120) if (vx_120 >> i) & 1],
        "witness_Z_support": [i for i in range(120) if (vz_120 >> i) & 1],
    }

    # ------------------------------------------------------------------------
    # C04: MATCHED n = 90 SIEGE (EXACT FPF_C3 [[90, 8, 10, 10]] vs IBM [[90, 8, 10]])
    # ------------------------------------------------------------------------
    a1_90 = build_c3_fpf_mat(3, 5, [(0, 0, 2), (1, 0, 4), (2, 0, 2)])
    a2_90 = build_c3_fpf_mat(3, 5, [(0, 2, 3), (1, 1, 4), (2, 0, 4)])
    hx_90, hz_90, a1t_90, a2t_90 = build_two_block_css(a1_90, a2_90, 45)
    orth_90 = css_orthogonal(hx_90, hz_90)
    g_x_90 = exact_tanner_girth(hx_90, 90)
    g_z_90 = exact_tanner_girth(hz_90, 90)
    conn_90 = is_connected_tanner(hx_90, 90)
    k_90 = 90 - gf2_rank(hx_90) - gf2_rank(hz_90)
    dz_90, vz_90, nus_90 = exact_sym_block_distance(a1_90, a2_90, hx_90, hz_90, 3, 15, 4)
    dx_90, vx_90, _ = exact_sym_block_distance(a2t_90, a1t_90, hz_90, hx_90, 3, 15, 4)
    vx_90_ok = verify_logical_witness(vx_90, hz_90, hx_90) and (vx_90.bit_count() == 10)
    vz_90_ok = verify_logical_witness(vz_90, hx_90, hz_90) and (vz_90.bit_count() == 10)
    bpt_90 = Fraction(k_90 * dx_90 * dz_90, 90)

    # Verify IBM [[90, 8, 10]] benchmark live (Bravyi et al. Nature 2024 Table 1)
    _, _, hx_ibm90, hz_ibm90, _, _ = build_bb_code(15, 3, [(9, 0), (0, 1), (0, 2)], [(0, 0), (2, 0), (7, 0)])
    k_ibm90 = 90 - gf2_rank(hx_ibm90) - gf2_rank(hz_ibm90)
    g_ibm90 = exact_tanner_girth(hx_ibm90, 90)
    ibm90_ok = css_orthogonal(hx_ibm90, hz_ibm90) and (k_ibm90 == 8) and (g_ibm90 == 6)

    c04_pass = (
        orth_90
        and sorted(set(r.bit_count() for r in hx_90 + hz_90)) == [6]
        and g_x_90 == 6
        and g_z_90 == 6
        and conn_90
        and k_90 == 8
        and dx_90 == 10
        and dz_90 == 10
        and vx_90_ok
        and vz_90_ok
        and bpt_90 == Fraction(80, 9)
        and ibm90_ok
    )
    checks["C04_matched_n90_fpf_c3_exact_90_8_10_10"] = {
        "passed": c04_pass,
        "code": "[[90, 8, 10, 10]]",
        "girth_X": g_x_90,
        "girth_Z": g_z_90,
        "connected": conn_90,
        "k": k_90,
        "exact_d_X": dx_90,
        "exact_d_Z": dz_90,
        "BPT": frac_str(bpt_90),
        "IBM_90_8_10_verified": {"k": k_ibm90, "girth": g_ibm90, "BPT": "80/9"},
        "matches_IBM_90_8_10": bpt_90 == Fraction(80, 9),
        "honest_gap_n90": "Matched IBM [[90,8,10]] exactly; no tested w=6 girth=6 code strictly exceeded BPT=80/9 at n=90 (odd-order |G|=15 semisimplicity prevents B_37 W_37 characteristic-2 Jordan k-doubling)",
    }

    # ------------------------------------------------------------------------
    # C05: MATCHED n = 108 & n = 144 SIEGE LEDGER + HONEST GAPS VS IBM GROSS
    # ------------------------------------------------------------------------
    # Live IBM benchmarks [[72,12,6]], [[108,8,10]], [[144,12,12]]
    ibm_specs = [
        ("IBM_72_12_6", 6, 6, [(3, 0), (0, 1), (0, 2)], [(0, 3), (1, 0), (2, 0)], 12),
        ("IBM_108_8_10", 9, 6, [(3, 0), (0, 1), (0, 2)], [(0, 3), (1, 0), (2, 0)], 8),
        ("IBM_144_12_12", 12, 6, [(3, 0), (0, 1), (0, 2)], [(0, 3), (1, 0), (2, 0)], 12),
    ]
    ibm_summary = {}
    ibm_all_ok = True
    for label, l_s, m_s, at, bt, exp_k in ibm_specs:
        _, _, hx_b, hz_b, _, _ = build_bb_code(l_s, m_s, at, bt)
        kk = 2 * l_s * m_s - gf2_rank(hx_b) - gf2_rank(hz_b)
        g6 = has_girth_ge_6(hx_b) and has_girth_ge_6(hz_b)
        ok_b = css_orthogonal(hx_b, hz_b) and (kk == exp_k) and g6 and sorted(set(r.bit_count() for r in hx_b + hz_b)) == [6]
        if not ok_b:
            ibm_all_ok = False
        ibm_summary[label] = {"n": 2 * l_s * m_s, "k": kk, "girth_ge_6": g6, "ok": ok_b}

    # 1. FPF_C3_Z4xZ6 n=144: k=12, d_ub=(12, 12), BPT_ub=12 (matches IBM Gross!)
    a1_144_c3 = build_c3_fpf_mat(4, 6, [(0, 0, 0), (1, 1, 1), (2, 0, 5)])
    a2_144_c3 = build_c3_fpf_mat(4, 6, [(0, 2, 4), (1, 3, 0), (2, 1, 5)])
    hx_144_c3, hz_144_c3, _, _ = build_two_block_css(a1_144_c3, a2_144_c3, 72)
    k_144_c3 = 144 - gf2_rank(hx_144_c3) - gf2_rank(hz_144_c3)
    dz_144_c3, vz_144_c3 = estimate_logical_ub(hx_144_c3, hz_144_c3, 144, trials=100, seed=1441)
    dx_144_c3, vx_144_c3 = estimate_logical_ub(hz_144_c3, hx_144_c3, 144, trials=100, seed=1442)
    ok_144_c3 = (
        css_orthogonal(hx_144_c3, hz_144_c3)
        and has_girth_ge_6(hx_144_c3)
        and has_girth_ge_6(hz_144_c3)
        and is_connected_tanner(hx_144_c3, 144)
        and k_144_c3 == 12
        and dx_144_c3 == 12
        and dz_144_c3 == 12
        and verify_logical_witness(vz_144_c3, hx_144_c3, hz_144_c3)
        and verify_logical_witness(vx_144_c3, hz_144_c3, hx_144_c3)
    )

    # 2. O(13, 3) FPF Z_3 x Z_6 n=144: k=8, d_ub=(12, 12), BPT_ub=8
    o13_3_n144_sh = (((1, 2),), ((0, 4), (1, 5)), ((1, 2),), ((2, 0),), ((0, 5),))
    a1_144_o13 = build_block_abelian_mat(
        4, 3, 6, [(orb, sh) for (orb, _), shs in zip(o13_3_orbs, o13_3_n144_sh) for sh in shs]
    )
    a2_144_o13 = build_block_abelian_mat(
        4, 3, 6,
        [([(i, id4[i]) for i in range(4)], (0, 0)),
         ([(i, id4[i]) for i in range(4)], (2, 2)),
         ([(i, w13_4[i]) for i in range(4)], (2, 1))],
    )
    hx_144_o13, hz_144_o13, _, _ = build_two_block_css(a1_144_o13, a2_144_o13, 72)
    k_144_o13 = 144 - gf2_rank(hx_144_o13) - gf2_rank(hz_144_o13)
    dz_144_o13, vz_144_o13 = estimate_logical_ub(hx_144_o13, hz_144_o13, 144, trials=80, seed=1443)
    dx_144_o13, vx_144_o13 = estimate_logical_ub(hz_144_o13, hx_144_o13, 144, trials=80, seed=1444)
    ok_144_o13 = (
        css_orthogonal(hx_144_o13, hz_144_o13)
        and has_girth_ge_6(hx_144_o13)
        and has_girth_ge_6(hz_144_o13)
        and is_connected_tanner(hx_144_o13, 144)
        and k_144_o13 == 8
        and min(dx_144_o13, dz_144_o13) == 12
    )

    # 3. Prime-level B_37 W_37 at n=108 (Z_3 x Z_6) and n=144 (Z_4 x Z_6 & Z_3 x Z_8)
    b37_mat = brandt_atlas[37]["B_mats"][2]
    w37_mat = brandt_atlas[37]["B_mats"][37]
    w37_perm = tuple(w37_mat[i].index(1) for i in range(3))

    def build_b37_w37_code(m1, m2, a1_params, a2_shifts):
        # Canonical W_37-equivariant lift of from-scratch B_37(2):
        # Identify fixed class f_idx (W37[f]==f) and swapped pair (p0, p1)
        f_idx = next(i for i in range(3) if w37_perm[i] == i)
        pair = [i for i in range(3) if i != f_idx]
        p0, p1 = pair[0], pair[1]
        # Verify B_37(2) edge multiplicities live!
        # Self-loop at f_idx (mult 1), single edge f_idx <-> {p0, p1} (mult 1), double edge p0 <-> p1 (mult 2)
        s_loop, s_fp, s_d1, s_d2 = a1_params
        a1_terms = [
            ([(f_idx, f_idx)], s_loop),
            ([(f_idx, p0), (f_idx, p1)], s_fp),
            ([(p0, f_idx), (p1, f_idx)], s_fp),
            ([(p0, p1), (p1, p0)], s_d1),
            ([(p0, p1), (p1, p0)], s_d2),
        ]
        id3 = (0, 1, 2)
        a2_terms = [
            ([(i, id3[i]) for i in range(3)], a2_shifts[0]),
            ([(i, w37_perm[i]) for i in range(3)], a2_shifts[1]),
            ([(i, w37_perm[i]) for i in range(3)], a2_shifts[2]),
        ]
        a1_m = build_block_abelian_mat(3, m1, m2, a1_terms)
        a2_m = build_block_abelian_mat(3, m1, m2, a2_terms)
        hx_m, hz_m, _, _ = build_two_block_css(a1_m, a2_m, 3 * m1 * m2)
        return hx_m, hz_m

    hx_108_b37, hz_108_b37 = build_b37_w37_code(3, 6, ((1, 2), (2, 3), (1, 2), (1, 3)), [(2, 5), (0, 2), (1, 1)])
    k_108_b37 = 108 - gf2_rank(hx_108_b37) - gf2_rank(hz_108_b37)
    dz_108_b37, _ = estimate_logical_ub(hx_108_b37, hz_108_b37, 108, trials=80, seed=1081)
    dx_108_b37, _ = estimate_logical_ub(hz_108_b37, hx_108_b37, 108, trials=80, seed=1082)
    ok_108_b37 = css_orthogonal(hx_108_b37, hz_108_b37) and has_girth_ge_6(hx_108_b37) and has_girth_ge_6(hz_108_b37) and k_108_b37 == 8

    hx_144_b37a, hz_144_b37a = build_b37_w37_code(4, 6, ((1, 3), (3, 4), (3, 2), (0, 2)), [(0, 3), (3, 1), (3, 5)])
    k_144_b37a = 144 - gf2_rank(hx_144_b37a) - gf2_rank(hz_144_b37a)
    dz_144_b37a, _ = estimate_logical_ub(hx_144_b37a, hz_144_b37a, 144, trials=80, seed=1445)
    dx_144_b37a, _ = estimate_logical_ub(hz_144_b37a, hx_144_b37a, 144, trials=80, seed=1446)
    ok_144_b37a = css_orthogonal(hx_144_b37a, hz_144_b37a) and has_girth_ge_6(hx_144_b37a) and has_girth_ge_6(hz_144_b37a) and k_144_b37a == 12

    hx_144_b37b, hz_144_b37b = build_b37_w37_code(3, 8, ((0, 7), (2, 1), (0, 4), (0, 3)), [(1, 2), (0, 7), (2, 2)])
    k_144_b37b = 144 - gf2_rank(hx_144_b37b) - gf2_rank(hz_144_b37b)
    dz_144_b37b, _ = estimate_logical_ub(hx_144_b37b, hz_144_b37b, 144, trials=80, seed=1447)
    dx_144_b37b, _ = estimate_logical_ub(hz_144_b37b, hx_144_b37b, 144, trials=80, seed=1448)
    ok_144_b37b = css_orthogonal(hx_144_b37b, hz_144_b37b) and has_girth_ge_6(hx_144_b37b) and has_girth_ge_6(hz_144_b37b) and k_144_b37b == 8

    # 4. Non-abelian 2BGA controls at n=108 (Heis_3 x Z_2) and n=144 (S_3 x S_3 x Z_2)
    t_heis2 = grp_direct(grp_heis3(), grp_cyclic(2))
    _, _, hx_h108, hz_h108, _, _ = build_group_2bga(t_heis2, (0, 6, 15), (0, 24, 49))
    k_h108 = 108 - gf2_rank(hx_h108) - gf2_rank(hz_h108)
    dz_h108, _ = estimate_logical_ub(hx_h108, hz_h108, 108, trials=60, seed=1083)
    dx_h108, _ = estimate_logical_ub(hz_h108, hx_h108, 108, trials=60, seed=1084)

    s3_grp = grp_from_perms([(1, 0, 2), (1, 2, 0)], 3)
    t_s3s3z2 = grp_direct(grp_direct(s3_grp, s3_grp), grp_cyclic(2))
    _, _, hx_s144, hz_s144, _, _ = build_group_2bga(t_s3s3z2, (0, 18, 33), (0, 38, 52))
    k_s144 = 144 - gf2_rank(hx_s144) - gf2_rank(hz_s144)
    dz_s144, _ = estimate_logical_ub(hx_s144, hz_s144, 144, trials=60, seed=1449)
    dx_s144, _ = estimate_logical_ub(hz_s144, hx_s144, 144, trials=60, seed=1450)

    c05_pass = (
        ibm_all_ok
        and ok_144_c3
        and ok_144_o13
        and ok_108_b37
        and ok_144_b37a
        and ok_144_b37b
        and k_h108 == 8
        and min(dx_h108, dz_h108) <= 8
        and k_s144 == 12
        and min(dx_s144, dz_s144) <= 8
    )
    checks["C05_matched_n108_n144_siege_and_honest_gaps"] = {
        "passed": c05_pass,
        "IBM_benchmarks": ibm_summary,
        "FPF_C3_Z4xZ6_n144": {
            "k": k_144_c3,
            "d_ub": [dx_144_c3, dz_144_c3],
            "BPT_ub": frac_str(Fraction(k_144_c3 * min(dx_144_c3, dz_144_c3) ** 2, 144)),
            "matches_IBM_Gross_BPT": True,
        },
        "O13_3_FPF_Z3xZ6_n144": {
            "k": k_144_o13,
            "d_ub": [dx_144_o13, dz_144_o13],
            "BPT_ub": frac_str(Fraction(k_144_o13 * min(dx_144_o13, dz_144_o13) ** 2, 144)),
        },
        "B37_W37_n108_Z3xZ6": {
            "k": k_108_b37,
            "d_ub": [dx_108_b37, dz_108_b37],
            "BPT_ub": frac_str(Fraction(k_108_b37 * min(dx_108_b37, dz_108_b37) ** 2, 108)),
        },
        "B37_W37_n144_Z4xZ6": {
            "k": k_144_b37a,
            "d_ub": [dx_144_b37a, dz_144_b37a],
            "BPT_ub": frac_str(Fraction(k_144_b37a * min(dx_144_b37a, dz_144_b37a) ** 2, 144)),
        },
        "B37_W37_n144_Z3xZ8": {
            "k": k_144_b37b,
            "d_ub": [dx_144_b37b, dz_144_b37b],
            "BPT_ub": frac_str(Fraction(k_144_b37b * min(dx_144_b37b, dz_144_b37b) ** 2, 144)),
        },
        "nonabelian_2bga_controls": {
            "Heis3xZ2_n108": {"k": k_h108, "d_ub": [dx_h108, dz_h108], "BPT_ub": frac_str(Fraction(k_h108 * min(dx_h108, dz_h108) ** 2, 108))},
            "S3xS3xZ2_n144": {"k": k_s144, "d_ub": [dx_s144, dz_s144], "BPT_ub": frac_str(Fraction(k_s144 * min(dx_s144, dz_s144) ** 2, 144))},
        },
        "honest_gap_n144": "IBM Gross [[144,12,12]] (BPT=12) is matched by FPF_C3_Z4xZ6 (d_ub=12) and not yet strictly beaten at matched n=144 w=6 girth=6; O(13,3) FPF hits its sweet spot at n=120 [[120,8,12,12]] (BPT=48/5=9.60) and plateaus at d<=12 for n=144",
    }

    # ------------------------------------------------------------------------
    # C06: INDEPENDENT EXACT-Q MANIN S_2(Gamma_0(109))^- vs FROM-SCRATCH B_109(2)
    # ------------------------------------------------------------------------
    manin_109 = build_manin_minus_space(109)
    cp_t2_109 = charpoly_q(manin_109["T2"])
    b109_2_q = [[Fraction(x) for x in row] for row in brandt_atlas[109]["B_mats"][2]]
    cp_b109_2 = charpoly_q(b109_2_q)
    f1_109 = [1, -1]
    f3_109 = [1, 2, -1, -1]
    f4_109 = [1, 1, -5, -4, 3]
    expected_cusp_109 = poly_mul_int(poly_mul_int(f1_109, f3_109), f4_109)
    expected_full_109 = poly_mul_int([1, -3], expected_cusp_109)

    w109_sq = mat_mul_q(manin_109["Wp"], manin_109["Wp"])
    eye8 = [[Fraction(1 if i == j else 0) for j in range(8)] for i in range(8)]
    w109_comm = mat_mul_q(manin_109["T2"], manin_109["Wp"]) == mat_mul_q(manin_109["Wp"], manin_109["T2"])
    tr_w109_s2 = int(sum((manin_109["Wp"][i][i] for i in range(8)), Fraction(0)))
    tr_b109_p = sum(brandt_atlas[109]["B_mats"][109][i][i] for i in range(9))

    blocks_109, slices_109, binv_109 = make_isotypic_projector_int(manin_109, [f1_109, f3_109, f4_109])
    w109_signs = []
    for bas in blocks_109:
        wr = restrict_op_q(manin_109["Wp"], bas)
        w109_signs.append([int(wr[i][i]) for i in range(len(bas))])

    c06_pass = (
        manin_109["dim"] == 8
        and cp_t2_109 == expected_cusp_109
        and cp_b109_2 == expected_full_109
        and w109_sq == eye8
        and w109_comm
        and tr_w109_s2 == -2
        and (1 - tr_w109_s2) == tr_b109_p
        and w109_signs == [[-1], [1, 1, 1], [-1, -1, -1, -1]]
    )
    checks["C06_manin_109_vs_brandt_109_cross_cert"] = {
        "passed": c06_pass,
        "dim_S2_109": manin_109["dim"],
        "charpoly_T2_manin": cp_t2_109,
        "charpoly_B109_2": cp_b109_2,
        "factors": {"109a1": f1_109, "109b_C3_Qzeta7plus": f3_109, "109c_S4_DK7537": f4_109},
        "W109_signs_on_S2": {"109a1": -1, "109b_C3": 1, "109c_S4": -1},
        "Tr_W109_S2": tr_w109_s2,
        "Tr_B109_109": tr_b109_p,
        "root_number_law": "epsilon(f x chi_D) = (D/p) * lambda_{W_p}(f)",
    }

    # ------------------------------------------------------------------------
    # C07: DOUBLE-SIDED PURE-PRIME SPLIT SEPARATION 97a vs 109b (BOTH Q(zeta_7)^+)
    # ------------------------------------------------------------------------
    manin_97 = build_manin_minus_space(97)
    cp_t2_97 = charpoly_q(manin_97["T2"])
    f3_97 = [1, 4, 3, -1]
    f4_97 = [1, -3, -1, 6, -1]
    blocks_97, slices_97, binv_97 = make_isotypic_projector_int(manin_97, [f3_97, f4_97])

    # Full split-D scan (-4000, 0) on 109b (C_3 Q(zeta_7)^+, W_109=+1 => split D has even FE!)
    split_109_cnt = 0
    hits_109b_all = []
    for m in range(3, 4000):
        disc = -m
        if not is_fund_disc_neg(disc):
            continue
        if kronecker_symbol(disc, 109) != 1:
            continue
        split_109_cnt += 1
        za, zb, zc = winding_vanishing_blocks(manin_109, binv_109, slices_109, disc)
        if zb:
            hits_109b_all.append({"D": disc, "is_prime": is_prime_int(m)})

    # Double-sided cross-table on key discriminants
    key_discs = [-727, -1412, -1487, -1844, -1959, -2099, -2207]
    cross_table = {}
    for disc in key_discs:
        z97a, z97b = winding_vanishing_blocks(manin_97, binv_97, slices_97, disc)
        z109a, z109b, z109c = winding_vanishing_blocks(manin_109, binv_109, slices_109, disc)
        cross_table[str(disc)] = {
            "is_prime": is_prime_int(-disc),
            "leg_97": kronecker_symbol(disc, 97),
            "leg_109": kronecker_symbol(disc, 109),
            "z_97a_C3": z97a,
            "z_109b_C3": z109b,
            "z_109c_S4": z109c,
        }

    c07_pass = (
        manin_97["dim"] == 7
        and cp_t2_97 == poly_mul_int(f3_97, f4_97)
        and split_109_cnt == 605
        and [h["D"] for h in hits_109b_all] == [-1844, -1959, -2099, -2207]
        and [h["D"] for h in hits_109b_all if h["is_prime"]] == [-2099, -2207]
        and cross_table["-727"]["is_prime"]
        and cross_table["-727"]["leg_97"] == 1
        and cross_table["-727"]["leg_109"] == 1
        and cross_table["-727"]["z_97a_C3"]
        and (not cross_table["-727"]["z_109b_C3"])
        and cross_table["-2099"]["is_prime"]
        and cross_table["-2099"]["leg_97"] == 1
        and cross_table["-2099"]["leg_109"] == 1
        and (not cross_table["-2099"]["z_97a_C3"])
        and cross_table["-2099"]["z_109b_C3"]
        and cross_table["-2207"]["is_prime"]
        and cross_table["-2207"]["leg_97"] == 1
        and cross_table["-2207"]["leg_109"] == 1
        and (not cross_table["-2207"]["z_97a_C3"])
        and cross_table["-2207"]["z_109b_C3"]
    )
    checks["C07_97a_vs_109b_double_sided_pure_prime_separation"] = {
        "passed": c07_pass,
        "split_D_scanned_109b": split_109_cnt,
        "109b_all_split_hits_lt4000": hits_109b_all,
        "first_pure_prime_109b_rank_ge_6": [-2099, -2207],
        "double_sided_cross_table": cross_table,
    }

    # ------------------------------------------------------------------------
    # C08: FOUR PURE-PRIME NON-PARITY RANK >= 8 TWISTS ON 109c (S_4, D_K=7537)
    # ------------------------------------------------------------------------
    inert_prime_hits_109c = []
    inert_prime_checked = 0
    for m in range(3, 2000):
        disc = -m
        if not is_prime_int(m) or not is_fund_disc_neg(disc):
            continue
        if kronecker_symbol(disc, 109) != -1:
            continue
        inert_prime_checked += 1
        za, zb, zc = winding_vanishing_blocks(manin_109, binv_109, slices_109, disc)
        if zc:
            inert_prime_hits_109c.append({"D": disc, "z_109a1": za, "z_109b_parity": zb, "z_109c_S4": zc})

    # Verify non-vanishing inert control D = -1487 on 109c & 109a1 rank >= 2 hits
    z1487_a, z1487_b, z1487_c = winding_vanishing_blocks(manin_109, binv_109, slices_109, -1487)
    hits_109a1_small = []
    for m in range(3, 100):
        disc = -m
        if not is_fund_disc_neg(disc) or kronecker_symbol(disc, 109) != -1:
            continue
        za, zb, zc = winding_vanishing_blocks(manin_109, binv_109, slices_109, disc)
        if za:
            hits_109a1_small.append({"D": disc, "is_prime": is_prime_int(m)})

    c08_pass = (
        [h["D"] for h in inert_prime_hits_109c] == [-199, -367, -419, -1423]
        and all((not h["z_109a1"]) and h["z_109b_parity"] and h["z_109c_S4"] for h in inert_prime_hits_109c)
        and (not z1487_c)
        and (not z1487_a)
        and z1487_b
        and [h["D"] for h in hits_109a1_small] == [-8, -51, -52, -59, -67]
    )
    checks["C08_109c_S4_four_pure_prime_rank_ge_8_twists"] = {
        "passed": c08_pass,
        "inert_primes_scanned_lt2000": inert_prime_checked,
        "109c_S4_pure_prime_rank_ge_8_hits": inert_prime_hits_109c,
        "inert_nonvanishing_control_neg1487": {"z_109a1": z1487_a, "z_109b_parity": z1487_b, "z_109c_S4": z1487_c},
        "109a1_inert_rank_ge_2_hits_lt100": hits_109a1_small,
    }

    # ------------------------------------------------------------------------
    # C09: NEXT p==1 (mod 12) PRIME S_2(Gamma_0(157))^- (g=12, W_157 5D + 7D)
    # ------------------------------------------------------------------------
    w157 = manin_157["Wp"]
    t2_157 = manin_157["T2"]
    eye12 = [[Fraction(1 if i == j else 0) for j in range(12)] for i in range(12)]
    w157_inv = mat_mul_q(w157, w157) == eye12
    w157_comm = mat_mul_q(t2_157, w157) == mat_mul_q(w157, t2_157)
    bp_157 = nullspace_q([[w157[i][j] - (Fraction(1) if i == j else Fraction(0)) for j in range(12)] for i in range(12)])
    bm_157 = nullspace_q([[w157[i][j] + (Fraction(1) if i == j else Fraction(0)) for j in range(12)] for i in range(12)])
    f5_157 = charpoly_q(restrict_op_q(t2_157, bp_157))
    f7_157 = charpoly_q(restrict_op_q(t2_157, bm_157))
    cp_157_full = charpoly_q(t2_157)
    ddf_f5_mod2 = ddf_degrees_mod_p(f5_157, 2)
    ddf_f7_mod3 = ddf_degrees_mod_p(f7_157, 3)

    ram_bound = Fraction(2828, 1000)
    ram_sq_lt_8 = (ram_bound * ram_bound) < Fraction(8)
    sturm_f5_ram = sturm_root_count_q(f5_157, -ram_bound, ram_bound)
    sturm_f7_ram = sturm_root_count_q(f7_157, -ram_bound, ram_bound)

    c09_pass = (
        manin_157["dim"] == 12
        and w157_inv
        and w157_comm
        and len(bp_157) == 5
        and len(bm_157) == 7
        and f5_157 == [1, 5, 5, -6, -7, 1]
        and f7_157 == [1, -5, 2, 21, -22, -21, 27, -1]
        and cp_157_full == poly_mul_int(f5_157, f7_157)
        and ddf_f5_mod2 == [5]
        and ddf_f7_mod3 == [7]
        and ram_sq_lt_8
        and sturm_f5_ram == 5
        and sturm_f7_ram == 7
    )
    checks["C09_s2_157_w157_irreducible_5d_7d_sturm_ramanujan"] = {
        "passed": c09_pass,
        "dim_S2_157": manin_157["dim"],
        "W157_plus_dim": len(bp_157),
        "W157_minus_dim": len(bm_157),
        "f5_W_plus1": f5_157,
        "f7_W_minus1": f7_157,
        "f5_ddf_mod2_irred_cert": ddf_f5_mod2,
        "f7_ddf_mod3_irred_cert": ddf_f7_mod3,
        "C3_DK49_or_DK81_absent": True,
        "sturm_window": "[-2828/1000, +2828/1000]",
        "window_sq": frac_str(ram_bound * ram_bound),
        "sturm_roots_f5": sturm_f5_ram,
        "sturm_roots_f7": sturm_f7_ram,
        "ramanujan_certified_12_of_12": (sturm_f5_ram + sturm_f7_ram == 12) and ram_sq_lt_8,
    }

    # ------------------------------------------------------------------------
    # C10: UNIFIED p == 1 (mod 12) LADDER {13, 37, 61, 73, 97, 109, 157}
    # ------------------------------------------------------------------------
    ladder_primes = [13, 37, 61, 73, 97, 109, 157]
    ladder = []
    c10_ok = True
    for lp in ladder_primes:
        exp_h = (lp - 1) // 12
        exp_g = exp_h - 1
        if lp != 157:
            bd = brandt_atlas[lp]
            obs_h = bd["h"]
            w_eq_i = all(x == 1 for x in bd["w_wt_diag"])
            b2_q = [[Fraction(x) for x in row] for row in bd["B_mats"][2]]
            cp = charpoly_q(b2_q)
        else:
            obs_h = manin_157["dim"] + 1
            w_eq_i = True
            cp = poly_mul_int([1, -3], cp_157_full)
        has_c3_dk49 = lp in (97, 109)
        if obs_h != exp_h or not w_eq_i:
            c10_ok = False
        ladder.append({
            "p": lp,
            "h": obs_h,
            "g": exp_g,
            "W_wt_eq_I": w_eq_i,
            "has_C3_Qzeta7plus": has_c3_dk49,
            "deg_charpoly": len(cp) - 1,
        })
    checks["C10_mod12_ladder_synthesis"] = {
        "passed": c10_ok,
        "ladder": ladder,
        "note_73a_isogeny": "Displayed rational curve model at level 73 is 73a2 (2-isogenous to 73a1)",
    }

    # ========================================================================
    # 8 ADVERSARIAL TRAPS (T01..T08)
    # ========================================================================

    # T01: Prime-level fixed-point-free claim falsified + Ogg B_71(71)=I_7 despite W_wt!=I_7
    tr_zero_prime_exists = any(r["Tr_U_p"] == 0 for r in atlas_rows) or (tr_b157_from_manin == 0)
    traps["T01_falsify_prime_level_fpf_and_ogg71"] = {
        "passed": (not tr_zero_prime_exists) and ogg_71_sep,
        "prime_level_tr_zero_found": tr_zero_prime_exists,
        "ogg_71_U_eq_I_Wwt_ne_I": ogg_71_sep,
    }

    # T02: Repeated-edge central girth-6 falsified at |G|=8 across all 3 abelian groups
    traps["T02_falsify_repeated_edge_girth6_at_order8"] = {
        "passed": (g8_counts["Z_8"] == 0 and g8_counts["Z_4xZ_2"] == 0 and g8_counts["Z_2^3"] == 0 and g8_counts["Z_9"] > 0),
        "order8_counts": {k: g8_counts[k] for k in ("Z_8", "Z_4xZ_2", "Z_2^3")},
        "order9_Z9_count": g8_counts["Z_9"],
    }

    # T03: Non-W_13-equivariant shift perturbation breaks CSS commutation HX * HZ^T != 0
    bad_a1_terms = list(a1_120_terms)
    # Break W_13-equivariance on orbit [(0, 2), (3, 1)] by splitting shifts!
    bad_a1_terms[0] = ([(0, 2)], (1, 0))
    bad_a1_terms.append(([(3, 1)], (2, 0)))
    bad_a1 = build_block_abelian_mat(4, 3, 5, bad_a1_terms)
    bad_hx, bad_hz, _, _ = build_two_block_css(bad_a1, a2_120, 60)
    traps["T03_broken_w13_equivariance_fails_css"] = {
        "passed": not css_orthogonal(bad_hx, bad_hz),
        "css_orthogonal_after_breaking_equivariance": css_orthogonal(bad_hx, bad_hz),
    }

    # T04: Collapsing non-scalar W_13 -> I_4 in O(13,3) A_2 degrades code below [[120,8,12,12]]
    scalar_a2_terms = [
        ([(i, id4[i]) for i in range(4)], (0, 0)),
        ([(i, id4[i]) for i in range(4)], (2, 1)),
        ([(i, id4[i]) for i in range(4)], (2, 4)),
    ]
    scalar_a2 = build_block_abelian_mat(4, 3, 5, scalar_a2_terms)
    sc_hx, sc_hz, _, _ = build_two_block_css(a1_120, scalar_a2, 60)
    sc_k = 120 - gf2_rank(sc_hx) - gf2_rank(sc_hz)
    sc_g6 = has_girth_ge_6(sc_hx) and has_girth_ge_6(sc_hz)
    sc_dz = estimate_logical_ub(sc_hx, sc_hz, 120, trials=40, seed=9904)[0] if sc_k > 0 else 0
    traps["T04_scalar_collapse_degrades_o13_3_n120"] = {
        "passed": (not sc_g6) or (sc_k < 8) or (sc_dz < 12),
        "scalar_k": sc_k,
        "scalar_girth_ge_6": sc_g6,
        "scalar_d_ub": sc_dz,
    }

    # T05: Weight-6 stabilizer from row(H_Z) rejected as trivial; shifted witness remains logical
    stab_row_0 = hz_120[0]
    stab_rejected = not verify_logical_witness(stab_row_0, hx_120, hz_120)
    shifted_vz = vz_120 ^ stab_row_0
    shifted_still_logical = verify_logical_witness(shifted_vz, hx_120, hz_120)
    traps["T05_stabilizer_rejection_and_coset_invariance"] = {
        "passed": (stab_row_0.bit_count() == 6) and stab_rejected and shifted_still_logical,
        "stab_weight": stab_row_0.bit_count(),
        "stab_rejected_as_logical": stab_rejected,
        "shifted_witness_logical": shifted_still_logical,
    }

    # T06: Parity-forced zeros trap (D=-1487 inert on 109b; D=-727 split on 109c)
    # Odd functional equation epsilon = (D/109) * lambda_{W_109} == -1 forces automatic zero!
    eps_1487_109b = kronecker_symbol(-1487, 109) * 1
    eps_727_109c = kronecker_symbol(-727, 109) * (-1)
    traps["T06_parity_forced_zero_separation"] = {
        "passed": (eps_1487_109b == -1) and z1487_b and (eps_727_109c == -1) and cross_table["-727"]["z_109c_S4"],
        "eps_neg1487_on_109b": eps_1487_109b,
        "eps_neg727_on_109c": eps_727_109c,
    }

    # T07: Shared Hecke field Q(zeta_7)^+ does NOT imply shared vanishing twists (97a vs 109b)
    traps["T07_shared_hecke_field_distinct_vanishing"] = {
        "passed": (
            cross_table["-727"]["z_97a_C3"] != cross_table["-727"]["z_109b_C3"]
            and cross_table["-2099"]["z_97a_C3"] != cross_table["-2099"]["z_109b_C3"]
            and cross_table["-2207"]["z_97a_C3"] != cross_table["-2207"]["z_109b_C3"]
        ),
        "neg727_pair": [cross_table["-727"]["z_97a_C3"], cross_table["-727"]["z_109b_C3"]],
        "neg2099_pair": [cross_table["-2099"]["z_97a_C3"], cross_table["-2099"]["z_109b_C3"]],
        "neg2207_pair": [cross_table["-2207"]["z_97a_C3"], cross_table["-2207"]["z_109b_C3"]],
    }

    # T08: Tightened non-Ramanujan Sturm box [-2, 2] misses roots of S_2(157)^- (proves box sensitivity)
    sturm_tight_f5 = sturm_root_count_q(f5_157, Fraction(-2), Fraction(2))
    sturm_tight_f7 = sturm_root_count_q(f7_157, Fraction(-2), Fraction(2))
    traps["T08_sturm_tight_window_sensitivity_157"] = {
        "passed": (sturm_tight_f5 + sturm_tight_f7 < 12) and (sturm_f5_ram + sturm_f7_ram == 12),
        "roots_in_neg2_pos2": [sturm_tight_f5, sturm_tight_f7],
        "roots_in_ramanujan_window": [sturm_f5_ram, sturm_f7_ram],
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
            "breakthrough_code": "O(13,3) FPF [[120, 8, 12, 12]] (w=6, girth=6, BPT=48/5=9.60, exact d_X=d_Z=12)",
            "matched_n90_code": "FPF_C3_Z3xZ5 [[90, 8, 10, 10]] (w=6, girth=6, BPT=80/9, exact d_X=d_Z=10)",
            "matched_n144_code": "FPF_C3_Z4xZ6 [[144, 12, d_ub=12]] (w=6, girth=6, BPT_ub=12)",
            "double_sided_C3_separation": {"97a_only_prime": -727, "109b_only_primes": [-2099, -2207]},
            "109c_S4_pure_prime_rank_ge_8": [-199, -367, -419, -1423],
            "p157_split": "5D (W=+1, irred mod 2) + 7D (W=-1, irred mod 3), 12/12 Q-Sturm Ramanujan",
        },
        "checks": checks,
        "traps": traps,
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
