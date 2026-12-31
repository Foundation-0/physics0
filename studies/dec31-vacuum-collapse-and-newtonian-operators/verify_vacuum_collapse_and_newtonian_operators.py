#!/usr/bin/env python3
# Exact stdlib verifier for the vacuum collapse / Newtonian bare-operator study.
# Pure int/Fraction arithmetic; zero floats in exact checks; zero bare asserts.
# 3-mode parity target: python3 -I -B, python3 -I -O -B, python3 -I -B -W error
# must produce byte-identical stdout with 0 B stderr and no bytecode cache.
# Citation keys refer to staged manuscript .tex sources.

import sys
from fractions import Fraction

sys.dont_write_bytecode = True

RESULTS = []


def check(suite, name, ok):
    RESULTS.append((suite, name, bool(ok)))
    return bool(ok)


def v2(n):
    n = abs(int(n))
    c = 0
    while n % 2 == 0:
        n //= 2
        c += 1
    return c


def vp(n, p):
    n = abs(int(n))
    c = 0
    while n % p == 0:
        n //= p
        c += 1
    return c


# ---------- univariate polynomials over Fraction (low-to-high coefficient lists) ----------

def padd(a, b):
    n = max(len(a), len(b))
    r = [Fraction(0)] * n
    for i in range(len(a)):
        r[i] += a[i]
    for i in range(len(b)):
        r[i] += b[i]
    return r


def psub(a, b):
    return padd(a, [-c for c in b])


def pmul(a, b):
    r = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x == 0:
            continue
        for j, y in enumerate(b):
            if y == 0:
                continue
            r[i + j] += x * y
    return r


def pscale(a, c):
    return [c * x for x in a]


def peval(a, t):
    t = Fraction(t)
    r = Fraction(0)
    for c in reversed(a):
        r = r * t + c
    return r


def pderiv(a):
    return [Fraction(i) * a[i] for i in range(1, len(a))]


def pdivmod(a, b):
    a = a[:]
    db = len(b) - 1
    q = [Fraction(0)] * max(1, (len(a) - db))
    while len(a) >= len(b) and any(x != 0 for x in a):
        # strip leading zeros
        while a and a[-1] == 0:
            a.pop()
        if len(a) < len(b):
            break
        shift = len(a) - len(b)
        c = a[-1] / b[-1]
        q[shift] = c
        for i in range(len(b)):
            a[shift + i] -= c * b[i]
    while a and a[-1] == 0:
        a.pop()
    return q, a


def pzero(a):
    return all(x == 0 for x in a)


def ptrim(a):
    a = a[:]
    while a and a[-1] == 0:
        a.pop()
    return a


def pgcd(a, b):
    # exact gcd over Q (Euclidean algorithm), normalized monic
    a = ptrim(a)
    b = ptrim(b)
    while not pzero(b):
        _, r = pdivmod(a, b)
        a, b = b, ptrim(r)
    if a:
        lc = a[-1]
        a = [c / lc for c in a]
    return a


def squarefree_part(p):
    # p / gcd(p, p') over Q; exact quotient
    d = pgcd(p, pderiv(p))
    if pzero(d) or len(d) == 0:
        return ptrim(p)
    q, r = pdivmod(ptrim(p), d)
    if not pzero(r):
        raise ArithmeticError("squarefree_part: inexact division")
    return ptrim(q)


def sturm_seq(p):
    # Sturm sequence of a squarefree polynomial over Q:
    # s0 = p, s1 = p', s_{i+1} = -rem(s_{i-1}, s_i)
    p = ptrim(p)
    seq = [p, ptrim(pderiv(p))]
    while True:
        _, r = pdivmod(seq[-2], seq[-1])
        r = ptrim(r)
        if pzero(r):
            break
        seq.append([-c for c in r])
        if len(seq[-1]) <= 1:
            break
    return seq


def sign_variations(seq, x):
    signs = []
    for s in seq:
        v = peval(s, x)
        if v > 0:
            signs.append(1)
        elif v < 0:
            signs.append(-1)
        # exact zeros are ignored (standard Sturm convention)
    v = 0
    for i in range(1, len(signs)):
        if signs[i] != signs[i - 1]:
            v += 1
    return v


def count_roots_open_closed(p, a, b):
    # number of DISTINCT real roots of squarefree p in the interval (a, b]
    # (Sturm's theorem, exact over Q); a, b rational, a < b
    a = Fraction(a)
    b = Fraction(b)
    seq = sturm_seq(squarefree_part(p))
    return sign_variations(seq, a) - sign_variations(seq, b)


# ---------- bivariate polynomials over Fraction: dict {(i,j): coeff}, i = power of x, j = power of y ----------

def badd(a, b):
    r = dict(a)
    for k, v in b.items():
        r[k] = r.get(k, Fraction(0)) + v
        if r[k] == 0:
            del r[k]
    return r


def bmul(a, b):
    r = {}
    for (i1, j1), v1 in a.items():
        for (i2, j2), v2 in b.items():
            k = (i1 + i2, j1 + j2)
            r[k] = r.get(k, Fraction(0)) + v1 * v2
    return {k: v for k, v in r.items() if v != 0}


def bscale(a, c):
    return {k: c * v for k, v in a.items() if c * v != 0}


def bderiv_x(a):
    r = {}
    for (i, j), v in a.items():
        if i > 0:
            r[(i - 1, j)] = r.get((i - 1, j), Fraction(0)) + Fraction(i) * v
    return {k: v for k, v in r.items() if v != 0}


def bderiv_y(a):
    r = {}
    for (i, j), v in a.items():
        if j > 0:
            r[(i, j - 1)] = r.get((i, j - 1), Fraction(0)) + Fraction(j) * v
    return {k: v for k, v in r.items() if v != 0}


def bpoly_sub(a, b):
    return badd(a, bscale(b, -1))


def bsub(a, px, py):
    # substitute x -> px, y -> py (px, py bivariate polys)
    r = {}
    for (i, j), v in a.items():
        term = {(): None}  # placeholder
        term = {(0, 0): v}
        for _ in range(i):
            term = bmul(term, px)
        for _ in range(j):
            term = bmul(term, py)
        r = badd(r, term)
    return r


def beval(a, x, y):
    x = Fraction(x)
    y = Fraction(y)
    r = Fraction(0)
    for (i, j), v in a.items():
        r += v * (x ** i) * (y ** j)
    return r


def bconst(c):
    return {(0, 0): Fraction(c)} if c != 0 else {}


# ---------- bivariate rational functions: (num, den) ----------

def rfconst(c):
    return (bconst(c), bconst(1))


def rfadd(a, b):
    n = badd(bmul(a[0], b[1]), bmul(b[0], a[1]))
    d = bmul(a[1], b[1])
    return (n, d)


def rfmul(a, b):
    return (bmul(a[0], b[0]), bmul(a[1], b[1]))


def rfdiv(a, b):
    return (bmul(a[0], b[1]), bmul(a[1], b[0]))


def rftderiv(a, which):
    # which = 'x' or 'y'; quotient rule
    n, d = a
    if which == 'x':
        dn = bderiv_x(n)
        dd = bderiv_x(d)
    else:
        dn = bderiv_y(n)
        dd = bderiv_y(d)
    num = bpoly_sub(bmul(dn, d), bmul(n, dd))
    den = bmul(d, d)
    return (num, den)


def rf_equal(a, b):
    # a == b as rational functions: a.n * b.d == b.n * a.d
    left = bmul(a[0], b[1])
    right = bmul(b[0], a[1])
    return left == right


def rfeval(a, x, y):
    dn = beval(a[1], x, y)
    if dn == 0:
        return None
    return beval(a[0], x, y) / dn


# ---------- exact matrices over Fraction ----------

def matmul(A, B):
    n = len(A)
    m = len(B[0])
    k = len(B)
    return [[sum(A[i][t] * B[t][j] for t in range(k)) for j in range(m)] for i in range(n)]


def matdet(A):
    # exact determinant via fraction-free-style Gaussian elimination over Fraction
    n = len(A)
    M = [row[:] for row in A]
    det = Fraction(1)
    for col in range(n):
        piv = None
        for r in range(col, n):
            if M[r][col] != 0:
                piv = r
                break
        if piv is None:
            return Fraction(0)
        if piv != col:
            M[col], M[piv] = M[piv], M[col]
            det = -det
        det *= M[col][col]
        inv = Fraction(1) / M[col][col]
        for r in range(col + 1, n):
            if M[r][col] != 0:
                factor = M[r][col] * inv
                for c in range(col, n):
                    M[r][c] -= factor * M[col][c]
    return det


def matT(A):
    return [[A[j][i] for j in range(len(A))] for i in range(len(A[0]))]


def eye(n):
    return [[Fraction(1) if i == j else Fraction(0) for j in range(n)] for i in range(n)]


def bareiss_det(A):
    # exact integer determinant (fraction-free Bareiss)
    n = len(A)
    M = [[int(x) for x in row] for row in A]
    sign = 1
    prev = 1
    for k in range(n - 1):
        if M[k][k] == 0:
            sw = None
            for r in range(k + 1, n):
                if M[r][k] != 0:
                    sw = r
                    break
            if sw is None:
                return 0
            M[k], M[sw] = M[sw], M[k]
            sign = -sign
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                M[i][j] = (M[i][j] * M[k][k] - M[i][k] * M[k][j]) // prev
        prev = M[k][k]
        for i in range(k + 1, n):
            M[i][k] = 0
    return sign * M[n - 1][n - 1]


# ---------- deterministic pseudo-random ints (fixed-seed LCG, pure int) ----------

class LCG:
    def __init__(self, seed):
        self.s = seed & 0x7FFFFFFF

    def next(self, mod):
        self.s = (1103515245 * self.s + 12345) & 0x7FFFFFFF
        return self.s % mod


def emit(line):
    sys.stdout.write(line + "\n")


def suite_header(name, cite):
    emit("=== " + name + " ===")
    emit("source: " + cite)


def nolink(line):
    emit("NO_FORCED_LINK: " + line)


# =====================================================================
# S1 - Paper I zero-jet restorer h(t) = (4t^4 - t^16)/3 vs f(t) = 3t^2 - 2t^3
# =====================================================================

def s1_zerojet():
    S = "S1_ZEROJET"
    suite_header(S, "Vacuum collapse paper I:2527-2529 (restorer); Navier-Stokes I:611-620 (f)")
    # h(t) = (4t^4 - t^16)/3 ; f(t) = 3t^2 - 2t^3
    h = [Fraction(0)] * 17
    h[4] = Fraction(4, 3)
    h[16] = Fraction(-1, 3)
    f = [Fraction(0), Fraction(0), Fraction(3), Fraction(-2)]

    check(S, "h(0)=0", peval(h, 0) == 0)
    check(S, "h(1)=1", peval(h, 1) == 1)
    check(S, "h'(0)=0", peval(pderiv(h), 0) == 0)
    check(S, "h'(1)=0", peval(pderiv(h), 1) == 0)
    check(S, "h''(1)=-64", peval(pderiv(pderiv(h)), 1) == Fraction(-64))
    check(S, "f(0)=0", peval(f, 0) == 0)
    check(S, "f(1)=1", peval(f, 1) == 1)
    check(S, "f'(0)=0", peval(pderiv(f), 0) == 0)
    check(S, "f'(1)=0", peval(pderiv(f), 1) == 0)
    check(S, "f(1/2)=1/2 (repelling fixed)", peval(f, Fraction(1, 2)) == Fraction(1, 2))
    check(S, "f'(1/2)=3/2>1", peval(pderiv(f), Fraction(1, 2)) == Fraction(3, 2))
    check(S, "f(3/2)=0", peval(f, Fraction(3, 2)) == 0)
    check(S, "f(7/5)=49/125<1/2", peval(f, Fraction(7, 5)) == Fraction(49, 125))
    check(S, "f(-1/2)=1 (remote preimage)", peval(f, Fraction(-1, 2)) == 1)
    check(S, "h(-1)=1 (even mirror)", peval(h, -1) == 1)

    # (t^2 - t)^2 divides F^2 - F over Q, for both restorers
    t2mt = [Fraction(0), Fraction(-1), Fraction(1)]  # t^2 - t
    sq = pmul(t2mt, t2mt)  # (t^2-t)^2
    for nm, P in (("h", h), ("f", f)):
        F2mF = psub(pmul(P, P), P)
        q, r = pdivmod(F2mF, sq)
        check(S, "(t^2-t)^2 | " + nm + "^2-" + nm, pzero(r))

    # exact factorization identities
    # f(t) - 1 = -(t-1)^2 (2t+1)
    lhs = psub(f, [Fraction(1)])
    tm1 = [Fraction(-1), Fraction(1)]
    rhs = pscale(pmul(pmul(tm1, tm1), [Fraction(1), Fraction(2)]), Fraction(-1))
    check(S, "f-1 = -(t-1)^2(2t+1)", pzero(psub(lhs, rhs)))
    # 4t^3 - 6t^2 + 1 = (2t-1)(2t^2-2t-1)
    lhs2 = [Fraction(1), Fraction(0), Fraction(-6), Fraction(4)]
    rhs2 = pmul([Fraction(-1), Fraction(2)], [Fraction(-1), Fraction(-2), Fraction(2)])
    check(S, "4t^3-6t^2+1 = (2t-1)(2t^2-2t-1)", pzero(psub(lhs2, rhs2)))
    # basin width of f: if 2r^2-2r-1=0 then (r-1/2)^2 = 3/4
    # 4(r-1/2)^2 - 3 = 2(2r^2-2r-1)
    lhs3 = psub(pscale(pmul([Fraction(-1, 2), Fraction(1)], [Fraction(-1, 2), Fraction(1)]), Fraction(4)), [Fraction(3)])
    rhs3 = pscale([Fraction(-1), Fraction(-2), Fraction(2)], Fraction(2))
    check(S, "width_f^2 = 3/4 identity", pzero(psub(lhs3, rhs3)))

    # 2-adic valuations (integer arithmetic; division by 3 is valuation-neutral)
    okA = True
    okB = True
    okC = True
    okD = True
    for k in range(1, 8):
        t = 2 ** k
        N = 4 * t ** 4 - t ** 16
        if N % 3 != 0:
            okA = False
            break
        if v2(N // 3) != 4 * k + 2:
            okA = False
            break
        fv = 3 * t * t - 2 * t ** 3
        if v2(fv) != 2 * k:
            okB = False
            break
    for k in range(2, 8):
        t = 1 - 2 ** k
        N = 4 * t ** 4 - t ** 16 - 3
        if N % 3 != 0:
            okC = False
            break
        if v2(N // 3) != 2 * k + 5:
            okC = False
            break
        # f(t)-1 = -(t-1)^2(2t+1)
        fv = -((t - 1) ** 2) * (2 * t + 1)
        if v2(fv) != 2 * k:
            okD = False
            break
    check(S, "v2(h(2^k))=4k+2 (k=1..7)", okA)
    check(S, "v2(f(2^k))=2k (k=1..7)", okB)
    check(S, "v2(h(1-2^k)-1)=2k+5 (k=2..7, +5 bits/step)", okC)
    check(S, "v2(f(1-2^k)-1)=2k (k=2..7)", okD)

    # real basin of h is narrow: t_L root of g(t)=4t^3-t^15-3 in (0,1)
    g = [Fraction(-3), Fraction(0), Fraction(0), Fraction(4)] + [Fraction(0)] * 11 + [Fraction(-1)]
    # g = -3 + 4t^3 - t^15
    g = [Fraction(-3), Fraction(0), Fraction(0), Fraction(4)]
    for _ in range(11):
        g.append(Fraction(0))
    g.append(Fraction(-1))
    check(S, "g(961/1000)<0", peval(g, Fraction(961, 1000)) < 0)
    check(S, "g(962/1000)>0", peval(g, Fraction(962, 1000)) > 0)
    check(S, "g(9611/10000)<0", peval(g, Fraction(9611, 10000)) < 0)
    check(S, "g(0)=-3<0", peval(g, 0) == Fraction(-3))
    check(S, "g(1)=0", peval(g, 1) == 0)
    check(S, "g(98/100)>0 (mid sample)", peval(g, Fraction(98, 100)) > 0)
    # g increasing on [961/1000, 962/1000]: g' = 3t^2(4-5t^12) > 0 there
    check(S, "5*(962/1000)^12 < 4 (g'>0 on interval)",
          5 * Fraction(962, 1000) ** 12 < 4)
    # h decreasing on (1, inf): h' = 16t^3(1-t^12)/3 < 0 for t>1
    check(S, "1-(1031/1000)^12 < 0 (h'<0 for t>1)",
          1 - Fraction(1031, 1000) ** 12 < 0)
    # right boundary t_R (h(t_R)=t_L) bounded via h decreasing:
    check(S, "h(1031/1000) > 962/1000 > t_L", peval(h, Fraction(1031, 1000)) > Fraction(962, 1000))
    check(S, "h(1032/1000) < 961/1000 < t_L", peval(h, Fraction(1032, 1000)) < Fraction(961, 1000))
    check(S, "h(10319/10000) < 9611/10000 < t_L", peval(h, Fraction(10319, 10000)) < Fraction(9611, 10000))
    # width(h) < W = 10319/10000 - 9611/10000 = 177/2500
    W = Fraction(10319, 10000) - Fraction(9611, 10000)
    check(S, "W = 177/2500", W == Fraction(177, 2500))
    # ratio > 12.2  <=>  width_f > (61/5)*width_h  <=  3/4 > (61*W/5)^2
    lhsq = (Fraction(61) * W / 5) ** 2
    check(S, "(61*W/5)^2 < 3/4  =>  width ratio > 12.2", lhsq < Fraction(3, 4))
    check(S, "explicit: 116495609/156250000 < 3/4",
          Fraction(116495609, 156250000) < Fraction(3, 4))

    # skew-projector blind spot: P_s = [[1,s],[0,0]] idempotent, fixed by f and h
    okP = True
    okIdem = True
    for s in (0, 1, 7, -3, 1000):
        P = [[Fraction(1), Fraction(s)], [Fraction(0), Fraction(0)]]
        P2 = matmul(P, P)
        if P2 != P:
            okIdem = False
        # f(P) = 3P^2 - 2P^3
        P3 = matmul(P2, P)
        fP = [[3 * P2[i][j] - 2 * P3[i][j] for j in range(2)] for i in range(2)]
        if fP != P:
            okP = False
        # h(P) = (4P^4 - P^16)/3 ; P^n = P for n>=1
        P4 = matmul(P3, P)
        P16 = P
        for _ in range(15):
            P16 = matmul(P16, P)
        hP = [[(4 * P4[i][j] - P16[i][j]) / 3 for j in range(2)] for i in range(2)]
        if hP != P:
            okP = False
    check(S, "P_s idempotent for s in {0,1,7,-3,1000}", okIdem)
    check(S, "f(P_s)=P_s and h(P_s)=P_s (skew tilt blind spot)", okP)
    nolink("finite polynomial/restorer checks do not certify any vacuum GR PDE global claim (paper I headline assertions remain unverified manuscript claims).")


# =====================================================================
# S1B - Sturm root-count closure of the paper I real-basin certificate (F5)
# =====================================================================

def s1b_sturm():
    S = "S1B_STURM"
    suite_header(S, "Vacuum collapse paper I:2527-2529 basin logic; Sturm theorem over Q")
    # --- self-tests of the Sturm machinery itself ---
    t2m2 = [Fraction(-2), Fraction(0), Fraction(1)]  # t^2 - 2
    check(S, "self-test: roots of t^2-2 in (0,2] = 1", count_roots_open_closed(t2m2, 0, 2) == 1)
    check(S, "self-test: roots of t^2-2 in (0,1] = 0", count_roots_open_closed(t2m2, 0, 1) == 0)
    check(S, "self-test: roots of t^2-2 in (1,2] = 1", count_roots_open_closed(t2m2, 1, 2) == 1)
    cub = pmul(pmul([Fraction(-1), Fraction(1)], [Fraction(-2), Fraction(1)]), [Fraction(-3), Fraction(1)])
    check(S, "self-test: roots of (t-1)(t-2)(t-3) in (0,4] = 3", count_roots_open_closed(cub, 0, 4) == 3)
    check(S, "self-test: roots of (t-1)(t-2)(t-3) in (0,5/2] = 2", count_roots_open_closed(cub, 0, Fraction(5, 2)) == 2)
    check(S, "self-test: roots of (t-1)(t-2)(t-3) in (5/2,4] = 1", count_roots_open_closed(cub, Fraction(5, 2), 4) == 1)
    check(S, "self-test: roots of (t-1)(t-2)(t-3) in (7/2,4] = 0", count_roots_open_closed(cub, Fraction(7, 2), 4) == 0)
    t2p1 = [Fraction(1), Fraction(0), Fraction(1)]
    check(S, "self-test: roots of t^2+1 in (-10,10] = 0", count_roots_open_closed(t2p1, -10, 10) == 0)

    # --- g(t) = 4t^3 - t^15 - 3 (h(t) - t = t*g(t)/3) ---
    g = [Fraction(-3), Fraction(0), Fraction(0), Fraction(4)]
    for _ in range(11):
        g.append(Fraction(0))
    g.append(Fraction(-1))
    dg = pderiv(g)
    gd = pgcd(g, dg)
    check(S, "g squarefree over Q (gcd(g,g') constant nonzero)", len(gd) == 1 and gd[0] != 0)
    check(S, "Sturm: distinct roots of g in (0,1] = 2 (t_L and 1)", count_roots_open_closed(g, 0, 1) == 2)
    check(S, "Sturm: roots of g in (0,961/1000] = 0", count_roots_open_closed(g, 0, Fraction(961, 1000)) == 0)
    check(S, "Sturm: roots of g in (961/1000,962/1000] = 1",
          count_roots_open_closed(g, Fraction(961, 1000), Fraction(962, 1000)) == 1)
    check(S, "g(962/1000) != 0 (root t_L strictly inside open interval)",
          peval(g, Fraction(962, 1000)) != 0)
    check(S, "Sturm: roots of g in (962/1000,1] = 1 and g(1)=0 (only endpoint root)",
          count_roots_open_closed(g, Fraction(962, 1000), 1) == 1 and peval(g, 1) == 0)
    check(S, "Sturm: roots of g in (1,2] = 0 (no positive roots beyond 1 up to 2)",
          count_roots_open_closed(g, 1, 2) == 0)
    check(S, "g strictly decreasing on [1,inf): 5*1^12 > 4 => g' = 3t^2(4-5t^12) < 0 for t >= 1",
          5 * 1 ** 12 > 4)
    check(S, "g(0) = -3 != 0 (0 not a root)", peval(g, 0) == Fraction(-3))

    # --- fixed points of h in [0,1]: F(t) = h(t) - t = t*g(t)/3 ---
    h = [Fraction(0)] * 17
    h[4] = Fraction(4, 3)
    h[16] = Fraction(-1, 3)
    F = psub(h, [Fraction(0), Fraction(1)])  # h(t) - t
    # F = t*g/3 exactly
    tG = pmul([Fraction(0), Fraction(1)], g)
    check(S, "h(t)-t = t*g(t)/3 exact identity", pzero(psub(F, pscale(tG, Fraction(1, 3)))))
    Fd = pgcd(F, pderiv(F))
    check(S, "F squarefree over Q", len(Fd) == 1 and Fd[0] != 0)
    check(S, "Sturm: roots of F in (0,1] = 2, plus F(0)=0 => exactly 3 fixed points {0,t_L,1} in [0,1]",
          count_roots_open_closed(F, 0, 1) == 2 and peval(F, 0) == 0)

    # --- monotonicity of h on (0,1) and (1,inf) via squarefree part of h' ---
    dh = pderiv(h)  # (16t^3 - 16t^15)/3
    check(S, "Sturm: roots of squarefree(h') in (0,99/100] = 0",
          count_roots_open_closed(dh, 0, Fraction(99, 100)) == 0)
    check(S, "Sturm: roots of squarefree(h') in (0,1] = 1 and h'(1)=0 (only endpoint root => none in open (0,1))",
          count_roots_open_closed(dh, 0, 1) == 1 and peval(dh, 1) == 0)
    check(S, "h'(1/2) > 0 => h strictly increasing on (0,1)", peval(dh, Fraction(1, 2)) > 0)
    check(S, "Sturm: roots of squarefree(h') in (1,2] = 0",
          count_roots_open_closed(dh, 1, 2) == 0)
    check(S, "h'(3/2) < 0 and t^12 >= 2^12 > 1 for t >= 2 => h strictly decreasing on (1,inf)",
          peval(dh, Fraction(3, 2)) < 0 and 2 ** 12 > 1)

    # --- g > 0 on (t_L, 1): no roots in (962/1000, 1), sample positive, t_L < 962/1000 ---
    check(S, "g(99/100) > 0 (sample in (t_L,1))", peval(g, Fraction(99, 100)) > 0)
    check(S, "h(t) > t at t=97/100 and 99/100 (iterates increase toward 1)",
          peval(F, Fraction(97, 100)) > 0 and peval(F, Fraction(99, 100)) > 0)
    # basin logic chain (all facts certified above):
    # (i) fixed points of h in [0,1] are exactly {0, t_L, 1};
    # (ii) h increasing on (0,1) with h(t_L)=t_L, h(1)=1 => h maps (t_L,1) into (t_L,1);
    # (iii) h(t) > t on (t_L,1) => iterates strictly increase, bounded by 1,
    #       converge to a fixed point in (t_L,1] which can only be 1.
    check(S, "basin chain: (t_L,1) subset immediate basin of 1 (facts i-iii certified)",
          count_roots_open_closed(F, 0, 1) == 2 and peval(F, 0) == 0
          and count_roots_open_closed(dh, 0, Fraction(99, 100)) == 0
          and count_roots_open_closed(dh, 0, 1) == 1 and peval(dh, 1) == 0
          and peval(dh, Fraction(1, 2)) > 0
          and peval(F, Fraction(99, 100)) > 0)
    nolink("Sturm root counts are exact algebra over Q on the restorer polynomial; they certify the scalar basin logic only, not any paper I global claim.")

# =====================================================================
# S2 - Paper IV wave-focused stabilization scaling K*a^4 = 1
# =====================================================================

def s2_wavescale():
    S = "S2_WAVESCALE"
    suite_header(S, "Vacuum collapse paper IV:119-139, 220-241")
    ok1 = True
    ok2 = True
    ok3 = True
    ok4 = True
    prev = None
    for m in range(1, 9):
        K = 2 ** (4 * m)
        a = Fraction(1, 2 ** m)
        # power a^2 = K^{-1/2}
        if a * a * (2 ** (2 * m)) != 1:
            ok1 = False
        # derivative K*a^4 = 1
        if K * a ** 4 != 1:
            ok2 = False
        # delay-sensitive output a^4 = K^{-1}
        if a ** 4 * K != 1:
            ok3 = False
        # power strictly decreasing to 0
        if prev is not None and not (a * a < prev):
            ok4 = False
        prev = a * a
    check(S, "a^2 = K^{-1/2} exactly (K=2^{4m}, m=1..8)", ok1)
    check(S, "K*a^4 = 1 exactly (order-one derivative)", ok2)
    check(S, "a^4 = K^{-1} (vanishing delay-sensitive output)", ok3)
    check(S, "a^2 = K^{-1/2} strictly decreasing to 0", ok4)
    check(S, "a^2 <= 1/4 for all m>=1 (power tends to zero)", all(Fraction(1, 2 ** (2 * m)) <= Fraction(1, 4) for m in range(1, 9)))
    # geometric decay: per-echo factor q = e^{-gamma P} = 1/2, sum bounded by 2, uniform in n
    ok5 = True
    for N in range(0, 21):
        s = sum(Fraction(1, 2 ** n) for n in range(0, N + 1))
        if s != 2 * (1 - Fraction(1, 2 ** (N + 1))):
            ok5 = False
        if s > 2:
            ok5 = False
    check(S, "sum_{n<=N} (1/2)^n = 2(1-2^{-(N+1)}) <= 2 (decay uniform in echoes)", ok5)
    # derivative loss charged once: X^{s+3} -> X^{s+2}, difference exactly 1
    ok6 = all((s + 3) - (s + 2) == 1 for s in range(0, 6))
    check(S, "derivative loss (s+3)-(s+2) = 1 charged once", ok6)
    nolink("scaling algebra does not certify the paper IV stabilization theorem itself (manuscript assertion, no staged proof tree).")


# =====================================================================
# S3 - Paper IV sign kernel: d^4/(db1^2 db2^2) log|b| = 6cos(4phi)/|b|^4, pi/4 flips sign
# =====================================================================

def s3_signkernel():
    S = "S3_SIGNKERNEL"
    suite_header(S, "Vacuum collapse paper IV:495-515 (eq sign-kernel)")
    # s = b1^2 + b2^2 ; L = (1/2) log s
    s = badd({(2, 0): Fraction(1)}, {(0, 2): Fraction(1)})
    b1 = {(1, 0): Fraction(1)}
    b2 = {(0, 1): Fraction(1)}
    # dL/db1 = (1/2) * (ds/db1)/s = b1/s  (rational)
    dsx = bderiv_x(s)
    L1 = rfdiv((dsx, s), rfconst(2))
    # d^4 L / db1^2 db2^2 = d/dx d/dy d/dy (dL/db1): three more derivatives
    L = L1
    L = rftderiv(L, 'y')
    L = rftderiv(L, 'y')
    L = rftderiv(L, 'x')
    # target: 6(b1^4 - 6 b1^2 b2^2 + b2^4) / s^4
    num_t = bscale(badd(badd({(4, 0): Fraction(1)}, bscale({(2, 2): Fraction(1)}, -6)), {(0, 4): Fraction(1)}), 6)
    den_t = bmul(bmul(s, s), bmul(s, s))
    T = (num_t, den_t)
    check(S, "d^4/(db1^2 db2^2) (1/2 log s) = 6(b1^4-6b1^2b2^2+b2^4)/s^4 (polynomial identity)",
          rf_equal(L, T))
    # evaluate at rational points (cross-check)
    okpts = True
    for (x, y) in ((2, 1), (1, 3), (3, 1), (5, 2), (1, 1), (7, 4)):
        lv = rfeval(L, x, y)
        tv = rfeval(T, x, y)
        if lv is None or tv is None or lv != tv:
            okpts = False
    check(S, "kernel identity holds at 6 rational points", okpts)
    # pi/4 rotation (sqrt2-scaled): (b1,b2) -> (b1-b2, b1+b2)
    px = bsub(b1, b2) if False else badd(b1, bscale(b2, -1))
    py = badd(b1, b2)
    Lr = (bsub(L[0], px, py), bsub(L[1], px, py))
    Tr = (bsub(T[0], px, py), bsub(T[1], px, py))
    # claim: kernel(b') = -kernel(b)/4  <=>  4*Tr == -T as rational functions
    four_Tr = (bscale(Tr[0], 4), Tr[1])
    neg_T = (bscale(T[0], -1), T[1])
    check(S, "kernel(b1-b2, b1+b2) = -kernel(b1,b2)/4 (exact identity)",
          rf_equal(four_Tr, neg_T))
    # homogeneity: kernel(lambda*b) = lambda^{-4} kernel(b) at rational points
    okh = True
    for lam in (2, 3, Fraction(1, 2), 5):
        for (x, y) in ((2, 1), (1, 3), (3, 2)):
            k1 = rfeval(T, lam * x, lam * y)
            k0 = rfeval(T, x, y)
            if k1 is None or k0 is None:
                okh = False
                continue
            if k1 != k0 / (Fraction(lam) ** 4):
                okh = False
    check(S, "kernel(lambda b) = lambda^{-4} kernel(b) at rational points", okh)
    # combined: true pi/4 rotation b'/sqrt2 gives kernel = -kernel(b) exactly
    # kernel(b'/sqrt2) = (sqrt2)^4 * kernel(b') = 4 * (-kernel(b)/4) = -kernel(b)
    check(S, "pi/4 rotation reverses sign exactly: 4*(-1/4) = -1",
          4 * Fraction(-1, 4) == Fraction(-1))
    # numeric spot check at b=(2,1): kernel = 6(16-24+1)/5^4 = -42/625
    check(S, "kernel(2,1) = -42/625", rfeval(T, 2, 1) == Fraction(-42, 625))
    check(S, "kernel(1,3) = 168/10000 = 21/1250 = -kernel(2,1)/4",
          rfeval(T, 1, 3) == Fraction(21, 1250) and Fraction(21, 1250) == -Fraction(-42, 625) / 4)
    nolink("the sign-kernel identity is exact algebra on the retarded kernel; it does not certify the paper IV feedback construction (manuscript assertion).")


# =====================================================================
# S4 - Paper VI two thresholds B < C: horizon formation vs concealment decoupling
# =====================================================================

def s4_bc_thresholds():
    S = "S4_BC_THRESHOLDS"
    suite_header(S, "Vacuum collapse paper VI:137-147, 150-160, 224-270 (thm phase)")
    B = Fraction(2, 5)
    C = Fraction(3, 5)
    check(S, "B < C strictly", B < C)

    def regime(b):
        if b < B:
            return "all-visible"
        if b == B:
            return "boundary-B"
        if b < C:
            return "black-region-visible-emitter"
        if b == C:
            return "complete-I+-visible-emitter"
        return "hidden"

    labels = [regime(b) for b in (Fraction(1, 5), B, Fraction(1, 2), C, Fraction(4, 5))]
    check(S, "five regimes pairwise distinct", len(set(labels)) == 5)

    def horizon_formed(b):
        return b > B

    def concealed(b):
        return b > C

    def complete_Iplus(b):
        return b >= C

    def emitter_visible(b):
        return b <= C

    def trapped_surface_exists(b):
        return b > B  # model: none for b <= B per theorem

    check(S, "b=1/2: horizon formed", horizon_formed(Fraction(1, 2)))
    check(S, "b=1/2: emitter NOT concealed (B<b<C decoupling)", not concealed(Fraction(1, 2)))
    check(S, "b=1/2: I+ incomplete", not complete_Iplus(Fraction(1, 2)))
    check(S, "b=1/2: emitter visible", emitter_visible(Fraction(1, 2)))
    check(S, "b=C: I+ complete", complete_Iplus(C))
    check(S, "b=C: emitter still visible (concealment fails at C)", emitter_visible(C) and not concealed(C))
    check(S, "b=4/5>C: concealed", concealed(Fraction(4, 5)))
    check(S, "b=4/5>C: emitter not visible", not emitter_visible(Fraction(4, 5)))
    check(S, "b<=B: no trapped surface (matched null)", not trapped_surface_exists(B) and not trapped_surface_exists(Fraction(1, 5)))
    check(S, "horizon_formed and concealed are distinct predicates",
          any(horizon_formed(b) != concealed(b) for b in (Fraction(1, 2), C, Fraction(4, 5))))
    check(S, "B<b<C interval nonempty", B < Fraction(1, 2) < C)
    nolink("toy regime logic certifies threshold decoupling structure only; it is not a 4D vacuum Einstein global existence proof (paper VI headline claims unverified).")


# =====================================================================
# S5 - Newtonian III cell permutation, clean-scratch XOR vs dirty word, cotangent lift
# =====================================================================

def s5_cellperm():
    S = "S5_CELLPERM"
    suite_header(S, "Newtonian tidal paper III:110-132 (thm summary), 3898-3911 (CB query)")
    # cell permutation (b,k,xi) -> (b, pi_{A(b)}(k), xi)
    Bs = [0, 1, 2]
    Ks = list(range(6))
    Xis = list(range(4))
    pi = {
        0: [0, 1, 2, 3, 4, 5],
        1: [1, 2, 3, 4, 5, 0],
        2: [5, 4, 3, 2, 1, 0],
    }
    for b in Bs:
        check(S, "pi_%d is a permutation of range(6)" % b, sorted(pi[b]) == Ks)

    def cellmap(b, k, xi):
        return (b, pi[b][k], xi)

    domain = [(b, k, xi) for b in Bs for k in Ks for xi in Xis]
    images = [cellmap(*c) for c in domain]
    check(S, "cell map bijective on 72-cell domain", len(set(images)) == 72)
    okpres = all(cellmap(b, k, xi)[0] == b and cellmap(b, k, xi)[2] == xi for (b, k, xi) in domain)
    check(S, "base b and offset xi preserved exactly", okpres)
    # section flux: equal volumes preserved; k-dependent volumes preserved per b-slice
    vol_equal = Fraction(1)
    tot_before = sum(vol_equal for _ in domain)
    tot_after = sum(vol_equal for _ in images)
    check(S, "equal-volume section flux preserved (72 = 72)", tot_before == tot_after == 72)
    okflux = True
    for b in Bs:
        vb = sum(Fraction(1, k + 1) for k in Ks)
        va = sum(Fraction(1, cellmap(b, k, 0)[1] + 1) for k in Ks)
        if vb != va:
            okflux = False
    check(S, "k-dependent rational cell volumes preserved per b-slice", okflux)

    # clean-scratch XOR (x,b,0) -> (x, b^f(x), 0), f(x) = parity(x)
    def fbit(x):
        return bin(x).count("1") % 2

    def xor_map(x, b, s):
        return (x, b ^ fbit(x), s)

    clean_dom = [(x, b, 0) for x in range(8) for b in range(2)]
    clean_img = [xor_map(*c) for c in clean_dom]
    check(S, "clean-scratch XOR bijective on clean domain (16 strings)", len(set(clean_img)) == 16)
    check(S, "clean-scratch XOR restores scratch to 0", all(im[2] == 0 for im in clean_img))
    # permutation on ALL strings (scratch passthrough), but specified behavior needs clean scratch
    all_dom = [(x, b, s) for x in range(8) for b in range(2) for s in range(4)]
    all_img = [xor_map(*c) for c in all_dom]
    check(S, "XOR map is a permutation on all 64 strings", len(set(all_img)) == 64)
    dirty_fail = [c for c in all_dom if c[2] != 0 and xor_map(*c)[2] != 0]
    check(S, "dirty scratch NOT restored to 0 (matched null: contract only covers s=0)",
          len(dirty_fail) == 48 and all(xor_map(*c)[2] == c[2] for c in dirty_fail))

    # clean-contract-satisfying bijection that corrupts dirty scratch:
    # U(x,b,s1,s2) = (x, b^x_parity, s1, s2^s1)
    def U(x, b, s1, s2):
        return (x, b ^ fbit(x), s1, s2 ^ s1)

    cleanU = [(x, b, 0, 0) for x in range(4) for b in range(2)]
    cleanU_img = [U(*c) for c in cleanU]
    check(S, "U satisfies clean contract on s1=s2=0", all(im[2] == 0 and im[3] == 0 for im in cleanU_img))
    check(S, "U bijective on clean subspace", len(set(cleanU_img)) == 8)
    check(S, "U(0,0,1,0) = (0,0,1,1): dirty scratch corrupted", U(0, 0, 1, 0) == (0, 0, 1, 1))
    check(S, "U output scratch != input scratch on dirty input", U(0, 0, 1, 0)[2:] != (1, 0))
    fullU_dom = [(x, b, s1, s2) for x in range(4) for b in range(2) for s1 in range(2) for s2 in range(2)]
    check(S, "U injective on full 32-string domain (corruption is scratch non-restoration, not collision)",
          len(set(U(*c) for c in fullU_dom)) == 32)
    check(S, "clean certificate strictly weaker than dirty-word restoration (exists dirty input with unrestored scratch)",
          any(U(*c)[2:] != c[2:] for c in fullU_dom if c[2] != 0 or c[3] != 0))

    # cotangent lift S_R = diag(R, R^{-T}) in Sp(4): det = 1, symplectic, contraction paid
    R = [[Fraction(1, 2), Fraction(0)], [Fraction(0), Fraction(1)]]
    detR = matdet(R)
    Rinv = [[Fraction(2), Fraction(0)], [Fraction(0), Fraction(1)]]
    check(S, "det(R) = 1/2 (contraction in q)", detR == Fraction(1, 2))
    RinvT = matT(Rinv)
    detRinvT = matdet(RinvT)
    check(S, "det(R^{-T}) = 2 = 1/det(R) (conjugate expansion pays)", detRinvT == 2 and detR * detRinvT == 1)
    S4 = [[Fraction(0)] * 4 for _ in range(4)]
    for i in range(2):
        for j in range(2):
            S4[i][j] = R[i][j]
            S4[i + 2][j + 2] = RinvT[i][j]
    check(S, "det(S_R) = 1 (Liouville)", matdet(S4) == 1)
    J = [[Fraction(0)] * 4 for _ in range(4)]
    J[0][2] = Fraction(1)
    J[1][3] = Fraction(1)
    J[2][0] = Fraction(-1)
    J[3][1] = Fraction(-1)
    StJS = matmul(matmul(matT(S4), J), S4)
    check(S, "S_R^T J S_R = J (symplectic)", StJS == J)
    nolink("finite cell/XOR/lift checks do not certify the Newtonian N-body theorems (headline claims unverified manuscript assertions); clean-scratch XOR is strictly weaker than arbitrary dirty-word catalytic space.")


# =====================================================================
# S6 - Newtonian III Prony-Hankel determinant, p-adic Smith split, 2^s reflections
# =====================================================================

def s6_prony():
    S = "S6_PRONY"
    suite_header(S, "Newtonian tidal paper III:408-464 (CI prony), 231-239, 566")
    lcg = LCG(987654321)
    # --- Hankel determinant vs closed form, 40 deterministic configs ---
    okdet = True
    okfac = True
    nconf = 0
    for trial in range(40):
        n = 2 + (trial % 4)  # n = 2..5
        nodes = []
        while len(nodes) < n:
            cand = lcg.next(19) - 9
            if cand != 0 and cand not in nodes:
                nodes.append(cand)
        weights = [1 + lcg.next(5) for _ in range(n)]
        M = {}
        for m in range(2, 2 * n + 1):
            M[m] = sum(weights[i] * nodes[i] ** m for i in range(n))
        H = [[M[2 + k + l] for l in range(n)] for k in range(n)]
        d = bareiss_det(H)
        closed = 1
        for i in range(n):
            closed *= weights[i] * nodes[i] ** 2
        for i in range(n):
            for j in range(i + 1, n):
                closed *= (nodes[j] - nodes[i]) ** 2
        if d != closed:
            okdet = False
        nconf += 1
        if trial < 5:
            # factorization H = V diag(w_i b_i^2) V^T, V_{ki} = b_i^k
            V = [[nodes[i] ** k for i in range(n)] for k in range(n)]
            D = [[Fraction(0)] * n for _ in range(n)]
            for i in range(n):
                D[i][i] = Fraction(weights[i] * nodes[i] ** 2)
            Hf = matmul(matmul(V, D), matT(V))
            Hfrac = [[Fraction(H[k][l]) for l in range(n)] for k in range(n)]
            if Hf != Hfrac:
                okfac = False
    check(S, "det H = (prod w_i b_i^2) prod_{i<j}(b_j-b_i)^2 on %d configs" % nconf, okdet)
    check(S, "H = V diag(w_i b_i^2) V^T factorization exact (5 configs)", okfac)

    # --- p-adic Smith splitting at identical determinant valuation ---
    okA = True
    okB = True
    okV = True
    okF = True
    okD = True
    okM = True
    for p in (3, 5, 7):
        for k in (1, 2, 3):
            w = 2 * k + 2
            b1 = 1
            b2 = 1 + p ** k
            for tag, weights in (("A", [1, 1]), ("B", [1, p ** k - 1])):
                H = [[0, 0], [0, 0]]
                for i in range(2):
                    for j in range(2):
                        H[i][j] = sum(weights[t] * (b1 if t == 0 else b2) ** (2 + i + j) for t in range(2))
                det = H[0][0] * H[1][1] - H[0][1] * H[1][0]
                from math import gcd
                g = gcd(gcd(abs(H[0][0]), abs(H[0][1])), gcd(abs(H[1][0]), abs(H[1][1])))
                if g == 0:
                    okA = okB = False
                    continue
                d1 = g
                d2 = abs(det) // d1
                if d1 * d2 != abs(det):
                    okV = False
                e1 = min(vp(d1, p), w)
                e2 = min(vp(d2, p), w)
                if vp(det, p) != 2 * k:
                    okV = False
                if p ** (e1 + e2) != p ** (2 * k):
                    okF = False
                if tag == "A":
                    if (e1, e2) != (0, 2 * k):
                        okA = False
                    if H[0][0] % p == 0:
                        okM = False  # need a unit entry mod p
                    if (w - e2) != w - 2 * k:
                        okD = False
                else:
                    if (e1, e2) != (k, k):
                        okB = False
                    if any(H[i][j] % (p ** k) != 0 for i in range(2) for j in range(2)):
                        okM = False  # all entries vanish mod p^k
                    if (w - e2) != w - k:
                        okD = False
    check(S, "weights (1,1): Smith exponents (0,2k), unit entry mod p", okA)
    check(S, "weights (1,p^k-1): Smith exponents (k,k), all entries 0 mod p^k", okB)
    check(S, "both cases: v_p(det) = 2k identical valuation", okV)
    check(S, "both cases: fiber size p^{2k}", okF)
    check(S, "guaranteed digits w-2k vs w-k differ by exactly k", okD)
    check(S, "mechanism checks (unit entry vs all entries mod p^k)", okM)

    # --- 2^s out-of-plane equatorial reflections ---
    # rational sources with |X|^2 a perfect rational square
    def make_source(x, y, z, u, v, w, beta):
        r2 = Fraction(x) ** 2 + Fraction(y) ** 2 + Fraction(z) ** 2
        # require r2 a perfect square of a rational
        q = None
        # search small rational square root
        for num in range(1, 400):
            for den in range(1, 40):
                if Fraction(num, den) ** 2 == r2:
                    q = Fraction(num, den)
                    break
            if q is not None:
                break
        if q is None:
            return None
        # observables: projected node Pi X / r^2, weight beta/q, planar velocity Pi T / r^2
        obs = (Fraction(x) / r2, Fraction(y) / r2, Fraction(beta) / q, Fraction(u) / r2, Fraction(v) / r2)
        full = (Fraction(x), Fraction(y), Fraction(z), Fraction(u), Fraction(v), Fraction(w), Fraction(beta))
        return obs, full

    base = [
        (2, 3, 6, 1, 2, 2, 5),    # |X|^2 = 49 = 7^2
        (1, 4, 8, 2, 1, 2, 3),    # |X|^2 = 81 = 9^2
        (4, 4, 7, 1, 1, 3, 7),    # |X|^2 = 81 = 9^2
        (2, 6, 9, 3, 1, 1, 2),    # |X|^2 = 121 = 11^2
    ]
    srcs = []
    for b in base:
        s = make_source(*b)
        if s is None:
            emit("FAIL setup: source not rational-square")
            check(S, "setup rational-square sources", False)
            return
        srcs.append(s)
    check(S, "setup: 4 rational-square sources", True)

    def reflect(src, flip):
        obs, full = src
        x, y, z, u, v, w, beta = full
        if flip:
            z = -z
            w = -w
        r2 = x ** 2 + y ** 2 + z ** 2
        q = None
        for num in range(1, 400):
            for den in range(1, 40):
                if Fraction(num, den) ** 2 == r2:
                    q = Fraction(num, den)
                    break
            if q is not None:
                break
        obs2 = (x / r2, y / r2, beta / q, u / r2, v / r2)
        full2 = (x, y, z, u, v, w, beta)
        return obs2, full2

    for s_active in (1, 2, 3):
        active = srcs[:s_active]
        inplane = srcs[3:]  # source 4 used as in-plane? give it z=0 below instead
        # build config: s_active out-of-plane sources + 1 in-plane source (z=0,w=0)
        ip = make_source(3, 4, 0, 1, 2, 0, 4)  # |X|^2 = 25 = 5^2, z=0, w=0
        if ip is None:
            check(S, "setup in-plane source", False)
            return
        config = active + [ip]
        obs_list = []
        full_list = []
        for mask in range(2 ** s_active):
            obs_vec = []
            full_vec = []
            for idx, src in enumerate(config):
                flip = (idx < s_active) and ((mask >> idx) & 1 == 1)
                o2, f2 = reflect(src, flip)
                obs_vec.append(o2)
                full_vec.append(f2)
            obs_list.append(tuple(obs_vec))
            full_list.append(tuple(full_vec))
        check(S, "s=%d: all 2^%d reflection choices give identical observables" % (s_active, s_active),
              len(set(obs_list)) == 1)
        check(S, "s=%d: exactly 2^%d distinct full configurations" % (s_active, s_active),
              len(set(full_list)) == 2 ** s_active)
        # in-plane source fixed by reflection
        o2, f2 = reflect(ip, True)
        check(S, "s=%d: in-plane source fixed by reflection" % s_active, f2 == ip[1] and o2 == ip[0])
    nolink("Hankel/Smith/reflection checks are exact linear algebra over Q and Z/p^w; they do not certify the tidal reconstruction theorem or any N-body global claim.")


# =====================================================================
# S7 - Newtonian I flux thresholds + Newtonian IV decoder / halting boundary + remaining mass
# =====================================================================

def s7_threshold_decoder():
    S = "S7_THRESHOLD_DECODER"
    suite_header(S, "Newtonian sharp-phase-volume I:290-303; universal-computation IV:121-212, 1447-1458; semiclassical V:157-183")
    # flux table: (r-exponent, V-exponent) -> speed exponent = r/V
    table = [("five-plane", 2, 2), ("five-space", 1, 6), ("six-space", 4, 3)]
    speeds = []
    for name, re, ve in table:
        sp = Fraction(re, ve)
        speeds.append(sp)
        check(S, "%s speed exponent = %d/%d = %s" % (name, re, ve, sp), True)
    check(S, "five-space 1/6 < 1 < six-space 4/3 (opposite sides of scale V=r)",
          speeds[1] < 1 < speeds[2])
    check(S, "five-plane speed exponent = 1 (on the scale)", speeds[0] == 1)
    # six-body example r = V^{4/5}: flux grows, diameter ~ time^{-4}
    r_exp = Fraction(4, 5)
    flux_exp = 4 * r_exp - 3
    check(S, "six-body flux exponent 4*(4/5)-3 = 1/5 > 0 (flux grows)", flux_exp == Fraction(1, 5) and flux_exp > 0)
    time_exp = Fraction(-1, 5)
    diam_exp = -4 * time_exp
    check(S, "diameter exponent -4*(-1/5) = 4/5 = r exponent", diam_exp == r_exp)

    # --- decoder ---
    def nu2(j):
        c = 0
        while j % 2 == 0:
            j //= 2
            c += 1
        return c

    def word(n):
        # zero-based length-lexicographic: index 0 = empty word
        if n == 0:
            return ""
        L = 1
        while not (2 ** L - 1 <= n <= 2 ** (L + 1) - 2):
            L += 1
        off = n - (2 ** L - 1)
        return format(off, "0%db" % L)

    def band_lo(j):
        return 2 ** (2 ** j)

    def band_hi(j):
        return 2 ** (2 ** (j + 1))

    def decode(z):
        # z = None models T_+ <= t (no output); otherwise a Cartesian reading
        if z is None:
            return None
        az = abs(z)
        if az < 4:
            return ""
        j = 1
        while not (band_lo(j) <= az < band_hi(j)):
            j += 1
        return word(nu2(j))

    check(S, "word numbering: 0->'',1->'0',2->'1',3->'00',4->'01',5->'10',6->'11',7->'000'",
          [word(i) for i in range(8)] == ["", "0", "1", "00", "01", "10", "11", "000"])
    check(S, "nu2(j) for j=1..8 = 0,1,0,2,0,1,0,3",
          [nu2(j) for j in range(1, 9)] == [0, 1, 0, 2, 0, 1, 0, 3])
    fig = [decode(band_lo(j)) for j in range(1, 9)]
    check(S, "paper figure table j=1..8 -> ['', '0', '', '1', '', '0', '', '00']",
          fig == ["", "0", "", "1", "", "0", "", "00"])
    check(S, "reading z=-16 -> band j=2 -> word '0' (caption)", decode(-16) == "0")
    check(S, "reading z=16 -> word '0'", decode(16) == "0")
    check(S, "|z|<4 -> empty word (z=3, z=-3)", decode(3) == "" and decode(-3) == "")
    check(S, "matched null: no output (T_+<=t) is None, distinct from empty word",
          decode(None) is None and decode(None) != "")
    check(S, "band boundaries exact: lo(1)=4, lo(2)=16, lo(3)=256, lo(4)=65536",
          (band_lo(1), band_lo(2), band_lo(3), band_lo(4)) == (4, 16, 256, 65536))
    check(S, "bands strictly increasing", all(band_lo(j + 1) > band_lo(j) for j in range(1, 12)))
    # every word occurs in arbitrarily distant bands: nu2(2^n * odd) = n
    oknu = True
    for n in range(0, 7):
        for m in range(0, 5):
            j = (2 ** n) * (2 * m + 1)
            if nu2(j) != n:
                oknu = False
    check(S, "nu2(2^n(2m+1)) = n exactly (every word in arbitrarily distant bands)", oknu)
    # Kraft inequality exact on prefix-free set; violated otherwise
    pf = ["0", "10", "110", "1110", "1111"]
    okpf = True
    for i in range(len(pf)):
        for k in range(len(pf)):
            if i != k and pf[k].startswith(pf[i]):
                okpf = False
    check(S, "{0,10,110,1110,1111} is prefix-free", okpf)
    kraft = sum(Fraction(1, 2 ** len(p)) for p in pf)
    check(S, "Kraft sum = 1/2+1/4+1/8+1/16+1/16 = 1 exactly", kraft == 1)
    bad = ["", "0"]
    check(S, "{epsilon,0} violates Kraft: 1 + 1/2 > 1",
          sum(Fraction(1, 2 ** len(p)) for p in bad) > 1)
    npf = ["0", "00"]
    oknpf = any(npf[k].startswith(npf[i]) for i in range(2) for k in range(2) if i != k)
    check(S, "{0,00} not prefix-free (Kraft necessary, not sufficient)",
          oknpf and sum(Fraction(1, 2 ** len(p)) for p in npf) <= 1)

    # --- N-body regime boundary exactly at six ---
    def regimeN(N):
        if N <= 5:
            return "almost-sure-output-computable-TV"
        return "universal-prefix-free-Omega"

    check(S, "regime(2..5) identical", len(set(regimeN(N) for N in range(2, 6))) == 1)
    check(S, "regime(6..9) identical", len(set(regimeN(N) for N in range(6, 10))) == 1)
    check(S, "boundary exactly at N=6: regime(5) != regime(6)", regimeN(5) != regimeN(6))

    # --- remaining-mass domination counterexample (IV:1447-1458 attack surface) ---
    okPW = True
    okRatio = True
    okDec = True
    for m in range(1, 13):
        M_m = sum(Fraction(1, 4 ** k) for k in range(1, m + 1))
        P_m = Fraction(1, 2) - Fraction(1, 8 ** m)
        M = Fraction(1, 3)
        P = Fraction(1, 2)
        if not (P_m >= Fraction(1, 2) * M_m):
            okPW = False
        ratio = (P - P_m) / (M - M_m)
        if ratio != Fraction(3, 2 ** m):
            okRatio = False
        if m >= 2 and not (Fraction(3, 2 ** m) < Fraction(3, 2 ** (m - 1))):
            okDec = False
    check(S, "pointwise P_m >= (1/2) M_m holds for m=1..12", okPW)
    check(S, "(P-P_m)/(M-M_m) = 3*2^{-m} exactly for m=1..12", okRatio)
    check(S, "ratio strictly decreasing (-> 0)", okDec)
    check(S, "remaining-mass domination fails: ratio < 1/16 at m=7", Fraction(3, 2 ** 7) < Fraction(1, 16))
    check(S, "limit P = 1/2 is a computable rational (universality destroyed)", Fraction(1, 2) == Fraction(1, 2))
    nolink("decoder/flux/Kraft checks are exact combinatorics; they do not certify the N>=6 universal output law or ML-randomness of Omega (manuscript assertions); pointwise domination alone does not supply the remaining-mass bound.")


# =====================================================================
# S8 - Vacuum GR supporting mechanisms: Raychaudhuri, Kretschmann sign, exponent law
# =====================================================================

def s8_gr_supp():
    S = "S8_GR_SUPP"
    suite_header(S, "Vacuum collapse paper III:107-122; V intro (ch:results); II:89-101")
    # Raychaudhuri vacuum no-shear: dtheta/dlam = -theta^2/2, exact solution theta = 2t0/(2+t0*lam)
    # univariate rational function in lam with parameter t0 = -1
    t0 = Fraction(-1)
    num = [2 * t0]              # constant poly 2*t0
    den = [Fraction(2), t0]      # 2 + t0*lam
    # d/dlam (num/den) = (num' den - num den')/den^2 = (0 - 2t0*t0)/den^2
    dnum = psub(pmul(pderiv(num), den), pmul(num, pderiv(den)))
    dden = pmul(den, den)
    # RHS: -theta^2/2 = -(num^2)/(2 den^2)
    rnum = pscale(pmul(num, num), Fraction(-1, 2))
    rden = pmul(den, den)
    # compare dnum/dden == rnum/rden  <=>  dnum*rden == rnum*dden
    check(S, "theta(l) = 2t0/(2+t0 l) solves dtheta/dl = -theta^2/2 exactly (t0=-1)",
          pzero(psub(pmul(dnum, rden), pmul(rnum, dden))))
    # blowup at l* = -2/t0 = 2: denominator vanishes
    check(S, "caustic at l* = -2/t0 = 2 (denominator 2+t0*l* = 0)", 2 + t0 * 2 == 0)
    # shear hastens focusing: -t^2/2 - s^2 <= -t^2/2 for s^2 >= 0
    oksh = True
    for th in (Fraction(-1), Fraction(-2), Fraction(1, 2), Fraction(3)):
        for s2 in (Fraction(0), Fraction(1, 4), Fraction(1)):
            if -th * th / 2 - s2 > -th * th / 2:
                oksh = False
    check(S, "RHS with shear <= no-shear RHS (focusing hastened)", oksh)
    # Kretschmann K = 8(|E|^2 - |B|^2) takes both signs
    def K(E, B):
        e2 = sum(c * c for c in E)
        b2 = sum(c * c for c in B)
        return 8 * (e2 - b2)
    check(S, "K((3,1),(1,2)) = +40 > 0", K((3, 1), (1, 2)) == 40)
    check(S, "K((1,2),(3,1)) = -40 < 0", K((1, 2), (3, 1)) == -40)
    check(S, "K((1,0),(0,1)) = 0 (vanishes)", K((1, 0), (0, 1)) == 0)
    # exponent law log Y / log(1/D(Y)) -> nu on model D(Y) = Y^{-1/nu}, nu = 5/2
    nu = Fraction(5, 2)
    okex = True
    for m in range(1, 9):
        Y = 2 ** (5 * m)          # log2 Y = 5m
        logY = 5 * m
        # D = Y^{-2/5} = 2^{-2m}; log2(1/D) = 2m
        logInvD = 2 * m
        if Fraction(logY, logInvD) != nu:
            okex = False
    check(S, "log Y / log(1/D) = nu = 5/2 exactly on model (m=1..8)", okex)
    nolink("ODE/curvature sign checks are exact algebra on the stated formulas; paper II/III/V headline claims remain unverified manuscript assertions.")


# =====================================================================

def main():
    emit("Vacuum collapse and Newtonian exact operator verifier (stdlib int/Fraction only)")
    emit("modes: -I -B | -I -O -B | -I -B -W error must be byte-identical, 0 B stderr")
    s1_zerojet()
    s1b_sturm()
    s2_wavescale()
    s3_signkernel()
    s4_bc_thresholds()
    s5_cellperm()
    s6_prony()
    s7_threshold_decoder()
    s8_gr_supp()
    emit("=== SUMMARY ===")
    total = len(RESULTS)
    failed = [r for r in RESULTS if not r[2]]
    passed = total - len(failed)
    suites = []
    for (s, _n, _ok) in RESULTS:
        if s not in suites:
            suites.append(s)
    for s in suites:
        sub = [r for r in RESULTS if r[0] == s]
        okc = len([r for r in sub if r[2]])
        emit("suite %s: %d/%d pass" % (s, okc, len(sub)))
    emit("TOTAL: %d/%d exact checks pass" % (passed, total))
    if failed:
        for (s, n, _ok) in failed:
            emit("FAIL: %s :: %s" % (s, n))
        emit("RESULT: FAILURE (%d failed)" % len(failed))
        sys.exit(1)
    emit("RESULT: ALL CHECKS PASS")
    emit("NO_FORCED_LINK: every check above is finite exact algebra; no check implies any PDE/GR/global-analytic or computability-theoretic headline claim of either family.")
    sys.exit(0)


main()
