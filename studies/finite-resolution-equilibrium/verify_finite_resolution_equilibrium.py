#!/usr/bin/env python3
"""Exact checks for finite-resolution entropy, memory identities and equilibrium obstructions.

SymPy and exact rational arithmetic; no floating point and no bare assert
statements. Run: python -I -B verify_finite_resolution_equilibrium.py
Output is deterministic. A failed check raises in every interpreter mode.
"""
import hashlib
import sys
from fractions import Fraction as F
from itertools import product

import sympy as sp

LINES = []


def ok(name, cond):
    if cond is not True and cond is not sp.true:
        raise SystemExit("FAIL " + name)
    LINES.append("PASS " + name)


def zero(name, expr):
    e = sp.simplify(sp.expand(expr))
    if e != 0:
        raise SystemExit("FAIL %s: residual %s" % (name, e))
    LINES.append("PASS " + name)


def nonzero(name, expr):
    ok("control: " + name, bool(sp.simplify(sp.expand(expr)) != 0))


# ---------------------------------------------------------------- 6. entropy of finite resolution
def lcg(seed):
    s = seed
    while True:
        s = (s * 1103515245 + 12345) % 2147483648
        yield s >> 8


def perm(n, g):
    p = list(range(n))
    for i in range(n - 1, 0, -1):
        j = next(g) % (i + 1)
        p[i], p[j] = p[j], p[i]
    return p


def addlog(acc, coef, q):
    """acc += coef*ln(q) in the free Q-vector space on ln(primes); exact because these are independent."""
    for num, sg in ((q.numerator, 1), (q.denominator, -1)):
        for pr, k in sp.factorint(num).items():
            acc[pr] = acc.get(pr, F(0)) + sg * k * coef


def clean(acc):
    return {k: v for k, v in acc.items() if v}


def entropy(mu):
    acc = {}
    for p in mu:
        if p:
            addlog(acc, -p, p)
    return acc


def kl(mu, nu):
    acc = {}
    for p, q in zip(mu, nu):
        if p:
            addlog(acc, p, p / q)
    return acc


def sub(a, b):
    c = dict(a)
    for k, v in b.items():
        c[k] = c.get(k, F(0)) - v
    return clean(c)


def ln_low_high(p, terms=30):
    """Rational enclosure of ln p, integer p>=2, from ln p = m ln2 + 2 artanh z."""
    def art(z):
        s = sum((z**(2 * k + 1) / (2 * k + 1) for k in range(terms)), F(0))
        return 2 * s, 2 * (s + z**(2 * terms + 1) / ((2 * terms + 1) * (1 - z * z)))
    l2 = art(F(1, 3))
    m = p.bit_length() - 1
    y = F(p, 2**m)
    lo, hi = art((y - 1) / (y + 1)) if y != 1 else (F(0), F(0))
    return m * l2[0] + lo, m * l2[1] + hi


def bounds(acc):
    lo = hi = F(0)
    for p, c in acc.items():
        a, b = ln_low_high(p)
        lo += c * (a if c > 0 else b)
        hi += c * (b if c > 0 else a)
    return lo, hi


def coarse(mu, blocks):
    out = [F(0)] * len(mu)
    for b in blocks:
        s = sum((mu[i] for i in b), F(0)) / len(b)
        for i in b:
            out[i] = s
    return out


def push(mu, p):
    out = [F(0)] * len(mu)
    for i, v in enumerate(mu):
        out[p[i]] = v
    return out


def rand_case(g):
    n = 4 + next(g) % 5
    lab = [next(g) % 3 for _ in range(n)]
    blocks = [b for b in ([i for i in range(n) if lab[i] == c] for c in range(3)) if b]
    w = [next(g) % 5 for _ in range(n)]
    if sum(w) == 0:
        w[0] = 1
    return n, blocks, [F(v, sum(w)) for v in w], perm(n, g)


def sec_entropy():
    g = lcg(421)
    cnt = {"eq": 0, "strict": 0}
    for _ in range(300):
        n, bl, mu, ph = rand_case(g)
        nu = push(mu, ph)
        if clean(sub(entropy(nu), entropy(mu))):
            raise SystemExit("FAIL invariance")
        c = coarse(nu, bl)
        D = kl(nu, c)
        if sub(sub(entropy(c), entropy(nu)), D):
            raise SystemExit("FAIL KL identity")
        lo, hi = bounds(clean(D))
        if (nu == c) != (not clean(D)) or (nu != c and lo <= 0):
            raise SystemExit("FAIL sign / equality case")
        cnt["eq" if nu == c else "strict"] += 1
        # quadratic twin
        if sum(v * v for v in nu) - sum(v * v for v in c) != sum((v - w)**2 for v, w in zip(nu, c)):
            raise SystemExit("FAIL Pythagoras")
        # resolution chain rule: coarser partition = everything in one block
        one = coarse(nu, [list(range(n))])
        if sub(sub(kl(nu, one), D), kl(c, one)):
            raise SystemExit("FAIL chain rule")
        # P11 defect: R nu = pi Phi nu - Phi_macro pi nu = pi Phi (nu - Pi nu)
        dl = [v - w for v, w in zip(nu, c)]
        ph2 = perm(n, g)
        im = push(dl, ph2)
        R1 = sum(abs(sum((im[i] for i in b), F(0))) for b in bl)
        l1 = sum(abs(v) for v in dl)
        if R1 > l1 or l1 * l1 > 2 * lo and nu != c:
            raise SystemExit("FAIL defect <= l1 <= sqrt(2 KL)")
    ok("ent: H(Phi mu)=H(mu), 300 random exact cases", True)
    ok("ent: H(Pi mu)-H(mu) = KL(mu||Pi mu) as exact combinations of ln(prime), 300 cases", True)
    ok("ent: KL>0 iff mu != Pi mu (%d equal, %d strict)" % (cnt["eq"], cnt["strict"]), cnt["eq"] > 0 and cnt["strict"] > 0)
    ok("ent: quadratic twin |mu|^2-|Pi mu|^2 = |mu-Pi mu|^2, 300 cases", True)
    ok("ent: resolution chain rule KL(mu||P2)=KL(mu||P1)+KL(P1 mu||P2), 300 cases", True)
    ok("ent: P11 defect |R mu|_1 <= |mu-Pi mu|_1 <= sqrt(2 KL), 300 cases", True)
    # quotient entropy goes the other way
    mu = [F(1, 4)] * 4
    ok("ent: control: entropy of the QUOTIENT law can only fall (ln 4 -> ln 2)",
       sub(entropy(mu), entropy([F(1, 2), F(1, 2)])) == {2: F(1)})


def sec_arrow():
    # cat map on (Z/15)^2, cells 3x3 centred so that the quarter turn permutes them
    N = 15
    A = lambda x, y: ((2 * x + y) % N, (x + y) % N)
    Ai = lambda x, y: ((x - y) % N, (2 * y - x) % N)
    J = lambda x, y: (y, -x % N)
    ok("arrow: J A J^-1 = A^-1 on all 225 points", all(J(*A(*J(*J(*J(x, y))))) == Ai(x, y) for x in range(N) for y in range(N)))
    cell = lambda x, y: (((x + 1) % N) // 3, ((y + 1) % N) // 3)

    def series(step, T):
        pts = [(x, y) for x in range(N) for y in range(N) if cell(x, y) == (0, 0)]
        out = []
        for _ in range(T + 1):
            c = {}
            for q in pts:
                c[cell(*q)] = c.get(cell(*q), 0) + 1
            out.append(1 - sum(F(v * v, 81 * 9) for v in c.values()))   # 1 - |Pi mu_t|^2
            pts = [step(*q) for q in pts]
        return out
    f, b = series(A, 24), series(Ai, 24)
    ok("arrow: resolved entropy is identical forwards and backwards, t=0..24", f == b)
    ok("arrow: it never drops below its value at the resolved start", min(f) == f[0] and max(f) > f[0])
    per = next(k for k in range(1, 25) if f[k] == f[0])
    ok("arrow: it returns to the start value at t=%d, so it is not monotone" % per, per < 25 and max(f[:per]) > f[0])
    ok("arrow: values 1-|Pi mu|^2 at t=0..3 are " + " ".join(str(v) for v in f[:4]), True)
    # exact memory (Nakajima-Mori-Zwanzig) identity and re-averaged dynamics
    g = lcg(7)
    for _ in range(40):
        n, bl, mu, ph = rand_case(g)
        U = sp.zeros(n)
        for i in range(n):
            U[ph[i], i] = 1
        P = sp.zeros(n)
        for bb in bl:
            for i in bb:
                for j in bb:
                    P[i, j] = sp.Rational(1, len(bb))
        Q = sp.eye(n) - P
        T = 4
        Kq = [P * U * (Q * U)**s for s in range(T + 1)]
        for t_ in range(T):
            lhs = P * U**(t_ + 1)
            rhs = sum((Kq[s] * P * U**(t_ - s) for s in range(t_ + 1)), sp.zeros(n)) + Kq[t_] * Q
            if lhs != rhs:
                raise SystemExit("FAIL memory identity")
        # monotone when averaging is repeated: H_{t+1}-H_t = KL(Phi mu || Pi Phi mu)
        m0 = coarse(mu, bl)
        m1 = push(m0, ph)
        m2 = coarse(m1, bl)
        if sub(sub(entropy(m2), entropy(m0)), kl(m1, m2)):
            raise SystemExit("FAIL repeated averaging")
        back = [ph.index(i) for i in range(n)]
        b1 = push(m0, back)
        b2 = coarse(b1, bl)
        if sub(sub(entropy(b2), entropy(m0)), kl(b1, b2)):
            raise SystemExit("FAIL repeated averaging, reversed map")
    ok("arrow: exact memory identity P U^(t+1) = sum K_s P U^(t-s) + P U (Q U)^t Q, 40 cases, t<=3", True)
    ok("arrow: with re-averaging each step the gain is KL(Phi mu||Pi Phi mu), for Phi AND for Phi^-1", True)


def sec_current():
    # deterministic, uniform-measure-preserving permutation on 9 states whose 3-block image is V17's driven ring
    ph = lambda b, k: ((b + 1) % 3, k) if k < 2 else ((b - 1) % 3, 2)
    st = [(b, k) for b in range(3) for k in range(3)]
    ok("cur: the 9-state map is a permutation", sorted(ph(*s) for s in st) == st)
    flow = [[F(sum(1 for s in st if s[0] == i and ph(*s)[0] == j), 9) for j in range(3)] for i in range(3)]
    ok("cur: block flows are 2/9 forwards, 1/9 backwards", all(flow[i][(i + 1) % 3] == F(2, 9) and flow[i][(i - 1) % 3] == F(1, 9) for i in range(3)))
    J = [flow[i][(i + 1) % 3] - flow[(i + 1) % 3][i] for i in range(3)]
    ok("cur: uniform fine measure, yet block current J = 1/9 on each edge", J == [F(1, 9)] * 3)
    S = sum(2 * j * j / F(3, 9) for j in J)
    ok("cur: V17 dissipation 2J^2/A summed = 2/9 = (1/3)*(2/3)", S == F(2, 9))
    ent = {}
    for j in J:
        addlog(ent, j, F(2))
    lo, _ = bounds(ent)
    ok("cur: Schnakenberg production (ln 2)/3 is strictly larger than 2/9", ent == {2: F(1, 3)} and lo > S)
    # a block-preserving time reversal forces J=0: check on all permutations of 4 states commuting pattern
    cnt = 0
    from itertools import permutations
    bl = [0, 0, 1, 2]
    for p in permutations(range(4)):
        inv = [p.index(i) for i in range(4)]
        for th in permutations(range(4)):
            if all(th[th[i]] == i for i in range(4)) and all(bl[th[i]] == bl[i] for i in range(4)) \
                    and all(th[p[th[i]]] == inv[i] for i in range(4)):
                fl = [[sum(1 for i in range(4) if bl[i] == a and bl[p[i]] == b) for b in range(3)] for a in range(3)]
                if any(fl[a][b] != fl[b][a] for a in range(3) for b in range(3)):
                    raise SystemExit("FAIL reversal")
                cnt += 1
    ok("cur: a reversal that keeps every block gives symmetric flows (%d exhaustive cases)" % cnt, cnt > 0)


# ---------------------------------------------------------------- 7. gradient versus skew
def sec_generic():
    l1, l2, l3, h1, h2, h3, L = sp.symbols("l1 l2 l3 h1 h2 h3 lam", real=True)
    K = sp.Matrix([[l1, 0], [l2, l3]])
    H = sp.Matrix([[h1, h2], [h2, h3]])
    zero("gen: spectrum of M H with M=KK' is that of the symmetric K'HK", (K * K.T * H).charpoly(L).as_expr() - (K.T * H * K).charpoly(L).as_expr())
    J = sp.Matrix([[0, 1], [-1, 0]])
    ok("gen: oscillator matrix has eigenvalues +-i, so it is no M Hess S with M>=0", J.eigenvals() == {sp.I: 1, -sp.I: 1})
    x, p = sp.symbols("x p", real=True)
    S = x * p
    Mi = sp.diag(1, -1)
    ok("gen: with INDEFINITE M=diag(1,-1), S=xp the oscillator is a gradient flow",
       Mi * sp.Matrix([sp.diff(S, x), sp.diff(S, p)]) == sp.Matrix([p, -x]))
    q, s, k, m, T, c = sp.symbols("q s k m T gamma", positive=True)
    E = p**2 / (2 * m) + k * q**2 / 2 + T * s
    z = [q, p, s]
    dE = sp.Matrix([sp.diff(E, v) for v in z])
    dS = sp.Matrix([0, 0, 1])
    Lm = sp.Matrix([[0, 1, 0], [-1, 0, 0], [0, 0, 0]])
    Mm = c * sp.Matrix([[0, 0, 0], [0, T, -p / m], [0, -p / m, p**2 / (m**2 * T)]])
    ok("gen: damped oscillator, L skew, L dS = 0, M dE = 0", Lm + Lm.T == sp.zeros(3) and Lm * dS == sp.zeros(3, 1) and sp.simplify(Mm * dE) == sp.zeros(3, 1))
    fl = Lm * dE + Mm * dS
    ok("gen: flow is q'=p/m, p'=-kq-gamma p/m", sp.simplify(fl[0] - p / m) == 0 and sp.simplify(fl[1] + k * q + c * p / m) == 0)
    zero("gen: E' = 0", (dE.T * fl)[0])
    zero("gen: S' = gamma p^2/(m^2 T)", (dS.T * fl)[0] - c * p**2 / (m**2 * T))
    w, TT, n = sp.symbols("w TT n", positive=True)
    t = sp.Symbol("t", real=True)
    f = sp.sin(sp.pi * t / TT)
    sv = sp.simplify(sp.integrate(sp.diff(f, t)**2 - w**2 * f**2, (t, 0, TT)))
    zero("gen: second variation of the oscillator action on sin(pi t/T) = (T/2)((pi/T)^2 - w^2), negative for T>pi/w",
         sv - TT / 2 * ((sp.pi / TT)**2 - w**2))
    vals = {}
    for amp in (1,):
        P = lambda k_: F(k_ * k_), lambda k_: F(k_**4)
        for nm, fn in zip(("born", "quartic"), P):
            vals[nm] = fn(3) - 3 * fn(2) + 3 * fn(1)
    ok("gen: third-order interference: 0 for |psi|^2, 36 for |psi|^4 at three unit amplitudes", vals == {"born": 0, "quartic": 36})


# ---------------------------------------------------------------- 8. squarefree words
def admissible(w):
    n = len(w)
    for p in (2, 3):
        if all(any(w[i] for i in range(c, n, p * p)) for c in range(p * p)):
            return False
    return True


def sec_squarefree():
    LIM, n = 400000, 6
    sq = bytearray([1]) * (LIM + 1)
    sq[0] = 0
    d = 2
    while d * d <= LIM:
        sq[d * d::d * d] = bytes(len(range(d * d, LIM + 1, d * d)))
        d += 1
    seen = {bytes(sq[i:i + n]) for i in range(1, LIM - n)}
    adm = {bytes(w) for w in product((0, 1), repeat=n) if admissible(w)}
    ok("sqf: length-6 words of mu^2(n), n<4*10^5, are exactly the admissible ones (%d of 64)" % len(adm), seen == adm)
    for N in (8, 10, 12):
        ws = [w for w in product((0, 1), repeat=N) if admissible(w)]
        top = max(sum(w) for w in ws)
        ok("sqf: N=%d: 2^%d <= %d words <= 36*2^%d" % (N, top, len(ws), top), 2**top <= len(ws) <= 36 * 2**top)
    ok("sqf: subsets of admissible words are admissible (N=8, exhaustive single deletions)", all(
        admissible(w[:i] + (0,) + w[i + 1:]) for w in product((0, 1), repeat=8) if admissible(w) for i in range(8)))

def sec_nested():
    g = lcg(911)
    for _ in range(120):
        n, bl1, mu, ph = rand_case(g)
        bl2, j = [], 0
        while j < len(bl1):
            k = j + 1 + next(g) % min(2, len(bl1) - j)
            bl2.append([i for b in bl1[j:k] for i in b])
            j = k
        p1, p2 = coarse(mu, bl1), coarse(mu, bl2)
        if sub(sub(kl(mu, p2), kl(mu, p1)), kl(p1, p2)):
            raise SystemExit("FAIL nested Bregman-Pythagoras chain rule")
    ok("nest: D(mu||Pi2) = D(mu||Pi1) + D(Pi1 mu||Pi2) for nested partitions, 120 exact cases", True)


def sec_pinsker():
    # sharpness witness for the commutation-defect bound
    ph = [0, 2, 1, 3]
    bl = [[0, 1], [2, 3]]
    ratios = []
    for e in (F(1, 2), F(1, 10), F(1, 100), F(1, 1000)):
        mu = [(1 + e) / 4, (1 - e) / 4, (1 + e) / 4, (1 - e) / 4]
        p = coarse(mu, bl)
        phi_mu = push(mu, ph)
        pi_phi_mu = [phi_mu[0] + phi_mu[1], phi_mu[2] + phi_mu[3]]
        # Phi_macro = pi Phi s, with s(q) = [q0/2,q0/2,q1/2,q1/2]
        macro_pi = [F(1, 2), F(1, 2)]
        defect = sum(abs(a - b) for a, b in zip(pi_phi_mu, macro_pi))
        if defect != e:
            raise SystemExit("FAIL defect witness")
        acc = kl(mu, p)
        lo, hi = bounds(acc)
        two_lo, two_hi = 2 * lo, 2 * hi
        if not (e * e < two_lo and e * e < two_hi):
            raise SystemExit("FAIL Pinsker bound")
        ratios.append(e * e / two_hi)
    ok("pins: ||(pi Phi - Phi_macro pi)mu||_1 = e <= sqrt(2 D(mu||Pi mu)), 4 sharp witnesses", True)
    ok("pins: (e^2)/(2D upper bound) > 999/1000 at e=1/1000, so the ratio tends to 1", ratios[-1] > F(999, 1000))


def sec_mz():
    g = lcg(313)
    for _ in range(30):
        n, bl, mu, ph = rand_case(g)
        U = sp.Matrix(n, n, lambda i, j: sp.Rational(next(g) % 7 - 3, 5))
        P = sp.zeros(n)
        for bb in bl:
            for i in bb:
                for j in bb:
                    P[i, j] = sp.Rational(1, len(bb))
        Q = sp.eye(n) - P
        Kq = [P * U * (Q * U)**s for s in range(6)]
        for t_ in range(6):
            lhs = P * U**(t_ + 1)
            rhs = sum((Kq[s] * P * U**(t_ - s) for s in range(t_ + 1)), sp.zeros(n)) + Kq[t_] * Q
            if sp.simplify(lhs - rhs) != sp.zeros(n):
                raise SystemExit("FAIL Mori-Zwanzig memory identity")
    ok("mz: Pi U^(t+1) = sum Pi U (Q U)^s Pi U^(t-s) + Pi U (Q U)^t Q, 30 rational linear cases, t<=5", True)


def sec_winding():
    r, k, phi, hb, nu = sp.symbols("r k varphi hbar nu", positive=True)
    w = sp.sin(k * r) / sp.sqrt(r)
    zero("wind: u = sin(kr)/sqrt(r) has winding 1/2 and solves the radial equation exactly",
         sp.diff(w, r, 2) + sp.diff(w, r) / r - sp.Rational(1, 4) * w / r**2 + k**2 * w)
    th = nu * phi
    zero("wind: theta = nu varphi is harmonic on the ring for every real winding nu", sp.diff(th, phi, 2))
    ok("wind: period 2*pi*nu is free; nu=1/2 gives period pi, not an integer multiple of 2*pi",
       sp.simplify((2 * sp.pi * nu).subs(nu, sp.Rational(1, 2)) - sp.pi) == 0)
    eps, a = sp.symbols("epsilon a", real=True)
    dth = nu + eps * sp.cos(phi)
    zero("wind: exact single-valued variation has zero period on the circle",
         sp.integrate(sp.diff(dth, phi), (phi, 0, 2 * sp.pi)))


SECTIONS = {"entropy": sec_entropy, "nested": sec_nested, "pinsker": sec_pinsker,
            "mz": sec_mz, "arrow": sec_arrow, "current": sec_current,
            "generic": sec_generic, "winding": sec_winding, "squarefree": sec_squarefree}

if __name__ == "__main__":
    names = sys.argv[1:] or list(SECTIONS)
    for nm in names:
        SECTIONS[nm]()
    body = "\n".join(LINES)
    print(body)
    print("TOTAL %d checks passed" % len(LINES))
    print("DIGEST " + hashlib.sha256(body.encode()).hexdigest())
