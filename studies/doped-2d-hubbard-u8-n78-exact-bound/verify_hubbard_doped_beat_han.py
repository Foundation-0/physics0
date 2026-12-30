#!/usr/bin/env python3
"""Independent exact verifier: lower bound for the energy per site of the doped Hubbard model on the infinite square lattice.

    H = -t sum_<ij>,s (c+_is c_js + h.c.) + U sum_i n_iu n_id ,   t = 1, U = 8, density n = 7/8.

Standard library only, integers and fractions only (no floating point anywhere), nothing imported from the search code.

What is verified.  For a site-pair list D = {(i1,j1),...,(ip,jp)} let
    E(D) = sum_{spins} c+_{i1 s1} .. c+_{ip sp} c_{jp sp} .. c_{j1 s1} .
The certificate consists of seed operators O_x = E(D_x) c_{r_x}, integer lower-triangular matrices L for the two sectors
O+ O and O O+ and the five irreducible representations of the point group D4, multipliers of linear (Ward) identities and mu.
It is checked, from the anticommutation relations upwards, that

    2^80 * e  =  (sum of squares)  +  sum_w (multiplier)*(operator identity)  +  lam  +  mu * n  +  sum_D r_D <E(D)>

holds identically for the state averaged over translations, D4 and the adjoint, so that, because |<E(D)>| <= 2^p,

    e  >=  B  =  (lam + mu * 7/8 - sum_D 2^p |r_D|) / 2^80 .

usage: verify_hubbard_doped_beat_han.py [certificate.json.gz]
"""
import gzip
import hashlib
import itertools
import json
import os
import sys
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
CERT = os.path.join(HERE, 'cert_main80.json.gz')
HAN = Fraction(-867, 1000)          # floating-point K = 7 bootstrap
PREVIOUS = Fraction(-5521, 6250)    # earlier exact bound, physics0#31
DENSITY = Fraction(7, 8)

# the claimed exact bound; the denominator is 2^82
CLAIM = Fraction(-4178090731359259806605745, 4835703278458516698824704)


class Reject(RuntimeError):
    """the certificate (or a deliberately corrupted rule) fails a check"""


def need(cond, msg):
    if not cond:
        raise Reject(msg)


def dec(q, digits=12):
    """decimal display of a fraction by integer division, truncated towards zero"""
    s = '-' if q < 0 else ''
    q = abs(q)
    n = q.numerator * 10 ** digits // q.denominator
    return '%s%d.%0*d' % (s, n // 10 ** digits, digits, n % 10 ** digits)


# ------------------------------------------------------------------------------------------------ point group and irreps
# 2x2 integer matrices (a, b, c, d): (x, y) -> (a x + b y, c x + d y)
GROUP = tuple(m for m in itertools.product((-1, 0, 1), repeat=4)
              if m[0] * m[1] + m[2] * m[3] == 0 and m[0] ** 2 + m[2] ** 2 == 1 and m[1] ** 2 + m[3] ** 2 == 1)


def gmul(g, h):
    return (g[0] * h[0] + g[1] * h[2], g[0] * h[1] + g[1] * h[3], g[2] * h[0] + g[3] * h[2], g[2] * h[1] + g[3] * h[3])


def ginv(g):
    return (g[0], g[2], g[1], g[3])     # orthogonal


def det(g):
    return g[0] * g[3] - g[1] * g[2]


def diag(g):
    return 1 if g[1] == 0 else -1       # +1 if the axes are not exchanged


# value at g of the matrix coefficient used for each irrep, and the dimension of the irrep
IRREP = {'A1': (lambda g: 1, 1), 'A2': (det, 1), 'B1': (diag, 1), 'B2': (lambda g: det(g) * diag(g), 1), 'E': (lambda g: g[0], 2)}
# the group elements in the numbering used by the certificate: rotations by 0, 90, 180, 270 degrees, then four reflections
NUMBERING = ((1, 0, 0, 1), (0, -1, 1, 0), (-1, 0, 0, -1), (0, 1, -1, 0), (-1, 0, 0, 1), (1, 0, 0, -1), (0, 1, 1, 0), (0, -1, -1, 0))


def check_group(rules):
    need(len(rules.group) == 8 and set(GROUP) == set(rules.group), 'the point group must be the eight elements of D4')
    for g in GROUP:
        need(gmul(g, ginv(g)) == (1, 0, 0, 1), 'inverse')
        for h in GROUP:
            need(gmul(g, h) in GROUP, 'closure')
    for name, (f, d) in rules.irrep.items():
        for k in GROUP:
            # convolution identity: this is what makes sum_k f(k) <X+ (k Y)> a positive form
            need(d * sum(f(g) * f(gmul(g, k)) for g in GROUP) == 8 * f(k), 'convolution identity ' + name)


def move(g, s):
    return (g[0] * s[0] + g[1] * s[1], g[2] * s[0] + g[3] * s[1])


def move_seed(g, seed):
    return (tuple((move(g, i), move(g, j)) for i, j in seed[0]), move(g, seed[1]))


# --------------------------------------------------------------------------- first principles: fermion operators with spin
# a monomial is (creators, annihilators), both strictly increasing tuples of modes (x, y, spin): c+_{a1} c+_{a2}.. c_{b1} c_{b2}..
class Rules:
    """the rules used; the mutation tests corrupt them one by one"""
    sign = -1               # c c' = sign * c' c
    contraction = 1         # {c, c+} = contraction
    spins = (0, 1)          # spins summed over in E(D)
    double = 2              # {c_s, c+_s} summed over the two spins
    weight = (1, 1)         # weights of the two spin species in E(D)
    exchange = -1           # sign of the exchange term in the second sector
    depth = 9               # largest number of simultaneous contractions
    group = NUMBERING
    irrep = IRREP


def sort_sign(t, eps):
    """sort a tuple of modes by adjacent exchanges; 0 if a mode occurs twice"""
    a = list(t)
    s = 1
    for i in range(1, len(a)):
        j = i
        while j and a[j - 1] > a[j]:
            a[j - 1], a[j] = a[j], a[j - 1]
            s *= eps
            j -= 1
        if j and a[j - 1] == a[j]:
            return None, 0
    return tuple(a), s


def add(P, m, v):
    v += P.get(m, 0)
    if v:
        P[m] = v
    else:
        P.pop(m, None)


def mono_mul(m1, m2, rules):
    """normal ordered product of two monomials, by moving the creators of m2 to the left one at a time"""
    todo = [(m1[0], m1[1], 1)]
    for a in m2[0]:
        nxt = []
        for cr, an, v in todo:
            # c_{b1}..c_{bn} a+ = eps^n a+ c_{b1}..c_{bn} + sum_k eps^(n-k) delta(b_k, a) (without b_k)
            n = len(an)
            nxt.append((cr + (a,), an, v * rules.sign ** n))
            for k in range(n):
                if an[k] == a:
                    nxt.append((cr, an[:k] + an[k + 1:], v * rules.sign ** (n - 1 - k) * rules.contraction))
        todo = nxt
    out = []
    for cr, an, v in todo:
        a, s = sort_sign(cr, rules.sign)
        if s:
            b, t = sort_sign(an + m2[1], rules.sign)
            if t:
                out.append(((a, b), v * s * t))
    return out


def poly_mul(P, Q, rules):
    out = {}
    for m1, v1 in P.items():
        for m2, v2 in Q.items():
            for m, v in mono_mul(m1, m2, rules):
                add(out, m, v * v1 * v2)
    return out


def dagger(P, rules):
    out = {}
    for (cr, an), v in P.items():
        a, s = sort_sign(an[::-1], rules.sign)
        b, t = sort_sign(cr[::-1], rules.sign)
        add(out, (a, b), v * s * t)
    return out


def expand(D, rules, tail=()):
    """E(D) times the annihilators in `tail`, as a polynomial in the fermion operators"""
    out = {}
    for sp in itertools.product(rules.spins, repeat=len(D)):
        cr, s = sort_sign(tuple(i + (q,) for (i, j), q in zip(D, sp)), rules.sign)
        if not s:
            continue
        for q in sp:
            s *= rules.weight[q]
        an, t = sort_sign(tuple(j + (q,) for (i, j), q in zip(D[::-1], sp[::-1])) + tail, rules.sign)
        if t:
            add(out, (cr, an), s * t)
    return out


# ----------------------------------------------------------------------------------------------- calculus of spin-free operators
def wick(D1, D2, depth):
    """E(D1) E(D2) = sum over partial matchings of annihilators of D1 with creators of D2 on the same site"""
    n1, n2 = len(D1), len(D2)
    out = []
    for size in range(min(n1, n2, depth) + 1):
        for left in itertools.combinations(range(n1), size):
            for right in itertools.permutations(range(n2), size):
                if all(D1[a][1] == D2[b][0] for a, b in zip(left, right)):
                    out.append(tuple(D1[a] for a in range(n1) if a not in left) + tuple(D2[b] for b in range(n2) if b not in right)
                               + tuple((D1[a][0], D2[b][1]) for a, b in zip(left, right)))
    return out


def turn(D):
    return tuple((j, i) for i, j in D)


def product(sec, x, y, rules):
    """sum_s O_xs+ O_ys (sec 0) or sum_s O_xs O_ys+ (sec 1) as a list of (coefficient, D)"""
    (D, r), (F, q) = x, y
    if sec == 0:
        return [(1, d + ((r, q),)) for d in wick(turn(D), F, rules.depth)]
    out = [(rules.double, d) for d in wick(D, turn(F), rules.depth)] if r == q else []
    return out + [(rules.exchange, d) for m in wick(D, ((q, r),), rules.depth) for d in wick(m, turn(F), rules.depth)]


def product_from_car(sec, x, y, rules):
    """the same operator from the anticommutation relations alone"""
    out = {}
    for s in (0, 1):
        X = expand(x[0], rules, (x[1] + (s,),))
        Y = expand(y[0], rules, (y[1] + (s,),))
        Z = poly_mul(dagger(X, rules), Y, rules) if sec == 0 else poly_mul(X, dagger(Y, rules), rules)
        for m, v in Z.items():
            add(out, m, v)
    return out


def corner(D):
    """translate the lowest coordinates to zero and sort the pairs"""
    if not D:
        return ()
    x = min(s[0] for p in D for s in p)
    y = min(s[1] for p in D for s in p)
    return tuple(sorted(((a[0] - x, a[1] - y), (b[0] - x, b[1] - y)) for a, b in D))


class Classes:
    """orbits of pair lists under translations, point group and adjoint"""

    def __init__(self, rules):
        self.rules = rules
        self.memo = {}

    def __call__(self, D):
        k = corner(D)
        r = self.memo.get(k)
        if r is None:
            images = {corner(tuple((move(g, i), move(g, j)) for i, j in F)) for F in (k, turn(k)) for g in self.rules.group}
            r = min(images)
            for z in images:
                self.memo[z] = r
        return r


# ------------------------------------------------------------------------------------------------------------- certificate
def parse(raw):
    c = json.loads(raw, parse_float=lambda s: (_ for _ in ()).throw(Reject('floating-point number in the certificate')))
    need(isinstance(c, dict) and set(c) == {'model', 'U', 'density', 'bits', 'mu', 'orbits', 'sectors', 'ward'}, 'fields')
    seeds = []
    for D, r in c['orbits']:
        need(all(len(z) == 4 for z in D) and len(r) == 2, 'seed format')
        seeds.append((tuple(((a, b), (p, q)) for a, b, p, q in D), tuple(r)))
    sectors = [[dict(irrep=b['irrep'], cols=[tuple(z) for z in b['cols']], L=[[int(z, 16) for z in row] for row in b['L']]) for b in s]
               for s in c['sectors']]
    ward = []
    for flat, tr, w in c['ward']:
        need(len(flat) % 4 == 0, 'Ward format')
        ward.append((tuple(((flat[i], flat[i + 1]), (flat[i + 2], flat[i + 3])) for i in range(0, len(flat), 4)), tuple(tr), int(w)))
    return dict(U=c['U'], density=Fraction(*c['density']), bits=c['bits'], mu=int(c['mu']), seeds=seeds, sectors=sectors, ward=ward)


class Engine:
    """caches the operator products, which do not depend on the numerical part of the certificate"""

    def __init__(self, rules=Rules):
        self.rules = rules
        self.cls = Classes(rules)
        self.products = {}
        self.gram = {}
        self.checked = 0

    def expand_product(self, sec, x, y, k):
        key = (sec, x, y, k)
        r = self.products.get(key)
        if r is None:
            acc = {}
            for v, D in product(sec, x, move_seed(self.rules.group[k], y), self.rules):
                add(acc, self.cls(D), v)
            r = self.products[key] = tuple(acc.items())
        return r

    def gram_matrix(self, L):
        """L L^T for lower-triangular L with positive diagonal: positive definite by construction"""
        key = tuple(map(tuple, L))
        G = self.gram.get(key)
        if G is None:
            for i, row in enumerate(L):
                need(len(row) == i + 1 and row[i] > 0, 'factor must be lower triangular with positive pivots')
                need(all(type(z) is int for z in row), 'factor entries must be integers')
            G = self.gram[key] = [[sum(map(int.__mul__, L[i], L[j])) for j in range(i + 1)] for i in range(len(L))]
        return G

    def bound(self, c):
        """the exact lower bound proved by the certificate c, with statistics"""
        rules = self.rules
        S = 1 << (2 * c['bits'])
        seeds = c['seeds']
        n = len(seeds)
        need(len(set(seeds)) == n, 'repeated seed')
        need([len(c['sectors']), sorted(b['irrep'] for s in c['sectors'] for b in s)] == [2, sorted(list(rules.irrep) * 2)], 'two sectors, five irreps each')
        number = {g: i for i, g in enumerate(rules.group)}
        need(len(number) == 8, 'group')
        r = {}
        blocks = 0
        for sec, sector in enumerate(c['sectors']):
            W = {}
            for b in sector:
                f = rules.irrep[b['irrep']][0]
                cols = b['cols']
                need(len(cols) == len(b['L']) and len(set(cols)) == len(cols), 'columns')
                need(all(0 <= a < n and 0 <= g < 8 for a, g in cols), 'column range')
                G = self.gram_matrix(b['L'])
                blocks += 1
                # sum_k f(k) <(g X)+ (k h Y)> = sum_q f(g q h^-1) <X+ (q Y)>
                tab = {}
                for g, h in {(p[1], q[1]) for p in cols for q in cols}:
                    tab[g, h] = [f(gmul(gmul(rules.group[g], q), ginv(rules.group[h]))) for q in rules.group]
                for i, (a, g) in enumerate(cols):
                    for j in range(i + 1):
                        d, h = cols[j]
                        w = W.setdefault((a, d), [0] * 8)
                        v = G[i][j] if i == j else 2 * G[i][j]
                        for k, t in enumerate(tab[g, h]):
                            if t:
                                w[k] += t * v
            for (a, d), w in W.items():
                for k in range(8):
                    if w[k]:
                        for D, v in self.expand_product(sec, seeds[a], seeds[d], k):
                            r[D] = r.get(D, 0) - w[k] * v
        # the energy per site: four bond directions share <E(0,e)>, and E(00,00) is twice the double occupancy
        o = (0, 0)
        hop = self.cls(((o, (1, 0)),))
        den = self.cls(((o, o),))
        doc = self.cls(((o, o), (o, o)))
        need(c['U'] % 2 == 0, 'U')
        r[hop] = r.get(hop, 0) - 4 * S
        r[doc] = r.get(doc, 0) + c['U'] // 2 * S
        # linear identities: the sum over all permutations of three annihilation sites vanishes for two spin species
        for D, tr, w in c['ward']:
            need(len(set(tr)) == 3 and all(0 <= t < len(D) for t in tr), 'Ward triple')
            for F in ward_terms(D, tr):
                k = self.cls(F)
                r[k] = r.get(k, 0) - w
        lam = r.pop((), 0)
        slack_n = r.pop(den, 0) - c['mu']
        charge = 2 * abs(slack_n) + sum(abs(v) << len(D) for D, v in r.items())
        B = (lam + c['mu'] * c['density'] - charge) / S
        return B, dict(classes=len(r) + 2, charge=Fraction(charge, S), blocks=blocks, mu=Fraction(c['mu'], S), nonzero=sum(1 for v in r.values() if v))


def ward_terms(D, tr):
    a, b, e = (D[t] for t in tr)
    rest = tuple(D[t] for t in range(len(D)) if t not in tr)
    return [((a[0], p), (b[0], q), (e[0], s)) + rest for p, q, s in itertools.permutations((a[1], b[1], e[1]))]


def check_operators(c, rules, part=1):
    """every product and every Ward identity used, from the anticommutation relations"""
    count = 0
    seeds = c['seeds']
    pairs = [(sec, a, d, k) for sec in (0, 1) for a in range(len(seeds)) for d in range(a + 1) for k in range(8)]
    memo = {}
    for sec, a, d, k in pairs[::part]:
        x, y = seeds[a], move_seed(rules.group[k], seeds[d])
        lhs = product_from_car(sec, x, y, rules)
        rhs = {}
        for v, D in product(sec, x, y, rules):
            e = memo.get(D)
            if e is None:
                e = memo[D] = expand(D, rules)
            for m, z in e.items():
                add(rhs, m, v * z)
        need(lhs == rhs, 'product rule disagrees with the anticommutation relations')
        count += 1
    for D, tr, w in c['ward']:
        tot = {}
        for F in ward_terms(D, tr):
            for m, z in expand(F, rules).items():
                add(tot, m, z)
        need(not tot, 'Ward identity is not an operator identity')
    return count, len(c['ward'])


def check_invariance(rules):
    """the symmetries used to merge moments are symmetries of the Hamiltonian and of the class of operators"""
    o = (0, 0)
    bonds = {frozenset((o, e)) for e in ((1, 0), (0, 1), (-1, 0), (0, -1))}
    for g in rules.group:
        need({frozenset(move(g, s) for s in b) for b in bonds} == bonds, 'the bonds are not invariant')
    for D in (((o, o),), ((o, (1, 0)),), ((o, o), (o, o)), ((o, (1, 1)), ((1, 0), (0, 1)))):
        P = expand(D, rules)
        flip = {}
        for (cr, an), v in P.items():
            a, s = sort_sign(tuple((x, y, 1 - q) for x, y, q in cr), rules.sign)
            b, t = sort_sign(tuple((x, y, 1 - q) for x, y, q in an), rules.sign)
            add(flip, (a, b), v * s * t)
        need(flip == P, 'E(D) is not invariant under spin flip')
        need(dagger(P, rules) == expand(turn(D), rules), 'adjoint')
        need(expand(D[::-1], rules) == P, 'order of the pairs')
    # E(ii) is the density and E(ii,ii) twice the double occupancy, for the stated Hamiltonian
    up, dn = o + (0,), o + (1,)
    need(expand(((o, o),), rules) == {((up,), (up,)): 1, ((dn,), (dn,)): 1}, 'density')
    docc = poly_mul({((up,), (up,)): 1}, {((dn,), (dn,)): 1}, rules)
    need(expand(((o, o), (o, o)), rules) == {m: 2 * v for m, v in docc.items()}, 'double occupancy')


def verify(c, claim, engine):
    B, info = engine.bound(c)
    if B != claim:
        d = B - claim
        raise Reject('proves %s, %s the claim by %s' % (dec(B, 15), 'below' if d < 0 else 'above',
                                                        dec(abs(d), 15) if abs(d) * 10 ** 15 >= 1 else '%s * 2^-82' % (abs(d) * (1 << 82))))
    need(B > HAN, 'the bound does not exceed -867/1000: ' + dec(B))
    return B, info


# --------------------------------------------------------------------------------------------------------- mutation tests
def with_rules(**kw):
    return type('Broken', (Rules,), kw)


def alter(c, **kw):
    d = dict(c)
    d.update(kw)
    return d


def alter_block(c, sec, b, **kw):
    sectors = [list(s) for s in c['sectors']]
    sectors[sec][b] = alter(sectors[sec][b], **kw)
    return alter(c, sectors=sectors)


def alter_L(c, sec, b, i, j, f):
    L = [list(r) for r in c['sectors'][sec][b]['L']]
    L[i][j] = f(L[i][j])
    return alter_block(c, sec, b, L=L)


def alter_ward(c, k, new):
    w = list(c['ward'])
    w[k:k + 1] = [new] if new else []
    return alter(c, ward=w)


def alter_seed(c, k, f):
    s = list(c['seeds'])
    s[k] = f(*s[k])
    return alter(c, seeds=s)


def largest(L):
    """position of the largest off-diagonal entry"""
    return max(((i, j) for i in range(len(L)) for j in range(i)), key=lambda p: abs(L[p[0]][p[1]]))


def mutations(c):
    """(name, certificate, claim, rules)"""
    eps = Fraction(1, 10 ** 8)
    for name, q in (('B + 10^-8', CLAIM + eps), ('B + 10^-12', CLAIM + eps / 10 ** 4), ('B + 2^-82', CLAIM + Fraction(1, 1 << 82)),
                    ('B rounded up to -0.864', Fraction(-864, 1000)), ('B with the sign lost', -CLAIM)):
        yield 'claim: ' + name, c, q, Rules
    for sec in (0, 1):
        for b in range(5):
            i, j = largest(c['sectors'][sec][b]['L'])
            yield 'sector %d block %s: sign of L[%d][%d]' % (sec, c['sectors'][sec][b]['irrep'], i, j), alter_L(c, sec, b, i, j, int.__neg__), CLAIM, Rules
    L = c['sectors'][0][0]['L']
    yield 'L: last unit of one entry', alter_L(c, 0, 0, 5, 2, lambda v: v + 1), CLAIM, Rules
    yield 'L: negative pivot', alter_L(c, 1, 2, 7, 7, int.__neg__), CLAIM, Rules
    yield 'L: zero pivot', alter_L(c, 0, 4, 3, 3, lambda v: 0), CLAIM, Rules
    yield 'L: one row removed', alter_block(c, 0, 0, L=L[:-1]), CLAIM, Rules
    yield 'L: one row too short', alter_block(c, 0, 0, L=L[:-1] + [L[-1][1:]]), CLAIM, Rules
    yield 'L: two rows exchanged', alter_block(c, 0, 0, L=L[:3] + [L[4][:4], L[3] + L[4][4:]] + L[5:]), CLAIM, Rules
    yield 'blocks: one column relabelled', alter_block(c, 0, 0, cols=[(1, 0)] + c['sectors'][0][0]['cols'][1:]), CLAIM, Rules
    k = c['sectors'][0][0]['cols']
    yield 'blocks: two columns exchanged', alter_block(c, 0, 0, cols=[k[1], k[0]] + k[2:]), CLAIM, Rules
    k = c['sectors'][0][4]['cols']
    yield 'blocks: group label of an E column', alter_block(c, 0, 4, cols=[(k[0][0], 2)] + k[1:]), CLAIM, Rules
    s0, s1 = c['sectors']
    yield 'blocks: the two sectors exchanged', alter(c, sectors=[s1, s0]), CLAIM, Rules
    names = [b['irrep'] for b in s0]
    x, y = names.index('B1'), names.index('B2')
    yield 'blocks: labels B1 and B2 exchanged', alter_block(alter_block(c, 0, x, irrep='B2'), 0, y, irrep='B1'), CLAIM, Rules
    yield 'blocks: one block dropped', alter(c, sectors=[s0[1:], s1]), CLAIM, Rules
    big = max(range(len(c['ward'])), key=lambda q: abs(c['ward'][q][2]))
    D, tr, w = c['ward'][big]
    yield 'Ward: sign of the largest multiplier', alter_ward(c, big, (D, tr, -w)), CLAIM, Rules
    yield 'Ward: multiplier + 1', alter_ward(c, big, (D, tr, w + 1)), CLAIM, Rules
    yield 'Ward: multiplier doubled', alter_ward(c, big, (D, tr, 2 * w)), CLAIM, Rules
    yield 'Ward: one identity dropped', alter_ward(c, big, None), CLAIM, Rules
    yield 'Ward: all identities dropped', alter(c, ward=[]), CLAIM, Rules
    yield 'Ward: one site moved', alter_ward(c, big, (((D[0][0], (D[0][1][0] + 1, D[0][1][1])),) + D[1:], tr, w)), CLAIM, Rules
    yield 'Ward: repeated index in the triple', alter_ward(c, big, (D, (tr[0], tr[1], tr[1]), w)), CLAIM, Rules
    yield 'Ward: index out of range', alter_ward(c, big, (D, (tr[0], tr[1], len(D)), w)), CLAIM, Rules
    yield 'data: mu + 1', alter(c, mu=c['mu'] + 1), CLAIM, Rules
    yield 'data: sign of mu', alter(c, mu=-c['mu']), CLAIM, Rules
    yield 'data: U = 6', alter(c, U=6), CLAIM, Rules
    yield 'data: U = 10', alter(c, U=10), CLAIM, Rules
    yield 'data: density 1', alter(c, density=Fraction(1)), CLAIM, Rules
    yield 'data: density 9/10', alter(c, density=Fraction(9, 10)), CLAIM, Rules
    yield 'data: 39 fractional bits', alter(c, bits=39), CLAIM, Rules
    yield 'data: 41 fractional bits', alter(c, bits=41), CLAIM, Rules
    yield 'orbits: last one dropped', alter(c, seeds=c['seeds'][:-1]), CLAIM, Rules
    yield 'orbits: one duplicated over another', alter(c, seeds=c['seeds'][:-1] + c['seeds'][:1]), CLAIM, Rules
    yield 'orbits: annihilator of one seed moved', alter_seed(c, 12, lambda D, r: (D, (r[0] + 1, r[1]))), CLAIM, Rules
    k = next(i for i, (D, r) in enumerate(c['seeds']) if len(D) == 1 and turn(D) != D)
    yield 'orbits: the pair of one seed reversed', alter_seed(c, k, lambda D, r: (turn(D), r)), CLAIM, Rules
    yield 'orbits: two seeds exchanged', alter(c, seeds=[c['seeds'][1], c['seeds'][0]] + c['seeds'][2:]), CLAIM, Rules
    yield 'CAR: operators commute instead of anticommuting', c, CLAIM, with_rules(sign=1)
    yield 'CAR: {c, c+} = 0', c, CLAIM, with_rules(contraction=0)
    yield 'CAR: {c, c+} = 2', c, CLAIM, with_rules(contraction=2)
    yield 'CAR: {c, c+} = -1', c, CLAIM, with_rules(contraction=-1)
    yield 'spin: one species only', c, CLAIM, with_rules(spins=(0,))
    yield 'spin: relative sign between the species', c, CLAIM, with_rules(weight=(1, -1))
    yield 'spin: anticommutator summed over one species', c, CLAIM, with_rules(double=1)
    yield 'product: sign of the exchange term', c, CLAIM, with_rules(exchange=1)
    yield 'product: no contractions', c, CLAIM, with_rules(depth=0)
    yield 'product: at most one contraction', c, CLAIM, with_rules(depth=1)
    G = NUMBERING
    yield 'group: one element repeated', c, CLAIM, with_rules(group=G[:7] + G[:1])
    yield 'group: a shear instead of a reflection', c, CLAIM, with_rules(group=G[:7] + ((1, 1, 0, 1),))
    yield 'group: two elements exchanged in the numbering', c, CLAIM, with_rules(group=(G[0], G[2], G[1]) + G[3:])
    bad = dict(IRREP)
    bad['B1'] = (lambda g: diag(g) if g != G[1] else 1, 1)
    yield 'irreps: one wrong character of B1', c, CLAIM, with_rules(irrep=bad)
    bad = dict(IRREP)
    bad['E'] = (lambda g: 2 * g[0], 2)
    yield 'irreps: E not normalised', c, CLAIM, with_rules(irrep=bad)


def everything(c, claim, rules, engine, part):
    check_group(rules)
    check_invariance(rules)
    if part:
        check_operators(c, rules, part)
    return verify(c, claim, engine)


def run_mutations(c, engine):
    """every mutation must raise Reject; returns their number"""
    total = 0
    for name, d, claim, rules in mutations(c):
        total += 1
        own = rules is not Rules
        try:
            everything(d, claim, rules, Engine(rules) if own else engine, 11 if own else 0)
        except Reject as e:
            why = str(e)
        else:
            raise RuntimeError('mutation accepted: ' + name)
        print('   %2d  %-52s rejected: %s' % (total, name, why))
    return total


# --------------------------------------------------------------------------------- exact diagonalisation of small clusters
def cluster(n, bonds, nup, ndn, U):
    """rows of the integer Hamiltonian matrix in the sector (nup, ndn); bonds = {(i, j): number of bonds}"""
    def states(k):
        return [sum(1 << i for i in t) for t in itertools.combinations(range(n), k)]

    def hops(basis):
        pos = {m: i for i, m in enumerate(basis)}
        out = []
        for m in basis:
            row = []
            for (i, j), t in bonds.items():
                for p, q in ((i, j), (j, i)):
                    if m >> p & 1 and not m >> q & 1:
                        between = (m >> min(p, q) + 1) & ((1 << abs(p - q) - 1) - 1)
                        row.append((pos[m ^ 1 << p ^ 1 << q], t if bin(between).count('1') % 2 else -t))
            out.append(row)
        return out
    A, B = states(nup), states(ndn)
    ha, hb = hops(A), hops(B)
    m = len(B)
    return [[(a * m + b, U * bin(A[a] & B[b]).count('1'))] + [(z * m + b, v) for z, v in ha[a]] + [(a * m + z, v) for z, v in hb[b]]
            for a in range(len(A)) for b in range(m)]


def negative_pivots(H, shift):
    """number of eigenvalues of H below shift (Sylvester), by exact elimination"""
    n = len(H)
    M = [[Fraction(0)] * n for _ in range(n)]
    for i, row in enumerate(H):
        M[i][i] -= shift
        for j, v in row:
            M[i][j] += v
    neg = 0
    for k in range(n):
        p = M[k][k]
        if p == 0:
            raise RuntimeError('zero pivot')
        neg += p < 0
        for i in range(k + 1, n):
            f = M[i][k]
            if f:
                f /= p
                Mi, Mk = M[i], M[k]
                for j in range(k + 1, n):
                    if Mk[j]:
                        Mi[j] -= f * Mk[j]
    return neg


def ground_bracket(H, lo, hi, steps):
    """exact bracket lo < E0 < hi"""
    lo, hi = Fraction(lo), Fraction(hi)
    if negative_pivots(H, lo) != 0 or negative_pivots(H, hi) == 0:
        raise RuntimeError('bad initial bracket')
    for _ in range(steps):
        mid = (lo + hi) / 2
        if negative_pivots(H, mid):
            hi = mid
        else:
            lo = mid
    return lo, hi


def rayleigh(H, top, edge, steps):
    """exact Rayleigh quotient of an integer vector filtered with Chebyshev polynomials that are small on [edge, top], and the
    exact variance of H in that vector; the quotient is a rigorous upper bound of the ground-state energy of H"""
    def mul(v):
        return [sum(x * v[j] for j, x in row) for row in H]
    n = len(H)
    a = [1]
    for _ in range(n - 1):
        a.append((a[-1] * 1103515245 + 12345) % (1 << 31))
    a = [(x >> 8) - (1 << 22) for x in a]
    mid, half = top + edge, top - edge      # twice the centre, twice the half-width
    b = [(2 * x - mid * y) // half for x, y in zip(mul(a), a)]
    for _ in range(steps):
        a, b = b, [2 * (2 * x - mid * y) // half - z for x, y, z in zip(mul(b), b, a)]
    cut = max(0, max(abs(x) for x in b).bit_length() - 40)
    b = [x >> cut for x in b]
    h = mul(b)
    nn = sum(x * x for x in b)
    e = Fraction(sum(x * y for x, y in zip(b, h)), nn)
    return e, Fraction(sum(x * x for x in h), nn) - e * e


def grid_bonds(w, h):
    return {**{((y * w + x), (y * w + x + 1)): 1 for y in range(h) for x in range(w - 1)},
            **{((y * w + x), (y * w + x + w)): 1 for y in range(h - 1) for x in range(w)}}


def clusters(B, U):
    ok = True
    print('6. exact diagonalisation (integer matrices)')
    P = grid_bonds(2, 2)
    e = {}
    for n in (3, 4):
        e[n] = ground_bracket(cluster(4, P, 2, n - 2, U), -20, Fraction(-1, 7), 34)
        print('   open 2x2 plaquette, N = %d:                  E0 in (%s, %s)' % (n, dec(e[n][0]), dec(e[n][1])))
    up = (e[3][1] + e[4][1]) / 8
    print('   tiling the plane with N = 3 and N = 4 plaquettes: density 7/8, hence  e <= %s   (rigorous)' % dec(up))
    ok &= B < up
    q, var = rayleigh(cluster(8, grid_bonds(4, 2), 4, 3, U), 40, -4, 200)
    print('   tiling with open 4x2 clusters with 7 electrons:   density 7/8, hence  e <= %s   (rigorous; Rayleigh quotient, variance %s)' % (dec(q / 8), dec(var)))
    ok &= B < q / 8
    if not ok:
        raise RuntimeError('the lower bound exceeds a rigorous upper bound')
    print('   B lies below both rigorous upper bounds of the infinite system:      ok')
    # finite periodic clusters: not states of the infinite lattice, shown for comparison only
    site = {}
    for x in range(4):
        for y in range(4):
            site.setdefault(((x + y) % 4, (x - y) % 4), len(site))
    tilted = {}
    for x, y in itertools.product(range(4), repeat=2):
        for dx, dy in ((1, 0), (0, 1)):
            i, j = site[(x + y) % 4, (x - y) % 4], site[(x + dx + y + dy) % 4, (x + dx - y - dy) % 4]
            tilted[min(i, j), max(i, j)] = 1
    if (len(site), len(tilted)) != (8, 16):
        raise RuntimeError('tilted cluster')
    q, var = rayleigh(cluster(8, tilted, 4, 3, U), 40, -4, 200)
    print('   for comparison only (finite tori are not states of the infinite lattice and give no upper bound for it):')
    print('   8-site torus (2,2),(2,-2), N = 7:             E/N_s ~ %s  (Rayleigh quotient, variance %s)  %s B' % (dec(q / 8), dec(var), '>' if q / 8 > B else '<'))
    D = {b: 2 for b in P}
    f = [ground_bracket(cluster(4, D, 2, n - 2, U), -40, Fraction(-1, 7), 34) for n in (3, 4)]
    v = (f[0][0] + f[1][0]) / 8
    print('   2x2 torus with doubled bonds, N = 3 and 4:    mean E0/N_s = %s  %s B' % (dec(v), '>' if v > B else '<'))
    if v < B:
        print('   the last value is below B without contradiction: on this torus x+1 and x-1 are the same site, each bond counts twice,')
        print('   and the operators of the certificate do not fit on it; B is a statement about the infinite lattice only')


def main():
    path = sys.argv[1] if len(sys.argv) > 1 else CERT
    with open(path, 'rb') as f:
        blob = f.read()
    raw = gzip.decompress(blob)
    print('certificate  %s' % os.path.basename(path))
    print('sha256       %s (gz)' % hashlib.sha256(blob).hexdigest())
    print('             %s (json)' % hashlib.sha256(raw).hexdigest())
    c = parse(raw)
    need(c['U'] == 8 and c['density'] == DENSITY, 'U = 8 and density 7/8 expected')
    check_group(Rules)
    print('1. D4 has 8 elements, is closed; the convolution identity holds for A1 A2 B1 B2 E')
    check_invariance(Rules)
    print('2. spin flip, adjoint and point group act as symmetries; density and double occupancy identified from the CAR')
    n, w = check_operators(c, Rules)
    print('3. %d operator products and %d Ward identities confirmed by normal ordering of the fermion operators' % (n, w))
    engine = Engine()
    B, info = verify(c, CLAIM, engine)
    sizes = [len(b['cols']) for b in c['sectors'][0]]
    print('4. exact bound')
    print('   seed operators %d, blocks %d (%s in each of two sectors), each L L^T with positive pivots' % (
        len(c['seeds']), info['blocks'], ' '.join('%s:%d' % (b['irrep'], z) for b, z in zip(c['sectors'][0], sizes))))
    print('   operator classes %d, of which %d carry a rounding residual; total charge %s' % (info['classes'], info['nonzero'], dec(info['charge'], 18)))
    print('   mu = %s' % dec(info['mu']))
    print('   B  = %d / %d' % (B.numerator, B.denominator))
    print('      = %s...' % dec(B, 18))
    print('   B - (-867/1000)   = %s   (K = 7 bootstrap, floating point)' % dec(B - HAN))
    print('   B - (-5521/6250)  = %s   (physics0#31)' % dec(B - PREVIOUS))
    print('5. mutations')
    total = run_mutations(c, engine)
    need(total >= 40, 'too few mutations')
    print('   %d of %d mutations rejected' % (total, total))
    need(verify(c, CLAIM, engine)[0] == B and Engine().bound(c)[0] == B, 'the unmodified certificate must still pass')
    clusters(B, c['U'])
    print('PASS: energy per site of the 2D Hubbard model, t = 1, U = 8, n = 7/8:  e >= %d/%d > -0.86401 > -0.867' % (B.numerator, B.denominator))
    need(B > Fraction(-86401, 100000), 'rounded statement')


if __name__ == '__main__':
    try:
        main()
    except (RuntimeError, ValueError, KeyError, TypeError, IndexError, OSError) as e:
        print('FAIL: %s: %s' % (type(e).__name__, e))
        sys.exit(1)
