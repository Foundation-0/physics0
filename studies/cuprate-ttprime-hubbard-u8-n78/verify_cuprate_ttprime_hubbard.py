#!/usr/bin/env python3
"""Independent exact verifier: lower bounds for the energy per site of the doped t-t'-U Hubbard model on the infinite square lattice.

    H = -t sum_<ij>,s (c+_is c_js + h.c.) - t' sum_<<ij>>,s (c+_is c_js + h.c.) + U sum_i n_iu n_id ,
    t = 1, U = 8, density n = 7/8, t' = -1/5, -1/4, +1/5 and 0;  U = 0 dispersion  -2t(cos kx + cos ky) - 4t' cos kx cos ky.

Standard library only, integers and fractions only (no floating point anywhere), nothing imported from the search code.

What is verified.  For a site-pair list D = {(i1,j1),...,(ip,jp)} let
    E(D) = sum_{spins} c+_{i1 s1} .. c+_{ip sp} c_{jp sp} .. c_{j1 s1} .
A certificate consists of seed operators O_x = E(D_x) c_{r_x}, integer lower-triangular matrices L with positive pivots for the two
sectors O+ O and O O+ and the five irreducible representations of the point group D4 (= C4v), multipliers of linear (Ward)
identities, mu and the scale S.  It is checked, from the anticommutation relations upwards, that

    S * e  =  (sum of squares)  +  sum_w (multiplier)*(operator identity)  +  lam  +  mu * n  +  sum_D r_D <E(D)>

holds identically for the state averaged over translations, D4 and the adjoint, so that, because |<E(D)>| <= 2^p,

    e  >=  B  =  (lam + mu * 7/8 - sum_D 2^p |r_D|) / S .

usage: verify_cuprate_ttprime_hubbard.py [name ...]        names: tm1_5 tm1_4 tp1_5 t0 t0_80orbs   (default: all)
       verify_cuprate_ttprime_hubbard.py --file cert.json.gz name      check another file against the claim `name`
"""
import gzip
import hashlib
import itertools
import json
import multiprocessing
import os
import sys
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
DENSITY = Fraction(7, 8)
U = 8
WORKERS = 4
BASELINE = Fraction(-4178090731359259806605745, 4835703278458516698824704)      # exact bound of PR #33 for t' = 0

# name -> (t', certificate file, claimed exact bound)
CLAIMS = {
    'tm1_5': (Fraction(-1, 5), 'cert_tm1_5.json.gz',
          Fraction(-10269171417025832604750499, 12089258196146291747061760)),
    'tm1_4': (Fraction(-1, 4), 'cert_tm1_4.json.gz',
          Fraction(-8238762450893512026926083, 9671406556917033397649408)),
    'tp1_5': (Fraction(1, 5), 'cert_tp1_5.json.gz',
          Fraction(-269073466601664868292271, 302231454903657293676544)),
    't0': (Fraction(0, 1), 'cert_t0.json.gz',
          Fraction(-4138173705709097433413873, 4835703278458516698824704)),
    't0_80orbs': (Fraction(0, 1), 'cert_t0_80orbs.json.gz',
          Fraction(-4178090731359259806605745, 4835703278458516698824704)),
}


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
    shells = (((1, 0), (0, 1)), ((1, 1), (1, -1)))     # bonds per site: nearest neighbours (t), diagonal neighbours (t')
    signs = (-1, -1)        # both hopping terms enter the Hamiltonian with a minus sign
    repulsion = 1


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
FIELDS = {'model', 'tprime', 'U', 'density', 'scale', 'mu', 'orbits', 'sectors', 'ward'}


def no_float(s):
    raise Reject('floating-point number in the certificate')


def parse(raw):
    c = json.loads(raw, parse_float=no_float, parse_constant=no_float)
    need(isinstance(c, dict) and set(c) == FIELDS, 'fields')
    seeds = []
    for D, r in c['orbits']:
        need(all(len(z) == 4 for z in D) and len(r) == 2, 'seed format')
        seeds.append((tuple(((a, b), (p, q)) for a, b, p, q in D), tuple(r)))
    need(all(type(z) is int for D, r in seeds for z in itertools.chain(r, (w for i, j in D for w in i + j))), 'seed coordinates')
    sectors = [[dict(irrep=b['irrep'], cols=tuple(tuple(z) for z in b['cols']), L=tuple(tuple(int(z, 16) for z in row) for row in b['L']))
                for b in s] for s in c['sectors']]
    ward = []
    for flat, tr, w in c['ward']:
        need(len(flat) % 4 == 0 and all(type(z) is int for z in flat), 'Ward format')
        ward.append((tuple(((flat[i], flat[i + 1]), (flat[i + 2], flat[i + 3])) for i in range(0, len(flat), 4)), tuple(tr), int(w)))
    return dict(tprime=Fraction(*c['tprime']), U=c['U'], density=Fraction(*c['density']), scale=int(c['scale']), mu=int(c['mu']),
                seeds=tuple(seeds), sectors=sectors, ward=ward)


def ward_terms(D, tr):
    a, b, e = (D[t] for t in tr)
    rest = tuple(D[t] for t in range(len(D)) if t not in tr)
    return [((a[0], p), (b[0], q), (e[0], s)) + rest for p, q, s in itertools.permutations((a[1], b[1], e[1]))]


def hamiltonian(tprime, rep, rules):
    """the energy per site as a list of (coefficient, D), written down from the bonds of the model"""
    o = (0, 0)
    out = []
    for amplitude, sign, shell in zip((Fraction(1), tprime), rules.signs, rules.shells):
        for b in shell:
            out += [(sign * amplitude, ((o, b),)), (sign * amplitude, ((b, o),))]      # c+_0 c_b + c+_b c_0, summed over the spin
    return out + [(Fraction(rep * rules.repulsion, 2), ((o, o), (o, o)))]              # E(00,00) is twice the double occupancy


class Engine:
    """caches the operator products and the contribution of each block, so that a corrupted certificate costs little"""

    def __init__(self, rules=Rules):
        self.rules = rules
        self.cls = Classes(rules)
        self.products = {}
        self.blocks = {}

    def expand_product(self, sec, x, y, k):
        key = (sec, x, y, k)
        r = self.products.get(key)
        if r is None:
            acc = {}
            for v, D in product(sec, x, move_seed(self.rules.group[k], y), self.rules):
                add(acc, self.cls(D), v)
            r = self.products[key] = tuple(acc.items())
        return r

    def block(self, sec, irrep, cols, L, seeds):
        """sum over the operator classes of one block <v+ (L L^T) v>; L L^T is positive definite because the pivots are positive"""
        key = (sec, irrep, cols, L, seeds)
        r = self.blocks.get(key)
        if r is not None:
            return r
        rules = self.rules
        n = len(seeds)
        need(len(cols) == len(L) and len(set(cols)) == len(cols), 'columns')
        need(all(len(z) == 2 and 0 <= z[0] < n and 0 <= z[1] < 8 for z in cols), 'column range')
        for i, row in enumerate(L):
            need(len(row) == i + 1 and row[i] > 0, 'factor must be lower triangular with positive pivots')
            need(all(type(z) is int for z in row), 'factor entries must be integers')
        f = rules.irrep[irrep][0]
        # sum_k f(k) <(g X)+ (k h Y)> = sum_q f(g q h^-1) <X+ (q Y)>
        tab = {}
        for g, h in {(p[1], q[1]) for p in cols for q in cols}:
            tab[g, h] = [(k, t) for k, t in enumerate(f(gmul(gmul(rules.group[g], q), ginv(rules.group[h]))) for q in rules.group) if t]
        W = {}
        for i, (a, g) in enumerate(cols):
            for j in range(i + 1):
                d, h = cols[j]
                v = sum(map(int.__mul__, L[i], L[j])) * (1 if i == j else 2)
                w = W.setdefault((a, d), [0] * 8)
                for k, t in tab[g, h]:
                    w[k] += t * v
        r = {}
        for (a, d), w in W.items():
            for k in range(8):
                if w[k]:
                    for D, v in self.expand_product(sec, seeds[a], seeds[d], k):
                        r[D] = r.get(D, 0) + w[k] * v
        self.blocks[key] = r
        return r

    def bound(self, c):
        """the exact lower bound proved by the certificate c, with statistics"""
        rules = self.rules
        S = c['scale']
        seeds = c['seeds']
        need(type(S) is int and S > 0, 'scale')
        need(len(set(seeds)) == len(seeds), 'repeated seed')
        need([len(c['sectors']), sorted(b['irrep'] for s in c['sectors'] for b in s)] == [2, sorted(list(rules.irrep) * 2)], 'two sectors, five irreps each')
        need(len(set(rules.group)) == 8, 'group')
        r = {}
        for coefficient, D in hamiltonian(c['tprime'], c['U'], rules):
            v = coefficient * S
            need(v.denominator == 1, 'the scale must make the Hamiltonian integral')
            k = self.cls(D)
            r[k] = r.get(k, 0) + int(v)
        blocks = 0
        for sec, sector in enumerate(c['sectors']):
            for b in sector:
                blocks += 1
                for D, v in self.block(sec, b['irrep'], b['cols'], b['L'], seeds).items():
                    r[D] = r.get(D, 0) - v
        # linear identities: the sum over all permutations of three annihilation sites vanishes for two spin species
        for D, tr, w in c['ward']:
            need(len(tr) == 3 and len(set(tr)) == 3 and all(0 <= t < len(D) for t in tr), 'Ward triple')
            for F in ward_terms(D, tr):
                k = self.cls(F)
                r[k] = r.get(k, 0) - w
        lam = r.pop((), 0)
        rest_n = r.pop(self.cls((((0, 0), (0, 0)),)), 0) - c['mu']
        charge = 2 * abs(rest_n) + sum(abs(v) << len(D) for D, v in r.items())
        B = (lam + c['mu'] * c['density'] - charge) / S
        return B, dict(classes=len(r) + 2, charge=Fraction(charge, S), blocks=blocks, mu=Fraction(c['mu'], S), nonzero=sum(1 for v in r.values() if v))


def check_products(seeds, rules, first=0, step=1):
    """every operator product used, from the anticommutation relations; returns the number of products compared"""
    count = 0
    memo = {}
    pairs = ((sec, a, d, k) for sec in (0, 1) for a in range(len(seeds)) for d in range(a + 1) for k in range(8))
    for sec, a, d, k in itertools.islice(pairs, first, None, step):
        x, y = seeds[a], move_seed(rules.group[k], seeds[d])
        rhs = {}
        for v, D in product(sec, x, y, rules):
            e = memo.get(D)
            if e is None:
                e = memo[D] = expand(D, rules)
            for m, z in e.items():
                add(rhs, m, v * z)
        need(product_from_car(sec, x, y, rules) == rhs, 'product rule disagrees with the anticommutation relations')
        count += 1
    return count


def check_ward(c, rules):
    for D, tr, w in c['ward']:
        tot = {}
        for F in ward_terms(D, tr):
            for m, z in expand(F, rules).items():
                add(tot, m, z)
        need(not tot, 'Ward identity is not an operator identity')
    return len(c['ward'])


def check_model(rules):
    """the symmetries used to merge moments are symmetries of the Hamiltonian and of the class of operators"""
    o = (0, 0)
    full = []
    for shell, length in zip(rules.shells, (1, 2)):
        need(all(x * x + y * y == length for x, y in shell), 'bond length')
        bonds = {frozenset((o, b)) for x, y in shell for b in ((x, y), (-x, -y))}
        need(len(bonds) == 4, 'every site has four neighbours of each kind')
        full.append(bonds)
        for g in rules.group:
            need({frozenset(move(g, s) for s in b) for b in bonds} == bonds, 'the bonds are not invariant')
    need(rules.signs == (-1, -1) and rules.repulsion == 1, 'sign convention of the Hamiltonian')
    for D in (((o, o),), ((o, (1, 0)),), ((o, (1, 1)),), ((o, o), (o, o)), ((o, (1, 1)), ((1, 0), (0, 1)))):
        P = expand(D, rules)
        flip = {}
        for (cr, an), v in P.items():
            a, s = sort_sign(tuple((x, y, 1 - q) for x, y, q in cr), rules.sign)
            b, t = sort_sign(tuple((x, y, 1 - q) for x, y, q in an), rules.sign)
            add(flip, (a, b), v * s * t)
        need(flip == P, 'E(D) is not invariant under spin flip')
        need(dagger(P, rules) == expand(turn(D), rules), 'adjoint')
        need(expand(D[::-1], rules) == P, 'order of the pairs')
    # E(ij) is the hopping operator, E(ii) the density and E(ii,ii) twice the double occupancy
    up, dn = o + (0,), o + (1,)
    need(expand(((o, o),), rules) == {((up,), (up,)): 1, ((dn,), (dn,)): 1}, 'density')
    for b in ((1, 0), (1, 1)):
        need(expand(((o, b),), rules) == {((o + (s,),), (b + (s,),)): 1 for s in (0, 1)}, 'hopping')
    docc = poly_mul({((up,), (up,)): 1}, {((dn,), (dn,)): 1}, rules)
    need(expand(((o, o), (o, o)), rules) == {m: 2 * v for m, v in docc.items()}, 'double occupancy')


def verify(c, claim, engine):
    B, info = engine.bound(c)
    if B != claim:
        d = B - claim
        small = abs(d) * 10 ** 15 < 1
        raise Reject('proves %s, %s the claim by %s' % (dec(B, 15), 'below' if d < 0 else 'above', '%s / %s' % (abs(d).numerator, abs(d).denominator) if small else dec(abs(d), 15)))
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
    return alter_block(c, sec, b, L=tuple(map(tuple, L)))


def alter_ward(c, k, new):
    w = list(c['ward'])
    w[k:k + 1] = [new] if new else []
    return alter(c, ward=w)


def alter_seed(c, k, f):
    s = list(c['seeds'])
    s[k] = f(*s[k])
    return alter(c, seeds=tuple(s))


def largest(L):
    """position of the largest off-diagonal entry"""
    return max(((i, j) for i in range(len(L)) for j in range(i)), key=lambda p: abs(L[p[0]][p[1]]))


def mutations(c, claim):
    """list of (name, certificate, claim, rules); every one of them must be rejected"""
    out = []

    def m(name, d=c, q=claim, rules=Rules):
        out.append((name, d, q, rules))
    m('claim: B + 2^-30', q=claim + Fraction(1, 1 << 30))
    m('claim: B + 10^-12', q=claim + Fraction(1, 10 ** 12))
    m('claim: B + one unit of the numerator', q=claim + Fraction(1, claim.denominator))
    m('claim: B with the sign lost', q=-claim)
    tp = c['tprime']
    if tp:
        m("model: sign of t' flipped", alter(c, tprime=-tp))
        m("model: t' = 0, all diagonal bonds dropped", alter(c, tprime=Fraction(0)))
        m("model: t' halved (one of the two diagonals dropped)", alter(c, tprime=tp / 2 if (tp / 2 * 4 * c['scale']).denominator == 1 else Fraction(0)))
    else:
        m("model: t' = 1/4", alter(c, tprime=Fraction(1, 4)))
        m("model: t' = -1/4", alter(c, tprime=Fraction(-1, 4)))
    A, D_ = Rules.shells
    m("model: h.c. sign, + t' instead of - t'", rules=with_rules(signs=(-1, 1)))
    m('model: + t instead of - t', rules=with_rules(signs=(1, -1)))
    m('model: attractive U', rules=with_rules(repulsion=-1))
    m('model: one diagonal bond direction dropped', rules=with_rules(shells=(A, D_[:1])))
    m('model: diagonal bonds replaced by (2,0), (0,2)', rules=with_rules(shells=(A, ((2, 0), (0, 2)))))
    m('model: one diagonal replaced by a knight move', rules=with_rules(shells=(A, ((1, 1), (2, 1)))))
    m('data: U = 6', alter(c, U=6))
    m('data: U = 10', alter(c, U=10))
    m('data: density 9/8 (electron doping)', alter(c, density=Fraction(9, 8)))
    m('data: density 1', alter(c, density=Fraction(1)))
    m('data: density 9/10', alter(c, density=Fraction(9, 10)))
    m('data: mu + 1', alter(c, mu=c['mu'] + 1))
    m('data: sign of mu', alter(c, mu=-c['mu']))
    m('data: scale halved', alter(c, scale=c['scale'] // 2))
    m('data: scale doubled', alter(c, scale=c['scale'] * 2))
    for sec in (0, 1):
        for b in range(5):
            i, j = largest(c['sectors'][sec][b]['L'])
            m('sector %d block %s: sign of L[%d][%d]' % (sec, c['sectors'][sec][b]['irrep'], i, j), alter_L(c, sec, b, i, j, int.__neg__))
    L = c['sectors'][0][0]['L']
    m('L: last unit of one entry', alter_L(c, 0, 0, 5, 2, lambda v: v + 1))
    m('L: last unit of one pivot', alter_L(c, 0, 0, 5, 5, lambda v: v + 1))
    m('L: negative pivot', alter_L(c, 1, 2, 7, 7, int.__neg__))
    m('L: zero pivot', alter_L(c, 0, 4, 3, 3, lambda v: 0))
    m('L: one row removed', alter_block(c, 0, 0, L=L[:-1]))
    m('L: one row too short', alter_block(c, 0, 0, L=L[:-1] + (L[-1][1:],)))
    k = c['sectors'][0][0]['cols']
    m('blocks: one column relabelled', alter_block(c, 0, 0, cols=(k[1],) + k[1:]))
    m('blocks: two columns exchanged', alter_block(c, 0, 0, cols=(k[1], k[0]) + k[2:]))
    k = c['sectors'][0][4]['cols']
    m('blocks: group label of an E column', alter_block(c, 0, 4, cols=((k[0][0], 2),) + k[1:]))
    s0, s1 = c['sectors']
    m('blocks: the two sectors exchanged', alter(c, sectors=[s1, s0]))
    names = [b['irrep'] for b in s0]
    x, y = names.index('B1'), names.index('B2')
    m('blocks: labels B1 and B2 exchanged', alter_block(alter_block(c, 0, x, irrep='B2'), 0, y, irrep='B1'))
    m('blocks: one block dropped', alter(c, sectors=[s0[1:], s1]))
    big = max(range(len(c['ward'])), key=lambda q: abs(c['ward'][q][2]))
    D, tr, w = c['ward'][big]
    m('Ward: sign of the largest multiplier', alter_ward(c, big, (D, tr, -w)))
    m('Ward: multiplier + 1', alter_ward(c, big, (D, tr, w + 1)))
    m('Ward: one identity dropped', alter_ward(c, big, None))
    m('Ward: all identities dropped', alter(c, ward=[]))
    m('Ward: one site moved', alter_ward(c, big, (((D[0][0], (D[0][1][0] + 1, D[0][1][1])),) + D[1:], tr, w)))
    m('Ward: repeated index in the triple', alter_ward(c, big, (D, (tr[0], tr[1], tr[1]), w)))
    m('Ward: index out of range', alter_ward(c, big, (D, (tr[0], tr[1], len(D)), w)))
    m('orbits: last one dropped', alter(c, seeds=c['seeds'][:-1]))
    m('orbits: one duplicated over another', alter(c, seeds=c['seeds'][:-1] + c['seeds'][:1]))
    k = next(i for i, (D, r) in enumerate(c['seeds']) if len(D) == 1 and turn(D) != D)
    m('orbits: annihilator of one seed moved', alter_seed(c, k, lambda D, r: (D, (r[0] + 1, r[1]))))
    m('orbits: the pair of one seed reversed', alter_seed(c, k, lambda D, r: (turn(D), r)))
    m('orbits: two seeds exchanged', alter(c, seeds=(c['seeds'][1], c['seeds'][0]) + c['seeds'][2:]))
    m('CAR: operators commute instead of anticommuting', rules=with_rules(sign=1))
    m('CAR: {c, c+} = 0', rules=with_rules(contraction=0))
    m('CAR: {c, c+} = 2', rules=with_rules(contraction=2))
    m('CAR: {c, c+} = -1', rules=with_rules(contraction=-1))
    m('spin: one species only', rules=with_rules(spins=(0,)))
    m('spin: relative sign between the species', rules=with_rules(weight=(1, -1)))
    m('spin: anticommutator summed over one species', rules=with_rules(double=1))
    m('product: sign of the exchange term', rules=with_rules(exchange=1))
    m('product: no contractions', rules=with_rules(depth=0))
    m('product: at most one contraction', rules=with_rules(depth=1))
    G = NUMBERING
    m('group: one element repeated', rules=with_rules(group=G[:7] + G[:1]))
    m('group: a shear instead of a reflection', rules=with_rules(group=G[:7] + ((1, 1, 0, 1),)))
    m('group: two elements exchanged in the numbering', rules=with_rules(group=(G[0], G[2], G[1]) + G[3:]))
    bad = dict(IRREP)
    bad['B1'] = (lambda g: diag(g) if g != G[1] else 1, 1)
    m('irreps: one wrong character of B1', rules=with_rules(irrep=bad))
    bad = dict(IRREP)
    bad['E'] = (lambda g: 2 * g[0], 2)
    m('irreps: E not normalised', rules=with_rules(irrep=bad))
    return out


def everything(c, claim, rules, engine, step):
    check_group(rules)
    check_model(rules)
    if step:
        check_products(c['seeds'], rules, 0, step)
        check_ward(c, rules)
    return verify(c, claim, engine)


# --------------------------------------------------------------------------------- exact diagonalisation of small clusters
def cluster(n, bonds, nup, ndn, rep):
    """rows of the integer matrix sum_bonds -a (c+_i c_j + h.c.) + rep * (double occupancies) in the sector (nup, ndn); bonds = {(i, j): a}"""
    def states(k):
        return [sum(1 << i for i in t) for t in itertools.combinations(range(n), k)]

    def hops(basis):
        pos = {m: i for i, m in enumerate(basis)}
        out = []
        for m in basis:
            row = []
            for (i, j), a in bonds.items():
                for p, q in ((i, j), (j, i)):
                    if m >> p & 1 and not m >> q & 1:
                        between = (m >> min(p, q) + 1) & ((1 << abs(p - q) - 1) - 1)
                        row.append((pos[m ^ 1 << p ^ 1 << q], a if bin(between).count('1') % 2 else -a))
            out.append(row)
        return out
    A, B = states(nup), states(ndn)
    ha, hb = hops(A), hops(B)
    m = len(B)
    return [[(a * m + b, rep * bin(A[a] & B[b]).count('1'))] + [(z * m + b, v) for z, v in ha[a]] + [(a * m + z, v) for z, v in hb[b]]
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
        need(p != 0, 'zero pivot')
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
    need(negative_pivots(H, lo) == 0 and negative_pivots(H, hi) > 0, 'bad initial bracket')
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
        return [sum([x * v[j] for j, x in row]) for row in H]
    a = [1]
    for _ in range(len(H) - 1):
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


def grid_bonds(w, h, tp):
    """open w x h cluster, amplitudes multiplied by the denominator of t'"""
    out = {}
    for y in range(h):
        for x in range(w):
            for dx, dy, a in ((1, 0, tp.denominator), (0, 1, tp.denominator), (1, 1, tp.numerator), (-1, 1, tp.numerator)):
                if 0 <= x + dx < w and y + dy < h and a:
                    out[y * w + x, (y + dy) * w + x + dx] = a
    return out


def upper_bounds(tp):
    """rigorous upper bounds for the infinite lattice: open clusters with fixed electron numbers tile the plane; hopping between
    clusters has expectation value zero, and averaging over translations keeps energy and density"""
    q = tp.denominator
    P = grid_bonds(2, 2, tp)
    need(len(P) == (6 if tp else 4), 'plaquette')
    e = {n: tuple(x / q for x in ground_bracket(cluster(4, P, 2, n - 2, U * q), -20 * q, Fraction(-q, 7), 34)) for n in (3, 4)}
    O_ = grid_bonds(4, 2, tp)
    need(len(O_) == (16 if tp else 10), 'open 4x2 cluster')
    r, var = rayleigh(cluster(8, O_, 4, 3, U * q), 40 * q, -4 * q, 160)
    return e, (e[3][1] + e[4][1]) / 8, r / q / 8, var / q / q


# ------------------------------------------------------------------------------------------------------------------ driver
JOB = {}


def work(task):
    """one independent piece of the verification; returns plain data, or the reason of a failure"""
    kind = task[0]
    try:
        if kind == 'products':
            return check_products(JOB['seeds'][task[1]], Rules, task[2], task[3])
        if kind == 'upper':
            return upper_bounds(task[1])
        if kind == 'bound':
            c = JOB['certs'][task[1]]
            check_ward(c, Rules)
            return verify(c, CLAIMS[task[1]][2], Engine())
        if kind == 'mutations':
            c = JOB['certs'][task[1]]
            claim = CLAIMS[task[1]][2]
            engine = Engine()
            out = []
            for i, (name, d, q, rules) in enumerate(mutations(c, claim)):
                if i % task[3] == task[2]:
                    own = rules is not Rules
                    try:
                        everything(d, q, rules, Engine(rules) if own else engine, 101 if own else 0)
                    except Reject as e:
                        out.append((i, name, str(e)))
                    else:
                        out.append((i, name, None))
            need(verify(c, claim, engine)[0] == claim, 'the unmodified certificate must still pass')
            return out
        raise RuntimeError('unknown task')
    except (RuntimeError, ValueError, KeyError, TypeError, IndexError) as e:
        return 'FAILED %s: %s' % (type(e).__name__, e)


def main(argv):
    names, files = [], {}
    while argv:
        if argv[0] == '--file' and len(argv) >= 3 and argv[2] in CLAIMS:
            files[argv[2]] = argv[1]
            names.append(argv[2])
            argv = argv[3:]
        elif argv[0] in CLAIMS:
            names.append(argv[0])
            argv = argv[1:]
        else:
            raise RuntimeError('unknown argument ' + argv[0])
    names = names or list(CLAIMS)
    check_group(Rules)
    print('1. D4 has 8 elements, is closed; the convolution identity holds for A1 A2 B1 B2 E')
    check_model(Rules)
    print("2. nearest-neighbour and diagonal bonds are invariant; hopping, density and double occupancy identified from the CAR")
    certs = {}
    for name in names:
        path = files.get(name, os.path.join(HERE, CLAIMS[name][1]))
        with open(path, 'rb') as f:
            blob = f.read()
        raw = gzip.decompress(blob)
        c = certs[name] = parse(raw)
        need(c['tprime'] == CLAIMS[name][0] and c['U'] == U and c['density'] == DENSITY, "t', U = 8 and density 7/8 expected")
        need(len(blob) <= 500000, 'certificate larger than 500 kB')
        print('   %-10s t\' = %5s  %s  %6d bytes  sha256 %s' % (name, c['tprime'], os.path.basename(path), len(blob), hashlib.sha256(blob).hexdigest()))
    families = {}
    for name in names:
        families.setdefault(certs[name]['seeds'], []).append(name)
    JOB['certs'], JOB['seeds'] = certs, list(families)
    pieces, shards = 8, 3
    tasks = [('products', i, k, pieces) for i in range(len(families)) for k in range(pieces)]
    tasks += [('mutations', name, k, shards) for name in names for k in range(shards)]
    tasks += [('bound', name) for name in names]
    tps = sorted({certs[name]['tprime'] for name in names} | ({Fraction(1, 5), Fraction(-1, 5)} if Fraction(-1, 5) in {certs[n]['tprime'] for n in names} else set()))
    tasks += [('upper', tp) for tp in tps]
    with multiprocessing.get_context('fork').Pool(WORKERS) as pool:
        result = dict(zip(tasks, pool.map(work, tasks, chunksize=1)))
    for t, r in result.items():
        need(not isinstance(r, str), '%s: %s' % (' '.join(str(z) for z in t), r))
    print('3. operator products by normal ordering of the fermion operators')
    for i, (seeds, members) in enumerate(families.items()):
        n = sum(result['products', i, k, pieces] for k in range(pieces))
        need(n == 8 * len(seeds) * (len(seeds) + 1), 'number of products')
        print('   %d seed operators, %d products confirmed: %s' % (len(seeds), n, ' '.join(members)))
    print('4. exact bounds')
    for name in names:
        c = certs[name]
        B, info = result['bound', name]
        print("   %s: t' = %s, U = 8, n = 7/8" % (name, c['tprime']))
        print('      blocks %d (%s in each sector), every factor with positive integer pivots; %d Ward identities confirmed' % (
            info['blocks'], ' '.join('%s:%d' % (b['irrep'], len(b['cols'])) for b in c['sectors'][0]), len(c['ward'])))
        print('      operator classes %d, of which %d carry a rounding residual; total charge %s; mu = %s' % (
            info['classes'], info['nonzero'], dec(info['charge'], 18), dec(info['mu'])))
        print('      e >= %d / %d' % (B.numerator, B.denominator))
        print('         = %s...' % dec(B, 18))
    print('5. mutations')
    total = 0
    for name in names:
        rows = sorted(z for k in range(shards) for z in result['mutations', name, k, shards])
        need([z[0] for z in rows] == list(range(len(rows))) and len(rows) >= 60, 'mutation list')
        for i, what, why in rows:
            need(why is not None, 'mutation accepted: ' + what)
            print('   %-10s %2d  %-52s rejected: %s' % (name, i + 1, what, why))
        print('   %s: %d of %d mutations rejected' % (name, len(rows), len(rows)))
        total += len(rows)
    print('6. rigorous upper bounds from open clusters with density 7/8 (exact integer matrices)')
    for tp in tps:
        e, tile, big, var = result['upper', tp]
        print("   t' = %5s  open 2x2: E0(N=3) in (%s, %s), E0(N=4) in (%s, %s)" % (tp, dec(e[3][0]), dec(e[3][1]), dec(e[4][0]), dec(e[4][1])))
        print('               e <= %s (2x2, N = 3 and 4 mixed)    e <= %s (4x2, N = 7; variance %s)' % (dec(tile), dec(big), dec(var)))
        for name in names:
            if certs[name]['tprime'] == tp:
                B = CLAIMS[name][2]
                need(B < tile and B < big, 'the lower bound exceeds a rigorous upper bound')
                print('               %s: %s <= e <= %s' % (name, dec(B), dec(min(tile, big))))
    if Fraction(1, 5) in tps and Fraction(-1, 5) in tps:
        a, b = result['upper', Fraction(-1, 5)][0][3], result['upper', Fraction(1, 5)][0][3]
        need(b[1] < a[0], 'asymmetry')
        print("   particle-hole asymmetry on the open 2x2 cluster, N = 3: E0(t'=1/5) < %s < %s < E0(t'=-1/5)" % (dec(b[1]), dec(a[0])))
    for name in names:
        if certs[name]['tprime'] == 0:
            need(CLAIMS[name][2] >= BASELINE, "t' = 0 must recover the PR #33 bound")
            print("7. %s: t' = 0 bound minus PR #33 bound = %s" % (name, dec(CLAIMS[name][2] - BASELINE)))
    print('PASS: %d certificates, %d mutations rejected' % (len(names), total))
    for name in names:
        print("   e(t'=%s, U=8, n=7/8) >= %d/%d" % (CLAIMS[name][0], CLAIMS[name][2].numerator, CLAIMS[name][2].denominator))


if __name__ == '__main__':
    try:
        main(sys.argv[1:])
    except (RuntimeError, ValueError, KeyError, TypeError, IndexError, OSError) as e:
        print('FAIL: %s: %s' % (type(e).__name__, e))
        sys.exit(1)
