#!/usr/bin/env python3
"""Independent exact verifier: a lower bound for the energy per site of the half-filled Hubbard model on the infinite square lattice.

    h_std = -t sum_<ij>,s (c+_is c_js + h.c.) + U sum_i n_iu n_id                       t = 1, U = 8, density n = 1
    h_PH  = -t sum_<ij>,s (c+_is c_js + h.c.) + U sum_i (n_iu - 1/2)(n_id - 1/2)        = h_std - U n/2 + U/4 = h_std - 2 per site at n = 1

Standard library only, integers and fractions only (no floating point anywhere), nothing imported from the search code.

What is verified.  For a site-pair list D = {(i1,j1),...,(ip,jp)} let
    E(D) = sum_{spins} c+_{i1 s1} .. c+_{ip sp} c_{jp sp} .. c_{j1 s1} .
A certificate consists of operators O = E(D) c_r and spin-triplet operators T_ab = c+_{i a} E(D) c_{j b} (traceless in the spins a, b),
integer lower-triangular matrices L with positive pivots for the three sectors O+ O, O O+, T+ T and the five irreducible
representations of the point group D4, multipliers of linear (Pauli) identities, mu and the scale S.  It is checked, from the
anticommutation relations upwards, that

    S * h_std  =  (sum of squares)  +  sum_w (multiplier)*(operator identity)  +  lam  +  mu * n  +  sum_D r_D E(D)

holds identically after averaging over translations, D4 and the adjoint, so that, because |<E(D)>| <= 2^p,

    e  >=  B  =  (lam + mu - sum_D 2^p |r_D|) / S       in every translation-invariant state with one electron per site.

Neither particle-hole symmetry nor SO(4) is assumed of the state.  All identities live in windows of side w (printed), hence they hold
verbatim on every periodic L x L torus with L >= w, even or odd, and in the infinite lattice.

usage: verify_halffilled_hubbard.py [--file cert.json.gz]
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
CERT = 'cert_halffilled_u8.json.gz'
CLAIM = Fraction(-41933872420224234341557, 75557863725914323419136)
U = 8
DENSITY = Fraction(1)
SHIFT = Fraction(2)                      # h_std - h_PH per site at n = 1, that is U/2 - U/4
HAN = Fraction(-565, 1000)               # Han, arXiv:2006.06002, Table 2, K = 7 (floating point)
AFQMC = Fraction(-5247, 10000)           # LeBlanc et al., PRX 5, 041041
WORKERS = 4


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
    """an operator is (D, r) or, for the triplet kind, (D, (i, j)) with sites r, i, j"""
    r = seed[1]
    return (tuple((move(g, i), move(g, j)) for i, j in seed[0]), (move(g, r[0]), move(g, r[1])) if type(r[0]) is tuple else move(g, r))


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
    triplet = (4, -2, -1)   # contraction, exchange and trace term of the triplet products
    bonds = ((1, 0), (0, 1))        # bonds per site
    hopping = -1            # the hopping enters the Hamiltonian with a minus sign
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
    """sum_s O_xs+ O_ys (sec 0), sum_s O_xs O_ys+ (sec 1) or sum_a T_xa+ T_ya (sec 2) as a list of (coefficient, D)"""
    if sec == 2:
        (D, (i, j)), (F, (k, l)) = x, y
        a, b, c = rules.triplet
        out = [(a, d + ((j, l),)) for d in wick(turn(D), F, rules.depth)] if i == k else []
        out += [(b, d + ((j, l),)) for m in wick(turn(D), ((k, i),), rules.depth) for d in wick(m, F, rules.depth)]
        return out + [(c, d) for d in wick(((j, i),) + turn(D), ((k, l),) + F, rules.depth)]
    (D, r), (F, q) = x, y
    if sec == 0:
        return [(1, d + ((r, q),)) for d in wick(turn(D), F, rules.depth)]
    out = [(rules.double, d) for d in wick(D, turn(F), rules.depth)] if r == q else []
    return out + [(rules.exchange, d) for m in wick(D, ((q, r),), rules.depth) for d in wick(m, turn(F), rules.depth)]


def product_from_car(sec, x, y, rules):
    """the same operator from the anticommutation relations alone"""
    out = {}
    if sec == 2:
        def comp(z, a, b):
            (D, (i, j)) = z
            return poly_mul(poly_mul({((i + (a,),), ()): 1}, expand(D, rules), rules), {((), (j + (b,),)): 1}, rules)
        for f, terms in ((2, ((0, 1, 1),)), (2, ((1, 0, 1),)), (1, ((0, 0, 1), (1, 1, -1)))):
            X, Y = {}, {}
            for a, b, v in terms:
                for m, w in comp(x, a, b).items():
                    add(X, m, v * w)
                for m, w in comp(y, a, b).items():
                    add(Y, m, v * w)
            for m, v in poly_mul(dagger(X, rules), Y, rules).items():
                add(out, m, f * v)
        return out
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
FIELDS = {'model', 'U', 'density', 'scale', 'mu', 'orbits', 'triplets', 'sectors', 'ward'}


def no_float(s):
    raise Reject('floating-point number in the certificate')


def pairs_of(rows):
    need(all(len(z) == 4 and all(type(w) is int for w in z) for z in rows), 'pair format')
    return tuple(((a, b), (p, q)) for a, b, p, q in rows)


def parse(raw):
    c = json.loads(raw, parse_float=no_float, parse_constant=no_float)
    need(isinstance(c, dict) and set(c) == FIELDS, 'fields')
    seeds = []
    for D, r in c['orbits']:
        need(len(r) == 2 and all(type(z) is int for z in r), 'seed format')
        seeds.append((pairs_of(D), tuple(r)))
    triplets = []
    for D in c['triplets']:
        D = pairs_of(D)
        triplets.append((D[1:], D[0]))
    sectors = [[dict(irrep=b['irrep'], cols=tuple(tuple(z) for z in b['cols']), L=tuple(tuple(int(z, 16) for z in row) for row in b['L']))
                for b in s] for s in c['sectors']]
    ward = []
    for flat, tr, w in c['ward']:
        need(len(flat) % 4 == 0 and all(type(z) is int for z in flat), 'Ward format')
        ward.append((tuple(((flat[i], flat[i + 1]), (flat[i + 2], flat[i + 3])) for i in range(0, len(flat), 4)), tuple(tr), int(w)))
    return dict(U=c['U'], density=Fraction(*c['density']), scale=int(c['scale']), mu=int(c['mu']), seeds=tuple(seeds), triplets=tuple(triplets),
                sectors=sectors, ward=ward)


def ward_terms(D, tr):
    a, b, e = (D[t] for t in tr)
    rest = tuple(D[t] for t in range(len(D)) if t not in tr)
    return [((a[0], p), (b[0], q), (e[0], s)) + rest for p, q, s in itertools.permutations((a[1], b[1], e[1]))]


def hamiltonian(rep, rules):
    """the energy per site as a list of (coefficient, D), written down from the bonds of the model"""
    o = (0, 0)
    out = []
    for b in rules.bonds:
        out += [(Fraction(rules.hopping), ((o, b),)), (Fraction(rules.hopping), ((b, o),))]      # c+_0 c_b + c+_b c_0, summed over the spin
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
        triplets = c['triplets']
        need(len(set(seeds)) == len(seeds) and len(set(triplets)) == len(triplets), 'repeated seed')
        need([len(c['sectors']), sorted(b['irrep'] for s in c['sectors'] for b in s)] == [3, sorted(list(rules.irrep) * 3)], 'three sectors, five irreps each')
        need(len(set(rules.group)) == 8, 'group')
        r = {}
        for coefficient, D in hamiltonian(c['U'], rules):
            v = coefficient * S
            need(v.denominator == 1, 'the scale must make the Hamiltonian integral')
            k = self.cls(D)
            r[k] = r.get(k, 0) + int(v)
        blocks = 0
        for sec, sector in enumerate(c['sectors']):
            for b in sector:
                blocks += 1
                for D, v in self.block(sec, b['irrep'], b['cols'], b['L'], triplets if sec == 2 else seeds).items():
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


def product_list(seeds, triplets):
    return [(sec, a, d, k) for sec in (0, 1, 2) for a in range(len(triplets if sec == 2 else seeds)) for d in range(a + 1) for k in range(8)]


def window(c, rules):
    """side of the smallest square window that contains, up to translation, every product and every linear identity"""
    w = 1

    def side(sites):
        return 1 + max(max(s[q] for s in sites) - min(s[q] for s in sites) for q in (0, 1))

    def sites(z):
        return [s for p in z[0] for s in p] + (list(z[1]) if type(z[1][0]) is tuple else [z[1]])
    for sec, a, d, k in product_list(c['seeds'], c['triplets']):
        s = c['triplets'] if sec == 2 else c['seeds']
        w = max(w, side(sites(s[a]) + sites(move_seed(rules.group[k], s[d]))))
    for D, tr, m in c['ward']:
        w = max(w, side([s for p in D for s in p]))
    return w


def check_products(seeds, triplets, rules, first=0, step=1):
    """every operator product used, from the anticommutation relations; returns the number of products compared"""
    count = 0
    memo = {}
    for sec, a, d, k in product_list(seeds, triplets)[first::step]:
        s = triplets if sec == 2 else seeds
        x, y = s[a], move_seed(rules.group[k], s[d])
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
    need(all(x * x + y * y == 1 for x, y in rules.bonds), 'bond length')
    bonds = {frozenset((o, b)) for x, y in rules.bonds for b in ((x, y), (-x, -y))}
    need(len(bonds) == 4, 'every site has four neighbours')
    for g in rules.group:
        need({frozenset(move(g, s) for s in b) for b in bonds} == bonds, 'the bonds are not invariant')
    need(rules.hopping == -1 and rules.repulsion == 1, 'sign convention of the Hamiltonian')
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
    # E(ij) is the hopping operator, E(ii) the density and E(ii,ii) twice the double occupancy
    up, dn = o + (0,), o + (1,)
    density = expand(((o, o),), rules)
    need(density == {((up,), (up,)): 1, ((dn,), (dn,)): 1}, 'density')
    need(expand(((o, (1, 0)),), rules) == {((o + (s,),), ((1, 0, s),)): 1 for s in (0, 1)}, 'hopping')
    docc = poly_mul({((up,), (up,)): 1}, {((dn,), (dn,)): 1}, rules)
    need(expand(((o, o), (o, o)), rules) == {m: 2 * v for m, v in docc.items()}, 'double occupancy')
    # U (n_up - 1/2)(n_dn - 1/2) = U n_up n_dn - (U/2)(n_up + n_dn) + U/4 as operators, hence the shift at density one
    half = Fraction(1, 2)
    shifted = poly_mul({((up,), (up,)): Fraction(1), ((), ()): -half}, {((dn,), (dn,)): Fraction(1), ((), ()): -half}, rules)
    rhs = {m: Fraction(v) for m, v in docc.items()}
    for m, v in density.items():
        add(rhs, m, -half * v)
    add(rhs, ((), ()), half * half)
    need(shifted == rhs and U * half * DENSITY - U * half * half == SHIFT, 'shift between the two conventions')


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
    m('claim: B + 10^-6', q=claim + Fraction(1, 10 ** 6))
    m('claim: B + 10^-12', q=claim + Fraction(1, 10 ** 12))
    m('claim: B + one unit of the numerator', q=claim + Fraction(1, claim.denominator))
    m('claim: B with the sign lost', q=-claim)
    m('convention: B + 2 claimed for h_std (U/4 with the wrong sign)', q=claim + 2)
    m('convention: shift U/2 instead of U/4', q=claim - 2)
    m('model: + t instead of - t', rules=with_rules(hopping=1))
    m('model: attractive U', rules=with_rules(repulsion=-1))
    m('model: one bond direction dropped', rules=with_rules(bonds=((1, 0),)))
    m('model: diagonal bonds', rules=with_rules(bonds=((1, 1), (1, -1))))
    m('data: U = 6', alter(c, U=6))
    m('data: U = 10', alter(c, U=10))
    m('data: density 7/8', alter(c, density=Fraction(7, 8)))
    m('data: density 9/8', alter(c, density=Fraction(9, 8)))
    m('data: mu + 1 (last unit) at density 7/8', alter(c, mu=c['mu'] + 1, density=Fraction(7, 8)))
    m('data: sign of mu', alter(c, mu=-c['mu']))
    m('data: scale halved', alter(c, scale=c['scale'] // 2))
    m('data: scale doubled', alter(c, scale=c['scale'] * 2))
    for sec in (0, 1, 2):
        for b in range(5):
            i, j = largest(c['sectors'][sec][b]['L'])
            m('sector %d block %s: sign of L[%d][%d]' % (sec, c['sectors'][sec][b]['irrep'], i, j), alter_L(c, sec, b, i, j, int.__neg__))
    L = c['sectors'][0][0]['L']
    m('L: last unit of one entry', alter_L(c, 0, 0, 5, 2, lambda v: v + 1))
    m('L: last unit of one pivot', alter_L(c, 0, 0, 5, 5, lambda v: v + 1))
    m('L: last unit of one triplet entry', alter_L(c, 2, 0, 5, 2, lambda v: v + 1))
    m('L: negative pivot', alter_L(c, 1, 2, 7, 7, int.__neg__))
    m('L: negative triplet pivot', alter_L(c, 2, 0, 4, 4, int.__neg__))
    m('L: zero pivot', alter_L(c, 0, 4, 3, 3, lambda v: 0))
    m('L: one row removed', alter_block(c, 0, 0, L=L[:-1]))
    m('L: one row too short', alter_block(c, 0, 0, L=L[:-1] + (L[-1][1:],)))
    k = c['sectors'][0][0]['cols']
    m('blocks: one column relabelled', alter_block(c, 0, 0, cols=(k[1],) + k[1:]))
    m('blocks: two columns exchanged', alter_block(c, 0, 0, cols=(k[1], k[0]) + k[2:]))
    k = c['sectors'][0][4]['cols']
    m('blocks: group label of an E column', alter_block(c, 0, 4, cols=((k[0][0], 2),) + k[1:]))
    s0, s1, s2 = c['sectors']
    m('blocks: the sectors O+O and OO+ exchanged', alter(c, sectors=[s1, s0, s2]))
    names = [b['irrep'] for b in s0]
    x, y = names.index('B1'), names.index('B2')
    m('blocks: labels B1 and B2 exchanged', alter_block(alter_block(c, 0, x, irrep='B2'), 0, y, irrep='B1'))
    m('blocks: one block dropped', alter(c, sectors=[s0[1:], s1, s2]))
    m('blocks: triplet sector dropped', alter(c, sectors=[s0, s1]))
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
    t = c['triplets']
    m('triplets: two seeds exchanged', alter(c, triplets=(t[1], t[0]) + t[2:]))
    k = next(i for i, (D, (a, b)) in enumerate(t) if D and D[0][0] != a)
    m('triplets: the spin matrix on another pair', alter(c, triplets=t[:k] + (((t[k][1],) + t[k][0][1:], t[k][0][0]),) + t[k + 1:]))
    m('CAR: operators commute instead of anticommuting', rules=with_rules(sign=1))
    m('CAR: {c, c+} = 0', rules=with_rules(contraction=0))
    m('CAR: {c, c+} = 2', rules=with_rules(contraction=2))
    m('CAR: {c, c+} = -1', rules=with_rules(contraction=-1))
    m('spin: one species only', rules=with_rules(spins=(0,)))
    m('spin: relative sign between the species', rules=with_rules(weight=(1, -1)))
    m('spin: anticommutator summed over one species', rules=with_rules(double=1))
    m('product: sign of the exchange term', rules=with_rules(exchange=1))
    m('product: triplet replaced by all spin components', rules=with_rules(triplet=(4, -2, 0)))
    m('product: sign of the triplet exchange term', rules=with_rules(triplet=(4, 2, -1)))
    m('product: triplet contraction term halved', rules=with_rules(triplet=(2, -2, -1)))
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
        check_products(c['seeds'], c['triplets'], rules, 0, step)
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


def grid_bonds(w, h):
    """open w x h cluster"""
    return {(y * w + x, (y + dy) * w + x + dx): 1 for y in range(h) for x in range(w) for dx, dy in ((1, 0), (0, 1)) if x + dx < w and y + dy < h}


def clusters(which):
    """half-filled clusters.  Open clusters tile the plane, so their energies per site are rigorous upper bounds for the infinite
    lattice.  The periodic 2x2 torus (every bond doubled) lies below the window size and is reported for the convention only."""
    if which == 0:
        P = grid_bonds(2, 2)
        a = ground_bracket(cluster(4, P, 2, 2, U), -20, Fraction(-1, 7), 40)
        b = ground_bracket(cluster(4, {k: 2 for k in P}, 2, 2, U), -20, Fraction(-1, 7), 40)
        return [x / 4 for x in a + b]
    r, var = rayleigh(cluster(8, grid_bonds(4, 2), 4, 4, U), 40, -1, 90)
    return [r / 8, var]


# ------------------------------------------------------------------------------------------------------------------ driver
JOB = {}


def work(task):
    """one independent piece of the verification; returns plain data, or the reason of a failure"""
    kind = task[0]
    c = JOB['cert']
    try:
        if kind == 'products':
            return check_products(c['seeds'], c['triplets'], Rules, task[1], task[2])
        if kind == 'clusters':
            return clusters(task[1])
        if kind == 'bound':
            check_ward(c, Rules)
            return verify(c, CLAIM, Engine()) + (window(c, Rules),)
        if kind == 'mutations':
            engine = Engine()
            out = []
            for i, (name, d, q, rules) in enumerate(mutations(c, CLAIM)):
                if i % task[2] == task[1]:
                    own = rules is not Rules
                    try:
                        everything(d, q, rules, Engine(rules) if own else engine, 101 if own else 0)
                    except Reject as e:
                        out.append((i, name, str(e)))
                    else:
                        out.append((i, name, None))
            need(verify(c, CLAIM, engine)[0] == CLAIM, 'the unmodified certificate must still pass')
            return out
        raise RuntimeError('unknown task')
    except (RuntimeError, ValueError, KeyError, TypeError, IndexError) as e:
        return 'FAILED %s: %s' % (type(e).__name__, e)


def main(argv):
    path = os.path.join(HERE, CERT)
    if argv:
        need(len(argv) == 2 and argv[0] == '--file', 'usage: verify_halffilled_hubbard.py [--file cert.json.gz]')
        path = argv[1]
    check_group(Rules)
    print('1. D4 has 8 elements, is closed; the convolution identity holds for A1 A2 B1 B2 E')
    check_model(Rules)
    print('2. nearest-neighbour bonds are invariant; hopping, density, double occupancy and h_std - h_PH = %s per site (n = 1) from the CAR' % SHIFT)
    with open(path, 'rb') as f:
        blob = f.read()
    c = parse(gzip.decompress(blob))
    need(c['U'] == U and c['density'] == DENSITY, 'U = 8 and density 1 expected')
    print('   %s  %d bytes  sha256 %s' % (os.path.basename(path), len(blob), hashlib.sha256(blob).hexdigest()))
    JOB['cert'] = c
    pieces, shards = 8, 6
    tasks = [('bound',), ('clusters', 1)] + [('mutations', k, shards) for k in range(shards)] + [('products', k, pieces) for k in range(pieces)] + [('clusters', 0)]
    with multiprocessing.get_context('fork').Pool(WORKERS) as pool:
        result = dict(zip(tasks, pool.map(work, tasks, chunksize=1)))
    for t, r in result.items():
        need(not isinstance(r, str), '%s: %s' % (' '.join(str(z) for z in t), r))
    n, k = len(c['seeds']), len(c['triplets'])
    count = sum(result['products', i, pieces] for i in range(pieces))
    need(count == 8 * n * (n + 1) + 4 * k * (k + 1), 'number of products')
    print('3. %d orbits E(D) c_r and %d spin-triplet orbits; %d operator products confirmed by normal ordering' % (n, k, count))
    B, info, w = result['bound',]
    print('4. exact bound')
    for name, s in zip(('O+ O', 'O O+', 'T+ T'), c['sectors']):
        print('   %s blocks %s' % (name, ' '.join('%s:%d' % (b['irrep'], len(b['cols'])) for b in s)))
    print('   %d blocks, all pivots positive integers; %d Pauli identities confirmed; operator classes %d, %d with rounding residual, charge %s; mu = %s' % (
        info['blocks'], len(c['ward']), info['classes'], info['nonzero'], dec(info['charge'], 18), dec(info['mu'])))
    print('   every identity fits into a window of side %d: valid on every periodic L x L torus with L >= %d and on the infinite lattice' % (w, w))
    print('   h_std: e >= %d / %d' % (B.numerator, B.denominator))
    print('            = %s...' % dec(B, 18))
    P = B - SHIFT
    print('   h_PH : e >= %d / %d' % (P.numerator, P.denominator))
    print('            = %s...' % dec(P, 18))
    print('   above Han K=7 (-0.565, floating point) by %s;  below AFQMC (-0.5247) by %s' % (dec(B - HAN), dec(AFQMC - B)))
    need(HAN < B < AFQMC, 'the bound must lie between the published lower bound and the published estimate')
    print('5. mutations')
    rows = sorted(z for i in range(shards) for z in result['mutations', i, shards])
    need([z[0] for z in rows] == list(range(len(rows))) and len(rows) >= 60, 'mutation list')
    for i, what, why in rows:
        need(why is not None, 'mutation accepted: ' + what)
        print('   %2d  %-60s rejected: %s' % (i + 1, what, why))
    print('   %d of %d mutations rejected' % (len(rows), len(rows)))
    print('6. half-filled clusters (exact integer matrices)')
    a, b, p, q = result['clusters', 0]
    r, var = result['clusters', 1]
    print('   open 2x2 : E0/4 in (%s, %s)   e_std <= %s   e_PH <= %s' % (dec(a), dec(b), dec(b), dec(b - SHIFT)))
    print('   open 4x2 : Rayleigh quotient/8 = %s (variance %s)   e_std <= %s   e_PH <= %s' % (dec(r), dec(var), dec(r), dec(r - SHIFT)))
    print('   periodic 2x2 (doubled bonds, L = 2 < %d, outside the theorem): E0/4 in (%s, %s)' % (w, dec(p), dec(q)))
    need(B < r < b, 'the lower bound exceeds a rigorous upper bound')
    print('   %s <= e_std <= %s' % (dec(B), dec(r)))
    print('PASS: e(U=8, n=1) >= %d/%d (h_std), %d mutations rejected' % (B.numerator, B.denominator, len(rows)))


if __name__ == '__main__':
    try:
        main(sys.argv[1:])
    except (RuntimeError, ValueError, KeyError, TypeError, IndexError, OSError) as e:
        print('FAIL: %s: %s' % (type(e).__name__, e))
        sys.exit(1)
