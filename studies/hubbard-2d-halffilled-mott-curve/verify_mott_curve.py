#!/usr/bin/env python3
"""Exact lower bounds for the ground-state energy per site of the half-filled Hubbard model on the infinite square lattice, for a
list of couplings, the concave lower envelope for every U in between, and brackets for the double occupancy.

    h_std(U) = - sum_<xy>,s (c+_xs c_ys + h.c.) + U sum_x n_xu n_xd               t = 1, density n = 1
    h_PH(U)  = - sum_<xy>,s (c+_xs c_ys + h.c.) + U sum_x (n_xu - 1/2)(n_xd - 1/2) = h_std(U) - U/4 per site at n = 1

Standard library only, integers and fractions only (no floating point anywhere), nothing imported from the search code.

1. Certificates.  For a site-pair list D = {(i1,j1),...,(ip,jp)} let
       E(D) = sum_{spins} c+_{i1 s1} .. c+_{ip sp} c_{jp sp} .. c_{j1 s1} .
   A certificate holds operators O = E(D) c_r and spin-triplet operators T_ab = c+_{i a} E(D) c_{j b} (traceless in a, b), integer
   lower-triangular L with positive pivots for the sectors O+ O, O O+, T+ T and the five irreps of D4, multipliers of linear (Pauli)
   identities, mu and the scale S.  The Gram matrix of a block is G = L L^T, i.e. G = M diag(L_jj^2) M^T with M = L diag(1/L_jj) unit
   lower triangular: an exact rational LDL^T factorisation whose pivots L_jj^2 are all positive.  Blocks up to order FULL_LDL are
   also eliminated from G by themselves.  It is checked, from the anticommutation relations upwards, that
       S h_std = (sum of squares) + sum_w (multiplier)(operator identity) + lam + mu n + sum_D r_D E(D)
   holds after averaging over translations, D4 and the adjoint; since |<E(D)>| <= 2^p,
       e_std(U) >= L(U) = (lam + mu - sum_D 2^p |r_D|) / S    in every translation-invariant state with one electron per site.
   e_std(U) is the infimum over those states; convexity of the state space lets one average over D4, spin flip and (Cesaro) translations.

2. U = 0.  Both spins fill the negative part of the band, e(0) = - average |2 cos a + 2 cos b| = -4 average |cos u| |cos v| = -16/pi^2
   (u, v = (a +- b)/2).  A lower bound of pi from Machin's formula gives a rational lower bound of e(0).

3. Envelope.  e_std(U) = inf (hopping energy + U double occupancy) is an infimum of affine functions of U, hence concave: the chord
   between two certified points is a lower bound in between.

4. Double occupancy.  With e(U) <= E(U) and any two couplings U- < U < U+ with lower bounds L,
       (L(U+) - E(U)) / (U+ - U)  <=  D  <=  (E(U) - L(U-)) / (U - U-)
   for the double occupancy D of every ground state at U.  It follows from concavity, or directly: the ground state at U is a trial
   state at U+-, so L(U+-) <= e(U) + (U+- - U) D.
   Sharper: a ground state at U is stationary, <[H_U, X]> = 0 for every local X.  A certificate for h_std(V) that also uses rows
   (multiplier) [H_U, E(D)] proves <hopping> + V D >= L(U; V) for the ground states at U only, and L(U; V) replaces L(V) above.
   Why stationary: averaging a state with its particle-hole image keeps the h_PH energy and gives density one, so a minimiser at
   n = 1 minimises h_PH over all densities.  For a local self-adjoint number-conserving X, place copies of exp(i t X) on a
   periodic array with disjoint supports, far enough apart that no interaction term meets two supports; the copies are even and
   commute, their product defines an automorphism of the local algebra, and averaging the perturbed state over one period
   restores translation invariance with unchanged charge per cell.  The energy-density change is the single-copy change divided
   by the cell area, so its derivative at t = 0, which is i <[H_U, X]> per cell area for A -> e^{-itX} A e^{itX}, must vanish
   (CAR equilibrium framework: Araki and Moriya, arXiv:math-ph/0211016).  E(D) conserves the particle number, so mu drops out.
   E is either
     (a) the published AFQMC energy plus two standard errors: this bracket is CONDITIONAL on e(U) <= E_AFQMC + 2 sigma, or
     (b) the energy of an antiferromagnetic Slater determinant on the infinite lattice: unconditional (see hartree_fock).

usage: verify_mott_curve.py
"""
import gzip
import hashlib
import itertools
import json
import math
import multiprocessing
import os
import sys
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
DENSITY = Fraction(1)
WORKERS = 4
FULL_LDL = 40
# U: (certificate, sha256, lower bound of e_std claimed)
CLAIMS = {
    Fraction(2): ('cert_u2.json.gz', 'bdab27b99d692e4190428b27d08fe569191169cbad75206057f46baed3eaa1d2',
        Fraction(-1456482737212002632486617, 1208925819614629174706176)),
    Fraction(4): ('cert_u4.json.gz', '509e4896c55cd8a59204ae039a07b1c1d498b50702cef14cda4400b8cb456d17',
        Fraction(-1087595618222593003201429, 1208925819614629174706176)),
    Fraction(6): ('cert_u6.json.gz', 'a973a531c378ff1bed6bc19e5f18ad4b07e3d423c23b90404051e1c0a9127f94',
        Fraction(-209318196282376467112217, 302231454903657293676544)),
    Fraction(8): ('cert_u8.json.gz', '67dead30efc432122778c254db9701e66857ec0d853867b2b7e1aea35c730a4a',
        Fraction(-669497305724815777794505, 1208925819614629174706176)),
    Fraction(12): ('cert_u12.json.gz', 'c4e8e30d46f333882c8fa651fa8fed10cccccc16652929c420feed153d198b2a',
        Fraction(-467218082995978437538481, 1208925819614629174706176)),
}
# (U, V): the same for the lower bound of (hopping energy + V * double occupancy) in all ground states at the coupling U
OCCUPANCY = {
    (Fraction(2), Fraction(5)): ('cert_docc_u2_v5.json.gz', '3b614e85ea8c85e3febb08c821ea3f454c667270ffe27f2b958a88af7b82845a',
        Fraction(-433645354837479192376135, 604462909807314587353088)),
    (Fraction(4), Fraction(2)): ('cert_docc_u4_v2.json.gz', '346113f6fc16c4ffeeda762fecc53c26505bceb64c2610ae02d85ac4332f5eee',
        Fraction(-1445405789185600903058715, 1208925819614629174706176)),
    (Fraction(4), Fraction(8)): ('cert_docc_u4_v8.json.gz', '0c903795a4d4800fee8c022f56dd0b634cb1d4fe07d2f6421e4f8fb8091779b0',
        Fraction(-546762991318175260611721, 1208925819614629174706176)),
    (Fraction(6), Fraction(4)): ('cert_docc_u6_v4.json.gz', 'ba3e9ea5855c66ab85d9b63550b9b10a05440a6f5043524cb579133a3515fbb1',
        Fraction(-1077837165341307939507579, 1208925819614629174706176)),
    (Fraction(6), Fraction(12)): ('cert_docc_u6_v12.json.gz', '824f1af76e6d4f521adbde64a3b61ae90befe6484903f7c1b076bcd2d39efd5c',
        Fraction(-77246880884585122710905, 302231454903657293676544)),
    (Fraction(8), Fraction(6)): ('cert_docc_u8_v6.json.gz', 'cf81aadc28c2085622b71aa2b1954b47c4c175301d14e75a85f8ac539a5e1717',
        Fraction(-207434315520002337298891, 302231454903657293676544)),
    (Fraction(8), Fraction(16)): ('cert_docc_u8_v16.json.gz', 'fb44f36f8426fd5629efee44e9994cc46e51319cd6c2990aeb922656ca303ef1',
        Fraction(-96447509969695383592529, 604462909807314587353088)),
    (Fraction(12), Fraction(9)): ('cert_docc_u12_v9.json.gz', '3f5bd69e2646953608f252c27208f8b0107a66208f0669ca51956e06b121ec1c',
        Fraction(-147107344757218992346363, 302231454903657293676544)),
    (Fraction(12), Fraction(24)): ('cert_docc_u12_v24.json.gz', '85c9d2d95b0d4c2bf410f1718c1c95be64a0dad608b46fbda8e477434e81526f',
        Fraction(-2656866393639117728961, 37778931862957161709568)),
}
# U: E(K = 7) of Table 2 and D(K = 7) bounds of Table 3 in Han, arXiv:2006.06002 (floating-point semidefinite programs)
HAN = {2: ('-1.221', '0.160', '0.224'), 4: ('-0.913', '0.106', '0.169'), 6: ('-0.705', '0.071', '0.117'), 8: ('-0.565', '0.049', '0.079')}
# U: energy, standard error, double occupancy; AFQMC, LeBlanc et al., PRX 5, 041041
AFQMC = {2: ('-1.1763', '0.0002', '0.1923'), 4: ('-0.8603', '0.0002', '0.1262'), 6: ('-0.6568', '0.0003', '0.0810'),
         8: ('-0.5247', '0.0002', '0.0540'), 12: ('-0.3693', '0.0002', '0.0278')}
# U: (q, order) of the Slater determinant with staggered field (8/q - q)/2; the order of the Taylor polynomial must be odd
SLATER = {2: (Fraction(2478, 1000), 401), 4: (Fraction(1767, 1000), 101), 6: (Fraction(1280, 1000), 101), 8: (Fraction(986, 1000), 101),
          12: (Fraction(664, 1000), 61)}


def shift(u):
    """h_std - h_PH per site at density one"""
    return u / 4


class Reject(ValueError):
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
    flip = 0                # 1 would pair every creator with an annihilator of the opposite spin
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
        an, t = sort_sign(tuple(j + (q ^ rules.flip,) for (i, j), q in zip(D[::-1], sp[::-1])) + tail, rules.sign)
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


STATIONARY = (-2, -2, -2)


def local_terms(D, u, rules):
    """the terms of H = sum over ordered neighbours of hopping * E(x,y) + (u/2) sum_x E(xx,xx) that touch a site of D"""
    sites = sorted({s for p in D for s in p})
    steps = [b for x, y in rules.bonds for b in ((x, y), (-x, -y))]
    out = {((x, x), (x, x)): u * rules.repulsion / 2 for x in sites}
    for x in sites:
        for b in steps:
            y = (x[0] + b[0], x[1] + b[1])
            out[(x, y),] = out[(y, x),] = Fraction(rules.hopping)
    return out


def commutator(D, u, rules):
    """[H, E(D)] as a combination of strings"""
    out = {}
    for h, v in local_terms(D, u, rules).items():
        for F in wick(h, D, rules.depth):
            add(out, tuple(sorted(F)), v)
        for F in wick(D, h, rules.depth):
            add(out, tuple(sorted(F)), -v)
    return out


def check_commutator(D, u, rules):
    """the same commutator from the anticommutation relations, with every term of H that touches a site of D"""
    P, lhs, rhs = expand(D, rules), {}, {}
    for h, v in local_terms(D, u, rules).items():
        H = expand(h, rules)
        for m, z in poly_mul(H, P, rules).items():
            add(lhs, m, v * z)
        for m, z in poly_mul(P, H, rules).items():
            add(lhs, m, -v * z)
    for F, v in commutator(D, u, rules).items():
        for m, z in expand(F, rules).items():
            add(rhs, m, v * z)
    need(lhs == rhs, 'commutator')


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
    need(isinstance(c, dict) and set(c) - {'dynamics'} == FIELDS, 'fields')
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
    u = c['U']
    need(type(u) is int or (type(u) is list and len(u) == 2 and all(type(z) is int for z in u)), 'U format')
    return dict(dynamics=Fraction(*c['dynamics']) if 'dynamics' in c else None, U=Fraction(u) if type(u) is int else Fraction(*u), density=Fraction(*c['density']), scale=int(c['scale']), mu=int(c['mu']), seeds=tuple(seeds), triplets=tuple(triplets),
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
    return out + [(rep * rules.repulsion / 2, ((o, o), (o, o)))]              # E(00,00) is twice the double occupancy


def ldl_pivots(G):
    """exact rational LDL^T elimination of a symmetric matrix: True if and only if every pivot is positive"""
    n = len(G)
    M = [[Fraction(v) for v in row] for row in G]
    need(all(len(row) == n for row in G) and all(G[i][j] == G[j][i] for i in range(n) for j in range(i)), 'Gram matrix must be symmetric')
    for k in range(n):
        p = M[k][k]
        if p <= 0:
            return False
        for i in range(k + 1, n):
            f = M[i][k] / p
            if f:
                for j in range(k + 1, i + 1):
                    M[i][j] -= f * M[j][k]
    return True


def gram_of(L):
    n = len(L)
    G = [[0] * n for _ in range(n)]
    for i in range(n):
        for j in range(i + 1):
            G[i][j] = G[j][i] = sum(map(int.__mul__, L[i], L[j]))
    return tuple(map(tuple, G))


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

    def block(self, sec, irrep, cols, L, seeds, gram=None):
        """sum over the operator classes of one block <v+ (L L^T) v>; L L^T is positive definite because the pivots are positive"""
        key = (sec, irrep, cols, L, seeds, gram)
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
        if gram is not None:
            need(len(gram) == len(L) and ldl_pivots(gram), 'Gram matrix is not positive definite')
        f = rules.irrep[irrep][0]
        # sum_k f(k) <(g X)+ (k h Y)> = sum_q f(g q h^-1) <X+ (q Y)>
        tab = {}
        for g, h in {(p[1], q[1]) for p in cols for q in cols}:
            tab[g, h] = [(k, t) for k, t in enumerate(f(gmul(gmul(rules.group[g], q), ginv(rules.group[h]))) for q in rules.group) if t]
        W = {}
        for i, (a, g) in enumerate(cols):
            for j in range(i + 1):
                d, h = cols[j]
                v = (sum(map(int.__mul__, L[i], L[j])) if gram is None else gram[i][j]) * (1 if i == j else 2)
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
                for D, v in self.block(sec, b['irrep'], b['cols'], b['L'], triplets if sec == 2 else seeds, b.get('gram')).items():
                    r[D] = r.get(D, 0) - v
        # linear identities: the sum over all permutations of three annihilation sites vanishes for two spin species
        for D, tr, w in c['ward']:
            if tr == STATIONARY:
                need(c['dynamics'] is not None, 'stationarity row without a coupling')
                for F, v in commutator(D, c['dynamics'], rules).items():
                    k = self.cls(F)
                    need((v * w).denominator == 1, 'integral row')
                    r[k] = r.get(k, 0) - int(v * w)
                continue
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


def patterns(c, rules):
    """the operator products of a certificate up to an injective relabelling of the sites.  A relabelling is an automorphism of the
    CAR algebra and both sides of the product rule only ask whether two sites are equal, so one product per pattern suffices"""
    def label(z, names):
        def one(s):
            return (names.setdefault(s, len(names)), 0)
        D = tuple((one(i), one(j)) for i, j in z[0])
        return (D, (one(z[1][0]), one(z[1][1]))) if type(z[1][0]) is tuple else (D, one(z[1]))
    seen = set()
    total = 0
    for sec in (0, 2):
        s = c['triplets'] if sec == 2 else c['seeds']
        images = [[move_seed(g, z) for g in rules.group] for z in s]
        for a, x in enumerate(s):
            for d in range(a + 1):
                for y in images[d]:
                    names = {}
                    seen.add((sec, label(x, names), label(y, names)))
                    total += 1 if sec == 2 else 2
    seen |= {(1, x, y) for sec, x, y in seen if sec == 0}
    return sorted(seen, key=repr), total


def check_products(products, rules):
    """every operator product in the list, from the anticommutation relations; returns the number of products compared"""
    count = 0
    memo = {}
    for sec, x, y in products:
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
        if tr == STATIONARY:
            check_commutator(D, c['dynamics'], rules)
            continue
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
    need(shifted == rhs, 'shift between the two conventions')
    for u in CLAIMS:
        need(u * half * DENSITY - u * half * half == u / 4 == shift(u), 'the shift at density one is U/4')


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
    m('convention: shift applied with the wrong sign (B - U/2)', q=claim - 2 * shift(c['U']))
    m('convention: shift U/2 instead of U/4', q=claim + shift(c['U']))
    m('convention: shift forgotten (h_PH value claimed for h_std)', q=claim - shift(c['U']))
    m('model: + t instead of - t', rules=with_rules(hopping=1))
    m('model: attractive U', rules=with_rules(repulsion=-1))
    m('model: one bond direction dropped', rules=with_rules(bonds=((1, 0),)))
    m('model: diagonal bonds', rules=with_rules(bonds=((1, 1), (1, -1))))
    m('data: U + 1', alter(c, U=c['U'] + 1))
    m('data: U - 1', alter(c, U=c['U'] - 1))
    m('data: sign of U', alter(c, U=-c['U']))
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
    small = min(range(5), key=lambda b: len(c['sectors'][2][b]['L']))
    G = gram_of(c['sectors'][2][small]['L'])
    big = 2 * G[0][0]
    m('Gram: rank-one term subtracted, matrix becomes indefinite', alter_block(c, 2, small, gram=((G[0][0] - big,) + G[0][1:],) + G[1:]))
    m('Gram: rank-one term of one unit subtracted, matrix stays positive', alter_block(c, 2, small, gram=((G[0][0] - 1,) + G[0][1:],) + G[1:]))
    m('Gram: not symmetric', alter_block(c, 2, small, gram=((G[0][0], G[0][1] + 1) + G[0][2:],) + G[1:]))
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
    pauli = [q for q in range(len(c['ward'])) if c['ward'][q][1] != STATIONARY]
    big = max(pauli, key=lambda q: abs(c['ward'][q][2]))
    D, tr, w = c['ward'][big]
    m('Ward: sign of the largest multiplier', alter_ward(c, big, (D, tr, -w)))
    m('Ward: multiplier + 1', alter_ward(c, big, (D, tr, w + 1)))
    m('Ward: one identity dropped', alter_ward(c, big, None))
    m('Ward: all identities dropped', alter(c, ward=[]))
    if c['dynamics'] is not None:
        q = max((q for q in range(len(c['ward'])) if c['ward'][q][1] == STATIONARY), key=lambda q: abs(c['ward'][q][2]))
        F, t, v = c['ward'][q]
        m('stationarity: coupling of the commutators changed', alter(c, dynamics=c['dynamics'] + 2))
        m('stationarity: coupling missing', alter(c, dynamics=None))
        m('stationarity: sign of the largest multiplier', alter_ward(c, q, (F, t, -v)))
        m('stationarity: one row dropped', alter_ward(c, q, None))
        m('stationarity: all rows dropped', alter(c, ward=[z for z in c['ward'] if z[1] != STATIONARY]))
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
    m('spin: annihilator spin index swapped', rules=with_rules(flip=1))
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


# mutations that force every block to be rebuilt; they run on one certificate only
SLOW_RUN = Fraction(8)
SLOW = ('orbits: annihilator', 'orbits: the pair', 'orbits: two seeds', 'triplets: ', 'group: two elements', 'blocks: the sectors')
SAMPLE = 997            # the mutated rule sets are compared with the CAR on every 997th product


def check_rules(c, rules):
    check_group(rules)
    check_model(rules)
    s = [(sec, (c['triplets'] if sec == 2 else c['seeds'])[a], move_seed(rules.group[k], (c['triplets'] if sec == 2 else c['seeds'])[d]))
         for sec, a, d, k in product_list(c['seeds'], c['triplets'])[::SAMPLE]]
    # products of a string with itself always contract, so every contraction rule is exercised
    s += [(sec, z, z) for sec in (0, 1) for z in c['seeds'] if len(z[0]) <= 1][:40] + [(2, z, z) for z in c['triplets']][:20]
    check_products(s, rules)


def verify(c, claim, engine):
    B, info = engine.bound(c)
    if B != claim:
        raise Reject('proves %s, %s the claim' % (dec(B, 15), 'below' if B < claim else 'above'))
    return B, info


# ----------------------------------------------------------------------------------------------- U = 0 and the variational energies
def arctan_inverse(n, terms):
    """partial sum of arctan(1/n) = sum (-1)^k / ((2k+1) n^(2k+1)): below arctan for an even number of terms, above for an odd one"""
    return sum(Fraction((-1) ** k, (2 * k + 1) * n ** (2 * k + 1)) for k in range(terms))


def pi_lower():
    """Machin: (5 + i)^4 (239 - i) = 2 * 13^4 * (1 + i) up to the real factor below, so pi/4 = 4 arctan(1/5) - arctan(1/239)"""
    x, y = 1, 0
    for a, b in ((5, 1),) * 4 + ((239, -1),):
        x, y = x * a - y * b, x * b + y * a
    need(x == y and x > 0, 'Machin formula')
    need(4 * Fraction(1, 5) < 1, 'the angle is smaller than one, so no multiple of 2 pi is missed')
    v = 16 * arctan_inverse(5, 16) - 4 * arctan_inverse(239, 5)
    need(v > Fraction(3141592653589793, 10 ** 15), 'pi > 3.141592653589793')
    return Fraction(3141592653589793, 10 ** 15)


def free_energy_lower():
    return -16 / pi_lower() ** 2


def hartree_fock(u, q, order):
    """upper bound of e_std(u), all u, from the antiferromagnetic Slater determinant that fills the lower band of
           sum_k e_k c+_k c_k - g * (staggered spin),     e_k = -2 (cos k1 + cos k2),  w_k = sqrt(e_k^2 + g^2),  g = (8/q - q)/2 > 0.
    Per site it has density one, hopping energy -<e^2/w>, sublattice spin densities 1/2 +- m with m = g <1/w> / 2, and, by Wick's
    theorem without spin mixing, double occupancy 1/4 - m^2, where < > is the average over the Brillouin zone.
    With x = e^2 in [0, 16] and s = (8/q + q)/2 one has s^2 = g^2 + 8 and 1/w = (s^2 + (x - 8))^(-1/2).  All even derivatives of
    this function of x are positive, so its Taylor polynomial of odd order at x = 8 lies below it; <x^n> = binom(2n, n)^2 exactly
    (closed walks of length 2n).  Hence lower bounds of <1/w> and <e^2/w>, and an upper bound of the energy."""
    need(order % 2 == 1 and q > 0, 'odd order')
    g, s = (8 / q - q) / 2, (8 / q + q) / 2
    need(g > 0 and s * s == g * g + 8, 'parametrisation')
    moment = [math.comb(2 * n, n) ** 2 for n in range(order + 2)]
    shifted = [sum(math.comb(k, j) * moment[j] * (-8) ** (k - j) for j in range(k + 1)) for k in range(order + 2)]
    a, b = (s * s).numerator, (s * s).denominator
    t0 = t1 = 0
    for k in range(order + 1):          # binom(-1/2, k) = (-1)^k binom(2k, k) / 4^k
        z = (-1) ** k * math.comb(2 * k, k) * 4 ** (order - k) * b ** k * a ** (order - k)
        t0 += z * shifted[k]
        t1 += z * (shifted[k + 1] + 8 * shifted[k])
    d = (4 * a) ** order
    inverse, kinetic = Fraction(t0, d) / s, Fraction(t1, d) / s
    m = g * inverse / 2
    need(0 < m < Fraction(1, 2) and kinetic > 0, 'range')
    return -kinetic + u * (Fraction(1, 4) - m * m), m


def check_moments():
    """binom(2n, n)^2 counts the closed walks of length 2n on the square lattice"""
    walk = {(0, 0): 1}
    for n in range(1, 13):
        new = {}
        for (x, y), v in walk.items():
            for z in ((x + 1, y), (x - 1, y), (x, y + 1), (x, y - 1)):
                new[z] = new.get(z, 0) + v
        walk = new
        if n % 2 == 0:
            need(walk[0, 0] == math.comb(n, n // 2) ** 2, 'walk count')


def down(q, digits=12):
    """decimal display rounded towards minus infinity, for lower bounds"""
    n = q.numerator * 10 ** digits // q.denominator
    return '%s%d.%0*d' % ('-' if n < 0 else '', abs(n) // 10 ** digits, digits, abs(n) % 10 ** digits)


def up(q, digits=12):
    """decimal display rounded towards plus infinity, for upper bounds"""
    s = down(-q, digits)
    return s[1:] if s[0] == '-' else s if not int(s.replace('.', '')) else '-' + s


# -------------------------------------------------------------------------------------------------------- envelope and double occupancy
def hull(points):
    """vertices of the least concave majorant of the certified points"""
    out = []
    for p in sorted(points.items()):
        while len(out) > 1 and (out[-1][1] - out[-2][1]) * (p[0] - out[-2][0]) <= (p[1] - out[-2][1]) * (out[-1][0] - out[-2][0]):
            out.pop()
        out.append(p)
    return out


def envelope(vertices, u):
    for (a, la), (b, lb) in zip(vertices, vertices[1:]):
        if a <= u <= b:
            return ((b - u) * la + (u - a) * lb) / (b - a)
    raise Reject('outside the certified interval')


def check_envelope(points, vertices):
    need(all(u in points and points[u] == v for u, v in vertices), 'every vertex is a certified point')
    slopes = [(lb - la) / (b - a) for (a, la), (b, lb) in zip(vertices, vertices[1:])]
    need(all(x > y for x, y in zip(slopes, slopes[1:])), 'the envelope must be concave')
    need(all(envelope(vertices, u) >= v for u, v in points.items()), 'the envelope must lie above the certified points')
    return slopes


def bracket(points, u, top):
    """best lower and upper bound of D(u), with the couplings used"""
    low = max(((v - top) / (w - u), w) for w, v in points.items() if w > u)
    high = min(((top - v) / (u - w), -w) for w, v in points.items() if w < u)
    return low[0], low[1], high[0], -high[1]


def check_bracket(points, u, top, low, high):
    """the two inequalities L(w) <= top + (w - u) D written out for the end points of the claimed bracket"""
    need(any(w > u and v >= top + (w - u) * low for w, v in points.items()), 'lower bound of D')
    need(any(w < u and v >= top + (w - u) * high for w, v in points.items()), 'upper bound of D')
    need(low < high, 'empty bracket')


def curve_mutations(points, vertices, table):
    out = []

    def m(name, f):
        try:
            f()
        except Reject as e:
            out.append((name, str(e)))
        else:
            raise Reject('mutation accepted: ' + name)
    ulp = Fraction(1, 10 ** 30)
    for known, u, top, low, high in table:
        m('D(%s): lower end raised by 10^-30' % u, lambda: check_bracket(known, u, top, low + ulp, high))
        m('D(%s): upper end lowered by 10^-30' % u, lambda: check_bracket(known, u, top, low, high - ulp))
    worse = dict(points)
    k = vertices[1][0]
    worse[k] -= Fraction(1, 10 ** 30)
    m('envelope: a vertex above its certificate', lambda: check_envelope(worse, vertices))
    m('envelope: one vertex skipped', lambda: check_envelope(points, vertices[:1] + vertices[2:]))
    return out


# ------------------------------------------------------------------------------------------------------------------ driver
JOB = {}


def work(task):
    """one independent piece of the verification; returns plain data, or the reason of a failure"""
    kind = task[0]
    try:
        u = task[1]
        c, claim = JOB['certs'][u], (CLAIMS if u in CLAIMS else OCCUPANCY)[u][2]
        if kind == 'check':
            full = 0
            for s in c['sectors']:
                for b in s:
                    if len(b['L']) <= FULL_LDL:
                        need(ldl_pivots(gram_of(b['L'])), 'negative pivot')
                        full += 1
            check_ward(c, Rules)
            todo, total = patterns(c, Rules)
            return window(c, Rules), full, check_products(todo, Rules), total
        engine = Engine()
        B, info = verify(c, claim, engine)
        out = []
        todo = [z for z in mutations(c, claim) if u == SLOW_RUN or not z[0].startswith(SLOW)]
        for i, (name, d, q, rules) in enumerate(todo):
            if i % task[3] != task[2]:
                continue
            try:
                if rules is not Rules:
                    check_rules(d, rules)
                    engine2 = Engine(rules)
                    verify(d, q, engine2)
                else:
                    verify(d, q, engine)
            except (Reject, ValueError, KeyError, TypeError, IndexError) as e:
                out.append((i, name, '%s' % e if type(e) is Reject else type(e).__name__))
            else:
                out.append((i, name, None))
        need(verify(c, claim, engine)[0] == claim, 'the unmodified certificate must still pass')
        return B, info, out
    except (RuntimeError, ValueError, KeyError, TypeError, IndexError) as e:
        return 'FAILED %s: %s' % (type(e).__name__, e)


def main(argv):
    need(not argv, 'usage: verify_mott_curve.py')
    check_group(Rules)
    check_model(Rules)
    check_moments()
    print('1. D4 closed, convolution identity for A1 A2 B1 B2 E; hopping, density, double occupancy and h_std - h_PH = U/4 per site')
    print('   (n = 1) derived from the CAR for U = %s' % ', '.join(str(u) for u in CLAIMS))
    certs = {}
    for u, (name, sha, claim) in itertools.chain(CLAIMS.items(), OCCUPANCY.items()):
        with open(os.path.join(HERE, name), 'rb') as f:
            blob = f.read()
        need(hashlib.sha256(blob).hexdigest() == sha, name + ': sha256')
        c = certs[u] = parse(gzip.decompress(blob))
        need((c['U'] if u in CLAIMS else (c['dynamics'], c['U'])) == u and c['density'] == DENSITY, name + ': U and density')
        need(u in OCCUPANCY or c['dynamics'] is None, 'the energy bounds must not use stationarity')
        check_rules(c, Rules)
        print('   %-18s %8d bytes  sha256 %s' % (name, len(blob), sha))
    JOB['certs'] = certs
    shards = 1
    order = sorted(certs, key=lambda u: -len(certs[u]['seeds']))        # long tasks first
    tasks = [('mutations', u, k, shards) for u in order for k in range(shards)] + [('check', u) for u in order]
    with multiprocessing.get_context('fork').Pool(WORKERS) as pool:
        result = dict(zip(tasks, pool.map(work, tasks, chunksize=1)))
    for t, r in result.items():
        need(not isinstance(r, str), '%s: %s' % (' '.join(str(z) for z in t), r))
    for u, c in certs.items():
        n, k = len(c['seeds']), len(c['triplets'])
        need(result['check', u][3] == 8 * n * (n + 1) + 4 * k * (k + 1), 'number of products')
    print('2. %d operator products of the %d certificates confirmed by normal ordering, through %d patterns of coinciding sites' % (
        sum(result['check', u][3] for u in certs), len(certs), sum(result['check', u][2] for u in certs)))
    print('3. exact lower bounds')
    points = {Fraction(0): free_energy_lower()}
    killed = 0
    sharp = {}
    for u, c in certs.items():
        B, info, _ = result['mutations', u, 0, shards]
        w, full, _, _ = result['check', u]
        (points if u in CLAIMS else sharp)[u] = B
        rows = sorted(z for k in range(shards) for z in result['mutations', u, k, shards][2])
        need([z[0] for z in rows] == list(range(len(rows))) and len(rows) >= 60, 'mutation list')
        for i, what, why in rows:
            need(why is not None, 'mutation accepted: ' + what)
        killed += len(rows)
        if u in CLAIMS:
            print('   U = %s' % u)
        else:
            print('   ground states at U = %s, objective hopping + V * double occupancy with V = %s' % u)
        print('     %s >= %d / %d' % ('e_std' if u in CLAIMS else 'value', B.numerator, B.denominator))
        print('            = %s...' % dec(B, 15))
        if u in CLAIMS:
            P = B - shift(u)
            print('     e_PH  >= %d / %d = %s...' % (P.numerator, P.denominator, dec(P, 15)))
        print('     %d orbits E(D) c_r, %d spin-triplet orbits; blocks %s' % (len(c['seeds']), len(c['triplets']), ' | '.join(
            ' '.join('%s:%d' % (b['irrep'], len(b['cols'])) for b in s) for s in c['sectors'])))
        print('     all LDL^T pivots positive, %d blocks eliminated again from the Gram matrix; %d Pauli (Ward) rows; %d operator classes; rounding charge %s' % (
            full, sum(1 for z in c['ward'] if z[1] != STATIONARY), info['classes'], dec(info['charge'], 15)))
        if u in OCCUPANCY:
            print('     %d stationarity rows [H, E(D)] confirmed from the CAR' % sum(1 for z in c['ward'] if z[1] == STATIONARY))
        print('     window %d: valid on every periodic L x L torus with L >= %d and on the infinite lattice' % (w, w))
        if u in HAN:
            h = Fraction(HAN[u][0])
            need(B > h, 'above Han')
            print('     above Han K = 7 (%s) by %s' % (HAN[u][0], dec(B - h, 9)))
        if u in AFQMC:
            need(B < Fraction(AFQMC[u][0]), 'below AFQMC')
            print('     below AFQMC (%s) by %s' % (AFQMC[u][0], dec(Fraction(AFQMC[u][0]) - B, 9)))
        print('     mutations: %d of %d rejected' % (len(rows), len(rows)))
    u = SLOW_RUN
    rows = result['mutations', u, 0, shards][2]
    print('4. mutations of the certificate %s (the same list, except entries that rebuild every block, runs for every certificate)' % ((CLAIMS if u in CLAIMS else OCCUPANCY)[u][0]))
    for i, what, why in rows:
        print('   %2d  %-64s %s' % (i + 1, what, why))
    print('5. concave envelope on [0, %s]; e(0) = -16/pi^2 >= %s' % (max(points), down(points[0], 15)))
    vertices = hull(points)
    slopes = check_envelope(points, vertices)
    for (a, la), (b, lb), s in zip(vertices, vertices[1:], slopes):
        print('   %3s <= U <= %-3s   e_std(U) >= %s + %s (U - %s)' % (a, b, down(la), down(s), a))
    print('      U      e_std(U) >=       (U)      e_std(U) >=')
    grid = [envelope(vertices, Fraction(k, 2)) for k in range(25)] if max(points) >= 12 else [Fraction(0)] * 25
    for k in range(0, 13):
        print('   %4s   %s' % (dec(Fraction(k, 2), 1), down(grid[k])) + ('   %4s   %s' % (dec(Fraction(k + 13, 2), 1), down(grid[k + 13])) if k + 13 < 25 else ''))
    for (w, v), x in sharp.items():
        if w == v:
            need(x < Fraction(AFQMC[w][0]), 'below AFQMC')
            print('   with stationarity of the ground state, not used in the envelope: e_std(%s) >= %s' % (w, down(x, 15)))
    print('6. double occupancy')
    table = []
    upper = {}
    for u in map(Fraction, SLATER):
        q, order = SLATER[u]
        upper[u], m = hartree_fock(u, q, order)
        need(upper[u] > points[u], 'the variational energy must lie above the lower bound')
    for label, tops in (('(a) CONDITIONAL on e_std(U) <= E_AFQMC + 2 sigma', {Fraction(u): Fraction(v[0]) + 2 * Fraction(v[1]) for u, v in AFQMC.items()}),
                        ('(b) unconditional, antiferromagnetic Slater determinant as upper bound', upper)):
        print('   ' + label)
        refined = {}
        for u, top in tops.items():
            if any(w > u for w in points):
                low, w1, high, w2 = bracket(points, u, top)
                check_bracket(points, u, top, low, high)
                table.append((points, u, top, low, high))
                print('     U = %-3s E = %s  %s <= D <= %s  width %s  (from U+ = %s, U- = %s)%s' % (
                    u, up(top, 9), down(low, 9), up(high, 9), up(high - low, 6), w1, w2,
                    '  Han K = 7: [%s, %s]' % HAN[u][1:] if u in HAN and label.startswith('(a)') else ''))
            else:
                low, high = Fraction(0), min((top - v) / (u - w) for w, v in points.items() if w < u)
                print('     U = %-3s E = %s  D <= %s' % (u, up(top, 9), up(high, 9)))
            near = dict(points)         # lower bounds valid for the ground states at u
            near.update({v: max(x, points.get(v, x)) for (w, v), x in sharp.items() if w == u})
            if near != points and any(w > u for w in near):
                a, x, b, y = bracket(near, u, top)
                check_bracket(near, u, top, a, b)
                need(a >= low and b <= high, 'stationarity must not loosen the bracket')
                table.append((near, u, top, a, b))
                refined[u] = (a, x, b, y)
            if u in refined:
                a, x, b, y = refined[u]
                print('             with stationarity: %s <= D <= %s  width %s  (V = %s, %s)' % (down(a, 9), up(b, 9), up(b - a, 6), x, y))
                low, high = a, b
            if u in AFQMC and not low < Fraction(AFQMC[u][2]) < high:
                raise Reject('bracket excludes the AFQMC double occupancy')
    extra = curve_mutations(points, vertices, table)
    print('   %d of %d mutations of the envelope and of the brackets rejected' % (len(extra), len(extra)))
    print('PASS: %d certificates, %d mutations rejected, 0 survived' % (len(certs), killed + len(extra)))


if __name__ == '__main__':
    try:
        main(sys.argv[1:])
    except (RuntimeError, ValueError, KeyError, TypeError, IndexError, OSError) as e:
        print('FAIL: %s: %s' % (type(e).__name__, e))
        sys.exit(1)
