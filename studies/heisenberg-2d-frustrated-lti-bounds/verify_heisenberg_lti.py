#!/usr/bin/env python3
"""Standalone exact verifier for LTI (cluster-gauge) ground-state energy bounds.

Convention: S = sigma/2, so S_i.S_j is -3/4 on a singlet and +1/4 on a triplet.
P_ij = 2 S_i.S_j + 1/2 is the swap of spins i and j.

A lower-bound certificate is a cluster C and an operator
    W = (1/D) * ( c_I + sum_k c_k * prod_{(i,j) in pi_k} P_ij ),   c integers,
where every pi_k is a set of pairwise disjoint pairs of sites of C.  Checked:
  1. lattice bookkeeping: in the basis of products of S_i.S_j the coefficients
     of W, summed over each orbit of the lattice space group, equal the
     coefficients of H (couplings J for bonds, 0 for all else, identity included);
  2. SU(2) invariance (W is a combination of site permutations; [W,S^-]=0 is
     also evaluated on explicit basis states);
  3. W - e >= 0 on the S^z=0 (|C| even) or S^z=-1/2 (|C| odd) space, which implies
     W - e >= 0 everywhere; done block by block for an exact symmetry splitting.

Usage: verify_heisenberg_lti.py [--jobs=N] [--torus-check] [certificate.json ...]

Integer/Fraction arithmetic only.  There is no float and no true division here.
Standard library modules used: fractions, hashlib, json, math, plus sys/os for
argv, exit status and file listing.
"""
import hashlib
import json
import os
import sys
from fractions import Fraction
from math import gcd, isqrt


class Reject(Exception):
    """Raised whenever a certificate fails a check."""


def require(cond, msg):
    if not cond:
        raise Reject(msg)


def is_int(x):
    return type(x) is int


# ------------------------------------------------------------------ lattices

def _mul(a, b):
    return (a[0]*b[0] + a[1]*b[2], a[0]*b[1] + a[1]*b[3],
            a[2]*b[0] + a[3]*b[2], a[2]*b[1] + a[3]*b[3])


def _d6():
    r, m, out = (0, -1, 1, 1), (0, 1, 1, 0), [(1, 0, 0, 1)]
    for _ in range(5):
        out.append(_mul(r, out[-1]))
    return out + [_mul(x, m) for x in out]


_D4 = [(a, 0, 0, b) for a in (1, -1) for b in (1, -1)] + \
      [(0, a, b, 0) for a in (1, -1) for b in (1, -1)]

# name: (point group, translation period, sites per cell, site test, {J: bond})
# triangular coordinates: neighbours are +-(1,0), +-(0,1), +-(1,-1).
# kagome = triangular lattice without the points having both coordinates even.
LATTICES = {
    "chain": ([(1, 0, 0, 1), (-1, 0, 0, 1)], 1, 1, lambda p: p[1] == 0,
              {"J1": ((0, 0), (1, 0)), "J2": ((0, 0), (2, 0))}),
    "square": (_D4, 1, 1, lambda p: True,
               {"J1": ((0, 0), (1, 0)), "J2": ((0, 0), (1, 1))}),
    "triangular": (_d6(), 1, 1, lambda p: True, {"J1": ((0, 0), (1, 0))}),
    "kagome": (_d6(), 2, 3, lambda p: p[0] % 2 != 0 or p[1] % 2 != 0,
               {"J1": ((1, 0), (2, -1))}),
}


def act(g, p):
    return (g[0]*p[0] + g[1]*p[1], g[2]*p[0] + g[3]*p[1])


class Lattice:
    def __init__(self, name):
        require(name in LATTICES, "unknown lattice")
        self.name = name
        self.pg, self.period, self.cell, self.site, self.bonds = LATTICES[name]
        els = set(self.pg)
        require(len(els) == len(self.pg), "point group repeats")
        require(all(_mul(a, b) in els for a in els for b in els), "point group not closed")
        for g in self.pg:       # every point operation must preserve the site set
            for x in range(self.period):
                for y in range(1 if name == "chain" else self.period):
                    require(self.site(act(g, (x, y))) == self.site((x, y)), "bad point group")
        self.cache = {}

    def canon(self, mono):
        """(canonical representative, number of orbit members per unit cell)."""
        hit = self.cache.get(mono)
        if hit is not None:
            return hit
        k, best, count = self.period, None, 0
        for g in self.pg:
            q = [[act(g, p) for p in e] for e in mono]
            m = min(p for e in q for p in e)
            tx, ty = m[0] - m[0] % k, m[1] - m[1] % k
            c = tuple(sorted(tuple(sorted((p[0]-tx, p[1]-ty) for p in e)) for e in q))
            if best is None or c < best:
                best, count = c, 1
            elif c == best:
                count += 1
        require(len(self.pg) % count == 0, "orbit-stabiliser failure")
        out = (best, len(self.pg) // count)
        self.cache[mono] = out
        return out

    def induces(self, sites, perm):
        """Is the site permutation the restriction of a lattice space-group element?"""
        for g in self.pg:
            a, b = act(g, sites[0]), sites[perm[0]]
            t = (b[0]-a[0], b[1]-a[1])
            if t[0] % self.period or t[1] % self.period:
                continue
            if all((act(g, s)[0]+t[0], act(g, s)[1]+t[1]) == sites[perm[i]]
                   for i, s in enumerate(sites)):
                return True
        return False


# ------------------------------------------------------- exact positivity

def ldl_fraction(rows):
    """Exact LDL^T of a symmetric integer matrix; True iff positive semidefinite.

    L and D are then multiplied back and compared entry by entry."""
    n = len(rows)
    a = [[Fraction(x) for x in r] for r in rows]
    low = [[Fraction(0)]*n for _ in range(n)]
    d = []
    for j in range(n):
        p = a[j][j]
        if p < 0:
            return False
        d.append(p)
        low[j][j] = Fraction(1)
        if p == 0:
            if any(a[i][j] != 0 for i in range(j+1, n)):
                return False
            continue
        for i in range(j+1, n):
            low[i][j] = a[i][j] * Fraction(p.denominator, p.numerator)
        for i in range(j+1, n):
            f = low[i][j]
            if f:
                for k in range(j+1, n):
                    a[i][k] -= f * a[j][k]
    for i in range(n):
        for j in range(n):
            s = sum((low[i][k]*d[k]*low[j][k] for k in range(min(i, j)+1)), Fraction(0))
            require(s == rows[i][j], "LDL^T does not reproduce the matrix")
    return True


SMALL = 24     # blocks up to this size use Fraction LDL^T
SLOT = 64      # bits per packed matrix entry
SIGNED_LIMIT = 1 << (SLOT - 1)


_BIAS = {}


def _bias(n):
    """sum_i 2^63 * 2^(64 i) for i < n."""
    b = _BIAS.get(n)
    if b is None:
        b = _BIAS[n] = (((1 << (SLOT*n)) - 1) // ((1 << SLOT) - 1)) << (SLOT-1)
    return b


def _self_test_packing():
    row = [5, -7, 0, (1 << 62), -(1 << 62), -1]
    require(unpack(pack(row), len(row)) == row, "platform packing self-test failed")
    x = pack(row)*-1 + pack([1]*len(row))
    require(unpack(x, len(row)) == [1-v for v in row], "platform packing self-test failed")


def pack(row):
    """sum_i row[i] * 2^(64 i) as one signed integer (needs |row[i]| < 2^63)."""
    buf = bytearray(8*len(row))
    m = memoryview(buf).cast("q")
    for i, x in enumerate(row):
        if x:
            require(-SIGNED_LIMIT < x < SIGNED_LIMIT, "signed slot bound")
            m[i] = x
    b = _bias(len(row))
    return (int.from_bytes(buf, "little") ^ b) - b


def unpack(x, n):
    b = _bias(n)
    t = ((x + b) & ((1 << (SLOT*n)) - 1)) ^ b
    return memoryview(t.to_bytes(8*n, "little")).cast("q").tolist()


def cholesky_dominant(rows, diag_max, shift):
    """Exact PSD proof for a symmetric integer matrix A.

    rows[j] is pack([A[j][n-1], ..., A[j][j]]) (reversed, columns >= j).
    Produces an integer upper-triangular U with positive diagonal such that
        A - shift*I = U^T U + R      exactly, with
        R_jj = d_j - u_j^2 >= 0          (u_j = isqrt(d_j)),
        |R_ji| <= (u_j+1)//2 for i > j   (U_ji is x//u_j after adding u_j//2).
    If shift >= sum_{i != j} |R_ij| for all j then shift*I + R is diagonally dominant
    with non-negative diagonal, so A = U^T U + (shift*I + R) >= 0.
    (U^T U = L D L^T with L = U^T diag(U)^-1 and D = diag(U)^2 > 0.)"""
    n = len(rows)
    limit = 1 << 62
    require(0 < diag_max < limit, "entry bound")
    require(0 <= shift < (1 << 61), "diagonal shift bound")
    packed, cols = [], [[] for _ in range(n)]
    norm2 = [0]*n
    half = []
    for j in range(n):
        ln = n - j
        mask = (1 << (SLOT*ln)) - 1
        b = _bias(ln)
        s = 0
        # Every partial dot product has magnitude < 2^62 by Cauchy-Schwarz.
        # Each scaled entry and the shift have magnitude < 2^61.
        for c, p in zip(cols[j], packed):
            s += c*p
        # the diagonal entry of row j occupies the top slot, number ln-1
        t = ((rows[j] - s - (shift << (SLOT*(ln-1))) + b) & mask) ^ b
        v = memoryview(t.to_bytes(8*ln, "little")).cast("q").tolist()
        del s, t
        d = v[-1]
        if d <= 0:
            return False
        u = isqrt(d)
        h = u >> 1
        q = [(x+h)//u for x in v]
        q[-1] = u
        half.append((u+1) >> 1)
        for k, y in enumerate(q):               # q[0] belongs to column n-1
            i = n-1-k
            norm2[i] += y*y
            require(norm2[i] < limit, "slot bound")
            cols[i].append(y)
        packed.append(pack(q))
        if j & 63 == 63:
            packed = [((p + b) & mask) - b for p in packed]
    before = 0
    for j in range(n):          # row j of R: entries (i,j), i<j, and (j,i), i>j
        if shift < before + (n-1-j)*half[j]:
            return False
        before += half[j]
    return True


# --------------------------------------------------------- lemma checks

def check_lowering_lemma(n):
    """S^+S^- - S^-S^+ = 2 S^z on all basis states of n spins (exact)."""
    for s in range(1 << n):
        acc = {}
        for i in range(n):
            if s >> i & 1:                       # bit 1 = up; lower, then raise
                t = s ^ (1 << i)
                for j in range(n):
                    if not t >> j & 1:
                        w = t | (1 << j)
                        acc[w] = acc.get(w, 0) + 1
            else:                                # raise, then lower
                t = s | (1 << i)
                for j in range(n):
                    if t >> j & 1:
                        w = t ^ (1 << j)
                        acc[w] = acc.get(w, 0) - 1
        two_sz = 2*bin(s).count("1") - n
        require({k: v for k, v in acc.items() if v} == ({s: two_sz} if two_sz else {}),
                "S^+S^- commutator")


def apply_terms(terms, vec):
    out = {}
    for s, a in vec.items():
        for c, pairs in terms:
            t = s
            for i, j in pairs:
                if (t >> i ^ t >> j) & 1:
                    t ^= (1 << i) | (1 << j)
            out[t] = out.get(t, 0) + c*a
    return {k: v for k, v in out.items() if v}


def lower(vec, n):
    out = {}
    for s, a in vec.items():
        for i in range(n):
            if s >> i & 1:
                t = s ^ (1 << i)
                out[t] = out.get(t, 0) + a
    return {k: v for k, v in out.items() if v}


# ----------------------------------------------------------- certificates

def compose(p, q):
    return tuple(p[i] for i in q)


def parse_fraction(x):
    require(isinstance(x, list) and len(x) == 2 and all(map(is_int, x)) and x[1] > 0,
            "bad rational")
    return Fraction(x[0], x[1])


def load_terms(raw, n):
    """Integer coefficients times sets of disjoint pairs; no duplicates."""
    out, seen = [], set()
    for item in raw:
        require(isinstance(item, list) and len(item) == 2 and is_int(item[0]), "bad term")
        c, pi = item
        require(isinstance(pi, list) and pi, "empty term")
        used, key = [], []
        for e in pi:
            require(isinstance(e, list) and len(e) == 2 and all(map(is_int, e)), "bad pair")
            require(0 <= e[0] < e[1] < n, "pair out of range")
            used += e
            key.append((e[0], e[1]))
        require(len(set(used)) == len(used), "pairs overlap")
        key = tuple(sorted(key))
        require(key not in seen, "duplicate term")
        seen.add(key)
        out.append((c, key))
    return out


def map_pairs(pairs, p):
    return tuple(sorted(tuple(sorted((p[a], p[b]))) for a, b in pairs))


def check_group(lat, sites, group):
    n = len(sites)
    ident = tuple(range(n))
    require(all(is_int(i) for p in group for i in p), "permutation indices")
    require(group and group[0] == ident, "group must start with the identity")
    els = set(group)
    require(len(els) == len(group), "group repeats")
    for p in group:
        require(sorted(p) == list(ident), "not a permutation")
        require(lat.induces(sites, p), "not a lattice symmetry of the cluster")
    require(all(compose(a, b) in els for a in els for b in els), "group not closed")


def expand(reps, group):
    """Orbit representatives -> all terms, invariant under the group by construction."""
    table = {}
    for c, pi in reps:
        for im in {map_pairs(pi, p) for p in group}:
            require(im not in table, "representatives share an orbit")
            table[im] = c
    return table


def check_sum_rule(lat, sites, table_reps, group, ident_coeff, denom, target):
    """Orbit sums in the basis of products of S_i.S_j, using P = 1/2 + 2 S.S.

    Group elements are lattice symmetries, so one representative times its
    (group-)orbit length represents its whole orbit."""
    sums = {}
    const = Fraction(ident_coeff)
    for c, pi in table_reps:
        mult = len({map_pairs(pi, p) for p in group})
        r = len(pi)
        for sub in range(1 << r):
            chosen = tuple(sorted(tuple(sorted((sites[a], sites[b])))
                                  for k, (a, b) in enumerate(pi) if sub >> k & 1))
            m = len(chosen)
            # coefficient 2^m * (1/2)^(r-m)
            val = Fraction(c*mult*(1 << m), 1 << (r-m))
            if m == 0:
                const += val
            else:
                key, per_cell = lat.canon(chosen)
                old = sums.get(key, (Fraction(0), per_cell))
                sums[key] = (old[0] + val, per_cell)
    require(const == 0, "identity coefficient does not vanish")
    want = {}
    for name, bond in lat.bonds.items():
        key, per_cell = lat.canon(tuple([tuple(sorted(bond))]))
        want[key] = target.get(name, Fraction(0))*per_cell*denom
    for key, (tot, per_cell) in sums.items():
        require(tot == want.get(key, 0), "orbit sum rule violated")
    for key, val in want.items():
        require(val == 0 or key in sums, "coupling not represented")
    return len(sums)


def sector_plan(group, sites, lat):
    """Symmetry sectors (subgroup, real character, multiplicity).

    All sectors use real characters.  An elementary abelian subgroup of the
    cluster group is used with all of its characters; when the cluster group is
    D4 the four one-dimensional characters of D4 plus one row of its
    two-dimensional representation are used."""
    ident = group[0]
    invol = [p for p in group if p != ident and compose(p, p) == ident]
    sub = [ident]
    for p in invol:
        if p not in sub and all(compose(p, q) == compose(q, p) for q in sub):
            sub += [compose(p, q) for q in sub]

    def characters(els, gens):
        out = []
        for mask in range(1 << len(gens)):
            chi = {els[0]: 1}
            grew = True
            while grew:
                grew = False
                for g in list(chi):
                    for k, h in enumerate(gens):
                        x = compose(h, g)
                        v = -chi[g] if mask >> k & 1 else chi[g]
                        if x not in chi:
                            chi[x] = v
                            grew = True
                        elif chi[x] != v:
                            chi = None
                            break
                    if chi is None:
                        break
                if chi is None:
                    break
            if chi is not None and len(chi) == len(els):
                out.append(chi)
        return out

    def generators(els):
        gens, span = [], {els[0]}
        for p in els:
            if p not in span:
                gens.append(p)
                span = {els[0]}
                while True:
                    new = span | {compose(g, q) for g in gens for q in span}
                    if new == span:
                        break
                    span = new
        return gens

    abelian = [(sub, chi, 1) for chi in characters(sub, generators(sub))]
    if len(group) == 8 and len(sub) == 4:
        full = [(list(group), chi, 1) for chi in characters(list(group), generators(list(group)))]
        # a character of `sub` that is not invariant under conjugation by the full group
        for h, chi, _ in abelian:
            conj = None
            for g in group:
                ginv = next(x for x in group if compose(g, x) == ident)
                c2 = {q: chi[compose(compose(ginv, q), g)] for q in sub}
                if c2 != chi:
                    conj = c2
            if conj is not None:
                return full + [(h, chi, 2)], [conj]
        raise Reject("no two-dimensional sector found")
    return abelian, []


def check_sectors(plan, partners):
    """Distinct sectors are orthogonal: some common element has different characters."""
    lst = [(h, chi) for h, chi, _ in plan]
    lst += [(plan[-1][0], c) for c in partners]
    for h, chi in lst:
        for a in h:
            for b in h:
                require(chi[compose(a, b)] == chi[a]*chi[b], "not a character")
    for i in range(len(lst)):
        for j in range(i):
            require(any(g in lst[j][1] and lst[i][1][g] != lst[j][1][g] for g in lst[i][0]),
                    "sectors not orthogonal")


def bit_mover(perm):
    """Fast s -> permuted s with bit i moved to bit perm[i]."""
    n, tables = len(perm), []
    for lo in range(0, n, 8):
        t = [0]*256
        for b in range(256):
            v = 0
            for i in range(8):
                if b >> i & 1 and lo+i < n:
                    v |= 1 << perm[lo+i]
            t[b] = v
        tables.append(t)
    if len(tables) == 1:
        t0 = tables[0]
        return lambda s: t0[s]
    t0, t1 = tables
    return lambda s: t0[s & 255] | t1[s >> 8]


def positivity(n, group, plan, table, ident_coeff, denom, e_cell, stats):
    """Exact check of sum_k c_k pi_k + c_I - denom*e_cell >= 0 on the middle S^z space."""
    # Each expanded coefficient enters one bucket once per representative.
    # This bounds every partial signed sum, even in discarded columns.
    require(sum(abs(v) for v in table.values()) < SIGNED_LIMIT,
            "signed projection slot bound")
    up, full = n // 2, (1 << n) - 1
    states = [s for s in range(1 << n) if bin(s).count("1") == up]
    # integer matrix  q*(sum c pi + c_I) - p, where denom*e_cell = p/q
    tot = Fraction(denom)*e_cell
    q, p = tot.denominator, tot.numerator
    shift_const = q*ident_coeff - p
    pair_id, pair_masks, compact = {}, [], []
    for pi, c in table.items():
        ids = []
        for e in pi:
            if e not in pair_id:
                pair_id[e] = len(pair_masks)
                pair_masks.append((e[0], e[1], (1 << e[0]) | (1 << e[1])))
            ids.append(pair_id[e])
        compact.append((c, ids))
    t1 = [(c, i[0]) for c, i in compact if len(i) == 1]
    t2 = [(c, i[0], i[1]) for c, i in compact if len(i) == 2]
    t3 = [(c, i[0], i[1], i[2]) for c, i in compact if len(i) == 3]
    require(len(t1)+len(t2)+len(t3) == len(compact), "terms with more than three pairs")

    dims = 0
    by_sub = {}
    for h, chi, mult in plan:
        by_sub.setdefault(tuple(h), []).append((chi, mult))
    for h, chars in by_sub.items():
        flips = (0, 1) if n % 2 == 0 else (0,)
        els = [(g, f) for f in flips for g in h]
        movers = [bit_mover(g) for g in h]
        where, reps, osize, stab = {}, [], [], []
        for s in states:
            if s in where:
                continue
            imgs = [(m(s) ^ full) if f else m(s) for f in flips for m in movers]
            idx = len(reps)
            reps.append(s)
            stab.append([k for k, t in enumerate(imgs) if t == s])
            cnt = 0
            for k, t in enumerate(imgs):
                if t not in where:
                    where[t] = (idx, k)
                    cnt += 1
            osize.append(cnt)
        require(sum(osize) == len(states), "orbits do not partition the basis")
        nr, ne = len(reps), len(els)
        pos = [0]*(1 << n)
        for s, (i, k) in where.items():
            pos[s] = k*nr + i
        # congruence by the positive integer diagonal matrix diag(eq), chosen so that all
        # orbit vectors get nearly equal length (12*sqrt(max orbit/orbit), rounded down)
        eq = [isqrt(144*ne // o) for o in osize]
        require(min(eq) > 0, "scaling")
        sectors = []
        for chi, mult in chars:
            for sg in ((1, -1) if n % 2 == 0 else (1,)):
                sign = [chi[g]*(sg if f else 1) for g, f in els]
                keep = [i for i in range(nr) if all(sign[k] == 1 for k in stab[i])]
                dims += mult*len(keep)
                if keep:
                    sectors.append((sign, keep, {a: k for k, a in enumerate(keep)}, [],
                                    [eq[a] for a in keep]))
        dmax, amax = [0]*len(sectors), [0]*len(sectors)
        for a in range(nr):
            s0 = reps[a]
            x = [m if (s0 >> i ^ s0 >> j) & 1 else 0 for i, j, m in pair_masks]
            acc = [0]*(ne*nr)
            for c, i in t1:
                acc[pos[s0 ^ x[i]]] += c
            for c, i, j in t2:
                acc[pos[s0 ^ x[i] ^ x[j]]] += c
            for c, i, j, k in t3:
                acc[pos[s0 ^ x[i] ^ x[j] ^ x[k]]] += c
            parts = [pack(acc[k*nr:(k+1)*nr]) for k in range(ne)]
            oa = osize[a]
            for si, (sign, keep, index, rows, eqk) in enumerate(sectors):
                if a not in index:
                    continue
                r = 0
                for sgn, prt in zip(sign, parts):
                    r = r + prt if sgn == 1 else r - prt
                lst = unpack(r, nr)
                ia = index[a]
                stop = ia-1 if ia else None
                f = oa*q*eq[a]
                row = [f*lst[b]*t for b, t in zip(keep[:stop:-1], eqk[:stop:-1])]
                # Apply q, the identity and the energy shift in unbounded integers.
                row[-1] += oa*shift_const*eq[a]*eq[a]
                if row[-1] < 0:
                    raise Reject("negative diagonal entry")
                dmax[si] = max(dmax[si], row[-1])
                amax[si] = max(amax[si], max(row), -min(row))
                if len(keep) > SMALL:
                    require(amax[si] < (1 << 61), "shifted entry bound")
                rows.append(row if len(keep) <= SMALL else pack(row))
        for si, (sign, keep, index, rows, eqk) in enumerate(sectors):
            m = len(keep)
            stats["blocks"].append(m)
            if m <= SMALL:
                sq = [[0]*m for _ in range(m)]
                for i in range(m):
                    for off, val in enumerate(rows[i]):
                        sq[i][m-1-off] = sq[m-1-off][i] = val
                require(ldl_fraction(sq), "block not positive semidefinite")
                stats["ldl"] += 1
                continue
            top = max(dmax[si], 1)
            # scale so that the diagonal is close to, and below, 2^60
            mult = (1 << 60) // (top + 1)
            require(mult >= 1, "entries too large")
            require(amax[si]*mult < (1 << 61), "entry bound")
            packed = [r*mult for r in rows]         # slotwise exact, by the entry bound
            rows.clear()
            require(cholesky_dominant(packed, top*mult, m << 29), "block not positive")
            stats["chol"] += 1
    require(dims == len(states), "sector dimensions do not add up")


def verify_lower(cert, lattices):
    require(isinstance(cert, dict) and set(cert) == {
        "kind", "lattice", "couplings", "sites", "group", "denominator",
        "identity", "terms", "e_lb"} and cert["kind"] == "lower", "lower fields")
    lat = lattices.setdefault(cert["lattice"], None) or Lattice(cert["lattice"])
    lattices[cert["lattice"]] = lat
    sites = [tuple(s) for s in cert["sites"]]
    n = len(sites)
    require(2 <= n <= 16 and len(set(sites)) == n, "bad cluster")
    require(all(len(s) == 2 and is_int(s[0]) and is_int(s[1]) and lat.site(s) for s in sites),
            "not lattice sites")
    denom, ident = cert["denominator"], cert["identity"]
    require(is_int(denom) and denom > 0 and is_int(ident), "bad denominator")
    couplings = cert["couplings"]
    require(isinstance(couplings, dict) and set(couplings) == set(lat.bonds),
            "lower couplings")
    target = {k: parse_fraction(v) for k, v in couplings.items()}
    require(target["J1"] == 1, "J1")
    group = [tuple(p) for p in cert["group"]]
    check_group(lat, sites, group)
    reps = load_terms(cert["terms"], n)
    table = expand(reps, group)
    norb = check_sum_rule(lat, sites, reps, group, ident, denom, target)
    # explicit [W, S^-] = 0 on basis states: the polarised state, three others, and
    # every basis state when the cluster is small
    terms = [(c, pi) for pi, c in table.items()]
    sample = [(1 << n) - 1, (1 << ((n+1)//2)) - 1,
              int("5"*((n+3)//4), 16) & ((1 << n)-1), (1 << (n-1)) | 1]
    for s in range(1 << n) if n <= 8 else sample:
        v = {s: 1}
        require(lower(apply_terms(terms, v), n) == apply_terms(terms, lower(v, n)),
                "W does not commute with S^-")
    plan, partners = sector_plan(group, sites, lat)
    check_sectors(plan, partners)
    e_site = parse_fraction(cert["e_lb"])
    stats = {"blocks": [], "ldl": 0, "chol": 0}
    positivity(n, group, plan, table, ident, denom, e_site*lat.cell, stats)
    return e_site, {"sites": n, "terms": len(table), "orbits": norb,
                    "blocks": len(stats["blocks"]), "max_block": max(stats["blocks"]),
                    "ldl": stats["ldl"], "chol": stats["chol"]}


def torus_check(cert, nstates=2):
    """Independent end-to-end check of the bookkeeping (option --torus-check).

    On an L x L periodic lattice the sum of all translates and point-group images of
    W, divided by the point-group order, is applied to explicit basis states and
    compared with H built directly from the bond list.  No orbit counting is used."""
    lat = Lattice(cert["lattice"])
    sites = [tuple(x) for x in cert["sites"]]
    n, denom = len(sites), cert["denominator"]
    group = [tuple(p) for p in cert["group"]]
    table = expand(load_terms(cert["terms"], n), group)
    target = {k: parse_fraction(v) for k, v in cert["couplings"].items()}
    ext = max(max(p[i] for p in sites) - min(p[i] for p in sites) for i in (0, 1))
    size = 2*ext + 3
    size += size % lat.period
    ys = range(1) if lat.name == "chain" else range(size)
    ix = {}
    for x in range(size):
        for y in ys:
            if lat.site((x, y)):
                ix[(x, y)] = len(ix)
    ny = len(ys)
    images = []
    for g in lat.pg:
        q = [act(g, p) for p in sites]
        for tx in range(0, size, lat.period):
            for ty in range(0, ny, lat.period):
                im = [ix[((p[0]+tx) % size, (p[1]+ty) % ny)] for p in q]
                require(len(set(im)) == n, "cluster does not embed")
                images.append(im)
    bonds = {}
    for name, (a, b) in lat.bonds.items():
        for g in lat.pg:
            u, v = act(g, a), act(g, b)
            for tx in range(0, size, lat.period):
                for ty in range(0, ny, lat.period):
                    e = tuple(sorted((ix[((u[0]+tx) % size, (u[1]+ty) % ny)],
                                      ix[((v[0]+tx) % size, (v[1]+ty) % ny)])))
                    require(bonds.get(e, name) == name, "bond clash on torus")
                    bonds[e] = name
    ns, seed = len(ix), 20261230
    terms = list(table.items())
    for _ in range(nstates):
        state = 0
        for i in range(ns):
            seed = (seed*6364136223846793005 + 1442695040888963407) % (1 << 64)
            state |= (seed >> 63) << i
        left = {state: cert["identity"]*len(images)}
        for im in images:
            sp = [state >> i & 1 for i in im]
            ms = [1 << i for i in im]
            for pi, c in terms:
                t = state
                for i, j in pi:
                    if sp[i] != sp[j]:
                        t ^= ms[i] | ms[j]
                left[t] = left.get(t, 0) + c
        right = {}
        for (a, b), name in bonds.items():
            w = target.get(name, Fraction(0))
            if (state >> a ^ state >> b) & 1:
                right[state] = right.get(state, 0) - w*Fraction(1, 4)
                t = state ^ (1 << a) ^ (1 << b)
                right[t] = right.get(t, 0) + w*Fraction(1, 2)
            else:
                right[state] = right.get(state, 0) + w*Fraction(1, 4)
        for t in set(left) | set(right):
            require(Fraction(left.get(t, 0), denom*len(lat.pg)) == right.get(t, 0),
                    "torus identity fails")
    return size, ns


def verify_upper(cert):
    """Product of copies of one cluster state on a tiling of the square lattice.

    The state has S^z=0 and definite spin-flip parity, so <S_i>=0 on every site
    and all bonds between tiles have zero expectation."""
    require(isinstance(cert, dict) and set(cert) == {
        "kind", "lattice", "couplings", "tile", "amplitudes", "e_ub"}
        and cert["kind"] == "upper", "upper fields")
    require(cert["lattice"] == "square", "upper bounds are for the square lattice")
    couplings = cert["couplings"]
    require(isinstance(couplings, dict) and set(couplings) == {"J1", "J2"},
            "upper couplings")
    lx, ly = cert["tile"]
    require(is_int(lx) and is_int(ly) and lx > 0 and ly > 0 and lx*ly <= 16, "tile")
    n = lx*ly
    j2 = parse_fraction(cert["couplings"]["J2"])
    require(parse_fraction(cert["couplings"]["J1"]) == 1, "J1")
    ix = {(x, y): x*ly+y for x in range(lx) for y in range(ly)}
    bonds = [(ix[a], ix[b], w) for a in ix for dx, dy, w in
             ((1, 0, 0), (0, 1, 0), (1, 1, 1), (1, -1, 1))
             for b in [(a[0]+dx, a[1]+dy)] if b in ix]
    full = (1 << n) - 1
    vec = {}
    for s, a in cert["amplitudes"]:
        require(is_int(s) and is_int(a) and 0 <= s <= full and bin(s).count("1")*2 == n, "state")
        # generate the orbit under reflections (and transposition for a square tile)
        im = {s, s ^ full}
        maps = [[ix[(lx-1-x, y)] for x in range(lx) for y in range(ly)],
                [ix[(x, ly-1-y)] for x in range(lx) for y in range(ly)]]
        if lx == ly:
            maps.append([ix[(y, x)] for x in range(lx) for y in range(ly)])
        grew = True
        while grew:
            new = {sum(1 << m[i] for i in range(n) if t >> i & 1) for t in im for m in maps}
            grew = not new <= im
            im |= new
        for t in im:
            require(t not in vec, "amplitude given twice")
            vec[t] = a
    norm = sum(a*a for a in vec.values())
    require(norm > 0, "zero vector")
    e = [0, 0]      # four times the energy
    for s, a in vec.items():
        for i, j, w in bonds:
            if (s >> i ^ s >> j) & 1:
                e[w] += a*(2*vec.get(s ^ (1 << i) ^ (1 << j), 0) - a)
            else:
                e[w] += a*a
    val = (Fraction(e[0]) + j2*e[1])*Fraction(1, 4*n*norm)
    ub = parse_fraction(cert["e_ub"])
    require(val <= ub, "upper bound not met")
    return ub


def dec(fr, digits=9):
    """Decimal string rounded toward minus infinity, integers only."""
    v = fr.numerator*10**digits // fr.denominator
    s = str(abs(v)).rjust(digits+1, "0")
    return ("-" if v < 0 else "") + s[:-digits] + "." + s[-digits:]


def coupling_key(cert):
    c = {k: parse_fraction(v) for k, v in cert["couplings"].items()}
    return (cert["lattice"], c.get("J2", Fraction(0)))


def unique_fields(pairs):
    fields = dict(pairs)
    require(len(fields) == len(pairs), "repeated JSON key")
    return fields


def read_certificate(raw):
    return json.loads(raw, parse_float=_no_float, parse_constant=_no_float,
                      object_pairs_hook=unique_fields)


def process(name, folder):
    """Verify one file.  Returns (ok, kind, key, [num, den], text)."""
    with open(os.path.join(folder, name), "rb") as fh:
        raw = fh.read()
    head = "%s sha256=%s" % (name, hashlib.sha256(raw).hexdigest()[:16])
    try:
        cert = read_certificate(raw)
        if cert["kind"] == "lower":
            e, info = verify_lower(cert, {})
            text = "PASS %s\n     e0/site >= %d/%d  (= %s...)\n     %s" % (
                head, e.numerator, e.denominator, dec(e),
                " ".join("%s=%d" % kv for kv in info.items()))
        else:
            require(cert["kind"] == "upper", "unknown kind")
            e = verify_upper(cert)
            text = "PASS %s\n     e0/site <= %d/%d  (= %s...)" % (
                head, e.numerator, e.denominator, dec(e))
        lat, j2 = coupling_key(cert)
        return True, cert["kind"], [lat, j2.numerator, j2.denominator], \
            [e.numerator, e.denominator], text
    except (Reject, KeyError, TypeError, ValueError, OverflowError, IndexError) as exc:
        return False, "", [], [], "FAIL %s: %s" % (head, exc)


def run_all(names, folder, jobs):
    """Verify the files in forked workers (whole files, no shared state); keep order.

    A worker that dies or returns nothing counts as a failure."""
    if jobs <= 1 or len(names) <= 1 or not hasattr(os, "fork"):
        return [process(n, folder) for n in names]
    # largest files first, so that the long verifications start immediately
    queue = sorted(names, key=lambda n: (-os.path.getsize(os.path.join(folder, n)), n))
    results, live = {}, {}
    while queue or live:
        while queue and len(live) < jobs:
            name = queue.pop(0)
            rd, wr = os.pipe()
            pid = os.fork()
            if pid == 0:
                code = 1
                try:
                    os.close(rd)
                    data = json.dumps(process(name, folder)).encode()
                    with os.fdopen(wr, "wb") as out:
                        out.write(data)
                    code = 0
                finally:
                    os._exit(code)
            os.close(wr)
            live[pid] = (name, rd)
        pid, status = os.wait()
        name, rd = live.pop(pid)
        with os.fdopen(rd, "rb") as inp:
            data = inp.read()
        if status == 0 and data:
            results[name] = json.loads(data)
        else:
            results[name] = (False, "", [], [], "FAIL %s: worker died" % name)
    return [results[n] for n in names]


def main(argv):
    base = os.path.dirname(os.path.abspath(__file__))
    folder = os.path.join(base, "certificates")
    jobs = min(8, os.cpu_count() or 1)
    if "--torus-check" in argv:
        _self_test_packing()
        bad = 0
        for name in sorted(f for f in os.listdir(folder) if f.endswith(".json")):
            try:
                with open(os.path.join(folder, name), "rb") as fh:
                    cert = read_certificate(fh.read())
                if cert["kind"] == "upper":
                    verify_upper(cert)
                    continue
                verify_lower(cert, {})
                print("torus check %s: L=%d, %d sites: ok" % ((name,) + torus_check(cert)))
            except (Reject, KeyError, TypeError, ValueError, OverflowError, IndexError) as exc:
                bad += 1
                print("torus check %s: FAIL %s" % (name, exc))
            sys.stdout.flush()
        return 1 if bad else 0
    names = []
    for a in argv:
        if a.startswith("--jobs="):
            jobs = int(a[7:])
        else:
            names.append(a)
    names = names or sorted(f for f in os.listdir(folder) if f.endswith(".json"))
    _self_test_packing()
    for k in range(1, 7):
        check_lowering_lemma(k)
    print("lemma check: [S^+,S^-]=2S^z on all basis states of 1..6 spins: ok")
    sys.stdout.flush()
    lows, ups, bad = {}, {}, 0
    for ok, kind, key, val, text in run_all(names, folder, jobs):
        print(text)
        if ok is not True:
            bad += 1
            continue
        store = lows if kind == "lower" else ups
        store.setdefault((key[0], Fraction(key[1], key[2])), []).append(Fraction(val[0], val[1]))
    # Every lattice here has a nearest-neighbour dimer covering whose product-of-singlets
    # state has energy -3/8 per site, so -3/8 is always an upper bound.
    for key in sorted(lows):
        lo, hi = max(lows[key]), min(ups.get(key, []) + [Fraction(-3, 8)])
        if lo < hi or (lo == hi and key == ("chain", Fraction(1, 2))):
            print("window %s J2=%s: %s <= e0 <= %s" % (key[0], key[1], dec(lo), dec(hi)))
        else:
            bad += 1
            print("FAIL window %s J2=%s" % key)
    print("RESULT: %s (%d files)" % ("ALL VERIFIED" if bad == 0 else "%d FAILURES" % bad,
                                     len(names)))
    return 0 if bad == 0 else 1


def _no_float(s):
    raise Reject("floating-point literal in certificate: " + s)


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
