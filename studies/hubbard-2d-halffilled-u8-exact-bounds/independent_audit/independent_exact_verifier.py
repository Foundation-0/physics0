#!/usr/bin/env python3
"""Blinded rational Hubbard audit. No reference verifier or Lean data are inputs.
The two positional files, if supplied, are in order 130 then 150. External
targets are compared only AFTER reconstructing the exact energy floor.
"""
import os
os.environ["CUDA_VISIBLE_DEVICES"] = ""
import gzip
import json
import sys
from collections import defaultdict
from fractions import Fraction
from functools import cache, lru_cache
from itertools import permutations, product
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
FILES = [ROOT / ("cert_" + s + ".json.gz") for s in ("halffilled_u8", "fF150")]
TARGETS = (Fraction(-41933872420224234341557, 75557863725914323419136),
           Fraction(-669497305724815777794505, 1208925819614629174706176))


class Rejected(ValueError):
    pass


def check(ok, reason):
    if not ok:
        raise Rejected(reason)


def unique(items):
    d = dict(items)
    check(len(d) == len(items), "duplicate JSON key")
    return d


def bad_number(token):
    raise Rejected("non-integer JSON number")


def parse(raw):
    return json.loads(raw, object_pairs_hook=unique, parse_float=bad_number,
                      parse_constant=bad_number)


def load(path):
    with gzip.open(path, "rb") as stream:
        return parse(stream.read())


def integer(v, base=10):
    check(type(v) is str and 0 < len(v) <= 64, "integer encoding")
    try:
        n = int(v, base)
    except ValueError as exc:
        raise Rejected("invalid digits") from exc
    check(v == (str(n) if base == 10 else format(n, "x")), "noncanonical integer")
    return n


def seq(x, lo, hi):
    check(type(x) is list and lo <= len(x) <= hi, "list dimensions")
    return x


def coords(a, n):
    seq(a, n, n)
    check(all(type(i) is int for i in a), "noninteger coordinates or indices")
    return tuple(a)


def edge(a):
    x, y, u, v = coords(a, 4)
    return ((x, y), (u, v))


# Generate the spatial group on the two basis vectors, independent of bit tables.
O = (0, 0)
X = (1, 0)
Y = (0, 1)
G = range(8)


@cache
def move(g, p):
    x, y = p
    return ((x, y), (-y, x), (-x, -y), (y, -x),
            (-x, y), (x, -y), (y, x), (-y, -x))[g]


BASIS = tuple((move(g, X), move(g, Y)) for g in G)
COMPOSE = tuple(tuple(BASIS.index((move(g, a), move(g, b))) for a, b in BASIS) for g in G)
REL = tuple(tuple(COMPOSE[g].index(h) for h in G) for g in G)
BLOCKS = {
    "A1": (1, (1, 1, 1, 1, 1, 1, 1, 1)),
    "A2": (1, (1, 1, 1, 1, -1, -1, -1, -1)),
    "B1": (1, (1, -1, 1, -1, 1, 1, -1, -1)),
    "B2": (1, (1, -1, 1, -1, -1, -1, 1, 1)),
    "E":  (2, (1, 0, -1, 0, -1, 1, 0, 0)),
}


def act(g, d):
    return tuple((move(g, a), move(g, b)) for a, b in d)


def adj(d):
    return tuple((b, a) for a, b in d)


def rebase(d):
    if not d:
        return ()
    x = min(min(a, c) for (a, b), (c, e) in d)
    y = min(min(b, e) for (a, b), (c, e) in d)
    return tuple(sorted(((a-x, b-y), (c-x, e-y)) for (a, b), (c, e) in d))


# Real moments in the equally averaged D4 state. A pair permutation causes
# two fermion permutations, so has positive sign. Adjoint is global only.
classes = {(): ()}


def canon(d):
    u = rebase(d)
    if u not in classes:
        orbit = {rebase(act(g, z)) for z in (u, adj(u)) for g in G}
        representative = min(orbit)
        for v in orbit:
            classes[v] = representative
    return classes[u]


UNIT, RHO, HOP, DOUBLE = (), ((O, O),), canon(((O, X),)), ((O, O), (O, O))


def geometry():
    check(len(set(BASIS)) == 8, "group cardinality")
    # Recover the on-site operators in the explicit-spin CAR basis.
    local = defaultdict(int)
    n_up = Eword(RHO, (0,))
    n_down = Eword(RHO, (1,))
    fock(n_up+n_down, local, 2)
    check(dict(spin_E(DOUBLE)) == dict(local), "double occupancy normalization")
    local.clear()
    fock(n_up, local)
    fock(n_down, local)
    check(dict(spin_E(RHO)) == dict(local), "density normalization")
    check(all(canon(((a, b),)) == HOP for p in (X, Y) for a, b in ((O, p), (p, O))),
          "bond normalization")
    for g, (u, v) in enumerate(BASIS):
        check(move(g, O) == O and abs(u[0]*v[1]-u[1]*v[0]) == 1
              and u[0]*v[0]+u[1]*v[1] == 0, "site map")
        check({u, v, move(g, (-1, 0)), move(g, (0, -1))}
              == {X, Y, (-1, 0), (0, -1)}, "hopping shell")
        check(sorted(COMPOSE[g]) == sorted(COMPOSE[h][g] for h in G) == list(G),
              "group permutation")
        # Only translation is used to compare the Hermitian bonds here.
        check(sorted(rebase(((a, b),)) for p in (u, v) for a, b in ((O, p), (p, O)))
              == sorted(rebase(((a, b),)) for p in (X, Y) for a, b in ((O, p), (p, O))),
              "Hamiltonian not preserved")
        for h in G:
            check(COMPOSE[g][REL[g][h]] == h, "relative action")


@cache
def projection(label, a, b):
    # Expand both group sums, histogram by relative orientation of images.
    wt, phi = BLOCKS[label]
    out = [0]*8
    for g, h in product(G, repeat=2):
        out[REL[COMPOSE[g][a]][COMPOSE[h][b]]] += wt*phi[g]*phi[h]
    return tuple(out)


# Pauli entries represented by (real, imaginary) integer pairs.
I, Z, ONE, NEG = (0, 1), (0, 0), (1, 0), (-1, 0)
PAULI = (((Z, ONE), (ONE, Z)), ((Z, (0, -1)), (I, Z)), ((ONE, Z), (Z, NEG)))


def cmul(x, y):
    a, b = x
    c, d = y
    return a*c-b*d, a*d+b*c


def csum(xs):
    r = i = 0
    for a, b in xs:
        r += a
        i += b
    return r, i


def pauli_test():
    tensor = {}
    for a, b, c, d in product(range(2), repeat=4):
        r, i = csum(cmul(m[b][a], m[c][d]) for m in PAULI)
        check(i == 0 and r == 2*(a == c and b == d)-(a == b and c == d), "Pauli completeness")
        if r:
            tensor[a, b, c, d] = r
    for a, b in product(range(3), repeat=2):
        for s, t in product(range(2), repeat=2):
            z = csum(cmul(PAULI[a][s][u], PAULI[b][u][t]) for u in range(2))
            expected = (int(s == t), 0) if a == b else cmul(
                (0, 1 if (b-a) % 3 == 1 else -1), PAULI[3-a-b][s][t])
            check(z == expected, "Pauli multiplication")
    return tensor


TENSOR = pauli_test()


def sign(order):
    return (-1)**sum(x > y for j, x in enumerate(order) for y in order[j+1:])


# Engine 1. A letter is (creation flag, site, spin-summation label).
# Branch at a neighboring c c* inversion. In the delta branch, join
# spin lines, or count a closed spin loop. Keep coincident terms until
# the second engine checks the operator identity in the physical CAR.
def wick(word, coeff, out):
    for i in range(len(word)-1):
        u, v = word[i:i+2]
        if u[0] or not v[0]:
            continue
        before, after = word[:i], word[i+2:]
        wick(before+(v, u)+after, -coeff, out)
        if u[1] == v[1]:
            rest = before+after
            if u[2] == v[2]:
                wick(rest, 2*coeff, out)
            else:
                wick(tuple((c, x, u[2] if s == v[2] else s) for c, x, s in rest),
                     coeff, out)
        return
    n = len(word)//2
    left, right = word[:n], word[n:][::-1]
    order = [s for _, _, s in left]
    ranks = [order.index(s) for _, _, s in right]
    check(sorted(ranks) == list(range(n)), "unpaired spin line")
    out.append((coeff*sign(ranks), tuple(sorted((left[r][1], t[1]) for r, t in zip(ranks, right)))))


# Engine 2. Explicit spin-orbitals, without a spin-line product formula.
# Insert the next letter at the RIGHT of a canonical word. An annihilator
# goes in ascending order. A creator can contract with any matching
# annihilator or pass all annihilators to enter the creator list.
def fock(word, out, coeff=1, creators=(), annihilators=()):
    if not word:
        out[creators, annihilators] += coeff
        return
    (create, x, s), tail = word[0], word[1:]
    m = (x, s)
    if create:
        if m in annihilators:
            i = annihilators.index(m)
            fock(tail, out, coeff*(-1)**(len(annihilators)-i-1),
                 creators, annihilators[:i]+annihilators[i+1:])
        if m not in creators:
            flips = len(annihilators)+sum(v > m for v in creators)
            fock(tail, out, coeff*(-1)**flips, tuple(sorted(creators+(m,))), annihilators)
    elif m not in annihilators:
        flips = sum(v > m for v in annihilators)
        fock(tail, out, coeff*(-1)**flips, creators, tuple(sorted(annihilators+(m,))))


def Eword(d, labels):
    return (tuple((True, a, s) for (a, b), s in zip(d, labels)) +
            tuple((False, b, s) for (a, b), s in zip(d, labels))[::-1])


@cache
def spin_E(d):
    # Evaluate an already normal ordered E, summing all physical spins.
    result = defaultdict(int)
    for spins in product((0, 1), repeat=len(d)):
        left = tuple((p, s) for (p, q), s in zip(d, spins))
        right = tuple((q, s) for (p, q), s in zip(d, spins))[::-1]
        if len(set(left)) == len(set(right)) == len(d):
            result[tuple(sorted(left)), tuple(sorted(right))] += sign(left)*sign(right)
    return tuple(result.items())


def dagger(w):
    return tuple((not c, x, s) for c, x, s in reversed(w))


def seed_word(sec, seed, inside, a, b):
    (i, j), *d = seed
    dressing = Eword(d, inside)
    if sec == 2:
        return ((True, i, a),) + dressing + ((False, j, b),)
    w = dressing + ((False, i, a),)
    return w if sec == 0 else dagger(w)


@cache
def algebra(sec, x, y):
    # x,y are relabelled by first occurrence. Only equality of sites
    # matters for CAR, so a single checked pattern covers all embeddings.
    n, m = len(x)-1, len(y)-1

    def word(labels, a, b, c, d):
        return (dagger(seed_word(sec, x, labels[:n], a, b)) +
                seed_word(sec, y, labels[n:], c, d))

    summed = []
    names = tuple(range(n+m))
    if sec == 2:
        wick(word(names, -1, -2, -1, -2), 2, summed)
        wick(word(names, -1, -1, -2, -2), -1, summed)
    else:
        wick(word(names, -1, -1, -1, -1), 1, summed)

    delta = defaultdict(int)
    for spins in product((0, 1), repeat=n+m):
        if sec == 2:
            for abcd, w in TENSOR.items():
                fock(word(spins, *abcd), delta, w)
        else:
            for s in (0, 1):
                fock(word(spins, s, s, s, s), delta)
    for w, edges in summed:
        for monomial, a in spin_E(edges):
            delta[monomial] -= w*a
    check(not any(delta.values()), "spin resolved CAR mismatch")
    return tuple(summed)


def generic(edges):
    index = {}
    pat = tuple((index.setdefault(a, len(index)), index.setdefault(b, len(index))) for a, b in edges)
    return pat, tuple(index)


def ordered(sec, x, y):
    pat, sites = generic(x+y)
    for w, d in algebra(sec, pat[:len(x)], pat[len(x):]):
        yield w, tuple((sites[i], sites[j]) for i, j in d)


@cache
def kernels(sec, x, y):
    return tuple(tuple((w, canon(d)) for w, d in ordered(sec, x, act(k, y))) for k in G)


def ward_terms(d, indices):
    targets = [d[i][1] for i in indices]
    for perm in permutations(targets):
        z = list(d)
        for i, v in zip(indices, perm):
            z[i] = (z[i][0], v)
        yield tuple(z)


@cache
def ward_zero(pattern, indices):
    delta = defaultdict(int)
    for d in ward_terms(pattern, indices):
        for monomial, coeff in spin_E(d):
            delta[monomial] += coeff
    check(not any(delta.values()), "Ward failed in spin-orbital basis")


def read_ward(rows):
    seen = set()
    out = []
    for row in seq(rows, 1, 10000):
        xyz, sel, w = seq(row, 3, 3)
        seq(xyz, 12, 20)
        check(len(xyz) % 4 == 0, "Ward degree")
        d = tuple(edge(xyz[i:i+4]) for i in range(0, len(xyz), 4))
        idx = coords(sel, 3)
        check(0 <= idx[0] < idx[1] < idx[2] < len(d), "Ward positions")
        check((d, idx) not in seen, "duplicate Ward")
        seen.add((d, idx))
        w = integer(w)
        check(w != 0, "zero Ward weight")
        ward_zero(generic(d)[0], idx)
        out.append((d, idx, w))
    return tuple(out)


def read_block(b, label, size):
    check(type(b) is dict and set(b) == {"irrep", "cols", "L"} and b["irrep"] == label,
          "block label or fields")
    keys = tuple(coords(c, 2) for c in seq(b["cols"], 1, 2*size))
    check(tuple(sorted(set(keys))) == keys, "duplicate or unordered row")
    check(all(0 <= i < size and 0 <= g < BLOCKS[label][0] for i, g in keys), "row index")
    rows = tuple(tuple(integer(s, 16) for s in seq(row, i+1, i+1))
                 for i, row in enumerate(seq(b["L"], len(keys), len(keys))))
    check(all(row[-1] > 0 for row in rows), "Cholesky diagonal")
    return label, keys, rows


def decode(d):
    check(type(d) is dict and set(d) == {"model", "U", "density", "scale", "mu", "orbits",
                                       "triplets", "sectors", "ward"}, "schema")
    check(d["model"] == "2D square Hubbard, t=1, half filling" and
          type(d["U"]) is int and d["U"] == 8 and coords(d["density"], 2) == (1, 1),
          "Hamiltonian or density")
    scale, mu = integer(d["scale"]), integer(d["mu"])
    check(scale > 0, "scale")
    charged = []
    for z in seq(d["orbits"], 1, 512):
        ds, p = seq(z, 2, 2)
        r = coords(p, 2)
        charged.append(((r, r),)+tuple(map(edge, seq(ds, 0, 2))))
    neutral = [tuple(map(edge, seq(z, 1, 2))) for z in seq(d["triplets"], 1, 512)]
    sectors = []
    for seeds, bl in zip((charged, charged, neutral), seq(d["sectors"], 3, 3)):
        check(len(seeds) == len(set(seeds)), "duplicate seed")
        blocks = tuple(read_block(b, label, len(seeds)) for label, b in
                       zip(BLOCKS, seq(bl, 5, 5)))
        check(blocks[0][1] == tuple((i, 0) for i in range(len(seeds))), "incomplete A1")
        sectors.append((tuple(seeds), blocks))
    return scale, mu, tuple(sectors), read_ward(d["ward"])


@lru_cache(maxsize=48)
def gram(block):
    label, keys, rows = block
    # Explicit positive-weight column squares. Every upper triangle
    # coefficient is the dot product over all columns (zeros implicit).
    check(BLOCKS[label][0] > 0, "block weight")
    return tuple(tuple(sum(a*b for a, b in zip(r, s)) for s in rows[i:])
                 for i, r in enumerate(rows))


def weights(blocks, size):
    # For different seeds use the forward row pair twice (real adjoint).
    # Within one seed include both orders of DISTINCT projection rows.
    table = [[ [0]*8 for j in range(i, size)] for i in range(size)]
    for block in blocks:
        label, keys, _ = block
        for r, row in enumerate(gram(block)):
            i, a = keys[r]
            for s, v in enumerate(row, r):
                j, b = keys[s]
                z = table[i][j-i]
                p = projection(label, a, b)
                q = projection(label, b, a) if i == j and r != s else None
                factor = v if i == j else 2*v
                for k in G:
                    z[k] += factor*(p[k]+q[k] if q else p[k])
    return table


@lru_cache(maxsize=9)
def sector_sum(sec, seeds, blocks):
    coeffs = defaultdict(int)
    branches = pairs = 0
    for i, row in enumerate(weights(blocks, len(seeds))):
        for j, factors in enumerate(row, i):
            for w, terms in zip(factors, kernels(sec, seeds[i], seeds[j])):
                pairs += 1
                branches += len(terms)
                for a, key in terms:
                    coeffs[key] += w*a
    check(pairs == 4*len(seeds)*(len(seeds)+1), "incomplete pair coverage")
    return tuple(coeffs.items()), pairs, branches


def reconstruct(doc):
    geometry()
    scale, mu, sectors, ward = decode(doc)
    totals = defaultdict(int)
    stats = []
    for sec, (seeds, blocks) in enumerate(sectors):
        coeff, pairs, branches = sector_sum(sec, seeds, blocks)
        for k, w in coeff:
            totals[k] += w
        stats.append(dict(seeds=len(seeds), dimensions=[len(b[1]) for b in blocks],
                          orientations=pairs, wick_terms=branches))
    for d, idx, w in ward:
        for z in ward_terms(d, idx):
            totals[canon(z)] += 8*w
    # Units here are 8*scale, and expectations use the normalized D4
    # average. Reconstruct the density multiplier, never assume mu=4*scale.
    check(totals[RHO] == -8*mu, "density multiplier")
    unit = 8*scale
    fixed = totals[UNIT]+totals[RHO]
    heads = [totals[k] for k in (UNIT, RHO, HOP, DOUBLE)]
    # h = -4 HOP + 4 DOUBLE. For each leftover E(d), pay the rigorous
    # upper bound 2^|d| on the absolute moment, including both head errors.
    del totals[UNIT], totals[RHO]
    totals[HOP] += 4*unit
    totals[DOUBLE] -= 4*unit
    cost = defaultdict(int)
    count = defaultdict(int)
    for d, w in totals.items():
        if w:
            cost[len(d)] += abs(w) << len(d)
            count[len(d)] += 1
    penalty = sum(cost.values())
    e = Fraction(-fixed-penalty, unit)
    # An optional strictness check for arbitrary tilings. On physical
    # states at density 1, 0 <= 2 <n_up n_down> <= 1, instead of |.| <= 4.
    gain = 4*abs(totals[DOUBLE])-max(0, totals[DOUBLE])
    return dict(standard=str(e), PH=str(e-2), scale=scale, mu=mu,
                sectors=stats, ward=len(ward), ward_terms=6*len(ward),
                classes=len(totals)+2, heads=heads, fixed=fixed, penalty=penalty,
                cost_by_degree=dict(cost), nonzero_by_degree=dict(count),
                hopping_error=totals[HOP], double_error=totals[DOUBLE],
                physical_gain=str(Fraction(gain, unit)))


def verify(doc, target):
    result = reconstruct(doc)
    check(Fraction(result["standard"]) == target, "external target mismatch: "+result["standard"])
    return result


def main():
    paths = sys.argv[1:] or FILES
    check(len(paths) == 2, "expected two files")
    results = [verify(load(path), target) for path, target in zip(paths, TARGETS)]
    print(json.dumps(results, sort_keys=True, indent=2))


if __name__ == "__main__":
    try:
        main()
    except (Rejected, OSError, ValueError, EOFError) as error:
        sys.exit("REJECTED " + str(error))
