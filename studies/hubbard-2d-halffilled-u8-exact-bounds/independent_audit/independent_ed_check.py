#!/usr/bin/env python3
"""Finite Fock-space ED. Integer characteristic polynomials and rational root isolation."""
import os
os.environ["CUDA_VISIBLE_DEVICES"] = ""
import json
from collections import defaultdict
from fractions import Fraction
from itertools import combinations, product

U = 8
DECIMALS = 14
SCALE = 10**DECIMALS
CANDIDATES = (Fraction(-41933872420224234341557, 75557863725914323419136),
              Fraction(-669497305724815777794505, 1208925819614629174706176))


def require(x, msg):
    if not x:
        raise ArithmeticError(msg)


def bonds(w, h, kind):
    out = []
    for x, y in product(range(w), range(h)):
        for u, v in ((x+1, y), (x, y+1)):
            if kind == "open" and (u == w or v == h):
                continue
            out.append(tuple(sorted((y*w+x, (v % h)*w+(u % w)))))
    return sorted(set(out)) if kind == "simple" else sorted(out)


def hop(state, i, j):
    # c_i^* c_j in up-then-down mode order, applied right to left.
    if (state >> j) & 1 and not (state >> i) & 1:
        removed = state ^ (1 << j)
        flips = (state & ((1 << j)-1)).bit_count() + (removed & ((1 << i)-1)).bit_count()
        return removed | (1 << i), (-1)**flips
    return None


def build(n, edges, basis, ph):
    index = {v: i for i, v in enumerate(basis)}
    matrix = []
    for v in basis:
        col = defaultdict(int)
        for i in range(n):
            u, d = (v >> i) & 1, (v >> (n+i)) & 1
            col[index[v]] += (U//4)*(2*u-1)*(2*d-1) if ph else U*u*d
        for a, b in edges:
            for start in (0, n):
                for r, s in ((a, b), (b, a)):
                    z = hop(v, start+r, start+s)
                    if z:
                        dest, parity = z
                        col[index[dest]] -= parity
        matrix.append(dict(col))
    require(all(matrix[j].get(i, 0) == a for i, col in enumerate(matrix)
                for j, a in col.items()), "non-Hermitian")
    return matrix


def blocks(w, h, basis, matrix):
    # The two rectangular reflections and the spin exchange commute.
    # Form all 8 character projectors on each signed Fock basis orbit.
    n = w*h
    index = {v: i for i, v in enumerate(basis)}
    seen = set()
    parts = [[] for _ in range(8)]
    for k, state in enumerate(basis):
        if k in seen:
            continue
        orbit = []
        for g in range(8):
            sites = []
            for i in range(2*n):
                if state & (1 << i):
                    s, p = divmod(i, n)
                    y, x = divmod(p, w)
                    if g & 1:
                        x = w-1-x
                    if g & 2:
                        y = h-1-y
                    if g & 4:
                        s = 1-s
                    sites.append(s*n+y*w+x)
            dest = index[sum(1 << j for j in sites)]
            seen.add(dest)
            parity = (-1)**sum(i > j for a, i in enumerate(sites) for j in sites[a+1:])
            orbit.append((dest, parity))
        family = []
        for char in range(8):
            vector = defaultdict(int)
            for g, (j, parity) in enumerate(orbit):
                vector[j] += parity*(-1)**((char & g).bit_count())
            if vector[k]:
                v = {j: a//vector[k] for j, a in vector.items()}
                require(all(abs(a) == 1 for a in v.values()), "projector")
                require(all(sum(v[j]*q[j] for j in v) == 0 for q in family), "orthogonality")
                family.append(v)
                parts[char].append(v)
            else:
                require(not any(vector.values()), "partial projector")
        require(len(family) == len(set(j for j, _ in orbit)), "orbit dimension")
    require(sum(map(len, parts)) == len(basis), "incomplete basis")
    for vectors in parts:
        if not vectors:
            continue
        block = []
        for v in vectors:
            image = defaultdict(int)
            for j, a in v.items():
                for i, b in matrix[j].items():
                    image[i] += a*b
            column = {}
            for r, q in enumerate(vectors):
                t = next(iter(q))
                factor = image[t]*q[t]
                if factor:
                    column[r] = factor
                    for j, a in q.items():
                        image[j] -= a*factor
            require(not any(image.values()), "cross-block coupling")
            block.append(column)
        yield block


def characteristic(block):
    # Newton identities for det(z I - B). B can be nonsymmetric in the
    # unnormalized orbit basis, but is similar to a real symmetric matrix.
    n = len(block)
    power = [[int(i == j) for j in range(n)] for i in range(n)]
    traces, poly = [], [1]
    for k in range(1, n+1):
        power = [
            [sum(a*power[j][r] for j, a in row.items()) for r in range(n)] for row in block]
        traces.append(sum(power[i][i] for i in range(n)))
        a, rem = divmod(-sum(x*y for x, y in zip(poly, reversed(traces))), k)
        require(rem == 0, "nonintegral polynomial")
        poly.append(a)
    return poly


def positive(poly, a, b):
    # det(z I + b B - a I) has only real roots. Every coefficient
    # is strictly positive iff all eigenvalues of B exceed a/b.
    p, mult = [1], 1
    for t in poly[1:]:
        mult *= -b
        p = [p[0]]+[v-a*u for u, v in zip(p, p[1:])]+[t*mult-a*p[-1]]
    return min(p) > 0


def interval(polys, n):
    lo, hi = -20*SCALE, 20*SCALE
    def below(a):
        return all(positive(p, n*a, SCALE) for p in polys)
    require(below(lo) and not below(hi), "failed spectral bracket")
    while hi-lo > 1:
        mid = (lo+hi)//2
        if below(mid):
            lo = mid
        else:
            hi = mid
    return lo, hi


def decimal(v):
    a, b = divmod(abs(v), SCALE)
    return ("-" if v < 0 else "")+str(a)+"."+str(b).zfill(DECIMALS)


def cluster(w, h, kind, expected):
    edges = bonds(w, h, kind)
    require(len(edges) == expected, "bond multiplicity")
    n = w*h
    half = [sum(1 << j for j in occ) for occ in combinations(range(n), n//2)]
    basis = [u | (d << n) for u, d in product(half, repeat=2)]
    std, ph = [build(n, edges, basis, flag) for flag in (False, True)]
    require(all(std[i].get(j, 0)-ph[i].get(j, 0) == 2*n*(i == j)
                for i in range(len(basis)) for j in range(len(basis))), "PH matrix shift")
    polys = [characteristic(b) for b in blocks(w, h, basis, std)]
    e = interval(polys, n)
    shifted = interval([characteristic(b) for b in blocks(w, h, basis, ph)], n)
    require(tuple(a-2*SCALE for a in e) == shifted, "spectral shift")
    if kind == "open":
        require(Fraction(e[0], SCALE) > max(CANDIDATES), "tiling contradiction")
    return dict(shape=[w, h], boundary=kind, bonds=len(edges), unique=len(set(edges)),
                dimension=len(basis), block_sizes=[len(p)-1 for p in polys],
                std=list(map(decimal, e)), PH=list(map(decimal, shifted)),
                matrix_shift=2*n, open_tiling=(kind == "open"))


def main():
    rows = [cluster(2, 2, "open", 4), cluster(2, 3, "open", 7),
            cluster(2, 2, "simple", 4), cluster(2, 2, "periodic-multigraph", 8)]
    require(rows[0]["std"] == rows[2]["std"] and rows[3]["std"] != rows[2]["std"], "torus")
    print(json.dumps(rows, sort_keys=True, indent=2))


if __name__ == "__main__":
    main()
