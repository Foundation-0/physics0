#!/usr/bin/env python3
"""Independent 24 x 24 product calculation and rational envelope checks, Python >= 3.10."""
from fractions import Fraction as Q
from importlib.util import module_from_spec, spec_from_file_location
from itertools import combinations, product
from pathlib import Path

spec = spec_from_file_location("proof", Path(__file__).with_name("verify_kagome_kitaev_lti.py"))
proof = module_from_spec(spec)
spec.loader.exec_module(proof)
require = proof.require
SIDE = 24


def links(kg):
    # Cell hop from smaller to larger basis index, in primitive coordinates.
    if not kg:
        return [(0, 1, 2, -1, 0), (0, 1, 1, -1, 1), (0, 1, 1, 0, 2)]
    return [(0, 1, 0, 0, 0), (0, 1, 1, -1, 0),
            (0, 2, 0, 0, 0), (0, 2, 0, -1, 0),
            (1, 2, 0, 0, 0), (1, 2, -1, 0, 0),
            (0, 1, 1, 0, 1), (0, 1, 0, -1, 1),
            (0, 2, -1, 0, 1), (0, 2, 1, -1, 1),
            (1, 2, -1, 1, 1), (1, 2, 0, -1, 1)]


def lift(kg, p):
    x, y = p
    if kg:
        r = (x % 2, y % 2)
        require(r != (0, 0), "kagome vacancy")
        return x//2, y//2, [(1, 0), (0, 1), (1, 1)].index(r)
    for b, s in enumerate((1, -1)):
        if (y-x+s) % 3 == 0:
            j = (y-x+s)//3
            return y-2*j, j, b
    raise ValueError("honeycomb vacancy")


def product_state(kg, tile):
    proof.fields(tile, "period sites parity amplitudes")
    dx, dy = proof.ints(tile["period"], 2)
    require(dx > 0 and dy > 0 and SIDE % dx == SIDE % dy == 0, "compatible periods")
    ns = 3 if kg else 2
    n = ns*dx*dy
    require(2 <= n <= 18 and n % 2 == 0, "site count")
    at = {}
    for i, point in enumerate(proof.coords(tile["sites"], n)):
        u, w, b = lift(kg, point)
        require(abs(u) < SIDE//2 and abs(w) < SIDE//2, "long-range wrapping")
        for x, y in product(range(0, SIDE, dx), range(0, SIDE, dy)):
            at[(x+u) % SIDE, (y+w) % SIDE, b] = ((x, y), i)
    require(len(at) == ns*SIDE**2, "coverage")
    par = tile["parity"]
    require(type(par) is int and par in (0, 1), "parity")
    if kg:
        require(par == n//2 % 2, "weight")
        small = [z for z in range(1 << (n-1)) if z.bit_count() == n//2]
        coeff = proof.ints(tile["amplitudes"], len(small))
        psi = dict(zip(small, coeff, strict=True))
        for z, c in zip(small, coeff, strict=True):
            psi[(1 << n)-1-z] = (-1)**(n//2)*c
    else:
        states = [z for z in range(1 << n) if z.bit_count() % 2 == par]
        psi = dict(zip(states, proof.ints(tile["amplitudes"], len(states)), strict=True))
    norm = sum(c*c for c in psi.values())
    require(norm > 0, "empty state")
    # Parity kills X and Y single-site moments. Retain every Z moment.
    moment = [Q(norm-2*sum(c*c for z, c in psi.items() if z & (1 << i)), norm)
              for i in range(n)]
    cache = {}

    def corr(i, j):
        # Diagonal and anti-diagonal entries of the two-site reduced density matrix.
        mask = (1 << i) | (1 << j)
        diag = even = odd = 0
        for z, c in psi.items():
            if z & (1 << i):
                continue
            other = psi.get(z+mask, 0) if not (z & mask) else psi.get(z+(1 << i)-(1 << j), 0)
            if z & mask:
                odd += c*other
            else:
                even += c*other
        diag = sum(c*c for z, c in psi.items() if (z & mask).bit_count() == 1)
        return Q(2*(even+odd), norm), Q(2*(odd-even), norm), Q(norm-2*diag, norm)

    energy = [Q(0), Q(0)]
    cuts = [0]*(2 if kg else 3)
    total = [0]*len(cuts)
    for x, y in product(range(SIDE), repeat=2):
        for a, b, u, w, link in links(kg):
            owner, i = at[x, y, a]
            peer, j = at[(x+u) % SIDE, (y+w) % SIDE, b]
            total[link] += 1
            if owner == peer:
                if (i, j) not in cache:
                    cache[i, j] = corr(i, j)
                xyz = cache[i, j]
            else:
                cuts[link] += 1
                xyz = (0, 0, moment[i]*moment[j])
            energy[link if kg else 0] += sum(xyz)
            if not kg:
                energy[1] += xyz[link]
    require(total == [(6 if kg else 1)*SIDE**2]*len(cuts), "bond count")
    return cuts, tuple(e*Q(1, 4*len(at)) for e in energy)


def ratio(q, r):
    require(r != 0, "parallel")
    return q*Q(r.denominator, r.numerator)


def widths(title, samples, lines):
    samples = sorted(samples)
    knots = {x for x, y in samples}
    for (a, b), (c, d) in combinations(lines, 2):
        if b != d:
            knots.add(ratio(c-a, b-d))
    for (l, u), (r, w) in zip(samples, samples[1:]):
        checks = []
        for x in knots:
            if l <= x <= r:
                y = u + (w-u)*ratio(x-l, r-l)
                z = min(a+x*b for a, b in lines)
                require(z >= y, "negative width")
                checks.append((z-y, x))
        gap, where = max(checks)
        print(f"PASS {title} [{l},{r}] max_width={gap} at {where}")


def main():
    proof.roster()
    lines = {proof.KG: [], proof.KH: []}
    samples = {proof.KG: [], proof.KH: []}
    tails = {1: [], -1: []}
    print("24x24 cells. Exact per-spin lines a J1 + b J2 or a J + b K")
    for job in proof.JOBS:
        lat, j, k = job
        obj = proof.read(job)
        cuts, (a, b) = product_state(lat == proof.KG, obj["tile"])
        require(j*a+k*b == proof.frac(obj["upper"]), "tile energy")
        require((a, b) == proof.tile_line(lat, obj["tile"]), "coefficient mismatch")
        low = proof.frac(obj["lower"])
        lines[lat].append((a, b))
        if j == 1:
            samples[lat].append((k, low))
        if lat == proof.KH and (not j or abs(k) == 16):
            tails[int(k > 0)*2-1].append((ratio(j, abs(k)), ratio(low, abs(k))))
        print(f"PASS {proof.filename(job)} crossing={cuts} a={a} b={b}")
    print("Widths use the lower data proved separately by the main verifier.")
    for lat in samples:
        widths(lat, samples[lat], lines[lat])
    for sign, knots in tails.items():
        widths(f"kh K={sign} varying J", knots, [(sign*b, a) for a, b in lines[proof.KH]])


if __name__ == "__main__":
    main()
