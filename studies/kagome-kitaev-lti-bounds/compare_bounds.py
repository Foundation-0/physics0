#!/usr/bin/env python3
"""Ancillary exact arithmetic for prior-art comparisons. Python >= 3.10."""
from fractions import Fraction as Q
from importlib.util import module_from_spec, spec_from_file_location
from functools import lru_cache
from itertools import combinations
from math import lcm
from pathlib import Path

spec = spec_from_file_location("proof", Path(__file__).with_name("verify_kagome_kitaev_lti.py"))
v = module_from_spec(spec)
spec.loader.exec_module(v)


def henry():
    # Henry, Zenodo 25526038, Theorem 4.4(2), with multiplicity one half.
    h = 12*Q(27, 80)**2
    s = 24*Q(13, 80)**2
    scale = 2*(h+s)
    lower = Q(-3841, 1000)*Q(scale.denominator, scale.numerator)+Q(3, 8)
    points = v.patch("halo")
    table = {}
    for i, j in combinations(range(12), 2):
        if v.sq(v.add(points[i], v.neg(points[j]))) == 1:
            w = h if v.sq(points[i]) == v.sq(points[j]) == 1 else s
            for a in range(3):
                table[((i, a), (j, a))] = w*Q(1, 8)
    v.require(len(table) == 36 and sum(table.values()) == Q(9, 8)*scale, "Henry normalization")
    floor = lower*scale
    den = lcm(floor.denominator, *(x.denominator for x in table.values()))
    weights = {k: int(x*den) for k, x in table.items()}
    v.check_isotropic(weights)
    for p in v.sym("halo"):
        v.require({v.image(v.KH, k, p): x for k, x in weights.items()} == weights, "symmetry")
    total = sum(v.bareiss(m) for m in v.blocks(v.KH, "halo", weights, int(floor*den)))
    v.require(total == 924, "Henry reconstruction")
    print(f"PASS Henry spin operator, exchange multiplier={scale} per-spin lower={lower} rank={total}")
    return lower


@lru_cache(None)
def cluster(j, k, ring):
    # Four times the star or the six-cycle. Each sector has a fixed bit parity.
    n = 6 if ring else 4
    links = ([(i, (i+1) % 6, i % 3) for i in range(6)] if ring else
             [(3, i, i) for i in range(3)])
    matrices = []
    for parity in (0, 1):
        states = [z for z in range(1 << n) if z.bit_count() % 2 == parity]
        a = [[0]*len(states) for _ in states]
        for r, z in enumerate(states):
            for i, h, axis in links:
                m = (1 << i) + (1 << h)
                p = (-1)**((z & m).bit_count())
                a[r][r] += (j+k*(axis == 2))*p
                a[r][states.index(z ^ m)] += j+k*(axis == 0) - p*(j+k*(axis == 1))
        matrices.append(a)

    def passes(t):
        for m in matrices:
            trial = [[x*10**8 - (i == h)*t*(16 if ring else 8) for h, x in enumerate(row)]
                     for i, row in enumerate(m)]
            try:
                v.bareiss(trial)
            except ValueError as exc:
                if str(exc) not in ("negative Bareiss pivot", "nonzero row at zero pivot"):
                    raise
                return False
        return True

    lo, hi = -100*10**8, 0
    v.require(passes(lo) and not passes(hi), "bisection range")
    while hi-lo > 1:
        mid = (lo+hi)//2
        if passes(mid):
            lo = mid
        else:
            hi = mid
    return Q(lo, 10**8)


def decimal(q, n=9, up=False):
    x = q*10**n
    if up:
        units = v.ceil(x.numerator, x.denominator)
    else:
        units = (1 if x >= 0 else -1)*((abs(x)+Q(1, 2))//1)
    head, tail = divmod(abs(units), 10**n)
    return ("-" if units < 0 else "")+str(head)+"."+str(tail).zfill(n)


def main():
    ah = henry()
    kg = Q(-445996, 10**6)
    kl, ku = v.kitaev()
    ring3 = cluster(1, -3, True)
    print("Nearest, ties away from zero. U rounded up. Star and hex rounded down at 8 places.")
    for job in v.JOBS:
        lat, j, k = job
        d = v.read(job)
        l, u = v.frac(d["lower"]), v.frac(d["upper"])
        detail = ""
        if lat == v.KG:
            if k >= 0:
                bl = bu = (1+k)*kg
                threshold = l*Q(k.denominator, k.denominator+k.numerator)
            else:
                bl = bu = kg+Q(1, 2)*k
                threshold = l-Q(1, 2)*k
            detail = " anchor_tie="+decimal(threshold)
        else:
            star = cluster(int(j), int(k), False)
            ring = cluster(int(j), int(k), True)

            def prior(e, tol):
                return max((2*j+abs(j+k))*e, ah*j+abs(k)*e, -Q(3, 8)*j+abs(k+2*j)*e,
                           j*(ring3+tol)+abs(k+3*j)*e, max(star, ring)+tol)

            bl, bu = prior(kl, 0), prior(ku, Q(1, 10**8))
            if job == (v.KH, 1, -2):
                bu = bl
                v.require(star == ring == bl == bu == l == u, "exact Klein")
            detail = " star="+decimal(star, 8)+" hex="+decimal(ring, 8)
        v.require(l > bu or l <= bl, "ambiguous tag")
        tag = "N1" if l > bu else "N0"
        print(f"{v.filename(job)} L={decimal(l, 7)} U={decimal(u, up=True)} width={decimal(u-l, 6)}"
              f" baseline={decimal(bl)} margin={decimal(l-bl)} {tag}{detail}")


if __name__ == "__main__":
    main()
