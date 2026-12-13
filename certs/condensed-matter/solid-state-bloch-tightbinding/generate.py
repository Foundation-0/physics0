"""Write or replay canonical certificates. No verification code is imported."""

import argparse
from fractions import Fraction as Q
from itertools import product
import json
from math import prod
from pathlib import Path
import struct

DATA = Path(__file__).resolve().parent / "data"


def phase(t):
    if t is None:
        return Q(-1), Q(0)
    return (1 - t*t) / (1 + t*t), 2*t / (1 + t*t)


def bulk():
    points = (None, Q(-3), Q(-1), Q(-1, 2), Q(0), Q(1, 2), Q(1), Q(3))
    large = Q(10000)
    near = large + Q(1, 10000)
    for v, w in ((Q(1), Q(2)), (Q(2), Q(1)), (Q(3, 2), Q(3, 2)),
                 (Q(2, 3), Q(5, 4)), (large, near), (near, large)):
        for t in points:
            x, y = phase(t)
            yield dict(kind="ssh", v=v, w=w, t=t, dx=v+w*x, dy=w*y,
                       e2=v**2+w**2+2*v*w*x, gap2=4*(v-w)**2,
                       nu=None if v == w else int(w > v))
        for n in (4, 8, 12, 16):
            yield dict(kind="ring", v=v, w=w, n=n, trace2=2*n*(v*v+w*w),
                       trace4=2*n*(v**4+4*v*v*w*w+w**4),
                       det=(-1)**n*(v**n-(-w)**n)**2)
    for h, tx, ty in product((Q(1), Q(3, 5)), points, points):
        cx, sx = phase(tx)
        cy, sy = phase(ty)
        for kind, dx, dy in (("square", 2*h*(cx+cy), Q(0)),
                             ("honeycomb", h*(1+cx+cy), h*(sx+sy))):
            yield dict(kind=kind, h=h, tx=tx, ty=ty, dx=dx, dy=dy,
                       e2=dx*dx+dy*dy)


def diagonal(n, v, w):
    # Each sublattice gives a Jacobi matrix. The missing bonds are at
    # opposite ends. A common off-diagonal vw gives a two-step recurrence.
    pivots = []
    for site in range(2*n):
        value = 2*v*w - (w*w if site in (0, 2*n-1) else 0)
        if site >= 2:
            value -= (v*w)**2 / pivots[site-2]
        pivots.append(value)
    return pivots


def edges():
    delta = Q(2, 7)
    for v, w in ((Q(1), Q(2)), (Q(2), Q(1)), (Q(3, 2), Q(3, 2)),
                 (Q(2, 3), Q(5, 4)), (Q(5, 4), Q(2, 3)), (Q(3), Q(4))):
        for n in (3, 4, 8, 12, 16, 32):
            r = v/w
            left = [(-r)**j for j in range(n)]
            residual = v*left[-1]
            if r == 1:
                s = Q(n)
            else:
                s = (1-r**(2*n))/(1-r*r)
            lo = hi = None
            if r < 1:
                t = (s-n*r**(2*n))/(1-r*r)
                lo = residual**2/t
                hi = (residual*s/t)**2
            yield dict(kind="open", n=n, v=v, w=w, delta=delta,
                       left=left, right=left[::-1], residual=residual,
                       obc_det=(-v*v)**n, pbc_det=(-1)**n*(v**n-(-w)**n)**2,
                       coupling=residual/s, lower2=lo, upper2=hi,
                       pivots=diagonal(n, v, w) if v > w else None)

    for a, b in (("1 3 1/2", "2 1 2"), ("2 1 2", "1 3 1/2"),
                 ("1 2 3", "3 1 2"), ("2 1/2 3/4 1", "1 3 1 2")):
        v, w = [Q(x) for x in a.split()], [Q(x) for x in b.split()]
        n = len(v)
        left = [Q(1)]
        for j in range(n-1):
            left.append(-left[-1]*v[j]/w[j])
        yield dict(kind="period", v=v, w=w, delta=delta, left=left,
                   transfer=(-1)**n*prod(v)/prod(w), residual=v[-1]*left[-1],
                   pbc_det=(-1)**n*(prod(v)-(-1)**n*prod(w))**2)


def f32(x):
    return struct.unpack(">f", struct.pack(">f", x))[0]


def bits(x):
    return struct.pack(">f", x).hex()


def rounded_quotient(x):
    return f32(f32(x.numerator)/f32(x.denominator))


def drift():
    for v in (Q(1), Q(2501, 2500), Q(10000), Q(60001, 6)):
        w = v + Q(1, 10000)
        a, b = f32(v), f32(w)
        x, y = rounded_quotient(v), rounded_quotient(w)
        expanded = f32(f32(f32(a*a)+f32(b*b))-f32(2*f32(a*b)))
        yield dict(kind="gap", v=v, w=w, gap2=4*(v-w)**2, direct=[bits(a), bits(b)],
                   quotient=[bits(x), bits(y)], expanded_e2=bits(expanded),
                   direct_sign=(b > a)-(a > b), quotient_sign=(y > x)-(x > y))
    for n in (32, 74, 75, 80, 149, 150, 160):
        # v=1/2, w=1. The unnormalised edge residual has magnitude 2^-n.
        residual = Q(1, 2**n)
        mag = 1.0
        for _ in range(n):
            mag = f32(mag*0.5)
        square = f32(mag*mag)
        norm2 = (1-residual**2)*Q(4, 3)
        shift = f32(square / f32(norm2))
        yield dict(kind="tail", n=n, residual2=residual**2,
                   amplitude=bits(mag), square=bits(square),
                   rayleigh=str(1+residual**2/norm2), shifted=bits(f32(1+shift)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="replace the data files")
    args = parser.parse_args()
    for name, generate in (("bulk", bulk), ("edge", edges), ("drift", drift)):
        path = DATA / (name + ".jsonl")
        content = "".join(json.dumps(row, sort_keys=True, separators=(",", ":"),
                                     default=str) + "\n" for row in generate()).encode("ascii")
        if args.write:
            path.parent.mkdir(exist_ok=True)
            path.write_bytes(content)
        elif path.read_bytes() != content:
            raise SystemExit(f"replay mismatch in {path.name}")
        print(f"{path.name} {len(content.splitlines())} rows, {len(content)} bytes")


if __name__ == "__main__":
    main()
