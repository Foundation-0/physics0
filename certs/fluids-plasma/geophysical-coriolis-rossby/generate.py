"""Rebuild the reference records with explicit stencils and scaled arithmetic."""

import argparse
import hashlib
import json
from fractions import Fraction as Q
from pathlib import Path


ROOT = Path(__file__).resolve().parent


def encode(rows):
    return b"".join(
        json.dumps(row, sort_keys=True, separators=(",", ":")).encode("ascii") + b"\n"
        for row in rows
    )


def neighbors(i, h, w):
    """Enumerate counterclockwise from the east, with y increasing northward."""
    row, x = divmod(i, w)
    y, n, s = row * w, (row + 1) % h * w, (row - 1) % h * w
    e, west = (x + 1) % w, (x - 1) % w
    return y + e, n + e, n + x, n + west, y + west, s + west, s + x, s + e


def grid(h, w, psi):
    rings = [neighbors(i, h, w) for i in range(h * w)]
    a = psi
    b = [sum(a[j] for j in ring[::2]) - 4 * a[i] for i, ring in enumerate(rings)]
    pp, px, xp = [], [], []
    for e, ne, n, nw, west, sw, s, se in rings:
        pp.append(
            (a[e] - a[west]) * (b[n] - b[s])
            - (a[n] - a[s]) * (b[e] - b[west])
        )
        px.append(
            a[e] * (b[ne] - b[se]) - a[n] * (b[ne] - b[nw])
            + a[west] * (b[sw] - b[nw]) - a[s] * (b[sw] - b[se])
        )
        xp.append(
            a[ne] * (b[n] - b[e]) + a[nw] * (b[west] - b[n])
            + a[sw] * (b[s] - b[west]) + a[se] * (b[e] - b[s])
        )
    ja = [p + q + r for p, q, r in zip(pp, px, xp)]
    return dict(h=h, w=w, psi=a, zeta=b, pp=pp, px=px, xp=xp, ja=ja)


def grids():
    # The first two rows carry all three nonzero entries of the obstruction.
    yield grid(4, 4, [1, 1, 0, 0, 0, 0, -1, 0] + [0] * 8)
    # A growing mode for the unsymmetrized Jacobian, with 4 J++ = -zeta.
    yield grid(3, 5, [0, 0, 0, 0, 0, 0, -7, -6, 6, 7, 0, 7, 6, -6, -7])
    yield grid(3, 3, [100] * 9)
    yield grid(5, 6, [-3, 0, 1, 7, 2, -1] * 5)
    yield grid(8, 8, [100 * (-1)**(x + y) for y in range(8) for x in range(8)])
    yield grid(7, 7, [-100] + [0] * 48)

    # Include every width from 3 to 32 to exercise vector tails and wraparound.
    for w in range(3, 33):
        h = 32 if w == 32 else 3 + (7 * w) % 13
        yield grid(h, w, [
            (17 * x*x + 43 * x*y + 23 * y*y*y + w * (x - 2*y)) % 201 - 100
            for y in range(h) for x in range(w)
        ])


def wave(x, y, b, g, l):
    """Clear denominators using k=(x,y)/l, beta=b/l and gamma=g/l²."""
    d = x*x + y*y + g
    t = x*x - y*y - g
    return dict(
        x=x, y=y, b=b, g=g, l=l,
        omega=str(Q(-b*x, d)),
        phase=str(Q(-b*l, d)),
        group=str(Q(b*l*t, d*d)),
        sign=(t > 0) - (t < 0),
    )


def waves():
    # Include the barotropic threshold and the largest allowed denominator.
    for x in (-1, 1):
        for y in (0, 1, -1, 2, -2):
            yield wave(x, y, 1, 0, 1)
    yield wave(-100, 100, 100, 10000, 100)
    for n in range(1, 101):
        y = (-1)**n * (31*n // 53)
        boundary = n*n - y*y
        for x in (-n, n):
            for j, g in enumerate((0, boundary - 1, boundary, boundary + 1, 10000)):
                b = 1 + (37*n + j) % 100
                l = 1 + (13*n + 19*j) % 100
                yield wave(x, y, b, g, l)


def balances():
    for t in range(1, 13):
        h, w = 3 + (3*t) % 8, 3 + (5*t + 1) % 8
        dx, dy, dz = Q(t + 4, 3), Q(t + 1, 5), Q(7, t + 1)
        f = Q((-1)**t * (t + 1), 100000)
        rho0, gravity = Q(2050 + t, 2), Q(981, 100)
        p = []
        density = []
        for y in range(h):
            for x in range(w):
                p.append(10000 + Q(x*x - 3*y + t*x*y, 2*t + 1))
                density.append(rho0 + Q(3*x - y*y + t*x*y, 11 + t))

        def velocity(pressure):
            u, v = [], []
            for i in range(h*w):
                e, n, west, s = neighbors(i, h, w)[::2]
                u.append(str((pressure[s] - pressure[n]) / (2 * dy * rho0 * f)))
                v.append(str((pressure[e] - pressure[west]) / (2 * dx * rho0 * f)))
            return u, v

        u, v = velocity(p)
        u2, v2 = velocity([a + dz*gravity*b for a, b in zip(p, density)])
        yield dict(
            h=h, w=w, dx=str(dx), dy=str(dy), dz=str(dz), f=str(f),
            rho0=str(rho0), gravity=str(gravity), p=list(map(str, p)),
            density=list(map(str, density)), u=u, v=v, u2=u2, v2=v2,
        )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="compare bytes without writing")
    args = parser.parse_args()
    payloads = {
        "data/balance.jsonl": encode(balances()),
        "data/grids.jsonl": encode(grids()),
        "data/waves.jsonl": encode(waves()),
    }
    payloads["SHA256SUMS"] = "".join(
        f"{hashlib.sha256(payload).hexdigest()}  {name}\n"
        for name, payload in sorted(payloads.items())
    ).encode("ascii")
    if not args.check:
        (ROOT / "data").mkdir(exist_ok=True)
    for name, payload in payloads.items():
        target = ROOT / name
        if args.check:
            if not target.is_file() or target.read_bytes() != payload:
                raise SystemExit(f"mismatch in {name}")
        else:
            target.write_bytes(payload)
    print("Generated bytes match" if args.check else "Wrote data and checksums")


if __name__ == "__main__":
    main()
