"""Build the reference tables. Default to a byte-for-byte reproducibility check."""

import argparse
import hashlib
import json
from fractions import Fraction as Q
from itertools import product
from pathlib import Path

ROOT = Path(__file__).resolve().parent
T = sorted({Q(i, j) for j in range(1, 8) for i in range(1 - j, j)})
U = sorted({Q(i, j) for j in range(1, 6) for i in range(-7, 8)})
S = (Q(1, 97), Q(1, 3), Q(1), Q(5, 2), Q(13), Q(10**6))


def boost(t):
    """Return beta, gamma, gamma*beta and exp(phi)."""
    return (2*t/(1 + t*t), (1 + t*t)/(1 - t*t), 2*t/(1 - t*t), (1 + t)/(1 - t))


def directions():
    for u in U:
        yield (1 - u*u)/(1 + u*u), 2*u/(1 + u*u)
    yield Q(-1), Q(0)  # point at infinity in the rational chart
    for t in T:
        b, g, _, _ = boost(t)
        yield b, 1/g


ANGLES = tuple(dict.fromkeys(directions()))


def transform(t, p):
    _, g, h, _ = boost(t)
    e, x, y, z = p
    return g*e - h*x, g*x - h*e, y, z


def square(p):
    e, x, y, z = p
    return e*e - x*x - y*y - z*z


def boosts():
    vectors = (
        (0, 0, 0, 0), (1, 0, 0, 0), (1, 1, 0, 0), (1, -1, 0, 0),
        (5, 1, 2, 4), (0, -2, 3, 1), (-7, 4, -5, 1),
        (Q(7, 13), Q(-8, 9), Q(1, 97), Q(5, 3)), (10**12, 10**12 - 1, -1, 2),
    )
    for t, p in product(T, vectors):
        b, g, h, d = boost(t)
        yield dict(t=t, p=p, beta=b, gamma=g, gb=h, D=d, out=transform(t, p), norm=square(p))


def velocities():
    def squared(v):
        return (1 + v)/(1 - v)

    for a, b in product(T, repeat=2):
        v = (a + b)/(1 + a*b)
        yield dict(a=a, b=b, v=v, gap=1 - v*v, A=squared(a), B=squared(b), C=squared(v))


def rapidity():
    for t, r in product(T, repeat=2):
        h = (t + r)/(1 + t*r)
        a, _, _, d1 = boost(t)
        b, _, _, d2 = boost(r)
        v, _, _, d12 = boost(h)
        yield dict(t=t, r=r, h=h, a=a, b=b, v=v, D1=d1, D2=d2, D12=d12)


def photons():
    for t, (x, y) in product(T, ANGLES):
        b, g, _, _ = boost(t)
        f = g*(1 - b*x)
        yield dict(t=t, x=x, y=y, X=(x - b)/(1 - b*x), Y=y/f, f=f,
                   J=(1 - b*b)/(1 - b*x)**2)


def compton():
    for m, w, (x, y) in product(S, S, ANGLES):
        energy = m*w/(m + w*(1 - x))
        q = (energy, energy*x, energy*y, 0)
        recoil = (m + w - energy, w - q[1], -q[2], 0)
        yield dict(m=m, w=w, x=x, y=y, q=q, recoil=recoil, T=w - energy,
                   shift=(1 - x)/m, edge=2*w*w/(m + 2*w),
                   s=m*m + 2*m*w, t=-2*w*energy*(1 - x), u=m*m - 2*m*energy)


def thresholds():
    for m, M in product(S, repeat=2):
        pair = 2*m*(1 + m/M)
        yield dict(m=m, M=M, pair=pair, excess=pair - 2*m,
                   lab=7*m, kinetic=6*m, beam=2*m)


def forbidden():
    rays = ((1, 0), (-1, 0), (Q(3, 5), Q(4, 5)))
    for (i, t), (j, r), (x, y) in product(enumerate(T), enumerate(T), rays):
        m, w = S[i % len(S)], S[j % len(S)]
        p = transform(t, (m, 0, 0, 0))
        other = transform(r, (m, 0, 0, 0))
        k = (w, w*x, w*y, 0)
        delta = 2*w*(p[0] - x*p[1])
        yield dict(t=t, r=r, m=m, w=w, x=x, y=y, p=p, k=k, other=other,
                   absorb=delta, emit=-delta, pair=square(tuple(a+b for a, b in zip(p, other))))


TABLES = (boosts, velocities, rapidity, photons, compton, thresholds, forbidden)


def encode(value):
    if isinstance(value, tuple):
        return [encode(x) for x in value]
    if isinstance(value, (int, Q)):
        return str(value)
    raise TypeError(value)


def lines(rows):
    for row in rows:
        record = {key: encode(value) for key, value in row.items()}
        yield json.dumps(record, sort_keys=True, separators=(",", ":")) + "\n"


def compare_or_write(name, content, write):
    path = ROOT / name
    if write:
        path.write_bytes(content)
    elif path.read_bytes() != content:
        raise SystemExit(f"reproduction mismatch in {name}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="replace tables and SHA256SUMS")
    args = parser.parse_args()
    directory = ROOT / "data"
    if args.write:
        directory.mkdir(exist_ok=True)
    manifest = []
    total = 0
    for table in TABLES:
        name = f"data/{table.__name__}.jsonl"
        content = "".join(lines(table())).encode("ascii")
        total += content.count(b"\n")
        compare_or_write(name, content, args.write)
        manifest.append(f"{hashlib.sha256(content).hexdigest()}  {name}\n")
    if {p.stem for p in directory.glob("*.jsonl")} != {t.__name__ for t in TABLES}:
        raise SystemExit("unexpected table in data/")
    compare_or_write("SHA256SUMS", "".join(manifest).encode("ascii"), args.write)
    print(f"{'wrote' if args.write else 'reproduced'} {len(TABLES)} tables, {total} rows and SHA256SUMS")


if __name__ == "__main__":
    main()
