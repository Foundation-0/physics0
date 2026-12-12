"""Emit canonical witnesses. This producer has no dependency on the proof code."""

import argparse
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product
import json
from math import isqrt
from pathlib import Path
from struct import pack, unpack
from tempfile import TemporaryDirectory


def kepler(xs):
    for x, y, z in product(xs, range(-6, 7), range(-6, 7)):
        square = x*x + y*y + z*z
        d = isqrt(square)
        if not 1 <= d <= 6 or d*d != square:
            continue
        scale = 1 + (x + 2*y + 3*z) % 3
        for u, v, w in product(range(-2, 3), repeat=3):
            m, k = F(3 + u, 2), F(4 + w, 3)
            pp, rp = u*u + v*v + w*w, x*u + y*v + z*w
            energy = F(pp, 4*(3+u)) - k*scale/d
            angular = [F(t, 2*scale) for t in (y*w-z*v, z*u-x*w, x*v-y*u)]
            # p x (r x p) by contraction, with denominators cleared.
            lrl = [F(3*d*(a*pp - b*rp) - 2*scale*(3+u)*(4+w)*a, 12*scale*d)
                   for a, b in ((x, u), (y, v), (z, w))]
            ecc = 1 + 2*energy*sum(t*t for t in angular)/(m*k*k)
            if not any(angular):
                orbit = "radial"
            elif not ecc:
                orbit = "circle"
            elif ecc < 1:
                orbit = "ellipse"
            elif ecc > 1:
                orbit = "hyperbola"
            else:
                orbit = "parabola"
            yield dict(x=x, y=y, z=z, d=d, scale=scale, u=u, v=v, w=w,
                       m=str(m), k=str(k), E=str(energy), e2=str(ecc), orbit=orbit,
                       L=list(map(str, angular)), A=list(map(str, lrl)))


def shells():
    for n in range(1, 7):
        yield dict(n=n, j=str(F(n-1, 2)), casimir=n*n-1, energy=str(F(-1, n*n)),
                   orbital=n*n, capacity=2*n*n, oscillator=n*(n+1)//2,
                   shifts=[str(F(-2, n**3*(2*l+1))) for l in range(n)])


def lines():
    names = ("Lyman", "Balmer", "Paschen", "Brackett", "Pfund")
    for a, b in combinations(range(1, 65), 2):
        yield dict(lower=a, upper=b, series=names[a-1] if a <= 5 else None,
                   nu=str(F((b-a)*(b+a), (a*b)**2)))


def strength(l, m, q, target, final_m):
    """Squared angular factor from the rank-one spherical harmonic recurrence."""
    if final_m != m + q or abs(target-l) != 1:
        return F(0)
    if target < l:
        return strength(target, final_m, -q, l, m)
    den = (2*l+1)*(2*l+3)
    if q == 0:
        return F((l+1)**2 - m*m, den)
    return F((l+q*m+1)*(l+q*m+2), 2*den)


def dipoles():
    states = [(l, m) for l in range(6) for m in range(-l, l+1)]
    for (l, m), (lp, mp), q in product(states, states, (-1, 0, 1)):
        yield dict(l=l, m=m, lp=lp, mp=mp, q=q, square=str(strength(l, m, q, lp, mp)))


def radio():
    def single(value):
        return unpack(">f", pack(">f", value))[0]

    def bits(value):
        return pack(">f", value).hex()

    for n in (200, 500, 10000, 100000, 1000000, 10000000, 22500000):
        a, b = (single(1 / single(i*i)) for i in (n, n+1))
        naive = single(a-b)
        exact = F(2*n+1, (n*(n+1))**2)
        yield dict(n=n, exact=str(exact), left=bits(a), right=bits(b),
                   naive=bits(naive), rounded=bits(exact),
                   relative_error=str(abs(F(naive)/exact-1)))


def write(directory):
    directory.mkdir(parents=True, exist_ok=True)
    sources = {"angular": dipoles(), "binary32": radio(), "kepler_a": kepler(range(-6, 0)),
               "kepler_b": kepler(range(0, 7)), "rydberg": lines(), "shells": shells()}
    manifest = []
    for stem, rows in sorted(sources.items()):
        name = stem + ".jsonl"
        digest = sha256()
        with (directory / name).open("wb") as out:
            for row in rows:
                line = (json.dumps(row, sort_keys=True, separators=(",", ":")) + "\n").encode("ascii")
                out.write(line)
                digest.update(line)
        manifest.append(f"{digest.hexdigest()}  {name}\n")
    (directory / "SHA256SUMS").write_bytes("".join(manifest).encode("ascii"))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--check", action="store_true", help="compare without modifying the data")
    args = parser.parse_args()
    if args.check:
        with TemporaryDirectory() as tmp:
            write(Path(tmp))
            for path in Path(tmp).iterdir():
                if path.read_bytes() != (args.directory / path.name).read_bytes():
                    raise SystemExit(f"regeneration mismatch in {path.name}")
    else:
        write(args.directory)
