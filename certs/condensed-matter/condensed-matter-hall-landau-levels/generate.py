"""Write a deterministic snapshot. No verifier imports this module."""

import argparse
import hashlib
import itertools
import json
import math
import struct
import tempfile
from fractions import Fraction as Q
from pathlib import Path


def fluxes():
    for q in range(2, 30):
        for p in range(1, q):
            if math.gcd(p, q) == 1:
                yield p, q


def gaps():
    for p, q in fluxes():
        inverse = pow(p, -1, q)
        for r in range(1, q):
            if 2 * r != q:
                t = r * inverse % q
                if 2 * t > q:
                    t -= q
                yield dict(p=p, q=q, r=r, s=(r - t * p) // q, t=t)


def centers():
    for p, q in fluxes():
        if q % 2 == 0:
            yield dict(p=p, q=q, r=q // 2, s_neg=(1 + p) // 2, s_pos=(1 - p) // 2)


def bands():
    # The two central bands share a projector for even q.
    for p, q in fluxes():
        radius = (q - 1) // 2
        by_gap = {t * p % q: t for t in range(-radius, radius + 1)}
        by_gap[q] = 0
        indices = sorted(by_gap)
        chern = [by_gap[j] - by_gap[i] for i, j in zip(indices, indices[1:])]
        yield dict(p=p, q=q, C=chern)


def fillings():
    for p in range(1, 13):
        yield p, 0, 1, Q(p)
    for m, p, sign in itertools.product(range(1, 5), range(1, 9), (-1, 1)):
        yield p, m, sign, Q(p, 2 * m * p + sign)


def landau():
    # B is measured in flux quanta per unit area. Both endpoints use the same A.
    samples = [(1, Q(3, 2)), (3, Q(7, 5)), (11, Q(11)), (37, Q(29, 7))]
    for p, m, sign, nu in fillings():
        for k, area in samples:
            flux = k * nu.denominator
            b0, b1 = flux / area, (flux + nu.denominator) / area
            yield dict(p=p, m=m, sign=sign, k=k, A=str(area), B=str(b0), B1=str(b1),
                       N_phi=flux, N=k * p, N1=(k + 1) * p, nu=str(nu),
                       n=str(b0 * nu), n1=str(b1 * nu), sigma_xy=str(nu),
                       rho_xy=str(-1 / nu))


def hall():
    points = {(u, v, h) for h in range(1, 10) for u in range(25)
              for v in range(-32, 33) if (u or v) and math.gcd(u, v, h) == 1}
    for _, _, _, nu in fillings():
        for sign in (-1, 1):
            points.add((0, sign * nu.numerator, nu.denominator))
    for h in (10**k for k in range(1, 7)):
        for v in (-h, 0, h):
            points.add((1, v, h))
    points.add((1000000, -999999, 1))
    for u, v, h in sorted(points):
        yield dict(u=u, v=v, h=h, x=u, y=-v, D=u*u + v*v)


def drude():
    params = itertools.product((1, Q(2, 3), 5, Q(7, 11)), (1, Q(3, 2)),
                               (1, 2, Q(5, 7)), (1, Q(11, 3), Q(1, 5)),
                               (-5, Q(-2, 3), 0, Q(3, 4), 9), (Q(1, 7), 3))
    for n, e, mass, tau, b, delta in params:
        slope = Q(1, n * e)
        rho = Q(mass, n * e**2 * tau)
        yield dict(n=str(n), e=str(e), mass=str(mass), tau=str(tau), B=str(b),
                   delta=str(delta), xx=str(rho), xy=str(b * slope),
                   xy1=str((b + delta) * slope), slope=str(slope))


def drift():
    def f32(value):
        return struct.unpack('>f', struct.pack('>f', value))[0]

    def bits(value):
        return struct.unpack('>I', struct.pack('>f', value))[0]

    def squares(x, y):
        return f32(f32(x * x) + f32(y * y))

    for k in range(3, 10):
        a = Q(1, 10**k)
        for b in (1, Q(1, 3), Q(2, 5), Q(2, 3), Q(3, 7), Q(7, 3),
                  Q(5, 2), 3, 5, 7, 11, 13):
            u, v = f32(a), f32(b)
            det = squares(u, v)
            x, y = f32(u / det), f32(-v / det)
            dot = f32(f32(u * x) - f32(v * y))
            prod = f32(det * squares(x, y))
            yield dict(a=str(a), b=str(b), a32=bits(u), b32=bits(v), det32=bits(det),
                       x32=bits(x), y32=bits(y), dot32=bits(dot), prod32=bits(prod))


def write_snapshot(root):
    tables = dict(bands=bands(), centers=centers(), drift=drift(), drude=drude(),
                  gaps=gaps(), hall=hall(), landau=landau(),
                  levels=(dict(n=n, E=str(Q(2 * n + 1, 2))) for n in range(64)))
    (root / 'data').mkdir(parents=True, exist_ok=True)
    checksums = []
    for name, rows in tables.items():
        rel = f'data/{name}.jsonl'
        digest = hashlib.sha256()
        with (root / rel).open('wb') as output:
            for count, row in enumerate(rows, start=1):
                line = (json.dumps(row, separators=(',', ':')) + '\n').encode('ascii')
                output.write(line)
                digest.update(line)
        checksums.append(f'{digest.hexdigest()}  {rel}\n')
        print(f'{name}={count}')
    (root / 'SHA256SUMS').write_bytes(''.join(checksums).encode('ascii'))


def compare_snapshot(root, fresh):
    expected = sorted(path.name for path in (fresh / 'data').iterdir())
    actual = sorted(path.name for path in (root / 'data').iterdir())
    if expected != actual:
        raise ValueError("dataset file list mismatch")
    for rel in ['SHA256SUMS', *(f'data/{name}' for name in expected)]:
        if (root / rel).is_symlink() or (root / rel).read_bytes() != (fresh / rel).read_bytes():
            raise ValueError(f"snapshot mismatch in {rel}")
    print("snapshot byte comparison PASS")


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write', action='store_true', help='replace tracked tables and SHA256SUMS')
    project = Path(__file__).resolve().parent
    if parser.parse_args().write:
        write_snapshot(project)
    else:
        with tempfile.TemporaryDirectory() as directory:
            write_snapshot(Path(directory))
            compare_snapshot(project, Path(directory))
