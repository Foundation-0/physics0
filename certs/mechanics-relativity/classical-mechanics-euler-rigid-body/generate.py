"""Produce deterministic witnesses. No verifier imports this file."""
import argparse
import hashlib
import json
from fractions import Fraction as F
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def samples(seed):
    """64-bit recurrence, fixed across interpreters."""
    x = seed

    def draw(lo, hi):
        nonlocal x
        x = (6364136223846793005 * x + 1442695040888963407) % (1 << 64)
        return lo + (x >> 32) % (hi - lo + 1)

    return draw


def native():
    cases = [
        (1, 2, 3, 1, 0, 0, -1),
        (1, 2, 4, 0, 0, -7, 2),
        (3, 5, 6, 1, -2, 1, -5),
        (3, 5, 6, 2, 0, -2, 1),
        (3, 5, 6, 0, 7, 0, 13),
        (998, 999, 1000, -1000, 1000, 1000, -1000),
        (1, 999, 1000, 1000, -1000, 1000, 1000),
        (1, 2, 1000, -1000, -999, 1000, 1000),
        (1, 500, 1000, 999, 1000, -1000, -1000),
    ]
    draw = samples(37)
    for _ in range(8195 - len(cases)):
        moments = set()
        while len(moments) < 3:
            moments.add(draw(1, 1000))
        w = [draw(-1000, 1000) for _ in range(3)]
        cases.append((*sorted(moments), *w, draw(1, 1000) * (2 * draw(0, 1) - 1)))
    for a, b, c, x, y, z, s in cases:
        xy, yz, xz = b - a, c - b, c - a
        # Weighted sums of squares and the telescoping cubic coefficients.
        lo = b * xy * y**2 + c * xz * z**2
        hi = a * xz * x**2 + b * yz * y**2
        de = x * y * z * (xz - xy - yz)
        dc = x * y * z * (b * xz - a * yz - c * xy)
        yield [a, b, c, x, y, z, s, b+c-a, a+c-b, a+b-c, lo, hi, de, dc,
               -s*s*xy*xz, s*s*xy*yz, -s*s*xz*yz, a*xy*x*x - c*yz*z*z]


def tensor(points, ref):
    matrix = [[0] * 3 for _ in range(3)]
    for mass, *r in points:
        x, y, z = (u - v for u, v in zip(r, ref))
        rows = ((y*y+z*z, -x*y, -x*z), (-x*y, z*z+x*x, -y*z), (-x*z, -y*z, x*x+y*y))
        for i in range(3):
            for j in range(3):
                matrix[i][j] += mass * rows[i][j]
    return matrix


def inertia():
    examples = [
        [[1, 0, 0, 0]],
        [[2, 1, 0, 0], [3, -1, 0, 0]],
        [[1, 1, 1, 0], [2, 2, 1, 0], [3, 3, 1, 0]],
        [[1, 1, 0, 0], [1, -1, 0, 0], [2, 0, 1, 0], [2, 0, -1, 0]],
        [[1, 1, 0, 1], [2, 0, 1, 1], [1, -1, -1, -2]],
        [[1, 0, 0, 0], [2, 1, 0, 0], [3, 0, 1, 0], [4, 0, 0, 1]],
    ]
    draw = samples(121)
    for i in range(128):
        if i < len(examples):
            points = [list(map(F, p)) for p in examples[i]]
        else:
            points = []
            for _ in range(draw(2, 8)):
                m = F(draw(1, 11), draw(1, 7))
                x, y, z = (F(draw(-6, 6), draw(1, 5)) for _ in range(3))
                if i % 8 == 0:
                    z = 0
                if i % 8 == 1:
                    y, z = -3*x, 2*x
                points.append([m, x, y, z])
        d = [F(draw(-8, 8), draw(1, 5)) for _ in range(3)] if i % 7 else [F(0)] * 3
        v = [F(draw(-5, 5), draw(1, 5)) for _ in range(3)]
        if i == 1:
            v = [1, 0, 0]
        mass = sum(p[0] for p in points)
        center = [sum(p[0] * p[k] for p in points) / mass for k in (1, 2, 3)]
        origin = tensor(points, [0, 0, 0])
        tr = sum(origin[k][k] for k in range(3))
        yield dict(masses=points, d=d, v=v, mass=mass, center=center, origin=origin,
                   central=tensor(points, center),
                   shifted=tensor(points, [u+t for u, t in zip(center, d)]),
                   gaps=[tr - 2*origin[k][k] for k in range(3)],
                   quadratic=sum(v[i]*v[j]*origin[i][j] for i in range(3) for j in range(3)))


def euler():
    draw = samples(713)
    for i in range(256):
        a, b, c = sorted(F(draw(1, 17), draw(1, 7)) for _ in range(3))
        x, y, z = (F(draw(-9, 9), draw(1, 6)) for _ in range(3))
        if i % 16 < 6:
            a, b, c = map(F, (3, 5, 6))
            x, y, z = [(0, 0, 0), (x or 1, 0, 0), (0, y or 1, 0),
                       (0, 0, z or 1), (1, y, 1), (2, y, -2)][i % 16]
        elif i % 16 == 6:
            a = b = c
        elif i % 16 == 7:
            a, z = b, 0
        elif i % 16 == 8:
            c, x = b, 0
        spin = (-1)**i * F(draw(1, 7), draw(1, 5))
        h = F((-1)**(i//3), draw(2, 11))
        moments = [a, b, c]
        L = [a*x, b*y, c*z]
        field = [(b-c)*y*z, (c-a)*z*x, (a-b)*x*y]
        energy = a*x*x + b*y*y + c*z*z
        casimir = sum(t*t for t in L)
        lam = [-spin**2*(k-u)*(k-v)/(u*v) for k, u, v in ((a,b,c), (b,c,a), (c,a,b))]
        forms = [[(k-j)/(2*k*j) for j in moments] for k in moments]
        drift = [h*h*sum(t*t/j for t, j in zip(field, moments)), h*h*sum(t*t for t in field)]
        yield dict(moments=moments, omega=[x, y, z], spin=spin, h=h, L=L, field=field,
                   energy=energy, casimir=casimir, gaps=[casimir-a*energy, c*energy-casimir],
                   lambda2=lam, forms=forms, separatrix=b*energy-casimir, drift=drift)


def rotations():
    """Use the planar half-angle formula to generate signed substeps."""
    draw = samples(173)
    for i in range(64):
        a, b, c = sorted(F(draw(1, 12), draw(1, 4)) for _ in range(3))
        p = [F(draw(-9, 9), draw(1, 6)) for _ in range(3)]
        if i < 3:
            a, b, c = map(F, (3, 5, 6))
            p = list(map(F, [(1, 2, 3), (0, 0, 0), (0, 2, 0)][i]))
        h = F((-1)**i, draw(1, 15))
        moments = [a, b, c]
        x, y, z = p
        half = [h*y*z*(b-c)/(2*b*c), h*z*x*(c-a)/(2*c*a), h*x*y*(a-b)/(2*a*b)]
        start = [u-v for u, v in zip(p, half)]
        end = [u+v for u, v in zip(p, half)]
        stages = []
        state = start.copy()
        for k in range(3):
            j, l = (k+1) % 3, (k+2) % 3
            t = -h*state[k]/(2*moments[k])
            cos, sin = (1-t*t)/(1+t*t), 2*t/(1+t*t)
            state[j], state[l] = cos*state[j]-sin*state[l], sin*state[j]+cos*state[l]
            stages.append(state.copy())
        yield dict(moments=moments, h=h, start=start, midpoint=p, end=end, stages=stages)


def strings(item):
    if isinstance(item, dict):
        return {k: strings(v) for k, v in item.items()}
    if isinstance(item, list):
        return [strings(v) for v in item]
    return str(item)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write', action='store_true', help='replace datasets and checksums')
    args = parser.parse_args()
    directory = ROOT / 'data'
    if args.write:
        directory.mkdir(exist_ok=True)
    digests = []
    expected = set()
    for name, records in [('euler', euler), ('inertia', inertia), ('native', native),
                          ('rotations', rotations)]:
        path = directory / (name + '.jsonl')
        expected.add(path)
        rows = [json.dumps(row if name == 'native' else strings(row),
                           separators=(',', ':'), sort_keys=True) for row in records()]
        payload = ('\n'.join(rows) + '\n').encode('ascii')
        digests.append(f'{hashlib.sha256(payload).hexdigest()}  data/{path.name}\n')
        if args.write:
            path.write_bytes(payload)
        elif path.read_bytes() != payload:
            raise SystemExit(f'dataset mismatch: {path.name}')
        print(f'{name}={len(rows)}', end=' ')
    if set(directory.glob('*.jsonl')) != expected:
        raise SystemExit('unexpected dataset')
    manifest = ROOT / 'SHA256SUMS'
    checksums = ''.join(digests).encode('ascii')
    if args.write:
        manifest.write_bytes(checksums)
    elif manifest.read_bytes() != checksums:
        raise SystemExit('checksum manifest mismatch')
    print('written' if args.write else 'reproduced')


if __name__ == '__main__':
    main()
