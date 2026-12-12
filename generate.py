"""Regenerate the exact MHD certificates with only the standard library."""

import argparse
import hashlib
import json
from fractions import Fraction as Q
from itertools import product
from math import prod
from pathlib import Path
from tempfile import TemporaryDirectory

CYCLIC = ((0, 1, 2), (1, 2, 0), (2, 0, 1))
ZERO = (Q(0), Q(0), Q(0))


def samples(label, count=3, integral=False):
    """Use independent, reproducible byte streams for each named input."""
    raw = hashlib.shake_256(label.encode("ascii")).digest(2 * count)
    return tuple(
        Q(a - 128, 1 if integral else 1 + b % 7)
        for a, b in zip(raw[::2], raw[1::2], strict=True)
    )


def dot(u, v):
    return sum(x * y for x, y in zip(u, v, strict=True))


def cross(u, v):
    return [u[j] * v[k] - u[k] * v[j] for _, j, k in CYCLIC]


def elsasser():
    for m in (Q(1), Q(2), Q(5, 3), Q(13, 17)):
        pairs = [(ZERO, ZERO), (ZERO, samples(f"static-{m}"))]
        for i in range(8):
            v = samples(f"velocity-{m}-{i}")
            for factor in (1, -1, 0, Q(1, 3)):
                pairs.append((v, [factor * m * x for x in v]))
            pairs.append((v, samples(f"field-{m}-{i}")))
        for v, b in pairs:
            plus = [m * x + y for x, y in zip(v, b, strict=True)]
            minus = [m * x - y for x, y in zip(v, b, strict=True)]
            u, w = dot(plus, plus), dot(minus, minus)
            yield dict(m=m, v=v, b=b, plus=plus, minus=minus,
                       energy=(u + w) / 4, hc=(u - w) / (4 * m))


def walen():
    # Stationary front normal to x. Both sides have the same tangential boost.
    boost = (Q(0), Q(-1, 4), Q(5, 7))
    rotations = ((0, 5), (3, -4), (-4, -3))
    for m, sign, bn in product((Q(1), Q(3, 2), Q(7, 5)), (Q(-1), Q(1)), (Q(-2, 3), Q(1))):
        b1 = (bn, Q(3, 2), Q(0))
        v1 = [sign * x / m + y for x, y in zip(b1, boost, strict=True)]
        for c, s in rotations:
            b2 = (bn, Q(3 * c, 10), Q(3 * s, 10))
            v2 = [sign * x / m + y for x, y in zip(b2, boost, strict=True)]
            yield dict(m=m, p=m + Q(7, 3), sign=sign, b1=b1, b2=b2, v1=v1, v2=v2)


def waves():
    speeds = (Q(1, 3), Q(1), Q(9, 4), Q(5), Q(49, 3))
    angles = []
    for sign in (-1, 1):
        angles.extend(((Q(sign), Q(0)), (Q(0), Q(sign))))
        for other in (-1, 1):
            angles.append((Q(3 * sign, 5), Q(4 * other, 5)))
            angles.append((Q(12 * sign, 13), Q(5 * other, 13)))
    for a2, b2, (c, s) in product(speeds, speeds, angles):
        roots = None
        if s == 0:
            roots = sorted((a2, b2))
        if c == 0:
            roots = [Q(0), a2 + b2]
        yield dict(a2=a2, b2=b2, c=c, s=s,
                   delta=(a2 - b2)**2 + 4 * a2 * b2 * s**2,
                   alfven=b2 * c**2, value=-(b2 * c * s)**2, roots=roots)


def forces():
    for i in range(48):
        v, b = samples(f"flow-{i}"), samples(f"center-{i}")
        left = [samples(f"low-{i}-{k}") for k in range(3)]
        right = [samples(f"high-{i}-{k}") for k in range(3)]
        db = [[(y - x) / 2 for x, y in zip(lo, hi, strict=True)]
              for lo, hi in zip(left, right, strict=True)]
        j = [db[d][k] - db[k][d] for _, d, k in CYCLIC]
        e = cross(b, v)
        bb, bv = dot(b, b), dot(b, v)
        flux = [bb * x - bv * y for x, y in zip(v, b, strict=True)]
        yield dict(v=v, b=b, left=left, right=right, j=j, force=cross(j, b),
                   e=e, flux=flux)


def monopole():
    # Sample the exact curl of (0, 0, x^3 y) plus a unit guide field.
    coords = (Q(0), Q(-1, 2), Q(2, 3))
    for x, y, h in product(coords, coords, (Q(1), Q(1, 2), Q(1, 3))):
        b = [x**3, -3 * x**2 * y, Q(1)]
        yield dict(x=x, y=y, h=h, b=b, div=h**2, parallel=[z * h**2 for z in b])


def advance(shape, faces, edges, dt):
    """Scatter each edge contribution onto the two faces sharing it per plane."""
    result = [list(field) for field in faces]
    for i, j, k in CYCLIC:
        width = shape[j]
        if width == 1:
            continue
        stride = prod(shape[:j])
        for p in range(prod(shape)):
            q = p - stride if (p // stride) % width else p + (width - 1) * stride
            for axis, change in ((i, dt * edges[k][p]), (k, -dt * edges[i][p])):
                result[axis][p] += change
                result[axis][q] -= change
    return result


def ct():
    shapes = ((3, 4, 1), (5, 3, 1), (3, 4, 2), (3, 3, 3))
    for shape, integral in product(shapes, (True, False)):
        n = prod(shape)
        dt = Q(1) if integral else Q(2, 7)
        potential, *emfs = [
            [samples(f"edge-{shape}-{step}-{k}", n, integral) for k in range(3)]
            for step in range(5)
        ]
        background = [[Q(x)] * n for x in (1, -2, 3)]
        faces = [advance(shape, background, potential, Q(1))]
        for edges in emfs:
            faces.append(advance(shape, faces[-1], edges, dt))
        yield dict(shape=shape, dt=dt, faces=faces, emfs=emfs)


def generate(output):
    (output / "data").mkdir(parents=True, exist_ok=True)
    checksums = []
    for family in (ct, elsasser, forces, monopole, walen, waves):
        path = f"data/{family.__name__}.jsonl"
        rows = [json.dumps(row, sort_keys=True, separators=(",", ":"), default=str)
                for row in family()]
        content = ("\n".join(rows) + "\n").encode("ascii")
        (output / path).write_bytes(content)
        checksums.append(f"{hashlib.sha256(content).hexdigest()}  {path}\n")
        print(f"{path}  {len(rows)} records")
    (output / "SHA256SUMS").write_bytes("".join(checksums).encode("ascii"))


def check_reproduction(root):
    with TemporaryDirectory() as name:
        tmp = Path(name)
        generate(tmp)
        for path in [tmp / "SHA256SUMS", *(tmp / "data").iterdir()]:
            relative = path.relative_to(tmp)
            if path.read_bytes() != (root / relative).read_bytes():
                raise ValueError(f"regeneration differs for {relative}")


if __name__ == "__main__":
    root = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=__doc__)
    action = parser.add_mutually_exclusive_group()
    action.add_argument("--output", type=Path, default=root)
    action.add_argument("--check", action="store_true", help="compare without writing the corpus")
    args = parser.parse_args()
    if args.check:
        check_reproduction(root)
    else:
        generate(args.output)
