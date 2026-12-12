"""Write reproducible rational kinematics certificates."""

import argparse
from fractions import Fraction as Q
from itertools import product
import json
from pathlib import Path


def unit(x, y, z, length):
    return [Q(value, length) for value in (x, y, z)]


AXES = (
    unit(1, 0, 0, 1), unit(0, 1, 0, 1), unit(0, 0, 1, 1),
    unit(3, 4, 0, 5), unit(0, -5, 12, 13), unit(8, 0, -15, 17),
    unit(1, 2, 2, 3), unit(-2, 3, -6, 7),
)
SMALL = (Q(1, 5), Q(1, 3), Q(1, 2), Q(2, 3), Q(3, 4), Q(9, 10))
# With u=(N-1)/(N+1), 1-beta=2/(N²+1). Sample two near-light speeds.
POSITIVE = SMALL + (Q(8191, 8193), Q(189812531, 189812533))
GRID = tuple(-u for u in reversed(POSITIVE)) + (Q(0),) + POSITIVE


def scale(k, v):
    return [k * x for x in v]


def add(p, q, sign=1):
    return [x + sign * y for x, y in zip(p, q)]


def interval(p):
    t, x, y, z = p
    return t*t - x*x - y*y - z*z


def dot(v, w):
    return sum(x * y for x, y in zip(v, w))


def apply(matrix, v):
    return [dot(row, v) for row in matrix]


def compose(left, right):
    columns = list(zip(*right))
    return [[dot(row, col) for col in columns] for row in left]


def speed(u):
    return 2*u / (1 + u*u)


def symmetric_boost(gamma, w):
    """Active boost with time column (gamma, w) and w=gamma*beta."""
    spatial = [[Q(i == j) + x*y/(1 + gamma) for j, y in enumerate(w)]
               for i, x in enumerate(w)]
    return [[gamma, *w]] + [[x, *row] for x, row in zip(w, spatial)]


def boost(u, axis):
    d = 1 - u*u
    return symmetric_boost((1 + u*u)/d, scale(2*u/d, axis))


def boosts():
    for u, axis in product(GRID, AXES):
        matrix = boost(u, axis)
        yield dict(u=u, axis=axis, beta=speed(u), gamma=matrix[0][0],
                   matrix=matrix, inverse=boost(-u, axis))


def collinear():
    for u1, u2 in product(GRID, repeat=2):
        u = (u1 + u2)/(1 + u1*u2)
        b1, b2 = speed(u1), speed(u2)
        yield dict(u1=u1, u2=u2, beta1=b1, beta2=b2, u=u,
                   beta=speed(u), galilean=b1 + b2)


def wigner():
    for ux, uy in product(GRID, repeat=2):
        x, y = boost(ux, AXES[0]), boost(uy, AXES[1])
        matrix, reverse = compose(y, x), compose(x, y)
        commutator = [add(a, b, -1) for a, b in zip(matrix, reverse)]
        # R fixes the time axis, so the first row of R B is also that of B.
        gamma, *w = matrix[0]
        effective = scale(1/gamma, w)
        rotation = compose(matrix, symmetric_boost(gamma, scale(-1, w)))
        c, s = rotation[1][1], rotation[2][1]
        yield dict(ux=ux, uy=uy, bx=speed(ux), by=speed(uy), product=matrix,
                   commutator=commutator, effective=effective, rotation=rotation,
                   cos=c, sin=s, tan=s/c)


def rotation(a):
    """Spatial action of a quaternion proportional to (1, a)."""
    x, y, z = a
    cross = ((0, -z, y), (z, 0, -x), (-y, x, 0))
    q = dot(a, a)
    matrix = [[Q(1), Q(0), Q(0), Q(0)]]
    for i in range(3):
        row = [(1-q)*(i == j) + 2*(a[i]*a[j] + cross[i][j]) for j in range(3)]
        matrix.append([Q(0), *scale(1/(1+q), row)])
    return matrix


def chains():
    for i in range(24):
        axis, u = AXES[i % 8], SMALL[i % 6]
        steps = [dict(u=u, axis=axis)]
        matrix = boost(u, axis)
        for j in range(1, 2 + i % 4):
            a = scale(Q(j, j+1), AXES[(i + 2*j) % 8])
            axis = AXES[(i + 3*j) % 8]
            u = (-1)**j * SMALL[(i + j) % 6]
            steps.extend((dict(cayley=a), dict(u=u, axis=axis)))
            matrix = compose(boost(u, axis), compose(rotation(a), matrix))
        inputs = [[Q(5), *scale(3, AXES[(i + 1) % 8])],
                  [Q(7), *scale(7, AXES[(i + 2) % 8])],
                  [Q(1), *scale(-6, AXES[i % 8])]]
        yield dict(steps=steps, matrix=matrix, inputs=inputs,
                   outputs=[apply(matrix, p) for p in inputs],
                   intervals=[interval(p) for p in inputs])


def pair(energy, parameters, axis):
    """Opposite CM momenta with total energy E = |p| (1/beta1 + 1/beta2)."""
    u, v = parameters
    k = energy / (1/speed(u) + 1/speed(v))
    masses = [k*(1-a*a)/(2*a) for a in parameters]
    momenta = [[k/speed(u), *scale(k, axis)], [k/speed(v), *scale(-k, axis)]]
    return masses, momenta


def scattering():
    equal = (Q(1, 2), Q(1, 2))
    unequal = (Q(1, 2), Q(1, 3))
    channels = (
        (equal, equal),
        (unequal, unequal),
        (unequal, (Q(1, 3), Q(1, 4))),
        (unequal, (Q(1, 3), Q(1, 5))),
    )
    for (a, b), energy, i in product(channels, (7, 10, 35), range(8)):
        kind = "elastic" if a == b else "inelastic"
        initial, incoming = pair(energy, a, AXES[0])
        final, outgoing = pair(energy, b, AXES[i])
        cm = incoming + outgoing
        to_lab = boost((-1)**i * SMALL[(i + energy) % 6], AXES[(i + 3) % 8])
        lab = [apply(to_lab, p) for p in cm]
        p1, p2, p3, p4 = cm
        stu = [interval(add(p1, p2)), interval(add(p1, p3, -1)), interval(add(p1, p4, -1))]
        yield dict(kind=kind, masses=initial + final, cm=cm, lab=lab, to_lab=to_lab, stu=stu)


def compton():
    angles = [(Q(1), Q(0)), (Q(-1), Q(0)), (Q(0), Q(1)), (Q(0), Q(-1))]
    for x, y in ((3, 4), (4, 3)):
        angles.extend((Q(i*x, 5), Q(j*y, 5)) for i, j in product((-1, 1), repeat=2))
    for m, e, (c, s) in product((Q(1), Q(3, 2)), (Q(1, 3), Q(1), Q(17, 3)), angles):
        out = m*e / (m + e*(1-c))
        recoil = [m + e - out, e - out*c, -out*s, Q(0)]
        yield dict(mass=m, energy=e, cos=c, sin=s, scattered=out, recoil=recoil,
                   shift=1/out - 1/e)


def annihilation():
    pairs = ((Q(1, 3), Q(1, 3), 0), (Q(1, 2), Q(-1, 2), 0),
             (Q(3, 4), Q(1, 5), 2), (Q(9, 10), Q(-1, 3), 5))
    for m, i, (u, v, offset) in product((Q(1), Q(7, 5)), range(8), pairs):
        rest = [m, Q(0), Q(0), Q(0)]
        p1 = apply(boost(u, AXES[i]), rest)
        p2 = apply(boost(v, AXES[(i + offset) % 8]), rest)
        yield dict(mass=m, p1=p1, p2=p2, total2=interval(add(p1, p2)), lower=4*m*m)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    directory = parser.parse_args().directory
    directory.mkdir(parents=True, exist_ok=True)
    for family in (boosts, collinear, wigner, chains, scattering, compton, annihilation):
        path = directory / (family.__name__ + ".jsonl")
        with path.open("w", encoding="ascii", newline="\n") as stream:
            for row in family():
                stream.write(json.dumps(row, default=str, sort_keys=True, separators=(",", ":")) + "\n")


if __name__ == "__main__":
    main()
