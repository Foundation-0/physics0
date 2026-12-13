"""Check inertia certificates by factoring the tensor as a sum of Gram matrices."""

import json
from copy import deepcopy
from fractions import Fraction
from itertools import combinations, product
from pathlib import Path

AXES = range(3)
ZERO = (0, 0, 0)
BASIS = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
FIELDS = {"masses", "d", "v", "mass", "center", "origin", "central",
          "shifted", "gaps", "quadratic"}


class Invalid(ValueError):
    """A malformed or false certificate."""


def require(condition, message):
    if not condition:
        raise Invalid(message)


def unique_object(pairs):
    obj = dict(pairs)
    require(len(obj) == len(pairs), "duplicate field")
    return obj


def parse(values, size):
    require(type(values) is list and len(values) == size, "wrong vector size")
    result = []
    for value in values:
        require(type(value) is str, "expected rational string")
        try:
            number = Fraction(value)
        except (ValueError, ZeroDivisionError) as error:
            raise Invalid("bad rational") from error
        require(str(number) == value, "noncanonical rational")
        result.append(number)
    return tuple(result)


def encoded(value):
    return [encoded(x) for x in value] if isinstance(value, tuple) else str(value)


def sub(a, b):
    return tuple(a[i] - b[i] for i in AXES)


def dot(a, b):
    return sum(a[i] * b[i] for i in AXES)


def cross(a, b):
    x, y, z = a
    u, v, w = b
    return (y*w - z*v, z*u - x*w, x*v - y*u)


def matrix(entry):
    return tuple(tuple(entry(i, j) for j in AXES) for i in AXES)


def trace(a):
    return sum(a[i][i] for i in AXES)


def psd_rank(a):
    """A symmetric 3 by 3 matrix is PSD iff all seven principal minors are nonnegative."""
    require(a == tuple(zip(*a)), "asymmetric tensor")
    pairs = [a[i][i]*a[j][j] - a[i][j]**2 for i, j in combinations(AXES, 2)]
    det = dot(a[0], cross(a[1], a[2]))
    require(min(det, *pairs, *(a[i][i] for i in AXES)) >= 0, "negative minor")
    if det:
        return 3
    if any(pairs):
        return 2
    return int(trace(a) > 0)


def span(points):
    u = next((r for r in points if r != ZERO), ZERO)
    if u == ZERO:
        return 0
    for r in points:
        normal = cross(u, r)
        if normal != ZERO:
            return 3 if any(dot(normal, s) for s in points) else 2
    return 1


def tensor(masses, origin):
    relative = [(m, sub(p, origin)) for m, p in masses]
    columns = [(m, tuple(cross(r, e) for e in BASIS)) for m, r in relative]
    inertia = matrix(lambda i, j: sum(m*dot(c[i], c[j]) for m, c in columns))
    dimension = span([r for _, r in relative])
    # The kernel consists of vectors parallel to every nonzero relative position.
    require(psd_rank(inertia) == (0, 2, 3, 3)[dimension], "inertia rank")

    # In a principal frame the eigenvalues of this matrix are the three
    # triangle gaps. This identity works even for irrational eigenvectors.
    tr = trace(inertia)
    gaps = matrix(lambda i, j: tr * (i == j) - 2*inertia[i][j])
    second = matrix(lambda i, j: sum(2*m*r[i]*r[j] for m, r in relative))
    require(gaps == second and psd_rank(gaps) == dimension, "triangle matrix")
    for i in AXES:
        in_plane = all(r[i] == 0 for _, r in relative)
        require((gaps[i][i] == 0) == in_plane, "perpendicular-axis equality")
    return inertia, gaps, dimension


def verify(row):
    require(type(row) is dict and row.keys() == FIELDS, "wrong fields")
    require(type(row["masses"]) is list and row["masses"], "missing masses")
    masses = []
    for block in row["masses"]:
        m, x, y, z = parse(block, 4)
        require(m > 0, "nonpositive mass")
        masses.append((m, (x, y, z)))
    d, v = parse(row["d"], 3), parse(row["v"], 3)
    total = sum(m for m, _ in masses)
    center = tuple(sum(m*r[i] for m, r in masses) / total for i in AXES)
    require(all(sum(m*(r[i] - center[i]) for m, r in masses) == 0 for i in AXES),
            "first moment")
    inertia, gaps, dim = tensor(masses, ZERO)
    recovered = realize(inertia)
    require(recovered is not None and all(m > 0 for m, _ in recovered),
            "missing positive realization")
    require(all(sum(m*r[i] for m, r in recovered) == 0 for i in AXES),
            "recovered center")
    require(tensor(recovered, ZERO)[0] == inertia, "inverse inertia residual")
    central, _, affine = tensor(masses, center)
    require(affine == span([sub(p, masses[0][1]) for _, p in masses]), "affine rank")
    shifted, _, _ = tensor(masses, tuple(center[i] + d[i] for i in AXES))
    delta = dot(d, d)
    steiner = matrix(lambda i, j: central[i][j] + total*(delta*(i == j) - d[i]*d[j]))
    require(shifted == steiner, "parallel-axis residual")
    gain = trace(shifted) - trace(central)
    require(gain == 2*total*delta and (gain > 0) == (d != ZERO), "trace minimum")

    quadratic = dot(v, tuple(dot(line, v) for line in inertia))
    squares = [(m, cross(r, v)) for m, r in masses]
    require(quadratic == sum(m*dot(c, c) for m, c in squares) >= 0, "quadratic form")
    require((quadratic == 0) == all(c == ZERO for _, c in squares), "nullspace")
    outputs = dict(mass=total, center=center, origin=inertia, central=central,
                   shifted=shifted, gaps=tuple(gaps[i][i] for i in AXES),
                   quadratic=quadratic)
    for key, result in outputs.items():
        require(row[key] == encoded(result), f"incorrect {key}")
    return dim


def realize(inertia):
    """Return centered rational masses for a symmetric tensor, or None if impossible."""
    inertia = tuple(map(tuple, inertia))
    require(len(inertia) == 3 and all(len(row) == 3 for row in inertia)
            and all(type(x) in (int, Fraction) for row in inertia for x in row),
            "expected a rational 3 by 3 tensor")
    require(inertia == tuple(zip(*inertia)), "asymmetric tensor")
    half = Fraction(trace(inertia), 2)
    s = matrix(lambda i, j: half*(i == j) - inertia[i][j])
    masses = []
    while any(row != ZERO for row in s):
        k = max(AXES, key=lambda i: s[i][i])
        pivot = s[k][k]
        # A nonzero PSD matrix always has a positive diagonal entry.
        if pivot <= 0:
            return None
        r = tuple(entry / pivot for entry in s[k])
        masses.extend(((pivot/2, r), (pivot/2, sub(ZERO, r))))
        # The remainder is the Schur complement with row and column k zeroed.
        s = matrix(lambda i, j: s[i][j] - pivot*r[i]*r[j])
    return masses or [(Fraction(1), ZERO)]


def diagonal(moments):
    return matrix(lambda i, j: moments[i]*(i == j))


def geometry_tests():
    feasible = 0
    for moments in product(range(5), repeat=3):
        masses = realize(diagonal(moments))
        require((masses is not None) == (max(moments) <= sum(sorted(moments)[:2])),
                "diagonal feasibility")
        if masses is not None:
            feasible += 1
            a, _, _ = tensor(masses, ZERO)
            require(a == diagonal(moments), "realization")
    # For any nonnegative measure the third gap is twice the integral of z^2.
    require(1 + 1 - 3 == -1 and realize(diagonal((1, 1, 3))) is None,
            "impossible moments")
    # All coordinate gaps are 2, but the principal gap along (1,1,0) is -1.
    b = Fraction(3, 2)
    a = ((2, b, 0), (b, 2, 0), (0, 0, 2))
    u, eigenvalue = (1, 1, 0), Fraction(7, 2)
    require(psd_rank(a) == 3 and all(trace(a) - 2*a[i][i] == 2 for i in AXES),
            "coordinate gaps")
    require(all(dot(a[i], u) == eigenvalue*u[i] for i in AXES)
            and trace(a) - 2*eigenvalue == -1 and realize(a) is None,
            "negative principal gap")
    # A zero diagonal in the remainder cannot mask a nonzero off-diagonal.
    require(realize(((2, 1, 0), (1, 2, 0), (0, 0, 0))) is None,
            "singular pivot obstruction")
    offset = [(1, (-1, 1, 0)), (1, (1, 1, 0))]
    require(tensor(offset, ZERO)[2] == 2 and tensor(offset, (0, 1, 0))[2] == 1,
            "line offset from the origin")
    tilted = [(1, (1, -1, 0)), (1, (1, 0, -1))]
    _, gaps, dim = tensor(tilted, ZERO)
    require(dim == 2 and all(gaps[i][i] > 0 and sum(gaps[i]) == 0 for i in AXES),
            "principal normal (1,1,1)")
    return feasible


def leaves(obj, path=()):
    if isinstance(obj, list):
        for index, item in enumerate(obj):
            yield from leaves(item, path + (index,))
    else:
        yield path, Fraction(obj)


def mutations(row):
    # Exercise every scalar field, including independent corruptions of both
    # halves of each symmetric matrix. Increase |d_i| or the quadratic form
    # so that an input mutation cannot accidentally be a second valid witness.
    v = parse(row["v"], 3)
    for field, value in row.items():
        for path, old in leaves(value, (field,)):
            direction = old if field == "d" else 1
            if field == "v":
                direction = dot(parse(row["origin"][path[1]], 3), v)
            damaged = deepcopy(row)
            target = damaged
            for key in path[:-1]:
                target = target[key]
            target[path[-1]] = str(old + (1 if direction >= 0 else -1))
            yield damaged
        yield {k: x for k, x in row.items() if k != field}
    yield dict(row, unexpected=0)
    yield dict(row, masses=[])
    yield dict(row, d=["1", "0"])
    for value in ("0", "-1", "1/0", "2/2", "1.0", 1, True, None):
        damaged = deepcopy(row)
        damaged["masses"][0][0] = value
        yield damaged


def main():
    path = Path(__file__).resolve().parent / "data" / "inertia.jsonl"
    dimensions = [0]*4
    probe = None
    with path.open(encoding="utf-8") as source:
        for line_no, line in enumerate(source, 1):
            try:
                row = json.loads(line, object_pairs_hook=unique_object)
                dim = verify(row)
            except ValueError as error:
                raise Invalid(f"{path.name} line {line_no}: {error}") from error
            dimensions[dim] += 1
            if dim == 3 and probe is None:
                probe = row
    require(sum(dimensions) == 128 and probe is not None, "incomplete dataset")
    feasible = geometry_tests()
    rejected = 0
    for damaged in mutations(probe):
        try:
            verify(damaged)
        except Invalid:
            rejected += 1
        else:
            raise Invalid("accepted mutated certificate")
    print(f"inertia PASS rows={sum(dimensions)} reconstructed={sum(dimensions)} "
          f"span_counts={dimensions} "
          f"realizable={feasible}/125 rejected_mutations={rejected} residual=0")


if __name__ == "__main__":
    main()
