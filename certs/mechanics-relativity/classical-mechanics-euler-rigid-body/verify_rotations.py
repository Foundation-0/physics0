"""Verify rational full midpoint witnesses and three axis Cayley substeps."""

from copy import deepcopy
from fractions import Fraction as Q
import json
from pathlib import Path


class Invalid(ValueError):
    """An algebraic or encoding constraint failed."""


def check(ok, reason):
    if not ok:
        raise Invalid(reason)


def distinct(pairs):
    obj = dict(pairs)
    check(len(obj) == len(pairs), "duplicate key")
    return obj


def rational(value):
    check(type(value) is str, "expected a rational string")
    try:
        q = Q(value)
    except (ValueError, ZeroDivisionError) as exc:
        raise Invalid("invalid rational") from exc
    check(str(q) == value, "unreduced rational")
    return q


def vector(items):
    check(type(items) is list and len(items) == 3, "expected three entries")
    return tuple(map(rational, items))


AXES = range(3)
ID = tuple(tuple(Q(i == j) for j in AXES) for i in AXES)


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def transpose(m):
    return tuple(zip(*m))


def matvec(m, v):
    return tuple(dot(row, v) for row in m)


def product(a, b):
    return tuple(matvec(transpose(b), row) for row in a)


def add(a, b, scale=1):
    return tuple(tuple(x + scale*y for x, y in zip(r, s)) for r, s in zip(a, b))


def skew(v):
    x, y, z = v
    return ((0, -z, y), (z, 0, -x), (-y, x, 0))


def determinant(m):
    return dot(m[0], matvec(skew(m[1]), m[2]))


def solve(a, b):
    """Gauss-Jordan elimination with exact pivot tests for A X = B."""
    rows = [list(r + s) for r, s in zip(a, b)]
    for k in AXES:
        pivot = next((j for j in range(k, 3) if rows[j][k]), None)
        check(pivot is not None, "singular system")
        rows[k], rows[pivot] = rows[pivot], rows[k]
        rows[k] = [x / rows[k][k] for x in rows[k]]
        for j in AXES:
            if j != k:
                rows[j] = [x - rows[j][k]*y for x, y in zip(rows[j], rows[k])]
    answer = tuple(tuple(row[3:]) for row in rows)
    check(product(a, answer) == b, "matrix solve")
    return answer


def rotation(r):
    check(product(transpose(r), r) == ID, "orthogonality")
    check(determinant(r) == 1, "orientation")


def cayley(s, t):
    left = add(ID, s, -t)
    r = solve(left, add(ID, s, t))
    rotation(r)
    return r


def axis_step(state, k, h, moment):
    s = skew(ID[k])
    rate = -h / (2*moment)
    t = state[k]*rate
    r = cayley(s, t)
    after = matvec(r, state)
    check(after[k] == state[k], "axis component")
    check(dot(after, after) == dot(state, state), "split Casimir")

    # The angle depends on L_k. Differentiate (1-tS)R=1+tS, then R(t)L.
    derivative = solve(add(ID, s, -t), product(s, add(ID, r)))
    column = matvec(derivative, state)
    correction = tuple(tuple(x*y for y in ID[k]) for x in column)
    jac = add(r, correction, rate)
    check(determinant(jac) == 1, "volume")
    check(product(product(jac, skew(state)), transpose(jac)) == skew(after),
          "Lie-Poisson tensor")
    return after


def energy(state, moments):
    return sum(x*x/i for x, i in zip(state, moments))


def verify(record):
    keys = {"h", "moments", "start", "midpoint", "end", "stages"}
    check(type(record) is dict and record.keys() == keys, "wrong schema")
    moments = vector(record["moments"])
    h = rational(record["h"])
    check(h != 0 and min(moments) > 0, "invalid step or inertia")
    start, mid, end = (vector(record[k]) for k in ("start", "midpoint", "end"))
    check(all(a+b == 2*m for a, b, m in zip(start, end, mid)), "midpoint")
    omega = tuple(x/i for x, i in zip(mid, moments))
    rhs = matvec(skew(mid), omega)
    check(all(b-a == h*f for a, b, f in zip(start, end, rhs)), "midpoint field")
    full = cayley(skew(omega), -h/2)
    check(matvec(full, start) == end, "midpoint rotation")
    check(dot(start, start) == dot(end, end), "midpoint Casimir")
    check(energy(start, moments) == energy(end, moments), "midpoint energy")

    stages = record["stages"]
    check(type(stages) is list and len(stages) == 3, "wrong stage count")
    state = start
    for k in AXES:
        before = state
        state = axis_step(before, k, h, moments[k])
        check(state == vector(stages[k]), f"stage {k+1}")
        check(axis_step(state, k, -h, moments[k]) == before, "stage reversal")
    check(dot(state, state) == dot(start, start), "composite Casimir")
    return energy(state, moments) != energy(start, moments)


def noncommutativity():
    x = cayley(skew(ID[0]), Q(1))
    y = cayley(skew(ID[1]), Q(1))
    xy, yx = product(x, y), product(y, x)
    rotation(xy)
    rotation(yx)
    diff = add(xy, yx, -1)
    norm2 = sum(dot(row, row) for row in diff)
    check(norm2 == 6 and xy != yx, "finite rotations must differ")
    return norm2


def corruptions(record):
    for name, value in record.items():
        yield {key: val for key, val in record.items() if key != name}
        if name == "h":
            yield dict(record, h=str(rational(value)+1))
        elif name == "stages":
            for k in AXES:
                for j in AXES:
                    bad = deepcopy(record)
                    bad[name][k][j] = str(rational(value[k][j])+1)
                    yield bad
        else:
            for j in AXES:
                bad = deepcopy(record)
                bad[name][j] = str(rational(value[j])+1)
                yield bad
    for h in ("0", "1/0", "1/1", "0.25", True, 1, None):
        yield dict(record, h=h)
    yield dict(record, stages=record["stages"][::-1])
    yield dict(record, stages=record["stages"][:2])
    yield dict(record, moments=["1", "2", "-1"])
    yield dict(record, extra="0")


def main():
    path = Path(__file__).with_name("data") / "rotations.jsonl"
    rows = [json.loads(line, object_pairs_hook=distinct)
            for line in path.read_text(encoding="ascii").splitlines()]
    changed = sum(map(verify, rows))
    check(len(rows) == 64 and 0 < changed < len(rows), "insufficient coverage")
    rejected = 0
    for bad in corruptions(rows[0]):
        try:
            verify(bad)
        except Invalid:
            rejected += 1
        else:
            raise Invalid("accepted false certificate")
    for bad in ((ID[0], ID[2], ID[1]), (ID[0], ID[0], ID[2])):
        try:
            rotation(bad)
        except Invalid:
            rejected += 1
        else:
            raise Invalid("accepted improper or singular rotation")
    print(f"rotations PASS midpoint={len(rows)} split_stages={3*len(rows)} "
          f"split_energy_changes={changed} commutator_norm2={noncommutativity()} "
          f"rejected_mutations={rejected} Casimir_residual=0")


if __name__ == "__main__":
    main()
