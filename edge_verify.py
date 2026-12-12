"""Exact SSH edge certificates. All matrices use sparse rows of rational entries."""

import json
from fractions import Fraction as Q
from math import prod
from pathlib import Path


OPEN = {
    (n, v, w)
    for n in (3, 4, 8, 12, 16, 32)
    for v, w in (("1", "2"), ("2", "1"), ("3/2", "3/2"),
                 ("2/3", "5/4"), ("5/4", "2/3"), ("3", "4"))
}
PERIOD = {
    (("1", "3", "1/2"), ("2", "1", "2")),
    (("2", "1", "2"), ("1", "3", "1/2")),
    (("1", "2", "3"), ("3", "1", "2")),
    (("2", "1/2", "3/4", "1"), ("1", "3", "1", "2")),
}
FIELDS = {
    "open": set("kind n v w delta left right residual obc_det pbc_det "
                "coupling lower2 upper2 pivots".split()),
    "period": set("kind v w delta transfer left residual pbc_det".split()),
}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def rational(value):
    require(type(value) is str, "expected fraction string")
    try:
        result = Q(value)
    except ZeroDivisionError as exc:
        raise ValueError("zero denominator") from exc
    require(str(result) == value, "fraction not in reduced form")
    return result


def vector(values, n):
    require(type(values) is list and len(values) == n, "vector dimension")
    return [rational(x) for x in values]


def chain(v, w):
    """Interleave A and B. The last w wraps only when supplied."""
    n = len(v)
    h = [{} for _ in range(2 * n)]
    for i, t in enumerate(v):
        h[2*i][2*i + 1] = h[2*i + 1][2*i] = t
    for i, t in enumerate(w):
        a, b = 2 * ((i + 1) % n), 2*i + 1
        h[a][b] = h[b][a] = t
    return h


def product(a, b):
    out = []
    for row in a:
        values = {}
        for k, x in row.items():
            for j, y in b[k].items():
                values[j] = values.get(j, 0) + x*y
        out.append({j: x for j, x in values.items() if x})
    return out


def act(h, x):
    return [sum(a*x[j] for j, a in row.items()) for row in h]


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def determinant(h):
    """Eliminate directly, including the seam in the periodic matrix."""
    a = [row.copy() for row in h]
    result = Q(1)
    for j in range(len(h)):
        p = next((i for i in range(j, len(h)) if a[i].get(j)), None)
        if p is None:
            return Q(0)
        if p != j:
            a[p], a[j] = a[j], a[p]
            result = -result
        result *= a[j][j]
        for i in range(j + 1, len(h)):
            if a[i].get(j):
                factor = a[i][j] / a[j][j]
                for k, x in a[j].items():
                    a[i][k] = a[i].get(k, 0) - factor*x
    return result


def matrices(h, delta):
    # Gamma H Gamma = -H gives pairing and negates every odd power.
    signs = [1, -1] * (len(h) // 2)
    for i, row in enumerate(h):
        for j, x in row.items():
            require(h[j].get(i) == x, "symmetry")
            require((signs[i] + signs[j])*x == 0, "chiral anticommutator")
    square = product(h, h)
    odd = h
    for power in (1, 3, 5, 7):
        if power > 1:
            odd = product(odd, square)
        require(sum(row.get(i, 0) for i, row in enumerate(odd)) == 0,
                f"trace of power {power}")

    shifted = [dict(row) for row in h]
    expected = [dict(row) for row in square]
    for i, g in enumerate(signs):
        shifted[i][i] = g*delta
        expected[i][i] += delta**2
        require(2*g*shifted[i][i] == 2*delta != 0, "broken chiral symmetry")
    require(product(shifted, shifted) == expected, "staggered square")
    return square, shifted


def edge_actions(h, shifted, delta, left, right, residual):
    """Test every site, including both ends, before and after staggering."""
    size = len(h)
    lvec, rvec = [0]*size, [0]*size
    lvec[::2], rvec[1::2] = left, right
    require(lvec[0] == rvec[-1] == 1 and residual != 0, "boundary amplitudes")
    for x, energy, end in ((lvec, delta, -1), (rvec, -delta, 0)):
        error = [0]*size
        error[end] = residual
        require(act(h, x) == error, "open edge residual")
        require(act(shifted, x) == [energy*t + e for t, e in zip(x, error)],
                "staggered edge residual")
    return dot(lvec, act(h, rvec))


def trivial_bound(square, gap2, pivots):
    """Reconstruct H^2-gap2 I = L D L^T and check the row bounds."""
    require(all(d > 0 for d in pivots), "nonpositive LDL pivot")
    size = len(square)
    ld = [{i: d} for i, d in enumerate(pivots)]
    lt = [{i: Q(1)} for i in range(size)]
    target = [dict(row) for row in square]
    for i, row in enumerate(target):
        row[i] -= gap2
        require(row[i] >= sum(abs(x) for j, x in row.items() if j != i),
                "Gershgorin bound")
        if i >= 2:
            # Each sublattice forms one tridiagonal block with stride two.
            ld[i][i-2] = row[i-2]
            lt[i-2][i] = row[i-2] / pivots[i-2]
    require(product(ld, lt) == target, "LDL reconstruction")


def positive_shift(square, shift):
    """Sylvester test by leading minors on both sublattices of H^2-shift I."""
    for parity in (0, 1):
        previous, current = 0, 1
        for i in range(parity, len(square), 2):
            row = square[i]
            require(set(row) <= {i-2, i, i+2}, "squared block bandwidth")
            following = (row[i] - shift)*current - row.get(i-2, 0)**2 * previous
            if following <= 0:
                return False
            previous, current = current, following
    return True


def splitting(h, square, left, right, lower2, upper2, v, w):
    # B <- A block. Back substitution builds rows of the inverse from the end.
    q = [{j//2: x for j, x in row.items()} for row in h[1::2]]
    n = len(q)
    inverse = [{} for _ in range(n)]
    for i in reversed(range(n)):
        a = q[i][i]
        inverse[i][i] = 1 / a
        if i + 1 < n:
            for k, x in inverse[i+1].items():
                inverse[i][k] = -q[i][i+1]*x / a
    require(product(q, inverse) == [{i: 1} for i in range(n)], "inverse")

    # E_min = 1/||inverse||_2. The Frobenius norm bounds this norm above,
    # and the normalized matrix element between the two trials bounds it below.
    frob2 = sum(x*x for row in inverse for x in row.values())
    element = dot(left, act(inverse, right))
    norm2 = dot(left, left)
    r = v / w
    scale = w * r**n
    t = sum((i+1)*r**(2*i) for i in range(n))
    require(frob2 * scale**2 == abs(element) * scale == t, "inverse sums")
    require((1-r**2)**2*t == 1 - (n+1)*r**(2*n) + n*r**(2*n+2),
            "weighted geometric series")
    require(lower2 == 1 / frob2 and upper2 == (norm2 / element)**2,
            "splitting bounds")
    # An independent eigenvalue enclosure, without computing a square root.
    require(0 < lower2 <= upper2 and positive_shift(square, lower2)
            and not positive_shift(square, upper2), "spectral enclosure")


def check_chain(row, v, w, delta, left):
    n = len(v)
    residual = rational(row["residual"])
    h = chain(v, w[:-1])
    square, shifted = matrices(h, delta)
    obc = determinant(h)
    pbc = determinant(chain(v, w))
    require(obc == (-1)**n * prod(v)**2 != 0, "open determinant")
    require(pbc == rational(row["pbc_det"]) ==
            (-1)**n * (prod(v) - (-1)**n * prod(w))**2, "periodic determinant")

    if row["kind"] == "period":
        transfer = rational(row["transfer"])
        require(transfer == prod(-a/b for a, b in zip(v, w))
                and w[-1]*transfer == -residual, "period transfer")
        right = [Q(1)]*n
        for i in reversed(range(n-1)):
            right[i] = -v[i+1]*right[i+1] / w[i]
        edge_actions(h, shifted, delta, left, right, residual)
        # Repeat the cell. The seam becomes an interior bond at both energies.
        twice = chain(v*2, (w*2)[:-1])
        _, staggered = matrices(twice, delta)
        edge_actions(twice, staggered, delta,
                     left + [transfer*x for x in left],
                     [transfer*x for x in right] + right, residual*transfer)
        require((abs(transfer) < 1) == (prod(v) < prod(w)), "product criterion")
        for mode in (left, right):
            block = dot(mode, mode)
            if abs(transfer) < 1:
                norm2 = block / (1 - transfer**2)
                require(norm2 > block and norm2 == block + transfer**2*norm2,
                        "half-line norm")
            else:
                require(transfer**2 * block >= block >= 1, "no decay")
        return

    a, b = v[0], w[0]
    r = a / b
    right = vector(row["right"], n)
    coupling = edge_actions(h, shifted, delta, left, right, residual)
    require(right == left[::-1] and residual == a*(-r)**(n-1), "reflection")
    require(obc == rational(row["obc_det"]), "open determinant record")
    norm2 = dot(left, left)
    require(norm2 == sum(r**(2*i) for i in range(n)), "mode norm")
    require(coupling == residual == norm2*rational(row["coupling"]),
            "projected coupling")
    if r < 1:
        require(row["pivots"] is None, "unexpected pivot data")
        require(all(abs(y) == r*abs(x) < abs(x) <= 1
                    for x, y in zip(left, left[1:])), "decaying solution")
        infinite_norm2 = 1 / (1-r**2)
        require(infinite_norm2 > norm2 and
                norm2 + r**(2*n)*infinite_norm2 == infinite_norm2,
                "half-line norm with tail")
        splitting(h, square, left, right, rational(row["lower2"]),
                  rational(row["upper2"]), a, b)
    else:
        require(row["lower2"] is row["upper2"] is None, "unexpected bounds")
        if r > 1:
            require(all(abs(y) == r*abs(x) > abs(x) >= 1
                        for x, y in zip(left, left[1:])), "growing solution")
            trivial_bound(square, (a-b)**2, vector(row["pivots"], 2*n))
        else:
            require(norm2 == n and row["pivots"] is None, "critical chain")


def check_row(row):
    require(type(row) is dict and type(row.get("kind")) is str, "row type")
    kind = row["kind"]
    require(kind in FIELDS and set(row) == FIELDS[kind], "row fields")
    delta = rational(row["delta"])
    require(delta == Q(2, 7), "staggering")
    if kind == "open":
        n = row["n"]
        require(type(n) is int and 3 <= n <= 32, "cell count")
        v, w = [rational(row["v"])]*n, [rational(row["w"])]*n
        key = (n, row["v"], row["w"])
    else:
        require(type(row["v"]) is list and len(row["v"]) in (3, 4), "period")
        n = len(row["v"])
        v, w = vector(row["v"], n), vector(row["w"], n)
        key = (tuple(row["v"]), tuple(row["w"]))
    require(min(v + w) > 0, "nonpositive hopping")
    check_chain(row, v, w, delta, vector(row["left"], n))
    return key


def coverage(keys):
    require(len(keys) == len(OPEN) + len(PERIOD) and set(keys) == OPEN | PERIOD,
            "missing, duplicate or unexpected chain")


def verify(rows):
    coverage([check_row(row) for row in rows])


def unique(pairs):
    row = dict(pairs)
    require(len(row) == len(pairs), "duplicate field")
    return row


def mutations(rows):
    def reject(test, *args):
        try:
            test(*args)
        except ValueError:
            return 1
        raise RuntimeError(f"edge mutation survived in {test.__name__}")

    count = 0
    # Exercise every field in every phase, including omitted witnesses.
    for row in rows:
        for name, value in row.items():
            if name == "kind":
                changed = "unknown"
            elif value is None:
                changed = "0"
            elif type(value) is list:
                changed = value.copy()
                i = len(value) // 2
                changed[i] = str(rational(value[i]) + 1)
            elif type(value) is int:
                changed = float(value)
            else:
                changed = str(rational(value) + 1)
            count += reject(check_row, {**row, name: changed})
    first = rows[0]
    count += reject(check_row, {**first, "extra": 0})
    count += reject(check_row, {k: v for k, v in first.items() if k != "left"})
    count += reject(check_row, {**first, "delta": "4/14"})
    count += reject(check_row, {**first, "left": first["left"][:-1]})
    count += reject(unique, [("n", 3), ("n", 4)])
    keys = list(OPEN | PERIOD)
    count += reject(coverage, keys[:-1])
    count += reject(coverage, keys[:-1] + keys[:1])

    # Matrix faults independent of record parsing.
    h = chain([Q(1)]*4, [Q(2)]*3)
    h[0][0] = Q(1, 97)
    count += reject(matrices, h, Q(2, 7))
    del h[0][0]
    h[0][1] *= -1
    count += reject(matrices, h, Q(2, 7))
    return count


if __name__ == "__main__":
    path = Path(__file__).resolve().parent / "data" / "edge.jsonl"
    with path.open(encoding="utf-8") as stream:
        records = [json.loads(line, object_pairs_hook=unique) for line in stream]
    verify(records)
    killed = mutations(records)
    print(f"edge PASS open={len(OPEN)} periods={len(PERIOD)} mutations={killed}")
