"""Independent rational plane-wave and cyclotomic finite-ring verifier."""

import json
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import lcm
from pathlib import Path


# Counterclockwise, starting at the missing point of the rational chart.
ANGLES = (None, "-3", "-1", "-1/2", "0", "1/2", "1", "3")
HOPS = (("1", "2"), ("2", "1"), ("3/2", "3/2"), ("2/3", "5/4"),
        ("10000", "100000001/10000"), ("100000001/10000", "10000"))
# Coefficients of the monic cyclotomic polynomials, in ascending order.
PHI = {4: (1, 0, 1), 8: (1, 0, 0, 0, 1), 12: (1, 0, -1, 0, 1),
       16: (1, 0, 0, 0, 0, 0, 0, 0, 1)}
DOMAIN = {("ssh", *vw, t) for vw, t in product(HOPS, ANGLES)}
DOMAIN.update(("ring", *vw, n) for vw, n in product(HOPS, PHI))
DOMAIN.update(product(("honeycomb", "square"), ("1", "3/5"), ANGLES, ANGLES))
INPUTS = {"ssh": ("v", "w", "t"), "ring": ("v", "w", "n"),
          "square": ("h", "tx", "ty"), "honeycomb": ("h", "tx", "ty")}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def phase(t):
    if t is None:
        return -1, 0
    slope = Q(t)
    chord = Q(2) / (1 + slope**2)
    c, s = chord - 1, slope * chord
    require(c*c + s*s == 1 and s == slope * (1 + c), "unit circle")
    return c, s


def mul(z, u):
    x, y = z
    a, b = u
    return x*a - y*b, x*b + y*a


def conj(z):
    return z[0], -z[1]


def add(z, u):
    return z[0] + u[0], z[1] + u[1]


def check_operator(h, e2):
    # Anticommutation maps every energy eigenspace bijectively to its partner.
    sign = (1, -1)
    for i, j in product(range(2), repeat=2):
        require(h[i][j] == conj(h[j][i]), "Hermitian symmetry")
        anti = mul((sign[i] + sign[j], 0), h[i][j])
        require(anti == (0, 0), "chiral anticommutator")
        square = add(mul(h[i][0], h[0][j]), mul(h[i][1], h[1][j]))
        require(square == (e2 if i == j else 0, 0), "squared Hamiltonian")


def det(p, q):
    return p[0]*q[1] - p[1]*q[0]


def winding(v, w):
    vertices = [(v + w*c, w*s) for c, s in map(phase, ANGLES)]
    # Consecutive radii sweep positive angles less than pi. For v < w,
    # the origin lies between the opposite real vertices inside the polygon.
    # Every arc can then deform to its chord outside the open polygon.
    # For v > w the entire disk lies in x > 0.
    turns = 0
    inside = True
    for p, q in zip(vertices, vertices[1:] + vertices[:1]):
        require(det((p[0]-v, p[1]), (q[0]-v, q[1])) > 0, "orientation")
        cross = det(p, q)
        inside &= cross > 0
        if p[1] <= 0 < q[1] and cross > 0:
            turns += 1
        if q[1] <= 0 < p[1] and cross < 0:
            turns -= 1
    require(((0, 0) in vertices) == (v == w), "critical vertex")
    if v == w:
        return None
    require(turns == int(inside) == int(w > v), "winding criterion")
    return turns


def band(kind, first, second, last):
    fields = {}
    if kind == "ssh":
        v, w = Q(first), Q(second)
        x = phase(last)
        stencil = [(v, (1, 0)), (w, x)]
        e2 = v*v + w*w + 2*v*w*x[0]
        gap2 = 4 * (v - w)**2
        require(4*e2 - gap2 == 8*v*w*(1 + x[0]) >= 0, "minimum gap")
        require((4*e2 == gap2) == (last is None), "zone boundary")
        require((gap2 == 0) == (v == w), "gap closing")
        fields.update(gap2=str(gap2), nu=winding(v, w))
    else:
        h, x, y = Q(first), phase(second), phase(last)
        if kind == "honeycomb":
            stencil = [(h, z) for z in ((1, 0), x, y)]
            cos_diff = x[0]*y[0] + x[1]*y[1]
            e2 = h*h * (3 + 2*(x[0] + y[0] + cos_diff))
        else:
            stencil = [(h, z) for z in (x, conj(x), y, conj(y))]
            e2 = (2*h*(x[0] + y[0]))**2

    # Act on both sublattice plane waves at the origin, reversing each
    # displacement on the return hop. Compare H² with the scalar dispersion.
    ab = ba = (0, 0)
    for hop, z in stencil:
        ab = add(ab, mul((hop, 0), conj(z)))
        ba = add(ba, mul((hop, 0), z))
    check_operator((((0, 0), ab), (ba, (0, 0))), e2)
    fields.update(dx=str(ba[0]), dy=str(ba[1]), e2=str(e2))
    return fields


def reduce_z(n, terms):
    """Reduce terms (k, c) representing c*z**k for a primitive nth root z."""
    a = [0] * n
    for k, c in terms:
        a[k % n] += c
    phi = PHI[n]
    degree = len(phi) - 1
    for k in range(n - 1, degree - 1, -1):
        leading = a[k]
        for j, coeff in enumerate(phi):
            a[k - degree + j] -= coeff * leading
    return a[:degree]


def integer(n, terms):
    constant, *tail = reduce_z(n, terms)
    require(not any(tail), "nonrational cyclotomic remainder")
    return constant


def fourier(n):
    """Store exponents of the unnormalised Fourier matrix F."""
    return [[m*j for j in range(n)] for m in range(n)]


def gram(f):
    """F* F = n I implies Parseval for F / sqrt(n)."""
    n = len(f)
    for j, k in product(range(n), repeat=2):
        inner = integer(n, ((row[j] - row[k], 1) for row in f))
        require(inner == n * (j == k), "Fourier Gram matrix")


def periodic(n, a, b):
    h = [{} for _ in range(2*n)]
    for i in range(0, 2*n, 2):
        for j, hop in ((i + 1, a), ((i - 1) % (2*n), b)):
            h[i][j] = h[j][i] = hop
    return h


def real_moments(h, f, a, b):
    n = len(f)
    trace2 = trace4 = 0
    for i, row in enumerate(h):
        square = Counter()
        for k, weight in row.items():
            require(h[k].get(i) == weight and i % 2 != k % 2, "ring symmetry")
            for column, other in h[k].items():
                square[column] += weight * other
        trace2 += square[i]
        trace4 += sum(c*c for c in square.values())

        # Same-sublattice entries vanish by the symmetry check. Verify the
        # other entries of H F - F diag(H_j), on both sublattices.
        sign = 1 if i % 2 else -1
        for j in range(n):
            lhs = [(f[k//2][j], c) for k, c in row.items()]
            exp = f[i//2][j]
            lhs.extend([(exp, -a), (exp + sign*j, -b)])
            require(integer(n, lhs) == 0, "Bloch diagonalization")
    return trace2, trace4


def ring(v, w, n):
    scale = lcm(v.denominator, w.denominator)
    a, b = int(v*scale), int(w*scale)
    f = fourier(n)
    gram(f)
    t2, t4 = real_moments(periodic(n, a, b), f, a, b)
    second, fourth = [], []
    determinant = [1]
    for j in range(n):
        e2 = [(0, a*a + b*b), (j, a*b), (-j, a*b)]
        second.extend(e2)
        fourth.extend((k+r, c*d) for k, c in e2 for r, d in e2)
        # Each block contributes -E² to the determinant.
        terms = ((k+r, -c*d) for k, c in enumerate(determinant) for r, d in e2)
        determinant = reduce_z(n, terms)
    require(t2 == 2*integer(n, second) == 2*n*(a*a + b*b), "second moment")
    require(t4 == 2*integer(n, fourth) == 2*n*(a**4 + 4*a*a*b*b + b**4),
            "fourth moment")
    d = integer(n, enumerate(determinant))
    require(d == (-1)**n * (a**n - (-b)**n)**2, "cyclic determinant")
    return dict(trace2=str(Q(t2, scale**2)), trace4=str(Q(t4, scale**4)),
                det=str(Q(d, scale**(2*n))))


def check_row(row):
    require(type(row) is dict and type(row.get("kind")) is str, "record type")
    kind = row["kind"]
    require(kind in INPUTS and set(INPUTS[kind]) <= row.keys(), "missing inputs")
    key = (kind, *(row[name] for name in INPUTS[kind]))
    require(all(type(item) in (str, int, type(None)) for item in key)
            and key in DOMAIN, "unknown inputs")
    if kind == "ring":
        fields = ring(Q(key[1]), Q(key[2]), key[3])
    else:
        fields = band(*key)
    require(set(row) == {"kind", *INPUTS[kind], *fields}, "record fields")
    for name, expected in fields.items():
        require(type(row[name]) is type(expected) and row[name] == expected,
                f"{key} invalid {name}")
    return key


def verify(rows):
    seen = set()
    for row in rows:
        key = check_row(row)
        require(key not in seen, "duplicate record")
        seen.add(key)
    require(seen == DOMAIN, "incomplete bulk coverage")


def rejected(operation, *args):
    try:
        operation(*args)
    except ValueError:
        return 1
    raise RuntimeError(f"mutation survived in {operation.__name__}")


def mutations(rows):
    count = 0
    for row in rows:
        for name in sorted(row.keys() - {"kind", *INPUTS[row["kind"]]}):
            value = row[name]
            wrong = str(Q(value) + 1) if type(value) is str else int(value != 1)
            count += rejected(check_row, {**row, name: wrong})

    ssh = next(row for row in rows if row["kind"] == "ssh" and row["nu"] == 1)
    for bad in (dict(ssh, nu=True), dict(ssh, extra=0), dict(ssh, v="2/2"),
                dict(ssh, e2=1.0), dict(ssh, kind="unknown"), {"kind": "ssh"}):
        count += rejected(check_row, bad)
    count += rejected(verify, rows[:-1])
    count += rejected(verify, [rows[0], rows[0]])
    one, zero = (1, 0), (0, 0)
    count += rejected(check_operator, ((one, zero), (zero, one)), 1)
    count += rejected(check_operator, ((zero, one), (zero, zero)), 0)
    count += rejected(check_operator, ((zero, one), (one, zero)), 2)
    for n in PHI:
        f = fourier(n)
        f[-1][1] += 1
        count += rejected(gram, f)
        h = periodic(n, 1, 2)
        h[0][2*n-1] = h[-1][0] = -2
        count += rejected(real_moments, h, fourier(n), 1, 2)
    return count


def unique_fields(pairs):
    row = dict(pairs)
    require(len(row) == len(pairs), "duplicate field")
    return row


if __name__ == "__main__":
    with (Path(__file__).parent / "data" / "bulk.jsonl").open(encoding="utf-8") as stream:
        records = [json.loads(line, object_pairs_hook=unique_fields) for line in stream]
    verify(records)
    counts = Counter(row["kind"] for row in records)
    summary = " ".join(f"{k}={counts[k]}" for k in sorted(counts))
    print(f"bulk PASS {summary} mutations={mutations(records)}")
