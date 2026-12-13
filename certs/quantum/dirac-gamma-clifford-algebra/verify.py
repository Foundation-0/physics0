"""Exact Dirac certificates using integer and rational pairs."""

import argparse
import hashlib
import json
from fractions import Fraction
from itertools import combinations, product
from pathlib import Path
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parent
AXES = range(4)
PAIRS = tuple(combinations(AXES, 2))
SIGN = (1, -1, -1, -1)
ZERO, ONE, IM = (0, 0), (1, 0), (0, 1)
HALF = Fraction(1, 2)


class Failure(ValueError):
    """A candidate does not satisfy the named exact equality."""

    def __init__(self, label, actual, expected):
        self.label = label
        super().__init__(f"{label}: got {actual!r}, expected {expected!r}")


def check(label, actual, expected):
    if actual != expected:
        raise Failure(label, actual, expected)


# Scalars are pairs in Z[i], extended to Q[i] only where denominators occur.
def times(a, b):
    x, y = a
    u, v = b
    return x * u - y * v, x * v + y * u


def conjugate(z):
    return z[0], -z[1]


def total(terms):
    re = im = 0
    for x, y in terms:
        re += x
        im += y
    return re, im


def matrix(rows):
    return tuple(tuple(row) for row in rows)


def identity(n):
    return matrix((ONE if i == j else ZERO for j in range(n)) for i in range(n))


def adjoint(a):
    return matrix(map(conjugate, col) for col in zip(*a, strict=True))


def scale(q, a):
    if isinstance(q, tuple):
        return matrix([times(q, z) for z in row] for row in a)
    return matrix([(q * x, q * y) for x, y in row] for row in a)


def add(*terms):
    return matrix([total(col) for col in zip(*rows, strict=True)]
                  for rows in zip(*terms, strict=True))


def multiply(a, b):
    columns = tuple(zip(*b, strict=True))
    return matrix([total(times(x, y) for x, y in zip(row, col, strict=True)
                         if x != ZERO and y != ZERO)
                   for col in columns] for row in a)


def chain(first, *rest):
    for term in rest:
        first = multiply(first, term)
    return first


def trace(a):
    return total(row[i] for i, row in enumerate(a))


def comm(a, b):
    return add(multiply(a, b), scale(-1, multiply(b, a)))


def anti(a, b):
    return add(multiply(a, b), multiply(b, a))


def rank(matrices):
    return row_rank([[z for row in a for z in row] for a in matrices])


def row_rank(a):
    """Rank over Q[i] by fraction-free elimination."""
    rows = [list(row) for row in a]
    r = 0
    for col in range(len(rows[0])):
        pivot = next((i for i in range(r, len(rows)) if rows[i][col] != ZERO), None)
        if pivot is None:
            continue
        rows[r], rows[pivot] = rows[pivot], rows[r]
        p = rows[r][col]
        for i in range(r + 1, len(rows)):
            q = rows[i][col]
            if q != ZERO:
                for j in range(col, len(rows[i])):
                    x, y = times(p, rows[i][j])
                    u, v = times(q, rows[r][j])
                    rows[i][j] = x - u, y - v
        r += 1
    return r


def blocks(a, b, c, d):
    return matrix(x + y for x, y in zip(a + c, b + d, strict=True))


ID, I2 = identity(4), identity(2)
NULL, Z2 = scale(0, ID), scale(0, I2)
X = ((ZERO, ONE), (ONE, ZERO))
Y = ((ZERO, (0, -1)), (IM, ZERO))
Z = ((ONE, ZERO), (ZERO, (-1, 0)))
PAULI = X, Y, Z


def frames():
    spatial = tuple(blocks(Z2, s, scale(-1, s), Z2) for s in PAULI)
    return {
        "dirac": (blocks(I2, Z2, Z2, scale(-1, I2)), *spatial),
        "weyl": (blocks(Z2, I2, I2, Z2), *(scale(-1, g) for g in spatial)),
        "majorana": (blocks(Z2, Y, Y, Z2), scale(IM, blocks(Z, Z2, Z2, Z)),
                     blocks(Z2, scale(-1, Y), Y, Z2),
                     scale((0, -1), blocks(X, Z2, Z2, X))),
    }


def intertwiner(name):
    # Return T, d with U = T/sqrt(d). Only T and d enter any computation.
    if name == "dirac":
        return ID, 1
    off = {"weyl": I2, "majorana": Y}[name]
    return blocks(I2, off, off, scale(-1, I2)), 2


def check_similarity(t, d, source, target):
    th = adjoint(t)
    check("unitarity", multiply(th, t), scale(d, ID))
    for mu in AXES:
        check(f"similarity {mu}", chain(t, source[mu], th), scale(d, target[mu]))


def metric(mu, nu):
    return SIGN[mu] if mu == nu else 0


def dot(a, b):
    return sum(SIGN[j] * a[j] * b[j] for j in AXES)


def slash(g, p):
    return add(*(scale(SIGN[j] * p[j], g[j]) for j in AXES))


def sandwich(g, word):
    return add(*(scale(SIGN[j], chain(g[j], word, g[j])) for j in AXES))


def epsilon(indices):
    if len(set(indices)) < 4:
        return 0
    return (-1) ** sum(indices[j] > indices[k] for j, k in PAIRS)


def trace4(a, b, c, d):
    return 4 * (metric(a, b) * metric(c, d) - metric(a, c) * metric(b, d)
                + metric(a, d) * metric(b, c))


def check_clifford(g):
    for a, b in product(AXES, repeat=2):
        check(f"Clifford {a}{b}", anti(g[a], g[b]), scale(2 * metric(a, b), ID))
    for k in AXES:
        check(f"square {k}", multiply(g[k], g[k]), scale(SIGN[k], ID))
        check(f"adjoint {k}", chain(g[0], adjoint(g[k]), g[0]), g[k])


def check_traces(g, five):
    check("chirality square", multiply(five, five), ID)
    check("chirality adjoint", adjoint(five), five)
    check("chirality trace", trace(five), ZERO)
    for a in AXES:
        check(f"trace {a}", trace(g[a]), ZERO)
        check(f"chirality {a}", anti(g[a], five), NULL)
    table = []
    for a, b in product(AXES, repeat=2):
        ab = multiply(g[a], g[b])
        check(f"trace {a}{b}", trace(ab), (4 * metric(a, b), 0))
        check(f"trace5 {a}{b}", trace(multiply(five, ab)), ZERO)
        for c in AXES:
            abc = multiply(ab, g[c])
            check(f"trace {a}{b}{c}", trace(abc), ZERO)
            for d in AXES:
                indices = a, b, c, d
                word = multiply(abc, g[d])
                tr, tr5 = trace(word), trace(multiply(five, word))
                check(f"trace {indices}", tr, (trace4(*indices), 0))
                check(f"trace5 {indices}", tr5, (0, -4 * epsilon(indices)))
                table.append(dict(indices=indices, trace=tr, trace5=tr5))
    return table


def check_contractions(g):
    # Compare coefficients of all multilinear maps, including repeated indices.
    check("scalar contraction", sandwich(g, ID), scale(4, ID))
    for a in AXES:
        check(f"vector {a}", sandwich(g, g[a]), scale(-2, g[a]))
        for b in AXES:
            ab = multiply(g[a], g[b])
            check(f"pair {a}{b}", sandwich(g, ab), scale(4 * metric(a, b), ID))
            for c in AXES:
                check(f"triple {a}{b}{c}", sandwich(g, multiply(ab, g[c])),
                      scale(-2, chain(g[c], g[b], g[a])))


def check_basis(g, five):
    sigma = tuple(scale(IM, multiply(g[a], g[b])) for a, b in PAIRS)
    for (a, b), tensor in zip(PAIRS, sigma, strict=True):
        check(f"sigma {a}{b}", scale(2, tensor), scale(IM, comm(g[a], g[b])))
    basis = (ID, *g, *sigma, *(multiply(five, a) for a in g), five)
    signs = (1, *SIGN, *(SIGN[a] * SIGN[b] for a, b in PAIRS),
             *(-s for s in SIGN), 1)
    check("Clifford rank", rank(basis), 16)
    for k, (b, sign) in enumerate(zip(basis, signs, strict=True)):
        dual = scale(sign, b)
        check(f"dual {k}", dual, adjoint(b))
        for j, a in enumerate(basis):
            check(f"Gram {j},{k}", trace(multiply(a, dual)), (4 * int(j == k), 0))


def check_projectors(label, left, right):
    for side, p, other in (("first", left, right), ("second", right, left)):
        check(f"{label} {side} idempotent", multiply(p, p), p)
        check(f"{label} {side} orthogonal", multiply(p, other), NULL)
        check(f"{label} {side} trace", trace(p), (2, 0))
    check(f"{label} complete", add(left, right), ID)


def check_chirality(name, g, five):
    left = scale(HALF, add(ID, scale(-1, five)))
    right = scale(HALF, add(ID, five))
    check_projectors("chiral", left, right)
    if name == "weyl":
        check("Weyl L", left, blocks(Z2, Z2, Z2, I2))
        check("Weyl R", right, blocks(I2, Z2, Z2, Z2))
    beta = g[0]
    for p, q in ((left, right), (right, left)):
        check("chiral adjoint", adjoint(p), p)
        check("bar flips chirality", multiply(p, beta), multiply(beta, q))
        check("same-chirality scalar", chain(p, beta, p), NULL)
        check("mixed scalar rank", row_rank(chain(p, beta, q)), 2)
    check("mass decomposition", add(chain(left, beta, right), chain(right, beta, left)), beta)
    for mu in AXES:
        current = multiply(beta, g[mu])
        check(f"LR current {mu}", chain(left, current, right), NULL)
        check(f"RL current {mu}", chain(right, current, left), NULL)
        check(f"current decomposition {mu}",
              add(chain(left, current, left), chain(right, current, right)), current)


def check_boost(beta, boost):
    check("boost metric", chain(adjoint(boost), beta, boost), beta)
    check("boost non-unitary", multiply(adjoint(boost), boost) == ID, False)


def check_lorentz(g, five):
    s = {(a, b): scale((0, Fraction(1, 4)), comm(g[a], g[b]))
         for a, b in product(AXES, repeat=2)}
    for a, b in PAIRS:
        gen = s[a, b]
        check(f"spin adjoint {a}{b}", chain(g[0], adjoint(gen), g[0]), gen)
        check(f"spin chirality {a}{b}", comm(gen, five), NULL)
        check(f"spin Hermiticity {a}{b}", adjoint(gen), scale(-1 if a == 0 else 1, gen))
        if a == 0:
            check(f"boost square {b}", multiply(gen, gen), scale(Fraction(-1, 4), ID))
            alpha = multiply(g[0], g[b])
            for sign in (-1, 1):
                # cosh(t/2)=5/4, sinh(t/2)=+/-3/4.
                check_boost(g[0], add(scale(Fraction(5, 4), ID),
                                      scale(Fraction(sign * 3, 4), alpha)))
        for c in AXES:
            check(f"spin action {a}{b}{c}", comm(gen, g[c]),
                  scale(IM, add(scale(metric(b, c), g[a]), scale(-metric(a, c), g[b]))))
        for c, d in PAIRS:
            rhs = add(scale(metric(b, c), s[a, d]), scale(-metric(a, c), s[b, d]),
                      scale(-metric(b, d), s[a, c]), scale(metric(a, d), s[b, c]))
            check(f"Lorentz {a}{b},{c}{d}", comm(gen, s[c, d]), scale(IM, rhs))


def determinant(a):
    if not a:
        return ONE
    terms = []
    for j, z in enumerate(a[0]):
        if z != ZERO:
            minor = tuple(row[:j] + row[j + 1:] for row in a[1:])
            terms.append(times(times(z, ((-1) ** j, 0)), determinant(minor)))
    return total(terms)


def check_dimensions(pauli):
    # For invertible anticommuting A,B the nonzero determinant of AB
    # cancels, leaving 1 = det(-I_N) = (-1)^N.
    for n in (1, 3, 5):
        check(f"odd determinant {n}", determinant(scale(-1, identity(n))), (-1, 0))
    check("Pauli traceless", tuple(map(trace, pauli)), (ZERO,) * 3)
    check("Pauli span", rank((I2, *pauli)), 4)
    for j, a in enumerate(pauli):
        for k, b in enumerate(pauli):
            check(f"Pauli coefficient {j}{k}", anti(a, b), scale(2 * int(j == k), I2))
    # Any prospective 2x2 quartet has traceless members by conjugation.
    # Their trace pairing is forced to be 2 eta, of rank four in dimension three.
    forced = matrix([(2 * metric(j, k), 0) for k in AXES] for j in AXES)
    check("required trace rank", row_rank(forced), 4)


def momenta():
    # Include zero, lightlike, spacelike, negative time and large rational cases.
    yield from ((tuple(map(Fraction, p)), None) for p in (
        (0, 0, 0, 0), (1, 1, 0, 0), (0, 1, 2, 3), (-7, 2, 3, 4),
        (Fraction(2**90 + 3, 19), Fraction(1, 2**72), -5, 6)))
    for n in range(1, 44):
        yield tuple(Fraction((n * (n + j * 7) + j * j) % 67 - 33,
                             2 + (n * (j + 2) + j) % 13) for j in AXES), None

    for e, x, y, z, m in ((1, 0, 0, 0, 1), (5, 1, 2, 2, 4), (13, -3, 4, 0, 12)):
        yield tuple(map(Fraction, (e, x, y, z))), Fraction(m)
    for n in range(1, 30):
        xyz = n % 7 - 3, n % 5 - 2, n % 9 - 4
        q, den = 7 + n % 4, 2 + n % 11
        r2 = sum(x * x for x in xyz)
        p = (q * q + r2, *(2 * q * x for x in xyz))
        yield tuple(Fraction(x, den) for x in p), Fraction(q * q - r2, den)


def fraction_pair(q):
    return q.numerator, q.denominator


def jsonl(records):
    return b"".join((json.dumps(r, sort_keys=True, separators=(",", ":")) + "\n").encode()
                    for r in records)


def certificates(reps, traces, samples):
    data = {
        "data/frames.jsonl": jsonl(dict(basis=name, gamma=g) for name, g in reps.items()),
        "data/traces.jsonl": jsonl(traces),
        "data/momenta.jsonl": jsonl(dict(p=list(map(fraction_pair, p)),
                                         p2=fraction_pair(dot(p, p)),
                                         mass=None if m is None else fraction_pair(m))
                                    for p, m in samples),
    }
    data["SHA256SUMS"] = "".join(f"{hashlib.sha256(data[path]).hexdigest()}  {path}\n"
                                for path in sorted(data)).encode()
    return data


def verify_bytes(directory, data):
    for name, expected in data.items():
        check(f"canonical bytes {name}", (directory / name).read_bytes() == expected, True)
    check("dataset files", sorted(p.name for p in (directory / "data").glob("*.jsonl")),
          sorted(Path(name).name for name in data if name.endswith(".jsonl")))


def write_data(directory, data):
    (directory / "data").mkdir(exist_ok=True)
    for name, payload in data.items():
        (directory / name).write_bytes(payload)


def check_sums(beta, plus, minus, t, norm, mass):
    # Columns of T are rest spinors. U and V each have two columns.
    # With the square roots omitted, norm = d (E+m).
    for label, numerator, block, sign in (("u", plus, 0, 1), ("v", minus, 2, -1)):
        seeds = matrix(row[block:block + 2] for row in t)
        spinors = multiply(numerator, seeds)
        bars = multiply(adjoint(spinors), beta)
        check(f"{label} spin sum", multiply(spinors, bars), scale(norm, numerator))
        check(f"{label} normalization", multiply(bars, spinors), scale(sign * 2 * mass * norm, I2))
        check(f"{label} kernel", multiply(minus if sign == 1 else plus, spinors),
              matrix([ZERO] * 2 for _ in AXES))


def check_shell(g, p, m, sp, t, d):
    check("positive mass and energy", m > 0 and p[0] > 0, True)
    check("mass shell", dot(p, p), m * m)
    a, b = add(sp, scale(m, ID)), add(sp, scale(-m, ID))
    pos = scale(HALF / m, a)
    neg = scale(-HALF / m, b)
    check_projectors("energy", pos, neg)
    check("positive equation", multiply(b, pos), NULL)
    check("negative equation", multiply(a, neg), NULL)
    check_sums(g[0], a, b, t, d * (p[0] + m), m)


def check_dispersion(g, p, sp):
    check("dispersion", multiply(sp, sp), scale(dot(p, p), ID))
    # The square cannot distinguish spatial sign errors.
    for j in AXES:
        check(f"slash component {j}", trace(multiply(g[j], sp)), (4 * p[j], 0))


def check_momenta(name, g, samples):
    t, d = intertwiner(name)
    for p, m in samples:
        sp = slash(g, p)
        check_dispersion(g, p, sp)
        if m is not None:
            check_shell(g, p, m, sp, t, d)
    for j in range(0, 48, 3):
        a, b, c = (p for p, _ in samples[j:j + 3])
        u, v, w = (slash(g, p) for p in (a, b, c))
        check("slash contraction", sandwich(g, u), scale(-2, u))
        check("double slash contraction", sandwich(g, multiply(u, v)), scale(4 * dot(a, b), ID))
        check("triple slash contraction", sandwich(g, chain(u, v, w)), scale(-2, chain(w, v, u)))


def reject(label, fn, *args):
    try:
        fn(*args)
    except Failure as error:
        if error.label != label:
            raise
        return
    raise RuntimeError(f"undetected mutation at {label}")


def mutations(reps, data):
    # Each mutant must fail at the indicated equality. Other errors propagate.
    g = reps["dirac"]
    five = scale(IM, chain(*g))
    h, d = intertwiner("weyl")
    p = tuple(map(Fraction, (5, 1, 2, 2)))
    sp = slash(g, p)
    mass = Fraction(4)
    pos = scale(Fraction(1, 8), add(sp, scale(mass, ID)))
    wrong_weyl = scale((0, -1), chain(*reps["weyl"]))
    faults = [
        ("Pauli span", check_dimensions, (X, Y, X)),
        ("Clifford 00", check_clifford, (scale(IM, g[0]), *g[1:])),
        ("Clifford 23", check_clifford, (*g[:3], g[2])),
        ("unitarity", check_similarity, h, 1, g, reps["weyl"]),
        ("similarity 1", check_similarity, h, d, g, (reps["weyl"][0], *g[1:])),
        ("trace5 (0, 1, 2, 3)", check_traces, g, scale(-1, five)),
        ("Clifford rank", check_basis, g, ID),
        ("scalar contraction", check_contractions, (g[0], NULL, *g[2:])),
        ("Weyl L", check_chirality, "weyl", reps["weyl"], wrong_weyl),
        ("spin chirality 01", check_lorentz, g, g[0]),
        ("bar flips chirality", check_chirality, "dirac", g, g[0]),
        ("LR current 3", check_chirality, "dirac", (*g[:3], ID), five),
        ("boost non-unitary", check_boost, g[0], ID),
        ("boost metric", check_boost, g[0], scale(2, ID)),
        ("dispersion", check_dispersion, g, p, add(sp, ID)),
        ("slash component 1", check_dispersion, g, p, adjoint(sp)),
        ("mass shell", check_shell, g, p, mass + 1, sp, ID, 1),
        ("energy first idempotent", check_projectors, "energy", scale(2, pos), NULL),
        ("energy first orthogonal", check_projectors, "energy", pos, pos),
        ("u spin sum", check_shell, g, p, mass, sp, ID, 2),
    ]
    for fault in faults:
        reject(*fault)
    with TemporaryDirectory() as tmp:
        directory = Path(tmp)
        write_data(directory, data)
        verify_bytes(directory, data)
        for name, original in data.items():
            file = directory / name
            file.write_bytes(original[:-1])
            reject(f"canonical bytes {name}", verify_bytes, directory, data)
            file.write_bytes(original)
    return len(faults) + len(data)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write-data", action="store_true", help="replace canonical JSONL and checksums")
    args = parser.parse_args()
    reps = frames()
    samples = tuple(momenta())
    check("distinct samples", len(set(samples)), 80)
    check("on-shell samples", sum(m is not None for _, m in samples), 32)
    check_dimensions(PAULI)
    table = None
    for name, g in reps.items():
        check_clifford(g)
        check_similarity(*intertwiner(name), reps["dirac"], g)
        if name == "majorana":
            for a in g:
                check("imaginary gamma", all(x == 0 for row in a for x, _ in row), True)
        five = scale(IM, chain(*g))
        traces = check_traces(g, five)
        if table is None:
            table = traces
        check("frame-independent traces", traces, table)
        check_basis(g, five)
        check_chirality(name, g, five)
        check_lorentz(g, five)
        check_contractions(g)
        check_momenta(name, g, samples)
        print(f"{name} PASS  Clifford=16  rank=16  Gram=256  traces=4+16+64+256  "
              "trace5=1+16+256  contractions=85  Lorentz=36  boosts=6  "
              "momenta=80  spin_sums=32x2")
    data = certificates(reps, table, samples)
    count = mutations(reps, data)
    if args.write_data:
        write_data(ROOT, data)
    verify_bytes(ROOT, data)
    print(f"Exact matrices PASS  dimensions=1,2,3,5 excluded  data=3  mutations={count}/{count}")


if __name__ == "__main__":
    main()
