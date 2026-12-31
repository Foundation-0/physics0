"""Expand the Glennie mixing slot with sparse Hermitian matrices."""

import argparse
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations_with_replacement, product
import json
import os
from pathlib import Path
import stat
import subprocess
import sys


VARIABLES = ("a", "b", "c", "d", "e", "f", *(f"h{i}" for i in range(8)))
TRIPLES = ("123", "145", "246", "347", "176", "257", "365")
BOUND = F(4, 27)
EDGES = ((0, 1), (1, 2), (2, 0))


class MathFailure(Exception):
    pass


class CertificateFailure(Exception):
    pass


def require(condition, claim):
    if not condition:
        raise MathFailure(claim)


class Polynomial(dict):
    """Keys are sorted tuples of variable indices."""

    @classmethod
    def variable(cls, index):
        return cls({(index,): 1})

    @staticmethod
    def lift(value):
        if isinstance(value, Polynomial):
            return value
        return Polynomial({(): value} if value else {})

    def __add__(self, other):
        result = self.copy()
        for key, value in self.lift(other).items():
            result[key] = result.get(key, 0) + value
            if not result[key]:
                del result[key]
        return Polynomial(result)

    __radd__ = __add__

    def __neg__(self):
        return Polynomial({key: -value for key, value in self.items()})

    def __sub__(self, other):
        return self + -self.lift(other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        result = defaultdict(int)
        for left, x in self.items():
            for right, y in self.lift(other).items():
                result[tuple(sorted(left + right))] += x * y
        return Polynomial({key: value for key, value in result.items() if value})

    __rmul__ = __mul__

    def __pow__(self, degree):
        result = self.lift(1)
        for _ in range(degree):
            result *= self
        return result


class Radical(tuple):
    """Coordinates in the basis 1, sqrt(2), sqrt(3), sqrt(6)."""

    def __bool__(self):
        return any(self)

    @staticmethod
    def lift(value):
        return value if isinstance(value, Radical) else Radical((value, 0, 0, 0))

    def __add__(self, other):
        return Radical(x + y for x, y in zip(self, self.lift(other)))

    __radd__ = __add__

    def __neg__(self):
        return Radical(-x for x in self)

    def __sub__(self, other):
        return self + -self.lift(other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        out = [0] * 4
        for i, x in enumerate(self):
            for j, y in enumerate(self.lift(other)):
                if x and y:
                    out[i ^ j] += x * y * (1, 2, 3, 6)[i & j]
        return Radical(out)

    __rmul__ = __mul__

    def __pow__(self, degree):
        out = self.lift(1)
        for _ in range(degree):
            out *= self
        return out


def fano_table():
    # A signed index is encoded as ±(index+1).
    table = [[0] * 8 for _ in range(8)]
    for i in range(8):
        table[0][i] = table[i][0] = i + 1
        if i:
            table[i][i] = -1
    for i, j, k in (tuple(map(int, triple)) for triple in TRIPLES):
        for left, right, result in ((i, j, k), (j, k, i), (k, i, j)):
            table[left][right] = result + 1
            table[right][left] = -(result + 1)
    require(all(all(row) for row in table), "complete Fano table")
    return table


def octonion_axioms(table):
    def multiply(x, y):
        sign = 1 if (x > 0) == (y > 0) else -1
        return sign * table[abs(x) - 1][abs(y) - 1]

    def conjugate(x):
        return x if abs(x) == 1 else -x

    def equal_sums(left, right):
        balance = [0] * 8
        for value in (*left, *(-v for v in right)):
            balance[abs(value) - 1] += 1 if value > 0 else -1
        return not any(balance)

    def dot(x, y):
        return (1 if x == y else -1) if abs(x) == abs(y) else 0

    basis = range(1, 9)
    pairs = tuple(combinations_with_replacement(basis, 2))
    for x, y in product(basis, repeat=2):
        require(multiply(1, x) == multiply(x, 1) == x, "octonion unit")
        require(conjugate(conjugate(x)) == x, "conjugation involution")
        require(conjugate(multiply(x, y)) == multiply(conjugate(y), conjugate(x)),
                "conjugation reverses products")
        require(equal_sums((multiply(x, conjugate(y)), multiply(y, conjugate(x))),
                           (1, 1) if x == y else ()), "conjugation gives squared norm")
    for (x, v), y in product(pairs, basis):
        require(equal_sums((multiply(multiply(x, v), y), multiply(multiply(v, x), y)),
                           (multiply(x, multiply(v, y)), multiply(v, multiply(x, y)))),
                "polarized left alternativity")
        require(equal_sums((multiply(multiply(y, x), v), multiply(multiply(y, v), x)),
                           (multiply(y, multiply(x, v)), multiply(y, multiply(v, x)))),
                "polarized right alternativity")
    for (x, v), (y, w) in product(pairs, repeat=2):
        require(dot(multiply(x, y), multiply(v, w)) + dot(multiply(x, w), multiply(v, y))
                == 2 * (x == v) * (y == w), "polarized norm multiplicativity")
    moufang = set()
    for (x, v), y, z in product(pairs, basis, basis):
        require(equal_sums((multiply(multiply(x, y), multiply(z, v)),
                            multiply(multiply(v, y), multiply(z, x))),
                           (multiply(multiply(x, multiply(y, z)), v),
                            multiply(multiply(v, multiply(y, z)), x))), "middle Moufang")
        moufang.add("middle")
        require(equal_sums((multiply(x, multiply(y, multiply(v, z))),
                            multiply(v, multiply(y, multiply(x, z)))),
                           (multiply(multiply(multiply(x, y), v), z),
                            multiply(multiply(multiply(v, y), x), z))), "left Moufang")
        moufang.add("left")
        require(equal_sums((multiply(multiply(multiply(z, x), y), v),
                            multiply(multiply(multiply(z, v), y), x)),
                           (multiply(z, multiply(x, multiply(y, v))),
                            multiply(z, multiply(v, multiply(y, x))))), "right Moufang")
        moufang.add("right")
    require(multiply(multiply(2, 3), 5) == 8 and multiply(2, multiply(3, 5)) == -8,
            "nonassociativity witness")
    return {"moufang_identities": len(moufang), "octonion_basis": len(table)}


def hermitian(entries):
    result = {}
    for i, j, k, value in entries:
        if value:
            result[i, j, k] = value
            result[j, i, k] = -value if k else value
    return result


def combine(*terms):
    result = defaultdict(int)
    for coefficient, matrix in terms:
        for key, value in matrix.items():
            result[key] += value * coefficient
    return {key: value for key, value in result.items() if value}


def jordan(left, right, table, weight=F(1, 2)):
    result = defaultdict(int)
    for (i, j, p), x in left.items():
        for (k, l, q), y in right.items():
            if j == k or l == i:
                value = x * y * weight
                if j == k:
                    unit = table[p][q]
                    result[i, l, abs(unit) - 1] += value if unit > 0 else -value
                if l == i:
                    unit = table[q][p]
                    result[k, j, abs(unit) - 1] += value if unit > 0 else -value
    return {key: value for key, value in result.items() if value}


def albert_axioms(table):
    keys = [(i, i, 0) for i in range(3)] + [(i, j, k) for i, j in EDGES for k in range(8)]
    basis = [{key: 1} if key[0] == key[1] else hermitian([(*key, 1)]) for key in keys]
    unit = {key: 1 for key in keys[:3]}
    size = len(basis)
    ids = range(size)
    structure = {}
    for i, j in product(ids, repeat=2):
        value = jordan(basis[i], basis[j], table, 1)
        coordinates = {k: value[key] for k, key in enumerate(keys) if key in value}
        require(value == combine(*((entry, basis[k]) for k, entry in coordinates.items())),
                "Jordan closure")
        require(trace(value) == (2 if i < 3 else 4) * (i == j), "positive trace form")
        structure[i, j] = coordinates
    for i in ids:
        require(jordan(unit, basis[i], table) == basis[i], "Jordan unit")
        for j in ids:
            require(structure[i, j] == structure[j, i], "Jordan commutativity")

    def compose(i, j):
        out = defaultdict(int)
        for column in ids:
            for middle, right in structure[j, column].items():
                for row, left in structure[i, middle].items():
                    out[row, column] += left * right
        return {key: value for key, value in out.items() if value}

    operators = {(i, j): compose(i, j) for i, j in product(ids, repeat=2)}
    commutators = {(i, j): combine((1, operators[i, j]), (-1, operators[j, i]))
                   for i, j in product(ids, repeat=2)}
    # All terms have the same factor of eight from the doubled product.
    polarizations = 0
    for i, j, k in combinations_with_replacement(ids, 3):
        polarizations += 1
        residue = combine(*((coefficient, commutators[u, r])
                            for p, q, r in ((i, j, k), (j, k, i), (k, i, j))
                            for u, coefficient in structure[p, q].items()))
        require(not residue, "fully polarized Jordan identity")

    x = combine((2, basis[0]), (3, basis[5]), (-1, basis[19]))
    y = combine((1, basis[2]), (-2, basis[10]), (4, basis[24]))
    for left, right in ((x, y), (y, x)):
        square = jordan(left, left, table)
        result = jordan(jordan(square, right, table), left, table)
        require(bool(result) and result == jordan(square, jordan(right, left, table), table),
                "concrete Jordan identity")
    return polarizations, size


def slot_matrices(point, table):
    a, b, c, d, e, f, *h = point
    A = hermitian(((0, 1, 1, a), (1, 2, 0, b)))
    B = hermitian(((0, 1, 2, c), (2, 0, 0, d)))
    C = hermitian(((2, 0, 2, e), (0, 1, 0, f), *((1, 2, i, v) for i, v in enumerate(h))))

    def J(x, y):
        return jordan(x, y, table)

    def U(x, y):
        return combine((2, J(x, J(x, y))), (-1, J(J(x, x), y)))

    def triple(x, y, z):
        return combine((2, J(J(x, y), z)), (2, J(J(z, y), x)), (-2, J(J(x, z), y)))

    ab = J(A, B)
    w = U(C, ab)
    ba = U(B, U(A, w))
    ab_order = U(A, U(B, w))
    # Q = Tr(R) = f Re(G8_12) - e [e2]G8_13 = Tr(C ∘ G8)/6 on this slot.
    # G8 itself has zero diagonal. R and G8 are different matrices.
    R = J(C, combine((1, ba), (-1, ab_order)))
    G8 = combine((2, triple(U(A, U(B, C)), C, ab)), (-2, ab_order),
                 (-2, triple(U(B, U(A, C)), C, ab)), (2, ba))
    return G8, R


def trace(matrix):
    return sum(matrix.get((i, i, 0), 0) for i in range(3))


def factors(point):
    a, b, c, d, e, f, *h = point
    transverse = sum(value ** 2 for value in h[4:])
    return 2 * a ** 2 * b * c * d * (d * e + c * f) * transverse


def coefficients(poly):
    return [[list(key), str(value)] for key, value in sorted(Polynomial.lift(poly).items())]


def matrix_coefficients(matrix):
    return [[list(key), coefficients(value)] for key, value in sorted(matrix.items())]


def glennie_entries(point, table):
    """Closed form for the three upper entries, independently of the Jordan recursion."""
    a, b, c, d, e, f, *h = point
    p, v = h[:4], [0] * 4 + h[4:]
    pv = [0] * 8
    for i, left in enumerate(p):
        for j in range(4, 8):
            unit = table[i][j]
            pv[abs(unit) - 1] += left * v[j] * (1 if unit > 0 else -1)

    def left_unit(i, vector):
        result = [0] * 8
        for j, value in enumerate(vector):
            unit = table[i][j]
            result[abs(unit) - 1] = value if unit > 0 else -value
        return result

    z = sum(x*x for x in v)
    mix = d*e + c*f
    u = [2*a*c*d * (a*b*c * (x + (z if k == 0 else 0)) + (b*b*mix - a*a*d*e)*y)
         for k, (x, y) in enumerate(zip(pv, left_unit(1, v)))]
    reflected = [x - 2*h[2]*y for x, y in zip(pv, left_unit(2, v))]
    w = [2*a*c * (a*b*d*d * (x - (z if k == 2 else 0)) + (a*a*d*d*f - b*b*c*mix)*y)
         for k, (x, y) in enumerate(zip(left_unit(2, reflected), left_unit(3, v)))]
    t = [4*a*a*b*c*d*mix*x for x in v]
    return hermitian((i, j, k, value) for i, j, entry in ((0, 1, u), (0, 2, w), (1, 2, t))
                     for k, value in enumerate(entry))


def verify_polynomial(table):
    point = tuple(map(Polynomial.variable, range(len(VARIABLES))))
    glennie, operator = slot_matrices(point, table)
    q = trace(operator)
    a, b, c, d, e, f, *h = point
    require(q == factors(point), "entire trace polynomial")
    expected_support = {key for slot in range(10, 14) for key in
                        ((0, 0, 1, 2, 3, 3, 4, slot, slot),
                         (0, 0, 1, 2, 2, 3, 5, slot, slot))}
    require(set(q) == expected_support and set(q.values()) == {2}, "eight trace monomials")
    require(not any(set(key) & {6, 7, 8, 9} for key in q), "quaternionic annihilation")
    require(glennie == glennie_entries(point, table), "full Glennie closed form")
    require(not any(i == j for i, j, _ in glennie), "Glennie diagonal vanishes")
    require(q == f * glennie[0, 1, 0] - e * glennie[0, 2, 2], "Glennie entry projection")
    C = hermitian(((2, 0, 2, e), (0, 1, 0, f), *((1, 2, k, v) for k, v in enumerate(h))))
    require(trace(jordan(C, glennie, table)) == 6 * q, "Glennie pairing projection")
    require(all((i, i, 0) in operator for i in range(3))
            and all((i, j, k) in operator for i, j in EDGES for k in range(8)), "operator support")
    require(all(len(key) == 8 for value in glennie.values() for key in value), "G8 degree")
    require(all(len(key) == 9 for value in operator.values() for key in value), "R degree")
    return {"Q": coefficients(q), "G8": matrix_coefficients(glennie),
            "R": matrix_coefficients(operator), "trace_G8": coefficients(trace(glennie))}


def verify_sos():
    a, b, c, d, e, f, *h = point = tuple(map(Polynomial.variable, range(14)))
    s = c ** 2 + d ** 2
    t = e ** 2 + f ** 2
    n = sum(v ** 2 for v in h)
    z = sum(v ** 2 for v in h[4:])
    x = b ** 2
    l = (d * e + c * f) ** 2
    u = 4 * c ** 2 * d ** 2
    require(s ** 2 - u == (c ** 2 - d ** 2) ** 2, "balance square")
    require(s * t - l == (c * e - d * f) ** 2, "Lagrange square")
    require(n - z == sum(v ** 2 for v in h[:4]), "quaternionic norm deficit")

    def gap(v):
        return (v - F(1, 3)) ** 2 * (F(4, 3) - v)

    for v in (x, t):
        require(not (BOUND - v * (1 - v) ** 2 - gap(v)), "cubic square")

    # Slice representatives: a^2=1-x, s=1, n=1-t. Keep all deficits
    # as polynomials before quotienting by the three slice equations.
    slice_a = 1 - a ** 2 - x
    slice_c = 1 - s
    slice_e = 1 - t - n
    # Exact decompositions: every deficit factor is a sum of squares with
    # positive coefficients plus a slice equation times a polynomial, so
    # nonnegativity on the slice reduces to these verified identities.
    require(gap(x) == (x - F(1, 3)) ** 2 * (F(1, 3) + a ** 2) + (x - F(1, 3)) ** 2 * slice_a,
            "cubic deficit decomposition in x")
    require(gap(t) == (t - F(1, 3)) ** 2 * (F(1, 3) + n) + (t - F(1, 3)) ** 2 * slice_e,
            "cubic deficit decomposition in t")
    require(1 - u == (c ** 2 - d ** 2) ** 2 + slice_c * (1 + s),
            "balance deficit decomposition")
    require(t - l == (c * e - d * f) ** 2 + slice_c * t,
            "alignment deficit decomposition")
    require(1 - t + z == n + z + slice_e, "transverse factor decomposition")
    require(x * (1 - x) ** 2 == (b * a ** 2) ** 2 + slice_a * x * (1 - x + a ** 2),
            "cubic factor decomposition in x")
    require(t * (1 - t) ** 2 == (e * n) ** 2 + (f * n) ** 2 + slice_e * t * (1 - t + n),
            "cubic factor decomposition in t")
    p = x * (1 - x) ** 2
    r = t * (1 - t) ** 2
    squares = (BOUND * gap(x),
               p * gap(t),
               p * r * (c ** 2 - d ** 2) ** 2,
               p * u * (1 - t) ** 2 * (c * e - d * f) ** 2,
               p * u * l * (1 - t + z) * sum(v ** 2 for v in h[:4]))
    a4b2 = a ** 4 * x
    corrections = ((1 - a ** 2 - x) * x * (1 - x + a ** 2) * u * l * z ** 2,
                   p * (1 - s) * (r * (1 + s) + u * (1 - t) ** 2 * t),
                   p * u * l * (1 - t - n) * (1 - t + z))
    require(not (BOUND ** 2 - factors(point) ** 2 - sum(squares) - sum(corrections)),
            "full squared bound certificate")
    require(factors(point) ** 2 == a4b2 * u * l * z ** 2, "squared trace factors")
    return {"bound": str(BOUND), "gap_centers": [str(F(1, 3))] * 2,
            "square_groups": len(squares), "slice_corrections": len(corrections)}


def witness_points():
    sqrt2 = Radical((0, F(1), 0, 0))
    sqrt3 = Radical((0, 0, F(1), 0))
    sqrt6 = sqrt2 * sqrt3
    a = sqrt6 * F(1, 3)
    b = sqrt3 * F(1, 3)
    for sign in (1, -1):
        for label, direction in (
            ("axis", (1, 0, 0, 0)),
            ("second_axis", (0, -1, 0, 0)),
            ("four_components", (F(1, 2), F(-1, 2), F(1, 2), F(1, 2))),
        ):
            h = (0, 0, 0, 0, *(a * v for v in direction))
            point = (a, b * sign, sqrt2 * F(1, 2), sqrt2 * F(1, 2),
                     sqrt6 * F(1, 6), sqrt6 * F(1, 6), *h)
            yield "saturation", f"{sign:+d}_{label}", point, sign * BOUND
    yield ("rational", "interior_axis", (*map(F, ("3/5", "4/5", "4/5", "3/5", "12/25", "16/25")),
                                         0, 0, 0, 0, F(3, 5), 0, 0, 0), None)
    yield ("rational", "interior_mixed", (*map(F, ("5/13", "-12/13", "8/17", "15/17", "3/13", "4/13")),
                                          F(36, 65), 0, 0, 0, 0, F(48, 65), 0, 0), None)
    yield ("rational", "quaternionic", (*map(F, ("3/5", "4/5", "5/13", "12/13", "12/25", "16/25")),
                                        0, F(3, 5), 0, 0, 0, 0, 0, 0), F(0))


def verify_witnesses(table):
    rows = {}
    counts = {"saturation_witnesses": 0, "rational_slice_witnesses": 0}
    kinds = {"saturation": "saturation_witnesses", "rational": "rational_slice_witnesses"}
    for kind, name, point, target in witness_points():
        counts[kinds[kind]] += 1
        a, b, c, d, e, f, *h = point
        lift = Radical.lift if isinstance(a, Radical) else F
        require(all(v == lift(1) for v in (a * a + b * b, c * c + d * d,
                                           e * e + f * f + sum(v * v for v in h))),
                "witness on unit slice")
        glennie, operator = slot_matrices(point, table)
        q = lift(trace(operator))
        require(q == lift(factors(point)), "direct witness agrees")
        if target is not None:
            require(q == lift(target), "signed witness target")
        if isinstance(a, Radical):
            require((b * b, a * a, c * c, d * d, e * e, f * f, c * e - d * f,
                     sum(v * v for v in h[4:]))
                    == tuple(map(lift, (F(1, 3), F(2, 3), F(1, 2), F(1, 2),
                                        F(1, 6), F(1, 6), 0, F(2, 3))))
                    and not any(h[:4]), "equality conditions")
        else:
            require((target == 0 and not glennie and not q and bool(operator))
                    or (target is None and 0 < abs(q) < BOUND), "interior or quaternionic witness")
        rows[name] = {"point": [list(map(str, lift(v))) if isinstance(a, Radical) else str(v)
                                for v in point],
                      "Q": str(q[0] if isinstance(q, Radical) else q)}
    return rows, counts


def mathematics():
    table = fano_table()
    octonion_counts = octonion_axioms(table)
    polarizations, albert_basis = albert_axioms(table)
    polynomials = verify_polynomial(table)
    sos = verify_sos()
    witnesses, witness_counts = verify_witnesses(table)
    certificate = {"version": 1, "variables": list(VARIABLES), "fano": table,
                   "algebra": {"albert_basis": albert_basis,
                               "octonion_basis": octonion_counts["octonion_basis"],
                               "jordan_polarizations": polarizations,
                               "moufang_identities": octonion_counts["moufang_identities"]},
                   "polynomials": polynomials, "sos": sos, "witnesses": witnesses}
    counts = {"variables": len(VARIABLES), "q_monomials": len(polynomials["Q"]),
              "g8_terms": sum(len(terms) for _, terms in polynomials["G8"]),
              "r_terms": sum(len(terms) for _, terms in polynomials["R"]),
              "g8_trace_terms": len(polynomials["trace_G8"]),
              "albert_basis": albert_basis,
              "octonion_basis": octonion_counts["octonion_basis"],
              "jordan_polarizations": polarizations,
              "moufang_identities": octonion_counts["moufang_identities"],
              "bound": sos["bound"], "square_groups": sos["square_groups"],
              "slice_corrections": sos["slice_corrections"], **witness_counts}
    return certificate, counts


def compare_certificate(root, computed):
    expected = (json.dumps(computed, sort_keys=True, separators=(",", ":")) + "\n").encode("ascii")
    with (root.joinpath("CERTIFICATES.json")).open("rb") as stream:
        if stream.read() != expected:
            raise CertificateFailure("certificate bytes differ from live mathematics")


def validated_root(argument, skip_hashes, guard_skip):
    raw = os.path.join(os.getcwd(), os.fspath(argument))
    if guard_skip:
        # The invoking bundle checker already guarded this root.
        return Path(raw).resolve(strict=True)
    current = os.sep
    for component in raw.split(os.sep):
        if component:
            current = os.path.join(current, component)
        if not stat.S_ISDIR(os.lstat(current).st_mode):
            raise OSError("root contains a symlink or non-directory")
    # The guard runs next to this script; the audited root is passed as data.
    gate = Path(__file__).resolve().parent.joinpath("verify_bundle.py")
    if not stat.S_ISREG(os.lstat(gate).st_mode):
        raise OSError("guard must be a regular file")
    command = [sys.executable, "-I", "-B", str(gate), "--guard-only", "--root", raw]
    if skip_hashes:
        command.append("--unsealed")
    result = subprocess.run(command, capture_output=True, check=False, timeout=15)
    if result.returncode or result.stderr:
        raise OSError(result.stderr.decode("utf-8", errors="replace").strip())
    return Path(raw).resolve(strict=True)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--root", default=Path(__file__).parent)
    group = cli.add_mutually_exclusive_group()
    group.add_argument("--pure-math", action="store_true")
    group.add_argument("--unsealed", action="store_true")
    cli.add_argument("--guard-skip", action="store_true", help=argparse.SUPPRESS)
    args = cli.parse_args()
    try:
        root = validated_root(args.root, args.pure_math or args.unsealed, args.guard_skip)
    except (OSError, RuntimeError, subprocess.TimeoutExpired) as error:
        print(f"GUARD REJECT {error}", file=sys.stderr)
        return 4
    stage = "math"
    try:
        certificate, counts = mathematics()
        if not args.pure_math:
            stage = "certificate"
            compare_certificate(root, certificate)
    except MathFailure as error:
        print(f"MATH REJECT {error}", file=sys.stderr)
        return 2
    except CertificateFailure as error:
        print(f"CERTIFICATE REJECT {error}", file=sys.stderr)
        return 3
    except Exception as error:
        print(f"CRASH {stage} {type(error).__name__}", file=sys.stderr)
        return 5
    print("PASS sparse Hermitian matrices")
    print(json.dumps(counts, sort_keys=True))
    return 0


if __name__ == "__main__":
    sys.exit(main())
