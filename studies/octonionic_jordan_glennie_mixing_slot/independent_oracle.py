"""Verify the mixing slot in cyclic Albert coordinates using the adjugate."""

import argparse
from fractions import Fraction
from itertools import combinations_with_replacement, product
import json
import os
from pathlib import Path
import stat
import subprocess
import sys


LIMIT = Fraction(4, 27)
CYCLES = ("123", "145", "246", "347", "176", "257", "365")


class FalseIdentity(Exception):
    pass


class FalseCertificate(Exception):
    pass


def check(predicate, name):
    if not predicate:
        raise FalseIdentity(name)


def power_table(base, count):
    table = [1]
    for _ in range(count):
        table.append(table[-1] * base)
    return tuple(table)


def int_power(base, exponent):
    if exponent < 0:
        raise FalseIdentity("negative integer exponent")
    result = 1
    for _ in range(exponent):
        result = result * base
    return result


POW32 = power_table(32, 40)


def doubling(i, j, width):
    """(p,q)(r,s) = (pr - conjugate(s)q, sp + q conjugate(r))."""
    if width == 1:
        return 1, 0
    half = width // 2
    low_i, low_j = i % half, j % half
    if i < half and j < half:
        return doubling(low_i, low_j, half)
    if i < half:
        sign, index = doubling(low_j, low_i, half)
        return sign, index + half
    if j < half:
        sign, index = doubling(low_i, low_j, half)
        return sign * (-1 if low_j else 1), index + half
    sign, index = doubling(low_j, low_i, half)
    return sign * (1 if low_j else -1), index


def multiplication_table():
    table = tuple(tuple(doubling(i, j, 8) for j in range(8)) for i in range(8))
    positive = {(0, i, i) for i in range(8)} | {(i, 0, i) for i in range(8)}
    negative = {(i, i, 0) for i in range(1, 8)}
    for cycle in CYCLES:
        u, v, w = map(int, cycle)
        positive.update(((u, v, w), (v, w, u), (w, u, v)))
        negative.update(((v, u, w), (w, v, u), (u, w, v)))
    check(all((i, j, k) in (positive if sign == 1 else negative)
              for i, row in enumerate(table) for j, (sign, k) in enumerate(row)),
          "doubling agrees with the oriented cycles")
    return table


class Series:
    """Pack exponents in base 32. All products here have degree at most 18."""

    def __init__(self, terms):
        self.terms = terms

    @staticmethod
    def scalar(number):
        return Series({0: number} if number else {})

    def __bool__(self):
        return bool(self.terms)

    def __eq__(self, other):
        return self.terms == self.promote(other).terms

    @classmethod
    def promote(cls, other):
        return other if isinstance(other, cls) else cls.scalar(other)

    def __add__(self, other):
        terms = self.terms.copy()
        for degree, coefficient in self.promote(other).terms.items():
            value = terms.get(degree, 0) + coefficient
            if value:
                terms[degree] = value
            else:
                terms.pop(degree, None)
        return Series(terms)

    __radd__ = __add__

    def __neg__(self):
        return Series({degree: -coefficient for degree, coefficient in self.terms.items()})

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        if not isinstance(other, Series):
            return Series({degree: coefficient * other for degree, coefficient in self.terms.items()}
                          if other else {})
        terms = {}
        for i, x in self.terms.items():
            for j, y in other.terms.items():
                terms[i + j] = terms.get(i + j, 0) + x * y
        return Series({degree: coefficient for degree, coefficient in terms.items() if coefficient})

    __rmul__ = __mul__

    def __pow__(self, exponent):
        result = self.scalar(1)
        for _ in range(exponent):
            result = result * self
        return result

    def at(self, point):
        value = 0
        for degree, coefficient in self.terms.items():
            for variable in point:
                degree, power = divmod(degree, 32)
                if power:
                    coefficient = coefficient * int_power(variable, power)
            value += coefficient
        return value


class Field:
    """Represent a+b sqrt(2), with a and b each a pair in Q(sqrt(3))."""

    def __init__(self, real=0, root2=0, root3=0, root6=0):
        self.parts = (real, root2, root3, root6)

    @staticmethod
    def embed(value):
        return value if isinstance(value, Field) else Field(value)

    def __bool__(self):
        return any(self.parts)

    def __eq__(self, other):
        return self.parts == self.embed(other).parts

    def __add__(self, other):
        return Field(*(x + y for x, y in zip(self.parts, self.embed(other).parts)))

    __radd__ = __add__

    def __neg__(self):
        return Field(*(-x for x in self.parts))

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        a, b, c, d = self.parts
        if not isinstance(other, Field):
            return Field(a * other, b * other, c * other, d * other)
        w, x, y, z = other.parts
        return Field(a*w + 2*b*x + 3*c*y + 6*d*z,
                     a*x + b*w + 3*c*z + 3*d*y,
                     a*y + c*w + 2*b*z + 2*d*x,
                     a*z + d*w + b*y + c*x)

    __rmul__ = __mul__

    def __pow__(self, degree):
        result = Field(1)
        for _ in range(degree):
            result *= self
        return result


ZERO = (0,) * 8


def octonion(index, coefficient):
    return tuple(coefficient if m == index else 0 for m in range(8))


def inner(left, right):
    return sum(x * y for x, y in zip(left, right) if x and y)


class Albert:
    """Coordinates are three diagonal scalars and the entries (12,23,31)."""

    def __init__(self, table):
        self.table = table

    def multiply(self, left, right):
        terms = [0] * 8
        for i, x in enumerate(left):
            if x:
                for j, y in enumerate(right):
                    if y:
                        sign, k = self.table[i][j]
                        terms[k] += sign * (x * y)
        return tuple(terms)

    @staticmethod
    def add(left, right):
        u, x = left
        v, y = right
        return (tuple(a + b for a, b in zip(u, v)),
                tuple(tuple(a + b for a, b in zip(p, q)) for p, q in zip(x, y)))

    @staticmethod
    def scale(matrix, coefficient):
        d, x = matrix
        return (tuple(coefficient * value for value in d),
                tuple(tuple(coefficient * value for value in slot) for slot in x))

    @staticmethod
    def identity(coefficient):
        return (coefficient,) * 3, (ZERO,) * 3

    @staticmethod
    def pairing(left, right):
        d, x = left
        g, y = right
        return inner(d, g) + 2 * sum(inner(p, q) for p, q in zip(x, y))

    def twice_jordan(self, left, right):
        d, x = left
        g, y = right
        overlap = [inner(p, q) for p, q in zip(x, y)]
        diagonal, edges = [], []
        for i, j, k in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
            diagonal.append(2 * (d[i] * g[i] + overlap[i] + overlap[k]))
            xy = self.multiply(x[j], y[k])
            yx = self.multiply(y[j], x[k])
            edges.append(tuple((d[i] + d[j]) * q + (g[i] + g[j]) * p
                               + (xy[m] + yx[m]) * (1 if m == 0 else -1)
                               for m, (p, q) in enumerate(zip(x[i], y[i]))))
        return tuple(diagonal), tuple(edges)

    def cross(self, left, right):
        tr_left = sum(left[0])
        tr_right = sum(right[0])
        out = self.twice_jordan(left, right)
        out = self.add(out, self.scale(right, -tr_left))
        out = self.add(out, self.scale(left, -tr_right))
        return self.add(out, self.identity(tr_left * tr_right - self.pairing(left, right)))

    def twice_u(self, x, y):
        return self.add(self.scale(x, 2 * self.pairing(x, y)),
                        self.scale(self.cross(self.cross(x, x), y), -1))

    def twice_triple(self, x, y, z):
        # Polarize U in its outer argument. The adjugate cross term polarizes twice.
        first = self.add(self.scale(x, self.pairing(z, y)), self.scale(z, self.pairing(x, y)))
        return self.scale(self.add(first, self.scale(self.cross(self.cross(x, z), y), -1)), 2)

    def slot(self, values):
        a, b, c, d, e, f, *h = values
        zero = (0, 0, 0)
        A = zero, (octonion(1, a), octonion(0, b), ZERO)
        B = zero, (octonion(2, c), ZERO, octonion(0, d))
        C = zero, (octonion(0, f), tuple(h), octonion(2, e))
        pq = self.twice_jordan(A, B)             # 2 J(A,B)
        w = self.twice_u(C, pq)                 # 4 U_C J(A,B)
        ab = self.twice_u(A, self.twice_u(B, w))
        ba = self.twice_u(B, self.twice_u(A, w))
        difference = self.add(ba, self.scale(ab, -1))
        op32 = self.twice_jordan(C, difference)  # 32 R

        left = self.twice_triple(self.twice_u(A, self.twice_u(B, C)), C, pq)
        right = self.twice_triple(self.twice_u(B, self.twice_u(A, C)), C, pq)
        g8_times8 = self.add(self.add(left, self.scale(right, -1)), difference)
        return g8_times8, op32


def variables(count=14):
    return tuple(Series({POW32[i]: 1}) for i in range(count))


def algebra_checks(algebra):
    generic = variables(24)
    x, y, z = generic[:8], generic[8:16], generic[16:]
    mul = algebra.multiply

    def bar(v):
        return v[0], *(-u for u in v[1:])

    identity = octonion(0, 1)
    check(mul(x, identity) == mul(identity, x) == x and bar(bar(x)) == x, "octonion unit and involution")
    check(bar(mul(x, y)) == mul(bar(y), bar(x)) and mul(x, bar(x)) == octonion(0, inner(x, x)),
          "octonion conjugation and norm")
    xy = mul(x, y)
    check(inner(xy, xy) == inner(x, x) * inner(y, y), "octonion norm composition")
    check(mul(mul(x, x), y) == mul(x, xy) and mul(mul(y, x), x) == mul(y, mul(x, x)),
          "octonion alternativity")
    moufang = (
        (mul(xy, mul(z, x)), mul(mul(x, mul(y, z)), x), "middle Moufang identity"),
        (mul(x, mul(y, mul(x, z))), mul(mul(xy, x), z), "left Moufang identity"),
        (mul(mul(mul(z, x), y), x), mul(z, mul(x, mul(y, x))), "right Moufang identity"),
    )
    for left, right, label in moufang:
        check(left == right, label)
    i, j, ell = (octonion(k, 1) for k in (1, 2, 4))
    check(mul(mul(i, j), ell) == octonion(7, 1) and mul(i, mul(j, ell)) == octonion(7, -1),
          "octonion nonassociativity")

    v = variables(27)
    X = v[:3], (v[3:11], v[11:19], v[19:27])
    adj2 = algebra.cross(X, X)
    cayley = algebra.twice_jordan(X, adj2)
    determinant4 = cayley[0][0]
    check(cayley == algebra.identity(determinant4), "generic cubic adjugate relation")
    # D(4 det) = 4 Tr(X# ∘ dX), with a factor of two for each edge coordinate.
    for i, partial in enumerate((*adj2[0], *(k for edge in adj2[1] for k in edge))):
        unit = POW32[i]
        gradient = Series({degree - unit: coefficient * (degree // unit % 32)
                           for degree, coefficient in determinant4.terms.items() if degree // unit % 32})
        check(gradient == (2 if i < 3 else 4) * partial, "generic determinant derivative")
    return len(moufang)


def jordan_polarization(algebra):
    """Fully polarised Jordan identity on the 27-coordinate basis, counted live."""
    basis = []
    for i in range(3):
        diagonal = [0, 0, 0]
        diagonal[i] = 1
        basis.append((tuple(diagonal), (ZERO, ZERO, ZERO)))
    for edge in range(3):
        for k in range(8):
            slots = [ZERO, ZERO, ZERO]
            unit = [0] * 8
            unit[k] = 1
            slots[edge] = tuple(unit)
            basis.append(((0, 0, 0), tuple(slots)))
    size = len(basis)
    ids = range(size)

    def coordinates(matrix):
        diagonal, edges = matrix
        out = {}
        for i, value in enumerate(diagonal):
            if value:
                out[i] = out.get(i, 0) + value
        for edge, slot in enumerate(edges):
            for k, value in enumerate(slot):
                if value:
                    key = 3 + edge * 8 + k
                    out[key] = out.get(key, 0) + value
        return {key: value for key, value in out.items() if value}

    structure = {}
    for i, j in product(ids, repeat=2):
        structure[i, j] = coordinates(algebra.twice_jordan(basis[i], basis[j]))

    def compose(i, j):
        out = {}
        for column in ids:
            for middle, right in structure[j, column].items():
                for row, left in structure[i, middle].items():
                    key = (row, column)
                    out[key] = out.get(key, 0) + left * right
        return {key: value for key, value in out.items() if value}

    operators = {(i, j): compose(i, j) for i, j in product(ids, repeat=2)}
    commutators = {}
    for i, j in product(ids, repeat=2):
        combined = dict(operators[i, j])
        for key, value in operators[j, i].items():
            combined[key] = combined.get(key, 0) - value
        commutators[i, j] = {key: value for key, value in combined.items() if value}

    polarizations = 0
    for i, j, k in combinations_with_replacement(ids, 3):
        polarizations += 1
        residue = {}
        for p, q, r in ((i, j, k), (j, k, i), (k, i, j)):
            for u, coefficient in structure[p, q].items():
                for key, value in commutators[u, r].items():
                    residue[key] = residue.get(key, 0) + coefficient * value
        check(not any(residue.values()), "fully polarized Jordan identity")
    return polarizations, size


def slot_formula(point):
    a, b, c, d, e, f, *h = point
    return 2 * (a*a) * b * c * d * (e*d + f*c) * inner(h[4:], h[4:])


def entry_map(matrix):
    diagonal, edges = matrix
    entries = {(i, i, 0): value for i, value in enumerate(diagonal) if value}
    for (i, j), oct in zip(((0, 1), (1, 2), (2, 0)), edges):
        for k, value in enumerate(oct):
            if value:
                entries[i, j, k] = value
                entries[j, i, k] = -value if k else value
    return entries


def encode(series, divisor=1):
    rows = []
    for packed, coefficient in Series.promote(series).terms.items():
        monomial = []
        for i in range(14):
            packed, exponent = divmod(packed, 32)
            monomial.extend([i] * exponent)
        check(packed == 0, "packed exponent range")
        rows.append([monomial, str(Fraction(coefficient, divisor))])
    return sorted(rows)


def matrix_terms(matrix, scale):
    return [[list(key), encode(value, scale)] for key, value in sorted(entry_map(matrix).items())]


def symbolic(algebra):
    point = variables()
    a, b, c, d, e, f, *h = point
    glennie, operator = algebra.slot(point)
    q32 = sum(operator[0])
    check(q32 == 32 * slot_formula(point), "full trace expansion")
    expected = [[sorted([0, 0, 1, 2, 3, j, k, m, m]), "2"]
                for j, k in ((3, 4), (2, 5)) for m in (10, 11, 12, 13)]
    check(encode(q32, 32) == sorted(expected), "trace support and coefficient")
    check(all(not ({6, 7, 8, 9} & set(key)) for key, _ in encode(q32, 32)),
          "quaternionic coordinates cancel")
    check(not any(glennie[0]), "Glennie diagonal vanishes")
    x, y, z = glennie[1]
    check(x[0] * f + z[2] * e == q32 * Fraction(1, 4), "Glennie entry projection")
    check(algebra.pairing(glennie, ((0, 0, 0), (octonion(0, f), tuple(h), octonion(2, e))))
          == q32 * Fraction(3, 2), "Glennie pairing projection")
    matrix_g8, matrix_r = matrix_terms(glennie, 8), matrix_terms(operator, 32)
    check(len(matrix_g8) == 28 and sum(len(terms) for _, terms in matrix_g8) == 144
          and all(len(key) == 8 for _, terms in matrix_g8 for key, _ in terms),
          "Glennie matrix support and degree")
    check(len(matrix_r) == 51 and sum(len(terms) for _, terms in matrix_r) == 920
          and all(len(key) == 9 for _, terms in matrix_r for key, _ in terms),
          "operator matrix support and degree")
    return {"G8": matrix_g8, "R": matrix_r, "Q": encode(q32, 32), "trace_G8": []}, (glennie, operator)


def sos():
    a, b, c, d, e, f, *h = point = variables()
    x, t = b*b, inner((e, f), (e, f))
    s = c*c + d*d
    whole, transverse = inner(h, h), inner(h[4:], h[4:])
    align, balance = (e*c - f*d)**2, (c*c - d*d)**2
    mixing, split = (e*d + f*c)**2, (2*c*d)**2
    check(s*s == split + balance, "split square")
    check(s*t == mixing + align, "alignment square")
    missing = inner(h[:4], h[:4])
    check(whole == transverse + missing, "orthogonal norm split")
    center = Fraction(1, 3)

    def cubic(v):
        return (v - center)**2 * (1 + center - v)

    p, r = x*(1-x)**2, t*(1-t)**2
    for u, poly in ((x, p), (t, r)):
        check(poly + cubic(u) == LIMIT, "cubic deficit")
    n = 1 - t
    # Exact decompositions: each deficit factor is a sum of squares with
    # positive coefficients plus a slice equation times a polynomial.
    check(cubic(x) == (x - center)**2 * (center + a*a) + (x - center)**2 * (1 - a*a - x),
          "cubic deficit decomposition in x")
    check(cubic(t) == (t - center)**2 * (center + n), "cubic deficit decomposition in t")
    check(1 - split == balance + (1 - s)*(1 + s), "balance deficit decomposition")
    check(t - mixing == align + (1 - s)*t, "alignment deficit decomposition")
    check(p == (b*a*a)**2 + (1 - a*a - x)*x*(1 - x + a*a), "cubic factor decomposition in x")
    check(r == (e*n)**2 + (f*n)**2, "cubic factor decomposition in t")
    squares = (cubic(x)*LIMIT,
               cubic(t)*p,
               balance*p*r,
               align*p*split*n*n,
               missing*p*split*mixing*(n + transverse))
    constraints = (
        (1 - a*a - x) * x * (1 - x + a*a) * split * mixing * transverse**2,
        (1 - s) * p * (r*(1 + s) + split*n*n*t),
        (n - whole) * p * split * mixing * (n + transverse),
    )
    check(sum(squares) + sum(constraints) + slot_formula(point)**2 == LIMIT**2,
          "expanded squared bound")
    return {"bound": str(LIMIT), "gap_centers": [str(center)] * 2,
            "square_groups": len(squares), "slice_corrections": len(constraints)}


def rational_points():
    for label, denominator_data, value in (
        ("interior_axis", ((3, 4, 5), (4, 3, 5), (12, 16, 25), (0, 3, 5)), Fraction(31104, 390625)),
        ("interior_mixed", ((5, -12, 13), (8, 15, 17), (3, 4, 13), (36, 48, 65)),
         Fraction(-510935040, 23714112617)),
        ("quaternionic", ((3, 4, 5), (5, 12, 13), (12, 16, 25), (0, 3, 5)), 0),
    ):
        u, v, w, hv = (tuple(Fraction(p, r) for p in (p0, p1)) for p0, p1, r in denominator_data)
        if label == "quaternionic":
            h = octonion(1, hv[1])
        elif label == "interior_axis":
            h = octonion(4, hv[1])
        else:
            h = (hv[0], 0, 0, 0, 0, hv[1], 0, 0)
        yield label, (*u, *v, *w, *h), value


def radical_points():
    one_third = Fraction(1, 3)
    a = Field(root6=one_third)
    c = Field(root2=Fraction(1, 2))
    e = Field(root6=Fraction(1, 6))
    directions = ((2, 0, 0, 0), (0, -2, 0, 0), (1, -1, 1, 1))
    for sign, (label, numerators) in product((1, -1), zip(("axis", "second_axis", "four_components"),
                                                         directions)):
        v = tuple(Fraction(n, 2) for n in numerators)
        check(inner(v, v) == 1, "unit transverse direction")
        p = (a, Field(root3=sign * one_third), c, c, e, e, 0, 0, 0, 0, *(a * x for x in v))
        yield f"{sign:+d}_{label}", p, sign * LIMIT


def numerical(algebra, matrices):
    rational = tuple(rational_points())
    radical = tuple(radical_points())
    cases = rational + radical
    rows = {}
    for label, point, target in cases:
        a, b, c, d, e, f, *h = point
        check(inner((a, b), (a, b)) == inner((c, d), (c, d)) == inner((e, f, *h), (e, f, *h)) == 1,
              "unit slice")
        glennie, operator = algebra.slot(point)
        check(sum(operator[0]) == 32 * target, "direct signed witness value")
        if isinstance(a, Field):
            check((a*a, b*b, c*c, d*d, e*e, f*f) ==
                  tuple(Fraction(n, 6) for n in (4, 2, 3, 3, 1, 1))
                  and c*e == d*f and not any(h[:4]) and inner(h[4:], h[4:]) == Fraction(2, 3),
                  "complete equality on witness")
            rendered = [list(map(str, Field.embed(v).parts)) for v in point]
        else:
            check((0 < abs(target) < LIMIT) if label.startswith("interior")
                  else target == 0 and not entry_map(glennie) and bool(entry_map(operator)),
                  "strict interior or quaternionic witness")
            rendered = list(map(str, point))
        rows[label] = {"Q": str(target), "point": rendered}

    # A rational 3-by-3-by-3 grid with all fourteen slots active, off the slice.
    nodes = (Fraction(-2, 3), Fraction(1, 4), Fraction(3, 5))
    grid = (tuple(nodes[(x + i*y + (i*i + i//3)*z + i//5) % 3]
                  for i in range(14)) for x, y, z in product(range(3), repeat=3))
    grid_count = 0
    for point in grid:
        grid_count += 1
        actual = algebra.slot(point)
        check(sum(actual[1][0]) == 32 * slot_formula(point), "direct rational grid projection")
        for direct, symbolic_matrix in zip(actual, matrices):
            evaluated = {key: Series.promote(series).at(point)
                         for key, series in entry_map(symbolic_matrix).items()}
            check(entry_map(direct) == {key: value for key, value in evaluated.items() if value},
                  "direct rational grid matrix")
    return rows, {"saturation_witnesses": len(radical),
                  "rational_slice_witnesses": len(rational),
                  "oracle_grid_points": grid_count}


def computations():
    table = multiplication_table()
    algebra = Albert(table)
    moufang_count = algebra_checks(algebra)
    polarizations, albert_basis = jordan_polarization(algebra)
    polys, matrices = symbolic(algebra)
    witnesses, witness_counts = numerical(algebra, matrices)
    sos_result = sos()
    results = {
        "version": 1, "variables": list("abcdef") + [f"h{i}" for i in range(8)],
        "fano": [[sign*(k + 1) for sign, k in row] for row in table],
        "algebra": {"albert_basis": albert_basis, "octonion_basis": len(table),
                    "jordan_polarizations": polarizations,
                    "moufang_identities": moufang_count},
        "polynomials": polys, "sos": sos_result, "witnesses": witnesses,
    }
    counts = {"variables": len(results["variables"]), "q_monomials": len(polys["Q"]),
              "g8_terms": sum(len(terms) for _, terms in polys["G8"]),
              "r_terms": sum(len(terms) for _, terms in polys["R"]),
              "g8_trace_terms": len(polys["trace_G8"]),
              "albert_basis": albert_basis, "octonion_basis": len(table),
              "jordan_polarizations": polarizations, "moufang_identities": moufang_count,
              "bound": sos_result["bound"], "square_groups": sos_result["square_groups"],
              "slice_corrections": sos_result["slice_corrections"], **witness_counts}
    return results, counts


def validate_certificate(root, results):
    filename = root.joinpath("CERTIFICATES.json")
    canonical = json.dumps(results, separators=(",", ":"), sort_keys=True).encode("ascii") + b"\n"
    if filename.read_bytes() != canonical:
        raise FalseCertificate("certificate bytes differ from regenerated oracle data")


def guarded_directory(argument, skip_hashes, guard_skip):
    raw = os.path.join(os.getcwd(), os.fspath(argument))
    if guard_skip:
        # The invoking bundle checker already guarded this root.
        return Path(raw).resolve(strict=True)
    cursor = os.sep
    for part in raw.split(os.sep):
        if part:
            cursor = os.path.join(cursor, part)
        if not stat.S_ISDIR(os.lstat(cursor).st_mode):
            raise OSError("root contains a symlink or non-directory")
    # The guard runs next to this script; the audited root is passed as data.
    gate = Path(__file__).resolve().parent.joinpath("verify_bundle.py")
    if not stat.S_ISREG(os.lstat(gate).st_mode):
        raise OSError("guard must be a regular file")
    cmd = [sys.executable, "-I", "-B", str(gate), "--guard-only", "--root", raw]
    if skip_hashes:
        cmd.append("--unsealed")
    status = subprocess.run(cmd, capture_output=True, check=False, timeout=15)
    if status.returncode or status.stderr:
        raise OSError(status.stderr.decode("utf-8", errors="replace").strip())
    return Path(raw).resolve(strict=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", default=Path(__file__).parent)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--pure-math", action="store_true")
    group.add_argument("--unsealed", action="store_true")
    parser.add_argument("--guard-skip", action="store_true", help=argparse.SUPPRESS)
    args = parser.parse_args()
    try:
        root = guarded_directory(args.root, args.pure_math or args.unsealed, args.guard_skip)
    except (OSError, RuntimeError, subprocess.TimeoutExpired) as problem:
        print(f"GUARD REJECT {problem}", file=sys.stderr)
        return 4
    stage = "math"
    try:
        results, counts = computations()
        if not args.pure_math:
            stage = "certificate"
            validate_certificate(root, results)
    except FalseIdentity as problem:
        print(f"MATH REJECT {problem}", file=sys.stderr)
        return 2
    except FalseCertificate as problem:
        print(f"CERTIFICATE REJECT {problem}", file=sys.stderr)
        return 3
    except Exception as problem:
        print(f"CRASH {stage} {type(problem).__name__}", file=sys.stderr)
        return 5
    print("PASS cyclic Albert coordinates")
    print(json.dumps(counts, sort_keys=True))
    return 0


if __name__ == "__main__":
    sys.exit(main())
