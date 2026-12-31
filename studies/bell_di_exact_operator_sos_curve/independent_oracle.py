"""Replay the Bell certificate in faithful Laurent matrices and a rational metric."""

import argparse
from fractions import Fraction
from itertools import product
import json
from math import isqrt
import os
from pathlib import Path
import stat
import sys


class FalseIdentity(Exception):
    pass


class BadCertificate(Exception):
    pass


def demand(test, subject):
    if not test:
        raise FalseIdentity(subject)


def directory(argument):
    name = Path(argument)
    if not name.is_absolute():
        name = Path(os.getcwd()).joinpath(name)
    prefix = Path(name.anchor)
    for component in name.parts[1:]:
        if component == "..":
            prefix = prefix.parent
        else:
            prefix = prefix.joinpath(component)
        if not stat.S_ISDIR(os.lstat(prefix).st_mode):
            raise OSError("root components must be real directories")
    return prefix.resolve()


class Laurent:
    """A finite sum in two invertible indeterminates and the tilt v."""

    def __init__(self, coefficient=0, exponents=(0, 0, 0)):
        self.coefficients = {exponents: coefficient} if coefficient else {}

    def __eq__(self, other):
        return self.coefficients == other.coefficients

    def __add__(self, other):
        result = Laurent()
        result.coefficients.update(self.coefficients)
        for monomial, coefficient in other.coefficients.items():
            total = result.coefficients.get(monomial, 0) + coefficient
            if total:
                result.coefficients[monomial] = total
            else:
                result.coefficients.pop(monomial, None)
        return result

    def __neg__(self):
        result = Laurent()
        result.coefficients = {m: -c for m, c in self.coefficients.items()}
        return result

    def __mul__(self, other):
        result = Laurent()
        for (a, b, v), first in self.coefficients.items():
            for (c, d, w), second in other.coefficients.items():
                monomial = (a+c, b+d, v+w)
                result.coefficients[monomial] = result.coefficients.get(monomial, 0) + first*second
        result.coefficients = {m: c for m, c in result.coefficients.items() if c}
        return result


class Matrix:
    def __init__(self, rows, zero=0):
        self.rows = tuple(tuple(row) for row in rows)
        self.zero = zero

    def __eq__(self, other):
        return self.rows == other.rows

    def __add__(self, other):
        return Matrix(([a+b for a, b in zip(row, subrow)]
                       for row, subrow in zip(self.rows, other.rows)), self.zero)

    def __sub__(self, other):
        return self + other.scaled(-self.unit_entry())

    def unit_entry(self):
        return Laurent(1) if isinstance(self.zero, Laurent) else 1

    def scaled(self, scalar):
        return Matrix(([scalar*x for x in row] for row in self.rows), self.zero)

    def transposed(self):
        return Matrix(zip(*self.rows), self.zero)

    def __matmul__(self, other):
        columns = other.transposed().rows
        return Matrix(([sum((a*b for a, b in zip(row, col)), self.zero) for col in columns]
                       for row in self.rows), self.zero)

    def tensor(self, other):
        return Matrix(([a*b for a in row for b in subrow]
                       for row in self.rows for subrow in other.rows), self.zero)

    def entry(self):
        return self.rows[0][0]


def symbolic_matrices(eve):
    zero, one = Laurent(), Laurent(1)
    local = Matrix(((one, zero), (zero, one)), zero)
    flip = Matrix(((zero, one), (one, zero)), zero)
    alice = Matrix(((zero, Laurent(1, (-1, 0, 0))), (Laurent(1, (1, 0, 0)), zero)), zero)
    bob = Matrix(((zero, Laurent(1, (0, -1, 0))), (Laurent(1, (0, 1, 0)), zero)), zero)
    unit = local.tensor(local)
    return unit, dict(a=flip.tensor(local), b=alice.tensor(local),
                      c=local.tensor(flip), d=local.tensor(bob), g=unit.scaled(Laurent(eve)))


def symbolic_proof(unit, operators):
    a, b, c, d, g = (operators[letter] for letter in "abcdg")
    zero = unit.scaled(Laurent())
    for observable in (a, b, c, d, g):
        demand(observable @ observable == unit, "involutions")
    demand(a @ b != b @ a and c @ d != d @ c, "party order")
    for left, right in product((a, b), (c, d)):
        demand(left @ right == right @ left, "cross-party commutation")
    demand(all(g @ op == op @ g for op in (a, b, c, d)), "Eve commutation")
    v = Laurent(1, (0, 0, 1))
    u = unit.scaled(Laurent(1, (0, 0, 2)))
    demand(unit.scaled(v*v) == u, "parameter lift")
    half = Laurent(Fraction(1, 2))
    X = (a @ b + b @ a).scaled(half)
    Y = (c @ d + d @ c).scaled(half)
    Z = (a @ b - b @ a).scaled(half)
    Z_star = (b @ a - a @ b).scaled(half)
    W = (c @ d - d @ c).scaled(half)
    chsh = a @ (c+d) + b @ (c-d)
    tilted = chsh + (g @ a).scaled(Laurent(2)*v)
    square = tilted @ tilted
    remainder = (square - unit.scaled(Laurent(4)) - u.scaled(Laurent(4))).scaled(Laurent(Fraction(1, 4)))
    expected = ((g @ ((unit+X) @ c + (unit-X) @ d)).scaled(v)) - Z @ W
    demand(remainder == expected, "tilted remainder")
    commutator = X @ Y - Y @ X
    demand(commutator == zero, "commutation")
    positive = unit - X @ X
    demand(positive == Z_star @ Z, "positivity")
    demand(Z @ Y == Y @ Z, "factor commutation")
    first = (unit-u) @ X
    second = Y-u
    square_one = first @ first
    square_two = positive @ second @ second
    r_squared = remainder @ remainder
    gap = (unit+u) @ (unit+u) - r_squared
    demand(gap == square_one + square_two, "SOS identity")
    demand(gap == first @ first + second @ Z_star @ Z @ second, "Hermitian squares")
    return dict(R=remainder, R_squared=r_squared, gap=gap, square_one=square_one,
                square_two=square_two, commutator=commutator, positivity=positive)


def inverse(rational):
    return Fraction(rational.denominator, rational.numerator)


def exact_root(value):
    num, den = isqrt(value.numerator), isqrt(value.denominator)
    if (num*num, den*den) == (value.numerator, value.denominator):
        return Fraction(num, den)
    return None


def settings():
    for bias in (Fraction(1), Fraction(7, 17), Fraction(1, 5), Fraction(1, 29), Fraction(7, 13)):
        yield (1-bias)*inverse(1+bias), 2-bias*bias
    yield Fraction(1), Fraction(2)
    for numerator, denominator in ((1, 3), (1, 2), (3, 4)):
        t2 = Fraction(numerator*numerator, denominator*denominator)
        yield t2, 1+4*t2*inverse((1+t2)**2)


def saturation(t2, h2):
    # Bob's coordinates are rescaled by diag(1, t) when t is irrational.
    # The positive diagonal metric restores the usual inner product.
    t, h = exact_root(t2), exact_root(h2)
    demand(t is not None or h is not None, "quadratic field")
    norm = 1+t2
    x = (1-t2)*inverse(norm)
    i = Matrix(((1, 0), (0, 1)))
    z = Matrix(((1, 0), (0, -1)))
    flip = Matrix(((0, 1), (1, 0)))
    if t is None:
        weight, last = t2, 1
        off_diagonal = Matrix(((0, 2*t2*inverse(norm)), (2*inverse(norm), 0)))
    else:
        weight, last = 1, t
        off_diagonal = flip.scaled(2*t*inverse(norm))
    eye = i.tensor(i)
    metric = i.tensor(Matrix(((1, 0), (0, weight))))
    a, b = z.tensor(i), flip.tensor(i)
    hc = i.tensor(z+off_diagonal)
    hd = i.tensor(z-off_diagonal)
    g = eye
    # hc and hd stand for h*c and h*d. Their scale is accounted for in every check.
    for op, denominator_squared in ((a, 1), (b, 1), (hc, h2), (hd, h2), (g, 1)):
        demand(op @ op == eye.scaled(denominator_squared)
               and op.transposed() @ metric == metric @ op, "matrix involutions")
    for left, right in product((a, b, g), (hc, hd, g)):
        demand(left @ right == right @ left, "matrix commutation")
    vector = Matrix(((1,), (0,), (0,), (last,)))
    bra = vector.transposed() @ metric
    demand((bra @ vector).entry() == norm, "state norm")

    def moment(op):
        return (bra @ op @ vector).entry()*inverse(norm)

    demand(moment(z.tensor(z)) == 1 and moment(flip.tensor(off_diagonal)) == 4*t2*inverse(norm*norm),
           "correlations")
    scaled_chsh = a @ (hc+hd) + b @ (hc-hd)
    ag = g @ a
    demand(moment(scaled_chsh) == 2*h2 and moment(ag) == x, "curve expectations")
    guess = (1+x)*Fraction(1, 2)
    demand(moment((eye+ag).scaled(Fraction(1, 2))) == guess, "guessing probability")
    demand(16 == 8*h2+8*x*x, "tilted value")
    demand((scaled_chsh+ag.scaled(2*x)) @ vector == vector.scaled(4), "saturation")
    radicand = t2 if t is None else h2 if h is None else Fraction(1)
    chsh = ["0", "2"] if h is None else [str(2*h), "0"]
    return dict(t_squared=str(t2), h_squared=str(h2), radicand=str(radicand),
                bias=str(x), chsh=chsh, guess=str(guess))


def hardy_check():
    i = Matrix(((1, 0), (0, 1)))
    plus = Matrix(((1, 1), (1, 1))).scaled(Fraction(1, 2))
    basis = Matrix(((1, 0), (0, 0)))
    U, V = plus.tensor(i), basis.tensor(i)
    P, Q = i.tensor(plus), i.tensor(basis)
    identity = i.tensor(i)
    vector = Matrix(((0,), (1,), (1,), (-1,)))
    bra = vector.transposed()
    norm = (bra @ vector).entry()
    forbidden = (U @ (identity-Q), (identity-V) @ P, V @ Q)
    probes = (identity, U, V, P, Q, U @ P, U @ V)
    null = Matrix(((0,), (0,), (0,), (0,)))
    images = []
    for event in forbidden:
        demand(event == event.transposed() and event @ event == event, "Hardy projectors")
        hit = event @ vector
        demand((bra @ hit).entry() == 0 and hit == null, "Hardy annihilation")
        for probe in probes:
            demand((bra @ probe @ event @ vector).entry() == (bra @ event @ probe @ vector).entry() == 0,
                   "Hardy cross terms")
        images.append([str(row[0]) for row in hit.rows])
    probability = (bra @ U @ P @ vector).entry()*inverse(norm)
    demand(probability == Fraction(1, 12), "Hardy success")
    return dict(state=[row[0] for row in vector.rows], norm_squared=norm, images=images,
                probes=len(probes), success=str(probability))


def parsed_certificate(root):
    def reject(_):
        raise BadCertificate("JSON number")

    path = root.joinpath("CERTIFICATES.json")
    try:
        if not stat.S_ISREG(os.lstat(path).st_mode):
            raise BadCertificate("certificate type")
        raw = path.read_bytes()
    except FileNotFoundError:
        raise BadCertificate("certificate missing") from None
    try:
        doc = json.loads(raw, parse_float=reject, parse_constant=reject)
    except (ValueError, RecursionError):
        raise BadCertificate("JSON syntax") from None
    canonical = (json.dumps(doc, separators=(",", ":"), sort_keys=True) + "\n").encode("ascii")
    if raw != canonical:
        raise BadCertificate("canonical JSON")
    if not isinstance(doc, dict) or set(doc) != {"schema", "operators", "curve", "hardy"}:
        raise BadCertificate("document keys")
    if type(doc["schema"]) is not int or doc["schema"] != 1:
        raise BadCertificate("schema version")
    return doc


def certificate_matrix(rows, unit, generators):
    if not isinstance(rows, list):
        raise BadCertificate("operator rows")
    previous = None
    result = unit.scaled(Laurent())
    for row in rows:
        if not isinstance(row, list) or len(row) != 6:
            raise BadCertificate("operator entry")
        degree, parity, alice, bob, eve, coefficient = row
        if (type(degree) is not int or degree < 0 or type(parity) is not int or parity not in (0, 1)
                or type(eve) is not int or eve not in (0, 1)
                or not isinstance(alice, str) or not isinstance(bob, str)
                or not isinstance(coefficient, str)):
            raise BadCertificate("operator entry types")
        for word, alphabet in ((alice, "ab"), (bob, "cd")):
            if any(letter not in alphabet for letter in word) or any(a == b for a, b in zip(word, word[1:])):
                raise BadCertificate("word normal form")
        try:
            value = Fraction(coefficient)
        except (ValueError, ZeroDivisionError):
            raise BadCertificate("rational coefficient") from None
        key = (degree, parity, alice, bob, eve)
        if not value or str(value) != coefficient or (previous is not None and previous >= key):
            raise BadCertificate("operator entry normalization")
        previous = key
        image = unit
        for letter in alice + bob + "g"*eve:
            image = image @ generators[letter]
        result = result + image.scaled(Laurent(value, (0, 0, 2*degree+parity)))
    return result


def replay(root, math_only):
    images = []
    for eve in (1, -1):
        unit, operators = symbolic_matrices(eve)
        images.append((unit, operators, symbolic_proof(unit, operators)))
    curve = [saturation(*choice) for choice in settings()]
    hardy = hardy_check()
    if not math_only:
        doc = parsed_certificate(root)
        for field, calculated in (("curve", curve), ("hardy", hardy)):
            if json.dumps(doc[field], sort_keys=True) != json.dumps(calculated, sort_keys=True):
                raise BadCertificate(field)
        saved = doc["operators"]
        for unit, generators, expected in images:
            if not isinstance(saved, dict) or saved.keys() != expected.keys():
                raise BadCertificate("operator keys")
            for name, matrix in expected.items():
                if certificate_matrix(saved[name], unit, generators) != matrix:
                    raise BadCertificate(name)
    return len(curve)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--root", default=Path(__file__).parent)
    cli.add_argument("--pure-math", action="store_true")
    args = cli.parse_args()
    if sys.version_info[:2] < (3, 10) or os.name != "posix":
        print("POSIX and Python 3.10 or later are required", file=sys.stderr)
        return 2
    try:
        root = directory(args.root)
    except OSError:
        print("INPUT REJECT root directory", file=sys.stderr)
        return 2
    try:
        count = replay(root, args.pure_math)
    except FalseIdentity as problem:
        print(f"MATH REJECT {problem}", file=sys.stderr)
        return 1
    except BadCertificate as problem:
        print(f"CERTIFICATE REJECT {problem}", file=sys.stderr)
        return 2
    except Exception as problem:
        print(f"CRASH {type(problem).__name__}", file=sys.stderr)
        return 3
    print(f"PASS Laurent matrices | {count} curve witnesses | Hardy constraints")
    return 0


if __name__ == "__main__":
    sys.exit(main())
