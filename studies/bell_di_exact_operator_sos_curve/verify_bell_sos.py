"""Check the Bell certificate by reducing words in the involution algebra."""

import argparse
from collections import defaultdict
from fractions import Fraction as Q
from itertools import product
import json
from math import isqrt
import os
from pathlib import Path
import stat
import sys


class MathematicalRejection(Exception):
    pass


class CertificateRejection(Exception):
    pass


def require(condition, label):
    if not condition:
        raise MathematicalRejection(label)


def checked_root(path):
    path = Path(path)
    if not path.is_absolute():
        path = Path.cwd().joinpath(path)
    current = Path(path.anchor)
    for part in path.parts[1:]:
        current = current.parent if part == ".." else current.joinpath(part)
        if not stat.S_ISDIR(os.lstat(current).st_mode):
            raise OSError("root components must be real directories")
    return current.resolve()


def reduced(left, right):
    word = list(left)
    for letter in right:
        if word and word[-1] == letter:
            word.pop()
        else:
            word.append(letter)
    return "".join(word)


class Operator:
    """Coefficients of u^degree v^parity with v^2 = u, split by party."""

    def __init__(self, terms):
        self.terms = {key: Q(value) for key, value in terms.items() if value}

    @staticmethod
    def term(value=1, degree=0, parity=0, alice="", bob="", eve=0):
        return Operator({(degree, parity, alice, bob, eve): value})

    def __add__(self, other):
        terms = defaultdict(Q, self.terms)
        for key, value in other.terms.items():
            terms[key] += value
        return Operator(terms)

    def scale(self, scalar):
        return Operator({key: value * scalar for key, value in self.terms.items()})

    def __sub__(self, other):
        return self + other.scale(-1)

    def __mul__(self, other):
        terms = defaultdict(Q)
        for (i, p, a, c, e), first in self.terms.items():
            for (j, q, b, d, f), second in other.terms.items():
                key = i + j + p * q, p ^ q, reduced(a, b), reduced(c, d), e ^ f
                terms[key] += first * second
        return Operator(terms)

    def square(self):
        return self * self

    def adjoint(self):
        return Operator({(i, p, a[::-1], c[::-1], e): value
                         for (i, p, a, c, e), value in self.terms.items()})

    def rows(self):
        return [[i, p, a, c, e, str(value)]
                for (i, p, a, c, e), value in sorted(self.terms.items())]


def operator_proof():
    one, u, v = Operator.term(), Operator.term(degree=1), Operator.term(parity=1)
    a, b = (Operator.term(alice=letter) for letter in "ab")
    c, d = (Operator.term(bob=letter) for letter in "cd")
    g = Operator.term(eve=1)
    for letter in (a, b, c, d, g):
        require(not (letter.square() - one).terms, "involutions")
    require((a*b - b*a).terms and (c*d - d*c).terms, "party order")
    for left, right in product((a, b), (c, d)):
        require(not (left*right - right*left).terms, "cross-party commutation")
    require(all(not (g*op - op*g).terms for op in (a, b, c, d)), "Eve commutation")
    require(not (v.square() - u).terms, "parameter lift")
    X = (a*b + b*a).scale(Q(1, 2))
    Y = (c*d + d*c).scale(Q(1, 2))
    Z = (a*b - b*a).scale(Q(1, 2))
    W = (c*d - d*c).scale(Q(1, 2))
    S = a*(c+d) + b*(c-d)
    T = S + (v*a*g).scale(2)
    R = (T.square() - one.scale(4) - u.scale(4)).scale(Q(1, 4))
    normal = v*g*((one+X)*c + (one-X)*d) - Z*W
    require(not (R - normal).terms, "tilted remainder")
    commutator = X*Y - Y*X
    require(not commutator.terms, "commutation")
    positive = one - X.square()
    require(not (positive - Z.adjoint()*Z).terms, "positivity")
    require(not (Z*Y - Y*Z).terms, "factor commutation")
    square_one = (X*(one-u)).square()
    square_two = positive*(Y-u).square()
    gap = (one+u).square() - R.square()
    require(not (gap - square_one - square_two).terms, "SOS identity")
    first, second = X*(one-u), Z*(Y-u)
    require(not (gap - first.adjoint()*first - second.adjoint()*second).terms, "Hermitian squares")
    return {name: op.rows() for name, op in (
        ("R", R), ("R_squared", R.square()), ("gap", gap), ("square_one", square_one),
        ("square_two", square_two), ("commutator", commutator), ("positivity", positive))}


class Quadratic:
    """Real numbers p + q sqrt(D). A single field is used per witness."""

    def __init__(self, p, q, D):
        self.p, self.q, self.D = Q(p), Q(q), D

    def __add__(self, other):
        return Quadratic(self.p + other.p, self.q + other.q, self.D)

    def __neg__(self):
        return Quadratic(-self.p, -self.q, self.D)

    def __sub__(self, other):
        return self + (-other)

    def __mul__(self, other):
        return Quadratic(self.p*other.p + self.D*self.q*other.q,
                         self.p*other.q + self.q*other.p, self.D)

    def __eq__(self, other):
        return (self.p, self.q, self.D) == (other.p, other.q, other.D)

    def inverse(self):
        denominator = self.p*self.p - self.D*self.q*self.q
        return Quadratic(self.p*reciprocal(denominator), -self.q*reciprocal(denominator), self.D)


def reciprocal(value):
    value = Q(value)
    return Q(value.denominator, value.numerator)


def rational_root(value):
    root = Q(isqrt(value.numerator), isqrt(value.denominator))
    return root if root*root == value else None


def transpose(matrix):
    return tuple(zip(*matrix))


def dot(left, right, zero):
    return sum((x*y for x, y in zip(left, right)), zero)


def multiply(left, right, zero):
    return tuple(tuple(dot(row, col, zero) for col in transpose(right)) for row in left)


def apply(matrix, vector, zero):
    return tuple(dot(row, vector, zero) for row in matrix)


def kron(left, right):
    return tuple(tuple(a*b for a in row for b in subrow) for row in left for subrow in right)


def combine(left, right, sign):
    return tuple(tuple(x+y if sign == 1 else x-y for x, y in zip(row, subrow))
                 for row, subrow in zip(left, right))


def scale(matrix, factor):
    return tuple(tuple(x*factor for x in row) for row in matrix)


def witness_parameters():
    for h in (Q(1), Q(23, 17), Q(7, 5), Q(41, 29), Q(17, 13)):
        x = rational_root(2 - h*h)
        require(x is not None, "rational bias")
        yield (1-x)*reciprocal(1+x), h*h
    yield Q(1), Q(2)
    for t in (Q(1, 3), Q(1, 2), Q(3, 4)):
        z = 2*t*reciprocal(1+t*t)
        yield t*t, 1+z*z


def quantum_witness(t_squared, h_squared):
    t_rational, h_rational = map(rational_root, (t_squared, h_squared))
    require(t_rational is not None or h_rational is not None, "quadratic field")
    D = t_squared if t_rational is None else h_squared if h_rational is None else Q(1)

    def lift(p, q=0):
        return Quadratic(p, q, D)

    zero, one, two = lift(0), lift(1), lift(2)
    t = lift(0, 1) if t_rational is None else lift(t_rational)
    h = lift(0, 1) if h_rational is None else lift(h_rational)
    norm = one + t*t
    x = (one-t*t)*norm.inverse()
    z = two*t*norm.inverse()
    require(t*t == lift(t_squared) and h*h == lift(h_squared), "field parameters")
    require(one+z*z == h*h and x*x+z*z == one, "Pythagorean relations")
    i = ((one, zero), (zero, one))
    pz = ((one, zero), (zero, -one))
    px = ((zero, one), (one, zero))
    identity = kron(i, i)
    a, b = kron(pz, i), kron(px, i)
    c = kron(i, scale(combine(pz, scale(px, z), 1), h.inverse()))
    d = kron(i, scale(combine(pz, scale(px, z), -1), h.inverse()))
    g = identity
    for op in (a, b, c, d, g):
        require(op == transpose(op) and multiply(op, op, zero) == identity, "matrix involutions")
    for left, right in product((a, b, g), (c, d, g)):
        require(multiply(left, right, zero) == multiply(right, left, zero), "matrix commutation")
    psi = (one, zero, zero, t)
    require(dot(psi, psi, zero) == norm, "state norm")

    def expectation(op):
        return dot(psi, apply(op, psi, zero), zero)*norm.inverse()

    require(expectation(kron(pz, pz)) == one and expectation(kron(px, px)) == z, "correlations")
    S = combine(multiply(a, combine(c, d, 1), zero), multiply(b, combine(c, d, -1), zero), 1)
    ag = multiply(a, g, zero)
    s = two*h
    success = (one+x)*lift(Q(1, 2))
    require(expectation(S) == s and expectation(ag) == x, "curve expectations")
    require(expectation(scale(combine(identity, ag, 1), lift(Q(1, 2)))) == success,
            "guessing probability")
    tilt = two*x*h.inverse()
    T = combine(S, scale(ag, tilt), 1)
    eigenvalue = s+tilt*x
    require(eigenvalue*eigenvalue == lift(8)+two*tilt*tilt, "tilted value")
    require(apply(T, psi, zero) == tuple(eigenvalue*entry for entry in psi), "saturation")
    return {"t_squared": str(t_squared), "radicand": str(D), "h_squared": str(h_squared),
            "bias": str(x.p), "chsh": [str(s.p), str(s.q)], "guess": str(success.p)}


def hardy_witness():
    def projector(vector):
        norm = dot(vector, vector, 0)
        return tuple(tuple(Q(x*y, norm) for y in vector) for x in vector)

    identity = projector((1, 0))
    identity = combine(identity, projector((0, 1)), 1)
    a0 = kron(projector((1, 1)), identity)
    a1 = kron(projector((1, 0)), identity)
    b0 = kron(identity, projector((1, 1)))
    b1 = kron(identity, projector((1, 0)))
    unit = kron(identity, identity)
    psi = (0, 1, 1, -1)
    zeros = (0, 0, 0, 0)
    events = (multiply(a0, combine(unit, b1, -1), 0),
              multiply(combine(unit, a1, -1), b0, 0), multiply(a1, b1, 0))
    probes = (unit, a0, a1, b0, b1, multiply(a0, b0, 0), multiply(a0, a1, 0))
    norm = dot(psi, psi, 0)
    annihilation = []
    for event in events:
        require(event == transpose(event) and multiply(event, event, 0) == event, "Hardy projectors")
        image = apply(event, psi, 0)
        require(dot(psi, image, 0) == 0 and image == zeros, "Hardy annihilation")
        for probe in probes:
            cross_left = dot(psi, apply(multiply(probe, event, 0), psi, 0), 0)
            cross_right = dot(psi, apply(multiply(event, probe, 0), psi, 0), 0)
            require(cross_left == cross_right == 0, "Hardy cross terms")
        annihilation.append([str(value) for value in image])
    probability = dot(psi, apply(multiply(a0, b0, 0), psi, 0), 0)*reciprocal(norm)
    require(probability == Q(1, 12), "Hardy success")
    return {"state": list(psi), "norm_squared": norm, "images": annihilation,
            "success": str(probability), "probes": len(probes)}


def live_mathematics():
    return {"schema": 1, "operators": operator_proof(),
            "curve": [quantum_witness(*params) for params in witness_parameters()],
            "hardy": hardy_witness()}


def certificate_bytes(document):
    return (json.dumps(document, sort_keys=True, separators=(",", ":")) + "\n").encode("ascii")


def verify_certificate(root, document):
    path = root.joinpath("CERTIFICATES.json")
    try:
        if stat.S_ISREG(os.lstat(path).st_mode) and path.read_bytes() == certificate_bytes(document):
            return
    except FileNotFoundError:
        pass
    raise CertificateRejection("certificate contents")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path(__file__).parent)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--pure-math", action="store_true")
    mode.add_argument("--emit-certificate", action="store_true")
    args = parser.parse_args()
    if os.name != "posix" or sys.version_info < (3, 10):
        print("POSIX and Python 3.10 or later are required", file=sys.stderr)
        return 2
    try:
        root = checked_root(args.root)
    except OSError:
        print("INPUT REJECT root directory", file=sys.stderr)
        return 2
    try:
        document = live_mathematics()
        if args.emit_certificate:
            sys.stdout.buffer.write(certificate_bytes(document))
            return 0
        if not args.pure_math:
            verify_certificate(root, document)
    except MathematicalRejection as error:
        print(f"MATH REJECT {error}", file=sys.stderr)
        return 1
    except CertificateRejection as error:
        print(f"CERTIFICATE REJECT {error}", file=sys.stderr)
        return 2
    except Exception as error:
        print(f"CRASH {type(error).__name__}", file=sys.stderr)
        return 3
    print(f"PASS word reduction | {len(document['curve'])} curve witnesses | Hardy constraints")
    return 0


if __name__ == "__main__":
    sys.exit(main())
