#!/usr/bin/env python3
"""Rational replay of the Pell, Gram and discrete H-function calculations."""
import json
import sys
from collections import Counter
from dataclasses import dataclass
from fractions import Fraction as Q
from itertools import combinations
from math import comb, isqrt
from pathlib import Path

checks = Counter()


def check(ok, label):
    if not ok:
        raise ValueError(label)
    checks[label] += 1


@dataclass(frozen=True)
class Quadratic:
    """a + b sqrt(d), d fixed within each calculation."""
    d: int
    a: Q
    b: Q

    def lift(self, x):
        if isinstance(x, Quadratic):
            if x.d != self.d:
                raise ValueError("mixed fields")
            return x
        return Quadratic(self.d, Q(x), Q(0))

    def __add__(self, x):
        x = self.lift(x)
        return Quadratic(self.d, self.a + x.a, self.b + x.b)

    __radd__ = __add__

    def __neg__(self):
        return Quadratic(self.d, -self.a, -self.b)

    def __sub__(self, x):
        return self + (-x)

    def __mul__(self, x):
        x = self.lift(x)
        return Quadratic(self.d, self.a*x.a + self.d*self.b*x.b,
                         self.a*x.b + self.b*x.a)

    __rmul__ = __mul__

    def norm(self):
        return self.a*self.a - self.d*self.b*self.b


def root2(a, b=0):
    return Quadratic(2, Q(a), Q(b))


def root3(a, b=0):
    return Quadratic(3, Q(a), Q(b))


def det(a):
    if not a:
        return Q(1)
    return sum((-1)**j * x * det([r[:j]+r[j+1:] for r in a[1:]])
               for j, x in enumerate(a[0]) if x)


def minor(a, indices):
    return det([[a[i][j] for j in indices] for i in indices])


def multiply(a, b):
    return [[sum(x*y for x, y in zip(row, col)) for col in zip(*b)] for row in a]


def leverrier(a):
    n = len(a)
    b = [[Q(i == j) for j in range(n)] for i in range(n)]
    coeffs = [Q(1)]
    for k in range(1, n+1):
        b = multiply(a, b)
        c = -sum(b[i][i] for i in range(n)) / k
        coeffs.append(c)
        for i in range(n):
            b[i][i] += c
    check(not any(map(any, b)), "Cayley-Hamilton")
    return coeffs


def variations(coeffs):
    signs = [c > 0 for c in coeffs if c]
    return sum(x != y for x, y in zip(signs, signs[1:]))


def gram(x, y, t=Q(0), u=Q(0)):
    return [[Q(1), t, x, y], [t, Q(1), y, -x],
            [x, y, Q(1), u], [y, -x, u, Q(1)]]


def inertia(c, s, r):
    g = gram(r*c, r*s)
    p = leverrier(g)
    z = r*r
    check(p == [1, -4, 6-2*z, 4*z-4, (1-z)**2], "trace recursion")
    minors = []
    for k in range(1, 5):
        order = [minor(g, I) for I in combinations(range(4), k)]
        check(p[k] == (-1)**k * sum(order), "principal minor expansion")
        if k == 3:
            check(order == [1-z]*4, "third minors")
        minors.extend(order)
    e = [row[2:] for row in g[:2]]
    check(multiply(e, [row[:2] for row in g[2:]]) == [[z, 0], [0, z]], "Schur")
    pos, neg = variations(p), variations([(-1)**i*x for i, x in enumerate(p)])
    expected = (4, 0, 0) if z < 1 else (2, 0, 2) if z == 1 else (2, 2, 0)
    check((pos, neg, 4-pos-neg) == expected, "Descartes inertia")
    check((min(minors) >= 0) == (z <= 1), "all principal minors")


def bell():
    data = []
    u, v = 2, 1
    unit = root2(1, 1)
    prev, current = 1, 5
    for k in range(1, 9):
        D = u*u + v*v
        A, B = u*u - v*v, 2*u*v
        L = A+B
        unit = unit * root2(3, 2)
        check(unit == root2(L, D) and unit.norm() == -1, "negative Pell norm")
        check(D == current and L*L + 1 == 2*D*D, "odd Pell recurrence")
        check(A*A + B*B == D*D and A-B == (-1)**k, "consecutive legs")
        c, s = Q(A, D), Q(B, D)
        score = 2*(c+s)
        check(8-score**2 == Q(4)/D**2, "exact deficit")
        data.append({"D": D, "L": L, "gap": str(8-score**2)})
        for r in map(Q, (-2, -1, "-1/3", 0, "1/3", "3/4", 1-Q(1, D*D), 1, "5/4", 2)):
            inertia(c, s, r)
            check(8-(r*score)**2 == 8*(1-r*r) + Q(4)*r*r/D**2, "scaled score")
        u, v = 2*u + v, u
        prev, current = current, 6*current-prev

    # Search directly in integer legs, independent of the parametrisation.
    hits = []
    for d in range(1, 1001):
        for a in range(d):
            b = isqrt(d*d-a*a)
            if a < b and b*b+a*a == d*d and b-a == 1:
                hits.append(d)
    check(hits == [1, 5, 29, 169, 985], "all equality heights through 1000")
    check(all(5**2-2*b*b != sign for b in range(6) for sign in (-1, 1)), "wrong norm")
    check(8-(2*Q(17, 13))**2 == Q(196, 169), "nonconsecutive 5 12 13")
    check(2*Q(5, 4) < 3 and (2*Q(5, 4))**2 < 8, "score alone insufficient")
    inertia(Q(1), Q(0), Q(5, 4))
    optimum = root2(0, Q(1, 2))
    check((4*optimum)*(4*optimum) == root2(8), "irrational optimum")
    pr = gram(Q(1), Q(1))
    check(det(pr) == 1 and minor(pr, (0, 2, 3)) == -1, "PR determinant trap")
    # Uniform marginals for each pair of settings.
    for x, y in ((0, 0), (0, 1), (1, 0), (1, 1)):
        table = [[Q(1+a*b*pr[x][2+y], 4) for b in (-1, 1)] for a in (-1, 1)]
        check(min(map(min, table)) >= 0 and list(map(sum, table)) == [Q(1, 2)]*2
              and list(map(sum, zip(*table))) == [Q(1, 2)]*2, "PR marginals")
    check(leverrier(pr) == [1, -4, 2, 4, 1], "PR polynomial")
    for t in map(Q, (-1, 0, 1)):
        g = gram(Q(1), Q(1), t, Q(2, 5))
        check([minor(g, (0, 1, i)) for i in (2, 3)] == [-(1-t)**2, -(1+t)**2],
              "completion polynomial")
    return data


# Polynomials in ascending powers. All quadrature calculations use moments,
# without approximating or adjoining individual algebraic nodes.
def product(a, b):
    out = [Q(0)]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i+j] += x*y
    return out


def remainder(p, monic):
    p = p[:]
    while len(p) >= len(monic):
        x = p[-1]
        for j in range(1, len(monic)+1):
            p[-j] -= x*monic[-j]
        p.pop()
    return p


def integral(p, full):
    return sum(x*Q(1, i+1) for i, x in enumerate(p) if not full or i % 2 == 0)


def legendre(degree, full):
    # Monic Legendre on [-1,1] or shifted to [0,1], by Rodrigues' formula.
    if full:
        p = [Q(0)]*(degree+1)
        for k in range(degree//2+1):
            p[degree-2*k] = Q((-1)**k*comb(degree, k)*comb(2*degree-2*k, degree),
                              comb(2*degree, degree))
        return p
    return [Q((-1)**(degree-j)*comb(degree, j)*comb(degree+j, j), comb(2*degree, degree))
            for j in range(degree+1)]


def rule(n, full):
    degree = 2*n if full else n
    p = legendre(degree, full)
    check(p[-1] == 1, "monic")
    for j in range(degree):
        check(integral([0]*j+p, full) == 0, "orthogonality")
    moments = []
    for j in range(2*degree+1):
        value = integral(remainder([0]*j+[Q(1)], p), full)
        if j < 2*degree:
            check(value == integral([0]*j+[Q(1)], full), "Gauss exactness")
        if j % 2 == 0:
            moments.append(value)
    miss = Q(1, 2*degree+1)-moments[-1]
    exact = Q(4**degree if full else 1, (2*degree+1)*comb(2*degree, degree)**2)
    check(miss == exact == integral(product(p, p), full), "first missed law")
    check(4*moments[1] == (1 if n == 1 and not full else Q(4, 3)), "Hopf square")

    # D(X) = product(X - x_i^2), B/D = sum w_i/(X - x_i^2).
    if full:
        D = p[::2]
    else:
        reflected = [(-1)**(degree+j)*v for j, v in enumerate(p)]
        D = product(p, reflected)[::2]
    B = [sum(D[j]*moments[j-i-1] for j in range(i+1, n+1)) for i in range(n)]
    check(len(D) == n+1 and D[-1] == B[-1] == 1, "dispersion degree")
    check(remainder([v for x in D for v in (x, 0)][:-1], p) == [0]*degree,
          "squared nodes")
    for i in range(len(moments)-n):
        check(sum(v*moments[i+j] for j, v in enumerate(D)) == 0, "moment recurrence")
    # Three nonconservative samples and the leading coefficient cancellation at w=1.
    for w in (Q(1, 2), Q(3, 4), Q(8, 9), Q(1)):
        J = [a-w*b for a, b in zip(D, [0]+B)]
        check(J[-1] == 1-w and J[-2] == (1-w)*D[-2] - w*moments[1],
              "dispersion leading terms")
        check(J[0] == D[0] != 0, "dispersion constant")
    return {"D": list(map(str, D)), "B": list(map(str, B)), "a0_conservative": 2,
            "a1_squared_conservative": str(4*moments[1]), "first_missed_order": 2*degree,
            "continuum_minus_rule": str(miss)}, D, B


def square_roots(poly):
    """Isolate every positive root of poly(x^2) by rational sign changes."""
    def at(x):
        y = Q(0)
        for c in reversed(poly):
            y = y*x*x + c
        return y

    roots = []
    for i in range(128):
        lo, hi = Q(i, 64), Q(i+1, 64)
        left, right = at(lo), at(hi)
        if left == 0:
            roots.append((lo, lo))
        elif left*right < 0:
            for _ in range(30):
                mid = (lo+hi)/2
                if left*at(mid) > 0:
                    lo = mid
                else:
                    hi = mid
            roots.append((lo, hi))
    check(len(roots) == len(poly)-1 and all(at(a)*at(b) <= 0 for a, b in roots),
          "exhaustive positive roots")
    return roots


def sample(D, B):
    # Albedo 3/4. rho=1/2. Test the algebraic formula without radical rounding.
    J = [a-Q(3, 4)*b for a, b in zip(D, [0]+B)]
    poles, zeros = square_roots(D), square_roots(J)
    chain = [r for pair in zip(poles, zeros) for r in pair]
    check(all(a[1] < b[0] for a, b in zip(chain, chain[1:])), "strict interlacing")
    lo = Q(4, 3)*sum(y[0]-x[1] for x, y in zip(poles, zeros))
    hi = Q(4, 3)*sum(y[1]-x[0] for x, y in zip(poles, zeros))
    check(0 < lo <= hi < Q(4, 3) and hi-lo < Q(1, 10**8), "first moment enclosure")
    return lo, hi


def ordinates():
    tables = {}
    for full in (True, False):
        rows = {}
        previous = None
        for n in range(1, 5):
            row, D, B = rule(n, full)
            lo, hi = sample(D, B)
            row["a1_at_3_over_4_closed_interval"] = [str(lo), str(hi)]
            rows[f"S{2*n}"] = row
            if previous is not None:
                old, d, b = previous
                check(Q(old["continuum_minus_rule"]) > Q(row["continuum_minus_rule"]) > 0,
                      "strict decrease of first miss")
                if full:
                    check(hi < Q(old["a1_at_3_over_4_closed_interval"][0]),
                          "strict decrease at three quarters")
                    # B_new/D_new - B_old/D_old has constant numerator.
                    lhs = product(B, d)
                    rhs = product(b, D)
                    diff = [x-y for x, y in zip(lhs, rhs)]
                    check(diff == [Q(old["continuum_minus_rule"])] + [0]*(len(diff)-1),
                          "adjacent Stieltjes identity")
            previous = row, D, B
        tables["full" if full else "shifted"] = rows
    return tables


def h_equation():
    for rho in (Q(0), Q(1, 4), Q(1, 3), Q(1, 2), Q(3, 4)):
        w = 1 - rho*rho
        a0 = 2/(1+rho)
        check(w*a0*a0/2 - 2*a0 + 2 == 0 and 1-w*a0/2 == rho, "physical zeroth")
        if rho:
            check(w/(1-rho) > 1, "large root rejected")
        # One ordinate at x=1/sqrt(3). Solve the nonlinear equation itself.
        x = root3(0, Q(1, 3))
        h = root3(a0)
        check(h == 1 + (w/4)*h*h and x*x == root3(Q(1, 3)), "one ray equation")
        a1, a2 = x*h, x*x*h
        check(rho*a2 + (w/4)*a1*a1 == x*x, "one ray second law")
        check((a1*a1 == root3(Q(4, 3))) == (w == 1), "absorption control")
    # A rational albedo with irrational rho.
    rho = root2(0, Q(1, 2))
    a0 = root2(4, -2)
    check((1+rho)*a0 == root2(2) and Q(1, 4)*a0*a0-2*a0+2 == root2(0),
          "irrational zeroth")

    # Solve the two moment equations for weighted values on the repository's
    # rational four-stream rule, then test both original nonlinear equations.
    nodes = [Q(1, 4), Q(3, 4)]
    weights = [Q(11, 24), Q(13, 24)]
    mass = [root3(3, Q(-4, 3)), root3(-1, Q(4, 3))]
    for i, x in enumerate(nodes):
        term = sum((x/(x+y))*m for y, m in zip(nodes, mass))
        check(mass[i] == weights[i] + Q(1, 2)*mass[i]*term, "two nonlinear equations")
    for j in range(9):
        a = [sum(x**k*m for x, m in zip(nodes, mass)) for k in range(2*j+1)]
        M = sum(w*x**(2*j) for x, w in zip(nodes, weights))
        check(a[-1] - Q(1, 4)*sum((-1)**k*ak*a[-1-k] for k, ak in enumerate(a))
              == root3(M), "nonlinear moment hierarchy")
        if j == 1:
            check(a[1] == root3(0, Q(2, 3)) and M == Q(1, 3), "rational S4 invariant")
    for x, gap in ((Q(1, 2), Q(1, 3)), (Q(2, 3), Q(-4, 9))):
        check(Q(4, 3)-4*x*x == gap, "opposite signs off Gauss")
    # (X+Y) times the alternating quotient of X^(2j+1)+Y^(2j+1).
    for j in range(1, 9):
        check(product([1, 1], [(-1)**i for i in range(2*j+1)]) == [1]+[0]*(2*j)+[1],
              "symmetrised kernel")


def run():
    pell = bell()
    h_equation()
    rules = ordinates()
    return {"checks": sum(checks.values()), "by_test": dict(checks),
            "pell": pell, "quadrature": rules, "coefficient_order": "ascending"}


if __name__ == "__main__":
    output = (json.dumps(run(), sort_keys=True, indent=2) + "\n").encode("ascii")
    if sys.argv[1:] == []:
        if Path(__file__).with_name("CERT.json").read_bytes() != output:
            raise ValueError("certificate mismatch")
    elif sys.argv[1:] != ["--emit"]:
        raise ValueError("usage: verify.py [--emit]")
    sys.stdout.buffer.write(output)
