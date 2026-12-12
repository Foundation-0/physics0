"""Replay jet certificates in ordinary Taylor coordinates without the producer.

Variables a[j] are coefficients of x^j, so the j-th jet at zero is j! a[j].
Distinct exponent vectors are linearly independent. This finite coordinate
ring suffices through order seven, including the two independent time jets.
"""

from fractions import Fraction
from math import comb, factorial, prod


class SeriesPolynomial(dict):
    def __add__(self, other):
        out = self.copy()
        for key, value in other.items():
            out[key] = out.get(key, 0) + value
            if not out[key]:
                del out[key]
        return SeriesPolynomial(out)

    def __mul__(self, other):
        out = {}
        for k, c in self.items():
            for l, d in other.items():
                powers = tuple(a+b for a, b in zip(k, l))
                out[powers] = out.get(powers, 0) + c*d
        return SeriesPolynomial({m: v for m, v in out.items() if v})

    def __rmul__(self, scalar):
        return SeriesPolynomial({k: v * scalar for k, v in self.items() if scalar})

    def __sub__(self, other):
        return self + (-1)*other

    def along(self, velocity):
        """First variation with respect to the Taylor coefficients."""
        out = ZERO
        for powers, value in self.items():
            for j, degree in enumerate(powers):
                if degree:
                    lowered = powers[:j] + (degree - 1,) + powers[j+1:]
                    out += SeriesPolynomial({lowered: value*degree}) * velocity[j]
        return out


ZERO = SeriesPolynomial()
ONE = SeriesPolynomial({(0,)*10: 1})
a = [SeriesPolynomial({tuple(int(i == j) for i in range(10)): 1}) for j in range(10)]
# a[-2], a[-1] encode v_t, v_xt.


def need(ok, label):
    if not ok:
        raise ValueError(label)


def read(terms, coordinates, lo, hi):
    result = ZERO
    previous = None
    for coefficient, orders in terms:
        c = Fraction(coefficient)
        need(c and str(c) == coefficient, "noncanonical coefficient")
        need(orders and orders == sorted(orders) and
             all(type(j) is int and lo <= j <= hi for j in orders), "bad monomial")
        need(previous is None or previous < orders, "unordered or duplicate term")
        previous = orders
        result += c * prod((factorial(max(j, 0)) * coordinates[j] for j in orders),
                           start=ONE)
    return result


def convolution(left, right, n):
    return sum((left[i] * right[n-i] for i in range(n+1)), ZERO)


square = [convolution(a, a, j) for j in range(7)]
cube = [convolution(square, a, j) for j in range(6)]
dx = [(j+1)*a[j+1] for j in range(7)]
dxxx = [(j+1)*(j+2)*(j+3)*a[j+3] for j in range(5)]
# Coefficients of -d_x(3u² + u_xx) and d_x(2v³ - v_xx).
kdv = [-3*(j+1)*square[j+1] - dxxx[j] for j in range(4)]
mkdv = [2*(j+1)*cube[j+1] - dxxx[j] for j in range(5)]
w = [square[j] + dx[j] for j in range(7)]
pullback = [-1*wj for wj in w]


def check_laws(rows):
    u, v, d, e = a[0], a[1], 2*a[2], 6*a[3]
    # Specify twice the densities so normalization is also tested.
    prescribed = [2*u, u*u, 2*u*u*u - v*v,
                  5*u*u*u*u - 10*u*v*v + d*d,
                  14*u*u*u*u*u - 70*u*u*v*v + 14*u*d*d - e*e]
    for i, expected in enumerate(prescribed):
        first, second = rows[i], rows[i+5]
        for kind, row, flow, order in (("kdv", first, kdv, 3), ("mkdv", second, mkdv, 4)):
            need(row.keys() == {"kind", "n", "density", "flux"}, "law fields")
            need(row["kind"] == kind and type(row["n"]) is int and row["n"] == i+1,
                 "law index")
            density = read(row["density"], a, 0, order)
            flux = read(row["flux"], a, 0, order+2)
            need(not (density.along(flow) + flux.along(dx)), f"{kind} balance {i+1}")
            if kind == "kdv":
                need(2*density == expected, "KdV density")
            else:
                need(density == read(first["density"], pullback, 0, 3), "density pullback")
                need(flux == read(first["flux"], pullback, 0, 5), "flux pullback")


def check_miura(row):
    need(row.keys() == {"kind", "lhs", "rhs"} and row["kind"] == "miura", "Miura row")
    vt, vxt = a[-2:]
    lhs = 2*a[0]*vt + vxt - 6*w[0]*w[1] + 6*w[3]
    rhs = 2*a[0]*(vt - mkdv[0]) + (vxt - mkdv[1])
    need(read(row["lhs"], a, -2, 4) == lhs == rhs == read(row["rhs"], a, -2, 4),
         "Miura identity")


def check_lax(row):
    need(row.keys() == {"kind", "pl_minus_lp", "lt"} and row["kind"] == "lax"
         and len(row["pl_minus_lp"]) == 6, "operator shape")
    coeffs = [read(terms, a, 0, 3) for terms in row["pl_minus_lp"]]
    ut = 6*a[0]*a[1] - 6*a[3]
    need(ut == read(row["lt"], a, 0, 3), "potential time derivative")
    # Acting on exp(z x) gives a polynomial of degree <= 5 in z at x=0.
    # Six distinct values uniquely determine every operator coefficient.
    for z in range(-2, 4):
        def apply(n, series):
            return sum((comb(n, i) * z**(n-i) * factorial(i) * series[i]
                        for i in range(n+1)), ZERO)

        le = [a[0] - z**2*ONE, *a[1:4]]
        pe = [6*z*a[j] + 3*dx[j] for j in range(3)]
        pe[0] -= 4*z**3*ONE
        pl = -4*apply(3, le) + 6*a[0]*apply(1, le) + 3*a[1]*le[0]
        lp = a[0]*pe[0] - apply(2, pe)
        actual = sum((z**i * c for i, c in enumerate(coeffs)), ZERO)
        need(pl - lp == actual == ut, "commutator symbol")


def check(rows):
    need(len(rows) == 12, "jet count")
    check_laws(rows)
    check_miura(rows[10])
    check_lax(rows[11])
