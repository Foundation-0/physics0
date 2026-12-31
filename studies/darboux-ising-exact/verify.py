"""Recompute the certificate using integer polynomials and rational arithmetic."""
import json
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, gcd


counts = Counter()


def check(section, test, label):
    if not test:
        raise ValueError(f"{section} failed at {label}")
    counts[section] += 1


class Poly:
    """Sparse Q[r,M,ell,z]. z stands for i omega."""
    def __init__(self, terms):
        if isinstance(terms, (int, Q)):
            terms = {(0, 0, 0, 0): terms}
        self.terms = {e: c for e, c in terms.items() if c}

    def __add__(self, other):
        d = self.terms.copy()
        for e, c in poly(other).terms.items():
            d[e] = d.get(e, 0) + c
        return Poly(d)

    __radd__ = __add__

    def __neg__(self):
        return Poly({e: -c for e, c in self.terms.items()})

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        d = {}
        for e, a in self.terms.items():
            for f, b in poly(other).terms.items():
                g = tuple(i+j for i, j in zip(e, f))
                d[g] = d.get(g, 0) + a*b
        return Poly(d)

    __rmul__ = __mul__

    def __pow__(self, n):
        if n < 0:
            raise ValueError("negative polynomial power")
        out = Poly(1)
        for _ in range(n):
            out *= self
        return out

    def dr(self):
        return Poly({(k-1, *e): k*c for (k, *e), c in self.terms.items() if k})

    def at(self, *args):
        if len(args) != 4:
            raise ValueError("arity")
        total = 0
        for e, c in self.terms.items():
            for a, i in zip(args, e):
                c *= a**i
            total += c
        return total


def poly(x):
    return x if isinstance(x, Poly) else Poly(x)


def schwarzschild():
    r, m, ell, z = [Poly({tuple(int(i == j) for i in range(4)): 1})
                    for j in range(4)]
    lam = (ell-1)*(ell+2)*Q(1, 2)
    h = r-2*m
    j = lam*r+3*m
    a, b = lam*(lam+1), 3*m  # asymptotic W = a/b
    base = r**2*j
    B = b*base
    N = a*base + 3*m*b*h
    beta_num = -(ell-1)**2*ell**2*(ell+1)**2*(ell+2)**2*Q(1, 16)

    def zero(x, name):
        check("Darboux", not x.terms, name)

    zero(beta_num + lam**2*(lam+1)**2, "beta times (3M)^2")
    zero(N.at(2*m, m, ell, z)*b - B.at(2*m, m, ell, z)*a, "horizon")
    zero(b*N-a*B-27*m**3*h, "falloff numerator")
    check("Darboux", max(e[0] for e in B.terms) == 3, "falloff denominator")

    # Both supplied potentials have denominator T = r B^2.
    T = r*B**2
    rw = h*(ell*(ell+1)*r-6*m)*r*b**2*j**2
    ze = 2*h*(lam**2*(lam+1)*r**3 + 3*lam**2*m*r**2
              + 9*lam*m**2*r + 9*m**3)*r*b**2
    check("Darboux", bool(T.terms) and bool((ze-rw).terms), "distinct potentials")

    def derivative(num, den):
        # D(num/den) = result / (r den^2)
        return h*(num.dr()*den-num*den.dr())

    dw = derivative(N, B)
    common = r*(N**2+beta_num*base**2)
    zero(common-dw-rw, "L+ L- constant term")
    zero(common+dw-ze, "L- L+ constant term")

    def intertwine(n, source, target, sign):
        # H_target L - L H_source for L = sign D + n/B.
        # Coefficients of D and 1, denominators T and r T^2 respectively.
        w1 = derivative(n, B)
        first = sign*(target-source)-2*w1
        const = (r**2*B*(target-source)*n - derivative(w1, T)
                 - sign*derivative(source, T))
        return first, const

    for s, v, u in ((1, rw, ze), (-1, ze, rw)):
        first, const = intertwine(N, v, u, s)
        zero(first, ("derivative coefficient", s))
        zero(const, ("scalar coefficient", s))

    bad = N + Q(1, 100)*3*m*b*h
    first, const = intertwine(bad, rw, ze, 1)
    zero(100*first+2*dw, "perturbed first coefficient")
    point = (3, 1, 2, 0)
    residual = Q(first.at(*point), T.at(*point))
    check("Darboux", residual == Q(-1, 36450) and bool(const.terms), "coefficient drift")

    # Incoming wave from +infinity. Time convention exp(-i omega t).
    incoming, outgoing = a-b*z, a+b*z
    norm = b**2*(-z**2)-beta_num
    zero(incoming*outgoing-norm, "reverse map and conjugate product")
    zero(outgoing**2 - (-beta_num+2*a*b*z+b**2*z**2), "phase numerator")
    zero((N-b*base*z).at(2*m, m, ell, z)*b -
         B.at(2*m, m, ell, z)*incoming, "transmitted multiplier")
    for sign in (-1, 1):
        # Replace z by Z/b first, clearing the denominator.
        def scaled_z(f, degree):
            total = Poly(0)
            for (i, k, l, j), c in f.terms.items():
                total += r**i*m**k*ell**l*(sign*a)**j*b**(degree-j)*c
            return total

        zero(scaled_z(norm, 2), "exceptional energy")
        zero(scaled_z(a-sign*b*z, 1), "exceptional multiplier")
        zero(scaled_z(a+sign*b*z, 1)-2*a*b, "surviving multiplier")
    return {"beta": "-lambda^2 (lambda+1)^2/(9 M^2)",
            "W": "A+3M(r-2M)/(r^2(lambda r+3M)), A=lambda(lambda+1)/(3M)",
            "R_multiplier_from_right": "(A+i omega)/(A-i omega)",
            "T_multiplier": 1, "exceptional_z": ["-A", "A"],
            "perturbed_D_at_r3_M1_ell2": str(residual)}


# Elements of Q(sqrt(2)) in the basis 1, sqrt(2).
def add(x, y):
    return (x[0]+y[0], x[1]+y[1])


def mul(x, y):
    a, b = x
    c, d = y
    return (a*c+2*b*d, a*d+b*c)


def dual(t):
    return (1-t)/(1+t)


def ising():
    def test(ok, name):
        check("Ising and Pell", ok, name)

    a, b, c, d = -1, 1, 1, 1
    test(a*d-b*c == -2, "determinant")
    test((a*a+b*c, a*b+b*d, c*a+d*c, c*b+d*d) == (2, 0, 0, 2), "square")
    one, two = (1, 0), (2, 0)
    t, other = (-1, 1), (-1, -1)
    for root in (t, other):
        test(add(mul(root, root), mul(two, root)) == one, "quadratic")
        test(mul(root, add(one, root)) == add(one, mul((-1, 0), root)), "fixed")
    test(1 < 2 < 2**2 and add(t, other) == (-2, 0), "embedding")
    exp2k = (1, 1)
    test(mul(t, exp2k) == one, "inverse")
    test(add(exp2k, mul((-1, 0), t)) == two, "double sinh")
    test(mul(exp2k, add(one, mul((-1, 0), t))) == add(one, t), "exp from t")

    p, q, u, v = [Poly({tuple(int(i == j) for i in range(4)): 1})
                  for j in range(4)]

    def norm(x, y):
        return (x+y)**2 - 2*y**2

    test(not (norm(q, p+2*q)+norm(p, q)).terms, "unit step")
    test(not (p*(p+q)-q*(q-p)-norm(p, q)).terms, "defect numerator")
    test(not (norm(q-p, p+q)+2*norm(p, q)).terms, "dual norm")
    test(not ((q-p)*(u+v)-(v-u)*(p+q)-2*(q*u-p*v)).terms, "orientation")
    # Matrix P = [[0,1],[1,2]], M P = P M.
    def step(x, y):
        return y, x+2*y

    def lift(x, y):
        return y-x, x+y

    for left, right in zip(lift(*step(p, q)), step(*lift(p, q))):
        test(not (left-right).terms, "commute")

    # B(P(x)) = x + P(x) proves the successive mediant formula.
    for image, x, nxt in zip(lift(*step(p, q)), (p, q), step(p, q)):
        test(not (image-x-nxt).terms, "mediant")

    p, q, unit = 0, 1, one
    rows = []
    for k in range(65):
        unit = mul(unit, exp2k)
        x, y = Q(p, q), Q(q-p, p+q)
        gap = abs(x-y)
        test(unit == (p+q, q), (k, "Pell indices"))
        test(norm(p, q) == (-1)**(k+1), (k, "norm"))
        test(dual(x) == y and dual(y) == x, (k, "involution"))
        test(gcd(q-p, p+q) == 1 and norm(y.numerator, y.denominator)
             == 2*(-1)**k, (k, "primitive dual"))
        test(gap == Q(1, q*(p+q)) and gap <= Q(1, q*q), (k, "gap"))
        test(gap != Q(2, q*(p+q)), (k, "doubled gap"))
        test(gap == Q(2, y.denominator*(y.numerator+y.denominator)), (k, "dual gap"))
        if k in (0, 1, 2, 3, 4, 63, 64):
            rows.append([k, str(x), str(y), str(gap)])
        p, q = q, p+2*q
    return {"k_inclusive": [0, 64], "k_t_dual_gap": rows,
            "norm": "(-1)^(k+1)", "dual_norm": "2(-1)^k"}


EDGES = [(i, j) for i, j in combinations(range(6), 2) if i//2 != j//2]


def cell(mode):
    bond = mode == "bond"
    n = len(EDGES) if bond else 5
    sums = [0]*(n+1)
    for mask in range(1 << n):
        present = 63 if bond else 1 | (mask << 1)
        reached = 1
        while True:
            old = reached
            for i, (u, v) in enumerate(EDGES):
                e = (1 << u) | (1 << v)
                if (not bond or mask & (1 << i)) and e & reached and e & present == e:
                    reached |= e
            if old == reached:
                break
        sums[mask.bit_count()] += reached.bit_count()-1
    return sums


def cab():
    def test(ok, name):
        check("CaB6", ok, name)

    # Offset h=1-sqrt(2)/2. Compare squared distances with (sqrt(2)-1)^2.
    h = (1, Q(-1, 2))
    radius2 = (3, -2)
    bridge = add((1, 0), mul((-2, 0), h))
    test(mul((2, 0), mul(h, h)) == radius2 == mul(bridge, bridge), "contacts")
    test(len(EDGES) == 12 and all(sum(i in e for e in EDGES) == 4
                                  for i in range(6)), "cell degrees")
    test(set(EDGES) | {(0, 1), (2, 3), (4, 5)} == set(combinations(range(6), 2)),
         "periodic quotient")
    answer = {}
    for mode, expected, low in (
        ("bond", [0, 4, 56, 360, 1366, 3172, 4296, 3880, 2465, 1100, 330, 60, 5], 3473),
        ("site", [0, 4, 20, 30, 20, 5], 4513)):
        sums = cell(mode)
        test(sums == expected, mode)
        n = len(sums)-1
        means = [Q(s, comb(n, j)) for j, s in enumerate(sums)]
        test(all(a <= b for a, b in zip(means, means[1:])), "monotone")

        def excess(p):
            return sum(s*p**j*(1-p)**(n-j) for j, s in enumerate(sums))

        lo, hi = Q(low, 10000), Q(low+1, 10000)
        test(lo*excess(lo) < 1 < hi*excess(hi), "branching root")
        test(excess(lo) > 1, "omit crossing cost")
        if mode == "site":
            for j in range(6):
                p = Q(j, 5)
                test(excess(p) == 5*p-p*(1-p)**4, "opposite site")
        answer[mode] = {"subset_sums": sums, "branching_root_between": [str(lo), str(hi)],
                        "mean_at_lower": str(lo*excess(lo))}
    return answer


def galaxy():
    def proxy(A, E, q, v, m):
        return A*E**q*v**4/m

    grid = [Q(1, 2), Q(1), Q(3, 2), Q(2)]
    for E, q, delta in product(grid, range(-2, 3), range(-2, 3)):
        A, v, m, s, t = Q(5, 3), Q(4, 5), Q(7, 3), Q(3, 2), Q(2, 3)
        ref = proxy(A, E, q, v, m)
        new = proxy(A*s, E, q+delta, v*t, m*s*E**delta*t**4)
        check("calibration", new == ref, "compensated")
        check("calibration", (proxy(A, E, q+delta, v, m) == ref)
              == (delta == 0 or E == 1), "frozen")
        check("calibration", proxy(A, E, q+4*delta, v/E**delta, m) == ref,
              "velocity alone")
    return {"E": list(map(str, grid)), "q_and_delta_inclusive": [-2, 2],
            "mass_multiplier": "s E^delta t^4"}


def main():
    data = {"scattering": schwarzschild(), "duality": ising(), "CaB6": cab(),
            "galaxy": galaxy()}
    data.update(checks=dict(counts), total=sum(counts.values()))
    print(json.dumps(data, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
