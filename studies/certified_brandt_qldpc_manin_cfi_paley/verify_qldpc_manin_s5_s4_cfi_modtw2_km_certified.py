"""Independent exact audit. No files, arguments or network."""

from fractions import Fraction
from itertools import product, combinations
from math import isqrt, lcm


def check(condition, message):
    if not condition:
        raise ArithmeticError(message)


def exact(a, b):
    q, r = divmod(a, b)
    check(not r, "non-integral quotient")
    return q


def prime(n):
    return n > 1 and all(n % j for j in range(2, isqrt(n) + 1))


def tr(a):
    return [list(r) for r in zip(*a)]


def eye(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def dot(x, y):
    check(len(x) == len(y), "dot product shape")
    return sum(a * b for a, b in zip(x, y))


def mm(a, b):
    cols = tr(b)
    return [[dot(row, col) for col in cols] for row in a]


def triangular(rows):
    """Integral row lattice, first nonzero pivot from the right."""
    pool = list(rows)
    out = []
    for j in reversed(range(4)):
        while True:
            i = min((k for k, x in enumerate(pool) if x[j]), key=lambda k: abs(pool[k][j]))
            pivot = pool.pop(i)
            if pivot[j] < 0:
                pivot = tuple(-a for a in pivot)
            pool = [
                tuple(a - (x[j] // pivot[j]) * b for a, b in zip(x, pivot)) if x[j] else x
                for x in pool
            ]
            if not any(x[j] for x in pool):
                break
            pool.append(pivot)
        out.append(pivot)
    basis = out[::-1]
    for i in range(4):
        for j in reversed(range(i)):
            q = basis[i][j] // basis[j][j]
            basis[i] = tuple(a - q * b for a, b in zip(basis[i], basis[j]))
    return basis


def volume(b):
    return b[0][0] * b[1][1] * b[2][2] * b[3][3]


class Definite:
    """Left ideal classes via projective isotropic generators, then Hom theta."""

    def __init__(self, p):
        self.p = p
        check(prime(p), "level")
        if p == 2:
            r, d = 1, 2
            basis = [(2, 0, 0, 0), (0, 2, 0, 0), (0, 0, 2, 0), (1, 1, 1, 1)]
        elif p % 4 == 3:
            r, d = 1, 2
            basis = [(2, 0, 0, 0), (0, 2, 0, 0), (1, 0, 1, 0), (0, 1, 0, 1)]
        else:
            r = 3
            while not (prime(r) and pow(-p, (r - 1) // 2, r) == 1):
                r += 4
            a = next(x for x in range(r) if (x * x + p) % r == 0)
            d = 2 * r
            basis = [(d, 0, 0, 0), (r, r, 0, 0), (0, 0, r, r), (0, 2 * a, 0, 2)]
        self.d, self.r, self.s = d, r, (1 if p == 2 else p)
        self.form = (1, r, self.s, r * self.s)
        self.order = triangular(basis)
        check((d, 0, 0, 0) == self.order[0], "scalar generator")
        check(4 * r * self.s * volume(self.order) == p * d**4, "order determinant")
        check(self.hom(self.order, self.order) == self.order, "order closure")
        self.ideals = [(1, self.order)]
        self.units = [self.count(self.order, 1)]
        target = Fraction(p - 1, 24)
        mass = Fraction(1, self.units[0])
        for ell in range(2, 50):
            if mass == target:
                break
            if ell == p or not prime(ell):
                continue
            for b in self.neighbors(ell):
                if any(self.count(self.hom(c, b), ell * t) for t, c in self.ideals):
                    continue
                self.ideals.append((ell, b))
                u = self.count(self.hom(b, b), ell * ell)
                self.units.append(u)
                mass += Fraction(1, u)
                if mass == target:
                    break
        check(mass == target, "incomplete ideal classes")
        m = lcm(*self.units)
        self.weights = [m // u for u in self.units]

    def mul(self, v, w):
        a, b, c, e = v
        x, y, z, t = w
        r, s = self.r, self.s
        return tuple(
            exact(h, self.d)
            for h in (
                a * x - r * b * y - s * c * z - r * s * e * t,
                a * y + b * x + s * (c * t - e * z),
                a * z + c * x + r * (e * y - b * t),
                a * t + e * x + b * z - c * y,
            )
        )

    def hom(self, b, c):
        return triangular(self.mul((x, -y, -z, -w), v) for x, y, z, w in b for v in c)

    def neighbors(self, ell):
        seen = set()
        multiple = [tuple(ell * x for x in row) for row in self.order]
        for pos in range(4):
            for tail in product(range(ell), repeat=3 - pos):
                coeff = (0,) * pos + (1,) + tail
                x = tuple(dot(row, coeff) for row in tr(self.order))
                if sum(a * b * b for a, b in zip(self.form, x)) % (self.d**2 * ell):
                    continue
                b = triangular(multiple + [self.mul(y, x) for y in self.order])
                check(volume(b) == volume(self.order) * ell**2, "ideal index")
                if tuple(b) not in seen:
                    seen.add(tuple(b))
                    yield b
                if len(seen) == ell + 1:
                    return

    def shells(self, b, limit):
        """All imaginary projections mod scalar translations up to given norm."""
        d = b[3][3]
        bound = isqrt(limit // self.form[3])
        for k in range(-(bound // d), bound // d + 1):
            rem = limit - self.form[3] * (d * k) ** 2
            t = b[3][2] * k
            jmax = isqrt(rem // self.form[2])
            for j in range(-((jmax + t) // b[2][2]), (jmax - t) // b[2][2] + 1):
                rest = rem - self.form[2] * (t + j * b[2][2]) ** 2
                u = k * b[3][1] + j * b[2][1]
                imax = isqrt(rest // self.r)
                for i in range(-((imax + u) // b[1][1]), (imax - u) // b[1][1] + 1):
                    yield (
                        rest - self.r * (u + i * b[1][1]) ** 2,
                        k * b[3][0] + j * b[2][0] + i * b[1][0],
                    )

    def count(self, b, norm):
        total = 0
        for rem, offset in self.shells(b, norm * self.d**2):
            root = isqrt(rem)
            if root * root == rem:
                total += int((root - offset) % b[0][0] == 0)
                total += int(root > 0 and (root + offset) % b[0][0] == 0)
        return total

    def gross(self, bound):
        data = [[0] * len(self.ideals) for _ in range(bound + 1)]
        for i, (t, b) in enumerate(self.ideals):
            end = self.hom(b, b)
            check(end[0][0] == self.d * t, "optimal scalar line")
            limit = (bound * (self.d * t) ** 2) // 4
            for rest, _ in self.shells(end, limit):
                n = exact(4 * (limit - rest), (self.d * t) ** 2)
                data[n][i] += 1
        return data

    def hecke(self, indices):
        n = len(self.ideals)
        tables = {a: [[0] * n for _ in range(n)] for a in indices}
        for i, (s, b) in enumerate(self.ideals):
            for j, (t, c) in enumerate(self.ideals[: i + 1]):
                lattice = self.hom(b, c)
                check(volume(lattice) == (s * t) ** 2 * volume(self.order), "Hom determinant")
                for a, matrix in tables.items():
                    number = self.count(lattice, a * s * t)
                    matrix[i][j] = exact(number, self.units[j])
                    matrix[j][i] = exact(number, self.units[i])
        for a, matrix in tables.items():
            check(all(sum(row) == (1 if a == self.p else a + 1) for row in matrix), "Hecke row sum")
            check(
                [dot(self.weights, col) for col in tr(matrix)]
                == [sum(matrix[0]) * w for w in self.weights],
                "weight convention",
            )
        for a, b in combinations(tables.values(), 2):
            check(mm(a, b) == mm(b, a), "Hecke commutation")
        return tables


# Characteristic polynomials, root bounds and joint spectra.


def clean(a):
    while len(a) > 1 and not a[-1]:
        a.pop()
    return a


def plus(a, b):
    c = [0] * max(len(a), len(b))
    for f in (a, b):
        for i, t in enumerate(f):
            c[i] += t
    return clean(c)


def times(a, b):
    c = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[i + j] += x * y
    return clean(c)


def qr(a, b):
    v = list(a)
    u = [0] * max(1, len(a) - len(b) + 1)
    while len(v) >= len(b) and any(v):
        k = len(v) - len(b)
        s = Fraction(v[-1], b[-1])
        u[k] = s
        for j, y in enumerate(b):
            v[j + k] -= s * y
        clean(v)
    return u, v


def quotient(a, b):
    q, r = qr(a, b)
    check(not any(r) and all(x == int(x) for x in q), "factor")
    return [int(x) for x in q]


def peval(f, x):
    z = 0
    for a in reversed(f):
        z = z * x + a
    return z


def apoly(f, a, v):
    w = [0] * len(v)
    for c in reversed(f):
        w = [dot(row, w) + c * t for row, t in zip(a, v)]
    return w


def trace(a):
    return sum(row[i] for i, row in enumerate(a))


def characteristic(a, projection=None):
    n = len(a)
    v = eye(n) if projection is None else projection
    deg = int(trace(v))
    check(deg == trace(v) and 0 <= deg <= n, "projector dimension")
    power_sums = []
    f = [1]
    for k in range(1, deg + 1):
        v = mm(v, a)
        power_sums.append(trace(v))
        value = dot(f, power_sums)
        check(int(value) == value, "projected moment integral")
        f.insert(0, exact(-int(value), k))
    return f


def component(a, t, eps):
    pr = [[Fraction(x + eps * y, 2) for x, y in zip(r, s)] for r, s in zip(eye(len(a)), t)]
    check(mm(pr, pr) == pr, "projection")
    f = characteristic(a, pr)
    return quotient(f, [-sum(a[0]), 1]) if eps == 1 else f


def derivative(f):
    return [i * x for i, x in enumerate(f)][1:]


def pgcd(f, g):
    while any(g):
        f, g = g, qr(f, g)[1]
    return [Fraction(x, f[-1]) for x in f]


def sign_at(f, ell, side):
    # Exact comparison in Q(sqrt(ell)).
    a, b = peval(f[::2], 4 * ell), 2 * side * peval(f[1::2], 4 * ell)
    if a * b < 0:
        r = a * (a * a - ell * b * b)
    else:
        r = a + b
    return int(r > 0) - int(r < 0)


def sturm(f, ell):
    # Recur on gcd for multiple roots.
    if len(f) == 1:
        return 0
    g = pgcd(f, derivative(f))
    h = quotient(f, g)
    chain = [h, derivative(h)]
    while len(chain[-1]) > 1:
        v = qr(*chain[-2:])[1]
        check(any(v), "squarefree reduction")
        chain.append([-x for x in v])

    def variations(side):
        seq = [sign_at(v, ell, side) for v in chain]
        check(seq[0], "endpoint eigenvalue")
        seq = [s for s in seq if s]
        return sum(x != y for x, y in zip(seq, seq[1:]))

    return variations(-1) - variations(1) + sturm(g, ell)


def bass(f, ell):
    d = len(f) - 1
    # Clear the denominator of the reciprocal substitution.
    z = [0]
    for k, a in enumerate(f):
        term = [0] * (d - k) + [a]
        for _ in range(k):
            term = times(term, [1, 0, ell])
        z = plus(z, term)
    check(
        len(z) == 2 * d + 1 and all(z[d + j] == ell**j * z[d - j] for j in range(d + 1)),
        "Bass reciprocity",
    )
    check(sturm(f, ell) == d, "non-Ramanujan cusp root")
    return z


def inertia(a):
    b = [list(row) for row in a]
    check(b == tr(b), "inertia on nonsymmetric matrix")
    sig = 0
    rank = 0
    while any(map(any, b)):
        n = len(b)
        i = next((j for j in range(n) if b[j][j]), None)
        if i is None:
            i, j = next((i, j) for i in range(n) for j in range(i) if b[i][j])
            b[i] = [x + y for x, y in zip(b[i], b[j])]
            for row in b:
                row[i] += row[j]
        pivot = b[i][i]
        sig += 1 if pivot > 0 else -1
        rank += 1
        rest = [j for j in range(n) if j != i]
        b = [[b[j][k] - Fraction(b[i][j] * b[i][k], pivot) for j in rest] for k in rest]
    return rank, sig


def quadrants(a, b):
    n = len(a)
    ident = eye(n)

    def sub(u, x):
        return [[u * t - v for t, v in zip(row, z)] for row, z in zip(ident, x)]

    r, s = sub(8, mm(a, a)), sub(12, mm(b, b))
    # Use the first separating integral linear form, certified by trace rank.
    for j in range(n * n + 1):
        z = [[u + j * v for u, v in zip(x, y)] for x, y in zip(a, b)]
        powers = [ident]
        for _ in range(2 * n - 2):
            powers.append(mm(powers[-1], z))

        def moment(c):
            values = [trace(mm(c, d)) for d in powers]
            return inertia([values[i : i + n] for i in range(n)])

        if moment(ident) == (n, n):
            break
    else:
        raise ArithmeticError("joint trace rank")

    def signature(c):
        rank, sig = moment(c)
        check(rank == n, "boundary in joint spectrum")
        return sig

    x, y, z = [signature(c) for c in (r, s, mm(r, s))]
    return tuple(
        exact(n + i * x + j * y + i * j * z, 4) for i, j in ((1, 1), (-1, 1), (1, -1), (-1, -1))
    )


def disc(f):
    # det of multiplication by f' on the power basis, with the discriminant sign
    n = len(f) - 1
    m = []
    for k in range(n):
        t = qr([0] * k + derivative(f), f)[1]
        m.append(t + [0] * (n - len(t)))
    result = (-1) ** (n * (n - 1) // 2)
    for i in range(n):
        if not m[i][i]:
            j = next(j for j in range(i + 1, n) if m[j][i])
            m[i], m[j] = m[j], m[i]
            result = -result
        result *= m[i][i]
        for j in range(i + 1, n):
            q = Fraction(m[j][i], m[i][i])
            m[j] = [x - q * y for x, y in zip(m[j], m[i])]
    check(result == int(result), "integer discriminant")
    return int(result)


def cycle(f, t):
    def mod(a, b):
        x = [z % t for z in a]
        while len(x) >= len(b) and any(x):
            offset = len(x) - len(b)
            c = x[-1] * pow(b[-1], -1, t)
            for k, y in enumerate(b):
                x[offset + k] = (x[offset + k] - c * y) % t
            clean(x)
        return clean(x)

    def power(a):
        y, k = [1], t
        while k:
            if k % 2:
                y = mod(times(y, a), f)
            a = mod(times(a, a), f)
            k //= 2
        return y

    ans = []
    a = [0, 1]
    for j in range(1, len(f)):
        a = power(a)
        u, v = f, clean([z % t for z in plus(a, [0, -1])])
        while any(v):
            u, v = v, mod(u, v)
        count = len(u) - 1 - sum(k for k in ans if j % k == 0)
        ans += [j] * exact(count, j)
    check(sum(ans) == len(f) - 1, "Frobenius type")
    return tuple(ans)


def group_proof(f, types):
    d = disc(f)
    found = {}
    for t in range(2, 250):
        if prime(t) and d % t:
            c = cycle(f, t)
            if c in types:
                found.setdefault(c, t)
            if len(found) == len(types):
                break
    check(set(found) == set(types), "missing splitting type")
    print("  field generator", f, "polynomial disc", d, "Frobenius", sorted(found.items()))


def check_models(b, v):
    """Complete the square, take the degree-two quotient, translate back."""
    a, c = Fraction(-3, 4), -1
    # With X = x + a + c*x^(-1), the quotient has RHS
    # X^3 - 2*a*X^2 + (a^2-4*c)*X. Verify the map after clearing x^3.
    h = [c, a, 1]
    lhs = times(h, times([-c, 0, 1], [-c, 0, 1]))
    rhs = plus(
        times(h, times(h, h)),
        plus(times([0, -2 * a], times(h, h)), times([0, 0, a * a - 4 * c], h)),
    )
    check(lhs == rhs, "two-isogeny identity")
    u = [a, 1]
    completed = times(u, plus(times(u, u), plus(times([-2 * a], u), [a * a - 4 * c])))
    check(completed[2:] == [a, 1] and completed[:2] == [-3, 4], "quotient translation")
    models = [(c, 0, 73), (int(completed[1]), int(completed[0]), -(73**2))]
    for a4, a6, expected in models:
        # Both integral models have (a1,a2,a3) = (1,-1,0).
        b2, b4, b6 = -3, 2 * a4, 4 * a6
        b8 = exact(b2 * b6 - b4 * b4, 4)
        delta = -b2 * b2 * b8 - 8 * b4**3 - 27 * b6 * b6 + 9 * b2 * b4 * b6
        check(delta == expected and (b2 * b2 - 24 * b4) % 73, "semistable model")
        values = []
        for ell in (2, 3, 5, 7, 11):
            points = 1 + sum(
                (y * y + x * y - x**3 + x * x - a4 * x - a6) % ell == 0
                for x, y in product(range(ell), repeat=2)
            )
            trace_e = ell + 1 - points
            check([dot(row, v) for row in b[ell]] == [trace_e * i for i in v], "elliptic eigenline")
            values.append(trace_e)
        print("  73 model", [1, -1, 0, a4, a6], "disc", delta, "traces", values)


def audit_brandt():
    results, orders = {}, {}
    for p in range(2, 98):
        if not prime(p):
            continue
        o = Definite(p)
        orders[p] = o
        u, w = o.units, o.weights
        h = len(u)
        check((set(w) == {1}) == (p % 12 == 1 or p <= 7), "primitive weights")
        check((set(u) == {2}) == (p % 12 == 1), "absolute units")
        if p > 3:
            e4, e6 = int(p % 4 == 3), int(p % 3 == 2)
            check(sorted(u) == [2] * (h - e4 - e6) + [4] * e4 + [6] * e6, "exceptional units")
            check(12 * h == p - 1 + 6 * e4 + 8 * e6, "class number")
        b = o.hecke(sorted({2, 3, 5, 7, 11, 13, p}))
        results[p] = b
        if p in (37, 47, 59, 71, 73, 97):
            print("order", p, "r", o.r, "ideal norms", [t for t, _ in o.ideals])
            if p in (73, 97):
                for ell in (2, 3, p):
                    print("  derived B", ell, "rows", b[ell])
        for ell, mat in b.items():
            check(
                all(w[i] * mat[i][j] == w[j] * mat[j][i] for i in range(h) for j in range(h)),
                "detailed balance",
            )
            if ell != p:
                check((mat == tr(mat)) == (set(w) == {1}), "strict symmetry")
        check(mm(b[p], b[p]) == eye(h), "ramified involution")
        print(
            "level",
            p,
            "h",
            h,
            "mass",
            Fraction(p - 1, 24),
            "units",
            u,
            "W",
            w,
            "B(p)=I",
            int(b[p] == eye(h)),
        )
        if p in (37, 41, 47, 53, 59, 61, 67, 71, 73, 97):
            q = quadrants(b[2], b[3])
            check(q == (h - 1, 0, 0, 1), "joint Ramanujan")
            print("  quadrants", q)
            for ell in (2, 3, 5, 7, 11, 13):
                f = quotient(characteristic(b[ell]), [-ell - 1, 1])
                z = bass(f, ell)
                if ell <= 3 and p in (71, 73, 97):
                    print("  ell", ell, "cusp", f, "Bass", z)
    for p in (47, 59, 71, 73, 97):
        b = results[p]
        f, g = [component(b[2], b[p], s) for s in (1, -1)]
        print("new part", p, "U=+1", f, "U=-1", g)
        if p in (47, 59, 71):
            check(b[p] == eye(len(b[p])) and g == [1], "base root number")
        if p == 47:
            group_proof(f, [(4,), (1, 3)])
        if p == 59:
            group_proof(f, [(5,), (1, 1, 1, 2)])
        if p == 71:
            a, c = twins(f)
            for h in (a, c):
                check(disc(h) == 257, "twin discriminant")
                group_proof(h, [(3,)])
            y = [3, -1, -1]
            x = [-3, 0, 1]
            for h, k, r, s in ((a, c, y, x), (c, a, x, y)):
                check(
                    substitute(k, r, h) == [0] and substitute(s, r, h) == [0, 1], "twin isomorphism"
                )
            other = quotient(characteristic(b[7]), [-8, 1])
            check(other == times([24, -16, -2, 1], [24, -16, -2, 1]), "twin collision")
        if p == 73:
            t = quotient(f, [-1, 1])
            check((disc(t), disc(g)) == (13, 5), "quadratic fields")
            ev = [apoly(times(t, times(g, [-3, 1])), b[2], v) for v in eye(len(b[2]))]
            v = next(x for x in ev if any(x))
            check_models(b, v)
        if p == 97:
            check(disc(f) == 2777 and prime(2777), "S4 discriminant")
            group_proof(f, [(4,), (1, 3), (1, 1, 2), (2, 2)])
            check(disc(g) == 49 and g == [-1, 3, 4, 1], "cyclic cubic")
            group_proof(g, [(3,)])
            z = [0]
            for k, a in enumerate(g):
                term = [0] * (3 - k) + [a]
                for _ in range(k):
                    term = times(term, [1, -1, 1])
                z = plus(z, term)
            check(z == [1] * 7, "cyclotomic substitution")
    # Independent control of the distinct discriminant-148 cubic field.
    a, b, c = [
        component(results[p][ell], results[p][p], 1) for p, ell in ((53, 2), (61, 2), (41, 3))
    ]
    for f in (a, b, c):
        check(disc(f) == 148 and cycle(f, 3) == (3,), "cubic control")
    for h, k, r, s in [
        (a, b, [0, -1], [0, -1]),
        (a, c, [-2, 1, 1], [-3, 1, 1]),
        (c, a, [-3, 1, 1], [-2, 1, 1]),
    ]:
        check(substitute(k, r, h) == [0] and substitute(s, r, h) == [0, 1], "cubic generator maps")
    b67 = results[67]
    f = quotient(component(b67[2], b67[67], 1), [-2, 1])
    g = component(b67[2], b67[67], -1)
    check(f != g and disc(f) == disc(g) == 5, "level 67 quadratic pair")
    print("Cubic controls", a, b, c, "level 67 distinct quadratic factors", f, g)
    check(peval(a, 1) % 4 == 2 and [x % 2 for x in a] == [1] * 4, "Eisenstein after translation")
    check(inertia([[0, 1], [1, 0]]) == (2, 0), "isotropic pivot")
    check(inertia([[1, 1], [1, 1]]) == (1, 1), "rank defect")

    def diag(a):
        return [[v * t for t in r] for v, r in zip(a, eye(len(a)))]

    for y, expected in [
        ([0, 1, 4, 5], (2, 0, 0, 2)),
        ([4, 5, 0, 1], (0, 2, 2, 0)),
        ([0, 4, 1, 5], (1, 1, 1, 1)),
    ]:
        check(quadrants(diag([0, 1, 3, 4]), diag(y)) == expected, "joint control")
    # Collinear repeated data and an endpoint cannot be certified as strict.
    for bad, reason in [
        (diag([1, 1]), "joint trace rank"),
        ([[0, 2], [4, 0]], "boundary in joint spectrum"),
    ]:
        try:
            quadrants(bad, diag([0, 0]))
        except ArithmeticError as exc:
            check(str(exc) == reason, "wrong spectral failure")
        else:
            raise ArithmeticError("spectral guard was skipped")
    return results, orders


def substitute(poly, r, h):
    v = [0]
    for z in reversed(poly):
        v = qr(plus(times(v, r), [z]), h)[1]
    return v


def twins(f):
    a = [3, -5, 0, 1]
    b = quotient(f, a)
    check(b == [-3, -4, 1, 1], "twin polynomials")
    return a, b


# Independent modular symbols and the twist census.


def kronecker(d, n):
    """Kronecker symbol with positive denominator n."""
    check(n > 0, "symbol denominator")
    s = 1
    while n % 2 == 0:
        if d % 2 == 0:
            return 0
        if d % 8 in (3, 5):
            s = -s
        n //= 2
    d %= n
    while d:
        while d % 2 == 0:
            d //= 2
            if n % 8 in (3, 5):
                s = -s
        if d % 4 == n % 4 == 3:
            s = -s
        d, n = n % d, d
    return s if n == 1 else 0


def is_fund(d):
    if d % 4 == 1:
        a = d
    elif d % 4 == 0 and (d // 4) % 4 in (2, 3):
        a = d // 4
    else:
        return False
    return all(a % (b * b) for b in range(2, isqrt(abs(a)) + 1))


def basis_images(n, relations):
    """Forward sparse elimination, then substitute pivots backwards."""
    piv = {}
    for terms in relations:
        r = {}
        for i, t in terms:
            r[i] = r.get(i, 0) + t
        while True:
            r = {i: t for i, t in r.items() if t}
            if not r:
                break
            j = min(r)
            if j not in piv:
                piv[j] = {i: Fraction(t, r[j]) for i, t in r.items()}
                break
            scale = r[j]
            for i, t in piv[j].items():
                r[i] = r.get(i, 0) - scale * t
    free = [i for i in range(n) if i not in piv]
    im = dict(zip(free, eye(len(free))))
    for j in sorted(piv, reverse=True):
        im[j] = [-sum(t * im[i][k] for i, t in piv[j].items() if i != j) for k in range(len(free))]
    mat = [[int(x) if int(x) == x else x for x in im[i]] for i in range(n)]
    check(
        all(not sum(t * x[i] for i, t in r) for r in relations for x in tr(mat)),
        "relation survived quotient",
    )
    return free, mat


class Symbols:
    """The full relative quotient. Coordinates act on the right."""

    def __init__(self, p):
        self.p = p
        # Bottom rows (1,d) and (0,1) with lifts [0,-1;1,d] and I.
        self.rows = [(1, i) for i in range(p)] + [(0, 1)]
        rel = []
        for i, (c, d) in enumerate(self.rows):
            rel.append([(i, 1), (self.index(d, -c), 1)])
            rel.append([(i, 1), (self.index(d, -c - d), 1), (self.index(-c - d, c), 1)])
        self.free, self.images = basis_images(p + 1, rel)
        self.star = self.induce([self.images[self.index(-c, d)] for c, d in self.rows])
        self.n = len(self.free)
        identity = eye(self.n)
        check(mm(self.star, self.star) == identity, "conjugation")
        self.proj = {
            s: [[Fraction(a + s * b, 2) for a, b in zip(x, y)] for x, y in zip(identity, self.star)]
            for s in (-1, 1)
        }
        # coordinate of cusp infinity in the boundary, end minus start
        self.bd = [int(c == 0) - int(d == 0) for c, d in self.rows]
        self.bound = [self.bd[i] for i in self.free]
        check([dot(v, self.bound) for v in self.images] == self.bd, "boundary")
        self.fricke = self.induce([self.act(i, (0, -1, p, 0)) for i in range(p + 1)])
        check(mm(self.fricke, self.fricke) == identity, "Fricke")
        self.t = {}
        for ell in (2, 3):
            hm = [
                (a, b, c, d)
                for a in range(1, ell + 1)
                for d in range(1, ell + 1)
                for b in range(a)
                for c in range(d)
                if a * d - b * c == ell
            ]
            direct = [(ell, 0, 0, 1)] + [(1, b, 0, ell) for b in range(ell)]
            values = []
            for i, (u, v) in enumerate(self.rows):
                z = [self.images[self.index(a * u + c * v, b * u + d * v)] for a, b, c, d in hm]
                result = list(map(sum, zip(*z)))
                check(
                    result == list(map(sum, zip(*(self.act(i, g) for g in direct)))),
                    "Heilbronn path discrepancy",
                )
                values.append(result)
            self.t[ell] = self.induce(values)
        for a, b in combinations([self.star, self.fricke, *self.t.values()], 2):
            check(mm(a, b) == mm(b, a), "symbol action commutation")

    def index(self, c, d):
        check(c % self.p or d % self.p, "zero row")
        return self.p if c % self.p == 0 else (d * pow(c, -1, self.p)) % self.p

    def induce(self, rows):
        a = [rows[i] for i in self.free]
        check(mm(self.images, a) == rows, "operator does not descend")
        return a

    def add_path(self, coords, a, b, factor):
        if not b:
            return
        # successive convergents starting at infinity
        t, u, v, w = 0, 1, 1, 0
        while b:
            q, r = divmod(a, b)
            a, b = b, r
            x, y = t + q * v, u + q * w
            det = x * w - y * v
            check(abs(det) == 1, "Farey step")
            coords[self.index(det * y, w)] += factor
            t, u, v, w = v, w, x, y

    def act(self, i, g):
        a, b, c, d = g
        path = [0] * (self.p + 1)
        if i == self.p:
            self.add_path(path, a, c, 1)
            self.add_path(path, b, d, -1)
        else:
            self.add_path(path, b, d, 1)
            self.add_path(path, -a + i * b, -c + i * d, -1)
        return mm([path], self.images)[0]

    def winding(self, d):
        check(is_fund(d) and d % self.p, "twist domain")
        path = [0] * (self.p + 1)
        m = abs(d)
        for j in range(1, m + 1):
            self.add_path(path, j, m, kronecker(d, j))
        v = mm([path], self.images)[0]
        check(dot(v, self.bound) == -int(d == 1), "winding boundary")
        if d == 1:
            # Kill the boundary without annihilating any cusp eigenline.
            v = apoly([-3, 1], tr(self.t[2]), v)
        s = 1 if d > 0 else -1
        check(mm([v], self.star)[0] == [s * x for x in v], "wrong winding sign")
        check(dot(v, self.bound) == 0, "cuspidal projection failed")
        return v


def class_census(limit):
    # Enumerate reduced forms once across all absolute discriminants.
    counts = [0] * (limit + 1)
    for a in range(1, isqrt(limit // 3) + 1):
        for b in range(0, a + 1):
            for c in range(a, (limit + b * b) // (4 * a) + 1):
                n = 4 * a * c - b * b
                counts[n] += 1 + int(0 < b < a < c)
    return counts


def twin_test(f, action, v):
    a, b = twins(f)
    return (not any(apoly(b, action, v)), not any(apoly(a, action, v)))


def audit_twists(brandt, orders):
    forms = class_census(45000)
    check(
        15199 % 4 == 3
        and prime(15199)
        and prime(23)
        and prime(97)
        and 23 * 97 == 2231
        and forms[15199] == 69
        and forms[2231] == 58,
        "discriminants",
    )
    fund = [n for n in range(3, 45001) if is_fund(-n)]
    for p in (47, 59, 71, 73, 97):
        b, o = brandt[p], orders[p]
        sy = Symbols(p)
        minus, more = sy.proj[-1], sy.proj[1]
        h = len(o.units)
        check(trace(minus) == h - 1 and trace(more) == h, "symbol dimensions")
        print("Manin", p, "dimensions -,+", h - 1, h, "free bottom rows", sy.free)
        # Check the joint correspondence, including the pairing of eigenvalues.
        for j in range(h + 1):

            def pencil(x, y):
                return [[a + j * c for a, c in zip(row, col)] for row, col in zip(x, y)]

            mat = pencil(sy.t[2], sy.t[3])
            full = characteristic(pencil(b[2], b[3]))
            check(
                characteristic(mat, more) == full
                and characteristic(mat, minus) == quotient(full, [-3 - 4 * j, 1]),
                "joint match",
            )
        for e in (-1, 1):
            pr = [
                [Fraction(x - e * y, 2) for x, y in zip(r, s)] for r, s in zip(eye(sy.n), sy.fricke)
            ]
            check(
                characteristic(sy.t[2], mm(pr, minus)) == component(b[2], b[p], e),
                "Fricke correspondence",
            )
        if p > 71:
            continue
        check(
            all(sy.fricke[i][j] == -int(i == j) for i in range(sy.n) for j in range(sy.n)),
            "untwisted Fricke",
        )
        f = characteristic(sy.t[2], minus)
        tests = {
            47: [1, -7, -15199, -32959, -35583],
            59: [1, -19, -20, -359, 5, -23, 97, -2231, -25271],
            71: [1, -119, -287],
        }[p]
        for d in tests:
            v = sy.winding(d)
            chi = kronecker(d, p)
            check(chi % p == pow(d, (p - 1) // 2, p), "Legendre check")
            eps = chi * (1 if d > 0 else -1)
            check((eps == -1) == (d in (-23, 97)), "twist sign")
            check(
                (not any(v)) == (d in (-15199, -32959, -35583, -23, 97, -2231, -25271)),
                "winding vanishing",
            )
            print(
                "  D",
                d,
                "local",
                chi,
                "epsilon",
                eps,
                "relative coordinates",
                ",".join(map(str, v)),
            )
            if p == 71:
                z = twin_test(f, tr(sy.t[2]), v)
                check(z == (d == -119, d == -287), "Manin twin projection")
                print("  zero on (a,b)", z)
        limit = 1499 if p == 71 else 45000
        counts = o.gross(limit)
        vanish = []
        candidates = []
        first, second = [], []
        inert = [n for n in fund if n <= limit and kronecker(-n, p) == -1]
        for n in inert:
            # Number of embeddings per unit orbit. At -3 and -4 the
            # stabilizer has order six and four respectively.
            stabilizer = {3: 6, 4: 4}.get(n, 2)
            e = [exact(stabilizer * r, u) for r, u in zip(counts[n], o.units)]
            check(sum(e) == 2 * forms[n] and all(x % 2 == 0 for x in e), "optimal embeddings")
            if n in (15199, 2231, 119, 287) and -n in tests:
                print("  Gross", -n, "h", forms[n], "theta", counts[n], "e", e)
            if p == 71:
                z = twin_test(f, tr(b[2]), apoly([-3, 1], tr(b[2]), e))
                check(not all(z), "unexpected full twin annihilation")
                if z[0]:
                    first.append(-n)
                if z[1]:
                    second.append(-n)
            else:
                if forms[n] % sum(o.weights) == 0:
                    candidates.append(n)
                if all(x * o.weights[0] == y * e[0] for x, y in zip(e, o.weights)):
                    check(n in candidates, "congruence sieve")
                    vanish.append(-n)
        if p == 71:
            check(len(inert) == 219, "inert count at 71")
            print("  inert", len(inert), "only a", first, "only b", second)
            check(first == [-119, -671, -739, -1271, -1367] and second == [-287], "twin census")
        else:
            census = (
                len(inert),
                sum(n < (10000 if p == 47 else 4000) for n in inert),
                len(candidates),
                sum(map(prime, candidates)),
            )
            check(
                census == ((6689, 1487, 187, 58) if p == 47 else (6716, 594, 119, 44)),
                "complete discriminant census",
            )
            print(
                "  total inert",
                census[0],
                "initial",
                census[1],
                "sieved",
                census[2],
                "prime",
                census[3],
                "zeros",
                vanish,
            )
            check(
                vanish == ([-15199, -32959, -35583] if p == 47 else [-2231, -25271]), "Gross census"
            )


# Binary lifts and obstruction tests.


# CSS audit. Rows and vectors are packed low coordinate first.
def cs_xor(words):
    out = 0
    for w in words:
        out ^= w
    return out


def cs_bits(w):
    while w:
        bit = w & -w
        yield bit.bit_length() - 1
        w -= bit


def cs_trans(rows, n):
    cols = [0] * n
    for i, r in enumerate(rows):
        for j in cs_bits(r):
            cols[j] |= 1 << i
    return cols


def cs_reduce(w, basis):
    while w:
        pivot = basis.get(w.bit_length())
        if pivot is None:
            break
        w ^= pivot
    return w


def cs_basis(rows):
    pivots = {}
    for w in rows:
        v = cs_reduce(w, pivots)
        if v:
            pivots[v.bit_length()] = v
    return pivots


def cs_kernel(rows, n):
    pivots = cs_basis(rows)
    result = []
    for j in range(1, n + 1):
        if j not in pivots:
            w = 1 << (j - 1)
            for k in sorted(pivots):
                if (w & pivots[k]).bit_count() & 1:
                    w |= 1 << (k - 1)
            result.append(w)
    return result


def cs_distance(detectors, checks, stop):
    # Each syndrome bucket needs only one representative. Close each
    # odd threshold before admitting new representatives for the even one.
    from itertools import combinations

    n = 2 * len(detectors)
    basis = cs_basis(checks)
    single = tuple((1 << i, s) for i, s in enumerate(cs_trans(detectors, n)))
    first = {0: 0}
    for threshold in range(1, stop + 1):
        for chosen in combinations(single, (threshold + 1) // 2):
            v = s = 0
            for bit, col in chosen:
                v |= bit
                s ^= col
            if s in first:
                z = v ^ first[s]
                if cs_reduce(z, basis):
                    check(z.bit_count() == threshold, "distance layer")
                    return z
            elif threshold % 2 == 0:
                first[s] = v
    raise ValueError("logical witness missing")


def cs_girth(rows):
    from itertools import combinations

    if any((r & s).bit_count() > 1 for r, s in combinations(rows, 2)):
        return 4
    if any(r & s and s & t and t & r and not (r & s & t) for r, s, t in combinations(rows, 3)):
        return 6
    return 8  # lower bound only, sufficient to distinguish 4 and 6


def cs_add(dims, x, y, sign=1):
    return tuple((a + sign * b) % d for a, b, d in zip(x, y, dims))


def cs_build(dims, tags):
    from itertools import product

    group = list(product(*(range(n) for n in dims)))
    idx = dict(zip(group, range(len(group))))
    m = len(group)
    return [
        cs_xor(
            1 << (j * m + idx[cs_add(dims, g, t)]) for j, shifts in enumerate(row) for t in shifts
        )
        for row in tags
        for g in group
    ]


def cs_central(h, shifts):
    return [[shifts if i == j else () for j in range(h)] for i in range(h)]


def cs_coeff(dims, base, shift):
    diag = (0,) * len(dims)
    cross = (1,) * len(dims)
    return cs_build(
        dims,
        [
            [
                ([diag, cross] if i == j else []) + ([shift] if x % 2 else [])
                for j, x in enumerate(row)
            ]
            for i, row in enumerate(base)
        ],
    )


def cs_h(A, B):
    n = len(A)
    return [x | (y << n) for x, y in zip(A, B)], [
        y | (x << n) for x, y in zip(cs_trans(A, n), cs_trans(B, n))
    ]


def cs_certify(name, dims, pair, target):
    from itertools import product

    A, B = pair
    n = len(A)
    X, Z = cs_h(A, B)
    check(not any((r & s).bit_count() % 2 for r in X for s in Z), "CSS")
    k = 2 * n - len(cs_basis(X)) - len(cs_basis(Z))
    weight = tuple(tuple(sorted({r.bit_count() for r in H})) for H in (X, Z))
    girth = tuple(cs_girth(H) for H in (X, Z))
    group = list(product(*(range(m) for m in dims)))
    inv = [group.index(tuple(-a % d for a, d in zip(g, dims))) for g in group]
    m = len(group)
    flip = [(i // m) * m + inv[i % m] for i in range(n)]

    def dual(v):
        return sum(1 << (flip[j % n] + (n if j < n else 0)) for j in cs_bits(v))

    check(all(dual(v) == Z[flip[i]] for i, v in enumerate(X)), "dual permutation")
    x = cs_distance(Z, X, target[2])
    z = dual(x)
    for v, C, D in ((x, X, Z), (z, Z, X)):
        check(cs_reduce(v, cs_basis(C)) and all((r & v).bit_count() % 2 == 0 for r in D), "logical")
    actual = (2 * n, k, x.bit_count(), z.bit_count(), weight, girth)
    expected = (*target[:3], target[2], ((target[3],),) * 2, (target[4],) * 2)
    check(actual == expected, (name, actual))
    print(
        "CSS",
        name,
        actual,
        "BPT",
        Fraction(k * x.bit_count() ** 2, 2 * n),
        "X",
        list(cs_bits(x)),
        "Z",
        list(cs_bits(z)),
    )


def cs_base(paley):
    qr = {i * i % 5 for i in range(1, 5)}

    def edge(a, b):
        i, j = a % 5, b % 5
        crosses = a // 5 != b // 5
        if paley:
            return i != j and (crosses == ((i - j) % 5 in qr))
        if crosses:
            return i == j and i < 2
        return i != j and max(i, j) >= 2

    return [sum(1 << j for j in range(10) if edge(i, j)) for i in range(10)]


def cs_poly(base, m, s):
    def lift(rows, power):
        return [
            1 << (i * m + j) ^ sum(1 << (k * m + (j + power) % m) for k in cs_bits(r))
            for i, r in enumerate(rows)
            for j in range(m)
        ]

    square = [cs_xor(base[j] for j in cs_bits(r)) for r in base]
    return lift(base, 1), lift(square, s)


def cs_obstruction():
    base = cs_base(False)
    from itertools import combinations

    square = [cs_xor(base[j] for j in cs_bits(r)) for r in base]
    check(
        all(r.bit_count() == t.bit_count() == 4 and r != t for r, t in zip(base, square)),
        "barbell column support",
    )
    check(max((v & w).bit_count() for v, w in combinations(base, 2)) == 3, "barbell intersections")
    # An overlapping pair alone need not certify a nontrivial class.
    X, Z = cs_h([1, 0], [1, 0])
    check(
        4 - len(cs_basis(X)) - len(cs_basis(Z)) == 2 and not cs_reduce(5, cs_basis(X)),
        "trivial overlap candidate",
    )
    for m in (2, 3, 4, 5, 6, 7, 8, 11):
        for s in (1, 2):
            X, Z = cs_h(*cs_poly(base, m, s))
            u = (1 << (2 * m)) | (1 << (3 * m))
            r = u | (cs_xor(u << j for j in range(s)) << (10 * m))
            t = ((1 << (2 * m)) | (1 << (4 * m))) * ((1 << m) - 1)
            check(
                r.bit_count() == 2 * (s + 1)
                and (r & t).bit_count() == 1
                and all((v & r).bit_count() % 2 == 0 for v in Z)
                and all((v & t).bit_count() % 2 == 0 for v in X),
                "twin pairing",
            )
            if m <= 8:
                expected = 4 if s == 1 else (2 if m == 2 else 4 if m <= 4 else 6)
                check(cs_distance(Z, X, 6).bit_count() == expected, "small barbell")
    print("barbell m=2..8 exact dX, shift 1 always 4, shift 2 = 2,4,4,6,6,6,6")
    check(
        all(
            (r ^ (1 << i)) != (t ^ (1 << j))
            for i, r in enumerate(cs_base(True))
            for j, t in enumerate(cs_base(True))
            if i < j
        ),
        "Paley true twins",
    )


def cs_clauses(dims, tags, triple):
    def diffs(s, t, same):
        return [cs_add(dims, a, b, -1) for a in s for b in t if not same or a != b]

    delta = diffs(triple, triple, True)
    plain = cross = True
    for i, line in enumerate(tags):
        for j in range(i + 1):
            witness = [d for s, t in zip(line, tags[j]) for d in diffs(s, t, i == j)]
            plain &= len(witness) == len(set(witness))
            if i == j:
                cross &= set(delta).isdisjoint(witness)
    return plain, len(set(delta)) == 6, cross


def cs_girth_tests():
    from itertools import product, combinations

    tests = set()
    total = 0
    for dims in ((6,), (7,), (8,), (9,), (2, 4)):
        G = list(product(*(range(n) for n in dims)))
        exists = False
        for a, b in combinations(G[1:], 2):
            shifts = [G[0], a, b]
            B = cs_build(dims, [[shifts]])
            for c in G[1:]:
                tags = [[[G[0], c]]]
                passes = cs_clauses(dims, tags, shifts)
                tests.add(passes)
                X, _ = cs_h(cs_build(dims, tags), B)
                check(all(passes) == (cs_girth(X) >= 6), "girth equivalence")
                exists |= all(passes)
                total += 1
        check(exists == (dims == (9,)), "two-edge minimum group size")
    check(all(tuple(j != i for j in range(3)) in tests for i in range(3)), "each clause necessary")
    # Zero differences for unequal base rows must be included.
    tri = [(0,), (1,), (3,)]
    tags = [[[(0,)]] * 2 for _ in range(2)]
    check(cs_clauses((7,), tags, tri) == (False, True, True), "zero diff")
    # Equal shifts presented twice cancel before applying the criterion.
    twice = [[[(0,), (0,)]]]
    X, _ = cs_h(cs_build((7,), twice), cs_build((7,), [[tri]]))
    check(cs_girth(X) == 6, "cancellation")
    print("central girth comparisons", total, "smallest with multi-edge", 9)


def cs_spectrum(rows):
    from collections import Counter

    n = len(rows)
    basis = cs_kernel(rows, n)
    spectrum = Counter()
    minimum_words = []
    low = n + 1
    for i in range(1, 1 << len(basis)):
        v = cs_xor(basis[j] for j in cs_bits(i))
        wt = v.bit_count()
        spectrum[wt] += 1
        if wt < low:
            low = wt
            minimum_words = []
        if wt == low:
            minimum_words.append(v)
    return len(basis), len(cs_basis(minimum_words)), sorted(spectrum.items())


def cs_scalar_cases(brandt):
    # Only shifts are prescribed. Assign in the upper triangle of the
    # lexicographically largest simultaneous permutation of each matrix.
    from itertools import permutations

    cases = [
        (37, 4, (1, 3), (2, 3), 8, [(2, 1), (1, 2), (1, 1), (0, 0), (0, 3)]),
        (37, 5, (1, 2), (2, 0), 10, [(2, 1), (1, 4), (1, 0), (2, 3), (2, 4)]),
        (37, 8, (1, 1), (2, 4), 16, [(1, 6), (1, 7), (0, 1), (1, 4), (1, 2)]),
        (
            61,
            5,
            (0, 1),
            (1, 3),
            8,
            [(1, 0), (0, 0), (0, 3), (1, 0), (1, 4), (0, 1), (1, 4), (0, 2), (0, 4)],
        ),
        (
            73,
            4,
            (1, 3),
            (2, 3),
            8,
            [(1, 3), (1, 0), (0, 1), (1, 3), (2, 2), (0, 2), (2, 0), (2, 1), (0, 3), (2, 1)],
        ),
        (
            97,
            4,
            (1, 1),
            (2, 1),
            8,
            [
                (0, 2),
                (0, 1),
                (1, 1),
                (0, 2),
                (0, 0),
                (1, 0),
                (2, 3),
                (1, 0),
                (1, 0),
                (2, 1),
                (2, 0),
                (0, 2),
                (2, 0),
            ],
        ),
    ]
    for p, m, a, b, d, shifts in cases:
        base = brandt[p][2]
        h = len(base)
        canon = max([[base[i][j] for j in pi] for i in pi] for pi in permutations(range(h)))
        dims = (3, m)
        tri = [(0, 0), a, b]
        T = cs_trans(cs_build(dims, [[tri]]), 3 * m)
        v, r, counts = cs_spectrum(T)
        check(v == r and counts[0][0] == d, "minimum spanning")
        tags = [[None] * h for _ in range(h)]
        pos = 0
        for i in range(h):
            for j in range(i, h):
                tags[i][j] = tags[j][i] = shifts[pos : pos + canon[i][j]]
                pos += canon[i][j]
        check(pos == len(shifts) and all(cs_clauses(dims, tags, tri)), "central tags")
        X, Z = cs_h(cs_build(dims, tags), cs_build(dims, cs_central(h, tri)))
        basis = cs_basis(X)
        k = 2 * len(X) - len(basis) - len(cs_basis(Z))
        check(
            k == (4 if p == 37 else 8)
            and all(t.bit_count() == 6 for t in X + Z)
            and cs_girth(X) == cs_girth(Z) == 6
            and not any((x & z).bit_count() % 2 for x in X for z in Z),
            "central family",
        )
        candidates = (word << (3 * m * i) for i in range(h) for word in cs_kernel(T, 3 * m))
        witness = next(w for w in candidates if cs_reduce(w, basis))
        check(
            witness.bit_count() == d and all((z & witness).bit_count() % 2 == 0 for z in Z),
            "surviving scalar",
        )
        if p == 37:
            check(
                all(not cs_reduce(c, basis) for c in cs_kernel(T, 3 * m)),
                "loop single-block candidates are boundaries",
            )
        print(
            "central",
            p,
            dims,
            "k",
            k,
            "scalar nullity, min-rank, histogram",
            v,
            r,
            counts,
            "survivor",
            list(cs_bits(witness)),
        )


def cs_loop_order(B):
    nodes = sorted(range(len(B)), key=lambda i: -B[i][i])
    check(len(nodes) == 3 and B[nodes[0]][nodes[0]] == 1, "loop vertex")
    return [[B[i][j] for j in nodes] for i in nodes]


def cs_scalar_counterexample(B37):
    # Compress the full product using the two odd periods. See the
    # accompanying proof for the support lower bound on the long cycle.
    from collections import Counter
    from math import gcd
    from itertools import permutations, product

    n, t = 219, 107
    shifts = [(0, 0), (1, 0), (65, 0)]
    tags = [
        [[(0, 0)] if z == 1 else [(3, 0), (0, 1)] if z == 2 else [] for z in row] for row in B37
    ]
    check(all(cs_clauses((n, t), tags, shifts)), "counterexample girth")
    # Formal polynomial coefficient parity, without reducing exponents.
    det = Counter()
    for pi in permutations(range(3)):
        for factors in product(*(tags[i][pi[i]] for i in range(3))):
            det[tuple(map(sum, zip(*factors)))] += 1
    check({e for e in det if det[e] % 2} == {(6, 0), (0, 2)}, "determinant")
    for j in range(3):
        expected = {(3, 0), (0, 1)} if j else set()
        check(set(tags[1][j]) ^ set(tags[2][j]) == expected, "projected row")
    check(gcd(n, 3 * t) == 3 and n * t % 2 == 1, "common roots")
    check({a % 3 for a, _ in shifts} == {0, 1, 2}, "primitive cube roots")
    # The specialized operator at a common zero is binary.
    P = [sum(1 << j for j, cell in enumerate(row) if len(cell) == 1) for row in tags]
    check(cs_kernel(P, 3) == [6] and cs_trans(P, 3) == P, "residual kernel")
    B = cs_trans(cs_build((n,), [[[(a,) for a, _ in shifts]]]), n)
    U = cs_kernel(B, n)
    hist = [Counter(), Counter()]
    for i in range(1, 1 << len(U)):
        v = cs_xor(U[j] for j in cs_bits(i))
        check(not any((v & b).bit_count() % 2 for b in B), "kernel enumeration")
        omega = cs_xor((1, 2, 3)[j % 3] for j in cs_bits(v))
        hist[int(bool(omega))][v.bit_count()] += 1
    d0, d1 = map(min, hist)
    check(sum(sum(c.values()) for c in hist) == (1 << len(U)) - 1, "word census")
    check(len(U) == 11 and (d0, d1) == (84, 106) and d1 < t, "scalar gap")
    k = (gcd(n, 3 * t) - 1) * (6 - 2 * len(cs_basis(P)))
    check(k == 4, "two residual components")
    print(
        "central B37 counterexample",
        6 * n * t,
        "k",
        k,
        "scalar",
        d0,
        "CSS",
        d1,
        [sorted(c.items()) for c in hist],
    )


def audit_css(brandt):
    B = cs_loop_order(brandt[37][2])
    at_nine = [[[(0,)] if c == 1 else [(1,), (5,)] if c == 2 else [] for c in row] for row in B]
    T9 = [(0,), (1,), (3,)]
    X9, Z9 = cs_h(cs_build((9,), at_nine), cs_build((9,), cs_central(3, T9)))
    check(
        all(cs_clauses((9,), at_nine, T9)) and cs_girth(X9) == cs_girth(Z9) == 6,
        "sharp group order",
    )
    D = (3, 4)
    tri = [(0, 0), (1, 3), (2, 3)]

    # Tag the derived loop, the two single spokes and the double edge.
    def shifts(i, j):
        if i == 0:
            return [((2, 1), (1, 2), (1, 1))[j]]
        return [] if i == j else [(0, 0), (0, 3)]

    tags = [[shifts(min(i, j), max(i, j)) for j in range(3)] for i in range(3)]
    check([[len(s) for s in row] for row in tags] == B, "edge multiplicities")
    check(all(cs_clauses(D, tags, tri)), "B37 girth clauses")
    cs_certify("B37", D, (cs_build(D, tags), cs_build(D, cs_central(3, tri))), (72, 4, 8, 6, 6))
    D = (2, 3)
    cs_certify(
        "B73",
        D,
        (cs_coeff(D, brandt[73][2], (1, 0)), cs_coeff(D, brandt[73][3], (0, 1))),
        (72, 8, 8, 9, 4),
    )
    D = (6, 6)
    support = [(3, 0), (0, 1), (0, 2)]
    cs_certify(
        "IBM",
        D,
        (cs_build(D, [[support]]), cs_build(D, [[[(j, i) for i, j in support]]])),
        (72, 12, 6, 6, 6),
    )
    cs_certify("P5", (3,), cs_poly(cs_base(True), 3, 2), (60, 8, 6, 10, 4))
    cs_certify("bar", (3,), cs_poly(cs_base(False), 3, 2), (60, 12, 4, 10, 4))
    cs_girth_tests()
    cs_obstruction()
    cs_scalar_cases(brandt)
    cs_scalar_counterexample(B)


# Compact CFI and three-variable relation terms.


def cf_pair(n, edges):
    """Two lifts of the same base. The bit of port j occupies position j."""
    ports = [0] * n
    for i, j in edges:
        ports[i] |= 1 << j
        ports[j] |= 1 << i
    states = []
    for i, mask in enumerate(ports):
        subset = 0
        while True:
            if subset.bit_count() % 2 == 0:
                states.append((i, subset))
            if subset == mask:
                break
            subset = (subset - mask) & mask
    lifts = []
    for twist in (0, 1):
        rows = []
        for i, s in states:
            row = 0
            for k, (j, t) in enumerate(states):
                if (ports[i] >> j) & 1:
                    flip = twist if (min(i, j), max(i, j)) == edges[0] else 0
                    if (((s >> j) ^ (t >> i)) & 1) == flip:
                        row |= 1 << k
            rows.append(row)
        lifts.append(rows)
    return states, lifts


def cf_refine(lifts, pins=(), identity=True):
    """Refine jointly with the SET of colors through all intermediate vertices."""
    size = len(lifts[0])
    initial = [
        [
            [(row >> j & 1) + (2 if i == j and identity else 0) for j in range(size)]
            for i, row in enumerate(a)
        ]
        for a in lifts
    ]
    for k, x in enumerate(pins):
        for matrix in initial:
            matrix[x][x] |= 4 << k
    # The initial labels are common to both structures for these pin choices.
    pair = initial
    last = 0
    while True:
        palette = {}
        fresh = []
        totals = []
        for matrix in pair:
            cols = tuple(zip(*matrix))
            new = []
            for row in matrix:
                updated = []
                for old, col in zip(row, cols):
                    signature = (old, frozenset(zip(row, col)))
                    updated.append(palette.setdefault(signature, len(palette)))
                new.append(updated)
            fresh.append(new)
            totals.append(len(set().union(*new)))
        if len(palette) > min(totals) or len(palette) == last:
            return len(palette) == min(totals), tuple(totals)
        last, pair = len(palette), fresh


def cf_widths(n, edges):
    """Exact treewidth for each induced subgraph by minimizing over fill orders."""
    from functools import lru_cache
    from itertools import combinations

    rows = [0] * n
    for x, y in edges:
        rows[x] |= 1 << y
        rows[y] |= 1 << x

    @lru_cache(None)
    def opt(g):
        if not any(g):
            return 0
        candidates = []
        for i, mask in enumerate(g):
            if mask:
                reduced = tuple(
                    ((r | mask) & ~(1 << i) & ~(1 << j) if r & (1 << i) else (0 if i == j else r))
                    for j, r in enumerate(g)
                )
                candidates.append(max(mask.bit_count(), opt(reduced)))
        return min(candidates)

    def width(removed):
        gone = sum(1 << i for i in removed)
        return opt(tuple(0 if gone & (1 << j) else row & ~gone for j, row in enumerate(rows)))

    answer = []
    for bound in [2, 1]:
        answer.append(
            next(t for t in range(n) if any(width(s) <= bound for s in combinations(range(n), t)))
        )
    return (width(()), *answer), width


def cf_bits(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length() - 1
        mask -= bit


def cf_union(rows, mask):
    joined = 0
    for i in cf_bits(mask):
        joined |= rows[i]
    return joined


def cf_cliques(a, k):
    """Evaluate the clique-gated triangle formula for every clique through 0."""

    def extend(candidates, common, left):
        if left == 0:
            yield common
        else:
            while candidates:
                step = candidates & -candidates
                candidates ^= step
                nbr = a[step.bit_length() - 1]
                yield from extend(candidates & nbr, common & nbr, left - 1)

    for common in extend(a[0], a[0], k - 1):
        check(common.bit_count() == 6, "size of final common neighborhood")
        hits = 0
        for i in cf_bits(common):
            nbr = common & a[i]
            check(nbr.bit_count() == 2, "residue degree")
            hits += (nbr & cf_union(a, nbr)).bit_count()
        yield hits


def cf_witness(name, a, i, j):
    """Evaluate the three formulas using masks for diagonals and path endpoints."""
    u = a[i]
    if name == "K33":
        sphere = cf_union(a, u) & ~u & ~(1 << i)
        return sum(
            1 for x in cf_bits(sphere) for y in cf_bits(sphere) if x != y and (a[x] ^ a[y]) & u == 0
        )
    v = a[j]
    if name == "cube":
        if i == j or u & v or (u >> j) & 1:
            return 0
        area = u | v
        opposite = [0] * len(a)
        for x in cf_bits(area):
            second = cf_union(a, a[x] & area) & area & ~(1 << x)
            opposite[x] = cf_union(a, second) & area & ~a[x]
        return sum((cf_union(opposite, opposite[x]) & ~(1 << x)).bit_count() for x in cf_bits(area))
    shared = u & v
    left, right = u & ~v, v & ~u
    if i == j or (u >> j) & 1 or not shared or not cf_union(a, left) & right:
        return (0, 0)
    free = ~((1 << i) | (1 << j) | u | v)
    q = cf_union(a, shared) & free
    r = cf_union(a, left) & cf_union(a, right) & free
    full = drop = 0
    for x in cf_bits(r):
        paths = r & ~(1 << x)
        for first, second in [(left, right), (right, left)]:
            paths &= cf_union(a, cf_union(a, a[x] & first) & second)
        drop += paths.bit_count()
        full += (paths & cf_union(a, a[x] & q)).bit_count()
    return full, drop


def audit_cfi():
    from itertools import combinations, product
    from collections import Counter

    def complete(t):
        return list(combinations(range(t), 2))

    def bipartite(t):
        return list(product(range(t), range(t, t + 3)))

    def cubes():
        return [(i, j) for i, j in complete(8) if (i ^ j).bit_count() == 1]

    pairs = [set(z) for z in complete(5)]
    pet = [(i, j) for i, j in complete(10) if pairs[i].isdisjoint(pairs[j])]
    cases = [
        ("K23", 5, bipartite(2), (2, 0, 1)),
        ("K33", 6, bipartite(3), (3, 1, 2)),
        ("cube", 8, cubes(), (3, 2, 3)),
        ("Pet", 10, pet, (4, 2, 3)),
    ]
    cases += [("K" + str(m), m, complete(m), (m - 1, m - 3, m - 2)) for m in range(4, 8)]
    for name, n, edges, target in cases:
        profile, width = cf_widths(n, edges)
        check(profile == target, "treewidth, modifier, feedback set")
        states, lifts = cf_pair(n, edges)
        size = len(states)
        print("CFI", name, "tw,mod,fvs", profile, "lift", size)
        if name == "K23":
            check(not cf_refine(lifts, (), False)[0], "K23 joint separation")
            check([cf_refine([g], (), False)[1][0] for g in lifts] == [9, 5], "K23 no diagonal")
            check([cf_refine([g])[1][0] for g in lifts] == [10, 5], "K23 with diagonal")
            for b, a in enumerate(lifts):
                square = [cf_union(a, u) for u in a]
                full = [x for x, u in enumerate(square) if not cf_union(square, u) & ~u]
                check(len(full) == 8 * (1 - b), "K23 fourth powers")
            print("  K23 stable counts (9,5) with equality (10,5)")
            continue
        for a in lifts:
            check(
                len(set(a)) == size and len({u.bit_count() for u in a}) == 1,
                "strictly distinct regular rows for equality term",
            )
        if name in ("K33", "cube", "Pet"):
            pins = () if name == "K33" else (0,)
            tie, cells = cf_refine(lifts, pins)
            check(tie, "blind short pin profile")
            values = []
            for a in lifts:
                rows = [
                    Counter(cf_witness(name, a, i, j) for j in (range(size) if pins else [i]))
                    for i in range(size)
                ]
                check(all(row == rows[0] for row in rows), "all first pins")
                values.append(rows[0])
            print("  blind", cells, "short terms", *[sorted(r.items()) for r in values])
            if name == "K33":
                check(values == [{8: 1}, {0: 1}], "K33 twins")
            if name == "cube":
                check(values == [{0: 32}, {0: 28, 12: 4}], "cube cycles")
                check(cells == (24, 24), "cube cells")
                # A four-variable formula which re-binds the unused name.
                for b, a in enumerate(lifts):
                    hits = 0
                    for four in combinations(a, 4):
                        if all(x & y for x, y in combinations(four, 2)):
                            triples = sum(bool(x & y & z) for x, y, z in combinations(four, 3))
                            hits += triples == 1
                    check(hits == 256 * b, "mobile four-variable cube")
                print("  FO4 with variable reuse separates cube")
                for i, (x, _) in enumerate(states):
                    for j, (y, _) in enumerate(states):
                        check(
                            bool(cf_witness(name, lifts[1], i, j)) == (x ^ y == 7),
                            "only antipodal base sites fire",
                        )
            if name == "Pet":
                check(
                    values == [{(0, 0): 16, (8, 8): 24}, {(0, 0): 16, (0, 8): 24}], "Petersen paths"
                )
                check(
                    all(width((i, j)) == (3 if (i, j) in edges else 2) for i, j in complete(n)),
                    "Petersen pin sites",
                )
                for b, a in enumerate(lifts):
                    for i, (x, _) in enumerate(states):
                        for j, (y, _) in enumerate(states):
                            live, weakened = cf_witness(name, a, i, j)
                            good = x != y and not pairs[x].isdisjoint(pairs[y])
                            check(
                                weakened == 8 * good and live == (1 - b) * weakened,
                                "Petersen nonadjacent sites",
                            )
                neighbor = next(j for j in cf_bits(lifts[0][0]) if states[j][0] != edges[0][1])
                check(
                    cf_refine(lifts, (0, neighbor)) == (True, (172, 172)), "Petersen adjacent tie"
                )
                print("  adjacent tie 172,172")
        else:
            check(size == n * (1 << (n - 2)), "clique lift size")
            for b, a in enumerate(lifts):
                counts = Counter(cf_cliques(a, n - 3))
                check(set(counts) == {12 * (1 - b)}, "clique term")
                print("  through first pin", b, sorted(counts.items()))
            if n <= 5:
                check(cf_refine(lifts, tuple(range(n - 4)))[0], "clique lower")
            if n == 6:
                for label, pred, expected in [
                    ("coincident", lambda i, s: i == 0 and s == 0, 50),
                    ("same-2", lambda i, s: i == 0 and s.bit_count() == 2, 184),
                    ("same-4", lambda i, s: i == 0 and s.bit_count() == 4, 135),
                    ("cross-edge", lambda i, s: i == 2 and not s & 1, 332),
                    ("cross-nonedge", lambda i, s: i == 2 and s & 1, 332),
                ]:
                    x = next(j for j, state in enumerate(states) if pred(*state))
                    check(
                        cf_refine(lifts, (0, x)) == (True, (expected, expected)),
                        "two constants on K6",
                    )
                    print("  K6 tied", label, expected)
    for n, edges, target in [
        (6, complete(3) + [(i + 3, j + 3) for i, j in complete(3)] + [(2, 3)], (2, 0, 2)),
        (6, [(i, i + 1) for i in range(5)] + [(0, 5)], (2, 0, 1)),
        (6, [(4, 5)] + complete(4), (3, 1, 2)),
    ]:
        check(cf_widths(n, edges)[0] == target, "base control width")
        _, lifts = cf_pair(n, edges)
        check(not cf_refine(lifts, (), False)[0], "unpinned NOR separates")
        if target[1]:
            check([a.count(0) for a in lifts] == [0, 2], "disconnected witness")
    print("CFI controls: bridged triangles, C6, and K4 disjoint K2 all k=0")
    # A second failure on a regular, disconnected, minimum-degree-three base.
    edges = complete(4) + [(i + 4, j + 4) for i, j in pet]
    _, lifts = cf_pair(14, edges)
    check(cf_refine(lifts, (), False) == (True, (10, 10)), "cubic unpinned tie")
    for b, a in enumerate(lifts):
        check(all(u.bit_count() == 6 for u in a) and len(set(a)) == len(a), "cubic control lift")
        hits = Counter(
            sum((a[x] & u & cf_union(a, a[x] & u)).bit_count() for x in cf_bits(u)) for u in a
        )
        check(hits == ({0: 56} if b else {0: 40, 12: 16}), "cubic K4 witness")
    print("CFI cubic K4 disjoint Petersen: k=1, mod=3")
    # Three tetrahedra joined in a path at designated hubs.
    edges = [(4 * i + j, 4 * i + k) for i in range(3) for j, k in complete(4)]
    edges.extend((4 * i, 4 * i + 4) for i in range(2))
    states, lifts = cf_pair(12, edges)
    for b, a in enumerate(lifts):
        internal = [u & cf_union(a, u) for u in a]
        bridges = [u & ~v for u, v in zip(a, internal)]
        viable = [any(a[x] & u & cf_union(a, a[x] & u) for x in cf_bits(u)) for u in a]
        count = 0
        for i, links in enumerate(bridges):
            if viable[i]:
                for j in cf_bits(links):
                    for k in cf_bits(links):
                        if viable[j] and viable[k] and not internal[j] & internal[k]:
                            check(
                                {states[l][0] for l in (i, j, k)} == {0, 4, 8},
                                "local injectivity of projected tree",
                            )
                            count += 1
        check(count == 128 * (1 - b), "three bridged K4 blocks")
    print("CFI path of three K4 blocks: k=3, tw=3, tuples 128 vs 0")


# Boundary identities and exact conference graph enumeration.


# Robin precision and conference lifts. Polynomial monomials carry (deg_q, deg_N).
class rb_Poly(dict):
    def __add__(self, other):
        out = rb_Poly(self)
        for key, value in rb_lift(other).items():
            out[key] = out.get(key, 0) + value
            if not out[key]:
                del out[key]
        return out

    __radd__ = __add__

    def __mul__(self, other):
        out = rb_Poly()
        for (a, b), x in self.items():
            for (c, d), y in rb_lift(other).items():
                key = (a + c, b + d)
                out[key] = out.get(key, 0) + x * y
                if not out[key]:
                    del out[key]
        return out

    __rmul__ = __mul__

    def __neg__(self):
        return self * (-1)

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __pow__(self, exponent):
        out = rb_lift(1)
        for _ in range(exponent):
            out = out * self
        return out


def rb_lift(x):
    if isinstance(x, rb_Poly):
        return x
    return rb_Poly({(0, 0): x}) if x else rb_Poly()


def rb_symbolic():
    q, n = rb_Poly({(1, 0): 1}), rb_Poly({(0, 1): 1})
    a, b = q - 1, q + 1
    den = a * n + b
    # q(M+sI) has interior, end and singleton diagonals:
    d, e, f = 2 * q + a * a, 2 * q - 1 + a * a, 2 * q - 2 + a * a
    t = q * q - 1
    # K nearest-neighbor ratios q and its reciprocal off the diagonal.
    # Also check the Fourier coefficient and the affine precision shift.
    laws = [
        d - t - 2,
        e - t - 1,
        f - t,
        d - q * q - 1,
        e - q * q,
        2 * q - q * q - 1 + a * a,
        a * t - b * a * a,
    ]
    # Linear fundamental solutions with Robin ghosts and unit source.
    left = q + a * n
    laws += [
        q * (q - a) - q,
        a * (2 * q + a * (n - 1)) - a * den,
        (left + a) + (left - a) - 2 * left,
    ]
    # Polynomial moment identities with denominators cleared. h0,h1 are
    # numerators of the constant and linear terms in the Poisson solutions.
    h0 = q * (n + 1) ** 2 - (n - 1) ** 2
    h1 = q * (n + 1) ** 3 - (n - 1) ** 3
    laws += [
        q * (h0 - a * (n + 1) ** 2) - (h0 - a * (n - 1) ** 2),
        q * (n + 1) * (h1 - den * (n + 1) ** 2) - (n - 1) * (h1 - den * (n - 1) ** 2),
    ]
    s2 = n * (n * n - 1) * Fraction(1, 12)
    s4 = s2 * (3 * n * n - 7) * Fraction(1, 20)
    tt_num = n * (a * a * n * n + 3 * t * n + 2 * (q * q + 4 * q + 1))
    odd_num = (
        n
        * (n * n - 1)
        * (
            a**3 * n**3
            + 6 * a * a * b * n**2
            + a * (11 * q * q + 38 * q + 11) * n
            + 6 * b * (q * q + 8 * q + 1)
        )
    )
    laws += [
        12 * (q * n + a * n * h0 * Fraction(1, 8) - a * a * s2 * Fraction(1, 2)) - tt_num,
        720 * (q * den * s2 + a * a * (h1 * s2 * Fraction(1, 24) - den * s4 * Fraction(1, 6)))
        - odd_num,
    ]
    check(all(not law for law in laws), "Robin polynomial residual")
    return len(laws)


def rb_kernel(n, q):
    r = Fraction(1, q)
    v = [r**i for i in range(n)]
    a = q - 1
    den = a * n + q + 1

    def entry(i, j):
        l, h = min(i, j), max(i, j)
        return Fraction((q + a * l) * (q + a * (n - 1 - h)), a * den)

    def ident(i, j):
        return int(i == j)

    grid = range(n)
    m = [
        [
            2 * ident(i, j) - int(abs(i - j) == 1) - r * (int(i == j == 0) + int(i == j == n - 1))
            for j in grid
        ]
        for i in grid
    ]
    k = [[v[abs(i - j)] for j in grid] for i in grid]
    g = [[1 if i == j else -Fraction(a, 2) * v[abs(i - j)] for j in grid] for i in grid]
    mi = [[entry(i, j) for j in grid] for i in grid]
    gi = [[Fraction(2, q + 1) * (ident(i, j) + a * a * r * mi[i][j]) for j in grid] for i in grid]
    for i in grid:
        for j in grid:
            near = range(max(i - 1, 0), min(n, i + 2))
            mk = sum(m[i][l] * k[l][j] for l in near)
            check(mk + r * a * a * k[i][j] == (q - r) * ident(i, j), "precision")
            check(sum(m[i][l] * mi[l][j] for l in near) == ident(i, j), "Green")
            bare = Fraction((1 + min(i, j)) * (n - max(i, j)), n + 1)
            update = Fraction(1, 2 * a) + Fraction(
                (n - 1 - 2 * i) * (n - 1 - 2 * j), 2 * (n + 1) * den
            )
            check(bare + update == mi[i][j], "two Robin endpoints")
            check(sum(g[i][l] * gi[l][j] for l in grid) == ident(i, j), "inverse KM")
    # Independent second-kind Gram reconstruction by summing Fourier moments.
    coeff = [1]
    for i in range(1, 2 * n):
        coeff.append(coeff[-1] - a * r**i)
    # U-polynomial parity-block Gram correction, checked after scaling.
    for power in (1, 2):
        nu = r**power
        for i in grid:
            for j in grid:
                u = k[i][j] - nu * v[i] * v[j]
                moment = sum(coeff[abs(i - j) + t] for t in range(2 * min(i, j) + power))
                check(a * moment == q * u, "second-kind Fourier sum")
                w = sum(
                    (m[i][l] + r * a * a * ident(i, l)) * (k[l][j] - nu * v[l] * v[j])
                    for l in range(max(i - 1, 0), min(n, i + 2))
                )
                check(
                    (1 - nu) * w + (q - r) * nu * ident(i, 0) * u
                    == (q - r) * (1 - nu) * ident(i, j),
                    "rank-one correction",
                )
    check(
        (n == 1) == all((int(i == 0) - int(j == 0)) * k[i][j] == 0 for i in grid for j in grid),
        "single endpoint error",
    )
    # Removing the endpoint correction commutes only in the two small sizes.
    check(
        (n <= 2)
        == all(
            (int(i in (0, n - 1)) - int(j in (0, n - 1))) * k[i][j] == 0 for i in grid for j in grid
        ),
        "endpoint test",
    )
    tt = sum(map(sum, gi))
    tu = sum(i * sum(gi[i]) for i in grid)
    uu = sum(i * j * gi[i][j] for i in grid for j in grid)
    check(2 * tu == (n - 1) * tt, "reflection")
    check(
        6 * q * (q + 1) * tt == n * (a * a * n * n + 3 * (q * q - 1) * n + 2 * (q * q + 4 * q + 1)),
        "TT",
    )
    odd = uu - tu * tu * Fraction(1, tt)
    check(
        360 * q * (q + 1) * den * odd
        == n
        * (n * n - 1)
        * (
            a**3 * n**3
            + 6 * a * a * (q + 1) * n * n
            + a * (11 * q * q + 38 * q + 11) * n
            + 6 * (q + 1) * (q * q + 8 * q + 1)
        ),
        "odd",
    )


def rb_latin():
    # Every 4-clique extends. Recover the three parallel classes in the proof
    # by running over all reduced Latin squares, retaining duplicates safely.
    from itertools import permutations

    def extend(square):
        i = len(square)
        if i == 5:
            yield [
                [
                    0
                    if x == y
                    else -1
                    if x // 5 == y // 5
                    or x % 5 == y % 5
                    or square[x // 5][x % 5] == square[y // 5][y % 5]
                    else 1
                    for y in range(25)
                ]
                + [1]
                for x in range(25)
            ] + [[1] * 25 + [0]]
            return
        for row in permutations(range(5)):
            if row[0] == i and all(a != b for r in square for a, b in zip(r, row)):
                yield from extend(square + [row])

    yield from extend([tuple(range(5))])


def rb_unextended(single):
    # Conference matrix with positive 5-core that has no positive extension.
    # External rows have one or two negative entries on the core.
    from itertools import combinations, permutations
    from collections import defaultdict

    core = range(5)
    tr = range(3)
    vs = range(18)
    freq = [single.count(j) for j in core]
    pairs = [(x, y) for x, y in combinations(core, 2) for _ in range(3 - freq[x] - freq[y])]
    incidence = [sum(1 << i for i, p in enumerate(pairs) if j in p) for j in core]

    # Single rows are mutually negative. Enumerate their positive supports.
    choices = []
    for subset in combinations(vs, 6):
        s = sum(1 << i for i in subset)
        if all((s & mask).bit_count() == 3 - n for mask, n in zip(incidence, freq)):
            choices.append(s)
    actions = []
    for f in permutations(core):
        if all(freq[f[j]] == freq[j] for j in core):
            for g in permutations(tr):
                if all(f[single[g[j]]] == single[j] for j in tr):
                    actions.append((f, g))
    seen = set()

    def triples(rows):
        k = len(rows)
        if k == 3:
            key = tuple(
                sorted((u, v, *(r >> i & 1 for r in rows)) for i, (u, v) in enumerate(pairs))
            )
            if key in seen:
                return
            for f, g in actions:
                seen.add(
                    tuple(
                        sorted(
                            (*sorted((f[u], f[v])), *(bits[j] for j in g)) for u, v, *bits in key
                        )
                    )
                )
            yield rows
            return
        ties = [
            i - 1
            for i in range(1, 18)
            if pairs[i] == pairs[i - 1] and all((r >> (i - 1)) & 3 in (0, 3) for r in rows)
        ]
        for s in choices:
            if all((s & r).bit_count() == int(single[k] != z) for r, z in zip(rows, single)):
                if all((s >> i) & 3 != 2 for i in ties):
                    yield from triples(rows + [s])

    # The 18 double rows have at most four possible weights in this block.
    pools = defaultdict(list)
    for k in range(4):
        for subset in combinations(vs, 11 - 3 * k):
            mask = sum(1 << i for i in subset)
            pools[tuple((a & mask).bit_count() for a in incidence)].append(mask)

    def sign(s, j):
        return 2 * (s >> j & 1) - 1

    def matrix(rows, flags, selected):
        b = [[1 - 2 * int(j in p) for j in core] for p in [(t,) for t in single] + pairs]
        ans = [[int(j != i) for j in core] + [r[i] for r in b] for i in core]
        for j in tr:
            ans.append(b[j] + [-int(j != t) for t in tr] + [sign(rows[j], i) for i in vs])
        for i in vs:
            ans.append(
                b[i + 3]
                + [sign(flags[i], t) for t in tr]
                + [sign(selected[i], j) if j != i else 0 for j in vs]
            )
        return ans

    shared = [[len(set(p) & set(t)) for t in pairs] for p in pairs]
    for rows in triples([]):
        flags = [sum(((r >> i) & 1) << j for j, r in enumerate(rows)) for i in vs]
        weight = [s.bit_count() for s in flags]
        initial = []
        for i in sorted(vs, key=lambda j: -weight[j]):
            f, k = flags[i], weight[i]
            profile = tuple(
                5 - k - freq[j] - sum((f >> z) & 1 for z, t in enumerate(single) if t == j)
                for j in core
            )
            common = [4 - k - int(t in pairs[i]) - ((f >> j) & 1) for j, t in enumerate(single)]
            options = [
                s
                for s in pools[profile]
                if not (s >> i & 1) and all((s & r).bit_count() == d for r, d in zip(rows, common))
            ]
            if not options:
                break
            initial.append((i, options))
        if len(initial) < 18:
            continue
        selected = [0] * 18

        def solve(pending):
            if not pending:
                yield matrix(rows, flags, selected)
                return
            pending.sort(key=lambda item: len(item[1]))
            i, domain = pending[0]
            for s in domain:
                selected[i] = s
                further = []
                for j, pool in pending[1:]:
                    bit = (s >> j) & 1
                    c = (
                        7
                        - weight[i]
                        - weight[j]
                        - bit
                        - shared[i][j]
                        - (flags[i] & flags[j]).bit_count()
                    )
                    fits = [z for z in pool if (z >> i) & 1 == bit and (s & z).bit_count() == c]
                    if not fits:
                        break
                    further.append((j, fits))
                else:
                    yield from solve(further)

        yield from solve(initial)


def rb_paulus():
    # Isomorphism certificates require a bijection, even when invariants agree.
    from itertools import combinations

    labels = {}

    def invariant(rows):
        by_vertex = [[] for _ in rows]
        for i, j in combinations(range(25), 2):
            z = shared = rows[i] & rows[j]
            values = []
            while z:
                bit = z & -z
                values.append((rows[bit.bit_length() - 1] & shared).bit_count())
                z -= bit
            label = tuple(sorted(values))
            by_vertex[i].append(label)
            by_vertex[j].append(label)
        vertex = [tuple(sorted(r)) for r in by_vertex]
        return [labels.setdefault(x, len(labels)) for x in vertex]

    def iso(rows, vertex, other, colors):
        def extend(todo):
            if not todo:
                return True
            x, mask = min(todo, key=lambda item: item[1].bit_count())
            while mask:
                bit = mask & -mask
                y = bit.bit_length() - 1
                mask -= bit
                nextstep = []
                for u, v in todo:
                    if u != x:
                        v &= other[y] if rows[x] >> u & 1 else ~(other[y] | bit)
                        if not v:
                            break
                        nextstep.append((u, v))
                else:
                    if extend(nextstep):
                        return True
            return False

        return extend(
            [(i, sum(1 << j for j, y in enumerate(colors) if x == y)) for i, x in enumerate(vertex)]
        )

    reps = {}

    def new(rows):
        vertex = invariant(rows)
        tag = tuple(sorted(vertex))
        if tag in reps:
            check(iso(rows, vertex, *reps[tag]), "SRG isomorphism")
            return False
        reps[tag] = rows, vertex
        return True

    counts = []
    for family in (
        rb_latin(),
        rb_unextended((0, 0, 0)),
        rb_unextended((0, 0, 1)),
        rb_unextended((0, 1, 2)),
    ):
        count = 0
        for signs in family:
            count += 1
            signed = [sum(1 << j for j, value in enumerate(row) if value < 0) for row in signs]
            check(
                all(
                    ((signed[i] ^ signed[j]) & ~(1 << i) & ~(1 << j)).bit_count() == 12
                    for i, j in combinations(range(26), 2)
                ),
                "conference orthogonality",
            )
            for h in range(26):
                others = [u for u in range(26) if u != h]
                adj = [
                    sum(
                        1 << j
                        for j, y in enumerate(others)
                        if signs[x][h] * signs[x][y] * signs[y][h] < 0
                    )
                    for x in others
                ]
                if not new(adj) and h == 0:
                    break
                new([x ^ (1 << i) ^ ((1 << 25) - 1) for i, x in enumerate(adj)])
        counts.append(count)
    check(counts == [56, 992, 21, 144] and len(reps) == 15, "Paulus enumeration")
    print("Paulus: Latin and unextended conference candidates", counts)
    return [rows for rows, _ in reps.values()]


def rb_barbell(h):
    m = len(h)
    d = m - 1
    full = (1 << m) - 1
    other = [full ^ x ^ (1 << i) for i, x in enumerate(h)]
    lift = [x | (y << m) for x, y in zip(other, h)] + [y | (x << m) for x, y in zip(other, h)]
    for rows, degree in ((h, d // 2), (lift, d)):
        for i, x in enumerate(rows):
            check(x.bit_count() == degree and not (x >> i & 1), "degree or loop")
            for j, y in enumerate(rows[:i]):
                check(((x >> j) & 1) == ((y >> i) & 1), "asymmetry")
                if rows is h:
                    check((x & y).bit_count() == d // 4 - ((x >> j) & 1), "SRG")
    # Verify the lift directly on symmetric and antisymmetric subspaces.
    for i in range(m):
        top = lift[i] & full
        bot = lift[i] >> m
        check((top | bot) == full ^ (1 << i) and not top & bot, "symmetric block")
        for j in range(i):
            different = ((bot ^ h[j]) & ~(1 << i) & ~(1 << j)).bit_count()
            check(m - 2 - 2 * different == -1, "Seidel square")
    check(m < 4 * (d - 1), "Ramanujan bound")


def audit_robin():
    laws = rb_symbolic()
    qs = list(range(2, 12)) + [Fraction(3, 2)]
    for q in qs:
        for n in range(1, 15):
            rb_kernel(n, q)
    # The zero of den lies outside the probability regime and makes G singular.
    for n in range(2, 7):
        q = Fraction(n - 1, n + 1)
        null = [q + (q - 1) * i for i in range(n)]
        for i in range(n):
            check(
                sum(
                    null[j] * (1 if i == j else Fraction(1 - q, 2 * q ** abs(i - j)))
                    for j in range(n)
                )
                == 0,
                "singular KM denominator",
            )
    print("Robin: polynomial identities", laws, "exact instances", 14 * len(qs))
    primes = [p for p in range(5, 38, 4) if all(p % t for t in range(2, p))]
    for p in primes:
        residues = {i * i % p for i in range(1, p)}
        rb_barbell([sum(1 << ((i + t) % p) for t in residues) for i in range(p)])
    examples = rb_paulus()
    for rows in examples:
        rb_barbell(rows)
    print("Ramanujan: Paley", primes, "distinct Paulus bases", len(examples))


def main():
    brandt, orders = audit_brandt()
    audit_css(brandt)
    audit_twists(brandt, orders)
    audit_cfi()
    audit_robin()
    print("PASS: exact finite certificates for the qualified statements")


if __name__ == "__main__":
    main()
