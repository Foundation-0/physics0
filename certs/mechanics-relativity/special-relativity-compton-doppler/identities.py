"""Compare all coefficients after clearing denominators. No sample points."""

from itertools import combinations


class Poly(dict):
    """Sparse integer polynomial. Each key is a sorted tuple of variable names."""

    def accumulate(self, key, value):
        total = self.get(key, 0) + value
        if total:
            self[key] = total
        else:
            self.pop(key, None)

    def __add__(self, other):
        result = Poly(self)
        for key, coefficient in terms(other):
            result.accumulate(key, coefficient)
        return result

    __radd__ = __add__

    def __neg__(self):
        return Poly((key, -value) for key, value in self.items())

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        result = Poly()
        for x, a in self.items():
            for y, b in terms(other):
                result.accumulate(tuple(sorted(x + y)), a * b)
        return result

    __rmul__ = __mul__

    def __pow__(self, exponent):
        if exponent != 2:
            raise ValueError("only squares required")
        return self * self


def terms(value):
    if type(value) is int:
        return (((), value),)
    return value.items()


def symbols(names):
    return tuple(Poly({(name,): 1}) for name in names.split())


def norm(e, x, y=0, z=0):
    return e**2 - x**2 - y**2 - z**2


def boosts():
    t, r, e, x, y, z = symbols("t r E x y z")
    # gamma = g/h, gamma beta = b/h.
    g, b, h = 1 + t**2, 2*t, 1 - t**2
    G, B, H = 1 + r**2, 2*r, 1 - r**2
    yield "unit hyperbola", g**2 - b**2, h**2
    yield "four-norm", norm(g*e - b*x, g*x - b*e, h*y, h*z), h**2 * norm(e, x, y, z)
    yield "D = gamma (1 + beta)", (g + b)*(1 - t), h*(1 + t)
    yield "D squared", (g - b)*(1 + t)**2, (g + b)*(1 - t)**2

    # The composed half-rapidity generator is n/d. Compare matrix entries.
    n, d = t + r, 1 + t*r
    yield "composition denominator", d**2 - n**2, h*H
    yield "composition diagonal", d**2 + n**2, g*G + b*B
    yield "composition off diagonal", 2*n*d, g*B + b*G
    yield "D product", (d + n)*(1 - t)*(1 - r), (d - n)*(1 + t)*(1 + r)

    a, c = symbols("a c")
    v, q = a + c, 1 + a*c
    yield "speed gap", q**2 - v**2, (1 - a**2)*(1 - c**2)
    yield "general D squared product", (q + v)*(1 - a)*(1 - c), (q - v)*(1 + a)*(1 + c)

    # Photon frequency ratio F/h and direction (X/F, hy/F).
    u, = symbols("u")
    yield "rational circle", (1 - u**2)**2 + (2*u)**2, (1 + u**2)**2
    F, X = g - b*x, g*x - b
    yield "aberration", X**2 + (h*y)**2 - F**2, h**2 * (x**2 + y**2 - 1)
    yield "beaming direction", X - x*F, -b*(1 - x**2)
    yield "angular Jacobian", g*F + b*X, h**2
    yield "transverse shift at X = 0", g*F - h**2, -b*X


def compton():
    m, w, q, x, y = symbols("m w q x y")
    s = norm(m + w, w)
    t = norm(w - q, w - q*x, -q*y)
    u = norm(m - q, -q*x, -q*y)
    photon = norm(q, q*x, q*y)
    recoil = norm(m + w - q, w - q*x, -q*y)
    # With both shells imposed, the first residual forces q = n/d.
    n, d = m*w, m + w*(1 - x)
    yield "recoil shell", recoil - m**2, photon + 2*(n - d*q)
    yield "Mandelstam sum", s + t + u - 2*m**2, recoil - m**2 + photon
    yield "wavelength shift", m*(w*d - n), (1 - x)*w*n
    yield "kinetic energy", w*d - n, w**2*(1 - x)
    yield "edge gap", 2*w**2*d - (w*d - n)*(m + 2*w), m*w**2*(1 + x)
    yield "remaining energy at edge", w*(m + 2*w) - 2*w**2, w*m


def thresholds():
    M, m, w, E = symbols("M m w E")
    yield "target pair", M**2 + 2*M*w - (M + 2*m)**2, 2*(M*w - 2*m*(M + m))
    yield "equal target", m**2 + 2*m*(4*m), (m + 2*m)**2
    yield "fixed target", 2*m**2 + 2*m*E - (4*m)**2, 2*m*(E - 7*m)
    yield "symmetric collider", (2*E)**2 - (4*m)**2, 4*(E - 2*m)*(E + 2*m)
    yield "absorption", norm(m + w, w) - m**2, 2*m*w
    yield "emission", norm(m - w, -w) - m**2, -2*m*w

    # Append the masses to the spatial vectors. On the future mass shells
    # |p| |q| = E F, so the squared minors give E F >= p.q.
    # For n = 0 and a nonzero photon, the mass-spatial terms give
    # m^2 |q|^2 > 0, forcing strict inequality for m > 0.
    p = symbols("px py pz m")
    q = symbols("qx qy qz n")
    F, = symbols("F")
    pp = sum(a**2 for a in p)
    qq = sum(b**2 for b in q)
    pq = sum(a*b for a, b in zip(p, q))
    minors = sum((p[i]*q[j] - p[j]*q[i])**2 for i, j in combinations(range(4), 2))
    yield "sum of squared minors", pp*qq - pq**2, minors
    spatial = [p[i] + q[i] for i in range(3)]
    yield ("pair mass bound", norm(E + F, *spatial) - (p[3] + q[3])**2,
           (E**2 - pp) + (F**2 - qq) + 2*(E*F - pq))


def check():
    # Pin the representation independently, including signs and mixed terms.
    x, y = symbols("x y")
    expected = {("x", "x"): 1, ("x", "y"): -2, ("y", "y"): 1, (): -3}
    if (x - y)**2 - 3 != expected:
        raise ArithmeticError("polynomial arithmetic")
    seen = set()
    for family in (boosts, compton, thresholds):
        for name, left, right in family():
            if name in seen:
                raise ArithmeticError(f"duplicate identity {name}")
            residual = left - right
            if residual:
                raise ArithmeticError(f"{name} residual {residual}")
            # Inject a mixed term into one side before comparing again.
            if (left + x*y) - right != {("x", "y"): 1}:
                raise ArithmeticError(f"{name} missed coefficient fault")
            seen.add(name)
    count = len(seen)
    if count != 29:
        raise ArithmeticError(f"expected 29 identities, checked {count}")
    print(f"PASS universal polynomial identities={count} coefficient faults detected={count}")


if __name__ == "__main__":
    check()
