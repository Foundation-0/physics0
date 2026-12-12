"""Check polynomial identities over Z, independently of all numerical examples."""

from collections import Counter
from itertools import product


class Poly:
    """A monomial is a sorted tuple of indeterminates, with repetition."""

    def __init__(self, terms):
        self.terms = {k: v for k, v in terms.items() if v}

    def __add__(self, other):
        terms = Counter(self.terms)
        terms.update(polynomial(other).terms)
        return Poly(terms)

    __radd__ = __add__

    def __mul__(self, other):
        factors = polynomial(other).terms
        terms = Counter()
        for a, m in self.terms.items():
            for b, n in factors.items():
                terms[tuple(sorted(a + b))] += m * n
        return Poly(terms)

    __rmul__ = __mul__

    def __neg__(self):
        return -1 * self

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)


def polynomial(x):
    if isinstance(x, Poly):
        return x
    if type(x) is not int:
        raise TypeError("expected integer coefficient")
    return Poly({(): x})


def var(name):
    return Poly({(name,): 1})


def vector(name):
    return tuple(var(name + suffix) for suffix in "xyz")


def equal(left, right, name):
    difference = polynomial(left - right).terms
    if difference:
        raise ValueError(f"{name} has nonzero coefficients {difference}")


def dot(x, y):
    return sum(x[i] * y[i] for i in range(3))


def cross(x, y):
    return tuple(x[i] * y[j] - x[j] * y[i] for i, j in ((1, 2), (2, 0), (0, 1)))


def norm(x):
    return dot(x, x)


def fields():
    m, v, b, j = var("m"), vector("v"), vector("B"), vector("J")
    zp = tuple(m * v[i] + b[i] for i in range(3))
    zm = tuple(m * v[i] - b[i] for i in range(3))
    twice_energy = m * m * norm(v) + norm(b)
    equal(norm(zp) + norm(zm), 2 * twice_energy, "sum")
    equal(norm(zp) - norm(zm), 4 * m * dot(v, b), "difference")
    for sign, z in ((1, zp), (-1, zm)):
        equal(twice_energy + sign * 2 * m * dot(v, b), norm(z), "signed slack")
    equal(norm(v) * norm(b) - dot(v, b) * dot(v, b), norm(cross(v, b)), "Gram")
    force, e = cross(j, b), cross(b, v)
    equal(dot(force, b), 0, "Lorentz")
    equal(dot(j, e), dot(v, force), "power transfer")
    flux = cross(e, b)
    for i in range(3):
        equal(flux[i], norm(b) * v[i] - dot(v, b) * b[i], "Poynting")


def rotation():
    # Write u = m v. A common tangential boost q need not vanish.
    n, p = var("N"), var("p")
    q = (0, var("qy"), var("qz"))
    b1, b2 = (n, var("Y"), var("Z")), (n, var("R"), var("S"))

    def flux(b, sign):
        u = tuple(sign * b[i] + q[i] for i in range(3))
        induction = [u[0] * t - n * w for t, w in zip(b, u)]
        stress = [2 * (u[0] * w - n * t) for t, w in zip(b, u)]
        stress[0] += 2 * p + norm(b)
        energy = u[0] * (norm(u) + 5 * p + 2 * norm(b)) - 2 * n * dot(u, b)
        return [u[0], *induction, *stress, energy]

    # Every jump is a polynomial multiple of the jump in |B|².
    for sign in (-1, 1):
        factors = [0, 0, 0, 0, 1, 0, 0, sign * n]
        for before, after, factor in zip(flux(b1, sign), flux(b2, sign), factors, strict=True):
            equal(after - before, factor * (norm(b2) - norm(b1)), "jump flux")


def dispersion():
    a, b, u, t = map(var, ("a²", "b²", "cos²", "lambda"))

    def p(x, c2):
        return x * x - (a + b) * x + a * b * c2

    delta = (a + b) * (a + b) - 4 * a * b * u
    equal(delta, (a - b) * (a - b) + 4 * a * b * (1 - u), "discriminant")
    equal(p(b * u, u), -b * b * u * (1 - u), "Alfvén sign")
    equal(p(0, u), a * b * u, "lower endpoint")
    equal(p(a + b, u), a * b * u, "upper endpoint")
    equal(p(t, 1), (t - a) * (t - b), "parallel")
    equal(p(t, 0), t * (t - a - b), "perpendicular")


def centered_obstructions():
    x, h = var("x"), var("h")

    def difference(w):
        a, b = x+w, x-w
        return a*a*a - b*b*b

    # Multiply each divergence by its common stencil denominator.
    equal(difference(h) - 6*h*x*x, 2*h*h*h, "sampled divergence times 2h")
    equal(2*difference(h) - difference(2*h), -12*h*h*h, "mixed divergence times 4h")


def magnetic_balance():
    # Values on the positive E and negative midpoint neighbors are independent.
    e, old, dt = vector("E"), vector("B"), var("dt")
    ahead = [vector("E+" + axis) for axis in "xyz"]
    behind = [vector("M-" + axis) for axis in "xyz"]

    def curl(center, neighbors):
        return tuple(neighbors[j][k] - center[k] - neighbors[k][j] + center[j]
                     for j, k in ((1, 2), (2, 0), (0, 1)))

    new = tuple(x - dt*r for x, r in zip(old, curl(e, ahead)))
    mid = tuple(x+y for x, y in zip(old, new))
    net = sum(cross(ahead[i], mid)[i] - cross(e, behind[i])[i] for i in range(3))
    work = -dot(e, curl(mid, behind))
    equal(norm(new) - norm(old), -dt*(net + work), "local magnetic energy")


def boundary(dim):
    """Compose oriented face and edge incidences on one cell before periodicity."""
    occurrences = Counter()
    residual = 0
    for i, side in product(range(dim), (0, 1)):
        j, k = (i + 1) % 3, (i + 2) % 3
        for axis, component, orientation in ((j, k, 1), (k, j, -1)):
            if axis >= dim:
                continue
            for offset in (0, 1):
                site = [0] * dim
                site[i], site[axis] = side, offset
                name = f"E{component}@{site}"
                occurrences[name] += 1
                residual += (2 * side - 1) * orientation * (2 * offset - 1) * var(name)
    expected = 4 if dim == 2 else 12
    if len(occurrences) != expected or set(occurrences.values()) != {2}:
        raise ValueError("incomplete boundary")
    equal(residual, 0, f"{dim}D boundary of boundary")


if __name__ == "__main__":
    fields()
    rotation()
    dispersion()
    centered_obstructions()
    magnetic_balance()
    boundary(2)
    boundary(3)
    print("PASS integer polynomial identities, jump fluxes, 4 vertex and 12 edge cancellations")
