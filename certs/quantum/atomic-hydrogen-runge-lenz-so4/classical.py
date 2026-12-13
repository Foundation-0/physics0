"""Kepler identities in the rational differential algebra and on the full grid."""

from collections import Counter
from fractions import Fraction
from itertools import product


def dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def cross(a, b):
    return tuple(a[i] * b[j] - a[j] * b[i] for i, j in ((1, 2), (2, 0), (0, 1)))


def require(condition, message):
    if not condition:
        raise ValueError(message)


def reject(function, *args):
    try:
        function(*args)
    except ValueError:
        return
    raise ArithmeticError(f"undetected mutation in {function.__name__}")


# Monomial coordinates are x, y, z, px, py, pz, rho, m, k, alpha.
RHO, MASS, K, ALPHA = range(6, 10)


class Poly(dict):
    """Sparse Laurent polynomials. Only rho and m need negative powers."""

    def add_term(self, powers, coefficient):
        value = self.get(powers, 0) + coefficient
        if value:
            self[powers] = value
        else:
            self.pop(powers, None)

    def __add__(self, other):
        result = Poly(self)
        for powers, coefficient in other.items():
            result.add_term(powers, coefficient)
        return result

    def __sub__(self, other):
        return self + (-1) * other

    def __rmul__(self, scalar):
        return Poly((p, scalar * c) for p, c in self.items() if scalar)

    def __mul__(self, other):
        result = Poly()
        for a, c in self.items():
            for b, d in other.items():
                result.add_term(tuple(x + y for x, y in zip(a, b)), c * d)
        return result

    def partial(self, index):
        result = Poly()
        for powers, coefficient in self.items():
            if powers[index]:
                reduced = list(powers)
                reduced[index] -= 1
                result[tuple(reduced)] = powers[index] * coefficient
        return result

    def normal(self):
        """Remainder by the monic relation z² = rho² - x² - y²."""
        work = Poly(self)
        result = Poly()
        while work:
            powers, coefficient = work.popitem()
            if powers[2] < 2:
                result.add_term(powers, coefficient)
                continue
            for index, sign in ((RHO, 1), (0, -1), (1, -1)):
                reduced = list(powers)
                reduced[2] -= 2
                reduced[index] += 2
                work.add_term(tuple(reduced), sign * coefficient)
        return result


def power(index, exponent=1):
    powers = [0] * 10
    powers[index] = exponent
    return Poly({tuple(powers): 1})


def spatial(f, i):
    # Total derivative on rho² = r.r, away from collision.
    return f.partial(i) + power(i) * power(RHO, -1) * f.partial(RHO)


def poisson(f, g):
    result = Poly()
    for i in range(3):
        result += spatial(f, i) * g.partial(3 + i) - f.partial(3 + i) * spatial(g, i)
    return result


def polynomial_zero(label, residual):
    remainder = residual.normal()
    if remainder:
        raise ValueError(f"{label} has a nonzero coefficient: {next(iter(remainder.items()))}")


def prove():
    r = tuple(power(i) for i in range(3))
    p = tuple(power(3 + i) for i in range(3))
    rho, m, k, alpha = map(power, (RHO, MASS, K, ALPHA))
    inverse = power(RHO, -1)
    h = Fraction(1, 2) * power(MASS, -1) * dot(p, p) - k * inverse
    perturbed = h - alpha * power(RHO, -2)
    angular = cross(r, p)
    lrl = tuple(b - m * k * inverse * x for b, x in zip(cross(p, angular), r))
    l2 = dot(angular, angular)
    drift = tuple(poisson(perturbed, a) for a in lrl)
    residuals = [
        ("orthogonality", dot(angular, lrl)),
        ("eccentricity", dot(lrl, lrl) - m * m * k * k - 2 * m * h * l2),
        ("conic", dot(r, lrl) - l2 + m * k * rho),
        ("drift squared", dot(drift, drift) - 4 * alpha * alpha * l2 * power(RHO, -6)),
    ]
    for i in range(3):
        residuals.extend([
            ("norm derivative", spatial(rho * rho - dot(r, r), i)),
            ("velocity", poisson(r[i], h) - p[i] * power(MASS, -1)),
            ("force", poisson(p[i], h) + k * r[i] * power(RHO, -3)),
            ("{H,L}", poisson(h, angular[i])),
            ("{H,A}", poisson(h, lrl[i])),
            ("{H_alpha,L}", poisson(perturbed, angular[i])),
            ("{H_alpha,A}", drift[i] - 2 * alpha * power(RHO, -4) * cross(r, angular)[i]),
        ])
        require(drift[i].normal(), "perturbation lost a component")
    # Canonical orientation {q_i,p_j} = delta_ij fixes all three structure signs.
    for i, j in product(range(3), repeat=2):
        sign = (0, 1, -1)[(j - i) % 3]
        index = (-i - j) % 3
        residuals.extend([
            ("{L,L}", poisson(angular[i], angular[j]) - sign * angular[index]),
            ("{L,A}", poisson(angular[i], lrl[j]) - sign * lrl[index]),
            ("{A,A}", poisson(lrl[i], lrl[j]) + 2 * sign * m * h * angular[index]),
        ])
    for label, residual in residuals:
        polynomial_zero(label, residual)
    faults = [
        ("flipped Coulomb sign", poisson(h, lrl[0] + 2 * m * k * inverse * r[0])),
        ("omitted perturbation", drift[1]),
        ("wrong structure sign", poisson(lrl[0], lrl[1]) - 2 * m * h * angular[2]),
        ("missing radial factor", drift[2] - 2 * alpha * power(RHO, -3) * cross(r, angular)[2]),
    ]
    for label, residual in faults:
        reject(polynomial_zero, label, residual)
    return len(residuals), len(faults)


def grid():
    # Sweep each sphere separately, including signs, permutations and axial points.
    positions = [(x, y, z, d) for d in range(1, 7)
                 for x, y, z in product(range(-d, d+1), repeat=3)
                 if x*x + y*y + z*z == d*d]
    for point in sorted(positions):
        for momentum in product(range(-2, 3), repeat=3):
            yield point + momentum


def check_row(row, state):
    x, y, z, d, u, v, w = state
    scale = 1 + (x + 2*y + 3*z) % 3
    r = tuple(Fraction(a, scale) for a in (x, y, z))
    p = tuple(Fraction(a, 2) for a in (u, v, w))
    rho = Fraction(d, scale)
    m, k = Fraction(3 + u, 2), Fraction(4 + w, 3)
    angular = cross(r, p)
    l2 = dot(angular, angular)
    energy = dot(p, p) / (2*m) - k / rho
    mk = m * k
    lrl = tuple(b - mk * a / rho for a, b in zip(r, cross(p, angular)))
    a2 = dot(lrl, lrl)
    e2 = a2 / (mk * mk)
    require(dot(r, r) == rho*rho and rho > 0, "radius")
    require(dot(lrl, angular) == 0, "orthogonality")
    require(a2 == mk*mk + 2*m*energy*l2, "magnitude")
    require(e2 == 1 + 2*energy*l2 / (m*k*k), "eccentricity")
    require(dot(r, lrl) == l2 - mk*rho, "conic")
    require((not a2) == (2*m*energy*l2 == -mk*mk), "circularity")
    if l2:
        require((energy < 0, energy == 0, energy > 0) == (e2 < 1, e2 == 1, e2 > 1),
                "conic class")
        orbit = ("circle" if not a2 else "ellipse" if energy < 0
                 else "parabola" if energy == 0 else "hyperbola")
    else:
        require(e2 == 1, "radial orbit")
        orbit = "radial"
    # At alpha=1 the bracket vanishes exactly on the radial subset.
    drift = tuple(2 * a / rho**4 for a in cross(r, angular))
    require(dot(drift, drift) == 4 * l2 / rho**6, "drift norm")
    require(any(drift) == bool(l2), "broken symmetry")
    integers = dict(x=x, y=y, z=z, d=d, u=u, v=v, w=w, scale=scale)
    expected = dict(integers, m=str(m), k=str(k), L=list(map(str, angular)),
                    A=list(map(str, lrl)), E=str(energy), e2=str(e2), orbit=orbit)
    require(row == expected and all(type(row[key]) is int for key in integers),
            f"invalid phase state {state}")
    return orbit


def verify(rows):
    residuals, faults = prove()
    counts = Counter()
    records = iter(rows)
    for index, state in enumerate(grid()):
        row = next(records, None)
        counts[check_row(row, state)] += 1
        if index == 0:
            for key, value in row.items():
                if type(value) is int:
                    bad = value + 1
                elif isinstance(value, list):
                    bad = [str(Fraction(value[0]) + 1), *value[1:]]
                elif key == "orbit":
                    bad = "radial"
                else:
                    bad = str(Fraction(value) + 1)
                reject(check_row, {**row, key: bad}, state)
                faults += 1
            reject(check_row, {**row, "y": False}, state)
            faults += 1
    end = object()
    require(next(records, end) is end, "extra phase states")
    require(counts == dict(circle=42, ellipse=6543, hyperbola=6376, parabola=191, radial=348),
            "unexpected conic census")
    return dict(states=sum(counts.values()), **counts, polynomial_zeros=residuals, mutations=faults)
