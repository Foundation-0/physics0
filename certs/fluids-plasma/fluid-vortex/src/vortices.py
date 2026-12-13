"""Point-vortex certificates in time τ = t/(2π), with positive spin CCW."""

from fractions import Fraction as Q
from itertools import combinations
from math import gcd, isqrt


def _exact(value):
    if type(value) not in (int, Q):
        raise ValueError("expected an integer or Fraction")
    return Q(value)


def _cross(a, b):
    return a[0] * b[1] - a[1] * b[0]


def _dot(a, b):
    return a[0] * b[0] + a[1] * b[1]


def _sub(a, b):
    return a[0] - b[0], a[1] - b[1]


def _velocity(i, points, strength):
    """Direct sum, excluding the singular self-interaction."""
    u = v = Q(0)
    for j, point in enumerate(points):
        if i != j:
            dx, dy = _sub(points[i], point)
            d2 = dx * dx + dy * dy
            if not d2:
                raise ValueError("coincident vortices")
            u -= strength[j] * dy / d2
            v += strength[j] * dx / d2
    return u, v


def _impulse(points, strength):
    return [sum(g * y for g, (_, y) in zip(strength, points)),
            -sum(g * x for g, (x, _) in zip(strength, points))]


def _triple(points, velocities, harmonic, moment, distances, rates):
    """Validate a similarity generator on two independent edges."""
    edge = _sub(points[1], points[0])
    other = _sub(points[2], points[0])
    twice_area = _cross(edge, other)
    result = {"area": twice_area / 2, "motion": "obstructed"}
    if harmonic or moment or not twice_area:
        return result

    dv = _sub(velocities[1], velocities[0])
    a = _dot(edge, dv) / distances[0]
    b = _cross(edge, dv) / distances[0]
    dx, dy = other
    if (a * dx - b * dy, b * dx + a * dy) != _sub(velocities[2], velocities[0]):
        raise ArithmeticError("similarity generator mismatch")
    if any(rate != 2 * a * d for d, rate in zip(distances, rates)):
        raise ArithmeticError("unequal relative dilation")
    # The vector field scales as inverse length, hence d(scale²)/dτ = 2a.
    motion = "collapse" if a < 0 else "expansion" if a > 0 else "rotation"
    result.update(motion=motion, scale_squared_rate=2 * a, spin=b)
    if a < 0:
        result["collapse_time"] = -1 / (2 * a)
    return result


def _binary64(points, strength):
    """Deliberately round every operation and accumulate left to right."""
    p = [(float(x), float(y)) for x, y in points]
    g = list(map(float, strength))
    px = py = moment = 0.0
    for s, (x, y) in zip(g, p):
        px += s * y
        py -= s * x
    for i, j in combinations(range(len(p)), 2):
        dx, dy = _sub(p[i], p[j])
        moment += (g[i] * g[j]) * (dx * dx + dy * dy)
    return {"impulse": [Q(px), Q(py)], "virial": Q(moment)}


def invariants(vortices, compare_binary64=False):
    """Certify first integrals on rows (Γ, x, y) and return every pair rate.

    Pair order is lexicographic in the two zero-based vortex indices. The
    conserved weighted sum of distances squared is called virial here.
    """
    rows = [tuple(map(_exact, row)) for row in vortices]
    if len(rows) < 2 or any(len(row) != 3 or not row[0] for row in rows):
        raise ValueError("need at least two nonzero vortices")
    strength = [row[0] for row in rows]
    points = [(x, y) for _, x, y in rows]
    total = sum(strength)
    p = _impulse(points, strength)
    v = [_velocity(i, points, strength) for i in range(len(rows))]
    angular = sum(g * _dot(x, x) for g, x in zip(strength, points))
    angular_rate = 2 * sum(g * _dot(x, w) for g, x, w in zip(strength, points, v))

    distances, rates = [], []
    harmonic = moment = moment_rate = log_rate = Q(0)
    for i, j in combinations(range(len(rows)), 2):
        edge = _sub(points[i], points[j])
        d = _dot(edge, edge)
        rate = 2 * _dot(edge, _sub(v[i], v[j]))
        weight = strength[i] * strength[j]
        distances.append(d)
        rates.append(rate)
        harmonic += weight
        moment += weight * d
        moment_rate += weight * rate
        # Derivative of −4πH. Logarithms need never be evaluated.
        log_rate += weight * rate / d
    if moment != total * angular - _dot(p, p):
        raise ArithmeticError("pair moment identity failed")
    derivatives = [*_impulse(v, strength), angular_rate, moment_rate, log_rate]
    if any(derivatives):
        raise ArithmeticError("first integral failed")

    result = dict(circulation=total, impulse=p, angular=angular, harmonic=harmonic,
                  virial=moment, distance_squared=distances, distance_rates=rates,
                  derivatives=derivatives, velocities=v)
    if len(rows) == 3:
        result.update(_triple(points, v, harmonic, moment, distances, rates))
    if compare_binary64:
        result["binary64"] = _binary64(points, strength)
    return result


def _unit_product(terms):
    """Test ∏ base**weight = 1 without logarithms or enormous integer powers.

    Split noncoprime integer bases by their gcd. Each split strictly decreases
    the unweighted product of the bases. Once pairwise coprime, no nonzero
    rational exponent can remain in a unit product.
    """
    factors = [(n, w) for ratio, weight in terms
               for n, w in ((ratio.numerator, weight), (ratio.denominator, -weight))
               if n > 1 and w]
    while factors:
        a, p = factors.pop()
        for i, (b, q) in enumerate(factors):
            common = gcd(a, b)
            if common > 1:
                factors.pop(i)
                factors.extend((n, w) for n, w in ((a // common, p), (b // common, q),
                                                   (common, p + q)) if n > 1 and w)
                break
        else:
            return False
    return True


def compare(before, after):
    """Compare snapshots with the same labelled strengths, without time stepping."""
    before, after = list(map(tuple, before)), list(map(tuple, after))
    first, second = invariants(before), invariants(after)
    strengths = [row[0] for row in before]
    if strengths != [row[0] for row in after]:
        raise ValueError("labelled strengths changed")
    left, right = first["distance_squared"], second["distance_squared"]
    terms = ((a / b, g * h) for a, b, (g, h) in
             zip(left, right, combinations(strengths, 2), strict=True))
    return {**{key: first[key] == second[key]
               for key in ("circulation", "impulse", "angular", "virial")},
            "hamiltonian": _unit_product(terms), "rigid_distances": left == right}


def _square_root(x):
    """Return a rational square root only when one exists."""
    a, b = isqrt(x.numerator), isqrt(x.denominator)
    if a * a == x.numerator and b * b == x.denominator:
        return Q(a, b)
    return None


def polygon(n, strength=1, radius=1):
    """Fourier blocks in a frame rotating with a regular equal-strength ring."""
    if type(n) is not int or n < 2:
        raise ValueError("invalid ring size")
    g, r = _exact(strength), _exact(radius)
    if not g or r <= 0:
        raise ValueError("invalid strength or radius")
    unit = g / (r * r)
    # Pair inverse roots in Σ 1/(1−q). An unpaired −1 contributes 1/2.
    base = Q((n - 1) // 2) + Q(int(n % 2 == 0), 2)
    omega = unit * base
    # A_m = Σ (1−q^(m+1))/(1−q)^2 over nontrivial nth roots q.
    # Successive increments start at −base and increase by one.
    coeff = base
    eigenvalues = []
    for m in range(1, n):
        coeff += m - 1 - base
        squared = (unit * coeff) ** 2 - omega ** 2
        d = m * (n - m)
        if squared != unit ** 2 * d * (d - 2 * (n - 1)) / 4:
            raise ArithmeticError("Fourier block identity failed")
        eigenvalues.append(squared)
    largest = max(eigenvalues)
    state = "unstable" if largest > 0 else "marginal" if largest == 0 else "stable"
    result = dict(omega=omega, lambda_squared=eigenvalues, stability=state)
    if largest > 0:
        result["growing_mode"] = eigenvalues.index(largest) + 1
        result["rational_growth"] = [
            [m, root] for m, value in enumerate(eigenvalues, 1)
            if value > 0 and (root := _square_root(value)) is not None
        ]
    return result


def certify(payload):
    if set(payload) == {"n", "strength", "radius"}:
        return polygon(**payload)
    if set(payload) == {"vortices", "compare_binary64"}:
        if type(payload["compare_binary64"]) is not bool:
            raise ValueError("expected a boolean comparison flag")
        return invariants(**payload)
    raise ValueError("unexpected vortex input")


def records():
    s = 33554334
    examples = [
        [[3, 0, 0], [5, 8, 0], [Q(-15, 8), 5, 7]],
        [[3, 0, 0], [5, 8, 0], [Q(-15, 8), 5, -7]],
        [[3, 0, 0], [5, 8, 0], [Q(-15, 8), 5, 6]],
        [[3, 0, 0], [5, 8, 0], [Q(-40, 17), 5, 6]],
        [[3, 0, 0], [5, 8, 0], [Q(-15, 8), 12, 0]],
        [[Q(2, 3), 0, 0], [Q(-2, 3), Q(5, 4), Q(-1, 6)]],
        [[1, 1, 0], [1, 0, 1], [1, -1, 0], [1, 0, -1]],
        [[Q(i - 4, 7), Q(i, 2), Q(i * i, 3)] for i in range(9) if i != 4],
        [[1, 0, 2**53], [1, 1, 1], [-1, 2, 2**53]],
        [[3, 0, 0], [5, 8 * s, 0], [Q(-15, 8), 5 * s + 1, 7 * s]],
    ]
    inputs = [dict(vortices=rows, compare_binary64=i >= len(examples) - 2)
              for i, rows in enumerate(examples)]
    inputs.extend(dict(n=n, strength=1, radius=1) for n in range(2, 17))
    inputs.append(dict(n=8, strength=Q(-5, 7), radius=Q(3, 2)))
    return [dict(kind="vortex", input=item, result=certify(item)) for item in inputs]
