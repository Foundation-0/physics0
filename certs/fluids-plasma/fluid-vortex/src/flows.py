"""Rational circulation, pressure, wall-stress and inviscid shear certificates."""

from fractions import Fraction as Q


def _rational(value):
    if type(value) not in (int, Q):
        raise ValueError("expected an integer or a Fraction")
    return Q(value)


def cylinder_velocity(radius, speed, kappa, x, y):
    """Exterior velocity of a uniform stream, centered doublet and line vortex.

    The stream is along x. Positive kappa is counterclockwise circulation / (2π).
    """
    a, u, k, x, y = map(_rational, (radius, speed, kappa, x, y))
    s = x * x + y * y
    if a <= 0 or s < a * a:
        raise ValueError("expected a positive radius and an exterior or boundary point")
    doublet = u * a * a / (s * s)
    return (u + doublet * (y * y - x * x) - k * y / s,
            -2 * doublet * x * y + k * x / s)


def circle_rule():
    """Yield (cos, sin, weight) for the angular *mean*, exact through degree 5.

    Sign and exchange symmetry kill odd powers and fix the second moments.
    Choose the weight of the eight off-axis nodes to give E[x²y²] = 1/8.
    Then E[x⁴] = E[x²] - E[x²y²] = 3/8, exhausting the remaining moments.
    """
    off_axis = Q(1, 8) / (Q(3, 5) * Q(4, 5)) ** 2
    for i in (-1, 1):
        yield Q(i), Q(0), (1 - off_axis) / 4
        yield Q(0), Q(i), (1 - off_axis) / 4
        for j in (-1, 1):
            yield Q(3 * i, 5), Q(4 * j, 5), off_axis / 8
            yield Q(4 * i, 5), Q(3 * j, 5), off_axis / 8


def _cylinder(radius, speed, kappa, density):
    if density <= 0:
        raise ValueError("density must be positive")
    circulation = fx = fy = Q(0)
    samples, weights = [], []
    for c, s, weight in circle_rule():
        x, y = radius * c, radius * s
        u, v = cylinder_velocity(radius, speed, kappa, x, y)
        normal = c * u + s * v
        tangent = c * v - s * u
        if normal or tangent != kappa / radius - 2 * speed * s:
            raise ArithmeticError("incorrect boundary velocity")
        # On the circle u,v are quadratic in (c,s). Pressure times the
        # normal has degree at most five, so the angular rule is exact.
        pressure = density * (speed**2 - u**2 - v**2) / 2
        arc = weight * radius
        circulation += tangent * arc
        fx -= c * pressure * arc
        fy -= s * pressure * arc
        samples.append([x, y, normal, tangent, pressure])
        weights.append(weight)
    if circulation != kappa or fx or fy != -density * speed * circulation:
        raise ArithmeticError("circulation or pressure force mismatch")
    return {"boundary": samples, "weights": weights, "circulation_over_2pi": circulation,
            "force_over_2pi": [fx, fy]}


def _evaluate(poly, x):
    """Evaluate ascending coefficients by Horner's rule."""
    value = Q(0)
    for coefficient in reversed(poly):
        value = value * x + coefficient
    return value


def _derivative(poly):
    return [i * poly[i] for i in range(1, len(poly))]


def _poiseuille(radius, drive, viscosity, dimension):
    """Use d = 1 for a plane channel and d = 2 for a circular pipe."""
    if radius <= 0 or viscosity <= 0:
        raise ValueError("radius and viscosity must be positive")
    a = drive / (2 * dimension * viscosity)
    profile = [a * radius**2, Q(0), -a]
    slope = _derivative(profile)
    # The regularity condition U'(0) = 0 permits polynomial division by r.
    # Check μ [U'' + (d-1) U'/r] + drive coefficient by coefficient.
    residual = _derivative(slope)
    residual[0] += drive / viscosity
    for i, coefficient in enumerate(slope[1:]):
        residual[i] += (dimension - 1) * coefficient
    wall = _evaluate(profile, radius)
    if slope[0] or wall or any(residual):
        raise ArithmeticError("profile violates symmetry, wall or momentum equation")
    shear = viscosity * _evaluate(slope, radius)
    # Area / perimeter = R/d, including both channel walls.
    balance = drive * radius / dimension + shear
    if balance:
        raise ArithmeticError("wall force mismatch")
    mean = sum(value * radius**i * dimension / (dimension + i)
               for i, value in enumerate(profile))
    return {"profile": profile, "mean": mean, "wall_speed": wall,
            "wall_shear": shear, "pde_over_viscosity": residual,
            "force_per_perimeter": balance}


def _negative_remainder(poly, divisor):
    remainder = poly.copy()
    while len(remainder) >= len(divisor):
        shift = len(remainder) - len(divisor)
        scale = remainder[-1] / divisor[-1]
        for i, coefficient in enumerate(divisor):
            remainder[i + shift] -= scale * coefficient
        while remainder and not remainder[-1]:
            remainder.pop()
    return [-c for c in remainder]


def _variations(chain, x, side):
    """Sturm sign variations in the one-sided limit, excluding wall roots."""
    signs = []
    for poly in chain:
        factor = 1
        while not (value := _evaluate(poly, x)):
            poly = _derivative(poly)
            factor *= side
        signs.append(value * factor > 0)
    return sum(a != b for a, b in zip(signs, signs[1:]))


def _root_counts(poly, lower, upper):
    """Count distinct open-interval roots of p, gcd(p,p'), and so on."""
    counts = []
    while len(poly) > 1:
        chain = [poly, _derivative(poly)]
        while remainder := _negative_remainder(chain[-2], chain[-1]):
            chain.append(remainder)
        counts.append(_variations(chain, lower, 1) - _variations(chain, upper, -1))
        poly = chain[-1]
    return counts


def rayleigh(coefficients, lower, upper, candidate=None):
    """Check the inflection criterion for a polynomial parallel shear.

    A sign change of U'' is necessary for inviscid modal growth. Each
    gcd step lowers every positive multiplicity by one, so an alternating
    sum counts precisely the roots with odd multiplicity.
    """
    lower, upper = map(_rational, (lower, upper))
    if lower >= upper or not isinstance(coefficients, list) or not coefficients:
        raise ValueError("expected a nonempty polynomial and an ordered interval")
    profile = list(map(_rational, coefficients))
    if len(profile) > 1 and not profile[-1]:
        raise ValueError("remove trailing zero coefficients")
    curvature = _derivative(_derivative(profile))
    counts = _root_counts(curvature, lower, upper)
    changes = sum(counts[::2]) - sum(counts[1::2])
    result = {"curvature": curvature, "distinct_root_counts": counts,
              "sign_changes": changes,
              "verdict": "necessary_condition_met" if changes else "no_growing_mode"}
    if candidate is not None:
        point = _rational(candidate)
        if not lower < point < upper or not curvature or _evaluate(curvature, point):
            raise ValueError("candidate must be an isolated interior curvature zero")
        order = 0
        while not _evaluate(curvature, point):
            order += 1
            curvature = _derivative(curvature)
        result["candidate_order"] = order
    return result


def certify(payload):
    """Compute one flow certificate, rejecting unknown parameters."""
    if not isinstance(payload, dict):
        raise ValueError("expected a flow record")
    case = payload.get("case")
    fields = payload.keys() - {"case"}
    if case == "cylinder" and fields == {"radius", "speed", "kappa", "density"}:
        return _cylinder(**{k: _rational(payload[k]) for k in fields})
    if case in ("plane", "pipe") and fields == {"radius", "drive", "viscosity"}:
        return _poiseuille(dimension=1 if case == "plane" else 2,
                           **{k: _rational(payload[k]) for k in fields})
    if case == "rayleigh" and fields - {"candidate"} == {"coefficients", "lower", "upper"}:
        arguments = {k: payload[k] for k in fields}
        if "candidate" in fields:
            arguments["candidate"] = _rational(arguments["candidate"])
        return rayleigh(**arguments)
    raise ValueError("unknown flow case or invalid fields")


def records():
    """Deterministic pressure, viscous balance and shear witnesses."""
    examples = [
        dict(case="cylinder", radius=r, speed=u, kappa=k, density=rho)
        for r, u, k, rho in [(1, 1, 0, 1), (2, 3, 5, 7), (Q(3, 2), Q(5, 9), -2, Q(4, 3)),
                             (Q(1, 5), 0, Q(7, 9), 3)]
    ]
    examples.extend(
        dict(case=case, radius=r, drive=g, viscosity=mu)
        for case in ("plane", "pipe")
        for r, g, mu in [(1, 2, 1), (3, -5, 11), (Q(5, 7), Q(2, 3), Q(7, 9))]
    )
    profiles = [
        ([1, 0, -1], None),        # Plane Poiseuille
        ([0, 1], None),            # Couette
        ([0, 1, 0, -1], 0),        # Simple root
        ([0, 0, -1, 1], Q(1, 3)),
        ([0, 0, 0, 0, 1], 0),      # Even root
        ([0, 0, 0, 0, 0, 1], 0),   # Triple root
        ([0, 0, -3, 0, 1], None),  # Two irrational roots
        ([0, 0, -6, 0, 1], None),  # Wall roots only
    ]
    for profile, point in profiles:
        entry = dict(case="rayleigh", coefficients=profile, lower=-1, upper=1)
        if point is not None:
            entry["candidate"] = point
        examples.append(entry)
    return [{"kind": "flow", "input": p, "result": certify(p)} for p in examples]
