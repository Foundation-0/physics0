"""Independently differentiate and integrate each supplied velocity profile."""

from copy import deepcopy
from fractions import Fraction as F


def require(ok, detail):
    if not ok:
        raise ValueError(detail)


# Sparse monomials x^i z^j L^k, with z = log(x/a), L = log(b/a).
# The slit and pipe use only j = k = 0. Zero has an empty representation.
def term(v, i=0, j=0, k=0):
    return {(i, j, k): F(v)} if v else {}


def add(*polys):
    out = {}
    for poly in polys:
        for exponent, value in poly.items():
            out[exponent] = out.get(exponent, 0) + value
    return {e: v for e, v in out.items() if v}


def scale(factor, p):
    return {e: factor * value for e, value in p.items()} if factor else {}


def product(p, q):
    return add(*(term(u * v, i + m, j + n, k + t)
                 for (i, j, k), u in p.items() for (m, n, t), v in q.items()))


def derivative(p):
    terms = []
    for (i, j, k), v in p.items():
        terms.append(term(i * v, i - 1, j, k))
        terms.append(term(j * v, i - 1, j - 1, k))
    return add(*terms)


def primitive(p):
    terms = []
    for (i, j, k), v in p.items():
        if i == -1:
            terms.append(term(v / (j + 1), 0, j + 1, k))
            continue
        # Integration by parts lowers the power of z until it vanishes.
        for degree in range(j, -1, -1):
            v /= i + 1
            terms.append(term(v, i + 1, degree, k))
            v *= -degree
    result = add(*terms)
    require(derivative(result) == p, "antiderivative")
    return result


def at(p, x, outer=False):
    # At the inner wall z = 0, at the outer wall z = L.
    return add(*(term(v * x**i, k=k + j)
                 for (i, j, k), v in p.items() if outer or j == 0))


def integral(p, a, b):
    antiderivative = primitive(p)
    return add(at(antiderivative, b, True), scale(-1, at(antiderivative, a)))


def rational(s):
    require(type(s) is str, "rational type")
    try:
        value = F(s)
    except (ZeroDivisionError, ValueError) as error:
        raise ValueError("bad fraction") from error
    require(str(value) == s, "fraction spelling")
    return value


def check_onset(data, h, mu, g, speed, velocity, slope):
    # Cancel the lower shear by adding a linear Couette correction.
    critical = speed - h * slope
    require(critical > 0 and 2 * mu * critical + g * h**2 == 0, "critical speed")
    require(slope == (speed - critical) / h, "lower shear slope")
    curvature = derivative(derivative(velocity))
    require(curvature == term(-g / mu) and g < 0, "strict convexity")
    depth = F(0)
    if slope < 0:
        regime = "reversed"
        depth = -2 * slope / curvature[0, 0, 0]
        require(0 < depth < h and not at(velocity, depth), "interior root")
        require(at(velocity, depth / 2)[0, 0, 0] < 0, "negative interior velocity")
    else:
        regime = "forward" if slope > 0 else "critical"
    require(data == {"critical": str(critical), "ratio": str(speed / critical),
                     "backflow_depth": str(depth), "regime": regime}, "onset")


def check_profile(row, params):
    kind = params["kind"]
    radial = kind in ("annulus", "pipe")
    ring = kind == "annulus"
    pipe = kind == "pipe"
    a = F(params.get("a", "0"))
    b = F(params["b" if ring else "R" if pipe else "H"])
    g, mu, speed = F(params["G"]), F(params["mu"]), F(params.get("U", "0"))
    require(mu > 0 and b > a >= 0 and (not ring or a > 0), "domain")
    require(type(row) is dict and all(row.get(k) == v for k, v in params.items()),
            "flow case, parameters or order")
    keys = set(params) | {"flux", "dissipation", "wall_power", "profile"}
    keys.add("shear_outer" if radial else "shear_upper")
    if not pipe:
        keys.add("shear_inner" if ring else "shear_lower")
    onset = not radial and g < 0 < speed
    if onset:
        keys.add("onset")
    require(set(row) == keys, "flow schema")

    def match(key, value):
        constant = value.get((0, 0, 0), 0)
        reciprocal = value.get((0, 0, -1), 0) if ring else 0
        require(value == add(term(constant), term(reciprocal, k=-1)), "unexpected power")
        expected = [str(constant), str(reciprocal)] if ring else str(constant)
        require(row[key] == expected, key)

    require(type(row["profile"]) is list and len(row["profile"]) == 3, "profile size")
    c0, c1, c2 = map(rational, row["profile"])
    if ring:
        u = add(term(c0), term(c1, 2), term(c2, j=1, k=-1))
    else:
        u = add(term(c0), term(c1, 1), term(c2, 2))
    measure = term(2, 1) if radial else term(1)
    du = derivative(u)
    shear = scale(mu, du)
    # (measure * mu * u')' + G * measure = 0 as a function of x.
    require(not add(derivative(product(measure, shear)), scale(g, measure)), "momentum")
    require(at(u, b, True) == term(speed), "outer no slip")
    if pipe:
        require(not at(du, a), "axis regularity")
    else:
        require(not at(u, a), "inner no slip")
    inner = at(shear, a)
    outer = scale(-1, at(shear, b, True))
    if not pipe:
        match("shear_inner" if ring else "shear_lower", inner)
    match("shear_outer" if radial else "shear_upper", outer)

    load_a = product(at(measure, a), inner)
    load_b = product(at(measure, b, True), outer)
    require(add(load_a, load_b) == scale(g, integral(measure, a, b)), "force balance")
    flux = integral(product(measure, u), a, b)
    dissipation = integral(product(measure, product(shear, du)), a, b)
    wall_power = scale(-speed, load_b)
    match("flux", flux)
    match("dissipation", dissipation)
    match("wall_power", wall_power)
    require(add(scale(g, flux), wall_power) == dissipation, "power balance")
    if onset:
        check_onset(row["onset"], b, mu, g, speed, u, c1)


def inputs():
    # The ordered parameter schedule also detects deletions and duplicates.
    for size, mu in zip(("1", "3/2", "7/11", "1/4096"), ("1", "5/7", "11/13", "17/3")):
        for g in ("5/3", "-7/2"):
            yield dict(kind="channel", H=size, mu=mu, G=g, U="0")
            yield dict(kind="pipe", R=size, mu=mu, G=g)
        for kind, g in (("couette", "0"), ("couette_poiseuille", "5/3")):
            for u in ("2/7", "-13/19"):
                yield dict(kind=kind, H=size, mu=mu, G=g, U=u)
        for ratio in ("1/4", "1/3", "7/8", "4095/4096", "1", "4097/4096", "9/8", "3/2"):
            u = F(ratio) * F("7/4") * F(size)**2 / F(mu)
            yield dict(kind="couette_poiseuille", H=size, mu=mu, G="-7/2", U=str(u))

    for a, b, mu in (("1", "2", "1"), ("1/3", "7/5", "2/11"), ("1", "4097/4096", "17/3")):
        quadratic = F("7/8") * (F(b) - F(a)) * (F(a) + F(b)) / F(mu)
        for g, u in (("5/3", "0"), ("-7/2", "0"), ("0", "2/7"),
                     ("-7/2", "3/5"), ("-7/2", str(quadratic))):
            yield dict(kind="annulus", a=a, b=b, mu=mu, G=g, U=u)


def verify(rows):
    cases = list(inputs())
    require(type(rows) is list and len(rows) == len(cases), "flow coverage")
    for row, params in zip(rows, cases):
        check_profile(row, params)
    return f"{len(rows)} flows, 32 onset cases, 15 annuli"


def mutations(rows):
    edits = [
        (0, "profile", 0, "1/8"), (0, "profile", 2, "-5/7"),
        (1, "profile", 1, "1"), (1, "flux", None, "5/12"),
        (1, "shear_outer", None, "-5/6"), (2, "mu", None, "0"),
        (4, "wall_power", None, "0"), (5, "dissipation", None, "0"),
        (6, "shear_lower", None, "5/6"), (7, "shear_upper", None, "5/6"),
        (8, "onset", "critical", "0"), (9, "onset", "backflow_depth", "0"),
        (11, "onset", "regime", "forward"), (12, "onset", "ratio", "2"),
        (13, "onset", "regime", "critical"), (64, "profile", 2, "0"),
        (64, "shear_inner", 1, "0"), (64, "flux", 1, "0"),
        (66, "wall_power", 1, "0"), (67, "dissipation", 1, "0"),
        (68, "profile", 2, "0/1"), (78, "flux", 0, 0),
    ]
    for i, key, part, bad in edits:
        corrupted = deepcopy(rows)
        if part is None:
            corrupted[i][key] = bad
        else:
            corrupted[i][key][part] = bad
        yield f"flow-{i}-{key}-{part}", corrupted
