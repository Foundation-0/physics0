"""Replay shallow-water certificates from conserved variables and exact ratios."""

from fractions import Fraction as Q
from struct import pack, unpack


def _require(ok, label):
    if not ok:
        raise ValueError(f"invalid water certificate: {label}")


def _characteristic(a, regime):
    g, h, u, c = a["g"], a["h"], a["u"], a["c"]
    _require(g > 0 and h > 0 and c > 0 and c*c == g*h, "wave speed")
    minus, plus = a["lambda_minus"], a["lambda_plus"]
    _require(minus < plus, "wave order")
    for wave, other, r in ((minus, plus, a["r_minus"]), (plus, minus, a["r_plus"])):
        # In coordinates (h,q), (1,wave) is a right eigenvector. The
        # gradient of R is ((-u + (R-u)/2)/h, 1/h) and annihilates the other.
        _require(g*h - u*u + 2*u*wave == wave*wave, "Jacobian")
        _require(-u + (r-u)/2 + other == 0, "invariant")
    _require(a["fr2"] == u*u/(g*h), "Froude number")
    product = minus*plus
    expected = "critical" if not product else "supercritical" if product > 0 else "subcritical"
    _require(regime == expected, "flow regime")


def _jump(a):
    g, x, y, q = a["g"], a["h1"], a["h2"], a["q"]
    _require(min(g, x, y, q) > 0 and x != y, "jump domain")
    _require(x*a["u1"] == q == y*a["u2"], "discharge")
    _require(2*q*(a["u1"] - a["u2"]) == g*(y*y - x*x), "momentum")
    f1, f2 = q*q/(g*x**3), q*q/(g*y**3)
    _require((1 + 2*y/x)**2 == 1 + 8*f1, "conjugate depths")
    loss = x - y + q*q*(1/x**2 - 1/y**2)/(2*g)
    _require(a["loss"] == loss and 4*x*y*loss == (y-x)**3, "head")
    if y > x:
        _require(f1 > 1 > f2 and loss > 0, "compressive jump")
    else:
        _require(f1 < 1 < f2 and loss < 0, "expansive jump")
    return f1, f2


def _single(value):
    """Round exactly by testing both neighbors of a binary32 approximation.

    Converting through binary64 can double-round at a midpoint. Compare the
    three distances as fractions, breaking exact ties by the low bit.
    """
    magnitude = abs(value)
    _require(magnitude <= (2**24 - 1)*2**104, "binary32 range")
    guess, = unpack(">I", pack(">f", float(magnitude)))
    candidates = []
    for bits in range(max(0, guess - 1), min(0x7f7fffff, guess + 1) + 1):
        number, = unpack(">f", pack(">I", bits))
        exact = Q(number)
        candidates.append((abs(exact - magnitude), bits & 1, exact))
    rounded = min(candidates)[2]
    return -rounded if value < 0 else rounded


def _binary32(a):
    _require(1000*a["h2"] == 1001*a["h1"], "weak jump")
    f = _single
    g, x, y, u, v = (f(a[k]) for k in ("g", "h1", "h2", "u1", "u2"))
    _require(min(g, x, y) > 0, "binary32 domain")
    e1 = f(x + f(f(u*u) / f(2*g)))
    e2 = f(y + f(f(v*v) / f(2*g)))
    d = f(y-x)
    cube = f(f(f(d*d)*d) / f(f(4*x)*y))
    _require((a["e1_32"], a["e2_32"]) == (e1, e2), "rounded heads")
    _require(a["naive_32"] == f(e1-e2) <= 0, "cancellation")
    _require(a["cubic_32"] == cube > 0, "rounded cubic")


def check(row):
    _require(type(row) is dict and all(type(v) is str for v in row.values()), "types")
    kind = row.get("kind")
    common = "g h1 h2 q u1 u2 loss "
    if kind == "characteristic":
        names = "g h u c lambda_minus lambda_plus r_minus r_plus fr2"
        label = {"regime"}
    elif kind == "jump":
        names, label = common + "fr1_sq fr2_sq", {"entropy"}
    elif kind == "binary32":
        names, label = common + "e1_32 e2_32 naive_32 cubic_32", set()
    else:
        raise ValueError("unknown water certificate")
    _require(row.keys() == set(names.split()) | label | {"kind"}, "fields")
    try:
        a = {key: Q(row[key]) for key in names.split()}
        _require(all(str(v) == row[k] for k, v in a.items()), "rational encoding")
        if kind == "characteristic":
            _characteristic(a, row["regime"])
        else:
            f1, f2 = _jump(a)
            if kind == "jump":
                _require((a["fr1_sq"], a["fr2_sq"]) == (f1, f2), "Froude numbers")
                _require(row["entropy"] == ("compressive" if f1 > 1 else "expansive"), "entropy")
            else:
                _binary32(a)
    except ZeroDivisionError as error:
        raise ValueError("invalid water certificate denominator") from error
