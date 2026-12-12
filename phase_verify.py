"""Check phase certificates directly from the EOS and free energies."""

from fractions import Fraction as F
from functools import lru_cache
from re import fullmatch


def _need(ok, reason):
    if not ok:
        raise ValueError(reason)


def _number(s):
    _need(type(s) is str and len(s) < 128 and fullmatch(r"-?[0-9]+(?:/[0-9]+)?", s),
          "invalid rational string")
    try:
        x = F(s)
    except ZeroDivisionError as exc:
        raise ValueError("zero denominator") from exc
    _need(str(x) == s, "noncanonical rational")
    return x


def _decode(row, kind, singles, pairs, four=()):
    _need(type(row) is dict and row.get("kind") == kind, "wrong phase record")
    _need(set(row) == {"kind", *singles, *pairs, *four}, "wrong phase schema")
    values = {k: _number(row[k]) for k in singles}
    for k in (*pairs, *four):
        _need(type(row[k]) is list and len(row[k]) == (4 if k in four else 2),
              "wrong vector shape")
        values[k] = tuple(map(_number, row[k]))
    return values


def _grid(index, coords, levels):
    """Decode the expected mixed-radix index independently of data generation."""
    for coord, grid in reversed(list(zip(coords, levels, strict=True))):
        index, i = divmod(index, len(grid))
        _need(coord == F(grid[i]), "phase grid mismatch")
    _need(index == 0, "phase grid exhausted")


def _series(y):
    # For 1 <= y <= 2, log(y) = 2 atanh(z), 0 <= z <= 1/3.
    z = (y - 1) / (y + 1)
    _need(0 <= z <= F(1, 3), "log outside convergence bound")
    z2 = z*z
    power = 2*z
    total = 0
    for odd in range(1, 49, 2):
        total += power / odd
        power *= z2
    return total, total + power / (49 * (1 - z2))


_LOG2 = _series(F(2))


@lru_cache(maxsize=256)
def _entropy_bounds(liquid, gas):
    ratio = (3*gas - 1) / (3*liquid - 1)
    k = ratio.numerator.bit_length() - ratio.denominator.bit_length()
    if 2**k > ratio:
        k -= 1
    low, high = _series(ratio / 2**k)
    return (F(8, 3) * (low + k*_LOG2[0]), F(8, 3) * (high + k*_LOG2[1]))


def _cell(pair, bits):
    lo, hi = pair
    _need((lo * 2**bits).denominator == 1 and (hi - lo) * 2**bits == 1,
          "wrong dyadic cell")


def _encloses(pair, low, high):
    """Require the tight outward rounding of the proved bounds."""
    lo, hi = pair
    unit = F(1, 2**32)
    _need((lo/unit).denominator == (hi/unit).denominator == 1, "off response grid")
    _need(0 < lo <= low < hi and low <= high <= hi, "response outside enclosure")
    _need(low - lo < unit and hi - high < unit, "loose response enclosure")


def _gap(t, p, liquid, gas):
    for volume in (liquid, gas):
        _cell(volume, 80)
        left, right = (8*t/(3*v - 1) - 3/v**2 for v in volume)
        _need(left > p > right, "missing stable crossing")
    a, b = liquid
    c, d = gas
    minimum = p*(c - b) + 3/b - 3/c - t*_entropy_bounds(a, d)[1]
    maximum = p*(d - a) + 3/a - 3/d - t*_entropy_bounds(b, c)[0]
    return minimum, maximum


def _maxwell(index, row):
    x = _decode(row, "maxwell", ("t",),
                ("p", "liquid_low_p", "liquid_high_p", "gas_low_p", "gas_high_p",
                 "entropy", "slope", "latent"))
    t = x["t"]
    _need(t == F(("3/4", "4/5", "27/32", "7/8", "9/10", "15/16", "19/20",
                  "31/32", "63/64", "99/100")[index]), "wrong isotherm")
    p, q = x["p"]
    _need(0 < p < q < 1, "invalid saturation pressure")
    _cell((p, q), 40)
    l0, l1 = x["liquid_low_p"], x["liquid_high_p"]
    g0, g1 = x["gas_low_p"], x["gas_high_p"]
    for low_p, high_p, lower, upper in ((l0, l1, F(1, 3), 1), (g0, g1, 1, 8)):
        a, b = high_p
        c, d = low_p
        _need(lower < a < b < c < d < upper, "invalid branch order")
        _need(6/a**3 < 24*t/(3*d - 1)**2, "unproved mechanical stability")
    _need(_gap(t, p, l0, g0)[1] < 0, "Gibbs gap not strictly negative")
    _need(_gap(t, q, l1, g1)[0] > 0, "Gibbs gap not strictly positive")

    # Both roots decrease with pressure. Enclose the exact, unknown Maxwell pair.
    l_min, l_max, g_min, g_max = l1[0], l0[1], g1[0], g0[1]
    ds_lo = _entropy_bounds(l_max, g_min)[0]
    ds_hi = _entropy_bounds(l_min, g_max)[1]
    _encloses(x["entropy"], ds_lo, ds_hi)
    _encloses(x["latent"], t*ds_lo, t*ds_hi)
    _encloses(x["slope"], ds_lo/(g_max - l_min), ds_hi/(g_min - l_max))


def _clapeyron(index, row):
    x = _decode(row, "clapeyron", ("t", "p", "latent", "slope"),
                ("volume", "entropy", "energy"))
    t, p, m = x["t"], x["p"], x["slope"]
    v, w = x["volume"]
    s, r = x["entropy"]
    u1, u2 = x["energy"]
    _grid(index, (t, p, v, w-v, m), (("1/2", 1, "5/3"), ("1/3", "2/3"),
          ("1/2", "3/2"), ("1/4", 2), ("1/3", "7/4")))
    _need(s == 1 and u1 + p*v - t*s == u2 + p*w - t*r == 0, "unequal Gibbs values")
    _need(-s + v*m == -r + w*m, "unequal Gibbs derivatives")
    latent = u2 + p*w - (u1 + p*v)
    _need(latent == x["latent"] == t*(r-s) == m*t*(w-v) > 0, "Clapeyron residual")


def _landau(index, row):
    x = _decode(row, "landau",
                ("tc", "a", "b", "volume", "coupling", "phi", "t", "field",
                 "minimum", "cp_jump", "expansion_jump", "compressibility_jump"),
                ("susceptibility",), ("exponents",))
    tc, a, b = x["tc"], x["a"], x["b"]
    v, c, m = x["volume"], x["coupling"], x["phi"]
    _grid(index, (tc, a, b, v, c, m), ((2, "7/3"), ("2/3", "5/4"),
          ("3/4", "4/3"), ("1/2", "5/3"), ("-1/2", "2/3"), ("1/4", "1/2", "3/4")))
    tau = tc - x["t"]
    _need(0 < tau < tc, "invalid ordered temperature")

    # Compare coefficients of 4(F - F_min) and b*(phi^2 - m^2)^2.
    f0 = x["minimum"]
    _need((b, 0, -2*a*tau, 0, -4*f0) == (b, 0, -2*b*m*m, 0, b*m**4),
          "common tangent factorization")
    above, below = x["susceptibility"]
    _need(above*a*tau == 1, "disordered curvature")
    for phi in (-m, m):
        _need(-a*tau*phi + b*phi**3 == 0, "nonstationary well")
        _need(below*(-a*tau + 3*b*phi**2) == 1 and below > 0, "ordered curvature")
    _need(x["field"] == b*m**3 > 0, "critical field")
    alpha, beta, gamma, delta = x["exponents"]
    # Quarter the temperature distance and halve the order parameter.
    small = m/2
    new_gap = -a*(tau/4)*small**2/2 + b*small**4/4
    _need(2 - alpha == 2 and 16*new_gap == f0, "singular free energy")
    _need(2*beta == 1 and b*small**2 == a*tau/4, "order parameter power")
    _need(gamma == 1 and 4*below*(3*b*small**2 - a*tau/4) == 1, "response power")
    _need(delta == 3 and 8*b*small**3 == x["field"], "critical field power")
    _need(alpha + 2*beta + gamma == 2 and gamma == beta*(delta - 1), "scaling laws")

    # The ordered free-energy difference is quadratic in T - Tc - c*(P - P0).
    cp, expansion = x["cp_jump"], x["expansion_jump"]
    kappa = x["compressibility_jump"]
    curvature = 2*f0 / tau**2
    _need(cp == -tc*curvature > 0 and v*kappa == -c*c*curvature > 0,
          "response signs or magnitudes")
    _need(v*expansion == -c*curvature, "mixed derivative")
    _need(cp*c == tc*v*expansion and expansion*c == kappa, "Ehrenfest slopes")
    _need(cp*kappa == tc*v*expansion**2, "Ehrenfest jump")


def _check(i, row):
    if i < 10:
        _maxwell(i, row)
    elif i < 58:
        _clapeyron(i - 10, row)
    else:
        _landau(i - 58, row)


def verify(rows):
    _need(type(rows) is list and len(rows) == 154, "wrong phase dataset size")
    for i, row in enumerate(rows):
        _check(i, row)
    return {"maxwell": 10, "clapeyron": 48, "landau": 96, "ehrenfest": 96}


def mutations(rows):
    """Corrupt each numeric component in isolation, bypassing any digest check."""
    def reject(fn, *args):
        try:
            fn(*args)
        except ValueError:
            return 1
        raise RuntimeError("accepted a corrupt phase certificate")

    count = 0
    for i, row in enumerate(rows):
        for key, value in row.items():
            if key == "kind":
                continue
            if type(value) is str:
                count += reject(_check, i, {**row, key: str(F(value) + 1)})
                continue
            for j, number in enumerate(value):
                bad = value.copy()
                bad[j] = str(F(number) + F(1, 2**32))
                count += reject(_check, i, {**row, key: bad})
            if i < 10:
                # Displace a whole cell by one step, preserving width and grid.
                bits = 40 if key == "p" else 80 if key.endswith("_p") else 32
                moved = [str(F(n) + F(1, 2**bits)) for n in value]
                count += reject(_check, i, {**row, key: moved})
        for bad in ({**row, "extra": "1"}, {**row, "kind": ""}, {**row, "t": True},
                    {**row, "t": "2/2"}, {k: v for k, v in row.items() if k != "t"}):
            count += reject(_check, i, bad)
    for bad in (rows[:-1], rows + rows[:1], [rows[1], rows[0], *rows[2:]]):
        count += reject(verify, bad)
    return count
