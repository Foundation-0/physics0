"""Exact number statistics, canonical transformations and positivity witnesses."""

from fractions import Fraction as F

HALF = F(1, 2)
BOUND = F(1, 4)
GRID = sorted({F(p, q) for p in range(1, 11) for q in range(1, 11)}
              | {F(1, 257), F(577, 408), F(257)})


def _require(condition, message):
    if not condition:
        raise ValueError(message)


def _rational(value):
    _require(type(value) in (int, F), "exact rational required")
    return F(value)


def _positive(value):
    value = _rational(value)
    _require(value > 0, "positive rational required")
    return value


def statistics(family, parameter):
    """Use the probability generating function G at z = 1 + t.

    In each case (1 + slope*t) G' = m G and G(1) = 1. One differentiation
    gives the second factorial moment. No infinite tail is discarded.
    """
    m = _positive(parameter)
    if family == "coherent":       # exp(m*t)
        slope = 0
    elif family == "thermal":      # 1/(1 - m*t)
        slope = -m
    elif family == "fock" and m.denominator == 1:  # (1 + t)^m
        slope = 1
    else:
        raise ValueError("expected coherent, thermal or positive integer Fock state")
    factorial2 = (m - slope) * m
    second = factorial2 + m
    variance = second - m * m

    # For the coherent representative alpha = sqrt(m)*(3+4i)/5 both
    # subtractions are nonzero. Diagonal states have <a> = <a^2> = 0.
    displacement = m if family == "coherent" else F(0)
    real_a2 = F(9 - 16, 25) * displacement
    vx = m + HALF + real_a2 - F(18, 25) * displacement
    vp = m + HALF - real_a2 - F(32, 25) * displacement
    return {
        "family": family, "parameter": str(m), "mean": str(m),
        "factorial2": str(factorial2), "second": str(second),
        "variance": str(variance), "mandel": str((variance - m) / m),
        "var_x": str(vx), "var_p": str(vp), "product": str(vx * vp),
    }


def squeezing(s):
    """Invert b = u*a + v*a† and take vacuum norms in the b basis."""
    s = _positive(s)
    u, v = (s + 1 / s) / 2, (s - 1 / s) / 2
    vx, vp = (u - v)**2 / 2, (u + v)**2 / 2
    return {
        "s": str(s), "u": str(u), "v": str(v), "commutator": str(u*u - v*v),
        "var_x": str(vx), "var_p": str(vp), "product": str(vx * vp),
    }


def mixing(u, v):
    """Compute [b,b†] from [x_b,p_b]/i with exact real and imaginary pairs."""
    a, b = map(_rational, u)
    c, d = map(_rational, v)
    # x_b = (a+c)x + (d-b)p, p_b = (b+d)x + (a-c)p
    coeff = (a + c) * (a - c) - (d - b) * (b + d)
    return {
        "u": [str(a), str(b)], "v": [str(c), str(d)],
        "commutator": str(coeff), "defect": str(coeff - 1),
        "canonical": int(coeff == 1),
    }


def subheisenberg(var_x, var_p):
    """Produce a negative squared norm for a proposed sub-bound pair."""
    vx, vp = _positive(var_x), _positive(var_p)
    _require(vx * vp < BOUND, "pair must violate the uncertainty bound")
    # ||(delta p - i lambda delta x) psi||^2, with [x,p] = i.
    lam = HALF / vx
    norm2 = vp - lam + lam * lam * vx
    return {
        "var_x": str(vx), "var_p": str(vp), "product": str(vx * vp),
        "lambda": str(lam), "norm2": str(norm2),
    }


def _populations():
    for m in GRID:
        yield "coherent", m
        yield "thermal", m
    for n in range(1, 33):
        yield "fock", F(n)


def _mixes():
    # Rotate independently by two rational unit phases, then perturb |u|.
    for s in GRID:
        u, v = (s + 1 / s) / 2, (s - 1 / s) / 2
        for weight in (F(1), F(256, 257), F(258, 257)):
            r = weight * u
            yield (3*r/5, 4*r/5), (5*v/13, 12*v/13)
    yield (0, 0), (0, 0)
    yield (0, 0), (0, 1)


def _violations():
    for s in GRID:
        for loss in (HALF, F(1, 2**64)):
            yield HALF / s**2, HALF * s**2 * (1 - loss)


def generate():
    return {
        "statistics": [statistics(*args) for args in _populations()],
        "squeezing": [squeezing(s) for s in GRID],
        "mixing": [mixing(*args) for args in _mixes()],
        "subheisenberg": [subheisenberg(*args) for args in _violations()],
    }


def _read(row, fields, **labels):
    """Validate the schema and canonical rational text before arithmetic."""
    keys = fields.split()
    _require(row.keys() == set(keys).union(labels), "unexpected record fields")
    for key, label in labels.items():
        _require(row[key] == label, f"wrong {key}")
    values = [F(row[key]) for key in keys]
    for key, value in zip(keys, values):
        _require(row[key] == str(value), f"noncanonical rational {key}")
    return values


def _check_population(row, family, m):
    fields = "mean factorial2 second variance mandel var_x var_p product"
    mean, f2, second, var, q, vx, vp, product = _read(
        row, fields, family=family, parameter=str(m))
    # Independently shift the number-distribution sums by one level.
    if family == "coherent":  # (k+1) P(k+1) = m P(k)
        _require(mean == m and f2 == m * mean, "Poisson moments")
        _require(var == m and q == 0, "Poisson dispersion")
    elif family == "thermal":  # P(k+1) = r P(k)
        r = m / (1 + m)
        _require(mean == r * (mean + 1) and f2 == r * (f2 + 2 * mean),
                 "geometric moments")
        _require(var == m + m*m and q == m > 0, "thermal bunching")
    else:
        _require(mean == m and second == m*m, "number eigenstate")
        _require(var == 0 and q == -1, "sub-Poissonian dispersion")
    _require(second == f2 + mean and var == second - mean**2, "number moments")
    _require(q * mean == var - mean, "Mandel definition")

    # c = a - alpha kills a coherent state for any phase. For a diagonal
    # state c = a. In both cases <c^2> = 0 and [c,c†] = 1.
    occupation = 0 if family == "coherent" else mean
    _require(vx == vp == occupation + HALF, "centred quadratures")
    _require(product == vx * vp >= BOUND, "uncertainty product")
    _require((product == BOUND) == (family == "coherent"), "saturation")


def verify(datasets):
    """Check each record by identities independent of the generators."""
    try:
        for row, args in zip(datasets["statistics"], _populations(), strict=True):
            _check_population(row, *args)

        for row, s in zip(datasets["squeezing"], GRID, strict=True):
            u, v, comm, vx, vp, product = _read(
                row, "u v commutator var_x var_p product", s=str(s))
            _require(u + v == s and (u - v) * s == 1, "inverse squeeze")
            _require(comm == (u + v) * (u - v) == 1, "canonical squeeze")
            _require(vx * s**2 == HALF and 2 * vp == s**2, "squeezed variances")
            _require(product == vx * vp == BOUND, "squeezed area")

        for row, (u, v) in zip(datasets["mixing"], _mixes(), strict=True):
            # In [u a + v a†, conj(u) a† + conj(v) a], like letters commute.
            det = sum(t*t for t in u) - sum(t*t for t in v)
            _require(type(row["canonical"]) is int, "canonical flag type")
            comm, defect = _read(row, "commutator defect", u=list(map(str, u)),
                                 v=list(map(str, v)), canonical=int(det == 1))
            _require(comm == det and defect == det - 1, "mixing defect")
            _require((comm == 1) == (defect == 0), "canonical equivalence")

        for row, (vx, vp) in zip(datasets["subheisenberg"], _violations(), strict=True):
            product, lam, norm2 = _read(row, "product lambda norm2",
                                        var_x=str(vx), var_p=str(vp))
            _require(0 < product == vx * vp < BOUND, "invalid violation")
            _require(2 * lam * vx == 1, "norm minimiser")
            _require(vx * norm2 == product - BOUND < 0, "positivity contradiction")
    except (KeyError, TypeError, AttributeError, ZeroDivisionError) as exc:
        raise ValueError("malformed state certificate") from exc


def mutations():
    yield "statistics", 0, "factorial2", "0"
    yield "statistics", 0, "mandel", "-1"
    yield "statistics", 0, "var_x", "1/3"
    yield "statistics", 1, "variance", "0"
    yield "statistics", 1, "mandel", "0"
    yield "statistics", 2 * len(GRID), "mandel", "0"
    yield "squeezing", 0, "v", "0"
    yield "squeezing", 0, "commutator", "-1"
    yield "squeezing", 0, "var_p", "1/2"
    yield "squeezing", 0, "product", "1/5"
    yield "mixing", 0, "canonical", 0
    yield "mixing", 1, "defect", "0"
    yield "mixing", 2, "commutator", "1"
    yield "subheisenberg", 0, "lambda", "1"
    yield "subheisenberg", 1, "norm2", "0"
    yield "subheisenberg", 1, "product", "1/4"
