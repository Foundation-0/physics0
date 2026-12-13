"""Check wave certificates by residuals and exact inequalities."""

from fractions import Fraction
from math import isqrt


def _need(ok, reason):
    if not ok:
        raise ValueError(reason)


def _number(value):
    _need(type(value) is str, "rational must be a string")
    try:
        x = Fraction(value)
    except ZeroDivisionError as exc:
        raise ValueError("zero denominator") from exc
    _need(str(x) == value, "noncanonical rational")
    return x


def _fields(obj, numeric, extra=""):
    names = numeric.split()
    _need(type(obj) is dict and set(obj) == set(names + extra.split()), "field set")
    return tuple(_number(obj[key]) for key in names)


def _derivative(k2, w2, slope, phase2, group2, product):
    # Differentiate w² - slope*k² - wp² = 0. Dividing by 2k gives
    # (w/k) dw/dk = slope. The mixed product retains its sign.
    _need(k2 > 0 and w2 > 0, "velocity domain")
    _need(k2 * phase2 == w2 and group2 * w2 == slope**2 * k2, "speed squares")
    _need(phase2 * group2 == product**2 and product == slope, "velocity product")


def _electromagnetic(em, wp2, c2):
    _need(type(em) is dict, "electromagnetic object")
    state = em.get("state")
    if state == "propagating":
        w2, k2, phase2, group2, product = _fields(em, "w2 k2 phase2 group2 product", "state")
        _need(w2 > wp2 and 0 < group2 < c2 < phase2, "speed ordering")
        _derivative(k2, w2, c2, phase2, group2, product)
        _need(group2 * w2 == c2 * (w2 - wp2) and phase2 * (w2 - wp2) == c2 * w2,
              "electromagnetic duality")
    elif state == "cutoff":
        w2, k2, group2 = _fields(em, "w2 k2 group2", "state")
        _need(w2 == wp2 and k2 == group2 == 0, "cutoff")
    elif state == "evanescent":
        w2, k2, inv, depth, eta2, re, im2, power = _fields(
            em, "w2 k2 skin_inv2 skin2 eta2 reflection_re reflection_im2 reflectance",
            "state")
        _need(0 < w2 < wp2 and k2 < 0, "no real wavenumber")
        _need(inv == -k2 and depth * inv == 1, "skin depth")
        # Eliminate the refractive index from the Fresnel amplitude.
        _need(w2 * (1 + eta2) == wp2 and eta2 > 0, "imaginary index")
        _need(wp2 * re == 2*w2 - wp2 and wp2**2 * im2 == 4*w2*(wp2 - w2), "reflection")
        _need(power == re**2 + im2 == 1, "lossless total reflection")
    else:
        raise ValueError("electromagnetic branch")
    _need(w2 - c2 * k2 == wp2, "transverse dispersion")


def _plasma(row):
    eps, mu, c2, thermal, wp2 = _fields(row, "eps0 mu0 c2 vth2 wp2", "kind species bg em")
    _need(min(eps, mu, thermal) > 0 and eps * mu * c2 == 1, "medium")
    species = row["species"]
    _need(type(species) is list and len(species) > 0, "species list")
    charge = total = 0
    for i, item in enumerate(species):
        n, q, m, ratio, kbt, w2 = _fields(item, "n q m q_over_m kBT wp2")
        _need(n > 0 and m > 0 and (q > 0 if i else q < 0), "species domain")
        _need(m * ratio == q and m * thermal == kbt, "specific charge or temperature")
        _need(eps * w2 == n * q * ratio, "species plasma frequency")
        charge += n * q
        total += w2
    _need(len(species) == 1 or charge == 0, "charge balance")
    _need(total == wp2 > 0, "frequency additivity")
    k2, w2, phase2, group2, product = _fields(row["bg"], "k2 w2 phase2 group2 product")
    _need(w2 - wp2 == 3 * thermal * k2, "warm-fluid dispersion")
    _derivative(k2, w2, 3 * thermal, phase2, group2, product)
    _electromagnetic(row["em"], wp2, c2)


def _magnetic(row):
    eps, mu, c2, field, ne, me, qe, p, c, s, r, l, u, ni, mi, qi, omega, pi2, va2 = (
        _fields(row, "eps0 mu0 c2 B ne me qe wp wc s R L upper2 "
                     "ni mi qi omega_i wpi2 alfven2", "kind"))
    _need(min(eps, mu, field, ne, me, -qe, ni, mi, qi, p, c, s) > 0,
          "magnetic domain")
    _need(eps * mu * c2 == 1 and ne * qe + ni * qi == 0, "medium or neutrality")
    _need(eps * me * p**2 == ne * qe**2 and me * c == -qe * field,
          "electron frequencies")
    _need(u - p**2 == c**2 and s**2 - c**2 == 4 * p**2, "upper hybrid or triple")
    _need(r * l == p**2 and r - l == c and r + l == s, "cutoff identities")
    _need(r * (r - c) == l * (l + c) == p**2, "circular mode quadratics")
    _need(r**2 - u == c*l, "upper-hybrid separation")
    _need(r > 0 and l > 0 and r**2 > u > max(p, c)**2 > l**2, "ordering")
    _need(mi * omega == qi * field and eps * mi * pi2 == ni * qi**2,
          "ion frequencies")
    _need(va2 * mu * ni * mi == field**2 and va2 * pi2 == c2 * omega**2,
          "Alfvén and ion cyclotron coupling")


def _streams(row):
    # y = w². Expand (y-a)² - p(y+a) with p = 2*beam2.
    has_roots = "roots" in row
    k, k2, v, v2, a, b, p, h, d, constant, disc, peak, growth, gap = _fields(
        row, "k k2 v0 v02 a beam2 wp2 center radicand constant discriminant "
             "peak_a peak_growth2 peak_square", "kind state roots" if has_roots else "kind state")
    _need(k >= 0 and v >= 0 and k*k == k2 and v*v == v2 and k2 * v2 == a,
          "beam shift")
    _need(2*b == p > 0, "equal beams")
    linear = -2*a - p
    _need(constant == a**2 - p*a and disc == linear**2 - 4*constant > 0, "quartic")
    # Substitute y=h±sqrt(d) in the original equation. Require both the
    # rational part and the coefficient of the square root to vanish.
    _need((h - a)**2 + d == p*(h + a) and 2*(h - a) == p, "algebraic roots")
    _need(4*d == disc and h > 0 and h*h - d == constant, "root signs")
    rad = d.numerator * d.denominator
    _need(has_roots == (isqrt(rad)**2 == rad), "rational root availability")
    if has_roots:
        pair = row["roots"]
        _need(type(pair) is list and len(pair) == 2, "root pair")
        lo, hi = map(_number, pair)
        _need(lo < hi and lo + hi == 2*h and lo * hi == constant, "rational roots")

    # h+sqrt(d)>0, so the constant term determines the lower root's sign.
    if constant < 0:
        _need(0 < a < p and row["state"] == "unstable", "growing mode")
    elif constant > 0:
        _need(a > p and row["state"] == "stable", "two positive roots")
    elif a == 0:
        # The zero root is a pole introduced by clearing denominators.
        _need(row["state"] == "collapsed", "zero drift")
    else:
        _need(a == p and row["state"] == "marginal", "instability boundary")
    # The peak bound sqrt(d) - h <= growth is equivalent to gap >= 0.
    _need(4*growth == b and peak == 3*growth and 0 < peak < p, "peak values")
    _need(gap == (h + growth)**2 - d == (a - peak)**2 >= 0, "global growth bound")
    _need((peak + growth)**2 == p * (peak - growth), "peak attained")


def verify(row):
    """Validate one certificate, without evaluating any generator."""
    _need(type(row) is dict and type(row.get("kind")) is str, "wave object")
    check = {"plasma": _plasma, "magnetic": _magnetic, "streams": _streams}.get(row["kind"])
    _need(check is not None, "wave kind")
    check(row)


def check_corpus(rows):
    """Require coverage of all branches among individually verified rows."""
    _need(len(rows) == 381, "wave count")
    plasma, magnetic, streams = set(), set(), set()
    peak = False
    counts = [0, 0, 0]
    for row in rows:
        if row["kind"] == "plasma":
            counts[0] += 1
            plasma.add((len(row["species"]), row["em"]["state"]))
        elif row["kind"] == "magnetic":
            c, p, l = map(_number, (row["wc"], row["wp"], row["L"]))
            counts[1] += 1
            magnetic.add((c < l, c < p))
        elif row["kind"] == "streams":
            counts[2] += 1
            streams.add((row["state"], "roots" in row))
            peak |= row["a"] == row["peak_a"]
    _need(counts == [192, 63, 126], "wave counts")
    _need(plasma == {(n, state) for n in range(1, 5)
                     for state in ("evanescent", "cutoff", "propagating")}, "wave coverage")
    _need(magnetic == {(True, True), (False, True), (False, False)}, "field coverage")
    _need(peak and streams == {("unstable", True), ("unstable", False),
                               ("stable", True), ("stable", False),
                               ("marginal", True), ("collapsed", True)}, "beam coverage")
