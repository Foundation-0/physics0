"""Check the four tables independently, with exact polynomial and rational arithmetic."""

import json
import struct
from copy import deepcopy
from fractions import Fraction as F
from functools import cache
from itertools import product
from pathlib import Path

DATA = Path(__file__).resolve().parent / "data"
AXES = range(3)


class Invalid(ValueError):
    """A failed certificate. Optimisation cannot disable these checks."""


def require(condition, label):
    if not condition:
        raise Invalid(label)


def equal(got, expected, label):
    if got != expected:
        raise Invalid(f"{label}: got {got}, expected {expected}")


def rational(value):
    require(type(value) is str, "expected a rational string")
    result = F(value)
    equal(value, str(result), "noncanonical rational")
    return result


def vector(values, size):
    require(type(values) is list and len(values) == size, f"expected length {size}")
    return tuple(map(rational, values))


class Poly(dict):
    """Sparse polynomial. Sorted letters form a monomial, e.g. 'uuv' means u²v."""

    def __init__(self, terms):
        super().__init__((key, F(c)) for key, c in terms.items() if c)

    def __add__(self, other):
        out = self.copy()
        for key, value in poly(other).items():
            out[key] = out.get(key, 0) + value
        return Poly(out)

    __radd__ = __add__

    def __sub__(self, other):
        return self + poly(other) * -1

    def __rsub__(self, other):
        return poly(other) - self

    def __mul__(self, other):
        rhs = poly(other)
        out = {}
        for left, a in self.items():
            for right, b in rhs.items():
                key = "".join(sorted(left + right))
                out[key] = out.get(key, 0) + a * b
        return Poly(out)

    __rmul__ = __mul__

    def diff(self, axis):
        return Poly({m.replace(axis, "", 1): c * m.count(axis)
                     for m, c in self.items() if axis in m})


def poly(value):
    return value if isinstance(value, Poly) else Poly({"": value})


def variables(names):
    return tuple(Poly({letter: 1}) for letter in names)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def laplace(f, axes):
    return sum(f.diff(a).diff(a) for a in axes)


def zonal(linear, squared, degree):
    """Bonnet recurrence with the radial powers absorbed into the polynomial."""
    series = [poly(1), linear]
    for n in range(1, degree):
        term = (2*n + 1) * linear * series[n] - n * squared * series[n-1]
        series.append(term * F(1, n+1))
    return series


def integral(f):
    total = F(0)
    for m, c in f.items():
        equal(m, "t" * len(m), "univariate integrand")
        k = len(m) + 1
        total += c * (1 - (-1)**k) / k
    return total


def check_harmonics(rows):
    x = variables("xyz")
    s = dot(x, x)
    legendre = zonal(variables("t")[0], 1, 4)
    solids = zonal(x[2], s, 4)
    equal(len(rows), 5, "degree count")
    for n, row in enumerate(rows):
        equal(set(row), {"l", "solid", "gram", "legendre"}, "harmonic schema")
        require(type(row["l"]) is int and row["l"] == n, "degree ordering")
        coeffs = vector(row["legendre"], n + 1)
        equal(Poly({"t"*j: c for j, c in enumerate(coeffs)}), legendre[n], "Legendre")
        expected = sorted([m.count("x"), m.count("y"), m.count("z"), str(c)]
                          for m, c in solids[n].items())
        for term in row["solid"]:
            require(all(type(e) is int for e in term[:3]), "Cartesian exponents")
        equal(row["solid"], expected, "solid harmonic coefficients")
        h = solids[n]
        equal(laplace(h, "xyz"), {}, "interior Laplacian")
        # d_i(f r^-k) = (s d_i f - k x_i f) r^(-k-2). Work off the origin.
        k = 2*n + 1
        exterior = poly(0)
        for axis, xi in zip("xyz", x):
            first = s * h.diff(axis) - k * xi * h
            exterior += s * first.diff(axis) - (k+2) * xi * first
        equal(exterior, {}, "exterior Laplacian numerator")
        for j, reported in enumerate(vector(row["gram"], 5)):
            actual = integral(legendre[n] * legendre[j])
            equal(actual, F(2 * (j == n), 2*n + 1), "orthogonality")
            equal(reported, actual, "Gram matrix")


U = variables("uvw")
U2 = dot(U, U)


def contractions(points):
    """Accumulate coefficients of the potential in a free direction u."""
    values = [poly(0) for _ in range(4)]
    for charge, r in points:
        kernels = zonal(dot(r, U), dot(r, r) * U2, 3)
        for rank, kernel in enumerate(kernels):
            values[rank] += charge * kernel
    return values[0], values[1], 2 * values[2], 2 * values[3]


def entries(tensor, rank):
    """Recover every ordered slot by differentiation at total order rank."""
    out = []
    for indices in product("uvw", repeat=rank):
        f = tensor
        divisors = 1
        for order, axis in enumerate(indices, 1):
            f = f.diff(axis)
            divisors *= order
        out.append(f.get("", F(0)) / divisors)
    return tuple(out)


def unpack(row, expected):
    equal(set(row), {"q", "p", "quad", "oct"}, "tensor schema")
    q = rational(row["q"])
    p = vector(row["p"], 3)
    a = vector(row["quad"], 9)
    b = vector(row["oct"], 27)
    equal(sum(a[::4]), 0, "quadrupole trace")
    for i in AXES:
        equal(sum(b[9*i + 4*j] for j in AXES), 0, "octupole trace 23")
        equal(sum(b[3*i + 10*j] for j in AXES), 0, "octupole trace 13")
        equal(sum(b[i + 12*j] for j in AXES), 0, "octupole trace 12")
        for j in AXES:
            equal(a[3*i+j], a[3*j+i], "matrix symmetry")
            for k in AXES:
                value = b[9*i+3*j+k]
                equal(value, b[9*j+3*i+k], "octupole swap 12")
                equal(value, b[9*i+3*k+j], "octupole swap 23")
    for rank, slots in enumerate(((q,), p, a, b)):
        equal(slots, entries(expected[rank], rank), f"order {rank} coefficients")
    return q, p, a, b


def shift_formula(before, d):
    """Translate contracted tensors. Projection removes the raw second-moment trace."""
    q, p, quad, octupole = before
    du = dot(d, U)
    dp = dot(d, tuple(p.diff(axis) for axis in "uvw"))
    delta = -6 * du * p + 2 * dp * U2 + q * (3 * du * du - dot(d, d) * U2)
    cubic = -5 * du * quad + 15 * du * du * p - 5 * q * du * du * du
    harmonic = cubic - F(1, 10) * U2 * laplace(cubic, "uvw")
    return q, p - q * du, quad + delta, octupole + harmonic


def universal_shifts():
    # A unit charge at indeterminate x suffices by linearity in the charges.
    x, d = variables("xyz"), variables("abc")
    before = contractions([(1, x)])
    after = contractions([(1, tuple(a - b for a, b in zip(x, d)))])
    equal(shift_formula(before, d), after, "polynomial identity in source and shift")
    for tensor in before[2:]:
        equal(laplace(tensor, "uvw"), {}, "symbolic trace")
    # Even and odd parts of Delta Q(+/-e_x) recover Q and all three components of p.
    q, px, py, pz = variables("qijk")
    p = dot((px, py, pz), U)
    u = U[0]
    base = q, p, poly(0), poly(0)
    plus, minus = (shift_formula(base, (s, 0, 0)) for s in (1, -1))
    equal(plus[1] - p, -1 * q * u, "dipole necessity")
    equal((plus[2]+minus[2]) * F(1, 2), q * (3*u*u - U2), "even shift")
    odd = (plus[2] - minus[2]) * F(1, 2)
    for key, target in zip(("uu", "uv", "uw"), (-4*px, -6*py, -6*pz)):
        equal(Poly({m.replace(key, ""): c for m, c in odd.items() if key in m}),
              target, "odd shift")


def check_moment(row):
    equal(set(row), {"name", "charges", "shift", "original", "translated"}, "moment schema")
    require(type(row["name"]) is str and row["charges"], "empty configuration")
    d = vector(row["shift"], 3)
    points = []
    for source in row["charges"]:
        q, *r = vector(source, 4)
        points.append((q, r))
    shifted = [(q, [x-y for x, y in zip(r, d)]) for q, r in points]
    before = contractions(points)
    after = contractions(shifted)
    original = unpack(row["original"], before)
    translated = unpack(row["translated"], after)
    equal(after, shift_formula(before, d), "translated directional polynomials")
    q, p, a, _ = original
    equal(translated[0], q, "monopole invariance")
    for i in AXES:
        equal(translated[1][i], p[i] - q*d[i], "dipole shift")
        for j in AXES:
            value = (a[3*i+j] - 3*(d[i]*p[j] + d[j]*p[i]) + 2*dot(d, p)*(i == j)
                     + q*(3*d[i]*d[j] - dot(d, d)*(i == j)))
            equal(translated[2][3*i+j], value, "quadrupole shift")
    return points, original, translated


def check_radiator(case, direction, leading):
    points, (q, p, quad, _), moved = case
    equal((q, *p), (0, 0, 0, 0), "lower orders vanish")
    equal(moved[2], quad, "quadrupole invariance")
    equal(dot(direction, direction), 1, "observation direction")
    coefficient = sum(direction[i]*quad[3*i+j]*direction[j] for i, j in product(AXES, repeat=2))
    equal(coefficient / 2, leading, "nonzero inverse-cube coefficient")

    # Homothetic motion near t=0. The time unit can be made arbitrarily long.
    scale = Poly({"": 1, "ttt": 1})
    moving = [(w, [x * scale for x in r]) for w, r in points]
    charge, electric, quadrupole, _ = contractions(moving)
    equal(charge, {}, "neutral at all times")
    equal(electric, {}, "electric dipole identically zero")
    for i, j in ((0, 1), (1, 2), (2, 0)):
        magnetic = sum(w * (r[i]*r[j].diff("t") - r[j]*r[i].diff("t"))
                       for w, r in moving)
        equal(magnetic, {}, "magnetic dipole identically zero")
    third = quadrupole.diff("t").diff("t").diff("t")
    at_zero = Poly({m: c for m, c in third.items() if "t" not in m})
    equal(at_zero, 12 * contractions(points)[2], "quadrupole third derivative")
    # A nonzero transverse projection gives a direction with positive power.
    jerk = entries(at_zero, 2)
    n = (F(3, 5), F(4, 5), 0)
    field = tuple(dot(jerk[3*i:3*i+3], n) for i in AXES)
    require(dot(field, field) - dot(n, field)**2 > 0, "quadrupole radiation")


def round32(z):
    """Round a rational to a normal binary32 number or zero, ties to even."""
    if not z:
        return F(0)
    e = abs(z.numerator).bit_length() - z.denominator.bit_length()
    if abs(z) < F(2)**e:
        e -= 1
    require(-126 <= e < 127, "binary32 witness range")
    step = F(2)**(e - 23)
    exact = round(z / step) * step
    binary = struct.unpack(">f", struct.pack(">f", float(z)))[0]
    equal(F(binary), exact, "binary32 round trip")
    return exact


def cancellation(case, leading_rank, exact, bound):
    points, (q, p, a, b), _ = case
    radius = 10000
    equal(max(abs(r[0]) for _, r in points), 1, "unit source radius")
    rounded, direct, tail = F(0), F(0), F(0)
    for w, (x, y, z) in points:
        equal((y, z), (0, 0), "axial source")
        distance = radius - x
        equal(round32(w), w, "exact binary32 charge")
        equal(round32(x), x, "exact binary32 position")
        equal(round32(distance), distance, "exact binary32 distance")
        # At this binade the spacing is 2^-10. Even after rounding the
        # squared distance, its square root rounds back to the same distance.
        require(8192 < distance < 16384, "distance binade")
        squared = round32(distance**2)
        half = F(1, 2048)
        require((distance-half)**2 < squared < (distance+half)**2, "rounded norm")
        term = w / distance
        rounded = round32(rounded + round32(term))
        direct += term
        tail += w * x**4 / (radius**4 * distance)
    equal(rounded, 0, "complete binary32 cancellation")
    equal(direct, exact, "exact Coulomb sum")
    coefficients = [q, p[0], a[0]/2, b[0]/2]
    equal(next(i for i, c in enumerate(coefficients) if c), leading_rank, "leading rank")
    series = sum(c / radius**(k+1) for k, c in enumerate(coefficients))
    equal(series + tail, direct, "geometric remainder")
    require(0 < abs(tail/direct) <= bound, "relative truncation error")


def obstructions(cases):
    _, (q, p, a, _), moved = cases["nonneutral"]
    require(q and any(p) and moved[1] != p and moved[2] != a, "charged source changes")
    # Construct a shift to any target dipole. A single charge imposes a constraint
    # on the resulting quadrupole, so these five components cannot be chosen freely.
    target = (F(1, 7), F(-4, 3), F(5))
    shift = [(x-y)/q for x, y in zip(p, target)]
    equal(entries(shift_formula(contractions(cases["nonneutral"][0]), shift)[1], 1),
          target, "chosen dipole")
    _, (q, p, a, _), moved = cases["dipole"]
    require(q == 0 and any(p) and moved[1] == p and moved[2] != a, "neutral dipole shift")
    _, (q, p, a, b), moved = cases["octupole"]
    require(not any((q, *p, *a)) and any(b) and b == moved[3], "pure octupole")
    check_radiator(cases["linear"], (1, 0, 0), 2)
    check_radiator(cases["square"], (F(3, 5), F(4, 5), 0), F(144, 25))
    cancellation(cases["cancel-dipole"], 1, F(19048204, 1904761880952381), F(4, 10**13))
    cancellation(cases["cancel-quad"], 2, F(1, 99999999000), F(1, 10**8))


@cache
def angular_powers(beta):
    """Integrate emitted power per source time, normalised by the Larmor mean."""
    # Substitute mu=(x+beta)/L, L=1+beta*x. The azimuthal means of the
    # squared numerators for parallel and perpendicular acceleration are
    # 1-mu² and (1-beta*mu)² - (1-beta²)(1-mu²)/2, respectively.
    x = variables("t")[0]
    b = 1 - beta**2
    length = 1 + beta*x
    mu_num = x + beta
    d_num = length - beta*mu_num
    equal(d_num, poly(b), "beaming denominator")
    equal(mu_num.diff("t")*length - mu_num*length.diff("t"), poly(b), "Jacobian")
    parallel = length*length - mu_num*mu_num
    transverse = d_num*d_num - F(1, 2)*b*parallel
    # Combine L^-2 in each numerator, (L/b)^5, and dmu/dx=b/L².
    scale = F(3, 4) / b**4
    return scale*integral(transverse*length), scale*integral(parallel*length)


def check_power(row):
    fields = ("beta", "cos2", "gamma2", "ratio", "transverse", "longitudinal", "force_ratio")
    equal(set(row), set(fields), "power schema")
    beta, c2, g, power, trans, longitudinal, force = (rational(row[k]) for k in fields)
    require(0 < beta < 1 and 0 <= c2 <= 1, "kinematic domain")
    equal(g * (1-beta**2), 1, "Lorentz factor squared")
    equal(trans, g**2, "transverse acceleration")
    equal(longitudinal, g**3, "longitudinal acceleration")
    equal(angular_powers(beta), (trans, longitudinal), "integrated Lienard powers")
    equal(power, trans * (1-c2) + longitudinal * c2, "power by components")
    equal(power, g**2 * (1 + g*beta**2*c2), "factored power")
    equal((1-beta**2)**3 * power, 1-beta**2*(1-c2), "cleared Lienard identity")
    equal(force * longitudinal, trans * g**2, "equal-force acceleration substitution")
    equal(force, g, "equal-force power enhancement")
    return beta, c2


def check_laws(row):
    equal(set(row), {"dipole_mean", "quadrupole_integral", "self_force"}, "laws schema")
    # Free beta and cos²(theta). Clear gamma^6 before comparing the three forms.
    beta, c2 = variables("bc")
    gap = 1 - beta*beta
    reduced_power = 1 - beta*beta*(1-c2)
    equal(reduced_power, gap + beta*beta*c2, "factored polynomial")
    equal(reduced_power, (1-c2)*gap + c2, "component polynomial")
    mu = variables("t")[0]
    sin2 = 1 - mu * mu
    mean = integral(sin2) / 2
    quad = integral(mu * mu * sin2)
    equal(mean, F(2, 3), "Larmor prefactor")
    equal(quad, F(4, 15), "quadrupole angular integral")
    equal(rational(row["dipole_mean"]), mean, "reported dipole mean")
    equal(rational(row["quadrupole_integral"]), quad, "reported quadrupole integral")
    equal(len(row["self_force"]), 3, "self-force count")
    for sample in row["self_force"]:
        fields = ("mass", "tau", "root", "rate", "weight")
        equal(set(sample), set(fields), "self-force schema")
        m, tau, root, rate, weight = (rational(sample[k]) for k in fields)
        require(m > 0 and tau > 0 and root > 0, "unstable root")
        equal(m * (1 - tau*root), 0, "characteristic equation")
        # a(t)=w integral_t^infty exp(rate*(u-t)) F(u) du.
        # Leibniz gives a'=-w F(t)-rate*a. Check both independent coefficients.
        require(rate < 0 and weight > 0, "decaying positive future kernel")
        equal(m * (1 + tau*rate), 0, "bulk cancellation")
        equal(m * tau * weight, 1, "endpoint normalisation")
        # Unit step at t=0. At t=-tau the exponential is exp(-1);
        # the rational amplitude is strictly positive while F(-tau)=0.
        equal(rate*tau, -1, "pre-acceleration exponent")
        equal(-weight/rate, 1/m, "pre-acceleration amplitude")
        # Order reduction for a prescribed smooth force f. The residual is -tau² f''.
        f = Poly({"t": 1, "ttt": 1})
        reduced = (f + tau * f.diff("t")) * (1/m)
        equal(m * (reduced - tau*reduced.diff("t")) - f,
              -tau**2 * f.diff("t").diff("t"), "first-order reduction")


def numeric_paths(obj):
    if isinstance(obj, (list, dict)):
        for key in (obj if isinstance(obj, dict) else range(len(obj))):
            if key != "name":
                for suffix in numeric_paths(obj[key]):
                    yield (key, *suffix)
    else:
        yield ()


def reject(check, changed, label):
    try:
        check(changed)
    except Invalid:
        return 1
    raise Invalid(f"mutation survived: {label}")


def mutations(moments, cases, harmonics, powers, laws):
    """Bypass file checksums. Perturb each numeric field in representative rows."""
    killed = 0
    for check, specimen in ((check_moment, moments["rational-01"]),
                            (check_harmonics, harmonics),
                            (check_power, powers[(F(1, 2), F(1, 3))]),
                            (check_laws, laws)):
        check(specimen)
        for path in numeric_paths(specimen):
            changed = deepcopy(specimen)
            parent = changed
            for key in path[:-1]:
                parent = parent[key]
            key = path[-1]
            old = parent[key]
            parent[key] = old+1 if type(old) is int else str(F(old) + F(1, 101))
            killed += reject(check, changed, path)
    # Preserve symmetry, tracelessness and translation together. Only a
    # source-based reconstruction can distinguish these from valid moments.
    for field, indices in (("quad", (1, 3)), ("oct", (5, 7, 11, 15, 19, 21))):
        changed = deepcopy(moments["coincident"])
        for side in ("original", "translated"):
            for index in indices:
                changed[side][field][index] = "1"
        killed += reject(check_moment, changed, field)
    for key in ("root", "rate", "weight"):
        changed = deepcopy(laws)
        force = changed["self_force"][0]
        force[key] = str(-F(force[key]))
        killed += reject(check_laws, changed, key)
    for bad in ("2/2", 1.0, True):
        killed += reject(rational, bad, "encoding")
    # Substituting valid data can invalidate a witness while leaving the tensor
    # identities intact. Reordering the dipole terms alone destroys cancellation.
    for name, alternative in (("nonneutral", "dipole"), ("dipole", "linear"),
                              ("octupole", "coincident"), ("linear", "square"),
                              ("square", "linear"), ("cancel-quad", "linear")):
        killed += reject(obstructions, {**cases, name: cases[alternative]}, name)
    dipole = deepcopy(moments["cancel-dipole"])
    charges = dipole["charges"]
    charges[1], charges[2] = charges[2], charges[1]
    killed += reject(obstructions, {**cases, "cancel-dipole": check_moment(dipole)}, "order")
    return killed


def read(table):
    rows = []
    raw = (DATA / (table + ".jsonl")).read_bytes()
    for line in raw.splitlines(keepends=True):
        record = json.loads(line)
        canonical = json.dumps(record, separators=(",", ":"), sort_keys=True) + "\n"
        equal(line, canonical.encode("ascii"), f"{table} encoding")
        rows.append(record)
    return rows


def main():
    universal_shifts()
    records = read("moments")
    moments = {r["name"]: r for r in records}
    equal((len(records), len(moments)), (66, 66), "distinct configurations")
    cases = {name: check_moment(row) for name, row in moments.items()}
    obstructions(cases)
    harmonics = read("harmonics")
    check_harmonics(harmonics)
    laws, = read("laws")
    check_laws(laws)
    grid = read("powers")
    powers = {check_power(row): row for row in grid}
    speeds = {F(i, j) for i, j in product(range(1, 9), repeat=2) if i < j}
    speeds.add(F(9999, 10000))
    angles = map(F, "0 1/9 1/4 1/3 9/25 1/2 16/25 3/4 8/9 1".split())
    equal(len(grid), len(powers), "duplicate power input")
    equal(set(powers), set(product(speeds, angles)), "complete power grid")
    killed = mutations(moments, cases, harmonics, powers, laws)
    print(f"PASS configurations={len(cases)} origins={2*len(cases)} symbolic_shifts=3")
    print(f"PASS Laplacians={2*len(harmonics)} Gram={len(harmonics)**2} angular_means=1 "
          f"quadrupole_integrals=1 relativistic_integrals={2*len(speeds)} ratios={len(grid)}")
    print(f"PASS self_force={len(laws['self_force'])} radiators=2 binary32=2 "
          f"residual=0 mutations_rejected={killed}")


if __name__ == "__main__":
    main()
