"""Audit the JSONL certificates using only the standard library and exact arithmetic."""

import hashlib
import itertools
import json
from fractions import Fraction as Q
from pathlib import Path

ROOT = Path(__file__).resolve().parent
IDENTITY = tuple(tuple(Q(i == j) for j in range(4)) for i in range(4))
TIME, X, Y, Z = IDENTITY
METRIC = (1, -1, -1, -1)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def add(a, b):
    return tuple(x + y for x, y in zip(a, b, strict=True))


def sub(a, b):
    return tuple(x - y for x, y in zip(a, b, strict=True))


def scale(k, v):
    return tuple(k * x for x in v)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def minkowski(a, b):
    return sum(s * x * y for s, x, y in zip(METRIC, a, b, strict=True))


def norm2(p):
    return minkowski(p, p)


def apply(matrix, v):
    return tuple(dot(row, v) for row in matrix)


def transpose(matrix):
    return tuple(zip(*matrix, strict=True))


def matmul(a, b):
    cols = transpose(b)
    return tuple(apply(cols, row) for row in a)


def eliminate(matrix):
    """Return determinant and inverse by exact row reduction with pivoting."""
    rows = [a + b for a, b in zip(matrix, IDENTITY, strict=True)]
    det = Q(1)
    for j in range(4):
        k = next((i for i in range(j, 4) if rows[i][j]), None)
        require(k is not None, "singular transform")
        if k != j:
            rows[k], rows[j] = rows[j], rows[k]
            det = -det
        pivot = rows[j][j]
        det *= pivot
        rows[j] = scale(1 / pivot, rows[j])
        for i in range(4):
            if i != j and rows[i][j]:
                rows[i] = sub(rows[i], scale(rows[i][j], rows[j]))
    return det, tuple(row[4:] for row in rows)


def lorentz(matrix):
    """Check all sixteen Gram entries, orientation and time orientation."""
    require(len(matrix) == 4 and all(len(r) == 4 for r in matrix), "shape")
    cols = transpose(matrix)
    for i, a in enumerate(cols):
        for j, b in enumerate(cols):
            require(minkowski(a, b) == (METRIC[i] if i == j else 0), "metric")
    det, inverse = eliminate(matrix)
    require(det == 1 and matrix[0][0] >= 1, "improper or past-directed transform")
    return inverse


def boost(g, w):
    """Canonical boost specified by a future unit four-velocity (g, w)."""
    require(g >= 1 and g * g - dot(w, w) == 1, "four-velocity")
    # Two Minkowski reflections H(e0 + U) H(e0) send e0 to U.
    normal = (1 + g, *w)
    denom = norm2(normal)
    columns = []
    for v in (scale(-1, TIME), X, Y, Z):
        projection = 2 * minkowski(v, normal) / denom
        columns.append(sub(v, scale(projection, normal)))
    return transpose(columns)


def light_factors(u):
    # In the two null directions the eigenvalues are d and 1/d.
    require(abs(u) < 1, "half-rapidity outside open interval")
    d = (1 + u) / (1 - u)
    g, h = (d + 1 / d) / 2, (d - 1 / d) / 2
    require(g**2 - h**2 == 1 and h == 2 * u / (1 - u**2), "hyperbola")
    require(g * (1 - u**2) == 1 + u**2 and abs(h) < g, "gamma")
    return g, h


def directed(u, axis):
    require(len(axis) == 3 and dot(axis, axis) == 1, "unit axis")
    g, h = light_factors(u)
    return boost(g, scale(h, axis))


def check_boost(u, axis, beta, gamma, matrix, inverse):
    require(matrix == directed(u, axis), "boost entries")
    require(gamma == matrix[0][0] and beta * (1 + u**2) == 2 * u, "speed")
    require(abs(beta) < 1 and gamma**2 * (1 - beta**2) == 1, "normalization")
    require(inverse == lorentz(matrix) == directed(-u, axis), "inverse boost")
    require(matmul(matrix, inverse) == matmul(inverse, matrix) == IDENTITY, "inverse")


def check_collinear(u1, u2, beta1, beta2, u, beta, galilean):
    g1, h1 = light_factors(u1)
    g2, h2 = light_factors(u2)
    g, h = light_factors(u)
    require((g1 * beta1, g2 * beta2, g * beta) == (h1, h2, h), "input speeds")
    require(u * (1 + u1 * u2) == u1 + u2, "rapidity composition")
    require(galilean == beta1 + beta2 == beta * (1 + beta1 * beta2), "Einstein law")
    require((g, h) == (g1 * g2 + h1 * h2, g1 * h2 + g2 * h1), "boost product")
    require(abs(beta) < 1 and abs(u) < 1, "closure")
    if (beta1, beta2) == (Q(3, 5), Q(4, 5)):
        require(galilean == Q(7, 5) > 1 > beta == Q(35, 37), "Galilean witness")


def check_wigner(ux, uy, bx, by, product, commutator, effective,
                 rotation, cos, sin, tan):
    gx, hx = light_factors(ux)
    gy, hy = light_factors(uy)
    require((gx * bx, gy * by) == (hx, hy), "orthogonal speeds")
    x = directed(ux, X[1:])
    y = directed(uy, Y[1:])
    m, reverse = matmul(y, x), matmul(x, y)
    require(m == product and reverse == transpose(m), "ordered boosts")
    lorentz(m)
    delta = tuple(sub(a, b) for a, b in zip(m, reverse, strict=True))
    nonzero = hx * hy != 0
    require(commutator == delta and delta[2][1] == hx * hy, "commutator")
    require((m != transpose(m)) == nonzero, "pure boost symmetry")
    g = m[0][0]
    v = scale(1 / g, apply(m, TIME)[1:])
    u = scale(1 / g, apply(reverse, TIME)[1:])
    require(v == (bx / gy, by, 0) and u == (bx, by / gx, 0), "velocity order")
    require((u != v) == nonzero and u == effective, "noncommutativity")

    # R fixes the time row, so M and its right boost have the same first row.
    b = boost(g, scale(g, effective))
    r = matmul(m, lorentz(b))
    require(rotation == r and matmul(r, b) == m, "right polar factorization")
    require(lorentz(r) == transpose(r), "spatial orthogonality")
    require(r == (TIME, (0, cos, -sin, 0), (0, sin, cos, 0), Z), "xy rotation")
    require(cos**2 + sin**2 == 1 and cos > 0 and (sin != 0) == nonzero, "angle")
    require((1 + g) * cos == gx + gy and (1 + g) * sin == hx * hy, "rotation entries")
    require(tan * cos == sin and tan * (gx + gy) == hx * hy, "Wigner tangent")
    require(sin == ux * uy * (1 + cos), "half-angle")
    if nonzero:
        wrong = hx * hy / (gx + gy + gx * gy - 1)
        require(wrong != tan, "spurious tangent denominator")
        if (bx, by) == (Q(3, 5), Q(4, 5)):
            require((tan, wrong) == (Q(12, 35), Q(1, 4)), "tangent counterexample")


def cayley(a):
    x, y, z = a
    minus = (TIME, (0, 1, z, -y), (0, -z, 1, x), (0, y, -x, 1))
    # Use rational entries for the entire elimination, even identity pivots.
    minus = tuple(tuple(map(Q, row)) for row in minus)
    det, inv = eliminate(minus)
    require(det == 1 + dot(a, a), "Cayley denominator")
    r = matmul(inv, transpose(minus))
    require(lorentz(r) == transpose(r) and apply(r, TIME) == TIME, "Cayley rotation")
    return r


def check_chain(steps, matrix, inputs, outputs, intervals):
    require(len(steps) >= 2 and len(inputs) == 3, "chain length")
    require(tuple(map(norm2, inputs)) == intervals, "input intervals")
    require(intervals[0] > 0 == intervals[1] > intervals[2], "causal classes")
    require(inputs[0][0] > 0 and inputs[1][0] > 0, "initial time")
    transform = IDENTITY
    current = inputs
    kinds = set()
    for step in steps:
        if set(step) == {"cayley"}:
            change = cayley(step["cayley"])
            kinds.add("rotation")
        else:
            require(set(step) == {"u", "axis"}, "unknown step")
            change = directed(**step)
            lorentz(change)
            kinds.add("boost")
        transform = matmul(change, transform)
        current = tuple(apply(change, p) for p in current)
        require(tuple(map(norm2, current)) == intervals, "intermediate intervals")
        require(current[0][0] > 0 and current[1][0] > 0, "future cone")
    require(len(kinds) == 2 and transform == matrix, "mixed chain product")
    require(current == outputs == tuple(apply(matrix, v) for v in inputs), "chain output")
    inverse = lorentz(matrix)
    require(tuple(apply(inverse, v) for v in outputs) == inputs, "chain round trip")


def reaction(particles, masses):
    p1, p2, p3, p4 = particles
    require(all(p[0] > 0 for p in particles), "future momenta")
    require(tuple(map(norm2, particles)) == tuple(m * m for m in masses), "mass shell")
    require(add(p1, p2) == add(p3, p4), "momentum conservation")
    stu = tuple(map(norm2, (add(p1, p2), sub(p1, p3), sub(p1, p4))))
    require(sum(stu) == dot(masses, masses), "Mandelstam sum")
    return stu


def check_scattering(kind, masses, cm, lab, to_lab, stu):
    require(len(masses) == 4 and min(masses) > 0, "massive scattering")
    if kind == "elastic":
        require(masses[:2] == masses[2:], "elastic masses")
    else:
        require(kind == "inelastic" and len(set(masses)) == 4, "inelastic masses")
    require(reaction(cm, masses) == reaction(lab, masses) == stu, "frame invariance")
    center = add(cm[0], cm[1])
    require(center[1:] == (0, 0, 0), "center of momentum")
    total = add(lab[0], lab[1])
    g, *w = scale(1 / center[0], total)
    to_cm = boost(g, scale(-1, w))
    require(to_cm == lorentz(to_lab), "derive CM boost from total momentum")
    require(tuple(apply(to_cm, p) for p in lab) == cm, "lab to CM")
    require(tuple(apply(to_lab, p) for p in cm) == lab, "CM to lab")


def check_compton(mass, energy, cos, sin, scattered, recoil, shift):
    require(mass > 0 and energy >= scattered > 0, "Compton energies")
    require(cos**2 + sin**2 == 1, "photon direction")
    electron = scale(mass, TIME)
    incoming = (energy, energy, 0, 0)
    outgoing = (scattered, scattered * cos, scattered * sin, 0)
    reaction((electron, incoming, recoil, outgoing), (mass, 0, mass, 0))
    require(shift == 1 / scattered - 1 / energy == (1 - cos) / mass, "Compton shift")


def check_annihilation(mass, p1, p2, total2, lower):
    require(mass > 0 and min(p1[0], p2[0]) > 0, "future massive pair")
    require(norm2(p1) == norm2(p2) == mass**2, "equal masses")
    rest = boost(p1[0] / mass, scale(-1 / mass, p1[1:]))
    require(apply(rest, p1) == scale(mass, TIME), "first rest frame")
    q = apply(rest, p2)
    require(q[0] >= mass and norm2(q) == mass**2, "second rest energy bound")
    require(total2 == norm2(add(p1, p2)) == 2 * mass * (mass + q[0]), "total square")
    require(total2 >= lower == 4 * mass**2 > 0, "single photon obstruction")
    require((total2 == lower) == (p1 == p2), "threshold equality")


def nearest(value, precision):
    """Round the finite normal-range witnesses to nearest, ties to even."""
    if not value:
        return Q(0)
    exponent = abs(value.numerator).bit_length() - value.denominator.bit_length()
    if abs(value) < Q(2)**exponent:
        exponent -= 1
    limit = {24: 126, 53: 1022}[precision]
    require(-limit <= exponent <= limit, "outside tested exponent range")
    quantum = Q(2)**(exponent - precision + 1)
    return round(value / quantum) * quantum


def check_drift(case, bits, beta, gap, p, mass2, rounded_beta, rounded_gap,
                rounded_p, left_mass2, grouped_mass2):
    require(bits in (32, 64) and case in ("midpoint", "axial", "split"), "drift case")
    precision = 24 if bits == 32 else 53

    def rnd(v):
        return nearest(v, precision)

    require(gap == 1 - beta**2 > 0 and beta > 0, "speed gap")
    require(mass2 == norm2(p) == p[0]**2 * gap > 0 and p[0] > 0, "positive mass")
    direction = (Q(45, 53), Q(28, 53), 0) if case == "split" else (1, 0, 0)
    require(p[1:] == scale(beta * p[0], direction), "momentum direction")
    if case == "midpoint":
        require(beta == 1 - Q(1, 2**25) and p[0] == 4096, "binary32 midpoint")
        require(gap == Q(2**26 - 1, 2**50) and gap.numerator % 4 == 3, "irrational gamma")
    else:
        d = 2**(13 if bits == 32 else 28)
        g, h = light_factors(Q(d - 1, d + 1))
        require(p[0] == g and beta == h / g and mass2 == 1, "unit-mass boost")
    require(rounded_beta == rnd(beta) and rounded_p == tuple(map(rnd, p)), "input rounding")
    require(rounded_gap == rnd(1 - rnd(rounded_beta**2)), "rounded gap")
    e, x, y, z = (rnd(value**2) for value in rounded_p)
    require(left_mass2 == rnd(rnd(rnd(e - x) - y) - z), "left association")
    require(grouped_mass2 == rnd(e - rnd(rnd(x + y) + z)), "grouped spatial norm")
    if bits == 64 and case == "midpoint":
        require(rounded_gap == gap and left_mass2 == grouped_mass2 == mass2, "control")
    else:
        require(rounded_beta == 1 and rounded_gap == grouped_mass2 == 0, "collapse")
        negative = Q(-1, 2) if bits == 32 else Q(-1)
        require(left_mass2 == (negative if case == "split" else 0), "mass drift")


FAMILIES = {
    "annihilation": (64, check_annihilation),
    "boosts": (136, check_boost),
    "chains": (24, check_chain),
    "collinear": (289, check_collinear),
    "compton": (72, check_compton),
    "drift": (6, check_drift),
    "scattering": (96, check_scattering),
    "wigner": (289, check_wigner),
}


def decode(item):
    if isinstance(item, dict):
        return {k: v if k in ("kind", "case") else decode(v) for k, v in item.items()}
    if isinstance(item, list):
        return tuple(map(decode, item))
    require(isinstance(item, str), "expected string-encoded rational")
    q = Q(item)
    require(str(q) == item, "noncanonical rational")
    return q


def read_certificates():
    files = sorted((ROOT / "data").glob("*.jsonl"))
    require([p.stem for p in files] == sorted(FAMILIES), "file set")
    manifest = []
    records = {}
    for path in files:
        raw = path.read_bytes()
        digest = hashlib.sha256(raw).hexdigest()
        manifest.append(f"{digest}  data/{path.name}\n")
        count, check = FAMILIES[path.stem]
        rows = []
        lines = raw.decode("ascii").splitlines(keepends=True)
        require(len(set(lines)) == len(lines) == count, f"{path.name} coverage")
        for index, line in enumerate(lines, 1):
            try:
                data = json.loads(line)
                canonical = json.dumps(data, sort_keys=True, separators=(",", ":")) + "\n"
                require(line == canonical, "noncanonical JSON")
                row = decode(data)
                check(**row)
            except (ValueError, TypeError, ArithmeticError, KeyError, IndexError) as exc:
                raise ValueError(f"{path.name} line {index}: {exc}") from exc
            rows.append(row)
        records[path.stem] = rows
    require((ROOT / "SHA256SUMS").read_bytes() == "".join(manifest).encode("ascii"),
            "manifest mismatch")
    return records


def coverage(rows):
    grid = {r["u"] for r in rows["boosts"]}
    axes = {r["axis"] for r in rows["boosts"]}
    require(len(grid) == 17 and len(axes) == 8 and grid == {-u for u in grid}, "grid")
    require({Q(1, 3), Q(1, 2), Q(0)} <= grid, "missing witness")
    for name, a, b in (("collinear", "u1", "u2"), ("wigner", "ux", "uy")):
        require({(r[a], r[b]) for r in rows[name]} == set(itertools.product(grid, repeat=2)),
                f"incomplete {name} grid")
    require(sum(abs(r["galilean"]) > 1 for r in rows["collinear"]) == 122, "Galilean cases")
    require(sum(r["sin"] != 0 for r in rows["wigner"]) == 256, "rotation cases")
    require(sum(r["kind"] == "inelastic" for r in rows["scattering"]) == 48, "channels")
    require(sum(r["total2"] == r["lower"] for r in rows["annihilation"]) == 16, "thresholds")
    require({(r["case"], r["bits"]) for r in rows["drift"]} ==
            set(itertools.product(("midpoint", "axial", "split"), (32, 64))), "precision cases")
    require(any(r["inputs"][2][0] * r["outputs"][2][0] < 0 for r in rows["chains"]),
            "spacelike time reversal")


def corruptions(value, path=""):
    """Change one leaf at a time, leaving surrounding structure intact."""
    if isinstance(value, dict):
        for key, item in value.items():
            for location, changed in corruptions(item, f"{path}.{key}"):
                yield location, {**value, key: changed}
    elif isinstance(value, tuple):
        for i, item in enumerate(value):
            for location, changed in corruptions(item, f"{path}[{i}]"):
                yield location, value[:i] + (changed,) + value[i + 1:]
    else:
        yield path, "invalid" if isinstance(value, str) else value + Q(1, 101)


def mutation_tests(rows):
    rejected = 0
    for family, (_, check) in FAMILIES.items():
        samples = rows[family][:1]
        if family == "drift":
            samples = rows[family]
        elif family in ("chains", "scattering", "wigner"):
            samples += rows[family][-1:]
        for sample in samples:
            for location, changed in corruptions(sample):
                try:
                    check(**changed)
                except ValueError:
                    rejected += 1
                else:
                    raise ValueError(f"undetected mutation in {family}{location}")
    return rejected


if __name__ == "__main__":
    certificates = read_certificates()
    coverage(certificates)
    mutations = mutation_tests(certificates)
    total = sum(map(len, certificates.values()))
    print(f"Exact verification PASS ({total} records, {mutations} mutations rejected)")
