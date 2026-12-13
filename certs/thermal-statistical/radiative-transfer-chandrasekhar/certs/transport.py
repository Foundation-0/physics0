"""Independent face, cell and angular balance checks in rational arithmetic."""

from fractions import Fraction
from math import ceil


def require(condition, message):
    if not condition:
        raise ValueError(message)


def rational(text):
    require(type(text) is str, "expected a rational string")
    numerator, slash, denominator = text.partition("/")
    divisor = int(denominator) if slash else 1
    require(divisor > 0, "expected a positive denominator")
    value = Fraction(int(numerator), divisor)
    require(str(value) == text, "noncanonical fraction")
    return value


def vector(row, size, name):
    require(type(row) is list and (size is None or len(row) == size),
            f"wrong shape for {name}")
    return [rational(item) for item in row]


def widths(record):
    dt = vector(record["dt"], None, "dt")
    require(len(dt) >= 2 and min(dt) > 0, "expected multiple positive cell widths")
    return dt


def sign(value):
    return (value > 0) - (value < 0)


def scatter(record):
    """Check each ray's streaming loss against its net collision rate."""
    dt = widths(record)
    mu = vector(record["mu"], None, "mu")
    p = len(mu)
    require(p in (1, 2) and 0 < min(mu) and max(mu) < 1 and mu == sorted(set(mu)),
            "invalid positive directions")
    w = vector(record["w"], p, "w")
    require(min(w) > 0 and sum(w) == 1, "invalid pair weights")
    m2 = sum(weight * m**2 for weight, m in zip(w, mu))
    require(p == 1 or 3 * m2 == 1, "S4 second moment")
    source = vector(record["source"], len(dt), "source")
    flux = rational(record["flux"])

    def faces(name):
        rows = record[name]
        require(type(rows) is list and len(rows) == len(dt) + 1, f"wrong {name} face count")
        return [vector(row, p, name) for row in rows]

    plus, minus = faces("plus"), faces("minus")
    isotropic = True
    for i, (a, b) in enumerate(zip(plus, minus)):
        require(min(a + b) >= 0, f"negative intensity on face {i}")
        # The common factor 1/2 cancels in the Eddington ratio.
        j2 = sum(w[k] * (a[k] + b[k]) for k in range(p))
        k2 = sum(w[k] * mu[k]**2 * (a[k] + b[k]) for k in range(p))
        h2 = sum(w[k] * mu[k] * (a[k] - b[k]) for k in range(p))
        require(j2 > 0 and 0 <= k2 / j2 <= 1, f"unrealizable moments on face {i}")
        require(h2 == 2 * flux, f"flux drift on face {i}")
        if min(a + b) == max(a + b):
            require(k2 == m2 * j2, "isotropic Eddington factor")
        else:
            isotropic = False

    for i, t in enumerate(dt):
        s = source[i]
        outgoing = sum(w[k] * (plus[i+1][k] + minus[i][k]) for k in range(p))
        require(2 * s == outgoing, f"nonconservative source in cell {i}")
        for k, m in enumerate(mu):
            rays = ((plus[i][k], plus[i+1][k]), (minus[i+1][k], minus[i][k]))
            for incident, emergent in rays:
                require(m * (incident - emergent) == t * (emergent - s),
                        f"step balance in cell {i}, pair {k}")
    return f"step{2*p}_slabs", "isotropic" if isotropic else sign(flux), len(dt)


def gauss2(record):
    """Use I± = J ± sqrt(3) H without approximating a node or intensity."""
    dt = widths(record)
    j, h, k = (vector(record[key], len(dt) + 1, key)
               for key in ("mean", "flux", "second"))
    for i, (mean, flux, second) in enumerate(zip(j, h, k)):
        require(mean > 0 and mean**2 >= 3 * flux**2, f"negative Gauss ray on face {i}")
        require(3 * second == mean, f"Gauss closure on face {i}")
    for i, t in enumerate(dt):
        # At mu = ±1/sqrt(3) the constant and radical coefficients
        # of the diamond-difference residual must vanish separately.
        require(h[i+1] == h[i], f"Gauss flux drift in cell {i}")
        require(2 * (j[i+1] - j[i]) + 3 * t * (h[i+1] + h[i]) == 0,
                f"Gauss angular balance in cell {i}")
        require(k[i+1] - k[i] == -t * h[i], f"second moment balance in cell {i}")
    return "gauss2_slabs", sign(h[0]), len(dt)


def cell(record):
    m, t, incoming, s, dd, step = (rational(record[key]) for key in
                                    ("mu", "dt", "incoming", "source", "dd", "step"))
    require(0 < m < 1 and t > 0 and incoming > 0 and s >= 0, "invalid cell inputs")
    require(m * (incoming - dd) == t * ((incoming + dd) / 2 - s), "diamond balance")
    require(m * (incoming - step) == t * (step - s) and step > 0, "positive step balance")
    if s == 0:
        require(sign(dd) == sign(2 * m - t), "wrong absorber diamond sign")
    return "cell_tests", "source" if s else sign(dd), 1


def beer(record):
    m, n = rational(record["mu"]), record["terms"]
    require(0 < m < 1 and type(n) is int and 4 <= n <= 40 and n % 2 == 0,
            "invalid attenuation direction or Taylor order")
    dt = widths(record)
    values = vector(record["intensity"], len(dt) + 1, "intensity")
    x, previous_lower = Fraction(0), Fraction(1)
    for i, t in enumerate(dt):
        x += t / m
        require(x <= 32, "optical path outside certificate range")
        # Bound exp(-x/k) on [0,1], then use positivity to raise both
        # endpoints to the k-th power. Remain in Q even for thick slabs.
        k = ceil(x)
        term = upper = Fraction(1)
        for order in range(1, n + 1):
            term *= -x / (k * order)
            upper += term
        lower, upper = (upper - term)**k, upper**k
        require(0 < lower < upper < previous_lower, f"unseparated exponential bounds at {i+1}")
        previous_lower = lower
        a, b = values[i:i+2]
        require(0 < b < a and m * (a - b) == t * b, f"step attenuation in cell {i}")
        require(values[0] * upper < b, f"step attenuation below exponential at {i+1}")
    return "beer_slabs", "thick" if x > 2 else "thin", len(dt)


SCHEMAS = {
    "scatter": (scatter, "mu w dt plus minus source flux"),
    "gauss2": (gauss2, "dt mean flux second"),
    "cell": (cell, "mu dt incoming source dd step"),
    "beer": (beer, "mu dt intensity terms"),
}


def check(record):
    require(type(record) is dict and type(record.get("kind")) is str, "invalid record")
    kind = record["kind"]
    require(kind in SCHEMAS, "unknown transport kind")
    function, keys = SCHEMAS[kind]
    require(record.keys() == {"kind", *keys.split()}, f"wrong {kind} fields")
    return function(record)


def verify(records):
    coverage = {
        "step2_slabs": {-1, 1, "isotropic"},
        "step4_slabs": {-1, 1, "isotropic"},
        "gauss2_slabs": {-1, 0, 1},
        "cell_tests": {-1, 0, 1, "source"},
        "beer_slabs": {"thin", "thick"},
    }
    counts = dict.fromkeys(coverage, 0)
    counts.update(flux_cells=0, eddington_faces=0, dd_negative=0, beer_cells=0)
    for line, record in enumerate(records, 1):
        try:
            family, case, size = check(record)
        except ValueError as error:
            raise ValueError(f"transport record {line} failed ({error})") from error
        coverage[family].discard(case)
        counts[family] += 1
        if family == "cell_tests":
            counts["dd_negative"] += case == -1
        elif family == "beer_slabs":
            counts["beer_cells"] += size
        else:
            counts["flux_cells"] += size
            counts["eddington_faces"] += size + 1
    for family, missing in coverage.items():
        require(not missing, f"incomplete {family} coverage")
    return counts


def perturb(value):
    """Change one scalar at a time and exercise truncation at each array depth."""
    if type(value) is list:
        yield value[:-1]
        for index, item in enumerate(value):
            for replacement in perturb(item):
                yield value[:index] + [replacement] + value[index+1:]
    elif type(value) is int:
        yield value + 1
    else:
        yield str(rational(value) + 1)


def mutations(records):
    """Bypass file integrity checks and challenge the physics directly."""
    examples = {}
    for record in records:
        family, case, _ = check(record)
        examples.setdefault((family, case), record)

    killed = 0

    def reject(record):
        nonlocal killed
        try:
            check(record)
        except ValueError:
            killed += 1
            return
        raise ValueError(f"transport mutation survived in {record['kind']}")

    # Use nonzero currents so each width influences at least one ray.
    for key in (("step2_slabs", 1), ("step4_slabs", -1), ("gauss2_slabs", 1),
                ("cell_tests", -1), ("cell_tests", 0), ("cell_tests", 1),
                ("beer_slabs", "thin"), ("beer_slabs", "thick")):
        row = examples[key]
        reject(dict(row, unexpected="0"))
        for field, value in row.items():
            if field != "kind":
                for changed in perturb(value):
                    reject({**row, field: changed})

    # Preserve the moment equations but drive one reconstructed ray negative.
    row = examples["gauss2_slabs", 1]
    means = list(map(rational, row["mean"]))
    shift = min(means) - rational(row["flux"][0])
    shifted = [v - shift for v in means]
    reject(dict(row, mean=list(map(str, shifted)), second=[str(v / 3) for v in shifted]))

    # Constant rays make the transport equations insensitive to the weights.
    row = examples["step4_slabs", "isotropic"]
    a = rational(row["w"][0]) / 2
    reject(dict(row, w=[str(a), str(1 - a)]))
    row = examples["cell_tests", -1]
    for source in (0, "0/2", "1/0", "-1"):
        reject(dict(row, source=source))
    reject(dict(examples["cell_tests", "source"], source="0"))
    return killed
