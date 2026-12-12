"""Independent verification. All numerical decisions here are integer or rational."""

from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
import json
from math import gcd, lcm
from pathlib import Path
from re import fullmatch
import runpy


BASE = Path(__file__).resolve().parent
TABLES = ("binary32", "critical", "phase", "reduced", "spinodal", "wall")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def decode(payload):
    rows = []
    for line in payload.splitlines(keepends=True):
        row = json.loads(line)
        expected = json.dumps(row, sort_keys=True, separators=(",", ":")) + "\n"
        require(type(row) is dict and line == expected.encode("ascii"), "noncanonical JSONL")
        rows.append(row)
    return rows


def check_manifest(tables, manifest):
    require(tuple(sorted(tables)) == TABLES, "incorrect set of tables")
    entries = [f"{sha256(tables[key]).hexdigest()}  data/{key}.jsonl" for key in TABLES]
    require(manifest == ("\n".join(entries) + "\n").encode("ascii"), "incorrect SHA256SUMS")


def load():
    paths = list((BASE / "data").iterdir())
    require(sorted(p.name for p in paths) == [k + ".jsonl" for k in TABLES], "file inventory")
    raw = {p.stem: p.read_bytes() for p in paths}
    check_manifest(raw, (BASE / "SHA256SUMS").read_bytes())
    return {k: decode(v) for k, v in raw.items()}


def coordinates(n, d, minimum=0):
    # Each reduced fraction in the specified rectangle occurs exactly once.
    return sorted(Q(i, j) for j in range(1, d+1) for i in range(1, n+1)
                  if gcd(i, j) == 1 and i > minimum*j)


def numbers(row, names):
    require(type(row) is dict and set(row) == set(names.split()), "unexpected fields")
    result = []
    for key in names.split():
        token = row[key]
        require(type(token) is str and len(token) < 128
                and fullmatch(r"-?[0-9]+(?:/[0-9]+)?", token),
                f"{key} must be a short rational string")
        try:
            value = Q(token)
        except ZeroDivisionError as exc:
            raise ValueError(f"zero denominator in {key}") from exc
        require(str(value) == token, f"noncanonical rational in {key}")
        result.append(value)
    return result


def clear(*args):
    scale = lcm(*(q.denominator for q in args))
    return tuple(q.numerator * (scale // q.denominator) for q in args)


def critical(row, point):
    a, b, R, V, T, P, d1, d2, d3, z, B, virial, hi, lo = numbers(
        row, "a b R Vc Tc Pc d1 d2 d3 Zc TB B2 JT_dilute JT_dense")
    require((a, b, R) == point and V > b and T > 0 and P > 0, "critical coordinates")
    gap = V-b
    require(V == 3*b and 27*b*R*T == 8*a and 27*b*b*P == a, "critical point")
    require((P*V**2+a)*gap == R*T*V**2, "dimensional EOS")
    # Clear each derivative independently before evaluating at the critical point.
    require(d1 == 0 and R*T*V**3 == 2*a*gap**2, "first derivative")
    require(d2 == 0 and R*T*V**4 == 3*a*gap**3, "second derivative")
    require(d3*V**5*gap**4 == 24*a*gap**4 - 6*R*T*V**5, "third derivative")
    require(81*b**5*d3 == -a and d3 < 0, "third derivative sign and coefficient")
    require(z*R*T == P*V and 8*z == 3, "compressibility factor")
    require(8*B == 27*T and virial == 0 and (b-virial)*R*B == a, "Boyle temperature")
    require(hi == 2*B and 4*hi == 27*T and 4*lo == 3*T, "inversion endpoints")
    # u=b/V. The dilute limit is the value at u=0 of two polynomials.
    for u in (Q(0), Q(1, 11), Q(1, 3), Q(2, 3)):
        Ti = hi*(1-u)**2
        Pi = a*u*(2-3*u)/b**2
        if not u:
            require(Ti == hi and Pi == 0, "dilute endpoint")
            continue
        w = b/u
        pv = 2*a/w**3 - R*Ti/(w-b)**2
        require(Pi == R*Ti/(w-b)-a/w**2 and pv < 0, "inversion EOS")
        require(Ti*R/(w-b) + w*pv == 0, "Joule-Thomson numerator")
        require((Pi == 0) == (Ti == lo), "dense endpoint")
    return clear(P*V**3, P*b*V**2, a*V, a*b, R*T*V**2)


def reduced(row, point):
    v, t, p = numbers(row, "v t p")
    require((v, t) == point, "reduced coordinates")
    require((p*v*v+3)*(3*v-1) == 8*t*v*v, "reduced EOS")
    return clear(p*v**3, p*v**2, v, Q(1), t*v**2)


def lift(gases, states):
    # (P V²+a)(V-b) - RT V² after lifting p,v,t and clearing both scales.
    for A, B, C, D, E in gases:
        for x, y, z, w, h in states:
            if A*x - B*y + C*z - D*w != E*h:
                raise ValueError("dimensional corresponding-states residual")
    return len(gases)*len(states)


def sign(q):
    return (q > 0) - (q < 0)


def spinodal(row, point):
    probes = row.get("probes")
    require(type(probes) is list and len(probes) == 3, "probe count")
    values = {k: q for k, q in row.items() if k != "probes"}
    v, t, p, dt, dp, shift = numbers(values, "v ts ps dt dp shift")
    require(v == point, "spinodal abscissa")
    d = 3*v-1
    require(4*t*v**3 == d*d and p*v**3 == 3*v-2, "spinodal curve")
    require(dt*v == 3*d/(2*v**2)-3*t and dp*v == 3/v**2-3*p, "tangent")
    require(sign(dt) == sign(dp) == sign(1-v), "monotonicity")
    require(4*v**3*(1-t) == (v-1)**2*(4*v-1) and 0 < t <= 1, "global maximum")
    require((p == 1) == (v == 1) == (t == 1), "unique critical value")
    require(-27 < p <= 1 and sign(p) == sign(3*v-2), "tensile interval")
    if v == Q(2, 3):
        require(t == Q(27, 32) and p == 0, "zero-pressure liquid limit")
    if v == Q(1, 2):
        require(p == -4 and dp > 0, "interior tensile value")
    require(shift*v*v*d == -3*(v-1)**3 and sign(shift) == sign(1-v), "cubic")
    for i, probe in enumerate(probes, 1):
        require(type(probe) is dict and "kappa" in probe, "missing response")
        if i == 2:
            require(probe["kappa"] is None, "singular response")
            probe = dict(probe, kappa="0")
        temp, pressure, slope, kappa = numbers(probe, "t p dp kappa")
        require(2*temp == i*t and (pressure*v*v+3)*d == 8*temp*v*v, "probe EOS")
        require(slope*v**3*d*d == 6*(d*d-4*temp*v**3), "mechanical derivative")
        require(sign(slope) == sign(t-temp), "spinodal sign")
        if i == 2:
            require(pressure == p and slope == 0, "boundary")
        else:
            require(v*slope*kappa == -1 and sign(kappa) == sign(i-2), "compressibility")


def wall(row, point):
    t, step, left, right = numbers(row, "t step left right")
    require((t, step) == point and 0 < step < Q(1, 3), "wall coordinates")
    for h, p in [(-step, left), (step, right)]:
        require((p + 27/(1+3*h)**2)*3*h == 8*t, "pole residue")
    require(left < 0 < 8*t/(3*step)-27 < right, "one-sided wall bounds")


def no_attraction():
    count = 0
    grid = coordinates(4, 4)
    for b, R, T, gap in product([Q(0), *grid], grid, grid, grid):
        V = b+gap
        p = R*T/(V-b)
        derivative = -R*T/(V-b)**2
        require(derivative < 0 and derivative*gap == -p, "repulsive obstruction")
        count += 1
    return count


def rounded(q):
    """Round exact q to nearest binary32, ties to even, on the normal range used."""
    if not q:
        return Q(0)
    n, d = abs(q.numerator), q.denominator
    exponent = n.bit_length() - d.bit_length()
    exponent -= (n << max(-exponent, 0)) < (d << max(exponent, 0))
    require(-126 <= exponent <= 126, "outside supported normal range")
    unit = Q(2)**(exponent-23)
    mantissa, rem = divmod(abs(q), unit)
    if 2*rem > unit or (2*rem == unit and mantissa % 2):
        mantissa += 1
    return sign(q)*mantissa*unit


def binary32(row, point):
    v, x, shift, dp, direct, alt, slope, factored = numbers(
        row, "v x shift dp direct alternate slope factored")
    require(v == point and x == rounded(v), "rounded input")
    require(shift*v*v*(3*v-1) == -3*(v-1)**3, "exact pressure shift")
    require(dp*v**3*(3*v-1)**2 == -6*(v-1)**2*(4*v-1), "exact derivative")
    r = rounded
    sq, gap = r(x*x), r(r(x*3)-1)
    attr = r(3/sq)
    require(direct == r(r(r(8/gap)-attr)-1), "direct binary32 pressure")
    rep = r(r(Q(8, 3))/r(x-r(Q(1, 3))))
    require(alt == r(r(rep-attr)-1), "alternate binary32 pressure")
    require(slope == r(r(6/r(sq*x))-r(24/r(gap*gap))), "binary32 derivative")
    h = r(x-1)
    require(factored == r(r(-3*r(r(h*h)*h))/r(sq*gap)), "factored pressure")
    require(sign(factored) == sign(shift) == sign(1-v), "cubic sign lost")
    require(abs(direct-shift) >= abs(shift), "direct rounding error")
    if v == Q(1001, 1000):
        require(shift == Q(-3, 2007008003) and -direct == alt == Q(1, 2**22),
                "near-critical cancellation witness")
    if v == Q(9999, 10000):
        require(direct < 0 < shift and dp < 0 < slope, "sign reversal witness")


def audit(rows, points, test):
    require(len(rows) == len(points), f"{test.__name__} coverage")
    result = []
    for n, (row, point) in enumerate(zip(rows, points), start=1):
        try:
            result.append(test(row, point))
        except ValueError as exc:
            raise ValueError(f"{test.__name__} row {n}: {exc}") from exc
    return result


def reject(procedure, *args):
    try:
        procedure(*args)
    except ValueError:
        return 1
    raise RuntimeError(f"accepted corruption in {procedure.__name__}")


def corruptions(record):
    """One altered leaf at a time, including null responses at a pole."""
    if isinstance(record, dict):
        for k, v in record.items():
            for altered in corruptions(v):
                yield {**record, k: altered}
    elif isinstance(record, list):
        for i, v in enumerate(record):
            for altered in corruptions(v):
                yield record[:i] + [altered] + record[i+1:]
    else:
        yield str(Q(record)+1) if record is not None else "0"


def mutations(rows, points, test):
    # Bypass digests. Each table must fail for edited values, structure and coverage.
    first = rows[0]
    count = sum(reject(test, bad, point) for row, point in zip(rows, points, strict=True)
                for bad in corruptions(row))
    count += reject(test, {**first, "extra": "0"}, points[0])
    count += reject(test, {}, points[0])
    count += reject(audit, rows[1:], points, test)
    count += reject(audit, [rows[1], *rows[1:]], points, test)
    return count


def byte_mutations():
    files = dict.fromkeys(TABLES, b'{}\n')
    manifest = "".join(f"{sha256(files[k]).hexdigest()}  data/{k}.jsonl\n"
                       for k in TABLES).encode()
    check_manifest(files, manifest)
    return (reject(check_manifest, files, manifest[:-1]) +
            reject(check_manifest, {**files, "critical": b'{"a":"1"}\n'}, manifest) +
            reject(check_manifest, {**files, "unknown": b""}, manifest) +
            reject(decode, b'{"v":"1","v":"2"}\n') +
            reject(decode, b'{"v":"1"}\r\n') +
            reject(numbers, {"v": "2/2"}, "v") +
            reject(numbers, {"v": "1/0"}, "v") +
            reject(numbers, {"v": "1e9999"}, "v") +
            reject(numbers, {"v": True}, "v"))


def verify():
    data = load()
    result = runpy.run_path(str(BASE / "symbolic.py"))["verify"]()
    params = coordinates(4, 4)
    tests = [
        (critical, list(product(params, repeat=3))),
        (reduced, list(product(coordinates(12, 8, Q(1, 3)), params))),
        (spinodal, coordinates(24, 16, Q(1, 3))),
        (wall, list(product([Q(1, 4), Q(1), Q(3, 2)],
                            [Q(1, 3 << i) for i in range(4, 25)]))),
        (binary32, [1+Q(n, d) for d in (1000, 10000, 100000, 1000000) for n in (1, -1)])
    ]
    checked = {}
    faults = byte_mutations()
    for test, points in tests:
        key = test.__name__
        checked[key] = audit(data[key], points, test)
        result[key] = len(points)
        faults += mutations(data[key], points, test)
    result["eos_lifts"] = lift(checked["critical"], checked["reduced"])
    result["repulsive"] = no_attraction()
    result["probes"] = 3*result["spinodal"]
    phase = runpy.run_path(str(BASE / "phase_verify.py"))
    result.update(phase["verify"](data["phase"]))
    faults += phase["mutations"](data["phase"])
    result["data_mutations"] = faults
    result["rows"] = sum(map(len, data.values()))
    return result


if __name__ == "__main__":
    print("PASS", " ".join(f"{k}={v}" for k, v in verify().items()))
