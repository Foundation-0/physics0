"""Check the public certificates independently of their generator and the C engine."""

import hashlib
import json
from fractions import Fraction as Q
from math import comb, factorial
from pathlib import Path


ROOT = Path(__file__).resolve().parent
SCHEMAS = {
    "spectrum": "x n lo hi",
    "peaks": "x n lo hi q sign",
    "series": "k b coef",
    "moments": "m factorial zeta moment",
    "states": "a t v u p s f g cv t2 v2",
    "uv": "budget x rj",
}
INTEGERS = {"n", "q", "sign", "k", "m", "factorial"}
EPS = Q(1, 10**20)


class Rejected(ValueError):
    """A certificate failed an explicit check."""


def require(ok, message):
    if not ok:
        raise Rejected(message)


def decode(table, line):
    row = json.loads(line)
    require(type(row) is dict and row.keys() == set(SCHEMAS[table].split()), "schema")
    canonical = json.dumps(row, sort_keys=True, separators=(",", ":")) + "\n"
    require(line == canonical.encode("ascii"), "noncanonical or duplicate JSON")
    for field, value in row.items():
        if field in INTEGERS or (field == "x" and table == "uv"):
            require(type(value) is int, f"{field} must be integral")
        elif field in ("zeta", "moment") and value is None:
            continue
        else:
            require(type(value) is str, f"{field} must be a fraction string")
            row[field] = Q(value)
            require(str(row[field]) == value, f"noncanonical {field}")
    return row


def read_tables():
    paths = sorted((ROOT / "data").glob("*.jsonl"))
    require([p.stem for p in paths] == sorted(SCHEMAS), "table inventory")
    manifest = []
    tables = {}
    for path in paths:
        raw = path.read_bytes()
        digest = hashlib.sha256(raw).hexdigest()
        manifest.append(f"{digest}  data/{path.name}\n")
        tables[path.stem] = [decode(path.stem, line) for line in raw.splitlines(True)]
    require((ROOT / "SHA256SUMS").read_bytes() == "".join(manifest).encode("ascii"),
            "digest mismatch")
    return tables


def check_exponential(row, expected_x):
    """Horner's rule for the lower endpoint, integer identity for the tail."""
    x, n, lo, hi = (row[key] for key in ("x", "n", "lo", "hi"))
    require(x == expected_x and x > 0, "spectral abscissa")
    ceiling = -(-x // 1)
    require(n == 40 + 3 * ceiling and x < n + 2, "Taylor order")
    total = Q(1)
    for k in range(n, 0, -1):
        total = 1 + total * x / k
    require(lo == total and lo > 1 + x, "Taylor lower bound")
    a, b = x.as_integer_ratio()
    denom = factorial(n + 1) * b**n * ((n + 2) * b - a)
    require((hi - lo) * denom == (n + 2) * a**(n + 1), "Taylor remainder")
    require(0 < hi - lo < EPS, "wide exponential enclosure")

    # Compare disjoint enclosures even though the proof only needs e^x > 1+x.
    require(0 < x**3 / hi < x**3 / lo < x**3 / (hi - 1) < x**3 / (lo - 1) < x**2,
            "spectral sandwich")
    # Relative deficit (P-W)/P = 1/E. Relative Wien signal W/P < x.
    require(0 < 1 - 1 / hi < x, "low-frequency Wien failure")


def check_peak(row, expected):
    q, x, sign = expected
    require(row["q"] == q and row["sign"] == sign, "peak label")
    check_exponential(row, x)
    require(q - 1 < x < q, "peak monotonicity range")
    endpoint = row["lo" if sign > 0 else "hi"]
    require(sign * ((q - x) * endpoint - q) > 0, "unresolved peak sign")


def check_coefficient(row, k, coefficients):
    require(row["k"] == k, "series order")
    require(row["b"] == row["coef"] * factorial(k), "Bernoulli normalization")
    # Lower-degree terms have already been checked, so this fixes c_k uniquely.
    residual = row["coef"] + sum(coefficients[i] / factorial(k + 1 - i)
                                 for i in range(k)) - int(k == 0)
    require(residual == 0, f"Cauchy residual at degree {k}")


def check_moment(row, m, bernoulli):
    require(row["m"] == m, "moment order")
    # H - H' = y^m gives integral_0^inf y^m exp(-y) dy = H(0).
    h = [Q(row["factorial"], factorial(j)) for j in range(m + 1)] + [Q(0)]
    require(all(h[j] - (j + 1) * h[j + 1] == int(j == m) for j in range(m + 1)),
            "gamma integral polynomial")
    z, value = row["zeta"], row["moment"]
    if m % 2 == 0:
        require(z is None and value is None, "odd zeta must remain symbolic")
        return

    s = m + 1
    # Bernoulli polynomial derivatives at 1 minus those at 0. These are the
    # boundary terms in repeated integration by parts of each Fourier mode.
    poly = [comb(s, j) * bernoulli[s - j] for j in range(s + 1)]
    require(sum(c / (j + 1) for j, c in enumerate(poly)) == 0, "constant mode")
    for j in range(s):
        jump = sum(poly[1:])
        require(jump == (factorial(s) if j == s - 1 else 0), "Fourier boundary")
        poly = [i * c for i, c in enumerate(poly) if i]
    require(z is not None and z > 0 and value == h[0] * z, "moment normalization")
    require((-1)**(s // 2 + 1) * 2 * jump * z == 2**s * bernoulli[s],
            "Fourier value at zero")


def check_state(row, index):
    i, offset = divmod(index, 64)
    j, k = divmod(offset, 8)
    a, t, v, u, p, s, f, g, cv, t2, v2 = (row[key] for key in SCHEMAS["states"].split())
    require((3 * a, 5 * t, 7 * v) == (i + 1, j + 1, k + 1), "state grid")
    require(t2 * (2 if k % 2 else 3) == t * (3 if k % 2 else 2), "temperature step")

    # Differentiate F = -a V T^4 / 3, then reconstruct U and G.
    require(3 * f == -a * v * t**4, "Helmholtz energy")
    require(p == -f / v and s == -4 * f / t, "Helmholtz derivatives")
    require(u == f + t * s == 3 * p * v and 3 * t * s == 4 * u, "radiation EOS")
    require(g == u + p * v - t * s == 0, "zero chemical potential")
    require(s / v == 4 * p / t == 4 * a * t**3 / 3, "Maxwell and Gibbs-Duhem")
    require(cv == 4 * u / t == 3 * s == 4 * a * v * t**3, "isochoric capacity")
    require(u / v == t * s / v - p, "first law at fixed temperature")
    # Along an isobar the enthalpy changes at fixed T when V doubles.
    delta_h = 4 * a * v * t**4 / 3
    require(4 * p / t > 0 and delta_h == t * s > 0, "isobaric singularity")

    p2 = a * t2**4 / 3
    require(0 < v * t**3 == v2 * t2**3 and p**3 * v**4 == p2**3 * v2**4,
            "adiabatic expansion or compression")
    require((p2 / p) == (t2 / t)**4, "temperature scaling")


def check_cutoff(row, budget):
    x = row["x"]
    require(0 < budget == row["budget"], "energy budget")
    require((x - 2)**3 < 3 * budget <= (x - 1)**3, "ceiling cube root")
    require(3 * row["rj"] == x**3 > 3 * budget, "UV obstruction")


def arctan_bounds(q, pairs):
    """Successive odd/even truncations of atan(1/q), strictly bracketing it."""
    count = 2 * pairs
    lo = sum(Q((-1)**j, (2*j + 1) * q**(2*j + 1)) for j in range(count))
    return lo, lo + Q(1, (2*count + 1) * q**(2*count + 1))


def machin():
    # tan(2a), tan(4a), tan(4a-b) for a=atan(1/5), b=atan(1/239).
    t, u = Q(1, 5), Q(1, 239)
    for _ in range(2):
        require(0 < t < 1, "Machin quadrant")
        t = 2 * t / (1 - t**2)
    require((t - u) / (1 + t*u) == 1, "Machin tangent")
    a, b = arctan_bounds(5, 16)
    c, d = arctan_bounds(239, 5)
    lo, hi = 16*a - 4*d, 16*b - 4*c
    require(3 < lo < hi < Q(22, 7) and hi - lo < Q(1, 10**45), "Machin width")
    return lo, hi


def check_tail(n, lower, upper, zlo, zhi):
    """lower <= S_n <= upper. Certify *both* strict inequalities for S_n."""
    tail = Q(1, 3*n**3)
    require(lower <= upper < zlo < zhi < lower + tail, "zeta(4) integral test")
    return upper - lower + tail


def telescoping_bound(n, degree, sign):
    """Certify the sign of R(j)-R(j+1)-1/(j+1)^4 for every positive j."""
    coefficients = [0, 0, 0, 6, -9, 6, 0, -3, 0, 4][:degree + 1]
    # Clear 18 j^degree (j+1)^degree and expand in powers of j.
    poly = [0] * (2 * degree + 1)
    for k, a in enumerate(coefficients):
        for i in range(degree + 1):
            poly[degree - k + i] += a * comb(degree, i)
            poly[degree + i] -= (a + 18 * (k == 4)) * comb(degree - k, i)
    require(any(poly) and all(sign * c >= 0 for c in poly), "tail polynomial")
    return sum(Q(a, 18 * n**k) for k, a in enumerate(coefficients))


def check_flux(zlo, zhi):
    require(6 * zhi < Q(13, 2), "total Planck bound")
    require(6 * (zlo - 1) > Q(3, 8), "absolute Wien deficit")
    require(1 - 1/zlo > Q(76, 1000), "relative Wien deficit")


def check_zeta(moments):
    lo, hi = machin()
    for row in moments[::2]:
        s = row["m"] + 1
        partial = sum(Q(1, n**s) for n in range(1, 65))
        require(partial < row["zeta"] * lo**s < row["zeta"] * hi**s
                < partial + Q(1, (s-1) * 64**(s-1)), "even zeta integral test")

    zlo, zhi = lo**4 / 90, hi**4 / 90
    require(zhi - zlo < EPS, "Machin zeta width")
    partial = Q(0)
    for n in range(1, 257):
        partial += Q(1, n**4)
        check_tail(n, partial, partial, zlo, zhi)

    # Independently sharpen the tail of the last fully summed prefix.
    low = partial + telescoping_bound(256, 7, -1)
    high = partial + telescoping_bound(256, 9, 1)
    require(low < zlo < zhi < high and high - low < EPS, "telescoping enclosure")

    # A single denominator bounds all truncation errors without forming the
    # huge least common multiple of four million fourth powers.
    count, scale = 4_000_000, 10**36
    total = sum(scale // (n**4) for n in range(1, count + 1))
    a, b = Q(total, scale), Q(total + count, scale)
    width = check_tail(count, a, b, zlo, zhi)
    require(0 < width < EPS, "independent zeta width")
    check_flux(zlo, zhi)
    print(f"zeta(4) exact_prefixes=256 telescoping_width={high-low} Machin_pi_width<1e-45")
    print(f"zeta(4) N={count} integral_test_width={width}")
    return [
        (telescoping_bound, (256, 7, 1)),
        (telescoping_bound, (256, 9, -1)),
        (check_tail, (count, a, b, zhi, zlo)),
        (check_tail, (count, a + EPS, b + EPS, zlo, zhi)),
        (check_tail, (count, a - EPS, b - EPS, zlo, zhi)),
        (check_flux, (Q(17, 16), zhi)),
        (check_flux, (Q(250, 231), zhi)),
        (check_flux, (zlo, Q(13, 12))),
    ]


def must_reject(check, *args):
    try:
        check(*args)
    except Rejected:
        return
    raise RuntimeError(f"missed corruption in {check.__name__}")


def verify_table(rows, check, cases, *context):
    """Challenge each field after parsing, bypassing all digest checks."""
    mutations = 0
    for row, case in zip(rows, cases, strict=True):
        check(row, case, *context)
        for key, value in row.items():
            bad = row.copy()
            bad[key] = Q(1) if value is None else value + 1
            must_reject(check, bad, case, *context)
            mutations += 1
    return mutations


def main():
    tables = read_tables()
    grid = [Q(1, 10**j) for j in range(16, 0, -1)]
    grid.extend(Q(j, 16) for j in range(1, 257))
    grid.extend([Q(24), Q(48), Q(90), Q(128)])
    faults = verify_table(tables["spectrum"], check_exponential, sorted(grid))
    peaks = [(3, Q("2.8214393"), 1), (3, Q("2.8214394"), -1),
             (5, Q("4.9651142"), 1), (5, Q("4.9651143"), -1)]
    faults += verify_table(tables["peaks"], check_peak, peaks)
    require(peaks[2][1] / peaks[1][1] > Q(1759, 1000), "peak ratio")
    print("sandwich samples=276 violations=0 peaks=4 signs=+-+- ratio>1.759")

    coefficients = [r["coef"] for r in tables["series"]]
    bernoulli = [r["b"] for r in tables["series"]]
    faults += verify_table(tables["series"], check_coefficient, range(17), coefficients)
    require(coefficients[:9] == [1, Q(-1, 2), Q(1, 12), 0, Q(-1, 720), 0,
                                 Q(1, 30240), 0, Q(-1, 1209600)], "classical limit")
    moments = tables["moments"]
    faults += verify_table(moments, check_moment, range(1, 16), bernoulli)
    for m, z, value in [(1, Q(1, 6), Q(1, 6)), (3, Q(1, 90), Q(1, 15)),
                        (5, Q(1, 945), Q(8, 63))]:
        row = moments[m-1]
        require((row["zeta"], row["moment"]) == (z, value), "special moment")
    # Preserve normalization while corrupting the underlying coefficient.
    for k, row in enumerate(tables["series"]):
        bad = dict(row, coef=row["coef"] + 1, b=row["b"] + factorial(k))
        must_reject(check_coefficient, bad, k, coefficients)
        faults += 1
    for row in moments[::2]:
        bad = dict(row, zeta=row["zeta"] + 1, moment=row["moment"] + row["factorial"])
        must_reject(check_moment, bad, row["m"], bernoulli)
        faults += 1
    print("series degree=16 residuals=0 moments=15 even_zeta=8")
    for check, args in check_zeta(moments):
        must_reject(check, *args)
        faults += 1

    faults += verify_table(tables["states"], check_state, range(256))
    budgets = [Q(1, 10**60)]
    for r in (1, 2, 3, 10, 4294967296, 10**60):
        center, step = Q(r**3, 3), Q(1, 3 * 10**30)
        budgets.extend([center - step, center, center + step])
    faults += verify_table(tables["uv"], check_cutoff, budgets)
    print("thermodynamic states=256 UV cutoffs=19 flux_deficit>7.6%")
    print(f"exact PASS rows={sum(map(len, tables.values()))} mutations_rejected={faults}")


if __name__ == "__main__":
    main()
