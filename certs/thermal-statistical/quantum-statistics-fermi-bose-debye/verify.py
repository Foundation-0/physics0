"""Independent exact checks. This program consumes certificates, never generator code."""

import argparse
import json
import subprocess
from fractions import Fraction as Q
from itertools import product
from math import factorial, gcd
from pathlib import Path

ROOT = Path(__file__).resolve().parent


class Invalid(ValueError):
    """An input failed a certificate or encoding constraint."""


def require(condition, message):
    if not condition:
        raise Invalid(message)


def check_occupation(row, point):
    p, q = point
    require((row["p"], row["q"]) == point, "wrong grid point")
    z = row["z"]
    require(0 < z < 1 and p * z == q, "activity")
    a, b, v = row["mean"], row["second"], row["variance"]

    # Bernoulli weights 1:z. For Poisson, k P(k) = z P(k-1).
    # For geometric, P(k+1) = z P(k). Shift the full sums, including k=0.
    f0 = row["empty_fd"]
    require(f0 + a[0] == 1 and z * f0 == a[0] == b[0], "Bernoulli")
    require(a[1] == z and b[1] == z * (1 + a[1]), "Poisson")
    require(row["empty_be"] + z == 1, "geometric normalisation")
    require(a[2] == z * (1 + a[2]), "geometric mean")
    require(b[2] == z * (1 + 2 * a[2] + b[2]), "geometric second moment")

    for sigma, mean, second, variance in zip((-1, 0, 1), a, b, v):
        require(variance == second - mean**2 == mean * (1 + sigma * mean),
                "number fluctuation")
    require(0 < v[0] < a[0] and v[1] == a[1] and v[2] > a[2], "dispersion")
    require(0 < 2 * a[0] < 1 and a[0] < a[1] < a[2], "occupation order")
    for i, sign in enumerate((1, -1)):
        gap = row["gaps"][i]
        require(gap == a[i+1] - a[i] and gap * p * (p + sign*q) == q*q,
                "gap residual")


def check_boundary(row, point):
    p, q = point
    require((row["p"], row["q"]) == point, "boundary grid")
    fd = row["fd"]
    require(0 < fd < 1 and p * fd == q * (1 - fd), "Pauli bound")
    if p == q:
        require(row["status"] == "pole" and row["be"] is None, "Bose pole")
    else:
        be = row["be"]
        require(row["status"] == "negative" and be is not None and be < 0
                and be * (p - q) == q, "negative occupation")
    require(row["approach"] == q, "right limit sequence")


def count_tables():
    # Adding an orbital permits zero or one particle for FD and any count for BE.
    fd = [[1] + [0] * 32]
    be = [[1] + [0] * 32]
    for _ in range(24):
        fd.append([1] + [fd[-1][n] + fd[-1][n-1] for n in range(1, 33)])
        be.append([sum(be[-1][:n+1]) for n in range(33)])
    return fd, be


FD, BE = count_tables()


def check_states(row, point):
    g, n = point
    require((row["g"], row["n"]) == point, "state grid")
    f, b = row["fd"], row["be"]
    require(f == FD[g][n] and b == BE[g][n] > 0 and (f == 0) == (n > g),
            "orbital recurrence")
    falling = rising = labelled = 1
    for i in range(n):
        falling *= max(0, g - i)
        labelled *= g
        rising *= g + i
    scale = factorial(n)
    require(f * scale == falling and b * scale == rising, "state products")
    c = row["corrected"]
    require(c * scale == row["dist"] == labelled, "labelled count")
    require((f < c < b) if n >= 2 else (f == c == b), "count order")
    coefficient = sum(FD[g][n-i] * BE[g][i] * (-1)**i for i in range(n+1))
    require(row["duality"] == coefficient == int(n == 0), "series duality")


def check_gas(row, point):
    d, s = point
    require((row["d"], row["s"]) == point, "gas grid")
    pv = row["pv_u"]
    require(d * pv == s, "volume dilation")
    count, energy = row["number_integral"], row["energy_integral"]
    # Differentiate the two proposed monomial antiderivatives.
    require(d * count == (d + s) * energy == 1, "radial integrals")
    mean = row["mean_ef"]
    require(count * mean == energy and (d + s) * mean == d, "Fermi energy")
    require(0 < row["pressure"] == pv * mean == 1 - mean, "Fermi pressure")


def heat_coefficients():
    # B_k from finite differences of powers, using the Stirling number triangle.
    # Independently invert 2(cosh(x)-1)/x^2 to obtain Einstein coefficients.
    stirling, einstein = [1], []
    for k in range(33):
        if k:
            stirling = [0] + [stirling[j-1] + j * stirling[j]
                              for j in range(1, k)] + [1]
        bernoulli = sum(Q((-1)**j * factorial(j) * count, j+1)
                        for j, count in enumerate(stirling))
        e = Q(int(k == 0)) - sum(Q(2, factorial(j+2)) * einstein[k-j]
                                 for j in range(2, k+1, 2))
        einstein.append(e)
        yield bernoulli, e


COEFFICIENTS = tuple(heat_coefficients())


def check_heat(row, k):
    b, e = COEFFICIENTS[k]
    require(row["k"] == k and row["bernoulli"] == b, "Bernoulli coefficient")
    require(row["einstein"] == e and e * factorial(k) == (1-k) * b,
            "Einstein inverse series")
    require((k+3) * row["debye"] == 3 * e, "Debye antiderivative")
    require((e == 0) if k % 2 else ((-1)**(k//2) * e > 0), "heat sign")


def mixing_grid():
    central = 1
    for n in range(1, 1025):
        central, remainder = divmod(central * (4*n - 2), n)
        require(remainder == 0, "central coefficient recurrence")
        if n <= 128 or n in (256, 512, 1024):
            yield n, central


def check_mixing(row, point):
    n, central = point
    require(row["n"] == n and row["volume"] == 3*n, "mixing grid")
    require(row["raw"] == 1 << (2*n) and row["central"] == central,
            "mixing multiplicities")
    r = row["corrected"]
    require(r * central == row["raw"] and r > 1 and 2*n + 1 <= r*r <= 4*n,
            "subextensive correction")


def cold_bounds():
    # Adjacent alternating sums at 90/128, then seven squarings.
    term = total = Q(1)
    for k in range(1, 49):
        term *= Q(-90, 128*k)
        total += term
    return (total + term * Q(-90, 128*49))**128, total**128


COLD_LO, COLD_HI = cold_bounds()


def check_cold(row, x):
    lo, hi = row["exp_lo"], row["exp_hi"]
    scale = 1 << 256
    require(row["x"] == x and 0 < lo < COLD_LO < COLD_HI < hi < 1,
            "exponential enclosure")
    require((lo * scale).denominator == 1 and (hi-lo) * scale == 1, "dyadic grid")
    require(0 < row["heat_lo"] < row["heat_hi"] < 1, "cold heat bounds")
    for t, h in ((lo, row["heat_lo"]), (hi, row["heat_hi"])):
        require(h * (1/t - 2 + t) == x*x, "cold heat residual")


def grids():
    interior = [(p, q) for q in range(1, 33) for p in range(q+1, 97) if gcd(p, q) == 1]
    interior.extend([(10**40 + 1, 10**40), (10**40, 1)])
    boundary = [(p, q) for q in range(1, 25) for p in range(1, q+1) if gcd(p, q) == 1]
    yield "occupations", interior, check_occupation, "p q z empty_fd empty_be mean second variance gaps"
    yield "boundary", boundary, check_boundary, "p q fd be status approach"
    yield "states", list(product(range(1, 25), range(33))), check_states, "g n fd be dist corrected duality"
    yield "gas", list(product(range(1, 17), range(1, 7))), check_gas, (
        "d s pv_u number_integral energy_integral mean_ef pressure")
    yield "heat", range(33), check_heat, "k bernoulli einstein debye"
    yield "mixing", list(mixing_grid()), check_mixing, "n volume raw central corrected"
    yield "cold", [90], check_cold, "x exp_lo exp_hi heat_lo heat_hi"


def rational(value):
    require(type(value) is str, "rational must be text")
    try:
        result = Q(value)
    except (ValueError, ZeroDivisionError) as error:
        raise Invalid("malformed rational") from error
    require(str(result) == value, "noncanonical rational")
    return result


def decode(line, fields):
    try:
        row = json.loads(line)
    except (ValueError, UnicodeError) as error:
        raise Invalid("malformed JSON") from error
    require(type(row) is dict and row.keys() == fields, "row schema")
    canonical = json.dumps(row, sort_keys=True, separators=(",", ":")) + "\n"
    require(canonical.encode("ascii") == line, "noncanonical JSON")
    for key, value in row.items():
        if key in ("mean", "second", "variance", "gaps"):
            length = 2 if key == "gaps" else 3
            require(type(value) is list and len(value) == length, "vector shape")
            row[key] = tuple(map(rational, value))
        elif key == "status":
            require(value in ("pole", "negative"), "boundary status")
        elif key in ("fd", "be") and "status" in row:
            if key != "be" or value is not None:
                row[key] = rational(value)
        elif key in ("p", "q", "g", "n", "fd", "be", "dist", "duality", "d", "s",
                     "k", "volume", "raw", "central", "x"):
            require(type(value) is int, "expected integer")
        else:
            row[key] = rational(value)
    return row


def split_rows(payload, size):
    lines = payload.splitlines(keepends=True)
    require(len(lines) == size, "row count")
    return lines


def reject(function, *args):
    try:
        function(*args)
    except Invalid:
        return 1
    raise Invalid(f"surviving mutation in {function.__name__}")


def corrupt_fields(check, row, point):
    # Bypass the file seals and codec to exercise the arithmetic checks directly.
    killed = 0
    for key, value in row.items():
        if isinstance(value, tuple):
            for i, element in enumerate(value):
                bad = value[:i] + (element + 1,) + value[i+1:]
                killed += reject(check, {**row, key: bad}, point)
        else:
            if key == "status":
                bad = "pole" if value == "negative" else "negative"
            else:
                bad = Q(0) if value is None else value + 1
            killed += reject(check, {**row, key: bad}, point)
    return killed


def verify_data(directory, mutate):
    catalog = list(grids())
    require({p.name for p in directory.iterdir()} ==
            {name + ".jsonl" for name, *_ in catalog}, "data file set")
    counts = {}
    killed = 0
    for name, points, check, schema in catalog:
        path = directory / (name + ".jsonl")
        fields = set(schema.split())
        data = path.read_bytes()
        lines = split_rows(data, len(points))
        if mutate:
            killed += reject(split_rows, data[:-len(lines[-1])], len(points))
            killed += reject(split_rows, data + lines[0], len(points))
            first_key = lines[0].split(b":", 1)[0]
            for bad in (lines[0][:-1], b'{"extra":1,' + lines[0][1:],
                        first_key + b':0,' + lines[0][1:], b'{}\n', b'{\n'):
                killed += reject(decode, bad, fields)
            if len(points) > 1:
                killed += reject(check, decode(lines[0], fields), points[1])
        for i, (line, point) in enumerate(zip(lines, points), 1):
            try:
                row = decode(line, fields)
                check(row, point)
                if mutate:
                    killed += corrupt_fields(check, row, point)
            except Invalid as error:
                raise Invalid(f"{path.name} line {i} {error}") from error
        counts[name] = len(points)
    if mutate:
        for bad in ("2/4", "1/0", "1.0", " 1", 1, True):
            killed += reject(rational, bad)
    print("exact", *(f"{key}={n}" for key, n in counts.items()),
          f"rows={sum(counts.values())} residuals=0 mutations_rejected={killed}")


def binary32(t):
    # Round a nonnegative rational to nearest, ties to even, with subnormals.
    if t < Q(1, 2**126):
        return round(t * 2**149)
    exponent = t.numerator.bit_length() - t.denominator.bit_length()
    if t < Q(2)**exponent:
        exponent -= 1
    require(exponent < 128, "finite binary32 required")
    return ((exponent + 126) << 23) + round(t * Q(2)**(23-exponent))


def check_witness(executable):
    # Exact arithmetic predicts both binary32 outputs. The exponential is
    # subnormal, so its unsigned encoding counts units of 2^-149.
    sub = binary32(COLD_LO)
    require(0 < sub == binary32(COLD_HI) < 2**23 and 1/COLD_HI > 2**128,
            "binary32 exponential range")
    t = Q(sub, 2**149)
    require(binary32(1-t) == 0x3f800000, "denominator rounding")
    shifted = binary32(8100*t)
    exact = [binary32(8100*u/(1-u)**2) for u in (COLD_LO, COLD_HI)]
    require(exact[0] == exact[1], "ambiguous heat rounding")
    output = subprocess.check_output([str(executable.resolve())], text=True)
    require(output == f"{sub:08x} {shifted:08x}\n", "unexpected measured binary32 bits")
    print(f"binary32 x=90 naive=NaN exp_neg=0x{sub:08x} shifted=0x{shifted:08x}",
          f"rounded_real=0x{exact[0]:08x} distance_ulp={abs(shifted-exact[0])}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=ROOT / "data")
    parser.add_argument("--mutate", action="store_true")
    parser.add_argument("--witness", type=Path, help="run the native binary32 probe")
    options = parser.parse_args()
    verify_data(options.data, options.mutate)
    if options.witness:
        check_witness(options.witness)


if __name__ == "__main__":
    main()
