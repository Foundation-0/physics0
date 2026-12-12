"""Check Bateman data by interpolation, differential identities and exact rounding."""

from collections import Counter, defaultdict
from fractions import Fraction as Q
import json
from math import factorial, gcd, prod
from pathlib import Path
import re


class Invalid(ValueError):
    """A check on an untrusted certificate failed."""


def require(condition, problem):
    if not condition:
        raise Invalid(problem)


def fields(obj, names):
    require(type(obj) is dict and obj.keys() == set(names.split()), "fields")


def vector(items, size):
    require(type(items) is list and len(items) == size, "vector size")
    return items


def rational(s):
    require(type(s) is str and len(s) <= 3000, "rational type")
    require(re.fullmatch("-?[0-9]+(/[0-9]+)?", s), "rational grammar")
    try:
        q = Q(s)
    except (ValueError, ZeroDivisionError) as error:
        raise Invalid("rational syntax") from error
    require(str(q) == s, "noncanonical rational")
    return q


def check_ratio(claim, steps, r, activity):
    if len(steps) == 1:
        require(claim is None, "stable daughter")
        return
    fields(claim, "regime now limit")
    a, b = steps[:2]
    gap = b - a
    now = rational(claim["now"])
    require(now * activity[0] == activity[1] and now >= 0, "activity ratio")
    require(gap * now == b * (1 - r**gap), "ratio identity")
    if gap > 0:
        limit = rational(claim["limit"])
        require(limit * gap == b and limit - now == limit * r**gap, "limit error")
        # On r=2^-n the positive error contracts by this constant at each step.
        factor = Q(1, 2**gap)
        require(0 < factor < 1 and factor * (limit - now) == limit * (r / 2)**gap,
                "contraction")
        # Here secular means an asymptotic relative excess over unity <= 0.1%.
        regime = "secular" if limit - 1 <= Q(1, 1000) else "transient"
        require(claim["regime"] == regime, "equilibrium regime")
    else:
        require(claim["regime"] == "inverse" and claim["limit"] == "infinity", "growth")
        # R(2^-n) = b(B^n-1)/(-gap), hence R_{n+1} = B R_n + step.
        # R_0=0, B>1 and step>=b imply R_n>=nb, with no finite limit.
        factor = 2**(-gap)
        step = Q(b * (factor - 1), -gap)
        require(factor > 1 and step >= b, "divergence bound")
        require((-gap) * (factor * now + step) == b * ((r / 2)**gap - 1), "growth step")


def check_chain(row):
    fields(row, "kind source steps scale residues population activity r ratio")
    steps = row["steps"]
    require(type(steps) is list and 1 <= len(steps) <= 16, "chain length")
    require(all(type(x) is int and 0 < x <= 2048 for x in steps), "exponents")
    require(len(steps) == len(set(steps)) and gcd(*steps) == 1, "distinct primitive rates")
    scale, source, r = map(rational, (row["scale"], row["source"], row["r"]))
    require(scale > 0 and source > 0 and 0 < r <= 1 and r.denominator <= 1024, "domain")
    rates = [scale * n for n in steps] + [Q(0)]
    m = len(rates)
    power = [r**n for n in steps] + [Q(1)]
    population = list(map(rational, vector(row["population"], m)))
    activity = list(map(rational, vector(row["activity"], m)))
    columns = [Q(0)] * m
    numerator = source
    for k, entries in enumerate(vector(row["residues"], m), 1):
        coeff = list(map(rational, vector(entries, k)))
        # Clearing the k linear factors gives degree <= k-1. Equality at k
        # positive arguments proves the whole polynomial identity.
        for s in range(1, k + 1):
            shifted = [x + s for x in rates[:k]]
            transform = sum(v / z for v, z in zip(coeff, shifted))
            require(transform * prod(shifted) == numerator, "Laplace numerator")
        numerator *= rates[k - 1]
        initial = sum(coeff)
        require(initial == (source if k == 1 else 0), "initial population")
        require(initial / source == int(k == 1), "unit-source normalization")
        for i, value in enumerate(coeff):
            columns[i] += value
        value = sum(term * p for term, p in zip(coeff, power))
        require(value == population[k - 1] and value >= 0, "population")
        require(value > 0 or (r == 1 and k > 1), "strict positivity")
        require(activity[k - 1] == rates[k - 1] * value, "activity")
    # Every decaying mode cancels identically, leaving the stable constant.
    require(columns == [0] * (m - 1) + [source], "all-time conservation")
    require(sum(population) == source, "sample conservation")
    check_ratio(row["ratio"], steps, r, activity)


def check_pole(row):
    fields(row, "kind rates source collision modes")
    require(type(row["rates"]) is list and 2 <= len(row["rates"]) <= 16, "rate count")
    rates = list(map(rational, row["rates"]))
    source = rational(row["source"])
    require(source > 0 and min(rates) > 0, "positive data")
    i, j = vector(row["collision"], 2)
    require(type(i) is int and type(j) is int and 0 <= i < j < len(rates), "indices")
    require(rates[j] - rates[i] == 0 and len(set(rates[:j])) == j, "first zero divisor")
    rates.append(Q(0))
    previous = {}
    orders = Counter()
    total = defaultdict(Q)
    for k, modes in enumerate(vector(row["modes"], len(rates))):
        orders[rates[k]] += 1
        require(type(modes) is dict and set(modes) == set(map(str, orders)), "poles")
        current = {}
        for pole, order in orders.items():
            terms = vector(modes[str(pole)], order)
            p = list(map(rational, terms))
            current[pole] = p
            # Remove the entire pole and evaluate at s=-pole. The leading
            # time coefficient is nonzero, forcing the polynomial factor.
            rest = prod(x - pole for x in rates[:k + 1] if x != pole)
            leading = p[-1] * factorial(order - 1)
            require(leading != 0 and leading * rest == source * prod(rates[:k]), "pole order")
            # (D + lambda_k) N_k = lambda_{k-1} N_{k-1}, coefficient by coefficient.
            prev = previous.get(pole, [])
            for d, v in enumerate(p):
                derivative = (d + 1) * p[d + 1] if d + 1 < order else 0
                feed = rates[k - 1] * prev[d] if d < len(prev) else 0
                require(derivative + (rates[k] - pole) * v == feed, "mode derivative")
                total[pole, d] += v
        require(sum(p[0] for p in current.values()) == (0 if k else source), "initial mode")
        previous = current
    require(total[0, 0] == source and sum(map(abs, total.values())) == source, "mode sum")


def rounded(x):
    """Round an exact value in this corpus to 24 significant bits, ties to even."""
    if not x:
        return Q(0)
    e = abs(x.numerator).bit_length() - x.denominator.bit_length()
    if abs(x) < Q(2)**e:
        e -= 1
    require(-126 <= e <= 126, "outside normal rounding domain")
    unit = Q(2)**(e - 23)
    return round(x / unit) * unit


def decode(s):
    require(type(s) is str and re.fullmatch("[0-9a-f]{8}", s), "binary32 word")
    bits = int(s, 16)
    exponent = (bits >> 23) & 255
    require(0 < exponent < 255, "normal finite value")
    mantissa = (1 << 23) + (bits & 0x7fffff)
    return (-mantissa if bits >> 31 else mantissa) * Q(2)**(exponent - 150)


def check_drift(row):
    fields(row, "kind c r exponentials population total")
    c = row["c"]
    r = rational(row["r"])
    require(type(c) is int and 100 <= c <= 2048 and 0 < r < 1, "nearby rates")
    require(r.denominator <= 2**32, "sample size")
    x = r**c
    y = r * x
    exact = (x, c * (1 - r) * x, 1 - (c + 1) * x + c * y)
    require(min(exact) > 0 and sum(exact) == 1, "exact comparison")
    a, b = map(decode, vector(row["exponentials"], 2))
    require(a == rounded(x) and b == rounded(y), "rounded exponentials")
    u, v, w = map(decode, vector(row["population"], 3))
    require(u == a and v == rounded(rounded(a - b) * c), "rounded daughter")
    left = rounded(1 - rounded(a * (c + 1)))
    require(w == rounded(left + rounded(b * c)), "rounded terminal")
    computed = rounded(rounded(u + v) + w)
    require(computed == decode(row["total"]) and computed != 1, "missing drift")


CHECKS = {"chain": check_chain, "pole": check_pole, "binary32": check_drift}


def check_row(row):
    require(type(row) is dict and type(row.get("kind")) is str, "record")
    require(row["kind"] in CHECKS, "record kind")
    CHECKS[row["kind"]](row)


def coverage(rows):
    profiles = defaultdict(set)
    poles = set()
    samples = set()
    regimes = Counter()
    negative = 0
    for row in rows:
        if row["kind"] == "chain":
            key = tuple(row["steps"]), row["scale"], row["source"]
            profiles[key].add(row["r"])
            if row["ratio"]:
                regimes[row["ratio"]["regime"]] += 1
        elif row["kind"] == "pole":
            poles.add(tuple(row["rates"]))
        else:
            samples.add((row["c"], row["r"]))
            negative += int(decode(row["population"][2]) < 0)
    require(len(rows) == 72 and len(profiles) == 12, "corpus size")
    require({len(p[0]) for p in profiles} == set(range(1, 9)), "length coverage")
    require(all(s == {"1", "2/3", "1/2", "1/4", "1/8"} for s in profiles.values()), "times")
    require(set(regimes) == {"transient", "inverse", "secular"}, "regime coverage")
    require(len(poles) == 6 and max(max(Counter(p).values()) for p in poles) >= 3, "multiplicity")
    require(any(len(set(p)) < len(p) and all(a != b for a, b in zip(p, p[1:]))
                for p in poles), "nonadjacent collision")
    require(len(samples) == 6 and negative == 4, "drift coverage")
    return sum(map(len, profiles.values())), len(poles), len(samples), negative


def mutations(value):
    """Change each scalar separately, preserving its representation when possible."""
    if type(value) is list:
        for i, item in enumerate(value):
            for replacement in mutations(item):
                yield value[:i] + [replacement] + value[i + 1:]
    elif type(value) is dict:
        for key, item in value.items():
            for replacement in mutations(item):
                yield {**value, key: replacement}
    elif type(value) is int:
        yield value + 1
    elif value is None:
        yield {}
    elif re.fullmatch("[0-9a-f]{8}", value):
        yield f"{int(value, 16) ^ 1:08x}"
    elif re.fullmatch("-?[0-9]+(/[0-9]+)?", value):
        yield str(Q(value) + 1)
    else:
        yield value + "!"


def rejected(check, record):
    try:
        check(record)
    except Invalid:
        return 1
    raise RuntimeError("mutation escaped verification")


def main():
    path = Path(__file__).resolve().with_name("data") / "decay.jsonl"
    rows = []
    for n, line in enumerate(path.read_bytes().splitlines(keepends=True), 1):
        try:
            row = json.loads(line)
            canonical = json.dumps(row, separators=(",", ":"), sort_keys=True, allow_nan=False)
            require(line == (canonical + "\n").encode("ascii"), "encoding")
            check_row(row)
        except ValueError as error:
            raise SystemExit(f"decay.jsonl line {n}: {error}") from error
        rows.append(row)
    chains, poles, drift, negative = coverage(rows)
    faults = sum(rejected(check_row, bad) for row in rows for bad in mutations(row))
    faults += rejected(coverage, rows[:-1]) + rejected(coverage, rows[:-1] + [rows[0]])
    for bad in ({"extra": 1}, {"source": "4/10"}, {"r": 1.0}, {"steps": [True]},
                {"scale": "1/0"}, {"population": []}, {"steps": [1, 1]}):
        faults += rejected(check_row, {**rows[0], **bad})
    print(f"decay PASS chains={chains} poles={poles} binary32={drift} "
          f"negative_terminal={negative} mutations={faults}")


if __name__ == "__main__":
    main()
