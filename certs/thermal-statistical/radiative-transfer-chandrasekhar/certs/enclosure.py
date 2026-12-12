"""Check exact enclosure certificates by substitution and pairwise exchange."""

from copy import deepcopy
from fractions import Fraction
from re import fullmatch


def require(condition, message):
    if not condition:
        raise ValueError(message)


def number(text):
    require(type(text) is str and fullmatch(r"-?[0-9]+(?:/[1-9][0-9]*)?", text),
            "expected a rational string")
    value = Fraction(text)
    require(text == str(value), "noncanonical fraction")
    return value


def check_record(record):
    fields = {"kind", "area", "eps", "eb", "view", "j", "q", "margin", "net"}
    require(type(record) is dict and set(record) == fields, "invalid enclosure fields")
    kind = record["kind"]
    require(kind in ("enclosure", "reciprocity", "summation"), "unknown enclosure kind")
    require(type(record["area"]) is list, "expected area vector")
    n = len(record["area"])
    require(3 <= n <= 8, "surface count outside 3..8")
    indices = range(n)

    def vector(row):
        require(type(row) is list and len(row) == n, "wrong enclosure dimension")
        return [number(s) for s in row]

    area, eps, eb, j, q = (vector(record[k]) for k in ("area", "eps", "eb", "j", "q"))
    require(type(record["view"]) is list and len(record["view"]) == n, "wrong view shape")
    view = [vector(row) for row in record["view"]]
    net, margin = number(record["net"]), number(record["margin"])
    require(min(area) > 0 and 0 < min(eps) <= max(eps) <= 1, "invalid area or emissivity")
    require(min(eb) >= 0 and min(j) >= 0, "negative emissive power or radiosity")
    require(all(min(row) >= 0 for row in view), "negative view factor")

    totals = [sum(row) for row in view]
    defects = {(i, k): area[i] * view[i][k] - area[k] * view[k][i]
               for i in indices for k in range(i)}
    require(any(defects.values()) == (kind == "reciprocity"), "wrong reciprocity status")
    require(any(s != 1 for s in totals) == (kind == "summation"), "wrong summation status")

    gaps = []
    for i, row in enumerate(view):
        rho = 1 - eps[i]
        matrix_row = [int(k == i) - rho * row[k] for k in indices]
        gap = matrix_row[i] - sum(abs(matrix_row[k]) for k in indices if k != i)
        require(gap == 1 - rho * totals[i] and gap > 0, f"dominance at row {i}")
        gaps.append(gap)
        residual = sum(matrix_row[k] * j[k] for k in indices) - eps[i] * eb[i]
        require(residual == 0, f"radiosity residual at row {i}")
        irradiation = sum(row[k] * j[k] for k in indices)
        require(q[i] == area[i] * (j[i] - irradiation), f"heat rate at row {i}")
        if rho:
            require(q[i] == area[i] * eps[i] * (eb[i] - j[i]) / rho,
                    f"surface heat rate at row {i}")
        else:
            require(j[i] == eb[i] and q[i] == area[i] * (eb[i] - irradiation),
                    f"black wall at row {i}")
        exchange = sum(row[k] * (j[i] - j[k]) for k in indices)
        require(q[i] == area[i] * (exchange + (1 - totals[i]) * j[i]),
                f"exchange at row {i}")

    require(margin == min(gaps), "wrong minimum dominance margin")
    if kind != "summation":
        require(gaps == eps, "row margins differ from emissivities")
        require(min(eb) <= min(j) <= max(j) <= max(eb), "radiosity outside source bounds")
        if min(eb) == max(eb):
            require(j == eb and not any(q), "isothermal law failed")

    # Each unordered pair contributes its reciprocity defect times its radiosity jump.
    pairs = sum(d * (j[i] - j[k]) for (i, k), d in defects.items())
    missing = sum(area[i] * (1 - totals[i]) * j[i] for i in indices)
    require(net == sum(q) == pairs + missing, "incorrect net heat rate")
    require((net == 0) == (kind == "enclosure"), "wrong balance status")
    return n, area, eps, eb, view, q


def verify(records):
    counts = dict(enclosures=0, surfaces=0, black_walls=0, isothermal=0,
                  reciprocity_faults=0, summation_faults=0)
    sizes, features = set(), set()
    for line, record in enumerate(records, 1):
        try:
            n, area, eps, eb, view, q = check_record(record)
        except ValueError as exc:
            raise ValueError(f"enclosure record {line} failed ({exc})") from exc
        if record["kind"] != "enclosure":
            counts[record["kind"] + "_faults"] += 1
            continue
        sizes.add(n)
        counts["enclosures"] += 1
        counts["surfaces"] += n
        counts["black_walls"] += eps.count(1)
        if len(set(area)) > 1:
            features.add("unequal areas")
        if any(view[i][i] for i in range(n)):
            features.add("self-view")
        if min(eb) == max(eb):
            counts["isothermal"] += 1
            features.add("hot equilibrium" if eb[0] else "cold equilibrium")
        else:
            features.add("positive sources" if min(eb) else "zero source")
            if min(eps) == max(eps) == Fraction(1, 100000):
                features.add("small emissivity")
        if any(q):
            features.add("heat exchange")
    require(sizes == set(range(3, 9)), "missing enclosure sizes")
    expected = {"unequal areas", "self-view", "hot equilibrium", "cold equilibrium",
                "positive sources", "zero source", "small emissivity", "heat exchange"}
    require(features == expected, f"missing enclosure cases {sorted(expected - features)}")
    require(all(counts.values()), "incomplete enclosure or obstruction coverage")
    return counts


def mutations(records):
    """Challenge the physical checks directly, independent of the file digest."""
    tested = 0

    def reject(original, *changes):
        nonlocal tested
        altered = deepcopy(original)
        for *path, value in changes:
            target = altered
            for key in path[:-1]:
                target = target[key]
            target[path[-1]] = value
        try:
            check_record(altered)
        except ValueError:
            tested += 1
            return
        raise ValueError(f"undetected enclosure corruption {changes}")

    for kind in ("enclosure", "reciprocity", "summation"):
        row = next(r for r in records if r["kind"] == kind and any(map(number, r["q"])))
        i = next(k for k, heat in enumerate(row["q"]) if number(heat))
        for field in ("area", "eb", "j", "q"):
            reject(row, (field, i, str(number(row[field][i]) + 1)))
        reject(row, ("eps", i, str(number(row["eps"][i]) / 2)))
        k = (i + 1) % len(row["q"])
        reject(row, ("view", i, k, str(number(row["view"][i][k]) + 1)))
        reject(row, ("margin", str(number(row["margin"]) + 1)))
        reject(row, ("net", "1" if kind == "enclosure" else "0"))
        reject(row, ("kind", "reciprocity" if kind == "enclosure" else "enclosure"))
        # Equal and opposite errors preserve the global sum.
        reject(row, ("q", 0, str(number(row["q"][0]) + 1)),
               ("q", 1, str(number(row["q"][1]) - 1)))
    black = next(r for r in records if r["kind"] == "enclosure" and "1" in r["eps"])
    i = black["eps"].index("1")
    reject(black, ("j", i, str(number(black["j"][i]) + 1)))
    # Shift view within one row, retaining nonnegativity and exact summation.
    k = next(p for p, v in enumerate(black["view"][i]) if number(v))
    dest = (k + 1) % len(black["q"])
    shift = number(black["view"][i][k]) / 2
    reject(black, ("view", i, k, str(shift)),
           ("view", i, dest, str(number(black["view"][i][dest]) + shift)))
    for change in (("eps", 0, "0"), ("eps", 0, "2"), ("area", 0, "0"),
                   ("eb", 0, "-1"), ("view", 0, 0, "-1"), ("view", 0, []),
                   ("eps", 0, "2/2"), ("net", 0), ("extra", "0")):
        reject(black, change)
    return tested
