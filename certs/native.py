"""Cross-check the integer engine against fractions in physical units."""

import json
import subprocess
from collections import Counter
from fractions import Fraction as Q


def require(condition, what):
    if not condition:
        raise ValueError(what)


def integers(value):
    if type(value) is list:
        return all(map(integers, value))
    return type(value) is int and -(1 << 63) <= value < 1 << 63


def slab(row):
    require(row.keys() == set("kind m t in s dd step negative".split()), "slab fields")
    require(all(len(row[k]) == 6 for k in ("t", "s", "dd", "step", "negative")), "cell count")
    mu = Q(row["m"], 8)
    dd = step = Q(row["in"])
    require(0 < mu < 1 and dd > 0, "slab input")
    for i in range(6):
        s = row["s"][i]
        dt = Q(row["t"][i], 8)
        require(dt > 0 and s >= 0, "cell input")
        # Check the actual intensities, including transmitted negative DD inputs.
        u, v = row["dd"][i], row["step"][i]
        require(len(u) == len(v) == 2 and min(u[1], v[1]) > 0, "invalid scale")
        next_dd = Q(*u)
        next_step = Q(*v)
        require((next_dd-dd)*mu == dt*(s-(dd+next_dd)/2), "DD collision rate")
        require((next_step-step)*mu == dt*(s-next_step), "step collision rate")
        require(next_step > 0 and row["negative"][i] == (next_dd < 0), "face sign")
        dd, step = next_dd, next_step


def box(row):
    require(row.keys() == set("kind a g r eb j q residual net".split()), "box fields")
    a, g, j = row["a"], row["g"], row["j"]
    n = len(a)
    require(3 <= n <= 8 and min(a) > 0, "box areas")
    require(all(len(row[k]) == n for k in ("g", "r", "eb", "j", "q", "residual")),
            "box shape")
    require(all(len(v) == n and min(v) >= 0 for v in g), "exchange shape")
    require(min(j + row["eb"] + row["r"]) >= 0, "box domain")
    for i in range(n):
        require(g[i] == [v[i] for v in g] and sum(g[i]) == a[i], "exchange areas")
        eps = Q(1, 1+row["r"][i])
        eb = Q(row["eb"][i], a[i])
        irradiation = Q(sum(x*y for x, y in zip(g[i], j)), a[i])
        defect = j[i] - (1-eps)*irradiation - eps*eb
        require(a[i]*defect/eps == row["residual"][i] == 0, "matrix residual")
        require(a[i]*eps*(eb-irradiation) == row["q"][i], "surface heat rate")
    require(sum(row["q"]) == row["net"] == 0, "net heat")
    return n


def verify(executable):
    sizes, slabs = Counter(), 0
    with subprocess.Popen([str(executable), "--dump"], stdout=subprocess.PIPE) as process:
        try:
            for index, line in enumerate(process.stdout, 1):
                row = json.loads(line)
                require(all(integers(v) for k, v in row.items() if k != "kind"),
                        "non-int64 quantity")
                if row["kind"] == "slab":
                    slab(row)
                    slabs += 1
                elif row["kind"] == "box":
                    sizes[box(row)] += 1
                else:
                    raise ValueError("unknown native record")
        except (ValueError, KeyError, TypeError) as error:
            process.terminate()
            raise ValueError(f"native record {index} failed ({error})") from error
    require(process.returncode == 0, "native dump failed")
    require(slabs == 1027 and sizes == {n: 1027 for n in range(3, 9)}, "native coverage")
    return dict(native_slabs=slabs, native_boxes=sum(sizes.values()))
