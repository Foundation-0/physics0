"""Recompute the independent C fixtures with unbounded integers."""

import json
import subprocess
from collections import Counter


def _require(condition, message):
    if not condition:
        raise ValueError(message)


def _sign(x):
    return (x > 0) - (x < 0)


def _ring(row):
    _require(set(row) == {"alpha", "phi", "rhs", "residual", "neutrality"}, "ring schema")
    p, rhs, errors = row["phi"], row["rhs"], row["residual"]
    n, alpha = len(p), row["alpha"]
    _require(all(type(x) is int for x in [alpha, row["neutrality"]] + p + rhs + errors),
             "integer ring fields")
    _require(n == len(rhs) == len(errors) > 0 and rhs[0] and not any(rhs[1:]), "point source")
    flux = [p[i] - p[i-1] for i in range(n)]
    for j in range(n):
        divergence = flux[j] - flux[(j+1) % n]
        _require(divergence + alpha*p[j] - rhs[j] == errors[j] == 0, "C stencil")
    _require(alpha * sum(p) - sum(rhs) == row["neutrality"] == 0, "C neutrality")
    return n, alpha, _sign(rhs[0])


def _wave(r):
    _require(set(r) == set("b k2 t c2 w h u bg em gap cut uh sum product disc lower poly".split())
             and all(type(x) is int for x in r.values()), "wave schema")
    b, k, w = r["b"], r["k2"], r["w"]
    _require(min(b, r["t"], r["c2"], r["h"], r["u"]) > 0 and min(k, w) >= 0,
             "wave domain")
    p = b + b
    _require(r["bg"] - p == 3 * k * r["t"] and r["em"] - p == k * r["c2"]
             and r["uh"] - p == r["h"]**2, "C dispersion")
    _require(r["gap"] + p == w and r["cut"] == _sign(w - p), "C cutoff")
    a = k * r["u"]
    s, t = r["sum"], r["product"]
    _require(s == 2*a + p and t == a**2 - p*a and r["disc"] == s**2 - 4*t > 0,
             "C discriminant")
    _require(r["poly"] == w*(w - s) + t and r["lower"] == _sign(t), "C stability")
    return r["cut"], r["lower"], a == 0


def cross_check(binary):
    result = subprocess.run([binary, "--dump"], capture_output=True, text=True, check=True)
    rings, waves = Counter(), []
    for line in result.stdout.splitlines():
        row = json.loads(line)
        if "alpha" in row:
            rings[_ring(row)] += 1
        else:
            waves.append(_wave(row))
    required = Counter((n, a, s) for n in range(1, 31) for a in range(1, 5) for s in (-1, 1))
    _require(rings == required, "missing or repeated native rings")
    _require(len(waves) == 257 and {c for c, _, _ in waves} == {-1, 0, 1}
             and {(s, zero) for _, s, zero in waves}
             == {(-1, False), (1, False), (0, True), (0, False)}, "native wave coverage")
    print(f"Cross-check passed for {len(rings)} native rings and {len(waves)} wave rows")
