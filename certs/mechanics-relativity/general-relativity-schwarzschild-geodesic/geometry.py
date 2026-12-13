"""Reconstruct equatorial metric certificates in ingoing coordinates."""

import json
from fractions import Fraction as Q
from itertools import combinations, product
from pathlib import Path


def require(ok, message):
    if not ok:
        raise ValueError(message)


def determinant(a):
    if len(a) == 1:
        return a[0][0]
    return sum((-1)**i * x * determinant([r[:i] + r[i+1:] for r in a[1:]])
               for i, x in enumerate(a[0]) if x)


def multiply(a, b):
    return [[sum(x*y for x, y in zip(row, col)) for col in zip(*b)] for row in a]


def pullback(g, jacobian):
    return multiply(list(zip(*jacobian)), multiply(g, jacobian))


def curvature(m, r, inverse):
    """Build R_abcd from the metric jet, check Ricci and contract all indices."""
    # Indices 0,1,2,3 correspond to v,r,theta,phi. Differentiate before
    # setting theta = pi/2. The last second derivative survives at the equator.
    first = {(0, 0, 1): -2*m/r**2, (2, 2, 1): 2*r, (3, 3, 1): 2*r}
    second = {(0, 0, 1, 1): 4*m/r**3, (2, 2, 1, 1): 2,
              (3, 3, 1, 1): 2, (3, 3, 2, 2): -2*r**2}
    axes = range(4)
    nonzero = [(i, j, inverse[i][j]) for i, j in product(axes, repeat=2)
               if inverse[i][j]]
    # Christoffel symbols of the first kind, with the first index lowered.
    gamma = {}
    for i, a, b in product(axes, repeat=3):
        gamma[i, a, b] = Q(1, 2) * (first.get((i, b, a), 0)
                                     + first.get((i, a, b), 0)
                                     - first.get((a, b, i), 0))

    tensor = {}
    pairs = list(combinations(axes, 2))
    for (a, b), (c, d) in product(pairs, repeat=2):
        linear = (second.get((a, d, b, c), 0) + second.get((b, c, a, d), 0)
                  - second.get((a, c, b, d), 0) - second.get((b, d, a, c), 0))
        quadratic = sum(x * (gamma[i, a, d]*gamma[j, b, c]
                             - gamma[i, a, c]*gamma[j, b, d])
                        for i, j, x in nonzero)
        value = Q(1, 2)*linear + quadratic
        if value:
            tensor[a, b, c, d] = tensor[b, a, d, c] = value
            tensor[b, a, c, d] = tensor[a, b, d, c] = -value

    for b, d in product(axes, repeat=2):
        ricci = sum(x*tensor.get((i, b, j, d), 0) for i, j, x in nonzero)
        require(ricci == 0, "nonzero Ricci component")
    raise_index = [[(j, x) for i, j, x in nonzero if i == a] for a in axes]
    total = Q(0)
    for (a, b, c, d), value in tensor.items():
        terms = product(raise_index[a], raise_index[b], raise_index[c], raise_index[d])
        for (i, x), (j, y), (k, z), (p, w) in terms:
            total += value * x*y*z*w * tensor.get((i, j, k, p), 0)
    return total


def geometry(m, r):
    m, r = Q(m), Q(r)
    require(m > 0 and r > 0, "positive mass and areal radius required")
    f = (r - 2*m)/r
    radial = [[-f, 1], [1, 0]]
    g = [[-f, 1, 0, 0], [1, 0, 0, 0], [0, 0, r*r, 0], [0, 0, 0, r*r]]
    inverse = [[0, 1, 0, 0], [1, f, 0, 0], [0, 0, 1/r**2, 0], [0, 0, 0, 1/r**2]]
    require(multiply(g, inverse) == [[int(i == j) for i in range(4)] for j in range(4)],
            "metric inverse")
    det_vr, det_full = determinant(radial), determinant(g)
    require(det_vr == -1 and det_full == -r**4, "ingoing determinants")

    # The two radial columns form an orthonormal frame, with the first
    # future-directed at infinity. Both angular entries are positive.
    u, s = (f - 1)/2, (f + 1)/2
    require(pullback(radial, [[1, 1], [u, s]]) == [[-1, 0], [0, 1]], "signature")
    # Every nonzero future causal tangent has frame coefficients A>0,
    # |B|<=A even with angular motion. Hence r'/A <= u + |s|.
    require(u + abs(s) == max(-1, f), "radial speed bound")
    if r < 2*m:
        require(-f > 0 and u + abs(s) < 0, "interior causal obstruction")
    elif r == 2*m:
        require(f == 0 and u + abs(s) == 0, "null horizon")
    else:
        require(-f < 0, "exterior Killing norm")

    # For ingoing flat spatial slices, dv = dτ + dr/(1+β), β²=2m/r.
    # The cross and radial residuals after clearing (1+β) and (1+β)²
    # both reduce to 1-f-β², so no irrational square root is evaluated.
    beta2 = 2*m/r
    require(1 - f - beta2 == 0 and -f - beta2 == -1, "Gullstrand–Painlevé metric")

    grr = det_tr = None
    if f:
        grr = 1/f
        original = [[-f, 0], [0, grr]]
        det_tr = determinant(original)
        require(det_tr == -1 and (-f)*grr < 0, "Schwarzschild signature")
        require(pullback(original, [[1, -grr], [0, 1]]) == radial, "ingoing change")
    k = curvature(m, r, inverse)
    require(k*r**6 == 48*m*m, "Kretschmann contraction")
    if not f:
        require(k == 3/(4*m**4) > 0, "horizon curvature")
    return dict(m=m, r=r, f=f, gtt=-f, grr=grr, det_tr=det_tr, det_vr=det_vr,
                det_full=det_full, k=k, norm_sign=int(f < 0) - int(f > 0))


def singularity_witnesses(m, bound, epsilon):
    """For arbitrary positive rational bounds, construct points within epsilon."""
    m, bound, epsilon = Q(m), Q(bound), Q(epsilon)
    require(bound > 0 and epsilon > 0, "positive divergence bounds required")
    h = 2*m
    kh = geometry(m, h)["k"]
    n = 2 + bound + bound/kh + h/epsilon
    require(n > 2 and 0 < h/n < epsilon, "punctured neighbourhood")
    for side in (-1, 1):
        point = geometry(m, h + side*h/n)
        require(side*point["grr"] == n + side > bound, "one-sided metric pole")
    require(geometry(m, h/n)["k"] == kh*n**6 > bound, "central curvature divergence")


def reference_grid():
    ratios = ("1/1000", "1/3", "1", "199999/100000", "2", "200001/100000",
              "5/2", "3", "4", "6", "10", "100")
    expected = {}
    for m in map(Q, ("1/7", "1", "3/2", "11/3", "37")):
        singularity_witnesses(m, Q(10**12), Q(1, 10**12))
        for ratio in map(Q, ratios):
            row = geometry(m, m*ratio)
            expected[str(m), str(m*ratio)] = {
                k: str(v) if v is not None else None for k, v in row.items()
            }
    return expected


def encode(row):
    return json.dumps(row, sort_keys=True, separators=(",", ":")) + "\n"


def verify_line(line, expected):
    row = json.loads(line)
    require(isinstance(row, dict) and encode(row) == line, "noncanonical JSON line")
    key = row.get("m"), row.get("r")
    require(all(isinstance(value, str) for value in key) and key in expected,
            "unknown geometry point")
    require(row == expected[key], f"geometry mismatch at {key}")
    return key


def mutations(expected):
    killed = 0
    for row in expected.values():
        for name, value in row.items():
            replacement = "0" if value is None else str(Q(value) + 1)
            for change in (replacement, False, "1/0"):
                try:
                    verify_line(encode({**row, name: change}), expected)
                except ValueError:
                    killed += 1
                else:
                    raise RuntimeError(f"surviving geometry mutation in {name}")
    return killed


def main():
    expected = reference_grid()
    source = Path(__file__).with_name("data") / "geometry.jsonl"
    seen = set()
    with source.open(encoding="ascii", newline="") as stream:
        for line in stream:
            key = verify_line(line, expected)
            require(key not in seen, "duplicate geometry point")
            seen.add(key)
    require(seen == expected.keys(), "incomplete geometry grid")
    print(f"geometry PASS rows={len(seen)} mutations_rejected={mutations(expected)}")


if __name__ == "__main__":
    main()
