"""Check exact witnesses against the equations. No generator imports or floats."""

import json
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from pathlib import Path

DATA = Path(__file__).resolve().parents[1] / "data"


class Invalid(ValueError):
    """A failed proof obligation."""


def require(ok, reason):
    if not ok:
        raise Invalid(reason)


def rational(value):
    require(type(value) is str, "rational type")
    try:
        x = Q(value)
    except (ValueError, ZeroDivisionError) as error:
        raise Invalid("rational syntax") from error
    require(str(x) == value, "reduced rational")
    return x


def integer(value):
    require(type(value) is int, "integer type")
    return value


def fields(row, names):
    require(type(row) is dict and set(row) == set(names.split()), "record schema")


def size(xs, n):
    require(type(xs) is list and len(xs) == n, "array shape")
    return xs


def vector(xs, n):
    return [rational(x) for x in size(xs, n)]


def matrix(xs, n):
    return [vector(row, n) for row in size(xs, n)]


def probability(xs):
    require(min(xs) > 0 and sum(xs) == 1, "positive probability")


def transpose(a):
    return [list(column) for column in zip(*a, strict=True)]


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def multiply(a, b):
    columns = transpose(b)
    return [[dot(row, col) for col in columns] for row in a]


def diagonal(n, value):
    return [[value if i == j else Q(0) for j in range(n)] for i in range(n)]


def spd(a):
    """Successive Schur complements are positive iff every pivot is positive."""
    require(a == transpose(a), "symmetry")
    while a:
        pivot = a[0][0]
        require(pivot > 0, "positive definite")
        a = [[x - row[0] * y / pivot for x, y in zip(row[1:], a[0][1:], strict=True)]
             for row in a[1:]]


def ou(row):
    fields(row, "kind gamma theta omega K B A D S m C dm dC H")
    kind = row["kind"]
    require(type(row["A"]) is list and 1 <= len(row["A"]) <= 4, "dimension")
    n = len(row["A"])
    g, t, w = (rational(row[key]) for key in ("gamma", "theta", "omega"))
    b, a, d, s, c, dc, h = (matrix(row[key], n) for key in ("B", "A", "D", "S", "C", "dC", "H"))
    m, dm = (vector(row[key], n) for key in ("m", "dm"))
    for cov in (d, s, c):
        spd(cov)
    require(multiply(b, transpose(b)) == d, "noise covariance")
    if kind == "general":
        require(g == t == w == 0 and row["K"] == [], "general parameters")
    else:
        require(kind in ("thermal", "gibbs", "rotation") and min(g, t) > 0, "thermal parameters")
        k = matrix(row["K"], n)
        spd(k)
        require(d == diagonal(n, t / g), "Einstein relation")
        require(multiply(k, s) == diagonal(n, t), "Gibbs covariance")
        if kind in ("thermal", "rotation"):
            require(k == diagonal(n, g**2) and s == diagonal(n, t / g**2), "isotropic trap")
        if kind == "rotation":
            require(n == 2 and w != 0 and a == [[g, -w], [w, g]], "rotation")
        else:
            require(w == 0 and k == [[g * x for x in line] for line in a], "gradient drift")
            require(h == diagonal(n, 0), "equilibrium current")

    # Recover dC from the raw second moment, including the evolving mean.
    require(dm == [-dot(line, m) for line in a], "mean ODE")
    raw = [[c[i][j] + m[i] * m[j] for j in range(n)] for i in range(n)]
    ar = multiply(a, raw)
    equilibrium = multiply(a, s)
    hs = multiply(h, s)
    for i, j in product(range(n), repeat=2):
        dr = dc[i][j] + m[i] * dm[j] + dm[i] * m[j]
        require(dr + ar[i][j] + ar[j][i] == 2 * d[i][j], "second moment ODE")
        require(equilibrium[i][j] + equilibrium[j][i] == 2 * d[i][j], "Lyapunov")
        require(hs[i][j] == d[i][j] - equilibrium[i][j], "Gaussian current")
        require(hs[i][j] + hs[j][i] == 0, "Gaussian quadratic coefficient")
    require(sum(h[i][i] for i in range(n)) == 0, "Gaussian constant coefficient")
    if kind == "rotation":
        # E[(Hx)^T D^-1 (Hx)] = tr(H S H^T) / D_11 for scalar D.
        rate = sum(dot(x, y) for x, y in zip(hs, h, strict=True)) / d[0][0]
        require(h == [[0, w], [-w, 0]] and rate == 2 * w**2 / g > 0, "circulation")
    return kind, n


def discrete(row):
    fields(row, "alpha sigma m0 v0 n k m v s corr")
    a, noise, m0, v0, m, v, s, corr = (rational(row[key]) for key in
                                       ("alpha", "sigma", "m0", "v0", "m", "v", "s", "corr"))
    n, k = integer(row["n"]), integer(row["k"])
    require(abs(a) < 1 and noise > 0 and v0 >= 0 and n >= 0, "AR(1) domain")
    require((1 - a * a) * s == noise**2, "fixed variance")
    require(m == a**n * m0, "geometric mean")
    require(v - s == a**(2 * n) * (v0 - s), "variance relaxation")
    require(corr == s * a**abs(k), "autocovariance")
    return sign(a), sign(k), n == 0


def sign(x):
    return int(x > 0) - int(x < 0)


def current(w, p):
    return [[p[i] * w[i][j] - p[j] * w[j][i] for j in range(len(w))]
            for i in range(len(w))]


def continuity(w, p):
    """Build the column generator independently of the edge divergence."""
    n = len(w)
    require(all(x >= 0 for line in w for x in line) and
            all(w[i][i] == 0 for i in range(n)), "transition rates")
    generator = transpose(w)
    for i in range(n):
        generator[i][i] = -sum(w[i])
    require(all(sum(col) == 0 for col in transpose(generator)), "column sums")
    dp = [dot(line, p) for line in generator]
    require(sum(dp) == 0, "mass")
    require(dp == [-sum(line) for line in current(w, p)], "edge divergence")
    return dp


def tree_paths(tree, root):
    paths = {root: [root]}
    stack = [root]
    while stack:
        u = stack.pop()
        for v in tree[u]:
            if v not in paths:
                paths[v] = paths[u] + [v]
                stack.append(v)
    require(len(paths) == len(tree), "connected tree")
    return paths


def products(w, path):
    forward = backward = Q(1)
    for i, j in zip(path, path[1:]):
        forward *= w[i][j]
        backward *= w[j][i]
    return forward, backward


def kolmogorov(w, edges, cycles, pi, balanced):
    """Recover a spanning tree from the chords, multiply each closed walk."""
    n = len(w)
    chords = {}
    for triple in size(cycles, len(edges) - n + 1):
        u, v, value = size(triple, 3)
        edge = integer(u), integer(v)
        require(edge in edges and edge not in chords, "chord")
        chords[edge] = rational(value)
    require(list(chords) == sorted(chords), "cycle order")
    tree = [[] for _ in w]
    for i, j in edges - chords.keys():
        tree[i].append(j)
        tree[j].append(i)
    paths = tree_paths(tree, 0)
    weights = []
    for i in range(n):
        f, b = products(w, paths[i])
        weights.append(f / b)
    norm = sum(weights)
    candidate = [x / norm for x in weights]
    for (u, v), ratio in chords.items():
        path = tree_paths(tree, v)[u]
        # Each omitted edge must be last in its fundamental cycle under
        # lexicographic edge order. This fixes the tree even on dense graphs.
        require(all(tuple(sorted(pair)) < (u, v) for pair in zip(path, path[1:])), "tree order")
        f, b = products(w, [u] + path)
        require(f == ratio * b, "cycle product")
        require((ratio == 1) == (weights[u] * w[u][v] == weights[v] * w[v][u]), "closure")
    require(balanced == all(x == 1 for x in chords.values()), "cycle criterion")
    require(balanced == (current(w, candidate) == diagonal(n, 0)), "tree potential")
    if balanced:
        require(candidate == pi, "reversible probability")


def entropy_bound(a, b):
    """Lower and upper endpoints for (a-b) log(a/b) via the atanh integral."""
    require(a > 0 and b > 0, "positive flux")
    z = (a - b) / (a + b)
    require(abs(z) < 1, "entropy domain")
    lower = 2 * (a - b) * z
    upper = lower / (1 - z**2)
    require(0 <= lower <= upper and (lower == 0) == (a == b), "entropy sign")
    require(lower * (a + b) == 2 * (a - b)**2, "entropy lower endpoint")
    return lower


def graph(row):
    fields(row, "kind rows cols W pi p dp J chi loss lower cycles")
    kind, rows, cols = row["kind"], integer(row["rows"]), integer(row["cols"])
    require(rows >= 1 and cols >= 2 and type(row["W"]) is list, "lattice shape")
    n = rows * cols
    require(len(row["W"]) == n, "site count")
    w, jstar = matrix(row["W"], n), matrix(row["J"], n)
    p, pi, dp = (vector(row[key], n) for key in ("p", "pi", "dp"))
    chi, loss, lower = (rational(row[key]) for key in ("chi", "loss", "lower"))
    probability(p)
    probability(pi)
    require(continuity(w, p) == dp, "master equation")
    require(continuity(w, pi) == [0] * n, "stationarity")
    require(jstar == current(w, pi), "stationary flux")
    require(all(bool(w[i][j]) == bool(w[j][i]) for i, j in product(range(n), repeat=2)),
            "bidirectional support")
    edges = {(i, j) for i in range(n) for j in range(i + 1, n) if w[i][j]}
    balanced = jstar == diagonal(n, 0)
    if kind == "path":
        require(rows == 1 and edges == {(i, i+1) for i in range(n - 1)}, "path")
        j = current(w, p)
        faces = [Q(0)] + [j[i][i+1] for i in range(n - 1)] + [Q(0)]
        require(dp == [faces[i] - faces[i+1] for i in range(n)], "reflecting continuity")
    elif kind == "grid":
        target = {(i, j) for i in range(n) for j in range(i + 1, n)
                  if abs(i // cols - j // cols) + abs(i % cols - j % cols) == 1}
        require(rows > 1 and edges == target and balanced, "reversible grid")
    elif kind == "ring":
        require(rows == 1 and n == len(edges) == 3 and not balanced, "driven ring")
        require(jstar[0][1] == jstar[1][2] == jstar[2][0] != 0, "constant ring flux")
    else:
        require(rows == 1 and kind == "network", "network")
    kolmogorov(w, edges, row["cycles"], pi, balanced)

    u = [p[i] / pi[i] for i in range(n)]
    require(chi == dot(u, p) - 1 >= 0, "chi square")
    require(loss == -2 * dot(u, dp), "chi derivative")
    quadratic = production = kl_bound = Q(0)
    for i, j in edges:
        a, b = pi[i] * w[i][j], pi[j] * w[j][i]
        quadratic += (a + b) * (u[i] - u[j])**2
        production += entropy_bound(a, b)
        if balanced:
            require(a == b, "conductance")
            kl_bound += entropy_bound(p[i] * w[i][j], p[j] * w[j][i])
    require(loss == quadratic >= 0, "Dirichlet dissipation")
    require((loss == 0) == (chi == 0) == (p == pi), "strict decay")
    require(lower == production and (lower == 0) == balanced, "steady entropy production")
    if balanced:
        require((kl_bound == 0) == (p == pi), "KL decay")
    return kind, balanced, p == pi


def triangles():
    """Exhaust all labelled three-state chains with directed rates in {1,2,3}."""
    p = [Q(1, 6), Q(1, 3), Q(1, 2)]
    total = reversible = 0
    for a, b, c, d, e, f in product(range(1, 4), repeat=6):
        w = [[0, a, b], [c, 0, d], [e, f, 0]]
        # Sum products of rates over the three trees pointing to each root.
        trees = [c*e + c*f + d*e, a*f + b*f + a*e, b*d + a*d + b*c]
        norm = sum(trees)
        pi = [Q(x, norm) for x in trees]
        require(continuity(w, pi) == [0, 0, 0], "directed trees")
        forward, reverse = a*d*e, b*c*f
        j = current(w, pi)
        require(j[0][1] == j[1][2] == j[2][0] == Q(forward - reverse, norm), "ring flux")
        balanced = j == diagonal(3, 0)
        require(balanced == (forward == reverse), "triangle criterion")
        ratio = str(Q(forward, reverse))
        kolmogorov(w, {(0, 1), (0, 2), (1, 2)}, [[1, 2, ratio]], pi, balanced)

        # The centred difference of a quadratic gives its exact derivative.
        dp = continuity(w, p)
        h = Q(1, 24)

        def chi(t):
            return sum((p[i] + t * dp[i] - pi[i])**2 / pi[i] for i in range(3))

        loss = (chi(-h) - chi(h)) / (2 * h)
        u = [p[i] / pi[i] for i in range(3)]
        energy = sum(pi[i] * w[i][k] * (u[i] - u[k])**2
                     for i, k in product(range(3), repeat=2))
        require(loss == energy >= 0 and (loss == 0) == (p == pi), "triangle decay")
        total += 1
        reversible += balanced
    require((total, reversible) == (729, 93), "triangle coverage")
    return total, reversible


def noise(row):
    fields(row, "a b gamma center ito strat correction")
    a, b, g, c, ito, strat, correction = (rational(row[key]) for key in
                                          ("a", "b", "gamma", "center", "ito",
                                           "strat", "correction"))
    require(min(a, a + b, g) > 0 and 0 < c < 1, "affine noise domain")
    require(2 * correction == (a + b * c) * b, "noise-induced drift")
    for mode, convention in ((ito, Q(0)), (strat, Q(1, 2))):
        # At zero current, D rho'/rho = drift + convention * D' - D'.
        require(0 < mode < 1, "interior mode")
        derivative = b * (a + b * mode)
        require(-g * (mode - c) + convention * derivative == derivative, "zero slope")
        require(-g + (convention - 1) * b**2 < 0, "unique maximum")
    require(sign(strat - ito) == sign(b) == sign(correction), "mode shift")
    return sign(b)


def cfl(row):
    fields(row, "n r dt p q factor")
    n = integer(row["n"])
    r, dt, factor = (rational(row[key]) for key in ("r", "dt", "factor"))
    require(n >= 4 and n % 2 == 0 and r > 0 and dt >= 0, "periodic lattice")
    p, q = (vector(row[key], n) for key in ("p", "q"))
    require(sum(p) == p.count(1) == 1 and min(p) == 0, "unit spike")
    step = diagonal(n, Q(1))
    for i in range(n):
        for j in ((i - 1) % n, (i + 1) % n):
            step[i][j] += r * dt
            step[i][i] -= r * dt
    require(q == [dot(line, p) for line in step] and sum(q) == 1, "Euler step")
    safe = 2 * r * dt <= 1
    for col in transpose(step):
        require(sum(col) == 1 and (min(col) >= 0) == safe, "simplex")
    require((min(q) >= 0) == safe, "negative spike witness")
    alternating = [(-1)**i for i in range(n)]
    require([dot(alternating, col) for col in transpose(step)] ==
            [factor * x for x in alternating], "alternating left eigenvector")
    require(abs(dot(alternating, p)) == 1 and (factor < -1) == (not safe), "blowup")
    require(all(sum(line) == 1 for line in step), "uniform fixed point")
    return sign(2 * r * dt - 1)


def boundary_cases():
    # Conservation needs neither connectivity nor reverse rates.
    arcs = [(i, j) for i, j in product(range(3), repeat=2) if i != j]
    for mask in range(1 << len(arcs)):
        rates = diagonal(3, Q(0))
        for bit, (i, j) in enumerate(arcs):
            if mask & (1 << bit):
                rates[i][j] = Q(i + 1, j + 1)
        continuity(rates, [Q(1, 4), Q(3, 4), Q(0)])

    # Reflecting interval, f=-x, sigma=1+x. The two affine numerators
    # are strictly negative on the whole interval, hence both maxima are at 0.
    for x, coefficient in product((0, 1), (Q(1), Q(1, 2))):
        require(-x - coefficient * (1 + x) < 0, "boundary mode")

    # Reflecting three-site chain, r dt = 3/5. The centre goes negative
    # but all three independent modes are bounded.
    step = [[Q(x, 5) for x in line] for line in ((2, 3, 0), (3, -1, 3), (0, 3, 2))]
    require(step[1][1] < 0, "reflecting negativity")
    modes = (([1, 1, 1], Q(1)), ([1, 0, -1], Q(2, 5)), ([1, -2, 1], Q(-4, 5)))
    for v, eigenvalue in modes:
        require(abs(eigenvalue) <= 1 and
                [dot(line, v) for line in step] == [eigenvalue * x for x in v], "bounded modes")


CHECKS = dict(ou=ou, discrete=discrete, graph=graph, noise=noise, cfl=cfl)


def coverage(stats):
    require(set(stats["ou"]) == set(product(("thermal", "gibbs", "general"), range(1, 5)))
            | {("rotation", 2)}, "OU coverage")
    require(set(stats["noise"]) == set(stats["cfl"]) == {-1, 0, 1}, "regime coverage")
    require({x[:2] for x in stats["discrete"]} == set(product(range(-1, 2), repeat=2))
            and any(key[2] for key in stats["discrete"]), "discrete coverage")
    graph_types = (("path", True), ("grid", True), ("ring", False),
                   ("network", True), ("network", False))
    require(set(stats["graph"]) == {(*pair, flag) for pair in graph_types for flag in (True, False)},
            "graph coverage")


def read_records(name):
    content = (DATA / (name + ".jsonl")).read_bytes()
    lines = content.splitlines(keepends=True)
    require(lines and len(lines) == len(set(lines)), "empty or duplicate records")
    for line in lines:
        row = json.loads(line)
        canonical = json.dumps(row, sort_keys=True, separators=(",", ":")) + "\n"
        require(canonical.encode("ascii") == line, "canonical JSON line")
        yield row


def main():
    require({p.stem for p in DATA.glob("*.jsonl")} == CHECKS.keys(), "corpus files")
    stats = {}
    cases = {}
    for name, check in CHECKS.items():
        stats[name] = Counter()
        cases[name] = list(read_records(name))
        for index, row in enumerate(cases[name], start=1):
            try:
                stats[name][check(row)] += 1
            except Invalid as error:
                raise Invalid(f"{name}.jsonl line {index} failed {error}") from error
    coverage(stats)
    boundary_cases()
    total, reversible = triangles()
    print(f"Triangle PASS chains={total} reversible={reversible} driven={total - reversible}")
    cycles = [c for row in cases["graph"] for c in row["cycles"]]
    print("Exact PASS", *(f"{key}={len(rows)}" for key, rows in cases.items()),
          f"cycles={len(cycles)} nonunit={sum(c[2] != '1' for c in cycles)} directed_supports=64")
    print(f"Python rejected_mutations={mutations(cases)}")


def perturbations(obj):
    """Change every scalar leaf individually, including inputs and metadata."""
    if type(obj) in (dict, list):
        if not obj:
            yield ["0"]
        for key in (obj if type(obj) is dict else range(len(obj))):
            for change in perturbations(obj[key]):
                copy = obj.copy()
                copy[key] = change
                yield copy
    elif type(obj) is int:
        yield obj + 1
    elif obj in ("thermal", "gibbs", "rotation", "general", "grid", "path", "ring", "network"):
        yield "unknown"
    else:
        value = rational(obj)
        yield str(value + (1 if value >= 0 else -1))


def mutations(cases):
    count = 0

    def reject(name, faulty):
        nonlocal count
        try:
            CHECKS[name](faulty)
        except Invalid:
            count += 1
        else:
            raise Invalid(f"{name} accepted mutation {faulty}")

    representatives = {
        "ou": [next(r for r in cases["ou"] if len(r["A"]) == 2 and r["kind"] == kind)
               for kind in ("thermal", "gibbs", "rotation", "general")],
        "graph": [next(r for r in cases["graph"] if r["kind"] == kind and r["p"] != r["pi"])
                  for kind in ("path", "grid", "ring", "network")],
        "discrete": [next(r for r in cases["discrete"] if r["alpha"] == "1/2" and
                          r["n"] == 7 and r["v0"] != r["s"])],
        "noise": [next(r for r in cases["noise"] if r["b"] == "1/3")],
        "cfl": [next(r for r in cases["cfl"] if rational(r["factor"]) < -1)],
    }
    for name, rows in representatives.items():
        for row in rows:
            for faulty in perturbations(row):
                reject(name, faulty)
            for field in row:
                reject(name, {key: x for key, x in row.items() if key != field})
            reject(name, dict(row, extra="0"))

    # Plausible normalization and sign mistakes, with well-formed fields.
    path, grid, ring, _ = representatives["graph"]
    reject("graph", dict(path, loss=str(rational(path["loss"]) / 2)))
    reject("graph", dict(grid, cycles=[]))
    reject("graph", dict(ring, cycles=[[1, 2, "1/8"]]))
    reject("graph", dict(ring, J=transpose(ring["J"])))
    reject("graph", dict(ring, lower="0"))
    reject("graph", dict(ring, p=["0", "0", "1"]))
    rotation = representatives["ou"][2]
    reject("ou", dict(rotation, H=transpose(rotation["H"])))
    reject("ou", dict(rotation, D=[["1/2", "0"], ["0", "1/2"]]))
    discrete_case = representatives["discrete"][0]
    for change in ({"k": True}, {"n": -1}, {"s": "1/0"}, {"alpha": "2/4"}, {"sigma": 1}):
        reject("discrete", dict(discrete_case, **change))
    noise_case = representatives["noise"][0]
    reject("noise", dict(noise_case, ito=noise_case["strat"], strat=noise_case["ito"]))
    spike = representatives["cfl"][0]
    reject("cfl", dict(spike, q=[str(abs(rational(x))) for x in spike["q"]]))
    return count


if __name__ == "__main__":
    main()
