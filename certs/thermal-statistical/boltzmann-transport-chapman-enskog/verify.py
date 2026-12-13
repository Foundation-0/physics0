"""Verify the complete data grid and its mathematical claims without generator code."""

import argparse
import hashlib
import json
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement, product
from math import prod
from pathlib import Path

ROOT = Path(__file__).resolve().parent
CS2 = Q(1, 3)
HALF = Q(1, 2)


class Invalid(ValueError):
    """A schema, coverage or mathematical check failed."""


def require(ok, detail):
    if not ok:
        raise Invalid(detail)


def rational(s):
    require(type(s) is str, "expected rational string")
    value = Q(s)
    require(str(value) == s, "noncanonical rational")
    return value


def vector(seq):
    require(type(seq) is list, "expected vector")
    return tuple(map(rational, seq))


def sign(x):
    return int(x > 0) - int(x < 0)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def axes(d):
    return sorted(tuple(s if j == a else 0 for j in range(d))
                  for a in range(d) for s in (-1, 1))


def stencil(d, axial=False):
    unit = axes(d)
    vectors = set(unit)
    if d > 1 and not axial:
        vectors.update(tuple(x + y for x, y in zip(a, b))
                       for a, b in combinations(unit, 2) if dot(a, b) == 0)
    c = [(0,) * d, *sorted(vectors)]
    if axial:
        weights = [Q(1, 3)] + [Q(1, 6)] * 4
    elif d == 3:
        weights = [Q(1, 3)] + [Q(1, 18 if v in unit else 36) for v in c[1:]]
    else:
        weights = [prod(Q(1, 6) if x else Q(2, 3) for x in v) for v in c]
    return c, tuple(weights)


STENCILS = {"D1Q3": stencil(1), "D2Q9": stencil(2), "D3Q19": stencil(3),
            "D2Q5": stencil(2, axial=True)}


def gaussian(index):
    # Wick contraction by pairing the first index with each matching index.
    if not index:
        return Q(1)
    return CS2 * sum(gaussian(index[1:j] + index[j+1:])
                     for j in range(1, len(index)) if index[j] == index[0])


def moment(c, f, index):
    return dot(f, (prod(v[j] for j in index) for v in c))


def lattice(row):
    name, nodes, coeff, tensors = row
    c, w = STENCILS[name]
    require(all(type(x) is int for v in nodes for x in v) and
            nodes == list(map(list, c)), "velocity set")
    require(vector(coeff) == w and min(w) > 0, "quadrature weights")
    require(len(tensors) == 5, "tensor ranks")
    misses = set()
    for rank, values in enumerate(tensors):
        for index, value in zip(product(range(len(c[0])), repeat=rank),
                                vector(values), strict=True):
            require(moment(c, w, index) == value, "tensor entry")
            if value != gaussian(index):
                require(value == 0 and gaussian(index) == Q(1, 9), "mixed residual")
                misses.add(index)
    failed = {ij for ij in product((0, 1), repeat=4) if sum(ij) == 2}
    require(misses == (failed if name == "D2Q5" else set()), "isotropy")
    return name


def coefficients(c, w):
    # Test every coefficient in 1, u_a, u_a u_b (a <= b) for unit density.
    d = len(c[0])
    terms = [(), *((a,) for a in range(d)), *combinations_with_replacement(range(d), 2)]
    checked = 0
    for term in terms:
        if not term:
            f = w
        elif len(term) == 1:
            f = tuple(p * v[term[0]] / CS2 for v, p in zip(c, w))
        else:
            a, b = term
            f = tuple(p * (v[a] * v[b] - CS2 * (a == b)) /
                      (CS2**2 * (1 + (a == b))) for v, p in zip(c, w))
        for rank in range(3):
            for index in product(range(d), repeat=rank):
                target = gaussian(index) if not term else int(tuple(sorted(index)) == term)
                require(moment(c, f, index) == target, "polynomial coefficient")
                checked += 1
    return checked


def conserved(c, f):
    return sum(f), tuple(dot(f, col) for col in zip(*c))


def maxwellian(c, w, rho, u):
    # Complete the square in c.u.
    offset = HALF - dot(u, u) / (2 * CS2)
    return tuple(rho * p * (offset + HALF * (1 + dot(v, u) / CS2)**2)
                 for v, p in zip(c, w))


def equilibrium(row):
    name, density, speed, populations, mass, first, second, relaxed = row
    c, w = STENCILS[name]
    rho, u = rational(density), vector(speed)
    f, post = vector(populations), vector(relaxed)
    require(rho > 0 and f == maxwellian(c, w, rho, u), "quadratic equilibrium")
    target = rho, tuple(rho * x for x in u)
    require(conserved(c, f) == (rational(mass), vector(first)) == target, "moments")
    for (a, b), x in zip(product(range(len(u)), repeat=2), vector(second), strict=True):
        require(moment(c, f, (a, b)) == x == rho * (u[a]*u[b] + CS2*(a == b)),
                "Euler flux")
    perturb = [Q(0)] * len(c)
    for s in (-1, 1):
        perturb[c.index((s,) + (0,) * (len(u)-1))] = rho / 1000
    perturb[0] = -sum(perturb)
    before = tuple(x + h for x, h in zip(f, perturb))
    require(conserved(c, before) == conserved(c, post) == target, "BGK invariants")
    require(all(5 * (z - y) == 4 * (x - y)
                for x, y, z in zip(f, before, post, strict=True)), "relaxation")
    return name, rho, u


def elastic_channels():
    # A binary channel is a pair of different unordered multisets with
    # identical total particle number, momentum and twice kinetic energy.
    for label, dim in (("four", 2), ("six", 3)):
        velocities = axes(dim)
        groups = {}
        for i, j in combinations_with_replacement(range(2 * dim), 2):
            a, b = velocities[i], velocities[j]
            key = (2, tuple(x + y for x, y in zip(a, b)), dot(a, a) + dot(b, b))
            for other in groups.setdefault(key, []):
                yield (label, other + (i, j)), velocities
            groups[key].append((i, j))
    # Lift the transverse bin to an opposite pair before computing energy.
    yield ("reduced", (0, 2, 1, 1)), [(-1, 0), (0, 1), (1, 0), (0, -1)]


CHANNELS = dict(elastic_channels())


def channel(row):
    model, ijkl, populations, left, right, lower, upper = row
    require(len(ijkl) == 4 and all(type(i) is int for i in ijkl), "pair indices")
    ijkl = tuple(ijkl)
    c = CHANNELS[model, ijkl]
    f = vector(populations)
    require(len(f) == (3 if model == "reduced" else len(c)) and min(f) > 0,
            "channel populations")
    i, j, k, l = ijkl
    a, b = f[i]*f[j], f[k]*f[l]
    require((a, b) == (rational(left), rational(right)), "pair products")
    change = [0] * len(c)
    for index, delta in zip((i, j, k, 3 if model == "reduced" else l), (-1, -1, 1, 1)):
        change[index] += delta
    require(any(change) and conserved(c, change) == (0, (0,) * len(c[0])) and
            dot(change, (dot(v, v) for v in c)) == 0, "elastic invariants")
    # Integral mean of 1/x between a and b bounds the log divided difference.
    lo, hi = rational(lower), rational(upper)
    require(lo * min(a, b) == hi * max(a, b) == -(a-b)**2, "log bracket")
    require((lo == hi == 0) if a == b else (lo < hi < 0), "detailed balance")
    return model, ijkl, f


def transport(row):
    tau, dt, r, nu = map(rational, row[:4])
    require(len(row) == 5 and type(row[4]) is int and tau > 0 and dt > 0, "BGK domain")
    require(tau * (1 - r) == 1 and 6 * nu == dt * (2*tau - 1), "viscosity")
    require(row[4] == sign(r*r - 1) == -sign(nu) == sign(HALF-tau), "growth")
    # Linear shear, spatial factor exp(h x), time exponent nu h^2.
    # Null moments of corrections enforce solvability, including dt^2/2.
    c, w = STENCILS["D2Q9"]
    base = [p*y/CS2 for (_, y), p in zip(c, w)]
    first = [-tau*dt*x*g for (x, _), g in zip(c, base)]
    second = [-tau*dt*(x*a + (nu + dt*x*x/2)*g)
              for (x, _), a, g in zip(c, first, base)]
    require(conserved(c, base) == (0, (0, 1)) and
            conserved(c, first) == conserved(c, second) == (0, (0, 0)), "shear CE")
    # g_i = c_ix c_iy times a checkerboard. Streaming leaves its phase intact.
    mode = [x*y for x, y in c]
    streamed = tuple((v-v/tau) * (-1 if (x+y) % 2 else 1)
                     for (x, y), v in zip(c, mode))
    require(any(mode) and conserved(c, mode) == (0, (0, 0)) and
            streamed == tuple(r*v for v in mode), "checkerboard eigenmode")
    return tau, dt


def gas(row):
    k, m, mu, cp, kap, pr, single, pr_single = map(rational, row)
    require(min(k, m, mu) > 0 and 2*m*cp == 5*k and 4*m*kap == 15*k*mu,
            "first Sonine coefficients")
    require(mu*cp == kap*pr == single == single*pr_single and
            3*pr == 2 and pr_single == 1 and kap-single == single/2, "Prandtl gap")
    return k, m, mu


def knudsen(row):
    path, length, kn, label = row
    path, length, kn = map(rational, (path, length, kn))
    require(path > 0 and length > 0 and path == kn*length, "Kn scaling")
    if 100*path <= length:
        expected = "continuum"
    elif 10*path <= length:
        expected = "slip"
    elif path <= 10*length:
        expected = "transition"
    else:
        expected = "free-molecular"
    require(label == expected, "regime endpoint")
    return kn, length


def stress(row):
    scale, gradient, tensor = row
    mu, g, pi = rational(scale), vector(gradient), vector(tensor)
    require(len(g) == len(pi) == 9 and mu > 0, "stress size")
    trace = g[0] + g[4] + g[8]
    for i, j in product(range(3), repeat=2):
        a, b = 3*i+j, 3*j+i
        require(pi[a] == pi[b] and 3*(pi[a] + mu*(g[a]+g[b])) ==
                (2*mu*trace if i == j else 0), "deviatoric projection")
    require(pi[0] + pi[4] + pi[8] == 0, "bulk viscosity")
    return mu, g


def rn(x):
    """Round a rational in the trace to binary32 by integer nearest-even."""
    if not x:
        return Q(0)
    x = Q(x)
    e = abs(x.numerator).bit_length() - x.denominator.bit_length()
    if abs(x) < Q(2)**e:
        e -= 1
    require(-126 <= e <= 126, "trace outside supported normal range")
    step = Q(2)**(e-23)
    units, remainder = divmod(abs(x), step)
    if 2*remainder > step or (2*remainder == step and units % 2):
        units += 1
    return sign(x) * units * step


def fold(values):
    total = Q(0)
    for v in values:
        total = rn(total + v)
    return total


def drift(row):
    require(set(row) == {"case", "f", "tau", "post32", "drift32"}, "trace keys")
    case, f, tau = row["case"], vector(row["f"]), rational(row["tau"])
    post = vector(row["post32"])
    c = sorted(STENCILS["D2Q9"][0])
    w = [prod(Q(1, 6) if a else Q(2, 3) for a in v) for v in c]
    require(min(f) > 0 and all(x == rn(x) for x in (*f, tau)), "exact inputs")

    rho, momentum = conserved(c, f)
    eq = maxwellian(c, w, rho, tuple(p/rho for p in momentum))
    exact = tuple(x + (y-x)/tau for x, y in zip(f, eq, strict=True))
    require(conserved(c, exact) == (rho, momentum) and min(exact) > 0, "exact collision")
    require((f == eq) == (exact == f) == (case == "fixed_point"), "fixed point")

    density = fold(f)
    u = tuple(rn(fold(a*b for a, b in zip(col, f))/density) for col in zip(*c))
    norm = rn(sum(rn(x*x) for x in u))
    for v, weight, x, actual in zip(c, w, f, post, strict=True):
        d = rn(dot(v, u))
        linear = rn(1 + rn(3*d))
        quadratic = rn(Q(9, 2)*rn(d*d))
        polynomial = rn(rn(linear + quadratic) - rn(Q(3, 2)*norm))
        target = rn(rn(rn(weight)*density) * polynomial)
        require(actual == rn(x + rn(rn(1/tau) * rn(target-x))), "binary32 collision")
    dm, dp = conserved(c, tuple(y-x for x, y in zip(f, post)))
    delta = (fold(post) - density, dm, *dp)
    require(delta == vector(row["drift32"]) and all(delta), "mass and momentum leaks")
    if case == "fixed_point":
        require(f[1]*f[7] == f[3]*f[5] and post[1]*post[7] != post[3]*post[5] and
                rn(post[1]*post[7])-rn(post[3]*post[5]) == -Q(1, 2**30),
                "opposite-axis detailed balance")
    return case, f, tau


def grids():
    """The domain of each claim is prescribed independently of the data files."""
    yield lattice, set(STENCILS)
    velocities = tuple(map(Q, ("-1", "-2/3", "-1/3", "0", "1/3", "2/3", "1")))
    yield equilibrium, {
        (name, rho, u)
        for name, (c, _) in STENCILS.items() if name != "D2Q5"
        for rho in (CS2, 1, Q(7, 4)) for u in product(velocities, repeat=len(c[0]))
    }
    allowed = set()
    for (model, indices), c in CHANNELS.items():
        n = 3 if model == "reduced" else len(c)
        domains = [(1, CS2, 2) if i in indices else (1,) for i in range(n)]
        allowed.update((model, indices, state) for state in product(*domains))
    require(len(CHANNELS) == 5 and len(allowed) == 351, "channel coverage")
    yield channel, allowed
    tau = {Q(i, 32) for i in range(1, 97)} | {HALF-Q(1, 1000), HALF+Q(1, 1000)}
    yield transport, set(product(tau, (Q(1, 5), 1, Q(3, 2))))
    yield gas, set(product((Q(1, 7), 1, Q(3, 2), 5), repeat=3))
    kn = {Q(1, 1000), Q(999, 1000), 1, 100}
    kn.update(t + Q(i, 1000) for t in (Q(1, 100), Q(1, 10), 10) for i in (-1, 0, 1))
    yield knudsen, set(product(kn, (Q(1, 13), 1, 20)))
    gradients = {tuple(int(i == j) for i in range(9)) for j in range(9)}
    for k in range(10):
        gradients.add(tuple(Q((j*k) % 17 - 8, 7) for j in range(1, 10)))
    yield stress, set(product((Q(1, 5), 1, Q(7, 3)), gradients))
    yield drift, {
        ("nonequilibrium", tuple(Q(x, 32) for x in (1, 4, 1, 4, 16, 4, 1, 4, 2)), Q(3, 4)),
        ("fixed_point", tuple(Q(x, 2**27) for x in (
            3338025, 13439508, 3381873, 13439508, 54109968,
            13616052, 3381873, 13616052, 3426297)), Q(5, 8))
    }


def boundaries():
    counts = 0
    for name, (c, w) in STENCILS.items():
        if name == "D2Q5":
            continue
        counts += coefficients(c, w)
        # Sixth-order Maxwell moments exceed the support of these stencils.
        require(moment(c, w, (0,)*6) == CS2 and gaussian((0,)*6) == Q(5, 9),
                "sixth-order obstruction")
        # Axial motion: rest shape 1 - 3s²/2. Both signs occur above sound speed.
        for speed, expected in ((Q(2, 3), 1), (Q(4, 5), 1), (Q(5, 6), -1)):
            u = (speed,) + (0,) * (len(c[0])-1)
            f = maxwellian(c, w, 1, u)
            require(speed**2 > CS2 and f[0] == w[0]*(1-3*speed**2/2)
                    and sign(min(f)) == expected, "axial positivity")
    # At u=(s,s,s), shape along -e_x is exactly 1-3s.
    c, w = STENCILS["D3Q19"]
    i = c.index((-1, 0, 0))
    for t in (Q(3, 10), CS2, Q(3, 8)):
        f = maxwellian(c, w, 1, (t,)*3)
        require(f[i] == w[i]*(1-3*t) and sign(min(f)) == sign(CS2-t),
                "rational zero crossing")
    return counts


def h_interval(f, reference):
    """Bound sum f log(f/reference) using log(x)=2 atanh((x-1)/(x+1))."""
    center = radius = Q(0)
    for value, ref in zip(f, reference, strict=True):
        if value == ref:
            continue
        z = (value-ref)/(value+ref)
        require(abs(z) < 1, "log domain")
        center += 2*value*sum(z**k/k for k in range(1, 24, 2))
        radius += 2*value*abs(z)**25/(25*(1-z*z))
    return center-radius, center+radius


def entropy_step(c, f, e, post, omega):
    require(0 < omega <= 1 and min(post) > 0 and conserved(c, post) == conserved(c, e) and
            all(z-y == (1-omega)*(x-y) for x, y, z in zip(f, e, post, strict=True)),
            "convex BGK step")
    # The collision invariants cancel sum (f-post) log(E/w). This lets us
    # evaluate H(f)-H(post) with E as the reference in both log series.
    before_lo, before_hi = h_interval(f, e)
    after_lo, after_hi = h_interval(post, e)
    lo, hi = before_lo-after_hi, before_hi-after_lo
    require((0 < lo <= hi) if f != e else (lo == hi == 0), "entropy drop")


def entropy():
    # For H=sum f log(f/w), log(E/w) must be a collision invariant.
    # E=w*t^cx satisfies this condition. At t=1 it is also polynomial BGK at rest.
    tested = 0
    for name in ("D1Q3", "D2Q9", "D3Q19"):
        c, w = STENCILS[name]
        for t in (HALF, Q(1), Q(3)):
            e = tuple(weight*t**v[0] for weight, v in zip(w, c))
            plus = c.index((1,) + (0,) * (len(c[0])-1))
            minus = c.index((-1,) + (0,) * (len(c[0])-1))
            require(e[plus]*e[minus]*w[0]**2 == e[0]**2*w[plus]*w[minus],
                    "entropy stationarity")
            for h in (Q(-1, 1000), Q(0), Q(1, 1000)):
                f = tuple(x + h*(-2 if not any(v) else int(not any(v[1:])))
                          for x, v in zip(e, c))
                require(min(f) > 0 and conserved(c, f) == conserved(c, e), "entropy fiber")
                for omega in (Q(1, 4), HALF, Q(1)):
                    post = tuple(x + omega*(y-x) for x, y in zip(f, e))
                    entropy_step(c, f, e, post, omega)
                    tested += 1
    # Explicit D1Q3 input for two direction faults and a nonconvex step.
    c, e = STENCILS["D1Q3"]
    f = (Q(1, 2), Q(1, 4), Q(1, 4))
    wrong_steps = ((f, Q(1)), (tuple(2*x-y for x, y in zip(f, e)), Q(1)),
                   (tuple((5*y-x)/4 for x, y in zip(f, e)), Q(5, 4)))
    for wrong, omega in wrong_steps:
        try:
            entropy_step(c, f, e, wrong, omega)
        except Invalid:
            continue
        raise Invalid("undetected BGK step fault")
    # Positive polynomial BGK can increase H. Transfer h from each moving
    # population to rest, then relax back at tau=1. H' along the return
    # path is log(16 f_- f_+ / f_0^2), increasing throughout the interval.
    c, w = STENCILS["D1Q3"]
    e = maxwellian(c, w, 1, (CS2,))
    h = Q(1, 1000)
    f = e[0]+2*h, e[1]-h, e[2]-h
    ratio = 16*f[1]*f[2]/f[0]**2
    require(min(f) > 0 and conserved(c, f) == conserved(c, e) and
            h*(ratio-1)/ratio > 0 and h_interval(e, w)[0] > h_interval(f, w)[1],
            "polynomial H increase")
    return tested


def records(payload):
    require(payload.endswith(b"\n"), "missing final newline")
    lines = payload.splitlines(keepends=True)
    for line in lines:
        row = json.loads(line)
        canonical = json.dumps(row, sort_keys=True, separators=(",", ":")) + "\n"
        require(line == canonical.encode("ascii"), "JSON encoding")
        yield row


def check_rows(check, rows, expected):
    missing = set(expected)
    for i, row in enumerate(rows, 1):
        try:
            key = check(row)
            require(key in missing, "duplicate or out-of-domain input")
            missing.remove(key)
        except (ValueError, ArithmeticError, IndexError, KeyError, TypeError) as err:
            raise Invalid(f"{check.__name__} row {i}: {err}") from err
    require(not missing, f"{check.__name__} missing {len(missing)} inputs")


def corruptions(value):
    """Change exactly one leaf at a time. Keep numeric fields well formed."""
    if isinstance(value, (list, dict)):
        for key in (value if isinstance(value, dict) else range(len(value))):
            for altered in corruptions(value[key]):
                copy = value.copy()
                copy[key] = altered
                yield copy
    elif type(value) is int:
        yield value + 1
    else:
        try:
            yield str(Q(value) + Q(1, 997))
        except ValueError:
            yield value + "_"


def mutations(check, rows):
    # Exercise a representative of each stencil, channel, trace and sign class.
    group = {
        lattice: lambda row: row[0],
        equilibrium: lambda row: (row[0], sign(min(vector(row[3])))),
        channel: lambda row: (row[0], *row[1], sign(Q(row[3]) - Q(row[4]))),
        drift: lambda row: row["case"],
        knudsen: lambda row: row[-1],
        transport: lambda row: row[-1],
    }.get(check, lambda row: 0)
    representatives = {group(row): row for row in rows}
    rejected = 0
    for row in representatives.values():
        key = check(row)
        for sample in ([], [row, row], *([bad] for bad in corruptions(row))):
            try:
                check_rows(check, sample, {key})
            except Invalid:
                rejected += 1
            else:
                raise Invalid(f"undetected {check.__name__} corruption {sample!r}")
    return rejected


def verify(directory):
    suites = {("channels" if fn is channel else fn.__name__) + ".jsonl": (fn, grid)
              for fn, grid in grids()}
    require({p.name for p in directory.iterdir()} == set(suites) | {"SHA256SUMS"},
            "unexpected data inventory")
    payloads = {name: (directory/name).read_bytes() for name in sorted(suites)}
    manifest = "".join(f"{hashlib.sha256(b).hexdigest()}  {name}\n"
                       for name, b in payloads.items())
    require((directory/"SHA256SUMS").read_bytes() == manifest.encode("ascii"), "SHA256SUMS")
    total = killed = 0
    for name, (check, grid) in suites.items():
        rows = list(records(payloads[name]))
        check_rows(check, rows, grid)
        killed += mutations(check, rows)
        total += len(rows)
        if check is equilibrium:
            signs = Counter(sign(min(vector(r[3]))) for r in rows)
            require(signs == {-1: 1044, 0: 24, 1: 129}, "positivity census")
        if check is channel:
            require(sum(r[3] == r[4] for r in rows) == 63, "balance census")
    steps = entropy()
    print(f"exact PASS rows={total} files={len(suites)} coefficients={boundaries()} "
          f"entropic_steps={steps} data_mutations={killed} entropy_mutations=3")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", nargs="?", type=Path, default=ROOT/"data")
    verify(parser.parse_args().directory)
