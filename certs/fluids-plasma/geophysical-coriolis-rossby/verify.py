"""Independent exact verifier. No generator, native library or local imports."""

import argparse
import hashlib
import json
import subprocess
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path

ROOT = Path(__file__).resolve().parent
FILES = ("data/balance.jsonl", "data/grids.jsonl", "data/waves.jsonl")
FIELDS = ("psi", "zeta", "pp", "px", "xp", "ja")


class Invalid(ValueError):
    """A certificate failed a domain, integrity or algebraic check."""


def require(condition, reason):
    if not condition:
        raise Invalid(reason)


def integer(x):
    require(type(x) is int, "expected an integer")
    return x


def rational(x):
    require(type(x) is str, "expected a rational string")
    try:
        value = Q(x)
    except (ValueError, ZeroDivisionError) as error:
        raise Invalid("invalid fraction") from error
    require(str(value) == x, "noncanonical rational")
    return value


def checksums(raw):
    return "".join(f"{hashlib.sha256(raw[name]).hexdigest()}  {name}\n"
                   for name in FILES).encode()


def decode(raw, manifest):
    require(set(raw) == set(FILES), "unexpected data inventory")
    require(checksums(raw) == manifest, "manifest mismatch")
    tables = []
    for name in FILES:
        data = raw[name]
        try:
            rows = [json.loads(line) for line in data.splitlines()]
        except (ValueError, UnicodeError) as error:
            raise Invalid(f"malformed {name}") from error
        require(all(type(row) is dict for row in rows), "non-object record")
        encoded = "".join(json.dumps(row, separators=(",", ":"), sort_keys=True) + "\n"
                          for row in rows)
        require(rows and encoded.encode() == data, f"empty or noncanonical {name}")
        tables.append(rows)
    return tables


def read_data():
    require(sorted(p.name for p in (ROOT / "data").iterdir()) ==
            [Path(name).name for name in FILES], "unexpected data inventory")
    raw = {name: (ROOT / name).read_bytes() for name in FILES}
    manifest = (ROOT / "SHA256SUMS").read_bytes()
    tables = decode(raw, manifest)
    # Include rehashed corruption to exercise the decoder beyond the digest.
    trials = [(raw, manifest[:-1]), ({}, manifest)]
    for name in FILES:
        data = raw[name]
        trials.append(({**raw, name: data[:-1]}, manifest))
        for payload in (data[:-1], b'', b'{\n', b'null\n', b'{"a":0,"a":1}\n'):
            changed = {**raw, name: payload}
            trials.append((changed, checksums(changed)))
    for changed, digest in trials:
        try:
            decode(changed, digest)
        except Invalid:
            continue
        raise Invalid("accepted malformed corpus")
    print(f"Corpus mutations rejected={len(trials)}")
    return tables


def product(a, b):
    return [x*y for x, y in zip(a, b, strict=True)]


def difference(a, b):
    return [x-y for x, y in zip(a, b, strict=True)]


def dot(a, b):
    return sum(product(a, b))


class Torus:
    """Finite differences on whole fields, with independent modular shifts."""

    def __init__(self, row, dx=Q(1), dy=Q(1)):
        self.h, self.w = integer(row["h"]), integer(row["w"])
        require(3 <= self.h <= 64 and 3 <= self.w <= 64, "bad dimensions")
        self.dx, self.dy = dx, dy
        self.n = self.h * self.w

    def field(self, a, parse):
        require(type(a) is list and len(a) == self.n, "bad field size")
        return [parse(v) for v in a]

    def shift(self, a, x, y):
        return [a[(j+y) % self.h * self.w + (i+x) % self.w]
                for j in range(self.h) for i in range(self.w)]

    def derivative(self, a, x, y, h):
        delta = difference(self.shift(a, x, y), self.shift(a, -x, -y))
        return [v / (2*h) for v in delta]

    def x(self, a):
        return self.derivative(a, 1, 0, self.dx)

    def y(self, a):
        return self.derivative(a, 0, 1, self.dy)

    def lap(self, a):
        # Divergence of forward edge gradients.
        out = [Q(0)] * self.n
        for x, y, h in ((1, 0, self.dx), (0, 1, self.dy)):
            edge = difference(self.shift(a, x, y), a)
            second = difference(edge, self.shift(edge, -x, -y))
            out = [s + v / h**2 for s, v in zip(out, second, strict=True)]
        return out

    def jacobians(self, a, b):
        ax, ay, bx, by = self.x(a), self.y(a), self.x(b), self.y(b)
        pp = difference(product(ax, by), product(ay, bx))
        px = difference(self.x(product(a, by)), self.y(product(a, bx)))
        xp = difference(self.y(product(b, ax)), self.x(product(b, ay)))
        avg = [(p+q+r)/3 for p, q, r in zip(pp, px, xp, strict=True)]
        return pp, px, xp, avg


def check_grid(row):
    require(row.keys() == {"h", "w", *FIELDS}, "grid schema")
    t = Torus(row)
    a = list(map(Q, t.field(row["psi"], integer)))
    require(max(map(abs, a)) <= 100, "streamfunction range")
    b = t.lap(a)
    require(b == t.field(row["zeta"], integer), "five-point Laplacian")
    forms = t.jacobians(a, b)
    for name, field, scale in zip(FIELDS[2:], forms, (4, 4, 4, 12), strict=True):
        require([v*scale for v in field] == t.field(row[name], integer), name)
        require(sum(field) == 0, f"total vorticity {name}")
    reverse = t.jacobians(b, a)[3]
    require(forms[3] == [-v for v in reverse], "antisymmetry")
    energy = [dot(a, j) for j in forms]
    enstrophy = [dot(b, j) for j in forms]
    e, z = energy[0], enstrophy[0]
    require(energy == [e, -e, 0, 0], "energy cancellations")
    require(enstrophy == [z, 0, -z, 0], "enstrophy cancellations")
    return e, z


def blowup(row):
    """A fixed spatial mode reduces the centered semi-discrete ODE to A'=A²/4."""
    a, b = row["psi"], row["zeta"]
    require((row["h"], row["w"]) == (3, 5) and sum(a) == 0, "mode geometry")
    require(row["pp"] == [-v for v in b] and not any(row["ja"]), "mode equations")
    require(-dot(a, b) == 2*754 and dot(b, b) == 2*3364, "mode invariants")
    t = Torus(row)
    for time in (Q(1, 3), Q(2), Q(37, 10), Q(39999, 10000)):
        amplitude = 4 / (4-time)
        rate = 4 / (4-time)**2
        psi = [amplitude*v for v in a]
        zeta = t.lap(psi)
        pp, _, _, ja = t.jacobians(psi, zeta)
        require(pp == [-rate*v for v in b] and not any(ja), "mode trajectory")
        require(-dot(psi, zeta) == 1508*amplitude**2, "energy trajectory")
        require(dot(zeta, zeta) == 6728*amplitude**2, "enstrophy trajectory")


def check_wave(row):
    keys = ("x", "y", "b", "g", "l")
    require(row.keys() == {*keys, "omega", "phase", "group", "sign"}, "wave schema")
    x, y, b, g, scale = (integer(row[k]) for k in keys)
    require(0 < abs(x) <= 100 and abs(y) <= 100 and 0 < b <= 100
            and 0 <= g <= 10000 and 0 < scale <= 100, "wave domain")
    k, m, beta, gamma = Q(x, scale), Q(y, scale), Q(b, scale), Q(g, scale**2)
    omega, phase, group = (rational(row[k]) for k in ("omega", "phase", "group"))
    d = k*k + m*m + gamma
    require(d > 0 and d*omega + beta*k == 0, "dispersion")
    require(phase*k == omega and phase < 0, "westward phase")
    # Implicit differentiation of d*omega + beta*k = 0.
    require(d*group + 2*k*omega + beta == 0, "group derivative")
    threshold = k*k - (m*m + gamma)
    require(group*d*d == beta*threshold, "group numerator")
    regime = (threshold > 0) - (threshold < 0)
    require(integer(row["sign"]) == regime == (group > 0) - (group < 0), "regime")
    # Re-inflate the checked fractions for the native integer comparison.
    wd = d * scale**2
    expected = (omega*wd, wd, group*wd**2, wd**2)
    require(all(v.denominator == 1 for v in expected), "wave scaling")
    return [x, y, b, g, scale, *map(int, expected), regime]


def check_balance(row):
    scalars = ("dx", "dy", "dz", "f", "rho0", "gravity")
    fields = ("p", "density", "u", "v", "u2", "v2")
    require(row.keys() == {"h", "w", *scalars, *fields}, "balance schema")
    dx, dy, dz, f, r, g = (rational(row[k]) for k in scalars)
    require(f != 0 and min(dx, dy, dz, r, g) > 0, "balance domain")
    t = Torus(row, dx, dy)
    p, rho, u, v, u2, v2 = (t.field(row[k], rational) for k in fields)
    require(min(rho) > 0, "density")
    px, py, rx, ry = t.x(p), t.y(p), t.x(rho), t.y(rho)
    for a, b, depth in ((u, v, 0), (u2, v2, dz)):
        div_x, div_y = t.x(a), t.y(b)
        for i in range(t.n):
            fx, fy = -f*b[i], f*a[i]
            require(r*fx + px[i] + depth*g*rx[i] == 0, "zonal balance")
            require(r*fy + py[i] + depth*g*ry[i] == 0, "meridional balance")
            require(a[i]*fx + b[i]*fy == 0, "Coriolis work")
            require(div_x[i] + div_y[i] == 0, "constant-f divergence")
    for i in range(t.n):
        require(r*f*(u2[i]-u[i]) == -dz*g*ry[i], "zonal thermal wind")
        require(r*f*(v2[i]-v[i]) == dz*g*rx[i], "meridional thermal wind")

    # Linear f cannot wrap in y. Only evaluate interior rows of the strip.
    beta = abs(f)/(2*t.h*dy)
    fs = [f + beta*dy*(i//t.w) for i in range(t.n)]
    u = [-d/(r*c) for d, c in zip(py, fs, strict=True)]
    v = [d/(r*c) for d, c in zip(px, fs, strict=True)]
    fx, fy = t.x(product(fs, u)), t.y(product(fs, v))
    ux, vy = t.x(u), t.y(v)
    mismatch = 0
    for i in range(t.w, t.n - t.w):
        mean = (v[i+t.w] + v[i-t.w])/2
        div = ux[i] + vy[i]
        require(fx[i] + fy[i] == fs[i]*div + beta*mean == 0, "strip divergence")
        mismatch += fs[i]*div + beta*v[i] != 0
    return t.n - 2*t.w, mismatch


def derivative(fn, x, step):
    """Exact on polynomials of degree at most four in the differentiated variable."""
    return (8*(fn(x+step) - fn(x-step)) - (fn(x+2*step) - fn(x-2*step)))/(12*step)


def sverdrup(x, y, f0, beta):
    # With p/rho0=f(y)*A, v and f*v are polynomials in y. The u derivative
    # is taken only along x. All four derivatives are exact at the sample.
    def f(s):
        return f0 + beta*s

    def pressure(a, b):
        return f(b) * (a*a*b*b + 2*a*b*b - a*b + 3*a*a - b*b + a)

    def u(a):
        return -derivative(lambda b: pressure(a, b), y, Q(1, 7))/f(y)

    def v(b):
        return derivative(lambda a: pressure(a, b), x, Q(1, 5))/f(b)

    ux = derivative(u, x, Q(1, 2))
    vy = derivative(v, y, Q(1, 3))
    flux = f(y)*ux + derivative(lambda b: f(b)*v(b), y, Q(1, 3))
    require(flux == f(y)*(ux+vy) + beta*v(y) == 0, "pointwise beta plane")
    # A depth-independent layer of thickness H with w(0)=0.
    height = Q(37, 3)
    transport, w_bottom = height*v(y), -height*(ux+vy)
    require(beta*transport == f(y)*w_bottom, "integrated stretching")
    return transport != 0


def mutations(balances, grids, waves):
    """Change each field after decoding so checksum checks cannot mask bad math."""
    def perturb(x):
        return x+1 if type(x) is int else str(Q(x)+1)

    trials = []
    for check, row in ((check_balance, balances[0]), (check_grid, grids[0]),
                       (check_wave, waves[3])):
        for key, value in row.items():
            bad = [perturb(value[0]), *value[1:]] if type(value) is list else perturb(value)
            trials.append((check, dict(row, **{key: bad})))
        trials.append((check, dict(row, extra=0)))
        trials.append((check, dict(list(row.items())[1:])))
    for key, value in (("x", 0), ("b", 0), ("g", -1), ("l", 0), ("x", False),
                       ("phase", "-1/1"), ("sign", True), ("omega", "1/0")):
        trials.append((check_wave, dict(waves[0], **{key: value})))
    for key in ("rho0", "dx", "dy", "dz", "f", "gravity"):
        trials.append((check_balance, dict(balances[0], **{key: "0"})))
    trials.extend([
        (check_grid, dict(grids[0], psi=[101]*16)),
        (check_grid, dict(grids[0], ja=grids[0]["ja"][:-1])),
        (check_grid, dict(grids[0], pp=grids[0]["px"], px=grids[0]["pp"])),
        (blowup, grids[0]),
    ])
    for index, (check, row) in enumerate(trials):
        try:
            check(row)
        except Invalid:
            continue
        raise Invalid(f"{check.__name__} accepted mutation {index}")
    return len(trials)


def wire(grids, waves):
    yield len(grids)
    yield len(waves)
    for row in grids:
        yield row["h"]
        yield row["w"]
        for name in FIELDS:
            yield from row[name]
    for wave in waves:
        yield from wave


def cross_check(executable, grids, waves):
    def invoke(values, reject=False):
        stream = (" ".join(map(str, values)) + "\n").encode()
        result = subprocess.run([executable, "--cross"], input=stream, capture_output=True,
                                check=False, timeout=30)
        if reject:
            require(result.returncode == 1 and result.stderr.count(b"\n") == 1 and
                    result.stderr.startswith(b"native verification failed ("),
                    f"expected controlled rejection, received {result!r}")
        else:
            require(result.returncode == 0 and not result.stderr and
                    result.stdout.endswith(b"differing_bits=0\n"), f"native error {result!r}")
            print(result.stdout.decode().strip())

    invoke(wire(grids, waves))
    sample = list(wire(grids[:1], waves[:1]))
    # Corrupt one cell per field and one value per dispersion output.
    n = grids[0]["w"] * grids[0]["h"]
    tests = [sample[:-1], sample + [0], ["1\x00"], ["1e50"], [10**100]]
    for i in [4+j*n for j in range(6)] + list(range(-5, 0)):
        wrong = sample.copy()
        wrong[i] ^= 1
        tests.append(wrong)
    for i, x in ((0, 0), (1, 65537), (2, 65), (3, 2), (4, -101), (-10, 0),
                 (-9, 101), (-8, 0), (-7, -1), (-6, 0)):
        wrong = sample.copy()
        wrong[i] = x
        tests.append(wrong)
    for test in tests:
        invoke(test, reject=True)
    print(f"Native stream mutations rejected={len(tests)}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--native", type=Path, help="also verify the native --cross interface")
    args = parser.parse_args()
    balances, grids, waves = read_data()
    require((len(balances), len(grids), len(waves)) == (12, 36, 1011), "corpus counts")
    strip = [check_balance(r) for r in balances]
    interior = sum(n for n, _ in strip)
    counterexamples = sum(n for _, n in strip)
    require(interior == counterexamples == 364, "missing center-value obstruction")
    points = [sverdrup(Q(i, 2), Q(j, 3), f0, Q(2, 7))
              for f0 in (Q(3), Q(-3)) for i in range(-4, 5) for j in range(-4, 5)]
    require(any(points), "no stretching")
    cells = sum(r["h"]*r["w"] for r in balances)
    print(f"Balance layers=2 cells_per_layer={cells} strip_interiors={interior} "
          f"center_failures={counterexamples} pointwise={len(points)} "
          f"nonzero_transports={sum(points)} residual=0")

    moments = [check_grid(r) for r in grids]
    require(moments[0] == (Q(1, 4), Q(-1, 2)), "sparse obstruction")
    blowup(grids[1])
    cells = sum(r["h"]*r["w"] for r in grids)
    failures = sum(e != 0 and z != 0 for e, z in moments)
    growth = sum(z < 0 for _, z in moments)
    print(f"Arakawa grids={len(grids)} cells={cells} residual=0 "
          f"naive_both_nonzero={failures} naive_growth={growth} pole=4")

    modes = [check_wave(row) for row in waves]
    counts = Counter(r[-1] for r in modes)
    for barotropic in (True, False):
        for east in (True, False):
            require({r[-1] for r in modes if (r[3] == 0) == barotropic and
                     (r[0] > 0) == east} == {-1, 0, 1}, "missing regime")
    print(f"Rossby westward_phase={len(modes)} group_west={counts[-1]} "
          f"group_stationary={counts[0]} group_east={counts[1]}")
    print(f"Record mutations rejected={mutations(balances, grids, waves)}")
    if args.native:
        cross_check(args.native.resolve(), grids, modes)


if __name__ == "__main__":
    main()
