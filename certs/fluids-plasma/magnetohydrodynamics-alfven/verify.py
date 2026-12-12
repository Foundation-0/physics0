"""Verify the published records or cross-check a native dump. No generator imports."""

import argparse
import hashlib
import json
import subprocess
from collections import Counter
from fractions import Fraction as Q
from math import lcm, prod
from pathlib import Path

ROOT = Path(__file__).resolve().parent
AXES = range(3)


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def sequence(x, n):
    require(type(x) is list and len(x) == n, f"expected {n} entries")
    return x


def rational(x):
    require(type(x) is str, "expected rational string")
    value = Q(x)
    require(str(value) == x, "noncanonical fraction")
    return value


def vector(x):
    return tuple(map(rational, sequence(x, 3)))


def dot(a, b):
    return a[0]*b[0] + a[1]*b[1] + a[2]*b[2]


def square(v):
    return dot(v, v)


def cross(a, b):
    x, y, z = a
    r, s, t = b
    return (y*t - z*s, z*r - x*t, x*s - y*r)


def elsasser(row):
    m, energy, hc = map(rational, (row["m"], row["energy"], row["hc"]))
    v, b, plus, minus = map(vector, (row["v"], row["b"], row["plus"], row["minus"]))
    require(m > 0, "invalid density root")
    for i in AXES:
        require(plus[i] + minus[i] == 2*m*v[i], "velocity reconstruction")
        require(plus[i] - minus[i] == 2*b[i], "field reconstruction")
    require(2*energy == m*m*square(v) + square(b) and hc == dot(v, b), "physical invariants")
    require(square(plus) + square(minus) == 4*energy, "energy sum")
    require(square(plus) - square(minus) == 4*m*hc, "helicity difference")
    require(square(v)*square(b) - hc*hc == square(cross(v, b)), "Cauchy–Schwarz")
    require(2*(energy - abs(m*hc)) == min(square(plus), square(minus)), "sharp bound")
    require((energy == abs(m*hc)) == (not any(plus) or not any(minus)), "equality iff")
    if not any(plus):
        return "plus_zero" if any(minus) else "both"
    return "strict" if any(minus) else "minus_zero"


def walen(row):
    m, p, sign = map(rational, (row["m"], row["p"], row["sign"]))
    b1, b2, v1, v2 = (vector(row[key]) for key in ("b1", "b2", "v1", "v2"))
    require(m > 0 and p > 0 and sign in (-1, 1), "invalid jump state")
    require(b1[0] == b2[0] != 0 and square(b1) == square(b2) and b1 != b2, "rotation")
    require(m*v1[0] == sign*b1[0] and v1[0] == v2[0], "normal Alfvén condition")
    for i in AXES:
        require(m*(v2[i] - v1[i]) == sign*(b2[i] - b1[i]), "Walén jump")

    def normal_flux(v, b):
        mass = m**2 * v[0]
        total_pressure = p + square(b)/2
        stress = [mass*v[i] - b[0]*b[i] for i in AXES]
        stress[0] += total_pressure
        induction = [v[0]*b[i] - b[0]*v[i] for i in AXES]
        # gamma = 5/3. Include internal energy in the conservative energy flux.
        total = (m*m*square(v) + square(b) + 3*p)/2
        energy = (total + total_pressure)*v[0] - b[0]*dot(v, b)
        return mass, stress, induction, energy

    require(normal_flux(v1, b1) == normal_flux(v2, b2), "Rankine–Hugoniot flux")
    return f"sign{sign}"


def waves(row):
    a, b, c, s, delta, alfven, value = (
        rational(row[k]) for k in ("a2", "b2", "c", "s", "delta", "alfven", "value")
    )
    require(a > 0 and b > 0 and c*c + s*s == 1, "speed or angle domain")
    trace, det = a+b, a*b*c*c

    def polynomial(t):
        return (t-trace)*t + det

    require(delta == trace*trace - 4*det == (a-b)**2 + 4*a*b*s*s >= 0, "discriminant")
    require((delta == 0) == (a == b and s == 0), "double root")
    require(alfven == b*c*c and 0 <= alfven <= trace, "Alfvén speed")
    require(value == polynomial(alfven) == -b*b*c*c*s*s <= 0, "Alfvén sign")
    require(polynomial(0) == polynomial(trace) == det >= 0, "root brackets")
    if c and s:
        require(value < 0 < det and row["roots"] is None, "strict interlacing")
        return "oblique"
    slow, fast = map(rational, sequence(row["roots"], 2))
    require(slow + fast == trace and slow*fast == det, "root factorization")
    require(polynomial(slow) == polynomial(fast) == 0 and 0 <= slow <= alfven <= fast <= trace,
            "axis root order")
    if s == 0:
        require((slow, fast) == (min(a, b), max(a, b)), "parallel")
        return "double" if delta == 0 else "parallel"
    require(slow == alfven == 0 and fast == trace, "perpendicular")
    return "perpendicular"


def forces(row):
    # One common denominator turns the entire stencil into integers.
    v, b, j, force, e, flux = (vector(row[k]) for k in ("v", "b", "j", "force", "e", "flux"))
    left, right = ([vector(r) for r in sequence(row[k], 3)] for k in ("left", "right"))
    d = lcm(*(x.denominator for u in (v, b, j, force, e, flux, *left, *right) for x in u))

    def clear(u):
        return tuple(x.numerator * (d // x.denominator) for x in u)

    v, b, j, force, e, flux = map(clear, (v, b, j, force, e, flux))
    dx, dy, dz = [[y-x for x, y in zip(clear(l), clear(r))] for l, r in zip(left, right)]
    require(tuple(2*t for t in j) == (dy[2]-dz[1], dz[0]-dx[2], dx[1]-dy[0]), "current")
    require(tuple(d*t for t in force) == cross(j, b) and dot(force, b) == 0, "Lorentz force")
    require(tuple(-d*t for t in e) == cross(v, b), "ideal electric field")
    require(tuple(d*t for t in flux) == cross(e, b), "Poynting flux")
    require(dot(e, j) == dot(v, force) and dot(b, flux) == 0, "energy transfer")
    for i in AXES:
        require(d*d*flux[i] == square(b)*v[i] - dot(v, b)*b[i], "flux expansion")
    return "stencil"


def centered_div(field, x, y, h):
    return (field(x+h, y)[0] - field(x-h, y)[0]
            + field(x, y+h)[1] - field(x, y-h)[1]) / (2*h)


def monopole(row):
    x, y, h, div = (rational(row[k]) for k in ("x", "y", "h", "div"))
    b, extra = vector(row["b"]), vector(row["parallel"])
    require(h > 0, "grid spacing")

    def sampled(u, v):
        return u**3, -3*u*u*v, Q(1)

    require(b == sampled(x, y), "sampled magnetic field")
    require(centered_div(sampled, x, y, h) == div == h*h > 0, "sampling residual")
    require(extra == tuple(div*z for z in b) and dot(b, extra) > 0, "parallel force")
    require(not any(cross(extra, b)), "force direction")
    if x or y:
        return "sample"

    # A stationary unit guide field, E_z = -x³y, and one centered curl update.
    # Compare a common stencil with a wider x stencil for the By update only.
    def emf(u, v):
        return -u**3 * v

    def update(u, v, width):
        return ((emf(u, v-h) - emf(u, v+h))/(2*h),
                (emf(u+width, v) - emf(u-width, v))/(2*width), Q(1))

    require(centered_div(lambda u, v: update(u, v, h), x, y, h) == 0, "commuting control")

    def mixed(u, v):
        return update(u, v, 2*h)

    require(centered_div(mixed, x, y, h) == -3*h*h, "mismatched stencil")
    for field, residual in ((sampled, div), (mixed, -3*h*h)):
        # Directly difference the Maxwell stress here. No discrete product rule assumed.
        def stress(u, v):
            a = field(u, v)
            return [a[i]*a[k] - (square(a)/2 if i == k else 0) for i in (0, 1)]

        for k in AXES:
            require(centered_div(stress, x, y, h) == residual*b[k], "stress obstruction")
    return "origin"


class Grid:
    """Periodic pointwise differences. Arrays of vectors use x-fastest order."""

    def __init__(self, shape):
        require(all(type(n) is int and 1 <= n <= 128 for n in sequence(shape, 3)),
                "invalid grid extent")
        nx, ny, nz = shape
        require(nx >= 2 and ny >= 2, "missing x or y dimension")
        self.n = nx*ny*nz
        require(self.n <= 4096, "grid exceeds replay limit")
        self.cells = range(self.n)
        self.up, self.down = [], []
        for z in range(nz):
            for y in range(ny):
                for x in range(nx):
                    for step, table in ((1, self.up), (-1, self.down)):
                        table.append((((x+step) % nx) + nx*(y + ny*z),
                                      x + nx*((y+step) % ny + ny*z),
                                      x + nx*(y + ny*((z+step) % nz))))

    def read(self, values, number):
        arrays = [sequence(field, self.n) for field in sequence(values, 3)]
        return [tuple(map(number, v)) for v in zip(*arrays)]

    def divergence(self, b):
        return [sum(b[q][axis] - b[p][axis] for axis, q in enumerate(neighbors))
                for p, neighbors in enumerate(self.up)]

    def curl(self, a, forward=True):
        result = []
        for p, (x, y, z) in enumerate(self.up if forward else self.down):
            u, v, w = a[p]
            value = (a[y][2] - w - a[z][1] + v,
                     a[z][0] - u - a[x][2] + w,
                     a[x][1] - v - a[y][0] + u)
            result.append(value if forward else tuple(-t for t in value))
        return result

    def step(self, before, emf, after, dt):
        curl = self.curl(emf)
        require(not any(self.divergence(curl)), "div curl")
        for p in self.cells:
            for i in AXES:
                require(before[p][i] - after[p][i] == dt*curl[p][i], "induction update")
        residual = self.divergence(after)
        require(residual == self.divergence(before), "divergence changed")

        # M is twice the magnetic midpoint. The one-cell shift is essential
        # for the forward/backward discrete product rule.
        mid = [tuple(x + y for x, y in zip(u, v)) for u, v in zip(before, after)]
        current = self.curl(mid, forward=False)
        flux = [tuple(cross(emf[p], mid[q])[axis] for axis, q in enumerate(neighbors))
                for p, neighbors in enumerate(self.down)]
        net = self.divergence(flux)
        for p in self.cells:
            change = square(after[p]) - square(before[p])
            work = dot(emf[p], current[p])
            require(change + dt*(net[p] + work) == 0, "discrete Poynting balance")
        return residual


def ct(row):
    grid = Grid(row["shape"])
    dt = rational(row["dt"])
    require(dt > 0, "time step")
    faces = [grid.read(b, rational) for b in sequence(row["faces"], 5)]
    emfs = [grid.read(e, rational) for e in sequence(row["emfs"], 4)]
    integral = all(z.denominator == 1 for a in faces + emfs for u in a for z in u)
    require(integral == (dt == 1), "transport number domain")
    require(not any(grid.divergence(faces[0])), "initial monopole")
    for before, e, after in zip(faces, emfs, faces[1:]):
        require(before != after, "inactive update")
        require(not any(grid.step(before, e, after, dt)), "magnetic monopole")
    dim = 2 if row["shape"][2] == 1 else 3
    return f"{dim}D-{'int' if integral else 'rational'}"


def nonzero_control():
    """A curl step cannot clean an existing monopole pair."""
    for shape in ([3, 3, 1], [3, 3, 3]):
        g = Grid(shape)
        old = [(int(p == 0), 0, 0) for p in g.cells]
        e = [(0, 0, int(p == 0)) for p in g.cells]
        new = old.copy()
        new[0], new[2], new[6] = (2, -1, 0), (0, 1, 0), (-1, 0, 0)
        div = g.step(old, e, new, 1)
        require(div[:3] == [-1, 0, 1] and not any(div[3:]), "nonzero control")


# Pin coverage by branch, so that a valid but incomplete corpus also fails.
FAMILIES = {
    "ct": (ct, "shape dt faces emfs", {"2D-int": 2, "2D-rational": 2,
                                        "3D-int": 2, "3D-rational": 2}),
    "elsasser": (elsasser, "m v b plus minus energy hc",
                 {"strict": 100, "plus_zero": 32, "minus_zero": 32, "both": 4}),
    "forces": (forces, "v b left right j force e flux", {"stencil": 48}),
    "monopole": (monopole, "x y h b div parallel", {"sample": 24, "origin": 3}),
    "walen": (walen, "m p sign b1 b2 v1 v2", {"sign-1": 18, "sign1": 18}),
    "waves": (waves, "a2 b2 c s delta alfven value roots",
              {"oblique": 200, "parallel": 40, "perpendicular": 50, "double": 10}),
}


def corrupted(name, row):
    """Perturb independent constraints after parsing, bypassing file hashes."""
    def add_one(x):
        if type(x) is list:
            return [add_one(x[0]), *x[1:]]
        return str(rational(x) + 1)

    if name == "ct":
        for key in ("faces", "emfs"):
            for step, frame in enumerate(row[key]):
                for axis in AXES:
                    changed = row[key].copy()
                    changed[step] = frame.copy()
                    changed[step][axis] = add_one(frame[axis])
                    yield {**row, key: changed}
        # This uniform bias preserves divergence but violates induction.
        last = row["faces"][-1]
        biased = [[add_one(x) for x in last[0]], *last[1:]]
        yield {**row, "faces": [*row["faces"][:-1], biased]}
        yield {**row, "dt": "-1"}
        yield {**row, "shape": [True, 4, 1]}
        return
    if name == "walen":
        yield {**row, "p": "0"}
        yield {**row, "sign": str(-rational(row["sign"]))}
        yield {**row, "b2": row["b1"], "v2": row["v1"]}
        for key in ("v2", "b2"):
            yield {**row, key: [row[key][0], *add_one(row[key][1:])]}
        return
    if name == "waves":
        yield {**row, "a2": "0"}
        yield {**row, "b2": "-1"}
        yield {**row, "c": "2"}
        yield {**row, "roots": None if row["roots"] else ["0", "0"]}
    if name == "elsasser":
        yield {**row, "m": "-1"}
        yield {**row, "m": "2/2"}
    if name == "forces":
        stencil = row["right"].copy()
        stencil[1] = add_one(stencil[1])
        yield {**row, "right": stencil}
    fields = {"elsasser": "plus minus energy hc", "waves": "delta alfven value",
              "forces": "j force e flux", "monopole": "div parallel b"}
    for key in fields[name].split():
        yield {**row, key: add_one(row[key])}


def records():
    expected = {ROOT / "data" / f"{name}.jsonl" for name in FAMILIES}
    require(set((ROOT / "data").iterdir()) == expected, "unexpected data inventory")
    hashes = []
    count = rejected = cell_steps = 0
    for name, (check, fields, coverage) in FAMILIES.items():
        path = f"data/{name}.jsonl"
        raw = (ROOT / path).read_bytes()
        hashes.append(f"{hashlib.sha256(raw).hexdigest()}  {path}\n")
        branches = Counter()
        require(raw.endswith(b"\n"), "missing final newline")
        for index, line in enumerate(raw.decode("ascii").split("\n")[:-1], 1):
            try:
                row = json.loads(line)
                require(type(row) is dict and set(row) == set(fields.split()), "schema")
                require(line == json.dumps(row, sort_keys=True, separators=(",", ":")), "encoding")
                branches[check(row)] += 1
                count += 1
                if name == "ct":
                    cell_steps += prod(row["shape"]) * len(row["emfs"])
                for fault in corrupted(name, row):
                    try:
                        check(fault)
                    except ValueError:
                        rejected += 1
                    else:
                        raise ValueError("undetected record corruption")
            except ValueError as error:
                raise ValueError(f"{path} line {index} {error}") from error
        require(branches == coverage, f"{name} coverage")
    require((ROOT / "SHA256SUMS").read_bytes() == "".join(hashes).encode("ascii"), "manifest")
    print(f"PASS records={count} CT_cell_steps={cell_steps} rejected={rejected} SHA256SUMS")


def integer(x):
    require(type(x) is int and -(2**63) <= x < 2**63, "invalid native integer")
    return x


def native_algebra(row):
    require(row["kind"] == "algebra", "expected native batch")
    m, a, b, c, s, d = (integer(row[k]) for k in ("m", "a2", "b2", "c", "s", "d"))
    v, field = (tuple(map(integer, sequence(row[k], 3))) for k in ("v", "b"))
    require(m > 0 and a > 0 and b > 0 and d > 0 and c*c + s*s == d*d, "native domain")
    energy2 = m*m*square(v) + square(field)
    h = dot(v, field)
    delta = (a+b)**2 - 4*a*b*Q(c, d)**2
    require(integer(row["delta"]) == delta*d*d >= 0, "native discriminant")
    require(integer(row["energy2"]) == energy2 and integer(row["hc"]) == h, "native invariants")
    for sign, key in ((1, "plus"), (-1, "minus")):
        z = tuple(m*v[i] + sign*field[i] for i in AXES)
        require(integer(row[key]) == square(z) == energy2 + sign*2*m*h, "native norm")


def native_dump(executable):
    output = subprocess.check_output([executable.resolve(), "--dump"], text=True, encoding="ascii")
    rows = [json.loads(line) for line in output.splitlines()]
    sequence(rows, 25)
    for row in rows[:19]:
        native_algebra(row)
    cell_steps = 0
    for shape, frames in (([11, 4, 1], rows[19:22]), ([11, 4, 3], rows[22:25])):
        grid = Grid(shape)
        last = None
        for t, row in enumerate(frames, 1):
            sizes = list(map(integer, sequence(row["shape"], 3)))
            require(row["kind"] == "ct" and sizes == shape and integer(row["step"]) == t,
                    "native trace order")
            before, e, after = (grid.read(row[k], integer) for k in ("before", "emf", "after"))
            require(last is None or last == before, "broken native trajectory")
            div = [integer(x) for x in sequence(row["div"], grid.n)]
            require(before != after and grid.step(before, e, after, 1) == div and not any(div),
                    "native CT result")
            last = after
            cell_steps += grid.n
    print(f"PASS native replay algebra=19 CT_cell_steps={cell_steps}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--native", type=Path, help="also verify an engine's JSONL trace")
    args = parser.parse_args()
    nonzero_control()
    records()
    if args.native:
        native_dump(args.native)
