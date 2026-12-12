"""Check exact scattering and band certificates in the traveling-wave basis."""

from dataclasses import dataclass
from fractions import Fraction as F
import hashlib
import json
from pathlib import Path
from typing import NamedTuple


class Invalid(ValueError):
    """A certificate or an algebraic invariant failed."""


def require(condition, message):
    if not condition:
        raise Invalid(message)


def rational(text):
    require(isinstance(text, str), "rational must be a string")
    try:
        number = F(text)
    except (ValueError, ZeroDivisionError) as exc:
        raise Invalid("malformed rational") from exc
    require(str(number) == text, "noncanonical rational")
    return number


@dataclass(frozen=True, slots=True)
class G:
    """Exact Gaussian rational. All operations below take two G operands."""

    x: F
    y: F = F(0)

    def __neg__(self):
        return G(-self.x, -self.y)

    def __add__(self, z):
        return G(self.x + z.x, self.y + z.y)

    def __sub__(self, z):
        return G(self.x - z.x, self.y - z.y)

    def __mul__(self, z):
        return G(self.x*z.x - self.y*z.y, self.y*z.x + self.x*z.y)

    def conj(self):
        return G(self.x, -self.y)

    def norm(self):
        return self.x**2 + self.y**2

    def __truediv__(self, z):
        d = z.norm()
        require(d != 0, "zero complex denominator")
        p = self * z.conj()
        return G(p.x / d, p.y / d)


ZERO = G(F(0))
ONE = G(F(1))
HALF = G(F(1, 2))


class M(NamedTuple):
    a: G
    b: G
    c: G
    d: G

    def __matmul__(self, m):
        return M(self.a*m.a + self.b*m.c, self.a*m.b + self.b*m.d,
                 self.c*m.a + self.d*m.c, self.c*m.b + self.d*m.d)

    def det(self):
        return self.a*self.d - self.b*self.c

    def adjoint(self):
        return M(self.a.conj(), self.c.conj(), self.b.conj(), self.d.conj())

    def scaled(self, x):
        return M(*(G(F(x))*z for z in self))

    def shifted(self, x):
        return M(self.a + G(F(x)), self.b, self.c, self.d + G(F(x)))

    def scatter(self):
        return S(self.c/self.a, ONE/self.a, -self.b/self.a, self.det()/self.a)

    def field(self, k):
        # Convert only after the entire product. Columns are amplitudes at right.
        require(self.b == self.c.conj() and self.d == self.a.conj(), "real state")
        return (self.a.x + self.c.x, (self.a.y + self.c.y)/k,
                k*(self.c.y - self.a.y), self.a.x - self.c.x)


I = M(ONE, ZERO, ZERO, ONE)
J = M(ONE, ZERO, ZERO, -ONE)


class S(NamedTuple):
    rl: G
    tl: G
    rr: G
    tr: G

    def star(self, right):
        denom = ONE - self.rr*right.rl
        forward = self.tl/denom
        backward = right.tr/denom
        return S(self.rl + self.tr*right.rl*forward, right.tl*forward,
                 right.rr + right.tl*self.rr*backward, self.tr*backward)


THROUGH = S(ZERO, ONE, ZERO, ONE)


def certify(m, s):
    require(m.det() == ONE, "determinant")
    require(m.adjoint() @ J @ m == J, "current metric")
    require(s.rl.norm() + s.tl.norm() == 1, "left flux")
    require(s.rr.norm() + s.tr.norm() == 1, "right flux")
    require(s.rl.conj()*s.tr + s.tl.conj()*s.rr == ZERO, "channel orthogonality")
    require(s.tl == s.tr, "reciprocity")
    require(s == m.scatter(), "Redheffer product")


def phase(a, b):
    require(type(a) is int and type(b) is int and (a or b), "phase parameters")
    h = a*a + b*b
    z = G(F(a*a - b*b, h), F(2*a*b, h))
    require(z.norm() == 1, "unit phase")
    return z


def jump(p, q):
    ratio = q/p
    u, v = (ONE + ratio)*HALF, (ONE - ratio)*HALF
    return M(u, v, v, u)


def step(p, q):
    # A lone propagating interface has different velocities on its two sides.
    j = jump(G(p), G(q))
    require(j.det() == G(q/p), "step determinant")
    require(j.adjoint() @ J @ j == J.scaled(q/p), "step metric")
    r = G((p-q)/(p+q))
    s = S(r, ONE + r, -r, ONE - r)
    require(s == j.scatter(), "step scattering")
    require(s.rl.norm() + q/p*s.tl.norm() == 1, "left step flux")
    require(s.rr.norm() + p/q*s.tr.norm() == 1, "right step flux")
    require(s.tl*G(q) == s.tr*G(p), "step reciprocity")
    return j, s


def section(k, layer):
    require(type(layer) is list and layer, "missing layer")
    tag = layer[0]
    if tag == "delta":
        require(len(layer) == 2, "delta parameters")
        ig = G(F(0), rational(layer[1])/k)
        m = M(ONE + ig, ig, -ig, ONE - ig)
        t = ONE/(ONE + ig)
        r = -ig*t
        return m, S(r, t, r, t)

    require(tag in ("wave", "decay") and len(layer) == (4 if tag == "wave" else 3),
            "section type or parameter count")
    q = rational(layer[1])
    require(q > 0, "wave number")
    if tag == "wave":
        z = phase(*layer[2:])
        left, first = step(k, q)
        right, last = step(q, k)
        prop = M(z.conj(), ZERO, ZERO, z)
        return left @ prop @ right, first.star(S(ZERO, z, ZERO, z)).star(last)

    h = rational(layer[2])
    require(h > 1, "evanescent thickness")
    iq = G(F(0), q)
    prop = M(G(h), ZERO, ZERO, G(1/h))
    m = jump(G(k), iq) @ prop @ jump(iq, G(k))
    # Closed-form slab scattering without propagating a growing exponential.
    w = 1/h
    den = G(2*(1+w*w), (q/k - k/q)*(1-w*w))
    t = G(4*w)/den
    r = G(F(0), -(q/k + k/q)*(1-w*w))/den
    return m, S(r, t, r, t)


def check_field(m, k, field):
    require(type(field) is list and len(field) == 4, "state dimensions")
    a, b, c, d = map(rational, field)
    require(a*d - b*c == 1, "state determinant")
    require(m.field(k) == (a, b, c, d), "state product")


def chain(row):
    k = rational(row["k"])
    layers = row["layers"]
    require(k > 0 and type(layers) is list and layers, "lead or layer count")
    m, s = I, THROUGH
    pieces = []
    for layer in layers:
        mi, si = section(k, layer)
        certify(mi, si)
        m, s = m @ mi, s.star(si)
        certify(m, s)
        pieces.append(si)
    rev = THROUGH
    for piece in reversed(pieces):
        rev = piece.star(rev)
    require(rev == s, "star associativity")
    check_field(m, k, row["field"])
    return k, m, s


def normalized_steps():
    # q/p is a square, so even the flux-normalized amplitudes stay in Q(i).
    for root in (F(1, 2), F(2), F(3, 5), F(7, 3)):
        p = F(5, 3)
        j, s = step(p, p*root**2)
        certify(j.scaled(1/root), S(s.rl, G(root)*s.tl, s.rr, s.tr/G(root)))


def cavity(row, k, s):
    left, middle, right = row["layers"]
    family, setting = row["kind"].split("-")
    require(left == right and left[0] == family, "cavity mirrors")
    require(middle[:2] == ["wave", str(k)], "cavity velocity")
    z = phase(*middle[2:])
    _, mirror = section(k, left)
    if family == "delta":
        g = rational(left[1])/k
        require(g > 10 and mirror.tl.norm() == 1/(1+g*g), "delta opacity")
        require(s.tl.norm() == 1/(1 + 4*g*g*(z.x + g*z.y)**2), "double delta")
        require((z.x + g*z.y == 0) if setting == "on" else z == G(F(0), F(1)),
                "delta cavity phase")
    else:
        h = rational(left[2])
        require(left[1] == str(k) and h >= 4, "matched evanescent mirrors")
        require(mirror.tl.norm() == 4/(h+1/h)**2, "slab opacity")
        require(z == (G(F(0), F(1)) if setting == "on" else -ONE), "slab phase")
        if setting == "off":
            require(s.tl.norm() == 4/(h**2 + 1/h**2)**2 < 4/h**4, "slab suppression")
    if setting == "on":
        require(s.rl == s.rr == ZERO and s.tl.norm() == 1, "perfect transmission")
    else:
        require(0 < s.tl.norm() < mirror.tl.norm()**2, "off resonance")
    return (row["k"], *left), setting


COMMON = {"id", "kind", "k", "layers", "field"}
SCATTER = COMMON | {"amplitudes", "transmission"}
BANDS = COMMON | {"tau", "band", "powers"}
KINDS = {"delta", "step", "decay", "stack", "delta-on", "delta-off", "decay-on", "decay-off"}


def check_scattering(row):
    require(row.keys() == SCATTER and row["kind"] in KINDS, "scattering schema")
    k, m, s = chain(row)
    require(row["amplitudes"] == [[str(z.x), str(z.y)] for z in s], "amplitude")
    t = rational(row["transmission"])
    require(t == s.tl.norm() == 1/(1 + m.b.norm()), "transmission")
    layers, kind = row["layers"], row["kind"]
    if kind in ("delta", "step", "decay"):
        require(len(layers) == 1, "single layer")
        if kind == "step":
            require(layers[0][0] == "wave" and rational(layers[0][1]) != k,
                    "finite step")
        else:
            require(layers[0][0] == kind, "single layer type")
            if kind == "delta":
                require(t == 1/(1 + (rational(layers[0][1])/k)**2), "single delta")
    elif kind == "stack":
        require(len(layers) >= 3 and len({x[0] for x in layers}) >= 2, "stack")
    else:
        require(len(layers) == 3, "cavity geometry")
        return cavity(row, k, s)
    return None


SAMPLES = (1, 2, 3, 4, 5, 6, 8, 12, 16, 32)


def check_power(cell, m, s, n, tau, u, prev):
    # Here u = U_(n-1), prev = U_(n-2), with U_(-1) = 0.
    require(m == cell.scaled(u).shifted(-prev), "Chebyshev power")
    require((tau*u - prev)**2 + (1-tau*tau)*u*u == 1, "Chebyshev invariant")
    certify(m, s)
    beta = cell.b.norm()
    t = s.tl.norm()
    require(t == 1/(1 + beta*u*u), "power transmission")
    x = abs(tau)
    if x < 1:
        floor = (1-x*x)/(1-x*x+beta)
        require(0 < floor <= t <= 1, "passband floor")
        if x in (0, F(1, 2)):
            period = 2 if x == 0 else 3
            require((u == 0) == (n % period == 0), "Bloch period")
        require((t == 1) == (u == 0 or beta == 0), "Bloch resonance")
    elif x > 1:
        require(beta > 0 and abs(u) > abs(prev), "gap growth")
        require(abs(u) >= (2*x-1)**(n-1), "gap exponential bound")
        require(t < 1/(1 + beta*prev*prev), "gap decay")
    else:
        jordan = cell.scaled(n).shifted(-tau*(n-1)).scaled(tau**(n-1))
        require(m == jordan and u == n*tau**(n-1), "signed Jordan power")
        require(t == 1/(1 + beta*n*n), "edge transmission")
        require((cell == I.scaled(tau)) == (beta == 0), "degenerate edge")


def check_band(row):
    require(row.keys() == BANDS and row["kind"] in ("comb", "layered"), "band schema")
    k, cell, single = chain(row)
    tau = rational(row["tau"])
    require(cell.a + cell.d == G(2*tau), "half trace")
    if row["kind"] == "comb":
        layers = row["layers"]
        require(len(layers) == 2 and layers[0][0] == "delta"
                and layers[1][:2] == ["wave", str(k)], "Dirac comb")
        z = phase(*layers[1][2:])
        require(tau == z.x + rational(layers[0][1])*z.y/k, "comb dispersion")
    else:
        require(len({tuple(piece[:2]) for piece in row["layers"]}) >= 2, "bilayer")
    disc = 4 - (2*tau)**2
    band = "gap" if disc < 0 else "pass" if disc > 0 else "edge"
    require(row["band"] == band, "discriminant sign")
    samples = row["powers"]
    require(type(samples) is list and len(samples) == len(SAMPLES), "power count")
    for n, item in zip(SAMPLES, samples):
        require(type(item) is list and len(item) == 3 and type(item[0]) is int
                and item[0] == n, "power index")
    m, s = I, THROUGH
    u, prev = F(1), F(0)
    resonances = 0
    for n in range(1, SAMPLES[-1]+1):
        m, s = m @ cell, s.star(single)
        check_power(cell, m, s, n, tau, u, prev)
        if n in SAMPLES:
            _, field, t = samples[SAMPLES.index(n)]
            check_field(m, k, field)
            require(s.tl.norm() == rational(t), "stored power transmission")
        resonances += int(band == "pass" and u == 0 and cell.b != ZERO)
        u, prev = 2*tau*u-prev, u
    return resonances


def verify_rows(scattering, bands):
    pairs = {}
    require({row["kind"] for row in scattering} == KINDS, "scattering coverage")
    for index, row in enumerate(scattering, 1):
        require(row["id"] == f"s{index:03d}", "scattering ID")
        result = check_scattering(row)
        if result:
            key, setting = result
            settings = pairs.setdefault(key, set())
            require(setting not in settings, "duplicate spacing")
            settings.add(setting)
    require(all(x == {"on", "off"} for x in pairs.values()), "unpaired resonance")
    regimes, edges, periods = set(), set(), set()
    resonances = 0
    for index, row in enumerate(bands, 1):
        require(row["id"] == f"b{index:03d}", "band ID")
        hits = check_band(row)
        resonances += hits
        tau = rational(row["tau"])
        regimes.add((row["kind"], row["band"], tau > 0, tau == 0))
        if hits:
            periods.add((row["kind"], tau))
        if abs(tau) == 1:
            scalar = row["field"] == [str(tau), "0", "0", str(tau)]
            edges.add((tau, scalar))
    for sign in (-1, 1):
        require((sign, True) in edges and (sign, False) in edges, "edge coverage")
    for kind in ("comb", "layered"):
        for tau in (0, F(1, 2), F(-1, 2)):
            require((kind, tau) in periods, "missing exact Bloch resonance")
        for band in ("pass", "edge", "gap"):
            for positive in (True, False):
                require((kind, band, positive, False) in regimes, "missing signed band")
    return len(pairs), resonances


def deep_prefixes():
    # Repeat the floating-point experiments in Q(i), without their code or oracle.
    count = 0
    for h in (10, 520_000):
        layer, block = section(F(1), ["decay", "1", str(h)])
        left, first = section(F(1), ["delta", "3/4"])
        right, last = section(F(1), ["delta", "5/4"])
        m, s = I, THROUGH
        for n in range(1, 65):
            m, s = m @ layer, s.star(block)
            certify(m, s)
            require(s.tl.norm() == F(4*h**(2*n), (h**(2*n)+1)**2), "slab power")
            enclosed = first.star(s).star(last)
            certify(left @ m @ right, enclosed)
            require(0 < enclosed.tl.norm() < 1, "exact deep transmission")
            count += 2
    return count


def read_data():
    root = Path(__file__).resolve().parent
    paths = ["data/bands.jsonl", "data/scattering.jsonl"]
    contents = [(root/name).read_bytes() for name in paths]
    manifest = "".join(f"{hashlib.sha256(buf).hexdigest()}  {name}\n"
                       for name, buf in zip(paths, contents))
    require((root/"data/SHA256SUMS").read_bytes() == manifest.encode(), "data digest")
    return [[json.loads(line) for line in buf.splitlines()] for buf in contents]


def reject(fn, *args):
    try:
        fn(*args)
    except Invalid:
        return 1
    raise RuntimeError(f"undetected mutation in {fn.__name__}")


def mutations(scattering, bands):
    """Corrupt parsed records after the digest check, then inject internal faults."""
    count = 0
    for kind in sorted(KINDS):
        row = next(r for r in scattering if r["kind"] == kind)
        count += reject(check_scattering, dict(row, transmission="-1"))
        count += reject(check_scattering, dict(row, field=["1", "1", "1", "1"]))
        count += reject(check_scattering, dict(row, k="0"))
        for i in range(4):
            for j in range(2):
                bad = [pair.copy() for pair in row["amplitudes"]]
                bad[i][j] = str(rational(bad[i][j])+1)
                count += reject(check_scattering, dict(row, amplitudes=bad))
        if "-" in kind:
            bad = row["layers"].copy()
            bad[1] = ["wave", row["k"], 2, 1]
            count += reject(check_scattering, dict(row, layers=bad))
        if kind == "stack":
            count += reject(check_scattering, dict(row, layers=row["layers"][::-1]))

    for band in ("pass", "gap", "edge"):
        row = next(r for r in bands if r["band"] == band)
        count += reject(check_band, dict(row, tau=str(-rational(row["tau"])+7)))
        count += reject(check_band, dict(row, band="gap" if band != "gap" else "pass"))
        count += reject(check_band, dict(row, powers=row["powers"][:-1]))
        for power, (n, field, _) in enumerate(row["powers"]):
            bad = row["powers"].copy()
            bad[power] = [n, field, "0"]
            count += reject(check_band, dict(row, powers=bad))
        bad = row["powers"].copy()
        bad[-1] = [32, ["-1", "0", "0", "-1"] if band == "pass"
                   else ["1", "0", "0", "1"], bad[-1][2]]
        count += reject(check_band, dict(row, powers=bad))

    for layer in (["wave", "0", 1, 1], ["wave", "1", 0, 0], ["wave", "1", True, 1],
                  ["delta", "2/4"], ["decay", "-1", "2"], ["decay", "1", "1"]):
        count += reject(section, F(1), layer)
    count += reject(certify, I.scaled(2), THROUGH)
    count += reject(certify, M(G(F(2)), ZERO, ZERO, HALF), THROUGH)
    count += reject(certify, I, THROUGH._replace(tl=ZERO))
    count += reject(certify, I, THROUGH._replace(tr=ZERO))
    count += reject(certify, I, THROUGH._replace(tr=-ONE))
    count += reject(certify, I, S(ZERO, -ONE, ZERO, -ONE))
    count += reject(certify, I, S(ONE, ZERO, ZERO, ONE))
    count += reject(S(ONE, ZERO, ONE, ZERO).star, S(ONE, ZERO, ONE, ZERO))
    edge = next(r for r in bands if r["tau"] == "-1" and r["field"][1] != "0")
    _, m, s = chain(edge)
    # Substitution of the positive-edge rule at the negative edge.
    count += reject(check_power, m, m @ m, s.star(s), 2, F(-1), F(2), F(1))
    return count


def main():
    bands, scattering = read_data()
    normalized_steps()
    pairs, resonances = verify_rows(scattering, bands)
    deep = deep_prefixes()
    killed = mutations(scattering, bands)
    counts = {name: sum(row["band"] == name for row in bands)
              for name in ("pass", "gap", "edge")}
    print(f"exact PASS scattering={len(scattering)} cavities={pairs} normalized_steps=4 "
          f"pass={counts['pass']} gap={counts['gap']} edge={counts['edge']} "
          f"powers={len(bands)*SAMPLES[-1]} Bloch_resonances={resonances} "
          f"deep_prefixes={deep} mutations={killed} residual=0")


if __name__ == "__main__":
    main()
