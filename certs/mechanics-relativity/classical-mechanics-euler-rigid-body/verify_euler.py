"""Exact checks for the free Euler top. Energy here denotes twice T."""

import json
from fractions import Fraction
from pathlib import Path


AXES = range(3)
SHAPES = {
    "moments": (3,), "omega": (3,), "spin": (), "h": (),
    "L": (3,), "field": (3,), "energy": (), "casimir": (), "gaps": (2,),
    "lambda2": (3,), "forms": (3, 3), "separatrix": (), "drift": (2,),
}


class Invalid(ValueError):
    """Rejected certificate."""


def require(condition, reason):
    if not condition:
        raise Invalid(reason)


def distinct(pairs):
    obj = dict(pairs)
    require(len(obj) == len(pairs), "duplicate key")
    return obj


def decode(value, shape):
    if shape:
        require(isinstance(value, list) and len(value) == shape[0], "wrong dimensions")
        return [decode(x, shape[1:]) for x in value]
    require(isinstance(value, str), "expected a rational string")
    try:
        x = Fraction(value)
    except (ValueError, ZeroDivisionError) as error:
        raise Invalid("invalid fraction") from error
    require(str(x) == value, "noncanonical fraction")
    return x


def dot(a, b):
    return a[0]*b[0] + a[1]*b[1] + a[2]*b[2]


def cross(a, b):
    return [a[1]*b[2] - a[2]*b[1], a[2]*b[0] - a[0]*b[2], a[0]*b[1] - a[1]*b[0]]


class Polynomial(dict):
    """Sparse integer coefficients. Each sorted monomial uses one letter per factor."""

    def __add__(self, other):
        terms = Polynomial(self)
        for key, c in other.items():
            terms[key] = terms.get(key, 0) + c
            if not terms[key]:
                del terms[key]
        return terms

    def __sub__(self, other):
        return self + Polynomial({m: -c for m, c in other.items()})

    def __mul__(self, other):
        result = Polynomial()
        for m, c in self.items():
            for n, d in other.items():
                result += Polynomial({"".join(sorted(m + n)): c*d})
        return result

    def dq(self):
        return Polynomial({m.replace("q", "", 1): c*m.count("q")
                           for m, c in self.items() if "q" in m})


def identities():
    # Retain all six variables. The empty coefficient map is exactly zero.
    moments = [Polynomial({name: 1}) for name in "ABC"]
    w = [Polynomial({name: 1}) for name in "xyz"]
    L = [m*v for m, v in zip(moments, w)]
    field = cross(L, w)
    require(all(len(f) == 2 for f in field), "missing Euler monomials")
    residual = len(dot(w, field)) + len(dot(L, field))
    require(residual == 0, "polynomial conservation")
    a, b, c = moments
    x, y, z = w
    E, C = dot(w, L), dot(L, L)
    require(C - a*E == (b-a)*b*y*y + (c-a)*c*z*z, "lower bound identity")
    require(c*E - C == (c-a)*a*x*x + (c-b)*b*y*y, "upper bound identity")
    require(b*E - C == (b-a)*a*x*x - (c-b)*c*z*z, "separatrix identity")

    # The plane with normal L supports the energy ellipsoid at w.
    v = [Polynomial({name: 1}) for name in "rst"]
    Iv = [m*t for m, t in zip(moments, v)]
    area = cross(w, v)
    gram = b*c*area[0]*area[0] + c*a*area[1]*area[1] + a*b*area[2]*area[2]
    require(E*dot(v, Iv) - dot(L, v)*dot(L, v) == gram, "support plane")

    # Keep the spin symbolic and clear the positive row denominators.
    spin = Polynomial({"S": 1})
    for k in AXES:
        u, v = (k+1) % 3, (k+2) % 3
        pole = [spin if j == k else Polynomial() for j in AXES]
        L0 = [m*t for m, t in zip(moments, pole)]
        columns = []
        for j in AXES:
            e = [Polynomial({"": 1}) if i == j else Polynomial() for i in AXES]
            columns.append([moments[j]*p + q for p, q in zip(cross(e, pole), cross(L0, e))])
        numerator = spin*spin*(moments[u]-moments[k])*(moments[k]-moments[v])
        require(columns[v][u]*columns[u][v] == numerator, "spectral identity")
        require(all(not columns[i][j] for i in AXES for j in AXES
                    if i == j or k in (i, j)), "spurious linear term")
    rejected = 0
    for i in AXES:
        fault = field.copy()
        fault[i] = Polynomial() - field[i]
        require(dot(w, fault) and dot(L, fault), "undetected field sign error")
        rejected += 1

    # u = N/D, v = V/D. Clear D^2 in the three separatrix identities.
    one, two, q = Polynomial({"": 1}), Polynomial({"": 2}), Polynomial({"q": 1})
    D = one + two*q*q
    N = one - two*q*q
    V = two*q
    require(N*N + two*V*V == D*D, "orbit radius")
    require(q*(N.dq()*D - N*D.dq()) + two*V*V == {}, "orbit u derivative")
    require(q*(V.dq()*D - V*D.dq()) == N*V, "orbit v derivative")
    return residual, rejected


def blowup(steps):
    # I = (1/4, 1/3, 1/2), h = 1. The plane L1 = L3 is invariant.
    # If y >= 3 and x != 0 then y increases and |x| at least doubles.
    X, Y = Polynomial({"x": 1}), Polynomial({"y": 1})
    w = [Polynomial({"x": 4}), Polynomial({"y": 3}), Polynomial({"x": 2})]
    field = cross([X, Y, X], w)
    require(field == [Polynomial({"xy": -1}), Polynomial({"xx": 2}),
                      Polynomial({"xy": -1})], "Euler recurrence coefficients")
    x, y = 1, 3
    for _ in range(steps):
        L = [x, y, x]
        field = cross(L, [4*x, 3*y, 2*x])
        next_L = [component + f for component, f in zip(L, field)]
        u, v = (1-y)*x, y + 2*x*x
        require(next_L == [u, v, u] and v > y >= 3 and abs(u) >= 2*abs(x), "blowup")
        x, y = u, v


def orbit_coefficients(I):
    # For a,b > 0 take X=sqrt(x2), Z=sqrt(z2), g=sqrt(g2).
    # L=R(Xv,su,-sZv), s=sign(spin), q'=Rgq. Match all three
    # Euler components by squaring equalities of positive coefficients.
    a, b = 1/I[0] - 1/I[1], 1/I[1] - 1/I[2]
    x2, z2, g2 = 2*b/(a+b), 2*a/(a+b), a*b
    require(min(x2, z2, g2) > 0, "nonpositive orbit coefficient")
    require(x2 + z2 == 2 and a*x2 == b*z2, "separatrix plane")
    require(b*b*z2 == g2*x2 and a*a*x2 == g2*z2, "transverse flow")
    require((a+b)**2*x2*z2 == 4*g2, "longitudinal flow")


def escape_witnesses():
    # For (6,8,12) the two reciprocal gaps are 1/24, so X=Z=1.
    # The parameter grows exponentially. At q=1 the squared distance
    # from the initial pole is 8R^2/3, independent of how small q began.
    R = Fraction(8)
    count = 0
    for s in (-1, 1):
        for n in (0, 1, 4, 16, 64, 256):
            q = Fraction(1, 2**n)
            D = 1 + 2*q*q
            u, v = (1 - 2*q*q)/D, 2*q/D
            L = [R*v, s*R*u, -s*R*v]
            w = [x/m for x, m in zip(L, (6, 8, 12))]
            require(dot(L, L) == 8*dot(L, w) == R*R, "orbit invariants")
            c = R*R/24
            require(cross(L, w) == [c*u*v, -2*s*c*v*v, -s*c*u*v], "orbit velocity")
            distance2 = L[0]**2 + (L[1] - s*R)**2 + L[2]**2
            require(distance2 == 8*R*R*q*q/D > 0, "escape distance")
            count += 1
    return count


def linearization(I, spin, k, lam):
    # Differentiate L x omega by the product rule along each basis vector.
    pole = [spin if j == k else 0 for j in AXES]
    L0 = [m*x for m, x in zip(I, pole)]
    require(not any(cross(L0, pole)), "pole is moving")
    columns = []
    for j in AXES:
        e = [int(i == j) for i in AXES]
        left, right = cross(e, pole), cross(L0, e)
        columns.append([(I[j]*left[i] + right[i])/I[i] for i in AXES])
    u, v = [j for j in AXES if j != k]
    require(not any(columns[k]) and not any(col[k] for col in columns), "axial mode")
    require(columns[u][u] == columns[v][v] == 0, "diagonal of linearization")
    require(columns[v][u]*columns[u][v] == lam, "transverse eigenvalue squared")
    if I[0] < I[1] < I[2]:
        require((lam > 0 if k == 1 else lam < 0), "linear stability sign")


def energy_casimir(I, spin, k, form, L, E, C):
    pole = I[k]*spin
    delta = [L[j] - (pole if j == k else 0) for j in AXES]
    for j in AXES:
        require(2*form[j] == 1/I[j] - 1/I[k], "quadratic coefficient")
    Q = sum(form[j]*delta[j]**2 for j in AXES)
    require(2*Q == E - C/I[k], "exact energy-Casimir increment")
    if I[0] < I[1] < I[2]:
        if k == 1:
            require(form[0] > 0 > form[2], "indefinite transverse form")
        else:
            sign = 1 if k == 2 else -1
            require(all(sign*form[j] > 0 for j in AXES if j != k), "definite form")
            # Adding the Casimir penalty separates axial perturbations locally.
            V = sign*2*I[k]*Q + (C - pole**2)**2/pole**2
            either_pole = abs(L[k]) == abs(pole) and all(L[j] == 0 for j in AXES if j != k)
            require(V >= 0 and (V == 0) == either_pole, "Lyapunov zero set")


def verify(record):
    require(isinstance(record, dict) and record.keys() == SHAPES.keys(), "schema")
    r = {name: decode(record[name], shape) for name, shape in SHAPES.items()}
    I, w, spin, h = r["moments"], r["omega"], r["spin"], r["h"]
    require(0 < I[0] <= I[1] <= I[2] and spin and h, "invalid input domain")
    L, field = r["L"], r["field"]
    require(L == [x*m for x, m in zip(w, I)], "momentum")
    require(field == cross(L, w), "Euler field")
    require(dot(w, field) == dot(L, field) == 0, "instantaneous conservation")
    E, C = dot(L, w), dot(L, L)
    require((E, C) == (r["energy"], r["casimir"]), "invariants")
    for bound, side, gap in zip((I[0], I[2]), (1, -1), r["gaps"]):
        squares = sum(side*(m-bound)*m*x*x for m, x in zip(I, w))
        require(gap == side*(C - bound*E) == squares >= 0, "Poinsot gap")
        supported = all(m == bound or x == 0 for m, x in zip(I, w))
        require((gap == 0) == supported, "extremal eigenspace")
    if C:
        require(1/I[2] <= E/C <= 1/I[0], "reciprocal bounds")

    for k in AXES:
        linearization(I, spin, k, r["lambda2"][k])
        energy_casimir(I, spin, k, r["forms"][k], L, E, C)
    sep = I[0]*(I[1]-I[0])*w[0]**2 - I[2]*(I[2]-I[1])*w[2]**2
    require(sep == r["separatrix"] == I[1]*E - C, "separatrix residual")
    if I[0] < I[1] < I[2]:
        orbit_coefficients(I)

    next_L = [x + h*f for x, f in zip(L, field)]
    next_w = [x/m for x, m in zip(next_L, I)]
    changes = [dot(next_L, next_w) - E, dot(next_L, next_L) - C]
    require(changes == r["drift"], "explicit Euler increment")
    require(changes[0] == h*h*sum(f*f/m for f, m in zip(field, I)), "energy drift")
    require(changes[1] == h*h*dot(field, field), "Casimir drift")
    require(all(d > 0 if any(field) else d == 0 for d in changes), "drift signs")
    return r


def corruptions(record):
    # Change each leaf, including all nine matrix entries, on a moving state.
    def alter(value):
        if isinstance(value, str):
            x = Fraction(value)
            yield str(x + (1 if x >= 0 else -1))
        else:
            for j, item in enumerate(value):
                for replacement in alter(item):
                    yield value[:j] + [replacement] + value[j+1:]

    for key, value in record.items():
        for wrong in alter(value):
            yield {**record, key: wrong}
        missing = record.copy()
        del missing[key]
        yield missing
        if isinstance(value, list):
            yield {**record, key: value[:-1]}
    yield {**record, "extra": "1"}
    for bad in ("0", "1/0", "2/2", "nan", 1, True, None):
        yield {**record, "spin": bad}
    yield {**record, "h": "0"}
    yield {**record, "moments": list(reversed(record["moments"]))}
    yield {**record, "moments": ["0", "1", "2"]}
    yield {**record, "forms": list(map(list, zip(*record["forms"])))}


def main():
    residual, rejected = identities()
    steps = 8
    blowup(steps)
    orbits = escape_witnesses()
    path = Path(__file__).with_name("data") / "euler.jsonl"
    rows = path.read_text(encoding="ascii").splitlines()
    require(len(rows) == 256, "row count")
    pure, strict, moving, cone = set(), 0, 0, 0
    seed = None
    for number, line in enumerate(rows, 1):
        try:
            record = json.loads(line, object_pairs_hook=distinct)
            r = verify(record)
        except ValueError as error:
            raise Invalid(f"row {number} failed: {error}") from error
        moving += any(r["field"])
        a, b, c = r["moments"]
        if a < b < c:
            strict += 1
            support = tuple(j for j in AXES if r["omega"][j])
            pure.add(support)
            if len(support) == 3:
                seed = record
            cone += r["separatrix"] == 0 and any(r["field"])
    require(seed and 0 < strict < len(rows) and cone, "missing stability cases")
    require({(), (0,), (1,), (2,)} <= pure, "missing zero or axial state")
    for bad in corruptions(seed):
        try:
            verify(bad)
        except Invalid:
            rejected += 1
        else:
            raise Invalid("a corrupted record passed")
    print(f"Euler rows={len(rows)} strict={strict} moving={moving} separatrix={cone} "
          f"orbit_points={orbits} blowup_steps={steps} residual={residual} "
          f"mutations={rejected} PASS")


if __name__ == "__main__":
    main()
