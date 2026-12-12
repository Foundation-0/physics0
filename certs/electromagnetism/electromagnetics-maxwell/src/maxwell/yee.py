"""Lossless Yee leapfrog on a rectangular cell complex, in units with B = H."""

from fractions import Fraction as Q
from itertools import product
from struct import Struct


def _q(value):
    if type(value) not in (int, Q):
        raise TypeError("expected an integer or Fraction")
    return Q(value)


def _field(values, count):
    if len(values) != count:
        raise ValueError(f"expected {count} components")
    return tuple(map(_q, values))


def _positive(values):
    values = tuple(map(_q, values))
    if any(v <= 0 for v in values):
        raise ValueError("grid scales, speed and time step must be positive")
    return values


def _steps(count):
    if type(count) is not int or count < 1:
        raise ValueError("expected a positive integer step count")
    return count


def _action(rows, vector):
    return tuple(sum((w * vector[j] for j, w in row), Q(0)) for row in rows)


def _dot(x, y):
    return sum((a * b for a, b in zip(x, y, strict=True)), Q(0))


def _norm_inf(values):
    return max(map(abs, values), default=Q(0))


class YeeGrid:
    """E lives on oriented edges and H on oriented faces.

    Each degree of freedom is labelled by (axis, i, j, k) at its lower corner.
    PEC walls eliminate tangential E and normal H from the unknowns.
    """

    def __init__(self, shape, spacing=(1, 1, 1), boundary="periodic"):
        self.shape = tuple(shape)
        self.spacing = _positive(spacing)
        if len(self.shape) != 3 or len(self.spacing) != 3:
            raise ValueError("expected a three-dimensional grid")
        if any(type(n) is not int or n <= 0 for n in self.shape):
            raise ValueError("extent must be a positive integer")
        if boundary not in ("periodic", "pec"):
            raise ValueError("unknown boundary condition")
        self.boundary = boundary
        self.edges = self._sites(edge=True)
        self.faces = self._sites(edge=False)
        edges = {site: j for j, site in enumerate(self.edges)}
        faces = {site: j for j, site in enumerate(self.faces)}

        curl = []
        adjoint = [[] for _ in self.edges]
        for i, (a, *p) in enumerate(self.faces):
            b, c = (a + 1) % 3, (a + 2) % 3
            row = (*self._difference(edges, p, c, b, 1),
                   *self._difference(edges, p, b, c, -1))
            curl.append(row)
            for j, weight in row:
                adjoint[j].append((i, weight))
        self._curl = tuple(curl)
        self._adjoint = tuple(map(tuple, adjoint))
        self._div = tuple(
            tuple(term for a in range(3)
                  for term in self._difference(faces, p, a, a, 1))
            for p in product(*map(range, self.shape))
        )

    def _sites(self, edge):
        def coordinates(axis, d, n):
            # An edge straddles a cell along its own axis. A face straddles
            # cells along the two transverse axes. Other coordinates are nodes.
            node = d != axis if edge else d == axis
            return range(1, n) if node and self.boundary == "pec" else range(n)

        return tuple(
            (a, *p)
            for a in range(3)
            for p in product(*(coordinates(a, d, n) for d, n in enumerate(self.shape)))
        )

    def _difference(self, index, point, component, axis, sign):
        """Sparse signed forward difference with wrap or zero wall values."""
        for offset, orientation in ((1, sign), (0, -sign)):
            p = list(point)
            p[axis] += offset
            if self.boundary == "periodic":
                p[axis] %= self.shape[axis]
            j = index.get((component, *p))
            if j is not None:
                yield j, orientation / self.spacing[axis]

    def complex_residual(self):
        """Compute the largest absolute coefficient of D C over every cell."""
        residual = Q(0)
        for row in self._div:
            weights = {}
            for face, d in row:
                for edge, c in self._curl[face]:
                    weights[edge] = weights.get(edge, Q(0)) + d * c
            residual = max(residual, _norm_inf(weights.values()))
        return residual

    def curl(self, electric):
        return _action(self._curl, _field(electric, len(self.edges)))

    def transpose(self, magnetic):
        return _action(self._adjoint, _field(magnetic, len(self.faces)))

    def divergence(self, magnetic):
        return _action(self._div, _field(magnetic, len(self.faces)))

    def step(self, electric, magnetic, dt):
        """Map (E^n, H^(n-1/2)) to (E^(n+1), H^(n+1/2))."""
        dt, = _positive((dt,))
        magnetic = _field(magnetic, len(self.faces))
        h = tuple(v - dt * d for v, d in zip(magnetic, self.curl(electric), strict=True))
        e = tuple(v + dt * d for v, d in zip(electric, self.transpose(h), strict=True))
        return e, h

    def energy(self, electric, before, after):
        """Cell-volume-normalized discrete energy centred on E^n."""
        e = _field(electric, len(self.edges))
        h0 = _field(before, len(self.faces))
        h1 = _field(after, len(self.faces))
        return (_dot(e, e) + _dot(h0, h1)) / 2


def _csv(values):
    return ",".join(map(str, values))


def cfl(spacing, dt, c=1, steps=128):
    """Certify the transverse Nyquist mode on an even periodic grid."""
    h = _positive(spacing)
    dt, c = _positive((dt, c))
    if not 1 <= len(h) <= 3:
        raise ValueError("expected one to three axes")
    s2 = (c * dt) ** 2 * sum(1 / dx**2 for dx in h)
    trace = 2 - 4 * s2
    discriminant = trace**2 - 4
    regime = "inside" if s2 < 1 else "edge" if s2 == 1 else "outside"
    previous = amplitude = Q(1)
    for _ in range(_steps(steps)):
        previous, amplitude = amplitude, trace * amplitude - previous
    return {
        "id": f"cfl-{len(h)}-{regime}", "kind": "cfl", "dimension": len(h),
        "spacing": _csv(h), "dt": str(dt), "c": str(c), "s2": str(s2),
        "trace": str(trace), "discriminant": str(discriminant),
        "regime": regime, "steps": steps, "amplitude": str(amplitude),
    }


_SPACING = (Q(1), Q(1, 2), Q(1, 2))
_DT = Q(333, 1000)
_SINGLE = Struct(">f")


def _single(x):
    return _SINGLE.unpack(_SINGLE.pack(x))[0]


def _rounded_step(grid, electric, magnetic, bits):
    """Round each product, partial sum and state update to the chosen format."""
    cast = _single if bits == 32 else float
    dt = cast(float(_DT))

    def advance(rows, old, other, factor):
        result = []
        for value, row in zip(old, rows, strict=True):
            total = 0.0
            for j, weight in row:
                total = cast(total + cast(float(weight) * other[j]))
            result.append(cast(value + cast(factor * total)))
        return tuple(result)

    h = advance(grid._curl, magnetic, electric, -dt)
    return advance(grid._adjoint, electric, h, dt), h


def _seed(grid, monopole):
    def field(offset):
        return tuple(Q(((i + offset) ** 2 + 3 * i) % 17 - 8)
                     for i in range(len(grid.edges)))

    magnetic = list(grid.curl(field(7)))
    if monopole:
        if not magnetic:
            raise ValueError("grid has no free magnetic components")
        magnetic[0] += 1
        if not any(grid.divergence(magnetic)):
            raise ValueError("perturbation did not create a monopole")
    return field(1), tuple(magnetic)


def _measure(grid, steps, monopole=False, bits=None):
    e, h = _seed(grid, monopole)
    initial_div = grid.divergence(h)
    curl_error = grid.complex_residual()
    energy_error = div_error = Q(0)
    for i in range(_steps(steps) + 1):
        if bits is None:
            en, hn = grid.step(e, h, _DT)
        else:
            ef, hf = _rounded_step(grid, tuple(map(float, e)), tuple(map(float, h)), bits)
            en, hn = tuple(map(Q.from_float, ef)), tuple(map(Q.from_float, hf))
        # Measure represented states in Q, including those from rounded updates.
        curl_error = max(curl_error, _norm_inf(grid.divergence(grid.curl(e))))
        div = grid.divergence(hn)
        div_error = max(div_error, _norm_inf(a - b for a, b in zip(div, initial_div, strict=True)))
        energy = grid.energy(e, h, hn)
        if i == 0:
            initial_energy = energy
        energy_error = max(energy_error, abs(energy - initial_energy))
        if i < steps:
            e, h = en, hn
    return {
        "shape": _csv(grid.shape), "spacing": _csv(grid.spacing), "dt": str(_DT),
        "boundary": grid.boundary, "steps": steps, "energy": str(initial_energy),
        "final_energy": str(energy), "div_initial": str(_norm_inf(initial_div)),
        "div_residual": str(div_error), "curl_residual": str(curl_error),
        "energy_residual": str(energy_error),
        "e_moment": str(_dot(range(1, len(e) + 1), e)),
        "h_moment": str(_dot(range(1, len(h) + 1), h)),
    }


def rollout(boundary="periodic", steps=6, monopole=False, *, shape=(3, 3, 3)):
    """Run deterministic lossless data, with an optional divergent perturbation."""
    grid = YeeGrid(shape, _SPACING, boundary)
    result = _measure(grid, steps, monopole)
    name = "monopole" if monopole else boundary
    return {"id": f"yee-{name}", "kind": "yee", **result}


def drift(bits, steps=32):
    """Inspect exact residuals after binary32 or binary64 arithmetic at S = 0.999."""
    if type(bits) is not int or bits not in (32, 64):
        raise ValueError("expected binary32 or binary64")
    grid = YeeGrid((2, 2, 2), _SPACING)
    result = _measure(grid, steps, bits=bits)
    return {
        "id": f"yee-binary{bits}", "kind": "drift", "bits": bits,
        **{key: result[key] for key in ("shape", "spacing", "dt", "steps")},
        **{key: float(Q(result[key])).hex() for key in ("div_residual", "energy_residual")},
    }


def records():
    reference = rollout("periodic", 32, shape=(2, 2, 2))
    reference["id"] = "yee-reference"
    return [
        rollout(), rollout("pec"), rollout(monopole=True), reference,
        drift(32), drift(64),
        *(cfl(h, Q(s, 1000 * norm))
          for h, norm in [((1,), 1), ((Q(1, 3), Q(1, 4)), 5), (_SPACING, 3)]
          for s in (999, 1000, 1001)),
    ]
