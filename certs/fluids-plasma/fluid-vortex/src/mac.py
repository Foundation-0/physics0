"""Periodic MAC grid with unit spacing and exact pressure and stream solves.

Index x + nx*y labels a cell, its left u face, its bottom v face and its
lower-left vertex. Divergence lives on cells and curl on vertices.
"""

from fractions import Fraction as Q


def _difference(a, b):
    return [[x - y for x, y in zip(f, g)] for f, g in zip(a, b)]


def _dot(a, b):
    return sum(x * y for f, g in zip(a, b) for x, y in zip(f, g))


def _site_count(nx, ny):
    if any(type(d) is not int or d < 2 for d in (nx, ny)):
        raise ValueError("each dimension must be an integer >= 2")
    return nx * ny


class Grid:
    """Small, doubly periodic grid. The pinned Poisson solves use dense matrices."""

    def __init__(self, nx, ny):
        self.nx, self.ny = nx, ny
        self.n = _site_count(nx, ny)
        self.cells = range(self.n)
        self.east = [self.index(i % nx + 1, i // nx) for i in self.cells]
        self.west = [self.index(i % nx - 1, i // nx) for i in self.cells]
        self.north = [(i + nx) % self.n for i in self.cells]
        self.south = [(i - nx) % self.n for i in self.cells]

    def index(self, x, y):
        return x % self.nx + self.nx * (y % self.ny)

    def _scalar(self, values):
        if len(values) != self.n or any(type(x) not in (int, Q) for x in values):
            raise ValueError("expected one rational per grid site")
        return list(map(Q, values))

    def _velocity(self, velocity):
        u, v = velocity
        return self._scalar(u), self._scalar(v)

    def _div(self, u, v):
        return [(u[self.east[i]] - u[i]) + (v[self.north[i]] - v[i]) for i in self.cells]

    def divergence(self, velocity):
        return self._div(*self._velocity(velocity))

    def curl(self, velocity):
        u, v = self._velocity(velocity)
        return [(v[i] - v[self.west[i]]) - (u[i] - u[self.south[i]]) for i in self.cells]

    def _grad(self, p):
        return [[p[i] - p[neighbor[i]] for i in self.cells]
                for neighbor in (self.west, self.south)]

    def gradient(self, pressure):
        return self._grad(self._scalar(pressure))

    def rotated_gradient(self, stream):
        s = self._scalar(stream)
        return [[s[i] - s[self.north[i]] for i in self.cells],
                [s[self.east[i]] - s[i] for i in self.cells]]

    def _solve(self, rhs, number):
        # Delete row and column 0 of -L. The result is positive definite.
        # Count both edges to the same neighbor when a dimension equals two.
        rows = []
        for i in range(1, self.n):
            row = [number(0)] * (self.n - 1)
            row[i - 1] = number(4)
            for j in (self.east[i], self.west[i], self.north[i], self.south[i]):
                if j:
                    row[j - 1] -= 1
            rows.append(row + [-rhs[i]])

        for k, pivot in enumerate(rows):
            for i in range(k + 1, len(rows)):
                if rows[i][k]:
                    scale = rows[i][k] / pivot[k]
                    for j in range(k + 1, self.n):
                        rows[i][j] -= scale * pivot[j]

        p = [number(0)] * self.n
        for i in reversed(range(len(rows))):
            value = rows[i][-1]
            for j in range(i + 1, len(rows)):
                value -= rows[i][j] * p[j + 1]
            p[i + 1] = value / rows[i][i]
        return p

    def poisson(self, rhs):
        """Solve Lp = rhs with p[0] = 0, then check every row including row 0."""
        rhs = self._scalar(rhs)
        if sum(rhs):
            raise ValueError("periodic right hand side must sum to zero")
        p = self._solve(rhs, Q)
        if self.divergence(self.gradient(p)) != rhs:
            raise ArithmeticError("Poisson residual")
        return p

    def check_split(self, velocity, gradient, rotated, harmonic):
        """Check the actual face fields, including pairwise orthogonality."""
        u, g, r, h = map(self._velocity, (velocity, gradient, rotated, harmonic))
        for components in zip(u, g, r, h):
            if any(a != b + c + d for a, b, c, d in zip(*components)):
                raise ValueError("split does not reconstruct the input")
        products = [_dot(g, r), _dot(g, h), _dot(r, h)]
        if any(products):
            raise ValueError("nonorthogonal components")
        if any(self.curl(g)) or any(self.divergence(r)):
            raise ValueError("wrong differential subspaces")
        if any(sum(c) for c in g + r) or any(len(set(c)) != 1 for c in h):
            raise ValueError("harmonic component must contain exactly the means")
        return products

    def decompose(self, velocity):
        u, v = self._velocity(velocity)
        field = (u, v)
        div, omega = self.divergence(field), self.curl(field)
        phi, psi = self.poisson(div), self.poisson(omega)
        g, r = self.gradient(phi), self.rotated_gradient(psi)
        mean = [sum(c) / self.n for c in field]
        h = [[m] * self.n for m in mean]
        products = self.check_split(field, g, r, h)
        return {
            "divergence": div, "vorticity": omega,
            "phi": phi, "psi": psi, "mean": mean, "inner_products": products,
            "projected_divergence": self.divergence(_difference(field, g)),
        }

    def stokes(self, velocity, rectangle):
        """Counterclockwise dual loop around w by h vertices starting at (x,y)."""
        x, y, w, h = rectangle
        if (any(type(i) is not int for i in (x, y, w, h))
                or not (0 <= x < self.nx and 0 <= y < self.ny
                        and 1 <= w <= self.nx and 1 <= h <= self.ny)):
            raise ValueError("invalid dual rectangle")
        u, v = self._velocity(velocity)
        line = sum(u[self.index(i, y - 1)] - u[self.index(i, y + h - 1)]
                   for i in range(x, x + w))
        line += sum(v[self.index(x + w - 1, j)] - v[self.index(x - 1, j)]
                    for j in range(y, y + h))
        omega = self.curl((u, v))
        area = sum(omega[self.index(i, j)]
                   for j in range(y, y + h) for i in range(x, x + w))
        if line != area:
            raise ArithmeticError("discrete Stokes mismatch")
        return {"circulation": line, "integrated_vorticity": area}

    def binary64_divergence(self, velocity):
        """Replay just the pressure projection with binary64 arithmetic."""
        u, v = (list(map(float, c)) for c in self._velocity(velocity))
        phi = self._solve(self._div(u, v), float)
        projected = _difference((u, v), self._grad(phi))
        return list(map(Q.from_float, self._div(*projected)))


def certify(payload):
    if set(payload) != {"nx", "ny", "u", "v", "rectangle", "compare_binary64"}:
        raise ValueError("unknown or missing field")
    compare = payload["compare_binary64"]
    if type(compare) is not bool:
        raise ValueError("invalid comparison flag")
    nx, ny = payload["nx"], payload["ny"]
    n = _site_count(nx, ny)
    field = payload["u"], payload["v"]
    if any(len(c) != n for c in field):
        raise ValueError("velocity size mismatch")
    grid = Grid(nx, ny)
    rectangle = payload["rectangle"]
    result = grid.stokes(field, rectangle)
    result.update(grid.decompose(field))
    # A pressure correction telescopes around a closed dual loop.
    projected = _difference(field, grid.gradient(result["phi"]))
    result["projected_circulation"] = grid.stokes(projected, rectangle)["circulation"]
    if result["projected_circulation"] != result["circulation"]:
        raise ArithmeticError("projection changed the circulation")
    if compare:
        result["binary64_divergence"] = grid.binary64_divergence(field)
    return result


def records():
    b = 2**50
    cases = [
        # Large gradient plus one unit of velocity on a single face.
        (2, 2, [-b, b + 1, 0, 0], [0, b, 0, -b], [1, 0, 1, 1], True),
        (3, 2, [-2, 1, 1] * 2, [-3] * 3 + [3] * 3, [1, 1, 2, 1], False),
        (3, 3, [1, 0, 0, 0, 0, 0, -1, 0, 0], [-1, 0, 1] + [0] * 6, [0, 0, 1, 1], False),
        (2, 4, [Q(3, 5)] * 8, [Q(-4, 5)] * 8, [1, 2, 2, 3], False),
        (4, 3, [Q(i * i % 7 - 3, 5) for i in range(12)],
         [Q(i**3 % 11 - 5, 7) for i in range(12)], [3, 2, 3, 2], False),
        (3, 4, list(range(12)), [i % 5 for i in range(12)], [0, 0, 3, 4], False),
    ]
    result = []
    for nx, ny, u, v, rectangle, compare in cases:
        payload = dict(nx=nx, ny=ny, u=u, v=v, rectangle=rectangle, compare_binary64=compare)
        result.append({"kind": "mac", "input": payload, "result": certify(payload)})
    return result
