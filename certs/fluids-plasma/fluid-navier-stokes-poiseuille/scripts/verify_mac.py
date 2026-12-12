"""Check local stencils, exact ranks and the full constrained energy form."""

from fractions import Fraction


# Each tuple fixes geometry, order and boundary conditions for one certificate.
CASES = (
    ("periodic", 2, 2, "1", "1"),
    ("walls", 2, 2, "1", "1"),
    ("periodic", 4, 2, "1/7", "2/3"),
    ("walls", 4, 2, "1/7", "2/3"),
    ("periodic", 4, 4, "2/3", "2/3"),
    ("walls", 4, 4, "2/3", "2/3"),
    ("periodic", 6, 4, "5/3", "1/11"),
    ("walls", 6, 4, "5/3", "1/11"),
    ("periodic", 8, 6, "1/64", "9/2"),
    ("walls", 3, 5, "11/10", "2/7"),
)


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def rational(value):
    require(type(value) is str, "expected a rational string")
    try:
        x = Fraction(value)
    except (ValueError, ZeroDivisionError) as exc:
        raise ValueError("invalid fraction") from exc
    require(str(x) == value, "noncanonical fraction")
    return x


def vector(values, n):
    require(type(values) is list and len(values) == n, "wrong vector dimension")
    return [rational(s) for s in values]


def integer(value):
    require(type(value) is int, "expected an integer")
    return value


def fields(obj, names):
    require(type(obj) is dict and set(obj) == set(names.split()), "incorrect fields")


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def matvec(matrix, v):
    return [sum(val * v[j] for j, val in row.items()) for row in matrix]


def increment(row, index, delta):
    row[index] = row.get(index, 0) + delta
    if not row[index]:
        del row[index]


def laplacian_rank(d, g):
    """Reduce D G by exact elimination, one sparse row at a time."""
    pivots = {}
    for flux in d:
        row = {}
        for f, d_cf in flux.items():
            for j, g_fj in g[f].items():
                increment(row, j, d_cf * g_fj)
        while row:
            key = min(row)
            scale = row[key]
            if key not in pivots:
                pivots[key] = {j: value / scale for j, value in row.items()}
                break
            for j, coefficient in pivots[key].items():
                increment(row, j, -scale * coefficient)
    return len(pivots)


class Grid:
    """Store positive-oriented faces by component and cell on their low side."""

    def __init__(self, nx, ny, hx, hy, periodic):
        self.nx, self.ny, self.n = nx, ny, nx * ny
        self.steps = (Fraction(hx), Fraction(hy))
        self.area = self.steps[0] * self.steps[1]
        self.cells = [(i, j) for j in range(ny) for i in range(nx)]
        self.faces = {}
        for axis in (0, 1):
            for i, j in self.cells:
                if periodic or (i, j)[axis] + 1 < (nx, ny)[axis]:
                    self.faces[axis, i, j] = len(self.faces)

        # Outward flux through east, west, north and south faces. Omitted
        # normal boundary slots have fixed zero velocity in the wall problem.
        self.d = []
        for i, j in self.cells:
            row = {}
            for axis, x, y, sign in (
                (0, i, j, 1), (0, (i - 1) % nx, j, -1),
                (1, i, j, 1), (1, i, (j - 1) % ny, -1)
            ):
                if (axis, x, y) in self.faces:
                    row[self.faces[axis, x, y]] = sign / self.steps[axis]
            self.d.append(row)

        # Pressure jumps on faces, independent of the cell flux assembly.
        self.g = []
        for axis, i, j in self.faces:
            cell = i + nx * j
            other = (i + 1) % nx + nx * j if axis == 0 else i + nx * ((j + 1) % ny)
            scale = 1 / self.steps[axis]
            self.g.append({cell: -scale, other: scale})
        for c, row in enumerate(self.d):
            require(all(row.get(f, 0) == -jump.get(c, 0)
                        for f, jump in enumerate(self.g)), "adjoint matrix mismatch")

    def projection(self, row):
        nf = len(self.faces)
        w = vector(row["input"], nf)
        # Check the quadratic residue sequence by its finite differences.
        residue, delta = 2, 18
        for k, x in enumerate(w):
            require((k % 5 + 1) * x == residue - 14, "input field mismatch")
            residue, delta = (residue + delta) % 29, delta + 14
        u = vector(row["solenoidal"], nf)
        p = vector(row["potential"], self.n)
        jump = matvec(self.g, p)
        require(p[0] == 0, "projection gauge")
        require([a + b for a, b in zip(u, jump)] == w, "projection sum")
        require(not any(matvec(self.d, u)), "nonzero divergence")
        require(dot(w, jump) + dot(matvec(self.d, w), p) == 0, "adjoint pairing")
        require(dot(u, jump) == 0, "orthogonality")
        norms = [self.area * dot(z, z) for z in (w, u, jump)]
        require(norms == vector(row["norms2"], 3), "energy record")
        require(norms[0] == norms[1] + norms[2] and min(norms) > 0, "energy split")
        require(not any(matvec(self.g, [1] * self.n)), "constant pressure")
        require(laplacian_rank(self.d, self.g) == integer(row["mac_rank"]) == self.n - 1,
                "MAC Laplacian rank")
        return u

    def checkerboard(self, record):
        fields(record, "rank checkerboard mac_norm2")
        grad, div = [], [{} for _ in self.cells]
        # When a dimension equals two, both neighbors are the same slot.
        for axis, h in enumerate(self.steps):
            for k, (x, y) in enumerate(self.cells):
                diff = {}
                for sign in (-1, 1):
                    i = (x + sign) % self.nx if axis == 0 else x
                    j = y if axis == 0 else (y + sign) % self.ny
                    q = i + self.nx * j
                    increment(diff, q, sign / (2 * h))
                    increment(div[k], axis * self.n + q, sign / (2 * h))
                grad.append(diff)
        modes = [[1 if (i * a + j * b) % 2 == 0 else -1 for i, j in self.cells]
                 for a, b in ((0, 0), (1, 0), (0, 1), (1, 1))]
        checker = record["checkerboard"]
        require(type(checker) is list and [integer(x) for x in checker] == modes[-1],
                "checkerboard pattern")
        for k, mode in enumerate(modes):
            require(not any(matvec(grad, mode)), "collocated gradient")
            require(all(dot(mode, m) == 0 for m in modes[:k]), "dependent parity modes")
        require(laplacian_rank(div, grad) == integer(record["rank"]) == self.n - 4,
                "collocated Laplacian rank")
        response = matvec(self.g, checker)
        require(all(response) and self.area * dot(response, response)
                == rational(record["mac_norm2"]), "MAC checkerboard response")

    def bonds(self, lid):
        """Yield each weighted squared difference once, including wall terms."""
        for (axis, i, j), k in self.faces.items():
            for direction, step in enumerate(self.steps):
                weight = 1 / step**2
                for side in (-1, 1):
                    x = i + side if direction == 0 else i
                    y = j + side if direction == 1 else j
                    other = self.faces.get((axis, x, y))
                    if other is None:
                        target = lid if y == self.ny else 0
                        yield {k: 1}, weight * (1 if axis == direction else 2), target
                    elif k < other:
                        yield {k: 1, other: -1}, weight, 0

    def circulations(self):
        """Oriented loops through the four cells at every interior vertex."""
        dx, dy = self.steps
        for j in range(self.ny - 1):
            for i in range(self.nx - 1):
                c = [0] * len(self.faces)
                c[self.faces[0, i, j]] = dx
                c[self.faces[1, i + 1, j]] = dy
                c[self.faces[0, i, j + 1]] = -dx
                c[self.faces[1, i, j]] = -dy
                yield c

    def minimum(self, record, variation):
        fields(record, "lid mu velocity pressure phi surplus")
        mu, lid = rational(record["mu"]), rational(record["lid"])
        require(mu > 0 and (self.nx + 1) * mu == self.ny, "viscosity")
        require((self.nx + 2) * lid == (-1)**self.nx * (self.ny + 1), "lid speed")
        u = vector(record["velocity"], len(self.faces))
        p = vector(record["pressure"], self.n)
        require(p[0] == 0 and any(p), "Stokes pressure gauge or trivial pressure")
        require(any(u) and not any(matvec(self.d, u)), "Stokes continuity")
        rows, weights, targets = zip(*self.bonds(lid))
        strain = [a - b for a, b in zip(matvec(rows, u), targets)]
        scale = mu * self.area

        def energy(a, b):
            return scale * sum(w * x * y for w, x, y in zip(weights, a, b))

        # Residual of the constrained Euler equation in every free face slot.
        residual = matvec(self.g, p)
        for incidence, w, value in zip(rows, weights, strain):
            for k, coeff in incidence.items():
                residual[k] += coeff * mu * w * value
        require(not any(residual), "Stokes momentum")
        phi = energy(strain, strain)
        require(phi == rational(record["phi"]) == -energy(strain, targets) > 0,
                "dissipation or lid work")
        delta = matvec(rows, variation)
        trial = [x + y for x, y in zip(u, variation)]
        new_strain = [a - b for a, b in zip(matvec(rows, trial), targets)]
        require(energy(new_strain, new_strain) - phi == rational(record["surplus"])
                == energy(delta, delta) > 0, "perturbation surplus")

        basis = list(self.circulations())
        require(len(basis) == len(self.faces) - self.n + 1, "kernel dimension")
        require(all(not any(matvec(self.d, c)) for c in basis), "cycle divergence")
        lifted = [matvec(rows, c) for c in basis]
        require(all(energy(strain, x) == 0 for x in lifted), "linear cross-term")
        # Positive LDL^T pivots prove both independence of the cycles and
        # strict positivity of the energy on their full span.
        gram = [[energy(a, b) for b in lifted] for a in lifted]
        for k, row in enumerate(gram):
            require(row[k] > 0, "nonpositive Gram pivot")
            for i in range(k + 1, len(gram)):
                if gram[i][k]:
                    factor = gram[i][k] / row[k]
                    for j in range(k + 1, len(gram)):
                        gram[i][j] -= factor * row[j]
        return len(basis)


def verify(rows):
    require(type(rows) is list and len(rows) == len(CASES), "grid coverage")
    for row, (bc, nx, ny, hx, hy) in zip(rows, CASES):
        detail = "stokes" if bc == "walls" else "collocated"
        fields(row, "bc cells spacing input potential solenoidal norms2 mac_rank " + detail)
        require(row["bc"] == bc and row["spacing"] == [hx, hy], "grid mismatch")
        require(type(row["cells"]) is list and [integer(x) for x in row["cells"]] == [nx, ny],
                "grid dimensions")
    pivots = periodic = 0
    for row, (bc, nx, ny, hx, hy) in zip(rows, CASES):
        grid = Grid(nx, ny, hx, hy, bc == "periodic")
        sol = grid.projection(row)
        if bc == "walls":
            pivots += grid.minimum(row["stokes"], sol)
        else:
            grid.checkerboard(row["collocated"])
            periodic += 1
    return (f"{len(rows)} MAC projections, {periodic} checkerboards, "
            f"{len(rows) - periodic} Stokes minima, {pivots} positive pivots")


def mutations(rows):
    """Exercise the algebraic verifier on corrupted records with no hash gate."""
    from copy import deepcopy

    edits = (
        ("boundary", (1, "bc"), "periodic"),
        ("spacing", (0, "spacing", 0), "0"),
        ("input", (0, "input", 0), "0"),
        ("unreduced", (0, "input", 0), "-24/2"),
        ("velocity", (1, "solenoidal", 0), "0"),
        ("potential", (0, "potential", 1), "0"),
        ("norm", (0, "norms2", 1), "0"),
        ("staggered-rank", (0, "mac_rank"), 0),
        ("central-rank", (2, "collocated", "rank"), 7),
        ("pattern", (2, "collocated", "checkerboard", 5), -1),
        ("boolean", (2, "collocated", "checkerboard", 0), True),
        ("staggered-jump", (0, "collocated", "mac_norm2"), "0"),
        ("lid", (1, "stokes", "lid"), "0"),
        ("viscosity", (1, "stokes", "mu"), "-1"),
        ("continuity", (1, "stokes", "velocity", 0), "0"),
        ("multiplier", (1, "stokes", "pressure", 1), "0"),
        ("work", (1, "stokes", "phi"), "0"),
        ("surplus", (1, "stokes", "surplus"), "0"),
    )
    for name, path, value in edits:
        bad = deepcopy(rows)
        item = bad
        for key in path[:-1]:
            item = item[key]
        item[path[-1]] = value
        yield "mac-" + name, bad

    bad = deepcopy(rows)
    bad[0]["potential"] = [str(rational(s) + 1) for s in bad[0]["potential"]]
    yield "mac-pressure-shift", bad

    # Preserve the decomposition sum while breaking solenoidality.
    bad = deepcopy(rows)
    change = [0, 1, 0, 1]
    jump = [1, -1, 1, -1, 0, 0, 0, 0]
    for key, values in (("potential", change), ("solenoidal", [-x for x in jump])):
        bad[0][key] = [str(rational(x) + d) for x, d in zip(bad[0][key], values)]
    yield "mac-compensated-gradient", bad

    # Preserve D u = 0 but violate the Stokes momentum equation.
    bad = deepcopy(rows)
    flow = bad[1]["stokes"]
    flow["velocity"] = [str(rational(x) + rational(y)) for x, y in
                        zip(flow["velocity"], bad[1]["solenoidal"])]
    yield "mac-off-minimum", bad
